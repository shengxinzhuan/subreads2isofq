//! Parallel exact k-mer counting with optional prefix filtering.
//!
//! Records are distributed over rayon threads; each thread builds a local
//! `FxHashMap` which are merged once at the end — no locks on the hot path.
//! This mirrors the per-prefix-bucket multiprocessing design of HiMT's
//! `filter.py` while avoiding its Pool-serialisation copies.

use std::collections::HashSet;
use std::path::Path;

use rayon::prelude::*;
use rustc_hash::{FxBuildHasher, FxHashMap};

use crate::fastx;
use crate::kmer;

type Map = FxHashMap<u64, u32>;

/// Parallel k-mer counter over a set of in-memory records.
pub struct KmerCounter {
    shards: Vec<Map>,
    k: usize,
}

impl KmerCounter {
    pub fn new(k: usize, shards: usize) -> Self {
        KmerCounter {
            shards: (0..shards.max(1)).map(|_| Map::with_hasher(FxBuildHasher)).collect(),
            k,
        }
    }

    /// Adds one sequence. With `prefix_filter = Some((set, base_number))` only
    /// k-mers whose first `base_number` bases are present in `set` are counted.
    pub fn add_seq(&mut self, seq: &[u8], prefix_filter: Option<(&HashSet<u64>, usize)>) {
        match prefix_filter {
            Some((set, base_number)) => {
                for (kmer, _) in kmer::kmers(seq, self.k) {
                    if set.contains(&kmer::prefix_bits(kmer, self.k, base_number)) {
                        *self.shard_mut(kmer).entry(kmer).or_insert(0) += 1;
                    }
                }
            }
            None => {
                for (kmer, _) in kmer::kmers(seq, self.k) {
                    *self.shard_mut(kmer).entry(kmer).or_insert(0) += 1;
                }
            }
        }
    }

    #[inline]
    fn shard_mut(&mut self, kmer: u64) -> &mut Map {
        let idx = (kmer as usize) % self.shards.len();
        &mut self.shards[idx]
    }

    /// Merges shards and yields all (k-mer, count) pairs.
    pub fn into_counts(mut self) -> Vec<(u64, u32)> {
        let mut out = self.shards.swap_remove(0);
        for shard in self.shards {
            for (k, c) in shard {
                *out.entry(k).or_insert(0) += c;
            }
        }
        out.into_iter().collect()
    }

    /// Merges shards and keeps only k-mers with count >= `min_count`.
    pub fn into_freq_set(self, min_count: u32) -> HashSet<u64> {
        self.into_counts().into_iter().filter(|&(_, c)| c >= min_count).map(|(k, _)| k).collect()
    }
}

fn prefix_mask(set: &HashSet<u64>) -> Option<[u64; 4]> {
    let mut bits = [0u64; 4];
    for &p in set {
        if p >= 256 {
            return None; // base_number > 4: fall back to the hash set
        }
        bits[(p >> 6) as usize] |= 1u64 << (p & 63);
    }
    Some(bits)
}

/// Number of k-mer shards used by the set-producing counters. Sharding keeps
/// every merge map small (a few MB instead of a multi-GB table) and lets the
/// merge itself run in parallel across shards.
const NSHARDS: usize = 64;

#[inline]
fn shard_of(kmer: u64) -> usize {
    (kmer as usize) & (NSHARDS - 1)
}

fn new_shards() -> Vec<Map> {
    (0..NSHARDS).map(|_| Map::with_hasher(FxBuildHasher)).collect()
}

/// Counts one sequence into a set of shard maps.
#[inline]
fn count_seq_into(
    maps: &mut [Map],
    seq: &[u8],
    k: usize,
    prefix_filter: Option<(&HashSet<u64>, usize)>,
    mask: Option<[u64; 4]>,
) {
    match (prefix_filter, mask) {
        (Some((_, base_number)), Some(mask)) => {
            for (kmer, _) in kmer::kmers(seq, k) {
                let p = kmer::prefix_bits(kmer, k, base_number);
                if p < 256 && mask[(p >> 6) as usize] & (1u64 << (p & 63)) != 0 {
                    *maps[shard_of(kmer)].entry(kmer).or_insert(0) += 1;
                }
            }
        }
        (Some((set, base_number)), None) => {
            for (kmer, _) in kmer::kmers(seq, k) {
                if set.contains(&kmer::prefix_bits(kmer, k, base_number)) {
                    *maps[shard_of(kmer)].entry(kmer).or_insert(0) += 1;
                }
            }
        }
        (None, _) => {
            for (kmer, _) in kmer::kmers(seq, k) {
                *maps[shard_of(kmer)].entry(kmer).or_insert(0) += 1;
            }
        }
    }
}

/// Counts one batch of records into `global` (one map per shard). Both the
/// counting pass and the per-shard merges are parallel; this replaces the
/// single multi-GB map whose serial merge dominated full-scale runs.
fn count_batch_into(
    records: &[crate::fastx::Record],
    k: usize,
    threads: usize,
    prefix_filter: Option<(&HashSet<u64>, usize)>,
    mask: Option<[u64; 4]>,
    global: &mut [Map],
) {
    if records.is_empty() {
        return;
    }
    let chunk = records.len().div_ceil(threads.max(1)).max(1);
    let per_thread: Vec<Vec<Map>> = records
        .par_chunks(chunk)
        .map(|chunk| {
            let mut maps = new_shards();
            for r in chunk {
                count_seq_into(&mut maps, &r.seq, k, prefix_filter, mask);
            }
            maps
        })
        .collect();
    global.par_iter_mut().enumerate().for_each(|(s, gmap)| {
        for maps in &per_thread {
            for (&kmer, &c) in &maps[s] {
                *gmap.entry(kmer).or_insert(0) += c;
            }
        }
    });
}

#[inline]
fn high_from_shards(global: &[Map], min_count: u32) -> HashSet<u64> {
    global
        .par_iter()
        .flat_map_iter(|m| m.iter().filter(|&(_, &c)| c >= min_count).map(|(&kmer, _)| kmer))
        .collect()
}

/// Exact k-mer counting over in-memory records, returning only the k-mers
/// whose total count reaches `min_count`.
pub fn high_kmer_set_records(
    records: &[crate::fastx::Record],
    k: usize,
    threads: usize,
    prefix_filter: Option<(&HashSet<u64>, usize)>,
    min_count: u32,
) -> HashSet<u64> {
    let mask = prefix_filter.and_then(|(set, _)| prefix_mask(set));
    let mut global = new_shards();
    count_batch_into(records, k, threads, prefix_filter, mask, &mut global);
    high_from_shards(&global, min_count)
}

/// Streaming variant of [`high_kmer_set_records`]: counts a FASTA/FASTQ file
/// batch by batch while keeping only the shard maps resident.
pub fn high_kmer_set_path(
    path: &Path,
    k: usize,
    threads: usize,
    prefix_filter: Option<(&HashSet<u64>, usize)>,
    min_count: u32,
) -> anyhow::Result<HashSet<u64>> {
    const BATCH: usize = 32768;
    let mask = prefix_filter.and_then(|(set, _)| prefix_mask(set));
    let mut global = new_shards();
    let mut reader = fastx::Reader::from_path_seq_only(path)?;
    let mut batch: Vec<fastx::Record> = Vec::with_capacity(BATCH);
    for rec in reader.by_ref() {
        batch.push(rec?);
        if batch.len() == BATCH {
            count_batch_into(&batch, k, threads, prefix_filter, mask, &mut global);
            batch.clear();
        }
    }
    if !batch.is_empty() {
        count_batch_into(&batch, k, threads, prefix_filter, mask, &mut global);
    }
    Ok(high_from_shards(&global, min_count))
}

/// Parallel k-mer counting over records split across rayon threads.
///
/// Returns `(counts, total_bases, record_count)`.
pub fn count_kmers_records(
    records: &[crate::fastx::Record],
    k: usize,
    threads: usize,
    prefix_filter: Option<(&HashSet<u64>, usize)>,
) -> (FxHashMap<u64, u32>, u64) {
    let chunk = records.len().div_ceil(threads.max(1)).max(1);
    let mask = prefix_filter.and_then(|(set, _)| prefix_mask(set));
    let partial: Vec<Map> = records
        .par_chunks(chunk)
        .map(|chunk| {
            let mut local = Map::with_hasher(FxBuildHasher);
            match (prefix_filter, mask) {
                (Some((_, base_number)), Some(mask)) => {
                    for r in chunk {
                        for (kmer, _) in kmer::kmers(&r.seq, k) {
                            let p = kmer::prefix_bits(kmer, k, base_number);
                            if p < 256
                                && mask[(p >> 6) as usize] & (1u64 << (p & 63)) != 0
                            {
                                *local.entry(kmer).or_insert(0) += 1;
                            }
                        }
                    }
                }
                (Some((set, base_number)), None) => {
                    for r in chunk {
                        for (kmer, _) in kmer::kmers(&r.seq, k) {
                            if set.contains(&kmer::prefix_bits(kmer, k, base_number)) {
                                *local.entry(kmer).or_insert(0) += 1;
                            }
                        }
                    }
                }
                (None, _) => {
                    for r in chunk {
                        for (kmer, _) in kmer::kmers(&r.seq, k) {
                            *local.entry(kmer).or_insert(0) += 1;
                        }
                    }
                }
            }
            local
        })
        .collect();
    let mut merged = Map::with_hasher(FxBuildHasher);
    for p in partial {
        for (k, c) in p {
            *merged.entry(k).or_insert(0) += c;
        }
    }
    let total_bases = records.iter().map(|r| r.seq.len() as u64).sum();
    (merged, total_bases)
}

/// Streams a FASTA/FASTQ file and counts all k-mers.
pub fn count_kmers_file(
    path: &Path,
    k: usize,
    threads: usize,
) -> anyhow::Result<(FxHashMap<u64, u32>, u64, u64)> {
    let records = fastx::read_all(path)?;
    let n = records.len() as u64;
    let (map, bases) = count_kmers_records(&records, k, threads, None);
    Ok((map, bases, n))
}

/// Streaming k-mer counting for large inputs: the file is read in batches and
/// merged into one map, so memory is the final map plus one batch — the whole
/// record set is never materialised.
pub fn count_kmers_path(
    path: &Path,
    k: usize,
    threads: usize,
    prefix_filter: Option<(&HashSet<u64>, usize)>,
) -> anyhow::Result<(FxHashMap<u64, u32>, u64)> {
    const BATCH: usize = 32768;
    let mut reader = fastx::Reader::from_path_seq_only(path)?;
    let mut batch: Vec<fastx::Record> = Vec::with_capacity(BATCH);
    let mut merged = FxHashMap::default();
    let mut total_bases = 0u64;
    let mut merge_batch = |batch: &[fastx::Record], merged: &mut FxHashMap<u64, u32>| {
        let (part, _) = count_kmers_records(batch, k, threads, prefix_filter);
        for (kmer, c) in part {
            *merged.entry(kmer).or_insert(0) += c;
        }
    };
    for rec in reader.by_ref() {
        let rec = rec?;
        total_bases += rec.seq.len() as u64;
        batch.push(rec);
        if batch.len() == BATCH {
            merge_batch(&batch, &mut merged);
            batch.clear();
        }
    }
    if !batch.is_empty() {
        merge_batch(&batch, &mut merged);
    }
    Ok((merged, total_bases))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set_of(elems: &[u64]) -> HashSet<u64> {
        elems.iter().copied().collect()
    }

    #[test]
    fn counts_kmers() {
        let mut c = KmerCounter::new(2, 4);
        c.add_seq(b"ACACAC", None);
        let m: FxHashMap<u64, u32> = c.into_counts().into_iter().collect();
        assert_eq!(m[&0b0001], 3); // AC at 0,2,4
        assert_eq!(m[&0b0100], 2); // CA at 1,3
    }

    #[test]
    fn prefix_filter_limits_counted_kmers() {
        let mut c = KmerCounter::new(2, 2);
        let heads = set_of(&[0]); // first base A
        c.add_seq(b"ACGT", Some((&heads, 1)));
        let counts = c.into_counts();
        assert_eq!(counts, vec![(0b0001, 1)]);
    }

    #[test]
    fn parallel_matches_serial() {
        let records = vec![
            crate::fastx::Record::new("a", b"ACACACGTGT".to_vec(), None),
            crate::fastx::Record::new("b", b"TTTTACAC".to_vec(), None),
        ];
        let (par, _) = count_kmers_records(&records, 3, 2, None);
        let mut serial = KmerCounter::new(3, 1);
        for r in &records {
            serial.add_seq(&r.seq, None);
        }
        let ser: FxHashMap<u64, u32> = serial.into_counts().into_iter().collect();
        assert_eq!(par, ser);
    }

    #[test]
    fn path_matches_records() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("big.fa");
        let mut text = String::new();
        for i in 0..1500 {
            text.push_str(&format!(">r{i}\n"));
            let mut x = i as u32 + 7;
            for _ in 0..800 {
                x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                text.push(b"ACGT"[((x >> 28) & 3) as usize] as char);
            }
            text.push('\n');
        }
        std::fs::write(&p, text).unwrap();
        assert!(std::fs::metadata(&p).unwrap().len() > 1 << 20);
        let heads: HashSet<u64> = set_of(&[0, 1, 2]);
        let from_path = high_kmer_set_path(&p, 21, 4, Some((&heads, 2)), 1).unwrap();
        let records = fastx::read_all(&p).unwrap();
        let from_records = high_kmer_set_records(&records, 21, 4, Some((&heads, 2)), 1);
        assert_eq!(from_path, from_records);
        assert!(!from_path.is_empty());
    }
}

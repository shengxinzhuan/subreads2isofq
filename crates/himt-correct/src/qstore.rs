//! 2-bit packed quality-level storage, the quality twin of
//! [`crate::packed::PackedStore`]: hifiasm quantizes ONT base qualities to
//! four levels at load (`ha_compress_qual`, `sc_bn=2`), so a level stream is
//! 2 bits of information per base. Keeping it as one `Vec<u8>` per read
//! costs 1 byte per base plus the fragmentation of millions of small heap
//! allocations (at WFS-3 scale that was ~43.5GB live and roughly as much
//! again in allocator overhead); packed into a single CSR word array it is
//! ~1/4 byte per base in one contiguous allocation.
//!
//! Layout mirrors `PackedStore`: 32 levels per `u64`, LSB-first, a CSR
//! `offs` array of word offsets and a per-read `lens` array. Levels stay in
//! lockstep with the read lengths (correction remaps them op-by-op), so
//! `lens` duplicates the sequence store's.
//!
//! Every accessor reproduces the slice-based `qual::get_wqual` /
//! `phase::oriented_wqual` semantics bit-for-bit; the parity tests below run
//! the packed and slice forms against each other on randomized inputs.

use crate::qual::{SC_WN, get_wqual};

#[inline]
fn words_for(len: usize) -> usize {
    len.div_ceil(32)
}

/// Append `levels` (each 0..=3) as packed words to `words`.
pub(crate) fn append_encoded(words: &mut Vec<u64>, levels: &[u8]) {
    words.reserve(words_for(levels.len()));
    let mut w = 0u64;
    let mut n = 0u32;
    for &l in levels {
        debug_assert!(l < 4, "quality level {l} out of 2-bit range");
        w |= ((l & 3) as u64) << (2 * n);
        n += 1;
        if n == 32 {
            words.push(w);
            w = 0;
            n = 0;
        }
    }
    if n > 0 {
        words.push(w);
    }
}

/// Packed, append-only quality-level table, one slot per read.
#[derive(Debug, Default)]
pub struct QualStore {
    words: Vec<u64>,
    /// `offs[i]` = word offset of read `i` (`offs` has `n_reads + 1` entries).
    offs: Vec<u32>,
    lens: Vec<u32>,
}

impl QualStore {
    pub fn new() -> Self {
        QualStore::default()
    }

    /// Pre-reserved store for `n_reads` reads totalling `total_bases` levels.
    pub fn with_capacity(n_reads: usize, total_bases: u64) -> Self {
        QualStore {
            words: Vec::with_capacity(total_bases.div_ceil(32) as usize),
            offs: Vec::with_capacity(n_reads + 1),
            lens: Vec::with_capacity(n_reads),
        }
    }

    /// Rebuild from raw parts (phase-2 apply / read-set flip), mirroring
    /// [`crate::packed::PackedStore::from_parts`].
    pub(crate) fn from_parts(words: Vec<u64>, lens: Vec<u32>) -> Self {
        let mut offs = Vec::with_capacity(lens.len() + 1);
        offs.push(0u32);
        let mut acc = 0u32;
        for &l in &lens {
            acc += words_for(l as usize) as u32;
            offs.push(acc);
        }
        debug_assert_eq!(acc as usize, words.len(), "word count mismatch");
        QualStore { words, offs, lens }
    }

    /// Append one read's levels.
    pub fn push(&mut self, levels: &[u8]) {
        append_encoded(&mut self.words, levels);
        if self.lens.is_empty() {
            self.offs.push(0);
        }
        self.lens.push(levels.len() as u32);
        self.offs.push(self.words.len() as u32);
    }

    /// Append every read's levels in parallel; bytes identical to repeated
    /// [`push`](Self::push) (same fixed-layout trick as
    /// `PackedStore::push_all_parallel`).
    pub fn push_all_parallel<S: AsRef<[u8]> + Sync>(&mut self, quals: &[S], threads: usize) {
        if quals.is_empty() {
            return;
        }
        if self.lens.is_empty() {
            self.offs.push(0);
        }
        let base = self.lens.len();
        let mut word_off = *self.offs.last().unwrap() as usize;
        self.lens.reserve(quals.len());
        self.offs.reserve(quals.len());
        for q in quals {
            let l = q.as_ref().len();
            self.lens.push(l as u32);
            word_off += words_for(l);
            self.offs.push(word_off as u32);
        }
        self.words.resize(word_off, 0);

        let starts: Vec<usize> =
            (base..base + quals.len()).map(|j| self.offs[j] as usize).collect();
        struct SendPtr(*mut u64);
        impl SendPtr {
            #[inline]
            fn ptr(&self) -> *mut u64 {
                self.0
            }
        }
        unsafe impl Send for SendPtr {}
        unsafe impl Sync for SendPtr {}
        let ptr = SendPtr(self.words.as_mut_ptr());
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads.max(1))
            .build()
            .expect("build qual pack thread pool");
        pool.install(|| {
            use rayon::prelude::*;
            quals.par_iter().zip(starts.par_iter()).for_each(|(q, &start)| {
                let levels = q.as_ref();
                let mut w = 0u64;
                let mut n = 0u32;
                let mut k = start;
                for &l in levels {
                    w |= ((l & 3) as u64) << (2 * n);
                    n += 1;
                    if n == 32 {
                        unsafe { *ptr.ptr().add(k) = w };
                        k += 1;
                        w = 0;
                        n = 0;
                    }
                }
                if n > 0 {
                    unsafe { *ptr.ptr().add(k) = w };
                }
            });
        });
    }

    pub fn n_reads(&self) -> usize {
        self.lens.len()
    }

    /// Number of levels of read `i` (== its sequence length).
    #[inline]
    pub fn len_of(&self, i: usize) -> usize {
        self.lens[i] as usize
    }

    /// The level of read `i` at `pos` (no bounds check beyond the store's).
    #[inline]
    pub fn level(&self, i: usize, pos: usize) -> u8 {
        let w = self.words[self.offs[i] as usize + pos / 32];
        (w >> (2 * (pos % 32))) as u8 & 3
    }

    /// The packed words of read `i` (phase-2 copy path for uncorrected
    /// reads, like `PackedStore::packed_words`).
    pub(crate) fn packed_words(&self, i: usize) -> &[u64] {
        let s = self.offs[i] as usize;
        &self.words[s..s + words_for(self.lens[i] as usize)]
    }

    /// Decode read `i`'s levels into `buf` (capacity reused across calls).
    pub fn decode_into(&self, i: usize, buf: &mut Vec<u8>) {
        let l = self.lens[i] as usize;
        buf.clear();
        buf.resize(l, 0);
        let w0 = self.offs[i] as usize;
        for (j, b) in buf.iter_mut().enumerate() {
            *b = (self.words[w0 + j / 32] >> (2 * (j % 32))) as u8 & 3;
        }
    }

    /// `qual::get_wqual` directly on the packed levels of read `i`. The
    /// window spans at most `2*SC_WN` levels, so they are unpacked into a
    /// stack buffer and the slice implementation computes the result —
    /// identical semantics, including the past-the-end clamp for insertions
    /// after the last base.
    pub fn wqual(&self, i: usize, pos: usize) -> (u8, u8) {
        let l = self.lens[i] as usize;
        if l == 0 {
            return (0, 0);
        }
        let s = (pos + 1).saturating_sub(SC_WN).min(l - 1);
        let e = (pos + SC_WN).min(l);
        let mut buf = [0u8; 2 * SC_WN];
        for (j, b) in buf[..e - s].iter_mut().enumerate() {
            *b = self.level(i, s + j);
        }
        get_wqual(&buf[..e - s], pos - s)
    }

    /// `phase::oriented_wqual` on the packed levels of read `i`: the
    /// forward frame is [`wqual`](Self::wqual); the reverse frame reads the
    /// mirrored window (`retrive_bqual(..., zrev, ...)` in the C).
    pub fn oriented_wqual(&self, i: usize, pos: usize, rev: bool) -> (u8, u8) {
        if !rev {
            return self.wqual(i, pos);
        }
        let l = self.lens[i] as usize;
        if l == 0 {
            return (0, 0);
        }
        let pos = pos.min(l - 1);
        let s = ((pos + 1).saturating_sub(SC_WN)).min(l - 1);
        let e = (pos + SC_WN).min(l);
        let mut buf = [0u8; 2 * SC_WN];
        let n = e - s;
        for j in 0..n {
            buf[j] = self.level(i, l - 1 - (s + j));
        }
        get_wqual(&buf[..n], pos - s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rand_levels(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        let mut v = Vec::with_capacity(len);
        for _ in 0..len {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            v.push((x >> 33) as u8 & 3);
        }
        v
    }

    #[test]
    fn round_trip_and_random_access() {
        let mut lens = vec![0usize, 1, 2, 31, 32, 33, 63, 64, 65, 1023];
        lens.push(20_007);
        let levels: Vec<Vec<u8>> = lens.iter().map(|&l| rand_levels(l, l as u64 + 7)).collect();
        let mut s = QualStore::new();
        for v in &levels {
            s.push(v);
        }
        assert_eq!(s.n_reads(), levels.len());
        let mut buf = Vec::new();
        for (i, v) in levels.iter().enumerate() {
            assert_eq!(s.len_of(i), v.len());
            for (j, &l) in v.iter().enumerate() {
                assert_eq!(s.level(i, j), l, "read {i} pos {j}");
            }
            s.decode_into(i, &mut buf);
            assert_eq!(&buf, v, "read {i}");
        }
    }

    #[test]
    fn wqual_matches_slice_everywhere() {
        for (len, seed) in [(1usize, 1u64), (4, 2), (9, 3), (40, 4), (257, 5)] {
            let v = rand_levels(len, seed);
            let s = QualStore::from_seqs_for_test(&v);
            // query positions: inside, at the end, past the end (insertion)
            for pos in [0, len / 2, len - 1, len, len + 2] {
                assert_eq!(
                    s.wqual(0, pos),
                    get_wqual(&v, pos),
                    "len {len} pos {pos}"
                );
            }
        }
    }

    #[test]
    fn oriented_matches_slice_both_strands() {
        for (len, seed) in [(3usize, 11u64), (17, 12), (128, 13)] {
            let v = rand_levels(len, seed);
            let s = QualStore::from_seqs_for_test(&v);
            for rev in [false, true] {
                for pos in [0, 1, len / 2, len - 1, len] {
                    assert_eq!(
                        s.oriented_wqual(0, pos, rev),
                        crate::phase::oriented_wqual(&v, len, pos, rev),
                        "len {len} pos {pos} rev {rev}"
                    );
                }
            }
        }
    }

    #[test]
    fn parallel_push_matches_sequential() {
        let quals: Vec<Vec<u8>> = (0..129usize).map(|i| rand_levels(i * 37 % 3000, i as u64)).collect();
        let mut a = QualStore::new();
        for q in &quals {
            a.push(q);
        }
        let mut b = QualStore::new();
        b.push_all_parallel(&quals, 8);
        assert_eq!(a.words, b.words);
        assert_eq!(a.offs, b.offs);
        assert_eq!(a.lens, b.lens);
    }

    #[test]
    fn from_parts_roundtrip() {
        let quals: Vec<Vec<u8>> = (0..11usize).map(|i| rand_levels(30 + i * 17, i as u64)).collect();
        let mut words = Vec::new();
        for q in &quals {
            append_encoded(&mut words, q);
        }
        let lens: Vec<u32> = quals.iter().map(|q| q.len() as u32).collect();
        let s = QualStore::from_parts(words, lens);
        let mut buf = Vec::new();
        for (i, q) in quals.iter().enumerate() {
            s.decode_into(i, &mut buf);
            assert_eq!(&buf, q);
            assert_eq!(s.packed_words(i).len(), q.len().div_ceil(32));
        }
    }

    impl QualStore {
        fn from_seqs_for_test(levels: &[u8]) -> Self {
            let mut s = QualStore::new();
            s.push(levels);
            s
        }
    }
}

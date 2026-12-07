//! Compact exact k-mer counter mirroring hifiasm's `yak_ct`
//! (htab.cpp:142-234): `1 << pre` (pre = 12) shards selected by the low 12
//! bits of the yak hash; each shard is an open-addressing table of u64
//! slots holding `(key >> 12) << 12 | count`, where count saturates at
//! YAK_MAX_COUNT and a zero count marks an empty slot (linear probing,
//! power-of-two capacity, grown on load). Parallel insertion follows the
//! C's `worker_count` design (htab.cpp:612-665): each thread accumulates
//! keys into per-shard bins and flushes them in batches, taking one lock
//! per shard per flush instead of one lock per key. The table is used
//! throwaway: histogram + one pass of filtered iteration, then dropped.

use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

/// `YAK_COUNTER_BITS` (htab.cpp:13): low bits of each slot hold the count.
pub(crate) const YAK_COUNTER_BITS: u32 = 12;
/// `YAK_MAX_COUNT` (htab.cpp:15): counts saturate here; a 0 count is the
/// empty-slot marker.
pub(crate) const YAK_MAX_COUNT: u64 = (1 << YAK_COUNTER_BITS) - 1;
/// Histogram width (`YAK_N_COUNTS`, htab.cpp:14).
pub(crate) const N_COUNT_BINS: usize = 1 << YAK_COUNTER_BITS;
/// Shards (`1 << pre`, htab.cpp:167).
const N_SHARDS: usize = N_COUNT_BINS;
/// Grow a shard when `len >= cap * MAX_LOAD / DENOM` (C resizes khashl at a
/// ~0.77 upper bound; 0.7 keeps linear probes short at full scale).
const MAX_LOAD: usize = 7;
const DENOM: usize = 10;
/// Per-shard capacity allocated on first insert.
const MIN_CAP: usize = 1024;
/// Keys buffered per inserter thread before a flush (C flushes once per
/// read block; ours is sized so a flush amortizes the 4096 shard locks).
const FLUSH_AT: usize = 1 << 16;

/// Fibonacci-hash probe start: the multiply spreads yak-hash keys whose
/// high bits are far better mixed than their low bits.
#[inline]
fn probe_start(key_hi: u64, mask: usize) -> usize {
    let log_cap = (mask + 1).trailing_zeros();
    (key_hi.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - log_cap)) as usize
}

struct Shard {
    slots: Vec<u64>,
    len: usize,
}

impl Shard {
    #[inline]
    fn mask(&self) -> usize {
        self.slots.len() - 1
    }

    /// Insert one occurrence of `key_hi` (the yak hash with the low
    /// `YAK_COUNTER_BITS` bits removed; the shard index replaces them).
    /// Returns the slot-count delta when the table (re)allocated, so the
    /// shared slot counter can track growth without re-walking every shard.
    fn insert(&mut self, key_hi: u64) -> Option<usize> {
        let grown = if self.slots.is_empty() {
            self.slots = vec![0; MIN_CAP];
            Some(MIN_CAP)
        } else if self.len * DENOM >= self.slots.len() * MAX_LOAD {
            let old = self.slots.len();
            self.grow();
            Some(self.slots.len() - old)
        } else {
            None
        };
        let mask = self.mask();
        let mut i = probe_start(key_hi, mask);
        loop {
            let s = unsafe { *self.slots.get_unchecked(i) };
            if s == 0 {
                self.slots[i] = (key_hi << YAK_COUNTER_BITS) | 1;
                self.len += 1;
                return grown;
            }
            if s >> YAK_COUNTER_BITS == key_hi {
                if s & YAK_MAX_COUNT < YAK_MAX_COUNT {
                    self.slots[i] = s + 1;
                }
                return grown;
            }
            i = (i + 1) & mask;
        }
    }

    /// Exact count of `key_hi` (0 = absent).
    #[inline]
    fn get(&self, key_hi: u64) -> u64 {
        if self.slots.is_empty() {
            return 0;
        }
        let mask = self.mask();
        let mut i = probe_start(key_hi, mask);
        loop {
            let s = unsafe { *self.slots.get_unchecked(i) };
            if s == 0 {
                return 0;
            }
            if s >> YAK_COUNTER_BITS == key_hi {
                return s & YAK_MAX_COUNT;
            }
            i = (i + 1) & mask;
        }
    }

    fn grow(&mut self) {
        let new_cap = self.slots.len() * 2;
        let mut new_slots = vec![0u64; new_cap];
        let mask = new_cap - 1;
        for &s in &self.slots {
            if s != 0 {
                let key_hi = s >> YAK_COUNTER_BITS;
                let mut i = probe_start(key_hi, mask);
                while new_slots[i] != 0 {
                    i = (i + 1) & mask;
                }
                new_slots[i] = s;
            }
        }
        self.slots = new_slots;
    }
}

/// Shared concurrent counter: 4096 shard locks, batch-flushed by
/// [`Inserter`]s. Single-threaded callers can use [`CountTable::insert_batch`].
pub(crate) struct CountTable {
    shards: Vec<Mutex<Shard>>,
    /// Sum of shard capacities; updated on shard (re)allocation so the
    /// memory watchdog can poll growth with one atomic load.
    total_slots: AtomicUsize,
}

impl CountTable {
    pub(crate) fn new() -> Self {
        Self {
            shards: (0..N_SHARDS)
                .map(|_| Mutex::new(Shard { slots: Vec::new(), len: 0 }))
                .collect(),
            total_slots: AtomicUsize::new(0),
        }
    }

    /// Allocated u64 slots across all shards (8 bytes each resident).
    pub(crate) fn total_slots(&self) -> usize {
        self.total_slots.load(Ordering::Relaxed)
    }

    /// Distinct keys currently held; locks every shard, so call it off the
    /// hot path (the watchdog only needs [`Self::total_slots`]).
    pub(crate) fn total_len(&self) -> usize {
        self.shards.iter().map(|s| s.lock().unwrap().len).sum()
    }

    /// Pre-allocate shard capacity for an estimated distinct-key count.
    /// `vec![0; n]` is alloc_zeroed (mmap'd at this size), so overshoot stays
    /// non-resident; undershoot falls back to normal doubling growth. This
    /// avoids the ~2x power-of-two overshoot (and the old+new rehash
    /// transient) when the final size is known in advance.
    pub(crate) fn presize(&self, est_len: usize) {
        let per = (est_len / N_SHARDS + 1).saturating_mul(DENOM) / MAX_LOAD;
        let cap = per.next_power_of_two().max(MIN_CAP);
        for s in &self.shards {
            let mut g = s.lock().unwrap();
            if g.slots.len() < cap {
                let delta = cap - g.slots.len();
                g.slots = vec![0u64; cap];
                self.total_slots.fetch_add(delta, Ordering::Relaxed);
            }
        }
    }

    fn note_grown(&self, grown: Option<usize>) {
        if let Some(cap) = grown {
            self.total_slots.fetch_add(cap, Ordering::Relaxed);
        }
    }

    /// Per-thread batch inserter (`sf##_ch_buf_t`, htab.cpp:613-626).
    pub(crate) fn inserter(&self) -> Inserter<'_> {
        Inserter {
            table: self,
            bufs: (0..N_SHARDS).map(|_| Vec::new()).collect(),
            total: 0,
        }
    }

    /// Single-threaded batch insert: keys are pre-grouped by shard
    /// (counting sort on the low bits) so each shard lock is taken once.
    /// Kept as the oracle for the concurrent-insertion equivalence test.
    #[cfg(test)]
    pub(crate) fn insert_batch(&self, keys: &[u64]) {
        if keys.is_empty() {
            return;
        }
        let mut counts = [0usize; N_SHARDS];
        for &k in keys {
            counts[(k as usize) & (N_SHARDS - 1)] += 1;
        }
        let mut offs = Vec::with_capacity(N_SHARDS + 1);
        let mut acc = 0usize;
        offs.push(0);
        for &c in &counts {
            acc += c;
            offs.push(acc);
        }
        let mut scratch = vec![0u64; keys.len()];
        let mut pos: Vec<usize> = offs[..N_SHARDS].to_vec();
        for &k in keys {
            let s = (k as usize) & (N_SHARDS - 1);
            scratch[pos[s]] = k;
            pos[s] += 1;
        }
        for s in 0..N_SHARDS {
            if offs[s] == offs[s + 1] {
                continue;
            }
            let mut g = self.shards[s].lock().unwrap();
            for &k in &scratch[offs[s]..offs[s + 1]] {
                self.note_grown(g.insert(k >> YAK_COUNTER_BITS));
            }
        }
    }

    /// Lock-free read-only view for the histogram / lookup / scan phases.
    pub(crate) fn freeze(self) -> FrozenCounts {
        FrozenCounts {
            shards: self.shards.into_iter().map(|m| m.into_inner().unwrap()).collect(),
        }
    }
}

/// Per-thread insertion buffer: keys are binned by their low 12 bits
/// (exactly the C's `sf##_ct_insert_buf`) and flushed as one batch per
/// non-empty shard once `FLUSH_AT` keys have accumulated.
pub(crate) struct Inserter<'a> {
    table: &'a CountTable,
    bufs: Vec<Vec<u64>>,
    total: usize,
}

impl Inserter<'_> {
    #[inline]
    pub(crate) fn add(&mut self, key: u64) {
        self.bufs[(key as usize) & (N_SHARDS - 1)].push(key);
        self.total += 1;
        if self.total >= FLUSH_AT {
            self.flush();
        }
    }

    pub(crate) fn flush(&mut self) {
        if self.total == 0 {
            return;
        }
        for (s, b) in self.bufs.iter_mut().enumerate() {
            if b.is_empty() {
                continue;
            }
            let mut g = self.table.shards[s].lock().unwrap();
            for &k in b.iter() {
                self.table.note_grown(g.insert(k >> YAK_COUNTER_BITS));
            }
            b.clear();
        }
        self.total = 0;
    }
}

/// Immutable counter for the consume phases (no locks on the lookup path).
pub(crate) struct FrozenCounts {
    shards: Vec<Shard>,
}

impl FrozenCounts {
    /// Exact count of `key` (0 = absent); counts saturate at YAK_MAX_COUNT.
    #[inline]
    pub(crate) fn get(&self, key: u64) -> u32 {
        self.shards[(key as usize) & (N_SHARDS - 1)]
            .get(key >> YAK_COUNTER_BITS) as u32
    }

    /// `ha_ct_hist` (htab.cpp:260): number of distinct k-mers per count.
    pub(crate) fn histogram(&self) -> [u64; N_COUNT_BINS] {
        let mut hist = [0u64; N_COUNT_BINS];
        for s in &self.shards {
            for &slot in &s.slots {
                if slot != 0 {
                    hist[(slot & YAK_MAX_COUNT) as usize] += 1;
                }
            }
        }
        hist
    }

    pub(crate) fn distinct(&self) -> u64 {
        self.shards.iter().map(|s| s.len as u64).sum()
    }

    pub(crate) fn n_shards(&self) -> usize {
        self.shards.len()
    }

    /// (key, count) pairs of one shard; the full key is rebuilt by
    /// re-attaching the shard index in the low bits (gen_hh, htab.cpp:1071).
    pub(crate) fn shard_items(&self, i: usize) -> impl Iterator<Item = (u64, u32)> + '_ {
        self.shards[i].slots.iter().filter(|&&s| s != 0).map(move |&s| {
            (
                ((s >> YAK_COUNTER_BITS) << YAK_COUNTER_BITS) | i as u64,
                (s & YAK_MAX_COUNT) as u32,
            )
        })
    }
}

/// Single-probe bloom filter over yak-hash keys, one level of the count
/// cascade used when the exact table would exceed the memory watchdog
/// (high-error-rate data, where the overwhelming majority of distinct k-mers
/// are error singletons that no downstream consumer can use).
///
/// One probe per key (not the classic k=3): a level's `test_and_set` is then
/// a SINGLE fetch_or, so concurrent occurrences of the same key observe a
/// total order — exactly the first one (plus false-positive riders) sees the
/// bit unset. That makes "key reached level j" deterministic for every key
/// with count >= j, which the cascade in `count_reads_keys_lim` relies on;
/// k=3 probes could interleave half-set and lose repeat keys
/// nondeterministically. The price is a higher false-positive rate (~fill
/// fraction) than a k=3 filter of the same size; false positives only admit
/// extra low-count keys into inert histogram bins, never drop real ones.
pub(crate) struct BloomSeen {
    words: Box<[AtomicU64]>,
    /// Word-index shift (words.len() is a power of two). The earlier
    /// multiply-shift into an arbitrary word count put a u128 multiply on
    /// every probe's address path and cost ~1.7x on the WFS-3 full count;
    /// at fitted sizes the pow2 rounding adds only a few percent of a level.
    shift: u32,
}

impl BloomSeen {
    /// Size for ~8 bits per expected distinct key. Undersizing only raises
    /// the false-positive rate; correctness never depends on the size.
    pub(crate) fn for_expected(n_distinct: u64) -> Self {
        let n_bits = n_distinct.saturating_mul(8).max(1 << 26);
        let n_words = (n_bits.div_ceil(64) as usize).next_power_of_two();
        // vec![0; n] lowers to alloc_zeroed; multi-GB allocations are mmap'd,
        // so bloom pages stay non-resident until a probe actually sets a bit.
        let v = vec![0u64; n_words];
        let words = {
            // AtomicU64 has the same size and alignment as u64.
            let mut v = std::mem::ManuallyDrop::new(v);
            let ptr = v.as_mut_ptr() as *mut AtomicU64;
            unsafe { Vec::from_raw_parts(ptr, v.len(), v.len()) }.into_boxed_slice()
        };
        BloomSeen { words, shift: 64 - n_words.trailing_zeros() }
    }

    pub(crate) fn approx_bytes(&self) -> usize {
        self.words.len() * 8
    }

    #[inline]
    fn probe(&self, key: u64) -> (&AtomicU64, u64) {
        let h = key.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        (&self.words[(h >> self.shift) as usize], 1u64 << (h & 63))
    }

    /// Mark `key` as seen; true when the probe bit was already set (probably
    /// seen before — false positives possible, false negatives never).
    #[inline]
    pub(crate) fn test_and_set(&self, key: u64) -> bool {
        let (w, bit) = self.probe(key);
        w.fetch_or(bit, Ordering::Relaxed) & bit != 0
    }

    #[inline]
    pub(crate) fn contains(&self, key: u64) -> bool {
        let (w, bit) = self.probe(key);
        w.load(Ordering::Relaxed) & bit != 0
    }

    /// Distinct inserted keys estimated from the fill fraction
    /// (k = 1: n = -m ln(1 - f)). Includes false-positive-free keys only —
    /// every SET bit came from a real insertion.
    pub(crate) fn estimated_distinct(&self) -> u64 {
        let set: u64 = self
            .words
            .iter()
            .map(|w| w.load(Ordering::Relaxed).count_ones() as u64)
            .sum();
        if set == 0 {
            return 0;
        }
        let n_bits = (self.words.len() * 64) as f64;
        let f = set as f64 / n_bits;
        if f >= 1.0 {
            return u64::MAX / 2;
        }
        (-n_bits * (1.0 - f).ln()) as u64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rand_keys(n: usize, seed: u64) -> Vec<u64> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let hi = x ^ (x >> 33);
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                hi << 12 | (x >> 52)
            })
            .collect()
    }

    #[test]
    fn insert_and_get_matches_oracle() {
        let keys = rand_keys(50_000, 7);
        let mut oracle = std::collections::HashMap::new();
        for w in keys.chunks(3) {
            for &k in w {
                *oracle.entry(k).or_insert(0u32) += 1;
            }
        }
        let ct = CountTable::new();
        ct.insert_batch(&keys);
        let frozen = ct.freeze();
        assert_eq!(frozen.distinct(), oracle.len() as u64);
        for (&k, &c) in &oracle {
            assert_eq!(frozen.get(k), c, "count of {k}");
        }
        assert_eq!(frozen.get(0xdeadbeefcafef00d), 0);
    }

    #[test]
    fn counts_saturate_at_yak_max() {
        let ct = CountTable::new();
        let key = 0x1234_5678_9abc_0001u64 | 5; // arbitrary shard bits
        let mut ins = ct.inserter();
        for _ in 0..(YAK_MAX_COUNT as usize + 10_000) {
            ins.add(key);
        }
        ins.flush();
        let frozen = ct.freeze();
        assert_eq!(frozen.get(key), YAK_MAX_COUNT as u32);
        let hist = frozen.histogram();
        assert_eq!(hist[YAK_MAX_COUNT as usize], 1);
    }

    #[test]
    fn keys_sharing_low_bits_share_shard() {
        // Same low 12 bits -> same shard; distinct high bits must still be
        // counted independently even after growth.
        let ct = CountTable::new();
        let base = 0x0BADu64;
        let keys: Vec<u64> = (0..20_000).map(|i| ((i as u64) << 32) | base).collect();
        ct.insert_batch(&keys);
        let frozen = ct.freeze();
        assert_eq!(frozen.distinct(), 20_000);
        for (i, _) in keys.iter().enumerate() {
            assert_eq!(frozen.get(keys[i]), 1);
        }
    }

    #[test]
    fn histogram_bins_counts() {
        let ct = CountTable::new();
        let ks = rand_keys(3, 99);
        let mut keys = Vec::new();
        for (i, &k) in ks.iter().enumerate() {
            for _ in 0..(i as u32 + 1) {
                keys.push(k);
            }
        }
        ct.insert_batch(&keys);
        let frozen = ct.freeze();
        let hist = frozen.histogram();
        assert_eq!(hist[0], 0, "count 0 is the empty-slot marker");
        assert_eq!(hist[1], 1);
        assert_eq!(hist[2], 1);
        assert_eq!(hist[3], 1);
        assert_eq!(hist.iter().sum::<u64>(), 3);
    }

    #[test]
    fn empty_table_queries_are_zero() {
        let ct = CountTable::new();
        let frozen = ct.freeze();
        assert_eq!(frozen.get(0), 0);
        assert_eq!(frozen.get(u64::MAX), 0);
        assert_eq!(frozen.distinct(), 0);
        assert!(frozen.histogram().iter().all(|&h| h == 0));
    }

    #[test]
    fn concurrent_batch_insert_matches_single_thread() {
        let mut keys = rand_keys(400_000, 4242);
        // Skew some keys heavily so multiplicities mix with batch boundaries.
        for i in 0..1000 {
            keys.push(keys[i]);
            keys.push(keys[i]);
        }
        let single = CountTable::new();
        single.insert_batch(&keys);

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(8)
            .build()
            .unwrap();
        let multi = CountTable::new();
        pool.install(|| {
            use rayon::prelude::*;
            keys.par_chunks(8192).map_init(
                || multi.inserter(),
                |ins, chunk| {
                    for &k in chunk {
                        ins.add(k);
                    }
                    ins.flush();
                },
            ).count();
        });

        let a = single.freeze();
        let b = multi.freeze();
        assert_eq!(a.distinct(), b.distinct());
        assert_eq!(a.histogram(), b.histogram());
        for (i, shard) in a.shards.iter().enumerate() {
            for &slot in &shard.slots {
                if slot != 0 {
                    let key = ((slot >> YAK_COUNTER_BITS) << YAK_COUNTER_BITS) | i as u64;
                    assert_eq!(a.get(key), b.get(key), "key {key}");
                }
            }
        }
    }

    #[test]
    fn bloom_no_false_negatives_and_low_fp() {
        let keys = rand_keys(200_000, 31337);
        let bf = BloomSeen::for_expected(keys.len() as u64);
        let mut repeats = 0u64;
        for (i, &k) in keys.iter().enumerate() {
            if bf.test_and_set(k) {
                repeats += 1;
            }
            // every distinct key's second look must hit
            assert!(bf.contains(k), "false negative at {i}");
        }
        // distinct keys were seen exactly once each: every test_and_set hit is
        // either a duplicated input key or a false positive; keep the total low
        let dup = keys.len() as u64 - {
            let mut sorted = keys.clone();
            sorted.sort_unstable();
            sorted.dedup();
            sorted.len() as u64
        };
        assert!(
            repeats - dup <= keys.len() as u64 / 20,
            "fp+dup {repeats} vs dup {dup}"
        );
    }

    #[test]
    fn slot_counter_tracks_capacity() {
        let ct = CountTable::new();
        ct.insert_batch(&rand_keys(100_000, 5));
        let slots = ct.total_slots();
        assert!(slots >= 100_000, "{slots}");
        assert_eq!(slots % N_SHARDS, 0);
        assert!(ct.total_len() <= slots);
    }
}

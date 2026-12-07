//! 2-bit packed read storage (DD-25), the Rust counterpart of hifiasm's
//! `R_INF`/`UC_Read`: each read's bases as 2-bit NT4 codes packed LSB-first
//! into `u64` words (32 bases per word), a CSR `offs` array of word offsets
//! and a plain `lens` array of read lengths. Sequences are 4.45GB of plain
//! `Vec<u8>` at full scale otherwise; packed they are ~1.1GB.
//!
//! Alphabet: the correction input is ACGT-only (himt-filter output; the C
//! cannot represent N in `R_INF` either — its 2-bit pack collapses it).
//! [`PackedStore::push`] asserts that; lowercase would silently round-trip
//! differently, so it is rejected rather than upcased.
//!
//! Mutations (phase 2 of each round) do NOT edit slots in place: reads shift
//! word offsets when their length changes, so the driver rebuilds a fresh
//! store per round from the decoded+corrected reads (uncorrected reads are
//! copied still-packed), which keeps the transient to old+new store (~2.2GB)
//! with the round's chain index already dropped.

/// ASCII base -> 2-bit code; anything but uppercase ACGT is a hard input
/// error (see module docs).
#[inline]
fn pack_code(b: u8) -> u64 {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => panic!("PackedStore: non-ACGT base {:?} (0x{:02x})", b as char, b),
    }
}

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// `[[b0,b1,b2,b3]; 256]`: the four bases encoded in one byte of a word
/// (base k of the quad sits at bits `2*k`).
const QUAD_LUT: [[u8; 4]; 256] = {
    let mut lut = [[0u8; 4]; 256];
    let mut q = 0usize;
    while q < 256 {
        let mut k = 0usize;
        while k < 4 {
            lut[q][k] = BASES[(q >> (2 * k)) & 3];
            k += 1;
        }
        q += 1;
    }
    lut
};

#[inline]
fn words_for(len: usize) -> usize {
    len.div_ceil(32)
}

/// Append `seq` as packed words to `words` (exactly `words_for(seq.len())`
/// words; the tail bits of the last word stay zero).
pub(crate) fn append_encoded(words: &mut Vec<u64>, seq: &[u8]) {
    words.reserve(words_for(seq.len()));
    let mut w = 0u64;
    let mut n = 0u32;
    for &b in seq {
        w |= pack_code(b) << (2 * n);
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

/// Encode `seq` into exactly `words_for(seq.len())` pre-zeroed words.
#[inline]
fn encode_into(words: &mut [u64], seq: &[u8]) {
    debug_assert_eq!(words.len(), words_for(seq.len()));
    let mut w = 0u64;
    let mut n = 0u32;
    let mut k = 0usize;
    for &b in seq {
        w |= pack_code(b) << (2 * n);
        n += 1;
        if n == 32 {
            words[k] = w;
            k += 1;
            w = 0;
            n = 0;
        }
    }
    if n > 0 {
        words[k] = w;
    }
}

/// Packed, append-only sequence table shared by every stage of a round.
#[derive(Debug, Default)]
pub struct PackedStore {
    words: Vec<u64>,
    /// `offs[i]` = word offset of read `i` (`offs` has `n_reads + 1` entries).
    offs: Vec<u32>,
    lens: Vec<u32>,
}

impl PackedStore {
    pub fn new() -> Self {
        PackedStore::default()
    }

    /// Pre-reserved store for `n_reads` reads totalling `total_bases` bases
    /// (the sum of per-read rounded-up words is what matters; passing the
    /// plain base total only under-reserves by < n_reads words, which then
    /// grow in place).
    pub fn with_capacity(n_reads: usize, total_bases: u64) -> Self {
        PackedStore {
            words: Vec::with_capacity(total_bases.div_ceil(32) as usize),
            offs: Vec::with_capacity(n_reads + 1),
            lens: Vec::with_capacity(n_reads),
        }
    }

    /// Pack a whole read set (tests, examples).
    pub fn from_seqs<'a, I: IntoIterator<Item = &'a [u8]>>(seqs: I) -> Self {
        let seqs = seqs.into_iter();
        let (lo, _) = seqs.size_hint();
        let mut s = PackedStore {
            words: Vec::new(),
            offs: Vec::with_capacity(lo + 1),
            lens: Vec::with_capacity(lo),
        };
        for seq in seqs {
            s.push(seq);
        }
        s
    }

    /// Rebuild from raw parts (driver phase 2): `lens` in read order, `words`
    /// the concatenation of each read's `words_for(len)` packed words.
    pub(crate) fn from_parts(words: Vec<u64>, lens: Vec<u32>) -> Self {
        let mut offs = Vec::with_capacity(lens.len() + 1);
        offs.push(0u32);
        let mut acc = 0u32;
        for &l in &lens {
            acc += words_for(l as usize) as u32;
            offs.push(acc);
        }
        debug_assert_eq!(acc as usize, words.len(), "word count mismatch");
        PackedStore { words, offs, lens }
    }

    /// Append one read.
    pub fn push(&mut self, seq: &[u8]) {
        append_encoded(&mut self.words, seq);
        if self.lens.is_empty() {
            self.offs.push(0);
        }
        self.lens.push(seq.len() as u32);
        self.offs.push(self.words.len() as u32);
    }

    /// Append every sequence in `seqs` in parallel. The per-read layout is
    /// fixed first (same offsets as repeated [`push`](Self::push)), then
    /// workers encode disjoint word ranges; the bytes are identical to the
    /// sequential path. Full-scale packing is ~4.45G base encodes and was a
    /// ~40s single-threaded prologue.
    pub fn push_all_parallel<S: AsRef<[u8]> + Sync>(&mut self, seqs: &[S], threads: usize) {
        if seqs.is_empty() {
            return;
        }
        if self.lens.is_empty() {
            self.offs.push(0);
        }
        let base = self.lens.len();
        let mut word_off = *self.offs.last().unwrap() as usize;
        self.lens.reserve(seqs.len());
        self.offs.reserve(seqs.len());
        for s in seqs {
            let l = s.as_ref().len();
            self.lens.push(l as u32);
            word_off += words_for(l);
            self.offs.push(word_off as u32);
        }
        self.words.resize(word_off, 0);

        // Each read writes only its own `offs[j]..offs[j+1]` range, so the
        // raw pointer shares the vector without aliasing (the per-read starts
        // are copied into a plain Vec so the worker closure has no raw
        // offset pointer).
        let starts: Vec<usize> =
            (base..base + seqs.len()).map(|j| self.offs[j] as usize).collect();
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
            .expect("build pack thread pool");
        pool.install(|| {
            use rayon::prelude::*;
            seqs.par_iter().zip(starts.par_iter()).for_each(|(s, &start)| {
                let seq = s.as_ref();
                let out = unsafe {
                    std::slice::from_raw_parts_mut(ptr.ptr().add(start), words_for(seq.len()))
                };
                encode_into(out, seq);
            });
        });
    }

    pub fn n_reads(&self) -> usize {
        self.lens.len()
    }

    /// Length of read `i` (in bases) — the packed analogue of `R_INF`'s
    /// length field, available without decoding.
    #[inline]
    pub fn len_of(&self, i: usize) -> usize {
        self.lens[i] as usize
    }

    /// Every read length, indexed by read id.
    #[inline]
    pub fn lens(&self) -> &[u32] {
        &self.lens
    }

    pub fn total_bases(&self) -> u64 {
        self.lens.iter().map(|&l| l as u64).sum()
    }

    /// The packed words of read `i` (phase-2 copy path; decodes via
    /// [`PackedStore::decode_into`] otherwise).
    pub(crate) fn packed_words(&self, i: usize) -> &[u64] {
        let s = self.offs[i] as usize;
        &self.words[s..s + words_for(self.lens[i] as usize)]
    }

    /// Decode read `i` into `buf` (replacing its contents; capacity is
    /// reused across calls).
    pub fn decode_into(&self, i: usize, buf: &mut Vec<u8>) {
        let l = self.lens[i] as usize;
        buf.clear();
        buf.resize(l, 0);
        if l == 0 {
            return;
        }
        let out = buf.as_mut_slice();
        let w0 = self.offs[i] as usize;
        let nw = words_for(l);
        let mut j = 0usize;
        for wi in 0..nw - 1 {
            let w = self.words[w0 + wi];
            for k in 0..8 {
                out[j..j + 4].copy_from_slice(&QUAD_LUT[(w >> (8 * k)) as usize & 0xff]);
                j += 4;
            }
        }
        // tail word: quads may run past the read end
        let w = self.words[w0 + nw - 1];
        for k in 0..8 {
            if j >= l {
                break;
            }
            let quad = &QUAD_LUT[(w >> (8 * k)) as usize & 0xff][..(l - j).min(4)];
            out[j..j + quad.len()].copy_from_slice(quad);
            j += quad.len();
        }
        debug_assert_eq!(j, l);
    }
}

/// Force the global allocator to return freed pages to the OS. The CLI binary
/// runs on mimalloc; `mi_collect(force=true)` purges its free segments, which
/// otherwise retain multi-GB spikes (the MIMALLOC_PURGE_DELAY=0 experiment
/// measured ~2.4GB of the round-0 peak as retention).
pub(crate) fn alloc_release() {
    unsafe {
        // anchor: taking libmimalloc_sys's address keeps its rlib (and the
        // native `-l mimalloc` from its build script) in the link so the
        // locally declared mi_collect resolves; freeing null is a no-op
        let _free: unsafe extern "C" fn(*mut core::ffi::c_void) = libmimalloc_sys::mi_free;
        mi_collect(true);
    }
}

unsafe extern "C" {
    fn mi_collect(force: bool);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rand_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        let mut s = Vec::with_capacity(len);
        for _ in 0..len {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s.push(BASES[(x >> 33) as usize & 3]);
        }
        s
    }

    #[test]
    fn round_trip_various_lengths() {
        let mut lens = vec![0usize, 1, 2, 3, 31, 32, 33, 63, 64, 65, 100, 1023, 1024, 1025];
        lens.push(16 * 1024 + 7);
        for (i, &l) in lens.iter().enumerate() {
            let seq = rand_seq(l, 0x1000 + i as u64);
            let store = PackedStore::from_seqs([&seq[..]]);
            assert_eq!(store.n_reads(), 1);
            assert_eq!(store.len_of(0), l);
            let mut buf = Vec::new();
            store.decode_into(0, &mut buf);
            assert_eq!(buf, seq, "length {l}");
        }
    }

    #[test]
    fn many_reads_keep_order() {
        let seqs: Vec<Vec<u8>> = (0..37usize).map(|i| rand_seq(50 + i * 13, i as u64 + 1)).collect();
        let store = PackedStore::from_seqs(seqs.iter().map(|s| s.as_slice()));
        assert_eq!(store.n_reads(), seqs.len());
        assert_eq!(store.total_bases() as usize, seqs.iter().map(|s| s.len()).sum::<usize>());
        let mut buf = Vec::new();
        for (i, s) in seqs.iter().enumerate() {
            store.decode_into(i, &mut buf);
            assert_eq!(&buf, s, "read {i}");
            assert_eq!(store.packed_words(i).len(), s.len().div_ceil(32));
        }
        assert_eq!(store.lens(), seqs.iter().map(|s| s.len() as u32).collect::<Vec<_>>());
    }

    #[test]
    fn decode_reuses_buffer_capacity() {
        let long = rand_seq(4096, 9);
        let short = rand_seq(10, 10);
        let store = PackedStore::from_seqs([&long[..], &short[..]]);
        let mut buf = Vec::new();
        store.decode_into(0, &mut buf);
        let cap = buf.capacity();
        store.decode_into(1, &mut buf);
        assert_eq!(buf, short);
        assert_eq!(buf.capacity(), cap);
    }

    #[test]
    fn from_parts_matches_push_layout() {
        let seqs: Vec<Vec<u8>> = (0..11usize).map(|i| rand_seq(30 + i * 17, i as u64 * 7 + 3)).collect();
        let a = PackedStore::from_seqs(seqs.iter().map(|s| s.as_slice()));
        let mut words = Vec::new();
        for s in &seqs {
            append_encoded(&mut words, s);
        }
        let lens: Vec<u32> = seqs.iter().map(|s| s.len() as u32).collect();
        let b = PackedStore::from_parts(words, lens);
        let mut buf = Vec::new();
        for i in 0..seqs.len() {
            a.decode_into(i, &mut buf);
            let da = buf.clone();
            b.decode_into(i, &mut buf);
            assert_eq!(da, buf);
            assert_eq!(&buf, &seqs[i]);
        }
    }

    #[test]
    fn parallel_push_matches_sequential() {
        let seqs: Vec<Vec<u8>> = (0..257usize).map(|i| rand_seq(i * 31 % 4096, i as u64 + 11)).collect();
        let mut a = PackedStore::new();
        for s in &seqs {
            a.push(s);
        }
        let mut b = PackedStore::new();
        b.push_all_parallel(&seqs, 8);
        assert_eq!(a.lens, b.lens);
        assert_eq!(a.offs, b.offs);
        assert_eq!(a.words, b.words);
        let mut buf = Vec::new();
        for (i, s) in seqs.iter().enumerate() {
            b.decode_into(i, &mut buf);
            assert_eq!(&buf, s, "read {i}");
        }
    }

    #[test]
    #[should_panic(expected = "non-ACGT")]
    fn rejects_n_base() {
        PackedStore::from_seqs([&b"ACGTN"[..]]);
    }

    #[test]
    #[should_panic(expected = "non-ACGT")]
    fn rejects_lowercase() {
        PackedStore::from_seqs([&b"acgt"[..]]);
    }
}

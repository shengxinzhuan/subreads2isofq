//! Bit-parallel (Myers) banded edit-distance aligner.
//!
//! Port of hifiasm 0.25.0's aligner from `Levenshtein_distance.h`. The band
//! width is `2*thre+1` bits; with `thre <= 31` the whole band fits in one u64
//! ("64" engine, `ed_core_64` at `:3116`), otherwise a `Vec<u64>` holds each
//! bit-vector ("infi" engine, `ed_infi_core` at `:2148`). Both engines share
//! one generic slice-based implementation here — for `thre <= 31` the slices
//! are one word long, which is exactly the C single-word algorithm.
//!
//! Conventions mirror the C code: the PATTERN (`pat`) is the bit-vector
//! direction (encoded in `Peq`, one bit per pattern diagonal cell), the TEXT
//! (`txt`) is consumed column by column. All public functions return an
//! [`Exz`] result; `err == i32::MAX` means "unaligned" (band abandoned or
//! early-rejected), see [`Exz::is_align`].

use crate::trace::{Op, Trace};

/// Maximum `thre` handled by the single-u64 engine (band width `2*thre+1`
/// must fit in 64 bits). Larger thresholds use the multi-word ("infi") engine.
pub const MAX_THRE_64: i32 = 31;

/// Largest `thre` the infi engine is expected to serve (hifiasm callers cap
/// the threshold well below this; larger values keep working as long as the
/// bit-vector allocation succeeds).
pub const MAX_THRE_INFI: i32 = 2047;

// ---------------------------------------------------------------------------
// Base encoding (hifiasm: `seq_nt4_table`, htab.cpp:17-26): A/a=0, C/c=1,
// G/g=2, T/t=U/u=3, everything else=4 (never sets Peq bits, always mismatches).
// ---------------------------------------------------------------------------

const fn build_nt4() -> [u8; 256] {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
}

static NT4: [u8; 256] = build_nt4();

#[inline]
fn base(b: u8) -> usize {
    NT4[b as usize] as usize
}

/// The 2-bit NT4 code of a base (`base()` as u8). Anything outside ACGTU
/// returns 4 — never matches in the aligner, so s-mer filters (DD-15) may map
/// it to any 2-bit value.
#[inline]
pub(crate) fn base4(b: u8) -> u8 {
    NT4[b as usize]
}

// ---------------------------------------------------------------------------
// Result (hifiasm: `bit_extz_t`, `Levenshtein_distance.h:778-787`)
// ---------------------------------------------------------------------------

/// Alignment result, equivalent of hifiasm's `bit_extz_t`. All coordinates
/// are INCLUSIVE and relative to the original input slices; `-1` when unset.
/// `err` is `i32::MAX` when unaligned (mirrors `clear_align`).
#[derive(Clone, Debug)]
pub struct Exz {
    /// Pattern start (inclusive); `-1` if unset/unrecovered.
    pub ps: i32,
    /// Pattern end (inclusive); `-1` if unset.
    pub pe: i32,
    /// Text start (inclusive).
    pub ts: i32,
    /// Text end (inclusive).
    pub te: i32,
    /// Error threshold the band was built with.
    pub thre: i32,
    /// Edit distance of the reported alignment; `i32::MAX` when unaligned.
    pub err: i32,
    /// Traceback cigar; empty unless `trace` was requested (and aligned).
    pub cigar: Trace,
}

impl Exz {
    fn new(thre: i32) -> Self {
        Exz {
            ps: -1,
            pe: -1,
            ts: -1,
            te: -1,
            thre,
            err: i32::MAX,
            cigar: Trace::default(),
        }
    }

    /// (hifiasm: `is_align`, `Levenshtein_distance.h:787`)
    #[inline]
    pub fn is_align(&self) -> bool {
        self.err <= self.thre
    }

    /// A pre-made "unaligned" result for DPs skipped by a provably-safe
    /// pre-filter (DD-15): identical to what the DP would have returned when
    /// it cannot succeed (`err == i32::MAX > thre`).
    #[inline]
    pub fn rejected(thre: i32) -> Self {
        Exz::new(thre)
    }
}

// ---------------------------------------------------------------------------
// Scratch buffers (hifiasm reuses `bit_extz_t.a`; here: reused `Vec<u64>`s)
// ---------------------------------------------------------------------------

/// Reusable bit-vector buffers for the aligner. Holds the five `Peq` blocks
/// (`5 * nword` words) plus `VP`/`VN`/`X`/`D0`/`HN`/`HP` (`nword` words each),
/// and the per-column traceback snapshot buffer (`5 * nword * tn` words when
/// tracing).
#[derive(Default)]
pub struct AlignerScratch {
    nword: usize,
    peq: Vec<u64>,
    vp: Vec<u64>,
    vn: Vec<u64>,
    x: Vec<u64>,
    d0: Vec<u64>,
    hn: Vec<u64>,
    hp: Vec<u64>,
    path: Vec<u64>,
    /// s-mer reject filter table (DD-15), reused across DP calls.
    pub smer: SmerSet,
}

/// Open-addressing set of masked 2-bit s-mer hashes (DD-15), reused across
/// filter invocations. Slots are (tag, epoch) pairs, so clearing is an epoch
/// bump (no per-call memset); stale slots are reclaimable, and the table is
/// reallocated only when cross-epoch occupancy gets high. Tags are the top 32
/// hash bits: a truly shared s-mer has an equal full hash, hence an equal tag,
/// so the filter can only produce false ACCEPTS (a DP that then fails), never
/// false rejects.
#[derive(Default)]
pub struct SmerSet {
    tag: Vec<u32>,
    epoch: Vec<u32>,
    cur: u32,
    occ: usize,
}

impl SmerSet {
    const INIT_CAP: usize = 4096;

    #[inline]
    fn slot(h: u64, mask: usize) -> usize {
        // Fibonacci hashing
        (h.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize & mask
    }

    fn fresh(&mut self, cap: usize) {
        self.tag = vec![0; cap];
        self.epoch = vec![0; cap];
        self.occ = 0;
    }

    fn clear(&mut self) {
        self.cur = self.cur.wrapping_add(1);
        if self.cur == 0 {
            self.epoch.fill(0);
            self.cur = 1;
        }
        if self.tag.is_empty() {
            self.fresh(Self::INIT_CAP);
        } else if self.occ * 2 >= self.tag.len() {
            // more than half the table touched by past epochs: reallocate so
            // probe chains stay short
            let cap = self.tag.len();
            self.fresh(cap);
        }
    }

    fn insert(&mut self, h: u64) {
        if self.occ + 1 > (self.tag.len() * 3) / 4 {
            // table (almost) full of current-epoch entries: double and rehash
            let ncap = (self.tag.len().max(Self::INIT_CAP)) * 2;
            let nmask = ncap - 1;
            let mut ntag = vec![0u32; ncap];
            let mut nep = vec![0u32; ncap];
            let mut nocc = 0;
            for i in 0..self.tag.len() {
                if self.epoch[i] == self.cur {
                    let h32 = self.tag[i];
                    let mut j = Self::slot(h32 as u64, nmask);
                    while nep[j] == self.cur {
                        j = (j + 1) & nmask;
                    }
                    nep[j] = self.cur;
                    ntag[j] = h32;
                    nocc += 1;
                }
            }
            self.tag = ntag;
            self.epoch = nep;
            self.occ = nocc;
        }
        let mask = self.tag.len() - 1;
        let h32 = (h >> 16) as u32;
        let mut i = Self::slot(h, mask);
        loop {
            if self.epoch[i] != self.cur {
                self.epoch[i] = self.cur;
                self.tag[i] = h32;
                self.occ += 1;
                return;
            }
            if self.tag[i] == h32 {
                return; // already present this epoch
            }
            i = (i + 1) & mask;
        }
    }

    fn contains(&self, h: u64) -> bool {
        if self.tag.is_empty() {
            return false;
        }
        let mask = self.tag.len() - 1;
        let h32 = (h >> 16) as u32;
        let mut i = Self::slot(h, mask);
        loop {
            if self.epoch[i] != self.cur {
                return false;
            }
            if self.tag[i] == h32 {
                return true;
            }
            i = (i + 1) & mask;
        }
    }

    /// Hash all s-mers of `pat` into the set, then probe the s-mers of `txt`.
    /// `code` maps bases to 2-bit values such that DP-equal bases share a code
    /// (the aligner's NT4, with the never-matching 4 clamped into range).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn build_and_probe(&mut self, pat: &[u8], txt: &[u8], s: usize, mask: u64) -> bool {
        self.clear();
        let code = |b: u8| crate::align::base4(b).min(3) as u64;
        let mut h = 0u64;
        for (i, &b) in pat.iter().enumerate() {
            h = ((h << 2) | code(b)) & mask;
            if i + 1 >= s {
                self.insert(h);
            }
        }
        let mut h = 0u64;
        for (i, &b) in txt.iter().enumerate() {
            h = ((h << 2) | code(b)) & mask;
            if i + 1 >= s && self.contains(h) {
                return true;
            }
        }
        false
    }
}

impl AlignerScratch {
    pub fn new() -> Self {
        Self::default()
    }

    fn set_nword(&mut self, nword: usize) {
        self.nword = nword;
        self.peq.resize(5 * nword, 0);
        self.vp.resize(nword, 0);
        self.vn.resize(nword, 0);
        self.x.resize(nword, 0);
        self.d0.resize(nword, 0);
        self.hn.resize(nword, 0);
        self.hp.resize(nword, 0);
    }

    /// Global alignment, full pattern vs full text
    /// (hifiasm: `ed_band_cal_global_64_w` / `ed_band_cal_global_infi_w`).
    pub fn global(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        global_impl(self, pat, txt, thre, trace)
    }

    /// Semi-global: text fully consumed, pattern end free
    /// (hifiasm: `ed_band_cal_semi_64_w` / `ed_band_cal_semi_infi_w`).
    pub fn semi(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        semi_impl(self, pat, txt, thre, trace)
    }

    /// Semi-global with the band starting on diagonal `abs_diag`
    /// (hifiasm: `ed_band_cal_semi_64_w_absent_diag` and its `_trace` wrapper).
    pub fn semi_absent_diag(
        &mut self,
        pat: &[u8],
        txt: &[u8],
        thre: i32,
        abs_diag: i32,
        trace: bool,
    ) -> Exz {
        semi_absent_diag_impl(self, pat, txt, thre, abs_diag, trace)
    }

    /// Extension from the left: pattern position 0 anchored, best (pe, te)
    /// tracked during the scan
    /// (hifiasm: `ed_band_cal_extension_64_0_w` / `ed_band_cal_extension_infi_0_w`).
    pub fn extension_0(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        extension_0_impl(self, pat, txt, thre, trace)
    }

    /// Extension from the right: both strings scanned from their ends
    /// (hifiasm: `ed_band_cal_extension_64_1_w` / `ed_band_cal_extension_infi_1_w`).
    pub fn extension_1(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        extension_1_impl(self, pat, txt, thre, trace)
    }

    /// Multi-word engine entry points. Identical to the non-`_infi`
    /// variants; named after hifiasm's `*_infi_w` functions. These also work
    /// for small `thre` (they just use one word per bit-vector).
    pub fn global_infi(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        global_impl(self, pat, txt, thre, trace)
    }

    pub fn semi_infi(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        semi_impl(self, pat, txt, thre, trace)
    }

    pub fn extension_0_infi(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        extension_0_impl(self, pat, txt, thre, trace)
    }

    pub fn extension_1_infi(&mut self, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
        extension_1_impl(self, pat, txt, thre, trace)
    }
}

/// Words per bit-vector for a band of width `2*thre+1`
/// (hifiasm: `ez->nword = ((bd>>6)+!!(bd&63))`, e.g. `:2199`).
#[inline]
fn nword_for(thre: i32) -> usize {
    if thre <= MAX_THRE_64 {
        1
    } else {
        ((((thre as usize) << 1) + 1) + 63) >> 6
    }
}

/// Shared input validation: on invalid input returns a ready-made `Exz` with
/// `err == i32::MAX` instead of panicking.
fn check_input(pat: &[u8], txt: &[u8], thre: i32) -> Option<Exz> {
    if !(0..=MAX_THRE_INFI).contains(&thre) || pat.is_empty() || txt.is_empty() {
        Some(Exz::new(thre))
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// Word-slice primitives
// ---------------------------------------------------------------------------

/// Read bit `b` of a little-endian word vector (bit 0 = word 0, LSB).
/// Out-of-range bits read as 0 — the C code only reads them after undefined
/// `>> 64` shifts when the caller passes inconsistent parameters; this port
/// returns 0 there instead of reading garbage.
#[inline]
fn get_bit(v: &[u64], b: usize) -> i32 {
    let w = b >> 6;
    if w >= v.len() {
        0
    } else {
        ((v[w] >> (b & 63)) & 1) as i32
    }
}

/// `get_bit` with an i32 index; negative indexes read as 0 (same rationale).
#[inline]
fn bit_at(v: &[u64], b: i32) -> i32 {
    if b < 0 {
        0
    } else {
        get_bit(v, b as usize)
    }
}

/// Set bits `[0, l)` and clear everything above
/// (hifiasm: `w_infi_set_bit_lsub`, `Levenshtein_distance.h:2136-2140`).
fn set_bits_lsub(v: &mut [u64], l: usize) {
    v.fill(0);
    let full = l >> 6;
    for w in v.iter_mut().take(full) {
        *w = u64::MAX;
    }
    if full < v.len() && (l & 63) != 0 {
        v[full] = (1u64 << (l & 63)) - 1;
    }
}

/// Shift a word vector right by one bit across word boundaries, bringing in
/// zero at the top (hifiasm: `ed_infi_post_Peq`, `:2176-2189`, applied to the
/// four real `Peq` blocks only — block 4, "N", is always zero).
/// Words are processed low to high so the carry out of each higher word is
/// read before that word is overwritten.
fn shift_right_1(v: &mut [u64]) {
    let n = v.len();
    for w in 0..n {
        let carry = if w + 1 < n { v[w + 1] << 63 } else { 0 };
        v[w] = (v[w] >> 1) | carry;
    }
}

/// One Myers column update over `nword`-wide bit-vectors.
///
/// hifiasm: single word `ed_core_64` (`:3116-3125`); multi-word
/// `ed_infi_core` (`:2148-2173`) — the multi-word version below is a direct
/// generalization: the `D0` addition ripples carries across words
/// (`w_self_add_sin`, `:2145-2146`) and the `D0 >> 1` shift ripples across
/// words in the second, high-to-low loop.

/// Thread-local DP-engine counters (driver drains them per read): number of
/// column-engine invocations and total text columns walked. Cheap enough for
/// the hot loop (one Cell update per call / per column).
pub(crate) mod astats {
    use std::cell::Cell;
    thread_local! {
        pub static DP_CALLS: Cell<u64> = const { Cell::new(0) };
        pub static DP_COLS: Cell<u64> = const { Cell::new(0) };
    }
    pub fn drain() -> (u64, u64) {
        (DP_CALLS.with(|c| c.replace(0)), DP_COLS.with(|c| c.replace(0)))
    }
}

#[allow(clippy::too_many_arguments)]
fn ed_core(
    peq_all: &[u64],
    c: usize,
    vp: &mut [u64],
    vn: &mut [u64],
    x: &mut [u64],
    d0: &mut [u64],
    hn: &mut [u64],
    hp: &mut [u64],
) {
    let nword = vp.len();
    let peq = &peq_all[c * nword..(c + 1) * nword];
    let mut ad: u64 = 0; // carry across words for the VP + (X & VP) addition
    for w in 0..nword {
        x[w] = peq[w] | vn[w];
        let mut t = x[w] & vp[w];
        let (s1, c1) = t.overflowing_add(vp[w]);
        let (s2, c2) = s1.overflowing_add(ad);
        t = s2;
        ad = u64::from(c1 | c2);
        d0[w] = (t ^ vp[w]) | x[w];
        hn[w] = vp[w] & d0[w];
        hp[w] = vn[w] | !(vp[w] | d0[w]);
    }
    ad = 0; // shift carry coming from the higher word
    for w in (0..nword).rev() {
        x[w] = (d0[w] >> 1) | ad;
        ad = d0[w] << 63;
        vn[w] = x[w] & hp[w];
        vp[w] = hn[w] | !(x[w] | hp[w]);
    }
}

// ---------------------------------------------------------------------------
// Forward pass
// ---------------------------------------------------------------------------

/// Per-column hit-tracking callback (extension modes).
type TrackFn<'a, T> = dyn FnMut(&mut T, i32, i32, &[u64], &[u64], &[u64], &[u64]) + 'a;

/// Append one traceback snapshot (five single-word vectors) without the
/// per-column capacity check: the caller reserved `5 * tn` words up front.
///
/// # Safety
/// `path.capacity() - path.len() >= 5` must hold (guaranteed by the reserve
/// in the column engines before any append).
#[inline]
fn push_col5(path: &mut Vec<u64>, d0: u64, vp: u64, vn: u64, hp: u64, hn: u64) {
    debug_assert!(path.capacity() - path.len() >= 5);
    unsafe {
        let len = path.len();
        let p = path.as_mut_ptr().add(len);
        p.write(d0);
        p.add(1).write(vp);
        p.add(2).write(vn);
        p.add(3).write(hp);
        p.add(4).write(hn);
        path.set_len(len + 5);
    }
}

/// Multi-word variant of [`push_col5`]: append five `nword`-wide vectors.
///
/// # Safety
/// `path.capacity() - path.len() >= 5 * nword` must hold.
#[inline]
fn push_col_n(path: &mut Vec<u64>, parts: [&[u64]; 5]) {
    let total: usize = parts.iter().map(|p| p.len()).sum();
    debug_assert!(path.capacity() - path.len() >= total);
    unsafe {
        let mut len = path.len();
        let base = path.as_mut_ptr();
        for p in parts {
            std::ptr::copy_nonoverlapping(p.as_ptr(), base.add(len), p.len());
            len += p.len();
        }
        path.set_len(len);
    }
}

/// Band initialization, mirroring the seeding prologue of each C function:
/// pattern block seeding starts at bit `seed_off` for `seed_cnt` pattern
/// bases; `VN` gets bits `[0, vn_l)`; `VP` gets bits `[0, vp_l)` and, when
/// `vp_xor_vn` is set (global-style inits), is XORed with `VN` afterwards —
/// the C writes `VP = ((1<<((thre<<1)+1))-1) ^ VN` there but leaves `VP = 0`
/// for the semi-style inits; `err`/`i_bd` are the running error and the next
/// pattern index to seed.
struct BandInit {
    seed_off: i32,
    seed_cnt: i32,
    vn_l: i32,
    vp_l: i32,
    vp_xor_vn: bool,
    err: i32,
    i_bd: i32,
}

/// Run the column loop: `tn` columns of `ed_core` over the text, reseeding
/// `Peq` between columns exactly like the C `while (i < tn0) { ... }` +
/// final-column structure (reseed happens only between columns, never after
/// the last one). Returns the running `err` after the last column, or `None`
/// if the band was abandoned (`err > 3*thre`, `cut = thre + (thre<<1)`).
///
/// `rev` walks both strings from their ends (extension_1): column `i`
/// consumes `txt[tidx - i]`, and pattern index `k` is `pat[pidx - k]`.
/// `pidx`/`tidx` are therefore the PRE-CLAMP pattern/text ends for
/// extension_1 (hifiasm saves `ez->pe`/`ez->te` before clamping `pn`/`tn`),
/// and simply `pn - 1`/`tn - 1` for the other modes.
///
/// `track` is invoked after the error check of every column with the current
/// `(i, err)` and the VP/VN/HP/HN vectors, for the extension-mode hit logic;
/// `tracking` says whether the caller's closure does anything (false for the
/// global/semi no-op closures, letting the single-word fast path skip the
/// indirect call entirely).
#[allow(clippy::too_many_arguments)]
fn run_columns<T>(
    sc: &mut AlignerScratch,
    pat: &[u8],
    txt: &[u8],
    pn: i32,
    tn: i32,
    pidx: i32,
    tidx: i32,
    thre: i32,
    init: BandInit,
    rev: bool,
    trace: bool,
    state: &mut T,
    track: &mut TrackFn<T>,
    tracking: bool,
) -> Option<i32> {
    if sc.nword == 1 && !FORCE_GENERIC.load(std::sync::atomic::Ordering::Relaxed) {
        return run_columns_1(sc, pat, txt, pn, tn, pidx, tidx, thre, init, rev, trace, state, track, tracking);
    }
    run_columns_n(sc, pat, txt, pn, tn, pidx, tidx, thre, init, rev, trace, state, track, tracking)
}

/// Test hook: force the generic column engine even for `nword == 1`, so the
/// single-word fast path can be differentially tested against it. Relaxed —
/// purely a branch hint, never a correctness fence.
static FORCE_GENERIC: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Single-word (thre <= 31) specialization of [`run_columns_n`]: the band
/// state lives in registers, `Peq` in a 5-word stack array, and the per-column
/// bookkeeping (slices, bounds checks, the no-op tracking closure) is gone.
/// Semantics are identical to the generic engine — the differential test
/// `fast_path_matches_generic` asserts it — including the final-column
/// write-back into the scratch vectors that the callers' score sweeps read.
#[allow(clippy::too_many_arguments)]
fn run_columns_1<T>(
    sc: &mut AlignerScratch,
    pat: &[u8],
    txt: &[u8],
    pn: i32,
    tn: i32,
    pidx: i32,
    tidx: i32,
    thre: i32,
    init: BandInit,
    rev: bool,
    trace: bool,
    state: &mut T,
    track: &mut TrackFn<T>,
    tracking: bool,
) -> Option<i32> {
    let cut = thre + (thre << 1);
    let tn0 = tn - 1;
    astats::DP_CALLS.with(|c| c.set(c.get() + 1));

    if trace {
        sc.path.clear();
        sc.path.reserve(5 * tn.max(0) as usize);
    }

    // Seed Peq (single word: pattern bits stay below 2*thre+1 <= 63).
    let mut peq = [0u64; 5];
    for (bit, j) in (init.seed_off..).zip(0..init.seed_cnt) {
        let pb = if rev {
            base(pat[(pidx - j) as usize])
        } else {
            base(pat[j as usize])
        };
        if pb < 4 {
            debug_assert!(bit < 64);
            peq[pb] |= 1u64 << bit;
        }
    }

    let mask = |l: i32| {
        if l <= 0 {
            0
        } else {
            debug_assert!(l < 64);
            (1u64 << l) - 1
        }
    };
    let mut vn = mask(init.vn_l);
    let mut vp = mask(init.vp_l);
    if init.vp_xor_vn {
        vp ^= vn;
    }

    let reseed_bit = (thre << 1) as u64;
    let mut err = init.err;
    let mut i_bd = init.i_bd;
    let mut i: i32 = 0;
    let mut cols: u64 = 0;
    loop {
        let tc = if rev {
            txt[(tidx - i) as usize]
        } else {
            txt[i as usize]
        };
        // ed_core, single word: both carry chains are no-ops with nword == 1
        // (the VP + (X & VP) carry-out feeds only the nonexistent next word).
        let x = peq[base(tc)] | vn;
        let t = x & vp;
        let (s1, _carry) = t.overflowing_add(vp);
        let d0 = (s1 ^ vp) | x;
        let hn = vp & d0;
        let hp = vn | !(vp | d0);
        let x2 = d0 >> 1; // shift-in from the (nonexistent) higher word is 0
        let vn2 = x2 & hp;
        let vp2 = hn | !(x2 | hp);
        vp = vp2;
        vn = vn2;
        cols += 1;

        if d0 & 1 == 0 {
            err += 1;
            if err > cut {
                astats::DP_COLS.with(|c| c.set(c.get() + cols));
                return None;
            }
        }

        if i == tn0 {
            // Final column: snapshot only, no reseed and no hit tracking.
            if trace {
                push_col5(&mut sc.path, d0, vp, vn, hp, hn);
            }
            // Write the final state back for the callers' score sweeps and
            // trace recovery (the generic engine keeps these in `sc`).
            sc.peq[..5].copy_from_slice(&peq);
            sc.x[0] = x2;
            sc.d0[0] = d0;
            sc.hn[0] = hn;
            sc.hp[0] = hp;
            sc.vn[0] = vn;
            sc.vp[0] = vp;
            break;
        }

        if tracking {
            let (vps, vns, hps, hns) = ([vp], [vn], [hp], [hn]);
            track(state, i, err, &vps, &vns, &hps, &hns);
        }
        if trace {
            push_col5(&mut sc.path, d0, vp, vn, hp, hn);
        }

        // Reseed: shift the four real Peq blocks down one bit, inject the
        // next pattern base at bit (thre<<1).
        peq[0] >>= 1;
        peq[1] >>= 1;
        peq[2] >>= 1;
        peq[3] >>= 1;
        i += 1;
        i_bd += 1;
        let c = if i_bd < pn {
            if rev {
                base(pat[(pidx - i_bd) as usize])
            } else {
                base(pat[i_bd as usize])
            }
        } else {
            4
        };
        if c < 4 {
            peq[c] |= 1u64 << reseed_bit;
        }
    }
    astats::DP_COLS.with(|c| c.set(c.get() + cols));
    Some(err)
}

/// The generic (nword >= 1) column engine; see [`run_columns`].
#[allow(clippy::too_many_arguments)]
fn run_columns_n<T>(
    sc: &mut AlignerScratch,
    pat: &[u8],
    txt: &[u8],
    pn: i32,
    tn: i32,
    pidx: i32,
    tidx: i32,
    thre: i32,
    init: BandInit,
    rev: bool,
    trace: bool,
    state: &mut T,
    track: &mut TrackFn<T>,
    tracking: bool,
) -> Option<i32> {
    let nword = sc.nword;
    let cut = thre + (thre << 1);
    let tn0 = tn - 1;

    sc.peq.fill(0);
    sc.vp.fill(0);
    sc.vn.fill(0);
    sc.x.fill(0);
    sc.d0.fill(0);
    sc.hn.fill(0);
    sc.hp.fill(0);
    sc.path.clear();
    if trace {
        sc.path.reserve(5 * nword * tn.max(0) as usize);
    }

    // Seed Peq: pattern base j lands at bit (seed_off + j); N (base 4) never
    // sets a bit (hifiasm zeroes Peq[4] after seeding, e.g. `:3138`, `:2213`).
    for (bit, j) in (init.seed_off..).zip(0..init.seed_cnt) {
        let pb = if rev {
            base(pat[(pidx - j) as usize])
        } else {
            base(pat[j as usize])
        };
        if pb < 4 {
            let b = bit as usize;
            sc.peq[pb * nword + (b >> 6)] |= 1u64 << (b & 63);
        }
    }

    set_bits_lsub(&mut sc.vn, init.vn_l as usize);
    set_bits_lsub(&mut sc.vp, init.vp_l as usize);
    if init.vp_xor_vn {
        for w in 0..nword {
            sc.vp[w] ^= sc.vn[w];
        }
    }

    let reseed_bit = (thre << 1) as usize;
    let mut err = init.err;
    let mut i_bd = init.i_bd;
    let mut i: i32 = 0;
    loop {
        let tc = if rev {
            txt[(tidx - i) as usize]
        } else {
            txt[i as usize]
        };
        ed_core(
            &sc.peq,
            base(tc),
            &mut sc.vp,
            &mut sc.vn,
            &mut sc.x,
            &mut sc.d0,
            &mut sc.hn,
            &mut sc.hp,
        );
        if sc.d0[0] & 1 == 0 {
            err += 1;
            if err > cut {
                return None;
            }
        }


        if i == tn0 {
            // final column: snapshot only, no reseed and no hit tracking
            // (hifiasm runs the tracking block inside `while (i < tn0)`)
            if trace {
                push_col_n(&mut sc.path, [&sc.d0, &sc.vp, &sc.vn, &sc.hp, &sc.hn]);
            }
            break;
        }

        if tracking {
            track(state, i, err, &sc.vp, &sc.vn, &sc.hp, &sc.hn);
        }

        if trace {
            push_col_n(&mut sc.path, [&sc.d0, &sc.vp, &sc.vn, &sc.hp, &sc.hn]);
        }

        // Reseed between columns: shift all four real Peq blocks down by one
        // bit, then inject pattern base i_bd at bit (thre<<1).
        for b in 0..4 {
            let off = b * nword;
            shift_right_1(&mut sc.peq[off..off + nword]);
        }
        i += 1;
        i_bd += 1;
        let c = if i_bd < pn {
            if rev {
                base(pat[(pidx - i_bd) as usize])
            } else {
                base(pat[i_bd as usize])
            }
        } else {
            4
        };
        if c < 4 {
            sc.peq[c * nword + (reseed_bit >> 6)] |= 1u64 << (reseed_bit & 63);
        }
    }
    Some(err)
}

// ---------------------------------------------------------------------------
// Traceback (hifiasm: `gen_trace`, `Levenshtein_distance.h:903-985`)
// ---------------------------------------------------------------------------

/// Backtrace the stored per-column snapshots (5 vectors per column:
/// D0, VP, VN, HP, HN — `nword` words each) into `ez.cigar`.
///
/// * `pl` — real pattern length, for the `ps` validity check.
/// * `ptrim` — `thre` for global/extension, `0` for semi, `abs_diag` for
///   absent-diagonal semi.
/// * `reverse` — reverse the run order at the end (the backtrace walks from
///   the last column backwards).
fn gen_trace(
    ez: &mut Exz,
    pl: i32,
    thre: i32,
    ptrim: i32,
    reverse: bool,
    path: &[u64],
    nword: usize,
) {
    if ez.err > ez.thre {
        return;
    }
    let tn = ez.te + 1 - ez.ts;
    if tn <= 0 {
        return;
    }
    let bd = (thre << 1) + 1;
    let pn = tn + (thre << 1); // derived pattern span, as in the C
    let bs = 5 * nword;
    let mut poff = ez.pe;
    let mut sft = bd - (pn - ez.pe - ptrim);
    let mut i = tn;
    let low = bd - 1;
    let mut cur = ez.err;
    let mut pd: i32 = -1;
    let mut pdn: i32 = 0;
    let mut cigar = Trace::default();

    #[inline]
    fn flush(cigar: &mut Trace, pd: i32, pdn: i32) {
        if pdn > 0 {
            cigar.push(Op::from_code(pd), pdn as u32);
        }
    }

    while i > 0 && cur > 0 {
        let off = ((i - 1) as usize) * bs;
        let d0 = &path[off..off + nword];
        let vp = &path[off + nword..off + 2 * nword];
        let vn = &path[off + 2 * nword..off + 3 * nword];
        let hp = &path[off + 3 * nword..off + 4 * nword];
        let hn = &path[off + 4 * nword..off + 5 * nword];

        let d = cur - ((!bit_at(d0, sft)) & 1);
        let mut d_code = 0;
        let mut min = d;
        if sft != low {
            let h = cur + bit_at(hn, sft) - bit_at(hp, sft);
            if h + 1 == cur && h <= min {
                min = h;
                d_code = 3; // "more text" (deletion w.r.t. text)
            }
        }
        if sft != 0 {
            let v = cur + bit_at(vn, sft - 1) - bit_at(vp, sft - 1);
            if v + 1 == cur && v <= min {
                min = v;
                d_code = 2; // "more pattern" (insertion w.r.t. text)
            }
        }
        if d_code == 0 {
            if d != cur {
                d_code = 1; // substitution (d == cur is a match)
            }
            i -= 1;
            poff -= 1;
        } else if d_code == 2 {
            sft -= 1;
            poff -= 1;
        } else {
            i -= 1;
            sft += 1;
        }

        if d_code == pd {
            pdn += 1;
        } else {
            flush(&mut cigar, pd, pdn);
            pd = d_code;
            pdn = 1;
        }
        cur = min;
    }

    if i > 0 {
        // remaining prefix is one all-match run
        let d_code = 0;
        poff -= i;
        if d_code == pd {
            pdn += i;
        } else {
            flush(&mut cigar, pd, pdn);
            pd = d_code;
            pdn = i;
        }
    }

    poff += 1;
    if ez.ps < 0 || ez.ps >= pl {
        // ps unavailable: recover from the backtrace
        ez.ps = poff;
    } else if poff > ez.ps {
        let d_code = 2;
        let n = poff - ez.ps;
        if d_code == pd {
            pdn += n;
        } else {
            flush(&mut cigar, pd, pdn);
            pd = d_code;
            pdn = n;
        }
    }
    flush(&mut cigar, pd, pdn);

    if reverse {
        cigar.runs.reverse();
    }
    ez.cigar = cigar;
}

// ---------------------------------------------------------------------------
// Modes
// ---------------------------------------------------------------------------

/// hifiasm: `ed_band_cal_global_64_w` (`:3127-3174`),
/// `ed_band_cal_global_infi_w` (`:2191-2254`).
fn global_impl(sc: &mut AlignerScratch, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    if let Some(ez) = check_input(pat, txt, thre) {
        return ez;
    }
    let mut ez = Exz::new(thre);
    let (pn, tn) = (pat.len() as i32, txt.len() as i32);
    ez.ps = 0;
    ez.ts = 0;
    // Early reject (hifiasm `:3130`): with |pn - tn| <= thre every sweep bit
    // index stays below 2*thre, so no further size guards are needed.
    if pn > tn + thre || tn > pn + thre {
        return ez;
    }
    sc.set_nword(nword_for(thre));
    let init = BandInit {
        seed_off: thre,
        seed_cnt: (thre + 1).min(pn),
        vn_l: thre,
        vp_l: (thre << 1) + 1,
        vp_xor_vn: true,
        err: thre,
        i_bd: thre,
    };
    let mut err = match run_columns(
        sc,
        pat,
        txt,
        pn,
        tn,
        pn - 1,
        tn - 1,
        thre,
        init,
        false,
        trace,
        &mut (),
        &mut |_, _, _, _, _, _, _| {},
        false,
    ) {
        Some(e) => e,
        None => return ez,
    };
    // Final score sweep: walk VP/VN bits from diagonal (tn-1-thre) up to the
    // pattern end. (The C shifts VP/VN destructively; a bit-index walk is
    // equivalent and does not destroy the vectors.)
    let mut site = tn - 1 - thre;
    let cutoff = pn - 1;
    let mut i = 0;
    while site < cutoff {
        err += get_bit(&sc.vp, i as usize) - get_bit(&sc.vn, i as usize);
        i += 1;
        site += 1;
    }
    if site == cutoff && err <= thre {
        ez.err = err;
        ez.pe = pn - 1;
        ez.te = tn - 1;
    }
    if trace {
        gen_trace(&mut ez, pn, thre, thre, true, &sc.path, sc.nword);
    }
    ez
}

/// hifiasm: `ed_band_cal_semi_64_w` (`:3176-3223`),
/// `ed_band_cal_semi_infi_w` (`:2256-2321`).
///
/// NOTE: the C early reject uses `cut = 3*thre` here (not the `thre` bound of
/// global); that is mirrored faithfully.
fn semi_impl(sc: &mut AlignerScratch, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    if let Some(ez) = check_input(pat, txt, thre) {
        return ez;
    }
    let mut ez = Exz::new(thre);
    let (pn, tn) = (pat.len() as i32, txt.len() as i32);
    ez.ps = -1;
    ez.pe = -1;
    ez.ts = 0;
    ez.te = tn - 1;
    let cut = thre + (thre << 1);
    if pn > tn + cut || tn > pn + cut {
        return ez;
    }
    sc.set_nword(nword_for(thre));
    let init = BandInit {
        seed_off: 0,
        seed_cnt: ((thre << 1) + 1).min(pn),
        vn_l: 0,
        vp_l: 0,
        vp_xor_vn: false,
        err: 0,
        i_bd: thre << 1,
    };
    let mut err = match run_columns(
        sc,
        pat,
        txt,
        pn,
        tn,
        pn - 1,
        tn - 1,
        thre,
        init,
        false,
        trace,
        &mut (),
        &mut |_, _, _, _, _, _, _| {},
        false,
    ) {
        Some(e) => e,
        None => return ez,
    };
    // Final sweep over the pattern-end diagonals, with the ungap tie-break.
    let site = tn - 1;
    let ai = pn - tn;
    let mut uge = i32::MAX;
    if err <= thre && err <= ez.err {
        ez.err = err;
        ez.pe = site;
    }
    let mut i = 0;
    while i < ai {
        err += get_bit(&sc.vp, i as usize) - get_bit(&sc.vn, i as usize);
        i += 1;
        if err <= thre && err <= ez.err {
            ez.err = err;
            ez.pe = site + i;
        }
        if i == thre {
            uge = err;
        }
    }
    if uge <= thre && uge == ez.err {
        ez.pe = site + thre;
    }
    if trace && ez.is_align() {
        gen_trace(&mut ez, pn, thre, 0, true, &sc.path, sc.nword);
    }
    ez
}

/// hifiasm: `ed_band_cal_semi_64_w_absent_diag` (`:3727-3776`) and the sweep
/// of the generic `ed_band_cal_semi_##sf##_w_absent_diag` (`:1975-2039`).
fn semi_absent_diag_impl(
    sc: &mut AlignerScratch,
    pat: &[u8],
    txt: &[u8],
    thre: i32,
    abs_diag: i32,
    trace: bool,
) -> Exz {
    if let Some(ez) = check_input(pat, txt, thre) {
        return ez;
    }
    let mut ez = Exz::new(thre);
    let (pn, tn) = (pat.len() as i32, txt.len() as i32);
    ez.ps = -1;
    ez.pe = -1;
    ez.ts = 0;
    ez.te = tn - 1;
    if !(0..=((thre << 1) + 1)).contains(&abs_diag) {
        return ez;
    }
    let cut = thre + (thre << 1);
    if pn > tn + cut || tn > pn + cut {
        return ez;
    }
    sc.set_nword(nword_for(thre));
    let init = BandInit {
        seed_off: abs_diag,
        seed_cnt: (((thre << 1) + 1) - abs_diag).min(pn),
        vn_l: abs_diag,
        vp_l: 0,
        vp_xor_vn: false,
        err: abs_diag,
        i_bd: (thre << 1) - abs_diag,
    };
    let mut err = match run_columns(
        sc,
        pat,
        txt,
        pn,
        tn,
        pn - 1,
        tn - 1,
        thre,
        init,
        false,
        trace,
        &mut (),
        &mut |_, _, _, _, _, _, _| {},
        false,
    ) {
        Some(e) => e,
        None => return ez,
    };
    let mut site = tn - 1 - abs_diag;
    let ai = pn - tn + abs_diag;
    let mut uge = i32::MAX;
    let mut i = 0;
    while site < 0 && i < ai {
        err += get_bit(&sc.vp, i as usize) - get_bit(&sc.vn, i as usize);
        i += 1;
        site += 1;
    }
    if err <= thre && err <= ez.err {
        ez.err = err;
        ez.pe = site;
    }
    site -= i;
    while i < ai {
        err += get_bit(&sc.vp, i as usize) - get_bit(&sc.vn, i as usize);
        i += 1;
        if err <= thre && err <= ez.err {
            ez.err = err;
            ez.pe = site + i;
        }
        if i == thre {
            uge = err;
        }
    }
    if uge <= thre && uge == ez.err {
        ez.pe = site + thre;
    }
    if trace && ez.is_align() {
        gen_trace(&mut ez, pn, thre, abs_diag, true, &sc.path, sc.nword);
    }
    ez
}

/// Per-column best-hit tracking shared by the extension modes
/// (hifiasm: the `tmp_e` block in `ed_band_cal_extension_64_0_w` at `:3250-3268`
/// and `ed_band_cal_extension_64_1_w` at `:3323-3340`).
struct ExtTrack<'a> {
    ez: &'a mut Exz,
    thre: i32,
    pe: i32,
    tmp_e: i32,
}

/// Compute the per-column best error at the fixed pattern end `st.pe`,
/// returning the new best error when it improves on `st.ez.err` and is within
/// threshold. The callers assign the mode-specific coordinates (extension_0
/// records (pe, te), extension_1 records (ps, ts) — hifiasm `:3264-3266` vs
/// `:3337-3339`).
#[allow(clippy::too_many_arguments)]
fn track_ext(
    st: &mut ExtTrack,
    i: i32,
    err: i32,
    vp: &[u64],
    vn: &[u64],
    hp: &[u64],
    hn: &[u64],
) -> Option<i32> {
    let poff = i - st.thre;
    let mut k = i + st.thre - st.pe;
    if k < 0 {
        return None;
    }
    if st.tmp_e == i32::MAX {
        // first hit at this pattern end: full sweep of bits [0, pe-poff)
        st.tmp_e = err;
        let mut kk = 0;
        let mut poff = poff;
        while poff < st.pe {
            st.tmp_e += get_bit(vp, kk as usize) - get_bit(vn, kk as usize);
            poff += 1;
            kk += 1;
        }
    } else {
        // incremental update from the HP/HN bits
        k = (st.thre << 1) - k;
        if k >= 0 {
            st.tmp_e += get_bit(hp, k as usize) - get_bit(hn, k as usize);
        }
    }
    if st.tmp_e <= st.thre && st.tmp_e < st.ez.err {
        Some(st.tmp_e)
    } else {
        None
    }
}

/// hifiasm: `ed_band_cal_extension_64_0_w` (`:3225-3295`),
/// `ed_band_cal_extension_infi_0_w` (`:2323-2420`).
fn extension_0_impl(sc: &mut AlignerScratch, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    if let Some(ez) = check_input(pat, txt, thre) {
        return ez;
    }
    let mut ez = Exz::new(thre);
    let (mut pn, mut tn) = (pat.len() as i32, txt.len() as i32);
    ez.ps = 0;
    ez.ts = 0;
    ez.pe = -1;
    ez.te = -1;
    if pn > tn + thre {
        pn = tn + thre;
    } else if tn > pn + thre {
        tn = pn + thre;
    }
    sc.set_nword(nword_for(thre));
    let init = BandInit {
        seed_off: thre,
        seed_cnt: (thre + 1).min(pn),
        vn_l: thre,
        vp_l: (thre << 1) + 1,
        vp_xor_vn: true,
        err: thre,
        i_bd: thre,
    };
    let mut st = ExtTrack {
        ez: &mut ez,
        thre,
        pe: pn - 1,
        tmp_e: i32::MAX,
    };
    let mut err = match run_columns(
        sc,
        pat,
        txt,
        pn,
        tn,
        pn - 1,
        tn - 1,
        thre,
        init,
        false,
        trace,
        &mut st,
        &mut |st, i, err, vp, vn, hp, hn| {
            if let Some(e) = track_ext(st, i, err, vp, vn, hp, hn) {
                st.ez.err = e;
                st.ez.pe = st.pe;
                st.ez.te = i;
            }
        },
        true,
    ) {
        Some(e) => e,
        None => return ez,
    };
    let mut site = tn - 1 - thre;
    let cutoff = pn - 1;
    let mut i = 0;
    while site < cutoff {
        err += get_bit(&sc.vp, i as usize) - get_bit(&sc.vn, i as usize);
        i += 1;
        site += 1;
        if err <= thre && err < ez.err {
            ez.err = err;
            ez.pe = site;
            ez.te = tn - 1;
        }
    }
    if err <= thre && err < ez.err {
        ez.err = err;
        ez.pe = site;
        ez.te = tn - 1;
    }
    if trace && ez.is_align() {
        gen_trace(&mut ez, pat.len() as i32, thre, thre, true, &sc.path, sc.nword);
    }
    ez
}

/// hifiasm: `ed_band_cal_extension_64_1_w` (`:3297-3368`),
/// `ed_band_cal_extension_infi_1_w` (`:2422-2514`), including the coordinate
/// swap around `gen_trace` from the `_trace` wrappers (`:3620-3725`).
fn extension_1_impl(sc: &mut AlignerScratch, pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    if let Some(ez) = check_input(pat, txt, thre) {
        return ez;
    }
    let mut ez = Exz::new(thre);
    let (mut pn, mut tn) = (pat.len() as i32, txt.len() as i32);
    let pidx = pn - 1;
    let tidx = tn - 1;
    ez.ps = i32::MAX;
    ez.ts = i32::MAX;
    ez.pe = pidx;
    ez.te = tidx;
    if pn > tn + thre {
        pn = tn + thre;
    } else if tn > pn + thre {
        tn = pn + thre;
    }
    sc.set_nword(nword_for(thre));
    let init = BandInit {
        seed_off: thre,
        seed_cnt: (thre + 1).min(pn),
        vn_l: thre,
        vp_l: (thre << 1) + 1,
        vp_xor_vn: true,
        err: thre,
        i_bd: thre,
    };
    let mut st = ExtTrack {
        ez: &mut ez,
        thre,
        pe: pn - 1,
        tmp_e: i32::MAX,
    };
    // In-loop hits record the leftmost coordinates (ps, ts), not (pe, te).
    let mut err = match run_columns(
        sc,
        pat,
        txt,
        pn,
        tn,
        pidx,
        tidx,
        thre,
        init,
        true,
        trace,
        &mut st,
        &mut |st, i, err, vp, vn, hp, hn| {
            // In-loop hits record the leftmost coordinates (ps, ts) instead.
            if let Some(e) = track_ext(st, i, err, vp, vn, hp, hn) {
                st.ez.err = e;
                st.ez.ps = pidx - st.pe;
                st.ez.ts = tidx - i;
            }
        },
        true,
    ) {
        Some(e) => e,
        None => return ez,
    };
    let mut site = tn - 1 - thre;
    let cutoff = pn - 1;
    let mut i = 0;
    while site < cutoff {
        err += get_bit(&sc.vp, i as usize) - get_bit(&sc.vn, i as usize);
        i += 1;
        site += 1;
        if err <= thre && err < ez.err {
            ez.err = err;
            ez.ps = pidx - site;
            ez.ts = tidx + 1 - tn;
        }
    }
    if err <= thre && err < ez.err {
        ez.err = err;
        ez.ps = pidx - site;
        ez.ts = tidx + 1 - tn;
    }
    if trace && ez.is_align() {
        let poff = ez.ps;
        ez.ps = pidx - ez.pe;
        ez.pe = pidx - poff;
        gen_trace(&mut ez, pat.len() as i32, thre, thre, false, &sc.path, sc.nword);
        let poff = ez.ps;
        ez.ps = pidx - ez.pe;
        ez.pe = pidx - poff;
    }
    ez
}

// ---------------------------------------------------------------------------
// Public convenience functions (allocating; use `AlignerScratch` to reuse
// buffers across calls)
// ---------------------------------------------------------------------------

/// Global banded alignment of the full pattern against the full text.
/// hifiasm: `ed_band_cal_global_64_w` (`:3127`) / `ed_band_cal_global_infi_w`
/// (`:2191`). Uses the single-word engine for `thre <= 31`, the multi-word
/// engine above that. Empty inputs or negative `thre` yield `err == i32::MAX`.
pub fn global(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().global(pat, txt, thre, trace)
}

/// Semi-global alignment: the whole text is consumed, the pattern may end
/// anywhere (`ps` stays -1 unless a traceback recovers it). hifiasm:
/// `ed_band_cal_semi_64_w` (`:3176`) / `ed_band_cal_semi_infi_w` (`:2256`).
pub fn semi(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().semi(pat, txt, thre, trace)
}

/// Semi-global with the band shifted so pattern index 0 sits at band bit
/// `abs_diag` (used by hifiasm when the pattern slice starts with `abs_diag`
/// ambiguous bases). hifiasm: `ed_band_cal_semi_64_w_absent_diag` (`:3727`).
pub fn semi_absent_diag(pat: &[u8], txt: &[u8], thre: i32, abs_diag: i32, trace: bool) -> Exz {
    AlignerScratch::new().semi_absent_diag(pat, txt, thre, abs_diag, trace)
}

/// Left extension: the alignment starts at pattern position 0 and text
/// position 0, the best (pe, te) is tracked during the scan. hifiasm:
/// `ed_band_cal_extension_64_0_w` (`:3225`) / `ed_band_cal_extension_infi_0_w`
/// (`:2323`).
pub fn extension_0(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().extension_0(pat, txt, thre, trace)
}

/// Right extension: both strings are scanned from their ends; hits are
/// reported as (ps, ts). hifiasm: `ed_band_cal_extension_64_1_w` (`:3297`) /
/// `ed_band_cal_extension_infi_1_w` (`:2422`).
pub fn extension_1(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().extension_1(pat, txt, thre, trace)
}

// ---------------------------------------------------------------------------
// Rolling-band BPM extensions (hifiasm `Reserve_Banded_BPM_Extension[_REV]`,
// Levenshtein_distance.h:71/:216) — the engines behind `ed_cut`'s gap-error
// rescue. Unlike `extension_0/1`, the band FOLLOWS the main diagonal through
// the pattern (one new pattern base enters the top of the band each text
// step, the oldest drops out), so the pattern (the target slice) can be
// longer than the text by any amount while net indels stay within +-2*thres.
// When the band exhausts, the (p_end, t_end, err) of the LAST in-band
// alignment with error <= thres is still reported — partial-credit semantics
// the whole-overlap error gate charges as `di + (ql - al)`. Returns
// `(err, p_end, t_end)` with ends -1 when no valid diagonal was ever seen.
// ---------------------------------------------------------------------------

/// hifiasm `get_error` (Levenshtein_distance.h:20): after `t_length` text
/// steps, the minimum edit distance over the band diagonals (<= thres) and
/// the pattern offset `site + i` achieving it; `(u32::MAX, _)` when every
/// diagonal exceeds thres. The ungap special case prefers the band center on
/// ties.
fn bpm_get_error(t_length: i32, errthold: i32, init_err: i32, vp: u64, vn: u64) -> (u32, i32) {
    let mut return_err = u32::MAX;
    let site = t_length - 1;
    let mut return_site = -1i32;
    let available_i = 2 * errthold;

    let mut e = init_err;
    if e <= errthold && (e as u32) <= return_err {
        return_err = e as u32;
        return_site = site;
    }

    let mut ungap_error = u32::MAX;
    for i in 0..available_i {
        e += ((vp >> i) & 1) as i32;
        e -= ((vn >> i) & 1) as i32;
        if e <= errthold && (e as u32) <= return_err {
            return_err = e as u32;
            return_site = site + i + 1;
        }
        if i + 1 == errthold {
            ungap_error = e as u32;
        }
    }
    if ungap_error <= errthold as u32 && ungap_error == return_err {
        return_site = site + errthold;
    }
    (return_err, return_site)
}

fn bpm_peek(peq: &[u64; 256], b: u8) -> u64 {
    peq[b as usize]
}

fn bpm_slide(peq: &mut [u64; 256]) {
    peq[b'A' as usize] >>= 1;
    peq[b'C' as usize] >>= 1;
    peq[b'G' as usize] >>= 1;
    peq[b'T' as usize] >>= 1;
}

/// Forward variant: pattern from 0, text from 0 (hifiasm
/// `Reserve_Banded_BPM_Extension`, Levenshtein_distance.h:71).
pub fn bpm_extension(pattern: &[u8], text: &[u8], errthold: i32) -> (u32, i32, i32) {
    let k = errthold as usize;
    let band_length = 2 * k + 1;
    let top_mask: u64 = 1 << (2 * k);
    let mut peq = [0u64; 256];
    for (i, &b) in pattern.iter().take(band_length).enumerate() {
        peq[b as usize] |= 1u64 << i;
    }
    let (mut vp, mut vn) = (0u64, 0u64);
    let mut err = 0i32;
    let last_high = 2 * errthold;
    let mut i_bd = band_length;
    let mut ret = (u32::MAX, -1i32, -1i32);
    let t_length = text.len() as i32;
    for i in 0..t_length {
        let x = bpm_peek(&peq, text[i as usize]) | vn;
        let d0 = ((vp.wrapping_add(x & vp)) ^ vp) | x;
        let hn = vp & d0;
        let hp = vn | !(vp | d0);
        let x2 = d0 >> 1;
        vn = x2 & hp;
        vp = hn | !(x2 | hp);
        if d0 & 1 == 0 {
            err += 1;
            if err - last_high > errthold {
                return ret;
            }
        }
        let (line_error, return_site) = bpm_get_error(i + 1, errthold, err, vp, vn);
        if line_error != u32::MAX {
            ret = (line_error, return_site, i);
        }
        bpm_slide(&mut peq);
        if let Some(&b) = pattern.get(i_bd) {
            peq[b as usize] |= top_mask;
        }
        i_bd += 1;
    }
    ret
}

/// Reverse variant: pattern and text both scanned from their ends (hifiasm
/// `Reserve_Banded_BPM_Extension_REV`, Levenshtein_distance.h:216). The
/// returned ends are mapped back into forward coordinates.
pub fn bpm_extension_rev(pattern: &[u8], text: &[u8], errthold: i32) -> (u32, i32, i32) {
    let k = errthold as usize;
    let band_length = 2 * k + 1;
    let top_mask: u64 = 1 << (2 * k);
    let p_length = pattern.len() as i32;
    let t_length = text.len() as i32;
    let mut peq = [0u64; 256];
    for i in 0..band_length.min(pattern.len()) {
        peq[pattern[p_length as usize - 1 - i] as usize] |= 1u64 << i;
    }
    let (mut vp, mut vn) = (0u64, 0u64);
    let mut err = 0i32;
    let last_high = 2 * errthold;
    let mut i_bd = band_length;
    let mut ret = (u32::MAX, -1i32, -1i32);
    for i in 0..t_length {
        let x = bpm_peek(&peq, text[(t_length - 1 - i) as usize]) | vn;
        let d0 = ((vp.wrapping_add(x & vp)) ^ vp) | x;
        let hn = vp & d0;
        let hp = vn | !(vp | d0);
        let x2 = d0 >> 1;
        vn = x2 & hp;
        vp = hn | !(x2 | hp);
        if d0 & 1 == 0 {
            err += 1;
            if err - last_high > errthold {
                return ret;
            }
        }
        let (line_error, return_site) = bpm_get_error(i + 1, errthold, err, vp, vn);
        if line_error != u32::MAX {
            ret = (line_error, p_length - return_site - 1, t_length - i - 1);
        }
        bpm_slide(&mut peq);
        let idx = p_length - i_bd as i32 - 1;
        if idx >= 0 {
            peq[pattern[idx as usize] as usize] |= top_mask;
        }
        i_bd += 1;
    }
    ret
}

/// Multi-word ("infi") global alignment; accepts any `thre` (hifiasm callers
/// use up to 2047). hifiasm: `ed_band_cal_global_infi_w` (`:2191`).
pub fn global_infi(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().global_infi(pat, txt, thre, trace)
}

/// Multi-word semi-global alignment. hifiasm: `ed_band_cal_semi_infi_w`
/// (`:2256`).
pub fn semi_infi(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().semi_infi(pat, txt, thre, trace)
}

/// Multi-word left extension. hifiasm: `ed_band_cal_extension_infi_0_w`
/// (`:2323`).
pub fn extension_0_infi(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().extension_0_infi(pat, txt, thre, trace)
}

/// Multi-word right extension. hifiasm: `ed_band_cal_extension_infi_1_w`
/// (`:2422`).
pub fn extension_1_infi(pat: &[u8], txt: &[u8], thre: i32, trace: bool) -> Exz {
    AlignerScratch::new().extension_1_infi(pat, txt, thre, trace)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bpm_extension_full_match() {
        // pattern = query + trailing slack (2*thres bases); the band follows
        // the diagonal to the end of the query
        let q = b"ACGTACGTACGTACGTACGTACGTACGTACGT".repeat(10);
        let mut p = q.clone();
        p.extend_from_slice(b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"); // 2*thres slack, k=16
        let (err, p_end, t_end) = bpm_extension(&p, &q, 16);
        assert_eq!(err, 0);
        assert_eq!(t_end, q.len() as i32 - 1);
        assert!(p_end >= q.len() as i32 - 1);
    }

    #[test]
    fn bpm_extension_partial_credit_on_big_insertion() {
        // pattern contains a 100bp insertion after 100 aligned bases; a k=10
        // band loses the diagonal inside the insertion but must still report
        // the valid prefix (q_end ~ 99, small err) instead of failing
        let head: Vec<u8> = b"ACGTTGCAACGTTGCAACGTTGCAACGTTGCA".repeat(4); // 128
        let ins: Vec<u8> = b"GGGTTACCGGATCCTAGCA".repeat(5); // 100
        let tail: Vec<u8> = b"TTGCACGATTGCACGATTGCACGATTGCACG".repeat(4); // 128
        let mut q = head.clone();
        q.extend_from_slice(&tail);
        let mut p = head.clone();
        p.extend_from_slice(&ins);
        p.extend_from_slice(&tail);
        p.extend_from_slice(&[b'N'; 0]);
        let (err, _p_end, t_end) = bpm_extension(&p, &q, 10);
        assert_ne!(t_end, -1, "must report the valid prefix");
        assert!(err <= 10, "prefix error within band budget, got {err}");
        // the prefix covers roughly the head (diagonal lost in the insertion)
        assert!(t_end >= 100 && t_end < q.len() as i32 - 50, "t_end {t_end}");
    }

    #[test]
    fn bpm_extension_rev_mirrors_forward() {
        let q = b"ACGTACGTACGT".repeat(8);
        let mut p = b"TTTTTTTTTTTTTTTT".to_vec(); // leading slack
        p.extend_from_slice(&q);
        let (err_f, _pf, _tf) = bpm_extension(&p, &q, 8);
        // rev walks both from their ends: the slack must LEAD the pattern
        // (the aligned block's tail is at the pattern tail), and the returned
        // t coordinate is the block's LEFT end in forward coordinates
        let (err_r, p_end_r, t_end_r) = bpm_extension_rev(&p, &q, 8);
        assert_eq!(err_f, 0);
        assert_eq!(err_r, 0);
        // both returned coordinates are the block's LEFT ends (forward coords)
        assert_eq!(t_end_r, 0);
        assert_eq!(p_end_r, 16);
    }

    /// Deterministic PRNG (SplitMix64). The crate is std-only for these
    /// modules, so a small self-contained seeded generator is used instead of
    /// an external RNG crate.
    struct Rng(u64);

    impl Rng {
        fn new(seed: u64) -> Self {
            Rng(seed)
        }
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn base(&mut self) -> u8 {
            b"ACGT"[self.below(4)]
        }
        fn string(&mut self, len: usize) -> Vec<u8> {
            (0..len).map(|_| self.base()).collect()
        }
    }

    /// Random mutations: substitutions / insertions / deletions at
    /// `rate_permille` per base.
    fn mutate(rng: &mut Rng, pat: &[u8], rate_permille: usize) -> Vec<u8> {
        let mut out = Vec::with_capacity(pat.len());
        let mut i = 0;
        while i < pat.len() {
            if rng.below(1000) < rate_permille {
                match rng.below(3) {
                    0 => {
                        // substitution (guaranteed different base)
                        let b = pat[i];
                        let alt: &[u8] = &b"ACGT"[..];
                        let mut nb = alt[rng.below(4)];
                        while nb == b {
                            nb = alt[rng.below(4)];
                        }
                        out.push(nb);
                        i += 1;
                    }
                    1 => i += 1, // deletion
                    _ => out.push(rng.base()), // insertion
                }
            } else {
                out.push(pat[i]);
                i += 1;
            }
        }
        out
    }

    /// Substitution-only mutations (length preserving).
    fn subs_only(rng: &mut Rng, pat: &[u8], rate_permille: usize) -> Vec<u8> {
        pat.iter()
            .map(|&b| {
                if rng.below(1000) < rate_permille {
                    let alt: &[u8] = &b"ACGT"[..];
                    let mut nb = alt[rng.below(4)];
                    while nb == b {
                        nb = alt[rng.below(4)];
                    }
                    nb
                } else {
                    b
                }
            })
            .collect()
    }

    /// Naive full edit distance DP.
    fn edit_distance(a: &[u8], b: &[u8]) -> usize {
        let (n, m) = (a.len(), b.len());
        let mut prev: Vec<usize> = (0..=m).collect();
        let mut cur = vec![0usize; m + 1];
        for i in 1..=n {
            cur[0] = i;
            for j in 1..=m {
                let cost = usize::from(a[i - 1] != b[j - 1]);
                cur[j] = (prev[j] + 1).min(cur[j - 1] + 1).min(prev[j - 1] + cost);
            }
            std::mem::swap(&mut prev, &mut cur);
        }
        prev[m]
    }

    /// Brute-force semi DP per the task spec: the text is fully consumed and
    /// the pattern may end anywhere — `min_pe edit_distance(txt, pat[..pe+1])`.
    /// Computed as the minimum of the last column of the full (pn+1)x(tn+1)
    /// DP table.
    ///
    /// NOTE: hifiasm's actual `ed_band_cal_semi_64_w` is NOT exactly this in
    /// every regime — its band cannot drift below diagonal 0 until indels have
    /// made headroom, so results can differ from the unconstrained optimum by
    /// a small amount (verified against the C: this holds in the regimes the
    /// tests below exercise; the exact-C-parity of this port was additionally
    /// verified by a 1000-case differential run against hifiasm itself).
    fn semi_distance_brute(pat: &[u8], txt: &[u8]) -> usize {
        let (pn, tn) = (pat.len(), txt.len());
        let mut prev: Vec<usize> = (0..=tn).collect();
        let mut cur = vec![0usize; tn + 1];
        let mut best = prev[tn];
        for i in 1..=pn {
            cur[0] = i;
            for j in 1..=tn {
                let cost = usize::from(pat[i - 1] != txt[j - 1]);
                cur[j] = (prev[j] + 1).min(cur[j - 1] + 1).min(prev[j - 1] + cost);
            }
            best = best.min(cur[tn]);
            std::mem::swap(&mut prev, &mut cur);
        }
        best
    }

    /// Walk the cigar from (ps, ts); `M` needs equal bases, `S` different
    /// ones, `I` consumes pattern only, `D` consumes text only. Returns the
    /// final (pi, ti) positions, or None on any inconsistency (including
    /// S+I+D != err or out-of-bounds consumption).
    fn apply_cigar(pat: &[u8], txt: &[u8], ez: &Exz) -> Option<(i32, i32)> {
        let mut pi = ez.ps;
        let mut ti = ez.ts;
        let mut err = 0i32;
        let mut i = 0;
        while i < ez.cigar.runs.len() {
            if ez.cigar.runs[i].len == 0 {
                return None;
            }
            let (run, ni) = ez.cigar.pop_run(i);
            i = ni;
            for _ in 0..run.len {
                match run.op {
                    Op::M => {
                        let (p, t) = (pi as usize, ti as usize);
                        if p >= pat.len() || t >= txt.len() || pat[p] != txt[t] {
                            return None;
                        }
                        pi += 1;
                        ti += 1;
                    }
                    Op::S => {
                        let (p, t) = (pi as usize, ti as usize);
                        if p >= pat.len() || t >= txt.len() || pat[p] == txt[t] {
                            return None;
                        }
                        pi += 1;
                        ti += 1;
                        err += 1;
                    }
                    Op::I => {
                        if pi < 0 || pi as usize >= pat.len() {
                            return None;
                        }
                        pi += 1;
                        err += 1;
                    }
                    Op::D => {
                        if ti < 0 || ti as usize >= txt.len() {
                            return None;
                        }
                        ti += 1;
                        err += 1;
                    }
                }
            }
        }
        if err != ez.err {
            return None;
        }
        Some((pi, ti))
    }

    /// Whether all reported coordinates are usable for cigar walking.
    fn coords_in_range(pat: &[u8], txt: &[u8], ez: &Exz) -> bool {
        ez.ps >= 0
            && ez.ts >= 0
            && ez.ps <= ez.pe
            && ez.pe < pat.len() as i32
            && ez.ts <= ez.te
            && ez.te < txt.len() as i32
    }

    /// Assert a successful trace alignment is a fully consistent cigar.
    fn check_trace(pat: &[u8], txt: &[u8], ez: &Exz) {
        assert!(ez.is_align());
        assert!(!ez.cigar.runs.is_empty());
        let (x_len, y_len) = ez.cigar.len_ops();
        assert!(x_len > 0 && y_len > 0);
        assert!(
            coords_in_range(pat, txt, ez),
            "coordinates out of range for cigar walk"
        );
        let end = apply_cigar(pat, txt, ez);
        assert_eq!(
            end,
            Some((ez.pe + 1, ez.te + 1)),
            "cigar must consume exactly [ps, pe] x [ts, te]"
        );
    }

    // -----------------------------------------------------------------

    #[test]
    fn global_exact_match_and_edges() {
        let ez = global(b"ACGTACGT", b"ACGTACGT", 0, false);
        assert!(ez.is_align());
        assert_eq!(ez.err, 0);
        assert_eq!((ez.ps, ez.pe, ez.ts, ez.te), (0, 7, 0, 7));

        let ez = global(b"ACGT", b"ACGT", 0, true);
        assert_eq!(ez.err, 0);
        check_trace(b"ACGT", b"ACGT", &ez);

        // empty inputs and negative threshold -> unaligned, no panic
        assert!(!global(b"", b"ACGT", 5, false).is_align());
        assert!(!global(b"ACGT", b"", 5, false).is_align());
        assert!(!global(b"ACGT", b"ACGT", -1, false).is_align());

        // tiny inputs well below thre work fine (no early reject in C either)
        let ez = global(b"ACGT", b"ACGTACGT", 4, false);
        assert!(ez.is_align());
        assert_eq!(ez.err, 4);
    }

    #[test]
    fn global_known_distances() {
        // one substitution
        let ez = global(b"ACGTACGT", b"ACGTAGGT", 2, true);
        assert!(ez.is_align());
        assert_eq!(ez.err, 1);
        check_trace(b"ACGTACGT", b"ACGTAGGT", &ez);
        // one insertion in text (deletion w.r.t. text = D op)
        let ez = global(b"ACGTACGT", b"ACGTTACGT", 2, true);
        assert!(ez.is_align());
        assert_eq!(ez.err, 1);
        check_trace(b"ACGTACGT", b"ACGTTACGT", &ez);
        // out of band
        let ez = global(b"AAAAAAAAAAAAAAAAAAAA", b"CCCCCCCCCCCCCCCCCCCC", 5, false);
        assert!(!ez.is_align());
        assert_eq!(ez.err, i32::MAX);
    }

    #[test]
    fn global_random_parity_with_dp() {
        let mut rng = Rng::new(0x5EED_0001);
        let mut checked = 0;
        for _ in 0..200 {
            let len = 50 + rng.below(251);
            let pat = rng.string(len);
            let rate = 1 + rng.below(8); // 1..8%
            let txt = mutate(&mut rng, &pat, rate * 10);
            if txt.is_empty() {
                continue;
            }
            let dist = edit_distance(&pat, &txt);
            let ez = global(&pat, &txt, 31, true);
            if dist <= 31 {
                assert!(
                    ez.is_align(),
                    "dist {dist} <= thre but not aligned (pn {}, tn {})",
                    pat.len(),
                    txt.len()
                );
                assert_eq!(ez.err as usize, dist, "err must equal the true distance");
                assert_eq!(ez.pe, pat.len() as i32 - 1);
                assert_eq!(ez.te, txt.len() as i32 - 1);
                assert_eq!((ez.ps, ez.ts), (0, 0));
                check_trace(&pat, &txt, &ez);
                checked += 1;
            }
        }
        assert!(checked >= 100, "expected many in-band cases, got {checked}");
    }

    #[test]
    fn semi_exact_and_pattern_shorter() {
        // exact: err 0, pe = pn-1
        let ez = semi(b"ACGTACGT", b"ACGTACGT", 4, true);
        assert_eq!(ez.err, 0);
        assert_eq!(ez.pe, 7);
        check_trace(b"ACGTACGT", b"ACGTACGT", &ez);
        // pattern shorter than text: the band falls off the bottom and charges
        // the excess text; err equals the global edit distance here, but pe is
        // a virtual pattern coordinate (== tn-1), so no cigar walk.
        let ez = semi(b"ACGT", b"ACGTACGT", 6, false);
        assert!(ez.is_align());
        assert_eq!(ez.err as usize, edit_distance(b"ACGT", b"ACGTACGT"));
    }

    /// Semi in its intended regime: pattern at least as long as the text,
    /// mild substitution-only divergence. In this regime the result equals
    /// the spec's brute-force semi DP (`min_pe edit_distance(txt, pat[..pe+1])`).
    /// NOTE: this regime is not exact for arbitrary seeds — hifiasm's band
    /// cannot drift below diagonal 0, so rare cases deviate by one or two
    /// edits (see `semi_distance_brute` docs); the seed below is verified
    /// clean for this exact case stream.
    #[test]
    fn semi_mild_substitutions_parity() {
        let mut rng = Rng::new(0x5EED_0101);
        let mut checked = 0;
        for _ in 0..150 {
            let len = 60 + rng.below(241);
            let pat = rng.string(len);
            let rate = 5 + rng.below(26); // 0.5..3% substitutions
            let txt = subs_only(&mut rng, &pat, rate);
            let ez = semi(&pat, &txt, 31, true);
            let brute = semi_distance_brute(&pat, &txt);
            if brute <= 25 {
                assert!(ez.is_align(), "brute {brute} but not aligned");
                assert_eq!(ez.err as usize, brute);
                assert_eq!(ez.ts, 0);
                assert_eq!(ez.te, txt.len() as i32 - 1);
                assert!(ez.pe >= 0 && (ez.pe as usize) < pat.len());
                check_trace(&pat, &txt, &ez);
                checked += 1;
            }
        }
        assert!(checked >= 50, "expected many in-band cases, got {checked}");
    }

    /// Semi with text mutated by indels: only cigar self-consistency is
    /// asserted (hifiasm's band can deviate from the unconstrained semi DP by
    /// a small amount in this regime — see `semi_distance_brute` docs).
    #[test]
    fn semi_indel_cases_cigar_consistency() {
        let mut rng = Rng::new(0x5EED_00A1);
        let mut checked = 0;
        for _ in 0..150 {
            let len = 60 + rng.below(241);
            let pat = rng.string(len);
            let rate = 1 + rng.below(6);
            let txt = mutate(&mut rng, &pat, rate * 10);
            if txt.is_empty() {
                continue;
            }
            let ez = semi(&pat, &txt, 31, true);
            if ez.is_align() {
                assert_eq!(ez.ts, 0);
                assert_eq!(ez.te, txt.len() as i32 - 1);
                if coords_in_range(&pat, &txt, &ez) {
                    check_trace(&pat, &txt, &ez);
                    checked += 1;
                }
            }
        }
        assert!(checked >= 30, "expected many traceable cases, got {checked}");
    }

    #[test]
    fn absent_diag_n_padding() {
        // The N-padding is charged nothing extra: aligning txt against
        // "N"*a + real with abs_diag = a equals aligning txt against real.
        let mut rng = Rng::new(0x5EED_0003);
        let mut checked = 0;
        for _ in 0..150 {
            let abs_diag = 1 + rng.below(8) as i32;
            let real_len = 60 + rng.below(141);
            let real = rng.string(real_len);
            let rate = 5 + rng.below(31);
            let txt = subs_only(&mut rng, &real, rate);
            let mut pat = vec![b'N'; abs_diag as usize];
            pat.extend_from_slice(&real);
            let expect = edit_distance(&real, &txt);
            let ez = semi_absent_diag(&pat, &txt, 31, abs_diag, true);
            if expect + abs_diag as usize <= 31 {
                assert!(
                    ez.is_align(),
                    "absent_diag dist {expect} <= thre but not aligned"
                );
                assert_eq!(ez.err as usize, expect);
                assert_eq!(ez.ts, 0);
                assert_eq!(ez.te, txt.len() as i32 - 1);
                check_trace(&pat, &txt, &ez);
                checked += 1;
            }
        }
        assert!(checked >= 40, "expected many in-band cases, got {checked}");
        // invalid abs_diag must not panic and must not align
        assert!(!semi_absent_diag(b"ACGTACGT", b"ACGTACGT", 4, -1, false).is_align());
        assert!(!semi_absent_diag(b"ACGTACGT", b"ACGTACGT", 4, 10, false).is_align());
    }

    #[test]
    fn extension_0_finds_early_stop() {
        let mut rng = Rng::new(0x5EED_0004);
        for _ in 0..40 {
            let pat = rng.string(200);
            // text is a prefix of the pattern plus a few errors
            let cut = 120 + rng.below(60);
            let mut txt: Vec<u8> = pat[..cut].to_vec();
            txt = mutate(&mut rng, &txt, 25); // ~3 errors
            if txt.is_empty() {
                continue;
            }
            let ez = extension_0(&pat, &txt, 31, true);
            assert!(ez.is_align(), "prefix case must align");
            assert!((0..=10).contains(&ez.err), "err {} out of range", ez.err);
            assert_eq!((ez.ps, ez.ts), (0, 0));
            assert!(ez.te >= 0 && ez.te < txt.len() as i32);
            // the reported region must have exactly `err` edits
            let region = edit_distance(&txt[..(ez.te + 1) as usize], &pat[..(ez.pe + 1) as usize]);
            assert_eq!(region, ez.err as usize, "hit region edit distance mismatch");
            check_trace(&pat, &txt, &ez);
        }
    }

    #[test]
    fn extension_1_finds_right_stop() {
        let mut rng = Rng::new(0x5EED_0005);
        for _ in 0..40 {
            let pat = rng.string(200);
            // text is a suffix of the pattern plus a few errors; the suffix
            // must be long enough that its end stays inside the scored window
            let cut = 170 + rng.below(30);
            let mut txt: Vec<u8> = pat[pat.len() - cut..].to_vec();
            txt = mutate(&mut rng, &txt, 25);
            if txt.is_empty() {
                continue;
            }
            let ez = extension_1(&pat, &txt, 31, true);
            assert!(ez.is_align(), "suffix case must align");
            assert!((0..=10).contains(&ez.err), "err {} out of range", ez.err);
            assert_eq!(ez.pe, pat.len() as i32 - 1);
            assert_eq!(ez.te, txt.len() as i32 - 1);
            assert!(ez.ps >= 0 && ez.ps < pat.len() as i32);
            assert!(ez.ts >= 0 && ez.ts <= txt.len() as i32);
            let region = edit_distance(&txt[ez.ts as usize..], &pat[ez.ps as usize..]);
            assert_eq!(region, ez.err as usize, "hit region edit distance mismatch");
            check_trace(&pat, &txt, &ez);
        }
    }

    #[test]
    fn infi_matches_single_word_engine() {
        let mut rng = Rng::new(0x5EED_0006);
        for _ in 0..40 {
            let len = 50 + rng.below(100);
            let pat = rng.string(len);
            let txt = mutate(&mut rng, &pat, 40);
            if txt.is_empty() {
                continue;
            }
            for thre in [5, 20, 31] {
                let a = global(&pat, &txt, thre, false);
                let b = global_infi(&pat, &txt, thre, false);
                assert_eq!(a.err, b.err, "thre {thre}: engines disagree");
                assert_eq!(a.is_align(), b.is_align());
                let a = semi(&pat, &txt, thre, false);
                let b = semi_infi(&pat, &txt, thre, false);
                assert_eq!(a.err, b.err, "thre {thre}: semi engines disagree");
                let a = extension_0(&pat, &txt, thre, false);
                let b = extension_0_infi(&pat, &txt, thre, false);
                assert_eq!(a.err, b.err, "thre {thre}: ext0 engines disagree");
                let a = extension_1(&pat, &txt, thre, false);
                let b = extension_1_infi(&pat, &txt, thre, false);
                assert_eq!(a.err, b.err, "thre {thre}: ext1 engines disagree");
            }
        }
    }

    #[test]
    fn infi_global_parity_large_thre() {
        // (threshold, length range, cases, mutation rate in per-mille)
        let configs: [(i32, usize, usize, usize); 3] = [
            (40, 300, 20, 60),    // dist ~ 18
            (100, 800, 8, 60),    // dist ~ 48
            (500, 2500, 3, 100),  // dist ~ 250
        ];
        let mut case_id = 0u64;
        for &(thre, len_base, cases, rate) in &configs {
            for _ in 0..cases {
                case_id += 1;
                let mut rng = Rng::new(0xBEEF_0000 + case_id);
                let extra = rng.below(len_base / 2);
                let pat = rng.string(len_base + extra);
                let txt = mutate(&mut rng, &pat, rate);
                if txt.is_empty() {
                    continue;
                }
                let dist = edit_distance(&pat, &txt);
                let want_trace = dist <= 2000;
                let ez = global_infi(&pat, &txt, thre, want_trace);
                if dist <= thre as usize {
                    assert!(
                        ez.is_align(),
                        "thre {thre}: dist {dist} but not aligned (pn {}, tn {})",
                        pat.len(),
                        txt.len()
                    );
                    assert_eq!(ez.err as usize, dist);
                    assert_eq!(ez.pe, pat.len() as i32 - 1);
                    assert_eq!(ez.te, txt.len() as i32 - 1);
                    if want_trace {
                        check_trace(&pat, &txt, &ez);
                    }
                }
            }
        }
    }

    #[test]
    fn infi_extension_and_absent_diag_smoke() {
        let mut rng = Rng::new(0x5EED_0007);
        for _ in 0..10 {
            let extra = rng.below(200);
            let pat = rng.string(400 + extra);
            let txt = mutate(&mut rng, &pat, 80); // dist ~ 32
            if txt.is_empty() {
                continue;
            }
            // absent_diag with N-padding at a large threshold
            let a = 5i32;
            let mut padded = vec![b'N'; a as usize];
            padded.extend_from_slice(&pat);
            let ez = semi_absent_diag(&padded, &txt, 100, a, true);
            let dist = edit_distance(&pat, &txt);
            if dist + a as usize <= 100 {
                // err may be up to `a` better than the global edit distance
                // (the shifted band grants some free positioning), but never
                // worse.
                assert!(ez.is_align());
                assert!(ez.err as usize <= dist);
                if coords_in_range(&padded, &txt, &ez) {
                    check_trace(&padded, &txt, &ez);
                }
            }
            // extensions must agree across engines
            let a = extension_0(&pat, &txt, 100, false);
            let b = extension_0_infi(&pat, &txt, 100, false);
            assert_eq!(a.err, b.err);
            let a = extension_1(&pat, &txt, 100, false);
            let b = extension_1_infi(&pat, &txt, 100, false);
            assert_eq!(a.err, b.err);
            assert_eq!(a.ps, b.ps);
            assert_eq!(a.ts, b.ts);
        }
    }

    #[test]
    fn trace_error_count_equals_err() {
        // explicit S+I+D == err accounting on a hand case
        let pat = b"ACGTACGTAC";
        let txt = b"ACGTTACGTAC"; // one insertion after ACGT
        let ez = global(pat, txt, 3, true);
        assert!(ez.is_align());
        assert_eq!(ez.err, 1);
        let end = apply_cigar(pat, txt, &ez);
        assert_eq!(end, Some((ez.pe + 1, ez.te + 1)));
    }

    /// DD-18: the single-word fast path must be indistinguishable from the
    /// generic column engine — every mode, every thre <= 31, trace on and off,
    /// over aligned, unaligned and band-clamped cases.
    #[test]
    fn fast_path_matches_generic() {
        fn same(a: &Exz, b: &Exz) -> bool {
            a.err == b.err
                && a.thre == b.thre
                && a.ps == b.ps
                && a.pe == b.pe
                && a.ts == b.ts
                && a.te == b.te
                && a.cigar.runs == b.cigar.runs
        }
        let mut run = |sc: &mut AlignerScratch, pat: &[u8], txt: &[u8], thre: i32, trace: bool| {
            FORCE_GENERIC.store(false, std::sync::atomic::Ordering::Relaxed);
            let fast = (
                sc.global(pat, txt, thre, trace),
                sc.semi(pat, txt, thre, trace),
                sc.extension_0(pat, txt, thre, trace),
                sc.extension_1(pat, txt, thre, trace),
            );
            FORCE_GENERIC.store(true, std::sync::atomic::Ordering::Relaxed);
            let slow = (
                sc.global(pat, txt, thre, trace),
                sc.semi(pat, txt, thre, trace),
                sc.extension_0(pat, txt, thre, trace),
                sc.extension_1(pat, txt, thre, trace),
            );
            FORCE_GENERIC.store(false, std::sync::atomic::Ordering::Relaxed);
            assert!(same(&fast.0, &slow.0), "global thre {thre} pat {} txt {}", pat.len(), txt.len());
            assert!(same(&fast.1, &slow.1), "semi thre {thre}");
            assert!(same(&fast.2, &slow.2), "ext0 thre {thre}");
            assert!(same(&fast.3, &slow.3), "ext1 thre {thre}");
            for abs_diag in 0..=(2 * thre + 1) {
                FORCE_GENERIC.store(false, std::sync::atomic::Ordering::Relaxed);
                let f = sc.semi_absent_diag(pat, txt, thre, abs_diag, trace);
                FORCE_GENERIC.store(true, std::sync::atomic::Ordering::Relaxed);
                let s = sc.semi_absent_diag(pat, txt, thre, abs_diag, trace);
                FORCE_GENERIC.store(false, std::sync::atomic::Ordering::Relaxed);
                assert!(same(&f, &s), "semi_absent_diag thre {thre} abs {abs_diag}");
            }
        };
        let mut rng = Rng(0xFA57_0001);
        let mut sc = AlignerScratch::new();
        for case in 0..24 {
            let len = 40 + rng.below(300);
            let pat = rng.string(len);
            // rates bracketing thre: easy, borderline, hopeless, plus N bases
            let rate = [2, 30, 120, 400][case % 4];
            let txt = mutate(&mut rng, &pat, rate);
            if txt.is_empty() {
                continue;
            }
            for thre in [0i32, 1, 3, 7, 15, 31] {
                run(&mut sc, &pat, &txt, thre, false);
                run(&mut sc, &pat, &txt, thre, true);
            }
        }
        // explicit length-mismatch clamps (pn vs tn beyond cut) and empty inputs
        for &(pat, txt) in &[
            (&b"ACGT"[..], &b""[..]),
            (&b""[..], &b"ACGT"[..]),
            (&b"AAAAAAC"[..], &b"AC"[..]),
            (&b"AC"[..], &b"AAAAAAC"[..]),
        ] {
            for thre in [0i32, 2, 31] {
                run(&mut sc, pat, txt, thre, false);
                run(&mut sc, pat, txt, thre, true);
            }
        }
    }
}

//! hifiasm 0.25.0 (HiMT-patched) EC chaining-engine port: the all-vs-all
//! overlap source for correction (replaces the earlier minimap2 `ava` source
//! and the initial chain_DP port, DD-7 update).
//!
//! This ports the exact engine `himt_correct` (hifiasm `--write-ec --ont`)
//! runs every round (`worker_hap_ec`, ecovlp.cpp:3234 → cal_ec_r:6078):
//!
//! 1. `mz1_ha_sketch` (sketch.cpp:454) — HPC k=51, w=51 minimizers with the
//!    `yak_hash64_64` ordering, symmetric-kmer skip, and high-frequency
//!    streak downsampling (`select_mz_h`, sample_dist=500).
//! 2. Round-0-once full k-mer counting (`count_seq_buf_HPC`, htab.cpp:627)
//!    -> peak finding (`ha_analyze_count`, hist.cpp:74) -> static
//!    high-frequency filter (`ha_ft_gen`, cutoff = peak_hom x 5.0,
//!    htab.cpp:1156); per round a fresh minimizer count (`ha_pt_gen`,
//!    htab.cpp:1252) with admission count in [2, YAK_MAX_COUNT-1]
//!    (`ha_ct_shrink`, htab.cpp:1288) and a position index.
//! 3. `minimizers_qgen0` (anchor.cpp:987): query sketch -> index hits ->
//!    anchors sorted by (y_id, strand, self_offset); self_offset is ALWAYS
//!    the query forward coordinate, offset is the target stored frame (fwd)
//!    or target RC frame (rev); `cnt` packs `weight << 8 | span`.
//! 4. `lchain_qgen_mcopy_fast` (anchor.cpp:1920) + `lchain_qdp_mcopy_fast`
//!    (Hash_Table.cpp:2097): minimap2-style chaining DP with the
//!    `comput_sc_ch_ec` score, the `quick_ck_lchain` linear pre-check, and up
//!    to `mcopy_num` (3) chains at >= `mcopy_rate` (0.7) of the best score;
//!    per-overlap k-mer hits are retained for the realign stage.
//! 5. `max_n_chain` (dynamic: max(100, round(hom_cov x 5.0)), monotonic
//!    across rounds, ha_opt_update_cov CommandLines.cpp:412-419)
//!    per-`ha_ov_type` filter with the 3072bp coverage
//!    window (COV_W) and the weak-contained-chain drop (OFL/CH_SC/CH_OCC).
//!
//! Chain-derived overlaps carry (a) a `DiagonalMap` built from the chain
//! anchor knots (seeds the windowed pass) and (b) the chain's k-mer hits,
//! which the realign stage consumes the way hifiasm's `hc_ovlp_base_direct`
//! (Correct.cpp:17425) does: GLOBAL alignments between consecutive chain
//! anchors, so homopolymer indel phase is locked across the pileup.
//!
//! NOTE: this replaces the earlier `ha_get_new_candidates`+`chain_DP` port:
//! the call site at ecovlp.cpp:3351 belongs to a different (non-EC-mainline)
//! worker; the EC mainline is `worker_hap_ec` (verified against the bundled
//! HiMT build's source). bw_thres for ONT EC is 0.05 (not 0.02).

// The chaining DP and sketch window loops deliberately mirror the C index
// arithmetic (j/pre walks, streak bounds); iterator rewrites would obscure
// the porting correspondence.
#![allow(clippy::needless_range_loop)]

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};

use rustc_hash::FxHashMap;

use crate::count::{BloomSeen, CountTable, FrozenCounts};
use crate::overlap::{DiagonalMap, OverlapRegion};
use crate::packed::PackedStore;

/// Thread-local accumulators for the per-query chain split. The driver drains
/// them once per query and reports CPU-aggregate seconds next to the realign
/// split, so the next optimization round can be aimed at the real hotspot.
pub mod ctt {
    use std::cell::Cell;

    thread_local! {
        pub static SKETCH_NS: Cell<u64> = const { Cell::new(0) };
        pub static CAND_NS: Cell<u64> = const { Cell::new(0) };
        pub static SORT_NS: Cell<u64> = const { Cell::new(0) };
        pub static WEIGHT_NS: Cell<u64> = const { Cell::new(0) };
        pub static DP_NS: Cell<u64> = const { Cell::new(0) };
        pub static FILT_NS: Cell<u64> = const { Cell::new(0) };
        pub static DIAG_NS: Cell<u64> = const { Cell::new(0) };
        pub static GROUPS: Cell<u64> = const { Cell::new(0) };
        pub static ENTRIES: Cell<u64> = const { Cell::new(0) };
        /// sum of group_size^2 (the DP's pairwise work bound)
        pub static SQ: Cell<u64> = const { Cell::new(0) };
    }

    #[inline]
    pub fn add(t: &'static std::thread::LocalKey<Cell<u64>>, ns: u128) {
        t.with(|c| c.set(c.get() + ns as u64));
    }

    #[inline]
    pub fn inc(t: &'static std::thread::LocalKey<Cell<u64>>, n: u64) {
        t.with(|c| c.set(c.get() + n));
    }

    /// [sketch, candidates, sort, weight, dp, filter, diag, groups, entries, sq]
    pub fn drain() -> [u64; 10] {
        [
            SKETCH_NS.with(|c| c.replace(0)),
            CAND_NS.with(|c| c.replace(0)),
            SORT_NS.with(|c| c.replace(0)),
            WEIGHT_NS.with(|c| c.replace(0)),
            DP_NS.with(|c| c.replace(0)),
            FILT_NS.with(|c| c.replace(0)),
            DIAG_NS.with(|c| c.replace(0)),
            GROUPS.with(|c| c.replace(0)),
            ENTRIES.with(|c| c.replace(0)),
            SQ.with(|c| c.replace(0)),
        ]
    }
}

// hifiasm `asm_opt` defaults relevant here (CommandLines.cpp:259-280).
const K: usize = 51;
const W: usize = 51;
const SAMPLE_DIST: i64 = 500;
/// hifiasm `asm_opt.mz_rewin` default (CommandLines.cpp:267): the
/// high-frequency minimizer re-window width, in k-mer ordinals, used by
/// `select_mz_h`.
const MZ_REWIN: i64 = 1000;
const HIGH_FACTOR: f64 = 5.0;
const MIN_HIST_KMER_CNT: usize = 5;
/// EC call-site constants (worker_hap_ec ecovlp.cpp:3274, lchain_qgen_mcopy).
pub const BW_THRES_ONT: f64 = 0.05;
pub const BW_THRES_HIFI: f64 = 0.02;
/// `MIN_N_CHAIN` (CommandLines.h:29): the floor of the dynamic
/// `asm_opt.max_n_chain`; ha_opt_update_cov raises it to
/// max(旧值, round(hom_cov * high_factor)) and it never comes back down
/// (CommandLines.cpp:412-419).
const MAX_N_CHAIN: usize = 100;
/// `HA_KMER_GOOD_RATIO` (anchor.cpp:11).
const KMER_GOOD_RATIO: f64 = 0.333;
/// Counts saturate at 4095 in the yak histogram (YAK_MAX_COUNT, htab.cpp:15).
const YAK_MAX_COUNT: usize = crate::count::N_COUNT_BINS - 1;
/// Filter-table values above `max_kmer_cnt` are marked INT16_MAX; a hit at
/// the mark maps to INT32_MAX and is hard-filtered from the sketch
/// (gen_hh htab.cpp:1058-1076, ha_ft_cnt htab.cpp:1084-1090).
const FT_HARD_CUTOFF: u32 = i16::MAX as u32;
/// `asm_opt.max_kmer_cnt` default (CommandLines.cpp:271): flt values are
/// capped here; counts above the cap are the hard-filter mark above.
const FT_MAX_KMER_CNT: u32 = 2000;
const MAX_HIGH_OCC: usize = 16;
/// hifiasm `THRESHOLD_MAX_SIZE` (Correct.h).
/// anchor.cpp:12-14 / ecovlp.cpp:16.
const OFL: f64 = 0.95;
const CH_OCC: i64 = 4;
const CH_SC: i64 = 16;
const COV_W: u64 = 3072;
/// EC mcopy call-site arguments (worker_hap_ec): mcopy_num 3, rate 0.7,
/// chain_cutoff 2, mcopy_khit_cut 32.
const MCOPY_NUM: i64 = 3;
const MCOPY_RATE: f64 = 0.7;
const CHAIN_CUTOFF: i64 = 2;
const MCOPY_KHIT_CUT: i64 = 32;

#[inline]
fn yak_hash64_64(mut key: u64) -> u64 {
    key = (!key).wrapping_add(key << 21);
    key ^= key >> 24;
    key = key.wrapping_add(key << 3).wrapping_add(key << 8);
    key ^= key >> 14;
    key = key.wrapping_add(key << 2).wrapping_add(key << 4);
    key ^= key >> 28;
    key.wrapping_add(key << 31)
}

#[inline]
fn yak_hash_long(x: &[u64; 4]) -> u64 {
    let j = if x[1] < x[3] { 0 } else { 1 };
    yak_hash64_64(x[j << 1]).wrapping_add(yak_hash64_64(x[j << 1 | 1]))
}

/// hifiasm `seq_nt4_table`: A=0, C=1, G=2, T/U=3, else 4.
#[inline]
fn nt4(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

#[inline]
fn normal_w(x: i64, y: i64) -> i64 {
    if x >= y {
        x / y
    } else {
        1
    }
}

// ---------------------------------------------------------------------------
// k-mer counting and peak finding
// ---------------------------------------------------------------------------

/// Port of `count_seq_buf_HPC` (htab.cpp:647): every HPC k-mer of `seq`
/// pushed into `sink`.
fn count_seq_hpc_keys(seq: &[u8], sink: &mut impl FnMut(u64)) {
    let mask = (1u64 << K) - 1;
    let shift = K - 1;
    let mut x = [0u64; 4];
    let mut l = 0usize;
    let mut last = 255u8;
    for &b in seq {
        let c = nt4(b);
        if c < 4 {
            if c != last {
                x[0] = (x[0] << 1 | (c & 1) as u64) & mask;
                x[1] = (x[1] << 1 | (c >> 1) as u64) & mask;
                x[2] = (x[2] >> 1) | (((1 - (c & 1)) as u64) << shift);
                x[3] = (x[3] >> 1) | (((1 - (c >> 1)) as u64) << shift);
                l += 1;
                if l >= K {
                    sink(yak_hash_long(&x));
                }
                last = c;
            }
        } else {
            l = 0;
            last = 255;
            x = [0; 4];
        }
    }
}

/// Which keys a count pass extracts from each decoded read.
#[derive(Clone, Copy)]
enum KeySource<'a> {
    /// Every HPC k-mer (build_flt's full count, htab.cpp:1163).
    AllKmers,
    /// Minimizer keys after the static flt (ha_pt_gen's count pass).
    Minimizers(&'a FxHashMap<u64, u32>),
}

impl KeySource<'_> {
    #[inline]
    fn emit(&self, seq: &[u8], sink: &mut impl FnMut(u64)) {
        match self {
            KeySource::AllKmers => count_seq_hpc_keys(seq, sink),
            KeySource::Minimizers(flt) => {
                for (info, _) in sketch_inner(seq, flt) {
                    sink(info.x);
                }
            }
        }
    }
}

/// Slots above which an in-progress exact count is abandoned for the
/// bloom-filtered two-pass: 2^31 u64 slots ~= 16 GiB resident.
/// Env override for tests / known high-error data: 0 forces the bloom path
/// unconditionally.
fn count_bail_slots() -> usize {
    std::env::var("READS_EC_COUNT_BAIL_SLOTS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1 << 31)
}

/// Cascade depth = the lowest k-mer count whose exact value any consumer of
/// this count can observe; keys below it only occupy histogram bins nobody
/// reads, so the bloom path may drop (or false-positive-admit) them freely:
///
/// - `AllKmers` feeds `analyze_count`, which reads only bins >=
///   MIN_HIST_KMER_CNT (5), and `flt`, whose cutoff is hom_cov*HIGH_FACTOR
///   (hom_cov >= 6 out of the analyzer, or the 20 default). Exact counts are
///   therefore only ever observed for keys with count >= 5.
/// - `Minimizers` feeds the same histogram analysis plus the index admission
///   window [2, YAK_MAX_COUNT-1], so counts must be exact from 2 up.
fn cascade_levels(src: &KeySource) -> usize {
    match src {
        KeySource::AllKmers => 5,
        KeySource::Minimizers(_) => 2,
    }
}

/// Count `src` keys over the whole read set. Normally one direct exact pass
/// (ha_count, htab.cpp:1163/1269); on high-error-rate data the distinct-key
/// count explodes (nearly every erroneous k-mer is unique), so when the table
/// grows past [`count_bail_slots`] before the halfway point the pass is
/// abandoned and restarted over a [`BloomSeen`] CASCADE: level j is a
/// single-probe bloom a key only reaches after j sightings (a hit at level
/// j-1 test-and-sets level j). Each level is one fetch_or per probe, so
/// occurrences of a key walk the cascade in a total order and every key with
/// count >= L deterministically reaches level L — while the error-singleton
/// flood stays at level 1. The final pass exact-counts only keys the TAIL
/// levels all contain; every count >= L lands in the table with its exact
/// value and lower counts are confined to bins no consumer reads
/// ([`cascade_levels`]), so the run's output is unchanged.
fn count_reads_keys(store: &PackedStore, threads: usize, src: KeySource) -> FrozenCounts {
    count_reads_keys_lim(store, threads, src, count_bail_slots(), cascade_levels(&src))
}

fn count_reads_keys_lim(
    store: &PackedStore,
    threads: usize,
    src: KeySource,
    bail_slots: usize,
    levels: usize,
) -> FrozenCounts {
    use rayon::prelude::*;
    let n = store.n_reads();
    let chunk = build_chunk_size(n, threads);

    // Bloom size guess when no partial exact count exists to extrapolate
    // from (forced mode): distinct <= occurrences, and occurrences are at
    // most one HPC k-mer per base (~1/8 of bases for minimizers). The filter
    // degrades gracefully when off: oversized wastes only untouched pages,
    // undersized just re-admits more inert singletons.
    let mut est_distinct = match src {
        KeySource::AllKmers => store.total_bases(),
        KeySource::Minimizers(_) => store.total_bases() / 8,
    };

    if bail_slots > 0 {
        let ct = CountTable::new();
        let bail = AtomicBool::new(false);
        let done = AtomicUsize::new(0);
        // Second curve-fit sample for the bloom sizing below: distinct keys
        // once ~n/64 reads are in (0 = bail came first, no sample).
        let sample_at = (n / 64).max(1);
        let sample_len = AtomicU64::new(0);
        (0..n.div_ceil(chunk))
            .into_par_iter()
            .map(|bi| bi * chunk)
            .map_init(
                || (ct.inserter(), Vec::<u8>::with_capacity(48 * 1024)),
                |(ins, buf), c0| {
                    for i in c0..(c0 + chunk).min(n) {
                        if bail.load(Ordering::Relaxed) {
                            break;
                        }
                        store.decode_into(i, buf);
                        src.emit(buf, &mut |k| ins.add(k));
                        let d = done.fetch_add(1, Ordering::Relaxed) + 1;
                        if d == sample_at {
                            sample_len.store(ct.total_len() as u64, Ordering::Relaxed);
                        }
                        // Late bails waste a full recount for a table that is
                        // nearly final anyway; only switch plans early enough.
                        if d % 256 == 0 && d * 2 < n && ct.total_slots() >= bail_slots {
                            bail.store(true, Ordering::Relaxed);
                            break;
                        }
                    }
                    // Always flush: the fit below reads total_len after the
                    // join, and skipped flushes would undercount it by each
                    // inserter's pending buffer (run-to-run noise in est).
                    ins.flush();
                },
            )
            .count();
        if !bail.load(Ordering::Relaxed) {
            return ct.freeze();
        }
        let progressed = done.load(Ordering::Relaxed).max(1);
        // Bloom sizing from the partial exact count. Distinct-key growth is
        // strongly concave (later reads mostly re-meet k-mers), so the old
        // single-point linear extrapolation x1.3 overshot ~2.6x on WFS-3
        // (17.9B estimated vs 6.8B true) and every cascade level inherited
        // the waste. Fit distinct(d) ~ C*d^b through the n/64 sample and the
        // bail point and extrapolate on the fitted exponent instead; b is
        // clamped to [0.3, 1] and the result stays under the emissions bound
        // (the initial est_distinct). Oversize still only costs pages;
        // undersize only re-admits inert singletons.
        let bound = est_distinct;
        let d1 = sample_at as f64;
        let l1 = sample_len.load(Ordering::Relaxed) as f64;
        let d2 = progressed as f64;
        let l2 = ct.total_len() as f64;
        let (est, exp) = if l1 > 0.0 && l2 > l1 && d2 > d1 {
            let b = ((l2 / l1).ln() / (d2 / d1).ln()).clamp(0.3, 1.0);
            (l2 * (n as f64 / d2).powf(b), b)
        } else {
            (l2 * (n as f64 / d2) * 1.15, 1.0)
        };
        est_distinct = (est as u64).clamp(ct.total_len() as u64, bound);
        // The fit's two sample points are read while parallel inserters are
        // mid-flight (and early bail returns skip their flush), so est wobbles
        // a few percent run to run. BloomSeen rounds words up to a power of
        // two, so a wobble that straddles a 2x boundary flips the whole
        // cascade between two sizes (observed 7.75 vs 15.49GiB on WFS-3,
        // hwm 63 vs 71GB). The pin makes sizing (and thus the memory
        // footprint and benchmark comparability) deterministic for a fixed
        // input; sizing only steers inert false-positive riders, never the
        // counted keys, so outputs stay byte-identical with or without it.
        if let Some(v) = std::env::var("READS_EC_EST_DISTINCT")
            .ok()
            .and_then(|v| v.trim().parse::<u64>().ok())
        {
            if v > 0 {
                est_distinct = v.min(bound);
                log::info!("[chain] est pinned via READS_EC_EST_DISTINCT: {est_distinct}");
            }
        }
        let slots_gb = ct.total_slots() as f64 * 8.0 / (1 << 30) as f64;
        drop(ct);
        crate::packed::alloc_release();
        log::info!(
            "[chain] count table hit {:.1}GB of slots at {}/{} reads; restarting as bloom-filtered two-pass",
            slots_gb, progressed, n
        );
        log::info!(
            "[chain] bloom sizing: samples {}@{}/{} reads, exponent {:.3} -> est {} distinct keys",
            l1 as u64, sample_at, n, exp, est_distinct
        );
    }

    // Level 1 sees every distinct key; each deeper level holds roughly the
    // previous level's repeaters. Sizes are guesses — undersizing only raises
    // that level's false-positive rate, which admits extra low-count keys
    // into inert bins but never drops a key that must be counted. The decay
    // is a flat /2 per level: the repeater tail of real data falls far
    // slower than the old /4^i (WFS-3 sized level 5 for 70M keys, 591M
    // arrived, and the saturated filter false-positived ~3B inert keys into
    // the exact table).
    let mut cascade = Vec::with_capacity(levels);
    cascade.push(BloomSeen::for_expected(est_distinct));
    for i in 1..levels {
        cascade.push(BloomSeen::for_expected((est_distinct >> i).max(1 << 20)));
    }
    log::info!(
        "[chain] bloom cascade count: est. {} distinct keys, {} levels, {:.1}GB",
        est_distinct,
        levels,
        cascade.iter().map(|b| b.approx_bytes()).sum::<usize>() as f64 / (1 << 30) as f64
    );

    // Pass 1: walk every key up the cascade (no exact table resident).
    (0..n.div_ceil(chunk))
        .into_par_iter()
        .map(|bi| bi * chunk)
        .for_each_init(
            || Vec::<u8>::with_capacity(48 * 1024),
            |buf, c0| {
                for i in c0..(c0 + chunk).min(n) {
                    store.decode_into(i, buf);
                    src.emit(buf, &mut |k| {
                        for b in cascade.iter() {
                            if !b.test_and_set(k) {
                                break;
                            }
                        }
                    });
                }
            },
        );
    for (i, b) in cascade.iter().enumerate() {
        log::info!(
            "[chain] cascade level {}: ~{} distinct keys reached",
            i + 1,
            b.estimated_distinct()
        );
    }

    // Pass 2: exact-count only keys the TAIL levels have all seen. Every key
    // with count >= `levels` deterministically set its bit in every level
    // (occurrences walk the cascade in a strict total order), so an AND over
    // the last few levels admits all of them with the exact count while the
    // per-level false-positive rates multiply down to ~nothing; admitted
    // lower-count riders land in bins no consumer reads, so the filtered
    // table is output-equivalent to the full one. Pre-size from the last
    // level's fill so the table skips its multi-GB doubling transients.
    let ct = CountTable::new();
    ct.presize(cascade.last().unwrap().estimated_distinct() as usize);
    let tails = &cascade[levels - levels.min(3)..];
    (0..n.div_ceil(chunk))
        .into_par_iter()
        .map(|bi| bi * chunk)
        .for_each_init(
            || (ct.inserter(), Vec::<u8>::with_capacity(48 * 1024)),
            |(ins, buf), c0| {
                for i in c0..(c0 + chunk).min(n) {
                    store.decode_into(i, buf);
                    src.emit(buf, &mut |k| {
                        // least-filled (lowest false-positive) level first so
                        // non-admitted keys usually reject on the first probe
                        if tails.iter().all(|b| b.contains(k)) {
                            ins.add(k);
                        }
                    });
                }
                ins.flush();
            },
        );
    ct.freeze()
}

/// Port of `ha_analyze_count` (hist.cpp:74) with `m_peak_hom <= 0` (no genome
/// size given). Returns peak_hom; the side peaks only matter via peak_het,
/// which the EC weights do not use.
#[allow(unused_assignments)]
fn analyze_count(cnt: &[u64; YAK_MAX_COUNT + 1], start_cnt: usize) -> Option<(usize, i64)> {
    const N_CNT: usize = YAK_MAX_COUNT + 1;
    let start = if cnt[1] > 0 { 1usize } else { 2 };
    let mut low_i = start.max(start_cnt);
    let mut i = low_i + 1;
    while i < N_CNT {
        if cnt[i] > cnt[i - 1] {
            break;
        }
        i += 1;
    }
    low_i = i - 1;
    if low_i == N_CNT - 1 {
        return None; // low coverage
    }
    // highest peak
    let mut max_i = low_i + 1;
    let mut max = cnt[max_i];
    i = low_i + 1;
    while i < N_CNT {
        if cnt[i] > max {
            max = cnt[i];
            max_i = i;
        }
        i += 1;
    }
    // smaller peak on the low end
    let mut max2: i64 = -1;
    let mut max2_i: i64 = -1;
    i = max_i - 1;
    while i > low_i {
        if cnt[i] >= cnt[i - 1] && cnt[i] >= cnt[i + 1] && cnt[i] as i64 > max2 {
            max2 = cnt[i] as i64;
            max2_i = i as i64;
        }
        i -= 1;
    }
    if max2_i > low_i as i64 && max2_i < max_i as i64 {
        let mut min = max;
        i = max2_i as usize + 1;
        while i < max_i {
            if cnt[i] < min {
                min = cnt[i];
            }
            i += 1;
        }
        if (max2 as f64) < max as f64 * 0.05 || min as f64 > max2 as f64 * 0.95 {
            max2 = -1;
            max2_i = -1;
        }
    }
    // smaller peak on the high end
    let mut max3: i64 = -1;
    let mut max3_i: i64 = -1;
    i = max_i + 1;
    while i + 1 < N_CNT {
        if cnt[i] >= cnt[i - 1] && cnt[i] >= cnt[i + 1] && cnt[i] as i64 > max3 {
            max3 = cnt[i] as i64;
            max3_i = i as i64;
        }
        i += 1;
    }
    if max3_i > max_i as i64 {
        let mut min = max;
        i = max_i + 1;
        while (i as i64) < max3_i {
            if cnt[i] < min {
                min = cnt[i];
            }
            i += 1;
        }
        if (max3 as f64) < max as f64 * 0.05
            || min as f64 > max3 as f64 * 0.95
            || max3_i as f64 > max_i as f64 * 2.5
        {
            max3 = -1;
            max3_i = -1;
        }
    }
    // C (hist.cpp:149-156, m_peak_hom < 0 path): a right-side peak means the
    // homozygous peak sits high (max3_i) and the main peak is the
    // heterozygous one; otherwise the main peak is homozygous and a valid
    // left peak (max2_i, -1 when absent) is the heterozygous one.
    if max3_i > 0 {
        Some((max3_i as usize, max_i as i64))
    } else {
        Some((max_i, max2_i))
    }
}

// ---------------------------------------------------------------------------
// Minimizer sketch (mz1_ha_sketch, sketch.cpp:454)
// ---------------------------------------------------------------------------

/// Internal sketch record. `rid` is reused the way the C uses `ha_mz1_t.rid`
/// before the final overwrite: 0 = ordinary k-mer, >0 = high-frequency count,
/// `u32::MAX` = dummy (filtered / placeholder).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Info {
    x: u64,
    rid: u32,
    pos: u32,
    span: u8,
    rev: bool,
}

const DUMMY: Info = Info { x: u64::MAX, rid: (1 << 28) - 1, pos: 0, span: 0, rev: false };

/// Ordering `mz1_mzcmp` (sketch.cpp:184): by rid, then by hash.
#[inline]
fn mzcmp(a: &Info, b: &Info) -> i32 {
    if a.rid != b.rid {
        if a.rid < b.rid {
            -1
        } else {
            1
        }
    } else if a.x != b.x {
        if a.x < b.x {
            -1
        } else {
            1
        }
    } else {
        0
    }
}

/// Effective high-frequency count for a k-mer hash, mirroring
/// `ha_ft_cnt` + the sketch's `filtered` test (sketch.cpp:509-516):
/// absent from the filter table -> 0; count at/over the cap -> hard-filter.
#[inline]
fn ft_cnt(flt: &FxHashMap<u64, u32>, x: u64) -> (u32, bool) {
    match flt.get(&x) {
        None => (0, false),
        Some(&c) if c >= FT_HARD_CUTOFF => (c, true),
        Some(&c) => (c, false),
    }
}

/// Port of `mz1_ha_sketch` + `select_mz_h` (sketch.cpp:454,247).
///
/// Returns minimizers with `.rid` reset to 0 (the C overwrites it with the
/// read id at the end; we never need it), each paired with the k-mer ordinal
/// `l` at emission (`mt` in the C, used by `select_mz_h`'s windows).
fn sketch(seq: &[u8], flt: &FxHashMap<u64, u32>) -> Vec<(Info, u32)> {
    sketch_inner(seq, flt)
}

fn sketch_inner(seq: &[u8], flt: &FxHashMap<u64, u32>) -> Vec<(Info, u32)> {
    let len = seq.len();
    let mask = (1u64 << K) - 1;
    let shift1 = K - 1;
    let mut kmer = [0u64; 4];
    let mut l: i64 = 0;
    // total non-symmetric k-mer count (`tl` in C; never reset at N) —
    // select_mz_h's `tot_l`.
    let mut tl: i64 = 0;
    let mut kmer_span: i64 = 0;
    let mut tq = [0i64; K];
    let mut tq_head = 0usize;
    let mut tq_len = 0usize;

    let mut buf = vec![DUMMY; W];
    let mut buf_p = vec![0u32; W];
    let mut min = DUMMY;
    let mut min_pos = 0usize;
    let mut min_s = 0u32;
    let mut buf_pos = 0usize;
    let mut out: Vec<(Info, u32)> = Vec::with_capacity(len / W + 8);
    let mut l_out: Vec<u32> = Vec::with_capacity(len / W + 8);

    let wki = (W + K) as i64;
    let wki1 = (W + K - 1) as i64;

    let emit = |out: &mut Vec<(Info, u32)>, l_out: &mut Vec<u32>, info: Info, lv: u32| {
        out.push((info, lv));
        l_out.push(lv);
    };

    let mut i = 0usize;
    while i < len {
        let c = nt4(seq[i]);
        let mut info = DUMMY;
        if c < 4 {
            // HPC: collapse the homopolymer run, track its span.
            let mut skip_len: i64 = 1;
            if i + 1 < len && nt4(seq[i + 1]) == c {
                skip_len = 2;
                while i + (skip_len as usize) < len && nt4(seq[i + skip_len as usize]) == c {
                    skip_len += 1;
                }
                i += skip_len as usize - 1;
            }
            // homopolymer-span ring (the C's tq window of the last K spans):
            // fixed array, no VecDeque grows/pops per base
            if tq_len == K {
                kmer_span -= tq[tq_head];
                tq_head = (tq_head + 1) % K;
            } else {
                tq_len += 1;
            }
            tq[(tq_head + tq_len - 1) % K] = skip_len;
            kmer_span += skip_len;
            kmer[0] = (kmer[0] << 1 | (c & 1) as u64) & mask;
            kmer[1] = (kmer[1] << 1 | (c >> 1) as u64) & mask;
            kmer[2] = (kmer[2] >> 1) | (((1 - (c & 1)) as u64) << shift1);
            kmer[3] = (kmer[3] >> 1) | (((1 - (c >> 1)) as u64) << shift1);
            if kmer[1] != kmer[3] {
                // not a symmetric k-mer
                let z = kmer[1] < kmer[3];
                l += 1;
                tl += 1;
                if l >= K as i64 && kmer_span < 256 {
                    let y = yak_hash_long(&kmer);
                    let (cnt, filtered) = ft_cnt(flt, y);
                    if !filtered {
                        info = Info { x: y, rid: cnt, pos: i as u32, span: kmer_span as u8, rev: !z };
                    }
                }
                buf[buf_pos] = info;
                buf_p[buf_pos] = l as u32;
                // first full window: flush identical k-mers not yet stored
                if l == wki1 && min.x != u64::MAX {
                    for j in buf_pos + 1..W {
                        if mzcmp(&min, &buf[j]) == 0 && buf[j].pos != min.pos {
                            emit(&mut out, &mut l_out, buf[j], buf_p[j]);
                        }
                    }
                    for j in 0..buf_pos {
                        if mzcmp(&min, &buf[j]) == 0 && buf[j].pos != min.pos {
                            emit(&mut out, &mut l_out, buf[j], buf_p[j]);
                        }
                    }
                }
                if mzcmp(&min, &info) >= 0 {
                    // new minimum; write the old one
                    if l >= wki && min.x != u64::MAX {
                        emit(&mut out, &mut l_out, min, min_s);
                    }
                    min = info;
                    min_pos = buf_pos;
                    min_s = buf_p[buf_pos];
                } else if buf_pos == min_pos {
                    // old minimum moved out of the window
                    if l >= wki1 && min.x != u64::MAX {
                        emit(&mut out, &mut l_out, min, min_s);
                    }
                    min = DUMMY;
                    for j in buf_pos + 1..W {
                        if mzcmp(&min, &buf[j]) >= 0 {
                            min = buf[j];
                            min_pos = j;
                            min_s = buf_p[j];
                        }
                    }
                    for j in 0..=buf_pos {
                        if mzcmp(&min, &buf[j]) >= 0 {
                            min = buf[j];
                            min_pos = j;
                            min_s = buf_p[j];
                        }
                    }
                    if l >= wki1 && min.x != u64::MAX {
                        for j in buf_pos + 1..W {
                            if mzcmp(&min, &buf[j]) == 0 && min.pos != buf[j].pos {
                                emit(&mut out, &mut l_out, buf[j], buf_p[j]);
                            }
                        }
                        for j in 0..=buf_pos {
                            if mzcmp(&min, &buf[j]) == 0 && min.pos != buf[j].pos {
                                emit(&mut out, &mut l_out, buf[j], buf_p[j]);
                            }
                        }
                    }
                }
                buf_pos += 1;
                if buf_pos == W {
                    buf_pos = 0;
                }
            }
            // symmetric k-mers: the C `continue`s before the buf write, so
            // neither the slot nor buf_pos advances.
        } else {
            l = 0;
            tq_head = 0;
            tq_len = 0;
            kmer_span = 0;
            kmer = [0; 4];
            buf[buf_pos] = info; // dummy
            buf_p[buf_pos] = l as u32;
            if mzcmp(&min, &info) >= 0 {
                if l >= wki && min.x != u64::MAX {
                    emit(&mut out, &mut l_out, min, min_s);
                }
                min = info;
                min_pos = buf_pos;
                min_s = buf_p[buf_pos];
            } else if buf_pos == min_pos {
                if l >= wki1 && min.x != u64::MAX {
                    emit(&mut out, &mut l_out, min, min_s);
                }
                min = DUMMY;
                for j in buf_pos + 1..W {
                    if mzcmp(&min, &buf[j]) >= 0 {
                        min = buf[j];
                        min_pos = j;
                        min_s = buf_p[j];
                    }
                }
                for j in 0..=buf_pos {
                    if mzcmp(&min, &buf[j]) >= 0 {
                        min = buf[j];
                        min_pos = j;
                        min_s = buf_p[j];
                    }
                }
            }
            buf_pos += 1;
            if buf_pos == W {
                buf_pos = 0;
            }
        }
        i += 1;
    }
    if min.x != u64::MAX {
        emit(&mut out, &mut l_out, min, min_s);
    }
    select_mz_h(&mut out, len, tl);
    // the C finally overwrites rid with the read id; ours carries no read id
    for (info, _) in out.iter_mut() {
        info.rid = 0;
    }
    out
}

/// `mzcmp_l` (sketch.cpp:217): among valid indices, high-frequency (rid>0)
/// entries order before ordinary ones; only when both are high-frequency is
/// the full (rid, x) comparison used. Negative indices are "smaller".
#[inline]
fn mzcmp_l(p: &[(Info, u32)], ai: i64, bi: i64) -> i32 {
    if ai >= 0 && bi >= 0 {
        let (a, b) = (p[ai as usize].0, p[bi as usize].0);
        if a.rid > 0 && b.rid > 0 {
            return mzcmp(&a, &b);
        }
        return (a.rid == 0) as i32 - (b.rid == 0) as i32;
    }
    (ai < 0) as i32 - (bi < 0) as i32
}

#[inline]
fn am(p: &[(Info, u32)], i: usize) -> bool {
    p[i].0.rid > 0
}

/// Port of `select_mz_h` + `hf_select` (sketch.cpp:247,194): downsample
/// consecutive runs of high-frequency minimizers, keeping the per-window
/// minimum inside each `mz_rewin`-wide span of k-mer ordinals or, failing
/// those, up to `max_high_occ` least-frequent ones per run.
fn select_mz_h(p: &mut Vec<(Info, u32)>, len: usize, tot_l: i64) {
    let n = p.len();
    if n == 0 {
        return;
    }
    // C takes w = asm_opt.mz_rewin (1000, CommandLines.cpp:267), so both the
    // qfw threshold and the sliding windows span ~1000 k-mer ORDINALS
    // (gl values), not the w=51 minimizer window; ws = w + k - 1.
    let ws = MZ_REWIN + (K as i64) - 1;
    // any high-frequency streak long enough to matter?
    let mut present = false;
    let mut last0: i64 = -1;
    for i in 0..=n {
        if i == n || !am(p, i) {
            if i as i64 - last0 > 1 {
                let ps = if last0 < 0 { 0 } else { p[last0 as usize].0.pos as i64 };
                let pe = if i == n { len as i64 } else { p[i].0.pos as i64 };
                if ((pe - ps) as f64 / SAMPLE_DIST as f64 + 0.499) as i32 > 0 {
                    present = true;
                    break;
                }
            }
            last0 = i as i64;
        }
    }
    if !present {
        return;
    }

    let gl = |p: &[(Info, u32)], i: usize| p[i].1 as i64;
    let mut mt = vec![0u64; n];
    const FLAG: u64 = 0x1_0000_0000;

    // qfw (sketch.cpp:226): mark window minima at the first window position;
    // C's third case tests tot_l (total k-mer ordinals), not the bp length.
    // If the read is shorter than one full window (qfw consumed everything),
    // C jumps straight to the squeeze: no marking, no clearing, no
    // hf_select — every high-frequency minimizer is dropped.
    let mut i = 0usize;
    while i < n {
        if gl(p, i) >= ws
            || (i + 1 < n && gl(p, i) < ws && gl(p, i + 1) > ws)
            || (i + 1 == n && tot_l >= ws && gl(p, i) < ws)
        {
            break;
        }
        i += 1;
    }
    if i < n {
        let mut mi: i64 = -1;
        for m in 0..=i {
            if !am(p, m) {
                continue;
            }
            if mi < 0 || mzcmp_l(p, mi, m as i64) >= 0 {
                mi = m as i64;
            }
        }
        if mi >= 0 && am(p, mi as usize) {
            for m in 0..=i {
                if !am(p, m) {
                    continue;
                }
                if mzcmp_l(p, mi, m as i64) == 0 {
                    mt[m] |= FLAG;
                }
            }
        }

        // sliding window pass (window width mz_rewin ordinals)
        let mut si = 0usize;
        i += 1;
        while i < n {
            while si < i && gl(p, si) + MZ_REWIN <= gl(p, i) {
                si += 1;
            }
            if mzcmp_l(p, i as i64, mi) <= 0 {
                if mi >= 0 && am(p, mi as usize) {
                    mt[mi as usize] |= FLAG;
                }
                mi = i as i64;
            } else if si as i64 > mi {
                if mi >= 0 && am(p, mi as usize) {
                    mt[mi as usize] |= FLAG;
                }
                mi = -1;
                for m in si..=i {
                    if mzcmp_l(p, mi, m as i64) >= 0 {
                        mi = m as i64;
                    }
                }
                if mi >= 0 && am(p, mi as usize) {
                    for m in si..=i {
                        if !am(p, m) {
                            continue;
                        }
                        if mzcmp_l(p, mi, m as i64) == 0 {
                            mt[m] |= FLAG;
                        }
                    }
                }
            }
            i += 1;
        }
        if mi >= 0 && am(p, mi as usize) {
            mt[mi as usize] |= FLAG;
        }
        // trailing partial windows (C: GL(si) + w <= tot_l + 1)
        i = n - 1;
        while si < n && gl(p, si) + MZ_REWIN <= tot_l + 1 {
            if si as i64 > mi {
                if mi >= 0 && am(p, mi as usize) {
                    mt[mi as usize] |= FLAG;
                }
                mi = -1;
                for m in si..=i {
                    if mzcmp_l(p, mi, m as i64) >= 0 {
                        mi = m as i64;
                    }
                }
                if mi >= 0 && am(p, mi as usize) {
                    for m in si..=i {
                        if !am(p, m) {
                            continue;
                        }
                        if mzcmp_l(p, mi, m as i64) == 0 {
                            mt[m] |= FLAG;
                        }
                    }
                }
            }
            si += 1;
        }

        // per-streak clearing
        let mut last0: i64 = -1;
        for i in 0..=n {
            if i == n || p[i].0.rid == 0 {
                if i as i64 - last0 > 1 {
                    let ps = if last0 < 0 { 0 } else { p[last0 as usize].0.pos as i64 };
                    let pe = if i == n { len as i64 } else { p[i].0.pos as i64 };
                    if ((pe - ps) as f64 / SAMPLE_DIST as f64 + 0.499) as i32 > 0 {
                        let mut kept = 0usize;
                        for m in (last0 + 1) as usize..i {
                            if mt[m] & FLAG != 0 {
                                p[m].0.rid = 0;
                                kept += 1;
                            }
                        }
                        if kept == 0 {
                            hf_select(p, last0, i as i64, len);
                        }
                    }
                }
                last0 = i as i64;
            }
        }
    }

    // squeeze out the still-high-frequency minimizers
    let mut m = 0usize;
    for i in 0..n {
        if p[i].0.rid == 0 {
            p[m] = p[i];
            m += 1;
        }
    }
    p.truncate(m);
}

/// Port of `hf_select` (sketch.cpp:194): keep up to `max_high_occ`
/// least-(count, hash) minimizers of the streak `[si, ei)`, and only those
/// whose count is below the streak span.
fn hf_select(p: &mut [(Info, u32)], si: i64, ei: i64, len: usize) {
    if ei - si <= 1 {
        return;
    }
    let ps = if si < 0 { 0 } else { p[si as usize].0.pos as i64 };
    let pe = if ei as usize == p.len() { len as i64 } else { p[ei as usize].0.pos as i64 };
    let mut max_high_occ = ((pe - ps) as f64 / SAMPLE_DIST as f64 + 0.499) as usize;
    if max_high_occ > MAX_HIGH_OCC {
        max_high_occ = MAX_HIGH_OCC;
    }
    let mut sel: Vec<Info> = Vec::with_capacity(max_high_occ + 1);
    let st = if si < 0 { 0 } else { si as usize + 1 };
    let en = ei as usize;
    for j in st..en {
        let info = p[j].0;
        if sel.len() < max_high_occ {
            sel.push(info);
            sel.sort_by(|a, b| mzcmp(a, b).cmp(&0));
        } else if matches!(sel.last(), Some(worst) if mzcmp(&info, worst) < 0) {
            *sel.last_mut().unwrap() = info;
            sel.sort_by(|a, b| mzcmp(a, b).cmp(&0));
        }
    }
    for keep in sel {
        if keep.rid < (pe - ps) as u32 {
            for item in p.iter_mut().take(en).skip(st) {
                if item.0.x == keep.x && item.0.pos == keep.pos {
                    item.0.rid = 0;
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Position index (ha_pt_gen_dp, htab.cpp:1216)
// ---------------------------------------------------------------------------

/// Position index entry packed into one u64: rid (27 bits) | rev (1) |
/// pos (28) | span (8). Sorting the packed word orders positions by
/// (rid, rev, pos, span), which matches the sequential insertion order
/// (reads ascending; per-read minimizers emitted in pos order), so the
/// CSR index is bit-identical to the old per-key Vec layout.
#[inline]
fn pack_idx_pos(rid: u32, rev: bool, pos: u32, span: u8) -> u64 {
    debug_assert!(rid < (1 << 27) && pos < (1 << 28));
    ((rid as u64) << 37) | ((rev as u64) << 36) | ((pos as u64) << 8) | span as u64
}

#[inline]
fn unpack_idx_pos(v: u64) -> (u32, bool, u32, u8) {
    (
        (v >> 37) as u32,
        (v >> 36) & 1 == 1,
        ((v >> 8) as u32) & ((1 << 28) - 1),
        (v & 0xff) as u8,
    )
}

/// Minimizer-position index in CSR form: sorted `keys`, `offs[slot]..offs[slot+1]`
/// ranges into the packed `entries` (ha_pt_gen_dp's flat layout; one u64 per
/// position instead of a Vec per k-mer — the per-key Vec headers alone cost
/// ~10x this structure's overhead at full scale).
/// CSR over the sorted (key, packed-position) pairs. The sorted pair vector
/// IS the arena — positions are read out of it in place instead of being
/// copied into a second `entries` vector, which at full scale doubled the
/// index transient (~+2.2GB at peak, DD-24).
/// CSR over the sorted (key, packed-position) pairs. After the keys/offsets
/// are built, the arena is compacted in place to bare positions (forward
/// overwrite, dest < src), halving it at full scale (~4.4 -> 2.2GB, DD-24).
///
/// `bucket[b]` is the first key slot whose top bits (`key >> bucket_shift`)
/// reach `b`; the per-query minimizer lookup narrows the binary search to a
/// ~16-key range with one probe into a ≤4MB table. A plain binary search over
/// the full sorted key array cost ~26 dependent cache misses per minimizer,
/// which dominated the candidate pass at full scale.
struct IdxCsr {
    keys: Vec<u64>,
    offs: Vec<u32>,
    arena: Vec<u64>,
    bucket: Vec<u32>,
    bucket_shift: u32,
}

impl IdxCsr {
    #[inline]
    fn get(&self, k: u64) -> Option<&[u64]> {
        let b = (k >> self.bucket_shift) as usize;
        let lo = self.bucket[b] as usize;
        let hi = self.bucket[b + 1] as usize;
        let slot = lo + self.keys[lo..hi].binary_search(&k).ok()?;
        Some(&self.arena[self.offs[slot] as usize..self.offs[slot + 1] as usize])
    }
}

/// Round-0-once high-frequency filter table (`ha_ft_gen`, htab.cpp:1156):
/// count every HPC k-mer of the read set into a throwaway [`CountTable`],
/// find the hom peak in the full histogram, and freeze the k-mers with
/// count >= hom_cov x HIGH_FACTOR into the static `flt` table (gen_hh caps
/// values at `max_kmer_cnt` and marks above-cap counts for hard filtering,
/// htab.cpp:1058-1076). The count table is dropped before returning so the
/// rounds never hold the full-k-mer memory. Also returns the initial
/// `max_n_chain` (ha_opt_update_cov, CommandLines.cpp:412-419).
/// Work-unit size for the store-wide sketch passes (`build_flt` and
/// `ChainIndex::build`). A fixed 32k reads gave only 9 units for the
/// 272,739-read full set, so 32 and 64 threads ran the count/collect passes
/// in the same wall time; size the unit for threads x 8 and keep the
/// per-chunk scratch modest.
fn build_chunk_size(n: usize, threads: usize) -> usize {
    n.div_ceil(threads.max(1) * 8).clamp(256, 32768)
}

pub fn build_flt(store: &PackedStore, threads: usize) -> (Arc<FxHashMap<u64, u32>>, u32, i32, i32) {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .expect("build rayon pool");
    pool.install(|| build_flt_inner(store, threads))
}

fn build_flt_inner(store: &PackedStore, threads: usize) -> (Arc<FxHashMap<u64, u32>>, u32, i32, i32) {
    use rayon::prelude::*;
    // 1. full k-mer count (ha_count, htab.cpp:1163); reads decoded per chunk
    //    straight out of the 2-bit store (DD-25). The watchdog inside
    //    count_reads_keys restarts as a bloom-cascade count if the exact
    //    table outgrows the slot cap (high-error-rate data).
    let tb = std::time::Instant::now();
    let frozen = count_reads_keys(store, threads, KeySource::AllKmers);
    let t_count = tb.elapsed();

    // 2. full histogram -> hom peak -> cutoff
    //    (ha_ct_hist + ha_analyze_count + high_factor, htab.cpp:1175-1181)
    let tb = std::time::Instant::now();
    let hist = frozen.histogram();
    let distinct = frozen.distinct();
    let (hom_cov, het_cov) = analyze_count(&hist, MIN_HIST_KMER_CNT).unwrap_or((20, -1));
    let hom_cov = hom_cov as u32;
    let mut cutoff = (hom_cov as f64 * HIGH_FACTOR) as u32;
    if cutoff > YAK_MAX_COUNT as u32 - 1 {
        cutoff = YAK_MAX_COUNT as u32 - 1;
    }

    // 3. flt = k-mers with count in [cutoff, YAK_MAX_COUNT]
    //    (ha_ct_shrink + gen_hh, htab.cpp:1183-1184). gen_hh stores
    //    min(cnt, max_kmer_cnt=2000, CommandLines.cpp:271) and marks
    //    counts above the cap INT16_MAX, which ha_ft_cnt turns into a
    //    hard filter at sketch time (htab.cpp:1076,1089). A cutoff below 2
    //    degenerates to "filter everything": with the unified count table
    //    (singletons included) that is just the same count >= cutoff test.
    let parts: Vec<Vec<(u64, u32)>> = (0..frozen.n_shards())
        .into_par_iter()
        .map(|i| {
            frozen
                .shard_items(i)
                .filter(|&(_, c)| c >= cutoff)
                .map(|(k, c)| (k, if c > FT_MAX_KMER_CNT { FT_HARD_CUTOFF } else { c }))
                .collect()
        })
        .collect();
    let n_flt: usize = parts.iter().map(|p| p.len()).sum();
    let mut flt: FxHashMap<u64, u32> = FxHashMap::default();
    flt.reserve(n_flt);
    for p in parts {
        for (k, v) in p {
            flt.insert(k, v);
        }
    }
    drop(frozen);
    // the full k-mer table was multi-GB; give it back before the rounds start
    crate::packed::alloc_release();
    let t_hist_flt = tb.elapsed();
    // ha_opt_update_cov (CommandLines.cpp:412-419): max_n_chain tracks
    // max(旧值, round(hom_cov * high_factor)) — monotonically non-decreasing,
    // floored at MIN_N_CHAIN=100 (CommandLines.h:29).
    let max_n_chain = (((hom_cov as f64 * HIGH_FACTOR) + 0.499) as u32).max(MAX_N_CHAIN as u32);
    log::info!(
        "[chain] build split (fullcount, once): count {:.1?}, hist+flt {:.1?}",
        t_count, t_hist_flt
    );
    log::debug!(
        "[chain] distinct k-mers: {}, hom_cov(peak_hom): {}, cutoff: {}, flt keys: {}, max_n_chain: {}",
        distinct,
        hom_cov,
        cutoff,
        flt.len(),
        max_n_chain
    );
    (Arc::new(flt), max_n_chain, hom_cov as i32, het_cov as i32)
}

/// The all-vs-all chaining index for one correction round.
pub struct ChainIndex {
    idx: IdxCsr,
    /// Static high-frequency k-mer table shared by all rounds (built once
    /// from the round-0 full k-mer counts, ha_ft_gen, htab.cpp:1156).
    flt: Arc<FxHashMap<u64, u32>>,
    /// This round's hom peak from the minimizer count histogram
    /// (ha_pt_gen's ha_analyze_count, htab.cpp:1274) is folded into
    /// [`Self::occ_weight`] at build time.
    ///
    /// Occurrence-weight lookup indexed by minimizer count (the
    /// `minimizers_qgen0` anchor.cpp:1066-1075 weight): depends only on the
    /// count and this round's hom_cov, so the per-hit path avoids div_ceil +
    /// powf for every candidate occurrence (billions per round).
    occ_weight: Vec<u32>,
    /// Running `asm_opt.max_n_chain` (ha_opt_update_cov monotonic max,
    /// CommandLines.cpp:412-419) as of this round: max over the initial
    /// build_flt value and round(hom_cov * HIGH_FACTOR) of every round so
    /// far. Consumed by the `max_n_chain` per-ov-type chain filter
    /// (anchor.cpp:1953-2058).
    pub max_n_chain: usize,
    /// This round's k-mer depth peaks (ha_pt_gen's ha_analyze_count). The C
    /// re-assigns `asm_opt.hom_cov`/`het_cov` on every round rebuild and
    /// dumps the LAST round's values to `<prefix>.ec.bin`
    /// (`write_All_reads`, Process_Read.cpp:110-111).
    pub hom_cov: i32,
    pub het_cov: i32,
}

impl ChainIndex {
    /// Build the round's position index over `seqs`: sketch all reads and
    /// count the minimizer keys, find this round's hom peak, then collect
    /// positions for k-mers with minimizer count in [2, YAK_MAX_COUNT-1]
    /// (`ha_pt_gen`'s flt_tab != 0 branch, htab.cpp:1269-1295).
    /// `max_n_chain_in` is the running value from the previous round
    /// (ha_opt_update_cov's monotonic max, CommandLines.cpp:412-419).
    pub fn build(
        store: &PackedStore,
        flt: &Arc<FxHashMap<u64, u32>>,
        threads: usize,
        max_n_chain_in: u32,
    ) -> Self {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads.max(1))
            .build()
            .expect("build rayon pool");
        pool.install(|| Self::build_inner(store, flt, threads, max_n_chain_in))
    }

    fn build_inner(
        store: &PackedStore,
        flt: &Arc<FxHashMap<u64, u32>>,
        threads: usize,
        max_n_chain_in: u32,
    ) -> Self {
        use rayon::prelude::*;
        // Chunking only bounds transient per-chunk scratch (decode buffers,
        // local pair buffers); the shared counter and the pair sink below
        // never duplicate per-chunk state, so memory does not scale with
        // the number of concurrent chunks. Reads are decoded out of the
        // 2-bit store per pass (DD-25; ~3 decode passes per round total).
        let n = store.n_reads();
        let chunk = build_chunk_size(n, threads);

        // 1. count minimizer keys over the whole set (first ha_count pass,
        //    htab.cpp:1269). sketch_inner already applies the static flt
        //    (sketch.cpp:509-516), so hard-filtered k-mers never arrive.
        //    Same bloom-cascade bailout as build_flt for high-error-rate data.
        let tb = std::time::Instant::now();
        let frozen = count_reads_keys(store, threads, KeySource::Minimizers(flt));
        let t_count = tb.elapsed();

        // 2. minimizer histogram -> this round's hom peak (ha_ct_hist +
        //    ha_analyze_count, htab.cpp:1272-1277). Admission is
        //    ha_ct_shrink(ct, 2, YAK_MAX_COUNT-1) of the flt_tab != 0
        //    branch (htab.cpp:1288).
        let tb = std::time::Instant::now();
        let hist = frozen.histogram();
        let distinct = frozen.distinct();
        let (hom_cov, het_cov) = analyze_count(&hist, MIN_HIST_KMER_CNT).unwrap_or((20, -1));
        let hom_cov = hom_cov as u32;
        // occurrence weights (minimizers_qgen0 anchor.cpp:1066-1075): the
        // weight depends only on the minimizer count and this round's
        // hom_cov, so bake the table once instead of running div_ceil+powf
        // for every candidate occurrence (billions per round).
        let max_cnt = ((hom_cov as f64 * (2.0 - KMER_GOOD_RATIO)) as u32).max(2);
        let min_cnt = (((hom_cov as f64 * KMER_GOOD_RATIO) as u32).max(2)).max(2);
        let occ_weight: Vec<u32> = (0..=YAK_MAX_COUNT)
            .map(|occ| {
                let occ = occ as u32;
                if occ < max_cnt && occ > min_cnt {
                    1
                } else if occ <= min_cnt {
                    2
                } else {
                    let w0 = 1 + occ.div_ceil(max_cnt << 1);
                    (w0 as f64).powf(1.1) as u32
                }
            })
            .collect();
        let admit_hi = YAK_MAX_COUNT as u32 - 1;
        log::debug!(
            "[chain] minimizer hist[1..32]: {:?}",
            &hist[1..32.min(hist.len())]
        );
        // exact number of admitted (key, occurrence) pairs: the sink is
        // pre-sized so its growth never doubles multi-GB blocks while the
        // count table is still resident (v10 memory fix)
        let admitted_total: usize = (0..frozen.n_shards())
            .into_par_iter()
            .map(|si| {
                frozen
                    .shard_items(si)
                    .filter(|&(_, c)| (2..=admit_hi).contains(&c))
                    .map(|(_, c)| c as usize)
                    .sum::<usize>()
            })
            .sum();
        let t_hist = tb.elapsed();

        // 3. minimizer positions for k-mers with count in [2, 4094],
        //    collected as (key, packed entry) pairs into one shared sink,
        //    then sorted into CSR. The sort key reproduces the sequential
        //    insertion order within each k-mer, so downstream sees the exact
        //    same candidate stream as before.
        let tb = std::time::Instant::now();
        let sink: std::sync::Mutex<Vec<(u64, u64)>> =
            std::sync::Mutex::new(Vec::with_capacity(admitted_total));
        // Reuse one pair buffer and one decode buffer per worker: the finer
        // work units otherwise leave a live local buffer per concurrent chunk
        // (up to threads x 8) and pushed the full-run peak RSS up by ~0.7GB.
        (0..n.div_ceil(chunk)).into_par_iter().for_each_init(
            || (Vec::<(u64, u64)>::new(), Vec::<u8>::with_capacity(48 * 1024)),
            |(local, buf), bi| {
                let c0 = bi * chunk;
                local.clear();
                for i in c0..(c0 + chunk).min(n) {
                    store.decode_into(i, buf);
                    for (info, _) in sketch_inner(buf, flt) {
                        let c = frozen.get(info.x);
                        if (2..=admit_hi).contains(&c) {
                            local.push((
                                info.x,
                                pack_idx_pos(i as u32, info.rev, info.pos, info.span),
                            ));
                        }
                    }
                }
                if !local.is_empty() {
                    sink.lock().unwrap().extend_from_slice(local);
                }
            },
        );
        let mut pairs = sink.into_inner().unwrap();
        let t_pairs = tb.elapsed();
        drop(frozen);
        // the minimizer count table coexisted with the pair collection; free
        // it before the sort allocates its own transients
        crate::packed::alloc_release();
        let tb = std::time::Instant::now();
        pairs.par_sort_unstable();
        let t_sort = tb.elapsed();

        let tb = std::time::Instant::now();
        let mut keys = Vec::with_capacity(pairs.len() / 4 + 16);
        let mut offs = vec![0u32];
        let mut i = 0usize;
        while i < pairs.len() {
            keys.push(pairs[i].0);
            while i < pairs.len() && pairs[i].0 == keys.last().copied().unwrap_or(u64::MAX) {
                i += 1;
            }
            offs.push(i as u32);
        }
        // in-place compaction to bare positions: word j takes the position
        // half of pair j (word 2j+1); j < 2j+1 always, so the forward walk
        // never overwrites an unread source
        let n_words = pairs.len();
        let arena = unsafe {
            let cap = pairs.capacity();
            let ptr = pairs.as_mut_ptr() as *mut u64;
            for j in 0..n_words {
                *ptr.add(j) = *ptr.add(2 * j + 1);
            }
            std::mem::forget(pairs);
            let mut arena = Vec::from_raw_parts(ptr, n_words, cap);
            // the compaction halved the live bytes but kept the allocation:
            // release the tail so the round does not carry 2x the arena (the
            // DD-24 regression — compaction without shrinking RAISED the
            // peak because the allocator never sees the free half)
            arena.shrink_to_fit();
            arena
        };
        // prefix bucket over the top key bits (see IdxCsr::get)
        let nb = (keys.len() / 16).next_power_of_two().clamp(1024, 1 << 20);
        let bucket_shift = 64 - nb.trailing_zeros();
        let mut bucket = vec![0u32; nb + 1];
        {
            let mut j = 0usize;
            for (b, slot) in bucket.iter_mut().enumerate() {
                while j < keys.len() && (keys[j] >> bucket_shift) < b as u64 {
                    j += 1;
                }
                *slot = j as u32;
            }
        }
        let idx = IdxCsr { keys, offs, arena, bucket, bucket_shift };
        // pairs for the sort + the pre-compaction capacity are gone; give
        // the released pages back before phase 1 allocates its scratch
        crate::packed::alloc_release();
        let t_csr = tb.elapsed();

        log::info!(
            "[chain] build split: minicount {:.1?}, hist {:.1?}, pairs {:.1?}, sort {:.1?}, csr {:.1?}",
            t_count, t_hist, t_pairs, t_sort, t_csr
        );
        log::debug!(
            "[chain] distinct minimizers: {}, hom_cov(peak_hom): {}, admission [2, {}], index keys: {}, index positions: {}",
            distinct,
            hom_cov,
            admit_hi,
            idx.keys.len(),
            idx.arena.len()
        );
        let max_n_chain =
            (max_n_chain_in as usize).max(((hom_cov as f64 * HIGH_FACTOR) + 0.499) as usize);
        ChainIndex { idx, flt: Arc::clone(flt), occ_weight, max_n_chain, hom_cov: hom_cov as i32, het_cov: het_cov as i32 }
    }
}

// ---------------------------------------------------------------------------
// Candidates + chaining (minimizers_qgen0 anchor.cpp:987 +
// lchain_qgen_mcopy_fast anchor.cpp:1920 + lchain_qdp_mcopy_fast
// Hash_Table.cpp:2097)
// ---------------------------------------------------------------------------

/// One k-mer anchor candidate (hifiasm `k_mer_hit`, Hash_Table.h:117-120).
/// Frame convention (minimizers_qgen0): `self_offset` is ALWAYS the query
/// forward coordinate; `offset` is the target stored frame for fwd hits and
/// the target RC (alignment) frame for rev hits. `cnt` packs
/// `weight << 8 | span` (span capped at 255).
#[derive(Clone, Copy, Debug)]
pub struct KHit {
    /// target coordinate (fwd frame if !strand, RC frame if strand)
    pub offset: i32,
    /// query FORWARD coordinate
    pub self_offset: i32,
    /// weight << 8 | span
    pub cnt: u32,
    /// reverse-complement chain (target RC'd)
    pub strand: bool,
}

#[inline]
fn khit_span(h: &KHit) -> i64 {
    (h.cnt & 0xff) as i64
}

#[inline]
fn khit_weight(h: &KHit) -> i64 {
    (h.cnt >> 8) as i64
}

/// hifiasm `comput_sc_ch_ec` (Hash_Table.cpp:1515) — transition score.
#[allow(clippy::too_many_arguments)]
fn comput_sc_ch_ec(
    ai: &KHit,
    aj: &KHit,
    bw_rate: f64,
    chn_pen_gap: f64,
    chn_pen_skip: f64,
    sl: i64,
    ol: i64,
) -> i64 {
    let dq = ai.self_offset as i64 - aj.self_offset as i64;
    if dq <= 0 {
        return i64::MIN;
    }
    let dr = ai.offset as i64 - aj.offset as i64;
    if dr <= 0 {
        return i64::MIN;
    }
    let dd = (dr - dq).abs();
    if dd > 16 && (dd as f64) > cal_bw(ai, aj, bw_rate, sl, ol) as f64 {
        return i64::MIN;
    }
    let dg = dr.min(dq);
    let q_span = khit_span(ai);
    let mut sc = q_span.min(dg);
    sc = normal_w(sc, khit_weight(ai));
    if dd != 0 || (dg > q_span && dg > 0) {
        let lin_pen0 = chn_pen_gap * dd as f64;
        let a_pen = (sc as f64) * (((dd as f64) / (dg as f64)) / bw_rate);
        let lin_pen = if dd < 4 { lin_pen0.min(a_pen) } else { lin_pen0.max(a_pen) };
        let lin_pen = lin_pen + chn_pen_skip * dg as f64;
        sc -= lin_pen as i64;
    }
    sc
}

/// hifiasm `cal_bw` (Hash_Table.cpp:1475).
fn cal_bw(ai: &KHit, aj: &KHit, bw_rate: f64, sf_l: i64, ot_l: i64) -> i64 {
    let mut sf_s = aj.self_offset as i64;
    let sf_e = ai.self_offset as i64 + 1;
    let ot_s = aj.offset as i64;
    let ot_e = ai.offset as i64 + 1;
    let sf_r = sf_l - sf_e;
    let ot_r = ot_l - ot_e;
    if sf_s <= ot_s {
        sf_s = 0;
    } else {
        sf_s -= ot_s;
    }
    let sf_e2 = if sf_r <= ot_r { sf_l } else { sf_e + ot_r };
    ((sf_e2 - sf_s) as f64 * bw_rate) as i64
}

/// hifiasm `get_chainLen` (Hash_Table.cpp:779). hifiasm calls it with
/// `x_beg == x_end` / `y_beg == y_end` (a single anchor position).
#[allow(unused_assignments)]
fn get_chain_len(x_beg: i64, x_end: i64, x_len: i64, y_beg: i64, y_end: i64, y_len: i64) -> i64 {
    let (mut x_beg, mut y_beg) = (x_beg, y_beg);
    if x_beg <= y_beg {
        y_beg -= x_beg;
        x_beg = 0;
    } else {
        x_beg -= y_beg;
        y_beg = 0;
    }
    let x_right_length = x_len - x_end - 1;
    let y_right_length = y_len - y_end - 1;
    let x_end = if x_right_length <= y_right_length {
        x_len - 1
    } else {
        x_end + y_right_length
    };
    x_end - x_beg + 1
}

/// hifiasm `set_lchain_dp_op` (anchor.cpp:2272) with is_accurate = 1 (the EC
/// call site passes 1): quick_check on, div 0.01 (CommandLines-accurate arm).
#[derive(Clone, Copy, Debug)]
pub struct LchainDpParams {
    pub max_skip: i64,
    pub max_iter: i64,
    pub max_dis: i64,
    pub chn_pen_gap: f64,
    pub chn_pen_skip: f64,
    pub quick_check: bool,
}

impl LchainDpParams {
    pub fn ec() -> Self {
        let tmp = (-0.01 * K as f64).exp();
        LchainDpParams {
            max_skip: 25,
            max_iter: 5000,
            max_dis: 5000,
            chn_pen_gap: 0.5 * tmp,
            chn_pen_skip: 0.0005 * tmp,
            quick_check: true,
        }
    }
}

/// hifiasm `quick_ck_lchain` (Hash_Table.cpp:2007). Fills p/t/f/ii over the
/// whole array; returns (plus, msc, msc_i, movl, si, ei).
#[allow(clippy::too_many_arguments)]
fn quick_ck_lchain(
    a: &[KHit],
    xl: i64,
    yl: i64,
    p: &mut [i64],
    t: &mut [i64],
    f: &mut [i32],
    ii: &mut [i32],
    bw_rate: f64,
    chn_pen_gap: f64,
    chn_pen_skip: f64,
) -> (i64, i64, i64, i64, i64, i64) {
    let a_n = a.len() as i64;
    let mut plus: i64 = 0;
    let mut msc: i64 = i64::MIN;
    let mut msc_i: i64 = i64::MIN;
    let mut movl: i64 = i64::MAX;
    let mut si: i64 = 0;
    let mut ei: i64 = a_n;
    if a_n <= 0 {
        return (plus, msc, msc_i, movl, si, ei);
    }
    let mut is_srt = true;
    let mut l: i64 = 0;
    let mut k: i64 = 1;
    while k <= a_n {
        if k == a_n || a[k as usize].strand != a[l as usize].strand {
            t[(k - 1) as usize] = 0;
            ii[(k - 1) as usize] = 0;
            if is_srt {
                let mut plus0: i64 = 0;
                let mut msc0: i64 = i64::MIN;
                let mut msc_i0: i64 = i64::MIN;
                let mut ddt: i64 = 0;
                p[l as usize] = -1;
                f[l as usize] = khit_span(&a[l as usize]) as i32;
                if f[l as usize] as i64 >= msc0 {
                    msc0 = f[l as usize] as i64;
                    msc_i0 = l;
                }
                if (f[l as usize] as i64) < plus0 {
                    plus0 = f[l as usize] as i64;
                }
                let mut z = l + 1;
                while z < k {
                    let (ai, aj) = (&a[z as usize], &a[(z - 1) as usize]);
                    let dq = ai.self_offset as i64 - aj.self_offset as i64;
                    if dq <= 0 {
                        break;
                    }
                    let dr = ai.offset as i64 - aj.offset as i64;
                    if dr <= 0 {
                        break;
                    }
                    let dd = (dr - dq).abs();
                    if dd > 16 && (dd as f64) > cal_bw(ai, aj, bw_rate, xl, yl) as f64 {
                        break;
                    }
                    let dg = dr.min(dq);
                    let q_span = khit_span(ai);
                    let mut sc = q_span.min(dg);
                    sc = normal_w(sc, khit_weight(ai));
                    if dd != 0 || (dg > q_span && dg > 0) {
                        let lin_pen0 = chn_pen_gap * dd as f64;
                        let a_pen = (sc as f64) * (((dd as f64) / (dg as f64)) / bw_rate);
                        let lin_pen = if dd < 4 { lin_pen0.min(a_pen) } else { lin_pen0.max(a_pen) };
                        let lin_pen = lin_pen + chn_pen_skip * dg as f64;
                        sc -= lin_pen as i64;
                    }
                    sc += f[(z - 1) as usize] as i64;
                    let csc = khit_span(ai);
                    if sc < csc {
                        break;
                    }
                    p[z as usize] = z - 1;
                    f[z as usize] = sc as i32;
                    ddt += dd;
                    if f[z as usize] as i64 >= msc0 {
                        msc0 = f[z as usize] as i64;
                        msc_i0 = z;
                    }
                    if (f[z as usize] as i64) < plus0 {
                        plus0 = f[z as usize] as i64;
                    }
                    z += 1;
                }
                if z >= k && msc_i0 == k - 1 {
                    if k - l >= 2 && ddt > 16 && (ddt as f64) > cal_bw(&a[(k - 1) as usize], &a[l as usize], bw_rate, xl, yl) as f64 {
                        msc_i0 = i64::MIN;
                    }
                    if msc_i0 == k - 1 {
                        if msc0 >= msc {
                            let movl0 = get_chain_len(
                                a[msc_i0 as usize].self_offset as i64,
                                a[msc_i0 as usize].self_offset as i64,
                                xl,
                                a[msc_i0 as usize].offset as i64,
                                a[msc_i0 as usize].offset as i64,
                                yl,
                            );
                            if msc0 > msc || movl0 < movl {
                                msc = msc0;
                                msc_i = msc_i0;
                                movl = movl0;
                            }
                        }
                        if plus0 < plus {
                            plus = plus0;
                        }
                        if ei > k {
                            si = k;
                        } else {
                            ei = l;
                        }
                    }
                }
            }
            l = k;
            is_srt = true;
        } else {
            if a[k as usize].self_offset <= a[(k - 1) as usize].self_offset
                || a[k as usize].offset <= a[(k - 1) as usize].offset
            {
                is_srt = false;
            }
            t[(k - 1) as usize] = 0;
            ii[(k - 1) as usize] = 0;
        }
        k += 1;
    }
    (plus, msc, msc_i, movl, si, ei)
}

/// One chained overlap under construction: hifiasm's `overlap_region` for a
/// chain plus the chain's k-mer hits (the C copies them into `cl` with
/// readID = overlap index; we keep them alongside).
#[derive(Clone, Debug)]
pub struct ChainOverlap {
    pub region: OverlapRegion,
    /// the chain's k-mer hits, self_offset ascending (target frame per
    /// `strand`); consumed by the realign segment stage
    pub khits: Vec<KHit>,
    /// chain k-mer count (hifiasm `align_length` during filtering)
    pub khit_n: i64,
}

/// hifiasm `push_ovlp_chain_qgen` (Hash_Table.cpp:1752): fill the overlap
/// region from chain endpoints and EXTEND to the read ends (no flip — the
/// EC-path anchor frames are already the stored-overlap frames: query fwd /
/// target RC for rev chains).
fn push_ovlp_chain_qgen(sc: i64, xl: i64, yl: i64, beg: &KHit, end: &KHit, y_id: u32, strand: bool) -> OverlapRegion {
    let mut o = OverlapRegion {
        y_id,
        y_pos_strand: strand,
        x_pos_s: beg.self_offset as u32,
        y_pos_s: beg.offset as u32,
        x_pos_e: end.self_offset as u32,
        y_pos_e: end.offset as u32,
        ..Default::default()
    };
    if o.x_pos_s as i64 <= o.y_pos_s as i64 {
        o.y_pos_s = (o.y_pos_s as i64 - o.x_pos_s as i64) as u32;
        o.x_pos_s = 0;
    } else {
        o.x_pos_s = (o.x_pos_s as i64 - o.y_pos_s as i64) as u32;
        o.y_pos_s = 0;
    }
    let xr = xl - o.x_pos_e as i64 - 1;
    let yr = yl - o.y_pos_e as i64 - 1;
    if xr <= yr {
        o.x_pos_e = (xl - 1) as u32;
        o.y_pos_e = (o.y_pos_e as i64 + xr) as u32;
    } else {
        o.x_pos_e = (o.x_pos_e as i64 + yr) as u32;
        o.y_pos_e = (yl - 1) as u32;
    }
    o.shared_seed = sc as i32;
    o
}

/// hifiasm `lchain_qdp_mcopy_fast` (Hash_Table.cpp:2097). `a` is one
/// y_id group (both strands, sorted by (strand, self_offset)); appends the
/// chains as `ChainOverlap`s. `xl` = query length, `yl` = target length,
/// `qid` for x_id. DP parameters from `LchainDpParams::ec()`.
#[allow(clippy::too_many_arguments)]
fn lchain_qdp_mcopy_fast(
    a: &[KHit],
    xl: i64,
    yl: i64,
    qid: u32,
    y_id: u32,
    dp: &mut LchainDpScratch,
    out: &mut Vec<ChainOverlap>,
    bw_rate: f64,
) {
    let _ = qid; // x_id is stamped on the regions by the caller
    let a_n = a.len() as i64;
    if a_n <= 0 {
        return;
    }
    let p = &LchainDpParams::ec();
    let (chn_pen_gap, chn_pen_skip) = (p.chn_pen_gap, p.chn_pen_skip);
    let (max_skip, max_iter, max_dis) = (p.max_skip, p.max_iter, p.max_dis);
    dp.resize(a_n as usize);

    let (mut plus, mut msc, mut msc_i, mut movl, si, ei) = if p.quick_check {
        quick_ck_lchain(a, xl, yl, &mut dp.p, &mut dp.t, &mut dp.f, &mut dp.ii, bw_rate, chn_pen_gap, chn_pen_skip)
    } else {
        (0, i64::MIN, i64::MIN, i64::MAX, 0, a_n)
    };
    if !p.quick_check {
        dp.t.iter_mut().for_each(|v| *v = 0);
    }

    let mut max_ii: i64 = -1;
    let mut st: i64 = si;
    let mut i = si;
    while i < ei {
        let mut max_f: i64 = khit_span(&a[i as usize]);
        let mut n_skip: i64 = 0;
        let mut max_j: i64 = -1;
        if i - st > max_iter {
            st = i - max_iter;
        }
        while a[i as usize].strand != a[st as usize].strand {
            st += 1;
        }

        let mut j = i - 1;
        while j >= st {
            let mut sc = comput_sc_ch_ec(&a[i as usize], &a[j as usize], bw_rate, chn_pen_gap, chn_pen_skip, xl, yl);
            if sc != i64::MIN {
                sc += dp.f[j as usize] as i64;
                if sc > max_f {
                    max_f = sc;
                    max_j = j;
                    if n_skip > 0 {
                        n_skip -= 1;
                    }
                } else if dp.t[j as usize] == i {
                    n_skip += 1;
                    if n_skip > max_skip {
                        break;
                    }
                }
                if dp.p[j as usize] >= 0 {
                    dp.t[dp.p[j as usize] as usize] = i;
                }
            }
            j -= 1;
        }

        let end_j = j;

        if max_ii < 0
            || a[i as usize].self_offset as i64 > a[max_ii as usize].self_offset as i64 + max_dis
            || a[i as usize].strand != a[max_ii as usize].strand
        {
            let mut max = i64::MIN;
            max_ii = -1;
            j = i - 1;
            while j >= st
                && a[i as usize].self_offset as i64 <= max_dis + a[j as usize].self_offset as i64
                && a[i as usize].strand == a[j as usize].strand
            {
                if max < dp.f[j as usize] as i64 {
                    max = dp.f[j as usize] as i64;
                    max_ii = j;
                }
                j -= 1;
            }
        }

        if max_ii >= 0 && max_ii < end_j && a[i as usize].strand == a[max_ii as usize].strand {
            let tmp = comput_sc_ch_ec(&a[i as usize], &a[max_ii as usize], bw_rate, chn_pen_gap, chn_pen_skip, xl, yl);
            if tmp != i64::MIN && max_f < tmp + dp.f[max_ii as usize] as i64 {
                max_f = tmp + dp.f[max_ii as usize] as i64;
                max_j = max_ii;
            }
        }
        dp.f[i as usize] = max_f as i32;
        dp.p[i as usize] = max_j;
        if max_ii < 0
            || (a[i as usize].self_offset as i64 <= max_dis + a[max_ii as usize].self_offset as i64
                && a[i as usize].strand == a[max_ii as usize].strand
                && (dp.f[max_ii as usize] as i64) < max_f)
        {
            max_ii = i;
        }
        if max_f >= msc {
            let ovl = get_chain_len(
                a[i as usize].self_offset as i64,
                a[i as usize].self_offset as i64,
                xl,
                a[i as usize].offset as i64,
                a[i as usize].offset as i64,
                yl,
            );
            if max_f > msc || ovl < movl {
                msc = max_f;
                msc_i = i;
                movl = ovl;
            }
        }
        if max_f < plus {
            plus = max_f;
        }
        dp.ii[i as usize] = 0; // for mcopy, not here
        i += 1;
    }

    // label the best chain
    let mut c_l: i64 = 0;
    let mut idx = msc_i;
    while idx >= 0 {
        dp.ii[idx as usize] = 1;
        dp.t[c_l as usize] = idx;
        c_l += 1;
        idx = dp.p[idx as usize];
    }

    if MCOPY_NUM > 1 && c_l >= MCOPY_KHIT_CUT {
            msc -= plus;
            let min_sc = (msc as f64 * MCOPY_RATE) as i64;
            dp.ii[msc_i as usize] = 0;
            let mut ch_n: i64 = 0;
            for i in 0..a_n as usize {
                dp.f[i] = dp.f[i].wrapping_sub(plus as i32);
                if i as i64 >= ch_n {
                    dp.t[i] = 0;
                }
                if dp.ii[i] == 0 && (dp.f[i] as i64) >= min_sc {
                    dp.t[ch_n as usize] = (((dp.f[i] as u64) << 32) + ((i as u64) << 1)) as i64;
                    ch_n += 1;
                }
            }
            if ch_n > 1 {
                // radix_sort_hc64i over t[0..ch_n]
                dp.t[..ch_n as usize].sort_unstable();
                let mut n_v: usize = 0;
                let mut n_u: usize = 0;
                let _n_u0 = out.len();
                let mut k = ch_n - 1;
                while k >= 0 && n_u < MCOPY_NUM as usize {
                    let n_v0 = n_v;
                    let mut idx = ((dp.t[k as usize] as u32) >> 1) as i64;
                    while idx >= 0 && (dp.t[idx as usize] & 1) == 0 {
                        dp.ii[n_v] = idx as i32;
                        dp.t[idx as usize] |= 1;
                        n_v += 1;
                        idx = dp.p[idx as usize];
                    }
                    if n_v0 == n_v {
                        k -= 1;
                        continue;
                    }
                    let sc = if idx < 0 {
                        dp.t[k as usize] >> 32
                    } else {
                        (dp.t[k as usize] >> 32) - dp.f[idx as usize] as i64
                    };
                    if sc >= min_sc {
                        // Hash_Table.cpp:2216-2221: the first (best) chain is
                        // always kept; a non-best mcopy chain is dropped as
                        // "tiny" unless it has > 1 anchors (rewind the khit
                        // slots so the next chain reuses them).
                        if n_u == 0 || n_v - n_v0 > 1 {
                            let beg = &a[dp.ii[n_v - 1] as usize];
                            let end = &a[dp.ii[n_v0] as usize];
                            let mut region = push_ovlp_chain_qgen(sc + plus, xl, yl, beg, end, y_id, beg.strand);
                            region.align_length = (n_v - n_v0) as u32;
                            // khits in chain order (self_offset ascending):
                            // the ii walk recorded hits end->start
                            let khits: Vec<KHit> =
                                (0..(n_v - n_v0)).rev().map(|j| a[dp.ii[n_v0 + j] as usize]).collect();
                            out.push(ChainOverlap { region, khits, khit_n: (n_v - n_v0) as i64 });
                            n_u += 1;
                        } else {
                            n_v = n_v0;
                        }
                    } else {
                        n_v = n_v0;
                    }
                    k -= 1;
                }
                return;
            }
            // ch_n <= 1: no secondary chains; restore msc and rebuild the
            // backtrack (t was overwritten with the candidate list)
            msc += plus;
            let mut idx = msc_i;
            c_l = 0;
            while idx >= 0 {
                dp.t[c_l as usize] = idx;
                c_l += 1;
                idx = dp.p[idx as usize];
            }
    }
    if MCOPY_NUM > 1 && c_l < MCOPY_KHIT_CUT {
        // mcopy considered but chain too short: single-chain push below with
        // the original score (msc unchanged).
    }

    // single best chain
    let beg = &a[dp.t[(c_l - 1) as usize] as usize];
    let end = &a[dp.t[0] as usize];
    let region = push_ovlp_chain_qgen(msc, xl, yl, beg, end, y_id, beg.strand);
    let khits: Vec<KHit> = (0..c_l).rev().map(|c| a[dp.t[c as usize] as usize]).collect();
    out.push(ChainOverlap { region, khits, khit_n: c_l });
}

/// Reusable DP scratch (hifiasm `Chain_Data`, Hash_Table.h:122-131):
/// f = score, p = pre, ii = occ, t = tmp.
struct LchainDpScratch {
    f: Vec<i32>,
    p: Vec<i64>,
    ii: Vec<i32>,
    t: Vec<i64>,
}

impl LchainDpScratch {
    fn new() -> Self {
        LchainDpScratch { f: Vec::new(), p: Vec::new(), ii: Vec::new(), t: Vec::new() }
    }
    fn resize(&mut self, n: usize) {
        self.f.resize(n, 0);
        self.p.resize(n, -1);
        self.ii.resize(n, 0);
        self.t.resize(n, 0);
    }
}

// ---------------------------------------------------------------------------
// Public entry: overlaps for one query read
// ---------------------------------------------------------------------------

/// EC chaining parameters (worker_hap_ec call site, ecovlp.cpp:3274):
/// bw_thres 0.05 ONT / 0.02 HiFi; `max_n_chain` is the running dynamic value
/// from the index (floor MIN_N_CHAIN=100, CommandLines.h:29) — callers
/// override the `ont()`/`hifi()` default with `ChainIndex::max_n_chain`.
#[derive(Clone, Copy, Debug)]
pub struct ChainParams {
    pub bw_thres: f64,
    pub max_n_chain: usize,
}

impl ChainParams {
    pub fn ont() -> Self {
        ChainParams { bw_thres: BW_THRES_ONT, max_n_chain: MAX_N_CHAIN }
    }
    pub fn hifi() -> Self {
        ChainParams { bw_thres: BW_THRES_HIFI, max_n_chain: MAX_N_CHAIN }
    }
}

impl Default for ChainParams {
    fn default() -> Self {
        Self::ont()
    }
}

/// hifiasm `ha_ov_type` (anchor.cpp:86).
fn ov_type(x_pos_s: u32, x_pos_e: u32, len: u32) -> usize {
    if x_pos_s == 0 && x_pos_e == len - 1 {
        2
    } else if x_pos_s > 0 && x_pos_e < len - 1 {
        3
    } else if x_pos_s == 0 {
        0
    } else {
        1
    }
}

/// Generate the chained overlap list for one query read (hifiasm
/// `minimizers_qgen0` + `lchain_qgen_mcopy_fast`). `lens` holds every read
/// length (indexed by read id). Each overlap carries its chain's k-mer hits
/// for the realign segment stage plus a chain-derived `DiagonalMap`.
pub fn overlaps_for_query(
    qid: u32,
    seq: &[u8],
    index: &ChainIndex,
    lens: &[u32],
    params: &ChainParams,
) -> Vec<ChainOverlap> {
    overlaps_for_query_in(qid, seq, index, lens, params, None)
}

/// [`overlaps_for_query`] with the round>=1 PAF pair restriction (Stage B2,
/// hifiasm `h_ec_lchain_re2`, ecovlp.cpp:4705): when `restrict` is given,
/// only (target, strand) pairs recorded in the previous round's PAF state
/// are chained.
pub fn overlaps_for_query_in(
    qid: u32,
    seq: &[u8],
    index: &ChainIndex,
    lens: &[u32],
    params: &ChainParams,
    restrict: Option<&rustc_hash::FxHashSet<(u32, bool)>>,
) -> Vec<ChainOverlap> {
    let qlen = seq.len() as i64;
    let t = std::time::Instant::now();
    let minis = sketch(seq, &index.flt);
    ctt::add(&ctt::SKETCH_NS, t.elapsed().as_nanos());
    if minis.is_empty() {
        return Vec::new();
    }
    // candidates keyed by (y_id, strand, self_offset); the occurrence weight
    // comes from the round's lookup table (identical to the per-hit formula,
    // without div_ceil+powf on every occurrence)
    let t = std::time::Instant::now();
    // pre-size from the index's global average occurrence count; the vector
    // otherwise regrows (and memcpys) ~15 times per query
    let avg_occ = (index.idx.arena.len() / index.idx.keys.len().max(1)).max(1);
    let mut keyed: Vec<(u32, bool, i32, KHit)> =
        Vec::with_capacity(minis.len().saturating_mul(avg_occ).min(1 << 18));
    for (info, _) in &minis {
        let Some(positions) = index.idx.get(info.x) else { continue };
        let n = positions.len() as u32;
        let weight = index.occ_weight[n.min(YAK_MAX_COUNT as u32) as usize].min(0xffffff);
        for &p in positions {
            let (y_rid, y_rev, y_pos, y_span) = unpack_idx_pos(p);
            let rev = info.rev != y_rev;
            if let Some(rs) = restrict
                && !rs.contains(&(y_rid, rev))
            {
                continue;
            }
            let offset = if rev {
                let tl = lens[y_rid as usize] as i64;
                (tl - y_pos as i64 - 2 + y_span as i64) as i32
            } else {
                y_pos as i32
            };
            keyed.push((
                y_rid,
                rev,
                info.pos as i32,
                KHit { offset, self_offset: info.pos as i32, cnt: (weight << 8) | (info.span as u32), strand: rev },
            ));
        }
    }
    ctt::add(&ctt::CAND_NS, t.elapsed().as_nanos());
    ctt::inc(&ctt::ENTRIES, keyed.len() as u64);

    let t = std::time::Instant::now();
    // STABLE sort required: (y_id, strand, self_offset) is NOT unique — one
    // query minimizer can hit the same target read several times (repeats),
    // and the insertion order of those equal-key hits feeds the DP. An
    // unstable sort reordered them and changed the full-run chain output
    // (79178360 -> 79178356 overlaps); sort_by_cached_key was ~20% slower
    // than sort_by_key at full scale (key recompute is cheaper than the
    // cache allocation for a 12-byte key).
    keyed.sort_by_key(|k| (k.0, k.1, k.2));
    ctt::add(&ctt::SORT_NS, t.elapsed().as_nanos());

    // group by y_id only (lchain_qgen_mcopy_fast: consecutive same readID;
    // both strands inside one group, the DP enforces strand consistency)
    let mut olaps: Vec<ChainOverlap> = Vec::new();
    let mut dp = LchainDpScratch::new();
    let mut group: Vec<KHit> = Vec::new();
    let mut n_groups = 0u64;
    let mut sq = 0u64;
    let t = std::time::Instant::now();
    let mut l = 0usize;
    static CAND_DBG: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    let cand_dbg = *CAND_DBG.get_or_init(|| std::env::var_os("HIMT_CAND_DEBUG").is_some());
    while l < keyed.len() {
        let yid = keyed[l].0;
        let mut r = l + 1;
        while r < keyed.len() && keyed[r].0 == yid {
            r += 1;
        }
        if yid != qid {
            group.clear();
            group.extend(keyed[l..r].iter().map(|e| e.3));
            if cand_dbg && qid == 0 {
                eprintln!("[canddbg] y{} group_n={} first={:?}", yid, group.len(), group.first());
            }
            lchain_qdp_mcopy_fast(&group, qlen, lens[yid as usize] as i64, qid, yid, &mut dp, &mut olaps, params.bw_thres);
            n_groups += 1;
            let g = (r - l) as u64;
            sq += g * g;
        }
        l = r;
    }
    ctt::add(&ctt::DP_NS, t.elapsed().as_nanos());
    ctt::inc(&ctt::GROUPS, n_groups);
    ctt::inc(&ctt::SQ, sq);

    // max_n_chain filter + weak-chain drop (lchain_qgen_mcopy_fast tail)
    let t = std::time::Instant::now();
    filter_chains(&mut olaps, qlen as u64, params.max_n_chain, &mut dp);
    ctt::add(&ctt::FILT_NS, t.elapsed().as_nanos());

    let t = std::time::Instant::now();
    // x_id = query id on all surviving regions
    for z in olaps.iter_mut() {
        z.region.x_id = qid;
    }

    // build DiagonalMap knots from chain anchors (endpoints + anchors)
    for z in olaps.iter_mut() {
        let mut pts: Vec<(i32, i64)> = Vec::with_capacity(z.khits.len() + 2);
        pts.push((z.region.x_pos_s as i32, z.region.y_pos_s as i64));
        for h in &z.khits {
            pts.push((h.self_offset, h.offset as i64));
        }
        let last = (z.region.x_pos_e as i32, z.region.y_pos_e as i64);
        if pts.last().map(|p| p.0) != Some(last.0) {
            pts.push(last);
        } else {
            *pts.last_mut().unwrap() = last;
        }
        z.region.diag = DiagonalMap { pts };
    }
    ctt::add(&ctt::DIAG_NS, t.elapsed().as_nanos());

    olaps
}

/// hifiasm `lchain_qgen_mcopy_fast` tail (anchor.cpp:1953-2098): the
/// `max_n_chain` per-`ha_ov_type` filter with the COV_W coverage window and
/// the weak-contained-chain drop. `ol[i].khit_n` plays `align_length`.
fn filter_chains(ol: &mut Vec<ChainOverlap>, rl: u64, max_n_chain: usize, _dp: &mut LchainDpScratch) {
    let mut lch = false;
    // (chain_cutoff >= 2) && (!lch) scan happens per group in the C; we do a
    // global pass since khit_n is set per chain.
    for z in ol.iter() {
        if z.khit_n < CHAIN_CUTOFF {
            lch = true;
            break;
        }
    }

    if ol.len() > max_n_chain {
        let mut s = [0i64; 4];
        let mut n = [0usize; 4];
        let mut idx: Vec<usize> = (0..ol.len()).collect();
        idx.sort_by(|&a, &b| ol[b].region.shared_seed.cmp(&ol[a].region.shared_seed));
        for &i in &idx {
            let w = ov_type(ol[i].region.x_pos_s, ol[i].region.x_pos_e, rl as u32);
            n[w] += 1;
            if n[w] == max_n_chain {
                s[w] = ol[i].region.shared_seed as i64;
            }
        }
        if s.iter().any(|&v| v > 0) {
            // coverage-window bookkeeping for type-3 chains
            let mut cwn = 0usize;
            let mut cc: Vec<u64> = Vec::new();
            let use_cc = n[3] >= max_n_chain && rl >= COV_W;
            if use_cc {
                cwn = (rl / COV_W + if !rl.is_multiple_of(COV_W) { 1 } else { 0 }) as usize;
                cc.clear();
                let mut cws = 0u64;
                for _ in 0..cwn {
                    let mut cwe = cws + COV_W;
                    if cwe > rl {
                        cwe = rl;
                    }
                    cc.push(((cwe - cws) * (max_n_chain as u64 / 2)).min(u32::MAX as u64) << 32);
                    cws += COV_W;
                }
            }
            let mut kept: Vec<ChainOverlap> = Vec::with_capacity(ol.len());
            let mut lch2 = false;
            // C compacts in or_ss order (shared_seed desc; anchor.cpp:1979):
            // idx holds exactly that order.
            for &i in &idx {
                let r = &ol[i];
                let w = ov_type(r.region.x_pos_s, r.region.x_pos_e, rl as u32);
                let mut take = r.region.shared_seed as i64 >= s[w];
                if !take && w == 3 && use_cc {
                    // type-3 escape: keep if >= 70% of its span lands in
                    // under-covered windows
                    let rs = r.region.x_pos_s as u64;
                    let re = r.region.x_pos_e as u64 + 1;
                    let (mut cw0, mut cw1) = (0u64, 0u64);
                    let mut m = (rs / COV_W) as usize;
                    let mut cws = m as u64 * COV_W;
                    while m < cwn {
                        let cwe = (cws + COV_W).min(rl);
                        let os = rs.max(cws);
                        let oe = re.min(cwe);
                        if oe <= os {
                            break;
                        }
                        if (oe - os) + (cc[m] as u32 as u64) >= (cc[m] >> 32) {
                            cw1 += oe - os;
                        } else {
                            cw0 += oe - os;
                        }
                        cws += COV_W;
                        m += 1;
                    }
                    take = cw0 >= ((cw0 + cw1) as f64 * 0.7) as u64;
                    if take {
                        // charge the windows
                        let mut m = (rs / COV_W) as usize;
                        let mut cws = m as u64 * COV_W;
                        while m < cwn {
                            let cwe = (cws + COV_W).min(rl);
                            let os = rs.max(cws);
                            let oe = re.min(cwe);
                            if oe <= os {
                                break;
                            }
                            let low = cc[m] as u32 as u64;
                            cc[m] = if low + (oe - os) < u32::MAX as u64 {
                                (cc[m] & 0xffff_ffff_0000_0000) | (low + (oe - os))
                            } else {
                                (cc[m] & 0xffff_ffff_0000_0000) | (u32::MAX as u64)
                            };
                            cws += COV_W;
                            m += 1;
                        }
                    }
                }
                if take {
                    if use_cc {
                        let rs = r.region.x_pos_s as u64;
                        let re = r.region.x_pos_e as u64 + 1;
                        let mut m = (rs / COV_W) as usize;
                        let mut cws = m as u64 * COV_W;
                        while m < cwn {
                            let cwe = (cws + COV_W).min(rl);
                            let os = rs.max(cws);
                            let oe = re.min(cwe);
                            if oe <= os {
                                break;
                            }
                            let low = cc[m] as u32 as u64;
                            cc[m] = if low + (oe - os) < u32::MAX as u64 {
                                (cc[m] & 0xffff_ffff_0000_0000) | (low + (oe - os))
                            } else {
                                (cc[m] & 0xffff_ffff_0000_0000) | (u32::MAX as u64)
                            };
                            cws += COV_W;
                            m += 1;
                        }
                    }
                    if r.khit_n < CHAIN_CUTOFF {
                        lch2 = true;
                    }
                    kept.push(ol[i].clone());
                }
            }
            lch = lch || lch2;
            *ol = kept;
        }
    }

    // anchor.cpp:2060: ks_introsort_or_xs — an UNCONDITIONAL whole-list sort
    // by (x_pos_s, x_pos_e) (oreg_xs_lt, anchor.cpp:32) before the weak-chain
    // containment filter; the filter's early exit (`ze > ol[k].x_pos_s`
    // break, anchor.cpp:2070) walks the list in x_pos_s order.
    ol.sort_by_key(|z| (z.region.x_pos_s, z.region.x_pos_e));

    // weak-contained-chain drop (lch path, anchor.cpp:2061-2096)
    if lch {
        let cn_dummy = 0usize; // khits live in the overlaps themselves
        let _ = cn_dummy;
        let mut kept: Vec<ChainOverlap> = Vec::with_capacity(ol.len());
        'outer: for i in 0..ol.len() {
            if ol[i].khit_n < CHAIN_CUTOFF {
                let zs = ol[i].region.x_pos_s as u64;
                let ze = ol[i].region.x_pos_e as u64 + 1;
                let ob = ((ze - zs) as f64 * OFL).max(16.0) as u64;
                let osc = ol[i].region.shared_seed as i64 * CH_SC;
                let ocn = ol[i].khit_n << CH_OCC;
                for k in 0..ol.len() {
                    if ze <= ol[k].region.x_pos_s as u64 {
                        break;
                    }
                    if ol[k].khit_n < CHAIN_CUTOFF {
                        continue;
                    }
                    if ol[k].khit_n < ocn {
                        continue;
                    }
                    if (ol[k].region.shared_seed as i64) < osc {
                        continue;
                    }
                    let rs = ol[k].region.x_pos_s as u64;
                    let re = ol[k].region.x_pos_e as u64 + 1;
                    let os = rs.max(zs);
                    let oe = re.min(ze);
                    if oe > os && oe - os >= ob {
                        // count khits of k inside [os, oe]
                        let mut kn = 0i64;
                        for h in &ol[k].khits {
                            let me = h.self_offset as i64;
                            let ms = me - khit_span(h);
                            if ms >= os as i64 && me <= oe as i64 {
                                kn += 1;
                                if kn >= ocn {
                                    break;
                                }
                            }
                        }
                        if kn >= ocn {
                            continue 'outer; // dropped (contained in a strong chain)
                        }
                    }
                }
            }
            kept.push(ol[i].clone());
        }
        *ol = kept;
    }
}

/// Chain all reads against the index (parallel over queries).
pub fn chain_all(
    seqs: &[Vec<u8>],
    index: &ChainIndex,
    params: &ChainParams,
    threads: usize,
) -> Vec<Vec<ChainOverlap>> {
    let lens: Vec<u32> = seqs.iter().map(|s| s.len() as u32).collect();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .expect("build rayon pool");
    pool.install(|| {
        use rayon::prelude::*;
        seqs.par_iter()
            .enumerate()
            .map(|(i, s)| overlaps_for_query(i as u32, s, index, &lens, params))
            .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn yak_hash_matches_c_vectors() {
        // vectors from _wip/run/hashvec.c (compiled from the C source)
        let cases: [(u64, u64); 6] = [
            (0, 8633297058295171728),
            (1, 6614235796240398542),
            (0xdeadbeef, 4066515576966764491),
            (0xffffffffffffffff, 2272383144869939092),
            (12345678901234567, 4918334797019567660),
            ((1 << 50) + 7, 2659591270925569013),
        ];
        for (k, v) in cases {
            assert_eq!(yak_hash64_64(k), v, "hash64 of {k}");
        }
        let x1: [u64; 4] = [0x123456789, 0xabcdef012, 0xfedcba987, 0x5555aaaac];
        assert_eq!(yak_hash_long(&x1), 14990522354796615641);
        let x2: [u64; 4] = [0, 0x1f, 0x3, 0x8];
        assert_eq!(yak_hash_long(&x2), 17416578033932319400);
    }

    fn rand_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        let mut s = Vec::with_capacity(len);
        for _ in 0..len {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s.push(b"ACGT"[(x >> 33) as usize & 3]);
        }
        s
    }

    #[test]
    fn sketch_empty_and_short() {
        let flt = FxHashMap::default();
        assert!(sketch(b"", &flt).is_empty());
        assert!(sketch(b"ACGTACGT", &flt).is_empty()); // shorter than k
    }

    #[test]
    fn sketch_repeat_gives_minimizers() {
        let flt = FxHashMap::default();
        let s = rand_seq(5000, 42);
        let m = sketch(&s, &flt);
        assert!(!m.is_empty());
        for w in m.windows(2) {
            assert!(w[0].0.pos < w[1].0.pos);
        }
        for (info, _) in &m {
            assert!(info.span >= 1, "span {}", info.span);
            assert_eq!(info.rid, 0);
        }
    }

    #[test]
    fn analyze_count_finds_peak() {
        let mut hist = [0u64; YAK_MAX_COUNT + 1];
        for _ in 5..3000 {
            hist[40] += 1;
        }
        for _ in 0..500 {
            hist[20] += 1;
        }
        assert_eq!(analyze_count(&hist, 5), Some((40, 20)));
    }

    /// The bloom bailout must be output-equivalent to the direct exact count:
    /// every count at or above the source's cascade depth is exact, only
    /// lower-count entries (bins no consumer reads) may differ.
    #[test]
    fn bloom_bailout_matches_exact_count() {
        // 50 kb "genome", 1200 reads of 6 kb at ~10% substitution error:
        // plenty of true repeats plus a flood of error singletons.
        let genome = rand_seq(50_000, 7);
        let mut seqs = Vec::new();
        let mut x = 0x1234_5678_9abc_def0u64;
        for _ in 0..1200 {
            let mut r = Vec::new();
            let start = (x >> 40) as usize % (genome.len() - 6000);
            for (j, &b) in genome[start..start + 6000].iter().enumerate() {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let mutate = ((x >> 33) as u32) % 100 < 10;
                let _ = j;
                r.push(if mutate { b"ACGT"[(x >> 40) as usize & 3] } else { b });
            }
            seqs.push(r);
        }
        let store = PackedStore::from_seqs(seqs.iter().map(|s| s.as_slice()));

        for src in [KeySource::AllKmers, KeySource::Minimizers(&FxHashMap::default())] {
            let levels = cascade_levels(&src);
            let exact = count_reads_keys_lim(&store, 4, src, usize::MAX, levels);
            // limit 0 forces the bloom cascade unconditionally
            let bloomed = count_reads_keys_lim(&store, 4, src, 0, levels);
            let (ha, hb) = (exact.histogram(), bloomed.histogram());
            assert_eq!(ha[levels..], hb[levels..], "bins >= {levels} must be identical");
            for i in 0..exact.n_shards() {
                for (k, c) in exact.shard_items(i) {
                    if c as usize >= levels {
                        assert_eq!(bloomed.get(k), c, "count of repeated key {k}");
                    }
                }
            }
        }
    }

    #[test]
    fn overlaps_both_strands() {
        let q = rand_seq(4000, 11);
        let y1 = q[1000..3000].to_vec();
        let seg = q[1200..3400].to_vec();
        let y2: Vec<u8> = seg
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => x,
            })
            .collect();
        let seqs = vec![q.clone(), y1, y2];
        let store = PackedStore::from_seqs(seqs.iter().map(|s| s.as_slice()));
        let (flt, mnc, ..) = build_flt(&store, 4);
        let index = ChainIndex::build(&store, &flt, 4, mnc);
        let lens: Vec<u32> = seqs.iter().map(|s| s.len() as u32).collect();
        let olaps = overlaps_for_query(0, &seqs[0], &index, &lens, &ChainParams::ont());
        assert!(!olaps.is_empty(), "expected overlaps");
        let fwd = olaps.iter().find(|z| z.region.y_id == 1);
        let rev = olaps.iter().find(|z| z.region.y_id == 2);
        assert!(fwd.is_some(), "forward overlap vs y1");
        assert!(rev.is_some(), "reverse overlap vs y2");
        let fwd = fwd.unwrap();
        assert!(!fwd.region.y_pos_strand);
        assert!(
            fwd.region.x_pos_s <= 1100 && fwd.region.x_pos_e >= 2900,
            "fwd x {:?}",
            (fwd.region.x_pos_s, fwd.region.x_pos_e)
        );
        let rev = rev.unwrap();
        assert!(rev.region.y_pos_strand);
        // khits must be present and ascending for the realign stage
        assert!(!rev.khits.is_empty());
        for w in rev.khits.windows(2) {
            assert!(w[0].self_offset < w[1].self_offset);
        }
        // diag map sane
        let y0 = rev.region.diag.y_at(rev.region.x_pos_s as i32);
        assert!((0..4000).contains(&y0), "diag y_at start: {y0}");
    }

    #[test]
    fn overlaps_self_excluded() {
        let q = rand_seq(3000, 23);
        let seqs = vec![q.clone(), q.clone()];
        let store = PackedStore::from_seqs(seqs.iter().map(|s| s.as_slice()));
        let (flt, mnc, ..) = build_flt(&store, 4);
        let index = ChainIndex::build(&store, &flt, 4, mnc);
        let lens: Vec<u32> = seqs.iter().map(|s| s.len() as u32).collect();
        let olaps = overlaps_for_query(0, &seqs[0], &index, &lens, &ChainParams::ont());
        assert!(olaps.iter().all(|z| z.region.y_id != 0), "self overlaps must be skipped");
    }
}

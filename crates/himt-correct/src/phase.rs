//! hifiasm `rphase_hc` (Correct.cpp:20229) — the per-read phase filter that
//! runs between realignment and the consensus vote.
//!
//! For every 428-bp query block the pass counts, per position, how many
//! aligned overlaps carry a mismatch there (`extract_sub_cigar_hc` round 1,
//! set_f=1, Correct.cpp:18579). Positions disagreed on by >= 2 overlaps
//! (flag > occ_thres) become SNP candidates; round 2 (set_f=0) then records,
//! for every overlap covering such a position, which allele it carries — the
//! query base on M columns (type 0) or the target base on mismatch columns
//! (type 1). `push_info` (Correct.cpp:10511) collapses the per-site evidence
//! into `SnpStat` allele counts (kept when both the ref and an alt base are
//! seen at least twice), and `generate_haplotypes_naive_HiFi`
//! (Correct.cpp:8845) demotes overlaps that carry well-supported alt alleles
//! out of the vote (`is_match` 1 -> 2): first by direct allele evidence, then
//! a rescue pass re-examining overlaps whose remaining SNPs cluster
//! (multi_check), mirroring the C.
//!
//! Ported for both hifiasm paths:
//!
//! - HiFi (Correct.cpp:20352): `hpc_len=0`, `std_bs=0` (so `is_st_bs` is
//!   constant false), no `q8/t8`, no DP, `multi_check=1`.
//! - ONT (Correct.cpp:20319 + ecovlp.cpp:3301): `hpc_len=HPC_PL(12)`,
//!   `std_bs=1`, per-evidence quality tags, `gen_rphase_dp` (phase_dp.rs),
//!   `multi_check=0`, and the large-indel pass `rphase_lidel`
//!   (phase_lidel.rs). `s_hap_cov = infor_cov = 3` (CommandLines.cpp:334-335).

use crate::consensus::fetch_target_slice;
use crate::overlap::{is_unaligned_win, OverlapRegion};
use crate::trace::Op;

fn env_dbg(name: &str) -> bool {
    static SET: std::sync::OnceLock<std::collections::HashSet<String>> = std::sync::OnceLock::new();
    SET.get_or_init(|| {
        let mut s = std::collections::HashSet::new();
        for k in ["HIMT_PHASE_DBG", "HIMT_PHASE_FLAG", "HIMT_EV_DBG", "HIMT_PI_DBG", "HIMT_R2_TRACE", "HIMT_YSTR_DBG", "HIMT_PHASE_TRACE"] {
            if std::env::var_os(k).is_some() {
                s.insert(k.to_string());
            }
        }
        s
    })
    .contains(name)
}

/// `HIMT_EV_DBG` read id, resolved once (the per-read lookup was an env walk).
fn ev_dbg_rid() -> Option<u32> {
    static F: std::sync::OnceLock<Option<u32>> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("HIMT_EV_DBG").ok().and_then(|v| v.parse().ok()))
}


/// `WINDOW_MAX_SIZE` = WINDOW(375) + 1/HA_MIN_OV_DIFF(0.02→50) + 3
/// (Correct.h:27, Hash_Table.h:9).
const WINDOW_MAX_SIZE: usize = 428;
const S_HAP_COV: u32 = 3;
const INFOR_COV: u32 = 3;
/// `up` — rescue threshold relative to the overlap's aligned length.
const UP: f64 = 0.04;
/// Dense-SNP neighbor distance for the multi_check rescue (Correct.cpp:9064).
const RESCUE_SPAN: u32 = 32;

/// hifiasm homopolymer/STR mask constants (Correct.h:1414-1416).
pub const HPC_PL: i64 = 12;
pub const HPC_RR: i64 = 4;
pub const HPC_CC: i64 = 2;

/// ONT demotion parameters (Correct.cpp:20319): `st_rate=0.05, st_max=2`
/// (the `is_st_bs` strand-bias test is active only for ONT).
const ST_RATE: f64 = 0.05;
const ST_MAX: u32 = 2;

/// ONT-specific phasing inputs. `ont == false` reproduces the HiFi path
/// byte-for-byte; every ONT branch is gated on it.
pub struct PhaseParams<'a> {
    pub ont: bool,
    /// Query read's 2-bit levels (gen_rphase_dp quality gate).
    pub qlev: Option<&'a [u8]>,
    /// Every read's packed levels, for the target-quality tags in
    /// `push_info`.
    pub qlevels: Option<&'a crate::qstore::QualStore>,
    /// Read lengths (target window clamping and quality indexing).
    pub lens: Option<&'a [u32]>,
}

#[derive(Clone, Copy)]
pub(crate) struct PhaseEv {
    /// Query position of the site.
    pub(crate) site: u32,
    /// Index into the region slice.
    pub(crate) overlap_id: u32,
    /// Target position in round 2; SnpStat bucket id after `push_info`.
    pub(crate) overlap_site: u32,
    /// bit0 = hh_tp (1: alt/mismatch), bit1 = hh_hp (homopolymer/STR tag),
    /// bits2-3 = hh_bq, bits4-5 = hh_wq (ONT quality levels).
    pub(crate) ev_type: u8,
    pub(crate) cov: u32,
    pub(crate) mis_base: u8,
}

impl PhaseEv {
    #[inline]
    pub(crate) fn is_alt(&self) -> bool {
        self.ev_type & 1 == 1
    }
    #[inline]
    pub(crate) fn is_supported(&self) -> bool {
        self.ev_type >> 1 & 1 == 1
    }
    #[inline]
    pub(crate) fn bq(&self) -> u8 {
        (self.ev_type >> 2) & 3
    }
    #[inline]
    pub(crate) fn wq(&self) -> u8 {
        (self.ev_type >> 4) & 3
    }
}

#[derive(Clone, Copy)]
pub(crate) struct SnpStat {
    pub(crate) occ_0: u32,
    pub(crate) occ_1: u32,
    pub(crate) occ_2: u32,
    pub(crate) score: i32,
    pub(crate) site: u32,
    pub(crate) overlap_num: u32,
    /// Evidence list range `[non_homopolymer_num, homopolymer_num)` for the
    /// DP (`gen_rphase_dp`); `-1`/0 until that pass fills it.
    pub(crate) homopolymer_num: u32,
    pub(crate) non_homopolymer_num: u32,
    /// Set by `push_info`; read by the (unused) HiFi DP branch, kept for
    /// parity with the C struct.
    #[allow(dead_code)]
    pub(crate) is_homopolymer: bool,
}

/// Per-overlap per-window scan cursor (hifiasm `ul_ov_t` fields used by the
/// phase pass). `coff` is relative to the window's `cidx`.
#[derive(Clone, Copy)]
struct PhaseCursor {
    ovlp: u32,
    wid: u32,
    xoff: i64,
    yoff: i64,
    ylen: i32,
    coff: i64,
}

/// The phase filter proper. Mutates `regions[i].is_match` from 1 to 2 for the
/// demoted overlaps. `qstr` is the query read; `fetch` decodes a target read
/// into `tbuf` in the current (round) frame.
pub fn rphase_hc(
    regions: &mut [OverlapRegion],
    qstr: &[u8],
    qid: u32,
    fetch: &mut dyn FnMut(u32, &mut Vec<u8>),
    tbuf: &mut Vec<u8>,
    pp: &PhaseParams,
) {
    let ql = qstr.len() as i64;

    // 1. cursor index over every aligned window (Correct.cpp:20236-20276).
    // The C does not check is_match here; every realign survivor has it set.
    let mut cursors: Vec<PhaseCursor> = Vec::new();
    for (k, z) in regions.iter().enumerate() {
        for (i, w) in z.windows.iter().enumerate() {
            if is_unaligned_win(w) {
                continue;
            }
            if w.x_end >= w.x_start {
                cursors.push(PhaseCursor {
                    ovlp: k as u32,
                    wid: i as u32,
                    xoff: w.x_start as i64,
                    yoff: w.y_start as i64,
                    ylen: 0,
                    coff: 0,
                });
            }
        }
    }
    if cursors.is_empty() {
        return;
    }
    // stable sort by (x_start, x_end) — the C's two radix passes
    cursors.sort_by_key(|c| {
        let w = &regions[c.ovlp as usize].windows[c.wid as usize];
        (w.x_start as u64, w.x_end as u64 + 1, c.ovlp, c.wid)
    });
    let sorted: Vec<u32> = (0..cursors.len() as u32).collect();

    // 2. block scan (Correct.cpp:20279-20335).
    let mut flag = [0u8; WINDOW_MAX_SIZE];
    let mut active: Vec<u32> = Vec::new();
    let mut scan = 0usize;
    let mut rr = false;
    let mut evs: Vec<PhaseEv> = Vec::new();
    let mut nn_snp = 0u32;
    let mut s = 0i64;
    while s < ql {
        let e = (s + WINDOW_MAX_SIZE as i64).min(ql);
        if rr {
            active.retain(|&c| {
                let w = win_of(regions, &cursors, c);
                (w.x_end as i64 + 1).min(e) > s.max(w.x_start as i64)
            });
        }
        while scan < sorted.len() {
            let c = sorted[scan];
            let w = win_of(regions, &cursors, c);
            let (q0, q1) = (w.x_start as i64, w.x_end as i64 + 1);
            if q0 >= e {
                break;
            }
            if q1.min(e) > q0.max(s) {
                active.push(c);
            }
            scan += 1;
        }
        let l0 = evs.len();
        rr = phase_round(regions, &mut cursors, qstr, fetch, tbuf, pp, &active, s, e, true, &mut flag, &mut evs);
        if env_dbg("HIMT_PHASE_DBG") && !active.is_empty() {
            let nz = flag[..(e - s) as usize].iter().filter(|&&f| f > 0).count();
            let gt1 = flag[..(e - s) as usize].iter().filter(|&&f| f > 1).count();
            eprintln!("[blkR] s={s} e={e} active={} flag_nz={nz} flag_gt1={gt1}", active.len());
        }
        let mut fi = false;
        let mut si = usize::MAX;
        let mut ei = 0usize;
        for wi in 0..(e - s) as usize {
            if flag[wi] > 0 {
                if flag[wi] > 1 {
                    if env_dbg("HIMT_PHASE_FLAG") {
                        eprintln!("[flgR] qid {qid} p {} f {}", s + wi as i64, flag[wi]);
                    }
                    fi = true;
                    nn_snp += 1;
                    flag[wi] = 1;
                    // ONT: tag homopolymer/STR-adjacent SNP candidates
                    // (Correct.cpp:20279); consumed as `hh_hp` in round 2.
                    if pp.ont
                        && hpc_mask_ff(qstr, s + wi as i64, HPC_PL, HPC_RR, HPC_CC)
                    {
                        flag[wi] = 3;
                    }
                    ei = wi + 1;
                    if si == usize::MAX {
                        si = wi;
                    }
                } else {
                    flag[wi] = 0;
                }
            }
        }
        if fi {
            let before = evs.len();
            rr = phase_round(regions, &mut cursors, qstr, fetch, tbuf, pp, &active, s, e, false, &mut flag, &mut evs);
            if env_dbg("HIMT_PHASE_DBG") {
                eprintln!("[r2R] s={s} added={}", evs.len() - before);
            }
            if evs.len() > l0 {
                evs[l0..].sort_by_key(|ev| ev.site);
            }
        }        if ei > si {
            flag[si..ei].fill(0);
        }
        s = e;
    }

    // 3. per-site SnpStats (SetSnpMatrix + push_info, Correct.cpp:10511).
    let mut snp_stats: Vec<SnpStat> = Vec::new();
    let mut kept_evs: Vec<PhaseEv> = Vec::with_capacity(evs.len());
    {
        let dbg = ev_dbg_rid();
        // evs is grouped by site in ascending order (blocks are x-ascending
        // and each block's new slice is site-sorted)
        let mut i = 0usize;
        while i < evs.len() {
            let mut j = i + 1;
            while j < evs.len() && evs[j].site == evs[i].site {
                j += 1;
            }
            if let Some(ds) = dbg
                && evs[i].site >= ds
                && evs[i].site < ds + 40
            {
                let entries: Vec<(u32, u8)> = evs[i..j].iter().map(|e| (e.overlap_id, e.ev_type)).collect();
                eprintln!("[evR] qid {qid} site {} n {} {:?}", evs[i].site, j - i, entries);
            }
            push_info(&mut evs[i..j], regions, pp, &mut snp_stats, &mut kept_evs);
            i = j;
        }
    }
    evs = kept_evs;

    // 3b. ONT DP phasing (Correct.cpp:20318): drop alleles that no DP path
    // supports, using the per-evidence quality tags. HiFi has no DP call.
    if pp.ont
        && let Some(qlev) = pp.qlev
    {
        crate::phase_dp::gen_rphase_dp(&mut evs, &mut snp_stats, regions, qlev);
    }

    // 4. demotion (generate_haplotypes_naive_HiFi, Correct.cpp:8845).
    let ev_n = evs.len();
    let snp_n = snp_stats.len();
    generate_haplotypes(regions, &mut evs, &mut snp_stats, pp.ont);

    // 5. ONT large-indel phase pass (Correct.cpp:20322-20326): rebuilds the
    // evidence as SV sites and demotes overlaps that carry a supported SV
    // allele. It wipes the SNP evidence at entry, as the C does.
    if pp.ont
        && let Some(lens) = pp.lens
    {
        crate::phase_lidel::rphase_lidel(
            regions,
            qstr,
            qstr.len(),
            fetch,
            tbuf,
            &mut evs,
            &mut snp_stats,
            lens,
        );
    }

    if env_dbg("HIMT_PHASE_DBG") {
        eprintln!(
            "[phaseR] qid {qid} on {} snp_stat {snp_n} evs {ev_n} kept_evs {} ism1 {} ism2 {}",
            regions.len(),
            evs.len(),
            regions.iter().filter(|z| z.is_match == 1).count(),
            regions.iter().filter(|z| z.is_match == 2).count(),
        );
        for s in snp_stats.iter() {
            eprintln!("[snpR] site {} o0 {} o1 {} o2 {} sc {} onum {}", s.site, s.occ_0, s.occ_1, s.occ_2, s.score, s.overlap_num);
        }
    }
    let _ = nn_snp;
}

#[inline]
fn win_of<'a>(regions: &'a [OverlapRegion], cursors: &[PhaseCursor], c: u32) -> &'a crate::overlap::Window {
    let cur = &cursors[c as usize];
    &regions[cur.ovlp as usize].windows[cur.wid as usize]
}

/// One block over the active cursors: `set_f == true` is the mismatch-count
/// round, `false` the evidence round (`hc_phase_robust_rr` +
/// `extract_sub_cigar_hc`, Correct.cpp:19103/18579). Returns the C's `rr`
/// (some cursor's window ends within the block).
#[allow(clippy::too_many_arguments)]
fn phase_round(
    regions: &[OverlapRegion],
    cursors: &mut [PhaseCursor],
    qstr: &[u8],
    fetch: &mut dyn FnMut(u32, &mut Vec<u8>),
    tbuf: &mut Vec<u8>,
    pp: &PhaseParams,
    active: &[u32],
    s: i64,
    e: i64,
    set_f: bool,
    flag: &mut [u8; WINDOW_MAX_SIZE],
    evs: &mut Vec<PhaseEv>,
) -> bool {
    let mut rr = false;
    for &c in active {
        let cur = &mut cursors[c as usize];
        let z = &regions[cur.ovlp as usize];
        let wid = cur.wid as usize;
        let w = &z.windows[wid];
        let runs = &z.trace.runs[w.cidx as usize..(w.cidx + w.clen) as usize];
        let cn = runs.len() as i64;

        let (s0, e0) = (w.x_start as i64, w.x_end as i64 + 1);
        // `bs` is the BLOCK start — the flag array is indexed in block
        // coordinates (t - bs), the same cell for a given query position
        // across every overlap (the C hands out `flag + os - s` pointers)
        let bs = s;
        let s = s.max(s0);
        let e = e.min(e0);
        if s >= e {
            continue;
        }
        if (w.x_end as i64 + 1) <= e {
            // q[1] <= e test from hc_phase_robust_rr (:19110)
            rr = true;
        }

        let (mut xk, mut yk, mut ck) = (cur.xoff, cur.yoff, cur.coff);
        if ck < 0 || ck > cn {
            ck = 0;
            xk = w.x_start as i64;
            yk = w.y_start as i64;
        }
        while ck > 0 && xk > s {
            ck -= 1;
            let r = runs[ck as usize];
            if r.op != Op::I {
                xk -= r.len as i64;
            }
            if r.op != Op::D {
                yk -= r.len as i64;
            }
        }

        let mut ystr: Option<Vec<u8>> = None;
        let mut yk1_end: i64 = -1; // last mismatch right edge (y frame), round 1
        let yk1_round2 = yk + cur.ylen as i64; // round 2 slice end
        let (xk0, yk0, ck0) = (xk, yk, ck);
        let mut ystr_base = 0i64; // y offset of ystr[0]

        while ck < cn && xk < e {
            let ws = xk;
            let r = runs[ck as usize];
            let op = r.op;
            if op != Op::I {
                xk += r.len as i64;
            }
            if op != Op::D {
                yk += r.len as i64;
            }
            ck += 1;
            let we = xk;
            if op != Op::M && op != Op::S {
                continue;
            }
            let os = s.max(ws);
            let oe = e.min(we);
            if oe <= os {
                continue;
            }
            if set_f {
                if op == Op::S {
                    for t in os..oe {
                        if flag[((t - bs) as usize)] <= 126 {
                            flag[((t - bs) as usize)] += 1;
                        }
                    }
                    yk1_end = oe - xk + yk;
                    if pp.ont {
                        // ONT fetches 12 bp past the last mismatch run
                        // (Correct.cpp:18659-18661).
                        yk1_end += HPC_PL;
                        if let Some(lens) = pp.lens {
                            let tl = lens[z.y_id as usize] as i64;
                            if yk1_end > tl {
                                yk1_end = tl;
                            }
                        }
                    }
                }
            } else if op == Op::M {
                for t in os..oe {
                    if flag[(t - bs) as usize] > 0 {
                        if env_dbg("HIMT_PHASE_TRACE") {
                            eprintln!(
                                "[trR] M hit s={s} t={t} bs={bs} f={} ovlp={}",
                                flag[(t - bs) as usize],
                                cur.ovlp
                            );
                        }
                        let om = u8::from(flag[(t - bs) as usize] == 3);
                        evs.push(PhaseEv {
                            mis_base: qstr[t as usize],
                            overlap_id: cur.ovlp,
                            site: t as u32,
                            overlap_site: (t - xk + yk) as u32,
                            ev_type: om << 1,
                            cov: 1,
                        });
                    }
                }
            } else {
                // Op::S — target base needed
                for t in os..oe {
                    if flag[(t - bs) as usize] > 0 {
                        if ystr.is_none() {
                            ystr_base = t - xk + yk;
                            if pp.ont {
                                // Correct.cpp:18627: round-2 target slice
                                // starts hpc_len before the first mismatch.
                                ystr_base = (ystr_base - HPC_PL).max(0);
                            }
                            let end = yk1_round2.max(ystr_base);
                            ystr = Some(fetch_target_slice(
                                fetch,
                                tbuf,
                                z.y_id,
                                z.y_pos_strand,
                                ystr_base.max(0) as usize,
                                end.max(0) as usize,
                            ));
                            if env_dbg("HIMT_YSTR_DBG") {
                                eprintln!(
                                    "[ystrR] y{} strand{} base {} end {} len {} head {:?}",
                                    z.y_id,
                                    z.y_pos_strand,
                                    ystr_base,
                                    end,
                                    ystr.as_ref().map(|v| v.len()).unwrap_or(0),
                                    ystr.as_ref().and_then(|v| v.get(..10.min(v.len()))).map(|s| s.to_vec())
                                );
                            }
                        }
                        let mut om = u8::from(flag[(t - bs) as usize] == 3);
                        let yidx = (t - xk + yk - ystr_base) as usize;
                        if pp.ont
                            && let Some(v) = ystr.as_ref()
                            && hpc_mask_ff(v, yidx as i64, HPC_PL, HPC_RR, HPC_CC)
                        {
                            // Target-side repeat tag (Correct.cpp:18633).
                            om = 1;
                        }
                        let base = ystr.as_ref().and_then(|v| v.get(yidx).copied()).unwrap_or(b'N');
                        evs.push(PhaseEv {
                            mis_base: base,
                            overlap_id: cur.ovlp,
                            site: t as u32,
                            overlap_site: (t - xk + yk) as u32,
                            ev_type: (om << 1) + 1,
                            cov: 1,
                        });
                    }
                }
            }
        }

        if set_f {
            cur.xoff = xk0;
            cur.yoff = yk0;
            cur.coff = ck0;
            if yk1_end != -1 {
                cur.ylen = (yk1_end - yk0) as i32;
                if cur.ylen < 0 {
                    cur.ylen = 0;
                }
            } else {
                cur.ylen = 0;
            }
        } else {
            if env_dbg("HIMT_R2_TRACE") && (2996 - s) < 428 && s >= 2000 && s < 3000 {
                eprintln!(
                    "[r2tR] y{} winx[{},{}] clip s{} e{} xk0 {} xk_end {} nruns {} ylen {}",
                    z.y_id, w.x_start, w.x_end, s, e, xk0, xk, cn, cur.ylen
                );
            }
            cur.xoff = xk;
            cur.yoff = yk;
            cur.coff = ck;
            cur.ylen = 0;
        }
    }
    rr
}

/// `push_info` (Correct.cpp:10511). HiFi passes `oa/v8 = NULL` (the
/// `pp.ont == false` branch reproduces that); ONT adds the reverse-strand
/// tally (`rev_n`, site drop and `overlap_num`) and the per-evidence quality
/// tags read from the overlap's target read.
fn push_info(
    group: &mut [PhaseEv],
    regions: &[OverlapRegion],
    pp: &PhaseParams,
    snp_stats: &mut Vec<SnpStat>,
    out: &mut Vec<PhaseEv>,
) {
    group.sort_by_key(|ev| ev.overlap_id);

    // dedup by overlap_id, keep the first (C keeps a[m] per run)
    let mut dedup: Vec<PhaseEv> = Vec::with_capacity(group.len());
    for ev in group.iter() {
        if dedup.last().is_some_and(|p| p.overlap_id == ev.overlap_id) {
            continue;
        }
        dedup.push(*ev);
    }

    let mut occ_0 = 0u32;
    let mut occ_1 = [0u32; 6];
    let mut diff = 0u32;
    let mut occ_2 = 0u32;
    let mut ihpc = false;
    let mut rev_n = 0u32;
    for ev in &dedup {
        if !ev.is_alt() {
            occ_0 += ev.cov;
            if ev.is_supported() {
                ihpc = true;
            }
            if pp.ont && !regions[ev.overlap_id as usize].y_pos_strand {
                rev_n += ev.cov;
            }
        } else {
            occ_1[nt6(ev.mis_base)] += ev.cov;
            diff += ev.cov;
        }
        occ_2 += ev.cov;
    }

    if occ_0 == 0 || diff <= 1 {
        if env_dbg("HIMT_PI_DBG") {
            eprintln!("[piR] DROP site {} occ0 {} diff {} occ1 {:?}", dedup[0].site, occ_0, diff, &occ_1[..5]);
        }
        return;
    }
    // ONT (Correct.cpp:10560): all same-type support from one strand.
    if pp.ont && rev_n == occ_0 {
        return;
    }
    // HiFi keeps the oa==NULL value (occ_2); ONT uses rev_n + 1.
    let overlap_num = if pp.ont { rev_n + 1 } else { occ_2 };

    let mut bucket_of = [u32::MAX; 6];
    let mut m = 0;
    for (i, &c) in occ_1.iter().enumerate().take(4) {
        if c >= 2 {
            let p = SnpStat {
                occ_0: 1 + occ_0,
                occ_1: c,
                occ_2: occ_2 - (1 + occ_0) - c,
                score: -1,
                site: dedup[0].site,
                overlap_num,
                homopolymer_num: 0,
                non_homopolymer_num: 0,
                is_homopolymer: ihpc,
            };
            snp_stats.push(p);
            bucket_of[i] = (snp_stats.len() - 1) as u32;
            m += 1;
        }
    }
    if m == 0 {
        if env_dbg("HIMT_PI_DBG") {
            eprintln!("[piR] NOBUCKET site {} occ0 {} diff {} occ1 {:?}", dedup[0].site, occ_0, diff, &occ_1[..5]);
        }
        return;
    }

    let last_id = (snp_stats.len() - 1) as u32;
    for mut ev in dedup {
        // ONT v8 branch (Correct.cpp:10601-10618): tag every kept evidence
        // with the overlap read's quality at the target coordinate it
        // reported, before that coordinate is remapped to a bucket id.
        if pp.ont
            && let (Some(qs), Some(_lens)) = (pp.qlevels, pp.lens)
        {
            let z = &regions[ev.overlap_id as usize];
            // out-of-range y keeps the zero quality bits, like the old
            // `qs.get(..).and_then(as_deref)` miss
            if (z.y_id as usize) < qs.n_reads() {
                let (tq, wq) =
                    qs.oriented_wqual(z.y_id as usize, ev.overlap_site as usize, z.y_pos_strand);
                ev.ev_type |= (tq & 3) << 2 | (wq & 3) << 4;
            }
        }
        if !ev.is_alt() {
            out.push(PhaseEv {
                overlap_site: last_id,
                ..ev
            });
        } else {
            let b = bucket_of[nt6(ev.mis_base)];
            if b == u32::MAX {
                continue;
            }
            out.push(PhaseEv {
                cov: ev.overlap_site, // stash the y coordinate
                overlap_site: b,
                ..ev
            });
        }
    }
}

/// `seq_nt6_table` (Process_Read.cpp:12): A→0, C→1, G→2, T→3, everything
/// else (including '=' and N) → 5. The `i < 4` bucket loop in `push_info`
/// therefore covers exactly the four real bases.
#[inline]
pub(crate) fn nt6(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 5,
    }
}

/// `is_st_bs` (Correct.cpp:8843): a site whose same-type support is
/// essentially all from one target strand. `mm == u32::MAX` disables it
/// (HiFi); ONT passes `rr=0.05, mm=2`.
#[inline]
pub(crate) fn is_st_bs(s: &SnpStat, rr: f64, mm: u32) -> bool {
    mm != u32::MAX
        && s.overlap_num + mm >= s.occ_0
        && (s.occ_0 as f64 * rr + s.overlap_num as f64) >= s.occ_0 as f64
}

/// hifiasm `hpc_mask_ff` (Correct.cpp:10399-10452): is `p` inside or
/// adjacent to a homopolymer / short tandem repeat of period 1..=`rr`?
/// Four tract tests per period, exactly as the C; `f`/`fn`/`fsift` (flag
/// clearing) are unused by both live call sites.
pub fn hpc_mask_ff(sa: &[u8], p: i64, flk: i64, rr: i64, cutoff: i64) -> bool {
    let sn = sa.len() as i64;
    if p < 0 || p >= sn {
        return false;
    }
    let s = (p - flk).max(0);
    let e = (p + flk).min(sn);
    let at = |k: i64| sa[k as usize];

    for r in 1..=rr {
        let rc = r * cutoff;

        // (0) tract containing p, grown right then left.
        let mut k = p + r;
        while k < e && (k - r) >= s && at(k) == at(k - r) {
            k += 1;
        }
        let ze = k.min(e);
        let mut k = p - 1;
        while k >= s && (k + r) < e && at(k) == at(k + r) {
            k -= 1;
        }
        let zs = (k + 1).max(s);
        if (ze - zs) > r && (ze - zs) >= rc {
            return true;
        }

        // (1) tract starting just after p.
        let mut k = p + r + 1;
        while k < e && (k - r) >= s && at(k) == at(k - r) {
            k += 1;
        }
        let zs = (p + 1).max(s);
        let ze = k.min(e);
        if (ze - zs) > r && (ze - zs) >= rc {
            return true;
        }

        // (2) tract containing p, grown left then right.
        let mut k = p - r;
        while k >= s && (k + r) < e && at(k) == at(k + r) {
            k -= 1;
        }
        let zs = (k + 1).max(s);
        let mut k = p + 1;
        while k < e && (k - r) >= s && at(k) == at(k - r) {
            k += 1;
        }
        let ze = k.min(e);
        if (ze - zs) > r && (ze - zs) >= rc {
            return true;
        }

        // (3) tract ending just before p.
        let mut k = p - r - 1;
        while k >= s && (k + r) < e && at(k) == at(k + r) {
            k -= 1;
        }
        let zs = (k + 1).max(s);
        let ze = p.min(e);
        if (ze - zs) > r && (ze - zs) >= rc {
            return true;
        }
    }
    false
}

/// hifiasm `get_wqual` on the oriented target frame (`rev` reads are
/// fetched reverse-complemented; `retrive_bqual(..., zrev, ...)` is the C
/// equivalent). `levels` is the forward read's level array.
pub fn oriented_wqual(levels: &[u8], len: usize, pos: usize, rev: bool) -> (u8, u8) {
    let len = len.min(levels.len());
    if len == 0 {
        return (0, 0);
    }
    if !rev {
        return crate::qual::get_wqual(&levels[..len], pos);
    }
    let pos = pos.min(len - 1);
    let s = ((pos + 1).saturating_sub(crate::qual::SC_WN)).min(len - 1);
    let e = (pos + crate::qual::SC_WN).min(len);
    let mut buf = [0u8; 2 * crate::qual::SC_WN];
    let n = e - s;
    for i in 0..n {
        buf[i] = levels[len - 1 - (s + i)];
    }
    crate::qual::get_wqual(&buf[..n], pos - s)
}

/// `generate_haplotypes_naive_HiFi` demotion. HiFi uses `up=0.04`,
/// `multi_check=1`, `st_max="off"` (so `is_st_bs` is constant false). ONT
/// (`Correct.cpp:20319`) uses `multi_check=0`, `st_rate=0.05, st_max=2`, and
/// decrements `overlap_num` for reverse-strand overlap evidence.
fn generate_haplotypes(
    regions: &mut [OverlapRegion],
    evs: &mut Vec<PhaseEv>,
    snp_stats: &mut Vec<SnpStat>,
    ont: bool,
) {
    if snp_stats.is_empty() || evs.is_empty() {
        return;
    }

    // 1. drop SNP sites adjacent to another site (Correct.cpp:8853-8875) and
    // remap the surviving bucket ids into evs.
    {
        let mut kept_stats: Vec<SnpStat> = Vec::with_capacity(snp_stats.len());
        let mut id_map = vec![u32::MAX; snp_stats.len()];
        // group snp_stats by site (they are site-grouped by construction)
        let n = snp_stats.len();
        let mut l = 0usize;
        while l < n {
            let mut k = l + 1;
            while k < n && snp_stats[k].site == snp_stats[l].site {
                k += 1;
            }
            let adjacent = (l > 0 && snp_stats[l].site == snp_stats[l - 1].site + 1)
                || (k < n && snp_stats[l].site + 1 == snp_stats[k].site);
            if !adjacent {
                let new_base = kept_stats.len() as u32;
                for t in l..k {
                    id_map[t] = new_base + (t - l) as u32;
                    kept_stats.push(snp_stats[t]);
                }
            }
            l = k;
        }
        *snp_stats = kept_stats;
        if snp_stats.is_empty() {
            evs.clear();
            return;
        }
        evs.retain_mut(|ev| {
            let new = id_map.get(ev.overlap_site as usize).copied().unwrap_or(u32::MAX);
            if new == u32::MAX {
                false
            } else {
                ev.overlap_site = new;
                true
            }
        });
        if evs.is_empty() {
            return;
        }
    }

    // 2. order by overlap_id (radix id_srt, stable)
    evs.sort_by_key(|ev| ev.overlap_id);

    // snp "well supported": occ_0/occ_1 floors + coverage thresholds (:8897-8899)
    let real_allele = |s: &SnpStat| -> bool {
        !(s.occ_0 < 2 || s.occ_1 < 2)
            && s.occ_0 >= S_HAP_COV
            && s.occ_1 >= INFOR_COV
            && !(ont && is_st_bs(s, ST_RATE, ST_MAX))
    };

    // 3. snp_srt: overlaps carrying real alleles, most first (descending o)
    let mut snp_srt: Vec<(u32, u32)> = Vec::new(); // (o, group start)
    {
        let mut l = 0usize;
        while l < evs.len() {
            let mut k = l + 1;
            while k < evs.len() && evs[k].overlap_id == evs[l].overlap_id {
                k += 1;
            }
            let mut o = 0u32;
            for ev in &evs[l..k] {
                if ev.is_alt() && real_allele(&snp_stats[ev.overlap_site as usize]) {
                    o += 1;
                }
            }
            if o > 0 {
                snp_srt.push((o, l as u32));
            }
            l = k;
        }
    }
    if !snp_srt.is_empty() {
        // ascending (~o, l) == descending o, ties by l ascending
        snp_srt.sort_by_key(|&(o, l)| ((!o).wrapping_add(1), l));

        // pass 1 (:8953-8997)
        for &(_o0, l0) in &snp_srt {
            let l = l0 as usize;
            let oid = evs[l].overlap_id;
            let mut k = l + 1;
            while k < evs.len() && evs[k].overlap_id == oid {
                k += 1;
            }
            let mut o = 0u32;
            for ev in &evs[l..k] {
                if ev.is_alt() && real_allele(&snp_stats[ev.overlap_site as usize]) {
                    o += 1;
                }
            }
            if o == 0 {
                continue;
            }
            if regions[oid as usize].is_match == 1 {
                regions[oid as usize].is_match = 2;
            }
            for ev in &evs[l..k] {
                if ev.is_alt() {
                    snp_stats[ev.overlap_site as usize].score = 1;
                } else {
                    // occ_0 -= cov on every same-site bucket at/below this one.
                    // ONT also drops the reverse-strand overlap_num credit
                    // (Correct.cpp:8990-8994).
                    let site = snp_stats[ev.overlap_site as usize].site;
                    let mut z = ev.overlap_site as i64;
                    while z >= 0 && snp_stats[z as usize].site == site {
                        snp_stats[z as usize].occ_0 =
                            snp_stats[z as usize].occ_0.saturating_sub(ev.cov);
                        if ont && !regions[oid as usize].y_pos_strand {
                            snp_stats[z as usize].overlap_num =
                                snp_stats[z as usize].overlap_num.saturating_sub(ev.cov);
                        }
                        z -= 1;
                    }
                }
            }
        }

        // pass 2 (:8999-9016)
        for &(_o0, l0) in &snp_srt {
            let l = l0 as usize;
            let oid = evs[l].overlap_id;
            let mut k = l + 1;
            while k < evs.len() && evs[k].overlap_id == oid {
                k += 1;
            }
            let mut o = 0u32;
            for ev in &evs[l..k] {
                if !ev.is_alt() {
                    continue;
                }
                let s = &snp_stats[ev.overlap_site as usize];
                if s.occ_0 < 2 || s.occ_1 < 2 {
                    continue;
                }
                if ont && is_st_bs(s, ST_RATE, ST_MAX) {
                    continue;
                }
                if s.score == 1 {
                    o += 1;
                }
            }
            if regions[oid as usize].is_match == 1 && o > 0 {
                regions[oid as usize].is_match = 2;
            }
        }

        // reset (:9019-9031)
        {
            let mut l = 0usize;
            while l < evs.len() {
                let oid = evs[l].overlap_id;
                let mut k = l + 1;
                while k < evs.len() && evs[k].overlap_id == oid {
                    k += 1;
                }
                if regions[oid as usize].is_match == 1 {
                    for ev in &evs[l..k] {
                        if ev.is_alt() {
                            snp_stats[ev.overlap_site as usize].score = -1;
                        }
                    }
                }
                l = k;
            }
        }
    }

    // multi_check rescue (:9035-9083) — ONT passes multi_check=0.
    if !ont {
        let mut rescue_sites: Vec<u32> = Vec::new();
        let mut l = 0usize;
        while l < evs.len() {
            let oid = evs[l].overlap_id;
            let mut k = l + 1;
            while k < evs.len() && evs[k].overlap_id == oid {
                k += 1;
            }
            if regions[oid as usize].is_match != 2 {
                let mut o = 0usize;
                for ev in &evs[l..k] {
                    if !ev.is_alt() {
                        continue;
                    }
                    let s = &snp_stats[ev.overlap_site as usize];
                    if s.occ_0 < 2 || s.occ_1 < 2 {
                        continue;
                    }
                    if s.occ_0 >= S_HAP_COV && s.occ_1 >= INFOR_COV {
                        continue;
                    }
                    if s.score == 1 {
                        continue;
                    }
                    o += 1;
                    rescue_sites.push(ev.overlap_site);
                }
                rescue_sites.truncate(rescue_sites.len() - o);
                let align_length = regions[oid as usize].align_length.max(1);
                if o as f64 >= align_length as f64 * UP {
                    let base = rescue_sites.len();
                    let _ = base;
                    // re-push this group's sites then density-filter
                    // (the C pushes, sorts the slice, drops neighbors within
                    // RESCUE_SPAN, and keeps the group only when >= 2 remain)
                    let mut seg: Vec<u32> = Vec::new();
                    for ev in &evs[l..k] {
                        if !ev.is_alt() {
                            continue;
                        }
                        let s = &snp_stats[ev.overlap_site as usize];
                        if s.occ_0 < 2 || s.occ_1 < 2 {
                            continue;
                        }
                        if s.occ_0 >= S_HAP_COV && s.occ_1 >= INFOR_COV {
                            continue;
                        }
                        if s.score == 1 {
                            continue;
                        }
                        seg.push(ev.overlap_site);
                    }
                    seg.sort_unstable();
                    seg.dedup();
                    let mut filtered: Vec<u32> = Vec::new();
                    for (i, &sid) in seg.iter().enumerate() {
                        let site = snp_stats[sid as usize].site;
                        if i > 0 && snp_stats[seg[i - 1] as usize].site + RESCUE_SPAN > site {
                            continue;
                        }
                        if i + 1 < seg.len() && site + RESCUE_SPAN > snp_stats[seg[i + 1] as usize].site {
                            continue;
                        }
                        filtered.push(sid);
                    }
                    if filtered.len() >= 2 {
                        rescue_sites.extend(filtered);
                    }
                }
            }
            l = k;
        }
        if !rescue_sites.is_empty() {
            rescue_sites.sort_unstable();
            // a site kept by >= 2 overlaps earns score = 1 (:9074-9082)
            let mut i = 0usize;
            while i < rescue_sites.len() {
                let mut j = i + 1;
                while j < rescue_sites.len() && rescue_sites[j] == rescue_sites[i] {
                    j += 1;
                }
                if j - i >= 2 {
                    snp_stats[rescue_sites[i] as usize].score = 1;
                }
                i = j;
            }
        }
    }

    // final marking (:9085-9111)
    {
        let mut l = 0usize;
        while l < evs.len() {
            let oid = evs[l].overlap_id;
            let mut k = l + 1;
            while k < evs.len() && evs[k].overlap_id == oid {
                k += 1;
            }
            if regions[oid as usize].is_match == 1 {
                for ev in &evs[l..k] {
                    let s = &snp_stats[ev.overlap_site as usize];
                    if s.score == 1
                        && !(s.occ_0 < 2 || s.occ_1 < 2)
                        && !(ont && is_st_bs(s, ST_RATE, ST_MAX))
                    {
                        if ev.is_alt() {
                            regions[oid as usize].is_match = 2;
                            break;
                        }
                    }
                }
            }
            l = k;
        }
    }
}

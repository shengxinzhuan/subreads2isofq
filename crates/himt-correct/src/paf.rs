//! Cross-round PAF state for the sec-round machinery (hifiasm
//! `cal_sec_ec_multiple`, ecovlp.cpp:6188): after each round every read
//! records its surviving overlaps (`push_ne_ovlp`, ecovlp.cpp:2585) with the
//! largest exact sub-block found through the read's own correction op stream
//! (`extract_max_exact`, ecovlp.cpp:2520). In later rounds these entries
//! drive (1) the finished-read coverage gate (`gen_hap_dc_cov`, :3607), (2)
//! the exact-match pass-through that skips realignment entirely
//! (`h_ec_lchain_re2` el install, :4794-4813, verified by `quick_exact_match`
//! :3521), and (3) the restriction of re-chaining to previous target pairs
//! (Stage B2).
//!
//! Deviations from the C: target coordinates stay in the alignment frame
//! (the C mirrors rev entries in `update_scb0`; we mirror at verification
//! time instead). NOTE: himt ships `number_of_pround = 0`
//! (CommandLines.cpp:282), so the C's sec-round machinery never runs in
//! `himt_correct` — its 3 rounds are full passes with the read set
//! reverse-complemented between rounds (`worker_hap_post_rev`). This state
//! machine is therefore config-gated (`CorrectConfig::sec_rounds`, off by
//! default) and only exercised by its own tests.

use crate::consensus::Correction;
use crate::overlap::OverlapRegion;
use crate::trace::Op;

/// One recorded overlap of a read.
#[derive(Clone, Copy, Debug)]
pub struct PafEntry {
    /// Target read id.
    pub y_id: u32,
    /// Target reverse-complemented relative to the query.
    pub rev: bool,
    /// Query interval, in the frame AFTER the recording round's correction
    /// (C `qns` low bits / `qe`; `extract_max_exact` maps through the op
    /// stream).
    pub qs: u32,
    /// Exclusive end of [`PafEntry::qs`].
    pub qe: u32,
    /// Target interval in the target's alignment frame at record time (C
    /// `ts`/`te`).
    pub ts: u32,
    /// Exclusive end of [`PafEntry::ts`].
    pub te: u32,
    /// Entry carries an exact block (C `el`): the coordinates ARE that block.
    /// Entries are re-verified each round; a failed verify clears this.
    pub el: bool,
}

/// Whole-run PAF state carried between rounds.
#[derive(Default)]
pub struct PafState {
    /// Per-read recorded entries (untouched for finished reads).
    pub reads: Vec<Vec<PafEntry>>,
    /// Corrections applied in the last completed round, per read — the
    /// old->new interval maps the next round's verification adjusts target
    /// coordinates through (C `scc`/`scb` streams).
    pub prev_corr: Vec<Option<Correction>>,
}

impl PafState {
    pub fn new(n_reads: usize) -> Self {
        PafState {
            reads: vec![Vec::new(); n_reads],
            prev_corr: vec![None; n_reads],
        }
    }

    /// Reverse adjacency for the restricted-chaining pair sets (C
    /// `reverse_paf`): for every entry of read `p` targeting `t`, read `t`
    /// gains the candidate `(p, strand)`. Built once per round.
    pub fn reverse_pairs(&self) -> Vec<Vec<(u32, bool)>> {
        let mut rev = vec![Vec::new(); self.reads.len()];
        for (p, entries) in self.reads.iter().enumerate() {
            for e in entries {
                rev[e.y_id as usize].push((p as u32, e.rev));
            }
        }
        rev
    }

    /// Mirror every entry's intervals around the read lengths (C
    /// `flip_paf_rc`, ecovlp.cpp:3845, run by `worker_hap_post_rev` when the
    /// read set is reverse-complemented between rounds). Entries that clamp
    /// to an empty interval on either side are dropped. The per-read
    /// corrections no longer describe the flipped frame and are cleared.
    pub fn flip(&mut self, lens: &[u32]) {
        for (i, entries) in self.reads.iter_mut().enumerate() {
            let ql = lens[i];
            entries.retain_mut(|z| {
                let tl = lens[z.y_id as usize];
                let qs = z.qs.min(ql);
                let qe = z.qe.min(ql);
                let ts = z.ts.min(tl);
                let te = z.te.min(tl);
                if qe > qs && te > ts {
                    z.qs = ql - qe;
                    z.qe = ql - qs;
                    z.ts = tl - te;
                    z.te = tl - ts;
                    true
                } else {
                    false
                }
            });
        }
        self.prev_corr.iter_mut().for_each(|c| *c = None);
    }
}

// ---------------------------------------------------------------------------
// Round-end recording (push_ne_ovlp + extract_max_exact)
// ---------------------------------------------------------------------------

/// Old-frame -> new-frame offset after `p`: the accumulated length deltas of
/// all edits that end at or before `p`.
fn map_offset(edits: &[(u32, u32, u32)], p: u32) -> i64 {
    let mut d = 0i64;
    for &(bpos, del, blen) in edits {
        if bpos + del <= p {
            d += blen as i64 - del as i64;
        } else {
            break;
        }
    }
    d
}

/// Longest edit-free sub-interval of `[s, e)` (old frame), in both frames —
/// the port of `extract_max_exact_sub` (ecovlp.cpp:2437) over the sparse edit
/// list instead of the C's op stream (identical semantics: M-runs of the op
/// stream are exactly the edit-free gaps, and the mapping is a translation on
/// each). The C keeps the target side on the OLD-frame diagonal
/// (`rys = ys0 + os - xs0`, os old-frame) while the query side is mapped into
/// the new frame (`rxs = wy[0] + os - wx[0]`) — callers need both.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExactSub {
    /// Old-frame interval `[a, b)`.
    pub a: u32,
    /// Exclusive end of [`ExactSub::a`].
    pub b: u32,
    /// New-frame image `[ns, ne)`.
    pub ns: u32,
    /// Exclusive end of [`ExactSub::ns`].
    pub ne: u32,
}

fn best_exact_sub(edits: &[(u32, u32, u32)], s: u32, e: u32) -> Option<ExactSub> {
    if e <= s {
        return None;
    }
    let mut best: Option<(u32, u32)> = None;
    let mut prev_end = s;
    for &(bpos, del, _blen) in edits {
        if bpos >= e {
            break;
        }
        let edit_end = bpos + del;
        if edit_end <= s {
            continue;
        }
        let a = s.max(prev_end);
        let b = e.min(bpos);
        if b > a && best.is_none_or(|(bs, be)| b - a > be - bs) {
            best = Some((a, b));
        }
        prev_end = prev_end.max(edit_end);
    }
    let a = s.max(prev_end);
    if e > a && best.is_none_or(|(bs, be)| e - a > be - bs) {
        best = Some((a, e));
    }
    best.map(|(a, b)| {
        let d = map_offset(edits, a);
        ExactSub { a, b, ns: (a as i64 + d) as u32, ne: (b as i64 + d) as u32 }
    })
}

/// Record one read's surviving overlaps (C `push_ne_ovlp` with flag 1 +
/// `extract_max_exact` over each window's cigar). `corr` is the read's own
/// this-round correction (None = uncorrected: the identity mapping). Only
/// `is_match == 1` regions are recorded, exactly like the C's `flag` filter.
pub fn record_read(regions: &[OverlapRegion], corr: Option<&Correction>) -> Vec<PafEntry> {
    let edits: Vec<(u32, u32, u32)> = corr
        .map(|c| c.edit_runs().map(|(b, d, l)| (b, d, l)).collect())
        .unwrap_or_default();
    let mut out = Vec::with_capacity(regions.len());
    for z in regions {
        if z.is_match != 1 {
            continue;
        }
        let mut best: Option<(u32, u32, u32, u32)> = None; // qs qe ts te (new frame / alignment frame)
        for w in &z.windows {
            if w.clen == 0 || w.error == i32::MAX {
                continue;
            }
            let mut x = w.x_start as i64;
            let mut y = w.y_start as i64;
            for run in &z.trace.runs[w.cidx as usize..(w.cidx + w.clen) as usize] {
                let l = run.len as i64;
                match run.op {
                    Op::M => {
                        // exact block candidates inside this M-run
                        if let Some(sub) = best_exact_sub(&edits, x as u32, (x + l) as u32)
                            && best.is_none_or(|(_, _, be, _)| sub.ne > be)
                        {
                            // target side stays on the OLD-frame diagonal of
                            // the alignment (C `extract_max_exact_sub`:
                            // rys = ys0 + os - xs0 with os old-frame); the
                            // query side is the new-frame image
                            let ts = y + (sub.a as i64 - x);
                            let te = y + (sub.b as i64 - x);
                            best = Some((sub.ns, sub.ne, ts as u32, te as u32));
                        }
                        x += l;
                        y += l;
                    }
                    Op::S => {
                        x += 1;
                        y += 1;
                    }
                    Op::I => x += l,
                    Op::D => y += l,
                }
            }
        }
        let e = PafEntry {
            y_id: z.y_id,
            rev: z.y_pos_strand,
            qs: best.map(|b| b.0).unwrap_or(z.x_pos_s),
            qe: best.map(|b| b.1).unwrap_or(z.x_pos_e + 1),
            ts: best.map(|b| b.2).unwrap_or(z.y_pos_s),
            te: best.map(|b| b.3).unwrap_or(z.y_pos_e + 1),
            el: best.is_some(),
        };
        out.push(e);
    }
    out
}

// ---------------------------------------------------------------------------
// Round-start verification (adjust_exact_match + quick_exact_match)
// ---------------------------------------------------------------------------

/// Adjust a recorded entry through the target's last-round correction, in
/// lockstep on both sides. Port of `adjust_exact_match` (ecovlp.cpp:3454):
/// the target interval `[ts, te)` clamps to the largest exact sub-block in
/// the current frame, and the query interval `[qs, qe)` is trimmed by the
/// same amounts along the alignment diagonal (`rys = ys0 + os - xs0`) so the
/// two stay length-equal. Rev entries go through the mirror trick — the C's
/// reverse op-stream walk for rev entries is the same mapping as mirroring,
/// adjusting forward, and mirroring back; in mirrored (forward) space the
/// RC-frame trims swap sides (RC left = forward right).
fn adjust_entry(
    edits: &[(u32, u32, u32)],
    old_len: u32,
    new_len: u32,
    rev: bool,
    ts: u32,
    te: u32,
    qs: u32,
    qe: u32,
) -> Option<(u32, u32, u32, u32)> {
    if !rev {
        let sub = best_exact_sub(edits, ts, te)?;
        let qs = qs + (sub.a - ts);
        let qe = qe - (te - sub.b);
        Some((sub.ns, sub.ne, qs, qe))
    } else {
        let (s_f, e_f) = (old_len.saturating_sub(te), old_len.saturating_sub(ts));
        let sub = best_exact_sub(edits, s_f, e_f)?;
        let qs = qs + (e_f - sub.b);
        let qe = qe - (sub.a - s_f);
        Some((new_len.saturating_sub(sub.ne), new_len.saturating_sub(sub.ns), qs, qe))
    }
}

/// Old length of a read given its current length and correction.
fn old_len(cur_len: u32, edits: &[(u32, u32, u32)]) -> u32 {
    let delta: i64 = edits.iter().map(|&(_, d, l)| l as i64 - d as i64).sum();
    (cur_len as i64 - delta) as u32
}

/// Verification result for one entry.
pub struct Verified {
    /// Entry with current-frame, end-anchored coordinates and the final el.
    pub entry: PafEntry,
    /// memcmp confirmed the exact block.
    pub exact: bool,
}

/// Verify one entry against the current sequences (C `quick_exact_match`,
/// ecovlp.cpp:3521): adjust the target interval through the target's
/// correction, clamp both sides, end-anchor, extend to the read ends, memcmp.
/// The entry is rewritten in place exactly like the C (failed verifies keep
/// the rewritten coords with `el` cleared).
pub fn verify_entry(
    entry: &PafEntry,
    qseq: &[u8],
    tseq: &[u8],
    t_corr: Option<&Correction>,
) -> Verified {
    let mut e = *entry;
    let mut ok = false;
    let (ql, tl) = (qseq.len() as u32, tseq.len() as u32);
    if e.el {
        if let Some(c) = t_corr {
            let edits: Vec<(u32, u32, u32)> = c.edit_runs().map(|(b, d, l)| (b, d, l)).collect();
            if let Some((ts, te, qs, qe)) =
                adjust_entry(&edits, old_len(tl, &edits), tl, e.rev, e.ts, e.te, e.qs, e.qe)
            {
                e.ts = ts;
                e.te = te;
                e.qs = qs;
                e.qe = qe;
                ok = true;
            }
        } else {
            ok = true;
        }
    }
    // clamp
    let mut qs = e.qs.min(ql);
    let mut qe = e.qe.min(ql);
    let mut ts = e.ts.min(tl);
    let mut te = e.te.min(tl);
    if qe <= qs || te <= ts || qe - qs != te - ts {
        ok = false;
    }
    // end-anchor (the C's qs/ts left-collapse and qr/tr right extension)
    if qs <= ts {
        ts -= qs;
        qs = 0;
    } else {
        qs -= ts;
        ts = 0;
    }
    let (qr, tr) = (ql - qe, tl - te);
    if qr <= tr {
        qe = ql;
        te += qr;
    } else {
        te = tl;
        qe += tr;
    }
    e.qs = qs;
    e.qe = qe;
    e.ts = ts;
    e.te = te;
    e.el = e.el && ok;
    if e.el && qe > qs && qe - qs == te - ts {
        e.el = seq_eq(qseq, qs, tseq, ts, te - ts, entry.rev);
    }
    Verified { entry: e, exact: e.el }
}

/// memcmp of `qseq[qs..qs+l)` with the target slice `tseq[ts..ts+l)`
/// (alignment frame; rev = reverse-complemented), allocation-free.
fn seq_eq(qseq: &[u8], qs: u32, tseq: &[u8], ts: u32, l: u32, rev: bool) -> bool {
    let (qs, ts, l) = (qs as usize, ts as usize, l as usize);
    if !rev {
        return qseq[qs..qs + l] == tseq[ts..ts + l];
    }
    let tlen = tseq.len();
    let q = &qseq[qs..qs + l];
    // alignment-frame [ts, ts+l) = RC of fwd[tlen-ts-l, tlen-ts)
    let f0 = tlen - ts - l;
    for (k, &qb) in q.iter().enumerate() {
        let tb = tseq[f0 + l - 1 - k];
        if qb != crate::overlap::comp_base(tb) {
            return false;
        }
    }
    true
}

// ---------------------------------------------------------------------------
// Finished-read coverage gate (gen_hap_dc_cov)
// ---------------------------------------------------------------------------

/// C `WINDOW_HC_FAST` (Hash_Table.h:15).
pub const WINDOW_HC_FAST: u32 = 512;

/// Depth-swept coverage of verified intervals, C `cal_cov_re`: `iv` is the
/// sorted (start<<32|end, depth) pairs produced by the sweep below.
fn cal_cov(iv: &[(u64, i64)], k: &mut usize, s: u32, e: u32) -> u64 {
    let mut tot = 0u64;
    // rewind over intervals that END after this window starts (C: `while
    // (*k > 0 && ((uint32_t)a[*k]) > s) *k -= 2;` — the low word is the end)
    while *k > 0 && (iv[*k - 1].0 as u32) > s {
        *k -= 1;
    }
    while *k < iv.len() && ((iv[*k].0 >> 32) as u32) < e {
        let (ws, we) = ((iv[*k].0 >> 32) as u32, iv[*k].0 as u32);
        let cn = iv[*k].1 as u64;
        let (os, oe) = (s.max(ws), e.min(we));
        if oe > os {
            tot += (oe - os) as u64 * cn;
        }
        *k += 1;
    }
    tot
}

/// The finished gate (C `gen_hap_dc_cov` with wl=512, occ_exact=4,
/// occ_exact_rate=0.7): every 512bp window must have the exact-supported
/// coverage dominate (cc0 + self > 0.7 * (cc0 + cc1 + self)), and no stretch
/// may dip below 4 exact intervals. `entries` are the read's verified
/// entries (already rewritten by [`verify_entry`]).
pub fn read_finished(entries: &[PafEntry], qlen: u32) -> bool {
    // exact / non-exact interval boundaries
    let (mut be, mut ba) = (Vec::new(), Vec::new());
    for e in entries.iter() {
        let v = if e.el { &mut be } else { &mut ba };
        v.push(((e.qs as u64) << 1, 0u8));
        v.push((((e.qe as u64) << 1) | 1, 1u8));
    }
    // sweep exact depth; any stretch below occ_exact - 1 = 3 fails
    be.sort_unstable();
    let mut depth = 0i64;
    let mut st = 0u32;
    let mut be_iv: Vec<(u64, i64)> = Vec::new();
    for &(b, _) in &be {
        let old = depth;
        if b & 1 == 1 {
            depth -= 1;
        } else {
            depth += 1;
        }
        let ed = (b >> 1) as u32;
        if ed > st {
            be_iv.push((((st as u64) << 32) | ed as u64, old));
            if old + 1 < 4 {
                return false;
            }
        }
        st = ed;
    }
    if qlen > st {
        be_iv.push((((st as u64) << 32) | qlen as u64, depth));
        if depth + 1 < 4 {
            return false;
        }
    }
    ba.sort_unstable();
    let mut ba_iv: Vec<(u64, i64)> = Vec::new();
    depth = 0;
    st = 0;
    for &(b, _) in &ba {
        let old = depth;
        if b & 1 == 1 {
            depth -= 1;
        } else {
            depth += 1;
        }
        let ed = (b >> 1) as u32;
        if ed > st {
            ba_iv.push((((st as u64) << 32) | ed as u64, old));
        }
        st = ed;
    }
    if qlen > st {
        ba_iv.push((((st as u64) << 32) | qlen as u64, depth));
    }
    // sliding windows
    let (mut ke, mut ka) = (0usize, 0usize);
    let mut qs = 0u32;
    while qs < qlen {
        let qe = (qs + WINDOW_HC_FAST).min(qlen);
        let cc0 = cal_cov(&be_iv, &mut ke, qs, qe);
        let cc1 = cal_cov(&ba_iv, &mut ka, qs, qe);
        if cc0 == 0 || cc0 <= cc1 {
            return false;
        }
        let c0 = cc0 + (qe - qs) as u64;
        let tot = cc1 + c0;
        if c0 * 10 <= tot * 7 {
            return false;
        }
        qs += WINDOW_HC_FAST;
    }
    true
}

/// Install a verified exact entry as a ready-to-consensus overlap region (C
/// `set_exact_exz` + `push_alnw` on the el path, ecovlp.cpp:4794-4813).
pub fn install_exact(e: &PafEntry) -> OverlapRegion {
    let span = e.qe - e.qs;
    let mut z = OverlapRegion::default();
    z.x_id = u32::MAX; // caller sets
    z.y_id = e.y_id;
    z.y_pos_strand = e.rev;
    z.x_pos_s = e.qs;
    z.x_pos_e = e.qe - 1;
    z.y_pos_s = e.ts;
    z.y_pos_e = e.te - 1;
    z.is_match = 1;
    z.shared_seed = span as i32;
    z.align_length = span;
    z.total_errors = 0;
    z.trace.push(Op::M, span);
    z.windows.push(crate::overlap::Window {
        x_start: e.qs as i32,
        x_end: (e.qe - 1) as i32,
        y_start: e.ts as i32,
        y_end: (e.te - 1) as i32,
        extra_begin: 0,
        extra_end: 0,
        error: 0,
        error_threshold: 0,
        cidx: 0,
        clen: 1,
    });
    z
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edits(v: &[(u32, u32, u32)]) -> Vec<(u32, u32, u32)> {
        v.to_vec()
    }

    #[test]
    fn exact_sub_respects_edits() {
        // old = ACGTACGTACGT; edit: del 2 at 4, ins 1 at 8
        let e = edits(&[(4, 2, 0), (8, 0, 1)]);
        let sub = |r: Option<ExactSub>| r.unwrap();
        assert_eq!(sub(best_exact_sub(&e, 0, 12)), ExactSub { a: 0, b: 4, ns: 0, ne: 4 });
        // old [6,12): longest edit-free old-frame run is [8,12) (the ins at 8
        // sits before it; net offset -2+1 = -1), image new [7,11)
        assert_eq!(sub(best_exact_sub(&e, 6, 12)), ExactSub { a: 8, b: 12, ns: 7, ne: 11 });
        // interval entirely inside a deletion -> empty
        assert_eq!(best_exact_sub(&e, 4, 6), None);
        // the gap [6,8) sits after the deletion: old [6,8) -> new [4,6)
        assert_eq!(sub(best_exact_sub(&e, 6, 8)), ExactSub { a: 6, b: 8, ns: 4, ne: 6 });
    }

    #[test]
    fn adjust_trims_query_in_lockstep() {
        // target old len 10, deletion of 2 at forward [6, 8): new len 8.
        // Forward entry ts/te = [2, 9), qs/qe = [100, 107): exact sub [2, 6)
        // trims 0 left / 3 right on both sides.
        let e = edits(&[(6, 2, 0)]);
        assert_eq!(
            adjust_entry(&e, 10, 8, false, 2, 9, 100, 107),
            Some((2, 6, 100, 104))
        );
        // rev entry [2, 9) in alignment frame = forward [1, 8): exact
        // sub [1, 6); RC trims swap: qs += (8-6) = 2, qe -= (1-1) = 0;
        // ts/te mirrored back in the new frame.
        assert_eq!(
            adjust_entry(&e, 10, 8, true, 2, 9, 100, 107),
            Some((8 - 6, 8 - 1, 102, 107))
        );
    }

    #[test]
    fn flip_mirrors_and_drops_dead_entries() {
        let mut paf = PafState::new(2);
        paf.reads[0] = vec![
            PafEntry { y_id: 1, rev: false, qs: 10, qe: 90, ts: 5, te: 85, el: true },
            PafEntry { y_id: 1, rev: false, qs: 98, qe: 100, ts: 0, te: 2, el: false }, // clamps dead on target side? [0,2) alive; qs 98<100 alive -> kept
            PafEntry { y_id: 1, rev: true, qs: 100, qe: 100, ts: 0, te: 5, el: false }, // empty query side
        ];
        paf.flip(&[100, 85]);
        let e0 = &paf.reads[0][0];
        assert_eq!((e0.qs, e0.qe, e0.ts, e0.te), (10, 90, 0, 80));
        // entry 1: qs/qe [98,100) -> [0,2), ts/te [0,2) -> [83,85): alive
        let e1 = &paf.reads[0][1];
        assert_eq!((e1.qs, e1.qe, e1.ts, e1.te), (0, 2, 83, 85));
        assert_eq!(paf.reads[0].len(), 2);
        assert!(paf.prev_corr.iter().all(|c| c.is_none()));
    }

    #[test]
    fn seq_eq_handles_rev() {
        let q = b"ACGTT".to_vec();
        let t = b"AACGT".to_vec();
        // alignment frame [0, 5) of the RC target is the whole query
        assert!(seq_eq(&q, 0, &t, 0, 5, true));
        // alignment frame [1, 5) = query [1, 5)
        assert!(seq_eq(&q, 1, &t, 1, 4, true));
        assert!(!seq_eq(&q, 0, &t, 0, 4, false));
    }

    #[test]
    fn finished_gate_requires_four_fold_exact_coverage() {
        // 4 exact entries covering the whole 1024bp read -> finished
        let mk = |qs: u32, qe: u32| PafEntry { y_id: 1, rev: false, qs, qe, ts: qs, te: qe, el: true };
        let mut es = vec![mk(0, 1024), mk(0, 1024), mk(0, 1024), mk(0, 1024)];
        assert!(read_finished(&es, 1024));
        // two -> 2 + self = 3 < occ_exact 4, the depth sweep fails
        es.pop();
        es.pop();
        assert!(!read_finished(&es, 1024));
        // three + self = 4 is exactly occ_exact: still finished
        es.push(mk(0, 1024));
        assert!(read_finished(&es, 1024));
        // four exact but one window dominated by non-exact intervals
        let mut es = vec![mk(0, 1024); 4];
        for i in 0..4 {
            es.push(PafEntry {
                y_id: 2 + i,
                rev: false,
                qs: 0,
                qe: 1024,
                ts: 0,
                te: 1024,
                el: false,
            });
        }
        // cc0 == cc1 in window 0 -> not finished
        assert!(!read_finished(&es, 1024));
    }
}

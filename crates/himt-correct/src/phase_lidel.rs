//! hifiasm `rphase_lidel` (Correct.cpp:20155-20190): the ONT large-indel
//! phase pass that runs after the SNP demotion.
//!
//! It collects clusters of >=16 error bases from the realigned windows,
//! groups clusters that describe the same indel locus across distinct target
//! reads (`rphase_lidel_cc`), calls one SV allele per cluster with a majority
//! vote (`rcall_lidel_variant` / `push_idel_info`), and demotes overlaps that
//! carry a supported SV allele (`generate_haplotypes_sv`).
//!
//! Ported from the ONT call (`ecovlp.cpp:3301`: `hpc_len=12, hpc_rr=2`,
//! `min_err=16`). The C reuses `ul_ov_t` for both SV alleles and window
//! cursors; this port keeps them as separate vectors.

use crate::consensus::fetch_target_slice;
use crate::overlap::{is_unaligned_win, OverlapRegion};
use crate::phase::{PhaseEv, SnpStat};
use crate::trace::Op;

/// `HIMT_LINDEL_DBG` cached once (the C-port rule from DD-29: no per-read
/// environment walks).
fn lindel_dbg() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var_os("HIMT_LINDEL_DBG").is_some())
}

const MIN_ERR: i64 = 16;
const EXD_ERR_BD: i64 = 32;
const HPC_FLK: i64 = 12;
const HPC_RR_LINDEL: i64 = 2;
const HPC_CUTOFF: i64 = 6;
const HPC_RATE: f64 = 0.51;
/// `len_st=0.500001, len_w=3, err_dif=0.25, c_sz=3` (Correct.cpp:20184).
const LEN_ST: f64 = 0.500001;
const LEN_W: i64 = 3;
const ERR_DIF: f64 = 0.25;
const C_SZ: u32 = 3;
/// `push_idel_info` cut (Correct.cpp:20142): `hom_cov/polyploidy*0.333333`,
/// floored at 5.
const IDEL_CC: i64 = 5;

/// One SV candidate (hifiasm `ul_ov_t` in this path). `ts/te` become the
/// cluster range, `tn` the overlap id.
#[derive(Clone, Copy, Default)]
struct SvCand {
    qs: i64,
    qe: i64,
    ts: i64,
    te: i64,
    tn: u32,
    qn: i64,
    el: u8,
    sec: u32,
}

/// A window cursor (hifiasm reuses `ul_ov_t` fields).
#[derive(Clone, Copy)]
struct SvWin {
    ovlp: u32,
    wid: u32,
    xoff: i64,
    xend: i64,
    yoff: i64,
    ylen: i64,
    coff: i64,
    bd: i64,
}

/// hifiasm `hpc_mask_ff_region` (Correct.cpp:10454-10509).
fn hpc_mask_ff_region(
    sa: &[u8],
    s0: i64,
    e0: i64,
    flk: i64,
    rr: i64,
    cutoff: i64,
    rate: f64,
) -> bool {
    let sn = sa.len() as i64;
    if s0 > sn || e0 > sn || e0 < s0 {
        return false;
    }
    let s = (s0 - flk).max(0);
    let e = (e0 + flk).min(sn);
    let at = |k: i64| sa[k as usize];
    let p = if e0 > s0 { e0 - 1 } else { e0 };

    for r in 1..=rr {
        let rc = r * cutoff.max(rr);

        // including p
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
            let os = zs.max(s0);
            let oe = ze.min(e0);
            let ovlp = (oe - os).max(0);
            if e0 > s0 {
                if ovlp > 0 && ovlp as f64 >= (e0 - s0) as f64 * rate {
                    return true;
                }
            } else if zs <= s0 && ze >= e0 {
                return true;
            }
        }

        // not including p
        if e0 <= s0 {
            let mut k = e0 + r + 1;
            while k < e && (k - r) >= s && at(k) == at(k - r) {
                k += 1;
            }
            let zs = (e0 + 1).max(s);
            let ze = k.min(e);
            if (ze - zs) > r && (ze - zs) >= rc {
                return true;
            }
        }

        // including p (left anchor)
        let mut k = s0 - r;
        while k >= s && (k + r) < e && at(k) == at(k + r) {
            k -= 1;
        }
        let zs = (k + 1).max(s);
        let mut k = s0 + 1;
        while k < e && (k - r) >= s && at(k) == at(k - r) {
            k += 1;
        }
        let ze = k.min(e);
        if (ze - zs) > r && (ze - zs) >= rc {
            let os = zs.max(s0);
            let oe = ze.min(e0);
            let ovlp = (oe - os).max(0);
            if e0 > s0 {
                if ovlp > 0 && ovlp as f64 >= (e0 - s0) as f64 * rate {
                    return true;
                }
            } else if zs <= s0 && ze >= e0 {
                return true;
            }
        }

        // not including p (left anchor)
        if e0 <= s0 {
            let mut k = s0 - r - 1;
            while k >= s && (k + r) < e && at(k) == at(k + r) {
                k -= 1;
            }
            let zs = (k + 1).max(s);
            let ze = s0.min(e);
            if (ze - zs) > r && (ze - zs) >= rc {
                return true;
            }
        }
    }
    false
}

#[inline]
fn op_code(op: Op) -> i64 {
    match op {
        Op::M => 0,
        Op::S => 1,
        Op::I => 2,
        Op::D => 3,
    }
}

/// `extract_sub_err` (Correct.cpp:18674): reference-allele support at one SV
/// site. Returns the error count when the overlap's error in `[s,e)` is at
/// most the scaled threshold, else -1.
fn extract_sub_err(
    z: &OverlapRegion,
    runs: &[crate::trace::Run],
    cur: &mut SvWin,
    s: i64,
    e: i64,
    os0: i64,
    oe0: i64,
    err0: i64,
) -> i64 {
    let cn = runs.len() as i64;
    let w = &z.windows[cur.wid as usize];
    let (mut s, mut e) = (s, e);
    let s0 = w.x_start as i64 + cur.bd;
    let e0 = w.x_end as i64 + 1 - cur.bd;
    if s < s0 {
        s = s0;
    }
    if e > e0 {
        e = e0;
    }
    if s >= e {
        return -1;
    }
    let (mut xk, mut yk, mut ck) = (cur.xoff, cur.yoff, cur.coff);
    if ck < 0 || ck > cn {
        ck = 0;
        xk = w.x_start as i64;
        yk = w.y_start as i64;
    }
    while ck > 0 && xk >= s {
        ck -= 1;
        let r = runs[ck as usize];
        if op_code(r.op) != 2 {
            xk -= r.len as i64;
        }
        if op_code(r.op) != 3 {
            yk -= r.len as i64;
        }
    }

    let mut l = [0i64; 2];
    while ck < cn && xk < e {
        let ws = xk;
        let r = runs[ck as usize];
        let op = op_code(r.op);
        let ol = r.len as i64;
        if op != 2 {
            xk += ol;
        }
        if op != 3 {
            yk += ol;
        }
        ck += 1;
        let we = xk;
        let os = s.max(ws);
        let oe = e.min(we);
        let ovlp = (oe - os).max(0);
        let mut t = false;
        if op == 2 && ws == we && ws >= s && ws <= e {
            t = true;
        }
        if ovlp > 0 {
            t = true;
        }
        if !t {
            continue;
        }
        if op != 2 {
            l[usize::from(op != 0)] += ovlp;
        } else {
            l[1] += ol;
        }
    }

    while ck < cn && xk <= e {
        let ws = xk;
        let r = runs[ck as usize];
        if op_code(r.op) != 2 {
            break;
        }
        let mut ol = r.len as i64;
        ck += 1;
        while ck < cn && op_code(runs[ck as usize].op) == 2 {
            ol += runs[ck as usize].len as i64;
            ck += 1;
        }
        yk += ol;
        if ws >= s && ws <= e {
            l[1] += ol;
        }
    }

    cur.xoff = xk;
    cur.yoff = yk;
    cur.coff = ck;
    cur.ylen = 0;

    let mut err = err0;
    if (oe0 - os0) < (e - s) {
        err = ((oe0 - os0) as f64 / (e - s) as f64 * err0 as f64) as i64;
    }
    err = (err as f64 * 0.2) as i64;
    if l[1] <= err { l[1] } else { -1 }
}

/// `iter_sub_cigar_sv` (Correct.cpp:18758). With `tstr == None` it only
/// computes the error count and the target extent; with a target slice it
/// also classifies repeat-dominated clusters (`el`) and widens small ones.
fn iter_sub_cigar_sv(
    runs: &[crate::trace::Run],
    zid: u32,
    cp: &mut SvCand,
    cur: &mut SvWin,
    qstr: &[u8],
    ql: i64,
    tstr: Option<&[u8]>,
    ts: i64,
    hpc_len: i64,
    hpc_rr: i64,
    exd_err_bd: i64,
) -> (i64, i64, i64) {
    let cn = runs.len() as i64;
    let (mut xk, mut yk, mut ck) = (cur.xoff, cur.yoff, cur.coff);
    let (s, e) = (cp.qs, cp.qe);

    while ck > 0 && xk >= s {
        ck -= 1;
        let r = runs[ck as usize];
        if op_code(r.op) != 2 {
            xk -= r.len as i64;
        }
        if op_code(r.op) != 3 {
            yk -= r.len as i64;
        }
    }

    let mut err = 0i64;
    let mut herr = 0i64;
    let (mut ex0, mut ex1, mut ey0, mut ey1) = (-1i64, -1i64, -1i64, -1i64);

    while ck < cn && xk < e {
        let wx0 = xk;
        let wy0 = yk;
        let r = runs[ck as usize];
        let op = op_code(r.op);
        let cl = r.len as i64;
        if op != 2 {
            xk += cl;
        }
        if op != 3 {
            yk += cl;
        }
        ck += 1;
        let (wx1, wy1) = (xk, yk);
        if op == 0 {
            continue;
        }
        if wx0 >= s && wx1 <= e {
            if ex0 < 0 {
                ex0 = wx0;
            }
            if ey0 < 0 {
                ey0 = wy0;
            }
            ex1 = wx1;
            ey1 = wy1;
            err += cl;
            if hpc_len > 0
                && let Some(t) = tstr
            {
                if hpc_mask_ff_region(qstr, wx0, wx1, hpc_len, hpc_rr, HPC_CUTOFF, HPC_RATE)
                    || hpc_mask_ff_region(t, wy0 - ts, wy1 - ts, hpc_len, hpc_rr, HPC_CUTOFF, HPC_RATE)
                {
                    herr += cl;
                }
            }
        }
    }

    while ck < cn && xk <= e {
        let wx0 = xk;
        let wy0 = yk;
        let r = runs[ck as usize];
        if op_code(r.op) != 2 {
            break;
        }
        let cl = r.len as i64;
        yk += cl;
        ck += 1;
        let (wx1, wy1) = (xk, yk);
        if wx0 >= s && wx1 <= e {
            if ex0 < 0 {
                ex0 = wx0;
            }
            if ey0 < 0 {
                ey0 = wy0;
            }
            ex1 = wx1;
            ey1 = wy1;
            err += cl;
            if hpc_len > 0
                && let Some(t) = tstr
                && (hpc_mask_ff_region(qstr, wx0, wx1, hpc_len, hpc_rr, HPC_CUTOFF, HPC_RATE)
                    || hpc_mask_ff_region(t, wy0 - ts, wy1 - ts, hpc_len, hpc_rr, HPC_CUTOFF, HPC_RATE))
            {
                herr += cl;
            }
        }
    }

    cur.xoff = xk;
    cur.yoff = yk;
    cur.coff = ck;
    cur.ylen = 0;

    if hpc_len > 0 {
        cp.qs = s;
        cp.qe = e;
        cp.ts = ex0;
        cp.te = ex1;
        cp.tn = zid;
        cp.qn = err;
        cp.el = if herr > 0 && herr as f64 > err as f64 * 0.66 { 0 } else { 1 };
        if err <= exd_err_bd {
            let mid = (s + e) / 2;
            let lo = (mid - exd_err_bd).max(0);
            let hi = (mid + exd_err_bd).min(ql);
            if lo < cp.qs {
                cp.qs = lo;
            }
            if hi > cp.qe {
                cp.qe = hi;
            }
        }
    }
    let _ = ex1;
    (err, ey0, ey1)
}

/// `extract_sub_cigar_sv` (Correct.cpp:18839): collect merged error clusters
/// from one window and turn the survivor into an SV candidate.
#[allow(clippy::too_many_arguments)]
fn extract_sub_cigar_sv(
    z: &OverlapRegion,
    zid: u32,
    wk: usize,
    qstr: &[u8],
    ql: i64,
    fetch: &mut dyn FnMut(u32, &mut Vec<u8>),
    tbuf: &mut Vec<u8>,
    out: &mut Vec<SvCand>,
    hpc_len: i64,
    hpc_rr: i64,
    lens: &[u32],
) {
    let w = &z.windows[wk];
    if w.clen == 0 {
        return;
    }
    let runs = &z.trace.runs[w.cidx as usize..(w.cidx + w.clen) as usize];
    let cn = runs.len();
    let tl = lens[z.y_id as usize] as i64;
    let (mut xk, mut yk) = (w.x_start as i64, w.y_start as i64);

    let mut intervals: Vec<(i64, i64, i64, i64)> = Vec::new();
    let (mut ex0, mut ex1, mut ey0, mut ey1) = (-1i64, -1i64, -1i64, -1i64);
    let mut ck = 0usize;
    while ck < cn {
        let wx0 = xk;
        let wy0 = yk;
        let op0 = op_code(runs[ck].op);
        let cl = runs[ck].len as i64;
        if op0 != 2 {
            xk += cl;
        }
        if op0 != 3 {
            yk += cl;
        }
        let mut el0 = cl;
        ck += 1;
        while ck < cn && (op_code(runs[ck].op) != 0) == (op0 != 0) {
            let op = op_code(runs[ck].op);
            let cl = runs[ck].len as i64;
            if op != 2 {
                xk += cl;
            }
            if op != 3 {
                yk += cl;
            }
            el0 += cl;
            ck += 1;
        }
        let (wx1, wy1) = (xk, yk);
        if op0 == 0 {
            continue;
        }

        let ox0 = (wx0 - el0).max(0);
        let ox1 = (wx1 + el0).min(ql);
        let oy0 = (wy0 - el0).max(0);
        let oy1 = (wy1 + el0).min(tl);

        let merge = ex0 >= 0
            && ex1 >= 0
            && ey0 >= 0
            && ey1 >= 0
            && ox0.max(ex0) < ox1.min(ex1)
            && oy0.max(ey0) < oy1.min(ey1);
        if merge {
            ex0 = ex0.min(ox0);
            ex1 = ex1.max(ox1);
            ey0 = ey0.min(oy0);
            ey1 = ey1.max(oy1);
        } else {
            if ex0 >= 0 && ex1 >= 0 && ey0 >= 0 && ey1 >= 0 {
                intervals.push((ex0, ex1, ey0, ey1));
            }
            ex0 = ox0;
            ex1 = ox1;
            ey0 = oy0;
            ey1 = oy1;
        }
    }
    if ex0 >= 0 && ex1 >= 0 && ey0 >= 0 && ey1 >= 0 {
        intervals.push((ex0, ex1, ey0, ey1));
    }
    if intervals.is_empty() {
        return;
    }

    intervals.sort_by_key(|v| v.0);
    let mut merged: Vec<(i64, i64, i64, i64)> = Vec::with_capacity(intervals.len());
    for (qs, qe, ts, te) in intervals {
        if let Some(last) = merged.last_mut()
            && qs < last.1
        {
            last.1 = last.1.max(qe);
            last.2 = last.2.min(ts);
            last.3 = last.3.max(te);
            continue;
        }
        merged.push((qs, qe, ts, te));
    }
    merged.retain(|v| !(v.1 - v.0 < MIN_ERR && v.3 - v.2 < MIN_ERR));
    if merged.is_empty() {
        return;
    }

    let mut ck = 0i64;
    let (mut xk, mut yk) = (w.x_start as i64, w.y_start as i64);
    for (qs, qe, _ts, _te) in merged {
        let mut cp = SvCand { qs, qe, ts: -1, te: -1, tn: zid, qn: 0, el: 0, sec: 0 };
        let mut cur = SvWin {
            ovlp: 0,
            wid: wk as u32,
            xoff: xk,
            xend: w.x_end as i64,
            yoff: yk,
            ylen: 0,
            coff: ck,
            bd: 0,
        };
        let (err, m_ey0, m_ey1) =
            iter_sub_cigar_sv(runs, zid, &mut cp, &mut cur, qstr, ql, None, -1, -1, -1, -1);
        ck = cur.coff;
        xk = cur.xoff;
        yk = cur.yoff;
        if err < MIN_ERR {
            continue;
        }

        let mut ey0 = (m_ey0 - hpc_len).max(0);
        let mut ey1 = (m_ey1 + hpc_len).min(tl);
        let t = fetch_target_slice(fetch, tbuf, z.y_id, z.y_pos_strand, ey0 as usize, ey1 as usize);
        let (_, n0, n1) = iter_sub_cigar_sv(
            runs, zid, &mut cp, &mut cur, qstr, ql, Some(&t), ey0, hpc_len, hpc_rr, EXD_ERR_BD,
        );
        ck = cur.coff;
        xk = cur.xoff;
        yk = cur.yoff;
        ey0 = n0;
        ey1 = n1;
        let _ = (ey0, ey1);
        if cp.ts < 0 || cp.te < 0 {
            continue;
        }
        out.push(cp);
    }
}

/// `cal_lindel_dd` (Correct.cpp:19740).
fn cal_lindel_dd(a: &SvCand, b: &SvCand) -> f64 {
    if a.tn == b.tn {
        return -1.0;
    }
    let os = a.qs.max(b.qs);
    let oe = a.qe.min(b.qe);
    if oe <= os + LEN_W {
        return -1.0;
    }
    let ol = oe - os;
    if (ol as f64) < (a.qe - a.qs) as f64 * LEN_ST
        && (ol as f64) < (b.qe - b.qs) as f64 * LEN_ST
    {
        return -1.0;
    }
    let (ea, eb) = (a.qn, b.qn);
    let ed = (ea - eb).abs();
    if ed as f64 > ea as f64 * ERR_DIF || ed as f64 > eb as f64 * ERR_DIF {
        return -1.0;
    }
    ((ea - ed + eb - ed) as f64 / (ea + eb) as f64)
        + (2 * ol) as f64 / ((a.qe - a.qs + b.qe - b.qs) as f64)
}

fn cal_lindel_ok(a: &SvCand, b: &SvCand) -> bool {
    cal_lindel_dd(a, b) >= 0.0
}

/// `rphase_lidel_cc` (Correct.cpp:19796): greedy read-disjoint clustering.
fn rphase_lidel_cc(a: &mut [SvCand]) -> i64 {
    let an = a.len();
    for k in 0..an {
        let lim = (a[k].qe - a[k].qs) as f64 * LEN_ST;
        let min_len = if lim < LEN_W as f64 { LEN_W } else { lim as i64 };
        if a[k].qe - a[k].qs < min_len {
            continue;
        }
        let mut z = k + 1;
        while z < an && a[z].qs < a[k].qe {
            if cal_lindel_ok(&a[k], &a[z]) {
                a[k].sec += 1;
                a[z].sec += 1;
            }
            z += 1;
        }
    }

    const UNCL: i64 = u32::MAX as i64;
    let mut keep: Vec<SvCand> = Vec::with_capacity(an);
    for c in a.iter_mut() {
        if c.sec == 0 {
            continue;
        }
        c.ts = UNCL;
        c.te = UNCL;
        keep.push(*c);
    }
    let an2 = keep.len();
    for (i, c) in keep.iter().enumerate() {
        a[i] = *c;
    }
    if an2 == 0 {
        return 0;
    }

    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut gni = 0usize;
    for k in 0..an2 {
        if a[k].sec < C_SZ || a[k].ts != UNCL {
            continue;
        }
        let ci = clusters.len() as i64;
        clusters.push(Vec::new());
        a[k].ts = ci;
        clusters[ci as usize].push(k);
        gni += 1;
        let mut stack = vec![k];
        while let Some(v) = stack.pop() {
            let lim = (a[v].qe - a[v].qs) as f64 * LEN_ST;
            let min_len = if lim < LEN_W as f64 { LEN_W } else { lim as i64 };
            if a[v].qe - a[v].qs < min_len {
                continue;
            }
            let mut z = 0usize;
            while z < an2 && a[z].qs < a[v].qe {
                if a[z].sec >= C_SZ
                    && a[z].ts == UNCL
                    && z != v
                    && cal_lindel_ok(&a[v], &a[z])
                    && !clusters[ci as usize].iter().any(|&m| a[m].tn == a[z].tn)
                {
                    a[z].ts = ci;
                    clusters[ci as usize].push(z);
                    gni += 1;
                    stack.push(z);
                }
                z += 1;
            }
        }
    }

    let mut joined = 0i64;
    if gni < an2 {
        for k in 0..an2 {
            if a[k].ts != UNCL {
                continue;
            }
            let lim = (a[k].qe - a[k].qs) as f64 * LEN_ST;
            let min_len = if lim < LEN_W as f64 { LEN_W } else { lim as i64 };
            if a[k].qe - a[k].qs < min_len {
                continue;
            }
            let mut best = -1i64;
            let mut best_sc = -1.0f64;
            let mut z = 0usize;
            while z < an2 && a[z].qs < a[k].qe {
                if a[z].sec >= C_SZ && a[z].ts != UNCL && z != k {
                    let sc = cal_lindel_dd(&a[k], &a[z]);
                    if sc >= 0.0
                        && sc > best_sc
                        && !clusters[a[z].ts as usize]
                            .iter()
                            .any(|&m| a[m].tn == a[k].tn)
                    {
                        best = a[z].ts;
                        best_sc = sc;
                    }
                }
                z += 1;
            }
            if best != -1 {
                a[k].ts = best;
                clusters[best as usize].push(k);
                joined += 1;
            }
        }
    }

    a.sort_by_key(|c| c.ts);
    if gni == an2 {
        an2 as i64
    } else {
        clusters.len() as i64 + joined
    }
}

/// `gen_ov_lidel_variant` (Correct.cpp:19987): index every aligned window of
/// an `is_match == 1` overlap as a reference-allele cursor.
fn gen_ov_lidel_variant(ol: &[OverlapRegion], idx: &mut Vec<usize>, refs: &mut Vec<SvWin>) {
    idx.clear();
    for (k, z) in ol.iter().enumerate() {
        if z.is_match != 1 {
            continue;
        }
        for (i, w) in z.windows.iter().enumerate() {
            if is_unaligned_win(w) {
                continue;
            }
            if w.x_end >= w.x_start {
                refs.push(SvWin {
                    ovlp: k as u32,
                    wid: i as u32,
                    xoff: w.x_start as i64,
                    xend: w.x_end as i64,
                    yoff: w.y_start as i64,
                    ylen: 0,
                    coff: 0,
                    bd: 0,
                });
                idx.push(refs.len() - 1);
            }
        }
    }
    // stable sort by q0, then by q1+1 (the C's second radix pass).
    idx.sort_by_key(|&i| {
        let r = &refs[i];
        (r.xoff, r.xend + 1)
    });
}

/// `extract_sub_err`'s reference-support vote, `push_idel_info`
/// (Correct.cpp:19916).
#[allow(clippy::too_many_arguments)]
fn push_idel_info(
    evs: &mut Vec<PhaseEv>,
    stats: &mut Vec<SnpStat>,
    s: i64,
    e: i64,
    err: i64,
    ol: &[OverlapRegion],
    refs: &mut [SvWin],
    active: &[usize],
    members: &[SvCand],
) {
    let bl0 = evs.len();
    let mut occ0 = 0i64;
    let mut occ2 = 0i64;
    for &ri in active {
        let cur = &mut refs[ri];
        let oid = cur.ovlp;
        let z = &ol[oid as usize];
        if z.is_match != 1 {
            continue;
        }
        let w = &z.windows[cur.wid as usize];
        let q0 = w.x_start as i64 + cur.bd;
        let q1 = w.x_end as i64 + 1 - cur.bd;
        let os = q0.max(s);
        let oe = q1.min(e);
        if oe > os && (oe - os) >= ((e - s) - (oe - os)) {
            let runs = &z.trace.runs[w.cidx as usize..(w.cidx + w.clen) as usize];
            let ec = extract_sub_err(z, runs, cur, s, e, os, oe, err);
            if ec >= 0 {
                occ0 += 1;
                evs.push(PhaseEv {
                    mis_base: 0,
                    overlap_id: oid,
                    site: s as u32,
                    overlap_site: stats.len() as u32,
                    ev_type: 0,
                    cov: ec as u32,
                });
            } else {
                occ2 += 1;
            }
        }
    }

    let an1 = members.len() as i64;
    for m in members {
        evs.push(PhaseEv {
            mis_base: 0,
            overlap_id: m.tn,
            site: s as u32,
            overlap_site: stats.len() as u32,
            ev_type: 1,
            cov: m.qn as u32,
        });
    }
    occ0 += 1;
    let occ1 = an1;
    if lindel_dbg() {
        eprintln!(
            "[lindel-pi] s {} e {} err {} members {} active {} occ0 {} occ1 {} occ2 {}",
            s,
            e,
            err,
            an1,
            active.len(),
            occ0,
            occ1,
            occ2
        );
    }
    if occ0 < IDEL_CC || occ1 < IDEL_CC {
        evs.truncate(bl0);
        return;
    }
    stats.push(SnpStat {
        occ_0: occ0 as u32,
        occ_1: occ1 as u32,
        occ_2: occ2 as u32,
        score: -1,
        site: s as u32,
        overlap_num: 0,
        homopolymer_num: 0,
        non_homopolymer_num: 0,
        is_homopolymer: false,
    });
}

/// `rcall_lidel_variant` (Correct.cpp:20030): one SV allele per cluster,
/// then a sweep over reference windows to vote.
fn rcall_lidel_variant(
    cz: &mut Vec<SvCand>,
    ol: &mut [OverlapRegion],
    evs: &mut Vec<PhaseEv>,
    stats: &mut Vec<SnpStat>,
) -> usize {
    evs.clear();
    stats.clear();
    let sv_n = cz.len();

    // Cluster grouping: cz is sorted by ts after rphase_lidel_cc.
    let mut i = 0usize;
    while i < sv_n {
        let mut k = i + 1;
        while k < sv_n && cz[k].ts == cz[i].ts {
            k += 1;
        }
        let mut nec = [0usize; 2];
        let mut pos: Vec<u64> = Vec::new();
        let mut pmm = u64::MAX;
        let mut pmn = 0usize;
        for zi in i..k {
            nec[cz[zi].el as usize] += 1;
            let p = ((cz[zi].qs as u64) << 32) | cz[zi].qe as u64;
            pos.push(p);
            if pmm == u64::MAX {
                pmm = p;
            }
            if pmm == p {
                pmn += 1;
            }
        }
        if nec[0] < nec[1] {
            let (mut qs, mut qe) = (pmm >> 32, pmm & 0xffff_ffff);
            if pmn == 0 || pmn < pos.len() - pmn {
                pos.sort_unstable();
                let (mut zk, mut zi) = (1usize, 0usize);
                let mut mm = u64::MAX;
                let mut mn = 0usize;
                while zk <= pos.len() {
                    if zk == pos.len() || pos[zi] != pos[zk] {
                        if zk - zi > mn {
                            mn = zk - zi;
                            mm = pos[zi];
                        }
                        zi = zk;
                    }
                    zk += 1;
                }
                qs = mm >> 32;
                qe = mm & 0xffff_ffff;
            }

            let mut qn = 0i64;
            let mut errs: Vec<u64> = Vec::new();
            let mut mm = u64::MAX;
            let mut mn = 0usize;
            for zi in i..k {
                if cz[zi].qs != qs as i64 || cz[zi].qe != qe as i64 {
                    continue;
                }
                errs.push(cz[zi].qn as u64);
                if mm == u64::MAX {
                    mm = cz[zi].qn as u64;
                }
                if mm == cz[zi].qn as u64 {
                    mn += 1;
                }
            }
            if !errs.is_empty() && (mn == 0 || mn < errs.len() - mn) {
                errs.sort_unstable();
                let (mut zk, mut zi) = (1usize, 0usize);
                let mut bm = u64::MAX;
                let mut bn = 0usize;
                while zk <= errs.len() {
                    if zk == errs.len() || errs[zi] != errs[zk] {
                        if zk - zi > bn {
                            bn = zk - zi;
                            bm = errs[zi];
                        }
                        zi = zk;
                    }
                    zk += 1;
                }
                mm = bm;
                let _ = bn;
            }
            if mm != u64::MAX {
                qn = mm as i64;
            }
            cz.push(SvCand {
                qs: qs as i64,
                qe: qe as i64,
                ts: i as i64,
                te: k as i64,
                tn: cz[i].tn,
                qn,
                el: 1,
                sec: 0,
            });
        }
        i = k;
    }

    let svi_n = cz.len() - sv_n;
    if svi_n == 0 {
        return 0;
    }
    // `svi` entries are cz[sv_n..]; the sweep uses them for clusters and a
    // fresh window-cursor list for reference support.
    let mut refs: Vec<SvWin> = Vec::new();
    let mut idx: Vec<usize> = Vec::new();
    gen_ov_lidel_variant(ol, &mut idx, &mut refs);

    cz[sv_n..].sort_by_key(|c| c.qs);
    let mut active: Vec<usize> = Vec::new();
    let mut scan = 0usize;
    for k in 0..svi_n {
        let (s, e) = (cz[sv_n + k].qs, cz[sv_n + k].qe);
        let (i0, k0) = (cz[sv_n + k].ts as usize, cz[sv_n + k].te as usize);
        // label members
        for p in i0..k0 {
            let oid = cz[p].tn as usize;
            if ol[oid].is_match == 1 {
                ol[oid].is_match = 2;
            }
        }
        // drop cursors that end before s
        active.retain(|&ri| refs[ri].xend + 1 - refs[ri].bd > s);
        while scan < idx.len() {
            let ri = idx[scan];
            if refs[ri].xoff + refs[ri].bd >= e {
                break;
            }
            active.push(ri);
            scan += 1;
        }
        let members: Vec<SvCand> = cz[i0..k0].to_vec();
        push_idel_info(
            evs,
            stats,
            s,
            e,
            cz[sv_n + k].qn,
            ol,
            &mut refs,
            &active,
            &members,
        );
        // restore members
        for p in i0..k0 {
            let oid = cz[p].tn as usize;
            if ol[oid].is_match == 2 {
                ol[oid].is_match = 1;
            }
        }
    }
    evs.len()
}

/// `generate_haplotypes_sv` (Correct.cpp:9115): the SV demotion. Same shape
/// as the SNP demotion without `is_st_bs`/`multi_check`; same-type evidence
/// decrements `occ_0` by 1.
fn generate_haplotypes_sv(regions: &mut [OverlapRegion], evs: &mut Vec<PhaseEv>, stats: &mut [SnpStat]) {
    if evs.is_empty() || stats.is_empty() {
        return;
    }
    // 1. drop SNP sites adjacent to another site, remap bucket ids.
    {
        let n = stats.len();
        let mut kept: Vec<SnpStat> = Vec::with_capacity(n);
        let mut id_map = vec![u32::MAX; n];
        let mut l = 0usize;
        while l < n {
            let mut k = l + 1;
            while k < n && stats[k].site == stats[l].site {
                k += 1;
            }
            let adjacent = (l > 0 && stats[l].site == stats[l - 1].site + 1)
                || (k < n && stats[l].site + 1 == stats[k].site);
            if !adjacent {
                let base = kept.len() as u32;
                for t in l..k {
                    id_map[t] = base + (t - l) as u32;
                    kept.push(stats[t]);
                }
            }
            l = k;
        }
        if kept.is_empty() {
            evs.clear();
            return;
        }
        let mut out: Vec<PhaseEv> = Vec::with_capacity(evs.len());
        for ev in evs.iter() {
            let new = id_map.get(ev.overlap_site as usize).copied().unwrap_or(u32::MAX);
            if new != u32::MAX {
                let mut e = *ev;
                e.overlap_site = new;
                out.push(e);
            }
        }
        *evs = out;
    }

    evs.sort_by_key(|e| e.overlap_id);
    let real_allele = |s: &SnpStat| -> bool { !(s.occ_0 < 2 || s.occ_1 < 2 || s.occ_0 < 3 || s.occ_1 < 3) };

    // 2. snp_srt
    let mut snp_srt: Vec<(u32, u32)> = Vec::new();
    let mut l = 0usize;
    while l < evs.len() {
        let mut k = l + 1;
        while k < evs.len() && evs[k].overlap_id == evs[l].overlap_id {
            k += 1;
        }
        let o = evs[l..k]
            .iter()
            .filter(|e| e.is_alt() && real_allele(&stats[e.overlap_site as usize]))
            .count() as u32;
        if o > 0 {
            snp_srt.push((o, l as u32));
        }
        l = k;
    }
    if snp_srt.is_empty() {
        return;
    }
    snp_srt.sort_by_key(|&(o, l)| ((!o).wrapping_add(1), l));

    // 3. pass 1
    for &(_o0, l0) in &snp_srt {
        let l = l0 as usize;
        let oid = evs[l].overlap_id as usize;
        let mut k = l + 1;
        while k < evs.len() && evs[k].overlap_id == evs[l].overlap_id {
            k += 1;
        }
        let o = evs[l..k]
            .iter()
            .filter(|e| e.is_alt() && real_allele(&stats[e.overlap_site as usize]))
            .count();
        if o == 0 {
            continue;
        }
        if regions[oid].is_match == 1 {
            regions[oid].is_match = 2;
        }
        for e in &evs[l..k] {
            if e.is_alt() {
                stats[e.overlap_site as usize].score = 1;
            } else {
                let site = stats[e.overlap_site as usize].site;
                let mut z = e.overlap_site as i64;
                while z >= 0 && stats[z as usize].site == site {
                    stats[z as usize].occ_0 = stats[z as usize].occ_0.saturating_sub(1);
                    z -= 1;
                }
            }
        }
    }

    // 4. pass 2
    for &(_o0, l0) in &snp_srt {
        let l = l0 as usize;
        let oid = evs[l].overlap_id as usize;
        let mut k = l + 1;
        while k < evs.len() && evs[k].overlap_id == evs[l].overlap_id {
            k += 1;
        }
        let o = evs[l..k]
            .iter()
            .filter(|e| {
                e.is_alt()
                    && {
                        let s = &stats[e.overlap_site as usize];
                        s.occ_0 >= 2 && s.occ_1 >= 2 && s.score == 1
                    }
            })
            .count();
        if regions[oid].is_match == 1 && o > 0 {
            regions[oid].is_match = 2;
        }
    }

    // 5. reset
    let mut l = 0usize;
    while l < evs.len() {
        let oid = evs[l].overlap_id as usize;
        let mut k = l + 1;
        while k < evs.len() && evs[k].overlap_id == evs[l].overlap_id {
            k += 1;
        }
        if regions[oid].is_match == 1 {
            for e in &evs[l..k] {
                if e.is_alt() {
                    stats[e.overlap_site as usize].score = -1;
                }
            }
        }
        l = k;
    }

    // 6. final marking
    let mut l = 0usize;
    while l < evs.len() {
        let oid = evs[l].overlap_id as usize;
        let mut k = l + 1;
        while k < evs.len() && evs[k].overlap_id == evs[l].overlap_id {
            k += 1;
        }
        if regions[oid].is_match == 1 {
            for e in &evs[l..k] {
                let s = &stats[e.overlap_site as usize];
                if s.score == 1 && !(s.occ_0 < 2 || s.occ_1 < 2) && e.is_alt() {
                    regions[oid].is_match = 2;
                    break;
                }
            }
        }
        l = k;
    }
}

/// Entry point, `rphase_lidel` (Correct.cpp:20155). Clears the SNP evidence
/// and rebuilds SV evidence; returns the number of overlaps demoted by the SV
/// pass (not used by the caller).
pub(crate) fn rphase_lidel(
    ol: &mut [OverlapRegion],
    qstr: &[u8],
    ql: usize,
    fetch: &mut dyn FnMut(u32, &mut Vec<u8>),
    tbuf: &mut Vec<u8>,
    evs: &mut Vec<PhaseEv>,
    stats: &mut Vec<SnpStat>,
    lens: &[u32],
) -> usize {
    evs.clear();
    stats.clear();

    let mut cz: Vec<SvCand> = Vec::new();
    for (k, z) in ol.iter().enumerate() {
        if z.is_match != 1 {
            continue;
        }
        for (i, w) in z.windows.iter().enumerate() {
            if is_unaligned_win(w) || w.x_end < w.x_start {
                continue;
            }
            extract_sub_cigar_sv(
                z,
                k as u32,
                i,
                qstr,
                ql as i64,
                fetch,
                tbuf,
                &mut cz,
                HPC_FLK,
                HPC_RR_LINDEL,
                lens,
            );
        }
    }
    let dbg = lindel_dbg();
    if dbg {
        let e0 = cz.iter().filter(|c| c.el == 0).count();
        eprintln!("[lindel] cands raw {} el0 {} el1 {}", cz.len(), e0, cz.len() - e0);
    }
    if cz.is_empty() {
        return 0;
    }

    cz.sort_by_key(|c| c.qs);
    let on = rphase_lidel_cc(&mut cz);
    cz.truncate(on.max(0) as usize);
    if dbg {
        eprintln!("[lindel] cands after cc: {}", cz.len());
    }
    if cz.is_empty() {
        return 0;
    }
    let before = ol.iter().filter(|z| z.is_match == 1).count();
    rcall_lidel_variant(&mut cz, ol, evs, stats);
    if dbg {
        eprintln!(
            "[lindel] clusters {} sv sites {} evs {}",
            cz.len(),
            stats.len(),
            evs.len()
        );
    }
    if evs.is_empty() || stats.is_empty() {
        return 0;
    }
    generate_haplotypes_sv(ol, evs, stats);
    let after = ol.iter().filter(|z| z.is_match == 1).count();
    if dbg && before != after {
        eprintln!("[lindel] demoted {} overlaps", before - after);
    }
    before.saturating_sub(after)
}

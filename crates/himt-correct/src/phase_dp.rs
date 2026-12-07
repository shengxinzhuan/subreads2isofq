//! hifiasm `gen_rphase_dp` (Correct.cpp:9648-9910): ONT DP phasing.
//!
//! Runs between `push_info` and `generate_haplotypes_naive_HiFi` when the ONT
//! call supplies `dp != NULL` (ecovlp.cpp:3301). It re-filters SNP alleles by
//! quality, materializes gap-filling evidence for overlaps that span accepted
//! sites, runs a longest-compatible-path DP over the alleles, scores each
//! allele from the quality split of its supporters, and drops everything the
//! DP rejected. Only `snp_stat` and the evidence list are mutated; overlap
//! `is_match` is still decided by the demotion pass that follows.
//!
//! The C's `Chain_Data *dp` is scratch memory only (the DP rewrites
//! `score/pre/occ` before reading them), so this port uses local vectors.

use crate::overlap::OverlapRegion;
use crate::phase::{is_st_bs, nt6, PhaseEv, SnpStat};

/// `s_hap_cov` / `infor_cov` defaults (CommandLines.cpp:333-334).
const S_HAP_COV: u32 = 3;
const INFOR_COV: u32 = 3;
/// `hq_cut` (Correct.cpp:9652).
const HQ_CUT: u32 = 2;
/// ONT `is_st_bs` parameters (Correct.cpp:20319).
const ST_RATE: f64 = 0.05;
const ST_MAX: u32 = 2;
/// `hom_cov / polyploidy * 0.7`, floored at 6 (Correct.cpp:9435) with the
/// defaults `hom_cov=20, polyploidy=2` -> 7.
const CC: i64 = 7;

/// `occ_0/occ_1` floors + strand bias, the C's repeated allele test.
fn allele_ok(s: &SnpStat) -> bool {
    !(s.occ_0 < 2 || s.occ_1 < 2)
        && !is_st_bs(s, ST_RATE, ST_MAX)
        && s.occ_0 >= S_HAP_COV
        && s.occ_1 >= INFOR_COV
}

fn site_groups(stats: &[SnpStat]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut l = 0usize;
    while l < stats.len() {
        let mut k = l + 1;
        while k < stats.len() && stats[k].site == stats[l].site {
            k += 1;
        }
        out.push((l, k));
        l = k;
    }
    out
}

/// `comput_sc_rphase` (Correct.cpp:9244): can alleles `ai` and `aj` coexist
/// on one DP path? Requires at least one shared overlap supporting both as
/// reference-like and one supporting both as alt-like.
fn comput_sc(ai: &SnpStat, id: u32, aj: &SnpStat, jd: u32, za: &[PhaseEv]) -> Option<i64> {
    if ai.site == aj.site {
        return None;
    }
    let iz = &za[ai.non_homopolymer_num as usize..ai.homopolymer_num as usize];
    let jz = &za[aj.non_homopolymer_num as usize..aj.homopolymer_num as usize];
    let mut nn = [0i64; 2];
    let mut jk = 0usize;
    for e in iz {
        while jk < jz.len() && jz[jk].overlap_id < e.overlap_id {
            jk += 1;
        }
        if jk >= jz.len() {
            break;
        }
        if jz[jk].overlap_id == e.overlap_id {
            let mut fi = if !e.is_alt() {
                0u8
            } else if e.overlap_site == id {
                1
            } else {
                2
            };
            let mut fj = if !jz[jk].is_alt() {
                0u8
            } else if jz[jk].overlap_site == jd {
                1
            } else {
                2
            };
            if fi == 2 && fj == 2 && e.overlap_site != u32::MAX && jz[jk].overlap_site != u32::MAX {
                fi = 0;
                fj = 0;
            }
            if fi == 2 || fj == 2 {
                return None;
            }
            if fi != fj {
                return None;
            }
            nn[fi as usize] += 1;
        }
    }
    if nn[0] > 0 && nn[1] > 0 { Some(1) } else { None }
}

/// `get_hq_value` (Correct.cpp:9408): split an allele's supporters into
/// low/high quality, reference-like and alt-like. The query base is added as
/// one extra reference observation from its own level.
fn get_hq_value(
    ai: &SnpStat,
    id: u32,
    za: &[PhaseEv],
    qlev: &[u8],
) -> (i64, i64, i64, i64) {
    let z = &za[ai.non_homopolymer_num as usize..ai.homopolymer_num as usize];
    let mut occ0 = [0i64; 2];
    let mut occ1 = [0i64; 2];
    for e in z {
        if e.is_alt() && e.overlap_site != id {
            continue;
        }
        let hi = usize::from(e.bq() > 1);
        if !e.is_alt() {
            occ0[hi] += 1;
        } else {
            occ1[hi] += 1;
        }
    }
    if qlev.get(ai.site as usize).copied().unwrap_or(0) > 1 {
        occ0[1] += 1;
    } else {
        occ0[0] += 1;
    }
    (occ0[0], occ0[1], occ1[0], occ1[1])
}

fn fill_incom(
    last: &mut [u64],
    incom: &mut Vec<(u32, u32)>,
    oid: u32,
    pe: u32,
    idx_sites: &[u32],
) {
    if last[oid as usize] == u64::MAX {
        last[oid as usize] = pe as u64;
        return;
    }
    let ps = last[oid as usize] as u32;
    if let Some(k) = idx_sites.iter().rposition(|&s| s == ps) {
        for &s in &idx_sites[k + 1..] {
            incom.push((oid, s));
        }
    }
    last[oid as usize] = pe as u64;
}

/// Port of `gen_rphase_dp`. `evs` is grouped by site ascending (within a site
/// sorted by overlap id) on entry; both vectors are re-indexed on return.
pub(crate) fn gen_rphase_dp(
    evs: &mut Vec<PhaseEv>,
    stats: &mut Vec<SnpStat>,
    regions: &[OverlapRegion],
    qlev: &[u8],
) {
    if evs.is_empty() || stats.is_empty() {
        return;
    }

    // ---- pass 1: quality filter + coverage recount (Correct.cpp:9657-9765)
    let mut out_evs: Vec<PhaseEv> = Vec::with_capacity(evs.len());
    let mut out_stats: Vec<SnpStat> = Vec::with_capacity(stats.len());
    let mut idx_sites: Vec<u32> = Vec::new();
    let mut last_site: Vec<u64> = vec![u64::MAX; regions.len()];
    let mut incom: Vec<(u32, u32)> = Vec::new();

    let mut ev_i = 0usize;
    for (l, k) in site_groups(stats) {
        let site = stats[l].site;
        while ev_i < evs.len() && evs[ev_i].site < site {
            ev_i += 1;
        }
        let mut i0 = ev_i;
        while i0 < evs.len() && evs[i0].site == site {
            i0 += 1;
        }
        if ev_i == i0 {
            continue;
        }
        let m1 = stats[l..k].iter().filter(|s| allele_ok(s)).count();
        if m1 == 0 {
            continue;
        }

        let mut hq = [0u32; 5];
        let mut hp = [u32::MAX; 4];
        let (mut c0, mut rev_n) = (0u32, 0u32);
        for e in &mut evs[ev_i..i0] {
            e.site = u32::MAX;
            if !e.is_alt() {
                c0 += 1;
                if !regions[e.overlap_id as usize].y_pos_strand {
                    rev_n += 1;
                }
                if e.bq() > 1 || e.wq() > 1 {
                    hq[4] += 1;
                }
            } else {
                let b = nt6(e.mis_base);
                if b < 4 {
                    hp[b] = e.overlap_site;
                    if e.bq() > 1 || e.wq() > 1 {
                        hq[b] += 1;
                    }
                }
            }
        }
        for b in 0..4 {
            if hp[b] != u32::MAX && hq[b] < HQ_CUT {
                stats[hp[b] as usize].occ_1 = 0;
            }
        }
        let (tq, wq) = crate::qual::get_wqual(qlev, site as usize);
        if tq > 1 || wq > 1 {
            hq[4] += 1;
        }
        if hq[4] < HQ_CUT || !hq[..4].iter().any(|&v| v >= HQ_CUT) {
            continue;
        }

        let st_start = out_stats.len();
        let ev_start = out_evs.len();
        for o in l..k {
            if !allele_ok(&stats[o]) {
                continue;
            }
            let new_id = out_stats.len() as u32;
            let mut st = stats[o];
            st.score = -1;
            let mut c1 = 0u32;
            for e in &mut evs[ev_i..i0] {
                if !e.is_alt()
                    || (e.overlap_site == o as u32 && e.site == u32::MAX)
                {
                    e.overlap_site = new_id;
                    e.site = site;
                    if e.is_alt() {
                        c1 += 1;
                    }
                }
            }
            st.occ_0 = c0 + 1;
            st.occ_1 = c1;
            st.overlap_num = rev_n + 1;
            st.non_homopolymer_num = out_evs.len() as u32;
            st.homopolymer_num = 0;
            out_stats.push(st);
        }
        for e in &mut evs[ev_i..i0] {
            if e.site == u32::MAX {
                e.overlap_site = u32::MAX;
                e.site = site;
            }
            fill_incom(&mut last_site, &mut incom, e.overlap_id, e.site, &idx_sites);
            out_evs.push(*e);
        }
        out_evs[ev_start..].sort_by_key(|e| e.overlap_id);
        let hom = out_evs.len() as u32;
        for st in &mut out_stats[st_start..] {
            st.homopolymer_num = hom;
        }
        idx_sites.push(site);
        ev_i = i0;
    }

    *evs = out_evs;
    *stats = out_stats;
    if evs.is_empty() || stats.is_empty() {
        return;
    }

    // ---- pass 2: materialize gap-filling evidence (Correct.cpp:9771-9841)
    if !incom.is_empty() {
        for (oid, site) in incom.drain(..) {
            evs.push(PhaseEv {
                mis_base: 0,
                overlap_id: oid,
                site,
                overlap_site: u32::MAX,
                ev_type: 0,
                cov: 1,
            });
        }
        evs.sort_by_key(|e| e.site);

        let mut i = 0usize;
        for (l, k) in site_groups(stats) {
            let site = stats[l].site;
            while i < evs.len() && evs[i].site < site {
                i += 1;
            }
            let mut i0 = i;
            while i0 < evs.len() && evs[i0].site == site {
                i0 += 1;
            }
            if i == i0 {
                continue;
            }
            let (mut c0, mut rev_n) = (0u32, 0u32);
            let mut m1 = u32::MAX;
            let mut mc = 0u8;
            for e in &evs[i..i0] {
                if !e.is_alt() {
                    c0 += 1;
                    if !regions[e.overlap_id as usize].y_pos_strand {
                        rev_n += 1;
                    }
                    if e.overlap_site != u32::MAX {
                        m1 = e.overlap_site;
                        mc = e.mis_base;
                    }
                }
            }
            if m1 != u32::MAX && mc != 0 {
                for e in &mut evs[i..i0] {
                    if !e.is_alt()
                        && (e.overlap_site == u32::MAX || e.overlap_site == m1)
                    {
                        e.overlap_site = m1;
                        e.mis_base = mc;
                    }
                }
            }
            let sorted = evs[i..i0]
                .windows(2)
                .all(|w| w[0].overlap_id <= w[1].overlap_id);
            if !sorted {
                evs[i..i0].sort_by_key(|e| e.overlap_id);
            }
            for o in l..k {
                let mut c1 = 0u32;
                for e in &evs[i..i0] {
                    if e.is_alt() && e.overlap_site == o as u32 {
                        c1 += 1;
                    }
                }
                stats[o].occ_0 = c0 + 1;
                stats[o].occ_1 = c1;
                stats[o].overlap_num = rev_n + 1;
                stats[o].non_homopolymer_num = i as u32;
                stats[o].homopolymer_num = i0 as u32;
            }
            i = i0;
        }
    }

    // ---- pass 3: DP over alleles (Correct.cpp:9429-9595 + 9848)
    let n = stats.len();
    let mut f = vec![0i64; n];
    let mut pre = vec![-1i64; n];
    let mut vis = vec![false; n];
    let mut plus = 0i64;
    for i in 0..n {
        let mut max_f = 1i64;
        let mut max_j = -1i64;
        for j in (0..i).rev() {
            if let Some(sc) = comput_sc(&stats[i], i as u32, &stats[j], j as u32, evs) {
                let sc = sc + f[j];
                if sc > max_f {
                    max_f = sc;
                    max_j = j as i64;
                }
            }
        }
        f[i] = max_f;
        pre[i] = max_j;
        if f[i] < plus {
            plus = f[i];
        }
    }
    for v in f.iter_mut() {
        *v -= plus;
    }
    let mut order: Vec<u64> = (0..n)
        .map(|i| (((u32::MAX as u64) - f[i] as u64) << 32) | i as u64)
        .collect();
    order.sort_unstable();

    let mut res: Vec<u32> = Vec::with_capacity(n);
    let mut chains: Vec<(usize, usize, u64)> = Vec::new();
    for &key in &order {
        let idx = (key & 0xffff_ffff) as usize;
        let rn0 = res.len();
        let mut k = idx as i64;
        while k >= 0 && !vis[k as usize] {
            res.push(k as u32);
            vis[k as usize] = true;
            k = pre[k as usize];
        }
        if res.len() > rn0 {
            let len = (res.len() - rn0) as u64;
            chains.push((
                rn0,
                res.len(),
                (((u32::MAX as u64) - len) << 32) | rn0 as u64,
            ));
        }
    }
    chains.sort_by_key(|c| c.2);

    for &(rn0, rn_end, _) in &chains {
        let rn = rn_end - rn0;
        let mut krn = rn;
        let mut i = 1;
        while i < rn
            && (stats[res[rn0 + i] as usize].site + 8)
                >= stats[res[rn0 + i - 1] as usize].site
        {
            i += 1;
        }
        if i >= rn {
            krn = 1;
        }

        for j in 0..rn {
            let id = res[rn0 + j] as usize;
            let (b0l, b0h, b1l, b1h) = get_hq_value(&stats[id], id as u32, evs, qlev);
            let ok = if krn > 1 {
                b0h > b0l
                    && b0h >= S_HAP_COV as i64
                    && b1h > b1l
                    && b1h >= INFOR_COV as i64
            } else {
                b0h > b0l
                    && (b0h as f64) > ((b0h + b0l) as f64 * 0.7)
                    && b0h >= S_HAP_COV as i64
                    && b0h >= CC
                    && b1h > b1l
                    && (b1h as f64) > ((b1h + b1l) as f64 * 0.7)
                    && b1h >= INFOR_COV as i64
                    && b1h >= CC
            };
            stats[id].score = if ok { 1 } else { -1 };
        }

        // Contiguous runs share their fate: one rejected allele rejects the
        // whole run (Correct.cpp:9579-9590).
        let mut i = 0usize;
        while i < rn {
            let mut j = i + 1;
            while j < rn
                && (stats[res[rn0 + i] as usize].site as i64
                    - stats[res[rn0 + j] as usize].site as i64)
                    == (j - i) as i64
            {
                j += 1;
            }
            let mut run_score = stats[res[rn0 + i] as usize].score;
            for t in i + 1..j {
                if stats[res[rn0 + t] as usize].score == -1 {
                    run_score = -1;
                }
            }
            if run_score == -1 {
                for t in i..j {
                    stats[res[rn0 + t] as usize].score = -1;
                }
            }
            i = j;
        }
    }

    // ---- pass 4: drop rejected alleles, re-key (Correct.cpp:9850-9907)
    let mut out_evs2: Vec<PhaseEv> = Vec::with_capacity(evs.len());
    let mut out_stats2: Vec<SnpStat> = Vec::with_capacity(stats.len());
    let mut ev_i = 0usize;
    for (l, k) in site_groups(stats) {
        let site = stats[l].site;
        while ev_i < evs.len() && evs[ev_i].site < site {
            ev_i += 1;
        }
        let mut i0 = ev_i;
        while i0 < evs.len() && evs[i0].site == site {
            i0 += 1;
        }
        let m1 = stats[l..k].iter().filter(|s| s.score != -1).count();
        if m1 == 0 || ev_i == i0 {
            continue;
        }

        let st_start = out_stats2.len();
        let ev_start = out_evs2.len();
        let (mut c0, mut rev_n) = (0u32, 0u32);
        for e in &mut evs[ev_i..i0] {
            e.site = u32::MAX;
            if !e.is_alt() {
                c0 += 1;
                if !regions[e.overlap_id as usize].y_pos_strand {
                    rev_n += 1;
                }
            }
        }
        for o in l..k {
            if stats[o].score == -1 {
                continue;
            }
            let new_id = out_stats2.len() as u32;
            let mut st = stats[o];
            st.score = -1;
            let mut c1 = 0u32;
            for e in &mut evs[ev_i..i0] {
                if !e.is_alt()
                    || (e.overlap_site == o as u32 && e.site == u32::MAX)
                {
                    e.overlap_site = new_id;
                    e.site = site;
                    if e.is_alt() {
                        c1 += 1;
                    }
                }
            }
            st.occ_0 = c0 + 1;
            st.occ_1 = c1;
            st.overlap_num = rev_n + 1;
            st.non_homopolymer_num = out_evs2.len() as u32;
            st.homopolymer_num = 0;
            out_stats2.push(st);
        }
        for e in &evs[ev_i..i0] {
            if e.site != u32::MAX {
                out_evs2.push(*e);
            }
        }
        out_evs2[ev_start..].sort_by_key(|e| e.overlap_id);
        let hom = out_evs2.len() as u32;
        for st in &mut out_stats2[st_start..] {
            st.homopolymer_num = hom;
        }
        ev_i = i0;
    }

    *evs = out_evs2;
    *stats = out_stats2;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stat(site: u32, occ_0: u32, occ_1: u32, lo: u32, hi: u32) -> SnpStat {
        SnpStat {
            occ_0,
            occ_1,
            occ_2: occ_0 + occ_1,
            score: -1,
            site,
            overlap_num: occ_0,
            homopolymer_num: hi,
            non_homopolymer_num: lo,
            is_homopolymer: false,
        }
    }

    fn ev(site: u32, oid: u32, osite: u32, alt: bool, bq: u8) -> PhaseEv {
        PhaseEv {
            site,
            overlap_id: oid,
            overlap_site: osite,
            ev_type: if alt { 1 | (bq << 2) } else { bq << 2 },
            cov: 1,
            mis_base: b'C',
        }
    }

    #[test]
    fn comput_sc_requires_both_phases() {
        // Two alleles (sites 10 and 20); each has evidence from overlaps 0
        // and 1, supporting ref and alt respectively.
        let stats = [stat(10, 3, 3, 0, 2), stat(20, 3, 3, 2, 4)];
        let evs = [
            ev(10, 0, 0, false, 3),
            ev(10, 1, 0, true, 3),
            ev(20, 0, 0, false, 3),
            ev(20, 1, 1, true, 3),
        ];
        assert_eq!(comput_sc(&stats[0], 0, &stats[1], 1, &evs), Some(1));
        // Flip overlap 1's allele at site 20 -> conflicting phases.
        let mut bad = evs;
        bad[3].overlap_site = 0;
        assert_eq!(comput_sc(&stats[0], 0, &stats[1], 1, &bad), None);
    }

    #[test]
    fn hq_value_adds_query_base() {
        let stats = [stat(10, 3, 3, 0, 2)];
        let evs = [ev(10, 0, 0, false, 3), ev(10, 1, 0, true, 0)];
        let qlev = [0u8; 20];
        // one high-quality ref supporter, one low-quality alt supporter,
        // query base level 0 -> occ0 = (1,1), occ1 = (1,0)
        assert_eq!(get_hq_value(&stats[0], 0, &evs, &qlev), (1, 1, 1, 0));
    }
}

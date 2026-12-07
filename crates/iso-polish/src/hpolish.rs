//! 同聚物长度抛光（短读投票）：补 k-mer 谱对 ≥k 同聚物原理性失明的短板。
//!
//! 原理：Illumina 短读同聚物长度准确且独立于参考基因组。对共识序列里每个
//! ≥min_run 的同聚物 run，取其左右各 flank bp 非重复侧翼作锚，在 locus 短读池里
//! 找同时含两侧翼的短读，量其间 run 长度并投票；多数长度占比 ≥min_frac 且支持数
//! ≥min_support 且 ≠ 共识长度时，把共识 run 改成短读多数长度，并把修正位置的
//! col_frac/col_depth/col_presence 拉满（短读独立证据），使 consensus_guided 能把
//! read 一并改到正确长度。不接触参考基因组，无循环污染。

use crate::consensus::Consensus;
use rustc_hash::FxHashMap;

#[derive(Debug, Clone, Copy)]
pub struct HpolishParams {
    pub min_run: usize,      // 处理的最小同聚物长度
    pub flank: usize,        // 侧翼锚长度
    pub min_support: u32,    // 短读最小支持数
    pub min_frac: f64,       // 多数长度占比下限
    pub max_sr: usize,       // 每 locus 参与投票的短读上限（防御）
    pub max_mm: usize,       // 侧翼匹配容忍错配数
}

impl Default for HpolishParams {
    fn default() -> Self {
        HpolishParams { min_run: 6, flank: 15, min_support: 3, min_frac: 0.7, max_sr: 400, max_mm: 2 }
    }
}

#[derive(Default, Debug, Clone, Copy)]
pub struct HpolishStats {
    pub runs_seen: u32,      // 检测到的同聚物 run 数
    pub runs_voted: u32,     // 获得有效短读投票的 run 数
    pub runs_corrected: u32, // 被修正的 run 数
    pub bases_changed: u32,  // 净增/删的碱基绝对值合计
    // 失败原因诊断
    pub fail_flank_absent: u32, // 侧翼在短读里找不到（含侧翼错误/覆盖低）
    pub fail_no_span: u32,      // 侧翼在但无短读完整跨过 run
    pub fail_support: u32,      // 跨过但支持数不足
    pub fail_frac: u32,         // 支持够但多数占比不足或长度一致
}

/// 找 seq 中所有长度 ≥min_run 的同聚物 run，返回 (start, len, base)。
fn find_runs(seq: &[u8], min_run: usize) -> Vec<(usize, usize, u8)> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < seq.len() {
        let b = seq[i];
        let mut j = i + 1;
        while j < seq.len() && seq[j] == b {
            j += 1;
        }
        if j - i >= min_run && matches!(b, b'A' | b'C' | b'G' | b'T') {
            out.push((i, j - i, b));
        }
        i = j;
    }
    out
}

fn is_homopolymer(s: &[u8]) -> bool {
    !s.is_empty() && s.iter().all(|&b| b == s[0])
}

/// 短读索引：短种子(8-mer, packed) → [(read_idx, pos)]。侧翼匹配容忍错配：
/// 用侧翼的全部 8-mer 种子找候选短读，再对全侧翼做 ≤max_mm 错配验证——
/// 克服"共识侧翼带错导致 15bp 精确匹配失败"（chr11 实测 88.7% run 因此无投票）。
struct SrIndex<'a> {
    seqs: &'a [Vec<u8>],
    seed_pos: FxHashMap<u64, Vec<(u32, u16)>>,
    seed_k: usize,
}

impl<'a> SrIndex<'a> {
    fn build(seqs: &'a [Vec<u8>], seed_k: usize) -> Self {
        let mut seed_pos: FxHashMap<u64, Vec<(u32, u16)>> = FxHashMap::default();
        for (ri, sr) in seqs.iter().enumerate() {
            if sr.len() < seed_k {
                continue;
            }
            for (x, pos) in himt_seq::kmer::kmers(sr, seed_k) {
                seed_pos.entry(x).or_default().push((ri as u32, pos as u16));
            }
        }
        SrIndex { seqs, seed_pos, seed_k }
    }

    fn pack(s: &[u8]) -> Option<u64> {
        let mut x = 0u64;
        for &b in s {
            x = (x << 2) | himt_seq::kmer::base2bits(b)? as u64;
        }
        Some(x)
    }

    /// 在短读里找 flank 的位置（≤max_mm 错配），返回 (read_idx, flank_start)。
    fn find_flank(&self, flank: &[u8], max_mm: usize) -> Vec<(u32, usize)> {
        let f = flank.len();
        let sk = self.seed_k;
        if f < sk {
            return Vec::new();
        }
        let mut cand: FxHashMap<(u32, usize), ()> = FxHashMap::default();
        for off in 0..=(f - sk) {
            let Some(seed) = Self::pack(&flank[off..off + sk]) else { continue };
            if let Some(locs) = self.seed_pos.get(&seed) {
                for &(ri, spos) in locs {
                    let spos = spos as usize;
                    if spos >= off {
                        cand.insert((ri, spos - off), ());
                    }
                }
            }
        }
        let mut out = Vec::new();
        for (ri, fpos) in cand.into_keys() {
            let sr = &self.seqs[ri as usize];
            if fpos + f > sr.len() {
                continue;
            }
            let mm = sr[fpos..fpos + f]
                .iter()
                .zip(flank)
                .filter(|(a, b)| a != b)
                .count();
            if mm <= max_mm {
                out.push((ri, fpos));
            }
        }
        out
    }
}

fn hamming(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

/// 投票结果（带失败原因）。
enum Vote {
    Ok(usize, u32),       // (多数长度, 支持数)
    FlankAbsent,          // 侧翼在短读里找不到
    NoSpan,               // 侧翼在但无短读跨过 run
    Support(u32),         // 跨过但支持数不足
    FracOrSame,           // 支持够但占比不足或与共识一致
}

/// 对单个 run 做短读投票。
fn vote_run(
    cons_seq: &[u8],
    start: usize,
    len: usize,
    base: u8,
    idx: &SrIndex,
    p: &HpolishParams,
) -> Vote {
    let f = p.flank;
    if start < f || start + len + f > cons_seq.len() {
        return Vote::FlankAbsent;
    }
    let left = &cons_seq[start - f..start];
    let right = &cons_seq[start + len..start + len + f];
    if is_homopolymer(left) || is_homopolymer(right) {
        return Vote::FlankAbsent;
    }
    let candidates = idx.find_flank(left, p.max_mm);
    if candidates.is_empty() {
        return Vote::FlankAbsent;
    }
    let mut lengths: FxHashMap<usize, u32> = FxHashMap::default();
    let mut total = 0u32;
    for (ri, lpos) in candidates {
        let sr = &idx.seqs[ri as usize];
        let mut rp = lpos + f;
        let mut rl = 0usize;
        while rp + rl < sr.len() && sr[rp + rl] == base {
            rl += 1;
        }
        // run 之后右侧翼（同样容忍错配）
        if rp + rl + f <= sr.len() && hamming(&sr[rp + rl..rp + rl + f], right) <= p.max_mm {
            *lengths.entry(rl).or_insert(0) += 1;
            total += 1;
        }
    }
    if total == 0 {
        return Vote::NoSpan;
    }
    if total < p.min_support {
        return Vote::Support(total);
    }
    let (&modal_len, &modal_cnt) = lengths.iter().max_by_key(|(_, c)| *c).unwrap();
    if modal_len != len && modal_cnt as f64 / total as f64 >= p.min_frac {
        Vote::Ok(modal_len, modal_cnt)
    } else {
        Vote::FracOrSame
    }
}

/// 对一条共识做同聚物长度抛光，返回修正后的新 Consensus（seq 与置信数组重建）。
pub fn polish(cons: &Consensus, sr_seqs: &[Vec<u8>], p: &HpolishParams) -> (Consensus, HpolishStats) {
    let mut stats = HpolishStats::default();
    if sr_seqs.is_empty() || cons.seq.len() < p.min_run + 2 * p.flank {
        return (clone_cons(cons), stats);
    }
    let runs = find_runs(&cons.seq, p.min_run);
    stats.runs_seen = runs.len() as u32;
    if runs.is_empty() {
        return (clone_cons(cons), stats);
    }
    let idx = SrIndex::build(&sr_seqs[..sr_seqs.len().min(p.max_sr)], 8);
    // 收集有效修正 (start, len, new_len, support)
    let mut edits: Vec<(usize, usize, usize, u32)> = Vec::new();
    for (start, len, base) in runs {
        match vote_run(&cons.seq, start, len, base, &idx, p) {
            Vote::Ok(new_len, support) => {
                stats.runs_voted += 1;
                edits.push((start, len, new_len, support));
            }
            Vote::FlankAbsent => stats.fail_flank_absent += 1,
            Vote::NoSpan => stats.fail_no_span += 1,
            Vote::Support(_) => stats.fail_support += 1,
            Vote::FracOrSame => stats.fail_frac += 1,
        }
    }
    if edits.is_empty() {
        return (clone_cons(cons), stats);
    }
    // 应用编辑，重建 seq + 置信数组（修正 run 的置信拉满）
    let mut seq = Vec::with_capacity(cons.seq.len() + 16);
    let mut frac = Vec::with_capacity(cons.col_frac.len() + 16);
    let mut dep = Vec::with_capacity(cons.col_depth.len() + 16);
    let mut pres = Vec::with_capacity(cons.col_presence.len() + 16);
    let mut cursor = 0usize;
    for (start, len, new_len, support) in edits {
        for i in cursor..start {
            seq.push(cons.seq[i]);
            frac.push(cons.col_frac[i]);
            dep.push(cons.col_depth[i]);
            pres.push(cons.col_presence[i]);
        }
        let base = cons.seq[start];
        for _ in 0..new_len {
            seq.push(base);
            frac.push(1.0);
            dep.push(support.max(2)); // 满足 consensus_guided 的 depth≥2 门
            pres.push(1.0);
        }
        stats.bases_changed += new_len.abs_diff(len) as u32;
        stats.runs_corrected += 1;
        cursor = start + len;
    }
    for i in cursor..cons.seq.len() {
        seq.push(cons.seq[i]);
        frac.push(cons.col_frac[i]);
        dep.push(cons.col_depth[i]);
        pres.push(cons.col_presence[i]);
    }
    (
        Consensus {
            seq,
            n_reads: cons.n_reads,
            mean_depth: cons.mean_depth,
            col_frac: frac,
            col_depth: dep,
            col_presence: pres,
        },
        stats,
    )
}

fn clone_cons(c: &Consensus) -> Consensus {
    Consensus {
        seq: c.seq.clone(),
        n_reads: c.n_reads,
        mean_depth: c.mean_depth,
        col_frac: c.col_frac.clone(),
        col_depth: c.col_depth.clone(),
        col_presence: c.col_presence.clone(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_cons(seq: Vec<u8>) -> Consensus {
        let n = seq.len();
        Consensus { seq, n_reads: 5, mean_depth: 5.0, col_frac: vec![1.0; n],
                    col_depth: vec![5; n], col_presence: vec![1.0; n] }
    }

    // 非重复侧翼 + poly-A run 的共识：LEFT(20) + A*run + RIGHT(20)
    const LEFT: &[u8] = b"ACGTACGTACGTACGTACGT";
    const RIGHT: &[u8] = b"TGCATGCATGCATGCATGCA";

    fn cons_with_a_run(run: usize) -> Consensus {
        let mut s = LEFT.to_vec();
        s.extend(std::iter::repeat(b'A').take(run));
        s.extend_from_slice(RIGHT);
        mk_cons(s)
    }

    /// 数 seq 在 start 处的连续 A 长度（run 长度）。
    fn a_run_len(seq: &[u8], start: usize) -> usize {
        let mut n = 0;
        while start + n < seq.len() && seq[start + n] == b'A' {
            n += 1;
        }
        n
    }

    fn sr_with_a_run(run: usize) -> Vec<u8> {
        // "GG" + 左15翼 + A*run + 右15翼 + "CC"
        let mut s = b"GG".to_vec();
        s.extend_from_slice(&LEFT[5..20]);
        s.extend(std::iter::repeat(b'A').take(run));
        s.extend_from_slice(&RIGHT[..15]);
        s.extend_from_slice(b"CC");
        s
    }

    #[test]
    fn corrects_homopolymer_length() {
        let cons = cons_with_a_run(8);
        let mut sr: Vec<Vec<u8>> = (0..18).map(|_| sr_with_a_run(10)).collect();
        sr.push(sr_with_a_run(8));
        sr.push(sr_with_a_run(8));
        let (fixed, stats) = polish(&cons, &sr, &HpolishParams::default());
        assert_eq!(a_run_len(&fixed.seq, 20), 10, "stats: {stats:?}");
        assert_eq!(stats.runs_corrected, 1);
        // 修正处置信被拉满
        let run_start = 20;
        assert!(fixed.col_depth[run_start] >= 2 && fixed.col_frac[run_start] >= 0.99);
    }

    #[test]
    fn no_correction_when_consensus_right() {
        let cons = cons_with_a_run(8);
        let sr: Vec<Vec<u8>> = (0..20).map(|_| sr_with_a_run(8)).collect();
        let (fixed, stats) = polish(&cons, &sr, &HpolishParams::default());
        assert_eq!(fixed.seq, cons.seq);
        assert_eq!(stats.runs_corrected, 0);
    }

    #[test]
    fn no_correction_when_support_low() {
        let cons = cons_with_a_run(8);
        let sr: Vec<Vec<u8>> = (0..2).map(|_| sr_with_a_run(10)).collect();
        let (fixed, stats) = polish(&cons, &sr, &HpolishParams::default());
        assert_eq!(fixed.seq, cons.seq);
        assert_eq!(stats.runs_corrected, 0);
    }

    #[test]
    fn shrinks_overlong_run() {
        // 共识 12（过长），短读多数 9 → 缩到 9
        let cons = cons_with_a_run(12);
        let sr: Vec<Vec<u8>> = (0..15).map(|_| sr_with_a_run(9)).collect();
        let (fixed, stats) = polish(&cons, &sr, &HpolishParams::default());
        assert_eq!(a_run_len(&fixed.seq, 20), 9, "stats: {stats:?}");
        assert_eq!(stats.runs_corrected, 1);
    }
}

//! 融合纠错（M3）：每条 read 两段修——① 共识引导主修（组内多数票列改写），
//! ② 本 locus 短读谱 beam-search 兜底（修共识够不着的区域）；旁系护栏贯穿两段：
//! 共识段的改动若引入黑名单 k-mer（且原位 k-mer 不在黑名单）即回退，
//! 谱段的 drivable 判定本身排除黑名单（见 kspec.rs）。

use rustc_hash::FxHashSet;

use crate::consensus::{Consensus, align_to_backbone, normalize_homopolymer_gaps};
use crate::kspec::{CorrectStats, Corrector, Spectrum, pack};
use himt_seq::kmer;

#[derive(Default, Debug, Clone, Copy)]
pub struct FusedStats {
    pub cons_subs: u32,     // 共识引导：替换
    pub cons_ins: u32,      // 共识引导：按共识补上的碱基（read 缺失）
    pub cons_del: u32,      // 共识引导：按共识丢弃的 read 插入碱基
    pub cons_blocked: u32,  // 共识改动被护栏回退的次数
    pub gated: bool,        // 相似度门拦截（read 与组共识分歧过大，判为旁系/错分组，原样保留）
    pub spec: CorrectStats, // 谱兜底段计数
}

pub struct FusedParams {
    pub k: usize,
    pub cons_min_frac: f32,  // 共识列置信下限（严格大于才采纳；平局 0.5 不采纳）
    pub cons_min_depth: u32, // 共识列最少投票 read 数——单投票者列的 frac=1.0 是伪置信
    pub min_identity: f64,   // read 与组共识的比对一致度下限；低于则判旁系/错分组，两段纠错全跳过
    pub max_indel: usize,    // 共识段允许丢弃的 read 插入长度上限（更长视为潜在真变异，不动）
    pub beam: usize,
    pub max_run: usize,
}

/// 共识引导纠错：read 半全局比对到草稿共识，高置信列直接改写成共识等位。
/// 返回新序列；改动登记在 edits（护栏回退用，函数内完成回退）。
pub fn consensus_guided(
    read: &[u8],
    cons: &Consensus,
    blacklist: Option<&FxHashSet<u64>>,
    p: &FusedParams,
    stats: &mut FusedStats,
) -> Vec<u8> {
    if read.is_empty() || cons.seq.is_empty() {
        return read.to_vec();
    }
    let mut aln = align_to_backbone(read, &cons.seq);
    if aln.is_empty() {
        return read.to_vec(); // 分歧过大不可信比对，不动
    }
    normalize_homopolymer_gaps(&mut aln, read, &cons.seq);

    let mut out: Vec<u8> = Vec::with_capacity(read.len());
    // (new_start, new_end, old_start, old_end)：一次改动的双侧坐标
    let mut edits: Vec<(usize, usize, usize, usize)> = Vec::new();
    let mut pending: Vec<u8> = Vec::new(); // read 特有插入（相对共识）
    let mut pending_old_start = 0usize;
    let mut rold = 0usize; // 下一个未处理的 read 坐标

    macro_rules! flush_ins {
        () => {
            if !pending.is_empty() {
                if pending.len() <= p.max_indel {
                    // 丢弃 read 特有插入（同 junction 组内的插入多为 CLR 假插入）
                    edits.push((out.len(), out.len(), pending_old_start, pending_old_start + pending.len()));
                    stats.cons_del += pending.len() as u32;
                } else {
                    out.extend_from_slice(&pending); // 长插入：潜在真变异，保留
                }
                pending.clear();
            }
        };
    }

    for &(rp, bp) in &aln {
        if let Some(rp) = rp {
            if rp > rold {
                // 未比上的 read 前缀（free-end），原样保留
                flush_ins!();
                out.extend_from_slice(&read[rold..rp]);
                rold = rp;
            }
        }
        match (rp, bp) {
            (Some(rp), Some(bp)) => {
                flush_ins!();
                let (rb, cb) = (read[rp], cons.seq[bp]);
                if rb != cb && cons.col_frac[bp] > p.cons_min_frac && cons.col_depth[bp] >= p.cons_min_depth {
                    edits.push((out.len(), out.len() + 1, rp, rp + 1));
                    out.push(cb);
                    stats.cons_subs += 1;
                } else {
                    out.push(rb);
                }
                rold = rp + 1;
            }
            (Some(rp), None) => {
                if pending.is_empty() {
                    pending_old_start = rp;
                }
                pending.push(read[rp]);
                rold = rp + 1;
            }
            (None, Some(bp)) => {
                flush_ins!();
                if cons.col_frac[bp] > p.cons_min_frac
                    && cons.col_presence[bp] > p.cons_min_frac
                    && cons.col_depth[bp] >= p.cons_min_depth
                {
                    edits.push((out.len(), out.len() + 1, rold, rold));
                    out.push(cons.seq[bp]);
                    stats.cons_ins += 1;
                }
                // 低置信（胜负未分或近半数 read 缺此列）：保留 read 的缺失
            }
            (None, None) => {}
        }
    }
    flush_ins!();
    out.extend_from_slice(&read[rold..]); // 未比上的 read 后缀

    if let Some(bl) = blacklist {
        guard_revert(&mut out, &edits, read, bl, p.k, stats);
    }
    out
}

/// 护栏：逐处改动检查其引入的 k-mer；若新 k-mer 在黑名单且旧窗口没有 → 回退该处。
/// 从后往前处理，回退不影响尚未处理改动记录的坐标。
fn guard_revert(
    out: &mut Vec<u8>,
    edits: &[(usize, usize, usize, usize)],
    read: &[u8],
    blacklist: &FxHashSet<u64>,
    k: usize,
    stats: &mut FusedStats,
) {
    for &(ns, ne, os, oe) in edits.iter().rev() {
        if ns > out.len() {
            continue; // 前序回退改变了长度，坐标失效则跳过（保守：不回退）
        }
        let wlo = ns.saturating_sub(k - 1);
        let whi = (ne + k - 1).min(out.len());
        let owlo = os.saturating_sub(k - 1);
        let owhi = (oe + k - 1).min(read.len());
        if whi.saturating_sub(wlo) < k {
            continue; // 窗口不足一个 k-mer（read 末端），不判
        }
        let mut introduces = false;
        for w in out[wlo..whi].windows(k) {
            let Some(x) = pack(w) else { continue };
            let ck = kmer::canonical(x, k);
            if !blacklist.contains(&ck) {
                continue;
            }
            let in_old = read[owlo..owhi]
                .windows(k)
                .any(|ow| pack(ow).is_some_and(|x| kmer::canonical(x, k) == ck));
            if !in_old {
                introduces = true;
                break;
            }
        }
        if introduces {
            out.splice(ns..ne, read[os..oe].iter().copied());
            stats.cons_blocked += 1;
        }
    }
}

/// 组纯度：depth≥3 的列中"竞争列"（col_frac < 0.75，胜负未分）占比。
/// 纯组（单一转录本 + 随机错误）竞争列 ~0%；旁系/变体混杂组在分歧位点
/// 形成稳定的少数派（frac 0.5-0.75）→ 占比高。混杂组的共识是折中序列，
/// 对它纠错会把少数派 read 改写成多数派旁系——整组跳过共识引导。
pub fn contested_fraction(cons: &Consensus) -> f64 {
    let (mut contested, mut total) = (0u64, 0u64);
    for (i, &d) in cons.col_depth.iter().enumerate() {
        if d >= 3 {
            total += 1;
            if cons.col_frac[i] < 0.75 {
                contested += 1;
            }
        }
    }
    if total == 0 { 0.0 } else { contested as f64 / total as f64 }
}

/// read 与共识的比对一致度（比对上的列中 match 占比；free-end 不参与）。
/// 无可信比对时返回 0（视为完全不同）。
pub fn consensus_identity(read: &[u8], cons_seq: &[u8]) -> f64 {
    let aln = align_to_backbone(read, cons_seq);
    if aln.is_empty() {
        return 0.0;
    }
    let (mut m, mut n) = (0u64, 0u64);
    for &(rp, bp) in &aln {
        if let (Some(rp), Some(bp)) = (rp, bp) {
            n += 1;
            if read[rp] == cons_seq[bp] {
                m += 1;
            }
        }
    }
    if n == 0 { 0.0 } else { m as f64 / n as f64 }
}

/// 融合纠错主入口：⓪ 相似度门 → ① 共识引导 → ② 谱兜底。spec 为 None 时只做共识引导。
/// 门：read 与组共识一致度过低（旁系/错分组/嵌合）时原样保留——宁可不修，不可把
/// 少数派 read 改写成多数派旁系的假拷贝（tandem 基因簇是 benchmark 核心维度）。
pub fn correct_read(
    read: &[u8],
    cons: &Consensus,
    spec: Option<&Spectrum>,
    blacklist: Option<&FxHashSet<u64>>,
    p: &FusedParams,
) -> (Vec<u8>, FusedStats) {
    correct_read_p(read, cons, spec, blacklist, p, false)
}

/// skip_consensus=true（混杂组）：只做谱兜底，不做共识引导。
pub fn correct_read_p(
    read: &[u8],
    cons: &Consensus,
    spec: Option<&Spectrum>,
    blacklist: Option<&FxHashSet<u64>>,
    p: &FusedParams,
    skip_consensus: bool,
) -> (Vec<u8>, FusedStats) {
    let mut stats = FusedStats::default();
    if consensus_identity(read, &cons.seq) < p.min_identity {
        stats.gated = true;
        return (read.to_vec(), stats);
    }
    let s1 = if skip_consensus {
        read.to_vec()
    } else {
        consensus_guided(read, cons, blacklist, p, &mut stats)
    };
    let s2 = match spec {
        Some(sp) => {
            let mut cor = Corrector::new(sp);
            cor.beam = p.beam;
            cor.max_run = p.max_run;
            cor.max_indel = p.max_indel;
            let (s2, st) = cor.correct(&s1);
            stats.spec = st;
            s2
        }
        None => s1,
    };
    (s2, stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::consensus::build_consensus;
    use crate::sam::AlnRead;
    use rand::rngs::SmallRng;
    use rand::{Rng, SeedableRng};

    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

    fn random_seq(rng: &mut SmallRng, len: usize) -> Vec<u8> {
        (0..len).map(|_| BASES[rng.random_range(0..4)]).collect()
    }

    fn corrupt(rng: &mut SmallRng, truth: &[u8], rate: f64) -> Vec<u8> {
        corrupt_margin(rng, truth, rate, 0)
    }

    /// 只在 [margin, len-margin) 内掺错（末端留给 free-end 比对，避免端部长度差）。
    fn corrupt_margin(rng: &mut SmallRng, truth: &[u8], rate: f64, margin: usize) -> Vec<u8> {
        let mut out = Vec::with_capacity(truth.len());
        for (i, &b) in truth.iter().enumerate() {
            let r: f64 = rng.random();
            if i >= margin && i < truth.len() - margin {
                if r < rate * 0.7 {
                    let alt: Vec<u8> = BASES.iter().copied().filter(|&x| x != b).collect();
                    out.push(alt[rng.random_range(0..3)]);
                    continue;
                } else if r < rate * 0.85 {
                    out.push(b);
                    out.push(BASES[rng.random_range(0..4)]);
                    continue;
                } else if r < rate {
                    continue;
                }
            }
            out.push(b);
        }
        out
    }

    fn mkread(name: &str, seq: Vec<u8>) -> AlnRead {
        AlnRead { name: name.into(), chrom: "c".into(), strand: '+', start: 1, end: 1,
                  mapq: 60, exons: vec![], junctions: vec![], seq, qual: None }
    }

    fn params() -> FusedParams {
        FusedParams { k: 31, cons_min_frac: 0.5, cons_min_depth: 2, min_identity: 0.8,
                      max_indel: 10, beam: 16, max_run: 1024 }
    }

    #[test]
    fn guided_recovers_truth_exactly() {
        let mut rng = SmallRng::seed_from_u64(21);
        let truth = random_seq(&mut rng, 2000);
        let reads: Vec<AlnRead> = (0..10)
            .map(|i| mkread(&format!("r{i}"), corrupt(&mut rng, &truth, 0.03)))
            .collect();
        let idxs: Vec<usize> = (0..reads.len()).collect();
        let cons = build_consensus(&reads, &idxs);
        assert_eq!(cons.seq, truth);
        // 组内一条带错 read（内部掺错）应被精确修回 truth
        let bad = corrupt_margin(&mut rng, &truth, 0.10, 150);
        let (fixed, st) = correct_read(&bad, &cons, None, None, &params());
        assert_eq!(fixed, truth, "stats: {st:?}");
        assert!(st.cons_subs + st.cons_ins + st.cons_del > 50, "stats: {st:?}");
    }

    #[test]
    fn low_frac_column_left_alone() {
        // 两条 read 在一个位点各执一词 → col_frac=0.5（平局）→ 不许改
        let mut rng = SmallRng::seed_from_u64(5);
        let mut a = random_seq(&mut rng, 500);
        let mut b = a.clone();
        let pos = 250;
        b[pos] = BASES.iter().copied().find(|&x| x != a[pos]).unwrap();
        let reads = vec![mkread("a", a.clone()), mkread("b", b.clone())];
        let cons = build_consensus(&reads, &[0, 1]);
        assert!((cons.col_frac[pos] - 0.5).abs() < 1e-6, "frac={}", cons.col_frac[pos]);
        // 纠正 b：平局列不许被改成 a 的等位
        let (fixed, st) = correct_read(&b, &cons, None, None, &params());
        assert_eq!(fixed[pos], b[pos], "平局列不得改动: {st:?}");
        assert_eq!(st.cons_subs, 0);
    }

    #[test]
    fn guard_reverts_blacklisted_shift() {
        // 共识全 A；read 有一个 C（相对共识的"错误"）。全 A k-mer 在黑名单里
        // （旁系共享），纠正会引入它 → 护栏回退，read 原样保留。
        let cons_seq = vec![b'A'; 200];
        let reads = vec![mkread("x", cons_seq.clone()), mkread("y", cons_seq.clone()),
                         mkread("z", cons_seq.clone())];
        let cons = build_consensus(&reads, &[0, 1, 2]);
        let mut read = cons_seq.clone();
        read[100] = b'C';
        let a_kmer = {
            let mut x = 0u64;
            for _ in 0..31 { x = (x << 2) | 0; } // 全 A
            x
        };
        let mut bl = FxHashSet::default();
        bl.insert(kmer::canonical(a_kmer, 31));
        let (fixed, st) = correct_read(&read, &cons, None, Some(&bl), &params());
        assert_eq!(fixed, read, "改向黑名单等位必须回退: {st:?}");
        assert!(st.cons_blocked > 0, "应有拦截记录: {st:?}");
    }

    #[test]
    fn spectrum_fixes_beyond_consensus() {
        // read 比共识长（3' 端超出），末端错误靠 locus 谱兜底修
        let mut rng = SmallRng::seed_from_u64(33);
        let truth = random_seq(&mut rng, 3000);
        let short: Vec<AlnRead> = (0..4)
            .map(|i| mkread(&format!("s{i}"), corrupt(&mut rng, &truth[..2000], 0.06)))
            .collect();
        let cons = build_consensus(&short, &[0, 1, 2, 3]);
        let mut spec = crate::kspec::Spectrum::new(31, 2);
        let mut i = 0;
        while i + 150 <= truth.len() {
            spec.add_seq(&truth[i..i + 150]);
            i += 5;
        }
        spec.add_seq(&truth[..150]); // 端点补覆盖
        spec.add_seq(&truth[truth.len() - 150..]);
        let target = corrupt(&mut rng, &truth, 0.06);
        let (fixed, st) = correct_read(&target, &cons, Some(&spec), None, &params());
        let same = fixed.iter().zip(&truth).filter(|(x, y)| x == y).count();
        let identity = same as f64 / truth.len() as f64;
        assert!(identity > 0.99, "identity={identity:.4} stats: {st:?}");
    }
}

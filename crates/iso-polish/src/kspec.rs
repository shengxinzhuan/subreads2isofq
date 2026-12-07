//! k-mer 谱纠错核心（M1）：weak-run 检测 + beam-search 锚点路径修复 + 旁系护栏。
//!
//! 谱来自**本 locus 的短读**（调用方负责分配，见 DESIGN.md）：目标序列上 count < solid_min
//! 的 k-mer 视为 weak（含错误或无覆盖）。每个极大 weak run 尝试在左右 solid 锚点之间
//! 用短读谱重建路径（beam search，多数票评分），替换/插入/缺失统一由路径长度差表达。
//! 跨 locus 共享 k-mer 进黑名单（`blacklist`），不可驱动纠错——宁可 unresolved 不可修错。

use himt_seq::kmer::{self, base2bits};
use rustc_hash::{FxHashMap, FxHashSet};

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

#[derive(Default, Debug, Clone, Copy)]
pub struct CorrectStats {
    pub runs: u32,       // 检测到的 weak run 数
    pub repaired: u32,   // 成功修复的 run 数
    pub unresolved: u32, // 未修复（覆盖空洞/缺锚点/路径平局）
    pub subs: u32,       // 修复引入的替换碱基（按位置对比的近似值）
    pub ins: u32,        // 修复引入的插入碱基
    pub del: u32,        // 修复引入的缺失碱基
    pub blocked: u32,    // 护栏拦截的候选扩展次数
}

/// 一个 locus 的短读 k-mer 谱（canonical 计数 + 共享黑名单）。
pub struct Spectrum {
    pub k: usize,
    pub solid_min: u32,
    counts: FxHashMap<u64, u32>,
    shared: std::sync::Arc<FxHashSet<u64>>, // Arc：全局黑名单零拷贝挂到每个 locus 谱上
}

impl Spectrum {
    pub fn new(k: usize, solid_min: u32) -> Self {
        assert!((1..=32).contains(&k), "k 须在 1..=32");
        Spectrum { k, solid_min, counts: FxHashMap::default(),
                   shared: std::sync::Arc::new(FxHashSet::default()) }
    }

    /// 从既有计数表构建（M3：per-locus 短读池直接灌入，免重扫序列）。
    pub fn from_counts(k: usize, solid_min: u32, counts: FxHashMap<u64, u32>) -> Self {
        assert!((1..=32).contains(&k), "k 须在 1..=32");
        Spectrum { k, solid_min, counts, shared: std::sync::Arc::new(FxHashSet::default()) }
    }

    /// 计入一条短读（canonical k-mer 计数）。
    pub fn add_seq(&mut self, seq: &[u8]) {
        for (x, _) in kmer::kmers(seq, self.k) {
            *self.counts.entry(kmer::canonical(x, self.k)).or_insert(0) += 1;
        }
    }

    /// 挂黑名单：这些 k-mer 即使 count 达标也禁止驱动纠错（旁系护栏）。
    pub fn blacklist(&mut self, kmers: impl IntoIterator<Item = u64>) {
        std::sync::Arc::make_mut(&mut self.shared).extend(kmers);
    }

    /// 直接共享一份全局黑名单（M3：零拷贝）。
    pub fn set_blacklist_shared(&mut self, bl: std::sync::Arc<FxHashSet<u64>>) {
        self.shared = bl;
    }

    #[inline]
    pub fn count(&self, x: u64) -> u32 {
        self.counts.get(&x).copied().unwrap_or(0)
    }

    /// 目标 k-mer 是否需要修复（短读覆盖不足或含错误）。黑名单不影响 weak 判定：
    /// 干净但共享的区域不该触发修复尝试。
    #[inline]
    pub fn weak(&self, x: u64) -> bool {
        self.count(x) < self.solid_min
    }

    /// 可否驱动纠错（solid 且未被拉黑）。
    #[inline]
    pub fn drivable(&self, x: u64) -> bool {
        self.count(x) >= self.solid_min && !self.shared.contains(&x)
    }

    /// 护栏是否拦截了该 k-mer（count 达标但被拉黑）。
    #[inline]
    pub fn blocked(&self, x: u64) -> bool {
        self.count(x) >= self.solid_min && self.shared.contains(&x)
    }
}

pub(crate) fn pack(seq: &[u8]) -> Option<u64> {
    let mut x = 0u64;
    for &b in seq {
        x = (x << 2) | base2bits(b)? as u64;
    }
    Some(x)
}

#[derive(Clone)]
struct State {
    kmer: u64,
    ext: Vec<u8>,
    min_count: u32,
    sum_count: u64,
}

/// 路径修复器：在 weak run 两侧锚点间做 beam search。
pub struct Corrector<'a> {
    pub spec: &'a Spectrum,
    pub beam: usize,      // beam 宽度
    pub max_run: usize,   // weak run 最大 k-mer 数（超出视为覆盖空洞，unresolved）
    pub max_indel: usize, // indel 长度 slack
    pub debug: bool,      // 打印未修复原因
}

impl<'a> Corrector<'a> {
    pub fn new(spec: &'a Spectrum) -> Self {
        Corrector { spec, beam: 16, max_run: 1024, max_indel: 10, debug: false }
    }

    pub fn correct(&self, seq: &[u8]) -> (Vec<u8>, CorrectStats) {
        let k = self.spec.k;
        let mut stats = CorrectStats::default();
        let mut s = seq.to_vec();
        if s.len() < k + 2 {
            return (s, stats);
        }
        let mut a = 0usize; // 当前扫描的 k-mer 起点（碱基坐标）
        while a + k <= s.len() {
            let is_weak = pack(&s[a..a + k])
                .is_some_and(|x| self.spec.weak(kmer::canonical(x, k)));
            if !is_weak {
                a += 1;
                continue;
            }
            let mut b = a; // 极大 weak run [a, b]
            while b + 1 + k <= s.len() {
                let next_weak = pack(&s[b + 1..b + 1 + k])
                    .is_some_and(|x| self.spec.weak(kmer::canonical(x, k)));
                if !next_weak {
                    break;
                }
                b += 1;
            }
            stats.runs += 1;
            match self.repair_run(&s, a, b, &mut stats) {
                // 修复后从原处重扫：路径 k-mer 均 drivable，a 处必已变 solid，扫描保证前进
                Some(new_s) => s = new_s,
                None => {
                    stats.unresolved += 1;
                    a = b + 1;
                }
            }
        }
        (s, stats)
    }

    /// 单个 weak run 的锚点间路径重建；成功返回新序列，失败 None。
    fn repair_run(&self, s: &[u8], a: usize, b: usize, stats: &mut CorrectStats) -> Option<Vec<u8>> {
        let k = self.spec.k;
        if b - a + 1 > self.max_run || a == 0 || b + 1 + k > s.len() {
            if self.debug {
                eprintln!("[unresolved] a={a} b={b} run={} 原因=覆盖空洞或缺锚点", b - a + 1);
            }
            return None; // 覆盖空洞或缺锚点
        }
        let left = pack(&s[a - 1..a - 1 + k])?;
        let right = pack(&s[b + 1..b + 1 + k])?;
        let d_target = b + 2 - a; // 等长路径所需扩展数
        let d_min = d_target.saturating_sub(self.max_indel).max(1);
        let d_max = d_target + self.max_indel;
        let mask = (1u64 << (2 * k)) - 1;

        let mut beam = vec![State { kmer: left, ext: Vec::new(), min_count: u32::MAX, sum_count: 0 }];
        let mut hits: Vec<State> = Vec::new(); // 到达右锚的候选路径
        for d in 1..=d_max {
            let mut next: FxHashMap<u64, State> = FxHashMap::default();
            for st in &beam {
                for &base in &BASES {
                    let nk = ((st.kmer << 2) | base2bits(base).unwrap() as u64) & mask;
                    let ck = kmer::canonical(nk, k);
                    if !self.spec.drivable(ck) {
                        if self.spec.blocked(ck) {
                            stats.blocked += 1;
                        }
                        continue;
                    }
                    let c = self.spec.count(ck);
                    let mut ext = st.ext.clone();
                    ext.push(base);
                    let cand = State { kmer: nk, ext, min_count: st.min_count.min(c),
                                       sum_count: st.sum_count + c as u64 };
                    match next.get(&nk) {
                        Some(old) if (old.min_count, old.sum_count) >= (cand.min_count, cand.sum_count) => {}
                        _ => {
                            next.insert(nk, cand);
                        }
                    }
                }
            }
            if next.is_empty() {
                break;
            }
            if d >= d_min {
                if let Some(st) = next.get(&right) {
                    hits.push(st.clone());
                }
            }
            let mut states: Vec<State> = next.into_values().collect();
            states.sort_by(|x, y| (y.min_count, y.sum_count).cmp(&(x.min_count, x.sum_count)));
            states.truncate(self.beam);
            beam = states;
        }
        if hits.is_empty() {
            if self.debug {
                eprintln!("[unresolved] a={a} b={b} run={} d_target={d_target} 原因=路径不可达", b - a + 1);
            }
            return None;
        }
        hits.sort_by(|x, y| (y.min_count, y.sum_count).cmp(&(x.min_count, x.sum_count)));
        if hits.len() > 1
            && (hits[0].min_count, hits[0].sum_count) == (hits[1].min_count, hits[1].sum_count)
            && hits[0].ext != hits[1].ext
        {
            if self.debug {
                eprintln!("[unresolved] a={a} b={b} run={} 原因=路径平局 n_hits={}", b - a + 1, hits.len());
            }
            return None; // 平局 = 模糊，不修
        }
        let st = &hits[0];
        let mut out = Vec::with_capacity(s.len() + st.ext.len() + k);
        out.extend_from_slice(&s[..a + k - 1]);
        out.extend_from_slice(&st.ext);
        out.extend_from_slice(&s[b + 1 + k..]);
        let mid = &s[a + k - 1..b + 1 + k];
        let common = st.ext.len().min(mid.len());
        stats.subs += st.ext[..common].iter().zip(&mid[..common]).filter(|(x, y)| x != y).count() as u32;
        stats.ins += st.ext.len().saturating_sub(mid.len()) as u32;
        stats.del += mid.len().saturating_sub(st.ext.len()) as u32;
        stats.repaired += 1;
        Some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::SmallRng;
    use rand::{Rng, SeedableRng};

    fn random_seq(rng: &mut SmallRng, len: usize) -> Vec<u8> {
        (0..len).map(|_| BASES[rng.random_range(0..4)]).collect()
    }

    /// 从 truth 铺短读（150 bp，无错误），depth 为平均覆盖。
    fn tile(truth: &[u8], read_len: usize, depth: usize) -> Vec<Vec<u8>> {
        let step = (read_len / depth.max(1)).max(1);
        let mut out = Vec::new();
        let mut i = 0;
        while i + read_len <= truth.len() {
            out.push(truth[i..i + read_len].to_vec());
            i += step;
        }
        // 边缘 k-mer 只能被端点 read 覆盖一次，复制端点 read 使覆盖达到 solid_min
        if out.len() >= 2 {
            let first = out[0].clone();
            let last = out.last().unwrap().clone();
            out.push(first);
            out.push(last);
        }
        out
    }

    /// 在 [margin, len-margin) 内掺 8% 替换 + 2% 插入 + 2% 删除。
    fn spike(truth: &[u8], rng: &mut SmallRng, margin: usize, rate: f64) -> Vec<u8> {
        let mut out = Vec::with_capacity(truth.len());
        for (i, &b) in truth.iter().enumerate() {
            if i >= margin && i < truth.len() - margin {
                let r: f64 = rng.random();
                if r < rate * 0.67 {
                    let alt: Vec<u8> = BASES.iter().copied().filter(|&x| x != b).collect();
                    out.push(alt[rng.random_range(0..3)]);
                    continue;
                } else if r < rate * 0.67 + rate * 0.17 {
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

    #[test]
    fn repairs_spike_in_exactly() {
        let mut rng = SmallRng::seed_from_u64(42);
        let truth = random_seq(&mut rng, 6000);
        let mut spec = Spectrum::new(31, 2);
        for r in tile(&truth, 150, 40) {
            spec.add_seq(&r);
        }
        let target = spike(&truth, &mut rng, 100, 0.06);
        let cor = Corrector::new(&spec);
        let (fixed, stats) = cor.correct(&target);
        assert_eq!(fixed, truth, "stats: {stats:?}");
        assert!(stats.repaired > 50, "stats: {stats:?}");
    }

    #[test]
    fn high_error_rate_mostly_repaired() {
        let mut rng = SmallRng::seed_from_u64(43);
        let truth = random_seq(&mut rng, 6000);
        let mut spec = Spectrum::new(31, 2);
        for r in tile(&truth, 150, 40) {
            spec.add_seq(&r);
        }
        let target = spike(&truth, &mut rng, 100, 0.12);
        let mut cor = Corrector::new(&spec);
        cor.max_run = 2048; // 12% 错误下 run 合并常见，放宽上限
        let (fixed, stats) = cor.correct(&target);
        // 内部区域应基本回到 truth（允许个别平局/空洞未修）
        let same = fixed.iter().zip(&truth).filter(|(x, y)| x == y).count();
        let identity = same as f64 / truth.len() as f64;
        assert!(identity > 0.99, "identity={identity:.4} stats: {stats:?}");
        assert!(stats.unresolved <= 3, "stats: {stats:?}");
    }

    #[test]
    fn guard_blocks_paralog_repair() {
        let mut rng = SmallRng::seed_from_u64(7);
        let a_seq = random_seq(&mut rng, 2000);
        let mut b_seq = a_seq.clone();
        let snp = 1000;
        b_seq[snp] = BASES.iter().copied().find(|&x| x != a_seq[snp]).unwrap();
        // A 位点短读池被 B 的 reads 淹没（A 仅 1x、B 40x，solid_min=3 → A 等位 weak）
        let mut spec = Spectrum::new(31, 3);
        for r in tile(&b_seq, 150, 40) {
            spec.add_seq(&r);
        }
        for r in tile(&a_seq, 150, 1) {
            spec.add_seq(&r);
        }
        // 无护栏：A 共识（正确）会被 B 等位"修"掉 → 演示危险
        let cor = Corrector::new(&spec);
        let (fixed, _) = cor.correct(&a_seq);
        assert_eq!(fixed[snp - 15..snp + 16], b_seq[snp - 15..snp + 16],
                   "无护栏时 SNP 区被拉向 B 等位");
        // 挂护栏：B 的 k-mer 全部拉黑 → 不许修 → 原样保留
        let mut spec2 = Spectrum::new(31, 3);
        for r in tile(&b_seq, 150, 40) {
            spec2.add_seq(&r);
        }
        for r in tile(&a_seq, 150, 1) {
            spec2.add_seq(&r);
        }
        spec2.blacklist(kmer::kmers(&b_seq, 31).map(|(x, _)| kmer::canonical(x, 31)).collect::<Vec<_>>());
        let cor2 = Corrector::new(&spec2);
        let (fixed2, stats2) = cor2.correct(&a_seq);
        assert_eq!(fixed2, a_seq, "护栏下不得改动 A 共识");
        assert!(stats2.blocked > 0, "护栏应有拦截记录: {stats2:?}");
    }

    #[test]
    fn low_coverage_leaves_unresolved() {
        let mut rng = SmallRng::seed_from_u64(9);
        let truth = random_seq(&mut rng, 3000);
        let mut spec = Spectrum::new(31, 10); // solid_min 高、覆盖 3x → 全面 weak
        for r in tile(&truth, 150, 3) {
            spec.add_seq(&r);
        }
        let target = spike(&truth, &mut rng, 100, 0.06);
        let cor = Corrector::new(&spec);
        let (fixed, stats) = cor.correct(&target);
        assert_eq!(fixed, target, "覆盖不足时不得改动");
        assert_eq!(stats.repaired, 0);
    }
}

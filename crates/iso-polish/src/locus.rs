//! 位点聚簇（M2）：(chrom, strand) 坐标连通分量 → locus；locus 内按 junction 链分 isoform 组。
//!
//! 分组策略：先按**精确 junction 链签名**分组（纠错后数据应高度一致），再把
//! Jaccard ≥ 阈值的组做单链合并（吸收残留个别 junction 错误的 read）。
//! 无 junction 的单外显子 read 按坐标重叠并入相邻组或自成组。

use std::collections::BTreeMap;

use crate::sam::AlnRead;

#[derive(Debug)]
pub struct Locus {
    pub chrom: String,
    pub strand: char,
    pub start: u32,
    pub end: u32,
    pub reads: Vec<usize>, // 输入 reads 的下标
}

#[derive(Debug)]
pub struct IsoGroup {
    pub locus_idx: usize,
    pub junction_sig: Vec<(u32, u32)>, // 组代表 junction 链（精确签名或合并后众数）
    pub reads: Vec<usize>,
}

/// (chrom, strand) 分组 → 坐标排序 → 连通分量（end 重叠/相接即并）
/// → 覆盖度切分：连通分量可被少数桥接 read 串成跨基因超级位点（tandem 基因簇），
/// 在"覆盖 ≤ bridge_cov 且宽度 > max_gap"的内部稀薄区切开，read 按起点归属。
/// 同基因内含子被自身 read 的跨度覆盖（coverage ≥ 1），不会被误切。
pub fn cluster_loci(reads: &[AlnRead]) -> Vec<Locus> {
    cluster_loci_with(reads, 10_000, 1)
}

/// 显式参数版（max_gap：稀薄区宽度阈值 bp；bridge_cov：稀薄覆盖阈值）。
pub fn cluster_loci_with(reads: &[AlnRead], max_gap: u32, bridge_cov: u32) -> Vec<Locus> {
    let mut by_cs: BTreeMap<(String, char), Vec<usize>> = BTreeMap::new();
    for (i, r) in reads.iter().enumerate() {
        by_cs.entry((r.chrom.clone(), r.strand)).or_default().push(i);
    }
    let mut loci = Vec::new();
    for ((chrom, strand), mut idxs) in by_cs {
        idxs.sort_by_key(|&i| reads[i].start);
        let mut cur: Option<Locus> = None;
        for i in idxs {
            let r = &reads[i];
            match &mut cur {
                Some(l) if r.start <= l.end => {
                    l.end = l.end.max(r.end);
                    l.reads.push(i);
                }
                _ => {
                    if let Some(l) = cur.take() {
                        loci.push(l);
                    }
                    cur = Some(Locus { chrom: chrom.clone(), strand, start: r.start, end: r.end,
                                       reads: vec![i] });
                }
            }
        }
        if let Some(l) = cur.take() {
            loci.push(l);
        }
    }
    // 覆盖度切分
    let mut out = Vec::new();
    for comp in loci {
        out.extend(split_by_coverage(reads, &comp, max_gap, bridge_cov));
    }
    out.sort_by(|a, b| (&a.chrom, a.start).cmp(&(&b.chrom, b.start)));
    out
}

/// 连通分量内部：覆盖 ≤ bridge_cov 且宽 > max_gap 的区域（不触及两端）作为切分点，
/// read 按 start 归属到子位点。
fn split_by_coverage(reads: &[AlnRead], comp: &Locus, max_gap: u32, bridge_cov: u32) -> Vec<Locus> {
    let span = (comp.end - comp.start) as usize;
    // 位点过大或 read 太少时不切（防御性上限，正常基因座远低于此）
    if span == 0 || span > 20_000_000 || comp.reads.len() < 2 {
        return vec![Locus { reads: comp.reads.clone(), ..comp_clone(comp) }];
    }
    let base = comp.start as usize;
    let mut diff = vec![0i32; span + 1];
    for &ri in &comp.reads {
        let r = &reads[ri];
        diff[(r.start as usize - base)] += 1;
        diff[(r.end as usize - base)] -= 1;
    }
    // 内部稀薄区中点作为切分点（不含触及组件两端者）
    let mut cuts: Vec<usize> = Vec::new();
    let (mut cov, mut run) = (0i32, None::<usize>);
    for (i, d) in diff.iter().enumerate().take(span + 1) {
        cov += d;
        match (cov <= bridge_cov as i32, run) {
            (true, None) => run = Some(i),
            (false, Some(rs)) => {
                if rs > 0 && i < span && i - rs > max_gap as usize {
                    cuts.push(rs + (i - rs) / 2);
                }
                run = None;
            }
            _ => {}
        }
    }
    if cuts.is_empty() {
        return vec![Locus { reads: comp.reads.clone(), ..comp_clone(comp) }];
    }
    // 分配：read.start 落在哪个子区间
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); cuts.len() + 1];
    for &ri in &comp.reads {
        let pos = (reads[ri].start as usize - base) as usize;
        let b = cuts.partition_point(|&c| c < pos);
        buckets[b].push(ri);
    }
    let mut out = Vec::new();
    for bucket in buckets {
        if bucket.is_empty() {
            continue;
        }
        let start = bucket.iter().map(|&i| reads[i].start).min().unwrap();
        let end = bucket.iter().map(|&i| reads[i].end).max().unwrap();
        out.push(Locus { chrom: comp.chrom.clone(), strand: comp.strand, start, end, reads: bucket });
    }
    out
}

fn comp_clone(l: &Locus) -> Locus {
    Locus { chrom: l.chrom.clone(), strand: l.strand, start: l.start, end: l.end, reads: l.reads.clone() }
}

fn jaccard(a: &[(u32, u32)], b: &[(u32, u32)]) -> f64 {
    if a.is_empty() && b.is_empty() {
        return 1.0;
    }
    let sa: std::collections::HashSet<_> = a.iter().collect();
    let sb: std::collections::HashSet<_> = b.iter().collect();
    let inter = sa.intersection(&sb).count() as f64;
    let union = sa.union(&sb).count() as f64;
    if union == 0.0 { 1.0 } else { inter / union }
}

/// locus 内分 isoform 组：精确签名分组 → 组间 Jaccard 单链合并。
/// 返回组列表（read 下标基于全量输入）。
pub fn group_isoforms(reads: &[AlnRead], locus: &Locus, locus_idx: usize, merge_jaccard: f64) -> Vec<IsoGroup> {
    // 精确签名分组
    let mut by_sig: BTreeMap<Vec<(u32, u32)>, Vec<usize>> = BTreeMap::new();
    for &i in &locus.reads {
        by_sig.entry(reads[i].junctions.clone()).or_default().push(i);
    }
    let mut groups: Vec<IsoGroup> = by_sig
        .into_iter()
        .map(|(sig, reads)| IsoGroup { locus_idx, junction_sig: sig, reads })
        .collect();
    // 组间单链合并（空签名 = 单外显子 read 群，只与同样无 junction 的组并）
    let mut merged: Vec<IsoGroup> = Vec::new();
    'outer: for g in groups.drain(..) {
        for m in merged.iter_mut() {
            if m.junction_sig.is_empty() != g.junction_sig.is_empty() {
                continue;
            }
            if jaccard(&m.junction_sig, &g.junction_sig) >= merge_jaccard {
                m.reads.extend_from_slice(&g.reads);
                if g.junction_sig.len() > m.junction_sig.len() {
                    m.junction_sig = g.junction_sig.clone();
                }
                continue 'outer;
            }
        }
        merged.push(g);
    }
    merged
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mkread(name: &str, chrom: &str, strand: char, start: u32, end: u32,
              junctions: Vec<(u32, u32)>) -> AlnRead {
        AlnRead { name: name.into(), chrom: chrom.into(), strand, start, end, mapq: 60,
                  exons: vec![(start, end)], junctions, seq: b"ACGT".to_vec(), qual: None }
    }

    #[test]
    fn connected_components_by_strand() {
        let reads = vec![
            mkread("a", "chr1", '+', 100, 500, vec![]),
            mkread("b", "chr1", '+', 450, 900, vec![]),  // 与 a 重叠 → 同 locus
            mkread("c", "chr1", '+', 2000, 2500, vec![]), // 独立 locus
            mkread("d", "chr1", '-', 120, 480, vec![]),   // 反链 → 独立 locus
        ];
        let loci = cluster_loci(&reads);
        assert_eq!(loci.len(), 3);
        assert_eq!(loci[0].reads.len(), 2);
        assert_eq!(loci[0].start, 100);
        assert_eq!(loci[0].end, 900);
    }

    #[test]
    fn split_super_locus_by_coverage() {
        // 两个基因簇（间隔 20kb，仅一条桥接 read 相连）应切成两个位点
        let mut reads = vec![
            mkread("a1", "chr1", '+', 1000, 5000, vec![]),
            mkread("a2", "chr1", '+', 1200, 5200, vec![]),
            mkread("a3", "chr1", '+', 1100, 5100, vec![]),
            // 桥接 read：从簇1 跨到簇2（覆盖仅 1）
            mkread("br", "chr1", '+', 4800, 26000, vec![]),
            mkread("b1", "chr1", '+', 25000, 30000, vec![]),
            mkread("b2", "chr1", '+', 25200, 30200, vec![]),
            mkread("b3", "chr1", '+', 25100, 30100, vec![]),
        ];
        let loci = cluster_loci_with(&reads, 10_000, 1);
        assert_eq!(loci.len(), 2, "loci: {:?}", loci.iter().map(|l| (l.start, l.end, l.reads.len())).collect::<Vec<_>>());
        // 桥接 read 归起点所在簇
        assert!(loci[0].reads.contains(&3));
        assert_eq!(loci[1].reads.len(), 3);
        // max_gap 放宽到 30kb 则不切
        let loci2 = cluster_loci_with(&reads, 30_000, 1);
        assert_eq!(loci2.len(), 1);
    }

    #[test]
    fn isoform_groups_exact_then_jaccard() {
        // 同一 locus 内：两个主 isoform（junction 链不同）+ 一个带单 junction 错误的变体
        let reads = vec![
            mkread("a1", "chr1", '+', 100, 2000, vec![(200, 700)]),
            mkread("a2", "chr1", '+', 100, 2000, vec![(200, 700)]),
            mkread("b1", "chr1", '+', 100, 2000, vec![(200, 500), (700, 1200)]),
            // a 的变体：多一个假 junction，Jaccard = 1/2 < 0.8 → 不并入 a
            mkread("a3", "chr1", '+', 100, 2000, vec![(200, 700), (800, 900)]),
            // a 的变体：与 a 完全一致（纠错后正常情形）
            mkread("a4", "chr1", '+', 100, 2000, vec![(200, 700)]),
        ];
        let loci = cluster_loci(&reads);
        let groups = group_isoforms(&reads, &loci[0], 0, 0.8);
        assert_eq!(groups.len(), 3);
        let big = groups.iter().max_by_key(|g| g.reads.len()).unwrap();
        assert_eq!(big.reads.len(), 3); // a1 a2 a4
    }
}

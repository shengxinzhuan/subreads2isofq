//! 短读分配（M3）：STAR bam → locus（坐标重叠；忽略链向，兼容非链特异文库），
//! per-locus k-mer 计数 + 跨 locus 共享黑名单（旁系护栏的证据源）。
//!
//! 设计见 DESIGN.md：短读不全局建库，只按坐标落进 locus 池；在 ≥2 个 locus 池里
//! 都 solid 的 k-mer 进黑名单——它们无法区分旁系拷贝，禁止驱动任何纠错。

use std::path::PathBuf;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::locus::Locus;
use crate::sam;

/// locus 区间索引：per chrom 按 start 升序 + 前缀 max(end)，支持重叠查询提前终止。
pub struct LocusIndex<'a> {
    loci: &'a [Locus],
    by_chrom: FxHashMap<String, (Vec<usize>, Vec<u32>)>, // (locus 下标按 start 升序, 前缀 max end)
}

impl<'a> LocusIndex<'a> {
    pub fn build(loci: &'a [Locus]) -> Self {
        let mut by_chrom: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        for (i, l) in loci.iter().enumerate() {
            by_chrom.entry(l.chrom.clone()).or_default().push(i);
        }
        let mut out = FxHashMap::default();
        for (chrom, mut idxs) in by_chrom {
            idxs.sort_by_key(|&i| loci[i].start);
            let mut pref = Vec::with_capacity(idxs.len());
            let mut mx = 0u32;
            for &i in &idxs {
                mx = mx.max(loci[i].end);
                pref.push(mx);
            }
            out.insert(chrom, (idxs, pref));
        }
        LocusIndex { loci, by_chrom: out }
    }

    /// 与 [start, end) 重叠的 locus 下标（忽略链向；嵌套/对链重叠会返回多个）。
    pub fn query(&self, chrom: &str, start: u32, end: u32) -> Vec<usize> {
        let Some((idxs, pref)) = self.by_chrom.get(chrom) else { return Vec::new() };
        // 候选 = start < end 的 locus（partition point），从前缀 max(end) 提前终止回扫
        let p = idxs.partition_point(|&i| self.loci[i].start < end);
        let mut hits = Vec::new();
        let mut j = p as isize - 1;
        while j >= 0 {
            if pref[j as usize] <= start {
                break; // 更靠前的 locus end 都不超过 start，不可能重叠
            }
            let li = idxs[j as usize];
            if self.loci[li].end > start {
                hits.push(li);
            }
            j -= 1;
        }
        hits
    }
}

/// 流式读短读 bam（可多个），把每条 read 的 canonical k-mer 计入其重叠 locus 的池。
/// 返回与 loci 下标对齐的 per-locus 计数表 + 每 locus 短读序列（capped，供同聚物投票）。
/// 同一 read 重叠多个 locus 时各池都计。
pub fn count_sr_kmers(
    sr_bams: &[PathBuf],
    samtools: &str,
    min_mapq: u8,
    k: usize,
    loci: &[Locus],
    threads: usize,
    max_seqs_per_locus: usize,
) -> anyhow::Result<(Vec<FxHashMap<u64, u32>>, Vec<Vec<Vec<u8>>>)> {
    let idx = LocusIndex::build(loci);
    let mut pools: Vec<FxHashMap<u64, u32>> = vec![FxHashMap::default(); loci.len()];
    let mut seqs: Vec<Vec<Vec<u8>>> = vec![Vec::new(); loci.len()];
    let mut n_rec = 0u64;
    for bam in sr_bams {
        log::info!("counting sr k-mers from {}", bam.display());
        for rec in sam::read_bam(bam, samtools, min_mapq, threads.min(8))? {
            let rec = rec?;
            n_rec += 1;
            if n_rec % 5_000_000 == 0 {
                log::info!("  ... {n_rec} sr records");
            }
            let hits = idx.query(&rec.chrom, rec.start, rec.end);
            if hits.is_empty() {
                continue;
            }
            let kmers: Vec<u64> = himt_seq::kmer::kmers(&rec.seq, k)
                .map(|(x, _)| himt_seq::kmer::canonical(x, k))
                .collect();
            for li in hits {
                let pool = &mut pools[li];
                for &ck in &kmers {
                    *pool.entry(ck).or_insert(0) += 1;
                }
                if seqs[li].len() < max_seqs_per_locus {
                    seqs[li].push(rec.seq.clone());
                }
            }
        }
    }
    log::info!("sr assignment done: {n_rec} records over {} loci", loci.len());
    Ok((pools, seqs))
}

/// 黑名单：在 ≥2 个 locus 池里都 solid（count ≥ solid_min）的 k-mer。
pub fn build_blacklist(pools: &[FxHashMap<u64, u32>], solid_min: u32) -> FxHashSet<u64> {
    let mut n_pool: FxHashMap<u64, u32> = FxHashMap::default();
    for pool in pools {
        for (&ck, &c) in pool {
            if c >= solid_min {
                *n_pool.entry(ck).or_insert(0) += 1;
            }
        }
    }
    let bl: FxHashSet<u64> = n_pool.into_iter().filter(|(_, n)| *n >= 2).map(|(k, _)| k).collect();
    log::info!("blacklist: {} cross-locus shared k-mers", bl.len());
    bl
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_locus(chrom: &str, start: u32, end: u32) -> Locus {
        Locus { chrom: chrom.into(), strand: '+', start, end, reads: vec![] }
    }

    #[test]
    fn query_overlap_nested_boundary() {
        let loci = vec![
            mk_locus("chr1", 100, 500),   // 0
            mk_locus("chr1", 200, 300),   // 1 嵌套（对链情形）
            mk_locus("chr1", 500, 600),   // 2 边界相接（start==end 不算重叠）
            mk_locus("chr1", 2000, 2500), // 3
            mk_locus("chr2", 100, 500),   // 4 异染色体
        ];
        let idx = LocusIndex::build(&loci);
        // 落在 0 与 1 内
        let mut h = idx.query("chr1", 250, 260);
        h.sort_unstable();
        assert_eq!(h, vec![0, 1]);
        // 跨界：同时压 0 的尾部与 2 的头部（end 开区间：500 本身不属 locus0）
        let mut h = idx.query("chr1", 499, 510);
        h.sort_unstable();
        assert_eq!(h, vec![0, 2]);
        // 500 起点与 locus0(end=500) 不重叠，与 locus2 重叠
        assert_eq!(idx.query("chr1", 500, 550), vec![2]);
        // 空隙
        assert!(idx.query("chr1", 700, 800).is_empty());
        // 远端长基因回扫：prefix-max 保证不早停
        assert_eq!(idx.query("chr1", 2400, 2600), vec![3]);
        // 异染色体不串
        assert_eq!(idx.query("chr2", 100, 200), vec![4]);
        assert!(idx.query("chr3", 1, 100).is_empty());
    }

    #[test]
    fn blacklist_needs_two_pools() {
        let mut p0 = FxHashMap::default();
        let mut p1 = FxHashMap::default();
        let mut p2 = FxHashMap::default();
        p0.insert(11u64, 5u32); // solid，仅 p0
        p1.insert(22u64, 9u32); // solid，p1+p2 → 黑名单
        p2.insert(22u64, 3u32);
        p2.insert(33u64, 1u32); // 不 solid，不算
        p0.insert(33u64, 7u32);
        let bl = build_blacklist(&[p0, p1, p2], 2);
        assert!(bl.contains(&22));
        assert!(!bl.contains(&11));
        assert!(!bl.contains(&33));
    }
}
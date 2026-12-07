//! iso-polish CLI：M3 融合一趟流程（聚簇 × 纠错一体，设计见 DESIGN.md）。
//!
//! 子命令：
//!   polish   主流程：iso.bam → 聚簇分组 → 草稿共识 → 短读谱/黑名单 → 逐 read 融合纠错
//!            → 纠正后重建最终共识 → polished.fq / consensus.fa / loci.tsv / report.tsv
//!   cluster  （hidden 调试）只聚簇 + 共识，不纠错（M2 预览）

use std::path::PathBuf;
use std::sync::Arc;

use anyhow::Context;
use clap::{Parser, Subcommand};
use iso_polish::assign::{build_blacklist, count_sr_kmers};
use iso_polish::consensus::build_consensus;
use iso_polish::correct::{FusedParams, FusedStats, contested_fraction, correct_read_p};
use iso_polish::kspec::Spectrum;
use iso_polish::locus::{cluster_loci, group_isoforms};
use iso_polish::sam::AlnRead;
use rayon::prelude::*;

#[derive(Parser)]
#[command(name = "iso-polish", about = "Consensus-level long-read polisher (fused one-pass)")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// 融合主流程：聚簇 + 共识 + 短读谱纠错一趟完成，输出带原坐标
    Polish {
        /// 长读长比对 bam（minimap2 splice，坐标即证据坐标，不会重比对）
        #[arg(long)]
        bam: PathBuf,
        /// 短读 STAR bam（可多个；缺省则纯共识引导模式，谱兜底与护栏关闭）
        #[arg(long = "sr-bam")]
        sr_bam: Vec<PathBuf>,
        #[arg(long, default_value_t = 20)]
        min_mapq: u8,
        #[arg(long, default_value_t = 20)]
        sr_mapq: u8,
        #[arg(long, default_value_t = 0.8)]
        merge_jaccard: f64,
        #[arg(long, default_value_t = 31)]
        k: usize,
        #[arg(long, default_value_t = 2)]
        solid_min: u32,
        /// 共识列置信下限（严格大于才采纳；0.5 = 平局不改）
        #[arg(long, default_value_t = 0.5)]
        cons_min_frac: f32,
        /// 共识列最少投票 read 数（单投票者的 frac=1.0 是伪置信，不许驱动纠错）
        #[arg(long, default_value_t = 2)]
        cons_min_depth: u32,
        /// read 与组共识一致度下限，低于则判旁系/错分组、原样保留（tandem 护栏）
        #[arg(long, default_value_t = 0.8)]
        min_identity: f64,
        /// 组纯度上限：竞争列（depth≥3 且 frac<0.75）占比超过则判混杂组，
        /// 整组跳过共识引导（谱兜底仍运行）
        #[arg(long, default_value_t = 0.05)]
        max_contested: f64,
        /// 同聚物抛光：每 locus 参与短读投票的短读上限
        #[arg(long, default_value_t = 400)]
        hp_max_sr: usize,
        #[arg(long, default_value_t = 16)]
        beam: usize,
        #[arg(long, default_value_t = 1024)]
        max_run: usize,
        #[arg(long, default_value_t = 10)]
        max_indel: usize,
        #[arg(long, default_value_t = 16)]
        threads: usize,
        #[arg(long, default_value = "samtools")]
        samtools: String,
        /// 输出前缀：<out>.polished.fq / .consensus.fa / .loci.tsv / .report.tsv
        #[arg(long)]
        out: PathBuf,
    },
    /// 多 pass Iso-Seq（UMI/CCS 库）按 ZMW 分组出 HiFi 共识：
    /// 流式按 ZMW 分组 → 复用共识引擎对每组的 passes 投票 → 每分子一条 HiFi read
    Ccs {
        /// 输入 fastq/fastq.gz（header 含 movie/zmw/pass）
        #[arg(long)]
        reads: PathBuf,
        /// pass 数下限（不足则丢弃该 ZMW）
        #[arg(long, default_value_t = 3)]
        min_passes: usize,
        #[arg(long, default_value_t = 16)]
        threads: usize,
        /// 输出 fastq
        #[arg(long)]
        out: PathBuf,
    },
    /// （调试）M2 预览：BAM locus 聚簇 + 簇内共识，不纠错
    #[command(hide = true)]
    Cluster {
        #[arg(long)]
        bam: PathBuf,
        #[arg(long, default_value_t = 20)]
        min_mapq: u8,
        #[arg(long, default_value_t = 0.8)]
        merge_jaccard: f64,
        #[arg(long, default_value = "samtools")]
        samtools: String,
        #[arg(long, default_value_t = 16)]
        threads: usize,
        #[arg(long)]
        out: PathBuf,
    },
}

fn main() -> anyhow::Result<()> {
    env_logger::init();
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Polish { bam, sr_bam, min_mapq, sr_mapq, merge_jaccard, k, solid_min,
                      cons_min_frac, cons_min_depth, min_identity, max_contested, hp_max_sr, beam, max_run, max_indel, threads, samtools, out } => {
            polish(bam, sr_bam, min_mapq, sr_mapq, merge_jaccard, k, solid_min,
                   cons_min_frac, cons_min_depth, min_identity, max_contested, hp_max_sr, beam, max_run, max_indel, threads, &samtools, out)
        }
        Cmd::Ccs { reads, min_passes, threads, out } => ccs(reads, min_passes, threads, out),
        Cmd::Cluster { bam, min_mapq, merge_jaccard, samtools, threads, out } => {
            cluster(bam, min_mapq, merge_jaccard, &samtools, threads, out)
        }
    }
}

/// 单个 locus 的产出（并行聚合用）。
struct LocusOut {
    groups: Vec<(Vec<(u32, u32)>, usize, f64, Vec<u8>)>, // (junction_sig, n_reads, depth, 最终共识)
    stats: FusedStats,
    reads_changed: usize,
    reads_gated: usize,
    groups_impure: usize,
    hp_corrected: usize,
    hp_seen: usize,
    hp_voted: usize,
    hp_fail: [usize; 4],
    sr_kmers: usize,
    polished: Vec<(usize, Vec<u8>, Option<Vec<u8>>)>, // (read 下标, 纠正后序列, 质量)
}

#[allow(clippy::too_many_arguments)]
fn polish(
    bam: PathBuf,
    sr_bam: Vec<PathBuf>,
    min_mapq: u8,
    sr_mapq: u8,
    merge_jaccard: f64,
    k: usize,
    solid_min: u32,
    cons_min_frac: f32,
    cons_min_depth: u32,
    min_identity: f64,
    max_contested: f64,
    hp_max_sr: usize,
    beam: usize,
    max_run: usize,
    max_indel: usize,
    threads: usize,
    samtools: &str,
    out: PathBuf,
) -> anyhow::Result<()> {
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global()?;
    let reads: Vec<AlnRead> = iso_polish::sam::read_bam(&bam, samtools, min_mapq, threads.min(8))?
        .collect::<anyhow::Result<Vec<_>>>()
        .with_context(|| format!("parse {}", bam.display()))?;
    log::info!("{} aligned reads (mapq>={min_mapq})", reads.len());
    let loci = cluster_loci(&reads);
    log::info!("{} loci", loci.len());

    // 短读：坐标分配 → per-locus 谱 + 全局黑名单（Arc 共享，零拷贝）+ 每 locus 短读序列（同聚物投票用）
    let (pools, blacklist, sr_seqs) = if sr_bam.is_empty() {
        log::warn!("无 --sr-bam：纯共识引导模式（谱兜底与护栏关闭）");
        (None, None, None)
    } else {
        let (pools, seqs) = count_sr_kmers(&sr_bam, samtools, sr_mapq, k, &loci, threads, hp_max_sr)?;
        let bl = Arc::new(build_blacklist(&pools, solid_min));
        (Some(pools), Some(bl), Some(seqs))
    };
    let params = FusedParams { k, cons_min_frac, cons_min_depth, min_identity, max_indel, beam, max_run };
    let hp = iso_polish::hpolish::HpolishParams { max_sr: hp_max_sr, ..Default::default() };

    // 每 locus：分组 → 草稿共识 → 逐 read 融合纠错 → 纠正后重建最终共识
    let per_locus: Vec<LocusOut> = loci
        .par_iter()
        .enumerate()
        .map(|(li, locus)| {
            let spec = pools.as_ref().map(|p| {
                let mut s = Spectrum::from_counts(k, solid_min, p[li].clone());
                if let Some(bl) = &blacklist {
                    s.set_blacklist_shared(bl.clone());
                }
                s
            });
            let bl_ref = blacklist.as_deref();
            let groups = group_isoforms(&reads, locus, li, merge_jaccard);
            let mut out = LocusOut {
                groups: Vec::new(),
                stats: FusedStats::default(),
                reads_changed: 0,
                reads_gated: 0,
                groups_impure: 0,
                hp_corrected: 0,
                hp_seen: 0,
                hp_voted: 0,
                hp_fail: [0; 4],
                sr_kmers: pools.as_ref().map(|p| p[li].len()).unwrap_or(0),
                polished: Vec::new(),
            };
            for g in groups.iter() {
                let draft = build_consensus(&reads, &g.reads);
                // 同聚物长度抛光：短读投票修正共识 run（独立于参考）
                let (draft, hp_st) = match &sr_seqs {
                    Some(ss) => iso_polish::hpolish::polish(&draft, &ss[li], &hp),
                    None => (draft, Default::default()),
                };
                out.hp_corrected += hp_st.runs_corrected as usize;
                out.hp_seen += hp_st.runs_seen as usize;
                out.hp_voted += hp_st.runs_voted as usize;
                out.hp_fail[0] += hp_st.fail_flank_absent as usize;
                out.hp_fail[1] += hp_st.fail_no_span as usize;
                out.hp_fail[2] += hp_st.fail_support as usize;
                out.hp_fail[3] += hp_st.fail_frac as usize;
                let impure = contested_fraction(&draft) > max_contested;
                if impure {
                    out.groups_impure += 1;
                }
                let mut corrected: Vec<AlnRead> = Vec::with_capacity(g.reads.len());
                for &ri in &g.reads {
                    let r = &reads[ri];
                    let (seq, st) = correct_read_p(&r.seq, &draft, spec.as_ref(), bl_ref, &params, impure);
                    let s = &mut out.stats;
                    s.cons_subs += st.cons_subs;
                    s.cons_ins += st.cons_ins;
                    s.cons_del += st.cons_del;
                    s.cons_blocked += st.cons_blocked;
                    s.gated |= st.gated;
                    s.spec.runs += st.spec.runs;
                    s.spec.repaired += st.spec.repaired;
                    s.spec.unresolved += st.spec.unresolved;
                    s.spec.subs += st.spec.subs;
                    s.spec.ins += st.spec.ins;
                    s.spec.del += st.spec.del;
                    s.spec.blocked += st.spec.blocked;
                    if st.gated {
                        out.reads_gated += 1;
                    }
                    if seq != r.seq {
                        out.reads_changed += 1;
                    }
                    let qual = match &r.qual {
                        Some(q) if q.len() == seq.len() => r.qual.clone(),
                        _ => None, // 长度变了原质量串失效，writer 补 'I'
                    };
                    out.polished.push((ri, seq.clone(), qual));
                    corrected.push(AlnRead { seq, qual: None, ..r.clone() });
                }
                let cidxs: Vec<usize> = (0..corrected.len()).collect();
                let fin = build_consensus(&corrected, &cidxs);
                out.groups.push((g.junction_sig.clone(), fin.n_reads, fin.mean_depth, fin.seq));
            }
            out
        })
        .collect();

    // 汇总输出
    let fq_path = out.with_extension("polished.fq");
    let fa_path = out.with_extension("consensus.fa");
    let tsv_path = out.with_extension("loci.tsv");
    let rep_path = out.with_extension("report.tsv");
    let mut fq_records: Vec<Option<(Vec<u8>, Option<Vec<u8>>)>> = vec![None; reads.len()];
    let mut fa = std::io::BufWriter::new(std::fs::File::create(&fa_path)?);
    let mut tsv = std::io::BufWriter::new(std::fs::File::create(&tsv_path)?);
    let mut rep = std::io::BufWriter::new(std::fs::File::create(&rep_path)?);
    use std::io::Write;
    writeln!(tsv, "locus\tchrom\tstrand\tstart\tend\tn_reads\tn_groups\tgroup_sizes")?;
    writeln!(rep, "locus\tchrom\tstrand\tstart\tend\tn_reads\tn_groups\tgroups_impure\thp_seen\thp_voted\thp_corrected\tsr_kmers\treads_changed\treads_gated\tcons_subs\tcons_ins\tcons_del\tcons_blocked\tspec_runs\tspec_repaired\tspec_unresolved\tspec_blocked")?;
    let (mut n_cons, mut total_changed, mut total_blocked) = (0u64, 0u64, 0u64);
    let mut tot = FusedStats::default();
    for (locus, lo) in loci.iter().zip(per_locus.iter()) {
        let lid = format!("{}:{}-{}({})", locus.chrom, locus.start, locus.end, locus.strand);
        let sizes: Vec<String> = lo.groups.iter().map(|g| g.1.to_string()).collect();
        writeln!(tsv, "{lid}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                 locus.chrom, locus.strand, locus.start, locus.end,
                 locus.reads.len(), lo.groups.len(), sizes.join(","))?;
        let s = &lo.stats;
        writeln!(rep, "{lid}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                 locus.chrom, locus.strand, locus.start, locus.end,
                 locus.reads.len(), lo.groups.len(), lo.groups_impure, lo.hp_seen, lo.hp_voted, lo.hp_corrected, lo.sr_kmers, lo.reads_changed, lo.reads_gated,
                 s.cons_subs, s.cons_ins, s.cons_del, s.cons_blocked,
                 s.spec.runs, s.spec.repaired, s.spec.unresolved, s.spec.blocked)?;
        total_changed += lo.reads_changed as u64;
        total_blocked += (s.cons_blocked + s.spec.blocked) as u64;
        tot.cons_subs += s.cons_subs;
        tot.cons_ins += s.cons_ins;
        tot.cons_del += s.cons_del;
        tot.cons_blocked += s.cons_blocked;
        tot.spec.runs += s.spec.runs;
        tot.spec.repaired += s.spec.repaired;
        tot.spec.unresolved += s.spec.unresolved;
        tot.spec.blocked += s.spec.blocked;
        for (j, (sig, n, depth, seq)) in lo.groups.iter().enumerate() {
            n_cons += 1;
            writeln!(fa, ">{lid}|iso{j}|n={n}|depth={depth:.1}|njun={}", sig.len())?;
            for chunk in seq.chunks(60) {
                fa.write_all(chunk)?;
                fa.write_all(b"\n")?;
            }
        }
        for (ri, seq, qual) in &lo.polished {
            fq_records[*ri] = Some((seq.clone(), qual.clone()));
        }
    }
    // polished.fq：按输入 read 顺序写回，header 带原坐标（read→locus 反查表）
    let mut read_locus: Vec<usize> = vec![usize::MAX; reads.len()];
    for (li, locus) in loci.iter().enumerate() {
        for &ri in &locus.reads {
            read_locus[ri] = li;
        }
    }
    let mut w = himt_seq::fastx::writer_for_path(&fq_path)?;
    for (ri, rec) in fq_records.into_iter().enumerate() {
        let r = &reads[ri];
        let (seq, qual) = rec.expect("每条 read 必属于一个 locus");
        let li = read_locus[ri];
        let locus_tag = if li == usize::MAX {
            "unassigned".to_string()
        } else {
            let l = &loci[li];
            format!("{}:{}-{}({})", l.chrom, l.start, l.end, l.strand)
        };
        w.write_record(&himt_seq::fastx::Record::new(
            format!("{} locus={locus_tag}", r.name),
            seq,
            qual,
        ))?;
    }
    w.flush()?;
    let mut hf = [0usize; 4];
    let (mut hp_seen, mut hp_voted, mut hp_corr) = (0usize, 0usize, 0usize);
    for lo in per_locus.iter() {
        hp_seen += lo.hp_seen;
        hp_voted += lo.hp_voted;
        hp_corr += lo.hp_corrected;
        for i in 0..4 { hf[i] += lo.hp_fail[i]; }
    }
    log::info!("hpolish: seen={hp_seen} voted={hp_voted} corrected={hp_corr} | fail flank_absent={} no_span={} support={} frac={}", hf[0], hf[1], hf[2], hf[3]);
    log::info!(
        "done: {} loci, {} consensus, {} reads, {} changed, guard_blocked={}, cons_subs={}, cons_ins={}, cons_del={}, spec repaired={}/{} runs → {} {} {} {}",
        loci.len(), n_cons, reads.len(), total_changed, total_blocked,
        tot.cons_subs, tot.cons_ins, tot.cons_del,
        tot.spec.repaired, tot.spec.runs,
        fq_path.display(), fa_path.display(), tsv_path.display(), rep_path.display()
    );
    Ok(())
}

fn cluster(
    bam: PathBuf,
    min_mapq: u8,
    merge_jaccard: f64,
    samtools: &str,
    threads: usize,
    out: PathBuf,
) -> anyhow::Result<()> {
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global()?;
    let reads: Vec<_> = iso_polish::sam::read_bam(&bam, samtools, min_mapq, threads.min(8))?
        .collect::<anyhow::Result<Vec<_>>>()
        .with_context(|| format!("parse {}", bam.display()))?;
    log::info!("{} aligned reads (mapq>={min_mapq})", reads.len());
    let loci = cluster_loci(&reads);
    log::info!("{} loci", loci.len());

    let per_locus: Vec<_> = loci
        .par_iter()
        .enumerate()
        .map(|(li, locus)| {
            let groups = group_isoforms(&reads, locus, li, merge_jaccard);
            let consensuses: Vec<_> = groups
                .iter()
                .map(|g| (g.junction_sig.clone(), build_consensus(&reads, &g.reads)))
                .collect();
            (locus, groups, consensuses)
        })
        .collect();

    let fa_path = out.with_extension("consensus.fa");
    let tsv_path = out.with_extension("loci.tsv");
    let mut fa = std::io::BufWriter::new(std::fs::File::create(&fa_path)?);
    let mut tsv = std::io::BufWriter::new(std::fs::File::create(&tsv_path)?);
    use std::io::Write;
    writeln!(tsv, "locus\tchrom\tstrand\tstart\tend\tn_reads\tn_groups\tgroup_sizes")?;
    let (mut n_cons, mut total_reads) = (0u64, 0u64);
    for (locus, groups, consensuses) in &per_locus {
        let lid = format!("{}:{}-{}({})", locus.chrom, locus.start, locus.end, locus.strand);
        let sizes: Vec<String> = groups.iter().map(|g| g.reads.len().to_string()).collect();
        writeln!(tsv, "{lid}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                 locus.chrom, locus.strand, locus.start, locus.end,
                 locus.reads.len(), groups.len(), sizes.join(","))?;
        total_reads += locus.reads.len() as u64;
        for (j, (sig, cons)) in consensuses.iter().enumerate() {
            n_cons += 1;
            writeln!(fa, ">{}|iso{}|n={}|depth={:.1}|njun={}",
                     lid, j, cons.n_reads, cons.mean_depth, sig.len())?;
            for chunk in cons.seq.chunks(60) {
                fa.write_all(chunk)?;
                fa.write_all(b"\n")?;
            }
        }
    }
    log::info!("done: {} loci, {} consensus, {} reads → {} / {}",
               per_locus.len(), n_cons, total_reads, fa_path.display(), tsv_path.display());
    Ok(())
}
/// 从 fastq header 解析 ZMW：找含 '/' 的 token，按 '/' 取第 2 段（movie/zmw/pass）。
fn parse_zmw(header: &str) -> Option<String> {
    for tok in header.split_whitespace() {
        if tok.contains('/') {
            let parts: Vec<&str> = tok.split('/').collect();
            if parts.len() >= 2 && !parts[1].is_empty() && parts[1].bytes().all(|b| b.is_ascii_digit()) {
                return Some(parts[1].to_string());
            }
        }
    }
    None
}

/// 逐 4 行读 fastq（header/seq/+/qual），返回 (header, seq, qual)。
fn read_fq_record<R: std::io::BufRead>(r: &mut R) -> std::io::Result<Option<(String, Vec<u8>, Vec<u8>)>> {
    let mut h = String::new();
    if r.read_line(&mut h)? == 0 {
        return Ok(None);
    }
    let mut s = String::new();
    let mut p = String::new();
    let mut q = String::new();
    r.read_line(&mut s)?;
    r.read_line(&mut p)?;
    r.read_line(&mut q)?;
    Ok(Some((
        h.trim_end().to_string(),
        s.trim_end().as_bytes().to_vec(),
        q.trim_end().as_bytes().to_vec(),
    )))
}

fn ccs(reads: PathBuf, min_passes: usize, threads: usize, out: PathBuf) -> anyhow::Result<()> {
    use std::io::{BufReader, Write};
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global()?;
    let f = std::fs::File::open(&reads).with_context(|| format!("open {}", reads.display()))?;
    let mut rdr: Box<dyn std::io::BufRead> = if reads.extension().is_some_and(|e| e == "gz") {
        Box::new(BufReader::new(flate2::read::GzDecoder::new(f)))
    } else {
        Box::new(BufReader::new(f))
    };
    let mut w = std::io::BufWriter::new(std::fs::File::create(&out)?);

    let mut cur_zmw: Option<String> = None;
    let mut group: Vec<(Vec<u8>, Vec<u8>)> = Vec::new(); // (seq, qual)
    let mut batch: Vec<(String, Vec<(Vec<u8>, Vec<u8>)>)> = Vec::new();
    let (mut n_zmw, mut n_out, mut n_skip) = (0u64, 0u64, 0u64);

    macro_rules! flush_group {
        () => {
            if let Some(z) = cur_zmw.take() {
                if !group.is_empty() {
                    batch.push((z, std::mem::take(&mut group)));
                }
            }
        };
    }
    macro_rules! process_batch {
        () => {
            if !batch.is_empty() {
                let results: Vec<(String, Option<Vec<u8>>)> = batch
                    .par_iter()
                    .map(|(z, passes)| {
                        if passes.len() < min_passes {
                            return (z.clone(), None);
                        }
                        // 中位数长度窗过滤：多 pass 长度差异大（partial/多圈离群），
                        // 只留中位数 ±40% 的共线主群，离群 pass 会把比对带宽撑爆
                        let mut lens: Vec<usize> = passes.iter().map(|(s, _)| s.len()).collect();
                        lens.sort_unstable();
                        let median = lens[lens.len() / 2];
                        let (lo, hi) = (median * 6 / 10, median * 14 / 10);
                        let aln: Vec<AlnRead> = passes
                            .iter()
                            .filter(|(s, _)| s.len() >= lo && s.len() <= hi)
                            .enumerate()
                            .map(|(i, (seq, qual))| AlnRead {
                                name: format!("{z}.{i}"),
                                chrom: String::new(),
                                strand: '+',
                                start: 0,
                                end: 0,
                                mapq: 60,
                                exons: vec![],
                                junctions: vec![],
                                seq: seq.clone(),
                                qual: Some(qual.clone()),
                            })
                            .collect();
                        if aln.len() < min_passes {
                            return (z.clone(), None);
                        }
                        let idxs: Vec<usize> = (0..aln.len()).collect();
                        let cons = iso_polish::consensus::build_consensus(&aln, &idxs);
                        (z.clone(), Some(cons.seq))
                    })
                    .collect();
                for (z, seq) in results {
                    n_zmw += 1;
                    match seq {
                        Some(s) => {
                            n_out += 1;
                            writeln!(w, ">{z} passes={}", batch.iter().find(|(bz, _)| bz == &z).map(|(_, p)| p.len()).unwrap_or(0))?;
                            for chunk in s.chunks(60) {
                                w.write_all(chunk)?;
                                w.write_all(b"\n")?;
                            }
                        }
                        None => n_skip += 1,
                    }
                }
                batch.clear();
            }
        };
    }

    while let Some((h, seq, qual)) = read_fq_record(&mut rdr)? {
        let z = parse_zmw(&h).unwrap_or_else(|| h.clone());
        if cur_zmw.as_deref() != Some(z.as_str()) {
            flush_group!();
            cur_zmw = Some(z);
        }
        group.push((seq, qual));
        if batch.len() >= 2000 {
            process_batch!();
        }
    }
    flush_group!();
    process_batch!();
    w.flush()?;
    log::info!("ccs done: {} ZMW groups, {} HiFi out, {} skipped(<{} passes) → {}",
               n_zmw, n_out, n_skip, min_passes, out.display());
    eprintln!("[ccs] {} ZMW, {} HiFi reads, {} skipped → {}", n_zmw, n_out, n_skip, out.display());
    Ok(())
}

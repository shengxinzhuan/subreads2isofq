# subreads2isofq

**中文** | [English](README_EN.md)

从丢失了原始 PacBio `subreads.bam` 的 SRA fastq 中，重新恢复高质量的 Iso-Seq reads。

## 要解决的问题

许多公共 Iso-Seq 数据集提交到 NCBI/ENA/DDBJ 时只给了 fastq。如果提交的是
**多 pass subreads**（聚合酶读段被切成一圈一圈的 pass，header 形如
`movie/zmw/start_end`），官方 CCS 流程（`pbccs`）所需的化学信息就随 BAM
一起永久丢失了——`pbccs` 拒绝接受 fastq 转换来的输入。手里剩下的只有一堆
冗余的、准确率仅 ~85–90% 的同一分子的多个 pass。

`subreads2isofq` 不依赖任何 PacBio 官方工具，把这堆 pass 变回
**每个分子一条高准确度 read**：

```
raw.fq.gz ──[zmw_cap]──> reads-ec --py_ont --clr ──[dedup_zmw]──>
    每个 ZMW 分子一条高质量 read
    ──（可选）──> splice 比对 ──> 高置信过滤
    ──（可选）──> 短读引导 polish
```

1. **zmw_cap**（可选）——每个 ZMW 最多保留 N 个 pass。多 pass 数据平均每
   分子可有几十个 pass，限流能在不损失证据的前提下控制纠错耗时。
2. **reads-ec `--py_ont --clr`**——移植自 hifiasm 纠错器的全对全重叠纠错，
   带 CLR 容忍预设：种子链 DP 阈值上调（31→128）、重叠错误率放宽到 30%、
   关闭 ONT 读段过滤（它会误丢质量分悲观但真实的 PacBio CLR reads）。
3. **dedup_zmw**——纠错后把每个 ZMW 折叠回单个分子，保留最长的纠错 read。
   reads-ec 会把记录名改成顺序编号但保持输入顺序，因此按记录序号对齐回
   原始 header 的 ZMW。
4. **filter_isoseq**（可选，需 `--genome`/`--gff`）——splice 比对
   （`minimap2 -ax splice -u b`）后剔除 gDNA 样 reads、带非经典/乱飘
   junction 的 reads、以及无支持的新 junction。宁可要小而干净，不要大而脏。
5. **iso-polish**（可选，需 `--sr-bam`）——用短读证据对**过滤后**的 reads
   做共识引导 polish。只在干净输入上安全，请勿直接作用于原始比对。

## 安装

```bash
cargo build --release          # 构建 target/release/{reads-ec,iso-polish}
```

- 辅助工具只需要 Python 3（标准库）。
- 只有使用可选的第 4–6 步时才需要 PATH 上有 `minimap2` + `samtools`。

## 用法

多 pass SRA fastq（UMI-Iso-Seq / Kinnex 类，header 为 `movie/zmw/...`）：

```bash
./subreads2isofq.sh --sample SRR29312121 --raw SRR29312121.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32
# 核心产物：out/ec/SRR29312121.ec.dedup.fq.gz
```

普通 CLR 数据（一条 read 就是一个分子，无需限流）：

```bash
./subreads2isofq.sh --sample myrun --raw clr.fastq.gz --outdir out/
# 核心产物：out/ec/myrun.ec.fq.gz
```

同一样本的多个 run 可以拼接后合并纠错——跨 run 的重叠证据能救回低覆盖
转录本：

```bash
cat run1.fq.gz run2.fq.gz run3.fq.gz > merged.fq.gz
./subreads2isofq.sh --sample merged --raw merged.fq.gz --outdir out/
```

传入参考基因组/注释即可追加证据级过滤（和 polish）：

```bash
./subreads2isofq.sh --sample SRR29312121 --raw SRR29312121.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32 \
    --genome genome.fa --gff annotation.gff3 --sr-bam rnaseq.sorted.bam
```

所有步骤都是幂等的：重跑时已有产物的步骤自动跳过。

## 实测结果

- 拟南芥 UMI-Iso-Seq（SRP512289，叶；限流前 ~32 pass/ZMW）：112 万条限流
  后 subreads 纠错 3 轮、**74.4% 被纠正**，去重得 297,349 个分子；过滤后
  对参考基因组中位一致度 **0.9989**。
- 水稻 CLR Iso-Seq（PRJDB8306，9 run 合并）：单 run 中位一致度
  0.88–0.96 → 合并纠错后 **0.97–0.998**。

## 基因组浏览器里的效果

**合并纠错救回低覆盖转录本**（水稻，PRJDB8306）。同一基因座，从上到下：
raw CLR → 单 run 纠错 → 9 run 合并纠错 → 合并 + `splice:hq`。随着跨 run
重叠证据累积，读段逐级变干净、变完整。

![raw vs 单run纠错 vs 合并纠错](docs/img/osa_raw_single_merged_ec.png)

**高置信过滤去芜存菁**（水稻 chr11，30 kb 多基因区）。过滤后的合并纠错
证据叠在 BRAKER 与参考注释上：junction 整齐且全为经典类型，没有 gDNA
漂移、没有乱飘的剪接弧。

![过滤后的证据集](docs/img/osa_filtered_evidence.png)

**乱飘 junction 被清除，真实基因完好**（拟南芥 chr1）。上图：纠错去重后、
过滤前的 reads——整个基因座被长长的乱飘剪接弧（多为 minimap2 `-u b` 双链
搜索导致的链不一致比对）和零散垃圾覆盖。下图：过滤后——只剩两个注释基因
上干净的读段堆，junction 束与参考结构一致（底部轨道：ANNEVO / Helixer /
Tiberius / 参考注释）。

![乱飘junction被清除](docs/img/ath_stray_junctions_removed.jpg)

**过滤前后对比（第二个基因座）**（拟南芥 chr1）。更密集的基因座上的同一
对比：过滤前覆盖度爆表、假弧横飞（上），过滤后收敛为整齐的 isoform 读段
堆（中），与四条注释轨道一致（下）。

![ath 过滤前后对比](docs/img/ath_prefilter_vs_filtered.jpg)

## 备注

- ZMW 身份从 SRA PacBio header（`movie/zmw/start_end`，第 2 个空白分隔
  字段）解析。没有这种 header 的 fastq，每条 read 被视为独立分子——
  `--zmw-cap`/`dedup_zmw` 自动退化为无操作，普通 CLR/ONT 数据原样通过，
  不受任何影响。
- 纠错引擎是 hifiasm 重叠纠错器的独立抽取版（经 himt-rs），此处针对高
  错误率长读长做了调参。

## 许可

MIT（见 `LICENSE`）。纠错引擎源自
[hifiasm](https://github.com/chhylp123/hifiasm)（MIT）。

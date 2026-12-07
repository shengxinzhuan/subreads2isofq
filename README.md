# subreads2isofq

**中文** | [English](README_EN.md)

从 SRA 下载的 PacBio Iso-Seq fastq 没法用官方流程处理？这个工具把每个分子救回一条高质量全长 read。

## 什么时候用得上

- 你从 SRA 下了 Iso-Seq 数据，想跑 `pbccs` 出 HiFi reads——但它要的是原始
  `subreads.bam`，SRA 只给了 fastq。**此路不通。**
- 打开 fastq 一看，header 长这样：`m64033_230607_190857/4/0_3708`。同一条分子
  被切成了几十个 pass，每个 pass 错误率 10–15%。直接用太脏，扔了可惜。
- 或者你手里是普通 CLR 数据，错误率高到下游比对、注释没法看。

这个工具做的事：**把同一分子的所有 pass 聚在一起互相纠错，最后每个分子留给
你一条最完整、最干净的 read。**

## 快速开始

```bash
git clone https://github.com/shengxinzhuan/subreads2isofq.git
cd subreads2isofq
cargo build --release

./subreads2isofq.sh --sample mysample --raw SRRxxxx.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32
```

跑完拿这个文件：

```
out/ec/mysample.ec.dedup.fq.gz     # 每个分子一条高质量 read，直接喂下游
```

- 数据是普通 CLR（一条 read 就是一个分子）？去掉 `--zmw-cap 4` 即可。
- 想让结果更干净？加 `--genome`/`--gff` 做证据级过滤，见下文「进阶用法」。
- 断点续跑：所有步骤幂等，重跑自动跳过已完成的步骤。

## 效果

**拟南芥 UMI-Iso-Seq**（SRP512289，叶，平均 32 pass/分子）：112 万条 subreads
纠错后 74.4% 被纠正，去重得到 29.7 万个分子，过滤后对参考基因组中位一致度
**0.9989**。

**水稻 CLR Iso-Seq**（PRJDB8306，9 个 run 合并纠错）：单 run 一致度
0.88–0.96 → 合并后 **0.97–0.998**。低覆盖转录本被跨 run 证据救回。

在基因组浏览器里看更直观。

同一基因座，从上到下：raw → 单 run 纠错 → 9 run 合并纠错 → 合并 + 严格比对。
读段肉眼可见地逐级变干净、变完整：

![raw vs 单run纠错 vs 合并纠错](docs/img/osa_raw_single_merged_ec.png)

过滤前 vs 过滤后（拟南芥 chr1）：上面是纠错去重后、过滤前的 reads，整个基因座
被乱飘的长剪接弧和垃圾覆盖；下面过滤后只剩两个真实基因上整整齐齐的读段堆，
junction 束与参考注释完全吻合：

![乱飘junction被清除](docs/img/ath_stray_junctions_removed.jpg)

过滤后的最终证据集（水稻 chr11，30 kb 多基因区），叠在 BRAKER 和参考注释上：

![过滤后的证据集](docs/img/osa_filtered_evidence.png)

另一个拟南芥基因座的过滤前后对比，底部四条注释轨道（ANNEVO / Helixer /
Tiberius / 参考）同框：

![ath 过滤前后对比](docs/img/ath_prefilter_vs_filtered.jpg)

## 它是怎么工作的

```
raw.fq.gz → ① ZMW 限流 → ② 重叠纠错 → ③ 分子去重 → 高质量 reads
                                                      ↓（可选）
                              ④ splice 比对 → ⑤ 高置信过滤 → ⑥ 短读 polish
```

1. **ZMW 限流**（`--zmw-cap N`）：多 pass 数据一个分子能有几十上百个 pass，
   每个分子留 N 个就够纠错了，省时间。
2. **重叠纠错**：引擎移植自 [hifiasm](https://github.com/chhylp123/hifiasm)
   的纠错器，针对高错误长读长调了参（种子阈值放宽、允许 30% 错误率、关闭
   会误丢 CLR reads 的质量过滤）。
3. **分子去重**：纠错后每个 ZMW 只留最长的一条——这就是"一个分子一条 read"。
4. **splice 比对**：`minimap2 -ax splice -u b`，需要参考基因组。
5. **高置信过滤**：剔除 gDNA（没有剪接、整段糊在基因组上的）、带乱飘/非经典
   junction 的、以及新 junction 全基因组只有它自己支持的。原则：**宁可少，
   不能脏。**
6. **短读 polish**：有二代 RNA-seq 的话，用短读证据再做一轮共识纠错（只在
   过滤后的干净数据上安全）。

## 进阶用法

同一样本多个 run 合并纠错——**CLR 数据强烈推荐**：单 run 错误率高、低覆盖
转录本孤立无援，合并后跨 run 的重叠证据能把它们救回来（水稻实测一致度
0.88–0.96 → 0.97–0.998）。**HiFi 等高准确度数据则不必合并**：单 run 纠错
已经足够，合并只是白白增加计算量。

```bash
cat run1.fq.gz run2.fq.gz run3.fq.gz > merged.fq.gz
./subreads2isofq.sh --sample merged --raw merged.fq.gz --outdir out/
```

加参考基因组，追加过滤和 polish：

```bash
./subreads2isofq.sh --sample mysample --raw SRRxxxx.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32 \
    --genome genome.fa --gff annotation.gff3 --sr-bam rnaseq.sorted.bam
```

依赖：核心三步只需要 `cargo build --release` 和 Python 3（标准库）；
第 ④–⑥ 步需要 PATH 上有 `minimap2` 和 `samtools`。

## 常见问题

**我的 fastq header 不是 `movie/zmw/...` 这种格式，会怎样？**
不会怎样。工具会把每条 read 当成独立分子，`--zmw-cap` 和去重自动变成无操作，
普通 CLR/ONT 数据原样通过，不会被误伤。

**纠错会把旁系同源（重复基因）的序列搞混吗？**
重叠纠错只在高度相似的 reads 间进行；实测水稻（全基因组复制背景）旁系交叉
污染率 0.03%。下游的过滤和 polish 还各有一道护栏。

**和 pbccs 是什么关系？**
pbccs 需要原始 `subreads.bam` 里的化学信息，SRA fastq 没有，永远跑不了。
本工具不依赖任何 PacBio 私有信息，纯序列层面解决问题。

## 许可

MIT（见 `LICENSE`）。纠错引擎源自
[hifiasm](https://github.com/chhylp123/hifiasm)（MIT）。

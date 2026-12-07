# iso-polish 任务书：共识级长读长二代抛光器（Rust 原生）

版本：v1（2026-12-05，用户拍板方向）
定位：reads-ec `--clr` 自纠错之后、证据消费（iso bam → RefAnno/PASA/strata）之前的**可选增强**。
只对自纠错后仍高错误的 reads/共识引入二代短读纠错；read 级 LoRDEC 路线已判死（RNA_DATA v5：
短读 k-mer 覆盖不足 + CLR indel 为主 + 旁系污染风险），本工具走**共识级 + 位点护栏**路线。

## 设计原则

1. **共识级而非 read 级**：先按位点聚簇、簇内多数票成共识，短读只修共识——单 read 的随机
   错误被多数票天然吸收，短读只需对付系统性残留（homopolymer 长度、低覆盖区）。
2. **旁系同源护栏（第一优先级）**：短读按 STAR 比对坐标分配到 locus（MAPQ≥20），k-mer
   只用本 locus 的短读计数；跨 locus 共享的 k-mer 进黑名单、禁止驱动纠错——宁可不修，
   不可修错（我们 benchmark 的核心维度就是 duplicate/tandem，污染金标证据不可接受）。
3. **短读不全局建库**：按 locus 局部计数（来自 STAR bam 的坐标分配），内存有界、
   天然组织特异；不做全转录组 k-mer 大表。
4. **可关可拆**：默认流程不启用；启用与否由探针数据决定（NM、junction 命中率、tandem 保真）。

## 流水线（M1–M4）

| 里程碑 | 内容 | 验收 |
|---|---|---|
| M1 ✅(2026-12-05) | k-mer 谱纠错核心 `kspec.rs`：weak-run 锚点间 beam-search 路径重建（替换/indel 统一由路径长度差表达）、多数票评分、护栏黑名单接口；合成 spike-in 单测 | 6% 错误 → 精确复原 truth；12% → >99% identity；护栏阻断 ✓；低覆盖零改动 ✓ |
| M2 ✅(2026-12-05) | BAM 位点聚簇（`sam.rs`+`locus.rs`：samtools 子进程 IO、连通分量、junction 签名分组 + Jaccard 单链合并）+ 簇内共识（`consensus.rs`） | 合成 10 测全过；osa chr01:1-8Mb 子集 18.5s：324 loci / 1,740 共识 / 4.2 reads/group ✓ |
| M3 | **融合一趟流程**（用户 2026-12-05 拍板：聚簇与纠错不是两个子命令，是一起工作的同一流程）：读一次 iso.bam → 聚簇分组 → 草稿共识（带逐列置信度）→ 短读分配/谱/黑名单 → 每条 read 两段纠错（共识引导主修 + 谱兜底）→ 纠正后的 read 重建最终共识 → 带原坐标输出 | osa 全量跑通；报告含 纠正/未决/护栏拦截 三计数 |
| M4 | 验证：① 合成 spike-in（dre/dme HiFi 掺 12% CLR 错误，测恢复率/误纠率）② osa/ath 真实探针（NM、junction 命中率 vs 参考、tandem 区等位保真） | 数字达标才进正式流程，否则归档不用 |

### M3 融合架构（聚簇 × 纠错一体）

**为什么融合**：M1（谱纠错）与 M2（聚簇共识）拆成两个子命令时，纠错不知道 read 属于哪个
locus/isoform 组（只能全局混合谱、无护栏），聚簇产出共识却不回头提升 read——两边信息
都浪费。实际上它们互为因果：聚簇给出"谁和谁是一伙"（纠错的最强先验），纠错后的干净
read 又给出更准的共识。故合并为单一 `polish` 命令、一趟完成：

```
iso.bam ──► 聚簇/locus ──► isoform 分组 ──► 草稿共识(带 col_frac 逐列置信)
                                                │
sr.bam ──► 坐标分配(忽略链向) ──► per-locus 谱 ──► 跨 locus 黑名单
                                                │
              每条 read：① 共识引导主修（多数票列改写，黑名单回退）
                        ② locus 谱 beam-search 兜底（修共识够不着的区域）
                                                │
              纠正后 reads ──► 重建最终共识 ──► polished.fq + consensus.fa
                                                + loci.tsv + report.tsv（带原坐标）
```

要点：
- **不重比对**：read/共识坐标在 iso.bam 里已有，纠错只改序列不改位置，输出直接带原坐标
  （locus=chrom:start-end(strand) 写进 header），下游无需再跑 minimap2。
- **共识引导主修**：read 半全局比对到本组草稿共识，多数票置信 col_frac > 阈值（默认 0.5，
  平局不采纳）的列直接改写；read 特有插入 ≤max_indel 丢弃、read 缺失按共识补上。
  这是组内多数票证据，精度最高、无需短读。
- **谱兜底**：共识够不着的区域（read 末端超出共识、低置信列）用本 locus 短读谱做
  beam-search 路径重建（M1 核心），黑名单 k-mer 禁止驱动。
- **护栏贯穿两段**：共识引导段的每处改动若引入黑名单 k-mer（且原位 k-mer 不在黑名单）
  → 回退该处改动并计 `cons_blocked`——不许把 read 改向旁系共享等位。
- **M1 预览子命令（无 bam 全局谱 polish）退役**，被本命令取代；`cluster` 保留为 hidden
  调试子命令（只出共识、不纠错）。
- 无 `--sr-bam` 时退化为纯共识引导模式（HiFi 或短读稀缺场景），谱/护栏自动关闭并告警。

### M3 实施记录（融合一趟流程，2026-12-05 完成）

单一 `polish` 命令落地，聚簇×纠错真正一体。**开发与验证中抓到并修复 9 个真 bug**：

1. `emit_insertion` 用 std HashMap → 共识跨进程不确定（换 BTreeMap，平局取最长）。
2. **比对器打分**（MATCH2/MIS-2/GAP-3 线性）：把一个错配改成"1gap+移框匹配"净赚 +1，
   SNP 密集窗口被系统性移框、各 read 的票落错列 → 换**仿射空位**（open=8, extend=1，
   1bp indel 实付 9 ≫ 移框收益 4）。
3. 左对齐只处理单碱基同聚物 → 推广为**任意长度 gap run 的 VCF 式左对齐**
   （[M, gap-run] 且 run 末位碱基==锚定碱基则整 run 左移，插入序列随旋转），
   串联重复（TG 插入 TGT 类）的放置歧义归一。
4. read 自带局部错误把同一插入事件散到相邻边界、凑不齐多数 → finalize 加
   **±4bp 边界 pooling**（同组内窗口多插入≈同一事件散射），最左边界 emit。
5. 末端 ragged read 的假插入 → **≥2 携带者 + 锚定要求**（插入点后 ≥5 匹配列才算票）。
6. **col_frac 语义拆分**：替换用"胜方/碱基票"（缺失票不稀释）；补缺失加
   **col_presence**（碱基票/总票）双门槛；新增 **col_depth**——单投票者列的
   frac=1.0 是伪置信（一个 read 自投全票），纠错要求 depth≥2（曾致干净 read 被
   分歧组友整体改写 685 处）。
7. **旁系转换**：混杂组里少数派 read 被改写成多数派旁系假拷贝（tandem 核心风险）→
   **相似度门**（read 与组共识一致度 <0.8 判旁系/错分组，两段纠错全跳过）。
8. **超级位点**：105kb tandem 基因簇被桥接 read 串成一个连通分量（4 位置簇/21 组）
   → **覆盖度切分**（覆盖≤1 且宽>10kb 的内部稀薄区切开，read 按起点归属；
   同基因内含子被自身 read 覆盖不受影响）。
9. **组纯度门**：depth≥3 且 frac<0.75 的"竞争列"占比 >5% 判混杂组，整组跳过
   共识引导（谱兜底仍跑）——严重回归从 715 砍到 323。

### M4 验证结论（osa，2026-12-05）

**验证方法学教训**：区域比对必须用 `minimap2 -ax splice`——用 `-a` 通用模式会把
多外显子 read 的内含子（N）当缺失（D）计入 NM，一条完美 read 凭空多出 1295 个
"差异"，早期"34% 变差"结论全是这个 bug 所致，作废。

**输入**：reads-ec `--clr` 纠错后的 osa read（chr11:1-8Mb，3 run 合并 32,911 条）。
纠错版 read 中位一致度已达 0.9991（reads-ec 极有效），61% read 接近完美。

**结果**（region-NM，splice 模式，对参考基因组）：
- 总体：14.3% 改善 / 13.4% 变差，中位 NM 2→2（多数本已完美、不动）。
- 高错误 read（rawNM≥80）：**~33% 改善 / ~15% 变差（2:1 净正）**。
- 严重回归（>50NM）：323 条（1.0%，纯度门从 715 砍半）。
- 瓶颈：该重复富集区即使 n≥10 大组，共识对基因组一致度仅 0.928——**组内非单一
  转录本**（旁系/变体混杂），多数票收敛到折中序列而非真理，改善幅度被此封顶。

**裁决（依 M4 铁律"数字不达标不进正式流程"）**：iso-polish 技术成立、对高错误
read 有 2:1 净益，但在 reads-ec 已纠到 99.9% 的数据上**边际价值小且带 1% 严重
损伤尾**（集中在旁系/重复区——恰是 benchmark 核心维度）。**不进默认生产流程**；
作为可选工具保留（全部门禁默认开启），供残余错误更高的数据集/物种单独评估启用
（ath 纠错完成后复测）。reads-ec `--clr` 本身已提供 99.9% 质量，是本流程的主力。

### M2 实施记录

- **BAM IO 走 samtools 子进程**（`-F 260 -q mapq`），SAM 文本解析；纠错/聚簇/共识全 Rust 原生。
- **medoid backbone（两轮制）**：教训——①最长 read 偏插入错误，错误密集区（同聚物）会污染
  列坐标系使投票系统性跑偏；②不能对单一临时 backbone 打分（自相关 1.0 恒胜）。
  现制：小组全对全、大组抽样 16 代表，平均一致度最高者为 backbone。
- **同聚物空位左对齐归一化**：indel 在同聚物内放置歧义会把携带票摊薄到相邻边界
  （<50% 阈值丢失 → 共识移码）；把 gap 逐位左冒泡到最左锚点再投票。
- **性能**：比对核从 HashMap DP 换平面向量带式 DP（滚动两行 + u8 方向矩阵），
  release 下合成测试 81s→0.42s；超大组降采样 ~500、medoid 候选封顶 16。
- CLI：`iso-polish cluster --bam x.iso.bam --out prefix` → `prefix.consensus.fa` + `prefix.loci.tsv`。

### M1 实施记录

- 默认参数：k=31、solid_min=2、beam=16、max_run=1024（6-12% 残余错误下 weak run 普遍
  200-400 k-mer，256 会误杀；真覆盖空洞的 beam 第一步即死，放宽无算力风险）、max_indel=10。
- 修复后从原坐标重扫：路径 k-mer 均 drivable，保证单调前进不死循环。
- 合成测试踩过的坑：tile 边缘 k-mer 只被端点 read 覆盖 1 次（< solid_min）形成假 weak run
  ——真实数据同样存在（转录本末端覆盖斜坡），属正常 unresolved，不是 bug。
- CLI（M1 预览，`iso-polish --reads --sr --out`）：全局混合谱、无护栏，仅供联调；
  indel 修复改变长度后原质量串失效，置 None 由 writer 补 'I'（已修，烟测 mapped 1940/1940）。
- 真实烟测（osa DRR180003 纠错后 2k reads + 100k 短读）：runs=6423 repaired=232
  unresolved=6191（短读子集太小、绝大多数位点无覆盖，符合预期）；输出比对率不变。

## 纠错算法（M1，LoRDEC 简化 + 护栏）

1. per-locus 短读 k-mer 计数（k=31，canonical；solid = count ≥ solid_min，默认 2）。
2. 扫目标序列找 weak run（连续非 solid k-mer 区间）。
3. 对每个 run 尝试修复（候选需使所有覆盖编辑位的 k-mer 变 solid 且不在黑名单）：
   - 单碱基替换（3 备选）；1-bp 缺失；1-bp 插入（4 备选）
   - 评分 = 新 k-mer 的最小 count（多数票）；唯一最优才采纳，平局/无候选 → unresolved
4. 护栏：跨 locus 共享 k-mer 黑名单（`shared`），命中即 `blocked_by_guard` 计数并放弃该候选。
5. homopolymer >1bp 等复杂 run → unresolved（后续里程碑再议 DBG 路径搜索）。

## 输入/输出

```
iso-polish polish --bam <merged>.iso.bam [--sr-bam sr1.bam --sr-bam sr2.bam ...] \
           --out <prefix> [--min-mapq 20] [--sr-mapq 20] [--merge-jaccard 0.8] \
           [--k 31] [--solid-min 2] [--cons-min-frac 0.5] [--beam 16] \
           [--max-run 1024] [--max-indel 10] [--threads 16]
输出（prefix 为前缀）：
  <prefix>.polished.fq   全部 read（纠正与否都在），header 带 locus=chrom:start-end(strand) 与组号
  <prefix>.consensus.fa  纠正后 read 重建的最终共识（>locus|isoN|n=|depth=|njun=）
  <prefix>.loci.tsv      locus 表（同 M2）
  <prefix>.report.tsv    per-locus：sr_kmers, reads_changed, cons_subs/ins/del/blocked,
                         spec_runs/repaired/unresolved/blocked
```

## 风险与对策

- 短读 panel 组织覆盖不足 → 该 locus 无短读则原样输出（不强行修），报告标注 `no_sr`
- 低表达基因短读仍稀 → solid 阈值达不到 → unresolved 居多，预期内（这些位点证据权重本就低）
- 共识 backbone 选错（嵌合 read）→ M2 用 junction 一致性分簇，嵌合 read 自成簇不污染别人

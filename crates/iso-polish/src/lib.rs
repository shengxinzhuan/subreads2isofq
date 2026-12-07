//! iso-polish：共识级长读长二代抛光器（设计见 crate 内 DESIGN.md）。
//!
//! M3 融合一趟流程（单一 `polish` 命令）：BAM locus 聚簇（`locus`）→ isoform 分组 →
//! 草稿共识（`consensus`，带逐列置信）→ 短读坐标分配与 per-locus 谱（`assign`）→
//! 每条 read 融合纠错（`correct`：共识引导主修 + 谱兜底，旁系护栏贯穿）→
//! 纠正后重建最终共识。SAM IO 走 samtools 子进程（`sam`），算法全 Rust 原生。

pub mod assign;
pub mod consensus;
pub mod correct;
pub mod hpolish;
pub mod kspec;
pub mod locus;
pub mod sam;

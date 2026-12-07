//! SAM 记录解析（M2）：经 `samtools view` 子进程读 BAM，解析 CIGAR 得外显子块与 junction。
//!
//! 选型说明：BAM IO 走 samtools 子进程（系统必备工具），避免 rust-htslib 的重依赖；
//! 纠错/聚簇/共识算法全部 Rust 原生。SAM 文本解析足够快且易测（测试直接喂字符串）。

use anyhow::{Context, bail};

#[derive(Debug, Clone)]
pub struct AlnRead {
    pub name: String,
    pub chrom: String,
    pub strand: char, // '+' / '-'
    pub start: u32,   // 1-based 比对起点（含 soft clip 之后）
    pub end: u32,     // 比对终点（开区间）
    pub mapq: u8,
    pub exons: Vec<(u32, u32)>,   // M/=/X 连续块（参考坐标，1-based 闭区间）
    pub junctions: Vec<(u32, u32)>, // N 跳跃 (donor+1, acceptor)，即 intron (start, end]
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

/// 解析一行 SAM（不含 header）。FLAG 过滤：secondary/supplementary/unmapped 由调用方在
/// samtools 参数里排除（-F 260）；此处只解析。
pub fn parse_sam_line(line: &str) -> anyhow::Result<Option<AlnRead>> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 11 {
        bail!("SAM 列数不足: {}", line.len());
    }
    let flag: u16 = f[1].parse()?;
    if flag & 0x904 != 0 {
        return Ok(None); // unmapped(0x4) / secondary(0x100) / supplementary(0x800)
    }
    let strand = if flag & 0x10 != 0 { '-' } else { '+' };
    let start: u32 = f[3].parse()?;
    let mapq: u8 = f[4].parse().unwrap_or(0);
    let cigar = f[5];
    let (exons, junctions, end) = walk_cigar(cigar, start)?;
    let seq = f[9].as_bytes().to_vec();
    let qual = match f[10] {
        "*" => None,
        q => Some(q.as_bytes().to_vec()),
    };
    Ok(Some(AlnRead {
        name: f[0].to_string(),
        chrom: f[2].to_string(),
        strand,
        start,
        end,
        mapq,
        exons,
        junctions,
        seq,
        qual,
    }))
}

/// CIGAR 行走：M/=/X 并入外显子块，N 记 junction，I/D/S/H/P 处理坐标推进。
/// 返回 (exons, junctions, end)。
fn walk_cigar(cigar: &str, start: u32) -> anyhow::Result<(Vec<(u32, u32)>, Vec<(u32, u32)>, u32)> {
    let mut exons = Vec::new();
    let mut junctions = Vec::new();
    let mut pos = start; // 参考坐标游标
    let mut block_start: Option<u32> = None;
    let mut num = 0u32;
    let mut ops = 0u32;
    for ch in cigar.chars() {
        if ch.is_ascii_digit() {
            num = num * 10 + ch.to_digit(10).unwrap();
            continue;
        }
        let len = num;
        num = 0;
        ops += 1;
        match ch {
            'M' | '=' | 'X' => {
                if block_start.is_none() {
                    block_start = Some(pos);
                }
                pos += len;
            }
            'N' => {
                if let Some(bs) = block_start.take() {
                    exons.push((bs, pos));
                }
                junctions.push((pos, pos + len));
                pos += len;
            }
            'D' => {
                // 缺失不断开外显子块（结构层面仍在同一外显子内），坐标推进
                pos += len;
            }
            'I' | 'S' => {} // 插入/soft clip 不占参考坐标
            'H' | 'P' => {}
            _ => bail!("未知 CIGAR 操作: {ch}"),
        }
    }
    if let Some(bs) = block_start.take() {
        exons.push((bs, pos));
    }
    if ops == 0 {
        bail!("空 CIGAR");
    }
    Ok((exons, junctions, pos))
}

/// 经 samtools 子进程流式读 BAM。`extra_args` 追加在 `view` 后（如区域）。
pub fn read_bam(
    bam: &std::path::Path,
    samtools: &str,
    min_mapq: u8,
    threads: usize,
) -> anyhow::Result<impl Iterator<Item = anyhow::Result<AlnRead>>> {
    let mut child = std::process::Command::new(samtools)
        .arg("view")
        .arg("-F")
        .arg("260") // 排 unmapped+secondary（supplementary 在解析处再排，兼容旧 samtools）
        .arg("-q")
        .arg(min_mapq.to_string())
        .arg("--threads")
        .arg(threads.to_string())
        .arg(bam)
        .stdout(std::process::Stdio::piped())
        .spawn()
        .with_context(|| format!("spawn {samtools} view {}", bam.display()))?;
    let stdout = child.stdout.take().expect("piped stdout");
    let reader = std::io::BufReader::new(stdout);
    let mut lines = std::io::BufRead::lines(reader);
    Ok(std::iter::from_fn(move || {
        for line in lines.by_ref() {
            match line {
                Ok(text) => match parse_sam_line(&text) {
                    Ok(Some(rec)) => return Some(Ok(rec)),
                    Ok(None) => continue,
                    Err(e) => return Some(Err(e)),
                },
                Err(e) => return Some(Err(e.into())),
            }
        }
        let _ = child.wait();
        None
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_cigar_blocks_and_junctions() {
        // 100M 500N 50M 2I 30M 3D 20M：外显子 [100,200) [700,803)（3D 不断块但推进坐标）
        let r = parse_sam_line(
            "read1\t0\tchr1\t100\t60\t100M500N50M2I30M3D20M\t*\t0\t0\tACGT\tIIII",
        )
        .unwrap()
        .unwrap();
        assert_eq!(r.exons, vec![(100, 200), (700, 803)]);
        assert_eq!(r.junctions, vec![(200, 700)]);
        assert_eq!(r.end, 803);
        assert_eq!(r.strand, '+');
    }

    #[test]
    fn skips_secondary_and_reverse() {
        assert!(parse_sam_line("r\t256\tchr1\t1\t60\t10M\t*\t0\t0\tA\tI").unwrap().is_none());
        let r = parse_sam_line("r\t16\tchr1\t50\t60\t10M\t*\t0\t0\tA\tI").unwrap().unwrap();
        assert_eq!(r.strand, '-');
    }
}

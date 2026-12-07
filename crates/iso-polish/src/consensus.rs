//! 簇内共识（M2）：最长 read 为 backbone，其余 read 半全局带式比对上来，逐列多数票。
//!
//! 比对：线性空位罚分 + 两端自由（overlap 型半全局），带式 DP（带宽自适应长度差），
//! 容忍 read 端部 soft-clip 与长度差。投票：替换/缺失按列多数（质量分加权），
//! 插入按"携带 read 数 ≥ 覆盖该边界 read 数的 50%"才纳入，逐插入列再取多数碱基。

use crate::sam::AlnRead;

pub struct Consensus {
    pub seq: Vec<u8>,
    pub n_reads: usize,
    pub mean_depth: f64,
    /// 每个共识碱基的多数票置信（胜方 / 碱基票总数；插入块为携带率）。单 read 共识全 1.0。
    /// 共识引导纠错（correct.rs）的替换决策只采纳 col_frac > 阈值的列。
    pub col_frac: Vec<f32>,
    /// 该列"存在"的置信（碱基票 / 含缺失票的总票；插入块为携带率）。
    /// 补缺失决策要求 presence 与 frac 双过阈——缺失票接近半数的列不许补。
    pub col_presence: Vec<f32>,
    /// 该列的投票 read 数（插入块为携带 read 数）。单投票者列的 col_frac=1.0 是
    /// 伪置信（一个 read 自投全票），纠错必须同时要求 depth 达标（correct.rs）。
    pub col_depth: Vec<u32>,
}

const MATCH: i32 = 2;
const MISMATCH: i32 = -2;
// 仿射空位（实付 open+extend*len）：1bp indel = 9 分。
// 必须远大于"移框把一个错配变成匹配"的收益（MATCH-MISMATCH=4），否则 DP 在 SNP
// 密集窗口会把错配系统性地改成 gap+移框，各 read 的票落进不同列（曾致共识平局/虚构 indel）。
const GAP_OPEN: i32 = 8;
const GAP_EXTEND: i32 = 1;

/// gap 左对齐归一化（VCF 式，任意长度）：含重复语境下 indel 放置位置的歧义会让
/// 携带票分散到相邻边界、凑不够多数而丢失（共识随之缺/多碱基）。把每个
/// [匹配, gap-run] 模式中 run 末位碱基 == 锚定匹配碱基的 gap 整 run 左移一位
/// （插入 run 序列随之旋转、缺失 run 沿 backbone 滑动），迭代至不动点，
/// 使各 read 的等价放法聚合到同一最左边界再投票。
pub(crate) fn normalize_homopolymer_gaps(aln: &mut [(Option<usize>, Option<usize>)], read: &[u8], backbone: &[u8]) {
    let mut i = 0;
    while i + 1 < aln.len() {
        let (Some(rp), Some(bp)) = aln[i] else {
            i += 1;
            continue;
        };
        // 插入 run：连续 (Some, None)
        let mut j = i + 1;
        while j < aln.len() && aln[j].0.is_some() && aln[j].1.is_none() {
            j += 1;
        }
        let l_ins = j - (i + 1);
        if l_ins > 0 && read[rp + l_ins] == backbone[bp] {
            // [M(rp,bp), I(rp+1..=rp+L)] → [I(rp..=rp+L-1), M(rp+L,bp)]
            for k in 0..l_ins {
                aln[i + k] = (Some(rp + k), None);
            }
            aln[i + l_ins] = (Some(rp + l_ins), Some(bp));
            i = i.saturating_sub(1);
            continue;
        }
        // 缺失 run：连续 (None, Some)
        let mut j = i + 1;
        while j < aln.len() && aln[j].0.is_none() && aln[j].1.is_some() {
            j += 1;
        }
        let l_del = j - (i + 1);
        if l_del > 0 && backbone[bp + l_del] == backbone[bp] {
            // [M(rp,bp), D(bp+1..=bp+L)] → [D(bp..=bp+L-1), M(rp,bp+L)]
            for k in 0..l_del {
                aln[i + k] = (None, Some(bp + k));
            }
            aln[i + l_del] = (Some(rp), Some(bp + l_del));
            i = i.saturating_sub(1);
            continue;
        }
        i += 1;
    }
}

/// 带式 DP 得分（仿射空位三状态，无回溯），供 medoid 相似度评分：
/// 相似度 = score / (2 × max(m, n))（MATCH=2 的满配分归一，单调等价于一致度）。
pub fn align_score(read: &[u8], backbone: &[u8]) -> f64 {
    let (m, n) = (read.len(), backbone.len());
    if m == 0 || n == 0 {
        return 0.0;
    }
    const NEG: i32 = i32::MIN / 4;
    let band = (100 + m.abs_diff(n)).min(n.max(m)).min(1000) as i64;
    let center = |i: usize| -> i64 { i as i64 * n as i64 / m as i64 };
    // 三状态滚动行：M=匹配/错配结尾，X=消耗 read（backbone 空位），Y=消耗 backbone（read 空位）
    let mut pm = vec![NEG; n + 1];
    let mut px = vec![NEG; n + 1];
    let mut py = vec![NEG; n + 1];
    for j in 0..=n {
        pm[j] = 0; // backbone 前缀自由
    }
    let mut cm = vec![NEG; n + 1];
    let mut cx = vec![NEG; n + 1];
    let mut cy = vec![NEG; n + 1];
    let mut col_end = NEG;
    for i in 1..=m {
        cm.iter_mut().for_each(|v| *v = NEG);
        cx.iter_mut().for_each(|v| *v = NEG);
        cy.iter_mut().for_each(|v| *v = NEG);
        cm[0] = 0; // read 前缀自由
        let c = center(i);
        let lo = (c - band).max(1) as usize;
        let hi = ((c + band) as usize).min(n);
        for j in lo..=hi {
            let s = if read[i - 1] == backbone[j - 1] { MATCH } else { MISMATCH };
            cm[j] = pm[j - 1].max(px[j - 1]).max(py[j - 1]) + s;
            // X：消耗 read[i-1]、backbone 空位——从上一行转移，沿 i 延伸
            cx[j] = (pm[j] - GAP_OPEN - GAP_EXTEND)
                .max(px[j] - GAP_EXTEND)
                .max(py[j] - GAP_OPEN - GAP_EXTEND);
            // Y：消耗 backbone[j-1]、read 空位——从本行左侧转移，沿 j 延伸
            cy[j] = (cm[j - 1] - GAP_OPEN - GAP_EXTEND)
                .max(cy[j - 1] - GAP_EXTEND)
                .max(cx[j - 1] - GAP_OPEN - GAP_EXTEND);
        }
        col_end = col_end.max(cm[n]).max(cx[n]).max(cy[n]);
        std::mem::swap(&mut pm, &mut cm);
        std::mem::swap(&mut px, &mut cx);
        std::mem::swap(&mut py, &mut cy);
    }
    let row_end = pm.iter().max().copied().unwrap_or(NEG)
        .max(px.iter().max().copied().unwrap_or(NEG))
        .max(py.iter().max().copied().unwrap_or(NEG));
    let best = row_end.max(col_end);
    if best <= 0 {
        return 0.0;
    }
    best as f64 / (2 * m.max(n)) as f64
}

/// 半全局带式比对 read → backbone（仿射空位三状态），返回列对应
/// (Option<read_pos>, Option<backbone_pos>)。(Some,None)=read 插入，(None,Some)=read 缺失。
pub fn align_to_backbone(read: &[u8], backbone: &[u8]) -> Vec<(Option<usize>, Option<usize>)> {
    let (m, n) = (read.len(), backbone.len());
    if m == 0 || n == 0 {
        return Vec::new();
    }
    const NEG: i32 = i32::MIN / 4;
    let band = (100 + m.abs_diff(n)).min(n.max(m)).min(1000) as i64;
    let center = |i: usize| -> i64 { i as i64 * n as i64 / m as i64 };
    let width = (2 * band + 1) as usize;
    // 状态编码：0=M 1=X(read 插入) 2=Y(read 缺失)
    // trace 每细胞 1 字节：bits[0:2]=M 前驱状态，bit2=X 前驱(0=M,1=X)，bit3=Y 前驱(0=M,1=Y)
    let mut trace = vec![0u8; (m + 1) * width];
    let mut lo_arr = vec![0usize; m + 1];
    let mut pm = vec![NEG; n + 1];
    let mut px = vec![NEG; n + 1];
    let mut py = vec![NEG; n + 1];
    for j in 0..=n {
        pm[j] = 0; // backbone 前缀自由
    }
    let mut cm = vec![NEG; n + 1];
    let mut cx = vec![NEG; n + 1];
    let mut cy = vec![NEG; n + 1];
    // 终点候选：(score, i, j, state)
    let mut best = (NEG, 0usize, 0usize, 0u8);
    for i in 1..=m {
        cm.iter_mut().for_each(|v| *v = NEG);
        cx.iter_mut().for_each(|v| *v = NEG);
        cy.iter_mut().for_each(|v| *v = NEG);
        cm[0] = 0; // read 前缀自由
        let c = center(i);
        let lo = (c - band).max(1) as usize;
        let hi = ((c + band) as usize).min(n);
        lo_arr[i] = lo;
        for j in lo..=hi {
            let s = if read[i - 1] == backbone[j - 1] { MATCH } else { MISMATCH };
            // M
            let (mut bv, mut bs) = (pm[j - 1], 0u8);
            if px[j - 1] > bv { bv = px[j - 1]; bs = 1; }
            if py[j - 1] > bv { bv = py[j - 1]; bs = 2; }
            cm[j] = bv + s;
            // X：从上一行 (i-1, j)
            let (mut xv, mut xs) = (pm[j] - GAP_OPEN - GAP_EXTEND, 0u8);
            if px[j] - GAP_EXTEND > xv { xv = px[j] - GAP_EXTEND; xs = 1; }
            cx[j] = xv;
            // Y：从本行 (i, j-1)
            let (mut yv, mut ys) = (cm[j - 1] - GAP_OPEN - GAP_EXTEND, 0u8);
            if cy[j - 1] - GAP_EXTEND > yv { yv = cy[j - 1] - GAP_EXTEND; ys = 1; }
            cy[j] = yv;
            let off = i * width + (j - lo);
            trace[off] = bs | (xs << 2) | (ys << 3);
        }
        // 行尾（最后一列）终点候选（read 后缀自由）
        if cx[n] > best.0 { best = (cx[n], i, n, 1); }
        if cy[n] > best.0 { best = (cy[n], i, n, 2); }
        if cm[n] > best.0 { best = (cm[n], i, n, 0); }
        std::mem::swap(&mut pm, &mut cm);
        std::mem::swap(&mut px, &mut cx);
        std::mem::swap(&mut py, &mut cy);
    }
    // 最后一行终点候选（backbone 后缀自由）
    for j in 0..=n {
        if pm[j] > best.0 { best = (pm[j], m, j, 0); }
        if px[j] > best.0 { best = (px[j], m, j, 1); }
        if py[j] > best.0 { best = (py[j], m, j, 2); }
    }
    if best.0 <= 0 {
        return Vec::new(); // 无可信比对（分歧过大）
    }
    let (mut i, mut j, mut st) = (best.1, best.2, best.3);
    let mut cols = Vec::new();
    while i > 0 && j > 0 {
        let lo = lo_arr[i];
        if j < lo || j >= lo + width {
            break;
        }
        let t = trace[i * width + (j - lo)];
        match st {
            0 => {
                cols.push((Some(i - 1), Some(j - 1)));
                st = t & 3;
                i -= 1;
                j -= 1;
            }
            1 => {
                cols.push((Some(i - 1), None));
                st = if (t >> 2) & 1 == 0 { 0 } else { 1 };
                i -= 1;
            }
            _ => {
                cols.push((None, Some(j - 1)));
                st = if (t >> 3) & 1 == 0 { 0 } else { 2 };
                j -= 1;
            }
        }
    }
    cols.reverse();
    cols
}

#[inline]
fn base_weight(qual: &Option<Vec<u8>>, pos: usize) -> u32 {
    match qual {
        Some(q) if pos < q.len() => (q[pos].saturating_sub(33) as u32).max(1),
        _ => 1,
    }
}

/// 插入落票前的锚定检查：插入点之后在该 read 比对里（后续 15 列内）还需 ≥5 个
/// 匹配列——末端 ragged read 的"插入"多为其端部错误（比对在其后很快终止），
/// 真实插入自有延伸过去的 read 携带。read 末端（无后续列）一律不锚定。
fn insertion_anchored(aln: &[(Option<usize>, Option<usize>)], next_idx: usize) -> bool {
    aln[next_idx..(next_idx + 15).min(aln.len())]
        .iter()
        .filter(|(rp, bp)| rp.is_some() && bp.is_some())
        .count()
        >= 5
}

/// 单 read 的投票累加：替换/缺失入 cols，插入入 ins（锚定在其后边界），覆盖计数。
fn vote_read(
    r: &AlnRead,
    aln: &[(Option<usize>, Option<usize>)],
    cols: &mut [[u64; 5]],
    ins: &mut [Vec<(Vec<u8>, u32)>],
    cover: &mut [u64],
    cover_boundary: &mut [u64],
) {
    let mut last_bp: Option<usize> = None;
    let mut pending: Vec<u8> = Vec::new();
    let mut pending_w = 0u32;
    macro_rules! flush {
        ($idx:expr) => {
            if !pending.is_empty() {
                if insertion_anchored(aln, $idx) {
                    let at = last_bp.map(|b| b + 1).unwrap_or(0);
                    ins[at].push((std::mem::take(&mut pending), pending_w.max(1)));
                } else {
                    pending.clear();
                }
                pending_w = 0;
            }
        };
    }
    for (idx, &(rp, bp)) in aln.iter().enumerate() {
        match (rp, bp) {
            (Some(rp), Some(bp)) => {
                flush!(idx);
                let b = r.seq[rp].to_ascii_uppercase();
                let w = base_weight(&r.qual, rp) as u64;
                let k = match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => 4,
                };
                cols[bp][k] += w;
                cover[bp] += 1;
                cover_boundary[bp] += 1;
                last_bp = Some(bp);
            }
            (Some(rp), None) => {
                pending.push(r.seq[rp]);
                pending_w = pending_w.max(base_weight(&r.qual, rp));
            }
            (None, Some(bp)) => {
                flush!(idx);
                cols[bp][4] += 1;
                cover[bp] += 1;
                cover_boundary[bp] += 1;
                last_bp = Some(bp);
            }
            (None, None) => {}
        }
    }
    flush!(aln.len());
}

/// 一组 read（同一 isoform 组）→ 共识序列。
///
/// backbone 两轮制：先以最长 read 为临时 backbone 计算各 read 一致度，
/// 取一致度最高者（medoid 近似，平手取更长）为正式 backbone——最长 read 倾向
/// 携带更多插入错误，错误密集区（同聚物）会污染列坐标系使投票系统性跑偏。
///
/// 投票再两轮迭代（racon 式精炼）：第一轮以 medoid 为参考出草稿；第二轮把全部
/// read 重比对到**草稿**再投票——草稿错误率比任何单 read 低一个数量级，高错误率下
/// read 自带局部错误造成的 indel 放置散射（同一边界凑不齐多数）在干净参考上收敛。
/// 若第二轮仍有改动则来第三轮（封顶）。
pub fn build_consensus(reads: &[AlnRead], idxs: &[usize]) -> Consensus {
    assert!(!idxs.is_empty());
    if idxs.len() == 1 {
        let r = &reads[idxs[0]];
        return Consensus { seq: r.seq.clone(), n_reads: 1, mean_depth: 1.0,
                           col_frac: vec![1.0; r.seq.len()],
                           col_presence: vec![1.0; r.seq.len()],
                           col_depth: vec![1; r.seq.len()] };
    }
    // 超大组降采样到 ~500：更多深度对共识无增量，只涨算力
    let idxs: Vec<usize> = if idxs.len() > 500 {
        let step = idxs.len().div_ceil(500);
        idxs.iter().step_by(step).copied().collect()
    } else {
        idxs.to_vec()
    };
    let idxs = &idxs[..];
    // medoid backbone：与代表集平均一致度最高者（平手取更长）。
    // 注意不能只对单一临时 backbone 打分——那会让临时 backbone 以 1.0 自相关恒胜。
    // 小组精确全对全，大组等距抽样 16 代表（候选也限于代表集，O(16²) 封顶）。
    let sample: Vec<usize> = if idxs.len() <= 30 {
        idxs.to_vec()
    } else {
        let step = idxs.len() / 16;
        idxs.iter().step_by(step).copied().collect()
    };
    let mut bi = sample[0];
    let mut best_ident = -1.0f64;
    for &ri in &sample {
        let (mut score, mut cnt) = (0f64, 0u32);
        for &rj in &sample {
            if rj == ri {
                continue;
            }
            let sim = align_score(&reads[ri].seq, &reads[rj].seq);
            if sim > 0.0 {
                score += sim;
                cnt += 1;
            }
        }
        let ident = if cnt == 0 { 0.0 } else { score / cnt as f64 };
        if ident > best_ident
            || (ident == best_ident && reads[ri].seq.len() > reads[bi].seq.len())
        {
            best_ident = ident;
            bi = ri;
        }
    }
    let draft = vote_consensus(reads, idxs, &reads[bi].seq);
    let r2 = vote_consensus(reads, idxs, &draft.seq);
    if r2.seq == draft.seq {
        return r2;
    }
    vote_consensus(reads, idxs, &r2.seq)
}

/// 以 reference 为坐标系投票出共识：全部 read 半全局比对上来，逐列多数票。
/// 轻量单轮共识：最长 read 为参考、全部 read 比对上来一轮投票。
/// 供 CCS（多 pass 近 identical 分子）使用——不需要 medoid 多轮精炼，
/// 比 build_consensus 快一个数量级（省掉 O(n²) 的 medoid 全对全与多轮重比对）。
pub fn build_consensus_light(reads: &[AlnRead], idxs: &[usize]) -> Consensus {
    assert!(!idxs.is_empty());
    if idxs.len() == 1 {
        let r = &reads[idxs[0]];
        return Consensus { seq: r.seq.clone(), n_reads: 1, mean_depth: 1.0,
                           col_frac: vec![1.0; r.seq.len()],
                           col_presence: vec![1.0; r.seq.len()],
                           col_depth: vec![1; r.seq.len()] };
    }
    // 最长 read 为参考（多 pass 近 identical，最长者覆盖最全）
    let bi = *idxs.iter().max_by_key(|&&i| reads[i].seq.len()).unwrap();
    vote_consensus(reads, idxs, &reads[bi].seq)
}

fn vote_consensus(reads: &[AlnRead], idxs: &[usize], reference: &[u8]) -> Consensus {
    let n = reference.len();
    let mut cols = vec![[0u64; 5]; n];
    let mut ins: Vec<Vec<(Vec<u8>, u32)>> = vec![Vec::new(); n + 1];
    let mut cover = vec![0u64; n];
    let mut cover_boundary = vec![0u64; n + 1];
    for &ri in idxs {
        let r = &reads[ri];
        let mut aln = align_to_backbone(&r.seq, reference);
        normalize_homopolymer_gaps(&mut aln, &r.seq, reference);
        vote_read(r, &aln, &mut cols, &mut ins, &mut cover, &mut cover_boundary);
    }
    finalize(reference, &cols, &ins, &cover, &cover_boundary, idxs.len())
}

/// 汇总投票 → 共识序列（含逐列置信 col_frac / col_presence）。
fn finalize(
    backbone: &[u8],
    cols: &[[u64; 5]],
    ins: &[Vec<(Vec<u8>, u32)>],
    cover: &[u64],
    cover_boundary: &[u64],
    n_reads: usize,
) -> Consensus {
    // 插入决策先行：±POOL_W 窗口内 pooling（高错误率下同一插入事件被 read 自带
    // 局部错误散射到相邻边界，单边界凑不齐多数；同 isoform 组内窗口里的多个插入
    // 几乎必是同一事件的散射）。携带率过阈则在窗口最左（左对齐后的正则）边界 emit。
    const POOL_W: usize = 4;
    let n_b = ins.len();
    let mut emit_at: Vec<Option<Vec<u8>>> = vec![None; n_b];
    let mut emit_carry: Vec<f32> = vec![0.0; n_b];
    let mut emit_n: Vec<u32> = vec![0; n_b];
    let mut consumed = vec![false; n_b];
    for b in 0..n_b {
        if consumed[b] || ins[b].is_empty() {
            continue;
        }
        // 向右 pooling [b, b+POOL_W]
        let hi = (b + POOL_W + 1).min(n_b);
        let mut pool: Vec<&(Vec<u8>, u32)> = Vec::new();
        let mut max_cover = 0u64;
        for bb in b..hi {
            if !consumed[bb] {
                pool.extend(ins[bb].iter());
                max_cover = max_cover.max(cover_boundary[bb]);
            }
        }
        let n_carrier = pool.len() as u64;
        // ≥2 携带者且过半才 emit：末端/低覆盖区单携带者平局即收会混进噪声
        if n_carrier < 2 || n_carrier * 2 < max_cover.max(1) {
            continue; // 凑不齐多数：本边界不 emit，窗口内后续边界仍有机会自成一族
        }
        for c in b..hi {
            consumed[c] = true;
        }
        // 众数长度（按权重），再逐列多数碱基
        let mut by_len: std::collections::BTreeMap<usize, (u64, Vec<&[u8]>)> = std::collections::BTreeMap::new();
        for (s, w) in &pool {
            let e = by_len.entry(s.len()).or_default();
            e.0 += *w as u64;
            e.1.push(s);
        }
        let Some((_, (_, seqs))) = by_len.into_iter().max_by_key(|(_, (w, _))| *w) else { continue };
        let l = seqs[0].len();
        let mut out = Vec::with_capacity(l);
        for pos in 0..l {
            let mut cnt = [0u64; 4];
            for s in &seqs {
                let k = match s[pos].to_ascii_uppercase() {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                cnt[k] += 1;
            }
            out.push(b"ACGT"[cnt.iter().enumerate().max_by_key(|(_, v)| *v).unwrap().0]);
        }
        emit_at[b] = Some(out);
        emit_carry[b] = (n_carrier as f32 / max_cover.max(1) as f32).min(1.0);
        emit_n[b] = n_carrier as u32;
    }

    let mut seq = Vec::with_capacity(backbone.len());
    let mut frac: Vec<f32> = Vec::with_capacity(backbone.len());
    let mut pres: Vec<f32> = Vec::with_capacity(backbone.len());
    let mut dep: Vec<u32> = Vec::with_capacity(backbone.len());
    let mut depth_sum = 0u64;
    let mut push_ins = |seq: &mut Vec<u8>, frac: &mut Vec<f32>, pres: &mut Vec<f32>, dep: &mut Vec<u32>, b: usize, n_carry: u32| {
        if let Some(s) = &emit_at[b] {
            seq.extend_from_slice(s);
            frac.extend(std::iter::repeat(emit_carry[b]).take(s.len()));
            pres.extend(std::iter::repeat(emit_carry[b]).take(s.len()));
            dep.extend(std::iter::repeat(n_carry).take(s.len()));
        }
    };
    // 起点插入（锚在边界 0）
    push_ins(&mut seq, &mut frac, &mut pres, &mut dep, 0, emit_n[0]);
    for (i, col) in cols.iter().enumerate() {
        depth_sum += cover[i];
        let total: u64 = col.iter().sum();
        if total == 0 {
            continue;
        }
        if col[4] * 2 > total {
            continue; // 多数缺失 → 删除该列
        }
        let (mut best_k, mut best_v) = (0usize, 0u64);
        for (k, &v) in col[..4].iter().enumerate() {
            if v > best_v {
                best_v = v;
                best_k = k;
            }
        }
        seq.push(b"ACGT"[best_k]);
        // 替换置信 = 胜方 / 碱基票总数（缺失票不稀释替换证据）
        let base_total: u64 = col[..4].iter().sum();
        frac.push(best_v as f32 / base_total.max(1) as f32);
        // 存在置信 = 碱基票 / 含缺失票总票（补缺失决策用）
        pres.push(base_total as f32 / total as f32);
        dep.push(cover[i] as u32);
        if i + 1 < n_b {
            push_ins(&mut seq, &mut frac, &mut pres, &mut dep, i + 1, emit_n[i + 1]);
        }
    }
    let mean_depth = if cols.is_empty() { 0.0 } else { depth_sum as f64 / cols.len() as f64 };
    Consensus { seq, n_reads, mean_depth, col_frac: frac, col_presence: pres, col_depth: dep }
}
#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::SmallRng;
    use rand::{Rng, SeedableRng};

    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

    fn random_seq(rng: &mut SmallRng, len: usize) -> Vec<u8> {
        (0..len).map(|_| BASES[rng.random_range(0..4)]).collect()
    }

    fn corrupt(rng: &mut SmallRng, truth: &[u8], rate: f64) -> Vec<u8> {
        let mut out = Vec::with_capacity(truth.len());
        for &b in truth {
            let r: f64 = rng.random();
            if r < rate * 0.7 {
                let alt: Vec<u8> = BASES.iter().copied().filter(|&x| x != b).collect();
                out.push(alt[rng.random_range(0..3)]);
            } else if r < rate * 0.85 {
                out.push(b);
                out.push(BASES[rng.random_range(0..4)]);
            } else if r < rate {
                // 删除
            } else {
                out.push(b);
            }
        }
        out
    }

    fn mkread(name: &str, seq: Vec<u8>) -> AlnRead {
        AlnRead { name: name.into(), chrom: "c".into(), strand: '+', start: 1, end: 1,
                  mapq: 60, exons: vec![], junctions: vec![], seq, qual: None }
    }

    #[test]
    fn majority_vote_recovers_truth() {
        // 工作点（reads-ec 纠错后残余 ~1-3%）：16 read @ 3% 应精确复原
        let mut rng = SmallRng::seed_from_u64(11);
        let truth = random_seq(&mut rng, 1500);
        let mut reads = Vec::new();
        for i in 0..16 {
            reads.push(mkread(&format!("r{i}"), corrupt(&mut rng, &truth, 0.03)));
        }
        let idxs: Vec<usize> = (0..reads.len()).collect();
        let cons = build_consensus(&reads, &idxs);
        assert_eq!(cons.seq, truth, "depth={:.1}", cons.mean_depth);
    }

    #[test]
    fn majority_vote_high_error_stress() {
        // 应力（8% 原始 CLR 错误）：允许 ~1bp/1500 的统计噪声底（低覆盖区
        // ≥2 携带的假插入），但不许系统性跑偏（移码/成段错误）
        let mut rng = SmallRng::seed_from_u64(11);
        let truth = random_seq(&mut rng, 1500);
        let mut reads = Vec::new();
        for i in 0..16 {
            reads.push(mkread(&format!("r{i}"), corrupt(&mut rng, &truth, 0.08)));
        }
        let idxs: Vec<usize> = (0..reads.len()).collect();
        let cons = build_consensus(&reads, &idxs);
        assert!((cons.seq.len() as i64 - truth.len() as i64).abs() <= 3,
                "len cons {} truth {}", cons.seq.len(), truth.len());
        // 逐碱基一致度（allowing 小 indel 造成的局部错位：用 k-mer 命中率估计）
        let k = 31;
        let truth_kmers: std::collections::HashSet<u64> = himt_seq::kmer::kmers(&truth, k)
            .map(|(x, _)| himt_seq::kmer::canonical(x, k))
            .collect();
        let hit = himt_seq::kmer::kmers(&cons.seq, k)
            .map(|(x, _)| himt_seq::kmer::canonical(x, k))
            .filter(|x| truth_kmers.contains(x))
            .count();
        let total = cons.seq.len().saturating_sub(k - 1);
        let ident = hit as f64 / total as f64;
        assert!(ident > 0.98, "kmer identity={ident:.4}");
    }

    #[test]
    fn single_read_passthrough() {
        let r = mkread("solo", b"ACGTACGT".to_vec());
        let cons = build_consensus(&[r], &[0]);
        assert_eq!(cons.seq, b"ACGTACGT");
    }
}

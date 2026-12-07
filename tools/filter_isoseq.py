#!/usr/bin/env python3
"""Iso-Seq 高置信 read 过滤（宁缺毋滥版）。

剔除：
  - 无 junction 且落在注释 exon 之外（gDNA / pre-mRNA / 基因间区）
  - 任一 junction 在 read 自身链向上非经典（非 GT-AG/GC-AG/AT-AC，
    多为 minimap2 链不一致或错误放置的乱飘 junction）
  - 任一 junction 为"注释外且全基因组单例"（随机比对错误）

保留：全部 junction 经典，且每个 junction 要么在参考注释内、要么全基因组 ≥2 read 支持。
无 junction 但完整落在注释 exon 内的 read 作为单外显子转录本保留。

用法:
  filter_isoseq.py --bam in.bam --genome genome.fa --gff ref.gff3 \
      --out-bam out.bam [--out-fq out.fq] [--min-novel-support 2] [--junc-tol 3]
"""
import argparse
import bisect
import re
import subprocess
import sys
from collections import Counter

CANON = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}
COMP = str.maketrans('ACGTN', 'TGCAN')


def revcomp(s):
    return s.translate(COMP)[::-1]


def load_gff(gff):
    """返回 (anno_introns:set[(s,e,strand)], exon_ivals:list[(s,e)] 按起点排序)。"""
    tx_exons = {}
    exon_ivals = []
    for line in open(gff):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon':
            continue
        s, e, strand = int(f[3]), int(f[4]), f[6]
        exon_ivals.append((s, e))
        m = re.search(r'Parent=([^;]+)', f[8])
        if m:
            tx_exons.setdefault(m.group(1), []).append((s, e, strand))
    anno = set()
    for tx, ex in tx_exons.items():
        ex.sort()
        for i in range(len(ex) - 1):
            anno.add((ex[i][1] + 1, ex[i + 1][0] - 1, ex[i][2]))
    exon_ivals.sort()
    return anno, exon_ivals


class Ivls:
    def __init__(self, ivals):
        self.ivals = ivals
        self.starts = [x[0] for x in ivals]

    def overlaps(self, s, e):
        i = bisect.bisect_right(self.starts, e) - 1
        while i >= 0 and self.ivals[i][1] >= s:
            if self.ivals[i][0] <= e and self.ivals[i][1] >= s:
                return True
            i -= 1
        return False

    def contained(self, s, e):
        """[s,e] 是否完整落在某个区间内部（单外显子转录本判定）。"""
        i = bisect.bisect_right(self.starts, s) - 1
        while i >= 0 and self.ivals[i][1] >= s:
            if self.ivals[i][0] <= s and self.ivals[i][1] >= e:
                return True
            i -= 1
        return False


def fetch_seq(genome, chrom):
    fa = subprocess.run(['samtools', 'faidx', genome, chrom],
                        capture_output=True, text=True).stdout
    return ''.join(fa.splitlines()[1:]).upper()


def parse_juncs(cigar, start):
    """返回 (junctions[(s,e)] 1-based intron 坐标, ref_end)。"""
    pos = start
    juncs = []
    for num, op in re.findall(r'(\d+)([MIDNSHP])', cigar):
        num = int(num)
        if op in 'M=X':
            pos += num
        elif op == 'N':
            juncs.append((pos, pos + num - 1))
            pos += num
        elif op == 'D':
            pos += num
    return juncs, pos


def canonical(gseq, s, e, strand):
    d = gseq[s - 1: s + 1]
    a = gseq[e - 2: e]
    if strand == '-':
        d, a = revcomp(a), revcomp(d)
    return (d, a) in CANON


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bam', required=True)
    ap.add_argument('--genome', required=True)
    ap.add_argument('--gff', required=True)
    ap.add_argument('--out-bam', required=True)
    ap.add_argument('--out-fq')
    ap.add_argument('--min-novel-support', type=int, default=2)
    ap.add_argument('--junc-tol', type=int, default=3)
    args = ap.parse_args()

    anno_introns, exon_ivals = load_gff(args.gff)
    exon_idx = Ivls(exon_ivals)
    by_strand = {}
    for s, e, st in anno_introns:
        by_strand.setdefault(st, []).append((s, e))
    for st in by_strand:
        by_strand[st].sort()

    def is_anno(s, e, strand):
        lst = by_strand.get(strand, [])
        i = bisect.bisect_left(lst, (s - args.junc_tol, 0))
        for j in range(max(0, i - 1), min(len(lst), i + 2)):
            if abs(lst[j][0] - s) <= args.junc_tol and abs(lst[j][1] - e) <= args.junc_tol:
                return True
        return False

    # 第一遍：统计每个 junction 的支持数（全基因组）
    support = Counter()
    gseq_cache = {}
    p = subprocess.run(['samtools', 'view', '-F', '260', args.bam],
                       capture_output=True, text=True)
    for line in p.stdout.splitlines():
        f = line.split('\t')
        if f[2] == '*':
            continue
        strand = '-' if (int(f[1]) & 16) else '+'
        juncs, _ = parse_juncs(f[5], int(f[3]))
        for (s, e) in juncs:
            support[(s, e, strand)] += 1

    # 第二遍：过滤
    stats = Counter()
    out_lines = []
    fq_records = []
    p = subprocess.run(['samtools', 'view', '-F', '260', args.bam],
                       capture_output=True, text=True)
    for line in p.stdout.splitlines():
        f = line.split('\t')
        if f[2] == '*':
            stats['unmapped'] += 1
            continue
        stats['total'] += 1
        strand = '-' if (int(f[1]) & 16) else '+'
        start = int(f[3])
        juncs, ref_end = parse_juncs(f[5], start)
        if f[2] not in gseq_cache:
            gseq_cache[f[2]] = fetch_seq(args.genome, f[2])
        gseq = gseq_cache[f[2]]

        keep = True
        reason = None
        if not juncs:
            if exon_idx.contained(start, ref_end):
                reason = 'single_exon_ok'
            else:
                keep = False
                reason = 'gDNA_no_junction'
        else:
            for (s, e) in juncs:
                if not canonical(gseq, s, e, strand):
                    keep = False
                    reason = 'noncanon_junction'
                    break
                if not is_anno(s, e, strand) and support[(s, e, strand)] < args.min_novel_support:
                    keep = False
                    reason = 'novel_singleton'
                    break
            else:
                reason = 'clean'
        if keep:
            stats[reason] += 1
            out_lines.append(line)
            if args.out_fq:
                seq = f[9]
                qual = f[10] if len(f) > 10 and f[10] != '*' else 'I' * len(seq)
                fq_records.append((f[0], seq, qual))
        else:
            stats[reason] += 1

    # 写 BAM（先写临时 SAM 再转换，避免 stdin 头/体拼接问题）
    import os
    import tempfile
    header = subprocess.run(['samtools', 'view', '-H', args.bam],
                            capture_output=True, text=True).stdout
    if not header.endswith('\n'):
        header += '\n'
    tmp = tempfile.NamedTemporaryFile('w', suffix='.sam', delete=False,
                                      dir=os.path.dirname(os.path.abspath(args.out_bam)))
    tmp.write(header)
    for ln in out_lines:
        tmp.write(ln + '\n')
    tmp.close()
    w = subprocess.run(['samtools', 'view', '-b', '-o', args.out_bam, tmp.name])
    os.unlink(tmp.name)
    if w.returncode != 0:
        sys.exit('samtools view -b failed')
    subprocess.run(['samtools', 'index', '-c', args.out_bam])
    if args.out_fq:
        with open(args.out_fq, 'w') as fh:
            for name, seq, qual in fq_records:
                fh.write(f'@{name}\n{seq}\n+\n{qual}\n')

    total = stats['total']
    print(f"[filter] {args.bam}")
    print(f"  总 read: {total}")
    for r in ('clean', 'single_exon_ok', 'gDNA_no_junction', 'noncanon_junction', 'novel_singleton'):
        n = stats[r]
        kept = r in ('clean', 'single_exon_ok')
        print(f"  {'保留' if kept else '剔除'} {r}: {n} ({n/total*100:.1f}%)")
    kept_n = stats['clean'] + stats['single_exon_ok']
    print(f"  保留合计: {kept_n} ({kept_n/total*100:.1f}%)")


if __name__ == '__main__':
    main()

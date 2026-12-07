#!/usr/bin/env python3
"""dedup_zmw.py -- molecular-level dedup of multi-pass PacBio subreads after reads-ec.

reads-ec renames output records to sequential @<sample>.<i> but preserves input
order (verified: per-index length correlation). We therefore join by index:
  input record i  ->  ZMW id from original header token 2:  movie/zmw/start_end
  output record i ->  corrected sequence
Keep the LONGEST corrected read per ZMW.

Usage:
  dedup_zmw.py --raw raw.cap4.fq.gz --ec sample.ec.fq.gz --out sample.ec.dedup.fq.gz
"""
import argparse, gzip, sys
from collections import defaultdict


def open_maybe_gzip(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def records(fh):
    while True:
        h = fh.readline()
        if not h:
            return
        s = fh.readline()
        fh.readline()  # '+'
        q = fh.readline()
        if not q:
            return
        yield h, s, q


def zmw_of(header):
    # @SRR29312121.1 m64033_230607_190857/4/0_3708 length=3708
    parts = header.split()
    if len(parts) >= 2 and "/" in parts[1]:
        toks = parts[1].split("/")
        if len(toks) >= 2:
            return toks[0] + "/" + toks[1]  # movie/zmw (movie kept for multi-movie safety)
    return parts[0]  # fallback: unique per read -> never deduped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True, help="original cap4 fastq (headers carry ZMW)")
    ap.add_argument("--ec", required=True, help="reads-ec output fastq (same order)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # pass 1: pick best (longest) EC index per ZMW
    best = {}          # zmw -> (ec_len, ec_idx)
    n_in = 0
    with open_maybe_gzip(args.raw) as fr, open_maybe_gzip(args.ec) as fe:
        for (hr, _sr, _qr), (he, se, _qe) in zip(records(fr), records(fe)):
            z = zmw_of(hr)
            L = len(se)
            cur = best.get(z)
            if cur is None or L > cur[0]:
                best[z] = (L, n_in)
            n_in += 1

    keep = {idx for (_L, idx) in best.values()}
    sys.stderr.write(f"[dedup] input reads={n_in}  ZMWs={len(best)}  kept={len(keep)} "
                     f"({100.0*len(keep)/max(n_in,1):.1f}%)\n")

    # pass 2: write kept EC records
    n_out = 0
    with open_maybe_gzip(args.ec) as fe, gzip.open(args.out, "wt") as fo:
        for i, (h, s, q) in enumerate(records(fe)):
            if i in keep:
                fo.write(h if h.endswith("\n") else h + "\n")
                fo.write(s if s.endswith("\n") else s + "\n")
                fo.write("+\n")
                fo.write(q if q.endswith("\n") else q + "\n")
                n_out += 1
    sys.stderr.write(f"[dedup] written={n_out} -> {args.out}\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""zmw_cap.py -- keep at most N passes per ZMW from multi-pass PacBio subread fastq.

Header convention (SRA PacBio):  @<acc>.<i> <movie>/<zmw>/<start>_<end> length=...
Streaming, preserves input order. Use before reads-ec to bound runtime on
multi-pass data (e.g. --cap 4 = cap4).

Usage: zmw_cap.py --in raw.fq.gz --out capped.fq.gz --cap 4
"""
import argparse, gzip, sys


def open_maybe_gzip(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def records(fh):
    while True:
        h = fh.readline()
        if not h:
            return
        s = fh.readline()
        p = fh.readline()
        q = fh.readline()
        if not q:
            return
        yield h, s, p, q


def zmw_of(header):
    parts = header.split()
    if len(parts) >= 2 and "/" in parts[1]:
        toks = parts[1].split("/")
        if len(toks) >= 2:
            return toks[0] + "/" + toks[1]
    return parts[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cap", type=int, required=True)
    args = ap.parse_args()

    count = {}
    n_in = n_out = 0
    with open_maybe_gzip(args.inp) as fi, open_maybe_gzip(args.out, "wt") as fo:
        for h, s, p, q in records(fi):
            n_in += 1
            z = zmw_of(h)
            c = count.get(z, 0)
            if c < args.cap:
                count[z] = c + 1
                fo.write(h if h.endswith("\n") else h + "\n")
                fo.write(s if s.endswith("\n") else s + "\n")
                fo.write(p if p.endswith("\n") else p + "\n")
                fo.write(q if q.endswith("\n") else q + "\n")
                n_out += 1
    sys.stderr.write(f"[zmw_cap] reads {n_in} -> {n_out} (cap {args.cap}, "
                     f"{len(count)} ZMWs) -> {args.out}\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""20_empirical_stats.py -- summary of one aligner's output on an empirical dataset (no truth).

    20_empirical_stats.py --dataset DS --aligner M --n-reads N out.sam > emp.txt

Writes (stdout) one table: reads mapped (primary records) at MAPQ >= 0, 1, 20, 25, 30 and 37, and the
damage pattern of the mapped reads with MAPQ >= 25: the frequency of C->T at the first 10 positions from
the 5' end and of G->A at the last 10 positions from the 3' end (reference base from the MD tag, read
orientation), and in the interior (>= 10 bases from both ends). Also writes per_read.tsv.gz (name, flag,
contig, position, MAPQ) for comparisons between aligners. Records without MD (strobealign writes none
by default) only count towards the mapped reads. Stdlib only.
"""
import argparse
import gzip
import re
import sys

COMP = str.maketrans("ACGTN", "TGCAN")
MD_RE = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")
CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def ref_bases(seq, cigar, md):
    """Reference base for each read position (None for insertions and clips), forward strand."""
    ref = [None] * len(seq)
    # aligned read positions in order
    aligned = []
    q = 0
    for n, op in CIG_RE.findall(cigar):
        n = int(n)
        if op in "M=X":
            aligned.extend(range(q, q + n))
            q += n
        elif op in "IS":
            q += n
    k = 0  # index into aligned
    for num, dele, mm in MD_RE.findall(md):
        if num:
            for _ in range(int(num)):
                if k >= len(aligned):
                    return None
                i = aligned[k]
                ref[i] = seq[i]
                k += 1
        elif mm:
            if k >= len(aligned):
                return None
            ref[aligned[k]] = mm
            k += 1
    return ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--aligner", required=True)
    ap.add_argument("--n-reads", type=int, required=True)
    ap.add_argument("sam")
    a = ap.parse_args()
    thr = [0, 1, 20, 25, 30, 37]
    mapped = dict.fromkeys(thr, 0)
    n_prim = 0
    W = 10
    ct5 = [[0, 0] for _ in range(W)]  # [events, sites]
    ga3 = [[0, 0] for _ in range(W)]
    ct_in = [0, 0]
    ga_in = [0, 0]
    no_md = 0
    out = gzip.open("per_read.tsv.gz", "wt")
    out.write("read\tflag\tcontig\tpos\tmapq\n")
    with open(a.sam) as f:
        for line in f:
            if line.startswith("@"):
                continue
            c = line.rstrip("\n").split("\t")
            flag = int(c[1])
            if flag & 0x900:
                continue
            n_prim += 1
            mq = int(c[4])
            m = not flag & 4
            out.write("%s\t%d\t%s\t%s\t%d\n" % (c[0], flag, c[2] if m else "*", c[3] if m else "0", mq if m else -1))
            if not m:
                continue
            for t in thr:
                if mq >= t:
                    mapped[t] += 1
            if mq < 25:
                continue
            md = next((x[5:] for x in c[11:] if x.startswith("MD:Z:")), None)
            if md is None or c[5] == "*":
                no_md += 1
                continue
            seq = c[9].upper()
            ref = ref_bases(seq, c[5], md)
            if ref is None:
                continue
            if flag & 16:  # to read orientation
                seq = seq[::-1].translate(COMP)
                ref = [None if r is None else r.translate(COMP) for r in ref[::-1]]
            L = len(seq)
            for i in range(L):
                r = ref[i]
                if r is None:
                    continue
                d5, d3 = i, L - 1 - i
                if r == "C" and seq[i] in "CT":
                    ev = seq[i] == "T"
                    if d5 < W:
                        ct5[d5][0] += ev
                        ct5[d5][1] += 1
                    elif d3 >= W:
                        ct_in[0] += ev
                        ct_in[1] += 1
                if r == "G" and seq[i] in "GA":
                    ev = seq[i] == "A"
                    if d3 < W:
                        ga3[d3][0] += ev
                        ga3[d3][1] += 1
                    elif d5 >= W:
                        ga_in[0] += ev
                        ga_in[1] += 1
    out.close()
    if n_prim != a.n_reads:
        print("warning: %d primary records for %d reads" % (n_prim, a.n_reads), file=sys.stderr)
    fr = lambda x: "%.5f" % (x[0] / x[1]) if x[1] else "NA"
    print("# %s / %s: %d reads, %d primary records; %d MAPQ>=25 records without MD" % (a.dataset, a.aligner, a.n_reads, n_prim, no_md))
    print("MAPQ>=\tmapped\tfraction")
    for t in thr:
        print("%d\t%d\t%.5f" % (t, mapped[t], mapped[t] / a.n_reads if a.n_reads else 0))
    print()
    print("pos\tCT_5p\tGA_3p")
    for i in range(W):
        print("%d\t%s\t%s" % (i, fr(ct5[i]), fr(ga3[i])))
    print("interior\t%s\t%s" % (fr(ct_in), fr(ga_in)))


if __name__ == "__main__":
    main()

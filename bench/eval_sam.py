#!/usr/bin/env python3
"""eval_sam.py -- accuracy of a SAM file of reads simulated by sim_adna.py.

Run with:  python3 -I eval_sam.py aln.sam [--tol 10] [--tsv out.tsv] [--label NAME]
           samtools view -h aln.bam | python3 -I eval_sam.py -

Only primary records are used (flags 0x100 / 0x800 skipped).  Truth comes from the read name
written by sim_adna.py (<id>:<src>:<contig>:<pos1>:<strand>:<refspan>:<len>:<nCT>:<nGA>:<nerr>:..).

A record is CORRECT if it is mapped, RNAME equals the true contig, the strand matches and
|POS - true leftmost| <= --tol.  For mates of a pair the expected leftmost position and strand
are derived from the molecule (R1 = molecule 5' end, R2 = the other end).
Contaminant reads (src bac / rnd) whose source contig is not in the SAM header can never be
correct; every mapping of them is a false positive.

Reported per MAPQ threshold t (record counted as "mapped" if mapped and MAPQ >= t):
  endogenous: mapped/total, correct/total (sensitivity), wrong/mapped (error rate)
  contaminant: mapped/total (false-positive mapping rate)
plus a breakdown of endogenous sensitivity by read length and by number of damage events.
"""
import argparse
import sys
from collections import defaultdict

MAPQ_T = [0, 1, 10, 20, 25, 30, 37]
LEN_BINS = [(0, 30), (31, 35), (36, 40), (41, 50), (51, 70), (71, 100), (101, 10 ** 9)]
DMG_BINS = [(0, 0), (1, 1), (2, 2), (3, 10 ** 9)]


def lbin(x, bins):
    for lo, hi in bins:
        if lo <= x <= hi:
            return (lo, hi)
    return bins[-1]


def fmt_bin(b):
    lo, hi = b
    if hi >= 10 ** 9:
        return ">=%d" % lo
    return "%d-%d" % (lo, hi) if lo != hi else "%d" % lo


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sam", help="SAM file or '-' for stdin")
    ap.add_argument("--tol", type=int, default=10)
    ap.add_argument("--tsv", default=None, help="append machine-readable rows to this TSV")
    ap.add_argument("--label", default="run")
    a = ap.parse_args()

    f = sys.stdin if a.sam == "-" else open(a.sam)
    ref_names = set()
    # stats[group][t] = [n_total, n_mapped, n_correct]
    tot = defaultdict(int)
    mapped = defaultdict(int)  # key (cls, t)
    correct = defaultdict(int)
    by_len = defaultdict(lambda: [0, 0, 0, 0])  # (lenbin) -> [n, mapped>=0, correct>=0, correct>=25]
    by_dmg = defaultdict(lambda: [0, 0, 0, 0])
    nrec = 0
    for line in f:
        if line.startswith("@"):
            if line.startswith("@SQ"):
                for fld in line.rstrip("\n").split("\t"):
                    if fld.startswith("SN:"):
                        ref_names.add(fld[3:])
            continue
        p = line.split("\t", 6)
        flag = int(p[1])
        if flag & 0x900:
            continue
        nrec += 1
        q = p[0].split(":")
        src, contig, pos1, strand, refspan, mlen = q[1], q[2], int(q[3]), q[4], int(q[5]), int(q[6])
        ndmg = int(q[7]) + int(q[8])
        cls = "endo" if src == "hum" else "contam"
        is_map = not (flag & 4)
        mapq = int(p[4]) if is_map else -1
        seqlen = len(line.split("\t", 10)[9])  # SEQ field
        # expected leftmost and strand
        exp_rev = strand == "-"
        exp_left = pos1
        if flag & 1:  # paired
            if flag & 0x40:  # R1: molecule 5' end
                if strand == "-":
                    exp_left = pos1 + refspan - seqlen
            else:  # R2
                exp_rev = not exp_rev
                if strand == "+":
                    exp_left = pos1 + refspan - seqlen
        ok = (is_map and contig != "*" and p[2] == contig and bool(flag & 0x10) == exp_rev
              and abs(int(p[3]) - exp_left) <= a.tol)
        tot[cls] += 1
        for t in MAPQ_T:
            if is_map and mapq >= t:
                mapped[(cls, t)] += 1
                if ok:
                    correct[(cls, t)] += 1
        if cls == "endo":
            for d, key in ((by_len, lbin(seqlen, LEN_BINS)), (by_dmg, lbin(ndmg, DMG_BINS))):
                r = d[key]
                r[0] += 1
                r[1] += is_map
                r[2] += ok
                r[3] += ok and mapq >= 25
    if f is not sys.stdin:
        f.close()

    out = sys.stdout
    out.write("# %s: %d primary records (endogenous %d, contaminant %d), tol=%d\n"
              % (a.label, nrec, tot["endo"], tot["contam"], a.tol))
    out.write("MAPQ>=\tendo_mapped\tendo_correct\tendo_wrong/mapped\tcontam_mapped\n")
    rows = []
    for t in MAPQ_T:
        ne, nc = max(tot["endo"], 1), max(tot["contam"], 1)
        m, c = mapped[("endo", t)], correct[("endo", t)]
        row = (t, m / ne, c / ne, (m - c) / m if m else 0.0, mapped[("contam", t)] / nc)
        rows.append(row)
        out.write("%d\t%.4f\t%.4f\t%.5f\t%.4f\n" % row)
    out.write("read_len\tn\tmapped\tcorrect\tcorrect_q25\n")
    for b in LEN_BINS:
        if b in by_len:
            r = by_len[b]
            out.write("%s\t%d\t%.4f\t%.4f\t%.4f\n" % (fmt_bin(b), r[0], r[1] / r[0], r[2] / r[0], r[3] / r[0]))
    out.write("n_damage\tn\tmapped\tcorrect\tcorrect_q25\n")
    for b in DMG_BINS:
        if b in by_dmg:
            r = by_dmg[b]
            out.write("%s\t%d\t%.4f\t%.4f\t%.4f\n" % (fmt_bin(b), r[0], r[1] / r[0], r[2] / r[0], r[3] / r[0]))
    if a.tsv:
        import os
        new = not os.path.exists(a.tsv)
        with open(a.tsv, "a") as g:
            if new:
                g.write("label\tmapq_min\tendo_n\tendo_mapped\tendo_correct\tendo_wrong_over_mapped\tcontam_n\tcontam_mapped\n")
            for t, m, c, w, cm in rows:
                g.write("%s\t%d\t%d\t%.5f\t%.5f\t%.5f\t%d\t%.5f\n" % (a.label, t, tot["endo"], m, c, w, tot["contam"], cm))


if __name__ == "__main__":
    main()

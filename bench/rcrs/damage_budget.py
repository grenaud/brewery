#!/usr/bin/env python3
"""damage_budget.py per_read.tsv.gz [more ...] [--n 0.01] [--cls merged]

For the endogenous (mt) records of eval_gargammel.py --per-read tables: how many reads carry
more damage events than `bwa aln -n N` allows differences for their length
(bwa_cal_maxdiff(len, 0.02, N), the same formula as bwtaln.c), and how the aligner did
inside / outside that budget.  Damage only: sequencing errors and indels come on top, so
`over budget` is a lower bound of what bwa aln -n N cannot find.  Stdlib only; python3 -I.
"""
import argparse
import gzip
import math
import os
from collections import defaultdict

BINS = [(0, 29, "<30"), (30, 39, "30-39"), (40, 49, "40-49"), (50, 69, "50-69"), (70, 10 ** 9, "70+")]


def maxdiff(l, err=0.02, thres=0.01):
    """bwa 0.7.17 bwa_cal_maxdiff()"""
    el = math.exp(-l * err)
    s, y, x = el, 1.0, 1
    for k in range(1, 1000):
        y *= l * err
        x *= k
        s += el * y / x
        if 1.0 - s < thres:
            return k
    return 2


def lbin(n):
    for lo, hi, name in BINS:
        if lo <= n <= hi:
            return name
    return BINS[-1][2]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("per_read", nargs="+")
    ap.add_argument("--n", type=float, default=0.01, help="bwa aln -n (fraction form) [0.01]")
    ap.add_argument("--cls", default="merged", help="read class to analyse [merged]")
    ap.add_argument("--src", default="mt")
    a = ap.parse_args()
    print("dataset\tlen_bin\tbudget\tn\tover_budget_pct\tcorrect_pct\tcorrect_within_budget_pct\tcorrect_over_budget_pct")
    for p in a.per_read:
        ds = os.path.basename(os.path.dirname(p)) or p
        st = defaultdict(lambda: [0, 0, 0, 0, set()])  # n, over, correct_within, correct_over, budgets
        with gzip.open(p, "rt") if p.endswith(".gz") else open(p) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                d = dict(zip(hdr, line.rstrip("\n").split("\t")))
                if d["src"] != a.src or d["cls"] != a.cls:
                    continue
                L, nd = int(d["len"]), int(d["ndmg"])
                b = maxdiff(L, 0.02, a.n)
                ok = d["outcome"] == "correct"
                for key in (lbin(L), "all"):
                    r = st[key]
                    r[0] += 1
                    r[4].add(b)
                    if nd > b:
                        r[1] += 1
                        r[3] += ok
                    else:
                        r[2] += ok
        for key in [b[2] for b in BINS] + ["all"]:
            n, over, cw, co, bs = st[key]
            if not n:
                continue
            within = n - over
            bud = "%d-%d" % (min(bs), max(bs)) if len(bs) > 1 else str(min(bs))
            print("%s\t%s\t%s\t%d\t%.2f\t%.2f\t%s\t%s" % (
                ds, key, bud, n, 100.0 * over / n, 100.0 * (cw + co) / n,
                "%.2f" % (100.0 * cw / within) if within else "-", "%.2f" % (100.0 * co / over) if over else "-"))


if __name__ == "__main__":
    main()

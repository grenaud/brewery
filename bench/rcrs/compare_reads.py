#!/usr/bin/env python3
"""compare_reads.py A.per_read.tsv.gz B.per_read.tsv.gz [--names A B] [--examples 10]

Read-by-read comparison of two eval_gargammel.py --per-read tables of the same dataset
(stdlib only; python3 -I).  For each source and read class it prints the 2x2 table of
'correct' (endogenous) or 'mapped' (decoys: numt, bact), and lists example reads that A got
right and B did not -- e.g. hits that bwa aln finds and BreWeRY misses.
"""
import argparse
import gzip
from collections import Counter


def load(p):
    r = {}
    with (gzip.open(p, "rt") if p.endswith(".gz") else open(p)) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            r[(d["id"], d["mate"])] = d
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--names", nargs=2, default=["A", "B"])
    ap.add_argument("--endo", default="mt")
    ap.add_argument("--examples", type=int, default=10)
    x = ap.parse_args()
    na, nb = x.names
    A, B = load(x.a), load(x.b)
    endo = set(x.endo.split(","))
    only_a = set(A) - set(B)
    only_b = set(B) - set(A)
    print("# %s: %d records, %s: %d records, only in %s: %d, only in %s: %d"
          % (na, len(A), nb, len(B), na, len(only_a), nb, len(only_b)))
    tab = Counter()
    ex = []
    for k in sorted(set(A) & set(B)):
        a, b = A[k], B[k]
        src = a["src"]
        good = (lambda d: d["outcome"] == "correct") if src in endo else (lambda d: d["outcome"] != "unmapped")
        ga, gb = good(a), good(b)
        tab[(src, a["cls"], ga, gb)] += 1
        if src in endo and ga and not gb and len(ex) < x.examples:
            ex.append((a, b))
    print("src\tclass\tmetric\tboth\tonly_%s\tonly_%s\tneither" % (na, nb))
    for src, cls in sorted({(s, c) for s, c, _, _ in tab}):
        metric = "correct" if src in endo else "mapped"
        print("%s\t%s\t%s\t%d\t%d\t%d\t%d" % (src, cls, metric, tab[(src, cls, True, True)], tab[(src, cls, True, False)],
                                              tab[(src, cls, False, True)], tab[(src, cls, False, False)]))
    if ex:
        print("\n# examples correct in %s but not in %s (id mate len ndmg | %s: outcome mapq rname:pos strand | %s: ...)" % (na, nb, na, nb))
        for a, b in ex:
            print("%s\t%s\t%s\t%s\t| %s %s %s:%s %s\t| %s %s %s:%s %s" % (
                a["id"], a["mate"], a["len"], a["ndmg"], a["outcome"], a["mapq"], a["rname"], a["pos"], a["strand"],
                b["outcome"], b["mapq"], b["rname"], b["pos"], b["strand"]))


if __name__ == "__main__":
    main()

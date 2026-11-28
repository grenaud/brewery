#!/usr/bin/env python3
"""39_gc_tests.py -- tests whether the reads mapped by one aligner only differ in GC content (author's question, 2026-11-28).

    python3 -I 39_gc_tests.py [--results ../results]

On each tooth, the reads mapped with MAPQ >= 25 by BreWeRY but not by bwa aln -n 0.01 -o 2 -l 16500, by bwa aln but not by
BreWeRY, and by both (results/gc_reads.tsv, method brewery_vs_bwa_adna, 1% GC bins from 33_gc_bias.py) are compared pairwise
with a two-sided Mann-Whitney U test (normal approximation with the correction for ties, computed from the binned counts; the
two read sets of a pair are disjoint). The area under the curve AUC = U / (n_a n_b) is the probability that a read of the
first set is richer in GC than one of the second (ties counting one half). With hundreds of thousands of reads, small
differences are significant, so the difference in mean GC and the AUC give their size. Output: results/gc_tests.tsv.
"""
import argparse
import csv
import math
import os


def hist(s):
    h = {}
    for p in s.split(","):
        if p:
            b, c = p.split(":")
            h[int(b)] = int(c)
    return h


def mann_whitney(ha, hb):
    """U of a against b, two-sided p (normal approximation with tie correction), from binned counts."""
    bins = sorted(set(ha) | set(hb))
    na, nb = sum(ha.values()), sum(hb.values())
    u, below_b, ties = 0.0, 0, 0.0
    for b in bins:
        a, c = ha.get(b, 0), hb.get(b, 0)
        u += a * (below_b + 0.5 * c)
        below_b += c
        t = a + c
        ties += t ** 3 - t
    n = na + nb
    mu = na * nb / 2.0
    var = na * nb / 12.0 * ((n + 1) - ties / (n * (n - 1)))
    z = (u - mu) / math.sqrt(var)
    p = math.erfc(abs(z) / math.sqrt(2))
    return u, z, p


def mean_se(h):
    n = sum(h.values())
    m = sum((b + 0.5) * c for b, c in h.items()) / n
    v = sum(c * (b + 0.5 - m) ** 2 for b, c in h.items()) / (n - 1)
    return m, math.sqrt(v / n), n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"))
    a = ap.parse_args()
    H = {}
    for r in csv.DictReader(open(os.path.join(a.results, "gc_reads.tsv")), delimiter="\t"):
        if r["method"] == "brewery_vs_bwa_adna":
            H[(r["tooth"], r["class"])] = hist(r["hist_pct_count"])
    out = []
    for t in ("V7T", "H4T", "H6T"):
        for x, y in (("brewery_only", "bwa_adna_only"), ("brewery_only", "both"), ("bwa_adna_only", "both")):
            if (t, x) not in H or (t, y) not in H:
                continue
            mx, sx, nx = mean_se(H[(t, x)])
            my, sy, ny = mean_se(H[(t, y)])
            u, z, p = mann_whitney(H[(t, x)], H[(t, y)])
            out.append((t, x, y, nx, ny, mx, my, mx - my, 1.96 * math.hypot(sx, sy), u / (nx * ny), z, p))
    with open(os.path.join(a.results, "gc_tests.tsv"), "w") as o:
        o.write("tooth\tset_a\tset_b\tn_a\tn_b\tmean_gc_a\tmean_gc_b\tdiff_pp\tci95_pp\tauc\tz\tp_mann_whitney\n")
        for r in out:
            o.write("%s\t%s\t%s\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.4f\t%.2f\t%.3e\n" % r)
    for r in out:
        print("39_gc_tests.py: %s %s vs %s: %+.1f pp (AUC %.3f, p %.1e)" % (r[0], r[1], r[2], r[7], r[9], r[11]))


if __name__ == "__main__":
    main()

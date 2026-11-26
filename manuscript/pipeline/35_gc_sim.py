#!/usr/bin/env python3
"""35_gc_sim.py -- does damage make the aligners lose GC-rich reads? (simulated GRCh38, truth known; 2026-11-21)

    python3 -I 35_gc_sim.py [--paper DIR] [--results ../results]

Damage strikes C (5' end) and G (3' end), so a GC-rich ancient read carries more damage and runs out of an aligner's
mismatch budget sooner. On the three medium-divergence GRCh38 datasets (low, medium, high damage), for each aligner:
the fraction of endogenous reads placed correctly at MAPQ >= 25 by GC content of the read (as sequenced, 5% bins),
and the fraction of bacterial reads aligned at MAPQ >= 25 by GC. Simulated molecules are drawn uniformly along the
genome, so with no aligner bias these fractions would not depend on GC. Output: results/gc_sim.tsv.
"""
import argparse
import gzip
import os
from collections import defaultdict

METHODS = ["bwa_adna", "bwa_default", "bowtie2", "strobealign_hry_as60", "brewery", "brewery_fixed"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"))
    a = ap.parse_args()
    rows = []
    for dm in ("low", "mid", "high"):
        ds = "hg38_divmid_dmg" + dm
        gcbin = {}
        with gzip.open(os.path.join(a.paper, "sim", "hg38", ds, "merged.fq.gz"), "rt") as fh:
            for i, line in enumerate(fh):
                if i % 4 == 0:
                    name = line[1:].split()[0]
                elif i % 4 == 1:
                    s = line.strip().upper()
                    n = len(s) - s.count("N")
                    if n:
                        gcbin[name] = min(19, int(20 * (s.count("G") + s.count("C")) / n))
        for m in METHODS:
            f = os.path.join(a.paper, "runs", "hg38", ds, m, "per_read.tsv.gz")
            tot = defaultdict(int); ok = defaultdict(int); btot = defaultdict(int); bmap = defaultdict(int)
            with gzip.open(f, "rt") as fh:
                h = fh.readline().rstrip("\n").split("\t")
                ix = {k: j for j, k in enumerate(h)}
                for line in fh:
                    x = line.rstrip("\n").split("\t")
                    b = gcbin.get(x[ix["id"]])
                    if b is None:
                        continue
                    q = int(x[ix["mapq"]]) if x[ix["mapq"]] not in ("", "NA", "-", "-1") else -1
                    if x[ix["src"]] == "endo":
                        tot[b] += 1
                        ok[b] += x[ix["outcome"]] == "correct" and q >= 25
                    else:
                        btot[b] += 1
                        bmap[b] += q >= 25 and x[ix["outcome"]] != "unmapped"
            for b in range(20):
                if tot[b] or btot[b]:
                    rows.append((ds, m, 5 * b, tot[b], ok[b], ok[b] / tot[b] if tot[b] else float("nan"),
                                 btot[b], bmap[b], 1e4 * bmap[b] / btot[b] if btot[b] else float("nan")))
            print("35_gc_sim.py: %s %s done" % (ds, m), flush=True)
    with open(os.path.join(a.results, "gc_sim.tsv"), "w") as o:
        o.write("dataset\tmethod\tgc_pct_from\tendo_n\tcorrect_q25\tfraction_correct_q25\tbact_n\tbact_q25\tbact_q25_per10k\n")
        for r in rows:
            o.write("%s\t%s\t%d\t%d\t%d\t%.5f\t%d\t%d\t%.3f\n" % r)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""34_bias_checks.py -- checks that the RY index does not bias the alignments (reviewer-type controls, 2026-11-21).

    python3 34_bias_checks.py [--paper DIR] [--results ../results] [--out ../paper/figures]

1. MAPQ calibration (simulated GRCh38, truth known): for each aligner and MAPQ bin, the observed fraction of mapped
   endogenous reads placed wrongly, against the error the MAPQ claims (mean of 10^(-q/10) over the reads of the bin).
   From results/mapq_hist.tsv (per MAPQ value: correct, wrong).
2. Reference bias (simulated GRCh38): reads placed correctly at MAPQ >= 25 by number of divergence substitutions
   (0, 1, 2, 3+) in the molecule, relative to reads with none; an aligner with reference bias loses reads that
   differ more from the reference. From results/strata.tsv (stratum divergence_subs), summed over the 9 datasets.
3. Teeth (no truth): per aligner, reads at MAPQ >= 25 on chrX, chrY and chrM relative to the autosomes (Rx of
   Mittnik et al. 2016: X reads per autosomal read, scaled by the chromosome lengths; Ry of Skoglund et al. 2013:
   Y / (X + Y)), and the fraction on the reverse strand. From runs/hg38/emp_<tooth>/<method>/per_read.tsv.gz.
Outputs: results/bias_mapq_calibration.tsv, results/bias_reference.tsv, results/bias_teeth_chromosomes.tsv and the
figure figS_bias_checks (pdf, png).
"""
import argparse
import csv
import gzip
import importlib.util
import math
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
FAI = "/home/gabriel/projects/BreWeRY/data/paper/ref/hg38_primary.fa.fai"
METHODS = ["bwa_adna", "bwa_default", "bowtie2", "strobealign_hry_as60", "brewery", "brewery_fixed"]
TEETH = ["V7T", "H4T", "H6T"]
QBINS = [(0, 0), (1, 9), (10, 19), (20, 24), (25, 29), (30, 36), (37, 60)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "figures"))
    a = ap.parse_args()
    # 1. MAPQ calibration
    hist = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    for r in csv.DictReader(open(os.path.join(a.results, "mapq_hist.tsv")), delimiter="\t"):
        if r["genome"] != "hg38" or r["method"] not in METHODS:
            continue
        h = hist[r["method"]][int(r["mapq"])]
        h[0] += int(r["endo_correct"]); h[1] += int(r["endo_wrong"])
    cal = []
    for m in METHODS:
        for lo, hi in QBINS:
            c = w = 0
            claimed = 0.0
            for q, (cc, ww) in hist[m].items():
                if lo <= q <= hi:
                    c += cc; w += ww; claimed += (cc + ww) * 10 ** (-q / 10)
            n = c + w
            if n:
                cal.append((m, "%d-%d" % (lo, hi), n, w, w / n, claimed / n))
    with open(os.path.join(a.results, "bias_mapq_calibration.tsv"), "w") as o:
        o.write("method\tmapq_bin\tmapped\twrong\tobserved_error\tclaimed_error\n")
        for r in cal:
            o.write("%s\t%s\t%d\t%d\t%.6f\t%.6f\n" % r)
    # 2. reference bias
    st = defaultdict(lambda: [0, 0, 0])
    for r in csv.DictReader(open(os.path.join(a.results, "strata.tsv")), delimiter="\t"):
        if r["genome"] != "hg38" or r["method"] not in METHODS or r["stratum"] != "divergence_subs":
            continue
        s = st[(r["method"], r["bin"])]
        s[0] += int(r["endo_n"]); s[1] += int(r["correct_q25"]); s[2] += int(r["wrong_q25"])
    ref = []
    for m in METHODS:
        base = st[(m, "0")][1] / st[(m, "0")][0] if st[(m, "0")][0] else float("nan")
        for b in ("0", "1", "2", "3+"):
            n, c, w = st[(m, b)]
            if n:
                ref.append((m, b, n, c, c / n, (c / n) / base, w))
    with open(os.path.join(a.results, "bias_reference.tsv"), "w") as o:
        o.write("method\tdivergence_subs\tendo_n\tcorrect_q25\tfraction_correct_q25\trelative_to_0\twrong_q25\n")
        for r in ref:
            o.write("%s\t%s\t%d\t%d\t%.5f\t%.5f\t%d\n" % r)
    # 3. teeth: chromosomes and strand
    length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
    auto = ["chr%d" % i for i in range(1, 23)]
    la = sum(length[c] for c in auto)
    teeth = []
    for t in TEETH:
        for m in METHODS + ["brewery_adna"]:
            f = os.path.join(a.paper, "runs", "hg38", "emp_" + t, m, "per_read.tsv.gz")
            if not os.path.exists(f):
                continue
            cnt = defaultdict(int)
            rev = n = 0
            with gzip.open(f, "rt") as fh:
                fh.readline()
                for line in fh:
                    x = line.rstrip("\n").split("\t")
                    if int(x[4]) < 25 or int(x[1]) & 4:
                        continue
                    n += 1
                    rev += bool(int(x[1]) & 16)
                    cnt[x[2]] += 1
            na = sum(cnt[c] for c in auto)
            nx, ny, nm = cnt["chrX"], cnt["chrY"], cnt["chrM"]
            rx = (nx / length["chrX"]) / (na / la) if na else float("nan")
            ry = ny / (nx + ny) if nx + ny else float("nan")
            teeth.append((t, m, n, na, nx, ny, nm, rx, ry, nm / n if n else float("nan"), rev / n if n else float("nan")))
            print("34_bias_checks.py: %s %s: %d reads at MAPQ >= 25, Rx %.3f, Ry %.4f" % (t, m, n, rx, ry), flush=True)
    with open(os.path.join(a.results, "bias_teeth_chromosomes.tsv"), "w") as o:
        o.write("tooth\tmethod\tq25_reads\tautosomal\tchrX\tchrY\tchrM\tRx\tRy\tfraction_chrM\tfraction_reverse\n")
        for r in teeth:
            o.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%.4f\t%.5f\t%.5f\t%.5f\n" % r)
    figure(cal, ref, teeth, a.out)


def figure(cal, ref, teeth, out):
    spec = importlib.util.spec_from_file_location("figs", os.path.join(HERE, "10_figures.py"))
    F = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(F)
    plt = F.plt
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5))
    ax = axes[0]
    F.style(ax)
    for m in METHODS:
        pts = [(r[5], r[4]) for r in cal if r[0] == m and r[3] > 0 and r[5] > 0]
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", ms=3, lw=0.8, color=F.COL.get(m, "#888"),
                    label=F.LAB.get(m, m))
    ax.plot([1e-5, 1], [1e-5, 1], color=F.INK2, lw=0.5, ls=":")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("error claimed by MAPQ"); ax.set_ylabel("observed error (GRCh38)")
    ax.legend(frameon=False, fontsize=4.8)
    ax = axes[1]
    F.style(ax)
    xs = ["0", "1", "2", "3+"]
    for m in METHODS:
        ys = [next((r[5] for r in ref if r[0] == m and r[1] == b), float("nan")) for b in xs]
        ax.plot(range(4), ys, marker="o", ms=3, lw=0.8, color=F.COL.get(m, "#888"))
    ax.set_xticks(range(4)); ax.set_xticklabels(xs)
    ax.set_xlabel("divergence substitutions in the molecule"); ax.set_ylabel("correct at MAPQ >= 25,\nrelative to none")
    ax = axes[2]
    F.style(ax)
    ms = METHODS + ["brewery_adna"]
    width = 0.8 / len(ms)
    for j, m in enumerate(ms):
        for i, t in enumerate(TEETH):
            r = next((x for x in teeth if x[0] == t and x[1] == m), None)
            if r:
                ax.bar(i - 0.4 + width * (j + 0.5), r[7], width=width * 0.9, color=F.COL.get(m, "#888"))
    ax.set_xticks(range(3)); ax.set_xticklabels(TEETH)
    ax.set_ylabel("Rx (chrX / autosomes)")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, "figS_bias_checks.%s" % ext), dpi=300)
    plt.close(fig)
    print("34_bias_checks.py: figS_bias_checks written")


if __name__ == "__main__":
    main()

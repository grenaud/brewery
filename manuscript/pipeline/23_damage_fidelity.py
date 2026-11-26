#!/usr/bin/env python3
"""23_damage_fidelity.py -- does the damage measured on each aligner's output match the damage simulated?

    python3 23_damage_fidelity.py [--paper DIR] [--results ../results] [--out ../paper/figures] [--genome hg38]

Inputs: runs/<genome>/<dataset>/<method>/b2p/{5p,3p}.prof (22_damage_profiles.sh: bam2prof -both
-minq 30 -minl 0 -length 20 on the primary alignments with MAPQ >= 25) and the gargammel profiles the
reads were simulated with (config.sh DMGPROF: Ust'-Ishim low, cth842 mid, ATP2 high).
Measure: C->T at the first 20 positions from the 5' end and, at the last 20 from the 3' end, the
substitution the profile simulates there (G->A; C->T for Ust'-Ishim, whose profile has C->T at both ends); per run,
RMSE = sqrt(mean of (measured - simulated)^2) over these 40 values, in percentage points (also per end,
and the signed difference at the terminal base of each end). The measured frequencies also hold
sequencing errors and divergence (about 0.1% of sites), identical for every aligner.
Runs: genomes of config.sh GENOMES and the methods of 10_figures.py (paperlib.py); the old run directories
brewery_auto, brewery_fast and brewery_floor002 are ignored. BreWeRY runs made with an older binary than
the paper's are listed in a WARNING (column brewery_binary of the tables).
Outputs: results/damage_fidelity.tsv (one row per run), results/damage_profiles_measured.tsv (long
format), figures fig3_damage_rmse (main: RMSE per aligner and damage level for the main methods, mean of the
three divergence levels with each level as a dot), figS_damage_measured (measured vs simulated profiles,
medium divergence, main and supplementary methods), figS_damage_empirical (profiles of the three teeth per
aligner; no truth).
"""
import argparse
import csv
import glob
import importlib.util
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("figs", os.path.join(HERE, "10_figures.py"))
F = importlib.util.module_from_spec(spec)
spec.loader.exec_module(F)
plt = F.plt

EX = "/home/gabriel/Software/gargammel/examples_damage_inserts"
PROF = {"low": "Ust_Ishim", "mid": "cth842", "high": "ATP2"}
NPOS = 20
C = F.C  # paperlib.py, loaded by 10_figures.py
MAIN = ["brewery", "bwa_adna", "bwa_default", "bowtie2", "strobealign_hry_as60"]
SUPP_PROFILES = ["brewery_fixed", "brewery_adna", "bowtie2_local", "bowtie2_vsl", "strobealign_hry"]


def read_prof(path, key):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [float(r[key]) for r in rows[:NPOS]]


def key3(level):
    """The substitution simulated at the 3' end: G->A (double-stranded profiles) or C->T (Ust'-Ishim)."""
    p = os.path.join(EX, PROF[level] + ".3p.prof")
    return max(("G>A", "C>T"), key=lambda k: sum(read_prof(p, k)))


def simulated(level):
    return (read_prof(os.path.join(EX, PROF[level] + ".5p.prof"), "C>T"),
            read_prof(os.path.join(EX, PROF[level] + ".3p.prof"), key3(level)))


def rmse(a, b):
    return 100 * math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)) / len(a))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "figures"))
    ap.add_argument("--genome", default=C.MAIN_GENOME, help="genome of the figures (the tables hold every genome)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rows, long_rows, meas, prov = [], [], {}, []
    for p5 in sorted(glob.glob(os.path.join(a.paper, "runs", "*", "*", "*", "b2p", "5p.prof"))):
        md = os.path.dirname(os.path.dirname(p5))
        m, ds, g = os.path.basename(md), os.path.basename(os.path.dirname(md)), os.path.basename(os.path.dirname(os.path.dirname(md)))
        p3 = os.path.join(os.path.dirname(p5), "3p.prof")
        if not os.path.exists(p3) or not C.keep(g, m) or m not in F.LAB:
            continue
        binary = C.brewery_binary(md) if C.is_brewery(m) else ""
        if C.is_brewery(m):
            prov.append({"genome": g, "dataset": ds, "method": m, "brewery_binary": binary})
        ct3 = read_prof(p3, "C>T")
        ct, ga = read_prof(p5, "C>T"), read_prof(p3, "G>A")
        for i in range(NPOS):
            long_rows.append([g, ds, m, i + 1, "%.6f" % ct[i], "%.6f" % ga[i], "%.6f" % ct3[i], binary])
        if ds.startswith("emp_"):
            meas[(g, ds, m)] = (ct, ga)
            continue
        div, dmg = ds.split("_div")[1].split("_dmg")
        if key3(dmg) == "C>T":
            ga = ct3
        meas[(g, ds, m)] = (ct, ga)
        sct, sga = simulated(dmg)
        rows.append([g, div, dmg, m, "%.4f" % rmse(ct + ga, sct + sga), "%.4f" % rmse(ct, sct), "%.4f" % rmse(ga, sga),
                     "%.4f" % (100 * (ct[0] - sct[0])), "%.4f" % (100 * (ga[0] - sga[0])), binary])
    os.makedirs(a.results, exist_ok=True)
    with open(os.path.join(a.results, "damage_fidelity.tsv"), "w") as fh:
        fh.write("genome\tdivergence\tdamage\tmethod\trmse_pp\trmse_5p_ct_pp\trmse_3p_pp\tdiff_5p_pos1_pp\tdiff_3p_pos1_pp\tbrewery_binary\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(a.results, "damage_profiles_measured.tsv"), "w") as fh:
        fh.write("genome\tdataset\tmethod\tposition\tCT_5p\tGA_3p\tCT_3p\tbrewery_binary\n")
        for r in long_rows:
            fh.write("\t".join(map(str, r)) + "\n")

    C.warn_old_binary(prov, "23_damage_fidelity.py")
    g = a.genome
    R = {(r[1], r[2], r[3]): float(r[4]) for r in rows if r[0] == g}
    methods = [m for m in MAIN if any(k[2] == m for k in R)]
    # main: RMSE per aligner, grouped by damage level
    if methods:
        fig, ax = plt.subplots(figsize=(3.5, 2.6))
        F.style(ax)
        w = 0.8 / len(methods)
        for j, m in enumerate(methods):
            for i, dm in enumerate(F.LEVELS):
                vals = [R[(dv, dm, m)] for dv in F.LEVELS if (dv, dm, m) in R]
                if not vals:
                    continue
                x = i - 0.4 + w * (j + 0.5)
                ax.bar(x, sum(vals) / len(vals), width=w * 0.92, color=F.COL[m], edgecolor="white", lw=0.4,
                       label=F.LAB[m] if i == 0 else None)
                ax.scatter([x] * len(vals), vals, s=3, color=F.INK, zorder=3, lw=0)
        ax.set_xticks(range(3))
        ax.set_xticklabels([F.DLAB[d].replace(" (", "\n(") for d in F.LEVELS])
        ax.set_yscale("log")
        ax.set_yticks([0.1, 0.3, 1, 3])
        ax.set_yticklabels(["0.1", "0.3", "1", "3"])
        ax.grid(axis="y", which="minor", visible=False)
        ax.set_ylabel("RMSE, measured vs simulated\ndamage (percentage points)")
        ax.legend(frameon=False, fontsize=5.3, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
        fig.tight_layout()
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(a.out, "fig3_damage_rmse.%s" % ext), dpi=300)
        plt.close(fig)

    # supplement: measured vs simulated, medium divergence
    allm = [m for m in MAIN + SUPP_PROFILES
            if any(k[0] == g and k[2] == m and not k[1].startswith("emp_") for k in meas)]
    if allm:
        fig, axes = plt.subplots(3, 2, figsize=(7.2, 7.0))
        xs = list(range(1, NPOS + 1))
        for i, dm in enumerate(F.LEVELS):
            sct, sga = simulated(dm)
            t3 = "%s, 3' end" % key3(dm).replace(">", " to ")
            for j, (sim, idx, title) in enumerate(((sct, 0, "C to T, 5' end"), (sga, 1, t3))):
                ax = axes[i][j]
                F.style(ax)
                ax.plot(xs, sim, color=F.INK, lw=2.2, alpha=0.35, label="simulated (%s)" % PROF[dm].replace("_", "'-"))
                for m in allm:
                    k = (g, "%s_divmid_dmg%s" % (g, dm), m)
                    if k in meas:
                        ax.plot(xs, meas[k][idx], color=F.COL[m], ls=F.LS[m], marker=F.MK[m], ms=2.2, lw=0.9,
                                mec="white", mew=0.3, label=F.LAB[m])
                ax.set_title("%s: %s" % (F.DLAB[dm], title))
                ax.set_ylabel("substitution frequency")
                ax.set_xticks([1, 5, 10, 15, 20])
                if j == 1:
                    ax.invert_xaxis()
        for ax in axes[2]:
            ax.set_xlabel("position from the end of the read")
        axes[0][0].legend(frameon=False, fontsize=5.3)
        fig.tight_layout()
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(a.out, "figS_damage_measured.%s" % ext), dpi=300)
        plt.close(fig)

    # supplement: empirical teeth (no truth)
    emps = sorted({k[1] for k in meas if k[0] == g and k[1].startswith("emp_")})
    if emps:
        fig, axes = plt.subplots(len(emps), 2, figsize=(7.2, 2.2 * len(emps)), squeeze=False)
        xs = list(range(1, NPOS + 1))
        for i, ds in enumerate(emps):
            for j, (idx, title) in enumerate(((0, "C to T, 5' end"), (1, "G to A, 3' end"))):
                ax = axes[i][j]
                F.style(ax)
                for m in MAIN + SUPP_PROFILES:
                    k = (g, ds, m)
                    if k in meas:
                        ax.plot(xs, meas[k][idx], color=F.COL.get(m, "#7f7f7f"), ls=F.LS.get(m, "-"), marker=F.MK.get(m, "."),
                                ms=2.2, lw=0.9, mec="white", mew=0.3, label=F.LAB.get(m, m))
                ax.set_title("%s: %s" % (ds.replace("emp_", ""), title))
                ax.set_ylabel("substitution frequency")
                ax.set_xticks([1, 5, 10, 15, 20])
                if j == 1:
                    ax.invert_xaxis()
        for ax in axes[-1]:
            ax.set_xlabel("position from the end of the read")
        axes[0][0].legend(frameon=False, fontsize=5.3)
        fig.tight_layout()
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(a.out, "figS_damage_empirical.%s" % ext), dpi=300)
        plt.close(fig)
    print("damage_fidelity.tsv: %d runs; figures in %s" % (len(rows), os.path.abspath(a.out)))


if __name__ == "__main__":
    main()

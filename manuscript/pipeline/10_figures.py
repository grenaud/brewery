#!/usr/bin/env python3
"""10_figures.py -- figures of the manuscript and the Supplement from results/*.tsv.

    python3 10_figures.py [--results ../results] [--out ../paper/figures]

Genomes: config.sh GENOMES (paperlib.py); hg38 (GRCh38) is the genome of the main text, the others
(T2T-CHM13 = genome key 'human', yeast) go to the Supplement. Methods: paperlib.MAIN_METHODS in the main
figure, paperlib.SUPP_METHODS in the Supplement; old run directories (brewery_auto, brewery_fast,
brewery_floor002) are ignored. BreWeRY ('brewery') runs with its default, the damage model estimated
from the reads; brewery_fixed is the fixed model (--damage 0.3).

Application Note figure (the single figure of the main text; hg38 and the three teeth)
  fig_main                a-d: the nine simulated datasets (x: damage level, divergence rising within each):
                          (a) endogenous reads placed correctly at any MAPQ and (b) at MAPQ >= 25 (%), (c) placed
                          wrongly at MAPQ >= 25 and (d) bacterial reads aligned at MAPQ >= 25 (per 10,000, log);
                          (e) CPU time relative to bwa aln aDNA (linear), (f) peak memory, (g) damage-profile RMSE
                          (results/damage_fidelity.tsv); teeth (runs/hg38/emp_*/<method>, read as 12_numbers.py
                          does): (h) reads at MAPQ >= 25, change vs bwa aln aDNA (%), (i) CPU time vs bwa aln aDNA
Former main figures (hg38 only; the third, fig3_damage_rmse, is made by 23_damage_fidelity.py)
  fig1_accuracy           endogenous reads placed correctly (a) at any MAPQ and (b) at MAPQ >= 25, (c) placed
                          wrongly at MAPQ >= 25 (nine datasets)
  fig2_resources          (a) bacterial reads aligned at MAPQ >= 25 (false positives), (b) CPU time relative to
                          bwa aln with the aDNA settings, (c) peak resident memory
Supplementary figures (fig1_accuracy and fig2_resources together, panels a-f)
  figS_results_fraction   as Figures 1 and 2 with (a) as the percentage of the endogenous reads (hg38)
  figS_results_q30        as Figures 1 and 2 at MAPQ >= 30 (hg38)
  figS_results_chm13      as Figures 1 and 2 for T2T-CHM13 (and figS_results_<genome> for any other genome
  figS_results_yeast      of GENOMES but hg38)
  figS_other_settings     as Figures 1 and 2 with the supplementary methods (hg38), with BreWeRY and bwa aln
                          (aDNA) for reference; figS_other_settings_chm13 / _yeast for the other genomes
  figS_damage_events      correctly placed reads by number of damage events in the read (high damage
                          datasets; one panel per genome; panel d of the former Figure 2)
  figS_mapq_curves        correct vs false alignments as the MAPQ threshold varies (one row per genome)
  figS_damage_lengths     damage profiles and molecule lengths of the simulation
  figS_error_budget       differences per read by cause (one panel per genome)
Colors: categorical slots of the reference palette of the dataviz method, in fixed order, with a marker
and a line style per method as secondary encoding (color is never the only cue); the BreWeRY settings
share the blue family.
"""
import argparse
import csv
import gzip
import importlib.util
import math
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.ticker  # noqa: E402
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)

GENOMES = C.GENOMES
MAIN_GENOME = C.MAIN_GENOME
GLAB = C.GENOME_LABEL
LEVELS = ["low", "mid", "high"]
DLAB = {"low": "Low damage (Ust'-Ishim)", "mid": "Medium damage (cth842)", "high": "High damage (ATP2)"}
_HUMAN_DIV = {"low": "present-day\n0.07%", "mid": "45 ka Eurasian\n0.08%", "high": "Neanderthal\n0.15%"}
DIVLAB = {
    "hg38": _HUMAN_DIV,
    "human": _HUMAN_DIV,
    "yeast": {"low": "same population\n0.1%", "mid": "other lineage\n0.5%", "high": "wild Asian\n1.5%"},
    "sequoia": {"low": "present-day\n0.1%", "mid": "ancient grove\n0.12%", "high": "archaic\n0.4%"},
}
MAIN = C.MAIN_METHODS
SUPP = C.SUPP_METHODS
LAB = {
    "brewery": "BreWeRY",
    "brewery_fixed": "BreWeRY fixed $\\delta$ (--damage 0.3)",
    "brewery_adna": "BreWeRY --adna",
    "brewery_sensitive": "BreWeRY --sensitive",
    "brewery_const": "BreWeRY constant $\\delta$=0.3",
    "brewery_autoconst": "BreWeRY estimated constant $\\delta$",
    "bwa_adna": "bwa aln -n 0.01 -o 2 -l 16500",
    "bwa_default": "bwa aln (default)",
    "bowtie2": "Bowtie2 (end-to-end, sensitive)",
    "strobealign_hry_as60": "strobealign-HRY (AS > 60)",
    "strobealign_hry": "strobealign-HRY (unfiltered)",
    "bowtie2_local": "Bowtie2 (local, sensitive)",
    "bowtie2_vsl": "Bowtie2 (local, very sensitive)",
}
# short labels for the method axes of the speed and memory panels
SHORT = {
    "brewery": "BreWeRY", "brewery_fixed": "BreWeRY\nfixed", "brewery_adna": "BreWeRY\n--adna",
    "brewery_sensitive": "BreWeRY\n--sens.", "brewery_const": "BreWeRY\nconst.", "brewery_autoconst": "BreWeRY\nest. const.",
    "bwa_adna": "bwa aln\naDNA", "bwa_default": "bwa aln\ndefault", "bowtie2": "Bowtie2", "strobealign_hry_as60": "strobe-\nalign-HRY",
    "strobealign_hry": "strobealign\nunfiltered", "bowtie2_local": "Bowtie2\nlocal", "bowtie2_vsl": "Bowtie2\nlocal v.s.",
}
# fixed categorical order, one hue per method, never cycled; the BreWeRY settings in the blue family
COL = {
    "brewery": "#2a78d6", "bwa_adna": "#eb6834", "strobealign_hry_as60": "#1baf7a", "bowtie2": "#eda100",
    "bwa_default": "#e87ba4", "strobealign_hry": "#9a6a00", "bowtie2_local": "#6250d6", "bowtie2_vsl": "#e34948",
    "brewery_fixed": "#5598e7", "brewery_adna": "#0d366b", "brewery_sensitive": "#184f95", "brewery_const": "#86b6ef",
    "brewery_autoconst": "#3d5f8f",
}
MK = {"brewery": "o", "brewery_fixed": "s", "bwa_adna": "^", "bwa_default": "v", "bowtie2": "D",
      "strobealign_hry_as60": "P", "strobealign_hry": "*", "bowtie2_local": "d", "bowtie2_vsl": "X",
      "brewery_adna": "8", "brewery_sensitive": "<", "brewery_const": "h", "brewery_autoconst": "H"}
LS = {m: ("-" if m.startswith("brewery") else "--") for m in COL}
LS["brewery_fixed"] = "-."
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
FLOOR = 0.001  # per 10,000: zero counts are drawn at this value on the log axes (below one read in 8 million)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.edgecolor": INK2,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
})


def style(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def logaxis(ax, subs=(1.0, 3.0)):
    """Log y axis with plain numbers (0.3, 1, 10, 100) instead of powers of ten (subs=(1.0,): powers of ten only,
    for axes that span many decades)."""
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=subs))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
    ax.yaxis.set_minor_formatter(NullFormatter())


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def study_rows(rows):
    """Rows of the study: genomes of GENOMES, methods of MAIN + SUPP (old run directories ignored)."""
    return [r for r in rows if C.keep(r["genome"], r["method"]) and r["method"] in LAB]


def legend_handles(methods):
    return [Line2D([0], [0], color=COL[m], ls=LS[m], marker=MK[m], ms=4, lw=1.2, label=LAB[m]) for m in methods]


def panel(fig, ax, letter, dx=0.06):
    bb = ax.get_position()
    fig.text(max(bb.x0 - dx, 0.004), bb.y1 + 0.012, letter, fontsize=10, fontweight="bold", va="bottom")


def save(fig, out, name, written):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, "%s.%s" % (name, ext)), dpi=300)
    plt.close(fig)
    written.append(name)


def fig_results(R, out, genome, written, q=25, methods=MAIN, name="figS_results", fraction=False, part="all"):
    """Accuracy, false positives, CPU time and memory of one genome (the nine simulated datasets).
    Rows: (a) endogenous reads placed correctly at any MAPQ, (b) placed correctly at MAPQ >= q (numbers of
    reads; fraction=True: percentages of the endogenous reads), (c) placed wrongly at MAPQ >= q per 10,000;
    bottom row: (d) bacterial reads aligned at MAPQ >= q, (e) CPU time, (f) peak resident memory.
    part="accuracy": the three accuracy rows only (a-c); part="resources": the bottom row only (a-c)."""
    # the giant sequoia and T2T-CHM13 were aligned on another computer, with 16 threads (32_sequoia_desktop.sh)
    nthreads = "16 threads, other computer" if genome in ("sequoia", "human") else "6 threads"
    acc, res = int(part in ("all", "accuracy")), int(part in ("all", "resources"))
    runs = {(r["genome"], r["divergence"], r["damage"], r["method"]): r for r in R}
    methods = [m for m in methods if any(k[0] == genome and k[3] == m for k in runs)]
    if not methods:
        print("  %s: no runs for %s, skipped" % (name, genome))
        return
    g = genome
    H = 0.75 + 0.18 * math.ceil(len(methods) / 3) + 1.95 * 3 * acc + 2.45 * res + (0.35 if res else 0.2)
    fig = plt.figure(figsize=(7.2, H))
    head = 1 - (0.04 + 0.178 * math.ceil(len(methods) / 3) + 0.1) / H  # below the legend (three columns)
    gs = fig.add_gridspec(3 * acc + res, 3, height_ratios=[1] * (3 * acc) + [1.15] * res, hspace=0.62 if acc else 0.4,
                          wspace=0.4, left=0.14 if not fraction else 0.085, right=0.985, top=head - 0.42 / H,
                          bottom=(0.95 if res else 0.55) / H)
    L = iter("abcdef")
    ns = sorted({int(r["endo_n"]) for k, r in runs.items() if k[0] == g})
    nlab = "{:,}".format(ns[0]) if len(ns) == 1 else "{:,}-{:,}".format(ns[0], ns[-1])
    fig.text(0.5, head, "%s: nine simulated datasets (%s endogenous reads each)" % (GLAB[g], nlab),
             ha="center", va="top", fontsize=7.5, color=INK)
    # (a, b) correct and (c) wrong endogenous reads, per damage level (columns) and divergence level (x)
    pct = " (%)" if fraction else ""
    for row, (key, ylab, letter) in enumerate((("endo_correct_q0", "placed correctly%s,\nany MAPQ" % pct, "a"),
                                               ("endo_correct_q%d" % q, "placed correctly%s,\nMAPQ$\\geq$%d" % (pct, q), "b"),
                                               ("endo_wrong_q%d" % q, "placed wrongly per\n10,000, MAPQ$\\geq$%d" % q, "c"))
                                              if acc else ()):
        letter = next(L)
        for j, dm in enumerate(LEVELS):
            ax = fig.add_subplot(gs[row, j])
            style(ax)
            for m in methods:
                ys = []
                for dv in LEVELS:
                    r = runs.get((g, dv, dm, m))
                    if not r:
                        ys.append(float("nan"))
                    elif row < 2:
                        ys.append(100 * int(r[key]) / int(r["endo_n"]) if fraction else int(r[key]))
                    else:
                        ys.append(max(1e4 * int(r[key]) / int(r["endo_n"]), FLOOR))
                ax.plot(range(3), ys, color=COL[m], ls=LS[m], marker=MK[m], ms=3.2, lw=1.1,
                        mec="white", mew=0.4, zorder=3 if m.startswith("brewery") else 2)
            if row == 2:
                logaxis(ax, subs=(1.0,))
                ax.set_ylim(FLOOR * 0.7, None)
            elif not fraction:
                ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "{:,.0f}".format(v)))
            ax.set_xticks(range(3))
            ax.set_xticklabels([DIVLAB[g][d] for d in LEVELS], fontsize=5.6)
            ax.set_xlim(-0.25, 2.25)
            if row == 0:
                ax.set_title(DLAB[dm], color=INK)
            if j == 0:
                ax.set_ylabel(ylab)
                panel(fig, ax, letter, 0.08)
    fig.legend(handles=legend_handles(methods), loc="upper center", ncol=3, frameon=False,
               bbox_to_anchor=(0.53, 1 - 0.04 / H), columnspacing=1.2, handlelength=2.6)
    foot = "a-c: endogenous reads. c: counts of 0 drawn at %g." % FLOOR
    if not res:
        fig.text(0.008, 0.06 / H, foot, fontsize=5.5, color=INK2)
        save(fig, out, name, written)
        return
    rr = 3 * acc  # row of the resource panels
    w = 0.8 / len(methods)
    # (d) bacterial false positives, per damage level: one small dot per divergence level, marker = mean
    axc = fig.add_subplot(gs[rr, 0])
    style(axc)
    for k, m in enumerate(methods):
        for i, dm in enumerate(LEVELS):
            vals = [1e4 * int(runs[(g, dv, dm, m)]["bact_mapped_q%d" % q]) / int(runs[(g, dv, dm, m)]["bact_n"])
                    for dv in LEVELS if (g, dv, dm, m) in runs]
            if not vals:
                continue
            x = i - 0.4 + w * (k + 0.5)
            axc.scatter([x] * len(vals), [max(v, FLOOR) for v in vals], color=COL[m], s=2.5, lw=0, alpha=0.6, zorder=2)
            axc.scatter([x], [max(sum(vals) / len(vals), FLOOR)], color=COL[m], marker=MK[m], s=12, lw=0.3,
                        edgecolor="white", zorder=3)
    logaxis(axc, subs=(1.0,))
    axc.set_ylim(FLOOR * 0.7, None)
    axc.set_xticks(range(3))
    axc.set_xticklabels(["low", "medium", "high"])
    axc.set_xlabel("damage")
    axc.set_ylabel("bacterial reads aligned\nper 10,000, MAPQ$\\geq$%d" % q)
    ld, le, lf = next(L), next(L), next(L)
    panel(fig, axc, ld, 0.08)
    fig.text(0.008, 0.06 / H, ("%s%s: counts of 0 drawn at %g; small dots, divergence levels; marker, mean. %s: CPU time "
                               "(user + system, %s); dots, the nine datasets; bar, mean.")
             % ("a-c: endogenous reads. c, " if acc else "", ld, FLOOR, le, nthreads), fontsize=5.5, color=INK2)
    # (e) CPU time of the alignment relative to bwa aln with the aDNA settings, on a linear scale: one dot
    # per dataset (the ratio on that dataset), bar = mean ratio, labeled
    axd = fig.add_subplot(gs[rr, 1])
    style(axd)
    ref = "bwa_adna"
    rel = any(k[0] == g and k[3] == ref for k in runs)
    top = 0
    for k, m in enumerate(methods):
        v = []
        for dv in LEVELS:
            for dm in LEVELS:
                r, b = runs.get((g, dv, dm, m)), runs.get((g, dv, dm, ref))
                if not r or (rel and not b):
                    continue
                x = float(r["cpu_map_s"]) / (float(b["cpu_map_s"]) if rel else 1.0)
                if not math.isnan(x):
                    v.append(x)
        if not v:
            continue
        mean = sum(v) / len(v)
        axd.bar(k, mean, width=0.7, color=COL[m], edgecolor="white", lw=0.5, zorder=2)
        axd.scatter([k] * len(v), v, color=INK, s=2.5, lw=0, zorder=3)
        axd.text(k, max(max(v), mean), ("%.2f\u00d7" % mean) if rel else "%.0f" % mean, ha="center", va="bottom",
                 fontsize=5.3, color=INK2)
        top = max(top, max(v))
    axd.set_ylim(0, top * 1.15 if top else 1)
    if rel:
        axd.axhline(1, color=INK2, lw=0.6, ls=":", zorder=1)
    axd.set_xticks(range(len(methods)))
    axd.set_xticklabels([SHORT[m] for m in methods], fontsize=5.2, rotation=90)
    axd.set_xlim(-0.6, len(methods) - 0.4)
    axd.set_ylabel("CPU time relative to bwa aln\n-n 0.01 -o 2 -l 16500" if rel else
                   "CPU time of the alignment (s)\n(user + system, %s)" % nthreads)
    panel(fig, axd, le, 0.075)
    # (e) peak resident memory (maximum over the datasets)
    axe = fig.add_subplot(gs[rr, 2])
    style(axe)
    top = 0
    for k, m in enumerate(methods):
        v = [float(runs[(g, dv, dm, m)]["rss_mb"]) / 1024 for dv in LEVELS for dm in LEVELS if (g, dv, dm, m) in runs]
        if not v:
            continue
        axe.bar(k, max(v), width=0.7, color=COL[m], edgecolor="white", lw=0.5)
        axe.text(k, max(v), "%.1f" % max(v), ha="center", va="bottom", fontsize=5.3, color=INK2)
        top = max(top, max(v))
    axe.set_ylim(0, top * 1.15 if top else 1)
    axe.set_xticks(range(len(methods)))
    axe.set_xticklabels([SHORT[m] for m in methods], fontsize=5.2, rotation=90)
    axe.set_ylabel("peak resident memory (GB)")
    panel(fig, axe, lf, 0.07)
    save(fig, out, name, written)


def read_teeth(paper=C.PAPER, genome=MAIN_GENOME):
    """The empirical teeth (runs/<genome>/emp_<tooth>/<method>), read as 12_numbers.py reads them (read_emp:
    reads mapped per MAPQ threshold, CPU time summed over time.*, strobealign's indexing subtracted); BreWeRY
    runs not made with the paper's binary are skipped. Returns {tooth: {method: emp}}."""
    import glob
    spec = importlib.util.spec_from_file_location("numbers12", os.path.join(HERE, "12_numbers.py"))
    N = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(N)
    T = {}
    for td in sorted(glob.glob(os.path.join(paper, "runs", genome, "emp_*"))):
        E = {}
        for d in sorted(glob.glob(os.path.join(td, "*"))):
            m = os.path.basename(d)
            if m not in C.METHODS or not os.path.exists(os.path.join(d, "emp.txt")):
                continue
            if C.is_brewery(m) and C.brewery_binary(d) != C.PAPER_BINARY:
                print("  fig_main: %s was made with an older binary; skipped" % d)
                continue
            E[m] = N.read_emp(d, paper)
        if E:
            T[os.path.basename(td)[4:]] = E
    return T


def fig_main(R, out, written, results, genome=MAIN_GENOME, methods=MAIN, q=25, name="fig_main"):
    """The single figure of the Application Note (full page width), GRCh38 and the three teeth.
    Top row, the nine simulated datasets (x: damage level, divergence rising within each): (a) endogenous reads
    placed correctly at any MAPQ and (b) at MAPQ >= q (% of the endogenous reads), (c) endogenous reads placed
    wrongly at MAPQ >= q and (d) bacterial reads aligned at MAPQ >= q (per 10,000; log). Bottom row: (e) CPU
    time relative to bwa aln aDNA (linear; bar = mean of the nine datasets, dots = datasets), (f) peak resident
    memory (maximum over the datasets), (g) RMSE of the measured damage profile (results/damage_fidelity.tsv;
    bar = mean of the three divergence levels, dots = levels), (h) teeth: reads at MAPQ >= q, change relative to
    bwa aln aDNA (%), (i) teeth: CPU time relative to bwa aln aDNA."""
    ref = "bwa_adna"
    g = genome
    runs = {(r["divergence"], r["damage"], r["method"]): r for r in R if r["genome"] == g}
    methods = [m for m in methods if any(k[2] == m for k in runs)]
    if not methods:
        print("  %s: no runs for %s, skipped" % (name, g))
        return
    fid = os.path.join(results, "damage_fidelity.tsv")
    D = {(r["divergence"], r["damage"], r["method"]): float(r["rmse_pp"])
         for r in (read_tsv(fid) if os.path.exists(fid) else []) if r["genome"] == g}
    T = read_teeth(genome=g)
    teeth = sorted(T)
    W, H = 6.9, 4.9
    fig = plt.figure(figsize=(W, H))
    top = fig.add_gridspec(1, 4, left=0.085, right=0.99, top=1 - 0.82 / H, bottom=1 - 2.35 / H, wspace=0.6)
    bot = fig.add_gridspec(1, 5, left=0.085, right=0.99, top=1 - 3.2 / H, bottom=0.42 / H, wspace=0.85,
                           width_ratios=[0.8, 0.8, 1.35, 1.1, 1.0])
    fig.legend(handles=legend_handles(methods), loc="upper center", ncol=3, frameon=False,
               bbox_to_anchor=(0.53, 1 - 0.0 / H), columnspacing=1.4, handlelength=2.6)
    ns = sorted({int(r["endo_n"]) for r in runs.values()})
    head = "%s: nine simulated datasets (about %s endogenous reads each)" % (GLAB[g], "{:,.1f} million".format(ns[0] / 1e6))
    fig.text(0.004, 1 - 0.47 / H, head, ha="left", va="center", fontsize=7, color=INK, fontweight="bold")
    fig.text(0.004, 1 - 2.87 / H, "%s, the same nine datasets" % GLAB[g], ha="left", va="center", fontsize=7,
             color=INK, fontweight="bold")
    L = iter("abcdefghi")

    # (a-d) per dataset: x = damage group, divergence rising within the group
    gap = 0.7
    xs = {(dv, dm): j * (3 + gap) + i for j, dm in enumerate(LEVELS) for i, dv in enumerate(LEVELS)}
    centers = [j * (3 + gap) + 1 for j in range(3)]
    specs = (("endo_correct_q0", "endo_n", 100, False, "Correct, any MAPQ", "endogenous reads (%)"),
             ("endo_correct_q%d" % q, "endo_n", 100, False, "Correct, MAPQ$\\geq$%d" % q,
              "endogenous reads (%)"),
             ("endo_wrong_q%d" % q, "endo_n", 1e4, True, "Wrong, MAPQ$\\geq$%d" % q,
              "per 10,000\nendogenous reads"),
             ("bact_mapped_q%d" % q, "bact_n", 1e4, True, "Bacterial, MAPQ$\\geq$%d" % q,
              "per 10,000\nbacterial reads"))
    for col, (key, den, scale, log, title, ylab) in enumerate(specs):
        ax = fig.add_subplot(top[0, col])
        style(ax)
        for m in methods:
            for dm in LEVELS:
                px, py = [], []
                for dv in LEVELS:
                    r = runs.get((dv, dm, m))
                    if not r:
                        continue
                    v = scale * int(r[key]) / int(r[den])
                    px.append(xs[(dv, dm)])
                    py.append(max(v, FLOOR) if log else v)
                ax.plot(px, py, color=COL[m], ls=LS[m], marker=MK[m], ms=3.0, lw=1.0, mec="white", mew=0.4,
                        zorder=3 if C.is_brewery(m) else 2)
        if log:
            logaxis(ax, subs=(1.0,))
            ax.set_ylim(FLOOR * 0.7, None)
        ax.set_xticks(sorted(xs.values()))
        ax.set_xticklabels([])
        ax.tick_params(axis="x", length=2)
        for c, dm in zip(centers, ("low", "medium", "high")):
            ax.text(c, -0.07, dm, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.3,
                    color=INK2)
        ax.set_xlim(-0.5, xs[("high", "high")] + 0.5)
        ax.set_xlabel("damage", labelpad=9)
        ax.set_title(title, color=INK, fontsize=7, loc="left")
        ax.set_ylabel(ylab)
        panel(fig, ax, next(L), 0.065)

    def method_ticks(ax, ms):
        """The legend markers as the x tick labels of a bar chart with one bar per method."""
        ax.set_xticks(range(len(ms)))
        ax.set_xticklabels([])
        ax.tick_params(axis="x", length=0)
        for k, m in enumerate(ms):
            ax.scatter([k], [-0.07], marker=MK[m], s=14, color=COL[m], edgecolor="white", lw=0.3,
                       transform=ax.get_xaxis_transform(), clip_on=False)
        ax.set_xlim(-0.6, len(ms) - 0.4)

    # (e) CPU time relative to bwa aln aDNA, the nine datasets
    ax = fig.add_subplot(bot[0, 0])
    style(ax)
    hi = 0
    hi_all = max([float(runs[(dv, dm, m)]["cpu_map_s"]) / float(runs[(dv, dm, ref)]["cpu_map_s"])
                  for m in methods for dv in LEVELS for dm in LEVELS if (dv, dm, m) in runs and (dv, dm, ref) in runs]
                 or [1.0])
    for k, m in enumerate(methods):
        v = [float(runs[(dv, dm, m)]["cpu_map_s"]) / float(runs[(dv, dm, ref)]["cpu_map_s"])
             for dv in LEVELS for dm in LEVELS if (dv, dm, m) in runs and (dv, dm, ref) in runs]
        if not v:
            continue
        mean = sum(v) / len(v)
        ax.bar(k, mean, width=0.72, color=COL[m], edgecolor="white", lw=0.5, zorder=2)
        ax.scatter([k] * len(v), v, color=INK, s=1.5, lw=0, zorder=3)
        ax.text(k, max(max(v), mean) + 0.04 * hi_all, "%.2f" % mean, ha="center", va="bottom", fontsize=5.2, color=INK2,
                rotation=90)
        hi = max(hi, max(v))
    ax.axhline(1, color=INK2, lw=0.6, ls=":", zorder=1)
    ax.set_ylim(0, hi * 1.3)
    method_ticks(ax, methods)
    ax.set_title("CPU time", color=INK, fontsize=7, loc="left")
    ax.set_ylabel("relative to bwa aln\n-n 0.01 -o 2 -l 16500")
    panel(fig, ax, next(L), 0.075)

    # (f) peak resident memory
    ax = fig.add_subplot(bot[0, 1])
    style(ax)
    hi = 0
    for k, m in enumerate(methods):
        v = [float(runs[(dv, dm, m)]["rss_mb"]) / 1024 for dv in LEVELS for dm in LEVELS if (dv, dm, m) in runs]
        if not v:
            continue
        ax.bar(k, max(v), width=0.72, color=COL[m], edgecolor="white", lw=0.5, zorder=2)
        ax.text(k, max(v) + 0.3, "%.1f" % max(v), ha="center", va="bottom", fontsize=5.2, color=INK2, rotation=90)
        hi = max(hi, max(v))
    ax.set_ylim(0, hi * 1.3)
    method_ticks(ax, methods)
    ax.set_title("Peak memory", color=INK, fontsize=7, loc="left")
    ax.set_ylabel("resident memory (GB)")
    panel(fig, ax, next(L), 0.065)

    # (g) damage-profile RMSE per damage level
    ax = fig.add_subplot(bot[0, 2])
    style(ax)
    dm_methods = [m for m in methods if any(k[2] == m for k in D)]
    w = 0.84 / max(len(dm_methods), 1)
    for j, m in enumerate(dm_methods):
        for i, dm in enumerate(LEVELS):
            vals = [D[(dv, dm, m)] for dv in LEVELS if (dv, dm, m) in D]
            if not vals:
                continue
            x = i - 0.42 + w * (j + 0.5)
            ax.bar(x, sum(vals) / len(vals), width=w * 0.9, color=COL[m], edgecolor="white", lw=0.3, zorder=2)
            ax.scatter([x] * len(vals), vals, s=1.5, color=INK, zorder=3, lw=0)
    ax.set_yscale("log")
    ax.set_yticks([0.1, 0.3, 1, 3])
    ax.set_yticklabels(["0.1", "0.3", "1", "3"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks(range(3))
    ax.set_xticklabels(["low", "medium", "high"], fontsize=6.3)
    ax.tick_params(axis="x", length=0)
    ax.set_xlabel("damage")
    ax.set_title("Damage RMSE", color=INK, fontsize=7, loc="left")
    ax.set_ylabel("measured vs simulated\n(percentage points)")
    panel(fig, ax, next(L), 0.06)

    # (h, i) the teeth
    tm = [m for m in methods if all(m in T[t] for t in teeth)]
    hx = fig.add_subplot(bot[0, 3])
    ix = fig.add_subplot(bot[0, 4])
    for ax in (hx, ix):
        style(ax)
    others = [m for m in tm if m != ref]
    w = 0.84 / max(len(others), 1)
    for j, m in enumerate(others):
        for i, t in enumerate(teeth):
            v = 100 * (T[t][m]["mapped"][q] / T[t][ref]["mapped"][q] - 1)
            hx.bar(i - 0.42 + w * (j + 0.5), v, width=w * 0.9, color=COL[m], edgecolor="white", lw=0.3, zorder=2)
    hx.axhline(0, color=INK2, lw=0.6, zorder=3)
    hx.set_title("MAPQ$\\geq$%d reads" % q, color=INK, fontsize=7, loc="left")
    hx.set_ylabel("change vs bwa aln\n-n 0.01 -o 2 -l 16500 (%)")
    w = 0.84 / max(len(tm), 1)
    hi = 0
    for j, m in enumerate(tm):
        for i, t in enumerate(teeth):
            c, b = T[t][m]["cpu"], T[t][ref]["cpu"]
            if math.isnan(c):
                continue
            ix.bar(i - 0.42 + w * (j + 0.5), c / b, width=w * 0.9, color=COL[m], edgecolor="white", lw=0.3, zorder=2)
            hi = max(hi, c / b)
    ix.axhline(1, color=INK2, lw=0.6, ls=":", zorder=1)
    ix.set_ylim(0, max(hi, 1) * 1.12)
    ix.set_title("CPU time", color=INK, fontsize=7, loc="left")
    ix.set_ylabel("relative to bwa aln\n-n 0.01 -o 2 -l 16500")
    nreads = sorted({int(open(os.path.join(C.PAPER, "runs", g, "emp_" + t, ref, "emp.txt")).readline().split()[4])
                     for t in teeth})
    for ax, ll in ((hx, next(L)), (ix, next(L))):
        ax.set_xticks(range(len(teeth)))
        ax.set_xticklabels(teeth, fontsize=6.3)
        ax.tick_params(axis="x", length=0)
        ax.set_xlabel("tooth")
        panel(fig, ax, ll, 0.075)
    fig.text(hx.get_position().x0 - 0.075, 1 - 2.87 / H, "Three teeth (%s reads each), %s"
             % ("{:,}".format(nreads[0]) if len(nreads) == 1 else "{:,}-{:,}".format(nreads[0], nreads[-1]),
                C.GENOME_SHORT[g]), ha="left", va="center", fontsize=7, color=INK, fontweight="bold")
    save(fig, out, name, written)


def fig_damage_events(S, out, written, methods, genomes=GENOMES, name="figS_damage_events"):
    """Correct endogenous reads (MAPQ >= 25) by number of damage events, high damage datasets, per genome."""
    genomes = [g for g in genomes if any(s["genome"] == g for s in S)]
    if not genomes:
        return
    fig, axes = plt.subplots(1, len(genomes), figsize=(7.2, 2.6), squeeze=False, sharey=True)
    bins = ["0", "1", "2", "3", "4+"]
    present = set()
    for gi, g in enumerate(genomes):
        ax = axes[0][gi]
        style(ax)
        for m in methods:
            n, c = defaultdict(int), defaultdict(int)
            for s in S:
                if s["genome"] == g and s["method"] == m and s["stratum"] == "damage_events" and s["dataset"].endswith("_dmghigh"):
                    n[s["bin"]] += int(s["endo_n"])
                    c[s["bin"]] += int(s["correct_q25"])
            if not n:
                continue
            present.add(m)
            ys = [100 * c[b] / n[b] if n[b] else float("nan") for b in bins]
            ax.plot(range(len(bins)), ys, color=COL[m], ls=LS[m], marker=MK[m], ms=3.2, lw=1.1, mec="white", mew=0.4)
        ax.set_xticks(range(len(bins)))
        ax.set_xticklabels(bins)
        ax.set_xlabel("damage events in the read")
        ax.set_title(GLAB[g])
        if gi == 0:
            ax.set_ylabel("correct, MAPQ$\\geq$25 (%)\n(high damage, three divergence levels)")
    fig.legend(handles=legend_handles([m for m in methods if m in present]), loc="upper center", ncol=3,
               frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.8))
    save(fig, out, name, written)


def fig_mapq_curves(H, R, out, written, genomes=GENOMES, methods=MAIN):
    """Supplementary: correct endogenous vs false (wrong endogenous + bacterial) as the MAPQ threshold varies."""
    hist = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    for h in H:
        if not C.keep(h["genome"], h["method"]):
            continue
        k = (h["genome"], h["dataset"], h["method"])
        hist[k][int(h["mapq"])] = [int(h["endo_correct"]), int(h["endo_wrong"]), int(h["bact_mapped"])]
    endo_n = {(r["genome"], r["dataset"], r["method"]): int(r["endo_n"]) for r in R}
    genomes = [g for g in genomes if any(k[0] == g for k in hist)]
    if not genomes:
        return
    present = set()
    fig, axes = plt.subplots(len(genomes), 3, figsize=(7.2, 2.3 * len(genomes) + 0.4), squeeze=False)
    for i, g in enumerate(genomes):
        for j, dm in enumerate(LEVELS):
            ax = axes[i][j]
            style(ax)
            ds = "%s_divmid_dmg%s" % (g, dm)
            for m in methods:
                k = (g, ds, m)
                if k not in hist or k not in endo_n:
                    continue
                present.add(m)
                qs = sorted(hist[k], reverse=True)
                c = f = 0
                xs, ys = [], []
                for q in qs:
                    c += hist[k][q][0]
                    f += hist[k][q][1] + hist[k][q][2]
                    xs.append(max(f, 0.8))
                    ys.append(100 * c / endo_n[k])
                ax.plot(xs, ys, color=COL[m], ls=LS[m], lw=1.1)
                for qmark in (25, 30):
                    cc = sum(v[0] for q, v in hist[k].items() if q >= qmark)
                    ff = sum(v[1] + v[2] for q, v in hist[k].items() if q >= qmark)
                    ax.scatter([max(ff, 0.8)], [100 * cc / endo_n[k]], color=COL[m], marker=MK[m], s=10,
                               edgecolor="white", lw=0.3, zorder=3)
            ax.set_xscale("log")
            if i == 0:
                ax.set_title(DLAB[dm])
            if j == 0:
                ax.set_ylabel("%s, mid divergence\ncorrect endogenous (%%)" % GLAB[g])
            if i == len(genomes) - 1 and j == 1:
                ax.set_xlabel("false alignments (wrong endogenous + bacterial)")
    fig.legend(handles=legend_handles([m for m in methods if m in present]), loc="upper center", ncol=3,
               frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.55 / (2.3 * len(genomes) + 0.4)))
    save(fig, out, "figS_mapq_curves", written)


def fig_damage_profiles(out, written, ex="/home/gabriel/Software/gargammel/examples_damage_inserts"):
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.2))
    names = [("Ust_Ishim", "low"), ("cth842", "mid"), ("ATP2", "high")]
    for (smp, lv), col in zip(names, ["#86b6ef", "#2a78d6", "#104281"]):
        for end, ax in (("5p", axes[0]), ("3p", axes[1])):
            rows = list(csv.DictReader(open(os.path.join(ex, "%s.%s.prof" % (smp, end))), delimiter="\t"))
            for key, ls in (("C>T", "-"), ("G>A", "--")):
                ys = [float(r[key]) for r in rows]
                if max(ys) > 0:
                    ax.plot(range(1, len(rows) + 1), ys, color=col, ls=ls, marker="o", ms=2.5, lw=1.1,
                            label="%s (%s), %s" % (smp.replace("_", "'-"), lv, key.replace(">", " to ")))
    axes[0].set_title("5' end of the read")
    axes[1].set_title("3' end of the read")
    for ax in axes[:2]:
        style(ax)
        ax.set_xlabel("position from the end of the read")
        ax.set_ylabel("substitution frequency")
        ax.legend(frameon=False, fontsize=5.5)
    axes[1].invert_xaxis()
    ax = axes[2]
    style(ax)
    xs, ys = [], []
    with gzip.open(os.path.join(ex, "cth842.isize.gz"), "rt") as fh:
        for line in fh:
            a, b = line.split()
            xs.append(int(a))
            ys.append(int(b))
    tot = sum(ys)
    ax.fill_between(xs, [100 * y / tot for y in ys], color="#2a78d6", alpha=0.85, lw=0)
    ax.set_xlim(30, 160)
    ax.set_title("Molecule length (cth842)")
    ax.set_xlabel("length (bp)")
    ax.set_ylabel("molecules (%)")
    fig.tight_layout()
    save(fig, out, "figS_damage_lengths", written)


def fig_error_budget(E, out, written):
    """Supplementary (and graphical abstract source): differences per read by cause."""
    genomes = [g for g in GENOMES if any(e["genome"] == g for e in E)]
    if not genomes:
        return
    fig, axes = plt.subplots(1, len(genomes), figsize=(7.2, 2.4), squeeze=False, sharey=True)
    cols = {"divergence": "#2a78d6", "damage": "#eb6834", "sequencing": "#52514e"}
    for gi, g in enumerate(genomes):
        ax = axes[0][gi]
        style(ax)
        rows = {(e["divergence"], e["damage"]): e for e in E if e["genome"] == g}
        x = 0
        ticks, labs = [], []
        for dv in LEVELS:
            for dm in LEVELS:
                e = rows.get((dv, dm))
                if not e:
                    continue
                bottom = 0
                for k in ("divergence", "damage", "sequencing"):
                    v = float(e["per_read_" + k])
                    ax.bar(x, v, bottom=bottom, color=cols[k], width=0.78, edgecolor="white", lw=0.5)
                    bottom += v
                ticks.append(x)
                labs.append(dm[0].upper())
                x += 1
            x += 0.6
        ax.set_xticks(ticks)
        ax.set_xticklabels(labs, fontsize=6)
        for k, dv in enumerate(LEVELS):
            ax.text(1 + k * 3.6, -0.17, DIVLAB[g][dv].split("\n")[0], transform=ax.get_xaxis_transform(), ha="center",
                    va="top", fontsize=5.6, color=INK2)
        ax.set_title(GLAB[g])
        if gi == 0:
            ax.set_ylabel("differences to the reference per read")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in cols.values()]
    fig.legend(handles, ["divergence (seq-gen)", "damage (deamSim)", "sequencing error after merging (ART, leeHom)"],
               loc="upper center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.02, 1, 0.9))
    save(fig, out, "figS_error_budget", written)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    R = study_rows(read_tsv(os.path.join(a.results, "runs.tsv")))
    S = study_rows(read_tsv(os.path.join(a.results, "strata.tsv")))
    H = read_tsv(os.path.join(a.results, "mapq_hist.tsv"))
    C.warn_old_binary(R, "10_figures.py")
    written = []
    # main text: hg38 (fig_main: the single figure of the Application Note)
    fig_main(R, a.out, written, a.results)
    fig_results(R, a.out, MAIN_GENOME, written, part="accuracy", name="fig1_accuracy")
    fig_results(R, a.out, MAIN_GENOME, written, part="resources", name="fig2_resources")
    # Supplement
    fig_results(R, a.out, MAIN_GENOME, written, fraction=True, name="figS_results_fraction")
    fig_results(R, a.out, MAIN_GENOME, written, q=30, name="figS_results_q30")
    for g in C.SUPP_GENOMES:
        fig_results(R, a.out, g, written, name="figS_results_%s" % C.GENOME_FILE[g])
    other = ["brewery", "bwa_adna"] + SUPP
    for g in GENOMES:
        fig_results(R, a.out, g, written, methods=other,
                    name="figS_other_settings" + ("" if g == MAIN_GENOME else "_" + C.GENOME_FILE[g]))
    fig_damage_events(S, a.out, written, MAIN + ["brewery_fixed"])
    fig_mapq_curves(H, R, a.out, written)
    fig_damage_profiles(a.out, written)
    eb = os.path.join(a.results, "error_budget.tsv")
    if os.path.exists(eb):
        fig_error_budget(read_tsv(eb), a.out, written)
    print("figures written to %s: %s" % (os.path.abspath(a.out), " ".join(written)))


if __name__ == "__main__":
    main()

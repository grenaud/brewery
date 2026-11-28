#!/usr/bin/env python3
"""28_single_thread.py -- Supplement: the main aligners on one thread (27_single_thread.sh).

    python3 28_single_thread.py [--paper DIR] [--results ../results] [--out ../paper/figures] [--tables ../paper/tables]

Inputs: runs/hg38/st1_hg38_divmid_dmg{low,mid,high}/<method>/{time.*, eval.txt, map.log} (500,000 merged reads
of the medium-divergence hg38 datasets of 10 million molecules, aligned with T=1), and
runs/hg38/st1_index/strobealign_index (strobealign's indexing cost on one thread, subtracted from its CPU
time as in 06_summarize.py).
Outputs: results/single_thread.tsv (one row per run), tables/tab_single_thread.tex (CPU time in seconds,
relative to bwa aln with the aDNA settings, peak memory, endogenous reads placed correctly at MAPQ >= 25 and
bacterial reads aligned at MAPQ >= 25), figure figS_single_thread (CPU time relative to bwa aln, linear scale,
one bar per aligner and damage level).
"""
import argparse
import glob
import importlib.util
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("figs", os.path.join(HERE, "10_figures.py"))
F = importlib.util.module_from_spec(spec)
spec.loader.exec_module(F)
spec2 = importlib.util.spec_from_file_location("summ", os.path.join(HERE, "06_summarize.py"))
S = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(S)
plt = F.plt
METHODS = ["brewery", "brewery_fixed", "bwa_adna", "bwa_default", "bowtie2", "strobealign_hry_as60"]
REF = "bwa_adna"


def times(d):
    tm = {"cpu": 0.0, "wall": 0.0, "rss_kb": 0}
    for tf in glob.glob(os.path.join(d, "time.*")):
        t = S.parse_time(tf)
        tm["cpu"] += t.get("user", 0) + t.get("sys", 0)
        tm["wall"] += t.get("wall", 0)
        tm["rss_kb"] = max(tm["rss_kb"], t.get("rss_kb", 0))
    return tm


def accuracy(path):
    """endo_n, correct and wrong endogenous reads at MAPQ >= 25, bacterial reads and those aligned at MAPQ >= 25."""
    txt = open(path).read().split("## Per MAPQ threshold")[1].split("\n\n")[0].strip().split("\n")
    h = txt[0].split("\t")
    rows = {int(l.split("\t")[0]): dict(zip(h, l.split("\t"))) for l in txt[1:]}
    r = rows[25]
    n = int(r["endo_n"])
    bn = sum(int(r[k]) for k in h if re.match(r"b\d+_n$", k))
    bf = sum(int(r[k]) for k in h if k.endswith("_mapped(FP)"))
    return n, round(float(r["endo_correct"]) * n), round(float(r["endo_wrong"]) * n), bn, bf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "figures"))
    ap.add_argument("--tables", default=os.path.join(HERE, "..", "paper", "tables"))
    a = ap.parse_args()
    idx = os.path.join(a.paper, "runs", "hg38", "st1_index", "strobealign_index", "time.map")
    idx_cpu = None
    if os.path.exists(idx):
        t = S.parse_time(idx)
        idx_cpu = t.get("user", 0) + t.get("sys", 0)
    rows = []
    for dm in F.LEVELS:
        ds = "st1_hg38_divmid_dmg%s" % dm
        for m in METHODS:
            d = os.path.join(a.paper, "runs", "hg38", ds, m)
            if not os.path.exists(os.path.join(d, "eval.txt")):
                continue
            tm = times(d)
            if m.startswith("strobealign"):
                tm["cpu"] = tm["cpu"] - idx_cpu if idx_cpu is not None else float("nan")
            n, c, w, bn, bf = accuracy(os.path.join(d, "eval.txt"))
            rows.append({"damage": dm, "method": m, "cpu_s": tm["cpu"], "wall_s": tm["wall"], "rss_mb": tm["rss_kb"] / 1024,
                         "endo_n": n, "correct_q25": c, "wrong_q25": w, "bact_n": bn, "bact_q25": bf})
    ref = {r["damage"]: r["cpu_s"] for r in rows if r["method"] == REF}
    for r in rows:
        r["cpu_rel"] = r["cpu_s"] / ref[r["damage"]] if r["damage"] in ref else float("nan")
    os.makedirs(a.results, exist_ok=True)
    cols = ["damage", "method", "cpu_s", "cpu_rel", "wall_s", "rss_mb", "endo_n", "correct_q25", "wrong_q25", "bact_n", "bact_q25"]
    with open(os.path.join(a.results, "single_thread.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(("%.4f" % r[k]) if isinstance(r[k], float) else str(r[k]) for k in cols) + "\n")
    if not rows:
        print("28_single_thread.py: no single-thread runs yet")
        return
    # table
    os.makedirs(a.tables, exist_ok=True)
    lab = {"brewery": "BreWeRY", "brewery_fixed": "BreWeRY, fixed $\\delta$", "bwa_adna": "\\texttt{bwa aln} (aDNA)",
           "bwa_default": "\\texttt{bwa aln} (default)", "bowtie2": "Bowtie2", "strobealign_hry_as60": "strobealign-HRY (AS$>$60)"}
    with open(os.path.join(a.tables, "tab_single_thread.tex"), "w") as o:
        o.write("\\begin{table}[H]\\centering\\small\n\\caption{One thread: 500,000 merged reads of each medium-divergence "
                "GRCh38 dataset aligned with a single thread. CPU time (user and system) of the alignment, relative to "
                "\\texttt{bwa aln -n 0.01 -o 2 -l 16500} on the same reads; peak resident memory; endogenous reads placed "
                "correctly and bacterial reads aligned, both with a mapping quality of at least 25. strobealign-HRY was run with its "
                "release settings (Supplementary Section~\\ref{supp-sec:strobeks}).}\\label{tab:singlethread}\n")
        o.write("\\begin{tabular}{llrrrrr}\n\\toprule\nDamage & Aligner & CPU (s) & Relative & Memory (GB) & Correct & Bacterial \\\\\n\\midrule\n")
        for dm in F.LEVELS:
            for r in [x for x in rows if x["damage"] == dm]:
                o.write("%s & %s & %s & %s & %.1f & %s & %s \\\\\n" % (
                    dm, lab[r["method"]], "{:,.0f}".format(r["cpu_s"]) if not math.isnan(r["cpu_s"]) else "NA",
                    "%.2f" % r["cpu_rel"] if not math.isnan(r["cpu_rel"]) else "NA", r["rss_mb"] / 1024,
                    "{:,}".format(r["correct_q25"]), "{:,}".format(r["bact_q25"])))
            o.write("\\midrule\n" if dm != F.LEVELS[-1] else "")
        o.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    # figure: CPU time relative to bwa aln, per damage level
    ms = [m for m in METHODS if any(r["method"] == m for r in rows)]
    fig, ax = plt.subplots(figsize=(4.6, 2.8))
    F.style(ax)
    w = 0.8 / len(ms)
    for j, m in enumerate(ms):
        for i, dm in enumerate(F.LEVELS):
            r = next((x for x in rows if x["method"] == m and x["damage"] == dm), None)
            if r is None or math.isnan(r["cpu_rel"]):
                continue
            x = i - 0.4 + w * (j + 0.5)
            ax.bar(x, r["cpu_rel"], width=w * 0.92, color=F.COL[m], edgecolor="white", lw=0.4, label=F.LAB[m] if i == 0 else None)
            ax.text(x, r["cpu_rel"], "%.2f" % r["cpu_rel"], ha="center", va="bottom", fontsize=4.6, color=F.INK2)
    ax.axhline(1, color=F.INK2, lw=0.6, ls=":")
    ax.set_xticks(range(3))
    ax.set_xticklabels([F.DLAB[d].replace(" (", "\n(") for d in F.LEVELS])
    ax.set_ylabel("CPU time on one thread,\nrelative to bwa aln -n 0.01 -o 2 -l 16500")
    ax.legend(frameon=False, fontsize=5.3, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, "figS_single_thread.%s" % ext), dpi=300)
    plt.close(fig)
    print("single_thread.tsv: %d runs; tab_single_thread.tex; figS_single_thread" % len(rows))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""13_tables.py -- LaTeX tables of the Supplement from the pipeline outputs.

    python3 -I 13_tables.py [--paper DIR] [--results ../results] [--out ../paper/tables]

tab_datasets.tex  per dataset: merged reads, endogenous and bacterial reads, damage and divergence
                  events per read, sequencing errors per read (Table S1)
tab_bact.tex      bacterial community (Table S2)
tab_mut.tex       realised substitutions per genome and level (Table S3)
tab_damage.tex    damage profiles (Table S4)
tab_index.tex     index construction: wall, CPU, peak memory, size on disk (Table S5)
tab_runs.tex      every run: CPU, wall, memory, accuracy at MAPQ >= 25 and 30 (Table S6, longtable)
tab_delta.tex     the damage model BreWeRY estimates by default (brewery runs: --damage, --damage-decay,
                  --damage-floor read from map.log by 06_summarize.py) vs the true damage of the
                  endogenous molecules (Table S7), with the constant rate of --damage auto-const
tab_lost.tex      reads gained and lost by BreWeRY against bwa aln (aDNA) (14_lost_reads.py)
Genomes: config.sh GENOMES (paperlib.py), hg38 first; methods: paperlib.METHODS (old run directories of
brewery_auto, brewery_fast and brewery_floor002 are ignored). BreWeRY runs made with an older binary than
the paper's are listed in a WARNING and marked with a dagger in tab_runs and tab_lost.
"""
import argparse
import csv
import glob
import gzip
import importlib.util
import math
import os
import re
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)
EX = "/home/gabriel/Software/gargammel/examples_damage_inserts"
BACT = "/home/gabriel/Data/Genomes/bacteria/k14"
GEN = C.GENOMES
LV = ["low", "mid", "high"]
MLAB = {"brewery": "BreWeRY", "bwa_adna": "bwa aln (aDNA)", "bwa_default": "bwa aln (default)",
        "bowtie2": "Bowtie2 e2e sens.", "strobealign_hry_as60": "strobealign-HRY (AS$>$60)",
        "brewery_fixed": "BreWeRY fixed $\\delta$", "brewery_adna": "BreWeRY \\texttt{-{}-adna}",
        "brewery_sensitive": "BreWeRY \\texttt{-{}-sensitive}", "brewery_const": "BreWeRY const. $\\delta$=0.3",
        "brewery_autoconst": "BreWeRY est. const. $\\delta$", "bowtie2_local": "Bowtie2 local sens.",
        "bowtie2_vsl": "Bowtie2 local v.sens.", "strobealign_hry": "strobealign-HRY (unfiltered)"}
MORDER = C.METHODS
assert set(MORDER) == set(MLAB)
DAGGER = "$^\\dagger$"
OLD_NOTE = (" $^\\dagger$: BreWeRY run made with an older binary than the paper's (%s); to be replaced."
            % C.PAPER_BINARY)


def gname(g):
    """Genome name in the tables (hg38: GRCh38; human: T2T-CHM13)."""
    return tex(C.GENOME_SHORT.get(g, g))


def tex(s):
    return s.replace("_", "\\_").replace("%", "\\%")


def big(n):
    return "{:,}".format(int(round(n)))


def parse_time(path):
    t = {}
    for line in open(path):
        line = line.strip()
        if line.startswith("User time"):
            t["user"] = float(line.split(":")[-1])
        elif line.startswith("System time"):
            t["sys"] = float(line.split(":")[-1])
        elif line.startswith("Elapsed (wall clock)"):
            s = 0.0
            for x in line.split("): ")[-1].split(":"):
                s = s * 60 + float(x)
            t["wall"] = s
        elif line.startswith("Maximum resident set size"):
            t["rss"] = int(line.split(":")[-1]) / 1024 / 1024
    return t


def true_damage(paper, genome, dataset, divergence, interior_from=10, maxd=1024):
    """True damage of the endogenous molecules of a dataset (truth.tsv.gz dmg column: 0-based positions
    and CT / GA on the molecule of frags.<divergence>.fa.gz, in molecule orientation). Returns the rate at
    the terminal base (C->T at the 5' base + G->A at the 3' base over the C and G sites there), the interior
    rate (events at interior_from or more bases from both ends over the C and G sites there), the mean rate
    (all events over all C and G sites), and model_mean(e, decay, floor): the mean of a positional model over
    the same sites (C at its distance from the 5' end, G at its distance from the 3' end)."""
    dmg = {}
    with gzip.open(os.path.join(paper, "sim", genome, dataset, "truth.tsv.gz"), "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(h)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["src"]] == "endo":
                dmg[f[0]] = f[ix["dmg"]]
    c_by_d, g_by_d = defaultdict(int), defaultdict(int)
    ev = sites = end_ev = end_sites = int_ev = int_sites = 0
    name = None
    with gzip.open(os.path.join(paper, "sim", genome, "frags.%s.fa.gz" % divergence), "rt") as fh:
        for line in fh:
            if line[0] == ">":
                name = line[1:].strip()
                continue
            if name not in dmg:
                continue
            s = line.strip().upper()
            n = len(s)
            for i, b in enumerate(s):
                if b == "C":
                    c_by_d[min(i, maxd)] += 1
                elif b == "G":
                    g_by_d[min(n - 1 - i, maxd)] += 1
                else:
                    continue
                sites += 1
                if min(i, n - 1 - i) >= interior_from:
                    int_sites += 1
            end_sites += (s[0] == "C") + (s[-1] == "G")
            if dmg[name] != ".":
                for e in dmg[name].split(","):
                    pos, kind = e.split(":")
                    pos = int(pos)
                    ev += 1
                    if (kind == "CT" and pos == 0) or (kind == "GA" and pos == n - 1):
                        end_ev += 1
                    if min(pos, n - 1 - pos) >= interior_from:
                        int_ev += 1

    def model_mean(e, decay, floor):
        tot = sum(cnt * C.model_rate(e, decay, floor, d) for d, cnt in c_by_d.items())
        tot += sum(cnt * C.model_rate(e, decay, floor, d) for d, cnt in g_by_d.items())
        return tot / sites

    return {"end": end_ev / end_sites, "interior": int_ev / int_sites, "mean": ev / sites, "model_mean": model_mean}


def hms(s):
    s = int(round(s))
    return "%d:%02d:%02d" % (s // 3600, s % 3600 // 60, s % 60) if s >= 3600 else "%d:%02d" % (s // 60, s % 60)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "tables"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    # S1 datasets
    eb = {}
    p = os.path.join(a.results, "error_budget.tsv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p), delimiter="\t"):
            eb[r["dataset"]] = r
    endo_runs = {}
    rp = os.path.join(a.results, "runs.tsv")
    if os.path.exists(rp):
        for r in csv.DictReader(open(rp), delimiter="\t"):
            endo_runs[r["dataset"]] = big(int(r["endo_n"]))
    rows = []
    for g in GEN:
        for dv in LV:
            for dm in LV:
                ds = "%s_div%s_dmg%s" % (g, dv, dm)
                d = os.path.join(a.paper, "sim", g, ds)
                lg = os.path.join(d, "leeHom.log")
                if not os.path.exists(lg):
                    continue
                m = re.search(r"Total (\d+); Merged \(trimming\) (\d+); Merged \(overlap\) (\d+)", open(lg).read())
                if not m:
                    continue
                tot, x, y = map(int, m.groups())
                e = eb.get(ds)
                # giant sequoia: the merged reads were not kept (no error budget); endogenous reads from runs.tsv
                nendo = big(int(e["endo_reads"])) if e else endo_runs.get(ds, "")
                rows.append("%s & %s & %s & %s (%.2f\\%%) & %s & %s & %s & %s \\\\" % (
                    gname(g), dv, dm, big(x + y), 100 * (x + y) / tot, nendo,
                    e["per_read_divergence"] if e else "", e["per_read_damage"] if e else "",
                    e["per_read_sequencing"] if e else ""))
    with open(os.path.join(a.out, "tab_datasets.tex"), "w") as o:
        o.write("\\begin{longtable}{lllrrrrr}\n\\caption{The %d datasets. Each dataset has 10 million molecules (2,000,000 endogenous, 8,000,000 bacterial). Merged: reads produced by leeHom (percentage of the molecules). Endogenous: merged endogenous reads, the denominator of the accuracy. The last three columns are the mean number of differences to the reference per endogenous merged read caused by divergence (seq-gen), damage (deamSim) and sequencing errors remaining after merging (ART and leeHom), computed from the simulation truth for GRCh38 and yeast (the merged reads of the giant sequoia and T2T-CHM13 were not kept, so that these columns are empty for these genomes, whose endogenous reads are counted from the evaluation).}\\label{tab:datasets}\\\\\n\\toprule\nGenome & Div. & Damage & Merged & Endogenous & Div./read & Damage/read & Errors/read \\\\\n\\midrule\\endfirsthead\n\\toprule\nGenome & Div. & Damage & Merged & Endogenous & Div./read & Damage/read & Errors/read \\\\\n\\midrule\\endhead\n" % len(rows))
        o.write("\n".join(rows) + "\n\\bottomrule\n\\end{longtable}\n")

    # S2 bacteria
    names = {}
    for line in open(os.path.join(BACT, "Microbial_ID.log")):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and not line.startswith("#"):
            names[f[2]] = f[0].replace("s__", "").replace("_", " ")
    lst = [l.split() for l in open(os.path.join(a.paper, "sim", "bact", "list")) if l.strip()]
    cnt = {l.split()[0]: l.split()[1] for l in open(os.path.join(a.paper, "sim", "bact", "counts.tsv"))}
    out = []
    for f, w in lst:
        acc = f.replace("_genomic.fna", "")
        size = gc = 0
        for line in open(os.path.join(BACT, "fasta", f + ".fai")):
            size += int(line.split("\t")[1])
        sp = names.get(acc, acc)
        out.append("\\textit{%s} & %s & %.2f & %.4f & %s \\\\" % (tex(sp), tex(acc.split("_")[0] + "_" + acc.split("_")[1]),
                                                               size / 1e6, float(w), big(int(cnt.get(f, 0)))))
    with open(os.path.join(a.out, "tab_bact.tex"), "w") as o:
        o.write("\\begin{table}[H]\\centering\\small\n\\caption{Bacterial community: the 18 bacterial genomes of the metaBIT profile of Kostenki~14 \\citep{SeguinOrlando2014,Louvel2016} distributed with gargammel, with their weights renormalized after removing the 9 viral entries. Names are those of the profile; several have since been renamed (e.g., \\textit{Propionibacterium acnes} is now \\textit{Cutibacterium acnes}). Molecules: bacterial molecules drawn from each genome (identical in every dataset).}\\label{tab:bact}\n")
        o.write("\\begin{tabular}{llrrr}\n\\toprule\nSpecies (metaBIT) & Assembly & Size (Mb) & Weight & Molecules \\\\\n\\midrule\n" + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")

    # S3 mutations
    out = []
    for g in GEN:
        p = os.path.join(a.paper, "mut", g, "%s.stats.tsv" % g)
        if not os.path.exists(p):
            continue
        for r in csv.DictReader(open(p), delimiter="\t"):
            out.append("%s & %s & %s & %s & %.3g & %.3f & %.2f & %.3f \\\\" % (
                gname(g), r["level"], r["d_expected"], big(int(r["substitutions"])), float(r["d_realised"]), float(r["ts_tv"]),
                float(r["tstv_param"]), float(r["fC"]) + float(r["fG"])))
    with open(os.path.join(a.out, "tab_mut.tex"), "w") as o:
        o.write("\\begin{table}[H]\\centering\\small\n\\caption{Substitutions simulated with seq-gen (HKY85). Expected: branch length (substitutions per site); realized: substitutions divided by the number of A, C, G and T of the reference; Ts/Tv: realized ratio of transitions to transversions; \\texttt{-t}: value given to seq-gen; GC: GC content of the reference, used with the other base frequencies as the equilibrium frequencies.}\\label{tab:mut}\n")
        o.write("\\begin{tabular}{llrrrrrr}\n\\toprule\nGenome & Level & Expected & Substitutions & Realized & Ts/Tv & \\texttt{-t} & GC \\\\\n\\midrule\n" + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")

    # S4 damage
    out = []
    for lv, smp, ref in (("low", "Ust_Ishim", "Fu2014"), ("medium", "cth842", "Yaka2021"), ("high", "ATP2", "Gunther2015")):
        v = {}
        for end in ("5p", "3p"):
            rr = list(csv.DictReader(open(os.path.join(EX, "%s.%s.prof" % (smp, end))), delimiter="\t"))
            for k in ("C>T", "G>A"):
                v[(end, k)] = [float(r[k]) for r in rr]
        out.append("%s & %s \\citep{%s} & %.3f & %.3f & %.3f & %.3f & %.3f \\\\" % (
            lv, tex(smp.replace("_", "'-")), ref, v[("5p", "C>T")][0], sum(v[("5p", "C>T")][10:20]) / 10,
            v[("3p", "G>A")][0], v[("3p", "C>T")][0], sum(v[("3p", "G>A")][10:20]) / 10))
    with open(os.path.join(a.out, "tab_damage.tex"), "w") as o:
        o.write("\\begin{table}[H]\\centering\\small\n\\caption{Damage profiles used with deamSim (\\texttt{-profile}), distributed with gargammel. 5' C$\\to$T: frequency at the first base and mean over positions 11 to 20 from the 5' end; 3' G$\\to$A and 3' C$\\to$T: frequency at the last base; the last column is the mean G$\\to$A over positions 11 to 20 from the 3' end.}\\label{tab:damage}\n")
        o.write("\\begin{tabular}{llrrrrr}\n\\toprule\nLevel & Sample & 5' C$\\to$T (1) & 5' C$\\to$T (11-20) & 3' G$\\to$A (1) & 3' C$\\to$T (1) & 3' G$\\to$A (11-20) \\\\\n\\midrule\n" + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")

    # S5 index
    out = []
    for g in GEN:
        for t in ("bwa", "bowtie2", "brewery"):
            d = os.path.join(a.paper, "idx", g, t)
            tf = os.path.join(d, "index.time")
            if not os.path.exists(tf) or os.path.getsize(tf) == 0:
                continue
            ti = parse_time(tf)
            size = sum(os.path.getsize(f) for f in glob.glob(os.path.join(d, "ref.*"))
                       if not os.path.islink(f) and not f.endswith(".fai"))
            # NA: index files not on this machine (BreWeRY index of the giant sequoia, built on the desktop)
            out.append("%s & %s & %s & %s & %.1f & %s \\\\" % (gname(g), t, hms(ti["wall"]), hms(ti["user"] + ti["sys"]), ti["rss"],
                                                          "%.2f" % (size / 1e9) if size else "NA"))
        tf = os.path.join(a.paper, "runs", g, "index", "strobealign_index", "time.map")
        if os.path.exists(tf) and "terminated by signal" not in open(tf).read():
            ti = parse_time(tf)
            out.append("%s & strobealign (in memory) & %s & %s & %.1f & 0 \\\\" % (gname(g), hms(ti["wall"]), hms(ti["user"] + ti["sys"]), ti["rss"]))
    with open(os.path.join(a.out, "tab_index.tex"), "w") as o:
        o.write("\\begin{table}[H]\\centering\\small\n\\caption{Index construction. bwa and BreWeRY build their indexes with one thread, Bowtie2 with the number of threads given in Supplementary Section S3; strobealign builds its index in memory at every run, measured by aligning a single read with the threads of the alignment runs (six on the virtual machine, 16 on the desktop computer), with \\texttt{-k 17 -s 15} except on the giant sequoia (release settings, Supplementary Section S3). The GRCh38 and yeast indexes and the bwa and Bowtie2 indexes of the giant sequoia and T2T-CHM13 were built on the virtual machine, and the BreWeRY indexes of these two genomes, and the indexing cost of strobealign on them, on the desktop computer that aligned them (Supplementary Section S3). Memory: peak resident memory (GB); size: files on disk (GB), excluding the FASTA file (NA: the files were not copied from the computer that built them).}\\label{tab:index}\n")
        o.write("\\begin{tabular}{llrrrr}\n\\toprule\nGenome & Aligner & Wall & CPU & Memory & Size \\\\\n\\midrule\n" + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")

    # S6 runs
    R = [r for r in csv.DictReader(open(os.path.join(a.results, "runs.tsv")), delimiter="\t")
         if C.keep(r["genome"], r["method"]) and r["method"] in MLAB]
    C.warn_old_binary(R, "13_tables.py")
    old = {(r["genome"], r["dataset"], r["method"]) for r in C.old_binary_runs(R)}
    R.sort(key=lambda r: (GEN.index(r["genome"]), LV.index(r["divergence"]), LV.index(r["damage"]), MORDER.index(r["method"]) if r["method"] in MORDER else 99))
    out = []
    prev = None
    for r in R:
        key = (r["genome"], r["divergence"], r["damage"])
        if prev and key != prev:
            out.append("\\midrule")
        prev = key
        en = int(r["endo_n"])
        bn = int(r["bact_n"])
        cpu = float(r["cpu_map_s"])
        out.append("%s & %s & %s & %s & %s & %s & %.1f & %.2f & %d & %d & %.2f & %d & %d \\\\" % (
            gname(r["genome"]), r["divergence"], r["damage"],
            MLAB[r["method"]] + (DAGGER if (r["genome"], r["dataset"], r["method"]) in old else ""),
            "%.0f" % cpu if not math.isnan(cpu) else "", "%.0f" % float(r["wall_map_s"]) if not math.isnan(float(r["wall_map_s"])) else "",
            float(r["rss_mb"]) / 1024, 100 * int(r["endo_correct_q25"]) / en, int(r["endo_wrong_q25"]), int(r["bact_mapped_q25"]),
            100 * int(r["endo_correct_q30"]) / en, int(r["endo_wrong_q30"]), int(r["bact_mapped_q30"])))
    with open(os.path.join(a.out, "tab_runs.tex"), "w") as o:
        o.write("{\\scriptsize\n\\begin{longtable}{lllp{2.6cm}rrrrrrrrr}\n\\caption{Every run. CPU: user plus system time (s); wall: wallclock time (s); six threads on the virtual machine, 16 threads on the desktop computer for the giant sequoia and T2T-CHM13; strobealign-HRY with \\texttt{-k 17 -s 15}, except on the giant sequoia (release settings); strobealign times exclude the in-memory indexing; Mem: peak memory (GB). Correct: endogenous reads placed correctly (\\%% of the endogenous merged reads); wrong: endogenous reads placed elsewhere; bact.: bacterial reads aligned (from 8,000,000 bacterial molecules); at MAPQ $\\geq$ 25 and $\\geq$ 30.%s}\\label{tab:runs}\\\\\n\\toprule\nGenome & Div. & Dmg & Method & CPU & Wall & Mem & Corr.25 & Wr.25 & Bact.25 & Corr.30 & Wr.30 & Bact.30 \\\\\n\\midrule\\endfirsthead\n\\toprule\nGenome & Div. & Dmg & Method & CPU & Wall & Mem & Corr.25 & Wr.25 & Bact.25 & Corr.30 & Wr.30 & Bact.30 \\\\\n\\midrule\\endhead\n" % (OLD_NOTE if old else ""))
        o.write("\n".join(out) + "\n\\bottomrule\n\\end{longtable}\n}\n")

    # S7 the damage model estimated by BreWeRY by default (brewery) vs the true damage of the molecules
    const = {(r["genome"], r["dataset"]): r for r in R if r["method"] == "brewery_autoconst" and r["est_damage"]}
    out = []
    for r in R:
        if r["method"] != "brewery" or not r["est_damage"]:
            continue
        t = true_damage(a.paper, r["genome"], r["dataset"], r["divergence"])
        e, dc, fl = float(r["est_damage"]), float(r["est_decay"]), float(r["est_floor"])
        k = const.get((r["genome"], r["dataset"]))
        flag = "" if r["est_status"] == "converged" else "$^*$"
        out.append("%s & %s & %s & %.4f & %.4f%s & %.4f & %.4f & %.4f & %.4f & %.4f & %s \\\\" % (
            gname(r["genome"]), r["divergence"], r["damage"], t["end"], e, flag, t["interior"], fl, dc, t["mean"],
            t["model_mean"](e, dc, fl), k["est_damage"] if k else ""))
    if not out:
        out = ["\\multicolumn{11}{l}{No estimate yet: no \\texttt{brewery} run of the paper's binary (%s).} \\\\" % C.PAPER_BINARY]
    with open(os.path.join(a.out, "tab_delta.tex"), "w") as o:
        o.write("\\begin{table}[H]\\centering\\footnotesize\n\\caption{Damage model estimated from the reads by BreWeRY with its default settings (\\texttt{brewery} runs; \\texttt{--damage}, \\texttt{--damage-decay} and \\texttt{--damage-floor} of the positional model $\\delta(x) = f + (e - f)(1 - \\lambda)^x$, read from its log) and true damage of the endogenous molecules of each dataset (simulation truth, in molecule orientation): rate at the terminal base (C$\\to$T at the 5' base and G$\\to$A at the 3' base, divided by the C and G sites there), interior rate (damage events at 10 or more bases from both ends divided by the C and G sites there) and mean rate (damage events divided by C and G sites, all positions). Model mean: the mean of the estimated $\\delta(x)$ over the same C and G sites (C at its distance from the 5' end, G from the 3' end). Last column: the constant rate estimated by \\texttt{--damage auto-const}. $^*$: the estimate did not converge (or fell back to the provisional model).}\\label{tab:delta}\n")
        o.write("\\begin{tabular}{lllrrrrrrrr}\n\\toprule\n & & & \\multicolumn{2}{c}{Terminal} & \\multicolumn{2}{c}{Interior} & & \\multicolumn{2}{c}{Mean} & Const. \\\\\n"
                "Genome & Div. & Damage & true & $\\hat e$ & true & $\\hat f$ & $\\hat\\lambda$ & true & model & $\\hat\\delta$ \\\\\n\\midrule\n"
                + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    # S lost reads
    lp = os.path.join(a.results, "lost_reads.tsv")
    if os.path.exists(lp):
        out = []
        any_old = False
        L = [r for r in csv.DictReader(open(lp), delimiter="\t") if C.keep(r["genome"])]
        for r in L:
            m = re.match(r"(\w+?)_div(\w+)_dmg(\w+)$", r["dataset"])
            is_old = r.get("brewery_binary", "") != C.PAPER_BINARY
            any_old = any_old or is_old
            out.append("%s & %s & %s & %s & %s & %s & %s & %s \\\\" % (
                gname(m.group(1)), m.group(2), m.group(3) + (DAGGER if is_old else ""), big(int(r["gained"])),
                big(int(r["gained_damage_only"])), big(int(r["gained_over_budget"])), big(int(r["gained_within"])),
                big(int(r["lost"]))))
        C.warn_old_binary([{"genome": r["genome"], "dataset": r["dataset"], "method": "brewery",
                            "brewery_binary": r.get("brewery_binary", "")} for r in L], "13_tables.py, tab_lost")
        with open(os.path.join(a.out, "tab_lost.tex"), "w") as o:
            o.write("\\begin{table}[H]\\centering\\small\n\\caption{Endogenous reads placed correctly (mapping quality of at least 25) by BreWeRY (default settings: damage model estimated from the reads) but not by \\texttt{bwa aln -n 0.01 -o 2 -l 16500} (gained), and the reverse (lost). Gained reads are classified with the simulation truth and the maximum number of differences $D(L)$ allowed by \\texttt{bwa aln} for a read of length $L$: damage only, divergence and sequencing errors fit within $D(L)$ but the damage events push the read over it; over budget, divergence and sequencing errors alone exceed $D(L)$; within, all differences fit within $D(L)$ (these reads were missed by \\texttt{bwa aln} for other reasons, mostly a lower mapping quality). Script \\texttt{14\\_lost\\_reads.py}.%s}\\label{tab:lost}\n" % (OLD_NOTE if any_old else ""))
            o.write("\\begin{tabular}{lllrrrrr}\n\\toprule\nGenome & Div. & Damage & Gained & Damage only & Over budget & Within & Lost \\\\\n\\midrule\n" + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    print("tables written to", os.path.abspath(a.out))


if __name__ == "__main__":
    main()

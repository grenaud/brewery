#!/usr/bin/env python3
"""12_numbers.py -- writes paper/numbers.tex: every number quoted in the text, computed from the results.

    python3 -I 12_numbers.py [--paper DIR] [--results ../results] [--out ../paper/numbers.tex]

Macros: damage profile statistics, merged-read fractions, error budget, accuracy and speed summaries
(per method and genome, at MAPQ >= 25 and 30), the estimated damage model, index costs.
Genomes: config.sh GENOMES (paperlib.py; hg38 = 'Hgthreeeight' in macro names, T2T-CHM13 = 'Human');
'All' macros pool the genomes of GENOMES. Methods: paperlib.METHODS ('Brewery' = BreWeRY's default, the
damage model estimated from the reads; 'BreweryFixed' = the fixed model --damage 0.3); the old run
directories brewery_auto, brewery_fast and brewery_floor002 are ignored.
Estimated damage model: EstDamage / EstDecay / EstFloor {Min,Max}[genome] over the brewery runs, and
EstDamage<dataset> etc. per dataset; DeltaHatMin / DeltaHatMax: the constant rate estimated by
--damage auto-const (brewery_autoconst).
Correct/NCorrect/Wrong/Bact<genome><method>Q<Zero|One|Twofive|Threezero>: genome totals at MAPQ >= 0, 1, 25, 30
(MAPQ >= 1 for strobealign-HRY, whose mapping qualities are on another scale). StrobeKs...: strobealign-HRY with
-k 17 -s 15 against its release settings (results/strobe_ks_compare.tsv of 38_strobe_ks_compare.py).
Also: per genome and damage or divergence level and per dataset, wrong per 10,000 endogenous reads
(WrongPerTenK), reads placed correctly at MAPQ >= 25 minus those of bwa aln aDNA (NCorrectGain) and CPU time
relative to bwa aln aDNA (CpuRel; CpuRelMin/Max<genome><method> over the datasets); damage fidelity (Rmse,
DiffFivePrime, DiffThreePrime, results/damage_fidelity.tsv); single-thread runs (...SingleThread...,
results/single_thread.tsv); the empirical teeth (NMapped, Cpu, CpuRel, Wall, WallHm, CtFirst, CtInterior,
EstDamage... with Emp<tooth> in the name, from runs/hg38/emp_*/<method>).
"""
import argparse
import csv
import glob
import importlib.util
import math
import os
import re
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)
_spec = importlib.util.spec_from_file_location("summ", os.path.join(HERE, "06_summarize.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)  # parse_time (GNU time logs)
EX = "/home/gabriel/Software/gargammel/examples_damage_inserts"
GEN = C.GENOMES
LV = ["low", "mid", "high"]


def cname(s):
    """LaTeX macro names may only contain letters."""
    rep = {"0": "Zero", "1": "One", "2": "Two", "3": "Three", "4": "Four", "5": "Five", "6": "Six", "7": "Seven",
           "8": "Eight", "9": "Nine"}
    s = "".join(rep.get(c, c) for c in s)
    return re.sub(r"[^A-Za-z]", "", s.title().replace("_", ""))


def pct(x, nd=1):
    return ("%." + str(nd) + "f") % (100 * x) + "\\%"


def big(n):
    return "{:,}".format(int(round(n)))


def read_emp(d, paper):
    """One empirical run (runs/<genome>/emp_<tooth>/<method>): reads mapped per MAPQ threshold and the C->T
    frequency at the first base and in the interior (emp.txt of 20_empirical_stats.py), and CPU and wall time
    summed over time.* (strobealign: its indexing removed as in 06_summarize.py)."""
    e = {"mapped": {}}
    sec = None
    for line in open(os.path.join(d, "emp.txt")):
        f = line.rstrip("\n").split("\t")
        if f[0] in ("MAPQ>=", "pos"):
            sec = f[0]
        elif len(f) < 2:
            sec = None
        elif sec == "MAPQ>=":
            e["mapped"][int(f[0])] = int(f[1])
        elif sec == "pos" and f[0] == "0":
            e["ct_first"] = float("nan") if f[1] == "NA" else float(f[1])
        elif sec == "pos" and f[0] == "interior":
            e["ct_int"] = float("nan") if f[1] == "NA" else float(f[1])
    cpu = wall = 0.0
    for tf in glob.glob(os.path.join(d, "time.*")):
        t = S.parse_time(tf)
        cpu += t.get("user", 0) + t.get("sys", 0)
        wall += t.get("wall", 0)
    if os.path.basename(d).startswith("strobealign"):
        ml = os.path.join(d, "map.log")
        if os.path.exists(ml):
            for line in open(ml):
                mm = re.match(r"(Time reading reference|Total time indexing): ([0-9.]+) s", line.strip())
                if mm:
                    wall -= float(mm.group(2))
        g = os.path.basename(os.path.dirname(os.path.dirname(d)))
        it = os.path.join(paper, "runs", g, "index", "strobealign_index", "time.map")
        if os.path.exists(it):
            ti = S.parse_time(it)
            cpu -= ti.get("user", 0) + ti.get("sys", 0)
        else:
            cpu = float("nan")
    e["cpu"], e["wall"] = cpu, wall
    return e


def sig_pct(x, nd=2):
    """A fraction as a percentage with nd significant digits (0.000045 -> 0.0045\\%)."""
    if x == 0:
        return "0\\%"
    p = 100 * x
    dec = max(0, nd - 1 - int(math.floor(math.log10(abs(p)))))
    return ("%." + str(dec) + "f") % p + "\\%"


TOOTH = {"V7T": "EmpVSevenT", "H4T": "EmpHFourT", "H6T": "EmpHSixT"}
QBIN = {"0-0": "Zero", "1-9": "OneNine", "10-19": "TenNineteen", "20-24": "TwentyTwentyfour",
        "25-29": "TwentyfiveTwentynine", "30-36": "ThirtyThirtysix", "37-60": "Thirtyseven"}


def bias_gc_macros(res, M):
    """Macros of the bias checks (34_bias_checks.py: bias_mapq_calibration.tsv, bias_reference.tsv,
    bias_teeth_chromosomes.tsv) and of the GC analyses (33_gc_bias.py: gc_reads.tsv, gc_coverage.tsv;
    35_gc_sim.py: gc_sim.tsv).
    MapqObsErr / MapqClaimErr <method><bin>: observed fraction of wrong endogenous reads and the error claimed by
    the MAPQ (mean of 10^(-q/10)), simulated GRCh38, 9 datasets; MapqN, MapqWrong: reads and wrong reads of the bin;
    MapqNTwentyfiveThirtysix<method>: reads with a MAPQ between 25 and 36.
    RefBiasFrac / RefBiasRel <method><Zero|One|Two|Threeplus>: fraction placed correctly at MAPQ >= 25 by number of
    divergence substitutions in the molecule, and relative to none; RefBiasN<bin>: endogenous reads of the bin.
    Rx / Ry / ChrMFrac / RevFrac <tooth><method> (Mittnik et al. 2016 Rx; Skoglund et al. 2013 Ry; MAPQ >= 25);
    RxMin/RxMax/RyMin/RyMax (all teeth and methods) and per tooth; RevFracMin/RevFracMax.
    GcMeanQTwofive / GcMeanUnmapped <tooth><method>: mean GC of the reads (percent); GcMean/GcN BreweryOnly,
    BwaOnly, Both <tooth>: reads at MAPQ >= 25 by one of BreWeRY and bwa aln aDNA only, or both.
    GcCovLow / GcCovHigh <tooth><method>: coverage of the 10 kb windows with GC < 35% / >= 55%, relative to the mean
    window (window-weighted).
    GcSim (medium divergence GRCh38, per damage level): GcSimCorrectLowgc / Highgc <dmg><method>: placed correctly at
    MAPQ >= 25, reads with GC < 40% / >= 50%; GcSimGainLowgc / Highgc <dmg>: BreWeRY minus bwa aln aDNA (percentage
    points); GcSimBactN <dmg><method>: bacterial reads at MAPQ >= 25; GcSimBactFracHighgc <dmg><method>: their
    fraction with GC >= 50%; GcSimBactAllFracHighgc <dmg>: that of all bacterial reads; GcSimBactRateLowgc / Highgc
    <dmg><method>: bacterial reads aligned per 10,000 bacterial reads with GC < 50% / >= 50%."""
    p = os.path.join(res, "bias_mapq_calibration.tsv")
    if os.path.exists(p):
        n2536 = defaultdict(int)
        for r in csv.DictReader(open(p), delimiter="\t"):
            k = cname(r["method"]) + QBIN[r["mapq_bin"]]
            M["MapqObsErr" + k] = sig_pct(float(r["observed_error"]))
            M["MapqClaimErr" + k] = sig_pct(float(r["claimed_error"]))
            M["MapqN" + k] = big(int(r["mapped"]))
            M["MapqWrong" + k] = big(int(r["wrong"]))
            if r["mapq_bin"] in ("25-29", "30-36"):
                n2536[r["method"]] += int(r["mapped"])
            else:
                n2536[r["method"]] += 0
        for m, n in n2536.items():
            M["MapqNTwentyfiveThirtysix" + cname(m)] = big(n)
    p = os.path.join(res, "bias_reference.tsv")
    if os.path.exists(p):
        bn = {"0": "Zero", "1": "One", "2": "Two", "3+": "Threeplus"}
        for r in csv.DictReader(open(p), delimiter="\t"):
            k = cname(r["method"]) + bn[r["divergence_subs"]]
            M["RefBiasFrac" + k] = pct(float(r["fraction_correct_q25"]))
            M["RefBiasRel" + k] = "%.2f" % float(r["relative_to_0"])
            M["RefBiasN" + bn[r["divergence_subs"]]] = big(int(r["endo_n"]))
    p = os.path.join(res, "bias_teeth_chromosomes.tsv")
    if os.path.exists(p):
        R = list(csv.DictReader(open(p), delimiter="\t"))
        for r in R:
            k = TOOTH[r["tooth"]] + cname(r["method"])
            M["Rx" + k] = "%.2f" % float(r["Rx"])
            M["Ry" + k] = "%.3f" % float(r["Ry"])
            M["ChrMFrac" + k] = sig_pct(float(r["fraction_chrM"]))
            M["RevFrac" + k] = pct(float(r["fraction_reverse"]), 2)
        for t in [None] + list(TOOTH):
            rr = [r for r in R if t is None or r["tooth"] == t]
            sfx = "" if t is None else TOOTH[t]
            for col, nm, f in (("Rx", "Rx", "%.2f"), ("Ry", "Ry", "%.3f")):
                v = [float(r[col]) for r in rr]
                M[nm + "Min" + sfx] = f % min(v)
                M[nm + "Max" + sfx] = f % max(v)
            v = [float(r["fraction_reverse"]) for r in rr]
            M["RevFracMin" + sfx] = pct(min(v), 2)
            M["RevFracMax" + sfx] = pct(max(v), 2)
    p = os.path.join(res, "gc_reads.tsv")
    if os.path.exists(p):
        cls = {"brewery_only": "BreweryOnly", "bwa_adna_only": "BwaOnly", "both": "Both"}
        for r in csv.DictReader(open(p), delimiter="\t"):
            t = TOOTH[r["tooth"]]
            if r["method"] == "brewery_vs_bwa_adna":
                M["GcMean%s%s" % (cls[r["class"]], t)] = "%.1f" % (100 * float(r["mean_gc"]))
                M["GcN%s%s" % (cls[r["class"]], t)] = big(int(r["n"]))
            elif r["class"] == "mapped_q25":
                M["GcMeanQTwofive%s%s" % (t, cname(r["method"]))] = "%.1f" % (100 * float(r["mean_gc"]))
            elif r["class"] == "unmapped":
                M["GcMeanUnmapped%s%s" % (t, cname(r["method"]))] = "%.1f" % (100 * float(r["mean_gc"]))
    p = os.path.join(res, "gc_coverage.tsv")
    if os.path.exists(p):
        acc = defaultdict(lambda: [0.0, 0])
        for r in csv.DictReader(open(p), delimiter="\t"):
            gc, nw = int(r["gc_pct"]), int(r["n_windows"])
            for nm, ok in (("GcCovLow", gc < 35), ("GcCovHigh", gc >= 55)):
                if ok:
                    a_ = acc[(nm, r["tooth"], r["method"])]
                    a_[0] += float(r["norm_coverage"]) * nw
                    a_[1] += nw
        for (nm, t, m), (s, nw) in acc.items():
            if nw:
                M["%s%s%s" % (nm, TOOTH[t], cname(m))] = "%.2f" % (s / nw)
    p = os.path.join(res, "gc_sim.tsv")
    if os.path.exists(p):
        R = list(csv.DictReader(open(p), delimiter="\t"))
        for dm in LV:
            ds = "hg38_divmid_dmg" + dm
            dk = cname("dmg" + dm)
            frac = {}
            for m in set(r["method"] for r in R if r["dataset"] == ds):
                rr = [r for r in R if r["dataset"] == ds and r["method"] == m]
                for nm, sel in (("Lowgc", lambda g: g < 40), ("Highgc", lambda g: g >= 50)):
                    s = [r for r in rr if sel(int(r["gc_pct_from"]))]
                    f = sum(int(r["correct_q25"]) for r in s) / sum(int(r["endo_n"]) for r in s)
                    frac[(m, nm)] = f
                    M["GcSimCorrect%s%s%s" % (nm, dk, cname(m))] = pct(f)
                bq = sum(int(r["bact_q25"]) for r in rr)
                M["GcSimBactN%s%s" % (dk, cname(m))] = big(bq)
                hi = sum(int(r["bact_q25"]) for r in rr if int(r["gc_pct_from"]) >= 50)
                if bq:
                    M["GcSimBactFracHighgc%s%s" % (dk, cname(m))] = pct(hi / bq, 0)
                ball = sum(int(r["bact_n"]) for r in rr)
                bhi = sum(int(r["bact_n"]) for r in rr if int(r["gc_pct_from"]) >= 50)
                M["GcSimBactAllFracHighgc" + dk] = pct(bhi / ball, 0)
                M["GcSimBactRateLowgc%s%s" % (dk, cname(m))] = "%.2f" % (1e4 * (bq - hi) / (ball - bhi))
                M["GcSimBactRateHighgc%s%s" % (dk, cname(m))] = "%.2f" % (1e4 * hi / bhi)
            for nm in ("Lowgc", "Highgc"):
                if ("brewery", nm) in frac and ("bwa_adna", nm) in frac:
                    M["GcSimGain%s%s" % (nm, dk)] = "%.1f" % (100 * (frac[("brewery", nm)] - frac[("bwa_adna", nm)]))


def gc_test_macros(res, M):
    """GcTest<tooth><pair>{Diff,Auc,P}: Mann-Whitney comparison of the GC content of the reads mapped by one aligner only
    (39_gc_tests.py, results/gc_tests.tsv; pairs BreweryOnlyVsBwaOnly, BreweryOnlyVsBoth, BwaOnlyVsBoth); GcTestDiffMin/Max and
    GcTestPExpMax: range of the difference (percentage points) and the largest p as a power of ten (BreWeRY only vs bwa only,
    over the teeth); GcFracBreweryOnly<tooth>: reads mapped by BreWeRY only, in percent of the reads it mapped (MAPQ >= 25)."""
    p = os.path.join(res, "gc_tests.tsv")
    if not os.path.exists(p):
        return
    cls = {"brewery_only": "BreweryOnly", "bwa_adna_only": "BwaOnly", "both": "Both"}
    diffs, pexp = [], []
    for r in csv.DictReader(open(p), delimiter="\t"):
        k = "GcTest%s%sVs%s" % (cname(r["tooth"]), cls[r["set_a"]], cls[r["set_b"]])
        M[k + "Diff"] = "%.1f" % float(r["diff_pp"])
        M[k + "Auc"] = "%.2f" % float(r["auc"])
        pv = float(r["p_mann_whitney"])
        M[k + "P"] = "10^{%d}" % (math.floor(math.log10(pv)) + 1) if pv > 0 else "10^{-300}"   # upper bound: p < 10^{..}
        if r["set_a"] == "brewery_only" and r["set_b"] == "bwa_adna_only":
            diffs.append(float(r["diff_pp"]))
            pexp.append(math.floor(math.log10(pv)) + 1 if pv > 0 else -300)
    if diffs:
        M["GcTestDiffMin"] = "%.1f" % min(diffs)
        M["GcTestDiffMax"] = "%.1f" % max(diffs)
        M["GcTestPExpMax"] = "%d" % max(pexp)
    q = os.path.join(res, "gc_reads.tsv")
    nb = {}
    for r in csv.DictReader(open(q), delimiter="\t"):
        if r["method"] == "brewery_vs_bwa_adna" and r["class"] in ("brewery_only", "both"):
            nb.setdefault(r["tooth"], {})[r["class"]] = int(r["n"])
    for t, v in nb.items():
        if "brewery_only" in v and "both" in v:
            M["GcFracBreweryOnly%s" % cname(t)] = "%.1f\\%%" % (100.0 * v["brewery_only"] / (v["brewery_only"] + v["both"]))


def strobe_ks_macros(res, M):
    """Macros of the comparison of strobealign-HRY (AS > 60) with -k 17 -s 15 and with its release settings
    (38_strobe_ks_compare.py: strobe_ks_compare.tsv; GRCh38, T2T-CHM13 and yeast, nine datasets each):
    StrobeKs<genome><metric><New|Release>, with metric CorrectQZero, CorrectQOne, CorrectQTwofive (percent, two
    decimals), NCorrectQZero/QOne/QTwofive, WrongQTwofive, WrongPerTenKQTwofive, BactQTwofive, BactPerTenKQTwofive,
    CpuRel (CPU time relative to bwa aln aDNA, indexing excluded), Rss (peak memory, GB), IndexRss (GB) and IndexCpu
    (s)."""
    p = os.path.join(res, "strobe_ks_compare.tsv")
    if not os.path.exists(p):
        return
    for r in csv.DictReader(open(p), delimiter="\t"):
        k = "StrobeKs%s%%s%s" % (cname(r["genome"]), r["setting"].title())
        n, bn = int(r["endo_n"]), int(r["bact_n"])
        for q in (0, 1, 25):
            c = int(r["correct_q%d" % q])
            M[k % ("CorrectQ" + cname(str(q)))] = pct(c / n, 2)
            M[k % ("NCorrectQ" + cname(str(q)))] = big(c)
        M[k % "WrongQTwofive"] = big(int(r["wrong_q25"]))
        M[k % "WrongPerTenKQTwofive"] = "%.2f" % (1e4 * int(r["wrong_q25"]) / n)
        M[k % "BactQTwofive"] = big(int(r["bact_q25"]))
        M[k % "BactPerTenKQTwofive"] = "%.2f" % (1e4 * int(r["bact_q25"]) / bn)
        M[k % "CpuRel"] = "%.2f" % float(r["cpu_rel_bwa_adna"])
        M[k % "Rss"] = "%.1f" % float(r["peak_rss_gb"])
        M[k % "IndexRss"] = "%.1f" % float(r["index_rss_gb"])
        M[k % "IndexCpu"] = big(float(r["index_cpu_s"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "numbers.tex"))
    a = ap.parse_args()
    M = {}
    # damage profiles
    for lv, smp in (("Low", "Ust_Ishim"), ("Mid", "cth842"), ("High", "ATP2")):
        rows = list(csv.DictReader(open(os.path.join(EX, "%s.5p.prof" % smp)), delimiter="\t"))
        ct = [float(r["C>T"]) for r in rows]
        M["Dmg%sFirst" % lv] = "%.3f" % ct[0]
        M["Dmg%sInt" % lv] = "%.3f" % (sum(ct[10:20]) / 10)
    # merged fractions (leeHom log: "Total N; Merged (trimming) a; Merged (overlap) b; ...")
    fr = []
    for lg in glob.glob(os.path.join(a.paper, "sim", "*", "*_div*_dmg*", "leeHom.log")):
        if not C.keep(lg.split(os.sep)[-3]):
            continue
        t = open(lg).read()
        m = re.search(r"Total (\d+); Merged \(trimming\) (\d+); Merged \(overlap\) (\d+)", t)
        if m:
            tot, x, y = map(int, m.groups())
            fr.append((x + y) / tot)
    if fr:
        M["MergedMin"] = pct(min(fr))
        M["MergedMax"] = pct(max(fr))
        M["NDatasets"] = str(len(fr))
    # error budget
    eb = os.path.join(a.results, "error_budget.tsv")
    if os.path.exists(eb):
        E = [e for e in csv.DictReader(open(eb), delimiter="\t") if C.keep(e["genome"])]
        for lv, key in (("Low", "low"), ("Mid", "mid"), ("High", "high")):
            v = [float(e["per_read_damage"]) for e in E if e["damage"] == key]
            r = [float(e["rate_damage"]) for e in E if e["damage"] == key]
            if v:
                M["Dmg%sPerRead" % lv] = "%.2f" % (sum(v) / len(v))
                M["Dmg%sRate" % lv] = pct(sum(r) / len(r), 2)
            # the same per genome (Dmg<level>PerRead<genome>), for comparisons with that genome's divergence
            for g in GEN:
                v = [float(e["per_read_damage"]) for e in E if e["damage"] == key and e["genome"] == g]
                r = [float(e["rate_damage"]) for e in E if e["damage"] == key and e["genome"] == g]
                if v:
                    M["Dmg%sPerRead%s" % (lv, cname(g))] = "%.2f" % (sum(v) / len(v))
                    M["Dmg%sRate%s" % (lv, cname(g))] = pct(sum(r) / len(r), 2)
        s = [float(e["rate_sequencing"]) for e in E]
        sr = [float(e["per_read_sequencing"]) for e in E]
        if s:
            M["SeqErrRate"] = pct(sum(s) / len(s), 3)
            M["SeqErrPerRead"] = "%.3f" % (sum(sr) / len(sr))
        for g in GEN:
            for dv in LV:
                v = [float(e["per_read_divergence"]) for e in E if e["genome"] == g and e["divergence"] == dv]
                if v:
                    M["Div%s%sPerRead" % (cname(g), cname(dv))] = "%.3f" % (sum(v) / len(v))
        # damage relative to divergence and to sequencing errors, per dataset, for the medium and
        # high damage profiles (the low profile comes from a UDG-treated library)
        for g in GEN:
            dd = [float(e["per_read_damage"]) / float(e["per_read_divergence"]) for e in E
                  if e["genome"] == g and e["damage"] in ("mid", "high") and float(e["per_read_divergence"]) > 0]
            if dd:
                M["DmgOverDiv%sMin" % cname(g)] = "%.0f" % min(dd) if min(dd) >= 1.5 else "%.1f" % min(dd)
                M["DmgOverDiv%sMax" % cname(g)] = "%.0f" % max(dd)
        ds = [float(e["per_read_damage"]) / float(e["per_read_sequencing"]) for e in E
              if e["damage"] in ("mid", "high") and float(e["per_read_sequencing"]) > 0]
        if ds:
            M["DmgOverSeqMin"] = "%.0f" % min(ds)
            M["DmgOverSeqMax"] = "%.0f" % max(ds)
        for g in GEN:
            ds = [float(e["per_read_damage"]) / float(e["per_read_sequencing"]) for e in E
                  if e["genome"] == g and e["damage"] in ("mid", "high") and float(e["per_read_sequencing"]) > 0]
            if ds:
                M["DmgOverSeq%sMin" % cname(g)] = "%.0f" % min(ds)
                M["DmgOverSeq%sMax" % cname(g)] = "%.0f" % max(ds)
    # runs
    rp = os.path.join(a.results, "runs.tsv")
    if os.path.exists(rp):
        R = [r for r in csv.DictReader(open(rp), delimiter="\t") if C.keep(r["genome"], r["method"])]
        C.warn_old_binary(R, "12_numbers.py")
        by = defaultdict(list)
        for r in R:
            by[(r["genome"], r["method"])].append(r)
            by[("all", r["method"])].append(r)
        for (g, m), rows in by.items():
            # q 1: strobealign's mapping qualities are on another scale than those of bwa (Supplementary Section S4)
            for q in (0, 1, 25, 30):
                c = sum(int(r["endo_correct_q%d" % q]) for r in rows)
                n = sum(int(r["endo_n"]) for r in rows)
                w = sum(int(r["endo_wrong_q%d" % q]) for r in rows)
                b = sum(int(r["bact_mapped_q%d" % q]) for r in rows)
                bn = sum(int(r["bact_n"]) for r in rows)
                k = "%s%sQ%s" % (cname(g), cname(m), cname(str(q)))
                M["Correct" + k] = pct(c / n)
                M["NCorrect" + k] = big(c)
                M["Wrong" + k] = big(w)
                M["Bact" + k] = big(b)
                M["BactPerTenK" + k] = "%.1f" % (1e4 * b / bn)
            cpu = sum(float(r["cpu_map_s"]) for r in rows if not math.isnan(float(r["cpu_map_s"])))
            wall = sum(float(r["wall_map_s"]) for r in rows if not math.isnan(float(r["wall_map_s"])))
            M["Cpu%s%s" % (cname(g), cname(m))] = big(cpu)
            M["Wall%s%s" % (cname(g), cname(m))] = big(wall)
            M["Rss%s%s" % (cname(g), cname(m))] = "%.1f" % (max(float(r["rss_mb"]) for r in rows) / 1024)
            # relative to bwa aln (aDNA) on the same datasets (a method may not have run on every dataset yet)
            ref = {(r["genome"], r["dataset"]): r for r in by.get((g, "bwa_adna"), [])}
            pairs = [(r, ref[(r["genome"], r["dataset"])]) for r in rows if (r["genome"], r["dataset"]) in ref
                     and not math.isnan(float(r["cpu_map_s"]))]
            if pairs:
                cr = sum(float(b["cpu_map_s"]) for _, b in pairs)
                wr = sum(float(b["wall_map_s"]) for _, b in pairs)
                if cr > 0 and wr > 0:
                    M["CpuRel%s%s" % (cname(g), cname(m))] = "%.2f" % (sum(float(r["cpu_map_s"]) for r, _ in pairs) / cr)
                    M["WallRel%s%s" % (cname(g), cname(m))] = "%.2f" % (sum(float(r["wall_map_s"]) for r, _ in pairs) / wr)
        # per genome and damage level (summed over the three divergence levels)
        byd = defaultdict(list)
        for r in R:
            byd[(r["genome"], r["damage"], r["method"])].append(r)
        for (g, dm, m), rows in byd.items():
            n = sum(int(r["endo_n"]) for r in rows)
            bn = sum(int(r["bact_n"]) for r in rows)
            for q in (0, 1, 25, 30):
                k = "%s%s%sQ%s" % (cname(g), cname("dmg" + dm), cname(m), cname(str(q)))
                M["Correct" + k] = pct(sum(int(r["endo_correct_q%d" % q]) for r in rows) / n)
                M["BactPerTenK" + k] = "%.1f" % (1e4 * sum(int(r["bact_mapped_q%d" % q]) for r in rows) / bn)
                M["Bact" + k] = big(sum(int(r["bact_mapped_q%d" % q]) for r in rows))
                M["Wrong" + k] = big(sum(int(r["endo_wrong_q%d" % q]) for r in rows))
        # wrong endogenous reads per 10,000 endogenous reads (as in Figure 1c), per genome
        for (g, m), rows in by.items():
            n = sum(int(r["endo_n"]) for r in rows)
            for q in (25, 30):
                k = "%s%sQ%s" % (cname(g), cname(m), cname(str(q)))
                M["WrongPerTenK" + k] = "%.2f" % (1e4 * sum(int(r["endo_wrong_q%d" % q]) for r in rows) / n)
        # per genome and damage level, and per genome and divergence level (each summed over the three levels
        # of the other): wrong per 10,000, reads placed correctly at q25 minus those of bwa aln (aDNA), and CPU
        # and wall time relative to bwa aln (aDNA) on the same datasets
        ref = {(r["genome"], r["dataset"]): r for r in R if r["method"] == "bwa_adna"}

        def rel(rows, col):
            pairs = [(float(r[col]), float(ref[(r["genome"], r["dataset"])][col])) for r in rows
                     if (r["genome"], r["dataset"]) in ref and not math.isnan(float(r[col]))]
            den = sum(b for _, b in pairs)
            return "%.2f" % (sum(x for x, _ in pairs) / den) if pairs and den > 0 else None

        def rel_raw(rows, col):
            pairs = [(float(r[col]), float(ref[(r["genome"], r["dataset"])][col])) for r in rows
                     if (r["genome"], r["dataset"]) in ref and not math.isnan(float(r[col]))]
            den = sum(b for _, b in pairs)
            return sum(x for x, _ in pairs) / den if pairs and den > 0 else None

        def gain(rows, q=25):
            if not all((r["genome"], r["dataset"]) in ref for r in rows):
                return None
            return sum(int(r["endo_correct_q%d" % q]) - int(ref[(r["genome"], r["dataset"])]["endo_correct_q%d" % q])
                       for r in rows)

        for col_lv in ("damage", "divergence"):
            bylv = defaultdict(list)
            for r in R:
                bylv[(r["genome"], r[col_lv], r["method"])].append(r)
            pre = "dmg" if col_lv == "damage" else "div"
            for (g, lv, m), rows in bylv.items():
                n = sum(int(r["endo_n"]) for r in rows)
                bn = sum(int(r["bact_n"]) for r in rows)
                for q in (25, 30):
                    k = "%s%s%sQ%s" % (cname(g), cname(pre + lv), cname(m), cname(str(q)))
                    M["WrongPerTenK" + k] = "%.2f" % (1e4 * sum(int(r["endo_wrong_q%d" % q]) for r in rows) / n)
                    if col_lv == "divergence":
                        M["Correct" + k] = pct(sum(int(r["endo_correct_q%d" % q]) for r in rows) / n)
                        M["BactPerTenK" + k] = "%.1f" % (1e4 * sum(int(r["bact_mapped_q%d" % q]) for r in rows) / bn)
                k = "%s%s%s" % (cname(g), cname(pre + lv), cname(m))
                d = gain(rows)
                if d is not None and m != "bwa_adna":
                    M["NCorrectGain%sQTwofive" % k] = big(d)
                for col, nm in (("cpu_map_s", "CpuRel"), ("wall_map_s", "WallRel")):
                    v = rel(rows, col)
                    if v is not None:
                        M[nm + k] = v
        for (g, m), rows in by.items():
            d = gain(rows)
            if d is not None and m != "bwa_adna":
                M["NCorrectGain%s%sQTwofive" % (cname(g), cname(m))] = big(d)
                # the same gain in percent of the reads bwa aln (aDNA) places correctly (abstract)
                base = sum(int(ref[(r["genome"], r["dataset"])]["endo_correct_q25"]) for r in rows)
                if base:
                    M["NCorrectGainPct%s%sQTwofive" % (cname(g), cname(m))] = "%.2f\\%%" % (100.0 * d / base)
                # reads placed wrongly at MAPQ >= 25: reduction against bwa aln (aDNA), in percent (abstract)
                wb = sum(int(ref[(r["genome"], r["dataset"])]["endo_wrong_q25"]) for r in rows)
                if wb:
                    M["WrongReductionPct%s%sQTwofive" % (cname(g), cname(m))] = "%.0f\\%%" % (
                        100.0 * (wb - sum(int(r["endo_wrong_q25"]) for r in rows)) / wb)
        # per dataset (correct at q25), for the extremes quoted in the text; and per dataset at q25: reads placed
        # correctly and wrongly, bacterial reads, wrong per 10,000, the gain over bwa aln (aDNA) and the CPU
        # time relative to it (with its range over the datasets of each genome: CpuRelMin/Max<genome><method>)
        for r in R:
            k = "%s%s%s" % (cname(r["dataset"]), cname(r["method"]), "QTwofive")
            M["Correct" + k] = pct(int(r["endo_correct_q25"]) / int(r["endo_n"]))
            M["NCorrect" + k] = big(int(r["endo_correct_q25"]))
            M["Wrong" + k] = big(int(r["endo_wrong_q25"]))
            M["Bact" + k] = big(int(r["bact_mapped_q25"]))
            M["WrongPerTenK" + k] = "%.2f" % (1e4 * int(r["endo_wrong_q25"]) / int(r["endo_n"]))
            d = gain([r])
            if d is not None and r["method"] != "bwa_adna":
                M["NCorrectGain" + k] = big(d)
            v = rel([r], "cpu_map_s")
            if v is not None:
                M["CpuRel%s%s" % (cname(r["dataset"]), cname(r["method"]))] = v
        for (g, m), rows in by.items():
            if g == "all":
                continue
            v = [float(x) for x in (rel([r], "cpu_map_s") for r in rows) if x is not None]
            if v:
                M["CpuRelMin%s%s" % (cname(g), cname(m))] = "%.2f" % min(v)
                M["CpuRelMax%s%s" % (cname(g), cname(m))] = "%.2f" % max(v)
                # as speed-ups (abstract: "X to Y times faster"), from the unrounded per-dataset ratios
                raw = [sum(float(r["cpu_map_s"]) for r in [x]) / float(ref[(x["genome"], x["dataset"])]["cpu_map_s"])
                       for x in rows if (x["genome"], x["dataset"]) in ref and float(ref[(x["genome"], x["dataset"])]["cpu_map_s"]) > 0]
                if raw and min(raw) > 0:
                    M["SpeedupMin%s%s" % (cname(g), cname(m))] = "%.1f" % (1.0 / max(raw))
                    M["SpeedupMax%s%s" % (cname(g), cname(m))] = "%.1f" % (1.0 / min(raw))
                    # overall speed-up (total CPU of bwa aln (aDNA) over that of the method), in words-friendly form
                    tot = rel(rows, "cpu_map_s")
                    if tot is not None and float(tot) > 0:
                        M["Speedup%s%s" % (cname(g), cname(m))] = "%.0f" % (1.0 / float(rel_raw(rows, "cpu_map_s")))
        # damage model estimated by BreWeRY's default run (brewery) and constant rate of --damage auto-const
        est = [r for r in R if r["method"] == "brewery" and r["est_damage"] and r["est_model"] == "positional"]
        for g in GEN + ["all"]:
            rr = [r for r in est if g == "all" or r["genome"] == g]
            if not rr:
                continue
            sfx = "" if g == "all" else cname(g)
            for col, nm in (("est_damage", "EstDamage"), ("est_decay", "EstDecay"), ("est_floor", "EstFloor")):
                v = [float(r[col]) for r in rr]
                M["%sMin%s" % (nm, sfx)] = "%.4f" % min(v)
                M["%sMax%s" % (nm, sfx)] = "%.4f" % max(v)
        for r in est:
            for col, nm in (("est_damage", "EstDamage"), ("est_decay", "EstDecay"), ("est_floor", "EstFloor")):
                M["%s%s" % (nm, cname(r["dataset"]))] = "%.4f" % float(r[col])
        dh = [float(r["est_damage"]) for r in R if r["method"] == "brewery_autoconst" and r["est_damage"]]
        if dh:
            M["DeltaHatMin"] = "%.3f" % min(dh)
            M["DeltaHatMax"] = "%.3f" % max(dh)
    # strata: reads by number of damage events, high damage datasets, per genome
    sp = os.path.join(a.results, "strata.tsv")
    if os.path.exists(sp):
        acc = defaultdict(lambda: [0, 0, 0])
        for s_ in csv.DictReader(open(sp), delimiter="\t"):
            if not C.keep(s_["genome"], s_["method"]):
                continue
            if s_["stratum"] == "damage_events" and s_["dataset"].endswith("_dmghigh"):
                for key in ((s_["genome"], s_["method"], s_["bin"]), ("all", s_["method"], s_["bin"])):
                    acc[key][0] += int(s_["endo_n"])
                    acc[key][1] += int(s_["correct_q0"])
                    acc[key][2] += int(s_["correct_q25"])
        for (g, m, b), (n, c0, c25) in acc.items():
            k = "%s%sDmg%s" % (cname(g), cname(m), cname(b.replace("+", "plus")))
            M["StratFrac" + k] = pct(n / sum(v[0] for kk, v in acc.items() if kk[0] == g and kk[1] == m))
            M["StratQZero" + k] = pct(c0 / n)
            M["StratQTwofive" + k] = pct(c25 / n)
    # lost reads (BreWeRY vs bwa aln aDNA)
    lp = os.path.join(a.results, "lost_reads.tsv")
    if os.path.exists(lp):
        L = [l for l in csv.DictReader(open(lp), delimiter="\t") if C.keep(l["genome"])]
        for g in GEN + ["all"]:
            rows = [l for l in L if g == "all" or l["genome"] == g]
            for dm in ("high", "mid", "low", "any"):
                rr = [l for l in rows if dm == "any" or l["dataset"].endswith("_dmg" + dm)]
                if not rr:
                    continue
                gain = sum(int(l["gained"]) for l in rr)
                dmo = sum(int(l["gained_damage_only"]) for l in rr)
                lost = sum(int(l["lost"]) for l in rr)
                k = "%s%s" % (cname(g), cname("dmg" + dm))
                M["Gained" + k] = big(gain)
                M["GainedDamageOnly" + k] = big(dmo)
                M["GainedDamageOnlyPct" + k] = pct(dmo / gain) if gain else "0\\%"
                M["Lost" + k] = big(lost)
    # damage fidelity (23_damage_fidelity.py): RMSE between the measured and the simulated damage, in percentage
    # points, mean of the three divergence levels per genome and damage level (as in Figure 3) and mean of the
    # nine datasets per genome; DiffFivePrime / DiffThreePrime: the absolute difference at the terminal base
    # of each end, same means (the measured frequency is lower than the simulated one for every aligner but the
    # fixed model of BreWeRY; the sign is in damage_fidelity.tsv)
    fp = os.path.join(a.results, "damage_fidelity.tsv")
    if os.path.exists(fp):
        acc = defaultdict(lambda: defaultdict(list))
        for f in csv.DictReader(open(fp), delimiter="\t"):
            if not C.keep(f["genome"], f["method"]):
                continue
            for key in ((f["genome"], "dmg" + f["damage"], f["method"]), (f["genome"], "", f["method"])):
                for col in ("rmse_pp", "diff_5p_pos1_pp", "diff_3p_pos1_pp"):
                    acc[key][col].append(float(f[col]))
        for (g, dm, m), v in acc.items():
            k = "%s%s%s" % (cname(g), cname(dm), cname(m))
            M["Rmse" + k] = "%.2f" % (sum(v["rmse_pp"]) / len(v["rmse_pp"]))
            M["DiffFivePrime" + k] = "%.1f" % abs(sum(v["diff_5p_pos1_pp"]) / len(v["diff_5p_pos1_pp"]))
            M["DiffThreePrime" + k] = "%.1f" % abs(sum(v["diff_3p_pos1_pp"]) / len(v["diff_3p_pos1_pp"]))
    # single thread (28_single_thread.py; 500,000 reads of each hg38 dataset with medium divergence, T=1):
    # CPU time relative to bwa aln (aDNA), per damage level and summed over the three; reads placed correctly
    # at q25 (percentage; single_thread.tsv rebuilds the counts from fractions with four decimals, so they are
    # not quoted as counts) and bacterial reads per 10,000 at q25
    stp = os.path.join(a.results, "single_thread.tsv")
    if os.path.exists(stp):
        S1 = list(csv.DictReader(open(stp), delimiter="\t"))
        ref1 = {s["damage"]: float(s["cpu_s"]) for s in S1 if s["method"] == "bwa_adna"}
        for dm in ["any"] + LV:
            rows1 = defaultdict(list)
            for s in S1:
                if dm == "any" or s["damage"] == dm:
                    rows1[s["method"]].append(s)
            sfx = "" if dm == "any" else cname("dmg" + dm)
            for m, rr in rows1.items():
                k = "SingleThread%s%s" % (sfx, cname(m))
                ok = [s for s in rr if s["damage"] in ref1 and not math.isnan(float(s["cpu_s"]))]
                if ok:
                    M["CpuRel" + k] = "%.2f" % (sum(float(s["cpu_s"]) for s in ok) / sum(ref1[s["damage"]] for s in ok))
                M["Cpu" + k] = big(sum(float(s["cpu_s"]) for s in rr))
                M["Correct%sQTwofive" % k] = pct(sum(int(s["correct_q25"]) for s in rr) / sum(int(s["endo_n"]) for s in rr))
                M["BactPerTenK%sQTwofive" % k] = "%.1f" % (1e4 * sum(int(s["bact_q25"]) for s in rr)
                                                           / sum(int(s["bact_n"]) for s in rr))
    # bacterial reads aligned with MAPQ >= 25 on the main genome with high damage (three divergence levels pooled;
    # runs/<genome>/<dataset>/<method>/per_read.tsv.gz): their mean length and mean number of simulated damage
    # events, against all bacterial merged reads (BactLenAll, BactDmgAll), and the number of damage events expected
    # for bacterial reads of the same lengths (BactDmgExp: mean, over the aligned reads, of the mean number of
    # events of all bacterial reads of that length); BactZeroDmg: the fraction with no damage event
    g0 = C.MAIN_GENOME
    dsets = sorted(glob.glob(os.path.join(a.paper, "runs", g0, "%s_div*_dmghigh" % g0)))
    if dsets and all(os.path.exists(os.path.join(d, m, "per_read.tsv.gz")) for d in dsets for m in ("brewery", "bwa_adna")):
        import gzip
        alln, alll, alld = 0, 0, 0
        bylen = defaultdict(lambda: [0, 0])
        q = {m: [] for m in ("brewery", "bwa_adna")}
        for d in dsets:
            for m in ("brewery", "bwa_adna"):
                with gzip.open(os.path.join(d, m, "per_read.tsv.gz"), "rt") as fh:
                    h = fh.readline().rstrip("\n").split("\t")
                    isrc, ilen, idmg, imq = h.index("src"), h.index("len"), h.index("ndmg"), h.index("mapq")
                    for line in fh:
                        f = line.split("\t")
                        if f[isrc] == "endo":
                            continue
                        ln, nd = int(f[ilen]), int(f[idmg])
                        if m == "brewery":  # the reads are the same for every method
                            alln += 1
                            alll += ln
                            alld += nd
                            bylen[(d, ln)][0] += 1
                            bylen[(d, ln)][1] += nd
                        if int(f[imq]) >= 25:
                            q[m].append((d, ln, nd))
        k0 = "%s%s" % (cname(g0), cname("dmghigh"))
        M["BactLenAll" + k0] = "%.0f" % (alll / alln)
        M["BactDmgAll" + k0] = "%.2f" % (alld / alln)
        for m, rr in q.items():
            if not rr:
                continue
            k = k0 + cname(m) + "QTwofive"
            M["BactLen" + k] = "%.0f" % (sum(x[1] for x in rr) / len(rr))
            M["BactDmg" + k] = "%.2f" % (sum(x[2] for x in rr) / len(rr))
            M["BactDmgExp" + k] = "%.2f" % (sum(bylen[(x[0], x[1])][1] / bylen[(x[0], x[1])][0] for x in rr) / len(rr))
            M["BactZeroDmg" + k] = pct(sum(1 for x in rr if x[2] == 0) / len(rr), 0)
    # empirical teeth (runs/hg38/emp_<tooth>/<method>, 20_empirical_stats.py; no truth): reads mapped at q25
    # and q30 (NMapped), the difference with bwa aln (aDNA) at q25 (NMappedGain, MappedGainPct), CPU time
    # (seconds; strobealign's indexing subtracted as in 06_summarize.py) and relative to bwa aln (aDNA), wall
    # time (seconds, and WallHm: hours and minutes), the C->T frequency at the first base and in the interior
    # of the reads mapped at q25 (CtFirst, CtInterior), and the damage model estimated by BreWeRY's default
    # run (EstDamage/EstDecay/EstFloor<tooth>). Tooth names: emp_H4T -> EmpHFourT.
    for td in sorted(glob.glob(os.path.join(a.paper, "runs", C.MAIN_GENOME, "emp_*"))):
        tooth = "Emp" + "".join({"0": "Zero", "1": "One", "2": "Two", "3": "Three", "4": "Four", "5": "Five",
                                 "6": "Six", "7": "Seven", "8": "Eight", "9": "Nine"}.get(c, c)
                                for c in os.path.basename(td)[4:])
        E = {}
        for d in sorted(glob.glob(os.path.join(td, "*"))):
            m = os.path.basename(d)
            if m not in C.METHODS or not os.path.exists(os.path.join(d, "emp.txt")):
                continue
            if C.is_brewery(m) and C.brewery_binary(d) != C.PAPER_BINARY:
                print("WARNING: %s was made with an older binary; skipped" % d)
                continue
            E[m] = read_emp(d, a.paper)
        for m, e in E.items():
            k = tooth + cname(m)
            for q in (25, 30):
                M["NMapped%sQ%s" % (k, cname(str(q)))] = big(e["mapped"][q])
            M["Cpu" + k] = big(e["cpu"]) if not math.isnan(e["cpu"]) else "NA"
            M["Wall" + k] = big(e["wall"])
            hh, mi = divmod(int(round(e["wall"] / 60)), 60)
            M["WallHm" + k] = "%d~h~%d~min" % (hh, mi) if hh else "%d~min" % mi
            for nm, col in (("CtFirst", "ct_first"), ("CtInterior", "ct_int")):
                if not math.isnan(e.get(col, float("nan"))):  # NA: no MD tags (strobealign)
                    M[nm + k] = "%.3f" % e[col]
            b = E.get("bwa_adna")
            if b and m != "bwa_adna":
                M["NMappedGain%sQTwofive" % k] = big(e["mapped"][25] - b["mapped"][25])
                M["MappedGainPct%sQTwofive" % k] = pct(e["mapped"][25] / b["mapped"][25] - 1)
                if not math.isnan(e["cpu"]):
                    M["CpuRel" + k] = "%.2f" % (e["cpu"] / b["cpu"])
                    M["WallRel" + k] = "%.2f" % (e["wall"] / b["wall"])
        # reads that ran out of the per-read work budget (--max-work) in BreWeRY's default run
        ml = os.path.join(td, "brewery", "map.log")
        if os.path.exists(ml) and "brewery" in E:
            ntot = ncap = None
            for line in open(ml):
                mm = re.search(r"(\d+) reads searched", line)
                if mm:
                    ntot = int(mm.group(1))
                mm = re.search(r"(\d+) reads ran out of --max-work", line)
                if mm:
                    ncap = int(mm.group(1))
            if ntot and ncap is not None:
                M["MaxWork" + tooth] = big(ncap)
                M["MaxWorkPct" + tooth] = pct(ncap / ntot, 2)
        est = C.parse_estimate(os.path.join(td, "brewery", "map.log"))
        if est and "brewery" in E:
            for col, nm in (("damage", "EstDamage"), ("decay", "EstDecay"), ("floor", "EstFloor")):
                M[nm + tooth] = "%.4f" % est[col]
    bias_gc_macros(a.results, M)
    strobe_ks_macros(a.results, M)
    gc_test_macros(a.results, M)
    with open(a.out, "w") as o:
        o.write("% generated by pipeline/12_numbers.py; do not edit\n")
        # the text spells strobealign_hry_as60 'AsSixzero' while cname gives 'Assixzero': both are defined
        for k in [k for k in M if "Assixzero" in k]:
            M.setdefault(k.replace("Assixzero", "AsSixzero"), M[k])
        for k in sorted(M):
            o.write("\\newcommand{\\%s}{%s}\n" % (k, M[k]))
        o.write("\\newcommand{\\TimingNote}{script \\texttt{15\\_clean\\_pass.sh}}\n")
        o.write("\\newcommand{\\GargammelCommit}{1a8ba6b}\n\\newcommand{\\LeehomCommit}{bbddce1}\n")
        o.write("\\newcommand{\\BreweryCommit}{%s}\n" % C.PAPER_BINARY)
    print("wrote %d macros to %s" % (len(M), a.out))


if __name__ == "__main__":
    main()

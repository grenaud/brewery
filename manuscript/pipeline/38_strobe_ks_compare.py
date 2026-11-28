#!/usr/bin/env python3
"""38_strobe_ks_compare.py -- strobealign-HRY with -k 17 -s 15 against its release settings (2026-11-27).

    python3 -I 38_strobe_ks_compare.py [--paper DIR] [--results ../results] [--procs 6]

The authors of strobealign-HRY recommend 'strobealign --adna --ry-len 8 -M 500 --ssw -k 17 -s 15' for ancient DNA
(I. Tolstoganov, 2026-11-26); the runs of the paper were redone with these settings (36_strobe_ks.sh,
37_strobe_ks_desktop.sh) and the runs with the release settings (k and s chosen by strobealign from the read
length) kept as <method>.default_ks, with their index runs/<genome>/index/strobealign_index.default_ks.
For GRCh38, T2T-CHM13 and yeast (nine simulated datasets each) and the method strobealign_hry_as60 (alignment
score > 60, the authors' filter), with the new settings ('new') and the release settings ('release'):
reads placed correctly at MAPQ >= 0, 1 and 25, endogenous reads placed wrongly and bacterial reads aligned at
MAPQ >= 25 (from per_read.tsv.gz), CPU time relative to bwa aln (aDNA) on the same datasets (CPU of the time.*
files minus the CPU of indexing alone, runs/<genome>/index/strobealign_index or .default_ks; bwa aln (aDNA):
cpu_map_s of results/runs.tsv) and peak memory (largest maximum resident set size of the time.* files).
The giant sequoia is not compared: with -k 17 -s 15 its index did not fit in the 60 GB of the desktop computer,
so it keeps the release settings. Output: results/strobe_ks_compare.tsv (one row per genome and setting).
"""
import argparse
import csv
import glob
import gzip
import importlib.util
import os
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("summ", os.path.join(HERE, "06_summarize.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)  # parse_time (GNU time logs)

GENOMES = ["hg38", "human", "yeast"]
METHOD = "strobealign_hry_as60"
SETTINGS = (("new", ""), ("release", ".default_ks"))


def count(path):
    """Reads of one per_read.tsv.gz: endogenous total, correct at q0/q1/q25, wrong at q25; bacterial total and
    aligned at q25 (an unmapped read has MAPQ -1)."""
    c = dict(endo_n=0, correct_q0=0, correct_q1=0, correct_q25=0, wrong_q25=0, bact_n=0, bact_q25=0)
    with gzip.open(path, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        isrc, iout, imq = h.index("src"), h.index("outcome"), h.index("mapq")
        for line in fh:
            x = line.rstrip("\n").split("\t")
            mq = x[imq]
            q = int(mq) if mq not in ("", "NA", "-", "-1") else -1
            o = x[iout]
            if x[isrc] == "endo":
                c["endo_n"] += 1
                if o == "correct":
                    c["correct_q0"] += 1
                    c["correct_q1"] += q >= 1
                    c["correct_q25"] += q >= 25
                elif o == "wrong":
                    c["wrong_q25"] += q >= 25
            else:
                c["bact_n"] += 1
                c["bact_q25"] += o != "unmapped" and q >= 25
    return path, c


def cpu_rss(d):
    cpu, rss = 0.0, 0
    for tf in glob.glob(os.path.join(d, "time.*")):
        t = S.parse_time(tf)
        cpu += t.get("user", 0) + t.get("sys", 0)
        rss = max(rss, t.get("rss_kb", 0))
    return cpu, rss


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--procs", type=int, default=6)
    a = ap.parse_args()
    bwa = {(r["genome"], r["dataset"]): float(r["cpu_map_s"])
           for r in csv.DictReader(open(os.path.join(a.results, "runs.tsv")), delimiter="\t")
           if r["method"] == "bwa_adna"}
    jobs, runs = [], {}
    for g in GENOMES:
        dss = sorted(os.path.basename(d) for d in glob.glob(os.path.join(a.paper, "runs", g, g + "_div*_dmg*")))
        if len(dss) != 9:
            raise SystemExit("38_strobe_ks_compare.py: %s has %d datasets, not 9" % (g, len(dss)))
        for st, sfx in SETTINGS:
            for ds in dss:
                d = os.path.join(a.paper, "runs", g, ds, METHOD + sfx)
                p = os.path.join(d, "per_read.tsv.gz")
                if not os.path.exists(p):
                    raise SystemExit("38_strobe_ks_compare.py: missing %s" % p)
                runs.setdefault((g, st), []).append((ds, d))
                jobs.append(p)
    with Pool(a.procs) as pool:
        got = {}
        for p, c in pool.imap_unordered(count, jobs):
            got[p] = c
            print("38_strobe_ks_compare.py: %s done" % p, flush=True)
    cols = ["endo_n", "correct_q0", "correct_q1", "correct_q25", "wrong_q25", "bact_n", "bact_q25"]
    out = os.path.join(a.results, "strobe_ks_compare.tsv")
    with open(out, "w") as o:
        o.write("genome\tsetting\tmethod\tn_datasets\t" + "\t".join(cols) +
                "\tfrac_correct_q0\tfrac_correct_q1\tfrac_correct_q25\tbact_q25_per10k"
                "\tindex_cpu_s\tcpu_map_s\tbwa_adna_cpu_map_s\tcpu_rel_bwa_adna\tindex_rss_gb\tpeak_rss_gb\n")
        for g in GENOMES:
            for st, sfx in SETTINGS:
                it = os.path.join(a.paper, "runs", g, "index", "strobealign_index" + sfx, "time.map")
                ti = S.parse_time(it)
                icpu = ti.get("user", 0) + ti.get("sys", 0)
                tot = dict.fromkeys(cols, 0)
                cpu = ref = 0.0
                rss = 0
                for ds, d in runs[(g, st)]:
                    c = got[os.path.join(d, "per_read.tsv.gz")]
                    for k in cols:
                        tot[k] += c[k]
                    cc, rr = cpu_rss(d)
                    cpu += cc - icpu
                    rss = max(rss, rr)
                    ref += bwa[(g, ds)]
                o.write("%s\t%s\t%s\t%d\t%s\t%.6f\t%.6f\t%.6f\t%.3f\t%.2f\t%.2f\t%.2f\t%.4f\t%.2f\t%.2f\n" % (
                    g, st, METHOD, len(runs[(g, st)]), "\t".join(str(tot[k]) for k in cols),
                    tot["correct_q0"] / tot["endo_n"], tot["correct_q1"] / tot["endo_n"],
                    tot["correct_q25"] / tot["endo_n"], 1e4 * tot["bact_q25"] / tot["bact_n"],
                    icpu, cpu, ref, cpu / ref, ti.get("rss_kb", 0) / 1024 ** 2, rss / 1024 ** 2))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()

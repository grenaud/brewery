#!/usr/bin/env python3
"""06_summarize.py -- aggregates every run into the tables behind the figures and the Supplement.

    python3 -I 06_summarize.py [--paper /home/gabriel/projects/BreWeRY/data/paper] [--out ../results]

Runs: genomes of config.sh GENOMES and methods other than paperlib.IGNORED_METHODS (old run directories
of brewery_auto, brewery_fast and brewery_floor002 are skipped).
Inputs (per run): runs/<genome>/<dataset>/<method>/{per_read.tsv.gz, time.*, map.log, cmd.log}
                  sim/<genome>/<dataset>/truth.tsv.gz (divergence substitutions per molecule: n_mut)
Outputs (TSV):
  runs.tsv         one row per run: speed (CPU = user + system seconds, wall seconds, peak RSS; the
                   *_map_s columns exclude strobealign's on-the-fly indexing) and
                   accuracy at MAPQ >= 0, 20, 25 and 30 (endogenous correct / wrong / not mapped;
                   bacterial reads mapped = false positives); for BreWeRY runs the binary that made the
                   run (brewery_binary, from cmd.log: 8fee691 = build-paper/brewery, the paper's;
                   609d0c4 = build/brewery, old) and the damage model estimated from the reads, from
                   map.log (est_model positional/constant, est_damage = rate at the molecule end, est_decay,
                   est_floor; a constant model has decay 0 and floor = its rate; est_status converged /
                   not converged / fallback; est_by_default 1 when estimated without --damage)
  mapq_hist.tsv    per run and MAPQ value: endogenous correct, endogenous wrong, bacterial mapped
                   (cumulating from the top gives the curves for any threshold)
  strata.tsv       per run: endogenous reads by number of damage events in the read and by number
                   of divergence substitutions in the molecule, with correct counts at MAPQ >= 25
Definitions: an endogenous read is CORRECT if its primary alignment is on the true contig and strand
with its start or end within 10 bp of the truth (bench/eval_gargammel.py); WRONG if mapped elsewhere;
NOT MAPPED otherwise, or if below the MAPQ threshold.  Denominators are the merged reads given to the
aligners (endogenous: endo_n; bacterial: bact_n).
"""
import argparse
import glob
import gzip
import importlib.util
import os
import re
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)

THRESH = [0, 1, 20, 25, 30]
DMG_BINS = ["0", "1", "2", "3", "4+"]
MUT_BINS = ["0", "1", "2", "3+"]


def binlab(x, labels):
    top = int(labels[-1].rstrip("+"))
    return labels[-1] if x >= top else str(x)


def parse_time(path):
    t = {}
    for line in open(path):
        line = line.strip()
        if line.startswith("User time"):
            t["user"] = float(line.split(":")[-1])
        elif line.startswith("System time"):
            t["sys"] = float(line.split(":")[-1])
        elif line.startswith("Elapsed (wall clock)"):
            v = line.split("): ")[-1].split(":")
            s = 0.0
            for x in v:
                s = s * 60 + float(x)
            t["wall"] = s
        elif line.startswith("Maximum resident set size"):
            t["rss_kb"] = int(line.split(":")[-1])
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    # simulated datasets only: the empirical ones (emp_*, no truth) are summarized by 20_empirical_stats.py
    runs = []
    for r in sorted(glob.glob(os.path.join(a.paper, "runs", "*", "*", "*", "per_read.tsv.gz"))):
        d = os.path.dirname(r)
        g, ds, m = d.split(os.sep)[-3:]
        # the nine datasets of each genome only (not the teeth, emp_*, nor the single-thread subsets, st1_*,
        # which 28_single_thread.py summarizes)
        if re.match(r"%s_div(low|mid|high)_dmg(low|mid|high)$" % re.escape(g), ds) and C.keep(g, m):
            runs.append(r)
    summary = []
    nmut_cache = {}
    R = open(os.path.join(a.out, "runs.tsv"), "w")
    H = open(os.path.join(a.out, "mapq_hist.tsv"), "w")
    S = open(os.path.join(a.out, "strata.tsv"), "w")
    hdr = ["genome", "dataset", "divergence", "damage", "method", "cpu_s", "wall_s", "cpu_map_s", "wall_map_s",
           "rss_mb", "brewery_binary", "est_model", "est_damage", "est_decay", "est_floor", "est_status",
           "est_by_default", "endo_n", "bact_n"]
    for q in THRESH:
        hdr += ["endo_correct_q%d" % q, "endo_wrong_q%d" % q, "bact_mapped_q%d" % q]
    R.write("\t".join(hdr) + "\n")
    H.write("genome\tdataset\tmethod\tmapq\tendo_correct\tendo_wrong\tbact_mapped\n")
    S.write("genome\tdataset\tmethod\tstratum\tbin\tendo_n\tcorrect_q0\tcorrect_q25\twrong_q25\n")
    for pr in runs:
        d = os.path.dirname(pr)
        method = os.path.basename(d)
        ds = os.path.basename(os.path.dirname(d))
        g = os.path.basename(os.path.dirname(os.path.dirname(d)))
        m = re.match(r".*_div(\w+)_dmg(\w+)$", ds)
        div, dmg = (m.group(1), m.group(2)) if m else ("?", "?")
        if ds not in nmut_cache:
            nm = {}
            tp = os.path.join(a.paper, "sim", g, ds, "truth.tsv.gz")
            with gzip.open(tp, "rt") as fh:
                h = fh.readline().rstrip("\n").split("\t")
                ix = h.index("n_mut") if "n_mut" in h else None
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if f[1] == "endo":
                        nm[f[0]] = int(f[ix]) if ix is not None else 0
            nmut_cache = {ds: nm}
        nm = nmut_cache[ds]
        hist = defaultdict(Counter)  # mapq -> counts
        endo_n = bact_n = 0
        strata = defaultdict(Counter)
        with gzip.open(pr, "rt") as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                rid, src, ndmg, outcome, mapq = f[0], f[2], int(f[5]), f[7], int(f[8])
                if src == "endo":
                    endo_n += 1
                    if outcome != "unmapped":
                        hist[mapq]["endo_" + outcome] += 1
                    for stratum, b in (("damage_events", binlab(ndmg, DMG_BINS)),
                                       ("divergence_subs", binlab(nm.get(rid, 0), MUT_BINS))):
                        c = strata[(stratum, b)]
                        c["n"] += 1
                        if outcome == "correct":
                            c["c0"] += 1
                            if mapq >= 25:
                                c["c25"] += 1
                        elif outcome == "wrong" and mapq >= 25:
                            c["w25"] += 1
                else:
                    bact_n += 1
                    if outcome != "unmapped":
                        hist[mapq]["bact_mapped"] += 1
        tm = {"user": 0.0, "sys": 0.0, "wall": 0.0, "rss_kb": 0}
        for tf in glob.glob(os.path.join(d, "time.*")):
            t = parse_time(tf)
            tm["user"] += t.get("user", 0)
            tm["sys"] += t.get("sys", 0)
            tm["wall"] += t.get("wall", 0)
            tm["rss_kb"] = max(tm["rss_kb"], t.get("rss_kb", 0))
        # strobealign indexes the reference on the fly: its indexing cost, measured once per genome on a
        # single read (runs/<genome>/index/strobealign_index), is subtracted to give mapping-only times
        cpu_map, wall_map = tm["user"] + tm["sys"], tm["wall"]
        if method.startswith("strobealign"):
            # wall: strobealign's own log gives the time spent reading the reference and indexing it in this
            # very run; CPU: the CPU time of indexing alone, measured once per genome on a single read
            # (runs/<genome>/index/strobealign_index), is subtracted
            ml = os.path.join(d, "map.log")
            sub = 0.0
            if os.path.exists(ml):
                for line in open(ml):
                    mm = re.match(r"(Time reading reference|Total time indexing): ([0-9.]+) s", line.strip())
                    if mm:
                        sub += float(mm.group(2))
            wall_map -= sub
            it = os.path.join(a.paper, "runs", g, "index", "strobealign_index", "time.map")
            if os.path.exists(it):
                ti = parse_time(it)
                cpu_map -= ti.get("user", 0) + ti.get("sys", 0)
            else:
                cpu_map = float("nan")
        binary = C.brewery_binary(d) if C.is_brewery(method) else ""
        est = C.parse_estimate(os.path.join(d, "map.log")) if C.is_brewery(method) else None
        e_cols = (["", "", "", "", "", ""] if est is None else
                  [est["model"], "%.4f" % est["damage"], "%.4f" % est["decay"], "%.4f" % est["floor"], est["status"],
                   "1" if est["by_default"] else "0"])
        summary.append({"genome": g, "dataset": ds, "method": method, "brewery_binary": binary})
        row = [g, ds, div, dmg, method, "%.2f" % (tm["user"] + tm["sys"]), "%.2f" % tm["wall"],
               "%.2f" % cpu_map, "%.2f" % wall_map, "%.1f" % (tm["rss_kb"] / 1024), binary] + e_cols + \
              [str(endo_n), str(bact_n)]
        for q in THRESH:
            c = sum(v["endo_correct"] for k, v in hist.items() if k >= q)
            w = sum(v["endo_wrong"] for k, v in hist.items() if k >= q)
            b = sum(v["bact_mapped"] for k, v in hist.items() if k >= q)
            row += [str(c), str(w), str(b)]
        R.write("\t".join(row) + "\n")
        for q in sorted(hist):
            v = hist[q]
            H.write("%s\t%s\t%s\t%d\t%d\t%d\t%d\n" % (g, ds, method, q, v["endo_correct"], v["endo_wrong"], v["bact_mapped"]))
        for (stratum, b), c in sorted(strata.items()):
            S.write("%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\n" % (g, ds, method, stratum, b, c["n"], c["c0"], c["c25"], c["w25"]))
    R.close()
    H.close()
    S.close()
    print("summarized %d runs (genomes: %s) into %s" % (len(runs), " ".join(C.GENOMES), os.path.abspath(a.out)))
    C.warn_old_binary(summary, "06_summarize.py")


if __name__ == "__main__":
    main()

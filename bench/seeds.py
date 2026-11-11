#!/usr/bin/env python3
"""seeds.py -- the Step 2 seed sweep table (docs/SEEDS.md) from a run_steps.sh output directory.

  python3 -I bench/seeds.py OUT [--ref LABEL] [--bwa-out DIR] > table.md

OUT is the sweep's run_steps.sh OUT (steps.tsv, runs/<label>/<dataset>/per_read.tsv.gz). For every label
(in steps.tsv order) and group (chr1, chr21, rCRS damaged sets, rCRS perfect sets) it prints speed and
accuracy side by side: CPU s (and vs bwa), candidates verified, endogenous correct (and against the
reference label, default the first one), bwa-correct reads lost / moved, wrong placements (MAPQ >= 25) and
decoys mapped (MAPQ >= 25); then, for chr1, chr21 and rCRS, the same per effective-length bin
(<30, 30-39, 40-49, 50-69, 70+). Lost / moved follow steps.py (moved: placed elsewhere with MAPQ > 0 on one
side). bwa per-read files: rCRS from work/rcrs_bench/results/bwa_adna, chr1 / chr21 from --bwa-out/bwa.
"""
import argparse
import csv
import gzip
import os
import sys
from collections import OrderedDict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEN_BINS = [(0, 29, "<30"), (30, 39, "30-39"), (40, 49, "40-49"), (50, 69, "50-69"), (70, 10 ** 9, "70+")]
GROUPS = OrderedDict([("chr1", "chr1"), ("chr21", "chr21"), ("rcrs", "rCRS damaged"), ("perfect", "rCRS perfect")])


def classes(dataset):
    if dataset.startswith("chr1_"):
        return {"hum"}, {"ccoli", "ecoli", "rnd"}
    if dataset in ("endo", "contam"):
        return {"hum"}, {"bac", "rnd"}
    return {"mt"}, {"bact"}


def load(path):
    r = {}
    if not os.path.exists(path):
        return None
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            r[(d["id"], d["mate"])] = d
    return r


def lbin(n):
    return next(b[2] for b in LEN_BINS if n <= b[1])


def new():
    return dict(n=0, correct=0, lost=0, moved=0, wrong_q25=0, fp_n=0, fp=0, fp_q25=0)


def score(P, B, endo, fp, tot, bins):
    for key, d in P.items():
        mq = int(d["mapq"])
        b = bins[lbin(int(d["len"]))]
        for c in (tot, b):
            if d["src"] in endo:
                c["n"] += 1
                c["correct"] += d["outcome"] == "correct"
                c["wrong_q25"] += d["outcome"] == "wrong" and mq >= 25
                if B is not None and key in B and B[key]["outcome"] == "correct":
                    c["lost"] += d["outcome"] == "unmapped"
                    c["moved"] += d["outcome"] == "wrong" and (mq > 0 or int(B[key]["mapq"]) > 0)
            elif d["src"] in fp:
                c["fp_n"] += 1
                c["fp"] += d["outcome"] != "unmapped"
                c["fp_q25"] += d["outcome"] != "unmapped" and mq >= 25


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--ref", default=None, help="label the deltas are taken against [first]")
    ap.add_argument("--bwa-out", default=None, help="run_steps OUT holding bwa/ [OUT]")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(os.path.join(a.out, "steps.tsv")), delimiter="\t"))
    bwa_dir = os.path.join(a.bwa_out or a.out, "bwa")
    labels = [s for s in OrderedDict.fromkeys(r["step"] for r in rows) if s != "bwa_adna"]
    ref = a.ref or labels[0]
    opts = {r["step"]: r["opts"].replace("-n 0.01 -o 2 -l 16500", "").strip() or "-" for r in rows}
    bwa_cache = {}
    res = {}  # (label, group) -> dict(cpu, verified, tot, bins)
    for r in rows:
        g = r["group"]
        if g not in GROUPS:
            continue
        s, d = r["step"], r["dataset"]
        x = res.setdefault((s, g), dict(cpu=0.0, verified=0, reads=0, tot=new(),
                                        bins=OrderedDict((b[2], new()) for b in LEN_BINS)))
        x["cpu"] += float(r["cpu_s"] or 0)
        x["reads"] += int(r["reads"] or 0)
        x["verified"] += int(r["verified"]) if r["verified"] not in ("", "-", "None") else 0
        if s == "bwa_adna":
            continue
        P = load(os.path.join(a.out, "runs", s, d, "per_read.tsv.gz"))
        if P is None:
            continue
        if d not in bwa_cache:
            bp = (os.path.join(ROOT, "work/rcrs_bench/results/bwa_adna", d, "per_read.tsv.gz") if g in ("rcrs", "perfect")
                  else os.path.join(bwa_dir, d, "per_read.tsv.gz"))
            bwa_cache[d] = load(bp)
        endo, fp = classes(d)
        score(P, bwa_cache[d], endo, fp, x["tot"], x["bins"])

    w = sys.stdout.write
    for g, title in GROUPS.items():
        if not any((s, g) in res for s in labels):
            continue
        bwa = res.get(("bwa_adna", g))
        base = res.get((ref, g))
        w("\n### %s\n\n" % title)
        w("| label | options | CPU s | vs bwa | vs %s | verified k | endogenous correct | vs %s | bwa-correct lost | moved | wrong q25 | decoys mapped (q25) |\n" % (ref, ref))
        w("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
        for s in labels:
            x = res.get((s, g))
            if not x:
                continue
            t = x["tot"]
            w("| %s | `%s` | %.1f | %s | %s | %s | %s | %s | %d | %d | %d | %d (%d) |\n" % (
                s, opts[s], x["cpu"], "%.2fx" % (x["cpu"] / bwa["cpu"]) if bwa and bwa["cpu"] else "-",
                "%+.0f%%" % (100 * (x["cpu"] / base["cpu"] - 1)) if base and base["cpu"] else "-",
                "{:,}".format(x["verified"] // 1000), "{:,}".format(t["correct"]),
                "%+d" % (t["correct"] - base["tot"]["correct"]) if base else "-",
                t["lost"], t["moved"], t["wrong_q25"], t["fp"], t["fp_q25"]))
        w("\nBy effective read length: endogenous correct (Δ %s) / bwa-correct lost+moved / decoys mapped at "
          "MAPQ >= 25.\n\n" % ref)
        nb = base["bins"] if base else None
        w("| label | " + " | ".join("%s (n=%s, decoys %s)" % (b, "{:,}".format(nb[b]["n"]) if nb else "-",
                                                             "{:,}".format(nb[b]["fp_n"]) if nb else "-")
                                     for b in nb) + " |\n")
        w("|---|" + "---:|" * len(LEN_BINS) + "\n")
        for s in labels:
            x = res.get((s, g))
            if not x:
                continue
            cells = []
            for b, c in x["bins"].items():
                d0 = c["correct"] - nb[b]["correct"] if nb else 0
                cells.append("%s (%+d) / %d / %d" % ("{:,}".format(c["correct"]), d0, c["lost"] + c["moved"], c["fp_q25"]))
            w("| %s | %s |\n" % (s, " | ".join(cells)))


if __name__ == "__main__":
    main()

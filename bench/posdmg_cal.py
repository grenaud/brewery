#!/usr/bin/env python3
"""posdmg_cal.py -- speed and accuracy of damage-model settings side by side (docs/CALIBRATION.md §7).

  python3 -I bench/posdmg_cal.py OUT [--ref LABEL] [--group chr1|hg38] [--labels a,b,...] > table.md

OUT is a run_steps.sh output directory (steps.tsv, runs/<label>/<dataset>/per_read.tsv.gz, bwa/). For every
label (steps.tsv order, bwa_adna first) and the chosen group it prints, summed over the group's sets:
CPU (and vs bwa), endogenous records correct (and against --ref, default the first brewery label), correct at
MAPQ >= 25, bwa-correct records lost / moved (steps.py definitions), wrong at MAPQ >= 25, decoys mapped
(at MAPQ >= 25) and decoys at MAPQ >= 25 by length (<30, 30-39, 40+); then endogenous correct by damage events
in the read (truth: ndmg) and by effective length, and the decoys at MAPQ >= 25 by damage-level set.
"""
import argparse
import csv
import gzip
import os
import sys
from collections import OrderedDict

LEN_BINS = [(0, 29, "<30"), (30, 39, "30-39"), (40, 49, "40-49"), (50, 69, "50-69"), (70, 10 ** 9, "70+")]
DMG_BINS = [(0, 0, "0"), (1, 3, "1-3"), (4, 4, "4"), (5, 10 ** 9, "5+")]
ENDO, FP = {"hum"}, {"ccoli", "ecoli", "rnd"}


def load(path):
    if not os.path.exists(path):
        return None
    r = {}
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            r[(d["id"], d["mate"])] = d
    return r


def pick(bins, n):
    return next(b[2] for b in bins if b[0] <= n <= b[1])


def new():
    return dict(n=0, correct=0, q25=0, lost=0, moved=0, wrong_q25=0, fp_n=0, fp=0, fp_q25=0,
                fp_len=OrderedDict((k, 0) for k in ("<30", "30-39", "40+")),
                dmg=OrderedDict((b[2], [0, 0]) for b in DMG_BINS),
                lens=OrderedDict((b[2], [0, 0]) for b in LEN_BINS), sets=OrderedDict())


def score(P, B, x, dataset):
    for key, d in P.items():
        mq = int(d["mapq"])
        if d["src"] in ENDO:
            ok = d["outcome"] == "correct"
            x["n"] += 1
            x["correct"] += ok
            x["q25"] += ok and mq >= 25
            x["wrong_q25"] += d["outcome"] == "wrong" and mq >= 25
            c = x["dmg"][pick(DMG_BINS, int(d["ndmg"]))]
            c[0] += 1
            c[1] += ok
            c = x["lens"][pick(LEN_BINS, int(d["len"]))]
            c[0] += 1
            c[1] += ok
            if B is not None and key in B and B[key]["outcome"] == "correct":
                x["lost"] += d["outcome"] == "unmapped"
                x["moved"] += d["outcome"] == "wrong" and (mq > 0 or int(B[key]["mapq"]) > 0)
        elif d["src"] in FP:
            x["fp_n"] += 1
            m = d["outcome"] != "unmapped"
            x["fp"] += m
            if m and mq >= 25:
                x["fp_q25"] += 1
                n = int(d["len"])
                x["fp_len"]["<30" if n < 30 else "30-39" if n < 40 else "40+"] += 1
                s = dataset.split("_vi_")[1].split("_")[0]
                x["sets"][s] = x["sets"].get(s, 0) + 1


def fmt(n):
    return "{:,}".format(n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--ref", default=None)
    ap.add_argument("--group", default="chr1")
    ap.add_argument("--labels", default=None, help="comma-separated labels to show (default: all)")
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(os.path.join(a.out, "steps.tsv")), delimiter="\t") if r["group"] == a.group]
    labels = list(OrderedDict.fromkeys(r["step"] for r in rows))
    if a.labels:
        want = a.labels.split(",")
        labels = [s for s in labels if s in want or s == "bwa_adna"]
    labels = ["bwa_adna"] + [s for s in labels if s != "bwa_adna"]
    ref = a.ref or next(s for s in labels if s != "bwa_adna")
    opts = {r["step"]: r["opts"].replace("-n 0.01 -o 2 -l 16500", "").strip() or "-" for r in rows}
    res = OrderedDict()
    bwa_pr = {}
    for r in rows:
        s, d = r["step"], r["dataset"]
        if s not in labels:
            continue
        x = res.setdefault(s, dict(cpu=0.0, wall=0.0, reads=0, acc=new()))
        x["cpu"] += float(r["cpu_s"] or 0)
        x["wall"] += float(r["wall_s"] or 0)
        x["reads"] += int(r["reads"] or 0)
        if d not in bwa_pr:
            bwa_pr[d] = load(os.path.join(a.out, "bwa", d, "per_read.tsv.gz"))
        P = bwa_pr[d] if s == "bwa_adna" else load(os.path.join(a.out, "runs", s, d, "per_read.tsv.gz"))
        if P is not None:
            score(P, bwa_pr[d], x["acc"], d)
    w = sys.stdout.write
    bwa, base = res.get("bwa_adna"), res.get(ref)
    w("| label | options | CPU s | × bwa | × %s | endogenous correct | Δ %s | ± bwa | correct MAPQ ≥ 25 | bwa-correct lost / moved "
      "| wrong MAPQ ≥ 25 | decoys mapped (MAPQ ≥ 25) | decoys MAPQ ≥ 25 <30 / 30-39 / 40+ bp |\n" % (ref, ref))
    w("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
    for s, x in res.items():
        t = x["acc"]
        w("| %s | `%s` | %.1f | %.2fx | %s | %s | %s | %s | %s | %s | %d | %s (%s) | %s |\n" % (
            s, "aln -n 0.01 -o 2 -l 16500" if s == "bwa_adna" else opts[s], x["cpu"], x["cpu"] / bwa["cpu"],
            "%.2fx" % (x["cpu"] / base["cpu"]) if base else "-", fmt(t["correct"]),
            "%+d" % (t["correct"] - base["acc"]["correct"]) if base else "-",
            "%+d" % (t["correct"] - bwa["acc"]["correct"]), fmt(t["q25"]),
            "-" if s == "bwa_adna" else "%d / %d" % (t["lost"], t["moved"]), t["wrong_q25"], fmt(t["fp"]), fmt(t["fp_q25"]),
            " / ".join(fmt(v) for v in t["fp_len"].values())))
    b = base["acc"] if base else new()
    w("\nEndogenous correct by damage events in the read (truth), then by effective length; in brackets Δ %s.\n\n" % ref)
    hd = ["%s ev (n=%s)" % (k, fmt(v[0])) for k, v in b["dmg"].items()] + \
         ["%s bp (n=%s)" % (k, fmt(v[0])) for k, v in b["lens"].items()]
    w("| label | " + " | ".join(hd) + " |\n|---|" + "---:|" * len(hd) + "\n")
    for s, x in res.items():
        t = x["acc"]
        cells = ["%s (%+d)" % (fmt(v[1]), v[1] - b["dmg"][k][1]) for k, v in t["dmg"].items()] + \
                ["%s (%+d)" % (fmt(v[1]), v[1] - b["lens"][k][1]) for k, v in t["lens"].items()]
        w("| %s | %s |\n" % (s, " | ".join(cells)))
    sets = list(OrderedDict.fromkeys(k for x in res.values() for k in x["acc"]["sets"]))
    w("\nDecoys mapped at MAPQ ≥ 25 by damage-level set.\n\n| label | " + " | ".join(sets) + " |\n|---|" +
      "---:|" * len(sets) + "\n")
    for s, x in res.items():
        w("| %s | %s |\n" % (s, " | ".join(fmt(x["acc"]["sets"].get(k, 0)) for k in sets)))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""calibration.py -- metrics and tables of the damage-rule calibration sweep (bench/run_calibration.sh,
docs/CALIBRATION.md).  Stdlib only; run with python3 -I.

  calibration.py score --config C --dataset D --group G --per-read P.tsv.gz --bwa-per-read B.tsv.gz
                       --endo mt --fp bact [--numt numt] --time T.time
      one TSV row (no header) of counts for one aligned dataset; `calibration.py header` prints the header
  calibration.py table rows.tsv configs.tsv OUT.tsv [--md OUT.md]
      sums the rows per config and group, adds the Pareto frontier flags, writes OUT.tsv and a markdown table

Per-read files are those of bench/eval_gargammel.py (rCRS) and bench/steps.py chr21-eval (chr21).
Counted per dataset (endogenous = --endo sources, decoys = --fp sources):
  endo_n, endo_correct, endo_correct_q25, endo_wrong, endo_wrong_q25,
  bwa_correct (records bwa places correctly), bwa_lost (of those, unmapped here), bwa_moved (placed elsewhere
  here, unless both MAPQs are 0), bwa_q25_drop (correct on both sides, bwa MAPQ >= 25, here < 25),
  gain_vs_bwa = endo_correct - bwa's endo_correct,
  dmg bins 0..4, 5+ and length bins <30 .. 70+: endogenous correct (and n),
  fp_n, fp_mapped, fp_q20, fp_q25, fp_q30, numt_n, numt_mapped, cpu_s.
"""
import argparse
import gzip
import json
import sys
from collections import OrderedDict

LEN_BINS = [(0, 29, "<30"), (30, 39, "30-39"), (40, 49, "40-49"), (50, 69, "50-69"), (70, 10 ** 9, "70+")]
DMG_BINS = ["0", "1", "2", "3", "4", "5+"]
COUNTS = ["endo_n", "endo_correct", "endo_correct_q25", "endo_wrong", "endo_wrong_q25", "bwa_endo_correct",
          "bwa_correct", "bwa_lost", "bwa_moved", "bwa_q25_drop", "fp_n", "fp_mapped", "fp_q20", "fp_q25", "fp_q30",
          "bwa_fp_mapped", "bwa_fp_q25", "numt_n", "numt_mapped", "bwa_numt_mapped"]
BIN_COLS = ["dmg_n_" + b for b in DMG_BINS] + ["dmg_ok_" + b for b in DMG_BINS] + \
           ["len_n_" + b[2] for b in LEN_BINS] + ["len_ok_" + b[2] for b in LEN_BINS]
COLS = ["config", "dataset", "group", "cpu_s", "wall_s"] + COUNTS + BIN_COLS


def load(path):
    r = {}
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            r[(p[ix["id"]], p[ix["mate"]])] = (p[ix["src"]], int(p[ix["len"]]), int(p[ix["ndmg"]]), p[ix["outcome"]],
                                               int(p[ix["mapq"]]))
    return r


def lenbin(x):
    return next(b[2] for b in LEN_BINS if x <= b[1])


def score(a):
    P, B = load(a.per_read), load(a.bwa_per_read)
    endo, fp, numt = set(a.endo.split(",")), set(a.fp.split(",")), set(a.numt.split(",")) if a.numt else set()
    k = OrderedDict((c, 0) for c in COUNTS + BIN_COLS)
    for key, (src, ln, nd, out, mq) in P.items():
        b = B.get(key)
        if src in endo:
            k["endo_n"] += 1
            db, lb = DMG_BINS[min(nd, 5)], lenbin(ln)
            k["dmg_n_" + db] += 1
            k["len_n_" + lb] += 1
            if out == "correct":
                k["endo_correct"] += 1
                k["endo_correct_q25"] += mq >= 25
                k["dmg_ok_" + db] += 1
                k["len_ok_" + lb] += 1
            elif out == "wrong":
                k["endo_wrong"] += 1
                k["endo_wrong_q25"] += mq >= 25
            if b is not None and b[3] == "correct":
                k["bwa_endo_correct"] += 1
                k["bwa_correct"] += 1
                k["bwa_lost"] += out == "unmapped"
                k["bwa_moved"] += out == "wrong" and (mq > 0 or b[4] > 0)
                k["bwa_q25_drop"] += out == "correct" and b[4] >= 25 and mq < 25
        elif src in fp:
            k["fp_n"] += 1
            if out != "unmapped":
                k["fp_mapped"] += 1
                k["fp_q20"] += mq >= 20
                k["fp_q25"] += mq >= 25
                k["fp_q30"] += mq >= 30
            if b is not None and b[3] != "unmapped":
                k["bwa_fp_mapped"] += 1
                k["bwa_fp_q25"] += b[4] >= 25
        elif src in numt:
            k["numt_n"] += 1
            k["numt_mapped"] += out != "unmapped"
            k["bwa_numt_mapped"] += b is not None and b[3] != "unmapped"
    w, u, s = 0.0, 0.0, 0.0
    if a.time:
        for t in a.time:
            x = open(t).read().split()
            w, u, s = w + float(x[0]), u + float(x[1]), s + float(x[2])
    v = [a.config, a.dataset, a.group, "%.2f" % (u + s), "%.2f" % w] + [str(k[c]) for c in COUNTS + BIN_COLS]
    print("\t".join(v))


# ---------------------------------------------------------------- table
EXTREME = {"vi_extreme", "ch_extreme"}
SSEXTREME = {"vi_ssextreme", "ch_ssextreme"}


def read_rows(path):
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p == hdr or len(p) != len(hdr):
                continue
            yield dict(zip(hdr, p))


def summarize(rows):
    """config -> metrics dict (sums per group plus derived columns)."""
    S = OrderedDict()
    for r in rows:
        c = S.setdefault(r["config"], {"datasets": set()})
        if r["dataset"] in c["datasets"]:
            continue
        c["datasets"].add(r["dataset"])
        g = r["group"]
        for col in COLS[3:]:
            x = float(r[col])
            c[g + "." + col] = c.get(g + "." + col, 0) + x
            c["all." + col] = c.get("all." + col, 0) + x
        if r["dataset"] in EXTREME:
            c["extreme.endo_correct"] = c.get("extreme.endo_correct", 0) + float(r["endo_correct"])
            c["extreme.bwa_endo_correct"] = c.get("extreme.bwa_endo_correct", 0) + float(r["bwa_endo_correct"])
        if r["dataset"] in SSEXTREME:
            c["ssextreme.endo_correct"] = c.get("ssextreme.endo_correct", 0) + float(r["endo_correct"])
            c["ssextreme.bwa_endo_correct"] = c.get("ssextreme.bwa_endo_correct", 0) + float(r["bwa_endo_correct"])
    return S


def pareto(points):
    """points: {key: (gain, cost)}; maximize gain, minimize cost. Returns the set of non-dominated keys."""
    keys = list(points)
    front = set()
    for k in keys:
        g, c = points[k]
        if not any((points[o][0] >= g and points[o][1] <= c) and points[o] != (g, c) for o in keys):
            front.add(k)
    return front


TABLE = [  # (column, header, expression over the summary dict)
    ("cpu", "CPU s", lambda c: c.get("all.cpu_s", 0)),
    ("r_gain", "rCRS gain", lambda c: c["rcrs.endo_correct"] - c["rcrs.bwa_endo_correct"]),
    ("r_ext", "extreme gain", lambda c: c.get("extreme.endo_correct", 0) - c.get("extreme.bwa_endo_correct", 0)),
    ("r_ss", "ss-extreme gain", lambda c: c.get("ssextreme.endo_correct", 0) - c.get("ssextreme.bwa_endo_correct", 0)),
    ("r_lost", "rCRS lost", lambda c: c["rcrs.bwa_lost"]),
    ("r_moved", "rCRS moved", lambda c: c["rcrs.bwa_moved"]),
    ("r_wrong", "rCRS wrong", lambda c: c["rcrs.endo_wrong"]),
    ("r_bact", "bact", lambda c: c["rcrs.fp_mapped"]),
    ("r_bact20", "bact q20", lambda c: c["rcrs.fp_q20"]),
    ("r_bact25", "bact q25", lambda c: c["rcrs.fp_q25"]),
    ("r_bact30", "bact q30", lambda c: c["rcrs.fp_q30"]),
    ("r_numt", "NuMT", lambda c: c["rcrs.numt_mapped"]),
    ("p_gain", "perfect gain", lambda c: c["perfect.endo_correct"] - c["perfect.bwa_endo_correct"]),
    ("p_lost", "perfect lost", lambda c: c["perfect.bwa_lost"] + c["perfect.bwa_moved"]),
    ("p_bact25", "perfect bact q25", lambda c: c["perfect.fp_q25"]),
    ("c_gain", "chr21 gain", lambda c: c["chr21.endo_correct"] - c["chr21.bwa_endo_correct"]),
    ("c_lost", "chr21 lost", lambda c: c["chr21.bwa_lost"]),
    ("c_moved", "chr21 moved", lambda c: c["chr21.bwa_moved"]),
    ("c_drop", "chr21 q25 drop", lambda c: c["chr21.bwa_q25_drop"]),
    ("c_fp", "chr21 contam", lambda c: c["chr21.fp_mapped"]),
    ("c_fp25", "chr21 contam q25", lambda c: c["chr21.fp_q25"]),
]


def table(a):
    S = summarize(read_rows(a.rows))
    cfg = OrderedDict()
    with open(a.configs) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                p = line.rstrip("\n").split("\t")
                cfg[p[0]] = p[1] if len(p) > 1 else ""
    labels = [k for k in cfg if k in S] + [k for k in S if k not in cfg]
    full = [k for k in labels if all(k_ in S[k] for k_ in ("rcrs.endo_n", "perfect.endo_n", "chr21.endo_n"))]
    V = {k: OrderedDict((col, fn(S[k])) for col, _, fn in TABLE) for k in full}
    # Pareto: endogenous gain over bwa (all groups) against decoys at MAPQ >= 25 (rCRS bacterial + chr21
    # contaminants) and against bwa-correct reads lost or moved (all groups)
    gain = {k: V[k]["r_gain"] + V[k]["p_gain"] + V[k]["c_gain"] for k in full}
    fp25 = {k: V[k]["r_bact25"] + V[k]["p_bact25"] + V[k]["c_fp25"] for k in full}
    harm = {k: V[k]["r_lost"] + V[k]["r_moved"] + V[k]["p_lost"] + V[k]["c_lost"] + V[k]["c_moved"] for k in full}
    f1 = pareto({k: (gain[k], fp25[k]) for k in full})
    f2 = pareto({k: (gain[k], fp25[k] + harm[k]) for k in full})
    with open(a.out, "w") as o:
        o.write("\t".join(["config", "options", "gain", "fp25", "harm", "pareto_fp", "pareto_fp_harm"] + [c for c, _, _ in TABLE]) + "\n")
        for k in full:
            o.write("\t".join([k, cfg.get(k, ""), "%d" % gain[k], "%d" % fp25[k], "%d" % harm[k], str(int(k in f1)),
                               str(int(k in f2))] + ["%.1f" % V[k][c] if c == "cpu" else "%d" % V[k][c] for c, _, _ in TABLE]) + "\n")
    if a.md:
        with open(a.md, "w") as o:
            o.write("| config | options | gain | FP q25 | lost+moved | P | " + " | ".join(h for _, h, _ in TABLE) + " |\n")
            o.write("|---|---|---:|---:|---:|:-:|" + "---:|" * len(TABLE) + "\n")
            for k in sorted(full, key=lambda x: (-gain[x], fp25[x])):
                o.write("| %s | `%s` | %d | %d | %d | %s | " % (k, cfg.get(k, "") or "(default)", gain[k], fp25[k], harm[k],
                                                          ("F" if k in f1 else "") + ("h" if k in f2 else "")))
                o.write(" | ".join("%.0f" % V[k][c] for c, _, _ in TABLE) + " |\n")
    json.dump({"front_fp": sorted(f1), "front_fp_harm": sorted(f2)}, sys.stdout)
    print()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("header")
    s = sub.add_parser("score")
    s.add_argument("--config", required=True)
    s.add_argument("--dataset", required=True)
    s.add_argument("--group", required=True)
    s.add_argument("--per-read", required=True)
    s.add_argument("--bwa-per-read", required=True)
    s.add_argument("--endo", required=True)
    s.add_argument("--fp", required=True)
    s.add_argument("--numt", default="")
    s.add_argument("--time", nargs="*")
    t = sub.add_parser("table")
    t.add_argument("rows")
    t.add_argument("configs")
    t.add_argument("out")
    t.add_argument("--md")
    a = p.parse_args()
    if a.cmd == "header":
        print("\t".join(COLS))
    elif a.cmd == "score":
        score(a)
    else:
        table(a)


if __name__ == "__main__":
    main()

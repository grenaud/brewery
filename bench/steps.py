#!/usr/bin/env python3
"""steps.py -- helpers of bench/run_steps.sh, the fixed per-step benchmark (stdlib only; python3 -I).

  steps.py chr21-eval ALN.sam OUT.per_read.tsv.gz [--tol 10]
      score a SAM of bench/sim_adna.py reads as bench/eval_sam.py does and write a per-read table
      with the columns of eval_gargammel.py --per-read (src hum/bac/rnd, cls merged)
  steps.py row --step S --group G --dataset D --bin SHA --opts STR --reads N --times T1 [T2 ...]
               [--threads T] [--log ALN.log] [--per-read P] [--bwa-per-read B] [--endo mt] [--fp bact]
               [--identical yes|no|-] [--kind step|check|bwa]
      print one steps.tsv row (header with --header); len_bins / dmg_bins hold the endogenous records
      per effective-length bin / damage events in the read as "bin=n:correct:correct_q25:wrong;..."
  steps.py merge STEPS.tsv NEW.tsv
      replace the (step, dataset) rows of NEW.tsv in place; rows of new datasets go after their step
  steps.py report STEPS.tsv OUT.md [--index INDEX.tsv] [--chr1-molecules N] [--chr1-reps R]
                  [--hg38-molecules N] [--hg38-reps R]
      regenerate docs/STEPS.md: one table per dataset group, one row per step, with deltas
      against the previous step and against bwa (hg38 and chr1 first, with length and damage bins;
      hg38 also with the ms/read of its endogenous and decoy runs)

A time file holds one line "wall user sys maxrss_kb" (GNU time -f "%e %U %S %M"); with several
files (one per repetition) the row keeps the repetition with the least CPU (user + sys).
"""
import argparse
import datetime
import gzip
import os
import re
import sys
from collections import OrderedDict

COLS = ["step", "kind", "date", "bin", "opts", "group", "dataset", "reads",
        "cpu_s", "cpu_s_max", "wall_s", "rss_mb", "ms_per_read",
        "popped", "located", "verified", "row_pops", "rows_filtered", "aborted", "sampled", "mapped",
        "endo_n", "endo_correct_merged", "endo_correct_mates", "endo_correct_q25", "endo_wrong", "endo_wrong_q25",
        "bwa_correct", "bwa_lost", "bwa_moved",
        "fp_n", "fp_mapped", "fp_q25", "reps_identical", "records_md5", "threads", "len_bins", "dmg_bins"]
# summed over the datasets of a group (rss: max)
NUMERIC = COLS[COLS.index("reads"):COLS.index("reps_identical")]
LEN_BINS = [(0, 29, "<30"), (30, 39, "30-39"), (40, 49, "40-49"), (50, 69, "50-69"), (70, 10 ** 9, "70+")]
DMG_BINS = ["0", "1", "2", "3", "4", "5+"]

GROUPS = OrderedDict([
    ("hg38", "hg38 whole-genome gargammel sets (vi_none, vi_dhigh, vi_extreme, vi_ssextreme; merged reads + pairs)"),
    ("chr1", "hg38 chr1 gargammel sets (vi_none, vi_dhigh, vi_extreme, vi_ssextreme; merged reads + pairs)"),
    ("rcrs", "rCRS damaged sets (vi_dhigh, vi_extreme, vi_ssextreme, ch_extreme; merged reads + pairs)"),
    ("perfect", "rCRS perfect_vi_* sets (merged reads only, no sequencing errors)"),
    ("chr21", "chr21 20k simulated set (14,041 endogenous + 5,959 bacterial/random reads)"),
])


# ---------------------------------------------------------------- chr21-eval
def chr21_eval(a):
    tol = a.tol
    out = gzip.open(a.out, "wt")
    out.write("id\tmate\tsrc\tcls\tlen\tndmg\twrap\toutcome\tmapq\trname\tpos\tstrand\n")
    seen = set()
    with open(a.sam) as f:
        for line in f:
            if line.startswith("@"):
                continue
            p = line.rstrip("\n").split("\t")
            flag = int(p[1])
            if flag & 0x900:
                continue
            q = p[0].split(":")
            src, contig, pos1, strand, refspan = q[1], q[2], int(q[3]), q[4], int(q[5])
            ndmg = int(q[7]) + int(q[8])
            seqlen = len(p[9])
            mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
            key = (p[0], mate)
            if key in seen:
                continue
            seen.add(key)
            is_map = not (flag & 4)
            exp_rev = strand == "-"
            exp_left = pos1
            if flag & 1:  # same mate convention as eval_sam.py
                if flag & 0x40:
                    if strand == "-":
                        exp_left = pos1 + refspan - seqlen
                else:
                    exp_rev = not exp_rev
                    if strand == "+":
                        exp_left = pos1 + refspan - seqlen
            if is_map:
                ok = (contig != "*" and p[2] == contig and bool(flag & 0x10) == exp_rev
                      and abs(int(p[3]) - exp_left) <= tol)
                outcome, mq = ("correct" if ok else "wrong"), int(p[4])
                rname, pos, st = p[2], p[3], "-" if flag & 0x10 else "+"
            else:
                outcome, mq, rname, pos, st = "unmapped", -1, "*", "0", "."
            out.write("%s\t%d\t%s\t%s\t%d\t%d\tlinear\t%s\t%d\t%s\t%s\t%s\n"
                      % (p[0], mate, src, "merged" if mate == 0 else "pair", seqlen, ndmg, outcome, mq, rname, pos, st))
    out.close()


# ---------------------------------------------------------------- row
def read_time(path):
    with open(path) as f:
        w, u, s, m = f.read().split()[:4]
    return float(w), float(u) + float(s), int(m)


def parse_log(path):
    r = {}
    if not path or not os.path.exists(path):
        return r
    txt = open(path, errors="replace").read()
    m = re.search(r"aligned (\d+) reads: (\d+) mapped", txt)
    if m:
        r["mapped"] = int(m.group(2))
    m = re.search(r"search: (\d+) entries expanded \((\d+) single rows continued on the text\), (\d+) candidate positions verified", txt)
    if m:
        r["popped"], r["located"], r["verified"] = int(m.group(1)), int(m.group(2)), int(m.group(3))
    m = re.search(r"row mode \(--hi-rows \d+\): (\d+) entries with row sets, \d+ dropped with no row left, (\d+) candidate rows filtered", txt)
    if m:
        r["row_pops"], r["rows_filtered"] = int(m.group(1)), int(m.group(2))
    elif "popped" in r:
        r["row_pops"], r["rows_filtered"] = 0, 0
    m = re.search(r"(\d+) searches stopped at the queue limit", txt)
    r["aborted"] = int(m.group(1)) if m else (0 if "popped" in r else None)
    m = re.search(r"(\d+) reads had more than \d+ candidate positions", txt)
    r["sampled"] = int(m.group(1)) if m else (0 if "popped" in r else None)
    return r


def load_per_read(path):
    r = {}
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            r[(d["id"], d["mate"])] = d
    return r


def accuracy(per_read, bwa_per_read, endo, fp):
    r = {}
    if not per_read:
        return r
    P = load_per_read(per_read)
    B = load_per_read(bwa_per_read) if bwa_per_read and os.path.exists(bwa_per_read) else None
    endo, fp = set(endo.split(",")), set(fp.split(","))
    k = dict.fromkeys(["endo_n", "endo_correct_merged", "endo_correct_mates", "endo_correct_q25", "endo_wrong",
                       "endo_wrong_q25", "bwa_correct", "bwa_lost", "bwa_moved", "fp_n", "fp_mapped", "fp_q25"], 0)
    lb = OrderedDict((b[2], [0, 0, 0, 0]) for b in LEN_BINS)
    db = OrderedDict((b, [0, 0, 0, 0]) for b in DMG_BINS)
    for key, d in P.items():
        mq = int(d["mapq"])
        if d["src"] in endo:
            k["endo_n"] += 1
            ln = int(d["len"])
            for c in (lb[next(b[2] for b in LEN_BINS if ln <= b[1])], db[DMG_BINS[min(int(d["ndmg"]), 5)]]):
                c[0] += 1
                c[1] += d["outcome"] == "correct"
                c[2] += d["outcome"] == "correct" and mq >= 25
                c[3] += d["outcome"] == "wrong"
            if d["outcome"] == "correct":
                k["endo_correct_merged" if d["cls"] == "merged" else "endo_correct_mates"] += 1
                k["endo_correct_q25"] += mq >= 25
            elif d["outcome"] == "wrong":
                k["endo_wrong"] += 1
                k["endo_wrong_q25"] += mq >= 25
            if B is not None and key in B and B[key]["outcome"] == "correct":
                k["bwa_correct"] += 1
                k["bwa_lost"] += d["outcome"] == "unmapped"
                # moved: placed elsewhere, unless both sides give MAPQ 0 (an equal-score repeat copy, picked at random)
                k["bwa_moved"] += d["outcome"] == "wrong" and (mq > 0 or int(B[key]["mapq"]) > 0)
        elif d["src"] in fp:
            k["fp_n"] += 1
            if d["outcome"] != "unmapped":
                k["fp_mapped"] += 1
                k["fp_q25"] += mq >= 25
    if B is None:
        for c in ("bwa_correct", "bwa_lost", "bwa_moved"):
            k[c] = None
    enc = lambda bins: ";".join("%s=%s" % (b, ":".join(map(str, v))) for b, v in bins.items())
    k["len_bins"], k["dmg_bins"] = enc(lb), enc(db)
    if not k["endo_n"]:
        for c in list(k):
            if c.startswith(("endo_", "bwa_")) or c.endswith("_bins"):
                k[c] = None
    if not k["fp_n"]:
        for c in ("fp_n", "fp_mapped", "fp_q25"):
            k[c] = None
    return k


def row(a):
    if a.header:
        print("\t".join(COLS))
        return
    times = [read_time(t) for t in a.times]
    best = min(times, key=lambda t: t[1])
    v = {c: None for c in COLS}
    v.update(step=a.step, kind=a.kind, date=datetime.date.today().isoformat(), bin=a.bin, opts=a.opts,
             group=a.group, dataset=a.dataset, reads=a.reads, cpu_s="%.2f" % best[1],
             cpu_s_max="%.2f" % max(t[1] for t in times), wall_s="%.2f" % best[0], rss_mb="%.1f" % (best[2] / 1024),
             ms_per_read="%.4f" % (1000 * best[1] / a.reads), reps_identical=a.identical, records_md5=a.records,
             threads=a.threads)
    v.update(parse_log(a.log))
    v.update(accuracy(a.per_read, a.bwa_per_read, a.endo, a.fp))
    print("\t".join("-" if v[c] is None else str(v[c]) for c in COLS))


# ---------------------------------------------------------------- merge
def read_tsv(path):
    rows = []
    if os.path.exists(path):
        with open(path) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            for line in f:
                if line.strip():
                    rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return rows


def merge(a):
    """replace the (step, dataset) rows present in NEW; rows of other datasets of the same step stay,
    so a run on some groups only (e.g. CHR21=0 DATASETS="") keeps the step's other rows"""
    old, new = read_tsv(a.steps), read_tsv(a.new)
    fresh = OrderedDict(((r["step"], r["dataset"]), r) for r in new)
    # a re-run replaces its rows in place, so the step keeps its place in the order
    rows = [fresh.pop((r["step"], r["dataset"]), r) for r in old]
    for r in fresh.values():
        # rows of new datasets go after the last row of their step (or at the end)
        pos = max((i for i, x in enumerate(rows) if x["step"] == r["step"]), default=len(rows) - 1)
        rows.insert(pos + 1, r)
    with open(a.steps, "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(r.get(c, "-") for c in COLS) + "\n")


# ---------------------------------------------------------------- report
def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def parse_bins(x):
    """'b=n:c:c25:w;...' -> OrderedDict(bin -> [n, c, c25, w]) (None if absent)"""
    if not x or x == "-":
        return None
    return OrderedDict((b, [int(v) for v in vals.split(":")]) for b, vals in (f.split("=") for f in x.split(";")))


def agg(rows, datasets=None):
    """sum of the numeric columns over the rows of one step (max for rss, min-CPU wall summed)"""
    s = {}
    for c in ("len_bins", "dmg_bins"):
        tot = None
        for r in rows:
            b = parse_bins(r.get(c)) if datasets is None or r["dataset"] in datasets else None
            if b is None:
                continue
            if tot is None:
                tot = OrderedDict((k, [0, 0, 0, 0]) for k in b)
            for k, v in b.items():
                tot[k] = [x + y for x, y in zip(tot.get(k, [0, 0, 0, 0]), v)]
        s[c] = tot
    for c in NUMERIC:
        vals = [num(r.get(c)) for r in rows if datasets is None or r["dataset"] in datasets]
        vals = [x for x in vals if x is not None]
        if not vals:
            s[c] = None
        elif c == "rss_mb":
            s[c] = max(vals)
        else:
            s[c] = sum(vals)
    ident = [r.get("reps_identical", "-") for r in rows if datasets is None or r["dataset"] in datasets]
    # "-": a single run per dataset, nothing to compare
    s["reps_identical"] = "-" if all(x in ("-", "") for x in ident) else "yes" if all(x in ("yes", "-") for x in ident) else "NO"
    return s


def f_int(x):
    return "-" if x is None else "{:,}".format(int(round(x)))


def f_m(x, d=1):
    return "-" if x is None else "%.*f" % (d, x / 1e6)


def f_k(x):
    return "-" if x is None else "%.1f" % (x / 1e3)


def pct(new, old):
    if new is None or old is None or old == 0:
        return ""
    return "%+.0f%%" % (100.0 * (new - old) / old)


def diff(new, old):
    if new is None or old is None:
        return ""
    d = int(round(new - old))
    return "%+d" % d if d else "="


def ratio(new, ref):
    if new is None or ref is None or ref == 0:
        return "-"
    return "%.2fx" % (new / ref)


def pp(new, old):
    """difference of two fractions in percentage points"""
    if new is None or old is None:
        return ""
    d = 100.0 * (new - old)
    return "%+.1f" % d if abs(d) >= 0.05 else "="


def report_chr1(w, a, present, A, ref, kind, prev_of, same, steps, by, g="chr1"):
    """a genome group (hg38, chr1): speed and accuracy side by side, engine counters, length and damage
    bins; with split runs (datasets *_endo / *_decoy) also the ms/read of the endogenous and decoy reads"""
    mol = a.hg38_molecules if g == "hg38" else a.chr1_molecules
    nrep = (a.hg38_reps if g == "hg38" else a.chr1_reps) or 1
    thr = sorted({r.get("threads", "-") for s in present for r in by[(s, g)]} - {"-", None, ""})
    dsets = {r["dataset"] for s in present for r in by[(s, g)]}
    split = any(d.endswith("_endo") for d in dsets)
    w("Each damage level holds the reads of the same %s molecules (the first of the shuffled pool of"
      % ("{:,}".format(mol) if mol else "N"))
    w("300,000: about 45%% endogenous %s, 50%% bacterial (C. coli, E. coli), 5%% random sequence), so the set"
      % ("hg38 (every chromosome of the primary assembly)" if g == "hg38" else "chr1"))
    if split:
        w("is a random subsample. Its endogenous and its decoy reads (merged reads and unmerged pairs) are aligned in two")
        w("runs at `-t %s` (bwa: `aln -b` + `samse`/`sampe` at the same thread count, each loading the index), whose"
          % ("/".join(thr) or "6"))
        w("sums are shown, so that the CPU per endogenous and per decoy read is measured (%s). Decoys = bacterial +"
          % ("one run" if nrep == 1 else "the least of %d runs" % nrep))
        w("random reads.")
    else:
        w("is a random subsample; merged reads and unmerged pairs are aligned in one run at `-t %s` (bwa: `aln -b`"
          % ("/".join(thr) or "6"))
        w("+ `samse`/`sampe` at the same thread count). Decoys = bacterial + random reads.")
    w("")
    tot = lambda y: None if y is None or y["endo_correct_merged"] is None else y["endo_correct_merged"] + (y["endo_correct_mates"] or 0)
    frac = lambda y: None if y is None or tot(y) is None or not y["endo_n"] else tot(y) / y["endo_n"]
    part = lambda s, suf: agg(by[(s, g)], {d for d in dsets if d.endswith(suf)})
    mspr = lambda y: 1000 * y["cpu_s"] / y["reads"] if y and y["cpu_s"] is not None and y["reads"] else None
    f_ms = lambda v, d=3: "-" if v is None else "%.*f" % (d, v)
    E = {s: mspr(part(s, "_endo")) for s in present} if split else {}
    D = {s: mspr(part(s, "_decoy")) for s in present} if split else {}
    rs = next((s for s in present if kind[s] == "bwa"), None)
    ms_hdr = "ms/read | ms/read endogenous | vs bwa | ms/read decoy | vs bwa" if split else "ms/read"
    w("| step | CPU s | Δ prev | vs bwa | %s | wall s | peak RSS MB | endogenous correct | %% | Δ prev | vs bwa | correct MAPQ >= 25 | vs bwa | bwa-correct lost | moved | wrong (MAPQ >= 25) | decoys mapped (MAPQ >= 25) | vs bwa | records = prev |" % ms_hdr)
    w("|---|---:|---:|---:|%s---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|" % ("---:|" * (5 if split else 1)))
    for s in present:
        x, p = A[s], A.get(prev_of(s)) if s in steps else None
        ms = f_ms(mspr(x))
        if split:
            ms = "%s | %s | %s | %s | %s" % (ms, f_ms(E[s]), ratio(E[s], rs and E[rs]), f_ms(D[s]), ratio(D[s], rs and D[rs]))
        w("| %s | %.1f | %s | %s | %s | %.1f | %.0f | %s | %s | %s | %s | %s | %s | %s | %s | %s (%s) | %s (%s) | %s | %s |" % (
            s + tag(kind[s]), x["cpu_s"], pct(x["cpu_s"], p and p["cpu_s"]),
            ratio(x["cpu_s"], ref and ref["cpu_s"]), ms, x["wall_s"], x["rss_mb"], f_int(tot(x)),
            "-" if frac(x) is None else "%.2f" % (100 * frac(x)), diff(tot(x), tot(p)), diff(tot(x), tot(ref)),
            f_int(x["endo_correct_q25"]), diff(x["endo_correct_q25"], ref and ref["endo_correct_q25"]),
            f_int(x["bwa_lost"]), f_int(x["bwa_moved"]), f_int(x["endo_wrong"]), f_int(x["endo_wrong_q25"]),
            f_int(x["fp_mapped"]), f_int(x["fp_q25"]), diff(x["fp_mapped"], ref and ref["fp_mapped"]), same(s, g)))
    w("")
    w("Engine counters (summed over the %s):" % ("eight runs" if split else "four sets"))
    w("")
    w("| step | reads | expanded M | text rows M | verified k | row sets M | rows filtered M | -m aborts | > -m candidates (sampled) | runs identical |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for s in present:
        x = A[s]
        w("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            s + tag(kind[s]), f_int(x["reads"]), f_m(x["popped"]), f_m(x["located"], 2),
            f_k(x["verified"]), f_m(x["row_pops"]), f_m(x["rows_filtered"], 2), f_int(x["aborted"]), f_int(x["sampled"]),
            x["reps_identical"] if kind[s] != "bwa" else "-"))
    w("")
    for col, label in (("len_bins", "effective read length (merged read = molecule; mate = min(read, molecule))"),
                       ("dmg_bins", "damage events inside the read")):
        bins = None
        for s in present:
            if A[s][col]:
                bins = list(A[s][col])
                break
        if not bins:
            continue
        n = A[present[0]][col]
        w("Endogenous records by %s: correct %% / correct at MAPQ >= 25 %%, and (in brackets) the correct %% against bwa"
          " in percentage points:" % label)
        w("")
        w("| step | " + " | ".join("%s (n=%s)" % (b, f_int(n[b][0]) if n and b in n else "-") for b in bins) + " |")
        w("|---|" + "---:|" * len(bins))
        for s in present:
            B, R = A[s][col], ref and ref[col]
            cells = []
            for b in bins:
                v = B.get(b) if B else None
                if not v or not v[0]:
                    cells.append("-")
                    continue
                c = v[1] / v[0]
                rv = R.get(b) if R else None
                rc = rv[1] / rv[0] if rv and rv[0] else None
                cells.append("%.1f / %.1f%s" % (100 * c, 100 * v[2] / v[0],
                                                "" if kind[s] == "bwa" or rc is None else " (%s)" % pp(c, rc)))
            w("| %s | %s |" % (s + tag(kind[s]), " | ".join(cells)))
        w("")


def tag(kind):
    """label suffix: a check row confirms a step; a mode row is an option preset measured on a step's binary
    (both are skipped as the previous step of the next row)"""
    return {"check": " *(check)*", "mode": " *(mode)*"}.get(kind, "")


def report_summary(w, order, by, kind, bwa, steps, prev_of):
    """one row per step (check rows left out): CPU and endogenous correct of every group, against the
    previous step and against bwa, and the decoys mapped at MAPQ >= 25"""
    groups = [g for g in GROUPS if any((s, g) in by for s in order)]
    if not groups:
        return
    tot = lambda y: None if y is None or y["endo_correct_merged"] is None else y["endo_correct_merged"] + (y["endo_correct_mates"] or 0)
    A = {(s, g): agg(by[(s, g)]) for s in order for g in groups if (s, g) in by}
    short = {"hg38": "hg38", "chr1": "chr1", "rcrs": "rCRS damaged", "perfect": "rCRS perfect", "chr21": "chr21"}
    w("## Summary")
    w("")
    w("Per group: CPU s (Δ previous step, × bwa) / endogenous records correct (Δ previous step, ± bwa) / decoys")
    w("mapped at MAPQ >= 25. Details and definitions in the group sections below.")
    w("")
    w("| step | " + " | ".join(short[g] for g in groups) + " |")
    w("|---|" + "---:|" * len(groups))
    for s in order:
        if kind[s] == "check":
            continue
        p = prev_of(s) if s in steps else None
        cells = []
        for g in groups:
            x = A.get((s, g))
            if x is None or x["cpu_s"] is None:
                cells.append("-")
                continue
            px = A.get((p, g)) if p else None
            ref = A.get((bwa[0], g)) if bwa else None
            d_cpu = pct(x["cpu_s"], px and px["cpu_s"])
            d_cor = diff(tot(x), tot(px))
            cells.append("%.1f s (%s%s) / %s (%s%s) / %s" % (
                x["cpu_s"], d_cpu + ", " if d_cpu else "", ratio(x["cpu_s"], ref and ref["cpu_s"]), f_int(tot(x)),
                d_cor + ", " if d_cor else "", "bwa" if kind[s] == "bwa" else diff(tot(x), tot(ref)) + " bwa",
                f_int(x["fp_q25"])))
        w("| %s | %s |" % (s + tag(kind[s]), " | ".join(cells)))
    w("")


def report_index(w, a, order, binsha):
    if not a.index or not os.path.exists(a.index):
        return
    rows = read_tsv(a.index)
    if not rows:
        return
    names = {}
    for s in order:
        names.setdefault(binsha[s], []).append(s)
    w("## Index builds")
    w("")
    w("`brewery index` with the binary of each step (`work/steps/idx/<sha>`; hg38: `bench/hg38/index.sh`, SA interval 8;")
    w("one thread) and `bwa index` (bwtsw). Size: all files the aligner reads (brewery: .pac/.ann/.amb + .rybwt/.rysa/.ryhi;")
    w("hg38's .pac/.ann/.amb are hard links to bwa's, counted for both):")
    w("")
    w("| index | used by | reference | wall s | CPU s | peak RSS MB | size MB |")
    w("|---|---|---|---:|---:|---:|---:|")
    for r in sorted(rows, key=lambda r: (r["ref"], r["bin"] != "bwa", r["bin"])):
        label = "bwa index" if r["bin"] == "bwa" else "brewery " + r["bin"]
        used = "bwa_adna" if r["bin"] == "bwa" else ", ".join(names.get(r["bin"], [])) or "-"
        w("| %s | %s | %s | %s | %s | %s | %s |" % (label, used, r["ref"], r["wall_s"], r["cpu_s"], r["rss_mb"], r["size_mb"]))
    w("")


def report(a):
    rows = read_tsv(a.steps)
    order = list(OrderedDict.fromkeys(r["step"] for r in rows))
    by = {}
    for r in rows:
        by.setdefault((r["step"], r["group"]), []).append(r)
    kind = {r["step"]: r["kind"] for r in rows}
    opts = {r["step"]: r["opts"] for r in rows}
    binsha = {r["step"]: r["bin"] for r in rows}
    date = {r["step"]: r["date"] for r in rows}
    bwa = [s for s in order if kind[s] == "bwa"]
    steps = [s for s in order if kind[s] != "bwa"]
    o = []
    w = o.append
    w("# BreWeRY step benchmark")
    w("")
    w("Generated by `bench/run_steps.sh` from `work/steps/steps.tsv` (do not edit by hand). Every step of the")
    w("speed plan (STATUS.md §8) is measured with the same command, datasets, metrics and machine:")
    w("")
    w("```")
    w("bash bench/run_steps.sh STEP_LABEL [BREWERY_BIN] [extra aln options]")
    w("```")
    w("")
    w("* **Command:** `brewery aln -t 4 -n 0.01 -o 2 -l 16500 [extra]` (hg38, chr1: `-t 6`) on an index the step's")
    w("  binary built (`work/steps/idx/<binary sha>`; hg38: the prebuilt `data/ref/hg38_full/hg38_primary.brewery`,")
    w("  see Index builds); hg38, chr1 and rCRS sets are given as `reads.bam` (merged reads and pairs in one run).")
    w("* **Speed:** CPU = user + sys of the whole process, the least of two runs (`max` column: the other run; chr1:")
    w("  %s; hg38: %s); wall and peak RSS of that run. Search counters from the engine summary: entries expanded, rows"
      % tuple("one run" if (r or 1) == 1 else "the least of %d runs" % r for r in (a.chr1_reps, a.hg38_reps)))
    w("  continued on the text (each one located), candidate positions verified; with `--hi-rows`, entries")
    w("  with row sets and rows filtered before locating.")
    w("* **Accuracy against the simulation truth** (`bench/eval_gargammel.py`, tolerance 10 bp; chr21: the")
    w("  `bench/eval_sam.py` rules): endogenous reads correct (merged reads and mates), wrong placements, and")
    w("  decoys mapped (hg38, chr1: bacterial + random reads; rCRS: bacterial reads; chr21: bacterial + random reads),")
    w("  in total and at MAPQ >= 25.")
    w("  **Lost / moved:** endogenous reads that bwa places correctly (`bwa aln -n 0.01 -o 2 -l 16500`; rCRS: the stored")
    w("  `work/rcrs_bench/results/bwa_adna` alignments; hg38, chr1, chr21: `work/steps/bwa`) and that the step leaves unmapped /")
    w("  places elsewhere (with MAPQ > 0 on at least one side; both at MAPQ 0 is a random pick among equal repeat copies).")
    w("* **Records = prev:** every primary and secondary SAM record of every dataset of the group equals the previous")
    w("  step's (md5 of `samtools view`); *runs identical:* the two runs of the step wrote the same records.")
    w("* **Deltas:** `Δ prev` against the previous step (rows marked *check* or *mode* are skipped as references; a")
    w("  *mode* row measures an option preset such as `--fast`, which sets the aDNA options itself, on the")
    w("  binary of the step before it; brewery then runs with only the options listed), `vs bwa`")
    w("  against the bwa row of the same table. bwa is timed once per dataset at the same thread count (`aln` +")
    w("  `samse`/`sampe`).")
    w("")
    w("Steps:")
    w("")
    w("| step | kind | date | options beyond `-t 4 -n 0.01 -o 2 -l 16500` | binary (sha256) |")
    w("|---|---|---|---|---|")
    for s in order:
        extra = opts[s].replace("-n 0.01 -o 2 -l 16500", "").strip() or "-"
        w("| %s | %s | %s | `%s` | %s |" % (s, kind[s], date[s], extra, binsha[s]))
    w("")

    def prev_of(s):
        i = steps.index(s)
        for p in reversed(steps[:i]):
            if kind[p] == "step":
                return p
        return None

    def same(s, g):
        """records of every dataset of group g identical to those of the previous step"""
        p = prev_of(s) if s in steps else None
        if p is None or (p, g) not in by:
            return "-"
        old = {r["dataset"]: r.get("records_md5", "-") for r in by[(p, g)]}
        ok = all(r.get("records_md5", "-") not in ("-", "") and r["records_md5"] == old.get(r["dataset"]) for r in by[(s, g)])
        return "yes" if ok else "no"

    report_summary(w, order, by, kind, bwa, steps, prev_of)

    for g, title in GROUPS.items():
        present = [s for s in order if (s, g) in by]
        if not present:
            continue
        A = {s: agg(by[(s, g)]) for s in present}
        ref = A[bwa[0]] if bwa and bwa[0] in A else None
        w("## %s" % title)
        w("")
        if g in ("hg38", "chr1"):
            report_chr1(w, a, present, A, ref, kind, prev_of, same, steps, by, g)
            continue
        if g == "chr21":
            E = {s: agg(by[(s, g)], {"endo"}) for s in present}
            C = {s: agg(by[(s, g)], {"contam"}) for s in present}
            eref = E[bwa[0]] if ref else None
            cref = C[bwa[0]] if ref else None
            w("| step | CPU s | Δ prev | vs bwa | ms/read endogenous | vs bwa | ms/read contaminant | vs bwa | wall s | peak RSS MB | expanded M | text rows M | verified k | row sets M | rows filtered M | runs identical | records = prev |")
            w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|")
            for s in present:
                x, p = A[s], A.get(prev_of(s)) if s in steps else None
                e, c = E[s], C[s]
                me = 1000 * e["cpu_s"] / e["reads"] if e["cpu_s"] is not None else None
                mc = 1000 * c["cpu_s"] / c["reads"] if c["cpu_s"] is not None else None
                mer = 1000 * eref["cpu_s"] / eref["reads"] if eref else None
                mcr = 1000 * cref["cpu_s"] / cref["reads"] if cref else None
                w("| %s | %.1f | %s | %s | %.3f | %s | %.2f | %s | %.1f | %.0f | %s | %s | %s | %s | %s | %s | %s |" % (
                    s + tag(kind[s]), x["cpu_s"], pct(x["cpu_s"], p and p["cpu_s"]),
                    ratio(x["cpu_s"], ref and ref["cpu_s"]), me, ratio(me, mer), mc, ratio(mc, mcr), x["wall_s"],
                    x["rss_mb"], f_m(x["popped"]), f_m(x["located"], 2), f_k(x["verified"]), f_m(x["row_pops"]),
                    f_m(x["rows_filtered"], 2), x["reps_identical"] if kind[s] != "bwa" else "-", same(s, g)))
            w("")
            w("| step | endogenous correct | Δ prev | vs bwa | correct MAPQ >= 25 | bwa-correct lost | moved | wrong (MAPQ >= 25) | contaminants mapped (MAPQ >= 25) | Δ prev |")
            w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
            for s in present:
                x, p = A[s], A.get(prev_of(s)) if s in steps else None
                cor = x["endo_correct_merged"]
                w("| %s | %s | %s | %s | %s | %s | %s | %s (%s) | %s (%s) | %s |" % (
                    s + tag(kind[s]), f_int(cor), diff(cor, p and p["endo_correct_merged"]),
                    diff(cor, ref and ref["endo_correct_merged"]), f_int(x["endo_correct_q25"]), f_int(x["bwa_lost"]),
                    f_int(x["bwa_moved"]), f_int(x["endo_wrong"]), f_int(x["endo_wrong_q25"]), f_int(x["fp_mapped"]),
                    f_int(x["fp_q25"]), diff(x["fp_mapped"], p and p["fp_mapped"])))
            w("")
            continue
        w("| step | CPU s | Δ prev | vs bwa | wall s | peak RSS MB | expanded M | text rows M | verified k | row sets M | rows filtered M | -m aborts | runs identical | records = prev |")
        w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|")
        for s in present:
            x, p = A[s], A.get(prev_of(s)) if s in steps else None
            w("| %s | %.1f | %s | %s | %.1f | %.0f | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                s + tag(kind[s]), x["cpu_s"], pct(x["cpu_s"], p and p["cpu_s"]),
                ratio(x["cpu_s"], ref and ref["cpu_s"]), x["wall_s"], x["rss_mb"], f_m(x["popped"]),
                f_m(x["located"], 2), f_k(x["verified"]), f_m(x["row_pops"]), f_m(x["rows_filtered"], 2),
                f_int(x["aborted"]), x["reps_identical"] if kind[s] != "bwa" else "-", same(s, g)))
        w("")
        w("| step | endogenous correct: merged | mates | Δ prev | vs bwa | correct MAPQ >= 25 | bwa-correct lost | moved | wrong (MAPQ >= 25) | bacterial FP (MAPQ >= 25) | Δ prev |")
        w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for s in present:
            x, p = A[s], A.get(prev_of(s)) if s in steps else None
            tot = lambda y: None if y is None or y["endo_correct_merged"] is None else y["endo_correct_merged"] + (y["endo_correct_mates"] or 0)
            w("| %s | %s | %s | %s | %s | %s | %s | %s | %s (%s) | %s (%s) | %s |" % (
                s + tag(kind[s]), f_int(x["endo_correct_merged"]),
                f_int(x["endo_correct_mates"]), diff(tot(x), tot(p)), diff(tot(x), tot(ref)), f_int(x["endo_correct_q25"]),
                f_int(x["bwa_lost"]), f_int(x["bwa_moved"]), f_int(x["endo_wrong"]), f_int(x["endo_wrong_q25"]),
                f_int(x["fp_mapped"]), f_int(x["fp_q25"]), diff(x["fp_mapped"], p and p["fp_mapped"])))
        w("")

    report_index(w, a, order, binsha)
    w("## Per dataset")
    w("")
    w("| dataset | step | CPU s | Δ prev | wall s | peak RSS MB | expanded M | verified k | correct (merged + mates) | lost | moved | wrong | decoys mapped (MAPQ >= 25) |")
    w("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    dsets = list(OrderedDict.fromkeys(r["dataset"] for r in rows))
    for d in dsets:
        R = {r["step"]: r for r in rows if r["dataset"] == d}
        for s in order:
            if s not in R:
                continue
            r = R[s]
            p = R.get(prev_of(s)) if s in steps else None
            cor = None if num(r["endo_correct_merged"]) is None else num(r["endo_correct_merged"]) + (num(r["endo_correct_mates"]) or 0)
            w("| %s | %s | %s | %s | %s | %.0f | %s | %s | %s | %s | %s | %s | %s (%s) |" % (
                d, s, r["cpu_s"], pct(num(r["cpu_s"]), p and num(p["cpu_s"])), r["wall_s"], num(r["rss_mb"]),
                f_m(num(r["popped"])), f_k(num(r["verified"])), f_int(cor), f_int(num(r["bwa_lost"])),
                f_int(num(r["bwa_moved"])), f_int(num(r["endo_wrong"])), f_int(num(r["fp_mapped"])), f_int(num(r["fp_q25"]))))
    w("")
    with open(a.out, "w") as f:
        f.write("\n".join(o))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("chr21-eval")
    p.add_argument("sam")
    p.add_argument("out")
    p.add_argument("--tol", type=int, default=10)
    p = sub.add_parser("row")
    p.add_argument("--header", action="store_true")
    for o in ("step", "group", "dataset", "bin", "opts", "log", "per_read", "bwa_per_read", "records"):
        p.add_argument("--" + o.replace("_", "-"), dest=o, default=None)
    p.add_argument("--reads", type=int, default=0)
    p.add_argument("--threads", default=None)
    p.add_argument("--times", nargs="+", default=[])
    p.add_argument("--endo", default="mt")
    p.add_argument("--fp", default="bact")
    p.add_argument("--identical", default="-")
    p.add_argument("--kind", default="step", choices=["step", "check", "mode", "bwa"])
    p = sub.add_parser("merge")
    p.add_argument("steps")
    p.add_argument("new")
    p = sub.add_parser("report")
    p.add_argument("steps")
    p.add_argument("out")
    p.add_argument("--index", default=None, help="index build table (run_steps.sh: OUT/index.tsv)")
    p.add_argument("--chr1-molecules", dest="chr1_molecules", type=int, default=None)
    p.add_argument("--chr1-reps", dest="chr1_reps", type=int, default=None)
    p.add_argument("--hg38-molecules", dest="hg38_molecules", type=int, default=None)
    p.add_argument("--hg38-reps", dest="hg38_reps", type=int, default=None)
    a = ap.parse_args()
    {"chr21-eval": chr21_eval, "row": row, "merge": merge, "report": report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())

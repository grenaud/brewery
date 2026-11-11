#!/usr/bin/env python3
"""Markdown tables of a run_engine_validation.sh result directory (for docs/STATUS.md).

  python3 -I tools/validate/status_tables.py [work/validate]

Reads <dir>/summary.tsv and the per-dataset reports (a_default.txt, a_compat.txt, b_compat.txt,
c_superset.txt, bwa.eval.txt, brewery.eval.txt) and prints four tables: (a) against the oracle,
(b) --bwa-compat against bwa, (c) the superset and accuracy against the simulation truth, and the
CPU times.
"""
import os
import re
import sys

BENIGN = {"both_unmapped", "best_locus", "x0_tie_alt", "x1_tie_alt", "mapq_tie_alt"}


def categories(path):
    """category -> count from a compare.py / pair_compare.py report."""
    out = {}
    with open(path) as fh:
        for line in fh:
            m = re.match(r"^([a-z_0-9]+)\s+(\d+)(\s|$)", line)
            if m:
                out[m.group(1)] = int(m.group(2))
    return out


def agreement(path):
    with open(path) as fh:
        for line in fh:
            m = re.search(r"agreement among reads at a best locus \((\d+)\): score (\d+), X0 (\d+), X1 (\d+), MAPQ (\d+)", line)
            if m:
                return [int(x) for x in m.groups()]
    return None


def summary_line(path):
    with open(path) as fh:
        for line in fh:
            if line.startswith("# summary"):
                return line
    return ""


def pct(line, key):
    m = re.search(key, line)
    return m.groups() if m else None


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "work/validate"
    rows = []
    with open(os.path.join(d, "summary.tsv")) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))

    print("(a) BreWeRY against the oracle (compare.py --strict; locus-level X0/X1/MAPQ)\n")
    print("| dataset | reads | default: mapped | score/X0/X1/MAPQ equal | discrepancies | compat: mapped | equal | discrepancies |")
    print("|---|---:|---:|---|---:|---:|---|---:|")
    for r in rows:
        w = os.path.join(d, r["dataset"])
        cells = [r["dataset"], r["reads"]]
        for mode in ("default", "compat"):
            ag = agreement(os.path.join(w, "a_%s.txt" % mode))
            cats = categories(os.path.join(w, "a_%s.txt" % mode))
            bad = sum(v for k, v in cats.items() if k not in BENIGN)
            equal = "all" if ag and len(set(ag)) == 1 else "/".join(map(str, ag[1:])) if ag else "?"
            cells += [str(ag[0]) if ag else "?", equal, str(bad)]
        print("| " + " | ".join(cells) + " |")

    print("\n(b) BreWeRY --bwa-compat against bwa aln + samse (pair_compare.py compat)\n")
    print("| dataset | both mapped | bwa only | BreWeRY only | same position | same CIGAR/MD/NM/XM/XO/XG | X0/X1/MAPQ equal | explained differences | unexplained |")
    print("|---|---:|---:|---:|---:|---:|---:|---|---:|")
    for r in rows:
        c = categories(os.path.join(d, r["dataset"], "b_compat.txt"))
        expl = []
        for k, label in (("brewery_only_junction", "junction (BreWeRY maps, bwa's hit crosses the origin)"),
                         ("tie_choice", "tie choice"), ("span_vs_locus", "span vs locus"),
                         ("bwa_sa_dedup", "bwa SA dedup"), ("junction_counts", "junction counts")):
            if c.get(k):
                expl.append("%d %s" % (c[k], label))
        unexpl = c.get("position_unexplained", 0) + c.get("alignment_differs", 0) + c.get("counts_unexplained", 0) + \
            c.get("bwa_only", 0) + c.get("brewery_only", 0)
        print("| %s | %d | %d | %d | %d | %d | %d | %s | %d |" % (
            r["dataset"], c.get("both_mapped", 0), c.get("bwa_only", 0),
            c.get("brewery_only", 0) + c.get("brewery_only_junction", 0), c.get("same_position", 0),
            c.get("same_alignment", 0), c.get("counts_agree", 0), "; ".join(expl) or "none", unexpl))

    print("\n(c) Superset and accuracy against the gargammel truth (default mode; pair_compare.py superset,"
          " bench/eval_gargammel.py, tolerance 10 bp)\n")
    print("| dataset | bwa mapped | BreWeRY mapped | lost | BreWeRY only: mt correct / wrong | BreWeRY only: bact / NuMT | mt correct bwa -> BreWeRY | bact FP bwa -> BreWeRY | NuMT mapped bwa -> BreWeRY |")
    print("|---|---:|---:|---:|---|---|---|---|---|")
    for r in rows:
        w = os.path.join(d, r["dataset"])
        sup = open(os.path.join(w, "c_superset.txt")).read()
        lost = int(re.search(r"mapped by bwa only: (\d+)", sup).group(1))
        only = re.search(r"mapped by BreWeRY only: (\d+) = (.*)", sup)
        parts = dict((k, int(v)) for v, k in (p.split()[::-1] for p in only.group(2).split(", "))) if only and only.group(2) else {}
        mt = re.search(r"mt reads mapped by BreWeRY only: (\d+) correct, (\d+) wrong", sup)
        b, s = summary_line(os.path.join(w, "bwa.eval.txt")), summary_line(os.path.join(w, "brewery.eval.txt"))
        mtc = lambda line: pct(line, r"mt correct ([0-9.]+)%")[0]
        bfp = lambda line: pct(line, r"bact FP (\d+)/")[0]
        nfp = lambda line: pct(line, r"numt FP (\d+)/")[0]
        print("| %s | %s | %s | %d | %s / %s | %d / %d | %s%% -> %s%% | %s -> %s | %s -> %s |" % (
            r["dataset"], r["bwa_mapped"], r["brewery_mapped"], lost, mt.group(1) if mt else 0, mt.group(2) if mt else 0,
            parts.get("bact", 0), parts.get("numt", 0), mtc(b), mtc(s), bfp(b), bfp(s), nfp(b), nfp(s)))

    print("\nCPU seconds (user, 4 threads, -n 0.01 -o 2 -l 16500; bwa = aln + samse)\n")
    print("| dataset | reads | BreWeRY default | BreWeRY --bwa-compat | bwa | default / bwa |")
    print("|---|---:|---:|---:|---:|---:|")
    for r in rows:
        try:
            ratio = "%.1fx" % (float(r["brewery_cpu"]) / float(r["bwa_cpu"]))
        except (ValueError, ZeroDivisionError, KeyError):
            ratio = "?"
        print("| %s | %s | %s | %s | %s | %s |" % (r["dataset"], r["reads"], r.get("brewery_cpu", "?"),
                                                 r.get("compat_cpu", "?"), r.get("bwa_cpu", "?"), ratio))


if __name__ == "__main__":
    main()

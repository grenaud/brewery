#!/usr/bin/env python3
"""summarize.py --results DIR [--mapq 25] [--tsv-prefix DIR/summary]

Markdown summary of every <label>/<dataset>/counts.tsv (eval_gargammel.py cubes) and
timings.tsv under a run_rcrs.sh results directory (stdlib only; python3 -I).

Tables: (1) overall per dataset x aligner (endogenous mt records: mapped / correct / wrong,
false positives from bacteria and NuMTs, at MAPQ>=0 and MAPQ>=--mapq, time); (2) mt correct
fraction per read class; (3) mt merged reads by effective length bin; (4) mt merged reads by
number of damage events in the read; (5) molecules crossing the rCRS origin.
Also writes <prefix>_overall.tsv, _len.tsv and _dmg.tsv.
"""
import argparse
import glob
import os
from collections import defaultdict

LEN_ORDER = ["<30", "30-39", "40-49", "50-69", "70+"]
DMG_ORDER = ["0", "1", "2", "3", "4", "5+"]
MAPQ_LO = {"0": 0, "1-19": 1, "20-24": 20, "25-29": 25, "30-36": 30, "37+": 37}
DMG_RANK = {"none": 0, "single": 1, "dmid": 2, "dhigh": 3, "extreme": 4, "ssextreme": 5}
LD_RANK = {"vi": 0, "ch": 1}


def ds_key(d):
    p = d.split("_")
    perfect = p[0] == "perfect"
    if perfect:
        p = p[1:]
    return (perfect, LD_RANK.get(p[0], 9), DMG_RANK.get("_".join(p[1:]), 9), d)


def al_key(a):
    order = {"bwa_adna": 0, "bwa_default": 1, "bwa_anc": 2}
    return (order.get(a, 5), a)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True)
    ap.add_argument("--mapq", type=int, default=25)
    ap.add_argument("--tsv-prefix", default=None)
    a = ap.parse_args()
    pref = a.tsv_prefix or os.path.join(a.results, "summary")

    cube = defaultdict(int)  # (ds, al, src, cls, len, dmg, wrap, outcome, mapq) -> n
    for f in glob.glob(os.path.join(a.results, "*", "*", "counts.tsv")):
        with open(f) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = line.rstrip("\n").split("\t")
                if r[0] == "dataset":
                    continue
                cube[tuple(r[:9])] += int(r[9])
    times = defaultdict(lambda: [0.0, 0.0, 0])  # (al, ds) -> wall, cpu, maxrss
    for f in glob.glob(os.path.join(a.results, "*", "*", "timings.tsv")):
        with open(f) as fh:
            for line in fh:
                r = line.rstrip("\n").split("\t")
                if len(r) < 7:
                    continue
                t = times[(r[0], r[1])]
                t[0] += float(r[3])
                t[1] += float(r[4]) + float(r[5])
                t[2] = max(t[2], int(r[6]))
    dss = sorted({k[0] for k in cube}, key=ds_key)
    als = sorted({k[1] for k in cube}, key=al_key)

    def S(pred, t=0):
        n = m = c = 0
        for k, v in cube.items():
            if not pred(k):
                continue
            n += v
            if k[7] != "unmapped" and MAPQ_LO[k[8]] >= t:
                m += v
                if k[7] == "correct":
                    c += v
        return n, m, c

    pct = lambda x, n: ("%.2f" % (100.0 * x / n)) if n else "-"
    out = []
    q = a.mapq
    out.append("# rCRS benchmark summary (`%s`)\n" % a.results)
    out.append("Percentages are of all primary records of that source/class; `correct` = mapped to the true "
               "contig and strand with start or end within the tolerance (circular-aware); `wrong` = mapped "
               "elsewhere; FP = decoy records (C. coli `bact`, hg38 NuMT `numt`) mapped anywhere. "
               "`excl. adapter pairs` leaves out mates of unmerged pairs whose molecule is shorter than the read "
               "(they still carry adapter; mostly ART indel errors that prevented merging; no end-to-end aligner maps them). "
               "NuMT reads come from hg38 regions 90-100% identical to rCRS, so with an mtDNA-only reference many are "
               "indistinguishable from mt reads: `numt FP` rises with sensitivity and is not a specificity score here. "
               "Time = sum over the aligner's steps (bwa: aln -0/-1/-2 + samse + sampe), CPU = user+sys.\n")
    out.append("## 1. Overall (all mt records: merged reads + both mates of unmerged pairs)\n")
    hdr = ["dataset", "aligner", "mt n", "mapped %", "correct %", "correct % excl. adapter pairs", "wrong",
           "correct %% q%d" % q, "wrong q%d" % q,
           "bact FP", "bact FP q%d" % q, "numt FP", "numt FP q%d" % q, "wall s", "CPU s", "max RSS MB"]
    out.append("| " + " | ".join(h.replace("%%", "%") for h in hdr) + " |")
    out.append("|" + "---|" * len(hdr))
    rows_tsv = []
    for ds in dss:
        for al in als:
            mt = lambda k: k[0] == ds and k[1] == al and k[2] == "mt"
            n, m, c = S(mt)
            if n == 0:
                continue
            _, mq, cq = S(mt, q)
            bn, bm, _ = S(lambda k: k[0] == ds and k[1] == al and k[2] == "bact")
            _, bmq, _ = S(lambda k: k[0] == ds and k[1] == al and k[2] == "bact", q)
            nn, nm, _ = S(lambda k: k[0] == ds and k[1] == al and k[2] == "numt")
            _, nmq, _ = S(lambda k: k[0] == ds and k[1] == al and k[2] == "numt", q)
            # mappable mt records: without mates of unmerged pairs that still contain adapter (pair_adapter)
            na, _, ca = S(lambda k: mt(k) and k[3] != "pair_adapter")
            t = times.get((al, ds), [0, 0, 0])
            row = [ds, al, n, pct(m, n), pct(c, n), pct(ca, na), m - c, pct(cq, n), mq - cq, "%d/%d" % (bm, bn), bmq,
                   "%d/%d" % (nm, nn), nmq, "%.1f" % t[0], "%.1f" % t[1], "%.0f" % (t[2] / 1024.0)]
            out.append("| " + " | ".join(str(x) for x in row) + " |")
            rows_tsv.append([ds, al, n, m, c, mq, cq, bn, bm, bmq, nn, nm, nmq, "%.2f" % t[0], "%.2f" % t[1], t[2], na, ca])
    with open(pref + "_overall.tsv", "w") as g:
        g.write("dataset\taligner\tmt_n\tmt_mapped\tmt_correct\tmt_mapped_q%d\tmt_correct_q%d\tbact_n\tbact_mapped\t"
                "bact_mapped_q%d\tnumt_n\tnumt_mapped\tnumt_mapped_q%d\twall_s\tcpu_s\tmaxrss_kb\tmt_noadapt_n\tmt_noadapt_correct\n"
                % (q, q, q, q))
        for r in rows_tsv:
            g.write("\t".join(str(x) for x in r) + "\n")

    out.append("\n## 2. mt correct % by read class (MAPQ>=0; n in parentheses)\n")
    classes = ["merged", "pair", "pair_adapter"]
    out.append("| dataset | aligner | " + " | ".join(classes) + " |")
    out.append("|---|---|" + "---|" * len(classes))
    for ds in dss:
        for al in als:
            cells = []
            for c in classes:
                n, m, cc = S(lambda k, c=c: k[0] == ds and k[1] == al and k[2] == "mt" and k[3] == c)
                cells.append("%s (%d)" % (pct(cc, n), n) if n else "-")
            if any(x != "-" for x in cells):
                out.append("| %s | %s | %s |" % (ds, al, " | ".join(cells)))

    for title, dim, order, fn in (("3. mt merged reads: correct % by effective read length (MAPQ>=0)", 4, LEN_ORDER, "_len.tsv"),
                                  ("4. mt merged reads: correct % by number of damage events in the read (MAPQ>=0)", 5, DMG_ORDER, "_dmg.tsv")):
        out.append("\n## %s\n" % title)
        out.append("| dataset | aligner | " + " | ".join(order) + " |")
        out.append("|---|---|" + "---|" * len(order))
        tsv = []
        for ds in dss:
            first = True
            for al in als:
                cells = []
                ns = []
                for b in order:
                    n, m, c = S(lambda k, b=b: k[0] == ds and k[1] == al and k[2] == "mt" and k[3] == "merged" and k[dim] == b)
                    cells.append(pct(c, n))
                    ns.append(n)
                    tsv.append([ds, al, b, n, m, c])
                if sum(ns) == 0:
                    continue
                if first:
                    out.append("| %s | *n* | %s |" % (ds, " | ".join(str(x) for x in ns)))
                    first = False
                out.append("| %s | %s | %s |" % (ds, al, " | ".join(cells)))
        with open(pref + fn, "w") as g:
            g.write("dataset\taligner\tbin\tn\tmapped\tcorrect\n")
            for r in tsv:
                g.write("\t".join(str(x) for x in r) + "\n")

    out.append("\n## 5. mt records from molecules crossing the rCRS origin (MAPQ>=0)\n")
    out.append("| dataset | aligner | n | mapped | correct |")
    out.append("|---|---|---|---|---|")
    for ds in dss:
        for al in als:
            n, m, c = S(lambda k: k[0] == ds and k[1] == al and k[2] == "mt" and k[6] == "wrap")
            if n:
                out.append("| %s | %s | %d | %d | %d |" % (ds, al, n, m, c))
    print("\n".join(out))


if __name__ == "__main__":
    main()

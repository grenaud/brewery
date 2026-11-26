#!/usr/bin/env python3
"""14_lost_reads.py -- why does bwa aln (aDNA settings) miss reads that BreWeRY places correctly?

    python3 -I 14_lost_reads.py [--paper DIR] [--out ../results/lost_reads.tsv] [--q 25]

For every dataset of the genomes of config.sh GENOMES (paperlib.py), the endogenous reads placed
correctly by BreWeRY (its default: the damage model estimated from the reads) at MAPQ >= q but
not by bwa aln -n 0.01 -o 2 -l 16500 are classified with the simulation truth, using the maximum
number of differences D(L) that bwa aln allows for a read of length L at -n 0.01
(bwa_cal_maxdiff: the smallest k with P(Poisson(0.02 L) > k) < 0.01):
  damage_only   divergence + sequencing errors <= D(L) < divergence + errors + damage: the read is
                over the budget only because of its damage events
  over_budget   divergence + sequencing errors > D(L) already
  within        all differences <= D(L) (bwa missed it for another reason: MAPQ, repeats, search limits)
Reads whose merged sequence has a different length than the molecule (an indel survived merging) are
counted as 'indel'.  The reverse set (bwa correct, BreWeRY not) is counted as well.
Column brewery_binary: the BreWeRY binary of the run (8fee691 = build-paper/brewery, the paper's;
609d0c4 = build/brewery, old: a WARNING lists those).
"""
import argparse
import glob
import gzip
import importlib.util
import math
import os
import re
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)


def maxdiff(L, err=0.02, thres=0.01):
    lam = L * err
    s = 0.0
    k = 0
    term = math.exp(-lam)
    while True:
        s += term
        if 1.0 - s < thres:
            return k
        k += 1
        term *= lam / k


def read_per_read(path, q):
    ok = {}
    with gzip.open(path, "rt") as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[2] == "endo":
                ok[f[0]] = f[7] == "correct" and int(f[8]) >= q
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "lost_reads.tsv"))
    ap.add_argument("--q", type=int, default=25)
    a = ap.parse_args()
    rows, prov = [], []
    # the nine datasets of each genome only (not the single-thread subsets st1_*, which have no dmg.fa.gz)
    dirs = [d for d in glob.glob(os.path.join(a.paper, "runs", "*", "*_div*_dmg*"))
            if C.keep(os.path.basename(os.path.dirname(d)))
            and re.match(r"%s_div(low|mid|high)_dmg(low|mid|high)$" % re.escape(os.path.basename(os.path.dirname(d))),
                         os.path.basename(d))]
    dirs.sort(key=lambda d: (C.GENOMES.index(os.path.basename(os.path.dirname(d))), os.path.basename(d)))
    for d in dirs:
        ds = os.path.basename(d)
        g = os.path.basename(os.path.dirname(d))
        pb, pw = os.path.join(d, "brewery", "per_read.tsv.gz"), os.path.join(d, "bwa_adna", "per_read.tsv.gz")
        if not (os.path.exists(pb) and os.path.exists(pw)):
            continue
        # giant sequoia ran on another machine; its damaged molecules (dmg.fa.gz) were not kept
        if not os.path.exists(os.path.join(a.paper, "sim", g, ds, "dmg.fa.gz")):
            print("14_lost_reads.py: %s %s skipped (no dmg.fa.gz)" % (g, ds))
            continue
        binary = C.brewery_binary(os.path.join(d, "brewery"))
        prov.append({"genome": g, "dataset": ds, "method": "brewery", "brewery_binary": binary})
        b, w = read_per_read(pb, a.q), read_per_read(pw, a.q)
        gain = {r for r in b if b[r] and not w.get(r)}
        loss = {r for r in w if w[r] and not b.get(r)}
        sim = os.path.join(a.paper, "sim", g, ds)
        truth = {}
        with gzip.open(os.path.join(sim, "truth.tsv.gz"), "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(h)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] in gain or f[0] in loss:
                    truth[f[0]] = (int(f[ix["n_mut"]]), int(f[ix["n_ct"]]) + int(f[ix["n_ga"]]))
        mol = {}
        name = None
        with gzip.open(os.path.join(sim, "dmg.fa.gz"), "rt") as fh:
            for line in fh:
                if line[0] == ">":
                    name = line[1:].strip()
                elif name in truth:
                    mol[name] = line.strip().upper()
        cls = {"gain": Counter(), "loss": Counter()}
        with gzip.open(os.path.join(sim, "merged.fq.gz"), "rt") as fh:
            while True:
                hdr = fh.readline()
                if not hdr:
                    break
                s = fh.readline().strip().upper()
                fh.readline()
                fh.readline()
                rid = re.sub(r"(/[12]|-\d+)$", "", hdr[1:].split()[0])
                if rid not in truth:
                    continue
                which = "gain" if rid in gain else "loss"
                m = mol[rid]
                if len(m) != len(s):
                    cls[which]["indel"] += 1
                    continue
                err = sum(1 for x, y in zip(s, m) if x != y)
                mut, dmg = truth[rid]
                D = maxdiff(len(s))
                if mut + err > D:
                    cls[which]["over_budget"] += 1
                elif mut + err + dmg > D:
                    cls[which]["damage_only"] += 1
                else:
                    cls[which]["within"] += 1
        rows.append((g, ds, binary, len(gain), cls["gain"]["damage_only"], cls["gain"]["over_budget"], cls["gain"]["within"],
                     cls["gain"]["indel"], len(loss), cls["loss"]["damage_only"], cls["loss"]["over_budget"],
                     cls["loss"]["within"], cls["loss"]["indel"]))
    with open(a.out, "w") as o:
        o.write("genome\tdataset\tbrewery_binary\tgained\tgained_damage_only\tgained_over_budget\tgained_within\tgained_indel\t"
                "lost\tlost_damage_only\tlost_over_budget\tlost_within\tlost_indel\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")
    print(open(a.out).read())
    C.warn_old_binary(prov, "14_lost_reads.py")


if __name__ == "__main__":
    main()

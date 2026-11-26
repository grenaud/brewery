#!/usr/bin/env python3
"""07_error_budget.py -- where do the read-reference differences come from?

    python3 -I 07_error_budget.py [--paper DIR] [--out ../results/error_budget.tsv]

For every dataset of the genomes of config.sh GENOMES (paperlib.py) and every endogenous merged read, the differences between the read and the
reference are split by cause using the simulation truth:
  divergence  substitutions introduced by seq-gen in the molecule (truth n_mut)
  damage      C>T / G>A introduced by deamSim (truth n_ct + n_ga)
  sequencing  bases of the merged read that differ from the damaged molecule (ART errors left after
              leeHom merging); reads whose length differs from the molecule (an ART indel survived
              merging) are counted separately and their mismatches are not attributed
Output: one row per dataset with the totals, the number of reads, the number of bases and the
per-base rate of each cause (endogenous merged reads only).
"""
import argparse
import glob
import gzip
import importlib.util
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)

COMP = str.maketrans("ACGTN", "TGCAN")


def read_fasta(path):
    name, seq = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "error_budget.tsv"))
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    rows = []
    for d in sorted(glob.glob(os.path.join(a.paper, "sim", "*", "*_div*_dmg*"))):
        ds = os.path.basename(d)
        m = re.match(r"(\w+?)_div(\w+)_dmg(\w+)$", ds)
        if not m or not os.path.exists(os.path.join(d, "merged.fq.gz")):
            continue
        g, div, dmg = m.groups()
        if not C.keep(g):
            continue
        truth = {}
        with gzip.open(os.path.join(d, "truth.tsv.gz"), "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(h)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[ix["src"]] == "endo":
                    truth[f[0]] = (int(f[ix["n_mut"]]), int(f[ix["n_ct"]]) + int(f[ix["n_ga"]]))
        mol = {n: s.upper() for n, s in read_fasta(os.path.join(d, "dmg.fa.gz")) if n in truth}
        n_reads = n_bases = n_div = n_dmg = n_seq = n_indel = 0
        with gzip.open(os.path.join(d, "merged.fq.gz"), "rt") as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                s = fh.readline().strip().upper()
                fh.readline()
                fh.readline()
                rid = re.sub(r"(/[12]|-\d+)$", "", h[1:].split()[0])
                if rid not in truth:
                    continue
                n_reads += 1
                n_bases += len(s)
                mu, dm = truth[rid]
                n_div += mu
                n_dmg += dm
                ms = mol[rid]
                if len(ms) != len(s):
                    n_indel += 1
                    continue
                n_seq += sum(1 for x, y in zip(s, ms) if x != y)
        rows.append((g, div, dmg, ds, n_reads, n_bases, n_div, n_dmg, n_seq, n_indel))
    rows.sort(key=lambda r: (C.GENOMES.index(r[0]), ["low", "mid", "high"].index(r[1]), ["low", "mid", "high"].index(r[2])))
    with open(a.out, "w") as o:
        o.write("genome\tdivergence\tdamage\tdataset\tendo_reads\tendo_bases\tdivergence_subs\tdamage_subs\tsequencing_errors\treads_with_indel\trate_divergence\trate_damage\trate_sequencing\tper_read_divergence\tper_read_damage\tper_read_sequencing\n")
        for r in rows:
            g, div, dmg, ds, nr, nb, a1, a2, a3, a4 = r
            o.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.3g\t%.3g\t%.3g\t%.4f\t%.4f\t%.4f\n" % (
                g, div, dmg, ds, nr, nb, a1, a2, a3, a4, a1 / nb, a2 / nb, a3 / nb, a1 / nr, a2 / nr, a3 / nr))
    print(open(a.out).read())


if __name__ == "__main__":
    main()

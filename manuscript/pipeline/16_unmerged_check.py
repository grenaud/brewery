#!/usr/bin/env python3
"""16_unmerged_check.py -- why were some read pairs not merged by leeHom?

    python3 -I 16_unmerged_check.py <sim dataset dir> [--n 3000]

For the first N unmerged pairs (r1.fq.gz, r2.fq.gz) of a dataset, each mate is compared base by base
(no indels) with its damaged molecule (dmg.fa.gz): mate 1 with the 5' end of the molecule, mate 2 with
the 5' end of its reverse complement.  A mate that differs at more than 3 positions cannot be explained
by sequencing errors alone and carries an indel (ART simulates indels).  Also reports, for the whole
dataset, the fraction of molecules of each source that were not merged.
"""
import argparse
import gzip
import os
import re
from collections import Counter

COMP = str.maketrans("ACGTN", "TGCAN")


def reads(path):
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().strip()
            fh.readline()
            fh.readline()
            yield re.sub(r"(/[12]|-\d+)$", "", h[1:].split()[0]), s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset")
    ap.add_argument("--n", type=int, default=3000)
    a = ap.parse_args()
    mol, name = {}, None
    with gzip.open(os.path.join(a.dataset, "dmg.fa.gz"), "rt") as fh:
        for line in fh:
            if line[0] == ">":
                name = line[1:].strip()
            else:
                mol[name] = line.strip().upper()
    c = Counter()
    n = 0
    unmerged = Counter()
    for (i1, s1), (i2, s2) in zip(reads(os.path.join(a.dataset, "r1.fq.gz")), reads(os.path.join(a.dataset, "r2.fq.gz"))):
        unmerged[i1.split("_")[0]] += 1
        if n >= a.n:
            continue
        m = mol[i1]
        h1 = sum(x != y for x, y in zip(m, s1))
        rc = m.translate(COMP)[::-1]
        h2 = sum(x != y for x, y in zip(rc, s2))
        c[(h1 > 3, h2 > 3)] += 1
        n += 1
    total = Counter(k.split("_")[0] for k in mol)
    print("unmerged pairs checked: %d" % n)
    print("  mate 1 inconsistent without indel: %d, mate 2: %d, both: %d, neither: %d" % (
        c[(True, False)], c[(False, True)], c[(True, True)], c[(False, False)]))
    print("  at least one mate inconsistent: %.1f%%" % (100 * (n - c[(False, False)]) / max(1, n)))
    print("fraction of molecules not merged, by source:")
    for k in sorted(total):
        print("  %s %.2f%%" % (k, 100 * unmerged[k] / total[k]))


if __name__ == "__main__":
    main()

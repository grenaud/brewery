#!/usr/bin/env python3
"""Builds the raw (unmerged) paired-end reads of the README quick start (tests/data/rcrs_raw_r{1,2}.fq.gz).

  python3 -I tools/validate/make_raw_pairs_fixture.py [--seed 5] [--out tests/data]

2x75 bp reads as they come off the sequencer, before leeHom: 450 ancient molecules cut from rCRS
(tests/data/rCRS.fa) and 50 from random sequence (contaminants that should stay unmapped). Molecule
lengths are drawn from a log-normal (median about 55 bp, 25-200 bp), so most molecules are shorter
than the read and the reads run into the Illumina adapters (leeHom's defaults); about one in ten is too
long for the mates to overlap by 11 bp, and leeHom leaves those as pairs. Damage: double-stranded library,
C->T at the 5' end and G->A at the 3' end of the molecule, 30% at the terminal base decaying by 35% per
base towards 1%. Sequencing errors 0.3% per base. Read names are rawR<n> (rCRS) and rawX<n> (random),
with /1 and /2; qualities are 'I' with 'A' at the error positions.
"""
import argparse
import gzip
import math
import os
import random

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
COMP = str.maketrans("ACGTN", "TGCAN")
AD1 = "AGATCGGAAGAGCACACGTCTGAACTCCAG"  # after the forward read (leeHom -f default)
AD2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAG"  # after the reverse read (leeHom -s default)
READLEN = 75


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def damage(m, rng):
    out = []
    n = len(m)
    for i, c in enumerate(m):
        if c == "C" and rng.random() < 0.01 + 0.29 * 0.65 ** i:
            c = "T"
        elif c == "G" and rng.random() < 0.01 + 0.29 * 0.65 ** (n - 1 - i):
            c = "A"
        out.append(c)
    return "".join(out)


def sequence(template, rng):
    """One read of READLEN bases: the template (insert, then adapter, then random bases), with errors."""
    s = (template + "".join(rng.choice("ACGT") for _ in range(READLEN)))[:READLEN]
    bases, quals = [], []
    for c in s:
        if rng.random() < 0.003:
            bases.append(rng.choice([b for b in "ACGT" if b != c]))
            quals.append("A")
        else:
            bases.append(c)
            quals.append("I")
    return "".join(bases), "".join(quals)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=5)
    ap.add_argument("--out", default=os.path.join(ROOT, "tests", "data"))
    a = ap.parse_args()
    rng = random.Random(a.seed)
    ref = read_fasta(os.path.join(ROOT, "tests", "data", "rCRS.fa"))
    rnd = "".join(rng.choice("ACGT") for _ in range(20000))
    pairs = []
    for i in range(500):
        src, name = (ref, "rawR%d" % i) if i < 450 else (rnd, "rawX%d" % (i - 450))
        n = max(25, min(200, int(round(math.exp(rng.gauss(math.log(55), 0.45))))))
        while True:
            p = rng.randrange(len(src) - n)
            m = src[p:p + n]
            if "N" not in m:
                break
        if rng.random() < 0.5:
            m = rc(m)
        m = damage(m, rng)
        r1 = sequence(m + AD1, rng)
        r2 = sequence(rc(m) + AD2, rng)
        pairs.append((name, r1, r2))
    for k, path in ((1, "rcrs_raw_r1.fq.gz"), (2, "rcrs_raw_r2.fq.gz")):
        # mtime 0: the same bytes at every run
        with open(os.path.join(a.out, path), "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as fh:
            for name, r1, r2 in pairs:
                s, q = r1 if k == 1 else r2
                fh.write(("@%s/%d\n%s\n+\n%s\n" % (name, k, s, q)).encode())
    print("wrote %d pairs to %s" % (len(pairs), a.out))


if __name__ == "__main__":
    main()

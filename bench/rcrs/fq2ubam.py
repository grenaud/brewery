#!/usr/bin/env python3
"""Interleave ART paired FASTQ (plain or .gz) into an unaligned SAM on stdout, in the
layout of an MPI raw BAM: mates adjacent, R1 first, flags 77 / 141, identical QNAME
(trailing /1 /2 and ART's per-amplicon '-<k>' suffix removed), no aux tags.
Pipe into `samtools view -b` to obtain the BAM that leeHom reads.

usage: python3 -I fq2ubam.py R1.fq[.gz] R2.fq[.gz] [@CO comment] | samtools view -b -o raw.bam -
"""
import gzip
import re
import sys

SUFFIX = re.compile(r"(/[12])$")
ARTK = re.compile(r"-\d+$")


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def clean(name):
    name = name[1:].split()[0]
    name = SUFFIX.sub("", name)
    return ARTK.sub("", name)


def records(fh):
    while True:
        h = fh.readline()
        if not h:
            return
        s = fh.readline().rstrip("\n")
        fh.readline()
        q = fh.readline().rstrip("\n")
        yield clean(h), s, q


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out = sys.stdout
    out.write("@HD\tVN:1.4\tSO:unsorted\n")
    for c in sys.argv[3:]:
        out.write("@CO\t%s\n" % c)
    n = 0
    with opener(sys.argv[1]) as f1, opener(sys.argv[2]) as f2:
        r2 = records(f2)
        for n1, s1, q1 in records(f1):
            n2, s2, q2 = next(r2)
            if n1 != n2:
                sys.exit("fq2ubam: mate names differ: %s %s" % (n1, n2))
            out.write("%s\t77\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n" % (n1, s1, q1))
            out.write("%s\t141\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n" % (n2, s2, q2))
            n += 1
        if next(r2, None) is not None:
            sys.exit("fq2ubam: R2 has more records than R1")
    sys.stderr.write("fq2ubam: %d pairs\n" % n)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""NuMT discovery helper for the rCRS benchmark (stdlib only; run with python3 -I).

  numts.py tiles   <rCRS.fa> <tile_len> <step>         > tiles.fa
  numts.py regions <min_ident> <min_alen> <merge_gap> <pad>  < bwa_mem_all.sam > numts.bed

`tiles` cuts the (circular) mitochondrial sequence into overlapping tiles, wrapping
around the origin.  `regions` reads `bwa mem -a` alignments of those tiles against a
nuclear+mt genome, keeps primary/secondary/supplementary hits on contigs other than the
mitochondrion (chrM/MT/NC_012920.1) with identity >= min_ident over >= min_alen aligned
reference bases (identity = 1 - NM / aligned_columns), merges hits closer than merge_gap
and writes BED (0-based, half-open) padded by `pad` bp, with the best identity and the
number of supporting tiles in the name column.
"""
import re
import sys

MT_NAMES = {"chrM", "MT", "chrMT", "NC_012920.1", "M"}


def read_fasta_one(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                seq.append(line.strip())
    return name, "".join(seq).upper()


def tiles(args):
    path, tl, step = args[0], int(args[1]), int(args[2])
    name, seq = read_fasta_one(path)
    n = len(seq)
    ext = seq + seq[:tl]
    out = sys.stdout
    for s in range(0, n, step):
        t = ext[s:s + tl]
        if t.count("N") > 0:
            t = t.replace("N", "A")  # 1 N in rCRS (pos 3107); bwa would turn it into a random base anyway
        out.write(">tile_%d\n%s\n" % (s, t))


CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def regions(args):
    min_ident, min_alen, gap, pad = float(args[0]), int(args[1]), int(args[2]), int(args[3])
    hits = []  # (chrom, start0, end0, ident, tile)
    lens = {}
    for line in sys.stdin:
        if line.startswith("@"):
            if line.startswith("@SQ"):
                f = dict(x.split(":", 1) for x in line.rstrip("\n").split("\t")[1:] if ":" in x)
                lens[f["SN"]] = int(f["LN"])
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 4 or f[2] in MT_NAMES:
            continue
        cig = CIG.findall(f[5])
        rlen = sum(int(n) for n, op in cig if op in "MDN=X")
        cols = sum(int(n) for n, op in cig if op in "MID=X")
        nm = None
        for t in f[11:]:
            if t.startswith("NM:i:"):
                nm = int(t[5:])
        if nm is None or cols == 0:
            continue
        ident = 1.0 - nm / cols
        if rlen >= min_alen and ident >= min_ident:
            s = int(f[3]) - 1
            hits.append((f[2], s, s + rlen, ident, f[0]))
        # XA alternative hits are not used: run bwa mem with -a so that all hits are records
    hits.sort()
    merged = []
    for h in hits:
        if merged and merged[-1][0] == h[0] and h[1] <= merged[-1][2] + gap:
            m = merged[-1]
            m[2] = max(m[2], h[2])
            m[3] = max(m[3], h[3])
            m[4].add(h[4])
        else:
            merged.append([h[0], h[1], h[2], h[3], {h[4]}])
    for c, s, e, idt, ts in merged:
        s2 = max(0, s - pad)
        e2 = min(lens.get(c, e + pad), e + pad)
        sys.stdout.write("%s\t%d\t%d\tnumt_id%.3f_n%d\n" % (c, s2, e2, idt, len(ts)))


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("tiles", "regions"):
        sys.exit(__doc__)
    {"tiles": tiles, "regions": regions}[sys.argv[1]](sys.argv[2:])

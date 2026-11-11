#!/usr/bin/env python3
"""Truth bookkeeping for gargammel simulations (stdlib only; run with python3 -I).

combine  --seed S --out-fa frags.fa --out-tsv frags.tsv  SRC=FRAGS.fa=REF.fa[=CIRC_CONTIG] ...
    Pool fragSim outputs of several sources (e.g. mt, numt, bact), check every fragment
    against its reference (exact match, circular contigs wrap), give each fragment a stable
    id `<src>_<7-digit index in that source's fragSim output>`, shuffle the pooled fragments
    deterministically and write them as FASTA (name = id) plus a TSV of true origins.

damage   --frags frags.fa --damaged dmg.fa --tsv frags.tsv --out truth.tsv[.gz]
    Diff fragments before/after deamSim (same order and names) and append the damage
    columns.  Fails if deamSim produced anything other than C>T / G>A.

fastq    --in dmg.fa --out reads.fq.gz [--qual I] [--sam reads.sam|-]
    'Perfect' reads: one single-end FASTQ record per fragment, constant quality; optionally
    the same reads as unaligned SAM (flag 4, FF:i:3) for `samtools view -b`.

Truth TSV columns (one row per molecule; read names are the ids):
  id      fragment id = QNAME of every read derived from it (ART '-k' and /1 /2 removed)
  src     mt | numt | bact
  contig  contig of the FASTA given to fragSim
  strand  + | -  (strand of the molecule; merged reads and R1 map on this strand)
  start   0-based start on contig (leftmost base)
  end     0-based exclusive end; > contig length if the molecule wraps a circular contig
  len     molecule length (= end - start)
  ref     contig in the native genome: chrM (rCRS), hg38 chromosome (NuMT), NC_022660.1
  ref_start  0-based start in `ref` (NuMT: contig offset added; else = start)
  circ_len   length of the circular contig, 0 if linear
  n_ct, n_ga  number of C>T and G>A changes (molecule 5'->3' orientation)
  dmg     comma-separated `<offset>:<CT|GA>`, offset 0-based from the molecule's 5' end ('.' if none)
"""
import argparse
import gzip
import random
import sys

COMP = str.maketrans("ACGTN", "TGCAN")


def opn(p, mode="rt"):
    if p == "-":
        return sys.stdin if "r" in mode else sys.stdout
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode[0])


def read_fasta(path):
    name, seq = None, []
    with opn(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def load_ref(path):
    return {n: s.upper() for n, s in read_fasta(path)}


def native(contig, start):
    # NuMT contigs are named numt_<chrom>_<start0>_<end0> (see bench/rcrs/prepare_sources.sh)
    if contig.startswith("numt_"):
        parts = contig.split("_")
        return "_".join(parts[1:-2]), int(parts[-2]) + start
    return contig, start


def combine(a):
    rows = []
    for spec in a.sources:
        f = spec.split("=")
        src, fr, rf = f[0], f[1], f[2]
        circ = f[3] if len(f) > 3 else None
        ref = load_ref(rf)
        nbad = 0
        for k, (name, seq) in enumerate(read_fasta(fr)):
            contig, strand, s, e, ln = name.rsplit(":", 4)
            s, e, ln = int(s), int(e), int(ln)
            seq = seq.upper()
            cs = ref[contig]
            if circ == contig and e > len(cs):
                exp = cs[s:] + cs[: e - len(cs)]
                clen = len(cs)
            else:
                exp = cs[s:e]
                clen = len(cs) if circ == contig else 0
            if strand == "-":
                exp = exp.translate(COMP)[::-1]
            if exp != seq or e - s != ln or ln != len(seq):
                nbad += 1
                if nbad <= 5:
                    sys.stderr.write("combine: fragment does not match reference: %s\n" % name)
            r, rs = native(contig, s)
            rows.append(("%s_%07d" % (src, k + 1), src, contig, strand, s, e, ln, r, rs, clen, seq))
        sys.stderr.write("combine: %s: %d fragments from %s, %d mismatching the reference\n"
                         % (src, sum(1 for x in rows if x[1] == src), fr, nbad))
        if nbad and not a.no_verify:
            sys.exit("combine: %d fragments of %s do not match the reference (unpatched fragSim?)" % (nbad, src))
    random.Random(a.seed).shuffle(rows)
    with opn(a.out_fa, "wt") as fa, opn(a.out_tsv, "wt") as tv:
        tv.write("id\tsrc\tcontig\tstrand\tstart\tend\tlen\tref\tref_start\tcirc_len\n")
        for r in rows:
            fa.write(">%s\n%s\n" % (r[0], r[10]))
            tv.write("\t".join(str(x) for x in r[:10]) + "\n")


def damage(a):
    base = {}
    with opn(a.tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            base[f[0]] = f
    n = 0
    tot = {"CT": 0, "GA": 0}
    with opn(a.out, "wt") as o:
        o.write("\t".join(hdr + ["n_ct", "n_ga", "dmg"]) + "\n")
        for (n1, s1), (n2, s2) in zip(read_fasta(a.frags), read_fasta(a.damaged)):
            if n1 != n2 or len(s1) != len(s2):
                sys.exit("damage: records differ: %s / %s" % (n1, n2))
            s1, s2 = s1.upper(), s2.upper()
            ev = []
            nct = nga = 0
            for i, (x, y) in enumerate(zip(s1, s2)):
                if x != y:
                    t = x + y
                    if t == "CT":
                        nct += 1
                    elif t == "GA":
                        nga += 1
                    else:
                        sys.exit("damage: unexpected substitution %s>%s in %s" % (x, y, n1))
                    ev.append("%d:%s" % (i, t))
            tot["CT"] += nct
            tot["GA"] += nga
            o.write("\t".join(base[n1] + [str(nct), str(nga), ",".join(ev) if ev else "."]) + "\n")
            n += 1
    if n != len(base):
        sys.exit("damage: %d damaged records but %d truth rows" % (n, len(base)))
    sys.stderr.write("damage: %d molecules, %d C>T, %d G>A\n" % (n, tot["CT"], tot["GA"]))


def fastq(a):
    n = 0
    sam = opn(a.sam, "wt") if a.sam else None
    if sam:
        sam.write("@HD\tVN:1.4\tSO:unsorted\n")
    with opn(a.out, "wt") as o:
        for name, seq in read_fasta(a.inp):
            seq = seq.upper()
            q = a.qual * len(seq)
            o.write("@%s\n%s\n+\n%s\n" % (name, seq, q))
            if sam:  # unaligned, flag 4, FF:i:3 = 'trimmed and merged' as leeHom marks full molecules
                sam.write("%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\tFF:i:3\n" % (name, seq, q))
            n += 1
    if sam and sam is not sys.stdout:
        sam.close()
    sys.stderr.write("fastq: %d reads\n" % n)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd")
    c = sp.add_parser("combine")
    c.add_argument("--seed", type=int, required=True)
    c.add_argument("--out-fa", required=True)
    c.add_argument("--out-tsv", required=True)
    c.add_argument("--no-verify", action="store_true")
    c.add_argument("sources", nargs="+")
    d = sp.add_parser("damage")
    d.add_argument("--frags", required=True)
    d.add_argument("--damaged", required=True)
    d.add_argument("--tsv", required=True)
    d.add_argument("--out", required=True)
    f = sp.add_parser("fastq")
    f.add_argument("--in", dest="inp", required=True)
    f.add_argument("--out", required=True)
    f.add_argument("--qual", default="I")
    f.add_argument("--sam", help="also write the reads as unaligned SAM (flag 4, FF:i:3) to this path ('-' = stdout)")
    a = p.parse_args()
    if a.cmd == "combine":
        combine(a)
    elif a.cmd == "damage":
        damage(a)
    elif a.cmd == "fastq":
        fastq(a)
    else:
        p.print_help()
        sys.exit(1)


if __name__ == "__main__":
    main()

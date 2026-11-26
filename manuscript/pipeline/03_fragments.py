#!/usr/bin/env python3
"""03_fragments.py -- molecule bookkeeping for the benchmark (stdlib + samtools).

verify   --ref REF.fa --frags FRAGS.fa.gz
    Checks that every fragSim fragment (name contig:strand:start:end:len, 0-based, end exclusive)
    equals the reference at its coordinates (reverse complement for '-'), using `samtools faidx -r`.

mutate   --frags FRAGS.fa.gz --vcf LEVEL=FILE.vcf.gz [...] --out-prefix P
    Applies the substitutions of each VCF (written by 02_mutate.py) to the fragments that overlap
    them and writes P.<LEVEL>.fa.gz (same names, same order) and P.nmut.tsv.gz (substitutions per
    fragment and level).  Because the mutated genomes differ from the reference by substitutions
    only, a fragment sampled at given coordinates of the reference and then mutated is identical to
    the fragment sampled at the same coordinates of the mutated genome.  The REF allele of every
    applied substitution is checked against the fragment.

counts   --seed S --total N --list LIST [--min 0]
    Splits N bacterial fragments among the species of a gargammel list file (file<TAB>weight) with
    a multinomial draw (as gargammel.pl assigns each fragment to a species with probability equal
    to its weight) and prints file<TAB>n.

combine  --seed S --out-fa F.fa.gz --out-tsv T.tsv.gz [--nmut P.nmut.tsv.gz --level L] SRC=FRAGS.fa.gz ...
    Pools fragments of several sources, names them <src>_<7-digit index in that source> (so the
    names do not depend on the mutation level), shuffles them with a fixed seed and writes the
    FASTA plus a truth TSV with the columns used by BreWeRY's bench/eval_gargammel.py:
    id src contig strand start end len ref ref_start circ_len [n_mut]
"""
import argparse
import bisect
import gzip
import random
import subprocess
import sys
from collections import defaultdict

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def opn(p, mode="rt"):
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


def parse(name):
    contig, strand, s, e, ln = name.rsplit(":", 4)
    return contig, strand, int(s), int(e), int(ln)


def verify(a):
    frags = list(read_fasta(a.frags))
    regions = "".join("%s:%d-%d\n" % (parse(n)[0], parse(n)[2] + 1, parse(n)[3]) for n, _ in frags)
    p = subprocess.run(["samtools", "faidx", "-r", "-", a.ref], input=regions, capture_output=True, text=True)
    if p.returncode:
        sys.exit("verify: samtools faidx failed: " + p.stderr[-1000:])
    got = [s for _, s in read_fasta_text(p.stdout)]
    if len(got) != len(frags):
        sys.exit("verify: %d regions returned for %d fragments" % (len(got), len(frags)))
    bad = 0
    for (n, s), r in zip(frags, got):
        contig, strand, st, en, ln = parse(n)
        r = r.upper()
        if strand == "-":
            r = r.translate(COMP)[::-1]
        if r != s.upper() or len(s) != ln or en - st != ln:
            bad += 1
            if bad <= 5:
                sys.stderr.write("verify: mismatch %s\n" % n)
    sys.stderr.write("verify: %s: %d fragments, %d mismatching %s\n" % (a.frags, len(frags), bad, a.ref))
    if bad:
        sys.exit(1)


def read_fasta_text(text):
    name, seq = None, []
    for line in text.split("\n"):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        elif line:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def mutate(a):
    frags = list(read_fasta(a.frags))
    by_contig = defaultdict(list)  # contig -> sorted [(start, end, index)]
    maxlen = 0
    for i, (n, s) in enumerate(frags):
        contig, strand, st, en, ln = parse(n)
        by_contig[contig].append((st, en, i))
        maxlen = max(maxlen, ln)
    starts = {}
    for c in by_contig:
        by_contig[c].sort()
        starts[c] = [x[0] for x in by_contig[c]]
    nmut = [[0] * len(a.vcf) for _ in frags]
    for li, spec in enumerate(a.vcf):
        level, path = spec.split("=", 1)
        seqs = [list(s.upper()) for _, s in frags]
        applied = 0
        with opn(path) as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                c, pos, _id, ref, alt = line.split("\t", 5)[:5]
                if c not in starts:
                    continue
                p = int(pos) - 1
                st = starts[c]
                j = bisect.bisect_right(st, p) - 1
                while j >= 0 and st[j] > p - maxlen:
                    s0, e0, i = by_contig[c][j]
                    if s0 <= p < e0:
                        strand = parse(frags[i][0])[1]
                        if strand == "+":
                            k, r, al = p - s0, ref, alt
                        else:
                            k, r, al = e0 - 1 - p, ref.translate(COMP), alt.translate(COMP)
                        if seqs[i][k] != r:
                            sys.exit("mutate: REF %s at %s:%s does not match fragment %s (%s)" % (ref, c, pos, frags[i][0], seqs[i][k]))
                        seqs[i][k] = al
                        nmut[i][li] += 1
                        applied += 1
                    j -= 1
        with gzip.open("%s.%s.fa.gz" % (a.out_prefix, level), "wt") as o:
            for (n, _), s in zip(frags, seqs):
                o.write(">%s\n%s\n" % (n, "".join(s)))
        tot = sum(len(s) for _, s in frags)
        sys.stderr.write("mutate: level %s: %d substitutions applied to %d fragments (%d bp, %.6f per bp)\n"
                         % (level, applied, sum(1 for x in nmut if x[li]), tot, applied / tot))
    with gzip.open("%s.nmut.tsv.gz" % a.out_prefix, "wt") as o:
        o.write("name\t" + "\t".join(v.split("=", 1)[0] for v in a.vcf) + "\n")
        for (n, _), m in zip(frags, nmut):
            o.write(n + "\t" + "\t".join(map(str, m)) + "\n")


def counts(a):
    files, w = [], []
    with open(a.list) as fh:
        for line in fh:
            if line.strip():
                f, x = line.split()
                files.append(f)
                w.append(float(x))
    tot = sum(w)
    w = [x / tot for x in w]
    rng = random.Random(a.seed)
    n = [0] * len(files)
    cum = []
    acc = 0.0
    for x in w:
        acc += x
        cum.append(acc)
    for _ in range(a.total):
        n[min(bisect.bisect_left(cum, rng.random()), len(files) - 1)] += 1
    for f, k in zip(files, n):
        print("%s\t%d" % (f, k))


def combine(a):
    nm = {}
    if a.nmut:
        with opn(a.nmut) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            col = hdr.index(a.level)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                nm[f[0]] = f[col]
    rows = []
    for spec in a.sources:
        src, fr = spec.split("=", 1)
        k0 = len(rows)
        for k, (name, seq) in enumerate(read_fasta(fr)):
            contig, strand, s, e, ln = parse(name)
            r = ("%s_%07d" % (src, k + 1), src, contig, strand, s, e, ln, contig, s, 0)
            # two preformatted lines per fragment (10 million fragments fit in a few GB); the shuffle
            # depends only on the number of rows and the seed, so the output is as with full rows
            rows.append((">%s\n%s\n" % (r[0], seq.upper()),
                         "\t".join(str(x) for x in (r + ((nm.get(name, "0"),) if a.nmut else ()))) + "\n"))
        sys.stderr.write("combine: %s: %d fragments from %s\n" % (src, len(rows) - k0, fr))
    random.Random(a.seed).shuffle(rows)
    with opn(a.out_fa, "wt") as fa, opn(a.out_tsv, "wt") as tv:
        tv.write("id\tsrc\tcontig\tstrand\tstart\tend\tlen\tref\tref_start\tcirc_len" + ("\tn_mut" if a.nmut else "") + "\n")
        for fl, tl in rows:
            fa.write(fl)
            tv.write(tl)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    v = sp.add_parser("verify")
    v.add_argument("--ref", required=True)
    v.add_argument("--frags", required=True)
    m = sp.add_parser("mutate")
    m.add_argument("--frags", required=True)
    m.add_argument("--vcf", action="append", required=True)
    m.add_argument("--out-prefix", required=True)
    c = sp.add_parser("counts")
    c.add_argument("--seed", type=int, required=True)
    c.add_argument("--total", type=int, required=True)
    c.add_argument("--list", required=True)
    b = sp.add_parser("combine")
    b.add_argument("--seed", type=int, required=True)
    b.add_argument("--out-fa", required=True)
    b.add_argument("--out-tsv", required=True)
    b.add_argument("--nmut")
    b.add_argument("--level")
    b.add_argument("sources", nargs="+")
    a = p.parse_args()
    {"verify": verify, "mutate": mutate, "counts": counts, "combine": combine}[a.cmd](a)


if __name__ == "__main__":
    main()

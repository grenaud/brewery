#!/usr/bin/env python3
"""02_mutate.py -- introduce substitutions into copies of a reference genome with seq-gen.

    python3 -I 02_mutate.py --ref REF.fa --out PREFIX --level low=0.001 --level mid=0.0012 \
        --level high=0.0015 --tstv 2.1 [--block 1000000] [--seed 1] [--threads 4]

The reference itself is never modified.  For every level L the script writes
    PREFIX.L.fa       the reference with the simulated substitutions (same contigs, same lengths,
                      same coordinates: only substitutions are simulated, so fragment coordinates
                      on the mutated genome are coordinates on the reference),
    PREFIX.L.vcf.gz   every substitution (CHROM POS REF ALT), so that the mutated genome can be
                      rebuilt with `bcftools consensus` and the realised divergence measured,
and PREFIX.stats.tsv with the realised number of substitutions and Ts/Tv per level.

Model.  seq-gen (Rambaut & Grassly 1997) evolves the reference along a rooted tree whose root
sequence is the reference itself (-k1: the supplied sequence is the ancestral sequence).  The tree
is a star whose root is the reference and whose tips are the levels, each on a branch equal to its
expected number of substitutions per site relative to the reference:  (low:d1,mid:d2,high:d3);
(an unrooted trifurcation at the root; no zero-length branch).  Each level is therefore simulated
independently from the reference; only the divergence between a sample and the reference matters
for read mapping.  The substitution model is HKY85 with equilibrium base frequencies equal to the base composition
of the reference (computed here).  seq-gen's -t option is the expected transition/transversion
ratio (Ts/Tv), from which seq-gen derives kappa = Ts/Tv * piR * piY / (piA piG + piC piT); the
value given with --tstv is passed to -t unchanged.

Blocks.  The genome is processed in blocks of --block bases (contigs are cut, never merged), each
with its own seq-gen seed (seed + block index), so that the output does not depend on --threads.
seq-gen only accepts A, C, G, T: every other character (N, IUPAC codes) is replaced by A for
seq-gen and restored afterwards; these positions are never mutated.  Lowercase (soft-masked) bases
are upper-cased in the mutated copies.
"""
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool

SEQGEN = "seq-gen"
TMPDIR = os.environ.get("TMPDIR", "/tmp")
TS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def read_fasta_blocks(path, block):
    """Yields (contig, offset, sequence) for consecutive blocks of each contig."""
    name, buf, off = None, [], 0
    size = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and size:
                    yield name, off, "".join(buf)
                name, buf, off, size = line[1:].split()[0], [], 0, 0
                continue
            s = line.strip().upper()
            buf.append(s)
            size += len(s)
            while size >= block:
                joined = "".join(buf)
                yield name, off, joined[:block]
                rest = joined[block:]
                buf, size, off = [rest], len(rest), off + block
    if name is not None and size:
        yield name, off, "".join(buf)


def base_freqs(path):
    cnt = {b: 0 for b in "ACGT"}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            s = line.strip().upper()
            for b in "ACGT":
                cnt[b] += s.count(b)
    tot = sum(cnt.values())
    return [cnt[b] / tot for b in "ACGT"], cnt


def run_block(job):
    idx, contig, off, seq, levels, tstv, freqs, seed = job
    clean = seq.translate(str.maketrans({c: "A" for c in set(seq) - set("ACGT")})) if set(seq) - set("ACGT") else seq
    names = [n for n, _ in levels]
    # The root sequence is the reference (-k1).  The levels are tips attached directly to the root
    # (unrooted trifurcation, or a rooted pair), so that no zero-length branch exists: seq-gen 1.3.4
    # occasionally changes a base on a zero-length branch (floating-point rounding of the
    # cumulative transition probabilities; observed once in a 1 Mb block of CHM13 chr12).
    if len(levels) not in (2, 3):
        raise ValueError("2 or 3 levels are supported")
    tree = "(%s);" % ",".join("%s:%.10f" % (n, d) for n, d in levels)
    inp = "1 %d\nanc       %s\n1\n%s\n" % (len(clean), clean, tree)
    cmd = [SEQGEN, "-mHKY", "-t%.6f" % tstv, "-f%s" % ",".join("%.6f" % f for f in freqs),
           "-k1", "-z%d" % (seed + idx), "-op", "-q"]
    # seq-gen rewinds its input, so it must be a file (a pipe fails with "0 sequences loaded")
    with tempfile.NamedTemporaryFile("w", suffix=".phy", dir=TMPDIR) as tf:
        tf.write(inp)
        tf.flush()
        p = subprocess.run(cmd + [tf.name], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError("seq-gen failed on %s:%d: %s" % (contig, off, p.stderr[-2000:]))
    out = {}
    for line in p.stdout.split("\n")[1:]:
        parts = line.split()
        if len(parts) == 2:
            out[parts[0]] = parts[1]
    if set(out) != set(names) or any(len(out[n]) != len(seq) for n in names):
        raise RuntimeError("unexpected seq-gen output on %s:%d" % (contig, off))
    res = {}
    for n, _ in levels:
        s = out[n]
        muts = [(i, seq[i], s[i]) for i in range(len(seq)) if s[i] != clean[i] and seq[i] in "ACGT"]
        if muts or seq != clean:  # restore non-ACGT characters, keep only real substitutions
            arr = list(seq)
            for i, _r, a in muts:
                arr[i] = a
            s = "".join(arr)
        res[n] = (s, muts)
    return idx, contig, off, res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--level", action="append", required=True, help="name=substitutions_per_site")
    ap.add_argument("--tstv", type=float, required=True, help="expected Ts/Tv ratio (seq-gen -t; not kappa)")
    ap.add_argument("--block", type=int, default=1000000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--width", type=int, default=80)
    ap.add_argument("--no-fasta", action="store_true", help="write only the VCFs (large genomes)")
    a = ap.parse_args()
    levels = []
    for x in a.level:
        n, d = x.split("=")
        levels.append((n, float(d)))
    freqs, cnt = base_freqs(a.ref)
    print("[mutate] base frequencies A C G T = %s (GC %.4f)" % (" ".join("%.4f" % f for f in freqs),
          freqs[1] + freqs[2]), file=sys.stderr)
    fa = {n: open(os.devnull if a.no_fasta else "%s.%s.fa" % (a.out, n), "w") for n, _ in levels}
    vcf = {n: gzip.open("%s.%s.vcf.gz" % (a.out, n), "wt") for n, _ in levels}
    contig_len = []
    with open(a.ref + ".fai") as fh:
        for line in fh:
            f = line.split("\t")
            contig_len.append((f[0], int(f[1])))
    for n, d in levels:
        v = vcf[n]
        v.write("##fileformat=VCFv4.2\n##source=02_mutate.py seq-gen HKY tstv=%g level=%s d=%g seed=%d\n" % (a.tstv, n, d, a.seed))
        v.write("##reference=%s\n" % os.path.abspath(a.ref))
        for c, l in contig_len:
            v.write("##contig=<ID=%s,length=%d>\n" % (c, l))
        v.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    stats = {n: [0, 0] for n, _ in levels}  # substitutions, transitions
    n_acgt = sum(cnt.values())
    cur = {n: None for n, _ in levels}
    col = {n: 0 for n, _ in levels}

    def jobs():
        for idx, (c, off, s) in enumerate(read_fasta_blocks(a.ref, a.block)):
            yield (idx, c, off, s, levels, a.tstv, freqs, a.seed)

    with Pool(a.threads) as pool:
        for idx, contig, off, res in pool.imap(run_block, jobs(), chunksize=1):
            for n, _ in levels:
                s, muts = res[n]
                fh = fa[n]
                if cur[n] != contig:
                    if cur[n] is not None and col[n]:
                        fh.write("\n")
                    fh.write(">%s\n" % contig)
                    cur[n], col[n] = contig, 0
                i = 0
                while i < len(s):  # wrap lines at --width across block boundaries
                    take = min(a.width - col[n], len(s) - i)
                    fh.write(s[i:i + take])
                    col[n] += take
                    i += take
                    if col[n] == a.width:
                        fh.write("\n")
                        col[n] = 0
                for p, r, alt in muts:
                    vcf[n].write("%s\t%d\t.\t%s\t%s\t.\tPASS\t.\n" % (contig, off + p + 1, r, alt))
                    stats[n][0] += 1
                    stats[n][1] += (r, alt) in TS
            if idx % 200 == 0:
                print("[mutate] block %d %s:%d" % (idx, contig, off), file=sys.stderr)
    for n, _ in levels:
        if col[n]:
            fa[n].write("\n")
        fa[n].close()
        vcf[n].close()
    with open("%s.stats.tsv" % a.out, "w") as fh:
        fh.write("level\td_expected\tacgt_sites\tsubstitutions\td_realised\ttransitions\ttransversions\tts_tv\ttstv_param\tfA\tfC\tfG\tfT\n")
        for n, d in levels:
            s, t = stats[n]
            fh.write("%s\t%g\t%d\t%d\t%.6g\t%d\t%d\t%.4f\t%g\t%s\n" % (n, d, n_acgt, s, s / n_acgt, t, s - t,
                     t / max(1, s - t), a.tstv, "\t".join("%.5f" % f for f in freqs)))
    print(open("%s.stats.tsv" % a.out).read(), file=sys.stderr)


if __name__ == "__main__":
    main()

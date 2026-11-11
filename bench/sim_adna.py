#!/usr/bin/env python3
"""sim_adna.py -- small, dependency-free ancient-DNA read simulator for BreWeRY benchmarks.

Run with:  python3 -I sim_adna.py --ref chr21.fa --out reads.fq.gz [options]

Model (per simulated molecule)
  1. Source: endogenous (reference, tag "hum") with probability 1-contam_frac, otherwise a
     contaminant: from --contam-fasta (tag "bac") or i.i.d. random sequence (tag "rnd");
     --random-frac is the fraction of contaminants that are random sequence.
  2. Fragment length ~ LogNormal with the requested arithmetic mean/sd (--len-mean/--len-sd),
     rejection-sampled into [--min-len, --max-len].  Start uniform over the source genome
     (windows with N are rejected), strand +/- with probability 1/2.
  3. Sample-vs-reference divergence (endogenous and bacterial only): SNPs (--snp-rate, uniform
     substitution) and short indels (--indel-rate, 1-3 bp, 50/50 ins/del).  Applied in
     reference orientation, before damage.
  4. Post-mortem damage, applied in the read (molecule 5'->3') orientation:
       p(i) = interior + (terminal - interior) * decay**i,  i = distance from the end (0-based)
     ds library (default): C->T with p(i from 5' end), G->A with p(i from 3' end)
     ss library (--library ss): C->T at both ends (p = max of 5'/3' profiles), no G->A.
  5. Sequencing errors: uniform substitutions with per-base rate --err (constant base quality
     Q = -10 log10(err), capped to [2, 41]).
  6. Layout: --layout single  -> one read = whole molecule (adapter-trimmed / merged reads)
             --layout paired  -> R1 = first --read-len bases, R2 = first --read-len bases of the
                                 reverse complement (shorter molecules give shorter reads)
             --layout mixed   -> molecules <= --merge-max are written as merged single reads
                                 (to OUT), longer ones as pairs (to OUT_R1/OUT_R2)

Separate RNG streams are used for (a) molecule sampling, (b) divergence, (c) damage and
(d) sequencing errors, so two runs with the same --seed but different damage settings produce
the SAME molecules (e.g. damaged vs undamaged versions of a data set can be compared read by read).

Read name (truth), ':'-separated, no spaces, identical for both mates:
   <id>:<src>:<contig>:<pos1>:<strand>:<refspan>:<mol_len>:<nCT>:<nGA>:<nerr>:<nsnp>:<nindel>
   src     hum | bac | rnd        contig/pos1  source contig and 1-based leftmost ref position
   strand  + | -                  refspan      number of source bases covered by the molecule
   mol_len molecule length        nCT/nGA      damage events applied; nerr sequencing errors
   (rnd reads: contig "*", pos1 0)
eval_sam.py parses these names.
"""
import argparse
import gzip
import math
import random
import sys

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASES = "ACGT"


def revcomp(s):
    return s.translate(COMP)[::-1]


def open_out(fn):
    if fn == "-":
        return sys.stdout
    if fn.endswith(".gz"):
        return gzip.open(fn, "wt", compresslevel=3)
    return open(fn, "w")


def load_fasta(fn):
    """Return list of (name, uppercase sequence). Accepts .gz."""
    op = gzip.open if fn.endswith(".gz") else open
    seqs, name, buf = [], None, []
    with op(fn, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, "".join(buf).upper()))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs.append((name, "".join(buf).upper()))
    return seqs


class Genome:
    def __init__(self, seqs):
        self.names = [n for n, _ in seqs]
        self.seqs = [s for _, s in seqs]
        self.cum = []
        tot = 0
        for s in self.seqs:
            tot += len(s)
            self.cum.append(tot)
        self.total = tot

    def sample(self, rng, length, max_tries=1000):
        """Uniform start among windows of `length` (no N). Returns (contig_idx, start0)."""
        import bisect
        for _ in range(max_tries):
            x = rng.randrange(self.total)
            ci = bisect.bisect_right(self.cum, x)
            start = x - (self.cum[ci - 1] if ci else 0)
            s = self.seqs[ci]
            if start + length > len(s):
                continue
            w = s[start:start + length]
            if "N" in w or any(c not in "ACGT" for c in w):
                continue
            return ci, start
        raise RuntimeError("could not sample a window without N (length %d)" % length)


def lognormal_params(mean, sd):
    s2 = math.log(1.0 + (sd * sd) / (mean * mean))
    return math.log(mean) - s2 / 2.0, math.sqrt(s2)


def damage_profile(n, terminal, decay, interior):
    return [interior + (terminal - interior) * (decay ** i) for i in range(n)]


def apply_divergence(rng, seq, snp_rate, indel_rate):
    """Mutate a reference-orientation sequence. Returns (seq, nsnp, nindel).
    Draws a fixed number of uniforms per base so stream consumption depends only on len(seq)."""
    out, nsnp, nind = [], 0, 0
    i, n = 0, len(seq)
    while i < n:
        c = seq[i]
        u, v, w = rng.random(), rng.random(), rng.random()
        # no indels in the first/last 5 bases (keeps the leftmost truth position exact)
        indel_ok = 5 <= i < n - 5
        if u < snp_rate:
            out.append(BASES[(BASES.index(c) + 1 + int(v * 3)) % 4])
            nsnp += 1
            i += 1
        elif u < snp_rate + indel_rate and indel_ok:
            nind += 1
            ln = 1 + int(w * 3)
            if v < 0.5:  # insertion of ln random bases after this base
                out.append(c)
                out.append("".join(BASES[int(rng.random() * 4)] for _ in range(ln)))
                i += 1
            else:  # deletion of ln reference bases starting here
                i += ln
        else:
            out.append(c)
            i += 1
    return "".join(out), nsnp, nind


def apply_damage(rng, read, prof5, prof3, library):
    """read is in molecule 5'->3' orientation. Returns (read, nCT, nGA).
    One uniform per base is always drawn (stream consumption independent of damage settings)."""
    n = len(read)
    r = list(read)
    nct = nga = 0
    for i in range(n):
        u = rng.random()
        j = n - 1 - i
        p5 = prof5[i] if i < len(prof5) else prof5[-1]
        p3 = prof3[j] if j < len(prof3) else prof3[-1]
        c = r[i]
        if library == "ds":
            if c == "C" and u < p5:
                r[i] = "T"; nct += 1
            elif c == "G" and u < p3:
                r[i] = "A"; nga += 1
        else:  # single-stranded: C->T from both ends
            if c == "C" and u < max(p5, p3):
                r[i] = "T"; nct += 1
    return "".join(r), nct, nga


def apply_errors(rng, read, err):
    r = list(read)
    ne = 0
    for i in range(len(r)):
        u, v = rng.random(), rng.random()
        if u < err:
            r[i] = BASES[(BASES.index(r[i]) + 1 + int(v * 3)) % 4] if r[i] in BASES else BASES[int(v * 4)]
            ne += 1
    return "".join(r), ne


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, help="endogenous reference FASTA (.gz ok)")
    ap.add_argument("--out", required=True, help="output FASTQ for single/merged reads ('-' = stdout, .gz ok); "
                    "for --layout paired/mixed pairs go to <out-prefix>_R1/_R2")
    ap.add_argument("-n", "--num", type=int, default=100000, help="number of molecules [100000]")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--len-mean", type=float, default=50.0, help="log-normal arithmetic mean length [50]")
    ap.add_argument("--len-sd", type=float, default=20.0, help="log-normal arithmetic sd [20]")
    ap.add_argument("--min-len", type=int, default=25, help="minimum molecule length (rejection) [25]")
    ap.add_argument("--max-len", type=int, default=150, help="maximum molecule length (rejection) [150]")
    ap.add_argument("--library", choices=["ds", "ss"], default="ds")
    ap.add_argument("--dmg-terminal", type=float, default=0.30, help="damage rate at terminal base [0.30]")
    ap.add_argument("--dmg-decay", type=float, default=0.65, help="geometric decay per position [0.65]")
    ap.add_argument("--dmg-interior", type=float, default=0.01, help="damage floor in the interior [0.01]")
    ap.add_argument("--err", type=float, default=0.002, help="sequencing substitution error rate [0.002]")
    ap.add_argument("--snp-rate", type=float, default=0.001, help="sample-vs-reference SNP rate [0.001]")
    ap.add_argument("--indel-rate", type=float, default=0.0001, help="sample-vs-reference indel rate [0.0001]")
    ap.add_argument("--contam-frac", type=float, default=0.0, help="fraction of contaminant molecules [0]")
    ap.add_argument("--contam-fasta", default=None, help="FASTA of contaminant genome(s) (e.g. bacterial)")
    ap.add_argument("--random-frac", type=float, default=0.5,
                    help="fraction of contaminants that are random i.i.d. sequence (1.0 if no --contam-fasta) [0.5]")
    ap.add_argument("--random-gc", type=float, default=0.5, help="GC content of random contaminants [0.5]")
    ap.add_argument("--no-contam-damage", action="store_true", help="do not damage contaminant reads")
    ap.add_argument("--layout", choices=["single", "paired", "mixed"], default="single")
    ap.add_argument("--read-len", type=int, default=75, help="sequencing read length for paired/mixed [75]")
    ap.add_argument("--merge-max", type=int, default=None, help="max merged length in mixed layout [2*read_len-11]")
    ap.add_argument("--prefix", default="r", help="read id prefix [r]")
    a = ap.parse_args()

    ref = Genome(load_fasta(a.ref))
    bac = Genome(load_fasta(a.contam_fasta)) if a.contam_fasta else None
    rand_frac = a.random_frac if bac is not None else 1.0
    mu, sigma = lognormal_params(a.len_mean, a.len_sd)
    prof5 = damage_profile(a.max_len + 10, a.dmg_terminal, a.dmg_decay, a.dmg_interior)
    prof3 = prof5
    qual_char = chr(33 + max(2, min(41, int(round(-10 * math.log10(a.err))) if a.err > 0 else 41)))
    merge_max = a.merge_max if a.merge_max is not None else 2 * a.read_len - 11

    rng_mol = random.Random(a.seed * 1000003 + 1)
    rng_div = random.Random(a.seed * 1000003 + 2)
    rng_dmg = random.Random(a.seed * 1000003 + 3)
    rng_err = random.Random(a.seed * 1000003 + 4)

    out_s = out_1 = out_2 = None
    if a.layout in ("single", "mixed"):
        out_s = open_out(a.out)
    if a.layout in ("paired", "mixed"):
        base = a.out[:-3] if a.out.endswith(".gz") else a.out
        ext = ".gz" if a.out.endswith(".gz") else ""
        stem = base[:-3] if base.endswith(".fq") else (base[:-6] if base.endswith(".fastq") else base)
        out_1 = open_out(stem + "_R1.fq" + ext)
        out_2 = open_out(stem + "_R2.fq" + ext)

    counts = {"hum": 0, "bac": 0, "rnd": 0}
    for k in range(a.num):
        # (a) molecule
        while True:
            L = int(round(rng_mol.lognormvariate(mu, sigma)))
            if a.min_len <= L <= a.max_len:
                break
        u = rng_mol.random()
        strand = "+" if rng_mol.random() < 0.5 else "-"
        if u >= a.contam_frac:
            src = "hum"
        else:
            src = "rnd" if rng_mol.random() < rand_frac else "bac"
        if src == "rnd":
            mol = "".join(("G" if rng_mol.random() < 0.5 else "C") if rng_mol.random() < a.random_gc
                          else ("A" if rng_mol.random() < 0.5 else "T") for _ in range(L))
            contig, pos1, refspan, nsnp, nind = "*", 0, L, 0, 0
        else:
            g = ref if src == "hum" else bac
            ci, st = g.sample(rng_mol, L)
            refseq = g.seqs[ci][st:st + L]
            contig, pos1, refspan = g.names[ci], st + 1, L
            # (b) divergence (reference orientation)
            mol, nsnp, nind = apply_divergence(rng_div, refseq, a.snp_rate, a.indel_rate)
            if strand == "-":
                mol = revcomp(mol)
        counts[src] += 1
        # (c) damage in molecule orientation
        if src != "hum" and a.no_contam_damage:
            dm, nct, nga = apply_damage(rng_dmg, mol, [0.0], [0.0], a.library)
        else:
            dm, nct, nga = apply_damage(rng_dmg, mol, prof5, prof3, a.library)
        # (d) sequencing errors
        rd, ne = apply_errors(rng_err, dm, a.err)
        name = "%s%07d:%s:%s:%d:%s:%d:%d:%d:%d:%d:%d:%d" % (a.prefix, k, src, contig, pos1, strand, refspan,
                                                       len(rd), nct, nga, ne, nsnp, nind)
        if a.layout == "single" or (a.layout == "mixed" and len(rd) <= merge_max):
            out_s.write("@%s\n%s\n+\n%s\n" % (name, rd, qual_char * len(rd)))
        else:
            r1 = rd[:a.read_len]
            r2 = revcomp(rd)[:a.read_len]
            out_1.write("@%s\n%s\n+\n%s\n" % (name, r1, qual_char * len(r1)))
            out_2.write("@%s\n%s\n+\n%s\n" % (name, r2, qual_char * len(r2)))
    for f in (out_s, out_1, out_2):
        if f is not None and f is not sys.stdout:
            f.close()
    sys.stderr.write("sim_adna: wrote %d molecules: %s\n" % (a.num, counts))


if __name__ == "__main__":
    main()

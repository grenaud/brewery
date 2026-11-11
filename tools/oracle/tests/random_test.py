#!/usr/bin/env python3
"""Randomized equivalence test of the oracle's engines on tiny references.

For every round: a random multi-contig reference (with homopolymers, tandem repeats and
mutated copies, so that ties, multi-mappers and ambiguous gap placements are common), reads
drawn from both strands with damage, other substitutions, Ns and indels, plus random reads,
and a random parameter set. The oracle runs with

    --engine brute            exhaustive enumeration, every start, no filter, no band, no pruning
    --engine dp               the production path (RY pigeonhole + Myers bound + Pareto band DP)
    --engine dp --no-filter   DP over the whole reference
    --engine dp --min-piece 1 pigeonhole filter even for very short pieces

and every output line (all columns, including --window) must be identical. With --pyref, the
data lines must also equal those of tests/pyref.py, an independent Python implementation of
the definition (rounds with --junctions are skipped there; pyref has no junction texts).

  python3 -I tools/oracle/tests/random_test.py [--rounds N] [--seed S] [--pyref] [--oracle PATH]
"""
import argparse
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_ORACLE = os.path.join(os.path.dirname(HERE), "oracle")
PYREF = os.path.join(HERE, "pyref.py")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

PARAM_SETS = [
    [],
    ["--bwa-compat"],
    ["-n", "0.01", "-o", "2"],
    ["-n", "0.01", "-o", "2", "--bwa-compat"],
    ["-n", "3", "-o", "2"],
    ["-n", "4", "-o", "2", "--bwa-compat"],
    ["-n", "4", "-o", "2", "--max-gape", "2"],
    ["-n", "3", "-o", "2", "-i", "2"],
    ["-n", "3", "-o", "1", "-i", "3", "-N"],
    ["-n", "4", "-o", "2", "-N", "--bwa-compat"],
    ["-n", "0.01", "-o", "2", "-R", "2"],
    ["-n", "3", "-o", "2", "--damage", "0.05"],
    ["-n", "3", "-o", "2", "--damage", "1.0"],
    ["-n", "3", "-o", "2", "--damage", "0.5", "--dmg-fnr", "0.2"],
    ["-n", "2", "-o", "0"],
    ["-n", "5", "-o", "2", "-M", "2", "-O", "5", "-E", "2"],
    ["-n", "0.001", "-o", "2", "-M", "4", "-O", "9", "-E", "3", "--damage", "0.1"],
    ["-n", "0.01", "-o", "2", "--junctions"],
    ["-n", "4", "-o", "2", "--bwa-compat", "--junctions", "-R", "3"],
    ["-n", "4", "-o", "2", "-M", "3", "-O", "6", "-E", "3", "--bwa-compat"],  # 1-bp gap == 2 mismatches
    ["-n", "5", "-o", "2", "-M", "3", "-O", "6", "-E", "3", "-R", "2", "--junctions"],
    ["-n", "2", "-o", "1", "-M", "3", "-O", "6", "-E", "3", "-i", "3", "--bwa-compat"],  # MAPQ 25 ties
    # RY budget (P5): fixed and rate-based, both modes; -O 6 -E 3 makes gaps compete with mismatches.
    ["-n", "4", "-o", "2", "--ry-maxdiff", "1"],
    ["-n", "5", "-o", "2", "--ry-maxdiff", "2", "-O", "6", "-E", "3"],
    ["-n", "4", "-o", "2", "--ry-maxdiff", "0", "--bwa-compat"],
    ["-n", "0.01", "-o", "2", "--ry-err", "0.005", "--damage", "0.1"],
    ["-n", "4", "-o", "2", "--ry-maxdiff", "1", "--bwa-compat", "-O", "6", "-E", "3"],
    ["-n", "0.04", "-o", "2", "--ry-err", "0.01", "-N", "--junctions"],
    # Positional damage model (ORACLE.md 2.4): read types, ss libraries, slow/fast decay, RY budget.
    ["-n", "0.01", "-o", "2", "--damage-decay", "0.3"],
    ["-n", "3", "-o", "2", "--damage-decay", "0.5", "--damage-floor", "0.05", "--read-type", "mate1"],
    ["-n", "3", "-o", "2", "--damage-decay", "0.2", "--ss-library", "-O", "6", "-E", "3"],
    ["-n", "4", "-o", "2", "--damage-decay", "0.4", "--ss-library", "--read-type", "mate2", "--ry-maxdiff", "1"],
    ["-n", "3", "-o", "2", "--damage", "0.5", "--damage-decay", "1.0", "--damage-floor", "0.001", "--dmg-fnr", "0.2", "-N"],
    ["-n", "0.01", "-o", "2", "--damage-decay", "0.1", "--damage", "0.6", "--read-type", "mate2", "--junctions"],
]


def revcomp(s):
    return "".join(COMP[c] for c in reversed(s))


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, s, rate):
    out = []
    for c in s:
        u = rng.random()
        if u < rate / 3:
            continue
        if u < 2 * rate / 3:
            out.append(rng.choice("ACGT"))
        out.append(c if u >= rate else rng.choice("ACGT"))
    return "".join(out)


def make_reference(rng):
    contigs = []
    pool = []
    for _ in range(rng.randint(1, 3)):
        parts = []
        target = rng.randint(30, 260)
        while sum(map(len, parts)) < target:
            kind = rng.random()
            if kind < 0.45 or not pool:
                parts.append(rand_seq(rng, rng.randint(5, 60)))
            elif kind < 0.6:
                parts.append(rng.choice("ACGT") * rng.randint(3, 9))
            elif kind < 0.7:
                unit = rand_seq(rng, rng.randint(2, 5))
                parts.append(unit * rng.randint(2, 8))
            elif kind < 0.8:  # exact multi-copy repeat (many equal best hits, top2b with -R 2)
                unit = rand_seq(rng, rng.randint(15, 30))
                parts.append((unit + rand_seq(rng, rng.randint(0, 3))) * rng.randint(2, 5))
            else:
                src = rng.choice(pool)
                a = rng.randint(0, max(0, len(src) - 10))
                seg = src[a:a + rng.randint(10, 60)]
                if rng.random() < 0.5:
                    seg = revcomp(seg)
                parts.append(mutate(rng, seg, rng.choice([0.0, 0.02, 0.08])))
            pool.append(parts[-1])
        seq = "".join(parts)
        if rng.random() < 0.15:  # a few reference Ns (become pseudo-random bases, as in bwa)
            i = rng.randrange(len(seq))
            seq = seq[:i] + "N" * rng.randint(1, 3) + seq[i + 1:]
        contigs.append(seq)
    return contigs


def make_read(rng, contigs):
    L = rng.randint(15, 72)
    if rng.random() < 0.1:
        return rand_seq(rng, L)
    if rng.random() < 0.15:
        # bwa's text T = F.rc(F): reads across contig boundaries and the F|rc(F) junction
        F = "".join(contigs)
        c = F + revcomp(F)
    else:
        c = rng.choice(contigs)
    if len(c) < 16:
        return rand_seq(rng, L)
    L = min(L, len(c))
    a = rng.randint(0, len(c) - L)
    s = list(c[a:a + L].replace("N", "A"))
    dmg = rng.choice([0.0, 0.1, 0.3, 0.6, 1.0])
    for i, b in enumerate(s):
        if b == "C" and rng.random() < dmg:
            s[i] = "T"
        elif b == "G" and rng.random() < dmg:
            s[i] = "A"
    for _ in range(rng.choice([0, 0, 1, 1, 2, 3])):
        i = rng.randrange(len(s))
        s[i] = rng.choice("ACGT")
    for _ in range(rng.choice([0, 0, 0, 1, 2])):
        i = rng.randrange(len(s))
        if rng.random() < 0.5:
            s.insert(i, rng.choice("ACGT") * rng.randint(1, 3))
        elif len(s) > 16:
            del s[i:i + rng.randint(1, 3)]
    for _ in range(rng.choice([0, 0, 0, 0, 1, 2])):
        s[rng.randrange(len(s))] = "N"
    r = "".join(s)
    return revcomp(r) if rng.random() < 0.5 else r


def run_oracle(oracle, args, ref, reads):
    cmd = [oracle] + args + ["--fasta", "--window", "--max-print", "100000", ref, reads]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if p.returncode != 0:
        raise RuntimeError("%s failed (%d): %s" % (" ".join(cmd), p.returncode, p.stderr.strip()))
    return [l for l in p.stdout.splitlines() if not l.startswith("#oracle")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rounds", type=int, default=200)
    ap.add_argument("--reads", type=int, default=40, help="reads per round")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--oracle", default=DEFAULT_ORACLE)
    ap.add_argument("--keep", action="store_true", help="keep the files of failing rounds")
    ap.add_argument("--pyref", action="store_true", help="also compare with the Python reference (slow)")
    a = ap.parse_args()

    rng = random.Random(a.seed)
    engines = [["--engine", "dp"], ["--engine", "dp", "--no-filter"], ["--engine", "dp", "--min-piece", "1"]]
    n_lines = n_fail = n_mapped = 0
    tally = {}
    with tempfile.TemporaryDirectory(prefix="oracle_rt_") as tmp:
        for rnd in range(a.rounds):
            contigs = make_reference(rng)
            params = PARAM_SETS[rnd % len(PARAM_SETS)]
            ref = os.path.join(tmp, "ref%d.fa" % rnd)
            fq = os.path.join(tmp, "reads%d.fq" % rnd)
            with open(ref, "w") as f:
                for i, c in enumerate(contigs):
                    f.write(">c%d\n%s\n" % (i, c))
            with open(fq, "w") as f:
                for i in range(a.reads):
                    r = make_read(rng, contigs)
                    f.write("@r%d\n%s\n+\n%s\n" % (i, r, "I" * len(r)))
            want = run_oracle(a.oracle, params + ["--engine", "brute"], ref, fq)
            n_lines += len(want) - 2
            n_mapped += sum(1 for l in want[2:] if l.split("\t")[3] != "0")
            for l in want[2:]:
                c = l.split("\t")
                if c[3] != "0" and int(c[5]) > 1:
                    tally["c1>1"] = tally.get("c1>1", 0) + 1
                if c[3] != "0" and int(c[6]) > 0:
                    tally["c2>0"] = tally.get("c2>0", 0) + 1
                if c[3] != "0" and ("I" in c[12] or "D" in c[12]):
                    tally["gapped_best"] = tally.get("gapped_best", 0) + 1
                for fl in c[13].split(","):
                    k = fl.split("=")[0]
                    if k not in ("-", "c2_dmin", "c2s_dmin"):
                        tally[k] = tally.get(k, 0) + 1
            bad = False
            for eng in engines:
                got = run_oracle(a.oracle, params + eng, ref, fq)
                if got != want:
                    bad = True
                    print("round %d params %s engine %s: MISMATCH" % (rnd, " ".join(params), " ".join(eng)))
                    for w, g in zip(want, got):
                        if w != g:
                            print("  brute: %s\n  %s: %s" % (w, eng[-1], g))
                            break
                    if len(want) != len(got):
                        print("  line counts %d vs %d" % (len(want), len(got)))
            if a.pyref and "--junctions" not in params:
                tsv = os.path.join(tmp, "brute%d.tsv" % rnd)
                with open(tsv, "w") as f:
                    f.write("\n".join(want) + "\n")
                p = subprocess.run([sys.executable, "-I", PYREF, tsv, ref, fq], stdout=subprocess.PIPE,
                                   universal_newlines=True, check=True)
                py = p.stdout.splitlines()
                if py != want[2:]:
                    bad = True
                    print("round %d params %s: pyref MISMATCH" % (rnd, " ".join(params)))
                    for w, g in zip(want[2:], py):
                        if w != g:
                            print("  oracle: %s\n  pyref:  %s" % (w, g))
                            break
            if bad:
                n_fail += 1
                if a.keep:
                    keep = "oracle_rt_fail_%d" % rnd
                    os.makedirs(keep, exist_ok=True)
                    for p in (ref, fq):
                        os.replace(p, os.path.join(keep, os.path.basename(p)))
    print("random_test: %d rounds, %d reads (%d mapped), %d failing rounds" % (a.rounds, n_lines, n_mapped, n_fail))
    print("  coverage: " + ", ".join("%s %d" % kv for kv in sorted(tally.items())))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())

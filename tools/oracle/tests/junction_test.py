#!/usr/bin/env python3
"""Checks the oracle's --junctions windows against bwa on a random multi-contig reference.

bwa's text is T = F.rc(F), all contigs concatenated without separators. A read drawn across a
contig boundary of T (in F or in rc(F), either orientation) can be aligned there by bwa. samse
prints such a hit with flag 0x4 and all tags (spec 4.9); a hit across the F|rc(F) junction makes
the read unmapped (spec 1.6). For every read whose bwa record has flag 0x4 but a position and an
XM tag, the oracle (--bwa-compat --junctions) must report junction=<sides>:S with S equal to
bwa's score 30*XM + 110*XO + 40*(XG-XO) and S <= best_S. Every read bwa leaves unmapped while
the oracle maps it must carry a junction flag with S <= best_S.

  python3 -I tools/oracle/tests/junction_test.py [--seed S] [--reads N] [--bwa bwa]
"""
import argparse
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ORACLE = os.path.join(os.path.dirname(HERE), "oracle")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def revcomp(s):
    return "".join(COMP[c] for c in reversed(s))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--reads", type=int, default=2000)
    ap.add_argument("--bwa", default="bwa")
    ap.add_argument("--oracle", default=ORACLE)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    contigs = ["".join(rng.choice("ACGT") for _ in range(rng.randint(1500, 4000))) for _ in range(4)]
    F = "".join(contigs)
    T = F + revcomp(F)
    cuts, off = [], 0
    for c in contigs[:-1]:
        off += len(c)
        cuts += [off, 2 * len(F) - off]
    cuts.append(len(F))
    opts = ["-n", "0.01", "-o", "2", "-l", "16500"]
    with tempfile.TemporaryDirectory(prefix="oracle_jt_") as tmp:
        ref, fq = os.path.join(tmp, "ref.fa"), os.path.join(tmp, "reads.fq")
        with open(ref, "w") as f:
            for i, c in enumerate(contigs):
                f.write(">c%d\n%s\n" % (i, c))
        with open(fq, "w") as f:
            for i in range(a.reads):
                L = rng.randint(30, 90)
                b = rng.choice(cuts)
                s0 = b - rng.randint(1, L - 1)
                r = list(T[s0:s0 + L])
                for _ in range(rng.choice([0, 0, 1, 2])):
                    r[rng.randrange(L)] = rng.choice("ACGT")
                r = "".join(r)
                if rng.random() < 0.5:
                    r = revcomp(r)
                f.write("@r%d\n%s\n+\n%s\n" % (i, r, "I" * L))
        run = lambda cmd, out: subprocess.run(cmd, stdout=open(out, "w"), stderr=subprocess.DEVNULL, check=True)
        run([a.bwa, "index", ref], os.devnull)
        run([a.bwa, "aln"] + opts + [ref, fq], os.path.join(tmp, "r.sai"))
        run([a.bwa, "samse", ref, os.path.join(tmp, "r.sai"), fq], os.path.join(tmp, "r.sam"))
        run([a.oracle, "--bwa-compat", "--junctions"] + opts + [ref, fq], os.path.join(tmp, "o.tsv"))
        orc = {}
        for line in open(os.path.join(tmp, "o.tsv")):
            if line[0] != "#":
                c = line.rstrip("\n").split("\t")
                fl = dict(x.split("=", 1) if "=" in x else (x, "") for x in c[13].split(","))
                orc[c[0]] = (int(c[3]), int(c[4]), fl.get("junction"))
        n_overhang = n_unmapped = bad = 0
        for line in open(os.path.join(tmp, "r.sam")):
            if line[0] == "@":
                continue
            f = line.rstrip("\n").split("\t")
            flag = int(f[1])
            n_acc, best_S, junction = orc[f[0]]
            jS = int(junction.rsplit(":", 1)[1]) if junction else None
            tags = {t[:2]: t[5:] for t in f[11:]}
            if flag & 4 and f[3] != "0" and "XM" in tags:  # contig overhang: hit printed with tags
                n_overhang += 1
                xm, xo, xg = (int(tags[k]) for k in ("XM", "XO", "XG"))
                S = 30 * xm + 110 * xo + 40 * (xg - xo)
                if jS != S or (n_acc and S > best_S):
                    bad += 1
                    print("overhang %s: bwa S=%d, oracle junction=%s best_S=%d" % (f[0], S, junction, best_S))
            elif flag & 4 and n_acc:
                n_unmapped += 1
                if jS is None or jS > best_S:
                    bad += 1
                    print("unmapped %s: oracle best_S=%d junction=%s" % (f[0], best_S, junction))
    print("junction_test: %d reads, %d contig-overhang hits, %d junction-unmapped reads, %d bad" % (
        a.reads, n_overhang, n_unmapped, bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

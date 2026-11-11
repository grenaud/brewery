#!/usr/bin/env python3
"""Builds the paired-end part of the cli.align fixture (tests/data/rcrs_pairs*; test_align.sh).

  python3 -I tools/validate/make_pe_fixture.py [--seed 11] [--bwa bwa] [--brewery build/brewery]

Simulates 2x50 bp rCRS pairs with bench/sim_adna.py (60-400 bp molecules, 20% C. coli, moderate
and extreme damage), aligns the pool with bwa aln -n 0.01 -o 2 -l 16500 + sampe and picks pairs
by class: proper pairs, mates placed by bwa's Smith-Waterman rescue (XT:A:M), pairs with one or
both mates unmapped. Synthetic pairs cut from tests/data/rCRS.fa are added (names syn.*):
chimeras (mate 2 from elsewhere), FF and RF orientations, inserts far beyond the model, mate 2
with five transversions (beyond the -n budget, so only the rescue can place it) and mate 2 with
read Ns. The fixture is then aligned by bwa sampe on its own (its insert-size model comes from
these pairs) and by `brewery aln --bwa-compat`; pairs whose records differ for a documented
reason (pair_compare.py sampe: an end's single-end counts) are dropped until the two agree on
every pair. Writes rcrs_pairs_r1.fq.gz, rcrs_pairs_r2.fq.gz and rcrs_pairs.bwa.sam.gz (bwa run in
a temporary directory with relative names, so the files hold no local paths).
"""
import argparse
import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OPTS = ["-n", "0.01", "-o", "2", "-l", "16500"]
COMP = str.maketrans("ACGTN", "TGCAN")
QUOTA = [("proper", 60), ("rescued", 12), ("singleton", 8), ("unmapped", 6), ("discordant", 6)]


def rc(s):
    return s.translate(COMP)[::-1]


def run(cmd, out_path, cwd=None):
    with open(out_path, "w") as out:
        subprocess.run(cmd, stdout=out, stderr=subprocess.DEVNULL, check=True, cwd=cwd)


def read_fastq(path):
    out = []
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return out
            out.append((rec[0][1:].split()[0], rec[1].strip(), rec[3].strip()))


def write_pairs(tmp, prefix, pairs):
    for m in (0, 1):
        with open(os.path.join(tmp, "%s_r%d.fq" % (prefix, m + 1)), "w") as fh:
            for name, mates in pairs:
                seq, qual = mates[m]
                fh.write("@%s/%d\n%s\n+\n%s\n" % (name, m + 1, seq, qual))


def sampe(bwa, tmp, prefix):
    for m in ("1", "2"):
        run([bwa, "aln"] + OPTS + ["rCRS.fa", "%s_r%s.fq" % (prefix, m)], os.path.join(tmp, "r%s.sai" % m), cwd=tmp)
    out = os.path.join(tmp, prefix + ".bwa.sam")
    run([bwa, "sampe", "rCRS.fa", "r1.sai", "r2.sai", prefix + "_r1.fq", prefix + "_r2.fq"], out, cwd=tmp)
    return out


def records(path):
    """name -> [mate 1 fields, mate 2 fields]"""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            out.setdefault(f[0], [None, None])[0 if int(f[1]) & 0x40 else 1] = f
    return out


def classify(r1, r2):
    f1, f2 = int(r1[1]), int(r2[1])
    if f1 & 4 and f2 & 4:
        return "unmapped"
    if "XT:A:M" in r1 or "XT:A:M" in r2:
        return "rescued"
    if f1 & 4 or f2 & 4:
        return "singleton"
    return "proper" if f1 & 2 else "discordant"


def synthetic(rng, ref):
    qual = "I" * 50
    out = []

    def frag(n):
        beg = rng.randint(200, len(ref) - n - 200)
        return beg, ref[beg:beg + n]

    def damage(s):
        return "".join(("T" if c == "C" else c) if i < 4 and rng.random() < 0.3 else c for i, c in enumerate(s))

    for k in range(30):
        kind = ("chimera", "ff", "rf", "far", "rescue", "rescue", "n")[k % 7]
        beg, f = frag(rng.randint(100, 220))
        a, b = f[:50], rc(f)[:50]
        if kind == "chimera":
            b = rc(frag(80)[1])[:50]
        elif kind == "ff":
            b = f[-50:]
        elif kind == "rf":  # outward-facing
            a, b = rc(f[:50]), f[-50:]
        elif kind == "far":
            b = rc(ref[beg + 1500:beg + 1600])[:50]
        elif kind == "rescue":  # five transversions (A<->C, G<->T) spread over mate 2
            b = list(b)
            for i in (6, 15, 24, 33, 42):
                b[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}[b[i]]
            b = "".join(b)
        elif kind == "n":
            b = list(b)
            for i in rng.sample(range(50), 2):
                b[i] = "N"
            b = "".join(b)
        if rng.random() < 0.5:
            a, b = b, a
        out.append(("syn.%s_%02d" % (kind, k), ((damage(a), qual), (damage(b), qual))))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--bwa", default="bwa")
    ap.add_argument("--brewery", default=os.path.join(ROOT, "build/brewery"))
    ap.add_argument("--out", default=os.path.join(ROOT, "tests/data"))
    a = ap.parse_args()
    rng = random.Random(a.seed)
    ref_fa = os.path.join(ROOT, "data/ref/rCRS/rCRS.fa")  # bwa-indexed copy of tests/data/rCRS.fa
    with open(os.path.join(ROOT, "tests/data/rCRS.fa")) as fh:
        ref = "".join(l.strip() for l in fh if not l.startswith(">"))
    tmp = tempfile.mkdtemp(prefix="brewery_pe_fixture_")
    try:
        for ext in ("", ".amb", ".ann", ".bwt", ".pac", ".sa"):
            shutil.copy(ref_fa + ext, os.path.join(tmp, "rCRS.fa" + ext))
        pool = []
        for tag, extra in (("hi", []), ("ex", ["--dmg-terminal", "0.6", "--dmg-decay", "0.8", "--dmg-interior", "0.05"])):
            subprocess.run([sys.executable, "-I", os.path.join(ROOT, "bench/sim_adna.py"), "--ref", "rCRS.fa",
                            "--contam-fasta", os.path.join(ROOT, "data/sim/sources/ccoli_NC_022660.1.fa"),
                            "--contam-frac", "0.2", "--random-frac", "0", "--layout", "paired", "--read-len", "50",
                            "--len-mean", "140", "--len-sd", "50", "--min-len", "60", "--max-len", "400",
                            "-n", "3000", "--seed", str(a.seed + len(pool))] + extra + ["--out", tag + ".fq.gz"],
                           check=True, cwd=tmp, stderr=subprocess.DEVNULL)
            m1, m2 = read_fastq(os.path.join(tmp, tag + "_R1.fq.gz")), read_fastq(os.path.join(tmp, tag + "_R2.fq.gz"))
            pool += [("%s.%s" % (tag, x[0]), ((x[1], x[2]), (y[1], y[2]))) for x, y in zip(m1, m2)]
        write_pairs(tmp, "pool", pool)
        recs = records(sampe(a.bwa, tmp, "pool"))
        classes = {c: [] for c, _ in QUOTA}
        for name, _ in pool:
            classes[classify(*recs[name])].append(name)
        picked = set()
        for cls, quota in QUOTA:
            n = min(quota, len(classes[cls]))
            picked.update(rng.sample(classes[cls], n))
            sys.stderr.write("%-12s %4d picked of %d\n" % (cls, n, len(classes[cls])))
        pairs = [p for p in pool if p[0] in picked] + synthetic(rng, ref)

        for _ in range(5):
            write_pairs(tmp, "rcrs_pairs", pairs)
            bwa_out = sampe(a.bwa, tmp, "rcrs_pairs")
            brw_out = os.path.join(tmp, "brewery.sam")
            subprocess.run([a.brewery, "index", "-v", "1", "-p", "idx", "rCRS.fa"], check=True, cwd=tmp)
            run([a.brewery, "aln", "-v", "1", "--bwa-compat"] + OPTS + ["idx", "rcrs_pairs_r1.fq", "rcrs_pairs_r2.fq"],
                brw_out, cwd=tmp)
            lst = os.path.join(tmp, "diff.list")
            subprocess.run([sys.executable, "-I", os.path.join(ROOT, "tools/validate/pair_compare.py"), "sampe",
                            "--list", lst, bwa_out, brw_out], stdout=subprocess.DEVNULL)
            with open(lst) as fh:
                bad = {line.split("\t")[1] for line in fh}
            if not bad:
                break
            sys.stderr.write("dropping %d pairs that differ: %s\n" % (len(bad), " ".join(sorted(bad))))
            pairs = [p for p in pairs if p[0] not in bad]
        else:
            sys.exit("make_pe_fixture.py: bwa and BreWeRY still differ")
        recs = records(bwa_out)
        tally = {}
        for name, _ in pairs:
            c = classify(*recs[name])
            tally[c] = tally.get(c, 0) + 1
        sys.stderr.write("fixture: %d pairs, bwa sampe classes %s\n" % (len(pairs), tally))
        for src, dst in (("rcrs_pairs_r1.fq", "rcrs_pairs_r1.fq.gz"), ("rcrs_pairs_r2.fq", "rcrs_pairs_r2.fq.gz"),
                         ("rcrs_pairs.bwa.sam", "rcrs_pairs.bwa.sam.gz")):
            with open(os.path.join(tmp, src), "rb") as fh, gzip.GzipFile(os.path.join(a.out, dst), "wb", mtime=0) as out:
                out.write(fh.read())
        sys.stderr.write("wrote %s/rcrs_pairs_r1.fq.gz, rcrs_pairs_r2.fq.gz, rcrs_pairs.bwa.sam.gz\n" % a.out)
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    main()

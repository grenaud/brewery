#!/usr/bin/env python3
"""Builds the cli.align test fixture (tests/data/rcrs_reads.*; tests/scripts/test_align.sh).

  python3 -I tools/validate/make_e2e_fixture.py [--seed 7] [--bwa bwa] [--oracle tools/oracle/oracle]

Pools reads from three rCRS simulations (data/sim/rcrs: vi_dhigh and vi_extreme, first 20,000
merged reads each, and perfect_vi_ssextreme), aligns them with bwa aln -n 0.01 -o 2 -l 16500 +
samse and with the oracle (default mode), and picks reads by class so that the fixture covers
gapped hits, repeats, X1 > 0, MAPQ 25, damage rescues, read Ns, reference-N reads, the
circular-origin junction, both strands and unmapped contaminants. Names get a dataset prefix
(dh. ex. ss.). rCRS has no repeats and the simulations few indels and no Ns, so synthetic reads
cut from tests/data/rCRS.fa are added (prefix syn.): 1-3 bp deletions and insertions at least
10 bases from the ends, 1-3 read Ns, and reads over the reference N at chrM:3107, each with
random C->T / G->A damage and either strand. Then it writes, for all chosen reads:
  rcrs_reads.fq.gz                 the reads
  rcrs_reads.oracle_default.tsv.gz oracle --window --junctions --damage-decay 0.1 --damage-floor 0.1
                                   (BreWeRY's default: the positional damage model)
  rcrs_reads.oracle_constant.tsv.gz oracle --window --junctions (the constant model, --damage-decay 0)
  rcrs_reads.oracle_compat.tsv.gz  oracle --bwa-compat --window --junctions
  rcrs_reads.bwa.sam.gz            bwa aln -n 0.01 -o 2 -l 16500 + samse
All with the aDNA options and the reference tests/data/rCRS.fa (bwa and the oracle run in a
temporary directory with relative names, so the files hold no local paths).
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
POOL = [("dh", "vi_dhigh", 20000), ("ex", "vi_extreme", 20000), ("ss", "perfect_vi_ssextreme", 0)]
# class -> number of reads to pick
QUOTA = [("gapped", 25), ("repeat", 8), ("x1", 15), ("mapq25", 10), ("rescued_mt", 25), ("rescued_other", 8),
         ("ref_n", 4), ("junction", 3), ("gapped_default_only", 8), ("reverse", 25), ("forward", 25),
         ("unmapped", 20)]


COMP = str.maketrans("ACGTN", "TGCAN")


def synthetic_reads(rng):
    with open(os.path.join(ROOT, "tests/data/rCRS.fa")) as fh:
        ref = "".join(l.strip() for l in fh if not l.startswith(">"))
    out = []

    def emit(kind, k, seq):
        seq = "".join(("T" if c == "C" else "A" if c == "G" else c) if rng.random() < 0.08 else c for c in seq)
        if rng.random() < 0.5:
            seq = seq.translate(COMP)[::-1]
        out.append(("syn.%s_%02d" % (kind, k), seq, "I" * len(seq)))

    for k in range(30):
        kind = ("del", "ins", "n", "refn")[k % 4]
        n = rng.randint(40, 90)
        if kind == "refn":
            beg = rng.randint(3106 - n + 6, 3106 - 5)
        else:
            beg = rng.randint(0, len(ref) - n - 4)
        seq = ref[beg:beg + n]
        a = rng.randint(12, n - 15)
        g = rng.randint(1, 3)
        if kind == "del":
            seq = ref[beg:beg + a] + ref[beg + a + g:beg + n + g]
        elif kind == "ins":
            seq = seq[:a] + "".join(rng.choice("ACGT") for _ in range(g)) + seq[a:]
        elif kind == "n":
            seq = list(seq)
            for _ in range(g):
                seq[rng.randint(0, n - 1)] = "N"
            seq = "".join(seq)
        emit(kind, k, seq)
    return out


def read_fastq(path, n, prefix):
    out = []
    with gzip.open(path, "rt") as fh:
        while n == 0 or len(out) < n:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                break
            out.append((prefix + "." + rec[0][1:].split()[0], rec[1].strip(), rec[3].strip()))
    return out


def write_fastq(path, reads):
    with open(path, "w") as fh:
        for name, seq, qual in reads:
            fh.write("@%s\n%s\n+\n%s\n" % (name, seq, qual))


def run(cmd, out_path, cwd=None):
    with open(out_path, "w") as out:
        subprocess.run(cmd, stdout=out, stderr=subprocess.DEVNULL, check=True, cwd=cwd)


def bwa_sam(bwa, tmp, fq, out_path):
    """bwa aln + samse of tmp/<fq> against tmp/rCRS.fa (relative names)."""
    run([bwa, "aln"] + OPTS + ["rCRS.fa", fq], os.path.join(tmp, "reads.sai"), cwd=tmp)
    run([bwa, "samse", "rCRS.fa", "reads.sai", fq], out_path, cwd=tmp)


def parse_sam(path):
    recs = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            tags = {t[:2]: t[5:] for t in f[11:]}
            recs[f[0]] = (int(f[1]), f[5], int(f[4]), tags)
    return recs


def parse_oracle(path):
    o = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                f = line.rstrip("\n").split("\t")
                o[f[0]] = f
    return o


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--bwa", default="bwa")
    ap.add_argument("--oracle", default=os.path.join(ROOT, "tools/oracle/oracle"))
    ap.add_argument("--out", default=os.path.join(ROOT, "tests/data"))
    a = ap.parse_args()
    ref = os.path.join(ROOT, "data/ref/rCRS/rCRS.fa")  # bwa-indexed copy of tests/data/rCRS.fa
    rng = random.Random(a.seed)
    tmp = tempfile.mkdtemp(prefix="brewery_fixture_")
    try:
        for ext in ("", ".amb", ".ann", ".bwt", ".pac", ".sa"):
            shutil.copy(ref + ext, os.path.join(tmp, "rCRS.fa" + ext))
        pool = []
        for prefix, ds, n in POOL:
            pool += read_fastq(os.path.join(ROOT, "data/sim/rcrs", ds, "merged.fq.gz"), n, prefix)
        by_name = {r[0]: r for r in pool}
        write_fastq(os.path.join(tmp, "pool.fq"), pool)
        bwa_sam(a.bwa, tmp, "pool.fq", os.path.join(tmp, "pool.sam"))
        run([a.oracle, "--window", "--junctions", "-t", "4"] + OPTS + ["rCRS.fa", "pool.fq"],
            os.path.join(tmp, "pool.tsv"), cwd=tmp)
        sam, orc = parse_sam(os.path.join(tmp, "pool.sam")), parse_oracle(os.path.join(tmp, "pool.tsv"))

        classes = {c: [] for c, _ in QUOTA}
        for name, seq, _ in pool:
            flag, cigar, mapq, tags = sam[name]
            o = orc[name]
            bwa_mapped = not flag & 4
            flags = o[13]
            src = name.split(".")[1].split("_")[0]
            if "junction=" in flags:
                classes["junction"].append(name)
            if "ref_n" in flags:
                classes["ref_n"].append(name)
            if bwa_mapped:
                if int(tags.get("XO", "0")) > 0:
                    classes["gapped"].append(name)
                if int(tags.get("X0", "0")) > 1:
                    classes["repeat"].append(name)
                if int(tags.get("X1", "0")) > 0:
                    classes["x1"].append(name)
                if mapq == 25:
                    classes["mapq25"].append(name)
                classes["reverse" if flag & 16 else "forward"].append(name)
            elif int(o[3]) > 0:
                classes["rescued_mt" if src == "mt" else "rescued_other"].append(name)
                if any(c in o[12] for c in "ID"):
                    classes["gapped_default_only"].append(name)
            else:
                classes["unmapped"].append(name)
        picked = []
        seen = set()
        for cls, quota in QUOTA:
            cands = [x for x in classes[cls] if x not in seen]
            for x in rng.sample(cands, min(quota, len(cands))):
                seen.add(x)
                picked.append(x)
            sys.stderr.write("%-20s %4d picked of %d\n" % (cls, min(quota, len(cands)), len(cands)))
        picked.sort(key=lambda x: (x.split(".")[0], x))
        reads = [by_name[x] for x in picked] + synthetic_reads(rng)
        write_fastq(os.path.join(tmp, "rcrs_reads.fq"), reads)
        targets = {
            "rcrs_reads.oracle_default.tsv": [a.oracle, "--window", "--junctions", "--damage-decay", "0.1",
                                              "--damage-floor", "0.1"],
            "rcrs_reads.oracle_constant.tsv": [a.oracle, "--window", "--junctions"],
            "rcrs_reads.oracle_compat.tsv": [a.oracle, "--bwa-compat", "--window", "--junctions"],
        }
        for fname, cmd in targets.items():
            run(cmd + OPTS + ["rCRS.fa", "rcrs_reads.fq"], os.path.join(tmp, fname), cwd=tmp)
        bwa_sam(a.bwa, tmp, "rcrs_reads.fq", os.path.join(tmp, "rcrs_reads.bwa.sam"))
        for fname in ("rcrs_reads.fq", "rcrs_reads.oracle_default.tsv", "rcrs_reads.oracle_constant.tsv",
                      "rcrs_reads.oracle_compat.tsv",
                      "rcrs_reads.bwa.sam"):
            with open(os.path.join(tmp, fname), "rb") as src_fh, \
                    gzip.GzipFile(os.path.join(a.out, fname + ".gz"), "wb", mtime=0) as dst:
                dst.write(src_fh.read())
        sys.stderr.write("wrote %d reads to %s/rcrs_reads.*\n" % (len(reads), a.out))
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    main()

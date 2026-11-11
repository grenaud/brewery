#!/usr/bin/env python3
"""Tests of bench/steps.py (the step benchmark helpers): `merge` replaces rows by (step, dataset)
in place and keeps the other rows of a step; `row` bins endogenous records by length and damage.
The hg38 group (split endogenous / decoy runs) comes first in the report, with the ms/read of each part.
Also bench/seeds.py (the seed sweep table): lost / moved against bwa and decoys per length bin.

    python3 -I tests/scripts/test_steps.py
"""
import gzip
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
STEPS = os.path.join(ROOT, "bench", "steps.py")
sys.path.insert(0, os.path.join(ROOT, "bench"))
import steps  # noqa: E402
import seeds  # noqa: E402


def write_tsv(path, rows):
    with open(path, "w") as f:
        f.write("\t".join(steps.COLS) + "\n")
        for r in rows:
            f.write("\t".join(r.get(c, "-") for c in steps.COLS) + "\n")


def mk(step, dataset, cpu="1"):
    return {"step": step, "dataset": dataset, "cpu_s": cpu, "kind": "step"}


def merge(tmp, old, new):
    s, n = os.path.join(tmp, "s.tsv"), os.path.join(tmp, "n.tsv")
    write_tsv(s, old)
    write_tsv(n, new)
    subprocess.check_call([sys.executable, "-I", STEPS, "merge", s, n])
    return [(r["step"], r["dataset"], r["cpu_s"]) for r in steps.read_tsv(s)]


def test_merge(tmp):
    old = [mk("bwa", "a"), mk("bwa", "b"), mk("S0", "a"), mk("S0", "b"), mk("S1", "a")]
    # a re-run of S0 on dataset a only: replaced in place, S0/b kept
    assert merge(tmp, old, [mk("S0", "a", "9")]) == [
        ("bwa", "a", "1"), ("bwa", "b", "1"), ("S0", "a", "9"), ("S0", "b", "1"), ("S1", "a", "1")]
    # a new dataset of an existing step goes after that step's rows; a new step goes last
    assert merge(tmp, old, [mk("S0", "c", "7"), mk("S2", "a", "5")]) == [
        ("bwa", "a", "1"), ("bwa", "b", "1"), ("S0", "a", "1"), ("S0", "b", "1"), ("S0", "c", "7"),
        ("S1", "a", "1"), ("S2", "a", "5")]
    # a full re-run of a step keeps its place
    assert merge(tmp, old, [mk("S0", "a", "3"), mk("S0", "b", "4")])[2:4] == [("S0", "a", "3"), ("S0", "b", "4")]
    print("ok - merge replaces (step, dataset) rows in place")


def test_bins(tmp):
    pr = os.path.join(tmp, "pr.tsv.gz")
    with gzip.open(pr, "wt") as f:
        f.write("id\tmate\tsrc\tcls\tlen\tndmg\twrap\toutcome\tmapq\trname\tpos\tstrand\n")
        for i, (src, ln, nd, out, mq) in enumerate([("hum", 25, 0, "correct", 37), ("hum", 45, 3, "wrong", 30),
                                                     ("hum", 80, 7, "correct", 10), ("ecoli", 40, 0, "correct", 25)]):
            f.write("r%d\t0\t%s\tmerged\t%d\t%d\tlinear\t%s\t%d\tchr1\t1\t+\n" % (i, src, ln, nd, out, mq))
    k = steps.accuracy(pr, None, "hum", "ccoli,ecoli,rnd")
    assert k["endo_n"] == 3 and k["endo_correct_merged"] == 2 and k["endo_correct_q25"] == 1
    assert k["endo_wrong"] == 1 and k["fp_mapped"] == 1 and k["fp_q25"] == 1
    assert k["len_bins"] == "<30=1:1:1:0;30-39=0:0:0:0;40-49=1:0:0:1;50-69=0:0:0:0;70+=1:1:0:0", k["len_bins"]
    assert k["dmg_bins"] == "0=1:1:1:0;1=0:0:0:0;2=0:0:0:0;3=1:0:0:1;4=0:0:0:0;5+=1:1:0:0", k["dmg_bins"]
    print("ok - length and damage bins")


def test_seeds():
    row = lambda src, ln, out, mq: {"src": src, "len": str(ln), "outcome": out, "mapq": str(mq)}
    P = {("a", "0"): row("hum", 25, "unmapped", -1), ("b", "0"): row("hum", 45, "wrong", 0),
         ("c", "0"): row("hum", 45, "wrong", 0), ("d", "0"): row("hum", 80, "correct", 37),
         ("e", "0"): row("ecoli", 35, "correct", 30), ("f", "0"): row("rnd", 35, "unmapped", -1)}
    B = {("a", "0"): row("hum", 25, "correct", 37), ("b", "0"): row("hum", 45, "correct", 0),
         ("c", "0"): row("hum", 45, "correct", 20), ("d", "0"): row("hum", 80, "correct", 37)}
    tot = seeds.new()
    bins = {b[2]: seeds.new() for b in seeds.LEN_BINS}
    seeds.score(P, B, {"hum"}, {"ccoli", "ecoli", "rnd"}, tot, bins)
    # b: both at MAPQ 0 (a random repeat copy) is not moved; c is
    assert (tot["n"], tot["correct"], tot["lost"], tot["moved"]) == (4, 1, 1, 1), tot
    assert (tot["fp_n"], tot["fp"], tot["fp_q25"]) == (2, 1, 1), tot
    assert bins["<30"]["lost"] == 1 and bins["40-49"]["moved"] == 1 and bins["30-39"]["fp_q25"] == 1
    assert bins["70+"]["correct"] == 1
    print("ok - seeds.py lost / moved / decoys per length bin")


def test_summary(tmp):
    # bwa, two steps and a check row on two groups: the summary has one row per step and bwa
    # (no check row), with Δ against the previous step and the factor against bwa.
    def r(step, kind, group, dataset, cpu, cor, fp):
        return {"step": step, "kind": kind, "date": "d", "bin": "b", "opts": "-n 0.01 -o 2 -l 16500", "group": group,
                "dataset": dataset, "reads": "10", "cpu_s": cpu, "wall_s": "1", "rss_mb": "1", "endo_correct_merged": cor,
                "endo_correct_mates": "0", "fp_q25": fp}
    rows = []
    for st, kind, cpu, cor in (("bwa_adna", "bwa", "100", "50"), ("S1", "step", "50", "60"), ("S1c", "check", "70", "60"),
                               ("S1f", "mode", "20", "59"), ("S2", "step", "25", "61")):
        rows.append(r(st, kind, "rcrs", "vi_dhigh", cpu, cor, "3"))
        rows.append(r(st, kind, "perfect", "perfect_vi_none", cpu, cor, "1"))
    s, out = os.path.join(tmp, "s.tsv"), os.path.join(tmp, "STEPS.md")
    write_tsv(s, rows)
    subprocess.check_call([sys.executable, "-I", STEPS, "report", s, out])
    text = open(out).read()
    summary = text[text.index("## Summary"):text.index("## rCRS")]
    lines = [l for l in summary.splitlines() if l.startswith("| ") and not l.startswith("| step")]
    assert [l.split(" | ")[0] for l in lines] == ["| bwa_adna", "| S1", "| S1f *(mode)*", "| S2"], lines
    assert "20.0 s (-60%, 0.20x) / 59 (-1, +9 bwa) / 3" in lines[2], lines[2]
    assert "25.0 s (-50%, 0.25x) / 61 (+1, +11 bwa) / 3" in lines[3], lines[3]
    assert "50.0 s (0.50x) / 60 (+10 bwa) / 1" in lines[1], lines[1]
    print("ok - summary table")


def test_hg38_split(tmp):
    # each damage level is aligned as an _endo and a _decoy run: the group sums them and shows the ms/read
    # of each part against bwa; the hg38 group is the first group section and the first summary column
    def r(step, kind, dataset, reads, cpu, cor, fp):
        return {"step": step, "kind": kind, "date": "d", "bin": "b", "opts": "-n 0.01 -o 2 -l 16500", "group": "hg38",
                "dataset": dataset, "reads": reads, "cpu_s": cpu, "wall_s": "1", "rss_mb": "5", "endo_n": reads if dataset.endswith("_endo") else "-",
                "endo_correct_merged": cor if dataset.endswith("_endo") else "-", "endo_correct_mates": "0",
                "fp_mapped": fp, "fp_q25": fp}
    rows = [r("bwa_adna", "bwa", "hg38_vi_none_endo", "100", "10", "80", "-"), r("bwa_adna", "bwa", "hg38_vi_none_decoy", "200", "40", "-", "4"),
            r("S3", "check", "hg38_vi_none_endo", "100", "5", "90", "-"), r("S3", "check", "hg38_vi_none_decoy", "200", "10", "-", "6"),
            {"step": "S0", "kind": "step", "group": "chr1", "dataset": "chr1_vi_none", "reads": "10", "cpu_s": "1", "wall_s": "1", "rss_mb": "1"}]
    s, out = os.path.join(tmp, "s.tsv"), os.path.join(tmp, "STEPS.md")
    write_tsv(s, rows)
    subprocess.check_call([sys.executable, "-I", STEPS, "report", s, out, "--hg38-molecules", "500"])
    text = open(out).read()
    assert text.index("## hg38 whole-genome") < text.index("## hg38 chr1"), "hg38 group first"
    assert "| step | hg38 | chr1 |" in text, "hg38 first in the summary"
    sec = text[text.index("## hg38 whole-genome"):text.index("## hg38 chr1")]
    assert "the same 500 molecules" in sec and "aligned in two" in sec, sec
    row = next(l for l in sec.splitlines() if l.startswith("| S3 *(check)*"))
    # total 15 s / 300 reads; endogenous 5 s / 100 = 50 ms (0.50x bwa's 100), decoy 10 s / 200 = 50 ms (0.25x)
    assert "| 15.0 |" in row and "| 50.000 | 50.000 | 0.50x | 50.000 | 0.25x |" in row, row
    assert "| 90 | 90.00 |" in row, row
    print("ok - hg38 group: split endogenous / decoy ms/read, first in the report")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        test_merge(tmp)
        test_bins(tmp)
        test_summary(tmp)
        test_hg38_split(tmp)
    test_seeds()


if __name__ == "__main__":
    main()

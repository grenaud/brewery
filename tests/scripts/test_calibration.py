#!/usr/bin/env python3
"""Tests of bench/calibration.py (the damage-rule calibration sweep): `score` counts endogenous,
bwa-relative, decoy and NuMT outcomes of one dataset; `table` sums them per config and flags the
Pareto frontier (gain over bwa against decoys at MAPQ >= 25).

    python3 -I tests/scripts/test_calibration.py
"""
import gzip
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CAL = os.path.join(ROOT, "bench", "calibration.py")
HDR = "id\tmate\tsrc\tcls\tlen\tndmg\twrap\toutcome\tmapq\trname\tpos\tstrand\n"


def per_read(path, rows):
    with gzip.open(path, "wt") as f:
        f.write(HDR)
        for i, (src, ln, nd, out, mq) in enumerate(rows):
            f.write("r%d\t0\t%s\tmerged\t%d\t%d\tlinear\t%s\t%d\tchrM\t1\t+\n" % (i, src, ln, nd, out, mq))


def run(*args):
    return subprocess.run([sys.executable, "-I", CAL] + list(args), check=True, capture_output=True, text=True).stdout


def main():
    fails = 0

    def check(cond, msg):
        nonlocal fails
        if not cond:
            fails += 1
            print("FAIL:", msg)

    with tempfile.TemporaryDirectory() as tmp:
        bwa = [("mt", 40, 0, "correct", 37), ("mt", 25, 6, "unmapped", -1), ("mt", 50, 1, "correct", 37),
               ("mt", 60, 0, "correct", 37), ("bact", 25, 0, "unmapped", -1), ("bact", 30, 0, "unmapped", -1),
               ("numt", 40, 0, "unmapped", -1), ("mt", 45, 0, "correct", 0)]
        ours = [("mt", 40, 0, "correct", 37), ("mt", 25, 6, "correct", 37), ("mt", 50, 1, "unmapped", -1),
                ("mt", 60, 0, "correct", 20), ("bact", 25, 0, "correct", 25), ("bact", 30, 0, "wrong", 20),
                ("numt", 40, 0, "wrong", 37), ("mt", 45, 0, "wrong", 0)]
        b, o = os.path.join(tmp, "b.tsv.gz"), os.path.join(tmp, "o.tsv.gz")
        per_read(b, bwa)
        per_read(o, ours)
        t = os.path.join(tmp, "t")
        with open(t, "w") as f:
            f.write("1.5 4.0 0.5 1000\n")
        hdr = run("header").rstrip("\n").split("\t")
        row = run("score", "--config", "c1", "--dataset", "vi_x", "--group", "rcrs", "--per-read", o, "--bwa-per-read", b,
                  "--endo", "mt", "--fp", "bact", "--numt", "numt", "--time", t).rstrip("\n").split("\t")
        r = dict(zip(hdr, row))
        check(r["cpu_s"] == "4.50", "cpu = user + sys: %s" % r["cpu_s"])
        check(r["endo_n"] == "5" and r["endo_correct"] == "3", "endogenous counts %s" % r)
        check(r["bwa_endo_correct"] == "4", "bwa correct")
        check(r["bwa_lost"] == "1", "lost: bwa correct, here unmapped")
        check(r["bwa_moved"] == "0", "moved: both MAPQ 0 is a random repeat copy, not moved")
        check(r["bwa_q25_drop"] == "1", "MAPQ 37 -> 20 on a correct read")
        check(r["endo_wrong"] == "1", "wrong")
        check(r["fp_mapped"] == "2" and r["fp_q20"] == "2" and r["fp_q25"] == "1" and r["fp_q30"] == "0", "decoys %s" % r)
        check(r["numt_mapped"] == "1" and r["bwa_numt_mapped"] == "0", "NuMT")
        check(r["dmg_ok_5+"] == "1" and r["len_ok_<30"] == "1", "bins")

        # table: two configs over the three groups; c2 gains less with fewer decoys (both on the frontier),
        # c3 is dominated by c2
        rows = os.path.join(tmp, "rows.tsv")
        cfgs = os.path.join(tmp, "cfg.tsv")

        def line(cfg, group, ds, correct, bwa_correct, fp25):
            v = {c: "0" for c in hdr}
            v.update(config=cfg, group=group, dataset=ds, endo_correct=str(correct), bwa_endo_correct=str(bwa_correct),
                     fp_q25=str(fp25), endo_n="10")
            return "\t".join(v[c] for c in hdr) + "\n"
        with open(rows, "w") as f:
            f.write("\t".join(hdr) + "\n")
            for cfg, gain, fp in (("c1", 10, 5), ("c2", 8, 1), ("c3", 7, 2)):
                f.write(line(cfg, "rcrs", "vi_x", 100 + gain, 100, fp))
                f.write(line(cfg, "perfect", "perfect_x", 10, 10, 0))
                f.write(line(cfg, "chr21", "endo", 10, 10, 0))
        with open(cfgs, "w") as f:
            f.write("c1\t--x\nc2\t--y\nc3\t\n")
        out = os.path.join(tmp, "table.tsv")
        run("table", rows, cfgs, out, "--md", os.path.join(tmp, "t.md"))
        T = {}
        with open(out) as f:
            h = f.readline().rstrip("\n").split("\t")
            for ln in f:
                d = dict(zip(h, ln.rstrip("\n").split("\t")))
                T[d["config"]] = d
        check(T["c1"]["gain"] == "10" and T["c1"]["fp25"] == "5", "table sums %s" % T["c1"])
        check(T["c1"]["pareto_fp"] == "1" and T["c2"]["pareto_fp"] == "1" and T["c3"]["pareto_fp"] == "0", "Pareto flags")
    print("ok" if not fails else "%d failure(s)" % fails)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())

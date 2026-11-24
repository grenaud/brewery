#!/usr/bin/env python3
"""Deterministic inputs for the rCRS gargammel benchmark (stdlib only; python3 -I).

  make_inputs.py lengths <vi|ch> > lengths.tsv      fragSim -f size-frequency file
  make_inputs.py matrix  <name> <outdir>            deamSim -matfile <outdir>/<name>{5,3}.dat

Length distributions (shapes eyeballed from SAFARI supplement Fig. S1, but with the lower
cut-off moved from ~35 bp down to 20 bp so that the <30 bp bin is populated):
  vi  "Vindija-like":     LogNormal(mu=3.90, sigma=0.38), 20..250 bp
                          (mode ~43, median ~49, mean ~52; ~3% > 100 bp)
  ch  "Chagyrskaya-like": 0.97 LogNormal(4.00, 0.50) + 0.03 LogNormal(5.52, 0.30), 20..500 bp
                          (mode ~43, median ~56, heavier tail; ~2% > 240 bp, which stay
                          unmerged with 2x125 reads and give real read pairs)
Frequencies are the log-normal density integrated over [L-0.5, L+0.5), renormalized.

Damage matrices (gargammel .dat format: 12 substitution columns, 5' file rows = distance
from the 5' end 0..n-1, 3' file rows listed interior..terminal; deamSim uses the last row
for the rest of each half of the molecule unless -last is given):
  extreme    double-stranded: C>T at the 5' end and G>A at the 3' end with
             p(i) = 0.20 + 0.30 * 0.85^i  (i = distance from the end, rows 0..24),
             i.e. 0.50 at the terminal base, 0.33 at i=5, 0.26 at i=10, ~0.20 interior
  ssextreme  single-stranded: same p(i), but C>T at both ends
The SAFARI matrices (none, dmid, dhigh, single) are copied verbatim from
JoshuaDanielRubin/SAFARI_paper_data and are not generated here.
"""
import math
import sys

COLS = ["A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G"]

LENGTHS = {
    "vi": dict(lo=20, hi=250, comps=[(1.0, 3.90, 0.38)]),
    "ch": dict(lo=20, hi=500, comps=[(0.97, 4.00, 0.50), (0.03, 5.52, 0.30)]),
}


def lncdf(x, mu, s):
    if x <= 0:
        return 0.0
    return 0.5 * (1.0 + math.erf((math.log(x) - mu) / (s * math.sqrt(2.0))))


def lengths(name):
    d = LENGTHS[name]
    w = []
    for L in range(d["lo"], d["hi"] + 1):
        p = sum(c * (lncdf(L + 0.5, mu, s) - lncdf(L - 0.5, mu, s)) for c, mu, s in d["comps"])
        w.append((L, p))
    tot = sum(p for _, p in w)
    for L, p in w:
        sys.stdout.write("%d\t%.8g\n" % (L, p / tot))


def p_ext(i):
    return 0.20 + 0.30 * 0.85 ** i


def write_mat(path, rows, is3):
    with open(path, "w") as o:
        o.write("\t" + "\t".join(COLS) + "\n")
        n = len(rows)
        order = range(n - 1, -1, -1) if is3 else range(n)  # 3' file: interior first, terminal last
        for i in order:
            idx = -i if is3 else i
            vals = rows[i]
            o.write(str(idx) + "\t" + "\t".join("%.6g [0..0]" % vals.get(c, 0.0) for c in COLS) + "\n")


def matrix(name, outdir):
    n = 25
    if name == "extreme":
        r5 = [{"C>T": p_ext(i)} for i in range(n)]
        r3 = [{"G>A": p_ext(i)} for i in range(n)]
    elif name == "ssextreme":
        r5 = [{"C>T": p_ext(i)} for i in range(n)]
        r3 = [{"C>T": p_ext(i)} for i in range(n)]
    else:
        sys.exit("unknown matrix " + name)
    write_mat("%s/%s5.dat" % (outdir, name), r5, False)
    write_mat("%s/%s3.dat" % (outdir, name), r3, True)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "lengths":
        lengths(sys.argv[2])
    elif len(sys.argv) >= 4 and sys.argv[1] == "matrix":
        matrix(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)

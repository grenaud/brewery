#!/usr/bin/env python3
"""11_graphical_abstract.py -- overview figure (figS_overview; Figure 1 of the earlier drafts, now in the Supplement).

    python3 11_graphical_abstract.py [--results ../results] [--out ../paper/figures]

(a) measured sources of read-reference differences per read (results/error_budget.tsv), for four datasets
    of the genome of the main text (paperlib.MAIN_GENOME, hg38; the first genome of config.sh GENOMES with
    an error budget otherwise);
(b) a damaged read as seen by an aligner that counts every mismatch equally;
(c) the same read on the RY alphabet (BreWeRY search) and its verification in DNA space with the
    position-dependent damage probability delta(x), which BreWeRY estimates from the reads by default
    (the parameters drawn, 0.3 at the ends, decay 0.1, 0.1 inside, are an example: the fixed model).
"""
import argparse
import csv
import importlib.util
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("paperlib", os.path.join(HERE, "paperlib.py"))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)
# datasets of panel (a): (divergence, damage, label) per genome
SCENARIOS = {
    "hg38": [("low", "low", "Present-day human\nlow damage"), ("mid", "mid", "45 ka Eurasian\nmedium damage"),
             ("high", "mid", "Neanderthal\nmedium damage"), ("high", "high", "Neanderthal\nhigh damage")],
    "yeast": [("low", "low", "Yeast, same population\nlow damage"), ("low", "high", "Yeast, same population\nhigh damage"),
              ("high", "low", "Wild Asian yeast\nlow damage"), ("high", "high", "Wild Asian yeast\nhigh damage")],
    "sequoia": [("low", "low", "Present-day sequoia\nlow damage"), ("high", "high", "Archaic sequoia\nhigh damage")],
}
SCENARIOS["human"] = SCENARIOS["hg38"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
C_DMG, C_DIV, C_SEQ, C_OK = "#eb6834", "#2a78d6", "#52514e", "#008300"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "pdf.fonttype": 42})

REF = "CCATGCAGTTCAGGATCCTAGCAATCGTGG"
# read = reference with: C>T at 0 and 1 (5' damage), A>T transversion at 13 (divergence),
# C>T at 21 (interior damage), G>A at 28 and 29 (3' damage); G>T at 13 is a transversion (divergence)
EVENTS = {0: ("T", "dmg"), 1: ("T", "dmg"), 13: ("T", "div"), 21: ("T", "dmg"), 28: ("A", "dmg"), 29: ("A", "dmg")}
assert all(REF[i] == {"dmg": "C", "div": REF[i]}[t] or (t == "dmg" and REF[i] == "G" and b == "A")
           for i, (b, t) in EVENTS.items())
READ = "".join(EVENTS[i][0] if i in EVENTS else b for i, b in enumerate(REF))
RY = {"A": "R", "G": "R", "C": "Y", "T": "Y"}


def delta(x, end=0.3, lam=0.1, floor=0.1):
    return floor + (end - floor) * (1 - lam) ** x


def draw_seq(ax, x0, y, seq, colors=None, w=0.0255, fs=6.2, weight="normal"):
    for i, ch in enumerate(seq):
        c = (colors or {}).get(i)
        if c:
            ax.add_patch(Rectangle((x0 + i * w - w * 0.45, y - 0.022), w * 0.9, 0.044, color=c, lw=0, alpha=0.9,
                                   transform=ax.transAxes))
        ax.text(x0 + i * w, y, ch, ha="center", va="center", family="DejaVu Sans Mono", fontsize=fs,
                color="white" if c else INK, transform=ax.transAxes, fontweight=weight)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    eb = {}
    p = os.path.join(a.results, "error_budget.tsv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p), delimiter="\t"):
            eb[(r["genome"], r["divergence"], r["damage"])] = r

    fig = plt.figure(figsize=(7.2, 3.9))
    # ---------------------------------------------------------------- (a) error budget
    axa = fig.add_axes([0.145, 0.22, 0.18, 0.58])
    scen = []
    for g in [C.MAIN_GENOME] + C.SUPP_GENOMES:
        scen = [(g, dv, dm, lab) for dv, dm, lab in SCENARIOS.get(g, []) if (g, dv, dm) in eb]
        if scen:
            break
    if not scen:
        raise SystemExit("11_graphical_abstract.py: no error budget for the genomes %s (run 07_error_budget.py)" % C.GENOMES)
    print("panel (a): %s" % ", ".join("%s %s/%s" % s[:3] for s in scen))
    for i, (g, dv, dm, lab) in enumerate(scen):
        r = eb[(g, dv, dm)]
        left = 0
        for k, c in (("damage", C_DMG), ("divergence", C_DIV), ("sequencing", C_SEQ)):
            v = float(r["per_read_" + k])
            axa.barh(i, v, left=left, color=c, height=0.62, edgecolor="white", lw=0.6)
            left += v
    axa.set_yticks(range(len(scen)))
    axa.set_yticklabels([s[3] for s in scen], fontsize=6.3)
    axa.invert_yaxis()
    axa.set_xlabel("differences to the reference per read")
    for s in ("top", "right"):
        axa.spines[s].set_visible(False)
    axa.grid(axis="x", color=GRID, lw=0.5)
    axa.set_axisbelow(True)
    axa.text(-0.6, 1.2, "a  What makes aDNA reads differ\n    from the reference", transform=axa.transAxes,
             fontsize=7.5, fontweight="bold", va="top")
    hs = [Rectangle((0, 0), 1, 1, color=c) for c in (C_DMG, C_DIV, C_SEQ)]
    fig.legend(hs, ["post-mortem damage", "divergence", "sequencing error"], loc="lower center",
               bbox_to_anchor=(0.19, 0.0), ncol=3, frameon=False, fontsize=5.6, handlelength=1, columnspacing=0.8)

    # ---------------------------------------------------------------- (b) uniform mismatches
    axb = fig.add_axes([0.40, 0.53, 0.59, 0.45])
    axb.axis("off")
    axb.text(0.0, 0.97, "b  Current practice: every mismatch costs the same", transform=axb.transAxes,
             fontsize=7.5, fontweight="bold", va="top")
    x0 = 0.16
    axb.text(0.0, 0.70, "reference", transform=axb.transAxes, va="center", color=INK2, fontsize=6.2)
    axb.text(0.0, 0.54, "read", transform=axb.transAxes, va="center", color=INK2, fontsize=6.2)
    draw_seq(axb, x0, 0.70, REF)
    cols = {i: (C_DMG if t == "dmg" else C_DIV) for i, (_, t) in EVENTS.items()}
    draw_seq(axb, x0, 0.54, READ, cols)
    axb.text(x0 - 0.02, 0.36, "5'", transform=axb.transAxes, color=INK2, fontsize=6)
    axb.text(x0 + 29 * 0.0255 + 0.01, 0.36, "3'", transform=axb.transAxes, color=INK2, fontsize=6)
    axb.text(0.0, 0.22,
             "6 mismatches, each costing the same. bwa aln -n 0.01 allows 3 differences in a 30 bp read:\n"
             "the read is lost, unless the budget is relaxed for every read, bacterial reads included.",
             transform=axb.transAxes, fontsize=6.3, color=INK, va="center")

    # ---------------------------------------------------------------- (c) BreWeRY
    axc = fig.add_axes([0.40, 0.02, 0.59, 0.49])
    axc.axis("off")
    axc.text(0.0, 0.97, "c  BreWeRY: search on purines (R) and pyrimidines (Y)",
             transform=axc.transAxes, fontsize=7.5, fontweight="bold", va="top")
    axc.text(0.0, 0.80, "reference (RY)", transform=axc.transAxes, va="center", color=INK2, fontsize=6.2)
    axc.text(0.0, 0.68, "read (RY)", transform=axc.transAxes, va="center", color=INK2, fontsize=6.2)
    ry_ref = "".join(RY[b] for b in REF)
    ry_read = "".join(RY[b] for b in READ)
    draw_seq(axc, x0, 0.80, ry_ref)
    draw_seq(axc, x0, 0.68, ry_read, {i: C_DIV for i in range(len(REF)) if ry_ref[i] != ry_read[i]})
    axc.text(0.0, 0.565, "Damage is invisible: 1 RY difference, found by backtracking on a 2-letter FM-index.",
             transform=axc.transAxes, fontsize=6.3, va="center")
    axc.text(0.0, 0.455, "Verification in DNA space, cost of each difference:", transform=axc.transAxes, fontsize=6.3,
             va="center")
    costs = []
    L = len(REF)
    for i, (b, t) in sorted(EVENTS.items()):
        if t == "div":
            costs.append((i, 30))
        else:
            x = i if b == "T" else L - 1 - i
            costs.append((i, min(30, round(-10 * __import__("math").log10(delta(x))))))
    for i, c in costs:
        axc.text(x0 + i * 0.0255, 0.345, str(c), transform=axc.transAxes, ha="center", va="center", fontsize=6.2,
                 color=C_DIV if c == 30 else C_DMG, fontweight="bold")
    axc.text(0.0, 0.345, "cost", transform=axc.transAxes, va="center", color=INK2, fontsize=6.2)
    axc.text(0.0, 0.03,
             "A damage event costs $-10\\log_{10}\\delta(x)$, with $\\delta(x)$\nestimated from the reads "
             "(here 5 at the ends,\n10 inside); a mismatch costs 30. Accepted:\n"
             "1 mismatch and 5 damage events, as expected.",
             transform=axc.transAxes, fontsize=6.3, va="bottom")
    # inset: delta(x)
    axi = fig.add_axes([0.80, 0.045, 0.17, 0.13])
    xs = list(range(L))
    axi.plot(xs, [max(delta(x), delta(L - 1 - x)) for x in xs], color=C_DMG, lw=1.2)
    axi.set_ylim(0, 0.33)
    axi.set_xticks([0, L - 1])
    axi.set_xticklabels(["5'", "3'"], fontsize=5.5)
    axi.set_yticks([0.1, 0.3])
    axi.tick_params(labelsize=5.5, length=2)
    axi.set_ylabel("$\\delta(x)$", fontsize=6.5, labelpad=1)
    for s in ("top", "right"):
        axi.spines[s].set_visible(False)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, "figS_overview.%s" % ext), dpi=300)
    print("written", os.path.join(a.out, "figS_overview.pdf"))


if __name__ == "__main__":
    main()

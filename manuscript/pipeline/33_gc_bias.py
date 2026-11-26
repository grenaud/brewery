#!/usr/bin/env python3
"""33_gc_bias.py -- GC bias of the aligners on the three empirical teeth (the author's request of 2026-11-21).

    python3 33_gc_bias.py [--paper DIR] [--results ../results] [--out ../paper/figures] [--window 10000]

1. Coverage against GC content: GRCh38 is cut into windows of --window bases (windows with more than 10% N are
   left out); the GC content of each window is computed once (cached in results/gc_windows_<w>.tsv.gz). For each
   tooth and aligner, primary alignments with MAPQ >= 25 are counted per window (by start position); the reads per
   window of each 1% GC bin, divided by the mean over all windows, give the normalized coverage (1 = no bias).
2. GC content of the reads (SEQ, the read as sequenced): reads mapped with MAPQ >= 25, mapped with MAPQ < 25, and
   unmapped, per tooth and aligner; and the reads mapped with MAPQ >= 25 by BreWeRY but not by bwa aln -n 0.01 -o 2
   -l 16500, by bwa aln but not by BreWeRY, and by both.
Inputs: runs/hg38/emp_<tooth>/<method>/out.{cram,bam} (CRAM read with the reference). Outputs: results/gc_coverage.tsv,
results/gc_reads.tsv, figure figS_gc_bias (pdf, png).
"""
import argparse
import gzip
import importlib.util
import os
import subprocess
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REF = "/home/gabriel/projects/BreWeRY/data/paper/ref/hg38_primary.fa"
TEETH = ["V7T", "H4T", "H6T"]
METHODS = ["bwa_adna", "bwa_default", "bowtie2", "strobealign_hry_as60", "brewery", "brewery_fixed", "brewery_adna"]
GC_TABLE = bytes.maketrans(b"gcGC", b"\x01\x01\x01\x01")


def gc_frac(seq):
    s = seq.upper()
    n = len(s) - s.count("N")
    return (s.count("G") + s.count("C")) / n if n else None


def windows(results, w):
    """{contig: [gc or None per window]}, cached."""
    cache = os.path.join(results, "gc_windows_%d.tsv.gz" % w)
    win = defaultdict(list)
    if os.path.exists(cache):
        with gzip.open(cache, "rt") as fh:
            for line in fh:
                c, i, g = line.rstrip("\n").split("\t")
                win[c].append(None if g == "NA" else float(g))
        return win
    def flush(name, chunks):
        s = b"".join(chunks).upper()
        for i in range(0, len(s), w):
            x = s[i:i + w]
            n = x.count(b"N")
            gcv = None
            if len(x) == w and n <= 0.1 * w:
                gcv = (x.count(b"G") + x.count(b"C")) / (w - n)
            win[name].append(gcv)
    name, chunks = None, []
    with open(REF, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    flush(name, chunks)
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.rstrip())
    if name is not None:
        flush(name, chunks)
    with gzip.open(cache, "wt") as o:
        for c, v in win.items():
            for i, g in enumerate(v):
                o.write("%s\t%d\t%s\n" % (c, i, "NA" if g is None else "%.5f" % g))
    return win


def alignments(path):
    cmd = ["samtools", "view", "-F", "0x900"]
    if path.endswith(".cram"):
        cmd += ["-T", REF]
    p = subprocess.Popen(cmd + [path], stdout=subprocess.PIPE, text=True, bufsize=1 << 20,
                         env=dict(os.environ, REF_CACHE="/nonexistent"))
    for line in p.stdout:
        f = line.split("\t", 10)
        yield f[0], int(f[1]), f[2], int(f[3]), int(f[4]), f[9]
    p.wait()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="/home/gabriel/projects/BreWeRY/data/paper")
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "paper", "figures"))
    ap.add_argument("--window", type=int, default=10000)
    a = ap.parse_args()
    w = a.window
    win = windows(a.results, w)
    nwin_bin = defaultdict(int)
    for c, v in win.items():
        for g in v:
            if g is not None:
                nwin_bin[int(g * 100)] += 1
    n_windows = sum(nwin_bin.values())
    cov_rows, read_rows = [], []
    for t in TEETH:
        q25 = {}
        for m in METHODS:
            d = os.path.join(a.paper, "runs", "hg38", "emp_" + t, m)
            f = next((os.path.join(d, x) for x in ("out.cram", "out.bam") if os.path.exists(os.path.join(d, x))), None)
            if f is None:
                continue
            reads_bin = defaultdict(int)
            hist = {k: defaultdict(int) for k in ("mapped_q25", "mapped_lowq", "unmapped")}
            names = set()
            gcs = {}
            n_tot = 0
            for name, flag, rname, pos, mapq, seq in alignments(f):
                n_tot += 1
                g = gc_frac(seq)
                if flag & 4:
                    k = "unmapped"
                elif mapq >= 25:
                    k = "mapped_q25"
                    names.add(name)
                    v = win.get(rname)
                    i = (pos - 1) // w
                    if v is not None and i < len(v) and v[i] is not None:
                        reads_bin[int(v[i] * 100)] += 1
                else:
                    k = "mapped_lowq"
                if g is not None:
                    hist[k][int(g * 100)] += 1
                    if m in ("brewery", "bwa_adna"):
                        gcs[name] = g
            mean = sum(reads_bin.values()) / n_windows
            for b in sorted(nwin_bin):
                cov_rows.append((t, m, b, nwin_bin[b], reads_bin.get(b, 0),
                                 (reads_bin.get(b, 0) / nwin_bin[b]) / mean if mean else float("nan")))
            for k, h in hist.items():
                n = sum(h.values())
                mu = sum((b + 0.5) * c for b, c in h.items()) / n / 100 if n else float("nan")
                read_rows.append((t, m, k, n, mu, ",".join("%d:%d" % (b, h[b]) for b in sorted(h))))
            q25[m] = (names, gcs)
            print("33_gc_bias.py: %s %s: %d reads, %d at MAPQ >= 25" % (t, m, n_tot, len(names)), flush=True)
        if "brewery" in q25 and "bwa_adna" in q25:
            nb, gb = q25["brewery"]
            nw, gw = q25["bwa_adna"]
            for k, sel in (("brewery_only", nb - nw), ("bwa_adna_only", nw - nb), ("both", nb & nw)):
                h = defaultdict(int)
                for r in sel:
                    g = gb.get(r, gw.get(r))
                    if g is not None:
                        h[int(g * 100)] += 1
                n = sum(h.values())
                mu = sum((b + 0.5) * c for b, c in h.items()) / n / 100 if n else float("nan")
                read_rows.append((t, "brewery_vs_bwa_adna", k, n, mu, ",".join("%d:%d" % (b, h[b]) for b in sorted(h))))
    with open(os.path.join(a.results, "gc_coverage.tsv"), "w") as o:
        o.write("tooth\tmethod\tgc_pct\tn_windows\treads_q25\tnorm_coverage\n")
        for r in cov_rows:
            o.write("%s\t%s\t%d\t%d\t%d\t%.4f\n" % r)
    with open(os.path.join(a.results, "gc_reads.tsv"), "w") as o:
        o.write("tooth\tmethod\tclass\tn\tmean_gc\thist_pct_count\n")
        for r in read_rows:
            o.write("%s\t%s\t%s\t%d\t%.4f\t%s\n" % r)
    figure(cov_rows, read_rows, nwin_bin, a.out)


def figure(cov_rows, read_rows, nwin_bin, out):
    spec = importlib.util.spec_from_file_location("figs", os.path.join(HERE, "10_figures.py"))
    F = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(F)
    plt = F.plt
    n_windows = sum(nwin_bin.values())
    keep = [b for b in sorted(nwin_bin) if nwin_bin[b] >= 0.001 * n_windows]
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 6.6))
    for i, t in enumerate(TEETH):
        ax = axes[i][0]
        F.style(ax)
        ax2 = ax.twinx()
        ax2.bar([b + 0.5 for b in keep], [nwin_bin[b] / n_windows for b in keep], width=0.9, color="#dddddd", zorder=0)
        ax2.set_yticks([])
        ax.set_zorder(ax2.get_zorder() + 1)
        ax.patch.set_visible(False)
        for m in METHODS:
            pts = [(b + 0.5, r[5]) for r in cov_rows for b in [r[2]] if r[0] == t and r[1] == m and b in keep]
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts], color=F.COL.get(m, "#888888"), lw=1.0,
                        label=F.LAB.get(m, m) if i == 0 else None)
        ax.axhline(1, color=F.INK2, lw=0.5, ls=":")
        ax.set_ylabel("%s\nnormalized coverage" % t)
        if i == 2:
            ax.set_xlabel("GC of 10 kb window (%)")
        # read GC: mapped (MAPQ >= 25) vs unmapped, per aligner
        ax = axes[i][1]
        F.style(ax)
        for m in METHODS:
            for k, ls in (("mapped_q25", "-"), ("unmapped", ":")):
                r = next((x for x in read_rows if x[0] == t and x[1] == m and x[2] == k), None)
                if r is None or not r[3]:
                    continue
                h = dict((int(p.split(":")[0]), int(p.split(":")[1])) for p in r[5].split(",") if p)
                xs = list(range(0, 101))
                ax.plot(xs, [h.get(x, 0) / r[3] for x in xs], color=F.COL.get(m, "#888888"), lw=0.8, ls=ls)
        if i == 2:
            ax.set_xlabel("read GC (%)")
        ax.set_ylabel("fraction of reads")
        ax.set_title("solid: MAPQ >= 25, dotted: unmapped" if i == 0 else "", fontsize=6)
        # reads mapped by one aligner only
        ax = axes[i][2]
        F.style(ax)
        for k, col in (("both", "#999999"), ("brewery_only", F.COL.get("brewery", "#d62728")),
                       ("bwa_adna_only", F.COL.get("bwa_adna", "#1f77b4"))):
            r = next((x for x in read_rows if x[0] == t and x[1] == "brewery_vs_bwa_adna" and x[2] == k), None)
            if r is None or not r[3]:
                continue
            h = dict((int(p.split(":")[0]), int(p.split(":")[1])) for p in r[5].split(",") if p)
            xs = list(range(0, 101))
            ax.plot(xs, [h.get(x, 0) / r[3] for x in xs], color=col, lw=1.0,
                    label="%s (n=%s)" % (k.replace("_", " ").replace("bwa adna", "bwa aln aDNA"), "{:,}".format(r[3])))
        ax.legend(frameon=False, fontsize=5)
        if i == 2:
            ax.set_xlabel("read GC (%)")
    axes[0][0].legend(frameon=False, fontsize=5, ncol=1, loc="upper left")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, "figS_gc_bias.%s" % ext), dpi=300)
    plt.close(fig)
    print("33_gc_bias.py: figS_gc_bias written")


if __name__ == "__main__":
    main()

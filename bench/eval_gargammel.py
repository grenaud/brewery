#!/usr/bin/env python3
"""eval_gargammel.py -- accuracy of any aligner's SAM/BAM on reads with a truth TSV
(gargammel/leeHom rCRS benchmark: data/sim/rcrs/<dataset>/truth.tsv.gz, see
bench/rcrs/gargammel_truth.py for the columns).  Stdlib only; run with python3 -I.

  python3 -I eval_gargammel.py --truth truth.tsv.gz aln.bam [--dataset vi_dhigh --aligner bwa_adna]
          [--reads reads.bam] [--counts counts.tsv] [--per-read per_read.tsv.gz] [--tol 10] [--expect-n N]
  samtools view -h aln.bam | python3 -I eval_gargammel.py --truth truth.tsv.gz -

Input: SAM or BAM (BAM/CRAM is read through `samtools view -h`; also on stdin).  Only primary
records are used (0x100/0x800 skipped).  The read name is the molecule id; trailing /1 /2 and
an ART '-<k>' suffix are stripped.  Mates are told apart by 0x40/0x80.

Read classes:
  merged        unpaired record (leeHom-merged read, or a 'perfect' read): covers the molecule
  pair          mate of an unmerged pair whose molecule is >= the read length (no adapter)
  pair_adapter  mate of an unmerged pair whose molecule is shorter than the read: the read
                still contains adapter sequence (leeHom could not merge it, e.g. ART indel)
Expected placement of a read (0-based, inclusive, on the molecule's native contig `ref`):
  merged: [start, end-1] on the molecule strand; R1: the molecule's 5' end, same strand;
  R2: the molecule's 3' end, opposite strand.  Mates span min(read length, molecule length).
A record is CORRECT if mapped, RNAME (after --alias) equals the true contig, the strand matches,
and the alignment start OR end is within --tol bp of the expected start OR end (either the
aligned or the unclipped coordinate, i.e. with soft/hard clips added back, counts; distances are
taken modulo the contig length for circular contigs, so a read placed at 16570 on an extended
rCRS equals position 1).  Mapped but not correct = WRONG.  Reads of non-endogenous sources
(--endo, default mt) that are mapped anywhere are FALSE POSITIVES.

Strata: src (mt/numt/bact) x class x length bin (effective read length = min(read length,
molecule length): <30, 30-39, 40-49, 50-69, 70+) x damage events inside the read (0..4, 5+) x
wrap (molecule crosses the origin of a circular contig) x outcome x MAPQ bin.
--counts appends that cube in long format (one row per non-empty cell), which
bench/rcrs/summarize.py turns into tables.  --per-read writes one row per record (for
bench/rcrs/compare_reads.py).
"""
import argparse
import gzip
import os
import re
import subprocess
import sys
import threading
from collections import Counter, defaultdict

LEN_BINS = [(0, 29, "<30"), (30, 39, "30-39"), (40, 49, "40-49"), (50, 69, "50-69"), (70, 10 ** 9, "70+")]
LEN_ORDER = [b[2] for b in LEN_BINS]
DMG_ORDER = ["0", "1", "2", "3", "4", "5+"]
MAPQ_BINS = [(0, 0, "0"), (1, 19, "1-19"), (20, 24, "20-24"), (25, 29, "25-29"), (30, 36, "30-36"), (37, 255, "37+")]
MAPQ_LO = {b[2]: b[0] for b in MAPQ_BINS}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
SUF12 = re.compile(r"/[12]$")
ARTK = re.compile(r"-\d+$")


def lenbin(x):
    for lo, hi, n in LEN_BINS:
        if lo <= x <= hi:
            return n
    return LEN_BINS[-1][2]


def mqbin(q):
    for lo, hi, n in MAPQ_BINS:
        if lo <= q <= hi:
            return n
    return MAPQ_BINS[-1][2]


def opn(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode[0])


def load_truth(path):
    t = {}
    with opn(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        need = ["id", "src", "strand", "len", "ref", "ref_start", "circ_len", "dmg"]
        miss = [h for h in need if h not in ix]
        if miss:
            sys.exit("truth file lacks columns: %s" % ",".join(miss))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            dmg = f[ix["dmg"]]
            offs = [int(x.split(":")[0]) for x in dmg.split(",")] if dmg not in (".", "") else []
            t[f[ix["id"]]] = (f[ix["src"]], f[ix["strand"]], int(f[ix["len"]]), f[ix["ref"]],
                              int(f[ix["ref_start"]]), int(f[ix["circ_len"]]), offs)
    return t


def sam_lines(path):
    """Yield SAM text lines from a SAM/BAM/CRAM path or '-' (stdin, SAM or BAM)."""
    if path == "-":
        buf = sys.stdin.buffer
        head = buf.peek(4)[:4] if hasattr(buf, "peek") else b""
        if head[:2] == b"\x1f\x8b" or head[:4] == b"CRAM":
            p = subprocess.Popen(["samtools", "view", "-h", "-"], stdin=subprocess.PIPE,
                                 stdout=subprocess.PIPE, universal_newlines=True)

            def pump():
                while True:
                    chunk = buf.read(1 << 20)
                    if not chunk:
                        break
                    p.stdin.write(chunk)
                p.stdin.close()
            th = threading.Thread(target=pump, daemon=True)
            th.start()
            for line in p.stdout:
                yield line
            th.join()
            if p.wait() != 0:
                sys.exit("samtools view failed on stdin")
            return
        for raw in buf:
            yield raw.decode()
        return
    with open(path, "rb") as fh:
        head = fh.read(4)
    if head[:2] == b"\x1f\x8b" or head[:4] == b"CRAM":
        p = subprocess.Popen(["samtools", "view", "-h", path], stdout=subprocess.PIPE, universal_newlines=True)
        for line in p.stdout:
            yield line
        if p.wait() != 0:
            sys.exit("samtools view failed on %s" % path)
    else:
        with open(path) as fh:
            for line in fh:
                yield line


def cdist(a, b, circ):
    d = abs(a - b)
    if circ > 0:
        d %= circ
        d = min(d, circ - d)
    return d


def expect(tr, mate, qlen):
    """class, effective length, expected [el, er], expected reverse flag, damage events in the
    read and wrap status of record `mate` (0 merged, 1 R1, 2 R2) of length qlen of molecule tr"""
    src, fstrand, flen, tref, fs, circ, offs = tr
    qe = min(qlen, flen) if mate else flen
    if mate == 0:
        cls = "merged"
    else:
        cls = "pair_adapter" if flen < qlen else "pair"
    fe = fs + flen - 1
    rev_frag = fstrand == "-"
    if mate == 0:
        el, er, erev = fs, fe, rev_frag
        nd = len(offs)
    elif mate == 1:
        erev = rev_frag
        el, er = (fe - qe + 1, fe) if rev_frag else (fs, fs + qe - 1)
        nd = sum(1 for o in offs if o < qe)
    else:
        erev = not rev_frag
        el, er = (fs, fs + qe - 1) if rev_frag else (fe - qe + 1, fe)
        nd = sum(1 for o in offs if o >= flen - qe)
    wrap = "wrap" if circ > 0 and fs + flen > circ else "linear"
    return cls, qe, el, er, erev, nd, wrap


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("aln", help="SAM/BAM/CRAM file or '-' (stdin)")
    ap.add_argument("--truth", required=True, help="truth TSV(.gz)")
    ap.add_argument("--dataset", default="dataset")
    ap.add_argument("--aligner", default="aligner")
    ap.add_argument("--tol", type=int, default=10)
    ap.add_argument("--endo", default="mt", help="comma-separated endogenous sources [mt]")
    ap.add_argument("--alias", action="append", default=[],
                    help="CANON=alt1,alt2: contig name aliases (default chrM=MT,NC_012920.1,chrMT,M)")
    ap.add_argument("--counts", help="append the count cube (long TSV) to this file")
    ap.add_argument("--per-read", help="write one row per evaluated record (TSV, .gz ok)")
    ap.add_argument("--expect-n", type=int, help="expected number of primary records (warn if different)")
    ap.add_argument("--reads", help="the aligner's input reads (unaligned BAM/SAM, e.g. data/sim/rcrs/<ds>/reads.bam): "
                    "input records absent from the alignment output are counted as unmapped, so an aligner "
                    "that drops unmapped reads is not rewarded with a smaller denominator")
    a = ap.parse_args()

    alias = {"MT": "chrM", "NC_012920.1": "chrM", "chrMT": "chrM", "M": "chrM"}
    for spec in a.alias:
        canon, alts = spec.split("=", 1)
        for x in alts.split(","):
            alias[x] = canon
    endo = set(a.endo.split(","))
    truth = load_truth(a.truth)
    cube = Counter()
    seen = set()
    unknown = dup = nrec = 0
    rlen = {}  # (name, mate) -> read length of every input record (--reads)
    if a.reads:
        for line in sam_lines(a.reads):
            if line.startswith("@"):
                continue
            f = line.split("\t", 11)
            flag = int(f[1])
            if flag & 0x900:
                continue
            name = ARTK.sub("", SUF12.sub("", f[0]))
            rlen[(name, 0 if not flag & 1 else (1 if flag & 0x40 else 2))] = len(f[9]) if f[9] != "*" else 0
    pr = opn(a.per_read, "wt") if a.per_read else None
    if pr:
        pr.write("id\tmate\tsrc\tcls\tlen\tndmg\twrap\toutcome\tmapq\trname\tpos\tstrand\n")

    for line in sam_lines(a.aln):
        if line.startswith("@"):
            continue
        f = line.split("\t", 11)
        flag = int(f[1])
        if flag & 0x900:
            continue
        nrec += 1
        name = SUF12.sub("", f[0])
        tr = truth.get(name)
        if tr is None:
            name = ARTK.sub("", name)
            tr = truth.get(name)
        if tr is None:
            unknown += 1
            continue
        src, tref, circ = tr[0], tr[3], tr[5]
        mate = 0 if not flag & 1 else (1 if flag & 0x40 else 2)
        key = (name, mate)
        if key in seen:
            dup += 1
            continue
        seen.add(key)
        qlen = len(f[9]) if f[9] != "*" else 0
        if qlen == 0 and key in rlen:  # SEQ '*' (e.g. secondary-style output): take the input length
            qlen = rlen[key]
        cls, qe, el, er, erev, nd, wrap = expect(tr, mate, qlen)
        mapped = not (flag & 4) and f[2] != "*"
        if mapped:
            rname = alias.get(f[2], f[2])
            ol = int(f[3]) - 1
            cig = CIG.findall(f[5])
            rl = sum(int(n) for n, op in cig if op in "MDN=X")
            orr = ol + max(rl, 1) - 1
            # unclipped ends (soft/hard clips added back): bwa sampe's SW mate rescue and local
            # aligners clip damaged/adapter ends, which moves POS although the placement is right
            lc = sum(int(n) for n, op in cig[:2] if op in "SH") if cig and cig[0][1] in "SH" else 0
            rc = sum(int(n) for n, op in cig[-2:] if op in "SH") if cig and cig[-1][1] in "SH" else 0
            ul, ur = ol - lc, orr + rc
            orev = bool(flag & 0x10)
            ok = (rname == tref and orev == erev and
                  (min(cdist(ol, el, circ), cdist(ul, el, circ)) <= a.tol or
                   min(cdist(orr, er, circ), cdist(ur, er, circ)) <= a.tol))
            outcome = "correct" if ok else "wrong"
            mq = int(f[4])
            mb = mqbin(mq)
        else:
            outcome, mq, mb = "unmapped", -1, "-"
        db = DMG_ORDER[min(nd, 5)]
        cube[(src, cls, lenbin(qe), db, wrap, outcome, mb)] += 1
        if pr:
            pr.write("%s\t%d\t%s\t%s\t%d\t%d\t%s\t%s\t%d\t%s\t%s\t%s\n" % (
                name, mate, src, cls, qe, nd, wrap, outcome, mq,
                f[2] if mapped else "*", f[3] if mapped else "0", ("-" if flag & 0x10 else "+") if mapped else "."))
    absent = 0
    for key in sorted(rlen.keys() - seen):  # input records the aligner did not write: unmapped
        name, mate = key
        tr = truth.get(name)
        if tr is None:
            continue
        absent += 1
        seen.add(key)
        cls, qe, el, er, erev, nd, wrap = expect(tr, mate, rlen[key])
        cube[(tr[0], cls, lenbin(qe), DMG_ORDER[min(nd, 5)], wrap, "unmapped", "-")] += 1
        if pr:
            pr.write("%s\t%d\t%s\t%s\t%d\t%d\t%s\tunmapped\t-1\t*\t0\t.\n" % (name, mate, tr[0], cls, qe, nd, wrap))
    if absent:
        sys.stderr.write("eval_gargammel: %d input records absent from the alignments, counted as unmapped\n" % absent)
    a.absent = absent
    if pr:
        pr.close()

    missing = Counter(truth[i][0] for i in truth.keys() - {k[0] for k in seen})
    if a.counts:
        new = not os.path.exists(a.counts) or os.path.getsize(a.counts) == 0
        with open(a.counts, "a") as g:
            if new:
                g.write("dataset\taligner\tsrc\tcls\tlen\tdmg\twrap\toutcome\tmapq\tn\n")
            for k, n in sorted(cube.items()):
                g.write("%s\t%s\t%s\t%d\n" % (a.dataset, a.aligner, "\t".join(k), n))
    report(a, cube, nrec, unknown, dup, missing, endo)


def report(a, cube, nrec, unknown, dup, missing, endo):
    o = sys.stdout
    o.write("# %s / %s: %d primary records, %d with unknown names, %d duplicates; tol=%d bp\n"
            % (a.dataset, a.aligner, nrec, unknown, dup, a.tol))
    if getattr(a, "absent", 0):
        o.write("# %d input records (--reads) absent from the alignments were counted as unmapped\n" % a.absent)
    if missing:
        o.write("# molecules with no record at all: %s\n" % ", ".join("%s=%d" % kv for kv in sorted(missing.items())))
    if a.expect_n is not None and a.expect_n != nrec:
        o.write("# WARNING: expected %d primary records, saw %d\n" % (a.expect_n, nrec))
        sys.stderr.write("eval_gargammel: WARNING: expected %d primary records, saw %d\n" % (a.expect_n, nrec))

    def agg(pred):
        r = defaultdict(int)
        for k, n in cube.items():
            if pred(k):
                r[(k[5], k[6])] += n
        return r

    def summ(r, t):
        tot = sum(r.values())
        m = sum(n for (oc, mb), n in r.items() if oc != "unmapped" and MAPQ_LO[mb] >= t)
        c = sum(n for (oc, mb), n in r.items() if oc == "correct" and MAPQ_LO[mb] >= t)
        return tot, m, c

    srcs = sorted({k[0] for k in cube})
    parts = []
    for s in srcs:
        tot, m, c = summ(agg(lambda k, s=s: k[0] == s), 0)
        if s in endo:
            parts.append("%s correct %.2f%% mapped %.2f%% wrong %d (n=%d)" % (s, 100.0 * c / max(tot, 1), 100.0 * m / max(tot, 1), m - c, tot))
        else:
            parts.append("%s FP %d/%d" % (s, m, tot))
    o.write("# summary MAPQ>=0: " + "; ".join(parts) + "\n")
    o.write("\n## Per MAPQ threshold\nMAPQ>=")
    for s in srcs:
        o.write("\t%s_n\t%s_mapped\t%s_correct\t%s_wrong" % (s, s, s, s) if s in endo else "\t%s_n\t%s_mapped(FP)" % (s, s))
    o.write("\n")
    for t in (0, 1, 20, 25, 30, 37):
        o.write("%d" % t)
        for s in srcs:
            tot, m, c = summ(agg(lambda k, s=s: k[0] == s), t)
            if s in endo:
                o.write("\t%d\t%.4f\t%.4f\t%.4f" % (tot, m / max(tot, 1), c / max(tot, 1), (m - c) / max(tot, 1)))
            else:
                o.write("\t%d\t%d" % (tot, m))
        o.write("\n")

    for s in sorted(endo & set(srcs)):
        for dim, order, label in ((2, LEN_ORDER, "effective read length"), (3, DMG_ORDER, "damage events in read")):
            o.write("\n## %s by %s (MAPQ>=0 / MAPQ>=25: correct fraction; mapped, wrong at MAPQ>=0)\n" % (s, label))
            classes = [c for c in ("merged", "pair", "pair_adapter") if any(k[0] == s and k[1] == c for k in cube)]
            o.write("bin\t" + "\t".join("%s_n\t%s_mapped\t%s_correct\t%s_correct_q25\t%s_wrong" % ((c,) * 5) for c in classes) + "\n")
            for b in order:
                row = [b]
                for c in classes:
                    r = agg(lambda k, s=s, c=c, b=b: k[0] == s and k[1] == c and k[dim] == b)
                    tot, m, cc = summ(r, 0)
                    _, _, c25 = summ(r, 25)
                    if tot == 0:
                        row += ["0", "-", "-", "-", "-"]
                    else:
                        row += ["%d" % tot, "%.4f" % (m / tot), "%.4f" % (cc / tot), "%.4f" % (c25 / tot), "%.4f" % ((m - cc) / tot)]
                o.write("\t".join(row) + "\n")
        r = agg(lambda k, s=s: k[0] == s and k[4] == "wrap")
        tot, m, c = summ(r, 0)
        if tot:
            o.write("\n## %s molecules crossing the origin: %d records, mapped %d, correct %d\n" % (s, tot, m, c))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""31_bam2cram.py BAM CRAM REF -- 0 if the two files hold the same records (same fields; the same tags in any
order: CRAM re-emits MD and NM at the end) and the same header lines except @PG and the M5/UR tags CRAM adds
to @SQ. Every tag of a BAM record must be in the CRAM record with the same value; the CRAM record may have
MD and NM in addition (CRAM recomputes them from the reference on reading, also for strobealign, which writes
no MD). One more exception: a record flagged unmapped (0x4) may lose its RNAME/POS/MAPQ/CIGAR, which CRAM
does not keep for unmapped reads (bwa leaves them on reads it flags unmapped). Both are counted and printed.
Used by 31_bam2cram.sh."""
import subprocess
import sys


def records(path, ref):
    p = subprocess.Popen(["samtools", "view", "-T", ref, path], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        yield f[:11] + sorted(f[11:])
    p.wait()


def header(path, ref):
    out = subprocess.run(["samtools", "view", "-H", "-T", ref, path], capture_output=True, text=True).stdout
    # @PG differs (samtools adds its own); CRAM adds M5 and UR to @SQ: compare @SQ by SN and LN only
    keep = []
    for l in out.splitlines():
        if l.startswith("@PG"):
            continue
        if l.startswith("@SQ"):
            l = "\t".join(t for t in l.split("\t") if t == "@SQ" or t[:3] in ("SN:", "LN:"))
        keep.append(l)
    return keep


bam, cram, ref = sys.argv[1:4]
if header(bam, ref) != header(cram, ref):
    sys.exit("headers differ")
n = unm = added = 0
a, b = records(bam, ref), records(cram, ref)
for x in a:
    y = next(b, None)
    n += 1
    if y is None:
        sys.exit("the CRAM has fewer records")
    if x == y:
        continue
    fx, fy = x[:11], y[:11]
    if fx != fy:
        # unmapped: only QNAME, FLAG, RNEXT, PNEXT, TLEN, SEQ, QUAL must agree
        if int(fx[1]) & 4 and fx[:2] == fy[:2] and fx[6:] == fy[6:]:
            unm += 1
        else:
            sys.exit("record %d differs: %s" % (n, x[0]))
    tx, ty = set(x[11:]), set(y[11:])
    extra = ty - tx
    if not tx <= ty or any(t[:3] not in ("MD:", "NM:") for t in extra):
        sys.exit("record %d: tags differ: %s" % (n, x[0]))
    added += bool(extra)
if next(b, None) is not None:
    sys.exit("the CRAM has more records")
print("%d records; %d with MD/NM added by CRAM; %d unmapped with position/CIGAR dropped" % (n, added, unm))
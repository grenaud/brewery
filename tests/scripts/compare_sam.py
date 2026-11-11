#!/usr/bin/env python3
"""Checks on SAM text written by `brewery aln` (standard library only).

Subcommands
  passthrough IN.sam OUT.sam [--tags XI,YI] [--expect N]
      OUT must hold, in order, one unmapped record per primary record of IN, as the
      writer prints unaligned reads: same name (/1 /2 removed for paired records),
      FLAG = input 0x1/0x40/0x80/0x200/0x400 bits + 0x4 (+ 0x8 when paired), no
      position, SEQ/QUAL in sequencing orientation, and the input's aux fields
      minus the bwa alignment tags, in input order. --tags: every listed tag must
      occur in OUT exactly as often as in IN. --expect: number of OUT records.
  same-records A.sam B.sam [--core]
      Same records in the same order (--core: compare the 11 mandatory fields only).
  header OUT.sam [--sq NAME:LEN,...] [--pp ID] [--input IN.sam] [--cl TEXT]
      @HD VN:1.6 SO:unsorted first; exactly the given @SQ lines in order; input
      @RG/@PG/@CO lines copied; one @PG ID:brewery* with PP:ID (or no PP if --pp
      is not given) and a CL containing TEXT.
  count FILE.sam N
      FILE has exactly N records.
  bwa-fields BWA.sam[.gz] OUT.sam
      OUT reproduces bwa aln + samse (BreWeRY --bwa-compat): the same reads, mapped or not;
      for a read with X0 = 1 the same RNAME, POS, strand, MAPQ, CIGAR and tags XT NM XN X0 X1
      XM XO XG MD XA; for X0 > 1 the same XT X0 X1 MAPQ, at bwa's primary or one of its XA hits.
  bwa-pairs BWA.sam[.gz] OUT.sam
      OUT reproduces bwa aln + sampe record by record (BreWeRY --bwa-compat on pairs): FLAG,
      RNAME, POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN, SEQ, QUAL and tags XT NM XN SM AM X0 X1 XM XO
      XG MD XA (XA as a set of hits).
  superset BWA.sam[.gz] OUT.sam [--min-extra N] [--max-lost N]
      Every read BWA maps is mapped in OUT (all but N with --max-lost: the default RY budget
      k_RY < D drops reads with many transversions or gap bases); OUT maps at least N reads BWA
      does not. Mates are told apart by FLAG 0x40/0x80.
Exit status 0 if the check holds, 1 with a message otherwise.
"""
import argparse
import gzip
import sys

STRIPPED_TAGS = {"AM", "CM", "MD", "NM", "SM", "X0", "X1", "XA", "XC", "XG", "XM", "XN", "XO", "XT",
                 "YQ", "YD"}
COMPLEMENT = str.maketrans("ACGTNRYKMSWBDHVacgtn", "TGCANYRMKSWVHDBtgcan")


class CheckFailed(Exception):
    pass


def read_sam(path):
    header, records = [], []
    with open(path, "rb") as probe:
        gz = probe.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rt") if gz else open(path, "r")) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("@"):
                header.append(line)
            else:
                f = line.split("\t")
                if len(f) < 11:
                    raise CheckFailed("%s: malformed record: %s" % (path, line[:80]))
                records.append(f)
    return header, records


def strip_suffix(name):
    if len(name) > 2 and name[-2] == "/" and name[-1] in "12":
        return name[:-2]
    return name


def expected_unmapped(rec):
    flag = int(rec[1])
    name = rec[0]
    seq, qual = rec[9], rec[10]
    if flag & 0x1:
        name = strip_suffix(name)
    if flag & 0x10:
        seq = seq.translate(COMPLEMENT)[::-1] if seq != "*" else seq
        qual = qual[::-1] if qual != "*" else qual
    out_flag = (flag & (0x1 | 0x40 | 0x80 | 0x200 | 0x400)) | 0x4
    if flag & 0x1:
        out_flag |= 0x8
    tags = [t for t in rec[11:] if t[:2] not in STRIPPED_TAGS]
    return [name, str(out_flag), "*", "0", "0", "*", "*", "0", "0", seq, qual] + tags


def cmd_passthrough(a):
    _, inp = read_sam(a.input)
    _, out = read_sam(a.output)
    primary = [r for r in inp if not int(r[1]) & 0x900]
    if a.expect is not None and len(out) != a.expect:
        raise CheckFailed("expected %d output records, found %d" % (a.expect, len(out)))
    if len(out) != len(primary):
        raise CheckFailed("%d primary input records but %d output records" % (len(primary), len(out)))
    for i, (r_in, r_out) in enumerate(zip(primary, out)):
        exp = expected_unmapped(r_in)
        if r_out != exp:
            for j, (x, y) in enumerate(zip(exp, r_out)):
                if x != y:
                    raise CheckFailed("record %d (%s), field %d: expected %r, found %r"
                                      % (i + 1, r_in[0], j + 1, x[:60], y[:60]))
            raise CheckFailed("record %d (%s): expected %d fields, found %d"
                              % (i + 1, r_in[0], len(exp), len(r_out)))
    for tag in filter(None, (a.tags or "").split(",")):
        n_in = sum(1 for r in primary for t in r[11:] if t.startswith(tag + ":"))
        n_out = sum(1 for r in out for t in r[11:] if t.startswith(tag + ":"))
        if n_in == 0:
            raise CheckFailed("tag %s does not occur in the input; the test is meaningless" % tag)
        if n_in != n_out:
            raise CheckFailed("tag %s: %d occurrences in the input, %d in the output" % (tag, n_in, n_out))
    print("passthrough ok: %d records" % len(out))


def cmd_same_records(a):
    _, ra = read_sam(a.a)
    _, rb = read_sam(a.b)
    if len(ra) != len(rb):
        raise CheckFailed("%s has %d records, %s has %d" % (a.a, len(ra), a.b, len(rb)))
    for i, (x, y) in enumerate(zip(ra, rb)):
        if a.core:
            x, y = x[:11], y[:11]
        if x != y:
            raise CheckFailed("record %d differs:\n  %s\n  %s" % (i + 1, "\t".join(x)[:200], "\t".join(y)[:200]))
    print("same records ok: %d" % len(ra))


def header_field(line, key):
    for f in line.split("\t")[1:]:
        if f.startswith(key + ":"):
            return f[len(key) + 1:]
    return None


def cmd_header(a):
    hdr, _ = read_sam(a.output)
    if not hdr or hdr[0] != "@HD\tVN:1.6\tSO:unsorted":
        raise CheckFailed("first header line is %r" % (hdr[0] if hdr else None))
    sq = [l for l in hdr if l.startswith("@SQ\t")]
    want_sq = []
    for item in filter(None, (a.sq or "").split(",")):
        name, length = item.rsplit(":", 1)
        want_sq.append("@SQ\tSN:%s\tLN:%s" % (name, length))
    if sq != want_sq:
        raise CheckFailed("@SQ lines %r, expected %r" % (sq, want_sq))
    if a.input:
        in_hdr, _ = read_sam(a.input)
        for line in in_hdr:
            if line.split("\t", 1)[0] in ("@RG", "@PG", "@CO") and line not in hdr:
                if line.startswith("@PG\tID:samtools"):
                    continue  # added by `samtools view` when the input SAM was made
                raise CheckFailed("input header line not copied: %r" % line)
    pgs = [l for l in hdr if l.startswith("@PG\t") and (header_field(l, "ID") or "").startswith("brewery")
           and header_field(l, "PN") == "brewery"]
    if len(pgs) != 1:
        raise CheckFailed("expected one brewery @PG line, found %d" % len(pgs))
    pg = pgs[0]
    if header_field(pg, "PP") != a.pp:
        raise CheckFailed("brewery @PG has PP %r, expected %r" % (header_field(pg, "PP"), a.pp))
    cl = header_field(pg, "CL") or ""
    if a.cl and a.cl not in cl:
        raise CheckFailed("brewery @PG CL %r does not contain %r" % (cl, a.cl))
    if not header_field(pg, "VN"):
        raise CheckFailed("brewery @PG has no VN")
    print("header ok: %d lines" % len(hdr))


def primary_by_name(path):
    """Primary records by name; a mate's name gets /1 or /2."""
    recs = {}
    for f in read_sam(path)[1]:
        flag = int(f[1])
        if flag & 0x900:
            continue
        key = f[0] + ("/1" if flag & 0x40 else "/2" if flag & 0x80 else "")
        if key in recs:
            raise CheckFailed("%s: read %s occurs twice" % (path, key))
        recs[key] = f
    return recs


def aux(rec):
    return {t[:2]: t for t in rec[11:]}


def mapped(rec):
    return not int(rec[1]) & 0x4


def cmd_bwa_fields(a):
    bwa, out = primary_by_name(a.bwa), primary_by_name(a.output)
    if set(bwa) != set(out):
        raise CheckFailed("the files hold different reads")
    n_unique = n_repeat = 0
    for name, b in bwa.items():
        o = out[name]
        if mapped(b) != mapped(o):
            raise CheckFailed("%s: mapped in %s only" % (name, a.bwa if mapped(b) else a.output))
        if not mapped(b):
            continue
        tb, to = aux(b), aux(o)
        if tb.get("X0") == "X0:i:1":
            n_unique += 1
            want = [b[2], b[3], str(int(b[1]) & 0x10), b[4], b[5]] + [tb.get(t) for t in
                                                                     ("XT", "NM", "XN", "X0", "X1", "XM", "XO", "XG", "MD", "XA")]
            got = [o[2], o[3], str(int(o[1]) & 0x10), o[4], o[5]] + [to.get(t) for t in
                                                                    ("XT", "NM", "XN", "X0", "X1", "XM", "XO", "XG", "MD", "XA")]
            if want != got:
                raise CheckFailed("%s: bwa %s | got %s" % (name, " ".join(map(str, want)), " ".join(map(str, got))))
        else:
            n_repeat += 1
            want = [b[4]] + [tb.get(t) for t in ("XT", "X0", "X1")]
            got = [o[4]] + [to.get(t) for t in ("XT", "X0", "X1")]
            hits = {(b[2], int(b[3]), bool(int(b[1]) & 0x10))}
            for e in tb.get("XA", "XA:Z:")[5:].split(";"):
                if e:
                    c, p = e.split(",")[:2]
                    hits.add((c, int(p[1:]), p[0] == "-"))
            if want != got or (o[2], int(o[3]), bool(int(o[1]) & 0x10)) not in hits:
                raise CheckFailed("%s: bwa %s at %s | got %s at %s:%s" % (
                    name, want, sorted(hits), got, o[2], o[3]))
    print("bwa fields ok: %d unique and %d repeat hits" % (n_unique, n_repeat))


PAIR_TAGS = ("XT", "NM", "XN", "SM", "AM", "X0", "X1", "XM", "XO", "XG", "MD", "XA")


def cmd_bwa_pairs(a):
    bwa, out = primary_by_name(a.bwa), primary_by_name(a.output)
    if set(bwa) != set(out):
        raise CheckFailed("the files hold different records")

    def fields(rec):
        t = aux(rec)
        if "XA" in t:
            t["XA"] = ";".join(sorted(x for x in t["XA"][5:].split(";") if x))
        return rec[1:11] + [t.get(x) for x in PAIR_TAGS]

    n = {"mapped": 0, "proper": 0, "rescued": 0}
    for name, b in sorted(bwa.items()):
        if fields(b) != fields(out[name]):
            raise CheckFailed("%s:\n  bwa %s\n  got %s" % (name, " ".join(map(str, fields(b))),
                                                             " ".join(map(str, fields(out[name])))))
        n["mapped"] += mapped(b)
        n["proper"] += bool(int(b[1]) & 0x2)
        n["rescued"] += "XT:A:M" in b
    print("bwa sampe records ok: %d records, %d mapped, %d proper, %d mate-rescued" % (
        len(bwa), n["mapped"], n["proper"], n["rescued"]))


def cmd_superset(a):
    bwa, out = primary_by_name(a.bwa), primary_by_name(a.output)
    lost = [x for x, r in bwa.items() if mapped(r) and not (x in out and mapped(out[x]))]
    if len(lost) > a.max_lost:
        raise CheckFailed("%d reads mapped by bwa are unmapped (at most %d allowed), e.g. %s" % (
            len(lost), a.max_lost, ", ".join(lost[:5])))
    extra = sum(1 for x, r in out.items() if mapped(r) and not (x in bwa and mapped(bwa[x])))
    if extra < a.min_extra:
        raise CheckFailed("only %d reads mapped beyond bwa, expected at least %d" % (extra, a.min_extra))
    print("superset ok: %d reads mapped by bwa (%d unmapped), %d more" % (
        sum(mapped(r) for r in bwa.values()), len(lost), extra))


def cmd_count(a):
    _, recs = read_sam(a.file)
    if len(recs) != a.n:
        raise CheckFailed("%s: %d records, expected %d" % (a.file, len(recs), a.n))
    print("count ok: %d" % len(recs))


def main(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    s = sub.add_parser("passthrough")
    s.add_argument("input")
    s.add_argument("output")
    s.add_argument("--tags")
    s.add_argument("--expect", type=int)
    s.set_defaults(fn=cmd_passthrough)
    s = sub.add_parser("same-records")
    s.add_argument("a")
    s.add_argument("b")
    s.add_argument("--core", action="store_true")
    s.set_defaults(fn=cmd_same_records)
    s = sub.add_parser("header")
    s.add_argument("output")
    s.add_argument("--sq")
    s.add_argument("--pp")
    s.add_argument("--input")
    s.add_argument("--cl")
    s.set_defaults(fn=cmd_header)
    s = sub.add_parser("count")
    s.add_argument("file")
    s.add_argument("n", type=int)
    s.set_defaults(fn=cmd_count)
    s = sub.add_parser("bwa-fields")
    s.add_argument("bwa")
    s.add_argument("output")
    s.set_defaults(fn=cmd_bwa_fields)
    s = sub.add_parser("bwa-pairs")
    s.add_argument("bwa")
    s.add_argument("output")
    s.set_defaults(fn=cmd_bwa_pairs)
    s = sub.add_parser("superset")
    s.add_argument("bwa")
    s.add_argument("output")
    s.add_argument("--min-extra", type=int, default=0)
    s.add_argument("--max-lost", type=int, default=0)
    s.set_defaults(fn=cmd_superset)
    a = p.parse_args(argv)
    if not getattr(a, "fn", None):
        p.print_help()
        return 2
    try:
        a.fn(a)
    except CheckFailed as e:
        print("compare_sam.py %s: FAILED: %s" % (a.cmd, e), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

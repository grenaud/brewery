#!/usr/bin/env python3
"""Compare a SAM/BAM file (BreWeRY or bwa) against an oracle TSV (docs/ORACLE.md, section 8).

  python3 -I tools/oracle/compare.py [options] oracle.tsv aln.{sam,bam,cram}|-

Reads are matched by name (the k-th primary record named X against the k-th oracle line named
X, so interleaved mates also work). Secondary and supplementary records are ignored.

Categories (each read lands in exactly one placement category):
  both_unmapped        neither maps the read
  missed               the oracle maps it, the SAM does not
  missed_junction      ... and the oracle (--junctions) found an alignment across a contig
                       boundary or bwa's F|rc(F) junction scoring <= best_S: bwa's primary is
                       then that alignment, which samse prints as unmapped (spec 1.6, 4.9)
  extra                the SAM maps it, the oracle does not (n_acc = 0)
  best_locus           primary at one of the oracle's best loci (the expected case)
  suboptimal_locus     primary at an accepted window locus with S > best_S (needs --window TSV)
  not_in_window        primary at a locus outside the oracle's window (or not accepted at all)
  unverifiable         best loci list capped and the primary is not among the printed ones
then, for reads at a best locus, independent checks:
  score_mismatch       S recomputed from XM/XO/XG(/YD) differs from best_S
  x0_mismatch, x1_mismatch, mapq_mismatch
                       against the locus-level (c1, c2, mapq) or the span-level (c1s, c2s,
                       mapq_s) counts; see --counts. A mismatch that the oracle lists as an
                       alternative (bwa's d* or best-hit choice depends on its LIFO order) is
                       counted as *_tie_alt instead. mapq_mismatch is split into
                       mapq_from_counts (the SAM's MAPQ is bwa_approx_mapQ of its own X0/X1,
                       i.e. it only inherits a count difference) and mapq_rule (it is not).
                       Count mismatches of reads with a junction= flag inside the window are
                       counted as counts_junction (bwa counts those alignments, the oracle not).
  counts_sa_dedup      (bwa output, --window TSV) X0/X1 equal the span-level counts after bwa's
                       hit dedup (bwtgap.c:176-180): a gapped hit is dropped when an earlier hit
                       has the same SA interval, which happens when both aligned reference
                       strings start at the same position of bwa's text T and are unique (same
                       leftmost position on the - strand, same rightmost end on the + strand).
  xa_not_in_window     an XA:Z alternative that is not an accepted window locus

Exit status: 0; with --strict, 1 if any category other than both_unmapped, best_locus and
*_tie_alt (and, for bwa output, the *_junction categories) is non-empty (with --strict-placement only the placement categories and
score_mismatch count). Errors: 2.
"""
import argparse
import collections
import gzip
import math
import re
import subprocess
import sys

PLACEMENT = ["both_unmapped", "best_locus", "missed", "missed_junction", "extra", "suboptimal_locus",
             "not_in_window", "unverifiable"]
CHECKS = ["score_mismatch", "x0_mismatch", "x0_tie_alt", "x1_mismatch", "x1_tie_alt", "mapq_tie_alt",
          "counts_junction", "counts_sa_dedup", "mapq_from_counts", "mapq_rule", "xa_not_in_window",
          "no_yd_tag"]
JUNCTION = {"missed_junction", "counts_junction"}
BENIGN = {"both_unmapped", "best_locus", "x0_tie_alt", "x1_tie_alt", "mapq_tie_alt"}
BWA_HEURISTIC = {"counts_sa_dedup"}  # benign for bwa output only


class OracleRead:
    __slots__ = ("name", "L", "D", "n_acc", "best_S", "c1", "c2", "dstar", "mapq", "c1s", "c2s", "mapq_s",
                 "best", "flags", "window")


def fail(msg):
    sys.stderr.write("compare.py: error: %s\n" % msg)
    sys.exit(2)


def open_text(path):
    if path == "-":
        return sys.stdin
    with open(path, "rb") as f:
        magic = f.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def parse_params(line):
    out = {}
    for kv in line.split("\t", 1)[1].split():
        k, _, v = kv.partition("=")
        out[k] = v
    return out


def parse_flags(s):
    flags = {}
    if s == "-":
        return flags
    # Flags are comma-separated, but dstar_min=... carries its own comma-separated fields.
    for tok in s.split(","):
        k, eq, v = tok.partition("=")
        if k in ("c2_dmin", "c2s_dmin") and "dstar_min" in flags:
            flags[k] = int(v)
        elif k == "dstar_min":
            flags[k] = int(v)
        elif k in ("mapq_alt", "mapq_s_alt"):
            flags[k] = {int(x) for x in v.split("/")}
        elif k == "junction":
            flags[k] = int(v.rsplit(":", 1)[1])
        else:
            flags[k] = v if eq else True
    return flags


def read_oracle(path):
    params, reads, has_window = None, collections.defaultdict(list), False
    with open_text(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#params"):
                params = parse_params(line)
                continue
            if line.startswith("#name"):
                has_window = line.split("\t")[-1] == "window"
                continue
            if line.startswith("#") or not line:
                continue
            c = line.split("\t")
            if len(c) < 14:
                fail("%s: malformed line: %.80s" % (path, line))
            r = OracleRead()
            r.name = c[0]
            r.L, r.D, r.n_acc, r.best_S, r.c1, r.c2, r.dstar, r.mapq, r.c1s, r.c2s, r.mapq_s = map(int, c[1:12])
            r.best = {}
            if c[12] != "*":
                for item in c[12].split(";"):
                    sc, pos, cig, o, d, m = item.rsplit(":", 5)
                    r.best[(sc[0], sc[1:], int(pos))] = (cig, int(o), int(d), int(m))
            r.flags = parse_flags(c[13])
            r.window = None
            if has_window:
                r.window = collections.defaultdict(list)
                if len(c) > 14 and c[14] != "*":
                    for item in c[14].split(";"):
                        sc, pos, rlen, S, db = item.rsplit(":", 4)
                        r.window[(sc[0], sc[1:], int(pos))].append((int(rlen), int(S), int(db)))
            reads[r.name].append(r)
    if params is None:
        fail("%s: no #params line (not an oracle TSV?)" % path)
    return params, reads, has_window


def sam_lines(path):
    if path == "-" or path.endswith(".sam"):
        with open_text(path) as f:
            for line in f:
                yield line
        return
    p = subprocess.Popen(["samtools", "view", "-h", path], stdout=subprocess.PIPE, universal_newlines=True)
    for line in p.stdout:
        yield line
    if p.wait() != 0:
        fail("samtools view %s failed" % path)


def sa_dedup_counts(o, R):
    """Span-level (c1, c2) after bwa's SA-interval dedup, assuming unique aligned strings: window
    spans that start at the same position of T (- strand: same leftmost position; + strand: same
    rightmost end) collapse onto the first one popped (lowest S). An ungapped span (reference
    length == read length) is never dropped. top2b still uses the count before the dedup."""
    groups = collections.defaultdict(list)
    for (strand, chrom, pos), lst in o.window.items():
        for rlen, S, db in lst:
            groups[(chrom, strand, pos if strand == "-" else pos + rlen)].append((S, rlen != o.L))
    c1 = c2 = 0
    for g in groups.values():
        g.sort()
        kept = [g[0]] + [x for x in g[1:] if not x[1]]
        c1 += sum(1 for S, _ in kept if S == o.best_S)
        c2 += sum(1 for S, _ in kept if S != o.best_S)
    return c1, (0 if o.c1s > R else c2)


def approx_mapq(c1, c2, n_mm, max_diff):
    """bwa_approx_mapQ (bwase.c:101-110)."""
    if c1 == 0:
        return 23
    if c1 > 1:
        return 0
    if n_mm == max_diff:
        return 25
    if c2 == 0:
        return 37
    n = min(c2, 255)
    log_n = int(4.343 * math.log(n) + 0.5)
    return 0 if log_n > 23 else 23 - log_n


COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def site_cost(i, b, L, P):
    """Score of a damage event at read position i (read orientation) with read base b (T: C->T,
    A: G->A) under the positional model, as ORACLE.md §2.4 defines it."""
    ct = b in "CT"
    rt, ss = P["read_type"], P["ss"]
    if rt == 0:
        x = (min(i, L - 1 - i) if ct else -1) if ss else (i if ct else L - 1 - i)
    elif ss and rt == 2:
        x = -1 if ct else i
    else:
        x = i if ct else -1
    r = P["floor"] if x < 0 else P["floor"] + (P["end"] - P["floor"]) * math.pow(1.0 - P["decay"], x)
    if not r > 0:
        return P["s_mm"]
    return int(min(max(0.0, math.floor(-10.0 * math.log10(r) + 0.5)), P["s_mm"]))


def positional_damage_cost(flag, cigar, seq, md, P):
    """Summed positional cost of the C->T / G->A events of a SAM record (reference from MD)."""
    if md is None or cigar == "*":
        return 0
    ref_mm = {}  # query offset -> reference base at a mismatch
    ops = re.findall(r"(\d+)([MIDNSHP=X])", cigar)
    toks = re.findall(r"(\d+)|(\^[A-Z]+)|([A-Z])", md)
    # walk the aligned (M) query offsets in order, pairing them with MD
    qoffs = []
    q = 0
    for n, op in ops:
        n = int(n)
        if op in "M=X":
            qoffs.extend(range(q, q + n))
            q += n
        elif op in "IS":
            q += n
    k = 0
    for num, dele, base in toks:
        if num:
            k += int(num)
        elif base:
            ref_mm[qoffs[k]] = base
            k += 1
    L = len(seq)
    rev = bool(flag & 16)
    cost = 0
    for qo, rb in ref_mm.items():
        b = seq[qo]
        if (rb, b) not in (("C", "T"), ("G", "A")):
            continue
        i = L - 1 - qo if rev else qo
        cost += site_cost(i, COMP[b] if rev else b, L, P)
    return cost


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("oracle_tsv")
    ap.add_argument("sam", help="SAM/BAM/CRAM (BAM and CRAM through samtools), '-' = SAM on stdin")
    ap.add_argument("--counts", choices=["auto", "locus", "span"], default="auto",
                    help="compare X0/X1/MAPQ with the locus-level (c1,c2,mapq) or span-level (c1s,c2s,mapq_s) "
                         "oracle counts; auto: span for bwa output (@PG PN:bwa), locus otherwise")
    ap.add_argument("--scoring", choices=["auto", "bwa", "damage"], default="auto",
                    help="how S is recomputed from the SAM tags: bwa = 30*XM+110*XO+40*(XG-XO); damage = "
                         "XM-YD non-damage mismatches at s_mm, YD at s_dmg. auto: damage iff the TSV is damage "
                         "mode and the SAM is not from bwa")
    ap.add_argument("--strict", action="store_true", help="exit 1 on any discrepancy")
    ap.add_argument("--strict-placement", action="store_true",
                    help="exit 1 only on placement or score discrepancies")
    ap.add_argument("--examples", type=int, default=5, help="example reads printed per category [5]")
    ap.add_argument("--list", metavar="FILE", help="write 'category<TAB>read<TAB>detail' for every discrepancy")
    a = ap.parse_args()

    params, oracle, has_window = read_oracle(a.oracle_tsv)
    S_mm, S_gapo, S_gape, S_dmg = (int(params[k]) for k in ("s_mm", "s_gapo", "s_gape", "s_dmg"))
    R = int(params["max_top2"])
    tsv_compat = params["mode"] == "compat"
    # Positional damage model (ORACLE.md §2.4): YD events are scored by position, recomputed from
    # CIGAR + MD + SEQ (positional_damage_cost).
    positional = None
    if "damage_decay" in params and not tsv_compat:
        positional = dict(end=float(params["damage"]), decay=float(params["damage_decay"]),
                          floor=float(params["damage_floor"]), ss=params["ss_library"] == "1",
                          read_type=int(params["read_type"]), s_mm=S_mm)

    seen = collections.Counter()
    cats = collections.OrderedDict((k, []) for k in PLACEMENT + CHECKS)
    agree = collections.Counter()
    sam_is_bwa = False
    counts_mode = scoring = None
    n_records = 0

    def note(cat, name, detail=""):
        cats[cat].append((name, detail))

    for line in sam_lines(a.sam):
        if line.startswith("@"):
            if line.startswith("@PG") and ("\tPN:bwa" in line or "\tID:bwa\t" in line):
                sam_is_bwa = True
            continue
        if counts_mode is None:
            counts_mode = a.counts if a.counts != "auto" else ("span" if sam_is_bwa else "locus")
            scoring = a.scoring if a.scoring != "auto" else (
                "damage" if (not tsv_compat and not sam_is_bwa) else "bwa")
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            fail("malformed SAM line: %.80s" % line)
        flag = int(f[1])
        if flag & 0x900:
            continue
        n_records += 1
        name = f[0]
        k = seen[name]
        seen[name] += 1
        lst = oracle.get(name)
        if not lst or k >= len(lst):
            fail("read %s (occurrence %d) is not in the oracle TSV" % (name, k + 1))
        o = lst[k]
        o_mapped = o.n_acc > 0
        s_mapped = not flag & 4
        if not s_mapped:
            if not o_mapped:
                note("both_unmapped", name)
            else:
                junction = o.flags.get("junction")
                cat = "missed_junction" if junction is not None and junction <= o.best_S else "missed"
                note(cat, name, "best_S=%d c1=%d %s%s" % (o.best_S, o.c1, "%s%s:%d" % next(iter(o.best)),
                                                          "" if junction is None else " junction_S=%d" % junction))
            continue
        if not o_mapped:
            note("extra", name, "%s %s:%s %s" % ("-" if flag & 16 else "+", f[2], f[3], f[5]))
            continue
        strand = "-" if flag & 16 else "+"
        key = (strand, f[2], int(f[3]))
        tags = {}
        for t in f[11:]:
            tg, typ, val = t.split(":", 2)
            tags[tg] = int(val) if typ == "i" else val
        xm, xo, xg = tags.get("XM", 0), tags.get("XO", 0), tags.get("XG", 0)
        yd = tags.get("YD")
        if key in o.best:
            note("best_locus", name)
        elif o.window is not None and key in o.window:
            note("suboptimal_locus", name, "%s:%s:%d window(rlen,S,db)=%s best_S=%d" % (
                strand, f[2], key[2], o.window[key], o.best_S))
            continue
        elif "capped" in o.flags and len(o.best) < o.c1:
            note("unverifiable", name)
            continue
        else:
            note("not_in_window", name, "%s:%s:%d %s best=%s" % (strand, f[2], key[2], f[5], ";".join(
                "%s%s:%d" % b for b in list(o.best)[:3])))
            continue

        # Score.
        if scoring == "damage":
            if yd is None:
                note("no_yd_tag", name)
                yd = 0
            dmg = S_dmg * yd if positional is None else positional_damage_cost(flag, f[5], f[9], tags.get("MD"), positional)
            S = S_mm * (xm - yd) + dmg + S_gapo * xo + S_gape * (xg - xo)
            n_mm = xm - yd
        else:
            S = S_mm * xm + S_gapo * xo + S_gape * (xg - xo)
            n_mm = xm
        if S != o.best_S:
            note("score_mismatch", name, "S=%d (XM=%d XO=%d XG=%d YD=%s) best_S=%d" % (
                S, xm, xo, xg, yd, o.best_S))
        else:
            agree["score"] += 1

        # Counts and MAPQ.
        c1, c2, mq = (o.c1s, o.c2s, o.mapq_s) if counts_mode == "span" else (o.c1, o.c2, o.mapq)
        alt_c2 = o.flags.get("c2s_dmin" if counts_mode == "span" else "c2_dmin")
        alt_mq = o.flags.get("mapq_s_alt" if counts_mode == "span" else "mapq_alt", set())
        x0, x1 = tags.get("X0"), tags.get("X1")
        counts_differ = (x0 is not None and x0 != c1) or (x1 is not None and x1 != c2)
        if counts_differ:  # explained below or reported as a mismatch; count what agrees
            agree["x0"] += x0 is not None and x0 == c1
            agree["x1"] += x1 is not None and x1 == c2
            agree["mapq"] += int(f[4]) == mq
        if counts_differ and "junction" in o.flags:
            note("counts_junction", name, "X0=%s X1=%s c1=%d c2=%d junction_S=%d" % (
                x0, x1, c1, c2, o.flags["junction"]))
            continue
        if counts_differ and sam_is_bwa and o.window is not None and counts_mode == "span":
            d1, d2 = sa_dedup_counts(o, R)
            if x0 == d1 and (x1 is None or x1 == d2):
                note("counts_sa_dedup", name, "X0=%s X1=%s c1s=%d c2s=%d after dedup %d/%d MAPQ=%s" % (
                    x0, x1, c1, c2, d1, d2, f[4]))
                if int(f[4]) != approx_mapq(d1, d2, n_mm, o.D):
                    note("mapq_rule", name, "MAPQ=%s, expected %d from the dedup counts" % (
                        f[4], approx_mapq(d1, d2, n_mm, o.D)))
                continue
        if x0 is not None:
            if x0 == c1:
                agree["x0"] += not counts_differ
            else:
                note("x0_mismatch", name, "X0=%d c1=%d" % (x0, c1))
        if x1 is not None:
            if x1 == c2:
                agree["x1"] += not counts_differ
            elif alt_c2 is not None and x1 == alt_c2 and c1 <= R:
                note("x1_tie_alt", name, "X1=%d c2=%d (c2 with bwa's smallest d*: %d)" % (x1, c2, alt_c2))
            else:
                note("x1_mismatch", name, "X1=%d c2=%d dstar=%d%s" % (
                    x1, c2, o.dstar, "" if alt_c2 is None else " c2_dmin=%d" % alt_c2))
        elif x0 is not None and x0 <= R and c1 <= R:
            note("x1_mismatch", name, "X1 missing, c2=%d" % c2)
        mapq = int(f[4])
        if mapq == mq:
            agree["mapq"] += not counts_differ
        else:
            own = approx_mapq(x0, x1 if x1 is not None else 0, n_mm, o.D) if x0 is not None else None
            alt_from_counts = alt_c2 is not None and mapq == approx_mapq(c1, alt_c2, n_mm, o.D)
            if mapq in alt_mq or alt_from_counts:
                note("mapq_tie_alt", name, "MAPQ=%d oracle=%d alternatives=%s" % (mapq, mq, sorted(alt_mq)))
            elif own == mapq:
                note("mapq_from_counts", name, "MAPQ=%d oracle=%d (X0=%s X1=%s)" % (mapq, mq, x0, x1))
            else:
                note("mapq_rule", name, "MAPQ=%d oracle=%d (X0=%s X1=%s n_mm=%d D=%d)" % (
                    mapq, mq, x0, x1, n_mm, o.D))

        # XA alternatives must be accepted window loci.
        if "XA" in tags and o.window is not None:
            for alt in tags["XA"].rstrip(";").split(";"):
                chrom, spos, cig, nm = alt.split(",")
                akey = (spos[0], chrom, int(spos[1:]))
                if akey not in o.window and akey not in o.best:
                    note("xa_not_in_window", name, alt)

    missing = sum(len(v) for v in oracle.values()) - n_records
    total = n_records
    print("compare: %s vs %s" % (a.sam, a.oracle_tsv))
    print("  oracle mode %s, counts %s-level, SAM scoring %s, SAM from bwa: %s, window column: %s" % (
        params["mode"], counts_mode, scoring, "yes" if sam_is_bwa else "no", "yes" if has_window else "no"))
    print("  %d primary records; %d oracle reads without a SAM record" % (total, missing))
    both = len(cats["best_locus"])
    print("  agreement among reads at a best locus (%d): score %d, X0 %d, X1 %d, MAPQ %d" % (
        both, agree["score"], agree["x0"], agree["x1"], agree["mapq"]))
    if both:
        print("  rates: score %.6f  X0 %.6f  X1 %.6f  MAPQ %.6f" % tuple(
            agree[k] / both for k in ("score", "x0", "x1", "mapq")))
    print("%-20s %8s  examples" % ("category", "reads"))
    listing = open(a.list, "w") if a.list else None
    bad = 0
    for cat, items in cats.items():
        if not items and cat not in ("both_unmapped", "best_locus", "missed", "extra", "not_in_window"):
            continue
        ex = "" if cat in ("both_unmapped", "best_locus") else "; ".join(
            "%s %s" % (n, d) if d else n for n, d in items[:a.examples])
        print("%-20s %8d  %s" % (cat, len(items), ex))
        if listing and cat not in ("both_unmapped", "best_locus"):
            for n, d in items:
                listing.write("%s\t%s\t%s\n" % (cat, n, d))
        if cat not in BENIGN and not (sam_is_bwa and (cat in JUNCTION or cat in BWA_HEURISTIC)):
            if a.strict or (a.strict_placement and (cat in PLACEMENT or cat == "score_mismatch")):
                bad += len(items)
    if listing:
        listing.close()
    if missing and (a.strict or a.strict_placement):
        bad += missing
    return 1 if bad else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(0)

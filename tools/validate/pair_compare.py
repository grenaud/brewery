#!/usr/bin/env python3
"""Read-by-read comparison of BreWeRY with bwa aln (stdlib only; run with python3 -I).

  pair_compare.py compat --oracle oracle_compat.tsv bwa.sam brewery_compat.sam [--list FILE]
      BreWeRY --bwa-compat against bwa aln + samse on the same single-end reads: mapped sets,
      primary position, CIGAR/MD/NM/XM/XO/XG, X0/X1/MAPQ. Every difference is classified with
      the oracle TSV (`oracle --bwa-compat --window --junctions`, docs/ORACLE.md):
        tie_choice      different primary, but both at oracle best loci and BreWeRY's X0 > 1 (bwa
                        and BreWeRY each pick one of the equally good hits at random; bwa may
                        report X0 = 1 when its SA-interval dedup merged them, see bwa_sa_dedup)
        junction        bwa's best hit crosses the F|rc(F) junction or a contig end (oracle
                        flag junction= with S <= best_S): bwa prints the read unmapped and
                        counts that hit in X0/X1; BreWeRY never aligns across a boundary
        span_vs_locus   X0/X1 differ only because bwa counts SA occurrences (spans) and
                        BreWeRY counts loci (strand, position): bwa equals the oracle's span
                        counts c1s/c2s, BreWeRY its locus counts c1/c2
        bwa_sa_dedup    bwa equals the span counts after its SA-interval dedup (ORACLE.md §3.2)
      Anything else is reported as unexplained; exit status 1 if there is any.

  pair_compare.py sampe bwa_pe.sam brewery_pe.sam --se1 m1.list --se2 m2.list [--list FILE]
      BreWeRY --bwa-compat against bwa aln + sampe on the same pairs, record by record: FLAG,
      RNAME, POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN, SEQ and XT NM XN SM AM X0 X1 XM XO XG MD XA
      (XA as a set: BreWeRY orders it by score and position, bwa by SA interval). --se1/--se2
      are the `compat --list` files of the mates aligned single-end (bwa samse vs BreWeRY):
        se_<category>   an end's single-end result already differs, for the reason the
                        single-end comparison gives (pairing and the rescue then see other
                        hits or MAPQs)
        repeat_tie      an end has X0 > 1: bwa and BreWeRY draw its primary at random, so
                        pairing may move one and not the other (MAPQ, SM, AM)
      Anything else is unexplained; exit status 1 if there is any.

  pair_compare.py sim-superset bwa.sam brewery.sam [--tol 10] [--list FILE]
      The superset check on reads simulated by bench/sim_adna.py (truth in the read name; the
      placement rule of bench/eval_sam.py): every record bwa maps, BreWeRY must map (exit status 1
      otherwise); records only BreWeRY maps are tallied by source and correctness, and endogenous
      records both map by (bwa, BreWeRY) correctness.

  pair_compare.py superset bwa.per_read.tsv brewery.per_read.tsv [--oracle oracle.tsv] [--list FILE]
      The superset check on two `bench/eval_gargammel.py --per-read` tables of the same reads:
      every read bwa maps must be mapped by BreWeRY (exit status 1 otherwise); the reads only
      BreWeRY maps are tallied by source and, for endogenous (mt) reads, by correctness. With
      --oracle (the default-mode oracle with BreWeRY's RY budget), a read bwa maps that the oracle
      leaves unmapped is beyond BreWeRY's RY budget (--ry-err/--ry-maxdiff, by definition): it is
      tallied as "beyond_ry_budget" and does not fail the check.
"""
import argparse
import collections
import gzip
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load_oracle_module():
    path = os.path.join(HERE, "..", "oracle", "compare.py")
    spec = importlib.util.spec_from_file_location("oracle_compare", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def open_text(path):
    if path == "-":
        return sys.stdin
    with open(path, "rb") as f:
        magic = f.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


class Rec:
    __slots__ = ("name", "mapped", "key", "mapq", "cigar", "tags")


def read_sam(path):
    """Primary records by (name, occurrence)."""
    out, seen = {}, collections.Counter()
    with open_text(path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            c = line.rstrip("\n").split("\t")
            flag = int(c[1])
            if flag & 0x900:
                continue
            r = Rec()
            r.name = c[0]
            r.mapped = not flag & 4
            r.key = ("-" if flag & 16 else "+", c[2], int(c[3])) if r.mapped else None
            r.mapq = int(c[4])
            r.cigar = c[5]
            r.tags = {}
            for t in c[11:]:
                tg, typ, val = t.split(":", 2)
                r.tags[tg] = int(val) if typ == "i" else val
            k = seen[r.name]
            seen[r.name] += 1
            out[(r.name, k)] = r
    return out


def cmd_compat(a):
    oc = load_oracle_module()
    params, oracle, has_window = oc.read_oracle(a.oracle)
    if params.get("mode") != "compat":
        sys.exit("pair_compare.py: %s is not a --bwa-compat oracle TSV" % a.oracle)
    R = int(params["max_top2"])
    bwa, brw = read_sam(a.bwa), read_sam(a.brewery)
    if set(bwa) != set(brw):
        sys.exit("pair_compare.py: the two SAM files hold different reads (%d vs %d records)" % (len(bwa), len(brw)))

    cats = collections.OrderedDict((k, []) for k in (
        "both_unmapped", "junction_unmapped", "both_mapped", "bwa_only", "brewery_only", "brewery_only_junction",
        "same_position", "tie_choice", "position_unexplained",
        "same_alignment", "alignment_differs",
        "counts_agree", "span_vs_locus", "bwa_sa_dedup", "junction_counts", "counts_unexplained"))

    def note(cat, name, detail=""):
        cats[cat].append((name, detail))

    for key in sorted(bwa):
        b, w = bwa[key], brw[key]
        name = key[0]
        o = oracle[name][key[1]]
        junction = o.flags.get("junction")
        if not b.mapped and not w.mapped:
            # bwa's sampe still prints the MAPQ of a best hit across the junction (bwape.c:292-296)
            note("junction_unmapped" if junction is not None else "both_unmapped", name)
            continue
        if b.mapped and not w.mapped:
            note("bwa_only", name, "bwa %s%s:%d %s" % (b.key[0], b.key[1], b.key[2], b.cigar))
            continue
        if w.mapped and not b.mapped:
            if junction is not None and junction <= o.best_S:
                note("brewery_only_junction", name, "junction_S=%d best_S=%d" % (junction, o.best_S))
            else:
                note("brewery_only", name, "brewery %s%s:%d %s" % (w.key[0], w.key[1], w.key[2], w.cigar))
            continue
        note("both_mapped", name)
        if b.key == w.key:
            note("same_position", name)
            fields = ("NM", "MD", "XM", "XO", "XG")
            if b.cigar == w.cigar and all(b.tags.get(t) == w.tags.get(t) for t in fields):
                note("same_alignment", name)
            else:
                note("alignment_differs", name, "bwa %s %s / brewery %s %s" % (
                    b.cigar, " ".join("%s=%s" % (t, b.tags.get(t)) for t in fields),
                    w.cigar, " ".join("%s=%s" % (t, w.tags.get(t)) for t in fields)))
        elif b.key in o.best and w.key in o.best and w.tags.get("X0", 0) > 1:
            # bwa's X0 is 1 when its SA-interval dedup merged the tied loci; the counts are
            # classified below.
            note("tie_choice", name)
        else:
            note("position_unexplained", name, "bwa %s%s:%d brewery %s%s:%d" % (b.key + w.key))

        bc = (b.tags.get("X0"), b.tags.get("X1"), b.mapq)
        wc = (w.tags.get("X0"), w.tags.get("X1"), w.mapq)
        if bc == wc:
            note("counts_agree", name)
            continue
        detail = "bwa X0/X1/MAPQ %s/%s/%s brewery %s/%s/%s oracle c1/c2 %d/%d c1s/c2s %d/%d" % (
            bc + wc + (o.c1, o.c2, o.c1s, o.c2s))
        w_locus = wc[0] == o.c1 and (wc[1] is None or wc[1] == o.c2) and wc[2] == o.mapq
        if junction is not None:
            note("junction_counts", name, detail)
        elif w_locus and bc[0] == o.c1s and (bc[1] is None or bc[1] == o.c2s) and bc[2] == o.mapq_s:
            note("span_vs_locus", name, detail)
        elif w_locus and has_window and (bc[0], bc[1] if bc[1] is not None else 0) == oc.sa_dedup_counts(o, R)[:2]:
            note("bwa_sa_dedup", name, detail)
        else:
            note("counts_unexplained", name, detail)

    unexplained = ("bwa_only", "brewery_only", "position_unexplained", "counts_unexplained")
    print("pair_compare compat: %s vs %s (oracle %s)" % (a.bwa, a.brewery, a.oracle))
    print("%-24s %8s  examples" % ("category", "reads"))
    for cat, items in cats.items():
        quiet = cat in ("both_unmapped", "both_mapped", "same_position", "same_alignment", "counts_agree")
        ex = "" if quiet else "; ".join("%s %s" % it if it[1] else it[0] for it in items[:a.examples])
        print("%-24s %8d  %s" % (cat, len(items), ex))
    if a.list:
        with open(a.list, "w") as f:
            for cat, items in cats.items():
                if cat in ("both_unmapped", "both_mapped", "same_position", "same_alignment", "counts_agree"):
                    continue
                for n, d in items:
                    f.write("%s\t%s\t%s\n" % (cat, n, d))
    return 1 if any(cats[c] for c in unexplained) else 0


PE_FIELDS = ("FLAG", "RNAME", "POS", "MAPQ", "CIGAR", "RNEXT", "PNEXT", "TLEN", "SEQ")
PE_TAGS = ("XT", "NM", "XN", "SM", "AM", "X0", "X1", "XM", "XO", "XG", "MD", "XA")


def read_pairs(path):
    """Primary records of paired reads by (name, mate)."""
    out = {}
    with open_text(path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            c = line.rstrip("\n").split("\t")
            flag = int(c[1])
            if flag & 0x900 or not flag & 1:
                continue
            tags = {}
            for t in c[11:]:
                tg, _, val = t.split(":", 2)
                tags[tg] = val
            if "XA" in tags:
                tags["XA"] = ";".join(sorted(x for x in tags["XA"].split(";") if x))
            rec = dict(zip(PE_FIELDS, (flag, c[2], int(c[3]), int(c[4]), c[5], c[6], int(c[7]), int(c[8]), c[9])))
            rec.update({t: tags.get(t) for t in PE_TAGS})
            out[(c[0], 1 if flag & 0x40 else 2)] = rec
    return out


def read_se_list(path):
    out = {}
    if path:
        with open_text(path) as f:
            for line in f:
                cat, name = line.rstrip("\n").split("\t")[:2]
                out.setdefault(name, cat)
    return out


def cmd_sampe(a):
    bwa, brw = read_pairs(a.bwa), read_pairs(a.brewery)
    if set(bwa) != set(brw):
        sys.exit("pair_compare.py: the two SAM files hold different pairs (%d vs %d records)" % (len(bwa), len(brw)))
    se = {1: read_se_list(a.se1), 2: read_se_list(a.se2)}
    names = sorted({n for n, _ in bwa})
    cats = collections.OrderedDict((k, []) for k in ("same", "repeat_tie", "unexplained"))
    field_diffs = collections.Counter()
    tally = collections.Counter()
    for name in names:
        diff = []
        for m in (1, 2):
            b, w = bwa[(name, m)], brw[(name, m)]
            for k in PE_FIELDS + PE_TAGS:
                if b[k] != w[k]:
                    diff.append((m, k, b[k], w[k]))
            for tag, rec in (("bwa", b), ("brewery", w)):
                tally[tag + "_mapped"] += not rec["FLAG"] & 4
                tally[tag + "_proper"] += bool(rec["FLAG"] & 2)
                tally[tag + "_rescued"] += rec["XT"] == "M"
        if not diff:
            cats["same"].append((name, ""))
            continue
        for m, k, _, _ in diff:
            field_diffs[k] += 1
        detail = " ".join("r%d.%s=%s/%s" % d for d in diff[:6])
        se_cat = se[1].get(name) or se[2].get(name)
        if se_cat:
            cats.setdefault("se_" + se_cat, []).append((name, detail))
        elif any(int(r[(name, m)]["X0"] or 0) > 1 for r in (bwa, brw) for m in (1, 2)):
            cats["repeat_tie"].append((name, detail))
        else:
            cats["unexplained"].append((name, detail))
    unexplained = [c for c in cats if c == "unexplained" or c.endswith(("_unexplained", "bwa_only", "brewery_only"))]
    print("pair_compare sampe: %s vs %s" % (a.bwa, a.brewery))
    n = len(names)
    print("pairs %d; all fields of both mates equal: %d (%.3f%%)" % (n, len(cats["same"]), 100.0 * len(cats["same"]) / max(n, 1)))
    print("records mapped bwa/BreWeRY %d/%d, proper %d/%d, mate-rescued (XT:M) %d/%d" % tuple(
        tally[t + s] for s in ("_mapped", "_proper", "_rescued") for t in ("bwa", "brewery")))
    print("%-34s %8s  examples" % ("category", "pairs"))
    for cat, items in cats.items():
        ex = "" if cat == "same" else "; ".join("%s %s" % it for it in items[:a.examples])
        print("%-34s %8d  %s" % (cat, len(items), ex))
    if field_diffs:
        print("differing fields (records): " + ", ".join("%s %d" % kv for kv in field_diffs.most_common()))
    if a.list:
        with open(a.list, "w") as f:
            for cat, items in cats.items():
                if cat != "same":
                    for nm, d in items:
                        f.write("%s\t%s\t%s\n" % (cat, nm, d))
    return 1 if any(cats[c] for c in unexplained) else 0


def sim_outcomes(path, tol):
    """(name, mate) -> (src, outcome) for sim_adna.py reads; outcome unmapped/correct/wrong."""
    out = {}
    with open_text(path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            c = line.split("\t", 10)
            flag = int(c[1])
            if flag & 0x900:
                continue
            q = c[0].split(":")
            src, contig, pos1, strand, refspan = q[1], q[2], int(q[3]), q[4], int(q[5])
            mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
            if flag & 4:
                out[(c[0], mate)] = (src, "unmapped")
                continue
            seqlen = len(c[9])
            exp_rev, exp_left = strand == "-", pos1
            if mate == 1 and strand == "-":
                exp_left = pos1 + refspan - seqlen
            elif mate == 2:
                exp_rev = not exp_rev
                if strand == "+":
                    exp_left = pos1 + refspan - seqlen
            ok = (src == "hum" and c[2] == contig and bool(flag & 0x10) == exp_rev and abs(int(c[3]) - exp_left) <= tol)
            out[(c[0], mate)] = (src, "correct" if ok else "wrong")
    return out


def cmd_sim_superset(a):
    B, W = sim_outcomes(a.bwa, a.tol), sim_outcomes(a.brewery, a.tol)
    if set(B) != set(W):
        sys.exit("pair_compare.py: the two SAM files hold different records (%d vs %d)" % (len(B), len(W)))
    lost, extra, both = [], collections.Counter(), collections.Counter()
    listing = open(a.list, "w") if a.list else None
    for k in sorted(B):
        (src, b), (_, w) = B[k], W[k]
        if b != "unmapped" and w == "unmapped":
            lost.append("%s/%d" % k)
            if listing:
                listing.write("bwa_only\t%s/%d\t%s\n" % (k + (b,)))
        elif w != "unmapped" and b == "unmapped":
            extra[(src, w)] += 1
            if listing:
                listing.write("brewery_only\t%s/%d\t%s %s\n" % (k + (src, w)))
        elif b != "unmapped" and src == "hum":
            both[(b, w)] += 1
            if listing and b != w:
                listing.write("both_%s_%s\t%s/%d\t\n" % ((b, w) + k))
    if listing:
        listing.close()
    print("pair_compare sim-superset: %s vs %s" % (a.bwa, a.brewery))
    print("records %d; mapped by bwa %d, by BreWeRY %d; mapped by bwa only: %d%s" % (
        len(B), sum(v[1] != "unmapped" for v in B.values()), sum(v[1] != "unmapped" for v in W.values()),
        len(lost), (" (" + ", ".join(lost[:a.examples]) + ")") if lost else ""))
    print("mapped by BreWeRY only: " + (", ".join("%s %s %d" % (s, o, n) for (s, o), n in sorted(extra.items())) or "none"))
    print("endogenous mapped by both (bwa / BreWeRY): " + ", ".join("%s/%s %d" % (x, y, n) for (x, y), n in sorted(both.items())))
    return 1 if lost else 0


def load_per_read(path):
    out = {}
    with open_text(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            out[(d["id"], d["mate"])] = d
    return out


def oracle_unmapped(path):
    """Names of the reads an oracle TSV leaves unmapped (n_acc == 0)."""
    out = set()
    with open_text(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 4)
            if c[3] == "0":
                out.add(c[0])
    return out


def cmd_superset(a):
    B, W = load_per_read(a.bwa), load_per_read(a.brewery)
    if set(B) != set(W):
        sys.exit("pair_compare.py: the two tables hold different reads (%d vs %d)" % (len(B), len(W)))
    beyond_ry = oracle_unmapped(a.oracle) if a.oracle else set()
    lost, extra = [], collections.Counter()
    n_beyond = collections.Counter()
    both = collections.Counter()
    listing = open(a.list, "w") if a.list else None
    for k in sorted(B):
        b, w = B[k], W[k]
        bm, wm = b["outcome"] != "unmapped", w["outcome"] != "unmapped"
        if bm and not wm and k[0] in beyond_ry:
            n_beyond[b["outcome"]] += 1
            if listing:
                listing.write("beyond_ry_budget\t%s\t%s %s %s:%s\n" % (k[0], b["outcome"], b["strand"], b["rname"], b["pos"]))
        elif bm and not wm:
            lost.append(k[0])
            if listing:
                listing.write("bwa_only\t%s\t%s %s:%s\n" % (k[0], b["strand"], b["rname"], b["pos"]))
        elif wm and not bm:
            extra[(w["src"], w["outcome"])] += 1
            if listing:
                listing.write("brewery_only\t%s\t%s %s %s:%s len=%s ndmg=%s\n" % (
                    k[0], w["src"], w["outcome"], w["rname"], w["pos"], w["len"], w["ndmg"]))
        elif bm and wm and b["src"] == "mt":
            both[(b["outcome"], w["outcome"])] += 1
    if listing:
        listing.close()
    n_bwa = sum(1 for d in B.values() if d["outcome"] != "unmapped")
    n_brw = sum(1 for d in W.values() if d["outcome"] != "unmapped")
    print("pair_compare superset: %s vs %s" % (a.bwa, a.brewery))
    print("reads %d; mapped by bwa %d, by BreWeRY %d; mapped by bwa only: %d%s" % (
        len(B), n_bwa, n_brw, len(lost), (" (" + ", ".join(lost[:a.examples]) + ")") if lost else ""))
    if a.oracle:
        print("mapped by bwa only, beyond the RY budget (the oracle leaves them unmapped): %d%s" % (
            sum(n_beyond.values()), (" (" + ", ".join("%s %d" % kv for kv in sorted(n_beyond.items())) + ")")
            if n_beyond else ""))
    srcs = sorted({s for s, _ in extra})
    print("mapped by BreWeRY only: %d = %s" % (sum(extra.values()), ", ".join(
        "%s %d" % (s, sum(n for (x, _), n in extra.items() if x == s)) for s in srcs) or "none"))
    mt_c, mt_w = extra[("mt", "correct")], extra[("mt", "wrong")]
    if mt_c + mt_w:
        print("  mt reads mapped by BreWeRY only: %d correct, %d wrong (%.2f%% correct)" % (
            mt_c, mt_w, 100.0 * mt_c / (mt_c + mt_w)))
    if both:
        print("  mt reads mapped by both (bwa outcome / BreWeRY outcome): %s" % ", ".join(
            "%s/%s %d" % (x, y, n) for (x, y), n in sorted(both.items())))
    return 1 if lost else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    s = sub.add_parser("compat")
    s.add_argument("--oracle", required=True)
    s.add_argument("bwa")
    s.add_argument("brewery")
    s.add_argument("--list")
    s.add_argument("--examples", type=int, default=5)
    s.set_defaults(fn=cmd_compat)
    s = sub.add_parser("sampe")
    s.add_argument("bwa")
    s.add_argument("brewery")
    s.add_argument("--se1")
    s.add_argument("--se2")
    s.add_argument("--list")
    s.add_argument("--examples", type=int, default=5)
    s.set_defaults(fn=cmd_sampe)
    s = sub.add_parser("sim-superset")
    s.add_argument("bwa")
    s.add_argument("brewery")
    s.add_argument("--tol", type=int, default=10)
    s.add_argument("--list")
    s.add_argument("--examples", type=int, default=5)
    s.set_defaults(fn=cmd_sim_superset)
    s = sub.add_parser("superset")
    s.add_argument("bwa")
    s.add_argument("brewery")
    s.add_argument("--oracle")
    s.add_argument("--list")
    s.add_argument("--examples", type=int, default=5)
    s.set_defaults(fn=cmd_superset)
    a = ap.parse_args()
    if not getattr(a, "fn", None):
        ap.print_help()
        return 2
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())

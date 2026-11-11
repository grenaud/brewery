#!/usr/bin/env python3
"""Independent Python implementation of the oracle definition (docs/ORACLE.md) for tiny inputs.

It shares no code with the C++ oracle: it enumerates the complete admissible set by depth-first
search from every start of every text (no filter, no band, no Pareto pruning, no traceback), and
re-implements acceptance, the per-locus optimum, the reporting window, c1/c2, MAPQ, the flags
and the TSV format from the document. Parameters are taken from the #params line of an oracle
TSV so that both run with identical settings; reads and reference are re-read here.

  python3 -I pyref.py oracle.tsv ref.fa reads.fq > pyref.tsv     (diff against oracle.tsv)
"""
import math
import struct
import sys

INF = float("inf")
NT4 = {c: i for i, c in enumerate("ACGT")}
NT4.update({c: i for i, c in enumerate("acgt")})
M, I, D = 0, 1, 2


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def cal_maxdiff(L, err, thres):
    """bwtaln.c:42-54; x = k! as a C int (wraps at k >= 13)."""
    elambda = math.exp(-L * err)
    s, y, x = elambda, 1.0, 1
    for k in range(1, 1000):
        y *= L * err
        x = (x * k) & 0xFFFFFFFF
        xs = x - (1 << 32) if x >= (1 << 31) else x
        s += elambda * y / xs
        if 1.0 - s < thres:
            return k
    return 2


def approx_mapq(c1, c2, n_mm, max_diff):
    if c1 == 0:
        return 23
    if c1 > 1:
        return 0
    if n_mm == max_diff:
        return 25
    if c2 == 0:
        return 37
    n = min(c2, 255)
    ln = int(4.343 * math.log(n) + 0.5)
    return 0 if ln > 23 else 23 - ln


def dmax(m, delta, thr):
    """Smallest x with P(Binomial(m, delta) > x) < thr."""
    if delta >= 1.0:
        return m
    if delta <= 0.0 or m == 0:
        return 0
    pmf = [math.comb(m, k) * delta ** k * (1 - delta) ** (m - k) for k in range(m + 1)]
    for x in range(m + 1):
        if sum(pmf[x + 1:]) < thr:
            return x
    return m


class Rand48:
    def __init__(self, seed):
        self.x = (seed << 16) | 0x330E

    def next(self):
        self.x = (0x5DEECE66D * self.x + 0xB) & ((1 << 48) - 1)
        return self.x >> 17


def read_fasta(path):
    """Names, codes (non-ACGT -> lrand48()&3 after srand48(11), as bwa index), N positions."""
    names, seqs, ns, rng = [], [], [], Rand48(11)
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line[0] == ">":
            names.append(line[1:].split()[0])
            seqs.append([])
            ns.append(set())
        else:
            for c in line:
                if c not in NT4:
                    ns[-1].add(len(seqs[-1]))
                seqs[-1].append(NT4[c] if c in NT4 else rng.next() & 3)
    return names, seqs, ns


def read_fastq(path):
    lines = [l.rstrip("\n") for l in open(path)]
    for i in range(0, len(lines), 4):
        name = lines[i][1:].split()[0]
        if len(name) > 2 and name[-2] == "/" and name[-1] in "12":
            name = name[:-2]
        yield name, [NT4.get(c, 4) for c in lines[i + 1]]


def classify(b, c, compat):
    """(o, d, m) for read base b against reference base c."""
    cg = c in (1, 2)
    if b == 4:
        o, d, m = 1, 0, 0
    elif b == c:
        o, d, m = 0, 0, 1 if cg else 0
    elif cg and (c, b) in ((1, 3), (2, 0)):
        o, d, m = 0, 1, 1
    else:
        o, d, m = 1, 0, 0
    return (o + d, 0, 0) if compat else (o, d, m)


def ops_key(rops, rev):
    """Canonical order of reversed op strings (from the read's 3' end)."""
    rank = {M: 2, I: 1, D: 0} if rev else {M: 0, D: 1, I: 2}
    return [rank[x] for x in rops]


def site_rate(i, b, L, P):
    """Positional model: rate of a damageable site at read position i with read base b (ORACLE.md 2.4)."""
    ct = b in (1, 3)  # read C/T: a C->T site; read A/G: a G->A site
    rt, ss = P["read_type"], P["ss"]
    if rt == 0:
        x = (min(i, L - 1 - i) if ct else -1) if ss else (i if ct else L - 1 - i)
    elif ss and rt == 2:
        x = -1 if ct else i
    else:
        x = i if ct else -1
    if x < 0:
        return P["floor"]
    return P["floor"] + (P["damage"] - P["floor"]) * math.pow(1.0 - P["decay"], x)


def site_cost(i, b, L, P):
    r = site_rate(i, b, L, P)
    if not r > 0:
        return P["s_mm"]
    return int(min(max(0.0, math.floor(-10.0 * math.log10(r) + 0.5)), P["s_mm"]))


def pb_tail(sites, read, P, d):
    """P(X >= d), X the number of damage events at the sites (bitmask of read positions)."""
    if d <= 0:
        return 1.0
    L = len(read)
    T = [1.0] + [0.0] * d
    for i in range(L):
        if sites >> i & 1:
            p = site_rate(i, read[i], L, P)
            q = 1.0 - p
            for t in range(d, 0, -1):
                T[t] = T[t] * q + T[t - 1] * p
    return T[d]


def is_ry_mismatch(b, c):
    """A transversion or a read N: a difference of the RY projection."""
    return b == 4 or (b ^ c) & 1 == 1


def enumerate_alignments(read, text, P, Dmax, Kmax):
    """All admissible alignments: list of (s0, e, (o, d, m, go, ge), reversed ops). Kmax caps the
    RY differences (transversions, Ns, gap bases)."""
    L, n, isk = len(read), len(text), P["iskip"]
    out = []

    def ok(r, t):
        return isk - 1 + t <= r <= L - 1 - isk - t

    pos = P["positional"]

    def dfs(q, j, st, o, d, m, go, ge, ops, v=0, sites=0, ds=0):
        if o + go + ge > Dmax or v + go + ge > Kmax:
            return
        if q == L:
            if st == M:
                out.append((s0, j, (o, d, m, go, ge), ops[::-1], sites, ds))
            return
        if j < n:
            co, cd, cm = classify(read[q], text[j], P["compat"])
            ops.append(M)
            ns = sites | (1 << q) if pos and cm else sites
            nds = ds + (site_cost(q, read[q], L, P) if pos and cd else 0)
            dfs(q + 1, j + 1, M, o + co, d + cd, m + cm, go, ge, ops, v + is_ry_mismatch(read[q], text[j]), ns, nds)
            ops.pop()
        t = go + ge
        if q > 0 and st in (M, I) and ok(q, t):  # inserted read base q
            if st == M and go < P["max_gapo"]:
                ops.append(I)
                dfs(q + 1, j, I, o, d, m, go + 1, ge, ops, v, sites, ds)
                ops.pop()
            elif st == I and ge < P["max_gape"]:
                ops.append(I)
                dfs(q + 1, j, I, o, d, m, go, ge + 1, ops, v, sites, ds)
                ops.pop()
        if q > 0 and j < n and st in (M, D) and ok(q, t):  # deleted text base j before read base q
            if st == M and go < P["max_gapo"]:
                ops.append(D)
                dfs(q, j + 1, D, o, d, m, go + 1, ge, ops, v, sites, ds)
                ops.pop()
            elif st == D and ge < P["max_gape"]:
                ops.append(D)
                dfs(q, j + 1, D, o, d, m, go, ge + 1, ops, v, sites, ds)
                ops.pop()

    for s0 in range(n):
        dfs(0, s0, M, 0, 0, 0, 0, 0, [])
    return out


def cigar(fops):
    s, i = "", 0
    while i < len(fops):
        k = i
        while k < len(fops) and fops[k] == fops[i]:
            k += 1
        s += "%d%s" % (k - i, "MID"[fops[i]])
        i = k
    return s


def report(name, read, P, names, texts, lengths, ns):
    L = len(read)
    Dm = cal_maxdiff(L, 0.02, P["fnr"]) if P["fnr"] > 0 else P["max_diff"]
    # RY budget (P5): a fixed --ry-maxdiff, else the --ry-err rate (0: none), at most D.
    if P["ry_max_diff"] >= 0:
        Km = min(P["ry_max_diff"], Dm)
    elif P["ry_err"] > 0:
        Km = min(cal_maxdiff(L, P["ry_err"], P["fnr"] if P["fnr"] > 0 else f32(0.04)), Dm)
    else:
        Km = Dm
    if read.count(4) > Km:
        return "%s\t%d\t%d\t0\t-1\t0\t0\t-1\t0\t0\t0\t0\t*\tmany_n\t*" % (name, L, Dm)
    ents = []  # (S, db, dt, mm, via_a, go, ge, m, key_locus, key_span, rops, rev, tidx, s0, e)
    for tidx, (contig, rev, text) in enumerate(texts):
        for s0, e, (o, d, m, go, ge), rops, sites, ds in enumerate_alignments(read, text, P, Dm, Km):
            S = P["s_mm"] * o + (ds if P["positional"] else P["s_dmg"] * d) + P["s_gapo"] * go + P["s_gape"] * ge
            db, dt = o + go + ge, o + d + go + ge
            via_a = dt <= Dm
            if P["positional"]:
                via_b = db <= Dm and pb_tail(sites, read, P, d) >= P["dmg_fnr"]
            else:
                via_b = not P["compat"] and db <= Dm and d <= dmax(m, P["damage"], P["dmg_fnr"])
            if not (via_a or via_b):
                continue
            pos = lengths[contig] - e if rev else s0
            ents.append(dict(S=S, db=db, dt=dt, mm=o, via_a=via_a, go=go, ge=ge, m=m, rops=rops, rev=rev,
                             tidx=tidx, s0=s0, e=e, locus=(contig, int(rev), pos),
                             span=(contig, int(rev), pos, e - s0)))
    if not ents:
        return "%s\t%d\t%d\t0\t-1\t0\t0\t-1\t0\t0\t0\t0\t*\t-\t*" % (name, L, Dm)
    sstar = min(x["S"] for x in ents)
    dbs = [x["db"] for x in ents if x["S"] == sstar]
    dmax_, dmin_ = max(dbs), min(dbs)
    loci, spans = {}, {}
    for x in ents:
        loci.setdefault(x["locus"], []).append(x)
        spans.setdefault(x["span"], []).append(x)

    def in_window(x, wd):
        return P["non_stop"] or (x["S"] <= sstar + P["s_mm"] and x["db"] <= wd)

    def counts(groups, wd):
        n1 = sum(1 for g in groups.values() if min(x["S"] for x in g) == sstar)
        nw = sum(1 for g in groups.values() if any(in_window(x, wd) for x in g))
        return n1, (0 if n1 > P["max_top2"] else nw - n1)

    wd_max, wd_min = min(Dm, dmax_ + 1), min(Dm, dmin_ + 1)
    c1, c2 = counts(loci, wd_max)
    c1s, c2s = counts(spans, wd_max)
    _, c2_lo = counts(loci, wd_min)
    _, c2s_lo = counts(spans, wd_min)

    reps = []
    for key in sorted(loci):
        g = loci[key]
        if min(x["S"] for x in g) != sstar:
            continue
        best = min(g, key=lambda x: (x["S"], x["db"], x["dt"], x["go"], x["ge"], -x["m"], ops_key(x["rops"], x["rev"])))
        reps.append((key, best))

    def lr_cap(groups, n1, n2):
        # positional model: q <= round(10 log10(1 + 1/R)), R over the other window groups
        if not P["positional"] or n1 != 1 or n2 <= 0:
            return 1 << 30
        nd = {}
        for g in groups.values():
            if min(x["S"] for x in g) == sstar:
                continue
            ws = [x["S"] for x in g if in_window(x, wd_max)]
            if ws:
                nd[min(ws) - sstar] = nd.get(min(ws) - sstar, 0) + 1
        r = 0.0
        for k in sorted(nd):
            r += nd[k] * math.pow(10.0, -float(k) / 10.0)
        return int(10.0 * math.log10(1.0 + 1.0 / r) + 0.5) if r > 0 else 1 << 30

    def mapq_of(n1, n2, groups):
        cap = lr_cap(groups, n1, n2)
        q = min(approx_mapq(n1, n2, reps[0][1]["mm"], Dm), cap)
        alts = set()
        if n1 == 1:
            g = [g for g in groups.values() if min(x["S"] for x in g) == sstar][0]
            alts = {min(approx_mapq(n1, n2, x["mm"], Dm), cap) for x in g if x["S"] == sstar} - {q}
        return q, alts

    mapq, alt_q = mapq_of(c1, c2, loci)
    mapq_s, alt_qs = mapq_of(c1s, c2s, spans)

    bl = []
    for (contig, rev, pos), x in reps:
        text = texts[x["tidx"]][2]
        fops = x["rops"][::-1]
        o = d = m = 0
        q, j = 0, x["s0"]
        for op in fops:
            if op == M:
                co, cd, cm = classify(read[q], text[j], False)
                o, d, m = o + co, d + cd, m + cm
                q, j = q + 1, j + 1
            elif op == I:
                q += 1
            else:
                j += 1
        cg = cigar(x["rops"] if rev else fops)
        bl.append("%s%s:%d:%s:%d:%d:%d" % ("-" if rev else "+", names[contig], pos + 1, cg, o, d, m))

    flags = []
    if c1 > P["max_top2"]:
        flags.append("top2b")
    if any(p in ns[c] for (c, rev, pos), x in reps for p in range(pos, pos + x["e"] - x["s0"])):
        flags.append("ref_n")
    if not any(x["via_a"] for x in ents):
        flags.append("rescued")
    if not any(x["via_a"] and x["S"] == sstar for x in ents):
        flags.append("beyond_bwa_budget")
    if dmin_ != dmax_ and not P["non_stop"]:
        flags.append("dstar_min=%d,c2_dmin=%d,c2s_dmin=%d" % (dmin_, c2_lo, c2s_lo))
    if alt_q:
        flags.append("mapq_alt=" + "/".join(map(str, sorted(alt_q))))
    if alt_qs:
        flags.append("mapq_s_alt=" + "/".join(map(str, sorted(alt_qs))))

    win = []
    for key in sorted(spans):
        g = [x for x in spans[key] if in_window(x, wd_max)]
        if not g:
            continue
        if c1 > P["max_top2"] and min(x["S"] for x in spans[key]) != sstar:
            continue
        w = min(g, key=lambda x: (x["S"], x["db"]))
        contig, rev, pos, rlen = key
        win.append("%s%s:%d:%d:%d:%d" % ("-" if rev else "+", names[contig], pos + 1, rlen, w["S"], w["db"]))
    return "\t".join(map(str, [name, L, Dm, len(loci), sstar, c1, c2, dmax_, mapq, c1s, c2s, mapq_s,
                                ";".join(bl), ",".join(flags) or "-", ";".join(win) or "*"]))


def main():
    tsv, ref, fq = sys.argv[1:4]
    raw = None
    for line in open(tsv):
        if line.startswith("#params"):
            raw = dict(kv.split("=", 1) for kv in line.split("\t", 1)[1].split())
            break
    if raw is None:
        sys.exit("pyref: no #params line in %s" % tsv)
    P = dict(compat=raw["mode"] == "compat", fnr=f32(float(raw["fnr"])), max_diff=int(raw["max_diff"]),
             max_gapo=int(raw["max_gapo"]), max_gape=int(raw["max_gape"]), iskip=int(raw["iskip"]),
             s_mm=int(raw["s_mm"]), s_gapo=int(raw["s_gapo"]), s_gape=int(raw["s_gape"]),
             damage=float(raw["damage"]), max_top2=int(raw["max_top2"]), non_stop=raw["non_stop"] == "1")
    P["s_dmg"] = P["s_mm"] if P["compat"] else (
        min(P["s_mm"], max(0, int(round(-10 * math.log10(P["damage"]))))) if P["damage"] > 0 else P["s_mm"])
    P["dmg_fnr"] = float(raw["dmg_fnr"])
    P["ry_err"] = float(raw["ry_err"])
    P["ry_max_diff"] = int(raw["ry_max_diff"])
    P["positional"] = "damage_decay" in raw and not P["compat"]
    if P["positional"]:
        P.update(decay=float(raw["damage_decay"]), floor=float(raw["damage_floor"]), ss=raw["ss_library"] == "1",
                 read_type=int(raw["read_type"]))
    if P["fnr"] <= 0:
        P["fnr"] = -1
    names, seqs, ns = read_fasta(ref)
    texts, lengths = [], [len(s) for s in seqs]
    for i, s in enumerate(seqs):
        texts.append((i, False, s))
        texts.append((i, True, [3 - c for c in reversed(s)]))
    for name, read in read_fastq(fq):
        print(report(name, read, P, names, texts, lengths, ns))


if __name__ == "__main__":
    main()

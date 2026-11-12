# true damage rates of the endogenous merged reads of a subsample (gargammel truth):
# mean = (CT+GA events)/(C+G sites) over the whole read (the constant model's delta),
# end = CT at the 5' base + GA at the 3' base (ss: CT at both terminal bases), interior = sites >= 10 from both ends.
import gzip, sys, subprocess
truthf, bam = sys.argv[1], sys.argv[2]
truth = {}
with gzip.open(truthf, "rt") as f:
    h = f.readline().rstrip("\n").split("\t")
    for l in f:
        x = dict(zip(h, l.rstrip("\n").split("\t")))
        if x["src"] != "hum": continue
        ev = {}
        for e in x["dmg"].split(","):
            if e and ":" in e:
                p, t = e.split(":"); ev[int(p)] = t
        truth[x["id"]] = (int(x["len"]), ev)
p = subprocess.Popen(["samtools", "view", "-F", "0x1", bam], stdout=subprocess.PIPE, text=True)
n = 0
tot = [0, 0]; ct5 = [0, 0]; ga3 = [0, 0]; ct3 = [0, 0]; inner = [0, 0]
for l in p.stdout:
    c = l.split("\t"); t = truth.get(c[0])
    if not t: continue
    L, ev = t; s = c[9]
    if len(s) != L: continue
    n += 1
    for i, b in enumerate(s):
        e = ev.get(i)
        isC = b == "C" or e == "CT"; isG = b == "G" or e == "GA"
        if not (isC or isG): continue
        hit = e in ("CT", "GA") and ((isC and e == "CT") or (isG and e == "GA"))
        tot[0] += 1; tot[1] += hit
        if isC and i == 0: ct5[0] += 1; ct5[1] += e == "CT"
        if isC and i == L - 1: ct3[0] += 1; ct3[1] += e == "CT"
        if isG and i == L - 1: ga3[0] += 1; ga3[1] += e == "GA"
        if 10 <= i <= L - 11: inner[0] += 1; inner[1] += hit
r = lambda a: a[1] / a[0] if a[0] else 0.0
print("\t".join(["reads", "mean", "ct5_end", "ga3_end", "ct3_end", "interior"]))
print("%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f" % (n, r(tot), r(ct5), r(ga3), r(ct3), r(inner)))

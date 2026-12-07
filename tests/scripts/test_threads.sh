#!/usr/bin/env bash
# The output does not depend on the thread count nor, except for pairs, on the batch size: the
# pipelined batches (DESIGN §8) give the records of -t 1 with -t 2 and -t 4 at every --batch-size,
# down to one read unit per batch (many batches in flight, each pair batch with its own insert-size
# model, passed on in input order). Inputs: single reads and two-file pairs on rCRS (tests/data), and
# on a synthetic 150 kb genome with a dispersed repeat: merged reads, interleaved pairs, and an
# unaligned BAM of merged reads and pairs; the fixed model (--damage 0.3) and the default estimated
# model (--damage auto), whose estimate and records must not depend on either.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SIM=$TMP/sim.py
cat > "$SIM" <<'EOF'
import random, sys
out = sys.argv[1]
rng = random.Random(9090)
comp = str.maketrans("ACGT", "TGCA")
def rc(s):
    return s.translate(comp)[::-1]
def rand(n):
    return "".join(rng.choice("ACGT") for _ in range(n))
# 150 kb with 40 copies of a 300 bp element at 2% divergence (reads with many candidates).
element = rand(300)
parts = []
for i in range(40):
    parts.append(rand(3450))
    parts.append("".join(c if rng.random() > 0.02 else rng.choice("ACGT") for c in element))
g = "".join(parts)
with open(out + "/g.fa", "w") as f:
    f.write(">g\n")
    for i in range(0, len(g), 80):
        f.write(g[i:i + 80] + "\n")
def f(x):
    return 0.01 + 0.29 * 0.65 ** x
def damage(m):
    o = []
    n = len(m)
    for i, c in enumerate(m):
        u = rng.random()
        if c == "C" and u < f(i):
            c = "T"
        elif c == "G" and u < f(n - 1 - i):
            c = "A"
        elif rng.random() < 0.002:
            c = "C" if c == "A" else "A"
        o.append(c)
    return "".join(o)
def molecule(lo, hi):
    n = rng.randint(lo, hi)
    p = rng.randrange(len(g) - n)
    m = g[p:p + n]
    return damage(rc(m) if rng.random() < 0.5 else m)
def fq(f, name, s):
    f.write("@%s\n%s\n+\n%s\n" % (name, s, "I" * len(s)))
with open(out + "/merged.fq", "w") as fo:
    for i in range(5000):
        fq(fo, "M_m%d" % i, rand(rng.randint(35, 90)) if i % 10 == 9 else molecule(35, 90))
with open(out + "/pairs.fq", "w") as fo:
    for i in range(1500):
        m = molecule(120, 220)
        fq(fo, "q%d/1" % i, m[:45])
        fq(fo, "q%d/2" % i, rc(m)[:45])
with open(out + "/mixed.sam", "w") as fo:
    fo.write("@HD\tVN:1.6\tSO:unsorted\n")
    def rec(name, flag, s):
        fo.write("%s\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n" % (name, flag, s, "I" * len(s)))
    for i in range(5000):
        if i % 5 == 4:
            m = molecule(120, 220)
            rec("x%d" % i, 77, m[:45])
            rec("x%d" % i, 141, rc(m)[:45])
        else:
            rec("M_x%d" % i, 4, rand(rng.randint(35, 90)) if i % 10 == 9 else molecule(35, 90))
EOF
"$PYTHON" -I "$SIM" "$TMP" || die "simulation"
G=$TMP/g
"$BREWERY" index -v 1 -p "$G" "$TMP/g.fa" || die "brewery index g.fa"
RCRS=$TMP/rcrs
"$BREWERY" index -v 1 -p "$RCRS" "$DATA/rCRS.fa" || die "brewery index rCRS.fa"
TINY=$TMP/tiny
"$BREWERY" index -v 1 -p "$TINY" "$REF_FASTA" || die "brewery index tiny_ref.fa"
# The mixed reads as an unaligned BAM: nothing aligns to tiny_ref.fa, so every record passes through.
aln "$TMP/unused" -f "$TMP/mixed.bam" "$TINY" "$TMP/mixed.sam"
grep -q '5000 units = 0 single + 4000 merged + 1000 pairs' "$TMP/stderr" || die "mixed.bam: $(cat "$TMP/stderr")"

records() { grep -v '^@PG' "$1"; }
model_of() { grep '^@PG' "$1" | grep -o 'DS:--damage auto: .*' | cut -f1; }

# same_everywhere NAME BATCH_INDEPENDENT INDEX INPUT... -- OPTIONS...: -t 1/2/4 at the default batch
# size, 500, 37 and 1 give the records of -t 1 at that batch size, and of -t 1 at the default batch
# size if BATCH_INDEPENDENT (no pairs).
same_everywhere() {
    local name=$1 independent=$2 index=$3
    shift 3
    local -a inputs=()
    while [[ $1 != -- ]]; do
        inputs+=("$1")
        shift
    done
    shift
    local b t first="" base
    for b in default 500 37 1; do
        local -a bopt=()
        [[ $b != default ]] && bopt=(--batch-size "$b")
        base=$TMP/$name.$b.t1.sam
        aln "$base" -t 1 ${bopt[@]+"${bopt[@]}"} "$@" "$index" "${inputs[@]}"
        [[ -z $first ]] && first=$base
        for t in 2 4; do
            aln "$TMP/$name.$b.t$t.sam" -t "$t" ${bopt[@]+"${bopt[@]}"} "$@" "$index" "${inputs[@]}"
            diff <(records "$base") <(records "$TMP/$name.$b.t$t.sam") > /dev/null ||
                die "$name: --batch-size $b: -t $t != -t 1"
        done
        if [[ $independent == yes ]]; then
            diff <(records "$first") <(records "$base") > /dev/null || die "$name: --batch-size $b != the default"
        fi
    done
    local also=""
    [[ $independent == yes ]] && also=", the same records at every batch size"
    pass "$name: -t 1 = -t 2 = -t 4 at --batch-size default/500/37/1$also"
}

same_everywhere rcrs_single yes "$RCRS" "$DATA/rcrs_reads.fq.gz" -- --damage 0.3
same_everywhere rcrs_pairs no "$RCRS" "$DATA/rcrs_pairs_r1.fq.gz" "$DATA/rcrs_pairs_r2.fq.gz" -- --damage 0.3
same_everywhere merged yes "$G" "$TMP/merged.fq" -- --damage 0.3
same_everywhere pairs no "$G" "$TMP/pairs.fq" -- -p --damage 0.3
same_everywhere bam no "$G" "$TMP/mixed.bam" -- --damage 0.3

# The default: the estimated model (--damage auto). The estimate and the records do not depend on the
# thread count nor on the batch size (merged reads: the last iteration's results are kept; pairs are
# aligned again in their own input batches); with a coarse first iteration (--damage-est-first).
same_everywhere auto_merged yes "$G" "$TMP/merged.fq" -- --damage-est-min 1500
grep -q "keeping the alignments of the last iteration's" "$TMP/stderr" || die "auto_merged: nothing reused"
M=$(model_of "$TMP/auto_merged.default.t1.sam")
[[ -n $M ]] || die "auto_merged: no estimate in @PG DS"
for s in "$TMP"/auto_merged.*.sam; do
    [[ $(model_of "$s") == "$M" ]] || die "auto_merged: $s has another estimate"
done
same_everywhere auto_coarse yes "$G" "$TMP/merged.fq" -- --damage-est-min 1500 --damage-est-first 400
grep -q 'iteration 1 (coarse)' "$TMP/stderr" || die "auto_coarse: no coarse iteration"
same_everywhere auto_bam no "$G" "$TMP/mixed.bam" -- --damage-est-min 1500 --damage-est-first 400
same_everywhere auto_pairs no "$G" "$TMP/pairs.fq" -- -p --damage-est-min 1500
same_everywhere auto_const yes "$G" "$TMP/merged.fq" -- --damage auto-const --damage-est-min 1500
pass "estimated models: the same estimate in @PG DS at every thread count and batch size"

# --max-work: a small budget caps reads deterministically (same records at every thread count and
# batch size); every record that differs from the uncapped run has MAPQ 0 there, or is unmapped.
same_everywhere capped yes "$G" "$TMP/merged.fq" -- --damage 0.3 --max-work 20
n_capped=$(grep -o '[0-9]* reads ran out of --max-work' "$TMP/stderr" | cut -d' ' -f1)
[[ -n $n_capped && $n_capped -gt 0 ]] || die "capped: no read ran out of --max-work: $(cat "$TMP/stderr")"
aln "$TMP/uncapped.sam" -t 2 --damage 0.3 --max-work 0 "$G" "$TMP/merged.fq"
grep -q 'ran out of --max-work' "$TMP/stderr" && die "uncapped: --max-work 0 capped reads"
cat > "$TMP/capdiff.py" <<'EOF2'
import sys
def recs(path):
    return [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("@")]
a, b = recs(sys.argv[1]), recs(sys.argv[2])
assert len(a) == len(b) and all(x[0] == y[0] for x, y in zip(a, b)), "different read order"
n = 0
for x, y in zip(a, b):
    if x != y:
        n += 1
        if not int(y[1]) & 4 and int(y[4]) != 0:
            print("BAD", y[0])
            sys.exit()
print(n)
EOF2
n_diff=$("$PYTHON" -I "$TMP/capdiff.py" "$TMP/uncapped.sam" "$TMP/capped.default.t1.sam")
[[ $n_diff != BAD* ]] || die "capped: a record that differs from the uncapped run has MAPQ > 0: $n_diff"
[[ $n_diff -le $n_capped && $n_diff -gt 0 ]] || die "capped: $n_diff records differ, $n_capped reads capped"
pass "--max-work 20: $n_capped of 5000 reads capped, $n_diff records changed, each to MAPQ 0 or unmapped"

echo "all $N_CHECKS checks passed"

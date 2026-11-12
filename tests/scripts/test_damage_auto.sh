#!/usr/bin/env bash
# --damage auto end to end (DESIGN §5.7) on synthetic reads with a known constant damage rate
# (C->T and G->A in reference orientation at 0.12 on a random 200 kb genome; written by the Python
# below): the estimate converges near 0.12, is logged and written to @PG DS; the output equals a
# plain run with --damage <estimate> --damage-decay 0 (every read, also the buffered first ones,
# aligned with the one rate); -t 1 = -t 4; standard input = file; interleaved pairs; the fallback
# when the input has too few informative reads; option errors.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SIM=$TMP/sim.py
cat > "$SIM" <<'EOF'
import random, sys
out = sys.argv[1]
rng = random.Random(4242)
g = "".join(rng.choice("ACGT") for _ in range(200000))
with open(out + "/g.fa", "w") as f:
    f.write(">g\n")
    for i in range(0, len(g), 80):
        f.write(g[i:i + 80] + "\n")
comp = str.maketrans("ACGT", "TGCA")
def rc(s):
    return s.translate(comp)[::-1]
def damage(s, delta):
    o = []
    for c in s:
        if c == "C" and rng.random() < delta:
            c = "T"
        elif c == "G" and rng.random() < delta:
            c = "A"
        elif rng.random() < 0.003:
            c = "C" if c == "A" else "A"
        o.append(c)
    return "".join(o)
def fq(f, name, s):
    f.write("@%s\n%s\n+\n%s\n" % (name, s, "I" * len(s)))
with open(out + "/reads.fq", "w") as f:
    for i in range(4000):
        n = rng.randint(35, 90)
        if i % 10 == 9:
            s = "".join(rng.choice("ACGT") for _ in range(n))
        else:
            p = rng.randrange(len(g) - n)
            s = damage(g[p:p + n], 0.12)
            if rng.random() < 0.5:
                s = rc(s)
        fq(f, "r%d" % i, s)
with open(out + "/pairs.fq", "w") as f:
    for i in range(1500):
        n = rng.randint(120, 220)
        p = rng.randrange(len(g) - n)
        frag = damage(g[p:p + n], 0.12)
        if rng.random() < 0.5:
            frag = rc(frag)
        fq(f, "p%d/1" % i, frag[:45])
        fq(f, "p%d/2" % i, rc(frag)[:45])
EOF
"$PYTHON" -I "$SIM" "$TMP" || die "simulation"
G=$TMP/g
"$BREWERY" index -v 1 -p "$G" "$TMP/g.fa" || die "brewery index g.fa"

# rate_of SAM: the estimate written to @PG DS.
rate_of() {
    grep '^@PG' "$1" | grep -o 'DS:--damage auto: [a-z]* *rate [0-9.]*' | grep -o '[0-9.]*$'
}
records() { grep -v '^@PG' "$1"; }

# 1. Single reads: convergence near the true rate, log, @PG DS.
aln "$TMP/auto1.sam" -t 1 --damage auto --damage-est-min 500 "$G" "$TMP/reads.fq"
cp "$TMP/stderr" "$TMP/auto1.err"
grep -q 'DS:--damage auto: rate [0-9.]* (converged after [0-9]* iterations' "$TMP/auto1.sam" || die "@PG DS of --damage auto"
grep -q -- '--damage auto iteration 1: aligned at 0.3000' "$TMP/auto1.err" || die "iteration log"
RATE=$(rate_of "$TMP/auto1.sam")
"$PYTHON" -I -c "import sys; r = float(sys.argv[1]); sys.exit(0 if abs(r - 0.12) < 0.01 else 1)" "$RATE" \
    || die "estimate $RATE is not within 0.01 of the true rate 0.12"
pass "--damage auto converges to $RATE (true rate 0.12); logged and in @PG DS"

# 2. Every read is aligned with the final rate: the records equal a plain constant-model run.
aln "$TMP/plain.sam" -t 1 --damage "$RATE" --damage-decay 0 "$G" "$TMP/reads.fq"
diff <(records "$TMP/auto1.sam") <(records "$TMP/plain.sam") > /dev/null || die "auto records != --damage $RATE"
pass "records = --damage $RATE --damage-decay 0"

# 3. Threads, small batches (the estimation walks several batches) and standard input.
aln "$TMP/auto4.sam" -t 4 --damage auto --damage-est-min 500 "$G" "$TMP/reads.fq"
diff <(records "$TMP/auto1.sam") <(records "$TMP/auto4.sam") > /dev/null || die "-t 4 != -t 1"
[[ $(rate_of "$TMP/auto4.sam") == "$RATE" ]] || die "-t 4 rate"
aln "$TMP/stdin.sam" -t 3 --damage auto --damage-est-min 500 "$G" - < "$TMP/reads.fq"
diff <(records "$TMP/auto1.sam") <(records "$TMP/stdin.sam") > /dev/null || die "stdin != file"
aln "$TMP/small.sam" -t 2 --batch-size 300 --damage auto --damage-est-min 500 "$G" "$TMP/reads.fq"
RS=$(rate_of "$TMP/small.sam")
[[ "$RS" == "$RATE" ]] || die "--batch-size 300: rate $RS != $RATE (the estimate must not depend on the batch size)"
aln "$TMP/small_plain.sam" -t 2 --batch-size 300 --damage "$RS" --damage-decay 0 "$G" "$TMP/reads.fq"
diff <(records "$TMP/small.sam") <(records "$TMP/small_plain.sam") > /dev/null || die "--batch-size 300 records"
pass "-t 1 = -t 4 = standard input; --batch-size 300: same rate, = --damage $RS"

# 4. Interleaved pairs: both mates count; same records as the plain run with the estimate.
aln "$TMP/pairs.sam" -t 4 -p --damage auto --damage-est-min 500 "$G" "$TMP/pairs.fq"
RP=$(rate_of "$TMP/pairs.sam")
"$PYTHON" -I -c "import sys; r = float(sys.argv[1]); sys.exit(0 if abs(r - 0.12) < 0.015 else 1)" "$RP" \
    || die "pairs: estimate $RP is not within 0.015 of 0.12"
aln "$TMP/pairs_plain.sam" -t 2 -p --damage "$RP" --damage-decay 0 "$G" "$TMP/pairs.fq"
diff <(records "$TMP/pairs.sam") <(records "$TMP/pairs_plain.sam") > /dev/null || die "pairs records"
[[ $(grep -vc '^@' "$TMP/pairs.sam") -eq 3000 ]] || die "pairs: record count"
pass "pairs: estimate $RP, records = --damage $RP --damage-decay 0"

# 5. Too few informative reads: warning, the provisional rate (0.3), DS says so.
head -n 400 "$TMP/reads.fq" > "$TMP/few.fq"
aln "$TMP/few.sam" --damage auto --damage-est-min 500 "$G" "$TMP/few.fq"
grep -q 'warning: --damage auto: too few informative reads' "$TMP/stderr" || die "fallback warning"
grep -q 'DS:--damage auto: fallback rate 0.3000' "$TMP/few.sam" || die "fallback DS"
aln "$TMP/few_plain.sam" --damage 0.3 --damage-decay 0 "$G" "$TMP/few.fq"
diff <(records "$TMP/few.sam") <(records "$TMP/few_plain.sam") > /dev/null || die "fallback records"
# A small input that has enough reads converges on repeated passes over it.
aln "$TMP/few2.sam" --damage auto --damage-est-min 50 "$G" "$TMP/few.fq"
grep -q 'DS:--damage auto: rate [0-9.]* (converged' "$TMP/few2.sam" || die "small input convergence"
pass "fallback with a warning when too few informative reads; small inputs converge over repeated passes"

# 6. Option errors and warnings.
expect_failure 'cannot be combined with --bwa-compat' "$BREWERY" aln --damage auto --bwa-compat "$G" "$TMP/few.fq"
expect_failure 'cannot be combined with --damage-decay' "$BREWERY" aln --damage auto --damage-decay 0.1 "$G" "$TMP/few.fq"
expect_failure 'must be in \[0.0001, 1\)' "$BREWERY" aln --damage auto --damage-tol 0 "$G" "$TMP/few.fq"
expect_failure 'expected a or ab' "$BREWERY" aln --damage auto --damage-est-rule b "$G" "$TMP/few.fq"
expect_failure "must be a number in \[0, 1\) or 'auto'" "$BREWERY" aln --damage automatic "$G" "$TMP/few.fq"
aln "$TMP/tol.sam" --damage-tol 0.02 --damage 0.2 "$G" "$TMP/few.fq"
grep -q 'warning: --damage-tol ignored: they apply to --damage auto only' "$TMP/stderr" || die "ignored-option warning"
aln "$TMP/dec0.sam" --damage auto --damage-decay 0 --damage-est-rule a --damage-est-mapq 30 --damage-tol 0.005 \
    --damage-est-min 50 --damage-est-max 200 "$G" "$TMP/few.fq"
grep -q 'informative reads (MAPQ >= 30, rule (a) only)' "$TMP/stderr" || die "--damage-est-* options in the log"
pass "errors: --bwa-compat, --damage-decay > 0, bad --damage-tol/--damage-est-rule/--damage; warning without auto"

finish

#!/usr/bin/env bash
# --damage auto and --damage auto-const end to end (DESIGN §5.7) on synthetic reads from a random
# 200 kb genome (written by the Python below):
#   * auto (the positional model): merged reads with positional damage f(x) = 0.01 + 0.29 * 0.65^x
#     (end 0.30, decay 0.35, floor 0.01; ds: C->T from the 5' end, G->A from the 3' end), pairs of
#     the same molecules, and a single-stranded set (C->T from both ends, G->A at the floor);
#   * auto-const (the constant model): reads with a constant rate 0.12 in reference orientation.
# The estimates converge near the truth, are logged and written to @PG DS; the output equals a plain
# run with the printed parameters (--damage E --damage-decay D --damage-floor F, resp. --damage E
# --damage-decay 0; every read, also the buffered first ones, aligned with them, or for the last
# iteration's reads kept from it), also with a coarse first iteration (--damage-est-first); the
# engine statistics count every read once; -t 1 = -t 4; standard input = file; the same estimate and
# records with --batch-size 300; pairs are aligned again (no reuse); the fallback when the input has
# too few informative reads; option errors. The estimate is the default of `brewery aln` (section 12):
# the same estimate and records without --damage auto, marked as the default in the log and @PG DS, a
# fallback logged as info instead of a warning; a fixed model with --damage FLOAT, --damage-decay or
# --damage-floor; no estimate with --bwa-compat.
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
def other(c):
    return "C" if c == "A" else "A"
def damage(s, delta):
    """constant rate in reference orientation"""
    o = []
    for c in s:
        if c == "C" and rng.random() < delta:
            c = "T"
        elif c == "G" and rng.random() < delta:
            c = "A"
        elif rng.random() < 0.003:
            c = other(c)
        o.append(c)
    return "".join(o)
def f(x):
    return 0.01 + (0.30 - 0.01) * 0.65 ** x
def damage_pos(m, ss=False):
    """positional damage of a molecule in its 5'->3' orientation"""
    o = []
    n = len(m)
    for i, c in enumerate(m):
        u = rng.random()
        if c == "C" and u < (f(min(i, n - 1 - i)) if ss else f(i)):
            c = "T"
        elif c == "G" and u < (0.01 if ss else f(n - 1 - i)):  # ss: the model's flat G->A at the floor
            c = "A"
        elif rng.random() < 0.002:
            c = other(c)
        o.append(c)
    return "".join(o)
def molecule(lo, hi):
    n = rng.randint(lo, hi)
    p = rng.randrange(len(g) - n)
    m = g[p:p + n]
    return rc(m) if rng.random() < 0.5 else m
def fq(f, name, s):
    f.write("@%s\n%s\n+\n%s\n" % (name, s, "I" * len(s)))
def random_read():
    return "".join(rng.choice("ACGT") for _ in range(rng.randint(35, 90)))
with open(out + "/reads.fq", "w") as fo:
    for i in range(4000):
        if i % 10 == 9:
            s = random_read()
        else:
            n = rng.randint(35, 90)
            p = rng.randrange(len(g) - n)
            s = damage(g[p:p + n], 0.12)
            if rng.random() < 0.5:
                s = rc(s)
        fq(fo, "r%d" % i, s)
with open(out + "/pairs.fq", "w") as fo:
    for i in range(1500):
        n = rng.randint(120, 220)
        p = rng.randrange(len(g) - n)
        frag = damage(g[p:p + n], 0.12)
        if rng.random() < 0.5:
            frag = rc(frag)
        fq(fo, "p%d/1" % i, frag[:45])
        fq(fo, "p%d/2" % i, rc(frag)[:45])
for name, ss in (("pos", False), ("posss", True)):
    with open(out + "/%s.fq" % name, "w") as fo:
        for i in range(5000):
            fq(fo, "%s%d" % (name, i), random_read() if i % 10 == 9 else damage_pos(molecule(35, 90), ss))
with open(out + "/pospairs.fq", "w") as fo:
    for i in range(2500):
        m = damage_pos(molecule(120, 220))
        fq(fo, "q%d/1" % i, m[:45])
        fq(fo, "q%d/2" % i, rc(m)[:45])
# Unaligned SAM mixing single reads (4 of 5) and pairs (1 of 5), as a BAM of merged reads and
# unmerged pairs.
with open(out + "/mixed.sam", "w") as fo:
    fo.write("@HD\tVN:1.6\tSO:unsorted\n")
    def rec(name, flag, s):
        fo.write("%s\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n" % (name, flag, s, "I" * len(s)))
    for i in range(6000):
        if i % 5 == 4:
            m = damage_pos(molecule(120, 220))
            rec("x%d" % i, 77, m[:45])
            rec("x%d" % i, 141, rc(m)[:45])
        else:
            rec("x%d" % i, 4, random_read() if i % 10 == 9 else damage_pos(molecule(35, 90)))
EOF
"$PYTHON" -I "$SIM" "$TMP" || die "simulation"
G=$TMP/g
"$BREWERY" index -v 1 -p "$G" "$TMP/g.fa" || die "brewery index g.fa"

# rate_of SAM: the --damage auto-const estimate written to @PG DS.
rate_of() {
    grep '^@PG' "$1" | grep -o 'DS:--damage auto-const: [a-z]* *rate [0-9.]*' | grep -o '[0-9.]*$'
}
# model_of SAM: the --damage auto estimate in @PG DS, as options ("--damage E --damage-decay D --damage-floor F").
model_of() {
    grep '^@PG' "$1" | grep -o 'DS:--damage auto: [a-z ]*--damage [0-9.]* --damage-decay [0-9.]* --damage-floor [0-9.]*' |
        grep -o -- '--damage [0-9.].*$'
}
records() { grep -v '^@PG' "$1"; }
# engine_stats STDERR: the engine's read and search counts (log_summary), without the timings.
engine_stats() { grep -E 'aligned [0-9]+ reads: |search: [0-9]+ entries|seed search \(--search\)|pairs: [0-9]+ proper' "$1"; }
# near VALUE TRUTH TOL: |VALUE - TRUTH| < TOL
near() {
    "$PYTHON" -I -c "import sys; sys.exit(0 if abs(float(sys.argv[1]) - float(sys.argv[2])) < float(sys.argv[3]) else 1)" "$@"
}
# check_model "OPTIONS" END DECAY FLOOR: the estimate is near the simulated curve.
check_model() {
    local -a m
    read -r -a m <<< "$1"
    near "${m[1]}" "$2" 0.05 && near "${m[3]}" "$3" 0.12 && near "${m[5]}" "$4" 0.004 ||
        die "estimate '$1' is not near --damage $2 --damage-decay $3 --damage-floor $4"
}

# ---- --damage auto: the positional model ----------------------------------------------------------------

# 1. Merged reads: convergence near the true curve, log, @PG DS.
aln "$TMP/pos1.sam" -t 1 --damage auto --damage-est-min 1500 "$G" "$TMP/pos.fq"
cp "$TMP/stderr" "$TMP/pos1.err"
grep -q 'DS:--damage auto: --damage [0-9.]* --damage-decay [0-9.]* --damage-floor [0-9.]* (converged after [0-9]* iterations' \
    "$TMP/pos1.sam" || die "@PG DS of --damage auto"
grep -q -- '--damage auto iteration 1: aligned at --damage 0.3000 --damage-decay 0.1000 --damage-floor 0.1000' "$TMP/pos1.err" ||
    die "iteration log"
grep -q -- '--damage auto: positional damage model (double-stranded library), provisional' "$TMP/pos1.err" || die "start log"
MODEL=$(model_of "$TMP/pos1.sam")
check_model "$MODEL" 0.30 0.35 0.01
pass "--damage auto converges to $MODEL (truth 0.30 / 0.35 / 0.01); logged and in @PG DS"

# 2. Every read is aligned with the estimate: the records equal a plain run with the printed parameters.
# shellcheck disable=SC2086
aln "$TMP/pos_plain.sam" -t 1 $MODEL "$G" "$TMP/pos.fq"
cp "$TMP/stderr" "$TMP/pos_plain.err"
diff <(records "$TMP/pos1.sam") <(records "$TMP/pos_plain.sam") > /dev/null || die "auto records != $MODEL"
# The last iteration's alignments were kept, and the engine statistics count every read once.
grep -q "keeping the alignments of the last iteration's [0-9]* unpaired read units" "$TMP/pos1.err" || die "auto: no reuse"
grep -q 'aligned 5000 reads: ' "$TMP/pos1.err" || die "auto: engine read count"
diff <(engine_stats "$TMP/pos1.err") <(engine_stats "$TMP/pos_plain.err") > /dev/null || die "auto: engine statistics"
# ... and differ from the fixed default model's (the estimate matters).
aln "$TMP/pos_fixed.sam" -t 1 --damage 0.3 "$G" "$TMP/pos.fq"
! diff <(records "$TMP/pos1.sam") <(records "$TMP/pos_fixed.sam") > /dev/null || die "auto records = fixed default records"
pass "records = $MODEL (and differ from the fixed default model's)"

# 3. Threads, standard input, small batches.
aln "$TMP/pos4.sam" -t 4 --damage auto --damage-est-min 1500 "$G" "$TMP/pos.fq"
diff <(records "$TMP/pos1.sam") <(records "$TMP/pos4.sam") > /dev/null || die "auto: -t 4 != -t 1"
[[ $(model_of "$TMP/pos4.sam") == "$MODEL" ]] || die "auto: -t 4 estimate"
aln "$TMP/posin.sam" -t 3 --damage auto --damage-est-min 1500 "$G" - < "$TMP/pos.fq"
diff <(records "$TMP/pos1.sam") <(records "$TMP/posin.sam") > /dev/null || die "auto: stdin != file"
aln "$TMP/possmall.sam" -t 2 --batch-size 300 --damage auto --damage-est-min 1500 "$G" "$TMP/pos.fq"
[[ $(model_of "$TMP/possmall.sam") == "$MODEL" ]] || die "auto: --batch-size 300 gives another estimate"
# shellcheck disable=SC2086
aln "$TMP/possmall_plain.sam" -t 2 --batch-size 300 $MODEL "$G" "$TMP/pos.fq"
diff <(records "$TMP/possmall.sam") <(records "$TMP/possmall_plain.sam") > /dev/null || die "auto: --batch-size 300 records"
diff <(records "$TMP/pos1.sam") <(records "$TMP/possmall.sam") > /dev/null || die "auto: --batch-size 300 != default"
pass "auto: -t 1 = -t 4 = standard input; --batch-size 300: same estimate and records, = $MODEL"

# 3b. A coarse first iteration (--damage-est-first 400 of 1500): never accepted as converged; the
# full iteration after it is kept; the same invariants.
aln "$TMP/posc1.sam" -t 1 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/pos.fq"
cp "$TMP/stderr" "$TMP/posc1.err"
grep -q -- '--damage auto iteration 1 (coarse): aligned at --damage 0.3000 --damage-decay 0.1000 --damage-floor 0.1000' \
    "$TMP/posc1.err" || die "coarse iteration log"
grep -q -- '--damage auto iteration 2: aligned at' "$TMP/posc1.err" || die "coarse: no full iteration"
grep -q "keeping the alignments of the last iteration's" "$TMP/posc1.err" || die "coarse: no reuse"
MC=$(model_of "$TMP/posc1.sam")
check_model "$MC" 0.30 0.35 0.01
# shellcheck disable=SC2086
aln "$TMP/posc_plain.sam" -t 1 $MC "$G" "$TMP/pos.fq"
cp "$TMP/stderr" "$TMP/posc_plain.err"
diff <(records "$TMP/posc1.sam") <(records "$TMP/posc_plain.sam") > /dev/null || die "coarse: records != $MC"
diff <(engine_stats "$TMP/posc1.err") <(engine_stats "$TMP/posc_plain.err") > /dev/null || die "coarse: engine statistics"
aln "$TMP/posc4.sam" -t 4 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/pos.fq"
diff <(records "$TMP/posc1.sam") <(records "$TMP/posc4.sam") > /dev/null || die "coarse: -t 4 != -t 1"
aln "$TMP/poscsmall.sam" -t 2 --batch-size 300 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/pos.fq"
[[ $(model_of "$TMP/poscsmall.sam") == "$MC" ]] || die "coarse: --batch-size 300 gives another estimate"
diff <(records "$TMP/posc1.sam") <(records "$TMP/poscsmall.sam") > /dev/null || die "coarse: --batch-size 300 records"
# shellcheck disable=SC2086
aln "$TMP/poscsmall_plain.sam" -t 2 --batch-size 300 $MC "$G" "$TMP/pos.fq"
diff <(records "$TMP/poscsmall.sam") <(records "$TMP/poscsmall_plain.sam") > /dev/null || die "coarse: --batch-size 300 plain"
pass "auto --damage-est-first 400: coarse first iteration, then $MC; records = the plain run (-t 1/4, --batch-size 300)"

# 4. Pairs (interleaved): each mate's C->T from its own 5' end, G->A flat.
aln "$TMP/pospairs.sam" -t 4 -p --damage auto --damage-est-min 1500 "$G" "$TMP/pospairs.fq"
cp "$TMP/stderr" "$TMP/pospairs.err"
# Pairs depend on their batch (the insert-size model): no reuse, every pair aligned again.
grep -q 're-aligning the [0-9]* buffered read units' "$TMP/pospairs.err" || die "auto pairs: reused"
MP=$(model_of "$TMP/pospairs.sam")
check_model "$MP" 0.30 0.35 0.01
# shellcheck disable=SC2086
aln "$TMP/pospairs_plain.sam" -t 2 -p $MP "$G" "$TMP/pospairs.fq"
diff <(records "$TMP/pospairs.sam") <(records "$TMP/pospairs_plain.sam") > /dev/null || die "auto: pairs records"
diff <(engine_stats "$TMP/pospairs.err") <(engine_stats "$TMP/stderr") > /dev/null || die "auto: pairs engine statistics"
pass "auto pairs: $MP, records = the plain run"

# 4b. Single reads and pairs in one input: the single reads' alignments are kept, the pairs (which
# depend on their batch) are aligned again; records and engine statistics = the plain run, also with
# -t 4 and --batch-size 300 (several batches, each with its own insert-size model).
aln "$TMP/mixed.sam.out" -t 1 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/mixed.sam"
cp "$TMP/stderr" "$TMP/mixed.err"
grep -q 'units = 4800 single + 0 merged + 1200 pairs' "$TMP/mixed.err" || die "mixed: input"
grep -q "keeping the alignments of the last iteration's [0-9]* unpaired read units" "$TMP/mixed.err" || die "mixed: no reuse"
MX=$(model_of "$TMP/mixed.sam.out")
# shellcheck disable=SC2086
aln "$TMP/mixed_plain.sam" -t 1 $MX "$G" "$TMP/mixed.sam"
diff <(records "$TMP/mixed.sam.out") <(records "$TMP/mixed_plain.sam") > /dev/null || die "mixed: records != $MX"
diff <(engine_stats "$TMP/mixed.err") <(engine_stats "$TMP/stderr") > /dev/null || die "mixed: engine statistics"
grep -q 'aligned 7200 reads: ' "$TMP/mixed.err" || die "mixed: engine read count"
aln "$TMP/mixed4.sam" -t 4 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/mixed.sam"
diff <(records "$TMP/mixed.sam.out") <(records "$TMP/mixed4.sam") > /dev/null || die "mixed: -t 4 != -t 1"
aln "$TMP/mixedsmall.sam" -t 2 --batch-size 300 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/mixed.sam"
cp "$TMP/stderr" "$TMP/mixedsmall.err"
[[ $(model_of "$TMP/mixedsmall.sam") == "$MX" ]] || die "mixed: --batch-size 300 gives another estimate"
# shellcheck disable=SC2086
aln "$TMP/mixedsmall_plain.sam" -t 2 --batch-size 300 $MX "$G" "$TMP/mixed.sam"
diff <(records "$TMP/mixedsmall.sam") <(records "$TMP/mixedsmall_plain.sam") > /dev/null || die "mixed: --batch-size 300 records"
diff <(engine_stats "$TMP/mixedsmall.err") <(engine_stats "$TMP/stderr") > /dev/null || die "mixed: --batch-size 300 statistics"
pass "auto, single reads + pairs: $MX; single reads kept, pairs aligned again; records and statistics = the plain run"

# 4c. The same with the unpaired reads marked merged (FF:i:3, as leeHom): their molecule lengths are
# samples of the pairs' model (DESIGN 7.1), and those of the kept merged reads reach it without
# aligning them again (Aligner::add_molecule_lengths): records = the plain run, also in batches.
awk -F'\t' 'BEGIN { OFS = "\t" } /^@/ || $2 != 4 { print; next } { print $0, "FF:i:3" }' "$TMP/mixed.sam" > "$TMP/mixedm.sam"
aln "$TMP/mixedm.sam.out" -t 1 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/mixedm.sam"
cp "$TMP/stderr" "$TMP/mixedm.err"
grep -q 'units = 0 single + 4800 merged + 1200 pairs' "$TMP/mixedm.err" || die "mixed merged: input"
grep -q "keeping the alignments of the last iteration's [0-9]* unpaired read units" "$TMP/mixedm.err" || die "mixed merged: no reuse"
grep -q 'molecule lengths: .* merged reads' "$TMP/mixedm.err" || die "mixed merged: no molecule-length model"
MM=$(model_of "$TMP/mixedm.sam.out")
# shellcheck disable=SC2086
aln "$TMP/mixedm_plain.sam" -t 1 $MM "$G" "$TMP/mixedm.sam"
diff <(records "$TMP/mixedm.sam.out") <(records "$TMP/mixedm_plain.sam") > /dev/null || die "mixed merged: records != $MM"
diff <(grep 'molecule lengths' "$TMP/mixedm.err") <(grep 'molecule lengths' "$TMP/stderr") > /dev/null ||
    die "mixed merged: molecule-length model != the plain run's"
aln "$TMP/mixedmsmall.sam" -t 2 --batch-size 300 --damage auto --damage-est-min 1500 --damage-est-first 400 "$G" "$TMP/mixedm.sam"
cp "$TMP/stderr" "$TMP/mixedmsmall.err"
MMS=$(model_of "$TMP/mixedmsmall.sam")
# shellcheck disable=SC2086
aln "$TMP/mixedmsmall_plain.sam" -t 2 --batch-size 300 $MMS "$G" "$TMP/mixedm.sam"
diff <(records "$TMP/mixedmsmall.sam") <(records "$TMP/mixedmsmall_plain.sam") > /dev/null || die "mixed merged: --batch-size 300 records"
pass "auto, merged reads + pairs: $MM; merged reads kept and their lengths pooled; records = the plain run"

# 5. Single-stranded library: C->T from both ends.
aln "$TMP/posss.sam" -t 4 --ss-library --damage auto --damage-est-min 1500 "$G" "$TMP/posss.fq"
grep -q -- '--damage auto: positional damage model (single-stranded library)' "$TMP/stderr" || die "ss log"
MS=$(model_of "$TMP/posss.sam")
check_model "$MS" 0.30 0.35 0.01
# shellcheck disable=SC2086
aln "$TMP/posss_plain.sam" -t 2 --ss-library $MS "$G" "$TMP/posss.fq"
diff <(records "$TMP/posss.sam") <(records "$TMP/posss_plain.sam") > /dev/null || die "auto: ss records"
pass "auto --ss-library: $MS, records = the plain run"

# 6. Too few informative reads: warning, the fixed default model, DS says so.
head -n 400 "$TMP/pos.fq" > "$TMP/posfew.fq"
aln "$TMP/posfew.sam" --damage auto --damage-est-min 500 "$G" "$TMP/posfew.fq"
grep -q 'warning: --damage auto: too few informative reads' "$TMP/stderr" || die "auto: fallback warning"
grep -q 'DS:--damage auto: fallback model --damage 0.3000 --damage-decay 0.1000 --damage-floor 0.1000' "$TMP/posfew.sam" ||
    die "auto: fallback DS"
if grep -q 'estimated by default' "$TMP/posfew.sam" "$TMP/stderr"; then die "auto: explicit --damage auto marked as the default"; fi
aln "$TMP/posfew_plain.sam" --damage 0.3 "$G" "$TMP/posfew.fq"
diff <(records "$TMP/posfew.sam") <(records "$TMP/posfew_plain.sam") > /dev/null || die "auto: fallback records"
# An input too small for a full iteration after the coarse one: no coarse iteration (the first one
# goes on as a full one at the default model), the fallback (the coarse estimate is never used).
head -n 2000 "$TMP/pos.fq" > "$TMP/posfew2.fq"
aln "$TMP/posfew2.sam" --damage auto --damage-est-min 1000 --damage-est-first 200 "$G" "$TMP/posfew2.fq"
if grep -q -- '(coarse)' "$TMP/stderr"; then die "auto: coarse iteration on an input too small for a full one"; fi
grep -q 'warning: --damage auto: too few informative reads' "$TMP/stderr" || die "auto: small-input fallback warning"
aln "$TMP/posfew2_plain.sam" --damage 0.3 "$G" "$TMP/posfew2.fq"
diff <(records "$TMP/posfew2.sam") <(records "$TMP/posfew2_plain.sam") > /dev/null || die "auto: small-input fallback records"
pass "auto: fallback to the fixed default model with a warning when too few informative reads (no coarse iteration then)"

# ---- --damage auto-const: the constant model --------------------------------------------------------

# 7. Single reads: convergence near the true rate, log, @PG DS; records = the plain constant run.
aln "$TMP/auto1.sam" -t 1 --damage auto-const --damage-est-min 500 "$G" "$TMP/reads.fq"
cp "$TMP/stderr" "$TMP/auto1.err"
grep -q 'DS:--damage auto-const: rate [0-9.]* (converged after [0-9]* iterations' "$TMP/auto1.sam" ||
    die "@PG DS of --damage auto-const"
grep -q -- '--damage auto-const iteration 1: aligned at --damage 0.3000:' "$TMP/auto1.err" || die "auto-const iteration log"
RATE=$(rate_of "$TMP/auto1.sam")
near "$RATE" 0.12 0.01 || die "estimate $RATE is not within 0.01 of the true rate 0.12"
aln "$TMP/plain.sam" -t 1 --damage "$RATE" --damage-decay 0 "$G" "$TMP/reads.fq"
diff <(records "$TMP/auto1.sam") <(records "$TMP/plain.sam") > /dev/null || die "auto-const records != --damage $RATE"
pass "--damage auto-const converges to $RATE (true rate 0.12); records = --damage $RATE --damage-decay 0"

# 8. Threads, small batches and standard input.
aln "$TMP/auto4.sam" -t 4 --damage auto-const --damage-est-min 500 "$G" "$TMP/reads.fq"
diff <(records "$TMP/auto1.sam") <(records "$TMP/auto4.sam") > /dev/null || die "-t 4 != -t 1"
[[ $(rate_of "$TMP/auto4.sam") == "$RATE" ]] || die "-t 4 rate"
aln "$TMP/stdin.sam" -t 3 --damage auto-const --damage-est-min 500 "$G" - < "$TMP/reads.fq"
diff <(records "$TMP/auto1.sam") <(records "$TMP/stdin.sam") > /dev/null || die "stdin != file"
aln "$TMP/small.sam" -t 2 --batch-size 300 --damage auto-const --damage-est-min 500 "$G" "$TMP/reads.fq"
RS=$(rate_of "$TMP/small.sam")
[[ "$RS" == "$RATE" ]] || die "--batch-size 300: rate $RS != $RATE (the estimate must not depend on the batch size)"
aln "$TMP/small_plain.sam" -t 2 --batch-size 300 --damage "$RS" --damage-decay 0 "$G" "$TMP/reads.fq"
diff <(records "$TMP/small.sam") <(records "$TMP/small_plain.sam") > /dev/null || die "--batch-size 300 records"
pass "auto-const: -t 1 = -t 4 = standard input; --batch-size 300: same rate, = --damage $RS"

# 9. Interleaved pairs: both mates count; same records as the plain run with the estimate.
aln "$TMP/pairs.sam" -t 4 -p --damage auto-const --damage-est-min 500 "$G" "$TMP/pairs.fq"
RP=$(rate_of "$TMP/pairs.sam")
near "$RP" 0.12 0.015 || die "pairs: estimate $RP is not within 0.015 of 0.12"
aln "$TMP/pairs_plain.sam" -t 2 -p --damage "$RP" --damage-decay 0 "$G" "$TMP/pairs.fq"
diff <(records "$TMP/pairs.sam") <(records "$TMP/pairs_plain.sam") > /dev/null || die "pairs records"
[[ $(grep -vc '^@' "$TMP/pairs.sam") -eq 3000 ]] || die "pairs: record count"
pass "auto-const pairs: estimate $RP, records = --damage $RP --damage-decay 0"

# 10. Too few informative reads: warning, the provisional rate (0.3), DS says so.
head -n 400 "$TMP/reads.fq" > "$TMP/few.fq"
aln "$TMP/few.sam" --damage auto-const --damage-est-min 500 "$G" "$TMP/few.fq"
grep -q 'warning: --damage auto-const: too few informative reads' "$TMP/stderr" || die "fallback warning"
grep -q 'DS:--damage auto-const: fallback rate 0.3000' "$TMP/few.sam" || die "fallback DS"
aln "$TMP/few_plain.sam" --damage 0.3 --damage-decay 0 "$G" "$TMP/few.fq"
diff <(records "$TMP/few.sam") <(records "$TMP/few_plain.sam") > /dev/null || die "fallback records"
# A small input that has enough reads converges on repeated passes over it.
aln "$TMP/few2.sam" --damage auto-const --damage-est-min 50 "$G" "$TMP/few.fq"
grep -q 'DS:--damage auto-const: rate [0-9.]* (converged' "$TMP/few2.sam" || die "small input convergence"
pass "auto-const: fallback with a warning when too few informative reads; small inputs converge over repeated passes"

# 11. Option errors and warnings.
expect_failure 'cannot be combined with --bwa-compat' "$BREWERY" aln --damage auto --bwa-compat "$G" "$TMP/few.fq"
expect_failure 'cannot be combined with --bwa-compat' "$BREWERY" aln --damage auto-const --bwa-compat "$G" "$TMP/few.fq"
expect_failure 'estimates --damage-decay and --damage-floor' "$BREWERY" aln --damage auto --damage-decay 0.1 "$G" "$TMP/few.fq"
expect_failure 'estimates --damage-decay and --damage-floor' "$BREWERY" aln --damage auto --damage-floor 0.01 "$G" "$TMP/few.fq"
expect_failure 'cannot be combined with --damage-decay > 0' "$BREWERY" aln --damage auto-const --damage-decay 0.1 "$G" "$TMP/few.fq"
expect_failure 'must be in \[0.0001, 1\)' "$BREWERY" aln --damage auto --damage-tol 0 "$G" "$TMP/few.fq"
expect_failure 'expected a or ab' "$BREWERY" aln --damage auto --damage-est-rule b "$G" "$TMP/few.fq"
expect_failure "must be a number in \[0, 1\), 'auto' or 'auto-const'" "$BREWERY" aln --damage automatic "$G" "$TMP/few.fq"
aln "$TMP/tol.sam" --damage-tol 0.02 --damage 0.2 "$G" "$TMP/few.fq"
grep -q 'warning: --damage-tol ignored: they apply to --damage auto / auto-const only (a fixed damage model' "$TMP/stderr" ||
    die "ignored-option warning"
aln "$TMP/dec0.sam" --damage auto-const --damage-decay 0 --damage-est-rule a --damage-est-mapq 30 --damage-tol 0.005 \
    --damage-est-min 50 --damage-est-max 200 "$G" "$TMP/few.fq"
grep -q 'informative reads (MAPQ >= 30, rule (a) only)' "$TMP/stderr" || die "--damage-est-* options in the log"
pass "errors: --bwa-compat, --damage-decay/--damage-floor with auto, --damage-decay > 0 with auto-const, bad values"

# ---- the estimate as the default ---------------------------------------------------------------------------

DEFAULT_NOTE='estimated by default (no --damage, --damage-decay or --damage-floor given)'
# 12a. No damage-model option: the estimate of --damage auto, same records (file and standard input),
# marked as the default in the start line, the result line and @PG DS (whose "--damage auto: " prefix
# the parsers read: model_of).
aln "$TMP/def1.sam" -t 1 --damage-est-min 1500 "$G" "$TMP/pos.fq"
cp "$TMP/stderr" "$TMP/def1.err"
[[ $(model_of "$TMP/def1.sam") == "$MODEL" ]] || die "default: estimate $(model_of "$TMP/def1.sam") != $MODEL"
diff <(records "$TMP/pos1.sam") <(records "$TMP/def1.sam") > /dev/null || die "default records != --damage auto records"
grep -q "DS:--damage auto: --damage [0-9.]* --damage-decay [0-9.]* --damage-floor [0-9.]* (converged after .*); $DEFAULT_NOTE" \
    "$TMP/def1.sam" || die "default: @PG DS"
grep -q -- "--damage auto: positional damage model (double-stranded library), provisional .* per iteration; $DEFAULT_NOTE" \
    "$TMP/def1.err" || die "default: start log"
grep -q -- "--damage auto: --damage .*; $DEFAULT_NOTE; [0-9]* read units aligned" "$TMP/def1.err" || die "default: result log"
if grep -q 'warning' "$TMP/def1.err"; then die "default: unexpected warning"; fi
grep -q 'DS:--damage auto: ' "$TMP/pos1.sam" && ! grep -q "$DEFAULT_NOTE" "$TMP/pos1.sam" "$TMP/pos1.err" ||
    die "explicit --damage auto marked as the default"
aln "$TMP/defin.sam" -t 3 --damage-est-min 1500 "$G" - < "$TMP/pos.fq"
diff <(records "$TMP/pos1.sam") <(records "$TMP/defin.sam") > /dev/null || die "default: stdin records"
pass "default = --damage auto ($MODEL; file and standard input), marked as the default in the log and @PG DS"

# 12b. The default with --ss-library, interleaved pairs and the presets: as --damage auto.
aln "$TMP/defss.sam" -t 4 --ss-library --damage-est-min 1500 "$G" "$TMP/posss.fq"
[[ $(model_of "$TMP/defss.sam") == "$MS" ]] || die "default --ss-library: estimate"
grep -q -- '--damage auto: positional damage model (single-stranded library)' "$TMP/stderr" || die "default: ss log"
diff <(records "$TMP/posss.sam") <(records "$TMP/defss.sam") > /dev/null || die "default --ss-library: records"
aln "$TMP/defpairs.sam" -t 4 -p --damage-est-min 1500 "$G" "$TMP/pospairs.fq"
[[ $(model_of "$TMP/defpairs.sam") == "$MP" ]] || die "default pairs: estimate"
diff <(records "$TMP/pospairs.sam") <(records "$TMP/defpairs.sam") > /dev/null || die "default pairs: records"
for preset in --adna --sensitive --bwa-defaults; do
    aln "$TMP/defpreset.sam" -t 2 "$preset" --damage-est-min 1500 "$G" "$TMP/pos.fq"
    grep -q "DS:--damage auto: .*; $DEFAULT_NOTE" "$TMP/defpreset.sam" || die "default $preset: no estimate"
    aln "$TMP/autopreset.sam" -t 2 "$preset" --damage auto --damage-est-min 1500 "$G" "$TMP/pos.fq"
    diff <(records "$TMP/defpreset.sam") <(records "$TMP/autopreset.sam") > /dev/null || die "default $preset != --damage auto"
done
pass "default with --ss-library ($MS), interleaved pairs ($MP), --adna / --sensitive / --bwa-defaults: = --damage auto"

# 12c. Too few informative reads under the default: the same message as info (no warning), the records of
# the fixed default model, DS says so.
aln "$TMP/deffew.sam" --damage-est-min 500 "$G" "$TMP/posfew.fq"
grep -q -- '--damage auto: too few informative reads (.*) in [0-9]* read units; using the provisional --damage 0.3000' "$TMP/stderr" ||
    die "default: fallback message"
if grep -q 'warning' "$TMP/stderr"; then die "default: fallback logged as a warning"; fi
grep -q "DS:--damage auto: fallback model --damage 0.3000 --damage-decay 0.1000 --damage-floor 0.1000 .*; $DEFAULT_NOTE" \
    "$TMP/deffew.sam" || die "default: fallback DS"
diff <(records "$TMP/deffew.sam") <(records "$TMP/posfew_plain.sam") > /dev/null || die "default: fallback records"
# The same with the default --damage-est-min on the small rCRS-sized input of other tests.
aln "$TMP/deffew2.sam" "$G" "$TMP/few.fq"
if grep -q 'warning' "$TMP/stderr"; then die "default: small input warns"; fi
aln "$TMP/deffew2_plain.sam" --damage 0.3 "$G" "$TMP/few.fq"
diff <(records "$TMP/deffew2.sam") <(records "$TMP/deffew2_plain.sam") > /dev/null || die "default: small input records"
pass "default: too few informative reads logged as info (no warning), records = --damage 0.3"

# 12d. A fixed model when --damage FLOAT, --damage-decay or --damage-floor is given (no estimate, no DS,
# the model logged); none with --bwa-compat, silently; the --damage-est-* options are then ignored with
# a warning.
for fixed in "--damage 0.3" "--damage-floor 0.01" "--damage-decay 0" "--damage-decay 0.2 --damage-floor 0.02"; do
    # shellcheck disable=SC2086
    aln "$TMP/fixed.sam" $fixed "$G" "$TMP/posfew.fq"
    if grep -q -- '--damage auto' "$TMP/stderr" || grep -q 'DS:' "$TMP/fixed.sam"; then die "$fixed: estimated"; fi
    grep -q 'fixed damage model: --damage 0.3 ' "$TMP/stderr" || die "$fixed: fixed model log"
    if grep -q 'warning' "$TMP/stderr"; then die "$fixed: unexpected warning"; fi
done
grep -q 'fixed damage model: --damage 0.3 --damage-decay 0.2 --damage-floor 0.02$' "$TMP/stderr" || die "fixed model log values"
aln "$TMP/fixed1.sam" --damage-floor 0.01 "$G" "$TMP/pos.fq"
aln "$TMP/fixed2.sam" --damage 0.3 --damage-decay 0.1 --damage-floor 0.01 "$G" "$TMP/pos.fq"
diff <(records "$TMP/fixed1.sam") <(records "$TMP/fixed2.sam") > /dev/null || die "--damage-floor 0.01 != the fixed default with it"
aln "$TMP/compat.sam" --bwa-compat "$G" "$TMP/posfew.fq"
if grep -Eq -- '--damage auto|fixed damage model|warning' "$TMP/stderr" || grep -q 'DS:' "$TMP/compat.sam"; then
    die "--bwa-compat: estimate, model or warning"
fi
aln "$TMP/compat.sam" --bwa-compat --damage-est-min 500 "$G" "$TMP/posfew.fq"
grep -q 'warning: --damage-est-min ignored: .*(--bwa-compat has no damage model)' "$TMP/stderr" || die "--bwa-compat: ignored warning"
aln "$TMP/fixed.sam" --damage-decay 0 --damage-tol 0.02 "$G" "$TMP/posfew.fq"
grep -q 'warning: --damage-tol ignored: .*(a fixed damage model is used' "$TMP/stderr" || die "fixed: ignored warning"
pass "fixed model with --damage FLOAT / --damage-decay / --damage-floor; no estimate with --bwa-compat; ignored-option warnings"

finish

#!/usr/bin/env bash
# End-to-end alignment on rCRS: `brewery index` on tests/data/rCRS.fa, then `brewery aln` with bwa's
# aDNA options on rcrs_reads.fq.gz (160 reads: simulated endogenous, NuMT and bacterial reads plus
# synthetic indel, read-N and reference-N reads; tools/validate/make_e2e_fixture.py). Expected results:
#   rcrs_reads.oracle_default.tsv.gz (the fixed default positional model), rcrs_reads.oracle_constant.tsv.gz
#   (--damage-decay 0), rcrs_reads.oracle_compat.tsv.gz                  the exact oracle (tools/oracle)
#   rcrs_reads.bwa.sam.gz                                                bwa 0.7.17 aln + samse
# and on 122 pairs (rcrs_pairs_r1/r2.fq.gz: proper, mate-rescued, discordant and singleton pairs;
# tools/validate/make_pe_fixture.py) against rcrs_pairs.bwa.sam.gz, bwa 0.7.17 aln + sampe.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

ORACLE_COMPARE=$DATA/../../tools/oracle/compare.py
[[ -f $ORACLE_COMPARE ]] || { echo "skip: $ORACLE_COMPARE not found"; exit 77; }
READS=$DATA/rcrs_reads.fq.gz
OPTS=(-n 0.01 -o 2 -l 16500)
IDX=$TMP/rcrs
"$BREWERY" index -v 1 -p "$IDX" "$DATA/rCRS.fa" || die "brewery index rCRS.fa"

# oracle_check TSV SAM: every read at an oracle best locus with the oracle's score, X0, X1, MAPQ.
oracle_check() {
    "$PYTHON" -I "$ORACLE_COMPARE" --strict "$1" "$2" > "$TMP/oracle_cmp.txt" 2>&1 \
        || { cat "$TMP/oracle_cmp.txt" >&2; die "oracle comparison: $2"; }
}

# 1. Default (damage-aware) mode against the oracle. The default estimates the damage model
#    (--damage auto); these 160 reads are far too few, so it keeps the fixed default model
#    (--damage 0.3 --damage-decay 0.1 --damage-floor 0.1), the oracle's, and says so as info.
aln "$TMP/default.sam" "${OPTS[@]}" "$IDX" "$READS"
grep -q 'DS:--damage auto: fallback model --damage 0.3000 --damage-decay 0.1000 --damage-floor 0.1000' "$TMP/default.sam" ||
    die "default: not the fallback of the estimate"
if grep -q 'warning' "$TMP/stderr"; then cat "$TMP/stderr" >&2; die "default: warning on a small input"; fi
oracle_check "$DATA/rcrs_reads.oracle_default.tsv.gz" "$TMP/default.sam"
aln "$TMP/fixed.sam" --damage 0.3 "${OPTS[@]}" "$IDX" "$READS"
oracle_check "$DATA/rcrs_reads.oracle_default.tsv.gz" "$TMP/fixed.sam"
compare same-records "$TMP/default.sam" "$TMP/fixed.sam"
pass "default mode and the fixed default model (--damage 0.3) = oracle (placement, score, X0, X1, MAPQ)"
aln "$TMP/constant.sam" --damage-decay 0 "${OPTS[@]}" "$IDX" "$READS"
oracle_check "$DATA/rcrs_reads.oracle_constant.tsv.gz" "$TMP/constant.sam"
pass "constant damage model (--damage-decay 0) = oracle"

# 1b. The seed search (the default) and the backtracking search give the same records, at the
#     default budget, at k_RY = D and with --bwa-compat.
for extra in "" "--ry-err 0.02" "--bwa-compat"; do
    # shellcheck disable=SC2086
    aln "$TMP/seed.sam" --search scheme $extra "${OPTS[@]}" "$IDX" "$READS"
    # shellcheck disable=SC2086
    aln "$TMP/backtrack.sam" --search backtrack $extra "${OPTS[@]}" "$IDX" "$READS"
    compare same-records "$TMP/seed.sam" "$TMP/backtrack.sam"
done
pass "--search scheme = --search backtrack (default, --ry-err 0.02, --bwa-compat)"

# 2. --bwa-compat against the oracle and against bwa's own records.
aln "$TMP/compat.sam" --bwa-compat "${OPTS[@]}" "$IDX" "$READS"
oracle_check "$DATA/rcrs_reads.oracle_compat.tsv.gz" "$TMP/compat.sam"
compare bwa-fields "$DATA/rcrs_reads.bwa.sam.gz" "$TMP/compat.sam"
pass "--bwa-compat = oracle and = bwa aln + samse (POS, strand, MAPQ, CIGAR, XT NM XN X0 X1 XM XO XG MD)"

# 3. Superset: with the full RY budget (--ry-err 0.02: k_RY = D) every read bwa maps is mapped, plus
#    damage rescues; the default budget drops the few reads with more RY differences than k_RY
#    (6 here: N-rich and gapped synthetic reads, one with 3 transversions; the oracle check above
#    shows they are beyond the budget, not missed).
aln "$TMP/ry_full.sam" --ry-err 0.02 "${OPTS[@]}" "$IDX" "$READS"
compare superset "$DATA/rcrs_reads.bwa.sam.gz" "$TMP/ry_full.sam" --min-extra 40
compare superset "$DATA/rcrs_reads.bwa.sam.gz" "$TMP/default.sam" --min-extra 30 --max-lost 6
pass "--ry-err 0.02 maps every read bwa maps, and 40+ more; the default all but 6, and 30+ more (fewer bacterial false positives)"

# 4. Threads and batches do not change the output, and an unaligned SAM of the same reads (headerless,
#    SEQ/QUAL restored to sequencing orientation) gives the same records as the FASTQ.
aln "$TMP/threads.sam" -t 3 --batch-size 7 "${OPTS[@]}" "$IDX" "$READS"
compare same-records "$TMP/default.sam" "$TMP/threads.sam"
"$PYTHON" -I - "$TMP/default.sam" > "$TMP/unaligned.sam" <<'EOF'
import sys
comp = str.maketrans("ACGTN", "TGCAN")
for line in open(sys.argv[1]):
    if line.startswith("@"):
        continue
    f = line.rstrip("\n").split("\t")
    seq, qual = f[9], f[10]
    if int(f[1]) & 16:
        seq, qual = seq.translate(comp)[::-1], qual[::-1]
    print("\t".join([f[0], "4", "*", "0", "0", "*", "*", "0", "0", seq, qual]))
EOF
aln "$TMP/from_sam.sam" "${OPTS[@]}" "$IDX" "$TMP/unaligned.sam"
compare same-records "$TMP/default.sam" "$TMP/from_sam.sam" --core
pass "-t 3 --batch-size 7 and unaligned SAM input give the same records"

# 5. Pairs: --bwa-compat reproduces bwa sampe record by record (insert size, pairing, pair MAPQ,
#    SW mate rescue, mate fields, SM/AM, unmapped mates placed at their mate); default mode maps
#    every mate bwa maps; threads and interleaved input do not change the records.
PAIRS=("$DATA/rcrs_pairs_r1.fq.gz" "$DATA/rcrs_pairs_r2.fq.gz")
aln "$TMP/pairs_compat.sam" --bwa-compat "${OPTS[@]}" "$IDX" "${PAIRS[@]}"
compare bwa-pairs "$DATA/rcrs_pairs.bwa.sam.gz" "$TMP/pairs_compat.sam"
pass "pairs: --bwa-compat = bwa aln + sampe (FLAG, POS, MAPQ, CIGAR, mate fields, TLEN, XT SM AM X0 X1 NM MD XA)"
aln "$TMP/pairs_default.sam" "${OPTS[@]}" "$IDX" "${PAIRS[@]}"
aln "$TMP/pairs_ry_full.sam" --ry-err 0.02 "${OPTS[@]}" "$IDX" "${PAIRS[@]}"
compare superset "$DATA/rcrs_pairs.bwa.sam.gz" "$TMP/pairs_ry_full.sam"
compare superset "$DATA/rcrs_pairs.bwa.sam.gz" "$TMP/pairs_default.sam" --max-lost 2
aln "$TMP/pairs_t3.sam" -t 3 "${OPTS[@]}" "$IDX" "${PAIRS[@]}"
compare same-records "$TMP/pairs_default.sam" "$TMP/pairs_t3.sam"
"$PYTHON" -I - "${PAIRS[@]}" > "$TMP/interleaved.fq" <<'EOF'
import gzip, sys
a, b = (gzip.open(p, "rt") for p in sys.argv[1:3])
while True:
    r1, r2 = [a.readline() for _ in range(4)], [b.readline() for _ in range(4)]
    if not r1[0]:
        break
    sys.stdout.write("".join(r1 + r2))
EOF
aln "$TMP/pairs_interleaved.sam" -p "${OPTS[@]}" "$IDX" "$TMP/interleaved.fq"
compare same-records "$TMP/pairs_default.sam" "$TMP/pairs_interleaved.sam"
aln "$TMP/pairs_backtrack.sam" --search backtrack "${OPTS[@]}" "$IDX" "${PAIRS[@]}"
compare same-records "$TMP/pairs_default.sam" "$TMP/pairs_backtrack.sam"
pass "pairs: --ry-err 0.02 maps every mate bwa maps, the default all but 2; -t 3, interleaved FASTQ and --search backtrack give the same records"

finish

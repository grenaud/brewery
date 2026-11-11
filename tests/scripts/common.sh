# Sourced by the test_*.sh scripts. Arguments (passed by CTest):
#   $1 brewery binary   $2 tests/data directory   $3 python3   $4 compare_sam.py
set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "usage: $0 <brewery> <data-dir> <python3> <compare_sam.py>" >&2
    exit 2
fi
BREWERY=$1
DATA=$2
PYTHON=$3
COMPARE=$4
REF_FASTA=$DATA/tiny_ref.fa
REF_SQ="contig1:300,contig2:150"

TMP=$(mktemp -d "${TMPDIR:-/tmp}/brewery_cli_test.XXXXXX")
cleanup() {
    # Reap background writers (named-pipe tests) before deleting their files.
    local pids
    pids=$(jobs -p)
    if [[ -n "$pids" ]]; then
        kill $pids 2>/dev/null || true
        wait $pids 2>/dev/null || true
    fi
    rm -rf "$TMP"
}
trap cleanup EXIT

N_CHECKS=0

pass() {
    N_CHECKS=$((N_CHECKS + 1))
    echo "ok   $*"
}

die() {
    echo "FAIL $*" >&2
    exit 1
}

compare() {
    "$PYTHON" -I "$COMPARE" "$@" > /dev/null || die "compare_sam.py $*"
}

# aln OUT ARGS...: runs `brewery aln ARGS` with stdout to OUT; dies with its stderr on failure.
aln() {
    local out=$1
    shift
    if ! "$BREWERY" aln "$@" > "$out" 2> "$TMP/stderr"; then
        cat "$TMP/stderr" >&2
        die "brewery aln $*"
    fi
}

# expect_failure PATTERN CMD...: CMD must exit with status 1 and print PATTERN (grep -E) on stderr.
expect_failure() {
    local pattern=$1
    shift
    local status=0
    "$@" > "$TMP/fail.out" 2> "$TMP/fail.err" || status=$?
    [[ $status -eq 1 ]] || { cat "$TMP/fail.err" >&2; die "expected exit status 1, got $status: $*"; }
    grep -Eq -- "$pattern" "$TMP/fail.err" || { cat "$TMP/fail.err" >&2; die "stderr lacks /$pattern/: $*"; }
}

finish() {
    echo "$N_CHECKS checks passed"
}

# Every script aligns against the index of tiny_ref.fa, built once into $TMP.
REF=$TMP/tiny_ref
"$BREWERY" index -v 1 -p "$REF" "$REF_FASTA" 2> "$TMP/index.err" || { cat "$TMP/index.err" >&2; die "brewery index $REF_FASTA"; }

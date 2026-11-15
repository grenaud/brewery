#!/usr/bin/env bash
# Validation of the single-end engine on the rCRS gargammel simulations (docs/STATUS.md):
#   (a) BreWeRY vs the exact oracle, damage-aware mode (DAMAGE_MODEL) and --bwa-compat
#       (tools/oracle/compare.py --strict)
#   (b) BreWeRY --bwa-compat vs bwa aln + samse (pair_compare.py compat)
#   (c) superset: every read bwa maps, BreWeRY's damage-aware mode maps; reads only BreWeRY maps,
#       scored against the gargammel truth (bench/eval_gargammel.py, pair_compare.py superset)
# All runs use bwa's aDNA parameters -n 0.01 -o 2 -l 16500 on the merged reads. The damage-aware
# runs are called "default" in the file names (a_default.txt, brewery.sam) and in summary.tsv, as
# opposed to --bwa-compat; their damage model is DAMAGE_MODEL, given to BreWeRY and to the oracle alike.
# Why it is explicit: since 8fee691 `brewery aln` estimates the damage model from the input by
# default (--damage auto), which the oracle cannot do, and the oracle's own default is the constant
# model (--damage-decay 0, floor 0.01), not BreWeRY's fixed default model; an implicit model on
# either side would compare two different models.
#
#   tools/validate/run_engine_validation.sh [OUT]          [OUT = work/validate]
# Environment:
#   DATASETS     "name:N ..." (N = number of reads from the start of merged.fq.gz, 0 = all)
#   THREADS      threads for every tool [4]
#   BREWERY_BIN  [build/brewery]
#   ALN_EXTRA    extra options for every `brewery aln` run, e.g. "--hi-rows 1024" [none]
#   RY_OPTS      RY budget options for BreWeRY and the oracle alike, e.g. "--ry-maxdiff 1" [none:
#                the defaults]; the oracle answers are cached per RY_OPTS (oracle<tag>.tsv), and
#                reads bwa maps beyond the RY budget (the oracle leaves them unmapped) do not fail (c)
#   DAMAGE_MODEL fixed damage model of the damage-aware runs, BreWeRY and oracle alike
#                [--damage 0.3 --damage-decay 0.1 --damage-floor 0.1: BreWeRY's fixed default model,
#                `--damage 0.3`]; "--damage 0.3 --damage-decay 0" is the constant model, the default
#                until 2026-11-11, with which the tables of docs/STATUS.md section 2 were made.
#                --damage auto / auto-const are refused (the oracle has no estimate).
# bwa and oracle outputs are cached in OUT/<dataset>/ (delete them to recompute); BreWeRY is
# always re-run. Per-dataset reports: a_default.txt, a_compat.txt, b_compat.txt, c_superset.txt;
# the overview is OUT/summary.tsv. Exit status 1 if any check found an unexplained discrepancy.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
OUT=$(realpath -m "${1:-$ROOT/work/validate}")
BIN=${BREWERY_BIN:-$ROOT/build/brewery}
ORACLE=$ROOT/tools/oracle/oracle
COMPARE=$ROOT/tools/oracle/compare.py
PAIR=$ROOT/tools/validate/pair_compare.py
EVAL=$ROOT/bench/eval_gargammel.py
REF=$ROOT/data/ref/rCRS/rCRS.fa
SIM=$ROOT/data/sim/rcrs
THREADS=${THREADS:-4}
OPTS=(-n 0.01 -o 2 -l 16500)
read -r -a EXTRA <<< "${ALN_EXTRA:-}"
read -r -a RY <<< "${RY_OPTS:-}"
read -r -a DMG <<< "${DAMAGE_MODEL:-"--damage 0.3 --damage-decay 0.1 --damage-floor 0.1"}"
TAG=${RY_OPTS:+_$(printf %s "$RY_OPTS" | tr -c 'A-Za-z0-9.' '_')}
DATASETS=${DATASETS:-"perfect_vi_none:0 perfect_vi_single:0 perfect_vi_dmid:0 perfect_vi_dhigh:0 perfect_vi_extreme:0 perfect_vi_ssextreme:0 vi_none:0 vi_dhigh:0 vi_extreme:0 vi_ssextreme:0"}

[[ -x $BIN ]] || { echo "no brewery binary at $BIN" >&2; exit 2; }
[[ ${DMG[*]} != *auto* ]] || { echo "DAMAGE_MODEL='${DMG[*]}': the oracle needs a fixed model (no auto)" >&2; exit 2; }
echo "damage-aware runs (BreWeRY and oracle): ${DMG[*]}" >&2
[[ -x $ORACLE ]] || make -C "$ROOT/tools/oracle" > /dev/null
mkdir -p "$OUT/index"
IDX=$OUT/index/rCRS
"$BIN" index -v 1 -p "$IDX" "$REF"
# bwa needs its own index next to the FASTA (data/ref/rCRS has one); the .pac/.ann/.amb are identical.
[[ -s $REF.bwt ]] || bwa index "$REF" 2> /dev/null

secs() { /usr/bin/time -f "%e %U %M" -o "$1" "${@:2}"; }
# oracle_cached OUT ARGS... REF READS: runs the oracle unless OUT holds its answers with the same
# #params line (a cache made with other defaults, e.g. another default RY budget, is recomputed).
oracle_cached() {
    local out=$1; shift
    local n=$#
    local want
    want=$("$ORACLE" "${@:1:n-1}" /dev/null | grep '^#params')
    [[ -s $out && $(grep -m1 '^#params' "$out") == "$want" ]] || "$ORACLE" "$@" > "$out"
}

status=0
printf "dataset\treads\tbrewery_mapped\tcompat_mapped\tbwa_mapped\ta_default\ta_compat\tb_compat\tc_superset\tbrewery_only_mt_correct\tbrewery_only_mt_wrong\tbrewery_only_decoys\tbrewery_s\tcompat_s\tbwa_s\tbrewery_cpu\tcompat_cpu\tbwa_cpu\n" > "$OUT/summary.tsv"
for item in $DATASETS; do
    d=${item%%:*}
    n=${item##*:}
    w=$OUT/$d
    mkdir -p "$w"
    if [[ ! -s $w/reads.fq ]]; then
        if [[ $n -eq 0 ]]; then zcat "$SIM/$d/merged.fq.gz" > "$w/reads.fq"
        else zcat "$SIM/$d/merged.fq.gz" | awk -v n=$((4 * n)) 'NR <= n' > "$w/reads.fq"; fi  # no SIGPIPE under pipefail
    fi
    nreads=$(($(wc -l < "$w/reads.fq") / 4))
    echo "== $d: $nreads reads" >&2

    if [[ ! -s $w/bwa.sam ]]; then
        secs "$w/bwa.time" bash -c "bwa aln -t $THREADS ${OPTS[*]} '$REF' '$w/reads.fq' > '$w/bwa.sai' 2> '$w/bwa.log' &&
            bwa samse '$REF' '$w/bwa.sai' '$w/reads.fq' > '$w/bwa.sam' 2>> '$w/bwa.log'"
    fi
    ora=$w/oracle$TAG.tsv ora_c=$w/oracle_compat$TAG.tsv ora_bwa=$w/oracle_compat_bwa.tsv
    oracle_cached "$ora" "${OPTS[@]}" "${RY[@]}" "${DMG[@]}" --window --junctions -t "$THREADS" "$REF" "$w/reads.fq"
    oracle_cached "$ora_c" --bwa-compat "${OPTS[@]}" "${RY[@]}" --window --junctions -t "$THREADS" "$REF" "$w/reads.fq"
    # bwa's own answers: compat mode without an RY budget (b)
    oracle_cached "$ora_bwa" --bwa-compat --ry-err 0.02 "${OPTS[@]}" --window --junctions -t "$THREADS" "$REF" "$w/reads.fq"

    # the model last, so that ALN_EXTRA cannot change it on BreWeRY's side only
    secs "$w/brewery.time" "$BIN" aln -v 2 -t "$THREADS" "${OPTS[@]}" "${RY[@]}" "${EXTRA[@]}" "${DMG[@]}" "$IDX" "$w/reads.fq" > "$w/brewery.sam"
    secs "$w/compat.time" "$BIN" aln -v 2 -t "$THREADS" --bwa-compat "${OPTS[@]}" "${RY[@]}" "${EXTRA[@]}" "$IDX" "$w/reads.fq" > "$w/compat.sam"

    ra=0 rc=0 rb=0 rs=0
    python3 -I "$COMPARE" --strict --list "$w/a_default.list" "$ora" "$w/brewery.sam" > "$w/a_default.txt" || ra=$?
    python3 -I "$COMPARE" --strict --list "$w/a_compat.list" "$ora_c" "$w/compat.sam" > "$w/a_compat.txt" || rc=$?
    python3 -I "$COMPARE" --list "$w/bwa_vs_oracle.list" "$ora_bwa" "$w/bwa.sam" > "$w/bwa_vs_oracle.txt"
    # (b) compares with bwa only when compat mode has no RY budget (the default: --bwa-compat
    # keeps k_RY = D unless RY_OPTS sets one)
    if [[ -z ${RY_OPTS:-} ]]; then
        python3 -I "$PAIR" compat --oracle "$ora_bwa" --list "$w/b_compat.list" "$w/bwa.sam" "$w/compat.sam" \
            > "$w/b_compat.txt" || rb=$?
    else
        echo "skipped: RY_OPTS='$RY_OPTS' gives --bwa-compat an RY budget" > "$w/b_compat.txt"
    fi
    for x in bwa brewery; do
        python3 -I "$EVAL" --truth "$SIM/$d/truth.tsv.gz" --dataset "$d" --aligner "$x" \
            --per-read "$w/$x.per_read.tsv" "$w/$x.sam" > "$w/$x.eval.txt"
    done
    python3 -I "$PAIR" superset --oracle "$ora" --list "$w/c_superset.list" "$w/bwa.per_read.tsv" "$w/brewery.per_read.tsv" \
        > "$w/c_superset.txt" || rs=$?

    word() { [[ $1 -eq 0 ]] && echo ok || echo FAIL; }
    mapped() { awk '!/^@/ && !and($2, 2308)' "$1" | wc -l; }
    only_mt_c=$(awk -F'\t' '$1=="brewery_only" && $3 ~ /^mt correct/' "$w/c_superset.list" | wc -l)
    only_mt_w=$(awk -F'\t' '$1=="brewery_only" && $3 ~ /^mt wrong/' "$w/c_superset.list" | wc -l)
    only_decoy=$(awk -F'\t' '$1=="brewery_only" && $3 !~ /^mt /' "$w/c_superset.list" | wc -l)
    field() { [[ -s $1 ]] && cut -d' ' -f"$2" "$1" || echo NA; }
    printf "%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n" "$d" "$nreads" \
        "$(mapped "$w/brewery.sam")" "$(mapped "$w/compat.sam")" "$(mapped "$w/bwa.sam")" \
        "$(word $ra)" "$(word $rc)" "$(word $rb)" "$(word $rs)" "$only_mt_c" "$only_mt_w" "$only_decoy" \
        "$(field "$w/brewery.time" 1)" "$(field "$w/compat.time" 1)" "$(field "$w/bwa.time" 1)" \
        "$(field "$w/brewery.time" 2)" "$(field "$w/compat.time" 2)" "$(field "$w/bwa.time" 2)" >> "$OUT/summary.tsv"
    [[ $ra -eq 0 && $rc -eq 0 && $rb -eq 0 && $rs -eq 0 ]] || status=1
done
column -t -s $'\t' "$OUT/summary.tsv" >&2
exit $status

#!/usr/bin/env bash
# Oracle equality of the positional damage model (DESIGN §5.6) on the rCRS simulations:
# BreWeRY `aln --damage-decay ...` against `tools/oracle/oracle` with the same model
# (tools/oracle/compare.py --strict), on
#   * the merged reads of every DATASETS entry (read type "both"; --ss-library on *ssextreme sets),
#   * the mates of LONE_SETS given alone (each mate becomes a lone mate in BreWeRY: mate 1 / mate 2
#     profiles; the oracle runs with --read-type mate1 / mate2),
# for every model in MODELS.
# Every model is a fixed one, given to both tools on top of the same base, BreWeRY's fixed default
# model (--damage 0.3 --damage-decay 0.1 --damage-floor 0.1), so that a value a model leaves out is
# the same on both sides: the two programs have different defaults (BreWeRY since 8fee691 estimates the
# model from the input, its fixed model has floor 0.1 since 2026-11-11; the oracle's default is the
# constant model with floor 0.01). --damage auto / auto-const are refused (the oracle has no estimate).
#
#   tools/validate/run_positional_validation.sh [OUT]          [OUT = work/posdmg/validate]
# Environment:
#   DATASETS     merged-read sets (work/validate/<set>/reads.fq, else data/sim/rcrs/<set>/merged.fq.gz)
#   LONE_SETS    sets whose pairs (data/sim/rcrs/<set>/reads.bam) are aligned as lone mates
#   MODELS       ";"-separated option strings [three models: the fixed default model, then the two
#                models of the first validation (2026-11-11) with their floor written out]
#   THREADS [8], BREWERY_BIN [build/brewery]
# Output: OUT/summary.tsv (one line per set, model and read type); SAM files are deleted after the
# comparison (the reports OUT/<model>/<set>.<type>.txt and .list stay). Exit 1 on any discrepancy.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
OUT=$(realpath -m "${1:-$ROOT/work/posdmg/validate}")
BIN=${BREWERY_BIN:-$ROOT/build/brewery}
ORACLE=$ROOT/tools/oracle/oracle
COMPARE=$ROOT/tools/oracle/compare.py
REF=$ROOT/data/ref/rCRS/rCRS.fa
SIM=$ROOT/data/sim/rcrs
THREADS=${THREADS:-8}
OPTS=(-n 0.01 -o 2 -l 16500)
DATASETS=${DATASETS:-"perfect_vi_none perfect_vi_dhigh perfect_vi_extreme perfect_vi_ssextreme vi_none vi_dhigh vi_extreme vi_ssextreme"}
LONE_SETS=${LONE_SETS:-"vi_extreme vi_ssextreme"}
MODELS=${MODELS:-"--damage 0.3 --damage-decay 0.1 --damage-floor 0.1;--damage 0.3 --damage-decay 0.3 --damage-floor 0.01;--damage 0.5 --damage-decay 0.1 --damage-floor 0.03"}
BASE_MODEL=(--damage 0.3 --damage-decay 0.1 --damage-floor 0.1)

[[ -x $BIN ]] || { echo "no brewery binary at $BIN" >&2; exit 2; }
[[ $MODELS != *auto* ]] || { echo "MODELS='$MODELS': the oracle needs fixed models (no auto)" >&2; exit 2; }
make -C "$ROOT/tools/oracle" oracle > /dev/null
mkdir -p "$OUT/index" "$OUT/reads"
IDX=$OUT/index/rCRS
[[ -s $IDX.rybwt ]] || "$BIN" index -v 1 -p "$IDX" "$REF"

merged_reads() {  # set -> FASTQ path
    local d=$1
    if [[ -s $ROOT/work/validate/$d/reads.fq ]]; then echo "$ROOT/work/validate/$d/reads.fq"; return; fi
    [[ -s $OUT/reads/$d.fq ]] || zcat "$SIM/$d/merged.fq.gz" > "$OUT/reads/$d.fq"
    echo "$OUT/reads/$d.fq"
}

lone_reads() {  # set flag(64|128) -> BAM of those mates alone (each a lone mate), and its FASTQ
    local d=$1 f=$2 b=$OUT/reads/$1.$2
    if [[ ! -s $b.bam ]]; then
        samtools view -b -f "$f" -o "$b.bam" "$SIM/$d/reads.bam"
        samtools fastq "$b.bam" 2> /dev/null > "$b.fq"
    fi
    echo "$b"
}

status=0
printf "model\tset\ttype\treads\tmapped\tstrict\tbrewery_cpu\toracle_s\n" > "$OUT/summary.tsv"
IFS=';' read -r -a MODEL_LIST <<< "$MODELS"
for model in "${MODEL_LIST[@]}"; do
    read -r -a M <<< "$model"
    M=("${BASE_MODEL[@]}" "${M[@]}")  # the last value of an option wins in both programs
    tag=$(printf %s "$model" | tr -c 'A-Za-z0-9.' '_' | sed 's/__*/_/g; s/^_//; s/_$//')
    mkdir -p "$OUT/$tag"
    run() {  # set type reads_for_oracle input_for_brewery extra_oracle_opts...
        local d=$1 type=$2 fq=$3 input=$4; shift 4
        local ss=()
        [[ $d == *ssextreme ]] && ss=(--ss-library)
        local o=$OUT/$tag/$d.$type
        /usr/bin/time -f "%e" -o "$o.oracle.time" "$ORACLE" "${OPTS[@]}" "${M[@]}" "${ss[@]}" "$@" --window --junctions \
            -t "$THREADS" "$REF" "$fq" > "$o.oracle.tsv"
        /usr/bin/time -f "%U" -o "$o.brewery.time" "$BIN" aln -v 1 -t "$THREADS" "${OPTS[@]}" "${M[@]}" "${ss[@]}" \
            "$IDX" "$input" > "$o.sam"
        local rc=0
        python3 -I "$COMPARE" --strict --list "$o.list" "$o.oracle.tsv" "$o.sam" > "$o.txt" || rc=$?
        local n mapped
        n=$(grep -vc '^#' "$o.oracle.tsv")
        mapped=$(awk '!/^@/ && !and($2, 2308)' "$o.sam" | wc -l)
        printf "%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\n" "$model" "$d" "$type" "$n" "$mapped" "$([[ $rc -eq 0 ]] && echo ok || echo FAIL)" \
            "$(cat "$o.brewery.time")" "$(cat "$o.oracle.time")" >> "$OUT/summary.tsv"
        rm -f "$o.sam"
        gzip -f "$o.oracle.tsv"
        [[ $rc -eq 0 ]] || status=1
    }
    for d in $DATASETS; do
        fq=$(merged_reads "$d")
        echo "== $model: $d merged" >&2
        run "$d" merged "$fq" "$fq"
    done
    for d in $LONE_SETS; do
        for f in 64 128; do
            b=$(lone_reads "$d" "$f")
            t=$([[ $f -eq 64 ]] && echo mate1 || echo mate2)
            echo "== $model: $d lone $t" >&2
            run "$d" "lone_$t" "$b.fq" "$b.bam" --read-type "$t"
        done
    done
done
column -t -s $'\t' "$OUT/summary.tsv" >&2
exit $status

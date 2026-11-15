#!/usr/bin/env bash
# Validation of the search's row mode (--hi-rows, docs/HIPLANE.md) on the rCRS gargammel sets,
# reusing the reads and the oracle answers of run_engine_validation.sh:
#   (a) BreWeRY --hi-rows T against the exact oracle (tools/oracle/compare.py --strict), damage-aware
#       mode ("default" in file names and summary.tsv; model DAMAGE_MODEL) and --bwa-compat;
#   (b) the records are identical to those without row mode (T = 0), @PG line aside.
# These runs use bwa's aDNA parameters -n 0.01 -o 2 -l 16500 on the merged reads. Then, with seeding
# (SEED_OPTS, bwa's defaults -l 32 -k 2; the oracle does not model the seed), only (b): every
# threshold and text mode on must give the records of text mode off at T = 0.
# The damage model is explicit (DAMAGE_MODEL) because `brewery aln` estimates it from the input by
# default since 8fee691, while the oracle answers were made with a fixed model: it must be the
# DAMAGE_MODEL of the run_engine_validation.sh run that wrote them (checked against the #params line
# of every oracle.tsv). The seeding runs use it too, so that both parts test the same scoring.
#
#   tools/validate/run_hirows_validation.sh [OUT]          [OUT = work/hirows_validate]
# Environment:
#   VALIDATE     directory of a run_engine_validation.sh run: <dataset>/{reads.fq,oracle.tsv,
#                oracle_compat.tsv} are read from it [work/validate]
#   DATASETS     dataset names [the ten sets of docs/STATUS.md]
#   HI_ROWS      thresholds to check ["1024 16384"]
#   THREADS      alignment threads [4]
#   BREWERY_BIN  [build/brewery]
#   SEED_OPTS    options of the seeding runs, "" to skip them ["-n 0.04"]
#   DAMAGE_MODEL fixed damage model of the damage-aware runs, as in run_engine_validation.sh
#                [--damage 0.3 --damage-decay 0.1 --damage-floor 0.1]
# Per run: OUT/<dataset>/<mode>_T<T>.{sam,log,time,cmp}; the overview is OUT/summary.tsv. Exit
# status 1 if any run differs from the oracle or from T = 0.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
OUT=$(realpath -m "${1:-$ROOT/work/hirows_validate}")
VALIDATE=$(realpath -m "${VALIDATE:-$ROOT/work/validate}")
BIN=${BREWERY_BIN:-$ROOT/build/brewery}
COMPARE=$ROOT/tools/oracle/compare.py
ORACLE=$ROOT/tools/oracle/oracle
REF=$ROOT/data/ref/rCRS/rCRS.fa
THREADS=${THREADS:-4}
HI_ROWS=${HI_ROWS:-"1024 16384"}
OPTS=(-n 0.01 -o 2 -l 16500)
SEED_OPTS=${SEED_OPTS-"-n 0.04"}
read -r -a DMG <<< "${DAMAGE_MODEL:-"--damage 0.3 --damage-decay 0.1 --damage-floor 0.1"}"
DATASETS=${DATASETS:-"perfect_vi_none perfect_vi_single perfect_vi_dmid perfect_vi_dhigh perfect_vi_extreme perfect_vi_ssextreme vi_none vi_dhigh vi_extreme vi_ssextreme"}

[[ -x $BIN ]] || { echo "no brewery binary at $BIN" >&2; exit 2; }
[[ ${DMG[*]} != *auto* ]] || { echo "DAMAGE_MODEL='${DMG[*]}': the oracle answers need a fixed model (no auto)" >&2; exit 2; }
[[ -x $ORACLE ]] || make -C "$ROOT/tools/oracle" > /dev/null
# the #params line the damage-aware oracle answers must carry (run_engine_validation.sh's call)
PARAMS=$("$ORACLE" "${OPTS[@]}" "${DMG[@]}" --window --junctions "$REF" /dev/null | grep '^#params')
mkdir -p "$OUT/index"
IDX=$OUT/index/rCRS
"$BIN" index -v 1 -p "$IDX" "$REF"  # with the hi-plane

status=0
printf "dataset\treads\tmode\tT\toracle\tsame_as_T0\tmapped\twall_s\tcpu_s\tpopped\tverified\trow_pops\trow_dead\trows_filtered\n" > "$OUT/summary.tsv"
for d in $DATASETS; do
    src=$VALIDATE/$d
    [[ -s $src/reads.fq && -s $src/oracle.tsv && -s $src/oracle_compat.tsv ]] ||
        { echo "missing reads or oracle answers in $src (run tools/validate/run_engine_validation.sh)" >&2; exit 2; }
    [[ $(grep -m1 '^#params' "$src/oracle.tsv") == "$PARAMS" ]] ||
        { echo "$src/oracle.tsv was made with other options than ${OPTS[*]} ${DMG[*]} (run" \
            "tools/validate/run_engine_validation.sh with the same DAMAGE_MODEL and no RY_OPTS)" >&2; exit 2; }
    w=$OUT/$d
    mkdir -p "$w"
    nreads=$(($(wc -l < "$src/reads.fq") / 4))
    for mode in default compat; do
        extra=("${DMG[@]}")
        oracle=$src/oracle.tsv
        if [[ $mode == compat ]]; then extra=(--bwa-compat); oracle=$src/oracle_compat.tsv; fi
        for T in 0 $HI_ROWS; do
            p=$w/${mode}_T$T
            echo "== $d $mode T=$T: $nreads reads" >&2
            /usr/bin/time -f "%e %U %M" -o "$p.time" "$BIN" aln -v 3 -t "$THREADS" "${OPTS[@]}" "${extra[@]}" \
                --hi-rows "$T" "$IDX" "$src/reads.fq" > "$p.sam" 2> "$p.log"
            rc=0
            python3 -I "$COMPARE" --strict "$oracle" "$p.sam" > "$p.cmp" || rc=$?
            same=-
            if [[ $T != 0 ]]; then
                if cmp -s <(grep -v '^@PG' "$p.sam") <(grep -v '^@PG' "$w/${mode}_T0.sam"); then same=yes; else same=NO; fi
            fi
            [[ $rc -eq 0 && $same != NO ]] || status=1
            num() { grep -oE "$1" "$p.log" | grep -oE '^[0-9]+' | head -1 || echo 0; }
            mapped=$(awk '!/^@/ && !and($2, 2308)' "$p.sam" | wc -l)
            printf "%s\t%d\t%s\t%s\t%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$d" "$nreads" "$mode" "$T" \
                "$([[ $rc -eq 0 ]] && echo ok || echo FAIL)" "$same" "$mapped" \
                "$(cut -d' ' -f1 "$p.time")" "$(cut -d' ' -f2 "$p.time")" \
                "$(num '[0-9]+ entries expanded')" "$(num '[0-9]+ candidate positions verified')" \
                "$(num '[0-9]+ entries with row sets')" "$(num '[0-9]+ dropped with no row left')" \
                "$(num '[0-9]+ candidate rows filtered')" >> "$OUT/summary.tsv"
            [[ $T == 0 ]] || rm -f "$p.sam"  # keep only the reference output
        done
    done
done
column -t -s $'\t' "$OUT/summary.tsv" >&2

if [[ -n $SEED_OPTS ]]; then
    read -r -a sopts <<< "$SEED_OPTS"
    printf "dataset\tmode\trun\tsame_as_plain\tmapped\tcpu_s\n" > "$OUT/seed_summary.tsv"
    for d in $DATASETS; do
        w=$OUT/$d
        for mode in default compat; do
            extra=("${DMG[@]}")
            [[ $mode == compat ]] && extra=(--bwa-compat)
            for run in off_T0 on_T0 $(for T in $HI_ROWS; do echo off_T$T on_T$T; done); do
                p=$w/seed_${mode}_$run
                echo "== seed $d $mode $run" >&2
                /usr/bin/time -f "%e %U %M" -o "$p.time" "$BIN" aln -v 2 -t "$THREADS" "${sopts[@]}" "${extra[@]}" \
                    --text-mode "${run%_T*}" --hi-rows "${run#*_T}" "$IDX" "$VALIDATE/$d/reads.fq" > "$p.sam" 2> "$p.log"
                same=-
                if [[ $run != off_T0 ]]; then
                    if cmp -s <(grep -v '^@PG' "$p.sam") <(grep -v '^@PG' "$w/seed_${mode}_off_T0.sam"); then
                        same=yes
                    else
                        same=NO
                        status=1
                    fi
                fi
                printf "%s\t%s\t%s\t%s\t%d\t%s\n" "$d" "$mode" "$run" "$same" \
                    "$(awk '!/^@/ && !and($2, 2308)' "$p.sam" | wc -l)" "$(cut -d' ' -f2 "$p.time")" >> "$OUT/seed_summary.tsv"
                [[ $run == off_T0 ]] || rm -f "$p.sam"
            done
        done
    done
    column -t -s $'\t' "$OUT/seed_summary.tsv" >&2
fi
exit $status

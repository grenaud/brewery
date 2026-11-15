#!/usr/bin/env bash
# Validation of the paired-end engine (bwa sampe semantics, docs/STATUS.md) on rCRS pairs:
#   * the unmerged pairs of the gargammel/leeHom simulations (data/sim/rcrs/{vi,ch}_*/r1,r2.fq.gz:
#     molecules leeHom could not merge, most with adapter left in the reads)
#   * synthetic pairs from bench/sim_adna.py (2x50 bp, 60-400 bp molecules, 20% C. coli; no,
#     moderate and extreme damage; generated into OUT/sim_* with fixed seeds)
# Checks per dataset:
#   (se) both mates single-end: BreWeRY --bwa-compat vs bwa samse, classified with the oracle
#        (pair_compare.py compat)
#   (pe) BreWeRY --bwa-compat vs bwa sampe record by record (pair_compare.py sampe); a pair that
#        differs must be explained by an end's single-end difference or a random repeat choice
#   (sup) damage-aware mode ("default" in file names and summary.tsv) maps every record bwa sampe
#        maps (pair_compare.py superset/sim-superset)
# All runs use -n 0.01 -o 2 -l 16500. The damage-aware runs use DAMAGE_MODEL [--damage 0.3, the fixed
# default model]: since 8fee691 `brewery aln` estimates the model from each input by default, so an
# implicit model would make (sup) depend on the estimate of every set instead of testing one model.
# DAMAGE_MODEL="--damage 0.3 --damage-decay 0" is the constant model, the default until 2026-11-11
# (docs/STATUS.md section 3); DAMAGE_MODEL="" runs the binary's default (the estimate).
# Known (2026-11-14): (sup) fails on some sets under every damage model since Step 1 (--ry-err 0.005 by
# default; section 3 predates it): bwa maps a few records with more RY differences than BreWeRY's RY
# budget, and the check, unlike run_engine_validation.sh (c), has no oracle to excuse them;
# ALN_EXTRA="--ry-err 0.02" (no RY budget) passes.
#
#   tools/validate/run_pair_validation.sh [OUT]            [OUT = work/pe_val]
# Environment: DATASETS (names; sim_* are synthetic), THREADS [4], BREWERY_BIN [build/brewery],
# ALN_EXTRA (extra options for every `brewery aln` run, e.g. "--hi-rows 1024"), DAMAGE_MODEL [--damage 0.3].
# bwa, oracle and simulation outputs are cached in OUT/<dataset>/; BreWeRY is always re-run.
# Overview: OUT/summary.tsv. Exit status 1 if any check found an unexplained difference.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
OUT=$(realpath -m "${1:-$ROOT/work/pe_val}")
BIN=${BREWERY_BIN:-$ROOT/build/brewery}
ORACLE=$ROOT/tools/oracle/oracle
PAIR=$ROOT/tools/validate/pair_compare.py
EVAL=$ROOT/bench/eval_gargammel.py
EVAL_SIM=$ROOT/bench/eval_sam.py
SIMULATE=$ROOT/bench/sim_adna.py
REF=$ROOT/data/ref/rCRS/rCRS.fa
BACT=$ROOT/data/sim/sources/ccoli_NC_022660.1.fa
SIM=$ROOT/data/sim/rcrs
THREADS=${THREADS:-4}
OPTS=(-n 0.01 -o 2 -l 16500)
read -r -a EXTRA <<< "${ALN_EXTRA:-}"
read -r -a DMG <<< "${DAMAGE_MODEL---damage 0.3}"
DATASETS=${DATASETS:-"sim_none sim_high sim_extreme vi_none vi_single vi_dmid vi_dhigh vi_extreme vi_ssextreme ch_none ch_single ch_dmid ch_dhigh ch_extreme ch_ssextreme"}

[[ -x $BIN ]] || { echo "no brewery binary at $BIN" >&2; exit 2; }
if [[ ${#DMG[@]} -gt 0 ]]; then echo "damage-aware runs: ${DMG[*]}" >&2
else echo "damage-aware runs: the default damage model of the binary (estimated)" >&2; fi
[[ -x $ORACLE ]] || make -C "$ROOT/tools/oracle" > /dev/null
mkdir -p "$OUT/index"
IDX=$OUT/index/rCRS
"$BIN" index -v 1 -p "$IDX" "$REF"
[[ -s $REF.bwt ]] || bwa index "$REF" 2> /dev/null

secs() { /usr/bin/time -f "%e %U %M" -o "$1" "${@:2}"; }
simulate() {  # dir damage-options...
    python3 -I "$SIMULATE" --ref "$REF" --contam-fasta "$BACT" --contam-frac 0.2 --random-frac 0 --layout paired \
        --read-len 50 --len-mean 140 --len-sd 50 --min-len 60 --max-len 400 -n 30000 --seed 7 "${@:2}" \
        --out "$1/sim.fq.gz" 2> "$1/sim.log"
    mv "$1/sim_R1.fq.gz" "$1/r1.fq.gz"
    mv "$1/sim_R2.fq.gz" "$1/r2.fq.gz"
}

status=0
printf "dataset\tpairs\tse1\tse2\tpe_same\tpe_explained\tpe_unexplained\tsampe\tsuperset\tbwa_mapped\tcompat_mapped\tdefault_mapped\tbwa_proper\tcompat_proper\tdefault_proper\tbwa_rescued\tcompat_rescued\tdefault_rescued\tbwa_cpu\tcompat_cpu\tdefault_cpu\n" > "$OUT/summary.tsv"
for d in $DATASETS; do
    w=$OUT/$d
    mkdir -p "$w"
    if [[ $d == sim_* ]]; then
        if [[ ! -s $w/r1.fq.gz ]]; then
            case $d in
                sim_none) simulate "$w" --dmg-terminal 0 --dmg-interior 0 --dmg-decay 0 ;;
                sim_high) simulate "$w" ;;
                sim_extreme) simulate "$w" --dmg-terminal 0.6 --dmg-decay 0.8 --dmg-interior 0.05 ;;
                *) echo "unknown synthetic set $d" >&2; exit 2 ;;
            esac
        fi
        r1=$w/r1.fq.gz r2=$w/r2.fq.gz
    else
        r1=$SIM/$d/r1.fq.gz r2=$SIM/$d/r2.fq.gz
    fi
    npairs=$(($(zcat "$r1" | wc -l) / 4))
    echo "== $d: $npairs pairs" >&2

    if [[ ! -s $w/bwa_pe.sam ]]; then
        secs "$w/bwa.time" bash -c "bwa aln -t $THREADS ${OPTS[*]} '$REF' '$r1' > '$w/r1.sai' 2> '$w/bwa.log' &&
            bwa aln -t $THREADS ${OPTS[*]} '$REF' '$r2' > '$w/r2.sai' 2>> '$w/bwa.log' &&
            bwa sampe '$REF' '$w/r1.sai' '$w/r2.sai' '$r1' '$r2' > '$w/bwa_pe.sam' 2> '$w/sampe.log'"
        bwa samse "$REF" "$w/r1.sai" "$r1" > "$w/bwa_se1.sam" 2> /dev/null
        bwa samse "$REF" "$w/r2.sai" "$r2" > "$w/bwa_se2.sam" 2> /dev/null
        rm -f "$w/r1.sai" "$w/r2.sai"
    fi
    for m in 1 2; do
        r=$r1; [[ $m == 2 ]] && r=$r2
        [[ -s $w/oracle_r$m.tsv ]] ||
            "$ORACLE" --bwa-compat "${OPTS[@]}" --window --junctions -t "$THREADS" "$REF" "$r" > "$w/oracle_r$m.tsv"
        "$BIN" aln -v 1 -t "$THREADS" --bwa-compat "${OPTS[@]}" "${EXTRA[@]}" "$IDX" "$r" > "$w/compat_se$m.sam"
    done
    secs "$w/compat.time" "$BIN" aln -v 2 -t "$THREADS" --bwa-compat "${OPTS[@]}" "${EXTRA[@]}" "$IDX" "$r1" "$r2" \
        > "$w/compat_pe.sam" 2> "$w/compat.log"
    secs "$w/default.time" "$BIN" aln -v 2 -t "$THREADS" "${OPTS[@]}" "${EXTRA[@]}" "${DMG[@]}" "$IDX" "$r1" "$r2" \
        > "$w/default_pe.sam" 2> "$w/default.log"

    rs1=0 rs2=0 rp=0 rsup=0
    python3 -I "$PAIR" compat --oracle "$w/oracle_r1.tsv" --list "$w/se1.list" "$w/bwa_se1.sam" "$w/compat_se1.sam" \
        > "$w/se1.txt" || rs1=$?
    python3 -I "$PAIR" compat --oracle "$w/oracle_r2.tsv" --list "$w/se2.list" "$w/bwa_se2.sam" "$w/compat_se2.sam" \
        > "$w/se2.txt" || rs2=$?
    python3 -I "$PAIR" sampe --se1 "$w/se1.list" --se2 "$w/se2.list" --list "$w/sampe.list" \
        "$w/bwa_pe.sam" "$w/compat_pe.sam" > "$w/sampe.txt" || rp=$?
    if [[ $d == sim_* ]]; then
        python3 -I "$PAIR" sim-superset --list "$w/superset.list" "$w/bwa_pe.sam" "$w/default_pe.sam" \
            > "$w/superset.txt" || rsup=$?
        for x in bwa_pe compat_pe default_pe; do
            python3 -I "$EVAL_SIM" --label "$d.$x" "$w/$x.sam" > "$w/$x.eval.txt"
        done
    else
        for x in bwa_pe compat_pe default_pe; do
            python3 -I "$EVAL" --truth "$SIM/$d/truth.tsv.gz" --dataset "$d" --aligner "$x" \
                --per-read "$w/$x.per_read.tsv" "$w/$x.sam" > "$w/$x.eval.txt"
        done
        python3 -I "$PAIR" superset --list "$w/superset.list" "$w/bwa_pe.per_read.tsv" "$w/default_pe.per_read.tsv" \
            > "$w/superset.txt" || rsup=$?
    fi

    word() { [[ $1 -eq 0 ]] && echo ok || echo FAIL; }
    count() { awk -v f="$2" '!/^@/ && and($2, 0x900) == 0 { if (f == "mapped" && !and($2, 4)) n++;
        if (f == "proper" && and($2, 2)) n++; if (f == "rescued" && /\tXT:A:M/) n++ } END { print n + 0 }' "$1"; }
    same=$(awk '$1 == "same" { print $2 }' "$w/sampe.txt")
    unexpl=$(awk '$1 == "unexplained" { print $2 }' "$w/sampe.txt")
    expl=$((npairs - same - unexpl))
    field() { [[ -s $1 ]] && cut -d' ' -f"$2" "$1" || echo NA; }
    printf "%s\t%d\t%s\t%s\t%d\t%d\t%d\t%s\t%s" "$d" "$npairs" "$(word $rs1)" "$(word $rs2)" "$same" "$expl" "$unexpl" \
        "$(word $rp)" "$(word $rsup)" >> "$OUT/summary.tsv"
    for f in mapped proper rescued; do
        printf "\t%d\t%d\t%d" "$(count "$w/bwa_pe.sam" $f)" "$(count "$w/compat_pe.sam" $f)" "$(count "$w/default_pe.sam" $f)" >> "$OUT/summary.tsv"
    done
    printf "\t%s\t%s\t%s\n" "$(field "$w/bwa.time" 2)" "$(field "$w/compat.time" 2)" "$(field "$w/default.time" 2)" >> "$OUT/summary.tsv"
    [[ $rs1 -eq 0 && $rs2 -eq 0 && $rp -eq 0 && $rsup -eq 0 ]] || status=1
done
column -t -s $'\t' "$OUT/summary.tsv" >&2
exit $status

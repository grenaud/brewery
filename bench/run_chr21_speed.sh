#!/usr/bin/env bash
# run_chr21_speed.sh -- CPU time per read of BreWeRY (default and --bwa-compat) against
# `bwa aln -n 0.01 -o 2 -l 16500` + samse on hg38 chr21, split by read source (endogenous,
# bacterial, random), plus accuracy (bench/eval_sam.py) of every run.
#
#   bash bench/run_chr21_speed.sh [OUT]                       [OUT = work/speed/chr21_bench]
#
# Reads: the damaged sim_adna.py set of bench/run_baseline.sh (work/baseline/chr21_n200000/
# dmg_{hum,bac,rnd}.fq; run that script first), first NHUM endogenous and NCON reads of each
# contaminant source. The BreWeRY index is built once in OUT/idx.
# Environment: NHUM [20000], NCON [2000], THREADS [4], BREWERY_BIN [build/brewery],
# MODES ["default compat"], SKIP_BWA=1 reuses OUT/<class>.bwa.* from an earlier run.
# Output: OUT/timings.tsv (tool, class, reads, wall, user, sys, max RSS, CPU ms per read),
# OUT/accuracy.tsv (eval_sam.py rows), OUT/<class>.<tool>.{sam,log}.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
OUT=$(realpath -m "${1:-$ROOT/work/speed/chr21_bench}")
BIN=${BREWERY_BIN:-$ROOT/build/brewery}
REF=$ROOT/data/ref/hg38_chr21/chr21.fa
READS=$ROOT/work/baseline/chr21_n200000
NHUM=${NHUM:-20000}
NCON=${NCON:-2000}
THREADS=${THREADS:-4}
MODES=${MODES:-"default compat"}
OPTS=(-n 0.01 -o 2 -l 16500)

[[ -x $BIN ]] || { echo "no brewery binary at $BIN" >&2; exit 2; }
[[ -s $REF.bwt ]] || { echo "no bwa index for $REF (bwa index it first)" >&2; exit 2; }
for c in hum bac rnd; do
    [[ -s $READS/dmg_$c.fq ]] || { echo "missing $READS/dmg_$c.fq (run bench/run_baseline.sh)" >&2; exit 2; }
done
mkdir -p "$OUT/idx"
cd "$OUT"
if [[ ! -s idx/chr21.rysa ]]; then
    /usr/bin/time -f "%e %U %S %M" -o index.time "$BIN" index -p idx/chr21 "$REF" 2> index.log
fi

# timed <tool> <class> <n> cmd...: appends a timings.tsv row
timed() {
    local tool=$1 cls=$2 n=$3
    shift 3
    /usr/bin/time -f "%e %U %S %M" -o "$cls.$tool.time" "$@"
    read -r wall user sys rss < "$cls.$tool.time"
    awk -v t="$tool" -v c="$cls" -v n="$n" -v w="$wall" -v u="$user" -v s="$sys" -v m="$rss" \
        'BEGIN { printf "%s\t%s\t%d\t%.2f\t%.2f\t%.2f\t%d\t%.3f\n", t, c, n, w, u, s, m, 1000 * (u + s) / n }' >> timings.tsv
}

[[ -s timings.tsv && ${SKIP_BWA:-0} == 1 ]] || printf "tool\tclass\treads\twall_s\tuser_s\tsys_s\tmaxrss_kb\tcpu_ms_per_read\n" > timings.tsv
: > accuracy.tsv
for c in hum bac rnd; do
    n=$([[ $c == hum ]] && echo "$NHUM" || echo "$NCON")
    head -n $((4 * n)) "$READS/dmg_$c.fq" > "$c.fq"
    if [[ ${SKIP_BWA:-0} != 1 ]]; then
        # aln and samse timed together, as one tool
        timed bwa "$c" "$n" bash -c "bwa aln -t $THREADS ${OPTS[*]} '$REF' '$c.fq' > '$c.sai' 2> '$c.bwa.log' &&
            bwa samse '$REF' '$c.sai' '$c.fq' > '$c.bwa.sam' 2>> '$c.bwa.log'"
        rm -f "$c.sai"
    fi
    for m in $MODES; do
        extra=()
        [[ $m == compat ]] && extra=(--bwa-compat)
        timed "$m" "$c" "$n" bash -c "'$BIN' aln -t $THREADS ${OPTS[*]} ${extra[*]:-} idx/chr21 '$c.fq' > '$c.$m.sam' 2> '$c.$m.log'"
    done
    for t in bwa $MODES; do
        python3 -I "$ROOT/bench/eval_sam.py" --tsv accuracy.tsv --label "${c}_$t" "$c.$t.sam" > "$c.$t.eval.txt"
    done
done
column -t timings.tsv

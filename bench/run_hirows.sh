#!/usr/bin/env bash
# run_hirows.sh -- row-mode measurements (docs/HIPLANE.md section 5): `brewery aln -n 0.01 -o 2 -l 16500`
# with `--hi-rows T` for each read set, scoring and thread count; times every run, collects the
# engine's search statistics from its log and checks that its records equal those of T = 0
# (@PG line aside).
#
#   bash bench/run_hirows.sh OUT IDX "name=reads ..."
#   THREADS=8 HI_ROWS="0 1024" MODES=compat bash bench/run_hirows.sh work/hirows/rcrs \
#       work/hirows_validate/index/rCRS "vi_dhigh=data/sim/rcrs/vi_dhigh/reads.bam"
#
# IDX needs the hi-plane (<IDX>.ryhi; `brewery index --add-hi-plane IDX` adds it). Reads are anything
# `brewery aln` reads (FASTQ, BAM).
# Environment (all optional):
#   THREADS      thread counts                                          ["1 8"]
#   HI_ROWS      thresholds, 0 (row mode off) first: it is the reference of the identity check
#                                                                       ["0 64 1024 16384"]
#   MODES        any of: fixed (--damage 0.3, the fixed default model), constant (--damage 0.3
#                --damage-decay 0, the default until 2026-11-11, under which docs/HIPLANE.md section 5
#                was measured), default (no damage option: the binary's default, since 8fee691 the
#                model estimated from each read set), compat (--bwa-compat)   ["fixed compat"]
#                The default is a fixed model: the identity check and the search statistics are
#                about the search, and the estimate would add its own passes over the reads.
#   EXTRA        further `brewery aln` options, e.g. "--max-verify 2000000000 -m 30000000"
#   BREWERY_BIN  brewery binary                                         [build/brewery]
# Output: OUT/measure.tsv (one row per run; appended to when it exists), and per run
# OUT/<name>_<mode>_t<threads>_T<T>.{log,time}, plus the .sam of T = 0 and of every run that differs
# from it. The reference of the identity check is the -t 1, T = 0 run of the same set and mode if there
# is one, else the T = 0 run at the same thread count; without either, same_as_T0 is "-".
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[[ $# -eq 3 ]] || { sed -n '2,9p' "${BASH_SOURCE[0]}" >&2; exit 2; }
OUT=$1 IDX=$2 SETS=$3
BIN=${BREWERY_BIN:-$ROOT/build/brewery}
THREADS=${THREADS:-"1 8"}
HI_ROWS=${HI_ROWS:-"0 64 1024 16384"}
MODES=${MODES:-"fixed compat"}
read -r -a extra <<< "${EXTRA:-}"
OPTS=(-n 0.01 -o 2 -l 16500)

[[ -x $BIN ]] || { echo "no brewery binary at $BIN" >&2; exit 2; }
mode_opts() {  # mode -> its options, one per line
    case $1 in
        fixed) printf '%s\n' --damage 0.3 ;;
        constant) printf '%s\n' --damage 0.3 --damage-decay 0 ;;
        default) ;;
        compat) printf '%s\n' --bwa-compat ;;
        *) return 1 ;;
    esac
}
for mode in $MODES; do mode_opts "$mode" > /dev/null || { echo "unknown mode $mode (fixed, constant, default, compat)" >&2; exit 2; }; done
[[ -s $IDX.ryhi ]] || { echo "no hi-plane $IDX.ryhi (brewery index --add-hi-plane $IDX)" >&2; exit 2; }
mkdir -p "$OUT"
tsv=$OUT/measure.tsv
[[ -s $tsv ]] || printf "%s\n" "set mode threads T wall_s cpu_s rss_mb popped verified row_pops row_dead rows_filtered \
text_rows queue_aborts sampled_reads same_as_T0 load1" | tr ' ' '\t' > "$tsv"

num() {  # num REGEX LOG: the leading integer of the first match of REGEX in LOG, else 0
    local m
    m=$(grep -oE "$1" "$2" | head -1 || true)
    m=${m%%[!0-9]*}
    echo "${m:-0}"
}

for s in $SETS; do
    name=${s%%=*} reads=${s#*=}
    for mode in $MODES; do
        mapfile -t mopts < <(mode_opts "$mode")
        for t in $THREADS; do
            for T in $HI_ROWS; do
                p=$OUT/${name}_${mode}_t${t}_T$T
                load=$(cut -d' ' -f1 /proc/loadavg)
                /usr/bin/time -f "%e %U %S %M" -o "$p.time" "$BIN" aln -v 3 -t "$t" "${OPTS[@]}" "${mopts[@]}" \
                    "${extra[@]}" --hi-rows "$T" "$IDX" "$reads" 2> "$p.log" | grep -v '^@PG' > "$p.sam"
                same=-
                ref=$OUT/${name}_${mode}_t1_T0.sam
                [[ -s $ref ]] || ref=$OUT/${name}_${mode}_t${t}_T0.sam
                if [[ $p.sam != "$ref" && -s $ref ]]; then cmp -s "$p.sam" "$ref" && same=yes || same=NO; fi
                read -r wall user sys rss < "$p.time"
                printf "%s\t%s\t%s\t%s\t%s\t%.2f\t%.0f\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
                    "$name" "$mode" "$t" "$T" "$wall" "$(echo "$user + $sys" | bc)" "$(echo "$rss / 1024" | bc)" \
                    "$(num '[0-9]+ entries expanded' "$p.log")" \
                    "$(num '[0-9]+ candidate positions verified' "$p.log")" \
                    "$(num '[0-9]+ entries with row sets' "$p.log")" \
                    "$(num '[0-9]+ dropped with no row left' "$p.log")" \
                    "$(num '[0-9]+ candidate rows filtered' "$p.log")" \
                    "$(num '[0-9]+ single rows continued on the text' "$p.log")" \
                    "$(num '[0-9]+ searches stopped at the queue limit' "$p.log")" \
                    "$(num '[0-9]+ reads had more than' "$p.log")" "$same" "$load" | tee -a "$tsv"
                [[ $T == 0 || $same == NO ]] || rm -f "$p.sam"
            done
        done
    done
done

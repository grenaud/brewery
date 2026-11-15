#!/usr/bin/env bash
# run_calibration.sh -- the damage-rule calibration sweep (docs/CALIBRATION.md).
#
#   bash bench/run_calibration.sh CONFIGS.tsv [BREWERY_BIN]
#
# CONFIGS.tsv: one config per line, "label<TAB>extra brewery aln options" ('#' lines skipped). Every config
# runs `brewery aln -t THREADS -n 0.01 -o 2 -l 16500 DAMAGE_BASE <options>` once on the 12 full rCRS sets (vi_*, ch_*:
# merged reads + pairs), the 6 perfect_vi_* sets and the chr21 20k set (endogenous and contaminant reads
# separately, as bench/run_steps.sh), scores each output against the simulation truth and against bwa
# (bench/eval_gargammel.py / bench/steps.py chr21-eval, then bench/calibration.py score) and appends one row
# per dataset to OUT/rows.tsv. Finished configs (OUT/runs/<label>/.done) are skipped, so the script resumes;
# delete that marker to re-run one. The SAM output is deleted after scoring (KEEP=1 keeps the per-read
# tables). At the end, OUT/table.tsv and OUT/table.md (bench/calibration.py table) are rebuilt.
# Environment: OUT [work/calib], THREADS [6], EVAL_JOBS [6], IDX [work/steps/idx/<S1 sha>: rCRS, chr21 indexes],
# DATASETS [all 18 rCRS sets], CHR21 [1], DAMAGE_BASE [--damage 0.3].
# DAMAGE_BASE pins the damage model the rule is calibrated under: since 8fee691 `brewery aln` estimates
# the model from each input by default, so an empty config would no longer be one fixed reference across
# datasets. --damage 0.3 is the fixed default model (positional, decay 0.1, floor 0.1); a config's own
# --damage, --damage-decay or --damage-floor applies on top of it (the last --damage wins, so a config
# "--damage auto" still estimates). Sections 1-6 of docs/CALIBRATION.md calibrate the constant model, the
# default then: DAMAGE_BASE="--damage 0.3 --damage-decay 0" reproduces their reference row (a config with
# --damage auto is then an error); DAMAGE_BASE="" runs the binary's default (the estimate).
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ $# -ge 1 ] || { sed -n '2,6p' "$0" >&2; exit 2; }
CONFIGS=$(realpath "$1")
BIN_IN=$(realpath -m "${2:-$ROOT/build/brewery}")
OUT=$(realpath -m "${OUT:-$ROOT/work/calib}")
THREADS=${THREADS:-6}
EVAL_JOBS=${EVAL_JOBS:-6}
IDX=$(realpath -m "${IDX:-$ROOT/work/steps/idx/c831b4e23bcd}")
CHR21=${CHR21:-1}
DATASETS=${DATASETS-"vi_none vi_single vi_dmid vi_dhigh vi_extreme vi_ssextreme ch_none ch_single ch_dmid ch_dhigh ch_extreme ch_ssextreme perfect_vi_none perfect_vi_single perfect_vi_dmid perfect_vi_dhigh perfect_vi_extreme perfect_vi_ssextreme"}
SIMDIR=$ROOT/data/sim/rcrs
BWA_RES=$ROOT/work/rcrs_bench/results/bwa_adna
CDATA=$ROOT/work/steps/data
CBWA=$ROOT/work/steps/bwa
BASE_OPTS=(-n 0.01 -o 2 -l 16500)
read -r -a DAMAGE_OPTS <<< "${DAMAGE_BASE---damage 0.3}"
BASE_OPTS+=("${DAMAGE_OPTS[@]}")
PY="python3 -I"
CAL=$ROOT/bench/calibration.py

[ -x "$BIN_IN" ] || { echo "[calib] no brewery binary at $BIN_IN" >&2; exit 2; }
[ -s "$IDX/rCRS.rybwt" ] || { echo "[calib] no rCRS index at $IDX/rCRS (bench/run_steps.sh builds it)" >&2; exit 2; }
[ "$CHR21" != 1 ] || [ -s "$CDATA/chr21_endo.fq" ] || { echo "[calib] missing $CDATA/chr21_endo.fq (bench/run_steps.sh)" >&2; exit 2; }
mkdir -p "$OUT/runs"
BIN=$OUT/brewery.$(sha256sum "$BIN_IN" | cut -c1-12)
[ -x "$BIN" ] || cp "$BIN_IN" "$BIN"
log() { echo "[calib] $(date +%T) $*" >&2; }

SETS="$DATASETS"
[ "$CHR21" = 1 ] && SETS+=" endo contam"
group_of() { case $1 in perfect_*) echo perfect ;; endo | contam) echo chr21 ;; *) echo rcrs ;; esac; }
input_of() { case $1 in endo | contam) echo "$CDATA/chr21_$1.fq" ;; *) echo "$SIMDIR/$1/reads.bam" ;; esac; }
index_of() { case $1 in endo | contam) echo "$IDX/chr21" ;; *) echo "$IDX/rCRS" ;; esac; }
bwa_pr_of() { case $1 in endo | contam) echo "$CBWA/$1/per_read.tsv.gz" ;; *) echo "$BWA_RES/$1/per_read.tsv.gz" ;; esac; }
classes_of() { case $1 in endo | contam) echo "--endo hum --fp bac,rnd" ;; *) echo "--endo mt --fp bact --numt numt" ;; esac; }

score() {  # label dataset
  local c=$1 d=$2 w=$OUT/runs/$1/$2
  case $(group_of "$d") in
    chr21) $PY "$ROOT/bench/steps.py" chr21-eval "$w/aln.sam" "$w/per_read.tsv.gz" ;;
    *) $PY "$ROOT/bench/eval_gargammel.py" --truth "$SIMDIR/$d/truth.tsv.gz" "$w/aln.sam" --dataset "$d" --aligner "$c" \
         --tol 10 --reads "$SIMDIR/$d/reads.bam" --per-read "$w/per_read.tsv.gz" > "$w/report.txt" ;;
  esac
  # shellcheck disable=SC2046
  $PY "$CAL" score --config "$c" --dataset "$d" --group "$(group_of "$d")" --per-read "$w/per_read.tsv.gz" \
    --bwa-per-read "$(bwa_pr_of "$d")" $(classes_of "$d") --time "$w/time" > "$w/row.tsv"
  grep -v '^@' "$w/aln.sam" | md5sum | cut -c1-32 > "$w/records.md5"
  rm -f "$w/aln.sam"
  [ "${KEEP:-0}" = 1 ] || rm -f "$w/per_read.tsv.gz"
}
export -f score group_of bwa_pr_of classes_of
export OUT PY CAL ROOT SIMDIR BWA_RES CBWA KEEP

[ -s "$OUT/rows.tsv" ] || $PY "$CAL" header > "$OUT/rows.tsv"
while IFS=$'\t' read -r label opts || [ -n "$label" ]; do
  [ -z "$label" ] || [[ $label == \#* ]] && continue
  R=$OUT/runs/$label
  [ -e "$R/.done" ] && continue
  log "config $label: ${BASE_OPTS[*]} ${opts:-(no further options)}"
  rm -rf "$R"; mkdir -p "$R"
  echo "$BIN_IN $BIN ${BASE_OPTS[*]} $opts" > "$R/cmd.txt"
  t0=$(date +%s)
  for d in $SETS; do
    mkdir -p "$R/$d"
    # shellcheck disable=SC2086
    /usr/bin/time -f "%e %U %S %M" -o "$R/$d/time" "$BIN" aln -t "$THREADS" "${BASE_OPTS[@]}" $opts \
      "$(index_of "$d")" "$(input_of "$d")" > "$R/$d/aln.sam" 2> "$R/$d/aln.log"
  done
  t1=$(date +%s)
  printf '%s\n' $SETS | xargs -P "$EVAL_JOBS" -I{} bash -c 'score "$@"' _ "$label" {}
  awk -F'\t' -v L="$label" '$1 != L' "$OUT/rows.tsv" > "$OUT/rows.tsv.new"
  for d in $SETS; do cat "$R/$d/row.tsv"; done >> "$OUT/rows.tsv.new"
  mv "$OUT/rows.tsv.new" "$OUT/rows.tsv"
  touch "$R/.done"
  log "config $label done: align $((t1 - t0)) s, score $(( $(date +%s) - t1 )) s"
done < "$CONFIGS"
$PY "$CAL" table "$OUT/rows.tsv" "$CONFIGS" "$OUT/table.tsv" --md "$OUT/table.md" > "$OUT/front.json"
log "all done: $OUT/table.tsv"

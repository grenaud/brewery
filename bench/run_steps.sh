#!/usr/bin/env bash
# run_steps.sh -- the fixed step benchmark: every step of the speed plan is measured with the same
# command, datasets, metrics and machine, and docs/STEPS.md shows each step against the previous one
# and against bwa.
#
#   bash bench/run_steps.sh STEP_LABEL [BREWERY_BIN] [extra aln options]
#   KIND=check bash bench/run_steps.sh S0+hi0 build/brewery --hi-rows 0     # a confirmation row
#   KIND=mode BREWERY_BASE=0 bash bench/run_steps.sh S3-fast build/brewery --fast   # an option preset
#   bash bench/run_steps.sh S5-fixed build/brewery --damage 0.3                     # the fixed damage model
#
# Damage model: without a damage option the row measures the binary's default, which since 8fee691 is
# the model estimated from each input file (--damage auto); its options column then ends with
# "[damage: estimated by default]". The stored rows up to S4 (and S4-auto, S4-const, S4-sensitive) are
# fixed models: S0-S3 the constant model (--damage 0.3 --damage-decay 0), S4 the fixed default model
# (--damage 0.3 --damage-decay 0.1 --damage-floor 0.1); give `--damage 0.3` (or `--damage-decay 0`) as
# an extra option to compare a new binary with them. The estimate is made per input file: the hg38 and
# chr21 sets are aligned as separate endogenous and decoy files; a decoy file's only informative reads are
# decoys placed by chance, so its estimate falls back to the fixed model (after aligning the file twice)
# when they are fewer than --damage-est-min and means nothing otherwise (bench/run_damage_auto_hg38.sh
# measures the estimate on the mixed hg38 input instead); the chr1 and rCRS sets are one file each.
#
# Runs `brewery aln -t 4 -n 0.01 -o 2 -l 16500 [extra]` twice on every dataset (keeps the run with the
# least CPU, checks that the two outputs are identical), scores the first run against the simulation
# truth and against bwa, appends one row per dataset to work/steps/steps.tsv (a re-run of a label
# replaces its rows) and regenerates docs/STEPS.md.
#
# Datasets, in this order:
# hg38 (HG38=1 only; off by default): whole-genome gargammel/leeHom sets vi_none vi_dhigh vi_extreme vi_ssextreme
# (data/sim/hg38, bench/hg38/simulate.sh: the chr1 design on hg38 primary), subsampled to the first HG38_MOLECULES
# molecules like chr1, each split into its endogenous and decoy (bacterial + random) reads, aligned in two runs so
# that their ms/read are known (hg38_vi_<D>_endo, hg38_vi_<D>_decoy); brewery uses the prebuilt index HG38_IDX
# (bench/hg38/index.sh, not rebuilt per binary), bwa the bwa index of HG38_REF;
# chr1 (the main group): hg38 chr1 gargammel/leeHom sets vi_none vi_dhigh vi_extreme vi_ssextreme
# (data/sim/chr1, bench/chr1/simulate.sh: 45% endogenous, 50% bacterial, 5% random molecules),
# subsampled to the first CHR1_MOLECULES molecules of the (shuffled) pool, the same molecules for every
# damage level (reads.bam subset: merged reads + pairs), aligned CHR1_REPS times at -t CHR1_THREADS (one
# run by default: a chr1 step is CPU-bound for tens of minutes, so run-to-run noise is small);
# rCRS vi_dhigh vi_extreme vi_ssextreme ch_extreme (reads.bam: merged reads + pairs) and
# perfect_vi_* (data/sim/rcrs, bench/rcrs/simulate.sh); chr21: the first 20,000 reads of
# work/baseline/chr21_n200000/dmg_all.fq (bench/run_baseline.sh), endogenous (14,041) and
# contaminant (5,959 bacterial + random) reads timed separately.
# bwa rows (label bwa_adna, `bwa aln -n 0.01 -o 2 -l 16500` + samse/sampe at -t 4, best of two) are
# timed once per dataset and cached in work/steps/bwa; rCRS accuracy is read from the stored alignments
# of work/rcrs_bench/results/bwa_adna, chr1 and chr21 accuracy from the cached runs (the full chr1 sets
# have their own baseline: bench/chr1/run_bwa.sh). BWA_RETIME=1 re-times bwa.
#
# RESCORE=1 rebuilds the rows of STEP from its stored runs (OUT/runs/STEP) without aligning again.
# Environment: OUT [work/steps], THREADS [4], REPS [2], KIND [step | check | mode], DATASETS (rCRS sets
# [vi_dhigh vi_extreme vi_ssextreme ch_extreme perfect_vi_*]; "" = none), CHR21 [1], CHR1 [1], CHR1_THREADS [6],
# CHR1_REPS [1], CHR1_MOLECULES [15000], CHR1_DAMAGES [none dhigh extreme ssextreme], HG38 [0], HG38_THREADS [6],
# HG38_REPS [1], HG38_MOLECULES [20000], HG38_DAMAGES [as chr1], HG38_IDX [data/ref/hg38_full/hg38_primary.brewery],
# HG38_REF [data/ref/hg38_full/hg38_primary.fa], EVAL_JOBS [6], REPORT [docs/STEPS.md],
# SS_EXTRA [""]: options added for the single-stranded sets only (*ssextreme*, e.g. --ss-library).
# The binary is copied to OUT/bin/<sha> first, so rebuilding it during a run does not matter; the
# index is built with that binary once per sha in OUT/idx/<sha>.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ $# -ge 1 ] || { sed -n '2,8p' "$0" >&2; exit 2; }
STEP=$1; shift
BIN_IN=$(realpath -m "${1:-$ROOT/build/brewery}"); [ $# -ge 1 ] && shift
EXTRA=("$@")
OUT=$(realpath -m "${OUT:-$ROOT/work/steps}")
THREADS=${THREADS:-4}
REPS=${REPS:-2}
KIND=${KIND:-step}
CHR21=${CHR21:-1}
CHR1=${CHR1:-1}
CHR1_THREADS=${CHR1_THREADS:-6}
CHR1_REPS=${CHR1_REPS:-1}
CHR1_MOLECULES=${CHR1_MOLECULES:-15000}
CHR1_DAMAGES=${CHR1_DAMAGES:-none dhigh extreme ssextreme}
HG38=${HG38:-0}
HG38_THREADS=${HG38_THREADS:-6}
HG38_REPS=${HG38_REPS:-1}
HG38_MOLECULES=${HG38_MOLECULES:-20000}
HG38_DAMAGES=${HG38_DAMAGES:-$CHR1_DAMAGES}
EVAL_JOBS=${EVAL_JOBS:-6}
REPORT=$(realpath -m "${REPORT:-$ROOT/docs/STEPS.md}")
DATASETS=${DATASETS-"vi_dhigh vi_extreme vi_ssextreme ch_extreme perfect_vi_dhigh perfect_vi_dmid perfect_vi_extreme perfect_vi_none perfect_vi_single perfect_vi_ssextreme"}
SIMDIR=$ROOT/data/sim/rcrs
BWA_RES=$ROOT/work/rcrs_bench/results/bwa_adna
RREF=$ROOT/data/ref/rCRS/rCRS.fa
CREF=$ROOT/data/ref/hg38_chr21/chr21.fa
CREADS=$ROOT/work/baseline/chr21_n200000/dmg_all.fq
C1SIM=$ROOT/data/sim/chr1
C1REF=$ROOT/data/ref/hg38_chr1/chr1.fa
H38SIM=$ROOT/data/sim/hg38
H38REF=$(realpath -m "${HG38_REF:-$ROOT/data/ref/hg38_full/hg38_primary.fa}")
H38IDX=$(realpath -m "${HG38_IDX:-$ROOT/data/ref/hg38_full/hg38_primary.brewery}")
NCHR21=20000
BASE_OPTS=(-n 0.01 -o 2 -l 16500)
# BREWERY_BASE=0 leaves bwa's aDNA options out of the brewery command (a mode row whose preset sets them,
# e.g. --fast, which an explicit -n would override); bwa always runs with them.
BREWERY_OPTS=("${BASE_OPTS[@]}")
[ "${BREWERY_BASE:-1}" = 1 ] || BREWERY_OPTS=()
OPTS_STR="${BREWERY_OPTS[*]}${EXTRA[*]:+${BREWERY_OPTS[*]:+ }${EXTRA[*]}}"
# shellcheck disable=SC2206
SS_EXTRA=(${SS_EXTRA:-})
# the label says when the damage model is the binary's default estimate (no damage option, no --bwa-compat)
case " $OPTS_STR " in
  *" --damage "* | *" --damage="* | *" --damage-decay"* | *" --damage-floor"* | *" --bwa-compat"*) ;;
  *) OPTS_STR+="${OPTS_STR:+ }[damage: estimated by default]" ;;
esac
[ ${#SS_EXTRA[@]} -eq 0 ] || OPTS_STR+=" (ss sets: ${SS_EXTRA[*]})"
extra_of() { case $1 in *ssextreme*) echo "${SS_EXTRA[*]}" ;; esac; }
PY="python3 -I"
STEPS_PY=$ROOT/bench/steps.py
TIME=/usr/bin/time

[ -x "$BIN_IN" ] || { echo "[run_steps] no brewery binary at $BIN_IN" >&2; exit 2; }
[[ $STEP =~ ^[A-Za-z0-9_.+=-]+$ ]] || { echo "[run_steps] STEP_LABEL may use letters, digits and _ . + = - only" >&2; exit 2; }
case $KIND in step | check | mode) ;; *) echo "[run_steps] KIND must be step, check or mode" >&2; exit 2 ;; esac
for d in $DATASETS; do [ -s "$SIMDIR/$d/reads.bam" ] || { echo "[run_steps] missing $SIMDIR/$d/reads.bam" >&2; exit 2; }; done
[ "$CHR21" != 1 ] || [ -s "$CREADS" ] || { echo "[run_steps] missing $CREADS (bench/run_baseline.sh)" >&2; exit 2; }
if [ "$CHR1" = 1 ]; then
  for dm in $CHR1_DAMAGES; do [ -s "$C1SIM/vi_$dm/reads.bam" ] || { echo "[run_steps] missing $C1SIM/vi_$dm/reads.bam (bench/chr1/simulate.sh)" >&2; exit 2; }; done
  [ -s "$C1REF.sa" ] || { echo "[run_steps] missing the bwa index of $C1REF (bench/chr1/prepare.sh)" >&2; exit 2; }
fi
if [ "$HG38" = 1 ]; then
  for dm in $HG38_DAMAGES; do [ -s "$H38SIM/vi_$dm/reads.bam" ] || { echo "[run_steps] missing $H38SIM/vi_$dm/reads.bam (bench/hg38/simulate.sh)" >&2; exit 2; }; done
  [ -s "$H38REF.sa" ] || { echo "[run_steps] missing the bwa index of $H38REF" >&2; exit 2; }
  [ -s "$H38IDX.rysa" ] || { echo "[run_steps] missing the brewery index $H38IDX (bench/hg38/index.sh)" >&2; exit 2; }
fi

log() { echo "[run_steps] $(date +%T) $*" >&2; }
# timed TIMEFILE cmd...: GNU time line "wall user sys maxrss_kb"
timed() { local tf=$1; shift; $TIME -f "%e %U %S %M" -o "$tf" "$@"; }
# sum several time files into one (wall, user, sys summed; max RSS)
sum_times() {  # out in...
  local out=$1; shift
  cat "$@" | awk '{w+=$1; u+=$2; s+=$3; if ($4>m) m=$4} END{printf "%.2f %.2f %.2f %d\n", w, u, s, m}' > "$out"
}
# body of a SAM without @PG lines (they carry the command line)
sam_md5() { grep -v '^@PG' "$1" | md5sum | cut -c1-32; }

mkdir -p "$OUT/bin" "$OUT/idx" "$OUT/data" "$OUT/runs"
SHA=$(sha256sum "$BIN_IN" | cut -c1-12)
BIN=$OUT/bin/$SHA.brewery
[ -x "$BIN" ] || cp "$BIN_IN" "$BIN"
IDX=$OUT/idx/$SHA
log "step $STEP ($KIND): $BIN_IN (sha $SHA), options: $OPTS_STR"

# ---- index (once per binary)
mkdir -p "$IDX"
if [ ! -e "$IDX/.done_rCRS" ]; then
  log "indexing rCRS"
  "$BIN" index -p "$IDX/rCRS" "$RREF" > "$IDX/index_rCRS.log" 2>&1 && touch "$IDX/.done_rCRS"
fi
if [ "$CHR21" = 1 ] && [ ! -e "$IDX/.done_chr21" ]; then
  log "indexing chr21"
  timed "$IDX/index_chr21.time" "$BIN" index -p "$IDX/chr21" "$CREF" > "$IDX/index_chr21.log" 2>&1 && touch "$IDX/.done_chr21"
fi
if [ "$CHR1" = 1 ] && [ ! -e "$IDX/.done_chr1" ]; then
  log "indexing chr1"
  timed "$IDX/index_chr1.time" "$BIN" index -p "$IDX/chr1" "$C1REF" > "$IDX/index_chr1.log" 2>&1 && touch "$IDX/.done_chr1"
fi
# index build table (OUT/index.tsv: one row per binary and reference; bwa from bench/chr1/prepare.sh)
index_row() {  # label ref timefile files...
  local label=$1 ref=$2 tf=$3; shift 3
  [ -s "$tf" ] || return 0
  printf "%s\t%s\t%s\t%s\n" "$label" "$ref" "$(awk '{printf "%.1f\t%.1f\t%.0f", $1, $2 + $3, $4 / 1024}' "$tf")" \
    "$(du -cbL "$@" | awk 'END{printf "%.0f", $1 / 1048576}')"
}
{
  [ -s "$OUT/index.tsv" ] && awk -F'\t' -v L="$SHA" 'NR > 1 && $1 != L && $1 != "bwa" && $2 != "hg38"' "$OUT/index.tsv"
  index_row "$SHA" chr21 "$IDX/index_chr21.time" "$IDX"/chr21.*
  index_row "$SHA" chr1 "$IDX/index_chr1.time" "$IDX"/chr1.*
  index_row bwa chr1 "$(dirname "$C1REF")/bwa_index.time" "$C1REF".{amb,ann,bwt,pac,sa}
  # hg38: the prebuilt index (bench/hg38/index.sh writes <dir>/brewery_index.{time,bin}), files counted once
  # each even where the .pac/.ann/.amb are hard links to bwa's
  if [ -s "$H38IDX.rysa" ]; then
    index_row "$(cat "$(dirname "$H38IDX")/brewery_index.bin" 2>/dev/null || echo prebuilt)" hg38 "$(dirname "$H38IDX")/brewery_index.time" "$H38IDX".{amb,ann,pac,rybwt,rysa,ryhi}
    index_row bwa hg38 "$(dirname "$H38REF")/bwa_index.time" "$H38REF".{amb,ann,bwt,pac,sa}
  fi
} > "$OUT/index.tsv.new"
{ printf "bin\tref\twall_s\tcpu_s\trss_mb\tsize_mb\n"; cat "$OUT/index.tsv.new"; } > "$OUT/index.tsv"; rm -f "$OUT/index.tsv.new"

# ---- chr21 reads (fixed): first 20,000 reads, split by source
if [ "$CHR21" = 1 ] && [ ! -s "$OUT/data/chr21_contam.fq" ]; then
  head -n $((4 * NCHR21)) "$CREADS" > "$OUT/data/chr21_all.fq"
  awk 'NR%4==1{k=($0 ~ /^@[^:]*:hum:/)} k' "$OUT/data/chr21_all.fq" > "$OUT/data/chr21_endo.fq"
  awk 'NR%4==1{k=($0 !~ /^@[^:]*:hum:/)} k' "$OUT/data/chr21_all.fq" > "$OUT/data/chr21_contam.fq"
  rm -f "$OUT/data/chr21_all.fq"
fi
CHR21_SETS=""
[ "$CHR21" = 1 ] && CHR21_SETS="endo contam"

# ---- chr1 reads (fixed): the reads of the first CHR1_MOLECULES molecules of the shuffled pool
# (frags_vi/frags.tsv.gz order), the same molecules at every damage level
CHR1_SETS=""
C1DATA=$OUT/data/chr1_m$CHR1_MOLECULES
if [ "$CHR1" = 1 ]; then
  mkdir -p "$C1DATA"
  [ -s "$C1DATA/ids.txt" ] || zcat "$C1SIM/frags_vi/frags.tsv.gz" | awk -v n="$CHR1_MOLECULES" 'NR > 1 && NR <= n + 1 {print $1}' > "$C1DATA/ids.txt"
  for dm in $CHR1_DAMAGES; do
    CHR1_SETS+=" chr1_vi_$dm"
    if [ ! -s "$C1DATA/vi_$dm.bam" ]; then
      samtools view -h "$C1SIM/vi_$dm/reads.bam" | awk -F'\t' 'NR == FNR {k[$1]; next} /^@/ || ($1 in k)' "$C1DATA/ids.txt" - \
        | samtools view -b -o "$C1DATA/vi_$dm.bam.tmp" - && mv "$C1DATA/vi_$dm.bam.tmp" "$C1DATA/vi_$dm.bam"
    fi
  done
fi
# ---- hg38 reads (fixed): like chr1, then split into the endogenous and the decoy reads (by molecule source)
HG38_SETS=""
H38DATA=$OUT/data/hg38_m$HG38_MOLECULES
if [ "$HG38" = 1 ]; then
  mkdir -p "$H38DATA"
  [ -s "$H38DATA/ids.txt" ] || zcat "$H38SIM/frags_vi/frags.tsv.gz" | awk -v n="$HG38_MOLECULES" 'NR > 1 && NR <= n + 1 {print $1}' > "$H38DATA/ids.txt"
  for dm in $HG38_DAMAGES; do
    HG38_SETS+=" hg38_vi_${dm}_endo hg38_vi_${dm}_decoy"
    if [ ! -s "$H38DATA/vi_${dm}_decoy.bam" ]; then
      for part in endo decoy; do
        samtools view -h "$H38SIM/vi_$dm/reads.bam" | awk -F'\t' -v part="$part" 'NR == FNR {k[$1]; next}
            /^@/ {print; next} ($1 in k) && ((part == "endo") == ($1 ~ /^hum_/))' "$H38DATA/ids.txt" - \
          | samtools view -b -o "$H38DATA/vi_${dm}_$part.bam.tmp" - && mv "$H38DATA/vi_${dm}_$part.bam.tmp" "$H38DATA/vi_${dm}_$part.bam"
      done
    fi
  done
fi
ALL_SETS="$HG38_SETS $CHR1_SETS $DATASETS $CHR21_SETS"
nreads() { if [[ $1 == *.bam ]]; then samtools view -c "$1"; else echo $(($(wc -l < "$1") / 4)); fi; }
group_of() { case $1 in hg38_*) echo hg38 ;; chr1_*) echo chr1 ;; perfect_*) echo perfect ;; endo | contam) echo chr21 ;; *) echo rcrs ;; esac; }
input_of() { case $1 in hg38_*) echo "$H38DATA/${1#hg38_}.bam" ;; chr1_*) echo "$C1DATA/${1#chr1_}.bam" ;; endo | contam) echo "$OUT/data/chr21_$1.fq" ;; *) echo "$SIMDIR/$1/reads.bam" ;; esac; }
index_of() { case $1 in hg38_*) echo "$H38IDX" ;; chr1_*) echo "$IDX/chr1" ;; endo | contam) echo "$IDX/chr21" ;; *) echo "$IDX/rCRS" ;; esac; }
ref_of() { case $1 in hg38_*) echo "$H38REF" ;; chr1_*) echo "$C1REF" ;; endo | contam) echo "$CREF" ;; *) echo "$RREF" ;; esac; }
truth_of() { case $1 in hg38_*) local d=${1#hg38_}; echo "$H38SIM/${d%_*}/truth.tsv.gz" ;; *) echo "$C1SIM/${1#chr1_}/truth.tsv.gz" ;; esac; }
threads_of() { case $1 in hg38_*) echo "$HG38_THREADS" ;; chr1_*) echo "$CHR1_THREADS" ;; *) echo "$THREADS" ;; esac; }
reps_of() { case $1 in hg38_*) echo "$HG38_REPS" ;; chr1_*) echo "$CHR1_REPS" ;; *) echo "$REPS" ;; esac; }
# accuracy classes of a dataset: endogenous and decoy sources
classes_of() { case $1 in hg38_* | chr1_*) echo "--endo hum --fp ccoli,ecoli,rnd" ;; endo | contam) echo "--endo hum --fp bac,rnd" ;; *) echo "--endo mt --fp bact" ;; esac; }

# ---- bwa reference rows (once per dataset; BWA_RETIME=1 re-times all)
BWA_DIR=$OUT/bwa
[ "${BWA_RETIME:-0}" = 1 ] && rm -rf "$BWA_DIR"
mkdir -p "$BWA_DIR"
if [ -e "$BWA_DIR/.done" ]; then  # cache of an older harness: one marker for every dataset
  for w in "$BWA_DIR"/*/; do [ -s "$w/rep$REPS.time" ] && touch "$w/.done"; done
  rm -f "$BWA_DIR/.done"
fi
# bwa_bam REF BAM DIR REP THREADS [SAMDIR]: aln -b -0 + samse, and for pairs aln -b -1/-2 + sampe;
# writes DIR/rep<REP>.time and, with SAMDIR, the SAM records to SAMDIR/aln.sam
bwa_bam() {
  local ref=$1 bam=$2 w=$3 rep=$4 thr=$5 sam=${6:-} se=/dev/null pe=/dev/null
  [ -n "$sam" ] && se=$w/se.sam && pe=$w/pe.sam
  timed "$w/r$rep.aln_se" bwa aln -t "$thr" "${BASE_OPTS[@]}" -b -0 "$ref" "$bam" > "$w/se.sai" 2> "$w/aln.log"
  timed "$w/r$rep.samse" bwa samse "$ref" "$w/se.sai" "$bam" > "$se" 2>> "$w/aln.log"
  local parts=("$w/r$rep.aln_se" "$w/r$rep.samse")
  if [ "$(samtools view -c -f 0x41 "$bam")" -gt 0 ]; then
    timed "$w/r$rep.aln_r1" bwa aln -t "$thr" "${BASE_OPTS[@]}" -b -1 "$ref" "$bam" > "$w/r1.sai" 2>> "$w/aln.log"
    timed "$w/r$rep.aln_r2" bwa aln -t "$thr" "${BASE_OPTS[@]}" -b -2 "$ref" "$bam" > "$w/r2.sai" 2>> "$w/aln.log"
    timed "$w/r$rep.sampe" bwa sampe "$ref" "$w/r1.sai" "$w/r2.sai" "$bam" "$bam" > "$pe" 2>> "$w/aln.log"
    parts+=("$w/r$rep.aln_r1" "$w/r$rep.aln_r2" "$w/r$rep.sampe")
  fi
  sum_times "$w/rep$rep.time" "${parts[@]}"
  rm -f "$w"/*.sai
  if [ -n "$sam" ]; then
    { cat "$w/se.sam"; [ -s "$w/pe.sam" ] && grep -v '^@' "$w/pe.sam"; } > "$w/aln.sam" || true
    rm -f "$w/se.sam" "$w/pe.sam"
  fi
}
for d in $ALL_SETS; do
  w=$BWA_DIR/$d
  [ -e "$w/.done" ] && continue
  log "timing bwa on $d (once)"
  rm -rf "$w"; mkdir -p "$w"
  for rep in $(seq 1 "$(reps_of "$d")"); do
    case $(group_of "$d") in
      chr21)
        fq=$(input_of "$d")
        timed "$w/r$rep.aln" bwa aln -t "$THREADS" "${BASE_OPTS[@]}" "$CREF" "$fq" > "$w/se.sai" 2> "$w/aln.log"
        timed "$w/r$rep.samse" bwa samse "$CREF" "$w/se.sai" "$fq" > "$w/aln.sam" 2>> "$w/aln.log"
        sum_times "$w/rep$rep.time" "$w/r$rep.aln" "$w/r$rep.samse"
        rm -f "$w/se.sai" ;;
      chr1 | hg38) bwa_bam "$(ref_of "$d")" "$(input_of "$d")" "$w" "$rep" "$(threads_of "$d")" "$w" ;;
      *) bwa_bam "$RREF" "$(input_of "$d")" "$w" "$rep" "$THREADS" ;;
    esac
  done
  case $(group_of "$d") in
    chr21) $PY "$STEPS_PY" chr21-eval "$w/aln.sam" "$w/per_read.tsv.gz" ;;
    chr1 | hg38)
      $PY "$ROOT/bench/eval_gargammel.py" --truth "$(truth_of "$d")" "$w/aln.sam" --dataset "$d" --aligner bwa_adna --endo hum \
        --tol 10 --expect-n "$(nreads "$(input_of "$d")")" --reads "$(input_of "$d")" --per-read "$w/per_read.tsv.gz" > "$w/report.txt"
      samtools view -b -o "$w/aln.bam" "$w/aln.sam" && rm -f "$w/aln.sam" ;;
  esac
  touch "$w/.done"
done
# bwa rows (rebuilt every run: cheap, and follows changes of the metrics)
{
  $PY "$STEPS_PY" row --header
  for d in $ALL_SETS; do
    case $(group_of "$d") in
      rcrs | perfect) pr=$BWA_RES/$d/per_read.tsv.gz ;;
      *) pr=$BWA_DIR/$d/per_read.tsv.gz ;;
    esac
    # shellcheck disable=SC2046
    $PY "$STEPS_PY" row --step bwa_adna --kind bwa --group "$(group_of "$d")" --dataset "$d" \
      --bin "bwa $(bwa 2>&1 | awk '/^Version/{print $2}')" --opts "${BASE_OPTS[*]}" --threads "$(threads_of "$d")" \
      --reads "$(nreads "$(input_of "$d")")" --times "$BWA_DIR/$d"/rep*.time --per-read "$pr" --bwa-per-read "$pr" $(classes_of "$d")
  done
} > "$BWA_DIR/rows.tsv"
$PY "$STEPS_PY" merge "$OUT/steps.tsv" "$BWA_DIR/rows.tsv"

# ---- BreWeRY runs (RESCORE=1: keep the stored runs of STEP, only rebuild its rows from them)
RUN=$OUT/runs/$STEP
t0=$(date +%s)
if [ "${RESCORE:-0}" = 1 ]; then
  [ -s "$RUN/rows.tsv" ] || { echo "[run_steps] RESCORE: no stored runs in $RUN" >&2; exit 2; }
else
# only the datasets of this run are replaced: a run on some groups (e.g. CHR21=0 DATASETS="") keeps the
# step's stored runs of the others, so RESCORE=1 can still rebuild every row of the step
mkdir -p "$RUN"
for d in $ALL_SETS; do rm -rf "${RUN:?}/$d"; done
{
  [ -s "$RUN/machine.txt" ] && echo "----"
  echo "date: $(date -Is)"; echo "host: $(hostname)"; echo "uptime: $(uptime)"
  echo "binary: $BIN_IN (sha256 $SHA)"; echo "options: -t $THREADS (chr1: -t $CHR1_THREADS, hg38: -t $HG38_THREADS) $OPTS_STR"
  echo "datasets: $ALL_SETS"; echo "repetitions: $REPS (chr1: $CHR1_REPS, hg38: $HG38_REPS)"
} >> "$RUN/machine.txt"
MAXREPS=$((REPS > CHR1_REPS ? REPS : CHR1_REPS)); MAXREPS=$((MAXREPS > HG38_REPS ? MAXREPS : HG38_REPS))
for rep in $(seq 1 "$MAXREPS"); do
  for d in $ALL_SETS; do
    [ "$rep" -le "$(reps_of "$d")" ] || continue
    mkdir -p "$RUN/$d"
    # shellcheck disable=SC2046
    timed "$RUN/$d/rep$rep.time" "$BIN" aln -t "$(threads_of "$d")" "${BREWERY_OPTS[@]}" "${EXTRA[@]}" $(extra_of "$d") "$(index_of "$d")" "$(input_of "$d")" \
      > "$RUN/$d/rep$rep.sam" 2> "$RUN/$d/rep$rep.log"
    if [ "$rep" -gt 1 ]; then
      if [ "$(sam_md5 "$RUN/$d/rep$rep.sam")" = "$(sam_md5 "$RUN/$d/rep1.sam")" ]; then echo yes; else echo NO; fi > "$RUN/$d/identical"
      rm -f "$RUN/$d/rep$rep.sam"
    fi
    log "rep $rep $d: $(cat "$RUN/$d/rep$rep.time")"
  done
done
log "alignments done in $(( $(date +%s) - t0 )) s; scoring"

# ---- scoring (parallel, after all timed runs)
score() {  # dataset
  local d=$1 w=$RUN/$1
  case $(group_of "$d") in
    chr21) $PY "$STEPS_PY" chr21-eval "$w/rep1.sam" "$w/per_read.tsv.gz" ;;
    chr1 | hg38) $PY "$ROOT/bench/eval_gargammel.py" --truth "$(truth_of "$d")" "$w/rep1.sam" --dataset "$d" --aligner "$STEP" --endo hum \
         --tol 10 --expect-n "$(nreads "$(input_of "$d")")" --reads "$(input_of "$d")" --per-read "$w/per_read.tsv.gz" > "$w/report.txt" ;;
    *) $PY "$ROOT/bench/eval_gargammel.py" --truth "$SIMDIR/$d/truth.tsv.gz" "$w/rep1.sam" --dataset "$d" --aligner "$STEP" \
         --tol 10 --expect-n "$(samtools view -c "$SIMDIR/$d/reads.bam")" --reads "$SIMDIR/$d/reads.bam" \
         --per-read "$w/per_read.tsv.gz" > "$w/report.txt" ;;
  esac
  samtools view -b -o "$w/rep1.bam" "$w/rep1.sam" && rm -f "$w/rep1.sam"
}
export -f score group_of truth_of input_of nreads
export RUN PY STEPS_PY ROOT SIMDIR STEP C1SIM C1DATA H38SIM H38DATA OUT
printf '%s\n' $ALL_SETS | xargs -P "$EVAL_JOBS" -I{} bash -c 'score "$@"' _ {}
fi

{
  $PY "$STEPS_PY" row --header
  for d in $ALL_SETS; do
    case $(group_of "$d") in
      rcrs | perfect) bpr=$BWA_RES/$d/per_read.tsv.gz ;;
      *) bpr=$BWA_DIR/$d/per_read.tsv.gz ;;
    esac
    [ -s "$RUN/$d/records.md5" ] || samtools view "$RUN/$d/rep1.bam" | md5sum | cut -c1-32 > "$RUN/$d/records.md5"
    $PY "$STEPS_PY" row --step "$STEP" --kind "$KIND" --records "$(cat "$RUN/$d/records.md5")" --group "$(group_of "$d")" --dataset "$d" --bin "$SHA" \
      --opts="$OPTS_STR" --threads "$(threads_of "$d")" --reads "$(nreads "$(input_of "$d")")" --times "$RUN/$d"/rep*.time \
      --log "$RUN/$d/rep1.log" --per-read "$RUN/$d/per_read.tsv.gz" --bwa-per-read "$bpr" $(classes_of "$d") --identical "$(cat "$RUN/$d/identical" 2>/dev/null || echo -)"
  done
} > "$RUN/rows.new.tsv"
$PY "$STEPS_PY" merge "$RUN/rows.tsv" "$RUN/rows.new.tsv"  # keyed: the step's rows of other datasets stay
$PY "$STEPS_PY" merge "$OUT/steps.tsv" "$RUN/rows.new.tsv"
rm -f "$RUN/rows.new.tsv"
$PY "$STEPS_PY" report "$OUT/steps.tsv" "$REPORT" --index "$OUT/index.tsv" --chr1-molecules "$CHR1_MOLECULES" --chr1-reps "$CHR1_REPS" \
  --hg38-molecules "$HG38_MOLECULES" --hg38-reps "$HG38_REPS"
log "done in $(( $(date +%s) - t0 )) s: $OUT/steps.tsv, $REPORT"

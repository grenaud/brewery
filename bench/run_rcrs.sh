#!/usr/bin/env bash
# run_rcrs.sh -- rCRS gargammel/leeHom benchmark: (re)generate the datasets with fixed seeds,
# run an aligner on them, time it and score it against the simulation truth.
#
#   bash bench/run_rcrs.sh                                   # bwa aln, presets "adna default", all datasets
#   ALIGNER=brewery BREWERY_BIN=build/brewery bash bench/run_rcrs.sh
#   ALIGNER=cmd LABEL=mytool ALIGN_CMD='mytool --ref "$REF" "$READS_BAM"' bash bench/run_rcrs.sh
#   DATASETS="vi_dhigh vi_extreme" PRESETS=adna INPUT=fastq bash bench/run_rcrs.sh
#
# Environment (all optional):
#   BREWERY      project root                                   [/home/gabriel/projects/BreWeRY]
#   ALIGNER      bwa | brewery | cmd                            [bwa]
#   PRESETS      bwa only, any of: adna (-n 0.01 -o 2 -l 16500), default (bwa aln defaults),
#                anc (SAFARI's "aln anc": -n 0.02 -o 2 -l 1024)  [adna default]
#   BWA          bwa binary                                     [bwa]
#   BREWERY_BIN  brewery binary (ALIGNER=brewery)               [$BREWERY/build/brewery]
#   BREWERY_OPTS options for `brewery aln`                      [-n 0.01 -o 2 -l 16500]
#                (`brewery index -p $RESULTS/<label>/index/<ref> $REF` runs once per label)
#                No damage option = the binary's default: since 8fee691 the damage model estimated
#                from each input (per dataset; with INPUT=fastq separately for the merged reads and
#                for the pairs). Add --damage 0.3 for the fixed default model (with a LABEL of its
#                own): the BreWeRY results of docs/STATUS.md section 4 are fixed-model runs.
#   ALIGN_CMD    ALIGNER=cmd: bash command writing SAM/BAM to stdout; it sees $REF $READS_BAM
#                $MERGED_FQ $R1_FQ $R2_FQ $THREADS $INPUT (with INPUT=fastq it is run twice:
#                once with READS=merged ($MERGED_FQ) and once with READS=pairs ($R1_FQ $R2_FQ))
#   LABEL        result label (default: bwa_<preset> / brewery / custom)
#   INPUT        bam | fastq: give the aligner data/sim/rcrs/<ds>/reads.bam (merged reads + pairs
#                in one unaligned BAM) or merged.fq.gz + r1.fq.gz/r2.fq.gz       [bam]
#   DATASETS     dataset names under $SIMDIR             [all vi_*, ch_* and perfect_vi_* found]
#   SIMDIR       datasets directory                             [$BREWERY/data/sim/rcrs]
#   SIM          1 = run bench/rcrs/simulate.sh first (only builds what is missing unless FORCE=1) [1]
#   THREADS      aligner threads                                [8]
#   RESULTS      results root                                   [$BREWERY/work/rcrs_bench/results]
#   BASELINE     label to compare against read by read (compare.txt)   [bwa_adna]
#   BASELINE_DIR results root holding $BASELINE/<dataset>/per_read.tsv.gz      [$RESULTS]
#   TOL          placement tolerance in bp for eval_gargammel.py        [10]
#   EVAL_ONLY    1 = do not align; re-score the existing $RESULTS/<label>/<dataset>/aln.bam
#                (labels from ALIGNER/PRESETS/LABEL as usual; implies SIM=0)   [0]
#   ENDO         endogenous source(s) of the truth files (eval_gargammel.py --endo)  [mt]
#   SUMMARY      1 = write $RESULTS/summary.md (bench/rcrs/summarize.py: rCRS sources only)  [1]
#   (chr1 benchmark: SIMDIR=data/sim/chr1 REF=data/ref/hg38_chr1/chr1.fa ENDO=hum SUMMARY=0 SIM=0,
#    see bench/chr1/run_bwa.sh)
#
# Output: $RESULTS/<label>/<dataset>/{aln.sam|aln.bam, report.txt, counts.tsv, per_read.tsv.gz,
#         time_*.txt (/usr/bin/time -v), compare.txt}, $RESULTS/<label>/timings.tsv,
#         $RESULTS/summary.md (all labels found under $RESULTS) and $RESULTS/summary_*.tsv.
set -euo pipefail

BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
ALIGNER=${ALIGNER:-bwa}
PRESETS=${PRESETS:-adna default}
BWA=${BWA:-bwa}
BREWERY_BIN=${BREWERY_BIN:-$BREWERY/build/brewery}
BREWERY_OPTS=${BREWERY_OPTS:--n 0.01 -o 2 -l 16500}
INPUT=${INPUT:-bam}
SIMDIR=$(realpath -m "${SIMDIR:-$BREWERY/data/sim/rcrs}")
SIM=${SIM:-1}
THREADS=${THREADS:-8}
RESULTS=$(realpath -m "${RESULTS:-$BREWERY/work/rcrs_bench/results}")
BASELINE=${BASELINE:-bwa_adna}
BASELINE_DIR=$(realpath -m "${BASELINE_DIR:-$RESULTS}")
TOL=${TOL:-10}
EVAL_ONLY=${EVAL_ONLY:-0}
REF=${REF:-$BREWERY/data/ref/rCRS/rCRS.fa}
ENDO=${ENDO:-mt}
SUMMARY=${SUMMARY:-1}
BENCH=$BREWERY/bench
TIME=/usr/bin/time
PY="python3 -I"

if [ "$SIM" = 1 ] && [ "$EVAL_ONLY" != 1 ]; then OUT=$SIMDIR bash "$BENCH/rcrs/simulate.sh"; fi
if [ -z "${DATASETS:-}" ]; then
  DATASETS=$(for d in "$SIMDIR"/*/; do n=$(basename "$d"); [ -s "$d/truth.tsv.gz" ] && [ -s "$d/reads.bam" ] && echo "$n"; done | sort -t_ -k1,1r -k2 | tr '\n' ' ')
fi
[ -n "$DATASETS" ] || { echo "[run_rcrs] no datasets in $SIMDIR" >&2; exit 1; }
[ -s "$REF.bwt" ] || bash "$BENCH/rcrs/prepare_sources.sh"

# /usr/bin/time -v wrapper: tim <tag> cmd...   (stdout of cmd untouched)
tim() { local tag=$1; shift; echo "+ $*" >> cmd.log; $TIME -v -o "time_$tag.txt" "$@"; }

# append "<label> <dataset> <step> wall user sys maxrss_kb" parsed from time_*.txt to timings.tsv
record_times() {  # label dataset
  local f
  for f in time_*.txt; do
    [ -e "$f" ] || continue
    awk -v L="$1" -v D="$2" -v S="${f#time_}" 'BEGIN{sub(/\.txt$/,"",S)}
      /User time \(seconds\)/{u=$NF} /System time \(seconds\)/{s=$NF} /Maximum resident set size/{m=$NF}
      /Elapsed \(wall clock\)/{n=split($NF,a,":"); w=0; for(i=1;i<=n;i++) w=w*60+a[i]}
      END{printf "%s\t%s\t%s\t%.2f\t%.2f\t%.2f\t%d\n", L, D, S, w, u, s, m}' "$f"
  done
}

# concatenate SAM/BAM outputs into one SAM (header of the first)
to_sam() {  # out in1 [in2 ...]
  local out=$1 first=1 f; shift
  : > "$out"
  for f in "$@"; do
    [ -s "$f" ] || continue
    if [ "$(head -c2 "$f" | od -An -tx1 | tr -d ' ')" = "1f8b" ]; then
      if [ $first = 1 ]; then samtools view -h "$f" >> "$out"; else samtools view "$f" >> "$out"; fi
    else
      if [ $first = 1 ]; then cat "$f" >> "$out"; else grep -v '^@' "$f" >> "$out" || true; fi
    fi
    first=0
  done
}

align_bwa() {  # preset dataset_dir  -> aln.sam
  local opts d=$2 npe
  case $1 in
    adna) opts="-n 0.01 -o 2 -l 16500" ;;
    default) opts="" ;;
    anc) opts="-n 0.02 -o 2 -l 1024" ;;
    *) echo "unknown bwa preset $1" >&2; exit 1 ;;
  esac
  npe=$(samtools view -c -f 0x41 "$d/reads.bam")
  if [ "$INPUT" = bam ]; then
    # bwa aln -b: -0 = records without READ1/READ2 (merged), -1/-2 = mates; samse/sampe re-read the BAM
    tim aln_se $BWA aln -t "$THREADS" $opts -b -0 "$REF" "$d/reads.bam" > se.sai 2> aln_se.log
    tim samse $BWA samse "$REF" se.sai "$d/reads.bam" > se.sam 2> samse.log
    if [ "$npe" -gt 0 ]; then
      tim aln_r1 $BWA aln -t "$THREADS" $opts -b -1 "$REF" "$d/reads.bam" > r1.sai 2> aln_r1.log
      tim aln_r2 $BWA aln -t "$THREADS" $opts -b -2 "$REF" "$d/reads.bam" > r2.sai 2> aln_r2.log
      tim sampe $BWA sampe "$REF" r1.sai r2.sai "$d/reads.bam" "$d/reads.bam" > pe.sam 2> sampe.log
    fi
  else
    tim aln_se $BWA aln -t "$THREADS" $opts "$REF" "$d/merged.fq.gz" > se.sai 2> aln_se.log
    tim samse $BWA samse "$REF" se.sai "$d/merged.fq.gz" > se.sam 2> samse.log
    if [ "$npe" -gt 0 ]; then
      tim aln_r1 $BWA aln -t "$THREADS" $opts "$REF" "$d/r1.fq.gz" > r1.sai 2> aln_r1.log
      tim aln_r2 $BWA aln -t "$THREADS" $opts "$REF" "$d/r2.fq.gz" > r2.sai 2> aln_r2.log
      tim sampe $BWA sampe "$REF" r1.sai r2.sai "$d/r1.fq.gz" "$d/r2.fq.gz" > pe.sam 2> sampe.log
    fi
  fi
  to_sam aln.sam se.sam pe.sam
  rm -f se.sai r1.sai r2.sai se.sam pe.sam
}

align_brewery() {  # dataset_dir -> aln.sam
  local d=$1 npe
  npe=$(samtools view -c -f 0x41 "$d/reads.bam")
  if [ "$INPUT" = bam ]; then
    tim aln $BREWERY_BIN aln -t "$THREADS" $BREWERY_OPTS "$BREWERY_IDX" "$d/reads.bam" > aln.out 2> aln.log
    to_sam aln.sam aln.out
  else
    tim aln_se $BREWERY_BIN aln -t "$THREADS" $BREWERY_OPTS "$BREWERY_IDX" "$d/merged.fq.gz" > se.out 2> aln_se.log
    if [ "$npe" -gt 0 ]; then
      tim aln_pe $BREWERY_BIN aln -t "$THREADS" $BREWERY_OPTS "$BREWERY_IDX" "$d/r1.fq.gz" "$d/r2.fq.gz" > pe.out 2> aln_pe.log
    fi
    to_sam aln.sam se.out pe.out
  fi
  rm -f aln.out se.out pe.out
}

align_cmd() {  # dataset_dir -> aln.sam
  local d=$1 npe
  npe=$(samtools view -c -f 0x41 "$d/reads.bam")
  export REF THREADS INPUT READS_BAM="$d/reads.bam" MERGED_FQ="$d/merged.fq.gz" R1_FQ="$d/r1.fq.gz" R2_FQ="$d/r2.fq.gz"
  if [ "$INPUT" = bam ]; then
    READS=all tim aln bash -c "$ALIGN_CMD" > aln.out 2> aln.log
    to_sam aln.sam aln.out
  else
    READS=merged tim aln_se bash -c "$ALIGN_CMD" > se.out 2> aln_se.log
    if [ "$npe" -gt 0 ]; then READS=pairs tim aln_pe bash -c "$ALIGN_CMD" > pe.out 2> aln_pe.log; fi
    to_sam aln.sam se.out pe.out
  fi
  rm -f aln.out se.out pe.out
}

# score aln.sam / aln.bam in the current directory against the truth of dataset $2
score_one() {  # label dataset
  local label=$1 ds=$2 d=$SIMDIR/$2 n aln=aln.sam
  [ -s aln.sam ] || aln=aln.bam
  n=$(samtools view -c "$d/reads.bam")
  rm -f counts.tsv
  # --reads: input records missing from the output count as unmapped (fair to aligners that drop them)
  $PY "$BENCH/eval_gargammel.py" --truth "$d/truth.tsv.gz" "$aln" --dataset "$ds" --aligner "$label" \
      --tol "$TOL" --endo "$ENDO" --expect-n "$n" --reads "$d/reads.bam" --counts counts.tsv --per-read per_read.tsv.gz > report.txt
  local base=$BASELINE_DIR/$BASELINE/$ds/per_read.tsv.gz
  if [ "$label" != "$BASELINE" ] && [ -s "$base" ]; then
    $PY "$BENCH/rcrs/compare_reads.py" "$base" per_read.tsv.gz --endo "$ENDO" --names "$BASELINE" "$label" > compare.txt
  fi
}

run_one() {  # label dataset  (aligner chosen by ALIGNER / preset)
  local label=$1 ds=$2 preset=${3:-} d=$SIMDIR/$2 w=$RESULTS/$1/$2
  if [ "$EVAL_ONLY" = 1 ]; then
    # re-score the stored alignments (e.g. after an evaluator change) without re-aligning
    [ -s "$w/aln.bam" ] || [ -s "$w/aln.sam" ] || { echo "[run_rcrs] EVAL_ONLY: no alignments in $w" >&2; return 0; }
    cd "$w"; score_one "$label" "$ds"
  else
    rm -rf "$w"; mkdir -p "$w"; cd "$w"
    case $ALIGNER in
      bwa) align_bwa "$preset" "$d" ;;
      brewery) align_brewery "$d" ;;
      cmd) align_cmd "$d" ;;
    esac
    record_times "$label" "$ds" > timings.tsv
    score_one "$label" "$ds"
    # keep the alignments compact
    samtools view -b -o aln.bam aln.sam && rm -f aln.sam
  fi
  awk -F'\t' -v L="$label" -v D="$ds" '{w+=$4; c+=$5+$6; if($7>m) m=$7} END{printf "[run_rcrs] %-12s %-22s wall %7.2fs cpu %7.2fs maxrss %d KB\n", L, D, w, c, m}' timings.tsv >&2
  grep '^# summary' report.txt | sed 's/^# summary/[run_rcrs]  /' >&2 || true
}

labels=()
case $ALIGNER in
  bwa) for p in $PRESETS; do labels+=("${LABEL:-bwa_$p}:$p"); done ;;
  brewery)
    [ -x "$BREWERY_BIN" ] || { echo "[run_rcrs] BREWERY_BIN=$BREWERY_BIN is not executable" >&2; exit 1; }
    labels+=("${LABEL:-brewery}:") ;;
  cmd)
    [ -n "${ALIGN_CMD:-}" ] || { echo "[run_rcrs] ALIGNER=cmd needs ALIGN_CMD" >&2; exit 1; }
    labels+=("${LABEL:-custom}:") ;;
  *) echo "[run_rcrs] unknown ALIGNER=$ALIGNER" >&2; exit 1 ;;
esac

mkdir -p "$RESULTS"
[ "$EVAL_ONLY" = 1 ] || {
  echo "date: $(date -Is)"; echo "host: $(hostname)"; echo "uptime: $(uptime)"
  lscpu | grep -E 'Model name|^CPU\(s\)' || true
  $BWA 2>&1 | grep -i version || true
  echo "ALIGNER=$ALIGNER PRESETS=$PRESETS INPUT=$INPUT THREADS=$THREADS TOL=$TOL DATASETS=$DATASETS"
  if [ "$ALIGNER" = brewery ]; then echo "BREWERY_BIN=$BREWERY_BIN BREWERY_OPTS=$BREWERY_OPTS"; fi
  if [ "$ALIGNER" = cmd ]; then echo "ALIGN_CMD=$ALIGN_CMD"; fi
} > "$RESULTS/machine_$ALIGNER.txt"

for lp in "${labels[@]}"; do
  label=${lp%%:*}; preset=${lp#*:}
  mkdir -p "$RESULTS/$label"
  # BreWeRY's index lives with its results (index/<ref basename>.*), built once per label
  BREWERY_IDX=$RESULTS/$label/index/$(basename "$REF")
  if [ "$ALIGNER" = brewery ] && [ "$EVAL_ONLY" != 1 ] && [ ! -e "$RESULTS/$label/.indexed" ]; then
    ( cd "$RESULTS/$label" && mkdir -p index && tim index "$BREWERY_BIN" index -p "$BREWERY_IDX" "$REF" > index.log 2>&1 &&
      record_times "$label" index > index_timings.tsv && touch .indexed )
  fi
  for ds in $DATASETS; do run_one "$label" "$ds" "$preset"; done
  cat "$RESULTS/$label"/*/timings.tsv > "$RESULTS/$label/timings.tsv"
done

# summary over every label present under $RESULTS
if [ "$SUMMARY" = 1 ]; then
  $PY "$BENCH/rcrs/summarize.py" --results "$RESULTS" > "$RESULTS/summary.md"
  echo "[run_rcrs] summary: $RESULTS/summary.md" >&2
fi

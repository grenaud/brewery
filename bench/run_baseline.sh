#!/usr/bin/env bash
# run_baseline.sh -- bwa aln baseline for BreWeRY (simulate aDNA reads, time bwa aln, evaluate).
#
# Usage:  bash bench/run_baseline.sh            (defaults: hg38 chr21, 200k molecules, 8 threads)
#         REF=/path/genome.fa N=50000 THREADS=8 OUT=/path/outdir bash bench/run_baseline.sh
#
# Environment variables (all optional):
#   BREWERY      project root                       [/home/gabriel/projects/BreWeRY]
#   REF          reference FASTA (bwa-indexed or will be indexed) [$BREWERY/data/ref/hg38_chr21/chr21.fa]
#   CONTAM       contaminant FASTA for sim_adna.py  [$BREWERY/data/ref/ecoli_k12_mg1655/NC_000913.3.fa]
#   N            number of simulated molecules      [200000]
#   CONTAM_FRAC  fraction of contaminant molecules  [0.3]   (half bacterial, half random sequence)
#   SEED         simulation seed                    [42]
#   THREADS      bwa aln threads                    [8]
#   OUT          output directory                   [$BREWERY/work/baseline/<ref basename>_n<N>]
#   BWA          bwa binary                         [bwa]
#   SKIP_DEFAULT set to 1 to skip the default-parameter bwa aln runs
#   SIM_EXTRA    extra arguments for sim_adna.py (e.g. "--library ss")
#
# Output (in $OUT): reads (*.fq), *.sai, *.sam, logs, timings.tsv, accuracy.tsv, accuracy_*.txt, machine.txt
set -euo pipefail

BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
REF=${REF:-$BREWERY/data/ref/hg38_chr21/chr21.fa}
CONTAM=${CONTAM:-$BREWERY/data/ref/ecoli_k12_mg1655/NC_000913.3.fa}
N=${N:-200000}
CONTAM_FRAC=${CONTAM_FRAC:-0.3}
SEED=${SEED:-42}
THREADS=${THREADS:-8}
BWA=${BWA:-bwa}
SKIP_DEFAULT=${SKIP_DEFAULT:-0}
SIM_EXTRA=${SIM_EXTRA:-}
OUT=${OUT:-$BREWERY/work/baseline/$(basename "$REF" .fa)_n${N}}
BENCH=$BREWERY/bench
TIME=/usr/bin/time
ADNA_OPTS="-n 0.01 -o 2 -l 16500"
DEF_OPTS=""   # bwa aln defaults: -n 0.04 -o 1 -l 32 -k 2

mkdir -p "$OUT"
cd "$OUT"
{
  echo "date: $(date -Is)"; echo "host: $(hostname)"; echo "uptime: $(uptime)"
  lscpu | grep -E 'Model name|^CPU\(s\)|Thread|MHz' || true
  $BWA 2>&1 | grep -i version || true
  echo "REF=$REF N=$N CONTAM_FRAC=$CONTAM_FRAC SEED=$SEED THREADS=$THREADS SIM_EXTRA=$SIM_EXTRA"
} > machine.txt

# ---------------------------------------------------------------- 1. index
if [ ! -s "$REF.bwt" ] || [ ! -s "$REF.sa" ]; then
  if pgrep -f "bwa index.*$(basename "$REF")" > /dev/null; then
    echo "[baseline] a 'bwa index' of $(basename "$REF") is still running; wait for it to finish" >&2; exit 1
  fi
  echo "[baseline] bwa index $REF"
  $TIME -f "%e\t%U\t%S\t%M" -o index_time.tsv $BWA index "$REF" 2> index.log
fi

# ---------------------------------------------------------------- 2. simulate
SIM="python3 -I $BENCH/sim_adna.py --ref $REF --contam-fasta $CONTAM --contam-frac $CONTAM_FRAC -n $N --seed $SEED $SIM_EXTRA"
if [ ! -s dmg_all.fq ]; then
  echo "[baseline] simulating damaged reads"
  $SIM --out dmg_all.fq 2> sim_dmg.log
fi
if [ ! -s nodmg_all.fq ]; then
  echo "[baseline] simulating undamaged reads (same molecules)"
  $SIM --dmg-terminal 0 --dmg-interior 0 --out nodmg_all.fq 2> sim_nodmg.log
fi
# split by source (2nd ':' field of the name)
for src in hum bac rnd; do
  if [ ! -s dmg_$src.fq ]; then
    awk -v s="$src" 'NR%4==1{split($1,a,":"); keep=(a[2]==s)} keep' dmg_all.fq > dmg_$src.fq
  fi
done

# ---------------------------------------------------------------- 3. align + time
[ -s timings.tsv ] || printf "label\tstep\treads\twall_s\tuser_s\tsys_s\tmaxrss_kb\treads_per_wall_s\n" > timings.tsv
run() {  # run LABEL FASTQ "OPTS"
  local label=$1 fq=$2 opts=$3
  local nreads; nreads=$(( $(wc -l < "$fq") / 4 ))
  echo "[baseline] $label: bwa aln -t $THREADS $opts ($nreads reads)"
  $TIME -f "%e\t%U\t%S\t%M" -o $label.aln.time $BWA aln -t $THREADS $opts "$REF" "$fq" > $label.sai 2> $label.aln.log
  $TIME -f "%e\t%U\t%S\t%M" -o $label.samse.time $BWA samse "$REF" $label.sai "$fq" > $label.sam 2> $label.samse.log
  for step in aln samse; do
    local t; t=$(tail -1 $label.$step.time)
    local wall; wall=$(echo "$t" | cut -f1)
    printf "%s\t%s\t%d\t%s\t%s\n" "$label" "$step" "$nreads" "$t" "$(awk -v n=$nreads -v w=$wall 'BEGIN{printf "%.1f", (w>0? n/w : 0)}')" >> timings.tsv
  done
  python3 -I $BENCH/eval_sam.py $label.sam --label $label --tsv accuracy.tsv > accuracy_$label.txt
}

run adna_dmg_all   dmg_all.fq   "$ADNA_OPTS"
run adna_nodmg_all nodmg_all.fq "$ADNA_OPTS"
run adna_dmg_hum   dmg_hum.fq   "$ADNA_OPTS"
run adna_dmg_bac   dmg_bac.fq   "$ADNA_OPTS"
run adna_dmg_rnd   dmg_rnd.fq   "$ADNA_OPTS"
if [ "$SKIP_DEFAULT" != 1 ]; then
  run def_dmg_all   dmg_all.fq   "$DEF_OPTS"
  run def_nodmg_all nodmg_all.fq "$DEF_OPTS"
fi

echo "[baseline] done -> $OUT"
column -t timings.tsv
for f in accuracy_adna_dmg_all.txt accuracy_adna_nodmg_all.txt; do echo "== $f"; head -9 "$f"; done

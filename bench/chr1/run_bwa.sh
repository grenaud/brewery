#!/usr/bin/env bash
# run_bwa.sh -- bwa baseline of the chr1 benchmark on the full datasets (stored like the rCRS
# baseline of bench/run_rcrs.sh): `bwa aln -n 0.01 -o 2 -l 16500 -b -0/-1/-2` + samse/sampe at -t 4
# on data/sim/chr1/<dataset>/reads.bam, scored with bench/eval_gargammel.py (--endo hum).
#
#   bash bench/chr1/run_bwa.sh
#
# Output: work/chr1_bench/results/bwa_adna/<dataset>/{aln.bam, report.txt, counts.tsv,
#         per_read.tsv.gz, time_*.txt, timings.tsv}
set -euo pipefail
BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
export BREWERY SIM=0 SUMMARY=0 ENDO=hum PRESETS=adna ALIGNER=bwa
export SIMDIR=${SIMDIR:-$BREWERY/data/sim/chr1} REF=${REF:-$BREWERY/data/ref/hg38_chr1/chr1.fa}
export RESULTS=${RESULTS:-$BREWERY/work/chr1_bench/results} THREADS=${THREADS:-4}
exec bash "$BREWERY/bench/run_rcrs.sh"

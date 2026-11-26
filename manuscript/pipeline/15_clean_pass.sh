#!/usr/bin/env bash
# 15_clean_pass.sh -- the runs whose times are reported: every method on every dataset, one run at a time,
# on an otherwise idle machine, with every index on local disk.
#
# Earlier runs, made while indexes were being built, are moved to runs_loaded/ (same alignments, since
# the aligners are deterministic for a given input, but times measured under load).
# Local disk cannot hold the indexes of human and giant sequoia at the same time, so they are swapped
# between local disk and fir between the two genomes (00c_park_index.sh); only local indexes are used.
set -uo pipefail
source "$(dirname "$0")/config.sh"
LOG=$P/logs/clean_pass.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
busy() { pgrep -f "01_index.sh|04_simulate.sh|02_mutate.py|bwa index|bowtie2-build|brewery index|00b_free_disk" > /dev/null; }

say "waiting for the substitutions of giant sequoia"
while pgrep -f "02_mutate.py --ref /home/gabriel/Data/Genomes/GCA_007115665" > /dev/null; do sleep 60; done
[ -s "$P/mut/sequoia/sequoia.stats.tsv" ] || { say "sequoia substitutions missing (see mut/sequoia/mutate.log)"; exit 1; }
if [ ! -s "$P/sim/sequoia/sequoia_divhigh_dmghigh/merged.fq.gz" ]; then
  say "simulating the giant sequoia datasets"
  "$PIPE/04_simulate.sh" endo sequoia >> "$P/logs/endo_sequoia.log" 2>&1 || { say "endo sequoia failed"; exit 1; }
  for l in $LEVELS; do for d in $DAMAGES; do
    "$PIPE/04_simulate.sh" data sequoia $l $d >> "$P/logs/sim_sequoia.log" 2>&1 || { say "sim sequoia $l $d failed"; exit 1; }
  done; done
fi
say "waiting for index builds and simulations to finish"
while busy; do sleep 60; done
for g in yeast human sequoia; do
  for ds in $P/sim/$g/${g}_div*_dmg*; do [ -s "$ds/merged.fq.gz" ] || { say "missing $ds/merged.fq.gz"; exit 1; }; done
done
say "machine idle: $(uptime)"

if [ -d "$P/runs" ] && [ ! -d "$P/runs_loaded" ]; then
  mv "$P/runs" "$P/runs_loaded"
  find "$P/runs_loaded" -name out.bam -delete   # alignments are regenerated; per-read evaluations are kept
fi
mkdir -p "$P/runs"

run_genome() {
  local g=$1
  say "start $g: $(uptime | sed 's/.*load/load/'); free disk $(df -h / | awk 'NR==2{print $4}')"
  T=6 "$PIPE/09_run_all.sh" "$g" >> "$P/logs/clean_$g.log" 2>&1
  say "done $g: $(grep -c '^\[map\]' "$P/logs/clean_$g.log") runs, $(grep -c FAILED "$P/logs/clean_$g.log") failed"
}

run_genome yeast

say "swap indexes: sequoia -> fir, human -> local"
for t in bwa brewery; do "$PIPE/00c_park_index.sh" sequoia $t park >> "$LOG" 2>&1 || { say "park sequoia $t failed"; exit 1; }; done
for t in bwa bowtie2 brewery; do "$PIPE/00c_park_index.sh" human $t unpark >> "$LOG" 2>&1 || { say "unpark human $t failed"; exit 1; }; done
run_genome human

if [ ! -s "$P/idx/sequoia/bowtie2/ref.1.bt2l" ]; then
  # the first build of this index was killed by the kernel (out of memory) while the bwa and BreWeRY
  # indexes of giant sequoia were built at the same time; it is rebuilt here, alone, with smaller blocks
  say "building the Bowtie2 index of giant sequoia (alone)"
  THREADS=4 BT2_BUILD_ARGS="--bmaxdivn 16" "$PIPE/01_index.sh" sequoia bowtie2 >> "$P/logs/idx_sequoia_bowtie2.log" 2>&1 \
    || { say "bowtie2-build sequoia failed"; exit 1; }
  say "$(cat "$P/logs/idx_sequoia_bowtie2.log" | tail -1)"
fi
say "swap indexes: human -> fir, sequoia -> local"
for t in bwa bowtie2 brewery; do "$PIPE/00c_park_index.sh" human $t park >> "$LOG" 2>&1 || { say "park human $t failed"; exit 1; }; done
for t in bwa brewery bowtie2; do "$PIPE/00c_park_index.sh" sequoia $t unpark >> "$LOG" 2>&1 || { say "unpark sequoia $t failed"; exit 1; }; done
run_genome sequoia
say "clean pass finished"

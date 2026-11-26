#!/usr/bin/env bash
# 27_single_thread.sh -- Supplement: every main aligner on ONE thread, on subsets of 500,000 merged reads of
# the hg38 datasets of 10 million molecules, so that the comparison of CPU time reflects the algorithms and
# data structures and not the multithreading (the author's request of 2026-11-15).
# Datasets: the three medium-divergence datasets (low, medium and high damage); the reads of the 10M
# datasets are in random order (03_fragments.py combine shuffles the molecules), so the first 500,000
# merged reads are a random subset. They go to sim/hg38/st1_<dataset>/ (merged.fq.gz, and a symlink to
# the full truth: the evaluation only looks at the reads present), the runs to runs/hg38/st1_<dataset>/.
# strobealign indexes the reference on the fly; its indexing cost on one thread is measured once
# (runs/hg38/st1_index/strobealign_index) and subtracted, as for the main runs.
# Waits for 25_tenM.sh to finish, so that each run has the machine to itself. Summary: 28_single_thread.py.
set -uo pipefail
source "$(dirname "$0")/config.sh"
LOG=$P/logs/single_thread.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
N=500000
export T=1
METHODS="brewery brewery_fixed bwa_adna bwa_default bowtie2 strobealign_hry strobealign_hry_as60"
say "waiting for 25_tenM.sh"
while pgrep -f "25_tenM.sh" > /dev/null; do sleep 300; done
say "start: $N reads per subset, T=1, methods: $METHODS"
# The hg38 bwa and bowtie2 indexes were parked on fir (symlinks) to free disk on 2026-11-17: copy them back,
# so that no timed run reads its index through sshfs.
for t in bwa bowtie2; do
  i=$P/idx/hg38/$t
  if [ -L "$i" ]; then
    until [ "$(cat "$P/fir_status" 2> /dev/null)" = up ] && [ $(( $(date +%s) - $(stat -c %Y "$P/fir_status") )) -lt 600 ]; do
      say "fir is not available; waiting"; sleep 600
    done
    src=$(readlink -f "$i")
    rm "$i" && mkdir -p "$i" && rsync -rlt --no-owner --no-group "$src/" "$i/" && say "copied the $t index back from fir" ||
      { say "FAILED to copy the $t index back"; exit 1; }
  fi
done
if [ ! -s "$P/runs/hg38/st1_index/strobealign_index/time.map" ]; then
  "$PIPE/05_map.sh" hg38 st1_index strobealign_index >> "$LOG" 2>&1 || say "FAILED strobealign index (1 thread)"
fi
for d in low mid high; do
  src=$P/sim/hg38/hg38_divmid_dmg$d ds=st1_hg38_divmid_dmg$d
  [ -s "$src/merged.fq.gz" ] || { say "missing $src/merged.fq.gz"; continue; }
  mkdir -p "$P/sim/hg38/$ds"
  if [ ! -s "$P/sim/hg38/$ds/merged.fq.gz" ]; then
    zcat "$src/merged.fq.gz" | head -n $((4 * N)) | gzip -c > "$P/sim/hg38/$ds/merged.fq.gz"
    ln -sf "$(readlink -f "$src/truth.tsv.gz")" "$P/sim/hg38/$ds/truth.tsv.gz"
  fi
  for m in $METHODS; do
    [ -s "$P/runs/hg38/$ds/$m/eval.txt" ] && continue
    "$PIPE/05_map.sh" hg38 "$ds" "$m" >> "$LOG" 2>&1 || say "FAILED $ds $m"
    say "$ds $m: $(grep -h -E 'Elapsed' "$P/runs/hg38/$ds/$m"/time.* | awk '{print $NF}' | tr '\n' ' ')"
  done
done
say "single-thread runs finished"

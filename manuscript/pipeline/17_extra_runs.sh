#!/usr/bin/env bash
# 17_extra_runs.sh -- after 15_clean_pass.sh: runs of BreWeRY with --damage-floor 0.02 (brewery_floor002) on
# yeast and human, which were added after the yeast and human passes had been made (giant sequoia
# includes them already). Same conditions: one run at a time, idle machine, local indexes.
set -uo pipefail
source "$(dirname "$0")/config.sh"
LOG=$P/logs/clean_pass.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
while pgrep -f "15_clean_pass.sh" > /dev/null; do sleep 60; done
grep -q "clean pass finished" "$LOG" || { say "extra runs: clean pass did not finish"; exit 1; }
say "extra runs (brewery_floor002) on yeast"
T=6 "$PIPE/09_run_all.sh" yeast brewery_floor002 >> "$P/logs/clean_yeast.log" 2>&1
say "swap indexes: sequoia -> fir, human brewery -> local"
for t in bwa brewery bowtie2; do "$PIPE/00c_park_index.sh" sequoia $t park >> "$LOG" 2>&1 || { say "park sequoia $t failed"; exit 1; }; done
"$PIPE/00c_park_index.sh" human brewery unpark >> "$LOG" 2>&1 || { say "unpark human brewery failed"; exit 1; }
say "extra runs (brewery_floor002) on human"
T=6 "$PIPE/09_run_all.sh" human brewery_floor002 >> "$P/logs/clean_human.log" 2>&1
say "extra runs finished: $(grep -c FAILED "$P/logs/clean_human.log" "$P/logs/clean_yeast.log" | tr '\n' ' ')"

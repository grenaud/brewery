#!/usr/bin/env bash
# 19_round2.sh -- the timed runs of the second round (BreWeRY 609d0c4), one run at a time on an otherwise
# idle machine with local indexes, after 18_indexes_v2.sh:
#   1. hg38 (main text): every method on the nine simulated datasets;
#   2. hg38: the three empirical teeth of Hansen et al. (2017) (sim/hg38/emp_*);
#   3. yeast: the BreWeRY methods again (the other aligners are unchanged; their runs of 2026-11-13 stay);
#   4. T2T-CHM13: BreWeRY index rebuilt, the BreWeRY methods again.
# Giant sequoia (about 42 GB of indexes) is run separately (21_sequoia.sh) once local disk allows.
# BreWeRY runs of the first round (32222eb) are moved to runs_v1/ before they are redone.
set -uo pipefail
source "$(dirname "$0")/config.sh"
LOG=$P/logs/round2.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
BREWERY_METHODS="brewery brewery_auto brewery_adna brewery_sensitive brewery_const brewery_autoconst"
EMP_METHODS="bwa_default bwa_adna bowtie2 strobealign_hry strobealign_hry_as60 brewery brewery_auto brewery_adna"
export T=6
archive_v1() {  # genome: move the first-round BreWeRY runs aside
  local g=$1
  for d in "$P"/runs/$g/${g}_div*; do
    for m in "$d"/brewery*; do
      [ -d "$m" ] || continue
      mkdir -p "$P/runs_v1/$g/$(basename "$d")"; mv "$m" "$P/runs_v1/$g/$(basename "$d")/"
    done
  done
}
while pgrep -f "18_indexes_v2.sh" > /dev/null; do sleep 60; done
grep -q "indexes v2 finished" "$P/logs/indexes_v2.log" || { say "indexes v2 did not finish"; exit 1; }

say "hg38 simulated datasets"
"$PIPE/09_run_all.sh" hg38 >> "$P/logs/run_hg38.log" 2>&1
say "hg38 done: $(grep -c '^\[map\]' "$P/logs/run_hg38.log") runs, $(grep -c FAILED "$P/logs/run_hg38.log") failed"

say "hg38 empirical datasets"
for ds in emp_H4T emp_H6T emp_V7T; do for m in $EMP_METHODS; do
  [ -s "$P/runs/hg38/$ds/$m/emp.txt" ] && continue
  "$PIPE/05_map.sh" hg38 "$ds" "$m" >> "$P/logs/run_hg38_emp.log" 2>&1 || echo "[run_all] FAILED hg38 $ds $m" >> "$P/logs/run_hg38_emp.log"
done; done
say "empirical done: $(grep -c '^\[map\]' "$P/logs/run_hg38_emp.log") runs, $(grep -c FAILED "$P/logs/run_hg38_emp.log") failed"

say "yeast BreWeRY methods"
archive_v1 yeast
"$PIPE/09_run_all.sh" yeast $BREWERY_METHODS >> "$P/logs/run_yeast_v2.log" 2>&1
say "yeast done: $(grep -c '^\[map\]' "$P/logs/run_yeast_v2.log") runs, $(grep -c FAILED "$P/logs/run_yeast_v2.log") failed"

say "CHM13: BreWeRY index rebuilt"
"$PIPE/01_index.sh" human brewery >> "$P/logs/idx_human_brewery_v2.log" 2>&1 || { say "human brewery index failed"; exit 1; }
say "$(tail -1 "$P/logs/idx_human_brewery_v2.log")"
archive_v1 human
"$PIPE/09_run_all.sh" human $BREWERY_METHODS >> "$P/logs/run_human_v2.log" 2>&1
say "CHM13 done: $(grep -c '^\[map\]' "$P/logs/run_human_v2.log") runs, $(grep -c FAILED "$P/logs/run_human_v2.log") failed"
say "round 2 finished"

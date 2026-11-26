#!/usr/bin/env bash
# 24_round3.sh -- the BreWeRY runs of the third round, with the paper's binary (build-paper/brewery,
# 8fee691: --damage auto is the default), after 19_round2.sh. One run at a time, T=6, as in round 2.
#   1. hg38 (main text): the BreWeRY methods on the nine simulated datasets and the three teeth;
#   2. yeast and T2T-CHM13: brewery_fixed, and any BreWeRY run still made with an older binary;
#   3. bam2prof damage profiles of the new runs (22_damage_profiles.sh; it skips up-to-date profiles).
# A run is redone when its cmd.log does not name build-paper/brewery. The replaced run's small files
# (timings, logs, evaluations; not out.bam) are kept in runs_v2/.
set -uo pipefail
source "$(dirname "$0")/config.sh"
LOG=$P/logs/round3.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
SIM_METHODS="brewery brewery_fixed brewery_adna brewery_sensitive brewery_const brewery_autoconst"
EMP_METHODS="brewery brewery_fixed brewery_adna"
export T=6
current() { grep -q "build-paper/brewery" "$1/cmd.log" 2> /dev/null && { [ -s "$1/eval.txt" ] || [ -s "$1/emp.txt" ]; }; }
run() {  # genome dataset method log
  local g=$1 ds=$2 m=$3 o=$P/runs/$1/$2/$3
  current "$o" && return
  if [ -d "$o" ]; then
    mkdir -p "$P/runs_v2/$g/$ds/$m"
    find "$o" -maxdepth 1 -type f ! -name out.bam -exec cp -p {} "$P/runs_v2/$g/$ds/$m/" \;
  fi
  "$PIPE/05_map.sh" "$g" "$ds" "$m" >> "$4" 2>&1 || echo "[run_all] FAILED $g $ds $m" >> "$4"
}
while pgrep -f "19_round2.sh" > /dev/null; do sleep 60; done
grep -q "round 2 finished" "$P/logs/round2.log" || { say "round 2 did not finish"; exit 1; }

for g in hg38 yeast human; do
  L=$P/logs/run_${g}_v3.log
  say "$g simulated datasets"
  if [ $g = hg38 ]; then ms=$SIM_METHODS; else ms="brewery_fixed $SIM_METHODS"; fi
  for m in $ms; do for l in $LEVELS; do for d in $DAMAGES; do run $g ${g}_div${l}_dmg${d} $m "$L"; done; done; done
  for e in "$P"/sim/$g/emp_*; do
    [ -d "$e" ] || continue
    for m in $EMP_METHODS; do run $g "$(basename "$e")" $m "$L"; done
  done
  say "$g done: $(grep -c '^\[map\]' "$L") runs, $(grep -c FAILED "$L") failed"
done

for g in hg38 yeast human; do
  say "damage profiles $g"
  "$PIPE/22_damage_profiles.sh" $g >> "$P/logs/b2p_${g}_v3.log" 2>&1
  say "$(tail -1 "$P/logs/b2p_${g}_v3.log")"
done
say "round 3 finished"

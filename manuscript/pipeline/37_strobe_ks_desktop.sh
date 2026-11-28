#!/usr/bin/env bash
# 37_strobe_ks_desktop.sh -- ON THE DESKTOP COMPUTER: reruns strobealign-HRY with -k 17 -s 15 (config.sh STROBE_ARGS,
# 2026-11-26) on the giant sequoia and T2T-CHM13, whose merged reads are on that computer, as 36_strobe_ks.sh does for
# GRCh38 and yeast. 16 threads, one run at a time; earlier runs kept as <method>.default_ks.
#   ./37_strobe_ks_desktop.sh --check    checks the inputs only
set -uo pipefail
source "$(dirname "$0")/config.sh"
PIPE=$(cd "$(dirname "$0")" && pwd)
is_gnu_time() { local out; out=$("$1" -v true 2>&1) || true; [[ $out == *"Maximum resident"* ]]; }
is_gnu_time /usr/bin/time || export GNU_TIME=/home/gabriel/Software/gnutime/time
[ -d /home/gabriel/Software/gsl23 ] && export LD_LIBRARY_PATH=/home/gabriel/Software/gsl23${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export T=${T:-16} STROBE_VMEM_KB=${STROBE_VMEM_KB:-unlimited}
L=$P/logs/strobe_ks_desktop.log; mkdir -p "$P/logs"
say() { echo "[$(date '+%F %T')] $*" | tee -a "$L"; }
STROBE=/home/gabriel/Software/strobealign/strobealign-hry/target/release/strobealign
ok=1
[ -x "$STROBE" ] || { echo "missing $STROBE"; ok=0; }
for g in human sequoia; do
  [ -s "${REF[$g]}" ] || { echo "missing reference ${REF[$g]}"; ok=0; }
  n=$(ls "$P"/sim/$g/${g}_div*/merged.fq.gz 2>/dev/null | wc -l); [ "$n" = 9 ] || { echo "$g: $n of 9 merged.fq.gz"; ok=0; }
done
[ $ok = 1 ] || { echo "fix the items above"; exit 1; }
echo "inputs OK; STROBE_ARGS=$STROBE_ARGS T=$T"
[ "${1:-}" = --check ] && exit 0
park() { [ -d "$1" ] && [ ! -e "$1.default_ks" ] && mv "$1" "$1.default_ks"; return 0; }
say "start: STROBE_ARGS=$STROBE_ARGS"
for g in human sequoia; do
  park "$P/runs/$g/index/strobealign_index"
  "$PIPE/05_map.sh" "$g" index strobealign_index >> "$L" 2>&1 || say "FAILED $g index"
  for ds in $(cd "$P/sim/$g" && ls -d ${g}_div*); do
    for m in strobealign_hry strobealign_hry_as60; do
      park "$P/runs/$g/$ds/$m"
      "$PIPE/05_map.sh" "$g" "$ds" "$m" >> "$L" 2>&1 || say "FAILED $g $ds $m"
    done
    say "$g $ds done: $(grep -h Elapsed "$P/runs/$g/$ds/strobealign_hry/time.map" | awk '{print $NF}')"
  done
  nice -n 19 "$PIPE/22_damage_profiles.sh" "$g" strobealign_hry strobealign_hry_as60 >> "$P/logs/b2p_strobe_ks_desktop.log" 2>&1
done
say "strobe_ks desktop finished"

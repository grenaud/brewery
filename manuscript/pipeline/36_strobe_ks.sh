#!/usr/bin/env bash
# 36_strobe_ks.sh -- reruns strobealign-HRY with -k 17 -s 15 (config.sh STROBE_ARGS, 2026-11-26) on the genomes
# whose merged reads are on this machine (GRCh38 with the three teeth, yeast); the giant sequoia and T2T-CHM13 run on
# the desktop computer (37_strobe_ks_desktop.sh). The earlier runs are kept as <method>.default_ks. One run at a time,
# six threads, as the other runs: index cost (strobealign_index), then strobealign_hry, strobealign_hry_as60 and the
# bam2prof profiles of both.
set -uo pipefail
source "$(dirname "$0")/config.sh"
PIPE=$(cd "$(dirname "$0")" && pwd)
export T=6
# the index with -k 17 -s 15 needs about 23 GB, which fits this 29 GB machine only without the address-space cap
# of 05_map.sh; strobealign is then the process the kernel kills first if memory runs out
export STROBE_VMEM_KB=unlimited
echo 1000 > /proc/self/oom_score_adj
L=$P/logs/strobe_ks.log
say() { echo "[$(date '+%F %T')] $*" >> "$L"; }
park() { [ -d "$1" ] && [ ! -e "$1.default_ks" ] && mv "$1" "$1.default_ks"; return 0; }
say "start: STROBE_ARGS=$STROBE_ARGS"
for g in hg38 yeast; do
  park "$P/runs/$g/index/strobealign_index"
  "$PIPE/05_map.sh" "$g" index strobealign_index >> "$L" 2>&1 || say "FAILED $g index"
  dss=$(cd "$P/sim/$g" && ls -d ${g}_div*); [ "$g" = hg38 ] && dss="$dss emp_V7T emp_H4T emp_H6T"
  for ds in $dss; do
    for m in strobealign_hry strobealign_hry_as60; do
      park "$P/runs/$g/$ds/$m"
      "$PIPE/05_map.sh" "$g" "$ds" "$m" >> "$L" 2>&1 || say "FAILED $g $ds $m"
    done
    # each run writes an out.bam of up to 0.6 GB: on 2026-11-26 these filled the disk. Keep them local only until the
    # damage profiles are measured (end of the genome), and check the free space before each dataset.
    [ "$(df --output=avail -k / | tail -1)" -gt 5000000 ] || { say "less than 5 GB free: stopping"; exit 1; }
    say "$g $ds done: $(grep -h Elapsed "$P/runs/$g/$ds/strobealign_hry/time.map" | awk '{print $NF}')"
  done
  nice -n 19 "$PIPE/22_damage_profiles.sh" "$g" strobealign_hry strobealign_hry_as60 >> "$P/logs/b2p_strobe_ks.log" 2>&1
done
say "strobe_ks finished"

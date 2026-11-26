#!/usr/bin/env bash
# 18_indexes_v2.sh -- indexes for the second round of runs (BreWeRY 609d0c4: packed SA samples at interval 8,
# --fast default), with hg38 as the main human reference. One build at a time on an otherwise idle machine.
#  1. frees local disk: the T2T-CHM13 bwa and Bowtie2 indexes are parked on fir (00c_park_index.sh); the
#     BreWeRY indexes built with 32222eb (64-bit samples at interval 32 or 4) are archived on fir as
#     <genome>_brewery_32222eb; the development copy idx_dev/human_s8 is removed (brewery index
#     --resample-sa rebuilds it);
#  2. builds hg38 bwa, Bowtie2 and BreWeRY, then the yeast BreWeRY index.
set -uo pipefail
source "$(dirname "$0")/config.sh"
LOG=$P/logs/indexes_v2.log
FIR=/home/gabriel/fir/projects/BreWeRY/paper_idx
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
archive_brewery() {  # genome: move the 32222eb BreWeRY index to fir
  local g=$1 L=$P/idx/$1/brewery A=$FIR/${1}_brewery_32222eb
  if [ -L "$L" ]; then mv "$(readlink "$L")" "$A" && rm "$L"
  elif [ -d "$L" ]; then mkdir -p "$A" && cp -a "$L"/. "$A"/ && rm -rf "$L"
  fi
  say "archived $g brewery (32222eb) -> $A"
}
say "start; free disk $(df -h / | awk 'NR==2{print $4}')"
for t in bwa bowtie2; do "$PIPE/00c_park_index.sh" human $t park >> "$LOG" 2>&1 || { say "park human $t failed"; exit 1; }; done
for g in human yeast sequoia; do archive_brewery $g; done
rm -rf "$P/idx_dev/human_s8"
say "free disk $(df -h / | awk 'NR==2{print $4}')"
for t in bwa bowtie2 brewery; do
  say "building hg38 $t"
  THREADS=4 "$PIPE/01_index.sh" hg38 $t >> "$P/logs/idx_hg38_$t.log" 2>&1 || { say "hg38 $t failed"; exit 1; }
  say "$(tail -1 "$P/logs/idx_hg38_$t.log")"
done
say "building yeast brewery"
"$PIPE/01_index.sh" yeast brewery >> "$P/logs/idx_yeast_brewery_v2.log" 2>&1 || { say "yeast brewery failed"; exit 1; }
say "$(tail -1 "$P/logs/idx_yeast_brewery_v2.log")"
say "indexes v2 finished; free disk $(df -h / | awk 'NR==2{print $4}')"

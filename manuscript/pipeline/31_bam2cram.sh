#!/usr/bin/env bash
# 31_bam2cram.sh -- converts the runs' out.bam on the local disk to out.cram (lossless, against the genome's
# reference; about 44% smaller), the author's request of 2026-11-19 while fir is down. A BAM is converted
# only once its run is finished (.tenM_done) and its bam2prof profile exists (22_damage_profiles.sh reads
# out.bam), and deleted only after 31_bam2cram.py has found the same records. Loops (every 10 minutes) while
# 25_tenM.sh runs, so that new runs are converted too. Reading a CRAM: samtools view -T <reference>.
source "$(dirname "$0")/config.sh"
LOG=$P/logs/bam2cram.log
say() { echo "[$(date '+%F %T')] $*" >> "$LOG"; }
export REF_CACHE=$P/tmp/hts-ref-unused   # never cache references in ~/.cache (always given with -T)
pass() {
  local b d g ref n
  for b in "$P"/runs/*/*/*/out.bam; do
    [ -L "$b" ] && continue
    [ -f "$b" ] || continue
    d=$(dirname "$b")
    [ -e "$d/.tenM_done" ] && [ -s "$d/b2p/5p.prof" ] || continue
    g=$(basename "$(dirname "$(dirname "$d")")"); ref=${REF[$g]}
    [ -s "$ref.fai" ] || nice -n 19 samtools faidx "$ref"
    nice -n 19 samtools view -C -T "$ref" -o "$d/out.cram.part" "$b" 2>> "$LOG" || { say "FAILED converting $b"; rm -f "$d/out.cram.part"; continue; }
    if n=$(nice -n 19 python3 -I "$PIPE/31_bam2cram.py" "$b" "$d/out.cram.part" "$ref" 2>> "$LOG"); then
      mv "$d/out.cram.part" "$d/out.cram" && rm "$b" && say "$b -> out.cram ($n records, $(stat -c %s "$d/out.cram") bytes)"
    else
      say "MISMATCH $b: kept the BAM"; rm -f "$d/out.cram.part"
    fi
  done
}
say "start"
while true; do
  pass
  pgrep -f "bash ./25_tenM.sh" > /dev/null || break
  sleep 600
done
pass
say "done"

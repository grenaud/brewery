#!/usr/bin/env bash
# 22_damage_profiles.sh GENOME [METHOD ...] -- damage measured on each aligner's output with bam2prof
# (github.com/grenaud/bam2prof, 3e2f2b5), to compare with the profile the reads were simulated with.
#
# Per run (runs/<genome>/<dataset>/<method>/out.bam, simulated and empirical datasets): primary mapped
# records with MAPQ >= 25 (samtools view -q 25 -F 0x904), MD recomputed against the reference where the
# aligner writes none (strobealign), sorted, then
#   bam2prof -both -minq 30 -minl 0 -length 20
# (-both: C->T and G->A at both ends, as the low-damage profile (Ust'-Ishim) has C->T at the 3' end, which
# -double does not report; bases with quality >= 30; every
# read length, as the aligners were given every merged read; 20 positions, as the gargammel profiles).
# Output: b2p/{5p,3p}.prof next to out.bam (skipped when newer than out.bam). Low priority, one at a time.
set -uo pipefail
source "$(dirname "$0")/config.sh"
B2P=/home/gabriel/Software/bam2prof_gh/src/src/bam2prof
G=$1; shift
METHODS="$*"
ref=${REF[$G]}
n=0; fail=0
for d in "$P"/runs/$G/${G}_div* "$P"/runs/$G/emp_*; do
  [ -d "$d" ] || continue
  for md in "$d"/*/; do
    m=$(basename "$md")
    [ -n "$METHODS" ] && [[ " $METHODS " != *" $m "* ]] && continue
    # a result on fir (symlink) is never touched unless fir is up (30_fir_probe.sh): a dead sshfs mount hangs
    if [ -L "$md/out.bam" ]; then
      [ -s "$md/b2p/5p.prof" ] && grep -qx -- "-both" "$md/b2p/mode" 2> /dev/null && continue
      [ "$(cat "$P/fir_status" 2> /dev/null)" = up ] && [ $(( $(date +%s) - $(stat -c %Y "$P/fir_status") )) -lt 600 ] || continue
    fi
    [ -s "$md/out.bam" ] || continue
    o=$md/b2p
    [ -s "$o/5p.prof" ] && [ "$o/5p.prof" -nt "$md/out.bam" ] && grep -qx -- "-both" "$o/mode" 2> /dev/null && continue
    mkdir -p "$o"
    # bam2prof appends to an existing 3' file when -o is not given (output dir /dev/stdout): start clean
    rm -f "$o/5p.prof" "$o/3p.prof" "$o/mode"
    # sorted first: calmd reloads a contig at every change of contig
    nice -n 19 samtools view -u -q 25 -F 0x904 "$md/out.bam" | nice -n 19 samtools sort -o "$o/q25.bam" - 2> "$o/sort.log" &&
      if [[ $m == strobealign* ]]; then
        nice -n 19 samtools calmd -b "$o/q25.bam" "$ref" > "$o/q25.md.bam" 2> "$o/calmd.log" && mv "$o/q25.md.bam" "$o/q25.bam"
      fi &&
      nice -n 19 "$B2P" -both -minq 30 -minl 0 -length 20 -q 0 -5p "$o/5p.prof" -3p "$o/3p.prof" "$o/q25.bam" 2> "$o/bam2prof.log"
    if [ $? -eq 0 ] && [ -s "$o/5p.prof" ]; then printf "%s\n" -both > "$o/mode"; n=$((n + 1)); echo "[b2p] $G $(basename "$d") $m"
    else fail=$((fail + 1)); echo "[b2p] FAILED $G $(basename "$d") $m"; fi
    rm -f "$o/q25.bam" "$o/q25.md.bam"
  done
done
echo "[b2p] $G: $n profiles, $fail failed"

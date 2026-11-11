#!/usr/bin/env bash
# index.sh -- the brewery index of the whole-genome benchmark (hg38 primary assembly), timed:
#
#   bash bench/hg38/index.sh [BREWERY_BIN]
#
# `brewery index -s SA_INTV` (SA interval 8 by default: the Step-3 measurement on chr1, 29% less CPU than
# the automatic 32, for 4x the SA samples; with 64-bit samples that is 6.2 GB for hg38) with the hi-plane, into
# data/ref/hg38_full/hg38_primary.brewery.*; writes brewery_index.time (GNU time "wall user sys maxrss_kb"),
# brewery_index.log and brewery_index.bin (sha256 prefix of the binary) next to it. The .pac/.ann/.amb are
# byte-identical to bwa's (bwa index of the same FASTA): they are compared and then hard-linked to bwa's,
# which saves 0.8 GB of disk. bench/run_steps.sh (HG38=1) aligns against this index.
# Environment: BREWERY, REF [data/ref/hg38_full/hg38_primary.fa], PREFIX [data/ref/hg38_full/hg38_primary.brewery],
# SA_INTV [8].
set -euo pipefail
BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
BIN=$(realpath -m "${1:-$BREWERY/build/brewery}")
REF=$(realpath -m "${REF:-$BREWERY/data/ref/hg38_full/hg38_primary.fa}")
PREFIX=$(realpath -m "${PREFIX:-$BREWERY/data/ref/hg38_full/hg38_primary.brewery}")
SA_INTV=${SA_INTV:-8}
D=$(dirname "$PREFIX")
log() { echo "[hg38/index] $(date +%T) $*" >&2; }
[ -x "$BIN" ] || { log "no brewery binary at $BIN"; exit 2; }
log "brewery index -s $SA_INTV of $REF -> $PREFIX"
/usr/bin/time -f "%e %U %S %M" -o "$D/brewery_index.time" "$BIN" index -s "$SA_INTV" -p "$PREFIX" "$REF" > "$D/brewery_index.log" 2>&1
sha256sum "$BIN" | cut -c1-12 > "$D/brewery_index.bin"
for e in pac ann amb; do
  if [ -s "$REF.$e" ] && cmp -s "$PREFIX.$e" "$REF.$e"; then
    ln -f "$REF.$e" "$PREFIX.$e"
    log "$e identical to bwa's: hard-linked"
  else
    log "$e differs from bwa's $REF.$e (or no bwa index): kept"
  fi
done
log "done: $(cat "$D/brewery_index.time") (wall s, user s, sys s, peak RSS KB)"

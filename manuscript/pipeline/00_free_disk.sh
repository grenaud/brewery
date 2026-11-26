#!/usr/bin/env bash
# Moves the hg38 benchmark index of the BreWeRY development work (not used by the manuscript)
# to the overflow storage on fir and leaves a symlink, so the development scripts keep working.
set -euo pipefail
SRC=/home/gabriel/projects/BreWeRY/data/ref/hg38_full
DST=/home/gabriel/fir/projects/BreWeRY/data_ref_hg38_full
[ -L "$SRC" ] && { echo "already moved"; exit 0; }
mkdir -p "$DST"
rsync -a --info=progress2 "$SRC"/ "$DST"/
# verify every file has the same size before deleting the local copy
( cd "$SRC" && find . -type f -printf '%P %s\n' | sort ) > /tmp/claude-1001/src.sizes
( cd "$DST" && find . -type f -printf '%P %s\n' | sort ) > /tmp/claude-1001/dst.sizes
cmp /tmp/claude-1001/src.sizes /tmp/claude-1001/dst.sizes
rm -rf "$SRC" && ln -s "$DST" "$SRC"
echo "moved $SRC -> $DST"

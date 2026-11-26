#!/usr/bin/env bash
# 00c_park_index.sh <genome> <tool> park|unpark
# Moves an index directory between local disk and the overflow storage on fir (local disk cannot
# hold every index at once). park: copy to fir, check sizes, replace by a symlink. unpark: the reverse.
# Mapping runs are only made with local indexes, so that their times are not affected by sshfs.
set -euo pipefail
G=$1; T=$2; A=$3
L=/home/gabriel/projects/BreWeRY/data/paper/idx/$G/$T
F=/home/gabriel/fir/projects/BreWeRY/paper_idx/${G}_$T
sizes() { ( cd "$1" && find . -maxdepth 1 -type f -printf '%P %s\n' | sort ); }
if [ "$A" = park ]; then
  [ -L "$L" ] && { echo "$L already parked"; exit 0; }
  mkdir -p "$F"; cp -a "$L"/. "$F"/ 2>/dev/null || true
  cmp <(sizes "$L") <(sizes "$F") || { echo "size mismatch, nothing removed"; exit 1; }
  rm -rf "$L" && ln -s "$F" "$L" && echo "parked $L -> $F"
else
  [ -L "$L" ] || { echo "$L is local"; exit 0; }
  rm "$L"; mkdir -p "$L"; cp -a "$F"/. "$L"/
  cmp <(sizes "$L") <(sizes "$F") && echo "unparked $L"
fi

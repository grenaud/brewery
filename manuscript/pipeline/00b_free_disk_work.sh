#!/usr/bin/env bash
# Moves BreWeRY's development scratch directory work/ (not used by the manuscript) to fir and
# leaves a symlink. Group-ownership errors from sshfs are expected and ignored; file sizes are compared.
set -uo pipefail
SRC=/home/gabriel/projects/BreWeRY/work
DST=/home/gabriel/fir/projects/BreWeRY/work_dev
[ -L "$SRC" ] && { echo "already moved"; exit 0; }
mkdir -p "$DST"
rsync -rlt "$SRC"/ "$DST"/
( cd "$SRC" && find . -type f -printf '%P %s\n' | sort ) > /tmp/claude-1001/w_src.sizes
( cd "$DST" && find . -type f -printf '%P %s\n' | sort ) > /tmp/claude-1001/w_dst.sizes
if cmp -s /tmp/claude-1001/w_src.sizes /tmp/claude-1001/w_dst.sizes; then
  rm -rf "$SRC" && ln -s "$DST" "$SRC" && echo "moved $SRC -> $DST"
else
  echo "size mismatch, local copy kept"; diff /tmp/claude-1001/w_src.sizes /tmp/claude-1001/w_dst.sizes | head
fi

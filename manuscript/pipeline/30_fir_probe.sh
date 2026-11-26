#!/usr/bin/env bash
# 30_fir_probe.sh -- writes $P/fir_status ("up" or "down", rewritten at every probe) so that the drivers
# never touch the sshfs mount of fir themselves: on a dead mount even `mountpoint` or `stat` can hang
# (2026-11-17). A status older than 10 minutes means the probe itself is stuck: callers treat it as down.
source "$(dirname "$0")/config.sh"
S=$P/fir_status
while true; do
  echo down > "$S.tmp" && mv "$S.tmp" "$S"   # stays "down" if the probe below hangs
  if timeout -k 5 30 stat -t "$FIRDATA" > /dev/null 2>&1 && timeout -k 5 30 ls "$FIRDATA" > /dev/null 2>&1; then
    echo up > "$S.tmp" && mv "$S.tmp" "$S"
  fi
  sleep 120
done

#!/usr/bin/env bash
# 26_sim_10M.sh [genome ...] -- the datasets of 10 million molecules (config.sh N_TOTAL), for the given
# genomes (default: hg38 yeast), started by 25_tenM.sh after the 10 Mb datasets were backed up on fir
# and removed. Low priority (nice 19, first to be killed when memory runs out), so that the timed
# aligner runs made at the same time are not slowed down much; 04_simulate.sh waits for disk space.
# Order: the shared bacterial molecules, then per genome the endogenous molecules and the nine datasets,
# medium divergence first. The genome-level fragment files are moved to fir once the nine datasets exist.
# Resumable: a dataset with .sim10M_done is kept.
set -uo pipefail
source "$(dirname "$0")/config.sh"
echo 1000 > /proc/self/oom_score_adj
LOG=$P/logs/sim_10M.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
fail() { say "FAILED: $*"; exit 1; }
# fir must be up (status file of 30_fir_probe.sh): on a dead sshfs mount, writes land on the local mount point
fir_ok() { [ "$(cat "$P/fir_status" 2> /dev/null)" = up ] && [ $(( $(date +%s) - $(stat -c %Y "$P/fir_status") )) -lt 600 ]; }
offload() {  # file: move to fir (FIRDATA, same relative path) and leave a symlink; waits while fir is down
  until fir_ok; do echo "[sim] fir is down; waiting before moving $1" >&2; sleep 600; done
  local f=$1 dst=$FIRDATA/${1#$P/}
  [ -L "$f" ] && return 0
  mkdir -p "$(dirname "$dst")"
  cp --preserve=timestamps "$f" "$dst.part" && [ "$(stat -c %s "$f")" = "$(stat -c %s "$dst.part")" ] && mv "$dst.part" "$dst" &&
    rm "$f" && ln -s "$dst" "$f"
}
SIM="nice -n 19 $PIPE/04_simulate.sh"
ORDER="mid:mid mid:low mid:high low:low low:mid low:high high:low high:mid high:high"
GEN=${*:-hg38 yeast}
say "start: $GEN, $N_TOTAL molecules per dataset ($N_ENDO endogenous, $N_BACT bacterial)"

if [ ! -s "$P/sim/bact/sources.txt" ]; then
  say "bacterial molecules"
  $SIM bact >> "$P/logs/sim_bact_10M.log" 2>&1 || fail "bact"
  say "$(tail -1 "$P/logs/sim_bact_10M.log")"
fi
for g in $GEN; do
  for l in $LEVELS; do [ -s "$P/mut/$g/$g.$l.vcf.gz" ] || fail "missing $P/mut/$g/$g.$l.vcf.gz"; done
  if [ ! -e "$P/sim/$g/.endo10M_done" ]; then
    say "$g endogenous molecules"
    $SIM endo "$g" >> "$P/logs/sim_endo_${g}_10M.log" 2>&1 || fail "endo $g"
    touch "$P/sim/$g/.endo10M_done"
  fi
  for o in $ORDER; do
    l=${o%:*}; d=${o#*:}; ds=${g}_div${l}_dmg${d}
    [ -e "$P/sim/$g/$ds/.sim10M_done" ] && continue
    say "$g $ds"
    $SIM data "$g" "$l" "$d" >> "$P/logs/sim_${g}_10M.log" 2>&1 || fail "data $g $ds"
    touch "$P/sim/$g/$ds/.sim10M_done"
    say "$(tail -1 "$P/logs/sim_${g}_10M.log")"
  done
  for f in "$P"/sim/$g/frags.*.gz "$P"/sim/$g/endo*.gz; do [ -f "$f" ] && offload "$f"; done
  say "$g: nine datasets done; fragment files moved to fir"
done
say "simulations done"

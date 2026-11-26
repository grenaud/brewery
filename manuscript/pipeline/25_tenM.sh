#!/usr/bin/env bash
# 25_tenM.sh -- the study rebuilt with datasets of 10 million molecules (the author's request of
# 2026-11-14). Second version (2026-11-15): the BreWeRY runs wait for the final binary, the other
# aligners run first. (The first version did the teeth, then every method per dataset; it was stopped
# on 2026-11-15 when the BreWeRY binary had to change; its finished runs are kept.)
#  A. other aligners, as the simulated datasets appear (26_sim_10M.sh): hg38 (bwa_adna, bwa_default,
#     bowtie2, strobealign_hry + _as60), then yeast (the same and bowtie2_local, bowtie2_vsl). A dataset's
#     reads and truth go to fir (behind symlinks) once its runs are done, so that the next simulations
#     have disk space; they are copied back for the BreWeRY runs.
#  B. once the final BreWeRY binary is in build-paper/brewery and $P/BREWERY_FINAL exists: the BreWeRY
#     runs of the three teeth (brewery, brewery_fixed, brewery_adna), of hg38 (brewery, brewery_fixed) and
#     of yeast (every BreWeRY setting).
# T2T-CHM13 is not run (dropped until a reviewer asks); the supplementary BreWeRY settings on hg38 are
# left for the author's decision.
# One run at a time, T=6. After each run: bam2prof profile (22_damage_profiles.sh), then out.bam and
# per_read.tsv.gz go to fir (FIRDATA) behind symlinks. Resumable: a run with .tenM_done newer than its
# reads is kept; a BreWeRY run only if it was also made with the current build-paper/brewery (binary.sha).
set -uo pipefail
source "$(dirname "$0")/config.sh"
LOG=$P/logs/tenM.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
free_gb() { df -BG --output=avail "$P" | tail -1 | tr -dc 0-9; }
# fir must be mounted for real: on 2026-11-16/17 the sshfs mount dropped and "offloaded" files went to the
# local directory under the mount point (26 GB, moved back by hand). Wait for the mount instead.
FIRMNT=/home/gabriel/fir/projects
# Whether fir is usable: the status file of 30_fir_probe.sh (fresh and "up"); the mount itself is never
# touched here, since on a dead sshfs mount even `mountpoint` hangs (2026-11-17).
fir_up() {
  local s=$P/fir_status
  [ -e "$s" ] && [ "$(cat "$s")" = up ] && [ $(( $(date +%s) - $(stat -c %Y "$s") )) -lt 600 ]
}
fir_wait() {
  until fir_up; do say "fir is not available; waiting"; sleep 600; done
}
offload() {  # file: move to fir (FIRDATA, same relative path) and leave a symlink; kept local while fir is down
  fir_up || { say "fir is not mounted: keeping $1 local for now"; return 0; }
  local f=$1 dst=$FIRDATA/${1#$P/}
  [ -L "$f" ] && return 0
  [ -f "$f" ] || return 0
  mkdir -p "$(dirname "$dst")"
  cp --preserve=timestamps "$f" "$dst.part" && [ "$(stat -c %s "$f")" = "$(stat -c %s "$dst.part")" ] && mv "$dst.part" "$dst" &&
    rm "$f" && ln -s "$dst" "$f"
}
unpark() {  # file: a symlink to fir becomes a local copy again (same mtime); other symlinks are left alone
  local f=$1
  on_fir "$f" || return 0
  fir_wait
  cp --preserve=timestamps "$(readlink -f "$f")" "$f.local" && mv "$f.local" "$f"
}
export T=6
BREWERY_BIN=/home/gabriel/projects/BreWeRY/build-paper/brewery
is_brewery() { [[ $1 == brewery* ]]; }

BIN_SHA=$(sha256sum "$BREWERY_BIN" | cut -c1-16)
done_run() {  # genome dataset method: 0 if the run is done (and, for BreWeRY, with the current binary)
  # Newer than the simulation (its local .sim10M_done marker; the teeth have none: their reads). Not the
  # reads' own mtime: moving them through sshfs can reset it (2026-11-17).
  local o=$P/runs/$1/$2/$3 ref=$P/sim/$1/$2/.sim10M_done
  [ -e "$ref" ] || ref=$P/sim/$1/$2/merged.fq.gz
  [ -e "$o/.tenM_done" ] && [ "$o/.tenM_done" -nt "$ref" ] || return 1
  is_brewery $3 || return 0
  [ "$(cat "$o/binary.sha" 2> /dev/null)" = "$BIN_SHA" ]
}
all_done() {  # genome dataset methods...: 0 if every run is done (then the inputs need not come back from fir)
  local g=$1 ds=$2 m; shift 2
  for m in "$@"; do done_run $g $ds $m || return 1; done
}
run() {  # genome dataset method: map, evaluate, profile, offload
  local g=$1 ds=$2 m=$3 o=$P/runs/$1/$2/$3 in=$P/sim/$1/$2/merged.fq.gz L=$P/logs/run_${1}_10M.log sha=
  is_brewery $m && sha=$BIN_SHA
  done_run $g $ds $m && return 0
  # Disk guard: a run writes its SAM (about 3.5 GB for 10M reads) before the BAM, so it needs that much free when
  # it starts. The threshold (GB) is read from $P/min_free_gb at each run (default 5; the author allowed the disk
  # to fill to 99% on 2026-11-18).
  local need; need=$(cat "$P/min_free_gb" 2> /dev/null || echo 5)
  while [ "$(free_gb)" -lt "$need" ]; do
    say "waiting for disk space ($(free_gb) GB free, $need needed) before $g $ds $m"; sleep 600
    need=$(cat "$P/min_free_gb" 2> /dev/null || echo 5)
  done
  if [ $m = strobealign_hry ] && [ ! -s "$P/runs/$g/index/strobealign_index/time.map" ]; then
    "$PIPE/05_map.sh" "$g" index strobealign_index >> "$L" 2>&1 || say "FAILED $g strobealign index"
  fi
  if ! "$PIPE/05_map.sh" "$g" "$ds" "$m" >> "$L" 2>&1; then say "FAILED $g $ds $m"; return 1; fi
  [ -n "$sha" ] && echo "$sha" > "$o/binary.sha"
  nice -n 19 "$PIPE/22_damage_profiles.sh" "$g" "$m" >> "$P/logs/b2p_${g}_10M.log" 2>&1
  # strobealign_hry_as60 is made from strobealign_hry's alignments: keep them until it exists
  [ $m = strobealign_hry ] || offload "$o/out.bam"
  [ $m = strobealign_hry_as60 ] && offload "$P/runs/$g/$ds/strobealign_hry/out.bam"
  offload "$o/per_read.tsv.gz"
  touch "$o/.tenM_done"
  say "$g $ds $m: $(tail -1 "$L" | sed 's/^\[map\] //')"
}
sweep() {  # offload the outputs of finished runs that were kept local while fir was down
  fir_up || return 0
  local f d
  for f in "$P"/runs/*/*/*/out.bam "$P"/runs/*/*/*/per_read.tsv.gz; do
    [ -L "$f" ] && continue
    [ -f "$f" ] || continue
    d=$(dirname "$f")
    [ -e "$d/.tenM_done" ] || continue
    # strobealign_hry's alignments stay until strobealign_hry_as60 (made from them) is done
    if [ "$(basename "$d")" = strobealign_hry ] && [ "$(basename "$f")" = out.bam ]; then
      [ -e "$(dirname "$d")/strobealign_hry_as60/.tenM_done" ] || continue
    fi
    offload "$f"
  done
}
on_fir() { [ -L "$1" ] && case $(readlink "$1") in /home/gabriel/fir/*) true ;; *) false ;; esac; }  # file
inputs_remote() { on_fir "$P/sim/$1/$2/merged.fq.gz" || on_fir "$P/sim/$1/$2/truth.tsv.gz"; }  # genome dataset
TEETH_DONE=0
teeth() {  # the BreWeRY runs of the three teeth (local reads); skipped when done with the current binary
  [ $TEETH_DONE = 1 ] && return 0
  local ds m
  for ds in emp_V7T emp_H4T emp_H6T; do
    for m in brewery brewery_fixed brewery_adna; do run hg38 $ds $m; done
  done
  nice -n 19 "$PIPE/22_damage_profiles.sh" hg38 >> "$P/logs/b2p_hg38_10M.log" 2>&1
  TEETH_DONE=1
}
# A dataset whose reads are on fir while fir is down: run the teeth meanwhile (once the final binary is there).
while_fir_down() {  # genome dataset
  inputs_remote $1 $2 && ! fir_up && [ -e "$P/BREWERY_FINAL" ] && [ $TEETH_DONE = 0 ] || return 0
  say "fir is down and $1 $2 is on fir: the BreWeRY runs of the teeth meanwhile"
  teeth
}
wait_sim() {  # genome dataset
  while [ ! -e "$P/sim/$1/$2/.sim10M_done" ]; do
    pgrep -f 26_sim_10M.sh > /dev/null || { say "simulations stopped before $1 $2"; exit 1; }
    sleep 300
  done
}
ORDER="mid:mid mid:low mid:high low:low low:mid low:high high:low high:mid high:high"
declare -A OTHER=(
  [hg38]="bwa_adna bwa_default bowtie2 strobealign_hry strobealign_hry_as60"
  [yeast]="bwa_adna bwa_default bowtie2 strobealign_hry strobealign_hry_as60 bowtie2_local bowtie2_vsl"
  [human]="bwa_adna bwa_default bowtie2 strobealign_hry strobealign_hry_as60")
declare -A BREW=(
  [hg38]="brewery brewery_fixed"
  [yeast]="brewery brewery_fixed brewery_adna brewery_sensitive brewery_const brewery_autoconst"
  [human]="brewery brewery_fixed")

# Version 3 (2026-11-17): a scheduler. The remaining runs in priority order (A: the other aligners, hg38 then
# yeast; T: BreWeRY on the teeth; B: BreWeRY on hg38 then yeast); one run at a time, always the first whose
# inputs are available (local, or fir mounted), so that the study goes on while fir is down. T and B wait for
# $P/BREWERY_FINAL. A failed run is not retried (FAILED in the log). Inputs of a dataset whose runs are all
# done go back to fir; outputs kept local while fir was down are swept there when it is back.
ITEMS=()
for g in hg38 yeast; do for o in $ORDER; do l=${o%:*}; d=${o#*:}
  for m in ${OTHER[$g]}; do ITEMS+=("A $g ${g}_div${l}_dmg${d} $m"); done; done; done
for ds in emp_V7T emp_H4T emp_H6T; do for m in brewery brewery_fixed brewery_adna; do ITEMS+=("T hg38 $ds $m"); done; done
for g in hg38 yeast; do for o in $ORDER; do l=${o%:*}; d=${o#*:}
  for m in ${BREW[$g]}; do ITEMS+=("B $g ${g}_div${l}_dmg${d} $m"); done; done; done
declare -A FAILED=()
ds_methods() { case $2 in emp_*) echo "${OTHER[hg38]}" ;; *) echo "${OTHER[$1]} ${BREW[$1]}" ;; esac; }
sweep_inputs() {  # the inputs of datasets whose runs are all done go back to fir
  fir_up || return 0
  local g o l d ds
  for g in hg38 yeast; do for o in $ORDER; do l=${o%:*}; d=${o#*:}; ds=${g}_div${l}_dmg${d}
    on_fir "$P/sim/$g/$ds/merged.fq.gz" && on_fir "$P/sim/$g/$ds/truth.tsv.gz" && continue
    all_done $g $ds $(ds_methods $g $ds) || continue
    offload "$P/sim/$g/$ds/merged.fq.gz"; offload "$P/sim/$g/$ds/truth.tsv.gz"
  done; done
}
say "start (version 3, scheduler): ${#ITEMS[@]} runs in priority order; teeth and BreWeRY once $P/BREWERY_FINAL exists"
while pgrep -f "05_map.sh hg38 emp_" > /dev/null; do sleep 60; done
last_wait=""
while true; do
  pending=0; ran=0
  for it in "${ITEMS[@]}"; do
    read -r ph g ds m <<< "$it"
    done_run $g $ds $m && continue
    [ -n "${FAILED[$it]:-}" ] && continue
    pending=1
    [ $ph = A ] || [ -e "$P/BREWERY_FINAL" ] || continue
    case $ds in emp_*) ;; *) [ -e "$P/sim/$g/$ds/.sim10M_done" ] || continue ;; esac
    if inputs_remote $g $ds && ! fir_up; then continue; fi
    sweep; sweep_inputs
    unpark "$P/sim/$g/$ds/merged.fq.gz"; unpark "$P/sim/$g/$ds/truth.tsv.gz"
    run $g $ds $m || FAILED[$it]=1
    [ $ph = T ] && [ $ds = emp_H6T ] && [ $m = brewery_adna ] &&
      nice -n 19 "$PIPE/22_damage_profiles.sh" hg38 >> "$P/logs/b2p_hg38_10M.log" 2>&1
    ran=1; last_wait=""
    break
  done
  [ $pending = 0 ] && break
  if [ $ran = 0 ]; then
    [ -z "$last_wait" ] && { say "nothing runnable now (inputs on fir while it is down, or no BREWERY_FINAL); waiting"; last_wait=1; }
    sleep 600
  fi
done
sweep; sweep_inputs
nice -n 19 "$PIPE/22_damage_profiles.sh" hg38 >> "$P/logs/b2p_hg38_10M.log" 2>&1
nice -n 19 "$PIPE/22_damage_profiles.sh" yeast >> "$P/logs/b2p_yeast_10M.log" 2>&1
say "10M study finished (teeth, hg38, yeast)${FAILED[*]:+; FAILED runs: ${!FAILED[*]}}"

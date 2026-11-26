#!/usr/bin/env bash
# 32_sequoia_desktop.sh -- the giant sequoia part of the 10M study, on another machine (the author's desktop,
# weekend of 2026-11-21). Same steps, seeds and commands as hg38 and yeast (26_sim_10M.sh, 25_tenM.sh):
#   1. simulation: 04_simulate.sh endo sequoia, then data for the nine datasets (10 million molecules each;
#      intermediate files deleted, OFFLOAD=0: no fir);
#   2. indexes: 01_index.sh for bwa, bowtie2 and brewery unless already present (the bwa and bowtie2 indexes
#      of the first study can be copied from fir: see SEQUOIA_DESKTOP.md); strobealign indexes on the fly,
#      its indexing cost is measured once (05_map.sh sequoia index strobealign_index);
#   3. runs: 05_map.sh for every main method on every dataset, ONE RUN AT A TIME with T threads, then the
#      bam2prof damage profile (22_damage_profiles.sh). Resumable: a run with .seq_done is kept.
# All paths are those of config.sh (/home/gabriel/...): the desktop mirrors that layout.
# Usage:  [GENOME=human] T=16 nohup ./32_sequoia_desktop.sh > ../../data/paper/logs/sequoia_desktop.nohup 2>&1 &
#         (T: threads per run; STROBE_VMEM_KB: strobealign's virtual memory cap, default 56 GB)
#         ./32_sequoia_desktop.sh --check   only checks that every tool and input is there
set -uo pipefail
cd "$(dirname "$0")"
source ./config.sh
export OFFLOAD=0
# art_illumina was built against GSL 2.5 (libgsl.so.23, Ubuntu 20.04); on newer systems the setup script copies
# those two libraries to /home/gabriel/Software/gsl23, so that the reads are simulated with the same ART build.
# GNU time: the copy of /usr/bin/time from the server (GNU time 1.7, the timer of the hg38 and yeast runs) when
# this machine has no GNU time as /usr/bin/time.
is_gnu_time() { local out; out=$("$1" -v true 2>&1) || true; [[ $out == *"Maximum resident"* ]]; }
is_gnu_time /usr/bin/time || export GNU_TIME=/home/gabriel/Software/gnutime/time
[ -d /home/gabriel/Software/gsl23 ] && export LD_LIBRARY_PATH=/home/gabriel/Software/gsl23${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export T=${T:-16} THREADS=${THREADS:-${T:-16}} STROBE_VMEM_KB=${STROBE_VMEM_KB:-56000000}
G=${GENOME:-sequoia}   # GENOME=human: T2T-CHM13 (2026-11-24); default giant sequoia
METHODS="bwa_adna bwa_default bowtie2 strobealign_hry strobealign_hry_as60 brewery brewery_fixed"
ORDER="mid:mid mid:low mid:high low:low low:mid low:high high:low high:mid high:high"
mkdir -p "$P/logs" "$P/tmp"
LOG=$P/logs/${G}_desktop.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
fail() { say "FAILED: $*"; exit 1; }

# ---- checks
check() {
  local ok=1 x
  for x in "$GARG/src/fragSim" "$GARG/src/deamSim" "$GARG/src/adptSim" "$GARG/art_src_MountRainier/art_illumina" \
           "$LEEHOM" /home/gabriel/Software/bwa/bwa-0.7.19/bwa \
           /home/gabriel/Software/bowtie2/bowtie2-2.5.5-linux-x86_64/bowtie2 \
           /home/gabriel/Software/strobealign/strobealign-hry/target/release/strobealign \
           /home/gabriel/Software/bam2prof_gh/src/src/bam2prof /home/gabriel/projects/BreWeRY/build-paper/brewery; do
    if [ ! -x "$x" ]; then echo "missing: $x"; ok=0
    elif ldd "$x" 2>/dev/null | grep -q "not found"; then echo "library missing for $x: $(ldd "$x" | grep 'not found' | tr -s ' \t' ' ')"; ok=0; fi
  done
  for x in samtools python3 perl; do command -v "$x" > /dev/null || { echo "missing: $x"; ok=0; }; done
  [ -s "${REF[$G]}" ] || { echo "missing (uncompressed): ${REF[$G]}"; ok=0; }
  [ -s "${REF[$G]}.fai" ] || { echo "missing: ${REF[$G]}.fai (samtools faidx ${REF[$G]})"; ok=0; }
  for l in $LEVELS; do [ -s "$P/mut/$G/$G.$l.vcf.gz" ] || { echo "missing: $P/mut/$G/$G.$l.vcf.gz"; ok=0; }; done
  [ -s "$P/sim/bact/sources.txt" ] || { echo "missing: $P/sim/bact (bacterial molecules)"; ok=0; }
  while read -r line; do x=${line#*=}; [ -s "$x" ] || { echo "missing: $x"; ok=0; }; done < "$P/sim/bact/sources.txt"
  [ -s "$EX/cth842.isize.gz" ] || { echo "missing: $EX (gargammel examples_damage_inserts)"; ok=0; }
  for dm in $DAMAGES; do [ -s "${DMGPROF[$dm]}5p.prof" ] || { echo "missing: ${DMGPROF[$dm]}5p.prof"; ok=0; }; done
  is_gnu_time "${GNU_TIME:-/usr/bin/time}" || { echo "no GNU time (/usr/bin/time or /home/gabriel/Software/gnutime/time)"; ok=0; }
  echo "timer: ${GNU_TIME:-/usr/bin/time} ($("${GNU_TIME:-/usr/bin/time}" --version 2>&1 | head -1))"
  echo "brewery: $(sha256sum /home/gabriel/projects/BreWeRY/build-paper/brewery | cut -c1-16) (paper binary: b395e7abb04b12a3)"
  [ $ok = 1 ] && echo "all tools and inputs found" || echo "fix the items above first"
  [ $ok = 1 ]
}
if [ "${1:-}" = --check ]; then check; exit $?; fi
check > "$P/logs/${G}_check.txt" 2>&1 || { cat "$P/logs/${G}_check.txt"; fail "checks (see above)"; }
say "start: T=$T, methods: $METHODS; $(uname -n), $(nproc) CPUs, $(free -g | awk '/Mem:/{print $2}') GB RAM"

# ---- 1. simulation
if [ ! -e "$P/sim/$G/.endo10M_done" ]; then
  say "$G: endogenous molecules and fragment pools"
  nice -n 5 ./04_simulate.sh endo "$G" >> "$P/logs/sim_endo_${G}_10M.log" 2>&1 || fail "04_simulate.sh endo $G"
  touch "$P/sim/$G/.endo10M_done"
fi
for o in $ORDER; do
  l=${o%:*}; d=${o#*:}; ds=${G}_div${l}_dmg${d}
  [ -e "$P/sim/$G/$ds/.sim10M_done" ] && continue
  say "$G $ds: simulating"
  nice -n 5 ./04_simulate.sh data "$G" "$l" "$d" >> "$P/logs/sim_${G}_10M.log" 2>&1 || fail "04_simulate.sh data $G $l $d"
  touch "$P/sim/$G/$ds/.sim10M_done"
  say "$(grep "\[sim\] $ds done" "$P/logs/sim_${G}_10M.log" | tail -1)"
done

# ---- 2. indexes
for t in bwa bowtie2 brewery; do
  case $t in bwa) f=ref.sa ;; bowtie2) f=ref.rev.2.bt2 ;; brewery) f=ref.rysa ;; esac
  # bowtie2 writes .bt2l for genomes over 4 Gb (sequoia), .bt2 otherwise (CHM13)
  if [ ! -s "$P/idx/$G/$t/$f" ] && [ ! -s "$P/idx/$G/$t/${f}l" ]; then
    say "$G: building the $t index"
    ./01_index.sh "$G" "$t" >> "$P/logs/index_${G}.log" 2>&1 || fail "01_index.sh $G $t"
  fi
done
if [ ! -s "$P/runs/$G/index/strobealign_index/time.map" ]; then
  ./05_map.sh "$G" index strobealign_index >> "$P/logs/run_${G}_10M.log" 2>&1 || say "strobealign index measurement failed"
fi

# ---- 3. runs, one at a time
for o in $ORDER; do
  l=${o%:*}; d=${o#*:}; ds=${G}_div${l}_dmg${d}
  for m in $METHODS; do
    r=$P/runs/$G/$ds/$m
    # done, and for BreWeRY made with the current paper binary (a new build-paper/brewery redoes those runs)
    if [ -e "$r/.seq_done" ]; then
      [[ $m == brewery* ]] || continue
      [ "$(cat "$r/binary.sha" 2> /dev/null)" = "$(sha256sum /home/gabriel/projects/BreWeRY/build-paper/brewery | cut -c1-16)" ] && continue
      say "$ds $m: made with an older BreWeRY binary; redone"
    fi
    if ./05_map.sh "$G" "$ds" "$m" >> "$P/logs/run_${G}_10M.log" 2>&1; then
      [[ $m == brewery* ]] && sha256sum /home/gabriel/projects/BreWeRY/build-paper/brewery | cut -c1-16 > "$r/binary.sha"
      nice -n 19 ./22_damage_profiles.sh "$G" "$m" >> "$P/logs/b2p_${G}_10M.log" 2>&1
      touch "$r/.seq_done"
      say "$ds $m: $(tail -1 "$P/logs/run_${G}_10M.log" | sed 's/^\[map\] //')"
    else
      say "FAILED $ds $m (see logs/run_${G}_10M.log)"
    fi
  done
done
say "$G finished"

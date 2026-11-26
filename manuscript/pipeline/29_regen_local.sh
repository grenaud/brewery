#!/usr/bin/env bash
# 29_regen_local.sh -- rebuild simulated datasets on the local disk while fir is unavailable (2026-11-17 to
# 2026-11-20): their reads and truth, and the fragment files they come from, were parked on fir.
#
#   29_regen_local.sh <genome> [dataset ...]     e.g. 29_regen_local.sh hg38   (all nine datasets)
#
# The commands, seeds and inputs are those of 04_simulate.sh (endo, then data), so the files are identical to
# the originals bit for bit: every step is seeded (config.sh SEED, GSEED) and its inputs are local (reference,
# divergence VCFs in mut/, bacterial molecules in sim/bact, insert sizes). The work goes to $P/regen/<genome>;
# nothing is written to fir. A dataset is checked against the counts 04_simulate.sh logged for the original
# (logs/sim_10M.log: merged reads and unmerged pairs), then its merged.fq.gz and truth.tsv.gz replace the
# symlinks to fir in sim/<genome>/<dataset>/ (the symlinks are kept as *.fir), so that 25_tenM.sh can run it.
# When fir is back, compare the md5 sums of the regenerated files with the originals.
set -euo pipefail
source "$(dirname "$0")/config.sh"
g=$1; shift
R=$P/regen/$g
LOG=$P/logs/regen_local.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
run() { echo "+ $*" >> cmd.log; "$@"; }
free_gb() { df -BG --output=avail "$P" | tail -1 | tr -dc 0-9; }
mkdir -p "$R"

# 04_simulate.sh do_endo, into $R
if [ ! -e "$R/.endo_done" ]; then
  say "$g: endogenous molecules and fragment pools (04_simulate.sh endo)"
  cd "$R"
  run "$GARG/src/fragSim" --seed $((SEED + GSEED[$g])) -n "$N_ENDO" -f "$ISIZE" "${REF[$g]}" 2> fragSim.log | gzip -c > endo_raw.fa.gz
  run $PY "$PIPE/03_fragments.py" verify --ref "${REF[$g]}" --frags endo_raw.fa.gz 2> verify.log
  vargs=()
  for l in $LEVELS; do vargs+=(--vcf "$l=$P/mut/$g/$g.$l.vcf.gz"); done
  run $PY "$PIPE/03_fragments.py" mutate --frags endo_raw.fa.gz "${vargs[@]}" --out-prefix endo 2> mutate.log
  mapfile -t bsrc < "$P/sim/bact/sources.txt"
  for l in $LEVELS; do
    run $PY "$PIPE/03_fragments.py" combine --seed $((SEED + 20)) --nmut endo.nmut.tsv.gz --level "$l" \
        --out-fa "frags.$l.fa.gz" --out-tsv "frags.$l.tsv.gz" "endo=$R/endo.$l.fa.gz" "${bsrc[@]}" 2> "combine.$l.log"
  done
  touch .endo_done
  say "$g: fragment pools done"
fi

ORDER="mid:mid mid:low mid:high low:low low:mid low:high high:low high:mid high:high"
want=("$@")
for o in $ORDER; do
  l=${o%:*}; dm=${o#*:}; ds=${g}_div${l}_dmg${dm}
  [ ${#want[@]} -eq 0 ] || [[ " ${want[*]} " == *" $ds "* ]] || continue
  s=$P/sim/$g/$ds
  [ -L "$s/merged.fq.gz" ] || [ -L "$s/truth.tsv.gz" ] || { say "$ds: inputs already local"; continue; }
  case $(readlink "$s/merged.fq.gz") in /home/gabriel/fir/*) ;; *) say "$ds: merged.fq.gz is not a link to fir; skipped"; continue ;; esac
  while [ "$(free_gb)" -lt 12 ]; do say "$ds: waiting for disk ($(free_gb) GB free)"; sleep 600; done
  d=$R/$ds; rm -rf "$d"; mkdir -p "$d"; cd "$d"
  say "$ds: regenerating (04_simulate.sh data)"
  t0=$SECONDS
  # 04_simulate.sh do_data, into $d; the intermediate files are deleted instead of moved to fir
  run "$GARG/src/deamSim" --seed $((SEED + 30)) -profile "${DMGPROF[$dm]}" "$R/frags.$l.fa.gz" 2> deamSim.log > dmg.fa
  run $PY "$BENCH/rcrs/gargammel_truth.py" damage --frags "$R/frags.$l.fa.gz" --damaged dmg.fa \
      --tsv "$R/frags.$l.tsv.gz" --out truth.tsv.gz 2> damage.log
  run "$GARG/src/adptSim" --seed $((SEED + 31)) -l "$READLEN" -artp adpt.fa dmg.fa 2> adptSim.log
  rm -f dmg.fa
  run "$GARG/art_src_MountRainier/art_illumina" -ss HS25 -amp -na -p -l "$READLEN" -c 1 -rs $((SEED + 32)) \
      -i adpt.fa -o art_ > art.log 2>&1
  rm -f adpt.fa
  run $PY "$BENCH/rcrs/fq2ubam.py" art_1.fq art_2.fq \
      "BreWeRY manuscript benchmark ${g}_div${l}_dmg${dm}: gargammel fragSim|deamSim -profile $(basename "${DMGPROF[$dm]}")|adptSim -l $READLEN|art_illumina HS25 2x$READLEN, seed $SEED" \
      2> fq2ubam.log | samtools view -b -o raw.bam -
  rm -f art_1.fq art_2.fq
  run "$LEEHOM" --ancientdna --seed $((SEED + 33)) -o reads.bam raw.bam > leeHom.log 2>&1
  run samtools fastq -N -0 merged.fq.gz -1 r1.fq.gz -2 r2.fq.gz -s singletons.fq.gz reads.bam 2> samtools_fastq.log
  rm -f raw.bam
  nm=$(($(zcat merged.fq.gz | wc -l) / 4)); np=$(($(zcat r1.fq.gz | wc -l) / 4))
  rm -f reads.bam r1.fq.gz r2.fq.gz singletons.fq.gz
  orig=$(grep -h "\[sim\] $ds done" "$P/logs/sim_10M.log" "$P"/logs/sim_*_10M.log 2>/dev/null | tail -1 | sed 's/.*merged \([0-9]*\), pairs \([0-9]*\).*/\1 \2/')
  say "$ds: regenerated in $((SECONDS - t0)) s: merged $nm, pairs $np (original: merged ${orig% *}, pairs ${orig#* })"
  if [ "$nm $np" != "$orig" ]; then say "$ds: COUNTS DIFFER from the original; not used"; continue; fi
  md5sum merged.fq.gz truth.tsv.gz > md5.txt
  for f in merged.fq.gz truth.tsv.gz; do
    mv "$s/$f" "$s/$f.fir" && mv "$d/$f" "$s/$f"
  done
  say "$ds: in place (local); the links to fir are kept as $s/*.fir"
done
say "$g: regeneration finished"

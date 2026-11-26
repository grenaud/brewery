#!/usr/bin/env bash
# 04_simulate.sh -- builds the 27 benchmark datasets (3 genomes x 3 divergence levels x 3 damage levels).
#
#   04_simulate.sh bact                       bacterial molecules (shared by all 27 datasets)
#   04_simulate.sh mutate <genome>            seq-gen substitutions for the 3 divergence levels (VCFs)
#   04_simulate.sh endo <genome>              endogenous molecules, mutated per level, pooled with bacteria
#   04_simulate.sh data <genome> <level> <damage>   damage, adapters, sequencing, merging -> merged.fq.gz
#
# Design (common random numbers): within a genome the endogenous molecules have the same coordinates
# at every divergence level and every damage level, and the bacterial molecules are the same in all
# 27 datasets; only the substitutions (level) and the deamination (damage) differ.  All seeds are
# fixed (config.sh), so every file can be regenerated bit for bit.  Datasets of 10 million molecules
# (config.sh N_TOTAL): dmg.fa.gz, reads.bam and the unmerged reads are moved to fir (FIRDATA) and
# replaced by symlinks.
set -euo pipefail
source "$(dirname "$0")/config.sh"
run() { echo "+ $*" >> cmd.log; "$@"; }

prep_isize() {
  mkdir -p "$P/sim"
  [ -s "$ISIZE" ] || zcat "$EX/cth842.isize.gz" | awk -v OFS='\t' '{print $1,$2}' > "$ISIZE"
}

do_bact() {
  prep_isize
  local d=$P/sim/bact; mkdir -p "$d"; cd "$d"
  [ -s list ] || { echo "missing $d/list (copy research/bacteria_list.tsv)" >&2; exit 1; }
  run $PY "$PIPE/03_fragments.py" counts --seed $((SEED + 1)) --total "$N_BACT" --list list > counts.tsv
  local i=0 srcs=()
  while read -r f n; do
    i=$((i + 1)); local id; id=$(printf 'b%02d' $i)
    if [ "$n" -gt 0 ]; then
      run "$GARG/src/fragSim" --seed $((SEED + 100 + i)) -n "$n" -f "$ISIZE" "$BACT_DIR/$f" 2> "$id.fragSim.log" | gzip -c > "$id.fa.gz"
      run $PY "$PIPE/03_fragments.py" verify --ref "$BACT_DIR/$f" --frags "$id.fa.gz" 2>> verify.log
      srcs+=("$id=$d/$id.fa.gz")
    fi
    printf '%s\t%s\t%s\n' "$id" "$f" "$n" >> ids.tsv.tmp
  done < counts.tsv
  mv ids.tsv.tmp ids.tsv
  printf '%s\n' "${srcs[@]}" > sources.txt
  echo "[bact] $(wc -l < sources.txt) species, $(zcat b*.fa.gz | grep -c '^>') molecules" >&2
}

do_mutate() {
  local g=$1 d=$P/mut/$1; mkdir -p "$d"; cd "$d"
  local args=()
  for l in $LEVELS; do args+=(--level "$l=${DIV[${g}_$l]}"); done
  local nf=--no-fasta; [ "$g" = yeast ] && nf=
  run $PY "$PIPE/02_mutate.py" --ref "${REF[$g]}" --out "$g" "${args[@]}" --tstv "${TSTV[$g]}" \
      --seed $((SEED + GSEED[$g])) --threads "${THREADS:-4}" $nf 2> mutate.log
  tail -4 mutate.log >&2
}

do_endo() {
  prep_isize
  local g=$1 d=$P/sim/$1; mkdir -p "$d"; cd "$d"
  run "$GARG/src/fragSim" --seed $((SEED + GSEED[$g])) -n "$N_ENDO" -f "$ISIZE" "${REF[$g]}" 2> fragSim.log | gzip -c > endo_raw.fa.gz
  run $PY "$PIPE/03_fragments.py" verify --ref "${REF[$g]}" --frags endo_raw.fa.gz 2> verify.log
  local vargs=()
  for l in $LEVELS; do vargs+=(--vcf "$l=$P/mut/$g/$g.$l.vcf.gz"); done
  run $PY "$PIPE/03_fragments.py" mutate --frags endo_raw.fa.gz "${vargs[@]}" --out-prefix endo 2> mutate.log
  mapfile -t bsrc < "$P/sim/bact/sources.txt"
  for l in $LEVELS; do
    run $PY "$PIPE/03_fragments.py" combine --seed $((SEED + 20)) --nmut endo.nmut.tsv.gz --level "$l" \
        --out-fa "frags.$l.fa.gz" --out-tsv "frags.$l.tsv.gz" "endo=$d/endo.$l.fa.gz" "${bsrc[@]}" 2> "combine.$l.log"
  done
  cat verify.log mutate.log >&2
}

# free local disk in GB
free_gb() { df -BG --output=avail "$P" | tail -1 | tr -dc 0-9; }
# moves a large, rarely read file to fir (FIRDATA) and leaves a symlink
# OFFLOAD=0 (e.g. on another machine without fir, 32_sequoia_desktop.sh): the file is deleted instead; only
# merged.fq.gz and truth.tsv.gz are used afterwards.
# fir must be up (status file of 30_fir_probe.sh): on a dead sshfs mount, writes land on the local mount point
fir_ok() { [ "$(cat "$P/fir_status" 2> /dev/null)" = up ] && [ $(( $(date +%s) - $(stat -c %Y "$P/fir_status") )) -lt 600 ]; }
offload() {
  if [ "${OFFLOAD:-1}" = 0 ]; then rm -f "$1"; return 0; fi
  until fir_ok; do echo "[sim] fir is down; waiting before moving $1" >&2; sleep 600; done
  local f=$1 dst=$FIRDATA/${1#$P/}
  mkdir -p "$(dirname "$dst")"
  cp --preserve=timestamps "$f" "$dst.part" && [ "$(stat -c %s "$f")" = "$(stat -c %s "$dst.part")" ] && mv "$dst.part" "$dst" &&
    rm "$f" && ln -s "$dst" "$f"
}

do_data() {
  local g=$1 l=$2 dm=$3
  local f=$P/sim/$g d=$P/sim/$g/${g}_div${l}_dmg${dm}
  # a 10M-molecule dataset needs about 8 GB of scratch space at its peak (ART reads and unaligned BAM);
  # 14 GB leaves room for an aligner run (SAM of 10M reads, about 4 GB) made at the same time
  # 12 GB leaves about 4 GB for a concurrent aligner run (the SAM of a tooth, of an hg38 dataset of 10M
  # reads, about 3.5 GB); and no dataset is started while strobealign runs (up to 27 GB of virtual memory)
  while [ "$(free_gb)" -lt 12 ] || pgrep -f "strobealign-hry/target/release/strobealign" > /dev/null; do
    echo "[sim] waiting ($(free_gb) GB free; strobealign running: $(pgrep -f 'strobealign-hry/target/release/strobealign' > /dev/null && echo yes || echo no))" >&2; sleep 600
  done
  rm -rf "$d" "$FIRDATA/sim/$g/${g}_div${l}_dmg${dm}"; mkdir -p "$d"; cd "$d"
  local t0=$SECONDS
  run "$GARG/src/deamSim" --seed $((SEED + 30)) -profile "${DMGPROF[$dm]}" "$f/frags.$l.fa.gz" 2> deamSim.log > dmg.fa
  run $PY "$BENCH/rcrs/gargammel_truth.py" damage --frags "$f/frags.$l.fa.gz" --damaged dmg.fa \
      --tsv "$f/frags.$l.tsv.gz" --out truth.tsv.gz 2> damage.log
  run "$GARG/src/adptSim" --seed $((SEED + 31)) -l "$READLEN" -artp adpt.fa dmg.fa 2> adptSim.log
  gzip -f dmg.fa  # each intermediate file is removed or compressed as soon as it has been read
  run "$GARG/art_src_MountRainier/art_illumina" -ss HS25 -amp -na -p -l "$READLEN" -c 1 -rs $((SEED + 32)) \
      -i adpt.fa -o art_ > art.log 2>&1
  rm -f adpt.fa
  run $PY "$BENCH/rcrs/fq2ubam.py" art_1.fq art_2.fq \
      "BreWeRY manuscript benchmark ${g}_div${l}_dmg${dm}: gargammel fragSim|deamSim -profile $(basename "${DMGPROF[$dm]}")|adptSim -l $READLEN|art_illumina HS25 2x$READLEN, seed $SEED" \
      2> fq2ubam.log | samtools view -b -o raw.bam -
  rm -f art_1.fq art_2.fq
  run "$LEEHOM" --ancientdna --seed $((SEED + 33)) -o reads.bam raw.bam > leeHom.log 2>&1
  # merged reads only (unmerged pairs, i.e. molecules longer than 2x125 - 11 bp, are 0.002% of cth842)
  run samtools fastq -N -0 merged.fq.gz -1 r1.fq.gz -2 r2.fq.gz -s singletons.fq.gz reads.bam 2> samtools_fastq.log
  rm -f raw.bam
  # kept locally: merged.fq.gz (aligned) and truth.tsv.gz (evaluation); the rest goes to fir
  for x in dmg.fa.gz reads.bam r1.fq.gz r2.fq.gz singletons.fq.gz; do offload "$d/$x"; done
  echo "[sim] ${g}_div${l}_dmg${dm} done in $((SECONDS - t0)) s: merged $(($(zcat merged.fq.gz | wc -l) / 4)), pairs $(($(zcat r1.fq.gz | wc -l) / 4))" >&2
}

case ${1:-} in
  bact)   do_bact ;;
  mutate) do_mutate "$2" ;;
  endo)   do_endo "$2" ;;
  data)   do_data "$2" "$3" "$4" ;;
  *) sed -n 2,8p "$0"; exit 1 ;;
esac

#!/usr/bin/env bash
# simulate.sh -- chr1 (hg38) aDNA benchmark datasets with gargammel + leeHom (fixed seeds), built
# like the rCRS sets (bench/rcrs/simulate.sh, docs/research/rcrs_benchmark.md) but chromosome-scale
# and with a realistic share of contaminant DNA.
#
#   bash bench/chr1/simulate.sh                 (all defaults; skips datasets that already exist)
#   DAMAGES="extreme" FORCE=1 bash bench/chr1/simulate.sh
#   LABEL=hg38 REF=data/ref/hg38_full/hg38_primary.fa OUT=data/sim/hg38 bash bench/chr1/simulate.sh
#                                               (bench/hg38/simulate.sh: the same design on the whole genome)
#
# Molecules (one pool, reused for every damage level), Vindija-like lengths (data/sim/lengths/vi.tsv):
#   hum    N_HUM   fragSim on REF [data/ref/hg38_chr1/chr1.fa] (endogenous; fragSim skips N regions)
#   ccoli  N_CCOLI fragSim --circ on C. coli NC_022660.1 (SAFARI's bacterium)
#   ecoli  N_ECOLI fragSim --circ on E. coli K-12 NC_000913.3
#   rnd    N_RND   fragSim on 1 Mbp of uniform random sequence (data/sim/sources/random_1M.fa)
#   default 300,000 molecules: 45% endogenous, 50% bacterial, 5% random
#   -> bench/rcrs/gargammel_truth.py combine (verify vs reference, ids <src>_NNNNNNN, shuffle)
# per damage D (none dhigh extreme ssextreme):
#   deamSim -matfile matrices/D -> truth.tsv.gz -> adptSim -l 125 -artp -> art_illumina HS25 2x125
#   -> raw.bam (MPI-style unaligned pairs) -> leeHom --ancientdna -> reads.bam (merged reads + pairs)
#   -> merged.fq.gz r1.fq.gz r2.fq.gz
# Output: data/sim/chr1/{frags_vi,vi_<D>}/, data/sim/chr1/datasets.tsv
#
# Environment (all optional): BREWERY OUT DAMAGES N_HUM N_CCOLI N_ECOLI N_RND READLEN SEED JOBS FORCE REF LABEL [chr1]
set -euo pipefail

BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
OUT=$(realpath -m "${OUT:-$BREWERY/data/sim/chr1}")
DAMAGES=${DAMAGES:-none dhigh extreme ssextreme}
N_HUM=${N_HUM:-135000}
N_CCOLI=${N_CCOLI:-82500}
N_ECOLI=${N_ECOLI:-67500}
N_RND=${N_RND:-15000}
READLEN=${READLEN:-125}
SEED=${SEED:-2111}
JOBS=${JOBS:-4}
FORCE=${FORCE:-0}

G=$BREWERY/third_party/gargammel
LEEHOM=$BREWERY/third_party/leeHom/src/leeHom
BENCH=$BREWERY/bench
REF=$(realpath -m "${REF:-$BREWERY/data/ref/hg38_chr1/chr1.fa}")
LABEL=${LABEL:-chr1}
SRC=$BREWERY/data/sim/sources
MAT=$BREWERY/data/sim/matrices
LF=$BREWERY/data/sim/lengths/vi.tsv
PY="python3 -I"
export BREWERY OUT READLEN SEED FORCE G LEEHOM BENCH REF SRC MAT PY LABEL

bash "$BENCH/chr1/prepare.sh"  # decoy sources (and chr1, the default REF)
[ -s "$REF.fai" ] || samtools faidx "$REF"
for b in "$G/src/fragSim" "$G/src/deamSim" "$G/src/adptSim" "$G/art_src_MountRainier/art_illumina" "$LEEHOM"; do
  [ -x "$b" ] || { echo "[$LABEL/simulate] missing $b (build gargammel / leeHom first)" >&2; exit 1; }
done
grep -q "BreWeRY patch" "$G/src/fragSim.cpp" || { echo "[$LABEL/simulate] apply bench/rcrs/patches/gargammel_fragSim_circ_wrap.patch to $G and rebuild fragSim" >&2; exit 1; }
mkdir -p "$OUT"

run() { echo "+ $*" >> cmd.log; "$@"; }
export -f run

# ---------------------------------------------------------------- molecules
F=$OUT/frags_vi
if [ "$FORCE" = 1 ] || [ ! -s "$F/frags.tsv.gz" ]; then
  rm -rf "$F"; mkdir -p "$F"; cd "$F"
  echo "[$LABEL/simulate] molecules: hum=$N_HUM ccoli=$N_CCOLI ecoli=$N_ECOLI rnd=$N_RND" >&2
  run "$G/src/fragSim" --seed $((SEED + 1)) -n "$N_HUM" -f "$LF" "$REF" 2> fragSim_hum.log | gzip -c > src_hum.fa.gz
  run "$G/src/fragSim" --seed $((SEED + 2)) -n "$N_CCOLI" -f "$LF" --circ NC_022660.1 "$SRC/ccoli_NC_022660.1.fa" 2> fragSim_ccoli.log | gzip -c > src_ccoli.fa.gz
  run "$G/src/fragSim" --seed $((SEED + 3)) -n "$N_ECOLI" -f "$LF" --circ NC_000913.3 "$SRC/ecoli_NC_000913.3.fa" 2> fragSim_ecoli.log | gzip -c > src_ecoli.fa.gz
  run "$G/src/fragSim" --seed $((SEED + 4)) -n "$N_RND" -f "$LF" "$SRC/random_1M.fa" 2> fragSim_rnd.log | gzip -c > src_rnd.fa.gz
  run $PY "$BENCH/rcrs/gargammel_truth.py" combine --seed $((SEED + 5)) --out-fa frags.fa.gz --out-tsv frags.tsv.gz \
    "hum=src_hum.fa.gz=$REF" "ccoli=src_ccoli.fa.gz=$SRC/ccoli_NC_022660.1.fa=NC_022660.1" \
    "ecoli=src_ecoli.fa.gz=$SRC/ecoli_NC_000913.3.fa=NC_000913.3" "rnd=src_rnd.fa.gz=$SRC/random_1M.fa" 2> combine.log
  cat combine.log >&2
fi

# ---------------------------------------------------------------- one dataset per damage level
make_dataset() {  # damage
  local dm=$1 d=$OUT/vi_$1 f=$OUT/frags_vi
  if [ "$FORCE" != 1 ] && [ -s "$d/reads.bam" ] && [ -s "$d/r2.fq.gz" ]; then return 0; fi
  rm -rf "$d"; mkdir -p "$d"; cd "$d"
  local t0=$SECONDS
  run "$G/src/deamSim" --seed $((SEED + 6)) -matfile "$MAT/$dm" "$f/frags.fa.gz" 2> deamSim.log > dmg.fa
  run $PY "$BENCH/rcrs/gargammel_truth.py" damage --frags "$f/frags.fa.gz" --damaged dmg.fa --tsv "$f/frags.tsv.gz" --out truth.tsv.gz 2> damage.log
  run "$G/src/adptSim" --seed $((SEED + 7)) -l "$READLEN" -artp adpt.fa dmg.fa 2> adptSim.log
  run "$G/art_src_MountRainier/art_illumina" -ss HS25 -amp -na -p -l "$READLEN" -c 1 -rs $((SEED + 8)) -i adpt.fa -o art_ > art.log 2>&1
  run $PY "$BENCH/rcrs/fq2ubam.py" art_1.fq art_2.fq \
      "BreWeRY $LABEL benchmark vi_$dm: gargammel fragSim|deamSim -matfile $dm|adptSim -l $READLEN|art_illumina HS25 2x$READLEN, seed $SEED" \
      2> fq2ubam.log | samtools view -b -o raw.bam -
  run "$LEEHOM" --ancientdna --seed $((SEED + 9)) -o reads.bam raw.bam > leeHom.log 2>&1
  run samtools fastq -N -0 merged.fq.gz -1 r1.fq.gz -2 r2.fq.gz -s singletons.fq.gz reads.bam 2> samtools_fastq.log
  gzip -f dmg.fa
  rm -f adpt.fa art_1.fq art_2.fq raw.bam
  echo "[$LABEL/simulate] vi_$dm done in $((SECONDS - t0)) s: $(grep -o 'Total.*' leeHom.log | head -1)" >&2
}
export -f make_dataset
for dm in $DAMAGES; do echo "$dm"; done | xargs -P "$JOBS" -I{} bash -c 'set -euo pipefail; make_dataset "$@"' _ {}

# ---------------------------------------------------------------- manifest
bash "$BENCH/chr1/dataset_stats.sh" "$OUT" > "$OUT/datasets.tsv"
column -t "$OUT/datasets.tsv" >&2

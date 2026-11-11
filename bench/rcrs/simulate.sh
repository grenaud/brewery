#!/usr/bin/env bash
# simulate.sh -- rCRS aDNA benchmark datasets with gargammel + leeHom (fixed seeds).
#
#   bash bench/rcrs/simulate.sh            (all defaults; skips datasets that already exist)
#   LENS="vi" DAMAGES="dhigh extreme" FORCE=1 bash bench/rcrs/simulate.sh
#
# Pipeline (per length distribution LD; the same molecules are reused for every damage level):
#   fragSim -f lengths/LD.tsv  (mt: --circ chrM on rCRS; numt: hg38 NuMT contigs; bact: --circ C. coli)
#     -> gargammel_truth.py combine (verify vs reference, ids mt_/numt_/bact_NNNNNNN, shuffle)
#   per damage D:
#     deamSim -matfile matrices/D -> gargammel_truth.py damage (truth.tsv.gz)
#     -> adptSim -l READLEN -artp -> art_illumina -ss HS25 -amp -na -p -l READLEN -c 1
#     -> fq2ubam.py | samtools view -b (raw.bam: MPI-style unaligned pairs, adapters present)
#     -> leeHom --ancientdna (reads.bam: merged reads, flag 4 + FF:i:2/3, and unmerged pairs 77/141)
#     -> samtools fastq -N (merged.fq.gz, r1.fq.gz, r2.fq.gz)
#   'perfect' dev sets (PERFECT_LENS): fragSim | deamSim only, one read per molecule, constant
#     quality, no adapters / sequencing errors / merging (merged.fq.gz + reads.bam + truth.tsv.gz)
#
# Environment (all optional):
#   BREWERY OUT LENS DAMAGES PERFECT_LENS PERFECT_DAMAGES N_MT N_NUMT N_BACT
#   P_N_MT P_N_NUMT P_N_BACT READLEN SEED JOBS FORCE
set -euo pipefail

BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
OUT=$(realpath -m "${OUT:-$BREWERY/data/sim/rcrs}")
LENS=${LENS:-vi ch}
DAMAGES=${DAMAGES:-none dmid dhigh single extreme ssextreme}
PERFECT_LENS=${PERFECT_LENS-vi}   # set to "" for no perfect sets
PERFECT_DAMAGES=${PERFECT_DAMAGES:-$DAMAGES}
N_MT=${N_MT:-100000}
N_NUMT=${N_NUMT:-1000}
N_BACT=${N_BACT:-30000}
P_N_MT=${P_N_MT:-20000}
P_N_NUMT=${P_N_NUMT:-200}
P_N_BACT=${P_N_BACT:-6000}
READLEN=${READLEN:-125}
SEED=${SEED:-1021}
JOBS=${JOBS:-6}
FORCE=${FORCE:-0}

G=$BREWERY/third_party/gargammel
LEEHOM=$BREWERY/third_party/leeHom/src/leeHom
BENCH=$BREWERY/bench
REF=$BREWERY/data/ref/rCRS/rCRS.fa
SRC=$BREWERY/data/sim/sources
MAT=$BREWERY/data/sim/matrices
LEN=$BREWERY/data/sim/lengths
PY="python3 -I"
export BREWERY OUT N_MT N_NUMT N_BACT P_N_MT P_N_NUMT P_N_BACT READLEN SEED FORCE G LEEHOM BENCH REF SRC MAT LEN PY

bash "$BENCH/rcrs/prepare_sources.sh"
for b in "$G/src/fragSim" "$G/src/deamSim" "$G/src/adptSim" "$G/art_src_MountRainier/art_illumina" "$LEEHOM"; do
  [ -x "$b" ] || { echo "[simulate] missing $b (build gargammel / leeHom first)" >&2; exit 1; }
done
# fragSim must carry the circular-wrap fix (bench/rcrs/patches/gargammel_fragSim_circ_wrap.patch);
# `combine` re-checks every fragment against the reference anyway.
grep -q "BreWeRY patch" "$G/src/fragSim.cpp" || { echo "[simulate] apply bench/rcrs/patches/gargammel_fragSim_circ_wrap.patch to $G and rebuild fragSim" >&2; exit 1; }
mkdir -p "$OUT"

run() { echo "+ $*" >> cmd.log; "$@"; }
export -f run

# ---------------------------------------------------------------- molecules per LD
make_frags() {  # name lenfile n_mt n_numt n_bact seed_offset
  local name=$1 lf=$2 nm=$3 nn=$4 nb=$5 so=$6 d=$OUT/frags_$1
  if [ "$FORCE" != 1 ] && [ -s "$d/frags.tsv.gz" ]; then return 0; fi
  rm -rf "$d"; mkdir -p "$d"; cd "$d"
  echo "[simulate] molecules $name: mt=$nm numt=$nn bact=$nb" >&2
  run "$G/src/fragSim" --seed $((SEED + so + 1)) -n "$nm" -f "$lf" --circ chrM "$REF" 2> fragSim_mt.log | gzip -c > src_mt.fa.gz
  run "$G/src/fragSim" --seed $((SEED + so + 2)) -n "$nn" -f "$lf" "$SRC/numts_hg38.fa" 2> fragSim_numt.log | gzip -c > src_numt.fa.gz
  run "$G/src/fragSim" --seed $((SEED + so + 3)) -n "$nb" -f "$lf" --circ NC_022660.1 "$SRC/ccoli_NC_022660.1.fa" 2> fragSim_bact.log | gzip -c > src_bact.fa.gz
  run $PY "$BENCH/rcrs/gargammel_truth.py" combine --seed $((SEED + so + 4)) --out-fa frags.fa.gz --out-tsv frags.tsv.gz \
    "mt=src_mt.fa.gz=$REF=chrM" "numt=src_numt.fa.gz=$SRC/numts_hg38.fa" \
    "bact=src_bact.fa.gz=$SRC/ccoli_NC_022660.1.fa=NC_022660.1" 2> combine.log
  cat combine.log >&2
}

# ---------------------------------------------------------------- one full dataset
make_dataset() {  # ld damage
  local ld=$1 dm=$2 d=$OUT/${1}_$2 f=$OUT/frags_$1
  if [ "$FORCE" != 1 ] && [ -s "$d/reads.bam" ] && [ -s "$d/r2.fq.gz" ]; then return 0; fi
  rm -rf "$d"; mkdir -p "$d"; cd "$d"
  local t0=$SECONDS
  run "$G/src/deamSim" --seed $((SEED + 5)) -matfile "$MAT/$dm" "$f/frags.fa.gz" 2> deamSim.log > dmg.fa
  run $PY "$BENCH/rcrs/gargammel_truth.py" damage --frags "$f/frags.fa.gz" --damaged dmg.fa --tsv "$f/frags.tsv.gz" --out truth.tsv.gz 2> damage.log
  run "$G/src/adptSim" --seed $((SEED + 6)) -l "$READLEN" -artp adpt.fa dmg.fa 2> adptSim.log
  run "$G/art_src_MountRainier/art_illumina" -ss HS25 -amp -na -p -l "$READLEN" -c 1 -rs $((SEED + 7)) -i adpt.fa -o art_ > art.log 2>&1
  run $PY "$BENCH/rcrs/fq2ubam.py" art_1.fq art_2.fq \
      "BreWeRY rCRS benchmark ${ld}_$dm: gargammel fragSim|deamSim -matfile $dm|adptSim -l $READLEN|art_illumina HS25 2x$READLEN, seed $SEED" \
      2> fq2ubam.log | samtools view -b -o raw.bam -
  run "$LEEHOM" --ancientdna --seed $((SEED + 8)) -o reads.bam raw.bam > leeHom.log 2>&1
  run samtools fastq -N -0 merged.fq.gz -1 r1.fq.gz -2 r2.fq.gz -s singletons.fq.gz reads.bam 2> samtools_fastq.log
  gzip -f dmg.fa
  rm -f adpt.fa art_1.fq art_2.fq
  echo "[simulate] ${ld}_$dm done in $((SECONDS - t0)) s: $(grep -o 'Total.*' leeHom.log | head -1)" >&2
}

# ---------------------------------------------------------------- perfect (fragSim|deamSim) set
make_perfect() {  # ld damage
  local ld=$1 dm=$2 d=$OUT/perfect_${1}_$2 f=$OUT/frags_perfect_$1
  if [ "$FORCE" != 1 ] && [ -s "$d/reads.bam" ]; then return 0; fi
  rm -rf "$d"; mkdir -p "$d"; cd "$d"
  run "$G/src/deamSim" --seed $((SEED + 105)) -matfile "$MAT/$dm" "$f/frags.fa.gz" 2> deamSim.log > dmg.fa
  run $PY "$BENCH/rcrs/gargammel_truth.py" damage --frags "$f/frags.fa.gz" --damaged dmg.fa --tsv "$f/frags.tsv.gz" --out truth.tsv.gz 2> damage.log
  run $PY "$BENCH/rcrs/gargammel_truth.py" fastq --in dmg.fa --out merged.fq.gz --qual I --sam - 2> fastq.log | samtools view -b -o reads.bam -
  gzip -f dmg.fa
  echo "[simulate] perfect_${ld}_$dm done" >&2
}
export -f make_frags make_dataset make_perfect

for ld in $LENS; do make_frags "$ld" "$LEN/$ld.tsv" "$N_MT" "$N_NUMT" "$N_BACT" 0; done
for ld in $PERFECT_LENS; do make_frags "perfect_$ld" "$LEN/$ld.tsv" "$P_N_MT" "$P_N_NUMT" "$P_N_BACT" 100; done

{
  for ld in $LENS; do for dm in $DAMAGES; do echo "make_dataset $ld $dm"; done; done
  for ld in $PERFECT_LENS; do for dm in $PERFECT_DAMAGES; do echo "make_perfect $ld $dm"; done; done
} | xargs -P "$JOBS" -I{} bash -c "set -euo pipefail; {}"

# ---------------------------------------------------------------- manifest
bash "$BENCH/rcrs/dataset_stats.sh" "$OUT" > "$OUT/datasets.tsv"
column -t "$OUT/datasets.tsv" >&2

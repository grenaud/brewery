#!/usr/bin/env bash
# prepare.sh -- reference and decoy sources of the chr1 gargammel benchmark.  Idempotent: every
# step is skipped if its output exists.
#
#   bash bench/chr1/prepare.sh
#
# Produces
#   data/ref/hg38_chr1/chr1.fa (+ .fai, bwa index, bwa_index.time)   chr1 of hg38, upper case
#       (extracted with `samtools faidx` from data/ref/hg38_full/hg38_primary.fa; nothing else of
#        hg38 is read)
#   data/sim/sources/ecoli_NC_000913.3.fa(.fai)    E. coli K-12 MG1655 (from data/ref/ecoli_k12_mg1655)
#   data/sim/sources/random_1M.fa(.fai)            1 Mbp of uniform random ACGT (seed 1), the
#                                                  "random" decoy (unrelated, non-genomic DNA)
#   + data/sim/sources/ccoli_NC_022660.1.fa, matrices and length files of bench/rcrs/prepare_sources.sh
set -euo pipefail

BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
BWA=${BWA:-bwa}
HG38=${HG38:-$BREWERY/data/ref/hg38_full/hg38_primary.fa}
REFDIR=$BREWERY/data/ref/hg38_chr1
SRC=$BREWERY/data/sim/sources
TIME=/usr/bin/time
mkdir -p "$REFDIR" "$SRC"
log() { echo "[chr1/prepare] $(date +%T) $*" >&2; }

# rCRS sources (C. coli, damage matrices, length distributions); its NuMT step needs a bwa-indexed
# hg38 only when data/sim/sources/numts_hg38.fa is missing (it is not used here)
[ -s "$SRC/ccoli_NC_022660.1.fa" ] && [ -s "$BREWERY/data/sim/lengths/vi.tsv" ] || bash "$BREWERY/bench/rcrs/prepare_sources.sh"

if [ ! -s "$REFDIR/chr1.fa" ]; then
  log "extracting chr1 from $HG38"
  samtools faidx "$HG38" chr1 | awk '/^>/{print ">chr1"; next} {print toupper($0)}' > "$REFDIR/chr1.fa.tmp"
  mv "$REFDIR/chr1.fa.tmp" "$REFDIR/chr1.fa"
fi
[ -s "$REFDIR/chr1.fa.fai" ] || samtools faidx "$REFDIR/chr1.fa"
if [ ! -s "$REFDIR/chr1.fa.sa" ]; then
  log "bwa index chr1"
  $TIME -f "%e %U %S %M" -o "$REFDIR/bwa_index.time" $BWA index "$REFDIR/chr1.fa" > "$REFDIR/bwa_index.log" 2>&1
fi

if [ ! -s "$SRC/ecoli_NC_000913.3.fa" ]; then
  awk '/^>/{print ">NC_000913.3"; next} {print toupper($0)}' "$BREWERY/data/ref/ecoli_k12_mg1655/NC_000913.3.fa" > "$SRC/ecoli_NC_000913.3.fa"
fi
[ -s "$SRC/ecoli_NC_000913.3.fa.fai" ] || samtools faidx "$SRC/ecoli_NC_000913.3.fa"

if [ ! -s "$SRC/random_1M.fa" ]; then
  python3 -I -c '
import random, sys
r = random.Random(1)
s = "".join(r.choice("ACGT") for _ in range(1000000))
sys.stdout.write(">random_1M\n" + "".join(s[i:i + 60] + "\n" for i in range(0, len(s), 60)))
' > "$SRC/random_1M.fa"
fi
[ -s "$SRC/random_1M.fa.fai" ] || samtools faidx "$SRC/random_1M.fa"
log "sources ready"

#!/usr/bin/env bash
# prepare_sources.sh -- reference, decoy sources, damage matrices and length distributions
# for the rCRS gargammel benchmark.  Idempotent: every step is skipped if its output exists.
#
#   bash bench/rcrs/prepare_sources.sh
#
# Produces
#   data/ref/rCRS/rCRS.fa (+ .fai, bwa index)     rCRS = NC_012920.1, contig renamed to chrM
#   data/sim/sources/ccoli_NC_022660.1.fa(.fai)    Campylobacter coli 15-537360 (SAFARI's bacterium)
#   data/sim/sources/numts_hg38.fa(.fai,.bed)      high-identity NuMTs of hg38 (+-100 bp flanks)
#   data/sim/matrices/{none,dmid,dhigh,single,extreme,ssextreme}{5,3}.dat
#   data/sim/lengths/{vi,ch}.tsv                   fragSim -f size-frequency files
# Downloads go to new directories (dl_*); downloaded files are only read as data.
set -euo pipefail

BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
BWA=${BWA:-bwa}
HG38=${HG38:-$BREWERY/data/ref/hg38_full/hg38_primary.fa}   # read-only; only needed for NuMTs
SAFARI_DATA_COMMIT=${SAFARI_DATA_COMMIT:-68a17f0daecb4c0934b9579b037fbd7751ad7b7d}
BENCH=$BREWERY/bench
REFDIR=$BREWERY/data/ref/rCRS
SRC=$BREWERY/data/sim/sources
MAT=$BREWERY/data/sim/matrices
LEN=$BREWERY/data/sim/lengths
EFETCH="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
mkdir -p "$REFDIR" "$SRC" "$MAT" "$LEN"

log() { echo "[prepare_sources] $*" >&2; }

# normalise a downloaded single-record FASTA: new name, upper case, 60 columns
norm_fasta() {  # in out header
  python3 -I -c '
import sys
src, dst, hdr = sys.argv[1:4]
seq = "".join(l.strip() for l in open(src) if not l.startswith(">")).upper()
assert seq and set(seq) <= set("ACGTN"), "unexpected FASTA content in " + src
with open(dst, "w") as o:
    o.write(">" + hdr + "\n")
    for i in range(0, len(seq), 60):
        o.write(seq[i:i + 60] + "\n")
' "$1" "$2" "$3"
}

fetch_ncbi() {  # accession dir
  if [ ! -s "$2/$1.fasta" ]; then
    mkdir -p "$2"
    log "downloading $1 from NCBI"
    curl -sSf -o "$2/$1.fasta" "${EFETCH}$1"
  fi
}

# ------------------------------------------------------------------ rCRS
if [ ! -s "$REFDIR/rCRS.fa" ]; then
  fetch_ncbi NC_012920.1 "$REFDIR/dl_ncbi_NC_012920.1"
  norm_fasta "$REFDIR/dl_ncbi_NC_012920.1/NC_012920.1.fasta" "$REFDIR/rCRS.fa" \
    "chrM NC_012920.1 Homo sapiens mitochondrion complete genome (rCRS)"
fi
[ -s "$REFDIR/rCRS.fa.fai" ] || samtools faidx "$REFDIR/rCRS.fa"
[ -s "$REFDIR/rCRS.fa.sa" ] || $BWA index "$REFDIR/rCRS.fa" > "$REFDIR/bwa_index.log" 2>&1

# ------------------------------------------------------------------ C. coli
if [ ! -s "$SRC/ccoli_NC_022660.1.fa" ]; then
  fetch_ncbi NC_022660.1 "$SRC/dl_ncbi_NC_022660.1"
  norm_fasta "$SRC/dl_ncbi_NC_022660.1/NC_022660.1.fasta" "$SRC/ccoli_NC_022660.1.fa" \
    "NC_022660.1 Campylobacter coli 15-537360 complete genome"
fi
[ -s "$SRC/ccoli_NC_022660.1.fa.fai" ] || samtools faidx "$SRC/ccoli_NC_022660.1.fa"

# ------------------------------------------------------------------ NuMTs
# rCRS cut into 150-bp tiles (step 50, wrapping the origin), `bwa mem -a` against hg38,
# nuclear hits with identity >= 0.80 over >= 100 bp, merged within 300 bp, padded 100 bp.
if [ ! -s "$SRC/numts_hg38.fa" ]; then
  if [ ! -s "$HG38.sa" ]; then
    echo "[prepare_sources] NuMT step needs a bwa-indexed hg38 at $HG38 (set HG38=...)" >&2; exit 1
  fi
  W=$(mktemp -d "${TMPDIR:-/tmp}/numts.XXXXXX")
  python3 -I "$BENCH/rcrs/numts.py" tiles "$REFDIR/rCRS.fa" 150 50 > "$W/tiles.fa"
  log "aligning rCRS tiles to hg38 (loads the hg38 index, ~5.5 GB RAM)"
  $BWA mem -t "${THREADS:-8}" -a "$HG38" "$W/tiles.fa" > "$W/tiles.sam" 2> "$W/bwa_mem.log"
  python3 -I "$BENCH/rcrs/numts.py" regions 0.80 100 300 100 < "$W/tiles.sam" > "$SRC/numts_hg38.bed"
  awk '{printf "%s:%d-%d\n",$1,$2+1,$3}' "$SRC/numts_hg38.bed" > "$W/regions"
  samtools faidx "$HG38" -r "$W/regions" \
    | awk '/^>/{split(substr($0,2),a,/[:-]/); printf(">numt_%s_%d_%d\n",a[1],a[2]-1,a[3]); next} {print toupper($0)}' \
    > "$SRC/numts_hg38.fa"
  rm -rf "$W"
fi
[ -s "$SRC/numts_hg38.fa.fai" ] || samtools faidx "$SRC/numts_hg38.fa"

# ------------------------------------------------------------------ damage matrices
for d in none dmid dhigh single; do
  for e in 5 3; do
    if [ ! -s "$MAT/$d$e.dat" ]; then
      D=$MAT/dl_safari_paper_data_${SAFARI_DATA_COMMIT:0:7}
      mkdir -p "$D"
      [ -s "$D/$d$e.dat" ] || curl -sSf -o "$D/$d$e.dat" \
        "https://raw.githubusercontent.com/JoshuaDanielRubin/SAFARI_paper_data/$SAFARI_DATA_COMMIT/linear_experiment/human_mito/$d$e.dat"
      # data only: accept nothing but a header + rows of numbers and [a..b] ranges
      if ! awk -F'\t' 'NR==1{ok=($2=="A>C" && NF==13); next} {if(NF!=13 || $1 !~ /^-?[0-9]+$/) ok=0} END{exit !ok}' "$D/$d$e.dat"; then
        echo "[prepare_sources] unexpected content in $D/$d$e.dat" >&2; exit 1
      fi
      cp "$D/$d$e.dat" "$MAT/$d$e.dat"
    fi
  done
done
for d in extreme ssextreme; do
  [ -s "$MAT/${d}5.dat" ] || python3 -I "$BENCH/rcrs/make_inputs.py" matrix "$d" "$MAT"
done

# ------------------------------------------------------------------ length distributions
for l in vi ch; do
  [ -s "$LEN/$l.tsv" ] || python3 -I "$BENCH/rcrs/make_inputs.py" lengths "$l" > "$LEN/$l.tsv"
done
log "sources ready"

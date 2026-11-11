#!/usr/bin/env bash
# Validates the oracle against bwa 0.7.17 on rCRS simulations (docs/ORACLE.md, sections 7.3-7.4):
#   compare.txt   --bwa-compat oracle vs bwa: placement, score, X0/X1/MAPQ (span level)
#   superset.txt  default-mode oracle with -N (window = every accepted locus) vs bwa: every read
#                 bwa maps must be mapped (extra = 0), and every bwa primary/XA locus must be an
#                 accepted oracle locus (not_in_window = 0, no xa_not_in_window)
#
#   bash tools/oracle/tests/bwa_compat.sh [OUTDIR]      (default: ${TMPDIR:-/tmp}/brewery_oracle_bwa_compat)
#
# Environment:
#   DATASETS  dataset:nreads list (nreads 0 = all)
#             [perfect_vi_none:0 perfect_vi_single:0 perfect_vi_dmid:0 perfect_vi_dhigh:0
#              perfect_vi_extreme:0 perfect_vi_ssextreme:0 vi_dhigh:5000 vi_extreme:5000]
#   BWA_OPTS  [-n 0.01 -o 2 -l 16500]
#   THREADS   [4]
#   BWA       [bwa]
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
root=$(cd "$here/../../.." && pwd)
out=${1:-${TMPDIR:-/tmp}/brewery_oracle_bwa_compat}
DATASETS=${DATASETS:-"perfect_vi_none:0 perfect_vi_single:0 perfect_vi_dmid:0 perfect_vi_dhigh:0 perfect_vi_extreme:0 perfect_vi_ssextreme:0 vi_dhigh:5000 vi_extreme:5000"}
BWA_OPTS=${BWA_OPTS:-"-n 0.01 -o 2 -l 16500"}
THREADS=${THREADS:-4}
BWA=${BWA:-bwa}
ref=$root/data/ref/rCRS/rCRS.fa
oracle=$root/tools/oracle/oracle

make -s -C "$root/tools/oracle" oracle
mkdir -p "$out"
for spec in $DATASETS; do
  ds=${spec%%:*}
  n=${spec##*:}
  d=$out/$ds
  mkdir -p "$d"
  src=$root/data/sim/rcrs/$ds/merged.fq.gz
  if [[ $n == 0 ]]; then zcat "$src" > "$d/reads.fq"; else (zcat "$src" || true) | head -n $((4 * n)) > "$d/reads.fq"; fi
  # shellcheck disable=SC2086
  "$BWA" aln -t "$THREADS" $BWA_OPTS "$ref" "$d/reads.fq" > "$d/reads.sai" 2> "$d/bwa_aln.log"
  "$BWA" samse "$ref" "$d/reads.sai" "$d/reads.fq" > "$d/bwa.sam" 2> "$d/bwa_samse.log"
  # shellcheck disable=SC2086
  /usr/bin/time -f "%e s %M KB" -o "$d/oracle.time" \
    "$oracle" --bwa-compat --window --junctions --stats -t "$THREADS" $BWA_OPTS "$ref" "$d/reads.fq" \
    > "$d/oracle_compat.tsv" 2> "$d/oracle.log"
  python3 -I "$root/tools/oracle/compare.py" --list "$d/discrepancies.tsv" "$d/oracle_compat.tsv" "$d/bwa.sam" \
    > "$d/compare.txt" || true
  # shellcheck disable=SC2086
  "$oracle" -N --window --junctions -t "$THREADS" $BWA_OPTS "$ref" "$d/reads.fq" > "$d/oracle_default_N.tsv"
  python3 -I "$root/tools/oracle/compare.py" --counts span "$d/oracle_default_N.tsv" "$d/bwa.sam" \
    > "$d/superset.txt" || true
  echo "== $ds ($(cat "$d/oracle.time"))"
  cat "$d/compare.txt"
  echo "-- superset (default mode, -N):"
  grep -E "^(best_locus|missed|missed_junction|extra|suboptimal_locus|not_in_window|xa_not_in_window) " "$d/superset.txt"
done

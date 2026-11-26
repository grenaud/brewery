#!/usr/bin/env bash
# 09_run_all.sh <genome> [methods...] -- runs every method on the 9 datasets of a genome, one run at
# a time (T threads each, default 6), skipping runs that already have their evaluation.
set -uo pipefail
source "$(dirname "$0")/config.sh"
G=$1; shift
# brewery_auto is not run since 8fee691 (the same command as brewery: the damage model is estimated by
# default); brewery_fixed is the fixed model of before (--damage 0.3). strobealign_hry stays in MAIN: the
# main method strobealign_hry_as60 filters its alignments.
MAIN="bwa_default bwa_adna bowtie2 strobealign_hry strobealign_hry_as60 brewery"
SUPP="brewery_fixed bowtie2_local bowtie2_vsl brewery_adna brewery_sensitive brewery_const brewery_autoconst"
METHODS=${*:-$MAIN $SUPP}
export T=${T:-6}
if [[ " $METHODS " == *" strobealign_hry "* ]] && [ ! -s "$P/runs/$G/index/strobealign_index/time.map" ]; then
  "$PIPE/05_map.sh" "$G" index strobealign_index
fi
for m in $METHODS; do
  for l in $LEVELS; do for d in $DAMAGES; do
    ds=${G}_div${l}_dmg${d}
    # skip a run only if its evaluation is newer than the reads it was made on
    pr=$P/runs/$G/$ds/$m/per_read.tsv.gz
    [ -s "$pr" ] && [ "$pr" -nt "$P/sim/$G/$ds/merged.fq.gz" ] && continue
    "$PIPE/05_map.sh" "$G" "$ds" "$m" || echo "[run_all] FAILED $G $ds $m" >&2
  done; done
done

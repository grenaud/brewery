#!/usr/bin/env bash
# simulate.sh -- whole-genome (hg38 primary assembly) aDNA benchmark datasets: the chr1 design
# (bench/chr1/simulate.sh: gargammel fragSim with Vindija-like lengths, 300,000 molecules = 45%
# endogenous, 27.5% C. coli, 22.5% E. coli, 5% random; damage none / dhigh / extreme / ssextreme;
# adptSim + ART HS25 2x125 + leeHom merge -> reads.bam + truth.tsv.gz), with the endogenous molecules
# drawn from every sequence of data/ref/hg38_full/hg38_primary.fa (chr1-22, X, Y, M).
#
#   bash bench/hg38/simulate.sh
#
# Output: data/sim/hg38/{frags_vi,vi_<D>}/, data/sim/hg38/datasets.tsv. bench/run_steps.sh (HG38=1)
# aligns a subsample of it. Environment: as bench/chr1/simulate.sh (REF, OUT and LABEL preset here).
set -euo pipefail
BREWERY=${BREWERY:-/home/gabriel/projects/BreWeRY}
export BREWERY LABEL=hg38
export REF=${REF:-$BREWERY/data/ref/hg38_full/hg38_primary.fa} OUT=${OUT:-$BREWERY/data/sim/hg38}
exec bash "$BREWERY/bench/chr1/simulate.sh"

#!/usr/bin/env bash
# run_damage_auto_hg38.sh -- `--damage auto-const` (the constant-rate estimate, called `--damage auto` until
# 2026-11-13) on the hg38 step sets (docs/STATUS.md §6.11, STEPS.md row S4-auto).
# run_steps.sh aligns each hg38 set as two runs (endogenous, decoys), but an estimate from a decoy-only file means
# nothing, so: (1) build the mixed input (the HG38_MOLECULES molecules, endogenous + decoys, as real data) and run
# `--damage auto-const` on it (estimate, CPU, wall); (2) run_steps S4-auto per damage level at that estimate
# (`--damage <est> --damage-decay 0`: the records of the auto run); (3) add the estimation CPU / wall (auto run minus
# the two split runs) to the endo row, so endo + decoy = the real auto run, and rescore. True rates of a set:
#   python3 -I bench/damage_truth_rates.py data/sim/hg38/vi_<dm>/truth.tsv.gz work/steps/data/hg38_m100000/vi_<dm>_endo.bam
# Every run here names its damage model (--damage auto-const, then --damage <est> --damage-decay 0), so the
# estimated default of `brewery aln` since 8fee691 changes nothing in it; the log parse below reads the
# explicit auto-const line, which has no "; estimated by default ..." suffix (and would ignore one).
# The comparison rows S3 (constant model) and S4 (fixed default model) are stored run_steps.sh rows of
# fixed models; to re-measure them with a binary of 8fee691 or later, give run_steps.sh the model
# explicitly: `--damage 0.3 --damage-decay 0` (S3) or `--damage 0.3` (S4).
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
W=${W:-work/autobench}; B=$W/brewery.bin; M=${HG38_MOLECULES:-100000}
D=work/steps/data/hg38_m$M; R=work/steps/runs/S4-auto
IDX=data/ref/hg38_full/hg38_primary.brewery
mkdir -p $W; cp build/brewery $B
for dm in none dhigh extreme ssextreme; do
  [ -s $W/hg38_vi_$dm.bam ] || samtools view -h data/sim/hg38/vi_$dm/reads.bam | awk -F'\t' 'NR == FNR {k[$1]; next} /^@/ || ($1 in k)' $D/ids.txt - \
    | samtools view -b -o $W/hg38_vi_$dm.bam -
  /usr/bin/time -f "%e %U %S %M" -o $W/hg38_auto_$dm.time $B aln -t 6 -n 0.01 -o 2 -l 16500 --damage auto-const $IDX $W/hg38_vi_$dm.bam \
    2> $W/hg38_auto_$dm.log | samtools view -b -o $W/hg38_auto_$dm.bam -
done
for dm in none dhigh extreme ssextreme; do
  est=$(sed -n 's/.*--damage auto-const: \(fallback \)\{0,1\}rate \([0-9.]*\) .*/\2/p' $W/hg38_auto_$dm.log | head -1)
  echo "$dm estimate $est"
  KIND=mode HG38=1 CHR1=0 CHR21=0 DATASETS="" HG38_MOLECULES=$M HG38_DAMAGES=$dm \
    bash bench/run_steps.sh S4-auto $B --damage "$est" --damage-decay 0 || echo FAILED $dm
  e=$R/hg38_vi_${dm}_endo; d=$R/hg38_vi_${dm}_decoy
  cp $e/rep1.time $e/final_pass_rep1.txt   # not rep*.time: run_steps reads those
  read mw mu ms mr < $W/hg38_auto_$dm.time; read ew eu es er < $e/final_pass_rep1.txt; read dw du ds dr < $d/rep1.time
  awk -v mw=$mw -v mu=$mu -v ms=$ms -v ew=$ew -v eu=$eu -v es=$es -v er=$er -v dw=$dw -v du=$du -v ds=$ds -v mr=$mr \
    'BEGIN{printf "%.2f %.2f %.2f %d\n", mw-dw, eu+(mu+ms)-(eu+es+du+ds), es, (mr>er?mr:er)}' > $e/rep1.time
done
RESCORE=1 KIND=mode HG38=1 CHR1=0 CHR21=0 DATASETS="" HG38_MOLECULES=$M bash bench/run_steps.sh S4-auto $B --damage auto-const
python3 -I bench/posdmg_cal.py work/steps --group hg38 --ref S4 --labels S3,S4,S4-auto

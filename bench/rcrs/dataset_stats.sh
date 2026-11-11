#!/usr/bin/env bash
# dataset_stats.sh OUTDIR -- one TSV row per dataset directory (OUTDIR/<name>/reads.bam + truth.tsv.gz):
# molecules per source, merged reads / read pairs in reads.bam (total and per source), QC-failed
# records, merged reads containing >=1 damage event, mean merged length.
set -euo pipefail
OUT=$1
printf "dataset\tmolecules\tmt\tnumt\tbact\tmerged\tmerged_mt\tmerged_numt\tmerged_bact\tpairs\tpairs_mt\tpairs_numt\tpairs_bact\tqcfail_records\tmerged_mean_len\tmt_molecules_damaged\tmt_mean_dmg\n"
for d in "$OUT"/*/; do
  d=${d%/}; n=$(basename "$d")
  [ -s "$d/reads.bam" ] && [ -s "$d/truth.tsv.gz" ] || continue
  t=$(zcat "$d/truth.tsv.gz" | awk -F'\t' 'NR>1{n++; c[$2]++; if($2=="mt"){dm+=$11+$12; if($11+$12>0) dd++}} END{printf "%d\t%d\t%d\t%d\t%d\t%.3f", n, c["mt"], c["numt"], c["bact"], dd, (c["mt"]?dm/c["mt"]:0)}')
  b=$(samtools view "$d/reads.bam" | awk -F'\t' '{split($1,a,"_"); s=a[1]; if(and($2,512)) q++;
        if(and($2,1)){ if(and($2,64)){p++; ps[s]++} } else {m++; ms[s]++; ml+=length($10)} }
        END{printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f", m, ms["mt"], ms["numt"], ms["bact"], p, ps["mt"], ps["numt"], ps["bact"], q, (m?ml/m:0)}')
  IFS=$'\t' read -r nmol nmt nnumt nbact ndd mdm <<< "$t"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$n" "$nmol" "$nmt" "$nnumt" "$nbact" "$b" "$ndd" "$mdm"
done

#!/usr/bin/env bash
# dataset_stats.sh OUTDIR -- one TSV row per chr1 dataset (OUTDIR/<name>/reads.bam + truth.tsv.gz):
# molecules per source, merged reads / read pairs in reads.bam (total and endogenous), QC-failed
# records, mean merged length, endogenous molecules with >= 1 damage event, mean damage events.
set -euo pipefail
OUT=$1
printf "dataset\tmolecules\thum\tccoli\tecoli\trnd\tmerged\tmerged_hum\tpairs\tpairs_hum\tqcfail_records\tmerged_mean_len\thum_molecules_damaged\thum_mean_dmg\n"
for d in "$OUT"/*/; do
  d=${d%/}; n=$(basename "$d")
  [ -s "$d/reads.bam" ] && [ -s "$d/truth.tsv.gz" ] || continue
  t=$(zcat "$d/truth.tsv.gz" | awk -F'\t' 'NR>1{n++; c[$2]++; if($2=="hum"){dm+=$11+$12; if($11+$12>0) dd++}}
        END{printf "%d\t%d\t%d\t%d\t%d\t%d\t%.3f", n, c["hum"], c["ccoli"], c["ecoli"], c["rnd"], dd, (c["hum"]?dm/c["hum"]:0)}')
  b=$(samtools view "$d/reads.bam" | awk -F'\t' '{split($1,a,"_"); s=a[1]; if(and($2,512)) q++;
        if(and($2,1)){ if(and($2,64)){p++; ps[s]++} } else {m++; ms[s]++; ml+=length($10)} }
        END{printf "%d\t%d\t%d\t%d\t%d\t%.1f", m, ms["hum"], p, ps["hum"], q, (m?ml/m:0)}')
  IFS=$'\t' read -r nmol nhum ncc nec nrnd ndd mdm <<< "$t"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$n" "$nmol" "$nhum" "$ncc" "$nec" "$nrnd" "$b" "$ndd" "$mdm"
done

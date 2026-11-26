#!/usr/bin/env bash
# 05_map.sh -- aligns one dataset with one method and evaluates it.
#   05_map.sh <genome> <dataset dir name> <method>
# Methods (command lines below; MAPQ filtering happens in the evaluation, not here):
#   bwa_default        bwa aln (defaults: -n 0.04 -o 1 -l 32 -k 2) + samse
#   bwa_adna           bwa aln -n 0.01 -o 2 -l 16500 + samse
#   bowtie2            bowtie2 with the settings recommended for aDNA by Poullet & Orlando (2020)
#   bowtie2_local, bowtie2_vsl   local-mode settings (nf-core/eager default; Tolstoganov & Sahlin 2026)
#   strobealign_hry    strobealign --adna (hybrid RY-mers, Tolstoganov & Sahlin 2026)
#   strobealign_hry_as60  the same alignments with the authors' filter (alignment score > 60)
#   brewery            brewery aln (defaults of 08a1e0b: --fast = -n 0.02 -o 2 -l 16500 and the positional
#                      damage model estimated from the reads, --damage auto, and --max-work 4194304)
#   brewery_fixed      brewery aln --damage 0.3: the fixed positional model 0.3 / decay 0.1 / floor 0.1
#                      (the default before 8fee691)
#   brewery_auto       not run since 8fee691: the same command as brewery (old runs kept)
#   brewery_adna, brewery_sensitive, brewery_const, brewery_floor002, brewery_autoconst   other BreWeRY
#                      settings (Supplement); brewery_fast is the same command as brewery (kept for old runs)
# Every aligner gets the same merged reads (merged.fq.gz) and the same number of threads ($T).
# Wall time, CPU time (user + system) and peak RSS come from GNU time -v around the aligner only.
set -euo pipefail
source "$(dirname "$0")/config.sh"
G=$1; DS=$2; M=$3; T=${T:-8}
if [ "$M" = brewery_auto ]; then echo "[map] $G $DS $M: skipped (the same command as brewery since 8fee691)"; exit 0; fi
D=$P/sim/$G/$DS
IDX=$P/idx/$G
O=$P/runs/$G/$DS/$M; rm -rf "$O"; mkdir -p "$O"; cd "$O"
R=$D/merged.fq.gz
BWA=/home/gabriel/Software/bwa/bwa-0.7.19/bwa
BT2=/home/gabriel/Software/bowtie2/bowtie2-2.5.5-linux-x86_64/bowtie2
STROBE=/home/gabriel/Software/strobealign/strobealign-hry/target/release/strobealign
BREWERY=/home/gabriel/projects/BreWeRY/build-paper/brewery   # 16a9bed (build-paper/README.txt)
# GNU time (GNU_TIME: another copy of it on a machine without GNU time as /usr/bin/time, 32_sequoia_desktop.sh)
TM() { local n=$1; shift; echo "+ $*" >> cmd.log; "${GNU_TIME:-/usr/bin/time}" -v -o "time.$n" "$@"; }

case $M in
  bwa_default)
    TM aln $BWA aln -t "$T" "$IDX/bwa/ref" "$R" > aln.sai 2> aln.log
    TM samse $BWA samse "$IDX/bwa/ref" aln.sai "$R" > out.sam 2> samse.log ;;
  bwa_adna)
    TM aln $BWA aln -t "$T" -n 0.01 -o 2 -l 16500 "$IDX/bwa/ref" "$R" > aln.sai 2> aln.log
    TM samse $BWA samse "$IDX/bwa/ref" aln.sai "$R" > out.sam 2> samse.log ;;
  bowtie2)
    TM map $BT2 -p "$T" $BT2_ARGS -x "$IDX/bowtie2/ref" -U "$R" > out.sam 2> map.log ;;
  bowtie2_local)      # nf-core/eager default for non-UDG data (local mode, sensitive preset)
    TM map $BT2 -p "$T" --local --sensitive-local -x "$IDX/bowtie2/ref" -U "$R" > out.sam 2> map.log ;;
  bowtie2_vsl)        # setting used by Tolstoganov & Sahlin (2026)
    TM map $BT2 -p "$T" --local --very-sensitive-local -x "$IDX/bowtie2/ref" -U "$R" > out.sam 2> map.log ;;
  strobealign_hry)
    # on-the-fly indexing (strobealign's default); the cost of indexing alone is measured once per
    # genome by strobealign_index (one 56 bp read) and subtracted in 06_summarize.py
    # virtual memory capped (STROBE_VMEM_KB, default 27 GB of the 29 GB of the machine) so that an index
    # too large for the machine fails cleanly instead of invoking the kernel's OOM killer
    ( ulimit -v "${STROBE_VMEM_KB:-27000000}"; TM map $STROBE $STROBE_ARGS -v -t "$T" "${REF[$G]}" "$R" > out.sam 2> map.log ) ;;
  strobealign_index)
    printf '@dummy\n%s\n+\n%s\n' "$(printf 'ACGT%.0s' $(seq 14))" "$(printf 'IIII%.0s' $(seq 14))" > one.fq
    ( ulimit -v "${STROBE_VMEM_KB:-27000000}"; TM map $STROBE $STROBE_ARGS -v -r 56 -t "$T" "${REF[$G]}" one.fq > out.sam 2> map.log ) || { echo "[map] $G strobealign index failed (memory?): $(grep -i -E 'memory|alloc' map.log | head -2)"; exit 1; }
    rm -f one.fq out.sam; echo "[map] $G strobealign index cost: $(grep -E 'Elapsed' time.map | awk '{print $NF}')"; exit 0 ;;
  strobealign_hry_as60)
    # the post-alignment filter of the strobealign-HRY benchmark (Tolstoganov & Sahlin 2026): only alignments
    # with a strobealign alignment score (AS) above 60 are kept; the others are set unmapped. Same run and
    # timing as strobealign_hry.
    S=$P/runs/$G/$DS/strobealign_hry
    [ -s "$S/out.bam" ] || { echo "run strobealign_hry first" >&2; exit 1; }
    cp "$S"/time.* "$S"/map.log .
    samtools view -h "$S/out.bam" | awk 'BEGIN{OFS="\t"} /^@/ {print; next}
      { as=-1; for (i=12; i<=NF; i++) if ($i ~ /^AS:i:/) as=substr($i,6)+0
        if (int($2/4)%2==0 && as<=60) { $2=$2+4; $5=0 } print }' > out.sam ;;
  brewery)
    TM map $BREWERY aln -t "$T" --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  brewery_fixed)       # the fixed positional model (the default before 8fee691)
    TM map $BREWERY aln -t "$T" --damage 0.3 --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  brewery_fast)
    TM map $BREWERY aln -t "$T" --fast --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  brewery_adna)        # bwa's aDNA budget -n 0.01 (the default before 609d0c4)
    TM map $BREWERY aln -t "$T" --adna --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  brewery_autoconst)   # constant damage rate estimated from the reads
    TM map $BREWERY aln -t "$T" --damage auto-const --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  brewery_sensitive)
    TM map $BREWERY aln -t "$T" --sensitive --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  brewery_floor002)   # positional model with an interior rate typical of real libraries (0.01-0.03; docs/CALIBRATION.md)
    TM map $BREWERY aln -t "$T" --damage-floor 0.02 --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  brewery_const)
    TM map $BREWERY aln -t "$T" --damage-decay 0 --sam -f out.sam "$IDX/brewery/ref" "$R" 2> map.log ;;
  *) echo "unknown method $M" >&2; exit 1 ;;
esac
rm -f aln.sai
# evaluation: one row per read (outcome correct / wrong / unmapped for endogenous reads, mapped or
# not for bacterial reads, with MAPQ); a read is correct if it maps to the true contig and strand
# with its start or end within 10 bp of the truth (BreWeRY bench/eval_gargammel.py)
# Empirical datasets (sim/<genome>/emp_*, no truth): reads mapped per MAPQ threshold and the damage
# pattern of the mapped reads instead (20_empirical_stats.py).
if [ -s "$D/truth.tsv.gz" ]; then
$PY "$BENCH/eval_gargammel.py" --truth "$D/truth.tsv.gz" --endo endo --dataset "$DS" --aligner "$M" \
    --per-read per_read.tsv.gz --expect-n "$(($(zcat "$R" | wc -l) / 4))" out.sam > eval.txt 2> eval.log
else
$PY "$PIPE/20_empirical_stats.py" --dataset "$DS" --aligner "$M" --n-reads "$(($(zcat "$R" | wc -l) / 4))" out.sam > emp.txt 2> eval.log
fi
samtools view -b -o out.bam out.sam && rm -f out.sam
echo "[map] $G $DS $M: $(grep -h -E 'Elapsed' time.* | awk '{print $NF}' | tr '\n' ' ')"

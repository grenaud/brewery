#!/usr/bin/env bash
# Builds the index of one aligner for one reference genome.
#   01_index.sh <genome: hg38|yeast|human|sequoia> <tool: bwa|bowtie2|brewery|strobealign>
# References are never modified: each index directory holds a symlink to the FASTA in ~/Data/Genomes.
# Wall time, CPU time and peak memory are recorded with GNU time (-v) in <prefix>.time.
set -euo pipefail
G=$1; T=$2
P=/home/gabriel/projects/BreWeRY/data/paper
case $G in
  yeast)   REF=/home/gabriel/Data/Genomes/CASBOM01.1.fsa_nt ;;
  human)   REF=/home/gabriel/Data/Genomes/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna ;;
  sequoia) REF=/home/gabriel/Data/Genomes/GCA_007115665.2_SEGI.2.0_genomic.fna ;;
  hg38)    REF=/home/gabriel/projects/BreWeRY/data/paper/ref/hg38_primary.fa ;;   # GRCh38 primary chromosomes (config.sh)
  *) echo "unknown genome $G" >&2; exit 1 ;;
esac
BWA=/home/gabriel/Software/bwa/bwa-0.7.19/bwa
BT2=/home/gabriel/Software/bowtie2/bowtie2-2.5.5-linux-x86_64
BREWERY=/home/gabriel/projects/BreWeRY/build-paper/brewery   # 8fee691; index format unchanged since 609d0c4
STROBE=/home/gabriel/Software/strobealign/strobealign-hry/target/release/strobealign
D=$P/idx/$G/$T; mkdir -p "$D"; cd "$D"
ln -sf "$REF" ref.fa; ln -sf "$REF.fai" ref.fa.fai
TIME="${GNU_TIME:-/usr/bin/time} -v -o $D/index.time"
case $T in
  bwa)         $TIME $BWA index -a bwtsw -p ref ref.fa > index.log 2>&1 ;;
  bowtie2)     $TIME $BT2/bowtie2-build --threads ${THREADS:-4} ${BT2_BUILD_ARGS:-} ref.fa ref > index.log 2>&1 ;;
  brewery)     $TIME $BREWERY index -p ref ref.fa > index.log 2>&1 ;;
  # strobealign derives its seed parameters from the read length (-r); the simulated merged reads
  # have a mean length of about 56 bp (cth842 insert sizes), so the index is built for -r 56.
  strobealign) $TIME $STROBE --adna -r 56 -t ${THREADS:-4} -i ref.fa > index.log 2>&1 ;;
esac
echo "$G $T done: $(grep -E 'Elapsed|Maximum resident' index.time | tr '\n' ' ')"

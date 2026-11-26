#!/usr/bin/env bash
# chm13_desktop_setup.sh -- run ON THE DESKTOP: T2T-CHM13 part of the 10M study (Supplement), as for the giant sequoia
# (SEQUOIA_DESKTOP.md). Copies what CHM13 needs, checks it, then (with "run") simulates and aligns the nine CHM13 datasets
# with 32_sequoia_desktop.sh (GENOME=human), and afterwards re-measures strobealign-HRY's indexing cost on the giant sequoia
# (the first measurement used the AVX-512 binary and failed). Resumable (rsync, and the driver keeps finished runs).
#
#   bash chm13_desktop_setup.sh           copy + check
#   bash chm13_desktop_setup.sh run       copy + check, then start the runs in the background
#
# Your own BreWeRY clone is not touched: only manuscript/pipeline, three bench scripts and build-paper are refreshed.
set -euo pipefail

SERVER=${SERVER:?set SERVER=user@host, the machine that holds the data}
KEY=${KEY:-$HOME/.ssh/id_ed25519}
SRV_SSH="ssh -i $KEY"
FIR=${FIR:?set FIR=user@host, the cluster that holds the indexes}
FIR_DIR=${FIR_DIR:?set FIR_DIR, the BreWeRY directory on that cluster}
D=/home/gabriel/projects/BreWeRY/data/paper
PIPE=/home/gabriel/projects/BreWeRY/manuscript/pipeline
GEN=/home/gabriel/Data/Genomes
SW=/home/gabriel/Software
REFNAME=GCF_009914755.1_T2T-CHM13v2.0_genomic.fna
say() { echo; echo "=== $*"; }

[ -d /home/gabriel ] || { echo "/home/gabriel does not exist: sudo ln -s \"\$HOME\" /home/gabriel"; exit 1; }
mkdir -p "$GEN" "$D/logs" /home/gabriel/projects/BreWeRY/manuscript /home/gabriel/projects/BreWeRY/bench/rcrs

say "pipeline and evaluation scripts, BreWeRY paper binary (16a9bed)"
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/manuscript/pipeline/" "$PIPE/"
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/bench/eval_gargammel.py" /home/gabriel/projects/BreWeRY/bench/
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/bench/rcrs/gargammel_truth.py" \
  "$SERVER:/home/gabriel/projects/BreWeRY/bench/rcrs/fq2ubam.py" /home/gabriel/projects/BreWeRY/bench/rcrs/
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/build-paper/" /home/gabriel/projects/BreWeRY/build-paper/

say "inputs: CHM13 divergence VCFs (bacterial molecules and insert sizes: already there from the sequoia run, refreshed)"
rsync -e "$SRV_SSH" -aR --info=progress2 "$SERVER:$D/./mut/human" "$SERVER:$D/./sim/bact" "$SERVER:$D/./sim/cth842.isize.tsv" "$D/"

say "reference: T2T-CHM13v2.0 (GCF_009914755.1)"
if [ ! -s "$GEN/$REFNAME" ] || [ -L "$GEN/$REFNAME" ]; then
  rm -f "$GEN/$REFNAME"
  rsync -e "$SRV_SSH" -a --info=progress2 "$SERVER:/home/gabriel/Data/$REFNAME.gz" "$GEN/"
  rsync -e "$SRV_SSH" -a "$SERVER:$GEN/$REFNAME.fai" "$GEN/"
  gunzip "$GEN/$REFNAME.gz"
fi

say "software (refreshed; the builds used for the other genomes)"
for s in gargammel leeHom bwa/bwa-0.7.19 bowtie2/bowtie2-2.5.5-linux-x86_64 bam2prof_gh gsl23 gnutime; do
  mkdir -p "$SW/$(dirname "$s")"
  rsync -e "$SRV_SSH" -a --exclude=strobealign "$SERVER:$SW/$s/" "$SW/$s/"
done
# strobealign-HRY: keep the desktop's AVX2 build (identical alignments to the server's AVX-512 build, tested on 500,000 reads)

say "bwa and bowtie2 indexes of CHM13 (built in the first study, on fir)"
mkdir -p "$D/idx/human"
rsync -a --info=progress2 "$FIR:$FIR_DIR/paper_idx/human_bwa/" "$D/idx/human/bwa/"
rsync -a --info=progress2 "$FIR:$FIR_DIR/paper_idx/human_bowtie2/" "$D/idx/human/bowtie2/"

say "check"
cd "$PIPE"
GENOME=human ./32_sequoia_desktop.sh --check || { echo "fix the items above, then rerun this script"; exit 1; }

if [ "${1:-}" = run ]; then
  say "starting: CHM13 (simulation, BreWeRY index, 9 datasets x 7 settings), then the sequoia strobealign index measurement"
  nohup bash -c "
    cd $PIPE
    GENOME=human T=${T:-16} ./32_sequoia_desktop.sh
    rm -rf $D/runs/sequoia/index/strobealign_index
    GENOME=sequoia T=${T:-16} ./32_sequoia_desktop.sh
    echo 'all desktop runs finished' >> $D/logs/human_desktop.log
  " > "$D/logs/human_desktop.nohup" 2>&1 &
  echo "follow it with: tail -f $D/logs/human_desktop.log"
fi
cat <<EOF

When $D/logs/human_desktop.log says "all desktop runs finished", send the results back:
  rsync -e "$SRV_SSH" -aR --exclude=out.bam --exclude=merged.fq.gz $D/./runs/human $D/./runs/sequoia/index $D/./sim/human $D/./idx/human/brewery/index.log $D/./idx/human/brewery/index.time $SERVER:$D/ && rsync -e "$SRV_SSH" -a $D/logs/ $SERVER:$D/logs/desktop/ && echo SENT
EOF

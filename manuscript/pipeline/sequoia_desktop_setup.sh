#!/usr/bin/env bash
# sequoia_desktop_setup.sh -- run ON THE DESKTOP: copies the software and data needed for the giant sequoia
# part of the 10M study (see SEQUOIA_DESKTOP.md), then checks them. Resumable (rsync): rerun after an error.
#
#   bash sequoia_desktop_setup.sh           copy + check
#   bash sequoia_desktop_setup.sh run       copy + check, then start the run in the background
#
# Paths mirror this server's layout under /home/gabriel. If your desktop user is not gabriel, first run:
#   sudo ln -s "$HOME" /home/gabriel
set -euo pipefail

SERVER=${SERVER:?set SERVER=user@host, the machine that holds the data}            # this server (override: SERVER=user@host bash ...)
KEY=${KEY:-$HOME/.ssh/id_ed25519}                     # ssh key for this server
SRV_SSH="ssh -i $KEY"
FIR=${FIR:?set FIR=user@host, the cluster that holds the indexes}
FIR_DIR=${FIR_DIR:?set FIR_DIR, the BreWeRY directory on that cluster}
D=/home/gabriel/projects/BreWeRY/data/paper
PIPE=/home/gabriel/projects/BreWeRY/manuscript/pipeline
GEN=/home/gabriel/Data/Genomes
SW=/home/gabriel/Software
say() { echo; echo "=== $*"; }

[ -d /home/gabriel ] || { echo "/home/gabriel does not exist: sudo ln -s \"\$HOME\" /home/gabriel"; exit 1; }
mkdir -p /home/gabriel/projects "$SW" "$GEN" "$D/logs"

say "BreWeRY pipeline and evaluation scripts (only manuscript/pipeline and bench: your own clone is left alone)"
# Only what the sequoia runs need is copied, into the same paths; .git and the source tree are never touched.
mkdir -p /home/gabriel/projects/BreWeRY/manuscript /home/gabriel/projects/BreWeRY/bench
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/manuscript/pipeline/" /home/gabriel/projects/BreWeRY/manuscript/pipeline/
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/bench/eval_gargammel.py" /home/gabriel/projects/BreWeRY/bench/
mkdir -p /home/gabriel/projects/BreWeRY/bench/rcrs
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/bench/rcrs/gargammel_truth.py" \
  "$SERVER:/home/gabriel/projects/BreWeRY/bench/rcrs/fq2ubam.py" /home/gabriel/projects/BreWeRY/bench/rcrs/

say "BreWeRY paper binary (packed-sa 08a1e0b)"
rsync -e "$SRV_SSH" -a "$SERVER:/home/gabriel/projects/BreWeRY/build-paper/" /home/gabriel/projects/BreWeRY/build-paper/

say "inputs: bacterial molecules, insert sizes, sequoia divergence VCFs"
rsync -e "$SRV_SSH" -aR --info=progress2 "$SERVER:$D/./sim/bact" "$SERVER:$D/./sim/cth842.isize.tsv" "$SERVER:$D/./mut/sequoia" "$D/"

say "reference: giant sequoia SEGI 2.0 (GCA_007115665.2)"
if [ ! -s "$GEN/GCA_007115665.2_SEGI.2.0_genomic.fna" ]; then
  rsync -e "$SRV_SSH" -a --info=progress2 "$SERVER:$GEN/GCA_007115665.2_SEGI.2.0_genomic.fna.gz" \
    "$SERVER:$GEN/GCA_007115665.2_SEGI.2.0_genomic.fna.fai" "$GEN/"
  gunzip "$GEN/GCA_007115665.2_SEGI.2.0_genomic.fna.gz"
fi

say "software (the builds used for hg38 and yeast)"
for s in gargammel leeHom bwa/bwa-0.7.19 bowtie2/bowtie2-2.5.5-linux-x86_64 bam2prof_gh; do
  mkdir -p "$SW/$(dirname "$s")"
  rsync -e "$SRV_SSH" -a "$SERVER:$SW/$s/" "$SW/$s/"
done
mkdir -p "$SW/gnutime"   # GNU time 1.7, the timer of the hg38 and yeast runs (used if the desktop has none)
rsync -e "$SRV_SSH" -a "$SERVER:$SW/gnutime/" "$SW/gnutime/"
mkdir -p "$SW/gsl23"   # GSL 2.5 libraries for art_illumina on systems newer than Ubuntu 20.04
rsync -e "$SRV_SSH" -a "$SERVER:$SW/gsl23/" "$SW/gsl23/"
mkdir -p "$SW/strobealign/strobealign-hry/target/release"
rsync -e "$SRV_SSH" -a "$SERVER:$SW/strobealign/strobealign-hry/target/release/strobealign" "$SW/strobealign/strobealign-hry/target/release/"

say "bwa and bowtie2 indexes of sequoia (built in the first study, on fir)"
mkdir -p "$D/idx/sequoia"
rsync -a --info=progress2 "$FIR:$FIR_DIR/paper_idx/sequoia_bwa/" "$D/idx/sequoia/bwa/"
rsync -a --info=progress2 "$FIR:$FIR_DIR/paper_idx/sequoia_bowtie2/" "$D/idx/sequoia/bowtie2/"

say "check"
cd "$PIPE"
if ! ./32_sequoia_desktop.sh --check; then
  cat <<'EOF'

Fix the items above, then rerun this script. On a system newer than Ubuntu 20.04, two binaries may need a rebuild:
  art_illumina (libgsl.so.23):  normally solved by the copied /home/gabriel/Software/gsl23 (no rebuild needed)
  bam2prof (OpenSSL 1.1):       cd /home/gabriel/Software/bam2prof_gh && make
Keep the copied leeHom and gargammel simulators: they are the builds used for hg38 and yeast.
EOF
  exit 1
fi

if [ "${1:-}" = run ]; then
  say "starting the run (T=${T:-16} threads per run, one run at a time)"
  T=${T:-16} nohup ./32_sequoia_desktop.sh > "$D/logs/sequoia_desktop.nohup" 2>&1 &
  echo "follow it with: tail -f $D/logs/sequoia_desktop.log"
else
  say "ready. Start the run with:"
  echo "  cd $PIPE && T=16 nohup ./32_sequoia_desktop.sh > $D/logs/sequoia_desktop.nohup 2>&1 &"
  echo "  tail -f $D/logs/sequoia_desktop.log"
fi
cat <<EOF

When the log says "sequoia finished", send the results back:
  rsync -e "$SRV_SSH" -aR $D/./runs/sequoia $D/./sim/sequoia $D/./idx/sequoia/brewery/index.log $D/./idx/sequoia/brewery/index.time $SERVER:$D/
  rsync -e "$SRV_SSH" -a $D/logs/ $SERVER:$D/logs/sequoia_desktop/
EOF

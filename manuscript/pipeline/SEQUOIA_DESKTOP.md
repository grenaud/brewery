# Giant sequoia on the desktop

The giant sequoia part of the 10M study (9 datasets of 10 million molecules, 7 aligner settings) runs on
another machine with `32_sequoia_desktop.sh`. The scripts use absolute paths under `/home/gabriel`, so the
desktop mirrors that layout. If your desktop user is not `gabriel`, first run
`sudo ln -s "$HOME" /home/gabriel`.

Needs on the desktop: about 110 GB of free disk, 60 GB of RAM (strobealign's index of the 8.13 Gbp genome
is the largest), `samtools`, `python3` (standard library only), `perl` (the bowtie2 wrapper), GNU `time` (`/usr/bin/time`), `rsync`, and
`ssh` access to this server and to fir.

## 1. Copy software and data (on the desktop)

```sh
SERVER=user@server   # this machine; ssh key ~/.ssh/id_ed25519 (rsync -e "ssh -i ~/.ssh/id_ed25519")
FIR=user@cluster
mkdir -p /home/gabriel/projects /home/gabriel/Software /home/gabriel/Data/Genomes

# The pipeline and evaluation scripts and the paper binary (08a1e0b); an existing BreWeRY clone on the desktop
# (its .git and source tree) is not touched
mkdir -p /home/gabriel/projects/BreWeRY/bench/rcrs
rsync -a $SERVER:/home/gabriel/projects/BreWeRY/manuscript/pipeline/ /home/gabriel/projects/BreWeRY/manuscript/pipeline/
rsync -a $SERVER:/home/gabriel/projects/BreWeRY/bench/eval_gargammel.py /home/gabriel/projects/BreWeRY/bench/
rsync -a $SERVER:/home/gabriel/projects/BreWeRY/bench/rcrs/gargammel_truth.py $SERVER:/home/gabriel/projects/BreWeRY/bench/rcrs/fq2ubam.py \
  /home/gabriel/projects/BreWeRY/bench/rcrs/
rsync -a $SERVER:/home/gabriel/projects/BreWeRY/build-paper/ /home/gabriel/projects/BreWeRY/build-paper/

# Inputs: bacterial molecules (shared by all datasets), insert sizes, sequoia divergence VCFs
D=/home/gabriel/projects/BreWeRY/data/paper
mkdir -p $D
rsync -aR $SERVER:$D/./sim/bact $SERVER:$D/./sim/cth842.isize.tsv $SERVER:$D/./mut/sequoia $D/

# Reference (giant sequoia SEGI 2.0, GCA_007115665.2), then decompress
rsync -a --info=progress2 $SERVER:/home/gabriel/Data/Genomes/GCA_007115665.2_SEGI.2.0_genomic.fna.gz \
  $SERVER:/home/gabriel/Data/Genomes/GCA_007115665.2_SEGI.2.0_genomic.fna.fai /home/gabriel/Data/Genomes/
gunzip /home/gabriel/Data/Genomes/GCA_007115665.2_SEGI.2.0_genomic.fna.gz

# Software, the exact builds used for hg38 and yeast
for s in gargammel leeHom bwa/bwa-0.7.19 bowtie2/bowtie2-2.5.5-linux-x86_64 bam2prof_gh; do
  mkdir -p /home/gabriel/Software/$(dirname $s)
  rsync -a $SERVER:/home/gabriel/Software/$s/ /home/gabriel/Software/$s/
done
mkdir -p /home/gabriel/Software/strobealign/strobealign-hry/target/release
rsync -a $SERVER:/home/gabriel/Software/strobealign/strobealign-hry/target/release/strobealign \
  /home/gabriel/Software/strobealign/strobealign-hry/target/release/

# bwa and bowtie2 indexes of sequoia, built in the first study (saves several hours)
mkdir -p $D/idx/sequoia
rsync -a --info=progress2 $FIR:$FIR_DIR/paper_idx/sequoia_bwa/ $D/idx/sequoia/bwa/
rsync -a --info=progress2 $FIR:$FIR_DIR/paper_idx/sequoia_bowtie2/ $D/idx/sequoia/bowtie2/
```

## 2. Check

```sh
cd /home/gabriel/projects/BreWeRY/manuscript/pipeline
./32_sequoia_desktop.sh --check
```

It lists anything missing, including shared libraries. The binaries were built on Ubuntu 20.04. On a newer
system two may need rebuilding:

- `art_illumina` (needs `libgsl.so.23`): `sudo apt install libgsl-dev`, then
  `cd /home/gabriel/Software/gargammel && make` (gargammel commit 1a8ba6b).
- `bam2prof` (needs OpenSSL 1.1): `cd /home/gabriel/Software/bam2prof_gh && make`.

The simulation tools (fragSim, deamSim, adptSim, leeHom) must stay the copied builds: leeHom is the version
used for hg38 and yeast (bbddce1), not the new 1.3.1.

## 3. Run (about 1 to 1.5 days)

```sh
cd /home/gabriel/projects/BreWeRY/manuscript/pipeline
T=16 nohup ./32_sequoia_desktop.sh > /home/gabriel/projects/BreWeRY/data/paper/logs/sequoia_desktop.nohup 2>&1 &
tail -f /home/gabriel/projects/BreWeRY/data/paper/logs/sequoia_desktop.log
```

Steps, in order (resumable: rerun the same command after an interruption):

1. Simulation: the endogenous molecules and fragment pools, then the nine datasets (about 40 minutes each).
2. The BreWeRY index (the bwa and bowtie2 ones were copied); strobealign's indexing cost is measured once.
3. `bwa_adna bwa_default bowtie2 strobealign_hry strobealign_hry_as60 brewery brewery_fixed` on each
   dataset, one run at a time with `T` threads, each evaluated against the truth and profiled with bam2prof.

`T` sets the threads of every run (16 by default here; the hg38 and yeast runs used 6 on an 8-vCPU machine).
Keep the desktop otherwise idle while it runs: the CPU times go in the paper.

## 4. Send the results back (on the desktop, when the log says "sequoia finished")

```sh
D=/home/gabriel/projects/BreWeRY/data/paper
rsync -aR $D/./runs/sequoia $D/./sim/sequoia $D/./idx/sequoia/brewery/index.log $D/./idx/sequoia/brewery/index.time \
  $SERVER:$D/
rsync -a $D/logs/ $SERVER:$D/logs/sequoia_desktop/
```

This copies the runs (alignments, evaluations, timings, damage profiles), the simulated reads and truth, and
the logs (into their own folder, so that nothing on the server is overwritten). Then on this server, add `sequoia` to `GENOMES` in `config.sh` and rerun the summary scripts.

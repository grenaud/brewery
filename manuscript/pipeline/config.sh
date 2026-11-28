# config.sh -- every parameter of the benchmark in one place (sourced by the pipeline scripts).
P=/home/gabriel/projects/BreWeRY/data/paper          # all large files (not in git)
PIPE=/home/gabriel/projects/BreWeRY/manuscript/pipeline
BENCH=/home/gabriel/projects/BreWeRY/bench           # BreWeRY's tested truth/eval helpers
GARG=/home/gabriel/Software/gargammel
EX=$GARG/examples_damage_inserts
LEEHOM=/home/gabriel/Software/leeHom/src/leeHom
PY="python3 -I"
export TMPDIR=$P/tmp

declare -A REF=(
  [yeast]=/home/gabriel/Data/Genomes/CASBOM01.1.fsa_nt
  [human]=/home/gabriel/Data/Genomes/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna
  # GRCh38 primary chromosomes (chr1-22, X, Y, M; UCSC hg38.fa.gz, md5 in data/ref/hg38_full), the
  # reference of the main text (aDNA studies align to GRCh37/38, not to T2T-CHM13)
  [hg38]=/home/gabriel/projects/BreWeRY/data/paper/ref/hg38_primary.fa
  [sequoia]=/home/gabriel/Data/Genomes/GCA_007115665.2_SEGI.2.0_genomic.fna
  # development only (not in GENOMES): hg38 chr21 with divergence, to choose BreWeRY's defaults
  # without looking at the 27 datasets of the paper
  [dev21]=/home/gabriel/projects/BreWeRY/data/ref/hg38_chr21/chr21.fa
)
# Giant sequoia (sequoia) was dropped on 2026-11-14 pending the author's decision, and T2T-CHM13 (human)
# on 2026-11-14 until a reviewer asks for it (aDNA studies align to GRCh37/38); to add either back,
# append it to this line (the figure, table and summary scripts read this list through paperlib.py).
# Their 10 Mb datasets and runs are on fir (paper_10Mb_20261114).
# 2026-11-21: giant sequoia added back (run on the author's desktop, 32_sequoia_desktop.sh, 16 threads per run;
# its reads and damaged molecules stayed there, so the error budget and the lost-reads analysis cover hg38 and yeast).
# 2026-11-25: T2T-CHM13 (genome key human) added back, Supplement only; run on the author's desktop like the sequoia
# (16 threads per run); its reads and damaged molecules stayed there (no error budget or lost-reads analysis).
GENOMES="hg38 yeast sequoia human"
LEVELS="low mid high"
DAMAGES="low mid high"
# damage level -> empirical gargammel profile (deamSim -profile <prefix>, files <prefix>5p.prof / 3p.prof)
declare -A DMGPROF=([low]=$EX/Ust_Ishim. [mid]=$EX/cth842. [high]=$EX/ATP2.)

# Divergence from the reference (expected substitutions per site, HKY85) and kappa per genome.
# Values and their justification: manuscript/research/*_divergence.md and the Supplement.
declare -A DIV=(
  [yeast_low]=0.001   [yeast_mid]=0.005   [yeast_high]=0.015     # same clade / other lineage / wild Taiwanese-CHN lineage
  [human_low]=0.0007  [human_mid]=0.0008  [human_high]=0.0015    # modern Eurasian / 45 ka Eurasian, 60 ky split / Neanderthal
  [hg38_low]=0.0007   [hg38_mid]=0.0008   [hg38_high]=0.0015     # same as human (CHM13)
  [sequoia_low]=0.0010 [sequoia_mid]=0.0012 [sequoia_high]=0.0040 # other grove / ancient grove lineage / archaic lineage ~2.3 My
  [dev21_low]=0.0015  [dev21_mid]=0.005   [dev21_high]=0.015     # development set only
)
# expected Ts/Tv ratio passed to seq-gen -t (seq-gen derives the HKY kappa from it and the base frequencies)
declare -A TSTV=([yeast]=2.75 [human]=2.1 [sequoia]=2.5 [dev21]=2.1 [hg38]=2.1)

# Read set size: 10 million molecules per dataset (the author's request of 2026-11-14), 20% endogenous
# (2,000,000) and 80% bacterial (8,000,000); about 96% of the pairs are merged by leeHom.
# (The first study used 10 Mb of sequence: 178,400 molecules, 35,680 endogenous; backed up on fir in
# paper_10Mb_20261114.)
N_TOTAL=10000000
N_ENDO=2000000
N_BACT=8000000
# Large files that are written once and read rarely (damaged molecules, unmerged reads, aligner BAMs,
# per-read evaluations) are moved to fir and replaced by symlinks (sshfs: slow, never used for timed I/O).
FIRDATA=/home/gabriel/fir/projects/BreWeRY/paper_10M
ISIZE=$P/sim/cth842.isize.tsv                       # length<TAB>count from $EX/cth842.isize.gz
BACT_DIR=/home/gabriel/Data/Genomes/bacteria/k14/fasta
BACT_LIST=$P/sim/bact/list                          # file<TAB>weight (from research/bacteria_list.tsv)
READLEN=125                                          # Illumina HiSeq 2500 2x125 (ART profile HS25)
SEED=2026
declare -A GSEED=([yeast]=11 [human]=12 [sequoia]=13 [dev21]=14 [hg38]=15)
# bowtie2: Poullet & Orlando (2020) recommend the end-to-end mode with the "sensitive" preset (bowtie2's default)
BT2_ARGS="--end-to-end --sensitive"
# strobealign-HRY: the authors' benchmark command (github.com/Itolstoganov/adna_bench, simx/config/config.yaml)
# 2026-11-26: -k 17 -s 15 added, the best --adna parameters of its authors (I. Tolstoganov, personal communication;
# their benchmark scans k and s, so its config omits them). Runs with the earlier setting: <method>.default_ks.
STROBE_ARGS=${STROBE_ARGS:-"--adna --ry-len 8 -M 500 --ssw -k 17 -s 15"}   # override: STROBE_ARGS=... (earlier setting)

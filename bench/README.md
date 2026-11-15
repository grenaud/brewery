# BreWeRY benchmark harness (baseline: `bwa aln`)

Everything here is plain Python 3 (stdlib only) + bash + bwa/samtools. Run Python with `-I`.

| file | purpose |
|---|---|
| `sim_adna.py` | aDNA read simulator: log-normal fragment lengths, ds/ss-library deamination (geometric decay from the ends), sequencing errors, sample-vs-reference SNPs/indels, bacterial and/or random-sequence contaminants, merged (single) / paired / mixed layouts. True origin goes in the read name. `python3 -I sim_adna.py -h` for all options. |
| `eval_sam.py` | Accuracy of a SAM file of simulated reads: endogenous mapped / correct (within `--tol` bp, same strand and contig) / wrong-per-mapped, contaminant false-mapping rate, per MAPQ threshold, plus breakdown by read length and number of damage events. Reads SAM from a file or `-` (stdin), e.g. `samtools view -h x.bam \| python3 -I eval_sam.py -`. |
| `run_baseline.sh` | One-shot baseline: indexes the reference if needed, simulates a damaged and an undamaged version of the same molecules, splits the damaged set by source (`hum`/`bac`/`rnd`), runs and times `bwa aln -t $THREADS -n 0.01 -o 2 -l 16500` + `bwa samse` on each, plus default `bwa aln` for contrast, and evaluates every SAM. |
| `run_rcrs.sh` | **rCRS gargammel/leeHom benchmark** (see below and `docs/research/rcrs_benchmark.md`): regenerates the datasets with fixed seeds if missing, runs `ALIGNER=bwa` (presets `adna`, `default`, `anc`), `ALIGNER=brewery` (`BREWERY_BIN`) or `ALIGNER=cmd` (`ALIGN_CMD`) on each, times every step with `/usr/bin/time -v`, scores against the truth and writes `summary.md`. Without a damage option in `BREWERY_OPTS` BreWeRY runs its default, the damage model estimated from each input (since 8fee691); add `--damage 0.3` (and a `LABEL`) for the fixed default model. |
| `run_hirows.sh` | Row-mode measurements (`docs/HIPLANE.md` §5): `brewery aln -n 0.01 -o 2 -l 16500 --hi-rows T` per read set, scoring (`MODES`: `fixed` = `--damage 0.3`, `constant` = `--damage 0.3 --damage-decay 0` as in HIPLANE.md §5, `default` = the binary's estimate, `compat` = `--bwa-compat`; default `fixed compat`), thread count (`THREADS`) and threshold (`HI_ROWS`); CPU/wall/RSS, the engine's search statistics, and whether the records equal those of T = 0, in `OUT/measure.tsv`. Usage in its header. |
| `eval_gargammel.py` | Truth-TSV evaluator for **any** aligner's SAM/BAM (file or stdin): circular-aware placement check (aligned or unclipped start/end within `--tol`, strand and contig must match), read classes (merged / pair / pair_adapter), length bins (<30, 30-39, 40-49, 50-69, 70+), damage events per read, origin-crossing molecules, MAPQ bins; decoy (bacteria, NuMT) false positives. `--reads reads.bam` counts input records missing from the output as unmapped; `--counts` (long-format count cube), `--per-read` (for read-by-read comparisons). |
| `rcrs/prepare_sources.sh` | Downloads rCRS (renamed `chrM`) and *C. coli* NC_022660.1 from NCBI, extracts high-identity NuMTs from hg38, fetches SAFARI's damage matrices, generates the extreme matrices and the length distributions; bwa-indexes rCRS. Idempotent. |
| `rcrs/simulate.sh` | Dataset generator: `fragSim \| deamSim \| adptSim \| art_illumina` then leeHom `--ancientdna` (BAM mode) and `samtools fastq`; plus the "perfect" `fragSim \| deamSim` dev sets. Writes `data/sim/rcrs/<dataset>/` and `datasets.tsv`. |
| `rcrs/gargammel_truth.py` | Truth bookkeeping: pools/verifies/renames/shuffles fragSim output (`combine`), records damage by diffing before/after deamSim (`damage`), writes perfect FASTQ/SAM (`fastq`). |
| `rcrs/fq2ubam.py` | ART paired FASTQ -> MPI-style unaligned SAM (mates adjacent, flags 77/141) for leeHom's BAM mode. |
| `rcrs/make_inputs.py` | Length-frequency files (`vi`, `ch`) for `fragSim -f` and the `extreme`/`ssextreme` deamSim matrices. |
| `rcrs/numts.py` | NuMT discovery helper (tile rCRS, parse `bwa mem -a` hits on hg38, merge to BED). |
| `rcrs/summarize.py` | Markdown + TSV summary of all results under a `run_rcrs.sh` results directory. |
| `rcrs/compare_reads.py` | Read-by-read comparison of two `--per-read` tables (e.g. hits bwa finds that BreWeRY misses). |
| `rcrs/damage_budget.py` | For `--per-read` tables: share of endogenous reads with more damage events than `bwa aln -n` allows differences (`bwa_cal_maxdiff`), and accuracy inside / outside that budget. |
| `rcrs/brewery_cli_mock.sh` | bwa-backed stand-in for the `brewery index` / `brewery aln` CLI, written before the binary existed to test the `ALIGNER=brewery` hook (`BREWERY_BIN=bench/rcrs/brewery_cli_mock.sh`). |
| `run_chr21_speed.sh` | CPU time per read of BreWeRY (`MODES`, default `default fixed compat`: the binary's default, since 8fee691 the estimated damage model; `--damage 0.3`; `--bwa-compat`; also `constant`, the model of STATUS §5's table) against `bwa aln -n 0.01 -o 2 -l 16500` + samse on hg38 chr21, per read source (endogenous / bacterial / random, from `run_baseline.sh`'s damaged set), plus `eval_sam.py` accuracy of every run. |
| `run_steps.sh`, `steps.py` | **Step benchmark** of the speed plan: `bash bench/run_steps.sh STEP_LABEL [BREWERY_BIN] [extra aln options]` runs `brewery aln -n 0.01 -o 2 -l 16500 [extra]` (no damage option: the binary's default, since 8fee691 the estimated damage model, labelled `[damage: estimated by default]` in the options column; `--damage 0.3` as an extra option for the fixed default model of rows S4 and earlier) on the **hg38 chr1 sets (the main group)**: a 15,000-molecule subsample of each `data/sim/chr1/vi_*` set (`CHR1_MOLECULES`), one run at `-t 6` (`CHR1_REPS`, `CHR1_THREADS`); and, twice at `-t 4`, on the rCRS vi_dhigh/vi_extreme/vi_ssextreme/ch_extreme and perfect_vi_* sets and the chr21 20k set (endogenous and contaminant reads timed apart). It keeps the least CPU, scores against the truth and against bwa (lost / moved), with length and damage-event bins for chr1, replaces the step's (step, dataset) rows in `work/steps/steps.tsv` and regenerates `docs/STEPS.md` (deltas against the previous step and bwa). `CHR21=0 DATASETS=""` runs the chr1 group only (the step's other rows are kept); `KIND=check` marks a confirmation row, `KIND=mode` an option preset of a step's binary (with `BREWERY_BASE=0` brewery runs without `-n 0.01 -o 2 -l 16500`, e.g. `--fast`, which sets its own `-n`); STEPS.md opens with a summary table (CPU, correct and decoys per group, against the previous step and bwa). About 40-55 minutes per step for chr1 (S0 / S0+hi), 6-8 minutes for the rest. Tests: `tests/scripts/test_steps.py` (ctest `bench.steps`). |
| `seeds.py` | **Seed sweep table** (Step 2, `docs/SEEDS.md`): `python3 -I bench/seeds.py OUT [--ref LABEL]` reads a `run_steps.sh` output directory (`OUT=work/s2/sweep`, one label per seed setting) and prints, per group (chr1, chr21, rCRS damaged, rCRS perfect), CPU against bwa and the reference label, candidates verified, endogenous correct, bwa-correct reads lost / moved, wrong placements and decoys at MAPQ >= 25, also per effective-length bin. Driver: `work/s2/run_sweep.sh`. Tests: `tests/scripts/test_steps.py`. |
| `chr1/prepare.sh` | chr1 benchmark sources: extracts chr1 from `hg38_primary.fa` with `samtools faidx` (nothing else of hg38 is read) into `data/ref/hg38_chr1/`, bwa-indexes it (time in `bwa_index.time`), E. coli K-12 and 1 Mbp of random sequence (seed 1) as decoys. Idempotent. |
| `chr1/simulate.sh` | chr1 gargammel/leeHom sets like `rcrs/simulate.sh`: 300,000 molecules with Vindija lengths (45% chr1, 27.5% C. coli, 22.5% E. coli, 5% random), damage none / dhigh / extreme / ssextreme, adptSim + ART HS25 2x125 + leeHom `--ancientdna` -> `data/sim/chr1/vi_<D>/{reads.bam,truth.tsv.gz,...}`, `datasets.tsv`. Fixed seeds (base 2111). About 5 minutes. |
| `chr1/run_bwa.sh` | bwa baseline on the full chr1 sets (`aln -n 0.01 -o 2 -l 16500 -b` + samse/sampe, `-t 4`) via `run_rcrs.sh`, stored in `work/chr1_bench/results/bwa_adna/`. About 20 minutes. |
| `chr1/dataset_stats.sh` | Per-dataset molecule and read counts of the chr1 sets. |
| `rcrs/dataset_stats.sh` | Per-dataset read counts (manifest `datasets.tsv`). |
| `rcrs/patches/gargammel_fragSim_circ_wrap.patch` | Fix for a fragSim `--circ` off-by-one (the last base of the circular contig was dropped in origin-crossing fragments); applied to `third_party/gargammel`. |

## Quick start

```bash
cd /home/gabriel/projects/BreWeRY
# default: hg38 chr21, 200k molecules (30% contaminants: half E. coli, half random), seed 42, 8 threads
bash bench/run_baseline.sh
# heavier damage
OUT=work/baseline/chr21_n200000_heavydmg SIM_EXTRA="--dmg-terminal 0.5 --dmg-interior 0.03 --dmg-decay 0.75" bash bench/run_baseline.sh
# single-stranded library
OUT=work/baseline/chr21_ss SIM_EXTRA="--library ss" bash bench/run_baseline.sh
# whole genome (needs data/ref/hg38_full/hg38_primary.fa.{bwt,sa,...}; fewer reads, no default-bwa contrast)
REF=data/ref/hg38_full/hg38_primary.fa N=20000 SKIP_DEFAULT=1 bash bench/run_baseline.sh
```

Outputs land in `$OUT` (default `work/baseline/<ref>_n<N>/`):
`timings.tsv` (wall/user/sys seconds and max RSS from `/usr/bin/time`, per step), `accuracy.tsv`
(machine-readable, one row per label x MAPQ threshold), `accuracy_<label>.txt` (human-readable,
with length/damage breakdowns), `machine.txt` (CPU, load, versions), the FASTQ/SAI/SAM files and logs.
Re-running skips simulation if the FASTQ files exist (delete them to re-simulate) and appends to
`timings.tsv`/`accuracy.tsv`.

Labels: `adna_*` = `-n 0.01 -o 2 -l 16500`; `def_*` = bwa defaults (`-n 0.04 -o 1 -l 32 -k 2`);
`*_dmg_all` damaged mix, `*_nodmg_all` the same molecules without damage, `adna_dmg_hum|bac|rnd`
the damaged mix split by source (endogenous / E. coli / random sequence).

## Simulator in one paragraph

Molecule length ~ LogNormal(mean `--len-mean` 50, sd `--len-sd` 20) truncated to [25,150].
Source: reference (`hum`) or, with probability `--contam-frac`, a contaminant (`bac` from
`--contam-fasta`, or `rnd` i.i.d. sequence with probability `--random-frac`). Divergence:
SNP rate 0.001, indel rate 0.0001 (1-3 bp, never in the 5 terminal bases). Damage
(read orientation) `p(i) = interior + (terminal-interior) * decay^i`, defaults 0.30 / 0.65 / 0.01;
ds library: C->T from the 5' end, G->A from the 3' end; ss library: C->T from both ends.
Sequencing errors: uniform substitutions, rate 0.002, constant quality. Separate RNG streams for
molecules / divergence / damage / errors, so damaged and undamaged runs with the same seed contain
identical molecules.

Read name = truth: `<id>:<src>:<contig>:<pos1>:<strand>:<refspan>:<len>:<nCT>:<nGA>:<nerr>:<nsnp>:<nindel>`.

## Caveats

* chr21-only timings are much faster than whole-genome timings (smaller BWT, far fewer
  near-matches); use them for relative comparisons only. The real target is the whole genome.
* `bwa aln` CPU time (`user_s`) is a more robust metric than wall time on a shared machine.
* Paired-end evaluation (flag 0x1) is implemented in `eval_sam.py` but the baseline script only
  runs single-end (`samse`) on merged reads; use `--layout paired|mixed` + `bwa sampe` for pairs.

## rCRS gargammel/leeHom benchmark (`run_rcrs.sh`)

Full documentation, design decisions and the bwa baseline tables: `docs/research/rcrs_benchmark.md`.

```bash
cd /home/gabriel/projects/BreWeRY
# (re)generate missing datasets (fixed seeds; FORCE=1 rebuilds) and run the bwa aln baselines
bash bench/run_rcrs.sh                                    # PRESETS="adna default" (add "anc" for SAFARI's aln anc)
PRESETS="adna default anc" bash bench/run_rcrs.sh          # what work/rcrs_bench/results/ holds
EVAL_ONLY=1 PRESETS="adna default anc" bash bench/run_rcrs.sh   # re-score stored aln.bam, no re-alignment
# BreWeRY: `brewery index -p $RESULTS/<label>/index/rCRS.fa <ref.fa>` runs once per label, then per dataset
#   `brewery aln -t 8 $BREWERY_OPTS <that prefix> reads.bam > out.sam|bam`   (INPUT=fastq: merged.fq.gz, then r1.fq.gz r2.fq.gz)
ALIGNER=brewery BREWERY_BIN=build/brewery BREWERY_OPTS="-n 0.01 -o 2 -l 16500" \
  RESULTS=work/rcrs_bench/results_brewery BASELINE_DIR=work/rcrs_bench/results bash bench/run_rcrs.sh
# contract: keep read names, flag mates 0x1/0x40/0x80 (never 0x1 on merged reads), one primary record per
# input record (missing records count as unmapped), SAM or BAM on stdout; compare.txt per dataset lists
# reads bwa_adna places correctly that BreWeRY does not (must be 0) and vice versa
# any other aligner: a bash command writing SAM/BAM to stdout ($REF $READS_BAM $MERGED_FQ $R1_FQ $R2_FQ $THREADS)
ALIGNER=cmd LABEL=mytool ALIGN_CMD='mytool -t $THREADS "$REF" "$READS_BAM"' bash bench/run_rcrs.sh
# a subset, FASTQ input instead of BAM
DATASETS="vi_dhigh vi_extreme perfect_vi_extreme" INPUT=fastq PRESETS=adna LABEL=bwa_adna_fq \
  RESULTS=work/rcrs_bench/results_fastq_check bash bench/run_rcrs.sh     # identical to BAM input (checked on all 18 sets)
# score any SAM/BAM by hand
python3 -I bench/eval_gargammel.py --truth data/sim/rcrs/vi_dhigh/truth.tsv.gz --reads data/sim/rcrs/vi_dhigh/reads.bam out.bam --per-read pr.tsv.gz
python3 -I bench/rcrs/compare_reads.py work/rcrs_bench/results/bwa_adna/vi_dhigh/per_read.tsv.gz pr.tsv.gz --names bwa me
```

Datasets (`data/sim/rcrs/`): `{vi,ch}_{none,single,dmid,dhigh,extreme,ssextreme}` = 100,000 circular
rCRS molecules + 1,000 hg38 NuMT + 30,000 *C. coli* molecules each, Vindija-like (`vi`) or
Chagyrskaya-like (`ch`) lengths, 2x125 HS25 reads merged by leeHom; and
`perfect_vi_<damage>` (20,000 + 200 + 6,000 molecules, `fragSim | deamSim` only). Each directory has
`reads.bam` (unaligned leeHom output: merged reads flag 4 + `FF:i:2/3`, unmerged pairs 77/141),
`merged.fq.gz`, `r1.fq.gz`, `r2.fq.gz`, `raw.bam` (pre-merge pairs with adapters), `dmg.fa.gz`
(damaged molecules) and `truth.tsv.gz`; the read name is the molecule id (`mt_0001234`,
`numt_...`, `bact_...`). The same molecules are used for every damage level of a length
distribution. ~7% of mt records are mates of short molecules that leeHom could not merge (ART indel
errors) and still carry adapter (`pair_adapter`); summaries report mt accuracy with and without them.
NuMTs are 90-100% identical to rCRS, so with an mtDNA-only reference `numt FP` tracks sensitivity.

Results (`work/rcrs_bench/results/`): `<label>/<dataset>/{aln.bam, report.txt, counts.tsv,
per_read.tsv.gz, time_*.txt, compare.txt}`, `<label>/timings.tsv`, `summary.md`,
`summary_{overall,len,dmg}.tsv`. Baseline headline (merged mt reads correct, `bwa aln -n 0.01 -o 2
-l 16500` / default): undamaged 99.70 / 99.68% (the rest cross the rCRS origin), SAFARI-high 95.6 /
84.8%, extreme 77.3 / 55.7%, ss-extreme 73.4 / 58.0% (`vi` sets); misses are reads whose damage alone
exceeds bwa's difference budget. Use CPU time for speed comparisons (wall time is noisy on the shared
VM, and rCRS is tiny). A non-baseline label gets `compare.txt` against `BASELINE`
(default `bwa_adna`): reads bwa places correctly that the new aligner does not, and vice versa.

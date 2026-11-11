# rCRS development benchmark (gargammel + leeHom) and the `bwa aln` baseline

Date: 2026-10-22. Track `rcrs-bench`. Everything in this document can be regenerated with
`bash bench/run_rcrs.sh` (fixed seeds; see Section 7).

## 0. Summary

* **18 datasets** under `data/sim/rcrs/`. There are 12 "full" sets, `{vi,ch}_{none,single,dmid,dhigh,extreme,ssextreme}`:
  100,000 circular rCRS molecules, 1,000 hg38 NuMT molecules and 30,000 *Campylobacter coli*
  molecules each, with Vindija-like (`vi`) or Chagyrskaya-like (`ch`) lengths. The pipeline is
  `fragSim | deamSim | adptSim | art_illumina` (2x125 HS25), then leeHom `--ancientdna`. Each set has
  ~126k merged reads plus ~4.6k (`vi`) or ~7k (`ch`) unmerged pairs, in one unaligned BAM and as FASTQ.
  There are also 6 **perfect** sets `perfect_vi_<damage>` (20,000 + 200 + 6,000 molecules,
  `fragSim | deamSim` only, one read = one molecule). All damage levels of a length distribution
  share the **same molecules**, so outcomes can be compared read by read across damage levels.
  The truth TSV records origin, strand, coordinates and the exact position of every C→T/G→A event.
* **Baseline** `bwa aln -t 8 -n 0.01 -o 2 -l 16500` (`bwa_adna`), as a fraction of endogenous **merged**
  reads placed correctly. Undamaged gives 99.70%; the remaining 0.30% are molecules crossing the rCRS
  origin, which no linear aligner can place. SAFARI-high (`dhigh`) gives 95.6%. Our `extreme` gives
  77.3% and `ssextreme` 73.4%. Default `bwa aln` gives 84.8% / 55.7% / 58.0% on the same three damaged
  sets. SAFARI's "anc" preset (`-n 0.02 -o 2 -l 1024`) sits in between.
* **bwa aln misses only reads with more damage than its difference budget.** Within
  `bwa_cal_maxdiff(len, 0.02, 0.01)`, 99.2-99.9% of merged reads are placed correctly. Above it, ~0%
  are. The over-budget fraction is 4% (`dhigh`), 22% (`vi_extreme`) and 26-28% (`ssextreme`). These
  reads are BreWeRY's rescue target.
* **Specificity.** *C. coli* reads: 0 mapped, or 1 of ~31,500 in some `ch` sets. Endogenous wrong
  placements: 0, except 2 reads in `ch_ssextreme`. Those are 22-23 bp reads whose true site needs 3-4
  damage-consistent C→T while a paralogous site needs only 2-3 arbitrary mismatches. A damage-aware
  score should fix both. NuMT reads (20-70% map, depending on damage and preset) come largely from near-identical NuMTs (hg38 chr1
  629 kb region, 100% identity). With an mtDNA-only reference they cannot be told apart. So `numt FP`
  measures sensitivity here, not specificity.
* **Agreement with SAFARI** (Table 1, Vindija + high damage, bwa aln). The paper reports default 84.7%
  and anc 92.9% of mito reads mapped. Here `vi_dhigh` merged reads give default 84.82% and anc 93.04%.
* **Runtime is small on a 16.5 kb genome**: 2.6-19 CPU s per 131k-read dataset (all steps). CPU time
  repeats within ~1%, wall time within ±25% on this shared 8-core VM. Compare aligners by CPU time;
  real speed comparisons belong on hg38.

## 1. Tools, versions, builds

| tool | version | how |
|---|---|---|
| gargammel | `4fc10b732f2396e49707df7ad2cfedce03a098d5` (2026-09-25, "fix libgab") **+ fragSim patch** | `make` in `third_party/gargammel` (log: `build.log`, 2 min 38 s) |
| ├ bamtools | v2.5.3 (`7e5c183`), cloned at HEAD by gargammel's Makefile | built by `make` (cmake) |
| ├ libgab | `76731b7` (1.1.0), `git clone --depth 1` by the Makefile | built by `make` |
| └ ART | `art_src_MountRainier_Linux` 2016-06-05, "Q Version 2.5.8", `artsrcmountrainier20160605linuxtgz.tgz` downloaded by the Makefile (Dropbox link) | built by `make` (needs GSL; present) |
| leeHom | `bbddce1542cea0e73e3814df86268445f707b0d2` (2024-08-06), reports `v1.2.18` | `make` in `third_party/leeHom` (log: `build.log`, 1 min 26 s) |
| ├ bamtools | v2.5.3 (`7e5c183`). leeHom's `src/Makefile` deletes the submodule and re-clones HEAD, so the pinned `636ee0f` is not used | built by `make` |
| └ libgab | submodule `4a917ba` (1.0.5-4) | built by `make` |
| bwa | 0.7.17-r1188 (`/usr/bin/bwa`) | system |
| samtools | 1.10 | system |

No build patches were needed: gcc 9.4, cmake 3.16, zlib, GSL.

**Functional patch:** `bench/rcrs/patches/gargammel_fragSim_circ_wrap.patch` (applied in
`third_party/gargammel`, marked `BreWeRY patch` in `src/fragSim.cpp`). With `--circ`, a fragment that
crosses the end of the circular contig is assembled from a tail piece and a head piece. The tail fetch
treated the inclusive `endIndexChr` as exclusive. As a result, the **last base of the contig was
dropped** from every origin-crossing fragment: the sequence had a 1-bp deletion at the junction, while
the defline still claimed the full length. The patch adds `+1` to the tail length and adjusts the head
length. `gargammel_truth.py combine` now re-extracts every fragment from the reference and fails on any
mismatch. All 288,200 fragments (mt, NuMT and bacterial, in the 3 molecule sets `frags_vi`, `frags_ch` and `frags_perfect_vi`) match. `simulate.sh` refuses
to run with an unpatched fragSim. This is a real bug that should go upstream.

## 2. References and sources

| item | file | notes |
|---|---|---|
| rCRS | `data/ref/rCRS/rCRS.fa` (+ `.fai`, bwa index) | NCBI efetch `NC_012920.1`, raw download kept in `data/ref/rCRS/dl_ncbi_NC_012920.1/`. **Contig renamed `chrM`** (header `>chrM NC_012920.1 Homo sapiens mitochondrion complete genome (rCRS)`), upper case, 60 columns. 16,569 bp, one `N` at 1-based position 3107 (the rCRS placeholder). `eval_gargammel.py` treats `MT`, `NC_012920.1`, `chrMT` and `M` as aliases of `chrM` |
| *C. coli* | `data/sim/sources/ccoli_NC_022660.1.fa` | *Campylobacter coli* 15-537360, NC_022660.1, 1,658,751 bp: SAFARI's bacterial decoy (RefSoil). Simulated as circular |
| NuMTs | `data/sim/sources/numts_hg38.{bed,fa}` | 28 regions, 26,539 bp. rCRS was cut into 150-bp tiles (step 50, wrapping the origin) and aligned with `bwa mem -a` to `hg38_primary.fa` (read-only). Nuclear hits with identity ≥0.80 over ≥100 bp were kept, merged within 300 bp and padded by 100 bp. Best tile identities range from 0.90 to 1.00. The largest are chr1:628,983-635,024 (6.0 kb, identity 1.000), chr5:134.92 Mb (5.4 kb, 0.980), chr11:10.51 Mb (2.6 kb, 0.987) and chr5:80.65 Mb (2.0 kb, 0.987). Contigs are named `numt_<chrom>_<start0>_<end0>`; the truth maps them back to hg38 coordinates |
| damage matrices | `data/sim/matrices/<name>{5,3}.dat` | `none`, `dmid`, `dhigh`, `single`: verbatim from `JoshuaDanielRubin/SAFARI_paper_data@68a17f0`, `linear_experiment/human_mito/` (supplement J.1). `extreme`, `ssextreme`: generated by `bench/rcrs/make_inputs.py` |
| length distributions | `data/sim/lengths/{vi,ch}.tsv` | `fragSim -f` size-frequency files from `make_inputs.py` (below) |

Damage matrices. Values are per base, at the given distance from the molecule end. deamSim applies the
**last row to the whole remaining half of the molecule**, so the SAFARI matrices (5 rows) carry heavy
*interior* damage:

| name | library | C→T at 5' (pos 0, 1, 2, ≥4) | G→A at 3' (pos 0, ≥4) | mean events per mt molecule (`vi`) |
|---|---|---|---|---|
| `none` | – | 0 | 0 | 0 |
| `single` | ss, SAFARI "ss low" | 0.033, 0.003, 0.003, 0.0027 (C→T also at 3': 0.074 → 0.0024) | – | 0.06 |
| `dmid` | ds, SAFARI "ds medium" | 0.174, 0.070, 0.026, 0.0135 | 0.137, 0.016 | 0.26 |
| `dhigh` | ds, SAFARI "ds high" | 0.329, 0.222, 0.188, **0.144** | 0.329, **0.146** | 1.86 |
| `extreme` | ds, new | p(i) = 0.20 + 0.30·0.85^i: 0.50, 0.455, 0.417, …, 0.206 at i=24 and beyond | same p(i) for G→A | 3.24 |
| `ssextreme` | ss, new | same p(i) as `extreme`, C→T at both ends | – | 3.23 |

Lengths (`make_inputs.py`). The shapes are eyeballed from SAFARI Fig. S1. The lower cut-off was moved
from ~35 to 20 bp so that the `<30` bin is populated:

| name | model | mt molecules: mean / median / p5 / p95 / max | <30 bp | >125 bp | >240 bp |
|---|---|---|---|---|---|
| `vi` (Vindija-like) | LogNormal(3.90, 0.38) on 20..250 | 53.4 / 50 / 27 / 92 / 237 | 8.1% | 0.8% | 0% |
| `ch` (Chagyrskaya-like) | 0.97·LogNormal(4.00, 0.50) + 0.03·LogNormal(5.52, 0.30) on 20..500 | 68.7 / 56 / 26 / 150 / 499 | 8.8% | 7.7% | 1.8% |

The `ch` tail above ~240 bp cannot be merged with 2x125 reads. It provides genuine read pairs: about
4,000 adapter-free mt mates per `ch` set, against ~55 per `vi` set.

## 3. Simulation pipeline (`bench/rcrs/simulate.sh`)

Molecules are generated once per length distribution (`frags_<ld>/`, base `SEED=1021`):

```
fragSim --seed S+1 -n 100000 -f lengths/LD.tsv --circ chrM rCRS.fa              > src_mt.fa
fragSim --seed S+2 -n 1000   -f lengths/LD.tsv numts_hg38.fa                     > src_numt.fa
fragSim --seed S+3 -n 30000  -f lengths/LD.tsv --circ NC_022660.1 ccoli.fa       > src_bact.fa
gargammel_truth.py combine --seed S+4 ...   # verify vs reference, rename mt_/numt_/bact_NNNNNNN, shuffle
```

Then, per damage level D (`<ld>_<D>/`):

```
deamSim --seed S+5 -matfile matrices/D frags.fa.gz                      > dmg.fa
gargammel_truth.py damage ...                                           -> truth.tsv.gz
adptSim --seed S+6 -l 125 -artp adpt.fa dmg.fa
art_illumina -ss HS25 -amp -na -p -l 125 -c 1 -rs S+7 -i adpt.fa -o art_   # one pair per molecule
fq2ubam.py art_1.fq art_2.fq | samtools view -b -o raw.bam -            # MPI-style unaligned pairs
leeHom --ancientdna --seed S+8 -o reads.bam raw.bam                     # BAM mode
samtools fastq -N -0 merged.fq.gz -1 r1.fq.gz -2 r2.fq.gz -s singletons.fq.gz reads.bam
```

The perfect sets (`perfect_vi_<D>/`) use their own molecule set (`frags_perfect_vi/`, seed offset
+100) and run `deamSim --seed S+105` only. `gargammel_truth.py fastq` then writes one read per molecule
with constant quality `I` (Q40) to `merged.fq.gz`, and as unaligned SAM/BAM (flag 4, `FF:i:3`) to
`reads.bam`. There are no adapters, no sequencing errors and no merging.

This matches SAFARI's design (supplement F.2, Snakefile) except for the molecule counts. SAFARI used
300k mt + 1k NuMT + 100k bacteria. Here it is 100k + 1k + 30k, which keeps the same ~3:1 mt:bacteria
ratio and leaves more NuMTs relative to mt. Generation takes ~30 s per full set and 1.5 min for all 18
with `JOBS=6`. Re-running regenerates only missing sets (`FORCE=1` rebuilds everything).
**Reproducibility was checked**: rebuilding `vi_dhigh` and `perfect_vi_extreme` in a scratch directory
(`work/rcrs_bench/repro/`) gave byte-identical `truth.tsv.gz`, FASTQs, and record-identical BAMs.

### 3.1 What is in a dataset directory

| file | content |
|---|---|
| `reads.bam` | **the aligner input**: leeHom output, unaligned, unsorted. Merged reads: flag 4, `FF:i:3` (trimmed+merged) or `FF:i:2` (merged by overlap only), same QNAME, merged qualities (up to Q60 `]`). Unmerged pairs: adjacent records, flags 77/141, adapters **not** trimmed. `@CO` records the simulation |
| `merged.fq.gz` | merged reads as FASTQ, read name = molecule id |
| `r1.fq.gz`, `r2.fq.gz` | unmerged pairs (names `<id>/1`, `<id>/2`). `singletons.fq.gz` is empty |
| `raw.bam` | the pre-merge pairs (adapters present, ART qualities), e.g. to test other mergers |
| `dmg.fa.gz` | the damaged molecules (exact sequence each read was derived from, before sequencing errors) |
| `truth.tsv.gz` | one row per molecule (below) |
| `*.log`, `cmd.log` | every command line and tool log |

**Truth.** The read name is the molecule id (`mt_0001234`, `numt_0000042`, `bact_0012345`). The `/1`
`/2` suffixes and ART's `-<k>` are stripped. `truth.tsv.gz` has these columns: `id src contig strand
start end len ref ref_start circ_len n_ct n_ga dmg`. Coordinates are 0-based and half-open on the
fragSim contig. `end` is greater than the contig length for origin-crossing molecules. `ref`/`ref_start`
give the native coordinates (hg38 chromosome for NuMTs). `dmg` lists `<offset>:<CT|GA>` from the
molecule's 5' end. Read structure follows from it: a merged read is the whole molecule on `strand`. R1
is the first `min(125, len)` bases of the molecule on `strand`. R2 is the last ones, on the other
strand. `eval_gargammel.py` derives the expected placement and the damage events inside each read.

### 3.2 Unmerged pairs that still contain adapter (`pair_adapter`)

~3.5% of the short molecules (6,900 mt mates per set) stay unmerged although they are shorter than
125 bp. Inspection shows these are **ART indel errors**: HS25 defaults are ~0.01-0.02% insertions and
deletions per base. A 1-bp indel in one mate makes the insert sizes of the mates disagree, so leeHom
keeps the pair, adapters included. Example: `vi_dhigh` `mt_0042494`, 69 bp, R1 carries a 1-bp
insertion. No end-to-end aligner can map these reads (~56 bp of adapter). bwa maps 0.1-3% of them.
They are kept because they are a realistic artefact, but every summary shows mt accuracy **with and
without** them. The real ceiling for undamaged data is 99.70% (`vi`) / 99.61% (`ch`) of the remaining
mt records. The datasets were not regenerated with zero ART indel rates, because other tracks may
already use them.

## 4. Datasets (`data/sim/rcrs/datasets.tsv`)

| dataset | molecules (mt/numt/bact) | merged reads (mt/numt/bact) | read pairs (mt/numt/bact) | merged mean len | mt molecules with ≥1 damage event | mean events / mt molecule |
|---|---|---|---|---|---|---|
| vi_none | 100,000/1,000/30,000 | 126,367 (96,406/972/28,989) | 4,633 (3,594/28/1,011) | 53.2 | 0 | 0 |
| vi_single | same molecules | 126,362 (96,400/972/28,990) | 4,638 (3,600/28/1,010) | 53.2 | 5,750 | 0.06 |
| vi_dmid | same | 126,451 (96,500/968/28,983) | 4,549 (3,500/32/1,017) | 53.2 | 23,133 | 0.26 |
| vi_dhigh | same | 126,401 (96,506/966/28,929) | 4,599 (3,494/34/1,071) | 53.2 | 81,771 | 1.86 |
| vi_extreme | same | 126,399 (96,495/970/28,934) | 4,601 (3,505/30/1,066) | 53.2 | 94,648 | 3.24 |
| vi_ssextreme | same | 126,381 (96,457/975/28,949) | 4,619 (3,543/25/1,051) | 53.2 | 89,108 | 3.23 |
| ch_none | 100,000/1,000/30,000 | 123,911 (94,534/967/28,410) | 7,089 (5,466/33/1,590) | 64.0 | 0 | 0 |
| ch_single | same molecules | 123,932 (94,560/964/28,408) | 7,068 (5,440/36/1,592) | 64.0 | 6,551 | 0.07 |
| ch_dmid | same | 123,889 (94,498/966/28,425) | 7,111 (5,502/34/1,575) | 64.0 | 26,227 | 0.31 |
| ch_dhigh | same | 123,967 (94,563/967/28,437) | 7,033 (5,437/33/1,563) | 64.0 | 84,067 | 2.36 |
| ch_extreme | same | 123,973 (94,577/961/28,435) | 7,027 (5,423/39/1,565) | 64.0 | 95,318 | 3.94 |
| ch_ssextreme | same | 123,909 (94,534/959/28,416) | 7,091 (5,466/41/1,584) | 64.0 | 90,555 | 3.93 |
| perfect_vi_{none,single,dmid,dhigh,extreme,ssextreme} | 20,000/200/6,000 | 26,200 (one read per molecule) | 0 | 53.1 | 0 / 1,130 / 4,549 / 16,289 / 18,889 / 17,813 | 0 / 0.06 / 0.26 / 1.84 / 3.20 / 3.20 |

leeHom reported, e.g. for `vi_dhigh`: Total 131,000; merged (trimming) 125,463; merged (overlap) 938;
kept PE 4,599; no QC-failed records. Disk: ~34-38 MB per full set (19 MB of it `raw.bam`), 2.4 MB per
perfect set, 455 MB in total.

## 5. Evaluation (`bench/eval_gargammel.py`, aligner-agnostic)

* Input: any SAM/BAM/CRAM file, or stdin. Only primary records count. With `--reads reads.bam`
  (always passed by `run_rcrs.sh`), every input record **absent** from the output counts as unmapped,
  so an aligner that drops unmapped reads gains nothing.
* Read classes: `merged` (no 0x1), `pair` (mate of an unmerged pair from a molecule ≥ read length),
  and `pair_adapter` (Section 3.2).
* **Correct** means mapped, RNAME equal to the true contig (after aliases), strand equal to the
  expected strand, and alignment start **or** end within `--tol` (10 bp) of the expected start or end.
  Both the aligned and the **unclipped** coordinates are accepted, because bwa sampe's Smith-Waterman
  mate rescue soft-clips damaged ends. Before this was handled, 1-5 correctly rescued mates per `ch`
  set were scored as wrong. Distances are taken **modulo the contig length** for circular contigs.
  Mapped but not correct is **wrong**. Any mapped `numt`/`bact` record is a **false positive**.
* Strata: source × class × effective length bin (`<30, 30-39, 40-49, 50-69, 70+`; the effective length
  is min(read, molecule)) × damage events inside the read (0..4, 5+) × origin-crossing × outcome × MAPQ
  bin (0, 1-19, 20-24, 25-29, 30-36, 37+). This is written as a long-format count cube (`--counts`),
  together with a per-record table (`--per-read`) for read-by-read comparisons
  (`bench/rcrs/compare_reads.py`) and damage-budget analysis (`bench/rcrs/damage_budget.py`).
* `bench/rcrs/summarize.py` turns all cubes and timings under a results directory into
  `summary.md` + `summary_{overall,len,dmg}.tsv`.

## 6. Baseline: `bwa aln` on the rCRS sets

Labels and parameters:

* `bwa_adna`: `-n 0.01 -o 2 -l 16500` (the target to beat).
* `bwa_default`: `-n 0.04 -o 1 -l 32 -k 2`.
* `bwa_anc`: SAFARI's "aln anc", `-n 0.02 -o 2 -l 1024`.

All runs use `-t 8`, reference `rCRS.fa`. The run is on the unaligned BAM, as bwa's MPI-style BAM mode:

```
bwa aln -t 8 <opts> -b -0 rCRS.fa reads.bam > se.sai     # records without READ1/READ2 = merged
bwa samse rCRS.fa se.sai reads.bam > se.sam
bwa aln -t 8 <opts> -b -1 rCRS.fa reads.bam > r1.sai     # first mates
bwa aln -t 8 <opts> -b -2 rCRS.fa reads.bam > r2.sai     # second mates
bwa sampe rCRS.fa r1.sai r2.sai reads.bam reads.bam > pe.sam
```

**BAM and FASTQ input give identical results.** The same preset on `merged.fq.gz` + `r1/r2.fq.gz`
(`INPUT=fastq`, `work/rcrs_bench/results_fastq_check/`) produced per-read tables (position, strand,
MAPQ) identical to the BAM run on all 18 datasets. Results are in `work/rcrs_bench/results/`
(`summary.md` has every table for every dataset).

### 6.1 Correct placement of endogenous reads (MAPQ ≥ 0)

| dataset | merged mt n | adna | anc | default | adapter-free pair mates n | adna | anc | default |
|---|---|---|---|---|---|---|---|---|
| vi_none | 96,406 | 99.70 | 99.70 | 99.68 | 56 | 100.00 | 100.00 | 100.00 |
| vi_single | 96,400 | 99.70 | 99.70 | 99.68 | 56 | 100.00 | 100.00 | 100.00 |
| vi_dmid | 96,500 | 99.70 | 99.68 | 99.61 | 52 | 100.00 | 100.00 | 100.00 |
| vi_dhigh | 96,506 | 95.64 | 93.04 | 84.82 | 54 | 92.59 | 81.48 | 70.37 |
| vi_extreme | 96,495 | 77.26 | 70.33 | 55.67 | 58 | 50.00 | 37.93 | 34.48 |
| vi_ssextreme | 96,457 | 73.39 | 67.91 | 58.03 | 44 | 65.91 | 54.55 | 52.27 |
| ch_none | 94,534 | 99.62 | 99.61 | 99.56 | 4,016 | 99.40 | 99.40 | 99.40 |
| ch_single | 94,560 | 99.61 | 99.60 | 99.54 | 4,008 | 99.43 | 99.43 | 99.43 |
| ch_dmid | 94,498 | 99.62 | 99.60 | 99.50 | 4,064 | 99.43 | 99.43 | 99.41 |
| ch_dhigh | 94,563 | 94.83 | 91.98 | 83.05 | 4,022 | 98.38 | 97.07 | 95.43 |
| ch_extreme | 94,577 | 75.23 | 67.95 | 53.19 | 4,028 | 92.95 | 87.19 | 81.48 |
| ch_ssextreme | 94,534 | 71.32 | 65.94 | 56.38 | 4,028 | 75.67 | 66.43 | 62.61 |
| perfect_vi_none | 20,000 | 99.72 | 99.72 | 99.72 | – | | | |
| perfect_vi_single | 20,000 | 99.72 | 99.72 | 99.72 | – | | | |
| perfect_vi_dmid | 20,000 | 99.72 | 99.71 | 99.67 | – | | | |
| perfect_vi_dhigh | 20,000 | 95.69 | 93.36 | 85.36 | – | | | |
| perfect_vi_extreme | 20,000 | 78.10 | 71.12 | 56.20 | – | | | |
| perfect_vi_ssextreme | 20,000 | 73.53 | 68.06 | 58.30 | – | | | |

MAPQ ≥ 25 changes these numbers by at most 0.3 percentage points: rCRS has almost no repeats.
Pair mates of `ds` libraries suffer less than merged reads, because each mate carries only one damaged
end, and in `ch` the pairs come from long molecules. ss libraries put C→T on both mates.

### 6.2 All endogenous records, decoys, time and memory

`excl. adapter` leaves out the `pair_adapter` mates (Section 3.2). Time is summed over all bwa steps
(aln ×3, samse, sampe). CPU = user + sys.

| dataset | aligner | mt correct % (all) | mt correct % excl. adapter | mt wrong | bact FP | numt FP | CPU s | wall s | max RSS MB |
|---|---|---|---|---|---|---|---|---|---|
| vi_none | bwa_adna | 92.90 | 99.70 | 0 | 0/31,011 | 704/1,028 | 6.6 | 4.3 | 318 |
| vi_none | bwa_anc | 92.89 | 99.70 | 0 | 0/31,011 | 673/1,028 | 5.7 | 2.9 | 221 |
| vi_none | bwa_default | 92.86 | 99.68 | 0 | 0/31,011 | 606/1,028 | 3.0 | 2.5 | 70 |
| vi_single | bwa_adna | 92.89 | 99.70 | 0 | 0/31,010 | 702/1,028 | 6.4 | 5.4 | 254 |
| vi_single | bwa_anc | 92.87 | 99.70 | 0 | 0/31,010 | 671/1,028 | 5.5 | 2.9 | 228 |
| vi_single | bwa_default | 92.85 | 99.68 | 0 | 0/31,010 | 602/1,028 | 3.1 | 2.3 | 70 |
| vi_dmid | bwa_adna | 93.05 | 99.70 | 0 | 0/31,017 | 691/1,032 | 6.2 | 4.0 | 179 |
| vi_dmid | bwa_anc | 93.03 | 99.68 | 0 | 0/31,017 | 655/1,032 | 5.6 | 3.0 | 162 |
| vi_dmid | bwa_default | 92.96 | 99.61 | 0 | 0/31,017 | 579/1,032 | 3.0 | 2.2 | 70 |
| vi_dhigh | bwa_adna | 89.24 | 95.64 | 0 | 0/31,071 | 519/1,034 | 6.0 | 4.2 | 104 |
| vi_dhigh | bwa_anc | 86.80 | 93.03 | 0 | 0/31,071 | 465/1,034 | 5.2 | 2.7 | 87 |
| vi_dhigh | bwa_default | 79.14 | 84.82 | 0 | 0/31,071 | 366/1,034 | 2.8 | 2.2 | 70 |
| vi_extreme | bwa_adna | 72.06 | 77.24 | 0 | 0/31,066 | 357/1,030 | 7.1 | 3.4 | 100 |
| vi_extreme | bwa_anc | 65.60 | 70.31 | 0 | 0/31,066 | 301/1,030 | 5.5 | 2.6 | 86 |
| vi_extreme | bwa_default | 51.92 | 55.66 | 0 | 0/31,066 | 208/1,030 | 2.6 | 2.1 | 70 |
| vi_ssextreme | bwa_adna | 68.40 | 73.38 | 0 | 0/31,051 | 373/1,025 | 5.9 | 3.0 | 102 |
| vi_ssextreme | bwa_anc | 63.29 | 67.90 | 0 | 0/31,051 | 317/1,025 | 4.8 | 2.5 | 85 |
| vi_ssextreme | bwa_default | 54.08 | 58.02 | 0 | 0/31,051 | 240/1,025 | 3.0 | 2.1 | 70 |
| ch_none | bwa_adna | 93.28 | 99.61 | 0 | 1/31,590 | 718/1,033 | 18.9 | 10.2 | 722 |
| ch_none | bwa_anc | 93.23 | 99.61 | 0 | 0/31,590 | 673/1,033 | 13.9 | 5.1 | 781 |
| ch_none | bwa_default | 93.16 | 99.55 | 0 | 0/31,590 | 603/1,033 | 3.5 | 3.1 | 73 |
| ch_single | bwa_adna | 93.31 | 99.60 | 0 | 1/31,592 | 710/1,036 | 19.1 | 11.2 | 790 |
| ch_single | bwa_anc | 93.25 | 99.60 | 0 | 0/31,592 | 667/1,036 | 13.6 | 4.9 | 684 |
| ch_single | bwa_default | 93.18 | 99.53 | 0 | 0/31,592 | 602/1,036 | 3.5 | 3.1 | 73 |
| ch_dmid | bwa_adna | 93.22 | 99.61 | 0 | 1/31,575 | 705/1,034 | 16.7 | 12.3 | 713 |
| ch_dmid | bwa_anc | 93.16 | 99.59 | 0 | 0/31,575 | 656/1,034 | 13.2 | 5.3 | 690 |
| ch_dmid | bwa_default | 93.06 | 99.49 | 0 | 0/31,575 | 572/1,034 | 4.0 | 2.8 | 73 |
| ch_dhigh | bwa_adna | 88.87 | 94.97 | 0 | 1/31,563 | 515/1,033 | 11.3 | 6.9 | 223 |
| ch_dhigh | bwa_anc | 86.24 | 92.19 | 0 | 0/31,563 | 466/1,033 | 8.9 | 3.9 | 190 |
| ch_dhigh | bwa_default | 78.17 | 83.56 | 0 | 0/31,563 | 377/1,033 | 3.8 | 2.7 | 73 |
| ch_extreme | bwa_adna | 71.07 | 75.96 | 0 | 1/31,565 | 367/1,039 | 10.9 | 5.5 | 167 |
| ch_extreme | bwa_anc | 64.30 | 68.74 | 0 | 0/31,565 | 307/1,039 | 8.1 | 3.5 | 118 |
| ch_extreme | bwa_default | 50.85 | 54.35 | 0 | 0/31,565 | 210/1,039 | 3.2 | 2.7 | 73 |
| ch_ssextreme | bwa_adna | 66.86 | 71.50 | 2 | 1/31,584 | 361/1,041 | 9.1 | 5.5 | 157 |
| ch_ssextreme | bwa_anc | 61.67 | 65.96 | 1 | 0/31,584 | 297/1,041 | 6.8 | 3.1 | 127 |
| ch_ssextreme | bwa_default | 52.95 | 56.63 | 1 | 0/31,584 | 224/1,041 | 3.0 | 2.8 | 73 |

Perfect sets: 0.5-1.3 CPU s, 17-165 MB, numt FP 47-141/200, bact FP 0/6,000. They are in `summary.md`.

### 6.3 By effective read length (merged mt reads, % correct)

| dataset | aligner | <30 | 30-39 | 40-49 | 50-69 | 70+ |
|---|---|---|---|---|---|---|
| vi_dhigh | *n* | 7,868 | 18,798 | 21,710 | 30,340 | 17,790 |
| vi_dhigh | bwa_adna | 98.20 | 95.77 | 96.66 | 95.19 | 93.88 |
| vi_dhigh | bwa_anc | 93.84 | 95.77 | 92.22 | 93.41 | 90.16 |
| vi_dhigh | bwa_default | 92.56 | 87.58 | 87.22 | 82.55 | 79.44 |
| vi_extreme | *n* | 7,851 | 18,842 | 21,710 | 30,367 | 17,725 |
| vi_extreme | bwa_adna | 86.45 | 77.83 | 80.76 | 75.86 | 70.68 |
| vi_extreme | bwa_anc | 73.61 | 77.83 | 67.95 | 71.40 | 62.01 |
| vi_extreme | bwa_default | 70.48 | 59.28 | 60.33 | 51.63 | 46.48 |
| vi_ssextreme | *n* | 7,856 | 18,792 | 21,733 | 30,342 | 17,734 |
| vi_ssextreme | bwa_adna | 82.50 | 75.15 | 76.66 | 71.50 | 66.69 |
| vi_ssextreme | bwa_anc | 71.37 | 75.15 | 66.28 | 68.05 | 60.44 |
| vi_ssextreme | bwa_default | 68.83 | 60.65 | 61.35 | 55.30 | 51.04 |
| ch_dhigh | *n* | 8,626 | 14,467 | 15,630 | 25,049 | 30,791 |
| ch_dhigh | bwa_adna | 97.87 | 95.90 | 96.64 | 95.21 | 92.24 |
| ch_dhigh | bwa_anc | 93.69 | 95.90 | 92.25 | 93.36 | 88.40 |
| ch_dhigh | bwa_default | 92.86 | 86.94 | 87.31 | 82.47 | 76.79 |
| ch_extreme | *n* | 8,621 | 14,482 | 15,647 | 25,066 | 30,761 |
| ch_extreme | bwa_adna | 86.56 | 77.98 | 81.38 | 76.27 | 66.79 |
| ch_extreme | bwa_anc | 73.54 | 77.98 | 68.58 | 71.70 | 58.29 |
| ch_extreme | bwa_default | 70.93 | 59.23 | 61.20 | 52.25 | 42.08 |

Without damage, every length bin is ≥99.1% for all presets. Losses grow with length: long molecules
carry interior damage (the SAFARI matrices apply the last row everywhere inside). The saw-tooth between
30-39 and 40-49 follows the integer steps of bwa's difference budget, as do the identical `adna`/`anc`
values at 30-39.

### 6.4 By damage events inside the read (merged mt reads, % correct)

| dataset | aligner | 0 | 1 | 2 | 3 | 4 | 5+ |
|---|---|---|---|---|---|---|---|
| vi_dhigh | *n* | 17,664 | 27,648 | 23,872 | 14,455 | 7,249 | 5,618 |
| vi_dhigh | bwa_adna | 99.74 | 99.79 | 99.66 | 99.43 | 87.34 | 46.21 |
| vi_dhigh | bwa_anc | 99.74 | 99.79 | 99.64 | 96.85 | 71.97 | 28.05 |
| vi_dhigh | bwa_default | 99.74 | 99.78 | 99.32 | 67.26 | 36.03 | 10.84 |
| vi_extreme | *n* | 5,183 | 13,880 | 19,869 | 19,638 | 15,279 | 22,646 |
| vi_extreme | bwa_adna | 99.73 | 99.78 | 99.78 | 99.01 | 75.23 | 21.05 |
| vi_extreme | bwa_anc | 99.73 | 99.78 | 99.71 | 93.73 | 54.60 | 10.10 |
| vi_extreme | bwa_default | 99.73 | 99.78 | 99.41 | 56.54 | 21.07 | 2.76 |
| vi_ssextreme | *n* | 10,546 | 16,575 | 17,307 | 14,979 | 11,724 | 25,326 |
| vi_ssextreme | bwa_adna | 99.81 | 99.78 | 99.75 | 98.78 | 70.66 | 13.34 |
| vi_ssextreme | bwa_anc | 99.81 | 99.78 | 99.71 | 92.80 | 49.03 | 6.05 |
| vi_ssextreme | bwa_default | 99.80 | 99.76 | 99.42 | 59.94 | 19.69 | 1.64 |
| ch_extreme | *n* | 4,558 | 11,971 | 17,047 | 17,316 | 14,391 | 29,294 |
| ch_extreme | bwa_adna | 99.76 | 99.81 | 99.74 | 98.57 | 78.78 | 31.57 |
| ch_extreme | bwa_anc | 99.76 | 99.80 | 99.71 | 91.96 | 63.20 | 19.66 |
| ch_extreme | bwa_default | 99.74 | 99.79 | 99.45 | 58.99 | 30.69 | 7.63 |

`bwa_default` collapses at 3 events because its seed (`-l 32 -k 2`) allows only 2 differences in the
first 32 bp, which is exactly where 5' C→T accumulates.

### 6.5 bwa's difference budget explains the misses (`bench/rcrs/damage_budget.py`)

For `bwa_adna` merged mt reads, the budget is `bwa_cal_maxdiff(len, 0.02, 0.01)`: 2-3 differences for
<30 bp, 3 for 30-39, 3-4 for 40-49, 4-5 for 50-69 and 5-11 for 70+. Damage events alone are counted, so
this is a lower bound; sequencing errors come on top.

| dataset | reads over budget | correct, all | correct within budget | correct over budget |
|---|---|---|---|---|
| vi_dmid | 0.00% | 99.70 | 99.70 | – |
| vi_dhigh | 3.97% | 95.64 | 99.59 | 0.03 |
| vi_extreme | 22.29% | 77.26 | 99.40 | 0.03 |
| vi_ssextreme | 26.25% | 73.39 | 99.50 | 0.02 |
| ch_dmid | 0.00% | 99.62 | 99.62 | – |
| ch_dhigh | 4.61% | 94.83 | 99.41 | 0.02 |
| ch_extreme | 24.17% | 75.23 | 99.21 | 0.02 |
| ch_ssextreme | 28.19% | 71.32 | 99.31 | 0.01 |
| perfect_vi_dhigh | 4.04% | 95.69 | 99.72 | 0.00 |
| perfect_vi_extreme | 21.68% | 78.10 | 99.71 | 0.00 |
| perfect_vi_ssextreme | 26.25% | 73.53 | 99.69 | 0.00 |

The within-budget losses (0.3-0.8%) are origin-crossing molecules plus reads pushed over budget by
sequencing errors. On the perfect sets only the origin-crossing reads remain. **For BreWeRY:** find
everything bwa finds (≥99.2% within budget), then rescue the over-budget reads: 4% of merged mt reads at
SAFARI-high, 22-28% at extreme. Per length bin this is 13-17% (<30 bp) up to 28-33% (70+) in the
extreme sets. Damage-consistent mismatches (ref C → read T; ref G → read A) must be nearly free.

### 6.6 Other observations

* **Origin-crossing molecules** (~0.3% of `vi`, ~0.4% of `ch` mt molecules): 0 of 300-310 `vi` merged
  reads mapped, because bwa aln is end-to-end on a linear rCRS. In `ch`, 18-43 of 430-440 such records
  map. In `ch_none` these are 41 mates of long molecules that lie entirely on one side of the origin,
  plus 2 merged reads that overhang it by a base or two. A circular-aware BreWeRY
  (e.g. an index over rCRS plus its first L-1 bases, with coordinates wrapped modulo 16,569) would
  recover them. The evaluator already scores wrapped positions correctly.
* **NuMTs**: mapped NuMT reads in `vi_none` (`bwa_adna`) have NM 0: 186, 1: 182, 2: 155, 3: 111, ≥4:
  70, all with MAPQ ≥ 25 because there is no competing locus. 26% of NuMT molecules come from the chr1
  629 kb NuMT (identity 1.000). SAFARI reported 15-86 NuMT FPs per 360 for linear aligners (bwa aln 17-19);
  its NuMT set was clearly more divergent. To score real specificity against NuMTs, align to rCRS + hg38, or compare
  NuMT FP between aligners at equal sensitivity.
* **Bacteria**: 0-1 FP per ~31,500 *C. coli* reads for all presets. The single `ch` FP of `bwa_adna` is the
  same undamaged 22-bp molecule (`bact_0014844`, placed at chrM:13858 with MAPQ 37) in every `ch` set.
  It is a genuine chance match, and a reminder that short reads plus a generous budget cost specificity.
* **Memory**: `bwa_adna` and `bwa_anc` grow to 700-800 MB RSS on undamaged `ch` data. Almost all of
  it is in the `aln -b -0` step on merged reads, which reach 500 bp with budgets of up to 11
  differences; the likely cause is bwa's backtracking stack for long reads near-perfectly matching a
  tiny reference, but this was not profiled. On damaged data they need 100-220 MB. `bwa_default`, which
  seeds, stays at ~70 MB.
* **Timing noise**: 3 repeats of `vi_dhigh` + `ch_none` with `adna`/`default`
  (`work/rcrs_bench/timing_repeat/`). CPU: 6.05-6.12 s and 19.17-19.32 s. Wall: 4.6-5.4 s and
  12.5-16.0 s, at load average 4-12 from other jobs. Use CPU time and same-session comparisons.

## 7. Running it (`bench/run_rcrs.sh`)

```bash
cd /home/gabriel/projects/BreWeRY
bash bench/run_rcrs.sh                                    # (re)generate missing datasets, bwa presets "adna default"
PRESETS="adna default anc" bash bench/run_rcrs.sh          # the full baseline of this document
DATASETS="vi_dhigh vi_extreme" INPUT=fastq PRESETS=adna LABEL=bwa_adna_fq RESULTS=work/rcrs_bench/results_fastq_check bash bench/run_rcrs.sh
EVAL_ONLY=1 PRESETS="adna default anc" bash bench/run_rcrs.sh   # re-score stored aln.bam (after evaluator changes)
FORCE=1 bash bench/rcrs/simulate.sh                       # rebuild all datasets (same seeds -> same data)
OUT=/tmp/big N_MT=1000000 N_BACT=300000 LENS=vi DAMAGES="dhigh extreme" PERFECT_LENS= bash bench/rcrs/simulate.sh   # larger timing set
```

**BreWeRY hook** (`ALIGNER=brewery`):

```bash
ALIGNER=brewery BREWERY_BIN=build/brewery BREWERY_OPTS="-n 0.01 -o 2 -l 16500" \
  RESULTS=work/rcrs_bench/results_brewery BASELINE_DIR=work/rcrs_bench/results bash bench/run_rcrs.sh
```

* `brewery index <ref.fa>` runs once per results label. It is timed (`index_timings.tsv`) and marked
  by `<label>/.indexed`.
* With `INPUT=bam` (default), each dataset gets one call
  `brewery aln -t $THREADS $BREWERY_OPTS <ref.fa> reads.bam > out`. The BAM mixes merged reads and
  adjacent pairs. With `INPUT=fastq` there are two calls: `... <ref.fa> merged.fq.gz` and
  `... <ref.fa> r1.fq.gz r2.fq.gz`.
* stdout may be SAM or BAM (detected by the gzip magic). Requirements:
  * Keep the read names. A `/1` `/2` suffix is tolerated.
  * Mark mates with 0x1/0x40/0x80, and do not set 0x1 on merged reads.
  * Write one primary record per input record. Records that are absent count as unmapped.
* `BASELINE_DIR`/`BASELINE` (default `bwa_adna`) select the reference run. Each dataset then gets a
  `compare.txt`: a 2x2 table per source and class (both / only bwa / only BreWeRY / neither), plus
  example reads that bwa places and BreWeRY misses. "only bwa_adna" must be 0 for the
  "find every bwa hit" goal.
* `ALIGNER=cmd ALIGN_CMD='...'` runs any other aligner. The command sees `$REF $READS_BAM $MERGED_FQ
  $R1_FQ $R2_FQ $THREADS $INPUT $READS`.
* The hook was tested with `bench/rcrs/brewery_cli_mock.sh`, a bwa-backed stand-in with the same CLI.
  `work/rcrs_bench/mock_check/` holds runs on 3 datasets with BAM and FASTQ input. Their per-read
  results are identical to `bwa_adna`, and `compare.txt` reports 0 discordant reads.

Outputs: `<RESULTS>/<label>/<dataset>/{aln.bam, report.txt, counts.tsv, per_read.tsv.gz, time_*.txt
(/usr/bin/time -v), timings.tsv, compare.txt, cmd.log, *.log}`, `<label>/timings.tsv`,
`machine_<aligner>.txt`, `summary.md`, `summary_{overall,len,dmg}.tsv`.

## 8. Files of this track

* Scripts: `bench/run_rcrs.sh`, `bench/eval_gargammel.py`, `bench/rcrs/{prepare_sources.sh,
  simulate.sh, gargammel_truth.py, fq2ubam.py, make_inputs.py, numts.py, dataset_stats.sh,
  summarize.py, compare_reads.py, damage_budget.py, brewery_cli_mock.sh, patches/}`. The older
  `bench/eval_sam.py`, `sim_adna.py` and `run_baseline.sh` are unchanged.
* Data: `data/ref/rCRS/`, `data/sim/{rcrs,sources,matrices,lengths}/`.
* Results and logs: `work/rcrs_bench/results/` (the baseline), `results_fastq_check/`, `mock_check/`,
  `timing_repeat/`, `repro/`, `logs/`. NuMT discovery intermediates are in `work/rcrs_bench/numts/`;
  smoke tests from the build are in `work/rcrs_bench/smoke/`.
* Builds: `third_party/gargammel/` (patched `src/fragSim.cpp`), `third_party/leeHom/`, each with
  `build.log`.

## 9. Caveats and open points

* **rCRS only.** The timings say nothing about hg38 performance, and NuMTs are not penalised. The
  same simulator and evaluator work with any reference: add `--alias` entries and a nuclear reference.
* **Length distributions are parametric**, not the empirical Vi33.19/Chagyrskaya histograms, and are
  extended down to 20 bp. SAFARI's merged-read length cut-off differs. Our `<30` bin (8% of molecules)
  is extra stress.
* **ART indels** create the `pair_adapter` class (~7% of mt records). They are reported separately.
  Lower ART indel rates (`-ir/-ir2/-dr/-dr2`) would remove most of them if a future version of the
  datasets wants that.
* **SAFARI matrices carry 0.14 interior damage at `dhigh`** (the last row is copied inward). That is
  heavier than typical real data in the interior and lighter at the ends than `extreme`.
* **Damage is simulated position-dependent** (gargammel matrices, as in real libraries), while
  BreWeRY's first model uses one constant C→T/G→A probability. The benchmark therefore tests that model
  under realistic misspecification, which is intended. Damage profiles (`deamSim -profile`, `.prof`)
  could be added through `simulate.sh` if position-aware models come later.

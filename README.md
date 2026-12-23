# BreWeRY

[![GitHub release](https://img.shields.io/github/v/release/grenaud/brewery)](https://github.com/grenaud/brewery/releases/latest)
[![install with bioconda](https://img.shields.io/conda/vn/bioconda/brewery.svg?label=bioconda&color=brightgreen)](https://bioconda.github.io/recipes/brewery/README.html)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/brewery.svg?label=bioconda%20downloads)](https://anaconda.org/bioconda/brewery)
[![Ubuntu PPA](https://img.shields.io/badge/Ubuntu%20PPA-grenaud%2Fbrewery-E95420.svg?logo=ubuntu&logoColor=white)](https://launchpad.net/~grenaud/+archive/ubuntu/brewery)
[![nf-core module](https://img.shields.io/badge/nf--core-module-24B064.svg)](https://nf-co.re/modules/brewery_aln)
[![License](https://img.shields.io/github/license/grenaud/brewery)](LICENSE)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.11.28.769906-blue.svg)](https://doi.org/10.64898/2026.11.28.769906)
[![How to cite](https://img.shields.io/badge/how%20to-cite-blue.svg)](#how-to-cite)

BreWeRY is a `bwa aln`-style short-read aligner for ancient DNA. Its FM-index is built over the two-letter
RY alphabet: A,G → R and C,T → Y, which is the low bit of the 2-bit code. Under this alphabet, C→T and G→A
deamination is invisible to the backward search. Candidate hits are then verified in DNA space against the
2-bit reference. Substitutions that damage can explain are scored with a C→T / G→A damage probability
that depends on the distance from the molecule end, estimated from the input by default; all other
substitutions are scored as ordinary mismatches.

## Features

- **Damage-blind search.** The FM-index is built over the RY alphabet, so C→T and G→A deamination never
  costs a difference in the backward search; every candidate is then verified in DNA space.
- **Damage-aware scoring and acceptance.** Substitutions that damage can explain are scored by their
  distance from the molecule end. A read with more differences than bwa's budget is still accepted when
  its C→T/G→A count is plausible under the damage model. The `YD:i` tag counts the damage events.
- **Damage model estimated from your reads.** By default the rate at the molecule ends, its decay and the
  interior floor are fitted on the input itself (`--damage auto`), for double- and single-stranded
  (`--ss-library`) libraries. The estimate is logged and written to `@PG`.
- **Faster than `bwa aln` with aDNA settings.** On 524,288 reads of a real tooth (hg38, 2 threads, idle machine,
  measured 2026-11-23 with the paper binary), BreWeRY used 0.43x the CPU time of `bwa aln -n 0.01 -o 2 -l 16500`
  with the estimated damage model and 0.25x with the fixed one (`--damage 0.3`), and aligned 10% more reads with
  MAPQ >= 25. On 10 million simulated molecules per dataset it used 0.37x the CPU time on GRCh38, 0.33x on T2T-CHM13
  and 0.14x on the giant sequoia genome, placing more reads correctly with fewer wrong placements in total
  (manuscript Supplement).
- **bwa-compatible.** It takes `bwa aln`'s options, with the same meanings and defaults. `--adna` sets the
  usual aDNA settings. `--bwa-compat` reproduces `bwa aln` + `samse`/`sampe` record by record. Pairs get
  bwa sampe's pairing and mate rescue; outside `--bwa-compat` the insert sizes come from merged reads and
  pairs together (below).
- **One pass, any input.** It reads BAM/SAM/CRAM/FASTQ(.gz) from a file, `-` or `/dev/fd/N` and writes
  SAM, BAM or uncompressed BAM directly, with no `.sai` step. A single input may mix merged reads and
  paired-end reads, as leeHom writes them. Aux tags (XI/YI/XJ/YJ, FF, RG, ZQ, ...) and the
  QC-fail/duplicate flags are passed through, and records are written in input order.
- **Multithreaded, deterministic.** Batches are pipelined over all threads, and the records are the same
  for any thread count. A per-read work budget (`--max-work`) keeps a few near-homopolymer and repeat
  reads from dominating the run time; such a read gets MAPQ 0.

## Status

`brewery index`, the single-end engine and bwa sampe's paired-end logic work. On rCRS
simulations the engine equals an exact oracle, and `--bwa-compat` reproduces `bwa aln` + `samse`/`sampe`
record by record up to documented bwa quirks. With bwa's aDNA settings (`--adna`) BreWeRY rescues damaged
reads bwa misses. In the paper (binary 16a9bed, estimated damage model), `--adna` used 0.65x to 1.74x
bwa's CPU time on the three teeth and 0.89x on yeast. On the development sets (older binaries, fixed
damage models) it was faster than bwa: on simulated hg38 chr1 sets it placed 85.4% of the endogenous
reads correctly against bwa's 75.1% at 0.48x bwa's CPU time (constant damage model: 0.38x, `--fast`: 0.25x),
on rCRS 0.93x (constant model 0.36x) and on chr21 0.62x ([docs/STEPS.md](docs/STEPS.md)). Its own RY difference budget gives up a few bwa hits with several
transversions or indels (0-0.1% of bwa's correctly placed reads). On the whole of hg38 primary (simulated,
414k reads) `--adna` with the fixed default damage model places 155,282 endogenous reads correctly against
bwa's 136,814 at 0.62x bwa's CPU. (These figures were measured with the fixed damage model, before the
estimate became the default.)
The damage model is positional (since 2026-11-11): the C→T/G→A rate decays from the molecule
ends towards a floor (docs/CALIBRATION.md §7). Since 2026-11-14 its parameters are estimated from the
input by default (`--damage auto`); `--damage 0.3` gives the fixed default model used before. Open issues: BreWeRY still maps more decoy reads than bwa
(hg38: 9,435 bacterial/random reads at MAPQ ≥ 25 against bwa's 3,699; chr1: 913 against 388), and mtDNA reads
across the origin stay unmapped. Details: [docs/STATUS.md](docs/STATUS.md).

## Install with Bioconda

With [Bioconda](https://bioconda.github.io/) set up:

    conda install -c bioconda brewery

## Install on Ubuntu

On Ubuntu 24.04 LTS (noble) and 26.04 (resolute) on x86-64 (amd64), install BreWeRY from the author's [Launchpad PPA](https://launchpad.net/~grenaud/+archive/ubuntu/brewery):

    sudo add-apt-repository ppa:grenaud/brewery
    sudo apt update
    sudo apt install brewery

The package installs the `brewery` command. To build from source, or to use a static executable, continue below.

## Build

Requirements:

- CMake ≥ 3.16
- a C++17 compiler (gcc ≥ 9 or clang ≥ 10)
- make
- zlib, libbz2 and liblzma development headers

htslib 1.24 is vendored in `deps/htslib` and built statically (see `deps/README.md`); the bwa 0.7.17
files `brewery index` uses are vendored in `deps/bwa` (see `deps/bwa/README.md`).

```sh
cmake -S . -B build                  # Release (-O3) by default
cmake --build build -j8
(cd build && ctest)                  # CMake >= 3.20 also accepts: ctest --test-dir build
./build/brewery version
```

Options:

- `-DBREWERY_NATIVE=ON` adds `-march=native`; otherwise x86-64 builds use `-mpopcnt`
  (`-DBREWERY_POPCNT=OFF` to drop it).
- `-DCMAKE_BUILD_TYPE=ASan` builds with AddressSanitizer + LeakSanitizer + UBSan.
- `-DCMAKE_BUILD_TYPE=UBSan` builds with UBSan only.
- `Debug` and `RelWithDebInfo` work as usual.
- `-DBREWERY_STATIC=ON` links `brewery` fully statically (glibc, libstdc++, zlib, bzip2, liblzma), which
  needs their `.a` archives (`libc6-dev`, `zlib1g-dev`, `libbz2-dev`, `liblzma-dev` on Debian and Ubuntu).

## Static executable

Each [GitHub release](https://github.com/grenaud/brewery/releases) has a static executable for Linux
x86-64 that needs nothing installed: no compiler, no htslib, no shared libraries. It runs on any x86-64
CPU with POPCNT (every one since 2008) and any Linux kernel since 3.2. There is no build for macOS, Windows
or ARM; build from source there.

```sh
tar xzf brewery-v1.0.2-linux-x86_64.tar.gz
cd brewery-v1.0.2-linux-x86_64
chmod +x brewery                     # tar keeps the mode; needed only if the binary was copied without it
./brewery version
```

Then use `./brewery` (or copy it to a directory in your `PATH`) wherever the Quick start below says
`./build/brewery`; the Quick start data are in `tests/data` of the repository
(`git clone https://github.com/grenaud/brewery`), so run it from the clone. `BUILD-INFO.txt` in the archive gives the commit, compiler and flags. The archives are
built with

```sh
tools/release/build_static.sh <commit-ish> <outdir> [name]   # e.g. tools/release/build_static.sh HEAD dist v1.0.2
```

which builds the commit in a scratch worktree (Release, `BREWERY_NATIVE=OFF`, `BREWERY_POPCNT=ON`, no
tests) and writes `<outdir>/brewery-<name>-linux-x86_64.tar.gz`. It also builds commits older than the
`BREWERY_STATIC` option, such as the paper binary 16a9bed.

## Quick start

The repository ships a tiny dataset in `tests/data`: the human mitochondrial genome (rCRS, 16.6 kb), 160
simulated ancient reads (merged, endogenous, NuMT and bacterial), 122 simulated read pairs, and 500 raw
2x75 bp pairs straight off the sequencer (adapters still in the reads, not merged yet). From the repository
root, after the build:

```sh
mkdir -p qs
./build/brewery index -p qs/rCRS tests/data/rCRS.fa                       # well under a second
./build/brewery aln qs/rCRS tests/data/rcrs_reads.fq.gz > qs/reads.sam    # single-end / merged reads
samtools view -c -q 25 qs/reads.sam                                        # 114 reads at MAPQ >= 25
./build/brewery aln -f qs/pairs.bam qs/rCRS tests/data/rcrs_pairs_r1.fq.gz tests/data/rcrs_pairs_r2.fq.gz
samtools flagstat qs/pairs.bam                                             # 232 of 244 mates mapped
```

Merging with leeHom while mapping, from the raw pairs (needs [leeHom](https://github.com/grenaud/leeHom)
1.3.1 or later and samtools in the `PATH`):

```sh
leeHom --ancientdna -fq1 tests/data/rcrs_raw_r1.fq.gz -fq2 tests/data/rcrs_raw_r2.fq.gz -u \
  | ./build/brewery aln --ubam qs/rCRS - \
  | samtools sort -o qs/raw.bam -
```

leeHom reports `Merged (trimming) 372; Merged (overlap) 115; Kept PE/SR 13`: 487 molecules merged into one
read each, and 13 too long for their mates to overlap, which stay pairs. All 461 reads from rCRS molecules
map; the 52 reads from random-sequence molecules stay unmapped. The reads were simulated with
`tools/validate/make_raw_pairs_fixture.py` (rCRS molecules of 25-200 bp with C→T/G→A damage, adapters,
sequencing errors).

Such a small input has too few reads to estimate the damage model (10,000 informative reads are needed), so
the log says so and the fixed default model (`--damage 0.3`) is used. Real libraries get the estimate.

## From leeHom to an uncompressed BAM

BreWeRY reads a stream and writes uncompressed BAM with `--ubam`, so read merging, alignment and sorting
can run as one pipe, with no intermediate files.

From two FASTQ files (leeHom 1.3.1 or later): `-u` makes leeHom write an uncompressed, unaligned BAM to
standard output, with the merged reads (flag 4, FF tag) and the pairs it could not merge (flags 77/141, mates
adjacent), which BreWeRY reads from `-`.

```sh
leeHom --ancientdna -fq1 reads_r1.fq.gz -fq2 reads_r2.fq.gz -u \
  | brewery aln --ubam ref.fa - \
  | samtools sort -o aligned.bam -
```

With an older leeHom, which writes FASTQ when its input is FASTQ, use its interleaved FASTQ output instead:
`leeHom --ancientdna -fq1 reads_r1.fq.gz -fq2 reads_r2.fq.gz -fqt /dev/stdout | brewery aln -p --ubam ref.fa -`
(`-p`: mates are adjacent and share a name; merged reads are then aligned as single reads).

From an unaligned BAM (for example raw MPI data): `-u` makes leeHom write uncompressed BAM, which keeps the
merged-read flags and leeHom's tags (FF, XI/YI, ...).

```sh
leeHom --ancientdna -u -o /dev/stdout raw.bam \
  | brewery aln --ubam ref.fa - \
  | samtools sort -o aligned.bam -
```

Drop `samtools sort` and write `-f aligned.bam --ubam` (or `> aligned.bam`) to keep the input order.

**Threads.** BreWeRY uses all cores by default (`-t 0`); leeHom uses one thread unless given `-t`. How many
it needs depends on the reference. Against a human genome one is enough, with no core reserved for it: on 1M
simulated 2x75 bp pairs against T2T-CHM13 (BreWeRY 1.0.2, default mode, 20 cores), leeHom alone took 5.3 s,
BreWeRY alone 46 s, and the pipe 49 s with either `-t 1` or `-t 2` for leeHom. Against a small reference
such as mtDNA, leeHom is the slower step, so give it `-t 4`: on 1M simulated pairs against rCRS the pipe
took 5.9 s with `-t 1` and 2.3 s with `-t 4`, and little less with more.

## Usage

```sh
brewery index ref.fa                 # ref.fa.{pac,ann,amb} (as bwa index) + ref.fa.{rybwt,rysa,ryhi}
brewery index -p idx/rCRS rCRS.fa    # any prefix
brewery aln [options] <idxbase> <in1> [in2] > out.sam
brewery aln --adna -t 0 -f out.bam ref.fa leeHom_output.bam   # aDNA settings (-n 0.01 -o 2 -l 16500), all cores
brewery aln --fast -t 0 -f out.bam ref.fa leeHom_output.bam   # the default; 0.31-0.43x the CPU of bwa aln -n 0.01 -o 2 -l 16500 on GRCh38 (paper)
brewery aln --sensitive -t 0 -f out.bam ref.fa in.bam          # more RY differences, slower (5x that CPU on yeast in the paper)
samtools view -u raw.bam | brewery aln --adna ref.fa - > out.sam              # any one-shot stream
brewery aln --adna ref.fa reads_r1.fq.gz reads_r2.fq.gz > out.sam             # two-file paired FASTQ
brewery aln --bwa-compat -n 0.01 -o 2 -l 16500 ref.fa in.bam > out.sam        # bwa aln + samse/sampe's records
```

**Modes.** One flag replaces bwa's aDNA incantation (explicit options override a mode's settings):

| mode | settings | hg38 chr1 development sets: CPU vs `bwa aln -n 0.01 -o 2 -l 16500` | endogenous reads placed correctly (bwa: 21,312) | decoys at MAPQ ≥ 25 (bwa: 388) |
|---|---|---:|---:|---:|
| `--adna` | `-n 0.01 -o 2 -l 16500` | 0.48x | 24,238 | 913 |
| `--sensitive` | `--adna` with `--ry-err 0.01` | 1.11x | 24,242 | 889 |
| `--adna --damage-decay 0` (constant damage model, Step 3) | | 0.38x | 24,216 | 1,700 |
| `--fast --damage-decay 0` | `--adna` with `-n 0.02` | 0.25x | 24,216 | 1,033 |
| `--fast --seed-min-len 16 --damage-decay 0` | | 0.19x | 24,204 | 485 |

(15,000-molecule subsample of each of four damage levels, 62,137 reads; docs/STEPS.md, rows S4 and Step 3;
measured with fixed damage models (rows without `--damage-decay 0`: the fixed default 0.3 / 0.1 / 0.1),
before the estimate became the default; `--fast` was measured with the constant model only. On the whole
of hg38 `--adna` with the fixed default model uses 0.62x bwa's CPU and `--sensitive` 1.16x.)
Without a mode, BreWeRY uses `--fast` (`-n 0.02 -o 2 -l 16500`) with the estimated damage model
(`--damage auto`) on every core (`-t 0`). `--bwa-defaults` gives bwa aln's generic settings
(`-n 0.04 -o 1 -l 32`); `-t N` sets the thread count.

`brewery aln` options:

- **bwa aln letters**, with the same meanings and defaults as bwa 0.7.17 (except `-m`, see Search):
  `-n -o -e -i -d -l -k -m -t -M -O -E -R -N -q -I -B -L -Y`. Like bwa, the default is `-n 0.04`. Ancient-DNA runs normally use
  `-n 0.01 -o 2 -l 16500`, which `--adna` sets. `-t 0` uses every core.
- **Output:** `-f/--out FILE` with `--sam`, `--bam` or `--ubam`. A file name ending in `.bam` selects BAM.
- **Input:** `-p` reads an interleaved FASTQ. Merged/single reads and mate pairs (adjacent 0x1 records
  of a BAM, two FASTQ files or `-p`) can be mixed; pairs get bwa sampe's treatment.
- **Pairs** (bwa sampe, computed per batch of `--batch-size` units, default 262,144 as sampe):
  insert-size inference, FR pairing with sampe's pair MAPQ, proper-pair flag, RNEXT/PNEXT/TLEN, SM/AM,
  and the Smith-Waterman mate rescue (`XT:A:M`; damage-aware scores unless `--bwa-compat`). sampe's
  options are long options here: `--max-insert` (`-a`), `--max-pair-occ` (`-o`), `--ap-prior` (`-c`),
  `--xa-hits` (`-n`), `--xa-hits-disc` (`-N`), `--no-mate-sw` (`-s`), `--force-isize` (`-A`).
- **Insert sizes** (docs/DESIGN.md §7.1): by default merged reads and pairs are samples of one empirical
  molecule-length distribution, pooled over the batches so far. leeHom merges every molecule whose mates
  overlap, so the pairs are its long tail: a pair is scored against the distribution conditional on the
  molecule being longer than the merge limit (the 3rd longest merged read; at most the two mates'
  length), and is proper up
  to sampe's Bayesian bound on that conditional distribution (`--ap-prior`), or up to its
  `--proper-quantile`. `--bwa-compat` keeps sampe's Gaussian of each batch's pairs.
- **Read group:** `-r '@RG\tID:..'`.
- **Damage:** the model is positional (docs/DESIGN.md §5.6): the C→T / G→A rate is
  `--damage` at the molecule ends and decays by `--damage-decay` per base towards
  `--damage-floor`, C→T from the 5' end and G→A from the 3' end of merged/single reads, C→T from
  the 5' end only for mates. **Give `--ss-library` for single-stranded libraries** (C→T at both ends).
  Damage events are scored by position and rule (b) uses the Poisson-binomial tail of the aligned C/G
  sites. **By default (since 2026-11-14) the three parameters are estimated from the input**, as with
  `--damage auto` (below). A fixed model is used instead when `--damage FLOAT`, `--damage-decay` or
  `--damage-floor` is given: the fixed default model `--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`
  with the values given, so **`--damage 0.3` gives the fixed default model** (the default from 2026-11-11
  to 2026-11-14), `--damage-floor 0.01` alone gives 0.3 / 0.1 / 0.01, and `--damage-decay 0` the constant
  model (one rate `--damage` everywhere, the default before 2026-11-11). The fixed defaults were
  calibrated on simulated data with high interior damage (docs/CALIBRATION.md §7). `--bwa-compat` has no
  damage model, so nothing is estimated with it. The presets (`--adna`, `--fast`, ...) do not change the
  damage model. The estimate keeps the first `--damage-est-max` (1,000,000) read units in memory, and an
  input with too few informative reads (below) is aligned twice; such a run keeps the fixed default
  model and says so at the info level (a warning with an explicit `--damage auto`).
  **`--damage auto`** (the default) estimates the positional model (`--damage`, `--damage-decay`, `--damage-floor`)
  from the input (docs/DESIGN.md §5.7): reads are aligned with the fixed default model, the C→T/G→A events of
  unique reads with MAPQ ≥ 25 are counted by distance from the molecule end (from CIGAR + MD, with the
  read type's curves and `--ss-library`), the curve is fitted by maximum likelihood (a coarse first fit
  on `--damage-est-first` reads, 2,000, unless the input is too small for a full fit to follow), and this is repeated on the next reads until the curve changes by
  less than `--damage-tol` (0.01) and the floor by less than a tenth of it; the model those last reads
  were aligned with is the result. Their alignments are kept (single and merged reads), and every other
  read, including the first ones (kept in memory, so stdin works), is aligned with it. The model is
  logged and written to `@PG DS` as options (`--damage E --damage-decay D --damage-floor F`; a run with
  them gives the same records), followed by `; estimated by default (...)` when no damage-model option
  was given; with too few informative reads (`--damage-est-min`, 10,000 per
  iteration) the fixed default model is kept, with a warning when `--damage auto` was given. On simulated
  chr21 sets it recovers the true curve (e.g. 0.3011 / 0.345 / 0.0109 for a simulated 0.30 / 0.35 / 0.01,
  0.011 with sequencing errors) in 2-3
  iterations and places the most reads at MAPQ ≥ 25, with 2.6-11x fewer contaminants than the fixed
  default model.
  **`--damage auto-const`** (what `--damage auto` was until 2026-11-13) estimates one constant rate
  instead (events per aligned C/G site, `--damage-est-min` 2,000). Measured on simulated chr1/hg38
  (docs/STATUS.md §6.11): within 0.008 of the true mean rate after 3 iterations; on undamaged data it maps
  far fewer decoys than the fixed default model (hg38 vi_none MAPQ ≥ 25: 586 vs 2,402), on damaged data it
  places fewer reads than the fixed positional model (hg38 -675 of 186,011, more wrong at MAPQ ≥ 25: 78 vs
  29) since one mean rate underweights terminal damage; 0.73x bwa's CPU on hg38 (fixed default 0.62x).
  Neither can be given with `--bwa-compat`; `--damage auto` cannot be combined with `--damage-decay` /
  `--damage-floor`.
  `--bwa-compat` scores damage like any mismatch, to reproduce bwa's hits. The `YD:i` tag counts the
  substitutions explained by damage. `--dmg-fnr`, `--dmg-min-len`, `--dmg-min-info`, `--dmg-alpha` and
  `--dmg-mapq` calibrate the damage acceptance rule; they are off by default, and docs/CALIBRATION.md
  measures them and proposes presets (recommended: `--dmg-fnr 1e-4 --dmg-alpha 1e-3 --dmg-mapq`).
- **Search:** `-m` defaults to 8,000,000 (bwa: 2,000,000), because the RY search queues more entries than
  bwa's for the same reads. A read whose MAPQ is settled at 0 with no XA to print stops verifying candidates
  (lossless for position class, CIGAR and MAPQ; its X0/X1 then count the hits verified so far);
  `--full-counts` verifies every candidate for exact X0/X1 (implied by `--bwa-compat`). `--max-verify N` caps the candidate positions verified per read (default 0:
  all; a cap makes X0/X1 estimates and can miss the best hit of an RY-repetitive read). `--max-work N`
  bounds each read's verification work (default 4,194,304 units of about one candidate position; DP work
  converted; docs/STATUS.md §6.13): a read beyond it, typically a near-homopolymer in RY or a repeat copy
  with millions of candidates, is reported at its best locus so far with MAPQ 0 (about 0.02% of the reads
  at MAPQ ≥ 25 on development data); `--max-work 0` removes the bound. `--text-mode
  auto|on|off` never changes results with `-l` at least the read length (seeding off, as in aDNA runs;
  with seeding, rarely, docs/HIPLANE.md §3.1); auto turns it on where it pays; it is off with `-e`. `--hi-rows T` (row mode,
  off by default) filters SA intervals of at most T rows with the index's hi-plane; it never changes
  results, has no effect with `-e` or on reads longer than `-l`, and pays only with `--bwa-compat` on
  large references (docs/HIPLANE.md). The `.ryhi` records the `.pac` it belongs to; a plane from before
  2026-10-30 (version 1) must be re-added with `--add-hi-plane`.
- **`brewery index`:** `-p PREFIX`, `-a auto|is|bwtsw`, `-s` SA interval (default: the densest up to 32
  whose samples fit in 64 MiB, i.e. 1 for mtDNA, 16 for hg38 chr21, 32 for hg38). The hi-plane `.ryhi`
  (2 bits per reference base) is written by default; `--no-hi-plane` skips it and `--add-hi-plane PREFIX`
  adds it to an existing index.

`brewery aln --help` lists everything.

Developer documentation (layout, module contracts, tests) is in [docs/DEV.md](docs/DEV.md). The algorithm
design is in [docs/DESIGN.md](docs/DESIGN.md).

## How to cite

If you use BreWeRY in your work, please cite the preprint:

> Renaud G. BreWeRY: fast and accurate ancient DNA mapping using a Burrows-Wheeler encoding of RYmers. *bioRxiv* 2026. [doi:10.64898/2026.11.28.769906](https://doi.org/10.64898/2026.11.28.769906)

BibTeX, as given by doi.org:

```bibtex
@article{Renaud_2026, title={BreWeRY: fast and accurate ancient DNA mapping using a Burrows-Wheeler encoding of RYmers}, url={http://dx.doi.org/10.64898/2026.11.28.769906}, DOI={10.64898/2026.11.28.769906}, publisher={openRxiv}, author={Renaud, Gabriel}, year={2026}, month=Dec }
```

## Acknowledgements

BreWeRY builds on `bwa aln`, written by Heng Li and Richard Durbin (Li and Durbin, 2009, Bioinformatics
25:1754), whose backtracking search it reimplements. Some of the ideas in BreWeRY came from Udo Stenzel (Max
Planck Institute for Evolutionary Anthropology, Leipzig), for example converting the reads to BAM and trimming
them while mapping. While the original idea is from the author, the code of BreWeRY was written with Claude
(Anthropic) under the author's direction, and the author verified the main results independently.

## License

Copyright Gabriel Renaud. BreWeRY is free software, released under the GNU General Public License, version 3 or
later (GPL-3.0-or-later). See [LICENSE](LICENSE). The vendored htslib is MIT/BSD licensed
(`deps/htslib/LICENSE`); the vendored bwa files are GPLv3 / MIT (`deps/bwa/README.md`), so a built binary
that includes them is distributed under GPLv3.

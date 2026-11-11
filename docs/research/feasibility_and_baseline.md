# BreWeRY: feasibility of the RY approach and the `bwa aln` baseline

Track: empirical feasibility + baseline benchmark harness. Run on 2026-10-21 on the project VM
(Intel Xeon Cascade Lake, 8 vCPU, 29 GB RAM, bwa 0.7.17-r1188, samtools 1.10, gcc 9.4).
All numbers below were produced by the code and commands listed in section 9. Anything that was not
measured is marked **UNVERIFIED**.

## 0. Key results

1. **RY has 1 bit per base, so short reads are not specific in RY space on a human-size genome.**
   Whole genome (hg38, both strands), exact matches of true 30-mers: only **3.0 %** are unique in RY,
   against 73.1 % in DNA. The median is 10 RY loci and the mean is 17,611. At 25 bp: 0 % unique,
   median 221. The break-even is about 35 bp (47.8 % unique in RY), and from 40-50 bp up RY is close to DNA
   (L=50: 68.1 % vs 80.3 %; L=70: 73.7 % vs 83.3 %). **chr21 alone hides this.** On chr21, 61.8 % of
   RY 30-mers are unique, so a chr21-only extrapolation would be badly wrong. I measured whole-genome
   numbers directly instead of extrapolating (section 3).
2. **k-mismatch RY search explodes for short reads.** A true 30-mer allowed bwa's 3 differences
   (as RY mismatches) has a **median of 33,577 RY candidate loci** genome-wide (mean 207k). A 50-mer
   with k=4 has a median of 4 (mean 62.5k, driven by repeats, p95 291k). A 70-mer with k=5 has a median
   of 1. Every RY candidate must be located (SA lookup) and verified in DNA, so full-k RY search is
   only attractive for L >= ~45-50 (section 4).
3. **Most damaged reads are RY-exact.** In the default simulation, 90.3 % of indel-free endogenous reads
   have 0 transversions (they match in RY with k=0) and 99.5 % have <= 1. The RY win therefore comes from a
   *stratified* search (RY k=0, then 1, ...) with early stopping. bwa, by contrast, must spend mismatches
   on every damage event (section 6).
4. **Unrestricted damage tolerance is unsafe for short reads.** If every read-T/ref-C and read-A/ref-G
   pair is free (the "DMG" model), E. coli 30-mers find a human locus with <= 3 other differences at a
   median of 6 loci. Plain DNA finds 0. True 30-mers also lose uniqueness (73.1 % to 65.9 % unique). The
   damage likelihood must be position-dependent (near the ends only) and must be scored, not just
   "allowed" (section 4.3).
5. **Baseline on chr21 (200k reads, 30 % contaminants, 8 threads):** `bwa aln -n 0.01 -o 2 -l 16500`
   used **72.9 CPU-s (0.36 ms/read)** with default damage. The same molecules without damage took 45.5 CPU-s,
   heavy damage took 157.5 CPU-s, and default `bwa aln` took 12.8 CPU-s (5.7x less). Per read,
   contaminants cost more than endogenous reads under default damage (0.48 vs 0.31 ms CPU). Under heavy
   damage the endogenous reads dominate (0.90 ms). Damage also hurts accuracy. Wrong/mapped at MAPQ >= 1
   rises from 0.054 % (no damage) to 0.36 % (default) and 0.85 % (heavy). Sensitivity at MAPQ >= 30 drops by
   1.2 points (default) and 8.0 points (heavy) (section 7).
6. **Whole-genome `bwa aln` timing is NOT yet measured (UNVERIFIED).** The hg38 bwa index was still
   building when this note was written (section 8). The chr21 numbers are a relative baseline only.

## 1. Data

| data | source | path | notes |
|---|---|---|---|
| hg38 chr21 | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz (md5 `184df2bd9b812b6e6b6da16c6021369e`) | `data/ref/hg38_chr21/chr21.fa` (+ bwa index, `.fai`) | 46,709,983 bp, 40,088,619 ACGT, 6,621,364 N; soft-masked (lowercase = RepeatMasker) |
| hg38 primary | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz (md5 `1c9dcaddfa41027f17cd8f7a82c7293b`) | `data/ref/hg38_full/hg38_primary.fa` | chr1-22, X, Y, M only (`samtools faidx` extract): 25 seqs, 3,088,286,401 bp, 2,937,655,681 ACGT. chr21 = 1.36 % of the non-N genome |
| E. coli K-12 MG1655 | NCBI efetch `NC_000913.3` (https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text) | `data/ref/ecoli_k12_mg1655/NC_000913.3.fa` | 4,641,652 bp; contaminant source |

`bwa index chr21.fa`: **57.3 s wall, 55.7 s user, 75 MB max RSS** (`data/ref/hg38_chr21/bwa_index.log`).

## 2. What `bwa aln -n 0.01 -o 2 -l 16500` actually does (bwa 0.7.17 source)

Source: `lh3/bwa` tag v0.7.17, copies in `work/feasibility/dl_bwa_src/`.

* `-n 0.01` is a *fraction*. The maximum number of differences per read is
  `bwa_cal_maxdiff(len, BWA_AVG_ERR=0.02, 0.01)`. That is the smallest k with Poisson(0.02·len) tail
  P(X>k) < 0.01 (`bwtaln.c:42-54`, `bwtaln.h:22`). It is computed per read (`bwtaln.c:111`). Result:

  * `-n 0.01`: length 15-21 -> 2, 22-41 -> 3, 42-63 -> 4, 64-89 -> 5, 90-116 -> 6, 117-145 -> 7, 146-175 -> 8.
  * default `-n 0.04`: 16-37 -> 2, 38-63 -> 3, 64-92 -> 4, 93-123 -> 5, 124-156 -> 6.

* The gap-open limit is clamped to the max diff of the *longest read in the batch* (`bwtaln.c:93-94`).
  `-o 2` allows 2 gap opens. Other defaults (`bwtaln.c:30-37`): `-o 1`; `-e -1` (long gaps disabled,
  `max_gape` 6 internally); `-l 32 -k 2`; `-n 0.04`; `-R 30`; `-m 2000000`; `-i 5`. Scores are mismatch 3,
  gap open 11, gap extension 4.
* `-l 16500` makes the seed longer than any read, so `seed_len = 0x7fffffff` and no seed region is used
  (`bwtaln.c:112`, `:118`). With default `-l 32 -k 2`, the first 32 bp allow only 2 differences, which is
  what makes default `aln` fast and damage-sensitive.
* The search is best-first over a priority stack. It stops once entries score worse than
  `best + s_mm` (`bwtgap.c:143`) or when there are more than `max_top2` (30) best hits (`bwtgap.c:174-175`).
  So an exact-matching read explores roughly one mismatch stratum. A read with m damage mismatches
  explores m+1 strata, and an unmappable read (contaminant) explores everything up to max diff.
* MAPQ (`bwase.c:101-110`): 37 if unique with no suboptimal hit, **25 if the number of mismatches equals the
  max diff**, 0 for repeats, otherwise `23 - log(#suboptimal)`. Extra damage mismatches therefore push reads
  to 25 or below even when they are placed correctly.

## 3. Exact-match specificity: DNA vs RY (and two damage-aware alternatives)

Program: `work/feasibility/ry_feasibility.cpp`, mode `exact`. 20,000 positions were sampled uniformly from chr21
(fixed seed 42, the 100-bp window contains no N, random orientation). The length-L query is the first L bases
of that oriented 100-mer, so the queries are nested. For every query, occurrences were counted on **both
strands** of the target under four match models. All candidates are found through an exact RY key
(unsigned 128-bit, L <= 128) and verified base by base:

* **DNA**: exact 4-letter match.
* **RY**: A,G -> R; C,T -> Y.
* **DMG**: asymmetric aDNA model. Read T matches ref C or T; read A matches ref A or G; everything else exact
  (ds-library C->T plus G->A, position-independent). DNA ⊂ DMG ⊂ RY.
* **CT**: "bisulfite-like" 3-letter model. C and T are merged (in read orientation), as in a C->T-converted
  index. This is the natural model for single-stranded libraries.

Counts include the read's own locus, so "unique" means count == 1. I validated the program against a naive
Python re-implementation on a 206 kb test genome with planted damaged repeats (40/40 exact and 15/15 Hamming
rows identical; `work/feasibility/check_naive.py`). Runtime: 1.2 s for the chr21 scan and 72 s for the hg38
scan (8 threads, 7 lengths).

### 3.1 Fraction of true L-mers that are unique, chr21 vs whole genome

| L | DNA uniq chr21 | DNA uniq hg38 | DMG uniq hg38 | CT uniq hg38 | RY uniq chr21 | RY uniq hg38 | RY median / mean / p95 hits hg38 | DNA median / mean / p95 hits hg38 |
|---|---|---|---|---|---|---|---|---|
| 25 | 0.792 | 0.699 | 0.441 | 0.527 | 0.116 | **0.000** | 221 / 28206 / 41503 | 1 / 810 / 1880 |
| 30 | 0.814 | 0.731 | 0.659 | 0.662 | 0.618 | **0.030** | 10 / 17611 / 18728 | 1 / 352 / 898 |
| 35 | 0.832 | 0.756 | 0.702 | 0.703 | 0.716 | **0.478** | 2 / 11876 / 10342 | 1 / 173 / 284 |
| 40 | 0.843 | 0.775 | 0.724 | 0.725 | 0.742 | 0.626 | 1 / 8134 / 5912 | 1 / 101 / 88 |
| 50 | 0.861 | 0.803 | 0.757 | 0.761 | 0.775 | 0.681 | 1 / 4554 / 2328 | 1 / 46 / 22 |
| 70 | 0.879 | 0.833 | 0.800 | 0.803 | 0.816 | 0.737 | 1 / 1384 / 843 | 1 / 21 / 6 |
| 100 | 0.893 | 0.851 | 0.831 | 0.834 | 0.852 | 0.785 | 1 / 324 / 57 | 1 / 8 / 5 |

(full distributions with p99/max and the CT/DMG mean/median are in `work/feasibility/exact_hg38.summary.tsv`
and `exact_chr21.summary.tsv`; per-query counts are in the matching `.tsv`.)

### 3.2 Repeats vs non-repeats (hg38; "rep" = >= 50 % of the 100-bp window soft-masked)

| L | subset (n) | DNA uniq | DMG uniq | RY uniq | RY median / mean hits | DNA median / mean hits |
|---|---|---|---|---|---|---|
| 25 | nonrep (9595) | 0.863 | 0.587 | 0.000 | 159 / 5333 | 1 / 154 |
| 25 | rep (10405) | 0.548 | 0.307 | 0.000 | 373 / 49298 | 1 / 1415 |
| 30 | nonrep (9595) | 0.872 | 0.840 | 0.045 | 6 / 2624 | 1 / 56 |
| 30 | rep (10405) | 0.601 | 0.492 | 0.016 | 26 / 31431 | 1 / 625 |
| 35 | nonrep (9595) | 0.880 | 0.866 | 0.661 | 1 / 1315 | 1 / 26 |
| 35 | rep (10405) | 0.642 | 0.551 | 0.310 | 5 / 21614 | 1 / 309 |
| 40 | nonrep (9595) | 0.886 | 0.873 | 0.834 | 1 / 436 | 1 / 11 |
| 40 | rep (10405) | 0.673 | 0.587 | 0.433 | 3 / 15234 | 1 / 184 |
| 50 | nonrep (9595) | 0.896 | 0.884 | 0.866 | 1 / 23 | 1 / 1 |
| 50 | rep (10405) | 0.718 | 0.640 | 0.511 | 1 / 8733 | 1 / 88 |
| 70 | nonrep (9595) | 0.906 | 0.894 | 0.879 | 1 / 1 | 1 / 1 |
| 70 | rep (10405) | 0.766 | 0.713 | 0.605 | 1 / 2660 | 1 / 39 |
| 100 | nonrep (9595) | 0.915 | 0.904 | 0.890 | 1 / 1 | 1 / 1 |
| 100 | rep (10405) | 0.793 | 0.763 | 0.687 | 1 / 621 | 1 / 14 |

### 3.3 Scaling and the random-text model (an extrapolation, kept for intuition)

For a random text of n positions (n ≈ 2 × 2.94e9 for both strands), the expected number of *other* exact RY
occurrences of an L-mer is n/2^L. That gives 176 (L=25), 5.5 (L=30), 0.17 (L=35), 0.005 (L=40), so
P(unique) ≈ 0.000 / 0.004 / 0.84 / 0.995. The measured hg38 RY uniqueness for non-repeat queries
(0.000 / 0.045 / 0.661 / 0.834) is close to this model for L <= 30. For L >= 35 it is limited by real
duplications, just like DNA. The random component scales linearly with genome size. That is why chr21
(2 × 40 M positions, about 73x smaller) shows 61.8 % unique RY 30-mers while the genome shows 3 %.
**Conclusion:** extrapolation from one chromosome is unreliable for RY at L <= 35. The table above is a direct
whole-genome measurement and not an extrapolation. It still covers hg38 primary chromosomes only (no
alt/decoy/unplaced contigs), and the queries come from chr21 only.

### 3.4 Contaminant (E. coli) L-mers against hg38 (20,000 queries)

| L | RY: frac with 0 hits | RY mean / median / p95 / max hits | DMG frac 0 hits | CT frac 0 hits | DNA frac 0 hits |
|---|---|---|---|---|---|
| 25 | 0.000 | 437.21 / 93 / 392 / 5434948 | 0.930 | 0.931 | 1.000 |
| 30 | 0.122 | 6.40 / 2 / 13 / 29754 | 0.998 | 0.997 | 1.000 |
| 35 | 0.903 | 0.24 / 0 / 1 / 1197 | 1.000 | 1.000 | 1.000 |
| 40 | 0.995 | 0.01 / 0 / 0 / 31 | 1.000 | 1.000 | 1.000 |
| 50 | 1.000 | 0.00 / 0 / 0 / 0 | 1.000 | 1.000 | 1.000 |

A 30-bp contaminant read has RY-exact human hits 88 % of the time (median 2). All of them must be located
and rejected in DNA space. At >= 35 bp an RY-exact search usually terminates empty.

## 4. k-mismatch candidate counts ("how many loci would an RY search with k mismatches return?")

Mode `hamming` of the same program: brute force over every target window using two bit-planes.
With code A=0 C=1 G=2 T=3, the low bit is the RY bit and the high bit distinguishes the transition partner.
Read bases A and T have lo == hi, C and G have lo != hi. The distances are:
RY = popcnt(lo^qlo) (= transversions), DNA = popcnt((lo^qlo)|(hi^qhi)), and DMG = popcnt((lo^qlo)|((hi^qhi)&qS))
(the number of non-damage differences). Mismatches only, no gaps. Values are cumulative loci with distance <= k,
both strands, own locus included. hg38: 200 true queries (the first 200 of the same sample), about 160 s per
length. chr21: 1000 queries. Contaminants: 100 E. coli queries vs hg38.

### 4.1 True reads, whole genome (hg38)

| L | k | RY median / mean / p95 | DMG median / mean / p95 | DNA median / mean / p95 | frac. reads with 1 RY candidate | with 1 DNA candidate |
|---|---|---|---|---|---|---|
| 30 | 0 | 10 / 37648 / 8138 | 1 / 1592 / 1132 | 1 / 1051 / 197 | 0.020 | 0.700 |
| 30 | 1 | 252 / 74720 / 184953 | 2 / 5199 / 15702 | 1 / 2126 / 1719 | 0.000 | 0.650 |
| 30 | 2 | 3516 / 117137 / 298242 | 10 / 13514 / 90339 | 1 / 4520 / 9571 | 0.000 | 0.610 |
| 30 | 3 **(bwa -n 0.01 max)** | 33577 / 207200 / 762125 | 99 / 27456 / 181245 | 1 / 9630 / 32933 | 0.000 | 0.575 |
| 30 | 4 | 221072 / 507324 / 1124082 | 916 / 46894 / 235313 | 2 / 17739 / 90822 | 0.000 | 0.495 |
| 30 | 5 | 1173741 / 1723701 / 3769655 | 6093 / 84185 / 583506 | 5 / 28340 / 159940 | 0.000 | 0.215 |
| 50 | 0 | 1 / 2237 / 1015 | 1 / 92 / 14 | 1 / 19 / 5 | 0.655 | 0.770 |
| 50 | 1 | 1 / 16602 / 8268 | 1 / 492 / 627 | 1 / 57 / 97 | 0.630 | 0.705 |
| 50 | 2 | 1 / 31262 / 77941 | 1 / 1581 / 2823 | 1 / 215 / 755 | 0.595 | 0.675 |
| 50 | 3 | 2 / 46768 / 200034 | 1 / 3729 / 9484 | 1 / 678 / 2029 | 0.475 | 0.660 |
| 50 | 4 **(bwa -n 0.01 max)** | 4 / 62549 / 290882 | 1 / 7434 / 47704 | 1 / 1665 / 4951 | 0.145 | 0.655 |
| 50 | 5 | 26 / 78981 / 454477 | 1 / 13190 / 76453 | 1 / 3307 / 10112 | 0.000 | 0.635 |
| 70 | 0 | 1 / 301 / 109 | 1 / 13 / 5 | 1 / 8 / 5 | 0.695 | 0.800 |
| 70 | 1 | 1 / 2036 / 1725 | 1 / 65 / 46 | 1 / 21 / 13 | 0.670 | 0.760 |
| 70 | 2 | 1 / 7096 / 10082 | 1 / 302 / 636 | 1 / 40 / 54 | 0.645 | 0.715 |
| 70 | 3 | 1 / 13701 / 44967 | 1 / 879 / 2225 | 1 / 77 / 216 | 0.625 | 0.695 |
| 70 | 4 | 1 / 20363 / 88753 | 1 / 2031 / 4136 | 1 / 181 / 586 | 0.605 | 0.690 |
| 70 | 5 **(bwa -n 0.01 max)** | 1 / 32791 / 221601 | 1 / 3945 / 10965 | 1 / 455 / 2073 | 0.595 | 0.685 |

The random-model check for L=30, k=3 is C(30,<=3)=4526 × 5.5 ≈ 25k RY loci. The measured median is 33.6k.

### 4.2 True reads, chr21 only (1000 queries; shows again how much a single chromosome understates the problem)

| L | k | RY median / mean / p95 | DMG median / mean / p95 | DNA median / mean / p95 | frac. reads with 1 RY candidate | with 1 DNA candidate |
|---|---|---|---|---|---|---|
| 30 | 0 | 1 / 226 / 534 | 1 / 32 / 90 | 1 / 18 / 11 | 0.603 | 0.808 |
| 30 | 1 | 5 / 755 / 2328 | 1 / 114 / 531 | 1 / 42 / 254 | 0.110 | 0.748 |
| 30 | 2 | 49 / 1390 / 5954 | 1 / 292 / 1395 | 1 / 84 / 589 | 0.000 | 0.717 |
| 30 | 3 **(bwa max)** | 431 / 2672 / 9839 | 3 / 567 / 3079 | 1 / 166 / 1074 | 0.000 | 0.683 |
| 50 | 4 **(bwa max)** | 1 / 820 / 3808 | 1 / 147 / 957 | 1 / 53 / 496 | 0.603 | 0.745 |
| 70 | 5 **(bwa max)** | 1 / 438 / 2022 | 1 / 79 / 748 | 1 / 37 / 237 | 0.671 | 0.773 |

(all k in `work/feasibility/ham_chr21.summary.tsv`)

### 4.3 Contaminant (E. coli) reads against hg38 (100 queries)

| L | k | RY median / mean / p95 | RY frac 0 | DMG median / mean / p95 | DMG frac 0 | DNA frac 0 |
|---|---|---|---|---|---|---|
| 30 | 0 | 3 / 5 / 15 | 0.14 | 0 / 0 / 0 | 0.99 | 1.00 |
| 30 | 1 | 94 / 154 / 523 | 0.00 | 0 / 0 / 0 | 0.95 | 1.00 |
| 30 | 2 | 1572 / 2686 / 6376 | 0.00 | 0 / 2 / 7 | 0.66 | 1.00 |
| 30 | 3 | 17667 / 29062 / 88791 | 0.00 | **6 / 28 / 116** | **0.09** | 1.00 |
| 30 | 4 | 138028 / 200050 / 613841 | 0.00 | 68 / 302 / 1488 | 0.00 | 1.00 |
| 50 | 3 | 0 / 0 / 1 | 0.90 | 0 / 0 / 0 | 1.00 | 1.00 |
| 50 | 4 | 0 / 1 / 4 | 0.52 | 0 / 0 / 0 | 1.00 | 1.00 |
| 50 | 5 | 7 / 12 / 37 | 0.01 | 0 / 0 / 0 | 1.00 | 1.00 |

Reading: with free, position-independent damage plus bwa's 3 other differences, 91 % of bacterial 30-mers
would "map" to human. In DNA space the same reads never get within 3 differences. Under a uniform base
model, one position matches under DMG with probability 3/8 (1.42 bits) instead of 1/4 (2 bits).

## 5. Search-tree size: a random-text model (not a measurement)

`work/feasibility/search_model.py` sums the expected number of alive trie nodes for a mismatch-only,
exhaustive k-mismatch backtracking of a true read. It ignores bwa's D-array lower bound and early stop,
so it is a proxy for the cost of an *unmappable* read. At whole-genome size (n = 5.9e9):

| L, k | DNA nodes | RY nodes | RY/DNA |
|---|---|---|---|
| 30, 3 | 7.5e4 | 3.6e4 | 0.5 |
| 50, 4 | 6.3e5 | 3.3e5 | 0.5 |
| 70, 5 | 4.1e6 | 1.7e6 | 0.4 |

The RY trie branches once per mismatch instead of 3 times but prunes about 2x later in depth (log2 n ≈ 32.5
vs log4 n ≈ 16). Net effect: about 2x fewer nodes, **plus** the RY candidates of section 4, which each need a
locate and a DNA check. For an unmappable 30-mer this makes the RY trie *more* expensive than DNA. For
>= 45-50 bp the RY trie is about 2x cheaper and leaves very few candidates.

## 6. What do real (simulated) damaged reads look like? (`work/feasibility/diff_spectrum.py`)

Indel-free endogenous reads of the 200k simulation were compared with their true locus:

| | default damage (0.30 / decay 0.65 / interior 0.01) | heavy damage (0.50 / 0.75 / 0.03) |
|---|---|---|
| reads analysed | 139,442 | 139,442 |
| 0 transversions (RY-exact) | 90.34 % | 90.34 % |
| <= 1 transversion | 99.46 % | 99.46 % |
| DNA diffs <= bwa max diff | 99.85 % | 97.16 % |
| non-damage diffs <= bwa max diff | 100 % | 100 % |
| "rescuable" (DNA diffs > max diff but non-damage diffs <= max diff) | 0.15 % | 2.84 % (<= 30 bp: 3.6 %, 31-40 bp: 4.5 %, 41-60 bp: 2.4 %, > 60 bp: 1.7 %) |

Transversions come only from sequencing errors (0.002/base, 2/3 of them transversions) and SNPs (0.001/base),
so they are identical between the two damage settings. Pure recall rescue is therefore modest. The larger
gains are in **MAPQ** and **mis-mapping** (section 7) and, above all, **speed**: a damaged read in RY space sits
in stratum 0, while bwa must open one stratum per damage event.

## 7. Baseline: `bwa aln` on hg38 chr21

Command: `bash bench/run_baseline.sh` (defaults) plus a heavy-damage variant (section 9). Data: 200,000
molecules, log-normal length (mean 50, sd 20, truncated 25-150; realised mean 51.2, median 47).
Composition: 140,011 endogenous chr21, 30,208 E. coli and 29,781 random. 8 threads. Timings come from
`/usr/bin/time`. **Load caveat:** a niced single-threaded `bwa index` of hg38 ran concurrently (load average
about 7 at start), so treat wall times as approximate and prefer CPU time (`user_s`).

### 7.1 Timing (bwa aln step; `samse` adds about 1.5 CPU-s / 2 s wall per 200k reads)

| run | reads | wall s | user s | CPU ms/read | reads/s (wall) |
|---|---|---|---|---|---|
| aDNA params, default damage, all | 200,000 | 10.72 | 72.88 | 0.364 | 18,657 |
| aDNA params, same molecules, no damage | 200,000 | 7.01 | 45.52 | 0.228 | 28,531 |
| aDNA params, default damage, endogenous only | 140,011 | 6.74 | 43.89 | 0.313 | 20,773 |
| aDNA params, default damage, E. coli only | 30,208 | 2.14 | 14.46 | 0.479 | 14,116 |
| aDNA params, default damage, random only | 29,781 | 2.10 | 14.13 | 0.474 | 14,181 |
| default `bwa aln`, default damage | 200,000 | 2.40 | 12.84 | 0.064 | 83,333 |
| default `bwa aln`, no damage | 200,000 | 1.91 | 10.48 | 0.052 | 104,712 |
| aDNA params, **heavy** damage, all | 200,000 | 22.16 | 157.45 | 0.787 | 9,025 |
| aDNA params, heavy damage, endogenous only | 140,011 | 17.84 | 125.84 | 0.899 | 7,848 |
| aDNA params, heavy damage, E. coli / random only | 30,208 / 29,781 | 2.18 / 2.10 | 15.35 / 15.16 | 0.51 / 0.51 | ~14,000 |
| default `bwa aln`, heavy damage | 200,000 | 2.71 | 16.52 | 0.083 | 73,801 |
| aDNA params, **ss library** (C->T at both ends, default rates), all | 200,000 | 9.89 | 66.46 | 0.332 | 20,222 |
| aDNA params, ss library, endogenous only | 140,011 | 6.24 | 38.17 | 0.273 | 22,438 |
| default `bwa aln`, ss library | 200,000 | 2.30 | 12.56 | 0.063 | 86,957 |

Max RSS of `bwa aln -t 8` on chr21 was 0.8-1.1 GB. The sum of per-subset CPU (43.9 + 14.5 + 14.1) matches the
mixed run (72.9). Most of the aDNA-parameter cost is (a) exhaustive search of contaminants and (b) extra strata
for damaged reads. The second grows quickly with damage (45.5 -> 72.9 -> 157.5 CPU-s for no / default / heavy).

### 7.2 Accuracy (`bench/eval_sam.py`, correct = same contig + strand, |POS - truth| <= 10)

Endogenous reads (n = 140,011). "correct" is a fraction of all endogenous reads; "wrong/mapped" is a fraction
of reads mapped at that MAPQ.

| run | mapped (any) | correct MAPQ>=0 | correct >=1 | correct >=25 | correct >=30 | wrong/mapped >=1 | wrong/mapped >=25 | contaminants mapped (any / >=25) |
|---|---|---|---|---|---|---|---|---|
| aDNA, no damage | 0.9999 | 0.8950 | 0.8535 | 0.8143 | 0.8141 | 0.054 % | 0.008 % | 0.035 % / 0.035 % |
| aDNA, default damage | 0.9984 | 0.8878 | 0.8469 | 0.8085 | 0.8017 | 0.364 % | 0.011 % | 0.047 % / 0.043 % |
| aDNA, heavy damage | 0.9731 | 0.8586 | 0.8188 | 0.7846 | 0.7342 | 0.848 % | 0.093 % | 0.060 % / 0.057 % |
| default, no damage | 0.9992 | 0.8939 | 0.8529 | 0.8137 | 0.8127 | 0.052 % | 0.005 % | 0 / 0 |
| default, default damage | 0.9876 | 0.8781 | 0.8378 | 0.8020 | 0.7732 | 0.372 % | 0.032 % | 0 / 0 |
| default, heavy damage | 0.9007 | 0.7947 | 0.7586 | 0.7315 | 0.6338 | 0.875 % | 0.194 % | 0.003 % / 0.003 % |

ss-library variant (`work/baseline/chr21_n200000_ss`), aDNA parameters: mapped 0.9991; correct 0.8890 / 0.8483 /
0.8048 at MAPQ >= 0 / 1 / 30; wrong/mapped at MAPQ >= 1 0.321 %. Default `bwa aln`: correct at MAPQ >= 30 0.7830.
Rescuable reads: 0.08 %.

About 10.5 % of chr21 reads are repetitive (MAPQ 0, randomly placed), so roughly 0.895 is the ceiling at MAPQ >= 0.
Breakdowns by read length and by number of damage events are in `work/baseline/*/accuracy_<label>.txt`.
For example, in the heavy-damage set, aDNA-parameter `bwa aln` places 72.8 % of reads with >= 3 damage events
correctly, against 90.1 % of reads with 0 events. In the default-damage set, default `bwa aln` places only
53.4 % of the >= 3-event reads correctly, against 80.8 % with aDNA parameters.

## 8. Whole-genome baseline: pending (UNVERIFIED)

`nice -n 19 bwa index -a bwtsw -b 100000000 data/ref/hg38_full/hg38_primary.fa` was started at 14:46 UTC in the
background (PID 609139). At 15:16 it had processed 1.66 G of 6.18 G BWT characters. BWT construction is
single-threaded, and SA construction follows, so the expected finish is around 16:30-17:00 UTC (UNVERIFIED).
Progress is in `data/ref/hg38_full/bwa_index.log`; `/usr/bin/time -v` statistics are appended at the end.
Once `hg38_primary.fa.sa` exists, run:

```bash
REF=data/ref/hg38_full/hg38_primary.fa N=20000 SKIP_DEFAULT=1 OUT=work/baseline/hg38_n20000 bash bench/run_baseline.sh
```

`run_baseline.sh` refuses to start a second `bwa index` while one for the same file is running.
Expect whole-genome per-read cost to be several times the chr21 cost: bigger BWT, cache misses, and many more
near-matches (compare sections 3 and 4 for chr21 vs hg38). This is **UNVERIFIED**.

## 9. Reproduce

```bash
cd /home/gabriel/projects/BreWeRY
# feasibility program
g++ -O3 -march=native -std=c++17 -pthread work/feasibility/ry_feasibility.cpp -o work/feasibility/ry_feasibility
cd work/feasibility; R=../../data/ref
./ry_feasibility exact   $R/hg38_chr21/chr21.fa          $R/hg38_chr21/chr21.fa  20000 42 8 exact_chr21 25 30 35 40 50 70 100
./ry_feasibility exact   $R/hg38_full/hg38_primary.fa    $R/hg38_chr21/chr21.fa  20000 42 8 exact_hg38  25 30 35 40 50 70 100
./ry_feasibility hamming $R/hg38_chr21/chr21.fa          $R/hg38_chr21/chr21.fa  1000  42 8 ham_chr21 5 30 50 70
./ry_feasibility hamming $R/hg38_full/hg38_primary.fa    $R/hg38_chr21/chr21.fa  200   42 8 ham_hg38  5 30 50 70
./ry_feasibility exact   $R/hg38_full/hg38_primary.fa    $R/ecoli_k12_mg1655/NC_000913.3.fa 20000 42 8 exact_ecoli_vs_hg38 25 30 35 40 50 70 100
./ry_feasibility hamming $R/hg38_full/hg38_primary.fa    $R/ecoli_k12_mg1655/NC_000913.3.fa 100 42 8 ham_ecoli_vs_hg38 5 30 50
python3 -I make_tables.py exact; python3 -I make_tables.py ham_hg38      # markdown tables
python3 -I search_model.py
cd ../..
# baseline (about 1 min each on chr21)
bash bench/run_baseline.sh
OUT=work/baseline/chr21_n200000_heavydmg SIM_EXTRA="--dmg-terminal 0.5 --dmg-interior 0.03 --dmg-decay 0.75" bash bench/run_baseline.sh
OUT=work/baseline/chr21_n200000_ss SIM_EXTRA="--library ss" bash bench/run_baseline.sh
python3 -I work/feasibility/diff_spectrum.py data/ref/hg38_chr21/chr21.fa work/baseline/chr21_n200000/dmg_hum.fq
```

Wall times observed: hg38 load about 21 s; exact scan 72 s; Hamming 160-195 s per length (200 queries);
each chr21 baseline about 55-70 s including simulation.

## 10. Implications for the BreWeRY design

* The RY index works as intended for reads >= ~40 bp. For reads <= 30-35 bp, which are a large share of
  aDNA libraries, an RY hit is rarely conclusive. A 30-mer returns a median of 10 RY loci (mean 17.6k) and
  a 25-mer 221. Plan a length-dependent strategy: RY for long reads; for short reads, either DNA
  backtracking, a capped RY verification with fallback, or a 3-letter (CT / GA) index, which keeps almost
  all DNA specificity (hg38 L=30: 66.2 % unique vs 73.1 % DNA vs 3.0 % RY).
* The search must be stratified by the number of RY mismatches (transversions), with bwa-like early stopping.
  90 % of endogenous reads finish at stratum 0 and 99.5 % by stratum 1. Exhaustive full-k RY search costs
  about 33k candidates per 30-mer and should be avoided.
* Verification needs locate (SA lookup) plus a DNA text check per RY candidate. The RY index needs its own
  SA/BWT order: positions coincide with the DNA text, but suffix order does not, so bwa's `.sa` cannot be reused.
  Large RY intervals, driven by repeats (means in the thousands at every L), need a cap on interval size and a
  repeat path (MAPQ 0 as in bwa, or DNA-index fallback).
* Damage must be scored in a position-dependent way, not simply allowed. Position-free damage tolerance makes
  bacterial 30-mers look human (section 4.3). The "likelihood" step should give near-zero weight to interior
  C->T / G->A, or count them as mismatches beyond the terminal ~5-10 bases.
* Contaminants are the irreducible cost. In real aDNA libraries they are often the majority (UNVERIFIED
  generalisation; typical endogenous content varies widely). For them, damage-awareness does not help. Gains
  must come from a cheaper exhaustive search (the RY trie is about 2x smaller for L >= 50; bidirectional
  FM-index search schemes, see below), from SIMD/batching, and from threading.
* Output compatibility: bwa's MAPQ penalises damage (25 when mismatches equal max diff; suboptimal hits
  within max diff lower it further). If BreWeRY "rescues" damage it will legitimately report higher MAPQ than
  bwa on the same reads. Decide whether that is wanted (see open questions).

### Pointers for other tracks (not verified here)

* Bisulfite aligners face the same asymmetric C->T problem: Bismark (C->T / G->A converted 3-letter genomes),
  bwa-meth and BSMAP (asymmetric wildcard T~C). Worth borrowing ideas from. **UNVERIFIED** details.
* Exhaustive k-mismatch/edit search with bidirectional FM-indexes ("search schemes": Kucherov, Salikhov &
  Tsur 2014; Kianfar et al. 2018 "optimum search schemes"; the Columba aligner) promises large speedups exactly
  for the exhaustive case that dominates contaminant reads. **UNVERIFIED** citation details.

# BreWeRY: fast k-difference search in an RY FM-index

Track: fast search (algorithms, data structures, SIMD/threading) for an RY-alphabet, bwa-aln-style,
exhaustive k-difference search. Written 2026-10-22, completed 2026-10-23, on the project VM (8 vCPU KVM Cascade
Lake, 29 GB, gcc 9.4). All numbers are from code in `work/fast_search/` (section 9) or from cited papers. Untested
claims are marked **UNVERIFIED**. **Load caveat:** other agents were running heavy jobs concurrently (load average
10-14 on 8 vCPUs), so wall-clock numbers here are pessimistic and noisy. Prefer the operation counts (extension
calls, located rows, LF steps), which do not depend on load.

Terminology. An *extension* is one call that extends a bi-interval by one character in either direction and
returns all children; it costs two rank queries (section 1.3). The *trie nodes* of a search are the strings it
enumerates. *Candidate rows* are the BWT rows of the final intervals; each needs a locate (SA lookup) plus a DNA
check, unless something filters it first. `k` is bwa's per-read maximum number of differences for
`-n 0.01` (30-41 bp: 3, 42-63: 4, 64-89: 5, 90-116: 6). "bwa-like" means unidirectional backtracking with bwa's
D-array lower bound (`naiveD` in the tables). It is exhaustive unless marked "strata".

---------------------------------------------------------------------------------------------------------------

## 0. Key results

Scope: bwa-aln-style k-difference search (k from bwa's `-n 0.01`) through an RY FM-index, measured on hg38 (both
strands, 6.18e9 positions) and rCRS, against `bwa aln -n 0.01 -o 2 -l 16500`.

1. **One RY index is bidirectional at no cost.** Li's FMD-index carries over to RY verbatim (complement is a bit
   flip) and keeps bwa's text coordinates. `bwa index` builds it from an R→A, Y→T FASTA. With two symbols, an
   extension in either direction costs two rank queries, the same as one backward step (section 1; recurrences
   checked by brute force).
2. **The binary alphabet removes most pruning.** A string becomes unique on hg38 at about 32.5 RY characters,
   against 16.3 DNA characters. bwa's D-array kills a 100-bp contaminant read almost at the root in DNA (403
   extension calls) but leaves 3.5e5 calls in RY (section 2.2).
3. **minU search schemes are the best RY search, and their lead grows with read length.** Exhaustively on hg38,
   against bwa-like RY backtracking, minU needs 1.5x fewer extension calls at 30 bp, 4.8-6.3x fewer at 50 bp and
   50-85x fewer at 100 bp with Hamming distance (edit: 1.0x, 4.4-5.6x, ≥ 190x). Kucherov k+1, 01*0 and pigeonhole
   are 1.0-290x behind minU. A random-text model reproduces the minU counts within 36 % (sections 2.3-2.4).
4. **RY pays an alphabet penalty, worst under edit distance.** At equal algorithm (minU), contaminant reads need
   14-72x the DNA tree with Hamming distance and 50-320x with edit distance. Edit costs 3.4-9.2x the Hamming tree in
   RY (2.0-5.6x with strata), against 1.06-2.3x in DNA (sections 2.3, 2.5).
5. **Strata make endogenous reads cheap.** Stopping at best + 1 cuts the RY minU tree 5-22x. It then costs 0.07-1.3x
   the tree of bwa-like DNA backtracking on hg38 and 0.55-1.1x on rCRS. Damage does not change the RY tree, only where
   the search stops, and damage-aware scoring needs 1.07-1.26 strata per read instead of 1.5-2.9 (sections 2.6, 6.1).
6. **Verification, not search, is RY's bottleneck.** A random 30-mer has about 2.6e4 RY candidates on hg38 (3.6e4
   measured; 1.7e5 with edit distance), and each costs a 31-step LF walk: 6.3 µs, or 1.2 µs batched. Among ≥ 50-bp
   endogenous reads, 5 of 50 carry 91-98 % of all verifications (sections 4.1-4.2).
7. **A uniform verification cap is not lossless; a stop rule is.** A 5000-position cap would leave 0.9-3.5 % of the
   endogenous reads that bwa maps unmapped, mostly unique hits hidden in RY floods. Stopping once two hits reach the
   lower bound of the unverified rows loses nothing and, by an optimistic bound, costs about what the cap costs on
   endogenous reads. Reads without any DNA hit, such as contaminant 30-mers, get no shortcut (section 4.5).
8. **Rank structure and locate.** The L64 layout of DESIGN §3 is the right one: 202 ns per dependent LF step on hg38
   (bwa's DNA occ: 338 ns), and 39 ns per step with 16 interleaved, prefetched walks. The SA sampling interval is the
   locate knob (s = 16 or 8 halves or quarters every locate). Text-position sampling, SIMD popcount, wavelet trees,
   EPR dictionaries, run-length indexes, two-line layouts, in-text verification and first-q tables do not pay here
   (sections 3, 4.1, 4.3).
9. **The hi-plane**, one DNA bit per RY row (772 MB for hg38), filters RY intervals by DNA inside the index with a
   PEXT row-set extension: the median verified positions of 30-mers fall 16-420x, trees shrink 1.2-4.3x, and no hit is
   lost (brute force on rCRS, per-read hit counts on hg38). Adopting it is a decision for the user (sections 4.4, 8.1).
10. **Projection against bwa on hg38.** The cost model is calibrated on bwa itself (230-380 ns per node of its DNA
    tree). BreWeRY's current engine, an RY port of bwa's backtracking, is projected 4-1900x slower than bwa without a
    cap, and 1.1-570x slower when batched. Batched stratified minU with the lossless stop and an edit search at
    Hamming cost would take 0.3-0.9x bwa's time for 40-100-bp contaminants and 0.17-0.22x for ≥ 70-bp endogenous
    reads. It would be 1.8-1.9x behind for 30-50-bp endogenous reads and 3.8x behind for 30-bp contaminants, both at
    par with s = 8. fmlab's present edit search is 1.7-5.5x behind bwa wherever the edit tree dominates (section 6.3).
11. **Recommendation (section 7).** Keep the bwa port as the reference engine. Build L64 with a configurable SA
    interval (and optionally the hi-plane), batch locate, and verify with the lossless stop. Then replace the search by
    stratified minU with an edit search whose tree is at most 2x the Hamming tree; that edit search is the gating
    item. After that: a batched search, hi-plane row mode, threads. Five decisions for the user are in section 8.

---------------------------------------------------------------------------------------------------------------

## 1. Bidirectional FM-index over RY

### 1.1 Background

* **2BWT** (Lam, Li, Tam, Wong, Wu, Yiu, "High throughput short read alignment via bi-directional BWT",
  IEEE BIBM 2009, pp. 31-36, doi:10.1109/BIBM.2009.42) keeps the BWT of T and of reverse(T) and keeps the two
  intervals in sync. That costs O(sigma) rank queries per step. It is the index behind SOAP2/SOAP3.
* **Wavelet-tree bidirectional search** (Schnattinger, Ohlebusch & Gog, CPM 2010 / Information and
  Computation 2012) costs O(log sigma) per step. **EPR dictionaries** (Pockrandt, Ehrhardt & Reinert, RECOMB 2017,
  LNCS 10229:190-206, doi:10.1007/978-3-319-56970-3_12) make it O(1) per step, and Columba uses them.
* **FMD-index** (H. Li, "Exploring single-sample SNP and INDEL calling with whole-genome de novo assembly",
  Bioinformatics 28(14):1838-1844, 2012; arXiv:1203.6364, Algorithms 2-3). Index the text
  T = X · rc(X) (bwa indexes exactly this; `l_pac*2 == seq_len`). The *bi-interval* [k, l, s] of W gives the
  first row of W (k), the first row of rc(W) (l) and the shared size s. Backward extension of W by a
  computes k_a and s_a with ordinary rank queries. The interval of rc(aW) = rc(W)·comp(a) is a sub-interval of
  rc(W)'s interval, and its offset follows from the sizes s_b of the sibling extensions. Forward extension of W by
  a *is* backward extension of rc(W) by comp(a) (swap k and l). So one index is bidirectional, at no extra
  space.

### 1.2 FMD works verbatim for RY

The construction needs only an involutive complement under which the indexed text is closed. RY complement is
R<->Y, a bit flip of the RY bit (A=0,C=1,G=2,T=3, so RY = low bit). The RY projection commutes with reverse
complement, because A<->T maps R<->Y and C<->G maps Y<->R: ry(rc(x)) = rc_RY(ry(x)). Hence the RY FMD text is just the
RY projection of bwa's DNA FMD text, **with identical text coordinates** (position p in [0, 2L), with
p >= L on the reverse strand). Only the suffix order differs.

Shortcut used for all prototypes in this track. Write the RY genome as a FASTA with R->`A`, Y->`T`
(`work/fast_search/src/fa2ry.cpp`; N and IUPAC codes become random R/Y, as bwa does for N). Because bwa's
complement maps A<->T, `bwa index` then builds exactly the RY FMD index: the `.bwt` holds only A/T, and
`L2 = (3088286401, 3088286401, 3088286401, 6176572802)` for hg38. #R = #Y = n/2 exactly, as the symmetry demands.
`bwa index` on the 3.1 Gbp RY FASTA took 1 h 27 min wall and 4.5 GB RSS (`hg38_ry/bwa_index.log`, BWT plus SA with
interval 32). bwa's DNA index of the same genome cannot be reused for search, but its `.pac` is the DNA
verification text, coordinate for coordinate. Two cautions: N runs become random R/Y on both sides, so hits
overlapping `.amb` holes must be rejected as bwa does; and with a single sentinel, matches across contig
boundaries must be filtered using the `.ann` boundaries.

### 1.3 Exact recurrences for a binary alphabet

Text T = X·rc(X)·$ over {0 = R, 1 = Y}; comp(c) = 1 - c; rows 0..n with row 0 = "$". C(0) = 1, C(1) = 1 + #0.
O(c, i) = number of c in BWT[0..i] (O(c, -1) = 0). Let [k, l, s] be the bi-interval of W.

```
Backward extension W -> aW (a in {0,1}):
  s1 = O(1, k+s-1) - O(1, k-1)                 # 2 rank queries, nothing else
  s0 = O(0, k+s-1) - O(0, k-1)                 # O(0,i) = (i+1) - O(1,i) - [row_of_$ <= i]
  s$ = s - s0 - s1                             # 1 iff W is a prefix of T (BWT char of that row is $), else 0
  k_a = C(a) + O(a, k-1)                       # as in any FM-index
  l_1 = l + s$                                 # rows of rc(W) are ordered by the char after rc(W): $ < R < Y,
  l_0 = l + s$ + s1                            #   and rc(aW) = rc(W)·comp(a)
  result [k_a, l_a, s_a]
Forward extension W -> Wa:
  [l', k', s'] = Backward([l, k, s], comp(a));  result [k', l', s']
```

* One extension, in either direction, costs **two rank queries**: rank1 at k-1 and at k+s-1. That is the same as
  a plain unidirectional backward step, so in a binary FMD-index bidirectionality is free. For comparison, bwa's
  DNA `bwt_2occ4` reads 4 counts at the same two positions, so that is also two cache-line touches. Both
  children of a node come from the same two ranks, so a node expansion is one *extension call*, whatever its
  fan-out (2 in RY, 4 in DNA).
* If k-1 and k+s-1 fall in the same rank block (98 % of the intervals with s ≤ 64 on hg38, section 3.1), the
  extension costs **one cache miss**.
* Verified: `work/fast_search/tests/check_binary_fmd.py` brute-forces the recurrences against sorted suffixes of
  200 random binary texts (every W up to length 5, both directions): 0 mismatches. `fmlab` (section 9) runs the
  FMD extension on the bwa-format RY index. Against brute-force scans of rCRS it reproduces exactly the Hamming hit
  sets (0/300 reads differ, every scheme, both alphabets) and the best edit distance (0/200 differ).

The RY FMD gives both strands from one search. W's interval covers forward-strand hits and rc(W)'s interval
covers reverse-strand hits. As in bwa aln, the read is searched once, not twice.

---------------------------------------------------------------------------------------------------------------

## 2. Search schemes vs backtracking

### 2.1 What was compared

* **bwa-like backtracking (`naiveD`).** One search over the whole read in one direction, with all k errors allowed
  from the first character. It is pruned by bwa's D-array (Li & Durbin 2009, `bwt_cal_width`): D[j] is the number of
  pieces in a greedy exact-match split of the unsearched part, and a branch dies when errors + D > k. `naive` is the
  same without D. This is the search tree that bwa aln and BreWeRY's current engine (DESIGN §4) walk. They walk it
  best-first by score, but the set of nodes is the same when the search runs to the full budget.
* **Search schemes** (Kucherov, Salikhov & Tsur 2016). The read is cut into p parts. A search (π, L, U) matches the
  parts in the order π, which must grow a contiguous block, and keeps the cumulative error count after the i-th part
  within [L[i], U[i]]. A scheme is lossless if every distribution of ≤ k errors over the parts is covered by one of its
  searches. fmlab runs the searches on the RY (or DNA) FMD-index of section 1.3:
  * Hamming: one DFS per search.
  * Edit: one banded DP column per part (Columba-like), with states for bwa's gap-open cap (`-o 2`) and indel-free
    read ends (`-i 5`). A gap that crosses a part boundary does not count a new open. The search therefore
    enumerates a superset of bwa's alignments, and the DNA check applies the exact rule.
* **Schemes tested.**
  * minU (Renders, Depuydt, Rahmann & Fostier 2024): ILP-optimal for k ≤ 7, with k+1 to k+2 parts.
    `scripts/make_minu.py` writes it from the paper's appendix table and checks losslessness by enumerating every
    error distribution.
  * From Columba's repository (`web/dl_columba_schemes`): Kucherov k+1 (k ≤ 4); 01*0 seeds (Vroland et al. 2016),
    k+2 parts; pigeonhole, k+1 parts, first part exact.
  * Parts have equal lengths (no dynamic partitioning).
* **Reads** (`scripts/make_reads.sh`, `bench/sim_adna.py`, fixed lengths):
  * `hum_L*`: chr21 fragments with default double-stranded damage (endogenous). They are searched against all of
    hg38.
  * `bac_L*`: E. coli K-12 fragments without damage (contaminants). Almost none has a hit within k on hg38 (0.02 hits
    per read at 30 bp, 0 at ≥ 50 bp), so the search always runs to the full budget. This is the dominant cost in real
    libraries.
  * `mt_L*` / `mtheavy_L*`: rCRS fragments with default / heavy damage.
* **Text and budget.** hg38 = both strands, 6.18e9 positions. k is bwa's `-n 0.01` budget (3, 3, 4, 5, 6 for 30,
  40, 50, 70, 100 bp).
* **Metric.** Extension calls (section 1.3). Every one costs two rank queries.

### 2.2 Why a binary alphabet changes the picture

An interval shrinks by about σ per character, so on a text of n positions a string stops occurring at depth
≈ log_σ n:

* hg38: **32.5 RY characters** against 16.3 DNA characters.
* rCRS (33,138 positions): 15.0 against 7.5.

A search scheme gains by matching some part exactly or with few errors while the interval shrinks, and spending errors
only once the interval is small. With bwa's k, the parts of a 30-100 bp read are 7-15 characters long. In DNA such a
part is already selective on hg38. In RY none is, so the schemes lose most of their advantage on short reads.

The random-text model (`scripts/scheme_model.py`, `results/scheme_model.md`) puts a number on this. RY at length 2m
costs about what DNA costs at length m with the same k:

* RY, m = 100, k = 6: 5.1e3 extension calls (minU).
* DNA, m = 50, k = 6: 4.8e3.
* DNA, m = 100, k = 6: 213.

bwa's k grows with read length, so an RY search of a 100-bp read is roughly as hard as a DNA search of a 50-bp read
with 6 errors. The D-array weakens the same way. A random read splits into about m / (log_σ n + 1) exact pieces:

* DNA, 100 bp: ≈ 6 pieces ≥ k = 6. Most contaminant branches die at the root: bwa-like DNA backtracking needs 403
  extension calls per 100-bp E. coli read.
* RY, 100 bp: ≈ 3 pieces < k. The same search needs 3.5e5 calls.

### 2.3 Measured search-tree size on hg38

Mean extension calls per read (median in parentheses), exhaustive to k, no locate, 100 reads per set. Edit-mode
backtracking at L ≥ 50 used 30-50 reads. `*` = some reads hit the 2e7-node cap, so the value is a lower bound.
Source: `results/A.tsv`, `python3 -I scripts/tables.py A`.

Hamming distance:

| reads | k | DNA naiveD | DNA minU | RY naiveD | RY kuch k+1 | RY 01*0 | RY pigeon | RY minU | RY naiveD / RY minU | RY minU / DNA minU | RY minU / DNA naiveD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bac_L30 | 3 | 1.7e4 (1.3e4) | 1548 (1237) | 3.2e4 (3.2e4) | 2.5e4 | 2.9e4 | 4.0e4 | 2.1e4 (2.1e4) | 1.5 | 13.8 | 1.3 |
| hum_L30 | 3 | 7.5e4 (7.7e4) | 5371 (2766) | 3.2e4 (3.2e4) | 2.5e4 | 2.9e4 | 4.0e4 | 2.1e4 (2.1e4) | 1.5 | 4.0 | 0.28 |
| bac_L40 | 3 | 3105 (2827) | 263 (246) | 4.7e4 (4.6e4) | 2.1e4 | 2.8e4 | 4.5e4 | 1.9e4 (1.8e4) | 2.5 | 72 | 6.1 |
| hum_L40 | 3 | 6.3e4 (7.0e4) | 5248 (482) | 5.5e4 (5.2e4) | 2.9e4 | 3.7e4 | 5.7e4 | 2.5e4 (2.2e4) | 2.2 | 4.8 | 0.40 |
| bac_L50 | 4 | 7678 (5863) | 588 (554) | 2.53e5 (2.48e5) | 4.4e4 | 1.15e5 | 2.47e5 | 4.0e4 (3.7e4) | 6.3 | 68 | 5.2 |
| hum_L50 | 4 | 5.09e5 (5.65e5) | 2.2e4 (1216) | 3.51e5 (3.22e5) | 9.2e4 | 1.79e5 | 3.35e5 | 7.3e4 (5.2e4) | 4.8 | 3.3 | 0.14 |
| bac_L70 | 5 | 4265 (3827) | 249 (244) | 3.01e5 (2.89e5) | - | 1.93e5 | 6.37e5 | 1.6e4 (1.5e4) | 18.5 | 65 | 3.8 |
| hum_L70 | 5 | 2.39e6 (2.99e6) | 1.9e4 (574) | 1.62e6 (1.61e6) | - | 4.17e5 | 9.54e5 | 1.08e5 (2.1e4) | 15.0 | 5.8 | 0.05 |
| bac_L100 | 6 | 403 (296) | 161 (153) | 3.46e5 (3.12e5) | - | 5.3e4 | 8.1e5 | 4077 (3973) | 85 | 25 | 10.1 |
| hum_L100 | 6 | 5.43e6* (4.71e6) | 9818 (540) | 6.35e6* (6.57e6) | - | 4.31e5 | 1.52e6 | 1.26e5 (6064) | 50* | 12.8 | 0.02* |

Edit distance (bwa model: `-o 2`, no indel within 5 bp of either end):

| reads | k | DNA naiveD | DNA minU | RY naiveD | RY kuch k+1 | RY 01*0 | RY pigeon | RY minU | RY naiveD / RY minU | RY minU / DNA minU | RY minU / DNA naiveD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bac_L30 | 3 | 5.0e4 (3.5e4) | 3503 (2422) | 1.76e5 (1.76e5) | 1.99e5 | 2.28e5 | 3.19e5 | 1.74e5 (1.74e5) | 1.0 | 50 | 3.5 |
| hum_L30 | 3 | 2.3e5 (2.3e5) | 1.3e4 (6488) | 1.65e5 (1.67e5) | 1.89e5 | 2.16e5 | 3.02e5 | 1.64e5 (1.64e5) | 1.0 | 12.6 | 0.71 |
| bac_L40 | 3 | 7514 (6494) | 407 (378) | 2.67e5 (2.66e5) | 1.45e5 | 1.96e5 | 3.25e5 | 1.32e5 (1.28e5) | 2.0 | 324 | 17.6 |
| hum_L40 | 3 | 1.74e5 (2.2e5) | 7805 (843) | 2.72e5 (2.63e5) | 1.73e5 | 2.24e5 | 3.59e5 | 1.55e5 (1.44e5) | 1.8 | 19.8 | 0.89 |
| bac_L50 | 4 | 2.0e4 (1.3e4) | 1132 (1006) | 2.06e6 (2.07e6) | 3.79e5 | 1.26e6 | - | 3.66e5 (3.46e5) | 5.6 | 323 | 18.4 |
| hum_L50 | 4 | 1.5e6* (1.97e6) | 4.5e4 (2676) | 2.37e6* (2.37e6) | 6.37e5 | 1.57e6 | 3.29e6 | 5.39e5 (4.22e5) | 4.4* | 12.0 | 0.36* |
| bac_L70 | 5 | 1.1e4 (9316) | 332 (322) | 2.49e6 (2.47e6) | - | 2.61e6 | 3.56e6* | 1.02e5 (9.5e4) | 24.5 | 306 | 9.6 |
| hum_L70 | 5 | 1.72e6* (2.02e6) | 5.2e4 (1761) | 3.12e6* (3.09e6) | - | 4.04e6* | 3.61e6* | 6.99e5 (1.41e5) | 4.5* | 13.5 | 0.41* |
| bac_L100 | 6 | 604 (341) | 171 (160) | 2.61e6* (2.56e6) | - | 4.29e5 | 3.96e6* | 1.4e4 (1.3e4) | ≥ 190 | 80 | 22.8 |
| hum_L100 | 6 | 2.12e6* (2.11e6) | 2.3e4 (3368) | 3.17e6* (3.13e6) | - | 3.62e6* | 3.98e6* | 1.34e6* (2.3e4) | - | - | - |

Findings:

1. **minU is the best scheme in RY in every row**, for both distances.
   * Kucherov k+1 (k ≤ 4 only) is 1.0-1.3x behind.
   * 01*0 is 1.3-31x behind.
   * Pigeonhole is 1.8-290x behind.

   Kianfar's and the other Columba schemes were not run. The literature has them at or behind minU for k ≥ 3
   (Depuydt et al. 2025, Tables 1-2).
2. **The gain over bwa-like RY backtracking grows with read length.**
   * Hamming: 1.5x at 30 bp, 2.2-2.5x at 40, 4.8-6.3x at 50, 15-18.5x at 70, 50-85x at 100.
   * Edit: 1.0x at 30 bp, 1.8-2.0x at 40, 4.4-5.6x at 50, 24.5x at 70 (bac), ≥ 190x at 100 (bac).

   At 30 bp RY no scheme helps much, because the 2.6e4 final candidates (section 4.2) must be enumerated anyway.
3. **The alphabet penalty at equal algorithm** (RY minU / DNA minU), for contaminants:
   * Hamming: 14x at 30 bp, 65-72x at 40-70 bp, 25x at 100 bp.
   * Edit: 50-320x.

   For endogenous reads the penalty is smaller (Hamming 3-13x, edit 12-20x), because both alphabets also enumerate
   the true locus and its repeats.
4. **Against the search bwa actually does** (DNA naiveD), RY minU is:
   * cheaper for endogenous reads in exhaustive mode (0.02-0.4x Hamming, 0.4-0.9x edit);
   * 1.3-10x more expensive for contaminants with Hamming distance, and 3.5-23x with edit distance.

   Contaminants dominate real libraries, so this last row is the one that decides speed (section 6.3).

### 2.4 Random-text model vs measurement

`scripts/scheme_model.py` counts the expected extension calls of a scheme on a uniform random text of 6.18e9 positions
(both strands). A string at depth l occurs with probability 1 - exp(-n/σ^l). The model has no D-array and no
repeats, so it predicts the contaminant reads. Mean extension calls per read:

| m, k | model RY minU | measured RY minU (bac) | model DNA minU | measured DNA minU (bac) | model RY naive / minU | measured RY naiveD / minU |
|---|---:|---:|---:|---:|---:|---:|
| 30, 3 | 2.13e4 | 2.1e4 | 1.70e3 | 1548 | 1.5 | 1.5 |
| 40, 3 | 2.25e4 | 1.9e4 | 342 | 263 | 2.4 | 2.5 |
| 50, 4 | 4.87e4 | 4.0e4 | 799 | 588 | 6.9 | 6.3 |
| 70, 5 | 2.09e4 | 1.6e4 | 337 | 249 | 82 | 18.5 |
| 100, 6 | 5.11e3 | 4077 | 213 | 161 | 1448 | 85 |

The model matches the minU counts within 36 %, always slightly high, and gets the alphabet penalty right. The
naive/minU ratio diverges at L ≥ 70 because the measured baseline has the D-array and the model's naive does not.

The model also gives the k sweep that was not measured (experiment B in `scripts/expB.sh` was not run). At m = 50,
RY minU costs:

| k | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|
| RY minU, m = 50 | 8.0e3 | 4.9e4 | 3.1e5 | 9.9e5 |

That is 3-6x per extra error, against 179, 799, 1010 and 4840 in DNA. A larger `-n` (more errors) is much more
expensive in RY than in DNA.

### 2.5 Edit distance is disproportionately expensive in RY

With minU, the edit tree / Hamming tree ratio is:

* DNA: 2.3x at 30 bp, 1.9x at 50 bp, 1.06x at 100 bp (bac).
* RY: 8.2x at 30 bp, 9.2x at 50 bp, 6.3x at 70 bp, 3.4x at 100 bp.
* RY with strata, endogenous reads (experiment ES against S, the same 30 reads): 5.6x at 30 bp, 3.7x at 50, 3.5x at
  70, 2.0x at 100. The verified positions grow less: 3.1x, 2.2x, 1.1x and 1.07x.

Two causes:

1. **Indels are cheap to hide in a binary string.** After an indel the read is compared with a shifted text, and a
   random binary text matches it half the time instead of a quarter of the time. Off-diagonal paths therefore survive
   about twice as long per character.
2. **fmlab's edit search lacks Columba's redundancy elimination.** Columba removes equivalent alignments, for example
   an insertion next to a deletion, or edits at part boundaries (Renders et al. 2021, 2025). For 151-bp human reads
   with k = 4, Columba reports 3821 (edit) vs 3506 (Hamming) nodes for minU, a ratio of 1.09 (Depuydt et al. 2025,
   Tables 1-2).

The fmlab edit counts are therefore upper bounds for a well-built edit search, in both alphabets. How much
redundancy elimination recovers in RY is **UNVERIFIED**. It is the largest open lever for contaminants (section 6.3).

### 2.6 Strata: stop at best + 1

bwa reports only the window `diffs ≤ min(k, d*+1)` (DESIGN §4), so a search can stop once a stratum beyond best + 1
is reached:

* fmlab `--strata` runs k' = 0, 1, … and stops once k' ≥ min(k, best DNA distance + 1). This is the diff-count
  version of DESIGN §4's score rule.
* The score rule in strata form: after stratum k', every unexplored alignment has RY score ≥ (k'+1)·s_mm, because
  gap penalties are ≥ s_mm. So the search can stop once (k'+1)·s_mm > s* + s_mm.
* fmlab restarts every stratum from scratch, so the extension and located counts below are upper bounds. A
  production engine would raise each search's L bounds so that stratum k' only enumerates alignments with exactly k'
  errors. Distinct verified positions are exact.

Hamming, hg38, 50 reads per set, mean extension calls / distinct verified positions per read (`results/S.tsv` and
per-read files):

| reads | DNA naiveD s0 | DNA naiveD s1 | RY naiveD s0 | RY naiveD s1 | RY minU s0 | RY minU s1 | verified DNA s1 | verified RY s1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| hum_L30 | 7.5e4 | 3594 | 3.2e4 | 4247 | 2.1e4 | 2679 | 261 | 4400 |
| hum_L50 | 5.26e5 | 1.21e4 | 3.61e5 | 3.97e4 | 8.1e4 | 1.60e4 | 242 | 2.82e4 |
| mt_L50 | 3.45e5 | 3479 | 3.04e5 | 2.57e4 | 4.4e4 | 4081 | 1.7 | 10 |
| hum_L70 | 2.04e6 | 1.27e4 | 1.64e6 | 1.46e5 | 1.27e5 | 6847 | 38 | 1.03e4 |
| hum_L100 | 5.36e6* | 1.36e5 | 6.49e6* | 1.65e5 | 2.09e5 | 9495 | 4.2 | 488 |

* **Strata are essential for endogenous reads.** They cut RY minU work 5-22x and verified positions 2-27x.
* **With strata, RY minU costs about what bwa-like DNA backtracking does**: 0.75x at 30 bp, 1.3x at 50 bp, 0.54x at
  70 bp, 0.07x at 100 bp. RY naiveD, close to BreWeRY's current engine, is 1.2-12x above it. For endogenous reads the
  RY cost lies in verification (last two columns: 6-270x more positions to check than DNA), not in the tree.
* **Strata do nothing for contaminants.** There is no best hit, so the search runs to k (bac rows of section 2.3).
* **The number of strata depends on how damage is scored** (`scripts/strata_needed.py`, `results/strata_needed.txt`).
  Simulated indel-free reads need k' = min(k, d+1):
  * If damage counts as a mismatch (`--bwa-compat`): 1.5-2.0 strata on average with default damage, 2.1-2.9 with
    heavy damage.
  * With damage-aware scoring (only transversions and non-damage transitions count): 1.07-1.26 for every damage
    level. 77-93 % of reads stop after stratum 1.

  In RY the exhaustive tree does not depend on damage at all: `mt` and `mtheavy` give identical RY counts in
  `results/C.tsv`, because deamination is a transition. Only the stopping point moves.

### 2.7 Validation

`scripts/expV.sh` and `scripts/expV2.sh` check fmlab against brute force on rCRS (2 × 16,569 positions):

* Hamming: the full hit set must equal a scan of the whole text. In strata mode, every hit with d ≤ min(k, best+1)
  must be found.
* Edit: the best constrained edit distance must equal a semi-global DP over the whole text.

Result: **0 mismatches** in 164 configurations / 36,800 read checks (V) and in 30 configurations / 9,000 read checks
of hi-plane filtering combined with strata (V2). The configurations cover every scheme, both alphabets, both
distances, strata and the hi-plane and in-text options.

---------------------------------------------------------------------------------------------------------------

## 3. Rank structures for a binary alphabet

### 3.1 Cost model

An extension needs rank1 at k-1 and at k+s-1 (section 1.3). Inside a cache line, the work is a masked popcount of at
most 7 words, which takes 8-15 ns even in L1 (section 3.2). Fetching the line from DRAM takes 100+ ns. So on a
human-size index the cost of an extension is the number of distinct cache lines it touches times the memory latency,
unless many independent queries are in flight at once.

Most extensions touch one line. Deep in the search tree, intervals are small (an RY 25-mer has ≈ 180 rows on hg38),
and in RY minU 94-99.9 % of extension calls are at depth ≥ 20 (`ext_lt20` in `results/Q2.tsv`). Measured on hg38, both
ranks of an extension fall in the same 448-bit line for 98 % of intervals with s ≤ 64 and 72-73 % with s ≤ 4096.

### 3.2 Layouts measured on the hg38 RY BWT

`src/rankbench.cpp` extracts the RY bit of every row of `hg38_ry.fa.bwt` (6.18e9 rows) and stores it in four layouts.
ns per operation, single thread, idle machine (`results/rankbench_hg38_idle.txt`; the loaded run in
`rankbench_hg38.txt` has the same ordering with 1.1-2.5x larger numbers). No transparent huge pages on this VM.

| layout | size | chain LF | batch 4 | batch 8 | batch 16 | batch 32 | random rank | pair, s ≤ 2^6 | pair, s ≤ 2^12 | same line 2^6 / 2^12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| L64: u64 absolute count + 448 bits per 64-B line (DESIGN §3) | 882 MB | 202 | 55 | 38 | 39 | 42 | 127 | 166 | 159 | 0.98 / 0.72 |
| L32: u32 count relative to a 2^32-row superblock + 480 bits | 824 MB | 254 | 61 | 40 | 36 | 34 | 124 | 165 | 138 | 0.98 / 0.73 |
| R9: plain bits + rank9-style counts (Vigna 2008) in a separate array (2 lines per rank) | 965 MB | 233 | 82 | 73 | 76 | 78 | 109 | 164 | 163 | 0.85 / 0.50 |
| L32H: L32 with two planes (RY bit + hi bit), 240 rows per line | 1647 MB | 263 | 62 | 45 | 43 | 49 | 147 | 142 | 145 | 0.96 / 0.65 |
| bwa 0.7.17 DNA `.bwt` (occ every 128 bases, 2 bits per base) | 3088 MB | 338 | - | - | - | - | 165 | - | - | - |

* **chain LF** is the dependent walk of a locate (i = LF(i)).
* **batch B** runs B independent walks round-robin, with a software prefetch of each walk's next line.
* **pair** is one extension: ranks at k-1 and k+s-1, with s drawn from 1..2^j.

Findings:

* **L64 is the right default.**
  * One line per rank. 1.7x faster than bwa's DNA occ for dependent LF (202 vs 338 ns) and 1.3x for random rank, from
    a 3.5x smaller structure.
  * L32 saves 7 % of memory and is not faster for single queries. It is 10-20 % faster in large batches, which is not
    worth a second layout.
* **Batching is the big constant factor.** 16 independent walks with prefetch cost **39 ns per step instead of 202**
  (5.2x). The bottleneck is memory latency, not bandwidth: 64 B per 39 ns is 1.6 GB/s per thread.
  * This needs an engine that keeps 16-32 independent rank queries in flight: several reads, or several branches of
    one read, in one thread.
  * Locate walks batch trivially. Search nodes need a state machine or coroutine per read (BWA-MEM2 and the GPU
    FM-index work do the same: Vasimuddin et al. 2019; Chacón et al. 2015).
* **Two-line layouts lose when batched.** R9 matches L64 for a lone random rank but is 2x slower in batches (73-78
  ns), because it needs twice as many lines in flight.
* **Interleaving the hi-plane costs 10-30 % on RY rank** (L32H vs L64: 263 vs 202 ns chained, 43 vs 39 ns at batch
  16). In return the DNA hi bit comes in the same line for row filtering (section 4.4). Keep the hi-plane separate
  unless row filtering turns out to dominate.
* **SIMD popcount does not matter at DRAM latency.** A masked prefix popcount of ≤ 448 bits already in L1 costs:

  | popcount variant | ns |
  |---|---:|
  | scalar `popcnt` | 14.9 |
  | AVX2 `vpshufb` | 22.5 |
  | AVX-512BW `vpshufb` | 8.5 |

  Cascade Lake has no VPOPCNTDQ. This matters only when the index sits in cache: rCRS, whose RY BWT is 4 KB, where
  the search is compute-bound and branch-free code and SIMD verification pay off.

### 3.3 What does not carry over to a binary alphabet or a single genome

* **Wavelet trees and EPR dictionaries** (Schnattinger et al. 2012; Pockrandt, Ehrhardt & Reinert 2017) make rank
  cheap for σ ≥ 4. For σ = 2 a plain bitvector with counts in the line is already the optimum. Bidirectionality comes
  free from the FMD (section 1.3), so 2BWT-style twin indexes (Lam et al. 2009) are not needed either.
* **Run-length BWTs** (r-index, move structure, b-move: Gagie, Navarro & Prezza 2020; Nishimoto & Tabei 2021;
  Depuydt et al. 2025b) pay off when n/r ≫ 10, as in pangenomes.
  * hg38 RY BWT: r = 2.31e9 runs, n/r = 2.67.
  * hg38 DNA BWT: r = 3.33e9, n/r = 1.85.

  A run-length index of one genome is larger and slower than L64.
* **k-step FM-index** (Chacón et al. 2015). Storing the two preceding RY symbols per row (2 bits/row, 4 counts) does
  two backward steps per rank, which halves the rank queries on exact stretches. It doubles the BWT to DNA size and
  helps only the exact parts of a search. Speed-up **UNVERIFIED**; low priority.
* **Lookup table for the first q characters** (2^q bi-intervals; q = 20 gives 25 MB). It replaces the first q
  extensions of exact prefixes. But in RY minU only 1-6 % of extension calls (Hamming, contaminants) happen at depth <
  20; for RY naiveD it is 3-19 %. Low priority.

---------------------------------------------------------------------------------------------------------------

## 4. Locate, SA sampling, DNA verification, and the hi-plane

### 4.1 Locate is the expensive step

Every RY candidate row needs its text position (locate) before it can be checked against the DNA `.pac`.

* **Walk length.** bwa samples the SA by row index (`i % 32 == 0`), so the LF walk to a sample is geometric with
  p = 1/32: mean 31 steps, no upper bound. Measured on hg38: 30.2-31.2 LF steps per located row, in both alphabets
  (`LF/located` in `tables.py S`).
* **Per located row:**
  * 31 × 202 ns = **6.3 µs** for a dependent walk on L64. bwa's DNA layout takes 10.5 µs.
  * About **1.2 µs** when 16 walks are interleaved (31 × 39 ns, section 3.2; a projection from rankbench).
  * So one located row costs as much as about 38 unbatched extensions.
* **Sampling density is the locate knob.** Locate dominates every configuration with many candidates, so memory
  given to SA samples turns directly into speed. hg38 (6.18e9 rows), samples packed at 33 bits, step costs from
  section 3.2 (projections, not a measured locate implementation):

  | sampling | samples | memory | mean LF steps | longest walk | µs per located row, unbatched / batched |
  |---|---:|---:|---:|---|---:|
  | rows, s = 32 (bwa; DESIGN §3) | 1.93e8 | 0.80 GB | 31 (measured 30.2-31.2) | unbounded | 6.3 / 1.2 |
  | rows, s = 16 | 3.86e8 | 1.59 GB | 15 | unbounded | 3.0 / 0.59 |
  | rows, s = 8 | 7.72e8 | 3.19 GB | 7 | unbounded | 1.4 / 0.27 |
  | text positions, SA % 32 == 0, marks as a second plane in the rank line | 1.93e8 | 0.80 GB + 0.77 GB | 15.5 | 31 | ≈ 4.1 / 0.7 |

  bwa's own 64-bit `.sa` at s = 32 takes 1.54 GB.
* **Text-position sampling is not worth a second format.** Sampling SA[i] when SA[i] % 32 == 0 bounds the walk at
  31 steps (mean 15.5), but every LF step must then test a "sampled?" mark. The mark needs one bit per row in the line
  the step loads anyway (L32H-style, +0.77 GB and 10-30 % slower rank, section 3.2); a separate mark bitvector
  costs a second cache miss per step. At equal memory, row sampling at s = 16 has the same mean walk (15 steps) with
  bwa's simpler format. DESIGN §3 already makes s configurable; use that, and choose the default by measurement
  (milestone M2 in section 7).

DNA verification itself is cheap. An ungapped check of a 30-100 bp read is an XOR, a class lookup and a popcount over
1-4 packed words (DESIGN §5). A gapped check is a banded DP of width 2k+1, which bit-parallel methods (Myers/Hyyrö)
make sub-µs (**UNVERIFIED** here). Either way it is small next to the 6.3 µs walk that finds the address. The
verification bottleneck is locate, not the comparison.

### 4.2 How many candidates RY produces

For a random read (contaminant), the expected number of RY candidates within Hamming distance k is
n · Σ_{e≤k} C(m, e) / 2^m:

| m, k | expected RY candidates | measured (bac, Hamming, hg38) |
|---|---:|---|
| 30, 3 | 2.6e4 | mean 3.6e4, median 2.1e4 |
| 40, 3 | 60 | not measured |
| 50, 4 | 1.4 | mean 1.0, median 0 |

So **short reads are output-bound in RY**: whatever the search does, a 30-mer yields ~2e4 rows to verify. Edit
distance roughly multiplies this by 5 (E: bac_L30 1.66e5 distinct verified positions per read with the bwa gap
model). At 50 bp random candidates vanish, but **repeats** remain. RY merges diverged repeat copies, because
transitions are invisible.

Distinct verified positions per read (Hamming, minU, 50 reads; s0 = exhaustive, s1 = strata; from the per-read
files of `results/S.tsv`):

| reads | alpha | strata | mean | median | p90 | p99 | max | share of the 5 worst reads | mean of min(x, 5000) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| bac_L30 | DNA | s0 | 0.02 | 0 | 0 | 0 | 1 | - | 0.02 |
| bac_L30 | RY | s0 | 3.64e4 | 2.06e4 | 4.48e4 | 1.25e5 | 5.56e5 | 0.47 | 4973 |
| hum_L30 | DNA | s1 | 261 | 1 | 57 | 2021 | 6423 | 0.98 | 233 |
| hum_L30 | RY | s1 | 4400 | 1077 | 1.98e4 | 2.21e4 | 2.31e4 | 0.49 | 2040 |
| hum_L50 | DNA | s0 | 2241 | 1 | 3156 | 1.02e4 | 6.87e4 | 0.92 | 670 |
| hum_L50 | RY | s0 | 5.94e4 | 33 | 7.03e4 | 8.19e5 | 9.88e5 | 0.91 | 1562 |
| hum_L50 | DNA | s1 | 242 | 1 | 1504 | 2150 | 2728 | 0.82 | 242 |
| hum_L50 | RY | s1 | 2.82e4 | 3 | 4597 | 3.45e5 | 9.88e5 | 0.98 | 925 |
| hum_L70 | RY | s1 | 1.03e4 | 1 | 4660 | 1.28e4 | 4.68e5 | 0.98 | 680 |
| hum_L100 | RY | s1 | 488 | 1 | 270 | 1412 | 1.97e4 | 0.97 | 195 |
| mt_L50 | RY | s1 | 10.2 | 7 | 22 | 27 | 34 | 0.27 | 10.2 |

* **Means are set by a few reads.** For human reads of ≥ 50 bp, the 5 worst of 50 reads carry 91-98 % of all RY
  verifications.
  These are true reads in high-copy repeats, and RY-low-complexity sequences (long purine or pyrimidine runs). For
  example, the E. coli 30-mer `b300000003` has 5.6e5 RY candidates and is still at 5.0e5 after hi-plane filtering.
* **bwa never locates these.** It reports the count of a repeat hit (X0/X1) and locates one occurrence (in `samse`).
  RY cannot know the DNA count of an RY interval without checking rows. DESIGN §5 therefore plans a **per-read
  verification cap** (`--max-verify`: sample and scale above the cap).
  * With a cap of 5000, the mean drops 2-38x (last column).
  * Only bac_L30 and hum_L30 stay in the thousands, because there the bulk is random RY candidates, not a few
    repeats.
  * A sampling cap is not lossless, though: some capped reads hide one or a few DNA hits among 5.6e3-9.9e5 RY
    candidates (section 4.5).

### 4.3 In-text verification (Columba-style) is a net loss here

Columba switches from index search to locate + DNA check once an interval has ≤ 4 rows (Renders et al. 2025).
fmlab `--intext V` does the same. Results on hg38 (`results/H.tsv`, `results/E.tsv`; same reads as the baselines;
the hit sets are identical in every configuration):

| reads, distance | alpha | V | extension calls | located rows | ms/read (E only) |
|---|---|---:|---:|---:|---:|
| bac_L50, Hamming | RY | - / 4 / 64 | 3.9e4 / 1.3e4 / 3248 | 1 / 1.3e4 / 6.2e4 | - |
| bac_L50, Hamming | DNA | - / 4 / 64 | 586 / 319 / 143 | 0 / 308 / 2371 | - |
| hum_L50, Hamming | RY | - / 4 / 64 | 8.1e4 / 2.7e4 / 6751 | 5.9e4 / 8.2e4 / 1.64e5 | - |
| hum_L50, edit | RY | - / 4 / 64 | 6.3e5 / 1.7e5 / 3.0e4 | 2.3e5 / 4.3e5 / 8.0e5 | 1.06e4 / 1.92e4 / 3.58e4 |
| hum_L50, edit | DNA | - / 4 / 64 | 4.2e4 / 8124 / 1316 | 3086 / 1.29e4 / 2.84e4 | 241 / 663 / 1459 |
| bac_L50, edit | DNA | - / 4 / 64 | 1100 / 492 / 174 | 0 / 636 / 3853 | 6.8 / 65 / 282 |

* The switch saves 2-32x in extension calls but multiplies located rows: 1.4x at best, 10^4x for bac_L50 in RY, and
  from zero to hundreds or thousands in DNA.
* At ≈ 38 extensions per located row, the trade loses in every configuration, in DNA too. The E timings (with
  locate) agree.
* In RY the switch fires early: intervals of ≤ 64 rows already exist at depth ≈ 27, where many partial matches are
  alive.
* Columba's trade-off probably differs because of a cheaper locate (**UNVERIFIED**; not examined).
* Do not port in-text verification unless locate becomes ~10x cheaper. The best case of the table (hum_L50, edit,
  DNA, V = 4) breaks even at about 3.5 extensions per located row. Batched locate at s = 8 (0.27 µs against 50 ns
  per batched extension, i.e. 5.5 extensions) still loses in every row.

### 4.4 The hi-plane and row-set extension

**Definition.** hi[i] = high bit of the 2-bit DNA code (A=00, C=01, G=10, T=11) of the BWT character at RY row i.
The RY BWT holds the low bit, so the RY BWT plus the hi-plane give the full DNA base that precedes each suffix,
stored in RY suffix order:

* Size: one bit per row, 772 MB for hg38 (`hg38_ry.fa.hi`).
* Construction: `fmlab hi` walks LF once through the whole text and reads the DNA `.pac` at each position (47 min,
  4.5 GB RSS on hg38, `hg38_ry/hi_build.log`). bwa's `bwt_cal_sa` makes the same walk to sample the SA, so
  `brewery index` can write the hi-plane in that pass at no extra rank cost.
* It is not a DNA index. DNA substrings do not form intervals in RY order, so no DNA backward search is possible.

**Row-set extension** (`src/rowbench.cpp`, `fmlab --hi T`):

* **Mapping.** LF keeps the order of the rows of an interval that carry the same BWT symbol. So a subset of an RY
  interval, held as a bitmask, maps onto a subset of the child interval: `child = pext(mask, sel)`, where sel marks
  the rows whose RY bit equals the extension symbol.
* **Error counters.** Per-row DNA error counters, bit-sliced in 3 planes, are compacted with the same PEXT. One pass
  makes both RY children:
  * match child: err += (hi ≠ read's hi bit). This is the transition the RY path cannot see.
  * mismatch child: err += 1.
  * Rows with err > k die.
* **Damage-aware counting.** The RY bit plus the hi bit give the reference base. So the counters can count ref C →
  read T and ref G → read A apart from the other transitions, which applies DESIGN §5 rule (b) inside the index. fmlab
  counts plain DNA Hamming distance; the damage split is not implemented.
* **Coverage.**
  * Only steps that LF-map the tracked side see the hi bit. fmlab tracks the side used by most of the remaining steps.
    For bwa-like one-direction backtracking that is every step after the switch.
  * Characters consumed while the interval was still > T rows are not checked.
  * So the counters are a lower bound on DNA errors, and the filter never loses a hit. Brute force on rCRS: 0
    mismatches in V and V2. hg38: identical per-read hit counts in exhaustive mode, and identical best distances in
    strata mode, for all 50 reads of every set. The one exception goes the other way: on 2 reads of hum_L100 the
    exhaustive naiveD baseline hit the 2e7-node cap, and the smaller hi-plane tree completed (one read 0 → 1 hit,
    one with best distance 3 → 1).
  * Strata runs report fewer hits, all of them beyond best + 1: the counters kill rows above the current stratum k'
    (which ends at best + 1), whereas plain verification accepts DNA distances up to k. The window does not need
    those hits.
* **Edit distance.** A row would need a per-row DP state instead of one counter. Not implemented.

Cost of one row-set extension (both children, k = 4, interval at a random position of a 2^32-row RY + hi array, so
the DRAM misses are included; `results/rowbench.txt`):

| rows S | ns per extension | ns per row | in cache: ns per extension |
|---:|---:|---:|---:|
| 64 | 328 | 5.1 | 53 |
| 256 | 450 | 1.8 | 315 |
| 1024 | 1529 | 1.5 | 644 |
| 4096 | 2873 | 0.70 | 1694 |
| 16384 | 6743 | 0.41 | 5619 |
| 65536 | 24101 | 0.37 | 22828 |

Filtering a row costs 0.4-5 ns per extension. Locating it costs 6.3 µs. The machine had one fmlab job running
alongside this run.

Effect on hg38 (Hamming, with locate, 50 reads; T = switch to row mode once the interval has ≤ T rows; naiveD rows
from `results/D.tsv`, minU rows from `results/H.tsv`, baselines from `results/S.tsv`; `python3 -I
scripts/table_D.py` prints the full table):

| reads | engine | T | extension calls | verified positions mean (median) | mean of min(x, 5000) | row words |
|---|---|---:|---:|---:|---:|---:|
| bac_L30 | naiveD s0 | - / 1024 / 16384 | 3.2e4 / 2.6e4 / 2.0e4 | 3.6e4 (2.1e4) / 1.6e4 (1370) / 1.2e4 (50) | 4973 / 1979 / 442 | 0 / 5.5e4 / 4.7e5 |
| bac_L30 | minU s0 | - / 1024 / 16384 | 2.1e4 / 1.6e4 / 1.1e4 | 3.6e4 (2.1e4) / 1.6e4 (1268) / 1.2e4 (79) | 4973 / 2076 / 458 | 0 / 3.9e4 / 1.8e5 |
| hum_L30 | naiveD s1 | - / 1024 / 16384 | 4247 / 3663 / 3070 | 4400 (1077) / 1809 (51) / 828 (8.5) | 2040 / 842 / 497 | 0 / 7102 / 6.7e4 |
| bac_L50 | naiveD s0 | - / 1024 / 16384 | 2.5e5 / 1.1e5 / 7.6e4 | 1 / 0 / 0 | 1 / 0 / 0 | 0 / 2.6e5 / 1.2e6 |
| bac_L50 | minU s0 | - / 1024 / 16384 | 3.9e4 / 1.4e4 / 1.0e4 | 1 / 0 / 0 | 1 / 0 / 0 | 0 / 2.1e4 / 5.2e4 |
| hum_L50 | naiveD s1 | - / 1024 / 16384 | 4.0e4 / 1.7e4 / 1.3e4 | 2.8e4 (3) / 2.3e4 (1) / 1.6e4 (1) | 925 / 862 / 670 | 0 / 3.5e4 / 2.2e5 |
| hum_L50 | minU s0 | - / 1024 / 16384 | 8.1e4 / 3.2e4 / 2.5e4 | 5.9e4 (33) / 4.9e4 (2) / 3.6e4 (2) | 1562 / 1414 / 1161 | 0 / 4.7e4 / 1.1e5 |
| mt_L50 | naiveD s1 | - / 1024 / 16384 | 2.6e4 / 1.3e4 / 1.1e4 | 10.2 (7) / 2.4 (2) / 2.2 (2) | 10.2 / 2.4 / 2.2 | 0 / 2.9e4 / 2.1e5 |
| hum_L100 | naiveD s1 | - / 1024 / 16384 | 1.65e5 / 8.4e4 / 6.2e4 | 488 (1) / 305 (1) / 193 (1) | 195 / 149 / 108 | 0 / 1.6e5 / 8.3e5 |
| hum_L100 | minU s0 | - / 1024 / 16384 | 2.1e5 / 6.9e4 / 4.9e4 | 1.3e4 (1) / 6842 (1) / 3602 (1) | 813 / 650 / 523 | 0 / 8.2e4 / 1.1e5 |

What the hi-plane buys:

* **Verification, mostly in the median and the cap.**
  * bac_L30 median verified positions: 2.1e4 → 50, capped mean 4973 → 442 (11x).
  * hum_L30 with strata: median 1077 → 8.5, capped mean 2040 → 497.
  * The uncapped means fall only 1.6-5x, because the RY-low-complexity reads keep their huge intervals above T until
    deep in the search.
* **A smaller tree, which mostly pays for itself.** Extension calls fall 1.2-4.3x. But row words cost 25-330 ns each,
  depending on interval size (rowbench).
  * bac_L50 minU at T = 16384: 1.0e4 × 166 ns + 5.2e4 words × ~50 ns ≈ 4.3 ms, against 6.5 ms without the
    hi-plane.
  * bac_L50 naiveD: 7.6e4 × 166 ns + 1.2e6 × ~50 ns ≈ 75 ms, worse than the 42 ms baseline.
  * Exhaustive naiveD on hum_L100 (not in the table): ≥ 6.5e6 → 2.6e6 / 1.7e6 calls at T = 1024 / 16384, for 5.3e6
    / 2.1e7 row words.

  A cheaper row pass needs the L32H interleaving (one line per 240 rows for both planes) and a row pass that reuses
  the lines the RY rank loads. Projection **UNVERIFIED**.
* **DNA-exact counts for small intervals.** Once all of a read's characters are checked, the surviving rows are
  exactly the DNA hits. The X0/X1 counts then come without locating, as in bwa. That holds only for intervals that
  shrank below T early.

The hi-plane is the only measured in-index remedy for RY's verification burden. It adds DNA content to the index,
which is a decision for the user (section 8.1).

### 4.5 A sampling cap loses reads; a lossless early stop does not

The cap of section 4.2 verifies a uniform sample of 5000 positions when a read has more candidates. That is safe for
a read whose candidates contain many DNA hits: any sample finds some, and MAPQ is 0. It is not safe for a read whose
RY flood hides one or two DNA hits. Such reads occur at every length: RY-low-complexity reads, and repeats whose
copies differ by transitions, where bwa sees a single DNA hit.

Per read, from the per-read files of S, H and D (`python3 -I scripts/cap_risk.py S H D`; Hamming, hg38, 50 reads).
"Reads lost" is the expected number of reads whose sample contains none of their DNA hits, so that they would be
reported unmapped (hypergeometric, from the measured candidate and hit counts of each read):

| reads | engine | reads over 5000 | reads lost (of 50) | verified per read: all / capped / early-stop bound |
|---|---|---:|---:|---|
| bac_L30 | minU s0 | 49 | 0.88 | 3.6e4 / 4973 / 3.6e4 |
| bac_L30 | minU s0, hi T = 16384 | 3 | 0 | 1.2e4 / 458 / 1.2e4 |
| hum_L30 | minU s1 | 11 | 1.77 | 4400 / 2040 / 1748 |
| hum_L30 | naiveD s1, hi T = 16384 | 2 | 0 | 828 / 497 / 18 |
| hum_L50 | minU s1 | 5 | 1.39 | 2.8e4 / 925 / 893 |
| hum_L50 | naiveD s1, hi T = 16384 | 3 | 0.49 | 1.6e4 / 670 / 311 |
| hum_L70 | minU s1 | 5 | 0.47 | 1.0e4 / 680 / 241 |
| hum_L100 | minU s1 | 1 | 0.75 | 488 / 195 / 428 |
| hum_L100 | naiveD s1, hi T = 16384 | 1 | 0.46 | 193 / 108 / 190 |

Only one bac_L30 read has a DNA hit at all, and the cap would lose it with probability 0.88.

* **A uniform 5000 cap would leave 0.9-3.5 % of the endogenous reads that bwa maps unmapped** (strata, no hi-plane:
  1.77, 1.39, 0.47 and 0.75 of 50 reads at 30, 50, 70 and 100 bp). These are reads with few DNA hits inside an RY
  flood: one or two hits among 5.6e3-2.1e4 candidates, or 71 among 9.9e5. A read with one DNA hit is one that bwa
  maps uniquely, so the cap breaks requirement 1 of DESIGN §1. The hi-plane reduces the loss to 0-0.5 reads of 50
  but does not remove it. Edit distance makes it worse: with strata, 14 of 30 endogenous 30-mers exceed the cap
  (experiment ES), against 11 of 50 with Hamming distance.
* **Lossless early stop.** Verify a read's candidates stratum by stratum, in random order within a stratum. An
  unverified row of stratum k' has RY distance ≥ k', hence DNA distance ≥ k'. Stop once two verified hits reach the
  smallest such bound among the unverified rows. Then c1 ≥ 2 and MAPQ is 0 whatever the remaining rows hold: they
  can only tie or be worse, which changes the X0/X1 estimates (scaled, as DESIGN §5 plans) but not the mapping or
  the MAPQ. Otherwise verify every row.
  * The last column bounds its cost from below: it assumes the stop comes after the expected 2(N+1)/(h+1) draws for
    a read with N candidates and h ≥ 2 hits, and that every row is verified when h ≤ 1. For endogenous reads with
    strata this bound is close to the capped cost (1748 vs 2040, 893 vs 925, 241 vs 680, 428 vs 195 positions per
    read). The floods with many hits stop early, and the floods with one hit are exactly what the cap would lose.
  * In damage-aware mode the bound is the RY score. A hit's score also contains damage and non-damage transitions,
    which RY cannot see, so the stop fires less often than the bound assumes. The hi-plane counters give per-row
    transition counts and a tight bound again (**UNVERIFIED**: not implemented in fmlab).
* **Reads without a DNA hit never reach the bound.** Contaminant 30-mers need all 3.6e4 verifications (1.2e4 with
  the hi-plane) under any lossless rule. Only cheaper locates (sampling density and batching, section 4.1) or a
  lossy cap for those reads (section 8.2) reduce that cost.

---------------------------------------------------------------------------------------------------------------

## 5. Prior attempts to speed up `bwa aln`-style search

Exhaustive or near-exhaustive k-difference search in a BWT index. Details come from the cited papers or READMEs and
were not re-measured, except where section numbers point to measurements in this note.

| work | idea | what it gained | relevance for BreWeRY |
|---|---|---|---|
| bwa aln (Li & Durbin 2009) | Backtracking with a D-array lower bound; best-first by score; stop after best + 1 (top2); seed region `-l/-k`; `gap_shadow`; `max_entries`. | The seed limits differences in the first `-l` bases. For Illumina reads it is the main speed device. | aDNA runs disable the seed (`-l 1024` or `16500`; Schubert et al. 2012) because damage sits at the read ends, which removes bwa's main shortcut. BreWeRY ports the rest (DESIGN §4). The D-array is weak in RY (section 2.2). |
| Bowtie 1 (Langmead et al. 2009) | Forward index plus "mirror" index of the reversed text: a mismatch is placed in whichever half is searched second. | Fast 1-2 mismatch search. Not exhaustive by default. | Two indexes doing what the FMD does with one (section 1). |
| 2BWT / SOAP2 (Lam et al. 2009; Li et al. 2009) | Bidirectional BWT; the read is split so that one part is exact (pigeonhole) for ≤ 2 mismatches. | First bidirectional mapper. | The first search scheme in practice. In RY, pigeonhole is the worst scheme tested (section 2.3). |
| BarraCUDA (Klus et al. 2012) | bwa aln's search on a GPU, same algorithm. | About 10x the throughput of one CPU core (reported). | Hardware, not algorithm. Batching on the CPU (section 3.2) attacks the same latency problem. |
| GEM (Marco-Sola et al. 2012) | Exhaustive filtration: region-based seeds, then candidate verification, results by strata. | Several times faster than contemporaries at equal sensitivity (reported). | Strata and verification-centred design. In RY, verification is the bottleneck (section 4). |
| Masai, Yara (Siragusa, Weese & Reinert 2013) | Approximate seeds; "multiple backtracking", which walks a radix tree of all seeds against the index at once so shared prefixes are searched once. | Faster than per-read backtracking (reported; magnitude not checked here). | Sharing work across reads is another form of batching. Duplicate reads are the extreme case (section 7, item 7). |
| Chacón et al. 2015 | GPU FM-index: interleaved counts and BWT in one line; k-step index (several symbols per rank). | 3-5x over NVIDIA's NVBIO FM-index (reported). | Same layout idea as L64. k-step is an option for RY (section 3.3). |
| Search schemes (Kucherov, Salikhov & Tsur 2016) | Formalism (π, L, U) and the probabilistic cost model; Kucherov k+1 / k+2 schemes. | 101-bp, 2 errors: 35x faster than backtracking with the optimal schemes of Kianfar et al. 2018 (reported). | The framework used in section 2. |
| Optimal schemes (Kianfar et al. 2018; Renders et al. 2024) | MIP / ILP-optimal schemes; minU for k ≤ 7. | minU: smallest search space for every k ≤ 7 on 151-bp human reads (Depuydt et al. 2025, Tables 1-4). | minU is also the best scheme in RY (section 2.3). |
| Columba (Renders, Marchal & Fostier 2021; Renders et al. 2025) | minU plus dynamic partitioning (4-23 % smaller search space), dynamic scheme selection, edit-distance redundancy elimination, bit-parallel in-text verification below 4 candidates. | Lossless and faster than Yara, bwa aln `-N` and Bowtie `-a` on human; competitive with lossy mappers up to 6 % error (reported). | Edit redundancy elimination and dynamic partitioning carry over. In-text verification does not, with bwa's SA sampling (section 4.3). |
| SAHARA schemes (Gottlieb & Reinert 2025) | Suffix filter, 01*0 and pigeonhole expressed as schemes; a construction heuristic for any k; "weighted node count" as a better cost model than node count. | Heuristic on par with optimal schemes; better node count than any known scheme for k ≥ 4 (reported). | A cost model that weights nodes by depth suits RY, where work is deep (section 3.1). |
| b-move (Depuydt et al. 2025b) | Bidirectional move structure in run-length compressed space. | Pangenome-scale lossless search in laptop RAM (reported). | Not for one genome: RY BWT n/r = 2.67 (section 3.3). |
| BWA-MEM2 (Vasimuddin et al. 2019) | Same output as BWA-MEM; cache-friendly occ layout, software prefetch, batching, SIMD. | 2.4-3.5x end-to-end on Skylake (reported). | The constant-factor recipe of section 3.2 applied to a production mapper. |
| mapAD (MPI-EVA, github.com/mpieva/mapAD) | aDNA damage-aware mapper. Pure backtracking on a bidirectional FMD-index (rust-bio), no seeding, damage model from ANFO/r-candy (Green et al. 2010). | No speed benchmarks published (README). | The closest relative: DNA FMD and damage-aware scoring inside the search. BreWeRY moves the damage out of the search (RY) and into verification. |
| SAFARI (the user's; `safari_and_conventions.md`) | RYmer minimizers as seeds in vg giraffe, then a damage-aware filter. | Seed-and-extend, lossy. | Same RY idea for seeding. BreWeRY uses it for an exhaustive search instead. |

What these have in common:

* Every large speed-up of exhaustive k-difference search came from three things: **bidirectional search schemes**,
  **cheaper handling of small intervals** (in-text verification, strata), and **memory-latency engineering**
  (layout, batching, prefetch, k-step, GPUs).
* None of these works deals with the binary alphabet's loss of specificity (sections 2.2, 4.2). That problem is
  specific to BreWeRY and SAFARI.
* The aDNA community's own speed lever was bwa's seed (`-l`), which it gave up for sensitivity (Schubert et al. 2012;
  Oliva et al. 2021). bwa aln with `-l 16500` remains the reference configuration that BreWeRY must contain.

---------------------------------------------------------------------------------------------------------------

## 6. Quantitative comparison: DNA vs RY, backtracking vs search schemes

### 6.1 rCRS (the development reference)

Mean extension calls per read, edit distance (bwa model), 300 reads per set, exhaustive (s0) / strata (s1).
`results/C.tsv`, `python3 -I scripts/summ.py C`. The last column is bwa aln's CPU time per read (`bwa_rcrs/*.log`,
1000 reads, index load included).

| reads | k | DNA naiveD (≈ bwa) s0 / s1 | RY naiveD (≈ BreWeRY now) s0 / s1 | RY minU s0 / s1 | bwa aln µs/read |
|---|---:|---:|---:|---:|---:|
| mt_L30 | 3 | 3490 / 439 | 6920 / 1590 | 917 / 317 | 18 |
| mtheavy_L30 | 3 | 2370 / 595 | 6920 / 3910 | 917 / 653 | 22 |
| mt_L50 | 4 | 1.13e4 / 586 | 2.19e4 / 2750 | 821 / 325 | 27 |
| mtheavy_L50 | 4 | 7270 / 1050 | 2.19e4 / 9310 | 821 / 635 | 48 |
| mt_L70 | 5 | 2.86e4 / 628 | 5.47e4 / 3760 | 1520 / 457 | 44 |
| mtheavy_L70 | 5 | 1.64e4 / 1300 | 5.47e4 / 1.92e4 | 1520 / 1060 | 111 |
| bac_L30 | 3 | 57 / 57 | 3270 / 3720 | 804 / 1090 | 7 |
| bac_L50 | 4 | 50 / 50 | 2200 / 2460 | 345 / 561 | 5 |
| bac_L70 | 5 | 70 / 70 | 1600 / 1760 | 200 / 475 | 6 |

* **Everything is microseconds.** The RY BWT of rCRS is 4 KB and sits in L1, so the search is compute-bound. bwa
  needs 5-111 µs per read. Speed on rCRS shows correctness and relative tree sizes, not the speed that matters for
  hg38-scale references.
* **BreWeRY's current engine walks a 3.6-15x larger tree than bwa** for endogenous reads with strata. It is 25-66x
  larger for contaminants, which DNA's D-array rejects after about m extension calls (the cost of computing D).
* **RY minU with strata walks 0.55-1.1x bwa's tree for endogenous reads.** It is still 7-19x bwa's for contaminants.
* **Heavy damage does not change the RY exhaustive tree**, only the strata. With damage-aware scoring (section 2.6),
  the mtheavy strata would shrink toward the mt ones. bwa's cost grows 1.2-2.5x with heavy damage (last column).

### 6.2 hg38: measured search times

Single thread, quiet machine, no locate (`results/Q2.tsv`). fmlab is an unbatched lab tool on bwa's `.bwt` layout,
with DFS and bookkeeping overhead.

* Hamming search: **340-1000 ns per extension call** (mostly 350-700) at ≥ 1e4 calls per read, about 2-6x the L64
  pair-rank cost of section 3.2.
* Edit search: more, because its DP column is not banded.

bwa aln is timed on the same reads, search step only, on an idle machine (`bwa_hg38_idle/timing.txt`, 1000 reads per
set).

| reads | bwa aln (gapped, strata) | fmlab DNA naiveD edit | fmlab RY minU Hamming | fmlab RY minU edit | bwa ns per DNA naiveD edit node |
|---|---:|---:|---:|---:|---:|
| bac_L30 | 11.8 ms | 141 ms | 15.0 ms | 154 ms | 234 |
| bac_L40 | 2.36 ms | - | - | - | 314 |
| bac_L50 | 6.0 ms | 87.6 ms | 17.2 ms | 278 ms | 302 |
| bac_L70 | 3.05 ms | - | - | - | 288 |
| bac_L100 | 0.23 ms | 7.0 ms | 5.2 ms | 20.6 ms | 381 |
| hum_L30 | 1.17 ms | - | - | - | - |
| hum_L50 | 1.06 ms | 7.8 s (exhaustive) | 31.2 ms (exhaustive) | 464 ms (exhaustive) | - |
| hum_L70 | 2.87 ms | - | - | - | - |
| hum_L100 | 5.98 ms | - | - | - | - |

**Calibration.** For contaminant reads, which have no stopping, bwa's measured time divided by the extension count of
the DNA naiveD edit tree (section 2.3) gives **230-380 ns per node**. That is consistent with one or two DRAM misses
per node plus bwa's priority-queue work. So the DNA naiveD edit tree is a fair proxy for bwa's own search, and the
cost model below reproduces bwa's speed.

### 6.3 Projection: an RY engine against bwa on hg38

**Cost model:**

| item | unbatched | batched |
|---|---:|---:|
| one extension | 166 ns (measured L64 pair rank) | 50 ns (**UNVERIFIED**: one line at the batch-16 rate plus overhead) |
| one located row, SA sampled every s = 32 rows | 6.3 µs (31 × 202 ns) | 1.2 µs (31 × 39 ns) |

DNA comparison, per-read overhead and threads are not modelled. `python3 -I scripts/project.py` prints every number
below.

**Inputs:**

* Extension counts from section 2.3 (exhaustive), 2.6 (strata, Hamming) or experiment ES (strata, edit).
* Verified positions: located rows of `results/E.tsv` (edit, exhaustive) and distinct positions of `results/S.tsv`
  (Hamming) and `results/ES.tsv` (edit, strata). For 40 bp the random-text estimate is used: 60 candidates for
  Hamming, ×5 for edit. At ≥ 70 bp contaminants have no candidates.
* bwa measured on an idle machine.

ms per read, **batched (unbatched)**.

Contaminant reads (`bac`; no hit, so the search runs to k):

| reads | k | bwa aln (measured) | RY naiveD, edit | RY minU, edit | RY minU, edit, cap 5000 | RY minU, Hamming, cap 5000 |
|---|---:|---:|---:|---:|---:|---:|
| bac_L30 | 3 | 11.8 | 218 (1110) | 217 (1110) | 14.7 (60) | 7.1 (35) |
| bac_L40 | 3 | 2.36 | 13.7 (46) | 7.0 (24) | 7.0 (24) | 1.0 (3.5) |
| bac_L50 | 4 | 6.0 | 103 (342) | 18.3 (61) | 18.3 (61) | 2.0 (6.6) |
| bac_L70 | 5 | 3.05 | 125 (413) | 5.1 (17) | 5.1 (17) | 0.81 (2.7) |
| bac_L100 | 6 | 0.23 | ≥ 131 (≥ 434) | 0.69 (2.3) | 0.69 (2.3) | 0.20 (0.68) |

The Hamming column is the floor for an edit search that costs no more than the Hamming search. The cap changes
nothing at ≥ 40 bp, where contaminants have fewer candidates than the cap. At 30 bp it is lossy (section 4.5);
exact verification costs 45 (231) ms with Hamming distance and 217 (1110) ms with edit distance.

Endogenous reads (`hum`; strata). Hamming: 50 reads from S, early-stop bound from section 4.5. Edit: 30 reads of
experiment ES (`≥`: the naiveD tree hit the 5e6-node cap on 1-3 reads).

| reads | k | bwa aln (measured) | Hamming: RY naiveD s1 | RY minU s1 | RY minU s1, cap 5000 (lossy) | RY minU s1, early stop | edit: RY naiveD s1 | RY minU s1 | RY minU s1, cap 5000 (lossy) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| hum_L30 | 3 | 1.17 | 5.5 (28) | 5.5 (28) | 2.6 (13) | 2.2 (11) | 16.9 (86) | 16.9 (86) | 3.8 (18) |
| hum_L50 | 4 | 1.06 | 36 (183) | 35 (179) | 1.9 (8.4) | 1.9 (8.2) | ≥ 122 (≥ 618) | 125 (641) | 5.8 (22) |
| hum_L70 | 5 | 2.87 | 20 (89) | 12.7 (65) | 1.2 (5.4) | 0.63 (2.6) | ≥ 46 (≥ 191) | 24 (119) | 2.4 (9.6) |
| hum_L100 | 6 | 5.98 | 8.9 (31) | 1.1 (4.6) | 0.71 (2.8) | 0.99 (4.3) | 6.5 (22) | 0.35 (1.4) | 0.35 (1.4) |

For endogenous reads, bwa's time divided by fmlab's DNA naiveD edit tree with strata (ES, 8751-4.2e4 calls per
read) is only 37-230 ns per node, below the contaminant calibration of section 6.2. fmlab restarts every stratum
(section 2.6) and bwa's best-first search does not, so the strata extension terms above are upper bounds for an
incremental engine, in both alphabets.

Sensitivity to the SA sampling interval (section 4.1), batched, ms per read:

| case | s = 32 | s = 16 | s = 8 | bwa aln |
|---|---:|---:|---:|---:|
| bac_L30, Hamming, exact verification | 45 | 22 | 11 | 11.8 |
| bac_L30, edit, exact verification | 217 | 110 | 56 | 11.8 |
| hum_L30, Hamming, strata, early stop | 2.2 | 1.2 | 0.61 | 1.17 |
| hum_L50, Hamming, strata, early stop | 1.9 | 1.3 | 1.0 | 1.06 |
| hum_L50, edit, strata, exact verification | 125 | 63 | 32 | 1.06 |
| hum_L50, edit, strata, cap 5000 | 5.8 | 5.3 | 5.0 | 1.06 |

What it says:

1. **A straight RY port of bwa's search (BreWeRY's current engine) without a verification cap is projected 4-1900x
   slower than bwa on hg38. Batching alone leaves it 1.1-570x slower.** The time goes to contaminant trees (2e6
   extension calls at 50-100 bp) and to verifying repeat and short-read candidates. On rCRS the gap is invisible,
   because everything takes microseconds.
2. **Contaminants decide the race, and the edit search decides contaminants.** With minU and batching:
   * Hamming-cost search beats bwa from 40 bp up: 2.4x at 40 bp, 3.0x at 50, 3.8x at 70, 1.2x at 100.
   * fmlab's edit search, 3-9x the Hamming tree, loses 1.7-3x at 40-100 bp.

   Closing that gap with redundancy elimination (section 2.5) is the main algorithmic task.
3. **30-bp contaminants are output-bound in RY.** They carry 3.6e4 (Hamming) to 1.7e5 (edit) RY candidates and no
   DNA hit, so no lossless rule can skip their verification. Exact verification costs 45 ms (Hamming) or 217 ms (edit)
   at s = 32, against bwa's 11.8 ms; s = 8 brings Hamming to bwa's level (11 ms), edit stays at 56 ms. The lossy cap
   (7.1-14.7 ms) gets there only by giving up the superset guarantee for these reads. The hi-plane leaves 1.2e4
   candidates (section 4.5) and costs a row pass of its own (section 4.4).
4. **Endogenous reads need strata, a lossless early stop and batching together.** Without a stop rule, verifying
   repeats costs 13-125 ms per 50-70-bp read (batched). With all three and Hamming distance, RY minU is projected at
   0.17-1.9x bwa's time: it beats bwa at ≥ 70 bp and is 1.8-1.9x behind at 30-50 bp; s = 8 brings 30-50 bp to par
   (0.5-1.0x). Edit distance with strata adds the 2.0-5.6x extension surcharge of section 2.5: 3.8 / 5.8 / 2.4 / 0.35
   ms at 30 / 50 / 70 / 100 bp, with the lossy cap standing in for an early stop: 3.3x and 5.5x behind bwa at 30
   and 50 bp. At 50 bp the
   edit extension term alone (4.7 ms) exceeds bwa's whole time.
5. **Threads do not change the ratios.** bwa aln `-t` and a BreWeRY worker pool both scale with cores. The search is
   latency-bound, and each thread has its own memory-level parallelism. Measured scaling was not possible on this
   shared machine (**UNVERIFIED**).

---------------------------------------------------------------------------------------------------------------

## 7. Recommendation for the BreWeRY search engine

BreWeRY today has a best-first RY port of `bwt_match_gap` with a DNA-verified reporting window (DESIGN §4-5). Its
search tree is RY naiveD. The recommendations below are ordered by value per unit of work. Each is tied to the
measurement that supports it.

1. **Keep the bwa port as the reference engine; do not tune it.** It defines correctness: `--bwa-compat`, the
   superset tests, and an oracle for the new engine on rCRS, where it costs microseconds. On hg38 its tree is up to
   190x larger than minU's (1.0-1.5x at 30 bp, 4.4-6.3x at 50, 50-190x at 100; section 2.3). Batching and capping
   cannot close that (section 6.3, item 1).

2. **Build the index for speed now** (`brewery index`; independent of the search algorithm):
   * L64 rank lines as in DESIGN §3 (confirmed: section 3.2). One extension call returns both children's
     bi-intervals from two ranks (FMD, section 1.3), so backtracking and search schemes share the index.
   * **Row-sampled SA with a configurable interval s**, samples packed at 33 bits (section 4.1). s = 32 matches bwa
     (0.80 GB for hg38, mean walk 31 LF steps); s = 16 (1.59 GB) and s = 8 (3.19 GB) halve and quarter every
     locate. Text-position sampling gains nothing at equal memory. The default is decision 8.4.
   * An optional **hi-plane** file (1 bit/row), written in the same pass as the SA samples. Pending decision 8.1.

3. **Batch locate and verification first, then the search.** Dependent LF walks cost 202 ns per step; 16 interleaved
   walks with prefetch cost 39 ns (section 3.2). A read's candidate rows are independent, so batched locate is simple
   and attacks the cost that dominates short reads and repeats right away (≈ 5x). A batched search, with resumable
   per-read search states and a prefetch before each extension, comes with item 5.

4. **Lossless early stop in verification; a sampling cap only as an explicit option.** A few repeat or
   low-complexity reads carry 91-98 % of the verification work (section 4.2), but a uniform cap is not lossless.
   * A 5000 cap would cut mean verified positions per read 2-38x. It is hit by 49/50 contaminant 30-mers, 11/50
     endogenous 30-mers, 5/50 of 50-70-bp and 1/50 of 100-bp endogenous reads, and it would leave 0.9-3.5 % of the
     endogenous reads that bwa maps unmapped (section 4.5).
   * Instead, verify stratum by stratum in random order, and stop once two hits reach the lower bound of the
     unverified rows (section 4.5). Then MAPQ is 0 and only the X0/X1 estimates depend on the rows left out, as
     for repeats that bwa counts but never locates. The optimistic bound puts its cost at that of the cap for
     endogenous reads (e.g. 893 vs 925 positions per 50-bp read), with no read lost.
   * Reads without any DNA hit get no shortcut: 3.6e4 (Hamming) to 1.7e5 (edit) verifications per contaminant
     30-mer. Whether a lossy `--max-verify` may apply to them is decision 8.2.
   * Calibrate both on gargammel data (DESIGN §11).

5. **Replace RY backtracking by a stratified minU search-scheme engine.**
   * **Strata.** k' = 0, 1, …; stop after stratum k' once (k'+1)·s_mm > s* + s_mm, or at k' = k. This is DESIGN §4's
     score rule in strata form (section 2.6). Verify inside each stratum, so s* tightens early.
   * **Hamming part first** (exact parts, mismatch-only searches), with the minU tables of Renders et al. 2024 for
     k ≤ 7.
     * Gains measured on hg38 against bwa-like RY backtracking: 1.5x at 30 bp, 2.2-2.5x at 40, 4.8-6.3x at 50, 15-18x
       at 70, 50-85x at 100 (exhaustive). With strata, 1.6x at 30 bp, 2.5x at 50, 21x at 70, 17x at 100.
     * On rCRS: 0.55-1.1x of bwa's own tree for endogenous reads.
   * **Edit part.** A per-part banded DP with bwa's constraints (`-o`, `-e`, `-i`, `-d`), counting gap opens
     conservatively at part boundaries, as fmlab does. Add Columba's redundancy elimination: no insertion next to a
     deletion; canonical placement of edits at part boundaries.
     * Target: RY edit tree ≤ 2x the Hamming tree. It is 3.4-9.2x today in fmlab when exhaustive, 2.0-5.6x with
       strata (section 2.5).
     * This is the item that decides whether contaminants beat bwa (section 6.3, item 2).
   * **Validation.** Every hit in the window must equal the bwa port's on rCRS (exhaustive and strata) and a brute-force
     scan (the V/V2 harness).
   * **Later:** Columba's dynamic partitioning, with part sizes from exact-match interval sizes (4-23 % smaller in
     DNA, reported).

6. **Hi-plane row filtering** (if the user accepts it, section 8.1).
   * Switch a node to row mode when its interval has ≤ T rows, with T between 1024 and 16384 (tune).
   * Count non-damage and damage transitions separately, so that DESIGN §5 rule (b) prunes inside the index.
   * Measured (sections 4.4-4.5): median verified positions of 30-mers ÷ 16-420; contaminant 30-mers above 5000
     candidates 49 → 3 of 50; extension calls ÷ 1.2-4.3; endogenous 30-mers lost by a uniform cap 1.77 → 0 of 50.
   * Implementation: PEXT (BMI2; slow, microcoded PEXT on older AMD cores needs a fallback, **UNVERIFIED**), a
     bit-sliced counter, and the interleaved L32H layout if the row pass dominates.
   * Edit distance in row mode needs a per-row DP state. Start with Hamming steps and fall back to locate for gapped
     paths.

7. **Cheap extras.**
   * **Cache results of identical reads within a batch.** The search and the verification depend only on the
     sequence; random tie-breaking aside, the result is the same. aDNA libraries often carry many PCR duplicates
     (gain **UNVERIFIED**, library-dependent).
   * **Thread pool with per-thread batches** (DESIGN §8).
   * **SIMD where data is cache-resident:** the DNA comparison of DESIGN §5, the row-set pass, and everything on rCRS.

**Not recommended** (measured or argued above):

* In-text verification: a net loss with sparse SA sampling (section 4.3).
* Run-length or move-structure indexes, wavelet trees, EPR dictionaries (section 3.3).
* Two-line rank layouts (section 3.2).
* Pigeonhole and 01*0 schemes: 1.3-290x worse than minU (section 2.3).
* First-q lookup tables and k-step BWTs: ≤ 6-19 % of the work, low priority (section 3.3).

**Expected outcome** (section 6.3, projections):

* Items 1-5, with an edit search near Hamming cost and the lossless early stop, put BreWeRY at 0.3-0.9x bwa's time
  for contaminant reads of 40-100 bp and at 0.17-0.22x for endogenous reads of ≥ 70 bp.
* Endogenous reads of 30-50 bp stay 1.8-1.9x behind at s = 32 and reach bwa's time at s = 8 (0.5-1.0x).
* 30-bp contaminants are output-bound: 45 ms (Hamming cost) against bwa's 11.8 ms at s = 32, about equal at s = 8.
  With the present edit search they stay 4.7x behind even at s = 8, and only a lossy cap or a smaller gapped
  candidate set (hi-plane row mode for gaps, not implemented) changes that.
* With fmlab's present edit search, everything that depends on the edit tree is 1.7-5.5x behind bwa (40-100-bp
  contaminants, 30-50-bp endogenous reads). The edit redundancy elimination of item 5 is therefore the gating item.
* None of this matters for rCRS, where everything takes microseconds.

**Milestones with measurable acceptance:**

| milestone | content | acceptance |
|---|---|---|
| M1 | L64 + FMD extension + row-sampled SA with configurable s (+ hi-plane file) | unit tests against naive rank/LF/locate on random RY texts; hg38 chain LF ≤ 250 ns, batch-16 LF ≤ 50 ns (rankbench) |
| M2 | batched locate + lossless early stop (+ optional `--max-verify`) | hg38, S reads: hit sets identical to exhaustive verification; verified positions within 1.5x of the section 4.5 bound; verification time within 1.5x of (s - 1) × 39 ns per verified position |
| M3 | stratified minU, Hamming searches | rCRS: window identical to the bwa port in `--bwa-compat`; hg38: extension counts within ±10 % of fmlab's on the same reads |
| M4 | edit searches with bwa constraints + redundancy elimination | RY edit / Hamming extension ratio ≤ 2 on bac_L50; brute-force edit check on rCRS |
| M5 | batched search engine | ≤ 60 ns per extension call on hg38, single thread |
| M6 | hi-plane row mode (if accepted) | V2-style brute-force equality on rCRS; bac_L30 reads above 5000 candidates ≤ 10 % (fmlab: 6 % at T = 16384) |
| M7 | threads | ≥ 6x on 8 cores, reproducible output order |

---------------------------------------------------------------------------------------------------------------

## 8. Open decisions for the user

### 8.1 The hi-plane: DNA content in the RY index

* **What it is.** One bit per RY row (772 MB for hg38): the high bit of the DNA base that precedes each suffix, in RY
  suffix order, written during the LF walk that samples the SA. It cannot search; it only filters the rows of an RY
  interval (section 4.4).
* **For.** It is the only measured in-index remedy for RY candidate floods (sections 4.4-4.5): median verified
  positions of 30-mers ÷ 16-420, contaminant 30-mers above 5000 candidates 49 → 3 of 50, trees 1.2-4.3x smaller, and
  no hit lost. It is also the place where damage-aware counting (DESIGN §5 rule b) could prune inside the index.
* **Against.**
  * +0.77 GB, about 30 % on top of a 2.45 GB hg38 index at s = 32 (section 8.4).
  * It puts DNA information into the RY index. It is a filter, not a DNA search index, but requirement 3 of DESIGN
    §1 ("everything goes through the RY index") is the user's to interpret.
  * A second code path (row mode) to validate, a PEXT (BMI2) dependence, and no edit distance in row mode yet.
  * With bwa-like backtracking the row pass costs more than it saves (bac_L50: 75 vs 42 ms projected). With minU it
    wins (4.3 vs 6.5 ms).
* **Recommendation.** Allow it as an optional index file, written in M1 together with the SA. Turn row mode on only
  if M6 meets its acceptance test.

### 8.2 The verification cap and the superset guarantee

* A uniform `--max-verify 5000` cap (DESIGN §5) would lose 0.9-3.5 % of the endogenous reads that bwa maps on hg38,
  most of them with a unique bwa hit (section 4.5). The lossless early stop costs about the same on endogenous reads,
  so the cap is not needed for them.
* What remains is reads with no DNA hit and a flood of RY candidates, i.e. contaminant 30-mers: 3.6e4 candidates with
  Hamming distance and 1.7e5 with edit distance. Exact verification costs 45 / 217 ms per read batched at s = 32
  (Hamming / edit), against bwa's 11.8 ms. On hg38, 2 % of contaminant 30-mers have a DNA hit (0.02 hits per read);
  those are the reads a cap could lose.
* **Question.** Must the superset property (DESIGN §1, requirement 1) hold for every read, or may BreWeRY sample above
  a cap when the user asks for it, and flag such reads (MAPQ 0 plus a tag)?
* **Recommendation.** Exact by default, with the early stop only. Offer `--max-verify N` as an explicit option for
  screening runs. The superset test counts capped reads separately.

### 8.3 Short reads on human-size references

* RY 30-mers are output-bound (section 6.3, item 3). With a Hamming-cost search they reach bwa's speed only at
  s = 8. With the present edit search they stay at least 4.7x behind.
* **Question.** What is the shortest read length BreWeRY must be fast for on hg38-size references, and what share of
  a typical library is below 35 bp after the usual length filter? That sets the speed target for the hardest case
  and, with 8.4, the default SA interval.

### 8.4 Memory budget and the SA sampling interval

* hg38 at s = 32: L64 BWT 0.88 GB + SA samples 0.80 GB (33-bit) + `.pac` 0.77 GB = 2.45 GB, plus 0.77 GB for the
  hi-plane. For comparison, bwa aln peaked at 3.0 GB RSS on hg38 (`bwa_hg38_idle/hum_L50.aln.log`), and `samse` also
  loads the 1.5 GB `.sa`.
* s = 16 (+0.8 GB, 3.2 GB in all) halves every locate; s = 8 (+2.4 GB, 4.8 GB in all) quarters it. Locate dominates
  short reads and repeats (section 6.3, sensitivity table).
* **Question.** How much memory may a human-size index take?
* **Recommendation.** Keep s an index-build option (DESIGN §3 has it). Default to s = 16 (3.2 GB, close to bwa
  aln's 3.0 GB). Use s = 8 for short-read screening if memory allows.

### 8.5 Which references the speed work is for

* On rCRS-size references the index sits in cache, and every engine takes microseconds per read (bwa: 5-111 µs per
  read, section 6.1). The algorithmic work of section 7 (items 3-6) pays only on human-size references.
* **Question.** Is hg38-scale mapping, or larger concatenated references, a near-term target?
* **Recommendation.** If the near-term use is mitochondrial capture or single-pathogen screening, stop the speed work
  after item 2 and turn to SIMD verification and threads. If hg38 is the target, items 3-5 are required to get
  within range of bwa.

---------------------------------------------------------------------------------------------------------------

## 9. Reproduce

All code, scripts, logs and results are in `work/fast_search/` (W below; B is the repository root). The lab tools are
standalone research code, not part of the BreWeRY build. Run Python with `-I`.

**Tools** (`W/src`, GPLv3; build each with `g++ -O3 -march=native -std=c++17 -o X X.cpp`):

* `fa2ry in.fa out.fa [seed]`: DNA FASTA to RY FASTA (R → `A`, Y → `T`; N and IUPAC codes → seeded random R/Y).
* `fmlab search ...`: backtracking (`--scheme naive [--dprune]`) or search schemes (`--scheme DIR`), Hamming or edit
  distance (`--edit --gapo 2 --endskip 5`), DNA or RY (`--ry`), strata, hi-plane (`--hi T`), in-text verification
  (`--intext V`), brute-force check (`--brute`). `fmlab hi` builds the hi-plane. It reads bwa 0.7.x index files
  (format re-implemented; no bwa code linked). Usage text in the source.
* `rankbench RY.bwt DNA.bwt`: rank layouts, LF chains, batching, popcount variants, BWT run counts (hg38: 4 min,
  13 GB RSS).
* `rowbench [k]`: cost of one row-set extension (run with k = 4).
* `W/tests/check_binary_fmd.py`: brute-force check of the binary FMD recurrences of section 1.3.

**Indexes:**

* DNA hg38: `B/data/ref/hg38_full/hg38_primary.fa` and its bwa index (also the `.pac` for DNA verification).
* RY hg38 (`bwa index`: 1 h 27 min, 4.5 GB RSS, `hg38_ry/bwa_index.log`; hi-plane: 47 min):

  ```
  W/src/fa2ry B/data/ref/hg38_full/hg38_primary.fa W/hg38_ry/hg38_ry.fa
  bwa index W/hg38_ry/hg38_ry.fa
  W/src/fmlab hi --idx W/hg38_ry/hg38_ry.fa --pac B/data/ref/hg38_full/hg38_primary.fa \
                 --hicache W/hg38_ry/hg38_ry.fa.hi
  ```
* rCRS: `W/idx/rcrs.fa` (identical to `work/bwa_spec/dl_rcrs/NC_012920.1.fa`) and `W/idx/rcrs_ry.fa`, both
  indexed with `bwa index`. chr21 likewise (`W/idx/chr21_ry.fa`, from `B/data/ref/hg38_chr21/chr21.fa`).

**Reads:** `W/scripts/make_reads.sh` runs `bench/sim_adna.py`: 1000 fixed-length reads per set, seeds 100+L (`hum`,
chr21, default double-stranded damage), 200+L (`bac`, E. coli K-12, no damage), 300+L (`mt` default and `mtheavy`
heavy damage, rCRS).

**Schemes:** `python3 -I W/scripts/make_minu.py W/schemes/minu` writes minU (Renders et al. 2024, appendix table)
and checks each scheme for losslessness. The other schemes are Columba's files in
`W/web/dl_columba_schemes/search_schemes/` (github.com/biointec/columba, tree `edcc7ce`).

**Experiments.** Each `W/scripts/expX.sh` feeds configurations to `W/scripts/run_lab.sh`. That script runs fmlab,
appends one summary line to `W/results/X.tsv` and writes per-read lines to `W/results/perread/X/<config>.tsv`.

| tag | content | reads per set | sections |
|---|---|---:|---|
| A (+ A2) | hg38, extension calls, exhaustive, no locate; all schemes, both alphabets, both distances | 100 (30-50 for slow edit configurations) | 2.3, 2.5 |
| B | k sweep: script only, not run (the model of 2.4 stands in) | - | 2.4 |
| C | rCRS, all schemes, with locate, exhaustive and strata | 300 | 6.1 |
| S | hg38, Hamming, with locate, exhaustive and strata | 50 | 2.6, 4.2, 4.5 |
| E | hg38, edit (minU), with locate, with and without in-text verification | 30 | 4.2, 4.3, 6.3 |
| ES | hg38, edit with strata and locate, endogenous reads | 30 | 2.5, 4.5, 6.3 |
| H | hg38, Hamming minU with hi-plane or in-text verification | 50 | 4.3-4.5 |
| D | hg38, Hamming naiveD with hi-plane | 50 | 4.4-4.5 |
| Q2 | fmlab wall clock on a quiet machine, no locate (Q, calib: earlier runs on a loaded machine) | 30-50 | 6.2 |
| V, V2 | brute-force validation on rCRS (V2: hi-plane with strata) | 100-300 | 2.7, 4.4 |

**Tables and projections:**

* `python3 -I W/scripts/tables.py {A|S|H|V|Q|L}`, `python3 -I W/scripts/table_D.py`, `python3 -I W/scripts/summ.py C`.
* `python3 -I W/scripts/cap_risk.py S H D ES`: cap losses and the early-stop bound (section 4.5).
* `python3 -I W/scripts/project.py`: every number of section 6.3.
* `python3 -I W/scripts/scheme_model.py MINU 01STAR0 PIGEON` with the three scheme directories (`W/schemes/minu`,
  `W/web/dl_columba_schemes/search_schemes/{01star0,pigeon}`) writes `results/scheme_model.md`.
* `python3 -I W/scripts/strata_needed.py REF.fa READS.fq ...`, with chr21 for the `hum` sets and rCRS for the `mt`
  sets (`results/strata_needed.txt`).

**Micro-benchmarks:** `W/src/rankbench W/hg38_ry/hg38_ry.fa.bwt B/data/ref/hg38_full/hg38_primary.fa.bwt`
(`results/rankbench_hg38_idle.txt`; `rankbench_hg38.txt` is the loaded run) and `W/src/rowbench 4`
(`results/rowbench.txt`).

**bwa:** `W/scripts/bwa_hg38_timing_idle.sh` (hg38, `bwa aln -t 1 -n 0.01 -o 2 -l 16500`, search step only,
`bwa_hg38_idle/timing.txt`; `bwa_hg38/` holds the loaded run with `samse`). rCRS: the same command on `W/idx/rcrs.fa`
(`bwa_rcrs/*.log`).

**Literature copies:** `W/web/` (fetched with `W/scripts/fetch.sh`).

---------------------------------------------------------------------------------------------------------------

## References

Software: bwa 0.7.17 (`third_party/bwa`; semantics in `docs/research/bwa_aln_spec.md`); Columba
(github.com/biointec/columba); mapAD (github.com/mpieva/mapAD, README).

* Chacón A, Marco-Sola S, Espinosa A, Ribeca P, Moure JC. Boosting the FM-index on the GPU: effective techniques to
  mitigate random memory access. IEEE/ACM Trans Comput Biol Bioinform 12(5):1048-1059, 2015.
* Depuydt L, Fostier J, Gottlieb S, Kucherov G, Reinert K, Renders L. Search schemes for approximate pattern
  matching: an overview. In: The Expanding World of Compressed Data: A Festschrift for Giovanni Manzini's 60th
  Birthday, OASIcs 131, 9, 2025. doi:10.4230/OASIcs.Manzini.9. Cited as Depuydt et al. 2025.
* Depuydt L, Renders L, Van de Vyver S, Veys L, Gagie T, Fostier J. b-move: faster lossless approximate pattern
  matching in a run-length compressed index. Algorithms Mol Biol 20:15, 2025. doi:10.1186/s13015-025-00281-x
  (conference version: WABI 2024, LIPIcs 312, 10:1-10:18). Cited as Depuydt et al. 2025b.
* Gagie T, Navarro G, Prezza N. Fully functional suffix trees and optimal text searching in BWT-runs bounded space.
  J ACM 67(1):2, 2020.
* Gottlieb SG, Reinert K. SeArcH schemes for Approximate stRing mAtching. NAR Genom Bioinform 7(1):lqaf025, 2025.
  doi:10.1093/nargab/lqaf025.
* Green RE, Krause J, Briggs AW, et al. A draft sequence of the Neandertal genome. Science 328:710-722, 2010.
* Hyyrö H. A bit-vector algorithm for computing Levenshtein and Damerau edit distances. Nord J Comput 10:29-39, 2003.
* Kianfar K, Pockrandt C, Torkamandi B, Luo H, Reinert K. Optimum search schemes for approximate string matching
  using bidirectional FM-index. RECOMB-Seq 2018; arXiv:1711.02035.
* Klus P, Lam S, Lyberg D, et al. BarraCUDA: a fast short read sequence aligner using graphics processing units. BMC
  Res Notes 5:27, 2012.
* Kucherov G, Salikhov K, Tsur D. Approximate string matching using a bidirectional index. Theor Comput Sci
  638:145-158, 2016 (preliminary version CPM 2014). doi:10.1016/j.tcs.2015.10.043.
* Lam TW, Li R, Tam A, Wong S, Wu E, Yiu SM. High throughput short read alignment via bi-directional BWT. IEEE BIBM
  2009, 31-36. doi:10.1109/BIBM.2009.42.
* Langmead B, Trapnell C, Pop M, Salzberg SL. Ultrafast and memory-efficient alignment of short DNA sequences to the
  human genome. Genome Biol 10:R25, 2009.
* Li H. Exploring single-sample SNP and INDEL calling with whole-genome de novo assembly. Bioinformatics
  28(14):1838-1844, 2012. arXiv:1203.6364.
* Li H, Durbin R. Fast and accurate short read alignment with Burrows-Wheeler transform. Bioinformatics
  25(14):1754-1760, 2009. doi:10.1093/bioinformatics/btp324.
* Li R, Yu C, Li Y, Lam TW, Yiu SM, Kristiansen K, Wang J. SOAP2: an improved ultrafast tool for short read alignment.
  Bioinformatics 25(15):1966-1967, 2009. doi:10.1093/bioinformatics/btp336.
* Marco-Sola S, Sammeth M, Guigó R, Ribeca P. The GEM mapper: fast, accurate and versatile alignment by filtration.
  Nat Methods 9:1185-1188, 2012. doi:10.1038/nmeth.2221.
* Myers G. A fast bit-vector algorithm for approximate string matching based on dynamic programming. J ACM
  46(3):395-415, 1999 (CPM 1998, LNCS 1448:1-13).
* Nishimoto T, Tabei Y. Optimal-time queries on BWT-runs compressed indexes. ICALP 2021, LIPIcs 198, 101:1-101:15.
* Oliva A, Tobler R, Cooper A, Llamas B, Souilmi Y. Systematic benchmark of ancient DNA read mapping. Brief Bioinform
  22(5):bbab076, 2021.
* Pockrandt C, Ehrhardt M, Reinert K. EPR-dictionaries: a practical and fast data structure for constant time
  searches in unidirectional and bidirectional FM indices. RECOMB 2017, LNCS 10229:190-206.
  doi:10.1007/978-3-319-56970-3_12.
* Renders L, Marchal K, Fostier J. Dynamic partitioning of search patterns for approximate pattern matching using
  search schemes. iScience 24(7):102687, 2021. doi:10.1016/j.isci.2021.102687.
* Renders L, Depuydt L, Fostier J. Approximate pattern matching using search schemes and in-text verification.
  IWBBIO 2022, Springer, 419-435.
* Renders L, Depuydt L, Rahmann S, Fostier J. Automated design of efficient search schemes for lossless approximate
  pattern matching. RECOMB 2024, LNCS 14758:164-184; journal version: Lossless approximate pattern matching:
  automated design of efficient search schemes. J Comput Biol 31(10):975-989, 2024. doi:10.1089/cmb.2024.0664.
* Renders L, Depuydt L, Gagie T, Fostier J. Columba: fast approximate pattern matching with optimized search schemes.
  Bioinformatics 41(12):btaf652, 2025. doi:10.1093/bioinformatics/btaf652. Cited as Renders et al. 2025.
* Rubin J, van Waaij J, Kraft L, Sirén J, Sackett PW, Renaud G. SAFARI: pangenome alignment of ancient DNA using
  purine/pyrimidine encodings. NAR Genom Bioinform 7(4):lqaf170, 2025. doi:10.1093/nargab/lqaf170.
* Schnattinger T, Ohlebusch E, Gog S. Bidirectional search in a string with wavelet trees and bidirectional matching
  statistics. Inf Comput 213:13-22, 2012 (CPM 2010). doi:10.1016/j.ic.2011.03.007.
* Schubert M, Ginolhac A, Lindgreen S, et al. Improving ancient DNA read mapping against modern reference genomes.
  BMC Genomics 13:178, 2012.
* Siragusa E, Weese D, Reinert K. Fast and accurate read mapping with approximate seeds and multiple backtracking.
  Nucleic Acids Res 41(7):e78, 2013.
* Vasimuddin M, Misra S, Li H, Aluru S. Efficient architecture-aware acceleration of BWA-MEM for multicore systems.
  IEEE IPDPS 2019, 314-324.
* Vigna S. Broadword implementation of rank/select queries. WEA 2008, LNCS 5038:154-168 (rank9).
* Vroland C, Salson M, Bini S, Touzet H. Approximate search of short patterns with high error rates using the 01*0
  lossless seeds. J Discrete Algorithms 37:3-16, 2016. doi:10.1016/j.jda.2016.03.002.

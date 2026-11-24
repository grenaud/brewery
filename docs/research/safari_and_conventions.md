# SAFARI, the RYmer idea, and aDNA input conventions: research notes for BreWeRY

Track: SAFARI paper, the user's aDNA tool ecosystem, aDNA input conventions.
Written 2026-10-21. Scope: what BreWeRY can reuse from SAFARI, where its plan needs care, and what BAM/FASTQ inputs from aDNA pipelines look like.

Repositories cloned for reading only. No code from them was built or run:

| repo (in `third_party/`) | commit | origin |
|---|---|---|
| `SAFARI` (partial: `src/`, `deps/gbwtgraph/`, `profs/`, `test/SAFARI/`) | 952cec7 (2025-08-18) | https://github.com/grenaud/SAFARI |
| `leeHom` | bbddce1 (2024-08-06) | https://github.com/grenaud/leeHom |
| `network-aware-bwa` | fb1ff83 (2017-03-23) | https://github.com/mpieva/network-aware-bwa |
| `gargammel` | 4fc10b7 (2026-09-25) | https://github.com/grenaud/gargammel |
| `adapterremoval` (v3.0.2 per `meson.build`) | 70600f4 (2026-10-19) | https://github.com/MikkelSchubert/adapterremoval |
| `biohazard-tools` | 93959b6 (2018-02-04) | https://github.com/mpieva/biohazard-tools |
| `bwa` (cloned by another track, v0.7.17) | 9f26bfc | https://github.com/lh3/bwa |

Downloaded documents are in `data/`: `safari_paper_pmc/`, `safari_supp/`, `safari_paper_data_snakefile/`, `adapterremoval_docs/`, `fastp_readme/`, `biohazard_man/` and `ngsngs_readme/`. Plain-text extractions and helper scripts are in `work/safari/`.

---

## 0. Key takeaways for BreWeRY

1. **SAFARI is not "RY first, then verify".** It is vg giraffe with an extra seed source. For every read it computes the normal DNA minimizers and also the RYmer versions of those same minimizers. RYmer hits that fail the DNA-space check exactly but pass a Bayesian damage filter are converted back to the indexed reference k-mer and added to the seed set (`src/minimizer_mapper.cpp:772-837`). The DNA search is never skipped. SAFARI was 1.1x to 21x **slower** than giraffe (Table 2, Section 1.9), so it does not show that an RY index makes alignment faster.
2. **One RY base carries 1 bit of information versus 2 bits for a DNA base** (paper, "RYmer index" section). An RY string has to be twice as long to be as specific. My back-of-envelope estimate for the human genome under bwa's `-n 0.01` difference budget is in Section 2.2. A 30-bp read searched in RY space with up to 3 RY mismatches matches about 2.6e4 random genome positions. In DNA space the same search matches about 6e-4. The RY search space only becomes small at about 50 bp or more. aDNA reads are often 30-50 bp, so this is the main performance risk of the plan.
3. **"Identical coordinates" holds for text positions, not for the SA or BWT.** Position i of the RY text is position i of the DNA text. However, sorting RY suffixes gives a different permutation from sorting DNA suffixes. The RY index therefore needs its own BWT, Occ table and sampled SA. It cannot reuse bwa's `.sa` or `.bwt`. An RY SA interval is a union of DNA SA intervals that are not contiguous in the DNA SA.
4. **The simplest damage test is an XOR of 2-bit codes.** In bwa's 2-bit code (A=0, C=1, G=2, T=3), the RY class is bit 0 (A,G→0; C,T→1). SAFARI uses the same trick (`kmer2rymer`, `deps/gbwtgraph/include/gbwtgraph/minimizer.h:913-923`). For reference base `r` and read base `q`:
   - `x = r ^ q`
   - `x == 2` means a transition (A↔G, C↔T)
   - `x == 1` or `x == 3` means a transversion
   - damage-compatible: `x==2 && r==1` (ref C → read T) and `x==2 && r==2` (ref G → read A)
   - never damage: `x==2 && r==3` (T→C) and `x==2 && r==0` (A→G)

   This vectorizes easily: compare, AND, then popcount over 2-bit packed lanes.
5. **Where damage can occur depends on how the read was made, and the input conventions say how.** A merged or adapter-trimmed read covers the whole molecule. Double-stranded (ds) libraries show C→T near the 5' end and G→A near the 3' end. Single-stranded (ss) libraries show C→T at both ends. In an unmerged pair, both mates start at a molecule end, so each mate shows C→T near its own 5' start. Their 3' ends are inside the molecule. These read types are flagged differently by leeHom (`FF` tag), AdapterRemoval (`M_`/`MT_` prefixes or BAM flag 4), fastp (`merged_x_y` in the comment) and BAM flags (0x1, 0x40, 0x80). BreWeRY should parse all of these and pass the read type to the damage model.
6. **Mixed BAM input:** pairs must be adjacent (R1 then R2 with the same QNAME, as in MPI raw BAMs, leeHom output and network-aware-bwa input), and merged reads are singletons. network-aware-bwa is the closest existing tool. It reads one BAM containing both singletons and pairs and copies each input record to the output, keeping all aux tags except a fixed list of alignment tags (Section 3.7). BreWeRY should match this behaviour.

---

## 1. The SAFARI paper

### 1.1 Citation, versions and code

- **Journal version:** Rubin J, van Waaij J, Kraft L, Sirén J, Sackett PW, Renaud G. "SAFARI: pangenome alignment of ancient DNA using purine/pyrimidine encodings." *NAR Genomics and Bioinformatics* 7(4):lqaf170, 2025 (published 2025-12-10). doi:10.1093/nargab/lqaf170. PMID 41383830, PMCID PMC12693626. https://pmc.ncbi.nlm.nih.gov/articles/PMC12693626/
- **Preprint:** bioRxiv doi:10.1101/2024.08.12.607489. The PMC page says it was posted on 2024-10-08. Preprint copy: PMC11482861.
- **Software:** "SAFARI (Sensitive Alignments From A RYmer Index)".
  - Code: https://github.com/grenaud/SAFARI. MIT licence for the source, GPL for the software (paper, "Availability").
  - Zenodo doi:10.5281/zenodo.14035517. RRID SCR_026028.
  - Modified from vg 1.44.0 "Solara". Exposed as `vg safari` plus a new `vg rymer` indexing subcommand.
  - The supplement links the benchmark data repo https://github.com/JoshuaDanielRubin/SAFARI_paper_data (about 18 GB; not cloned).
- **Supplement:** downloaded via the Europe PMC supplementary-files endpoint to `data/safari_supp/unz/lqaf170_supplemental_file.pdf`. Text is in `work/safari/supp.txt`.

### 1.2 RYmer definition and encoding

- **Definition.** A RYmer is a k-mer with G and A replaced by R (purine) and C and T replaced by Y (pyrimidine). Examples: GATC→RRYY; CCCC and TTTT→YYYY. "deaminated bases will generate the same RYmer regardless of the rate of damage" (paper, "RYmer index").
- **Encoding.** vg encodes DNA as 2 bits per base (A=00, C=01, G=10, T=11) with up to 31 bases in a 64-bit key. The RYmer encoding uses 1 bit per base: purine=0, pyrimidine=1 (paper formula images TM0013/TM0014). In the code:
  - `kmer2rymer` keeps bit 0 of each 2-bit code (`minimizer.h:913-923`).
  - `CHAR_TO_PACK_RYMER` maps A,G→0 and C,T→1 (`deps/gbwtgraph/src/minimizer.cpp:76`).
  - The string form uses 'A' for R and 'C' for Y (`deps/gbwtgraph/include/gbwtgraph/utils.h:33-60`).
  - The RY reverse complement is reverse plus bit flip (`minimizer.cpp:557-575`, `reverse_complement_rymer`).
- **Capacity.** Because the alphabet is half the size, a 64-bit key could hold a 62-base RYmer. SAFARI does not use this; RYmers have the same k as the minimizers.

### 1.3 RYmer index construction in SAFARI

- `vg rymer` uses the same (k,w) as the minimizer index (paper, "Haplotype indexing implementation"). It does **not** select minimizers in RY space. It takes the DNA minimizer set and indexes their RY images, so that every indexed k-mer has an indexed RYmer.
  - Code: `minimizers(..., rymer=true)` selects minimizers by the DNA hash, keeps `original_kmer_key`, then rewrites `key = kmer2rymer(key)` (`minimizer.h:935-1013`, lines 981 and 1004).
- **Payload.** The 128-bit giraffe payload of each RY hit is repurposed. Its first word stores the 2-bit key of the original DNA minimizer (`deps/gbwtgraph/include/gbwtgraph/index.h:59-66`: `index.insert(..., {original_kmer_key.get_key(), -1})`). One RYmer can come from several DNA k-mers. These are stored as multiple hits, and `get_minimizer_seq` returns all of them (`minimizer.h:656-691`).
- **Index size.** The RY index has the same number of positions as the minimizer index and is "no larger than" it, because distinct minimizers can collapse to one key (paper).

### 1.4 How RY seeds are used at mapping time (code walk-through)

Source: `src/minimizer_mapper.cpp` in `MinimizerMapper::map(Alignment&)`.

1. Find DNA minimizers of the read (line 772). Find the same minimizers again with `rymer=true` and convert their keys to RY (lines 773-784). Both sets are always computed.
2. For each RY minimizer that has hits, fetch the original reference k-mer(s) from the payload (line 808).
3. `get_read_seq` locates the RYmer in the read's RY string and extracts the read substring (lines 720-751).
   - It uses `std::string::find`, i.e. the first occurrence, and falls back to the reverse complement.
   - It also builds a synthetic read: all `N` except the reference k-mer written at that offset.
4. The Bayesian filter (Section 1.5) is called with `(ref_kmer, read_kmer, read_length, prior, damage, pos)` (line 814).
5. If the posterior is above `-j`, the code runs `find_minimizers` on the synthetic all-N-plus-ref-kmer read. This yields an ordinary DNA minimizer for the reference k-mer (line 818), which is then merged into the seed set (lines 829-837). Clustering, extension and scoring are unchanged giraffe code, all in DNA space.
6. If the k-mer matches exactly in DNA space, posterior = 1 (line 223). This makes RY seeds redundant with the DNA ones in that case.

### 1.5 The Bayesian filter (paper versus code)

**Paper** (formula images TM0025 to TM0038 in `data/safari_paper_pmc/formulas/`):

- Posterior: `P(M|r) = P(r|M)P(M) / (P(r|M)P(M) + P(r|¬M)P(¬M))`.
  - M = "the k-mer mismatch is explained solely by deamination".
  - ¬M = "spurious RY match".
- Damage model: `P(r|M) = ∏_b P(b | b_g, M)`, where
  - `P(b|b_g,M) = δ` if (b=T and b_g=C) or (b=A and b_g=G);
  - `= 1-δ` if b = b_g;
  - `= 0` otherwise.
  - δ depends on the substitution type and the position in the fragment, taken from user damage profiles (`--deam-5p`, `--deam-3p`; the model is from ROHan, Renaud et al.). Sequencing error is deliberately not modelled.
- Spurious model: `P(r|¬M) = C(k,m) p^m (1-p)^(k-m)` if k<22, else the constant 0.01.
  - m is the number of DNA-space mismatches.
  - p = a·k^b, fitted by least squares to simulated bacterial reads mapped to the rCRS (supplement E.2, Fig. S4).
  - The paper calls this model "only a cursory approximation".
- Thresholds: `-j` is the posterior threshold (default 0.5). `-V` is a prior. The paper says it is the prior on non-spurious; the code and README say it is the prior on **spurious** (default 0.5).
- With a threshold of 1.0, SAFARI behaves exactly like giraffe (euka experiment, Fig. S5).

**Code** (`src/minimizer_mapper.cpp`):

- `base_obs_likelihood` (123-142) returns `dmg.subDeamDiNuc[fragment_length][position].p[ref][read]`, and 0.25 if either base is N.
- `compute_likelihood_model1` (146-170) sums the log of these values over the k-mer. It returns 0.0 as a sentinel when any base has probability 0, i.e. a disqualifying substitution.
- `compute_likelihood_model2` (198-218) uses `a = 1.0014`, `b = -0.6628`. This gives p ≈ 0.107 for k=29. It returns `log(0.01)` when `k >= 22`, which covers the default k=29.
- `calculate_posterior_odds` (221-258) works in log space and returns the posterior of M.
- Defaults (`src/subcommand/giraffe_main.cpp:482-488`): `posterior_threshold = 0.5`, `spurious_alignment_prior = 0.5`.
- Long option names in the code are `posterior-odds-threshold` and `spurious-alignment-prior` (589-590). The help text says `--posterior-threshold` and `--spurious-prior` (372-373). Damage files are mandatory (1056).
- The linear benchmark ran SAFARI with `-j 0.2` (supplement Table S5).

**Damage model implementation** (`src/damage.cpp`, from ROHan/schmutzi-style code):

- Reads two `.prof` files. Each has a 12-column header `A>C A>G A>T C>A C>G C>T G>A G>C G>T T>A T>C T>G` followed by one row per position from the end (`src/miscfunc.hpp:43-90`). The last row is copied to every remaining position (damage.cpp:75 and 118).
- Precomputes a table for every fragment length L from 1 to 1000 (`MAXLENGTHFRAGMENT`, damage.hpp:43) and every position l. For each original base it combines `sub5p[l]` with `sub3p[L-l-1]` by taking whichever end has the lower identity probability, i.e. the larger damage (`combineDeamRates`, damage.cpp:19-35, used at 229).
- The ancestral base's identity probability is 1 minus the sum of its substitution rates. If any off-diagonal entry is nonzero, such as A>G in a real bam2prof profile, that substitution is **not** given probability 0. The "otherwise 0" rule from the paper therefore only holds for clean profiles like those used in the paper (supplement Tables S16-S25).
  - Example: a real profile `profs/hajdinjak_2021_nature_Oase1_MT_5p.prof` has small nonzero A>C, A>G and T>C entries.

### 1.6 Code-level observations (from reading only; not tested)

These matter if BreWeRY reuses SAFARI's code or model.

- **Every base in a seed uses the damage rate of the seed's start position.** `compute_likelihood_model1` passes `pos` (the seed start in the read) instead of `pos+i` for each base (minimizer_mapper.cpp:162).
- **Reverse-strand seeds use the wrong coordinate and orientation.**
  - `pos` is the offset in the reverse-complemented read (line 742), not an offset from the 5' end.
  - The two compared strings are reverse complemented, so a read C→T appears as G→A. That is only accepted if the profile has G>A at that position. With ss-library profiles (C>T only) this would reject true damage.
  - The `is_reverse` argument is passed `this->minimizer_index.k()` (line 815). It is unused in model 1, so this has no effect.
- **The RYmer is located by first occurrence (`find`), not by the minimizer's recorded offset** (line 727). RY strings have low complexity, so a short RYmer can occur more than once in a read and the wrong substring may be compared.
- **Fragment length is the read length** (line 814). This is valid for merged reads, wrong for unmerged mates, and unusable for reads longer than 1000 bp (table size).
- **Interior bases are scored with an identity probability of 1-δ**, with δ copied from the last profile row (0.14 to 0.33 for the high-damage matrices). GC-rich seeds are therefore penalised even when they carry no damage.
- **Read-side RYmers come from DNA minimizer selection.** RY lookups are made only at positions where the damaged read k-mer happens to win the DNA hash. Damage changes the hash, so the read-side selection can miss the reference's minimizer windows. The paper acknowledges the selection asymmetry in "Haplotype indexing". An FM-index design (BreWeRY) does not have this limitation.
- **Seeds are not deduplicated in this code.** The paper says rescued minimizers that duplicate DNA ones are removed. In this function they are only concatenated and sorted (836-837). Deduplication may happen elsewhere (UNVERIFIED).

### 1.7 Specificity trade-off (as reported)

- **Information.** A RYmer of length k carries k bits; a k-mer carries 2k bits. "a RYmer will need to be precisely twice as long as a kmer to convey the same amount of information" (paper, "RYmer index").
- **False positives.** The paper reports a modest rise in false positives. Sources of protection are the Bayesian filter and the fact that spurious seeds often fail extension in giraffe.
  - Vindija, high damage, default k=29, w=11: median specificity 0.9999 → 0.99990, i.e. negligible (Fig. 3).
  - Table 1, (k,w)=(10,2): bacterial false positives 36 → 51 out of 90,235.
- **No damage, no difference.** With zero damage the SAFARI and giraffe alignments are identical (Fig. 3B, Fig. S6b).

### 1.8 Benchmark setup

- **Reference.** A graph containing only the rCRS (NC_012920.1). Also the authors' hominin panmitogenome and an *A. thaliana* chloroplast (NC_000932.1) for runtime.
- **Simulated sample.** 300,000 circular mtDNA fragments plus 1,000 NuMT fragments plus 100,000 bacterial fragments (*Campylobacter coli*, NC_022660.1, from RefSoil), simulated with **gargammel** (supplement F.2):
  - `fragSim -n N -s <empirical lengths> --circ` with Vindija (Vi33.19) or Chagyrskaya length distributions;
  - `deamSim -matfile <prefix>`;
  - `adptSim -l 125 -artp`;
  - `art_illumina -ss HS25 -amp -na -p -l 125 -c 1`.
- **Merging.** Adapters trimmed and reads merged with **leeHom `--ancientdna`** (v1.2.15). This yields merged reads (`_o.fq.gz`) plus unmerged pairs (`_o_r1/_r2.fq.gz`).
- **Subsampling.** seqtk subsampling at 18 rates from 0.1 to 0.95. Snakefile: `data/safari_paper_data_snakefile/Snakefile:104-200`.
- **Damage levels.** Four matrices (supplement J.1, Tables S16-S23):
  - zero;
  - ds medium: 5' C>T 0.174 at position 0, 3' G>A 0.137;
  - ds high: 5' C>T 0.329 and 3' G>A 0.329 at position 0, interior about 0.14 (copied);
  - ss low: C>T 0.074/0.033 at the two ends.
- **Truth.** A mito read is a true positive if it maps within 50 bp of its origin. Bacterial and NuMT reads are negatives.
- **Linear aligners compared** (supplement Table S5): SHRiMP 2.2.2, BBMap, Bowtie2 `--end-to-end --sensitive`, BWA-MEM `-k 19 -r 2.5`, and BWA aln default and "anc" `-n 0.02 -o 2 -l 1024`. Merged reads were run with `samse` and pairs with `sampe`.
  - The main text says the input damage matrices were estimated by aligning with **`bwa aln -n 0.01 -o 2 -l 16500`** and running bam2prof (`-minl 20 -q -both|-single -minq 0 -length 5`).

### 1.9 Results (numbers)

- **Vindija, high damage, default k=29, w=11:**
  - median sensitivity 0.458 → 0.513 (+12.0%) (Fig. 3);
  - median F1 0.628 → 0.678 (+7.96%) (Fig. 4);
  - mito reads aligned: 123,588 → 138,471 out of 270,163 (Table 1).
- **Chagyrskaya, same settings:** median sensitivity 0.686 → 0.833 (+21.4%); specificity 0.9999 → 0.9997 (Fig. S6).
- **Sensitivity-optimised (k,w)=(10,2):** 269,425 → 269,527 out of 270,163. SAFARI and giraffe are both near the maximum at small k.
- **Linear aligners**, same high-damage dataset (Table 1, mito aligned out of 270,163; bacterial FP out of 90,235; NuMT FP out of 360):

  | aligner | mito aligned | bacterial FP | NuMT FP |
  |---|---|---|---|
  | BWA aln default | 228,817 | 0 | 17 |
  | BWA aln anc | 251,049 | 0 | 19 |
  | BWA-MEM | 237,299 | 0 | 27 |
  | Bowtie2 | 206,858 | 0 | 15 |
  | SHRiMP | 269,223 | 0 | 86 |

  At high damage "only three tools continue to perform well": SAFARI, giraffe and SHRiMP (Fig. 5).
- **Runtime** (Table 2, 100-bp ART reads, default k,w), giraffe → SAFARI:

  | reference | user time (s) | max RSS | other |
  |---|---|---|---|
  | rCRS | 23.6 → 501.5 (21x) | 175 MB → 556 MB | |
  | hominin graph | 758 → 830 | | system time 4.8 → 523 s |
  | chloroplast | 233 → 1712 (7.3x) | | |

  Mapping to a dense graph with (k,w)=(10,2) was about 3.6x slower than with (29,11) (Table S15).
- **Downstream use:** HaploCart mean Levenshtein distance 6.78 → 6.2375 (−8.0%); euka +6.08% fragments for Calyptratae.
- **Robustness to wrong damage profiles:** misspecifying the profiles from 0.25x to 2x changes results only slightly; underestimating hurts more than overestimating (supplement D.5, Table S3).

---

## 2. Implications of SAFARI for BreWeRY's RY-FM design (my analysis)

### 2.1 What transfers

- The RY encoding: bit 0 of the 2-bit code, and the reverse complement as reverse plus bit flip. This works with bwa's forward+reverse-complement `.pac` layout, because RY(revcomp(s)) = reverse(not(RY(s))).
- The structure of the likelihood: per-base `P(read|ref,M)` from 5'/3' position-specific profiles in the `.prof` format; transitions T→C and A→G disqualify; a posterior against a spurious model.
- The user's profiles directory: `third_party/SAFARI/profs/` has 12 published mtDNA samples, each with `_5p.prof` and `_3p.prof`. `test/SAFARI/dhigh{3,5}p.prof` are the high-damage matrices.
- The `.prof` format is shared with bam2prof and gargammel's deamSim `-profile`. BreWeRY should read this format.

### 2.2 Specificity of RY search versus bwa aln's difference budget

Back-of-envelope only: a uniform random genome of 2×3.1e9 positions (both strands), Hamming-ball sizes, no gaps, no repeats, and no D-array pruning. k is bwa's `bwa_cal_maxdiff(L, 0.02, 0.01)` (bwtaln.c:42-54). Script: `work/safari/scripts/ry_specificity.py`.

| read length L | k | expected random DNA hits ≤k mm | expected random RY hits ≤k mm | expected random RY exact hits |
|---|---|---|---|---|
| 25 | 3 | 0.36 | 4.9e5 | 185 |
| 30 | 3 | 6.1e-4 | 2.6e4 | 5.8 |
| 35 | 3 | 9.6e-7 | 1.3e3 | 0.18 |
| 40 | 3 | 1.4e-9 | 60 | 5.6e-3 |
| 50 | 4 | 9e-14 | 1.4 | 5.5e-6 |
| 60 | 4 | 2e-19 | 2.8e-3 | 5e-9 |

Consequences:

- **SA intervals stay non-empty for twice as many characters.** In a 2-letter backward search, intervals survive for about log2(6.2e9) ≈ 33 characters instead of about 16. The early pruning that makes `bwa aln` with a full difference budget workable (empty intervals after about 16 bases) is much weaker in RY space.
- **Branching is lower, but branches live longer.** RY has 1 alternative per mismatch instead of 3. Whether RY backtracking beats DNA backtracking on 30-50 bp reads has to be **measured early with a prototype** before the architecture is committed.
- **Many candidates need verification.** Every candidate an RY search returns must be checked in DNA space against the 2-bit `.pac`, typically with SIMD XOR plus popcount. For short reads the number of candidates (the SA interval width) can be large and needs a cap. bwa itself caps output with `-R 30` (max_top2) and `max_entries`.

### 2.3 Correctness subtleties if RY is the primary search

- **The superset property holds for the search, not for bwa's stopping rules.**
  - Any DNA alignment with ≤k differences has an RY alignment with ≤k differences: transitions disappear in RY space, while transversions and gaps remain. So "no RY hit ⇒ no bwa hit" is safe.
  - But bwa aln stops once it has the best stratum (and best+1 for c2/mapQ). In RY space, the best RY stratum can contain only spurious hits, for example RY-exact hits with many transitions. Meanwhile the true hit can have one transversion.
  - The RY search must therefore keep going until the **DNA-verified** best and second-best strata are settled. Otherwise sensitivity, MAPQ, X0/X1 and XT will differ from bwa.
- **MAPQ and tags must be computed from DNA-space difference counts.** This covers bwa's `c1`/`c2` (X0/X1), `XM`/`XO`/`XG`, `NM`/`MD` and the U/R/N/M XT type, so that output can be compared with bwa's.
- **"Rescue" changes the output relative to bwa.** If damage-compatible substitutions no longer count toward `-n`, BreWeRY reports alignments bwa would not. The policy must be decided and documented: count them as bwa does, discount them, or count them with weights. See the open questions.

### 2.4 A cheaper alternative to evaluate alongside RY: damage-tolerant DNA backtracking

This is my suggestion, not from the paper. In the ordinary DNA FM-index, at a read position holding T, also extend with reference C at no cost (or a position-dependent cost). At a read A, also extend with reference G for ds libraries. A read C or G must match exactly, or else costs a full difference.

- **More specific than RY.** RY also treats read C over reference T (T→C, disqualified) as free, and throws away the C/G distinction at every position. Here, read C/G positions keep 2 bits and only T/A positions drop to 1 bit.
- **Reuses bwa's index.** No second BWT is needed, and bwa's `bwt_2occ4` already returns all four Occ values at once.
- **Position-aware.** Free C→T can be limited to the first or last N bases where the profile δ is above a threshold, and charged elsewhere. That is close to "exact DNA search in the interior".
- **The RY index can still serve as a prefilter or a second pass.**

### 2.5 Damage geometry by read type (needed for the likelihood)

| read type (how to recognise it) | 5' end of read | 3' end of read | ds library expectation | ss library expectation |
|---|---|---|---|---|
| merged (leeHom FF=2/3; AR `M_`/`MT_`; fastp `merged_*`; flag without 0x1) | molecule 5' end | molecule 3' end | C→T at 5', G→A at 3' | C→T at both ends |
| adapter-trimmed single end (leeHom FF=1; biohazard `T_`) | molecule 5' end | molecule 3' end | as merged | as merged |
| untrimmed single end (flag without 0x1, no FF) | molecule 5' end | interior | C→T at 5' only | C→T at 5' only |
| unmerged mate R1 or R2 (0x1 with 0x40 or 0x80) | a molecule end | interior | C→T at the read's 5' (for R2, molecule 3' G→A seen on the other strand) | C→T at the read's 5' |

The check must be done in **read orientation**. If the read aligns to the reverse strand, either complement the reference into read orientation before testing, or swap C→T with G→A and mirror the positions.

---

## 3. aDNA input conventions

### 3.1 MPI raw unaligned BAM (verified on real data)

File: `third_party/leeHom/testData/rawAncientDNA.bam`, 50,000 Altai Neandertal pairs, 95 bp, adapters still present. Checked with samtools 1.10:

- **Header:** completely empty (`samtools view -H` prints only samtools' own @PG). There is no @HD, @SQ or @RG, and n_ref = 0. BreWeRY's BAM reader must accept this.
- **Flags:** only 77 (0x1|0x4|0x8|0x40) and 141 (0x1|0x4|0x8|0x80), 50,000 each.
- **Order:** mates adjacent, R1 first, identical QNAME with no /1 or /2 suffix. 0 non-adjacent pairs.
- **Tags:** `XI:Z` is the index-1 (i7) sequence, `YI:Z` its Phred+33 quality string, `XJ:Z` the index-2 (i5) sequence, `YJ:Z` its qualities. Example: `XI:Z:TGCTTCC XJ:Z:TAGGCCG YI:Z:@A?DDAH YJ:Z:::><<??`.
  - This matches biohazard-tools `fastq2bam` (`src/fastq2bam.hs:120,130,170`: `withIndex mi1 "XI" "YI"`, `withIndex mi2 "XJ" "YJ"`).
  - `bam-fixpair` treats `XI XJ YI YJ RG BC` as fields that must agree between mates (`src/bam-fixpair.hs:271`).
- **FASTQ twins** of the same data: `rawAncientDNA.f1.gz` and `.f2.gz`, with names ending `/1` and `/2`.

### 3.2 leeHom (the user's tool), BAM mode

- **Input:** pairs must be consecutive. "For paired-end, mate have to be consecutive in the file" (README.md:110). The reader pairs a held 0x1 record with the next 0x1 record (`src/leeHom.cpp:567-580`). The mate order is checked through FirstMate/SecondMate (`src/MergeTrimReads.cpp:2191-2212`).
- **Merged pair:** written as **one record**, `AlignmentFlag = 4`, so 0x1, 0x40 and 0x80 are cleared (MergeTrimReads.cpp:2607). The QNAME is unchanged; the `_M` suffix appears only with `--keepOrig` (leeHom.cpp:586).
  - QC-fail (0x200) is set only if both mates were QC-fail (2609), or if the merged length is below `min_length` = 5, in which case `ZQ` gets an `L` (2070, 2645-2655).
  - Gets **`FF:i`**: `2` = merged, where the merged sequence is longer than both reads, i.e. overlap only; `3` = trimmed and merged (2629-2633). Constants at 2077-2080.
- **Single-end read with adapter trimmed:** `FF:i:1` (2832).
- **Unmerged pair:** kept as two records, adjacent and in input order (leeHom.cpp:694-695).
- **Chimeras/adapter dimers and key failures:** both mates get 0x200 and `ZQ:Z` containing `D` or `K` (MergeTrimReads.cpp:2537-2587).
- **Tag consistency:** before merging, leeHom checks that `RG XI YI XJ YJ` are equal between mates (2124-2128, 2664-2685). The merged record keeps the aux tags of the first mate.
- **UMIs:** optional, written to `RX:Z`/`QX:Z` (leeHom.cpp:600-687).
- **FASTQ mode:**
  - merged reads go to `PREFIX.fq.gz` with the original name and no prefix;
  - unmerged mates go to `PREFIX_r1.fq.gz`/`PREFIX_r2.fq.gz` with `/1` and `/2` appended;
  - low-confidence reads go to `.fail` files (leeHom.cpp:1490-1509; README.md:45-53).

### 3.3 MPI/biohazard conventions (FF bits, name prefixes, ZQ)

- **FF bits** (biohazard `Bio/Bam/Rec.hs:356-359`, hackage biohazard-2.0):
  - bit 0 `isTrimmed` (1);
  - bit 1 `isMerged` (2);
  - bit 2 `isAlternative` (4);
  - bit 3 `isExactIndex` (8).

  `bam-rmdup` treats unpaired records with `isMerged || isTrimmed` as having both ends known (`Rmdup.hs:207-208`). BreWeRY must **preserve FF** in its output for downstream deduplication.
- **FASTQ name conventions** understood by biohazard's FASTQ parser (`Bio/Bam/Fastq.hs:34-46`, saved in `data/biohazard_man/Fastq.hs`):
  - suffix `/1` or `/2` gives first or second mate (paired);
  - prefix `F_` or `R_` does the same;
  - prefix `M_` means unpaired and merged;
  - prefix `T_` means unpaired and trimmed;
  - prefix `C_` means a dedup consensus (`XP:i:-1`);
  - `#tags` after the name go to XI/XJ;
  - a Casava description `1:N:0:IDX` sets the mate, QC-fail (`Y`) and the XI index (`parseFastqCassava`, lines 70-80).
- **`ZQ:Z`** holds QC-failure reason letters, set together with 0x200. bam-rmdup writes **`XP:i`**, the duplicate count; this is post-alignment.

### 3.4 AdapterRemoval

- **v2 (FASTQ only).**
  - `--collapse` writes merged reads prefixed **`M_`**, and merged reads later quality-trimmed prefixed **`MT_`** (2.3.x manpage, `data/adapterremoval_docs/2.3.x_manpage.rst.txt:219-221`).
  - These go to separate files (`.collapsed`, `.collapsed.truncated`).
  - Unmerged mates go to `.pair1/.pair2.truncated`; orphans go to `.singleton.truncated`.
  - The prefixes clash with read names in DeDup workflows (the Sanger `adapterremovalfixprefix` module exists for this).
- **v3 (3.0.x) can write unaligned SAM/BAM** (`--out-format sam|sam.gz|bam|ubam`). By default everything goes to **one file, including discarded reads** (`v3.0.1_input_and_output.rst.txt:81-95`). Flags (`src/serializer.cpp:44-90`):
  - SE and merged = **4**; SE/merged failing filters = 516;
  - mate 1 = 77; mate 2 = 141; failing mates = 589 and 653.
  - A "singleton" mate whose partner failed keeps **77/141** (`singleton_1/2`, `src/trimming.cpp:583-596`). If discarded reads are routed elsewhere with `--out-discarded`, that leaves a **lone mate** with 0x1 set.
  - Mates are queued consecutively (trimming.cpp:607-608); adjacency in single-file mode is inferred from code, not observed.
  - **Merged and plain SE reads cannot be distinguished in v3 BAM.** Both have flag 4, no FF-like tag, and no default name prefix. `--prefix-merged X` is opt-in (`src/userconfig.cpp:998-1000`, `trimming.cpp:520`).
  - Only `RG:Z` is added as an aux tag (serializer.cpp:289-292, 343-349). There is no `@SQ` and n_ref = 0 (`bam_header`, 301-309).

### 3.5 fastp

FASTQ only. Source: `data/fastp_readme/README.md:372-383, 441-448`.

- `-m/--merge` writes merged reads to `--merged_out`. The read **comment** gets `merged_<n1>_<n2>` (bases from R1 and R2), e.g. `@NB551106:9:H5Y5GBGX2:1:22306:18653:13119 1:N:0:GATCAG merged_150_15`. The tag is in the comment, so a reader that keeps only the first word loses it.
- `--include_unmerged` sends unmerged and unpaired reads to the same file, giving mixed single and paired data in one FASTQ. Whether mates are adjacent there is UNVERIFIED.
- `--stdin`/`--stdout` and `--interleaved_in` exist; stdout output is interleaved.

### 3.6 Ordering guarantees, summarised

| source | merged representation | pairs adjacent? | lone mates possible? |
|---|---|---|---|
| MPI raw BAM (basecaller, fastq2bam) | n/a (raw) | yes, R1 then R2, same QNAME | no |
| leeHom BAM | flag 4 (+0x200), `FF:i:2/3`, same QNAME | yes, input order kept | no (needs adjacent input) |
| AdapterRemoval v3 BAM | flag 4, no tag | yes (same chunk, consecutive; from code) | yes, with `--out-discarded`: 77/141 records without partner |
| leeHom / AR v2 / fastp FASTQ | separate file, or `M_`/`MT_`/`merged_*` in the name/comment | separate R1/R2 files in the same order; interleaved if requested | AR v2 singletons file |
| coordinate-sorted aligned BAM (re-mapping) | flags vary | **no** | yes: needs `samtools collate`/`sort -n` or buffering |

### 3.7 bwa aln BAM input (`-b -0/-1/-2`) in bwa 0.7.17

- **Options** (`bwtaln.c:259-262, 297-300`; mode bits `bwtaln.h:99-102`): `-b` means the input is BAM. `-0` takes "single-end reads only", `-1` the first read of a pair, `-2` the second. With no selector all reads are taken (`bwtaln.c:145-157`).
- **Selection** in `bwa_read_bam` (`bwaseqio.c:93-145`):
  - `-1` tests `flag & BAM_FREAD1`; `-2` tests `flag & BAM_FREAD2`; `-0` tests `!(READ1) && !(READ2)`. 0x1 is **not** checked (line 109).
  - A record with 0x10 set is reversed back (line 124).
  - Qualities become `min(q+33, 126)`.
  - **Every aux tag is dropped:** only name, sequence and quality are kept.
  - The header is read and discarded (bwaseqio.c:25-37).
- **Mixed BAM workflow:**
  ```
  bwa aln -b -0 ref in.bam > se.sai
  bwa aln -b -1 ref in.bam > r1.sai
  bwa aln -b -2 ref in.bam > r2.sai
  bwa samse ref se.sai in.bam
  bwa sampe ref r1.sai r2.sai in.bam in.bam
  ```
  `samse`/`sampe` read the stored `gap_opt_t` from the `.sai`, so they re-read the BAM with the same selection (`bwase.c:533`, `bwape.c:658-662`).
  - The read file is read **at least twice**, which does not work with a one-shot pipe or file descriptor.
  - `sampe` aborts on "paired reads have different names" (`bwape.c:709`). A lone mate (e.g. AR3 `singleton_1`) desynchronises the -1 and -2 streams and kills the run.
  - Output is SAM without XI/YI/XJ/YJ/FF/RG.
- **stdin:** `-` is accepted for FASTQ via `err_xzopen_core` (`utils.c:75-83`), and BAM goes through gzopen (`bamlite.h:13-21`).

### 3.8 network-aware-bwa `bwa bam2bam` (MPI-EVA)

Source: README.md, `bam2bam.txt`. Unmaintained since 2017; needs ZeroMQ.

- **Single pass, BAM in and BAM out.** It handles "both single ended and paired end reads automatically", and distributes work over threads or network workers (`-t`, `-p PORT`, `bwa worker`).
- **Reading** (`bwaseqio.c:345-405`, `read_bam_pair_core`):
  - A record without 0x1 is a singleton (merged or SE).
  - A record with 0x1 must be followed by its mate with the **same QNAME**. Flags must be exactly {0x1|0x40, 0x1|0x80} in either order; reversed order is swapped (357-363).
  - A name mismatch or a premature EOF is an error, unless `--broken-input`, which **discards lone mates** (377-402, usage at `bam2bam.c:2039`).
  - QC-fail is made symmetric within a pair (485-489).
  - `--drop-aligned` skips records that are already mapped (466-473). `--skip-duplicates` skips 0x400 records (`bam2bam.c:595-603`).
- **Output keeps the original record.** It updates flags and position in place, so QNAME, QC flag and all other aux tags (XI, YI, XJ, YJ, RG, FF, ZQ, ...) survive.
  - It first erases `AM NM CM SM MD X0 X1 XA XC XG XM XN XO XT YQ` (`erase_unwanted_tags`, `bwaseqio.c:413-464`).
  - It then writes XT, NM (CM in colour space), XN, SM, AM, X0, X1, XM, XO, XG, MD and XA as in samse/sampe (`bam2bam.c:508-571`).
  - Flags cleared or set are listed at 425-456.
- **Header:** `@HD VN:1.4`, a new `@PG` chained to the input's last PG with `PP:`, `@SQ` from the index, then every input header line except @HD and @SQ, so @RG and @PG survive (`bam2bam.c:161-198`).
- **Insert size:** estimated **per read group** in a first pass; mates are rescued in a second pass (`bam2bam.txt`).
- **Name clash:** its `-0/-1/-2` mean "resume from sai files", not bwa aln's read selectors (`bam2bam.c:2040`).

### 3.9 Recommendations for BreWeRY's input layer

1. **Input sources.** Accept BAM, uncompressed BAM, SAM, FASTQ, FASTQ.gz, interleaved FASTQ and separate R1/R2 FASTQ, all from a path, `-`, `/dev/fd/N` or a pipe.
   - Read everything in one pass. Never re-open the input; this is a direct improvement over the `samse`/`sampe` re-read.
   - Detect the format from magic bytes: BGZF/gzip, `BAM\1`, `@`.
2. **BAM record grouping.**
   - A record without 0x1 is a single (merged, trimmed or SE).
   - A record with 0x1 pairs with the next record if the QNAMEs match and its 0x40/0x80 is complementary.
   - Lone mates are treated as singles with a warning counter, matching `--broken-input` but without dropping them. Optionally provide strict mode.
   - Allow name-insensitive pairing only for interleaved FASTQ.
3. **Read-type classification for the damage model:**
   - BAM: `FF` bit 1 or 0 on an unpaired record means both ends are known;
   - names: `M_`/`MT_`/`T_` prefixes;
   - comments: fastp `merged_\d+_\d+`;
   - otherwise unpaired means 5' end only, and paired means each mate's 5' end.
   - Expose a switch for "single-stranded library" (C→T at both ends) versus "double-stranded".
4. **Output.**
   - Carry each input record's aux tags through: at least `XI YI XJ YJ RG FF ZQ RX QX BC`, and in practice everything except the bwa alignment tags erased by network-aware-bwa.
   - Copy the input header's @RG and @PG lines.
   - Preserve 0x200 and 0x400.
   - Keep record order, as network-aware-bwa does with its `recno`.
   - Write bwa-compatible tags (XT, NM, MD, X0, X1, XM, XO, XG, XA) so BreWeRY drops into existing aDNA pipelines and can be compared with bwa.
5. **Empty headers.** Handle `l_text = 0` and `n_ref = 0` (MPI raw BAM, AR3 BAM). Handle missing qualities (`0xff`): bwa maps these to `min(q+33,126)`.

---

## 4. gargammel for benchmarking, and lighter alternatives

### 4.1 gargammel (the user's simulator)

- **Programs** (README "Overview"):
  - `fragSim` draws fragments with a length distribution (`-l`, `-s` file of lengths, `-f` length-frequency file, or `--loc/--scale` log-normal; `--circ` for circular chromosomes);
  - `deamSim` applies damage;
  - `adptSim` adds adapters and splits into mates (`-artp` paired, `-arts` single);
  - a patched `art_illumina` adds Illumina errors and qualities (`-ss HS25 -amp -na [-p] -l RL -c 1`).
  - `gargammel.pl` drives all of these for a mix of `endo/`, `cont/` and `bact/` sources (`--comp e,c,b`, `-n` or `-c`).
- **Damage options:**
  - Briggs `-damage v,l,d,s`. Briggs' Neandertal estimates are `0.024,0.36,0.0097,0.68`, giving about 21-22% C→T at the first base. Versions ≤1.1.4 doubled this; `-damagelegacy` reproduces the old behaviour.
  - mapDamage `misincorporation.txt` (`-mapdamage file single|double`).
  - Matrix files (`-matfile prefix` reading `prefix5.dat`/`prefix3.dat`).
  - deamSim `-profile prefix` reading `prefix5p.prof`/`prefix3p.prof`. This is the same format as SAFARI and bam2prof. `gargammel.pl` itself does not accept `.prof`.
  - Methylation-aware matrices.
- **Truth labels:**
  - fragSim deflines are `chr:strand:start:end:length[_N]` (`src/fragSim.cpp:1489,1498`; the exact base, 0 or 1, is UNVERIFIED).
  - `deamSim -name` appends `_DEAM:<positions>`, or the BAM tag `XD:Z` (`src/deamSim.cpp:2074-2095`).
  - Intermediate files `.e.fa.gz` (fragments), `_d.fa.gz` (damaged) and `_a.fa.gz` (amplicons) let you diff out the exact deaminated bases (README "Keeping the intermediate files with tee").
- **Reproducibility:** `--seed` gives byte-identical output on the same machine and toolchain.
- **Indels:** ART indel rates were realised correctly from 1.1.5 onward (about 1 indel per 80 reads at 75 bp); `--noindel` turns them off.
- **Output:** `<prefix>_s1.fq.gz` and `<prefix>_s2.fq.gz` (or `_s.fq.gz`). Adapters are present, so the reads must go through leeHom/AR (`--ancientdna`) to obtain merged plus unmerged inputs. This is how SAFARI's benchmark did it.
- **Example data:** the README describes `examples_damage_inserts/` with 7 empirical samples (`.5p.prof`, `.3p.prof`, `.isize.gz`). That directory is **not present** in commit 4fc10b7 (`git ls-tree` finds nothing), so treat it as UNVERIFIED.
- **Local status:** gargammel, ART, leeHom, AdapterRemoval, fastp and NGSNGS are not installed. Available locally: bwa 0.7.17, samtools 1.10 and wgsim 1.10. GSL headers exist (`/usr/include/gsl`). `make` in the gargammel clone would download bamtools and ART. Building it is a user decision; I did not build it, per the rule not to execute code from clones.

### 4.2 Lighter options for development loops

1. **`fragSim | deamSim` only, no adapters and no ART.** The output is a FASTA of "perfectly merged" damaged fragments with true coordinates in the defline. Turn it into FASTQ with constant qualities. This is the fastest loop for mapping accuracy and speed on merged reads, which are the dominant aDNA read type.
2. **The full one-liner from the gargammel README** (`fragSim | deamSim | adptSim | art_illumina`) followed by leeHom (`-fqo`) or leeHom BAM mode. This is the realistic loop for the mixed merged plus paired input path.
3. **NGSNGS** (Henriksen, Zhao, Korneliussen, *Bioinformatics* 2023, doi:10.1093/bioinformatics/btad041; https://github.com/RAHenriksen/NGSNGS):
   - multithreaded;
   - Briggs damage `-m Illumina,nv,lambda,delta_s,delta_d`;
   - SE or PE; output fa, fq, sam, bam or cram;
   - truth in the read ID: `T<thr>_RID<id>_S<strand>_<chr>:<start>-<end>_length:<L>_mod<deam,mm,indel,seqerr>` (`data/ngsngs_readme/README.md:319-336`).
   - Note the **parameter order differs** from gargammel's `v,l,d,s`.
   - Needs htslib with `bam_set1`, which is newer than system htslib 1.10, so the vendored htslib is required (UNVERIFIED whether it builds here).
4. **wgsim plus a small in-repo damage injector.** wgsim is already installed. Writing our own C→T/G→A injector from a `.prof` profile (Python or C in `tools/`) gives a zero-dependency smoke test, but it is not a substitute for gargammel in the final benchmarks.
5. **Real data for I/O tests:** `third_party/leeHom/testData/rawAncientDNA.bam` (MPI raw BAM, Section 3.1) and `third_party/SAFARI/test/SAFARI/reads.fq.gz`.

Suggested benchmark matrix, mirroring SAFARI so results can be compared:

- damage {none, ds medium, ds high, ss}, using the J.1 matrices or `profs/*.prof`;
- lengths from an empirical distribution (Vindija/Chagyrskaya, or gargammel's `src/sizefreq.size.gz`) plus fixed 30/40/50/70 bp;
- references: rCRS for quick tests, then hg19/GRCh37 chr21 or the whole genome for realistic search-space size;
- bacterial and NuMT decoys;
- baseline `bwa aln -n 0.01 -o 2 -l 16500` with samse/sampe;
- metrics: sensitivity, specificity and F1 at a 50 bp tolerance (SAFARI's definitions), MAPQ calibration, wall time and peak RSS.

---

## 5. UNVERIFIED / not checked

- Whether SAFARI deduplicates rescued minimizers elsewhere (Section 1.6, last item).
- The coordinate base (0 or 1) and half-open convention in fragSim deflines.
- Mate adjacency in fastp `--include_unmerged` output, and AR3 single-file BAM ordering when multithreaded (inferred from code only).
- The gargammel `examples_damage_inserts/` directory described in the README (missing from the tree).
- The runtime behaviour of any tool here; nothing was built or executed.
- The RY-versus-DNA hit-count table (Section 2.2) is an analytic estimate under a uniform random genome. Real genomes have repeats and compositional bias.
- Whether NGSNGS builds against the htslib version we vendor.

## 6. Sources

- SAFARI journal paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC12693626/ (doi:10.1093/nargab/lqaf170); preprint https://www.biorxiv.org/content/10.1101/2024.08.12.607489 (PMC11482861).
- SAFARI supplement: via https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12693626/supplementaryFiles
- SAFARI code: https://github.com/grenaud/SAFARI. Benchmark Snakefile: https://github.com/JoshuaDanielRubin/SAFARI_paper_data/blob/main/linear_experiment/human_mito/Snakefile
- leeHom: https://github.com/grenaud/leeHom
- network-aware-bwa: https://github.com/mpieva/network-aware-bwa
- bwa 0.7.17: https://github.com/lh3/bwa (tag v0.7.17)
- biohazard (FF bits, FASTQ conventions): https://hackage-content-origin.haskell.org/package/biohazard-2.0/candidate/src/Bio/Bam/Rec.hs , .../Bio/Bam/Fastq.hs , .../Bio/Bam/Rmdup.hs
- biohazard-tools: https://github.com/mpieva/biohazard-tools
- AdapterRemoval: https://adapterremoval.readthedocs.io/en/2.3.x/manpage.html ; https://adapterremoval.readthedocs.io/en/v3.0.1/input_and_output.html ; https://github.com/MikkelSchubert/adapterremoval
- fastp: https://github.com/OpenGene/fastp (README "merge paired-end reads")
- gargammel: https://github.com/grenaud/gargammel
- NGSNGS: https://github.com/RAHenriksen/NGSNGS ; https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9891242/
- Origin and use of `-n 0.01 -o 2 -l 16500` (context only): https://arxiv.org/pdf/1312.6639 (Lazaridis et al. 2014); https://elifesciences.org/articles/10005/peer-reviews ; Oliva et al. benchmark https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8717315/

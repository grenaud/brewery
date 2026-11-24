# BreWeRY design (draft v0.1, 2026-10-21)

BreWeRY is a `bwa aln`-style aligner for ancient DNA. Its FM-index is built over the RY alphabet
(A,G → R; C,T → Y), so C→T and G→A deamination is invisible to the index search. Hits are then
checked in DNA space against the 2-bit reference, where damage-compatible substitutions are scored with a
damage model instead of as ordinary mismatches.

Research behind the decisions below is in `docs/research/`.

## 1. Requirements (decided with the user)

1. **More damaged hits than bwa.** BreWeRY should map what `bwa aln -n 0.01 -o 2 -l 16500` maps, plus
   the highly damaged fragments bwa misses because damage used up its difference budget. Exact bwa
   equivalence is not the goal. Missing a few bwa hits, for example reads with real mutations, is
   acceptable if rare (user, 2026-10-23). The exhaustive engine and `--bwa-compat` remain the
   reference for measuring such losses. Lossy speed-ups are allowed when their loss is measured: caps,
   smaller RY budgets, and long exact RY seeds, which are possible because damage does not break RY
   matches.
2. **Faster than that bwa command** (the long-term goal). SIMD and multithreading come after correctness.
3. **Everything goes through the RY index.** There is no DNA or 3-letter fallback index.
4. **Damage model:** the positional model of §5.6 (δ by read position, read type and library type,
   decaying from the molecule ends towards a floor). By default (since 2026-11-14) its three parameters
   are estimated from the input (`--damage auto`, §5.7). The fixed model (the default from 2026-11-11 to
   2026-11-14: `--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`, calibrated in CALIBRATION.md §7) is
   used when `--damage FLOAT`, `--damage-decay` or `--damage-floor` is given; `--damage 0.3` alone gives
   it. A single constant probability δ for C→T and G→A anywhere is `--damage-decay 0`. Ref T→read C and ref A→read G are never damage.
5. **Input:** BAM/SAM/FASTQ(.gz) read from a path, `-` or `/dev/fd/N` in a single pass. A single BAM can
   mix merged reads and paired-end reads. **Output:** SAM/BAM with bwa-style fields and tags, with the
   input's aux tags passed through.
6. C++17, GPLv3, vendored htslib, bwa code reused where it fits. Development uses rCRS, gargammel
   simulations and leeHom merging. Full-genome (hg38) work starts only after the user approves it,
   once mtDNA results are correct.
7. **hg38 targets** (when approved): reads from 25 bp must be fast, and index memory may be slightly
   above bwa's DNA index.

## 2. Pipeline

```
brewery index ref.fa            -> ref.fa.{pac,ann,amb}   (bwa-compatible, via bwa's bntseq)
                                   ref.fa.rybwt            (RY BWT + rank blocks)
                                   ref.fa.rysa             (sampled suffix array)
brewery aln [opts] ref.fa in1 [in2] > out.sam|bam    (single step: no .sai, so stdin/fd input works)
```

## 3. Index

**Text.** Let F be the forward reference after bwa's N handling (runs of N become random bases and are
recorded as holes in `.amb`, exactly as bwa does). The indexed text is
`T = RY(F) · RY(revcomp(F)) · $`, with length 2n+1. With RY codes R=0 and Y=1, the RY value is the low
bit of the 2-bit DNA code (A=0, C=1, G=2, T=3). Complementing a base flips the RY bit, so
`RY(revcomp(F)) = reverse(not RY(F))`.

**Same coordinates, different suffix order.** Text position i is the same in RY and DNA, but the RY
suffix array is a different permutation. The RY index therefore carries its own sampled SA. No DNA
FM-index is built; verification reads the 2-bit `.pac`.

**BWT + rank.** The BWT is a 1-bit-per-symbol bitvector (1 = Y). The `$` row (`primary`) stores 0 and is
corrected for in rank. It is stored in 64-byte cache-line blocks: a `uint64_t` count of Y symbols before
the block, followed by 448 BWT bits. `rank1(i)` costs one cache line: count + popcount of at most 7
words. `rank0(i) = i - rank1(i) - [primary < i]`. Ordering is `$ < R < Y`, with `C[R] = 1` and
`C[Y] = 1 + #R`. Extending an interval `[k,l)` by both symbols costs two rank queries, as in
`bwt_2occ4`.

**SA sampling.** SA values are sampled at rows `i % s == 0`, as in bwa. s is configurable; the default
is the densest power of 2 up to 32 whose samples fit in 64 MiB (1 for mtDNA, 16 for chr21, 32 for
hg38), with 16 suggested for hg38 at about 3.2 GB of samples. `locate` walks LF to a sampled row, and
each LF step is a single rank query because the alphabet is binary. Locate is RY's bottleneck on large
genomes (`fast_search.md` §4.1, §6). Text-position sampling gains nothing at equal memory and was
dropped. Batched, prefetched locate walks are about 5x faster per step.

**Construction.** For 2n+1 < 2^31 (rCRS, bacteria, chromosomes), use SA-IS (bwa's `is.c`, MIT) on the
byte-per-symbol RY text, then derive the BWT and SA samples. For human-size genomes (6.2e9 symbols;
a full 64-bit SA would need 50 GB) there are two options for phase 3: bwa's `bwt_gen` fed a text that
only uses symbols 0 and 1, then `bwt_cal_sa`-style sampling from the BWT; or a dedicated binary-alphabet
BWT construction. Estimated human index size: RY BWT ≈ 0.9 GB, SA samples at s=32 ≈ 1.6 GB (64-bit),
`.pac` ≈ 0.8 GB.

**Strand/coordinates.** These follow `bwa_sa2pos` exactly (spec §1.6; `Reference::sa_to_fwd`).
* Candidates that cross the F/RC junction are rejected, as bwa leaves such reads unmapped.
* Candidates that cross a contig end are rejected. bwa prints them with flag 0x4.
* Candidates over reference N holes are **not** rejected. As in bwa (and the oracle), they are scored
  against the `.pac`'s pseudo-random bases and reported with XN.

## 4. Search: a port of `bwt_match_gap` to RY

Contract: `src/align/ry_search.hpp`. Spec: `docs/research/bwa_aln_spec.md` §3, §3.12.

The read is encoded as 2-bit DNA plus N=4. As in bwa, the search string is `S = revcomp(read)`.
S is searched backward in BWT(T) using its RY image (`code & 1`; N stays N). A hit in the rc(F) half
is a forward-strand read (spec §1.6). Because T contains both strands, one search finds hits on both
strands. The following were settled from the spec:

* **Reporting window.** bwa reports this window, not every hit:
  `{score ≤ s* + s_mm and diffs ≤ min(D, d*+1)}`, with top2b applied when more than `-R` hits share
  the best score. BreWeRY reproduces the window in DNA space.
  * d* is taken as the **max** diffs over best-score DNA hits. bwa's own d* depends on LIFO order, so
    the max gives a window that contains bwa's.
  * top2b: stop once the popped RY score exceeds s* while more than `-R` occurrences sit at s*.
* **Not ported:** `gap_shadow`, a heuristic that can lose loci; duplicate loci are merged after
  verification instead. The `max_entries` abort is kept only as a reported safety cap.
* **Text mode** (implemented; on with `--bwa-compat` or an SA interval ≤ 4): once an entry's SA
  interval is a single row, the search locates it and continues on the 2-bit text, counting the
  transitions that count against the budget, and the D array's segments also break once none of the
  rows of a small interval (at most 64/s rows) still matches in DNA. In RY a read
  whose damage exceeds bwa's budget looks almost exact, so without this it is searched to the full RY
  budget; with it, it is pruned as bwa's DNA D array prunes it (7-10x faster on damaged sets in compat
  mode). It never changes a result. With the default scoring damage is free, and the extra locates pay
  only when they are cheap: on rCRS (s = 1) text mode saves 25-45% of the CPU time, on chr21 (s = 16)
  it costs more than it saves (docs/STATUS.md).
* **Seed rule (`-l/-k`)** is applied to RY differences, which is a relaxation. aDNA runs use
  `-l 16500` anyway.
* **BWT construction:** bwa's `is` and `bwt_gen` build a binary {0,1} text unchanged (verified,
  spec §1.7). hg38 RY takes 56 min and 1.75 GB RSS.

* **D array (`bwt_cal_width`):** a lower bound on the differences needed for each remaining prefix.
  Forward extension of `P[0..j]` is computed as backward extension of `revcomp(P[0..j])`, which is valid
  because T is reverse-complement closed. So one BWT is enough, as in bwa 0.6+. The RY bound is weaker
  than the DNA bound but still admissible.
* **State:** the same as bwa's `gap_entry_t`: i, [k,l), n_mm, n_gapo, n_gape, n_ins, n_del, state M/I/D,
  last_diff_pos. Entries are kept in a bucket priority queue keyed by score.
* **Transitions:** the same as bwa. A mismatch has exactly one alternative symbol, the other RY letter;
  an N in the read is a mismatch against both. A deletion branches over {R,Y}. The `-i` (no indel near the
  ends), `-d` (`max_del_occ`), `-e`/GAPE mode, `-o` (max gap opens) and seed (`-l/-k`) rules are applied
  exactly as bwa applies them.
* **Budgets (Step 1, 2026-11-06).** Two budgets apply to every search path:
  * the DNA budget `D = bwa_cal_maxdiff(L, 0.02, -n)`, bwa's, on the differences the path counts
    (RY mismatches and gaps, plus the transitions text mode counts or row mode folds), which DNA
    acceptance (§5.4) also uses unchanged;
  * the **RY budget** `k_RY = min(D, bwa_cal_maxdiff(L, E, -n))` on the RY differences alone
    (transversions, read Ns, gap opens and, in GAPE mode, extensions), with `E = --ry-err`
    (default 0.005: `k_RY` = 1 below 30 bp, 2 for 30-87 bp, 3 for 88-164 bp; chosen on chr1 in
    STATUS.md §6.6) or a fixed `--ry-maxdiff K`. It is pruned with the RY D array
    (`bwt_cal_width`), and the window prune `min(D, d*+1)` is further capped by it.

  A DNA alignment is therefore found iff its RY projection has at most `k_RY` differences (and it
  fits D and bwa's other rules). The verifier and the oracle apply the same limit (`accept()`
  and the banded DP take `ry_max_diff`; ORACLE.md P5), so exact equality validation still holds.
  In RY, damage and every other transition are invisible: real reads rarely need more than 1-2
  RY differences, while the backtracking cost grows steeply with the budget, above all for the
  unmappable reads that are searched to it. `E = 0.02` gives `k_RY = D`, the old exhaustive
  search, whose space contains bwa's (transitions vanish in RY); `--bwa-compat` keeps it unless
  an `--ry-*` option is given. The mate rescue (Smith-Waterman, §7) is not limited by `k_RY`.
  Reads lost to the budget are bwa hits with more than `k_RY` transversions/indels: rare for
  ancient DNA against its own species, but a divergent reference (another species, a distant
  haplogroup, a bacterial genus) needs a larger budget (STATUS.md §6.6, "Choosing --ry-err").
* **Score units:** bwa penalties multiplied by 10 internally (s_mm=30, s_gapo=110, s_gape=40 by
  default), so a damage penalty can sit between 0 and s_mm.
* **RY score r is a lower bound on the DNA score S**, defined in §5.
* **Stopping:**
  * Pop states in increasing r. Stop when the popped r exceeds `best_S + s_mm`, where best_S is the best
    DNA-verified score so far. This is the RY analogue of bwa's top2 rule, and it is admissible: no
    unpopped state can yield a hit within one mismatch of the best.
  * Also stop when the count of best-scoring hits exceeds `-R` (as bwa does), or the queue exceeds
    `max_entries`.
  * Verification is interleaved with the search, so best_S tightens as the search runs. A typical damaged
    endogenous read (0 transversions) stops after exploring the r ≤ best_S + s_mm region: roughly an RY
    exact search plus a 1-transversion search.
* **Seed search (Step 2, `--search`, default `auto`; `src/align/scheme_search.hpp`).** Damage never
  breaks an RY match, so an alignment with at most `e` RY differences leaves at least one of `e + 1`
  pieces of S exactly matched (pigeonhole). The seed search runs strata `e = 0..min(k_RY, D)`; stratum
  `e` cuts S into `e + 1` pieces, matches piece `i` exactly on the bidirectional RY index (FMD: T =
  F.rc(F) is reverse-complement closed and RY complement is `1 - x`, so the rows of rc(W) are an
  interval of the same index; one `occ2` call per extension), extends the alignment to the right end
  of S and then to S[0] with mismatches, insertions and deletions under bwa's rules (gap opens and
  extensions, no I next to D, `-i`/`-L` end margins, no deletion before S[0]), and skips alignments
  in which a lower piece is exact (Columba-style redundancy elimination: every alignment is
  enumerated once). Each locus (SA interval, n_ins, n_del) keeps the Pareto set of its (RY score,
  RY differences) and is delivered in score order once the strata guarantee nothing cheaper can
  follow, under the same window, d* and top2b rules as the backtracking search. It enumerates
  exactly the backtracking search's admissible set and hands the verifier the same candidates, so
  the output is identical (unit tests against the brute-force oracle and RySearcher; byte-identical
  records on every rCRS set, chr21 and chr1, STATUS.md §6.7). `auto` uses it except with `-e`, an
  active `-l` seed, `--hi-rows` (row mode is a filter of the backtracking queue) or `--bwa-compat`
  (text mode with counted transitions prunes damaged reads in DNA during the backtracking, which the
  seed search cannot: on damaged rCRS sets it was up to 35x slower), where backtracking runs; `--search backtrack` forces the port of `bwt_match_gap`, which stays the
  reference. Text mode does not apply to the seed search (it is a lossless filter; the verifier
  rejects the same rows). Exceptions to the identity: `--max-verify` (its sampling depends on the order of
  equal-score hits, which differs between the engines), and `-m`: the seed search aborts after 16 nodes
  per `-m` entry, which on RY-homopolymer references (gap placements multiply) can be reached where the
  backtracking search completes; there it is also slower than backtracking. A zero penalty (`-M 0`, `-O 0`
  or `-E 0`) disables the strata's early delivery and stops, correct but slower. Lossy piece layouts (`--seed-min-len`, `--seed-fixed`) and extra pieces
  (`--seed-extra`) are measured in [SEEDS.md](SEEDS.md); they are off by default.

## 5. Verification in DNA space

For each RY hit (SA interval and path counters):

1. **Locate** each row's text position. Every row is verified by default.
   * **Batched locate (Step 3):** the rows of a hit are located 64 at a time with 16 interleaved LF walks
     (`RyIndex::sa_batch`), each lane prefetching the rank block of its next step, so the cache misses of
     the walks overlap; they are then verified in row order (results unchanged).
   * A uniform sampling cap is **lossy**. On hg38, a 5000-candidate cap would leave 0.9–3.5% of
     bwa-mapped endogenous reads unmapped (`fast_search.md` §4.5), which breaks the superset
     requirement.
   * **Lossless early stop (Step 3, default; `--full-counts` turns it off):** the search delivers hits in
     RY-score order and a row's RY score bounds its DNA score from below, so once the next unverified
     hit's RY score is at least the best DNA score s*, no candidate can beat s*. A read then stops
     verifying (checked before every hit and after every locate batch) once its MAPQ is settled at 0 and
     nothing printed but X0/X1 can change: c1 ≥ 2 with c1 > `--xa-hits` + 1 (no XA), or c1 = 1 with
     `approx_mapq(1, c2) = 0` (about 180 window loci) and fewer than D window differences at the best
     locus (so no equal-score representative can reach bwa's `n_mm == D → 25` case). Not for pair mates
     with at most `--max-pair-occ` occurrences (sampe pairs every hit), with `-N` or `--bwa-compat`.
     X0/X1 of a stopped read are the counts verified so far, and its primary is picked among the best
     loci found.
   * `--max-verify` stays only as an explicit, flagged, lossy option. It is never reached on rCRS.
2. **Compare to the reference.**
   * Ungapped hits: compare the read to `pac[p, p+L)`. With `x = ref ^ read` on 2-bit codes:
     * `x == 0`: match.
     * `x == 2`: transition. It is damage-compatible iff ref is C (C→T) or G (G→A); ref T→C and A→G
       are non-damage transitions.
     * `x ∈ {1,3}`: transversion.
     * N in the read: non-damage mismatch, as in bwa.

     This is branch-free: the read is packed once per read in both orientations (`PackedRead`) and
     compared 32 bases per word against `Reference::word32` (XOR, lane masks, popcount; Step 3).
   * The MD string, NM and the reference-N count of an alignment are computed only for the alignments
     that are printed (`VerifyParams::with_md` off, `Verifier::fill_md`; Step 3): building MD for every
     verified candidate had been the largest single cost of verification.
   * Gapped hits: banded semi-global alignment (read global, reference local) in a window around p.
     Band = max gap length; affine gaps; damage-aware substitution costs. This takes the role of
     `bwa_refine_gapped`.
3. **Score:**
   `S = s_mm·n_other_mm + s_dmg·d + s_gapo·n_gapo + s_gape·n_gape`.
   * d counts damage-compatible substitutions.
   * n_other_mm counts transversions + non-damage transitions + N.
   * `s_dmg = round(−10·log10(δ))` in internal ×10 units, i.e. phred-scaled. δ=0.3 gives s_dmg=5;
     s_mm=30 corresponds to bwa's 3.
   * Because {C→T, G→A} in reference orientation is closed under reverse complement, the constant-δ model
     needs no strand bookkeeping. The positional model (§5.6) classifies in read orientation.
4. **Accept** if either rule holds. Both are O(1) table lookups precomputed per read length:
   * (a) `n_other + d ≤ k` (bwa's own rule, with n_other = n_other_mm + n_gapo + n_gape in GAPE mode).
     This guarantees the superset property (with `k_RY = D`; a smaller RY budget trades it, §4).
   * (b) `n_other ≤ k` and `d ≤ d_max(m)`, where m = number of damageable reference sites in the
     alignment (ref C aligned to read C/T, ref G aligned to read G/A). `d_max(m)` is the smallest x
     with `P(Binomial(m, δ) > x) < fnr`. This is the binomial analogue of `bwa_cal_maxdiff`'s Poisson
     tail and uses the same `-n` threshold. It is the "quick likelihood" and the rule that rescues highly
     damaged fragments.

   Both rules also require the alignment's RY differences to fit `k_RY` (§4).

   Optional calibration tests on rule (b) (`--dmg-*`, off by default; `DamageRule` in scoring.hpp,
   docs/CALIBRATION.md): a separate tail for `d_max` (`--dmg-fnr`), a minimum read length, a minimum of
   `m − d` matched read C/G bases, and a multiple-testing test `N · p(d, m) ≤ α` with `N` the read's
   RY-identical loci and `p` the chance that a random one passes as well; `--dmg-mapq` caps the MAPQ of
   rule-(b)-only primaries at `phred(1 − exp(−N p))`. All are monotone in `(d, m)`, so the verifier's
   Pareto DP stays exact.
5. Duplicates (the same strand and position reached by several RY paths) are merged, keeping the best S.

### 5.6 Positional damage model (`--damage-decay`, 2026-11-11)

The fixed default model since 2026-11-11 (`--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`, chosen on
the hg38 chr1 sets and checked on hg38, CALIBRATION.md §7). It was the default of `brewery aln` until
2026-11-14; since then the default estimates the three parameters from the input (§5.7), and the fixed
model is used when `--damage FLOAT`, `--damage-decay` or `--damage-floor` is given, with the values given
and these defaults for the others (`--damage 0.3` alone: the fixed default model). It is also the
provisional model of the estimate. `--damage-decay 0` gives the constant model
above (the same code path and output as before the positional model existed). With
`--damage-decay λ > 0`:

* **Rate by distance.** A damage-compatible substitution at distance x from the molecule end where
  its type is raised has rate `f(x) = floor + (δ_end − floor)·(1 − λ)^x`, with `δ_end = --damage`
  and `floor = --damage-floor` (default 0.1); elsewhere the rate is `floor`. `λ = 1` raises only
  the terminal base. Computed as written (`std::pow`, `-ffp-contract=off`), so the oracle's
  independent code gives the same doubles.
* **Read orientation.** Every site is classified in read orientation (5'→3' as sequenced): the
  verifier maps a forward-strand offset k of a reverse-strand hit to read position L−1−k and
  complements the base; the banded DP and the oracle already work in read orientation. A
  damageable site whose read base is C/T is a **C→T site** (target C), one whose read base is A/G
  a **G→A site** (target G). Position i of a read of length L as sequenced (`-q` trims bases,
  not the molecule: a trimmed read keeps the curves of its full length, so its 3' curve still
  starts at its last sequenced base):

  | read type (from `ReadKind`) | library | C→T rate | G→A rate |
  |---|---|---|---|
  | merged, adapter-trimmed and plain single-end reads (both molecule ends) | ds | f(i) | f(L−1−i) |
  | same | ss (`--ss-library`) | f(min(i, L−1−i)) | floor |
  | mate 1 or mate 2 of a pair, and lone mates (only their own 5' end is a molecule end) | ds | f(i) | floor |
  | mate 1 | ss | f(i) | floor |
  | mate 2 (the copy strand, read from the molecule's 3' end) | ss | floor | f(i) |

  The read type comes from the input: BAM flags (0x40/0x80 without 0x1 make a lone mate),
  `-p` / two FASTQ files (mates), and the merged/trimmed name prefixes. A plain single-end FASTQ
  record is a both-ends read even when its name ends in `/1` or `/2` (the suffix is stripped for
  output only): single-end aDNA reads are normally adapter-trimmed through the molecule's 3' end.
  An R1-only file of a paired library should be given as BAM with its flags, or the 3' G→A boost
  treated as known to be wrong for it.

* **Score.** A damage event at read position i costs `min(s_mm, round(−10·log10 δ(i)))` (internal
  units; δ = 0.3 → 5, 0.01 → 20, below 0.001 → 30 = s_mm). Non-damage differences are scored as
  before, so S = s_mm·n_other_mm + Σ cost(i) + gaps (`DiffCounts::dmg_score`). The RY search is
  unchanged (its RY score is still a lower bound: damage costs ≥ 0).
* **Rule (b).** `d ≤ d_max(m)` becomes the Poisson-binomial tail over the alignment's own
  damageable sites: accepted iff `n_other ≤ D` and `P(X ≥ d) ≥ fnr`, `X = Σ Bernoulli(δ(i))` over
  the sites, the same threshold as before (`--dmg-fnr`, else `-n`). The tail is the exact DP
  `T'[t] = T[t](1−δ) + T[t−1]δ` over the sites in increasing read position
  (`poisson_binomial_tail`, `pb_add_site`), truncated at d (the truncation does not change
  `T[t]` for t ≤ d). It is computed only when rule (a) fails and everything else of rule (b) holds
  (`rule_b_needs_tail`); a per-read cap `k_cap` (the largest d whose tail over *every* non-N read
  position is ≥ fnr) rejects larger d without it. With a flat rate (`floor = δ_end`) the tail is
  the binomial tail, i.e. the constant rule (unit test). The `--dmg-*` knobs keep their (d, m)
  tests; rule (a), the RY budget and the window are unchanged. The threshold from `-n` is bwa's C
  float (`rule_b_fnr`), in both models, as in the oracle.
* **MAPQ cap.** bwa's MAPQ counts loci in score classes (c1 at s*, c2 in the window). Per-position
  costs split loci that the constant model ties by as little as one unit: two loci differing only
  in whether a C→T sits at read position 3 or 4 cost 10 and 11 at λ = 0.3, a likelihood ratio of
  1.26, yet c1 = 1, c2 = 1 gives MAPQ 23. With the positional model the MAPQ is therefore capped by
  the phred-scaled posterior error of the best locus among the window loci:
  `q ≤ round(10·log10(1 + 1/R))`, `R = Σ 10^(−(S_w − s*)/10)` over the other window loci, S_w a
  locus's lowest in-window score (summed by S_w − s* in increasing order; the oracle computes the
  same sum). The near-tie above gets 4; a locus one mismatch worse (ΔS = 30) leaves bwa's value
  (cap 30 > 23). The cap only lowers MAPQ, and only when c1 = 1 and c2 > 0 (`report()`; test
  `align.engine.positional_mapq_near_ties`). The constant model is unchanged.
* **Gapped DP.** Substitution costs are per read row. The exact rule-(b) pass keeps, per cell, the
  Pareto set of labels (d, m, damage score, tail vector `P(X ≥ t)`, t ≤ k_cap) under componentwise
  dominance, which is exact because the tail recurrence is monotone in the tail vector (also in
  floating point: rounding is monotone). Labels record their predecessor, so the traceback follows
  the exact path; identical labels keep the first predecessor in the canonical traceback order, and
  ties at the end are resolved by comparing gap placements. A pre-check (fewest damage events of an
  alignment within the budget, a counting DP) rejects windows where that minimum exceeds k_cap and
  marks the cells the Pareto pass can skip. Before any DP, when rule (a) is out of reach (more than
  D unit differences), two bounds reject a window that rule (b) cannot accept: the unit-cost
  bound `d + n_other > D + k_cap` (bit-parallel), then one DP without counting layers with damage
  costing D+1 and every other difference 1, whose minimum must be at most `(D+1)·k_cap + D`
  (every alignment with `n_other ≤ D` and `d ≤ k_cap` is below it). Both are exact (unit tests
  against exhaustive enumeration). Insertions are not shifted left afterwards (that would
  move an aligned base to another read position and change its cost); deletions are.
* **Pairs.** The Smith-Waterman mate rescue keeps its single damage score (round(3·s_dmg/s_mm)
  from `--damage`); the rescued mate's YD counts are reported as before.
* **Oracle.** `tools/oracle` implements the same definition independently (ORACLE.md §2.4: labels
  carry the damage score and the set of damageable read positions; `--read-type`), and the
  validation `tools/validate/run_positional_validation.sh` compares BreWeRY with it on the rCRS
  sets (merged reads and lone mates).
* **What the tail does not see.** `P(X ≥ d)` counts events over *all* damageable sites, not which
  sites carry them: five floor-rate G→A at the 3' end of an ss merged read can still pass when the
  read's C sites near both ends carry high rates. Where the events sit enters the score (and so
  the choice between loci), not the acceptance (test `align.engine.positional_damage_read_types`
  derives its verdicts from the profile for that reason).
* **Status (2026-11-11).** Oracle equality (`compare.py --strict`) on all 24 runs of the
  validation (8 merged rCRS sets + 4 lone-mate sets × `--damage-decay 0.3` and `--damage 0.5
  --damage-decay 0.1 --damage-floor 0.03`). Cost: reads rule (b) now rejects send their gapped
  candidates through the counting pre-check and the Pareto pass; on rCRS vi_extreme merged reads
  (126k, `-t 8`) CPU 2.2 s (constant) → 29.8 s (`--damage-decay 0.3`), 13.9 s (`--damage 0.5
  --damage-decay 0.1 --damage-floor 0.03`); mapped 97,065 → 78,153 / 96,232 (mapped, not correct:
  the choice of λ, δ_end and floor is for calibration on chr1/hg38 with truth).
* **Review fixes (2026-11-11, after bb8b40a).** MAPQ cap (above); `-q` keeps the full-length curves;
  rule (b)'s `-n` threshold is a float in the engine as in the oracle; `--ss-library` /
  `--damage-floor` without `--damage-decay`, and the three options with `--bwa-compat`, log a
  warning that they are ignored; the two cheap rejection bounds above. Speed is in STATUS.md.

### 5.7 Estimated damage model (`--damage auto`, `--damage auto-const`; 2026-11-12, positional 2026-11-13, default 2026-11-14)

`--damage auto` aligns with the positional model (§5.6) at parameters (δ_end, λ, floor) estimated from
the input itself; `--damage auto-const` aligns with the constant model (§5, `--damage-decay 0`) at a rate
δ estimated from the input (this was `--damage auto` until 2026-11-13). Code:
`src/align/damage_auto.{hpp,cpp}`; the driver is `cli/aln_cmd.cpp`. Why the positional estimate: on
real libraries the C→T/G→A rate is 0.2-0.4 at the molecule ends and 0.005-0.03 inside, so one constant
rate underweights the ends, while the fixed positional default (0.3 / 0.1 / 0.1) has an interior rate far
above that of most libraries and lets contaminant reads align through interior C→T/G→A.

* **The default (2026-11-14).** Without a damage-model option `brewery aln` runs as with `--damage auto`
  (`DamageAutoOptions::by_default`, set in `parse_aln_command_line`). The rule:
  * a fixed model when `--damage FLOAT` (the last `--damage`), `--damage-decay` or `--damage-floor` is
    given: the fixed default model of §5.6 with the values given, exactly as before (`--damage 0.3`: the
    fixed default model; `--damage-floor 0.01`: 0.3 / 0.1 / 0.01; `--damage-decay 0`: the constant model at
    0.3); the `--damage-tol` / `--damage-est-*` options are then ignored with a warning;
  * no damage model with `--bwa-compat`, which turns the implicit estimate off silently (an explicit
    `--damage auto` or `auto-const` with it stays an error, as does an explicit `--damage auto` with
    `--damage-decay` / `--damage-floor`);
  * otherwise the estimate, with `--ss-library` (ss curves) and the `--damage-tol` / `--damage-est-*`
    options as for `--damage auto`; `--damage auto-const` keeps its meaning. The presets (`--adna`,
    `--fast`, `--sensitive`, `--bwa-defaults`) do not change the choice.

  The estimate is the same as with an explicit `--damage auto` (same records); only the reporting
  differs: the start line, the result line and `@PG DS` keep their `--damage auto: ` prefix and end with
  `; estimated by default (no --damage, --damage-decay or --damage-floor given)`, and too few informative
  reads in the whole input (the fallback below) is logged at the info level instead of as a warning, so
  that small inputs (tests, small samples) do not warn on every default run; their records are those of
  the fixed default model either way. A fixed model is logged as `fixed damage model: --damage E
  --damage-decay D --damage-floor F` (or `--damage E --damage-decay 0 (constant)`). Cost of the default
  (below): the first `--damage-est-max` (1,000,000) units are kept in memory, and an input with too few
  informative reads for a full iteration (fewer than 10,000 in the whole input, e.g. fewer than about
  60,000 merged reads at the 17% informative of the dev21 sets) is aligned twice
  (one pass for the estimate, then the final pass at the fixed default model); `--damage 0.3` avoids both.

* **Informative alignments** (both modes). The primaries of reads that are mapped, unique (XT:U,
  X0 = 1), MAPQ ≥ `--damage-est-mapq` (25) and not placed by the mate rescue (XT:M). Both mates of a
  pair count. `--damage-est-rule ab` (default) takes alignments accepted by rule (a) or (b);
  `--damage-est-rule a` only rule (a). A damageable site is an aligned reference C read as C/T or G
  read as G/A; a damage event is one whose read base differs (T, A).
* **Positional estimator (`--damage auto`).** Every damageable site of an informative alignment is
  counted, in read orientation, in the bin of its distance x from the molecule end where its
  substitution type is raised, exactly as the read's `DamageProfile` evaluates its rate
  (`DamageProfile::dist`: a site whose read base is C/T is a C→T site, A/G a G→A site; merged and
  single reads ds: C→T x = i, G→A x = L−1−i; `--ss-library`: C→T x = min(i, L−1−i), G→A flat; mates:
  C→T x = i, G→A flat; ss mate 2: G→A x = i, C→T flat; the table of §5.6). Bins x = 0 .. 1023 (longer
  distances in the last) and one flat bin (rate = floor). The reference base of each aligned read base
  comes from the primary's CIGAR and MD (forward reference orientation: a reverse-strand alignment's
  forward query position q is read position L−1−q, both bases complemented), the read bases from the
  read; positions are on the read as sequenced (the CIGAR includes the `-q` clip, so a trimmed read
  keeps the curves of its full length, as in §5.6). Sites at a reference or read N are skipped. MD is
  filled for every printed primary (`Engine::Impl::report()` and `moved_alignment()` call
  `Verifier::fill_md` before `set_alignment`), which is the path the estimation reads; the unit test
  `align.damage_auto.estimates_a_positional_model` checks, for every informative engine alignment, that
  the binned sites and events add up to its damageable sites and YD. The fit maximises the binomial
  log-likelihood

      ℓ(δ_end, λ, floor) = Σ_bins e_b log f(x_b) + (n_b − e_b) log(1 − f(x_b)),
      f(x) = floor + (δ_end − floor)(1 − λ)^x  (floor for the flat bin),

  with 0 ≤ floor ≤ δ_end ≤ 0.95 and λ on the grid 0.005, 0.010, ..., 0.950 (`fit_damage_curve`). For a
  fixed λ, f is linear in (δ_end, floor) and the binomial log-likelihood is concave in f, so ℓ is concave
  in (δ_end, floor) and coordinate ascent finds its maximum: the floor starts at the event rate of the
  interior sites (x ≥ 25 or flat; all sites if there are fewer than 500 of them); then, alternately, the
  best (λ, δ_end) for that floor (every grid λ, δ_end by golden-section search) and the best floor for
  that (λ, δ_end) (golden-section search), in the coordinates (floor, δ_end − floor) so that a floor that
  starts too high can come down without first lowering δ_end, until the floor moves by less than 1e-9.
  δ_end and floor are rounded to four decimals, λ is on the grid; the result is the double that
  `--damage E --damage-decay D --damage-floor F` with the printed values gives. Every site enters the
  likelihood at its own x (not only bins x < 25 plus an interior bin), so the floor is not biased by the
  tail of a slowly decaying curve. A fit takes about 0.13 s.
  * Recovery (`align.damage_auto.fit_recovers_the_curve`): expected counts from (0.30, 0.35, 0.01),
    (0.45, 0.2, 0.03), (0.1, 0.6, 0.002), (0.2, 0.05, 0) and (0.6, 0.9, 0.005) give the parameters back to
    1e-4 (λ exactly); counts sampled from 5,000 / 20,000 reads (ds and ss) are within the test's
    tolerances; a flat curve gives δ_end = floor; no events gives 0 / 0.
  * Sampling error (merged reads of the chr21 length distribution, 40 replicates; truth 0.30 / 0.35 /
    0.01): RMSE of δ_end 0.0188 / 0.0127 / 0.0095 / 0.0044 / 0.0040, λ 0.021 / 0.012 / 0.009 / 0.006 /
    0.004, floor 0.0006 / 0.0005 / 0.0003 / 0.0003 / 0.0002 at 1,000 / 2,000 / 5,000 / 10,000 / 20,000
    reads; two independent fits pass the convergence test below in 8% / 33% / 54% / 95% / 95% of the
    pairs (truth 0.25 / 0.5 / 0.02: 10% / 28% / 49% / 77% / 87%). Hence the larger default
    `--damage-est-min` of `--damage auto` (10,000; `--damage auto-const`: 2,000).
  * **Single-stranded libraries.** The model gives G→A sites of ss reads the floor, the same rate as
    interior C→T. A library without any G→A excess (as `bench/sim_adna.py --library ss` simulates: no
    G→A at all, interior C→T 0.01) therefore gets the site-weighted compromise: on the chr21 ss set the
    fit of the true bins is 0.2753 / 0.29 / 0.0039 for a simulated 0.30 / 0.35 / 0.01 (C→T only).
* **Constant estimator (`--damage auto-const`).** δ̂ = Σd / Σm over the informative alignments (d = YD,
  m = damageable sites, `AlnResult::n_damageable`). Rule (a) truncates d at D − n_other and is biased low
  when δ is high (synthetic constant-rate reads, `align.damage_auto.estimates_a_known_rate`: truth 0.15 →
  0.1063 with (a), 0.1507 with (a)+(b); truth 0.05 → 0.0488 / 0.0502). With (b) the acceptance itself
  depends on δ (d ≤ d_max(m) at the current rate), which is why the estimate is iterated to a fixed point.
  Gargammel check (review 2026-11-12, chr1_m15000, truth = Σ(CT+GA events) / Σ(C+G sites) of the
  endogenous merged reads in truth.tsv): vi_none 0 → (a)+(b) 0.0005, (a) 0.0003; vi_dhigh 0.0792 →
  0.0811 / 0.0725; vi_extreme 0.1366 → 0.1392 / 0.1097; vi_ssextreme 0.1357 (C→T 0.271, G→A 0) →
  0.1363 / 0.1074. (a)+(b) is within +0.003 of the truth (sequencing errors add a little); (a) alone is
  biased low by up to 0.027, so `ab` stays the default.
* **Iteration.** Start from the fixed default model (`--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`;
  auto-const: 0.3); align the next sub-chunks (4096 units) of the input at the current parameters until
  ≥ `--damage-est-min` informative reads (default 10,000 for auto, 2,000 for auto-const) have been seen at
  them; their estimate is the new setting (`Aligner::restart_with_damage(δ_end, λ, floor)`, λ = 0 for
  the constant model). The first iteration is **coarse** (2026-11-14): it stops after
  `--damage-est-first` informative reads (default `--damage-est-min` / 5, at least 2,000, at most
  `--damage-est-min`: 2,000 for auto, none for auto-const), since the provisional model is far from most
  samples and only a starting point is needed; a coarse iteration is never accepted as converged, so at
  least one full iteration follows. Small inputs skip it (review fix, 2026-11-14): when the coarse
  iteration has its reads and the whole estimation set, at its rate of informative reads, would hold
  fewer than `--damage-est-min`, no full iteration could follow, so the first iteration goes on as a
  full one at the provisional model (as without the coarse iteration) instead of adding a pass before
  the fallback. The set is pulled only as far as that full iteration would need; the decision depends
  only on the input and the options. The coarse iteration counts in the cap of 20 iterations and in the
  iterations of the logged result, which says so ("after 3 iterations, the first coarse, over ..."). Converged when the estimate of a full iteration is within the
  tolerance of the parameters its reads were aligned with (`DamageAutoOptions::converged`): auto-const |δ̂ − δ| < `--damage-tol` (0.01); auto
  max_x |f̂(x) − f(x)| < `--damage-tol` over x = 0 .. 1023 (x = 0 is the end rate, large x the floor; the
  curve, not the parameters, since different (δ_end, λ) can give nearly the same curve) **and**
  |floor̂ − floor| < `--damage-tol` / 10. The floor gets the tighter tolerance because it applies to most
  sites (every site past the first few bases) and its typical values (0.005-0.03) are of the order of
  `--damage-tol` itself: a 0.01 change at floor 0.01 doubles the rate and moves the cost of an interior
  event by 3 phred units. With 10,000 informative reads its sampling error is about 0.0003 (above), so
  0.001 is reachable. The units used are the first `--damage-est-max` (1,000,000) of the input; if an
  iteration needs more, they are walked again from the start (a small input converges on all of its
  reads), never counting a unit twice in one iteration. At most 20 iterations (then the last estimate,
  with a warning). If a whole pass at one setting has too few informative reads before any full
  iteration completed, the provisional parameters are kept, with a warning (the coarse estimate is never
  the result: on the chr1 dev sets, 5,700 informative reads, it changed the records with mixed accuracy).
  **The result** on convergence is the parameters the last iteration was *aligned with* (its estimate is
  within the tolerance of them by definition), so that its alignments can be kept (below).
* **One model for every read.** The input may be a stream (stdin, fd), so every batch read during the
  estimation is kept in memory; then the engine is restarted with the final parameters (scoring,
  verifier scores, damage budget, damage model, rescue matrix; the insert-size model and the statistics
  are reset) and all batches are aligned from the first, with their original boundaries, except the
  units whose alignment was kept from the converged iteration (next item).
* **Reuse of the converged iteration (2026-11-14).** The results of the current iteration's units are
  kept (by estimation-set position; at most `--damage-est-max`, of one iteration only) and, on
  convergence, written as they are, since they were aligned at the final parameters. This is exact
  because the result of an unpaired unit (single, merged, lone mate) depends only on the read, the
  options and the damage parameters: `Engine::Impl::align_read` resets every per-read field of its
  worker (loci, locus map, gapped rejects, the searchers' queues and counters) and seeds the worker's
  RNG from the read name; the verifier, banded aligner and pairing code keep only `thread_local`
  scratch buffers cleared before use; the search parameters do not depend on the damage model
  (`restart_with_damage` recomputes everything that does). The batch-dependent state is the
  insert-size model of **pairs** (`--bwa-compat`: inferred per batch from the batch's pairs, falling back
  to the previous batch's; otherwise the molecule lengths of merged reads and pairs pooled over the
  batches so far, §7.1; pairing and the mate rescue use it), so pairs are never kept: in an iteration
  that may be reused, each sub-chunk's pairs are aligned in their own call, after its unpaired units,
  with the engine statistics off (`Aligner::count_statistics`; same results, since the pool then holds
  the sub-chunk's merged reads too), and for the output the units without a kept result are aligned in
  a sub-batch of their input batch that holds all of its pairs in order, with the molecule lengths of
  its kept merged reads (`Aligner::add_molecule_lengths`; a batch without pairs or merged reads leaves
  the insert-size state alone), so pairs get the insert-size models of the plain run. The engine statistics count every output read once: the aligner is
  restarted before every iteration, so at convergence it holds exactly the statistics of the kept
  units, and the final restart keeps them (`restart_with_damage(..., keep_statistics)`). The coarse
  iteration is never kept (it cannot converge).
  The output therefore equals a plain run with `--damage E --damage-decay D --damage-floor F`
  (auto-const: `--damage E --damage-decay 0`) at the printed parameters, record for record and in the
  engine statistics (`cli.damage_auto` checks this for merged reads, pairs, single reads and pairs in
  one input, ss reads, stdin, `-t`, `--batch-size`, a coarse first iteration, both modes;
  `align.damage_auto.reuses_the_converged_iteration` the kept results; `align.damage_auto.restart_*` checks the
  restarted engine against fresh engines for both models and between them). The estimate depends only on
  the input and the options (sub-chunks at fixed positions of the estimation set, which may span input
  batches; integer counts; a deterministic fit), not on `-t` nor on `--batch-size`. (Before the review fix
  of 2026-11-12 the sub-chunks stopped at every batch end, so the iteration boundaries and the estimate
  changed with `--batch-size`: vi_dhigh 0.0811 / 0.0806 / 0.0779 at 262144 / 5000 / 1000; now 0.0811 at
  all of them; `align.damage_auto.independent_of_batch_size`.)
* **Cost of the estimate after the reuse and the coarse first iteration (2026-11-14).** Development sets
  only (the five hg38 chr21 `dev21_*` sets, 171,700 merged reads each, about 17% informative; the four
  chr1_m15000 BAMs, 15,000 units with 3.5% pairs); `-t 2`, `nice 19` on the shared machine, CPU = user +
  sys of the whole run, one run each; "default" = no `--damage` option before 2026-11-14, i.e. the fixed
  default model (0.3 / 0.1 / 0.1, `--fast`; now `--damage 0.3`);
  correct / wrong endogenous at MAPQ ≥ 25 (contaminant false positives at MAPQ ≥ 25: 0 on every dev21 run).
  Iterations: c = coarse, then the units of each iteration.

  | set | CPU default | old auto | new auto | old / default | new / default | estimation s old / new | iterations old | iterations new | estimate old | estimate new | c / w old | c / w new |
  |---|---:|---:|---:|---:|---:|---:|---|---|---|---|---|---|
  | divlow_dmglow | 19.0 | 29.0 | 17.9 | 1.53 | 0.95 | 10.3 / 5.4 | 61k+61k | c12k+61k | 0.0128/0.795/0.0031 | 0.0084/0.495/0.0031 | 28,395 / 0 | 28,395 / 0 |
  | divlow_dmghigh | 19.0 | 34.4 | 28.3 | 1.81 | 1.49 | 13.3 / 12.6 | 66k+61k | c12k+61k+61k | 0.2210/0.095/0.0020 | 0.2221/0.095/0.0023 | 28,202 / 3 | 28,209 / 3 |
  | divmid_dmghigh | 20.0 | 41.7 | 22.6 | 2.09 | 1.13 | 15.5 / 7.1 | 66k+61k+61k | c12k+61k | 0.2215/0.095/0.0050 | 0.2177/0.095/0.0053 | 28,165 / 3 | 28,162 / 3 |
  | divhigh_dmgmid | 20.4 | 48.2 | 21.4 | 2.36 | 1.05 | 25.4 / 8.3 | 66k+61k+65k+61k | c12k+66k | 0.3934/0.405/0.0174 | 0.4009/0.435/0.0181 | 28,090 / 10 | 28,083 / 10 |
  | divhigh_dmghigh | 19.1 | 45.1 | 31.1 | 2.37 | 1.63 | 13.4 / 13.1 | 66k+61k+65k | c12k+66k+61k | 0.2260/0.095/0.0132 | 0.2344/0.100/0.0145 | 27,876 / 14 | 27,882 / 14 |
  | chr1 vi_none | 9.5 | 18.7 | 19.0 | 1.98 | 2.01 | 4.8 / 4.7 | fallback | fallback | 0.3/0.1/0.1 | 0.3/0.1/0.1 | 5,622 / 0 | same records |
  | chr1 vi_dhigh | 11.3 | 22.1 | 22.0 | 1.95 | 1.94 | 5.7 / 5.8 | fallback | fallback | | | 5,586 / 0 | same records |
  | chr1 vi_extreme | 15.6 | 30.4 | 30.2 | 1.95 | 1.93 | 8.5 / 8.5 | fallback | fallback | | | 5,521 / 2 | same records |
  | chr1 vi_ssextreme | 15.5 | 30.5 | 29.3 | 1.96 | 1.89 | 7.9 / 7.9 | fallback | fallback | | | 5,497 / 2 | same records |

  On dev21 the cost of `--damage auto` over the fixed default model drops from 2.04x to 1.25x (sum over the five sets;
  0.95-1.13x when the full iteration after the coarse one converges, 1.49-1.63x when a second full
  iteration is needed), with the same accuracy (within 7 correct reads). The remaining cost is mostly
  whether the first full iteration converges: its estimate (10,000 reads) is compared with the coarse one
  (2,000 reads), and the floor tolerance (0.001) is about two standard errors of their difference.
  `--damage-est-first` on dev21 (sum of CPU over the five sets / default; sets converging after one full
  iteration): 0 (reuse only, no coarse iteration) 1.68x, 0/5; 1,000 1.16x, 4/5; 2,000 (default, K = 5)
  1.25x, 3/5; 3,300 1.38x, 3/5 (one needed three full iterations); 5,000 1.22x, 5/5; accuracy the same
  within 3 correct / 3 wrong reads. Five sets cannot separate 1,000-5,000; the sampling errors of §5.7
  (two-fit agreement 8% / 33% / 54% at 1,000 / 2,000 / 5,000 reads) predict about the same expected cost
  from 1,000 to 2,000 and more at 5,000, so the default is K = 5 with a minimum of 2,000. The chr1_m15000
  sets have too few informative reads for a full iteration (about 5,700 in all), so both binaries fall
  back to the fixed default model with the same records. Before the review fix the new one first spent the
  coarse iteration and a whole pass at its estimate (2.2-3.5x instead of 1.9-2.0x on these 15,000-unit
  inputs; vi_extreme's coarse estimate 0.50 / 0.065 / 0.0025 aligns slowly); now the coarse iteration is
  skipped there (the set at its rate holds fewer than 10,000 informative reads) and the cost is that of
  the old binary (chr1 rows: old auto and default re-run at the same time; the dev21 rows are unchanged
  by the fix, same per-read results).
* **Reporting.** Each iteration is logged (parameters aligned at, informative reads, events / sites, for
  auto also the interior events / sites, the estimate); `-v 4` adds the events / sites of bins x < 25.
  Then the result (converged or not, units, informative reads) is logged and written to `@PG DS`, the
  parameters as options: `--damage auto: --damage E --damage-decay D --damage-floor F (converged after
  ...)`, `--damage auto-const: rate E (...)`; as the default, followed by `; estimated by default (...)`.
  The fallback, the iteration cap and too few reads for a later iteration are warnings (the fallback only
  info under the default, above).
* **Restrictions.** `--bwa-compat` (no damage model) is an error for both when given explicitly (it turns
  the default estimate off). `--damage auto` estimates
  `--damage-decay` and `--damage-floor`, so giving either is an error; `--ss-library` selects the ss
  curves. `--damage auto-const` with `--damage-decay > 0` is an error; `--damage-floor` / `--ss-library`
  are ignored with a warning, as under `--damage-decay 0`.
* **Cost.** (Before 2026-11-14; the reuse and the coarse first iteration below cut it.) The estimation
  aligns about iterations × (min reads / informative fraction) extra units
  (auto-const on the chr1_m15000 sets: 3 iterations, 23k extra units for 15k reads); for real libraries of
  millions of reads this is a few percent. Lower rates also align more slowly (chr1_m15000 vi_dhigh,
  -t 8: 32.6 s CPU at 0.0811 vs 20.5 s at 0.3). Fallback (no informative reads) costs a whole extra pass
  over the estimation set (chr1 vi_dhigh 300k units, forced fallback: 767 s vs 375 s CPU; peak RSS 928
  vs 871 MB with all 300k units buffered).
* **chr21 check (2026-11-13).** The first 50,000 reads of each of three `bench/sim_adna.py` chr21 sets of
  `bench/run_baseline.sh` (`work/baseline/chr21_n200000*`: 34,975 endogenous merged reads, 15,025
  bacterial or random; index built with this binary, `-t 4`, `bench/eval_sam.py`, start ±10 bp; "default"
  in the table below is the fixed default model, `--damage 0.3` since 2026-11-14). The
  "truth fit" is `fit_damage_curve` on the true damage bins of the endogenous reads without indels (read
  against the reference at the simulated locus, so sequencing errors and SNPs are included):

  | set (simulated curve) | truth fit | `--damage auto` | iterations | auto-const |
  |---|---|---|---:|---:|
  | ds (0.30, decay factor 0.65 = λ 0.35, floor 0.01) | 0.3038 / 0.35 / 0.0108 | 0.3011 / 0.345 / 0.0109 | 2 | 0.0272 |
  | heavydmg ds (not recorded) | 0.5024 / 0.25 / 0.0310 | 0.5048 / 0.25 / 0.0310 | 3 | 0.0667 |
  | ss (C→T 0.30 / 0.35 / 0.01 from both ends, no G→A) | 0.2753 / 0.29 / 0.0039 | 0.2790 / 0.295 / 0.0043 | 2 | 0.0229 |

  In all three the records of `--damage auto` equal those of a plain run with the printed parameters.
  Speed and accuracy (CPU s = user + sys of the whole run; endogenous correct, wrong and contaminants
  mapped at MAPQ ≥ 25; default = the fixed default model 0.3 / 0.1 / 0.1; "estimate" = the plain run at the auto estimate, i.e.
  the alignment without the estimation's cost):

  | set | mode | CPU s | correct (all) | correct q25 | wrong q25 | contaminants q25 |
  |---|---|---:|---:|---:|---:|---:|
  | ds | default | 11.1 | 31,153 | 28,148 | 9 | 160 |
  | | auto-const | 13.2 | 31,106 | 28,357 | 6 | 7 |
  | | auto | 20.1 | 31,142 | **28,375** | 5 | 15 |
  | | estimate | 11.7 | 31,142 | 28,375 | 5 | 15 |
  | heavydmg | default | 12.5 | 31,030 | 28,060 | 9 | 175 |
  | | auto-const | 27.5 | 30,909 | 28,004 | 22 | 39 |
  | | auto | 32.8 | 30,993 | **28,119** | 11 | 68 |
  | | estimate | 15.0 | 30,993 | 28,119 | 11 | 68 |
  | ss | default | 12.1 | 31,177 | 28,167 | 8 | 136 |
  | | auto-const | 16.1 | 31,128 | 28,381 | 6 | 8 |
  | | auto | 19.7 | 31,182 | **28,422** | 7 | 12 |
  | | estimate | 11.3 | 31,182 | 28,422 | 7 | 12 |

  `--damage auto` places the most endogenous reads at MAPQ ≥ 25 on every set, with 2.6-11x fewer
  contaminants than the fixed default model (`--damage 0.3`, whose floor 0.1 is 3-10x the simulated interior rate) and fewer wrong reads
  than auto-const on heavy damage. auto-const maps the fewest contaminants (its one low rate makes every
  terminal C→T expensive) but loses damaged reads (heavydmg: 115 fewer correct, twice the wrong ones).
  On these small inputs the estimation is a large share of the CPU (8-18 s for 41,000-62,000 units
  aligned at intermediate parameters: 2-3 iterations of 10,000 informative reads); on a library of
  millions of reads it is a few percent. Wall times on the shared machine were too noisy to report.
* **auto-const on chr1 / hg38 (2026-11-12).** Quick accuracy on chr1_m15000 (6,855 endogenous reads,
  start ±5 bp; fixed default positional / auto-const / constant 0.3): correct q25 vi_none 5,622 / 5,688 /
  5,582, vi_dhigh 5,585 / 5,578 / 5,526, vi_extreme 5,532 / 5,498 / 5,479; wrong q25 0-1 / 0-5 / 0; decoys
  q25 vi_none 230 / 33 / 399, vi_extreme 229 / 228 / 438. Full chr1/hg38 comparison: STATUS.md §6.11
  (row S4-auto of STEPS.md, measured as `--damage auto` before the rename).
* **Decoy bias (auto-const, hg38, 2026-11-12).** On a library with 55% bacterial/random molecules,
  roughly 5% of the informative reads are decoys whose C/T, G/A mismatches count as damage: mixed-input
  estimates 0.0832 / 0.1448 (dhigh / extreme) against 0.0772 / 0.1343 from the endogenous reads alone and
  a truth of 0.0790 / 0.1371. Within `--damage-tol`; a cap on the non-damage mismatches of an informative
  read would remove it (not done). The positional estimate has the same exposure, mostly in its floor.

## 6. Hit selection, MAPQ and tags

* **Best hit:** the lowest S, with ties broken at random (bwa uses `drand48`; we seed reproducibly).
* **Counts:** c1 = number of hits at best S; c2 = number with `best_S < S ≤ best_S + s_mm`.
* **MAPQ:** bwa's `bwa_approx_mapQ` on (c1, c2, n_mm vs k): 0 if c1 > 1, 25 if n_mm == k, 37 if
  c2 == 0, otherwise `23 − log(c2)`. As in bwa, n_mm counts mismatches only (gaps excluded): all of them
  with `--bwa-compat`, the non-damage ones by default.
* **Tags:**
  * XT:A U/R (M once mate rescue exists).
  * X0 = c1; X1 = c2 (only if c1 ≤ R, as bwa).
  * XM = all mismatches including damage (bwa-comparable); XO/XG gaps.
  * NM/MD standard.
  * YD:i = d (damage-compatible substitutions; BreWeRY-specific).
* **`--bwa-compat`** sets s_dmg = s_mm and disables rule (b). BreWeRY should then reproduce bwa's hits.
  This mode is the main correctness check of the RY engine against bwa.

## 7. Paired-end reads

Implemented (2026-10-24) with full `sampe` semantics (`align/pairing.hpp`, DEV.md §4.8): the mates are
aligned independently, the insert size is inferred per batch (`infer_isize`), the best FR pair is
chosen with sampe's pair score and MAPQ rules, flags, mate fields, TLEN, SM/AM are set, and unpaired
ends are rescued by bwa's Smith-Waterman (`bwa_paired_sw`), whose scores are damage-aware by default
(a C→T/G→A costs round(3·s_dmg/s_mm) instead of 3). `--bwa-compat` reproduces bwa sampe's records.
* For aDNA, overlapping pairs are normally merged upstream (leeHom), so unmerged pairs are long inserts.
  Outside `--bwa-compat` the insert-size model is therefore not sampe's (§7.1).
* Damage on unmerged mates is C→T near each mate's 5' end. Under the constant-δ model this needs no
  special handling.

### 7.1 Insert sizes: merged reads and pairs as one molecule-length distribution (2026-11-24)

**Decision (the author's).** Outside `--bwa-compat` the insert-size model treats merged reads and pairs as
samples of one distribution of molecule lengths, estimated empirically (not a Gaussian). leeHom merges every
molecule short enough for its mates to overlap, so the merged reads are the short molecules (their length is
the molecule length) and the pairs that remain are the long tail. `--bwa-compat` keeps sampe's per-batch
Gaussian of the pairs (`infer_isize`) and its records byte for byte; merged reads take no part in it.

**Why not sampe's model.** On the cth842 length distribution (gargammel's `cth842.isize.gz`: median 52 bp,
99.9% quantile 145 bp, maximum 291 bp) the pairs of a 2x125 library are the molecules beyond about 239 bp
(0.01% of them), those of a 2x75 library the molecules beyond about 139 bp. sampe's Gaussian of the pairs
alone needs 20 good pairs per batch, else the batch has no estimate (pairs bounded by `-a`, no rescue); a
Gaussian of all lengths bounds proper pairs at about 159 bp, which makes every 2x125 pair and a third of the
2x75 pairs improper. Hence the key rule: **a pair is scored with the distribution conditional on the molecule
being long enough to be a pair**, and the merged reads inform the shape where the pairs are too few.

**Samples (pass 2 of a batch).** The reference span (soft-clipped ends included) of every merged read mapped
with MAPQ ≥ 20 (`molecule_length_sample`), and the insert of every pair whose ends both have MAPQ ≥ 20 and lie
on one contig in FR orientation (as `infer_isize`: the later start plus its trimmed length minus the earlier
start). Lengths of 100,000 or more are left out. The samples are **pooled over the batches in submission
order** (`MoleculeLengthPool` in the pair state): the model of a batch comes from its own samples and those of
every batch before it. So, as in sampe, a batch's pairs depend on the batches up to theirs and on the batch
boundaries, never on `-t`. A batch with merged reads but no pairs also has a pass 2 (it only adds its samples);
`Aligner::cancel_pending` restores the pool with the rest of the pair state. The merged reads whose results
`--damage auto` reuses are not aligned again: their lengths join the pool with the sub-batch that holds the
rest of their input batch (`Aligner::add_molecule_lengths`), so the pool is that of the plain run.

**The model (`MoleculeLengthModel`).** n samples; K = max(80, ⌈√n⌉) and k_e = max(20, K/4); x_K and x_e are
the K-th and k_e-th longest samples. The survival S(l) = P(L ≥ l) is the empirical one up to x_e, and beyond
it a geometric tail S(x_e + d) = S(x_e) e^(−λd) with λ = ln(S(x_K)/S(x_e)) / (x_e − x_K), at least 1/x_e
and clamped to [10⁻⁴, 2]. Rationale: aDNA fragment lengths decay exponentially above the mode (random strand breaks), so
the tail is well described by one rate, and the memoryless tail makes the conditional distribution beyond the
data well defined. The rate is a quantile estimate (it uses two order statistics, not the mean excess), so a
few chimeric inserts in the pool move neither λ nor the bound (unit test); with more data K/n falls and the
tail estimate moves further out, as far as the data allow. The floor 1/x_e says the tail is no heavier than
an exponential distribution of mean x_e. A pure exponential reaches x_e at the k_e/n quantile with rate
ln(n/k_e)/x_e ≥ ln(4)/x_e, so the floor binds only when ties or a flat stretch between x_K and x_e leave the
two order statistics with little to say (it never bound in the validation, where λ ≈ 0.06 against floors of
0.004 to 0.008). Without it, a near-zero rate (a pool of 20 to 100 samples with a gap or ties) would put the
Bayesian bound, and so the rescue window, tens of kb out. The model also needs at least 80 samples (see
Fallback), so the rate always rests on at least 60 samples between x_K and x_e.

**Conditioning.** For mates of full lengths r1, r2 the threshold is
T = max(max(r1, r2), min(M + 1, r1 + r2)), where the merge limit M is the m-th longest merged read in the
pool, m = max(3, ⌈10⁻⁶ n_merged⌉) (no merged reads: T = max(r1, r2), sampe's own lower bound on an insert).
M estimates the merger's limit (r1 + r2 minus its minimum overlap: 239 bp for leeHom with 2x125 reads). It
is not the longest merged read: the pool is cumulative, so one outlier (a read labeled merged that was not, a
large deletion in the alignment) would raise T for the rest of the input. The m-th longest ignores up to
m − 1 such reads, and m grows with the pool, because the outliers grow with it, as do the merged reads near a
real limit (on cth842, 8.5 molecules per million lie within 10 bp of the 2x125 limit, so at 10⁷ merged reads
m = 10 against about 85 such reads). The cost is a T a little low where few molecules reach the limit
(realistic 2x125: the 3rd longest merged read is 219 bp, the longest 238). The cap r1 + r2 holds because mates that do not
overlap cannot be merged (it also keeps a short-read pair from being conditioned on the longest merged reads
of longer reads in the same input). The conditional distribution is S_G(l) = S(l)/S(T) for l ≥ T. A T that is
too high only makes the bound more permissive; a T that is too low (few molecules near the merge limit)
lowers the bound by at most the gap.

**Pair score.** sampe's form, score_u + score_v − 4.343 ln p (rounded), with p the smaller tail of the
conditional distribution at the insert l: p = min(P(L ≤ l | L ≥ T), P(L ≥ l | L ≥ T)). For a Gaussian this is
sampe's penalty; it is about 3 at the conditional median and rises on both sides (monotone, unit test). An
insert below T (mates that should have been merged, a failed merge) costs as much as T: the model has no
merge-failure rate to say how much less likely it is. Where T lies in the empirical part, the lower tail
P(L ≤ l | L ≥ T) is 0 up to the first sample at or above T (T = M + 1 below the shortest pair insert, or a T
lowered by the cap r1 + r2); it is then counted as half a sample, at least 0.5/N_T with N_T the samples at or
above T, so such an insert costs about 4.343 ln(2 N_T) (24 for 126 samples) and not an unbounded penalty
that would decide the pair and its MAPQ on its own. Beyond x_e the geometric tail is never 0. Candidates are FR inserts in [max(r1, r2), B], as sampe.

**Proper-pair bound.** B = the smallest l ≥ T at which the conditional tail drops below the prior of a
chimeric pair at that distance, S_G(l) < ap_prior · l / l_pac (sampe's `high_bayesian` rule, `-c`), at most
100,000, and at most T + 10 x_e: sampe's `high_bayesian` loop stops at avg + 10 sd, and 10 x_e is ten
means of the heaviest tail the rate floor allows (the cap never binds in the validation, where B − T is
below 3 x_e). `--proper-quantile q` replaces it by the q quantile of the conditional distribution
(S_G(l) < 1 − q); it is meant for libraries where the Bayesian bound is too permissive.

**Mate rescue.** The Smith-Waterman window covers the mate's place for every insert in [max(r1, r2), B] (on
the strand sampe looks at), clipped to the anchor's contig. The chimeric prior of the rescue's re-evaluation
is estimated as in `infer_isize`: max(0.01 (n_ap + 0.01)/n_good, `-c`), n_ap the batch's good pairs beyond
their bound.

**Fallback.** With fewer than 80 samples in the pool (K's minimum, so that λ always rests on at least 60
samples between x_K and x_e; sampe asks for 20 good pairs, but merged reads count here) there is no model:
pairs are bounded by `--max-insert`, with no insert penalty and no rescue, as sampe without an estimate.
`--force-isize` (sampe `-A`) does the same. Since the pool only grows, sampe's "previous batch's model" is
part of it.

**Log.** Each batch with pairs logs the pool (samples, merged reads, pairs), its quartiles and 99th
percentile, the merge limit M, x_e and λ, and the threshold and bound of the batch's first pair.

Validation on simulated leeHom libraries of 100,000 cth842 molecules (STATUS §6.15): every pair proper on
2x50, 2x75 and 2x125 (sampe's model: 99.42% and 97.62% on 2x50 and 2x75, where the improper pairs are the
long tail its Gaussian cannot describe, and no estimate at all on 2x125, where 100,000 molecules leave 3
pairs), slightly more pairs placed correctly, no wrong end at MAPQ ≥ 20, the same CPU time; merged reads and
`--bwa-compat` byte for byte unchanged.

## 8. I/O, threads

The I/O contracts (ReadSource, AlignmentWriter, AlnResult, AlnOptions) are specified in `docs/DEV.md`.
The driver reads batches of read units and aligns them in a worker pool, with per-thread search state
and no locks on the index. Output is written in input order.

**Pipelined batches (2026-11-15).** The per-read cost is extremely heavy-tailed on hg38 (a real tooth:
median 0.5 ms, p99.99 36 s, single reads up to 40 min: near-homopolymers in RY space and Alu-like
repeats with 10^5-10^7 candidate rows), so a barrier at the end of every batch left the other threads
idle behind one read (6 threads: 56% utilization with `--damage 0.3`, 78% with the estimate). The
batches are therefore pipelined (`Aligner::submit` / `collect`, `Engine`'s worker pool):
* The engine keeps `-t` pool threads for the whole run. Every submitted batch is a job cut into chunks of
  64 units; a thread takes the next chunk of the *oldest* job that has one, so threads move on to the
  next batches while a straggler finishes, and earlier batches still finish first.
* The driver keeps at most 3 batches in flight (`kBatchesInFlight` in `aln_cmd.cpp`): it collects the
  oldest, writes it in input order, then reads and submits the next, while the pool works on the others.
  Reading and writing (about 0.4 s per 262,144-unit batch each) overlap the alignment.
* Pairs keep bwa sampe's per-batch semantics: pass 1 (both mates single-end) is chunked like single
  reads; pass 2 (the batch's insert-size model, which falls back to the previous batch's; outside
  `--bwa-compat` the model of the molecule lengths pooled so far, §7.1, and also run for a batch with
  merged reads but no pairs, to add its samples) runs strictly in submission order, on the thread that
  ends the batch's pass 1; pass 3 (pairing, rescue) uses the model copied into its job, so the next
  batch's pass 2 cannot change it underneath.
* `--damage auto` aligns its 4,096-unit estimation sub-chunks through the same pipeline and, with more
  than one thread, submits up to 16 of the sub-chunks that would follow in the same iteration
  speculatively (not beyond where the units in flight should complete the iteration, at the observed
  rate of informative reads, with a 25% margin). When an iteration ends, the sub-chunks it did not need
  are cancelled (`Aligner::cancel_pending`: threads stop at their next unit, the cancelled batches'
  insert-size models and statistics are undone) and their units put back. The estimate is computed
  from the same sub-chunks, in the same order, as before.
* Determinism is unchanged: a read's result depends only on the read, the options and the damage
  parameters (reset Worker state, RNG seeded from the read name), and pairs on the batches before
  theirs, in order. The output equals the unpipelined code byte for byte for any `-t` and batch size
  (`cli.threads`, `unit.damage_auto` pipelined_batches / speculative_sub_chunks); the log's
  `worker threads:` line reports the pool's utilization.
* Single reads that take many minutes remain the limit: once the window of 3 batches is drained, the
  threads wait for the oldest. The cure for those is a lower per-read cost (STATUS §6.13).

## 9. Correctness strategy

1. **Unit tests per module:** rank/LF/locate against naive computations on random RY texts; SA-IS
   against a naive sort; verification classification tables; banded alignment against a reference DP.
2. **Exhaustive oracle on rCRS.** At 2 × 16.6 kb, a brute-force aligner that tries every reference
   position with banded DNA alignment is cheap. It gives the exact set of acceptable alignments for each
   read. Test that BreWeRY's RY search finds the oracle's best S (completeness) and the right c1/c2.
3. **`--bwa-compat` vs bwa 0.7.17** on simulated rCRS reads: same mapped set and positions; differences
   are reported and explained (random ties, bwa heuristics).
4. **Superset check (default mode):** every read bwa maps, BreWeRY maps. Report the extra rescued reads
   and how accurate they are against gargammel truth.
5. **Accuracy and speed vs truth:** by damage level and length bin (`bench/run_rcrs.sh`).

## 10. Performance roadmap (after correctness)

1. Cache-line rank blocks, prefetching, and batched/interleaved search across reads to hide memory
   latency.
2. SIMD verification: XOR + classify + popcount over 2-bit packed windows with AVX2/AVX-512BW.
3. Search schemes over a bidirectional RY index (FMD-style, since complement = bit flip), so that each
   of the k mismatches is not explored from every position (see `fast_search.md`).
4. Thread scaling, NUMA-friendly index loading (mmap), human-genome index construction.
5. Revisit the damage model: position-dependent δ and library type (implemented as §5.6, opt-in;
   the default awaits calibration).

## 11. Open items

* **Default δ calibration** (measured, decision pending: docs/CALIBRATION.md recommends keeping δ = 0.3 and
  adding `--dmg-fnr 1e-4 --dmg-alpha 1e-3 --dmg-mapq`) on the gargammel datasets (none, ds medium, ds high, ss, extreme). The
  oracle shows that at δ=0.3, rule (b) also accepts about 1.1% of bacterial reads and about 15% of NuMT
  reads in the undamaged set (mtDNA-only reference). Damage tolerance trades directly against
  specificity, and the trade worsens with genome size: against hg38 chr21, 8.5% of bacterial and
  random reads map (85% of those under 30 bp, about 7 damage events each; docs/STATUS.md §5).
* **MAPQ's "n_mm == max_diff → 25" rule.** bwa compares mismatches only, gaps excluded. Default mode
  uses non-damage mismatches, and `--bwa-compat` uses all mismatches.
* **Performance on hg38** (`fast_search.md` §7): the current engine is the RY port of bwa's
  backtracking and is projected to be 4–1900x slower than bwa on hg38. The path to beating bwa:
  1. stratified minU search schemes over the free bidirectional (FMD) RY index;
  2. an edit-distance search with bwa's constraints at near-Hamming cost (the gating item);
  3. batched locate, the lossless early stop, and threads.

  The backtracking engine stays as the reference implementation and the `--bwa-compat` oracle.
* **User decisions pending** (`fast_search.md` §8):
  * adopting the "hi-plane", one DNA bit per RY row (772 MB for hg38): approved for trial and implemented as
    the optional `<prefix>.ryhi` and `brewery aln --hi-rows` (off by default; [HIPLANE.md](HIPLANE.md));
  * the memory budget, which sets s;
  * the shortest read length that must be fast on hg38;
  * whether hg38-scale speed is a near-term target.
* Exact bwa behaviours to mirror (holes, contig-spanning reads, trimming `-q`, `-B`, `-I`, XA/`-n` in
  samse): see `bwa_aln_spec.md`.

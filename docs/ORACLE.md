# The BreWeRY oracle: an exact reference aligner for small genomes

`tools/oracle/` is an exhaustive, independent aligner that defines, for every read, the exact set
of alignments BreWeRY must consider, and what BreWeRY must report from that set: best score,
best loci, c1/c2 (X0/X1), MAPQ and the reporting window. It is written from `docs/DESIGN.md`
§4-§6 and `docs/research/bwa_aln_spec.md` (§3.5, §3.10, §3.12, §4.2-§4.4). It shares no code
with `src/`, so a bug in the engine cannot hide in a shared helper. It is meant for small
references: rCRS, synthetic test genomes, bacteria at most.

* Section 1: build and run. Section 2: the definition. Section 3: relation to bwa. Section 4: the
  algorithm and why it is exact. Section 5: output format. Section 6: `compare.py`.
  Section 7: validation results. Section 8: notes for engine developers.

## 1. Build and run

```
make -C tools/oracle              # -> tools/oracle/oracle (g++ -O3, needs zlib); `make asan` -> oracle-asan
tools/oracle/oracle [options] <ref.fa | bwa prefix> <reads.fq[.gz] | reads.fa | -> > out.tsv
```

The reference is read from bwa's `<prefix>.pac` + `.ann` (+ `.amb`) when they exist, otherwise
from the FASTA (`--fasta` forces this). Both routes give the same bases: non-ACGT reference
characters become `lrand48()&3` after `srand48(11)`, in file order, as `bwa index` writes them.
Reads are FASTQ or FASTA, plain or gzip, `-` for stdin. The name is the first word, and a trailing
`/1` or `/2` is removed, as in `bwa aln`. Output order equals input order for any `-t`.

| option | meaning | default |
|---|---|---|
| `-n NUM` | with a `.`: `fnr` (C `float`, as in bwa) and `D = bwa_cal_maxdiff(L, 0.02, fnr)` per read; otherwise a fixed `D` | `0.04` |
| `-o INT` | maximum gap opens | 1 |
| `-e INT` | only `<= 0` is accepted (GAPE mode); the gap-extension cap is `--max-gape` | -1 |
| `-i INT` | end-skip margin, must be `>= 2` | 5 |
| `-l INT` | the seed rule is not modelled, so `INT >= 1024` (any read is shorter than the seed) is required | off |
| `-M -O -E` | mismatch, gap open and gap extension penalties in bwa units | 3, 11, 4 |
| `-R INT` | top2b threshold | 30 |
| `-N` | non-iterative mode: the window is every accepted locus (section 2.7) | off |
| `-t INT` | threads | 1 |
| `--damage F` | δ, the constant C→T / G→A probability | 0.3 |
| `--bwa-compat` | damage is scored and budgeted as an ordinary mismatch; rule (b) is off | off |
| `--dmg-fnr F` | threshold of rule (b) | `fnr`, or 0.04 with an integer `-n` |
| `--damage-decay F` | positional damage model (section 2.4); 0 = constant δ. BreWeRY's fixed default model is 0.1 with `--damage-floor 0.1` since 2026-11-11, and since 2026-11-14 BreWeRY estimates the model by default (`--damage auto`) unless `--damage`, `--damage-decay` or `--damage-floor` is given; the oracle keeps 0, so pass the model to both explicitly | 0 |
| `--damage-floor F` | rate the positional model decays towards | 0.01 |
| `--ss-library` | single-stranded library (positional model) | off |
| `--read-type T` | `both`, `mate1` or `mate2`: the molecule ends every read covers (positional model) | `both` |
| `--max-gape INT` | maximum gap extensions | 6 |
| `--ry-err F` | RY budget `K = bwa_cal_maxdiff(L, F, threshold)` (section 2.3, P5) | BreWeRY's default rate; none (`K = D`) with `--bwa-compat` |
| `--ry-maxdiff INT` | fixed RY budget `K` (overrides `--ry-err`) | unset |
| `--window` | add the window column (section 5) | off |
| `--max-print INT` | cap on loci/spans printed per read; the counts are never capped | 200 |
| `--junctions` | diagnostic: also align across the boundaries of bwa's concatenated text (section 3.3) | off |
| `--engine brute` | exhaustive enumeration without filter, band or pruning (tiny references only) | `dp` |
| `--no-filter`, `--min-piece INT` | DP over the whole reference; shortest RY pigeonhole piece (shorter: full scan) | off, 6 |
| `--stats` | work counters and reads/s on stderr | off |

The aDNA settings used throughout: `-n 0.01 -o 2 -l 16500` (plus `--bwa-compat` for the bwa check).

## 2. Definition

Scores are in units of 1/10 of bwa's: `S_mm = 10·M = 30`, `S_gapo = 10·O = 110`,
`S_gape = 10·E = 40`, so that a damage penalty can sit between 0 and a mismatch. Bases are coded
A=0, C=1, G=2, T=3, read N (any non-ACGT) = 4.

### 2.1 Texts

Each contig contributes two texts: its forward sequence F and `rc(F)`. A read is aligned
end-to-end, 5'→3', left to right, against a substring of one text. An alignment against `rc(F)`
is a reverse-strand alignment. **No alignment crosses a text end**: there is no wrap-around, no
contig crossing and no F|rc(F) junction. Reference ambiguity codes keep the pseudo-random `.pac`
base (as in bwa), and best loci over them are flagged `ref_n`.

### 2.2 Budget and Ns

`L` is the read length and `D = bwa_cal_maxdiff(L, 0.02, fnr)`, bit-exact including the C
`float` `fnr` and the `int` factorial (spec §2.2), or the integer `-n`. A read with more than
`D` Ns is unmapped (flag `many_n`, as `bwtgap.c:121-127`). Empty reads and reads longer than
1024 bases are not aligned (`empty`, `too_long`).

The **RY budget** `K` is BreWeRY's search budget (DESIGN §4, `--ry-err`/`--ry-maxdiff`, the same
options and defaults): `--ry-maxdiff K`, or `bwa_cal_maxdiff(L, E, threshold)` with `E` = `--ry-err`
and the threshold of `-n` (0.04 with an integer `-n`, as `float`), always capped at `D`. Unset, `E`
is BreWeRY's default rate (`Params::kDefaultRyErr`, which must equal `AlnOptions::kDefaultRyErr`),
except in compat mode, where `K = D`. `E = 0.02` gives `K = D`: no RY budget. An N is an RY
difference, so a read with more than `K` Ns is unmapped too (`many_n`).

### 2.3 Alignments

An alignment of a read `r[0..L)` against `t[s0..e)` is a string of operations, M (a read base
against a text base), I (an inserted read base) and D (a deleted text base). It consumes `L`
read bases and `e - s0` text bases. A gap is a maximal run of I or of D. Its first operation is a
gap **open** and every further one an **extension**: `go` = number of gaps, `ge` = total gap
length − `go`. The constraints are those of bwa's search (spec §3.4, §3.5):

* (P1) no I directly next to a D (bwa opens a gap only from state M, and an I state cannot become D);
* (P2) `go <= max_gapo` (`-o`), `ge <= max_gape` (`--max-gape`);
* (P3) **end-skip, per gap operation.** Number the gap operations of the alignment in read order
  (5'→3') and let `t` be the number of gap operations before this one. Let `ρ` be the read index
  of the operation: for an insertion, the index of the inserted base; for a deletion, the index
  of the read base that follows the deleted base in read order. Then

  `iskip − 1 + t  <=  ρ  <=  L − 1 − iskip − t`.

  Derivation: bwa consumes `S = revcomp(read)` from `S[L−1]` (the read's 5' base) downwards, so
  its processing order is the read order and its counter `n_gapo + n_gape` of the expanded entry
  is `t`. A gap operation at search index `i` (after `--i`) requires `i >= iskip + t` and
  `L − i >= iskip + t` (`bwtgap.c:216-217`). An insertion consumes `S[i]` = read base `L−1−i`.
  A deletion does not consume `S[i]`, and `S[i]` is the next read base, so `ρ = L − 1 − i` in
  both cases, and the two inequalities become the rule above. All operations of one deletion share
  `ρ`, while `t` grows by one per operation. This matches the experiment in spec §3.5. With
  `-i >= 2` no gap touches either end (spec A6), so every alignment begins and ends with M.
  The rule is expressed exactly, per operation: there is no approximation.
* (P4) budget: `n_other <= D` (section 2.4).
* (P5) RY budget: `v + go + ge <= K`, where `v` counts the transversions and read Ns (the
  mismatches of the alignment's RY projection, in both modes). These are exactly the differences
  BreWeRY's RY search counts, so it finds an alignment iff its RY projection fits `K` (and P1-P4).
  Transitions, damage included, never count against `K`. With `K = D`, P5 follows from P4.

bwa's seed rule (A4) is not modelled (it requires `-l >= L`), nor is `-e`/non-GAPE mode (A5),
nor the batch clamp of `-o` to `D(longest read in batch)` (spec §2.3). The clamp can only matter
when every read of a bwa batch has `D < -o`.

### 2.4 Column classes and counts

For an M column with reference base `c` and read base `b`, in the orientation of the text
(the classes are closed under reverse complement, so the strand does not matter):

| case | default mode | `--bwa-compat` |
|---|---|---|
| `b == c` | match; damageable (`m += 1`) if `c ∈ {C, G}` | match |
| `c = C, b = T` or `c = G, b = A` | **damage** (`d += 1`), damageable (`m += 1`) | mismatch (`o += 1`) |
| any other `b != c`, or `b = N` | **other mismatch** (`o += 1`) | mismatch (`o += 1`) |

This gives the DiffCounts of the task: `n_mm_other = o`, `n_damage = d`, `m = n_damageable`,
`gapo = go`, `gape = ge`. Ref T→read C and ref A→read G are never damage. Then:

* `n_other = o + go + ge`. This is the bwa difference count (GAPE mode) with damage left out; in
  compat mode `o` includes damage, so it is exactly bwa's `n_mm + n_gapo + n_gape`;
* `diffs = n_other` (used by the window); `all_diffs = o + d + go + ge`;
* `S = S_mm·o + S_dmg·d + S_gapo·go + S_gape·ge`, with `S_dmg = round(−10·log10 δ)` clamped to
  `[0, S_mm]` (δ = 0.3 gives 5; δ = 0 gives `S_mm`). In compat mode `d = 0`, and damage is in `o`
  at `S_mm`.

**Positional model** (`--damage-decay λ > 0`, default mode only; DESIGN §5.6). The text orientation
is the read orientation. A damageable column at read position i (0-based, 5'→3') whose read base
is C/T is a C→T site, one whose read base is A/G a G→A site. Its rate is
`f(x) = floor + (δ − floor)·(1 − λ)^x` (computed exactly so, with `pow`) where x is:

| `--read-type` | library | C→T site | G→A site |
|---|---|---|---|
| `both` | ds | i | L−1−i |
| `both` | `--ss-library` | min(i, L−1−i) | none (rate `floor`) |
| `mate1`, `mate2` | ds | i | none |
| `mate1` | ss | i | none |
| `mate2` | ss | none | i |

A damage event at a site of rate r scores `min(S_mm, max(0, round(−10·log10 r)))` (`S_mm` for
r = 0), and `S = S_mm·o + Σ_damage events cost + S_gapo·go + S_gape·ge`. Reads longer than 256 bases
are not aligned in this mode (`too_long`: the label carries the set of damageable positions as a
256-bit set). The `#params` line then ends with `damage_decay= damage_floor= ss_library= read_type=`.

### 2.5 Admissible set and acceptance

The **admissible set** `A(read)` is every alignment satisfying (P1)-(P5) on any text. Damage is
free in the enumeration: only `n_other` is budgeted. An admissible alignment is **accepted** if

* (a) `all_diffs <= D` (bwa's own rule: everything bwa can report passes it), or
* (b) (default mode only) `n_other <= D` and `d <= d_max(m)`, where `d_max(m)` is the smallest `x`
  with `P(Binomial(m, δ) > x) < dmg_fnr`. It is computed in double precision as an upper-tail sum
  of the pmf in log space. With the positional model: `n_other <= D` and `P(X >= d) >= dmg_fnr`,
  `X` the number of damage events among the alignment's damageable sites, each with its own rate;
  the tail is `T[d]` of the recurrence `T[t] ← T[t]·(1−r) + T[t−1]·r` (t = d..1, `T[0] = 1`, all
  other `T[t] = 0` at the start) applied to the sites in increasing read position.

`dmg_fnr` is `--dmg-fnr` as given, else the `-n` probability as the C `float` bwa holds
(`(double)(float)fnr`, e.g. 0.0010000000475 for `-n 0.001`), else 0.04. BreWeRY uses the same
value (`rule_b_fnr`; before 2026-11-11 it used the double, which differed at exact ties such as
`P(Bin(3, 0.1) > 2) = 1.0000000000000002e-3` at `-n 0.001`).

`d_max` is non-decreasing in `m`, since `Binomial(m+1, δ)` stochastically dominates
`Binomial(m, δ)`. Acceptance is therefore monotone: fewer differences or more damageable sites
never turn an accepted alignment into a rejected one.

### 2.6 Loci, spans and the per-locus optimum

* A **locus** is `(contig, strand, leftmost forward position)`, i.e. `s0` on F, or
  `len(contig) − e` on `rc(F)`. This is the SAM POS and the merge key of DESIGN §5.5.
* A **span** is a locus plus the number of reference bases `e − s0`. Spans are bwa's
  "occurrences": one SA row of one aligned reference string (spec §4.2).
* The **representative** of a locus minimizes, in this order: `S`; `diffs`; `all_diffs`; `go`;
  `ge`; `−m`; then the canonical gap placement. That is the op string read from the read's 3' end
  being lexicographically smallest under M < D < I (forward strand) or D < I < M (reverse
  strand), which places every gap as far left on the forward reference as possible (as
  `bwa_refine_gapped` does; spec §4.5).

### 2.7 Best hits, window, c1/c2

Over all accepted alignments of the read:

* `s* = min S`. If no alignment is accepted, the read is unmapped.
* `d*` = **max** `diffs` over the alignments with `S = s*`. bwa takes the `diffs` of the first such
  hit it pops (LIFO-dependent, spec §3.10). The max gives the window that contains every
  possible bwa window. When the best-score alignments disagree on `diffs`, the flag
  `dstar_min=x,c2_dmin=y,c2s_dmin=z` gives the smallest value and the counts it would give.
* `wd = min(D, d* + 1)`. An accepted alignment is **in the window** iff `S <= s* + S_mm` and
  `diffs <= wd` (with `-N`: every accepted alignment).
* A locus (span) is **best** if its minimum `S` is `s*`. It is **in the window** if at least one of its
  accepted alignments is. Every best locus is in the window. (BreWeRY: the lowest-score accepted
  alignment of a gapped window can have more differences than a costlier one of the same locus,
  e.g. a transition-rich ungapped alignment against an indel; a locus outside the window by its
  verified alignments is therefore asked for its lowest-score accepted alignment with at most `wd`
  differences, `GappedAligner::align_accepted`'s `win_diff`. Before 2026-11-11 such loci were
  missed with an RY budget >= 2 and D >= 4: fuzz round 50078, MAPQ 37 instead of 23.)
* `c1` = number of best loci. `c2` = number of window loci minus `c1`, **or 0 if `c1 > R`** (top2b:
  bwa stops at the first suboptimal hit when more than `-R` best occurrences exist,
  `bwtgap.c:175`; flag `top2b`). The **span-level** `c1s`/`c2s` are the same counts over spans,
  with top2b on `c1s`. These are bwa's X0/X1 (occurrences), up to the bwa heuristics in section 3.2.

### 2.8 MAPQ

`mapq = bwa_approx_mapQ(c1, c2, n_mm, D)`, capped with the positional model (below) (bwase.c:101-110): 0 if `c1 > 1`; 25 if `n_mm == D`;
37 if `c2 == 0`; otherwise `23 − (int)(4.343·ln(min(c2,255)) + 0.5)`, floored at 0. `mapq_s` uses
`c1s, c2s`. **`n_mm` is the representative's `o`**: the mismatches that count against the
budget, with gaps excluded, as in bwa (`XM`). In compat mode this is every mismatch, damage
included, which is exactly bwa's `n_mm`. In default mode it is the non-damage mismatches
(`XM − YD` in BreWeRY's tags). If the unique best locus (span) has several best-score alignments
with different `o`, bwa may report any of them. The other MAPQ values they give are listed in
`mapq_alt=` (`mapq_s_alt=`).

**Positional model cap** (`--damage-decay > 0`, DESIGN §5.6): when `c1 == 1` and `c2 > 0`,
`mapq = min(mapq, round(10·log10(1 + 1/R)))` (rounded as `(int)(x + 0.5)`), `R = Σ n_k·10^(−k/10)`
with `n_k` the number of other window loci (spans for `mapq_s`) whose window witness (§2.7) is
`s* + k`, summed in increasing `k`. The `mapq_alt=` values are capped alike. The window witness is
the lowest score among the group's in-window alignments (with `-N`, among all of them).

### 2.9 Flags

`top2b`, `ref_n`, `junction=SIDES:S` (section 3.3), `rescued` (no accepted alignment satisfies rule
(a), so the read is mapped only through rule (b)), `beyond_bwa_budget` (no best-score alignment
satisfies rule (a), so the best hit exists only through rule (b); implied by `rescued`),
`dstar_min=...`, `mapq_alt=...`, `mapq_s_alt=...`, `capped` (a printed list was truncated by
`--max-print`). Unmapped reads may carry `many_n`, `empty`, `too_long` or `junction=...`.

## 3. Relation to bwa aln 0.7.17

### 3.1 What corresponds

In `--bwa-compat` mode `A(read)` is bwa's admissible set (spec §3.10: A1 budget and N rule, A2 gap
caps, A3 end-skip, A6 no terminal gap; A4 is disabled by `-l 16500`; GAPE mode). The window, d*,
top2b, c1s/c2s and `mapq_s` reproduce bwa's reported set and samse's X0/X1/MAPQ. The primary hit
is one of the best spans: bwa chooses among them at random (`drand48`), so only membership can be
tested (spec §4.2).

### 3.2 bwa heuristics the oracle does not model (observed classes in section 7.3)

1. **SA-interval dedup** (`bwtgap.c:176-180`). A gapped hit is dropped when an earlier hit has the
   same SA interval `(k,l)`. Besides tandem repeats (the case named in the code comment), this also
   happens when two aligned reference strings start at the same position of bwa's text T and are
   unique in T: both intervals are then the same single row, although the strings have different
   lengths. Same T start means the same leftmost position on the reverse strand and the same
   rightmost end on the forward strand. bwa's `best_cnt`, which top2b uses, still counts the
   dropped hit. This is a locus-merging heuristic, so bwa's X0/X1 can be smaller than `c1s`/`c2s`.
   `compare.py` recomputes the counts under this rule (`counts_sa_dedup`).
2. **d* from LIFO order.** bwa's window can be narrower than the oracle's (flag `dstar_min`).
3. **`gap_shadow`** (spec §3.8) can remove a suboptimal locus. It was not observed.
4. **`max_entries` abort** (2,000,000 queue entries). It was not observed.

### 3.3 Junctions (`--junctions`)

bwa's text is `T = F·rc(F)` with all contigs concatenated and **no separator** (spec §1.3). A
read can therefore align across a contig boundary or across the F|rc(F) junction. Circular
rCRS reads that span the origin align this way with a few mismatches. If such a hit is bwa's
primary, `bwa_sa2pos` makes the read unmapped (junction, spec §1.6) or samse sets flag 0x4
(contig end, spec §4.9). It still counts in X0/X1. The oracle excludes these alignments by
definition. With `--junctions` it also aligns the read against windows of T around every boundary
(T is its own reverse complement, so the forward strand of T covers both of bwa's strands). It
then reports the minimum accepted score of the alignments that cross a boundary, as
`junction=<left side>|<right side>:S` (for example `chrM+|chrM-:30`). The flag is printed if that
score is `<= s* + S_mm`, or if the read is otherwise unmapped. These alignments never enter
`n_acc`, `s*` or the counts.

## 4. Algorithm and exactness

Three engines produce the same output: `brute`, `dp --no-filter` and `dp`, the default.
`tests/pyref.py` is a fourth, independent implementation in Python.

**Brute force** (`brute.cpp`). For every start position of every text, a depth-first enumeration of
every operation string, pruned only by the hard constraints (budget, gap caps, end-skip; each is
monotone along a path). For each span it keeps every distinct label and the smallest op string
per label.

**Band DP with Pareto labels** (`band_dp.cpp`). The cell is `(q, j, state)`: `q` read bases and the
text up to `j` consumed, last operation `state ∈ {M, I, D}`. Each cell holds a set of labels
`(s0, o, d, m, go, ge, v)` (`v`, the RY mismatches, is tracked only when `K < D`). Here `s0` is the start of the alignment, so labels of different spans are
never compared. Transitions follow (P1)-(P4) exactly: an I or D open needs predecessor state M,
an extension needs the same state, and end-skip is checked with the predecessor's `t = go + ge`.
A label `x` **covers** `y` if `s0` is equal, `o`, `d`, `go`, `ge`, `v` are all `<=`, and `m >=`. Each
cell keeps only labels that no other label covers (equal labels are merged).

* *Lemma 1 (pruning is exact).* Let `x` cover `y` in the same cell. Every continuation that is
  feasible from `y` is feasible from `x`, because the budget, the caps and end-skip are monotone
  in `(o, go, ge)`, and its final label covers `y`'s final label. So each cell's frontier is the
  frontier of all admissible partial alignments ending there, and the end cells hold, per span,
  the Pareto frontier of all complete admissible alignments.
* *Lemma 2 (the report depends only on the frontier).* `S`, `diffs` and `all_diffs` are
  non-decreasing and acceptance is monotone under covering (section 2.5). So `s*`, the window and best
  status of each span/locus, c1/c2, `rescued`/`beyond_bwa_budget` and the representative (a
  covering label has a strictly smaller key) are the same for the full set and for its frontier.
  With the positional model a label also carries its damage score `ds` and its set of damageable
  read positions; `x` covers `y` only if moreover `ds_x <= ds_y` and `x`'s set contains `y`'s (the
  tail of a Poisson-binomial count can only grow when sites are added), and the traceback removes
  the column's site and cost. If
  `x` covers `y` and both have `S = s*`, then `o`, `go` and `ge` are equal because their weights are
  positive. So `d*`, `dstar_min` and `mapq_alt` are unchanged too. `pyref.py` checks this
  empirically, because it enumerates the full set without any pruning.
* *Lemma 3 (canonical traceback).* For a label `λ` on an end frontier, every prefix of every path
  that produces `λ` survives in its cell. If a prefix label were strictly covered, the same suffix
  would produce a label strictly covering `λ`. Every (cell, label) present is reachable from the
  start. So the greedy backward traceback, which tries predecessor operations in rank order and
  checks that the exact predecessor label is present, yields the lexicographically smallest op
  string among all paths with label `λ`.

**Exact filter** (`filter.hpp`, `oracle.cpp`). Let `G = min(D, max_gapo + max_gape)`, or 0 without
gap opens. `G` bounds the total gap length.

1. *RY pigeonhole.* Transitions, damage included, vanish in RY. So an admissible alignment has at
   most `P - 1 = min(D, K)` RY differences: transversions, read Ns and gap bases, all counted in
   `n_other` and in P5. Cut the read into `P` pieces `[k·L/P, (k+1)·L/P)`. Each difference touches at most one
   piece: a mismatch or an inserted base lies in one piece, and a deletion touches the piece
   that contains the bases on both sides of it, or no piece at a boundary. So at least one piece
   is aligned gap-free and matches the text exactly in RY at the text position `x` of its first
   base. Every piece without an N is looked up exactly in a suffix array of the RY images of all
   texts (`RyIndex`). Each hit `x` of piece `[a, b)` gives the diagonal `x − a`. Every cell of the
   alignment is within `G` diagonals of it, so `s0` and `e` lie in
   `[x − a − G, x − a + L + G)`. If `L/P < --min-piece`, the whole text is scanned instead.
2. *Edit-distance bound.* For each such window, bit-parallel Myers/Hyyrö computes, for every end
   `e`, `ED(e)`: the minimum unit-cost edit distance between the read and any `t[s..e)` with `s`
   at or after the window start. The match relation is damage-free (ref C/read T and ref G/read A
   match, N matches nothing); compat mode uses exact matching. An admissible alignment is an edit
   script whose cost is `o + gap bases = n_other`, so `ED(e) <= n_other <= D` at its end.
3. *Bands.* For every `e` with `ED(e) <= D`, diagonals `[e − L − G, e − L + G]` are added.
   Overlapping intervals are merged, and the DP runs once per merged band. All diagonals of an
   admissible alignment lie in the interval of its end, hence in one merged band. Bands are
   disjoint, so every span, with all of its alignments, is computed by exactly one DP run.

Hence `dp` computes the same per-span frontiers as `brute`. Junction windows (section 3.3) go
through the same index, filter and DP, and only their boundary-crossing spans are kept.

## 5. Output (TSV)

Three header lines: `#oracle engine=... reference=...`; `#params ...` (every parameter, including the
derived `s_dmg`, `dmg_fnr` and `max_top2`; `compare.py` and `pyref.py` read it); `#name ...`.
Then one line per read, in input order:

| # | column | meaning |
|---|---|---|
| 1-3 | `name len D` | |
| 4 | `n_acc` | accepted loci (0 = unmapped) |
| 5 | `best_S` | `s*` (−1 if unmapped) |
| 6-9 | `c1 c2 dstar mapq` | locus-level counts, `d*` (max), MAPQ |
| 10-12 | `c1s c2s mapq_s` | span-level (bwa occurrence) counts and MAPQ |
| 13 | `best_loci` | `;`-separated `<strand><contig>:<pos>:<cigar>:<o>:<d>:<m>` for every best locus, in (contig, +/−, pos) order; pos is 1-based leftmost, CIGAR in forward-reference order; `o/d/m` use the damage-aware classes even in compat mode (there XM = o+d); `*` if unmapped |
| 14 | `flags` | section 2.9, `,`-separated, `-` if none |
| 15 | `window` | with `--window`: `;`-separated `<strand><contig>:<pos>:<reflen>:<S>:<diffs>` per window span (S and diffs of its best window alignment); with top2b only best spans; `*` if none |

## 6. compare.py

```
python3 -I tools/oracle/compare.py [--counts auto|locus|span] [--scoring auto|bwa|damage]
       [--strict | --strict-placement] [--list FILE] oracle.tsv aln.{sam,bam,cram}|-
```

This compares any SAM/BAM (BreWeRY or bwa; BAM/CRAM through `samtools view`) with an oracle TSV
(default or compat mode). Reads are matched by name and occurrence; secondary and supplementary
records are skipped. Each read falls into one placement category: `both_unmapped`, `best_locus`
(primary at a best locus, the expected case), `missed` (oracle maps, SAM does not),
`missed_junction` (bwa's primary crossed a boundary), `extra` (SAM maps, oracle does not),
`suboptimal_locus` / `not_in_window` (an accepted window locus with `S > s*`, or neither; needs
`--window`), `unverifiable` (list capped). For reads at a best locus it then runs further checks:
`score_mismatch` (S recomputed from `XM/XO/XG`, and `YD` in damage scoring), and
`x0_/x1_/mapq_mismatch`. MAPQ mismatches are split into `mapq_from_counts` (the SAM's MAPQ follows
from its own X0/X1) and `mapq_rule`. A mismatch explained by an oracle tie set goes to
`*_tie_alt`, and one explained by junction alignments to `counts_junction`. For bwa output, a
mismatch explained by the SA-interval dedup goes to `counts_sa_dedup`. Other checks:
`xa_not_in_window` (an XA alternative outside the window) and `no_yd_tag`.
X0/X1/MAPQ are compared with the span-level counts for bwa output (`@PG PN:bwa`) and with the
locus-level counts otherwise (BreWeRY merges by strand and position). `--counts` overrides this.
`--strict` exits 1 on any category except the agreeing ones, the tie alternatives and, for bwa,
the junction and dedup classes; `--strict-placement` considers only placement and score.
`--list` writes every discrepancy with details.

## 7. Validation

All scripts are in `tools/oracle/tests/`. Every result below was produced with the final binary.

### 7.1 Engines against brute force (`random_test.py`)

Random references (1-3 contigs of 30-260 bp). They contain homopolymers, short tandem repeats,
exact multi-copy repeats and mutated (also reverse-complemented) copies, plus occasional Ns.
The reads (15-72 bp) are drawn from both strands, from the contigs and from bwa's concatenated
text across boundaries. They carry damage at rates 0-1, other substitutions, 1-3 bp indels and
Ns; some are random reads. Twenty-two parameter sets cover default and compat mode, `-N`, `-R 2/3`,
`-n 0.01/0.001` and fixed `-n 2..5`, `-o 0/1/2`, `--max-gape 2`, `-i 2/3/5`, `δ ∈ {0.05, 0.1,
0.3, 0.5, 1}`, `--dmg-fnr`, other penalties (including `-O 6 -E 3`, where a 1-bp gap ties with two
mismatches) and `--junctions`. For every round, the output of `--engine brute` must equal, byte
for byte and including `--window`, that of `dp`, `dp --no-filter` and `dp --min-piece 1`.

| campaign | rounds × reads | reads (mapped) | result |
|---|---:|---:|---|
| `--seed 101` (final binary) | 840 × 50 | 42,000 (17,045) | identical in every round |
| `--seed 606 --oracle oracle-asan` (ASan + UBSan, final binary) | 66 × 30 | 1,980 (849) | identical, no sanitizer report |
| earlier campaigns during development (seeds 1, 5, 7, 23, 77, 303, 505) | 1,560 rounds | 71,320 | identical |

Paths exercised in the final campaign (number of reads): `c1 > 1` 2,328; `c2 > 0` 1,169; gapped
best hit 3,556; `top2b` 195; `dstar_min` 43; `mapq_alt` 4; `junction` 116; `ref_n` 567; `rescued`
7,200; `many_n` 11.

### 7.2 Independent re-implementation (`pyref.py`)

`pyref.py` is a pure-Python implementation of section 2 written from this document. It enumerates
the full admissible set with no pruning, then applies its own acceptance, binomial table, window,
counts, MAPQ, representative and formatting. Its data lines must equal the oracle's.

`random_test.py --pyref --seed 404`: 210 rounds × 8 reads = 1,680 reads (662 mapped), with
every data line identical (the `--junctions` rounds are skipped, since pyref has no junction
texts). This also checks Lemma 2: pyref uses the full alignment set, without Pareto pruning.
`make test` runs a short version of both campaigns (about 30 s).

### 7.3 Compat mode against bwa 0.7.17 (`bwa_compat.sh`)

`bwa aln -n 0.01 -o 2 -l 16500` + `samse`, against `oracle --bwa-compat -n 0.01 -o 2 -l 16500
--window --junctions`, on the merged reads of the rCRS simulations. Counts are span-level.

All 12 simulations, every merged read: 915,561 reads. In the table, "other placement" is the sum of
`missed`, `extra`, `suboptimal_locus`, `not_in_window` and `unverifiable`. Score, X0, X1 and
MAPQ count agreements among the reads mapped by both.

| dataset | reads | mapped by both, at a best locus | both unmapped | missed: junction | other placement | score | X0 | X1 | MAPQ | SA dedup |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| perfect_vi_none | 26,200 | 20,084 | 6,115 | 1 | 0 | 20,084 | 20,084 | 20,084 | 20,084 | 0 |
| perfect_vi_single | 26,200 | 20,084 | 6,115 | 1 | 0 | 20,084 | 20,084 | 20,084 | 20,084 | 0 |
| perfect_vi_dmid | 26,200 | 20,081 | 6,119 | 0 | 0 | 20,081 | 20,081 | 20,081 | 20,081 | 0 |
| perfect_vi_dhigh | 26,200 | 19,247 | 6,953 | 0 | 0 | 19,247 | 19,247 | 19,247 | 19,247 | 0 |
| perfect_vi_extreme | 26,200 | 15,693 | 10,507 | 0 | 0 | 15,693 | 15,693 | 15,693 | 15,693 | 0 |
| perfect_vi_ssextreme | 26,200 | 14,781 | 11,419 | 0 | 0 | 14,781 | 14,781 | 14,781 | 14,781 | 0 |
| vi_none | 126,367 | 96,824 | 29,536 | 7 | 0 | 96,824 | 96,824 | 96,821 | 96,821 | 3 |
| vi_single | 126,362 | 96,814 | 29,542 | 6 | 0 | 96,814 | 96,814 | 96,811 | 96,811 | 3 |
| vi_dmid | 126,451 | 96,901 | 29,544 | 6 | 0 | 96,901 | 96,901 | 96,899 | 96,899 | 2 |
| vi_dhigh | 126,401 | 92,816 | 33,584 | 1 | 0 | 92,816 | 92,815 | 92,816 | 92,815 | 1 |
| vi_extreme | 126,399 | 74,905 | 51,493 | 1 | 0 | 74,905 | 74,905 | 74,905 | 74,905 | 0 |
| vi_ssextreme | 126,381 | 71,159 | 55,220 | 2 | 0 | 71,159 | 71,158 | 71,159 | 71,158 | 1 |

**Every bwa-mapped read is at one of the oracle's best spans, with the same score.** Zero reads
are mapped by bwa and not by the oracle, and zero land on a non-best locus. All other
differences fall into two classes, each explained read by read:

1. **Junction (25 reads, 8 distinct fragments).** These are circular rCRS reads that span the origin.
   bwa's best alignment runs from the end of F into `rc(F)` (`junction=chrM+|chrM-:30` or `:60`:
   one or two mismatches, against a best in-contig alignment with S = 200-260), and `bwa_sa2pos`
   then makes the read unmapped. The oracle reports the best in-contig alignment, as the definition requires.
2. **SA-interval dedup (10 reads).** bwa reports one fewer occurrence than `c1s`/`c2s`. In every
   case the two spans start at the same position of T (for example, `mt_0035048` in vi_dhigh:
   `+chrM:12477:11M1D102M` and `+chrM:12479:4M1I108M` share the end 12590), and X0/X1/MAPQ equal
   the dedup-adjusted counts (section 3.2).

The LIFO d\* and `gap_shadow` were not observed, nor was a top2b difference: X0 and X1 agree
everywhere else. `compare.py --strict` exits 0 on all 12 (both classes are benign for bwa output).

### 7.4 Default (damage) mode against bwa: the superset property

`oracle -n 0.01 -o 2 -l 16500 -N --window --junctions` (default mode; with `-N` the window is
every accepted locus), compared with the same bwa SAM:

| dataset | bwa-mapped | bwa maps, oracle not | bwa primary not accepted | XA not accepted | mapped by the oracle only (bact / numt / mt) |
|---|---:|---:|---:|---:|---:|
| perfect_vi_none | 20,084 | 0 | 0 | 0 | 68 (43 / 23 / 2) |
| perfect_vi_single | 20,084 | 0 | 0 | 0 | 68 (43 / 23 / 2) |
| perfect_vi_dmid | 20,081 | 0 | 0 | 0 | 74 (46 / 26 / 2) |
| perfect_vi_dhigh | 19,247 | 0 | 0 | 0 | 918 (56 / 56 / 806) |
| perfect_vi_extreme | 15,693 | 0 | 0 | 0 | 4,480 (64 / 91 / 4,325) |
| perfect_vi_ssextreme | 14,781 | 0 | 0 | 0 | 5,398 (71 / 90 / 5,237) |
| vi_none | 96,824 | 0 | 0 | 0 | 495 (332 / 148 / 15) |
| vi_single | 96,814 | 0 | 0 | 0 | 504 (337 / 150 / 17) |
| vi_dmid | 96,901 | 0 | 0 | 0 | 515 (343 / 157 / 15) |
| vi_dhigh | 92,816 | 0 | 0 | 0 | 4,659 (394 / 333 / 3,932) |
| vi_extreme | 74,905 | 0 | 0 | 0 | 22,625 (447 / 499 / 21,679) |
| vi_ssextreme | 71,159 | 0 | 0 | 0 | 26,325 (451 / 487 / 25,387) |

The superset holds at read level and at locus level: every read bwa maps is mapped, and every bwa
primary and XA locus is an accepted oracle locus. The oracle-only column is what rule (b) adds
(plus the junction reads). Most of it is damaged mt reads: 21,679 in vi_extreme. With δ = 0.3,
it also includes about 1.1% of the bacterial contaminant reads (332 of 28,989 in vi_none) and
about 15% of the NUMT reads (148 of 972).

### 7.5 Junction windows against bwa (`junction_test.py`)

A random reference of four contigs (1.5-4 kb each) gets 2,000 reads (30-90 bp, 0-2
substitutions, both orientations), each drawn across one boundary of bwa's text T: three contig
boundaries in F, their mirror images in rc(F), and the F|rc(F) junction. bwa maps a read across a
contig boundary with flag 0x4 and full tags. For every such read, the oracle's `junction=` score
must equal bwa's score, and must be `<= best_S`. Every read that bwa leaves unmapped but the
oracle maps must carry a `junction=` flag with `S <= best_S`. Seeds 1, 2 and 3: 1,740, 1,703 and
1,716 boundary hits, 10 junction-unmapped reads, 0 failures.

### 7.6 Speed

rCRS, `-n 0.01 -o 2 -l 16500`, one thread, Cascade Lake: 3,100-3,300 reads/s in default mode and
5,600-6,700 reads/s with `--bwa-compat` (vi_dhigh, vi_extreme, perfect_vi_dhigh). With `-t 4`:
12,400 reads/s on vi_dhigh. Memory is about 15 MB. Per read, about 59% of the time is the band
DP (Pareto insertion is quadratic in the labels of a cell, which carry the start position) and 32%
the filter. Sorting the labels of a cell by `s0` would be the next optimization if needed.

## 8. Notes for engine developers

* **Which counts to compare.** BreWeRY merges hits by (strand, position) (DESIGN §5.5), so its
  X0/X1/MAPQ should equal the locus-level `c1/c2/mapq`. bwa's X0/X1 are span-level and are
  further reduced by the SA-interval dedup (section 3.2).
* **MAPQ `n_mm`.** `src/align/scoring.hpp` declares `approx_mapq(c1, c2, n_diff_at_best, max_diff)`.
  bwa compares **mismatches only** (`n_mm`, gaps excluded) with `max_diff`. Passing `dna_diffs`,
  which includes gaps, would give MAPQ 25 instead of 37/23 for gapped best hits with
  `n_mm + gaps == D`. The oracle uses `o`: all mismatches in compat mode, and non-damage
  mismatches in default mode.
* **d\*.** The oracle's window uses the max `diffs` over best-score alignments, as DESIGN §4 requires.
* **Junctions, contig ends, holes.** The oracle never reports alignments that cross a boundary,
  as DESIGN §3 requires. It does report alignments over reference ambiguity codes, scored
  against the `.pac` pseudo-random base, as bwa does, and flags them `ref_n`. DESIGN §3 says
  that hole-crossing candidates are rejected. If the engine does that, it will differ from the
  oracle on `ref_n` reads, and the two must be aligned. rCRS has one N (position 3107).
* **Rule (b) and contaminants.** At δ = 0.3 and `dmg_fnr = fnr = 0.01`, rule (b) accepts about 1.1%
  of the bacterial reads and about 15% of the NUMT reads of the undamaged `vi_none` simulation
  (section 7.4). That is a property of the model, relevant to calibrating δ (DESIGN §11).

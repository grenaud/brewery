# The hi-plane and the search's row mode

The hi-plane is an optional index file, `<prefix>.ryhi`, with one DNA bit per row of the RY BWT.
`brewery aln --hi-rows T` uses it to filter, row by row and inside the index, the SA intervals of at
most T rows, so that fewer candidates reach the suffix-array lookup and the DNA verifier. The plan is
`docs/research/fast_search.md` §4.4, §7 (item 6, milestones M1 and M6) and §8.1.

Status (2026-10-28, merged into main):

* `brewery index` writes the hi-plane by default (`--no-hi-plane` skips it, `--add-hi-plane PREFIX` adds
  it to an existing index). It costs n/8 bytes (2 bits per reference base) and one extra pass over the
  `.pac` during the SA-sampling walk (chr21: 47 s instead of 44 s, the same 98 MB peak).
* Row mode is implemented and lossless (since the fixes of 2026-10-30, section 3.1, also at exact score
  ties and against a stale plane; it is off with `-e` and for reads longer than the seed `-l`, where it
  could not be lossless): with every threshold, both scorings, text mode on and off and
  `-o 0/1/2`, the engine's records are identical with and without it in the unit tests, in all 80 runs of
  the rCRS oracle validation, in the engine and pair validations of `docs/STATUS.md` (10 and 15 sets, at
  T = 1024) and in every measurement on main (section 5.1). On the branch, before the merge, only the lossy
  `-m` and `--max-verify` caps of that time changed a few records (section 5.5).
* `--hi-rows` stays **0 (off) by default**. Since the branch was cut, main gained a dense SA for small
  genomes with text mode in both scorings, a DNA-aware D array over small intervals, a bit-vector bound
  before the gapped DP and push-time pruning, which took most of what row mode saved (section 5.2). On
  main, at T = 1024, row mode gains only with `--bwa-compat`: -41% CPU on c21_mix2k, -16% on c21_hum,
  -9% and -13% on the most damaged rCRS sets, +5% on vi_dhigh. With the default scoring it costs 7-32%
  more (section 5.1). See section 6 for the recommendation.

Contents: 1 the file, 2 row mode, 3 why it is lossless (3.1 the fixes of 2026-10-30), 4 tests and validation, 5 measurements (5.1-5.2 on
main, 5.3-5.6 on the branch before the merge), 6 conclusions, 7 reproduce.

## 1. `<prefix>.ryhi`

**Content.** `hi[row]` is the high bit of the 2-bit DNA code (A=0 C=1 G=2 T=3) of the BWT character
at that row, that is of `T_DNA[SA[row] - 1]` with `T_DNA = F · rc(F)` in bwa's layout
(`T_DNA[q] = 3 - F[2 l_pac - 1 - q]` for q ≥ l_pac). The RY BWT holds the low bit (R = A/G = 0,
Y = C/T = 1), so the two give the DNA base before each suffix, in RY suffix order. The $ row holds 0.
The plane cannot search, since DNA strings are not intervals in RY order; it only tells the rows of an
RY interval apart.

**Layout** (`index/ry_format.hpp`). A 64-byte header, then `hi_words(n) = (n + 1 + 63) / 64` little-endian
uint64 words; row r is bit r % 64 of word r / 64, bits past row n are 0.

| field | meaning |
|---|---|
| `magic` | `BRWRYHI\0` |
| `version` | 2 (`ryfmt::kHiVersion`; version 1 had no `pac_hash` and is rejected) |
| `seq_len`, `primary` | n and the $ row, equal to the `.rybwt`'s |
| `n_words` | `hi_words(n)` |
| `bwt_hash` | `ryfmt::blocks_hash()` of the `.rybwt` rank blocks the plane was built from |
| `hi_hash` | `blocks_hash()` of the plane's own words |
| `pac_hash` | `ryfmt::pac_hash()` of the `.pac` bases the plane was built from |

The plane is a file of its own, apart from the rank blocks, because interleaving it into the blocks slows
RY rank queries by 10-30% (`fast_search.md` §3.2), and the plain search never reads it.

**Invariants the loader checks** (`RyIndex(prefix, load_hi_plane)`): magic and version; `seq_len`,
`primary`, `n_words` and `bwt_hash` against the loaded `.rybwt` (so a plane left over from an older BWT
of a same-length reference is rejected); the file size; `hi_hash`; exactly n/2 set bits (every text base
precedes one suffix; G/T in F and, as G/T in rc(F), C/A in F make l_pac high bits); the $ bit and the
bits past n are 0. The engine loads the plane only with `--hi-rows` > 0 and fails with a hint to
`--add-hi-plane` when it is missing, and when `pac_hash` differs from the hash of the `.pac` it loads.
The RY index cannot make that check: a reference that differs from the indexed one only by transitions
(re-indexed under the same prefix after transition edits, e.g. a haplogroup consensus) has a
byte-identical `.rybwt` and `.rysa`, so a plane left over from the old reference would pass every other
check while it describes other bases, and row mode would kill rows that now match.

**Build** (`index/ry_build.cpp`). The SA-sampling LF walk visits the text positions n, n-1, ..., 0 with
SA[row] = pos; the same walk sets `hi[row]` from `T_DNA[pos - 1]`. Positions descend, so `PacWalker`
reads the `.pac` sequentially, 1 MB at a time (forward through F for the rc(F) half, then backward for F),
and the walk adds only the plane itself (n/8 bytes) to the build's memory. `--add-hi-plane PREFIX` runs
the same walk with `RyIndex::lf` over an existing index (after checking that `.pac` and `.rybwt` have
matching lengths) and writes the file under a temporary name, then renames it into place; the result is
byte-identical to the built-in plane (unit test, and chr21 below). A build with `--no-hi-plane` removes a
stale `<prefix>.ryhi`. The plane does not depend on the SA sampling interval: the walk visits every row
whatever the interval, and chr21 built with the automatic interval 16 (`auto_sa_interval`) gives the same
`.ryhi` as the interval-32 build and as `--add-hi-plane`.

| reference | rows n + 1 | `.ryhi` | build with / without | `--add-hi-plane` |
|---|---:|---:|---|---|
| rCRS | 33,139 | 4,208 B | 0.03 s | < 0.01 s |
| hg38 chr21 | 93,419,953 | 11.1 MB | 50.1 s / 44.8 s, peak RSS 97.7 / 97.6 MB | 9.7 s, 62 MB |
| hg38 (not built) | 6.2 G | 0.77 GB | | |

**Accessors** (`index/ry_index.hpp`): `has_hi_plane()`, `hi_at(row)`, `hi_plane()` (the words),
`bwt_bits(row)` / `hi_bits(row)` (64 consecutive rows from any start row, bit j = row + j) and
`row_bits(row, n_words, bwt, hi)` (the same for a run of words, walking the rank blocks in order). These
are the words row mode feeds to PEXT.

## 2. Row mode (`align/ry_search.hpp`, `align/row_set.{hpp,cpp}`, `align/row_set_kernel.inc`)

`SearchParams::hi_rows` (= `--hi-rows`): 0 is off; row mode is also off when the FM has no hi-plane.

### 2.1 Row sets

A search entry whose SA interval [k, k + n) has at most `hi_rows` rows carries a **row set**: an alive
mask over its n rows and a counter per row, both bit-sliced (`planes_for(max_diff)` counter planes,
at most 8, so counters hold 0..2^P - 1 and the budget of a 50-bp read needs 3 planes). A block is
`(1 + P) · ceil(n / 64)` words: the alive mask, then plane p with bit p of every counter.

**Mapping rows to the child.** LF keeps the order of the rows of an interval that carry the same BWT
symbol, and the rows of the child interval for symbol c are exactly the parent rows with BWT symbol c.
So a child row set is the parent's compacted by PEXT with the selector `sel[c]` of those rows: every
plane of every word goes through `_pext_u64(word, sel[c][w])`, and `ChildWriter` appends the compacted
bits across 64-bit words. `RySearcher::gather` builds the selectors from the RY BWT bits
(`sel[1] = bits`, `sel[0] = ~bits` within the interval) and clears the $ row from `sel[0]` (it is stored as 0
but extends by neither symbol). Intervals that start anywhere inside a word are handled by
`bwt_bits`/`row_bits` reading 64 bits from any start row; bits past n are masked.

**The counter** of a row counts the **hidden transitions that count against the budget** along the
entry's path since the set was created. At a match step the text base of row r is the BWT character
`t = (hi[r] << 1) | c` (c = the extension symbol = RY(b)), aligned to the search-string base
`b = S[i]` (S = revcomp(read), 2-bit). If t ≠ b the step is a transition the RY path cannot see.

| step | child rows | counters |
|---|---|---|
| M, RY match (extend by RY(b)) | parent rows with BWT symbol RY(b) | +1 where `hi[r] != b >> 1` and the transition counts |
| M, RY mismatch (transversion), or read N | rows with the other symbol (both for N) | unchanged (the difference is in n_mm) |
| insertion | the same rows | unchanged |
| deletion | rows of each symbol, both children | unchanged |

Which transitions count (`rowset::counts_transitions_at(b, damage_free)`): with the default scoring
the damage-compatible ones are free, as in the verifier's budget (`dna_diffs`): (t, b) = (C, T) and
(G, A) do not count, (T, C) and (A, G) do. That is: a transition counts iff b is C or G. With
`--bwa-compat` every transition counts. The increment is a bit-sliced add of
`hi[w] ^ (b >> 1 ? ~0 : 0)`; a carry out of the top plane kills the row.

**Orientation.** The pair (t, b) is in text orientation. For a row in F, S is aligned to F, so (t, b) is
the verifier's (reference, read-on-forward-strand) pair; for a row in rc(F) it is the complement of
that pair. {C→T, G→A} is closed under complementing both bases, so the classification is the
verifier's on both halves of T. `align.row_set.classification_matches_verifier_on_both_strands` checks
this on all 16 base pairs and on 3,000 random candidates split between F and rc(F) against the
`Verifier`'s counts.

### 2.2 When a row dies

A child at read index i (S[0, i) still to align) with path differences g (n_mm + gap opens + gap
extensions in GAPE mode) keeps a row while

    counter ≤ md − g − D(i)

where md is the budget the search applies to the popped parent and D(i) = `bound_before(i)` the
D-array lower bound on the differences needed for S[0, i) (bwa's `bwt_cal_width` bid, or the DNA-aware
bound of text mode). This is the row-level form of the entry prune `m < B[i-1]` the plain code applies
at the next pop. md is `max_diff`, or the d* window `min(max_diff, d* + 1)` exactly where the plain code
applies it: only to entries popped with an RY score above s* (`ry_search.hpp` explains why the window is
exact only then). The md of the popped parent is never below the child's own md at its pop, so the
threshold is safe at push time; when md has shrunk since the push, the pop filters the set again with
its own md (`rowset::filter`). An entry whose rows all die is dropped (`row_dead`).

`push()` also discards, before queueing, a child that its pop would discard at once: n_mm + gaps above
md, below the D-array bound, or a score above s* + s_mm (the window only narrows). For a row-mode child the
row thresholds above already imply the first two, but the fold can lift its score above the window; the
discarded child's row set then goes back to the arena at once (`align.search_rows.window_mode_frees_every_row_set`
checks that an exhausted search leaves no row set behind, `SearchStats::row_sets_live`).

The exact-match path (no difference left, `match_exact`) runs on row sets too (`match_exact_rows`): every
step is a match child with threshold 0.

### 2.3 Switching on, and the fold

* **Switch.** An entry without a row set whose interval has at most T rows gets a **fresh** set at its
  pop: every row alive, counters 0. The characters consumed before were not checked, so every counter
  is a lower bound on the hidden counted transitions of the path at that row. A fresh set is not stored:
  children of a fresh set that count nothing (an RY mismatch, an indel, a match at a base that does not
  count) are pushed as plain entries and become fresh sets again at their pop.
* **Fold** (`SearchParams::hi_fold`, on): the smallest counter of a child's alive rows is subtracted from
  every alive counter and added to the child's n_mm, hence to its score, before the push. n_mm + counter
  stays a lower bound on the non-damage differences at every alive row, and the score stays a lower
  bound on the DNA score of every completion (DNA scores charge s_mm for a counted transition). This is
  the "tighten the priority by s_mm × min counter" option of the plan: the entry waits in the queue
  until its true lower bound is reached. Measured in section 5.6.

### 2.4 Hits

A hit carries `RyHit::row_mask` (bit j = row k + j, valid during the callback) and `n_alive`; a hit
without a mask means every row. The engine locates and verifies only the masked rows (`on_hit`), and the
`--max-verify` budget and sampling count only those rows. Gapped hits are deduplicated as before by
(k, l, n_ins, n_del), and in row mode a repeat is reduced to the rows not delivered before
(`is_duplicate_gapped`), so the verifier still never sees an identical candidate twice.

Text mode (`--text-mode`, `TextMode::Auto`: on with `--bwa-compat`, and in both scorings on an index
with an SA interval of at most 4, such as rCRS with its automatic interval 1) still takes over a single
row: the row set is released and the row is located and continued on the 2-bit text. The DNA-aware D
array of text mode (`bound_rows`) is the bound D(i) the row thresholds use.

### 2.5 Memory

Row sets live in a per-searcher `rowset::Arena`: power-of-2 size classes with free lists over one buffer
of `hi_arena_words` words (2^22 words = 32 MB), allocated uninitialised on first use, so only the words
touched become resident. A set is freed when its entry is popped. When the arena is full, a child is
pushed without rows (`row_fallbacks`), exactly as without row mode, which is lossless, and may get a
fresh set later. The queue itself is unchanged: `Entry` stays 32 bytes, its former score field
(recomputed from the counters) now holds the arena handle. The arena is given back after a search that
used more than 2^20 words. In the measurements below row mode changes the peak RSS by -53% to +39%,
mostly through the size of the queue.

### 2.6 Kernels

`rowset::split` builds both children of a parent in one pass over its words: counter add, threshold
compare (`greater_than<P>`), alive mask, PEXT of the mask and every plane, plus the child's alive count
and whether a row with counter 0 is alive (which skips the fold's minimum). Parents of at most 64 rows
take a one-word path (`split_word`). The kernels are templates on the plane count, compiled twice
(`row_set.cpp`): with BMI2 `_pext_u64`, chosen at run time with `__builtin_cpu_supports("bmi2")`, and for
the build's target with a software PEXT. AMD cores before Zen 3 have a microcoded PEXT; on those the
software path may be faster (not measured).

## 3. Why row mode is lossless

The plain search delivers, for each RY path π it completes, every row of the final interval, and the
engine verifies each row r as the candidate (r, π). The search's prunes (budget, D array, window) only
remove paths whose RY differences already exceed what an accepted alignment may have. Row mode removes a
candidate (r, π), or a row from an entry, only when the same holds for the DNA differences of π at r:

1. **Counters are lower bounds.** A row's counter counts hidden counted transitions on π's match steps
   since the switch, at that row's text position (LF moves each row to the row of its suffix one base
   further left, and the PEXT compaction keeps exactly the rows with the extension symbol, in order).
   The classification equals the verifier's (section 2.1). Unchecked steps before the switch and the
   fold only make the count smaller.
2. **The kill test is admissible.** An alignment along π at row r has at least
   g + counter + D(i) differences that count against the budget: g on the path so far, the counter's
   hidden transitions, and at least D(i) in the rest, which does not overlap them. Both of the engine's
   acceptance rules require these differences (`dna_diffs`: non-damage ones by default, all with
   `--bwa-compat`) to be at most `max_diff`, and the reporting window requires at most md where the
   search applies md. Killing r when the sum exceeds md therefore drops only alignments that the engine
   would reject or that lie outside the window.
3. **Order and stop rules.** Folded scores are still lower bounds on the DNA score of every completion
   at every alive row, so the best-first order, the score window (popped score > s* + s_mm), top2b and
   the d* prune (applied once the popped score exceeds s*) stay exact by the argument in `ry_search.hpp`.
4. **Everything else is unchanged:** the same paths are expanded in the same order of children; a
   path is only cut when all its rows died; a full arena falls back to the plain entry.

5. **No seed.** bwa's seed rule (`-l/-k`) is applied to RY differences only (a relaxation of bwa's DNA
   rule, `SearchParams::max_seed_diff`), and it can make an accepted alignment unreachable by a path of
   its own (below), so row mode is off for reads that the seed applies to (`seed_len < len`). The
   transitions that the fold moves into n_mm, and those text mode counts, are kept apart in the entry
   (`n_hid`) and do not use the seed's budget.

So row mode removes exactly the (row, path) candidates whose own alignment is not admissible, the
criterion the plain search applies to RY differences and text mode to single rows. Ungapped candidates
are verified base by base along π, so such a candidate could never yield an accepted alignment.
A gapped candidate is re-aligned in a band and could yield a different alignment at the same locus;
that alignment is itself admissible, so in GAPE mode and without a seed it is the projection of another
path π' that the search reaches (every gap extension costs one difference there, so the search's budget
and D-array tests admit π' wherever they admit the alignment) and whose row survives, and the candidate
(r', π') covers it (its window starts at the same locus and contains it). With `-e` an extension costs
nothing and the search cannot extend a gap once the budget is spent; with a seed, the alignment may have
more RY differences in the seed than `-k` allows. In both cases π' may not be searched, and the
alignment is found only through the DP of a path π whose own alignment is not admissible, which is
exactly the path row mode kills, so row mode is off there. Text mode, which prunes located paths by their
counted transitions, has the same blind spot: it is off with `-e`, and with a seed it remains a rare
open case (section 3.1). Exact score ties between distinct alignments of one locus are broken by a total order
(the oracle's canonical gap placement, then position and MD: `better_representative`, `verify.hpp`), so
the representative does not depend on which candidates were verified, or in which order. The oracle
validation (which checks the engine against an exhaustive aligner) and the identity tests confirm this
empirically.

### 3.1 Fixes of 2026-10-30

An independent verification of the merge (fuzzing random references with every option family, and the
rCRS sets at bwa's default options) found that the claim above held only with `-l 16500` (seeding off)
and in GAPE mode, the settings of every earlier validation. All findings were reproduced and fixed, each
with a regression test that fails on the old code:

| finding | cause | fix | test |
|---|---|---|---|
| row mode loses hits with seeding (`-l 32`, bwa's default), both scorings, damaged reads included (rCRS vi_dhigh at bwa defaults: 2 records in the default scoring, 33-35 with `--bwa-compat`; 428 of 430 planted seed reads) | the fold moved hidden transitions into n_mm, and the seed test (`m_seed = k - g`) charged them to `-k` | `Entry::n_hid` (the transitions in n_mm that are not RY differences); `m_seed = k - (g - n_hid)` | `align.engine_hirows.seed_and_non_gape` |
| (found by the re-fuzz with the first fix) row mode still loses a hit with `-l 32 --bwa-compat`: a 60 bp read in a CCAAG tandem whose only accepted alignment (52M2I6M, three RY differences in the seed) comes from the DP of another gapped path | section 3: with a seed, an accepted alignment need not have a searchable path of its own | row mode off for reads the seed applies to (`track_rows` in `RySearcher::search`) | `align.engine_hirows.seeded_read_found_by_realignment` |
| text mode changes results with seeding (older than the merge; vi_extreme compat: 8,822 vs 9,382 mapped reads, auto vs off) | the same, for the transitions text mode counts on located rows; a counted transition also needed the seed's allow_diff | the same `n_hid`; a counted transition needs the budget only (`allow_counted`). After: 9,382 mapped either way, records identical, text mode 0.59 s vs 1.94 s CPU | the same (text mode `Auto` against `Off` at T = 0) |
| row mode loses hits in non-GAPE mode (`-e N`) | the banded DP turns a 1-base gap path into a longer gap that no search path reaches (an extension needs allow_diff), while row mode kills the short path's rows by its own transitions and D-array bound | row mode is off unless GAPE mode (`RySearcher`; `--hi-rows` has no effect with `-e`) | the same (`-e 3`: no row pops, records identical) |
| (found by the same test once its random data no longer depended on the compiler's argument order) text mode loses hits in non-GAPE mode too (`-e 3 --bwa-compat`: 2 of 140 reads) | as for row mode: a located path is pruned by its counted transitions, while the DP of that path gave the only accepted alignment | text mode off unless GAPE mode (`Engine`; `--text-mode on` included) | the same (text mode `Auto` against `Off` with `-e 3`) |
| exact score ties pick a different CIGAR/MD (e.g. `3M2I36M` vs `5M2D36M`), even at `-n 0.01 -o 2 -l 16500` | the engine's representative order ended at the damageable count, so ties went to the first verified | total order: canonical gap placement, position, MD | `verify.representative_order_is_total` |
| a stale `.ryhi` is accepted after a transition-only change of the `.pac` (rCRS with 3,000 transitions: 214 / 643 reads lost without a warning) | the header tied the plane to the `.rybwt` only | `pac_hash` in the header (version 2), checked by the engine | `index.hi_plane.pac_hash`, `.tied_to_the_pac`, `align.engine_hirows.rejects_a_hi_plane_of_another_pac` |

**Open: text mode with a seed.** Text mode prunes a located path by the transitions it counts, so it has
the same blind spot as row mode with a seed: an alignment that breaks the seed and is found only through
the DP of another path can be lost (fuzz: `-l 25 -k 1 --bwa-compat`, a 50 bp read whose verified
alignment has two 1-base gaps in the seed; text mode off maps it, on does not; and in the default
scoring, `-l 25 -k 1`, a 36 bp merged read whose only alignment, `29M2D7M` on the reverse strand, has a
mismatch and the deletion in the seed). bwa reports no such
alignment either (its seed blocks it). Switching text mode off for seeded reads would close it, but costs
3.3x CPU with `--bwa-compat` at bwa's defaults (rCRS vi_extreme 20k: 0.59 s vs 1.94 s); a seed-aware
verifier (the DP rejecting alignments with more than `-k` RY differences in the seed) would close it for
both modes and would make the reported set independent of which paths the search happens to keep. This is
a decision for the user (STATUS §7). aDNA runs (`-l 16500`) are not affected.

The validations of section 4 were re-run with the fixed binary (section 4, last paragraphs).

**`--max-verify` and `-m`.** The sampling of a read with more than `--max-verify` candidates is lossy by
design, and so is a search stopped at the queue limit `-m`. Row mode verifies fewer candidates and expands
fewer entries, so it samples fewer reads and stops fewer searches, and those reads can then come out
differently: closer to, or equal to, the answer of an uncapped search (section 5.5). Since the merge the
defaults are `-m 8000000` and `--max-verify 0` (verify every row); in the measurements on main only
ch_extreme reaches `-m` (default scoring: 10 reads at T = 0 and 1024, 6 at T = 16384), with records
identical to T = 0.

## 4. Tests and validation

| test | what it checks |
|---|---|
| `index.hi_plane.random_references_vs_naive` | every row of `.ryhi`, and `bwt_bits`/`hi_bits` at every start row, against a naive model (DNA text + naive RY suffix array) on 20 random references with up to 6 contigs, N runs, IUPAC codes, empty and 1-2 bp contigs and repeats, SA intervals 1/4/32/64, plus one-base references; `add_hi_plane()` byte-identical to the built-in plane on each |
| `index.hi_plane.is_and_bwtsw_identical`, `.rcrs` | both BWT builders give the same plane; rCRS (`tests/data/rCRS.fa`) against the naive model, file size, `add_hi_plane()` |
| `index.hi_plane.optional_and_validated` | `hi_plane = false`, removal of a stale plane on rebuild, `load_hi_plane = false`; rejection of empty, truncated, over-long and bit-flipped files, of a wrong magic, version (1 or 3), `seq_len`, `primary` or BWT hash, and of the plane of another same-length reference; `add_hi_plane()` on incomplete indexes |
| `index.cli.hi_plane_options` | `brewery index` writes the plane by default; `--no-hi-plane`, then `--add-hi-plane` gives the same file; usage errors |
| `align.row_set.split_matches_per_row_model` | `split()` (BMI2 and software PEXT on alternate rounds) against a per-row model: 1-1,300 parent rows, 0-8 planes, fresh and stored parents, the $ row, empty children, random thresholds and counted/uncounted children; alive counts, the zero flag, zero bits past n |
| `align.row_set.filter_min_subtract`, `.arena_reuse_and_cap` | `filter` (copy and in place), `min_counter`, `subtract`, `planes_for`; arena size classes, reuse and cap |
| `align.row_set.classification_matches_verifier_on_both_strands` | the orientation proof of section 2.1: all 16 base pairs for F and rc(F), then T_DNA rebuilt from the hi-plane and the BWT alone, and 3,000 random ungapped candidates on both halves whose counted transitions must equal the `Verifier`'s non-damage count (default) and all transitions (`--bwa-compat`) |
| `align.search_rows.complete_sound_exact_vs_enumeration` | the searcher in -N mode (no window) on random references with planted transition-diverged copies, against a brute-force enumeration of the DNA-admissible alignments (`search_oracle.hpp`), for T in {1, 2, 63, 64, 65, 1024, all rows}, both counting rules, random gap limits, fold on or off, a 200-word arena at T = 65 (fallbacks), and text mode with row mode: every admissible alignment is found at its locus with a score no higher than its DNA score; every delivered row is one the plain search delivers, with no lower score; with every row tracked from the root the delivered loci are exactly the admissible ones; `.off_without_hi_plane` |
| `align.search_rows.window_mode_frees_every_row_set` | searches with the reporting window (s\*, d\* and the best count fed back as the engine does): every search that runs dry leaves no row set in the arena, including those of children that `push()` discards above the window |
| `align.engine_hirows.identical_output_for_every_threshold` | the engine's results (position, strand, CIGAR, MD, NM, score, X0, X1, XM/XO/XG, MAPQ, XA, flags) identical with row mode on and off for T in {1, 2, 63, 64, 65, 1024, INT_MAX}, default and `--bwa-compat`, text mode `Auto` (on: the test index has SA interval 1) and `Off`, `-o 0/1/2`, on random 3-contig references with N runs and transition-diverged repeats, with reads carrying transversions, damage and non-damage transitions, indels and Ns (10,080 comparisons; 80,640 at `BREWERY_TEST_SCALE=8`) |
| `align.engine_hirows.seed_and_non_gape` | with `-l 32` (plus 60-mers with two non-damage transitions and a transversion in the seed) every threshold and text mode `Auto` give the records of the plain search (text mode and row mode off), both scorings; with `-e 3` neither mode does anything (no row pops) and the records are identical (5,040 comparisons). The random data no longer depend on the compiler's order of evaluating function arguments (they did, and only clang's data exposed text mode with `-e`) |
| `align.engine_hirows.seeded_read_found_by_realignment` | the fuzz case of section 3.1 on a 68 bp CCAAG tandem: with bwa's defaults the read maps identically at T = 64 and INT_MAX in both scorings, without row sets |
| `align.engine_hirows.non_stop_and_threads`, `.needs_the_hi_plane`, `.rejects_a_hi_plane_of_another_pac`, `.command_line` | -N mode, a 3-thread batch, the missing-plane error, a `.ryhi` of a transition-edited `.pac` under the same `.rybwt`, `--hi-rows` parsing |
| `index.hi_plane.pac_hash`, `.tied_to_the_pac` | the hash sees every base and ignores the bits past the last; two references that differ only by transitions share `.rybwt`/`.rysa` but not the plane's `pac_hash` |
| `verify.representative_order_is_total` | the representative order on equal keys: canonical gap placement on both strands, soft clips, empty CIGARs, position, MD; every insertion order gives the same representative |

After the merge into main, all 29 CTest entries (25 unit, 4 command-line) pass in Release (gcc 9.4), in
the ASan+UBSan+LSan build, and in Debug builds with `-Werror` under gcc 9.4 and clang 10. `brewery aln
--hi-rows 64 / 16384 / 100000` in both scorings (rCRS) and `--hi-rows 1024` (chr21) are clean under ASan.
After the fixes of 2026-10-30 the same four builds pass all 29 entries again, and the ASan binary is clean
on the fuzz repro cases (`-e 3` pairs, the seeded tandem read, mixed input) and rCRS vi_extreme 20k at
T = 1024 in both scorings.

**Oracle validation on rCRS** (`tools/validate/run_hirows_validation.sh`, reusing the reads and oracle
answers of `run_engine_validation.sh`, `-n 0.01 -o 2 -l 16500`, 4 threads): the ten sets of
`docs/STATUS.md` (662,748 merged reads), default and `--bwa-compat`, T in {0, 64, 1024, 16384}:
**80/80 runs agree with the oracle** (`compare.py --strict`, zero discrepancies, as without row mode) and
**all 60 row-mode runs give records identical to T = 0**, @PG line aside. This holds on the branch and
again on main after the merge (`work/himerge/hirows_validate`).

**Engine and pair validation on main** (`ALN_EXTRA="--hi-rows 1024"` for `run_engine_validation.sh` and
`run_pair_validation.sh`, against runs with `--hi-rows 0`): all 10 single-end sets pass every check
(oracle in both scorings, bwa samse, superset), all 15 paired sets have 0 unexplained differences from bwa
sampe, and every output file (20 single-end, 60 paired-end) is identical to the one at T = 0, which is
itself identical to the output of main before the merge.

**Re-validation after the fixes of 2026-10-30** (section 3.1; `work/hifix`, binary before the text-mode
`-e` change, which these GAPE runs do not reach): oracle validation 80/80 runs ok and 60/60 row-mode runs
identical to T = 0; the new seeding runs of `run_hirows_validation.sh` (`SEED_OPTS="-n 0.04"`, i.e. bwa's
`-l 32 -k 2`, ten sets, both scorings, text mode on and off at T = 64/1024/16384) all 140 identical to text
mode off at T = 0. Engine validation 10/10 sets and pair validation 15/15 sets (0 unexplained) at T = 0 and
1024, T = 1024 identical to T = 0. Against the outputs before the fixes, one record changed: a pair mate in
ch_dmid (`--bwa-compat`) whose two tied alignments now resolve to `85M1D34M1D6M`, the CIGAR bwa prints,
instead of `85M1D34M1I5M`. The verifier's real-data case (all of vi_dhigh `reads.bam`, bwa's defaults,
4 threads):

| | default T = 0 / 1024 | records differing | `--bwa-compat` T = 0 / 1024 | records differing |
|---|---|---:|---|---:|
| mapped before the fixes | 97,137 / 97,135 | 2 | 83,233 / 83,200 | 35 |
| mapped after | 97,154 / 97,154 | 0 | 86,146 / 86,146 | 0 |
| CPU s before → after (T = 0; T = 1024) | 3.29 → 3.05; 4.01 → 3.24 | | 3.59 → 3.57; 5.01 → 3.62 | |

At T = 0 more reads map because text mode no longer spends the seed's `-k` on transitions: with
`--bwa-compat` that had acted like part of bwa's DNA seed. The RY seed is the documented relaxation, so the
compat output is a larger superset of bwa's at `-l 32`: on the merged vi_dhigh reads bwa maps 82,226, compat
83,188 before and 86,095 after, with 0 reads that bwa maps and BreWeRY does not in both cases. aDNA runs
(`-l 16500`) do not change. Row mode is off for these reads now (all are longer than 32 bp), hence the lower
CPU at T = 1024.

**Final-code check (2026-11-05)**, with the final sources (text-mode `-e` change and queue-entry layout
included; `work/hifix/final`, `work/hifix/repro_final`): Release and ASan ctest 29/29. Each of the verifier's
repros (seed r62, rCRS `mt_0014574`, the 430 planted seed reads, `-e 3` c3056/c3049/repro_gape, the ties
c6074/t2196, the stale `.ryhi`) still fails with the binary before the fixes and passes with the final
binary: the same records at every threshold and with text mode on and off, and an error for the stale
plane. The engine (10/10), pair (15/15, 0 unexplained) and oracle (80/80, 60/60 identical, 140/140 seeded
runs identical) validations pass again, and every engine and pair output at T = 0 and 1024 is
record-identical to the run with the binary of the paragraph above. CPU on rCRS vi_extreme 20k, 1 thread,
best of 3, before the fixes → final: 1.83 → 1.79 s (default), 2.94 → 3.00 s (`--bwa-compat`) at
`-l 16500`; 0.47 → 0.47 s and 0.56 → 0.54 s at bwa's defaults (mapped compat reads 8,822 → 9,382, the
text-mode seed fix).

**Final-code fuzz (2026-11-05)**, `work/hifix/fuzz` with the final binary: 60 random-reference cases (24 with seeding, `-e`, and text mode on/off; 20 with the verifier's shipped option sets; 16 with every option family plus `-t 8`), 24 runs each, at thresholds from 1 to INT_MAX, single-end, paired and mixed input, both scorings. Every row-mode output is record-identical to T = 0. The only differences are 4 between text mode on and off at T = 0 in seeded cases (c7002, c7007, c7009, c7015). Each one is the residual of section 3.1: the alignment that text mode off reports breaks the seed (for example 7M1I43M with `-l 40 -k 1`, and 27M2D6M with `-l 32`) and comes from the DP of another path.

## 5. Measurements

`brewery aln -n 0.01 -o 2 -l 16500 [--bwa-compat] --hi-rows T` with every other option at its default;
Release build (gcc 9.4, `-O3`), a shared 8-core Cascade Lake (BMI2). Speed is compared by **CPU time**
(user + sys of `/usr/bin/time`): the machine is shared, and the wall time at `-t 8` swings with single slow
reads (c21_hum, `--bwa-compat`, on the branch: 11.2 s at T = 0, 4.9 s at T = 1024, 9.8 s at T = 16384).
Every run is a `bench/run_hirows.sh` run (section 7); "same as T = 0" compares the records, @PG line aside,
with those of T = 0 in the same scoring.

| set | reference (BWT rows) | records | content |
|---|---|---:|---|
| `vi_dhigh`, `vi_extreme`, `ch_extreme` | rCRS (33,139) | 135,599 / 135,601 / 138,027 | all of `data/sim/rcrs/<set>/reads.bam` (`docs/research/rcrs_benchmark.md`): 131,000 molecules (76% mt, 1% NuMT, 23% bacterial), merged reads and the mates of unmerged pairs, aligned single-end; `ch` molecules are longer (merged mean 64 bp, against 53 bp) |
| `c21_hum` | hg38 chr21 (93,419,953) | 14,041 | the endogenous reads of `bench/sim_adna.py --ref chr21.fa --contam-fasta NC_000913.3.fa --contam-frac 0.3 -n 20000 --seed 42` (ds library, default damage) |
| `c21_mix2k` | hg38 chr21 | 2,000 | the first 2,000 reads of the same simulation: 1,448 endogenous, 302 *E. coli*, 250 random |

### 5.1 On main, one thread

Main after the merge: indexes with the automatic SA interval (rCRS 1, chr21 16; the chr21 index of
`bench/run_chr21_speed.sh` extended with `--add-hi-plane`), so text mode `Auto` is on in both scorings on
rCRS and only with `--bwa-compat` on chr21; `-m 8000000`, `--max-verify 0`. Each configuration ran twice
(`-t 1`, four runs at a time, load average 1-4); the CPU time is the mean of the two runs, which agree
within 5%.

| set | scoring | T | CPU s (run 1 / run 2) | vs T = 0 | entries expanded | with row sets | dropped, no row | positions verified | rows continued on the text | peak RSS MB | same as T = 0 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| vi_dhigh | default | 0 | 26.2 (26.0 / 26.4) |  | 421 M |  |  | 115 k | 63.6 M | 648 | - |
| vi_dhigh | default | 1024 | 31.6 (32.1 / 31.0) | +21% | 230 M | 58% | 30.6 M | 100 k | 19.8 M | 589 | yes |
| vi_dhigh | default | 16384 | 28.5 (28.6 / 28.4) | +9% | 179 M | 60% | 30.1 M | 99.2 k | 12.4 M | 476 | yes |
| vi_dhigh | compat | 0 | 12.9 (12.8 / 13.1) |  | 160 M |  |  | 111 k | 23.1 M | 183 | - |
| vi_dhigh | compat | 1024 | 13.5 (13.3 / 13.8) | +5% | 56.3 M | 68% | 15.4 M | 93.7 k | 562 k | 171 | yes |
| vi_dhigh | compat | 16384 | 14.6 (14.3 / 14.9) | +13% | 37.4 M | 66% | 10.8 M | 93.1 k | 229 k | 161 | yes |
| vi_extreme | default | 0 | 28.3 (28.7 / 27.9) |  | 449 M |  |  | 115 k | 67.5 M | 541 | - |
| vi_extreme | default | 1024 | 34.7 (33.9 / 35.5) | +22% | 248 M | 60% | 33.4 M | 101 k | 20.4 M | 625 | yes |
| vi_extreme | default | 16384 | 31.7 (31.9 / 31.5) | +12% | 202 M | 61% | 33.3 M | 99.7 k | 13.5 M | 581 | yes |
| vi_extreme | compat | 0 | 20.8 (21.2 / 20.4) |  | 290 M |  |  | 109 k | 45.7 M | 179 | - |
| vi_extreme | compat | 1024 | 19.0 (19.4 / 18.6) | -9% | 83.1 M | 78% | 26.9 M | 78.9 k | 979 k | 163 | yes |
| vi_extreme | compat | 16384 | 17.7 (18.0 / 17.4) | -15% | 50 M | 77% | 17.7 M | 75.7 k | 317 k | 158 | yes |
| ch_extreme | default | 0 | 100.9 (100.5 / 101.3) |  | 1.54 G |  |  | 123 k | 250 M | 682 | - |
| ch_extreme | default | 1024 | 121.3 (122.6 / 120.0) | +20% | 884 M | 55% | 96.9 M | 104 k | 102 M | 686 | yes |
| ch_extreme | default | 16384 | 111.8 (111.8 / 111.8) | +11% | 796 M | 55% | 101 M | 103 k | 86.4 M | 765 | yes |
| ch_extreme | compat | 0 | 31.4 (30.7 / 32.0) |  | 461 M |  |  | 116 k | 76.4 M | 244 | - |
| ch_extreme | compat | 1024 | 27.4 (27.5 / 27.4) | -13% | 131 M | 75% | 42.5 M | 77.8 k | 1.88 M | 193 | yes |
| ch_extreme | compat | 16384 | 24.1 (24.3 / 23.9) | -23% | 78.9 M | 73% | 27.6 M | 74.8 k | 552 k | 180 | yes |
| c21_mix2k | default | 0 | 53.8 (53.0 / 54.5) |  | 619 M |  |  | 645 k |  | 329 | - |
| c21_mix2k | default | 1024 | 70.9 (69.3 / 72.6) | +32% | 287 M | 75% | 49.4 M | 400 k |  | 362 | yes |
| c21_mix2k | default | 16384 | 102.3 (101.3 / 103.4) | +90% | 240 M | 85% | 43 M | 276 k |  | 358 | yes |
| c21_mix2k | compat | 0 | 65.5 (65.8 / 65.3) |  | 383 M |  |  | 1.13 M | 41.9 M | 247 | - |
| c21_mix2k | compat | 1024 | 38.9 (39.6 / 38.2) | -41% | 135 M | 69% | 30 M | 587 k | 674 k | 277 | yes |
| c21_mix2k | compat | 16384 | 69.4 (68.8 / 70.0) | +6% | 85.8 M | 81% | 19.9 M | 297 k | 683 k | 277 | yes |
| c21_hum | default | 0 | 9.1 (9.0 / 9.2) |  | 13.1 M |  |  | 3.84 M |  | 324 | - |
| c21_hum | default | 1024 | 9.8 (9.8 / 9.7) | +7% | 9.53 M | 56% | 641 k | 3.55 M |  | 364 | yes |
| c21_hum | default | 16384 | 10.9 (10.9 / 11.0) | +20% | 8.81 M | 64% | 623 k | 2.82 M |  | 361 | yes |
| c21_hum | compat | 0 | 22.7 (23.2 / 22.2) |  | 73.2 M |  |  | 6.04 M | 4.94 M | 253 | - |
| c21_hum | compat | 1024 | 19.2 (19.5 / 18.8) | -16% | 34.3 M | 50% | 4.81 M | 4.51 M | 255 k | 276 | yes |
| c21_hum | compat | 16384 | 33.9 (34.1 / 33.6) | +49% | 27.9 M | 58% | 3.7 M | 2.72 M | 422 k | 283 | yes |

* **Every record is identical to T = 0**, in both runs. ch_extreme (default scoring) is the only set that
  reaches `-m 8000000`: 10 reads at T = 0 and T = 1024, 6 at T = 16384, with the same records.
* **`--bwa-compat`:** T = 1024 gains on chr21 (-41% on c21_mix2k, -16% on c21_hum) and on the two most
  damaged rCRS sets (-9%, -13%), and loses 5% on vi_dhigh. T = 16384 gains more on those rCRS sets (-15%,
  -23%) and loses on the others, up to +49% on c21_hum.
* **Default scoring:** slower at every threshold, +7% to +32% at T = 1024 and up to +90% at T = 16384.
* **Cost per expanded entry** (CPU / entries): rCRS default 62-65 ns at T = 0 against 137-140 ns at
  T = 1024; rCRS `--bwa-compat` 68-81 against 210-240 ns; c21_mix2k 87 / 247 / 427 ns (default) and 171 /
  289 / 809 ns (`--bwa-compat`) at T = 0 / 1024 / 16384. Row mode still expands 1.4-3.5 times fewer
  entries at T = 1024, but each costs 1.5-3.2 times more.
* **Per read on chr21 at T = 0:** an endogenous read costs 0.65 ms of CPU (c21_hum, default; 1.6 ms with
  `--bwa-compat`), a contaminant about 96 ms (c21_mix2k: 53.8 s, about 0.9 s of it for its endogenous
  reads; `--bwa-compat` about 115 ms).

### 5.2 Why the gains of the branch shrank

CPU seconds at `-t 1`, T = 0 and T = 1024, on the branch before the merge (sections 5.3-5.5: rCRS index
with SA interval 32, text mode only with `--bwa-compat`, `-m 2000000`, `--max-verify 10000`) and on main:

| set | scoring | branch T = 0 | branch T = 1024 | main T = 0 | main T = 1024 |
|---|---|---:|---:|---:|---:|
| vi_dhigh | default | 93.9 | 98.8 (+5%) | 26.2 | 31.6 (+21%) |
| vi_dhigh | compat | 78.9 | 30.1 (-62%) | 12.9 | 13.5 (+5%) |
| vi_extreme | default | 104.6 | 113.0 (+8%) | 28.3 | 34.7 (+22%) |
| vi_extreme | compat | 140.1 | 48.1 (-66%) | 20.8 | 19.0 (-9%) |
| ch_extreme | default | 185.1 | 217.2 (+17%) | 100.9 | 121.3 (+20%) |
| ch_extreme | compat | 223.3 | 70.8 (-68%) | 31.4 | 27.4 (-13%) |
| c21_mix2k | default | 123.2 | 96.9 (-21%) | 53.8 | 70.9 (+32%) |
| c21_mix2k | compat | 188.9 | 81.7 (-57%) | 65.5 | 38.9 (-41%) |
| c21_hum | default | 18.6 | 10.7 (-42%) | 9.1 | 9.8 (+7%) |
| c21_hum | compat | 51.0 | 32.5 (-36%) | 22.7 | 19.2 (-16%) |

Main at T = 0 is already faster than the branch at T = 1024 on every set. What row mode saved on the
branch, main now saves more cheaply:

* **rCRS: dense SA, text mode and the DNA-aware D array.** With SA interval 1 a locate is one array read,
  so text mode runs in both scorings and the D array is made DNA-aware from intervals of up to 64 rows
  (`SearchParams::bound_rows`). Single rows and small intervals are then filtered by DNA, which is what row
  mode did, without its per-entry work: `--bwa-compat` vi_dhigh at T = 0 expands 160 M entries on main
  against 465 M on the branch (136 M with row mode there). Row mode still cuts the tree to 56 M, but an
  entry with a row set costs about three times a plain one, so the total does not drop.
* **chr21, default scoring: cheap verification.** On the branch row mode paid for itself by verifying fewer
  candidates of short contaminants (positions verified 528 k → 318 k on c21_mix2k). Main rejects those with
  the bit-vector bound before the gapped DP (`GappedAligner::min_differences`), so verification is cheap
  and only the row pass's own cost remains (+32%). The caps also changed: the branch's c21_hum gain came
  from `--max-verify` sampling (section 5.5).
* **chr21, `--bwa-compat`: still a gain.** With SA interval 16 every row text mode locates costs about 8 LF
  steps. Row mode replaces most of those locates (rows continued on the text 41.9 M → 674 k on c21_mix2k)
  and the tree shrinks 2.8 times, so it keeps -41% on c21_mix2k and -16% on c21_hum at T = 1024. Larger
  thresholds lose on chr21 because the intervals of repeats stay large for many steps (c21_mix2k: 809 ns
  per entry at T = 16384).

### 5.3 The branch before the merge: one thread

The hi-plane branch (2026-10-28, before the merge): rCRS index with SA interval 32 (then the default), text
mode only with `--bwa-compat`, `-m 2000000`, `--max-verify 10000`, and none of main's later speed fixes
(section 5.2). There an endogenous chr21 read cost 1.3 ms of CPU at T = 0 (c21_hum) and a contaminant about
220 ms (c21_mix2k: 123 s, about 2 s of it for its endogenous reads), so c21_mix2k mostly measures the
backtracking of reads that find no hit. The T = 0 records were identical at `-t 1` and `-t 8` for every set
and scoring.

| set | scoring | T | CPU s | vs T = 0 | entries expanded | with row sets | dropped, no row | positions verified | rows continued on the text | peak RSS MB | same as T = 0 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| vi_dhigh | default | 0 | 93.9 |  | 1.27 G |  |  | 134 k |  | 279 | - |
| vi_dhigh | default | 64 | 118.6 | +26% | 786 M | 92% | 90.7 M | 105 k |  | 345 | yes |
| vi_dhigh | default | 1024 | 98.8 | +5% | 600 M | 96% | 97.3 M | 101 k |  | 319 | yes |
| vi_dhigh | default | 16384 | 85.2 | -9% | 467 M | 97% | 91.3 M | 99.3 k |  | 314 | yes |
| vi_dhigh | compat | 0 | 78.9 |  | 465 M |  |  | 121 k | 72.3 M | 210 | - |
| vi_dhigh | compat | 64 | 40.7 | -48% | 230 M | 64% | 54 M | 97.6 k | 7.42 M | 194 | yes |
| vi_dhigh | compat | 1024 | 30.1 | -62% | 136 M | 74% | 41.2 M | 94.1 k | 1.48 M | 179 | yes |
| vi_dhigh | compat | 16384 | 25.6 | -68% | 82.9 M | 71% | 26.9 M | 93.1 k | 465 k | 167 | yes |
| vi_extreme | default | 0 | 104.6 |  | 1.38 G |  |  | 133 k |  | 279 | - |
| vi_extreme | default | 64 | 128.2 | +23% | 876 M | 93% | 95.5 M | 106 k |  | 341 | yes |
| vi_extreme | default | 1024 | 113.0 | +8% | 680 M | 96% | 104 M | 101 k |  | 323 | yes |
| vi_extreme | default | 16384 | 97.3 | -7% | 544 M | 97% | 99.7 M | 99.8 k |  | 316 | yes |
| vi_extreme | compat | 0 | 140.1 |  | 826 M |  |  | 125 k | 134 M | 248 | - |
| vi_extreme | compat | 64 | 68.8 | -51% | 386 M | 69% | 98.1 M | 87.9 k | 13.6 M | 227 | yes |
| vi_extreme | compat | 1024 | 48.1 | -66% | 217 M | 81% | 73 M | 79.7 k | 2.66 M | 197 | yes |
| vi_extreme | compat | 16384 | 37.0 | -74% | 124 M | 80% | 46.3 M | 75.7 k | 758 k | 176 | yes |
| ch_extreme | default | 0 | 185.1 |  | 2.49 G |  |  | 144 k |  | 338 | - |
| ch_extreme | default | 64 | 249.5 | +35% | 1.61 G | 94% | 175 M | 111 k |  | 371 | NO |
| ch_extreme | default | 1024 | 217.2 | +17% | 1.28 G | 97% | 193 M | 105 k |  | 374 | NO |
| ch_extreme | default | 16384 | 184.1 | -1% | 1.02 G | 97% | 187 M | 103 k |  | 377 | NO |
| ch_extreme | compat | 0 | 223.3 |  | 1.3 G |  |  | 135 k | 221 M | 284 | - |
| ch_extreme | compat | 64 | 107.5 | -52% | 606 M | 68% | 155 M | 88.8 k | 25.8 M | 252 | yes |
| ch_extreme | compat | 1024 | 70.8 | -68% | 343 M | 77% | 116 M | 78.9 k | 5.35 M | 207 | yes |
| ch_extreme | compat | 16384 | 50.6 | -77% | 199 M | 74% | 73 M | 74.8 k | 1.44 M | 182 | yes |
| c21_mix2k | default | 0 | 123.2 |  | 623 M |  |  | 528 k |  | 161 | - |
| c21_mix2k | default | 64 | 112.6 | -9% | 406 M | 59% | 46.5 M | 420 k |  | 174 | yes |
| c21_mix2k | default | 1024 | 96.9 | -21% | 286 M | 75% | 49.4 M | 318 k |  | 191 | yes |
| c21_mix2k | default | 16384 | 116.3 | -6% | 239 M | 85% | 43 M | 207 k |  | 189 | yes |
| c21_mix2k | compat | 0 | 188.9 |  | 486 M |  |  | 850 k | 51.9 M | 157 | - |
| c21_mix2k | compat | 64 | 107.0 | -43% | 286 M | 51% | 47.2 M | 671 k | 5.68 M | 214 | NO |
| c21_mix2k | compat | 1024 | 81.7 | -57% | 175 M | 70% | 39 M | 473 k | 789 k | 218 | NO |
| c21_mix2k | compat | 16384 | 102.3 | -46% | 127 M | 82% | 28 M | 230 k | 1.89 M | 214 | NO |
| c21_hum | default | 0 | 18.6 |  | 12.8 M |  |  | 2.83 M |  | 204 | - |
| c21_hum | default | 64 | 12.7 | -32% | 10.4 M | 41% | 692 k | 2.74 M |  | 248 | NO |
| c21_hum | default | 1024 | 10.7 | -42% | 8.39 M | 52% | 637 k | 2.53 M |  | 197 | NO |
| c21_hum | default | 16384 | 17.5 | -6% | 8.51 M | 64% | 655 k | 1.93 M |  | 255 | NO |
| c21_hum | compat | 0 | 51.0 |  | 59.7 M |  |  | 4.5 M | 4.18 M | 206 | - |
| c21_hum | compat | 64 | 39.0 | -24% | 45.4 M | 34% | 4.74 M | 3.91 M | 583 k | 262 | NO |
| c21_hum | compat | 1024 | 32.5 | -36% | 35.4 M | 51% | 4.58 M | 3.17 M | 251 k | 255 | NO |
| c21_hum | compat | 16384 | 51.9 | +2% | 30 M | 60% | 3.25 M | 1.73 M | 483 k | 243 | NO |

"with row sets" is the share of the expanded entries that carried a row set; "dropped, no row" counts the
entries whose rows all died; "rows continued on the text" is text mode (`--bwa-compat` only). The runs
marked NO differ from T = 0 only through the caps (section 5.5).

### 5.4 The branch: eight threads, more thresholds

CPU seconds at `-t 8`, with the change against T = 0 at `-t 8`. The `-t 8` CPU times differ from the
`-t 1` ones by -11% to +17%, not uniformly (memory traffic, the shared machine), so each thread count is
compared with its own T = 0.

| set | scoring | T = 0 | T = 64 | T = 1024 | T = 16384 | T = 65536 |
|---|---|---:|---:|---:|---:|---:|
| vi_dhigh | default | 104.3 | 120.2 (+15%) | 114.4 (+10%) | 83.1 (-20%) | 75.9 (-27%) |
| vi_dhigh | compat | 80.1 | 39.9 (-50%) | 30.9 (-61%) | 28.0 (-65%) | 25.6 (-68%) |
| vi_extreme | default | 100.5 | 125.1 (+24%) | 115.2 (+15%) | 106.3 (+6%) | 96.9 (-4%) |
| vi_extreme | compat | 143.4 | 68.3 (-52%) | 47.2 (-67%) | 36.4 (-75%) | 33.1 (-77%) |
| ch_extreme | default | 217.3 | 270.3 (+24%) | 213.0 (-2%) | 183.1 (-16%) | 168.3 (-23%) |
| ch_extreme | compat | 220.0 | 109.1 (-50%) | 71.8 (-67%) | 50.7 (-77%) | 47.6 (-78%) |

| set | scoring | T = 0 | T = 64 | T = 256 | T = 1024 | T = 4096 | T = 16384 |
|---|---|---:|---:|---:|---:|---:|---:|
| c21_mix2k | default | 120.5 | 109.3 (-9%) | 108.7 (-10%) | 93.1 (-23%) | 100.2 (-17%) | 112.0 (-7%) |
| c21_mix2k | compat | 169.7 | 108.7 (-36%) | 88.2 (-48%) | 77.9 (-54%) | 78.0 (-54%) | 101.5 (-40%) |
| c21_hum | default | 18.3 | 12.4 (-32%) | 14.1 (-23%) | 10.2 (-44%) | 16.9 (-8%) | 17.4 (-5%) |
| c21_hum | compat | 47.1 | 34.5 (-27%) | 35.3 (-25%) | 31.1 (-34%) | 32.3 (-31%) | 50.5 (+7%) |

What the numbers show:

* **`--bwa-compat`: a large gain.** -48% to -78% CPU on rCRS at every threshold, more with a larger T;
  -24% to -57% on chr21 up to T = 4096, best at T = 1024, and none left on c21_hum at T = 16384 (+2%,
  +7% at `-t 8`). Every transition counts, so damaged rows die early (37-49% of the rCRS entries with row
  sets end with no row left), and the row sets take over most of text mode (rows continued on the text:
  72.3 M → 1.48 M on vi_dhigh at T = 1024), each of whose rows costs an SA lookup.
* **Default scoring: mixed.** Damage is free, so fewer rows die (12-20% of the row-set entries on rCRS),
  while an expanded entry with a row set costs about 2.2 times a plain one (vi_dhigh, `-t 1`: 74 ns per
  expanded entry at T = 0, 165 ns at T = 1024, where 96% of them carry a row set). On rCRS row mode is
  slower up to T = 1024 (+5% to +35% at `-t 1`) and gains only from T = 16384 (-1% to -9% at `-t 1`; down
  to -27% at T = 65536, `-t 8`):
  verification is about 1% of the instructions there (callgrind, 2,000 vi_dhigh reads), so only a smaller
  tree can pay for the rows. This is the outcome `fast_search.md` §8.1 projected for row mode under
  bwa-style backtracking. On chr21, where locating and verifying weigh more, row mode gains at every
  threshold, most at T = 1024 (-21% on c21_mix2k; -42% on c21_hum, which section 5.5 qualifies).
* **Large thresholds lose on chr21.** The kernel work of a step grows with the rows of the set (16,384 rows
  with 3 counter planes are 1,024 words), and on a 93 M-row index the intervals of repeats stay large for
  many steps; on the 33 k-row rCRS index they shrink to a few rows within a few steps. On c21_mix2k
  (default scoring) an expanded entry costs 198 ns at T = 0, 339 ns at T = 1024 and 487 ns at T = 16384.
  T = 16384 or more is the best threshold on rCRS and among the worst on chr21; T = 1024 is the best on chr21
  in both scorings.
* **Memory.** Peak RSS changes by -53% to +39% against T = 0: the queue shrinks with the expanded entries,
  and each thread's arena adds up to 32 MB.

### 5.5 The branch: the caps `-m` and `--max-verify`

The runs marked NO differ from T = 0 only through the engine's two lossy caps:

* `-m`: a search stops at 2,000,000 queued entries. Row mode expands fewer entries, so fewer searches stop
  (ch_extreme, default scoring: 50 at T = 0, 24-32 with row mode), and those reads come out more complete.
* `--max-verify`: a read with more than 10,000 candidate rows is verified on a sample (section 3). Row mode
  verifies fewer rows, so it samples fewer reads (c21_mix2k, `--bwa-compat`: 27 at T = 0, 3-18 with row
  mode) and draws the samples from rows that can still be accepted.

At most 17 of the 14,041 records differ (c21_hum, `--bwa-compat`, `-t 8` runs; 2-5 with the default
scoring; one record in c21_mix2k `--bwa-compat` and one in ch_extreme default). With both caps lifted
(`EXTRA="--max-verify 2000000000 -m 30000000"`; `-t 3` on rCRS, `-t 2` on chr21) **every row-mode output
equals T = 0's**:

| set | scoring | T | capped: -m aborts | sampled reads | CPU s | vs T = 0 | same as T = 0 | uncapped: -m aborts | CPU s | vs T = 0 | same as T = 0 |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| ch_extreme | default | 0 | 50 | 0 | 185.1 |  | - | 0 | 306.8 |  | - |
| ch_extreme | default | 64 | 32 | 0 | 249.5 | +35% | NO | 0 | 377.8 | +23% | yes |
| ch_extreme | default | 1024 | 26 | 0 | 217.2 | +17% | NO | 0 | 323.6 | +6% | yes |
| ch_extreme | default | 16384 | 24 | 0 | 184.1 | -1% | NO | 0 | 272.6 | -11% | yes |
| c21_mix2k | default | 0 | 1 | 9 | 123.2 |  | - | 0 | 136.3 |  | - |
| c21_mix2k | default | 64 | 1 | 7 | 112.6 | -9% | yes | 0 | 117.9 | -13% | yes |
| c21_mix2k | default | 1024 | 1 | 5 | 96.9 | -21% | yes | 0 | 98.5 | -28% | yes |
| c21_mix2k | default | 16384 | 1 | 3 | 116.3 | -6% | yes | 0 | 113.2 | -17% | yes |
| c21_mix2k | compat | 0 | 1 | 27 | 188.9 |  | - | 0 | 209.8 |  | - |
| c21_mix2k | compat | 64 | 1 | 18 | 107.0 | -43% | NO | 0 | 125.5 | -40% | yes |
| c21_mix2k | compat | 1024 | 1 | 9 | 81.7 | -57% | NO | 0 | 85.6 | -59% | yes |
| c21_mix2k | compat | 16384 | 1 | 3 | 102.3 | -46% | NO | 0 | 106.8 | -49% | yes |
| c21_hum | default | 0 | 2 | 27 | 18.6 |  | - | 0 | 13.1 |  | - |
| c21_hum | default | 64 | 2 | 27 | 12.7 | -32% | NO | 0 | 12.6 | -3% | yes |
| c21_hum | default | 1024 | 1 | 27 | 10.7 | -42% | NO | 0 | 12.8 | -2% | yes |
| c21_hum | default | 16384 | 2 | 23 | 17.5 | -6% | NO | 0 | 13.2 | +1% | yes |
| c21_hum | compat | 0 | 6 | 62 | 51.0 |  | - | 1 | 87.9 |  | - |
| c21_hum | compat | 64 | 6 | 52 | 39.0 | -24% | NO | 1 | 92.2 | +5% | yes |
| c21_hum | compat | 1024 | 6 | 40 | 32.5 | -36% | NO | 0 | 85.1 | -3% | yes |
| c21_hum | compat | 16384 | 6 | 31 | 51.9 | +2% | NO | 0 | 97.7 | +11% | yes |

Without the caps row mode keeps its gain on c21_mix2k (T = 1024: -28% default, -59% `--bwa-compat`) and,
at T = 16384, on ch_extreme (-11%), but on c21_hum it is neutral (-3% to +11%). The capped c21_hum gains come
from the sampling. At T = 0 and `-t 8`, c21_hum costs 18.8 s of CPU with the defaults, 11.4 s with
`--max-verify 2000000000` alone and 21.4 s with `-m 30000000` alone (`--bwa-compat`: 46.3, 55.3 and
238.6 s, the last with one read at the 30 M-entry limit and 1.9 GB of RSS). Row mode with the defaults
(T = 1024) gets to 10.2 s. One c21_hum `--bwa-compat` search reaches even `-m 30000000` at T = 0 and
T = 64, none at T ≥ 1024.

### 5.6 The fold (branch)

Fold on and off (`SearchParams::hi_fold`), `-t 1`; both binaries were built with
`-g -fno-omit-frame-pointer`, so they compare with each other only:

| set | scoring | T | CPU s, fold on | fold off | change | entries expanded, on / off | dropped, no row, on / off |
|---|---|---:|---:|---:|---:|---:|---:|
| vi_dhigh | default | 1024 | 99.9 | 105.5 | -5% | 600 M / 618 M | 97.3 M / 188 M |
| vi_dhigh | default | 16384 | 87.0 | 90.0 | -3% | 467 M / 485 M | 91.3 M / 186 M |
| vi_dhigh | compat | 1024 | 30.9 | 34.5 | -10% | 136 M / 147 M | 41.2 M / 90.7 M |
| vi_dhigh | compat | 16384 | 25.7 | 28.5 | -10% | 82.9 M / 90.9 M | 26.9 M / 69.2 M |
| c21_mix2k | default | 1024 | 96.8 | 102.4 | -5% | 286 M / 291 M | 49.4 M / 86.4 M |

The fold saves 3-10% of the CPU time, expands 2-9% fewer entries and drops about half as many entries with
no row left. The records are identical with and without it (the first 5,000 ch_extreme records, T = 1024,
both scorings; `align.search_rows` covers both settings). It stays on.

## 6. Conclusions

**Improvement of this step on main** (CPU at `-t 1` against T = 0 in the same scoring, mean of two runs,
section 5.1):

| scoring, T | vi_dhigh | vi_extreme | ch_extreme | c21_mix2k | c21_hum |
|---|---:|---:|---:|---:|---:|
| `--bwa-compat`, T = 1024 | +5% | -9% | -13% | **-41%** | -16% |
| `--bwa-compat`, T = 16384 | +13% | -15% | -23% | +6% | +49% |
| default, T = 1024 | +21% | +22% | +20% | +32% | +7% |
| default, T = 16384 | +9% | +12% | +11% | +90% | +20% |

On the branch, before main's speed fixes, the same step gave -62% to -68% (rCRS) and -36% to -57% (chr21)
with `--bwa-compat` at T = 1024 (sections 5.2-5.3); most of that is now done by cheaper means (section 5.2).

* **Lossless at scale.** The 80 oracle runs, the engine and pair validations at T = 1024 (section 4) and
  every measurement on main give the records of T = 0.
* **`--bwa-compat`: a gain where locates are expensive.** At T = 1024 row mode gains on chr21 (SA interval
  16: -41% and -16%) and on the most damaged rCRS sets (-9%, -13%), and loses 5% on vi_dhigh. Enabling it
  automatically with `--bwa-compat` at T = 1024, as text mode is (`TextMode::Auto`), remains an option;
  restricting that to indexes with a sparse SA (interval 8 or more, where every text-mode locate costs
  several LF steps) would keep the chr21 gains and avoid the rCRS loss. This changes a shipped default and is
  the user's decision; it is not applied.
* **Default scoring: leave it off.** It is slower on every set at every threshold (+7% to +90%). With
  damage free, few hidden transitions count, so few rows die, and the row pass costs more per entry than it
  removes from the tree.
* **Where the hi-plane goes next.** With the default scoring the cost is the backtracking itself: on chr21,
  about 96 ms per read that finds no hit against 0.65 ms per endogenous read. Row mode cannot remove it;
  long exact RY seeds or search schemes on the bidirectional index (`fast_search.md` §2, §7; Step 2 of the
  plan) can. The hi-plane then belongs with the cheaper candidate verification (`fast_search.md` §4; Step 3):
  filtering the rows of a seed interval by DNA before they are located, where it pays no per-entry tree
  overhead (`fast_search.md` §4.4: with minU the row pass wins, 4.3 against 6.5 ms on bac_L50). The file,
  its loader, the row sets and the PEXT kernels carry over unchanged.
* **Not measured:** hg38 (needs the user's approval), and the acceptance test of `fast_search.md` §7 M6
  (bac_L30 reads with more than 5,000 candidates), which is defined on hg38 reads.

## 7. Reproduce

```bash
# build, unit and command-line tests (section 4)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j6 && (cd build && ctest)
BREWERY_TEST_SCALE=8 build/tests/brewery_tests --file test_engine_hirows.cpp     # 80,640 comparisons

# oracle validation on rCRS (needs a tools/validate/run_engine_validation.sh run in work/validate);
# also builds work/hirows_validate/index/rCRS (automatic SA interval 1) with its hi-plane
HI_ROWS="64 1024 16384" bash tools/validate/run_hirows_validation.sh work/hirows_validate
# engine and pair validation with row mode (compare the .sam files with a run without ALN_EXTRA; a new
# OUT recomputes the bwa and oracle outputs unless they are linked in from work/validate, work/pe_val)
ALN_EXTRA="--hi-rows 1024" bash tools/validate/run_engine_validation.sh work/validate_T1024
ALN_EXTRA="--hi-rows 1024" bash tools/validate/run_pair_validation.sh work/pe_val_T1024

# rCRS (section 5.1; each line was run twice). Section 5's "default" scoring is the constant model, the
# default then: since 2026-11-14 run_hirows.sh runs MODES="fixed compat" by default (--damage 0.3), so
# add MODES="constant compat" to reproduce it. The validations above take DAMAGE_MODEL (default the
# fixed default model); section 4's runs used the constant model, DAMAGE_MODEL="--damage 0.3 --damage-decay 0".
I=work/hirows_validate/index/rCRS R=data/sim/rcrs
for s in vi_dhigh vi_extreme ch_extreme; do
    THREADS=1 HI_ROWS="0 1024 16384" bash bench/run_hirows.sh work/hirows/rcrs "$I" "$s=$R/$s/reads.bam"
done

# chr21 (index 47 s, 98 MB, SA interval 16; or `brewery index --add-hi-plane PREFIX` on an index built
# without the plane, 8 s)
C=work/hirows/chr21 && mkdir -p $C
build/brewery index -p $C/chr21 data/ref/hg38_chr21/chr21.fa
python3 -I bench/sim_adna.py --ref data/ref/hg38_chr21/chr21.fa --contam-fasta \
    data/ref/ecoli_k12_mg1655/NC_000913.3.fa --contam-frac 0.3 -n 20000 --seed 42 --out $C/dmg_all.fq
awk 'NR%4==1{split($1,a,":"); keep=(a[2]=="hum")} keep' $C/dmg_all.fq > $C/dmg_hum.fq
head -n 8000 $C/dmg_all.fq > $C/mix2k.fq
THREADS=1 HI_ROWS="0 1024 16384" bash bench/run_hirows.sh work/hirows/chr21 $C/chr21 \
    "c21_mix2k=$C/mix2k.fq c21_hum=$C/dmg_hum.fq"

# the branch's further runs (sections 5.4-5.5): THREADS=8 with HI_ROWS="0 64 1024 16384 65536" (rCRS) or
# "0 64 256 1024 4096 16384" (chr21), and EXTRA="--max-verify 2000000000 -m 30000000" for the uncapped runs
```

The tables of section 5 are columns of the `measure.tsv` files (CPU = `cpu_s`; "with row sets" =
`row_pops / popped`; "dropped, no row" = `row_dead`; "rows continued on the text" = `text_rows`). The fold
comparison needs a second binary built with `SearchParams::hi_fold = false` (`BREWERY_BIN`).

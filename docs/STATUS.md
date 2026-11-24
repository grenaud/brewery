# BreWeRY status (2026-11-12)

What works, how it was validated, how it compares with bwa, and what is still missing. The design is in
[DESIGN.md](DESIGN.md), the module contracts in [DEV.md](DEV.md), the exact reference aligner used for
validation in [ORACLE.md](ORACLE.md).

**Summary.** Single-end and paired-end alignment work. Nothing bwa finds is lost: across all 18 rCRS
benchmark sets (merged reads and pairs) there are 0 endogenous reads that `bwa aln -n 0.01 -o 2 -l 16500`
places correctly and BreWeRY does not, in either mode. `--bwa-compat` reproduces bwa's samse and sampe
records, and every remaining difference has an explanation. The default mode places 99.6-99.7% of the
endogenous reads correctly at every damage level, where bwa places 71-77% on the most damaged sets.
The hi-plane and the search's row mode (`--hi-rows`) are merged; they never change a record and stay off
by default (§6.5). An independent verification found that this held only with seeding off and in GAPE
mode, and that text mode changed results with seeding on; the five findings were fixed on 2026-10-30
([HIPLANE.md](HIPLANE.md) §3.1; re-checked on the final code on 2026-11-05, HIPLANE.md §4). The residual (text mode
with a seed) awaits a decision (§7). Three problems remain open:
1. The damage model maps contaminants: 0.7-1.9% of the bacterial reads against rCRS and
   8.5% against hg38 chr21 before Step 1; since the RY budget (Step 1) far fewer (chr21: 169 of 5,959; hg38
   chr1 sets: 1,700 decoys at MAPQ ≥ 25 against bwa's 388; `--fast` 1,033). On the whole of hg38 it is the
   main weakness: 14,745 decoys at MAPQ ≥ 25 against bwa's 3,699 with the constant model, almost all 30-39 bp
   reads explained by many C→T/G→A events (§6.9). **Since S4 (2026-11-11, §6.10) the default is the
   positional damage model** (`--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`): hg38 9,435 decoys at
   MAPQ ≥ 25 (-36%) with 345 more endogenous reads placed, chr1 913 (-46%) with 22 more, at 1.3-1.8x the
   constant model's CPU (hg38 0.62x bwa). Still 2.6x bwa's decoys on hg38. **Since 2026-11-14 the default
   estimates the positional model from the input** (`--damage auto`, DESIGN §5.7); the figures in this
   document were measured with fixed models, and `--damage 0.3` gives the fixed default model of S4.
2. *(Solved by the speed plan, STEPS.md.)* CPU time was 2.4-10x bwa's on rCRS and up to 160x on
   contaminants against chr21. After Steps 1-3 the default uses 0.38x bwa's CPU on the hg38 chr1 sets,
   0.34x on rCRS and 0.52x on chr21 (`--fast`: 0.25x / 0.32x / 0.33x). On the whole of hg38 primary (§6.9):
   0.35x bwa's CPU with +18,123 endogenous reads placed correctly (83.3% against 73.6%), 5 bwa-correct reads lost.
3. *(Mostly solved since Step 1.)* Peak memory reached 1.5-1.9 GB at 4 threads on rCRS, from the search
   queues of a few unmappable reads; it is now about 0.2 GB on rCRS (`-t 4`) and 0.4 GB on chr1 (`-t 6`).

## 1. What works

| piece | state |
|---|---|
| `brewery index` | `.pac/.ann/.amb` byte-identical to `bwa index`; RY BWT by bwa's `is` / `bwt_gen`; 1-bit rank blocks; row-sampled SA, by default the densest interval up to 32 whose samples fit in 64 MiB (`auto_sa_interval`: 1 for rCRS, 16 for chr21, 32 for hg38). The hi-plane `<prefix>.ryhi` (one DNA bit per BWT row, n/8 bytes) is written by default in the same SA walk; `--no-hi-plane` skips it, `--add-hi-plane PREFIX` adds it to an existing index ([HIPLANE.md](HIPLANE.md) §1). rCRS 0.03 s; chr21 47 s with the plane (44 s without), 98 MB peak; `--add-hi-plane` on chr21 8 s. hg38 not built yet. |
| RY search | `bwt_match_gap` ported statement by statement (`ry_search.hpp`); reproduces bwa's `.sai` hits on an RY-encoded genome; gap_shadow not ported. Text mode (single rows continued on the 2-bit text, DNA-aware D array whose segments also end once no row of a small interval matches in DNA). Row mode (`--hi-rows T`, off by default): intervals of at most T rows carry row sets filtered with the hi-plane, so only rows that can still be accepted are located and verified ([HIPLANE.md](HIPLANE.md)). |
| DNA verification | ungapped and banded gapped DP pinned to the RY hit's locus, after a Myers bit-vector lower bound; returns the lowest-score alignment that `accept()` takes, exactly for rule (a) and rule (b); bwa's ksw refinement for `--bwa-compat` CIGARs. |
| single-end engine | `-q` trimming (XC), N rejection, D = `bwa_cal_maxdiff`, locus merging, bwa's reporting window with d* = max, top2b, c1/c2, MAPQ, random primary among equal best hits (seeded by read name: output independent of threads and batches), XT/X0/X1/XM/XO/XG/NM/MD/YD/XN/XA, threads. Every candidate row is verified by default (`--max-verify 0`). |
| paired-end engine | bwa sampe (`pairing.hpp`): insert size per batch (`infer_isize`), FR pairing with sampe's pair score and MAPQ rules, proper flag, RNEXT/PNEXT/TLEN, SM/AM, XA as sampe, unmapped mate placed at its mate, Smith-Waterman mate rescue (`bwa_paired_sw` with bwa's ksw; damage-aware scores by default). |
| `--damage auto` | (2026-11-13, DESIGN §5.7; the default since 2026-11-14, `--damage 0.3` for the fixed model) the positional model estimated from the input: per-distance C→T/G→A events / damageable sites of unique MAPQ ≥ 25 primaries (from CIGAR + MD, the read type's curves), binomial ML fit of (end, decay, floor), iterated until the curve moves by < `--damage-tol` and the floor by < `--damage-tol`/10 (10,000 informative reads per iteration); equals a plain `--damage E --damage-decay D --damage-floor F` run; logged and in `@PG DS`. Tested on synthetic curves (`unit.damage_auto`, `cli.damage_auto`). chr21 sim sets (50k reads, DESIGN §5.7): estimates within 0.004 (end), 0.005 (decay), 0.0004 (floor) of the fit of the true damage, 2-3 iterations; most endogenous reads at MAPQ ≥ 25 of all modes, 2.6-11x fewer contaminants than the fixed default model (`--damage 0.3`). Not yet on chr1/hg38. |
| `--damage auto-const` | (2026-11-12 as `--damage auto`, DESIGN §5.7) the constant model at a rate estimated from the input: iterated δ̂ = Σ events / Σ damageable sites of unique MAPQ ≥ 25 primaries until it moves by < `--damage-tol`, then every read (the buffered first batches again) aligned with it; equals a plain `--damage <estimate> --damage-decay 0` run; logged and in `@PG DS`; fallback 0.3 with a warning. Tested on synthetic known rates (`unit.damage_auto`, `cli.damage_auto`). chr1/hg38 (§6.11, row S4-auto): estimates within +0.0005..+0.008 of the gargammel mean rate (hg38 decoys bias it up), 3 iterations; against the fixed positional default (`--damage 0.3`) hg38 -675 endogenous correct, wrong q25 29 → 78, but vi_none decoys q25 2,402 → 586; 0.73x bwa CPU (S4 0.62x). Not the default (the default is `--damage auto` since 2026-11-14). |
| I/O | BAM/SAM/CRAM/FASTQ(.gz) from files, `-`, `/dev/fd/N`, FIFOs; merged + paired reads in one BAM; two-file and interleaved FASTQ pairs; aux passthrough; input order kept. |

Tests: 25 unit + 4 command-line CTest entries. All pass in Release (gcc 9.4, about 15 s) and in
ASan+UBSan+LSan (about 80 s, no leaks). New in this round:
* `unit.pairing`: infer_isize, pairing, bwa_sw_core and the rescue windows, against verbatim bwa code.
* `align.engine.pairs_follow_sampe` and `align.engine.ry_repeat_with_one_dna_match`.
* `align.search_text.multi_row_bound` and `align.verify.banded_min_differences_vs_dp`.
* `index.build.auto_sa_interval`.
* A paired-end step in `cli.align`: 122 pairs, where `--bwa-compat` must equal bwa sampe record by
  record and the default mode must map every mate bwa maps.
* The hi-plane and row mode (merged on 2026-10-28, [HIPLANE.md](HIPLANE.md) §4): `unit.idx_hiplane`,
  `unit.row_set`, `unit.search_rows` (against brute-force enumeration, and the arena accounting with the
  window) and `unit.engine_hirows` (engine output identical with row mode on and off, also with `-l 32`
  and `-e 3`, and with text mode on and off; a `.ryhi` of another `.pac` is rejected);
  `verify.representative_order_is_total` (2026-10-30, HIPLANE.md §3.1).

## 2. Single-end validation

All runs use bwa's aDNA options `-n 0.01 -o 2 -l 16500`, 4 threads, and the merged reads of the
gargammel/leeHom rCRS simulations (`data/sim/rcrs`, `docs/research/rcrs_benchmark.md`). These are the
six `perfect_vi_*` sets (26,200 reads each, no sequencing errors or adapters) and all reads of `vi_none`,
`vi_dhigh`, `vi_extreme` and `vi_ssextreme` (about 126,400 merged reads each): 662,748 reads in all.
Each set has 76% endogenous mitochondrial reads, 1% NuMT reads and 23% bacterial reads (both decoys).
Reproduce with `bash tools/validate/run_engine_validation.sh` (results in
`work/validate/`; tables by `python3 -I tools/validate/status_tables.py work/validate`). The tables
below were made under the constant model, then the default; since 2026-11-14 the script gives BreWeRY and
the oracle the same fixed model, `DAMAGE_MODEL` (default the fixed default model, `--damage 0.3`), and
`DAMAGE_MODEL="--damage 0.3 --damage-decay 0"` reproduces these conditions. The final
binary of this round was re-validated, in about 12 minutes. After the hi-plane merge (2026-10-28) the
validation was re-run with `--hi-rows 0` and with `--hi-rows 1024` (`ALN_EXTRA`, `work/himerge/validate_T*`):
every check passes, and every SAM file is identical to the one below (row mode on and off, before and after
the merge).

Step 1 (the RY budget, §6.6) changed the default search space, so the validation was re-run with the
default `--ry-err 0.005` (2026-11-09, `work/s1/validate_default`); the oracle applies the same budget
(ORACLE.md P5). Every check passes. (a) and (b) are unchanged in kind; in (c) 22 reads that bwa maps
(vi_none 17, vi_dhigh 3, vi_ssextreme 2; the perfect sets none) have more RY differences than `k_RY`,
are unmapped by the oracle too, and are reported apart, not as failures. The tables below are from the
pre-Step 1 binary (`k_RY = D`, the same as `--ry-err 0.02`).

**(a) BreWeRY against the oracle (compare.py --strict; locus-level X0/X1/MAPQ)**

| dataset | reads | default: mapped | score/X0/X1/MAPQ equal | discrepancies | compat: mapped | equal | discrepancies |
|---|---:|---:|---|---:|---:|---|---:|
| perfect_vi_none | 26200 | 20152 | all | 0 | 20085 | all | 0 |
| perfect_vi_single | 26200 | 20152 | all | 0 | 20085 | all | 0 |
| perfect_vi_dmid | 26200 | 20155 | all | 0 | 20081 | all | 0 |
| perfect_vi_dhigh | 26200 | 20165 | all | 0 | 19247 | all | 0 |
| perfect_vi_extreme | 26200 | 20173 | all | 0 | 15693 | all | 0 |
| perfect_vi_ssextreme | 26200 | 20179 | all | 0 | 14781 | all | 0 |
| vi_none | 126367 | 97319 | all | 0 | 96831 | all | 0 |
| vi_dhigh | 126401 | 97475 | all | 0 | 92817 | all | 0 |
| vi_extreme | 126399 | 97530 | all | 0 | 74906 | all | 0 |
| vi_ssextreme | 126381 | 97484 | all | 0 | 71161 | all | 0 |

**(b) BreWeRY --bwa-compat against bwa aln + samse (pair_compare.py compat)**

| dataset | both mapped | bwa only | BreWeRY only | same position | same CIGAR/MD/NM/XM/XO/XG | X0/X1/MAPQ equal | explained differences | unexplained |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| perfect_vi_none | 20084 | 0 | 1 | 20084 | 20084 | 20084 | 1 junction (BreWeRY maps, bwa's hit crosses the origin) | 0 |
| perfect_vi_single | 20084 | 0 | 1 | 20084 | 20084 | 20084 | 1 junction (BreWeRY maps, bwa's hit crosses the origin) | 0 |
| perfect_vi_dmid | 20081 | 0 | 0 | 20081 | 20081 | 20081 | none | 0 |
| perfect_vi_dhigh | 19247 | 0 | 0 | 19247 | 19247 | 19247 | none | 0 |
| perfect_vi_extreme | 15693 | 0 | 0 | 15693 | 15693 | 15693 | none | 0 |
| perfect_vi_ssextreme | 14781 | 0 | 0 | 14781 | 14781 | 14781 | none | 0 |
| vi_none | 96824 | 0 | 7 | 96824 | 96824 | 96822 | 7 junction (BreWeRY maps, bwa's hit crosses the origin); 1 span vs locus; 1 bwa SA dedup | 0 |
| vi_dhigh | 92816 | 0 | 1 | 92815 | 92815 | 92815 | 1 junction (BreWeRY maps, bwa's hit crosses the origin); 1 tie choice; 1 bwa SA dedup | 0 |
| vi_extreme | 74905 | 0 | 1 | 74905 | 74905 | 74905 | 1 junction (BreWeRY maps, bwa's hit crosses the origin) | 0 |
| vi_ssextreme | 71159 | 0 | 2 | 71159 | 71159 | 71159 | 2 junction (BreWeRY maps, bwa's hit crosses the origin) | 0 |

**(c) Superset and accuracy against the gargammel truth (default mode; pair_compare.py superset, bench/eval_gargammel.py, tolerance 10 bp)**

| dataset | bwa mapped | BreWeRY mapped | lost | BreWeRY only: mt correct / wrong | BreWeRY only: bact / NuMT | mt correct bwa -> BreWeRY | bact FP bwa -> BreWeRY | NuMT mapped bwa -> BreWeRY |
|---|---:|---:|---:|---|---|---|---|---|
| perfect_vi_none | 20084 | 20152 | 0 | 2 / 0 | 43 / 23 | 99.72% -> 99.72% | 0 -> 43 | 141 -> 164 |
| perfect_vi_single | 20084 | 20152 | 0 | 2 / 0 | 43 / 23 | 99.72% -> 99.72% | 0 -> 43 | 141 -> 164 |
| perfect_vi_dmid | 20081 | 20155 | 0 | 2 / 0 | 46 / 26 | 99.72% -> 99.72% | 0 -> 46 | 138 -> 164 |
| perfect_vi_dhigh | 19247 | 20165 | 0 | 806 / 0 | 56 / 56 | 95.69% -> 99.72% | 0 -> 56 | 108 -> 164 |
| perfect_vi_extreme | 15693 | 20173 | 0 | 4325 / 0 | 64 / 91 | 78.10% -> 99.72% | 0 -> 64 | 73 -> 164 |
| perfect_vi_ssextreme | 14781 | 20179 | 0 | 5237 / 0 | 71 / 90 | 73.53% -> 99.71% | 0 -> 71 | 76 -> 166 |
| vi_none | 96824 | 97319 | 0 | 15 / 0 | 332 / 148 | 99.70% -> 99.72% | 0 -> 332 | 704 -> 852 |
| vi_dhigh | 92816 | 97475 | 0 | 3932 / 0 | 394 / 333 | 95.64% -> 99.71% | 0 -> 394 | 519 -> 852 |
| vi_extreme | 74905 | 97530 | 0 | 21679 / 0 | 447 / 499 | 77.26% -> 99.72% | 0 -> 447 | 357 -> 856 |
| vi_ssextreme | 71159 | 97484 | 0 | 25386 / 1 | 451 / 487 | 73.39% -> 99.70% | 0 -> 451 | 373 -> 860 |

### 2.1 Remaining differences from bwa, all explained

* **junction** (BreWeRY maps, bwa does not). The read spans the circular origin of rCRS. bwa's best hit runs
  across the end of F into rc(F) (its text has no separator), so `bwa_sa2pos` leaves the read unmapped.
  BreWeRY and the oracle never align across that junction or a contig end; they report the best alignment
  that does not cross it. The oracle's `--junctions` flag shows the crossing alignment's score.
* **junction unmapped** (pairs only). bwa sampe prints the MAPQ of a junction-crossing best hit on the
  record it leaves unmapped.
* **tie choice.** Several loci share the best score, and bwa and BreWeRY each draw one at random.
* **bwa SA dedup** (ORACLE.md §3.2). bwa drops a gapped hit whose SA interval equals an earlier hit's.
  This also merges two loci whose aligned strings start at the same position of bwa's text, so bwa's
  X0/X1 are smaller than the true counts. BreWeRY reports the true (oracle) counts.
* **span vs locus.** bwa counts SA occurrences, so one locus reached with two reference lengths counts
  twice. BreWeRY counts loci (strand, position), as the oracle's locus-level counts do. When bwa's two
  spans differ in length, its refinement can also print a different CIGAR for the same locus.
* **bwa queue limit** (chr21 only). bwa's own `-m 2000000` stops its search before it finds the hit.
  `bwa aln -m 50000000` then maps these reads exactly where BreWeRY does.

Apart from these, the two agree read for read: mapped set, POS, strand, CIGAR, MD, NM, XM, XO, XG, X0,
X1, MAPQ.

### 2.2 Default (damage-aware) mode

* **Superset:** no read that bwa maps is lost (column "lost" in table (c)).
* **Rescues:** 61,387 endogenous reads are mapped only by BreWeRY, and all but one are placed correctly
  (truth, 10 bp tolerance). On the damaged sets the endogenous mapping rate rises from 73-96% (bwa) to
  99.7%. The exception (vi_ssextreme, mt_0090372) is a 25 bp read with 9 C→T events. A spurious locus
  scores 5 units better than the true one, exactly as the oracle says, so the read is placed there with
  MAPQ 23 and the true locus goes to XA.
* **No moves on rCRS:** every endogenous read that both map is placed correctly by both (chr21 does have
  some, §5).
* **Decoys:** rule (b) also accepts some contaminants; see §4.3 and §5.

### 2.3 Bugs found by validation

Earlier rounds (oracle comparison on rCRS) found and fixed four bugs:
1. The gapped DP merged neighbouring loci.
2. bwa's refinement moved POS in default mode.
3. Rule (b) was only checked on one alignment per gap class.
4. `--bwa-compat` blew up on damaged reads; text mode fixed this.

All four have tests (DEV.md §3). This round, chr21 (§5) found two ways in which BreWeRY lost hits that bwa
finds:

5. **`--max-verify` sampling lost unique hits.** Reads whose RY image is repetitive have thousands of
   RY-identical loci, of which only one matches in DNA. For example, r0017835 is (TC)n, so its RY image
   is Y^50. With the old default cap of 10,000 rows per read, the sample usually missed that locus. The
   default mode then printed a 5-mismatch alignment elsewhere with MAPQ 0, and `--bwa-compat` left the
   read unmapped. With the old defaults (cap 10,000, `-m 2000000`), `--bwa-compat` lost 7 of the 19,969
   reads bwa maps among the 20,000 chr21 endogenous reads and placed 6 of bwa's unique hits elsewhere;
   102 reads were sampled. With the new defaults both counts are 0. The default
   is now to verify every row (`--max-verify 0`), as DESIGN §5 specifies. On chr21 this costs 13% more
   CPU in the default mode and saves 13% in `--bwa-compat`. Test: `align.engine.ry_repeat_with_one_dna_match`.
6. **The queue limit lost hits.** Two 124-135 bp reads in GGGCAGG-like RY repeats need a queue of 4.4
   and 4.7 million entries, where bwa's DNA search stays under its 2,000,000. BreWeRY's default `-m` is
   now 8,000,000 (DEV.md §4.4).

## 3. Paired-end validation (bwa sampe)

`bash tools/validate/run_pair_validation.sh` (damage-aware runs: `DAMAGE_MODEL`, default `--damage 0.3`;
these results are of the constant model, `DAMAGE_MODEL="--damage 0.3 --damage-decay 0"`; results in `work/pe_val/`, overview in
`work/pe_val/summary.tsv`; re-run after the hi-plane merge with `--hi-rows 0` and `1024`, with identical
records and results, `work/himerge/pe_val_T*`) runs 15 sets:
* the unmerged pairs of the 12 full rCRS sets (`{vi,ch}_*/r1,r2.fq.gz`: molecules leeHom could not
  merge; almost all mt mates of the `vi` sets and about 60% of those of the `ch` sets still carry
  adapter);
* three synthetic sets from `bench/sim_adna.py`: 30,000 pairs of 2x50 bp from 60-400 bp molecules, 20%
  *C. coli*, with no, high and extreme damage.

Each set gets three checks:
* both mates single-end against bwa samse;
* `--bwa-compat` against bwa aln + sampe, record by record: FLAG, POS, MAPQ, CIGAR, RNEXT/PNEXT/TLEN,
  XT, SM, AM, X0, X1, NM, MD, XA. A pair that differs must be explained by an end's single-end
  difference (§2.1) or by a random repeat choice;
* the default mode must map every record bwa sampe maps.

All 15 sets pass, with 0 unexplained differences. CPU seconds are for both mates at 4 threads (bwa: two
`aln` runs plus `sampe`).

| dataset | pairs | identical to bwa sampe | explained | unexplained | mapped records bwa / compat / default | proper bwa / compat / default | mate-rescued (XT:M) bwa / compat / default | CPU s bwa / compat / default |
|---|---:|---:|---:|---:|---|---|---|---|
| sim_none | 30000 | 29995 | 5 | 0 | 48048 / 48048 / 48048 | 48000 / 48000 / 48000 | 3 / 3 / 1 | 1.5 / 1.3 / 2.4 |
| sim_high | 30000 | 29995 | 5 | 0 | 48044 / 48044 / 48048 | 47992 / 47992 / 48000 | 10 / 10 / 1 | 2.2 / 1.8 / 2.4 |
| sim_extreme | 30000 | 29998 | 2 | 0 | 47805 / 47805 / 48048 | 47620 / 47620 / 48000 | 1730 / 1730 / 1 | 3.5 / 5.8 / 2.5 |
| vi_none | 4633 | 4627 | 6 | 0 | 122 / 122 / 136 | 46 / 46 / 48 | 0 / 0 / 0 | 2.0 / 6.2 / 8.8 |
| vi_single | 4638 | 4632 | 6 | 0 | 119 / 119 / 136 | 48 / 48 / 48 | 0 / 0 / 0 | 1.9 / 6.1 / 9.3 |
| vi_dmid | 4549 | 4544 | 5 | 0 | 101 / 101 / 127 | 46 / 46 / 46 | 0 / 0 / 0 | 1.5 / 5.5 / 9.1 |
| vi_dhigh | 4599 | 4597 | 2 | 0 | 60 / 60 / 120 | 42 / 42 / 44 | 2 / 2 / 0 | 0.5 / 1.2 / 9.5 |
| vi_extreme | 4601 | 4601 | 0 | 0 | 38 / 38 / 134 | 16 / 16 / 46 | 0 / 0 / 0 | 0.3 / 0.8 / 12.0 |
| vi_ssextreme | 4619 | 4619 | 0 | 0 | 40 / 40 / 126 | 24 / 24 / 42 | 0 / 0 / 0 | 0.5 / 1.3 / 11.3 |
| ch_none | 7089 | 7074 | 15 | 0 | 4214 / 4214 / 4278 | 3954 / 3954 / 3986 | 7 / 6 / 20 | 7.3 / 25.9 / 31.7 |
| ch_single | 7068 | 7054 | 14 | 0 | 4201 / 4201 / 4275 | 3944 / 3944 / 3976 | 7 / 6 / 20 | 7.0 / 26.6 / 32.3 |
| ch_dmid | 7111 | 7100 | 11 | 0 | 4219 / 4220 / 4297 | 4000 / 4002 / 4036 | 8 / 7 / 20 | 5.4 / 20.6 / 32.0 |
| ch_dhigh | 7033 | 7031 | 2 | 0 | 4028 / 4028 / 4286 | 3912 / 3912 / 3996 | 525 / 524 / 20 | 1.9 / 5.7 / 36.1 |
| ch_extreme | 7027 | 7026 | 1 | 0 | 3772 / 3774 / 4282 | 3688 / 3690 / 4006 | 1219 / 1220 / 20 | 1.5 / 4.2 / 34.4 |
| ch_ssextreme | 7091 | 7089 | 2 | 0 | 3097 / 3097 / 4262 | 3004 / 3004 / 3994 | 476 / 475 / 20 | 1.5 / 4.7 / 32.7 |

* **Explained differences (76 pairs in all):** 39 single-end span vs locus, 15 bwa SA dedup, 2 refinements
  of a different span (span vs locus with a different CIGAR, e.g. mt_0010885), 16 junction cases (7
  where BreWeRY maps the end, 9 where bwa prints a junction MAPQ on an unmapped end), 3 tie choices and
  1 random repeat choice of the pairing.
* **Mate rescue:** `--bwa-compat` rescues the same mates as bwa. The XT:M counts differ by one on five
  of the six `ch` sets, all from the origin-crossing pair mt_0004833: bwa's single-end hit of R1 crosses
  the origin, so bwa rescues R1 from its mate (soft-clipped), while BreWeRY maps R1 single-end. On
  ch_extreme bwa maps neither end, and BreWeRY maps R1 and rescues R2. `--bwa-compat` also reproduces
  bwa's refusal to rescue at reference position 0, where bwa compares the rescue with the 0 position of
  an unmapped end; the default mode does not. The default mode rarely needs a rescue (20 per `ch` set,
  against bwa's 476-1219 on the damaged sets), because it maps both damaged ends directly. It then has
  more proper pairs: 3976-4036 against bwa's 3004-4000 on `ch`.
* **Superset:** on every set the default mode maps every record that bwa sampe maps.

## 4. rCRS benchmark (`bench/run_rcrs.sh`)

All 18 sets, with the whole leeHom output as input (`reads.bam`: merged reads plus unmerged pairs), scored
by `bench/eval_gargammel.py` against the truth. BreWeRY ran at 4 threads:
```
ALIGNER=brewery LABEL=brewery|brewery_compat BREWERY_OPTS="-n 0.01 -o 2 -l 16500 [--bwa-compat]" \
  RESULTS=work/rcrs_bench/results_brewery BASELINE_DIR=work/rcrs_bench/results bash bench/run_rcrs.sh
```
The script is `work/rcrs_bench/run_brewery_bench.sh`, and it takes about 12 minutes for both modes. The
stored bwa baselines in `work/rcrs_bench/results` were run at 8 threads. The combined summary of all four
labels is `work/rcrs_bench/results_combined/summary.md`, with its TSVs next to it.

### 4.1 Overall

`mt correct` excludes the mates that still carry adapter (`pair_adapter`, rcrs_benchmark.md §3.2),
which no end-to-end aligner maps. With them included, every rate is 5-7 points lower.

| dataset | mt correct %, excl. adapter pairs: bwa_adna / bwa_default / **BreWeRY** / compat | mt wrong: bwa_adna / BreWeRY | bact FP: bwa_adna / BreWeRY (MAPQ ≥ 25) | NuMT mapped: bwa_adna / BreWeRY | CPU s: bwa_adna / BreWeRY / compat | BreWeRY / bwa | peak RSS MB |
|---|---|---|---|---|---|---:|---:|
| vi_none | 99.70 / 99.68 / **99.72** / 99.71 | 0 / 0 | 0 / 332 (287) of 31011 | 704 / 853 of 1028 | 6.6 / 23.8 / 17.6 | 3.6x | 816 |
| vi_single | 99.70 / 99.68 / **99.72** / 99.71 | 0 / 0 | 0 / 337 (291) of 31010 | 702 / 853 of 1028 | 6.4 / 23.6 / 17.3 | 3.7x | 696 |
| vi_dmid | 99.70 / 99.61 / **99.72** / 99.71 | 0 / 0 | 0 / 343 (296) of 31017 | 691 / 849 of 1032 | 6.2 / 25.6 / 15.7 | 4.1x | 945 |
| vi_dhigh | 95.64 / 84.82 / **99.71** / 95.64 | 0 / 0 | 0 / 394 (348) of 31071 | 519 / 852 of 1034 | 6.0 / 28.5 / 13.2 | 4.7x | 951 |
| vi_extreme | 77.24 / 55.66 / **99.72** / 77.24 | 0 / 0 | 0 / 447 (401) of 31066 | 357 / 856 of 1030 | 7.1 / 28.7 / 20.7 | 4.1x | 779 |
| vi_ssextreme | 73.38 / 58.02 / **99.70** / 73.38 | 0 / 1 | 0 / 451 (386) of 31051 | 373 / 860 of 1025 | 5.9 / 28.4 / 15.8 | 4.8x | 966 |
| ch_none | 99.61 / 99.55 / **99.64** / 99.62 | 0 / 0 | 1 / 408 (352) of 31590 | 718 / 856 of 1033 | 18.9 / 89.4 / 79.5 | 4.7x | 1546 |
| ch_single | 99.60 / 99.53 / **99.64** / 99.61 | 0 / 0 | 1 / 415 (356) of 31592 | 710 / 853 of 1036 | 19.1 / 93.7 / 84.3 | 4.9x | 1820 |
| ch_dmid | 99.61 / 99.49 / **99.64** / 99.61 | 0 / 0 | 1 / 427 (364) of 31575 | 705 / 862 of 1034 | 16.7 / 93.1 / 71.2 | 5.6x | 1561 |
| ch_dhigh | 94.97 / 83.56 / **99.64** / 94.98 | 0 / 0 | 1 / 495 (420) of 31563 | 515 / 863 of 1033 | 11.3 / 96.0 / 29.5 | 8.5x | 1445 |
| ch_extreme | 75.96 / 54.35 / **99.65** / 75.96 | 0 / 0 | 1 / 585 (505) of 31565 | 367 / 863 of 1039 | 10.9 / 96.4 / 32.3 | 8.9x | 1493 |
| ch_ssextreme | 71.50 / 56.63 / **99.64** / 71.50 | 2 / 3 | 1 / 580 (506) of 31584 | 361 / 854 of 1041 | 9.1 / 92.5 / 25.2 | 10.2x | 1449 |
| perfect_vi_none | 99.72 / 99.72 / **99.72** / 99.72 | 0 / 0 | 0 / 43 (37) of 6000 | 141 / 164 of 200 | 1.1 / 3.5 / 2.7 | 3.2x | 410 |
| perfect_vi_single | 99.72 / 99.72 / **99.72** / 99.72 | 0 / 0 | 0 / 43 (37) of 6000 | 141 / 164 of 200 | 1.1 / 3.4 / 2.7 | 3.2x | 412 |
| perfect_vi_dmid | 99.72 / 99.67 / **99.72** / 99.72 | 0 / 0 | 0 / 46 (41) of 6000 | 138 / 164 of 200 | 0.9 / 3.4 / 2.1 | 3.8x | 414 |
| perfect_vi_dhigh | 95.69 / 85.36 / **99.72** / 95.69 | 0 / 0 | 0 / 56 (50) of 6000 | 108 / 164 of 200 | 1.0 / 3.7 / 2.5 | 3.6x | 407 |
| perfect_vi_extreme | 78.10 / 56.20 / **99.72** / 78.10 | 0 / 0 | 0 / 64 (54) of 6000 | 73 / 164 of 200 | 1.3 / 3.9 / 4.6 | 2.9x | 406 |
| perfect_vi_ssextreme | 73.53 / 58.30 / **99.71** / 73.53 | 0 / 0 | 0 / 71 (64) of 6000 | 76 / 166 of 200 | 1.0 / 3.9 / 3.3 | 3.8x | 424 |

* **Nothing is lost:** 0 reads that bwa_adna places correctly are missing from BreWeRY's correct set on
  any of the 18 sets, in either mode (`compare.txt` per set).
* **Compat = bwa:** `--bwa-compat` has bwa_adna's accuracy to within 0.01 point. It places 0-7 more mt
  reads per set: the origin-crossing (junction) reads.
* **Default mode:** 99.6-99.7% correct on every damage level, against 99.6-99.7% (undamaged), 95.0-95.6%
  (SAFARI high), 76.0-77.2% (extreme) and 71.5-73.4% (ss-extreme) for bwa_adna, and 54-58% for bwa's
  defaults on the extreme sets. Unmerged mates without adapter (`pair`) on `ch_extreme`: 99.8% against
  bwa's 93.0%.
* **Wrong placements:** 4 endogenous reads in all 18 sets: 3 on ch_ssextreme and 1 on vi_ssextreme.
  All are 22-25 bp reads with 7-9 damage events that bwa leaves unmapped; a spurious locus wins, as the
  oracle confirms for mt_0090372. bwa_adna's own 2 wrong reads on ch_ssextreme (22-23 bp) are placed
  correctly by BreWeRY.

### 4.2 By damage events and by read length

Correct % of merged mt reads by the number of damage events in the read:

| dataset | aligner | 0 | 1 | 2 | 3 | 4 | 5+ |
|---|---|---:|---:|---:|---:|---:|---:|
| vi_dhigh | *reads* | 17664 | 27648 | 23872 | 14455 | 7249 | 5618 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 99.7 | 99.8 | 99.7 | 99.4 | 87.3 | 46.2 |
| | bwa aln (defaults) | 99.7 | 99.8 | 99.3 | 67.3 | 36.0 | 10.8 |
| | **BreWeRY** | 99.8 | 99.8 | 99.7 | 99.7 | 99.6 | 99.4 |
| vi_extreme | *reads* | 5183 | 13880 | 19869 | 19638 | 15279 | 22646 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 99.7 | 99.8 | 99.8 | 99.0 | 75.2 | 21.1 |
| | bwa aln (defaults) | 99.7 | 99.8 | 99.4 | 56.5 | 21.1 | 2.8 |
| | **BreWeRY** | 99.7 | 99.8 | 99.8 | 99.7 | 99.7 | 99.6 |
| vi_ssextreme | *reads* | 10546 | 16575 | 17307 | 14979 | 11724 | 25326 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 99.8 | 99.8 | 99.7 | 98.8 | 70.7 | 13.3 |
| | bwa aln (defaults) | 99.8 | 99.8 | 99.4 | 59.9 | 19.7 | 1.6 |
| | **BreWeRY** | 99.8 | 99.8 | 99.8 | 99.7 | 99.6 | 99.6 |
| ch_extreme | *reads* | 4558 | 11971 | 17047 | 17316 | 14391 | 29294 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 99.8 | 99.8 | 99.7 | 98.6 | 78.8 | 31.6 |
| | bwa aln (defaults) | 99.7 | 99.8 | 99.4 | 59.0 | 30.7 | 7.6 |
| | **BreWeRY** | 99.8 | 99.8 | 99.8 | 99.8 | 99.7 | 99.4 |
| ch_ssextreme | *reads* | 9131 | 14737 | 15643 | 13797 | 11321 | 29905 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 99.9 | 99.8 | 99.7 | 98.4 | 74.3 | 20.1 |
| | bwa aln (defaults) | 99.9 | 99.8 | 99.3 | 63.5 | 30.4 | 5.8 |
| | **BreWeRY** | 99.9 | 99.8 | 99.7 | 99.7 | 99.5 | 99.5 |

Correct % of merged mt reads by effective read length:

| dataset | aligner | <30 | 30-39 | 40-49 | 50-69 | 70+ |
|---|---|---:|---:|---:|---:|---:|
| vi_none | *reads* | 7873 | 18791 | 21687 | 30313 | 17742 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 99.9 | 99.8 | 99.8 | 99.7 | 99.4 |
| | bwa aln (defaults) | 99.9 | 99.8 | 99.8 | 99.7 | 99.3 |
| | **BreWeRY** | 99.9 | 99.8 | 99.8 | 99.7 | 99.5 |
| vi_dhigh | *reads* | 7868 | 18798 | 21710 | 30340 | 17790 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 98.2 | 95.8 | 96.7 | 95.2 | 93.9 |
| | bwa aln (defaults) | 92.6 | 87.6 | 87.2 | 82.6 | 79.4 |
| | **BreWeRY** | 99.9 | 99.8 | 99.8 | 99.7 | 99.5 |
| vi_extreme | *reads* | 7851 | 18842 | 21710 | 30367 | 17725 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 86.4 | 77.8 | 80.8 | 75.9 | 70.7 |
| | bwa aln (defaults) | 70.5 | 59.3 | 60.3 | 51.6 | 46.5 |
| | **BreWeRY** | 99.9 | 99.8 | 99.8 | 99.7 | 99.5 |
| vi_ssextreme | *reads* | 7856 | 18792 | 21733 | 30342 | 17734 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 82.5 | 75.2 | 76.7 | 71.5 | 66.7 |
| | bwa aln (defaults) | 68.8 | 60.7 | 61.4 | 55.3 | 51.0 |
| | **BreWeRY** | 99.9 | 99.8 | 99.8 | 99.7 | 99.5 |
| ch_extreme | *reads* | 8621 | 14482 | 15647 | 25066 | 30761 |
| | bwa aln -n 0.01 -o 2 -l 16500 | 86.6 | 78.0 | 81.4 | 76.3 | 66.8 |
| | bwa aln (defaults) | 70.9 | 59.2 | 61.2 | 52.3 | 42.1 |
| | **BreWeRY** | 99.9 | 99.8 | 99.8 | 99.7 | 99.4 |

BreWeRY's accuracy does not depend on damage or length. bwa's falls once the damage events exceed its
`-n` budget: 2 differences for under 30 bp, 3 for 30-41 bp, 4 for 42-63 bp.

### 4.3 Decoys

* **Bacteria:** 332-585 of about 31,000 bacterial records are mapped per full set (1.1-1.9%), and
  43-71 of 6,000 per perfect set (0.7-1.2%). 85-90% of them have MAPQ ≥ 25. bwa maps 0-1. These are
  rule (b) acceptances of short reads (mean 23.5 bp) with about 6 C→T/G→A events.
* **NuMT:** 82-84% of the NuMT reads map to chrM, against 35-71% for bwa. With an mtDNA-only reference
  this measures sensitivity: the NuMTs are 90-100% identical to rCRS.

## 5. Human chr21

`bash bench/run_chr21_speed.sh` (about 10 minutes; the table's "default" is the constant model, `MODES=constant`
since 2026-11-14) builds the chr21 RY index (auto SA interval 16, 44 s)
and takes the damaged `bench/sim_adna.py` set of `bench/run_baseline.sh`
(`work/baseline/chr21_n200000`; lengths log-normal with mean 50 bp on 25-150 bp; ds damage 0.30 at the
terminal base, decaying by 0.65 per base to an interior 0.01). It aligns the first 20,000 endogenous reads and the first 2,000 *E. coli* and 2,000 random reads
with 4 threads, and scores them with `bench/eval_sam.py`. Results are in `work/speed/chr21_bench/`.

| reads | tool | CPU s | CPU ms per read | x bwa | mapped | correct | correct at MAPQ ≥ 25 | contaminants mapped (MAPQ ≥ 25) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 20,000 endogenous | bwa aln + samse | 7.25 | 0.36 | 1 | 99.85% | 88.31% | 80.45% | - |
| | BreWeRY default | 12.59 | 0.63 | 1.7 | 100.00% | 88.67% | 79.83% | - |
| | BreWeRY --bwa-compat | 30.55 | 1.53 | 4.2 | 99.86% | 88.34% | 80.46% | - |
| 2,000 *E. coli* | bwa | 1.24 | 0.62 | 1 | - | - | - | 0 |
| | BreWeRY default | 165.9 | 82.9 | 134 | - | - | - | 8.45% (4.80%) |
| | BreWeRY --bwa-compat | 202.0 | 101.0 | 163 | - | - | - | 0 |
| 2,000 random | bwa | 1.38 | 0.69 | 1 | - | - | - | 0.05% |
| | BreWeRY default | 167.6 | 83.8 | 121 | - | - | - | 8.50% (4.85%) |
| | BreWeRY --bwa-compat | 212.1 | 106.0 | 154 | - | - | - | 0.05% |

* **Compat against bwa on the 20,000 endogenous reads:** 0 lost and 3 more mapped (bwa's own queue limit,
  §2.1). Positions agree for every read with MAPQ > 0. One MAPQ differs (r0014004: 23 against 37). Its
  alternative locus 1 bp to the left (6M1I46M, NM 3) lies in the reporting window. The oracle on a 2 kb
  window around the locus agrees with BreWeRY (c1 = 1, c2 = 1, MAPQ 23), so bwa's search drops that
  locus.
* **Default mode:** 0.36 points more correct reads than bwa. The cost:
  * MAPQ ≥ 25 sensitivity is 0.6 points lower. 187 reads that bwa gives MAPQ ≥ 25 get less at the same
    position. All 187 have X1 > 0: rule (b) admits damage-explained suboptimal loci into the reporting
    window, for example an exact 30 bp read drops to MAPQ 23.
  * Against the truth, 10 reads that bwa places correctly (MAPQ > 0 on either side) go to a wrong
    locus, and 76 go the other way. Each of the 10 has a sequencing error, a SNP or an indel at the
    true locus. A damage event costs 0.5, against 3 for a mismatch and 11 for a gap open, so an
    alternative explained by up to five damage events scores better. Two of them get MAPQ 25.
* **Contaminants:** in the default mode, 8.5% of the *E. coli* and random reads map. They are short
  (mean 27.9 bp; 134 of the 157 reads under 30 bp map) and carry about 7.4 damage events and 9.7
  mismatches each, and 57% get MAPQ ≥ 25. On a 46 Mb chromosome, rule (b) with δ = 0.3 and d_max at the
  `-n` threshold finds a damage-compatible locus for almost any short read. On hg38 this will be worse.
  This is the main open decision (§7).
* **Speed:** endogenous reads run at 1.7x bwa's CPU. Contaminant reads run at 120-160x, with 0.9-3
  million search entries per read for reads of 42 bp and more. In RY a string becomes unique only after about 27
  symbols on chr21 (about 13 in DNA), so bwa's D-array bound prunes much less (fast_search.md §2.2).

## 6. Performance

### 6.1 Profile and fixes in this round

Profiles used callgrind (`build-prof`, `-g -fno-omit-frame-pointer`) and per-class timings.

| hot spot | where | fix | effect |
|---|---|---|---|
| gapped DP on hopeless candidates | chr21 bacterial reads < 30 bp: about 4,600 RY candidates per read; the DP was 95% of all instructions | `GappedAligner::min_differences`: Myers' bit-vector bound on the damage-free (compat: plain) unit edit distance; reject when it exceeds D, before any DP | 38.6 → 1.7 CPU s per 60 reads; 30-41 bp 5.1 → 1.2 s; identical output |
| locates in text mode | every located row costs an LF walk of about s steps; text mode lost on rCRS at s = 32 | SA interval chosen by size (`auto_sa_interval`: rCRS s = 1, 265 KB); text mode `Auto` also on when s ≤ 4 | rCRS default 25-45% less CPU (vi_none merged 24.6 → 17.7 s, vi_extreme 25.5 → 18.7 s) |
| weak D array for mates with adapter | `pair_adapter` mates: the insert matches and the adapter tail only breaks an RY segment every ~16 symbols; 120,000 entries per read | DNA-aware D array also from intervals of up to 64/s rows (`SearchParams::bound_rows`) | those mates 12.6 → 4.4 CPU s; compat vi_extreme merged 44.4 → 19.0 s |
| (earlier in this round) | rank, search queue | per-block prefix counts shared by `occ2`; children that would be pruned at pop are not queued | -15-22% CPU |

Before and after this round, CPU seconds at 4 threads:

| set | default before → after | `--bwa-compat` before → after | bwa |
|---|---|---|---:|
| merged reads, 126k (vi_none … vi_ssextreme) | 39-40 → 13.7-17.2 | 47-135 → 10.5-19.8 | 4.3-6.5 |
| merged reads, 26k (perfect_vi_*) | 7.2-7.7 → 3.2-3.6 | 8-27 → 2.0-4.0 | 1.0-1.4 |
| unmerged pairs, `vi_*` | 40-61 → 8.8-12.0 | 6-60 → 0.8-6.2 | 0.3-2.0 |
| unmerged pairs, `ch_*` | 87-116 → 31.7-36.1 | 20-161 → 4.2-26.6 | 1.5-7.3 |

The current CPU table of the single-end validation sets:

| dataset | reads | BreWeRY default | BreWeRY --bwa-compat | bwa | default / bwa |
|---|---:|---:|---:|---:|---:|
| perfect_vi_none | 26200 | 3.38 | 2.53 | 1.27 | 2.7x |
| perfect_vi_single | 26200 | 3.25 | 2.48 | 1.23 | 2.6x |
| perfect_vi_dmid | 26200 | 3.16 | 2.00 | 1.02 | 3.1x |
| perfect_vi_dhigh | 26200 | 3.24 | 2.35 | 1.34 | 2.4x |
| perfect_vi_extreme | 26200 | 3.55 | 3.99 | 1.43 | 2.5x |
| perfect_vi_ssextreme | 26200 | 3.50 | 2.88 | 1.15 | 3.0x |
| vi_none | 126367 | 13.73 | 10.45 | 4.27 | 3.2x |
| vi_dhigh | 126401 | 15.92 | 11.65 | 5.22 | 3.0x |
| vi_extreme | 126399 | 15.99 | 19.79 | 6.50 | 2.5x |
| vi_ssextreme | 126381 | 17.24 | 14.51 | 5.12 | 3.4x |

### 6.2 Thread scaling

Output is identical for any thread count. The VM's load average was 2-5 from other jobs, so 8 threads
competed with them.

| run | 1 thread | 2 | 4 | 8 | CPU s (user) |
|---|---:|---:|---:|---:|---|
| rCRS vi_extreme merged (126k reads), wall s | 18.95 | 9.69 (1.96x) | 5.18 (3.66x) | 4.05 (4.68x) | 18.1-19.6 |
| chr21 20,000 endogenous reads, wall s | 12.76 | 6.89 (1.85x) | 3.86 (3.31x) | 3.18 (4.01x) | 11.9-12.6 |
| bwa aln on the same chr21 reads, wall s | 7.05 | | | 1.95 (3.62x) | 6.9 |

The chr21 runs include about 1 s of index loading. The rCRS 8-thread run is limited by the loaded VM.

### 6.3 Memory

Peak RSS on rCRS is 0.4-1.0 GB at 4 threads for `vi` and perfect sets and 1.4-1.9 GB for `ch` sets. It
is almost all search queue: up to `-m` 8,000,000 entries of 32 bytes per thread, plus vector growth,
for the few reads that explode. These are mostly origin-crossing reads (unmappable either way;
mt_0004961, 237 bp, peaks at 15 million entries) and mates with adapter. The queue is released after
each such read. chr21 peaks at 0.34-0.46 GB.

### 6.4 Where the time goes now

* **Contaminants and mates with adapter:** these reads are searched to the full RY budget (before
  Step 1: `k_RY = D`; since Step 1 the much smaller `k_RY`, §6.6, which removed most of this cost). With a binary
  alphabet the D array becomes informative only half as early as in DNA. This is the search algorithm's
  limit, not a hot spot: 85-200 ms per read on chr21, and the unmerged pairs take about 35 of the 90-96
  CPU seconds of a `ch` set on rCRS.
* **Endogenous reads:** search (rank about 30%, queue about 40%), locates and the gapped DP. 1.7x bwa
  on chr21, 2.4-3.4x on rCRS.

### 6.5 Row mode (`--hi-rows`, the hi-plane)

Merged on 2026-10-28 ([HIPLANE.md](HIPLANE.md)); off by default. CPU at `-t 1` against `--hi-rows 0`,
mean of two runs, all records identical to `--hi-rows 0` (HIPLANE.md §5.1):

| scoring, T | vi_dhigh | vi_extreme | ch_extreme | chr21 mix (2,000 reads) | chr21 endogenous (14,041) |
|---|---:|---:|---:|---:|---:|
| `--bwa-compat`, T = 1024 | +5% | -9% | -13% | -41% | -16% |
| `--bwa-compat`, T = 16384 | +13% | -15% | -23% | +6% | +49% |
| default, T = 1024 | +21% | +22% | +20% | +32% | +7% |
| default, T = 16384 | +9% | +12% | +11% | +90% | +20% |

On the branch, before this round's speed fixes, T = 1024 with `--bwa-compat` gained 36-68%. The dense SA
with text mode and the DNA-aware D array (rCRS) and the bit-vector bound before the gapped DP (chr21) now
remove most of the work row mode removed, at a lower cost per search entry (HIPLANE.md §5.2). Row mode
remains a gain with `--bwa-compat` on indexes with a sparse SA, where every text-mode locate costs several
LF steps.

### 6.6 The RY budget (Step 1, 2026-11-09)

The search now has its own difference budget `k_RY(L) = min(D, bwa_cal_maxdiff(L, E, -n))` on RY
differences only (transversions, read Ns, gap bases; DESIGN §4), with `--ry-err E` (default **0.005**:
`k_RY` = 1 below 30 bp, 2 for 30-87 bp, 3 for 88-164 bp) or a fixed `--ry-maxdiff K`. DNA acceptance
(rules (a) and (b)) is unchanged. `--ry-err 0.02` gives `k_RY = D`, the old search, and `--bwa-compat`
keeps `k_RY = D` unless an `--ry-*` option is given. The sweep (`work/s1/sweep/STEPS.md`; one binary,
same harness as STEPS.md; chr1 E0.02 = the S0 row):

| budget | chr1 CPU s (bwa 244) | chr1 correct (bwa 21,312) | chr1 lost | chr1 decoys (MAPQ >= 25) | rCRS damaged CPU s (bwa 53) | rCRS lost | chr21 CPU s (bwa 8.2) | chr21 contaminant ms/read | chr21 correct (bwa 12,382) / lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E 0.02 (= old) | 13,849 | 24,219 | 0 | 4,855 (2,220) | 275.6 | 0 | 532.0 | 87.90 | 12,454 / 0 |
| E 0.01 | 551.8 | 24,215 | 0 | 3,896 (1,584) | 42.9 | 42 | 22.7 | 2.69 | 12,451 / 3 |
| E 0.0067 | 312.1 | 24,215 | 0 | 3,893 (1,581) | 33.0 | 60 | 10.5 | 0.70 | 12,446 / 8 |
| **E 0.005** | **249.1** | **24,213** | **0** | **3,535 (1,700)** | **25.4** | **128** | **8.4** | **0.42** | **12,441 / 12** |
| K 1 | 202.5 | 24,187 | 12 | 2,499 (996) | 18.8 | 495 | 5.5 | 0.06 | 12,359 / 87 |
| K 2 | 327.1 | 24,206 | 1 | 3,894 (1,582) | 26.8 | 236 | 9.6 | 0.61 | 12,442 / 12 |
| K 3 | 973.7 | 24,213 | 0 | 4,834 (2,195) | 50.1 | 118 | 60.4 | 9.06 | 12,453 / 1 |

(rCRS damaged = the 7 full `vi_*`/`ch_extreme` sets with mates, 601k bwa-correct records; lost = endogenous
reads bwa places correctly that the budget leaves unmapped.) **Choice: `--ry-err 0.005`.** On chr1 it
is 56x faster than the old search and at bwa's CPU (1.02x), with no bwa-correct read lost and 2,901 more
endogenous records placed correctly than bwa (the old search: 2,907); on rCRS it loses 0.02% of bwa's
correct reads, on chr21 0.10%, against a damaged-read gain of +74,321 (rCRS) and +59 (chr21). Lower
budgets are not worth it: `K 1` is 19% faster on chr1 but loses 4x as many reads on rCRS, is net
*negative* against bwa on chr21 (-23 reads: the chr21 set has sequencing errors and indels, so its
reads need 2 RY differences more often), and caps long reads at one transversion, where the length-scaled
budget allows 2-3. Rates between 0.005 and 0.0067 change `k_RY` only at a few lengths.

The budget also cuts decoys (chr1 MAPQ >= 25: 2,220 → 1,700; rCRS bacterial 2,889 → 269; chr21 498 →
169): a random locus is less likely to match a decoy read within 1-2 RY differences than within D.

**The lost reads** (`work/s1/lost.py`, `work/s1/lost.out`): with E 0.005, all 140 lost reads (rCRS
13 sets + chr21) have more RY differences in bwa's own alignment than `k_RY` (2: 1, 3: 19, 4: 53,
5: 31, 6+: 36); none is lost for another reason. About half carry 3-4 transversions or Ns, two
thirds at least one gap base, and they come from the undamaged and lightly damaged sets (vi_none 45, vi_single 41, vi_dmid 32),
i.e. reads with several sequencing errors, which bwa reaches only because damage leaves its budget
free for them. In K 1, 2 of 582 lost reads were within the budget (a better hit beyond bwa's).

**Choosing `--ry-err` for a divergent reference.** `k_RY` must cover the transversions and indels
between the sample and the reference plus the sequencing errors that are transversions. The default
assumes a sample of the reference's own species: human-human divergence is about 0.1% (a third of it
transversions), errors 0.1-1%, so a 60 bp read needs 0-1 RY differences and `k_RY = 2` leaves margin.
For a reference at divergence p (Ts/Tv about 2, so transversions about p/3) choose
`E >= 2 x (p/3 + error transversion rate + indel rate)`, e.g. `--ry-err 0.01` for a congeneric
reference (~2-3% divergence) and `--ry-err 0.02` (`k_RY = D`, bwa's budget: no read bwa finds is lost)
for anything more distant or when every bwa hit must be kept. `k_RY` never exceeds bwa's `D`, so the
DNA budget stays the limit, as in bwa. Mate rescue (Smith-Waterman) is not limited by `k_RY`.

### 6.7 The seed search (Step 2, 2026-11-10)

`--search auto` (the default) now runs the **seed search** (DESIGN §4, `src/align/scheme_search.hpp`):
strata `e = 0..k_RY`, `e + 1` exact RY pieces on the bidirectional RY index, each extended with the
remaining budget under bwa's gap rules, with redundancy elimination and the backtracking search's
window/d*/top2b delivery. It is exact: it enumerates the same RY candidates as the backtracking search
at any budget, so every record is unchanged. Backtracking remains with `--search backtrack`, `-e`, an
active `-l` seed, `--hi-rows` (row mode filters the backtracking queue; `--search scheme` with
`--hi-rows` runs the seed search without the row filter) and `--bwa-compat`. With `--bwa-compat`, text
mode counts transitions and prunes damaged reads in DNA while backtracking; the seed search cannot, and
on damaged sets it was much slower (identity runs, CPU s backtrack / seed: rCRS `ch_extreme` 36 / 1,270,
`vi_extreme` 24 / 200, `ch_dhigh` 35 / 435; undamaged `ch_none` 93 / 38, chr21 661 / 181; records
identical). `--search auto` therefore backtracks under `--bwa-compat`; `--search scheme` still forces
the seed search.

**Equality.** Unit tests against the brute-force admissible set and against `RySearcher` (`-N`
completeness and the stop rules with a simulated verifier; k_RY 0-3 and = D (up to 4), `-o 1/2`, `-i 0-3`, `-L`,
`max_gape 1`, other penalties, 2-8 bp reads, Ns, indels at the margins, reads across the strand
junction and at the text ends; `unit.search_scheme`), the engine test `engine.seed_search_changes_no_result` (both scorings, both budgets, `-N`, extra pieces), and
`cli.align` (scheme = backtrack at the default, `--ry-err 0.02` and `--bwa-compat`). Byte-identical
records (`work/s2/identity.sh`, `work/s2/ident/*.txt`) on all 18 rCRS `reads.bam` sets (merged reads
and pairs) and the chr21 20k set at the default, `--ry-err 0.02` and `--bwa-compat`; STEPS.md S2 =
S1 on every group (chr1 included). The full single-end validation (oracle `--strict`, default and
compat; compat = bwa; superset) passes at the new default (`work/s2/validate_default`; re-run with the final binary: `work/s2/validate_final`).

**Step 2 fix (verifier findings, 2026-11-10).** (1) A zero penalty (`-O 0`, `-M 0`, `-E 0`) broke the
strata's score floor (the least penalty was clamped to 1): hits in the window were lost (`-O 0`: 8, `-O 0
-E 0`: 13, `-M 0`: 48 differing records of 400 on an adversarial reference). Fixed (no clamp: with a zero
penalty every floor is 0 and delivery waits for the last stratum); tests `unit.search_scheme`
`*_zero_penalties`, `zero_penalty_window_repro`; the same 400+150 reads are now identical. (2)
`--max-verify` samples rows depending on the order of equal-score hits, which differs between the engines
(and with `--text-mode`): documented in `--help`, not an identity claim. (3) The seed search had no `-m`
cap: on a nearly-all-purine reference one read took 24 s. It now aborts after 16 nodes per `-m` entry (128M
at the default; at most 17M on any read of the rCRS sets and chr21 20k at `--ry-err 0.02`), counted in the
queue-limit warning (tests `unit.search_scheme` `node_limit`, `engine.seed_search_queue_limit`). On a 1 kb
purine tract (`-N -n 5 --ry-maxdiff 5 -o 3`, 12 reads) the seed search went from 80.8 to 41.8 CPU s
(backtracking 24.5 s, 10 of 12 aborted at `-m`); on an RY-block reference search time 8.0 → 6.5 s
(backtracking 0.5 s), output identical. The seed search stays slower than backtracking on RY-homopolymer
sequence, and its cap can be reached where backtracking completes (1 of 400 reads there, same record).

**Speed (STEPS.md, S1 → S2, CPU; final binary with the verifier fixes):** chr1 254.4 → 237.1 s
(-7%, 0.97x bwa; one run each, about ±5% noise: earlier S2 runs gave 255.0 and 242.7 s), rCRS damaged
15.7 → 11.1 s (-29%, 0.34x bwa), perfect 4.2 → 3.2 s (-24%), chr21 8.7 → 8.1 s (-8%, 0.97x bwa;
contaminants 0.43 → 0.33 ms/read). The search itself is 20-40% cheaper at the default budget and about 3x cheaper at `k_RY = D`
(`--ry-err 0.02`, rCRS `ch_*` sets: 110 → 38 CPU s per set), but since Step 1 it is a small share of the
time on chr1: there the thread time is 12% search, 88% locate + verify (`vi_dhigh`: 7.9 s / 54.6 s; the
seed search 6.3 s). A callgrind profile of 600 chr1 reads puts 27% of all instructions in
`compute_md_nm` (an MD string built with `snprintf` for every verified candidate) and 24% in
`RyIndex::sa`: Step 3's targets. An exact search cannot reduce the candidates (it enumerates the same
set); fewer candidates need lossy seeds, measured in [SEEDS.md](SEEDS.md) and not enabled by default.

**Piece layouts** ([SEEDS.md](SEEDS.md), `work/s2/sweep`): extra pieces (`--seed-extra`) are lossless but
6-36% slower; `--seed-fixed L` matches `--seed-min-len L` in accuracy and is slower; `--seed-min-len L`
loses only reads shorter than `(e + 1) L` with an RY difference in every piece, and removes decoys with
them. chr1 CPU (bwa 244 s) / correct (24,213 exact) / decoys at MAPQ >= 25 (1,700): L 12 226 s / -1 /
1,596; L 16 172 s / -12 / 882; L 20 141 s / -28 / 477; L 24 116 s / -53 / 472; L 32 96 s / -105 / 472.
chr21 loses more (L 16: -73 of 12,441). Recommended if a lossy setting is wanted: `--seed-min-len 16`.

### 6.8 Cheaper verification and modes (Step 3, 2026-11-11)

Rows S3a, S3d, S3b, S3 (check), S3-fast and S3-sensitive of [STEPS.md](STEPS.md); one change at a time, each
measured with `bench/run_steps.sh` (chr1 CPU in brackets, bwa 244.2 s):

| row | change | chr1 CPU | Δ | × bwa | records |
|---|---|---:|---:|---:|---|
| S2 | (Step 2) | 237.1 s | | 0.97x | |
| S3a | **batched locate:** `RyIndex::sa_batch`, 16 interleaved LF walks with prefetch, 64 rows per batch | 183.2 s | -23% | 0.75x | = S2 everywhere |
| S3d | **verification hot spots** (measured with `--full-counts`): MD/NM/XN only for printed alignments (`Verifier::fill_md`), packed ungapped compare (`PackedRead`, `Reference::word32`: XOR + popcount over 32 bases), no per-read rehash of big hash tables | 128.3 s | -30% | 0.53x | = S2 everywhere |
| S3b | **lossless early stop** (default; `--full-counts` turns it off) | 96.2 s | -25% | 0.39x | MAPQ classes and flags (but strand) = S3d; see below |
| S3 | final binary (exact `fill_rule_b` label pruning, presets, logging), check row | 93.6 s | | 0.38x | = S3b everywhere |

Other groups S2 → S3b: rCRS damaged 11.1 → 11.2 s (0.34x bwa; rCRS has a dense SA, locate costs little),
perfect 3.2 → 3.3 s, chr21 8.1 → 4.3 s (0.52x bwa; endogenous 0.43 → 0.17 ms/read, 0.46x bwa).

* **Early stop (S3b).** The search delivers hits in RY-score order and the RY score bounds the DNA score
  of every unverified row from below, so once it reaches s* no row can beat s*. A read then stops
  verifying once its MAPQ is settled at 0 and nothing printed but X0/X1 can change: c1 ≥ 2 and c1 >
  `--xa-hits` + 1 (no XA is printed), or c1 = 1 with ≥ ~180 window loci (`approx_mapq` = 0) and fewer than D
  window differences at the best locus. Pair mates with at most `--max-pair-occ` hits, `-N` and
  `--bwa-compat` are never stopped. Verified candidates on chr1 fall from 65.0 M to 36.6 M. Against S3d
  (`work/s3/cmp_records.py`, chr1 vi_dhigh): 0 MAPQ changes, 0 flag changes other than strand; 101 records
  at MAPQ 0 placed on another best locus (a random pick among fewer verified best loci); 314 records with
  only X0/X1 (and XT R/U) changed: X0/X1 of a stopped read count the hits verified so far (lower bounds).
  Accuracy: chr1 +3 correct (random MAPQ-0 picks), chr21 -7 correct / +7 wrong, all at MAPQ 0; rCRS
  identical. Tests: `align.engine.early_stop`, `cli.full_counts`; the identity tests of row mode run with
  `--full-counts` (row mode changes the verification order, hence the counts of a stopped read).
* **Where the time goes now (S3, chr1 vi_dhigh, -t 6):** search 5.5 s, locate + verify 15.7 s of thread
  time. Locate is still the largest part (callgrind: `sa_batch` 29% of instructions, seed search 29%, the
  gapped DP 19%); a chr1 index with SA interval 8 (`brewery index -s 8`, 498 MB of samples instead of 124 MB)
  cuts the dev set from 21.8 to 15.4 s CPU (RSS 390 → 745 MB; hg38: 6.2 GB of samples at 64 bits — a
  decision for the user, not applied).
* **Hi-plane row mode with the seed search (Step 3 (c)): not integrated, by measurement.** At S3b on chr1
  vi_dhigh, backtracking costs 23.4 s, with `--hi-rows 1024` 30.5 s (verify 15.5 → 15.0 s, search 7.2 → 14.7 s)
  and with `--hi-rows 65536` 51.4 s (verify 12.4 s). Row mode filters at most 19% of the verified rows, so
  even a free row filter in the seed search would save at most about 3 s of 22.
* **Calibration knobs on chr1** (`work/s3/sweep`, chr1 group, CPU / correct vs default / wrong at MAPQ ≥ 25 /
  decoys at MAPQ ≥ 25; default 96.3 s / 24,216 / 0 / 1,700): `--dmg-alpha 1e-3 --dmg-mapq` 501 s / -43 / 18 /
  1,020; balanced (`--dmg-fnr 1e-4 --dmg-alpha 1e-3 --dmg-mapq`) 499 s / -43 / 18 / 1,066; sensitive
  (`--dmg-alpha 0.01`) 180 s / -28 / 6 / 1,151; `--dmg-fnr 1e-4` 90.6 s / 0 / 0 / 1,934. The chance test
  (`--dmg-alpha`), the knob that won on rCRS, does not transfer to chr1: it rejects true placements of
  repetitive short reads (N, the RY-identical loci, is large), places 18 reads wrongly at MAPQ ≥ 25 instead,
  and costs 5x CPU, because rejected first alignments of gapped candidates fall through to the full
  rule-(a)/(b) DP cascade (5 reads with ~10^5 gapped rows take 20-41 s each). §7.
* **Modes (Step 3 (e)/(f)).** `--adna` sets `-n 0.01 -o 2 -l 16500`; `--fast` and `--sensitive` build on it;
  explicit options override a mode; `-t 0` uses every core; the log names the mode and its settings.
  Chosen on chr1 (`work/s3/sweep`, 21 configurations; `python3 -I bench/seeds.py work/s3/sweep --ref exact`),
  checked on chr21 and rCRS:

  | chr1 (bwa: 244.2 s, 21,312 correct, 388 decoys at MAPQ ≥ 25) | CPU | × bwa | correct | bwa-correct lost | decoys MAPQ ≥ 25 | chr21 × bwa / correct vs `--adna` | rCRS damaged × bwa / correct vs `--adna` |
  |---|---:|---:|---:|---:|---:|---|---|
  | `--adna` (= S3) | 93.6 s | 0.38x | 24,216 | 0 | 1,700 | 0.52x / = | 0.34x / = |
  | `--fast` = `--adna -n 0.02` (S3-fast) | 61.5 s | 0.25x | 24,216 | 0 | 1,033 | 0.33x / -13 | 0.32x / -47 |
  | `--fast --seed-min-len 16` | 46.6 s | 0.19x | 24,204 | 6 | 485 | 0.29x / -78 | 0.31x / -211 |
  | `--sensitive` = `--adna --ry-err 0.01` (S3-sensitive) | 211.9 s | 0.87x | 24,218 | 0 | 1,584 | 1.27x / +10 | 0.53x / +190 |

  `-n 0.02` lowers the DNA budget D, the damage tail d_max (it follows `-n`) and k_RY together: on chr1 it
  loses no read and removes 40% of the decoys; on chr21 (sim_adna.py reads with sample-vs-reference
  differences) it places 13 of 12,434 fewer (24 bwa-correct reads lost). `--seed-min-len 16` adds 1.3x speed
  for 0.05% (chr1) to 0.6% (chr21) of the reads. A larger RY budget is the only setting that places more
  reads on every set; `--ry-err 0.0067` already gets chr1's +2 at 0.50x bwa, 0.01 adds chr21 +5 and rCRS
  +29 more. Rule-(b) calibration is left out of the modes (see above).

### 6.9 Whole genome: hg38 primary (2026-11-11)

First group of [STEPS.md](STEPS.md) (`HG38=1 HG38_MOLECULES=100000 bash bench/run_steps.sh`, chain in
`work/hg38/run_bench.sh`). Reads: `bench/hg38/simulate.sh`, the chr1 design on every chromosome of hg38 primary
(gargammel + ART pairs + leeHom; 45% endogenous, 50% bacterial, 5% random), the first 100,000 molecules of the
pool at each damage level (none, dhigh, extreme, ss-extreme): 414,145 records in all (186,011 endogenous merged
reads and mates, 228,134 decoys). Each set is aligned as two runs (endogenous, decoys) at `-t 6`, each loading
the index; bwa = `aln -n 0.01 -o 2 -l 16500` + `samse`/`sampe`. One run per configuration.

**Index** (`bench/hg38/index.sh`, one thread, SA interval 8, hi-plane): 4,525 s wall, 4,483 s CPU, peak RSS
7.5 GB (bwtsw BWT of the 6.18 G RY symbols 3,149 s, SA + hi-plane 1,311 s); files .rybwt 0.88 GB, .rysa 6.18 GB,
.ryhi 0.77 GB, plus bwa's .pac/.ann/.amb (hard links): 8.2 GB. `bwa index`: 5,864 s wall, 5,083 s CPU, 4.4 GB RSS, 5.2 GB.

| hg38, 4 sets | CPU s | × bwa | ms/read endo / decoy | wall s | peak RSS | endogenous correct | vs bwa | bwa-correct lost / moved | wrong (MAPQ ≥ 25) | decoys mapped (MAPQ ≥ 25) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa aln (aDNA settings) | 6,974 | 1.00x | 14.3 / 18.9 | 1,382 | 4.4 GB | 136,814 (73.6%) | | | 20,213 (466) | 9,847 (3,699) |
| BreWeRY `--adna` (S3) | 2,412 | **0.35x** | 8.9 / 3.3 | 484 | 8.6 GB | 154,937 (83.3%) | **+18,123** | 5 / 15 | 18,633 (5) | 37,996 (**14,745**) |
| BreWeRY `--sensitive` | 4,975 | 0.71x | 9.3 / 14.2 | 908 | 8.7 GB | 154,981 (83.3%) | +18,167 | 0 / 15 | 18,632 (3) | 38,589 (13,711) |

* **Speed.** The default uses 0.35x bwa's CPU (2.9x faster), about what it did on chr1 (0.38x). The gain is
  uneven: on endogenous reads 0.62x (none 0.90x, dhigh 0.86x, extreme/ss-extreme 0.52x), on decoys 0.18x
  (bwa backtracks on reads it cannot place; BreWeRY's RY budget ends quickly). Each run includes ~8-10 s of
  system time to load the 8.2 GB index (bwa: 17-20 s for aln + samse). `--sensitive` is 4.3x slower on decoys
  (the larger RY budget expands 8.4x more search entries) and buys +44 endogenous reads (all 5 lost reads recovered).
* **Memory.** Peak RSS 8.6 GB against bwa's 4.4 GB: the 6.2 GB SA at interval 8 with 64-bit samples
  (interval 32 would be 1.5 GB, at a cost in locate time; packed 33-bit samples would halve the SA).
* **Accuracy.** +18,123 endogenous reads correct over bwa (+9.8 points), +12,154 at MAPQ ≥ 25; the gain is
  entirely in damaged reads (4 events +17.5 points, 5+ events +62 points: 82% correct where bwa places 20%)
  and in every length bin. Of bwa's correct reads, 5 are lost and 15 placed elsewhere. Wrong placements at
  MAPQ ≥ 25: 5 against bwa's 466.
* **Undamaged reads lose MAPQ.** 0 damage events: same % correct (84.6) but 75.4% at MAPQ ≥ 25 against bwa's
  77.8%: alternative loci that the damage model explains compete for the best hit and lower the MAPQ.
* **Decoys: the open problem, 4x bwa.** 14,745 decoy reads (6.5%) map at MAPQ ≥ 25, against 3,699 for bwa
  (chr1: 1,700 vs 388). They are short: 11,871 are 30-39 bp (27% of the decoys of that length; bwa 294),
  2,551 are < 30 bp, 323 are 40-49 bp, none ≥ 50 bp; the same on every damage level (none 3,644, extreme 3,753)
  and every source. In RY space a 35-mer carries 35 bits, about the size of hg38 (both strands, 2^32.5), so with
  the constant-delta damage model a short random read finds a unique locus that differs only by C→T/G→A.
  The damage-event count (YD) separates them: among reads < 40 bp at MAPQ ≥ 25, decoys have YD ≥ 4 in 95%
  (≥ 8 in 62%; up to 17 events in a 34 bp read), true endogenous reads have YD ≤ 3 in 100% (none), 97% (dhigh),
  85% (extreme) and ≥ 8 in 0.2-0.3% (`work/hg38/decoys.py` and the YD histograms in PROGRESS.md). A
  length-aware cap on damage events, or a terminal/positional damage model, would remove most of them; this is
  the rule-(b) calibration of §7 and is not changed here.

### 6.10 Positional damage model as the default (S4, 2026-11-11)

Rows S4, S4-const, S4-sensitive of [STEPS.md](STEPS.md); calibration in [CALIBRATION.md](CALIBRATION.md) §7
(chr1 sweep of `--damage-decay` 0.05-0.7 × `--damage-floor` 0.001-0.15 × `--damage` 0.2-0.5, 39 settings).
Binary 524fd9f + the new defaults; the ss-extreme sets get `--ss-library` (`SS_EXTRA`). Speed and accuracy
side by side (bench/posdmg_cal.py; S3 = the constant model of Step 3; S4-const = this binary with
`--damage-decay 0`, records identical to S3 on all 16 chr1/rCRS/chr21 sets):

**hg38 whole genome** (414,145 records, `-t 6`, one run each):

| label | options | CPU s | × bwa | × S3 | endogenous correct | Δ S3 | ± bwa | correct MAPQ ≥ 25 | bwa-correct lost / moved | wrong MAPQ ≥ 25 | decoys mapped (MAPQ ≥ 25) | decoys MAPQ ≥ 25 <30 / 30-39 / 40+ bp |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | `aln -n 0.01 -o 2 -l 16500` | 6974.1 | 1.00x | 2.89x | 136,814 | -18123 | +0 | 126,393 | - | 466 | 9,847 (3,699) | 3,404 / 294 / 1 |
| S3 | `-` | 2412.2 | 0.35x | 1.00x | 154,937 | +0 | +18123 | 138,547 | 5 / 15 | 5 | 37,996 (14,745) | 2,551 / 11,871 / 323 |
| S3-sensitive | `--sensitive` | 4975.2 | 0.71x | 2.06x | 154,981 | +44 | +18167 | 138,580 | 0 / 15 | 3 | 38,589 (13,711) | 1,349 / 11,871 / 491 |
| S4 | `--damage-decay 0.1 --damage-floor 0.1` | 4327.5 | 0.62x | 1.79x | 155,282 | +345 | +18468 | 140,546 | 5 / 38 | 29 | 27,313 (9,435) | 2,927 / 6,493 / 15 |
| S4-sensitive | `--sensitive --damage-decay 0.1 --damage-floor 0.1` | 8096.6 | 1.16x | 3.36x | 155,330 | +393 | +18516 | 140,545 | 0 / 38 | 26 | 28,499 (7,879) | 1,367 / 6,493 / 19 |

**hg38 chr1 group** (62,137 records, `-t 6`):

| label | options | CPU s | × bwa | × S3 | endogenous correct | Δ S3 | ± bwa | correct MAPQ ≥ 25 | bwa-correct lost / moved | wrong MAPQ ≥ 25 | decoys mapped (MAPQ ≥ 25) | decoys MAPQ ≥ 25 <30 / 30-39 / 40+ bp |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | `aln -n 0.01 -o 2 -l 16500` | 244.2 | 1.00x | 2.61x | 21,312 | -2904 | +0 | 19,908 | - | 73 | 752 (388) | 376 / 12 / 0 |
| S3 | `-` | 93.6 | 0.38x | 1.00x | 24,216 | +0 | +2904 | 22,036 | 0 / 2 | 0 | 3,535 (1,700) | 638 / 1,055 / 7 |
| S3-fast | `--fast` | 61.5 | 0.25x | 0.66x | 24,216 | +0 | +2904 | 22,039 | 0 / 2 | 0 | 2,130 (1,033) | 726 / 307 / 0 |
| S3-sensitive | `--sensitive` | 211.9 | 0.87x | 2.26x | 24,218 | +2 | +2906 | 22,039 | 0 / 2 | 0 | 3,896 (1,584) | 520 / 1,055 / 9 |
| S4 | `--damage-decay 0.1 --damage-floor 0.1` | 117.8 | 0.48x | 1.26x | 24,238 | +22 | +2926 | 22,254 | 0 / 4 | 5 | 2,164 (913) | 533 / 380 / 0 |
| S4-sensitive | `--sensitive --damage-decay 0.1 --damage-floor 0.1` | 272.2 | 1.11x | 2.91x | 24,242 | +26 | +2930 | 22,257 | 0 / 4 | 6 | 2,732 (889) | 509 / 380 / 0 |
| S4-const | `-` | 91.8 | 0.38x | 0.98x | 24,216 | +0 | +2904 | 22,036 | 0 / 2 | 0 | 3,535 (1,700) | 638 / 1,055 / 7 |

* **Speed.** hg38: 0.62x bwa's CPU (constant 0.35x): endogenous reads 18.2 ms/read (1.27x bwa: reads the
  model rejects run their whole RY budget), decoys 4.2 ms/read (0.22x); wall 1,141 s (bwa 1,382). chr1 0.48x bwa
  (constant 0.38x). rCRS damaged sets 0.93x bwa (constant 0.36x; ch_extreme 15.0 s against 4.0 s constant
  and 11.7 s bwa), perfect sets 0.62x, chr21 0.62x. `--sensitive` with the model costs 1.11-1.16x bwa.
* **Accuracy.** hg38 +345 endogenous reads correct (+1,999 at MAPQ ≥ 25; the undamaged reads regain MAPQ:
  0 events 76.5% at MAPQ ≥ 25 against 75.4%), decoys at MAPQ ≥ 25 14,745 → 9,435 (30-39 bp 11,871 → 6,493);
  wrong at MAPQ ≥ 25 5 → 29 (bwa 466), bwa-correct reads moved 15 → 38 (of 136,814). chr1 +22 correct,
  decoys 1,700 → 913, wrong 0 → 5. chr21 +14 correct, contaminants at MAPQ ≥ 25 124 → 61. **rCRS: -1,024 of
  387,122 correct (-0.26%), all but a few with 5+ damage events, most on the ss sets** (vi_ssextreme -683,
  ch_extreme -190, vi_extreme -148); perfect sets -146 of 119,654; rCRS decoys 167 → 45.
* **Why floor 0.1.** The gargammel sets have interior damage rates of 0.14 (dhigh) and 0.23 (extreme,
  ss-extreme) (CALIBRATION.md §7.1); floors ≤ 0.03 lose 345-2,773 rescued chr1 reads. On real libraries with
  lower interior rates a lower floor would remove more decoys; to be measured on real data.
* **Fix found by this calibration:** `GappedRejects` (the per-read cache of rejected gapped windows)
  scanned a vector linearly, quadratic in the windows a rejected read collects: chr1 vi_extreme with
  `--damage-decay 0.3` took 1,388 s CPU (one purine-run read ~700 s); a hash map makes it 63 s with
  identical output (commit 524fd9f).

### 6.11 `--damage auto` on chr1 and hg38 (2026-11-12)

(Since 2026-11-13 this constant-rate estimate is `--damage auto-const`, and `--damage auto` estimates the
positional model, DESIGN §5.7; this section measured the constant one.)

Row S4-auto of [STEPS.md](STEPS.md) (binary bef65a8, sha 98a80ff2aa2a; `-n 0.01 -o 2 -l 16500 --damage auto`,
nothing else; `--ss-library` does not apply to the constant model). Compared with bwa, S3 (the constant
model at 0.3; S4-const has identical records) and S4 (the positional default; ss sets `--ss-library`).
**hg38:** run_steps aligns the hg38 sets as two runs (endogenous, decoys), but an estimate from a
decoy-only file would mean nothing, so `--damage auto` was run on the **mixed** input (the same 100,000
molecules, endogenous + decoys in one file, as real data; `bench/run_damage_auto_hg38.sh`); the endo/decoy rows
are the split runs at that estimate (`--damage <est> --damage-decay 0`), whose records equal the mixed auto
run's (eval_gargammel on the mixed output: same correct / q25 / wrong / decoy counts on all four sets),
and the estimation CPU and wall (mixed auto run minus the two split runs) are added to the endo row, so the
CPU is that of the real auto run (`work/steps/runs/S4-auto/hg38_note.txt`). chr1 sets are one file already;
there the auto records equal a plain run at the estimate (md5 checked on all four sets).

**Estimate against the truth** (truth.tsv, endogenous merged reads of the subsample, `bench/damage_truth_rates.py`; mean = Σ(C→T + G→A
events) / Σ(C + G sites) over the whole read = the constant model's δ; end = C→T at the 5' base / G→A at
the 3' base (ss: C→T at the 3' base); interior = sites ≥ 10 bases from both ends). Units = read units
aligned during the estimation (each iteration 8,192 units = two 4,096 sub-chunks).

| genome | set | true mean | true end 5' C→T / 3' G→A (ss: 3' C→T) | true interior | estimate (Δ) | iterations | units aligned for the estimate / input |
|---|---|---:|---:|---:|---:|---:|---:|
| chr1 | vi_none | 0 | 0 / 0 | 0 | 0.0005 (+0.0005) | 3 | 23,192 / 15,000 (wraps) |
| chr1 | vi_dhigh | 0.0792 | 0.345 / 0.344 | 0.073 | 0.0811 (+0.0019) | 3 | 23,192 / 15,000 |
| chr1 | vi_extreme | 0.1366 | 0.502 / 0.527 | 0.111 | 0.1392 (+0.0026) | 3 | 23,192 / 15,000 |
| chr1 | vi_ssextreme | 0.1357 | 0.504 / (0.497) | 0.110 | 0.1363 (+0.0006) | 3 | 23,192 / 15,000 |
| hg38 | vi_none | 0 | 0 / 0 | 0 | 0.0009 (+0.0009) | 3 | 24,576 / 100,000 |
| hg38 | vi_dhigh | 0.0790 | 0.323 / 0.331 | 0.073 | 0.0832 (+0.0042) | 3 | 24,576 / 100,000 |
| hg38 | vi_extreme | 0.1371 | 0.494 / 0.496 | 0.111 | 0.1448 (+0.0077) | 3 | 24,576 / 100,000 |
| hg38 | vi_ssextreme | 0.1366 | 0.492 / (0.496) | 0.111 | 0.1433 (+0.0067) | 3 | 24,576 / 100,000 |

Iterations from 0.3 (hg38): none 0.0362 → 0.0029 → 0.0009; dhigh 0.1100 → 0.0866 → 0.0832; extreme
0.1624 → 0.1461 → 0.1448; ss 0.1634 → 0.1455 → 0.1433. **Decoys bias the estimate up on hg38:** the same
endogenous reads alone give 0.0772 (dhigh) and 0.1343 (extreme), 0.002-0.003 *below* the truth, against
0.0832 / 0.1448 on the mixed file. On the whole genome roughly 5% of the informative reads (unique, MAPQ ≥ 25)
of a 55%-decoy library are bacterial/random reads, whose C/T and G/A mismatches count as damage events.
The bias is within `--damage-tol` and smaller than the gap between the constant rate and the terminal rates, so it
does not change the accuracy picture below; a filter on the non-damage mismatches of informative reads
would remove it (not done).

**hg38 whole genome** (414,145 records, `-t 6`; totals over the four sets):

| label | CPU s | × bwa | endogenous correct (of 186,011) | correct MAPQ ≥ 25 | bwa-correct lost / moved | wrong MAPQ ≥ 25 | decoys mapped (MAPQ ≥ 25) | decoys MAPQ ≥ 25 <30 / 30-39 / 40+ bp |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | 6,974.1 | 1.00x | 136,814 | 126,393 | - | 466 | 9,847 (3,699) | 3,404 / 294 / 1 |
| S3 constant 0.3 | 2,412.2 | 0.35x | 154,937 | 138,547 | 5 / 15 | 5 | 37,996 (14,745) | 2,551 / 11,871 / 323 |
| S4 positional (default) | 4,327.5 | 0.62x | **155,282** | 140,546 | 5 / 38 | 29 | 27,313 (9,435) | 2,927 / 6,493 / 15 |
| S4-auto `--damage auto` | 5,109.8 | 0.73x | 154,607 | **140,596** | 5 / **5** | 78 | 19,483 (8,175) | 3,652 / 4,517 / 6 |

| label | 0 ev (n=64,201) | 1-3 ev (n=84,194) | 4 ev (n=15,918) | 5+ ev (n=21,698) | <30 bp (n=14,507) | 30-39 bp (n=35,290) | 40-49 bp (n=42,405) | 50-69 bp (n=58,320) | 70+ bp (n=35,489) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | 54,335 | 67,973 | 10,239 | 4,267 | 9,467 | 25,210 | 31,965 | 44,074 | 26,098 |
| S3 constant 0.3 | 54,302 | 69,827 | 13,026 | 17,782 | 10,683 | 28,303 | 35,314 | 49,818 | 30,819 |
| S4 positional | 54,310 | 70,140 | 13,119 | 17,713 | 10,794 | 28,385 | 35,390 | 49,900 | 30,813 |
| S4-auto | 54,314 | 69,827 | 13,004 | 17,462 | 10,627 | 28,212 | 35,223 | 49,757 | 30,788 |

Per damage level (CPU s / endogenous correct / correct q25 / wrong q25 / decoys q25), bwa · S3 · S4 · auto:

| set | bwa | S3 constant 0.3 | S4 positional | S4-auto |
|---|---|---|---|---|
| vi_none | 1,269 / 39,355 / 36,255 / 0 / 857 | 486 / 39,332 / 35,252 / 0 / 3,644 | 680 / 39,337 / 35,646 / 0 / 2,402 | 1,011 / 39,340 / 36,274 / 0 / 586 |
| vi_dhigh | 1,499 / 36,732 / 33,915 / 51 / 903 | 566 / 38,822 / 34,764 / 2 / 3,703 | 865 / 38,940 / 35,275 / 3 / 2,369 | 1,106 / 38,741 / 35,282 / 19 / 2,022 |
| vi_extreme | 2,120 / 30,343 / 28,077 / 219 / 983 | 684 / 38,373 / 34,252 / 2 / 3,753 | 1,132 / 38,505 / 34,796 / 15 / 2,343 | 1,432 / 38,265 / 34,521 / 32 / 2,747 |
| vi_ssextreme | 2,086 / 30,384 / 28,146 / 196 / 956 | 676 / 38,410 / 34,279 / 1 / 3,645 | 1,651 / 38,500 / 34,829 / 11 / 2,321 | 1,561 / 38,261 / 34,519 / 27 / 2,820 |

auto CPU split (mixed run minus the final pass): estimation 201 / 214 / 417 / 451 s, final pass 810 / 892 /
1,015 / 1,110 s. Wall: 187 / 207 / 423 / 507 s, of which the estimation 31 / 39 / 170 / 214 s: each
4,096-unit sub-chunk waits for its slowest read, so the estimation uses the 6 threads poorly on the
extreme sets (2-2.5 threads busy).

**chr1 group** (62,137 records, `-t 6`):

| label | CPU s | × bwa | endogenous correct (of 28,388) | correct MAPQ ≥ 25 | bwa-correct lost / moved | wrong MAPQ ≥ 25 | decoys mapped (MAPQ ≥ 25) | decoys MAPQ ≥ 25 <30 / 30-39 / 40+ bp |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | 244.2 | 1.00x | 21,312 | 19,908 | - | 73 | 752 (388) | 376 / 12 / 0 |
| S3 constant 0.3 | 93.6 | 0.38x | 24,216 | 22,036 | 0 / 2 | 0 | 3,535 (1,700) | 638 / 1,055 / 7 |
| S4 positional (default) | 117.8 | 0.48x | **24,238** | **22,254** | 0 / 4 | 5 | 2,164 (913) | 533 / 380 / 0 |
| S4-auto `--damage auto` | 315.1 | 1.29x | 24,147 | 22,228 | 0 / 2 | 12 | 1,394 (654) | 464 / 190 / 0 |

| label | 0 ev (n=9,704) | 1-3 ev (n=12,652) | 4 ev (n=2,585) | 5+ ev (n=3,447) | <30 bp (n=2,082) | 30-39 bp (n=5,437) | 40-49 bp (n=6,435) | 50-69 bp (n=9,077) | 70+ bp (n=5,357) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | 8,379 | 10,577 | 1,695 | 661 | 1,504 | 3,988 | 4,889 | 6,945 | 3,986 |
| S3 constant 0.3 | 8,367 | 10,770 | 2,168 | 2,911 | 1,652 | 4,502 | 5,485 | 7,890 | 4,687 |
| S4 positional | 8,366 | 10,792 | 2,179 | 2,901 | 1,656 | 4,511 | 5,494 | 7,897 | 4,680 |
| S4-auto | 8,363 | 10,769 | 2,162 | 2,853 | 1,637 | 4,486 | 5,473 | 7,873 | 4,678 |

| set | bwa | S3 constant 0.3 | S4 positional | S4-auto |
|---|---|---|---|---|
| vi_none | 40.6 / 6,127 / 5,687 / 0 / 98 | 21.4 / 6,112 / 5,583 / 0 / 399 | 24.6 / 6,111 / 5,623 / 0 / 230 | 68.8 / 6,109 / 5,689 / 0 / 33 |
| vi_dhigh | 51.3 / 5,739 / 5,365 / 7 / 101 | 20.8 / 6,068 / 5,527 / 0 / 427 | 27.1 / 6,078 / 5,586 / 0 / 222 | 79.6 / 6,055 / 5,579 / 1 / 154 |
| vi_extreme | 74.1 / 4,745 / 4,461 / 35 / 89 | 26.1 / 6,034 / 5,483 / 0 / 438 | 33.5 / 6,039 / 5,536 / 1 / 229 | 79.1 / 6,010 / 5,502 / 5 / 228 |
| vi_ssextreme | 78.1 / 4,701 / 4,395 / 31 / 100 | 25.3 / 6,002 / 5,443 / 0 / 436 | 32.5 / 6,010 / 5,509 / 4 / 232 | 87.6 / 5,973 / 5,458 / 6 / 239 |

chr1 auto CPU split: a plain run at the estimate costs 28.1 / 33.1 / 32.1 / 37.4 s (records identical),
so the estimation (23,192 units for 15,000 reads) is 41-50 s of the 69-88 s.

* **Verdict.** On damaged libraries the constant rate at the *mean* loses to the positional default:
  the mean (0.08-0.14) is far below the terminal rates (0.32-0.53) where most damage events sit, so
  reads with terminal events lose score: hg38 -675 endogenous correct (-251 with 5+ events, -313 with
  1-3), wrong at MAPQ ≥ 25 29 → 78 (dhigh 3 → 19, extreme 15 → 32; bwa 466). Correct at MAPQ ≥ 25 is
  level overall (+50 on hg38, -26 on chr1) because a low rate gives mismatches back their weight and
  MAPQ rises. **On undamaged / lightly damaged data auto is the best mode:** hg38 vi_none decoys at MAPQ
  ≥ 25 2,402 → 586 (bwa 857), correct q25 +628, no loss of correct reads; dhigh decoys 2,369 → 2,022.
  bwa-correct reads moved: 5 (S4 38). Speed: hg38 0.73x bwa (S4 0.62x); a low rate aligns more slowly
  (vi_none decoys 543 s at 0.0009 vs 170 s at 0.3), and the estimation adds 25-41% to the final pass on these
  100,000-molecule inputs (24,576 units aligned), negligible for millions of reads; on 15,000-read chr1 sets it costs 1.5-2x the
  final pass (the estimate needs ~9,000 informative reads whatever the input size).
* **Shipped default unchanged** (positional). `--damage auto` is the mode for libraries believed to be
  weakly damaged or of unknown damage when decoy suppression matters more than the last damaged reads.
  (2026-11-14: the positional estimate, `--damage auto` since 2026-11-13, is now the default; the
  constant estimate measured here is `--damage auto-const`, the "default" here is `--damage 0.3`.)

### 6.12 The fixed model's floor, and `--damage auto` as the default (2026-11-14)

With `--damage auto` the default, the fixed model (`--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`)
has two remaining roles: it seeds the first (coarse) iteration of the estimate, and it is the fallback for
inputs with fewer than 10,000 informative reads. Its floor was varied (fixed model, every other value at
its default) on development data only: the dev tooth M2_T (Hansen et al. 2017, ENA ERR1777527, first
500,000 reads, not one of the paper's teeth; hg38), the five divergent chr21 sets and the four chr1 sets
(15,000 molecules; all three below the estimate's 10,000 informative reads, so `auto` falls back there).
build-v3 (6c97b65), 2 threads.

M2_T (no truth; MAPQ ≥ 25, interior = ≥ 10 bases from both ends):

| setting | mapped q25 | interior C→T | interior G→A | wall (s) |
|---|---|---|---|---|
| floor 0.1 (the fixed default) | 169,394 | 1.240% | 1.092% | 1,226 |
| floor 0.03 | 168,171 | 1.001% | 0.862% | 1,318 |
| floor 0.01 | 168,111 | 0.935% | 0.791% | 1,351 |
| floor 0.005 | 168,063 | 0.918% | 0.775% | 1,306 |
| floor 0.002 | 168,084 | 0.909% | 0.766% | 1,516 |
| `--damage auto` (0.0769 / 0.26 / 0.0058) | 167,093 | 0.769% | 0.639% | 1,081 |
| bwa aln -n 0.01 -o 2 -l 16500 | 167,234 | 0.775% | 0.644% | 1,438 |

Simulated (q25 correct / wrong / contaminant FP; CPU s summed over the sets):

| setting | chr21 dev (5 sets) | chr1 dev (4 sets) | chr1 CPU |
|---|---|---|---|
| floor 0.1 | 140,003 / 17 / 0 | 22,226 / 4 / 512 | 53 |
| floor 0.03 | 140,443 / 21 / 0 | 21,738 / 51 / 373 | 119 |
| floor 0.01 | 140,680 / 21 / 0 | 21,148 / 75 / 362 | 112 |
| floor 0.005 | 140,708 / 24 / 0 | 20,982 / 80 / 356 | 114 |
| floor 0.002 | 140,721 / 24 / 0 | 20,859 / 95 / 344 | 117 |
| `--damage auto` | 140,732 / 31 / 0 | 22,226 / 4 / 512 (fallback) | 101 |

* No fixed floor reproduces the estimate on the real tooth: even at 0.002 the interior C→T stays at 0.91%
  (bwa 0.78%), because the slow default decay (0.1) keeps the rate near 0.1 ten bases in. `--damage auto`
  matches bwa aln's damage pattern and is the fastest setting.
* A low floor is harmful on strongly damaged inputs: on vi_extreme and vi_ssextreme, floor 0.002 loses
  11% of the correct reads, has 20x the wrong ones and triples the CPU time. These are the inputs a
  fallback must not fail on, and the coarse iteration aligns better from a permissive start (M2_T: from
  floor 0.1 it estimated 0.0048 at once).
* **Decision: the fixed model's values stay at 0.3 / 0.1 / 0.1.** The estimate is the default; the
  fallback for small inputs stays permissive and robust; its cost is a few more contaminant reads on
  small, weakly damaged inputs (chr1 vi_none: 135 against 80 at 0.002).

### 6.13 Pipelined batches and a per-read work budget (`--max-work`, 2026-11-15)

On a real tooth on hg38 (the paper's V7T, ENA ERR1777565, 4M reads, 6 threads) BreWeRY used 3.4 of 6 cores
with the fixed model and 5.2 with the estimate. Per-read timing of the first 524,288 reads (2 threads,
`--adna`; branch batch-diag, not merged) showed why: the cost per read is extremely heavy-tailed (fixed
model: median 0.5 ms, p99.99 36 s, single reads up to 40 min), and every batch ended with a barrier
behind its slowest read. Reading and writing between batches cost under 0.1%.

**Pipelined batches** (c69dff2, DESIGN §8): a pool of `-t` threads for the run, up to 3 batches in
flight, threads take chunks of the oldest unfinished batch; `--damage auto` aligns up to 16 estimation
sub-chunks ahead and cancels the unneeded ones. The records are byte-identical to the previous binary
(78 configurations of the test inputs; `cli.threads`). M2_T, 2 threads: busy 100.0% of the run.

**Where the time goes.** On V7T, reads over 10 s are 0.02% (fixed) to 0.05% (estimate) of the reads and
take about 75% of the CPU time. They are near-homopolymers in RY (at least 95% purines or pyrimidines;
about half of the fixed model's time) and copies of repeats that differ mostly by transitions (Alu-like):
10^5 to 10^7 RY candidates each, and for the costly ones most candidates need the gapped DP of the damage
rule (b) (the Pareto label passes), up to 2 ms per candidate. The same read can take 40x longer with the
fixed floor (0.1) than with the estimate's (0.027), whose positional pre-checks reject more windows.

**The work budget.** Each read counts its verification work in units of one candidate row: rows verified
(locate and ungapped comparison) count 1, the DP passes count their cells / 640 and the rule (b) labels
(a positional label: its tail vector) / 128. The weights are a least-squares fit of per-read time on
4,209 V7T reads (the slow ones over-sampled; fixed model and the V7T estimate as a fixed model):
2.2 / 1.7 us per row, 3.1 / 2.8 ns per cell and 15 / 14 ns per label; the fit predicts the time of the
reads over 1 s within -30%/+40% (10th-90th percentile). One unit is about 1.5-2 us. A read that exceeds
`--max-work` units stops its search and is reported at its best locus so far with MAPQ 0 and XT:A:R (no
XA), or unmapped if it has none. A capped mate is too repetitive for sampe's pairing, as bwa's mates with too
many hits: a unique partner can still rescue it (SW in its window, MAPQ from the partner, XT:A:M), and the
partner then gets no XA and no pair-adjusted MAPQ (bwape.c). The count comes from the
thread's DP work space, not from a clock: the records do not depend on `-t` or the batch size
(`cli.threads`: `--max-work 20`, 135 of 5,000 reads capped, every changed record MAPQ 0).
`BREWERY_WORK_DIAG=1` prints one line per read (name, length, ns, search ns, rows, cells, labels,
entries, MAPQ, loci, early stop) for such calibrations.

Choice of the default on development data only (default estimated model, 2 threads; an uncapped run with
the per-read work, the caps applied offline: a capped read loses its MAPQ, its time is scaled by
cap / work). hg38 step sets (100,000 molecules, endogenous and decoy reads; q25 correct of the
endogenous reads; no budget changed the wrong or contaminant reads except as noted) and M2_T (500,000
reads; reads mapped at MAPQ >= 25):

| budget (units) | vi_none CPU / q25 correct | vi_dhigh | vi_extreme | M2_T CPU / q25 mapped |
|---|---|---|---|---|
| none | 1.00 / 36,272 | 1.00 / 35,242 | 1.00 / 34,498 | 1.00 / 167,093 |
| 2^20 | 0.854 / -40 | 0.822 / -33 | 0.670 / -32 (wrong -4) | 0.728 / -129 |
| 2^21 | 0.913 / -28 | 0.879 / -23 | 0.736 / -22 (wrong -3) | 0.791 / -104 |
| **2^22** | **0.967 / -6** | **0.937 / -3** | **0.824 / -2 (wrong -3)** | **0.874 / -31** |
| 2^23 | 0.993 / 0 | 0.968 / 0 | 0.909 / -1 (wrong -1) | 0.942 / -4 |

The reads a small budget loses are not only repeats: at 2^20 most are ordinary short human reads with
MAPQ 37 whose RY sequence has millions of candidates (0.5-9 s each). **Decision: `--max-work 4194304`
(2^22) by default**: at most 0.02% of the q25 reads change, and the tail that makes a real library slow
is bounded (V7T, per-read times of the diagnosis: capping every read at about 10 s cuts the CPU time 2-3x).
`--max-work 0` gives the previous records. Off with `--bwa-compat`.

### 6.14 MAPQ of a unique hit that uses the whole difference budget (2026-11-21)

bwa gives a unique hit whose mismatches equal the budget D MAPQ 25 (approx_mapq): a better locus may lie just
beyond the search. BreWeRY kept the rule, counting only the non-damage mismatches against D. The calibration of
MAPQ on the paper's GRCh38 runs (manuscript 34_bias_checks.py) showed that class to be badly over-confident in
BreWeRY: 357 endogenous reads at MAPQ 25 over the nine datasets, 224 of them wrong, plus 456 of the 1,068
bacterial reads at MAPQ >= 25. In bwa the class is mostly genuine damaged reads (102,526 correct, 692 wrong),
whose damage uses the budget; BreWeRY places those at 37, so what is left at the edge of the budget is mostly
spurious.

Development data only (hg38 step sets, 100,000 molecules, endogenous and decoy reads; default settings): the
class held no correctly placed read (8 wrong endogenous, 1,466 decoys). **Change: in damage-aware mode such a hit
gets MAPQ 0** whenever `--bwa-compat` is off (it keeps 25 and bwa's records). For pairs, such an end no longer triggers the mate rescue (MAPQ >= 17) and is left out of the insert-size estimate, as any low-MAPQ end. Effect (MAPQ >= 25):

| set | endogenous correct | decoys (ccoli / ecoli / random), before -> after |
|---|---|---|
| vi_none | 0.7800 -> 0.7800 | 196 / 92 / 15 -> 129 / 62 / 11 |
| vi_dhigh | 0.7578 -> 0.7578 | 745 / 402 / 112 -> 394 / 207 / 57 |
| vi_extreme | 0.7411 -> 0.7411 | 853 / 620 / 138 -> 471 / 316 / 60 |

Dev tooth M2_T: 167,062 -> 166,837 reads at MAPQ >= 25 (the 224 reads of the class), estimate 0.0769 / 0.26 /
0.0058 -> 0.0765 / 0.26 / 0.0057.

### 6.15 Insert sizes from merged reads and pairs (2026-11-24)

Outside `--bwa-compat` the insert-size model is now one empirical distribution of molecule lengths, sampled by
the merged reads (reference span, MAPQ ≥ 20) and the pairs (insert, both ends MAPQ ≥ 20), pooled over the
batches in submission order; a pair is scored, bounded and rescued with that distribution conditional on the
molecule being too long to have been merged (DESIGN §7.1, the author's decision). `--bwa-compat` keeps
sampe's per-batch Gaussian of the pairs. New option `--proper-quantile` (default: sampe's Bayesian bound).

Validation (development data only): 100,000 molecules cut from hg38 chr21 with the cth842 length distribution
(gargammel `cth842.isize.gz`), double-stranded damage (30% at the ends, decaying by 35% per base), 0.3%
sequencing errors, Illumina adapters, merged with `leeHom --ancientdna --seed 42` (BAM, FF flags kept);
2x50, 2x75 and 2x125 reads, and a 2x125 set with 1,000 more molecules of 230 bp or more (cth842 tail),
since 100,000 molecules leave only 3 pairs at 2x125. Truth from the read names (an end is correct within 5
bp of its molecule end). `-n 0.01 -o 2 -l 16500 -t 1`, default damage model (estimated); index
`data/paper/idx_dev/chr21`. CPU seconds for the whole run (merged reads included), one thread. "packed-sa":
the code before this change (Gaussian of the pairs, per batch); "molecule lengths": this change.

| set (pairs) | model | CPU s | proper | both ends correct | correct but not proper | mean end MAPQ | ends MAPQ ≥ 20 (wrong) |
|---|---|---:|---:|---:|---:|---:|---|
| 2x50 (4,310) | packed-sa | 17.2 | 4,285 (99.42%) | 3,978 | 20 | 50.56 | 7,453 (0) |
| 2x50 (4,310) | molecule lengths | 16.4 | 4,310 (100%) | 3,983 | 0 | 50.65 | 7,454 (0) |
| 2x75 (126) | packed-sa | 13.3 | 123 (97.62%) | 117 | 2 | 51.46 | 219 (0) |
| 2x75 (126) | molecule lengths | 13.4 | 126 (100%) | 118 | 0 | 51.94 | 220 (0) |
| 2x125 (3) | packed-sa | 12.9 | 3 (100%; no estimate, `--max-insert`) | 3 | 0 | 60.00 | 6 (0) |
| 2x125 (3) | molecule lengths | 12.3 | 3 (100%) | 3 | 0 | 60.00 | 6 (0) |
| 2x125 + long (710) | packed-sa | 15.9 | 710 (100%) | 681 | 0 | 54.14 | 1,299 (0) |
| 2x125 + long (710) | molecule lengths | 15.7 | 710 (100%) | 681 | 0 | 54.14 | 1,299 (0) |

* **Proper pairs.** The pairs that sampe's Gaussian left improper are the long tail it cannot describe: 2x50
  molecules of 174-283 bp (its bound: 171 bp), 2x75 molecules of 230, 240 and 289 bp. The molecule-length
  model's thresholds and bounds (log): 2x50 T = 90, B = 479; 2x75 T = 140, B = 503; 2x125 T = 220, B = 598
  (merge limit 219 bp, the 3rd longest merged read; the longest is 238); 2x125 + long T = 240, B = 601 (tail
  rate 0.058-0.065 per bp, from the longest 0.35% of the samples; B − T below 3 x_e everywhere).
* **Placement and pair MAPQ.** 5 (2x50) and 1 (2x75) more pairs with both ends correct (repeat ends placed
  by the conditional insert penalty), no wrong end at MAPQ ≥ 20 in either model, mean end MAPQ equal or
  slightly higher. On the 2x125 sets the records are byte for byte those of packed-sa.
* **Merged reads** are byte for byte unchanged on every set; **`--bwa-compat`** output is byte for byte
  that of packed-sa on every set. CPU time is unchanged within noise.
* **Batches.** With `--batch-size 10000` (ten batches) the molecule-length model gives the same pairs as with
  one batch on all sets (it pools the batches); sampe's model changes with the batch size (2x75: 13 pairs a
  batch, so no estimate, and every pair is proper by `--max-insert`; one batch: 3 improper).
* **Tests.** Unit: the model's empirical part and percentiles, the geometric tail and its robustness to
  chimeric inserts, the threshold, the conditional bound (Bayesian and `--proper-quantile`; on an aDNA-like
  distribution, bwa's Gaussian of all lengths bounds pairs below 200 bp, the conditional bound above every
  2x75 and 2x125 pair), the penalty's monotonicity, the rescue window, the fallback; engine: merged reads and
  pairs share one pool whether in one batch, two batches or as lengths only (`add_molecule_lengths`), and
  `--bwa-compat` ignores merged reads. CLI (`cli.align` 6, `cli.damage_auto` 4c): a mixed rCRS input (every
  pair proper at its place, `-t 3` = `-t 1`, merged records independent of the pairs, `--bwa-compat` pairs
  independent of the merged reads), and `--damage auto` with reused merged reads equal to the plain run
  (it fails if the reused merged reads' lengths are not pooled).
* **Review fixes (2026-11-24).** (1) The model needs 80 samples, not 20, so the tail rate always rests on at
  least 60 samples between x_K and x_e; the rate is at least 1/x_e and the bound at most T + 10 x_e (sampe's
  10 sd ceiling), so a pool with a gap or ties can no longer put the bound and the rescue window tens of kb
  out. (2) The penalty's lower tail counts half a sample where the empirical part has none between T and the
  insert (it was 0, a penalty of about 3,000). (3) The merge limit M is the m-th longest merged read,
  m = max(3, ⌈10⁻⁶ n_merged⌉), not the longest, so one outlier merged read does not raise T for the rest of the
  input. On the four validation sets (default, `--bwa-compat` and `--batch-size 10000`) the records are byte for
  byte those before the fixes; only the 2x125 log changes (T 239 to 220, B 617 to 598). New unit tests:
  `molecule_model_fallback` (20 to 79 samples give no model), `molecule_model_tail_floor_and_cap`,
  `molecule_model_merge_limit_outliers`, and a sparse stretch above T in `molecule_model_penalty`;
  `pairs_follow_sampe` now has 80 pairs.

## 7. Known gaps and open decisions

* **`--damage auto-const` (§6.11; `--damage auto` at the time).** The constant rate at the library mean loses damaged reads against the
  positional default (hg38 -675 correct, wrong q25 29 → 78); decoys bias the estimate up by ≤ 0.008 on
  hg38; the estimation sub-chunks (4,096 units, one barrier each) leave threads idle on slow reads
  (hg38 vi_extreme: 170 s wall for 417 s CPU at -t 6). A positional *estimated* model (end + interior
  rates from the same counts) is the natural next step if auto is to compete on damaged data (done:
  `--damage auto`, 2026-11-13, the default since 2026-11-14).
* **The estimate as the default (2026-11-14, DESIGN §5.7).** Every default run keeps the first 1,000,000
  read units in memory, and an input with fewer than 10,000 informative reads is aligned twice (the
  failed estimate, then the fixed default model; chr1_m15000: about 2x the CPU of `--damage 0.3`). The
  provisional / fixed default values (0.3 / 0.1 / 0.1) are to be re-chosen separately.
* **Short decoys on the whole genome (hg38, §6.9, §6.10).** With the constant model 14,745 of 228,134
  decoy reads map at MAPQ ≥ 25 (bwa 3,699), 80% of them 30-39 bp reads aligned through 4-17 C→T/G→A
  events. The positional model (default since S4) brings this to 9,435 (30-39 bp: 6,493). The rest have
  their events near the read ends, where the model allows them; a lower floor (if real data support it)
  or a length-aware test would be the next levers.
* **Positional damage model (default since S4, DESIGN §5.6): speed.** On hg38 1.8x the constant
  model's CPU (0.62x bwa), chr1 1.26x, rCRS damaged sets 2.6x (0.93x bwa), with `--sensitive` 1.11-1.16x
  bwa. The cost is in reads the model rejects: they run the whole RY budget and the rule-(b) DP of their
  gapped candidates. rCRS ch_extreme merged reads (`-t 8`) with `--damage-decay 0.3 --damage-floor 0.01`:
  69 s CPU against 2.9 s constant (unchanged by the GappedRejects fix, which removed the quadratic case
  on chr1). Per-locus rejection caching and a cheaper rejection of reads beyond any acceptable damage
  pattern are the next levers.
* **Damage model calibration (decision for the user; measured 2026-11-09, docs/CALIBRATION.md).**
  Before Step 1, rule (b) at δ = 0.3 accepted 0.7-1.9% of the bacterial reads against rCRS and 8.5% of
  the chr21 contaminants. On the Step-1 build (RY budget) that is already down to 506 of 375,695 bacterial
  reads on the 12 full rCRS sets (501 at MAPQ ≥ 25; bwa 6), 35 on the perfect sets, and 169 of 5,959 chr21
  contaminants (124 at MAPQ ≥ 25; bwa 2), with no endogenous read misplaced on rCRS; 81% of the NuMT reads
  map to chrM (bwa 54%; expected with an mt-only reference). Five optional knobs now calibrate rule (b)
  (`--dmg-fnr`, `--dmg-min-len`, `--dmg-min-info`, `--dmg-alpha`, `--dmg-mapq`; all off, output unchanged).
  A 105-configuration sweep finds the multiple-testing test `--dmg-alpha` dominant. Presets (not applied):
  * sensitive `--dmg-fnr 1e-4 --dmg-alpha 0.01 --dmg-mapq`: rescue +116,840 over bwa (default
    +116,835), decoys at MAPQ ≥ 25 109 (default 660);
  * **balanced (recommended)** `--dmg-fnr 1e-4 --dmg-alpha 1e-3 --dmg-mapq`: +116,346 (-0.4%), decoys 28,
    chr21 contaminants 20 mapped (14 at MAPQ ≥ 25), +2% CPU;
  * strict `--dmg-fnr 1e-4 --dmg-alpha 1e-4 --dmg-mapq`: +113,829, decoys 5.
  No knob loses or moves a bwa-correct read. Still open: the 124 chr21 bwa-correct reads whose MAPQ drops
  below 25 (damage-explained suboptimal hits in c2, a scoring effect the acceptance knobs do not touch).
  **Checked on chr1 in Step 3 (§6.8): the presets do not transfer.** The chance test rejects true placements
  of repetitive short reads (balanced: -43 correct, 18 wrong at MAPQ ≥ 25 against 0) and costs 5x CPU;
  decoys at MAPQ ≥ 25 fall only from 1,700 to 1,066. On chr1 `-n 0.02` (`--fast`) and `--seed-min-len`
  remove more decoys (1,033; with `--seed-min-len 16` 485, bwa 388) at no or little loss. The decoy
  question on large references stays open: a chance test with N counted within the RY budget, or a
  per-length minimum, are candidates.
* **Row mode default (decision for the user).** `--hi-rows` stays 0. Option: switch it on at T = 1024 with
  `--bwa-compat`, possibly only for SA intervals of 8 or more (chr21: -41% / -16% CPU; rCRS -13% to +5%,
  §6.5). With the default scoring it is slower everywhere and stays off.
* **Seed semantics (decision for the user, 2026-10-30).** With `-l` shorter than the read, the banded DP
  can report an alignment that breaks the seed (more than `-k` RY differences in it), found through
  another path's gapped candidate; text mode can lose such an alignment (rare, HIPLANE.md §3.1). Options:
  (a) leave it (aDNA runs disable the seed; bwa reports no such alignment either); (b) a seed-aware
  verifier that rejects them, which makes the reported set independent of search order and lets row mode
  run on seeded reads too; (c) text mode off for seeded reads (3.3x CPU with `--bwa-compat` at bwa's
  defaults on rCRS).
* **Speed:** see §6.4 and the next steps. On hg38 the current search is projected at 4-1900x bwa
  (fast_search.md §6.3).
* **Circular references:** origin-crossing reads stay unmapped, as in bwa. They also cause most of the
  queue explosions and peak memory on rCRS.
* **Memory:** see §6.3. The `-m` default of 8,000,000 was set by the two chr21 reads of §2.3, which peak
  at 4.7 million entries; hg38 may need more.
* **`--max-verify`:** the default verifies every candidate until the lossless early stop (Step 3, §6.8)
  settles a read at MAPQ 0. On hg38, RY-repetitive reads can have far more RY-identical loci; a random
  30-mer has about 2.6e4 RY candidates (fast_search.md §4.1), and a read with one DNA hit among them is
  never stopped early. A cap is a measured-loss option only.
* **X0/X1 under the early stop:** a stopped read prints the counts verified so far (lower bounds; XT R/U
  follows X0), and its primary is a random pick among the best loci found. `--full-counts` (implied by
  `--bwa-compat`) restores exact counts. Decision for the user: keep this default, or mark stopped reads
  (e.g. a tag) or make `--full-counts` the default (+33% CPU on chr1).
* **Contig-end hits:** bwa reports a read whose best hit hangs off a contig end with flag 0x4 and counts
  that hit in X0/X1. BreWeRY rejects such candidates, because they are not alignments of the reference,
  so the counts can differ on multi-contig references. Not exercised on rCRS or chr21.
* **Pairs across contigs:** two hits on different contigs never pair, and a rescue window is clipped
  to the anchor's contig. bwa pairs and rescues across adjacent contigs and then flags the read
  unmapped.
* **XT:N, XA order:** XT:N uses the exact count of reference N bases under the alignment, where bwa's
  `bns_cnt_ambi` counts the first hole only. XA is ordered by score, then position; bwa uses SA order.
* **Not admissible, as in bwa:** `-e` (non-GAPE) mode, where the D-array prune ignores gap extensions.
  Row mode and text mode are off in that mode (2026-10-30). The seed rule (`-l/-k`) is applied to RY differences only, which is a
  relaxation (a superset of bwa's seeded hits); the transitions that text mode counts and row mode folds
  do not use it (fixed 2026-10-30; before, text mode on rCRS lost 560 of 9,382 compat hits with `-l 32`).
  With `--bwa-compat` at bwa's default seed this maps more reads than bwa (vi_dhigh merged reads: bwa
  82,226, compat 86,095, before the fix 83,188; 0 reads only bwa maps); a DNA seed would need a seed-aware
  verifier (§7, seed semantics).
  Row mode is off for reads the seed applies to. Text mode can still lose an alignment that breaks the
  seed and is reached only through the banded DP of another path (rare; HIPLANE.md §3.1); a seed-aware
  verifier would close this. aDNA runs disable the seed.
* **hg38** index and alignment are untested: requirement 6 of DESIGN §1 waits for the user. The index
  build is estimated at bwa's time, about 56 minutes.

## 8. Next steps (prioritised)

Every step of the approved speed plan (own RY difference budget, exact RY seeds / search schemes, cheaper
verification) is measured with `bench/run_steps.sh`; the results, with deltas against the previous step and
against bwa, are in [STEPS.md](STEPS.md). Its main group is hg38 **chr1** (chr1 only, extracted with
`samtools faidx`; `bench/chr1/`): gargammel/leeHom sets of 300,000 molecules (45% endogenous, 50% bacterial,
5% random; damage none, dhigh, extreme, ssextreme), of which each step aligns a 15,000-molecule subsample
at `-t 6`. On chr1 the S0 baseline costs 223 ms of CPU per read, 57x bwa (3.9 ms), with 140 G entries
expanded for 62k reads; the hi-plane row mode (`--hi-rows 1024`) expands 39% fewer entries but costs 48%
more CPU. S0 places 2,907 more endogenous records correctly than bwa (85.3% vs 75.1%; 0 bwa-correct reads
lost, 2 moved, 0 wrong at MAPQ >= 25 against bwa's 73), but maps 4,855 decoy reads (2,220 at MAPQ >= 25;
bwa 752 / 388), nearly all shorter than 40 bp: the rule (b) calibration (§7) matters at chromosome scale.

**Step 1 done (2026-11-09): the RY budget** (§6.6, default `--ry-err 0.005`; row S1 of STEPS.md). Against
S0+hi / S0 (same records): chr1 CPU 20,539 / 13,849 → 254 s (1.04x bwa; 222.9 → 4.1 ms/read), entries
expanded 140.5 G → 0.11 G; rCRS damaged sets 223.7 / 181.2 → 15.7 s (0.48x bwa); perfect sets 28.4 / 22.4
→ 4.2 s; chr21 681.5 / 495.1 → 8.7 s, contaminants 112.8 / 81.7 → 0.43 ms/read (0.8x bwa). Accuracy: chr1
2,901 more correct records than bwa (S0: 2,907), 0 bwa-correct reads lost; rCRS damaged +74,431 (S0
+74,823), 10 lost; chr21 +59 (S0 +72), 12 lost. Decoys fall (chr1 at MAPQ >= 25: 2,220 → 1,700; rCRS
damaged 1,640 → 167; chr21 290 → 124). Next: Step 2 (exact RY seeds / search schemes), after the
damage-acceptance calibration (§7), which must not change the shipped defaults.

**Step 2 done (2026-11-10): the seed search** (§6.7, DESIGN §4; row S2 of STEPS.md; `--search auto` = exact
RY pieces on the bidirectional RY index, backtracking kept as `--search backtrack` and for `-e`, an active
`-l` seed and `--hi-rows`). Records identical to S1 on every group. CPU S1 → S2: chr1 254.4 → 237.1 s
(-7%, near the noise: 88% of the time is locate + verify), rCRS damaged 15.7 → 11.1 s (-29%, 0.34x bwa),
perfect 4.2 → 3.2 s (-24%), chr21 8.7 → 8.1 s (-8%, 0.97x bwa; contaminants 0.43 → 0.33 ms/read); at bwa's budget
(`--ry-err 0.02`) the seed search is about 3x faster than backtracking. Lossy piece layouts are measured in
[SEEDS.md](SEEDS.md) (off by default): `--seed-min-len 16` gives chr1 0.70x bwa (-32% CPU) for -12 of
24,213 correct records (chr21 -73 of 12,441, rCRS -164 of 387k) and halves chr1 decoys at MAPQ >= 25
(1,700 → 882). Next: Step 3 (cheaper verification: MD strings only for reported hits, batched locate,
the lossless early stop, the hi-plane on candidate rows).

**Step 3 done (2026-11-11): cheaper verification and modes** (§6.8; rows S3a, S3d, S3b, S3, S3-fast,
S3-sensitive of STEPS.md). chr1 CPU S2 → S3a (batched locate) 237.1 → 183.2 s (-23%) → S3d (MD only for
printed alignments, packed compare) 128.3 s (-30%) → S3b (lossless early stop) 96.2 s (-25%; final S3
93.6 s, 0.38x bwa, 2.6x faster than bwa). S3a and S3d leave every record unchanged; S3b changes X0/X1 of
repeat reads and the pick among equal MAPQ-0 loci only. chr21 8.1 → 4.3 s (0.52x bwa); rCRS unchanged
(0.34x). Modes: `--fast` (`-n 0.02`) chr1 0.25x bwa (4x faster) with the same reads placed and 40% fewer
decoys at MAPQ ≥ 25; `--sensitive` (`--ry-err 0.01`) chr1 0.87x bwa with the most reads placed on every
set. The hi-plane row mode was not integrated into the seed search (it would save at most ~3 s of 22).

**Proposals for the user (not applied):**
* DONE (2026-11-11, user decision): `--adna` is the default mode and `-t` defaults to all cores; `--bwa-defaults` restores bwa's generic `-n 0.04 -o 1 -l 32`;
* (done, see above) default `-t 0`;
* SA interval 8 for large references (`brewery index -s 8`: chr1 -29% CPU for 4x the SA memory). The hg38
  benchmark index uses it with 64-bit samples: 6.2 GB of SA, peak RSS 8.6 GB against bwa's 4.4 GB (§6.9);
  33-bit packed samples would bring it to 3.2 GB;
* the X0/X1 reporting of early-stopped reads (§7).

Correctness and specificity first:

1. **Calibrate rule (b)** with the user (§7): measure the contaminant rate per length bin on chr21, and
   then on hg38 once approved, for δ and threshold variants. Also measure the corrected-d_max and
   minimum-length options against the endogenous rescue rate on the rCRS sets.
2. **Circular-reference support** for mtDNA, by aligning across the origin. This maps the 0.3% of reads
   that cross the origin and removes the worst queue explosions.
3. *(Done in Step 3, §6.8.)* **Lossless early stop for verification** (fast_search §4.5).
4. **Smaller queue entries:** 24 bytes instead of 32, with the score derived from the counts, plus a
   cap on vector growth. This cuts peak memory by a quarter or more without changing results.

Performance (fast_search.md §7):

5. *(Done in Step 2 as the exact `e + 1`-piece seed search, §6.7; minU schemes were not needed at
   `k_RY` <= 3, and extra pieces only cost time, SEEDS.md.)* **Stratified minU search schemes** over the
   bidirectional (FMD) RY index, which comes free because complement is a bit flip. They need an edit search with bwa's gap constraints at near-Hamming cost,
   which is the gating item. This is the path to contaminant reads at bwa's speed (projected
   0.3-0.9x bwa's time for 40-100 bp contaminants); the backtracking engine stays as the reference and
   the `--bwa-compat` oracle.
6. *(Done in Step 3 for candidate rows, §6.8: -23% CPU on chr1; text mode's single-row locates are not
   batched.)* **Batched, prefetched locates.**
7. **The hi-plane** (one DNA bit per RY row, 772 MB for hg38) is implemented and merged (`.ryhi`,
   `--hi-rows`, §6.5). Under backtracking it pays only with `--bwa-compat` on sparse-SA indexes. Filtering
   the rows of seed intervals before they are located was measured in Step 3 and would save at most
   about 15% on chr1 (§6.8); not integrated.
8. SIMD verification and cache-aware rank (DESIGN §10).

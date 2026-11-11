# Damage-rule calibration

Status: 2026-11-09, on the Step-1 build (`--ry-err 0.005`). **No shipped default was changed**; this
document proposes presets for the user to decide (STATUS §7). Harness: `bench/run_calibration.sh` +
`bench/calibration.py`; raw rows `work/calib/rows.tsv`, tables `work/calib/table.{tsv,md}`.

**Update 2026-11-11 (Step 3, STATUS §6.8 and §7): the presets were checked on the hg38 chr1 sets and do
not transfer.** There the chance test (`--dmg-alpha`) rejects true placements of repetitive short reads
(balanced: -43 correct, 18 reads placed wrongly at MAPQ >= 25 instead of 0), removes few decoys (MAPQ >= 25:
1,700 → 1,066) and costs 5x CPU; `--dmg-fnr 1e-4` alone adds decoys (1,934). The recommendation below
holds for mtDNA references only; for large references see STATUS §7.

## 1. Summary

The constant-δ model stays as it is. Five options calibrate rule (b) around it (§2); with all of them
at their defaults BreWeRY's output is bit-identical to the Step-1 build. 105 configurations ran on the
12 full rCRS sets, the 6 perfect rCRS sets and the chr21 20k set (§3). The result is one-sided:

* **The multiple-testing test `--dmg-alpha` dominates every other knob.** At `--dmg-alpha 1e-3` the
  decoys mapped at MAPQ ≥ 25 fall from 660 to 28 (rCRS bacterial 501 → 14, perfect 35 → 0, chr21
  contaminants 124 → 14), while the rescue of damaged reads over bwa shrinks by 0.4% (+116,835 →
  +116,346 records placed correctly beyond bwa). Of the 461 reads it gives up, all but 4 are under 30 bp
  and 453 carry 4 or more damage events: reads whose damage leaves too little sequence information to
  place them. It costs +2-4% CPU.
* **A minimum length or a minimum information (`--dmg-min-len`, `--dmg-min-info`) and a smaller δ are
  dominated:** at a similar number of decoys they give up 10-70x more rescued reads (e.g.
  `--dmg-min-len 30`: 5,889 fewer for 56 decoys; `--dmg-alpha 1e-3`: 489 fewer for 28). A smaller δ also multiplies the CPU
  time (δ 0.1: 4.8x, δ 0.05: 20x), because the damaged reads it rejects are then searched to the end
  of the RY budget.
* **`--dmg-fnr 1e-4`** (a looser `d_max`) adds 26 rescued reads on its own (and 479 decoys); with
  `--dmg-alpha` it keeps the extra reads and adds almost no decoys.
* **`--dmg-mapq`** changes no placement and moves the remaining rule-(b) decoys below MAPQ 25 (without
  `--dmg-alpha`: 660 → 106), at the price of 99 correctly placed rescued reads (0.008%) dropping below
  MAPQ 25.
* **No bwa-correct read is lost or moved by any knob** in any configuration (the 519 rCRS + 12 chr21
  reads lost are the Step-1 RY budget's, identical in every row); with the presets, no read that both
  bwa and the default place correctly (12 full rCRS sets + chr21) loses its placement or drops below
  MAPQ 25.

**Presets** (all keep δ = 0.3; none is applied):

| preset | options | rescued vs bwa (all sets) | decoys MAPQ ≥ 25 (rCRS bact. + perfect + chr21) | chr21 contaminants mapped (MAPQ ≥ 25) | CPU |
|---|---|---:|---:|---:|---:|
| current default | — | +116,835 | 660 (501 + 35 + 124) | 169 (124) | 65.3 s |
| sensitive | `--dmg-fnr 1e-4 --dmg-alpha 0.01 --dmg-mapq` | +116,840 | 109 (73 + 0 + 36) | 95 (36) | 66.4 s |
| **balanced (RECOMMENDED)** | `--dmg-fnr 1e-4 --dmg-alpha 1e-3 --dmg-mapq` | **+116,346** | **28 (14 + 0 + 14)** | **20 (14)** | 66.5 s |
| strict | `--dmg-fnr 1e-4 --dmg-alpha 1e-4 --dmg-mapq` | +113,829 | 5 (4 + 0 + 1) | 1 (1) | 67.3 s |
| bwa aln | `-n 0.01 -o 2 -l 16500` | 0 | 8 (6 + 0 + 2) | 2 (2) | |

The recommendation is **balanced**: it keeps 99.6% of the rescue and removes 96% of the decoys. Its
test has a direct meaning: a rule-(b) hit is kept only if the expected number of the read's RY-identical
loci that would match as well by chance is at most 0.001. Because `N` grows with the
genome, the same `--dmg-alpha` stays meaningful on hg38, where a fixed length or information cut would
have to be re-tuned (on chr21 `--dmg-min-info` barely reduces contaminants at all, §4.2).

## 2. The knobs

Rule (b) (DESIGN §5.4) accepts an alignment beyond bwa's budget when its non-damage differences fit `D`
and its `d` damage events (ref C→T, G→A) at `m` damageable sites (ref C read C/T, ref G read G/A)
satisfy `d ≤ d_max(m)`, the binomial quantile of `Binomial(m, δ)` at the `-n` tail. The model stays the
user's constant-δ model; the knobs only calibrate around it. All of them are per read, cost O(1) per
candidate (table lookups), and default to the current behaviour (default output is bit-identical to
the Step-1 build: record md5 on the 8 datasets both ran). With `--bwa-compat` rule (b) is off and they do nothing.

| option | default | test added to rule (b) |
|---|---|---|
| `--damage δ` | 0.3 | (existing) also sets the damage penalty `s_dmg = round(-10 log10 δ)` (0.3: 5, 0.2: 7, 0.1: 10, 0.05: 13; a mismatch is 30), so it changes the ranking of hits and the MAPQ window too |
| `--dmg-fnr F` | `-n` | `d_max(m)` at tail `F` instead of `-n`. A *smaller* F gives a *larger* `d_max` (fewer true reads rejected): it loosens the rule |
| `--dmg-min-len L` | 0 | rule (b) only for reads of at least L bp (after `-q` trimming) |
| `--dmg-min-info K` | 0 | `m − d ≥ K` |
| `--dmg-alpha A` | 0 (off) | `N · p(d, m) ≤ A` |
| `--dmg-mapq` | off | MAPQ of a primary only rule (b) accepts ≤ `phred(1 − exp(−N · p(d, m)))` |

**Why `m − d` is the information of a rule-(b) alignment.** A hit comes from an RY match, so the question
is how much the DNA comparison adds. At a random locus whose RY sequence equals the read's, every
reference base is one of the two bases of the read base's RY class, each with probability ½ (uniform
within the class). Under rule (b):

* a read **T** is matched by a reference T (match) or C (damage); a read **A** by A (match) or G
  (damage). Either way the position passes; only the damage count `d ≤ d_max` limits it;
* a read **C** passes only against a reference C (T→C is a non-damage transition, which costs from
  the `D` budget); a read **G** only against a G. Each is a fair coin at a random RY-identical locus.

So the read C/G bases matched by the reference, `m − d` (ref C read C + ref G read G), are the only
positions where a random RY-identical locus fails with probability ½: `m − d` is the number of bits
the DNA comparison adds to the RY match under rule (b), and `P(random RY-identical locus has them all)
= 2^−(m−d)`. A rule-(a) alignment needs no such test: there a read T against a reference C costs a
difference too. `--dmg-min-info K` demands `K` such bits.

**The chance test (`--dmg-alpha`).** The probability that a random RY-identical locus passes rule (b)
at least as well as the observed alignment is, with `c` and `a` the read's C/G and A/T base counts and
`B_n ~ Binomial(n, ½)`:

    p(d, m) = P(B_c ≥ m − d) · P(B_a ≤ d)

(at least as many matched C/G, at most as many damage events among the read's A/T, which a random
locus turns into damage with probability ½ each). The read is compared against `N` such loci, where
**`N` = the number of loci (both strands) whose RY sequence equals the read's**: the size of the read's
exact RY SA interval, the interval the search's 0-difference path ends in, computed by one backward
pass of `len` rank queries per read (only when the knob is on), counted as at least 1 (the hit's own
locus need not be RY-identical when it has an RY difference). `N · p` is the expected number of loci
passing as well by chance (a Bonferroni/E-value bound), and rule (b) requires `N · p ≤ A`. `N` grows
with genome size and shrinks with read length (a random 25-mer has ~2.4 RY copies on chr21, ~180 on
hg38; a 50-mer none), which is exactly the multiple-testing problem of STATUS §7. Exact `log10` binomial
tails come from a table (n ≤ 512).

**`--dmg-mapq`.** bwa's MAPQ of a rule-(b)-only primary is 37 when unique, whatever its evidence. The
cap is the phred-scaled probability that at least one of the `N` RY-identical loci passes by chance,
`1 − exp(−N p)` (capped at 60), i.e. the same statistic as `--dmg-alpha`, reported instead of
thresholded. Rule-(a) hits keep bwa's MAPQ.

**Exactness.** Every test is monotone: if `(d, m)` passes, so does any `(d', m')` with `d' ≤ d`,
`m' ≥ m` (`d_max` is non-decreasing; `m − d` grows; both binomial tails shrink). That is precisely
the dominance the banded verifier's Pareto DP over `(d, m)` uses, so the verifier still returns the
lowest-score *accepted* alignment of each candidate window (test
`align.verify.banded_calibrated_rule_b_vs_exhaustive`, 3000 random cases against exhaustive
enumeration). A read that a knob rejects at one alignment can therefore still map through another,
e.g. a rule-(a) alignment, or a gapped one with a different `(d, m)`.

**Limitations.** The null model is a random RY-identical locus with uniform bases within each RY
class; real decoys are not random. Bacterial reads against rCRS hit **homologous** sequence (rRNA
genes), which carries far more than chance similarity, and neither `p` nor `N` sees that; NuMTs are
true homologs by construction. `N` counts RY-identical loci only, not loci within the RY budget.
CpG depletion and GC skew are ignored.

## 3. Sweep

**Data.** rCRS (16.6 kb, `data/sim/rcrs`): the 12 full gargammel/leeHom sets `vi_*` and `ch_*` (none,
single, dmid, dhigh, extreme, ssextreme; 131,000 molecules each: 100k mt, 1k NuMT, 30k bacterial;
merged reads + unmerged pairs, 1.63 M records) and the 6 `perfect_vi_*` sets (26,200 merged reads each,
no sequencing error). chr21 (hg38 chr21 only): the 20,000-read set of `bench/run_steps.sh` (14,041
endogenous, 5,959 bacterial + random). Nothing ran on hg38 or chr1.

**Runs.** `brewery aln -t 6 -n 0.01 -o 2 -l 16500 <options>` once per dataset, Step-1 index
(`work/steps/idx/c831b4e23bcd`), scored with `bench/eval_gargammel.py` (rCRS, tolerance 10 bp) and
`bench/steps.py chr21-eval`, against bwa's stored alignments (`work/rcrs_bench/results/bwa_adna`,
`work/steps/bwa`). One configuration takes ~30 s (65 CPU s) at δ 0.3, 4 min at δ 0.05. The `--dmg-mapq`
variants were re-run rather than re-scored from the same alignments: pairs take the single-end MAPQ
into sampe's pair MAPQ and insert-size estimate, so only merged reads would have been exact; at 30 s a
run, re-running was cheaper than an approximation. The default row was checked bit-identical (record
md5) to the Step-1 (S1) runs on all 8 datasets they share.

**Grid.** Coarse: δ {0.3, 0.2, 0.1} × `--dmg-fnr` {−n = 0.01, 1e-3, 1e-4} × `--dmg-min-len` {0, 25, 30};
at δ 0.3 and 0.2 also `--dmg-min-info 10` / `--dmg-alpha 0.01` / both (× fnr {−n, 1e-4} × min-len {0, 25}).
δ 0.05 only in 5 configurations: at 4 min each and with half the rescue it is far off the frontier.
Refinement around the frontier: `--dmg-alpha` {0.1, 3e-2, 0.01, 3e-3, 1e-3, 3e-4, 1e-4} × min-len {0, 25,
28, 30} at δ 0.3 and 0.2, fnr 1e-4 with alpha, `--dmg-min-info` {4, 6, 8, 12}, and `--dmg-mapq` on the
presets and alone.

**Metrics** (`bench/calibration.py`; "gain" = endogenous records placed correctly minus bwa's on the
same records): endogenous correct overall, on the extreme sets (vi/ch_extreme) and ss-extreme sets, by
damage events and length; bwa-correct records lost (unmapped) or moved (placed elsewhere with MAPQ > 0
on one side); endogenous wrong placements; bacterial decoys (mapped, MAPQ ≥ 20/25/30); NuMT reads
mapped; chr21: gain, lost, moved, bwa-correct reads whose MAPQ drops below 25, contaminants mapped
(MAPQ ≥ 25); CPU (user + sys, all 20 datasets).

NuMT reads mapped is *not* a specificity measure here: with an mtDNA-only reference a NuMT read's
nearest sequence is its mt homolog, and mapping it there is the expected answer (bwa maps 54%, the
default 81%; every preset 80-81%). Contamination with nuclear DNA has to be handled with a reference
that contains the nuclear genome.

## 4. Results

### 4.1 One knob at a time (from the default)

| change | gain | decoys q25 | rCRS bact. (q25 / q30) | chr21 contam. (q25) | chr21 moved / q25 drop | CPU s |
|---|---:|---:|---:|---:|---:|---:|
| default (δ 0.3) | 116,835 | 660 | 501 / 285 | 169 (124) | 11 / 124 | 65.3 |
| `--dmg-fnr 1e-4` | 116,861 | 1,139 | 947 / 513 | 182 (132) | 11 / 124 | 65.7 |
| `--dmg-min-len 25` | 114,762 | 177 | 53 / 41 | 169 (124) | 11 / 124 | 66.1 |
| `--dmg-min-len 30` | 110,946 | 56 | 24 / 17 | 46 (32) | 8 / 118 | 66.4 |
| `--dmg-min-info 6` | 115,716 | 233 | 104 / 68 | 160 (118) | 13 / 121 | 65.4 |
| `--dmg-min-info 10` | 108,307 | 69 | 0 / 0 | 87 (69) | 8 / 118 | 72.5 |
| `--dmg-alpha 0.01` | 116,821 | 185 | 115 / 92 | 92 (70) | 11 / 119 | 66.4 |
| `--dmg-alpha 1e-3` | 116,335 | 28 | 14 / 5 | 19 (14) | 9 / 118 | 67.4 |
| `--dmg-mapq` | 116,835 | 106 | 73 / 12 | 169 (33) | 11 / 124 | 67.3 |
| `--damage 0.2` | 116,422 | 320 | 217 / 123 | 113 (88) | 8 / 110 | 69.2 |
| `--damage 0.1` | 103,927 | 68 | 46 / 36 | 27 (22) | 5 / 95 | 311.9 |
| `--damage 0.1 --dmg-fnr 1e-4` | 116,170 | 354 | 249 / 139 | 113 (87) | 5 / 96 | 98.9 |
| `--damage 0.05` | 54,501 | 7 | 4 / 2 | 3 (3) | 4 / 66 | 1,331.9 |
| `--damage 0.05 --dmg-fnr 1e-4` | 106,662 | 137 | 99 / 60 | 48 (38) | 4 / 69 | 452.8 |

(decoys q25 = rCRS bacterial + perfect bacterial + chr21 contaminants at MAPQ ≥ 25; bwa: 8.)

### 4.2 Reading the table

* **Most decoys are short.** Default: 448 of the 501 rCRS bacterial decoys at MAPQ ≥ 25 are under 25 bp,
  and 92 of the 124 chr21 ones are 25-29 bp (`work/calib/characterize.py` on the kept per-read tables
  of `work/calib_keep`). A length cut removes them, but also every heavily damaged short endogenous read:
  `--dmg-min-len 30` gives up 5,900 rescued reads to leave 56 decoys.
* **`--dmg-min-info` does not scale with the genome.** It removes rCRS bacterial reads (homologs
  with few C/G matches) but hardly touches the chr21 contaminants (169 → 87 even at K = 10, at a cost of
  8,500 rescued reads): on chr21 the decoy matches are random RY-identical loci, whose number the
  information threshold does not see. `--dmg-alpha` counts them (`N`), which is why it controls both.
* **δ is a poor lever.** Lowering it tightens `d_max` for every read alike, so it loses long, heavily
  damaged reads that are unambiguous, and because those reads are then searched exhaustively CPU grows
  4.8-20x. It also raises the damage penalty `s_dmg`; that, not acceptance, is what lowers the chr21
  "q25 drop" (124 → 66 at δ 0.05): damage-explained suboptimal hits within one mismatch penalty of the
  best count in bwa's c2. None of the acceptance knobs moves it much (117-124), see §6.
* **`--dmg-fnr 1e-4` with `--dmg-alpha`** is free: the looser `d_max` adds 19-26 rescued reads (heavily
  damaged ones), and the chance test removes the decoys it would add (balanced vs `--dmg-alpha 1e-3`
  alone: +11 reads, same 28 decoys).
* **`--dmg-mapq`** keeps every alignment and marks the weak ones: the rCRS bacterial decoys at MAPQ ≥ 30
  fall 285 → 12 and the chr21 contaminants at MAPQ ≥ 25 124 → 33; 99 correctly placed rescued reads
  (of 1.30 M correct at MAPQ ≥ 25) drop below 25. With `--dmg-alpha 1e-3` it changes nothing at MAPQ 25 (every accepted hit has N·p ≤ 1e-3,
  phred ≥ 30), but it still lowers MAPQ 37 to 30-36 where the evidence is thinner, so downstream MAPQ
  filters keep working at stricter thresholds.

### 4.3 The presets by damage and length

Endogenous records placed correctly, rCRS 12 full sets (bwa's denominators: damage events 0 / 1 / 2 / 3 /
4 / 5+ = 630,113 / 173,348 / 131,544 / 104,118 / 75,447 / 139,400; length < 30 / 30-39 / 40-49 / 50-69 /
70+ = 103,593 / 210,484 / 238,970 / 359,271 / 341,652):

| | 0 | 1 | 2 | 3 | 4 | 5+ | < 30 bp | 30-39 | 40-49 | 50-69 | 70+ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa | 587,170 | 161,919 | 122,649 | 95,985 | 55,311 | 37,765 | 93,550 | 182,324 | 206,645 | 299,939 | 278,341 |
| default | 586,775 | 161,886 | 122,653 | 96,732 | 69,912 | 129,256 | 98,899 | 199,109 | 223,382 | 331,142 | 314,682 |
| sensitive | 586,775 | 161,886 | 122,653 | 96,732 | 69,913 | 129,257 | 98,890 | 199,117 | 223,384 | 331,143 | 314,682 |
| balanced | 586,775 | 161,886 | 122,653 | 96,724 | 69,798 | 128,926 | 98,443 | 199,110 | 223,384 | 331,143 | 314,682 |
| strict | 586,775 | 161,886 | 122,652 | 96,193 | 68,988 | 127,965 | 96,242 | 199,008 | 223,384 | 331,143 | 314,682 |

Of the reads the default places correctly and **balanced** does not (rCRS + chr21), 362 are under 25 bp,
95 are 25-29 bp and 4 are 30-39 bp; 453 of them carry 4 or more damage events. **Strict** gives up
2,759 such reads (1,752 under 25 bp). The rescue at 5+ damage events stays 3.4x bwa's in every preset.
chr21: gain over bwa +59 (default), +59 (sensitive), +60 (balanced), +61 (strict); the extreme and
ss-extreme gains are in the full table.

### 4.4 Pareto frontier

Gain (all sets) against decoys at MAPQ ≥ 25 (flag F in the full table; the same set when bwa-correct
reads lost + moved are added to the cost, flag h). The frontier, from most to least sensitive:

| options (δ 0.3 unless given) | gain | decoys q25 |
|---|---:|---:|
| `--dmg-fnr 1e-4` | 116,861 | 1,139 |
| `--dmg-fnr 1e-4 --dmg-alpha 3e-2` | 116,858 | 355 |
| `--dmg-fnr 1e-4 --dmg-alpha 0.01 --dmg-mapq` (sensitive) | 116,840 | 109 |
| `--dmg-mapq` | 116,835 | 106 |
| `--dmg-fnr 1e-4 --dmg-alpha 3e-3` | 116,713 | 97 |
| `--dmg-fnr 1e-4 --dmg-alpha 1e-3 [--dmg-mapq]` (balanced) | 116,346 | 28 |
| `--damage 0.2 --dmg-alpha 1e-3` | 116,039 | 26 |
| `--dmg-fnr 1e-4 --dmg-alpha 3e-4` | 115,234 | 11 |
| `--dmg-fnr 1e-4 --dmg-alpha 1e-4 [--dmg-mapq]` (strict) | 113,829 | 5 |
| `--damage 0.2 --dmg-alpha 1e-4` | 113,606 | 4 |
| `--damage 0.1 --dmg-min-len 30` | 99,898 | 0 |

Every frontier point but the last uses `--dmg-alpha` or `--dmg-mapq`; no `--dmg-min-len` or
`--dmg-min-info` configuration is on it except the last one, which costs 4.8x CPU.

## 5. Full table

All 105 configurations (δ 0.3 omitted from the options; "gain" = all sets, rCRS = 12 full sets,
"lost+moved" = bwa-correct records unmapped or moved, all sets; bact = rCRS 12 sets; P = Pareto flags,
§4.4; CPU = all 20 datasets at -t 6). Sorted by gain.

| options | P | CPU s | gain | rCRS | extreme | ss-extr. | lost+moved | bact (q25) | bact q30 | NuMT | perfect | chr21 | chr21 moved | chr21 q25 drop | chr21 contam (q25) |
|---|:-:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `--dmg-fnr 1e-4` | Fh | 65.7 | 116861 | 106437 | 45106 | 53186 | 542 | 995 (947) | 513 | 10064 | 10365 | 59 | 11 | 124 | 182 (132) |
| `--dmg-fnr 1e-4 --dmg-alpha 3e-2` | Fh | 66.7 | 116858 | 106434 | 45106 | 53183 | 542 | 241 (241) | 177 | 10061 | 10365 | 59 | 11 | 121 | 147 (111) |
| `--dmg-fnr 1e-3` |  | 65.9 | 116858 | 106434 | 45106 | 53183 | 542 | 852 (815) | 446 | 10063 | 10365 | 59 | 11 | 124 | 177 (130) |
| `--damage 0.2 --dmg-fnr 1e-4` |  | 67.5 | 116853 | 106429 | 45106 | 53178 | 541 | 753 (741) | 406 | 10061 | 10364 | 60 | 10 | 111 | 171 (129) |
| `--dmg-fnr 1e-4 --dmg-alpha 0.01 --dmg-mapq` | Fh | 66.4 | 116840 | 106417 | 45104 | 53168 | 542 | 117 (73) | 12 | 10058 | 10364 | 59 | 11 | 119 | 95 (36) |
| `--dmg-fnr 1e-4 --dmg-alpha 0.01` |  | 66.4 | 116840 | 106417 | 45104 | 53168 | 542 | 117 (117) | 94 | 10058 | 10364 | 59 | 11 | 119 | 95 (71) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-alpha 0.01` |  | 69.5 | 116837 | 106414 | 45104 | 53165 | 541 | 117 (117) | 94 | 10057 | 10363 | 60 | 10 | 108 | 94 (72) |
| `--dmg-mapq` | Fh | 67.3 | 116835 | 106415 | 45105 | 53165 | 542 | 506 (73) | 12 | 10059 | 10361 | 59 | 11 | 124 | 169 (33) |
| `--dmg-alpha 0.1` |  | 67.5 | 116835 | 106415 | 45105 | 53165 | 542 | 421 (416) | 246 | 10059 | 10361 | 59 | 11 | 123 | 165 (126) |
| `(default)` |  | 65.3 | 116835 | 106415 | 45105 | 53165 | 542 | 506 (501) | 285 | 10059 | 10361 | 59 | 11 | 124 | 169 (124) |
| `--dmg-alpha 0.01` |  | 66.4 | 116821 | 106402 | 45103 | 53154 | 542 | 115 (115) | 92 | 10055 | 10360 | 59 | 11 | 119 | 92 (70) |
| `--damage 0.2 --dmg-fnr 1e-3` |  | 68.7 | 116802 | 106386 | 45104 | 53137 | 541 | 424 (424) | 238 | 10051 | 10356 | 60 | 10 | 111 | 145 (110) |
| `--dmg-fnr 1e-4 --dmg-alpha 3e-3` | Fh | 66.5 | 116713 | 106301 | 45080 | 53076 | 542 | 62 (62) | 50 | 10050 | 10353 | 59 | 10 | 119 | 50 (35) |
| `--dmg-min-info 4` |  | 64.7 | 116658 | 106248 | 45056 | 53049 | 542 | 292 (292) | 166 | 10055 | 10351 | 59 | 11 | 122 | 166 (123) |
| `--damage 0.2 --dmg-alpha 0.1` |  | 73.2 | 116422 | 106036 | 45054 | 52837 | 540 | 217 (217) | 123 | 10025 | 10325 | 61 | 8 | 109 | 110 (87) |
| `--damage 0.2` |  | 69.2 | 116422 | 106036 | 45054 | 52837 | 540 | 217 (217) | 123 | 10025 | 10325 | 61 | 8 | 110 | 113 (88) |
| `--damage 0.2 --dmg-alpha 0.01` |  | 71.0 | 116420 | 106034 | 45053 | 52836 | 540 | 100 (100) | 82 | 10024 | 10325 | 61 | 8 | 108 | 63 (49) |
| `--dmg-fnr 1e-4 --dmg-alpha 1e-3` | Fh | 67.8 | 116346 | 105963 | 44974 | 52848 | 541 | 14 (14) | 5 | 10035 | 10323 | 60 | 9 | 118 | 20 (14) |
| `--dmg-fnr 1e-4 --dmg-alpha 1e-3 --dmg-mapq` | Fh | 66.5 | 116346 | 105963 | 44974 | 52848 | 541 | 14 (14) | 5 | 10035 | 10323 | 60 | 9 | 118 | 20 (14) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-alpha 1e-3` | h | 68.0 | 116345 | 105962 | 44974 | 52847 | 540 | 14 (14) | 5 | 10035 | 10322 | 61 | 8 | 108 | 19 (14) |
| `--dmg-alpha 1e-3` |  | 67.4 | 116335 | 105954 | 44973 | 52840 | 541 | 14 (14) | 5 | 10035 | 10321 | 60 | 9 | 118 | 19 (14) |
| `--damage 0.1 --dmg-fnr 1e-4` |  | 98.9 | 116170 | 105796 | 45046 | 52605 | 537 | 249 (249) | 139 | 10013 | 10310 | 64 | 5 | 96 | 113 (87) |
| `--damage 0.2 --dmg-alpha 1e-3` | Fh | 72.6 | 116039 | 105683 | 44940 | 52602 | 540 | 13 (13) | 5 | 10009 | 10295 | 61 | 8 | 108 | 10 (8) |
| `--dmg-min-info 6` |  | 65.4 | 115716 | 105382 | 44738 | 52530 | 542 | 104 (104) | 68 | 10041 | 10275 | 59 | 10 | 121 | 160 (118) |
| `--dmg-fnr 1e-4 --dmg-alpha 3e-4` | Fh | 66.2 | 115234 | 104945 | 44590 | 52258 | 541 | 7 (7) | 1 | 9982 | 10229 | 60 | 9 | 118 | 5 (4) |
| `--dmg-fnr 1e-4 --dmg-min-len 25` |  | 66.1 | 114784 | 104540 | 44308 | 52212 | 542 | 125 (125) | 79 | 10028 | 10185 | 59 | 11 | 124 | 182 (132) |
| `--dmg-fnr 1e-3 --dmg-min-len 25` |  | 66.1 | 114781 | 104537 | 44308 | 52209 | 542 | 99 (99) | 65 | 10027 | 10185 | 59 | 11 | 124 | 177 (130) |
| `--dmg-fnr 1e-4 --dmg-min-len 25 --dmg-alpha 0.01` |  | 66.4 | 114780 | 104536 | 44308 | 52208 | 542 | 25 (25) | 17 | 10024 | 10185 | 59 | 11 | 119 | 95 (71) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 25 --dmg-alpha 0.01` |  | 69.0 | 114777 | 104533 | 44308 | 52205 | 541 | 25 (25) | 17 | 10023 | 10184 | 60 | 10 | 108 | 94 (72) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 25` |  | 68.4 | 114777 | 104533 | 44308 | 52205 | 541 | 84 (84) | 60 | 10025 | 10184 | 60 | 10 | 111 | 171 (129) |
| `--dmg-min-len 25 --dmg-alpha 0.01` |  | 66.7 | 114762 | 104522 | 44307 | 52195 | 542 | 25 (25) | 17 | 10021 | 10181 | 59 | 11 | 119 | 92 (70) |
| `--dmg-min-len 25 --dmg-alpha 0.1` |  | 66.5 | 114762 | 104522 | 44307 | 52195 | 542 | 50 (50) | 40 | 10023 | 10181 | 59 | 11 | 123 | 165 (126) |
| `--dmg-min-len 25` |  | 66.1 | 114762 | 104522 | 44307 | 52195 | 542 | 53 (53) | 41 | 10023 | 10181 | 59 | 11 | 124 | 169 (124) |
| `--damage 0.2 --dmg-fnr 1e-3 --dmg-min-len 25` |  | 68.2 | 114730 | 104494 | 44306 | 52168 | 541 | 34 (34) | 22 | 10016 | 10176 | 60 | 10 | 111 | 145 (110) |
| `--dmg-fnr 1e-4 --dmg-min-len 25 --dmg-alpha 1e-3` |  | 67.2 | 114664 | 104431 | 44291 | 52120 | 541 | 7 (7) | 0 | 10004 | 10173 | 60 | 9 | 118 | 20 (14) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 25 --dmg-alpha 1e-3` |  | 68.5 | 114663 | 104430 | 44291 | 52119 | 540 | 7 (7) | 0 | 10004 | 10172 | 61 | 8 | 108 | 19 (14) |
| `--dmg-min-len 25 --dmg-alpha 1e-3` |  | 67.4 | 114654 | 104423 | 44290 | 52113 | 541 | 7 (7) | 0 | 10004 | 10171 | 60 | 9 | 118 | 19 (14) |
| `--damage 0.2 --dmg-min-len 25 --dmg-alpha 0.01` |  | 72.2 | 114392 | 104183 | 44262 | 51901 | 540 | 19 (19) | 12 | 9990 | 10148 | 61 | 8 | 108 | 63 (49) |
| `--damage 0.2 --dmg-min-len 25 --dmg-alpha 0.1` |  | 73.0 | 114392 | 104183 | 44262 | 51901 | 540 | 20 (20) | 12 | 9991 | 10148 | 61 | 8 | 109 | 110 (87) |
| `--damage 0.2 --dmg-min-len 25` |  | 69.9 | 114392 | 104183 | 44262 | 51901 | 540 | 20 (20) | 12 | 9991 | 10148 | 61 | 8 | 110 | 113 (88) |
| `--damage 0.2 --dmg-min-len 25 --dmg-alpha 1e-3` |  | 71.9 | 114359 | 104153 | 44258 | 51875 | 540 | 6 (6) | 0 | 9978 | 10145 | 61 | 8 | 108 | 10 (8) |
| `--damage 0.1 --dmg-fnr 1e-4 --dmg-min-len 25` |  | 97.9 | 114120 | 103923 | 44251 | 51652 | 537 | 25 (25) | 17 | 9978 | 10133 | 64 | 5 | 96 | 113 (87) |
| `--damage 0.1 --dmg-fnr 1e-3` |  | 147.5 | 113909 | 103742 | 44703 | 50899 | 537 | 116 (116) | 67 | 9923 | 10102 | 65 | 5 | 96 | 68 (53) |
| `--dmg-fnr 1e-4 --dmg-alpha 1e-4` | Fh | 66.5 | 113829 | 103660 | 44077 | 51568 | 541 | 4 (4) | 0 | 9925 | 10108 | 61 | 9 | 117 | 1 (1) |
| `--dmg-fnr 1e-4 --dmg-alpha 1e-4 --dmg-mapq` | Fh | 67.3 | 113829 | 103660 | 44077 | 51568 | 541 | 4 (4) | 0 | 9925 | 10108 | 61 | 9 | 117 | 1 (1) |
| `--dmg-alpha 1e-4` |  | 67.7 | 113824 | 103656 | 44077 | 51564 | 541 | 4 (4) | 0 | 9925 | 10107 | 61 | 9 | 117 | 1 (1) |
| `--dmg-min-len 25 --dmg-alpha 1e-4` |  | 69.3 | 113668 | 103515 | 44013 | 51501 | 541 | 4 (4) | 0 | 9920 | 10092 | 61 | 9 | 117 | 1 (1) |
| `--damage 0.2 --dmg-alpha 1e-4` | Fh | 72.0 | 113606 | 103454 | 44054 | 51385 | 539 | 4 (4) | 0 | 9905 | 10089 | 63 | 7 | 109 | 0 (0) |
| `--damage 0.2 --dmg-min-len 25 --dmg-alpha 1e-4` |  | 71.9 | 113450 | 103313 | 43990 | 51322 | 539 | 4 (4) | 0 | 9900 | 10074 | 63 | 7 | 109 | 0 (0) |
| `--dmg-min-info 8` |  | 67.3 | 113164 | 103076 | 43873 | 51186 | 542 | 19 (19) | 14 | 9974 | 10028 | 60 | 9 | 120 | 137 (103) |
| `--dmg-min-len 28 --dmg-alpha 0.01` |  | 67.0 | 112841 | 102770 | 43612 | 51226 | 542 | 16 (16) | 9 | 9964 | 10012 | 59 | 10 | 118 | 48 (34) |
| `--dmg-min-len 28 --dmg-alpha 0.1` |  | 66.5 | 112841 | 102770 | 43612 | 51226 | 542 | 24 (24) | 17 | 9964 | 10012 | 59 | 10 | 119 | 65 (47) |
| `--dmg-min-len 28 --dmg-alpha 1e-3` |  | 67.1 | 112819 | 102749 | 43609 | 51208 | 541 | 7 (7) | 0 | 9957 | 10010 | 60 | 8 | 118 | 15 (11) |
| `--damage 0.2 --dmg-min-len 28 --dmg-alpha 1e-3` |  | 72.0 | 112529 | 102484 | 43579 | 50973 | 540 | 6 (6) | 0 | 9931 | 9984 | 61 | 7 | 108 | 7 (6) |
| `--damage 0.2 --dmg-min-len 28 --dmg-alpha 0.01` |  | 71.8 | 112529 | 102484 | 43579 | 50973 | 540 | 10 (10) | 4 | 9935 | 9984 | 61 | 7 | 108 | 26 (20) |
| `--damage 0.2 --dmg-min-len 28 --dmg-alpha 0.1` |  | 73.2 | 112529 | 102484 | 43579 | 50973 | 540 | 10 (10) | 4 | 9935 | 9984 | 61 | 7 | 108 | 30 (24) |
| `--dmg-min-len 28 --dmg-alpha 1e-4` |  | 67.2 | 112459 | 102422 | 43532 | 50961 | 541 | 4 (4) | 0 | 9904 | 9976 | 61 | 8 | 117 | 1 (1) |
| `--damage 0.2 --dmg-min-len 28 --dmg-alpha 1e-4` |  | 71.8 | 112241 | 102220 | 43509 | 50782 | 539 | 4 (4) | 0 | 9884 | 9958 | 63 | 6 | 109 | 0 (0) |
| `--damage 0.1 --dmg-fnr 1e-3 --dmg-min-len 25` |  | 147.0 | 111983 | 101984 | 43938 | 50031 | 537 | 11 (11) | 6 | 9891 | 9934 | 65 | 5 | 96 | 68 (53) |
| `--dmg-fnr 1e-4 --dmg-min-len 30` |  | 65.2 | 110961 | 101079 | 42898 | 50347 | 541 | 51 (51) | 31 | 9917 | 9822 | 60 | 8 | 118 | 57 (41) |
| `--dmg-fnr 1e-4 --dmg-min-len 30 --dmg-alpha 0.01` |  | 67.9 | 110960 | 101078 | 42898 | 50346 | 541 | 16 (16) | 9 | 9915 | 9822 | 60 | 8 | 117 | 38 (27) |
| `--dmg-fnr 1e-3 --dmg-min-len 30` |  | 65.2 | 110960 | 101078 | 42898 | 50346 | 541 | 37 (37) | 21 | 9916 | 9822 | 60 | 8 | 118 | 52 (38) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 30 --dmg-alpha 0.01` |  | 69.7 | 110957 | 101075 | 42898 | 50343 | 540 | 16 (16) | 9 | 9914 | 9821 | 61 | 7 | 108 | 37 (27) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 30` |  | 68.2 | 110957 | 101075 | 42898 | 50343 | 540 | 31 (31) | 19 | 9914 | 9821 | 61 | 7 | 108 | 47 (34) |
| `--dmg-fnr 1e-4 --dmg-min-len 30 --dmg-alpha 1e-3` |  | 66.8 | 110952 | 101071 | 42898 | 50339 | 541 | 7 (7) | 0 | 9908 | 9821 | 60 | 8 | 117 | 12 (8) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 30 --dmg-alpha 1e-3` |  | 68.7 | 110951 | 101070 | 42898 | 50338 | 540 | 7 (7) | 0 | 9908 | 9820 | 61 | 7 | 108 | 11 (8) |
| `--dmg-min-len 30 --dmg-alpha 0.01` |  | 66.6 | 110946 | 101067 | 42897 | 50336 | 541 | 16 (16) | 9 | 9913 | 9819 | 60 | 8 | 117 | 36 (26) |
| `--dmg-min-len 30` |  | 66.4 | 110946 | 101067 | 42897 | 50336 | 541 | 24 (24) | 17 | 9913 | 9819 | 60 | 8 | 118 | 46 (32) |
| `--dmg-min-len 30 --dmg-alpha 0.1` |  | 67.3 | 110946 | 101067 | 42897 | 50336 | 541 | 24 (24) | 17 | 9913 | 9819 | 60 | 8 | 118 | 46 (32) |
| `--dmg-min-len 30 --dmg-alpha 1e-3` |  | 68.7 | 110942 | 101063 | 42897 | 50332 | 541 | 7 (7) | 0 | 9908 | 9819 | 60 | 8 | 117 | 11 (8) |
| `--damage 0.2 --dmg-fnr 1e-3 --dmg-min-len 30` |  | 68.5 | 110921 | 101046 | 42896 | 50316 | 540 | 11 (11) | 4 | 9906 | 9814 | 61 | 7 | 108 | 30 (22) |
| `--dmg-min-len 30 --dmg-alpha 1e-4` |  | 67.0 | 110832 | 100965 | 42884 | 50247 | 541 | 4 (4) | 0 | 9872 | 9806 | 61 | 8 | 117 | 1 (1) |
| `--damage 0.2 --dmg-min-len 30 --dmg-alpha 1e-3` |  | 71.7 | 110674 | 100816 | 42871 | 50111 | 540 | 6 (6) | 0 | 9883 | 9797 | 61 | 7 | 108 | 4 (3) |
| `--damage 0.2 --dmg-min-len 30 --dmg-alpha 0.01` |  | 71.7 | 110674 | 100816 | 42871 | 50111 | 540 | 10 (10) | 4 | 9885 | 9797 | 61 | 7 | 108 | 15 (11) |
| `--damage 0.2 --dmg-min-len 30` |  | 70.1 | 110674 | 100816 | 42871 | 50111 | 540 | 10 (10) | 4 | 9885 | 9797 | 61 | 7 | 108 | 17 (13) |
| `--damage 0.2 --dmg-min-len 30 --dmg-alpha 0.1` |  | 73.5 | 110674 | 100816 | 42871 | 50111 | 540 | 10 (10) | 4 | 9885 | 9797 | 61 | 7 | 108 | 17 (13) |
| `--damage 0.2 --dmg-min-len 30 --dmg-alpha 1e-4` |  | 72.7 | 110614 | 100763 | 42861 | 50068 | 539 | 4 (4) | 0 | 9852 | 9788 | 63 | 6 | 109 | 0 (0) |
| `--damage 0.1 --dmg-fnr 1e-4 --dmg-min-len 30` |  | 97.2 | 110383 | 100540 | 42855 | 49851 | 537 | 10 (10) | 4 | 9871 | 9779 | 64 | 4 | 95 | 16 (12) |
| `--damage 0.1 --dmg-fnr 1e-3 --dmg-min-len 30` |  | 147.4 | 108458 | 98796 | 42590 | 48376 | 537 | 5 (5) | 1 | 9792 | 9597 | 65 | 4 | 95 | 4 (4) |
| `--dmg-fnr 1e-4 --dmg-min-info 10 --dmg-alpha 0.01` |  | 75.4 | 108309 | 98702 | 42169 | 48734 | 541 | 0 (0) | 0 | 9781 | 9550 | 57 | 8 | 115 | 63 (47) |
| `--dmg-fnr 1e-4 --dmg-min-info 10` |  | 73.6 | 108309 | 98702 | 42169 | 48734 | 541 | 0 (0) | 0 | 9781 | 9550 | 57 | 8 | 118 | 92 (72) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-info 10 --dmg-alpha 0.01` |  | 78.0 | 108308 | 98701 | 42169 | 48733 | 540 | 0 (0) | 0 | 9781 | 9549 | 58 | 7 | 106 | 62 (48) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-info 10` |  | 75.9 | 108308 | 98701 | 42169 | 48733 | 540 | 0 (0) | 0 | 9781 | 9549 | 58 | 7 | 107 | 89 (72) |
| `--dmg-min-info 10 --dmg-alpha 0.01` |  | 74.9 | 108307 | 98701 | 42169 | 48733 | 541 | 0 (0) | 0 | 9781 | 9549 | 57 | 8 | 115 | 60 (46) |
| `--dmg-min-info 10` |  | 72.5 | 108307 | 98701 | 42169 | 48733 | 541 | 0 (0) | 0 | 9781 | 9549 | 57 | 8 | 118 | 87 (69) |
| `--damage 0.2 --dmg-min-info 10 --dmg-alpha 0.01` |  | 79.9 | 108145 | 98551 | 42154 | 48598 | 540 | 0 (0) | 0 | 9761 | 9536 | 58 | 7 | 106 | 37 (29) |
| `--damage 0.2 --dmg-min-info 10` |  | 78.4 | 108145 | 98551 | 42154 | 48598 | 540 | 0 (0) | 0 | 9761 | 9536 | 58 | 7 | 107 | 56 (46) |
| `--dmg-fnr 1e-4 --dmg-min-len 25 --dmg-min-info 10 --dmg-alpha 0.01` |  | 74.1 | 108001 | 98419 | 42043 | 48603 | 541 | 0 (0) | 0 | 9777 | 9525 | 57 | 8 | 115 | 63 (47) |
| `--dmg-fnr 1e-4 --dmg-min-len 25 --dmg-min-info 10` |  | 73.3 | 108001 | 98419 | 42043 | 48603 | 541 | 0 (0) | 0 | 9777 | 9525 | 57 | 8 | 118 | 92 (72) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 25 --dmg-min-info 10 --dmg-alpha 0.01` |  | 77.2 | 108000 | 98418 | 42043 | 48602 | 540 | 0 (0) | 0 | 9777 | 9524 | 58 | 7 | 106 | 62 (48) |
| `--damage 0.2 --dmg-fnr 1e-4 --dmg-min-len 25 --dmg-min-info 10` |  | 76.7 | 108000 | 98418 | 42043 | 48602 | 540 | 0 (0) | 0 | 9777 | 9524 | 58 | 7 | 107 | 89 (72) |
| `--dmg-min-len 25 --dmg-min-info 10 --dmg-alpha 0.01` |  | 74.4 | 107999 | 98418 | 42043 | 48602 | 541 | 0 (0) | 0 | 9777 | 9524 | 57 | 8 | 115 | 60 (46) |
| `--dmg-min-len 25 --dmg-min-info 10` |  | 73.9 | 107999 | 98418 | 42043 | 48602 | 541 | 0 (0) | 0 | 9777 | 9524 | 57 | 8 | 118 | 87 (69) |
| `--damage 0.2 --dmg-min-len 25 --dmg-min-info 10 --dmg-alpha 0.01` |  | 79.4 | 107837 | 98268 | 42028 | 48467 | 540 | 0 (0) | 0 | 9757 | 9511 | 58 | 7 | 106 | 37 (29) |
| `--damage 0.2 --dmg-min-len 25 --dmg-min-info 10` |  | 77.6 | 107837 | 98268 | 42028 | 48467 | 540 | 0 (0) | 0 | 9757 | 9511 | 58 | 7 | 107 | 56 (46) |
| `--damage 0.05 --dmg-fnr 1e-4` |  | 452.8 | 106662 | 97047 | 43110 | 45846 | 536 | 99 (99) | 60 | 9726 | 9549 | 66 | 4 | 69 | 48 (38) |
| `--damage 0.1 --dmg-alpha 0.01` |  | 310.7 | 103927 | 94632 | 42279 | 44311 | 537 | 41 (41) | 36 | 9645 | 9230 | 65 | 5 | 94 | 17 (13) |
| `--damage 0.1` |  | 311.9 | 103927 | 94632 | 42279 | 44311 | 537 | 46 (46) | 36 | 9645 | 9230 | 65 | 5 | 95 | 27 (22) |
| `--damage 0.1 --dmg-alpha 1e-3` |  | 312.6 | 103882 | 94590 | 42263 | 44286 | 537 | 7 (7) | 5 | 9640 | 9227 | 65 | 5 | 94 | 3 (2) |
| `--damage 0.1 --dmg-min-len 25` |  | 313.1 | 102512 | 93349 | 41701 | 43723 | 537 | 0 (0) | 0 | 9615 | 9098 | 65 | 5 | 95 | 27 (22) |
| `--dmg-min-info 12` |  | 84.7 | 101217 | 92334 | 39647 | 45239 | 541 | 0 (0) | 0 | 9521 | 8826 | 57 | 8 | 114 | 40 (31) |
| `--damage 0.1 --dmg-min-len 30` | Fh | 312.3 | 99898 | 91003 | 40653 | 42586 | 537 | 0 (0) | 0 | 9541 | 8830 | 65 | 4 | 94 | 1 (1) |
| `--damage 0.05` |  | 1331.9 | 54501 | 49438 | 23863 | 19670 | 536 | 4 (4) | 2 | 8713 | 4999 | 64 | 4 | 66 | 3 (3) |
| `--damage 0.05 --dmg-alpha 0.01` |  | 1339.9 | 54501 | 49438 | 23863 | 19670 | 536 | 4 (4) | 2 | 8713 | 4999 | 64 | 4 | 66 | 3 (3) |
| `--damage 0.05 --dmg-min-info 10` |  | 1341.6 | 52682 | 47793 | 23104 | 18922 | 536 | 0 (0) | 0 | 8617 | 4828 | 61 | 3 | 66 | 2 (2) |

## 6. Open points

* **Decision for the user:** adopt a preset as the default (recommended: balanced). The code needs no
  change beyond the defaults in `AlnOptions` (`dmg_fnr`, `dmg_alpha`, `dmg_mapq`); tests that pin the
  default output (the cli.align oracle fixture, the full validation's oracle comparison) would then have
  to be regenerated, and the oracle (ORACLE.md) taught the chance test.
* **Genome scale.** chr1 was not run (this task was limited to rCRS and chr21). On chr1 the Step-1 build
  maps 1,700 decoys at MAPQ ≥ 25 against bwa's 388; `--dmg-alpha` is designed for exactly that (`N`
  grows with the genome) and should be checked there next, with one run per preset (~5 min each).
* **chr21 MAPQ drops (124 bwa-correct reads below MAPQ 25).** Not an acceptance effect (the knobs move
  it by at most 7): damage-explained suboptimal hits enter bwa's c2 window because a damage event costs
  5 instead of 30. A damage-aware c2 (count a suboptimal hit only if its extra events are unlikely under
  δ) is the matching fix, separate from this calibration.
* **Homologous decoys** (bacterial rRNA on rCRS) are not random: the remaining balanced decoys (14 on
  rCRS: 7 under 25 bp, 7 of 30-39 bp) pass the chance test honestly; only a nuclear or bacterial
  decoy in the reference removes those.
* **`N` counts RY-identical loci only.** A read whose hits have one RY difference has `N` = 1 even if
  thousands of loci are within its budget; a count within the RY budget would be stricter, at the cost
  of a second, inexact search. Not needed on the data measured here.
* **CPU of rejected reads.** Every read rule (b) rejects is searched to the end of its RY budget; that is
  why a stricter δ costs so much and why `--dmg-alpha` costs 2-4%. The lossless early stop of
  fast_search.md §4.5 (Step 3) would reduce it.

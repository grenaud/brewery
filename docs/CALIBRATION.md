# Damage-rule calibration

Status: 2026-11-09, on the Step-1 build (`--ry-err 0.005`). **No shipped default was changed**; this
document proposes presets for the user to decide (STATUS §7). Harness: `bench/run_calibration.sh` +
`bench/calibration.py`; raw rows `work/calib/rows.tsv`, tables `work/calib/table.{tsv,md}`. Since
2026-11-14 the harness puts `DAMAGE_BASE` (default `--damage 0.3`, the fixed default model) before every
config's options; `DAMAGE_BASE="--damage 0.3 --damage-decay 0"` gives the constant model of §1-6.

**Update 2026-11-11 (Step 3, STATUS §6.8 and §7): the presets were checked on the hg38 chr1 sets and do
not transfer.** There the chance test (`--dmg-alpha`) rejects true placements of repetitive short reads
(balanced: -43 correct, 18 reads placed wrongly at MAPQ >= 25 instead of 0), removes few decoys (MAPQ >= 25:
1,700 → 1,066) and costs 5x CPU; `--dmg-fnr 1e-4` alone adds decoys (1,934). The recommendation below
holds for mtDNA references only; for large references see STATUS §7.

**Update 2026-11-11 (positional damage model, §7): the default damage model is now the positional
model, `--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`,** chosen on the hg38 chr1 sets and checked on
hg38 (more endogenous reads placed, 36-46% fewer decoys at MAPQ ≥ 25, 1.3-1.8x the CPU of the constant
model, still 0.5-0.6x bwa's). `--damage-decay 0` restores the constant model that §1-6 calibrate.
**Update 2026-11-14: the default of `brewery aln` now estimates the positional model from the input
(`--damage auto`, DESIGN §5.7);** the model above is the fixed default model, used when `--damage FLOAT`,
`--damage-decay` or `--damage-floor` is given (`--damage 0.3` alone selects it) and as the provisional
model of the estimate. The measurements in this document are of fixed models.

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

## 7. Positional damage model (2026-11-11)

The positional model (DESIGN §5.6: rate `floor + (δ_end − floor)(1 − λ)^x` at distance x from the end
where the substitution type is raised; cost −10 log10(rate), rule (b) a Poisson-binomial tail over
the aligned C/G sites) has three knobs: `--damage` (δ_end), `--damage-decay` (λ) and `--damage-floor`.
Harness: `work/cal/run_sweep.sh` (configs `work/cal/cfg{1,2,3}.tsv`) runs `bench/run_steps.sh` on the
chr1 group (15,000 molecules × none/dhigh/extreme/ss-extreme, 62,137 reads, `-t 6`, one run;
`SS_EXTRA=--ss-library`: the ss-extreme set gets `--ss-library` whenever the positional model is on);
table: `python3 -I bench/posdmg_cal.py work/cal/sweep --ref const`. Binary: 524fd9f (the
GappedRejects fix below), constant model = `const`.

### 7.1 Result

* **Floors of 0.001-0.03 lose rescue.** Every setting with floor ≤ 0.03 places 345-2,773 fewer
  endogenous reads than the constant model (losses at 5+ damage events and in reads ≥ 50 bp) and
  places 38-117 reads wrongly at MAPQ ≥ 25 (constant: 0; bwa: 73), for decoys at MAPQ ≥ 25 of 325-659
  (constant 1,700, bwa 388). The reason is the simulation: gargammel's damage here has a high
  interior rate. Measured on the truth (`work/cal/empirical_rates.py`, merged reads; C→T by distance
  from the 5' end, G→A from the 3' end): dhigh 0.33 at the end, 0.16 at 3 bp, a plateau of ~0.14
  from 6 bp; extreme and ss-extreme 0.50, 0.38, 0.32 at 6 bp, ~0.23 from 12 bp. A floor of 0.01 calls a
  real interior event a 20-dB substitution, and a 50 bp read with six interior events fails the tail.
* **A floor near the measured interior rate wins on both axes.** Floor 0.1 with a slow decay keeps
  every rescued read and removes about half of the decoys:

| setting | CPU (× const) | correct (Δ const) | wrong MAPQ ≥ 25 | decoys MAPQ ≥ 25 (30-39 bp) |
|---|---:|---:|---:|---:|
| bwa aln | 244.2 s (2.63x) | 21,312 (-2,904) | 73 | 388 (12) |
| constant (`--damage-decay 0`) | 92.8 s | 24,216 | 0 | 1,700 (1,055) |
| **d 0.3, λ 0.1, floor 0.1 (chosen)** | 120.7 s (1.30x) | 24,238 (+22) | 5 | 913 (380) |
| d 0.3, λ 0.1, floor 0.15 | 112.7 s (1.21x) | 24,256 (+40) | 2 | 1,106 (568) |
| d 0.3, λ 0.2, floor 0.1 | 125.4 s (1.35x) | 24,188 (-28) | 11 | 756 (274) |
| d 0.3, λ 0.3, floor 0.1 | 143.0 s (1.54x) | 24,160 (-56) | 7 | 720 (241) |
| d 0.4, λ 0.2, floor 0.1 (runner-up) | 125.7 s (1.36x) | 24,216 (0) | 3 | 823 (329) |
| d 0.5, λ 0.1, floor 0.1 | 111.2 s (1.20x) | 24,270 (+54) | 0 | 1,133 (624) |
| d 0.3, λ 0.1, floor 0.03 | 255.8 s (2.76x) | 23,871 (-345) | 38 | 659 (196) |
| d 0.3, λ 0.3, floor 0.01 | 177.3 s (1.91x) | 21,926 (-2,290) | 117 | 418 (29) |

* **Choice: `--damage 0.3 --damage-decay 0.1 --damage-floor 0.1`.** On chr1 it is the setting that
  gains correct reads while halving the decoys (and leaves `--damage` at its old value, so
  `--damage-decay 0` is exactly the old default). The runner-up (δ_end 0.4, λ 0.2) was run on hg38
  too and lost there (below).
* **hg38 whole genome** (the §6.9 sets of STATUS, 414,145 records, `-t 6`; STEPS.md rows S4, S4-alt
  in `work/cal/hg38alt`):

| hg38 | CPU (× bwa) | correct (Δ constant) | correct MAPQ ≥ 25 | bwa-correct lost / moved | wrong MAPQ ≥ 25 | decoys MAPQ ≥ 25 (30-39 bp) |
|---|---:|---:|---:|---:|---:|---:|
| bwa aln | 6,974 s (1.00x) | 136,814 | 126,393 | | 466 | 3,699 (294) |
| constant (S3) | 2,412 s (0.35x) | 154,937 | 138,547 | 5 / 15 | 5 | 14,745 (11,871) |
| **chosen (S4)** | 4,328 s (0.62x) | 155,282 (+345) | 140,546 | 5 / 38 | 29 | 9,435 (6,493) |
| runner-up (δ_end 0.4, λ 0.2) | 4,433 s (0.64x) | 155,106 (+169) | 140,531 | 5 / 45 | 39 | 9,117 (6,045) |

  Evidence for the default: more endogenous reads placed (+345, +1,999 at MAPQ ≥ 25) and 36% fewer
  decoys at MAPQ ≥ 25 (30-39 bp: -45%), at 1.8x the constant model's CPU (still 0.62x bwa's). Costs:
  wrong placements at MAPQ ≥ 25 5 → 29 (bwa 466) and bwa-correct reads moved 15 → 38 of 136,814.
* **Other groups (STEPS.md row S4):** chr21 +14 correct, contaminants at MAPQ ≥ 25 124 → 61, CPU
  0.53x → 0.62x bwa; **rCRS damaged sets -1,024 of 387,122 correct (-0.26%; reads with 5+ events, mostly
  on vi_ssextreme), decoys 167 → 45, CPU 0.36x → 0.93x bwa**; rCRS perfect sets -146 of 119,654.
* **Caveat: the floor is fitted to the simulation.** Real libraries usually have interior rates of
  0.01-0.03 (the sims: 0.14-0.23). Against the constant model (0.3 everywhere) a floor of 0.1 is
  still more permissive than real interior damage needs, so on real data it should not lose rescue
  relative to the constant model; a lower floor would remove more decoys there and should be
  measured on a real or realistically simulated library before lowering the default.
* **Decoys remain 2.6x bwa's on hg38** (9,435 vs 3,699). Most are 30-39 bp reads whose events sit
  near the ends; the positional model only stops interior events.

### 7.2 Speed: rejected reads and the rejected-window cache

The first chr1 runs took 1,388 s CPU on vi_extreme alone (constant 25 s), with single purine-run reads
(`AAGAAG…`, an all-R RY string, 1.5×10^5 RY-identical loci on chr1) running for ~700 s. A read the model
rejects runs its whole RY budget, and every gapped candidate window it rejects was kept in a vector
that every later candidate scanned linearly (`GappedRejects`), so the cost grew with the square of the
windows. A hash map (commit 524fd9f) makes it 63 s on the same set with identical output; on chr1 the
model now costs 1.2-1.5x the constant model at floor 0.1 and 1.6-2.8x at lower floors (more reads
rejected and searched to the end). rCRS ch_extreme merged reads (`-t 8`) are unchanged by the fix:
2.9 s CPU constant, 69.3 s with `--damage-decay 0.3` (floor 0.01), where few windows are rejected per
read and the cost is the search and the rule-(b) DP of rejected reads (STATUS §7).

### 7.3 Full sweep (chr1 group)

| label | options | CPU s | × bwa | × const | endogenous correct | Δ const | ± bwa | correct MAPQ ≥ 25 | bwa-correct lost / moved | wrong MAPQ ≥ 25 | decoys mapped (MAPQ ≥ 25) | decoys MAPQ ≥ 25 <30 / 30-39 / 40+ bp |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | `aln -n 0.01 -o 2 -l 16500` | 244.2 | 1.00x | 2.63x | 21,312 | -2904 | +0 | 19,908 | - | 73 | 752 (388) | 376 / 12 / 0 |
| const | `-` | 92.8 | 0.38x | 1.00x | 24,216 | +0 | +2904 | 22,036 | 0 / 2 | 0 | 3,535 (1,700) | 638 / 1,055 / 7 |
| d30_k1_f001 | `--damage-decay 0.1 --damage-floor 0.001` | 214.8 | 0.88x | 2.32x | 23,087 | -1129 | +1775 | 21,442 | 0 / 6 | 64 | 1,442 (596) | 453 / 143 / 0 |
| d30_k1_f01 | `--damage-decay 0.1 --damage-floor 0.01` | 237.3 | 0.97x | 2.56x | 23,391 | -825 | +2079 | 21,673 | 0 / 7 | 53 | 1,512 (622) | 461 / 161 / 0 |
| d30_k1_f03 | `--damage-decay 0.1 --damage-floor 0.03` | 255.8 | 1.05x | 2.76x | 23,871 | -345 | +2559 | 22,042 | 0 / 5 | 38 | 1,635 (659) | 463 / 196 / 0 |
| d30_k2_f001 | `--damage-decay 0.2 --damage-floor 0.001` | 183.4 | 0.75x | 1.98x | 22,033 | -2183 | +721 | 20,574 | 0 / 8 | 117 | 1,052 (440) | 404 / 36 / 0 |
| d30_k2_f01 | `--damage-decay 0.2 --damage-floor 0.01` | 202.5 | 0.83x | 2.18x | 22,336 | -1880 | +1024 | 20,821 | 0 / 8 | 111 | 1,122 (461) | 408 / 53 / 0 |
| d30_k2_f03 | `--damage-decay 0.2 --damage-floor 0.03` | 251.8 | 1.03x | 2.71x | 23,197 | -1019 | +1885 | 21,494 | 0 / 6 | 82 | 1,295 (527) | 435 / 92 / 0 |
| d30_k3_f001 | `--damage-decay 0.3 --damage-floor 0.001` | 163.3 | 0.67x | 1.76x | 21,697 | -2519 | +385 | 20,305 | 0 / 10 | 98 | 870 (383) | 357 / 26 / 0 |
| d30_k3_f01 | `--damage-decay 0.3 --damage-floor 0.01` | 177.3 | 0.73x | 1.91x | 21,926 | -2290 | +614 | 20,477 | 0 / 7 | 117 | 990 (418) | 389 / 29 / 0 |
| d30_k3_f03 | `--damage-decay 0.3 --damage-floor 0.03` | 257.3 | 1.05x | 2.77x | 22,770 | -1446 | +1458 | 21,103 | 0 / 5 | 113 | 1,151 (465) | 396 / 69 / 0 |
| d30_k4_f001 | `--damage-decay 0.4 --damage-floor 0.001` | 155.4 | 0.64x | 1.68x | 21,574 | -2642 | +262 | 20,223 | 0 / 10 | 93 | 782 (367) | 347 / 20 / 0 |
| d30_k4_f01 | `--damage-decay 0.4 --damage-floor 0.01` | 172.9 | 0.71x | 1.86x | 21,758 | -2458 | +446 | 20,332 | 0 / 6 | 106 | 897 (400) | 374 / 26 / 0 |
| d30_k4_f03 | `--damage-decay 0.4 --damage-floor 0.03` | 232.8 | 0.95x | 2.51x | 22,515 | -1701 | +1203 | 20,891 | 0 / 5 | 114 | 1,102 (453) | 393 / 60 / 0 |
| d30_k5_f001 | `--damage-decay 0.5 --damage-floor 0.001` | 152.1 | 0.62x | 1.64x | 21,498 | -2718 | +186 | 20,169 | 0 / 8 | 103 | 729 (373) | 353 / 20 / 0 |
| d30_k5_f01 | `--damage-decay 0.5 --damage-floor 0.01` | 160.7 | 0.66x | 1.73x | 21,670 | -2546 | +358 | 20,262 | 0 / 5 | 106 | 838 (375) | 352 / 23 / 0 |
| d30_k5_f03 | `--damage-decay 0.5 --damage-floor 0.03` | 221.4 | 0.91x | 2.39x | 22,394 | -1822 | +1082 | 20,782 | 0 / 5 | 112 | 1,068 (440) | 388 / 52 / 0 |
| d30_k7_f001 | `--damage-decay 0.7 --damage-floor 0.001` | 150.1 | 0.61x | 1.62x | 21,443 | -2773 | +131 | 20,142 | 0 / 5 | 96 | 615 (325) | 310 / 15 / 0 |
| d30_k7_f01 | `--damage-decay 0.7 --damage-floor 0.01` | 155.8 | 0.64x | 1.68x | 21,592 | -2624 | +280 | 20,176 | 0 / 5 | 107 | 785 (371) | 348 / 23 / 0 |
| d30_k7_f03 | `--damage-decay 0.7 --damage-floor 0.03` | 214.8 | 0.88x | 2.32x | 22,241 | -1975 | +929 | 20,647 | 0 / 5 | 116 | 1,029 (426) | 380 / 46 / 0 |
| d30_k1_f05 | `--damage-decay 0.1 --damage-floor 0.05` | 201.9 | 0.83x | 2.18x | 24,086 | -130 | +2774 | 22,198 | 0 / 6 | 14 | 1,779 (724) | 486 / 238 / 0 |
| d30_k1_f1 | `--damage-decay 0.1 --damage-floor 0.1` | 120.7 | 0.49x | 1.30x | 24,238 | +22 | +2926 | 22,254 | 0 / 4 | 5 | 2,164 (913) | 533 / 380 / 0 |
| d30_k1_f15 | `--damage-decay 0.1 --damage-floor 0.15` | 112.7 | 0.46x | 1.21x | 24,256 | +40 | +2944 | 22,225 | 0 / 4 | 2 | 2,560 (1,106) | 538 / 568 / 0 |
| d30_k2_f05 | `--damage-decay 0.2 --damage-floor 0.05` | 256.4 | 1.05x | 2.76x | 23,780 | -436 | +2468 | 21,978 | 0 / 4 | 41 | 1,446 (592) | 450 / 142 / 0 |
| d30_k2_f1 | `--damage-decay 0.2 --damage-floor 0.1` | 125.4 | 0.51x | 1.35x | 24,188 | -28 | +2876 | 22,214 | 0 / 4 | 11 | 1,867 (756) | 482 / 274 / 0 |
| d30_k2_f15 | `--damage-decay 0.2 --damage-floor 0.15` | 114.9 | 0.47x | 1.24x | 24,237 | +21 | +2925 | 22,223 | 0 / 4 | 4 | 2,336 (1,010) | 538 / 472 / 0 |
| d30_k3_f05 | `--damage-decay 0.3 --damage-floor 0.05` | 260.9 | 1.07x | 2.81x | 23,574 | -642 | +2262 | 21,800 | 0 / 6 | 64 | 1,340 (552) | 442 / 110 / 0 |
| d30_k3_f1 | `--damage-decay 0.3 --damage-floor 0.1` | 143.0 | 0.59x | 1.54x | 24,160 | -56 | +2848 | 22,201 | 0 / 5 | 7 | 1,763 (720) | 479 / 241 / 0 |
| d30_k3_f15 | `--damage-decay 0.3 --damage-floor 0.15` | 115.1 | 0.47x | 1.24x | 24,224 | +8 | +2912 | 22,212 | 0 / 5 | 3 | 2,244 (960) | 528 / 432 / 0 |
| d30_k05_f03 | `--damage-decay 0.05 --damage-floor 0.03` | 177.2 | 0.73x | 1.91x | 24,173 | -43 | +2861 | 22,243 | 0 / 4 | 6 | 2,114 (879) | 510 / 369 / 0 |
| d30_k05_f01 | `--damage-decay 0.05 --damage-floor 0.01` | 202.7 | 0.83x | 2.19x | 24,072 | -144 | +2760 | 22,190 | 0 / 5 | 16 | 2,003 (828) | 514 / 314 / 0 |
| d20_k1_f1 | `--damage 0.2 --damage-decay 0.1 --damage-floor 0.1` | 134.8 | 0.55x | 1.45x | 24,193 | -23 | +2881 | 22,220 | 0 / 5 | 7 | 1,858 (757) | 483 / 274 / 0 |
| d20_k2_f1 | `--damage 0.2 --damage-decay 0.2 --damage-floor 0.1` | 153.6 | 0.63x | 1.66x | 24,140 | -76 | +2828 | 22,179 | 0 / 7 | 14 | 1,714 (703) | 488 / 215 / 0 |
| d40_k1_f1 | `--damage 0.4 --damage-decay 0.1 --damage-floor 0.1` | 115.3 | 0.47x | 1.24x | 24,257 | +41 | +2945 | 22,246 | 0 / 4 | 2 | 2,443 (1,032) | 529 / 503 / 0 |
| d40_k2_f1 | `--damage 0.4 --damage-decay 0.2 --damage-floor 0.1` | 125.7 | 0.51x | 1.36x | 24,216 | +0 | +2904 | 22,241 | 0 / 5 | 3 | 2,007 (823) | 494 / 329 / 0 |
| d50_k1_f1 | `--damage 0.5 --damage-decay 0.1 --damage-floor 0.1` | 111.2 | 0.46x | 1.20x | 24,270 | +54 | +2958 | 22,247 | 0 / 6 | 0 | 2,719 (1,133) | 509 / 624 / 0 |
| d50_k2_f1 | `--damage 0.5 --damage-decay 0.2 --damage-floor 0.1` | 126.7 | 0.52x | 1.37x | 24,237 | +21 | +2925 | 22,256 | 0 / 8 | 3 | 2,169 (893) | 510 / 383 / 0 |
| d30_k1_f07 | `--damage-decay 0.1 --damage-floor 0.07` | 138.9 | 0.57x | 1.50x | 24,179 | -37 | +2867 | 22,249 | 0 / 4 | 7 | 1,914 (771) | 488 / 283 / 0 |
| d30_k15_f1 | `--damage-decay 0.15 --damage-floor 0.1` | 124.5 | 0.51x | 1.34x | 24,210 | -6 | +2898 | 22,233 | 0 / 6 | 8 | 1,957 (793) | 483 / 310 / 0 |
| d40_k15_f1 | `--damage 0.4 --damage-decay 0.15 --damage-floor 0.1` | 127.8 | 0.52x | 1.38x | 24,239 | +23 | +2927 | 22,258 | 0 / 5 | 4 | 2,171 (893) | 517 / 376 / 0 |

Endogenous correct by damage events in the read (truth), then by effective length; in brackets Δ const.

| label | 0 ev (n=9,704) | 1-3 ev (n=12,652) | 4 ev (n=2,585) | 5+ ev (n=3,447) | <30 bp (n=2,082) | 30-39 bp (n=5,437) | 40-49 bp (n=6,435) | 50-69 bp (n=9,077) | 70+ bp (n=5,357) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| bwa_adna | 8,379 (+12) | 10,577 (-193) | 1,695 (-473) | 661 (-2250) | 1,504 (-148) | 3,988 (-514) | 4,889 (-596) | 6,945 (-945) | 3,986 (-701) |
| const | 8,367 (+0) | 10,770 (+0) | 2,168 (+0) | 2,911 (+0) | 1,652 (+0) | 4,502 (+0) | 5,485 (+0) | 7,890 (+0) | 4,687 (+0) |
| d30_k1_f001 | 8,365 (-2) | 10,790 (+20) | 2,162 (-6) | 1,770 (-1141) | 1,630 (-22) | 4,454 (-48) | 5,384 (-101) | 7,492 (-398) | 4,127 (-560) |
| d30_k1_f01 | 8,365 (-2) | 10,789 (+19) | 2,170 (+2) | 2,067 (-844) | 1,640 (-12) | 4,474 (-28) | 5,422 (-63) | 7,621 (-269) | 4,234 (-453) |
| d30_k1_f03 | 8,364 (-3) | 10,790 (+20) | 2,180 (+12) | 2,537 (-374) | 1,645 (-7) | 4,495 (-7) | 5,463 (-22) | 7,778 (-112) | 4,490 (-197) |
| d30_k2_f001 | 8,364 (-3) | 10,776 (+6) | 2,032 (-136) | 861 (-2050) | 1,588 (-64) | 4,264 (-238) | 5,124 (-361) | 7,064 (-826) | 3,993 (-694) |
| d30_k2_f01 | 8,365 (-2) | 10,784 (+14) | 2,087 (-81) | 1,100 (-1811) | 1,597 (-55) | 4,318 (-184) | 5,212 (-273) | 7,185 (-705) | 4,024 (-663) |
| d30_k2_f03 | 8,365 (-2) | 10,795 (+25) | 2,151 (-17) | 1,886 (-1025) | 1,615 (-37) | 4,419 (-83) | 5,348 (-137) | 7,542 (-348) | 4,273 (-414) |
| d30_k3_f001 | 8,364 (-3) | 10,758 (-12) | 1,873 (-295) | 702 (-2209) | 1,573 (-79) | 4,116 (-386) | 5,035 (-450) | 6,986 (-904) | 3,987 (-700) |
| d30_k3_f01 | 8,365 (-2) | 10,771 (+1) | 1,982 (-186) | 808 (-2103) | 1,579 (-73) | 4,201 (-301) | 5,094 (-391) | 7,055 (-835) | 3,997 (-690) |
| d30_k3_f03 | 8,365 (-2) | 10,790 (+20) | 2,110 (-58) | 1,505 (-1406) | 1,596 (-56) | 4,344 (-158) | 5,263 (-222) | 7,398 (-492) | 4,169 (-518) |
| d30_k4_f001 | 8,364 (-3) | 10,733 (-37) | 1,801 (-367) | 676 (-2235) | 1,568 (-84) | 4,060 (-442) | 4,997 (-488) | 6,964 (-926) | 3,985 (-702) |
| d30_k4_f01 | 8,365 (-2) | 10,767 (-3) | 1,904 (-264) | 722 (-2189) | 1,571 (-81) | 4,136 (-366) | 5,052 (-433) | 7,008 (-882) | 3,991 (-696) |
| d30_k4_f03 | 8,365 (-2) | 10,783 (+13) | 2,072 (-96) | 1,295 (-1616) | 1,586 (-66) | 4,299 (-203) | 5,202 (-283) | 7,300 (-590) | 4,128 (-559) |
| d30_k5_f001 | 8,368 (+1) | 10,710 (-60) | 1,750 (-418) | 670 (-2241) | 1,560 (-92) | 4,025 (-477) | 4,969 (-516) | 6,960 (-930) | 3,984 (-703) |
| d30_k5_f01 | 8,364 (-3) | 10,760 (-10) | 1,857 (-311) | 689 (-2222) | 1,570 (-82) | 4,097 (-405) | 5,028 (-457) | 6,985 (-905) | 3,990 (-697) |
| d30_k5_f03 | 8,365 (-2) | 10,781 (+11) | 2,049 (-119) | 1,199 (-1712) | 1,582 (-70) | 4,269 (-233) | 5,176 (-309) | 7,250 (-640) | 4,117 (-570) |
| d30_k7_f001 | 8,366 (-1) | 10,681 (-89) | 1,728 (-440) | 668 (-2243) | 1,546 (-106) | 4,005 (-497) | 4,959 (-526) | 6,951 (-939) | 3,982 (-705) |
| d30_k7_f01 | 8,364 (-3) | 10,755 (-15) | 1,794 (-374) | 679 (-2232) | 1,568 (-84) | 4,046 (-456) | 5,008 (-477) | 6,979 (-911) | 3,991 (-696) |
| d30_k7_f03 | 8,365 (-2) | 10,775 (+5) | 2,021 (-147) | 1,080 (-1831) | 1,577 (-75) | 4,233 (-269) | 5,143 (-342) | 7,192 (-698) | 4,096 (-591) |
| d30_k1_f05 | 8,364 (-3) | 10,790 (+20) | 2,180 (+12) | 2,752 (-159) | 1,648 (-4) | 4,504 (+2) | 5,479 (-6) | 7,847 (-43) | 4,608 (-79) |
| d30_k1_f1 | 8,366 (-1) | 10,792 (+22) | 2,179 (+11) | 2,901 (-10) | 1,656 (+4) | 4,511 (+9) | 5,494 (+9) | 7,897 (+7) | 4,680 (-7) |
| d30_k1_f15 | 8,366 (-1) | 10,794 (+24) | 2,178 (+10) | 2,918 (+7) | 1,658 (+6) | 4,510 (+8) | 5,497 (+12) | 7,903 (+13) | 4,688 (+1) |
| d30_k2_f05 | 8,366 (-1) | 10,793 (+23) | 2,165 (-3) | 2,456 (-455) | 1,629 (-23) | 4,470 (-32) | 5,425 (-60) | 7,743 (-147) | 4,513 (-174) |
| d30_k2_f1 | 8,366 (-1) | 10,791 (+21) | 2,176 (+8) | 2,855 (-56) | 1,650 (-2) | 4,501 (-1) | 5,487 (+2) | 7,878 (-12) | 4,672 (-15) |
| d30_k2_f15 | 8,366 (-1) | 10,788 (+18) | 2,173 (+5) | 2,910 (-1) | 1,655 (+3) | 4,504 (+2) | 5,495 (+10) | 7,898 (+8) | 4,685 (-2) |
| d30_k3_f05 | 8,365 (-2) | 10,791 (+21) | 2,153 (-15) | 2,265 (-646) | 1,614 (-38) | 4,434 (-68) | 5,382 (-103) | 7,675 (-215) | 4,469 (-218) |
| d30_k3_f1 | 8,366 (-1) | 10,787 (+17) | 2,172 (+4) | 2,835 (-76) | 1,646 (-6) | 4,495 (-7) | 5,482 (-3) | 7,867 (-23) | 4,670 (-17) |
| d30_k3_f15 | 8,366 (-1) | 10,787 (+17) | 2,173 (+5) | 2,898 (-13) | 1,652 (+0) | 4,504 (+2) | 5,490 (+5) | 7,892 (+2) | 4,686 (-1) |
| d30_k05_f03 | 8,364 (-3) | 10,790 (+20) | 2,181 (+13) | 2,838 (-73) | 1,653 (+1) | 4,510 (+8) | 5,490 (+5) | 7,884 (-6) | 4,636 (-51) |
| d30_k05_f01 | 8,364 (-3) | 10,791 (+21) | 2,180 (+12) | 2,737 (-174) | 1,651 (-1) | 4,506 (+4) | 5,487 (+2) | 7,853 (-37) | 4,575 (-112) |
| d20_k1_f1 | 8,366 (-1) | 10,795 (+25) | 2,177 (+9) | 2,855 (-56) | 1,650 (-2) | 4,504 (+2) | 5,484 (-1) | 7,880 (-10) | 4,675 (-12) |
| d20_k2_f1 | 8,366 (-1) | 10,790 (+20) | 2,171 (+3) | 2,813 (-98) | 1,640 (-12) | 4,489 (-13) | 5,479 (-6) | 7,866 (-24) | 4,666 (-21) |
| d40_k1_f1 | 8,366 (-1) | 10,792 (+22) | 2,181 (+13) | 2,918 (+7) | 1,659 (+7) | 4,514 (+12) | 5,497 (+12) | 7,901 (+11) | 4,686 (-1) |
| d40_k2_f1 | 8,366 (-1) | 10,791 (+21) | 2,176 (+8) | 2,883 (-28) | 1,654 (+2) | 4,507 (+5) | 5,493 (+8) | 7,888 (-2) | 4,674 (-13) |
| d50_k1_f1 | 8,367 (+0) | 10,790 (+20) | 2,181 (+13) | 2,932 (+21) | 1,660 (+8) | 4,516 (+14) | 5,501 (+16) | 7,906 (+16) | 4,687 (+0) |
| d50_k2_f1 | 8,366 (-1) | 10,792 (+22) | 2,177 (+9) | 2,902 (-9) | 1,657 (+5) | 4,509 (+7) | 5,496 (+11) | 7,897 (+7) | 4,678 (-9) |
| d30_k1_f07 | 8,364 (-3) | 10,791 (+21) | 2,179 (+11) | 2,845 (-66) | 1,653 (+1) | 4,507 (+5) | 5,485 (+0) | 7,879 (-11) | 4,655 (-32) |
| d30_k15_f1 | 8,366 (-1) | 10,793 (+23) | 2,177 (+9) | 2,874 (-37) | 1,652 (+0) | 4,505 (+3) | 5,489 (+4) | 7,887 (-3) | 4,677 (-10) |
| d40_k15_f1 | 8,366 (-1) | 10,793 (+23) | 2,179 (+11) | 2,901 (-10) | 1,657 (+5) | 4,512 (+10) | 5,495 (+10) | 7,897 (+7) | 4,678 (-9) |

Decoys mapped at MAPQ ≥ 25 by damage-level set.

| label | none | dhigh | extreme | ssextreme |
|---|---:|---:|---:|---:|
| bwa_adna | 98 | 101 | 89 | 100 |
| const | 399 | 427 | 438 | 436 |
| d30_k1_f001 | 153 | 146 | 144 | 153 |
| d30_k1_f01 | 158 | 154 | 149 | 161 |
| d30_k1_f03 | 168 | 165 | 161 | 165 |
| d30_k2_f001 | 111 | 106 | 116 | 107 |
| d30_k2_f01 | 108 | 114 | 125 | 114 |
| d30_k2_f03 | 123 | 128 | 136 | 140 |
| d30_k3_f001 | 98 | 93 | 97 | 95 |
| d30_k3_f01 | 97 | 100 | 118 | 103 |
| d30_k3_f03 | 112 | 116 | 121 | 116 |
| d30_k4_f001 | 96 | 89 | 92 | 90 |
| d30_k4_f01 | 94 | 97 | 107 | 102 |
| d30_k4_f03 | 106 | 111 | 122 | 114 |
| d30_k5_f001 | 93 | 92 | 97 | 91 |
| d30_k5_f01 | 87 | 93 | 100 | 95 |
| d30_k5_f03 | 104 | 105 | 119 | 112 |
| d30_k7_f001 | 79 | 86 | 78 | 82 |
| d30_k7_f01 | 87 | 93 | 96 | 95 |
| d30_k7_f03 | 98 | 103 | 119 | 106 |
| d30_k1_f05 | 178 | 179 | 181 | 186 |
| d30_k1_f1 | 230 | 222 | 229 | 232 |
| d30_k1_f15 | 282 | 274 | 273 | 277 |
| d30_k2_f05 | 146 | 143 | 143 | 160 |
| d30_k2_f1 | 181 | 189 | 181 | 205 |
| d30_k2_f15 | 258 | 246 | 248 | 258 |
| d30_k3_f05 | 130 | 134 | 135 | 153 |
| d30_k3_f1 | 173 | 175 | 173 | 199 |
| d30_k3_f15 | 238 | 231 | 242 | 249 |
| d30_k05_f03 | 235 | 226 | 231 | 187 |
| d30_k05_f01 | 221 | 216 | 223 | 168 |
| d20_k1_f1 | 181 | 185 | 186 | 205 |
| d20_k2_f1 | 175 | 165 | 167 | 196 |
| d40_k1_f1 | 273 | 254 | 255 | 250 |
| d40_k2_f1 | 198 | 198 | 201 | 226 |
| d50_k1_f1 | 287 | 284 | 281 | 281 |
| d50_k2_f1 | 219 | 216 | 219 | 239 |
| d30_k1_f07 | 190 | 192 | 187 | 202 |
| d30_k15_f1 | 198 | 194 | 185 | 216 |
| d40_k15_f1 | 223 | 216 | 222 | 232 |

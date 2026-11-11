# Seed search: piece layout sweep (Step 2, 2026-11-10)

The seed search (`--search auto`, DESIGN §4, STATUS §6.7) cuts the search string into exact RY pieces.
With the default layout (stratum `e` of the RY budget `k_RY` uses `e + 1` pieces) it is **exact**: it
finds every RY alignment within `k_RY` and writes the same records as the backtracking search (except with
`--max-verify`, whose sampling depends on hit order, and where its `-m` cap is reached, STATUS §6.7). This
page measures the other layouts, which trade hits for speed (all **off by default**; the shipped
default stays the exact layout until the user decides; `--bwa-compat` backtracks under `--search auto`
and ignores these options unless `--search scheme` is given, STATUS §6.7):

| option | pieces of stratum `e` (read length `len`) | lossless? |
|---|---|---|
| (default) | `e + 1` | yes |
| `--seed-extra X` | `e + 1 + X` (shorter pieces) | yes |
| `--seed-min-len L` | `min(e + 1, len / L)`: no piece shorter than `L` RY bases | no: a read shorter than `(e + 1) L` gets fewer than `e + 1` pieces and loses the alignments with an RY difference in every piece |
| `--seed-fixed L` | `max(1, len / L)` whatever `e` | no where `len / L < e + 1`; more pieces than needed elsewhere |

There is no "seeds only" variant without the budgeted extension: a piece is always extended to the
whole read with the remaining budget (an unextended RY seed of 12-32 bases has thousands of loci on
chr1 that all go to DNA verification). With one piece (`len < 2L`) the read must match in RY without
any difference: damage is still free, but a transversion, N or indel loses the read.

**Harness.** `work/s2/run_sweep.sh`: `bench/run_steps.sh` with one label per setting into
`work/s2/sweep` (one binary, sha 66bd79f18e64; chr1 15k molecules x 4 damage levels at `-t 6`; the 10
rCRS sets and chr21 20k at `-t 4`; one run per setting, so differences of about ±5% in the small
rCRS/chr21 CPU totals are noise), tabulated by `bench/seeds.py work/s2/sweep --ref exact`. Lost /
moved: endogenous reads bwa (`aln -n 0.01 -o 2 -l 16500`) places correctly that the setting leaves
unmapped / places elsewhere (MAPQ > 0 on one side). Decoys: chr1 bacterial + random reads; chr21
bacterial + random; rCRS bacterial. `BT` = `--search backtrack` (= S1), `exact` = the default (= S2).

## Summary

| setting | chr1 CPU s (bwa 244) | vs exact | chr1 correct (bwa 21,312) | chr1 lost / moved | chr1 decoys q25 (bwa 388) | chr21 CPU s (bwa 8.3) | chr21 correct (bwa 12,382) | chr21 lost | rCRS damaged correct (lost) | rCRS bact. q25 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BT `--search backtrack` | 260.8 | +4% | 24,213 | 0 / 2 | 1700 | 9.1 | 12,441 | 12 | 387,122 (10) | 167 |
| **exact** `-` | 251.1 | +0% | 24,213 | 0 / 2 | 1700 | 7.9 | 12,441 | 12 | 387,122 (10) | 167 |
| X1 `--seed-extra 1` | 265.8 | +6% | 24,213 | 0 / 2 | 1700 | 9.2 | 12,441 | 12 | 387,122 (10) | 167 |
| X2 `--seed-extra 2` | 271.8 | +8% | 24,213 | 0 / 2 | 1700 | 9.8 | 12,441 | 12 | 387,122 (10) | 167 |
| M12 `--seed-min-len 12` | 226.2 | -10% | 24,212 | 0 / 3 | 1596 | 7.7 | 12,438 | 15 | 387,111 (19) | 35 |
| **M16** `--seed-min-len 16` | 171.9 | -32% | 24,201 | 5 / 9 | 882 | 5.8 | 12,368 | 75 | 386,958 (138) | 11 |
| M20 `--seed-min-len 20` | 141.1 | -44% | 24,185 | 17 / 9 | 477 | 4.8 | 12,221 | 211 | 386,629 (344) | 11 |
| M24 `--seed-min-len 24` | 116.4 | -54% | 24,160 | 36 / 10 | 472 | 3.8 | 11,998 | 431 | 386,269 (595) | 11 |
| M28 `--seed-min-len 28` | 99.6 | -60% | 24,141 | 49 / 10 | 472 | 3.1 | 11,784 | 639 | 385,820 (902) | 11 |
| M32 `--seed-min-len 32` | 95.6 | -62% | 24,108 | 71 / 13 | 472 | 3.0 | 11,615 | 805 | 385,416 (1140) | 11 |
| F12 `--seed-fixed 12` | 225.8 | -10% | 24,212 | 0 / 3 | 1596 | 7.7 | 12,438 | 15 | 387,111 (19) | 35 |
| F16 `--seed-fixed 16` | 176.3 | -30% | 24,201 | 5 / 9 | 882 | 5.8 | 12,368 | 75 | 386,958 (138) | 11 |
| F20 `--seed-fixed 20` | 145.0 | -42% | 24,185 | 17 / 9 | 477 | 4.6 | 12,221 | 211 | 386,629 (344) | 11 |
| F24 `--seed-fixed 24` | 114.6 | -54% | 24,160 | 36 / 10 | 472 | 3.8 | 11,998 | 431 | 386,269 (595) | 11 |
| F28 `--seed-fixed 28` | 100.0 | -60% | 24,141 | 49 / 10 | 472 | 3.1 | 11,784 | 639 | 385,820 (902) | 11 |
| F32 `--seed-fixed 32` | 96.0 | -62% | 24,108 | 71 / 13 | 472 | 3.0 | 11,615 | 805 | 385,416 (1140) | 11 |

## Findings

* **Extra pieces never pay.** `--seed-extra 1/2` find exactly the same candidates and cost 6-8% more CPU
  on chr1, 16-24% on chr21 and 22-36% on rCRS: shorter pieces have larger intervals and more searches
  to extend; the D-array bounds already prune the `e + 1` layout well at `k_RY` <= 3.
* **`--seed-fixed L` = `--seed-min-len L` in accuracy** at every `L` (identical counts), but is slower
  where it uses more than `e + 1` pieces (rCRS +12-22% at L 12-16). `--seed-min-len` dominates it.
* **The loss is where the layout says it is.** With `--seed-min-len L` only reads shorter than
  `(e + 1) L` can lose hits: at L 16 the losses sit below 40 bp (chr1: 9 reads < 30 bp, 3 at 30-39; no
  change from 40 bp up); each step of `L` moves the lossy band up by one length bin (per-bin tables
  below). A lost read is one whose RY differences (transversions, Ns, gap bases; damage never counts)
  hit every piece.
* **Speed and specificity come together.** Fewer pieces mean fewer candidates (chr1: 65.0 M verified
  → 47.5 M at L 16, 40.1 M at L 20) and far fewer decoys: random RY matches spread their differences,
  so a long exact piece rejects them. chr1 decoys at MAPQ >= 25 fall from 1,700 to 882 (L 16) and 477
  (L 20; bwa 388); chr21 from 124 to 17 (L 16); rCRS bacterial from 167 to 11.
* **chr21 loses more than chr1.** Its simulation carries more sequencing errors and indels, so more
  reads need 2 RY differences in a short read: at L 16 chr21 loses 73 correct reads (0.6%; 75 bwa-correct
  reads lost), chr1 12 (0.05%), rCRS 164 (0.04%), the perfect sets none.
* **rCRS speed hardly moves** (-3 to -14%): on a 16.6 kb reference the search is already cheap and
  verification of the true locus dominates.

## Recommendation

Keep the **exact layout as the default** (S2; identical to the backtracking search; the user decides
on lossy defaults). If speed matters more than the last 0.05-0.6% of reads with RY differences in short
reads, **`--seed-min-len 16`** is the setting to offer:

* chr1: CPU 251 → 172 s (-32%, **0.70x bwa**), 24,201 correct (-12; still +2,889 over bwa), 5 bwa-correct
  reads lost and 7 more moved (to MAPQ-0-or-low repeat copies: wrong at MAPQ >= 25 rises from 0 to 1),
  decoys at MAPQ >= 25 1,700 → 882;
* chr21: CPU 7.9 → 5.8 s (0.70x bwa), -73 correct (75 bwa-correct reads lost, mostly < 40 bp with
  sequencing errors), decoys at MAPQ >= 25 124 → 17;
* rCRS damaged: -164 of 387,122 correct (138 bwa-correct lost), bacterial reads at MAPQ >= 25 167 → 11;
  perfect sets unchanged.

`--seed-min-len 12` is nearly lossless (chr1 -1, chr21 -3, rCRS -11) for -10% CPU on chr1 and few
fewer decoys. `L >= 20` costs hundreds of reads on chr21 and rCRS (30-49 bp reads with one
transversion or indel) for another 10-30% on chr1; at L 24 and above chr1 speed flattens (verification
of true repeat hits dominates) while the losses keep growing. For a divergent reference (more
transversions per read, STATUS §6.6) keep the exact layout.

The remaining cost on chr1 is verification (88% of thread time at the default; `compute_md_nm` and
`RyIndex::sa` lead the profile, STATUS §6.7): Step 3.

**After Step 3 (2026-11-11, `work/s3/sweep`, STATUS §6.8).** Verification is 2.5x cheaper, so the seed
layout matters more relative to the total: chr1 CPU exact 96.3 s (0.39x bwa) / L 16 62.2 s (0.25x) / L 20
50.8 s / L 24 41.8 s, with the same losses as above (-12 / -28 / -53). Combined with `-n 0.02` (the
`--fast` mode): `--fast` alone 61.5 s (0 reads lost on chr1), `--fast --seed-min-len 16` 46.6 s (0.19x bwa,
-12) and `--fast --seed-min-len 20` 40.3 s (0.16x, -28, decoys at MAPQ >= 25 390 against bwa's 388).

## Full tables

`bench/seeds.py work/s2/sweep --ref exact` (verified k = candidate positions verified, thousands;
"decoys mapped (q25)" = all mapped / at MAPQ >= 25). Per length bin: endogenous correct (Δ against
exact) / bwa-correct reads lost + moved / decoys mapped at MAPQ >= 25; n = endogenous records and
decoy reads in the bin (effective length: merged read = molecule; mate = min(read, molecule)).

### chr1

| label | options | CPU s | vs bwa | vs exact | verified k | endogenous correct | vs exact | bwa-correct lost | moved | wrong q25 | decoys mapped (q25) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| exact | `-` | 251.1 | 1.03x | +0% | 65,020 | 24,213 | +0 | 0 | 2 | 0 | 3535 (1700) |
| X1 | `--seed-extra 1` | 265.8 | 1.09x | +6% | 65,020 | 24,213 | +0 | 0 | 2 | 0 | 3535 (1700) |
| X2 | `--seed-extra 2` | 271.8 | 1.11x | +8% | 65,020 | 24,213 | +0 | 0 | 2 | 0 | 3535 (1700) |
| M12 | `--seed-min-len 12` | 226.2 | 0.93x | -10% | 58,542 | 24,212 | -1 | 0 | 3 | 0 | 3197 (1596) |
| M16 | `--seed-min-len 16` | 171.9 | 0.70x | -32% | 47,543 | 24,201 | -12 | 5 | 9 | 1 | 1604 (882) |
| M20 | `--seed-min-len 20` | 141.1 | 0.58x | -44% | 40,146 | 24,185 | -28 | 17 | 9 | 1 | 1100 (477) |
| M24 | `--seed-min-len 24` | 116.4 | 0.48x | -54% | 32,032 | 24,160 | -53 | 36 | 10 | 1 | 1095 (472) |
| M28 | `--seed-min-len 28` | 99.6 | 0.41x | -60% | 27,846 | 24,141 | -72 | 49 | 10 | 1 | 1095 (472) |
| M32 | `--seed-min-len 32` | 95.6 | 0.39x | -62% | 26,386 | 24,108 | -105 | 71 | 13 | 5 | 1095 (472) |
| F12 | `--seed-fixed 12` | 225.8 | 0.92x | -10% | 58,542 | 24,212 | -1 | 0 | 3 | 0 | 3197 (1596) |
| F16 | `--seed-fixed 16` | 176.3 | 0.72x | -30% | 47,543 | 24,201 | -12 | 5 | 9 | 1 | 1604 (882) |
| F20 | `--seed-fixed 20` | 145.0 | 0.59x | -42% | 40,146 | 24,185 | -28 | 17 | 9 | 1 | 1100 (477) |
| F24 | `--seed-fixed 24` | 114.6 | 0.47x | -54% | 32,032 | 24,160 | -53 | 36 | 10 | 1 | 1095 (472) |
| F28 | `--seed-fixed 28` | 100.0 | 0.41x | -60% | 27,846 | 24,141 | -72 | 49 | 10 | 1 | 1095 (472) |
| F32 | `--seed-fixed 32` | 96.0 | 0.39x | -62% | 26,386 | 24,108 | -105 | 71 | 13 | 5 | 1095 (472) |
| BT | `--search backtrack` | 260.8 | 1.07x | +4% | 65,020 | 24,213 | +0 | 0 | 2 | 0 | 3535 (1700) |

By effective read length: endogenous correct (Δ exact) / bwa-correct lost+moved / decoys mapped at MAPQ >= 25.

| label | <30 (n=2,082, decoys 2,585) | 30-39 (n=5,437, decoys 6,405) | 40-49 (n=6,435, decoys 7,587) | 50-69 (n=9,077, decoys 10,811) | 70+ (n=5,357, decoys 6,361) |
|---|---:|---:|---:|---:|---:|
| exact | 1,650 (+0) / 0 / 638 | 4,504 (+0) / 2 / 1055 | 5,484 (+0) / 0 / 7 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| X1 | 1,650 (+0) / 0 / 638 | 4,504 (+0) / 2 / 1055 | 5,484 (+0) / 0 / 7 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| X2 | 1,650 (+0) / 0 / 638 | 4,504 (+0) / 2 / 1055 | 5,484 (+0) / 0 / 7 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| M12 | 1,649 (-1) / 1 / 725 | 4,504 (+0) / 2 / 864 | 5,484 (+0) / 0 / 7 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| M16 | 1,641 (-9) / 9 / 448 | 4,501 (-3) / 5 / 429 | 5,484 (+0) / 0 / 5 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| M20 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,484 (+0) / 0 / 5 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| M24 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,459 (-25) / 20 / 0 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| M28 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,459 (-25) / 20 / 0 | 7,871 (-19) / 13 / 0 | 4,685 (+0) / 0 / 0 |
| M32 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,459 (-25) / 20 / 0 | 7,839 (-51) / 37 / 0 | 4,684 (-1) / 1 / 0 |
| F12 | 1,649 (-1) / 1 / 725 | 4,504 (+0) / 2 / 864 | 5,484 (+0) / 0 / 7 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| F16 | 1,641 (-9) / 9 / 448 | 4,501 (-3) / 5 / 429 | 5,484 (+0) / 0 / 5 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| F20 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,484 (+0) / 0 / 5 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| F24 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,459 (-25) / 20 / 0 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |
| F28 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,459 (-25) / 20 / 0 | 7,871 (-19) / 13 / 0 | 4,685 (+0) / 0 / 0 |
| F32 | 1,641 (-9) / 9 / 448 | 4,485 (-19) / 17 / 24 | 5,459 (-25) / 20 / 0 | 7,839 (-51) / 37 / 0 | 4,684 (-1) / 1 / 0 |
| BT | 1,650 (+0) / 0 / 638 | 4,504 (+0) / 2 / 1055 | 5,484 (+0) / 0 / 7 | 7,890 (+0) / 0 / 0 | 4,685 (+0) / 0 / 0 |

### chr21

| label | options | CPU s | vs bwa | vs exact | verified k | endogenous correct | vs exact | bwa-correct lost | moved | wrong q25 | decoys mapped (q25) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| exact | `-` | 7.9 | 0.95x | +0% | 3,816 | 12,441 | +0 | 12 | 11 | 5 | 169 (124) |
| X1 | `--seed-extra 1` | 9.2 | 1.11x | +16% | 3,816 | 12,441 | +0 | 12 | 11 | 5 | 169 (124) |
| X2 | `--seed-extra 2` | 9.8 | 1.18x | +24% | 3,816 | 12,441 | +0 | 12 | 11 | 5 | 169 (124) |
| M12 | `--seed-min-len 12` | 7.7 | 0.92x | -3% | 3,766 | 12,438 | -3 | 15 | 11 | 5 | 150 (112) |
| M16 | `--seed-min-len 16` | 5.8 | 0.70x | -27% | 3,009 | 12,368 | -73 | 75 | 15 | 12 | 19 (17) |
| M20 | `--seed-min-len 20` | 4.8 | 0.58x | -39% | 2,351 | 12,221 | -220 | 211 | 20 | 18 | 13 (11) |
| M24 | `--seed-min-len 24` | 3.8 | 0.45x | -53% | 1,929 | 11,998 | -443 | 431 | 21 | 23 | 13 (11) |
| M28 | `--seed-min-len 28` | 3.1 | 0.37x | -61% | 1,682 | 11,784 | -657 | 639 | 27 | 32 | 13 (11) |
| M32 | `--seed-min-len 32` | 3.0 | 0.35x | -63% | 1,550 | 11,615 | -826 | 805 | 30 | 35 | 13 (11) |
| F12 | `--seed-fixed 12` | 7.7 | 0.92x | -3% | 3,766 | 12,438 | -3 | 15 | 11 | 5 | 150 (112) |
| F16 | `--seed-fixed 16` | 5.8 | 0.70x | -26% | 3,009 | 12,368 | -73 | 75 | 15 | 12 | 19 (17) |
| F20 | `--seed-fixed 20` | 4.6 | 0.55x | -42% | 2,351 | 12,221 | -220 | 211 | 20 | 18 | 13 (11) |
| F24 | `--seed-fixed 24` | 3.8 | 0.46x | -52% | 1,929 | 11,998 | -443 | 431 | 21 | 23 | 13 (11) |
| F28 | `--seed-fixed 28` | 3.1 | 0.37x | -61% | 1,682 | 11,784 | -657 | 639 | 27 | 32 | 13 (11) |
| F32 | `--seed-fixed 32` | 3.0 | 0.36x | -62% | 1,550 | 11,615 | -826 | 805 | 30 | 35 | 13 (11) |
| BT | `--search backtrack` | 9.1 | 1.09x | +14% | 3,816 | 12,441 | +0 | 12 | 11 | 5 | 169 (124) |

By effective read length: endogenous correct (Δ exact) / bwa-correct lost+moved / decoys mapped at MAPQ >= 25.

| label | <30 (n=1,043, decoys 445) | 30-39 (n=3,242, decoys 1,316) | 40-49 (n=3,477, decoys 1,448) | 50-69 (n=4,142, decoys 1,837) | 70+ (n=2,137, decoys 913) |
|---|---:|---:|---:|---:|---:|
| exact | 860 (+0) / 4 / 92 | 2,788 (+0) / 3 / 32 | 3,083 (+0) / 5 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |
| X1 | 860 (+0) / 4 / 92 | 2,788 (+0) / 3 / 32 | 3,083 (+0) / 5 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |
| X2 | 860 (+0) / 4 / 92 | 2,788 (+0) / 3 / 32 | 3,083 (+0) / 5 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |
| M12 | 860 (+0) / 4 / 92 | 2,785 (-3) / 6 / 20 | 3,083 (+0) / 5 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |
| M16 | 826 (-34) / 33 / 10 | 2,757 (-31) / 34 / 7 | 3,075 (-8) / 12 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |
| M20 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 3,074 (-9) / 13 / 0 | 3,739 (-10) / 18 / 0 | 1,961 (+0) / 2 / 0 |
| M24 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 2,857 (-226) / 228 / 0 | 3,733 (-16) / 24 / 0 | 1,961 (+0) / 2 / 0 |
| M28 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 2,792 (-291) / 294 / 0 | 3,589 (-160) / 167 / 0 | 1,956 (-5) / 7 / 0 |
| M32 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 2,792 (-291) / 294 / 0 | 3,422 (-327) / 334 / 0 | 1,954 (-7) / 9 / 0 |
| F12 | 860 (+0) / 4 / 92 | 2,785 (-3) / 6 / 20 | 3,083 (+0) / 5 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |
| F16 | 826 (-34) / 33 / 10 | 2,757 (-31) / 34 / 7 | 3,075 (-8) / 12 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |
| F20 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 3,074 (-9) / 13 / 0 | 3,739 (-10) / 18 / 0 | 1,961 (+0) / 2 / 0 |
| F24 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 2,857 (-226) / 228 / 0 | 3,733 (-16) / 24 / 0 | 1,961 (+0) / 2 / 0 |
| F28 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 2,792 (-291) / 294 / 0 | 3,589 (-160) / 167 / 0 | 1,956 (-5) / 7 / 0 |
| F32 | 826 (-34) / 33 / 10 | 2,621 (-167) / 165 / 1 | 2,792 (-291) / 294 / 0 | 3,422 (-327) / 334 / 0 | 1,954 (-7) / 9 / 0 |
| BT | 860 (+0) / 4 / 92 | 2,788 (+0) / 3 / 32 | 3,083 (+0) / 5 / 0 | 3,749 (+0) / 9 / 0 | 1,961 (+0) / 2 / 0 |

### rCRS damaged

| label | options | CPU s | vs bwa | vs exact | verified k | endogenous correct | vs exact | bwa-correct lost | moved | wrong q25 | decoys mapped (q25) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| exact | `-` | 12.3 | 0.38x | +0% | 397 | 387,122 | +0 | 10 | 0 | 0 | 168 (167) |
| X1 | `--seed-extra 1` | 15.2 | 0.47x | +24% | 397 | 387,122 | +0 | 10 | 0 | 0 | 168 (167) |
| X2 | `--seed-extra 2` | 16.7 | 0.51x | +36% | 397 | 387,122 | +0 | 10 | 0 | 0 | 168 (167) |
| M12 | `--seed-min-len 12` | 11.9 | 0.36x | -3% | 393 | 387,111 | -11 | 19 | 0 | 0 | 35 (35) |
| M16 | `--seed-min-len 16` | 11.3 | 0.35x | -7% | 391 | 386,958 | -164 | 138 | 0 | 0 | 11 (11) |
| M20 | `--seed-min-len 20` | 12.3 | 0.38x | +0% | 391 | 386,629 | -493 | 344 | 0 | 0 | 11 (11) |
| M24 | `--seed-min-len 24` | 11.1 | 0.34x | -10% | 390 | 386,269 | -853 | 595 | 0 | 0 | 11 (11) |
| M28 | `--seed-min-len 28` | 10.6 | 0.33x | -14% | 390 | 385,820 | -1302 | 902 | 0 | 0 | 11 (11) |
| M32 | `--seed-min-len 32` | 11.5 | 0.35x | -6% | 389 | 385,416 | -1706 | 1140 | 0 | 0 | 11 (11) |
| F12 | `--seed-fixed 12` | 14.9 | 0.46x | +22% | 393 | 387,111 | -11 | 19 | 0 | 0 | 35 (35) |
| F16 | `--seed-fixed 16` | 13.8 | 0.42x | +12% | 391 | 386,958 | -164 | 138 | 0 | 0 | 11 (11) |
| F20 | `--seed-fixed 20` | 11.9 | 0.36x | -3% | 391 | 386,629 | -493 | 344 | 0 | 0 | 11 (11) |
| F24 | `--seed-fixed 24` | 11.8 | 0.36x | -4% | 390 | 386,269 | -853 | 595 | 0 | 0 | 11 (11) |
| F28 | `--seed-fixed 28` | 11.2 | 0.34x | -8% | 390 | 385,820 | -1302 | 902 | 0 | 0 | 11 (11) |
| F32 | `--seed-fixed 32` | 10.5 | 0.32x | -14% | 389 | 385,416 | -1706 | 1140 | 0 | 0 | 11 (11) |
| BT | `--search backtrack` | 16.4 | 0.50x | +34% | 396 | 387,122 | +0 | 10 | 0 | 0 | 168 (167) |

By effective read length: endogenous correct (Δ exact) / bwa-correct lost+moved / decoys mapped at MAPQ >= 25.

| label | <30 (n=33,758, decoys 10,572) | 30-39 (n=74,718, decoys 22,531) | 40-49 (n=86,098, decoys 25,455) | 50-69 (n=125,395, decoys 37,467) | 70+ (n=95,996, decoys 28,728) |
|---|---:|---:|---:|---:|---:|
| exact | 32,161 (+0) / 0 / 162 | 70,758 (+0) / 0 / 5 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |
| X1 | 32,161 (+0) / 0 / 162 | 70,758 (+0) / 0 / 5 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |
| X2 | 32,161 (+0) / 0 / 162 | 70,758 (+0) / 0 / 5 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |
| M12 | 32,150 (-11) / 9 / 30 | 70,758 (+0) / 0 / 5 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |
| M16 | 32,057 (-104) / 82 / 11 | 70,698 (-60) / 46 / 0 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |
| M20 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,610 (-1) / 1 / 0 | 115,741 (-3) / 3 / 0 | 87,848 (+0) / 8 / 0 |
| M24 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,251 (-360) / 252 / 0 | 115,740 (-4) / 3 / 0 | 87,848 (+0) / 8 / 0 |
| M28 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,126 (-485) / 335 / 0 | 115,418 (-326) / 226 / 0 | 87,846 (-2) / 9 / 0 |
| M32 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,126 (-485) / 335 / 0 | 115,022 (-722) / 464 / 0 | 87,838 (-10) / 9 / 0 |
| F12 | 32,150 (-11) / 9 / 30 | 70,758 (+0) / 0 / 5 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |
| F16 | 32,057 (-104) / 82 / 11 | 70,698 (-60) / 46 / 0 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |
| F20 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,610 (-1) / 1 / 0 | 115,741 (-3) / 3 / 0 | 87,848 (+0) / 8 / 0 |
| F24 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,251 (-360) / 252 / 0 | 115,740 (-4) / 3 / 0 | 87,848 (+0) / 8 / 0 |
| F28 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,126 (-485) / 335 / 0 | 115,418 (-326) / 226 / 0 | 87,846 (-2) / 9 / 0 |
| F32 | 32,057 (-104) / 82 / 11 | 70,373 (-385) / 250 / 0 | 80,126 (-485) / 335 / 0 | 115,022 (-722) / 464 / 0 | 87,838 (-10) / 9 / 0 |
| BT | 32,161 (+0) / 0 / 162 | 70,758 (+0) / 0 / 5 | 80,611 (+0) / 0 / 0 | 115,744 (+0) / 2 / 0 | 87,848 (+0) / 8 / 0 |

### rCRS perfect

| label | options | CPU s | vs bwa | vs exact | verified k | endogenous correct | vs exact | bwa-correct lost | moved | wrong q25 | decoys mapped (q25) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| exact | `-` | 3.1 | 0.39x | +0% | 122 | 119,654 | +0 | 0 | 0 | 0 | 35 (35) |
| X1 | `--seed-extra 1` | 3.8 | 0.48x | +22% | 122 | 119,654 | +0 | 0 | 0 | 0 | 35 (35) |
| X2 | `--seed-extra 2` | 4.2 | 0.53x | +35% | 122 | 119,654 | +0 | 0 | 0 | 0 | 35 (35) |
| M12 | `--seed-min-len 12` | 3.1 | 0.40x | +1% | 121 | 119,654 | +0 | 0 | 0 | 0 | 3 (3) |
| M16 | `--seed-min-len 16` | 3.2 | 0.40x | +2% | 120 | 119,654 | +0 | 0 | 0 | 0 | 0 (0) |
| M20 | `--seed-min-len 20` | 3.2 | 0.40x | +2% | 120 | 119,654 | +0 | 0 | 0 | 0 | 0 (0) |
| M24 | `--seed-min-len 24` | 3.1 | 0.39x | -1% | 120 | 119,653 | -1 | 0 | 0 | 0 | 0 (0) |
| M28 | `--seed-min-len 28` | 3.0 | 0.39x | -2% | 120 | 119,653 | -1 | 0 | 0 | 0 | 0 (0) |
| M32 | `--seed-min-len 32` | 2.8 | 0.35x | -11% | 120 | 119,653 | -1 | 0 | 0 | 0 | 0 (0) |
| F12 | `--seed-fixed 12` | 3.7 | 0.47x | +19% | 121 | 119,654 | +0 | 0 | 0 | 0 | 3 (3) |
| F16 | `--seed-fixed 16` | 3.5 | 0.45x | +13% | 120 | 119,654 | +0 | 0 | 0 | 0 | 0 (0) |
| F20 | `--seed-fixed 20` | 3.2 | 0.40x | +3% | 120 | 119,654 | +0 | 0 | 0 | 0 | 0 (0) |
| F24 | `--seed-fixed 24` | 3.2 | 0.41x | +3% | 120 | 119,653 | -1 | 0 | 0 | 0 | 0 (0) |
| F28 | `--seed-fixed 28` | 2.9 | 0.37x | -6% | 120 | 119,653 | -1 | 0 | 0 | 0 | 0 (0) |
| F32 | `--seed-fixed 32` | 3.0 | 0.38x | -5% | 120 | 119,653 | -1 | 0 | 0 | 0 | 0 (0) |
| BT | `--search backtrack` | 4.3 | 0.55x | +39% | 122 | 119,654 | +0 | 0 | 0 | 0 | 35 (35) |

By effective read length: endogenous correct (Δ exact) / bwa-correct lost+moved / decoys mapped at MAPQ >= 25.

| label | <30 (n=9,882, decoys 2,700) | 30-39 (n=23,730, decoys 6,732) | 40-49 (n=27,084, decoys 8,400) | 50-69 (n=37,602, decoys 11,532) | 70+ (n=21,702, decoys 6,636) |
|---|---:|---:|---:|---:|---:|
| exact | 9,875 (+0) / 0 / 35 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| X1 | 9,875 (+0) / 0 / 35 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| X2 | 9,875 (+0) / 0 / 35 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| M12 | 9,875 (+0) / 0 / 3 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| M16 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| M20 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| M24 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,041 (-1) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| M28 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,041 (-1) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| M32 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,041 (-1) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| F12 | 9,875 (+0) / 0 / 3 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| F16 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| F20 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| F24 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,041 (-1) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| F28 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,041 (-1) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| F32 | 9,875 (+0) / 0 / 0 | 23,662 (+0) / 0 / 0 | 27,041 (-1) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |
| BT | 9,875 (+0) / 0 / 35 | 23,662 (+0) / 0 / 0 | 27,042 (+0) / 0 / 0 | 37,475 (+0) / 0 / 0 | 21,600 (+0) / 0 / 0 |

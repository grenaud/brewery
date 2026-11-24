// Alignment parameters of `brewery aln`.
//
// The first block mirrors bwa 0.7.17's gap_opt_t (bwa aln option letters and
// defaults; see bwtaln.c gap_init_opt). bwa's samse/sampe options that matter
// for single-step output follow, then BreWeRY-specific parameters.
//
// Note for aDNA: these are bwa's generic defaults (-n 0.04, -l 32). Ancient-DNA
// pipelines normally run `-n 0.01 -o 2 -l 16500` (seeding disabled), and BreWeRY
// must find every hit bwa finds with those settings.
#pragma once

#include <cstdint>
#include <limits>

namespace brewery {

/// The search's text mode (ry_search.hpp): once an SA interval is a single row, continue on the
/// 2-bit reference and count the transitions that count against the budget. It only prunes
/// what cannot be accepted, so it never changes a result. Auto: on with --bwa-compat, where
/// every transition counts but is invisible in RY (damaged reads are then pruned as bwa's DNA
/// search prunes them), and in the default scoring only with a dense SA (index interval <= 4,
/// e.g. mtDNA), because elsewhere the extra SA lookups cost more than they save.
enum class TextMode { Auto, On, Off };

/// The RY search engine: the backtracking port of bwa's bwt_match_gap (ry_search.hpp) or the seed
/// search over exact RY pieces (scheme_search.hpp), which enumerates the same RY candidates. Auto:
/// the seed search wherever it applies (GAPE mode, no active seed -l), except with --hi-rows and
/// with --bwa-compat (text mode counting transitions), whose DNA pruning only backtracking has.
/// Scheme: the seed search wherever it applies, also there (without the row filter or text mode).
enum class SearchMode { Auto, Backtrack, Scheme };

/// Option presets of `brewery aln` (docs/STEPS.md, Step 3 (e)/(f)); the command line applies
/// them to every option the user did not give (aln_cli.cpp).
///   Adna: the usual ancient-DNA settings, -n 0.01 -o 2 -l 16500 (bwa aln's generic defaults
///         are -n 0.04 -o 1 -l 32).
///   Fast: Adna with the smaller difference budget chosen on hg38 chr1 (kFastFnr: -n 0.02).
///   Sensitive: Adna with a larger RY budget (kSensitiveRyErr), at about the CPU time of
///         bwa aln -n 0.01 -o 2 -l 16500.
enum class Preset { None, Adna, Fast, Sensitive };

struct AlnOptions {
    // ---- bwa aln --------------------------------------------------------
    /// -n: if fnr > 0, the maximum number of differences for a read of length L is
    /// bwa_cal_maxdiff(L, 0.02, fnr) (fraction of missing alignments under a 2% error
    /// rate); otherwise max_diff is used as a fixed count. Exactly one is active:
    /// "-n 0.01" sets fnr=0.01, max_diff=-1; "-n 4" sets max_diff=4, fnr=-1.
    double fnr = 0.04;
    int max_diff = -1;

    int max_gapo = 1;           ///< -o: maximum number of gap opens
    /// -e: maximum gap extensions. bwa's default (-1 on the command line) keeps
    /// gape_mode=true with max_gape=6, where gap extensions count towards the -n
    /// difference budget ("disallow long gaps"). `-e N` (N > 0) sets max_gape=N and
    /// gape_mode=false.
    int max_gape = 6;
    bool gape_mode = true;
    int indel_end_skip = 5;     ///< -i: no indel within INT bp of either read end
    int max_del_occ = 10;       ///< -d: no long deletion if the SA interval is larger than INT
    int seed_len = 32;          ///< -l: seed length (> read length disables seeding)
    int max_seed_diff = 2;      ///< -k: maximum differences in the seed
    /// -m: maximum entries in the search queue. bwa's default is 2000000; the RY search queues
    /// up to several times more entries for the reads bwa's DNA search handles within that
    /// (low-complexity RY images such as GGGCAGG repeats: 4.7M on hg38 chr21), so BreWeRY's
    /// default is four times higher (32 bytes per entry, released after the read).
    int max_entries = 8000000;
    int n_threads = 1;          ///< -t: alignment threads
    int s_mm = 3;               ///< -M: mismatch penalty
    int s_gapo = 11;            ///< -O: gap open penalty
    int s_gape = 4;             ///< -E: gap extension penalty
    int max_top2 = 30;          ///< -R: stop searching when there are > INT equally best hits
    bool non_stop = false;      ///< -N: search for all hits within the budget (sets max_top2 = INT_MAX)
    bool log_gap = false;       ///< -L: log-scaled gap penalty for long deletions
    int trim_qual = 0;          ///< -q: quality threshold for bwa-style 3' read trimming

    // FASTQ preprocessing options of bwa aln (-I, -B, -Y) live in ReadSourceOptions,
    // because the reader applies them.

    // ---- bwa samse / sampe (BreWeRY writes SAM in the same pass) -------
    int max_xa_hits = 3;        ///< samse/sampe -n: max alternative hits listed in XA
    int max_xa_hits_disc = 10;  ///< sampe -N: max XA hits of an end of a discordant pair
    /// sampe -a: maximum insert size of a proper pair, used only when the batch gives no
    /// insert-size estimate (or with force_isize)
    int max_insert = 500;
    int max_pair_occ = 100000;  ///< sampe -o: maximum occurrences of one end for pairing
    double ap_prior = 1e-5;     ///< sampe -c: prior of a chimeric pair
    bool mate_sw = true;        ///< sampe -s clears it: Smith-Waterman mate rescue
    bool force_isize = false;   ///< sampe -A: ignore the insert-size estimate (no rescue)
    /// --proper-quantile: outside --bwa-compat, proper pairs reach up to this quantile of the
    /// molecule lengths long enough to be a pair (DESIGN §7.1); 0 = bwa's Bayesian bound (-c).
    double proper_quantile = 0.0;

    // ---- BreWeRY ------------------------------------------------------------
    /// --damage: constant probability that a reference C reads as T (or a G as A,
    /// i.e. C->T on the other strand). Provisional default, to be calibrated.
    double damage = 0.3;
    /// --damage-decay: the positional model (DESIGN §5.6): the rate of a C->T / G->A at distance
    /// dist from a molecule end is floor + (damage - floor) * (1 - decay)^dist, with the curves of
    /// the read type (merged/single reads: C->T from the 5' end, G->A from the 3' end; mates: C->T
    /// from their 5' end only; --ss-library: C->T at both ends). 0: the constant model, `damage`
    /// at every position (rule (b) binomial in d and m). Default 0.1 with floor 0.1: calibrated on the
    /// hg38 chr1 and whole-genome gargammel sets (docs/CALIBRATION.md §7).
    double damage_decay = 0.1;
    /// --damage-floor: the rate the positional model decays towards.
    double damage_floor = 0.1;
    /// --ss-library: single-stranded library (C->T at both molecule ends, no G->A excess).
    bool ss_library = false;
    /// --bwa-compat: score damage like any mismatch and disable the damage
    /// acceptance rule, to reproduce bwa aln's hit set.
    bool bwa_compat = false;
    // Calibration knobs of the damage rule (b) (docs/CALIBRATION.md; DamageRule in scoring.hpp).
    // The defaults keep the uncalibrated rule: d <= d_max(m) at the -n threshold, for every read.
    /// --dmg-fnr: tail threshold of d_max(m) (smallest x with P(Binomial(m, delta) > x) < this);
    /// <= 0: the -n threshold (fnr, or DamageBudget::kDefaultFnr with an integer -n).
    double dmg_fnr = -1.0;
    /// --dmg-min-len: rule (b) only for reads (after -q trimming) of at least this length.
    int dmg_min_len = 0;
    /// --dmg-min-info: rule (b) needs at least this many read C/G bases matched by the
    /// reference (m - d, the bases that tell an RY-identical locus apart under rule (b)).
    int dmg_min_info = 0;
    /// --dmg-alpha: rule (b) needs N * p(d, m) <= alpha, N = loci RY-identical to the read (at
    /// least 1), p = chance that a random RY-identical locus passes as well; 0 = off.
    double dmg_alpha = 0.0;
    /// --dmg-mapq: cap the MAPQ of a primary that only rule (b) accepts at the phred-scaled
    /// chance that some RY-identical locus passes as well, 1 - exp(-N p(d, m)).
    bool dmg_mapq = false;
    /// --max-verify: candidate rows (SA positions) verified in DNA space per read; 0 = all.
    /// A read with more candidates gets a uniform sample of each further RY hit's rows, and
    /// its X0/X1 are estimates scaled by the sampling fraction. Sampling can miss the best
    /// hit (an RY-repetitive read such as (TC)n has thousands of RY-identical loci of which
    /// one matches in DNA), so the default verifies every candidate.
    int max_verify = 0;
    /// --max-work: a per-read budget on verification work, in units of about one candidate row
    /// (locate plus an ungapped comparison): each verified row counts 1, the gapped DP passes
    /// count their cells (kWorkCellsPerUnit) and rule (b) labels (kWorkLabelsPerUnit). A read
    /// that runs out stops its search and is reported at its best locus so far with MAPQ 0
    /// (X0/X1: the loci verified so far; no XA). A capped mate is too repetitive for sampe's
    /// pairing, as bwa's mates with too many hits: a unique partner can still rescue it (SW in the
    /// partner's window, MAPQ from the partner, XT:A:M), and the partner then gets no XA and no
    /// pair-adjusted MAPQ. The cost per read is heavy-tailed: a few reads
    /// in 10,000 (near-homopolymers in RY, i.e. almost all purines or all pyrimidines, and
    /// repeat copies that differ mostly by transitions) have 10^5-10^7 candidates that need the
    /// gapped DP, and take most of the CPU time. Deterministic (counts, not time). 0: no limit.
    static constexpr int64_t kWorkCellsPerUnit = 640;
    static constexpr int64_t kWorkLabelsPerUnit = 128;
    static constexpr int64_t kDefaultMaxWork = int64_t{1} << 22;  // 4,194,304 (STATUS §6.13)
    int64_t max_work = kDefaultMaxWork;
    /// --full-counts clears it. The lossless early stop (docs/STEPS.md Step 3, fast_search.md §4.5):
    /// a read stops verifying candidates once its MAPQ is settled at 0 and nothing printed besides
    /// X0/X1 can change: the unverified candidates' RY score (a lower bound on their DNA score)
    /// is at least the best score s*, and either at least two loci score s* (at least --xa-hits + 2,
    /// so no XA is printed) or one does and its suboptimal count alone gives MAPQ 0 (about 180
    /// window loci). X0/X1 are then the counts verified so far (lower bounds) and the primary is
    /// picked among the best loci found. Off for pair mates with at most --max-pair-occ
    /// occurrences (sampe pairs them), with -N and with --bwa-compat.
    bool early_stop = true;
    /// The RY search's own difference budget k_RY (DESIGN §4, ry_max_diff_for_length): only
    /// alignments with at most k_RY RY differences (transversions, read Ns, gaps) are found and
    /// accepted; DNA acceptance (rules (a) and (b)) is unchanged. In RY, damage and every other
    /// transition are invisible, so real reads rarely need more than 1-2 RY differences, while the
    /// search cost grows steeply with the budget (unmappable reads are searched to it).
    /// --ry-err: per-base RY difference rate E, k_RY(L) = bwa_cal_maxdiff(L, E, -n threshold),
    /// capped at the DNA budget D; E = 0.02 (bwa's rate) gives k_RY = D, the exhaustive search.
    /// Negative: kDefaultRyErr, or k_RY = D with --bwa-compat (bwa's hit set). The default 0.005
    /// (k_RY = 1 below 30 bp, 2 to 87 bp, 3 to 164 bp) was chosen in docs/STEPS.md (Step 1):
    /// ~10-60x less CPU than 0.02 at a loss of 0.02-0.1% of bwa's correctly placed reads.
    static constexpr double kDefaultRyErr = 0.005;
    double ry_err = -1.0;
    /// --ry-maxdiff: a fixed k_RY (capped at D), overriding --ry-err; negative: unset.
    int ry_max_diff = -1;
    /// --text-mode; always off in non-GAPE mode (-e), where it would not be lossless.
    TextMode text_mode = TextMode::Auto;
    /// --hi-rows: the search's row mode (docs/HIPLANE.md): intervals of at most this many rows
    /// are filtered row by row with the index's hi-plane (<prefix>.ryhi) before their rows are
    /// located and verified. Lossless; 0 = off. No effect in non-GAPE mode and on reads longer
    /// than seed_len.
    int hi_rows = 0;
    /// --search.
    SearchMode search_mode = SearchMode::Auto;
    /// Seed search pieces (SearchParams::scheme_*, docs/SEEDS.md): --seed-extra adds pieces to the
    /// e + 1 of stratum e (lossless); --seed-min-len L caps the pieces at len / L (lossy for reads
    /// shorter than (e + 1) L); --seed-fixed uses len / L pieces whatever the budget (lossy when
    /// that is below e + 1).
    int seed_extra = 0;
    int seed_min_len = 0;
    bool seed_fixed = false;
};

}  // namespace brewery

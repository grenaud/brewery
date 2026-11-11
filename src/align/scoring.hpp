// Scores, difference budgets and the damage acceptance rule (docs/DESIGN.md §5-§6).
//
// Internal score unit = 1/10 of bwa's unit, so bwa's integer penalties keep their exact
// ordering (s_mm 3 -> 30, gap open 11 -> 110, gap extension 4 -> 40) and a damage
// penalty can sit between 0 and s_mm. All scores are "lower is better" as in bwa aln.
#pragma once

#include "align/options.hpp"

#include <climits>
#include <cstdint>
#include <vector>

namespace brewery {

struct ScoringParams {
    int s_mm = 30;      ///< non-damage substitution (transversion, T->C/A->G, or N)
    int s_dmg = 5;      ///< damage-compatible substitution (ref C->read T, ref G->read A)
    int s_gapo = 110;
    int s_gape = 40;
    double damage = 0.3;       ///< constant C->T / G->A probability delta
    bool bwa_compat = false;   ///< damage scored and counted like any mismatch; rule (b) off
    bool gape_mode = true;     ///< bwa GAPE mode: gap extensions count as differences

    /// From AlnOptions: s_* = 10 * bwa penalties; s_dmg = round(-10*log10(damage)),
    /// clamped to [0, s_mm]; s_dmg = s_mm when bwa_compat.
    static ScoringParams from_options(const AlnOptions& opt);
};

/// bwa_cal_maxdiff(len, 0.02, fnr) bit-exactly (spec §2.2: fnr is a C float in bwa), or
/// the fixed max_diff when fnr <= 0.
int max_diff_for_length(int len, const AlnOptions& opt);

/// The search's RY difference budget k_RY (DESIGN §4): the most RY differences (transversions,
/// read Ns and gaps, see ry_diffs) an alignment of a read of this length may have, given its
/// DNA budget max_diff = max_diff_for_length(len, opt). --ry-maxdiff K gives K; otherwise
/// bwa_cal_maxdiff(len, E, fnr) with E = --ry-err (kDefaultRyErr when unset, or no RY budget
/// with --bwa-compat) and fnr = -n (DamageBudget::kDefaultFnr with an integer -n). Never above
/// max_diff: RY differences are non-damage differences, which no accepted alignment has more of.
int ry_max_diff_for_length(int len, const AlnOptions& opt, int max_diff);

/// bwa_cal_maxdiff (bwtaln.c:42-54) itself, including the wrap-around of bwa's `int`
/// factorial for k >= 13 (it decides max_diff for small -n and long reads, e.g. -n 0.0001
/// stops at 13 from 180 bp on). `thres` is used as given: pass (double)(float)fnr for bwa.
int bwa_cal_maxdiff(int len, double err, double thres);

/// d_max(m): smallest x with P(Binomial(m, delta) > x) < fnr (the binomial analogue of
/// bwa_cal_maxdiff's Poisson tail, same -n threshold). Precomputed for m = 0..max_m and
/// computed on demand above that. fnr <= 0 (bwa's fixed `-n INT` mode has no probability)
/// uses kDefaultFnr, bwa aln's default -n.
class DamageBudget {
public:
    static constexpr double kDefaultFnr = 0.04;

    DamageBudget(double delta, double fnr, int max_m);
    int d_max(int m) const;

private:
    double delta_;
    double fnr_;
    std::vector<int> table_;
};

/// log10 P(X >= k) for X ~ Binomial(n, 1/2): 0 for k <= 0, -infinity for k > n. Exact (log-space
/// sums); n <= 512 comes from a table built on first use, larger n is computed on demand.
double log10_half_binomial_tail(int n, int k);

/// Rule (b)'s damage test for one read (DESIGN §5.4, docs/CALIBRATION.md §2): an alignment with d
/// damage events at m damageable sites passes iff d <= d_max(m) and the optional calibration knobs
/// (AlnOptions --dmg-*) hold:
///   * rule (b) is on for this read (--dmg-min-len);
///   * m - d >= min_informative (--dmg-min-info): m - d counts the read C/G bases matched by a
///     reference C/G, the only bases a random RY-identical locus matches with probability 1/2
///     under rule (b) (a read T or A matches ref T/C resp. A/G either way);
///   * log10(N) + log10 p(d, m) <= log10(alpha) (--dmg-alpha): N = number of loci RY-identical to
///     the read (at least 1) and p(d, m) = P(B_c >= m - d) * P(B_a <= d), B_n ~ Binomial(n, 1/2),
///     with c and a the read's C/G and A/T bases: the chance that a random RY-identical locus has
///     at least m - d C/G matches and at most d damage events.
/// Every test is monotone: if (d, m) passes, so does (d', m') with d' <= d and m' >= m. The banded
/// DP's rule (b) dominance (banded.cpp) relies on that. Implicitly constructible from a
/// DamageBudget: the plain test d <= d_max(m). Default-constructed: rule (b) off. A small value
/// type (MateState keeps one per mate).
class DamageRule {
public:
    DamageRule() = default;
    DamageRule(const DamageBudget& budget) : budget_(&budget), enabled_(true) {}  // NOLINT: implicit on purpose

    /// Rule (b) off for this read (--dmg-min-len, or --bwa-compat).
    void disable() { enabled_ = false; }
    void set_min_informative(int k) { min_informative_ = k; }
    /// The multiple-testing test with the read's base composition (C/G count c, A/T count a), its
    /// number N of RY-identical loci (values below 1 count as 1) and the level alpha (> 0).
    void set_chance_test(int n_cg, int n_at, uint64_t n_loci, double alpha);

    bool enabled() const { return enabled_; }
    bool ok(int d, int m) const;
    /// Whether `o` makes the same test (ok() agrees on every (d, m)).
    bool same_test(const DamageRule& o) const {
        return budget_ == o.budget_ && enabled_ == o.enabled_ && chance_test_ == o.chance_test_ &&
               min_informative_ == o.min_informative_ && n_cg_ == o.n_cg_ && n_at_ == o.n_at_ &&
               log10_n_ == o.log10_n_ && log10_alpha_ == o.log10_alpha_;
    }
    /// log10 of the expected number of RY-identical loci passing as well as (d, m) by chance,
    /// N * p(d, m) (the chance test's statistic; needs set_chance_test or set_composition).
    double log10_chance(int d, int m) const;
    /// The read's composition and N for log10_chance without the chance test (--dmg-mapq alone).
    void set_composition(int n_cg, int n_at, uint64_t n_loci);

private:
    const DamageBudget* budget_ = nullptr;
    bool enabled_ = false;
    bool chance_test_ = false;
    int min_informative_ = 0;
    int n_cg_ = 0, n_at_ = 0;
    double log10_n_ = 0.0;      ///< log10 max(N, 1)
    double log10_alpha_ = 0.0;
};

/// MAPQ of a primary that only rule (b) accepts, with --dmg-mapq: phred of the probability that
/// at least one of the read's RY-identical loci passes as well by chance, 1 - exp(-N p(d, m)),
/// capped at 60 (docs/CALIBRATION.md §2).
int chance_mapq(double log10_chance);

/// Difference counts of one DNA-verified alignment (see verify.hpp).
struct DiffCounts {
    int n_mm_other = 0;   ///< transversions + non-damage transitions (ref T->C, A->G) + N
    int n_tv = 0;         ///< of those, transversions + N: the RY mismatches
    int n_damage = 0;     ///< damage-compatible substitutions (reference orientation)
    int n_damageable = 0; ///< m: aligned reference C/G sites whose read base is C/T resp. G/A
    int n_gapo = 0;
    int n_gape = 0;

    /// bwa's XM: every mismatch, damage-compatible ones and read Ns included.
    int mismatches() const { return n_mm_other + n_damage; }
    /// bwa's XG: gap opens + gap extensions = inserted + deleted bases.
    int gap_bases() const { return n_gapo + n_gape; }
};

inline bool operator==(const DiffCounts& a, const DiffCounts& b) {
    return a.n_mm_other == b.n_mm_other && a.n_tv == b.n_tv && a.n_damage == b.n_damage && a.n_damageable == b.n_damageable &&
           a.n_gapo == b.n_gapo && a.n_gape == b.n_gape;
}
inline bool operator!=(const DiffCounts& a, const DiffCounts& b) { return !(a == b); }

/// S: damage-aware score (internal units).
int dna_score(const DiffCounts& d, const ScoringParams& p);

/// bwa's diffs: in bwa_compat mode n_mm_other + n_damage + gaps, else n_mm_other + gaps
/// (gaps = n_gapo + n_gape in GAPE mode, n_gapo otherwise).
int dna_diffs(const DiffCounts& d, const ScoringParams& p);

/// The RY differences of an alignment: the differences of its RY projection, which the RY search
/// counts (transversions, Ns and gaps; gap extensions only in GAPE mode, as dna_diffs).
int ry_diffs(const DiffCounts& d, const ScoringParams& p);

/// Acceptance (DESIGN §5.4): (a) all differences incl. damage <= max_diff (bwa's rule;
/// guarantees the superset), or (b) [not bwa_compat] non-damage differences <= max_diff and
/// rule.ok(n_damage, n_damageable) (d <= d_max(m) plus the read's calibration tests); in both
/// cases also ry_diffs <= ry_max_diff (the RY search's budget k_RY: the search finds no
/// alignment beyond it).
bool accept(const DiffCounts& d, int max_diff, const DamageRule& rule, const ScoringParams& p,
            int ry_max_diff = INT_MAX);

/// Rule (a) alone (bwa's rule, with the RY budget): accept() without the damage rule.
bool accept_rule_a(const DiffCounts& d, int max_diff, const ScoringParams& p, int ry_max_diff = INT_MAX);

/// bwa_approx_mapQ (bwase.c:101-110, spec §4.4): c1 = occurrences at the best score,
/// c2 = other occurrences in the window, n_diff_at_best compared against max_diff.
/// bwa passes the best hit's n_mm (mismatches incl. damage and N, gaps excluded) here.
int approx_mapq(int c1, int c2, int n_diff_at_best, int max_diff);

}  // namespace brewery

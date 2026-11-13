// Scores, difference budgets and the damage acceptance rule (docs/DESIGN.md §5-§6).
//
// Internal score unit = 1/10 of bwa's unit, so bwa's integer penalties keep their exact
// ordering (s_mm 3 -> 30, gap open 11 -> 110, gap extension 4 -> 40) and a damage
// penalty can sit between 0 and s_mm. All scores are "lower is better" as in bwa aln.
#pragma once

#include "align/options.hpp"

#include <algorithm>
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

// ---------------------------------------------------------------------------------------------
// Positional damage model (DESIGN §5.6). The rate of a damage-compatible substitution depends on
// its distance from a molecule end:
//     f(dist) = floor + (delta_end - floor) * (1 - decay)^dist        (dist = 0 at the end)
// and on which ends of the molecule the read covers (DamageCurve per substitution type, read
// orientation). --damage-decay 0 is the constant model (delta_end everywhere, the binomial rule
// d <= d_max(m)); DamageModel::positional is then false and no positional code runs.
// ---------------------------------------------------------------------------------------------

/// Where a substitution type's rate is raised, in read orientation (read position i of a read of
/// length L): Flat = floor everywhere, Five = f(i), Three = f(L-1-i), Ends = f(min(i, L-1-i)).
enum class DamageCurve : uint8_t { Flat = 0, Five = 1, Three = 2, Ends = 3 };

/// What the read covers of its molecule (from ReadKind): both ends (merged reads, adapter-trimmed
/// and plain single-end reads), or only its own 5' end (mates of a pair, lone mates).
enum class DamageEnds : uint8_t { Both = 0, Mate1 = 1, Mate2 = 2 };

class DamageModel;

/// The damage rates of one read (a small value type): the model, the read length and the curve
/// of each substitution type. A damageable site at read position i whose read base is C/T (code
/// & 1) is a C->T site, one whose read base is A/G a G->A site (the target is on the read's
/// strand); delta(i, b) is its rate and cost(i, b) the score of a damage event there.
struct DamageProfile {
    const DamageModel* model = nullptr;
    int len = 0;
    DamageCurve ct = DamageCurve::Five;
    DamageCurve ga = DamageCurve::Three;

    double delta(int i, uint8_t read_base) const;
    int cost(int i, uint8_t read_base) const;
    /// The distance from the molecule end that delta(i, b) evaluates the rate at, or kFlat when the
    /// site's curve is Flat (rate = floor). Used by --damage auto to bin sites (damage_auto.hpp).
    int dist(int i, uint8_t read_base) const;
    static constexpr int kFlat = -1;
};

class DamageModel {
public:
    /// Constant model (positional() false) unless decay > 0 and not bwa_compat.
    DamageModel() = default;
    DamageModel(double delta_end, double decay, double floor, bool ss_library, int s_mm, bool bwa_compat = false);
    static DamageModel from_options(const AlnOptions& opt, const ScoringParams& sp);

    bool positional() const { return positional_; }
    bool ss_library() const { return ss_; }
    double delta_end() const { return end_; }
    double decay() const { return decay_; }
    double floor() const { return floor_; }

    /// f(dist) exactly as written above (std::pow; the oracle uses the same expression).
    double rate(int dist) const;
    /// min(s_mm, round(-10 log10 rate)), at least 0 (internal units).
    int cost_of_rate(double rate) const;
    double rate_at(int dist) const { return dist < static_cast<int>(rates_.size()) ? rates_[static_cast<size_t>(dist)] : rate(dist); }
    int cost_at(int dist) const {
        return dist < static_cast<int>(costs_.size()) ? costs_[static_cast<size_t>(dist)] : cost_of_rate(rate(dist));
    }
    double floor_rate() const { return floor_; }
    int floor_cost() const { return floor_cost_; }

    /// The curves of a read: Both (ds) C->T Five, G->A Three; Both (ss) C->T Ends, G->A Flat;
    /// mates (ds) C->T Five, G->A Flat; ss mate 1 C->T Five, G->A Flat; ss mate 2 (the copy of the
    /// molecule read from its 3' end) C->T Flat, G->A Five.
    DamageProfile profile(DamageEnds ends, int len) const;
    /// The same curves without a model (model = nullptr: only DamageProfile::dist may be used).
    static DamageProfile curves(DamageEnds ends, int len, bool ss_library);

private:
    bool positional_ = false;
    bool ss_ = false;
    double end_ = 0.3, decay_ = 0.0, floor_ = 0.01;
    int s_mm_ = 30;
    int floor_cost_ = 0;
    std::vector<double> rates_;  ///< rate(dist) for dist < kTable
    std::vector<int> costs_;
};

inline double DamageProfile::delta(int i, uint8_t read_base) const {
    const DamageCurve c = (read_base & 1) ? ct : ga;
    switch (c) {
        case DamageCurve::Flat: return model->floor_rate();
        case DamageCurve::Five: return model->rate_at(i);
        case DamageCurve::Three: return model->rate_at(len - 1 - i);
        case DamageCurve::Ends: return model->rate_at(std::min(i, len - 1 - i));
    }
    return model->floor_rate();
}

inline int DamageProfile::dist(int i, uint8_t read_base) const {
    const DamageCurve c = (read_base & 1) ? ct : ga;
    switch (c) {
        case DamageCurve::Flat: return kFlat;
        case DamageCurve::Five: return i;
        case DamageCurve::Three: return len - 1 - i;
        case DamageCurve::Ends: return std::min(i, len - 1 - i);
    }
    return kFlat;
}

inline int DamageProfile::cost(int i, uint8_t read_base) const {
    const DamageCurve c = (read_base & 1) ? ct : ga;
    switch (c) {
        case DamageCurve::Flat: return model->floor_cost();
        case DamageCurve::Five: return model->cost_at(i);
        case DamageCurve::Three: return model->cost_at(len - 1 - i);
        case DamageCurve::Ends: return model->cost_at(std::min(i, len - 1 - i));
    }
    return model->floor_cost();
}

/// The Poisson-binomial upper tail P(X >= d), X = sum of independent Bernoulli(p[k]), k < n, by
/// the recurrence T'[t] = T[t] (1 - p) + T[t-1] p over the sites in the given order (callers pass
/// them in increasing read position: the banded DP, the verifier and the oracle all do, so their
/// doubles agree bit for bit). 1 for d <= 0, 0 for d > n.
double poisson_binomial_tail(const double* p, int n, int d);

/// Adds one site of rate p to tails T[1..K] (T[0] = 1 implicit): T[t] = T[t] (1 - p) + T[t-1] p.
inline void pb_add_site(double* tail, int K, double p) {
    const double q = 1.0 - p;
    for (int t = K; t >= 2; --t) tail[t - 1] = tail[t - 1] * q + tail[t - 2] * p;
    if (K >= 1) tail[0] = tail[0] * q + 1.0 * p;
}

/// bwa_cal_maxdiff(len, 0.02, fnr) bit-exactly (spec §2.2: fnr is a C float in bwa), or
/// the fixed max_diff when fnr <= 0.
int max_diff_for_length(int len, const AlnOptions& opt);

/// Rule (b)'s threshold: --dmg-fnr as given, else the -n probability as bwa holds it (a C float,
/// like max_diff_for_length; the oracle's dmg_fnr is the same value, ORACLE.md §2.5), else
/// DamageBudget::kDefaultFnr (integer -n).
double rule_b_fnr(const AlnOptions& opt);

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
    /// The positional model (DESIGN §5.6) for this read: the binomial d <= d_max(m) is replaced by
    /// the Poisson-binomial tail over the alignment's damageable sites, P(X >= d) >= fnr
    /// (DiffCounts::dmg_tail, see accept()), and d <= k_cap, where k_cap is the largest d whose tail
    /// over every non-N read position (the most sites any alignment can have) is >= fnr. The
    /// --dmg-* knobs keep their (d, m) tests. `read`: the read in read orientation, `len` bases.
    void set_positional(const DamageProfile& prof, double fnr, const uint8_t* read, int len);
    bool positional() const { return positional_; }
    const DamageProfile& profile() const { return profile_; }
    double tail_fnr() const { return fnr_; }
    int k_cap() const { return k_cap_; }
    /// Whether a damage tail passes (positional model): d == 0, or tail >= fnr.
    bool tail_ok(int d, double tail) const { return d <= 0 || tail >= fnr_; }
    void set_min_informative(int k) { min_informative_ = k; }
    /// The multiple-testing test with the read's base composition (C/G count c, A/T count a), its
    /// number N of RY-identical loci (values below 1 count as 1) and the level alpha (> 0).
    void set_chance_test(int n_cg, int n_at, uint64_t n_loci, double alpha);

    bool enabled() const { return enabled_; }
    bool ok(int d, int m) const;
    /// Whether `o` makes the same test (ok() agrees on every (d, m)).
    bool same_test(const DamageRule& o) const {
        return budget_ == o.budget_ && enabled_ == o.enabled_ && chance_test_ == o.chance_test_ &&
               positional_ == o.positional_ && k_cap_ == o.k_cap_ &&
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
    bool positional_ = false;
    DamageProfile profile_;
    double fnr_ = 0.0;
    int k_cap_ = 0;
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
    /// Positional model (DESIGN §5.6): the summed cost of the damage events (internal units; -1 in
    /// the constant model, where each costs s_dmg) and P(X >= n_damage) over the damageable sites
    /// (-1: not computed; producers compute it whenever rule (b) has to decide, see accept()).
    int dmg_score = -1;
    double dmg_tail = -1.0;

    /// bwa's XM: every mismatch, damage-compatible ones and read Ns included.
    int mismatches() const { return n_mm_other + n_damage; }
    /// bwa's XG: gap opens + gap extensions = inserted + deleted bases.
    int gap_bases() const { return n_gapo + n_gape; }
};

inline bool operator==(const DiffCounts& a, const DiffCounts& b) {
    return a.n_mm_other == b.n_mm_other && a.n_tv == b.n_tv && a.n_damage == b.n_damage && a.n_damageable == b.n_damageable &&
           a.n_gapo == b.n_gapo && a.n_gape == b.n_gape && a.dmg_score == b.dmg_score;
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
/// rule.ok(n_damage, n_damageable) (d <= d_max(m) plus the read's calibration tests; with the
/// positional model d <= k_cap, the knobs and the tail test P(X >= d) >= fnr on d.dmg_tail, which
/// must then be computed: std::logic_error otherwise); in both cases also ry_diffs <= ry_max_diff
/// (the RY search's budget k_RY: the search finds no alignment beyond it).
///
/// rule_b_needs_tail(): whether accept() would read dmg_tail (rule (a) fails, everything else of
/// rule (b) passes and d > 0), so producers can skip the tail otherwise.
bool accept(const DiffCounts& d, int max_diff, const DamageRule& rule, const ScoringParams& p,
            int ry_max_diff = INT_MAX);
bool rule_b_needs_tail(const DiffCounts& d, int max_diff, const DamageRule& rule, const ScoringParams& p,
                       int ry_max_diff = INT_MAX);

/// Rule (a) alone (bwa's rule, with the RY budget): accept() without the damage rule.
bool accept_rule_a(const DiffCounts& d, int max_diff, const ScoringParams& p, int ry_max_diff = INT_MAX);

/// bwa_approx_mapQ (bwase.c:101-110, spec §4.4): c1 = occurrences at the best score,
/// c2 = other occurrences in the window, n_diff_at_best compared against max_diff.
/// bwa passes the best hit's n_mm (mismatches incl. damage and N, gaps excluded) here.
int approx_mapq(int c1, int c2, int n_diff_at_best, int max_diff);

}  // namespace brewery

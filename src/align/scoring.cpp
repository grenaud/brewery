#include "align/scoring.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace brewery {

namespace {

constexpr double kBwaAvgErr = 0.02;  // BWA_AVG_ERR (bwtaln.h:22)

/// Smallest x in [0, m] with P(X > x) < fnr for X ~ Binomial(m, delta).
int binomial_upper_quantile(int m, double delta, double fnr) {
    if (m <= 0 || !(delta > 0.0)) return 0;
    if (delta >= 1.0) return m;
    const double log_d = std::log(delta), log_1md = std::log1p(-delta);
    // Upper tail summed from k = m downwards, smallest terms first; log C(m, k) follows the
    // exact recurrence C(m, k-1) = C(m, k) * k / (m-k+1), so nothing over- or underflows
    // except terms far below fnr, which flush to zero harmlessly.
    double tail = 0.0, log_binom = 0.0;
    for (int k = m; k >= 1; --k) {
        tail += std::exp(log_binom + k * log_d + (m - k) * log_1md);  // tail = P(X > k-1)
        if (!(tail < fnr)) return k;  // P(X > k) < fnr held in the previous round
        log_binom += std::log(static_cast<double>(k)) - std::log(static_cast<double>(m - k + 1));
    }
    return 0;
}

/// g_log_n of bwase.c:501-505.
const std::array<int, 256>& g_log_n() {
    static const std::array<int, 256> table = [] {
        std::array<int, 256> t{};
        for (int i = 1; i != 256; ++i) t[static_cast<size_t>(i)] = static_cast<int>(4.343 * std::log(i) + 0.5);
        return t;
    }();
    return table;
}

}  // namespace

namespace {
constexpr int kRateTable = 1024;
}  // namespace

DamageModel::DamageModel(double delta_end, double decay, double floor, bool ss_library, int s_mm, bool bwa_compat)
    : positional_(decay > 0.0 && !bwa_compat), ss_(ss_library), end_(delta_end), decay_(decay), floor_(floor),
      s_mm_(s_mm) {
    floor_cost_ = cost_of_rate(floor_);
    if (!positional_) return;
    rates_.resize(kRateTable);
    costs_.resize(kRateTable);
    for (int k = 0; k < kRateTable; ++k) {
        rates_[static_cast<size_t>(k)] = rate(k);
        costs_[static_cast<size_t>(k)] = cost_of_rate(rates_[static_cast<size_t>(k)]);
    }
}

DamageModel DamageModel::from_options(const AlnOptions& opt, const ScoringParams& sp) {
    return DamageModel(opt.damage, opt.damage_decay, opt.damage_floor, opt.ss_library, sp.s_mm, opt.bwa_compat);
}

double DamageModel::rate(int dist) const {
    return floor_ + (end_ - floor_) * std::pow(1.0 - decay_, static_cast<double>(dist));
}

int DamageModel::cost_of_rate(double r) const {
    if (!(r > 0.0)) return s_mm_;
    const double phred = std::round(-10.0 * std::log10(r));
    return static_cast<int>(std::clamp(phred, 0.0, static_cast<double>(s_mm_)));
}

DamageProfile DamageModel::profile(DamageEnds ends, int len) const {
    DamageProfile p = curves(ends, len, ss_);
    p.model = this;
    return p;
}

DamageProfile DamageModel::curves(DamageEnds ends, int len, bool ss) {
    DamageProfile p;
    p.len = len;
    if (ends == DamageEnds::Both) {
        p.ct = ss ? DamageCurve::Ends : DamageCurve::Five;
        p.ga = ss ? DamageCurve::Flat : DamageCurve::Three;
    } else if (ss && ends == DamageEnds::Mate2) {
        p.ct = DamageCurve::Flat;
        p.ga = DamageCurve::Five;
    } else {
        p.ct = DamageCurve::Five;
        p.ga = DamageCurve::Flat;
    }
    return p;
}

double poisson_binomial_tail(const double* p, int n, int d) {
    if (d <= 0) return 1.0;
    if (d > n) return 0.0;
    constexpr int kStack = 64;
    double stack_buf[kStack];
    std::vector<double> heap;
    double* t = stack_buf;
    if (d > kStack) {
        heap.assign(static_cast<size_t>(d), 0.0);
        t = heap.data();
    } else {
        std::fill(stack_buf, stack_buf + d, 0.0);
    }
    for (int k = 0; k < n; ++k) pb_add_site(t, d, p[k]);
    return t[d - 1];
}

ScoringParams ScoringParams::from_options(const AlnOptions& opt) {
    ScoringParams p;
    p.s_mm = 10 * opt.s_mm;
    p.s_gapo = 10 * opt.s_gapo;
    p.s_gape = 10 * opt.s_gape;
    p.damage = opt.damage;
    p.bwa_compat = opt.bwa_compat;
    p.gape_mode = opt.gape_mode;
    if (opt.bwa_compat || !(opt.damage > 0.0)) {
        p.s_dmg = p.s_mm;  // delta = 0: damage is as unlikely as any other mismatch
    } else {
        const double phred = std::round(-10.0 * std::log10(opt.damage));
        p.s_dmg = static_cast<int>(std::clamp(phred, 0.0, static_cast<double>(p.s_mm)));
    }
    return p;
}

int bwa_cal_maxdiff(int len, double err, double thres) {
    // Operation for operation as bwa, which keeps k! in a 32-bit `int` that wraps from
    // k = 13 on; the wrap is reproduced with unsigned arithmetic (no signed overflow here).
    const double elambda = std::exp(-len * err);
    double sum = elambda, y = 1.0;
    uint32_t x = 1;
    for (int k = 1; k < 1000; ++k) {
        y *= len * err;
        x *= static_cast<uint32_t>(k);
        sum += elambda * y / static_cast<int32_t>(x);
        if (1.0 - sum < thres) return k;
    }
    return 2;
}

int max_diff_for_length(int len, const AlnOptions& opt) {
    if (opt.fnr > 0.0) return bwa_cal_maxdiff(len, kBwaAvgErr, static_cast<float>(opt.fnr));
    return opt.max_diff;
}

double rule_b_fnr(const AlnOptions& opt) {
    if (opt.dmg_fnr > 0.0) return opt.dmg_fnr;
    return opt.fnr > 0.0 ? static_cast<double>(static_cast<float>(opt.fnr)) : DamageBudget::kDefaultFnr;
}

int ry_max_diff_for_length(int len, const AlnOptions& opt, int max_diff) {
    if (opt.ry_max_diff >= 0) return std::min(opt.ry_max_diff, max_diff);
    if (opt.ry_err < 0.0 && opt.bwa_compat) return max_diff;
    const double err = opt.ry_err < 0.0 ? AlnOptions::kDefaultRyErr : opt.ry_err;
    const double fnr = opt.fnr > 0.0 ? opt.fnr : DamageBudget::kDefaultFnr;
    return std::min(bwa_cal_maxdiff(len, err, static_cast<float>(fnr)), max_diff);
}

DamageBudget::DamageBudget(double delta, double fnr, int max_m)
    : delta_(delta), fnr_(fnr > 0.0 ? fnr : kDefaultFnr) {
    table_.resize(static_cast<size_t>(std::max(max_m, 0)) + 1);
    // d_max is non-decreasing in m, but each entry is computed independently: the table is
    // built once and an independent computation cannot propagate an error.
    for (size_t m = 0; m < table_.size(); ++m)
        table_[m] = binomial_upper_quantile(static_cast<int>(m), delta_, fnr_);
}

int DamageBudget::d_max(int m) const {
    if (m < 0) return 0;
    if (static_cast<size_t>(m) < table_.size()) return table_[static_cast<size_t>(m)];
    return binomial_upper_quantile(m, delta_, fnr_);
}

namespace {

constexpr int kHalfTailTableN = 512;

/// log10(10^x + 10^y), for y <= x or x = -infinity.
double log10_add(double x, double y) {
    if (x == -std::numeric_limits<double>::infinity()) return y;
    return x + std::log10(1.0 + std::pow(10.0, y - x));
}

/// log10 P(Binomial(n, 1/2) >= k) for k = 0..n+1, summed from the smallest terms.
std::vector<double> half_binomial_tails(int n) {
    std::vector<double> t(static_cast<size_t>(n) + 2);
    const double ninf = -std::numeric_limits<double>::infinity();
    t[static_cast<size_t>(n) + 1] = ninf;
    const double log10_2n = n * std::log10(2.0);
    double tail = ninf;
    for (int k = n; k >= 0; --k) {
        const double log10_binom = (std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0)) / std::log(10.0);
        tail = log10_add(std::max(tail, log10_binom - log10_2n), std::min(tail, log10_binom - log10_2n));
        t[static_cast<size_t>(k)] = std::min(tail, 0.0);
    }
    return t;
}

}  // namespace

double log10_half_binomial_tail(int n, int k) {
    if (k <= 0) return 0.0;
    if (n < 0 || k > n) return -std::numeric_limits<double>::infinity();
    if (n > kHalfTailTableN) return half_binomial_tails(n)[static_cast<size_t>(k)];
    static const std::vector<std::vector<double>> table = [] {
        std::vector<std::vector<double>> t(static_cast<size_t>(kHalfTailTableN) + 1);
        for (int i = 0; i <= kHalfTailTableN; ++i) t[static_cast<size_t>(i)] = half_binomial_tails(i);
        return t;
    }();
    return table[static_cast<size_t>(n)][static_cast<size_t>(k)];
}

void DamageRule::set_composition(int n_cg, int n_at, uint64_t n_loci) {
    n_cg_ = std::max(n_cg, 0);
    n_at_ = std::max(n_at, 0);
    log10_n_ = std::log10(static_cast<double>(std::max<uint64_t>(n_loci, 1)));
}

void DamageRule::set_chance_test(int n_cg, int n_at, uint64_t n_loci, double alpha) {
    set_composition(n_cg, n_at, n_loci);
    chance_test_ = alpha > 0.0;
    log10_alpha_ = alpha > 0.0 ? std::log10(alpha) : 0.0;
}

double DamageRule::log10_chance(int d, int m) const {
    // P(B_a <= d) = P(B_a >= a - d) by symmetry.
    return log10_n_ + log10_half_binomial_tail(n_cg_, m - d) + log10_half_binomial_tail(n_at_, n_at_ - d);
}

void DamageRule::set_positional(const DamageProfile& prof, double fnr, const uint8_t* read, int len) {
    positional_ = true;
    profile_ = prof;
    fnr_ = fnr > 0.0 ? fnr : DamageBudget::kDefaultFnr;
    // k_cap: the tail over every non-N position bounds the tail of any alignment's sites (adding a
    // site never lowers a tail); grow K until the tail at K + 1 falls below fnr.
    std::vector<double> p;
    p.reserve(static_cast<size_t>(std::max(len, 0)));
    for (int i = 0; i < len; ++i)
        if (read[i] <= 3) p.push_back(prof.delta(i, read[i]));
    const int n = static_cast<int>(p.size());
    std::vector<double> t(static_cast<size_t>(n) + 1, 0.0);
    for (int k = 0; k < n; ++k) pb_add_site(t.data(), n, p[static_cast<size_t>(k)]);
    k_cap_ = 0;
    while (k_cap_ < n && t[static_cast<size_t>(k_cap_)] >= fnr_) ++k_cap_;
}

bool DamageRule::ok(int d, int m) const {
    if (!enabled_ || m - d < min_informative_) return false;
    if (positional_ ? d > k_cap_ : d > budget_->d_max(m)) return false;
    // A small tolerance keeps the test exact against round-off in the table sums.
    return !chance_test_ || log10_chance(d, m) <= log10_alpha_ + 1e-9;
}

int chance_mapq(double log10_chance) {
    constexpr int kMaxChanceMapq = 60;
    if (log10_chance < -6.5) return kMaxChanceMapq;  // phred above 65: the cap
    const double lambda = std::pow(10.0, log10_chance);
    const double p = -std::expm1(-lambda);  // P(at least one chance locus)
    if (!(p > 0.0)) return kMaxChanceMapq;
    const double q = std::round(-10.0 * std::log10(p));
    return static_cast<int>(std::clamp(q, 0.0, static_cast<double>(kMaxChanceMapq)));
}

int dna_score(const DiffCounts& d, const ScoringParams& p) {
    const int dmg = d.dmg_score >= 0 && !p.bwa_compat ? d.dmg_score : p.s_dmg * d.n_damage;
    return p.s_mm * d.n_mm_other + dmg + p.s_gapo * d.n_gapo + p.s_gape * d.n_gape;
}

int dna_diffs(const DiffCounts& d, const ScoringParams& p) {
    const int gaps = d.n_gapo + (p.gape_mode ? d.n_gape : 0);
    return d.n_mm_other + (p.bwa_compat ? d.n_damage : 0) + gaps;
}

int ry_diffs(const DiffCounts& d, const ScoringParams& p) {
    return d.n_tv + d.n_gapo + (p.gape_mode ? d.n_gape : 0);
}

bool accept(const DiffCounts& d, int max_diff, const DamageRule& rule, const ScoringParams& p, int ry_max_diff) {
    if (ry_diffs(d, p) > ry_max_diff) return false;
    const int other = d.n_mm_other + d.n_gapo + (p.gape_mode ? d.n_gape : 0);
    if (other + d.n_damage <= max_diff) return true;
    if (p.bwa_compat || other > max_diff || !rule.ok(d.n_damage, d.n_damageable)) return false;
    if (!rule.positional() || d.n_damage == 0) return true;
    if (d.dmg_tail < 0.0) throw std::logic_error("accept: positional damage tail not computed");
    return rule.tail_ok(d.n_damage, d.dmg_tail);
}

bool rule_b_needs_tail(const DiffCounts& d, int max_diff, const DamageRule& rule, const ScoringParams& p,
                       int ry_max_diff) {
    if (!rule.positional() || p.bwa_compat || d.n_damage == 0 || ry_diffs(d, p) > ry_max_diff) return false;
    const int other = d.n_mm_other + d.n_gapo + (p.gape_mode ? d.n_gape : 0);
    return other + d.n_damage > max_diff && other <= max_diff && rule.ok(d.n_damage, d.n_damageable);
}

bool accept_rule_a(const DiffCounts& d, int max_diff, const ScoringParams& p, int ry_max_diff) {
    if (ry_diffs(d, p) > ry_max_diff) return false;
    return d.n_mm_other + d.n_gapo + (p.gape_mode ? d.n_gape : 0) + d.n_damage <= max_diff;
}

int approx_mapq(int c1, int c2, int n_diff_at_best, int max_diff) {
    if (c1 == 0) return 23;
    if (c1 > 1) return 0;
    if (n_diff_at_best == max_diff) return 25;
    if (c2 == 0) return 37;
    const int n = c2 >= 255 ? 255 : c2;
    const int log_n = g_log_n()[static_cast<size_t>(n)];
    return 23 < log_n ? 0 : 23 - log_n;
}

}  // namespace brewery

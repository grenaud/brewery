#include "align/scoring.hpp"

#include "test.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

using namespace brewery;

namespace {

// bwtaln.c:42-54, verbatim. Only called where it returns k <= 12, i.e. before bwa's int
// factorial overflows (larger values are checked against /usr/bin/bwa's own table below).
int bwa_cal_maxdiff_ref(int l, double err, double thres) {
    double elambda = exp(-l * err);
    double sum, y = 1.0;
    int k, x = 1;
    for (k = 1, sum = elambda; k < 1000; ++k) {
        y *= l * err;
        x *= k;
        sum += elambda * y / x;
        if (1.0 - sum < thres) return k;
    }
    return 2;
}

// bwase.c:101-110 and 501-505, verbatim apart from the arguments.
int g_log_n_ref[256];
void bwase_initialize_ref() {
    int i;
    for (i = 1; i != 256; ++i) g_log_n_ref[i] = (int)(4.343 * log(i) + 0.5);
}
int bwa_approx_mapQ_ref(int c1, int c2, int n_mm, int mm) {
    int n;
    if (c1 == 0) return 23;
    if (c1 > 1) return 0;
    if (n_mm == mm) return 25;
    if (c2 == 0) return 37;
    n = (c2 >= 255) ? 255 : c2;
    return (23 < g_log_n_ref[n]) ? 0 : 23 - g_log_n_ref[n];
}

AlnOptions options_with_n(double fnr) {
    AlnOptions opt;
    opt.fnr = fnr;
    opt.max_diff = -1;
    return opt;
}

/// P(Binomial(m, delta) > x), summed directly in long double from lgamma-based terms.
long double binomial_tail(int m, double delta, int x) {
    long double tail = 0;
    for (int k = x + 1; k <= m; ++k) {
        const long double log_term = std::lgamma(static_cast<long double>(m) + 1) -
                                     std::lgamma(static_cast<long double>(k) + 1) -
                                     std::lgamma(static_cast<long double>(m - k) + 1) +
                                     k * std::log(static_cast<long double>(delta)) +
                                     (m - k) * std::log1p(-static_cast<long double>(delta));
        tail += std::exp(log_term);
    }
    return tail;
}

}  // namespace

TEST_CASE("align.scoring.from_options") {
    AlnOptions opt;
    ScoringParams p = ScoringParams::from_options(opt);
    CHECK_EQ(p.s_mm, 30);
    CHECK_EQ(p.s_gapo, 110);
    CHECK_EQ(p.s_gape, 40);
    CHECK_EQ(p.s_dmg, 5);  // round(-10 log10 0.3) = round(5.23)
    CHECK(p.gape_mode);
    CHECK(!p.bwa_compat);

    const std::vector<std::pair<double, int>> cases = {
        {0.5, 3}, {0.2, 7}, {0.1, 10}, {0.05, 13}, {0.01, 20}, {0.001, 30}, {1e-5, 30}, {1.0, 0}, {0.0, 30}};
    for (const auto& [delta, s_dmg] : cases) {
        opt.damage = delta;
        CHECK_EQ(ScoringParams::from_options(opt).s_dmg, s_dmg);
    }

    opt.damage = 0.3;
    opt.bwa_compat = true;
    CHECK_EQ(ScoringParams::from_options(opt).s_dmg, 30);
    CHECK(ScoringParams::from_options(opt).bwa_compat);

    opt.bwa_compat = false;
    opt.s_mm = 4;
    opt.s_gapo = 6;
    opt.s_gape = 2;
    opt.gape_mode = false;
    p = ScoringParams::from_options(opt);
    CHECK_EQ(p.s_mm, 40);
    CHECK_EQ(p.s_gapo, 60);
    CHECK_EQ(p.s_gape, 20);
    CHECK_EQ(p.s_dmg, 5);
    CHECK(!p.gape_mode);
    opt.damage = 1e-5;  // phred 50, clamped to s_mm
    CHECK_EQ(ScoringParams::from_options(opt).s_dmg, 40);
}

TEST_CASE("align.scoring.maxdiff_matches_bwa_code") {
    // Spec §2.2 table for -n 0.01.
    const AlnOptions n001 = options_with_n(0.01);
    CHECK_EQ(max_diff_for_length(21, n001), 2);
    CHECK_EQ(max_diff_for_length(22, n001), 3);
    CHECK_EQ(max_diff_for_length(41, n001), 3);
    CHECK_EQ(max_diff_for_length(42, n001), 4);
    CHECK_EQ(max_diff_for_length(150, n001), 8);

    int compared = 0;
    for (const double fnr : {0.9, 0.5, 0.1, 0.08, 0.04, 0.02, 0.015, 0.01, 0.005, 0.001, 0.0001, 0.00001}) {
        const AlnOptions opt = options_with_n(fnr);
        for (int len = 1; len <= 300; ++len) {
            const int ours = max_diff_for_length(len, opt);
            if (ours > 12) continue;  // bwa's int k! has wrapped: see the next test
            // bwa stores fnr as a C float (gap_opt_t.fnr) and promotes it to double.
            CHECK_EQ(ours, bwa_cal_maxdiff_ref(len, 0.02, static_cast<float>(fnr)));
            CHECK_EQ(bwa_cal_maxdiff(len, 0.02, static_cast<float>(fnr)), ours);
            ++compared;
        }
    }
    CHECK(compared > 3000);

    // Fixed `-n INT`.
    AlnOptions fixed;
    fixed.fnr = -1.0;
    fixed.max_diff = 4;
    for (int len = 1; len <= 300; len += 37) CHECK_EQ(max_diff_for_length(len, fixed), 4);
}

TEST_CASE("align.scoring.maxdiff_matches_bwa_binary") {
    // The change points bwa 0.7.17 prints at start-up (bwtaln.c:305-312) for 17..250 bp,
    // captured from `/usr/bin/bwa aln -n <fnr> ...`. -n 0.0001 and 0.00001 show the
    // wrap-around of bwa's int factorial: max_diff sticks at 13.
    const std::map<double, std::vector<std::pair<int, int>>> table = {
        {0.04, {{17, 2}, {38, 3}, {64, 4}, {93, 5}, {124, 6}, {157, 7}, {190, 8}, {225, 9}}},
        {0.02, {{17, 2}, {29, 3}, {51, 4}, {77, 5}, {105, 6}, {135, 7}, {166, 8}, {198, 9}, {231, 10}}},
        {0.01, {{17, 2}, {22, 3}, {42, 4}, {64, 5}, {90, 6}, {117, 7}, {146, 8}, {176, 9}, {207, 10}, {239, 11}}},
        {0.001,
         {{17, 3}, {22, 4}, {37, 5}, {56, 6}, {77, 7}, {99, 8}, {123, 9}, {149, 10}, {175, 11}, {203, 12}, {231, 13}}},
        {0.0001,
         {{17, 4}, {23, 5}, {36, 6}, {52, 7}, {70, 8}, {89, 9}, {110, 10}, {133, 11}, {156, 12}, {180, 13}}},
        {0.00001, {{17, 5}, {24, 6}, {36, 7}, {50, 8}, {66, 9}, {84, 10}, {103, 11}, {123, 12}, {144, 13}}},
        {0.1, {{17, 1}, {27, 2}, {56, 3}, {88, 4}, {122, 5}, {158, 6}, {195, 7}, {233, 8}}},
        {0.5, {{17, 1}, {84, 2}, {134, 3}, {184, 4}, {234, 5}}},
        {0.9, {{17, 1}, {195, 2}}},
    };
    for (const auto& [fnr, points] : table) {
        const AlnOptions opt = options_with_n(fnr);
        size_t next = 0;
        int expected = 0;
        for (int len = 17; len <= 250; ++len) {
            if (next < points.size() && points[next].first == len) expected = points[next++].second;
            CHECK_EQ(max_diff_for_length(len, opt), expected);
        }
    }
}

TEST_CASE("align.scoring.approx_mapq_matches_bwa") {
    bwase_initialize_ref();
    for (int c1 = 0; c1 <= 3; ++c1)
        for (int c2 = 0; c2 <= 400; ++c2)
            for (int mm = 0; mm <= 8; ++mm)
                for (int max_diff = 0; max_diff <= 8; max_diff += 2)
                    CHECK_EQ(approx_mapq(c1, c2, mm, max_diff), bwa_approx_mapQ_ref(c1, c2, mm, max_diff));
    // Spec §4.4 values.
    CHECK_EQ(approx_mapq(1, 0, 0, 4), 37);
    CHECK_EQ(approx_mapq(1, 0, 4, 4), 25);
    CHECK_EQ(approx_mapq(1, 1, 0, 4), 23);
    CHECK_EQ(approx_mapq(1, 2, 0, 4), 20);
    CHECK_EQ(approx_mapq(1, 10, 0, 4), 13);
    CHECK_EQ(approx_mapq(1, 177, 0, 4), 1);
    CHECK_EQ(approx_mapq(1, 178, 0, 4), 0);
    CHECK_EQ(approx_mapq(2, 0, 0, 4), 0);
}

TEST_CASE("align.scoring.damage_budget_vs_direct_sum") {
    for (const double delta : {0.01, 0.05, 0.3, 0.5, 0.9}) {
        for (const double fnr : {0.04, 0.01, 0.001}) {
            const DamageBudget budget(delta, fnr, 150);
            int prev = 0;
            for (int m = 0; m <= 200; ++m) {  // m > 150 exercises the on-demand path
                const int d = budget.d_max(m);
                REQUIRE(d >= 0);
                REQUIRE(d <= m);
                // d is the smallest x with P(X > x) < fnr; allow a 1e-12 relative tie band.
                const long double tail_d = binomial_tail(m, delta, d);
                CHECK(tail_d < fnr * (1 + 1e-12));
                if (d > 0) CHECK(binomial_tail(m, delta, d - 1) >= fnr * (1 - 1e-12));
                CHECK(d >= prev);  // non-decreasing in m
                prev = d;
            }
        }
    }
    // Hand values: Binomial(10, 0.3): P(X > 6) = 0.0106, P(X > 7) = 0.0016.
    CHECK_EQ(DamageBudget(0.3, 0.01, 20).d_max(10), 7);
    CHECK_EQ(DamageBudget(0.3, 0.011, 20).d_max(10), 6);
    // Binomial(4, 0.3): P(X > 3) = 0.0081 < 0.01 <= P(X > 2) = 0.0837.
    CHECK_EQ(DamageBudget(0.3, 0.01, 20).d_max(4), 3);
    CHECK_EQ(DamageBudget(0.3, 0.01, 20).d_max(0), 0);
    CHECK_EQ(DamageBudget(0.0, 0.01, 20).d_max(10), 0);
    CHECK_EQ(DamageBudget(1.0, 0.01, 20).d_max(10), 10);
    // fnr <= 0 (fixed -n INT) falls back to bwa's default -n 0.04.
    CHECK_EQ(DamageBudget(0.3, -1.0, 50).d_max(37), DamageBudget(0.3, DamageBudget::kDefaultFnr, 50).d_max(37));
}

TEST_CASE("align.scoring.damage_budget_large_m") {
    // Long alignments: no overflow or underflow, and close to the normal approximation.
    const DamageBudget budget(0.3, 0.01, 0);
    int prev = 0;
    for (const int m : {500, 1000, 5000, 20000, 100000}) {
        const int d = budget.d_max(m);
        const double mean = 0.3 * m, sd = std::sqrt(m * 0.3 * 0.7);
        CHECK(d > mean + 2.0 * sd);
        CHECK(d < mean + 2.7 * sd);
        CHECK(d >= prev);
        prev = d;
    }
}

TEST_CASE("align.scoring.score_and_diffs") {
    ScoringParams p;
    DiffCounts d;
    d.n_mm_other = 2;
    d.n_damage = 3;
    d.n_damageable = 7;
    d.n_gapo = 1;
    d.n_gape = 2;
    CHECK_EQ(dna_score(d, p), 2 * 30 + 3 * 5 + 110 + 2 * 40);
    CHECK_EQ(dna_diffs(d, p), 2 + 1 + 2);
    CHECK_EQ(d.mismatches(), 5);
    CHECK_EQ(d.gap_bases(), 3);
    p.gape_mode = false;
    CHECK_EQ(dna_diffs(d, p), 2 + 1);
    p.bwa_compat = true;
    p.s_dmg = 30;
    CHECK_EQ(dna_diffs(d, p), 2 + 3 + 1);
    CHECK_EQ(dna_score(d, p), 5 * 30 + 110 + 80);
}

TEST_CASE("align.scoring.accept_truth_table") {
    const DamageBudget budget(0.3, 0.01, 64);  // d_max(4) = 3, d_max(10) = 7
    ScoringParams p;
    auto counts = [](int other, int damage, int damageable, int go, int ge) {
        DiffCounts d;
        d.n_mm_other = other;
        d.n_damage = damage;
        d.n_damageable = damageable;
        d.n_gapo = go;
        d.n_gape = ge;
        return d;
    };
    struct Row {
        DiffCounts d;
        int max_diff;
        bool gape_mode, compat, expected;
    };
    const std::vector<Row> rows = {
        // rule (a): everything (damage included) within max_diff
        {counts(1, 2, 2, 0, 0), 3, true, false, true},
        {counts(1, 2, 2, 0, 0), 3, true, true, true},
        {counts(0, 0, 0, 1, 2), 3, true, true, true},
        {counts(0, 0, 0, 1, 3), 3, true, true, false},   // GAPE: extensions count
        {counts(0, 0, 0, 1, 3), 3, false, true, true},   // -e: they do not
        {counts(3, 0, 0, 0, 0), 3, true, true, true},
        {counts(4, 0, 0, 0, 0), 3, true, false, false},  // too many non-damage differences
        // rule (b): damage beyond max_diff but plausible under the binomial
        {counts(0, 7, 10, 0, 0), 3, true, false, true},
        {counts(0, 8, 10, 0, 0), 3, true, false, false},  // d_max(10) = 7
        {counts(3, 7, 10, 0, 0), 3, true, false, true},
        {counts(2, 7, 10, 1, 0), 3, true, false, true},
        {counts(2, 7, 10, 1, 1), 3, true, false, false},  // other = 4 > 3
        {counts(2, 7, 10, 1, 1), 3, false, false, true},  // -e: other = 3
        {counts(0, 4, 4, 0, 0), 3, true, false, false},   // d_max(4) = 3
        {counts(0, 3, 4, 0, 0), 3, true, false, true},
        // bwa_compat disables rule (b)
        {counts(0, 7, 10, 0, 0), 3, true, true, false},
        {counts(0, 4, 4, 0, 0), 3, true, true, false},
        // max_diff 0
        {counts(0, 0, 5, 0, 0), 0, true, true, true},
        {counts(0, 1, 5, 0, 0), 0, true, true, false},
        {counts(0, 1, 5, 0, 0), 0, true, false, true},  // d_max(5) >= 1
    };
    for (size_t i = 0; i < rows.size(); ++i) {
        const Row& r = rows[i];
        p.gape_mode = r.gape_mode;
        p.bwa_compat = r.compat;
        if (accept(r.d, r.max_diff, budget, p) != r.expected)
            brewery_test::record_failure(__FILE__, __LINE__, "accept() row " + std::to_string(i));
    }
}

TEST_CASE("align.scoring.ry_budget") {
    ScoringParams p;
    DiffCounts d;
    d.n_mm_other = 3;  // one transversion, two non-damage transitions
    d.n_tv = 1;
    d.n_damage = 4;
    d.n_damageable = 10;
    d.n_gapo = 1;
    d.n_gape = 1;
    CHECK_EQ(ry_diffs(d, p), 1 + 1 + 1);
    p.gape_mode = false;
    CHECK_EQ(ry_diffs(d, p), 1 + 1);
    p.gape_mode = true;

    // accept() adds the RY budget to both rules: rule (b) takes d (other = 5 <= 5, d_max(10) = 7).
    const DamageBudget budget(0.3, 0.01, 64);
    CHECK(accept(d, 5, budget, p));
    CHECK(accept(d, 5, budget, p, 3));
    CHECK(!accept(d, 5, budget, p, 2));
    d.n_damage = 0;  // rule (a): 5 differences
    CHECK(accept(d, 5, budget, p, 3));
    CHECK(!accept(d, 5, budget, p, 2));

    // k_RY = bwa_cal_maxdiff(len, E, fnr) capped at D; --ry-maxdiff wins; --bwa-compat keeps D.
    AlnOptions opt = options_with_n(0.01);
    for (const int len : {20, 30, 50, 100, 150, 300}) {
        const int D = max_diff_for_length(len, opt);
        opt.ry_err = 0.02;  // bwa's own rate: the old exhaustive budget
        CHECK_EQ(ry_max_diff_for_length(len, opt, D), D);
        opt.ry_err = 0.005;
        CHECK_EQ(ry_max_diff_for_length(len, opt, D), std::min(D, bwa_cal_maxdiff(len, 0.005, static_cast<float>(0.01))));
        CHECK(ry_max_diff_for_length(len, opt, D) <= D);
        opt.ry_max_diff = 1;
        CHECK_EQ(ry_max_diff_for_length(len, opt, D), 1);
        CHECK_EQ(ry_max_diff_for_length(len, opt, 0), 0);  // never above D
        opt.ry_max_diff = -1;
        opt.ry_err = -1.0;  // unset: the default rate, or D with --bwa-compat
        CHECK_EQ(ry_max_diff_for_length(len, opt, D),
                 std::min(D, bwa_cal_maxdiff(len, AlnOptions::kDefaultRyErr, static_cast<float>(0.01))));
        opt.bwa_compat = true;
        CHECK_EQ(ry_max_diff_for_length(len, opt, D), D);
        opt.ry_err = 0.005;  // an explicit budget applies with --bwa-compat too
        CHECK_EQ(ry_max_diff_for_length(len, opt, D), std::min(D, bwa_cal_maxdiff(len, 0.005, static_cast<float>(0.01))));
        opt.bwa_compat = false;
    }
    CHECK_EQ(bwa_cal_maxdiff(100, 0.005, static_cast<float>(0.01)), 3);
    CHECK_EQ(bwa_cal_maxdiff(30, 0.005, static_cast<float>(0.01)), 2);
    // An integer -n has no probability: the rate uses bwa aln's default -n 0.04, as rule (b).
    AlnOptions fixed;
    fixed.fnr = -1.0;
    fixed.max_diff = 5;
    fixed.ry_err = 0.005;
    CHECK_EQ(ry_max_diff_for_length(100, fixed, 5), bwa_cal_maxdiff(100, 0.005, static_cast<float>(0.04)));
}

TEST_CASE("align.scoring.half_binomial_tail_vs_direct_sum") {
    for (const int n : {0, 1, 2, 7, 30, 100, 512, 513, 700}) {  // n > 512: the on-demand path
        for (int k = -1; k <= n + 1; ++k) {
            const double got = log10_half_binomial_tail(n, k);
            if (k <= 0) {
                CHECK_EQ(got, 0.0);
                continue;
            }
            if (k > n) {
                CHECK(std::isinf(got) && got < 0);
                continue;
            }
            // Direct sum in log space: log10 sum_{j >= k} C(n, j) 2^-n.
            long double s = 0.0L, mx = -1e300L;
            std::vector<long double> terms;
            for (int j = k; j <= n; ++j) {
                const long double t = (std::lgamma(n + 1.0L) - std::lgamma(j + 1.0L) - std::lgamma(n - j + 1.0L)) /
                                          std::log(10.0L) -
                                      n * std::log10(2.0L);
                terms.push_back(t);
                mx = std::max(mx, t);
            }
            for (const long double t : terms) s += std::pow(10.0L, t - mx);
            const double want = static_cast<double>(mx + std::log10(s));
            CHECK(std::fabs(got - want) < 1e-9 * std::max(1.0, std::fabs(want)));
        }
    }
    // Hand values: P(Bin(4, 1/2) >= 3) = 5/16; P(Bin(10, 1/2) >= 10) = 2^-10.
    CHECK(std::fabs(log10_half_binomial_tail(4, 3) - std::log10(5.0 / 16)) < 1e-12);
    CHECK(std::fabs(log10_half_binomial_tail(10, 10) + 10 * std::log10(2.0)) < 1e-12);
}

TEST_CASE("align.scoring.damage_rule") {
    const DamageBudget budget(0.3, 0.01, 64);  // d_max(10) = 7
    // Implicit, from the budget alone: d <= d_max(m), as before the calibration knobs.
    for (int m = 0; m <= 40; ++m)
        for (int d = 0; d <= m; ++d) CHECK_EQ(DamageRule(budget).ok(d, m), d <= budget.d_max(m));
    CHECK(!DamageRule().enabled());
    CHECK(!DamageRule().ok(0, 10));

    DamageRule off(budget);
    off.disable();
    CHECK(!off.ok(0, 10));

    DamageRule info(budget);
    info.set_min_informative(4);
    CHECK(info.ok(6, 10));   // m - d = 4
    CHECK(!info.ok(7, 10));  // m - d = 3
    CHECK_EQ(info.ok(8, 12), 8 <= budget.d_max(12));  // m - d = 4: only d_max decides

    // The chance test: 20 C/G and 20 A/T read bases, N = 3 RY-identical loci, alpha 0.01.
    // log10 chance(d, m) = log10 3 + log10 P(B_20 >= m - d) + log10 P(B_20 <= d).
    DamageRule chance(budget);
    chance.set_chance_test(20, 20, 3, 0.01);
    for (int m = 0; m <= 30; ++m) {
        for (int d = 0; d <= std::min(m, 20); ++d) {
            const double lc = std::log10(3.0) + log10_half_binomial_tail(20, m - d) + log10_half_binomial_tail(20, 20 - d);
            const double got = chance.log10_chance(d, m);
            CHECK(std::isinf(lc) ? got == lc : std::fabs(got - lc) < 1e-12);  // -inf: m - d > 20
            CHECK_EQ(chance.ok(d, m), d <= budget.d_max(m) && lc <= -2.0 + 1e-9);
        }
    }
    // N = 0 counts as 1 (the alignment's own locus need not be RY-identical).
    DamageRule n0(budget), n1(budget);
    n0.set_chance_test(20, 20, 0, 0.01);
    n1.set_chance_test(20, 20, 1, 0.01);
    CHECK_EQ(n0.log10_chance(3, 15), n1.log10_chance(3, 15));
    // alpha 0: no test, but log10_chance stays available for --dmg-mapq.
    DamageRule mapq_only(budget);
    mapq_only.set_composition(20, 20, 3);
    CHECK(mapq_only.ok(7, 10));
    CHECK(std::fabs(mapq_only.log10_chance(7, 10) - chance.log10_chance(7, 10)) < 1e-12);

    // Monotone (the banded DP's dominance): ok(d, m) implies ok(d', m') for d' <= d, m' >= m.
    DamageRule all(budget);
    all.set_min_informative(3);
    all.set_chance_test(17, 25, 40, 0.05);
    for (int m = 0; m <= 45; ++m)
        for (int d = 0; d <= m; ++d) {
            if (!all.ok(d, m)) continue;
            for (int m2 = m; m2 <= 45; ++m2)
                for (int d2 = 0; d2 <= d; ++d2) CHECK(all.ok(d2, m2));
        }
}

TEST_CASE("align.scoring.chance_mapq") {
    CHECK_EQ(chance_mapq(-100.0), 60);
    CHECK_EQ(chance_mapq(-6.0), 60);                           // 1 - exp(-1e-6): phred 60
    CHECK_EQ(chance_mapq(-3.0), 30);                           // ~1e-3
    CHECK_EQ(chance_mapq(-1.0), static_cast<int>(std::round(-10 * std::log10(-std::expm1(-0.1)))));  // 10
    CHECK_EQ(chance_mapq(0.0), 2);                             // 1 - e^-1 = 0.632
    CHECK_EQ(chance_mapq(2.0), 0);                             // N p = 100: certain
    for (double x = -8.0; x < 3.0; x += 0.01) CHECK(chance_mapq(x) >= chance_mapq(x + 0.01));
}

TEST_CASE("align.scoring.accept_with_damage_rule") {
    const DamageBudget budget(0.3, 0.01, 64);
    ScoringParams p;
    DiffCounts d;
    d.n_mm_other = 1;
    d.n_damage = 6;
    d.n_damageable = 10;  // rule (b) only with max_diff 3; m - d = 4
    DamageRule rule(budget);
    CHECK(accept(d, 3, rule, p));
    rule.set_min_informative(5);
    CHECK(!accept(d, 3, rule, p));
    CHECK(!accept_rule_a(d, 3, p));
    // Rule (a) does not depend on the damage rule.
    d.n_damage = 2;
    CHECK(accept(d, 3, rule, p));
    CHECK(accept_rule_a(d, 3, p));
    rule.disable();
    CHECK(accept(d, 3, rule, p));
    d.n_tv = 1;  // the RY budget applies to rule (a) too
    CHECK(!accept_rule_a(d, 3, p, 0));
    CHECK(!accept(d, 3, rule, p, 0));
    CHECK(accept_rule_a(d, 3, p, 1));
}

TEST_CASE("align.verify.rule_b_threshold_is_bwas_float") {
    // Rule (b)'s threshold from -n is the C float bwa (and the oracle, ORACLE.md §2.5) holds: at
    // -n 0.001 and delta 0.1, P(Bin(3, 0.1) > 2) = 1.0000000000000002e-3 is not below the double
    // 0.001 but is below (float)0.001 = 0.0010000000475, so d_max(3) is 2, not 3 (fuzz round 50080).
    AlnOptions o;
    o.fnr = 0.001;
    CHECK_EQ(rule_b_fnr(o), static_cast<double>(static_cast<float>(0.001)));
    CHECK_EQ(DamageBudget(0.1, rule_b_fnr(o), 8).d_max(3), 2);
    CHECK_EQ(DamageBudget(0.1, 0.001, 8).d_max(3), 3);
    o.dmg_fnr = 0.001;  // --dmg-fnr is used as given
    CHECK_EQ(rule_b_fnr(o), 0.001);
    o.dmg_fnr = -1.0;
    o.fnr = -1.0;  // integer -n
    CHECK_EQ(rule_b_fnr(o), DamageBudget::kDefaultFnr);
}

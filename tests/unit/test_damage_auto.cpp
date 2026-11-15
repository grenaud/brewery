// --damage auto / auto-const (align/damage_auto.hpp): the informative-read filter, the iteration
// logic on a fake aligner with a known fixed point (convergence, wrap-around over a small input,
// fallback, the iteration cap, --damage-est-max, the coarse first iteration, the reuse of the converged
// iteration), Engine::restart_with_damage against a fresh engine
// (singles and pairs, constant and positional), the estimate on synthetic reads with a known
// constant rate (both rules, threads), the per-distance site counts from CIGAR + MD (against an
// independent count in read orientation), the maximum-likelihood fit of the positional curve on
// synthetic counts, and the positional estimate on synthetic reads with a known curve.
#include "test.hpp"

#include "align/banded.hpp"
#include "align/damage_auto.hpp"
#include "align/engine.hpp"
#include "index/ry_index.hpp"
#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace brewery;
using brewery_test::TempDir;

namespace {

/// The options of --damage auto-const.
DamageAutoOptions constant_auto() {
    DamageAutoOptions o;
    o.model = DamageAutoOptions::Model::Constant;
    return o;
}

AlnResult informative_hit(int d, int m) {
    AlnResult a;
    a.mapped = true;
    a.xt = 'U';
    a.x0 = 1;
    a.mapq = 37;
    a.n_damage = d;
    a.n_damageable = m;
    return a;
}

/// A fake aligner: every read is informative with 1000 sites and round(1000 F(rate)) events,
/// F(x) = target + slope (x - target), so the estimate's fixed point is `target`. Unit ids >= `dead`
/// are unmapped. Records every rate it is restarted with. Every result is tagged with its unit
/// (r1.pos = id) and the rate it was aligned at (r1.x1 = round(1e4 rate)).
class FakeAligner final : public Aligner {
public:
    FakeAligner(double target, double slope, uint64_t dead = UINT64_MAX) : target_(target), slope_(slope), dead_(dead) {}
    const std::vector<RefSeq>& references() const override { return refs_; }
    void align_batch(const std::vector<ReadUnit>& units, std::vector<UnitResult>& results) override {
        results.assign(units.size(), UnitResult{});
        chunks.emplace_back(units.empty() ? UINT64_MAX : units.front().id, units.size());
        const double f = target_ + slope_ * (rate_ - target_);
        for (size_t i = 0; i < units.size(); ++i) {
            aligned.push_back(units[i].id);
            if (units[i].id < dead_) results[i].r1 = informative_hit(static_cast<int>(std::lround(1000.0 * f)), 1000);
            results[i].r1.pos = static_cast<int64_t>(units[i].id);
            results[i].r1.x1 = static_cast<int>(std::lround(1e4 * rate_));
            if (units[i].id >= dead_) continue;
            if (units[i].paired) results[i].r2 = results[i].r1;
        }
    }
    void count_statistics(bool on) override {
        if (on == counting_) throw std::logic_error("FakeAligner: count_statistics not toggled");
        counting_ = on;
        stats_off_calls += !on;
    }
    void restart_with_damage(double delta, double decay, double, bool) override {
        if (decay != 0.0) throw std::logic_error("FakeAligner: constant model only");
        rate_ = delta;
        rates.push_back(delta);
    }
    std::vector<double> rates;
    std::vector<uint64_t> aligned;  ///< unit ids in the order aligned
    std::vector<std::pair<uint64_t, size_t>> chunks;  ///< (first unit id, size) of every align_batch call
    int stats_off_calls = 0;                           ///< count_statistics(false) calls

private:
    std::vector<RefSeq> refs_;
    double target_, slope_;
    uint64_t dead_;
    double rate_ = -1.0;
    bool counting_ = true;
};

/// `n` units in batches of `batch` (ids 0..n-1), served by a BatchSource that counts its calls.
struct Input {
    std::vector<std::vector<ReadUnit>> batches;
    size_t next = 0;
    int calls = 0;
    Input(uint64_t n, size_t batch, bool paired = false) {
        for (uint64_t i = 0; i < n; ++i) {
            if (i % batch == 0) batches.emplace_back();
            ReadUnit u;
            u.id = i;
            u.paired = paired;
            u.r1.name = "r" + std::to_string(i);
            u.r1.seq = "ACGT";
            batches.back().push_back(std::move(u));
        }
    }
    BatchSource source() {
        return [this](std::vector<ReadUnit>& b) {
            ++calls;
            b.clear();
            if (next == batches.size()) return false;
            b = std::move(batches[next++]);
            return true;
        };
    }
};

/// The chain of rates FakeAligner(target, slope) gives: checks every iteration against it.
void check_chain(const DamageEstimate& e, double target, double slope, double tol) {
    double at = 0.3;
    for (size_t i = 0; i < e.iterations.size(); ++i) {
        const DamageIteration& it = e.iterations[i];
        CHECK_EQ(it.aligned_at.end, at);
        CHECK_EQ(it.aligned_at.decay, 0.0);
        const double f = target + slope * (at - target);
        DamageCounts c;
        c.events = static_cast<uint64_t>(std::lround(1000.0 * f));
        c.sites = 1000;
        CHECK_EQ(it.estimate.end, c.rate());
        const bool last = i + 1 == e.iterations.size();
        if (!last) CHECK(std::fabs(it.estimate.end - at) >= tol);
        if (last && e.converged) CHECK(std::fabs(it.estimate.end - at) < tol);
        at = it.estimate.end;
    }
    // Converged: the parameters the last iteration was aligned with (its results are reused).
    if (!e.iterations.empty())
        CHECK(e.params == (e.converged ? e.iterations.back().aligned_at : e.iterations.back().estimate));
}

uint64_t count_units(const std::vector<std::vector<ReadUnit>>& buffered) {
    uint64_t n = 0;
    for (const auto& b : buffered) n += b.size();
    return n;
}

}  // namespace

TEST_CASE("align.damage_auto.informative_reads") {
    DamageAutoOptions o = constant_auto();
    CHECK(damage_informative(informative_hit(3, 30), o));
    AlnResult a = informative_hit(3, 30);
    a.mapped = false;
    CHECK(!damage_informative(a, o));
    a = informative_hit(3, 30);
    a.mapq = 24;
    CHECK(!damage_informative(a, o));
    o.min_mapq = 24;
    CHECK(damage_informative(a, o));
    a = informative_hit(3, 30);
    a.x0 = 2;
    a.xt = 'R';
    CHECK(!damage_informative(a, o));
    a = informative_hit(3, 30);
    a.xt = 'M';  // mate rescue
    CHECK(!damage_informative(a, o));
    a = informative_hit(3, 30);
    a.xt = 'N';  // too many reference Ns
    CHECK(!damage_informative(a, o));
    a = informative_hit(0, 0);
    CHECK(!damage_informative(a, o));  // nothing to count
    a = informative_hit(7, 30);
    a.rule_b_only = true;
    CHECK(damage_informative(a, o));
    o.rule = DamageAutoOptions::Rule::A;
    CHECK(!damage_informative(a, o));

    DamageCounts c;
    o = DamageAutoOptions{};
    CHECK_EQ(c.rate(), -1.0);
    CHECK(c.add(informative_hit(1, 3), o));
    CHECK(!c.add(AlnResult{}, o));
    CHECK_EQ(c.reads, uint64_t{1});
    CHECK_EQ(c.rate(), 0.3333);  // rounded to 1e-4
    UnitResult u;
    u.r1 = informative_hit(2, 7);
    u.r2 = informative_hit(5, 10);
    c.add(u, false, o);
    CHECK_EQ(c.events, uint64_t{3});
    c.add(u, true, o);
    CHECK_EQ(c.reads, uint64_t{4});
    CHECK_EQ(c.events, uint64_t{10});
    CHECK_EQ(c.sites, uint64_t{27});
    DamageCounts all;
    all.add(informative_hit(10, 10), o);
    CHECK_EQ(all.rate(), DamageAutoOptions::kMaxRate);
}

TEST_CASE("align.damage_auto.fixed_point_iteration") {
    // F(x) = 0.1 + 0.5 (x - 0.1): 0.3 -> 0.2 -> 0.15 -> 0.125 -> 0.1125 -> 0.1063 (change < 0.01).
    FakeAligner fa(0.1, 0.5);
    Input in(100000, 3000);
    DamageAutoOptions o = constant_auto();
    o.min_reads = 2000;
    o.chunk_units = 1000;
    std::vector<std::vector<ReadUnit>> buffered;
    const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
    CHECK(e.converged);
    CHECK(!e.fallback);
    CHECK(!e.input_ended);
    REQUIRE_EQ(e.iterations.size(), size_t{5});
    check_chain(e, 0.1, 0.5, o.tol);
    CHECK(std::fabs(e.iterations[0].estimate.end - 0.2) < 1e-9);
    for (const DamageIteration& it : e.iterations) CHECK_EQ(it.counts.reads, uint64_t{2000});
    // The parameters of the last iteration (0.113), within the tolerance of its estimate (0.107):
    // with slope 0.5 within 2 tol of the fixed point.
    CHECK_EQ(e.params.end, e.iterations[4].aligned_at.end);
    CHECK(std::fabs(e.params.end - e.iterations[4].estimate.end) < o.tol);
    CHECK(std::fabs(e.params.end - 0.1) < 2 * o.tol);
    // Restarted at the start rate and after every iteration but the last.
    REQUIRE_EQ(fa.rates.size(), size_t{5});
    CHECK_EQ(fa.rates[0], 0.3);
    CHECK_EQ(fa.rates[4], e.iterations[3].estimate.end);
    // 10,000 units aligned once each, in input order; 4 batches pulled (12,000 units kept).
    CHECK_EQ(e.set_units, uint64_t{10000});
    CHECK_EQ(e.units_aligned, uint64_t{10000});
    CHECK_EQ(e.buffered_units, uint64_t{12000});
    CHECK_EQ(count_units(buffered), uint64_t{12000});
    REQUIRE_EQ(fa.aligned.size(), size_t{10000});
    for (size_t i = 0; i < fa.aligned.size(); ++i) CHECK_EQ(fa.aligned[i], uint64_t{i});
    for (size_t b = 0; b < buffered.size(); ++b)
        for (size_t i = 0; i < buffered[b].size(); ++i) CHECK_EQ(buffered[b][i].id, uint64_t{3000 * b + i});
    CHECK(e.summary().find("(converged after 5 iterations over 10000 read units") != std::string::npos);

    // Pairs count both mates.
    FakeAligner fp(0.1, 0.5);
    Input pin(100000, 3000, true);
    std::vector<std::vector<ReadUnit>> pbuf;
    const DamageEstimate pe = estimate_damage(fp, o, pin.source(), pbuf);
    CHECK_EQ(pe.iterations.size(), size_t{5});
    CHECK_EQ(pe.set_units, uint64_t{5000});
    CHECK_EQ(pe.iterations[0].counts.reads, uint64_t{2000});
}

TEST_CASE("align.damage_auto.independent_of_batch_size") {
    // The sub-chunks lie at fixed positions of the estimation set, across the input batches: the
    // same chunks (and so the same estimate) whatever --batch-size, also when the set wraps around
    // and when --damage-est-max ends inside a batch. Regression: the sub-chunks used to stop at
    // every batch end, so the estimate on real data changed with --batch-size.
    for (const uint64_t max_units : {uint64_t{1000000}, uint64_t{2500}}) {
        for (const uint64_t n : {uint64_t{30000}, uint64_t{2900}}) {
            std::vector<std::pair<uint64_t, size_t>> ref_chunks;
            double ref_delta = -1.0;
            for (const size_t batch : {size_t{3000}, size_t{777}, size_t{1000}, size_t{1}, size_t{100000}}) {
                FakeAligner fa(0.1, 0.5, n * 2 / 3);  // the last third is uninformative
                Input in(n, batch);
                DamageAutoOptions o = constant_auto();
                o.min_reads = 700;
                o.chunk_units = 256;
                o.max_units = max_units;
                std::vector<std::vector<ReadUnit>> buffered;
                const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
                CHECK(!e.fallback);
                if (ref_delta < 0.0) {
                    ref_chunks = fa.chunks;
                    ref_delta = e.params.end;
                    for (size_t k = 0; k + 1 < fa.chunks.size(); ++k)
                        CHECK(fa.chunks[k].second == o.chunk_units ||
                              fa.chunks[k].first + fa.chunks[k].second == std::min(n, max_units));
                } else {
                    CHECK(fa.chunks == ref_chunks);
                    CHECK_EQ(e.params.end, ref_delta);
                }
                // Every pulled unit is kept once, in input order.
                uint64_t id = 0;
                for (const auto& b : buffered)
                    for (const ReadUnit& u : b) CHECK_EQ(u.id, id++);
                CHECK(id >= std::min(n, e.set_units));
            }
        }
    }
}

TEST_CASE("align.damage_auto.small_input_wraps_around") {
    // 700 units, 500 informative reads per iteration: the iterations walk the input again from its
    // start; no unit is counted twice within one iteration.
    FakeAligner fa(0.05, 0.5);
    Input in(700, 256);
    DamageAutoOptions o = constant_auto();
    o.min_reads = 500;
    o.chunk_units = 100;
    std::vector<std::vector<ReadUnit>> buffered;
    const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
    CHECK(e.converged);
    CHECK(e.input_ended);
    CHECK_EQ(e.set_units, uint64_t{700});
    CHECK_EQ(count_units(buffered), uint64_t{700});
    CHECK_EQ(e.iterations.size(), size_t{5});  // 0.3 -> .175 -> .113 -> .082 -> .066 -> .058
    check_chain(e, 0.05, 0.5, o.tol);
    // Ids in the order aligned: 0..699, 0..699, ... (cyclic), and each iteration's units are distinct.
    for (size_t i = 0; i < fa.aligned.size(); ++i) CHECK_EQ(fa.aligned[i], uint64_t{i % 700});
    for (const DamageIteration& it : e.iterations) CHECK(it.units <= 700);
    CHECK_EQ(e.units_aligned, uint64_t{fa.aligned.size()});
}

/// Checks e.reuse against the units of e's last iteration: every kept result is that of its own
/// estimation-set position (r1.pos), aligned at e.params (r1.x1); no other position has one.
void check_reuse(const DamageEstimate& e) {
    REQUIRE(e.converged);
    REQUIRE(!e.iterations.empty());
    CHECK_EQ(uint64_t{e.reuse.size()}, e.iterations.back().units);
    uint64_t n = 0;
    for (uint64_t pos = 0; pos < e.set_units + 10; ++pos) {
        const int64_t i = e.reuse_index(pos);
        if (i < 0) continue;
        ++n;
        CHECK(pos < e.set_units);
        CHECK_EQ(e.reuse[static_cast<size_t>(i)].r1.pos, static_cast<int64_t>(pos));
        CHECK_EQ(e.reuse[static_cast<size_t>(i)].r1.x1, static_cast<int>(std::lround(1e4 * e.params.end)));
    }
    CHECK_EQ(n, e.reused_units());
}

TEST_CASE("align.damage_auto.first_reads") {
    DamageAutoOptions o;  // positional: 10,000 per iteration, the first 2,000
    CHECK_EQ(o.reads(), uint64_t{10000});
    CHECK_EQ(o.first(), uint64_t{2000});
    CHECK(o.coarse_first());
    o.min_reads = 50000;
    CHECK_EQ(o.first(), uint64_t{10000});
    o.min_reads = 1500;
    CHECK_EQ(o.first(), uint64_t{1500});  // at least kMinFirstReads, at most reads()
    CHECK(!o.coarse_first());
    o.min_reads = 0;
    o.first_reads = 0;
    CHECK_EQ(o.first(), uint64_t{10000});
    CHECK(!o.coarse_first());
    o.first_reads = 700;
    CHECK_EQ(o.first(), uint64_t{700});
    o.first_reads = 20000;
    CHECK_EQ(o.first(), uint64_t{10000});
    CHECK(!constant_auto().coarse_first());  // 2,000 per iteration: no coarse iteration by default
}

TEST_CASE("align.damage_auto.coarse_first_iteration") {
    DamageAutoOptions o = constant_auto();
    o.min_reads = 2000;
    o.first_reads = 500;
    o.chunk_units = 100;
    {
        // The fixed point is the provisional rate: the coarse iteration's estimate is within the
        // tolerance but is not accepted; the full iteration that follows is, and is reused.
        FakeAligner fa(0.3, 0.5);
        Input in(100000, 3000);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(e.converged);
        REQUIRE_EQ(e.iterations.size(), size_t{2});
        CHECK(e.iterations[0].coarse);
        CHECK_EQ(e.iterations[0].counts.reads, uint64_t{500});
        CHECK_EQ(e.iterations[0].units, uint64_t{500});
        CHECK(!e.iterations[1].coarse);
        CHECK_EQ(e.iterations[1].counts.reads, uint64_t{2000});
        CHECK_EQ(e.params.end, 0.3);
        CHECK_EQ(e.reuse_from, uint64_t{500});
        check_reuse(e);
        // Without the coarse iteration the first one converges at once.
        DamageAutoOptions full = o;
        full.first_reads = 0;
        FakeAligner fb(0.3, 0.5);
        Input in2(100000, 3000);
        std::vector<std::vector<ReadUnit>> b2;
        const DamageEstimate f = estimate_damage(fb, full, in2.source(), b2);
        CHECK(f.converged);
        REQUIRE_EQ(f.iterations.size(), size_t{1});
        CHECK(!f.iterations[0].coarse);
        CHECK_EQ(f.reuse_from, uint64_t{0});
        check_reuse(f);
    }
    {
        // A coarse chain: 0.3 -> (coarse) 0.2 -> 0.15 -> ... as without it, one more iteration.
        FakeAligner fa(0.1, 0.5);
        Input in(100000, 3000);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(e.converged);
        CHECK_EQ(e.iterations.size(), size_t{5});
        check_chain(e, 0.1, 0.5, o.tol);
        check_reuse(e);
        CHECK_EQ(e.units_aligned, uint64_t{500 + 4 * 2000});
    }
    {
        // The iteration cap at the coarse iteration: never its estimate (fallback), no reuse.
        DamageAutoOptions m = o;
        m.max_iterations = 1;
        FakeAligner fa(0.1, 0.5);
        Input in(100000, 3000);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, m, in.source(), buffered);
        CHECK(!e.converged);
        CHECK(e.fallback);
        REQUIRE_EQ(e.iterations.size(), size_t{1});
        CHECK_EQ(e.params.end, o.start);
        CHECK(e.reuse.empty());
        // ... and at the first full iteration: its estimate, not converged.
        m.max_iterations = 2;
        FakeAligner fb(0.1, 0.5);
        Input in2(100000, 3000);
        std::vector<std::vector<ReadUnit>> b2;
        const DamageEstimate f = estimate_damage(fb, m, in2.source(), b2);
        CHECK(!f.converged);
        CHECK(!f.fallback);
        REQUIRE_EQ(f.iterations.size(), size_t{2});
        CHECK(f.params == f.iterations[1].estimate);
        CHECK(f.reuse.empty());
    }
    {
        // 1,200 informative reads in 1,500 units: at the coarse iteration's rate (500 in 500) the whole
        // input holds fewer than 2,000, so there is no coarse iteration: the first one goes on as a full
        // one at the provisional rate, one pass, too few: the fallback, at the cost of one pass as
        // without the coarse iteration (not the coarse iteration plus a pass).
        FakeAligner fa(0.1, 0.5, 1200);
        Input in(1500, 256);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(!e.converged);
        CHECK(e.fallback);
        CHECK(!e.too_few);
        CHECK(e.iterations.empty());
        CHECK_EQ(e.params.end, o.start);
        CHECK(e.reuse.empty());
        CHECK_EQ(e.partial.reads, uint64_t{1200});
        CHECK_EQ(e.units_aligned, uint64_t{1500});
        CHECK(fa.rates.size() == 1);  // only the provisional rate
        CHECK(e.summary().find("fallback rate 0.3000") != std::string::npos);
        // Also when the set is cut by --damage-est-max (1,000 units, all informative).
        DamageAutoOptions m = o;
        m.max_units = 1000;
        FakeAligner fb(0.1, 0.5);
        Input in2(100000, 256);
        std::vector<std::vector<ReadUnit>> b2;
        const DamageEstimate f = estimate_damage(fb, m, in2.source(), b2);
        CHECK(f.fallback);
        CHECK(f.iterations.empty());
        CHECK_EQ(f.units_aligned, uint64_t{1000});
        CHECK_EQ(f.buffered_units, uint64_t{1024});  // 4 input batches of 256
        // ... and when the set has exactly what a full iteration needs: the coarse iteration, then
        // a full one over the next 2,000 units (wrapping around the 2,000-unit set).
        FakeAligner fc(0.3, 0.5);
        Input in3(2000, 256);
        std::vector<std::vector<ReadUnit>> b3;
        const DamageEstimate g = estimate_damage(fc, o, in3.source(), b3);
        CHECK(g.converged);
        REQUIRE_EQ(g.iterations.size(), size_t{2});
        CHECK(g.iterations[0].coarse);
        CHECK_EQ(g.units_aligned, uint64_t{2500});
        check_reuse(g);
        CHECK(g.summary().find("after 2 iterations, the first coarse, over 2000 read units") != std::string::npos);
    }
    {
        // 1,800 informative reads in 2,500 units: at the coarse iteration's rate (500 in 500) the input
        // would hold 2,500 > 2,000, so the coarse iteration is kept; the full one then cannot complete
        // (a whole pass, 1,800): the provisional rate (fallback), never the coarse estimate.
        FakeAligner fa(0.1, 0.5, 1800);
        Input in(2500, 256);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(!e.converged);
        CHECK(e.fallback);
        CHECK(!e.too_few);
        REQUIRE_EQ(e.iterations.size(), size_t{1});
        CHECK(e.iterations[0].coarse);
        CHECK_EQ(e.params.end, o.start);
        CHECK(e.reuse.empty());
        CHECK_EQ(e.partial.reads, uint64_t{1800});
        CHECK_EQ(e.units_aligned, uint64_t{500 + 2500});
        CHECK(e.summary().find("fallback rate 0.3000") != std::string::npos);
    }
    {
        // 300 informative reads: not even the coarse iteration, the fallback.
        FakeAligner fa(0.1, 0.5, 300);
        Input in(1500, 256);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(e.fallback);
        CHECK(!e.too_few);
        CHECK(e.iterations.empty());
        CHECK_EQ(e.params.end, o.start);
    }
}

TEST_CASE("align.damage_auto.reuses_the_converged_iteration") {
    DamageAutoOptions o = constant_auto();
    o.min_reads = 2000;
    o.chunk_units = 1000;
    {
        // 0.3 -> 0.2 -> 0.15 -> 0.125 -> 0.113 (-> 0.107, converged): units 8000..9999 aligned at 0.113.
        FakeAligner fa(0.1, 0.5);
        Input in(100000, 3000);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK_EQ(e.params.end, 0.113);
        CHECK_EQ(e.reuse_from, uint64_t{8000});
        check_reuse(e);
        CHECK_EQ(e.reuse_index(7999), int64_t{-1});
        CHECK_EQ(e.reuse_index(8000), int64_t{0});
        CHECK_EQ(e.reuse_index(9999), int64_t{1999});
        CHECK_EQ(e.reuse_index(10000), int64_t{-1});  // beyond the set (buffered, not aligned)
    }
    {
        // A small input: the last iteration wraps around the set.
        FakeAligner fa(0.05, 0.5);
        Input in(700, 256);
        DamageAutoOptions s = o;
        s.min_reads = 500;
        s.chunk_units = 100;
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, s, in.source(), buffered);
        CHECK(e.input_ended);
        check_reuse(e);
        CHECK(e.reuse_from + e.reuse.size() > e.set_units);  // wrapped
    }
    {
        // Pairs depend on their batch (insert size): never reused.
        FakeAligner fa(0.1, 0.5);
        Input in(100000, 3000, true);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(e.converged);
        CHECK(e.reuse.empty());
        CHECK_EQ(e.reuse_index(0), int64_t{-1});
    }
    for (const uint64_t pair_id : {uint64_t{100}, uint64_t{9000}}) {
        // Mixed input: the pairs are never kept, the unpaired units are. In an iteration that may be
        // reused the pairs are aligned on their own, without statistics, with the same results.
        FakeAligner fa(0.1, 0.5);
        Input in(100000, 3000);
        in.batches[pair_id / 3000][pair_id % 3000].paired = true;
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(e.converged);
        CHECK_EQ(e.params.end, 0.113);
        CHECK_EQ(e.reuse_from, uint64_t{8000});
        REQUIRE_EQ(e.reuse.size(), size_t{2000});
        CHECK_EQ(e.reused_units(), static_cast<uint64_t>(pair_id == 9000 ? 1999 : 2000));
        CHECK_EQ(e.reuse_index(pair_id), int64_t{-1});
        CHECK_EQ(e.reuse_index(9001), int64_t{1001});
        CHECK_EQ(fa.stats_off_calls, 1);  // every full iteration may be reused until it is done
        if (pair_id == 9000) {  // the chunk 9000..9999: the pair alone, after the 999 others
            const auto it = std::find(fa.chunks.begin(), fa.chunks.end(), std::make_pair(uint64_t{9000}, size_t{1}));
            REQUIRE(it != fa.chunks.end());
            CHECK(*(it - 1) == std::make_pair(uint64_t{9001}, size_t{999}));
        }
    }
    {
        // Not converged (the iteration cap) or reuse off: nothing kept.
        DamageAutoOptions m = o;
        m.max_iterations = 3;
        FakeAligner fa(0.1, 0.5);
        Input in(100000, 3000);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, m, in.source(), buffered);
        CHECK(!e.converged);
        CHECK(e.reuse.empty());
        DamageAutoOptions r = o;
        r.reuse = false;
        FakeAligner fb(0.1, 0.5);
        Input in2(100000, 3000);
        std::vector<std::vector<ReadUnit>> b2;
        const DamageEstimate f = estimate_damage(fb, r, in2.source(), b2);
        CHECK(f.converged);
        CHECK(f.reuse.empty());
        CHECK_EQ(f.params.end, 0.113);
    }
}

TEST_CASE("align.damage_auto.fallback_and_limits") {
    DamageAutoOptions o = constant_auto();
    o.min_reads = 500;
    o.chunk_units = 64;
    {
        // 300 informative reads in the whole input: no iteration, the fallback rate.
        FakeAligner fa(0.05, 0.5, 300);
        Input in(1000, 128);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(e.fallback);
        CHECK(!e.converged);
        CHECK(e.iterations.empty());
        CHECK_EQ(e.params.end, o.start);
        CHECK_EQ(e.params.decay, 0.0);
        CHECK_EQ(e.partial.reads, uint64_t{300});
        CHECK_EQ(fa.aligned.size(), size_t{1000});  // one pass only
        CHECK_EQ(count_units(buffered), uint64_t{1000});
        CHECK(e.summary().find("--damage auto-const: fallback rate 0.3000") != std::string::npos);
    }
    {
        // Empty input.
        FakeAligner fa(0.05, 0.5);
        Input in(0, 128);
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
        CHECK(e.fallback);
        CHECK(e.input_ended);
        CHECK(buffered.empty());
        CHECK(fa.aligned.empty());
    }
    {
        // --damage-est-max 1000 inside a batch of 768: the set is the first 1000 units; the rest of
        // the second batch is kept for the output, and no third batch is pulled.
        FakeAligner fa(0.05, 0.5);
        Input in(5000, 768);
        DamageAutoOptions m = o;
        m.max_units = 1000;
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, m, in.source(), buffered);
        CHECK(e.converged);
        CHECK(!e.input_ended);
        CHECK_EQ(e.set_units, uint64_t{1000});
        CHECK_EQ(count_units(buffered), uint64_t{1536});
        CHECK_EQ(in.calls, 2);
        for (const uint64_t id : fa.aligned) CHECK(id < 1000);
    }
    {
        // Slow convergence (slope 0.95) stops at the iteration cap with the last estimate.
        FakeAligner fa(0.05, 0.95);
        Input in(100000, 4096);
        DamageAutoOptions m = o;
        m.max_iterations = 4;
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate e = estimate_damage(fa, m, in.source(), buffered);
        CHECK(!e.converged);
        CHECK(!e.fallback);
        CHECK_EQ(e.iterations.size(), size_t{4});
        check_chain(e, 0.05, 0.95, m.tol);
        CHECK(e.summary().find("not converged") != std::string::npos);
    }
    {
        DamageAutoOptions bad = o;
        bad.tol = 0.0;
        FakeAligner fa(0.05, 0.5);
        Input in(10, 4);
        std::vector<std::vector<ReadUnit>> buffered;
        CHECK_THROWS_AS(estimate_damage(fa, bad, in.source(), buffered), Error);
    }
}

// ---- the engine --------------------------------------------------------------------------------

namespace {

std::string random_dna(std::mt19937& rng, size_t n) {
    static const char kBases[] = "ACGT";
    std::string s(n, 'A');
    for (char& c : s) c = kBases[rng() & 3];
    return s;
}

/// Constant-rate damage in reference orientation: each C -> T and each G -> A with probability delta
/// (the constant model's events), plus an occasional other substitution.
std::string damage_ref_orientation(std::string s, double delta, std::mt19937& rng) {
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (char& c : s) {
        if (c == 'C' && u(rng) < delta) c = 'T';
        else if (c == 'G' && u(rng) < delta) c = 'A';
        else if (u(rng) < 0.003) c = c == 'A' ? 'C' : 'A';
    }
    return s;
}

struct SynthGenome {
    TempDir dir;
    std::string prefix, seq;
    /// A 60 bp read that matches locus 100000 with 3 C->T and locus 200000 with one transversion:
    /// the first is the best hit at --damage 0.3 (3 x 5 < 30), the second at 0.08 (3 x 11 > 30).
    std::string flip_read;
    SynthGenome() {
        std::mt19937 rng(777);
        seq = random_dna(rng, 300000);
        std::string r = random_dna(rng, 60), x, y;
        int n_t = 0;
        for (size_t i = 0; i < r.size(); i += 7) r[i] = 'T';  // enough T for the 3 C->T
        x = r;
        for (char& c : x)
            if (c == 'T' && n_t < 3) {
                c = 'C';
                ++n_t;
            }
        y = r;
        y[30] = y[30] == 'A' || y[30] == 'G' ? 'C' : 'A';
        seq.replace(100000, 60, x);
        seq.replace(200000, 60, y);
        flip_read = r;
        const std::string fasta = dir.file("g.fa");
        brewery_test::write_file(fasta, ">g\n" + seq + "\n");
        prefix = dir.file("g");
        const LogLevel saved = log_level();
        set_log_level(LogLevel::Warning);
        build_index(fasta, prefix, IndexBuildOptions{});
        set_log_level(saved);
    }
};

const SynthGenome& genome() {
    static const SynthGenome g;
    return g;
}

Read synth_read(const std::string& name, const std::string& seq, ReadKind kind) {
    Read r;
    r.name = name;
    r.seq = seq;
    r.kind = kind;
    return r;
}

/// n units: merged reads of 35-90 bp (both strands) and, every `pair_every`-th unit, a pair of 45 bp
/// mates from a 120-220 bp fragment; one unit in 10 is random sequence (unmappable).
std::vector<ReadUnit> synth_units(const SynthGenome& g, size_t n, double delta, uint32_t seed, size_t pair_every = 0) {
    std::mt19937 rng(seed);
    std::vector<ReadUnit> units;
    for (size_t i = 0; i < n; ++i) {
        ReadUnit u;
        u.id = i;
        const std::string name = "s" + std::to_string(seed) + "_" + std::to_string(i);
        if (pair_every && i % pair_every == 0) {
            const size_t flen = 120 + rng() % 100;
            const std::string frag = damage_ref_orientation(g.seq.substr(rng() % (g.seq.size() - flen), flen), delta, rng);
            const std::string top = rng() & 1 ? frag : dna::reverse_complement_copy(frag);
            u.paired = true;
            u.r1 = synth_read(name, top.substr(0, 45), ReadKind::Mate1);
            u.r2 = synth_read(name, dna::reverse_complement_copy(top).substr(0, 45), ReadKind::Mate2);
        } else {
            const size_t len = 35 + rng() % 56;
            std::string s = i % 10 == 9 ? random_dna(rng, len)
                                        : damage_ref_orientation(g.seq.substr(rng() % (g.seq.size() - len), len), delta, rng);
            if (rng() & 1) s = dna::reverse_complement_copy(s);
            u.r1 = synth_read(name, s, ReadKind::Merged);
        }
        units.push_back(std::move(u));
    }
    return units;
}

AlnOptions constant_options(double delta, int threads = 1) {
    AlnOptions o;
    o.fnr = 0.01;
    o.max_diff = -1;
    o.max_gapo = 2;
    o.seed_len = 16500;
    o.damage = delta;
    o.damage_decay = 0.0;
    o.n_threads = threads;
    return o;
}

void check_same(const AlnResult& x, const AlnResult& y) {
    CHECK_EQ(x.mapped, y.mapped);
    CHECK_EQ(x.pos, y.pos);
    CHECK_EQ(x.reverse, y.reverse);
    CHECK_EQ(x.cigar.size(), y.cigar.size());
    CHECK_EQ(int{x.mapq}, int{y.mapq});
    CHECK_EQ(x.x0, y.x0);
    CHECK_EQ(x.x1, y.x1);
    CHECK_EQ(x.xt, y.xt);
    CHECK_EQ(x.xa, y.xa);
    CHECK_EQ(x.n_damage, y.n_damage);
    CHECK_EQ(x.n_damageable, y.n_damageable);
    CHECK_EQ(x.rule_b_only, y.rule_b_only);
    CHECK_EQ(x.sm, y.sm);
    CHECK_EQ(x.am, y.am);
}

std::vector<std::vector<ReadUnit>> split(std::vector<ReadUnit> units, size_t batch) {
    std::vector<std::vector<ReadUnit>> out;
    for (size_t i = 0; i < units.size(); ++i) {
        if (i % batch == 0) out.emplace_back();
        out.back().push_back(std::move(units[i]));
    }
    return out;
}

}  // namespace

// The estimate as the default of `brewery aln` (DamageAutoOptions::by_default): the summary (log and
// @PG DS) keeps its "--damage auto: " / "--damage auto-const: " prefix and says at the end that the
// estimate was the default; the estimate itself is the same.
TEST_CASE("align.damage_auto.summary_by_default") {
    const std::string note = std::string("; ") + DamageAutoOptions::kDefaultNote;
    CHECK_EQ(note, std::string("; estimated by default (no --damage, --damage-decay or --damage-floor given)"));
    const auto ends_with = [](const std::string& s, const std::string& t) {
        return s.size() >= t.size() && s.compare(s.size() - t.size(), t.size(), t) == 0;
    };
    DamageAutoOptions o = constant_auto();
    o.min_reads = 500;
    o.chunk_units = 64;
    for (const bool by_default : {false, true}) {
        DamageAutoOptions m = o;
        m.by_default = by_default;
        {
            // Converged.
            FakeAligner fa(0.1, 0.5);
            Input in(100000, 3000);
            std::vector<std::vector<ReadUnit>> buffered;
            const DamageEstimate e = estimate_damage(fa, m, in.source(), buffered);
            CHECK(e.converged);
            CHECK_EQ(e.by_default, by_default);
            CHECK_EQ(e.params.end, 0.113);
            CHECK(e.summary().rfind("--damage auto-const: rate 0.1130 (converged after", 0) == 0);
            CHECK_EQ(ends_with(e.summary(), note), by_default);
        }
        {
            // Fallback.
            FakeAligner fa(0.05, 0.5, 300);
            Input in(1000, 128);
            std::vector<std::vector<ReadUnit>> buffered;
            const DamageEstimate e = estimate_damage(fa, m, in.source(), buffered);
            CHECK(e.fallback);
            CHECK(e.summary().rfind("--damage auto-const: fallback rate 0.3000 (too few informative reads", 0) == 0);
            CHECK_EQ(ends_with(e.summary(), note), by_default);
        }
    }
    // The positional summary (as `brewery aln` writes it by default).
    DamageEstimate p;
    p.model = DamageAutoOptions::Model::Positional;
    p.by_default = true;
    p.fallback = true;
    p.params = DamageParams{0.3, 0.1, 0.1};
    p.set_units = 160;
    p.partial.reads = 12;
    CHECK_EQ(p.summary(), "--damage auto: fallback model --damage 0.3000 --damage-decay 0.1000 --damage-floor 0.1000 "
                          "(too few informative reads: 12 in 160 read units)" + note);
    p.by_default = false;
    CHECK_EQ(p.summary(), std::string("--damage auto: fallback model --damage 0.3000 --damage-decay 0.1000 "
                                      "--damage-floor 0.1000 (too few informative reads: 12 in 160 read units)"));
}

TEST_CASE("align.damage_auto.restart_equals_a_fresh_engine") {
    // An engine that aligned batches at 0.3 (pairs included, so it has an insert-size model) and is
    // restarted at 0.08 gives the records of an engine built with --damage 0.08, batch by batch.
    const SynthGenome& g = genome();
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);  // the insert-size lines of every batch
    const auto batches = split(synth_units(g, 1200, 0.15, 11, 3), 400);
    Engine warm(g.prefix, constant_options(0.3, 2));
    std::vector<UnitResult> r;
    for (const auto& b : batches) warm.align_batch(b, r);
    CHECK(warm.last_insert_size().ok);
    const uint64_t mapped_at_03 = warm.stats().mapped;
    warm.restart_with_damage(0.08);
    CHECK_EQ(warm.stats().reads, uint64_t{0});
    Engine fresh(g.prefix, constant_options(0.08, 2));
    uint64_t diff_from_03 = 0;
    for (const auto& b : batches) {
        std::vector<UnitResult> x, y;
        warm.align_batch(b, x);
        fresh.align_batch(b, y);
        REQUIRE_EQ(x.size(), y.size());
        for (size_t i = 0; i < x.size(); ++i) {
            check_same(x[i].r1, y[i].r1);
            if (b[i].paired) check_same(x[i].r2, y[i].r2);
            CHECK_EQ(x[i].pair.proper, y[i].pair.proper);
        }
    }
    // The best hit's score uses the rate (the verifier's scores).
    {
        const Read rd = synth_read("flip", g.flip_read, ReadKind::Merged);
        Engine at03(g.prefix, constant_options(0.3));
        const AlnResult a = at03.align_read(rd);
        CHECK(a.mapped);
        CHECK_EQ(a.pos, int64_t{100000});
        CHECK_EQ(a.n_damage, 3);
        const AlnResult w = warm.align_read(rd);
        const AlnResult f = fresh.align_read(rd);
        CHECK_EQ(f.pos, int64_t{200000});
        check_same(w, f);
    }
    // A batch whose own pairs give no insert-size model: the restarted engine has no model left
    // from before (no mate rescue, as a fresh engine), so its mate with 4 transversions stays unmapped.
    {
        std::mt19937 rng(5);
        std::vector<ReadUnit> few;
        for (int i = 0; i < 3; ++i) {
            const std::string frag = g.seq.substr(50000 + 1000 * static_cast<size_t>(i), 170);
            ReadUnit u;
            u.id = static_cast<uint64_t>(i);
            u.paired = true;
            u.r1 = synth_read("few" + std::to_string(i), frag.substr(0, 45), ReadKind::Mate1);
            std::string m2 = dna::reverse_complement_copy(frag).substr(0, 45);
            for (const size_t k : {5, 15, 25, 35}) m2[k] = m2[k] == 'A' || m2[k] == 'G' ? 'C' : 'A';
            u.r2 = synth_read(u.r1.name, m2, ReadKind::Mate2);
            few.push_back(std::move(u));
        }
        Engine stale(g.prefix, constant_options(0.08));  // aligned the batches before: has a model
        for (const auto& b : batches) stale.align_batch(b, r);
        std::vector<UnitResult> with_model, x, y;
        stale.align_batch(few, with_model);
        CHECK(with_model[0].r2.mapped);  // rescued with the previous batches' model
        CHECK_EQ(with_model[0].r2.xt, 'M');
        Engine restarted(g.prefix, constant_options(0.3));
        for (const auto& b : batches) restarted.align_batch(b, r);
        restarted.restart_with_damage(0.08);
        restarted.align_batch(few, x);
        Engine plain(g.prefix, constant_options(0.08));
        plain.align_batch(few, y);
        for (size_t i = 0; i < few.size(); ++i) {
            check_same(x[i].r1, y[i].r1);
            check_same(x[i].r2, y[i].r2);
            CHECK(!y[i].r2.mapped);
        }
    }
    // The mate rescue's damage score (round(3 s_dmg / s_mm): 1 at 0.3 and 0.08, 3 at 0.0005): pairs
    // whose mate 2 has 4 transversions (left to the rescue) and 6 damage transitions, in a batch
    // whose other pairs give the insert-size model. A restart at 0.0005 rescues them as a fresh
    // engine at 0.0005 does, not as at 0.3 (the matrix is rebuilt).
    {
        std::vector<ReadUnit> mixed = synth_units(g, 1200, 0.15, 11, 3);
        for (int i = 0; i < 40; ++i) {
            const std::string frag = g.seq.substr(20000 + 3000 * static_cast<size_t>(i), 170);
            ReadUnit u;
            u.id = mixed.size();
            u.paired = true;
            u.r1 = synth_read("dmgmate" + std::to_string(i), frag.substr(0, 45), ReadKind::Mate1);
            std::string m2 = dna::reverse_complement_copy(frag).substr(0, 45);
            for (const size_t k : {5, 15, 25, 35}) m2[k] = m2[k] == 'A' || m2[k] == 'G' ? 'C' : 'A';
            int n_dmg = 0;
            for (size_t k = 0; k < m2.size() && n_dmg < 6; ++k) {
                if (k == 5 || k == 15 || k == 25 || k == 35) continue;
                if (m2[k] == 'C') m2[k] = 'T', ++n_dmg;
                else if (m2[k] == 'G') m2[k] = 'A', ++n_dmg;
            }
            u.r2 = synth_read(u.r1.name, m2, ReadKind::Mate2);
            mixed.push_back(std::move(u));
        }
        Engine restarted(g.prefix, constant_options(0.3));
        restarted.align_batch(mixed, r);
        restarted.restart_with_damage(0.0005);
        Engine at_low(g.prefix, constant_options(0.0005)), at_03(g.prefix, constant_options(0.3));
        std::vector<UnitResult> x, y, z;
        restarted.align_batch(mixed, x);
        at_low.align_batch(mixed, y);
        at_03.align_batch(mixed, z);
        size_t rescue_differs = 0;
        for (size_t i = 0; i < mixed.size(); ++i) {
            check_same(x[i].r1, y[i].r1);
            if (mixed[i].paired) check_same(x[i].r2, y[i].r2);
            CHECK(x[i].r2.cigar == y[i].r2.cigar);
            if (mixed[i].paired && (y[i].r2.mapped != z[i].r2.mapped || y[i].r2.cigar != z[i].r2.cigar ||
                                    y[i].r2.pos != z[i].r2.pos))
                ++rescue_differs;
        }
        CHECK(rescue_differs > 0);  // the test is sensitive to the rescue scores
    }
    diff_from_03 = mapped_at_03 - warm.stats().mapped;
    CHECK(diff_from_03 > 0);  // the rate matters: fewer damaged reads pass rule (b) at 0.08
    CHECK_EQ(warm.stats().mapped, fresh.stats().mapped);
    CHECK_EQ(warm.stats().isize_batches, fresh.stats().isize_batches);

    // Not with --bwa-compat (no damage model), neither model. (Restarts from and to the positional
    // model: restart_positional_equals_a_fresh_engine.)
    AlnOptions compat = constant_options(0.3);
    compat.bwa_compat = true;
    Engine c(g.prefix, compat);
    CHECK_THROWS_AS(c.restart_with_damage(0.1), Error);
    CHECK_THROWS_AS(c.restart_with_damage(0.3, 0.1, 0.1), Error);
    CHECK_THROWS_AS(warm.restart_with_damage(1.0), Error);
    set_log_level(saved);
}

TEST_CASE("align.damage_auto.estimates_a_known_rate") {
    // Synthetic reads with a constant rate (C->T and G->A in reference orientation): the estimate
    // converges near the true rate from the provisional 0.3, the same with 1 and 4 threads; rule (a)
    // alone is biased low (it drops the most damaged reads).
    const SynthGenome& g = genome();
    for (const double truth : {0.05, 0.15}) {
        DamageAutoOptions o = constant_auto();
        o.enabled = true;
        o.min_reads = 600;
        o.chunk_units = 500;
        double est[2] = {0, 0};
        for (const int threads : {1, 4}) {
            std::vector<std::vector<ReadUnit>> src = split(synth_units(g, 6000, truth, 5), 1000);
            size_t next = 0;
            Engine e(g.prefix, constant_options(0.3, threads));
            std::vector<std::vector<ReadUnit>> buffered;
            const DamageEstimate d = estimate_damage(
                e, o,
                [&](std::vector<ReadUnit>& b) {
                    if (next == src.size()) return false;
                    b = std::move(src[next++]);
                    return true;
                },
                buffered);
            CHECK(d.converged);
            CHECK(d.iterations.size() >= 2);
            CHECK(std::fabs(d.params.end - truth) < 0.005);  // 0.0502, 0.1507
            est[threads == 4] = d.params.end;
        }
        CHECK_EQ(est[0], est[1]);

        o.rule = DamageAutoOptions::Rule::A;
        std::vector<std::vector<ReadUnit>> src = split(synth_units(g, 6000, truth, 5), 1000);
        size_t next = 0;
        Engine e(g.prefix, constant_options(0.3, 2));
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate a = estimate_damage(
            e, o,
            [&](std::vector<ReadUnit>& b) {
                if (next == src.size()) return false;
                b = std::move(src[next++]);
                return true;
            },
            buffered);
        CHECK(a.params.end <= est[0]);
        if (truth >= 0.15) CHECK(a.params.end < truth - 0.03);  // 0.0488, 0.1063
    }
}

TEST_CASE("align.damage_auto.restart_positional_equals_a_fresh_engine") {
    // Restarts between the constant and the positional model give the records of a fresh engine
    // built with the same options (singles and pairs).
    const SynthGenome& g = genome();
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);
    const auto batches = split(synth_units(g, 900, 0.15, 21, 3), 300);
    const auto positional = [](double end, double decay, double floor, int threads) {
        AlnOptions o = constant_options(end, threads);
        o.damage_decay = decay;
        o.damage_floor = floor;
        return o;
    };
    const auto same_records = [&](Engine& x_engine, Engine& y_engine) {
        for (const auto& b : batches) {
            std::vector<UnitResult> x, y;
            x_engine.align_batch(b, x);
            y_engine.align_batch(b, y);
            REQUIRE_EQ(x.size(), y.size());
            for (size_t i = 0; i < x.size(); ++i) {
                check_same(x[i].r1, y[i].r1);
                CHECK(x[i].r1.cigar == y[i].r1.cigar);
                if (b[i].paired) check_same(x[i].r2, y[i].r2);
                CHECK_EQ(x[i].pair.proper, y[i].pair.proper);
            }
        }
    };
    Engine warm(g.prefix, constant_options(0.3, 2));
    std::vector<UnitResult> r;
    for (const auto& b : batches) warm.align_batch(b, r);
    warm.restart_with_damage(0.25, 0.3, 0.015);
    Engine fresh(g.prefix, positional(0.25, 0.3, 0.015, 2));
    same_records(warm, fresh);
    CHECK_EQ(warm.stats().mapped, fresh.stats().mapped);
    // Positional -> positional (another floor), and back to the constant model.
    warm.restart_with_damage(0.4, 0.5, 0.002);
    Engine fresh2(g.prefix, positional(0.4, 0.5, 0.002, 1));
    same_records(warm, fresh2);
    warm.restart_with_damage(0.08);
    Engine fresh3(g.prefix, constant_options(0.08, 3));
    same_records(warm, fresh3);
    // The positional parameters matter: a different floor changes some records.
    Engine other(g.prefix, positional(0.25, 0.3, 0.1, 2));
    warm.restart_with_damage(0.25, 0.3, 0.015);
    size_t differ = 0;
    for (const auto& b : batches) {
        std::vector<UnitResult> x, y;
        warm.align_batch(b, x);
        other.align_batch(b, y);
        for (size_t i = 0; i < x.size(); ++i)
            differ += x[i].r1.mapped != y[i].r1.mapped || x[i].r1.pos != y[i].r1.pos || x[i].r1.mapq != y[i].r1.mapq;
    }
    CHECK(differ > 0);
    CHECK_THROWS_AS(warm.restart_with_damage(0.3, 1.5, 0.1), Error);
    CHECK_THROWS_AS(warm.restart_with_damage(0.3, 0.1, 1.0), Error);
    set_log_level(saved);
}

// ---- per-distance site counts ----------------------------------------------------------------------

namespace {

std::vector<uint8_t> codes(const std::string& s) {
    std::vector<uint8_t> c(s.size());
    for (size_t i = 0; i < s.size(); ++i) c[i] = dna::nt4(s[i]);
    return c;
}

uint32_t op(uint32_t n, int code) { return bam_cigar_gen(n, code); }

/// The alignment of `read` (as sequenced) to the forward-strand reference `ref` from its first base,
/// CIGAR in reference order; MD written by compute_md_nm, as the engine writes it.
AlnResult aln_of(const std::string& ref, const std::string& read, bool reverse, const std::vector<uint32_t>& cigar) {
    AlnResult a = informative_hit(0, 1);
    a.reverse = reverse;
    a.cigar = cigar;
    const std::vector<uint8_t> q = codes(reverse ? dna::reverse_complement_copy(read) : read), r = codes(ref);
    compute_md_nm(cigar, q.data(), static_cast<int>(q.size()), r.data(), a.md, a.nm);
    return a;
}

Read read_of(const std::string& seq, ReadKind kind, uint8_t lone_mate = 0) {
    Read r;
    r.name = "r";
    r.seq = seq;
    r.kind = kind;
    r.lone_mate = lone_mate;
    return r;
}

/// The bins counted independently, in read orientation: the reference and the CIGAR turned to the
/// read's strand, sites classified there, distances from the table of DESIGN §5.6.
DamageCounts expected_bins(const std::string& ref, const Read& read, bool reverse, std::vector<uint32_t> cigar, bool ss) {
    const std::string r = reverse ? dna::reverse_complement_copy(ref) : ref;
    if (reverse) std::reverse(cigar.begin(), cigar.end());
    if (cigar.empty()) cigar.push_back(op(static_cast<uint32_t>(read.seq.size()), BAM_CMATCH));
    const int len = static_cast<int>(read.seq.size());
    const bool mate1 = read.kind == ReadKind::Mate1 || (read.kind == ReadKind::Single && read.lone_mate == 1);
    const bool mate2 = read.kind == ReadKind::Mate2 || (read.kind == ReadKind::Single && read.lone_mate == 2);
    DamageCounts c;
    c.bin_sites.assign(DamageCounts::kBins, 0);
    c.bin_events.assign(DamageCounts::kBins, 0);
    constexpr int kFlat = -1;
    int i = 0;
    size_t j = 0;
    for (const uint32_t o : cigar) {
        const int n = static_cast<int>(bam_cigar_oplen(o));
        switch (bam_cigar_op(o)) {
            case BAM_CMATCH:
                for (int k = 0; k < n; ++k, ++i, ++j) {
                    const char rb = r[j], qb = read.seq[static_cast<size_t>(i)];
                    const bool ct = rb == 'C' && (qb == 'C' || qb == 'T');
                    const bool ga = rb == 'G' && (qb == 'G' || qb == 'A');
                    if (!ct && !ga) continue;
                    int dist;
                    if (!mate1 && !mate2) dist = ct ? (ss ? std::min(i, len - 1 - i) : i) : (ss ? kFlat : len - 1 - i);
                    else if (mate2 && ss) dist = ct ? kFlat : i;
                    else dist = ct ? i : kFlat;
                    const size_t bin = dist == kFlat ? DamageCounts::kFlatBin : static_cast<size_t>(dist);
                    ++c.bin_sites[bin];
                    c.bin_events[bin] += (ct && qb == 'T') || (ga && qb == 'A');
                }
                break;
            case BAM_CINS:
            case BAM_CSOFT_CLIP: i += n; break;
            case BAM_CDEL: j += static_cast<size_t>(n); break;
            default: break;
        }
    }
    return c;
}

DamageCounts counted(const AlnResult& a, const Read& read, bool ss) {
    DamageCounts c;
    add_damage_sites(a, read, DamageModel::curves(damage_ends_of(read), static_cast<int>(read.seq.size()), ss), c);
    return c;
}

using Bins = std::vector<std::tuple<size_t, uint64_t, uint64_t>>;
constexpr size_t kFlatBin = DamageCounts::kFlatBin;

/// (bin, events, sites) of the non-empty bins.
Bins nonempty(const DamageCounts& c) {
    Bins v;
    for (size_t b = 0; b < c.bin_sites.size(); ++b)
        if (c.bin_sites[b]) v.emplace_back(b, c.bin_events[b], c.bin_sites[b]);
    return v;
}

}  // namespace

TEST_CASE("align.damage_auto.counts_sites_by_distance") {
    // Forward strand, merged read (ds): ref CGCGTA, read TACGTA: C->T at 0 (dist 0), G->A at 1
    // (dist L-1-1 = 4), C at 2 (dist 2), G at 3 (dist L-1-3 = 2).
    {
        const AlnResult a = aln_of("CGCGTA", "TACGTA", false, {});
        CHECK_EQ(a.md, "0C0G4");
        CHECK(nonempty(counted(a, read_of("TACGTA", ReadKind::Merged), false)) == (Bins{{0, 1, 1}, {2, 0, 2}, {4, 1, 1}}));
    }
    // Reverse strand: ref ACGTTC, forward read ATGTTT, sequenced AAACAT. In read orientation the
    // reference is GAACGT: G->A at 0 (dist 5), C at 3 (dist 3), G->A at 4 (dist 1).
    {
        const AlnResult a = aln_of("ACGTTC", "AAACAT", true, {op(6, BAM_CMATCH)});
        CHECK(nonempty(counted(a, read_of("AAACAT", ReadKind::Merged), false)) == (Bins{{1, 1, 1}, {3, 0, 1}, {5, 1, 1}}));
    }
    // Soft clip, insertion, deletion: 2S3M1I2M1D3M on ref CGAGCTCAG, forward read ACTAAGGTCAA.
    // Sites (read position: type, event): 2 C->T yes, 3 G->A yes, 6 G->A no, 7 C->T yes, 8 C->T no,
    // 10 G->A yes; the clipped bases and the inserted G are not sites.
    {
        const std::vector<uint32_t> cig = {op(2, BAM_CSOFT_CLIP), op(3, BAM_CMATCH), op(1, BAM_CINS), op(2, BAM_CMATCH),
                                           op(1, BAM_CDEL),       op(3, BAM_CMATCH)};
        const std::string ref = "CGAGCTCAG", rd = "ACTAAGGTCAA";
        const AlnResult a = aln_of(ref, rd, false, cig);
        CHECK_EQ(a.md, "0C0G2C0^T2G0");
        // merged ds: C->T at dist i, G->A at dist 10 - i.
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Merged), false)) ==
              (Bins{{0, 1, 1}, {2, 1, 1}, {4, 0, 1}, {7, 2, 2}, {8, 0, 1}}));
        // merged ss: C->T at min(i, 10 - i), G->A flat.
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Merged), true)) == (Bins{{2, 1, 2}, {3, 1, 1}, {kFlatBin, 2, 3}}));
        // mate 1 (ds or ss), lone mate 1 and ds mate 2: C->T from the 5' end, G->A flat.
        const Bins mate = {{2, 1, 1}, {7, 1, 1}, {8, 0, 1}, {kFlatBin, 2, 3}};
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Mate1), false)) == mate);
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Mate1), true)) == mate);
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Single, 1), false)) == mate);
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Mate2), false)) == mate);
        // ss mate 2 (and lone mate 2): G->A from its 5' end, C->T flat.
        const Bins ss2 = {{3, 1, 1}, {6, 0, 1}, {10, 1, 1}, {kFlatBin, 2, 3}};
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Mate2), true)) == ss2);
        CHECK(nonempty(counted(a, read_of(rd, ReadKind::Single, 2), true)) == ss2);
        // A trimmed or plain single-end read is a both-ends read.
        Read t = read_of(rd, ReadKind::Single);
        t.trimmed = true;
        CHECK(nonempty(counted(a, t, false)) == nonempty(counted(a, read_of(rd, ReadKind::Merged), false)));
        // The same alignment on the reverse strand: read positions mirror, bases complement.
        const std::string rrd = dna::reverse_complement_copy(rd);
        const AlnResult ar = aln_of(ref, rrd, true, cig);
        CHECK_EQ(ar.md, a.md);
        CHECK(counted(ar, read_of(rrd, ReadKind::Merged), false).bin_sites ==
              expected_bins(ref, read_of(rrd, ReadKind::Merged), true, cig, false).bin_sites);
        // Malformed: MD longer or shorter than the CIGAR, a base where the CIGAR has a deletion,
        // a CIGAR shorter than the read.
        AlnResult bad = a;
        bad.md = "0C0G2C0^T2G1";
        CHECK_THROWS_AS(counted(bad, read_of(rd, ReadKind::Merged), false), std::logic_error);
        bad.md = "0C0G2C0^T2";
        CHECK_THROWS_AS(counted(bad, read_of(rd, ReadKind::Merged), false), std::logic_error);
        bad.md = "0C0G2C1T2G0";
        CHECK_THROWS_AS(counted(bad, read_of(rd, ReadKind::Merged), false), std::logic_error);
        bad = a;
        bad.cigar.back() = op(2, BAM_CMATCH);
        CHECK_THROWS_AS(counted(bad, read_of(rd, ReadKind::Merged), false), std::logic_error);
    }
    // A read N and a reference N are not sites: ref CNGCCG, read TCGNCA: C->T at 0 (dist 0), ref N
    // at 1, G at 2 (dist 3), read N at 3, C at 4 (dist 4), G->A at 5 (dist 0).
    {
        const AlnResult a = aln_of("CNGCCG", "TCGNCA", false, {});
        CHECK(nonempty(counted(a, read_of("TCGNCA", ReadKind::Merged), false)) == (Bins{{0, 2, 2}, {3, 0, 1}, {4, 0, 1}}));
    }

    // Random gapped alignments on both strands, every read kind, ds and ss: the counts equal the
    // independent count in read orientation.
    std::mt19937 rng(99);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const auto base = [&] { return "ACGT"[rng() & 3]; };
    const auto other = [&](char b) {
        char c;
        do c = base();
        while (c == b);
        return c;
    };
    for (int t = 0; t < 400; ++t) {
        std::vector<uint32_t> cig;
        if (rng() % 3 == 0) cig.push_back(op(1 + rng() % 5, BAM_CSOFT_CLIP));
        const int n_m = 1 + static_cast<int>(rng() % 4);
        for (int k = 0; k < n_m; ++k) {
            if (k > 0) cig.push_back(op(1 + rng() % 2, (rng() & 1) ? BAM_CINS : BAM_CDEL));
            cig.push_back(op(3 + rng() % 15, BAM_CMATCH));
        }
        if (rng() % 3 == 0) cig.push_back(op(1 + rng() % 5, BAM_CSOFT_CLIP));
        std::string ref, fwd;
        for (const uint32_t o : cig) {
            const uint32_t n = bam_cigar_oplen(o);
            for (uint32_t k = 0; k < n; ++k) {
                if (bam_cigar_op(o) == BAM_CMATCH) {
                    const char b = rng() % 50 == 0 ? 'N' : base();
                    const double x = u(rng);
                    char q = b == 'N' ? base() : b;
                    if (b == 'C' && x < 0.3) q = 'T';
                    else if (b == 'G' && x < 0.3) q = 'A';
                    else if (x > 0.94 && b != 'N') q = other(b);
                    else if (x > 0.92) q = 'N';
                    ref += b;
                    fwd += q;
                } else if (bam_cigar_op(o) == BAM_CDEL) {
                    ref += base();
                } else {
                    fwd += base();
                }
            }
        }
        const bool reverse = rng() & 1;
        const std::string rd = reverse ? dna::reverse_complement_copy(fwd) : fwd;
        const AlnResult a = aln_of(ref, rd, reverse, cig);
        for (const bool ss : {false, true})
            for (const auto& [kind, lone] : {std::pair<ReadKind, uint8_t>{ReadKind::Merged, 0}, {ReadKind::Single, 0},
                                             {ReadKind::Single, 1}, {ReadKind::Single, 2}, {ReadKind::Mate1, 0},
                                             {ReadKind::Mate2, 0}}) {
                const Read r = read_of(rd, kind, lone);
                const DamageCounts got = counted(a, r, ss), want = expected_bins(ref, r, reverse, cig, ss);
                CHECK(got.bin_sites == want.bin_sites);
                CHECK(got.bin_events == want.bin_events);
            }
    }
}

// ---- the fit -------------------------------------------------------------------------------------------

namespace {

/// Binned counts of `n_reads` merged reads of 35-90 bp drawn from the curve p (each base C or G with
/// probability 1/4). ds: C->T at dist i, G->A at dist L-1-i; ss: C->T at min(i, L-1-i), G->A sites
/// flat at the floor.
DamageCounts simulate_bins(const DamageParams& p, int n_reads, bool ss, uint32_t seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    DamageCounts c;
    c.bin_sites.assign(DamageCounts::kBins, 0);
    c.bin_events.assign(DamageCounts::kBins, 0);
    for (int r = 0; r < n_reads; ++r) {
        const int len = 35 + static_cast<int>(rng() % 56);
        for (int i = 0; i < len; ++i) {
            const unsigned b = rng() & 3;
            if (b == 1) {  // C
                const int d = ss ? std::min(i, len - 1 - i) : i;
                ++c.bin_sites[static_cast<size_t>(d)];
                c.bin_events[static_cast<size_t>(d)] += u(rng) < p.rate(d);
            } else if (b == 2) {  // G
                if (ss) {
                    ++c.bin_sites[DamageCounts::kFlatBin];
                    c.bin_events[DamageCounts::kFlatBin] += u(rng) < p.floor;
                } else {
                    const int d = len - 1 - i;
                    ++c.bin_sites[static_cast<size_t>(d)];
                    c.bin_events[static_cast<size_t>(d)] += u(rng) < p.rate(d);
                }
            }
        }
    }
    return c;
}

}  // namespace

TEST_CASE("align.damage_auto.fit_recovers_the_curve") {
    // Expected counts (no sampling noise): the fit recovers the parameters to the four decimals
    // of its result, the decay exactly (on the grid).
    for (const DamageParams& truth : {DamageParams{0.30, 0.35, 0.01}, DamageParams{0.45, 0.2, 0.03},
                                      DamageParams{0.1, 0.6, 0.002}, DamageParams{0.2, 0.05, 0.0},
                                      DamageParams{0.6, 0.9, 0.005}}) {
        std::vector<uint64_t> sites(DamageCounts::kBins, 0), events(DamageCounts::kBins, 0);
        for (int d = 0; d < 150; ++d) {
            sites[static_cast<size_t>(d)] = 1000000;
            events[static_cast<size_t>(d)] = static_cast<uint64_t>(std::llround(1e6 * truth.rate(d)));
        }
        sites[DamageCounts::kFlatBin] = 3000000;
        events[DamageCounts::kFlatBin] = static_cast<uint64_t>(std::llround(3e6 * truth.floor));
        DamageParams p;
        REQUIRE(fit_damage_curve(sites, events, p));
        CHECK(std::fabs(p.end - truth.end) <= 1e-4 + 1e-12);
        CHECK(std::fabs(p.floor - truth.floor) <= 1e-4 + 1e-12);
        CHECK(std::fabs(p.decay - truth.decay) < 1e-12);
        // Results are on the four-decimal grid (what the log prints).
        CHECK_EQ(p.end, std::round(p.end * 1e4) / 1e4);
        CHECK_EQ(p.floor, std::round(p.floor * 1e4) / 1e4);
        CHECK_EQ(p.decay, std::round(p.decay * 1e4) / 1e4);
    }
    // Sampled reads (ds and ss), 5,000 and 20,000 reads.
    for (const bool ss : {false, true}) {
        const DamageParams truth{0.3, 0.35, 0.01};
        for (const int n : {5000, 20000}) {
            const DamageCounts c = simulate_bins(truth, n, ss, 7 + static_cast<uint32_t>(n));
            DamageParams p;
            REQUIRE(fit_damage_curve(c.bin_sites, c.bin_events, p));
            const double k = n == 5000 ? 2.0 : 1.0;  // the error shrinks with sqrt(n)
            CHECK(std::fabs(p.end - truth.end) < 0.03 * k);
            CHECK(std::fabs(p.decay - truth.decay) < 0.06 * k);
            CHECK(std::fabs(p.floor - truth.floor) < 0.0015 * k);
        }
    }
    // A flat curve: end = floor.
    {
        const DamageCounts c = simulate_bins(DamageParams{0.02, 0.3, 0.02}, 5000, false, 3);
        DamageParams p;
        REQUIRE(fit_damage_curve(c.bin_sites, c.bin_events, p));
        CHECK(std::fabs(p.floor - 0.02) < 0.002);
        CHECK(std::fabs(p.end - 0.02) < 0.005);
        CHECK(p.end >= p.floor);
    }
    // No events at all: zero rates. No sites: no fit.
    {
        std::vector<uint64_t> sites(DamageCounts::kBins, 10), events(DamageCounts::kBins, 0);
        DamageParams p{0.5, 0.5, 0.5};
        REQUIRE(fit_damage_curve(sites, events, p));
        CHECK_EQ(p.end, 0.0);
        CHECK_EQ(p.floor, 0.0);
        CHECK(p.decay > 0.0);
        std::fill(sites.begin(), sites.end(), 0);
        CHECK(!fit_damage_curve(sites, events, p));
        CHECK_EQ(p.end, 0.0);
    }
    // Only flat sites (e.g. every read a mate and G->A only): the floor; the end is not below it.
    {
        std::vector<uint64_t> sites(DamageCounts::kBins, 0), events(DamageCounts::kBins, 0);
        sites[DamageCounts::kFlatBin] = 10000;
        events[DamageCounts::kFlatBin] = 123;
        DamageParams p;
        REQUIRE(fit_damage_curve(sites, events, p));
        CHECK_EQ(p.floor, 0.0123);
        CHECK(p.end >= p.floor);
    }
    // Convergence: the curve within tol everywhere, the floor within tol / 10.
    DamageAutoOptions o;
    CHECK(o.converged(DamageParams{0.3, 0.3, 0.01}, DamageParams{0.305, 0.3, 0.0105}));
    CHECK(!o.converged(DamageParams{0.3, 0.3, 0.01}, DamageParams{0.315, 0.3, 0.01}));  // end
    CHECK(!o.converged(DamageParams{0.3, 0.3, 0.01}, DamageParams{0.3, 0.3, 0.0115}));  // floor
    CHECK(!o.converged(DamageParams{0.3, 0.3, 0.01}, DamageParams{0.3, 0.15, 0.01}));   // decay: f(2) moves 0.06
    CHECK(o.converged(DamageParams{0.3, 0.3, 0.01}, DamageParams{0.3, 0.31, 0.01}));    // f moves < 0.002
    o.model = DamageAutoOptions::Model::Constant;
    CHECK(o.converged(DamageParams{0.3, 0.0, 0.0}, DamageParams{0.309, 0.0, 0.0}));
    CHECK(!o.converged(DamageParams{0.3, 0.0, 0.0}, DamageParams{0.311, 0.0, 0.0}));
}

// ---- the positional estimate on the engine ------------------------------------------------------------

namespace {

/// Positional damage in read orientation (ds: C->T at f(i), G->A at f(L-1-i)), plus an occasional
/// other substitution.
std::string damage_positional(std::string s, const DamageParams& p, std::mt19937& rng) {
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const int len = static_cast<int>(s.size());
    for (int i = 0; i < len; ++i) {
        char& c = s[static_cast<size_t>(i)];
        const double x = u(rng);
        if (c == 'C' && x < p.rate(i)) c = 'T';
        else if (c == 'G' && x < p.rate(len - 1 - i)) c = 'A';
        else if (u(rng) < 0.002) c = c == 'A' ? 'C' : 'A';
    }
    return s;
}

/// n merged reads of 35-90 bp (both strands, one in 10 random) with positional damage `p`.
std::vector<ReadUnit> synth_positional_units(const SynthGenome& g, size_t n, const DamageParams& p, uint32_t seed) {
    std::mt19937 rng(seed);
    std::vector<ReadUnit> units;
    for (size_t i = 0; i < n; ++i) {
        ReadUnit u;
        u.id = i;
        const size_t len = 35 + rng() % 56;
        std::string s;
        if (i % 10 == 9) {
            s = random_dna(rng, len);
        } else {
            s = g.seq.substr(rng() % (g.seq.size() - len), len);
            if (rng() & 1) s = dna::reverse_complement_copy(s);
            s = damage_positional(s, p, rng);
        }
        u.r1 = synth_read("p" + std::to_string(seed) + "_" + std::to_string(i), s, ReadKind::Merged);
        units.push_back(std::move(u));
    }
    return units;
}

}  // namespace

TEST_CASE("align.damage_auto.estimates_a_positional_model") {
    // Synthetic merged reads with the positional damage of bench/sim_adna.py's defaults (0.3 at the
    // end, decay 0.35, floor 0.01): --damage auto converges near the truth from the default model,
    // with the same estimate on 1 and 4 threads. The site counts of the engine's alignments (CIGAR +
    // MD of the printed primaries) agree with their YD and damageable-site counts.
    const SynthGenome& g = genome();
    const DamageParams truth{0.3, 0.35, 0.01};
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);
    DamageParams est[2];
    for (const int threads : {1, 4}) {
        std::vector<std::vector<ReadUnit>> src = split(synth_positional_units(g, 12000, truth, 31), 1500);
        size_t next = 0;
        AlnOptions opt = constant_options(0.3, threads);
        opt.damage_decay = 0.1;
        opt.damage_floor = 0.1;
        Engine e(g.prefix, opt);
        DamageAutoOptions o;
        o.enabled = true;
        o.min_reads = 3000;
        o.chunk_units = 1000;
        std::vector<std::vector<ReadUnit>> buffered;
        const DamageEstimate d = estimate_damage(
            e, o,
            [&](std::vector<ReadUnit>& b) {
                if (next == src.size()) return false;
                b = std::move(src[next++]);
                return true;
            },
            buffered);
        CHECK(!d.fallback);
        CHECK(d.converged);
        CHECK(d.iterations.size() >= 2);
        CHECK(d.iterations[0].aligned_at == (DamageParams{0.3, 0.1, 0.1}));
        CHECK(std::fabs(d.params.end - truth.end) < 0.04);
        CHECK(std::fabs(d.params.decay - truth.decay) < 0.1);
        CHECK(std::fabs(d.params.floor - truth.floor) < 0.003);
        CHECK(d.summary().find("--damage auto: " + damage_params_string(d.params) + " (converged after") !=
              std::string::npos);
        est[threads == 4] = d.params;  // 0.2992 / 0.3400 / 0.0106 in 2 iterations
    }
    CHECK(est[0] == est[1]);

    // The binned counts of every informative primary equal its YD and damageable sites.
    {
        const std::vector<ReadUnit> units = synth_positional_units(g, 3000, truth, 32);
        AlnOptions opt = constant_options(0.3, 2);
        opt.damage_decay = 0.35;
        opt.damage_floor = 0.01;
        Engine e(g.prefix, opt);
        std::vector<UnitResult> res;
        e.align_batch(units, res);
        DamageAutoOptions o;
        size_t n_checked = 0;
        for (size_t i = 0; i < units.size(); ++i) {
            const AlnResult& a = res[i].r1;
            if (!damage_informative(a, o)) continue;
            CHECK(!a.md.empty());
            DamageCounts c;
            REQUIRE(c.add(a, units[i].r1, o));
            uint64_t s = 0, ev = 0;
            for (size_t b = 0; b < DamageCounts::kBins; ++b) {
                s += c.bin_sites[b];
                ev += c.bin_events[b];
            }
            CHECK_EQ(s, static_cast<uint64_t>(a.n_damageable));
            CHECK_EQ(ev, static_cast<uint64_t>(a.n_damage));
            CHECK_EQ(c.sites, s);
            ++n_checked;
        }
        CHECK(n_checked > 2000);
    }
    set_log_level(saved);
}

// ---- the pipelined batches (Aligner::submit / collect, DESIGN §8) ---------------------------------------

namespace {

/// Every field the writer prints, unit by unit.
void check_same_results(const std::vector<ReadUnit>& units, const std::vector<UnitResult>& x,
                        const std::vector<UnitResult>& y) {
    REQUIRE_EQ(x.size(), units.size());
    REQUIRE_EQ(y.size(), units.size());
    for (size_t i = 0; i < units.size(); ++i) {
        for (int m = 0; m < (units[i].paired ? 2 : 1); ++m) {
            const AlnResult& a = m ? x[i].r2 : x[i].r1;
            const AlnResult& b = m ? y[i].r2 : y[i].r1;
            check_same(a, b);
            CHECK(a.cigar == b.cigar);
            CHECK_EQ(a.md, b.md);
            CHECK_EQ(a.nm, b.nm);
        }
        CHECK_EQ(x[i].pair.proper, y[i].pair.proper);
    }
}

std::vector<uint64_t> ids_of(const std::vector<ReadUnit>& units) {
    std::vector<uint64_t> ids;
    for (const ReadUnit& u : units) ids.push_back(u.id);
    return ids;
}

}  // namespace

TEST_CASE("align.damage_auto.pipelined_batches") {
    // Batches submitted together (several pending: pass 1 of a batch overlaps the passes of the batch
    // before it) give the results of align_batch one batch at a time, on 1, 2 and 4 threads: pairs
    // pass their insert-size model on in submission order. Batches with no pairs and an empty batch in
    // between leave it alone. cancel_pending undoes the cancelled batches' insert-size models and
    // statistics: submitting them again gives the same results. count_statistics(false) applies to
    // the batches submitted while it is set.
    const SynthGenome& g = genome();
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);  // the insert-size lines of every batch
    std::vector<std::vector<ReadUnit>> batches = split(synth_units(g, 2400, 0.15, 61, 3), 150);
    batches.insert(batches.begin() + 4, std::vector<ReadUnit>{});
    batches.insert(batches.begin() + 6, synth_units(g, 100, 0.15, 62));  // no pairs
    std::vector<std::vector<uint64_t>> want_ids;
    for (const auto& b : batches) want_ids.push_back(ids_of(b));
    std::vector<std::vector<UnitResult>> want;
    EngineStats want_stats;
    InsertSizeEstimate want_isize;
    {
        Engine e(g.prefix, constant_options(0.3, 1));
        for (const auto& b : batches) {
            want.emplace_back();
            e.align_batch(b, want.back());
        }
        want_stats = e.stats();
        want_isize = e.last_insert_size();
    }
    CHECK(want_stats.isize_batches > 10);
    CHECK(want_stats.isize_failed < want_stats.isize_batches);
    for (const int threads : {1, 2, 4}) {
        Engine e(g.prefix, constant_options(0.3, threads));
        // Up to 5 pending, the oldest collected before the next is submitted.
        std::vector<ReadUnit> units;
        std::vector<UnitResult> results;
        size_t collected = 0;
        for (size_t k = 0; k <= batches.size(); ++k) {
            if (e.pending() == 5 || (k == batches.size() && e.pending() > 0)) {
                while (e.pending() > (k == batches.size() ? 0 : 4)) {
                    e.collect(units, results);
                    CHECK(ids_of(units) == want_ids[collected]);
                    check_same_results(units, results, want[collected]);
                    batches[collected] = std::move(units);
                    ++collected;
                }
            }
            if (k < batches.size()) {
                std::vector<ReadUnit> b = std::move(batches[k]);
                e.submit(b);
                CHECK(b.empty());
            }
        }
        CHECK_EQ(collected, batches.size());
        const EngineStats s = e.stats();
        CHECK_EQ(s.reads, want_stats.reads);
        CHECK_EQ(s.mapped, want_stats.mapped);
        CHECK_EQ(s.pairs, want_stats.pairs);
        CHECK_EQ(s.proper, want_stats.proper);
        CHECK_EQ(s.moved, want_stats.moved);
        CHECK_EQ(s.isize_batches, want_stats.isize_batches);
        CHECK_EQ(s.isize_failed, want_stats.isize_failed);
        CHECK_EQ(s.verified, want_stats.verified);
        CHECK_EQ(e.last_insert_size().model.avg, want_isize.model.avg);
        CHECK_THROWS_AS(e.collect(units, results), std::logic_error);

        // Cancelled: batches 3.. are given up after batch 2 was collected, then submitted again.
        Engine c(g.prefix, constant_options(0.3, threads));
        for (size_t k = 0; k < 3; ++k) {
            std::vector<ReadUnit> b = std::move(batches[k]);
            c.submit(b);
            c.collect(batches[k], results);
            check_same_results(batches[k], results, want[k]);
        }
        const EngineStats before = c.stats();
        for (size_t k = 3; k < 8; ++k) c.submit(batches[k]);
        if (threads == 2) {  // the later ones not counted: no difference in the results
            c.count_statistics(false);
            c.submit(batches[8]);
            c.count_statistics(true);
        }
        CHECK_THROWS_AS(c.restart_with_damage(0.3), std::logic_error);
        CHECK_THROWS_AS(c.align_batch(batches[9], results), std::logic_error);
        c.cancel_pending();
        for (size_t k = 3; k < (threads == 2 ? 9 : 8); ++k) {
            c.collect(batches[k], results);
            CHECK(ids_of(batches[k]) == want_ids[k]);
        }
        CHECK_EQ(c.pending(), size_t{0});
        CHECK_EQ(c.stats().reads, before.reads);
        CHECK_EQ(c.stats().isize_batches, before.isize_batches);
        for (size_t k = 3; k < batches.size(); ++k) {
            if (threads == 2 && k == 8) c.count_statistics(false);
            c.submit(batches[k]);
            if (threads == 2 && k == 8) c.count_statistics(true);
        }
        for (size_t k = 3; k < batches.size(); ++k) {
            c.collect(batches[k], results);
            check_same_results(batches[k], results, want[k]);
        }
        if (threads != 2) {
            CHECK_EQ(c.stats().reads, want_stats.reads);
            CHECK_EQ(c.stats().pairs, want_stats.pairs);
            CHECK_EQ(c.stats().isize_batches, want_stats.isize_batches);
        } else {
            CHECK(c.stats().reads < want_stats.reads);  // batch 8 not counted
        }
        CHECK_EQ(c.last_insert_size().model.avg, want_isize.model.avg);
    }
    set_log_level(saved);
}

TEST_CASE("align.damage_auto.speculative_sub_chunks") {
    // With more than one thread the estimation aligns the sub-chunks that follow the one it needs
    // speculatively (Engine::speculative_batches), and cancels those an iteration did not need: the
    // estimate, its iterations, the kept results and the buffered units are those of one thread
    // (no speculation), for any batch size; with pairs (aligned on their own in a reusable
    // iteration), without (the converged iteration reused), and with a coarse first iteration.
    const SynthGenome& g = genome();
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);
    struct Case {
        size_t pair_every;  // 0: no pairs
        int64_t first_reads;
        DamageAutoOptions::Model model;
    };
    const DamageParams curve{0.3, 0.35, 0.01};
    for (const Case& cs : {Case{0, 0, DamageAutoOptions::Model::Positional}, Case{4, -1, DamageAutoOptions::Model::Positional},
                           Case{0, -1, DamageAutoOptions::Model::Constant}, Case{5, 0, DamageAutoOptions::Model::Constant}}) {
        DamageAutoOptions o;
        o.enabled = true;
        o.model = cs.model;
        o.min_reads = 700;
        o.first_reads = cs.first_reads;
        o.chunk_units = 50;
        // Merged reads with positional damage, or (with pairs) the constant rate 0.12: the positional
        // fit then takes many iterations (each cancels the sub-chunks it did not need).
        const auto make_units = [&] {
            return o.positional() && cs.pair_every == 0 ? synth_positional_units(g, 4000, curve, 71)
                                                        : synth_units(g, 4000, 0.12, 71, cs.pair_every);
        };
        const std::vector<ReadUnit> all = make_units();
        DamageEstimate base;
        std::vector<std::vector<ReadUnit>> base_buffered;
        for (const auto& [threads, batch] : {std::pair<int, size_t>{1, 1000}, {4, 1000}, {2, 333}}) {
            std::vector<std::vector<ReadUnit>> src = split(make_units(), batch);
            size_t next = 0;
            AlnOptions opt = constant_options(0.3, threads);
            if (o.positional()) {
                opt.damage_decay = 0.1;
                opt.damage_floor = 0.1;
            }
            Engine e(g.prefix, opt);
            std::vector<std::vector<ReadUnit>> buffered;
            const DamageEstimate d = estimate_damage(
                e, o,
                [&](std::vector<ReadUnit>& b) {
                    if (next == src.size()) return false;
                    b = std::move(src[next++]);
                    return true;
                },
                buffered);
            CHECK_EQ(e.pending(), size_t{0});
            CHECK(!d.fallback);
            CHECK(d.iterations.size() >= 2);
            if (threads == 1) {
                base = d;
                base_buffered = std::move(buffered);
                CHECK_EQ(e.speculative_batches(), size_t{0});
                if (cs.pair_every == 0) CHECK(!d.reuse.empty());
                continue;
            }
            CHECK(e.speculative_batches() > 0);
            CHECK(d.params == base.params);
            CHECK_EQ(d.converged, base.converged);
            CHECK_EQ(d.set_units, base.set_units);
            CHECK_EQ(d.units_aligned, base.units_aligned);
            REQUIRE_EQ(d.iterations.size(), base.iterations.size());
            for (size_t i = 0; i < d.iterations.size(); ++i) {
                CHECK(d.iterations[i].aligned_at == base.iterations[i].aligned_at);
                CHECK(d.iterations[i].estimate == base.iterations[i].estimate);
                CHECK_EQ(d.iterations[i].units, base.iterations[i].units);
                CHECK_EQ(d.iterations[i].counts.reads, base.iterations[i].counts.reads);
                CHECK_EQ(d.iterations[i].counts.events, base.iterations[i].counts.events);
                CHECK_EQ(d.iterations[i].counts.sites, base.iterations[i].counts.sites);
                CHECK_EQ(d.iterations[i].coarse, base.iterations[i].coarse);
            }
            CHECK_EQ(d.reuse_from, base.reuse_from);
            CHECK(d.reuse_skip == base.reuse_skip);
            REQUIRE_EQ(d.reuse.size(), base.reuse.size());
            for (size_t i = 0; i < d.reuse.size(); ++i) {
                if (d.reuse_skip[i]) continue;
                check_same(d.reuse[i].r1, base.reuse[i].r1);
                CHECK(d.reuse[i].r1.cigar == base.reuse[i].r1.cigar);
            }
            // Every buffered unit is back in place, intact.
            std::vector<const ReadUnit*> x, y;
            for (const auto& b : buffered)
                for (const ReadUnit& u : b) x.push_back(&u);
            for (const auto& b : base_buffered)
                for (const ReadUnit& u : b) y.push_back(&u);
            const size_t n = std::min(x.size(), y.size());  // the batches pulled may differ at the end
            CHECK(n >= d.set_units);
            for (size_t i = 0; i < n; ++i) {
                CHECK_EQ(x[i]->id, y[i]->id);
                CHECK_EQ(x[i]->r1.seq, y[i]->r1.seq);
                CHECK_EQ(x[i]->r2.seq, y[i]->r2.seq);
                CHECK_EQ(x[i]->r1.name, all[x[i]->id].r1.name);
            }
        }
    }
    set_log_level(saved);
}

// --damage auto (align/damage_auto.hpp): the informative-read filter, the iteration logic on a fake
// aligner with a known fixed point (convergence, wrap-around over a small input, fallback, the
// iteration cap, --damage-est-max), Engine::restart_with_damage against a fresh engine (singles and
// pairs), and the estimate on synthetic reads with a known constant rate (both rules, threads).
#include "test.hpp"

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
#include <utility>
#include <vector>

using namespace brewery;
using brewery_test::TempDir;

namespace {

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
/// are unmapped. Records every rate it is restarted with.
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
            if (units[i].id >= dead_) continue;
            results[i].r1 = informative_hit(static_cast<int>(std::lround(1000.0 * f)), 1000);
            if (units[i].paired) results[i].r2 = results[i].r1;
        }
    }
    void restart_with_damage(double delta) override {
        rate_ = delta;
        rates.push_back(delta);
    }
    std::vector<double> rates;
    std::vector<uint64_t> aligned;  ///< unit ids in the order aligned
    std::vector<std::pair<uint64_t, size_t>> chunks;  ///< (first unit id, size) of every align_batch call

private:
    std::vector<RefSeq> refs_;
    double target_, slope_;
    uint64_t dead_;
    double rate_ = -1.0;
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
        CHECK_EQ(it.aligned_at, at);
        const double f = target + slope * (at - target);
        DamageCounts c;
        c.events = static_cast<uint64_t>(std::lround(1000.0 * f));
        c.sites = 1000;
        CHECK_EQ(it.estimate, c.rate());
        const bool last = i + 1 == e.iterations.size();
        if (!last) CHECK(std::fabs(it.estimate - at) >= tol);
        if (last && e.converged) CHECK(std::fabs(it.estimate - at) < tol);
        at = it.estimate;
    }
    if (!e.iterations.empty()) CHECK_EQ(e.delta, e.iterations.back().estimate);
}

uint64_t count_units(const std::vector<std::vector<ReadUnit>>& buffered) {
    uint64_t n = 0;
    for (const auto& b : buffered) n += b.size();
    return n;
}

}  // namespace

TEST_CASE("align.damage_auto.informative_reads") {
    DamageAutoOptions o;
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
    DamageAutoOptions o;
    o.min_reads = 2000;
    o.chunk_units = 1000;
    std::vector<std::vector<ReadUnit>> buffered;
    const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
    CHECK(e.converged);
    CHECK(!e.fallback);
    CHECK(!e.input_ended);
    REQUIRE_EQ(e.iterations.size(), size_t{5});
    check_chain(e, 0.1, 0.5, o.tol);
    CHECK(std::fabs(e.iterations[0].estimate - 0.2) < 1e-9);
    for (const DamageIteration& it : e.iterations) CHECK_EQ(it.counts.reads, uint64_t{2000});
    CHECK(std::fabs(e.delta - 0.1) < 0.01);
    // Restarted at the start rate and after every iteration but the last.
    REQUIRE_EQ(fa.rates.size(), size_t{5});
    CHECK_EQ(fa.rates[0], 0.3);
    CHECK_EQ(fa.rates[4], e.iterations[3].estimate);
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
                DamageAutoOptions o;
                o.min_reads = 700;
                o.chunk_units = 256;
                o.max_units = max_units;
                std::vector<std::vector<ReadUnit>> buffered;
                const DamageEstimate e = estimate_damage(fa, o, in.source(), buffered);
                CHECK(!e.fallback);
                if (ref_delta < 0.0) {
                    ref_chunks = fa.chunks;
                    ref_delta = e.delta;
                    for (size_t k = 0; k + 1 < fa.chunks.size(); ++k)
                        CHECK(fa.chunks[k].second == o.chunk_units ||
                              fa.chunks[k].first + fa.chunks[k].second == std::min(n, max_units));
                } else {
                    CHECK(fa.chunks == ref_chunks);
                    CHECK_EQ(e.delta, ref_delta);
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
    DamageAutoOptions o;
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

TEST_CASE("align.damage_auto.fallback_and_limits") {
    DamageAutoOptions o;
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
        CHECK_EQ(e.delta, o.fallback);
        CHECK_EQ(e.partial.reads, uint64_t{300});
        CHECK_EQ(fa.aligned.size(), size_t{1000});  // one pass only
        CHECK_EQ(count_units(buffered), uint64_t{1000});
        CHECK(e.summary().find("fallback rate 0.3000") != std::string::npos);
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

    // Not under the positional model or --bwa-compat.
    AlnOptions pos = constant_options(0.3);
    pos.damage_decay = 0.1;
    Engine p(g.prefix, pos);
    CHECK_THROWS_AS(p.restart_with_damage(0.1), Error);
    AlnOptions compat = constant_options(0.3);
    compat.bwa_compat = true;
    Engine c(g.prefix, compat);
    CHECK_THROWS_AS(c.restart_with_damage(0.1), Error);
    CHECK_THROWS_AS(warm.restart_with_damage(1.0), Error);
    set_log_level(saved);
}

TEST_CASE("align.damage_auto.estimates_a_known_rate") {
    // Synthetic reads with a constant rate (C->T and G->A in reference orientation): the estimate
    // converges near the true rate from the provisional 0.3, the same with 1 and 4 threads; rule (a)
    // alone is biased low (it drops the most damaged reads).
    const SynthGenome& g = genome();
    for (const double truth : {0.05, 0.15}) {
        DamageAutoOptions o;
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
            CHECK(std::fabs(d.delta - truth) < 0.005);  // 0.0502, 0.1507
            est[threads == 4] = d.delta;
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
        CHECK(a.delta <= est[0]);
        if (truth >= 0.15) CHECK(a.delta < truth - 0.03);  // 0.0488, 0.1063
    }
}

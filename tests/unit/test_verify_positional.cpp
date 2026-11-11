// The positional damage model (DESIGN §5.6): rate tables, read orientation on both strands and
// for every read type, ds vs ss libraries, the Poisson-binomial tail against brute force, the
// banded DP with positional costs and the positional rule (b) against exhaustive enumeration, and
// the equivalence with the constant model when the rate does not depend on the position.
#include "align/banded.hpp"
#include "align/scoring.hpp"
#include "align/verify.hpp"

#include "test.hpp"
#include "verify_test_util.hpp"

#include <algorithm>
#include <cstdio>
#include <cmath>
#include <random>
#include <string>
#include <tuple>

using namespace brewery;
using namespace verify_test;

namespace {

constexpr uint8_t A = 0, C = 1, G = 2, T = 3;

bool close(double a, double b, double rel = 1e-12) { return std::fabs(a - b) <= rel * std::max(1.0, std::fabs(b)); }

/// P(X >= d) by summing all 2^n outcomes.
double brute_tail(const std::vector<double>& p, int d) {
    const size_t n = p.size();
    double sum = 0.0;
    for (uint64_t mask = 0; mask < (uint64_t{1} << n); ++mask) {
        if (__builtin_popcountll(mask) < d) continue;
        double pr = 1.0;
        for (size_t k = 0; k < n; ++k) pr *= (mask >> k) & 1 ? p[k] : 1.0 - p[k];
        sum += pr;
    }
    return sum;
}

/// Positional dmg_score and tail of an alignment given as an op string (read order) against a
/// target in read orientation, written independently of banded.cpp.
void positional_counts(const std::vector<uint8_t>& read, const std::vector<uint8_t>& target, int tbeg,
                       const std::string& ops, const DamageProfile& prof, DiffCounts& d) {
    std::vector<double> p;
    int score = 0, a = 0, j = tbeg;
    for (const char op : ops) {
        if (op == 'M') {
            const uint8_t r = target[static_cast<size_t>(j)], q = read[static_cast<size_t>(a)];
            if (is_damageable(r, q)) {
                p.push_back(prof.delta(a, q));
                if (classify_base(r, q) == BaseClass::Damage) score += prof.cost(a, q);
            }
            ++a;
            ++j;
        } else if (op == 'I') {
            ++a;
        } else {
            ++j;
        }
    }
    d.dmg_score = score;
    d.dmg_tail = poisson_binomial_tail(p.data(), static_cast<int>(p.size()), d.n_damage);
}

struct Cand {
    int tbeg = 0, tend = 0;
    std::string ops;
    DiffCounts diffs;
    int score = 0;
};

/// Every admissible alignment of the read (bwa's gap rules, as in test_verify_banded.cpp's
/// enumerator but written as a direct recursion over read order).
class Enumerator {
public:
    Enumerator(const std::vector<uint8_t>& read, const std::vector<uint8_t>& target, const GapRules& r,
               const ScoringParams& sp, const DamageProfile* prof)
        : read_(read), target_(target), r_(r), sp_(sp), prof_(prof) {}

    std::vector<Cand> run() {
        for (int j0 = 0; j0 <= static_cast<int>(target_.size()); ++j0) {
            tbeg_ = j0;
            rec(0, j0, 'M', 0, 0);
        }
        return out_;
    }

private:
    // a: read bases consumed; a gap operation at read index a with t operations before it needs
    // i = len-1-a >= iskip + t and len - i >= iskip + t.
    void rec(int a, int j, char state, int go, int ge) {
        const int len = static_cast<int>(read_.size()), tlen = static_cast<int>(target_.size());
        if (a == len) {
            if (ops_.empty() || ops_.front() != 'M' || ops_.back() != 'M') return;
            Cand c;
            c.tbeg = tbeg_;
            c.tend = j;
            c.ops = ops_;
            int q = 0, x = tbeg_;
            for (size_t k = 0; k < ops_.size(); ++k) {
                const bool new_gap = k == 0 || ops_[k - 1] != ops_[k];
                if (ops_[k] == 'M') {
                    const uint8_t rb = target_[static_cast<size_t>(x)], qb = read_[static_cast<size_t>(q)];
                    const BaseClass cls = classify_base(rb, qb);
                    c.diffs.n_damage += cls == BaseClass::Damage;
                    c.diffs.n_mm_other += cls == BaseClass::Other;
                    c.diffs.n_tv += qb > 3 || ((rb ^ qb) & 1);
                    c.diffs.n_damageable += is_damageable(rb, qb);
                    ++q;
                    ++x;
                } else {
                    (new_gap ? c.diffs.n_gapo : c.diffs.n_gape) += 1;
                    if (ops_[k] == 'I') ++q;
                    else ++x;
                }
            }
            if (prof_) positional_counts(read_, target_, tbeg_, ops_, *prof_, c.diffs);
            c.score = dna_score(c.diffs, sp_);
            out_.push_back(std::move(c));
            return;
        }
        const int t = go + ge, i = len - 1 - a;
        const bool gap_ok = i >= r_.indel_end_skip + t && len - i >= r_.indel_end_skip + t;
        if (j < tlen) step('M', a + 1, j + 1, 'M', go, ge);
        if (!gap_ok) return;
        if (state == 'M' && go < r_.max_gapo) {
            step('I', a + 1, j, 'I', go + 1, ge);
            if (j < tlen) step('D', a, j + 1, 'D', go + 1, ge);
        } else if (state == 'I' && ge < r_.max_gape) {
            step('I', a + 1, j, 'I', go, ge + 1);
        } else if (state == 'D' && ge < r_.max_gape && j < tlen) {
            step('D', a, j + 1, 'D', go, ge + 1);
        }
    }
    void step(char op, int a, int j, char state, int go, int ge) {
        ops_.push_back(op);
        rec(a, j, state, go, ge);
        ops_.pop_back();
    }

    const std::vector<uint8_t>& read_;
    const std::vector<uint8_t>& target_;
    const GapRules& r_;
    const ScoringParams& sp_;
    const DamageProfile* prof_;
    std::vector<Cand> out_;
    std::string ops_;
    int tbeg_ = 0;
};

/// banded.hpp's documented order: score, |end - anchor|, end (leftmost forward), gap opens,
/// extensions, then the gap placement read from the 3' end (forward M > D > I, reverse D > I > M).
const Cand* choose(const std::vector<const Cand*>& cands, const GappedProblem& pb) {
    if (cands.empty()) return nullptr;
    auto key = [&](const Cand* c) {
        return std::make_tuple(c->score, std::abs(c->tend - pb.anchor_end), pb.reverse ? -c->tend : c->tend,
                               c->diffs.n_gapo, c->diffs.n_gape);
    };
    auto rank = [&](char op) {
        return pb.reverse ? (op == 'D' ? 2 : op == 'I' ? 1 : 0) : (op == 'M' ? 2 : op == 'D' ? 1 : 0);
    };
    auto later = [&](const Cand* x, const Cand* y) {
        return std::lexicographical_compare(x->ops.rbegin(), x->ops.rend(), y->ops.rbegin(), y->ops.rend(),
                                            [&](char p, char q) { return rank(p) < rank(q); });
    };
    const Cand* best = cands.front();
    for (const Cand* c : cands)
        if (key(c) < key(best) || (key(c) == key(best) && later(best, c))) best = c;
    return best;
}

std::vector<uint8_t> damaged_read(std::mt19937& rng, const std::vector<uint8_t>& target, int len) {
    std::uniform_int_distribution<int> pct(0, 99);
    std::vector<uint8_t> read;
    size_t j = target.size() > static_cast<size_t>(len) ? rng() % (target.size() - static_cast<size_t>(len) + 1) : 0;
    while (static_cast<int>(read.size()) < len) {
        const int x = pct(rng);
        uint8_t b = j < target.size() ? target[j] : static_cast<uint8_t>(rng() & 3);
        if (x < 5) {
            ++j;
            continue;
        }
        if (x < 10) {
            read.push_back(static_cast<uint8_t>(rng() & 3));
            continue;
        }
        if (x < 40) b = b == C ? T : b == G ? A : b;      // damage (heavy, anywhere)
        else if (x < 46) b = static_cast<uint8_t>(rng() & 3);
        else if (x < 47) b = 4;
        read.push_back(b);
        ++j;
    }
    return read;
}

DamageModel random_model(std::mt19937& rng, const ScoringParams& sp) {
    static const double kEnd[] = {0.3, 0.5, 0.15, 0.9};
    static const double kDecay[] = {0.3, 0.6, 0.1, 1.0};
    static const double kFloor[] = {0.01, 0.05, 0.001, 0.02};
    return DamageModel(kEnd[rng() % 4], kDecay[rng() % 4], kFloor[rng() % 4], rng() % 3 == 0, sp.s_mm);
}

}  // namespace

TEST_CASE("align.verify.positional_table_values") {
    const DamageModel m(0.3, 0.3, 0.01, false, 30);
    REQUIRE(m.positional());
    CHECK_EQ(m.rate(0), 0.3);
    CHECK(close(m.rate(1), 0.01 + 0.29 * 0.7));
    CHECK(close(m.rate(2), 0.01 + 0.29 * 0.49));
    CHECK(close(m.rate(200), 0.01));
    CHECK_EQ(m.cost_at(0), 5);                                          // round(5.23)
    CHECK_EQ(m.cost_at(1), static_cast<int>(std::round(-10 * std::log10(0.213))));  // 7
    CHECK_EQ(m.cost_at(1), 7);
    CHECK_EQ(m.cost_at(500), 20);                                       // floor 0.01 -> 20
    CHECK_EQ(m.floor_cost(), 20);
    for (int x = 0; x < 1500; x += 37) {
        CHECK_EQ(m.rate_at(x), m.rate(x));  // table and on-demand values agree, also past the table
        CHECK_EQ(m.cost_at(x), m.cost_of_rate(m.rate(x)));
    }
    // Capped at s_mm: a floor of 1e-4 costs 40 > 30.
    const DamageModel low(0.3, 0.5, 1e-4, false, 30);
    CHECK_EQ(low.cost_at(100), 30);
    CHECK_EQ(low.cost_of_rate(0.0), 30);
    // The constant model: decay 0, or --bwa-compat.
    CHECK(!DamageModel(0.3, 0.0, 0.01, false, 30).positional());
    CHECK(!DamageModel(0.3, 0.3, 0.01, false, 30, true).positional());
    // from_options.
    AlnOptions o;
    o.damage = 0.4;
    o.damage_decay = 0.25;
    o.damage_floor = 0.02;
    o.ss_library = true;
    const DamageModel fo = DamageModel::from_options(o, ScoringParams::from_options(o));
    CHECK(fo.positional());
    CHECK(fo.ss_library());
    CHECK_EQ(fo.rate(0), 0.4);
    CHECK_EQ(fo.floor(), 0.02);
    o.bwa_compat = true;
    CHECK(!DamageModel::from_options(o, ScoringParams::from_options(o)).positional());

    // Curves per read type (L = 10), ds library: merged C->T from 5', G->A from 3'.
    const int L = 10;
    const DamageProfile both = m.profile(DamageEnds::Both, L);
    CHECK_EQ(both.delta(0, T), 0.3);
    CHECK_EQ(both.delta(0, C), 0.3);       // a read C at a ref C is the same kind of site
    CHECK_EQ(both.delta(L - 1, T), m.rate(L - 1));
    CHECK_EQ(both.delta(L - 1, A), 0.3);   // G->A at the 3' end
    CHECK_EQ(both.delta(0, A), m.rate(L - 1));
    CHECK_EQ(both.delta(3, G), m.rate(L - 4));
    CHECK_EQ(both.cost(0, T), 5);
    CHECK_EQ(both.cost(L - 1, A), 5);
    // Mates: C->T from their own 5' end, G->A flat at the floor.
    for (DamageEnds e : {DamageEnds::Mate1, DamageEnds::Mate2}) {
        const DamageProfile mate = m.profile(e, L);
        CHECK_EQ(mate.delta(0, T), 0.3);
        CHECK_EQ(mate.delta(L - 1, T), m.rate(L - 1));
        CHECK_EQ(mate.delta(L - 1, A), 0.01);
        CHECK_EQ(mate.delta(0, A), 0.01);
        CHECK_EQ(mate.cost(L - 1, A), 20);
    }
    // ss library: C->T at both ends of merged reads, G->A flat; mate 1 C->T from 5'; mate 2 the
    // molecule's 3' C->T as G->A at its own 5' end.
    const DamageModel ss(0.3, 0.3, 0.01, true, 30);
    const DamageProfile ssb = ss.profile(DamageEnds::Both, L);
    CHECK_EQ(ssb.delta(0, T), 0.3);
    CHECK_EQ(ssb.delta(L - 1, T), 0.3);
    CHECK_EQ(ssb.delta(4, T), ss.rate(4));
    CHECK_EQ(ssb.delta(6, C), ss.rate(3));
    CHECK_EQ(ssb.delta(L - 1, A), 0.01);
    CHECK_EQ(ssb.delta(0, G), 0.01);
    const DamageProfile ss1 = ss.profile(DamageEnds::Mate1, L), ss2 = ss.profile(DamageEnds::Mate2, L);
    CHECK_EQ(ss1.delta(0, T), 0.3);
    CHECK_EQ(ss1.delta(L - 1, T), ss.rate(L - 1));
    CHECK_EQ(ss1.delta(0, A), 0.01);
    CHECK_EQ(ss2.delta(0, T), 0.01);
    CHECK_EQ(ss2.delta(0, A), 0.3);
    CHECK_EQ(ss2.delta(L - 1, A), ss.rate(L - 1));
}

TEST_CASE("align.verify.positional_tail_vs_brute_force") {
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int iter = 0; iter < 400; ++iter) {
        const int n = static_cast<int>(rng() % 13);
        std::vector<double> p(static_cast<size_t>(n));
        for (double& x : p) x = rng() % 5 == 0 ? (rng() % 2 ? 0.0 : 1.0) : u(rng) * (rng() % 2 ? 1.0 : 0.05);
        for (int d = -1; d <= n + 1; ++d) {
            const double want = d <= 0 ? 1.0 : brute_tail(p, d);
            const double got = poisson_binomial_tail(p.data(), n, d);
            if (!close(got, want, 1e-11)) {
                brewery_test::record_failure(__FILE__, __LINE__,
                                             "tail n=" + std::to_string(n) + " d=" + std::to_string(d) + ": " +
                                                 std::to_string(got) + " vs " + std::to_string(want));
                break;
            }
        }
    }
    // Truncation does not change the values: tails of a longer vector equal the shorter one's.
    std::vector<double> p(40);
    for (double& x : p) x = u(rng) * 0.3;
    for (int d = 1; d <= 12; ++d) {
        std::vector<double> t(12, 0.0);
        for (double x : p) pb_add_site(t.data(), 12, x);
        CHECK_EQ(t[static_cast<size_t>(d) - 1], poisson_binomial_tail(p.data(), 40, d));
    }
    // A long site list (heap buffer) against the binomial.
    std::vector<double> q(300, 0.2);
    CHECK(poisson_binomial_tail(q.data(), 300, 100) < 1e-3);
    CHECK(poisson_binomial_tail(q.data(), 300, 40) > 0.99);
}

TEST_CASE("align.verify.positional_constant_rate_matches_binomial_rule") {
    // floor == damage: the positional rule's tail test equals the constant model's d <= d_max(m)
    // (both are P(Binomial(m, delta) >= d) >= fnr), and every damage event costs s_dmg.
    for (const double delta : {0.3, 0.05, 0.6}) {
        for (const double fnr : {0.01, 0.04}) {
            const DamageBudget budget(delta, fnr, 128);
            const DamageModel m(delta, 0.4, delta, false, 30);
            const ScoringParams sp = [&] {
                AlnOptions o;
                o.damage = delta;
                return ScoringParams::from_options(o);
            }();
            const DamageProfile prof = m.profile(DamageEnds::Both, 100);
            for (int i = 0; i < 100; i += 7) {
                CHECK_EQ(prof.delta(i, T), delta);
                CHECK_EQ(prof.cost(i, A), sp.s_dmg);
            }
            for (int mm = 0; mm <= 100; ++mm) {
                const std::vector<double> p(static_cast<size_t>(mm), delta);
                for (int d = 1; d <= mm; ++d) {
                    const double tail = poisson_binomial_tail(p.data(), mm, d);
                    if (std::fabs(tail - fnr) < 1e-9 * fnr) continue;  // a boundary tie of the two sums
                    if ((tail >= fnr) != (d <= budget.d_max(mm))) {
                        brewery_test::record_failure(__FILE__, __LINE__,
                                                     "delta " + std::to_string(delta) + " m " + std::to_string(mm) +
                                                         " d " + std::to_string(d));
                        return;
                    }
                }
            }
        }
    }
}

TEST_CASE("align.verify.positional_orientation_both_strands") {
    // A read with a C->T at its 5' end and a G->A at its 3' end, aligned to both strands: the
    // damage is scored in read orientation whatever the strand, by count_ungapped (forward
    // orientation + reverse flag), the packed verifier and the gapped DP alike.
    brewery_test::TempDir dir;
    std::mt19937 rng(99);
    std::string seq(400, 'A');
    for (char& c : seq) c = "ACGT"[rng() & 3];
    const std::string prefix = dir.file("ref.fa");
    const std::vector<uint8_t> f = write_bwa_reference(prefix, {{"c0", seq}});
    const Reference ref(prefix);
    const int64_t l_pac = ref.l_pac();

    const int len = 40;
    for (const bool ss : {false, true}) {
        const DamageModel mdl(0.4, 0.5, 0.01, ss, 30);
        for (const DamageEnds ends : {DamageEnds::Both, DamageEnds::Mate1, DamageEnds::Mate2}) {
            const DamageProfile prof = mdl.profile(ends, len);
            for (const bool reverse : {false, true}) {
                // A locus whose read-orientation target starts with C and ends with G.
                int64_t pos = -1;
                std::vector<uint8_t> target;
                for (int64_t p = 0; p + len <= l_pac && pos < 0; ++p) {
                    std::vector<uint8_t> w(f.begin() + p, f.begin() + p + len);
                    if (reverse) w = revcomp(w);
                    if (w[0] == C && w[len - 1] == G && w[len / 2] == C) {
                        pos = p;
                        target = w;
                    }
                }
                REQUIRE(pos >= 0);
                std::vector<uint8_t> read = target;  // read orientation
                read[0] = T;                         // C->T at the 5' end
                read[len - 1] = A;                   // G->A at the 3' end
                read[len / 2] = T;                   // an interior C->T
                const int want_score = prof.cost(0, T) + prof.cost(len - 1, A) + prof.cost(len / 2, T);

                const DiffCounts in_read = count_ungapped(read.data(), len, target.data(), &prof, false);
                CHECK_EQ(in_read.n_damage, 3);
                CHECK_EQ(in_read.dmg_score, want_score);
                // Forward orientation (the read reverse-complemented on the reverse strand).
                const std::vector<uint8_t> fwd_read = reverse ? revcomp(read) : read;
                const std::vector<uint8_t> fwd_ref(f.begin() + pos, f.begin() + pos + len);
                const DiffCounts in_fwd = count_ungapped(fwd_read.data(), len, fwd_ref.data(), &prof, reverse);
                CHECK_EQ(in_fwd.dmg_score, want_score);
                CHECK_EQ(in_fwd.dmg_tail, in_read.dmg_tail);
                CHECK_EQ(count_aligned({}, fwd_read.data(), len, fwd_ref.data(), &prof, reverse).dmg_score, want_score);

                // The verifier (packed and unpacked) with a positional rule that accepts it.
                DamageBudget budget(0.4, 0.01, 64);
                DamageRule rule(budget);
                rule.set_positional(prof, 0.01, read.data(), len);
                VerifyParams vp;
                vp.max_gapo = 2;
                vp.max_gape = 6;
                vp.with_md = false;
                const Verifier ver(ref, vp);
                PackedRead packed;
                packed.assign(read.data(), len);
                const uint64_t sa = static_cast<uint64_t>(reverse ? pos : 2 * l_pac - pos - len);
                for (const int gapped : {0, 1, 2}) {
                    DnaAln a;
                    const bool ok = gapped == 1 ? ver.verify(read.data(), len, sa, 0, 0, true, 6, 6, rule, a)
                                    : gapped == 0 ? ver.verify(read.data(), packed, len, sa, 0, 0, false, 6, 6, rule, a)
                                                  : ver.verify(read.data(), len, sa, 0, 0, false, 6, 6, rule, a);
                    REQUIRE(ok);
                    CHECK_EQ(a.reverse, reverse);
                    CHECK_EQ(a.fwd_pos, pos);
                    CHECK_EQ(a.diffs.n_damage, 3);
                    CHECK_EQ(a.diffs.dmg_score, want_score);
                    CHECK_EQ(a.score, want_score);
                }
                // The site types in read orientation: a 5' C->T of a mate 2 in an ss library is at
                // the floor rate (its excess is G->A), as is a merged read's 5' G->A (ds).
                if (ends == DamageEnds::Both && !ss) CHECK_EQ(prof.cost(0, T), mdl.cost_at(0));
                if (ends == DamageEnds::Mate2 && ss) CHECK_EQ(prof.cost(0, T), mdl.floor_cost());
            }
        }
    }
}

TEST_CASE("align.verify.positional_banded_vs_exhaustive") {
    // align() with positional costs: the exact lowest-score alignment; align_accepted() with the
    // positional rule (b): the lowest-score accepted alignment, against every admissible alignment.
    std::mt19937 rng(20261111);
    GappedAligner aligner;
    int n_cases = 0, n_found = 0, n_rule_b_only = 0, n_gapped = 0, n_rejected_first = 0, failures = 0, n_window_worse = 0;
    for (int iter = 0; iter < 6000 && failures < 5; ++iter) {
        // Every other case: a longer read against a low-complexity target (tandem repeats of a
        // C/G-rich unit), where many gap placements reach the same cell with different site
        // sets, damage scores and tails, and cheap gaps make them compete.
        const bool repeats = iter % 2 == 1;
        const int len = repeats ? 16 + static_cast<int>(rng() % 9) : 9 + static_cast<int>(rng() % 10);
        const int tlen = len - 1 + static_cast<int>(rng() % 6);
        std::vector<uint8_t> target(static_cast<size_t>(tlen));
        if (repeats) {
            static const std::vector<std::vector<uint8_t>> kUnits = {{C, G}, {C, C, T}, {G, A, C}, {C, G, G, T}, {C}};
            const std::vector<uint8_t>& u = kUnits[rng() % kUnits.size()];
            for (size_t k = 0; k < target.size(); ++k) target[k] = rng() % 10 == 0 ? static_cast<uint8_t>(rng() & 3) : u[k % u.size()];
        } else {
            for (auto& c : target) c = static_cast<uint8_t>(rng() & 3);
        }
        const std::vector<uint8_t> read = damaged_read(rng, target, len);
        GapRules rules;
        rules.max_gapo = static_cast<int>(rng() % 3);
        rules.max_gape = static_cast<int>(rng() % 3);
        rules.indel_end_skip = 1 + static_cast<int>(rng() % 3);
        ScoringParams sp;
        if (repeats || rng() % 3 == 0) sp.s_gapo = 20, sp.s_gape = 10;
        const DamageModel model = random_model(rng, sp);
        const DamageEnds ends = static_cast<DamageEnds>(rng() % 3);
        const DamageProfile prof = model.profile(ends, len);
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        pb.reverse = rng() % 2 == 0;
        pb.anchor_end = static_cast<int>(rng() % static_cast<unsigned>(tlen + 1));
        pb.pin_beg = rng() % 3 == 0;
        pb.damage = &prof;
        const int max_diff = static_cast<int>(rng() % 4);
        const int ry_max_diff = rng() % 4 == 0 ? static_cast<int>(rng() % 2) : max_diff;
        static const double kFnr[] = {0.01, 0.1, 0.3, 0.5, 0.7};
        const double fnr = kFnr[rng() % 5];
        const DamageBudget budget(0.3, fnr, 64);
        DamageRule rule(budget);
        rule.set_positional(prof, fnr, read.data(), len);
        if (rng() % 5 == 0) rule.set_min_informative(static_cast<int>(rng() % 4));

        std::vector<Cand> all = Enumerator(read, target, rules, sp, &prof).run();
        all.erase(std::remove_if(all.begin(), all.end(), [&](const Cand& c) { return pb.pin_beg && c.tbeg != 0; }),
                  all.end());
        ++n_cases;
        // align(): the exhaustive optimum, exactly (positional costs, canonical tie-breaking).
        std::vector<const Cand*> ptrs;
        for (const Cand& c : all) ptrs.push_back(&c);
        const Cand* opt = choose(ptrs, pb);
        GappedAln got;
        const bool found = aligner.align(pb, rules, sp, got);
        if (found != (opt != nullptr) ||
            (found && (got.tbeg != opt->tbeg || got.tend != opt->tend || std::string(got.ops.begin(), got.ops.end()) != opt->ops ||
                       got.score != opt->score || got.diffs.dmg_score != opt->diffs.dmg_score ||
                       got.diffs.dmg_tail != opt->diffs.dmg_tail))) {
            ++failures;
            brewery_test::record_failure(__FILE__, __LINE__,
                                         "align() with positional costs: read " + letters(read) + " target " +
                                             letters(target) + " expected " + (opt ? opt->ops + " score " + std::to_string(opt->score) : "none") +
                                             " got " + (found ? std::string(got.ops.begin(), got.ops.end()) + " score " + std::to_string(got.score) : "none"));
            continue;
        }
        if (!found) continue;
        n_rejected_first += !accept(got.diffs, max_diff, rule, sp, ry_max_diff);

        std::vector<const Cand*> accepted, rule_a;
        for (const Cand& c : all) {
            if (accept(c.diffs, max_diff, rule, sp, ry_max_diff)) accepted.push_back(&c);
            if (accept_rule_a(c.diffs, max_diff, sp, ry_max_diff)) rule_a.push_back(&c);
        }
        const Cand* best = choose(accepted, pb);
        GappedAln acc;
        const bool acc_found = aligner.align_accepted(pb, rules, sp, max_diff, ry_max_diff, rule, acc);
        if (acc_found != (best != nullptr) ||
            (acc_found && (acc.score != best->score || !accept(acc.diffs, max_diff, rule, sp, ry_max_diff)))) {
            ++failures;
            brewery_test::record_failure(
                __FILE__, __LINE__,
                "align_accepted (positional) differs from the exhaustive accepted optimum: read " + letters(read) +
                    " target " + letters(target) + " max_diff " + std::to_string(max_diff) + " expected " +
                    (best ? best->ops + " @" + std::to_string(best->tbeg) + " score " + std::to_string(best->score) : "none") +
                    " got " + (acc_found ? std::string(acc.ops.begin(), acc.ops.end()) + " score " + std::to_string(acc.score) : "none"));
            continue;
        }
        if (!acc_found) continue;
        ++n_found;
        n_gapped += acc.diffs.n_gapo > 0;
        // The returned alignment is one of the enumerated ones, with the same counts and tail.
        const auto it = std::find_if(all.begin(), all.end(), [&](const Cand& c) {
            return c.tbeg == acc.tbeg && c.tend == acc.tend && c.ops == std::string(acc.ops.begin(), acc.ops.end());
        });
        CHECK(it != all.end());
        if (it != all.end()) {
            CHECK(it->diffs == acc.diffs);
            CHECK_EQ(it->diffs.dmg_tail, acc.diffs.dmg_tail);
        }
        const Cand* best_a = choose(rule_a, pb);
        n_rule_b_only += !best_a || best_a->score > acc.score;

        // The window query (win_diff < max_diff): the lowest-score accepted alignment with at most
        // win_diff window differences (dna_diffs), which may score worse than `acc`.
        if (max_diff > 0) {
            const int win = static_cast<int>(rng() % static_cast<unsigned>(max_diff));
            std::vector<const Cand*> in_win;
            for (const Cand* c : accepted)
                if (dna_diffs(c->diffs, sp) <= win) in_win.push_back(c);
            const Cand* best_w = choose(in_win, pb);
            GappedAln wa;
            const bool w_found = aligner.align_accepted(pb, rules, sp, max_diff, ry_max_diff, rule, wa, win);
            if (w_found != (best_w != nullptr) ||
                (w_found && (wa.score != best_w->score || dna_diffs(wa.diffs, sp) > win ||
                             !accept(wa.diffs, max_diff, rule, sp, ry_max_diff)))) {
                ++failures;
                brewery_test::record_failure(
                    __FILE__, __LINE__,
                    "align_accepted (positional, win_diff " + std::to_string(win) + ") differs from the exhaustive: read " +
                        letters(read) + " target " + letters(target) + " max_diff " + std::to_string(max_diff) +
                        " expected " + (best_w ? best_w->ops + " score " + std::to_string(best_w->score) : "none") +
                        " got " + (w_found ? std::string(wa.ops.begin(), wa.ops.end()) + " score " + std::to_string(wa.score) : "none"));
                continue;
            }
            n_window_worse += w_found && wa.score > acc.score;
        }
    }
    std::fprintf(stderr, "    %d window queries scored above the accepted optimum\n", n_window_worse);
    CHECK(n_window_worse > 2);
    CHECK(n_cases >= 6000 || failures > 0);
    CHECK(n_rejected_first > 300);
    CHECK(n_rule_b_only > 100);
    CHECK(n_gapped > 30);
    CHECK(n_found > 500);
}

TEST_CASE("align.verify.positional_flat_equals_constant_model") {
    // floor == damage with decay > 0: positional code, constant rates. Scores equal the constant
    // model's, and so does acceptance (up to a boundary tie of the two tail sums, which these
    // random cases never hit), for the gapped DP and the ungapped counts.
    std::mt19937 rng(31337);
    GappedAligner aligner;
    int n_same = 0, n_found = 0;
    for (int iter = 0; iter < 1500; ++iter) {
        const int len = 9 + static_cast<int>(rng() % 8);
        const int tlen = len - 1 + static_cast<int>(rng() % 6);
        std::vector<uint8_t> target(static_cast<size_t>(tlen));
        for (auto& c : target) c = static_cast<uint8_t>(rng() & 3);
        const std::vector<uint8_t> read = damaged_read(rng, target, len);
        GapRules rules;
        rules.max_gapo = static_cast<int>(rng() % 3);
        rules.max_gape = static_cast<int>(rng() % 3);
        rules.indel_end_skip = 1 + static_cast<int>(rng() % 3);
        const double delta = rng() % 2 ? 0.3 : 0.1;
        AlnOptions o;
        o.damage = delta;
        const ScoringParams sp = ScoringParams::from_options(o);
        const DamageModel flat(delta, 0.37, delta, rng() % 2 == 0, sp.s_mm);
        const DamageProfile prof = flat.profile(static_cast<DamageEnds>(rng() % 3), len);
        const DamageBudget budget(delta, 0.01, 64);
        const DamageRule constant(budget);
        DamageRule positional(budget);
        positional.set_positional(prof, 0.01, read.data(), len);
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        pb.reverse = rng() % 2 == 0;
        pb.anchor_end = static_cast<int>(rng() % static_cast<unsigned>(tlen + 1));
        pb.pin_beg = rng() % 3 == 0;
        const int max_diff = static_cast<int>(rng() % 4);

        GappedAln a, b;
        const bool fa = aligner.align_accepted(pb, rules, sp, max_diff, max_diff, constant, a);
        GappedProblem pp = pb;
        pp.damage = &prof;
        const bool fb = aligner.align_accepted(pp, rules, sp, max_diff, max_diff, positional, b);
        CHECK_EQ(fa, fb);
        if (fa && fb) {
            ++n_found;
            CHECK_EQ(a.score, b.score);
            CHECK_EQ(a.tbeg, b.tbeg);
            CHECK_EQ(a.tend, b.tend);
            CHECK(a.ops == b.ops);
            CHECK_EQ(b.diffs.dmg_score, sp.s_dmg * b.diffs.n_damage);
            n_same += a.ops == b.ops;
        }
        // Ungapped counts: the same score both ways.
        if (tlen >= len) {
            const DiffCounts c0 = count_ungapped(read.data(), len, target.data());
            const DiffCounts c1 = count_ungapped(read.data(), len, target.data(), &prof, pb.reverse);
            CHECK_EQ(dna_score(c0, sp), dna_score(c1, sp));
            CHECK_EQ(c1.dmg_score, sp.s_dmg * c1.n_damage);
        }
    }
    CHECK(n_found > 300);
    CHECK_EQ(n_same, n_found);
}

TEST_CASE("align.verify.positional_rule_requires_tail") {
    // accept() needs the tail when rule (b) decides, and rule_b_needs_tail says when that is.
    const DamageModel m(0.3, 0.3, 0.01, false, 30);
    const DamageProfile prof = m.profile(DamageEnds::Both, 30);
    std::vector<uint8_t> read(30, T);
    const DamageBudget budget(0.3, 0.01, 64);
    DamageRule rule(budget);
    rule.set_positional(prof, 0.01, read.data(), 30);
    CHECK(rule.positional());
    CHECK(rule.k_cap() >= 1);
    ScoringParams sp;
    DiffCounts d;
    d.n_damage = 3;
    d.n_damageable = 10;
    d.dmg_score = 40;
    CHECK(!rule_b_needs_tail(d, 3, rule, sp));  // rule (a) holds
    CHECK(accept(d, 3, rule, sp));
    CHECK(rule_b_needs_tail(d, 2, rule, sp));
    CHECK_THROWS_AS(accept(d, 2, rule, sp), std::logic_error);
    d.dmg_tail = 0.5;
    CHECK(accept(d, 2, rule, sp));
    d.dmg_tail = 0.001;
    CHECK(!accept(d, 2, rule, sp));
    d.n_damage = rule.k_cap() + 1;
    d.dmg_tail = -1.0;
    CHECK(!rule_b_needs_tail(d, 2, rule, sp));  // beyond k_cap: rejected without a tail
    CHECK(!accept(d, 2, rule, sp));
    // k_cap: the largest d whose tail over every read position is at least fnr.
    std::vector<double> p;
    for (int i = 0; i < 30; ++i) p.push_back(prof.delta(i, T));
    CHECK(poisson_binomial_tail(p.data(), 30, rule.k_cap()) >= 0.01);
    CHECK(poisson_binomial_tail(p.data(), 30, rule.k_cap() + 1) < 0.01);
}

// GappedAligner against exhaustive enumeration of every admissible alignment.
#include "align/banded.hpp"

#include "test.hpp"
#include "verify_test_util.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <cmath>
#include <climits>
#include <cstdio>
#include <random>
#include <string>
#include <tuple>

using namespace brewery;

namespace {

// bwtgap.c:98-107, verbatim.
int int_log2_ref(uint32_t v) {
    int c = 0;
    if (v & 0xffff0000u) { v >>= 16; c |= 16; }
    if (v & 0xff00) { v >>= 8; c |= 8; }
    if (v & 0xf0) { v >>= 4; c |= 4; }
    if (v & 0xc) { v >>= 2; c |= 2; }
    if (v & 0x2) c |= 1;
    return c;
}

struct Cand {
    int tbeg = 0, tend = 0;
    std::string ops;  // read order
    DiffCounts diffs;
    int score = 0;
};

/// Scores an op string (read order) starting at target column tbeg.
Cand make_cand(const GappedProblem& pb, const ScoringParams& sp, int tbeg, const std::string& ops) {
    Cand c;
    c.tbeg = tbeg;
    c.ops = ops;
    int a = 0, j = tbeg;
    for (size_t k = 0; k < ops.size(); ++k) {
        const bool new_gap = k == 0 || ops[k - 1] != ops[k];
        if (ops[k] == 'M') {
            const uint8_t r = pb.target[j], q = pb.read[a];
            const BaseClass cls = classify_base(r, q);
            c.diffs.n_damage += cls == BaseClass::Damage;
            c.diffs.n_mm_other += cls == BaseClass::Other;
            c.diffs.n_tv += q > 3 || ((r ^ q) & 1);
            c.diffs.n_damageable += is_damageable(r, q);
            ++a;
            ++j;
        } else {
            (new_gap ? c.diffs.n_gapo : c.diffs.n_gape) += 1;
            if (ops[k] == 'I')
                ++a;
            else
                ++j;
        }
    }
    c.tend = j;
    c.score = dna_score(c.diffs, sp);
    return c;
}

/// Every alignment bwt_match_gap's transitions can produce (bwtgap.c:200-258, without the
/// admissible D-array/allow_M pruning), enumerated literally: an entry has e_i unconsumed
/// symbols of S = revcomp(read), S[i] is read base len-1-i, and a deletion re-pushes e_i.
/// Alignments that start or end with a gap are dropped (the DP never produces them).
class Enumerator {
public:
    Enumerator(const GappedProblem& pb, const GapRules& r, const ScoringParams& sp) : pb_(pb), r_(r), sp_(sp) {}

    std::vector<Cand> run() {
        out_.clear();
        for (int j0 = 0; j0 <= pb_.tlen; ++j0) {
            tbeg_ = j0;
            rec(pb_.len, j0, 'M', 0, 0);
        }
        return out_;
    }

private:
    void rec(int e_i, int j, char state, int go, int ge) {
        if (e_i == 0) {
            if (ops_.front() != 'M' || ops_.back() != 'M') return;
            Cand c = make_cand(pb_, sp_, tbeg_, ops_);
            if (c.diffs.n_gapo != go || c.diffs.n_gape != ge || c.tend != j)
                brewery_test::record_failure(__FILE__, __LINE__, "enumerator bookkeeping");
            out_.push_back(std::move(c));
            return;
        }
        const int i = e_i - 1, len = pb_.len;
        const int t = r_.log_gap ? int_log2_ref(static_cast<uint32_t>(go + ge)) / 2 + 1 : go + ge;
        if (i >= r_.indel_end_skip + t && len - i >= r_.indel_end_skip + t) {
            if (state == 'M') {
                if (go < r_.max_gapo) {
                    step('I', i, j, 'I', go + 1, ge);
                    if (j < pb_.tlen) step('D', e_i, j + 1, 'D', go + 1, ge);
                }
            } else if (state == 'I') {
                if (ge < r_.max_gape) step('I', i, j, 'I', go, ge + 1);
            } else if (ge < r_.max_gape && j < pb_.tlen) {
                step('D', e_i, j + 1, 'D', go, ge + 1);
            }
        }
        if (j < pb_.tlen) step('M', i, j + 1, 'M', go, ge);
    }
    void step(char op, int e_i, int j, char state, int go, int ge) {
        ops_.push_back(op);
        rec(e_i, j, state, go, ge);
        ops_.pop_back();
    }

    const GappedProblem& pb_;
    const GapRules& r_;
    const ScoringParams& sp_;
    std::vector<Cand> out_;
    std::string ops_;
    int tbeg_ = 0;
};

/// Single-gap alignments written down directly (an independent formulation of the end-skip
/// rule for one gap: operation k of the gap has t = k before it; a deletion's operations all
/// sit before the same read base, an insertion's k-th operation inserts read base a+k).
std::vector<Cand> enumerate_single_gap(const GappedProblem& pb, const GapRules& r, const ScoringParams& sp) {
    std::vector<Cand> out;
    const int len = pb.len;
    auto ok = [&](int a, int t) {
        const int tp = r.log_gap ? int_log2_ref(static_cast<uint32_t>(t)) / 2 + 1 : t;
        const int i = len - 1 - a;
        return i >= r.indel_end_skip + tp && len - i >= r.indel_end_skip + tp;
    };
    for (int j0 = 0; j0 + len <= pb.tlen; ++j0) out.push_back(make_cand(pb, sp, j0, std::string(len, 'M')));
    if (r.max_gapo < 1) return out;
    for (int g = 1; g <= 1 + r.max_gape; ++g) {
        for (int a = 1; a < len; ++a) {
            bool del_ok = true, ins_ok = a + g < len;
            for (int k = 0; k < g; ++k) {
                del_ok = del_ok && ok(a, k);
                ins_ok = ins_ok && ok(a + k, k);
            }
            const std::string m1(static_cast<size_t>(a), 'M');
            if (del_ok) {
                const std::string ops = m1 + std::string(static_cast<size_t>(g), 'D') + std::string(len - a, 'M');
                for (int j0 = 0; j0 + len + g <= pb.tlen; ++j0) out.push_back(make_cand(pb, sp, j0, ops));
            }
            if (ins_ok) {
                const std::string ops = m1 + std::string(static_cast<size_t>(g), 'I') + std::string(len - a - g, 'M');
                for (int j0 = 0; j0 + len - g <= pb.tlen; ++j0) out.push_back(make_cand(pb, sp, j0, ops));
            }
        }
    }
    return out;
}

/// The documented tie-breaking (banded.hpp) applied to an explicit candidate list.
const Cand* choose(const std::vector<const Cand*>& cands, const GappedProblem& pb) {
    if (cands.empty()) return nullptr;
    auto key = [&](const Cand* c) {
        return std::make_tuple(c->score, std::abs(c->tend - pb.anchor_end), pb.reverse ? -c->tend : c->tend,
                               c->diffs.n_gapo, c->diffs.n_gape);
    };
    auto rank = [&](char op) {
        return pb.reverse ? (op == 'D' ? 2 : op == 'I' ? 1 : 0) : (op == 'M' ? 2 : op == 'D' ? 1 : 0);
    };
    // Op strings read from the read's 3' end, compared lexicographically by rank (greater wins).
    auto later = [&](const Cand* x, const Cand* y) {
        return std::lexicographical_compare(x->ops.rbegin(), x->ops.rend(), y->ops.rbegin(), y->ops.rend(),
                                            [&](char p, char q) { return rank(p) < rank(q); });
    };
    const Cand* best = cands.front();
    for (const Cand* c : cands)
        if (key(c) < key(best) || (key(c) == key(best) && later(best, c))) best = c;
    return best;
}

std::vector<const Cand*> pointers(const std::vector<Cand>& v) {
    std::vector<const Cand*> p;
    for (const Cand& c : v) p.push_back(&c);
    return p;
}

std::string describe(const GappedProblem& pb, const GapRules& r, const ScoringParams& sp) {
    std::vector<uint8_t> read(pb.read, pb.read + pb.len), target(pb.target, pb.target + pb.tlen);
    return "read " + verify_test::letters(read) + " target " + verify_test::letters(target) +
           " rev=" + std::to_string(pb.reverse) + " anchor=" + std::to_string(pb.anchor_end) +
           " pin=" + std::to_string(pb.pin_beg) + std::to_string(pb.pin_end) +
           " o=" + std::to_string(r.max_gapo) + " e=" + std::to_string(r.max_gape) +
           " i=" + std::to_string(r.indel_end_skip) + " L=" + std::to_string(r.log_gap) +
           " s=" + std::to_string(sp.s_mm) + "/" + std::to_string(sp.s_dmg) + "/" + std::to_string(sp.s_gapo) +
           "/" + std::to_string(sp.s_gape) + (sp.bwa_compat ? " compat" : "") + (sp.gape_mode ? "" : " -e");
}

bool same(const GappedAln& a, const Cand& c) {
    return a.tbeg == c.tbeg && a.tend == c.tend && std::string(a.ops.begin(), a.ops.end()) == c.ops &&
           a.diffs == c.diffs && a.score == c.score;
}

ScoringParams random_scoring(std::mt19937& rng) {
    ScoringParams sp;
    switch (rng() % 5) {
    case 0: break;  // BreWeRY defaults: 30/5/110/40
    case 1:
        sp.s_dmg = 30;
        sp.bwa_compat = true;
        break;
    case 2:  // cheap gaps: gapped optima and ties everywhere
        sp.s_mm = 20, sp.s_dmg = 10, sp.s_gapo = 20, sp.s_gape = 10;
        break;
    case 3:
        sp.s_mm = 30, sp.s_dmg = 0, sp.s_gapo = 30, sp.s_gape = 30;
        break;
    default:
        sp.s_mm = 10, sp.s_dmg = 3, sp.s_gapo = 15, sp.s_gape = 5;
        sp.gape_mode = false;
        break;
    }
    return sp;
}

/// A read derived from the target by random substitutions (damage-biased), indels and Ns.
std::vector<uint8_t> random_read(std::mt19937& rng, const std::vector<uint8_t>& target, int len, int alphabet) {
    std::uniform_int_distribution<int> pct(0, 99);
    std::vector<uint8_t> read;
    size_t j = target.size() > static_cast<size_t>(len) ? rng() % (target.size() - static_cast<size_t>(len) + 1) : 0;
    while (static_cast<int>(read.size()) < len) {
        const int x = pct(rng);
        uint8_t b = j < target.size() ? target[j] : static_cast<uint8_t>(rng() % static_cast<unsigned>(alphabet));
        if (x < 6) {                // deletion
            ++j;
            continue;
        }
        if (x < 12) {               // insertion
            read.push_back(static_cast<uint8_t>(rng() % static_cast<unsigned>(alphabet)));
            continue;
        }
        if (x < 22) b = b == 1 ? 3 : b == 2 ? 0 : b;           // damage
        else if (x < 30) b = static_cast<uint8_t>(rng() & 3);  // any substitution
        else if (x < 32) b = 4;                                // N
        read.push_back(b);
        ++j;
    }
    return read;
}

}  // namespace

TEST_CASE("align.verify.banded_vs_exhaustive") {
    std::mt19937 rng(20261022);
    GappedAligner aligner;
    const DamageBudget budget(0.3, 0.01, 64);
    int n_cases = 0, n_gapped = 0, n_two_gaps = 0, n_ties = 0, n_placement_ties = 0, n_rescued = 0, failures = 0, n_pinned = 0, n_rule_b_only = 0;
    size_t n_enumerated = 0;
    for (int iter = 0; iter < 4000 && failures < 5; ++iter) {
        const int len = 5 + static_cast<int>(rng() % 9);
        const int alphabet = rng() % 3 == 0 ? 2 : 4;
        const int tlen = std::max(1, len - 2 + static_cast<int>(rng() % 9));
        std::vector<uint8_t> target(static_cast<size_t>(tlen));
        for (auto& c : target) c = static_cast<uint8_t>(rng() % static_cast<unsigned>(alphabet));
        const std::vector<uint8_t> read = random_read(rng, target, len, alphabet);

        GapRules rules;
        rules.max_gapo = static_cast<int>(rng() % 3);
        rules.max_gape = static_cast<int>(rng() % 4);
        rules.indel_end_skip = static_cast<int>(rng() % 4);
        rules.log_gap = rng() % 4 == 0;
        const ScoringParams sp = random_scoring(rng);
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        pb.reverse = rng() % 2 == 0;
        pb.anchor_end = static_cast<int>(rng() % static_cast<unsigned>(tlen + 1));
        const unsigned pin = rng() % 6;
        pb.pin_beg = pin == 0;
        pb.pin_end = pin == 1;

        std::vector<Cand> all = Enumerator(pb, rules, sp).run();
        all.erase(std::remove_if(all.begin(), all.end(),
                                 [&](const Cand& c) {
                                     return (pb.pin_beg && c.tbeg != 0) || (pb.pin_end && c.tend != pb.tlen);
                                 }),
                  all.end());
        n_pinned += pb.pin_beg || pb.pin_end;
        n_enumerated += all.size();
        const Cand* expected = choose(pointers(all), pb);
        GappedAln got;
        const bool found = aligner.align(pb, rules, sp, got);
        ++n_cases;
        if (found != (expected != nullptr) || (found && !same(got, *expected))) {
            ++failures;
            brewery_test::record_failure(
                __FILE__, __LINE__,
                "align() differs from the exhaustive optimum: " + describe(pb, rules, sp) + "\n      expected " +
                    (expected ? expected->ops + " @" + std::to_string(expected->tbeg) + " score " +
                                    std::to_string(expected->score)
                              : std::string("none")) +
                    "\n      got " + (found ? std::string(got.ops.begin(), got.ops.end()) + " @" +
                                                  std::to_string(got.tbeg) + " score " + std::to_string(got.score)
                                            : std::string("none")));
            continue;
        }
        if (!found) continue;
        n_gapped += got.diffs.n_gapo > 0;
        n_two_gaps += got.diffs.n_gapo > 1;
        n_ties += std::count_if(all.begin(), all.end(), [&](const Cand& c) { return c.score == got.score; }) > 1;
        // Ties only the gap placement can break (same score, end and gap counts).
        n_placement_ties += got.diffs.n_gapo > 0 && std::count_if(all.begin(), all.end(), [&](const Cand& c) {
                                return c.score == got.score && c.tend == got.tend && c.diffs.n_gapo == got.diffs.n_gapo &&
                                       c.diffs.n_gape == got.diffs.n_gape;
                            }) > 1;

        // align_accepted: the lowest-score accepted alignment, for both rules.
        const int max_diff = static_cast<int>(rng() % 4);
        std::vector<const Cand*> accepted, rule_a;
        for (const Cand& c : all) {
            if (accept(c.diffs, max_diff, budget, sp)) accepted.push_back(&c);
            if (c.diffs.mismatches() + c.diffs.n_gapo + (sp.gape_mode ? c.diffs.n_gape : 0) <= max_diff)
                rule_a.push_back(&c);
        }
        GappedAln acc;
        const bool acc_found = aligner.align_accepted(pb, rules, sp, max_diff, max_diff, budget, acc);
        if (accept(expected->diffs, max_diff, budget, sp)) {
            CHECK(acc_found && same(acc, *expected));
            continue;
        }
        CHECK_EQ(acc_found, !accepted.empty());
        if (!acc_found) continue;
        const auto in_set = std::find_if(all.begin(), all.end(), [&](const Cand& c) { return same(acc, c); });
        CHECK(in_set != all.end());
        CHECK(accept(acc.diffs, max_diff, budget, sp));
        const Cand* best_acc = choose(accepted, pb);
        if (!best_acc || acc.score != best_acc->score) {
            ++failures;
            brewery_test::record_failure(__FILE__, __LINE__,
                                         "align_accepted is not the lowest accepted score: " + describe(pb, rules, sp) +
                                             " max_diff=" + std::to_string(max_diff) + "\n      expected " +
                                             (best_acc ? best_acc->ops + " score " + std::to_string(best_acc->score)
                                                       : std::string("none")) +
                                             "\n      got " + std::string(acc.ops.begin(), acc.ops.end()) +
                                             " score " + std::to_string(acc.score));
        }
        n_rule_b_only += rule_a.empty() || choose(rule_a, pb)->score > acc.score;
        ++n_rescued;
    }
    // The random cases must actually exercise gaps, ties and the rescue path.
    CHECK(n_cases >= 4000 || failures > 0);
    CHECK(n_gapped > 800);
    CHECK(n_two_gaps > 40);
    CHECK(n_ties > 600);
    CHECK(n_placement_ties > 100);
    CHECK(n_rescued > 50);
    CHECK(n_pinned > 800);
    CHECK(n_rule_b_only > 5);
}

TEST_CASE("align.verify.banded_rule_b_vs_exhaustive") {
    // Heavily damaged reads against a tight damage budget (delta 0.05: d_max(m) is 1 or 2),
    // so that the lowest-score alignment is often rejected and only rule (b) accepts others.
    std::mt19937 rng(424242);
    GappedAligner aligner;
    const DamageBudget budget(0.05, 0.01, 64);
    int n_cases = 0, n_rule_b_only = 0, n_per_class_worse = 0, n_none = 0, failures = 0;
    for (int iter = 0; iter < 1500 && failures < 5; ++iter) {
        const int len = 10 + static_cast<int>(rng() % 7);
        const int tlen = len - 1 + static_cast<int>(rng() % 6);
        std::vector<uint8_t> target(static_cast<size_t>(tlen));
        for (auto& c : target) c = static_cast<uint8_t>(rng() & 3);
        std::vector<uint8_t> read = random_read(rng, target, len, 4);
        for (auto& b : read)
            if (rng() % 3 == 0) b = b == 1 ? 3 : b == 2 ? 0 : b;  // extra damage
        GapRules rules;
        rules.max_gapo = 1 + static_cast<int>(rng() % 2);
        rules.max_gape = static_cast<int>(rng() % 3);
        rules.indel_end_skip = 1 + static_cast<int>(rng() % 3);
        ScoringParams sp;  // 30/5/110/40, damage-aware
        if (rng() % 3 == 0) sp.s_gapo = 20, sp.s_gape = 10;
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        pb.reverse = rng() % 2 == 0;
        pb.anchor_end = static_cast<int>(rng() % static_cast<unsigned>(tlen + 1));
        pb.pin_beg = rng() % 3 == 0;
        const int max_diff = static_cast<int>(rng() % 4);

        std::vector<Cand> all = Enumerator(pb, rules, sp).run();
        all.erase(std::remove_if(all.begin(), all.end(), [&](const Cand& c) { return pb.pin_beg && c.tbeg != 0; }),
                  all.end());
        std::vector<const Cand*> accepted, rule_a;
        for (const Cand& c : all) {
            if (accept(c.diffs, max_diff, budget, sp)) accepted.push_back(&c);
            if (c.diffs.mismatches() + c.diffs.n_gapo + c.diffs.n_gape <= max_diff) rule_a.push_back(&c);
        }
        GappedAln acc;
        const bool found = aligner.align_accepted(pb, rules, sp, max_diff, max_diff, budget, acc);
        ++n_cases;
        const Cand* best = choose(accepted, pb);
        if (found != (best != nullptr) || (found && (acc.score != best->score || !accept(acc.diffs, max_diff, budget, sp)))) {
            ++failures;
            brewery_test::record_failure(
                __FILE__, __LINE__,
                "align_accepted differs from the exhaustive accepted optimum: " + describe(pb, rules, sp) +
                    " max_diff=" + std::to_string(max_diff) + "\n      expected " +
                    (best ? best->ops + " @" + std::to_string(best->tbeg) + " score " + std::to_string(best->score)
                          : std::string("none")) +
                    "\n      got " + (found ? std::string(acc.ops.begin(), acc.ops.end()) + " score " +
                                                std::to_string(acc.score)
                                          : std::string("none")));
            continue;
        }
        if (!found) {
            ++n_none;
            continue;
        }
        CHECK(std::find_if(all.begin(), all.end(), [&](const Cand& c) { return same(acc, c); }) != all.end());
        const Cand* best_a = choose(rule_a, pb);
        n_rule_b_only += !best_a || best_a->score > acc.score;
        // The earlier search tried only the lowest-score alignment of each (gap opens,
        // extensions) class for rule (b); count where that would have found a worse score.
        int per_class = best_a ? best_a->score : INT_MAX;
        for (int go = 0; go <= rules.max_gapo; ++go) {
            for (int ge = 0; ge <= rules.max_gape; ++ge) {
                std::vector<const Cand*> cls;
                for (const Cand& c : all)
                    if (c.diffs.n_gapo == go && c.diffs.n_gape == ge) cls.push_back(&c);
                const Cand* b = choose(cls, pb);
                if (b && accept(b->diffs, max_diff, budget, sp)) per_class = std::min(per_class, b->score);
            }
        }
        n_per_class_worse += per_class > acc.score;
    }
    CHECK(n_cases >= 1500 || failures > 0);
    CHECK(n_rule_b_only > 150);
    CHECK(n_per_class_worse > 8);
    CHECK(n_none > 500);
}

TEST_CASE("align.verify.banded_calibrated_rule_b_vs_exhaustive") {
    // The calibration knobs of rule (b) (DamageRule: --dmg-min-info, --dmg-alpha, rule (b) off)
    // on heavily damaged reads: align_accepted must still return the exhaustive accepted optimum,
    // i.e. the Pareto DP's dominance stays exact under the stricter, monotone test.
    std::mt19937 rng(616161);
    GappedAligner aligner;
    const DamageBudget budget(0.3, 0.01, 64);
    int n_cases = 0, n_rejected_by_knob = 0, n_rule_b_only = 0, failures = 0;
    for (int iter = 0; iter < 3000 && failures < 5; ++iter) {
        const int len = 10 + static_cast<int>(rng() % 7);
        const int tlen = len - 1 + static_cast<int>(rng() % 6);
        std::vector<uint8_t> target(static_cast<size_t>(tlen));
        for (auto& c : target) c = static_cast<uint8_t>(rng() & 3);
        std::vector<uint8_t> read = random_read(rng, target, len, 4);
        for (auto& b : read)
            if (rng() % 3 == 0) b = b == 1 ? 3 : b == 2 ? 0 : b;  // extra damage
        GapRules rules;
        rules.max_gapo = 1 + static_cast<int>(rng() % 2);
        rules.max_gape = static_cast<int>(rng() % 3);
        rules.indel_end_skip = 1 + static_cast<int>(rng() % 3);
        ScoringParams sp;  // 30/5/110/40, damage-aware
        if (rng() % 3 == 0) sp.s_gapo = 20, sp.s_gape = 10;
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        pb.reverse = rng() % 2 == 0;
        pb.anchor_end = static_cast<int>(rng() % static_cast<unsigned>(tlen + 1));
        pb.pin_beg = rng() % 3 == 0;
        const int max_diff = static_cast<int>(rng() % 4);

        DamageRule rule(budget);
        const unsigned kind = rng() % 4;
        if (kind == 0) rule.disable();
        if (kind == 1 || kind == 3) rule.set_min_informative(1 + static_cast<int>(rng() % 4));
        if (kind >= 2) {
            int n_cg = 0;
            for (const uint8_t b : read) n_cg += b == 1 || b == 2;
            const double alpha = std::pow(10.0, -static_cast<double>(rng() % 5));
            rule.set_chance_test(n_cg, len - n_cg, 1 + rng() % 50, alpha);
        }

        std::vector<Cand> all = Enumerator(pb, rules, sp).run();
        all.erase(std::remove_if(all.begin(), all.end(), [&](const Cand& c) { return pb.pin_beg && c.tbeg != 0; }),
                  all.end());
        std::vector<const Cand*> accepted, accepted_plain, rule_a;
        for (const Cand& c : all) {
            if (accept(c.diffs, max_diff, rule, sp)) accepted.push_back(&c);
            if (accept(c.diffs, max_diff, budget, sp)) accepted_plain.push_back(&c);
            if (accept_rule_a(c.diffs, max_diff, sp)) rule_a.push_back(&c);
        }
        GappedAln acc;
        const bool found = aligner.align_accepted(pb, rules, sp, max_diff, max_diff, rule, acc);
        ++n_cases;
        const Cand* best = choose(accepted, pb);
        if (found != (best != nullptr) || (found && (acc.score != best->score || !accept(acc.diffs, max_diff, rule, sp)))) {
            ++failures;
            brewery_test::record_failure(
                __FILE__, __LINE__,
                "align_accepted with a calibrated rule (b) differs from the exhaustive optimum: " +
                    describe(pb, rules, sp) + " max_diff=" + std::to_string(max_diff) + " kind=" + std::to_string(kind) +
                    "\n      expected " +
                    (best ? best->ops + " @" + std::to_string(best->tbeg) + " score " + std::to_string(best->score)
                          : std::string("none")) +
                    "\n      got " + (found ? std::string(acc.ops.begin(), acc.ops.end()) + " score " +
                                                std::to_string(acc.score)
                                          : std::string("none")));
            continue;
        }
        const Cand* best_plain = choose(accepted_plain, pb);
        n_rejected_by_knob += best_plain && (!best || best->score > best_plain->score);
        const Cand* best_a = choose(rule_a, pb);
        n_rule_b_only += found && (!best_a || best_a->score > acc.score);
        if (found) CHECK(std::find_if(all.begin(), all.end(), [&](const Cand& c) { return same(acc, c); }) != all.end());
    }
    std::fprintf(stderr, "    %d cases, %d where a knob rejected the plain optimum, %d rule (b) only\n", n_cases,
                 n_rejected_by_knob, n_rule_b_only);
    CHECK(n_cases >= 3000 || failures > 0);
    CHECK(n_rejected_by_knob > 100);
    CHECK(n_rule_b_only > 50);
}

TEST_CASE("align.verify.banded_ry_budget_vs_exhaustive") {
    // An RY budget below max_diff (accept(..., ry_max_diff)): the lowest-score alignment often has
    // more transversions and gaps than the budget while a costlier one (transitions instead, or a
    // gap instead of transversions) fits it, which the RY layers of the counting DPs must find.
    std::mt19937 rng(515151);
    GappedAligner aligner;
    const DamageBudget budget(0.3, 0.01, 64);
    int n_cases = 0, n_lowest_over_ry = 0, n_found_over_ry = 0, n_none_ry = 0, n_window_worse = 0, failures = 0;
    for (int iter = 0; iter < 6000 && failures < 5; ++iter) {
        const int len = 10 + static_cast<int>(rng() % 7);
        const int tlen = len - 1 + static_cast<int>(rng() % 6);
        std::vector<uint8_t> target(static_cast<size_t>(tlen));
        for (auto& c : target) c = static_cast<uint8_t>(rng() & 3);
        std::vector<uint8_t> read = random_read(rng, target, len, 4);
        for (auto& b : read) {
            const unsigned u = rng() % 8;
            if (u == 0) b = static_cast<uint8_t>(b ^ 2);             // a transition (damage or not)
            else if (u == 1) b = static_cast<uint8_t>(b ^ 1);        // a transversion
            else if (u == 2 && rng() % 4 == 0) b = 4;                // an N
        }
        GapRules rules;
        rules.max_gapo = 1 + static_cast<int>(rng() % 2);
        rules.max_gape = static_cast<int>(rng() % 3);
        rules.indel_end_skip = 1 + static_cast<int>(rng() % 3);
        ScoringParams sp;  // 30/5/110/40, damage-aware
        if (rng() % 3 == 0) sp.s_gapo = 20, sp.s_gape = 10;  // gaps compete with transversions
        if (rng() % 4 == 0) sp.bwa_compat = true, sp.s_dmg = sp.s_mm;
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        pb.reverse = rng() % 2 == 0;
        pb.anchor_end = static_cast<int>(rng() % static_cast<unsigned>(tlen + 1));
        pb.pin_beg = rng() % 3 == 0;
        const int max_diff = 1 + static_cast<int>(rng() % 4);
        const int ry_max_diff = static_cast<int>(rng() % static_cast<unsigned>(max_diff));

        std::vector<Cand> all = Enumerator(pb, rules, sp).run();
        all.erase(std::remove_if(all.begin(), all.end(), [&](const Cand& c) { return pb.pin_beg && c.tbeg != 0; }),
                  all.end());
        std::vector<const Cand*> accepted, accepted_any_ry;
        for (const Cand& c : all) {
            if (accept(c.diffs, max_diff, budget, sp, ry_max_diff)) accepted.push_back(&c);
            if (accept(c.diffs, max_diff, budget, sp)) accepted_any_ry.push_back(&c);
        }
        GappedAln acc;
        const bool found = aligner.align_accepted(pb, rules, sp, max_diff, ry_max_diff, budget, acc);
        ++n_cases;
        const Cand* best = choose(accepted, pb);
        if (found != (best != nullptr) ||
            (found && (acc.score != best->score || !accept(acc.diffs, max_diff, budget, sp, ry_max_diff)))) {
            ++failures;
            brewery_test::record_failure(
                __FILE__, __LINE__,
                "align_accepted with an RY budget differs from the exhaustive optimum: " + describe(pb, rules, sp) +
                    " max_diff=" + std::to_string(max_diff) + " ry_max_diff=" + std::to_string(ry_max_diff) +
                    "\n      expected " +
                    (best ? best->ops + " @" + std::to_string(best->tbeg) + " score " + std::to_string(best->score)
                          : std::string("none")) +
                    "\n      got " + (found ? std::string(acc.ops.begin(), acc.ops.end()) + " score " +
                                                std::to_string(acc.score)
                                          : std::string("none")));
            continue;
        }
        const Cand* best_any = choose(accepted_any_ry, pb);
        if (best_any && ry_diffs(best_any->diffs, sp) > ry_max_diff) {
            ++n_lowest_over_ry;
            n_found_over_ry += found;
            n_none_ry += !found;
        }
        if (found) CHECK(std::find_if(all.begin(), all.end(), [&](const Cand& c) { return same(acc, c); }) != all.end());

        // The window query (win_diff < max_diff, with and without the RY budget): the lowest-score
        // accepted alignment with at most win_diff window differences (dna_diffs).
        const int win = static_cast<int>(rng() % static_cast<unsigned>(max_diff));
        for (const int ry : {ry_max_diff, INT_MAX}) {
            std::vector<const Cand*> in_win;
            for (const Cand& c : all)
                if (accept(c.diffs, max_diff, budget, sp, ry) && dna_diffs(c.diffs, sp) <= win) in_win.push_back(&c);
            const Cand* best_w = choose(in_win, pb);
            GappedAln wa;
            const bool w_found = aligner.align_accepted(pb, rules, sp, max_diff, ry, budget, wa, win);
            if (w_found != (best_w != nullptr) ||
                (w_found && (wa.score != best_w->score || dna_diffs(wa.diffs, sp) > win ||
                             !accept(wa.diffs, max_diff, budget, sp, ry)))) {
                ++failures;
                brewery_test::record_failure(
                    __FILE__, __LINE__,
                    "align_accepted with win_diff " + std::to_string(win) + " differs from the exhaustive optimum: " +
                        describe(pb, rules, sp) + " max_diff=" + std::to_string(max_diff) +
                        " ry_max_diff=" + std::to_string(ry) + "\n      expected " +
                        (best_w ? best_w->ops + " score " + std::to_string(best_w->score) : std::string("none")) +
                        "\n      got " +
                        (w_found ? std::string(wa.ops.begin(), wa.ops.end()) + " score " + std::to_string(wa.score)
                                 : std::string("none")));
                break;
            }
            const Cand* best_all = choose(accepted_any_ry, pb);
            n_window_worse += w_found && ry == INT_MAX && best_all && wa.score > best_all->score;
        }
    }
    std::fprintf(stderr, "    %d cases, lowest accepted beyond the RY budget %d: %d found within it, %d none; %d window "
                 "queries scored above the accepted optimum\n", n_cases, n_lowest_over_ry, n_found_over_ry, n_none_ry,
                 n_window_worse);
    CHECK(n_window_worse > 8);
    // The cases must exercise both outcomes of a lowest accepted alignment beyond the RY budget.
    CHECK(n_cases >= 6000 || failures > 0);
    CHECK(n_found_over_ry > 30);
    CHECK(n_none_ry > 300);
}

TEST_CASE("align.verify.banded_single_gap_long_reads") {
    std::mt19937 rng(7);
    GappedAligner aligner;
    int failures = 0, n_gapped = 0;
    for (int iter = 0; iter < 150 && failures < 5; ++iter) {
        const int len = 25 + static_cast<int>(rng() % 40);
        const int alphabet = rng() % 3 == 0 ? 2 : 4;
        const int tlen = len - 4 + static_cast<int>(rng() % 16);
        std::vector<uint8_t> target(static_cast<size_t>(tlen));
        for (auto& c : target) c = static_cast<uint8_t>(rng() % static_cast<unsigned>(alphabet));
        const std::vector<uint8_t> read = random_read(rng, target, len, alphabet);
        GapRules rules;
        rules.max_gapo = 1;
        rules.max_gape = static_cast<int>(rng() % 7);
        rules.indel_end_skip = static_cast<int>(rng() % 7);
        rules.log_gap = rng() % 4 == 0;
        const ScoringParams sp = random_scoring(rng);
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        pb.reverse = rng() % 2 == 0;
        pb.anchor_end = static_cast<int>(rng() % static_cast<unsigned>(tlen + 1));

        const std::vector<Cand> all = enumerate_single_gap(pb, rules, sp);
        const Cand* expected = choose(pointers(all), pb);
        GappedAln got;
        const bool found = aligner.align(pb, rules, sp, got);
        if (found != (expected != nullptr) || (found && !same(got, *expected))) {
            ++failures;
            brewery_test::record_failure(__FILE__, __LINE__,
                                         "single-gap optimum differs: " + describe(pb, rules, sp) + "\n      expected " +
                                             (expected ? expected->ops : std::string("none")) + "\n      got " +
                                             (found ? std::string(got.ops.begin(), got.ops.end()) : "none"));
        }
        n_gapped += found && got.diffs.n_gapo > 0;
    }
    CHECK(n_gapped > 20);
}

TEST_CASE("align.verify.banded_left_aligns_like_bwa") {
    // A 1-bp deletion and a 1-bp insertion inside a homopolymer run go to the run's first
    // base on the forward strand, whichever strand the read is on (spec §4.5).
    using verify_test::codes;
    using verify_test::revcomp;
    const auto fwd_target = codes("GATCCAGTCAAAAAAGTCCATGACG");
    const auto fwd_read_del = codes("GATCCAGTCAAAAAGTCCATGACG");    // one A fewer
    const auto fwd_read_ins = codes("GATCCAGTCAAAAAAAGTCCATGACG");  // one A more
    GapRules rules;
    rules.max_gapo = 2;
    rules.max_gape = 3;
    ScoringParams sp;
    GappedAligner aligner;
    for (const bool reverse : {false, true}) {
        const auto target = reverse ? revcomp(fwd_target) : fwd_target;
        for (const bool deletion : {true, false}) {
            const auto& fwd_read = deletion ? fwd_read_del : fwd_read_ins;
            const auto read = reverse ? revcomp(fwd_read) : fwd_read;
            GappedProblem pb;
            pb.read = read.data();
            pb.len = static_cast<int>(read.size());
            pb.target = target.data();
            pb.tlen = static_cast<int>(target.size());
            pb.reverse = reverse;
            pb.anchor_end = pb.tlen;
            GappedAln a;
            REQUIRE(aligner.align(pb, rules, sp, a));
            const auto cig = cigar_from_ops(a.ops, reverse);
            REQUIRE(cig.size() == 3u);
            CHECK_EQ(bam_cigar_oplen(cig[0]), 9u);  // the gap follows GATCCAGTC, before the A run
            CHECK_EQ(bam_cigar_opchr(cig[1]), deletion ? 'D' : 'I');
            CHECK_EQ(a.tbeg, 0);
            CHECK_EQ(a.tend, pb.tlen);
            CHECK_EQ(a.score, 110);
        }
    }
}

TEST_CASE("align.verify.banded_anchor_keeps_repeat_copies") {
    // A read of one copy of a tandem repeat matches every copy equally well; the copy at the
    // RY path's end is kept, on both strands.
    using verify_test::codes;
    using verify_test::revcomp;
    const auto unit = codes("ACGTTGCA");
    std::vector<uint8_t> fwd_target;
    for (int k = 0; k < 4; ++k) fwd_target.insert(fwd_target.end(), unit.begin(), unit.end());
    const std::vector<uint8_t> fwd_read(fwd_target.begin(), fwd_target.begin() + 16);
    GapRules rules;
    ScoringParams sp;
    GappedAligner aligner;
    for (const bool reverse : {false, true}) {
        const auto target = reverse ? revcomp(fwd_target) : fwd_target;
        const auto read = reverse ? revcomp(fwd_read) : fwd_read;
        for (const int anchor : {16, 24, 32, 23, 30}) {
            GappedProblem pb;
            pb.read = read.data();
            pb.len = 16;
            pb.target = target.data();
            pb.tlen = 32;
            pb.reverse = reverse;
            pb.anchor_end = anchor;
            GappedAln a;
            REQUIRE(aligner.align(pb, rules, sp, a));
            CHECK_EQ(a.score, 0);
            const int nearest = anchor <= 20 ? 16 : anchor <= 28 ? 24 : 32;
            CHECK_EQ(a.tend, nearest);
            CHECK_EQ(a.tbeg, nearest - 16);
        }
    }
}

TEST_CASE("align.verify.banded_rejects_impossible") {
    using verify_test::codes;
    const auto target = codes("ACGTACG"), read = codes("ACGTACGTAC");
    GappedProblem pb;
    pb.read = read.data();
    pb.len = 10;
    pb.target = target.data();
    pb.tlen = 7;
    GapRules rules;
    rules.max_gapo = 0;
    ScoringParams sp;
    GappedAligner aligner;
    GappedAln a;
    CHECK(!aligner.align(pb, rules, sp, a));  // no insertion allowed: the read does not fit
    rules.max_gapo = 1;
    rules.max_gape = 2;
    rules.indel_end_skip = 2;
    CHECK(aligner.align(pb, rules, sp, a));  // a 3-bp insertion fits
    CHECK_EQ(a.diffs.n_gapo, 1);
    CHECK_EQ(a.diffs.n_gape, 2);
    pb.len = 0;
    CHECK(!aligner.align(pb, rules, sp, a));
}

TEST_CASE("align.verify.banded_min_differences_vs_dp") {
    // Myers' bit-vector bound against a plain O(len * tlen) unit-cost DP with a free start and
    // end in the target, across block boundaries (len up to 200 = 4 words) and read Ns.
    std::mt19937 rng(9001);
    GappedAligner aligner;
    int failures = 0;
    for (int iter = 0; iter < 3000 && failures < 5; ++iter) {
        const int len = 1 + static_cast<int>(rng() % (iter % 4 == 0 ? 200 : 70));
        const int tlen = static_cast<int>(rng() % static_cast<unsigned>(len + 20));
        std::vector<uint8_t> target(static_cast<size_t>(tlen)), read(static_cast<size_t>(len));
        for (auto& c : target) c = static_cast<uint8_t>(rng() & 3);
        for (int a = 0; a < len; ++a) {
            // Mostly a mutated copy of the target, so the distances stay small.
            uint8_t c = tlen > 0 && rng() % 4 != 0 ? target[static_cast<size_t>(a % tlen)] : static_cast<uint8_t>(rng() & 3);
            if (rng() % 5 == 0) c = c == 1 ? 3 : c == 2 ? 0 : c;
            if (rng() % 40 == 0) c = 4;
            read[static_cast<size_t>(a)] = c;
        }
        GappedProblem pb;
        pb.read = read.data();
        pb.len = len;
        pb.target = target.data();
        pb.tlen = tlen;
        for (const bool damage_free : {false, true}) {
            // d[a][j]: read[0, a) against a target substring ending at column j.
            std::vector<int> prev(static_cast<size_t>(tlen + 1), 0), cur(static_cast<size_t>(tlen + 1));
            for (int a = 1; a <= len; ++a) {
                cur[0] = a;
                for (int j = 1; j <= tlen; ++j) {
                    const BaseClass cls = classify_base(target[static_cast<size_t>(j - 1)], read[static_cast<size_t>(a - 1)]);
                    const int sub = cls == BaseClass::Match || (damage_free && cls == BaseClass::Damage) ? 0 : 1;
                    cur[static_cast<size_t>(j)] = std::min({prev[static_cast<size_t>(j - 1)] + sub, prev[static_cast<size_t>(j)] + 1,
                                                            cur[static_cast<size_t>(j - 1)] + 1});
                }
                std::swap(prev, cur);
            }
            const int expected = *std::min_element(prev.begin(), prev.end());
            const int got = aligner.min_differences(pb, damage_free);
            if (got != expected) {
                ++failures;
                brewery_test::record_failure(__FILE__, __LINE__,
                                             "min_differences len=" + std::to_string(len) + " tlen=" + std::to_string(tlen) +
                                                 " damage_free=" + std::to_string(damage_free) + ": expected " +
                                                 std::to_string(expected) + ", got " + std::to_string(got));
            }
        }
    }
}

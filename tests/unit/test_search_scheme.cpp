// The seed search (scheme_search.hpp) against the brute-force admissible set (search_oracle.hpp)
// and against the backtracking search (RySearcher), on random references with planted
// transversions, transitions, indels and Ns, tandem repeats and paralogs, and reads at the ends
// of the reference and across the junction of its two strands.
//
//   complete:  with -N every locus (text position, n_ins, n_del) of the oracle is reported with
//              the oracle's best RY score, each SA interval and gap count once, and the hits
//              equal RySearcher's (interval, n_ins, n_del, score) one for one;
//   window:    without -N, with a simulated verifier feeding s*, d* and the best count back,
//              both searchers deliver the same candidates and end with the same feedback;
//   lossy:     pieces of at least a minimum length (fewer than e + 1) report a subset.
#include "align/scheme_search.hpp"

#include "naive_ry_fm.hpp"
#include "search_oracle.hpp"
#include "test.hpp"

#include <algorithm>
#include <climits>
#include <cstdio>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

using namespace brewery;
using namespace brewery_test;

namespace {

SearchParams adna_params() {  // bwa aln -n 0.01 -o 2 -l 16500
    SearchParams sp;
    sp.max_gapo = 2;
    sp.seed_len = 16500;
    return sp;
}

/// A hit's key as both searchers deliver it: SA interval, gap counts.
using HitKey = std::tuple<uint64_t, uint64_t, int, int>;

struct Case {
    std::string read;
    int D = 0, K = 0;
};

/// Random reads: unrelated, or from a random position, strand and region (near either end of
/// the reference, or across the junction of T = F . rc(F)) with mutations.
std::vector<Case> make_reads(std::mt19937_64& rng, const std::string& ref, int n, int min_len, int max_len,
                             int fixed_diff, int ry_diff, float fnr) {
    std::vector<Case> out;
    const std::string rc = dna::reverse_complement_copy(ref);
    const std::string t = ref + rc;
    for (int q = 0; q < n; ++q) {
        const int len = min_len + static_cast<int>(rng() % static_cast<uint64_t>(max_len - min_len + 1));
        std::string read;
        const unsigned kind = rng() % 12;
        if (kind == 0) {
            read = random_dna(rng, static_cast<size_t>(len));
        } else {
            size_t pos;
            if (kind == 1)
                pos = rng() % 8;  // the start of F (or, reverse-complemented, the end of T)
            else if (kind == 2)
                pos = ref.size() - static_cast<size_t>(len) + rng() % 8 - 4;  // across the junction
            else
                pos = rng() % (t.size() - static_cast<size_t>(len));
            pos = std::min(pos, t.size() - static_cast<size_t>(len));
            read = t.substr(pos, static_cast<size_t>(len));
            Mutations mu;
            mu.transitions = static_cast<int>(rng() % 6);
            mu.transversions = static_cast<int>(rng() % 4);
            mu.indels = kind >= 8 ? 1 + static_cast<int>(rng() % 2) : 0;
            mu.ns = kind == 7 ? 1 + static_cast<int>(rng() % 2) : 0;
            read = mutate(rng, read, mu);
        }
        const int L = static_cast<int>(read.size());
        const int D = fixed_diff >= 0 ? fixed_diff : bwa_maxdiff(L, fnr);
        out.push_back(Case{read, D, ry_diff >= 0 ? std::min(ry_diff, D) : D});
    }
    return out;
}

OracleParams oracle_params(const SearchParams& sp, int D, int K) {
    OracleParams op;
    op.max_diff = D;
    op.max_gapo = sp.max_gapo;
    op.max_gape = sp.max_gape;
    op.gape_mode = sp.gape_mode;
    op.indel_end_skip = sp.indel_end_skip;
    op.log_gap = sp.log_gap;
    op.max_ry_diff = K;
    return op;
}

struct Tally {
    long reads = 0, loci = 0, hits = 0, scheme_nodes = 0, bt_nodes = 0, failures = 0;
};

// -N: the scheme's hits against the oracle and against RySearcher.
void check_complete(const NaiveRyFm& fm, const SearchParams& sp, const Case& c, Tally& tally, const char* name) {
    SearchParams p = sp;
    p.non_stop = true;
    SchemeSearcher<NaiveRyFm> scheme(fm, p);
    RySearcher<NaiveRyFm> bt(fm, p);
    const std::vector<uint8_t> s = search_string(c.read);
    const std::vector<uint8_t> ry = ry_image(s);
    const int len = static_cast<int>(s.size());
    const auto fail = [&](const std::string& what) {
        if (++tally.failures <= 20)
            std::fprintf(stderr, "    [%s] %s: read %s (len %d, D %d, K %d)\n", name, what.c_str(), c.read.c_str(), len,
                         c.D, c.K);
    };

    std::map<HitKey, int> mine, theirs;
    SearchControl ctl;
    SearchStats st;
    int prev = -1;
    scheme.search(s.data(), len, c.D, c.K, ctl, [&](const RyHit& h) {
        if (h.score < prev) fail("hits out of score order");
        prev = h.score;
        if (h.score != h.n_mm * p.s_mm + h.n_gapo * p.s_gapo + h.n_gape * p.s_gape) fail("score formula");
        if (h.n_ins + h.n_del != h.n_gapo + h.n_gape) fail("gap counters");
        if (h.n_mm + h.n_gapo + h.n_gape > c.K) fail("budget exceeded");
        if (!mine.emplace(HitKey{h.k, h.l, h.n_ins, h.n_del}, h.score).second) fail("interval reported twice");
    }, &st);
    tally.scheme_nodes += static_cast<long>(st.popped);
    SearchControl ctl2;
    bt.search(s.data(), len, c.D, c.K, ctl2, [&](const RyHit& h) {
        const auto [it, ins] = theirs.emplace(HitKey{h.k, h.l, h.n_ins, h.n_del}, h.score);
        if (!ins) it->second = std::min(it->second, h.score);
    }, &st);
    tally.bt_nodes += static_cast<long>(st.popped);
    ++tally.reads;
    tally.hits += static_cast<long>(mine.size());
    if (mine != theirs) {
        int only_mine = 0, only_theirs = 0, score_diff = 0;
        for (const auto& [k, v] : mine) {
            const auto it = theirs.find(k);
            if (it == theirs.end()) ++only_mine;
            else if (it->second != v) ++score_diff;
        }
        for (const auto& [k, v] : theirs) only_theirs += mine.count(k) == 0;
        fail("hits differ from RySearcher's: " + std::to_string(only_mine) + " only here, " +
             std::to_string(only_theirs) + " only there, " + std::to_string(score_diff) + " with another score");
    }

    LocusScores found;
    for (const auto& [key, score] : mine)
        for (uint64_t r = std::get<0>(key); r <= std::get<1>(key); ++r) {
            const Locus l{fm.sa(r), std::get<2>(key), std::get<3>(key)};
            const auto it = found.find(l);
            if (it == found.end() || score < it->second) found[l] = score;
        }
    const LocusScores oracle = admissible_loci(fm.text(), ry.data(), len, oracle_params(p, c.D, c.K), p.s_mm, p.s_gapo, p.s_gape);
    tally.loci += static_cast<long>(oracle.size());
    if (found != oracle) fail("loci differ from the oracle's (" + std::to_string(found.size()) + " vs " +
                              std::to_string(oracle.size()) + ")");
}

void run_complete(const char* name, const SearchParams& sp, uint64_t seed, int n_refs, int reads_per_ref,
                  int min_len, int max_len, int fixed_diff, int ry_diff, float fnr = 0.01f) {
    std::mt19937_64 rng(seed);
    Tally tally;
    for (int r = 0; r < n_refs; ++r) {
        const std::string ref = random_reference(rng, 800 + rng() % 1601);
        const NaiveRyFm fm(ref);
        for (const Case& c : make_reads(rng, ref, reads_per_ref * test_scale(), min_len, max_len, fixed_diff, ry_diff, fnr))
            check_complete(fm, sp, c, tally, name);
    }
    std::fprintf(stderr, "  %-30s reads %5ld  oracle loci %6ld  hits %6ld  nodes scheme %8ld / backtrack %8ld  failures %ld\n",
                 name, tally.reads, tally.loci, tally.hits, tally.scheme_nodes, tally.bt_nodes, tally.failures);
    CHECK_EQ(tally.failures, 0L);
}

// Without -N: a simulated verifier. Every candidate row (text position q, n_ins, n_del) verifies
// to a DNA score of at least the best RY score of its locus (that score plus 0-2 mismatch
// penalties, from a hash) and as many window differences (score / s_mm, or / the least nonzero
// penalty when s_mm is 0) plus 0-1; the feedback is the engine's (loci by text position: best
// score s*, d* over the loci at s*, their number).
struct SimVerifier {
    const NaiveRyFm* fm;
    const LocusScores* best;  ///< the best RY score of every admissible locus
    int s_mm = 30;            ///< the mismatch penalty added from the hash
    int unit = 30;            ///< score per window difference
    std::map<uint64_t, std::pair<int, int>> loci;  ///< position -> (score, max diffs at it)
    std::set<std::tuple<uint64_t, int, int>> verified;

    void on_hit(const RyHit& h, SearchControl& ctl) {
        for (uint64_t r = h.k; r <= h.l; ++r) {
            const uint64_t q = fm->sa(r);
            if (!verified.emplace(q, h.n_ins, h.n_del).second) continue;
            const auto it = best->find(Locus{q, h.n_ins, h.n_del});
            if (it == best->end()) continue;  // not admissible: the verifier rejects it
            const uint64_t hash = (q * 0x9E3779B97F4A7C15ull) ^ static_cast<uint64_t>(h.n_ins * 7 + h.n_del);
            const int score = it->second + s_mm * static_cast<int>(hash >> 61 & 1) + s_mm * static_cast<int>(hash >> 62 & 1);
            const int nd = it->second / unit + static_cast<int>(hash >> 60 & 1);
            auto& l = loci.try_emplace(q, INT_MAX, -1).first->second;
            if (score < l.first) l = {score, nd};
            else if (score == l.first) l.second = std::max(l.second, nd);
            if (score < ctl.best_score) {
                ctl.best_score = score;
                ctl.dstar = nd;
            } else if (score == ctl.best_score) {
                ctl.dstar = std::max(ctl.dstar, nd);
            }
            int64_t n = 0;
            for (const auto& [pos, v] : loci) n += v.first == ctl.best_score;
            ctl.best_count = n;
        }
    }
};

void run_window(const char* name, const SearchParams& sp, uint64_t seed, int n_refs, int reads_per_ref, int min_len,
                int max_len, int fixed_diff, int ry_diff) {
    std::mt19937_64 rng(seed);
    long reads = 0, failures = 0, cands = 0;
    for (int r = 0; r < n_refs; ++r) {
        const std::string ref = random_reference(rng, 800 + rng() % 1601);
        const NaiveRyFm fm(ref);
        SchemeSearcher<NaiveRyFm> scheme(fm, sp);
        RySearcher<NaiveRyFm> bt(fm, sp);
        for (const Case& c : make_reads(rng, ref, reads_per_ref * test_scale(), min_len, max_len, fixed_diff, ry_diff, 0.01f)) {
            const std::vector<uint8_t> s = search_string(c.read);
            const std::vector<uint8_t> ry = ry_image(s);
            const int len = static_cast<int>(s.size());
            const LocusScores best =
                admissible_loci(fm.text(), ry.data(), len, oracle_params(sp, c.D, c.K), sp.s_mm, sp.s_gapo, sp.s_gape);
            int unit = sp.s_mm;
            for (const int pen : {sp.s_gapo, sp.s_gape})
                if (pen > 0 && (unit == 0 || pen < unit)) unit = pen;
            unit = std::max(unit, 1);
            SimVerifier va{&fm, &best, sp.s_mm, unit, {}, {}}, vb{&fm, &best, sp.s_mm, unit, {}, {}};
            SearchControl ca, cb;
            scheme.search(s.data(), len, c.D, c.K, ca, [&](const RyHit& h) { va.on_hit(h, ca); });
            bt.search(s.data(), len, c.D, c.K, cb, [&](const RyHit& h) { vb.on_hit(h, cb); });
            ++reads;
            cands += static_cast<long>(va.verified.size());
            if (va.verified != vb.verified || ca.best_score != cb.best_score || ca.dstar != cb.dstar ||
                ca.best_count != cb.best_count) {
                if (++failures <= 20)
                    std::fprintf(stderr, "    [%s] read %s (D %d K %d): candidates %zu vs %zu, s* %d/%d, d* %d/%d, count %lld/%lld\n",
                                 name, c.read.c_str(), c.D, c.K, va.verified.size(), vb.verified.size(), ca.best_score,
                                 cb.best_score, ca.dstar, cb.dstar, static_cast<long long>(ca.best_count),
                                 static_cast<long long>(cb.best_count));
            }
        }
    }
    std::fprintf(stderr, "  %-30s reads %5ld  candidates %7ld  failures %ld\n", name, reads, cands, failures);
    CHECK_EQ(failures, 0L);
}

}  // namespace

TEST_CASE("align.search_scheme.complete_adna") {
    for (int k : {0, 1, 2, 3}) run_complete("-n 0.01 -o 2, k_RY fixed", adna_params(), 100 + k, 3, 40, 15, 90, -1, k);
    run_complete("-n 0.01 -o 2, k_RY = D", adna_params(), 110, 3, 40, 15, 90, -1, -1);
}

TEST_CASE("align.search_scheme.complete_long_reads") {
    run_complete("k 3-4, 100-160 bp", adna_params(), 120, 2, 20, 100, 160, 4, -1);
}

TEST_CASE("align.search_scheme.complete_options") {
    SearchParams one = adna_params();
    one.max_gapo = 1;
    run_complete("-o 1", one, 130, 2, 40, 15, 80, 3, -1);
    for (int iskip : {0, 1, 2, 3}) {
        SearchParams sp = adna_params();
        sp.indel_end_skip = iskip;
        run_complete("-i small", sp, 140 + static_cast<uint64_t>(iskip), 2, 30, 12, 60, 3, -1);
    }
    SearchParams lg = adna_params();
    lg.log_gap = true;
    run_complete("-L", lg, 150, 2, 30, 15, 80, 4, -1);
    SearchParams ge = adna_params();
    ge.max_gape = 1;
    run_complete("max_gape 1", ge, 151, 2, 30, 15, 80, 4, -1);
    SearchParams pen = adna_params();
    pen.s_mm = 50;
    pen.s_gapo = 20;
    pen.s_gape = 10;
    run_complete("penalties 5/2/1", pen, 152, 2, 30, 15, 80, 3, -1);
}

// A zero penalty makes a difference free: the strata's score floors (e * least penalty) are 0,
// so nothing may be delivered or pruned on them before the last stratum (bwa -O 0, -E 0, -M 0).
SearchParams zero_penalty_params(int s_mm, int s_gapo, int s_gape) {
    SearchParams sp = adna_params();
    sp.s_mm = s_mm;
    sp.s_gapo = s_gapo;
    sp.s_gape = s_gape;
    return sp;
}

TEST_CASE("align.search_scheme.complete_zero_penalties") {
    run_complete("penalties 3/0/3", zero_penalty_params(30, 0, 30), 180, 2, 30, 15, 80, 3, -1);
    run_complete("penalties 0/11/4", zero_penalty_params(0, 110, 40), 181, 2, 30, 15, 80, 3, -1);
    run_complete("penalties 3/11/0", zero_penalty_params(30, 110, 0), 182, 2, 30, 15, 80, 3, -1);
    SearchParams o3 = zero_penalty_params(30, 0, 30);
    o3.max_gapo = 3;
    o3.max_gape = 3;
    o3.indel_end_skip = 0;
    run_complete("penalties 3/0/3, -o 3 -i 0", o3, 183, 2, 30, 15, 80, 5, 2);
}

TEST_CASE("align.search_scheme.window_zero_penalties") {
    SearchParams o3 = zero_penalty_params(30, 0, 30);
    o3.max_gapo = 3;
    o3.max_gape = 3;
    o3.indel_end_skip = 0;
    run_window("window, 3/0/3, -o 3 -i 0", o3, 220, 3, 60, 15, 80, 5, 2);
    run_window("window, 0/11/4", zero_penalty_params(0, 110, 40), 221, 3, 60, 15, 80, -1, 2);
    run_window("window, 3/11/0", zero_penalty_params(30, 110, 0), 222, 3, 60, 15, 80, -1, 3);
}

TEST_CASE("align.search_scheme.zero_penalty_window_repro") {
    // The verifier's case (penalties 30/0/30, D 5, K 2, -o 1, max_gape 3, -i 0; DNA = RY
    // feedback): after stratum 1 s* = 0, and the clamped least penalty (1) pruned the stratum-2
    // paths that still needed a free gap, losing the loci at 4, 10 and 57 (score 30, 2 diffs).
    const NaiveRyFm fm("TTGAAGCACAAGCCTGCAGCGCCAGATGCGCT");
    SearchParams sp = zero_penalty_params(30, 0, 30);
    sp.max_gapo = 1;
    sp.max_gape = 3;
    sp.indel_end_skip = 0;
    const std::vector<uint8_t> s = search_string("TCAGGTTA");
    const int len = static_cast<int>(s.size());
    std::set<std::tuple<uint64_t, int, int>> got[2];
    for (int which = 0; which < 2; ++which) {
        SearchControl ctl;
        const auto cb = [&](const RyHit& h) {
            const int d = h.n_mm + h.n_gapo + h.n_gape;
            const int64_t n = static_cast<int64_t>(h.l - h.k + 1);
            for (uint64_t r = h.k; r <= h.l; ++r) got[which].emplace(fm.sa(r), h.n_ins, h.n_del);
            if (h.score < ctl.best_score) {
                ctl.best_score = h.score;
                ctl.dstar = d;
                ctl.best_count = n;
            } else if (h.score == ctl.best_score) {
                ctl.dstar = std::max(ctl.dstar, d);
                ctl.best_count += n;
            }
        };
        if (which == 0) SchemeSearcher<NaiveRyFm>(fm, sp).search(s.data(), len, 5, 2, ctl, cb);
        else RySearcher<NaiveRyFm>(fm, sp).search(s.data(), len, 5, 2, ctl, cb);
    }
    CHECK(!got[1].empty());
    CHECK(got[0] == got[1]);
}

TEST_CASE("align.search_scheme.complete_tiny_reads") {
    // Reads with fewer bases than e + 1 pieces fall back to one search from the read's end.
    run_complete("2-8 bp, k 3", adna_params(), 160, 2, 60, 2, 8, 3, -1);
}

TEST_CASE("align.search_scheme.complete_extra_pieces") {
    for (int extra : {1, 2}) {
        SearchParams sp = adna_params();
        sp.scheme_extra_pieces = extra;
        run_complete("extra pieces", sp, 170 + static_cast<uint64_t>(extra), 2, 30, 15, 90, -1, 3);
    }
    SearchParams sl = adna_params();
    sl.scheme_seed_len = 5;  // pieces of >= 5 bases: lossless for reads of >= 5 (e + 1) bases
    run_complete("seed length 5, >= 20 bp", sl, 175, 2, 30, 20, 90, 3, -1);
}

TEST_CASE("align.search_scheme.window_matches_backtracking") {
    for (int k : {1, 2, 3}) run_window("window, k_RY fixed", adna_params(), 200 + k, 3, 60, 15, 100, -1, k);
    run_window("window, k_RY = D", adna_params(), 210, 3, 60, 15, 100, -1, -1);
    SearchParams top = adna_params();
    top.max_top2 = 2;
    run_window("window, -R 2", top, 211, 3, 60, 15, 60, -1, 2);
}

TEST_CASE("align.search_scheme.lossy_seeds_are_sound") {
    std::mt19937_64 rng(300);
    for (int r = 0; r < 2; ++r) {
        const std::string ref = random_reference(rng, 1500);
        const NaiveRyFm fm(ref);
        for (const bool fixed : {false, true}) {
            SearchParams sp = adna_params();
            sp.non_stop = true;
            sp.scheme_seed_len = 24;
            sp.scheme_fixed_seeds = fixed;
            SchemeSearcher<NaiveRyFm> scheme(fm, sp);
            for (const Case& c : make_reads(rng, ref, 40, 20, 90, -1, 3, 0.01f)) {
                const std::vector<uint8_t> s = search_string(c.read);
                const std::vector<uint8_t> ry = ry_image(s);
                const int len = static_cast<int>(s.size());
                const LocusScores oracle = admissible_loci(fm.text(), ry.data(), len, oracle_params(sp, c.D, c.K));
                SearchControl ctl;
                bool sound = true;
                scheme.search(s.data(), len, c.D, c.K, ctl, [&](const RyHit& h) {
                    for (uint64_t row = h.k; row <= h.l; ++row) {
                        const auto it = oracle.find(Locus{fm.sa(row), h.n_ins, h.n_del});
                        sound = sound && it != oracle.end() && it->second <= h.score;
                    }
                });
                CHECK(sound);
            }
        }
    }
}

TEST_CASE("align.search_scheme.node_limit") {
    // -m: a search past kNodesPerEntry * max_entries nodes ends as Aborted, after delivering the
    // loci it found (sound, in score order); with the default cap the same read completes. A
    // nearly-all-purine reference: RY homopolymer, where gap placements multiply.
    std::mt19937_64 rng(400);
    std::string ref;
    for (int i = 0; i < 600; ++i) ref += rng() % 40 ? "AG"[rng() & 1] : "CT"[rng() & 1];
    const NaiveRyFm fm(ref);
    const std::string read = dna::reverse_complement_copy(ref.substr(200, 40));
    const std::vector<uint8_t> s = search_string(read);
    const std::vector<uint8_t> ry = ry_image(s);
    const int len = static_cast<int>(s.size());
    SearchParams sp = adna_params();
    sp.non_stop = true;
    sp.max_gapo = 2;
    sp.max_gape = 3;
    const LocusScores oracle = admissible_loci(fm.text(), ry.data(), len, oracle_params(sp, 4, 4));
    for (const int max_entries : {1000, 2000000}) {
        sp.max_entries = max_entries;
        SchemeSearcher<NaiveRyFm> scheme(fm, sp);
        SearchControl ctl;
        SearchStats st;
        LocusScores found;
        bool sound = true, ordered = true;
        int prev = -1;
        scheme.search(s.data(), len, 4, 4, ctl, [&](const RyHit& h) {
            ordered = ordered && h.score >= prev;
            prev = h.score;
            for (uint64_t row = h.k; row <= h.l; ++row) {
                const Locus l{fm.sa(row), h.n_ins, h.n_del};
                const auto it = oracle.find(l);
                sound = sound && it != oracle.end() && it->second <= h.score;
                found.emplace(l, h.score);
            }
        }, &st);
        CHECK(sound);
        CHECK(ordered);
        CHECK(!found.empty());  // the exact locus (stratum 0) is delivered before the cap
        if (max_entries == 1000) {
            CHECK(st.aborted);
            CHECK(st.end == SearchEnd::Aborted);
            CHECK(st.popped > SchemeSearcher<NaiveRyFm>::kNodesPerEntry * 1000);
            CHECK(st.popped < SchemeSearcher<NaiveRyFm>::kNodesPerEntry * 1000 + 64);
            CHECK(found.size() < oracle.size());
        } else {
            CHECK(!st.aborted);
            CHECK(st.end == SearchEnd::Exhausted);
            CHECK_EQ(found.size(), oracle.size());
        }
    }
    SearchParams bad = adna_params();
    bad.max_entries = -1;
    CHECK_THROWS_AS(SchemeSearcher<NaiveRyFm>(fm, bad), std::invalid_argument);
}

TEST_CASE("align.search_scheme.parameters") {
    const NaiveRyFm fm(std::string(200, 'A') + "CGTACGTTGCA");
    SearchParams sp = adna_params();
    sp.gape_mode = false;
    CHECK_THROWS_AS(SchemeSearcher<NaiveRyFm>(fm, sp), std::invalid_argument);
    SearchParams seeded = adna_params();
    seeded.seed_len = 32;
    const SchemeSearcher<NaiveRyFm> s32(fm, seeded);
    CHECK(s32.supports(32));
    CHECK(!s32.supports(33));
    SearchParams pp = adna_params();
    const SchemeSearcher<NaiveRyFm> plain(fm, pp);
    CHECK_EQ(plain.pieces(0, 50), 1);
    CHECK_EQ(plain.pieces(3, 50), 4);
    CHECK_EQ(plain.pieces(3, 2), 2);
    pp.scheme_extra_pieces = 2;
    pp.scheme_seed_len = 20;
    const SchemeSearcher<NaiveRyFm> min_len(fm, pp);
    CHECK_EQ(min_len.pieces(1, 100), 4);  // e + 1 + 2 = 4 pieces of 25
    CHECK_EQ(min_len.pieces(3, 50), 2);   // 50 / 20 = 2: lossy for e = 3
    pp.scheme_fixed_seeds = true;
    const SchemeSearcher<NaiveRyFm> fixed(fm, pp);
    CHECK_EQ(fixed.pieces(0, 100), 5);
    CHECK_EQ(fixed.pieces(0, 19), 1);
}

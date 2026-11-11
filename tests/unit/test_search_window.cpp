// The reporting-window and stop logic of RySearcher (ry_search.hpp), driven by a scripted
// verification callback, plus the remaining edge cases of the search contract.
//
// The callback plays a fake DNA verifier. Each candidate (k, l, n_ins, n_del) gets a
// deterministic DNA score: the lowest RY score of any path to it (taken from a -N run) plus
// 0-27 damage substitutions at 5 and 0-1 non-damage transitions at s_mm; the transitions
// also count as differences, and a candidate with more than max_diff differences is
// rejected. The DNA score is therefore >= the RY score of the candidate's best path, as
// the contract assumes, and the best DNA hit is often not the first RY hit, so s* and d*
// change during the search. The window bwa would report in DNA space is computed from the
// -N run, and the iterative run must deliver every candidate in it.
#include "align/ry_search.hpp"

#include "naive_ry_fm.hpp"
#include "search_oracle.hpp"
#include "test.hpp"

#include <cstdio>
#include <functional>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

using namespace brewery;
using namespace brewery_test;

namespace {

struct Key {
    uint64_t k, l;
    int n_ins, n_del;
    bool operator<(const Key& o) const { return std::tie(k, l, n_ins, n_del) < std::tie(o.k, o.l, o.n_ins, o.n_del); }
};

Key key_of(const RyHit& h) { return Key{h.k, h.l, h.n_ins, h.n_del}; }

struct FakeDna {
    int score = 0, diffs = 0;
};

uint64_t mix(uint64_t x) {  // splitmix64 finalizer
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

int ry_diffs(const RyHit& h, const SearchParams& sp) { return h.n_mm + h.n_gapo + (sp.gape_mode ? h.n_gape : 0); }

using Table = std::map<Key, FakeDna>;

/// Fake DNA verification of every candidate of a -N hit list (first hit of a key = its
/// lowest RY score, since hits come in non-decreasing score order).
Table fake_table(const std::vector<RyHit>& nonstop, const SearchParams& sp, uint64_t salt) {
    Table t;
    for (const RyHit& h : nonstop) {
        const Key key = key_of(h);
        if (t.count(key)) continue;
        const uint64_t x = mix(salt ^ mix(h.k * 0x100000001b3ull ^ h.l ^ (uint64_t(h.n_ins) << 40 ^ uint64_t(h.n_del) << 50)));
        // Mostly light damage; a quarter of the candidates are heavily damaged, so that the
        // first RY hit is often not the best DNA hit.
        const int n_dmg = static_cast<int>((x & 3) + ((x >> 4) % 4 == 0 ? 4 + (x >> 12) % 21 : 0));
        const int n_ts = (x >> 8) % 4 == 0 ? 1 : 0;
        t[key] = FakeDna{h.score + 5 * n_dmg + sp.s_mm * n_ts, ry_diffs(h, sp) + n_ts};
    }
    return t;
}

/// The callback: accepts candidates with at most max_diff DNA differences and maintains
/// s*, d* (max over best hits) and the number of distinct rows at s*. It also records
/// hits that the stop and prune rules should have prevented, given ctl at delivery time.
struct FakeVerifier {
    const Table& table;
    const SearchParams& sp;
    int max_diff;
    SearchControl& ctl;
    std::vector<RyHit> hits;
    std::set<uint64_t> best_rows;
    int n_best_changes = 0;
    std::vector<std::string> violations;

    void operator()(const RyHit& h) {
        hits.push_back(h);
        if (!sp.non_stop && ctl.best_score != INT_MAX) {
            if (h.score > ctl.best_score + sp.s_mm) violations.push_back("hit beyond the score window");
            if (h.score > ctl.best_score && ctl.best_count > sp.max_top2) violations.push_back("hit after top2b");
            if (h.score > ctl.best_score && ry_diffs(h, sp) > std::min(max_diff, ctl.dstar + 1))
                violations.push_back("hit beyond the difference window");
        }
        const auto it = table.find(key_of(h));
        if (it == table.end()) throw std::logic_error("hit not found by the -N search");
        const FakeDna& f = it->second;
        if (f.diffs > max_diff) return;
        if (f.score < ctl.best_score) {
            if (ctl.best_score != INT_MAX) ++n_best_changes;
            ctl.best_score = f.score;
            ctl.dstar = f.diffs;
            best_rows.clear();
        }
        if (f.score == ctl.best_score) {
            ctl.dstar = std::max(ctl.dstar, f.diffs);
            for (uint64_t r = h.k; r <= h.l; ++r) best_rows.insert(r);
            ctl.best_count = static_cast<int64_t>(best_rows.size());
        }
    }
};

/// What a correct search must deliver: the bwa window over the accepted candidates.
std::set<Key> expected_window(const Table& table, int max_diff, const SearchParams& sp) {
    int best = INT_MAX, dstar = -1;
    for (const auto& [key, f] : table)
        if (f.diffs <= max_diff && f.score < best) best = f.score;
    if (best == INT_MAX) return {};
    std::set<uint64_t> rows;
    for (const auto& [key, f] : table)
        if (f.diffs <= max_diff && f.score == best) {
            dstar = std::max(dstar, f.diffs);
            for (uint64_t r = key.k; r <= key.l; ++r) rows.insert(r);
        }
    const bool top2b = static_cast<int64_t>(rows.size()) > sp.max_top2;
    std::set<Key> w;
    for (const auto& [key, f] : table) {
        if (f.diffs > std::min(max_diff, dstar + 1)) continue;
        if (top2b ? f.score == best : f.score <= best + sp.s_mm) w.insert(key);
    }
    return w;
}

struct Totals {
    long reads = 0, nonstop_popped = 0, popped = 0, window = 0, best_changes = 0, failures = 0;
    long ends[6] = {0, 0, 0, 0, 0, 0};
};

void check_window_read(const NaiveRyFm& fm, const SearchParams& base, const std::string& read, int D,
                       uint64_t salt, Totals& tot) {
    const auto fail = [&](const std::string& what) {
        if (++tot.failures <= 10) std::fprintf(stderr, "    %s: %s\n", read.c_str(), what.c_str());
    };
    const std::vector<uint8_t> s = search_string(read);
    const int len = static_cast<int>(s.size());

    SearchParams nsp = base;
    nsp.non_stop = true;
    RySearcher<NaiveRyFm> nonstop(fm, nsp);
    std::vector<RyHit> all;
    SearchControl nctl;
    SearchStats nst;
    nonstop.search(s.data(), len, D, nctl, [&](const RyHit& h) { all.push_back(h); }, &nst);
    const Table table = fake_table(all, base, salt);

    // -N ignores the window even when the callback maintains it.
    {
        SearchControl ctl;
        FakeVerifier v{table, nsp, D, ctl, {}, {}, 0, {}};
        SearchStats st;
        nonstop.search(s.data(), len, D, ctl, std::ref(v), &st);
        if (v.hits.size() != all.size() || st.popped != nst.popped) fail("-N run depends on the callback");
    }

    RySearcher<NaiveRyFm> searcher(fm, base);
    SearchControl ctl;
    FakeVerifier v{table, base, D, ctl, {}, {}, 0, {}};
    SearchStats st;
    searcher.search(s.data(), len, D, ctl, std::ref(v), &st);

    ++tot.reads;
    tot.nonstop_popped += static_cast<long>(nst.popped);
    tot.popped += static_cast<long>(st.popped);
    tot.best_changes += v.n_best_changes;
    ++tot.ends[static_cast<int>(st.end)];

    for (const std::string& what : v.violations) fail(what);
    for (size_t i = 1; i < v.hits.size(); ++i)
        if (v.hits[i].score < v.hits[i - 1].score) fail("hits out of score order");
    const std::set<Key> want = expected_window(table, D, base);
    tot.window += static_cast<long>(want.size());
    std::set<Key> got;
    for (const RyHit& h : v.hits) got.insert(key_of(h));
    for (const Key& key : want)
        if (!got.count(key)) {
            const FakeDna& f = table.at(key);
            fail("window candidate not delivered: [" + std::to_string(key.k) + "," + std::to_string(key.l) +
                 "] ins=" + std::to_string(key.n_ins) + " del=" + std::to_string(key.n_del) +
                 " dna=" + std::to_string(f.score) + " diffs=" + std::to_string(f.diffs) +
                 " s*=" + std::to_string(ctl.best_score) + " d*=" + std::to_string(ctl.dstar));
        }
    if (st.popped > nst.popped) fail("the iterative search popped more than -N");
    if (ctl.best_score == INT_MAX && (st.popped != nst.popped || v.hits.size() != all.size()))
        fail("without an accepted hit the search must run to the full budget");
    if (ctl.best_score != INT_MAX && st.end == SearchEnd::Exhausted && v.hits.size() > all.size())
        fail("more hits than -N");
    if (st.end == SearchEnd::Top2b && ctl.best_count <= base.max_top2) fail("Top2b without enough best hits");
}

Totals run_window(const char* name, const SearchParams& sp, const std::string& ref, uint64_t seed, int n_reads,
                  float fnr) {
    const NaiveRyFm fm(ref);
    std::mt19937_64 rng(seed);
    Totals tot;
    n_reads *= test_scale();
    for (int i = 0; i < n_reads; ++i) {
        const ReadClass cls = kReadClasses[static_cast<size_t>(i) % std::size(kReadClasses)];
        const int len = 15 + static_cast<int>(rng() % 66);
        const std::string read = simulate_read(rng, ref, len, cls);
        check_window_read(fm, sp, read, bwa_maxdiff(static_cast<int>(read.size()), fnr), rng(), tot);
    }
    std::fprintf(stderr,
                 "  %-10s reads %ld  window candidates %ld  s* lowered after first hit: %ld  popped %ld vs -N %ld"
                 "  ends: exhausted %ld window %ld top2b %ld  failures %ld\n",
                 name, tot.reads, tot.window, tot.best_changes, tot.popped, tot.nonstop_popped,
                 tot.ends[static_cast<int>(SearchEnd::Exhausted)], tot.ends[static_cast<int>(SearchEnd::ScoreWindow)],
                 tot.ends[static_cast<int>(SearchEnd::Top2b)], tot.failures);
    CHECK_EQ(tot.failures, 0L);
    CHECK(tot.best_changes > 0);  // the scenario where pruning early would be wrong occurred
    CHECK(tot.popped < tot.nonstop_popped);
    return tot;
}

SearchParams adna_params() {
    SearchParams sp;
    sp.max_gapo = 2;
    return sp;
}

/// Reference with four exact copies of a 150 bp segment (top2b).
std::string repeat_reference(uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::string ref = random_reference(rng, 3000);
    const std::string segment = ref.substr(200, 150);
    for (size_t c = 0; c < 3; ++c) ref.replace(800 + 700 * c, segment.size(), segment);
    return ref;
}

std::vector<uint8_t> codes(const std::string& read) { return search_string(read); }

}  // namespace

TEST_CASE("align.search_window.score_and_diff_window") {
    std::mt19937_64 rng(31);
    run_window("-n 0.01 -o 2", adna_params(), random_reference(rng, 3000), 32, 300, 0.01f);
    run_window("-n 0.04", SearchParams{}, random_reference(rng, 3000), 33, 300, 0.04f);
}

TEST_CASE("align.search_window.top2b") {
    SearchParams sp = adna_params();
    sp.max_top2 = 2;
    const Totals r2 = run_window("-R 2", sp, repeat_reference(34), 35, 300, 0.01f);
    CHECK(r2.ends[static_cast<int>(SearchEnd::Top2b)] > 0);
    sp.max_top2 = 0;
    const Totals r0 = run_window("-R 0", sp, repeat_reference(36), 37, 200, 0.01f);
    CHECK(r0.ends[static_cast<int>(SearchEnd::Top2b)] > r0.ends[static_cast<int>(SearchEnd::ScoreWindow)]);
}

TEST_CASE("align.search_window.stop_request") {
    std::mt19937_64 rng(40);
    const std::string ref = random_reference(rng, 2000);
    const NaiveRyFm fm(ref);
    for (bool non_stop : {false, true}) {
        SearchParams sp = adna_params();
        sp.non_stop = non_stop;
        RySearcher<NaiveRyFm> searcher(fm, sp);
        // A random 16-mer has dozens of 3-difference RY hits in a 2 kb text.
        const std::vector<uint8_t> s = codes(random_dna(rng, 16));
        int n = 0;
        SearchControl ctl;
        SearchStats st;
        searcher.search(s.data(), 16, 3, ctl, [&](const RyHit&) { ctl.stop = ++n == 3; }, &st);
        CHECK_EQ(n, 3);
        CHECK_EQ(st.hits, uint64_t{3});
        CHECK(st.end == SearchEnd::Stopped);
    }
}

TEST_CASE("align.search_window.queue_limit") {
    std::mt19937_64 rng(41);
    const NaiveRyFm fm(random_reference(rng, 2000));
    SearchParams sp = adna_params();
    sp.max_entries = 50;
    RySearcher<NaiveRyFm> searcher(fm, sp);
    const std::vector<uint8_t> s = codes(random_dna(rng, 20));
    SearchControl ctl;
    SearchStats st;
    searcher.search(s.data(), 20, 3, ctl, [](const RyHit&) {}, &st);
    CHECK(st.aborted);
    CHECK(st.end == SearchEnd::Aborted);
    CHECK(st.max_queue > 50);
}

TEST_CASE("align.search_window.too_many_n") {
    std::mt19937_64 rng(42);
    const std::string ref = random_reference(rng, 2000);
    const NaiveRyFm fm(ref);
    RySearcher<NaiveRyFm> searcher(fm, adna_params());
    std::string read = ref.substr(500, 30);
    read[3] = read[10] = read[20] = 'N';
    const std::vector<uint8_t> s = codes(read);
    for (int D : {2, 3}) {
        int n = 0;
        SearchControl ctl;
        SearchStats st;
        searcher.search(s.data(), 30, D, ctl, [&](const RyHit&) { ++n; }, &st);
        if (D == 2) {  // 3 Ns > max_diff: not searched
            CHECK_EQ(n, 0);
            CHECK(st.end == SearchEnd::TooManyN);
            CHECK_EQ(st.popped, uint64_t{0});
        } else {  // N is a mismatch against both symbols: the true locus is found
            CHECK(n > 0);
            CHECK(st.end == SearchEnd::Exhausted);
        }
    }
    // An N is an RY difference: more Ns than the RY budget is not searched either.
    for (const int k : {2, 3}) {
        int n = 0;
        SearchControl ctl;
        SearchStats st;
        searcher.search(s.data(), 30, 4, k, ctl, [&](const RyHit&) { ++n; }, &st);
        CHECK_EQ(st.end == SearchEnd::TooManyN, k == 2);
        CHECK_EQ(n > 0, k == 3);
    }
    SearchControl ctl;
    CHECK_THROWS_AS(searcher.search(s.data(), 30, 4, -1, ctl, [](const RyHit&) {}), std::invalid_argument);
}

TEST_CASE("align.search_window.exact_hit_and_counters") {
    std::mt19937_64 rng(43);
    const std::string ref = random_dna(rng, 2000);
    const NaiveRyFm fm(ref);
    RySearcher<NaiveRyFm> searcher(fm, adna_params());
    // A 40 bp substring: the first hit is exact, on the reverse-complement half (S = rc(read)).
    const std::string read = ref.substr(700, 40);
    const std::vector<uint8_t> s = codes(read);
    std::vector<RyHit> hits;
    SearchControl ctl;
    SearchStats st;
    searcher.search(s.data(), 40, 3, ctl, [&](const RyHit& h) { hits.push_back(h); }, &st);
    REQUIRE(!hits.empty());
    const RyHit& h = hits.front();
    CHECK_EQ(h.score, 0);
    CHECK_EQ(h.n_mm + h.n_gapo + h.n_gape, 0);
    bool found = false;
    for (uint64_t r = h.k; r <= h.l; ++r) found |= fm.sa(r) == 2 * ref.size() - 700 - 40;
    CHECK(found);
    CHECK_EQ(st.hits, static_cast<uint64_t>(hits.size()));
    CHECK(st.pushed >= st.popped);
}

TEST_CASE("align.search_window.edge_cases") {
    std::mt19937_64 rng(44);
    const NaiveRyFm fm(random_dna(rng, 500));
    RySearcher<NaiveRyFm> searcher(fm, SearchParams{});
    SearchControl ctl;
    SearchStats st;
    int n = 0;
    searcher.search(nullptr, 0, 2, ctl, [&](const RyHit&) { ++n; }, &st);
    CHECK_EQ(n, 0);
    const std::vector<uint8_t> s = codes(random_dna(rng, 20));
    CHECK_THROWS_AS(searcher.search(s.data(), 20, 255, ctl, [](const RyHit&) {}), std::invalid_argument);

    SearchParams bad;
    bad.s_mm = -1;
    CHECK_THROWS_AS(RySearcher<NaiveRyFm>(fm, bad), std::invalid_argument);
    bad = SearchParams{};
    bad.max_gapo = 256;
    CHECK_THROWS_AS(RySearcher<NaiveRyFm>(fm, bad), std::invalid_argument);
    bad.max_gapo = 200;  // the gap bases (n_ins, n_del) are 8-bit counters too
    bad.max_gape = 56;
    CHECK_THROWS_AS(RySearcher<NaiveRyFm>(fm, bad), std::invalid_argument);
    bad.max_gape = 55;
    CHECK_NOTHROW(RySearcher<NaiveRyFm>(fm, bad));
    bad = SearchParams{};
    bad.max_entries = -1;
    CHECK_THROWS_AS(RySearcher<NaiveRyFm>(fm, bad), std::invalid_argument);
}

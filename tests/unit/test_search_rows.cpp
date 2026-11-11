// The search's row mode (ry_search.hpp, docs/HIPLANE.md) against brute-force enumerations
// (search_oracle.hpp) on random references, in -N mode (no window), for switch thresholds
// T = 1 .. all rows, with damage-free transitions and with every transition counted:
//   completeness  every alignment within the budget under the DNA counting rules is found at
//                 its locus (text position, n_ins, n_del), with a score no higher than its
//                 DNA score (the row counters and the folded n_mm are lower bounds);
//   soundness     every delivered row is a locus that the search without row mode delivers,
//                 with at least its RY score: row mode only removes rows;
//   exactness     when every row of the index is tracked from the root (T >= n + 1), the
//                 delivered loci are exactly the DNA-admissible ones;
//   pruning       fewer rows are delivered, and row sets are used;
//   arena         every row set goes back to the arena by the end of an exhausted search,
//                 also with the window and push-time pruning (window_mode_frees_every_row_set).
#include "align/ry_search.hpp"

#include "naive_ry_fm.hpp"
#include "search_oracle.hpp"
#include "test.hpp"

#include <algorithm>
#include <cstdio>
#include <functional>
#include <memory>

using namespace brewery;
using namespace brewery_test;

namespace {

/// T = F . rc(F) as DNA codes, and F in bwa's .pac layout (for text mode).
struct DnaReference {
    std::vector<uint8_t> pac, t;

    explicit DnaReference(const std::string& f) : pac((f.size() + 3) / 4, 0), t(2 * f.size()) {
        for (size_t x = 0; x < f.size(); ++x) {
            const uint8_t c = dna::nt4(f[x]);
            pac[x >> 2] |= static_cast<uint8_t>(c << ((~x & 3) << 1));
            t[x] = c;
            t[2 * f.size() - 1 - x] = static_cast<uint8_t>(3 - c);
        }
    }
};

/// The DNA column rule of the budget: transversions and N always count; a transition counts
/// unless it is damage-compatible (text C/G) and damage is free.
bool counts(uint8_t t, uint8_t x, bool damage_free) {
    if (x > 3) return true;
    const unsigned d = static_cast<unsigned>(t ^ x);
    if (d == 0) return false;
    if (d & 1) return true;
    return !(damage_free && (t == 1 || t == 2));
}

/// Plants copies of an 80 bp segment that differ from it by transitions only, so that RY
/// intervals hold rows that row mode can filter; returns the segment's position.
size_t plant_transition_copies(std::mt19937_64& rng, std::string& f) {
    const size_t seg = 80, from = rng() % (f.size() - seg);
    const std::string orig = f.substr(from, seg);
    for (int copy = 0; copy < 3; ++copy) {
        std::string c = orig;
        for (int t = 0; t < 1 + copy; ++t) {
            char& x = c[rng() % seg];
            x = x == 'A' ? 'G' : x == 'G' ? 'A' : x == 'C' ? 'T' : 'C';
        }
        size_t to = rng() % (f.size() - seg);
        while (to + seg > from && to < from + seg) to = rng() % (f.size() - seg);
        f.replace(to, seg, c);
    }
    return from;
}

struct Tally {
    long reads = 0, dna_loci = 0, rows_plain = 0, rows_row = 0, row_pops = 0, filtered = 0, fallbacks = 0;
    long dead = 0, failures = 0, ry_budget = 0;
};

/// Every delivered (row, n_ins, n_del) as a locus with its lowest score; `rows` counts them.
LocusScores run(const NaiveRyFm& fm, RySearcher<NaiveRyFm>& searcher, const std::vector<uint8_t>& s, int D, int K,
                SearchStats& st, long& rows, const std::function<void(const std::string&)>& fail) {
    LocusScores found;
    SearchControl ctl;
    int prev = -1;
    const SearchParams& sp = searcher.params();
    searcher.search(
        s.data(), static_cast<int>(s.size()), D, K, ctl,
        [&](const RyHit& h) {
            if (h.score < prev) fail("hits out of score order");
            prev = h.score;
            if (h.score != h.n_mm * sp.s_mm + h.n_gapo * sp.s_gapo + h.n_gape * sp.s_gape) fail("score formula");
            if (h.n_mm + h.n_gapo + h.n_gape > D) fail("budget exceeded");
            std::vector<uint64_t> pos;
            if (h.located) {
                pos.push_back(h.pos);
            } else {
                uint64_t alive = 0;
                for (uint64_t r = h.k; r <= h.l; ++r) {
                    const uint64_t j = r - h.k;
                    if (h.row_mask && !(h.row_mask[j >> 6] >> (j & 63) & 1)) continue;
                    pos.push_back(fm.sa(r));
                    ++alive;
                }
                if (h.row_mask && (alive != h.n_alive || alive == 0)) fail("row mask and n_alive disagree");
                if (h.row_mask && h.l - h.k + 1 < 64 && (h.row_mask[0] >> (h.l - h.k + 1)) != 0)
                    fail("row mask has bits past the interval");
            }
            rows += static_cast<long>(pos.size());
            for (const uint64_t p : pos) {
                const Locus key{p, h.n_ins, h.n_del};
                const auto it = found.find(key);
                if (it == found.end() || h.score < it->second) found[key] = h.score;
            }
        },
        &st);
    if (st.end != SearchEnd::Exhausted && st.end != SearchEnd::TooManyN) fail("search did not run to exhaustion");
    if (st.row_sets_live != 0) fail("row sets left in the arena after an exhausted search");
    return found;
}

}  // namespace

TEST_CASE("align.search_rows.complete_sound_exact_vs_enumeration") {
    std::mt19937_64 rng(20261024);
    Tally tally;
    const int scale = test_scale();
    const uint64_t thresholds[] = {1, 2, 63, 64, 65, 1024, ~uint64_t{0}};
    for (int ref_i = 0; ref_i < 3 * scale && tally.failures < 20; ++ref_i) {
        std::string f = random_reference(rng, 600 + rng() % 1800);
        const size_t planted = plant_transition_copies(rng, f);
        const NaiveRyFm fm(f);
        REQUIRE(fm.has_hi_plane());
        const DnaReference dref(f);
        for (const bool damage_free : {true, false}) {
            SearchParams sp;
            sp.non_stop = true;
            sp.max_top2 = INT_MAX;
            sp.max_gapo = static_cast<int>(rng() % 3);
            sp.max_gape = static_cast<int>(rng() % 4);
            sp.indel_end_skip = 2 + static_cast<int>(rng() % 4);
            sp.log_gap = rng() % 5 == 0;
            sp.hi_damage_free = damage_free;
            RySearcher<NaiveRyFm> plain(fm, sp);
            std::vector<std::unique_ptr<RySearcher<NaiveRyFm>>> row_searchers;
            for (const uint64_t T : thresholds) {
                SearchParams rp = sp;
                rp.hi_rows = T;
                rp.hi_fold = rng() % 3 != 0;
                if (T == 65) rp.hi_arena_words = 200;  // a tiny arena: children fall back to no rows
                row_searchers.push_back(std::make_unique<RySearcher<NaiveRyFm>>(fm, rp));
            }
            // Text mode and row mode together (text mode takes the single rows).
            DnaText text;
            text.pac = dref.pac.data();
            text.l_pac = f.size();
            text.damage_free = damage_free;
            SearchParams tp = sp;
            tp.hi_rows = 1024;
            RySearcher<NaiveRyFm> text_rows(fm, tp, &text);

            for (int r = 0; r < 30; ++r) {
                const int len = 20 + static_cast<int>(rng() % 30);
                const ReadClass cls = kReadClasses[rng() % 6];
                std::string read = simulate_read(rng, f, len, cls);
                if (r % 3 == 0) read = f.substr(planted + rng() % (80 - static_cast<size_t>(len)), static_cast<size_t>(len));
                for (char& c : read) {  // damage and other transitions in read orientation
                    const uint64_t x = rng() % 100;
                    if (x < 6) c = c == 'C' ? 'T' : c == 'G' ? 'A' : c;
                    else if (x < 8) c = c == 'T' ? 'C' : c == 'A' ? 'G' : c;
                }
                const int D = 2 + static_cast<int>(rng() % 3);
                // An RY budget below D on a third of the reads: rows die by their counters against
                // D, entries by their RY differences against K.
                const int K = rng() % 3 ? D : static_cast<int>(rng() % static_cast<unsigned>(D));
                tally.ry_budget += K < D;
                const std::vector<uint8_t> s = search_string(read);
                const int n = static_cast<int>(s.size());
                const auto fail = [&](const std::string& what) {
                    if (++tally.failures <= 20)
                        std::fprintf(stderr, "    [damage_free=%d D=%d K=%d] %s: %s\n", damage_free, D, K,
                                     what.c_str(), read.c_str());
                };
                ++tally.reads;
                SearchStats pst;
                long plain_rows = 0;
                const LocusScores plain_hits = run(fm, plain, s, D, K, pst, plain_rows, fail);

                OracleParams op;
                op.max_diff = D;
                op.max_gapo = sp.max_gapo;
                op.max_gape = sp.max_gape;
                op.indel_end_skip = sp.indel_end_skip;
                op.log_gap = sp.log_gap;
                op.max_ry_diff = K < D ? K : -1;
                const LocusScores dna_set = admissible_loci_ry(
                    dref.t, s.data(), n, op, [&](uint8_t t, uint8_t x) { return counts(t, x, damage_free); },
                    [](uint8_t t, uint8_t x) { return ((t ^ x) & 1) != 0; }, [](uint8_t x) { return x > 3; });
                tally.dna_loci += static_cast<long>(dna_set.size());

                const auto check = [&](RySearcher<NaiveRyFm>& searcher, bool exact) {
                    SearchStats st;
                    long rows = 0;
                    const LocusScores hits = run(fm, searcher, s, D, K, st, rows, fail);
                    tally.rows_plain += plain_rows;
                    tally.rows_row += rows;
                    tally.row_pops += static_cast<long>(st.row_pops);
                    tally.filtered += static_cast<long>(st.rows_filtered);
                    tally.fallbacks += static_cast<long>(st.row_fallbacks);
                    tally.dead += static_cast<long>(st.row_dead);
                    if (rows > plain_rows) fail("row mode delivered more rows");
                    for (const auto& [locus, score] : dna_set) {
                        const auto it = hits.find(locus);
                        if (it == hits.end())
                            fail("DNA-admissible locus missed (pos " + std::to_string(locus.pos) + " ins " +
                                 std::to_string(locus.n_ins) + " del " + std::to_string(locus.n_del) + ", T " +
                                 std::to_string(searcher.params().hi_rows) + ")");
                        else if (it->second > score)
                            fail("score above the DNA score at pos " + std::to_string(locus.pos));
                    }
                    for (const auto& [locus, score] : hits) {
                        const auto it = plain_hits.find(locus);
                        if (it == plain_hits.end())
                            fail("row-mode hit not found without row mode (pos " + std::to_string(locus.pos) + ")");
                        else if (score < it->second)
                            fail("score below the RY score at pos " + std::to_string(locus.pos));
                        if (exact && dna_set.find(locus) == dna_set.end())
                            fail("all rows tracked, but the hit is not DNA-admissible (pos " +
                                 std::to_string(locus.pos) + ")");
                    }
                };
                for (const auto& rs : row_searchers) check(*rs, rs->params().hi_rows > fm.seq_len());
                check(text_rows, false);
            }
        }
    }
    std::fprintf(stderr, "    %ld reads, %ld DNA loci, rows %ld -> %ld, %ld row pops, %ld filtered, %ld dead, %ld fallbacks\n",
                 tally.reads, tally.dna_loci, tally.rows_plain, tally.rows_row, tally.row_pops, tally.filtered,
                 tally.dead, tally.fallbacks);
    CHECK_EQ(tally.failures, 0);
    CHECK(tally.reads >= 180);
    CHECK(tally.dna_loci > 200);
    CHECK(tally.rows_row < tally.rows_plain);
    CHECK(tally.row_pops > 0);
    CHECK(tally.filtered > 0);
    CHECK(tally.dead > 0);
    CHECK(tally.fallbacks > 0);
    CHECK(tally.ry_budget > 40);
}

TEST_CASE("align.search_rows.window_mode_frees_every_row_set") {
    // With the reporting window, push() discards children that their pop would discard at once,
    // among them children whose folded counter lifts their score above s* + s_mm: their row
    // sets must go back to the arena (otherwise it fills up and row mode falls back to plain
    // entries). The callback feeds s*, d* and the best count back as the engine does, with the
    // RY score standing in for the DNA score.
    std::mt19937_64 rng(20261028);
    long exhausted = 0, window_ends = 0, row_pops = 0, failures = 0;
    for (int ref_i = 0; ref_i < 3; ++ref_i) {
        std::string f = random_reference(rng, 800 + rng() % 1200);
        const size_t planted = plant_transition_copies(rng, f);
        const NaiveRyFm fm(f);
        for (const bool damage_free : {true, false}) {
            SearchParams sp;
            sp.max_gapo = 0;  // no gap-open entries wait above the window: more searches run dry
            sp.hi_rows = 1024;
            sp.hi_damage_free = damage_free;
            RySearcher<NaiveRyFm> searcher(fm, sp);
            for (int r = 0; r < 40; ++r) {
                const int len = 20 + static_cast<int>(rng() % 30);
                std::string read = f.substr(planted + rng() % (80 - static_cast<size_t>(len)), static_cast<size_t>(len));
                for (char& c : read)
                    if (rng() % 100 < 8) c = c == 'A' ? 'G' : c == 'G' ? 'A' : c == 'C' ? 'T' : 'C';
                const std::vector<uint8_t> s = search_string(read);
                SearchControl ctl;
                SearchStats st;
                searcher.search(
                    s.data(), static_cast<int>(s.size()), 4, ctl,
                    [&](const RyHit& h) {
                        const int d = h.n_mm + h.n_gapo + h.n_gape;
                        if (h.score < ctl.best_score) {
                            ctl.best_score = h.score;
                            ctl.dstar = d;
                            ctl.best_count = 0;
                        }
                        if (h.score == ctl.best_score) {
                            ctl.dstar = std::max(ctl.dstar, d);
                            ctl.best_count += static_cast<int64_t>(h.row_mask ? h.n_alive : h.l - h.k + 1);
                        }
                    },
                    &st);
                row_pops += static_cast<long>(st.row_pops);
                if (st.end == SearchEnd::Exhausted) {
                    ++exhausted;
                    if (st.row_sets_live != 0 && ++failures <= 5)
                        std::fprintf(stderr, "    [damage_free=%d] %llu row sets left after an exhausted search: %s\n",
                                     damage_free, static_cast<unsigned long long>(st.row_sets_live), read.c_str());
                } else {
                    window_ends += st.end == SearchEnd::ScoreWindow || st.end == SearchEnd::Top2b;
                }
            }
        }
    }
    std::fprintf(stderr, "    %ld exhausted searches, %ld ended by the window, %ld row pops\n", exhausted, window_ends,
                 row_pops);
    CHECK_EQ(failures, 0L);
    CHECK(exhausted > 40);  // 80 with these seeds
    CHECK(row_pops > 0);
}

TEST_CASE("align.search_rows.off_without_hi_plane") {
    // An FM without a hi-plane (an RY text) ignores hi_rows: the same hits as without it.
    std::mt19937_64 rng(3);
    std::vector<uint8_t> t(800);
    for (auto& x : t) x = static_cast<uint8_t>(rng() & 1);
    const NaiveRyFm fm = NaiveRyFm::from_ry_text(t);
    REQUIRE(!fm.has_hi_plane());
    SearchParams sp;
    sp.non_stop = true;
    SearchParams rp = sp;
    rp.hi_rows = 1000;
    RySearcher<NaiveRyFm> a(fm, sp), b(fm, rp);
    std::vector<uint8_t> s(30);
    for (auto& x : s) x = static_cast<uint8_t>(rng() & 3);
    SearchControl c1, c2;
    SearchStats s1, s2;
    std::vector<std::pair<uint64_t, uint64_t>> h1, h2;
    a.search(s.data(), 30, 3, c1, [&](const RyHit& h) { h1.emplace_back(h.k, h.l); }, &s1);
    b.search(s.data(), 30, 3, c2, [&](const RyHit& h) { h2.emplace_back(h.k, h.l); }, &s2);
    CHECK(h1 == h2);
    CHECK_EQ(s2.row_pops, uint64_t{0});
}

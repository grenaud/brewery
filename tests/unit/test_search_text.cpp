// The search's text mode (ry_search.hpp) against brute-force enumerations (search_oracle.hpp)
// on random references, in -N mode (no window), with damage-free transitions and with every
// transition counted (bwa_compat):
//   completeness  every alignment within the budget under the DNA counting rules is found,
//                 at its locus (text position, n_ins, n_del), with a score no higher than
//                 its DNA score (the counters are lower bounds);
//   soundness     every hit is an RY-admissible locus with at least the RY score, i.e. text
//                 mode only prunes; located hits carry the right text position;
//   pruning       damaged reads cost fewer expanded entries than without text mode.
#include "align/ry_search.hpp"

#include "naive_ry_fm.hpp"
#include "search_oracle.hpp"
#include "test.hpp"

#include <algorithm>
#include <climits>
#include <cstdio>
#include <tuple>
#include <vector>

using namespace brewery;
using namespace brewery_test;

namespace {

/// F in bwa's .pac layout and T = F . rc(F) as DNA codes.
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

/// Text-mode column rule: transversions and N always count; a transition counts unless it
/// is damage-compatible (text C/G) and damage is free.
bool counts(uint8_t t, uint8_t x, bool damage_free) {
    if (x > 3) return true;
    const unsigned d = static_cast<unsigned>(t ^ x);
    if (d == 0) return false;
    if (d & 1) return true;
    return !(damage_free && (t == 1 || t == 2));
}

struct Tally {
    long reads = 0, dna_loci = 0, located = 0, popped_text = 0, popped_ry = 0, failures = 0, ry_budget = 0;
};

void check_read(const NaiveRyFm& fm, const DnaReference& dref, RySearcher<NaiveRyFm>& text_search,
                RySearcher<NaiveRyFm>& ry_search, bool damage_free, int D, int K, const std::string& read, Tally& tally) {
    const std::vector<uint8_t> s = search_string(read);
    const std::vector<uint8_t> ry = ry_image(s);
    const int len = static_cast<int>(s.size());
    const SearchParams& sp = text_search.params();
    const auto fail = [&](const std::string& what) {
        if (++tally.failures <= 20)
            std::fprintf(stderr, "    [damage_free=%d D=%d K=%d] %s: %s\n", damage_free, D, K, what.c_str(), read.c_str());
    };

    const auto run = [&](RySearcher<NaiveRyFm>& searcher, SearchStats& st) {
        LocusScores found;
        SearchControl ctl;
        int prev = -1;
        searcher.search(
            s.data(), len, D, K, ctl,
            [&](const RyHit& h) {
                if (h.score < prev) fail("hits out of score order");
                prev = h.score;
                if (h.score != h.n_mm * sp.s_mm + h.n_gapo * sp.s_gapo + h.n_gape * sp.s_gape) fail("score formula");
                if (h.n_mm + h.n_gapo + h.n_gape > D) fail("budget exceeded");
                if (!h.located && h.n_mm + h.n_gapo + h.n_gape > K) fail("RY budget exceeded");
                std::vector<uint64_t> pos;
                if (h.located) {
                    pos.push_back(h.pos);
                    ++tally.located;
                } else {
                    for (uint64_t r = h.k; r <= h.l; ++r) pos.push_back(fm.sa(r));
                }
                for (const uint64_t p : pos) {
                    const Locus key{p, h.n_ins, h.n_del};
                    const auto it = found.find(key);
                    if (it == found.end() || h.score < it->second) found[key] = h.score;
                }
            },
            &st);
        if (st.end != SearchEnd::Exhausted && st.end != SearchEnd::TooManyN) fail("search did not run to exhaustion");
        return found;
    };
    SearchStats st_text, st_ry;
    const LocusScores text_hits = run(text_search, st_text);
    const LocusScores ry_hits = run(ry_search, st_ry);
    ++tally.reads;
    tally.popped_text += static_cast<long>(st_text.popped);
    tally.popped_ry += static_cast<long>(st_ry.popped);

    OracleParams op;
    op.max_diff = D;
    op.max_gapo = sp.max_gapo;
    op.max_gape = sp.max_gape;
    op.indel_end_skip = sp.indel_end_skip;
    op.log_gap = sp.log_gap;
    op.max_ry_diff = K < D ? K : -1;
    const LocusScores ry_set = admissible_loci(fm.text(), ry.data(), len, op);
    // DNA-counted differences within D and RY differences (transversions, Ns, gaps) within K.
    const LocusScores dna_set = admissible_loci_ry(
        dref.t, s.data(), len, op, [&](uint8_t t, uint8_t x) { return counts(t, x, damage_free); },
        [](uint8_t t, uint8_t x) { return ((t ^ x) & 1) != 0; }, [](uint8_t x) { return x > 3; });
    tally.dna_loci += static_cast<long>(dna_set.size());

    for (const auto& [locus, score] : dna_set) {
        const auto it = text_hits.find(locus);
        if (it == text_hits.end())
            fail("DNA-admissible locus missed (pos " + std::to_string(locus.pos) + " ins " +
                 std::to_string(locus.n_ins) + " del " + std::to_string(locus.n_del) + ")");
        else if (it->second > score)
            fail("score above the DNA score at pos " + std::to_string(locus.pos));
    }
    for (const auto& [locus, score] : text_hits) {
        const auto it = ry_set.find(locus);
        if (it == ry_set.end())
            fail("hit is not RY-admissible (pos " + std::to_string(locus.pos) + ")");
        else if (score < it->second)
            fail("score below the RY score at pos " + std::to_string(locus.pos));
        if (ry_hits.find(locus) == ry_hits.end()) fail("hit not found without text mode (pos " + std::to_string(locus.pos) + ")");
    }
}

}  // namespace

TEST_CASE("align.search_text.complete_and_sound_vs_enumeration") {
    std::mt19937_64 rng(20261023);
    Tally tally;
    const int scale = test_scale();
    for (int ref_i = 0; ref_i < 3 * scale && tally.failures < 20; ++ref_i) {
        const std::string f = random_reference(rng, 1500 + rng() % 2500);
        const NaiveRyFm fm(f);
        const DnaReference dref(f);
        for (const bool damage_free : {true, false}) {
            DnaText text;
            text.pac = dref.pac.data();
            text.l_pac = f.size();
            text.damage_free = damage_free;
            SearchParams sp;
            sp.non_stop = true;
            sp.max_top2 = INT_MAX;
            sp.max_gapo = 1 + static_cast<int>(rng() % 2);
            sp.max_gape = static_cast<int>(rng() % 4);
            sp.indel_end_skip = 2 + static_cast<int>(rng() % 4);
            sp.log_gap = rng() % 5 == 0;
            // The D array's DNA segments from single rows only, or from intervals of up to 32 rows.
            sp.bound_rows = rng() % 2 ? 1 : 32;
            RySearcher<NaiveRyFm> text_search(fm, sp, &text), ry_search(fm, sp);
            for (int r = 0; r < 40; ++r) {
                const int len = 20 + static_cast<int>(rng() % 30);
                const ReadClass cls = kReadClasses[rng() % 6];
                std::string read = simulate_read(rng, f, len, cls);
                // Extra damage (C->T, G->A in read orientation) on some reads.
                if (rng() % 3 == 0)
                    for (char& c : read)
                        if (rng() % 6 == 0) c = c == 'C' ? 'T' : c == 'G' ? 'A' : c;
                const int D = 2 + static_cast<int>(rng() % 3);
                // An RY budget below D on half of the reads (text mode counts transitions against D
                // only, RY differences against both).
                const int K = rng() % 2 ? D : static_cast<int>(rng() % static_cast<unsigned>(D));
                tally.ry_budget += K < D;
                check_read(fm, dref, text_search, ry_search, damage_free, D, K, read, tally);
            }
        }
    }
    CHECK_EQ(tally.failures, 0);
    CHECK(tally.reads >= 240);
    CHECK(tally.dna_loci > 300);
    CHECK(tally.located > 300);
    CHECK(tally.popped_text < tally.popped_ry);
    CHECK(tally.ry_budget > 80);
}

TEST_CASE("align.search_text.prunes_damaged_reads_in_compat") {
    // 60 bp reads with 8 transitions and D = 4: bwa_compat counts them all, so nothing is
    // admissible, and text mode must find that out quickly; the RY search alone explores its
    // whole 4-difference ball.
    std::mt19937_64 rng(5);
    const std::string f = random_reference(rng, 4000);
    const NaiveRyFm fm(f);
    const DnaReference dref(f);
    DnaText text;
    text.pac = dref.pac.data();
    text.l_pac = f.size();
    text.damage_free = false;
    SearchParams sp;
    sp.max_gapo = 2;
    RySearcher<NaiveRyFm> text_search(fm, sp, &text), ry_search(fm, sp);
    uint64_t popped_text = 0, popped_ry = 0;
    int hits_text = 0;
    for (int r = 0; r < 20; ++r) {
        Mutations mu;
        mu.transitions = 8;
        const std::string read = mutate(rng, f.substr(rng() % (f.size() - 60), 60), mu);
        const std::vector<uint8_t> s = search_string(read);
        SearchControl c1, c2;
        SearchStats s1, s2;
        text_search.search(s.data(), 60, 4, c1, [&](const RyHit& h) { hits_text += h.n_mm + h.n_gapo <= 4; }, &s1);
        ry_search.search(s.data(), 60, 4, c2, [](const RyHit&) {}, &s2);
        popped_text += s1.popped;
        popped_ry += s2.popped;
    }
    CHECK(popped_text * 20 < popped_ry);
}

TEST_CASE("align.search_text.multi_row_bound") {
    // Reads whose 3' half is foreign (like mates with adapter): the multi-row DNA bound breaks
    // the foreign half's segments earlier, so the search expands fewer entries, with the same hits.
    std::mt19937_64 rng(77);
    const std::string f = random_reference(rng, 6000);
    const NaiveRyFm fm(f);
    const DnaReference dref(f);
    for (const bool damage_free : {true, false}) {
        DnaText text;
        text.pac = dref.pac.data();
        text.l_pac = f.size();
        text.damage_free = damage_free;
        SearchParams sp;
        sp.max_gapo = 2;
        sp.non_stop = true;
        sp.max_top2 = INT_MAX;
        SearchParams sp_rows = sp;
        sp_rows.bound_rows = 64;
        RySearcher<NaiveRyFm> single(fm, sp, &text), rows(fm, sp_rows, &text);
        uint64_t popped_single = 0, popped_rows = 0;
        for (int r = 0; r < 30; ++r) {
            std::string read = f.substr(rng() % (f.size() - 40), 40);
            for (int j = 0; j < 30; ++j) read += "ACGT"[rng() % 4];
            const std::vector<uint8_t> s = search_string(read);
            std::vector<std::tuple<uint64_t, uint64_t, int, int, int>> hits_single, hits_rows;
            const auto collect = [](std::vector<std::tuple<uint64_t, uint64_t, int, int, int>>& v) {
                return [&v](const RyHit& h) {
                    v.emplace_back(h.located ? h.pos : h.k, h.located ? 0 : h.l, h.n_ins, h.n_del, h.score);
                };
            };
            SearchControl c1, c2;
            SearchStats s1, s2;
            single.search(s.data(), 70, 5, c1, collect(hits_single), &s1);
            rows.search(s.data(), 70, 5, c2, collect(hits_rows), &s2);
            std::sort(hits_single.begin(), hits_single.end());
            std::sort(hits_rows.begin(), hits_rows.end());
            CHECK(hits_single == hits_rows);
            CHECK(s2.popped <= s1.popped);
            popped_single += s1.popped;
            popped_rows += s2.popped;
        }
        CHECK(popped_rows * 2 < popped_single);
    }
}

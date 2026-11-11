// Completeness and soundness of the RY search against a brute-force enumeration of the
// admissible alignment set (search_oracle.hpp), on random references with planted
// transversions, transitions, indels and Ns.
//
// In GAPE mode with -N the search must report exactly the oracle's loci (text position,
// n_ins, n_del), each with the oracle's best RY score: the D-array and allow_M prunes are
// admissible and gap_shadow is not ported. With a seed the oracle is run twice, with the
// seed region starting at check position len - seed_len (strict) and len - seed_len + 1
// (loose, bwa's checked region); the search must lie between the two. Without GAPE (-e)
// the D-array prune is not admissible for gaps (spec §3.6.5), so only soundness and the
// completeness of ungapped loci are required.
#include "align/ry_search.hpp"

#include "naive_ry_fm.hpp"
#include "search_oracle.hpp"
#include "test.hpp"

#include <algorithm>
#include <cstdio>
#include <sstream>

using namespace brewery;
using namespace brewery_test;

namespace {

enum class Expect { Exact, Seeded, Sound };

struct Config {
    const char* name;
    SearchParams sp;
    float fnr = 0.01f;     ///< -n as a fraction; ignored if fixed_diff >= 0
    int fixed_diff = -1;
    Expect expect = Expect::Exact;
    int ry_diff = -1;      ///< the RY budget (search's ry_max_diff, capped at D); < 0: none
};

OracleParams oracle_params(const SearchParams& sp, int max_diff, int len) {
    OracleParams op;
    op.max_diff = max_diff;
    op.max_gapo = sp.max_gapo;
    op.max_gape = sp.max_gape;
    op.gape_mode = sp.gape_mode;
    op.indel_end_skip = sp.indel_end_skip;
    op.log_gap = sp.log_gap;
    op.seed_len = sp.seed_len < len ? sp.seed_len : 0;
    op.max_seed_diff = sp.max_seed_diff;
    return op;
}

std::string describe(const std::string& read, int D, const Locus& l) {
    std::ostringstream os;
    os << "read " << read << " (len " << read.size() << ", D " << D << ") locus pos=" << l.pos
       << " ins=" << l.n_ins << " del=" << l.n_del;
    return os.str();
}

struct Tally {
    long reads = 0, loci = 0, hits = 0, popped = 0, failures = 0;
};

// Runs one read through the search (-N, callback never touching ctl) and the oracle and
// records every disagreement.
void check_read(const NaiveRyFm& fm, RySearcher<NaiveRyFm>& searcher, const Config& cfg,
                const std::string& read, Tally& tally) {
    const std::vector<uint8_t> s = search_string(read);
    const std::vector<uint8_t> ry = ry_image(s);
    const int len = static_cast<int>(s.size());
    const int D = cfg.fixed_diff >= 0 ? cfg.fixed_diff : bwa_maxdiff(len, cfg.fnr);
    const int K = cfg.ry_diff >= 0 ? std::min(cfg.ry_diff, D) : D;
    const SearchParams& sp = searcher.params();

    std::vector<RyHit> hits;
    SearchControl ctl;
    SearchStats st;
    searcher.search(s.data(), len, D, K, ctl, [&](const RyHit& h) { hits.push_back(h); }, &st);
    ++tally.reads;
    tally.hits += static_cast<long>(hits.size());
    tally.popped += static_cast<long>(st.popped);

    const auto fail = [&](const std::string& what) {
        if (++tally.failures <= 20) std::fprintf(stderr, "    [%s] %s\n", cfg.name, what.c_str());
    };
    if (st.end != SearchEnd::Exhausted && st.end != SearchEnd::TooManyN)
        fail("search did not run to exhaustion for " + read);

    LocusScores found;
    int prev_score = -1;
    for (const RyHit& h : hits) {
        const int ge = h.n_gape, go = h.n_gapo;
        if (h.score != h.n_mm * sp.s_mm + go * sp.s_gapo + ge * sp.s_gape) fail("score formula: " + read);
        if (h.score < prev_score) fail("hits out of score order: " + read);
        prev_score = h.score;
        if (h.n_ins + h.n_del != go + ge) fail("gap counters inconsistent: " + read);
        if (go > sp.max_gapo || ge > sp.max_gape) fail("gap limits exceeded: " + read);
        if (h.n_mm + go + (sp.gape_mode ? ge : 0) > D) fail("budget exceeded: " + read);
        if (h.n_mm + go + (sp.gape_mode ? ge : 0) > K) fail("RY budget exceeded: " + read);
        if (h.k > h.l || h.l > fm.seq_len()) fail("bad interval: " + read);
        for (uint64_t r = h.k; r <= h.l; ++r) {
            const Locus key{fm.sa(r), h.n_ins, h.n_del};
            const auto it = found.find(key);
            if (it == found.end() || h.score < it->second) found[key] = h.score;
        }
    }

    OracleParams op = oracle_params(sp, D, len);
    op.max_ry_diff = cfg.ry_diff >= 0 ? K : -1;
    const LocusScores strict = admissible_loci(fm.text(), ry.data(), len, op);
    op.seed_shift = 1;
    const LocusScores loose = cfg.expect == Expect::Seeded ? admissible_loci(fm.text(), ry.data(), len, op) : strict;
    tally.loci += static_cast<long>(strict.size());

    // Soundness: every reported locus is admissible, with a score the oracle can reach.
    for (const auto& [locus, score] : found) {
        const auto it = loose.find(locus);
        if (it == loose.end())
            fail("not admissible: " + describe(read, D, locus));
        else if (score < it->second)
            fail("score below the oracle's best: " + describe(read, D, locus));
        else if (cfg.expect == Expect::Exact && score != it->second)
            fail("score " + std::to_string(score) + " != oracle " + std::to_string(it->second) + ": " +
                 describe(read, D, locus));
    }
    // Completeness.
    for (const auto& [locus, score] : strict) {
        if (cfg.expect == Expect::Sound && (locus.n_ins || locus.n_del)) continue;
        const auto it = found.find(locus);
        if (it == found.end())
            fail("missed: " + describe(read, D, locus));
        else if (it->second > score)
            fail("best alignment missed (score " + std::to_string(it->second) + " > " + std::to_string(score) +
                 "): " + describe(read, D, locus));
    }
}

// `reads_per_ref` is multiplied by test_scale() (BREWERY_TEST_SCALE).
void run_config(const Config& cfg, uint64_t seed, int n_refs, int reads_per_ref) {
    std::mt19937_64 rng(seed);
    Tally tally;
    reads_per_ref *= test_scale();
    for (int r = 0; r < n_refs; ++r) {
        const std::string ref = random_reference(rng, 1000 + rng() % 2001);
        const NaiveRyFm fm(ref);
        SearchParams sp = cfg.sp;
        sp.non_stop = true;
        RySearcher<NaiveRyFm> searcher(fm, sp);
        for (int q = 0; q < reads_per_ref; ++q) {
            const int len = 15 + static_cast<int>(rng() % 66);
            std::string read;
            const unsigned kind = rng() % 10;
            if (kind == 0) {
                read = random_dna(rng, len);
            } else {
                const size_t pos = rng() % (ref.size() - len);
                read = ref.substr(pos, len);
                if (rng() & 1) read = dna::reverse_complement_copy(read);
                Mutations mu;
                mu.transitions = static_cast<int>(rng() % 6);
                mu.transversions = static_cast<int>(rng() % 4);
                mu.indels = kind >= 6 ? 1 + static_cast<int>(rng() % 2) : 0;
                mu.ns = kind == 5 ? 1 + static_cast<int>(rng() % 2) : 0;
                read = mutate(rng, read, mu);
            }
            check_read(fm, searcher, cfg, read, tally);
        }
    }
    std::fprintf(stderr, "  %-28s reads %5ld  oracle loci %6ld  hits %6ld  popped %8ld  failures %ld\n",
                 cfg.name, tally.reads, tally.loci, tally.hits, tally.popped, tally.failures);
    CHECK_EQ(tally.failures, 0L);
}

SearchParams adna_params() {  // bwa aln -n 0.01 -o 2 -l 16500
    SearchParams sp;
    sp.max_gapo = 2;
    return sp;
}

}  // namespace

TEST_CASE("align.search_complete.adna_options") {
    Config cfg{"-n 0.01 -o 2", adna_params()};
    run_config(cfg, 1, 4, 50);
}

TEST_CASE("align.search_complete.bwa_defaults") {
    Config cfg{"-n 0.04 -o 1", SearchParams{}};
    cfg.fnr = 0.04f;
    run_config(cfg, 2, 4, 60);
}

TEST_CASE("align.search_complete.larger_budget") {
    Config cfg{"-n 6 -o 2", adna_params()};
    cfg.fixed_diff = 6;
    run_config(cfg, 3, 2, 25);
}

TEST_CASE("align.search_complete.end_skip_margins") {
    for (int iskip : {0, 1, 2, 3}) {
        SearchParams sp = adna_params();
        sp.indel_end_skip = iskip;
        Config cfg{"-i small", sp};
        cfg.fixed_diff = 3;
        run_config(cfg, 10 + static_cast<uint64_t>(iskip), 2, 30);
    }
}

TEST_CASE("align.search_complete.log_gap") {
    SearchParams sp = adna_params();
    sp.log_gap = true;
    Config cfg{"-L", sp};
    cfg.fixed_diff = 5;
    run_config(cfg, 4, 2, 40);
}

TEST_CASE("align.search_complete.short_gape") {
    SearchParams sp = adna_params();
    sp.max_gape = 1;
    Config cfg{"max_gape 1", sp};
    cfg.fixed_diff = 5;
    run_config(cfg, 5, 2, 40);
}

TEST_CASE("align.search_complete.seed") {
    for (int k : {0, 1, 2}) {
        SearchParams sp = adna_params();
        sp.seed_len = 20;
        sp.max_seed_diff = k;
        Config cfg{"-l 20 -k", sp};
        cfg.expect = Expect::Seeded;
        run_config(cfg, 20 + static_cast<uint64_t>(k), 3, 50);
    }
}

TEST_CASE("align.search_complete.no_gape_mode") {
    SearchParams sp = adna_params();
    sp.gape_mode = false;
    sp.max_gape = 3;
    Config cfg{"-e 3", sp};
    cfg.expect = Expect::Sound;
    run_config(cfg, 6, 2, 40);
}

TEST_CASE("align.search_complete.ry_budget") {
    // The RY budget k_RY below D: exactly the alignments with at most k_RY RY differences.
    for (const int k : {0, 1, 2}) {
        Config cfg{"ry budget", adna_params()};
        cfg.fixed_diff = 4;
        cfg.ry_diff = k;
        run_config(cfg, 5150 + static_cast<uint64_t>(k), 2, 120);
    }
    Config rate{"ry budget, -n 0.01", adna_params()};
    rate.ry_diff = 1;  // D = 2..4 by length
    run_config(rate, 5160, 2, 120);
}

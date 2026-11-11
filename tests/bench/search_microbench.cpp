// Micro-benchmark of RySearcher on the naive FM (not a test; CTest does not run it).
//
// Build after the normal build, from the source root (one line):
//   g++ -std=c++17 -O3 -DNDEBUG -Isrc -Itests/unit tests/bench/search_microbench.cpp
//       build/libbrewery_core.a -o build/search_microbench
// Usage: search_microbench [-N] [-r READS] [-s SEED] [-o MAX_GAPO] [-n FNR] [ref.fa]
//   -N     non-stop mode (the full RY budget, as bwa aln -N)
//   -r     reads per class and length bin (default 100)
// The reference defaults to rCRS (data/ref/rCRS/rCRS.fa under the current directory),
// else a synthetic 16.6 kb sequence. Read classes are those of search_oracle.hpp. Without
// -N the callback stands in for the verifier with DNA score = RY score (no damage
// discount), so the window closes as early as it can for bwa-identical scoring.
//
// The naive FM answers occ in O(1) from a flat array, so the numbers measure the search
// logic (queue, bounds, branching), not rank-query memory latency.
#include "align/ry_search.hpp"

#include "naive_ry_fm.hpp"
#include "search_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using namespace brewery;
using namespace brewery_test;

namespace {

struct Bin {
    int lo, hi;
};
constexpr Bin kBins[] = {{15, 29}, {30, 49}, {50, 69}, {70, 100}};

struct Row {
    long reads = 0, mapped = 0;
    uint64_t popped = 0, pushed = 0, hits = 0, max_queue = 0, sum_queue = 0, aborted = 0;
    double seconds = 0;
};

void print_row(const char* cls, const char* bin, const Row& r) {
    const double n = static_cast<double>(std::max(1L, r.reads));
    std::printf("%-14s %-7s %6ld %6.1f%% %11.0f %11.0f %8.1f %9.0f %9llu %9.1f %9.0f %4llu\n", cls, bin, r.reads,
                100.0 * static_cast<double>(r.mapped) / n, static_cast<double>(r.popped) / n,
                static_cast<double>(r.pushed) / n, static_cast<double>(r.hits) / n,
                static_cast<double>(r.sum_queue) / n, static_cast<unsigned long long>(r.max_queue),
                1e6 * r.seconds / n, r.seconds > 0 ? static_cast<double>(r.popped) / (1e3 * r.seconds) : 0.0,
                static_cast<unsigned long long>(r.aborted));
}

void add(Row& to, const Row& from) {
    to.reads += from.reads;
    to.mapped += from.mapped;
    to.popped += from.popped;
    to.pushed += from.pushed;
    to.hits += from.hits;
    to.sum_queue += from.sum_queue;
    to.max_queue = std::max(to.max_queue, from.max_queue);
    to.aborted += from.aborted;
    to.seconds += from.seconds;
}

}  // namespace

int main(int argc, char** argv) {
    bool non_stop = false;
    int reads_per_cell = 100, max_gapo = 2;
    uint64_t seed = 1;
    float fnr = 0.01f;
    std::string ref_path = "data/ref/rCRS/rCRS.fa";
    for (int i = 1; i < argc; ++i) {
        const auto value = [&]() -> const char* {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "missing value for %s\n", argv[i]);
                std::exit(2);
            }
            return argv[++i];
        };
        if (!std::strcmp(argv[i], "-N"))
            non_stop = true;
        else if (!std::strcmp(argv[i], "-r"))
            reads_per_cell = std::atoi(value());
        else if (!std::strcmp(argv[i], "-s"))
            seed = std::strtoull(value(), nullptr, 10);
        else if (!std::strcmp(argv[i], "-o"))
            max_gapo = std::atoi(value());
        else if (!std::strcmp(argv[i], "-n"))
            fnr = std::strtof(value(), nullptr);
        else if (argv[i][0] == '-') {
            std::fprintf(stderr, "usage: %s [-N] [-r READS] [-s SEED] [-o MAX_GAPO] [-n FNR] [ref.fa]\n", argv[0]);
            return 2;
        } else
            ref_path = argv[i];
    }

    std::mt19937_64 rng(seed);
    std::string ref = load_fasta_acgt(ref_path);
    if (ref.empty()) {
        std::fprintf(stderr, "%s not found: using a synthetic 16.6 kb reference\n", ref_path.c_str());
        ref = random_reference(rng, 16569);
        ref_path = "synthetic";
    }
    const auto t_index = std::chrono::steady_clock::now();
    const NaiveRyFm fm(ref);
    const double index_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_index).count();

    SearchParams sp;
    sp.max_gapo = max_gapo;
    sp.non_stop = non_stop;
    if (non_stop) sp.max_top2 = INT_MAX;
    RySearcher<NaiveRyFm> searcher(fm, sp);

    std::printf("# reference %s (%zu bp, naive FM built in %.2f s); -n %g -o %d -l 16500%s; %d reads per cell\n",
                ref_path.c_str(), ref.size(), index_s, static_cast<double>(fnr), max_gapo, non_stop ? " -N" : "",
                reads_per_cell);
    std::printf("%-14s %-7s %6s %7s %11s %11s %8s %9s %9s %9s %9s %4s\n", "class", "length", "reads", "mapped",
                "popped/rd", "pushed/rd", "hits/rd", "meanmaxq", "max_queue", "us/read", "nodes/ms", "abrt");
    Row total;
    for (const ReadClass cls : kReadClasses) {
        Row cls_total;
        for (const Bin& bin : kBins) {
            std::vector<std::vector<uint8_t>> reads;
            for (int i = 0; i < reads_per_cell; ++i) {
                const int len = bin.lo + static_cast<int>(rng() % static_cast<uint64_t>(bin.hi - bin.lo + 1));
                reads.push_back(search_string(simulate_read(rng, ref, len, cls)));
            }
            Row row;
            const auto t0 = std::chrono::steady_clock::now();
            for (const auto& s : reads) {
                const int len = static_cast<int>(s.size());
                const int D = bwa_maxdiff(len, fnr);
                SearchControl ctl;
                SearchStats st;
                bool mapped = false;
                searcher.search(
                    s.data(), len, D, ctl,
                    [&](const RyHit& h) {
                        mapped = true;
                        const int d = h.n_mm + h.n_gapo + h.n_gape;
                        if (h.score < ctl.best_score) {
                            ctl.best_score = h.score;
                            ctl.dstar = d;
                            ctl.best_count = 0;
                        }
                        if (h.score == ctl.best_score) {
                            ctl.dstar = std::max(ctl.dstar, d);
                            ctl.best_count += static_cast<int64_t>(h.l - h.k + 1);
                        }
                    },
                    &st);
                ++row.reads;
                row.mapped += mapped;
                row.popped += st.popped;
                row.pushed += st.pushed;
                row.hits += st.hits;
                row.sum_queue += st.max_queue;
                row.max_queue = std::max(row.max_queue, st.max_queue);
                row.aborted += st.aborted;
            }
            row.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            char label[32];
            std::snprintf(label, sizeof label, "%d-%d", bin.lo, bin.hi);
            print_row(read_class_name(cls), label, row);
            add(cls_total, row);
        }
        print_row(read_class_name(cls), "all", cls_total);
        add(total, cls_total);
    }
    print_row("all", "all", total);
    return 0;
}

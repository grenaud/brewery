// Hit-for-hit comparison of RySearcher with bwa 0.7.17 itself, on an RY-encoded genome.
//
// Writing a reference with R -> 'A' and Y -> 'T' makes `bwa index` build exactly the RY
// index: bwa's complement maps A <-> T, so its text is RY(F).RYrc(RY(F)), and A < T keeps
// the RY suffix order, so bwa's rows are our rows. `bwa aln` on reads encoded the same way
// then runs bwt_match_gap over the binary alphabet (the C and G children are always
// empty, and the push order A..T is our R, Y order), so its .sai hits must be reproduced
// by RySearcher on the NaiveRyFm of the same text, field for field and in the same order,
// apart from these documented differences:
//   dedup   bwa drops a gapped hit whose (k, l) equals ANY earlier hit's; we only drop
//           repeats of (k, l, n_ins, n_del) among gapped hits;
//   window  iterative mode: bwa narrows the budget to d*+1 as soon as the first hit is
//           found, we only once the popped score exceeds s*, so we also report best-score
//           hits with more than d*+1 differences;
//   top2b   bwa's best_cnt also counts the gapped duplicates it drops (bwtgap.c:174-180),
//           so a single best locus re-found in a tandem repeat can trigger top2b and
//           suppress every suboptimal hit; we count distinct hits;
//   shadow  gap_shadow is not ported: bwa drops alignments that we keep, and sometimes
//           whole loci (seen with -i 2 -L and with -e). Having lost a gapped hit, bwa
//           can report a later twin with the same (k, l, n_ins, n_del) that we drop.
// Removing entries never reorders the remaining ones in a bucket queue with LIFO buckets,
// so bwa's hit list must be a subsequence of ours, and every extra hit must belong to one
// of the classes above.
//
// With BREWERY_BWA_NOSHADOW=<bwa binary built without the gap_shadow call> the shadow class
// must be empty, i.e. the search is bwa's exactly up to the first three differences.
// Build one with:
//   cp -r third_party/bwa /tmp/bwa_ns && sed -i 's|^\s*gap_shadow(l - k + 1.*|;|' /tmp/bwa_ns/bwtgap.c &&
//   make -C /tmp/bwa_ns
// Otherwise `bwa` (BREWERY_BWA or PATH) is used, and the test is skipped without it. The
// references are rCRS (when the development data is present) and a synthetic one with
// repeats.
#include "align/ry_search.hpp"

#include "naive_ry_fm.hpp"
#include "search_oracle.hpp"
#include "test.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <sstream>

using namespace brewery;
using namespace brewery_test;

namespace {

struct BwaHit {
    uint64_t k = 0, l = 0;
    int n_mm = 0, n_gapo = 0, n_gape = 0, score = 0, n_ins = 0, n_del = 0;
};

bool same_hit(const BwaHit& b, const RyHit& h) {
    return b.k == h.k && b.l == h.l && b.n_mm == h.n_mm && b.n_gapo == h.n_gapo && b.n_gape == h.n_gape &&
           b.score * 10 == h.score && b.n_ins == h.n_ins && b.n_del == h.n_del;
}

std::string show_hit(uint64_t k, uint64_t l, int mm, int go, int ge, int ins, int del, int score) {
    std::ostringstream os;
    os << "[" << k << "," << l << "] mm=" << mm << " go=" << go << " ge=" << ge << " ins=" << ins
       << " del=" << del << " score=" << score;
    return os.str();
}
std::string show_hit(const RyHit& h) {
    return show_hit(h.k, h.l, h.n_mm, h.n_gapo, h.n_gape, h.n_ins, h.n_del, h.score);
}
std::string show_hit(const BwaHit& b) {
    return show_hit(b.k, b.l, b.n_mm, b.n_gapo, b.n_gape, b.n_ins, b.n_del, b.score * 10);
}

std::string env(const char* name) {
    const char* v = std::getenv(name);
    return v ? v : "";
}

std::string find_in_path(const char* program) {
    std::FILE* p = popen((std::string("command -v ") + program + " 2>/dev/null").c_str(), "r");
    if (!p) return {};
    char buf[4096] = {0};
    const bool got = std::fgets(buf, sizeof buf, p) != nullptr;
    pclose(p);
    if (!got) return {};
    std::string path(buf);
    while (!path.empty() && std::isspace(static_cast<unsigned char>(path.back()))) path.pop_back();
    return path;
}

void run_or_throw(const std::string& cmd) {
    if (std::system(cmd.c_str()) != 0) throw std::runtime_error("command failed: " + cmd);
}

/// .sai layout (spec §3.9): "SAI\1", gap_opt_t (64 bytes), then per read int32 n_aln and
/// n_aln bwt_aln1_t {uint64 n_mm:8 n_gapo:8 n_gape:8 score:20 n_ins:10 n_del:10; k; l}.
std::vector<std::vector<BwaHit>> read_sai(const std::string& path, size_t n_reads) {
    const std::string data = read_file(path);
    size_t off = 4 + 64;
    if (data.size() < off || std::memcmp(data.data(), "SAI\1", 4) != 0)
        throw std::runtime_error("not a .sai file: " + path);
    const auto take = [&](void* dst, size_t n) {
        if (off + n > data.size()) throw std::runtime_error("truncated .sai: " + path);
        std::memcpy(dst, data.data() + off, n);
        off += n;
    };
    std::vector<std::vector<BwaHit>> out(n_reads);
    for (auto& hits : out) {
        int32_t n_aln = 0;
        take(&n_aln, 4);
        hits.resize(static_cast<size_t>(n_aln));
        for (BwaHit& h : hits) {
            uint64_t bits = 0;
            take(&bits, 8);
            take(&h.k, 8);
            take(&h.l, 8);
            h.n_mm = static_cast<int>(bits & 0xff);
            h.n_gapo = static_cast<int>(bits >> 8 & 0xff);
            h.n_gape = static_cast<int>(bits >> 16 & 0xff);
            h.score = static_cast<int>(bits >> 24 & 0xfffff);
            h.n_ins = static_cast<int>(bits >> 44 & 0x3ff);
            h.n_del = static_cast<int>(bits >> 54 & 0x3ff);
        }
    }
    if (off != data.size()) throw std::runtime_error("trailing data in .sai: " + path);
    return out;
}

/// One bwa aln option set and the SearchParams that mirror it.
struct Scenario {
    const char* name;
    const char* bwa_opts;
    SearchParams sp;
    float fnr = 0.01f;    ///< -n with a dot
    int fixed_diff = -1;  ///< -n without a dot
    bool iterative = false;
};

struct Tally {
    long reads = 0, bwa_hits = 0, our_hits = 0, popped = 0;
    long dedup = 0, window = 0, top2b = 0, shadow = 0, shadow_new_rows = 0, failures = 0;
};

struct ReadResult {
    std::vector<RyHit> hits;  ///< in delivery order
    SearchStats stats;
    int max_diff = 0;
};

// Classifies our extra hits for one read and checks that bwa's hits are a subsequence.
void compare_read(const Scenario& sc, bool exact, const std::string& read, const std::vector<BwaHit>& bwa,
                  const ReadResult& res, Tally& t) {
    const long failures_before = t.failures;
    const auto fail = [&](const std::string& what) {
        if (++t.failures <= 10) std::fprintf(stderr, "    [%s] %s: %s\n", sc.name, read.c_str(), what.c_str());
    };
    const auto diffs = [&](const RyHit& h) { return h.n_mm + h.n_gapo + (sc.sp.gape_mode ? h.n_gape : 0); };
    const std::vector<RyHit>& hits = res.hits;
    const int best = hits.empty() ? 0 : hits.front().score;
    const int dwin = hits.empty() ? res.max_diff : std::min(res.max_diff, diffs(hits.front()) + 1);
    const bool bwa_has_suboptimal = !bwa.empty() && bwa.back().score * 10 > best;

    // Stock bwa only: after gap_shadow dropped a gapped hit, bwa can report a later
    // alignment with the same (k, l, n_ins, n_del), which we drop as a duplicate of the
    // first. Such bwa hits are skipped.
    std::vector<const RyHit*> seen;
    const auto dropped_twin = [&](const BwaHit& b) {
        if (exact || b.n_gapo == 0) return false;
        for (const RyHit* x : seen)
            if (x->k == b.k && x->l == b.l && x->n_ins == b.n_ins && x->n_del == b.n_del) return true;
        return false;
    };
    size_t p = 0;
    for (const RyHit& h : hits) {
        while (p < bwa.size() && !same_hit(bwa[p], h) && dropped_twin(bwa[p])) ++p, ++t.shadow;
        seen.push_back(&h);
        if (p < bwa.size() && same_hit(bwa[p], h)) {
            ++p;
            continue;
        }
        bool dup = false, covered = false;
        for (size_t j = 0; j < p; ++j) {
            dup |= bwa[j].k == h.k && bwa[j].l == h.l;
            covered |= bwa[j].k <= h.k && h.l <= bwa[j].l;
        }
        if (h.n_gapo > 0 && dup) {
            ++t.dedup;
        } else if (sc.iterative && h.score == best && diffs(h) > dwin) {
            ++t.window;
        } else if (sc.iterative && h.score > best && !bwa_has_suboptimal && res.stats.duplicates > 0) {
            ++t.top2b;
        } else {
            ++t.shadow;
            if (!covered) ++t.shadow_new_rows;
            if (exact) fail("extra hit that bwa without gap_shadow does not report: " + show_hit(h));
        }
    }
    while (p < bwa.size() && dropped_twin(bwa[p])) ++p, ++t.shadow;
    if (p != bwa.size()) fail("bwa hit #" + std::to_string(p) + " not reproduced in order: " + show_hit(bwa[p]));
    if (t.failures > failures_before && !env("BREWERY_SEARCH_DEBUG").empty()) {
        std::fprintf(stderr, "      max_diff %d; bwa:\n", res.max_diff);
        for (const BwaHit& b : bwa) std::fprintf(stderr, "        %s\n", show_hit(b).c_str());
        std::fprintf(stderr, "      ours:\n");
        for (const RyHit& h : hits) std::fprintf(stderr, "        %s\n", show_hit(h).c_str());
    }
}

void run_scenario(const std::string& bwa, bool exact, const std::string& prefix, const NaiveRyFm& fm,
                  const Scenario& sc, const std::vector<std::string>& reads, const std::string& fastq) {
    const std::string sai = prefix + "." + sc.name + ".sai";
    run_or_throw(bwa + " aln -t 1 " + sc.bwa_opts + " " + prefix + " " + fastq + " > " + sai + " 2> " + sai + ".log");
    const auto bwa_hits = read_sai(sai, reads.size());

    RySearcher<NaiveRyFm> searcher(fm, sc.sp);
    Tally t;
    for (size_t r = 0; r < reads.size(); ++r) {
        const std::vector<uint8_t> s = search_string(reads[r]);
        const int len = static_cast<int>(s.size());
        ReadResult res;
        res.max_diff = sc.fixed_diff >= 0 ? sc.fixed_diff : bwa_maxdiff(len, sc.fnr);
        const int D = res.max_diff;

        // The callback is the verifier of a world where the DNA score is the RY score:
        // s* = the first hit's score, d* = its differences (bwa's choice), and best_count
        // counts the rows of the best-score hits that bwa keeps.
        SearchControl ctl;
        searcher.search(
            s.data(), len, D, ctl,
            [&](const RyHit& h) {
                res.hits.push_back(h);
                const int d = h.n_mm + h.n_gapo + (sc.sp.gape_mode ? h.n_gape : 0);
                if (ctl.best_score == INT_MAX) {
                    ctl.best_score = h.score;
                    ctl.dstar = d;
                }
                if (h.score == ctl.best_score && d <= std::min(D, ctl.dstar + 1))
                    ctl.best_count += static_cast<int64_t>(h.l - h.k + 1);
            },
            &res.stats);
        ++t.reads;
        t.bwa_hits += static_cast<long>(bwa_hits[r].size());
        t.our_hits += static_cast<long>(res.hits.size());
        t.popped += static_cast<long>(res.stats.popped);
        compare_read(sc, exact, reads[r], bwa_hits[r], res, t);
    }
    std::fprintf(stderr,
                 "  %-8s bwa hits %6ld  ours %6ld  extra: dedup %5ld window %ld top2b %ld shadow %4ld "
                 "(new rows %4ld)  popped %9ld  failures %ld\n",
                 sc.name, t.bwa_hits, t.our_hits, t.dedup, t.window, t.top2b, t.shadow, t.shadow_new_rows,
                 t.popped, t.failures);
    CHECK_EQ(t.failures, 0L);
}

std::vector<Scenario> scenarios() {
    std::vector<Scenario> v;
    SearchParams adna;  // bwa aln -n 0.01 -o 2 -l 16500
    adna.max_gapo = 2;
    SearchParams dflt;  // bwa's defaults: -o 1 -l 32 -k 2
    dflt.seed_len = 32;

    Scenario a{"adna_N", "-N -n 0.01 -o 2 -l 16500 -m 100000000", adna};
    a.sp.non_stop = true;
    a.sp.max_top2 = INT_MAX;
    a.sp.max_entries = 100000000;
    v.push_back(a);

    Scenario b{"adna", "-n 0.01 -o 2 -l 16500", adna};
    b.iterative = true;
    v.push_back(b);

    Scenario c{"default", "-n 0.04", dflt};
    c.fnr = 0.04f;
    c.iterative = true;
    v.push_back(c);

    Scenario d{"seed_N", "-N -n 0.02 -l 20 -k 1", dflt};  // short seed, one seed difference
    d.sp.non_stop = true;
    d.sp.max_top2 = INT_MAX;
    d.sp.seed_len = 20;
    d.sp.max_seed_diff = 1;
    d.fnr = 0.02f;
    v.push_back(d);

    Scenario e{"e3_d2_N", "-N -n 3 -e 3 -d 2", dflt};  // non-GAPE mode with -d
    e.sp.non_stop = true;
    e.sp.max_top2 = INT_MAX;
    e.sp.gape_mode = false;
    e.sp.max_gape = 3;
    e.sp.max_del_occ = 2;
    e.fixed_diff = 3;
    v.push_back(e);

    Scenario f{"L_i2_N", "-N -n 4 -o 2 -L -i 2", dflt};  // -L and a small -i
    f.sp.non_stop = true;
    f.sp.max_top2 = INT_MAX;
    f.sp.max_gapo = 2;
    f.sp.log_gap = true;
    f.sp.indel_end_skip = 2;
    f.fixed_diff = 4;
    v.push_back(f);

    Scenario g{"R2", "-n 0.01 -o 2 -l 16500 -R 2", adna};  // top2b
    g.sp.max_top2 = 2;
    g.iterative = true;
    v.push_back(g);
    return v;
}

void run_reference(const std::string& bwa, bool exact, const std::string& ref_name, const std::string& ref,
                   uint64_t seed, int n_reads) {
    TempDir tmp;
    // BREWERY_SEARCH_KEEP=<dir>: write the index, reads and .sai files there for debugging.
    const std::string keep = env("BREWERY_SEARCH_KEEP");
    const std::string dir = keep.empty() ? tmp.path().string() : keep;
    const std::string prefix = dir + "/" + ref_name + ".fa";
    {
        std::string fa = ">" + ref_name + "\n";
        const std::string at = ry_as_at(ref);
        for (size_t i = 0; i < at.size(); i += 60) fa += at.substr(i, 60) + "\n";
        write_file(prefix, fa);
    }
    run_or_throw(bwa + " index -a is " + prefix + " > " + prefix + ".index.log 2>&1");

    std::mt19937_64 rng(seed);
    std::vector<std::string> reads;
    std::string fastq;
    for (int i = 0; i < n_reads; ++i) {
        const ReadClass cls = kReadClasses[static_cast<size_t>(i) % std::size(kReadClasses)];
        const int len = 15 + static_cast<int>(rng() % 66);
        reads.push_back(simulate_read(rng, ref, len, cls));
        const std::string at = ry_as_at(reads.back());
        fastq += "@r" + std::to_string(i) + "\n" + at + "\n+\n" + std::string(at.size(), 'I') + "\n";
    }
    const std::string fq = dir + "/" + ref_name + ".reads.fq";
    write_file(fq, fastq);

    const NaiveRyFm fm(ref);
    std::fprintf(stderr, "  %s (%zu bp), %d reads, %s\n", ref_name.c_str(), ref.size(), n_reads,
                 exact ? "bwa without gap_shadow" : "stock bwa");
    for (const Scenario& sc : scenarios()) run_scenario(bwa, exact, prefix, fm, sc, reads, fq);
}

}  // namespace

TEST_CASE("align.search_bwa.ry_encoded_genome") {
    std::string bwa = env("BREWERY_BWA_NOSHADOW");
    const bool exact = !bwa.empty();
    if (!exact) bwa = env("BREWERY_BWA");
    if (bwa.empty()) bwa = find_in_path("bwa");
    if (bwa.empty()) {
        std::fprintf(stderr, "  SKIPPED: bwa not found (set BREWERY_BWA or BREWERY_BWA_NOSHADOW)\n");
        return;
    }
    const std::string rcrs = load_rcrs(data_dir());
    if (!rcrs.empty())
        run_reference(bwa, exact, "rCRS", rcrs, 7, 150 * test_scale());
    else
        std::fprintf(stderr, "  rCRS not found under data/: synthetic reference only\n");

    // Synthetic: a paralog, a tandem repeat and four exact copies of a 150 bp segment, so
    // that some reads have more best hits than -R 2.
    std::mt19937_64 rng(8);
    std::string ref = random_reference(rng, 6000);
    const std::string segment = ref.substr(1000, 150);
    for (size_t c = 0; c < 3; ++c) ref.replace(2000 + 1200 * c, segment.size(), segment);
    run_reference(bwa, exact, "synthetic", ref, 9, 150 * test_scale());
}

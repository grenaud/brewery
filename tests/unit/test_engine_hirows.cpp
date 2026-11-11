// Row mode in the engine (--hi-rows, docs/HIPLANE.md): it only removes candidate rows and
// search entries that cannot be accepted, so the engine's output must be identical with it on
// and off, for every switch threshold, both scorings, text mode on and off and -o 0/1/2, on
// random multi-contig references with N runs and repeats whose copies differ by transitions
// (which RY merges); also with seeding (-l 32), where text mode must not change results either,
// and in non-GAPE mode (-e), where row mode is off. A .ryhi of another .pac is rejected.
#include "search_oracle.hpp"
#include "test.hpp"

#include "align/engine.hpp"
#include "cli/aln_cli.hpp"
#include "index/ry_index.hpp"
#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <htslib/sam.h>

#include <climits>
#include <random>
#include <string>
#include <vector>

using namespace brewery;
using brewery_test::TempDir;

namespace {

using brewery_test::random_dna;

char transition(char c) { return c == 'A' ? 'G' : c == 'G' ? 'A' : c == 'C' ? 'T' : 'C'; }

/// Three contigs: random sequence with copies of segments that differ by a few transitions
/// (some damage-like, some not), a diverged tandem array, short N runs, and a contig that is a
/// copy of part of the first with transitions only.
struct RandomReference {
    TempDir dir;
    std::string prefix;
    std::vector<std::string> contigs;

    explicit RandomReference(uint64_t seed) {
        std::mt19937_64 rng(seed);
        std::string a = random_dna(rng, 2500), b = random_dna(rng, 1200);
        for (int k = 0; k < 6; ++k) {
            const size_t len = 40 + rng() % 80, from = rng() % (a.size() - len), to = rng() % (a.size() - len);
            std::string seg = a.substr(from, len);
            for (size_t t = 0, n = rng() % 4; t < n; ++t) {
                char& c = seg[rng() % len];
                c = transition(c);
            }
            a.replace(to, len, seg);
        }
        const std::string unit = random_dna(rng, 30);
        std::string tandem;
        for (int k = 0; k < 20; ++k) {
            std::string u = unit;
            if (k % 3) u[rng() % u.size()] = transition(u[rng() % u.size()]);
            tandem += u;
        }
        b.replace(200, tandem.size(), tandem);
        for (int k = 0; k < 3; ++k) {  // the draws are sequenced: the same reference with every compiler
            const size_t at = 50 + rng() % (b.size() - 100), len = 1 + rng() % 8, n = 1 + rng() % 8;
            b.replace(at, len, std::string(n, 'N'));
        }
        std::string c = a.substr(800, 600);
        for (char& x : c)
            if (rng() % 30 == 0) x = transition(x);
        contigs = {a, b, c};
        const std::string fasta = dir.file("ref.fa");
        brewery_test::write_file(fasta, ">a\n" + a + "\n>b\n" + b + "\n>c\n" + c + "\n");
        prefix = dir.file("ref");
        const LogLevel saved = log_level();
        set_log_level(LogLevel::Warning);
        build_index(fasta, prefix, IndexBuildOptions{});
        set_log_level(saved);
    }
};

/// Reads that the seed tests: 60-mers with two non-damage transitions (ref A->G, T->C) at read
/// positions 16-25 and a transversion at 29, i.e. three differences in a 32-base seed of which
/// only the transversion is an RY difference (the seed applies to RY differences).
void add_seed_reads(std::mt19937_64& rng, const RandomReference& ref, int n, std::vector<Read>& reads) {
    const std::string& a = ref.contigs[0];
    for (int added = 0; added < n;) {
        std::string s = a.substr(rng() % (a.size() - 60), 60);
        int planted = 0;
        for (int j = 16; j < 26 && planted < 2; ++j) {
            if (rng() % 3) continue;
            char& c = s[static_cast<size_t>(j)];
            if (c == 'A' || c == 'T') {
                c = c == 'A' ? 'G' : 'C';
                ++planted;
            }
        }
        if (planted < 2) continue;
        s[29] = s[29] == 'A' || s[29] == 'G' ? "CT"[rng() & 1] : "AG"[rng() & 1];
        Read r;
        r.name = "s" + std::to_string(added++);
        r.seq = s;
        r.kind = ReadKind::Merged;
        reads.push_back(std::move(r));
    }
}

/// Reads with planted transversions, damage and non-damage transitions, indels and Ns, on
/// both strands, plus unrelated sequence.
std::vector<Read> simulate(std::mt19937_64& rng, const RandomReference& ref, int n) {
    std::vector<Read> reads;
    for (int i = 0; i < n; ++i) {
        const std::string& contig = ref.contigs[rng() % ref.contigs.size()];
        const size_t len = 25 + rng() % 85;
        std::string s = i % 8 == 7 || len + 2 > contig.size() ? random_dna(rng, len) : contig.substr(rng() % (contig.size() - len), len);
        for (char& c : s) {
            const uint64_t x = rng() % 1000;
            if (x < 90) c = c == 'C' ? 'T' : c == 'G' ? 'A' : c;      // damage
            else if (x < 110) c = c == 'T' ? 'C' : c == 'A' ? 'G' : c;  // other transitions
            else if (x < 122) c = "ACGT"[rng() & 3];                    // any substitution
            else if (x < 126) c = 'N';
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T') c = "ACGTN"[rng() % 5];  // reference Ns
        }
        if (i % 5 == 0 && s.size() > 40) {
            const bool del = rng() & 1;
            const size_t at = 12 + rng() % (s.size() - 24), n_gap = del ? 1 + rng() % 3 : 1 + rng() % 2;
            if (del)
                s.erase(at, n_gap);
            else
                s.insert(at, random_dna(rng, n_gap));
        }
        if (rng() & 1) s = dna::reverse_complement_copy(s);
        Read r;
        r.name = "r" + std::to_string(i);
        r.seq = s;
        r.kind = ReadKind::Merged;
        reads.push_back(std::move(r));
    }
    return reads;
}

std::string cigar_string(const std::vector<uint32_t>& cigar) {
    std::string s;
    for (const uint32_t c : cigar) s += std::to_string(bam_cigar_oplen(c)) + bam_cigar_opchr(c);
    return s;
}

/// Every field of a result, for comparison and messages.
std::string describe(const AlnResult& a) {
    if (!a.mapped) return "unmapped";
    return brewery::strprintf("%d:%lld%c %s q%d X0=%d X1=%d%s XM=%d XO=%d XG=%d NM=%d MD=%s YD=%d XN=%d XT=%c XA=%s",
                              a.tid, static_cast<long long>(a.pos), a.reverse ? '-' : '+', cigar_string(a.cigar).c_str(),
                              int{a.mapq}, a.x0, a.x1, a.write_x1 ? "" : "(no X1)", a.xm, a.xo, a.xg, a.nm, a.md.c_str(),
                              a.n_damage, a.xn, a.xt, a.xa.c_str());
}

AlnOptions adna_options(int gap_opens, bool compat) {
    AlnOptions o;
    o.fnr = 0.01;
    o.max_diff = -1;
    o.max_gapo = gap_opens;
    o.seed_len = 16500;
    o.bwa_compat = compat;
    // Row mode changes the order in which candidates are verified; with the early stop the
    // counts of a stopped read (X0/X1) depend on that order, so compare full counts.
    o.early_stop = false;
    return o;
}

}  // namespace

TEST_CASE("align.engine_hirows.identical_output_for_every_threshold") {
    const int scale = brewery_test::test_scale();
    const int thresholds[] = {1, 2, 63, 64, 65, 1024, INT_MAX};
    int failures = 0, compared = 0, mapped = 0;
    uint64_t pops = 0, dead = 0, filtered = 0, verified_on = 0, verified_off = 0;
    for (int ref_i = 0; ref_i < 2; ++ref_i) {
        const RandomReference ref(1000 + static_cast<uint64_t>(ref_i));
        std::mt19937_64 rng(77 + static_cast<uint64_t>(ref_i));
        const std::vector<Read> reads = simulate(rng, ref, 60 * scale);
        for (int config = 0; config < 4; ++config) {
            // The test index has SA interval 1 (auto), so text mode Auto is on in both scorings;
            // Off covers row mode without it (the default scoring on a sparse SA).
            const bool compat = config & 1;
            const TextMode text_mode = config < 2 ? TextMode::Auto : TextMode::Off;
            for (int gap_opens = 0; gap_opens <= 2; ++gap_opens) {
                AlnOptions off = adna_options(gap_opens, compat);
                off.text_mode = text_mode;
                Engine plain(ref.prefix, off);
                std::vector<AlnResult> expect;
                for (const Read& r : reads) expect.push_back(plain.align_read(r));
                for (const AlnResult& a : expect) mapped += a.mapped;
                for (const int T : thresholds) {
                    AlnOptions on = off;
                    on.hi_rows = T;
                    Engine rows(ref.prefix, on);
                    for (size_t i = 0; i < reads.size(); ++i) {
                        const std::string a = describe(expect[i]), b = describe(rows.align_read(reads[i]));
                        ++compared;
                        if (a != b && ++failures <= 10)
                            std::fprintf(stderr, "    [compat=%d text=%d -o %d T=%d] %s %s\n      off: %s\n      on:  %s\n",
                                         compat, static_cast<int>(text_mode), gap_opens, T, reads[i].name.c_str(),
                                         reads[i].seq.c_str(), a.c_str(), b.c_str());
                    }
                    const EngineStats st = rows.stats();
                    CHECK_EQ(st.aborted, uint64_t{0});
                    CHECK_EQ(st.sampled, uint64_t{0});
                    pops += st.row_pops;
                    dead += st.row_dead;
                    filtered += st.rows_filtered;
                    verified_on += st.verified;
                    verified_off += plain.stats().verified;
                }
                CHECK_EQ(plain.stats().aborted, uint64_t{0});
            }
        }
    }
    std::fprintf(stderr, "    %d results compared, %d mapped; row mode: %llu row pops, %llu dead, %llu rows filtered, "
                 "verified %llu -> %llu\n",
                 compared, mapped, static_cast<unsigned long long>(pops), static_cast<unsigned long long>(dead),
                 static_cast<unsigned long long>(filtered), static_cast<unsigned long long>(verified_off),
                 static_cast<unsigned long long>(verified_on));
    CHECK_EQ(failures, 0);
    CHECK(mapped > compared / 14 / 2);  // about half of the reads map (per configuration)
    CHECK(pops > 0);
    CHECK(dead > 0);
    CHECK(filtered > 0);
    CHECK(verified_on < verified_off);
}

TEST_CASE("align.engine_hirows.seed_and_non_gape") {
    // With bwa's default seed (-l 32 -k 2) the transitions that text mode counts or row mode
    // folds into a path's mismatches must not use the seed's budget: the output is that of the
    // plain RY search (text mode off, row mode off) for every threshold and text mode. In
    // non-GAPE mode (-e 3) row mode is off: --hi-rows changes nothing.
    const int scale = brewery_test::test_scale();
    int failures = 0, compared = 0, seed_mapped = 0, n_seed = 0;
    for (int ref_i = 0; ref_i < 2; ++ref_i) {
        const RandomReference ref(2000 + static_cast<uint64_t>(ref_i));
        std::mt19937_64 rng(31 + static_cast<uint64_t>(ref_i));
        std::vector<Read> reads = simulate(rng, ref, 40 * scale);
        const size_t first_seeded = reads.size();
        add_seed_reads(rng, ref, 30, reads);
        for (int config = 0; config < 4; ++config) {
            const bool compat = config & 1, non_gape = config >= 2;
            AlnOptions base = adna_options(2, compat);
            if (non_gape) {
                base.max_gape = 3;
                base.gape_mode = false;
            } else {
                base.seed_len = 32;
            }
            AlnOptions plain_opt = base;
            plain_opt.text_mode = TextMode::Off;
            Engine plain(ref.prefix, plain_opt);
            std::vector<std::string> expect;
            for (const Read& r : reads) expect.push_back(describe(plain.align_read(r)));
            if (!non_gape && !compat)
                for (size_t i = first_seeded; i < reads.size(); ++i) {
                    ++n_seed;
                    seed_mapped += expect[i] != "unmapped";
                }
            for (const TextMode tm : {TextMode::Auto, TextMode::Off}) {
                for (const int T : {0, 1, 64, 1024, INT_MAX}) {
                    if (tm == TextMode::Off && T == 0) continue;
                    AlnOptions on = base;
                    on.text_mode = tm;
                    on.hi_rows = T;
                    Engine e(ref.prefix, on);
                    for (size_t i = 0; i < reads.size(); ++i) {
                        const std::string b = describe(e.align_read(reads[i]));
                        ++compared;
                        if (b != expect[i] && ++failures <= 10)
                            std::fprintf(stderr, "    [compat=%d non_gape=%d text=%d T=%d] %s %s\n      plain: %s\n      got:   %s\n",
                                         compat, non_gape, static_cast<int>(tm), T, reads[i].name.c_str(),
                                         reads[i].seq.c_str(), expect[i].c_str(), b.c_str());
                    }
                    if (non_gape && T > 0) CHECK_EQ(e.stats().row_pops, uint64_t{0});
                    CHECK_EQ(e.stats().aborted, uint64_t{0});
                }
            }
        }
    }
    std::fprintf(stderr, "    %d results compared; seed reads mapped (default scoring): %d of %d\n", compared,
                 seed_mapped, n_seed);
    CHECK_EQ(failures, 0);
    CHECK(seed_mapped > n_seed * 9 / 10);  // the seed admits them (one RY difference)
}

TEST_CASE("align.engine_hirows.seeded_read_found_by_realignment") {
    // A tandem repeat where, with bwa's default seed and --bwa-compat, the only accepted
    // alignment (52M2I6M on the reverse strand: two inserted bases and a transversion in the
    // seed, three RY differences against -k 2) has no search path of its own: the search finds
    // it through another path's gapped candidate, which the banded DP re-aligns. Row mode used
    // to kill that path's rows by its own transitions; it is now off for reads the seed applies
    // to (fuzz case c7000, docs/HIPLANE.md section 3.1).
    TempDir dir;
    brewery_test::write_file(dir.file("ref.fa"), ">x\nCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCAAGCCA\n");
    set_log_level(LogLevel::Warning);
    build_index(dir.file("ref.fa"), dir.file("ref"), IndexBuildOptions{});
    set_log_level(LogLevel::Info);
    Read r;
    r.name = "r325";
    r.seq = "TTTGCTCCTGGCTTGGCTTGGCTTGGCTTGGCTTGGCTTGGCTTGGCTTGGCTTGGCTTG";
    r.kind = ReadKind::Merged;
    for (const bool compat : {false, true}) {
        AlnOptions o;  // bwa's defaults: -n 0.04 -o 1 -l 32 -k 2
        o.bwa_compat = compat;
        o.ry_err = 0.02;  // k_RY = D: the alignment has three RY differences
        Engine plain(dir.file("ref"), o);
        const AlnResult expect = plain.align_read(r);
        CHECK(expect.mapped);
        for (const int T : {64, INT_MAX}) {
            AlnOptions on = o;
            on.hi_rows = T;
            Engine rows(dir.file("ref"), on);
            CHECK_EQ(describe(rows.align_read(r)), describe(expect));
            CHECK_EQ(rows.stats().row_pops, uint64_t{0});  // 60 bp > -l 32: no row sets
        }
    }
}

TEST_CASE("align.engine_hirows.non_stop_and_threads") {
    // -N (no window, every hit) on short reads, and a threaded batch: still identical.
    const RandomReference ref(4242);
    std::mt19937_64 rng(5);
    std::vector<Read> reads = simulate(rng, ref, 80);
    for (Read& r : reads)
        if (r.seq.size() > 45) r.seq.resize(45);
    for (const bool compat : {false, true}) {
        AlnOptions off = adna_options(2, compat);
        off.non_stop = true;
        off.max_top2 = INT_MAX;
        AlnOptions on = off;
        on.hi_rows = 256;
        Engine a(ref.prefix, off), b(ref.prefix, on);
        for (const Read& r : reads) CHECK_EQ(describe(a.align_read(r)), describe(b.align_read(r)));
    }
    std::vector<ReadUnit> units(reads.size());
    for (size_t i = 0; i < reads.size(); ++i) {
        units[i].id = i;
        units[i].r1.name = reads[i].name;
        units[i].r1.seq = reads[i].seq;
        units[i].r1.kind = reads[i].kind;
    }
    AlnOptions off = adna_options(2, false), on = off;
    on.hi_rows = 1024;
    on.n_threads = 3;
    Engine a(ref.prefix, off), b(ref.prefix, on);
    std::vector<UnitResult> ra, rb;
    a.align_batch(units, ra);
    b.align_batch(units, rb);
    for (size_t i = 0; i < units.size(); ++i) CHECK_EQ(describe(ra[i].r1), describe(rb[i].r1));
}

TEST_CASE("align.engine_hirows.needs_the_hi_plane") {
    TempDir dir;
    std::mt19937_64 rng(1);
    const std::string fasta = dir.file("ref.fa");
    brewery_test::write_file(fasta, ">a\n" + random_dna(rng, 800) + "\n");
    IndexBuildOptions no_hi;
    no_hi.hi_plane = false;
    set_log_level(LogLevel::Warning);
    build_index(fasta, dir.file("ref"), no_hi);
    set_log_level(LogLevel::Info);
    AlnOptions o = adna_options(2, false);
    CHECK_NOTHROW(Engine(dir.file("ref"), o));  // off: no .ryhi needed
    o.hi_rows = 64;
    CHECK_THROWS_AS(Engine(dir.file("ref"), o), Error);
    o.hi_rows = -1;
    CHECK_THROWS_AS(Engine(dir.file("ref"), o), Error);
}

TEST_CASE("align.engine_hirows.rejects_a_hi_plane_of_another_pac") {
    // A reference re-indexed after transition-only edits keeps its .rybwt/.rysa; a stale .ryhi
    // would hide the transitions (row mode kills the rows that now match) without the hash.
    TempDir dir;
    std::mt19937_64 rng(3);
    std::string a = random_dna(rng, 1500), b = a;
    for (size_t i = 0; i < b.size(); i += 20) b[i] = transition(b[i]);
    brewery_test::write_file(dir.file("a.fa"), ">x\n" + a + "\n");
    brewery_test::write_file(dir.file("b.fa"), ">x\n" + b + "\n");
    set_log_level(LogLevel::Warning);
    build_index(dir.file("a.fa"), dir.file("a"), IndexBuildOptions{});
    build_index(dir.file("b.fa"), dir.file("b"), IndexBuildOptions{});
    set_log_level(LogLevel::Info);
    AlnOptions o = adna_options(2, false);
    o.hi_rows = 64;
    CHECK_NOTHROW(Engine(dir.file("a"), o));
    brewery_test::write_file(dir.file("a.ryhi"), brewery_test::read_file(dir.file("b.ryhi")));
    CHECK_THROWS_AS(Engine(dir.file("a"), o), Error);
    o.hi_rows = 0;  // the hi-plane is not loaded
    CHECK_NOTHROW(Engine(dir.file("a"), o));
}

TEST_CASE("align.engine_hirows.command_line") {
    const auto parse = [](std::vector<std::string> args) {
        args.insert(args.begin(), "aln");
        std::vector<char*> argv;
        for (std::string& a : args) argv.push_back(a.data());
        argv.push_back(nullptr);
        return parse_aln_command_line(static_cast<int>(args.size()), argv.data());
    };
    CHECK_EQ(parse({"ref", "in"}).aln.hi_rows, 0);  // off by default
    CHECK_EQ(parse({"--hi-rows", "1024", "ref", "in"}).aln.hi_rows, 1024);
    CHECK_THROWS_AS(parse({"--hi-rows", "-1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--hi-rows", "x", "ref", "in"}), UsageError);
    CHECK(aln_usage().find("--hi-rows") != std::string::npos);
}

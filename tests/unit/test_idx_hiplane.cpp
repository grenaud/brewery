// The hi-plane (<prefix>.ryhi, ry_format.hpp): every row against a naive model (DNA text +
// naive RY suffix array), the 64-row word accessors used by row mode (bwt_bits, hi_bits,
// row_bits), add_hi_plane() against the file build_index() writes, and the loader's checks.
#include "idx_test_util.hpp"

#include "index/reference.hpp"
#include "index/ry_format.hpp"
#include "index/ry_index.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <cstdio>
#include <random>
#include <sys/stat.h>

using namespace brewery;
using namespace brewery_test;
using namespace brewery_test::idx;

namespace {

bool exists(const std::string& path) {
    struct stat st {};
    return stat(path.c_str(), &st) == 0;
}

/// T_DNA = F . rc(F) as 2-bit codes.
std::vector<uint8_t> dna_text(const std::vector<uint8_t>& fwd) {
    const size_t l = fwd.size();
    std::vector<uint8_t> t(2 * l);
    for (size_t i = 0; i < l; ++i) {
        t[i] = fwd[i];
        t[2 * l - 1 - i] = static_cast<uint8_t>(3 - fwd[i]);
    }
    return t;
}

/// hi_at() of every row, bwt_bits()/hi_bits() at every start row, against the naive model.
void check_hi_plane(const std::string& prefix, const Expected& e) {
    const RyIndex fm(prefix);
    REQUIRE(fm.has_hi_plane());
    const std::vector<uint8_t> t = dna_text(e.fwd);
    const NaiveFm naive(ry_text(e.fwd));
    const uint64_t n = fm.seq_len();
    REQUIRE_EQ(n, uint64_t{t.size()});
    REQUIRE_EQ(fm.primary(), naive.primary);
    std::vector<int> hi(n + 1), bwt(n + 1);
    uint64_t ones = 0;
    for (uint64_t r = 0; r <= n; ++r) {
        const uint64_t sa = naive.sa[r];
        hi[r] = sa == 0 ? 0 : t[sa - 1] >> 1;
        bwt[r] = sa == 0 ? 0 : naive.bwt[r];
        ones += static_cast<uint64_t>(hi[r]);
        if (fm.hi_at(r) != hi[r]) {
            IDX_FAIL("hi_at(%llu) = %d, expected %d (SA %llu)", ull(r), fm.hi_at(r), hi[r], ull(sa));
            return;
        }
        // The RY BWT is the low bit of the same DNA base.
        if (sa != 0 && (t[sa - 1] & 1) != bwt[r]) {
            IDX_FAIL("naive model: BWT[%llu] is not the low bit of T_DNA[SA - 1]", ull(r));
            return;
        }
    }
    CHECK_EQ(ones, n / 2);
    for (uint64_t r = 0; r <= n; ++r) {
        uint64_t eb = 0, eh = 0;
        for (uint64_t j = 0; j < 64 && r + j <= n; ++j) {
            eb |= static_cast<uint64_t>(bwt[r + j]) << j;
            eh |= static_cast<uint64_t>(hi[r + j]) << j;
        }
        if (fm.bwt_bits(r) != eb || fm.hi_bits(r) != eh) {
            IDX_FAIL("bwt_bits/hi_bits(%llu)", ull(r));
            return;
        }
        // The bulk version, over 1-4 words from r.
        uint64_t b[4], h[4];
        const uint64_t nw = 1 + r % 4;
        fm.row_bits(r, nw, b, r % 3 ? h : nullptr);
        for (uint64_t w = 0; w < nw; ++w)
            if (b[w] != fm.bwt_bits(r + 64 * w) || (r % 3 && h[w] != fm.hi_bits(r + 64 * w))) {
                IDX_FAIL("row_bits(%llu, %llu) word %llu", ull(r), ull(nw), ull(w));
                return;
            }
    }
}

/// add_hi_plane() on the index at `prefix` must reproduce the .ryhi that the build wrote.
void check_add_equals_built(const std::string& prefix) {
    const std::string built = read_file(prefix + ".ryhi");
    std::remove((prefix + ".ryhi").c_str());
    set_log_level(LogLevel::Error);
    add_hi_plane(prefix);
    set_log_level(LogLevel::Info);
    CHECK(read_file(prefix + ".ryhi") == built);
}

std::vector<Contig> random_reference(std::mt19937_64& rng, int max_contigs, int max_len) {
    std::vector<Contig> contigs =
        random_contigs(rng, 1 + static_cast<int>(rng() % static_cast<uint64_t>(max_contigs)), max_len);
    size_t total = 0;
    for (const Contig& c : contigs) total += c.seq.size();
    if (total == 0) contigs.push_back({"extra", "", "ACGTTGCA"});
    return contigs;
}

}  // namespace

TEST_CASE("index.hi_plane.random_references_vs_naive") {
    // Multi-contig references with N runs (random bases in the .pac), IUPAC codes, empty and
    // 1-2 bp contigs, and repeats; every SA interval and both BWT builders.
    std::mt19937_64 rng(20261024);
    const uint32_t intervals[] = {1, 4, 32, 64};
    for (int round = 0; round < 20; ++round) {
        TempDir dir;
        const std::vector<Contig> contigs = random_reference(rng, 6, round < 10 ? 80 : 1200);
        const Expected e = expected_reference(contigs);
        const std::string prefix = build(dir, "ref", contigs, options("is", intervals[round % 4]), 1 + rng() % 80);
        check_hi_plane(prefix, e);
        check_add_equals_built(prefix);
    }
    for (const char* seq : {"A", "C", "G", "T", "N", "AC", "GT"}) {
        TempDir dir;
        const std::vector<Contig> contigs{{"x", "", seq}};
        const std::string prefix = build(dir, "one", contigs, options("is", 1));
        check_hi_plane(prefix, expected_reference(contigs));
        check_add_equals_built(prefix);
    }
}

TEST_CASE("index.hi_plane.is_and_bwtsw_identical") {
    std::mt19937_64 rng(4711);
    for (int round = 0; round < 3; ++round) {
        TempDir dir;
        std::vector<Contig> contigs = random_reference(rng, 4, 1500);
        contigs.push_back({"long", "", std::string(700, 'C')});
        for (int i = 0; i < 400; ++i) contigs.back().seq += "ACGTN"[rng() % 5];
        IndexBuildOptions sw = options("bwtsw", 8);
        sw.block_size = 1024 + static_cast<int64_t>(rng() % 2048);
        const std::string a = build(dir, "is", contigs, options("is", 8));
        const std::string b = build(dir, "sw", contigs, sw);
        CHECK(read_file(a + ".ryhi") == read_file(b + ".ryhi"));
        check_hi_plane(b, expected_reference(contigs));
    }
}

TEST_CASE("index.hi_plane.rcrs") {
    TempDir dir;
    const std::string fasta = data_dir() + "/rCRS.fa";
    set_log_level(LogLevel::Error);
    build_index(fasta, dir.file("rcrs"), {});
    set_log_level(LogLevel::Info);
    check_hi_plane(dir.file("rcrs"), expected_reference(parse_fasta(read_file(fasta))));
    check_add_equals_built(dir.file("rcrs"));
    // 33,139 rows: 518 words + the 64-byte header.
    CHECK_EQ(read_file(dir.file("rcrs.ryhi")).size(), size_t{64 + 8 * 518});
}

TEST_CASE("index.hi_plane.optional_and_validated") {
    std::mt19937_64 rng(99);
    TempDir dir;
    std::vector<Contig> contigs{{"a", "", ""}}, other{{"a", "", ""}};
    for (int i = 0; i < 1500; ++i) {
        contigs[0].seq += "ACGT"[rng() % 4];
        other[0].seq += "ACGT"[rng() % 4];
    }
    IndexBuildOptions no_hi;
    no_hi.hi_plane = false;
    const std::string p = build(dir, "ref", contigs, no_hi);
    CHECK(!exists(p + ".ryhi"));
    CHECK(!RyIndex(p).has_hi_plane());
    build(dir, "ref", contigs);
    CHECK(exists(p + ".ryhi"));
    CHECK(RyIndex(p).has_hi_plane());
    CHECK(!RyIndex(p, false).has_hi_plane());
    build(dir, "ref", contigs, no_hi);  // a rebuild without the plane removes the old one
    CHECK(!exists(p + ".ryhi"));
    build(dir, "ref", contigs);

    // Same length, different reference: its .ryhi has the same size but another BWT hash.
    const std::string q = build(dir, "other", other);
    const std::string hi = read_file(p + ".ryhi");
    auto rejected = [&](const std::string& content) {
        write_file(p + ".ryhi", content);
        CHECK_THROWS_AS(RyIndex(p), Error);
        CHECK_NOTHROW(RyIndex(p, false));
        write_file(p + ".ryhi", hi);
    };
    auto patched = [](std::string s, size_t at, char c) {
        s[at] = c;
        return s;
    };
    rejected("");
    rejected(hi.substr(0, 40));
    rejected(patched(hi, 0, 'X'));                                            // magic
    rejected(patched(hi, 8, 1));                                              // version 1 (no .pac hash)
    rejected(patched(hi, 8, 3));                                              // a later version
    rejected(patched(hi, 16, static_cast<char>(hi[16] + 2)));                 // seq_len
    rejected(patched(hi, 24, static_cast<char>(hi[24] + 1)));                 // primary
    rejected(patched(hi, 40, static_cast<char>(hi[40] ^ 1)));                 // BWT hash
    rejected(read_file(q + ".ryhi"));                                         // another index
    rejected(hi.substr(0, hi.size() - 8));                                    // truncated
    rejected(hi + std::string(8, '\0'));                                      // trailing word
    rejected(patched(hi, 64 + 3, static_cast<char>(hi[64 + 3] ^ 0x21)));      // two flipped bits
    rejected(patched(hi, hi.size() - 1, static_cast<char>(hi.back() | 0x80)));  // a bit past n
    CHECK(RyIndex(p).has_hi_plane());

    // add_hi_plane() needs the whole index.
    set_log_level(LogLevel::Quiet);
    CHECK_THROWS_AS(add_hi_plane(dir.file("missing")), Error);
    std::remove((q + ".rysa").c_str());
    CHECK_THROWS_AS(add_hi_plane(q), Error);
    set_log_level(LogLevel::Info);
}

TEST_CASE("index.hi_plane.pac_hash") {
    // Only the l_pac bases count: the bits past the last base are ignored, every base is seen.
    std::mt19937_64 rng(5);
    for (const uint64_t l_pac : {uint64_t{0}, uint64_t{1}, uint64_t{3}, uint64_t{4}, uint64_t{31}, uint64_t{32},
                                 uint64_t{33}, uint64_t{64}, uint64_t{257}}) {
        std::vector<uint8_t> pac((l_pac + 3) / 4 + 1);
        for (uint8_t& b : pac) b = static_cast<uint8_t>(rng());
        const uint64_t h = ryfmt::pac_hash(pac.data(), l_pac);
        if (l_pac % 4) {
            std::vector<uint8_t> q = pac;
            q[l_pac / 4] ^= static_cast<uint8_t>(0xff >> (2 * (l_pac % 4)));  // bits past the last base
            CHECK_EQ(ryfmt::pac_hash(q.data(), l_pac), h);
        }
        for (uint64_t x = 0; x < l_pac; ++x) {
            std::vector<uint8_t> q = pac;
            q[x >> 2] ^= static_cast<uint8_t>(2 << ((~x & 3) << 1));  // a transition at base x
            CHECK(ryfmt::pac_hash(q.data(), l_pac) != h);
        }
        if (l_pac > 0) CHECK(ryfmt::pac_hash(pac.data(), l_pac - 1) != h);
    }
}

TEST_CASE("index.hi_plane.tied_to_the_pac") {
    // Two references that differ only by transitions have the same RY index (.rybwt, .rysa)
    // but different hi-planes: the .ryhi records its .pac's hash, which a stale .ryhi under a
    // re-indexed .pac does not match (the engine checks it, test_engine_hirows).
    std::mt19937_64 rng(17);
    TempDir dir;
    std::vector<Contig> a{{"a", "", ""}};
    for (int i = 0; i < 2000; ++i) a[0].seq += "ACGT"[rng() % 4];
    std::vector<Contig> b = a;
    for (int i = 0; i < 2000; i += 25) {
        char& c = b[0].seq[static_cast<size_t>(i)];
        c = c == 'A' ? 'G' : c == 'G' ? 'A' : c == 'C' ? 'T' : 'C';
    }
    const std::string pa = build(dir, "a", a), pb = build(dir, "b", b);
    CHECK(read_file(pa + ".rybwt") == read_file(pb + ".rybwt"));
    CHECK(read_file(pa + ".rysa") == read_file(pb + ".rysa"));
    CHECK(read_file(pa + ".ryhi") != read_file(pb + ".ryhi"));
    const Reference ra(pa), rb(pb);
    const RyIndex fa(pa), fb(pb);
    CHECK_EQ(fa.hi_pac_hash(), ryfmt::pac_hash(ra.pac(), static_cast<uint64_t>(ra.l_pac())));
    CHECK_EQ(fb.hi_pac_hash(), ryfmt::pac_hash(rb.pac(), static_cast<uint64_t>(rb.l_pac())));
    CHECK(fa.hi_pac_hash() != fb.hi_pac_hash());
    // The RY index cannot tell them apart: b's .ryhi loads under a's .rybwt.
    write_file(pa + ".ryhi", read_file(pb + ".ryhi"));
    CHECK_EQ(RyIndex(pa).hi_pac_hash(), fb.hi_pac_hash());
}

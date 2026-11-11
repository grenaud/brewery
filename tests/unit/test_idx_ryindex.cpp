// RyIndex: loading and validation of .rybwt/.rysa, and the rank queries on block boundaries.
#include "idx_test_util.hpp"

#include "index/ry_format.hpp"
#include "index/ry_index.hpp"
#include "util/error.hpp"

#include <cstring>
#include <random>

using namespace brewery;
using namespace brewery_test;
using namespace brewery_test::idx;

namespace {

std::string build_random(const TempDir& dir, const std::string& name, uint64_t seed, int len) {
    std::mt19937_64 rng(seed);
    std::vector<Contig> contigs{{"a", "", ""}};
    for (int i = 0; i < len; ++i) contigs[0].seq += "ACGT"[rng() % 4];
    return build(dir, name, contigs);
}

}  // namespace

TEST_CASE("index.ry_index.rank_queries_around_block_boundaries") {
    TempDir dir;
    const std::string prefix = build_random(dir, "ref", 1, 3000);
    const RyIndex fm(prefix);
    const uint64_t n = fm.seq_len();
    REQUIRE(n > 4 * ryfmt::kRowsPerBlock);
    // Naive occ from bwt_at.
    std::vector<uint64_t> ones(n + 1);
    uint64_t y = 0;
    for (uint64_t r = 0; r <= n; ++r) {
        if (r != fm.primary()) y += static_cast<uint64_t>(fm.bwt_at(r));
        ones[r] = y;
    }
    CHECK_EQ(ones[n], n - fm.L2(1));
    std::vector<uint64_t> rows;
    for (uint64_t b = 0; b * ryfmt::kRowsPerBlock <= n; ++b)
        for (int64_t d = -2; d <= 65; ++d) {
            const int64_t r = static_cast<int64_t>(b * ryfmt::kRowsPerBlock) + d;
            if (r >= 0 && r <= static_cast<int64_t>(n)) rows.push_back(static_cast<uint64_t>(r));
        }
    rows.push_back(fm.primary());
    if (fm.primary() > 0) rows.push_back(fm.primary() - 1);
    for (const uint64_t k : rows) {
        const uint64_t zeros = k + 1 - ones[k] - (k >= fm.primary() ? 1 : 0);
        if (fm.occ(k, 1) != ones[k] || fm.occ(k, 0) != zeros) {
            IDX_FAIL("occ at row %llu", ull(k));
            break;
        }
        for (const uint64_t l : rows) {
            if (l < k) continue;
            uint64_t ok[2], ol[2];
            fm.occ2(k, l, ok, ol);
            if (ok[0] != fm.occ(k, 0) || ok[1] != fm.occ(k, 1) || ol[0] != fm.occ(l, 0) || ol[1] != fm.occ(l, 1)) {
                IDX_FAIL("occ2(%llu, %llu)", ull(k), ull(l));
                return;
            }
        }
    }
    uint64_t ok[2] = {9, 9}, ol[2];
    fm.occ2(~uint64_t{0}, n, ok, ol);
    CHECK_EQ(ok[0], uint64_t{0});
    CHECK_EQ(ok[1], uint64_t{0});
    CHECK_EQ(ol[0], fm.L2(1));
    CHECK_EQ(ol[1], n - fm.L2(1));
    CHECK_EQ(fm.sa(0), n);
    CHECK_EQ(fm.sa(fm.primary()), uint64_t{0});
}

TEST_CASE("index.ry_index.rejects_missing_foreign_and_corrupt_files") {
    TempDir dir;
    const std::string p = build_random(dir, "ref", 2, 2000);
    const std::string other = build_random(dir, "other", 3, 1000);
    CHECK_NOTHROW(RyIndex(p));
    CHECK_THROWS_AS(RyIndex(dir.file("nothing")), Error);

    const std::string bwt = read_file(p + ".rybwt"), sa = read_file(p + ".rysa");
    auto with = [&](const std::string& ext, const std::string& content) {
        write_file(p + ext, content);
        CHECK_THROWS_AS(RyIndex(p), Error);
        write_file(p + ".rybwt", bwt);
        write_file(p + ".rysa", sa);
    };
    auto patched = [](std::string s, size_t at, char c) {
        s[at] = c;
        return s;
    };
    with(".rybwt", "");
    with(".rybwt", bwt.substr(0, 40));
    with(".rybwt", patched(bwt, 0, 'X'));                      // magic
    with(".rybwt", patched(bwt, 8, 2));                        // version
    with(".rybwt", bwt.substr(0, bwt.size() - 8));             // truncated
    with(".rybwt", bwt + std::string(64, '\0'));               // trailing block
    with(".rybwt", patched(bwt, 64 + 9, static_cast<char>(bwt[64 + 9] ^ 0x10)));  // a BWT bit
    with(".rybwt", patched(bwt, 64 + 64, static_cast<char>(bwt[64 + 64] + 1)));  // a running count
    with(".rysa", "");
    with(".rysa", patched(sa, 1, 'X'));
    with(".rysa", sa.substr(0, sa.size() - 1));
    with(".rysa", read_file(other + ".rysa"));
    with(".rysa", patched(sa, 64, static_cast<char>(sa[64] + 1)));  // SA[0] must be n
    std::remove((p + ".rysa").c_str());
    CHECK_THROWS_AS(RyIndex(p), Error);
}

TEST_CASE("index.ry_format.popcount_and_block_rank") {
    std::mt19937_64 rng(11);
    uint64_t block[ryfmt::kWordsPerBlock];
    for (int round = 0; round < 200; ++round) {
        for (uint64_t& w : block) w = rng() & rng();
        if (round == 0) std::fill(block, block + ryfmt::kWordsPerBlock, ~uint64_t{0});
        for (uint64_t w = 1; w < ryfmt::kWordsPerBlock; ++w)
            CHECK_EQ(ryfmt::popcount64(block[w]), static_cast<uint64_t>(__builtin_popcountll(block[w])));
        uint64_t expected = 0;
        for (uint64_t r = 0; r < ryfmt::kRowsPerBlock; ++r) {
            expected += block[1 + r / 64] >> (r % 64) & 1;
            if (ryfmt::block_ones_through(block, r) != expected) {
                IDX_FAIL("block_ones_through(r = %llu)", ull(r));
                return;
            }
        }
    }
}

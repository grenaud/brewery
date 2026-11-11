// Row sets of the search's row mode (align/row_set.hpp): the PEXT kernels against a per-row
// model, the arena, and the proof that row mode's text-orientation classification of hidden
// transitions is the verifier's reference-orientation classification on both halves of T.
#include "align/row_set.hpp"

#include "align/banded.hpp"
#include "align/scoring.hpp"
#include "align/verify.hpp"
#include "index/reference.hpp"
#include "index/ry_index.hpp"
#include "idx_test_util.hpp"
#include "test.hpp"
#include "util/log.hpp"

#include <algorithm>
#include <random>
#include <vector>

using namespace brewery;
using namespace brewery_test;

namespace {

/// A row set as plain per-row values; counter -1 = dead.
using Rows = std::vector<int>;

std::vector<uint64_t> pack(const Rows& rows, int planes) {
    const uint64_t n = rows.size(), nw = rowset::words_for(n);
    std::vector<uint64_t> set((1 + static_cast<size_t>(planes)) * nw, 0);
    for (uint64_t r = 0; r < n; ++r) {
        if (rows[r] < 0) continue;
        set[r >> 6] |= uint64_t{1} << (r & 63);
        for (int p = 0; p < planes; ++p)
            if (rows[r] >> p & 1) set[(1 + static_cast<uint64_t>(p)) * nw + (r >> 6)] |= uint64_t{1} << (r & 63);
    }
    return set;
}

Rows unpack(const uint64_t* set, uint64_t n, int planes) {
    const uint64_t nw = rowset::words_for(n);
    Rows rows(n, -1);
    for (uint64_t r = 0; r < n; ++r) {
        if (!(set[r >> 6] >> (r & 63) & 1)) continue;
        int v = 0;
        for (int p = 0; p < planes; ++p) v |= static_cast<int>(set[(1 + static_cast<uint64_t>(p)) * nw + (r >> 6)] >> (r & 63) & 1) << p;
        rows[r] = v;
    }
    return rows;
}

uint64_t alive_count(const Rows& rows) {
    uint64_t n = 0;
    for (const int v : rows) n += v >= 0;
    return n;
}

}  // namespace

TEST_CASE("align.row_set.split_matches_per_row_model") {
    std::mt19937_64 rng(1234);
    long checked = 0;
    for (int round = 0; round < 3000; ++round) {
        const uint64_t n = round < 200 ? 1 + rng() % 70 : 1 + rng() % 1300;
        const int planes = static_cast<int>(rng() % (rowset::kMaxPlanes + 1));
        const int max_v = (1 << planes) - 1;
        const bool fresh = rng() % 5 == 0;
        Rows parent(n);
        std::vector<int> sym(n), hi(n);
        const uint64_t dollar = rng() % 3 == 0 ? rng() % n : n;  // the $ row: in neither child
        for (uint64_t r = 0; r < n; ++r) {
            parent[r] = fresh ? 0 : rng() % 4 == 0 ? -1 : static_cast<int>(rng() % (max_v + 1));
            sym[r] = r == dollar ? -1 : static_cast<int>(rng() & 1);
            if (round % 7 == 0) sym[r] = r == dollar ? -1 : 0;  // one child empty
            hi[r] = static_cast<int>(rng() & 1);
        }
        const uint64_t nw = rowset::words_for(n);
        std::vector<uint64_t> sel0(nw, 0), sel1(nw, 0), hiw(nw, 0);
        uint64_t n_child[2] = {0, 0};
        for (uint64_t r = 0; r < n; ++r) {
            if (sym[r] == 0) sel0[r >> 6] |= uint64_t{1} << (r & 63);
            if (sym[r] == 1) sel1[r >> 6] |= uint64_t{1} << (r & 63);
            if (hi[r]) hiw[r >> 6] |= uint64_t{1} << (r & 63);
            if (sym[r] >= 0) ++n_child[sym[r]];
        }
        const std::vector<uint64_t> pset = pack(parent, planes);
        rowset::ParentBits pb;
        pb.sel[0] = sel0.data();
        pb.sel[1] = sel1.data();
        pb.hi = hiw.data();
        pb.n = n;
        rowset::ChildSpec spec[2];
        std::vector<uint64_t> out[2];
        int hi_ref[2] = {0, 0};
        for (int c = 0; c < 2; ++c) {
            spec[c].want = rng() % 6 != 0 && n_child[c] > 0;
            spec[c].count = rng() & 1;
            hi_ref[c] = static_cast<int>(rng() & 1);
            spec[c].hi_ref = hi_ref[c] ? ~uint64_t{0} : 0;
            spec[c].thr = static_cast<int>(rng() % (max_v + 3));
            spec[c].n = n_child[c];
            out[c].assign((1 + static_cast<size_t>(planes)) * rowset::words_for(n_child[c]) + 1, 0xdeadbeefULL);
            spec[c].out = out[c].data();
        }
        const bool portable = round % 2 == 1;  // the software PEXT on odd rounds
        (portable ? rowset::split_portable : rowset::split)(pb, fresh ? nullptr : pset.data(), planes, spec);
        for (int c = 0; c < 2; ++c) {
            if (!spec[c].want) continue;
            Rows expect;
            for (uint64_t r = 0; r < n; ++r) {
                if (sym[r] != c) continue;
                int v = parent[r];
                if (v >= 0 && spec[c].count && hi[r] != hi_ref[c]) ++v;
                if (v > spec[c].thr || v > max_v) v = -1;
                expect.push_back(v);
            }
            const Rows got = unpack(out[c].data(), n_child[c], planes);
            CHECK_EQ(spec[c].n_alive, alive_count(expect));
            CHECK_EQ(spec[c].zero, std::find(expect.begin(), expect.end(), 0) != expect.end());
            if (got != expect) {
                CHECK(got == expect);
                return;
            }
            // Bits past the child's rows are 0 in the alive mask.
            const uint64_t tail = n_child[c] & 63;
            if (tail) CHECK_EQ(out[c][rowset::words_for(n_child[c]) - 1] >> tail, uint64_t{0});
            ++checked;
        }
    }
    CHECK(checked > 3000);
}

TEST_CASE("align.row_set.filter_min_subtract") {
    std::mt19937_64 rng(77);
    for (int round = 0; round < 2000; ++round) {
        const uint64_t n = 1 + rng() % 900;
        const int planes = static_cast<int>(rng() % (rowset::kMaxPlanes + 1));
        const int max_v = (1 << planes) - 1;
        Rows rows(n);
        const int floor = static_cast<int>(rng() % (max_v + 1));
        for (int& v : rows) v = rng() % 3 == 0 ? -1 : floor + static_cast<int>(rng() % (max_v - floor + 1));
        if (round % 11 == 0) std::fill(rows.begin(), rows.end(), -1);
        std::vector<uint64_t> set = pack(rows, planes);

        int min = -1;
        for (const int v : rows)
            if (v >= 0 && (min < 0 || v < min)) min = v;
        CHECK_EQ(rowset::min_counter(set.data(), n, planes), min < 0 ? 0 : min);

        const int thr = static_cast<int>(rng() % (max_v + 2));
        Rows kept = rows;
        for (int& v : kept)
            if (v > thr) v = -1;
        std::vector<uint64_t> copy(set.size(), 0x5555);
        CHECK_EQ(rowset::filter(set.data(), n, planes, thr, copy.data()), alive_count(kept));
        CHECK(unpack(copy.data(), n, planes) == kept);
        CHECK_EQ(rowset::filter(set.data(), n, planes, thr, set.data()), alive_count(kept));  // in place
        CHECK(unpack(set.data(), n, planes) == kept);

        int kmin = -1;
        for (const int v : kept)
            if (v >= 0 && (kmin < 0 || v < kmin)) kmin = v;
        if (kmin > 0) {
            rowset::subtract(set.data(), n, planes, kmin);
            for (int& v : kept)
                if (v >= 0) v -= kmin;
            CHECK(unpack(set.data(), n, planes) == kept);
        }
    }
    CHECK_EQ(rowset::planes_for(0), 0);
    CHECK_EQ(rowset::planes_for(1), 1);
    CHECK_EQ(rowset::planes_for(4), 3);
    CHECK_EQ(rowset::planes_for(7), 3);
    CHECK_EQ(rowset::planes_for(8), 4);
    CHECK_EQ(rowset::planes_for(254), 8);
    std::fprintf(stderr, "    (row-set kernels use %s PEXT)\n", rowset::uses_bmi2() ? "BMI2" : "software");
}

TEST_CASE("align.row_set.arena_reuse_and_cap") {
    rowset::Arena a;
    a.reset(3, 1000);
    const uint32_t x = a.alloc(64);    // 1 word per plane: 4 words
    const uint32_t y = a.alloc(65);    // class 1: 8 words
    const uint32_t z = a.alloc(1000);  // class 4: 64 words
    REQUIRE(x != rowset::Arena::kNone && y != rowset::Arena::kNone && z != rowset::Arena::kNone);
    CHECK(x != y && y != z);
    a.get(z)[63] = 7;  // the whole block is writable
    a.free(y, 65);
    CHECK_EQ(a.alloc(100), y);  // same class: reused
    CHECK_EQ(a.high_water(), uint64_t{4 + 8 + 64});
    CHECK_EQ(a.alloc(64 * 200), rowset::Arena::kNone);  // 4 * 256 words: over the cap
    a.reset(1, 18);  // blocks of (1 + 1) << class words
    CHECK_EQ(a.alloc(64), uint32_t{0});
    CHECK_EQ(a.alloc(64 * 8), uint32_t{2});
    CHECK_EQ(a.alloc(64 * 8), rowset::Arena::kNone);
}

// Row mode classifies the pair (text base t, search-string base b) of a step. For a row in F,
// S = revcomp(read) is aligned to F itself, so (t, b) is the verifier's (reference, read)
// pair; for a row in rc(F) it is the complement of that pair. Checked first on all 16 pairs,
// then on real candidates of both halves: the counts of an ungapped candidate from the
// hi-plane (t = hi << 1 | BWT bit of the row whose suffix starts after the base) must equal
// the Verifier's.
TEST_CASE("align.row_set.classification_matches_verifier_on_both_strands") {
    for (uint8_t t = 0; t < 4; ++t)
        for (uint8_t b = 0; b < 4; ++b) {
            if (((t ^ b) & 1) != 0 || t == b) continue;  // only hidden transitions
            for (const bool damage_free : {true, false}) {
                const bool counted = rowset::counts_transitions_at(b, damage_free);
                const auto expected = [&](uint8_t ref, uint8_t read) {
                    return !damage_free || classify_base(ref, read) == BaseClass::Other;
                };
                CHECK_EQ(counted, expected(t, b));                                        // row in F
                CHECK_EQ(counted, expected(static_cast<uint8_t>(3 - t), static_cast<uint8_t>(3 - b)));  // in rc(F)
            }
        }

    std::mt19937_64 rng(31);
    TempDir dir;
    std::vector<idx::Contig> contigs{{"a", "", ""}};
    for (int i = 0; i < 3000; ++i) contigs[0].seq += "ACGT"[rng() % 4];
    const idx::Expected e = idx::expected_reference(contigs);
    const std::string prefix = idx::build(dir, "ref", contigs);
    const Reference ref(prefix);
    const RyIndex fm(prefix);
    REQUIRE(fm.has_hi_plane());
    const uint64_t n = fm.seq_len(), l_pac = n / 2;
    const std::vector<uint64_t> sa = idx::naive_sa(idx::ry_text(e.fwd));
    std::vector<uint64_t> isa(n + 1);
    for (uint64_t r = 0; r <= n; ++r) isa[sa[r]] = r;
    // T_DNA[q] from the index alone: the BWT character of the row of suffix q + 1.
    const auto text_base = [&](uint64_t q) {
        const uint64_t row = isa[q + 1];
        return static_cast<uint8_t>(fm.hi_at(row) << 1 | fm.bwt_at(row));
    };
    for (uint64_t q = 0; q < n; ++q) {
        const uint8_t expect = q < l_pac ? e.fwd[q] : static_cast<uint8_t>(3 - e.fwd[2 * l_pac - 1 - q]);
        if (text_base(q) != expect) {
            CHECK_EQ(int{text_base(q)}, int{expect});
            break;
        }
    }

    VerifyParams vp;
    const Verifier verifier(ref, vp);
    int checked[2] = {0, 0};
    for (int round = 0; round < 3000; ++round) {
        const int len = 20 + static_cast<int>(rng() % 60);
        const bool rc_half = round & 1;
        const uint64_t q = rc_half ? l_pac + rng() % (l_pac - static_cast<uint64_t>(len)) : rng() % (l_pac - static_cast<uint64_t>(len));
        // S over T[q, q + len) with random transitions, transversions and Ns.
        std::vector<uint8_t> s(static_cast<size_t>(len));
        for (int j = 0; j < len; ++j) {
            uint8_t b = text_base(q + static_cast<uint64_t>(j));
            const uint64_t x = rng() % 100;
            if (x < 20) b ^= 2;                                      // transition
            else if (x < 25) b = static_cast<uint8_t>(b ^ (1 + 2 * (rng() & 1)));  // transversion
            else if (x < 27) b = 4;                                  // N
            s[static_cast<size_t>(j)] = b;
        }
        int ry_mm = 0, counted[2] = {0, 0}, transitions = 0;
        for (int j = 0; j < len; ++j) {
            const uint8_t t = text_base(q + static_cast<uint64_t>(j)), b = s[static_cast<size_t>(j)];
            if (b > 3 || ((t ^ b) & 1)) {
                ++ry_mm;
            } else if (t != b) {
                ++transitions;
                for (const int df : {0, 1}) counted[df] += rowset::counts_transitions_at(b, df == 1);
            }
        }
        std::vector<uint8_t> read(static_cast<size_t>(len));  // revcomp(S), N kept
        for (int j = 0; j < len; ++j) {
            const uint8_t b = s[static_cast<size_t>(len - 1 - j)];
            read[static_cast<size_t>(j)] = b > 3 ? 4 : static_cast<uint8_t>(3 - b);
        }
        DnaAln a;
        REQUIRE(verifier.verify(read.data(), len, q, 0, 0, false, a));
        CHECK_EQ(a.reverse, q < l_pac);  // S in F: the read is on the reverse strand
        // Default scoring: n_mm_other = RY mismatches + counted transitions; the rest is damage.
        CHECK_EQ(a.diffs.n_mm_other, ry_mm + counted[1]);
        CHECK_EQ(a.diffs.n_damage, transitions - counted[1]);
        // bwa_compat counts every transition.
        CHECK_EQ(counted[0], transitions);
        ++checked[rc_half];
    }
    CHECK(checked[0] > 1000 && checked[1] > 1000);
}

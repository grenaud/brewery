#include "align/banded.hpp"

#include "test.hpp"
#include "verify_test_util.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <random>

using namespace brewery;
using verify_test::codes;

namespace {

std::vector<uint32_t> cigar(std::initializer_list<std::pair<int, char>> ops) {
    std::vector<uint32_t> c;
    for (const auto& [n, op] : ops)
        c.push_back(bam_cigar_gen(static_cast<uint32_t>(n), op == 'M' ? BAM_CMATCH : op == 'I' ? BAM_CINS : BAM_CDEL));
    return c;
}

void check_md(const std::string& ref, const std::string& read, const std::vector<uint32_t>& c, const std::string& md,
              int nm) {
    const auto r = codes(ref), q = codes(read);
    std::string got_md;
    int got_nm = -1;
    compute_md_nm(c, q.data(), static_cast<int>(q.size()), r.data(), got_md, got_nm);
    CHECK_EQ(got_md, md);
    CHECK_EQ(got_nm, nm);
}

}  // namespace

TEST_CASE("align.verify.classification_table") {
    using C = BaseClass;
    // Rows: reference A C G T; columns: read A C G T N.
    const C expected[4][5] = {
        {C::Match, C::Other, C::Other, C::Other, C::Other},   // A: A->G is not damage
        {C::Other, C::Match, C::Other, C::Damage, C::Other},  // C: C->T is damage
        {C::Damage, C::Other, C::Match, C::Other, C::Other},  // G: G->A is damage
        {C::Other, C::Other, C::Other, C::Match, C::Other},   // T: T->C is not damage
    };
    const bool damageable[4][5] = {
        {false, false, false, false, false},
        {false, true, false, true, false},
        {true, false, true, false, false},
        {false, false, false, false, false},
    };
    for (uint8_t ref = 0; ref < 4; ++ref) {
        for (uint8_t read = 0; read < 5; ++read) {
            CHECK_EQ(classify_base(ref, read), expected[ref][read]);
            CHECK_EQ(is_damageable(ref, read), damageable[ref][read]);
            if (read < 4) {
                // Closed under reverse complement: the strand never matters.
                CHECK_EQ(classify_base(static_cast<uint8_t>(3 - ref), static_cast<uint8_t>(3 - read)),
                         classify_base(ref, read));
                CHECK_EQ(is_damageable(static_cast<uint8_t>(3 - ref), static_cast<uint8_t>(3 - read)),
                         is_damageable(ref, read));
            }
        }
        CHECK_EQ(classify_base(4, ref), C::Other);
    }
}

TEST_CASE("align.verify.count_ungapped") {
    const auto ref = codes("ACGTACGTCG"), read = codes("ATGTACATCN");
    const DiffCounts d = count_ungapped(read.data(), 10, ref.data());
    CHECK_EQ(d.n_damage, 2);      // C->T at 1, G->A at 6
    CHECK_EQ(d.n_mm_other, 1);    // the N
    CHECK_EQ(d.n_tv, 1);          // an N is an RY mismatch
    CHECK_EQ(d.n_damageable, 5);  // ref C/G at 1, 2, 5, 6, 8
    CHECK_EQ(d.n_gapo, 0);
    CHECK_EQ(d.n_gape, 0);
    CHECK(count_aligned({}, read.data(), 10, ref.data()) == d);
    CHECK(count_aligned(cigar({{10, 'M'}}), read.data(), 10, ref.data()) == d);

    // Non-damage transitions (T->C, A->G) and transversions.
    const auto ref2 = codes("TACGTA"), read2 = codes("CGAGTT");
    const DiffCounts d2 = count_ungapped(read2.data(), 6, ref2.data());
    CHECK_EQ(d2.n_damage, 0);
    CHECK_EQ(d2.n_mm_other, 4);   // T->C, A->G, C->A, A->T
    CHECK_EQ(d2.n_tv, 2);         // C->A, A->T (the transitions vanish in RY)
    CHECK_EQ(d2.n_damageable, 1);  // ref G read G
}

TEST_CASE("align.verify.count_aligned_gaps") {
    const auto ref = codes("AAAACCGGTTAC"), read = codes("AAAAGATTAC");
    const DiffCounts d = count_aligned(cigar({{4, 'M'}, {2, 'D'}, {6, 'M'}}), read.data(), 10, ref.data());
    CHECK_EQ(d.n_gapo, 1);
    CHECK_EQ(d.n_gape, 1);
    CHECK_EQ(d.n_damage, 1);
    CHECK_EQ(d.n_mm_other, 0);
    CHECK_EQ(d.n_damageable, 3);  // deleted bases are not aligned
    const auto ref2 = codes("ACGTACGT"), read2 = codes("ACGTTTTACGT");
    const DiffCounts d2 = count_aligned(cigar({{3, 'M'}, {3, 'I'}, {5, 'M'}}), read2.data(), 11, ref2.data());
    CHECK_EQ(d2.n_gapo, 1);
    CHECK_EQ(d2.n_gape, 2);
    CHECK_EQ(d2.n_mm_other, 0);
    CHECK_EQ(d2.n_damageable, 4);
    CHECK_THROWS_AS(count_aligned(cigar({{3, 'M'}}), read2.data(), 11, ref2.data()), std::logic_error);
}

TEST_CASE("align.verify.md_nm_like_bwa") {
    check_md("ACGTACGTCG", "ACGTACGTCG", {}, "10", 0);
    check_md("ACGTACGTCG", "ATGTACATCN", {}, "1C4G2G0", 3);  // read N: MD shows the reference base
    check_md("ACGTACGTCG", "TCGTACGTCA", {}, "0A8G0", 2);
    check_md("AAAACCGGTTAC", "AAAAGATTAC", cigar({{4, 'M'}, {2, 'D'}, {6, 'M'}}), "4^CC1G4", 3);
    check_md("AAAACCGGTTAC", "AAAATGTTAC", cigar({{4, 'M'}, {2, 'D'}, {6, 'M'}}), "4^CC0G5", 3);
    check_md("ACGTACGT", "ACGTTTACGT", cigar({{3, 'M'}, {2, 'I'}, {5, 'M'}}), "8", 2);
    check_md("ACGTACGT", "ACGTTAACGT", cigar({{3, 'M'}, {2, 'I'}, {5, 'M'}}), "3T4", 3);
    check_md("ACGTAAC", "ACAAAC", cigar({{3, 'M'}, {1, 'D'}, {3, 'M'}}), "2G0^T3", 2);
}

TEST_CASE("align.verify.cigar_from_ops") {
    const std::vector<char> ops = {'M', 'M', 'M', 'D', 'D', 'M', 'M', 'I', 'M'};
    CHECK(cigar_from_ops(ops, false) == cigar({{3, 'M'}, {2, 'D'}, {2, 'M'}, {1, 'I'}, {1, 'M'}}));
    CHECK(cigar_from_ops(ops, true) == cigar({{1, 'M'}, {1, 'I'}, {2, 'M'}, {2, 'D'}, {3, 'M'}}));
    CHECK(cigar_from_ops({}, false).empty());
    CHECK_THROWS_AS(cigar_from_ops({'M', 'S'}, false), std::logic_error);
}

namespace {

std::string cigar_string(const std::vector<uint32_t>& c) {
    std::string s;
    for (const uint32_t x : c) s += std::to_string(bam_cigar_oplen(x)) + bam_cigar_opchr(x);
    return s;
}

std::string left_aligned(const std::string& ref, const std::string& read, std::vector<uint32_t> c) {
    const auto r = codes(ref), q = codes(read);
    const DiffCounts before = count_aligned(c, q.data(), static_cast<int>(q.size()), r.data());
    left_align_gaps(c, q.data(), r.data());
    CHECK(count_aligned(c, q.data(), static_cast<int>(q.size()), r.data()) == before);
    return cigar_string(c);
}

}  // namespace

TEST_CASE("align.verify.left_align_gaps") {
    // Homopolymer deletion and insertion go to the run's first base.
    CHECK_EQ(left_aligned("ACGTTTTACG", "ACGTTTACG", cigar({{5, 'M'}, {1, 'D'}, {4, 'M'}})), std::string("3M1D6M"));
    CHECK_EQ(left_aligned("ACGTTTACG", "ACGTTTTACG", cigar({{6, 'M'}, {1, 'I'}, {3, 'M'}})), std::string("3M1I6M"));
    // Dinucleotide repeat: the 2-bp deletion walks through the whole repeat; one aligned base stays.
    CHECK_EQ(left_aligned("AACACACAGG", "AACACAGG", cigar({{6, 'M'}, {2, 'D'}, {2, 'M'}})), std::string("1M2D7M"));
    CHECK_EQ(left_aligned("TTTTACG", "TTTACG", cigar({{3, 'M'}, {1, 'D'}, {3, 'M'}})), std::string("1M1D5M"));
    // A mismatch inside the run moves with the shift (its pair is unchanged)...
    CHECK_EQ(left_aligned("ACGTTTTACG", "ACGTCTACG", cigar({{5, 'M'}, {1, 'D'}, {4, 'M'}})), std::string("3M1D6M"));
    // ...but a shift that would change an aligned pair is not taken.
    CHECK_EQ(left_aligned("ACGTCTTACG", "ACGTCTACG", cigar({{5, 'M'}, {1, 'D'}, {4, 'M'}})), std::string("5M1D4M"));
    CHECK_EQ(left_aligned("ACGTCTTACG", "ACGTCTACG", cigar({{6, 'M'}, {1, 'D'}, {3, 'M'}})), std::string("5M1D4M"));
    // Already leftmost, ungapped, and two gaps (each one moved independently).
    CHECK_EQ(left_aligned("ACGTACGT", "ACGACGT", cigar({{3, 'M'}, {1, 'D'}, {4, 'M'}})), std::string("3M1D4M"));
    CHECK_EQ(left_aligned("ACGTACGT", "ACGTACGT", {}), std::string(""));
    CHECK_EQ(left_aligned("GAAAACTGGGGT", "GAAACTGGGGGT",
                          cigar({{4, 'M'}, {1, 'D'}, {5, 'M'}, {1, 'I'}, {2, 'M'}})),
             std::string("1M1D5M1I5M"));
    // Read N: a shift past an N keeps the N against the same reference base.
    CHECK_EQ(left_aligned("ACGTTTACG", "ACNTTTTACG", cigar({{6, 'M'}, {1, 'I'}, {3, 'M'}})), std::string("3M1I6M"));
}

TEST_CASE("align.verify.left_align_gaps_random") {
    std::mt19937 rng(99);
    int moved = 0;
    for (int iter = 0; iter < 3000; ++iter) {
        // Low-complexity reference so that equivalent placements are common.
        const int rlen = 12 + static_cast<int>(rng() % 20);
        std::vector<uint8_t> ref(static_cast<size_t>(rlen));
        for (auto& c : ref) c = static_cast<uint8_t>(rng() % (rng() % 2 ? 2 : 4));
        // A random alignment: M runs separated by single gaps of 1-3 bases.
        std::vector<uint32_t> c;
        std::vector<uint8_t> read;
        int r = 0;
        const int first = 1 + static_cast<int>(rng() % 4);
        auto add_m = [&](int n) {
            n = std::min(n, rlen - r);
            for (int k = 0; k < n; ++k) {
                uint8_t b = ref[static_cast<size_t>(r++)];
                if (rng() % 10 == 0) b = static_cast<uint8_t>(rng() % 5);
                read.push_back(b);
            }
            c.push_back(bam_cigar_gen(static_cast<uint32_t>(n), BAM_CMATCH));
        };
        add_m(first);
        while (r + 4 < rlen && rng() % 3 != 0) {
            const int g = 1 + static_cast<int>(rng() % 3);
            if (rng() % 2) {
                if (r + g + 1 >= rlen) break;
                c.push_back(bam_cigar_gen(static_cast<uint32_t>(g), BAM_CDEL));
                r += g;
            } else {
                for (int k = 0; k < g; ++k) read.push_back(static_cast<uint8_t>(rng() % 2 ? read.back() : rng() & 3));
                c.push_back(bam_cigar_gen(static_cast<uint32_t>(g), BAM_CINS));
            }
            add_m(1 + static_cast<int>(rng() % 5));
        }
        const int len = static_cast<int>(read.size());
        const DiffCounts before = count_aligned(c, read.data(), len, ref.data());
        std::string md0, md1;
        int nm0 = 0, nm1 = 0;
        compute_md_nm(c, read.data(), len, ref.data(), md0, nm0);
        auto aligned = c;
        left_align_gaps(aligned, read.data(), ref.data());
        CHECK(count_aligned(aligned, read.data(), len, ref.data()) == before);
        compute_md_nm(aligned, read.data(), len, ref.data(), md1, nm1);
        CHECK_EQ(nm1, nm0);
        REQUIRE(aligned.size() == c.size());
        // Same operations; every gap at or left of where it was, and nothing left to shift.
        int64_t q0 = 0, q1 = 0;
        for (size_t k = 0; k < c.size(); ++k) {
            CHECK_EQ(bam_cigar_op(aligned[k]), bam_cigar_op(c[k]));
            if (bam_cigar_op(c[k]) != BAM_CMATCH) {
                CHECK_EQ(bam_cigar_oplen(aligned[k]), bam_cigar_oplen(c[k]));
                CHECK(q1 <= q0);
                CHECK(bam_cigar_oplen(aligned[k - 1]) >= 1u);
                moved += q1 < q0;
            }
            q0 += bam_cigar_type(bam_cigar_op(c[k])) & 1 ? bam_cigar_oplen(c[k]) : 0;
            q1 += bam_cigar_type(bam_cigar_op(aligned[k])) & 1 ? bam_cigar_oplen(aligned[k]) : 0;
        }
        auto again = aligned;
        left_align_gaps(again, read.data(), ref.data());
        CHECK(again == aligned);
    }
    CHECK(moved > 300);
}

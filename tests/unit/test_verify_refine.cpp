// bwa_refine_gapped port (refine.hpp): ksw_global against bwa's own code, the CIGAR fix-ups,
// and real reads whose bwa 0.7.17 output differs from the search alignment.
#include "align/refine.hpp"

#include "align/banded.hpp"
#include "align/verify.hpp"
#include "test.hpp"
#include "verify_test_util.hpp"

#include <htslib/sam.h>

#include <climits>
#include <cstdlib>
#include <iterator>
#include <random>
#include <string>
#include <vector>

using namespace brewery;
using namespace verify_test;

namespace {

// ksw.c:376-378 and 490-606 of bwa 0.7.17 (MIT license, Copyright (c) 2011 Attractive Chaos),
// verbatim apart from C++ casts and calloc for the backtrack matrix (bwa's is uninitialized;
// the traceback never reads an unwritten cell).
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wshadow"  // the local `m` of bwa's code shadows the parameter
#define MINUS_INF -0x40000000
#define LIKELY(x) (x)
typedef struct {
    int32_t h, e;
} eh_t;

static inline uint32_t* push_cigar(int* n_cigar, int* m_cigar, uint32_t* cigar, int op, int len) {
    if (*n_cigar == 0 || op != (int)(cigar[(*n_cigar) - 1] & 0xf)) {
        if (*n_cigar == *m_cigar) {
            *m_cigar = *m_cigar ? (*m_cigar) << 1 : 4;
            cigar = (uint32_t*)realloc(cigar, (*m_cigar) << 2);
        }
        cigar[(*n_cigar)++] = len << 4 | op;
    } else
        cigar[(*n_cigar) - 1] += len << 4;
    return cigar;
}

int ksw_global2_ref(int qlen, const uint8_t* query, int tlen, const uint8_t* target, int m, const int8_t* mat,
                    int o_del, int e_del, int o_ins, int e_ins, int w, int* n_cigar_, uint32_t** cigar_) {
    eh_t* eh;
    int8_t* qp;  // query profile
    int i, j, k, oe_del = o_del + e_del, oe_ins = o_ins + e_ins, score, n_col;
    uint8_t* z;  // backtrack matrix; in each cell: f<<4|e<<2|h
    if (n_cigar_) *n_cigar_ = 0;
    // allocate memory
    n_col = qlen < 2 * w + 1 ? qlen : 2 * w + 1;  // maximum #columns of the backtrack matrix
    z = n_cigar_ && cigar_ ? (uint8_t*)calloc((long)n_col * tlen, 1) : 0;
    qp = (int8_t*)malloc(qlen * m);
    eh = (eh_t*)calloc(qlen + 1, 8);
    // generate the query profile
    for (k = i = 0; k < m; ++k) {
        const int8_t* p = &mat[k * m];
        for (j = 0; j < qlen; ++j) qp[i++] = p[query[j]];
    }
    // fill the first row
    eh[0].h = 0;
    eh[0].e = MINUS_INF;
    for (j = 1; j <= qlen && j <= w; ++j) eh[j].h = -(o_ins + e_ins * j), eh[j].e = MINUS_INF;
    for (; j <= qlen; ++j) eh[j].h = eh[j].e = MINUS_INF;  // everything is -inf outside the band
    // DP loop
    for (i = 0; LIKELY(i < tlen); ++i) {  // target sequence is in the outer loop
        int32_t f = MINUS_INF, h1, beg, end, t;
        int8_t* q = &qp[target[i] * qlen];
        beg = i > w ? i - w : 0;
        end = i + w + 1 < qlen ? i + w + 1 : qlen;  // only loop through [beg,end) of the query sequence
        h1 = beg == 0 ? -(o_del + e_del * (i + 1)) : MINUS_INF;
        if (n_cigar_ && cigar_) {
            uint8_t* zi = &z[(long)i * n_col];
            for (j = beg; LIKELY(j < end); ++j) {
                eh_t* p = &eh[j];
                int32_t h, m = p->h, e = p->e;
                uint8_t d;  // direction
                p->h = h1;
                m += q[j];
                d = m >= e ? 0 : 1;
                h = m >= e ? m : e;
                d = h >= f ? d : 2;
                h = h >= f ? h : f;
                h1 = h;
                t = m - oe_del;
                e -= e_del;
                d |= e > t ? 1 << 2 : 0;
                e = e > t ? e : t;
                p->e = e;
                t = m - oe_ins;
                f -= e_ins;
                d |= f > t ? 2 << 4 : 0;
                f = f > t ? f : t;
                zi[j - beg] = d;  // z[i,j] keeps h for the current cell and e/f for the next cell
            }
        } else {
            for (j = beg; LIKELY(j < end); ++j) {
                eh_t* p = &eh[j];
                int32_t h, m = p->h, e = p->e;
                p->h = h1;
                m += q[j];
                h = m >= e ? m : e;
                h = h >= f ? h : f;
                h1 = h;
                t = m - oe_del;
                e -= e_del;
                e = e > t ? e : t;
                p->e = e;
                t = m - oe_ins;
                f -= e_ins;
                f = f > t ? f : t;
            }
        }
        eh[end].h = h1;
        eh[end].e = MINUS_INF;
    }
    score = eh[qlen].h;
    if (n_cigar_ && cigar_) {  // backtrack
        int n_cigar = 0, m_cigar = 0, which = 0;
        uint32_t *cigar = 0, tmp;
        i = tlen - 1;
        k = (i + w + 1 < qlen ? i + w + 1 : qlen) - 1;  // (i,k) points to the last cell
        while (i >= 0 && k >= 0) {
            which = z[(long)i * n_col + (k - (i > w ? i - w : 0))] >> (which << 1) & 3;
            if (which == 0)
                cigar = push_cigar(&n_cigar, &m_cigar, cigar, 0, 1), --i, --k;
            else if (which == 1)
                cigar = push_cigar(&n_cigar, &m_cigar, cigar, 2, 1), --i;
            else
                cigar = push_cigar(&n_cigar, &m_cigar, cigar, 1, 1), --k;
        }
        if (i >= 0) cigar = push_cigar(&n_cigar, &m_cigar, cigar, 2, i + 1);
        if (k >= 0) cigar = push_cigar(&n_cigar, &m_cigar, cigar, 1, k + 1);
        for (i = 0; i < n_cigar >> 1; ++i)  // reverse CIGAR
            tmp = cigar[i], cigar[i] = cigar[n_cigar - 1 - i], cigar[n_cigar - 1 - i] = tmp;
        *n_cigar_ = n_cigar, *cigar_ = cigar;
    }
    free(eh);
    free(qp);
    free(z);
    return score;
}
#undef MINUS_INF
#undef LIKELY
#pragma GCC diagnostic pop

std::string cigar_string(const std::vector<uint32_t>& c) {
    std::string s;
    for (const uint32_t x : c) s += std::to_string(bam_cigar_oplen(x)) + bam_cigar_opchr(x);
    return s;
}

std::string refined(const std::string& read, const std::string& ref, int64_t expected_shift = 0) {
    const auto q = codes(read), r = codes(ref);
    int64_t shift = -1;
    const auto c = refine_gapped_like_bwa(q.data(), static_cast<int>(q.size()), r.data(), static_cast<int>(r.size()), shift);
    CHECK_EQ(shift, expected_shift);
    return cigar_string(c);
}

}  // namespace

TEST_CASE("align.refine.ksw_global_matches_bwa") {
    std::mt19937 rng(5);
    int n_gapped = 0;
    for (int iter = 0; iter < 3000; ++iter) {
        const int qlen = 1 + static_cast<int>(rng() % 60);
        const int tlen = std::max(1, qlen + static_cast<int>(rng() % 13) - 6);
        std::vector<uint8_t> target(static_cast<size_t>(tlen)), query;
        const int alphabet = rng() % 3 == 0 ? 2 : 4;
        for (auto& c : target) c = static_cast<uint8_t>(rng() % static_cast<unsigned>(alphabet));
        // The query is the target with random edits, so that real gaps occur.
        for (size_t j = 0; query.size() < static_cast<size_t>(qlen);) {
            const unsigned x = rng() % 100;
            if (x < 5 && j < target.size()) ++j;
            else if (x < 10) query.push_back(static_cast<uint8_t>(rng() % 5));
            else query.push_back(j < target.size() && x >= 15 ? target[j++] : static_cast<uint8_t>(rng() % 5));
        }
        int8_t mat[25];
        const int a = 1 + static_cast<int>(rng() % 2), b = 1 + static_cast<int>(rng() % 4);
        for (int i = 0, k = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j, ++k) mat[k] = static_cast<int8_t>(i == 4 || j == 4 ? -1 : i == j ? a : -b);
        const int o_del = static_cast<int>(rng() % 7), e_del = 1 + static_cast<int>(rng() % 3);
        const int o_ins = rng() % 2 ? o_del : static_cast<int>(rng() % 7), e_ins = rng() % 2 ? e_del : 1 + static_cast<int>(rng() % 3);
        const int w = rng() % 4 == 0 ? 50 : std::abs(qlen - tlen) + 2 + static_cast<int>(rng() % 10);

        int n_ref = 0;
        uint32_t* c_ref = nullptr;
        const int s_ref = ksw_global2_ref(qlen, query.data(), tlen, target.data(), 5, mat, o_del, e_del, o_ins, e_ins, w,
                                          &n_ref, &c_ref);
        std::vector<uint32_t> c;
        const int s = ksw_global(qlen, query.data(), tlen, target.data(), 5, mat, o_del, e_del, o_ins, e_ins, w, &c);
        const std::vector<uint32_t> expected(c_ref, c_ref + n_ref);
        free(c_ref);
        CHECK_EQ(s, s_ref);
        if (c != expected)
            brewery_test::record_failure(__FILE__, __LINE__,
                                         "CIGAR " + cigar_string(c) + " != bwa " + cigar_string(expected) + " (read " +
                                             letters(query) + ", ref " + letters(target) + ")");
        CHECK_EQ(ksw_global(qlen, query.data(), tlen, target.data(), 5, mat, o_del, e_del, o_ins, e_ins, w, nullptr), s_ref);
        n_gapped += c.size() > 1;
    }
    CHECK(n_gapped > 1000);
}

TEST_CASE("align.refine.ksw_global_band_edge") {
    // Lengths that differ by exactly w (the last cell is the band's corner) still match bwa,
    // CIGAR included. Lengths that differ by more than w put the last cell outside the band and
    // bwa's score is MINUS_INF; its traceback then starts outside the band (target longer) or
    // stops short of the query's end (query longer), so only its score-only path is run here.
    // ksw_global returns that score with an empty CIGAR; with the target longer it threw
    // "traceback left the band" (the mate rescue's band is a fixed 50).
    std::mt19937 rng(50);
    int n_edge = 0, n_outside = 0, n_target_longer = 0;
    for (int iter = 0; iter < 4000; ++iter) {
        const int w = 1 + static_cast<int>(rng() % 60);
        const int qlen = 1 + static_cast<int>(rng() % 160);
        const int diff = rng() % 4 == 0 ? w : w + 1 + static_cast<int>(rng() % 40);  // |tlen - qlen|
        const bool target_longer = rng() & 1;
        if (!target_longer && qlen - diff < 1) continue;
        const int tlen = target_longer ? qlen + diff : qlen - diff;
        std::vector<uint8_t> target(static_cast<size_t>(tlen)), query(static_cast<size_t>(qlen));
        for (auto& c : target) c = static_cast<uint8_t>(rng() % 4);
        for (int j = 0; j < qlen; ++j)  // mostly the target (shifted), some random bases and Ns
            query[static_cast<size_t>(j)] = rng() % 4 && j < tlen ? target[static_cast<size_t>(j)] : static_cast<uint8_t>(rng() % 5);
        int8_t mat[25];
        for (int i = 0, k = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j, ++k) mat[k] = static_cast<int8_t>(i == 4 || j == 4 ? -1 : i == j ? 1 : -3);

        const int s_ref = ksw_global2_ref(qlen, query.data(), tlen, target.data(), 5, mat, 5, 1, 5, 1, w, nullptr, nullptr);
        std::vector<uint32_t> c{bam_cigar_gen(1, BAM_CMATCH)};  // must be cleared
        int s = 0;
        try {
            s = ksw_global(qlen, query.data(), tlen, target.data(), 5, mat, 5, 1, 5, 1, w, &c);
        } catch (const std::exception& e) {
            brewery_test::record_failure(__FILE__, __LINE__, std::string("ksw_global threw: ") + e.what());
            continue;
        }
        CHECK_EQ(s, s_ref);
        CHECK_EQ(ksw_global(qlen, query.data(), tlen, target.data(), 5, mat, 5, 1, 5, 1, w, nullptr), s_ref);
        if (diff > w) {
            CHECK_EQ(s, -0x40000000);
            CHECK(c.empty());
            ++n_outside;
            n_target_longer += target_longer;
        } else {
            int n_ref = 0;
            uint32_t* c_ref = nullptr;
            ksw_global2_ref(qlen, query.data(), tlen, target.data(), 5, mat, 5, 1, 5, 1, w, &n_ref, &c_ref);
            const std::vector<uint32_t> expected(c_ref, c_ref + n_ref);
            free(c_ref);
            CHECK(c == expected);
            CHECK_EQ(static_cast<int64_t>(bam_cigar2qlen(static_cast<int>(c.size()), c.data())), static_cast<int64_t>(qlen));
            CHECK_EQ(static_cast<int64_t>(bam_cigar2rlen(static_cast<int>(c.size()), c.data())), static_cast<int64_t>(tlen));
            ++n_edge;
        }
    }
    CHECK(n_edge > 500);
    CHECK(n_outside > 1500);
    CHECK(n_target_longer > 1000);
}

TEST_CASE("align.refine.fixups_like_bwa") {
    const std::string ref = "ACGTTGCATGTCAGTCCGATACGGT";
    // Interior gaps stay; homopolymer indels go to the run's first base.
    CHECK_EQ(refined("ACGTTGCATGTCAGTCCGATACGGT", ref), std::string("25M"));
    CHECK_EQ(refined("ACGTTGCATGTCATCCGATACGGT", ref), std::string("13M1D11M"));
    CHECK_EQ(refined("ACGTGCATGTCAGTCCGATACGGT", ref), std::string("3M1D21M"));
    CHECK_EQ(refined("ACGTTTGCATGTCAGTCCGATACGGT", ref), std::string("3M1I22M"));
    // Terminal insertions become soft clips.
    CHECK_EQ(refined("ACGTTGCATGTCAGTCCGATACGGTA", ref), std::string("25M1S"));
    CHECK_EQ(refined("GGACGTTGCATGTCAGTCCGATACGGT", ref), std::string("2S25M"));
    // A trailing deletion is dropped; a leading one is dropped and moves the start.
    CHECK_EQ(refined("ACGTTGCATGTCAGTCCGATACG", ref), std::string("23M"));
    CHECK_EQ(refined("GTTGCATGTCAGTCCGATACGGT", ref, 2), std::string("23M"));
    // A deletion and an insertion close together cost more than the mismatches they avoid.
    CHECK_EQ(refined("ACGTTGCATGCAGGTCCGATACGGT", ref), std::string("25M"));
}

namespace {

/// Reads mapped by bwa 0.7.17 (aln -n 0.01 -o 2 -l 16500, samse) to rCRS in gargammel
/// simulations, where bwa's CIGAR/MD/NM differ from its search alignment. `seg` is
/// rCRS[seg_beg, seg_beg + |seg|); the read is in its original orientation.
struct RealCase {
    const char* name;
    bool reverse;
    int64_t pos;  ///< bwa's POS - 1 in rCRS
    const char* cigar;
    const char* md;
    int nm, xm, xo, xg;
    int n_ins, n_del;  ///< gaps of bwa's search alignment
    const char* read;
    int64_t seg_beg;
    const char* seg;
};

const RealCase kRealCases[] = {
    // A 1-bp deletion and insertion 3 bases apart (5 mismatches + 2 gaps = max_diff 7) that
    // ksw_global turns into 8 mismatches; the ungapped alignment itself is beyond max_diff.
    {"mt_0077723", true, 13367, "129M", "10C83G14G2G3T0A1C4C4", 8, 5, 2, 2, 1, 1,
     "GTGATGAAAAGGTTTCTTGGTAATGCTAGGCTGCTAATGGTGAGGGAGGTTGAAGTGAGAGGTATGGTTTTGAGTAGTCCTCCTATTTTTCGAATATCTTGTTCATTGTT"
     "AAGGTTGTAGATGATGGAC",
     13337,
     "CTTCAAAGCCATACTATTTATGTGCTCCGGGTCCATCATCCACAACCTTAACAATGAACAAGATATTCGAAAAATAGGAGGACTACTCAAAACCATACCTCTCACTTCAA"
     "CCTCCCTCACCATTGGCAGCCTAGCATTAGCAGGAATACCTTTCCTCACAGGTTTCTACTCCAAAGACCACATCATCGA"},
    // Reverse strand: the deletion fits 4 bases from the read's 3' end only in the CIGAR; the
    // search needs a mismatch to keep it 6 bases in.
    {"numt_0000077", true, 715, "4M1D20M", "4^T20", 1, 1, 1, 1, 0, 1, "CGTGGTGATTTAGAGGGTGACTCA", 685,
     "AGATTACACATGCAAGCATCCCCGTTCCAGTGAGTTCACCCTCTAAATCACCACGATCAAAAGGAACAAGCATCAAGCACGCAGC"},
    // Forward strand, deletion 5 bases from the 3' end.
    {"mt_0014662", false, 9845, "138M1D5M", "3C7C6A28C6C83^G5", 6, 6, 1, 1, 0, 1,
     "TTCTTCACTATTTGCTTCCTCCGCCAACTAATATTTCACTTTACATCTAAACATTACTTTGGCTTCGAAGCCGCCGCCTGATACTGGCATTTTGTAGATGTGGTTTGACT"
     "ATTTCTGTATGTCTCCATCTATTGATGAGGTCT",
     9815,
     "CACGGACTTCACGTCATTATTGGCTCAACTTTCCTCACTATCTGCTTCATCCGCCAACTAATATTTCACTTTACATCCAAACATCACTTTGGCTTCGAAGCCGCCGCCTG"
     "ATACTGGCATTTTGTAGATGTGGTTTGACTATTTCTGTATGTCTCCATCTATTGATGAGGGTCTTACTCTTTTAGTATAAATAGTACCGTTAAC"},
    // Reverse strand, insertion 3 bases from the read's 5' end.
    {"mt_0058264", true, 3716, "159M1I3M", "5C5C12C22C25C51G36", 7, 7, 1, 1, 1, 0,
     "GCTTAGTGTGGAGATAAATCATATTATGGCCAAGGGTTATGATGGCAGGAGTAATCAGAGGTGTTCTTGTGTTGTGATAAGGGTGGAGAAGTTAAAGGAGCCACTTATTA"
     "GTAATATTGATAGTAGAATGATGGCTAGAGTGACTTCATATAAGATTATTTGG",
     3686,
     "CGCCCTGATCGGCGCACTGCGAGCAGTAGCCCAAACAATCTCATATGAAGTCACCCTAGCCATCATTCTACTATCAACATTACTAATAAGTGGCTCCTTTAACCTCTCC"
     "ACCCTTATCACAACACAAGAACACCTCTGATTACTCCTGCCATCATGACCCTTGGCCATAATATGATTTATCTCCACACTAGCAGAGACCAACCGAACCCCCTTCGACC"
     "TTGC"},
    // Reverse strand: an insertion moved left past an equal-cost mismatch (not a pure shift).
    {"mt_0052976", true, 16174, "3M1I113M", "4C22A88", 3, 2, 1, 1, 1, 0,
     "GTAGGTTTGTTGGTATCCTAGTGGGTGAGGGGTGGCTTTGGAGTTGCAGTTGATGTGTGATAGTTGAGGGTTGATTGCTGTACTTGCTGGTAAGCATGGGGAGGGGGTTT"
     "TTAATGT",
     16144,
     "GACCACCTGTAGTACATAAAAACCCAATCCACATCAAAACCCCCTCCCCATGCTTACAAGCAAGTACAGCAATCAACCCTCAACTATCACACATCAACTGCAACTCCAA"
     "AGCCACCCCTCACCCACTAGGATACCAACAAACCTACCCACCCTTAACAGTACATAGTACATAAAGC"},
    // A read across the circular origin: bwa's 2-bp insertion at the start becomes 2S.
    {"mt_0023727", false, 0, "2S123M", "123", 0, 4, 1, 2, 2, 0,
     "TGGATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGGGTATGCACGCGATAGCATTGCGAGACGCTGGAGCCGG"
     "AGCACCCTATGTCGCA",
     0,
     "GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGGGTATGCACGCGATAGCATTGCGAGACGCTGGAGCCGGAGC"
     "ACCCTATGTCGCAGTATCTGTCTTTGATTCCTGCCTCATCCTA"},
};

}  // namespace

TEST_CASE("align.refine.real_reads_like_bwa") {
    brewery_test::TempDir dir;
    std::vector<Contig> contigs;
    for (const RealCase& c : kRealCases) contigs.push_back({c.name, c.seg});
    const std::string prefix = dir.file("ref.fa");
    write_bwa_reference(prefix, contigs);
    const Reference ref(prefix);

    AlnOptions opt;
    opt.fnr = 0.01;
    opt.max_gapo = 2;
    opt.bwa_compat = true;
    VerifyParams p;
    p.scoring = ScoringParams::from_options(opt);
    p.max_gapo = 2;
    p.max_gape = 6;
    const DamageBudget budget(p.scoring.damage, opt.fnr, 256);
    VerifyParams p_search = p;
    p_search.refine_like_bwa = false;
    const Verifier v(ref, p), v_search(ref, p_search);

    for (int tid = 0; tid < static_cast<int>(std::size(kRealCases)); ++tid) {
        const RealCase& c = kRealCases[tid];
        const auto read = codes(c.read);
        const int len = static_cast<int>(read.size());
        const int64_t span = len + c.n_del - c.n_ins;
        const int64_t fwd_pos = ref.offset(tid) + (c.pos - c.seg_beg);
        const uint64_t sa = static_cast<uint64_t>(c.reverse ? fwd_pos : 2 * ref.l_pac() - fwd_pos - span);
        DnaAln a;
        REQUIRE(v.verify(read.data(), len, sa, c.n_ins, c.n_del, true, max_diff_for_length(len, opt), INT_MAX, budget, a));
        const std::string what = std::string(c.name) + ": ";
        if (cigar_string(a.cigar) != c.cigar || a.md != c.md || a.pos != c.pos - c.seg_beg)
            brewery_test::record_failure(__FILE__, __LINE__,
                                         what + "got " + cigar_string(a.cigar) + " MD " + a.md + " pos " + std::to_string(a.pos));
        CHECK_EQ(a.tid, tid);
        CHECK_EQ(a.reverse, c.reverse);
        CHECK_EQ(a.nm, c.nm);
        CHECK_EQ(a.diffs.mismatches(), c.xm);
        CHECK_EQ(a.diffs.n_gapo, c.xo);
        CHECK_EQ(a.diffs.gap_bases(), c.xg);
        CHECK_EQ(a.score, 30 * c.xm + 110 * c.xo + 40 * (c.xg - c.xo));
        CHECK_EQ(a.ref_len, bam_cigar2rlen(static_cast<int>(a.cigar.size()), a.cigar.data()));
        // The search alignment behind it: same counts, a different CIGAR or MD.
        DnaAln s;
        REQUIRE(v_search.verify(read.data(), len, sa, c.n_ins, c.n_del, true, max_diff_for_length(len, opt), INT_MAX, budget, s));
        CHECK(s.diffs == a.diffs);
        CHECK(s.cigar != a.cigar || s.md != a.md);
        CHECK_EQ(s.nm, s.diffs.mismatches() + s.diffs.gap_bases());
    }
}

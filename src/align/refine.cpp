#include "align/refine.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <array>
#include <cstdlib>
#include <stdexcept>

namespace brewery {

namespace {

constexpr int32_t kMinusInf = -0x40000000;  // MINUS_INF (ksw.c:490)
constexpr int kSwBandwidth = 50;            // SW_BW (bwase.c:167)

/// bwa_fill_scmat(1, 3) (bwa.c:109-118): match 1, mismatch -3, N against anything -1.
const std::array<int8_t, 25>& bwa_score_matrix() {
    static const std::array<int8_t, 25> mat = [] {
        std::array<int8_t, 25> s{};
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j)
                s[static_cast<size_t>(i * 5 + j)] = static_cast<int8_t>(i == 4 || j == 4 ? -1 : i == j ? 1 : -3);
        return s;
    }();
    return mat;
}

}  // namespace

int ksw_global(int qlen, const uint8_t* query, int tlen, const uint8_t* target, int m, const int8_t* mat, int o_del,
               int e_del, int o_ins, int e_ins, int w, std::vector<uint32_t>* cigar) {
    struct EH {
        int32_t h, e;
    };
    // No path through the band reaches the last cell (tlen-1, qlen-1) when the lengths differ by
    // more than w. bwa's DP then leaves eh[qlen].h at MINUS_INF, the score it returns, but its
    // traceback starts outside the band (tlen > qlen + w) and reads other rows' memory, or
    // stops short of the query's end (qlen > tlen + w). Return bwa's score and no CIGAR; the
    // mate rescue then rejects the hit (global score != local score), as bwa_sw_core does. It
    // happens there because that band is a fixed 50: a mate of more than about 113 bp that
    // spans a deletion of more than 50 bp aligns locally over a target longer than the read by
    // more than the band. (qlen 0 has no last cell; bwa scores it as the leading deletion.)
    if (qlen > 0 && (tlen - qlen > w || qlen - tlen > w)) {
        if (cigar) cigar->clear();
        return kMinusInf;
    }
    const int oe_del = o_del + e_del, oe_ins = o_ins + e_ins;
    const int n_col = qlen < 2 * w + 1 ? qlen : 2 * w + 1;  // columns of the backtrack matrix
    const auto at = [n_col](int i, int k) { return static_cast<size_t>(i) * static_cast<size_t>(n_col) + static_cast<size_t>(k); };
    // Backtrack cell: h direction in bits 0-1, E and F of the next cells in bits 2-3 and 4-5.
    std::vector<uint8_t> z(cigar ? at(tlen, 0) : 0);
    std::vector<int8_t> qp(static_cast<size_t>(qlen) * static_cast<size_t>(m));  // query profile
    for (int k = 0, i = 0; k < m; ++k)
        for (int j = 0; j < qlen; ++j) qp[static_cast<size_t>(i++)] = mat[k * m + query[j]];
    std::vector<EH> eh(static_cast<size_t>(qlen) + 1, EH{0, 0});
    eh[0] = {0, kMinusInf};
    int j = 1;
    for (; j <= qlen && j <= w; ++j) eh[static_cast<size_t>(j)] = {-(o_ins + e_ins * j), kMinusInf};
    for (; j <= qlen; ++j) eh[static_cast<size_t>(j)] = {kMinusInf, kMinusInf};  // outside the band

    for (int i = 0; i < tlen; ++i) {  // target in the outer loop
        int32_t f = kMinusInf;
        const int8_t* q = &qp[static_cast<size_t>(target[i]) * static_cast<size_t>(qlen)];
        const int beg = i > w ? i - w : 0;
        const int end = i + w + 1 < qlen ? i + w + 1 : qlen;
        int32_t h1 = beg == 0 ? -(o_del + e_del * (i + 1)) : kMinusInf;
        uint8_t* zi = cigar ? &z[at(i, 0)] : nullptr;
        for (j = beg; j < end; ++j) {
            // On entry eh[j] = {H(i-1,j-1), E(i,j)}, f = F(i,j), h1 = H(i,j-1).
            EH& p = eh[static_cast<size_t>(j)];
            int32_t mm = p.h, e = p.e;
            p.h = h1;
            mm += q[j];
            uint8_t d = mm >= e ? 0 : 1;
            int32_t h = mm >= e ? mm : e;
            d = h >= f ? d : 2;
            h = h >= f ? h : f;
            h1 = h;
            int32_t t = mm - oe_del;
            e -= e_del;
            d |= e > t ? 1 << 2 : 0;
            e = e > t ? e : t;
            p.e = e;
            t = mm - oe_ins;
            f -= e_ins;
            d |= f > t ? 2 << 4 : 0;
            f = f > t ? f : t;
            if (zi) zi[j - beg] = d;
        }
        eh[static_cast<size_t>(end)] = {h1, kMinusInf};
    }
    const int score = eh[static_cast<size_t>(qlen)].h;

    if (cigar) {
        cigar->clear();
        const auto push = [cigar](uint32_t op, int len) {
            if (cigar->empty() || bam_cigar_op(cigar->back()) != op)
                cigar->push_back(bam_cigar_gen(static_cast<uint32_t>(len), op));
            else
                cigar->back() += static_cast<uint32_t>(len) << BAM_CIGAR_SHIFT;
        };
        int i = tlen - 1, k = (i + w + 1 < qlen ? i + w + 1 : qlen) - 1, which = 0;
        while (i >= 0 && k >= 0) {
            const int col = k - (i > w ? i - w : 0);
            if (col < 0 || col >= n_col) throw std::logic_error("ksw_global: traceback left the band");
            which = z[at(i, col)] >> (which << 1) & 3;
            if (which == 0) {
                push(BAM_CMATCH, 1);
                --i;
                --k;
            } else if (which == 1) {
                push(BAM_CDEL, 1);
                --i;
            } else {
                push(BAM_CINS, 1);
                --k;
            }
        }
        if (i >= 0) push(BAM_CDEL, i + 1);
        if (k >= 0) push(BAM_CINS, k + 1);
        std::reverse(cigar->begin(), cigar->end());
    }
    return score;
}

std::vector<uint32_t> refine_gapped_like_bwa(const uint8_t* query, int len, const uint8_t* ref, int rlen,
                                             int64_t& pos_shift) {
    pos_shift = 0;
    const int w = static_cast<int>(std::abs(rlen - len) * 1.5);
    std::vector<uint32_t> c;
    ksw_global(len, query, rlen, ref, 5, bwa_score_matrix().data(), 5, 1, 5, 1, std::max(kSwBandwidth, w), &c);
    if (c.empty()) throw std::logic_error("refine_gapped_like_bwa: empty CIGAR");
    const auto with_op = [](uint32_t x, uint32_t op) { return bam_cigar_gen(bam_cigar_oplen(x), op); };
    if (bam_cigar_op(c.back()) == BAM_CINS) c.back() = with_op(c.back(), BAM_CSOFT_CLIP);
    if (bam_cigar_op(c.front()) == BAM_CINS) c.front() = with_op(c.front(), BAM_CSOFT_CLIP);
    if (bam_cigar_op(c.back()) == BAM_CDEL) c.pop_back();
    if (!c.empty() && bam_cigar_op(c.front()) == BAM_CDEL) {
        pos_shift = bam_cigar_oplen(c.front());
        c.erase(c.begin());
    }
    return c;
}

}  // namespace brewery

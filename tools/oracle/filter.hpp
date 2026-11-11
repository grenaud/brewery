// Exact candidate filter: RY pigeonhole seeds, then a bit-parallel edit-distance bound.
#pragma once

#include <algorithm>
#include <cstdint>
#include <vector>

#include "common.hpp"

namespace oracle {

/// Suffix array over the RY images of all texts, each followed by a separator symbol, for
/// exact search of RY patterns of any length. Symbols are packed 2 bits each (R=0, Y=1,
/// separator=2), 32 per word with the first symbol in the top bits, so that integer
/// comparison of words is lexicographic comparison of symbols.
class RyIndex {
public:
    explicit RyIndex(const std::vector<Text>& texts);

    /// Calls f(text, offset) for every exact occurrence of the RY pattern ry[0..len).
    template <class F>
    void find(const uint8_t* ry, int len, F&& f) const;

private:
    uint64_t chunk(int64_t g) const;
    int cmp_prefix(int64_t g, const std::vector<uint64_t>& pat, int len) const;
    bool suffix_less(int64_t a, int64_t b) const;

    std::vector<uint64_t> packed_;
    std::vector<uint32_t> sa_;
    std::vector<int64_t> starts_;  ///< global start of each text
    int64_t total_ = 0;
};

template <class F>
void RyIndex::find(const uint8_t* ry, int len, F&& f) const {
    std::vector<uint64_t> pat(static_cast<size_t>((len + 31) / 32), 0);
    for (int i = 0; i < len; ++i) pat[i >> 5] |= static_cast<uint64_t>(ry[i]) << (62 - 2 * (i & 31));
    const auto lo = std::partition_point(sa_.begin(), sa_.end(),
                                         [&](uint32_t g) { return cmp_prefix(g, pat, len) < 0; });
    const auto hi = std::partition_point(lo, sa_.end(), [&](uint32_t g) { return cmp_prefix(g, pat, len) == 0; });
    for (auto it = lo; it != hi; ++it) {
        const int64_t g = *it;
        const auto t = std::upper_bound(starts_.begin(), starts_.end(), g) - starts_.begin() - 1;
        f(static_cast<int>(t), static_cast<int32_t>(g - starts_[static_cast<size_t>(t)]));
    }
}

/// Myers/Hyyro bit-parallel edit distance, semi-global (whole read, any text substring),
/// with a configurable match relation:
///   damage-free: read b matches ref c iff b == c, or (c,b) is (C,T) or (G,A); read N never;
///   exact (compat mode): b == c.
/// Unit costs make ED(e) a lower bound on n_other = o + go + ge of every alignment ending at e.
class Myers {
public:
    void set_pattern(const uint8_t* read, int L, bool exact);

    /// For every end e in (a, b]: f(e, ED(e)), ED(e) = min over s >= a of the unit-cost edit
    /// distance between the read and x[s..e).
    template <class F>
    void scan(const uint8_t* x, int32_t a, int32_t b, F&& f);

private:
    int L_ = 0, nw_ = 0;
    uint64_t last_bit_ = 0;
    std::vector<uint64_t> peq_;  ///< [4][nw_]
    std::vector<uint64_t> pv_, mv_;
};

template <class F>
void Myers::scan(const uint8_t* x, int32_t a, int32_t b, F&& f) {
    if (nw_ == 1) {  // L <= 64: the same recurrences with the column in registers
        uint64_t pv = ~0ULL, mv = 0;
        const uint64_t* peq = peq_.data();
        int score = L_;
        for (int32_t j = a; j < b; ++j) {
            const uint64_t eq = peq[x[j]];
            const uint64_t xv = eq | mv;
            const uint64_t xh = (((eq & pv) + pv) ^ pv) | eq;
            uint64_t ph = mv | ~(xh | pv);
            uint64_t mh = pv & xh;
            score += (ph & last_bit_) ? 1 : (mh & last_bit_) ? -1 : 0;
            ph <<= 1;
            mh <<= 1;
            pv = mh | ~(xv | ph);
            mv = ph & xv;
            f(j + 1, score);
        }
        return;
    }
    pv_.assign(static_cast<size_t>(nw_), ~0ULL);
    mv_.assign(static_cast<size_t>(nw_), 0);
    int score = L_;
    for (int32_t j = a; j < b; ++j) {
        const uint64_t* eqv = &peq_[static_cast<size_t>(x[j]) * static_cast<size_t>(nw_)];
        int hin = 0;
        for (int w = 0; w < nw_; ++w) {
            uint64_t pv = pv_[static_cast<size_t>(w)], mv = mv_[static_cast<size_t>(w)], eq = eqv[w];
            const uint64_t hneg = hin < 0 ? 1 : 0;
            const uint64_t xv = eq | mv;
            eq |= hneg;
            const uint64_t xh = (((eq & pv) + pv) ^ pv) | eq;
            uint64_t ph = mv | ~(xh | pv);
            uint64_t mh = pv & xh;
            const uint64_t bit = w == nw_ - 1 ? last_bit_ : (1ULL << 63);
            const int hout = (ph & bit) ? 1 : (mh & bit) ? -1 : 0;
            ph <<= 1;
            mh <<= 1;
            mh |= hneg;
            if (hin > 0) ph |= 1;
            pv_[static_cast<size_t>(w)] = mh | ~(xv | ph);
            mv_[static_cast<size_t>(w)] = ph & xv;
            hin = hout;
        }
        score += hin;
        f(j + 1, score);
    }
}

}  // namespace oracle

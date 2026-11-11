// Naive RY FM-index for tests and micro-benchmarks.
//
// Builds T = RY(F) . RYrc(RY(F)) from a DNA string F, sorts the suffixes of T$ (prefix
// doubling) and stores the BWT, the full suffix array and prefix counts. It exposes the
// members of brewery::RyIndex with the same conventions (index/ry_index.hpp, spec §1.3):
// rows 0..n with row 0 the $ suffix, inclusive intervals, occ(k, c) = number of c in
// BWT[0..k] with $ not counted and occ((uint64_t)-1, c) = 0, L2 = {0, #R, n}. Built from DNA
// it also has the hi-plane (high bit of the DNA code of each BWT character, ry_format.hpp).
#pragma once

#include "util/dna.hpp"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace brewery_test {

class NaiveRyFm {
public:
    /// `dna`: the forward reference F over ACGT (any case); other symbols throw.
    explicit NaiveRyFm(const std::string& dna) : l_pac_(dna.size()) {
        std::vector<uint8_t> t(2 * dna.size()), hi_text(2 * dna.size());
        for (size_t i = 0; i < dna.size(); ++i) {
            const uint8_t c = brewery::dna::nt4(dna[i]);
            if (c > 3) throw std::invalid_argument("NaiveRyFm: reference must be ACGT only");
            t[i] = c & 1;
            t[2 * dna.size() - 1 - i] = 1 - (c & 1);  // RY complement is 1 - x
            hi_text[i] = c >> 1;
            hi_text[2 * dna.size() - 1 - i] = static_cast<uint8_t>((3 - c) >> 1);
        }
        build(std::move(t));
        hi_.assign(n_ + 1, 0);
        for (uint64_t r = 0; r <= n_; ++r)
            if (sa_[r] != 0) hi_[r] = hi_text[sa_[r] - 1];
        has_hi_ = true;
    }

    /// Index of an arbitrary RY text (0/1 symbols), used as is (no reverse complement).
    static NaiveRyFm from_ry_text(std::vector<uint8_t> text) {
        NaiveRyFm fm;
        fm.l_pac_ = text.size() / 2;
        fm.build(std::move(text));
        return fm;
    }

    uint64_t seq_len() const { return n_; }
    uint64_t primary() const { return primary_; }
    uint64_t L2(int c) const { return c == 0 ? 0 : c == 1 ? n_r_ : n_; }

    uint64_t occ(uint64_t k, int c) const {
        if (k == UINT64_MAX) return 0;
        const uint64_t ones = cnt1_[k + 1];
        return c == 1 ? ones : (k + 1) - ones - (primary_ <= k ? 1 : 0);
    }

    void occ2(uint64_t k, uint64_t l, uint64_t ok[2], uint64_t ol[2]) const {
        ok[0] = occ(k, 0);
        ok[1] = occ(k, 1);
        ol[0] = occ(l, 0);
        ol[1] = occ(l, 1);
    }

    int bwt_at(uint64_t k) const { return bwt_[k]; }

    bool has_hi_plane() const { return has_hi_; }
    int hi_at(uint64_t row) const { return hi_[row]; }
    /// 64 rows from `row` (bit j = row + j; rows past n read as 0), as RyIndex.
    uint64_t bwt_bits(uint64_t row) const { return bits(bwt_, row); }
    uint64_t hi_bits(uint64_t row) const { return bits(hi_, row); }
    void row_bits(uint64_t row, uint64_t n_words, uint64_t* bwt, uint64_t* hi) const {
        for (uint64_t w = 0; w < n_words; ++w) {
            bwt[w] = bwt_bits(row + 64 * w);
            if (hi) hi[w] = hi_bits(row + 64 * w);
        }
    }
    uint64_t sa(uint64_t row) const { return sa_[row]; }
    uint32_t sa_interval() const { return 1; }

    const std::vector<uint8_t>& text() const { return text_; }  ///< T, 0/1 symbols
    uint64_t l_pac() const { return l_pac_; }

    /// SA interval [k, l] of `pattern` (0/1 symbols) by backward search; k > l if absent.
    std::pair<uint64_t, uint64_t> interval(const std::vector<uint8_t>& pattern) const {
        uint64_t k = 0, l = n_;
        for (size_t j = pattern.size(); j-- > 0 && k <= l;) {
            const int c = pattern[j];
            k = L2(c) + occ(k - 1, c) + 1;
            l = L2(c) + occ(l, c);
        }
        return {k, l};
    }

private:
    NaiveRyFm() = default;

    uint64_t bits(const std::vector<uint8_t>& v, uint64_t row) const {
        uint64_t w = 0;
        for (uint64_t j = 0; j < 64 && row + j <= n_; ++j) w |= static_cast<uint64_t>(v[row + j] & 1) << j;
        return w;
    }

    void build(std::vector<uint8_t> t) {
        text_ = std::move(t);
        n_ = text_.size();
        n_r_ = static_cast<uint64_t>(std::count(text_.begin(), text_.end(), uint8_t{0}));
        sa_ = suffix_array(text_);
        bwt_.assign(n_ + 1, 0);
        cnt1_.assign(n_ + 2, 0);
        for (uint64_t r = 0; r <= n_; ++r) {
            if (sa_[r] == 0)
                primary_ = r;
            else
                bwt_[r] = text_[sa_[r] - 1];
            cnt1_[r + 1] = cnt1_[r] + (sa_[r] != 0 && bwt_[r] == 1 ? 1 : 0);
        }
    }

    /// Suffix array of t$ ($ smaller than 0 and 1) by prefix doubling.
    static std::vector<uint64_t> suffix_array(const std::vector<uint8_t>& t) {
        const size_t m = t.size() + 1;
        std::vector<int64_t> rank(m), next(m);
        std::vector<uint64_t> sa(m);
        for (size_t i = 0; i < t.size(); ++i) rank[i] = t[i] + 1;
        rank[m - 1] = 0;
        std::iota(sa.begin(), sa.end(), uint64_t{0});
        for (size_t h = 1;; h <<= 1) {
            const auto key = [&](uint64_t i) {
                return std::make_pair(rank[i], i + h < m ? rank[i + h] : int64_t{-1});
            };
            std::sort(sa.begin(), sa.end(), [&](uint64_t a, uint64_t b) { return key(a) < key(b); });
            next[sa[0]] = 0;
            for (size_t r = 1; r < m; ++r) next[sa[r]] = next[sa[r - 1]] + (key(sa[r - 1]) < key(sa[r]) ? 1 : 0);
            rank.swap(next);
            if (rank[sa[m - 1]] == static_cast<int64_t>(m - 1)) break;
        }
        return sa;
    }

    std::vector<uint8_t> text_;
    std::vector<uint64_t> sa_;
    std::vector<uint8_t> bwt_;
    std::vector<uint8_t> hi_;     ///< hi-plane by row (DNA construction only)
    std::vector<uint64_t> cnt1_;  ///< cnt1_[r] = number of Y in BWT[0..r-1], $ excluded
    uint64_t n_ = 0, n_r_ = 0, primary_ = 0, l_pac_ = 0;
    bool has_hi_ = false;
};

}  // namespace brewery_test

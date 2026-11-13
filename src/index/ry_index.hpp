// The RY FM-index: BWT of T = RY(F) . RYrc(RY(F)) plus the implicit sentinel $.
//
// RY code = low bit of the 2-bit DNA code: A,G -> R = 0; C,T -> Y = 1. Complement is
// x -> 1-x, so T keeps bwa's layout and coordinates exactly (spec §1.8); only the suffix
// order differs from the DNA index, hence the RY index carries its own sampled SA.
//
// Row/interval conventions are bwa's (spec §1.3), so the search is a mechanical port of
// bwt_match_gap:
//   * rows 0..n (n = seq_len() = 2*l_pac); row 0 is the $ suffix; the empty string is [0, n];
//   * intervals [k, l] are inclusive; empty iff k > l;
//   * occ(k, c) = number of symbol c in BWT[0..k] inclusive, $ not counted, occ((uint64_t)-1, c) = 0;
//   * backward extension by c: k' = L2(c) + occ(k-1, c) + 1, l' = L2(c) + occ(l, c);
//   * L2(0) = 0, L2(1) = number of R symbols in T, L2(2) = n.
// T is closed under reverse complement, so L2(1) is always n/2.
//
// Files: <prefix>.rybwt (header + 64-byte rank blocks: uint64 count of Y before the block,
// then 448 BWT bits), <prefix>.rysa (SA sampled by row, interval = power of 2) and the
// optional <prefix>.ryhi (the hi-plane: the high DNA bit of every BWT character, kept apart
// from the rank blocks so that it does not slow down rank queries); the layout is in
// ry_format.hpp. The rank queries are defined inline below because the search calls them
// once per expanded node.
#pragma once

#include "index/ry_format.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>

namespace brewery {

class RyIndex {
public:
    /// Loads <prefix>.rybwt and <prefix>.rysa, and <prefix>.ryhi if it exists and
    /// `load_hi_plane` is set; throws brewery::Error on failure (also for a .ryhi that does
    /// not belong to the .rybwt).
    explicit RyIndex(const std::string& prefix, bool load_hi_plane = true);

    uint64_t seq_len() const { return seq_len_; }  ///< n = 2*l_pac (symbols of T, $ excluded)
    uint64_t primary() const { return primary_; }  ///< row whose BWT symbol is $ (SA[primary] = 0)
    uint64_t L2(int c) const { return l2_[c]; }    ///< c in {0, 1, 2}, see above

    /// occ(k, c) as above; c in {0, 1}; k in [0, n] or (uint64_t)-1.
    uint64_t occ(uint64_t k, int c) const;

    /// occ for both symbols at rows k and l at once (k may be (uint64_t)-1); the
    /// workhorse of the search: ok[c] = occ(k, c), ol[c] = occ(l, c).
    void occ2(uint64_t k, uint64_t l, uint64_t ok[2], uint64_t ol[2]) const;

    /// BWT symbol at row k (0/1); undefined for k == primary.
    int bwt_at(uint64_t k) const;

    /// SA[row]: text position of the suffix at `row` (bwa_sa semantics, LF walk to a sample).
    /// Row 0 (the $ suffix) returns n, its true value (bwa's bwt_sa returns (bwtint_t)-1).
    uint64_t sa(uint64_t row) const;

    /// out[i] = sa(rows[i]) for i < n. The LF walks of up to kLocateLanes rows are interleaved,
    /// each lane prefetching the rank block of its next step, so the cache misses of the walks
    /// overlap instead of running one after another (fast_search.md §4.1).
    void sa_batch(const uint64_t* rows, size_t n, uint64_t* out) const;
    static constexpr size_t kLocateLanes = 16;

    uint32_t sa_interval() const { return sa_intv_; }
    /// Bits per SA sample in memory: ryfmt::sa_bits(n) (packed .rysa) or 64 (version 1).
    uint32_t sa_sample_bits() const { return sa_bits_; }

    /// LF(row) (bwt_invPsi): SA[LF(row)] = SA[row] - 1 modulo n + 1; LF(primary) = 0.
    uint64_t lf(uint64_t row) const { return ryfmt::lf(blocks_, primary_, l2_[1], row); }

    /// ryfmt::blocks_hash() of the rank blocks, what a .ryhi records (one pass over the blocks).
    uint64_t bwt_hash() const;

    // ---- hi-plane (<prefix>.ryhi, ry_format.hpp) -----------------------------------------
    bool has_hi_plane() const { return hi_ != nullptr; }
    /// High bit of the DNA code of the BWT character at `row` (0 for the $ row). Requires
    /// has_hi_plane().
    int hi_at(uint64_t row) const { return static_cast<int>(hi_[row >> 6] >> (row & 63) & 1); }
    /// The hi-plane words: row r is bit r % 64 of word r / 64 (ryfmt::hi_words(n) words).
    const uint64_t* hi_plane() const { return hi_; }
    /// ryfmt::pac_hash() of the .pac the hi-plane was built from. The index does not read the
    /// .pac: a user of the hi-plane compares this with the .pac it loads (a reference that
    /// differs only by transitions has the same RY index but another hi-plane). Requires
    /// has_hi_plane().
    uint64_t hi_pac_hash() const;

    /// 64 consecutive rows starting at `row`, bit j = row + j, rows past n read as 0: the RY
    /// BWT bits ($ row = 0) and the hi-plane bits (requires has_hi_plane()). These are the
    /// words a row-set extension combines with PEXT (ry_search.hpp, row mode).
    uint64_t bwt_bits(uint64_t row) const;
    uint64_t hi_bits(uint64_t row) const;
    /// bwt_bits(row + 64 w) into bwt[w] and, if hi is not null, hi_bits(row + 64 w) into hi[w],
    /// for w < n_words: one pass over the aligned words.
    void row_bits(uint64_t row, uint64_t n_words, uint64_t* bwt, uint64_t* hi) const;

private:
    struct Impl;
    std::shared_ptr<const Impl> impl_;

    // Views into impl_'s buffers, kept here so that the rank queries inline.
    const uint64_t* blocks_ = nullptr;
    const uint64_t* sa_samples_ = nullptr;
    const uint64_t* hi_ = nullptr;  ///< hi_words(n) words, or null
    uint64_t n_row_words_ = 0;      ///< 64-row words in the rank blocks
    uint64_t n_hi_words_ = 0;
    uint64_t seq_len_ = 0;
    uint64_t primary_ = 0;
    uint64_t l2_[3] = {0, 0, 0};
    uint32_t sa_intv_ = 0;
    uint32_t sa_bits_ = 64;  ///< bits per SA sample (64: a version 1 .rysa)
};

inline uint64_t RyIndex::occ(uint64_t k, int c) const {
    if (k == ~uint64_t{0}) return 0;
    const uint64_t ones = ryfmt::ones_through(blocks_, k);
    return c ? ones : ryfmt::zeros_through(k, ones, primary_);
}

inline void RyIndex::occ2(uint64_t k, uint64_t l, uint64_t ok[2], uint64_t ol[2]) const {
    const uint64_t b = l / ryfmt::kRowsPerBlock;
    const uint64_t* bl = blocks_ + b * ryfmt::kWordsPerBlock;
    uint64_t pre[ryfmt::kWordsPerBlock];
    ryfmt::block_prefix(bl, pre);
    const uint64_t yl = bl[0] + ryfmt::block_ones_through(bl, pre, l % ryfmt::kRowsPerBlock);
    ol[0] = ryfmt::zeros_through(l, yl, primary_);
    ol[1] = yl;
    if (k == ~uint64_t{0}) {
        ok[0] = ok[1] = 0;
        return;
    }
    // Deep in the search k and l usually share a block: its word counts then serve k too.
    const uint64_t yk = k / ryfmt::kRowsPerBlock == b
                            ? bl[0] + ryfmt::block_ones_through(bl, pre, k % ryfmt::kRowsPerBlock)
                            : ryfmt::ones_through(blocks_, k);
    ok[0] = ryfmt::zeros_through(k, yk, primary_);
    ok[1] = yk;
}

inline int RyIndex::bwt_at(uint64_t k) const { return static_cast<int>(ryfmt::symbol_at(blocks_, k)); }

inline uint64_t RyIndex::bwt_bits(uint64_t row) const {
    return ryfmt::bits_at([this](uint64_t w) { return ryfmt::bwt_word(blocks_, w); }, n_row_words_, row);
}

inline uint64_t RyIndex::hi_bits(uint64_t row) const {
    return ryfmt::bits_at([this](uint64_t w) { return hi_[w]; }, n_hi_words_, row);
}

inline void RyIndex::row_bits(uint64_t row, uint64_t n_words, uint64_t* bwt, uint64_t* hi) const {
    constexpr uint64_t kPerBlock = ryfmt::kRowsPerBlock / 64;
    const uint64_t w0 = row >> 6, o = row & 63;
    // Aligned word w0 + j of the BWT: word (w0 + j) % 7 of block (w0 + j) / 7, walked in order.
    uint64_t block = w0 / kPerBlock, in_block = w0 % kPerBlock;
    const auto next_bwt = [&]() {
        const uint64_t w = block * kPerBlock + in_block < n_row_words_ ? blocks_[block * ryfmt::kWordsPerBlock + 1 + in_block] : 0;
        if (++in_block == kPerBlock) {
            in_block = 0;
            ++block;
        }
        return w;
    };
    uint64_t cur = next_bwt();
    for (uint64_t j = 0; j < n_words; ++j) {
        const uint64_t nxt = next_bwt();
        bwt[j] = o ? cur >> o | nxt << (64 - o) : cur;
        cur = nxt;
    }
    if (!hi) return;
    for (uint64_t j = 0; j < n_words; ++j) {
        const uint64_t a = w0 + j < n_hi_words_ ? hi_[w0 + j] : 0, b = w0 + j + 1 < n_hi_words_ ? hi_[w0 + j + 1] : 0;
        hi[j] = o ? a >> o | b << (64 - o) : a;
    }
}

/// `brewery index` entry point pieces (implemented in src/index/ry_build.cpp):
/// FASTA -> <prefix>.pac/.ann/.amb (bwa bntseq) -> RY BWT (bwa is.c for small texts,
/// bwt_gen for large) -> <prefix>.rybwt + <prefix>.rysa (+ <prefix>.ryhi).
struct IndexBuildOptions {
    std::string algorithm = "auto";  ///< "is" (bwa is.c), "bwtsw" (bwa bwt_gen) or "auto" (is for small texts, as bwa)
    uint32_t sa_interval = 0;        ///< power of 2, or 0: auto_sa_interval(2 * reference length)
    int64_t block_size = 10000000;   ///< bwt_gen block size (bwa -b)
    bool hi_plane = true;            ///< also write <prefix>.ryhi (in the SA sampling walk)
};

/// The default SA sampling interval for a text of n symbols: the smallest power of 2 up to
/// kAutoSaMaxInterval that keeps the packed samples within 64 MiB. Small references
/// (mitochondria, bacteria) get a dense SA; large genomes get kAutoSaMaxInterval.
uint32_t auto_sa_interval(uint64_t n);
/// The sparsest interval auto_sa_interval() picks: 8 since the packed samples (.rysa version 2);
/// 64-bit samples used 32. Each located row walks about this many LF steps.
constexpr uint32_t kAutoSaMaxInterval = 8;

void build_index(const std::string& fasta, const std::string& prefix, const IndexBuildOptions& opt);

/// Writes <prefix>.ryhi for an existing index (.pac + .rybwt + .rysa) with one LF walk over
/// the 1-bit BWT, without rebuilding it; replaces an existing .ryhi. The result is identical
/// to the .ryhi that build_index writes.
void add_hi_plane(const std::string& prefix);

/// Rewrites <prefix>.rysa with the given SA sampling interval (a power of 2), packed, with one LF
/// walk over the 1-bit BWT, and records the interval in the .rybwt header; the result is the
/// .rysa that build_index writes with -s sa_interval.
void resample_sa(const std::string& prefix, uint32_t sa_interval);

}  // namespace brewery

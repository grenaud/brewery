// The DNA reference in bwa's on-disk format (<prefix>.pac/.ann/.amb).
//
// BreWeRY never builds a DNA FM-index: the RY index (ry_index.hpp) finds candidate
// positions and the 2-bit forward reference below is what they are verified against.
// Coordinates and N handling follow bwa 0.7.17 exactly (docs/research/bwa_aln_spec.md
// §1.2, §1.6), so a BreWeRY index and a bwa index of the same FASTA share .pac/.ann/.amb.
#pragma once

#include "align/types.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace brewery {

class Reference {
public:
    /// Loads <prefix>.pac, <prefix>.ann and <prefix>.amb; throws brewery::Error on failure.
    explicit Reference(const std::string& prefix);

    /// Length of the forward text F (all contigs concatenated, no separators).
    int64_t l_pac() const { return l_pac_; }

    /// Contigs in index order; the vector position is the SAM tid.
    const std::vector<RefSeq>& seqs() const;

    /// Forward offset of contig `tid` in F.
    int64_t offset(int tid) const;

    /// Contig containing forward position `pos` (bns_pos2rid); -1 if pos is outside [0, l_pac).
    /// Empty contigs never contain a position.
    int tid_of(int64_t pos) const;

    /// 2-bit code (A=0 C=1 G=2 T=3) of F[pos]; N runs were replaced by random bases at
    /// index time exactly as bwa does (srand48(11), lrand48()&3). Requires 0 <= pos < l_pac.
    uint8_t at(int64_t pos) const { return pac_[pos >> 2] >> ((~pos & 3) << 1) & 3; }

    /// Writes the codes of F[beg, end) to out (end - beg bytes). Requires 0 <= beg <= end <= l_pac
    /// (std::out_of_range otherwise).
    void fetch(int64_t beg, int64_t end, uint8_t* out) const;

    /// The packed forward reference in bwa's .pac layout, (l_pac + 3) / 4 bytes followed by
    /// kPacPad zero bytes: base i is in byte i >> 2 at bits ((~i & 3) << 1), i.e. four bases
    /// per byte, first base in the two most significant bits. For word-at-a-time comparisons.
    const uint8_t* pac() const { return pac_; }
    static constexpr size_t kPacPad = 16;

    /// The 32 bases F[pos, pos + 32) as one word, first base in the two most significant bits
    /// (base j at bits 63 - 2j and 62 - 2j); bases past l_pac read as A (0). Requires
    /// 0 <= pos <= l_pac.
    uint64_t word32(int64_t pos) const {
        const uint8_t* p = pac_ + (pos >> 2);
        uint64_t x = 0;
        for (int k = 0; k < 8; ++k) x = x << 8 | p[k];  // a big-endian load (one MOVBE/BSWAP)
        const int off = static_cast<int>(pos & 3) * 2;
        return off ? x << off | static_cast<uint64_t>(p[8]) >> (8 - off) : x;
    }

    /// Prefetches the .pac bytes a candidate at text position sa_pos covering ref_len bases will
    /// read (the forward span sa_to_fwd() gives; nothing for a hit across the F|rc(F) junction).
    void prefetch_candidate(uint64_t sa_pos, int64_t ref_len) const {
        const uint64_t l_pac = static_cast<uint64_t>(l_pac_);
        int64_t beg = sa_pos < l_pac ? static_cast<int64_t>(sa_pos) : static_cast<int64_t>(2 * l_pac - sa_pos) - ref_len;
        if (beg < 0) beg = 0;
        const uint8_t* p = pac_ + (beg >> 2);
        const uint8_t* e = pac_ + ((beg + ref_len) >> 2) + 1;
        for (; p < e; p += 64) __builtin_prefetch(p);
        __builtin_prefetch(e);
    }

    /// Number of bases of [beg, beg+len) that fall in N holes recorded in .amb.
    /// Exact count (bwa's bns_cnt_ambi stops at the first hole; see spec §1.6).
    int64_t count_ambiguous(int64_t beg, int64_t len) const;

    /// bwa_sa2pos (spec §1.6): the search string is S = revcomp(read); a hit of S at text
    /// position `sa_pos` of T = F.rc(F) covering `ref_len` reference bases is converted to
    /// the leftmost forward coordinate and the strand of the READ. Returns false if the hit
    /// spans the F|rc(F) junction (bwa reports such reads unmapped).
    bool sa_to_fwd(uint64_t sa_pos, int64_t ref_len, int64_t& fwd_pos, bool& reverse) const;

    /// True if [fwd_pos, fwd_pos + ref_len) lies inside one contig (false if ref_len <= 0).
    bool within_one_contig(int64_t fwd_pos, int64_t ref_len) const;

private:
    struct Impl;
    std::shared_ptr<const Impl> impl_;

    // Views into impl_, kept here so that at() inlines.
    const uint8_t* pac_ = nullptr;
    int64_t l_pac_ = 0;
};

}  // namespace brewery

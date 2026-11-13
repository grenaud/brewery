// On-disk layout of the RY index (<prefix>.rybwt, <prefix>.rysa) and the rank primitives
// on it; internal to src/index (RyIndex and the builder share them).
//
// Both files start with a 64-byte header; integers are little-endian (the files are
// not portable to big-endian hosts, which the version check then rejects).
//
// .rybwt: the BWT of T$ indexed by ROW (0..n, the $ row included and stored as 0),
// in 64-byte blocks of kRowsPerBlock rows:
//   word 0     number of Y (1) symbols in rows [0, 448*b)
//   words 1-7  rows 448*b .. 448*b+447, row r at bit (r % 64) of word 1 + (r % 448) / 64
// Rows past n are 0. Keeping the $ row in place makes occ(k, 1) a plain prefix popcount;
// occ(k, 0) then subtracts the $ row once k >= primary.
//
// .rysa: SA[0], SA[s], SA[2s], ... (s = sa_intv, a power of 2). Unlike bwa's in-memory array,
// SA[0] holds its true value n; lookups wrap modulo n+1 instead. Version 1 stores every sample
// as a uint64; version 2 (kSaPackedVersion) packs them with sa_bits(n) bits each (the bits of n:
// 33 for a human genome), little-endian within and across 64-bit words, sample i at bit
// i * bits, followed by one zero word so that a sample is always read from two whole words.
// The packing lets a denser sampling (a shorter LF walk per located row) fit in the memory
// of a sparser 64-bit one: interval 8 at 33 bits takes 1.03x the bytes of interval 16 at 64.
//
// .ryhi (optional, docs/HIPLANE.md): the hi-plane, one bit per row. hi[row] is the high bit of
// the 2-bit DNA code (A=0 C=1 G=2 T=3) of the BWT character at that row, i.e. of
// T_DNA[SA[row] - 1] with T_DNA = F . rc(F) in bwa's layout; the $ row holds 0. The RY BWT
// holds the low bit, so the two give the DNA base before each suffix, in RY suffix order.
// Row r is bit (r % 64) of word r / 64; bits past n are 0. Exactly n/2 bits are set (G or T
// in F, plus C or A in F for rc(F)). The header ties the file to its .rybwt (seq_len, primary
// and blocks_hash() of the rank blocks) and to the .pac it was built from (pac_hash(): the RY
// index cannot tell two references apart that differ only by transitions, the hi-plane can),
// and carries blocks_hash() of its own words. Version kHiVersion; version 1 had no pac_hash.
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace brewery::ryfmt {

constexpr uint32_t kVersion = 1;          ///< .rybwt, and .rysa with 64-bit samples
constexpr uint32_t kSaPackedVersion = 2;  ///< .rysa with sa_bits(n)-bit samples
constexpr uint32_t kHiVersion = 2;  ///< .ryhi
constexpr char kBwtMagic[8] = {'B', 'R', 'W', 'R', 'Y', 'B', 'W', 'T'};
constexpr char kSaMagic[8] = {'B', 'R', 'W', 'R', 'Y', 'S', 'A', '\0'};
constexpr char kHiMagic[8] = {'B', 'R', 'W', 'R', 'Y', 'H', 'I', '\0'};

constexpr uint64_t kRowsPerBlock = 448;
constexpr uint64_t kWordsPerBlock = 8;
constexpr size_t kBlockBytes = kWordsPerBlock * sizeof(uint64_t);

struct BwtHeader {
    char magic[8];
    uint32_t version;
    uint32_t sa_intv;
    uint64_t seq_len;   // n = 2 * l_pac
    uint64_t primary;   // row of the $ symbol
    uint64_t l2[3];     // 0, #R, n
    uint64_t n_blocks;  // ceil((n + 1) / kRowsPerBlock)
};
static_assert(sizeof(BwtHeader) == 64, "the .rybwt header must fill one cache line");

struct SaHeader {
    char magic[8];
    uint32_t version;
    uint32_t sa_intv;
    uint64_t seq_len;
    uint64_t primary;
    uint64_t n_sa;     // n / sa_intv + 1
    uint64_t sa_bits;  // version 2: bits per sample (sa_bits(seq_len)); version 1: 0
    uint64_t reserved[2];
};
static_assert(sizeof(SaHeader) == 64, "the .rysa header is 64 bytes");

struct HiHeader {
    char magic[8];
    uint32_t version;
    uint32_t reserved0;
    uint64_t seq_len;
    uint64_t primary;
    uint64_t n_words;   // hi_words(seq_len)
    uint64_t bwt_hash;  // blocks_hash() of the rank blocks of the .rybwt it was built from
    uint64_t hi_hash;   // blocks_hash() of the n_words hi-plane words
    uint64_t pac_hash;  // pac_hash() of the .pac it was built from
};
static_assert(sizeof(HiHeader) == 64, "the .ryhi header is 64 bytes");

/// Hash of the l_pac bases of a .pac (bwa's layout, 4 bases per byte, the first in the high
/// bits); the bits past the last base are ignored.
inline uint64_t pac_hash(const uint8_t* pac, uint64_t l_pac) {
    const uint64_t n_bytes = (l_pac + 3) / 4;
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ l_pac;
    const auto mix = [&h](uint64_t w) {
        h ^= w;
        h = (h << 23 | h >> 41) * 0xff51afd7ed558ccdULL;
    };
    uint64_t i = 0;
    for (; i + 8 < n_bytes; i += 8) {  // the last 1-8 bytes go through the tail, which masks the last
        uint64_t w;
        std::memcpy(&w, pac + i, sizeof w);
        mix(w);
    }
    {
        uint8_t tail[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        std::memcpy(tail, pac + i, static_cast<size_t>(n_bytes - i));
        if (l_pac % 4) tail[n_bytes - i - 1] &= static_cast<uint8_t>(0xff << (8 - 2 * (l_pac % 4)));
        uint64_t w;
        std::memcpy(&w, tail, sizeof w);
        mix(w);
    }
    return h ^ (h >> 33);
}

constexpr uint64_t n_blocks(uint64_t seq_len) { return (seq_len + 1 + kRowsPerBlock - 1) / kRowsPerBlock; }
constexpr uint64_t n_sa(uint64_t seq_len, uint32_t sa_intv) { return seq_len / sa_intv + 1; }
/// Bits per packed SA sample: enough for every value 0..n.
constexpr uint32_t sa_bits(uint64_t seq_len) {
    uint32_t b = 1;
    while (b < 64 && (seq_len >> b) != 0) ++b;
    return b;
}
/// 64-bit words of n_sa packed samples of `bits` bits, plus the zero word after them.
constexpr uint64_t sa_packed_words(uint64_t n_sa, uint32_t bits) { return (n_sa * bits + 63) / 64 + 1; }
/// Sample i of a packed array (bits <= 64; bits = 64 reads plain uint64 samples).
inline uint64_t sa_sample(const uint64_t* words, uint32_t bits, uint64_t i) {
    const uint64_t bit = i * bits, w = bit >> 6;
    const unsigned sh = static_cast<unsigned>(bit & 63);
    uint64_t v = words[w] >> sh;
    if (sh + bits > 64) v |= words[w + 1] << (64 - sh);
    return bits == 64 ? v : v & ((uint64_t{1} << bits) - 1);
}
/// Writes sample i (bits < 64) into a zero-initialised packed array.
inline void sa_put(uint64_t* words, uint32_t bits, uint64_t i, uint64_t v) {
    const uint64_t bit = i * bits, w = bit >> 6;
    const unsigned sh = static_cast<unsigned>(bit & 63);
    words[w] |= v << sh;
    if (sh + bits > 64) words[w + 1] |= v >> (64 - sh);
}
constexpr uint64_t hi_words(uint64_t seq_len) { return (seq_len + 1 + 63) / 64; }
constexpr bool is_power_of_2(uint64_t x) { return x != 0 && (x & (x - 1)) == 0; }

/// Hash of an array of words (the rank blocks with their counts, or the hi-plane): it ties a
/// .ryhi to its .rybwt, since a rebuilt BWT of a reference of the same length almost surely
/// changes it, and detects corrupt hi-plane words.
inline uint64_t blocks_hash(const uint64_t* words, uint64_t n_words) {
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ n_words;
    for (uint64_t i = 0; i < n_words; ++i) {
        h ^= words[i];
        h = (h << 23 | h >> 41) * 0xff51afd7ed558ccdULL;
    }
    return h ^ (h >> 33);
}

inline const uint64_t* block_of(const uint64_t* blocks, uint64_t row) {
    return blocks + row / kRowsPerBlock * kWordsPerBlock;
}

/// One POPCNT instruction where the target has it (-mpopcnt, -march=x86-64-v2 or later,
/// BREWERY_NATIVE). Plain x86-64 lacks it, and there __builtin_popcountll is a call to
/// libgcc's __popcountdi2, several times slower than counting in registers.
inline uint64_t popcount64(uint64_t x) {
#if defined(__POPCNT__) || !defined(__x86_64__)
    return static_cast<uint64_t>(__builtin_popcountll(x));
#else
    x -= x >> 1 & 0x5555555555555555ULL;
    x = (x & 0x3333333333333333ULL) + (x >> 2 & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0f0f0f0f0f0f0f0fULL;
    return x * 0x0101010101010101ULL >> 56;
#endif
}

/// Prefix Y counts of a block's BWT words: pre[j] = Y symbols in words 1..j (pre[0] = 0).
/// Every word is counted: the word that holds a random row is random, and an early exit
/// would mispredict.
inline void block_prefix(const uint64_t* block, uint64_t pre[kWordsPerBlock]) {
    pre[0] = 0;
    for (uint64_t j = 1; j < kWordsPerBlock; ++j) pre[j] = pre[j - 1] + popcount64(block[j]);
}

/// Y symbols in the rows of `block` up to and including in-block row r (< kRowsPerBlock),
/// given its block_prefix, not counting the block's running count.
inline uint64_t block_ones_through(const uint64_t* block, const uint64_t pre[kWordsPerBlock], uint64_t r) {
    const uint64_t w = r >> 6;
    return pre[w] + popcount64(block[1 + w] & (~uint64_t{0} >> (63 - (r & 63))));
}

inline uint64_t block_ones_through(const uint64_t* block, uint64_t r) {
    uint64_t pre[kWordsPerBlock];
    block_prefix(block, pre);
    return block_ones_through(block, pre, r);
}

/// Y symbols in rows [0, row].
inline uint64_t ones_through(const uint64_t* blocks, uint64_t row) {
    const uint64_t* b = block_of(blocks, row);
    return b[0] + block_ones_through(b, row % kRowsPerBlock);
}

/// BWT symbol at `row` (0 for the $ row).
inline unsigned symbol_at(const uint64_t* blocks, uint64_t row) {
    return static_cast<unsigned>(block_of(blocks, row)[1 + row % kRowsPerBlock / 64] >> (row & 63) & 1);
}

/// The BWT bits of rows [64 w, 64 w + 64): kRowsPerBlock is a multiple of 64, so each such
/// word is one word of a block. w < n_row_words(n_blocks).
inline uint64_t bwt_word(const uint64_t* blocks, uint64_t w) {
    constexpr uint64_t kPerBlock = kRowsPerBlock / 64;
    return blocks[w / kPerBlock * kWordsPerBlock + 1 + w % kPerBlock];
}
constexpr uint64_t n_row_words(uint64_t n_blocks) { return n_blocks * (kRowsPerBlock / 64); }

/// 64 bits starting at bit `pos` of a bit array whose words are word(0..n_words-1): bit j is
/// bit pos + j; bits past the array read as 0.
template <class Word>
inline uint64_t bits_at(Word word, uint64_t n_words, uint64_t pos) {
    const uint64_t w = pos >> 6, o = pos & 63;
    const uint64_t lo = w < n_words ? word(w) : 0;
    if (o == 0) return lo;
    return lo >> o | (w + 1 < n_words ? word(w + 1) << (64 - o) : 0);
}

/// R symbols in rows [0, row], given the Y count over the same rows ($ is neither).
inline uint64_t zeros_through(uint64_t row, uint64_t ones, uint64_t primary) {
    return row + 1 - ones - (row >= primary);
}

/// LF(row) = L2[c] + occ(row, c) for c = BWT[row]; LF(primary) = 0 (bwt_invPsi).
/// SA[LF(row)] = SA[row] - 1 modulo n + 1.
inline uint64_t lf(const uint64_t* blocks, uint64_t primary, uint64_t l2_y, uint64_t row) {
    if (row == primary) return 0;
    const uint64_t* b = block_of(blocks, row);
    const uint64_t r = row % kRowsPerBlock;
    const uint64_t ones = b[0] + block_ones_through(b, r);
    return b[1 + r / 64] >> (row & 63) & 1 ? l2_y + ones : zeros_through(row, ones, primary);
}

}  // namespace brewery::ryfmt

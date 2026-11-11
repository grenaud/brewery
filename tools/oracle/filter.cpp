#include "filter.hpp"

#include <limits>

namespace oracle {
namespace {
constexpr uint64_t kSepWord = 0xAAAAAAAAAAAAAAAAULL;  // 32 separator symbols (binary 10)
}

RyIndex::RyIndex(const std::vector<Text>& texts) {
    for (const Text& t : texts) {
        starts_.push_back(total_);
        total_ += static_cast<int64_t>(t.seq.size()) + 1;
    }
    if (total_ >= static_cast<int64_t>(std::numeric_limits<uint32_t>::max()))
        fail("reference too large for the oracle (%lld symbols)", static_cast<long long>(total_));
    packed_.assign(static_cast<size_t>(total_ / 32 + 3), 0);
    auto put = [&](int64_t g, uint64_t sym) { packed_[static_cast<size_t>(g >> 5)] |= sym << (62 - 2 * (g & 31)); };
    int64_t g = 0;
    for (const Text& t : texts) {
        for (uint8_t c : t.seq) put(g++, c & 1);
        put(g++, 2);
    }
    for (int64_t k = g; k < static_cast<int64_t>(packed_.size()) * 32; ++k) put(k, 2);
    sa_.resize(static_cast<size_t>(total_));
    for (int64_t k = 0; k < total_; ++k) sa_[static_cast<size_t>(k)] = static_cast<uint32_t>(k);
    std::sort(sa_.begin(), sa_.end(), [&](uint32_t a, uint32_t b) { return suffix_less(a, b); });
}

uint64_t RyIndex::chunk(int64_t g) const {
    if (g >= total_) return kSepWord;
    const size_t w = static_cast<size_t>(g >> 5);
    const int sh = static_cast<int>(g & 31) * 2;
    if (sh == 0) return packed_[w];
    return (packed_[w] << sh) | (packed_[w + 1] >> (64 - sh));
}

bool RyIndex::suffix_less(int64_t a, int64_t b) const {
    // Past total_ every symbol is a separator; two distinct suffixes differ before both run
    // out (contigs are non-empty), so the final tie-break is never reached in practice.
    while (std::min(a, b) < total_) {
        const uint64_t ca = chunk(a), cb = chunk(b);
        if (ca != cb) return ca < cb;
        a += 32;
        b += 32;
    }
    return a > b;
}

int RyIndex::cmp_prefix(int64_t g, const std::vector<uint64_t>& pat, int len) const {
    for (int i = 0; i * 32 < len; ++i) {
        const int n = std::min(32, len - i * 32);
        const uint64_t mask = n == 32 ? ~0ULL : ~(~0ULL >> (2 * n));
        const uint64_t a = chunk(g + 32 * i) & mask, b = pat[static_cast<size_t>(i)] & mask;
        if (a != b) return a < b ? -1 : 1;
    }
    return 0;
}

void Myers::set_pattern(const uint8_t* read, int L, bool exact) {
    L_ = L;
    nw_ = (L + 63) / 64;
    last_bit_ = 1ULL << ((L - 1) % 64);
    peq_.assign(static_cast<size_t>(4 * nw_), 0);
    for (int i = 0; i < L; ++i) {
        const uint8_t b = read[i];
        for (int c = 0; c < 4; ++c) {
            bool match = b == c;
            if (!exact) match = match || (c == 1 && b == 3) || (c == 2 && b == 0);
            if (match) peq_[static_cast<size_t>(c * nw_ + i / 64)] |= 1ULL << (i % 64);
        }
    }
}

}  // namespace oracle

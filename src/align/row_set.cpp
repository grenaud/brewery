#include "align/row_set.hpp"

#include "index/ry_format.hpp"

#include <new>

#if defined(__x86_64__)
#include <immintrin.h>
#endif

namespace brewery::rowset {

namespace {

using ryfmt::popcount64;

/// PEXT in software: the bits of x at the set bits of m, packed from bit 0.
inline uint64_t soft_pext(uint64_t x, uint64_t m) {
    uint64_t r = 0;
    for (uint64_t b = 1; m; b <<= 1, m &= m - 1)
        if (x & m & (0 - m)) r |= b;
    return r;
}

}  // namespace

// The kernels for the build's target: hardware PEXT if the build already targets BMI2.
namespace portable {
#if defined(__BMI2__)
#define ROWSET_PEXT(x, m) _pext_u64(x, m)
#else
#define ROWSET_PEXT(x, m) soft_pext(x, m)
#endif
#include "align/row_set_kernel.inc"
#undef ROWSET_PEXT
}  // namespace portable

#if defined(__x86_64__) && !defined(__BMI2__)
#define BREWERY_ROWSET_DISPATCH 1
// The same kernels compiled for BMI2, chosen at run time (__builtin_cpu_supports).
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("bmi2"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("bmi2")
#endif
namespace bmi2 {
#define ROWSET_PEXT(x, m) _pext_u64(x, m)
#include "align/row_set_kernel.inc"
#undef ROWSET_PEXT
}  // namespace bmi2
#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
#endif

namespace {

using SplitFn = void (*)(const ParentBits&, const uint64_t*, int, ChildSpec*);

struct Kernels {
    SplitFn split = portable::split_dispatch;
    bool bmi2 = false;

    Kernels() {
#if defined(BREWERY_ROWSET_DISPATCH)
        if (__builtin_cpu_supports("bmi2")) {
            split = bmi2::split_dispatch;
            bmi2 = true;
        }
#elif defined(__BMI2__)
        bmi2 = true;
#endif
    }
};

const Kernels& kernels() {
    static const Kernels k;
    return k;
}

}  // namespace

void split(const ParentBits& pb, const uint64_t* parent, int planes, ChildSpec child[2]) {
    kernels().split(pb, parent, planes, child);
}

uint64_t filter(const uint64_t* in, uint64_t n, int planes, int thr, uint64_t* out) {
    return portable::filter_dispatch(in, n, planes, thr, out);
}

bool uses_bmi2() { return kernels().bmi2; }

void split_portable(const ParentBits& pb, const uint64_t* parent, int planes, ChildSpec child[2]) {
    portable::split_dispatch(pb, parent, planes, child);
}

int min_counter(const uint64_t* set, uint64_t n, int planes) {
    const uint64_t nw = words_for(n);
    const auto plane = [&](int p) { return set + (1 + static_cast<uint64_t>(p)) * nw; };
    // Most row sets have an alive row with counter 0: one pass decides that.
    uint64_t any = 0, zero = 0;
    for (uint64_t w = 0; w < nw; ++w) {
        uint64_t nz = 0;
        for (int p = 0; p < planes; ++p) nz |= plane(p)[w];
        any |= set[w];
        zero |= set[w] & ~nz;
    }
    if (zero || !any) return 0;
    // Otherwise fix the bits from the top: bit p of the minimum is 0 iff an alive row whose
    // higher bits equal the minimum's has bit p clear.
    int min = 0;
    for (int p = planes - 1; p >= 0; --p) {
        uint64_t clear = 0;
        for (uint64_t w = 0; w < nw && !clear; ++w) {
            uint64_t cand = set[w];
            for (int q = planes - 1; q > p; --q) cand &= min >> q & 1 ? plane(q)[w] : ~plane(q)[w];
            clear |= cand & ~plane(p)[w];
        }
        if (!clear) min |= 1 << p;
    }
    return min;
}

void subtract(uint64_t* set, uint64_t n, int planes, int v) {
    if (v == 0) return;
    const uint64_t nw = words_for(n);
    for (uint64_t w = 0; w < nw; ++w) {
        uint64_t borrow = 0;
        for (int p = 0; p < planes; ++p) {
            uint64_t& c = set[(1 + static_cast<uint64_t>(p)) * nw + w];
            const uint64_t b = v >> p & 1 ? ~uint64_t{0} : 0;
            const uint64_t d = c ^ b ^ borrow;
            borrow = (~c & (b | borrow)) | (b & borrow);
            c = d;
        }
    }
}

// ---- Arena ----------------------------------------------------------------------------

void Arena::reset(int planes, uint64_t cap_words) {
    // Give back the buffer of a rare huge search (as RySearcher::reset_queue does for the queue).
    constexpr uint64_t kKeep = uint64_t{1} << 20;
    const uint64_t cap = cap_words < Arena::kNone ? cap_words : Arena::kNone - 1;
    if (high_water_ > kKeep || cap != cap_) pool_.reset();
    planes_ = planes;
    cap_ = cap;
    top_ = 0;
    high_water_ = 0;
    live_ = 0;
    for (auto& f : free_) f.clear();
}

uint32_t Arena::alloc(uint64_t n) {
    const int c = size_class(n);
    std::vector<uint32_t>& f = free_[c];
    if (!f.empty()) {
        const uint32_t h = f.back();
        f.pop_back();
        ++live_;
        return h;
    }
    const uint64_t words = (1 + static_cast<uint64_t>(planes_)) << c;
    if (top_ + words > cap_) return kNone;
    if (!pool_) {
        // The whole cap at once, uninitialised: row sets are written before they are read, so
        // untouched words cost no memory, and handles and pointers never move.
        pool_.reset(new (std::nothrow) uint64_t[cap_]);
        if (!pool_) return kNone;
    }
    const auto h = static_cast<uint32_t>(top_);
    top_ += words;
    if (top_ > high_water_) high_water_ = top_;
    ++live_;
    return h;
}

void Arena::free(uint32_t handle, uint64_t n) {
    free_[size_class(n)].push_back(handle);
    --live_;
}

}  // namespace brewery::rowset

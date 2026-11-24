// Row sets for the search's row mode (ry_search.hpp, docs/HIPLANE.md): a subset of the rows of
// an RY interval [k, k + n) with a small counter per row, both held bit-parallel.
//
// Layout of a row set over n rows, nw = words_for(n) words per plane, in one block of
// (1 + planes) * nw words: the alive mask (bit j of word w = row k + 64 w + j), then the
// counter planes, plane p holding bit p of every row's counter (bit-sliced). Bits past n are 0
// in the alive mask; the counters of dead rows are undefined.
//
// LF keeps the order of the rows of an interval that carry the same BWT symbol, so the rows of
// the child interval for symbol c are the parent rows whose BWT symbol is c, in the same
// order: a child row set is the parent's compacted by PEXT with the selector of those rows
// (split()). The searcher supplies the selectors and the hi-plane bits of the parent rows
// (ParentBits).
//
// PEXT is BMI2. The kernels are compiled twice, for BMI2 and for any x86-64 / other target
// (a software PEXT), and the BMI2 version is chosen at run time when the CPU has it.
#pragma once

#include "index/ry_format.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace brewery::rowset {

/// Counter planes: counters hold 0 .. 2^kMaxPlanes - 1 (budgets up to 254, as RySearcher).
constexpr int kMaxPlanes = 8;

constexpr uint64_t words_for(uint64_t n) { return (n + 63) >> 6; }

inline uint64_t popcount(uint64_t x) { return ryfmt::popcount64(x); }

/// Counter planes needed for counters 0..max_value (0 planes for max_value 0: every
/// increment then overflows, i.e. kills the row).
constexpr int planes_for(int max_value) {
    int p = 0;
    while (p < kMaxPlanes && (1 << p) <= max_value) ++p;
    return p;
}

/// Row mode's classification of a hidden transition, in text orientation. The text base
/// t = (hi << 1) | c is the BWT character of a row (c its RY symbol), aligned to search-string
/// base b = S[i] with the same RY symbol (b & 1 == c): t != b is a transition. With damage
/// free (the default scoring) it is counted against the budget unless it is damage-compatible,
/// (t, b) = (C, T) or (G, A); that is, iff b is C or G. bwa_compat counts every transition.
/// The pair (t, b) is the (reference, read) pair of the verifier for a row in F and its
/// complement for a row in rc(F); {C->T, G->A} is closed under complementing both, so this is
/// the verifier's class (tests/unit/test_row_set.cpp proves it on both halves of T).
constexpr bool counts_transitions_at(uint8_t b, bool damage_free) { return !damage_free || b == 1 || b == 2; }

/// The selectors and hi-plane bits of the parent rows [k, k + n): sel[c][w] has bit j set iff
/// row k + 64 w + j has BWT symbol c (the $ row is in neither), hi[w] the hi-plane bits of the
/// same rows (may be null if no child counts transitions). Bits past n are 0 in sel.
struct ParentBits {
    const uint64_t* sel[2] = {nullptr, nullptr};
    const uint64_t* hi = nullptr;
    uint64_t n = 0;
};

/// One child of split(): the rows whose BWT symbol is its index.
struct ChildSpec {
    bool want = false;
    /// Add 1 to the counter of every row whose hi bit differs from hi_ref (all ones or zero),
    /// i.e. count a hidden transition (match child of a counted search base).
    bool count = false;
    uint64_t hi_ref = 0;
    /// Rows whose counter exceeds thr (>= 0) die, and so do rows whose counter overflows.
    int thr = 0;
    uint64_t* out = nullptr;  ///< block of the child row set: (1 + planes) * words_for(n) words
    uint64_t n = 0;           ///< child rows (the number of parent rows with this BWT symbol)
    uint64_t n_alive = 0;     ///< result: alive rows of the child
    bool zero = false;        ///< result: some alive row has counter 0 (min_counter() is 0)
};

/// Builds the wanted children of a parent row set. `parent` is its block (stride
/// words_for(pb.n)), or null for a fresh set: every row alive, counters 0.
void split(const ParentBits& pb, const uint64_t* parent, int planes, ChildSpec child[2]);

/// Copies the row set `in` (n rows) to `out` (may equal `in`), killing the rows whose counter
/// exceeds thr (>= 0); returns the alive rows.
uint64_t filter(const uint64_t* in, uint64_t n, int planes, int thr, uint64_t* out);

/// Smallest counter of the alive rows (0 if none is alive).
int min_counter(const uint64_t* set, uint64_t n, int planes);

/// Subtracts v (<= every alive counter) from every alive counter.
void subtract(uint64_t* set, uint64_t n, int planes, int v);

/// Whether split() uses the BMI2 PEXT instruction (else a software PEXT).
bool uses_bmi2();

/// split() with the kernels compiled for the build's target (software PEXT unless the build
/// targets BMI2), whatever the CPU; for tests.
void split_portable(const ParentBits& pb, const uint64_t* parent, int planes, ChildSpec child[2]);

/// Storage for the row sets of queued search entries: power-of-2 size classes with free lists
/// on one buffer of `cap_words` words, so that the row sets of one search never take more than
/// that. The buffer is allocated uninitialized on first use, so only the words actually used
/// become resident. alloc() returns kNone once the cap is reached (the searcher then keeps the
/// entry without rows, which is lossless). Handles and pointers stay valid until free() or
/// reset().
class Arena {
public:
    static constexpr uint32_t kNone = ~uint32_t{0};

    /// Frees every row set; planes is the counter width of the next search.
    void reset(int planes, uint64_t cap_words);
    uint32_t alloc(uint64_t n);
    void free(uint32_t handle, uint64_t n);
    uint64_t* get(uint32_t handle) { return pool_.get() + handle; }
    const uint64_t* get(uint32_t handle) const { return pool_.get() + handle; }

    uint64_t high_water() const { return high_water_; }  ///< words used at most since reset()
    uint64_t live() const { return live_; }              ///< row sets allocated and not freed

private:
    static int size_class(uint64_t n) {
        const uint64_t nw = words_for(n);
        return nw <= 1 ? 0 : 64 - __builtin_clzll(nw - 1);
    }

    std::unique_ptr<uint64_t[]> pool_;  ///< cap_ words once allocated
    uint64_t cap_ = 0;
    uint64_t top_ = 0;
    uint64_t high_water_ = 0;
    uint64_t live_ = 0;
    int planes_ = 0;
    std::vector<uint32_t> free_[40];
};

}  // namespace brewery::rowset

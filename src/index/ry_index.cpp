#include "index/ry_index.hpp"

#include "index/index_io.hpp"
#include "index/ry_format.hpp"
#include "util/error.hpp"

#include <sys/mman.h>
#include <sys/stat.h>

#include <cstdlib>
#include <algorithm>
#include <cstring>
#include <new>
#include <vector>

namespace brewery {

namespace {

struct FreeDeleter {
    void operator()(void* p) const noexcept { std::free(p); }
};

constexpr size_t kHugePage = size_t{2} << 20;

/// The rank blocks, one per cache line. The search reads them at random, so with 4 KB
/// pages most reads of a large index also miss the TLB: large arrays are 2 MB aligned
/// and offered to transparent huge pages (advisory; nothing changes where THP is off).
uint64_t* alloc_blocks(size_t bytes) {
    const size_t align = bytes >= kHugePage ? kHugePage : ryfmt::kBlockBytes;
    const size_t size = (bytes + align - 1) / align * align;
    void* p = std::aligned_alloc(align, size);
    if (!p) throw std::bad_alloc();
#ifdef MADV_HUGEPAGE
    if (align == kHugePage) madvise(p, size, MADV_HUGEPAGE);
#endif
    return static_cast<uint64_t*>(p);
}

void check_magic(const char (&magic)[8], const char (&expected)[8], const std::string& path, const char* kind) {
    if (std::memcmp(magic, expected, sizeof expected) != 0)
        fail("'%s' is not a BreWeRY %s file (build the index with 'brewery index')", path.c_str(), kind);
}

void check_magic(const char (&magic)[8], const char (&expected)[8], uint32_t version, const std::string& path,
                 const char* kind) {
    check_magic(magic, expected, path, kind);
    if (version != ryfmt::kVersion)
        fail("'%s' has format version %u, but this brewery reads version %u (rebuild the index with 'brewery index')",
             path.c_str(), version, ryfmt::kVersion);
}

bool file_exists(const std::string& path) {
    struct stat st {};
    return stat(path.c_str(), &st) == 0;
}

/// A word array read from an index file: allocated with alloc_blocks() (2 MB aligned and offered
/// to huge pages when large, as the search reads it at random) and not zero-filled first.
class WordBuf {
public:
    void allocate(size_t n_words) {
        p_.reset(alloc_blocks(std::max<size_t>(n_words, 1) * sizeof(uint64_t)));
        n_ = n_words;
    }
    uint64_t* data() { return p_.get(); }
    const uint64_t* data() const { return p_.get(); }
    size_t size() const { return n_; }
    bool empty() const { return n_ == 0; }
    uint64_t back() const { return p_.get()[n_ - 1]; }
    uint64_t operator[](size_t i) const { return p_.get()[i]; }
    const uint64_t* begin() const { return p_.get(); }
    const uint64_t* end() const { return p_.get() + n_; }

private:
    std::unique_ptr<uint64_t, FreeDeleter> p_;
    size_t n_ = 0;
};

}  // namespace

struct RyIndex::Impl {
    ryfmt::BwtHeader header{};
    std::unique_ptr<uint64_t, FreeDeleter> blocks;  // alloc_blocks()
    WordBuf sa;  // samples of sa_bits bits (ryfmt::sa_sample), then a zero word
    uint32_t sa_bits = 64;
    WordBuf hi;  // empty without a hi-plane
    uint64_t pac_hash = 0;     // the .ryhi's ryfmt::pac_hash() of its .pac

    void load_hi_plane(const std::string& path, const std::string& bwt_path);
};

/// <prefix>.ryhi (ry_format.hpp), checked against the .rybwt already loaded.
void RyIndex::Impl::load_hi_plane(const std::string& path, const std::string& bwt_path) {
    index_io::FilePtr f = index_io::open_read(path);
    const uint64_t size = index_io::file_size(f.get(), path);
    ryfmt::HiHeader h{};
    if (size < sizeof h) fail("'%s' is not a BreWeRY .ryhi file (too short)", path.c_str());
    index_io::read_exact(f.get(), &h, sizeof h, path);
    check_magic(h.magic, ryfmt::kHiMagic, path, ".ryhi");
    if (h.version != ryfmt::kHiVersion)
        fail("'%s' has format version %u, but this brewery reads version %u (rebuild it with 'brewery index "
             "--add-hi-plane')",
             path.c_str(), h.version, ryfmt::kHiVersion);
    const uint64_t n = header.seq_len;
    const uint64_t n_words = ryfmt::hi_words(n);
    if (h.seq_len != n || h.primary != header.primary || h.n_words != n_words ||
        h.bwt_hash != ryfmt::blocks_hash(blocks.get(), header.n_blocks * ryfmt::kWordsPerBlock))
        fail("'%s' does not belong to '%s' (rebuild it with 'brewery index --add-hi-plane')", path.c_str(),
             bwt_path.c_str());
    if (size != sizeof h + n_words * sizeof(uint64_t))
        fail("'%s' has %llu bytes, expected %llu (truncated or corrupt)", path.c_str(),
             static_cast<unsigned long long>(size), static_cast<unsigned long long>(sizeof h + n_words * sizeof(uint64_t)));
    hi.allocate(static_cast<size_t>(n_words));
    index_io::read_exact(f.get(), hi.data(), hi.size() * sizeof(uint64_t), path);
    uint64_t ones = 0;
    for (const uint64_t w : hi) ones += ryfmt::popcount64(w);
    const uint64_t tail = (n + 1) % 64;  // rows past n must be 0
    if (h.hi_hash != ryfmt::blocks_hash(hi.data(), hi.size()) || ones != n / 2 ||
        (tail != 0 && hi.back() >> tail != 0) || (hi[header.primary >> 6] >> (header.primary & 63) & 1))
        fail("'%s' is corrupt (rebuild it with 'brewery index --add-hi-plane')", path.c_str());
    pac_hash = h.pac_hash;
}

RyIndex::RyIndex(const std::string& prefix, bool load_hi_plane) {
    auto impl = std::make_shared<Impl>();
    ryfmt::BwtHeader& h = impl->header;

    const std::string bwt_path = prefix + ".rybwt";
    {
        index_io::FilePtr f = index_io::open_read(bwt_path);
        const uint64_t size = index_io::file_size(f.get(), bwt_path);
        if (size < sizeof h) fail("'%s' is not a BreWeRY .rybwt file (too short)", bwt_path.c_str());
        index_io::read_exact(f.get(), &h, sizeof h, bwt_path);
        check_magic(h.magic, ryfmt::kBwtMagic, h.version, bwt_path, ".rybwt");
        const uint64_t n = h.seq_len;
        if (n < 2 || n % 2 != 0 || h.primary > n || h.l2[0] != 0 || h.l2[1] != n / 2 || h.l2[2] != n ||
            !ryfmt::is_power_of_2(h.sa_intv) || h.n_blocks != ryfmt::n_blocks(n))
            fail("'%s' has an inconsistent header (corrupt file?)", bwt_path.c_str());
        const uint64_t expected = sizeof h + h.n_blocks * ryfmt::kBlockBytes;
        if (size != expected)
            fail("'%s' has %llu bytes, expected %llu (truncated or corrupt)", bwt_path.c_str(),
                 static_cast<unsigned long long>(size), static_cast<unsigned long long>(expected));
        const size_t bytes = static_cast<size_t>(h.n_blocks * ryfmt::kBlockBytes);
        impl->blocks.reset(alloc_blocks(bytes));
        index_io::read_exact(f.get(), impl->blocks.get(), bytes, bwt_path);
    }
    {
        // The running counts must agree with the bits; this also catches a corrupt body.
        const uint64_t* b = impl->blocks.get();
        uint64_t ones = 0;
        for (uint64_t i = 0; i < h.n_blocks; ++i, b += ryfmt::kWordsPerBlock) {
            if (b[0] != ones) fail("'%s' is corrupt (rank block %llu)", bwt_path.c_str(), static_cast<unsigned long long>(i));
            for (uint64_t w = 1; w < ryfmt::kWordsPerBlock; ++w) ones += ryfmt::popcount64(b[w]);
        }
        if (ones != h.seq_len - h.l2[1]) fail("'%s' is corrupt (symbol counts do not match L2)", bwt_path.c_str());
    }

    const std::string sa_path = prefix + ".rysa";
    {
        index_io::FilePtr f = index_io::open_read(sa_path);
        const uint64_t size = index_io::file_size(f.get(), sa_path);
        ryfmt::SaHeader sh{};
        if (size < sizeof sh) fail("'%s' is not a BreWeRY .rysa file (too short)", sa_path.c_str());
        index_io::read_exact(f.get(), &sh, sizeof sh, sa_path);
        check_magic(sh.magic, ryfmt::kSaMagic, sa_path, ".rysa");
        if (sh.version != ryfmt::kVersion && sh.version != ryfmt::kSaPackedVersion)
            fail("'%s' has format version %u, but this brewery reads versions %u and %u (rebuild the index with "
                 "'brewery index')",
                 sa_path.c_str(), sh.version, ryfmt::kVersion, ryfmt::kSaPackedVersion);
        // The .rybwt records the interval it was built with; `brewery index --resample-sa` changes both.
        if (sh.seq_len != h.seq_len || sh.primary != h.primary || sh.sa_intv != h.sa_intv)
            fail("'%s' does not belong to '%s' (rebuild the index)", sa_path.c_str(), bwt_path.c_str());
        const bool packed = sh.version == ryfmt::kSaPackedVersion;
        if (packed && sh.sa_bits != ryfmt::sa_bits(sh.seq_len))
            fail("'%s' has %llu-bit samples, expected %u (corrupt file?)", sa_path.c_str(),
                 static_cast<unsigned long long>(sh.sa_bits), ryfmt::sa_bits(sh.seq_len));
        const uint32_t bits = packed ? static_cast<uint32_t>(sh.sa_bits) : 64;
        // Version 1 holds n_sa words; the zero word after them is added in memory.
        const uint64_t file_words = packed ? ryfmt::sa_packed_words(sh.n_sa, bits) : sh.n_sa;
        const uint64_t expected_sa = sizeof sh + file_words * sizeof(uint64_t);
        if (sh.n_sa != ryfmt::n_sa(sh.seq_len, sh.sa_intv) || size != expected_sa)
            fail("'%s' has %llu bytes, expected %llu (truncated or corrupt)", sa_path.c_str(),
                 static_cast<unsigned long long>(size), static_cast<unsigned long long>(expected_sa));
        impl->sa.allocate(static_cast<size_t>(file_words + (packed ? 0 : 1)));
        index_io::read_exact(f.get(), impl->sa.data(), file_words * sizeof(uint64_t), sa_path);
        if (!packed) impl->sa.data()[file_words] = 0;  // the zero word after the samples
        else if (impl->sa.back() != 0) fail("'%s' is corrupt (no zero word after the samples)", sa_path.c_str());
        impl->sa_bits = bits;
        if (ryfmt::sa_sample(impl->sa.data(), bits, 0) != h.seq_len)
            fail("'%s' is corrupt (SA[0] is not n)", sa_path.c_str());
    }

    const std::string hi_path = prefix + ".ryhi";
    if (load_hi_plane && file_exists(hi_path)) impl->load_hi_plane(hi_path, bwt_path);

    blocks_ = impl->blocks.get();
    n_row_words_ = ryfmt::n_row_words(h.n_blocks);
    if (!impl->hi.empty()) {
        hi_ = impl->hi.data();
        n_hi_words_ = impl->hi.size();
    }
    sa_samples_ = impl->sa.data();
    sa_bits_ = impl->sa_bits;
    seq_len_ = h.seq_len;
    primary_ = h.primary;
    for (int c = 0; c < 3; ++c) l2_[c] = h.l2[c];
    sa_intv_ = h.sa_intv;
    impl_ = std::move(impl);
}

uint64_t RyIndex::hi_pac_hash() const { return impl_->pac_hash; }

uint64_t RyIndex::bwt_hash() const {
    return ryfmt::blocks_hash(blocks_, impl_->header.n_blocks * ryfmt::kWordsPerBlock);
}

uint64_t RyIndex::sa(uint64_t row) const {
    const uint64_t mask = sa_intv_ - 1;
    uint64_t steps = 0;
    for (; row & mask; ++steps) row = ryfmt::lf(blocks_, primary_, l2_[1], row);
    // SA[LF(k)] = SA[k] - 1 modulo n + 1 (the walk may pass through the $ row).
    const uint64_t v = ryfmt::sa_sample(sa_samples_, sa_bits_, row / sa_intv_) + steps;
    return v > seq_len_ ? v - (seq_len_ + 1) : v;
}

void RyIndex::sa_batch(const uint64_t* rows, size_t n, uint64_t* out) const {
    if (n == 1) {
        out[0] = sa(rows[0]);
        return;
    }
    const uint64_t mask = sa_intv_ - 1;
    struct Lane {
        uint64_t row, steps;
        size_t slot;
    };
    Lane lane[kLocateLanes];
    size_t n_live = 0, next = 0;
    const auto finish = [&](const Lane& l) {
        const uint64_t v = ryfmt::sa_sample(sa_samples_, sa_bits_, l.row / sa_intv_) + l.steps;
        out[l.slot] = v > seq_len_ ? v - (seq_len_ + 1) : v;
    };
    // A lane whose row is sampled finishes at once and takes the next row.
    const auto fill = [&](Lane& l) {
        while (next < n) {
            l = Lane{rows[next], 0, next};
            ++next;
            if (l.row & mask) {
                __builtin_prefetch(ryfmt::block_of(blocks_, l.row));
                return true;
            }
            finish(l);
        }
        return false;
    };
    while (n_live < kLocateLanes && fill(lane[n_live])) ++n_live;
    while (n_live > 0) {
        for (size_t i = 0; i < n_live;) {
            Lane& l = lane[i];
            l.row = ryfmt::lf(blocks_, primary_, l2_[1], l.row);
            ++l.steps;
            if (l.row & mask) {
                __builtin_prefetch(ryfmt::block_of(blocks_, l.row));
                ++i;
                continue;
            }
            finish(l);
            if (!fill(l)) l = lane[--n_live];  // the last lane takes this slot
            else ++i;
        }
    }
}

}  // namespace brewery

#include "index/reference.hpp"

#include "index/index_io.hpp"
#include "util/error.hpp"

#include <algorithm>
#include <cerrno>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace brewery {

namespace {

struct Hole {
    int64_t offset;
    int64_t len;
};

std::ifstream open_text(const std::string& path) {
    std::ifstream in(path);
    if (!in) fail("cannot open '%s': %s", path.c_str(), errno_message(errno).c_str());
    return in;
}

}  // namespace

struct Reference::Impl {
    int64_t l_pac = 0;
    std::vector<RefSeq> seqs;
    std::vector<int64_t> offsets;  // offsets[tid]; contigs are adjacent, so this is non-decreasing
    std::vector<Hole> holes;       // sorted and disjoint
    std::vector<uint8_t> pac;

    explicit Impl(const std::string& prefix) {
        read_ann(prefix + ".ann");
        read_amb(prefix + ".amb");
        read_pac(prefix + ".pac");
    }

    void read_ann(const std::string& path);
    void read_amb(const std::string& path);
    void read_pac(const std::string& path);
};

/// .ann: "l_pac n_seqs seed", then per contig "gi name[ anno]" and "offset len n_ambs" (bntseq.c:71-84).
void Reference::Impl::read_ann(const std::string& path) {
    std::ifstream in = open_text(path);
    std::string line;
    long long file_l_pac = 0;
    int n_seqs = 0;
    unsigned seed = 0;
    if (!std::getline(in, line) || !(std::istringstream(line) >> file_l_pac >> n_seqs >> seed))
        fail("'%s': malformed bwa .ann header (expected 'l_pac n_seqs seed')", path.c_str());
    if (file_l_pac <= 0 || n_seqs <= 0) fail("'%s': the reference contains no sequence", path.c_str());
    l_pac = file_l_pac;
    seqs.reserve(static_cast<size_t>(n_seqs));
    offsets.reserve(static_cast<size_t>(n_seqs));
    int64_t expected_offset = 0;
    for (int i = 0; i < n_seqs; ++i) {
        RefSeq seq;
        long long gi = 0, offset = 0, len = 0, n_ambs = 0;
        if (!std::getline(in, line) || !(std::istringstream(line) >> gi >> seq.name))
            fail("'%s': malformed name line for sequence %d", path.c_str(), i + 1);
        if (!std::getline(in, line) || !(std::istringstream(line) >> offset >> len >> n_ambs))
            fail("'%s': malformed 'offset length n_ambs' line for sequence %d (%s)", path.c_str(), i + 1,
                 seq.name.c_str());
        if (offset != expected_offset || len < 0 || offset + len > file_l_pac)
            fail("'%s': sequence %s has offset %lld and length %lld, inconsistent with the other sequences "
                 "and l_pac = %lld",
                 path.c_str(), seq.name.c_str(), offset, len, file_l_pac);
        expected_offset = offset + len;
        seq.length = len;
        offsets.push_back(offset);
        seqs.push_back(std::move(seq));
    }
    if (expected_offset != l_pac)
        fail("'%s': the sequence lengths add up to %lld, not l_pac = %lld", path.c_str(),
             static_cast<long long>(expected_offset), file_l_pac);
}

/// .amb: "l_pac n_seqs n_holes", then "offset len char" per run of one ambiguity character.
void Reference::Impl::read_amb(const std::string& path) {
    std::ifstream in = open_text(path);
    std::string line;
    long long file_l_pac = 0, n_holes = 0;
    int n_seqs = 0;
    if (!std::getline(in, line) || !(std::istringstream(line) >> file_l_pac >> n_seqs >> n_holes) || n_holes < 0)
        fail("'%s': malformed bwa .amb header (expected 'l_pac n_seqs n_holes')", path.c_str());
    if (file_l_pac != l_pac || n_seqs != static_cast<int>(seqs.size()))
        fail("'%s' does not match the .ann file (l_pac %lld vs %lld, %d vs %zu sequences)", path.c_str(), file_l_pac,
             static_cast<long long>(l_pac), n_seqs, seqs.size());
    holes.reserve(static_cast<size_t>(std::min<long long>(n_holes, 1 << 20)));
    int64_t prev_end = 0;
    for (long long i = 0; i < n_holes; ++i) {
        long long offset = 0, len = 0;
        char amb = 0;
        if (!std::getline(in, line) || !(std::istringstream(line) >> offset >> len >> amb))
            fail("'%s': malformed hole %lld (expected 'offset length char')", path.c_str(), i + 1);
        if (offset < prev_end || len <= 0 || offset + len > l_pac)
            fail("'%s': hole %lld [%lld, %lld) is out of order or outside the reference", path.c_str(), i + 1, offset,
                 offset + len);
        prev_end = offset + len;
        holes.push_back({offset, len});
    }
}

/// .pac: 4 bases per byte, then a 0 byte if l_pac % 4 == 0, then the byte l_pac % 4 (bntseq.c:309-318).
void Reference::Impl::read_pac(const std::string& path) {
    index_io::FilePtr f = index_io::open_read(path);
    const uint64_t n = static_cast<uint64_t>(l_pac);
    const uint64_t expected = n / 4 + 2;
    const uint64_t size = index_io::file_size(f.get(), path);
    if (size != expected)
        fail("'%s' has %llu bytes; the .ann file (l_pac %llu) implies %llu", path.c_str(),
             static_cast<unsigned long long>(size), static_cast<unsigned long long>(n),
             static_cast<unsigned long long>(expected));
    pac.resize(size);
    index_io::read_exact(f.get(), pac.data(), pac.size(), path);
    if (pac.back() != n % 4) fail("'%s': the trailing length byte does not match the .ann file", path.c_str());
    pac.resize((n + 3) / 4);
    pac.resize(pac.size() + kPacPad, 0);  // word32() reads up to 9 bytes past a position's byte
    pac.shrink_to_fit();
}

Reference::Reference(const std::string& prefix) {
    std::shared_ptr<const Impl> impl = std::make_shared<Impl>(prefix);
    pac_ = impl->pac.data();
    l_pac_ = impl->l_pac;
    impl_ = std::move(impl);
}

const std::vector<RefSeq>& Reference::seqs() const { return impl_->seqs; }

int64_t Reference::offset(int tid) const { return impl_->offsets.at(static_cast<size_t>(tid)); }

int Reference::tid_of(int64_t pos) const {
    if (pos < 0 || pos >= l_pac_) return -1;
    // The last contig starting at or before pos. An empty contig shares its successor's
    // offset and precedes it, so it is never chosen (as in bns_pos2rid).
    const auto& off = impl_->offsets;
    return static_cast<int>(std::upper_bound(off.begin(), off.end(), pos) - off.begin()) - 1;
}

void Reference::fetch(int64_t beg, int64_t end, uint8_t* out) const {
    if (beg < 0 || beg > end || end > l_pac_)
        throw std::out_of_range(strprintf("Reference::fetch(%lld, %lld) outside [0, %lld]", static_cast<long long>(beg),
                                          static_cast<long long>(end), static_cast<long long>(l_pac_)));
    int64_t i = beg;
    for (; i < end && (i & 3) != 0; ++i) *out++ = at(i);
    for (; i + 4 <= end; i += 4) {
        const uint8_t b = pac_[i >> 2];
        out[0] = b >> 6;
        out[1] = b >> 4 & 3;
        out[2] = b >> 2 & 3;
        out[3] = b & 3;
        out += 4;
    }
    for (; i < end; ++i) *out++ = at(i);
}

int64_t Reference::count_ambiguous(int64_t beg, int64_t len) const {
    if (len <= 0) return 0;
    const int64_t end = beg + len;
    const auto& holes = impl_->holes;
    auto it = std::upper_bound(holes.begin(), holes.end(), beg,
                               [](int64_t pos, const Hole& h) { return pos < h.offset + h.len; });
    int64_t n = 0;
    for (; it != holes.end() && it->offset < end; ++it) n += std::min(end, it->offset + it->len) - std::max(beg, it->offset);
    return n;
}

bool Reference::sa_to_fwd(uint64_t sa_pos, int64_t ref_len, int64_t& fwd_pos, bool& reverse) const {
    if (ref_len <= 0) return false;
    const uint64_t l_pac = static_cast<uint64_t>(l_pac_);
    if (sa_pos < l_pac && l_pac < sa_pos + static_cast<uint64_t>(ref_len)) return false;
    if (sa_pos >= l_pac) {
        // S = revcomp(read) matched rc(F), so the read matches F. bns_depos gives the
        // forward position of the hit's last base; bwa clamps the first base at 0.
        const int64_t last = static_cast<int64_t>(2 * l_pac - 1 - sa_pos);
        fwd_pos = last + 1 < ref_len ? 0 : last - ref_len + 1;
        reverse = false;
    } else {
        fwd_pos = static_cast<int64_t>(sa_pos);
        reverse = true;
    }
    return true;
}

bool Reference::within_one_contig(int64_t fwd_pos, int64_t ref_len) const {
    if (ref_len <= 0 || fwd_pos < 0 || fwd_pos + ref_len > l_pac_) return false;
    const auto tid = static_cast<size_t>(tid_of(fwd_pos));
    return fwd_pos + ref_len <= impl_->offsets[tid] + impl_->seqs[tid].length;
}

}  // namespace brewery

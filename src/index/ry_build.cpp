// build_index(): FASTA -> bwa .pac/.ann/.amb -> RY text -> BWT (bwa's is or bwt_gen)
// -> rank blocks (.rybwt) -> row-sampled SA (.rysa) and the hi-plane (.ryhi).
//
// bwa does the heavy lifting, unchanged: bns_fasta2bntseq packs the FASTA (so .pac/.ann/.amb
// are byte-identical to `bwa index`), and is_bwt / bwt_gen build the BWT of the RY text, a
// {0,1} text (spec §1.7). is_bwt runs on the text in memory, as bwt_pac2bwt would; bwt_gen
// reads it from a file in bwa's 2-bit .pac packing. BreWeRY re-encodes the BWT in its 1-bit
// layout (ry_format.hpp), frees bwa's copy, and samples the SA by walking LF over the 1-bit
// blocks: that is bwt_cal_sa's walk without bwa's 4-bit Occ layout, so for hg38 the peak
// after bwt_gen is about 2.4 GB (BWT + rank blocks, then rank blocks + SA samples) instead
// of about 4.6 GB for bwt_bwtupdate_core + bwt_cal_sa. The same walk writes the hi-plane
// (ry_format.hpp): it visits the text positions in descending order, so the DNA .pac is read
// sequentially from disk (forward for the rc(F) half, then backward for F) and adds only the
// hi-plane itself (n / 8 bytes) to the peak. add_hi_plane() repeats that walk on an existing
// index.
#include "index/ry_index.hpp"

#include "index/index_io.hpp"
#include "index/reference.hpp"
#include "index/ry_format.hpp"
#include "util/error.hpp"
#include "util/log.hpp"
#include "util/timer.hpp"

#include "bntseq.h"
#include "bwt.h"

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

extern "C" {
// deps/bwa/is.c, declared in no header: overwrites T[0, n) with the BWT of T$ minus the $
// and returns the row of $ (primary), or a negative value on failure.
int is_bwt(unsigned char* T, int n);
}

namespace brewery {

namespace {

/// bwa_idx_build switches to bwtsw once its fwd+rev text exceeds 50,000,000 bases. The RY
/// text has the same length; is.c needs about 5 bytes per symbol (250 MB there) and is
/// faster, bwt_gen needs far less memory on large texts.
constexpr uint64_t kAutoBwtswAbove = 50000000;
/// is.c indexes the n + 1 suffixes with int.
constexpr uint64_t kIsMaxLength = static_cast<uint64_t>(INT_MAX) - 1;
/// bwt_gen cannot build short texts: it crashes or never finishes on some texts of a few
/// dozen symbols (bwa warns that bwtsw "does not work for short genomes").
constexpr uint64_t kBwtswMinLength = 1024;
/// bwt_gen needs at least one 16-symbol word per block; tiny blocks only make it slow.
constexpr int64_t kBwtswMinBlock = 1024;
/// bwa keeps file names in 1024-byte buffers.
constexpr size_t kMaxPrefixLength = 960;

struct BwtDeleter {
    void operator()(bwt_t* b) const noexcept { bwt_destroy(b); }
};
using BwtPtr = std::unique_ptr<bwt_t, BwtDeleter>;

struct GzCloser {
    void operator()(gzFile_s* f) const noexcept { gzclose(f); }
};
using GzPtr = std::unique_ptr<gzFile_s, GzCloser>;

constexpr const char* kOutputExts[] = {".pac", ".ann", ".amb", ".rybwt", ".rysa"};
constexpr const char kHiExt[] = ".ryhi";          // optional (IndexBuildOptions::hi_plane)
constexpr const char kRyPacExt[] = ".rypac";      // the RY text for the BWT builders
constexpr const char kBwtgenExt[] = ".rybwtgen";  // bwt_gen's output, read back with bwt_restore_bwt
constexpr const char kStdinExt[] = ".rystdin";    // standard input, spooled so that it can be checked

void remove_existing(const std::string& path);

/// The index is written under a temporary prefix and renamed into place once every file
/// is complete, so a failed build leaves neither partial files nor a mix of old and new ones.
class StagedIndex {
public:
    explicit StagedIndex(std::string prefix)
        : prefix_(std::move(prefix)), tmp_prefix_(prefix_ + ".brewery-tmp" + std::to_string(getpid())) {}
    ~StagedIndex() {
        for (const char* ext : kOutputExts) std::remove(tmp(ext).c_str());
        std::remove(tmp(kHiExt).c_str());
        std::remove(tmp(kRyPacExt).c_str());
        std::remove(tmp(kBwtgenExt).c_str());
        std::remove(tmp(kStdinExt).c_str());
    }
    StagedIndex(const StagedIndex&) = delete;
    StagedIndex& operator=(const StagedIndex&) = delete;

    const std::string& tmp_prefix() const { return tmp_prefix_; }
    std::string tmp(const char* ext) const { return tmp_prefix_ + ext; }

    /// bwa's file helpers exit() when they cannot create a file; check up front so that an
    /// unwritable prefix is reported as an Error.
    void check_writable() const {
        const std::string probe = tmp(".pac");
        std::FILE* f = std::fopen(probe.c_str(), "wb");
        if (!f) fail("cannot write the index files '%s.*': %s", prefix_.c_str(), errno_message(errno).c_str());
        std::fclose(f);
    }

    /// Without a new hi-plane an old <prefix>.ryhi is removed: it belongs to the old BWT.
    void commit(bool with_hi_plane) const {
        for (const char* ext : kOutputExts) rename_into_place(ext);
        if (with_hi_plane)
            rename_into_place(kHiExt);
        else
            remove_existing(prefix_ + kHiExt);
    }

private:
    void rename_into_place(const char* ext) const {
        if (std::rename(tmp(ext).c_str(), (prefix_ + ext).c_str()) != 0)
            fail("cannot rename '%s' to '%s': %s", tmp(ext).c_str(), (prefix_ + ext).c_str(),
                 errno_message(errno).c_str());
    }

    std::string prefix_;
    std::string tmp_prefix_;
};

void remove_existing(const std::string& path) {
    if (std::remove(path.c_str()) != 0 && errno != ENOENT)
        fail("cannot remove '%s': %s", path.c_str(), errno_message(errno).c_str());
}

void check_options(const IndexBuildOptions& opt) {
    if (opt.algorithm != "auto" && opt.algorithm != "is" && opt.algorithm != "bwtsw")
        fail("unknown BWT construction algorithm '%s' (expected auto, is or bwtsw)", opt.algorithm.c_str());
    if (opt.sa_interval != 0 && (!ryfmt::is_power_of_2(opt.sa_interval) || opt.sa_interval > (1u << 30)))
        fail("the SA sampling interval must be a power of 2 up to 2^30 (or 0 for auto), not %u", opt.sa_interval);
    if (opt.block_size < kBwtswMinBlock || opt.block_size > INT_MAX)
        fail("the bwtsw block size must be in [%lld, %d], not %lld", static_cast<long long>(kBwtswMinBlock), INT_MAX,
             static_cast<long long>(opt.block_size));
}

GzPtr open_fasta(const std::string& path) {
    gzFile fp = nullptr;
    errno = 0;
    if (path == "-") {
        const int fd = dup(STDIN_FILENO);
        if (fd >= 0 && !(fp = gzdopen(fd, "r"))) close(fd);
    } else {
        struct stat st {};
        if (stat(path.c_str(), &st) != 0) fail("cannot open '%s': %s", path.c_str(), errno_message(errno).c_str());
        if (S_ISDIR(st.st_mode)) fail("'%s' is a directory, not a FASTA file", path.c_str());
        fp = gzopen(path.c_str(), "r");
    }
    if (!fp) fail("cannot open '%s': %s", path.c_str(), errno ? errno_message(errno).c_str() : "out of memory");
    return GzPtr(fp);
}

/// Copies `input` ("-" for standard input; otherwise a pipe, FIFO or device that can be read only once) to `path`.
void spool_input(const std::string& input, const std::string& path) {
    const int fd = input == "-" ? STDIN_FILENO : open(input.c_str(), O_RDONLY);
    if (fd < 0) fail("cannot open '%s': %s", input.c_str(), errno_message(errno).c_str());
    struct FdCloser {
        int fd;
        ~FdCloser() { if (fd != STDIN_FILENO) close(fd); }
    } closer{fd};
    std::FILE* out = std::fopen(path.c_str(), "wb");
    if (!out) fail("cannot write '%s': %s", path.c_str(), errno_message(errno).c_str());
    std::vector<char> buf(1 << 20);
    for (;;) {
        const ssize_t n = read(fd, buf.data(), buf.size());
        if (n == 0) break;
        if (n < 0) {
            if (errno == EINTR) continue;
            const std::string why = errno_message(errno);
            std::fclose(out);
            fail("error reading '%s': %s", input.c_str(), why.c_str());
        }
        if (std::fwrite(buf.data(), 1, static_cast<size_t>(n), out) != static_cast<size_t>(n)) {
            const std::string why = errno_message(errno);
            std::fclose(out);
            fail("cannot write '%s': %s", path.c_str(), why.c_str());
        }
    }
    if (std::fclose(out) != 0) fail("cannot write '%s': %s", path.c_str(), errno_message(errno).c_str());
}

/// Why a gzip file cannot be read to its end, or an empty string if it can (or is not gzip).
/// gzread() is no use for this: since zlib 1.3.2 it forgets the "unexpected end of file" error of
/// a truncated stream, so gzerror() reports nothing afterwards and the index would be built
/// from the part before the cut. This inflates the whole file once and requires every member
/// to end with its trailer (concatenated members, as bgzip writes them, are fine; like zlib,
/// it ignores what follows the last member unless that starts with a gzip magic byte).
std::string gzip_problem(const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return "";  // gzopen() reports it
    std::vector<unsigned char> in(1 << 16), out(1 << 16);
    z_stream zs{};
    bool in_member = false, done = false;
    std::string problem;
    while (!done && problem.empty()) {
        const size_t n = std::fread(in.data(), 1, in.size(), f);
        if (n == 0) {
            if (std::ferror(f)) problem = errno_message(errno);
            else if (in_member) problem = "unexpected end of file";
            break;
        }
        const unsigned char* p = in.data();
        size_t left = n;
        while (left > 0 && !done && problem.empty()) {
            if (!in_member) {
                if (p[0] != 0x1f) {  // plain text, or trailing data after the last member
                    done = true;
                    break;
                }
                zs = z_stream{};
                if (inflateInit2(&zs, 15 + 16) != Z_OK) {
                    problem = "cannot initialize zlib";
                    break;
                }
                in_member = true;
            }
            zs.next_in = const_cast<unsigned char*>(p);
            zs.avail_in = static_cast<uInt>(left);
            int rc;
            do {
                zs.next_out = out.data();
                zs.avail_out = static_cast<uInt>(out.size());
                rc = inflate(&zs, Z_NO_FLUSH);
            } while (rc == Z_OK && zs.avail_out == 0);
            p += left - zs.avail_in;
            left = zs.avail_in;
            if (rc == Z_STREAM_END) {
                inflateEnd(&zs);
                in_member = false;
            } else if (rc == Z_OK || rc == Z_BUF_ERROR) {
                left = 0;  // all of the chunk is consumed; the member goes on in the next one
            } else if (rc == Z_DATA_ERROR && zs.msg && std::strcmp(zs.msg, "incorrect header check") == 0) {
                done = true;  // no 1f 8b magic: plain text, or trailing data after the last member (as gzread)
            } else {
                problem = zs.msg ? zs.msg : "corrupt gzip data";
            }
        }
    }
    if (in_member) inflateEnd(&zs);
    std::fclose(f);
    return problem;
}

/// FASTA -> <prefix>.pac/.ann/.amb via bwa; returns l_pac. bwa's reader treats a truncated gzip
/// stream as the end of the file (or exits on a corrupt one), so the file is checked beforehand
/// by gzip_problem(). Input that can be read only once (standard input, a pipe, a FIFO) is first
/// copied to a temporary file for that. Only an I/O error, or a file that changes between the
/// check and the read, can still reach bwa's own error handling.
int64_t pack_fasta(const std::string& fasta, const std::string& prefix) {
    std::string source = fasta;
    bool spool = fasta == "-";
    if (!spool) {
        struct stat st {};
        if (stat(fasta.c_str(), &st) != 0) fail("cannot open '%s': %s", fasta.c_str(), errno_message(errno).c_str());
        if (S_ISDIR(st.st_mode)) fail("'%s' is a directory, not a FASTA file", fasta.c_str());
        spool = !S_ISREG(st.st_mode);  // <(...), /dev/stdin, a FIFO: gzip_problem() would consume it
    }
    if (spool) {
        source = prefix + kStdinExt;
        spool_input(fasta, source);
    }
    const std::string problem = gzip_problem(source);
    if (!problem.empty()) fail("error reading '%s': %s", fasta.c_str(), problem.c_str());
    GzPtr fp = open_fasta(source);
    const int64_t l_pac = bns_fasta2bntseq(fp.get(), prefix.c_str(), 1);
    int z_err = Z_OK;
    std::string z_msg = gzerror(fp.get(), &z_err);
    if (z_err != Z_OK && z_err != Z_STREAM_END) {
        if (z_err == Z_ERRNO) z_msg = errno_message(errno);
        if (z_msg.compare(0, source.size() + 2, source + ": ") == 0) z_msg.erase(0, source.size() + 2);  // zlib prefixes the path
        fail("error reading '%s': %s", fasta.c_str(), z_msg.c_str());
    }
    if (l_pac == 0) fail("'%s' contains no sequence (expected FASTA, optionally gzipped)", fasta.c_str());
    if (source != fasta) std::remove(source.c_str());
    return l_pac;
}

void log_reference_summary(const Reference& ref) {
    std::unordered_set<std::string> names;
    for (const RefSeq& s : ref.seqs()) {
        if (s.length == 0) log_warning("sequence '%s' is empty; it is kept, as bwa does", s.name.c_str());
        if (!names.insert(s.name).second) log_warning("sequence name '%s' occurs more than once", s.name.c_str());
    }
    log_info("packed %zu sequence%s, %lld bp, %lld ambiguous bases replaced by random bases", ref.seqs().size(),
             ref.seqs().size() == 1 ? "" : "s", static_cast<long long>(ref.l_pac()),
             static_cast<long long>(ref.count_ambiguous(0, ref.l_pac())));
}

/// Symbol p of T = RY(F) . RYrc(RY(F)), n = 2 * l_pac symbols 0/1.
unsigned ry_symbol(const Reference& ref, uint64_t p) {
    const uint64_t l_pac = static_cast<uint64_t>(ref.l_pac());
    if (p < l_pac) return ref.at(static_cast<int64_t>(p)) & 1u;
    // rc(F)[p - l_pac] is the complement of F[2 * l_pac - 1 - p]; complement flips RY.
    return (ref.at(static_cast<int64_t>(2 * l_pac - 1 - p)) & 1u) ^ 1u;
}

/// Writes T in bwa's .pac format, which is what bwt_gen reads.
void write_ry_pac(const Reference& ref, const std::string& path) {
    const uint64_t l_pac = static_cast<uint64_t>(ref.l_pac());
    const uint64_t n = 2 * l_pac;
    const uint8_t* pac = ref.pac();

    index_io::OutputFile out(path);
    std::vector<uint8_t> buf;
    buf.reserve(1 << 20);
    const uint64_t n_bytes = (n + 3) / 4;
    for (uint64_t b = 0; b < n_bytes; ++b) {
        uint8_t byte = 0;
        if (4 * b + 4 <= l_pac) {
            byte = pac[b] & 0x55;  // four forward bases: keep the low (RY) bit of each 2-bit code
        } else {
            for (uint64_t j = 0; j < 4 && 4 * b + j < n; ++j)
                byte |= static_cast<uint8_t>(ry_symbol(ref, 4 * b + j) << ((3 - j) << 1));
        }
        buf.push_back(byte);
        if (buf.size() == buf.capacity()) {
            out.write(buf.data(), buf.size());
            buf.clear();
        }
    }
    if (n % 4 == 0) buf.push_back(0);
    buf.push_back(static_cast<uint8_t>(n % 4));
    out.write(buf.data(), buf.size());
    out.close();
}

/// The in-memory .rybwt: header and rank blocks.
struct RyBwt {
    ryfmt::BwtHeader header{};
    std::vector<uint64_t> blocks;
};

/// Rank blocks from B0, the BWT with the $ removed (n symbols), read through b0(k).
template <typename B0>
RyBwt make_rybwt(uint64_t n, uint64_t primary, uint32_t sa_intv, B0 b0) {
    using ryfmt::kRowsPerBlock;
    using ryfmt::kWordsPerBlock;
    RyBwt ry;
    ryfmt::BwtHeader& h = ry.header;
    std::memcpy(h.magic, ryfmt::kBwtMagic, sizeof h.magic);
    h.version = ryfmt::kVersion;
    h.sa_intv = sa_intv;
    h.seq_len = n;
    h.primary = primary;
    h.l2[0] = 0;
    h.l2[1] = n / 2;  // T is closed under RY reverse complement
    h.l2[2] = n;
    h.n_blocks = ryfmt::n_blocks(n);

    ry.blocks.assign(h.n_blocks * kWordsPerBlock, 0);
    uint64_t ones = 0;
    for (uint64_t b = 0; b < h.n_blocks; ++b) {
        uint64_t* block = &ry.blocks[b * kWordsPerBlock];
        block[0] = ones;
        for (uint64_t w = 1; w < kWordsPerBlock; ++w) {
            const uint64_t first = b * kRowsPerBlock + (w - 1) * 64;
            uint64_t bits = 0;
            for (uint64_t j = 0; j < 64 && first + j <= n; ++j) {
                const uint64_t row = first + j;
                if (row == primary) continue;  // B0 omits the $ row; it stays 0 here
                bits |= static_cast<uint64_t>(b0(row - (row > primary)) & 1) << j;
            }
            block[w] = bits;
            ones += ryfmt::popcount64(bits);
        }
    }
    if (ones != n - h.l2[1]) throw std::logic_error("make_rybwt: the BWT has the wrong number of Y symbols");
    return ry;
}

/// T with one byte per symbol, for is_bwt.
std::vector<uint8_t> ry_text_bytes(const Reference& ref) {
    const uint64_t n = 2 * static_cast<uint64_t>(ref.l_pac());
    std::vector<uint8_t> text(n + 1);  // bwt_pac2bwt also allocates n + 1
    for (uint64_t p = 0; p < n; ++p) text[p] = static_cast<uint8_t>(ry_symbol(ref, p));
    return text;
}

/// SA-IS (is.c) on the RY text in memory: about 5 bytes per symbol in all.
RyBwt bwt_is(std::vector<uint8_t> text, uint32_t sa_intv) {
    const uint64_t n = text.size() - 1;
    const int primary = is_bwt(text.data(), static_cast<int>(n));
    if (primary < 0) throw std::logic_error("is_bwt failed");
    return make_rybwt(n, static_cast<uint64_t>(primary), sa_intv, [&](uint64_t k) { return text[k]; });
}

/// bwt_gen (BWT-SW) on the RY text in a .pac file (write_ry_pac); its BWT is read back with
/// bwt_restore_bwt (bwa's B0, 16 symbols per uint32 word, first symbol in the high bits).
RyBwt bwt_bwtsw(const std::string& ry_pac, const std::string& out, uint64_t n, int block_size, uint32_t sa_intv) {
    bwt_bwtgen2(ry_pac.c_str(), out.c_str(), block_size);
    std::remove(ry_pac.c_str());
    BwtPtr bwt(bwt_restore_bwt(out.c_str()));
    std::remove(out.c_str());
    if (!bwt || bwt->seq_len != n || bwt->primary > n || bwt->L2[1] != n / 2 || bwt->L2[2] != n || bwt->L2[4] != n)
        throw std::logic_error("bwt_gen returned an inconsistent BWT");
    const uint32_t* b0 = bwt->bwt;
    return make_rybwt(n, bwt->primary, sa_intv, [b0](uint64_t k) { return b0[k >> 4] >> ((~k & 15) << 1) & 3; });
}

void write_rybwt(const RyBwt& ry, const std::string& path) {
    index_io::OutputFile out(path);
    out.write(&ry.header, sizeof ry.header);
    out.write(ry.blocks.data(), ry.blocks.size() * sizeof(uint64_t));
    out.close();
}

/// The DNA text T_DNA = F . rc(F) read from <prefix>.pac in the order of an LF walk (text
/// positions n-1, n-2, ..., 0): the rc(F) half reads F forward, the F half reads it backward.
/// One chunk of the file is in memory at a time, so the walk adds no copy of the reference to
/// the peak (0.8 GB for hg38).
class PacWalker {
public:
    PacWalker(const std::string& pac_path, uint64_t l_pac)
        : path_(pac_path), file_(index_io::open_read(pac_path)), l_pac_(l_pac), buf_(kChunkBytes) {
        const uint64_t need = (l_pac + 3) / 4;
        const uint64_t size = index_io::file_size(file_.get(), path_);
        if (size < need)
            fail("'%s' has %llu bytes, expected at least %llu (truncated?)", path_.c_str(),
                 static_cast<unsigned long long>(size), static_cast<unsigned long long>(need));
    }

    /// T_DNA[q], 2-bit code; q < 2 l_pac.
    uint8_t text_at(uint64_t q) {
        if (q < l_pac_) return forward_at(q);
        return static_cast<uint8_t>(3 - forward_at(2 * l_pac_ - 1 - q));
    }

private:
    static constexpr uint64_t kChunkBytes = uint64_t{1} << 20;

    uint8_t forward_at(uint64_t x) {
        const uint64_t byte = x >> 2;
        if (byte < chunk_beg_ || byte >= chunk_end_) load(byte / kChunkBytes * kChunkBytes);
        return buf_[byte - chunk_beg_] >> ((~x & 3) << 1) & 3;
    }

    void load(uint64_t beg) {
        const uint64_t end = std::min(beg + kChunkBytes, (l_pac_ + 3) / 4);
        if (std::fseek(file_.get(), static_cast<long>(beg), SEEK_SET) != 0)
            fail("cannot seek in '%s': %s", path_.c_str(), errno_message(errno).c_str());
        index_io::read_exact(file_.get(), buf_.data(), end - beg, path_);
        chunk_beg_ = beg;
        chunk_end_ = end;
    }

    std::string path_;
    index_io::FilePtr file_;
    uint64_t l_pac_;
    std::vector<uint8_t> buf_;
    uint64_t chunk_beg_ = 1, chunk_end_ = 0;  // empty
};

/// One LF walk from row 0 (SA = n) through the whole text, as bwt_cal_sa does: visit(row, pos)
/// is called for pos = n, n - 1, ..., 0 with SA[row] = pos. `lf(row)` is LF on the 1-bit BWT.
template <class Lf, class Visit>
void walk_text(uint64_t n, uint64_t primary, Lf lf, Visit visit) {
    uint64_t row = 0;
    for (uint64_t pos = n;; --pos) {
        visit(row, pos);
        if (pos == 0) break;
        row = lf(row);
    }
    if (row != primary) throw std::logic_error("walk_text: the LF walk did not end at the $ row");
}

/// The hi-plane under construction (ry_format.hpp): hi[row] = T_DNA[SA[row] - 1] >> 1.
class HiPlaneBuilder {
public:
    HiPlaneBuilder(const std::string& pac_path, uint64_t n) : text_(pac_path, n / 2), n_(n), words_(ryfmt::hi_words(n), 0) {}

    void visit(uint64_t row, uint64_t pos) {
        if (pos > 0 && text_.text_at(pos - 1) >> 1) words_[row >> 6] |= uint64_t{1} << (row & 63);
    }

    /// Writes <path> for the .rybwt with the $ at `primary` and ryfmt::blocks_hash() `bwt_hash`,
    /// and the .pac with ryfmt::pac_hash() `pac_hash`.
    void write(const std::string& path, uint64_t primary, uint64_t bwt_hash, uint64_t pac_hash) const {
        uint64_t ones = 0;
        for (const uint64_t w : words_) ones += ryfmt::popcount64(w);
        // Every text base precedes exactly one suffix; G/T in F and C/A in F (as G/T in rc(F))
        // make l_pac = n / 2 high bits.
        if (ones != n_ / 2) throw std::logic_error("HiPlaneBuilder: the hi-plane has the wrong number of set bits");
        ryfmt::HiHeader h{};
        std::memcpy(h.magic, ryfmt::kHiMagic, sizeof h.magic);
        h.version = ryfmt::kHiVersion;
        h.seq_len = n_;
        h.primary = primary;
        h.n_words = words_.size();
        h.bwt_hash = bwt_hash;
        h.hi_hash = ryfmt::blocks_hash(words_.data(), words_.size());
        h.pac_hash = pac_hash;
        index_io::OutputFile out(path);
        out.write(&h, sizeof h);
        out.write(words_.data(), words_.size() * sizeof(uint64_t));
        out.close();
    }

    uint64_t bytes() const { return sizeof(ryfmt::HiHeader) + words_.size() * sizeof(uint64_t); }

private:
    PacWalker text_;
    uint64_t n_;
    std::vector<uint64_t> words_;
};

/// Packed SA samples (ry_format.hpp, .rysa version 2) of a text of n symbols at interval s.
struct PackedSa {
    uint32_t sa_intv = 0;
    uint32_t bits = 0;
    uint64_t n_sa = 0;
    std::vector<uint64_t> words;

    PackedSa(uint64_t n, uint32_t s)
        : sa_intv(s), bits(ryfmt::sa_bits(n)), n_sa(ryfmt::n_sa(n, s)), words(ryfmt::sa_packed_words(n_sa, bits), 0) {}
    void put(uint64_t row, uint64_t pos) { ryfmt::sa_put(words.data(), bits, row / sa_intv, pos); }
    uint64_t bytes() const { return sizeof(ryfmt::SaHeader) + words.size() * sizeof(uint64_t); }
};

/// SA[row] for every row that is a multiple of sa_intv, by walking LF from row 0 (SA = n)
/// through the whole text, as bwt_cal_sa does; the same walk fills `hi` if given.
template <class Lf>
PackedSa sample_sa(uint64_t n, uint64_t primary, uint32_t sa_intv, Lf&& lf, HiPlaneBuilder* hi) {
    const uint64_t mask = sa_intv - 1;
    PackedSa sa(n, sa_intv);
    walk_text(n, primary, lf, [&](uint64_t row, uint64_t pos) {
        if ((row & mask) == 0) sa.put(row, pos);
        if (hi) hi->visit(row, pos);
    });
    return sa;
}

void write_rysa(uint64_t seq_len, uint64_t primary, const PackedSa& sa, const std::string& path) {
    ryfmt::SaHeader h{};
    std::memcpy(h.magic, ryfmt::kSaMagic, sizeof h.magic);
    h.version = ryfmt::kSaPackedVersion;
    h.sa_intv = sa.sa_intv;
    h.seq_len = seq_len;
    h.primary = primary;
    h.n_sa = sa.n_sa;
    h.sa_bits = sa.bits;
    index_io::OutputFile out(path);
    out.write(&h, sizeof h);
    out.write(sa.words.data(), sa.words.size() * sizeof(uint64_t));
    out.close();
}

double megabytes(uint64_t bytes) { return static_cast<double>(bytes) / (1024.0 * 1024.0); }
double peak_rss_mb() { return static_cast<double>(peak_rss_kb()) / 1024.0; }

}  // namespace

uint32_t auto_sa_interval(uint64_t n) {
    constexpr uint64_t kMaxSampleBytes = uint64_t{64} << 20;
    uint32_t s = 1;
    while (s < kAutoSaMaxInterval && ryfmt::sa_packed_words(ryfmt::n_sa(n, s), ryfmt::sa_bits(n)) * 8 > kMaxSampleBytes)
        s *= 2;
    return s;
}

void build_index(const std::string& fasta, const std::string& prefix, const IndexBuildOptions& opt) {
    check_options(opt);
    if (prefix.empty()) fail("the index prefix is empty");
    if (prefix.size() > kMaxPrefixLength) fail("the index prefix is longer than %zu characters", kMaxPrefixLength);

    WallTimer total;
    WallTimer step;
    StagedIndex staged(prefix);
    staged.check_writable();

    // 1. FASTA -> .pac/.ann/.amb, exactly as `bwa index` writes them (srand48(11) for Ns),
    //    then the RY text for the BWT builder. The reference is released before the BWT
    //    construction, and bwa's BWT as soon as it is re-encoded, so they never coexist.
    const uint64_t n = 2 * static_cast<uint64_t>(pack_fasta(fasta, staged.tmp_prefix()));
    const uint32_t sa_interval = opt.sa_interval ? opt.sa_interval : auto_sa_interval(n);
    const bool use_is = opt.algorithm == "is" || (opt.algorithm == "auto" && n <= kAutoBwtswAbove);
    if (use_is && n > kIsMaxLength)
        fail("-a is handles texts of up to %llu symbols (twice the reference length); this one has %llu: use -a bwtsw",
             static_cast<unsigned long long>(kIsMaxLength), static_cast<unsigned long long>(n));
    if (!use_is && n < kBwtswMinLength)
        fail("-a bwtsw needs a reference of at least %llu bp; use -a is",
             static_cast<unsigned long long>(kBwtswMinLength / 2));
    std::vector<uint8_t> text;  // -a is only
    uint64_t pac_hash = 0;      // for the .ryhi
    {
        const Reference ref(staged.tmp_prefix());
        log_reference_summary(ref);
        if (opt.hi_plane) pac_hash = ryfmt::pac_hash(ref.pac(), static_cast<uint64_t>(ref.l_pac()));
        if (use_is)
            text = ry_text_bytes(ref);
        else
            write_ry_pac(ref, staged.tmp(kRyPacExt));
    }
    log_info("[1/4] packed the reference and its RY text in %.2f s", step.seconds());

    // 2. BWT of the RY text, re-encoded as rank blocks.
    step.reset();
    const RyBwt ry = use_is ? bwt_is(std::move(text), sa_interval)
                            : bwt_bwtsw(staged.tmp(kRyPacExt), staged.tmp(kBwtgenExt), n,
                                        static_cast<int>(opt.block_size), sa_interval);
    log_info("[2/4] BWT of %llu RY symbols (%s) in %.2f s, peak RSS %.1f MB", static_cast<unsigned long long>(n),
             use_is ? "is" : "bwtsw", step.seconds(), peak_rss_mb());

    // 3. Rank blocks.
    step.reset();
    write_rybwt(ry, staged.tmp(".rybwt"));
    log_info("[3/4] wrote %s.rybwt (%.1f MB) in %.2f s", prefix.c_str(),
             megabytes(sizeof ry.header + ry.blocks.size() * sizeof(uint64_t)), step.seconds());

    // 4. SA sampled every sa_interval rows, and the hi-plane, in one LF walk.
    step.reset();
    std::unique_ptr<HiPlaneBuilder> hi;
    if (opt.hi_plane) hi = std::make_unique<HiPlaneBuilder>(staged.tmp(".pac"), n);
    uint64_t sa_bytes;
    {
        const ryfmt::BwtHeader& bh = ry.header;
        const uint64_t* blocks = ry.blocks.data();
        const PackedSa sa = sample_sa(
            bh.seq_len, bh.primary, bh.sa_intv, [&](uint64_t row) { return ryfmt::lf(blocks, bh.primary, bh.l2[1], row); },
            hi.get());
        write_rysa(bh.seq_len, bh.primary, sa, staged.tmp(".rysa"));
        sa_bytes = sa.bytes();
    }
    if (hi)
        hi->write(staged.tmp(kHiExt), ry.header.primary, ryfmt::blocks_hash(ry.blocks.data(), ry.blocks.size()),
                  pac_hash);
    log_info("[4/4] wrote %s.rysa (%.1f MB, SA interval %u, %u-bit samples)%s in %.2f s", prefix.c_str(),
             megabytes(sa_bytes), sa_interval, ryfmt::sa_bits(n),
             hi ? strprintf(" and %s%s (%.1f MB)", prefix.c_str(), kHiExt, megabytes(hi->bytes())).c_str() : "",
             step.seconds());
    hi.reset();

    staged.commit(opt.hi_plane);
    log_info("built the index %s in %.2f s (cpu %.2f s, peak RSS %.1f MB)", prefix.c_str(), total.seconds(),
             process_cpu_seconds(), peak_rss_mb());
}

void add_hi_plane(const std::string& prefix) {
    if (prefix.empty()) fail("the index prefix is empty");
    WallTimer timer;
    const RyIndex fm(prefix, false);
    const uint64_t n = fm.seq_len();
    uint64_t pac_hash;
    {
        // The .pac must be the one the BWT was built from: same length (the hashes tie the
        // result to the .rybwt and to this .pac; a .pac of the same length that differs from the
        // BWT's reference only by transitions is not detectable here, as the RY BWT is the same).
        const Reference ref(prefix);
        if (2 * static_cast<uint64_t>(ref.l_pac()) != n)
            fail("'%s.rybwt' does not belong to '%s.pac' (%llu RY symbols for %lld bases; rebuild the index)",
                 prefix.c_str(), prefix.c_str(), static_cast<unsigned long long>(n), static_cast<long long>(ref.l_pac()));
        pac_hash = ryfmt::pac_hash(ref.pac(), static_cast<uint64_t>(ref.l_pac()));
    }
    HiPlaneBuilder hi(prefix + ".pac", n);
    walk_text(
        n, fm.primary(), [&](uint64_t row) { return fm.lf(row); },
        [&](uint64_t row, uint64_t pos) { hi.visit(row, pos); });
    const std::string tmp = prefix + kHiExt + ".brewery-tmp" + std::to_string(getpid());
    try {
        hi.write(tmp, fm.primary(), fm.bwt_hash(), pac_hash);
        if (std::rename(tmp.c_str(), (prefix + kHiExt).c_str()) != 0)
            fail("cannot rename '%s' to '%s%s': %s", tmp.c_str(), prefix.c_str(), kHiExt, errno_message(errno).c_str());
    } catch (...) {
        std::remove(tmp.c_str());
        throw;
    }
    log_info("wrote %s%s (%.1f MB) in %.2f s (peak RSS %.1f MB)", prefix.c_str(), kHiExt, megabytes(hi.bytes()),
             timer.seconds(), peak_rss_mb());
}

void resample_sa(const std::string& prefix, uint32_t sa_interval) {
    if (prefix.empty()) fail("the index prefix is empty");
    if (!ryfmt::is_power_of_2(sa_interval) || sa_interval > (1u << 20))
        fail("the SA interval must be a power of 2 up to 2^20, not %u", sa_interval);
    WallTimer timer;
    const RyIndex fm(prefix, false);
    const uint64_t n = fm.seq_len();
    const PackedSa sa = sample_sa(n, fm.primary(), sa_interval, [&](uint64_t row) { return fm.lf(row); }, nullptr);
    // The new samples go to a temporary file, then the interval recorded in the .rybwt header is
    // rewritten in place (4 bytes), then the .rysa is renamed: a failure before the rename leaves
    // the old pair; between the two steps the loader reports the mismatch.
    const std::string tmp = prefix + ".rysa.brewery-tmp" + std::to_string(getpid());
    try {
        write_rysa(n, fm.primary(), sa, tmp);
        const std::string bwt_path = prefix + ".rybwt";
        index_io::FilePtr f(std::fopen(bwt_path.c_str(), "r+b"));
        if (!f) fail("cannot open '%s' for writing: %s", bwt_path.c_str(), errno_message(errno).c_str());
        if (std::fseek(f.get(), static_cast<long>(offsetof(ryfmt::BwtHeader, sa_intv)), SEEK_SET) != 0 ||
            std::fwrite(&sa_interval, sizeof sa_interval, 1, f.get()) != 1 || std::fflush(f.get()) != 0)
            fail("cannot write the header of '%s': %s", bwt_path.c_str(), errno_message(errno).c_str());
        f.reset();
        if (std::rename(tmp.c_str(), (prefix + ".rysa").c_str()) != 0)
            fail("cannot rename '%s' to '%s.rysa': %s", tmp.c_str(), prefix.c_str(), errno_message(errno).c_str());
    } catch (...) {
        std::remove(tmp.c_str());
        throw;
    }
    log_info("wrote %s.rysa (%.1f MB, SA interval %u, %u-bit samples) in %.2f s (peak RSS %.1f MB)", prefix.c_str(),
             megabytes(sa.bytes()), sa_interval, sa.bits, timer.seconds(), peak_rss_mb());
}

}  // namespace brewery

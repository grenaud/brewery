#include "io/fastx_reader.hpp"

#include "util/error.hpp"

#include <htslib/kseq.h>

#include <cerrno>
#include <climits>

namespace {

int bgzf_read_chunk(BGZF* fp, void* buf, int len) {
    return static_cast<int>(bgzf_read(fp, buf, static_cast<size_t>(len)));
}

}  // namespace

KSEQ_INIT(BGZF*, bgzf_read_chunk)

namespace brewery {

struct FastxReader::Impl {
    BgzfPtr bgzf;
    kseq_t* ks = nullptr;
    bool empty = false;

    ~Impl() {
        if (ks) kseq_destroy(ks);
    }
};

FastxReader::FastxReader(DetectedInput input, std::string path, int threads)
    : impl_(std::make_unique<Impl>()), path_(std::move(path)) {
    if (input.format == InputFormat::Empty) {
        impl_->empty = true;
        return;
    }
    if (input.format != InputFormat::Fastq && input.format != InputFormat::Fasta)
        fail("%s is %s, not FASTQ/FASTA", display_name(path_).c_str(), to_string(input.format));

    BGZF* fp = bgzf_hopen(input.file.get(), "r");
    if (!fp) fail("cannot open %s for decompression", display_name(path_).c_str());
    input.file.release();  // owned by the BGZF handle from now on
    impl_->bgzf.reset(fp);

    // Only true BGZF can be decompressed in parallel; plain gzip is a single stream.
    if (threads > 0 && input.hts_format.compression == htsCompression::bgzf)
        bgzf_mt(fp, threads, 256);

    impl_->ks = kseq_init(fp);
    if (!impl_->ks) throw std::bad_alloc();
}

FastxReader::~FastxReader() = default;

std::unique_ptr<FastxReader> FastxReader::open(const std::string& path, int threads) {
    DetectedInput in = open_and_detect(path);
    if (in.format != InputFormat::Fastq && in.format != InputFormat::Fasta &&
        in.format != InputFormat::Empty)
        fail("%s is %s; expected FASTQ or FASTA", display_name(path).c_str(), to_string(in.format));
    return std::make_unique<FastxReader>(std::move(in), path, threads);
}

bool FastxReader::next(FastxRecord& rec) {
    if (impl_->empty) return false;
    kseq_t* ks = impl_->ks;
    const int r = kseq_read(ks);
    if (r == -1) return false;
    if (r < -1) {
        const char* why = r == -2 ? "truncated record or quality length differs from sequence length"
                        : r == -3 ? "read error or corrupt compressed data"
                                  : "record too long";
        fail("%s: malformed FASTQ/FASTA after %llu records (%s)", display_name(path_).c_str(),
             static_cast<unsigned long long>(n_records_), why);
    }
    rec.name.assign(ks->name.s, ks->name.l);
    rec.comment.assign(ks->comment.l ? ks->comment.s : "", ks->comment.l);
    rec.seq.assign(ks->seq.l ? ks->seq.s : "", ks->seq.l);
    rec.qual.assign(ks->qual.l ? ks->qual.s : "", ks->qual.l);
    ++n_records_;
    return true;
}

}  // namespace brewery

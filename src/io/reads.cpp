#include "io/reads.hpp"

#include "io/fastx_reader.hpp"
#include "io/read_classify.hpp"
#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <algorithm>
#include <cctype>
#include <stdexcept>

namespace brewery {

const char* to_string(ReadKind kind) {
    switch (kind) {
        case ReadKind::Single: return "single";
        case ReadKind::Merged: return "merged";
        case ReadKind::Mate1:  return "mate1";
        case ReadKind::Mate2:  return "mate2";
    }
    return "unknown";
}

namespace {

constexpr uint64_t kMaxLoneMateWarnings = 5;
constexpr uint8_t kBarcodeLowQual = 13;  // bwa: barcode bases below Q13 are lower-cased

Read read_from_bam(BamPtr rec) {
    Read r;
    const bam1_core_t& c = rec->core;
    r.name = bam_get_qname(rec.get());
    if (c.flag & BAM_FPAIRED) strip_mate_suffix(r.name);

    const int len = c.l_qseq;
    r.seq.resize(static_cast<size_t>(len));
    const uint8_t* s = bam_get_seq(rec.get());
    for (int i = 0; i < len; ++i) r.seq[static_cast<size_t>(i)] = dna::normalize(seq_nt16_str[bam_seqi(s, i)]);

    const uint8_t* q = bam_get_qual(rec.get());
    if (len > 0 && q[0] != 0xff) r.qual.assign(q, q + len);

    if (c.flag & BAM_FREVERSE) {
        dna::reverse_complement(r.seq);
        std::reverse(r.qual.begin(), r.qual.end());
    }
    r.record = std::move(rec);
    return r;
}

enum class Drop { None, Filtered, TooShort };

/// Converts a FASTQ/FASTA entry. `mate` receives 1/2 if a /1 /2 suffix was removed.
Drop read_from_fastx(FastxRecord& rec, const ReadSourceOptions& opt, const std::string& path,
                     Read& r, int& mate) {
    if (opt.casava_filter && is_casava_filtered(rec.comment)) return Drop::Filtered;

    r = Read{};
    r.name = std::move(rec.name);
    mate = strip_mate_suffix(r.name);

    const size_t len = rec.seq.size();
    const bool has_qual = !rec.qual.empty();
    if (has_qual) {
        const int offset = opt.illumina13 ? 64 : 33;
        r.qual.resize(len);
        for (size_t i = 0; i < len; ++i) {
            const int c = static_cast<unsigned char>(rec.qual[i]);
            if (c < 33 || c > 126)
                fail("%s: invalid quality character (ASCII %d) in read '%s'",
                     display_name(path).c_str(), c, r.name.c_str());
            r.qual[i] = static_cast<uint8_t>(std::max(0, c - offset));  // Solexa scores clamp to 0
        }
    }

    const size_t bc = static_cast<size_t>(std::max(0, opt.barcode_len));
    if (bc > 0) {
        if (len <= bc) return Drop::TooShort;
        r.barcode.resize(bc);
        for (size_t i = 0; i < bc; ++i) {
            const auto c = static_cast<unsigned char>(rec.seq[i]);
            const bool low = has_qual && r.qual[i] < kBarcodeLowQual;
            r.barcode[i] = static_cast<char>(low ? std::tolower(c) : std::toupper(c));
        }
        if (has_qual) r.qual.erase(r.qual.begin(), r.qual.begin() + static_cast<std::ptrdiff_t>(bc));
    }
    r.seq.resize(len - bc);
    for (size_t i = bc; i < len; ++i) r.seq[i - bc] = dna::normalize(rec.seq[i]);

    EndInfo e = classify_name_prefix(r.name);
    if (!e.merged && has_fastp_merged_comment(rec.comment)) e = EndInfo{true, false};
    r.kind = e.merged ? ReadKind::Merged : ReadKind::Single;
    r.trimmed = e.trimmed;
    return Drop::None;
}

void make_mate(Read& r, ReadKind kind) {
    r.kind = kind;
    r.trimmed = false;
    r.lone_mate = 0;
}

}  // namespace

struct ReadSource::Impl {
    ReadSourceOptions opt;
    std::string path1, path2;
    InputFormat format = InputFormat::Empty;

    // SAM / BAM / CRAM
    HtsFilePtr hts;
    SamHeaderPtr header;
    std::string header_text;
    BamPtr lookahead;

    // FASTQ / FASTA
    std::unique_ptr<FastxReader> fx1, fx2;
    FastxRecord rec1, rec2;
    bool have_pending = false;  // interleaved lookahead
    Read pending;
    int pending_mate = 0;

    ReadSourceStats stats;

    void open_primary(const std::string& path);
    void open_mate_file(const std::string& path);

    bool next_unit(ReadUnit& u);
    bool next_hts_record(BamPtr& out);
    bool next_hts_unit(ReadUnit& u);
    bool next_fastx_read(Read& r, int& mate);
    bool next_single_fastx_unit(ReadUnit& u);
    bool next_interleaved_unit(ReadUnit& u);
    bool next_two_file_unit(ReadUnit& u);

    void finish_single(ReadUnit& u, Read&& r);
    void note_lone_mate(const Read& r);
};

void ReadSource::Impl::open_primary(const std::string& path) {
    path1 = path;
    DetectedInput in = open_and_detect(path);
    format = in.format;
    switch (format) {
        case InputFormat::Sam:
        case InputFormat::Bam:
        case InputFormat::Cram: {
            htsFile* fp = hts_hopen(in.file.get(), path.c_str(), "r");
            if (!fp) fail("cannot open %s as %s", display_name(path).c_str(), to_string(format));
            in.file.release();  // owned by fp
            hts.reset(fp);
            if (opt.threads > 0 && hts_set_threads(fp, opt.threads) != 0)
                log_warning("could not start %d decompression threads; reading single-threaded", opt.threads);
            if (format == InputFormat::Cram && !opt.cram_reference.empty() &&
                hts_set_fai_filename(fp, opt.cram_reference.c_str()) != 0)
                fail("cannot use '%s' as CRAM reference", opt.cram_reference.c_str());
            header.reset(sam_hdr_read(fp));
            if (!header) fail("cannot read the header of %s (truncated or corrupt BAM record?)", display_name(path).c_str());
            if (const char* txt = sam_hdr_str(header.get())) header_text.assign(txt, sam_hdr_length(header.get()));
            if (opt.interleaved) log_warning("-p ignored: pairs in %s input are taken from the flags", to_string(format));
            break;
        }
        case InputFormat::Fastq:
        case InputFormat::Fasta:
        case InputFormat::Empty:
            fx1 = std::make_unique<FastxReader>(std::move(in), path, opt.threads);
            break;
    }
}

void ReadSource::Impl::open_mate_file(const std::string& path) {
    path2 = path;
    if (hts)
        fail("a second input file is only accepted for paired FASTQ; %s is %s "
             "(SAM/BAM/CRAM pairs are taken from the flags)",
             display_name(path1).c_str(), to_string(format));
    if (opt.interleaved) fail("-p (interleaved FASTQ) cannot be combined with a second input file");
    DetectedInput in = open_and_detect(path);
    if (in.format != InputFormat::Fastq && in.format != InputFormat::Fasta && in.format != InputFormat::Empty)
        fail("second input %s is %s; paired input files must be FASTQ", display_name(path).c_str(),
             to_string(in.format));
    fx2 = std::make_unique<FastxReader>(std::move(in), path, opt.threads);
}

bool ReadSource::Impl::next_hts_record(BamPtr& out) {
    for (;;) {
        BamPtr b = make_bam();
        const int r = sam_read1(hts.get(), header.get(), b.get());
        if (r == -1) return false;
        if (r < -1)
            fail("%s: truncated or corrupt %s record after %llu records", display_name(path1).c_str(),
                 to_string(format), static_cast<unsigned long long>(stats.records));
        ++stats.records;
        const uint16_t f = b->core.flag;
        if (f & BAM_FSECONDARY) {
            ++stats.skipped_secondary;
            continue;
        }
        if (f & BAM_FSUPPLEMENTARY) {
            ++stats.skipped_supplementary;
            continue;
        }
        out = std::move(b);
        return true;
    }
}

bool ReadSource::Impl::next_hts_unit(ReadUnit& u) {
    BamPtr a;
    if (lookahead)
        a = std::move(lookahead);
    else if (!next_hts_record(a))
        return false;

    if (!(a->core.flag & BAM_FPAIRED)) {
        const EndInfo e = classify_unpaired_record(*a);
        Read r = read_from_bam(std::move(a));
        r.kind = e.merged ? ReadKind::Merged : ReadKind::Single;
        r.trimmed = e.trimmed;
        finish_single(u, std::move(r));
        return true;
    }

    BamPtr b;
    if (next_hts_record(b)) {
        if (bam_records_pair(*a, *b)) {
            const bool a_first = (a->core.flag & BAM_FREAD1) != 0;
            Read ra = read_from_bam(std::move(a));
            Read rb = read_from_bam(std::move(b));
            u.paired = true;
            u.mate2_first = !a_first;
            u.r1 = std::move(a_first ? ra : rb);
            u.r2 = std::move(a_first ? rb : ra);
            make_mate(u.r1, ReadKind::Mate1);
            make_mate(u.r2, ReadKind::Mate2);
            ++stats.pairs;
            return true;
        }
        lookahead = std::move(b);
    }

    const uint16_t f = a->core.flag;
    Read r = read_from_bam(std::move(a));
    r.kind = ReadKind::Single;
    r.lone_mate = (f & BAM_FREAD2) && !(f & BAM_FREAD1) ? 2 : 1;
    note_lone_mate(r);
    finish_single(u, std::move(r));
    return true;
}

bool ReadSource::Impl::next_fastx_read(Read& r, int& mate) {
    for (;;) {
        if (!fx1->next(rec1)) return false;
        ++stats.records;
        switch (read_from_fastx(rec1, opt, path1, r, mate)) {
            case Drop::None: return true;
            case Drop::Filtered: ++stats.skipped_filtered; break;
            case Drop::TooShort: ++stats.skipped_short; break;
        }
    }
}

bool ReadSource::Impl::next_single_fastx_unit(ReadUnit& u) {
    Read r;
    int mate = 0;
    if (!next_fastx_read(r, mate)) return false;
    finish_single(u, std::move(r));
    return true;
}

bool ReadSource::Impl::next_interleaved_unit(ReadUnit& u) {
    Read a;
    int ma = 0;
    if (have_pending) {
        a = std::move(pending);
        ma = pending_mate;
        have_pending = false;
    } else if (!next_fastx_read(a, ma)) {
        return false;
    }

    Read b;
    int mb = 0;
    if (next_fastx_read(b, mb)) {
        const bool same_segment = ma != 0 && ma == mb;  // e.g. two /1 reads in a row
        if (a.name == b.name && !same_segment) {
            const bool swapped = ma == 2 || mb == 1;
            u.paired = true;
            u.mate2_first = swapped;
            u.r1 = std::move(swapped ? b : a);
            u.r2 = std::move(swapped ? a : b);
            make_mate(u.r1, ReadKind::Mate1);
            make_mate(u.r2, ReadKind::Mate2);
            ++stats.pairs;
            return true;
        }
        pending = std::move(b);
        pending_mate = mb;
        have_pending = true;
    }

    if (ma != 0) {
        a.kind = ReadKind::Single;
        a.trimmed = false;
        a.lone_mate = static_cast<uint8_t>(ma);
        note_lone_mate(a);
    }
    finish_single(u, std::move(a));
    return true;
}

bool ReadSource::Impl::next_two_file_unit(ReadUnit& u) {
    for (;;) {
        const bool h1 = fx1->next(rec1);
        const bool h2 = fx2->next(rec2);
        if (!h1 && !h2) return false;
        if (h1 != h2)
            fail("paired FASTQ files have different numbers of reads: %s ended after %llu reads",
                 display_name(h1 ? path2 : path1).c_str(),
                 static_cast<unsigned long long>(h1 ? fx2->records_read() : fx1->records_read()));
        stats.records += 2;

        Read a, b;
        int ma = 0, mb = 0;
        const Drop d1 = read_from_fastx(rec1, opt, path1, a, ma);
        const Drop d2 = read_from_fastx(rec2, opt, path2, b, mb);
        if (d1 != Drop::None || d2 != Drop::None) {  // drop both mates to stay in sync
            const Drop d = d1 != Drop::None ? d1 : d2;
            (d == Drop::Filtered ? stats.skipped_filtered : stats.skipped_short) += 2;
            continue;
        }
        if (a.name != b.name)
            fail("read names differ between the paired FASTQ files at read %llu: '%s' in %s, '%s' in %s",
                 static_cast<unsigned long long>(fx1->records_read()), a.name.c_str(),
                 display_name(path1).c_str(), b.name.c_str(), display_name(path2).c_str());
        u.paired = true;
        u.r1 = std::move(a);
        u.r2 = std::move(b);
        make_mate(u.r1, ReadKind::Mate1);
        make_mate(u.r2, ReadKind::Mate2);
        ++stats.pairs;
        return true;
    }
}

void ReadSource::Impl::finish_single(ReadUnit& u, Read&& r) {
    u.paired = false;
    if (r.kind == ReadKind::Merged)
        ++stats.merged;
    else
        ++stats.single;
    u.r1 = std::move(r);
}

void ReadSource::Impl::note_lone_mate(const Read& r) {
    ++stats.lone_mates;
    if (stats.lone_mates <= kMaxLoneMateWarnings)
        log_warning("read '%s' is flagged as mate %d but its mate is not adjacent in the input; "
                    "aligning it as a single read%s",
                    r.name.c_str(), r.lone_mate,
                    stats.lone_mates == kMaxLoneMateWarnings ? " (further such warnings suppressed)" : "");
}

bool ReadSource::Impl::next_unit(ReadUnit& u) {
    if (hts) return next_hts_unit(u);
    if (fx2) return next_two_file_unit(u);
    if (opt.interleaved) return next_interleaved_unit(u);
    return next_single_fastx_unit(u);
}

ReadSource::ReadSource(const std::string& path, const ReadSourceOptions& opt)
    : impl_(std::make_unique<Impl>()) {
    impl_->opt = opt;
    impl_->open_primary(path);
}

ReadSource::ReadSource(const std::string& path1, const std::string& path2, const ReadSourceOptions& opt)
    : impl_(std::make_unique<Impl>()) {
    impl_->opt = opt;
    impl_->open_primary(path1);
    impl_->open_mate_file(path2);
}

ReadSource::~ReadSource() = default;
ReadSource::ReadSource(ReadSource&&) noexcept = default;
ReadSource& ReadSource::operator=(ReadSource&&) noexcept = default;

bool ReadSource::next(ReadUnit& unit) {
    unit = ReadUnit{};
    if (!impl_->next_unit(unit)) return false;
    unit.id = impl_->stats.units++;
    return true;
}

size_t ReadSource::next_batch(std::vector<ReadUnit>& batch, size_t max_units, size_t max_bases) {
    if (max_units == 0) throw std::invalid_argument("ReadSource::next_batch: max_units must be > 0");
    batch.clear();
    size_t bases = 0;
    while (batch.size() < max_units && (max_bases == 0 || bases < max_bases)) {
        batch.emplace_back();
        if (!next(batch.back())) {
            batch.pop_back();
            break;
        }
        bases += batch.back().n_bases();
    }
    return batch.size();
}

InputFormat ReadSource::format() const { return impl_->format; }
bool ReadSource::is_paired_fastq() const { return impl_->fx2 != nullptr; }
const sam_hdr_t* ReadSource::header() const { return impl_->header.get(); }
const std::string& ReadSource::header_text() const { return impl_->header_text; }
const ReadSourceStats& ReadSource::stats() const { return impl_->stats; }

}  // namespace brewery

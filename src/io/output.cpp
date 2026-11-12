#include "io/output.hpp"

#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <htslib/hts_endian.h>

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <set>
#include <stdexcept>

namespace brewery {

// ---------------------------------------------------------------------------
// Options / header
// ---------------------------------------------------------------------------

namespace {

bool ends_with(std::string_view s, std::string_view suffix) {
    return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

bool starts_with(std::string_view s, std::string_view prefix) {
    return s.size() >= prefix.size() && s.compare(0, prefix.size(), prefix) == 0;
}

/// Value of a "XX:value" field in a tab-separated header line ("" if absent).
std::string header_field(std::string_view line, std::string_view key) {
    size_t i = 0;
    while (i < line.size()) {
        size_t j = line.find('\t', i);
        if (j == std::string_view::npos) j = line.size();
        std::string_view f = line.substr(i, j - i);
        if (f.size() > key.size() && starts_with(f, key) && f[key.size()] == ':')
            return std::string(f.substr(key.size() + 1));
        i = j + 1;
    }
    return {};
}

std::string sanitize_header_value(std::string s) {
    for (char& c : s)
        if (c == '\t' || c == '\n' || c == '\r') c = ' ';
    return s;
}

}  // namespace

OutputFormat resolve_output_format(const WriterOptions& opt) {
    if (opt.format) return *opt.format;
    return ends_with(opt.path, ".bam") ? OutputFormat::Bam : OutputFormat::Sam;
}

ReadGroup parse_read_group(std::string_view arg) {
    ReadGroup rg;
    rg.line.reserve(arg.size());
    for (size_t i = 0; i < arg.size(); ++i) {
        if (arg[i] == '\\' && i + 1 < arg.size() && arg[i + 1] == 't') {
            rg.line += '\t';
            ++i;
        } else if (arg[i] == '\\' && i + 1 < arg.size() && arg[i + 1] == '\\') {
            rg.line += '\\';
            ++i;
        } else {
            rg.line += arg[i];
        }
    }
    if (!starts_with(rg.line, "@RG\t"))
        throw UsageError("the read group line must start with '@RG\\t': '" + std::string(arg) + "'");
    if (rg.line.find('\n') != std::string::npos)
        throw UsageError("the read group line must be a single line");
    rg.id = header_field(rg.line, "ID");
    if (rg.id.empty()) throw UsageError("the read group line has no ID field: '" + std::string(arg) + "'");
    return rg;
}

SamHeaderPtr build_output_header(const std::vector<RefSeq>& refs, std::string_view input_header_text,
                                 const WriterOptions& opt, std::string* rg_id) {
    std::string text = "@HD\tVN:1.6\tSO:unsorted\n";
    for (const RefSeq& r : refs) text += "@SQ\tSN:" + r.name + "\tLN:" + std::to_string(r.length) + "\n";

    std::vector<std::string_view> rg_lines, pg_lines, co_lines;
    for (size_t i = 0; i < input_header_text.size();) {
        size_t j = input_header_text.find('\n', i);
        if (j == std::string_view::npos) j = input_header_text.size();
        std::string_view line = input_header_text.substr(i, j - i);
        if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
        if (starts_with(line, "@RG\t"))
            rg_lines.push_back(line);
        else if (starts_with(line, "@PG\t"))
            pg_lines.push_back(line);
        else if (starts_with(line, "@CO\t"))
            co_lines.push_back(line);
        i = j + 1;
    }

    std::set<std::string> input_rg_ids;
    for (std::string_view l : rg_lines) {
        text.append(l.data(), l.size()) += '\n';
        input_rg_ids.insert(header_field(l, "ID"));
    }
    if (rg_id) rg_id->clear();
    if (!opt.read_group.empty()) {
        ReadGroup rg = parse_read_group(opt.read_group);
        if (input_rg_ids.count(rg.id))
            log_warning("read group '%s' given with -r is already in the input header; keeping the input's @RG line",
                        rg.id.c_str());
        else
            text += rg.line + "\n";
        if (rg_id) *rg_id = rg.id;
    }
    for (std::string_view l : pg_lines) text.append(l.data(), l.size()) += '\n';

    SamHeaderPtr h(sam_hdr_init());
    if (!h) throw std::bad_alloc();
    if (sam_hdr_add_lines(h.get(), text.data(), text.size()) != 0)
        fail("cannot build the output header (malformed @RG/@PG line in the input header?)");

    const std::string version = opt.program_version.empty() ? "unknown" : opt.program_version;
    const std::string cl = sanitize_header_value(opt.command_line);
    const std::string ds = sanitize_header_value(opt.description);
    // Optional CL and DS: the first missing key ends the variadic list.
    const char* k1 = !cl.empty() ? "CL" : !ds.empty() ? "DS" : nullptr;
    const char* v1 = !cl.empty() ? cl.c_str() : ds.c_str();
    const char* k2 = !cl.empty() && !ds.empty() ? "DS" : nullptr;
    int r = sam_hdr_add_pg(h.get(), "brewery", "PN", "brewery", "VN", version.c_str(), k1, v1, k2, ds.c_str(), nullptr);
    if (r != 0) {
        // Inconsistent input @PG chain (e.g. PP pointing to a missing ID): add an unchained line.
        log_warning("cannot chain @PG to the input's @PG lines; adding an unchained @PG line");
        const char* id = sam_hdr_pg_id(h.get(), "brewery");
        r = sam_hdr_add_line(h.get(), "PG", "ID", id ? id : "brewery", "PN", "brewery", "VN", version.c_str(), k1, v1,
                             k2, ds.c_str(), nullptr);
        if (r != 0) fail("cannot add the @PG line to the output header");
    }

    if (!co_lines.empty()) {
        std::string co;
        for (std::string_view l : co_lines) co.append(l.data(), l.size()) += '\n';
        if (sam_hdr_add_lines(h.get(), co.data(), co.size()) != 0) fail("cannot copy @CO lines to the output header");
    }
    return h;
}

// ---------------------------------------------------------------------------
// RecordBuilder
// ---------------------------------------------------------------------------

namespace {

constexpr uint16_t tag_code(char a, char b) {
    return static_cast<uint16_t>(static_cast<uint8_t>(a) << 8 | static_cast<uint8_t>(b));
}

/// Tags written by bwa (and erased by network-aware-bwa before re-alignment), plus YD.
bool is_alignment_tag(const uint8_t* key) {
    switch (tag_code(static_cast<char>(key[0]), static_cast<char>(key[1]))) {
        case tag_code('A', 'M'): case tag_code('C', 'M'): case tag_code('M', 'D'):
        case tag_code('N', 'M'): case tag_code('S', 'M'): case tag_code('X', '0'):
        case tag_code('X', '1'): case tag_code('X', 'A'): case tag_code('X', 'C'):
        case tag_code('X', 'G'): case tag_code('X', 'M'): case tag_code('X', 'N'):
        case tag_code('X', 'O'): case tag_code('X', 'T'): case tag_code('Y', 'Q'):
        case tag_code('Y', 'D'):
            return true;
        default:
            return false;
    }
}

/// Appends the input record's aux fields, minus alignment tags, as raw bytes.
/// Returns true if an RG tag was copied.
bool copy_passthrough_aux(const bam1_t& src, bam1_t* dst) {
    bool has_rg = false;
    errno = 0;
    const uint8_t* s = bam_aux_first(&src);
    const uint8_t* const end = src.data + src.l_data;
    while (s) {
        errno = 0;
        const uint8_t* next = bam_aux_next(&src, s);
        if (!next && errno == EINVAL) fail("corrupt aux data in input record '%s'", bam_get_qname(&src));
        const uint8_t* key = s - 2;
        const uint8_t* stop = next ? next - 2 : end;
        if (!is_alignment_tag(key)) {
            const size_t n = static_cast<size_t>(stop - key);
            if (static_cast<size_t>(dst->m_data) < static_cast<size_t>(dst->l_data) + n)
                throw std::logic_error("RecordBuilder: aux space not reserved");
            std::memcpy(dst->data + dst->l_data, key, n);
            dst->l_data += static_cast<int>(n);
            if (key[0] == 'R' && key[1] == 'G') has_rg = true;
        }
        s = next;
    }
    return has_rg;
}

void append_int(bam1_t* b, const char tag[2], int64_t v) {
    uint8_t buf[4];
    int r;
    if (v >= 0) {
        if (v <= UINT8_MAX) {
            buf[0] = static_cast<uint8_t>(v);
            r = bam_aux_append(b, tag, 'C', 1, buf);
        } else if (v <= UINT16_MAX) {
            u16_to_le(static_cast<uint16_t>(v), buf);
            r = bam_aux_append(b, tag, 'S', 2, buf);
        } else {
            u32_to_le(static_cast<uint32_t>(std::min<int64_t>(v, UINT32_MAX)), buf);
            r = bam_aux_append(b, tag, 'I', 4, buf);
        }
    } else {
        if (v >= INT8_MIN) {
            buf[0] = static_cast<uint8_t>(static_cast<int8_t>(v));
            r = bam_aux_append(b, tag, 'c', 1, buf);
        } else if (v >= INT16_MIN) {
            i16_to_le(static_cast<int16_t>(v), buf);
            r = bam_aux_append(b, tag, 's', 2, buf);
        } else {
            i32_to_le(static_cast<int32_t>(std::max<int64_t>(v, INT32_MIN)), buf);
            r = bam_aux_append(b, tag, 'i', 4, buf);
        }
    }
    if (r != 0) throw std::bad_alloc();
}

void append_char(bam1_t* b, const char tag[2], char c) {
    const uint8_t v = static_cast<uint8_t>(c);
    if (bam_aux_append(b, tag, 'A', 1, &v) != 0) throw std::bad_alloc();
}

void append_string(bam1_t* b, const char tag[2], const std::string& s) {
    if (bam_aux_append(b, tag, 'Z', static_cast<int>(s.size() + 1), reinterpret_cast<const uint8_t*>(s.c_str())) != 0)
        throw std::bad_alloc();
}

/// Reference span of an alignment (bwa pos_end - pos); read length if no CIGAR.
int64_t reference_span(const AlnResult& a, size_t read_len) {
    if (a.cigar.empty()) return static_cast<int64_t>(read_len);
    return bam_cigar2rlen(static_cast<int>(a.cigar.size()), a.cigar.data());
}

/// bwa pos_5(): 5' end of the read on the reference (exclusive end if reverse).
int64_t five_prime(const AlnResult& a, size_t read_len) {
    return a.reverse ? a.pos + reference_span(a, read_len) : a.pos;
}

}  // namespace

struct RecordBuilder::Core {
    uint16_t flag = 0;
    int32_t tid = -1;
    int64_t pos = -1;
    uint8_t mapq = 0;
    int32_t mtid = -1;
    int64_t mpos = -1;
    int64_t isize = 0;
};

RecordBuilder::RecordBuilder(const std::vector<RefSeq>& refs, std::string rg_id)
    : refs_(refs), rg_id_(std::move(rg_id)) {}

void RecordBuilder::validate(const Read& read, const AlnResult& aln) const {
    if (!aln.mapped) return;
    if (aln.tid < 0 || static_cast<size_t>(aln.tid) >= refs_.size())
        throw std::logic_error("AlnResult for read '" + read.name + "': tid " + std::to_string(aln.tid) +
                               " out of range");
    if (aln.pos < 0 || aln.pos >= refs_[static_cast<size_t>(aln.tid)].length)
        throw std::logic_error("AlnResult for read '" + read.name + "': pos " + std::to_string(aln.pos) +
                               " outside reference '" + refs_[static_cast<size_t>(aln.tid)].name + "'");
    if (!aln.cigar.empty()) {
        const int64_t qlen = bam_cigar2qlen(static_cast<int>(aln.cigar.size()), aln.cigar.data());
        if (qlen != static_cast<int64_t>(read.length()))
            throw std::logic_error("AlnResult for read '" + read.name + "': CIGAR query length " +
                                   std::to_string(qlen) + " != read length " + std::to_string(read.length()));
    }
}

void RecordBuilder::build_single(const Read& read, const AlnResult& aln, bam1_t* out) {
    validate(read, aln);
    Core c;
    c.flag = read.input_flag() & (BAM_FQCFAIL | BAM_FDUP);
    if (read.lone_mate) {
        const uint16_t pairing = read.record ? (read.input_flag() & (BAM_FPAIRED | BAM_FREAD1 | BAM_FREAD2))
                                             : (BAM_FPAIRED | (read.lone_mate == 2 ? BAM_FREAD2 : BAM_FREAD1));
        c.flag |= pairing | BAM_FMUNMAP;
    }
    if (aln.mapped) {
        if (aln.reverse) c.flag |= BAM_FREVERSE;
        c.tid = aln.tid;
        c.pos = aln.pos;
        c.mapq = aln.mapq;
    } else {
        c.flag |= BAM_FUNMAP;
    }
    build(read, aln, c, read.barcode, aln.mapped && aln.reverse, out);
}

void RecordBuilder::build_mate(const Read& self, const AlnResult& sa, const Read& mate, const AlnResult& ma,
                               const PairInfo& pair, bam1_t* out) {
    validate(self, sa);
    validate(mate, ma);
    Core c;
    c.flag = (self.input_flag() & (BAM_FQCFAIL | BAM_FDUP)) | BAM_FPAIRED |
             (self.kind == ReadKind::Mate2 ? BAM_FREAD2 : BAM_FREAD1);
    if (sa.mapped) {
        if (sa.reverse) c.flag |= BAM_FREVERSE;
        c.tid = sa.tid;
        c.pos = sa.pos;
        c.mapq = sa.mapq;
    } else {
        c.flag |= BAM_FUNMAP;
        if (ma.mapped) {  // placed at the mate's position and on its strand, as bwa sampe does
            c.tid = ma.tid;
            c.pos = ma.pos;
            if (ma.reverse) c.flag |= BAM_FREVERSE;
        }
    }
    if (ma.mapped) {
        if (ma.reverse) c.flag |= BAM_FMREVERSE;
        c.mtid = ma.tid;
        c.mpos = ma.pos;
    } else {
        c.flag |= BAM_FMUNMAP;
        if (sa.mapped) {
            c.mtid = sa.tid;
            c.mpos = sa.pos;
        }
    }
    if (pair.proper && sa.mapped && ma.mapped) c.flag |= BAM_FPROPER_PAIR;
    if (sa.mapped && ma.mapped && sa.tid == ma.tid)
        c.isize = five_prime(ma, mate.length()) - five_prime(sa, self.length());

    const bool rev = (c.flag & BAM_FREVERSE) != 0;
    if (self.barcode.empty() && mate.barcode.empty()) {
        build(self, sa, c, {}, rev, out);
    } else {  // bwa sampe writes the concatenated barcodes of both mates on each
        const Read& m1 = self.kind == ReadKind::Mate2 ? mate : self;
        const Read& m2 = self.kind == ReadKind::Mate2 ? self : mate;
        barcode_ = m1.barcode + m2.barcode;
        build(self, sa, c, barcode_, rev, out);
    }
}

void RecordBuilder::build(const Read& read, const AlnResult& aln, const Core& c, std::string_view barcode, bool rev,
                          bam1_t* out) {
    const size_t len = read.length();

    if (rev) {
        seq_.assign(read.seq.rbegin(), read.seq.rend());
        for (char& ch : seq_) ch = dna::complement(ch);
    }
    const std::string& seq = rev ? seq_ : read.seq;

    const uint8_t* qual = nullptr;
    if (read.has_qual()) {
        if (rev) {
            qual_.assign(read.qual.rbegin(), read.qual.rend());
            qual = qual_.data();
        } else {
            qual = read.qual.data();
        }
    }

    const uint32_t* cigar = nullptr;
    size_t n_cigar = 0;
    if (aln.mapped && len > 0) {
        if (aln.cigar.empty()) {
            cigar_.assign(1, bam_cigar_gen(static_cast<uint32_t>(len), BAM_CMATCH));
            cigar = cigar_.data();
            n_cigar = 1;
        } else {
            cigar = aln.cigar.data();
            n_cigar = aln.cigar.size();
        }
    }

    const size_t input_aux = read.record ? static_cast<size_t>(bam_get_l_aux(read.record.get())) : 0;
    const size_t l_aux = input_aux + 128 + rg_id_.size() + barcode.size() + aln.md.size() + aln.xa.size();

    if (bam_set1(out, read.name.size(), read.name.c_str(), c.flag, c.tid, c.pos, c.mapq, n_cigar, cigar, c.mtid,
                 c.mpos, c.isize, seq.size(), seq.data(), reinterpret_cast<const char*>(qual), l_aux) < 0)
        fail("cannot create the output record for read '%s'%s", read.name.c_str(),
             read.name.size() > 254 ? " (name longer than 254 characters)" : "");

    bool has_rg = false;
    if (read.record) has_rg = copy_passthrough_aux(*read.record, out);
    if (!rg_id_.empty() && !has_rg) append_string(out, "RG", rg_id_);
    if (!barcode.empty()) append_string(out, "BC", std::string(barcode));
    if (aln.clip_len >= 0 && static_cast<size_t>(aln.clip_len) < len) append_int(out, "XC", aln.clip_len);

    if (!aln.mapped) return;
    append_char(out, "XT", aln.xt);
    append_int(out, "NM", aln.nm);
    if (aln.xn > 0) append_int(out, "XN", aln.xn);
    if (aln.sm >= 0) append_int(out, "SM", aln.sm);
    if (aln.am >= 0) append_int(out, "AM", aln.am);
    if (aln.xt != 'M' && aln.write_x0) {
        append_int(out, "X0", aln.x0);
        if (aln.write_x1) append_int(out, "X1", aln.x1);
    }
    append_int(out, "XM", aln.xm);
    append_int(out, "XO", aln.xo);
    append_int(out, "XG", aln.xg);
    if (!aln.md.empty()) append_string(out, "MD", aln.md);
    if (!aln.xa.empty()) append_string(out, "XA", aln.xa);
    append_int(out, "YD", aln.n_damage);
}

// ---------------------------------------------------------------------------
// AlignmentWriter
// ---------------------------------------------------------------------------

AlignmentWriter::AlignmentWriter(const WriterOptions& opt, const std::vector<RefSeq>& refs,
                                 std::string_view input_header_text)
    : refs_(refs), path_(opt.path), format_(resolve_output_format(opt)) {
    std::string rg_id;
    header_ = build_output_header(refs_, input_header_text, opt, &rg_id);

    const char* mode = format_ == OutputFormat::Sam ? "w" : format_ == OutputFormat::Bam ? "wb" : "wbu";
    errno = 0;
    fp_.reset(hts_open(path_.c_str(), mode));
    if (!fp_)
        fail("cannot open output %s: %s", path_ == "-" ? "standard output" : ("'" + path_ + "'").c_str(),
             errno ? errno_message(errno).c_str() : "unknown error");
    if (opt.threads > 0 && hts_set_threads(fp_.get(), opt.threads) != 0)
        log_warning("could not start %d output threads; writing single-threaded", opt.threads);
    if (sam_hdr_write(fp_.get(), header_.get()) != 0) fail("cannot write the SAM header to '%s'", path_.c_str());

    builder_ = std::make_unique<RecordBuilder>(refs_, std::move(rg_id));
    rec_ = make_bam();
}

AlignmentWriter::~AlignmentWriter() {
    if (fp_ && hts_close(fp_.release()) != 0) log_error("error closing output '%s'", path_.c_str());
}

void AlignmentWriter::emit() {
    if (!fp_) throw std::logic_error("AlignmentWriter: write after close");
    if (sam_write1(fp_.get(), header_.get(), rec_.get()) < 0)
        fail("cannot write to '%s'%s%s", path_.c_str(), errno ? ": " : "", errno ? errno_message(errno).c_str() : "");
    ++n_written_;
}

void AlignmentWriter::write_single(const Read& read, const AlnResult& aln) {
    builder_->build_single(read, aln, rec_.get());
    emit();
}

void AlignmentWriter::write_pair(const Read& mate1, const AlnResult& aln1, const Read& mate2, const AlnResult& aln2,
                                 const PairInfo& pair, bool mate2_first) {
    if (!mate2_first) {
        builder_->build_mate(mate1, aln1, mate2, aln2, pair, rec_.get());
        emit();
    }
    builder_->build_mate(mate2, aln2, mate1, aln1, pair, rec_.get());
    emit();
    if (mate2_first) {
        builder_->build_mate(mate1, aln1, mate2, aln2, pair, rec_.get());
        emit();
    }
}

void AlignmentWriter::write(const ReadUnit& unit, const UnitResult& result) {
    if (unit.paired)
        write_pair(unit.r1, result.r1, unit.r2, result.r2, result.pair, unit.mate2_first);
    else
        write_single(unit.r1, result.r1);
}

void AlignmentWriter::close() {
    if (!fp_) return;
    if (hts_close(fp_.release()) != 0) fail("error writing or closing output '%s'", path_.c_str());
}

}  // namespace brewery

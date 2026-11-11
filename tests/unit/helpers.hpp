// Shared helpers for unit tests that build or inspect htslib records.
#pragma once

#include "io/hts_ptr.hpp"
#include "io/read.hpp"

#include "test.hpp"

#include <htslib/kstring.h>

#include <stdexcept>
#include <string>
#include <vector>

namespace brewery_test {

/// Header parsed from SAM text (may be empty).
inline brewery::SamHeaderPtr make_header(const std::string& text) {
    brewery::SamHeaderPtr h(sam_hdr_parse(text.size(), text.c_str()));
    if (!h) throw std::runtime_error("sam_hdr_parse failed");
    return h;
}

/// One record parsed from a SAM line (tabs separate fields).
inline brewery::BamPtr parse_record(sam_hdr_t* h, const std::string& line) {
    brewery::BamPtr b = brewery::make_bam();
    kstring_t ks = KS_INITIALIZE;
    kputsn(line.data(), line.size(), &ks);
    const int r = sam_parse1(&ks, h, b.get());
    ks_free(&ks);
    if (r < 0) throw std::runtime_error("sam_parse1 failed for: " + line);
    return b;
}

/// SAM text of a record.
inline std::string format_record(const sam_hdr_t* h, const bam1_t* b) {
    kstring_t ks = KS_INITIALIZE;
    if (sam_format1(h, b, &ks) < 0) {
        ks_free(&ks);
        throw std::runtime_error("sam_format1 failed");
    }
    std::string s(ks.s, ks.l);
    ks_free(&ks);
    return s;
}

/// Tab-separated SAM fields of a record (`h` may be null for unplaced records).
inline std::vector<std::string> record_fields(const sam_hdr_t* h, const bam1_t* b) {
    const std::string line = format_record(h, b);
    std::vector<std::string> f;
    size_t i = 0;
    for (;;) {
        const size_t j = line.find('\t', i);
        f.push_back(line.substr(i, j == std::string::npos ? std::string::npos : j - i));
        if (j == std::string::npos) break;
        i = j + 1;
    }
    return f;
}

/// Aux field "TAG:TYPE:VALUE" as SAM text, or "" if absent.
inline std::string aux_text(const sam_hdr_t* h, const bam1_t* b, const std::string& tag) {
    const std::vector<std::string> f = record_fields(h, b);
    for (size_t i = 11; i < f.size(); ++i)
        if (f[i].compare(0, 3, tag + ":") == 0) return f[i];
    return {};
}

/// All aux tag names of a record, in order.
inline std::vector<std::string> aux_tags(const bam1_t* b) {
    std::vector<std::string> tags;
    for (const uint8_t* s = bam_aux_first(b); s; s = bam_aux_next(b, s))
        tags.emplace_back(reinterpret_cast<const char*>(s - 2), 2);
    return tags;
}

inline std::string seq_of(const bam1_t* b) {
    std::string s(static_cast<size_t>(b->core.l_qseq), 'N');
    for (int i = 0; i < b->core.l_qseq; ++i) s[static_cast<size_t>(i)] = seq_nt16_str[bam_seqi(bam_get_seq(b), i)];
    return s;
}

inline std::vector<uint8_t> qual_of(const bam1_t* b) {
    const uint8_t* q = bam_get_qual(b);
    return std::vector<uint8_t>(q, q + b->core.l_qseq);
}

/// A Read from SAM text (as ReadSource would produce for a single record, except
/// reverse-strand restoration, which the tests of ReadSource cover).
inline brewery::Read make_read(const std::string& name, const std::string& seq, const std::vector<uint8_t>& qual,
                               brewery::ReadKind kind = brewery::ReadKind::Single) {
    brewery::Read r;
    r.name = name;
    r.seq = seq;
    r.qual = qual;
    r.kind = kind;
    return r;
}

}  // namespace brewery_test

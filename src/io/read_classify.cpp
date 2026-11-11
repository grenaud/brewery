#include "io/read_classify.hpp"

#include <cctype>
#include <cerrno>
#include <cstring>

namespace brewery {

namespace {

bool starts_with(std::string_view s, std::string_view prefix) {
    return s.size() >= prefix.size() && s.compare(0, prefix.size(), prefix) == 0;
}

std::string_view without_mate_suffix(std::string_view name) {
    const size_t n = name.size();
    if (n > 2 && name[n - 2] == '/' && (name[n - 1] == '1' || name[n - 1] == '2'))
        return name.substr(0, n - 2);
    return name;
}

bool all_digits(std::string_view s) {
    if (s.empty()) return false;
    for (char c : s)
        if (!std::isdigit(static_cast<unsigned char>(c))) return false;
    return true;
}

}  // namespace

int strip_mate_suffix(std::string& name) {
    const size_t n = name.size();
    if (n > 2 && name[n - 2] == '/' && (name[n - 1] == '1' || name[n - 1] == '2')) {
        const int mate = name[n - 1] - '0';
        name.resize(n - 2);
        return mate;
    }
    return 0;
}

EndInfo classify_name_prefix(std::string_view name) {
    EndInfo e;
    if (starts_with(name, "M_") || starts_with(name, "MT_"))
        e.merged = true;
    else if (starts_with(name, "T_"))
        e.trimmed = true;
    return e;
}

bool has_fastp_merged_comment(std::string_view comment) {
    // Look for a whitespace-delimited token "merged_<digits>_<digits>".
    size_t i = 0;
    while (i < comment.size()) {
        while (i < comment.size() && std::isspace(static_cast<unsigned char>(comment[i]))) ++i;
        size_t j = i;
        while (j < comment.size() && !std::isspace(static_cast<unsigned char>(comment[j]))) ++j;
        std::string_view tok = comment.substr(i, j - i);
        if (starts_with(tok, "merged_")) {
            std::string_view rest = tok.substr(7);
            const size_t us = rest.find('_');
            if (us != std::string_view::npos && all_digits(rest.substr(0, us)) &&
                all_digits(rest.substr(us + 1)))
                return true;
        }
        i = j;
    }
    return false;
}

EndInfo classify_ff_tag(int64_t ff) {
    EndInfo e;
    e.merged = (ff & 2) != 0;
    e.trimmed = !e.merged && (ff & 1) != 0;
    return e;
}

EndInfo classify_unpaired_record(const bam1_t& b) {
    if (const uint8_t* ff = bam_aux_get(&b, "FF")) {
        errno = 0;
        const int64_t v = bam_aux2i(ff);
        if (errno == 0) {
            EndInfo e = classify_ff_tag(v);
            if (e.merged || e.trimmed) return e;
        }
    }
    return classify_name_prefix(bam_get_qname(&b));
}

bool is_casava_filtered(std::string_view comment) {
    const size_t colon = comment.find(':');
    return colon != std::string_view::npos && colon + 1 < comment.size() && comment[colon + 1] == 'Y';
}

bool bam_records_pair(const bam1_t& a, const bam1_t& b) {
    const uint16_t fa = a.core.flag, fb = b.core.flag;
    if (!(fa & BAM_FPAIRED) || !(fb & BAM_FPAIRED)) return false;
    const uint16_t sa = fa & (BAM_FREAD1 | BAM_FREAD2), sb = fb & (BAM_FREAD1 | BAM_FREAD2);
    const bool complementary =
        (sa == BAM_FREAD1 && sb == BAM_FREAD2) || (sa == BAM_FREAD2 && sb == BAM_FREAD1);
    if (!complementary) return false;
    return without_mate_suffix(bam_get_qname(&a)) == without_mate_suffix(bam_get_qname(&b));
}

}  // namespace brewery

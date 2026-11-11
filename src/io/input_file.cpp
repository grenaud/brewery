#include "io/input_file.hpp"

#include "util/error.hpp"

#include <cerrno>
#include <cstdlib>

namespace brewery {

const char* to_string(InputFormat fmt) {
    switch (fmt) {
        case InputFormat::Empty: return "empty";
        case InputFormat::Sam:   return "SAM";
        case InputFormat::Bam:   return "BAM";
        case InputFormat::Cram:  return "CRAM";
        case InputFormat::Fastq: return "FASTQ";
        case InputFormat::Fasta: return "FASTA";
    }
    return "unknown";
}

std::string display_name(const std::string& path) {
    return path == "-" ? std::string("standard input") : "'" + path + "'";
}

DetectedInput open_and_detect(const std::string& path) {
    DetectedInput in;
    errno = 0;
    in.file.reset(hopen(path.c_str(), "r"));
    if (!in.file)
        fail("cannot open %s: %s", display_name(path).c_str(),
             errno ? errno_message(errno).c_str() : "unknown error");

    if (hts_detect_format2(in.file.get(), path.c_str(), &in.hts_format) < 0)
        fail("cannot read %s: %s", display_name(path).c_str(),
             errno ? errno_message(errno).c_str() : "read error");

    const htsFormat& f = in.hts_format;
    switch (f.format) {
        case bam:          in.format = InputFormat::Bam; break;
        case sam:          in.format = InputFormat::Sam; break;
        case cram:         in.format = InputFormat::Cram; break;
        case fastq_format: in.format = InputFormat::Fastq; break;
        case fasta_format: in.format = InputFormat::Fasta; break;
        case empty_format: in.format = InputFormat::Empty; break;
        default: {
            char* desc = hts_format_description(&f);
            std::string d = desc ? desc : "unknown format";
            std::free(desc);
            if (f.compression == bzip2_compression || f.compression == xz_compression ||
                f.compression == zstd_compression)
                fail("%s is %s; only uncompressed, gzip and BGZF input is supported "
                     "(decompress it and pass '-' to read from a pipe)",
                     display_name(path).c_str(), d.c_str());
            fail("%s: unsupported input format (%s); expected BAM, SAM, CRAM, FASTQ or FASTA",
                 display_name(path).c_str(), d.c_str());
        }
    }
    if ((in.format == InputFormat::Fastq || in.format == InputFormat::Fasta) &&
        f.compression != no_compression && f.compression != gzip && f.compression != bgzf)
        fail("%s: compressed %s must be gzip or BGZF", display_name(path).c_str(),
             to_string(in.format));
    return in;
}

}  // namespace brewery

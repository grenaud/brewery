// Opening an input stream and sniffing its format without consuming it, so that
// pipes, '-' (stdin) and /dev/fd/N work in a single pass.
#pragma once

#include "io/hts_ptr.hpp"

#include <string>

namespace brewery {

enum class InputFormat { Empty, Sam, Bam, Cram, Fastq, Fasta };

const char* to_string(InputFormat fmt);

struct DetectedInput {
    HFilePtr file;          ///< open stream positioned at the start (detection only peeks)
    htsFormat hts_format{}; ///< htslib's detection result (format + compression)
    InputFormat format = InputFormat::Empty;
};

/// Opens `path` ('-' = stdin; /dev/fd/N and named pipes work like files) and detects
/// BAM / SAM / CRAM / FASTQ / FASTA and gzip/BGZF compression from the first bytes.
/// Throws brewery::Error for unreadable or unsupported input.
DetectedInput open_and_detect(const std::string& path);

/// Human-readable path for messages ("standard input" for '-').
std::string display_name(const std::string& path);

}  // namespace brewery

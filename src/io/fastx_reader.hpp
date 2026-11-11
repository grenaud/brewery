// Streaming FASTQ/FASTA reader (plain, gzip or BGZF) built on htslib's kseq.h + BGZF.
//
// htslib's own FASTQ-as-SAM reader is not used because it drops the comment
// (needed for fastp's "merged_" marker and Casava filtering) and turns any
// "/1" name into a paired record.
#pragma once

#include "io/input_file.hpp"

#include <cstdint>
#include <memory>
#include <string>

namespace brewery {

struct FastxRecord {
    std::string name;     ///< first word of the header line, without '@'/'>'
    std::string comment;  ///< rest of the header line (may be empty)
    std::string seq;      ///< as in the file
    std::string qual;     ///< ASCII qualities as in the file; empty for FASTA
};

class FastxReader {
public:
    /// Takes over a stream from open_and_detect() whose format is FASTQ, FASTA or Empty.
    /// `threads` > 0 enables BGZF decompression threads (BGZF input only).
    FastxReader(DetectedInput input, std::string path, int threads = 0);
    ~FastxReader();
    FastxReader(const FastxReader&) = delete;
    FastxReader& operator=(const FastxReader&) = delete;

    /// Opens and checks the format in one step.
    static std::unique_ptr<FastxReader> open(const std::string& path, int threads = 0);

    /// Reads the next record; false at end of input. Throws brewery::Error on
    /// malformed or truncated input.
    bool next(FastxRecord& rec);

    uint64_t records_read() const { return n_records_; }
    const std::string& path() const { return path_; }

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
    std::string path_;
    uint64_t n_records_ = 0;
};

}  // namespace brewery

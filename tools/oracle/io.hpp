// Reference and read input for the oracle.
#pragma once

#include <zlib.h>

#include <string>
#include <vector>

#include "common.hpp"

namespace oracle {

/// Loads `path`: bwa's `<path>.pac` + `<path>.ann` when both exist (and force_fasta is false),
/// otherwise the FASTA file itself (plain or gzip). Non-ACGT reference bases become
/// lrand48()&3 after srand48(11), in file order, which is what `bwa index` writes to .pac, so
/// both routes give the same bases. Empty contigs are rejected.
Reference load_reference(const std::string& path, bool force_fasta);

struct ReadRec {
    std::string name;            ///< first word, trailing /1 or /2 removed (as bwa aln does)
    std::vector<uint8_t> seq;    ///< nt4 codes, N = 4
};

/// Streaming FASTQ/FASTA reader (plain or gzip; "-" is stdin).
class ReadReader {
public:
    explicit ReadReader(const std::string& path);
    ~ReadReader();
    ReadReader(const ReadReader&) = delete;
    ReadReader& operator=(const ReadReader&) = delete;

    /// Reads the next record; false at end of input.
    bool next(ReadRec& rec);

private:
    bool get_line(std::string& line);   ///< false at EOF; strips "\n" and "\r"
    bool peek_line(std::string& line);

    gzFile fp_ = nullptr;
    std::string path_;
    std::string pending_;
    bool has_pending_ = false;
    std::vector<char> buf_;
    uint64_t n_records_ = 0;
};

}  // namespace oracle

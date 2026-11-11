// ReadSource: single-pass reader of BAM / SAM / CRAM / FASTQ(.gz) / FASTA that
// yields ReadUnits (a single/merged read, or a pair) in input order.
//
// Inputs: a path, '-' (stdin), /dev/fd/N or a named pipe. Nothing is ever
// re-opened or seeked, so one-shot streams work.
//
// Grouping rules
//   SAM/BAM/CRAM: secondary (0x100) and supplementary (0x800) records are skipped.
//     A record without 0x1 is a single read. A 0x1 record is paired with the
//     immediately following record if both have 0x1, the same QNAME and
//     complementary 0x40/0x80 bits (either order); otherwise it is a "lone mate",
//     aligned as a single read and counted (warning, never an error). QC-fail and
//     duplicate records are read like any other.
//   Two FASTQ files: record i of file 1 pairs with record i of file 2; the names
//     (without /1 /2) must match and both files must have the same length.
//   Interleaved FASTQ (-p): consecutive records with the same name (without /1 /2)
//     form a pair (bwa mem -p "smart pairing"); a record that does not pair is a
//     single read, or a lone mate if its name ended in /1 or /2.
//   One FASTQ/FASTA file: every record is a single read.
//
// Read kinds: unpaired reads are Merged if the BAM record has FF bit 1 (leeHom),
// the name starts with M_ or MT_ (AdapterRemoval), or the FASTQ comment contains
// fastp's "merged_<n>_<n>"; otherwise Single (with Read::trimmed for FF bit 0 / T_).
#pragma once

#include "io/input_file.hpp"
#include "io/read.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace brewery {

struct ReadSourceOptions {
    bool interleaved = false;    ///< -p: single FASTQ file holds both mates
    int threads = 0;             ///< extra htslib/BGZF decompression threads
    bool illumina13 = false;     ///< -I: FASTQ qualities are Phred+64
    int barcode_len = 0;         ///< -B: strip this many 5' bases into Read::barcode (FASTQ only)
    bool casava_filter = false;  ///< -Y: drop FASTQ reads whose Casava comment says filtered
    std::string cram_reference;  ///< reference FASTA for decoding aligned CRAM (optional)
};

struct ReadSourceStats {
    uint64_t records = 0;              ///< input records/FASTQ entries read (all files)
    uint64_t units = 0;                ///< ReadUnits produced
    uint64_t single = 0;               ///< single-read units of kind Single (incl. lone mates)
    uint64_t merged = 0;               ///< single-read units of kind Merged
    uint64_t pairs = 0;                ///< paired units
    uint64_t lone_mates = 0;           ///< mates without partner, aligned as single reads
    uint64_t skipped_secondary = 0;    ///< 0x100 records skipped
    uint64_t skipped_supplementary = 0;///< 0x800 records skipped
    uint64_t skipped_filtered = 0;     ///< reads dropped by -Y (Casava filter)
    uint64_t skipped_short = 0;        ///< reads not longer than the -B barcode, dropped
};

class ReadSource {
public:
    /// One input: SAM/BAM/CRAM, FASTQ, FASTQ.gz or FASTA.
    explicit ReadSource(const std::string& path, const ReadSourceOptions& opt = {});
    /// Two-file paired FASTQ (R1, R2). Both must be FASTQ/FASTA.
    ReadSource(const std::string& path1, const std::string& path2, const ReadSourceOptions& opt = {});
    ~ReadSource();
    ReadSource(ReadSource&&) noexcept;
    ReadSource& operator=(ReadSource&&) noexcept;
    ReadSource(const ReadSource&) = delete;
    ReadSource& operator=(const ReadSource&) = delete;

    /// Reads the next unit; returns false at end of input. Throws brewery::Error on
    /// malformed input or out-of-sync paired FASTQ files.
    bool next(ReadUnit& unit);

    /// Clears `batch` and fills it with up to `max_units` units, stopping early once
    /// `max_bases` bases are collected (0 = no base limit). Returns the number of units.
    size_t next_batch(std::vector<ReadUnit>& batch, size_t max_units, size_t max_bases = 0);

    InputFormat format() const;
    bool is_paired_fastq() const;

    /// SAM header of SAM/BAM/CRAM input (may have no lines and no @SQ); nullptr otherwise.
    const sam_hdr_t* header() const;
    /// Header text ("" for FASTQ/FASTA or a header-less BAM).
    const std::string& header_text() const;

    const ReadSourceStats& stats() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace brewery

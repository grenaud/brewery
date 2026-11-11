// Reads as produced by ReadSource and consumed by the engine and AlignmentWriter.
#pragma once

#include "io/hts_ptr.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace brewery {

/// What a read represents. Merged/Single/lone mates are aligned single-end;
/// Mate1/Mate2 only occur inside a paired ReadUnit.
enum class ReadKind : uint8_t {
    Single,  ///< single-end read, or a mate whose partner is missing (see Read::lone_mate)
    Merged,  ///< overlapping pair merged upstream (leeHom FF bit 1, M_/MT_ prefix, fastp merged_)
    Mate1,   ///< first segment of a pair (0x40 / R1 file / /1)
    Mate2,   ///< second segment of a pair (0x80 / R2 file / /2)
};

const char* to_string(ReadKind kind);

struct Read {
    /// Query name, with a trailing "/1" or "/2" removed (FASTQ always, BAM if 0x1 is set).
    std::string name;

    /// Bases in the ORIGINAL sequencing orientation: upper-case IUPAC letters, any other
    /// symbol replaced by 'N'. BAM records stored on the reverse strand (0x10) are
    /// reverse-complemented back. Use dna::nt4() for the 2-bit code.
    std::string seq;

    /// Raw Phred scores (no +33 offset), same orientation and length as seq.
    /// Empty when the input has no qualities (FASTA, or BAM QUAL '*' / 0xff).
    std::vector<uint8_t> qual;

    ReadKind kind = ReadKind::Single;

    /// Adapter-trimmed single read (leeHom FF bit 0, biohazard T_ prefix): both molecule
    /// ends are known, as for Merged. Never set for Merged or mates.
    bool trimmed = false;

    /// 0, or 1/2 when this Single read is a mate (0x1 + 0x40/0x80, or /1 /2 in interleaved
    /// FASTQ) whose partner was missing from the input. It is aligned single-end; the
    /// writer keeps the pairing flags and sets "mate unmapped".
    uint8_t lone_mate = 0;

    /// Barcode removed from the 5' end with `-B` (FASTQ only), written as BC:Z.
    std::string barcode;

    /// Original record for SAM/BAM/CRAM input (null for FASTQ/FASTA). Its aux tags are
    /// passed through to the output; its SEQ/QUAL/CIGAR/flags are not reused directly.
    BamPtr record;

    size_t length() const { return seq.size(); }
    bool has_qual() const { return !qual.empty(); }
    /// FLAG of the original record, 0 for FASTQ input.
    uint16_t input_flag() const { return record ? record->core.flag : 0; }
};

/// One alignment job: a single/merged read, or a pair.
struct ReadUnit {
    uint64_t id = 0;           ///< 0-based index of the unit in input order
    bool paired = false;
    bool mate2_first = false;  ///< input had mate 2 before mate 1; the writer keeps that order
    Read r1;                   ///< single/merged read, or mate 1 (kind Mate1)
    Read r2;                   ///< mate 2 (kind Mate2), only meaningful if paired

    size_t n_reads() const { return paired ? 2 : 1; }
    size_t n_bases() const { return r1.length() + (paired ? r2.length() : 0); }
};

}  // namespace brewery

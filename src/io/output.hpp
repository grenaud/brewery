// AlignmentWriter: SAM/BAM output in input order, with bwa-style records.
//
// Header: @HD VN:1.6 SO:unsorted, one @SQ per reference, the input's @RG lines
// (plus the -r read group), the input's @PG lines, a new @PG (ID brewery, made
// unique if needed) chained with PP to every end of the input's @PG chains, then
// the input's @CO lines. Input @HD/@SQ lines are dropped.
//
// Records (see RecordBuilder):
//   * FLAG keeps the input's 0x200 (QC fail) and 0x400 (duplicate) bits; pairing bits
//     come from the ReadUnit; 0x4/0x8/0x10/0x20/0x2 from the AlnResults.
//   * SEQ/QUAL are reverse-complemented/reversed when the read is mapped on the
//     reverse strand, otherwise written in the original sequencing orientation.
//   * Unmapped read of a pair whose mate is mapped: RNAME/POS and strand of the mate
//     (0x10 and reverse-complemented SEQ/QUAL when the mate is reverse, as bwa sampe).
//     Mapped read with unmapped mate: RNEXT/PNEXT = its own position (samtools/bwa).
//   * TLEN as bwa sampe: 5' end of mate minus 5' end of this read, when both
//     are mapped to the same reference; else 0.
//   * Aux: every input tag except the bwa alignment tags
//     AM CM MD NM SM X0 X1 XA XC XG XM XN XO XT YQ and BreWeRY's YD, then
//     RG (from -r, unless the record has one), BC (-B barcode), XC, and for mapped
//     reads XT NM XN SM AM X0 X1 XM XO XG MD XA YD.
//   * Lone mates (Read::lone_mate) keep their 0x1/0x40/0x80 bits and get 0x8.
#pragma once

#include "align/types.hpp"
#include "io/hts_ptr.hpp"
#include "io/read.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace brewery {

enum class OutputFormat { Sam, Bam, UncompressedBam };

struct WriterOptions {
    std::string path = "-";               ///< output path, '-' = stdout
    std::optional<OutputFormat> format;   ///< unset: BAM if path ends in .bam, else SAM
    int threads = 0;                      ///< extra htslib threads (BAM compression)
    std::string program_version;          ///< @PG VN
    std::string command_line;             ///< @PG CL (tabs/newlines are replaced by spaces)
    std::string description;              ///< @PG DS if non-empty (e.g. the --damage auto estimate)
    std::string read_group;               ///< bwa -r line, e.g. "@RG\\tID:x\\tSM:y" (literal \t allowed)
};

OutputFormat resolve_output_format(const WriterOptions& opt);

struct ReadGroup {
    std::string line;  ///< "@RG\tID:..." with real tabs
    std::string id;
};

/// Parses a bwa-style -r argument: must start with "@RG", contain "ID:", and may use the
/// two-character escape "\t" for tabs. Throws UsageError if malformed.
ReadGroup parse_read_group(std::string_view arg);

/// Builds the output header described above. `rg_id` receives the ID of the -r read
/// group ("" if none) that records without an RG tag get.
SamHeaderPtr build_output_header(const std::vector<RefSeq>& refs, std::string_view input_header_text,
                                 const WriterOptions& opt, std::string* rg_id);

/// Turns Read + AlnResult into a bam1_t. Separate from the writer so it can be tested
/// without files. Engine bugs (tid out of range, CIGAR length != read length) throw
/// std::logic_error.
class RecordBuilder {
public:
    RecordBuilder(const std::vector<RefSeq>& refs, std::string rg_id = {});

    void build_single(const Read& read, const AlnResult& aln, bam1_t* out);
    void build_mate(const Read& self, const AlnResult& self_aln, const Read& mate,
                    const AlnResult& mate_aln, const PairInfo& pair, bam1_t* out);

private:
    struct Core;
    /// `rev`: write SEQ/QUAL reverse-complemented (a reverse-strand read, or an unmapped mate
    /// placed on its reverse-strand mate).
    void build(const Read& read, const AlnResult& aln, const Core& core, std::string_view barcode, bool rev,
               bam1_t* out);
    void validate(const Read& read, const AlnResult& aln) const;

    const std::vector<RefSeq>& refs_;
    std::string rg_id_;
    std::string seq_;
    std::vector<uint8_t> qual_;
    std::vector<uint32_t> cigar_;
    std::string barcode_;
};

class AlignmentWriter {
public:
    /// Opens the output and writes the header. `input_header_text` is the input's SAM
    /// header text (ReadSource::header_text(); "" for FASTQ).
    AlignmentWriter(const WriterOptions& opt, const std::vector<RefSeq>& refs,
                    std::string_view input_header_text = {});
    ~AlignmentWriter();  ///< closes if close() was not called (errors are only logged)
    AlignmentWriter(const AlignmentWriter&) = delete;
    AlignmentWriter& operator=(const AlignmentWriter&) = delete;

    /// Writes the record(s) of one unit; pairs are written in input order.
    void write(const ReadUnit& unit, const UnitResult& result);
    void write_single(const Read& read, const AlnResult& aln);
    void write_pair(const Read& mate1, const AlnResult& aln1, const Read& mate2, const AlnResult& aln2,
                    const PairInfo& pair, bool mate2_first = false);

    /// Flushes and closes; throws brewery::Error on I/O failure.
    void close();

    uint64_t records_written() const { return n_written_; }
    const sam_hdr_t* header() const { return header_.get(); }
    OutputFormat format() const { return format_; }

private:
    void emit();

    std::vector<RefSeq> refs_;
    std::string path_;
    OutputFormat format_;
    SamHeaderPtr header_;
    HtsFilePtr fp_;  // declared after header_: closed before the header is freed
    std::unique_ptr<RecordBuilder> builder_;
    BamPtr rec_;
    uint64_t n_written_ = 0;
};

}  // namespace brewery

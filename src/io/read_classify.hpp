// Pure functions that classify reads from names, comments, tags and flags.
// Kept separate from ReadSource so they can be unit-tested without files.
#pragma once

#include <htslib/sam.h>

#include <string>
#include <string_view>

namespace brewery {

/// Removes a trailing "/1" or "/2" (as bwa does). Returns 1 or 2 if removed, else 0.
int strip_mate_suffix(std::string& name);

struct EndInfo {
    bool merged = false;   ///< overlapping pair merged into one read
    bool trimmed = false;  ///< adapter-trimmed single read
};

/// Read-name prefixes: "M_" / "MT_" (AdapterRemoval collapsed / collapsed+truncated,
/// biohazard merged) mean merged; "T_" (biohazard) means adapter-trimmed.
EndInfo classify_name_prefix(std::string_view name);

/// fastp --merge writes "merged_<n1>_<n2>" into the FASTQ comment.
bool has_fastp_merged_comment(std::string_view comment);

/// leeHom / biohazard FF:i bits: 1 = trimmed, 2 = merged.
EndInfo classify_ff_tag(int64_t ff);

/// Merged/trimmed status of an unpaired BAM record: FF tag, then name prefix.
EndInfo classify_unpaired_record(const bam1_t& b);

/// Casava 1.8 comment "<mate>:<Y|N>:<control>:<index>": true if the filter field is Y
/// (bwa aln -Y semantics: the character after the first ':' is 'Y').
bool is_casava_filtered(std::string_view comment);

/// BAM pairing rule: both records have 0x1, the same QNAME (ignoring a /1 /2 suffix)
/// and complementary first/last-segment bits (one is 0x40 only, the other 0x80 only).
bool bam_records_pair(const bam1_t& a, const bam1_t& b);

}  // namespace brewery

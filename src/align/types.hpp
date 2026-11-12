// Result types exchanged between the alignment engine and AlignmentWriter.
//
// The engine fills one UnitResult per ReadUnit (same index in the batch); the
// writer turns it into SAM/BAM records. Everything here is in SAM conventions:
// forward-strand reference coordinates, 0-based leftmost position, CIGAR in
// reference order. The engine never reverse-complements SEQ/QUAL for output;
// it only says `reverse = true` and the writer does it.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace brewery {

/// One reference sequence of the index; its position in the vector is the SAM tid.
struct RefSeq {
    std::string name;
    int64_t length = 0;
};

/// Alignment of one read. Default-constructed = unmapped.
struct AlnResult {
    bool mapped = false;
    int32_t tid = -1;      ///< index into the RefSeq vector
    int64_t pos = -1;      ///< 0-based leftmost reference position of the alignment
    bool reverse = false;  ///< read aligned to the reverse strand (0x10)
    uint8_t mapq = 0;

    /// BAM-encoded CIGAR (len << 4 | op, BAM_CMATCH etc.). Its query length must equal
    /// the read length. Empty for a mapped read means "<read length>M" (as bwa).
    std::vector<uint32_t> cigar;

    // bwa aln tags (written for mapped reads only)
    int nm = 0;            ///< NM: edit distance (substitutions incl. damage + inserted/deleted bases)
    std::string md;        ///< MD string without "MD:Z:"; omitted if empty
    char xt = 'U';         ///< XT: U unique, R repeat, N too many ambiguous ref bases, M mate-rescued
    int x0 = 0;            ///< X0: number of best hits (not written for XT:M)
    int x1 = 0;            ///< X1: number of suboptimal hits (not written for XT:M or !write_x1)
    int xm = 0;            ///< XM: number of mismatches, damage-compatible ones included
    int xo = 0;            ///< XO: number of gap opens
    int xg = 0;            ///< XG: number of gap opens + gap extensions (bwa: n_gapo + n_gape)
    int n_damage = 0;      ///< YD:i (BreWeRY): substitutions explained by damage (ref C->read T, ref G->read A)
    /// Not written: the damageable reference sites of the alignment (ref C read as C/T, ref G read as
    /// G/A; DiffCounts::n_damageable), and whether only the damage rule (b) accepts it (more
    /// differences than bwa's budget). --damage auto estimates delta from them (damage_auto.hpp).
    /// Not set for a mate placed by the Smith-Waterman rescue (XT:M).
    int n_damageable = 0;
    bool rule_b_only = false;

    // Optional bwa extras
    bool write_x0 = true;  ///< bwa omits X0 and X1 for a mate-rescued hit, also when XT is N
    bool write_x1 = true;  ///< bwa omits X1 when X0 exceeds -R
    int xn = 0;            ///< XN: ambiguous reference bases in the aligned window; written if > 0
    int sm = -1;           ///< SM: single-end mapping quality (paired mode); written if >= 0
    int am = -1;           ///< AM: smaller single-end MAPQ of the pair; written if >= 0
    std::string xa;        ///< XA alternative hits without "XA:Z:" ("chr,+pos,CIGAR,NM;..."); written if non-empty

    /// XC: read length kept after -q quality trimming; written (mapped or not) when
    /// 0 <= clip_len < read length. -1 = no trimming.
    int clip_len = -1;
};

/// Pair-level decisions for a paired ReadUnit.
struct PairInfo {
    bool proper = false;  ///< 0x2: both mates mapped as a proper pair (bwa sampe's pairing or rescue)
};

/// Engine output for one ReadUnit. r2 and pair are ignored for unpaired units.
struct UnitResult {
    AlnResult r1;
    AlnResult r2;
    PairInfo pair;
};

}  // namespace brewery

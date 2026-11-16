// DNA-space verification of RY candidates (docs/DESIGN.md §5).
//
// A candidate is an occurrence of the search string S = revcomp(read) in T (a row of an
// RY hit, located with RyIndex::sa). The verifier converts it to a forward coordinate and
// strand (Reference::sa_to_fwd), compares the read to the 2-bit reference and classifies
// each substitution in REFERENCE orientation:
//   x = ref ^ read (2-bit codes, read base as aligned on the forward strand)
//   x == 0          match
//   x == 2          transition: damage-compatible iff ref == C (C->T) or ref == G (G->A);
//                   ref T->C and A->G are non-damage
//   x == 1 or 3     transversion
//   read N          non-damage mismatch (as bwa)
// {C->T, G->A} is closed under reverse complement, so the constant-delta model needs no
// strand bookkeeping.
//
// Ungapped RY hits (n_gapo == 0) are compared base by base at the located position.
// Gapped hits are re-aligned with a banded DP over a reference window around the
// position: read end-to-end, damage-aware substitution costs, affine gaps, at most
// max_gapo gap opens and max_gape extensions, no gap within indel_end_skip of the read
// ends (bwa's admissible-set rules, spec §3.10 A2/A3/A6), ties resolved to left-aligned
// gaps like bwa_refine_gapped (spec §4.5). The CIGAR/MD/NM of a gapped hit are then
// produced as bwa produces them (VerifyParams::refine_like_bwa). The window starts at the RY
// path's leftmost forward position, which the DNA alignment keeps: every verified alignment
// belongs to the locus (strand, leftmost position) of its RY hit, so two loci a few bases
// apart are never merged into the better one. It extends window_pad() bases past the path's
// right end (clipped to the contig), where the alignment may end anywhere; among equally
// good alignments the one ending closest to the RY path's end wins (banded.hpp).
//
// Candidates whose RY span crosses the F|rc(F) junction or a contig end are rejected (bwa
// prints the latter with flag 0x4, i.e. unmapped). Reference N holes keep the random bases
// bwa put in the .pac; their count under the alignment is reported for XN / XT:N.
#pragma once

#include "align/scoring.hpp"
#include "index/reference.hpp"

#include <algorithm>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace brewery {

struct VerifyParams {
    ScoringParams scoring;
    int max_gapo = 1;
    int max_gape = 6;
    int indel_end_skip = 5;
    bool log_gap = false;  ///< -L: bwa's log-scaled end-skip margin for later gap operations
    /// CIGAR, MD and NM of a gapped hit as bwa prints them: from bwa_refine_gapped's
    /// ksw_global over the verified span (refine.hpp), which may move a gap into the end-skip
    /// margin, trade gaps for mismatches, soft-clip a terminal insertion or drop a terminal
    /// deletion (moving pos). false: from the verified alignment itself, gaps left-aligned.
    /// The counts (diffs, score, n_diff; bwa's XM/XO/XG) always describe the verified alignment,
    /// as bwa's describe its search alignment.
    bool refine_like_bwa = true;
    /// Fill DnaAln::md, nm and n_ambiguous in verify(). The engine turns it off and calls fill_md() for the
    /// alignments it prints: most verified candidates are never printed, and the MD string was
    /// the largest single cost of verification (docs/STEPS.md, Step 3).
    bool with_md = true;
};

/// One DNA-verified alignment of a read.
struct DnaAln {
    int tid = -1;
    int64_t pos = -1;            ///< 0-based leftmost forward coordinate (contig-relative, SAM POS-1)
    int64_t fwd_pos = -1;        ///< same position in F coordinates
    /// Leftmost F position of the verified alignment: the locus (with `reverse`), i.e. the RY
    /// hit's. It differs from fwd_pos only when bwa's refinement dropped a leading deletion.
    int64_t aln_pos = -1;
    bool reverse = false;
    int64_t ref_len = 0;         ///< reference bases covered by `cigar`
    /// Reference bases of the verified alignment, before any refinement: bwa's len + ref_shift.
    int64_t aln_len = 0;
    std::vector<uint32_t> cigar; ///< BAM-encoded M/I/D (and S at the ends after refinement),
                                 ///< reference order; empty = ungapped <len>M
    DiffCounts diffs;
    int score = 0;               ///< dna_score(diffs)
    int n_diff = 0;              ///< dna_diffs(diffs)
    int nm = 0;                  ///< substitutions (incl. damage) + inserted + deleted bases
    std::string md;              ///< SAM MD string (md, nm and n_ambiguous: empty/0 until
                                 ///< fill_md() when !with_md)
    int64_t n_ambiguous = 0;     ///< reference N-hole bases under the alignment (XN)
};

/// A read packed for word-at-a-time ungapped verification (Reference::word32 layout: 32 bases
/// per word, first base in the two most significant bits): the read as it aligns to the forward
/// strand in each orientation, with its N positions as a lane mask (bit 62 - 2j of a word for
/// base j; an N is packed as A).
struct PackedRead {
    int len = 0;
    std::vector<uint64_t> bases[2], n_lanes[2];  ///< [0]: the read, [1]: its reverse complement

    /// `read`: 2-bit codes (4 = N) in the original orientation, as Verifier::verify takes it.
    void assign(const uint8_t* read, int len);
};

/// Counts of the ungapped alignment of a packed read orientation against F[pos, pos + len):
/// the same as count_ungapped() on the unpacked bases.
DiffCounts count_ungapped_packed(const Reference& ref, int64_t pos, const PackedRead& r, bool reverse);

/// The oracle's canonical gap placement (ORACLE.md §2.6) as a three-way comparison (< 0: a
/// first) of two alignments of one read (length `len`) on the same strand: the op strings read
/// from the read's 3' end (the CIGAR's last op on the forward strand, its first on the reverse),
/// ranked M < D < I forward and D < I < M reverse; a soft clip (bwa's refinement) ranks before
/// all of them; an empty CIGAR is <len>M.
int compare_gap_placement(const DnaAln& a, const DnaAln& b, int len);

/// The oracle's representative order of a locus (ORACLE.md §2.6) on what the verifier reports:
/// score, window differences, all differences, gap opens, gap extensions, most damageable
/// sites, then the canonical gap placement and the position (equal CIGARs at one position are
/// one alignment, so the MD string never decides). It is a strict
/// weak order in which only identical alignments tie, so the representative of a locus does not
/// depend on the order its candidates are verified in (which row mode and text mode change).
bool better_representative(const DnaAln& a, const DnaAln& b, int len);

/// The gapped windows of one read in which the verifier found no accepted alignment, as
/// (strand, leftmost position, window end). Every gapped window of a strand and leftmost position
/// starts there (the DP pins that end) and differs only in how far it reaches, so a window that
/// ends no further than a rejected one holds a subset of its alignments and is rejected without a
/// DP. The engine keeps one per worker and clears it for every read; a damaged read that the
/// positional model rejects reaches the same locus through many gapped RY paths.
struct GappedRejects {
    /// window start (2 * pos + reverse) -> the furthest rejected end at that start. A hash map:
    /// a rejected read can collect 10^5 windows, which a linear scan made quadratic.
    std::unordered_map<int64_t, int64_t> ends;
    void clear() {
        // clear() writes every bucket: after a read with many windows, give the table back.
        if (ends.bucket_count() > 4096) std::unordered_map<int64_t, int64_t>().swap(ends);
        else ends.clear();
    }
    static int64_t key(bool reverse, int64_t pos) { return 2 * pos + (reverse ? 1 : 0); }
    bool covers(bool reverse, int64_t pos, int64_t end) const {
        const auto it = ends.find(key(reverse, pos));
        return it != ends.end() && end <= it->second;
    }
    void add(bool reverse, int64_t pos, int64_t end) {
        const auto r = ends.emplace(key(reverse, pos), end);
        if (!r.second) r.first->second = std::max(r.first->second, end);
    }
};

/// The calling thread's verification work so far (GappedAligner::work_cells / work_labels of its
/// per-thread DP space): counters that only grow; a read's work is the difference across it.
struct VerifyWork {
    uint64_t cells = 0, labels = 0;
};
VerifyWork thread_verify_work();

class Verifier {
public:
    Verifier(const Reference& ref, const VerifyParams& p);

    /// Replaces the parameters (Engine::restart_with_damage: a new --damage).
    void set_params(const VerifyParams& p) { p_ = p; }

    /// `read`: 2-bit codes (4 = N) in the ORIGINAL read orientation, length `len`.
    /// `sa_pos`: SA value of the candidate row; n_ins/n_del: the RY path's gap counts
    /// (ref_len estimate = len + n_del - n_ins); `gapped`: whether to run the banded DP
    /// (it also runs when n_ins != n_del, since then the span is not ungapped).
    /// Returns false if the candidate is invalid (junction-spanning, crossing a contig
    /// end, no admissible alignment in the window); otherwise fills `out`.
    bool verify(const uint8_t* read, int len, uint64_t sa_pos, int n_ins, int n_del, bool gapped,
                DnaAln& out) const;

    /// As above, but only alignments that accept(diffs, max_diff, rule, scoring, ry_max_diff)
    /// takes are returned: for a gapped candidate the lowest-score accepted alignment in the
    /// window (GappedAligner::align_accepted), so a window whose lowest-score alignment is
    /// rejected (e.g. heavy damage, or more RY differences than the search's budget) still
    /// yields the admissible one; false if none is accepted.
    bool verify(const uint8_t* read, int len, uint64_t sa_pos, int n_ins, int n_del, bool gapped, int max_diff,
                int ry_max_diff, const DamageRule& rule, DnaAln& out) const;

    /// As above with `packed` = PackedRead of `read`: an ungapped candidate is then compared a
    /// word at a time (without with_md; the result is the same). `rejects` (optional, per read and
    /// rule): gapped windows already known to hold no accepted alignment (GappedRejects).
    bool verify(const uint8_t* read, const PackedRead& packed, int len, uint64_t sa_pos, int n_ins, int n_del,
                bool gapped, int max_diff, int ry_max_diff, const DamageRule& rule, DnaAln& out,
                GappedRejects* rejects = nullptr) const;

    /// The lowest-score accepted alignment of a gapped candidate's window whose window
    /// differences (dna_diffs) are at most win_diff (GappedAligner::align_accepted's win_diff);
    /// false if there is none. The engine asks it for a locus whose verified alignments all lie
    /// outside the reporting window by their differences alone (ORACLE.md §2.7).
    bool verify_in_window(const uint8_t* read, int len, uint64_t sa_pos, int n_ins, int n_del, int max_diff,
                          int ry_max_diff, const DamageRule& damage, int win_diff, DnaAln& out) const;

    /// Fills a.md, a.nm and a.n_ambiguous of an alignment verify() returned for `read` (original orientation,
    /// as passed to verify()), whatever VerifyParams::with_md says.
    void fill_md(const uint8_t* read, int len, DnaAln& a) const;

    /// Reference bases added past the right end of the RY path's span to form the window of
    /// a gapped candidate: max_gapo + max_gape, the largest total gap length (bwa's max_gape
    /// counts extensions over all gaps). Completeness needs no pad at all: a DNA alignment
    /// projects onto an RY path with exactly its span, which the search reports. The pad
    /// lets the DNA alignment keep the locus of the RY path while placing or trading its gaps
    /// differently (an RY deletion that is a DNA insertion moves the other end by 2), so
    /// the RY paths of one locus converge on one DNA alignment.
    int window_pad() const;

private:
    const Reference& ref_;
    VerifyParams p_;
};

}  // namespace brewery

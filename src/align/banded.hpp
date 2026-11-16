// DNA-space alignment kernels behind Verifier (verify.hpp): base classification, alignment
// counts, MD/NM, and the constrained banded DP that re-aligns gapped RY hits. They work on
// plain 2-bit arrays (A=0 C=1 G=2 T=3, read N=4) and never touch the index.
#pragma once

#include "align/scoring.hpp"

#include <climits>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace brewery {

enum class BaseClass : uint8_t { Match = 0, Damage = 1, Other = 2 };

/// Class of reference base `ref` aligned to read base `read`, both on the same strand.
/// Damage is ref C -> read T or ref G -> read A; the set is closed under reverse complement,
/// so classifying the read against the reverse-complemented reference gives the same class.
/// A read N (or a reference code > 3, which a .pac never holds) is a non-damage mismatch.
constexpr BaseClass classify_base(uint8_t ref, uint8_t read) {
    if (read > 3 || ref > 3) return BaseClass::Other;
    const unsigned x = static_cast<unsigned>(ref ^ read);
    if (x == 0) return BaseClass::Match;
    return x == 2 && (ref == 1 || ref == 2) ? BaseClass::Damage : BaseClass::Other;
}

/// A damageable site (counted in DiffCounts::n_damageable): reference C read as C/T, or
/// reference G read as G/A, i.e. a C/G reference base whose read base has the same RY class.
constexpr bool is_damageable(uint8_t ref, uint8_t read) {
    return (ref == 1 || ref == 2) && read <= 3 && ((ref ^ read) & 1) == 0;
}

/// The damageable sites of one alignment under the positional model (DESIGN §5.6): fills
/// DiffCounts::dmg_score (summed DamageProfile::cost of the damage events) and dmg_tail
/// (poisson_binomial_tail over the sites in increasing read position). Sites are added in
/// increasing or, with `descending`, decreasing read position.
class DamageSites {
public:
    void reset(const DamageProfile& prof, bool descending) {
        prof_ = &prof;
        descending_ = descending;
        p_.clear();
        score_ = 0;
    }
    /// A damageable site at read position i (read orientation) whose read base is b (0..3).
    void add(int i, uint8_t b, bool damaged) {
        p_.push_back(prof_->delta(i, b));
        if (damaged) score_ += prof_->cost(i, b);
    }
    /// Sets d.dmg_score, and d.dmg_tail = P(X >= d.n_damage) when with_tail (else -1).
    void finish(DiffCounts& d, bool with_tail);

private:
    const DamageProfile* prof_ = nullptr;
    bool descending_ = false;
    std::vector<double> p_;
    int score_ = 0;
};

/// Counts of the ungapped alignment of read[0, len) against ref[0, len) (same strand).
/// With a positional profile (`prof` non-null and positional) also dmg_score and dmg_tail: `read`
/// is then oriented to `ref`'s strand, and `reverse` says that this is the reverse complement of
/// the read (read position len-1-k, read base 3 - read[k]).
DiffCounts count_ungapped(const uint8_t* read, int len, const uint8_t* ref, const DamageProfile* prof = nullptr,
                          bool reverse = false);

/// Counts of an alignment: `cigar` is BAM-encoded M/I/D (empty = `len`M), `read` and `ref`
/// are on the same strand and `ref` points at the alignment's first reference base. Each
/// I or D run is one gap open plus (length - 1) extensions, as bwa counts them. `prof` and
/// `reverse` as for count_ungapped.
DiffCounts count_aligned(const std::vector<uint32_t>& cigar, const uint8_t* read, int len, const uint8_t* ref,
                         const DamageProfile* prof = nullptr, bool reverse = false);

/// SAM MD (without "MD:Z:") and NM of an alignment, exactly as bwa_cal_md1 writes them
/// (spec §4.6); arguments as for count_aligned, with the read oriented to the forward strand.
/// The CIGAR may also hold soft clips (S), which bwa_refine_gapped can produce.
void compute_md_nm(const std::vector<uint32_t>& cigar, const uint8_t* read, int len, const uint8_t* ref,
                   std::string& md, int& nm);

/// BAM CIGAR of an op string ('M', 'I', 'D'); `reverse` reverses the op order first (the
/// ops of a reverse-strand read in read order become the CIGAR in reference order).
std::vector<uint32_t> cigar_from_ops(const std::vector<char>& ops, bool reverse);

/// Moves every gap of a forward-strand alignment (`cigar` in reference order, `read` oriented
/// to the forward strand, `ref` at the alignment's first reference base) to its leftmost
/// equivalent position: a deletion shifts left while the reference base before it equals its
/// last deleted base, an insertion while the read base before it equals its last inserted
/// base. Each shift leaves every aligned (reference, read) pair unchanged, so the counts do
/// not change; one aligned base always stays before each gap. bwa_refine_gapped's ksw_global
/// places gaps this way (spec §4.5) without the end-skip rule, which constrains only bwa's
/// search: a gap the search put just inside the margin is shifted further left in bwa's CIGAR.
/// With `insertions` false only deletions move: shifting an insertion moves the aligned base to
/// another read position, which changes its cost under the positional damage model (a deletion
/// shift keeps the reference base of every read position).
void left_align_gaps(std::vector<uint32_t>& cigar, const uint8_t* read, const uint8_t* ref, bool insertions = true);

/// bwa aln's constraints on gaps (spec §3.5, §3.10 A2/A3/A6).
struct GapRules {
    int max_gapo = 1;        ///< -o
    int max_gape = 6;        ///< -e: gap extensions summed over all gaps
    int indel_end_skip = 5;  ///< -i
    bool log_gap = false;    ///< -L
};

/// One gapped alignment problem in READ order (5' -> 3' as sequenced).
struct GappedProblem {
    const uint8_t* read = nullptr;    ///< codes 0..3, 4 = N
    int len = 0;
    const uint8_t* target = nullptr;  ///< reference window on the read's strand, codes 0..3
    int tlen = 0;
    /// The target is the reverse complement of a forward-strand window (the read is on the
    /// reverse strand). Only tie-breaking depends on it: gaps go left on the FORWARD strand.
    bool reverse = false;
    /// Preferred target column (exclusive end) for the read's 3' end, normally the RY path's
    /// end: among equally good alignments the one ending closest to it wins, so the copies of
    /// a tandem repeat inside one window are not collapsed onto one of them.
    int anchor_end = 0;
    /// The alignment must start at target column 0 (pin_beg) / end at column tlen (pin_end)
    /// instead of anywhere in the target. Verifier pins the read's leftmost forward position,
    /// which keeps the locus of the RY hit.
    bool pin_beg = false;
    bool pin_end = false;
    /// Positional damage model (DESIGN §5.6; null or constant: s_dmg per damage event): a damage
    /// event at read index a costs damage->cost(a, read[a]), the alignments' DiffCounts carry
    /// dmg_score and dmg_tail, and align_accepted's rule (b) uses the Poisson-binomial tail (the
    /// DamageRule must then be positional with this profile).
    const DamageProfile* damage = nullptr;
};

struct GappedAln {
    int tbeg = 0, tend = 0;  ///< target columns covered: [tbeg, tend)
    std::vector<char> ops;   ///< 'M', 'I', 'D' in read order
    DiffCounts diffs;
    int score = 0;           ///< dna_score(diffs)
};

/// Banded DP over (read position, target column, gap opens, gap extensions[, counted
/// mismatches]): the read is aligned end to end, the target is free at both ends unless
/// GappedProblem::pin_beg / pin_end fix one of them.
///
/// Admissible alignments are exactly those bwa aln's search can produce (spec §3.5):
///  * at most max_gapo gap opens and max_gape extensions in total; a gap of length g costs
///    s_gapo + (g-1)*s_gape and counts as 1 open + (g-1) extensions;
///  * an insertion never touches a deletion (bwa opens gaps from the M state only);
///  * every gap operation passes bwa's end-skip test (bwtgap.c:216-217) with the search's
///    own coordinates: i = len-1-a, i >= iskip+t' and len-i >= iskip+t', where a is the read
///    index of the inserted base or of the first read base after the deletion (read order),
///    t is the number of gap operations before it in read order (earlier bases of the same
///    gap included) and t' = t, or int_log2(t)/2+1 with -L. The search consumes the read from
///    its 5' end on both strands, hence the read-order DP;
///  * no gap at either end of the read.
/// Substitutions cost s_mm (s_dmg for damage, or the positional cost of GappedProblem::damage);
/// read N is a non-damage mismatch.
///
/// Ties are broken in this order: lowest score; 3' end closest to anchor_end, then the end
/// that is leftmost on the forward strand; fewest gap opens, extensions, counted mismatches;
/// finally gaps leftmost on the forward strand, by a traceback from the read's 3' end that
/// prefers M > D > I on the forward strand (it walks right to left, as ksw_global does for
/// bwa_refine_gapped) and D > I > M on the reverse strand (it walks left to right). In
/// forward-strand op order, the chosen alignment is therefore the one whose op string read
/// backwards is lexicographically greatest under M > D > I (forward strand), or whose op
/// string is lexicographically greatest under D > I > M (reverse strand).
///
/// Not thread-safe: one instance per thread (it keeps its work arrays between calls).
class GappedAligner {
public:
    GappedAligner();
    ~GappedAligner();
    GappedAligner(const GappedAligner&) = delete;
    GappedAligner& operator=(const GappedAligner&) = delete;

    /// Lowest-score admissible alignment; false if none fits in the target.
    bool align(const GappedProblem& pb, const GapRules& rules, const ScoringParams& sp, GappedAln& out);

    /// Lowest-score admissible alignment that accept() takes with this max_diff, RY budget
    /// (ry_max_diff, see ry_diffs) and rule (b) test; false if there is none. Exact for both
    /// acceptance rules: when the lowest-score alignment is rejected, a counting DP finds the
    /// best rule-(a) alignment and a Pareto DP over (damage events, damageable sites) the best
    /// rule-(b) one, both with a layer dimension for the RY mismatches when ry_max_diff <
    /// max_diff. Ties between them follow the end and gap-count order of align(). With the
    /// positional model the rule-(b) labels are (damage events, damageable sites, damage score,
    /// tail vector P(X >= t), t <= k_cap) under componentwise dominance (banded.cpp).
    ///
    /// With win_diff < max_diff only alignments with dna_diffs <= win_diff count (the reporting
    /// window's difference cap, ORACLE.md §2.7): the lowest-score accepted alignment in the window,
    /// which the engine needs for a locus whose lowest-score alignment has more window
    /// differences than another accepted alignment of it. Rule (a) then gets a third layer counter
    /// (non-damage mismatches) and rule (b) runs with max_diff = win_diff.
    bool align_accepted(const GappedProblem& pb, const GapRules& rules, const ScoringParams& sp, int max_diff,
                        int ry_max_diff, const DamageRule& rule, GappedAln& out, int win_diff = INT_MAX);

    /// Fewest unit-cost differences (substitutions plus inserted and deleted bases) of the
    /// whole read against any substring of the target, by Myers' bit-vector algorithm in
    /// O(tlen * ceil(len / 64)) word operations; pins and gap rules are ignored. With
    /// `damage_free`, damage substitutions (classify_base) cost nothing. A lower bound on
    /// n_mm_other + n_gapo + n_gape (plus n_damage unless damage_free) of every admissible
    /// alignment, which align_accepted uses to reject candidates before any DP in GAPE mode.
    int min_differences(const GappedProblem& pb, bool damage_free);
    /// The same with only RY mismatches (transversions, read N) and gap bases counted: a lower
    /// bound on the RY differences (ry_diffs) of every admissible alignment in GAPE mode.
    int min_ry_differences(const GappedProblem& pb);

    /// Work counters of this aligner (never reset; callers take differences): DP cells filled
    /// (score and counting passes, every layer and state) and labels created by the rule (b)
    /// passes (a positional label counts its tail vector, k_cap + 1 values). Deterministic for a
    /// given problem, so a per-read budget on them does not depend on timing or threads.
    uint64_t work_cells() const;
    uint64_t work_labels() const;

private:
    int min_unit_differences(const GappedProblem& pb, int mode);
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace brewery

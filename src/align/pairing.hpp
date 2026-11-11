// bwa sampe's pair logic (bwape.c of bwa 0.7.17, docs/research/bwa_aln_spec.md §5) on
// BreWeRY's verified hits: the per-batch insert-size model (infer_isize), FR pairing with
// the pair MAPQ rules (pairing), and the Smith-Waterman mate rescue (bwa_paired_sw,
// bwa_sw_core).
//
// Positions are bwa's: forward-strand coordinates in F (the contigs concatenated), the
// leftmost base of the verified alignment before refinement (bwa_sa2pos). Scores are
// BreWeRY's internal units (10 x bwa's, scoring.hpp), so sampe's pair score
// "(score_u + score_v) * 10" is the plain sum of two internal scores and its "s_mm * 10" is
// ScoringParams::s_mm. Lengths are the -q trimmed lengths (bwa p->len) unless named full_len.
//
// Deliberate differences from bwa: two hits on different contigs never form a pair, and a
// rescue window is clipped to the anchor's contig (bwa pairs and rescues across the
// boundary of adjacent contigs and then flags the read unmapped).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace brewery {

class Reference;

/// isize_info_t. avg < 0: no estimate, so no mate rescue; high == 0: pairs are bounded by
/// --max-insert instead of high_bayesian. infer_insert_size() leaves high set without an
/// estimate in one failure mode, exactly as bwa (then nothing pairs).
struct InsertSizeModel {
    double avg = -1.0;
    double std = -1.0;
    double ap_prior = 0.0;      ///< prior of a chimeric pair, for the rescue's penalty
    int64_t low = 0;
    int64_t high = 0;
    int64_t high_bayesian = 0;  ///< the maximum insert size of a proper pair
};

/// infer_insert_size() with the diagnostics bwa prints.
struct InsertSizeEstimate {
    InsertSizeModel model;
    bool ok = false;
    std::string failure;     ///< why there is no estimate (empty if ok)
    int n_good = 0;          ///< pairs with both MAPQ >= 20 and insert < 100000
    int n_used = 0;          ///< of those, inside [low, high] (mean and sd)
    int p25 = 0, p50 = 0, p75 = 0;
    double skewness = 0.0, kurtosis = 0.0;
    double sigma = 0.0;      ///< high_bayesian = avg + sigma * std
};

/// One pair as infer_isize sees it: the ends' primary positions, trimmed lengths and
/// single-end MAPQs (0 for an unmapped end).
struct PairSample {
    uint64_t pos[2] = {0, 0};
    int len[2] = {0, 0};
    int mapq[2] = {0, 0};
};

/// infer_isize (bwape.c:81-154) over the pairs of one batch. `ap_prior` is sampe's -c,
/// `l_pac` the length of F.
InsertSizeEstimate infer_insert_size(const std::vector<PairSample>& pairs, double ap_prior, int64_t l_pac);

/// One occurrence of a mate: a verified locus in its reporting window (bwa: an occurrence
/// of an entry of the .sai). n_mm/n_gapo/n_gape are the counts the rescue's re-evaluation
/// compares (bwa's search counts).
struct MateHit {
    uint64_t fpos = 0;
    int score = 0;
    int32_t tid = -1;
    bool reverse = false;
    int n_mm = 0, n_gapo = 0, n_gape = 0;
};

enum class EndType : uint8_t { NoMatch, Unique, Repeat, MateSw };

/// The fields of bwa_seq_t that sampe works on, for one end.
struct PairEnd {
    EndType type = EndType::NoMatch;
    uint64_t fpos = 0;  ///< current alignment (p->pos); 0 for an unmapped end, as bwa's calloc
    int32_t tid = -1;
    bool reverse = false;
    int hit = -1;       ///< index of the current alignment in the end's hits; -1 after a rescue
    int n_mm = 0, n_gapo = 0, n_gape = 0;
    int mapq = 0;       ///< p->mapQ
    int seq = 0;        ///< p->seQ: the single-end MAPQ (SM), lowered by pairing and rescue
    int len = 0;        ///< trimmed length
    int full_len = 0;
    bool proper = false;

    bool mapped() const { return type != EndType::NoMatch; }
};

struct PairParams {
    int max_insert = 500;    ///< sampe -a: bound without an estimate
    int s_mm = 30;           ///< internal units
};

/// pairing() (bwape.c:156-254) for a pair whose ends are both Unique or Repeat: every FR
/// combination of a forward occurrence u and a later reverse occurrence v of the other end
/// (bwa tests each v against the last two forward occurrences only) with insert
/// v + len(v) - u in [max full_len, high_bayesian or -a]. The best pair score is
/// score_u + score_v + the insert-size penalty, ties broken by bwa's position hash. On
/// success both ends become proper, the MAPQ rules of §5.5 apply and an end whose primary
/// is not in the best pair is moved to it (hit, fpos, reverse, counts). Returns the number
/// of ends moved that kept a MAPQ > 0 (bwa's cnt_chg), or -1 if no pair was found.
int pair_ends(PairEnd ends[2], const std::vector<MateHit>& hits0, const std::vector<MateHit>& hits1,
              const InsertSizeModel& ii, const PairParams& p);

/// The local alignment of a rescued mate (bwa_sw_core's result).
struct SwAln {
    uint64_t fpos = 0;              ///< first aligned reference base
    std::vector<uint32_t> cigar;    ///< BAM-encoded, read order on the forward strand, S at the ends
    int n_mm = 0;                   ///< mismatches between two bases (read N excluded, as bwa)
    int n_damage = 0;               ///< of those, ref C -> read T or ref G -> read A
    int n_gapo = 0, n_gape = 0;
    int clip = 0;                   ///< soft-clipped bases
};

/// Score matrix of the rescue, [reference base][read base] over codes 0..4 as ksw indexes
/// it: bwa_fill_scmat(1, 3) (match 1, mismatch -3, N -1). With damage_penalty >= 0 the two
/// damage substitutions (reference C read as T, reference G read as A) cost damage_penalty
/// instead of 3.
std::vector<int8_t> rescue_score_matrix(int damage_penalty = -1);

/// The core of bwa_sw_core (bwape.c:409-494): local SW (ksw_align: gap 5 + length,
/// second-best score, start) of `seq` (codes 0..4, oriented to the forward strand) against
/// ref[0, ref_len), a global re-alignment of the local hit, and bwa's checks (fewer than 25% N
/// and at least 20 other bases, score >= 20, no equal second-best hit, the global score equal
/// to the local one, at least 20 aligned bases on both sequences). out.fpos is the offset of
/// the first aligned base in `ref`. The caller applies bwa's window checks (reglen >= 20, at
/// least `len` bases left in F after the window start) and fetches the window.
bool sw_align_mate(const uint8_t* seq, int len, const uint8_t* ref, int ref_len, const std::vector<int8_t>& mat,
                   SwAln& out);

/// The rescue window of the mate of `anchor` (bwa_paired_sw's __set_rght_coor /
/// __set_left_coor): downstream on the reverse strand of a forward anchor, upstream on the
/// forward strand of a reverse one, [beg, end) in F, clipped to [contig_beg, contig_end).
void rescue_window(const PairEnd& anchor, int mate_len, const InsertSizeModel& ii, int64_t contig_beg,
                   int64_t contig_end, int64_t& beg, int64_t& end);

/// One end's rescue attempt, for resolve_rescue().
struct RescueTry {
    bool found = false;     ///< sw_align_mate succeeded and the re-evaluation kept it
    SwAln aln;
    int mq_adjust = 255;    ///< bwa's mq_adjust[k] (255 = not effective)
};

/// The penalties bwa compares when the end being rescued is already mapped (bwape.c:571-583):
/// keeps the rescue if s_old >= s_new and sets mq_adjust to |s_old - s_new|. n_mm counts are
/// supplied by the caller (all mismatches with --bwa-compat, non-damage ones by default).
bool keep_rescue(int old_n_mm, int old_n_gapo, int old_n_gape, int new_n_mm, const SwAln& sw, double ap_prior,
                 int64_t l_pac, int& mq_adjust);

/// The fixing step of bwa_paired_sw (bwape.c:585-613) after both rescue attempts: picks the
/// end to fix (both found: the one with the lower MAPQ), recomputes both MAPQs and seQs,
/// moves the fixed end to the rescue (type MateSw, opposite strand of its mate) and makes
/// both ends proper. Returns the fixed end (0/1), or -1 when nothing changed (no rescue, or
/// the rescue is where the end already is). bwa compares the rescue with the position of an
/// unmapped end too, which is 0, so it refuses a rescue at the first base of the reference;
/// `bwa_pos_quirk` = false compares mapped ends only.
int resolve_rescue(PairEnd ends[2], const RescueTry tries[2], bool bwa_pos_quirk = true);

}  // namespace brewery

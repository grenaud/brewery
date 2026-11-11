// RY backtracking search: a port of bwa 0.7.17's bwt_match_gap (bwtgap.c) and
// bwt_cal_width (bwtaln.c) to the binary RY alphabet (spec §3, §3.12; DESIGN §4).
//
// The searcher enumerates RY alignments of the search string best-first by RY score and
// hands every hit (an SA interval plus its path counters) to a callback, which locates and
// verifies the rows in DNA space and updates the SearchControl. Because an RY score is a
// lower bound on the DNA score of every DNA alignment projecting onto that RY path, the
// search stops exactly when no unpopped entry can still reach the reporting window:
//   popped RY score > ctl.best_score + s_mm               (bwa's top2 rule, §3.12 step 4)
//   RY diffs pruned to min(max_diff, ctl.dstar + 1)       (§3.12 step 5), applied only to
//       entries popped with an RY score > ctl.best_score, i.e. once s* and d* are final
//   popped RY score > ctl.best_score && ctl.best_count > max_top2   (top2b, -R)
// None of these apply in non_stop (-N) mode or before the first verified hit. ctl.stop is
// honoured in every mode.
//
// Why the diff window waits for the popped score to exceed s*: until then a later hit can
// still lower s* (its RY score is below its DNA score) and bring a larger d*, so pruning with
// the current d* could drop the true best hit. Once the popped RY score r exceeds s*, every
// hit with DNA score <= s* has RY score <= s* < r and has already been delivered, so s* and
// d* can no longer change and the prune is exact.
//
// Differences from bwa: gap_shadow is not ported (it can lose loci). A gapped hit is dropped
// only when an earlier gapped hit had the same (k, l, n_ins, n_del), so that the verifier
// would see an identical candidate; bwa also drops gapped hits that repeat an ungapped
// hit's (k, l), which in RY space could hide a better DNA alignment at the same locus.
//
// Text mode (optional, DnaText): once an entry's SA interval is a single row, the searcher
// locates that row (one FM::sa call) and continues on the 2-bit reference text instead of the
// RY index: each step reads the next text base, so a transition that counts against the
// budget (every transition with DnaText::damage_free false, as bwa counts them; otherwise
// those other than ref C->read T and G->A) becomes a mismatch, as it is in DNA space. When
// the path so far is ungapped, the aligned part is recounted the same way at that point.
// The counters then stay lower bounds on the DNA differences and score of every completion,
// so the window and budget prunes remain admissible. The D array's lower bounds are made
// DNA-aware the same way: a segment of bwt_cal_width also ends where its single remaining RY
// occurrence stops matching in DNA under these rules. In RY space damage is invisible, so
// without this a damaged read that just fits the DNA budget, or does not fit it, is searched
// to the full RY budget from the root (bwa's DNA D array prunes it at once). Hits found in
// text mode carry their text position (located).
//
// Row mode (optional, SearchParams::hi_rows > 0 and an FM with a hi-plane; docs/HIPLANE.md):
// once an entry's interval has at most hi_rows rows, the searcher tracks which of its rows are
// still candidates, with a counter per row of the hidden transitions that count against the
// budget (the transitions an RY match hides; the hi-plane gives the DNA base before each
// suffix, in RY order). A row set is the parent's compacted by PEXT (row_set.hpp):
//   match child (S[i] = b, extended by b's RY symbol): rows whose BWT symbol is that symbol;
//       a row whose text base t = BWT character differs from b (a transition) adds 1 to its
//       counter if the transition counts (rowset::counts_transitions_at: t not C/G against
//       S T/A with damage free, every transition in bwa_compat);
//   mismatch child (transversion or read N): the rows with the other symbol (the difference
//       is in n_mm already); deletion: the rows of each symbol; insertion: the same rows.
// A row dies once the entry's differences (n_mm + gaps) plus its counter exceed the budget
// the search applies to the entry (max_diff, or the d* window under the rule above, with the
// md of the popped parent, which is never below the child's own); an entry whose rows all
// die is dropped. A set starts with every row alive and counters 0 when its interval first
// has at most hi_rows rows, so the counters are lower bounds on the DNA differences of the
// path's alignment at every row and no admissible alignment loses its row. With
// SearchParams::hi_fold, the smallest counter of a child is moved into its n_mm (and score),
// which then stay lower bounds for every alive row (but not into the seed's count, see
// max_seed_diff). Row mode relies on every alignment the verifier accepts being reachable by a
// search path of its own, whose rows then survive. That holds in GAPE mode without a seed; row
// mode is therefore off with bwa's -e (gape_mode false: a gap extension costs nothing and the
// search cannot extend a gap once the budget is used) and for reads that the seed applies to
// (seed_len < len: the alignment's own path may break the seed). In both cases the verifier's
// banded DP can turn a gapped path into such an alignment, and the path's own counters could
// kill its rows. Hits carry the mask of their surviving
// rows, and only those are located and verified. Row sets live in a bounded arena; when it is
// full a child is pushed without rows (as without row mode).
//
// FM is any type with the RyIndex members used here: seq_len(), L2(c), occ2(k, l, ok, ol),
// sa(row) in text mode, and has_hi_plane(), primary(), row_bits(row, n_words, bwt, hi) for row
// mode (tests use a naive FM with the same members). A RySearcher keeps per-read buffers and
// is not thread-safe: use one per thread. The FM (and the DnaText's .pac) must outlive it.
#pragma once

#include "align/row_set.hpp"

#include <climits>
#include <cstdint>
#include <utility>
#include <vector>

namespace brewery {

struct SearchParams {
    // Internal score units (see scoring.hpp): 10 x bwa penalties.
    int s_mm = 30, s_gapo = 110, s_gape = 40;
    int max_gapo = 1;
    int max_gape = 6;
    bool gape_mode = true;
    int indel_end_skip = 5;
    int max_del_occ = 10;
    int seed_len = 0x7fffffff;  ///< per read: as bwa (opt.seed_len < len ? seed_len : disabled)
    /// Applied to RY differences only (transversions, Ns, gaps; a relaxation of bwa's DNA seed,
    /// superset preserved): the transitions counted in text mode or folded in row mode do not
    /// use it, so neither mode changes which hits the seed admits.
    int max_seed_diff = 2;
    int max_entries = 2000000;  ///< safety cap on the queue (bwa -m); hitting it is reported in stats
    int max_top2 = 30;
    bool non_stop = false;
    bool log_gap = false;
    /// Text mode: a segment of the DNA-aware D array locates the rows of its RY interval once
    /// there are at most this many and ends when none of their texts still matches in DNA
    /// (1: single rows only). Larger values give a bound closer to bwa's DNA D array, for
    /// up to this many SA lookups per segment; worth it when locates are cheap (dense SA).
    int bound_rows = 1;
    // Row mode (see above).
    uint64_t hi_rows = 0;      ///< track the rows of intervals of at most this many rows; 0 = off
    /// Damage-compatible hidden transitions are free (the default scoring); false (bwa_compat):
    /// every transition counts, as in DnaText::damage_free.
    bool hi_damage_free = true;
    bool hi_fold = true;       ///< move a child's smallest row counter into its n_mm and score
    uint64_t hi_arena_words = uint64_t{1} << 22;  ///< row-set memory per searcher (32 MB)
    // Seed search (scheme_search.hpp, SchemeSearcher only). Stratum e is searched with P exact
    // RY pieces: P = e + 1 + scheme_extra_pieces (lossless), at most len / scheme_seed_len
    // pieces when scheme_seed_len > 0 (pieces of at least that length; lossy where that leaves
    // fewer than e + 1), or exactly max(1, len / scheme_seed_len) with scheme_fixed_seeds.
    int scheme_extra_pieces = 0;
    int scheme_seed_len = 0;
    bool scheme_fixed_seeds = false;
};

/// The indexed text T = F . rc(F) in DNA, for text mode: F in bwa's .pac layout (base x in
/// byte x >> 2 at bits (~x & 3) << 1, A=0 C=1 G=2 T=3), T[q] = 3 - F[2 l_pac - 1 - q] for
/// q >= l_pac.
struct DnaText {
    const uint8_t* pac = nullptr;
    uint64_t l_pac = 0;
    /// Damage-compatible transitions are free (the default scoring, where only non-damage
    /// differences count against the budget); false (bwa_compat): every transition counts.
    bool damage_free = true;

    uint8_t at(uint64_t q) const {
        const bool fwd = q < l_pac;
        const uint64_t x = fwd ? q : 2 * l_pac - 1 - q;
        const uint8_t c = pac[x >> 2] >> ((~x & 3) << 1) & 3;
        return fwd ? c : static_cast<uint8_t>(3 - c);
    }
};

/// One RY hit: rows [k, l] of the RY index are occurrences of S with these path counters,
/// or, for a hit found in text mode (`located`), the single occurrence at text position pos.
/// In row mode only the rows in row_mask are candidates.
struct RyHit {
    uint64_t k = 0, l = 0;
    bool located = false;
    uint64_t pos = 0;  ///< SA value of the occurrence when located (k, l unused)
    /// Row mode: bit j (of word j / 64) is set iff row k + j is a candidate; n_alive bits are
    /// set. Valid during the callback only. Null: every row of [k, l].
    const uint64_t* row_mask = nullptr;
    uint64_t n_alive = 0;
    /// RY mismatches (transversions, or N), plus the transitions counted in text mode or
    /// folded in row mode: a lower bound on the path's DNA mismatches that count against the
    /// budget (at every candidate row).
    int n_mm = 0;
    int n_gapo = 0, n_gape = 0, n_ins = 0, n_del = 0;
    int score = 0;     ///< RY score with those transitions, internal units
};

/// Feedback written by the verification callback.
struct SearchControl {
    int best_score = INT_MAX;  ///< best DNA score s* over verified, accepted hits so far
    int dstar = -1;            ///< max dna_diffs over hits with score s* (spec §3.12 "order matters")
    int64_t best_count = 0;    ///< occurrences (distinct loci) with score s*
    bool stop = false;         ///< callback may request an immediate stop
};

/// Why a search ended.
enum class SearchEnd : uint8_t {
    Exhausted,    ///< the queue ran empty
    ScoreWindow,  ///< popped RY score > ctl.best_score + s_mm
    Top2b,        ///< popped RY score > ctl.best_score with ctl.best_count > max_top2
    Stopped,      ///< the callback set ctl.stop
    Aborted,      ///< the queue exceeded max_entries (`aborted` is set too)
    TooManyN,     ///< the read has more Ns than max_diff: not searched (as bwa)
};

/// Per-search statistics; search() resets them at the start of every call.
struct SearchStats {
    uint64_t popped = 0, pushed = 0, hits = 0, rows = 0;
    uint64_t duplicates = 0;   ///< gapped hits dropped as repeats of an earlier (k, l, n_ins, n_del)
    uint64_t located = 0;      ///< single-row entries located to switch to text mode
    uint64_t max_queue = 0;    ///< largest number of queued entries seen
    // Row mode
    uint64_t row_pops = 0;       ///< entries expanded or delivered with a row set
    uint64_t row_words = 0;      ///< 64-row words of parent row sets split
    uint64_t row_dead = 0;       ///< entries dropped because every row died
    uint64_t rows_filtered = 0;  ///< rows of delivered hits that row mode removed
    uint64_t row_fallbacks = 0;  ///< children pushed without rows (arena full)
    uint64_t row_arena_words = 0;  ///< largest arena use (words)
    /// Row sets still allocated when the search ended: those of the entries left in the queue
    /// and of the entry popped when a stop rule ended it (0 after a search that ran to
    /// exhaustion: every popped set, and every set whose child push() discards, is freed).
    uint64_t row_sets_live = 0;
    bool aborted = false;      ///< max_entries reached
    SearchEnd end = SearchEnd::Exhausted;
};

template <class FM>
class RySearcher {
public:
    /// Throws std::invalid_argument for negative penalties or limits. `text` (optional)
    /// enables text mode; it is copied.
    RySearcher(const FM& fm, const SearchParams& p, const DnaText* text = nullptr);

    /// `s`: the search string S = revcomp(read) as 2-bit DNA codes, 4 = N (the RY symbol
    /// is code & 1; codes > 3 are N). `max_diff`: the read's difference budget (applied to
    /// RY differences; at most 254). `on_hit(const RyHit&)` is called for each hit in
    /// non-decreasing score order (RY score, raised by the transitions counted in text mode).
    template <class OnHit>
    void search(const uint8_t* s, int len, int max_diff, SearchControl& ctl, OnHit&& on_hit,
                SearchStats* stats = nullptr) {
        search(s, len, max_diff, max_diff, ctl, std::forward<OnHit>(on_hit), stats);
    }

    /// As above with an RY budget: only paths with at most min(ry_max_diff, max_diff) RY
    /// differences (n_mm - n_hid, plus gap opens and, in GAPE mode, extensions) are explored, on
    /// top of the max_diff budget on the counted differences, which also covers the transitions
    /// text mode counts and row mode folds. Pruned with the RY D array (bwt_cal_width), which
    /// bounds the RY differences of every completion.
    template <class OnHit>
    void search(const uint8_t* s, int len, int max_diff, int ry_max_diff, SearchControl& ctl, OnHit&& on_hit,
                SearchStats* stats = nullptr);

    const SearchParams& params() const { return p_; }

private:
    enum State : uint8_t { kStateM = 0, kStateI = 1, kStateD = 2 };

    /// bwa's gap_entry_t without last_diff_pos (only gap_shadow used it); the score is
    /// score_of() and the bucket it is queued in.
    struct Entry {
        uint64_t k, l;      ///< SA interval of the reference string aligned to S[i..len-1]
        int32_t i;          ///< S[0..i-1] remain to be aligned
        uint32_t rows;      ///< row mode: arena handle of the row set over [k, l], or kNoRows
        uint8_t n_ins, n_del;  ///< at most max_gapo + max_gape <= 255
        uint8_t n_mm, n_gapo, n_gape, state;
        /// The transitions in n_mm that are not RY differences (counted in text mode, folded in
        /// row mode): n_hid <= n_mm. The seed test uses n_mm - n_hid.
        uint8_t n_hid;
    };
    static_assert(sizeof(Entry) == 32, "queue entries are 32 bytes");
    static constexpr uint32_t kNoRows = rowset::Arena::kNone;

    /// The row set of a popped entry in row mode: its block, or null for a fresh set (every
    /// row alive, counters 0); `alive` rows of the n rows of [k, k + n), kUnknown until counted.
    struct RowState {
        static constexpr uint64_t kUnknown = ~uint64_t{0};
        bool on = false;
        const uint64_t* set = nullptr;
        uint64_t n = 0, alive = kUnknown;
    };

    /// bwt_width_t: D array entry for S[0..i] (spec §3.2).
    struct Width {
        uint64_t w;  ///< size of the SA interval of the current unbroken segment
        int bid;     ///< lower bound on the differences needed to align S[0..i]
    };

    struct GappedKey {
        uint64_t k, l;
        int n_ins, n_del;
        uint32_t mask;  ///< row mode: offset in gapped_masks_ of the rows delivered, or kNoRows = all
    };

    /// Text-mode entries keep their text position in k and this marker in l.
    static constexpr uint64_t kLocated = ~uint64_t{0};

    void cal_width(const uint8_t* str, int len, Width* width) const;
    /// Text mode: bwt_cal_width's segment counts with segments also broken in DNA (bound_).
    void cal_bound_dna(int len, int* bound);
    bool match_exact(int i, uint64_t& k, uint64_t& l) const;
    /// Text mode: 0 if S symbol x aligned to text base t costs nothing, 1 for an RY mismatch
    /// (transversion or N), 2 for a transition that counts against the budget.
    int text_class(uint8_t t, uint8_t x) const;
    int text_mismatches(int i, int len, uint64_t p) const;  ///< S[i, len) against T[p, ...)
    bool match_text(int i, uint64_t p) const;               ///< S[0, i) against T[p - i, p)
    /// Whether a gapped hit repeats an earlier one's (k, l, n_ins, n_del) without new rows; a
    /// row-mode repeat with some new rows is reduced to those (h.row_mask, h.n_alive).
    bool is_duplicate_gapped(RyHit& h);

    // Row mode.
    /// Selectors and hi-plane bits of rows [k, k + n) (rowset::ParentBits), in gsel_/ghi_.
    rowset::ParentBits gather(uint64_t k, uint64_t n, bool with_hi);
    /// The exact match of S[0, i) from a row set: like match_exact, killing the rows with a
    /// counted transition; the surviving rows end up in `rs` (a scratch buffer).
    bool match_exact_rows(int i, uint64_t& k, uint64_t& l, RowState& rs);
    /// The children of a popped row-mode entry (the plain code's children, in its push order).
    void expand_rows(const Entry& e, const RowState& rs, int i, int md, int g, bool allow_diff, bool allow_m,
                     bool gap_ok, int n_gaps, const uint64_t ok[2], const uint64_t ol[2], SearchStats& st);
    /// Pushes a child whose row set (n rows, `alive` of them) is in `handle`; without a handle
    /// (arena full) the child is pushed without rows. Folds its smallest counter unless `zero`
    /// says it is 0.
    void push_rows(uint64_t k, uint64_t l, uint32_t handle, uint64_t alive, bool zero, int i, int n_mm, int n_hid,
                   int n_gapo, int n_gape, int n_ins, int n_del, State state, SearchStats& st);
    uint64_t* child_buffer(int c, uint64_t n, uint32_t& handle);
    /// Lower bound on the differences needed for S[0, i) (the D array), 0 for i == 0.
    int bound_before(int i) const { return i > 0 ? bound_[static_cast<size_t>(i - 1)] : 0; }
    void release_rows(const Entry& e) {
        if (e.rows != kNoRows) arena_.free(e.rows, e.l - e.k + 1);
    }

    void reset_queue(int n_buckets);
    void push(uint64_t k, uint64_t l, int i, int n_mm, int n_hid, int n_gapo, int n_gape, int n_ins,
              int n_del, State state, uint32_t rows = kNoRows);
    Entry pop();
    int score_of(const Entry& e) const { return e.n_mm * p_.s_mm + e.n_gapo * p_.s_gapo + e.n_gape * p_.s_gape; }
    /// RY differences left after a path with these counters (negative: over the RY budget).
    int ry_left(int n_mm, int n_hid, int n_gapo, int n_gape) const {
        return ry_md_ - (n_mm - n_hid + n_gapo + (p_.gape_mode ? n_gape : 0));
    }

    const FM* fm_;
    SearchParams p_;
    bool text_mode_ = false;
    bool row_mode_ = false;     ///< hi_rows > 0 and the FM has a hi-plane
    DnaText text_;
    const uint8_t* s_ = nullptr;  ///< the current search string (DNA codes)
    uint64_t n_ = 0;            ///< fm.seq_len()
    uint64_t l2_[2] = {0, 0};   ///< fm.L2(0), fm.L2(1)
    int score_unit_ = 1;        ///< gcd of the penalties: bucket = score / score_unit_

    std::vector<uint8_t> ry_;   ///< RY image of S (0/1, kN for N)
    std::vector<uint8_t> str_;  ///< reversed, uncomplemented read in RY (input of cal_width)
    std::vector<Width> width_, seed_width_;
    std::vector<int> bound_;  ///< lower bounds on the differences in S[0..i]: W's, or DNA-aware
    std::vector<uint64_t> bound_occ_;  ///< cal_bound_dna: text positions of the segment's DNA matches
    std::vector<GappedKey> gapped_hits_;

    // Row mode state: the arena of queued row sets, scratch for the parent bits, children that
    // did not fit in the arena, the exact-match extension, and gapped-hit row masks.
    rowset::Arena arena_;
    int planes_ = 0;           ///< counter planes of the current search (planes_for(max_diff))
    uint64_t primary_ = 0;     ///< fm.primary()
    std::vector<uint64_t> gsel_[2], ghi_;
    uint64_t word_bits_[3] = {0, 0, 0};  ///< gather() of at most 64 rows: sel0, sel1, hi
    std::vector<uint64_t> spill_[2];
    std::vector<uint64_t> exact_[2];
    std::vector<uint64_t> gapped_masks_, dedup_mask_;

    // Priority queue: one LIFO stack per score (bwa's gap_stack_t), with a bitmap of the
    // non-empty stacks so that pop finds the next score without scanning empty buckets.
    std::vector<std::vector<Entry>> buckets_;
    std::vector<uint64_t> nonempty_;
    int n_buckets_ = 0;
    int best_ = 0;              ///< lowest non-empty bucket, n_buckets_ if empty
    int push_md_ = 0;           ///< difference budget of the entry being expanded
    int ry_md_ = 0;             ///< RY difference budget of the current search
    bool ry_cap_ = false;       ///< ry_md_ < max_diff: the RY budget prunes on its own
    int push_max_score_ = 0;    ///< children scoring above this are never popped
    uint64_t n_entries_ = 0;
    uint64_t n_pushed_ = 0;
};

}  // namespace brewery

// The implementation lives in ry_search_impl.hpp (template), included here.
#include "align/ry_search_impl.hpp"

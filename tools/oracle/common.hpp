// BreWeRY oracle: shared types.
//
// The oracle is an exact reference aligner for small genomes, written independently of src/ so
// that it can validate BreWeRY's engine. Its definition is in docs/ORACLE.md; this header holds
// the vocabulary used by every part of it.
//
// Conventions:
//   * Bases are 2-bit codes A=0 C=1 G=2 T=3; a read N (any non-ACGT) is 4. RY = code & 1.
//   * A "text" is one strand of one contig: the forward sequence F or its reverse complement.
//     Reads are always aligned 5'->3' against a text, left to right. A hit on rc(F) is a
//     reverse-strand hit. Text coordinates are 0-based.
//   * Scores are in bwa units x10 (mismatch 30, gap open 110, gap extension 40), so that the
//     damage penalty can sit between 0 and a mismatch.
#pragma once

#include <cstdint>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace oracle {

class Error : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

/// Throws oracle::Error with a printf-style message.
[[noreturn]] void fail(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

constexpr uint8_t kN = 4;
constexpr int kMaxReadLen = 1024;  ///< Label counters are 16-bit; longer reads are rejected.
/// Positional damage model: the damageable sites of a label are a bitset of read positions, so
/// reads longer than 64 * kSiteWords are rejected (too_long) in that mode.
constexpr int kSiteWords = 4;
constexpr int kMaxPositionalLen = 64 * kSiteWords;

/// bwa's nst_nt4_table: ACGT/acgt -> 0..3, everything else -> 4.
uint8_t nt4(char c);

/// Alignment and reporting parameters. Option letters and defaults follow bwa aln 0.7.17.
struct Params {
    float fnr = 0.04f;          ///< -n with a '.': kept as a C float, exactly as bwa stores it
    int max_diff = -1;          ///< -n without '.': fixed budget (fnr is then inactive)
    int max_gapo = 1;           ///< -o
    int max_gape = 6;           ///< bwa's GAPE mode (gap extensions count towards the budget)
    int indel_end_skip = 5;     ///< -i
    int s_mm = 3, s_gapo = 11, s_gape = 4;  ///< -M -O -E, bwa units
    int max_top2 = 30;          ///< -R
    bool non_stop = false;      ///< -N: report every accepted locus, no score/diff window
    double damage = 0.3;        ///< delta: P(C->T) = P(G->A)
    bool bwa_compat = false;    ///< damage scored and budgeted like any mismatch; rule (b) off
    double dmg_fnr = -1;        ///< threshold of rule (b); <0: fnr, or 0.04 when -n is an integer
    /// The RY budget K (ORACLE.md §2.3, P5): --ry-err E gives K = bwa_cal_maxdiff(L, E, threshold),
    /// --ry-maxdiff a fixed K (it wins); K is capped at D. Unset (< 0): kDefaultRyErr, or no RY
    /// budget (K = D) in compat mode, as BreWeRY's defaults (src/align/options.hpp).
    double ry_err = -1;
    int ry_max_diff = -1;
    static constexpr double kDefaultRyErr = 0.005;  // = AlnOptions::kDefaultRyErr
    /// Positional damage model (ORACLE.md §2.4; BreWeRY's --damage-decay/--damage-floor/
    /// --ss-library): a damage-compatible substitution at read position i (read orientation) has
    /// rate f(x) = floor + (damage - floor) * (1 - decay)^x, x the distance to a molecule end its
    /// type is raised at; decay 0 (or compat mode) = the constant model. read_type: the molecule
    /// ends every read covers, 0 both (merged/single), 1 mate 1, 2 mate 2 (only its 5' end).
    double damage_decay = 0.0;
    double damage_floor = 0.01;
    bool ss_library = false;
    int read_type = 0;

    // Derived by finalize(), x10 units.
    int S_mm = 30, S_gapo = 110, S_gape = 40, S_dmg = 5;

    void finalize();
    /// D for a read of this length: bwa_cal_maxdiff(len, 0.02, fnr), or the fixed -n.
    int max_diff_for(int len) const;
    /// K for a read of this length and budget D (ry_err / ry_max_diff above).
    int ry_max_diff_for(int len, int D) const;
    /// Largest total gap length an admissible alignment can have.
    int max_gap_len(int D) const;
    /// Rule (b) bound: smallest x with P(Binomial(m, delta) > x) < dmg_fnr.
    int d_max(int m) const;
    /// One-line description for the TSV header.
    std::string describe() const;
    /// The positional model is on.
    bool positional() const { return damage_decay > 0.0 && !bwa_compat; }
    /// Rate of a damageable site at read position i whose read base is b (0..3; C/T = C->T
    /// site, A/G = G->A site) in a read of length L, and the score of a damage event there:
    /// min(S_mm, round(-10 log10 rate)).
    double site_rate(int i, uint8_t b, int L) const;
    int site_cost(int i, uint8_t b, int L) const;
    /// P(X >= d) for the sites of a label (bits = read positions), added in increasing position.
    double site_tail(const uint64_t* sites, const uint8_t* seq, int L, int d) const;

private:
    std::vector<int> dmax_table_;
};

/// bwa_cal_maxdiff (bwtaln.c:42-54), including the C int arithmetic of k!.
int bwa_cal_maxdiff(int len, double err, double thres);

/// bwa_approx_mapQ (bwase.c:101-110) without the c1 == 0 case.
int bwa_approx_mapq(int c1, int c2, int n_mm, int max_diff);

/// Per-column counts. Damage = ref C read T or ref G read A (closed under reverse complement,
/// so the same rule holds on both strands). Damageable = ref C or G against a read base of
/// the same RY class. Everything else that is not a match counts as "other" (o).
struct ColClass {
    uint8_t o, d, m;
    uint8_t v;  ///< RY mismatch: transversion or read N (in both modes)
};

/// Column table for one mode: compat folds damage into o and does not track m.
struct ColTable {
    ColClass t[5][4];
    explicit ColTable(bool compat);
    const ColClass& operator()(uint8_t read, uint8_t ref) const { return t[read][ref]; }
};

/// Counts of a (partial) alignment. s0 identifies the alignment's first reference base; labels
/// with different s0 are different spans and never compared.
struct Label {
    int32_t s0 = 0;
    int32_t ds = 0;   ///< positional model: summed damage score (0 otherwise)
    uint64_t sites[kSiteWords] = {};  ///< positional model: damageable read positions (0 otherwise)
    uint16_t d = 0;   ///< damage substitutions (0 in compat mode)
    uint16_t m = 0;   ///< damageable reference sites (0 in compat mode)
    uint8_t o = 0;    ///< other mismatches incl. read N (in compat mode also damage)
    uint8_t go = 0;   ///< gap opens
    uint8_t ge = 0;   ///< gap extensions
    uint8_t v = 0;    ///< RY mismatches (transversions, read N); tracked only under an RY budget

    int n_other() const { return o + go + ge; }
    int n_ry() const { return v + go + ge; }  ///< RY differences (P5)
    bool operator==(const Label& b) const {
        for (int w = 0; w < kSiteWords; ++w)
            if (sites[w] != b.sites[w]) return false;
        return s0 == b.s0 && d == b.d && m == b.m && o == b.o && go == b.go && ge == b.ge && v == b.v && ds == b.ds;
    }
    void set_site(int i) { sites[i >> 6] |= uint64_t{1} << (i & 63); }
    void clear_site(int i) { sites[i >> 6] &= ~(uint64_t{1} << (i & 63)); }
};

/// a is at least as good as b in every respect (same span): every completion of b that is
/// admissible, accepted and scored S is also admissible and accepted for a, with score <= S.
/// Positional model: also a.ds <= b.ds and a's sites contain b's (a Poisson-binomial tail only
/// grows when sites are added).
inline bool covers(const Label& a, const Label& b) {
    if (!(a.s0 == b.s0 && a.o <= b.o && a.go <= b.go && a.ge <= b.ge && a.d <= b.d && a.m >= b.m && a.v <= b.v &&
          a.ds <= b.ds))
        return false;
    for (int w = 0; w < kSiteWords; ++w)
        if ((b.sites[w] & ~a.sites[w]) != 0) return false;
    return true;
}

/// Inserts x into a Pareto frontier (no element covers another).
inline void frontier_add(std::vector<Label>& f, const Label& x) {
    for (const Label& y : f)
        if (covers(y, x)) return;
    size_t k = 0;
    for (size_t i = 0; i < f.size(); ++i)
        if (!covers(x, f[i])) f[k++] = f[i];
    f.resize(k);
    f.push_back(x);
}

/// Alignment operations, one per column.
enum Op : uint8_t { kOpM = 0, kOpI = 1, kOpD = 2 };

/// Canonical tie-break among equal-key alignments of one locus: the op string read from the
/// read's 3' end is compared lexicographically with these ranks. Forward strand: M < D < I
/// (indels pushed to the left of the forward reference). Reverse strand: D < I < M (the
/// mirror image, again leftmost on the forward reference).
inline int op_rank(Op op, bool reverse_strand) {
    static constexpr int fwd[3] = {0, 2, 1};
    static constexpr int rev[3] = {2, 1, 0};
    return reverse_strand ? rev[op] : fwd[op];
}

/// Compares two reversed op strings under op_rank; <0, 0, >0.
int compare_ops(const std::vector<uint8_t>& a, const std::vector<uint8_t>& b, bool reverse_strand);

/// One strand of one contig, or (cut >= 0) a window of bwa's concatenated text around a boundary.
struct Text {
    int contig = -1;
    bool reverse = false;       ///< rc(F)
    std::vector<uint8_t> seq;   ///< codes 0..3
    int32_t cut = -1;           ///< junction windows: offset of the boundary in seq
    std::string label;          ///< junction windows: "a|b" names of the two sides
};

/// Half-open interval of reference ambiguity codes (bwa's holes, `.amb`), contig coordinates.
struct Hole {
    int32_t beg, end;
};

struct Reference {
    std::vector<std::string> names;
    std::vector<int32_t> lengths;
    std::vector<Text> texts;     ///< 2*i = contig i forward, 2*i+1 = its reverse complement
    /// Windows of bwa's text T = F.rc(F) (all contigs concatenated, no separator) around every
    /// contig boundary and the F|rc(F) junction, for --junctions. T is its own reverse
    /// complement, so aligning the read forward against T covers both strands.
    std::vector<Text> junctions;
    std::vector<std::vector<Hole>> holes;  ///< per contig, sorted
    std::string source;
};

/// A read prepared for alignment.
struct ReadCtx {
    const uint8_t* seq = nullptr;  ///< codes 0..4, sequencing orientation
    int L = 0;
    int D = 0;                     ///< difference budget
    int K = 0;                     ///< RY budget (P5), at most D
    bool ry = false;               ///< K < D: labels track v and P5 applies
    int G = 0;                     ///< largest total gap length of an admissible alignment
    int n_N = 0;
};

/// bwa's end-skip rule (bwtgap.c:216-217) rewritten in read coordinates (docs/ORACLE.md):
/// the gap operation that has t gap operations (opens + extensions) before it in read order
/// (5'->3'), at read index r, needs iskip-1+t <= r <= L-1-iskip-t. An inserted base has the
/// index of that base; a deleted reference base has the index of the read base after it.
inline bool end_skip_ok(int r, int t, int L, int iskip) {
    return r >= iskip - 1 + t && r <= L - 1 - iskip - t;
}

/// All complete alignments of one reference span [s0, e) of one text, as a Pareto frontier.
struct Span {
    int text = 0;
    int32_t s0 = 0, e = 0;
    std::vector<Label> labels;
};

/// Returns the canonical reversed op string (from the read's 3' end) of the smallest path of
/// spans[i] with exactly this label.
using OpsFn = std::function<std::vector<uint8_t>(size_t span, const Label& lab)>;

}  // namespace oracle

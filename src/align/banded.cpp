#include "align/banded.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <stdexcept>
#include <tuple>

namespace brewery {

namespace {

constexpr int32_t kInf = 1 << 29;

/// bwtgap.c:98-107.
int int_log2(uint32_t v) {
    int c = 0;
    if (v & 0xffff0000u) { v >>= 16; c |= 16; }
    if (v & 0xff00u) { v >>= 8; c |= 8; }
    if (v & 0xf0u) { v >>= 4; c |= 4; }
    if (v & 0xcu) { v >>= 2; c |= 2; }
    if (v & 0x2u) c |= 1;
    return c;
}

void add_base(DiffCounts& d, uint8_t ref, uint8_t read) {
    switch (classify_base(ref, read)) {
    case BaseClass::Match: break;
    case BaseClass::Damage: ++d.n_damage; break;
    case BaseClass::Other:
        ++d.n_mm_other;
        d.n_tv += read > 3 || ((ref ^ read) & 1) ? 1 : 0;  // transversion or N: an RY mismatch
        break;
    }
    d.n_damageable += is_damageable(ref, read) ? 1 : 0;
}

uint32_t bam_op_of(char op) {
    switch (op) {
    case 'M': return BAM_CMATCH;
    case 'I': return BAM_CINS;
    case 'D': return BAM_CDEL;
    default: throw std::logic_error(std::string("cigar_from_ops: unexpected operation '") + op + "'");
    }
}

}  // namespace

void DamageSites::finish(DiffCounts& d, bool with_tail) {
    d.dmg_score = score_;
    if (!with_tail) {
        d.dmg_tail = -1.0;
        return;
    }
    if (descending_) std::reverse(p_.begin(), p_.end());
    d.dmg_tail = poisson_binomial_tail(p_.data(), static_cast<int>(p_.size()), d.n_damage);
}

namespace {

thread_local DamageSites t_sites;

/// add_base, plus the site at forward offset k for the positional model.
inline void add_base_pos(DiffCounts& d, uint8_t ref, uint8_t read, int k, int len, bool reverse, DamageSites* sites) {
    add_base(d, ref, read);
    if (sites && is_damageable(ref, read)) {
        const bool dmg = classify_base(ref, read) == BaseClass::Damage;
        sites->add(reverse ? len - 1 - k : k, reverse ? static_cast<uint8_t>(3 - read) : read, dmg);
    }
}

}  // namespace

DiffCounts count_ungapped(const uint8_t* read, int len, const uint8_t* ref, const DamageProfile* prof, bool reverse) {
    DiffCounts d;
    DamageSites* sites = prof && prof->model && prof->model->positional() ? &t_sites : nullptr;
    if (sites) sites->reset(*prof, reverse);
    for (int k = 0; k < len; ++k) add_base_pos(d, ref[k], read[k], k, len, reverse, sites);
    if (sites) sites->finish(d, true);
    return d;
}

DiffCounts count_aligned(const std::vector<uint32_t>& cigar, const uint8_t* read, int len, const uint8_t* ref,
                         const DamageProfile* prof, bool reverse) {
    if (cigar.empty()) return count_ungapped(read, len, ref, prof, reverse);
    DiffCounts d;
    DamageSites* sites = prof && prof->model && prof->model->positional() ? &t_sites : nullptr;
    if (sites) sites->reset(*prof, reverse);
    int qlen = 0;
    for (const uint32_t c : cigar) {
        const int n = static_cast<int>(bam_cigar_oplen(c));
        switch (bam_cigar_op(c)) {
        case BAM_CMATCH:
            for (int k = 0; k < n; ++k) add_base_pos(d, ref[k], read[k], qlen + k, len, reverse, sites);
            read += n;
            ref += n;
            qlen += n;
            break;
        case BAM_CINS:
            read += n;
            qlen += n;
            ++d.n_gapo;
            d.n_gape += n - 1;
            break;
        case BAM_CDEL:
            ref += n;
            ++d.n_gapo;
            d.n_gape += n - 1;
            break;
        default: throw std::logic_error("count_aligned: CIGAR operation other than M/I/D");
        }
    }
    if (qlen != len) throw std::logic_error("count_aligned: CIGAR query length differs from the read length");
    if (sites) sites->finish(d, true);
    return d;
}

void compute_md_nm(const std::vector<uint32_t>& cigar, const uint8_t* read, int len, const uint8_t* ref,
                   std::string& md, int& nm) {
    md.clear();
    nm = 0;
    int run = 0;  // matching bases since the last MD event
    auto aligned = [&](int n) {
        for (int z = 0; z < n; ++z) {
            const uint8_t c = ref[z];
            if (c > 3 || read[z] > 3 || c != read[z]) {
                md += std::to_string(run);
                md += "ACGTN"[std::min<int>(c, 4)];
                ++nm;
                run = 0;
            } else {
                ++run;
            }
        }
        read += n;
        ref += n;
    };
    if (cigar.empty()) {
        aligned(len);
    } else {
        for (const uint32_t c : cigar) {
            const int n = static_cast<int>(bam_cigar_oplen(c));
            switch (bam_cigar_op(c)) {
            case BAM_CMATCH: aligned(n); break;
            case BAM_CINS:
                read += n;
                nm += n;
                break;
            case BAM_CSOFT_CLIP: read += n; break;
            case BAM_CDEL:
                md += std::to_string(run);
                md += '^';
                for (int z = 0; z < n; ++z) md += "ACGT"[ref[z] & 3];
                run = 0;
                ref += n;
                nm += n;
                break;
            default: throw std::logic_error("compute_md_nm: CIGAR operation other than M/I/D/S");
            }
        }
    }
    md += std::to_string(run);
}

std::vector<uint32_t> cigar_from_ops(const std::vector<char>& ops, bool reverse) {
    std::vector<uint32_t> cigar;
    auto push = [&cigar](char op) {
        const uint32_t code = bam_op_of(op);
        if (!cigar.empty() && bam_cigar_op(cigar.back()) == code)
            cigar.back() += 1u << BAM_CIGAR_SHIFT;
        else
            cigar.push_back(bam_cigar_gen(1u, code));
    };
    if (reverse)
        std::for_each(ops.rbegin(), ops.rend(), push);
    else
        std::for_each(ops.begin(), ops.end(), push);
    return cigar;
}

void left_align_gaps(std::vector<uint32_t>& cigar, const uint8_t* read, const uint8_t* ref, bool insertions) {
    int64_t q = 0, r = 0;  // read and reference offsets of the current operation
    for (size_t k = 0; k < cigar.size(); ++k) {
        const uint32_t op = bam_cigar_op(cigar[k]);
        const auto n = static_cast<int64_t>(bam_cigar_oplen(cigar[k]));
        const bool gap = op == BAM_CINS || op == BAM_CDEL;
        if (gap && (insertions || op == BAM_CDEL) && k > 0 && k + 1 < cigar.size() && bam_cigar_op(cigar[k - 1]) == BAM_CMATCH &&
            bam_cigar_op(cigar[k + 1]) == BAM_CMATCH) {
            const auto before = static_cast<int64_t>(bam_cigar_oplen(cigar[k - 1]));
            int64_t s = 0;
            if (op == BAM_CDEL)
                while (s + 1 < before && ref[r - s - 1] == ref[r + n - s - 1]) ++s;
            else
                while (s + 1 < before && read[q - s - 1] == read[q + n - s - 1]) ++s;
            cigar[k - 1] -= static_cast<uint32_t>(s) << BAM_CIGAR_SHIFT;
            cigar[k + 1] += static_cast<uint32_t>(s) << BAM_CIGAR_SHIFT;
            q -= s;
            r -= s;
        }
        if (bam_cigar_type(op) & 1) q += n;
        if (bam_cigar_type(op) & 2) r += n;
    }
}

// ---------------------------------------------------------------------------------------
// GappedAligner
//
// Cells are indexed by read bases consumed i (0..len), diagonal d = j - i where j is the
// number of target columns consumed (d_lo <= d <= d_hi), and a layer = (gap opens, gap
// extensions, counted mismatches, RY mismatches) so far in read order. The RY mismatches
// (transversions and read Ns) are tracked only under an RY budget, which caps them plus the
// gap differences. Three states per cell: last op
// M (match/mismatch), I or D. Row 0 holds the free start (state M, layer 0, score 0) at
// every column (column 0 only with pin_beg); gaps open from state M only, so I and D never
// touch.
// ---------------------------------------------------------------------------------------

/// Column class of the DP: 0 match, 1 damage, 2 other transition, 3 transversion or read N
/// (an RY mismatch). Classes 2 and 3 are BaseClass::Other.
constexpr int dp_class(uint8_t ref, uint8_t read) {
    if (read > 3 || ref > 3) return 3;
    const unsigned x = static_cast<unsigned>(ref ^ read);
    if (x == 0) return 0;
    if (x & 1) return 3;
    return classify_base(ref, read) == BaseClass::Damage ? 1 : 2;
}

struct GappedAligner::Impl {
    struct Layer {
        int go, ge, c, r, o;
    };
    enum State { kM = 0, kI = 1, kD = 2 };

    // setup()
    std::vector<Layer> layers;
    std::vector<int> open_src, ext_src;  // layer the op creating this layer comes from, or -1
    /// sub_src[8 * l + dc + 2 * dr + 4 * dw]: the layer a substitution into layer l comes from
    /// when it adds dc counted, dr RY and dw window mismatches (-1: none).
    std::vector<int> sub_src;
    bool counting = false;     ///< layers count mismatches (c)
    bool ry_counting = false;  ///< layers count RY mismatches (r) under an RY budget
    /// Layers count the window differences (o: non-damage mismatches, plus the gap differences
    /// through the layer's gap counts) under a window cap (align_accepted's win_diff).
    bool win_counting = false;
    int max_gapo = 0, max_gape = 0;

    // fill()
    const GappedProblem* pb = nullptr;
    int len = 0, tlen = 0, d_lo = 0, nd = 0, nl = 0;
    uint64_t n_cells = 0, n_labels = 0;  ///< work counters (GappedAligner::work_cells / work_labels)
    int32_t cost[4] = {};  // per dp_class
    int32_t s_gapo = 0, s_gape = 0;
    /// Positional damage costs in this fill (GappedProblem::damage): row_dmg[a] is the cost of a
    /// damage event at read index a, used instead of cost[1].
    bool pos_dmg = false;
    std::vector<int32_t> row_dmg;
    /// Whether the counting layers of fill() count damage events (rule (a)) or not (the
    /// positional rule-(b) pre-check, which minimises damage events under the other-differences cap).
    bool fill_counts_damage = true;
    int32_t cell_cost(int cls, int i) const { return cls == 1 && pos_dmg ? row_dmg[static_cast<size_t>(i - 1)] : cost[cls]; }
    std::vector<int> gap_lo, gap_hi;  // indexed by t (gap ops before): allowed read index range
    std::vector<int32_t> h[3];        // h[state][(i * nl + layer) * nd + k]
    std::vector<uint8_t> row_cls;     // dp_class of each diagonal in the current row

    size_t at(int i, int l, int k) const {
        return (static_cast<size_t>(i) * static_cast<size_t>(nl) + static_cast<size_t>(l)) * static_cast<size_t>(nd) +
               static_cast<size_t>(k);
    }
    int t_of(int l) const { return layers[static_cast<size_t>(l)].go + layers[static_cast<size_t>(l)].ge; }
    bool gap_allowed(int a, int l) const {
        const size_t t = static_cast<size_t>(t_of(l) - 1);
        return a >= gap_lo[t] && a <= gap_hi[t];
    }

    // Rule-(b) pass: per cell, the Pareto staircase of (damage events, damageable sites).
    struct Label {
        uint16_t d, m;
        bool operator==(const Label& o) const { return d == o.d && m == o.m; }
    };
    std::vector<Label> labels;     // every staircase, appended in fill order
    std::vector<uint32_t> range;   // per slot (cell * 3 + state): [range[2s], range[2s+1]) in labels
    std::vector<Label> pending;    // candidates of the slot being built
    /// m_need[d]: the fewest damageable sites with which d damage events pass the read's rule
    /// (DamageRule::ok, monotone), for d < m_need.size(); larger d never pass. Cached per rule
    /// and read length (need_rule, need_len).
    std::vector<int> m_need;
    DamageRule need_rule;
    int need_len = -1;

    // min_differences(): match masks per target base (words per base), vertical deltas.
    std::vector<uint64_t> peq, pv, mv;

    /// Layers for at most max_diff counted mismatches plus gap differences (`count`), at most
    /// ry_cap RY mismatches plus gap differences (ry_cap >= 0) and at most win_cap non-damage
    /// mismatches plus gap differences (win_cap >= 0).
    void setup(const GapRules& rules, bool count, int max_diff, bool gape_mode, int ry_cap = -1, int win_cap = -1);
    bool prepare(const GappedProblem& p, const GapRules& rules);
    /// Substitution costs per class: damage, other transition, transversion or N.
    /// positional: damage events cost GappedProblem::damage's positional costs instead of c_dmg.
    bool fill(const GappedProblem& p, const GapRules& rules, int32_t c_dmg, int32_t c_ts, int32_t c_tv,
              int32_t c_gapo, int32_t c_gape, bool positional = false);
    /// The layer a column of class cls enters layer l from; count_damage: whether damage counts
    /// as a mismatch (the plain counting DP) or not (rule (b), whose labels track it).
    int src_of(int l, int cls, bool count_damage) const {
        const int dc = counting && (cls >= 2 || (cls == 1 && count_damage)) ? 1 : 0;
        const int dr = ry_counting && cls == 3 ? 1 : 0;
        const int dw = win_counting && cls >= 2 ? 1 : 0;
        return dc + dr + dw == 0 ? l : sub_src[8 * static_cast<size_t>(l) + static_cast<size_t>(dc + 2 * dr + 4 * dw)];
    }
    size_t slot(int i, int l, int k, int state) const { return at(i, l, k) * 3 + static_cast<size_t>(state); }
    bool has_label(size_t s, Label x) const;
    void add_labels(size_t from, int dd, int dm);
    void close_slot(size_t s, int rem);
    void feasible_labels(const DamageRule& rule);
    bool fill_rule_b(const DamageRule& rule);

    // Positional rule-(b) pass (DESIGN §5.6): labels (d, m, damage score ds, tails T[1..K] =
    // P(X >= t) over the sites so far, K = k_cap) with a parent pointer; see fill_rule_b_pos().
    struct PLabel {
        uint16_t d, m;
        int32_t ds;
        uint32_t parent;  ///< index in plabels of the predecessor label (UINT32_MAX at the start)
        uint8_t via;      ///< predecessor state (M slot) / kM = gap open, own state = extension
    };
    std::vector<PLabel> plabels, ppend;
    std::vector<double> ptails, ppend_tails;  ///< K doubles per label
    std::vector<uint32_t> pkeep;
    std::vector<double> suf_tails;            ///< (len + 1) x (K + 1): P(Y_i >= t) of positions i..len-1
    int pK = 0;
    double pfnr = 0.0;
    const DamageProfile* pprof = nullptr;
    void add_plabels(size_t from, int st, int dd, int dm, int dc, double p_site);
    void close_pslot(size_t s, int i);
    bool fill_rule_b_pos(const DamageRule& rule);
    bool best_rule_b_pos(const ScoringParams& sp, const DamageRule& rule, GappedAln& out) const;
    void traceback_pos(int k_end, int l_end, uint32_t q, const ScoringParams& sp, GappedAln& out) const;
    /// Positional dmg_score / dmg_tail of a traced-back alignment (ops in read order from tbeg).
    void finish_positional(GappedAln& a) const;
    bool best_rule_b(const ScoringParams& sp, const DamageRule& rule, GappedAln& out) const;
    void traceback_rule_b(int k_end, int l_end, Label x, const ScoringParams& sp, GappedAln& out) const;
    bool best_end(int only_layer, int& k_out, int& l_out) const;
    void traceback(int k_end, int l_end, const ScoringParams& sp, GappedAln& out) const;
    auto end_key(const GappedAln& a) const {
        return std::make_tuple(a.score, std::abs(a.tend - pb->anchor_end), pb->reverse ? -a.tend : a.tend,
                               a.diffs.n_gapo, a.diffs.n_gape, a.diffs.mismatches());
    }
};

void GappedAligner::Impl::setup(const GapRules& rules, bool count, int max_diff, bool gape_mode, int ry_cap,
                                int win_cap) {
    counting = count;
    ry_counting = ry_cap >= 0;
    win_counting = win_cap >= 0;
    max_gapo = std::max(rules.max_gapo, 0);
    max_gape = max_gapo > 0 ? std::max(rules.max_gape, 0) : 0;
    const int max_c = count ? std::max(max_diff, 0) : 0;
    const int max_r = ry_counting ? ry_cap : 0;
    const int max_o = win_counting ? win_cap : 0;
    const auto key = [&](int go, int ge, int c, int r, int o) {
        return (((static_cast<size_t>(go) * static_cast<size_t>(max_gape + 1) + static_cast<size_t>(ge)) *
                     static_cast<size_t>(max_c + 1) +
                 static_cast<size_t>(c)) *
                    static_cast<size_t>(max_r + 1) +
                static_cast<size_t>(r)) *
                   static_cast<size_t>(max_o + 1) +
               static_cast<size_t>(o);
    };
    std::vector<int> index(key(max_gapo, max_gape, max_c, max_r, max_o) + 1, -1);
    layers.clear();
    for (int go = 0; go <= max_gapo; ++go) {
        for (int ge = 0; ge <= (go > 0 ? max_gape : 0); ++ge) {
            const int gap_diffs = go + (gape_mode ? ge : 0);
            if (count && gap_diffs > max_diff) continue;
            if (ry_counting && gap_diffs > ry_cap) continue;
            if (win_counting && gap_diffs > win_cap) continue;
            for (int c = 0; c <= (count ? max_diff - gap_diffs : 0); ++c) {
                // An RY mismatch is also a counted one: r <= c when both are counted.
                const int r_end = ry_counting ? std::min(ry_cap - gap_diffs, count ? c : ry_cap) : 0;
                for (int r = 0; r <= r_end; ++r) {
                    // A window mismatch is a counted one, and an RY mismatch is a window one.
                    const int o_end = win_counting ? std::min(win_cap - gap_diffs, count ? c : win_cap) : 0;
                    for (int o = win_counting ? r : 0; o <= o_end; ++o) {
                        index[key(go, ge, c, r, o)] = static_cast<int>(layers.size());
                        layers.push_back({go, ge, c, r, o});
                    }
                }
            }
        }
    }
    const auto find = [&](int go, int ge, int c, int r, int o) {
        if (go < 0 || ge < 0 || c < 0 || r < 0 || o < 0 || go > max_gapo || ge > max_gape || c > max_c || r > max_r ||
            o > max_o)
            return -1;
        return index[key(go, ge, c, r, o)];
    };
    open_src.assign(layers.size(), -1);
    ext_src.assign(layers.size(), -1);
    sub_src.assign(8 * layers.size(), -1);
    for (size_t l = 0; l < layers.size(); ++l) {
        const Layer& y = layers[l];
        // Opening a gap needs an M state, so the opened layer starts with go >= 1 and the
        // extension layers of a gap need go >= 1 too.
        if (y.go > 0) open_src[l] = find(y.go - 1, y.ge, y.c, y.r, y.o);
        if (y.ge > 0) ext_src[l] = find(y.go, y.ge - 1, y.c, y.r, y.o);
        for (int x = 1; x < 8; ++x)
            sub_src[8 * l + static_cast<size_t>(x)] = find(y.go, y.ge, y.c - (x & 1), y.r - (x >> 1 & 1), y.o - (x >> 2 & 1));
    }
}

bool GappedAligner::Impl::prepare(const GappedProblem& p, const GapRules& rules) {
    pb = &p;
    len = p.len;
    tlen = p.tlen;
    if (len <= 0 || tlen <= 0 || layers.empty()) return false;
    // The longest total gap any layer allows (with counting layers in GAPE mode, at most the
    // difference budget): no path leaves the diagonals within it.
    int max_gap_len = 0;
    for (const Layer& y : layers) max_gap_len = std::max(max_gap_len, y.go + y.ge);
    d_lo = -max_gap_len;
    const int d_hi = tlen - len + max_gap_len;
    if (d_hi < 0) return false;  // even the most inserted read does not fit
    nd = d_hi - d_lo + 1;
    nl = static_cast<int>(layers.size());

    // A gap operation at read index a with t operations before it: bwa's i = len-1-a must
    // satisfy i >= iskip+t' and len-i >= iskip+t'. Gaps never touch either read end.
    gap_lo.assign(static_cast<size_t>(max_gap_len + 1), 0);
    gap_hi.assign(static_cast<size_t>(max_gap_len + 1), -1);
    for (int t = 0; t <= max_gap_len; ++t) {
        const int tp = rules.log_gap ? int_log2(static_cast<uint32_t>(t)) / 2 + 1 : t;
        gap_lo[static_cast<size_t>(t)] = std::max(rules.indel_end_skip + tp - 1, 1);
        gap_hi[static_cast<size_t>(t)] = len - 1 - rules.indel_end_skip - tp;
    }
    return true;
}

bool GappedAligner::Impl::fill(const GappedProblem& p, const GapRules& rules, int32_t c_dmg, int32_t c_ts,
                               int32_t c_tv, int32_t c_gapo, int32_t c_gape, bool positional) {
    if (!prepare(p, rules)) return false;
    n_cells += 3 * static_cast<uint64_t>(len + 1) * static_cast<uint64_t>(nl) * static_cast<uint64_t>(nd);
    pos_dmg = positional && p.damage && p.damage->model && p.damage->model->positional();
    if (pos_dmg) {
        row_dmg.resize(static_cast<size_t>(len));
        for (int a = 0; a < len; ++a) row_dmg[static_cast<size_t>(a)] = p.read[a] <= 3 ? p.damage->cost(a, p.read[a]) : 0;
    }
    cost[0] = 0;
    cost[1] = c_dmg;
    cost[2] = c_ts;
    cost[3] = c_tv;
    s_gapo = c_gapo;
    s_gape = c_gape;

    const size_t cells = static_cast<size_t>(len + 1) * static_cast<size_t>(nl) * static_cast<size_t>(nd);
    for (auto& v : h) v.assign(cells, kInf);
    row_cls.assign(static_cast<size_t>(nd), 0);
    for (int k = 0; k < nd; ++k) {
        const int j = d_lo + k;
        if (j >= 0 && j <= tlen && (!p.pin_beg || j == 0)) h[kM][at(0, 0, k)] = 0;
    }

    const uint8_t* read = p.read;
    const uint8_t* target = p.target;
    int32_t* const hm = h[kM].data();
    int32_t* const hi = h[kI].data();
    int32_t* const hd = h[kD].data();
    for (int i = 1; i <= len; ++i) {
        const uint8_t rb = read[i - 1];
        // Valid diagonals of this row: 1 <= j = i + d <= tlen.
        const int k_beg = std::max(0, 1 - i - d_lo);
        const int k_end = std::min(nd, tlen - i - d_lo + 1);
        for (int k = k_beg; k < k_end; ++k)
            row_cls[static_cast<size_t>(k)] = static_cast<uint8_t>(dp_class(target[i + d_lo + k - 1], rb));
        const int32_t rcost[4] = {cost[0], pos_dmg ? row_dmg[static_cast<size_t>(i - 1)] : cost[1], cost[2], cost[3]};
        for (int l = 0; l < nl; ++l) {
            const size_t row = at(i, l, 0);
            // The source row of each class (SIZE_MAX: no source layer).
            size_t prev_of[4];
            for (int c = 0; c < 4; ++c) {
                const int sl = src_of(l, c, fill_counts_damage);
                prev_of[c] = sl >= 0 ? at(i - 1, sl, 0) : SIZE_MAX;
            }
            for (int k = k_beg; k < k_end; ++k) {
                const int cls = row_cls[static_cast<size_t>(k)];
                const size_t src = prev_of[cls];
                if (src == SIZE_MAX) continue;
                const int32_t best = std::min({hm[src + static_cast<size_t>(k)], hi[src + static_cast<size_t>(k)],
                                               hd[src + static_cast<size_t>(k)]});
                if (best < kInf) hm[row + static_cast<size_t>(k)] = best + rcost[cls];
            }
            // Insertion of read base a = i-1 (from row i-1, one diagonal up).
            if (i < len && t_of(l) > 0 && gap_allowed(i - 1, l)) {
                const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
                const size_t po = os >= 0 ? at(i - 1, os, 0) : 0, pe = es >= 0 ? at(i - 1, es, 0) : 0;
                for (int k = k_beg; k < std::min(k_end, nd - 1); ++k) {
                    int32_t best = kInf;
                    if (os >= 0 && hm[po + static_cast<size_t>(k) + 1] < kInf)
                        best = hm[po + static_cast<size_t>(k) + 1] + s_gapo;
                    if (es >= 0 && hi[pe + static_cast<size_t>(k) + 1] < kInf)
                        best = std::min(best, hi[pe + static_cast<size_t>(k) + 1] + s_gape);
                    hi[row + static_cast<size_t>(k)] = best;
                }
            }
        }
        // Deletions before read base a = i (same row, one diagonal down), d increasing.
        if (i < len) {
            for (int l = 0; l < nl; ++l) {
                if (t_of(l) == 0 || !gap_allowed(i, l)) continue;
                const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
                const size_t row = at(i, l, 0);
                const size_t po = os >= 0 ? at(i, os, 0) : 0, pe = es >= 0 ? at(i, es, 0) : 0;
                // Layers are ordered so that every source layer precedes its target layer;
                // the extension source D[i][es][k-1] is therefore complete for all k.
                for (int k = std::max(k_beg, 1); k < k_end; ++k) {
                    int32_t best = kInf;
                    if (os >= 0 && hm[po + static_cast<size_t>(k) - 1] < kInf)
                        best = hm[po + static_cast<size_t>(k) - 1] + s_gapo;
                    if (es >= 0 && hd[pe + static_cast<size_t>(k) - 1] < kInf)
                        best = std::min(best, hd[pe + static_cast<size_t>(k) - 1] + s_gape);
                    hd[row + static_cast<size_t>(k)] = best;
                }
            }
        }
    }
    return true;
}

bool GappedAligner::Impl::best_end(int only_layer, int& k_out, int& l_out) const {
    bool found = false;
    std::tuple<int32_t, int, int, int, int, int> best{};
    const int l_beg = only_layer < 0 ? 0 : only_layer, l_end = only_layer < 0 ? nl : only_layer + 1;
    for (int l = l_beg; l < l_end; ++l) {
        const Layer& y = layers[static_cast<size_t>(l)];
        for (int k = 0; k < nd; ++k) {
            const int j = len + d_lo + k;
            if (j < 1 || j > tlen || (pb->pin_end && j != tlen)) continue;
            const int32_t v = h[kM][at(len, l, k)];
            if (v >= kInf) continue;
            const auto key = std::make_tuple(v, std::abs(j - pb->anchor_end), pb->reverse ? -j : j, y.go, y.ge, y.c);
            if (!found || key < best) {
                found = true;
                best = key;
                k_out = k;
                l_out = l;
            }
        }
    }
    return found;
}

void GappedAligner::Impl::traceback(int k_end, int l_end, const ScoringParams& sp, GappedAln& out) const {
    out.ops.clear();
    out.diffs = DiffCounts{};
    out.tend = len + d_lo + k_end;
    const bool fwd = !pb->reverse;
    int i = len, k = k_end, l = l_end, state = kM;
    for (;;) {
        const int j = i + d_lo + k;
        const int32_t v = h[state][at(i, l, k)];
        if (state == kM) {
            out.ops.push_back('M');
            const uint8_t rb = pb->read[i - 1], tb = pb->target[j - 1];
            add_base(out.diffs, tb, rb);
            const int cls = dp_class(tb, rb);
            const int src = src_of(l, cls, true);
            const int32_t want = v - cell_cost(cls, i);
            if (i == 1) {
                if (src != 0 || want != 0) throw std::logic_error("GappedAligner: broken traceback (start)");
                out.tbeg = j - 1;
                break;
            }
            // Predecessor preference: forward strand M > D > I, reverse strand D > I > M.
            static constexpr int kFwdOrder[3] = {kM, kD, kI};
            static constexpr int kRevOrder[3] = {kD, kI, kM};
            const int* order = fwd ? kFwdOrder : kRevOrder;
            int next = -1;
            for (int s = 0; s < 3 && next < 0; ++s)
                if (h[order[s]][at(i - 1, src, k)] == want) next = order[s];
            if (next < 0) throw std::logic_error("GappedAligner: broken traceback (M)");
            state = next;
            --i;
            l = src;
        } else {
            // Gap: I comes from row i-1 one diagonal up, D from the same row one diagonal down.
            out.ops.push_back(state == kI ? 'I' : 'D');
            const int pi = state == kI ? i - 1 : i;
            const int pk = state == kI ? k + 1 : k - 1;
            const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
            const bool can_open = os >= 0 && h[kM][at(pi, os, pk)] + s_gapo == v;
            const bool can_ext = es >= 0 && h[state][at(pi, es, pk)] + s_gape == v;
            if (!can_open && !can_ext) throw std::logic_error("GappedAligner: broken traceback (gap)");
            // Forward strand: close the gap as early as possible (walking right to left);
            // reverse strand: extend it as long as possible (walking left to right).
            const bool open = can_open && (fwd || !can_ext);
            if (open) {
                ++out.diffs.n_gapo;
                l = os;
                state = kM;
            } else {
                ++out.diffs.n_gape;
                l = es;
            }
            i = pi;
            k = pk;
        }
    }
    std::reverse(out.ops.begin(), out.ops.end());
    if (pos_dmg) finish_positional(out);
    out.score = dna_score(out.diffs, sp);
    if (out.score != h[kM][at(len, l_end, k_end)]) throw std::logic_error("GappedAligner: traceback score mismatch");
}

void GappedAligner::Impl::finish_positional(GappedAln& a) const {
    t_sites.reset(*pb->damage, false);
    int i = 0, j = a.tbeg;
    for (const char op : a.ops) {
        if (op == 'M') {
            const uint8_t rb = pb->read[i], tb = pb->target[j];
            if (is_damageable(tb, rb)) t_sites.add(i, rb, classify_base(tb, rb) == BaseClass::Damage);
            ++i;
            ++j;
        } else if (op == 'I') {
            ++i;
        } else {
            ++j;
        }
    }
    t_sites.finish(a.diffs, true);
}

// ---------------------------------------------------------------------------------------
// Exact rule (b). Layers are (gap opens, gap extensions, non-damage mismatches o), all with
// o + gap differences <= max_diff. Within a layer the score depends only on the number of
// damage events d, and the alignment is accepted iff DamageRule::ok(d, m) for its damageable
// sites m: d <= d_max(m) with d_max non-decreasing, plus the read's calibration tests, all
// monotone in the same sense (scoring.hpp). A label (d, m) therefore dominates (d', m') when
// d <= d' and m >= m': whatever follows, it stays at least as cheap and at least as acceptable. Each slot
// keeps the staircase of its non-dominated labels. A kept label is an exact successor of a
// kept label of a predecessor slot (a dominated predecessor would give a dominated label),
// so the traceback can follow labels exactly.
// ---------------------------------------------------------------------------------------

bool GappedAligner::Impl::has_label(size_t s, Label x) const {
    for (uint32_t q = range[2 * s]; q < range[2 * s + 1]; ++q)
        if (labels[q] == x) return true;
    return false;
}

void GappedAligner::Impl::add_labels(size_t from, int dd, int dm) {
    n_labels += range[2 * from + 1] - range[2 * from];
    for (uint32_t q = range[2 * from]; q < range[2 * from + 1]; ++q)
        pending.push_back({static_cast<uint16_t>(labels[q].d + dd), static_cast<uint16_t>(labels[q].m + dm)});
}

// Labels that cannot pass the rule whatever follows are dropped: the rest of the read (`rem` bases)
// adds damage events and at most `rem` damageable sites, so (d, m) can end at best as (d, m + rem),
// and the rule is monotone. Their successors could not pass either, and every predecessor of a
// passing label is kept, so the result and the traceback are unchanged.
void GappedAligner::Impl::close_slot(size_t s, int rem) {
    if (pending.empty()) return;  // range stays [0, 0)
    std::sort(pending.begin(), pending.end(),
              [](const Label& a, const Label& b) { return a.d != b.d ? a.d < b.d : a.m > b.m; });
    range[2 * s] = static_cast<uint32_t>(labels.size());
    int best_m = -1;
    for (const Label& x : pending) {
        if (x.m > best_m) {
            best_m = x.m;
            if (x.d < m_need.size() && x.m + rem >= m_need[x.d]) labels.push_back(x);
        }
    }
    range[2 * s + 1] = static_cast<uint32_t>(labels.size());
    pending.clear();
}

void GappedAligner::Impl::feasible_labels(const DamageRule& rule) {
    if (need_len == len && need_rule.same_test(rule)) return;
    need_rule = rule;
    need_len = len;
    m_need.clear();
    // m_need is non-decreasing in d (a test passed by (d, m) is passed by (d - 1, m)) and m >= d.
    for (int d = 0, m = 0; d <= len; ++d) {
        m = std::max(m, d);
        while (m <= len && !rule.ok(d, m)) ++m;
        if (m > len) break;
        m_need.push_back(m);
    }
}

bool GappedAligner::Impl::fill_rule_b(const DamageRule& rule) {
    feasible_labels(rule);
    const size_t slots = static_cast<size_t>(len + 1) * static_cast<size_t>(nl) * static_cast<size_t>(nd) * 3;
    range.assign(2 * slots, 0);
    labels.clear();
    pending.clear();
    for (int k = 0; k < nd; ++k) {
        const int j = d_lo + k;
        if (j >= 0 && j <= tlen && (!pb->pin_beg || j == 0)) {
            pending.push_back({0, 0});
            close_slot(slot(0, 0, k, kM), len);
        }
    }
    const uint8_t* read = pb->read;
    const uint8_t* target = pb->target;
    for (int i = 1; i <= len; ++i) {
        const uint8_t rb = read[i - 1];
        const int k_beg = std::max(0, 1 - i - d_lo);
        const int k_end = std::min(nd, tlen - i - d_lo + 1);
        for (int l = 0; l < nl; ++l) {
            for (int k = k_beg; k < k_end; ++k) {
                const uint8_t tb = target[i + d_lo + k - 1];
                const int cls = dp_class(tb, rb);
                const int src = src_of(l, cls, false);
                if (src < 0) continue;
                const int dd = cls == 1 ? 1 : 0, dm = is_damageable(tb, rb) ? 1 : 0;
                for (int st = 0; st < 3; ++st) add_labels(slot(i - 1, src, k, st), dd, dm);
                close_slot(slot(i, l, k, kM), len - i);
            }
        }
        if (i == len) break;
        for (int l = 0; l < nl; ++l) {
            if (t_of(l) == 0 || !gap_allowed(i - 1, l)) continue;
            const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
            for (int k = k_beg; k < std::min(k_end, nd - 1); ++k) {
                if (os >= 0) add_labels(slot(i - 1, os, k + 1, kM), 0, 0);
                if (es >= 0) add_labels(slot(i - 1, es, k + 1, kI), 0, 0);
                close_slot(slot(i, l, k, kI), len - i);
            }
        }
        for (int l = 0; l < nl; ++l) {
            if (t_of(l) == 0 || !gap_allowed(i, l)) continue;
            const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
            for (int k = std::max(k_beg, 1); k < k_end; ++k) {
                if (os >= 0) add_labels(slot(i, os, k - 1, kM), 0, 0);
                if (es >= 0) add_labels(slot(i, es, k - 1, kD), 0, 0);
                close_slot(slot(i, l, k, kD), len - i);
            }
        }
    }
    return true;
}

bool GappedAligner::Impl::best_rule_b(const ScoringParams& sp, const DamageRule& rule, GappedAln& out) const {
    bool found = false;
    std::tuple<int, int, int, int, int, int, int> best{};
    int k_best = 0, l_best = 0;
    Label x_best{0, 0};
    for (int l = 0; l < nl; ++l) {
        const Layer& y = layers[static_cast<size_t>(l)];
        for (int k = 0; k < nd; ++k) {
            const int j = len + d_lo + k;
            if (j < 1 || j > tlen || (pb->pin_end && j != tlen)) continue;
            const size_t s = slot(len, l, k, kM);
            for (uint32_t q = range[2 * s]; q < range[2 * s + 1]; ++q) {
                const Label x = labels[q];
                if (!rule.ok(x.d, x.m)) continue;
                DiffCounts dc;
                dc.n_mm_other = y.c;
                dc.n_damage = x.d;
                dc.n_damageable = x.m;
                dc.n_gapo = y.go;
                dc.n_gape = y.ge;
                const auto key = std::make_tuple(dna_score(dc, sp), std::abs(j - pb->anchor_end), pb->reverse ? -j : j,
                                                 y.go, y.ge, y.c + x.d, -static_cast<int>(x.m));
                if (!found || key < best) {
                    found = true;
                    best = key;
                    k_best = k;
                    l_best = l;
                    x_best = x;
                }
            }
        }
    }
    if (found) traceback_rule_b(k_best, l_best, x_best, sp, out);
    return found;
}

// As traceback(), following labels instead of scores (same predecessor preferences).
void GappedAligner::Impl::traceback_rule_b(int k_end, int l_end, Label x, const ScoringParams& sp,
                                           GappedAln& out) const {
    out.ops.clear();
    out.diffs = DiffCounts{};
    out.tend = len + d_lo + k_end;
    const bool fwd = !pb->reverse;
    int i = len, k = k_end, l = l_end, state = kM;
    Label cur = x;
    for (;;) {
        const int j = i + d_lo + k;
        if (state == kM) {
            out.ops.push_back('M');
            const uint8_t rb = pb->read[i - 1], tb = pb->target[j - 1];
            add_base(out.diffs, tb, rb);
            const int cls = dp_class(tb, rb);
            const int src = src_of(l, cls, false);
            const Label prev{static_cast<uint16_t>(cur.d - (cls == 1 ? 1 : 0)),
                             static_cast<uint16_t>(cur.m - (is_damageable(tb, rb) ? 1 : 0))};
            if (i == 1) {
                if (src != 0 || !has_label(slot(0, 0, k, kM), prev))
                    throw std::logic_error("GappedAligner: broken rule (b) traceback (start)");
                out.tbeg = j - 1;
                break;
            }
            static constexpr int kFwdOrder[3] = {kM, kD, kI};
            static constexpr int kRevOrder[3] = {kD, kI, kM};
            const int* order = fwd ? kFwdOrder : kRevOrder;
            int next = -1;
            for (int s = 0; s < 3 && next < 0; ++s)
                if (has_label(slot(i - 1, src, k, order[s]), prev)) next = order[s];
            if (next < 0) throw std::logic_error("GappedAligner: broken rule (b) traceback (M)");
            state = next;
            --i;
            l = src;
            cur = prev;
        } else {
            out.ops.push_back(state == kI ? 'I' : 'D');
            const int pi = state == kI ? i - 1 : i;
            const int pk = state == kI ? k + 1 : k - 1;
            const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
            const bool can_open = os >= 0 && has_label(slot(pi, os, pk, kM), cur);
            const bool can_ext = es >= 0 && has_label(slot(pi, es, pk, state), cur);
            if (!can_open && !can_ext) throw std::logic_error("GappedAligner: broken rule (b) traceback (gap)");
            if (can_open && (fwd || !can_ext)) {
                ++out.diffs.n_gapo;
                l = os;
                state = kM;
            } else {
                ++out.diffs.n_gape;
                l = es;
            }
            i = pi;
            k = pk;
        }
    }
    std::reverse(out.ops.begin(), out.ops.end());
    out.score = dna_score(out.diffs, sp);
    const Layer& y = layers[static_cast<size_t>(l_end)];
    if (out.diffs.n_damage != x.d || out.diffs.n_damageable != x.m || out.diffs.n_mm_other != y.c ||
        out.diffs.n_gapo != y.go || out.diffs.n_gape != y.ge)
        throw std::logic_error("GappedAligner: rule (b) traceback counts mismatch");
}

// ---------------------------------------------------------------------------------------
// Exact rule (b) under the positional model (DESIGN §5.6). Layers as above. A label is
// (d, m, ds, T) with ds the summed damage cost and T[t] = P(X >= t), t = 1..K (K = k_cap), the
// Poisson-binomial tails of the damageable sites so far, added in read order by pb_add_site().
// Every completion adds the same sites, costs and events to two labels of one slot, and
// pb_add_site is monotone in T (also in floating point: rounding is monotone), so a label x
// with x.d <= y.d, x.m >= y.m, x.ds <= y.ds and x.T >= y.T componentwise ends at least as cheap
// and at least as acceptable as y whatever follows (the --dmg-* knobs are monotone in (d, m)).
// y is dropped when x is strictly better in (d, m, ds) or identical: then the end key (score,
// ..., c + d, -m) of every completion of x is at most y's, and strictly smaller unless the two
// are the same label, so the lowest-key accepted alignment survives. Labels equal in (d, m, ds)
// with different tails are both kept, and ties at the end are resolved by tracing each back and
// comparing their gap placement. Identical labels keep the first predecessor in the traceback
// preference order of traceback() (each label records its parent), so the op string is the
// canonical one, as in the constant model.
// ---------------------------------------------------------------------------------------

void GappedAligner::Impl::add_plabels(size_t from, int st, int dd, int dm, int dc, double p_site) {
    const size_t K = static_cast<size_t>(pK);
    const uint32_t q_end = range[2 * from + 1];
    n_labels += static_cast<uint64_t>(q_end - range[2 * from]) * (K + 1);
    for (uint32_t q = range[2 * from]; q < q_end; ++q) {
        const PLabel& x = plabels[q];
        if (x.d + dd > pK) continue;
        ppend.push_back({static_cast<uint16_t>(x.d + dd), static_cast<uint16_t>(x.m + dm), x.ds + dc, q,
                         static_cast<uint8_t>(st)});
        const size_t at_new = ppend_tails.size();
        ppend_tails.insert(ppend_tails.end(), ptails.begin() + static_cast<std::ptrdiff_t>(q * K),
                           ptails.begin() + static_cast<std::ptrdiff_t>((q + 1) * K));
        if (p_site >= 0.0) pb_add_site(ppend_tails.data() + at_new, pK, p_site);
    }
}

void GappedAligner::Impl::close_pslot(size_t s, int i) {
    if (ppend.empty()) return;  // range stays [0, 0)
    const size_t K = static_cast<size_t>(pK);
    const int rem = len - i;
    const double* suf = suf_tails.data() + static_cast<size_t>(i) * (K + 1);
    const auto tail_of = [&](size_t x) { return ppend_tails.data() + x * K; };
    // a dominates b (see above).
    const auto dominates = [&](size_t a, size_t b) {
        const PLabel& x = ppend[a];
        const PLabel& y = ppend[b];
        if (x.d > y.d || x.m < y.m || x.ds > y.ds) return false;
        const double* tx = tail_of(a);
        const double* ty = tail_of(b);
        bool equal = true;
        for (size_t t = 0; t < K; ++t) {
            if (tx[t] < ty[t]) return false;
            equal = equal && tx[t] == ty[t];
        }
        return x.d < y.d || x.m > y.m || x.ds < y.ds || equal;
    };
    pkeep.clear();
    for (size_t x = 0; x < ppend.size(); ++x) {
        const PLabel& c = ppend[x];
        // Cannot pass whatever follows: the knobs, or the tail even if every remaining read
        // position became a site with no further damage, sum_j P(X = j) P(Y >= d - j).
        if (c.d >= m_need.size() || c.m + rem < m_need[c.d]) continue;
        if (c.d > 0) {
            const double* tx = tail_of(x);
            const auto T = [&](int t) { return t == 0 ? 1.0 : tx[t - 1]; };
            double bound = T(c.d);
            for (int j = 0; j < c.d; ++j) bound += (T(j) - T(j + 1)) * suf[c.d - j];
            if (bound < pfnr * (1.0 - 1e-9)) continue;
        }
        bool dominated = false;
        for (const uint32_t y : pkeep)
            if (dominates(y, x)) {
                dominated = true;
                break;
            }
        if (dominated) continue;
        size_t n = 0;
        for (const uint32_t y : pkeep)
            if (!dominates(x, y)) pkeep[n++] = y;
        pkeep.resize(n);
        pkeep.push_back(static_cast<uint32_t>(x));
    }
    range[2 * s] = static_cast<uint32_t>(plabels.size());
    for (const uint32_t x : pkeep) {
        plabels.push_back(ppend[x]);
        ptails.insert(ptails.end(), tail_of(x), tail_of(x) + K);
    }
    range[2 * s + 1] = static_cast<uint32_t>(plabels.size());
    ppend.clear();
    ppend_tails.clear();
}

// Needs h[] from the pre-check fill of align_accepted (same layers, damage events counted as
// the score, other differences as the layer count): a cell whose fewest damage events exceed K
// holds no label, which skips most of the band.
bool GappedAligner::Impl::fill_rule_b_pos(const DamageRule& rule) {
    feasible_labels(rule);
    pprof = pb->damage;
    pK = rule.k_cap();
    pfnr = rule.tail_fnr();
    const size_t K = static_cast<size_t>(pK);
    // suf_tails row i: [P(Y_i >= 0) = 1, P(Y_i >= 1), ..., P(Y_i >= K)], Y_i over every non-N read
    // position from i on.
    suf_tails.assign(static_cast<size_t>(len + 1) * (K + 1), 0.0);
    suf_tails[static_cast<size_t>(len) * (K + 1)] = 1.0;
    for (int i = len - 1; i >= 0; --i) {
        double* row = suf_tails.data() + static_cast<size_t>(i) * (K + 1);
        std::copy(row + (K + 1), row + 2 * (K + 1), row);
        if (pb->read[i] <= 3) pb_add_site(row + 1, pK, pprof->delta(i, pb->read[i]));
    }
    const size_t slots = static_cast<size_t>(len + 1) * static_cast<size_t>(nl) * static_cast<size_t>(nd) * 3;
    range.assign(2 * slots, 0);
    plabels.clear();
    ptails.clear();
    ppend.clear();
    ppend_tails.clear();
    for (int k = 0; k < nd; ++k) {
        const int j = d_lo + k;
        if (j >= 0 && j <= tlen && (!pb->pin_beg || j == 0)) {
            ppend.push_back({0, 0, 0, UINT32_MAX, static_cast<uint8_t>(kM)});
            ppend_tails.insert(ppend_tails.end(), K, 0.0);
            close_pslot(slot(0, 0, k, kM), 0);
        }
    }
    const bool fwd = !pb->reverse;
    static constexpr int kFwdOrder[3] = {kM, kD, kI};
    static constexpr int kRevOrder[3] = {kD, kI, kM};
    const int* order = fwd ? kFwdOrder : kRevOrder;
    const uint8_t* read = pb->read;
    const uint8_t* target = pb->target;
    for (int i = 1; i <= len; ++i) {
        const uint8_t rb = read[i - 1];
        const int k_beg = std::max(0, 1 - i - d_lo);
        const int k_end = std::min(nd, tlen - i - d_lo + 1);
        const int c_dmg = rb <= 3 ? pprof->cost(i - 1, rb) : 0;
        const double p_row = rb <= 3 ? pprof->delta(i - 1, rb) : -1.0;
        for (int l = 0; l < nl; ++l) {
            const size_t row = at(i, l, 0);
            for (int k = k_beg; k < k_end; ++k) {
                // h holds the pre-check's fewest damage events of a path into this cell (the same
                // layers and transitions): above pK no label of the cell can survive.
                if (h[kM][row + static_cast<size_t>(k)] > pK) continue;
                const uint8_t tb = target[i + d_lo + k - 1];
                const int cls = dp_class(tb, rb);
                const int src = src_of(l, cls, false);
                if (src < 0) continue;
                const int dd = cls == 1 ? 1 : 0;
                const bool site = is_damageable(tb, rb);
                for (int o = 0; o < 3; ++o)
                    add_plabels(slot(i - 1, src, k, order[o]), order[o], dd, site ? 1 : 0, dd ? c_dmg : 0,
                                site ? p_row : -1.0);
                close_pslot(slot(i, l, k, kM), i);
            }
        }
        if (i == len) break;
        // Gaps: forward strand prefers the open (traceback closes gaps as early as possible),
        // reverse strand the extension.
        for (int l = 0; l < nl; ++l) {
            if (t_of(l) == 0 || !gap_allowed(i - 1, l)) continue;
            const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
            for (int k = k_beg; k < std::min(k_end, nd - 1); ++k) {
                if (h[kI][at(i, l, k)] > pK) continue;
                for (int o = 0; o < 2; ++o) {
                    const bool open = (o == 0) == fwd;
                    if (open && os >= 0) add_plabels(slot(i - 1, os, k + 1, kM), kM, 0, 0, 0, -1.0);
                    if (!open && es >= 0) add_plabels(slot(i - 1, es, k + 1, kI), kI, 0, 0, 0, -1.0);
                }
                close_pslot(slot(i, l, k, kI), i);
            }
        }
        for (int l = 0; l < nl; ++l) {
            if (t_of(l) == 0 || !gap_allowed(i, l)) continue;
            const int os = open_src[static_cast<size_t>(l)], es = ext_src[static_cast<size_t>(l)];
            for (int k = std::max(k_beg, 1); k < k_end; ++k) {
                if (h[kD][at(i, l, k)] > pK) continue;
                for (int o = 0; o < 2; ++o) {
                    const bool open = (o == 0) == fwd;
                    if (open && os >= 0) add_plabels(slot(i, os, k - 1, kM), kM, 0, 0, 0, -1.0);
                    if (!open && es >= 0) add_plabels(slot(i, es, k - 1, kD), kD, 0, 0, 0, -1.0);
                }
                close_pslot(slot(i, l, k, kD), i);
            }
        }
    }
    return true;
}

namespace {

/// The canonical gap placement order (ORACLE.md §2.6) on op strings in read order: from the
/// read's 3' end, M < D < I on the forward strand and D < I < M on the reverse strand; < 0: a first.
int compare_ops_3p(const std::vector<char>& a, const std::vector<char>& b, bool reverse) {
    const auto rank = [reverse](char op) {
        if (op == 'M') return reverse ? 2 : 0;
        if (op == 'D') return reverse ? 0 : 1;
        return reverse ? 1 : 2;
    };
    size_t x = a.size(), y = b.size();
    while (x > 0 && y > 0) {
        --x;
        --y;
        if (a[x] != b[y]) return rank(a[x]) < rank(b[y]) ? -1 : 1;
    }
    return x == y ? 0 : x == 0 ? -1 : 1;
}

}  // namespace

bool GappedAligner::Impl::best_rule_b_pos(const ScoringParams& sp, const DamageRule& rule, GappedAln& out) const {
    bool found = false;
    std::tuple<int, int, int, int, int, int, int> best{};
    struct End {
        int k, l;
        uint32_t q;
    };
    std::vector<End> ties;
    const size_t K = static_cast<size_t>(pK);
    for (int l = 0; l < nl; ++l) {
        const Layer& y = layers[static_cast<size_t>(l)];
        for (int k = 0; k < nd; ++k) {
            const int j = len + d_lo + k;
            if (j < 1 || j > tlen || (pb->pin_end && j != tlen)) continue;
            const size_t s = slot(len, l, k, kM);
            for (uint32_t q = range[2 * s]; q < range[2 * s + 1]; ++q) {
                const PLabel& x = plabels[q];
                const double tail = x.d == 0 ? 1.0 : ptails[q * K + x.d - 1];
                if (!rule.ok(x.d, x.m) || !rule.tail_ok(x.d, tail)) continue;
                DiffCounts dc;
                dc.n_mm_other = y.c;
                dc.n_damage = x.d;
                dc.n_damageable = x.m;
                dc.n_gapo = y.go;
                dc.n_gape = y.ge;
                dc.dmg_score = x.ds;
                const auto key = std::make_tuple(dna_score(dc, sp), std::abs(j - pb->anchor_end), pb->reverse ? -j : j,
                                                 y.go, y.ge, y.c + x.d, -static_cast<int>(x.m));
                if (!found || key < best) {
                    found = true;
                    best = key;
                    ties.clear();
                }
                if (key == best) ties.push_back({k, l, q});
            }
        }
    }
    if (!found) return false;
    traceback_pos(ties[0].k, ties[0].l, ties[0].q, sp, out);
    for (size_t t = 1; t < ties.size(); ++t) {
        GappedAln alt;
        traceback_pos(ties[t].k, ties[t].l, ties[t].q, sp, alt);
        if (compare_ops_3p(alt.ops, out.ops, pb->reverse) < 0) out = std::move(alt);
    }
    return true;
}

void GappedAligner::Impl::traceback_pos(int k_end, int l_end, uint32_t q, const ScoringParams& sp,
                                        GappedAln& out) const {
    out.ops.clear();
    out.diffs = DiffCounts{};
    out.tend = len + d_lo + k_end;
    const uint32_t q0 = q;
    const PLabel x = plabels[q];
    int i = len, k = k_end, l = l_end, state = kM;
    for (;;) {
        const PLabel& cur = plabels[q];
        const int j = i + d_lo + k;
        if (state == kM) {
            out.ops.push_back('M');
            const uint8_t rb = pb->read[i - 1], tb = pb->target[j - 1];
            add_base(out.diffs, tb, rb);
            const int src = src_of(l, dp_class(tb, rb), false);
            if (i == 1) {
                if (src != 0 || cur.parent == UINT32_MAX || plabels[cur.parent].parent != UINT32_MAX)
                    throw std::logic_error("GappedAligner: broken positional rule (b) traceback (start)");
                out.tbeg = j - 1;
                break;
            }
            state = cur.via;
            q = cur.parent;
            --i;
            l = src;
        } else {
            out.ops.push_back(state == kI ? 'I' : 'D');
            const int pi = state == kI ? i - 1 : i;
            const int pk = state == kI ? k + 1 : k - 1;
            if (cur.via == kM) {
                ++out.diffs.n_gapo;
                l = open_src[static_cast<size_t>(l)];
                state = kM;
            } else {
                ++out.diffs.n_gape;
                l = ext_src[static_cast<size_t>(l)];
            }
            if (l < 0) throw std::logic_error("GappedAligner: broken positional rule (b) traceback (gap)");
            q = cur.parent;
            i = pi;
            k = pk;
        }
    }
    std::reverse(out.ops.begin(), out.ops.end());
    finish_positional(out);
    out.score = dna_score(out.diffs, sp);
    const Layer& y = layers[static_cast<size_t>(l_end)];
    // The label's tail and the alignment's own (the same sites and operations in the same order).
    const double tail = x.d == 0 ? 1.0 : ptails[static_cast<size_t>(q0) * static_cast<size_t>(pK) + x.d - 1];
    if (tail != out.diffs.dmg_tail || out.diffs.n_damage != x.d || out.diffs.n_damageable != x.m || out.diffs.dmg_score != x.ds ||
        out.diffs.n_mm_other != y.c || out.diffs.n_gapo != y.go || out.diffs.n_gape != y.ge)
        throw std::logic_error("GappedAligner: positional rule (b) traceback counts mismatch");
}

GappedAligner::GappedAligner() : impl_(std::make_unique<Impl>()) {}
GappedAligner::~GappedAligner() = default;
uint64_t GappedAligner::work_cells() const { return impl_->n_cells; }
uint64_t GappedAligner::work_labels() const { return impl_->n_labels; }

// Myers (J. ACM 46:395-415, 1999) in Hyyrö's block form: bit r of block b holds the vertical
// delta between DP rows 64b+r+1 and 64b+r of the current column. Row 0 is 0 in every column
// (free start in the target), the last row's value is tracked through the horizontal delta
// leaving the block that holds it. Bits above the last row only receive carries from below,
// so their contents never matter.
int GappedAligner::min_differences(const GappedProblem& pb, bool damage_free) {
    return min_unit_differences(pb, damage_free ? 1 : 0);
}

int GappedAligner::min_ry_differences(const GappedProblem& pb) { return min_unit_differences(pb, 2); }

// mode 0: every substitution costs 1; 1: damage is free; 2: only RY mismatches (transversions,
// read N) cost (every transition is free).
int GappedAligner::min_unit_differences(const GappedProblem& pb, int mode) {
    const bool damage_free = mode == 1;
    Impl& m = *impl_;
    const int len = pb.len;
    if (len <= 0) return 0;
    const size_t words = (static_cast<size_t>(len) + 63) / 64;
    m.peq.assign(4 * words, 0);
    for (int a = 0; a < len; ++a) {
        const uint64_t bit = uint64_t{1} << (a & 63);
        const size_t w = static_cast<size_t>(a) >> 6;
        for (uint8_t t = 0; t < 4; ++t) {
            const BaseClass cls = classify_base(t, pb.read[a]);
            const bool match = mode == 2 ? pb.read[a] <= 3 && ((t ^ pb.read[a]) & 1) == 0
                                         : cls == BaseClass::Match || (damage_free && cls == BaseClass::Damage);
            if (match) m.peq[t * words + w] |= bit;
        }
    }
    m.pv.assign(words, ~uint64_t{0});
    m.mv.assign(words, 0);
    m.n_cells += static_cast<uint64_t>(pb.tlen) * words;
    const uint64_t last_high = uint64_t{1} << ((len - 1) & 63);
    int score = len, best = len;
    for (int j = 0; j < pb.tlen; ++j) {
        const uint64_t* eq_col = m.peq.data() + static_cast<size_t>(pb.target[j] & 3) * words;
        int hin = 0;
        for (size_t w = 0; w < words; ++w) {
            const uint64_t high = w + 1 == words ? last_high : uint64_t{1} << 63;
            uint64_t eq = eq_col[w];
            const uint64_t pv = m.pv[w], mv = m.mv[w];
            const uint64_t xv = eq | mv;
            if (hin < 0) eq |= 1;
            const uint64_t xh = (((eq & pv) + pv) ^ pv) | eq;
            uint64_t ph = mv | ~(xh | pv);
            uint64_t mh = pv & xh;
            const int hout = (ph & high) ? 1 : (mh & high) ? -1 : 0;
            ph <<= 1;
            mh <<= 1;
            if (hin < 0)
                mh |= 1;
            else if (hin > 0)
                ph |= 1;
            m.pv[w] = mh | ~(xv | ph);
            m.mv[w] = ph & xv;
            hin = hout;
        }
        score += hin;
        best = std::min(best, score);
    }
    return best;
}

bool GappedAligner::align(const GappedProblem& pb, const GapRules& rules, const ScoringParams& sp, GappedAln& out) {
    Impl& m = *impl_;
    m.setup(rules, false, 0, sp.gape_mode);
    if (!m.fill(pb, rules, sp.s_dmg, sp.s_mm, sp.s_mm, sp.s_gapo, sp.s_gape, !sp.bwa_compat)) return false;
    int k = 0, l = 0;
    if (!m.best_end(-1, k, l)) return false;
    m.traceback(k, l, sp, out);
    return true;
}

bool GappedAligner::align_accepted(const GappedProblem& pb, const GapRules& rules, const ScoringParams& sp,
                                   int max_diff, int ry_max_diff, const DamageRule& rule, GappedAln& out,
                                   int win_diff) {
    // Window differences (dna_diffs) never exceed what acceptance allows them: rule (a) caps all
    // differences, rule (b) the non-damage ones, at max_diff.
    if (win_diff >= max_diff) win_diff = INT_MAX;
    const bool windowed = win_diff != INT_MAX;
    if (windowed && win_diff < 0) return false;
    // Both rules need at most max_diff non-damage differences (damage included in bwa_compat,
    // where only rule (a) applies), so the bit-parallel bound rejects most spurious candidates
    // before any DP. Without GAPE mode gap extensions are free and the bound does not hold.
    if (sp.gape_mode && max_diff >= 0 && min_differences(pb, !sp.bwa_compat) > std::min(max_diff, win_diff))
        return false;
    // In bwa_compat mode the window differences are all differences, rule (a)'s own count.
    if (windowed && sp.bwa_compat) return align_accepted(pb, rules, sp, win_diff, ry_max_diff, rule, out);
    Impl& m = *impl_;
    const bool positional = !sp.bwa_compat && pb.damage && pb.damage->model && pb.damage->model->positional();
    if (!sp.bwa_compat && rule.enabled() && rule.positional() != positional)
        throw std::logic_error("GappedAligner: positional profile and damage rule disagree");
    int k = 0, l = 0;
    // Positional model: when rule (a) is out of reach (more than max_diff differences even with
    // free gap rules), only rule (b) can accept, and it needs d <= k_cap damage events. The fewest
    // damage events of any admissible alignment (gap rules kept, no difference caps: a lower bound
    // on every pass below) above k_cap rejects the candidate before the score DP; on damaged reads
    // that the model rejects this spares the exact passes most of their work.
    if (positional && sp.gape_mode && max_diff >= 0) {
        const int min_all = min_differences(pb, false);
        if (min_all > max_diff) {
            if (!rule.enabled()) return false;
            // Rule (b) needs other <= max_diff and d <= k_cap, so d + other <= max_diff + k_cap
            // (the unit-cost bound), and (max_diff + 1) d + other <= (max_diff + 1) k_cap + max_diff
            // with the gap rules (one DP without counting layers: an alignment with d > k_cap
            // already exceeds it by its damage alone).
            const int k_cap = rule.k_cap();
            if (min_all > max_diff + k_cap) return false;
            const int32_t w = max_diff + 1;
            m.setup(rules, false, 0, sp.gape_mode);
            if (!m.fill(pb, rules, w, 1, 1, 1, 1) || !m.best_end(-1, k, l) ||
                m.h[Impl::kM][m.at(m.len, l, k)] > w * k_cap + max_diff)
                return false;
        }
    }
    m.setup(rules, false, 0, sp.gape_mode);
    if (!m.fill(pb, rules, sp.s_dmg, sp.s_mm, sp.s_mm, sp.s_gapo, sp.s_gape, positional)) return false;
    if (!m.best_end(-1, k, l)) return false;
    GappedAln cand;
    m.traceback(k, l, sp, cand);
    if (accept(cand.diffs, max_diff, rule, sp, ry_max_diff) && dna_diffs(cand.diffs, sp) <= win_diff) {
        out = std::move(cand);
        return true;
    }

    const int32_t unit_gape = sp.gape_mode ? 1 : 0;
    // The RY budget, when it is below max_diff, adds an RY layer dimension to both exact passes
    // below. A unit-cost pass where only RY differences cost rejects the candidates beyond it.
    const int ry_cap = ry_max_diff >= 0 && ry_max_diff < max_diff ? ry_max_diff : -1;
    // In GAPE mode the bit-parallel bound (RY mismatches and gap bases; gap rules relaxed) does
    // this; the counting layers below enforce the cap exactly.
    if (ry_cap >= 0 && sp.gape_mode && min_ry_differences(pb) > ry_cap) return false;
    if (ry_cap >= 0 && !sp.gape_mode &&
        (!m.fill(pb, rules, 0, 0, 1, 1, unit_gape) || !m.best_end(-1, k, l) || m.h[Impl::kM][m.at(m.len, l, k)] > ry_cap))
        return false;

    bool found = false;
    auto consider = [&](GappedAln& a) {
        if (!found || m.end_key(a) < m.end_key(out)) {
            out = std::move(a);
            found = true;
        }
    };
    // Rule (a) exactly: lowest score with all differences (damage included) <= max_diff. A
    // unit-cost pass first gives the fewest differences in the target, which rejects most
    // hopeless candidates before the larger counting DP runs.
    if (max_diff >= 0 && !(sp.gape_mode && min_differences(pb, false) > max_diff)) {
        m.setup(rules, false, 0, sp.gape_mode);
        if (m.fill(pb, rules, 1, 1, 1, 1, unit_gape) && m.best_end(-1, k, l) &&
            m.h[Impl::kM][m.at(m.len, l, k)] <= max_diff) {
            // In the window the RY budget is implied when it is at least win_diff (RY
            // differences are window differences).
            const int a_ry_cap = windowed && ry_cap >= win_diff ? -1 : ry_cap;
            m.setup(rules, true, max_diff, sp.gape_mode, a_ry_cap, windowed ? win_diff : -1);
            if (m.fill(pb, rules, sp.s_dmg, sp.s_mm, sp.s_mm, sp.s_gapo, sp.s_gape, positional) && m.best_end(-1, k, l)) {
                m.traceback(k, l, sp, cand);
                if (!accept(cand.diffs, max_diff, rule, sp, ry_max_diff) || dna_diffs(cand.diffs, sp) > win_diff)
                    throw std::logic_error("GappedAligner: rule (a) alignment not accepted");
                consider(cand);
            }
        }
    }
    // Rule (b) exactly (the Pareto pass above); its labels hold at most 65535 bases. A unit-cost
    // pass with free damage first gives the fewest non-damage differences: above max_diff rule
    // (b) accepts nothing, which spares most spurious candidates the Pareto DP.
    // In the window (win_diff < max_diff) rule (b) runs with max_diff = win_diff: its layers cap
    // exactly the non-damage differences, which are the window differences.
    const int b_max_diff = std::min(max_diff, win_diff);
    const int b_ry_cap = ry_max_diff >= 0 && ry_max_diff < b_max_diff ? ry_max_diff : -1;
    if (!sp.bwa_compat && rule.enabled() && max_diff >= 0 && pb.len < 65535) {
        // (The positional pre-check below finds no path in the counting layers in that case.)
        m.setup(rules, false, 0, sp.gape_mode);
        if (!positional && (!m.fill(pb, rules, 0, 1, 1, 1, unit_gape) || !m.best_end(-1, k, l) ||
                            m.h[Impl::kM][m.at(m.len, l, k)] > b_max_diff))
            return found;
        m.setup(rules, true, b_max_diff, sp.gape_mode, b_ry_cap);
        // Positional pre-check: the fewest damage events of any alignment within the budget. Above
        // k_cap even every read position as a site gives a tail below fnr, so nothing passes.
        if (positional) {
            m.fill_counts_damage = false;
            const bool filled = m.fill(pb, rules, 1, 0, 0, 0, 0);
            m.fill_counts_damage = true;
            if (!filled || !m.best_end(-1, k, l) || m.h[Impl::kM][m.at(m.len, l, k)] > rule.k_cap()) return found;
        }
        const bool ok = positional ? m.prepare(pb, rules) && m.fill_rule_b_pos(rule) && m.best_rule_b_pos(sp, rule, cand)
                                   : m.prepare(pb, rules) && m.fill_rule_b(rule) && m.best_rule_b(sp, rule, cand);
        if (ok) {
            if (!accept(cand.diffs, b_max_diff, rule, sp, ry_max_diff))
                throw std::logic_error("GappedAligner: rule (b) alignment not accepted");
            consider(cand);
        }
    }
    return found;
}

}  // namespace brewery

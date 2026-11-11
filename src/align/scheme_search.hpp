// Seed search: the RY search of ry_search.hpp without backtracking from the read's end, built
// from exact RY pieces on the bidirectional RY index (docs/research/fast_search.md §1-§2, §7).
//
// Damage never breaks an RY match, so an alignment with at most e RY differences (transversions,
// read Ns, gap opens and extensions: the budget k_RY of DESIGN §4) leaves at least one of e + 1
// pieces of the search string S exactly matched (pigeonhole). The searcher enumerates the same
// admissible set as RySearcher -- every RY alignment of S with at most min(k_RY, D) differences,
// at most max_gapo gap opens and max_gape extensions, no insertion next to a deletion, no gap
// within indel_end_skip (+ gaps so far, or bwa's -L margin) of either end in the search's
// right-to-left order, no deletion before S[0] (search_oracle.hpp, spec §3.10) -- and reports
// each locus (SA interval of the aligned reference string, n_ins, n_del) once, as RySearcher
// does, with the same callback and the same stop rules, so the verified candidates are the
// same.
//
// The bidirectional index (FMD, fast_search.md §1.3): T = F . rc(F) is closed under reverse
// complement and RY complement is 1 - x, so the rows of rc(W) form an interval of the same RY
// index. A bi-interval (k, l, s) holds W's first row k, rc(W)'s first row l and the shared size
// s; extending W on the left by a costs the two rank queries of a backward step (one occ2 call)
// and gives both children; extending on the right by a is the left extension of rc(W) by 1 - a.
//
// Search. Strata e = 0, 1, ..., k (k = min(k_RY, D)). Stratum e cuts S into P >= e + 1 pieces
// (SearchParams::scheme_*); search i matches piece i exactly, extends the alignment to the right
// end of S (right phase: forward extensions) and then to S[0] (left phase: backward
// extensions), with mismatches, insertions and deletions within the budget e. Search i skips
// the alignments in which a piece j < i is exact (no mismatch or insertion in it, no deletion
// between two of its bases), which search j finds: every alignment is enumerated once, by the
// lowest exact piece (Columba's redundancy elimination for pigeonhole schemes). Prunes, all
// admissible: the D-array lower bounds of the unaligned parts (greedy exact-match segments of
// S[x, len) and S[0, x], as bwt_cal_width), the pieces j < i that still need an error, the
// score cap s* + s_mm and the d* window below. The end-skip margin of a gap depends on the gaps
// to its right: exact in the left phase, a necessary condition in the right phase and exact once
// the right phase ends.
//
// Delivery. Each locus keeps the Pareto set of (RY score, RY differences) of its alignments.
// After stratum e every unfound alignment has more than e differences and so an RY score of at
// least (e + 1) * min(s_mm, s_gapo, s_gape); the loci below that are delivered in score order.
// RySearcher delivers a locus at its lowest-score path that survives its prunes; here a locus is
// delivered at its lowest point that passes the same rules when it comes up:
//   score > ctl.best_score + s_mm          -> stop (ScoreWindow)
//   score > ctl.best_score, best_count > max_top2 -> stop (Top2b)
//   score > ctl.best_score, diffs > ctl.dstar + 1 -> this point is skipped (the d* window)
// so the hits and the feedback agree with RySearcher's, hit for hit, up to the order of hits of
// equal score. Strata stop as soon as no later alignment can enter the window.
//
// Safety cap (bwa -m): a search that expands more than kNodesPerEntry * max_entries nodes ends
// as Aborted (SearchStats::aborted), after delivering the loci it found, in score order under
// the stop rules; its hits may be incomplete. Gap placements multiply on RY-homopolymer
// sequence, where the seed search can need many more nodes than RySearcher has entries; the
// factor keeps the cap far above every read of the rCRS and chr21 test sets (at most 17M nodes
// with --ry-err 0.02) and costs a few seconds of CPU per aborted read, as a backtracking search
// that reaches -m 8000000.
//
// Not supported (Engine falls back to RySearcher): -e (non-GAPE mode), an active seed
// (seed_len < len), text mode and row mode (lossless filters of the backtracking search: the
// seed search hands every RY candidate to the verifier, which gives the same result).
//
// FM is any type with RyIndex's seq_len(), L2(c) and occ2(k, l, ok, ol). A SchemeSearcher keeps
// per-read buffers and is not thread-safe: use one per thread.
#pragma once

#include "align/ry_search.hpp"

#include <algorithm>
#include <climits>
#include <cstdint>
#include <functional>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace brewery {

template <class FM>
class SchemeSearcher {
public:
    /// Throws std::invalid_argument for parameters RySearcher rejects and for -e (gape_mode false).
    SchemeSearcher(const FM& fm, const SearchParams& p);

    /// Whether the seed search applies to a read of this length (an active seed is RySearcher's).
    bool supports(int len) const { return !(p_.seed_len > 0 && p_.seed_len < len); }

    /// As RySearcher::search with an RY budget; requires supports(len).
    template <class OnHit>
    void search(const uint8_t* s, int len, int max_diff, int ry_max_diff, SearchControl& ctl, OnHit&& on_hit,
                SearchStats* stats = nullptr);

    /// Pieces of stratum e for a read of length len (at most len).
    int pieces(int e, int len) const;

    const SearchParams& params() const { return p_; }

    /// Nodes of the seed search per -m queue entry of the backtracking search.
    static constexpr uint64_t kNodesPerEntry = 16;

private:
    struct Bi {
        uint64_t k, l, s;  ///< first row of W, first row of rc(W), occurrences
    };
    enum State : uint8_t { kM = 0, kI = 1, kD = 2 };
    struct Cnt {
        int mm = 0, go = 0, ge = 0, ni = 0, nd = 0;
    };
    struct Point {
        int score, diffs, mm, go, ge;
        uint32_t key;
        uint32_t seq;
        bool operator>(const Point& o) const { return score != o.score ? score > o.score : seq > o.seq; }
    };
    struct KeyRec {
        uint64_t k, s;
        int ni, nd;
        bool delivered;
        std::vector<std::pair<int, int>> front;  ///< (score, diffs), Pareto
    };

    static constexpr uint8_t kN = 4;

    /// Left extensions of w by 0 and 1 (one occ2 call).
    void back(const Bi& w, Bi out[2]) const {
        uint64_t ok[2], ol[2];
        fm_->occ2(w.k - 1, w.k + w.s - 1, ok, ol);
        const uint64_t s0 = ol[0] - ok[0], s1 = ol[1] - ok[1], sd = w.s - s0 - s1;
        out[0] = Bi{l2_[0] + ok[0] + 1, w.l + sd + s1, s0};
        out[1] = Bi{l2_[1] + ok[1] + 1, w.l + sd, s1};
    }
    /// Right extensions of w by 0 and 1.
    void fwd(const Bi& w, Bi out[2]) const {
        Bi t[2];
        back(Bi{w.l, w.k, w.s}, t);
        out[0] = Bi{t[1].l, t[1].k, t[1].s};
        out[1] = Bi{t[0].l, t[0].k, t[0].s};
    }

    int diffs(const Cnt& c) const { return c.mm + c.go + c.ge; }
    int score(const Cnt& c) const { return c.mm * p_.s_mm + c.go * p_.s_gapo + c.ge * p_.s_gape; }
    int margin(int t) const;
    bool margin_ok(int x, int t) const {
        const int m = margin(t);
        return x >= m && len_ - x >= m;
    }
    /// Whether some completion with at least `bound` more differences can still be reported.
    bool feasible(const Cnt& c, int bound) const;
    /// The counters after one more gap base: an open after another state, else an extension.
    bool gap(Cnt& c, bool extend, bool ins) const;

    void run_search(int i);
    void right(const Bi& w, int x, const Cnt& c, State st);
    void finish_right(const Bi& w, const Cnt& c);
    void left(const Bi& w, int x, const Cnt& c, State st, int t, bool err);
    void descend(const Bi& w, int x, const Cnt& c, State st, int t, bool err);
    void report(const Bi& w, const Cnt& c);

    const FM* fm_;
    SearchParams p_;
    uint64_t n_ = 0;
    uint64_t l2_[2] = {0, 0};
    int pmin_ = 0;  ///< least penalty of one difference (may be 0)

    // Per read.
    const uint8_t* s_ = nullptr;
    int len_ = 0;
    std::vector<uint8_t> ry_;
    std::vector<int> suf_;  ///< suf_[x]: lower bound on the differences in S[x, len); suf_[len] = 0
    std::vector<int> pre_;  ///< pre_[x + 1]: lower bound on the differences in S[0, x]; pre_[0] = 0
    std::vector<int> pb_;   ///< piece boundaries of the current stratum, P + 1 entries
    std::vector<int> piece_of_;
    std::vector<int> rops_;  ///< right phase: check positions of its gap bases, in order
    // Per stratum / search.
    int e_ = 0;           ///< difference budget of the stratum
    int cap_ = INT_MAX;   ///< largest score worth reporting
    bool md_on_ = false;  ///< the d* window applies (s* final)
    int sstar_ = 0, md_ = 0;
    int si_ = 0;          ///< current search: its exact piece
    bool redundancy_ = true;
    int lo0_ = 0, hi0_ = 0;
    uint64_t nodes_ = 0;
    uint64_t max_nodes_ = 0;  ///< kNodesPerEntry * max_entries
    bool aborted_ = false;    ///< nodes_ passed max_nodes_: unwind

    std::unordered_map<uint64_t, uint32_t> key_of_;
    std::vector<KeyRec> keys_;
    std::priority_queue<Point, std::vector<Point>, std::greater<Point>> heap_;
    uint32_t seq_ = 0;
};

// ---------------------------------------------------------------------------------------------

template <class FM>
SchemeSearcher<FM>::SchemeSearcher(const FM& fm, const SearchParams& p) : fm_(&fm), p_(p) {
    if (p.s_mm < 0 || p.s_gapo < 0 || p.s_gape < 0)
        throw std::invalid_argument("SchemeSearcher: penalties must be non-negative");
    if (p.max_gapo < 0 || p.max_gape < 0 || p.max_gapo + p.max_gape > 255)
        throw std::invalid_argument("SchemeSearcher: max_gapo and max_gape must be non-negative with a sum of at most 255");
    if (p.indel_end_skip < 0 || p.max_entries < 0 || p.scheme_extra_pieces < 0 || p.scheme_seed_len < 0)
        throw std::invalid_argument("SchemeSearcher: limits must be non-negative");
    if (!p.gape_mode) throw std::invalid_argument("SchemeSearcher: -e (non-GAPE mode) is not supported");
    n_ = fm.seq_len();
    if (n_ >= (uint64_t{1} << 47)) throw std::invalid_argument("SchemeSearcher: index too large");
    l2_[0] = fm.L2(0);
    l2_[1] = fm.L2(1);
    // No clamp: with a zero penalty a difference can be free, every floor below is 0 and the
    // strata deliver only after the last one (correct, without the early stops).
    pmin_ = std::min({p.s_mm, p.s_gapo, p.s_gape});
    max_nodes_ = kNodesPerEntry * static_cast<uint64_t>(p.max_entries);
}

template <class FM>
int SchemeSearcher<FM>::pieces(int e, int len) const {
    int p = e + 1 + p_.scheme_extra_pieces;
    if (p_.scheme_seed_len > 0) {
        const int fit = std::max(1, len / p_.scheme_seed_len);
        p = p_.scheme_fixed_seeds ? fit : std::min(p, fit);
    }
    return std::max(1, std::min(p, len));
}

template <class FM>
int SchemeSearcher<FM>::margin(int t) const {
    if (!p_.log_gap) return p_.indel_end_skip + t;
    int c = 0;  // bwa's int_log2
    for (uint32_t v = static_cast<uint32_t>(t); v > 1; v >>= 1) ++c;
    return p_.indel_end_skip + c / 2 + 1;
}

template <class FM>
bool SchemeSearcher<FM>::feasible(const Cnt& c, int bound) const {
    const int d = diffs(c) + bound;
    if (d > e_) return false;
    const int64_t sc = int64_t{score(c)} + int64_t{bound} * pmin_;
    if (sc > cap_) return false;
    return !(md_on_ && d > md_ && sc > sstar_);
}

template <class FM>
bool SchemeSearcher<FM>::gap(Cnt& c, bool extend, bool ins) const {
    if (extend) {
        if (c.ge >= p_.max_gape) return false;
        ++c.ge;
    } else {
        if (c.go >= p_.max_gapo) return false;
        ++c.go;
    }
    if (c.ni + c.nd >= 255) return false;
    ++(ins ? c.ni : c.nd);
    return true;
}

// Right phase: S[x] is the next symbol to append; the alignment so far covers S[lo0_, x).
template <class FM>
void SchemeSearcher<FM>::right(const Bi& w, int x, const Cnt& c, State st) {
    if (++nodes_ > max_nodes_) aborted_ = true;
    if (aborted_) return;
    const int left_need = redundancy_ ? std::max(pre_[static_cast<size_t>(lo0_)], si_) : pre_[static_cast<size_t>(lo0_)];
    if (!feasible(c, suf_[static_cast<size_t>(x)] + left_need)) return;
    if (x == len_) finish_right(w, c);
    Bi ch[2];
    bool have_ch = false;
    // A deletion: a reference base between S[x - 1] and S[x] (check position x - 1).
    if (st != kI && margin_ok(x - 1, 0)) {
        Cnt g = c;
        if (gap(g, st == kD, false) && feasible(g, suf_[static_cast<size_t>(x)] + left_need)) {
            fwd(w, ch);
            have_ch = true;
            rops_.push_back(x - 1);
            for (int a = 0; a < 2; ++a)
                if (ch[a].s) right(ch[a], x, g, kD);
            rops_.pop_back();
        }
    }
    if (x == len_) return;
    // An insertion of S[x].
    if (st != kD && margin_ok(x, 0)) {
        Cnt g = c;
        if (gap(g, st == kI, true)) {
            rops_.push_back(x);
            right(w, x + 1, g, kI);
            rops_.pop_back();
        }
    }
    // S[x] aligned to a reference base.
    if (!have_ch) fwd(w, ch);
    const uint8_t sym = ry_[static_cast<size_t>(x)];
    for (int a = 0; a < 2; ++a) {
        if (!ch[a].s) continue;
        Cnt g = c;
        if (sym == kN || a != sym) ++g.mm;
        right(ch[a], x + 1, g, kM);
    }
}

// The right phase is complete: check its gaps' end-skip margins exactly (the gap bases to the
// right of each are now known) and start the left phase.
template <class FM>
void SchemeSearcher<FM>::finish_right(const Bi& w, const Cnt& c) {
    const int nr = static_cast<int>(rops_.size());
    for (int j = 0; j < nr; ++j)
        if (!margin_ok(rops_[static_cast<size_t>(j)], nr - 1 - j)) return;
    if (lo0_ == 0)
        report(w, c);
    else
        left(w, lo0_ - 1, c, kM, nr, false);
}

// Left phase: S[x] is the next symbol to prepend (x >= 0); t gap bases so far, all to the right
// of x; err: the current piece has an error (search i needs one in every piece j < i).
template <class FM>
void SchemeSearcher<FM>::left(const Bi& w, int x, const Cnt& c, State st, int t, bool err) {
    if (++nodes_ > max_nodes_) aborted_ = true;
    if (aborted_) return;
    const int j = piece_of_[static_cast<size_t>(x)];
    int bound = pre_[static_cast<size_t>(x) + 1];
    if (redundancy_) bound = std::max(bound, j + (err ? 0 : 1));
    if (!feasible(c, bound)) return;
    Bi ch[2];
    bool have_ch = false;
    const bool gap_here = margin_ok(x, t);
    // A deletion: a reference base between S[x] and S[x + 1] (check position x); an error of the
    // piece unless it lies on the piece's right edge.
    if (st != kI && gap_here) {
        Cnt g = c;
        if (gap(g, st == kD, false)) {
            back(w, ch);
            have_ch = true;
            const bool inner = x < pb_[static_cast<size_t>(j) + 1] - 1;
            for (int a = 0; a < 2; ++a)
                if (ch[a].s) left(ch[a], x, g, kD, t + 1, err || inner);
        }
    }
    if (st != kD && gap_here) {
        Cnt g = c;
        if (gap(g, st == kI, true)) descend(w, x, g, kI, t + 1, true);
    }
    if (!have_ch) back(w, ch);
    const uint8_t sym = ry_[static_cast<size_t>(x)];
    for (int a = 0; a < 2; ++a) {
        if (!ch[a].s) continue;
        Cnt g = c;
        const bool mis = sym == kN || a != sym;
        g.mm += mis;
        descend(ch[a], x, g, kM, t, err || mis);
    }
}

// S[x] has been aligned: move to S[x - 1], closing the piece if x is its first base.
template <class FM>
void SchemeSearcher<FM>::descend(const Bi& w, int x, const Cnt& c, State st, int t, bool err) {
    if (redundancy_ && x == pb_[static_cast<size_t>(piece_of_[static_cast<size_t>(x)])]) {
        if (!err) return;  // an exact piece j < i: search j enumerates this alignment
        err = false;
    }
    if (x == 0) {
        if (feasible(c, 0)) report(w, c);
        return;
    }
    left(w, x - 1, c, st, t, err);
}

template <class FM>
void SchemeSearcher<FM>::report(const Bi& w, const Cnt& c) {
    const uint64_t packed = w.k << 16 | static_cast<uint64_t>(c.ni) << 8 | static_cast<uint64_t>(c.nd);
    const auto [it, inserted] = key_of_.try_emplace(packed, static_cast<uint32_t>(keys_.size()));
    if (inserted) keys_.push_back(KeyRec{w.k, w.s, c.ni, c.nd, false, {}});
    KeyRec& r = keys_[it->second];
    if (r.delivered) return;
    const int sc = score(c), d = diffs(c);
    for (const auto& [fs, fd] : r.front)
        if (fs <= sc && fd <= d) return;
    r.front.erase(std::remove_if(r.front.begin(), r.front.end(),
                                 [&](const std::pair<int, int>& f) { return sc <= f.first && d <= f.second; }),
                  r.front.end());
    r.front.emplace_back(sc, d);
    heap_.push(Point{sc, d, c.mm, c.go, c.ge, it->second, seq_++});
}

template <class FM>
void SchemeSearcher<FM>::run_search(int i) {
    si_ = i;
    lo0_ = pb_[static_cast<size_t>(i)];
    hi0_ = pb_[static_cast<size_t>(i) + 1];
    // The exact piece, matched right to left from the empty string.
    Bi w{0, 0, n_ + 1};
    for (int x = hi0_ - 1; x >= lo0_; --x) {
        const uint8_t a = ry_[static_cast<size_t>(x)];
        if (a == kN) return;
        Bi ch[2];
        back(w, ch);
        ++nodes_;
        w = ch[a];
        if (!w.s) return;
    }
    rops_.clear();
    right(w, hi0_, Cnt{}, kM);
}

template <class FM>
template <class OnHit>
void SchemeSearcher<FM>::search(const uint8_t* s, int len, int max_diff, int ry_max_diff, SearchControl& ctl,
                                OnHit&& on_hit, SearchStats* stats) {
    SearchStats local;
    SearchStats& st = stats ? *stats : local;
    st = SearchStats{};
    if (len <= 0) return;
    if (max_diff > 254) throw std::invalid_argument("SchemeSearcher: max_diff must be at most 254");
    if (ry_max_diff < 0) throw std::invalid_argument("SchemeSearcher: ry_max_diff must be non-negative");
    if (!supports(len)) throw std::invalid_argument("SchemeSearcher: the seed applies to this read");
    const int k = std::min(ry_max_diff, max_diff);
    s_ = s;
    len_ = len;
    ry_.resize(static_cast<size_t>(len));
    int n_n = 0;
    for (int j = 0; j < len; ++j) {
        const bool is_n = s[j] > 3;
        ry_[static_cast<size_t>(j)] = is_n ? kN : (s[j] & 1);
        n_n += is_n;
    }
    if (n_n > k) {
        st.end = SearchEnd::TooManyN;
        return;
    }
    // D-array bounds (greedy exact segments, restarting after the failing symbol).
    suf_.assign(static_cast<size_t>(len) + 1, 0);
    pre_.assign(static_cast<size_t>(len) + 1, 0);
    {
        const Bi empty{0, 0, n_ + 1};
        Bi w = empty;
        int bid = 0;
        for (int x = len - 1; x >= 0; --x) {
            const uint8_t a = ry_[static_cast<size_t>(x)];
            bool broken = a == kN;
            if (!broken) {
                Bi ch[2];
                back(w, ch);
                w = ch[a];
                broken = w.s == 0;
            }
            if (broken) {
                ++bid;
                w = empty;
            }
            suf_[static_cast<size_t>(x)] = bid;
        }
        w = empty;
        bid = 0;
        for (int x = 0; x < len; ++x) {
            const uint8_t a = ry_[static_cast<size_t>(x)];
            bool broken = a == kN;
            if (!broken) {
                Bi ch[2];
                fwd(w, ch);
                w = ch[a];
                broken = w.s == 0;
            }
            if (broken) {
                ++bid;
                w = empty;
            }
            pre_[static_cast<size_t>(x) + 1] = bid;
        }
        nodes_ = 2 * static_cast<uint64_t>(len);
    }
    if (std::max(suf_[0], pre_[static_cast<size_t>(len)]) > k) {  // no alignment within the budget
        st.popped = st.pushed = nodes_;
        return;
    }

    if (key_of_.bucket_count() > 1024) decltype(key_of_)().swap(key_of_);  // clear() writes every bucket
    else key_of_.clear();
    keys_.clear();
    heap_ = decltype(heap_)();
    seq_ = 0;
    aborted_ = false;
    piece_of_.resize(static_cast<size_t>(len));

    const bool stop_rules = !p_.non_stop;
    const auto known = [&]() { return stop_rules && ctl.best_score != INT_MAX; };
    // Delivers the found loci with a score below `below`; false once a stop rule ended the search.
    const auto flush = [&](int64_t below) {
        while (!heap_.empty() && heap_.top().score < below) {
            const Point pt = heap_.top();
            heap_.pop();
            KeyRec& r = keys_[pt.key];
            if (r.delivered) continue;
            if (known()) {
                if (int64_t{pt.score} > int64_t{ctl.best_score} + p_.s_mm) {
                    st.end = SearchEnd::ScoreWindow;
                    return false;
                }
                if (pt.score > ctl.best_score) {
                    if (ctl.best_count > p_.max_top2) {
                        st.end = SearchEnd::Top2b;
                        return false;
                    }
                    if (ctl.dstar >= 0 && pt.diffs > ctl.dstar + 1) continue;  // the d* window
                }
            }
            r.delivered = true;
            RyHit h;
            h.k = r.k;
            h.l = r.k + r.s - 1;
            h.n_mm = pt.mm;
            h.n_gapo = pt.go;
            h.n_gape = pt.ge;
            h.n_ins = r.ni;
            h.n_del = r.nd;
            h.score = pt.score;
            ++st.hits;
            st.rows += r.s;
            on_hit(static_cast<const RyHit&>(h));
            if (ctl.stop) {
                st.end = SearchEnd::Stopped;
                return false;
            }
        }
        return true;
    };

    bool ended = false;
    for (int e = 0; e <= k && !ended; ++e) {
        // Every alignment not found yet has at least e differences: score >= e * pmin.
        const int64_t floor_score = int64_t{e} * pmin_;
        cap_ = INT_MAX;
        md_on_ = false;
        if (known()) {
            if (floor_score > int64_t{ctl.best_score} + p_.s_mm) break;
            cap_ = ctl.best_score + p_.s_mm;
            if (floor_score > ctl.best_score) {  // s* and d* are final
                if (ctl.best_count > p_.max_top2) break;
                if (ctl.dstar >= 0) {
                    if (e > ctl.dstar + 1) break;
                    md_on_ = true;
                    sstar_ = ctl.best_score;
                    md_ = ctl.dstar + 1;
                }
            }
        }
        e_ = e;
        const int P = pieces(e, len);
        pb_.resize(static_cast<size_t>(P) + 1);
        for (int j = 0; j <= P; ++j) pb_[static_cast<size_t>(j)] = static_cast<int>(int64_t{j} * len / P);
        for (int j = 0; j < P; ++j)
            for (int x = pb_[static_cast<size_t>(j)]; x < pb_[static_cast<size_t>(j) + 1]; ++x)
                piece_of_[static_cast<size_t>(x)] = j;
        if (P >= e + 1 || p_.scheme_seed_len > 0) {
            redundancy_ = true;
            for (int i = 0; i < P && !aborted_; ++i) run_search(i);
        } else {  // a read shorter than e + 1 bases: one search from the read's end, as RySearcher
            redundancy_ = false;
            lo0_ = hi0_ = len;
            ++nodes_;
            left(Bi{0, 0, n_ + 1}, len - 1, Cnt{}, kM, 0, false);
        }
        if (aborted_) break;
        ended = !flush(e == k ? INT64_MAX : (int64_t{e} + 1) * pmin_);
    }
    if (!ended) flush(INT64_MAX);  // the loci left after an early end of the strata (or an abort)
    if (aborted_) {
        st.aborted = true;
        st.end = SearchEnd::Aborted;
    }
    st.popped = st.pushed = nodes_;
}

}  // namespace brewery

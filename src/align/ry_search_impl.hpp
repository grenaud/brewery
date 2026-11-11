// Template implementation of RySearcher, included at the end of ry_search.hpp.
//
// The structure follows bwt_match_gap (bwtgap.c:109-264) statement by statement; the
// spec's pseudocode (§3.4) uses the same names. Differences from bwa are listed in
// ry_search.hpp. RY specifics:
//   * a match/mismatch step has one mismatch child (the other RY symbol) and the match
//     child, pushed last as in bwa; a read N has two mismatch children (Y, then R);
//   * a deletion has two children;
//   * the D array is computed on the reversed, uncomplemented read, which in RY is the
//     position-wise complement 1 - x of S (spec §3.2);
//   * text mode (ry_search.hpp): an entry whose interval is a single row is located on its
//     first pop and from then on extended against the 2-bit text, with one child per step;
//   * row mode (ry_search.hpp): an entry whose interval has at most hi_rows rows is expanded by
//     expand_rows(), which makes the same children with row sets (row_set.hpp).
#pragma once

#include "align/ry_search.hpp"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <stdexcept>

namespace brewery {

namespace ry_search_detail {

constexpr uint8_t kN = 4;  ///< N in the RY image of the read

/// bwa's int_log2 (bwtgap.c:98-107): floor(log2(v)), 0 for v == 0.
inline int int_log2(uint32_t v) {
    int c = 0;
    if (v & 0xffff0000u) { v >>= 16; c |= 16; }
    if (v & 0xff00) { v >>= 8; c |= 8; }
    if (v & 0xf0) { v >>= 4; c |= 4; }
    if (v & 0xc) { v >>= 2; c |= 2; }
    if (v & 0x2) c |= 1;
    return c;
}

}  // namespace ry_search_detail

template <class FM>
RySearcher<FM>::RySearcher(const FM& fm, const SearchParams& p, const DnaText* text) : fm_(&fm), p_(p) {
    if (text) {
        if (!text->pac || 2 * text->l_pac != fm.seq_len())
            throw std::invalid_argument("RySearcher: the DnaText does not match the index");
        text_mode_ = true;
        text_ = *text;
    }
    if (p.s_mm < 0 || p.s_gapo < 0 || p.s_gape < 0)
        throw std::invalid_argument("RySearcher: penalties must be non-negative");
    // The counters are stored in 8 bits, as in bwa's gap_entry_t; so are the inserted and deleted
    // bases, whence the bound on the sum (one gap operation adds one base).
    if (p.max_gapo < 0 || p.max_gape < 0 || p.max_gapo + p.max_gape > 255)
        throw std::invalid_argument("RySearcher: max_gapo and max_gape must be non-negative with a sum of at most 255");
    if (p.indel_end_skip < 0 || p.max_del_occ < 0 || p.max_entries < 0 || p.max_seed_diff < 0)
        throw std::invalid_argument("RySearcher: limits must be non-negative");
    n_ = fm.seq_len();
    l2_[0] = fm.L2(0);
    l2_[1] = fm.L2(1);
    // Row mode needs GAPE mode (ry_search.hpp): with -e the verifier's DP turns a gapped path
    // into alignments the search cannot reach, which the rows' own differences do not bound.
    if (p.hi_rows > 0 && fm.has_hi_plane() && p.gape_mode) {
        row_mode_ = true;
        primary_ = fm.primary();
    }
    score_unit_ = std::gcd(std::gcd(p.s_mm, p.s_gapo), p.s_gape);
    if (score_unit_ == 0) score_unit_ = 1;
}

template <class FM>
void RySearcher<FM>::cal_width(const uint8_t* str, int len, Width* width) const {
    uint64_t k = 0, l = n_;
    int bid = 0;
    for (int i = 0; i < len; ++i) {
        const uint8_t c = str[i];
        if (c < 2) {
            uint64_t ok[2], ol[2];
            fm_->occ2(k - 1, l, ok, ol);
            k = l2_[c] + ok[c] + 1;
            l = l2_[c] + ol[c];
        }
        if (k > l || c > 1) {  // restart after the failing symbol
            k = 0;
            l = n_;
            ++bid;
        }
        width[i] = Width{l - k + 1, bid};
    }
    width[len] = Width{0, bid + 1};
}

// The same greedy segmentation as cal_width (on str_ = the RY complement of S, so the interval
// holds revcomp(S[a..i]) for the current segment start a), where a segment also breaks once
// its RY interval has at most bound_rows rows and none of their texts matches revcomp(S[a..i])
// in DNA. The occurrences that still match are then followed on the text, one base to the
// left per step. Every broken segment has no occurrence under the text-mode rules, so any
// alignment needs a counted difference inside it: the count stays a lower bound (bwa's
// argument, spec §3.2). The pair (T[q], complement of S[j]) has the class of S[j] against the
// other strand.
template <class FM>
void RySearcher<FM>::cal_bound_dna(int len, int* bound) {
    const uint64_t max_rows = static_cast<uint64_t>(std::max(p_.bound_rows, 1));
    uint64_t k = 0, l = n_;
    int bid = 0, a = 0;
    bool located = false;
    std::vector<uint64_t>& occ = bound_occ_;
    occ.clear();
    for (int i = 0; i < len; ++i) {
        const uint8_t c = str_[i];
        const uint8_t x = static_cast<uint8_t>(3 - s_[i]);
        bool broken = c > 1;
        if (!broken && located) {
            size_t kept = 0;
            for (const uint64_t q : occ)
                if (q > 0 && text_class(text_.at(q - 1), x) == 0) occ[kept++] = q - 1;
            occ.resize(kept);
            broken = kept == 0;
        } else if (!broken) {
            uint64_t ok[2], ol[2];
            fm_->occ2(k - 1, l, ok, ol);
            k = l2_[c] + ok[c] + 1;
            l = l2_[c] + ol[c];
            broken = k > l;
            if (!broken && l - k + 1 <= max_rows) {
                located = true;
                for (uint64_t r = k; r <= l; ++r) {
                    const uint64_t q = fm_->sa(r);
                    bool match = true;
                    for (int t = 0; t <= i - a && match; ++t)
                        match = text_class(text_.at(q + static_cast<uint64_t>(t)), static_cast<uint8_t>(3 - s_[i - t])) == 0;
                    if (match) occ.push_back(q);
                }
                broken = occ.empty();
            }
        }
        if (broken) {
            k = 0;
            l = n_;
            located = false;
            occ.clear();
            ++bid;
            a = i + 1;
        }
        bound[i] = bid;
    }
    bound[len] = bid + 1;
}

// bwt_match_exact_alt on the RY image: extends [k, l] by S[i-1], ..., S[0].
template <class FM>
bool RySearcher<FM>::match_exact(int i, uint64_t& k, uint64_t& l) const {
    uint64_t kk = k, ll = l;
    for (int j = i - 1; j >= 0; --j) {
        const uint8_t c = ry_[j];
        if (c == ry_search_detail::kN) return false;
        uint64_t ok[2], ol[2];
        fm_->occ2(kk - 1, ll, ok, ol);
        kk = l2_[c] + ok[c] + 1;
        ll = l2_[c] + ol[c];
        if (kk > ll) return false;
    }
    k = kk;
    l = ll;
    return true;
}

template <class FM>
int RySearcher<FM>::text_class(uint8_t t, uint8_t x) const {
    if (x > 3) return 1;
    const unsigned d = static_cast<unsigned>(t ^ x);
    if (d == 0) return 0;
    if (d & 1) return 1;
    // A transition. Damage in reference orientation is ref C -> read T or ref G -> read A; the
    // pair (T[q], S[j]) is the reference/read pair of either strand or its complement, and the
    // damage set is closed under complementing both, so the test is t in {C, G}.
    return text_.damage_free && (t == 1 || t == 2) ? 0 : 2;
}

template <class FM>
int RySearcher<FM>::text_mismatches(int i, int len, uint64_t p) const {
    int mm = 0;
    for (int j = i; j < len; ++j) mm += text_class(text_.at(p + static_cast<uint64_t>(j - i)), s_[j]) != 0;
    return mm;
}

template <class FM>
bool RySearcher<FM>::match_text(int i, uint64_t p) const {
    if (p < static_cast<uint64_t>(i)) return false;
    for (int j = 0; j < i; ++j)
        if (text_class(text_.at(p - static_cast<uint64_t>(i - j)), s_[j]) != 0) return false;
    return true;
}

template <class FM>
bool RySearcher<FM>::is_duplicate_gapped(RyHit& h) {
    const uint64_t k = h.located ? h.pos : h.k, l = h.located ? kLocated : h.l;
    const uint64_t nw = h.located ? 0 : rowset::words_for(l - k + 1);
    for (GappedKey& g : gapped_hits_) {
        if (g.k != k || g.l != l || g.n_ins != h.n_ins || g.n_del != h.n_del) continue;
        if (g.mask == kNoRows) return true;  // every row was delivered before
        // Row mode: the verifier sees an identical candidate only for rows delivered before.
        uint64_t* seen = &gapped_masks_[g.mask];
        dedup_mask_.resize(nw);
        const uint64_t tail = (l - k + 1) & 63;
        uint64_t fresh = 0;
        for (uint64_t w = 0; w < nw; ++w) {
            const uint64_t rows = h.row_mask ? h.row_mask[w] : w + 1 == nw && tail ? (uint64_t{1} << tail) - 1 : ~uint64_t{0};
            dedup_mask_[w] = rows & ~seen[w];
            seen[w] |= rows;
            fresh += rowset::popcount(dedup_mask_[w]);
        }
        if (!h.row_mask) g.mask = kNoRows;
        if (fresh == 0) return true;
        h.row_mask = dedup_mask_.data();
        h.n_alive = fresh;
        return false;
    }
    GappedKey key{k, l, h.n_ins, h.n_del, kNoRows};
    if (h.row_mask) {
        key.mask = static_cast<uint32_t>(gapped_masks_.size());
        gapped_masks_.insert(gapped_masks_.end(), h.row_mask, h.row_mask + nw);
    }
    gapped_hits_.push_back(key);
    return false;
}

template <class FM>
rowset::ParentBits RySearcher<FM>::gather(uint64_t k, uint64_t n, bool with_hi) {
    rowset::ParentBits pb;
    pb.n = n;
    const uint64_t tail_mask = n & 63 ? (uint64_t{1} << (n & 63)) - 1 : ~uint64_t{0};
    uint64_t *sel0, *sel1, *hi = nullptr;
    uint64_t nw = 1;
    if (n <= 64) {  // most row sets: one word, no vectors
        sel0 = &word_bits_[0];
        sel1 = &word_bits_[1];
        sel1[0] = fm_->bwt_bits(k);
        if (with_hi) {
            hi = &word_bits_[2];
            hi[0] = fm_->hi_bits(k);
        }
    } else {
        nw = rowset::words_for(n);
        for (auto& v : gsel_)
            if (v.size() < nw) v.resize(nw);
        if (with_hi && ghi_.size() < nw) ghi_.resize(nw);
        sel0 = gsel_[0].data();
        sel1 = gsel_[1].data();
        if (with_hi) hi = ghi_.data();
        fm_->row_bits(k, nw, sel1, hi);
    }
    for (uint64_t w = 0; w < nw; ++w) sel0[w] = ~sel1[w];
    sel1[nw - 1] &= tail_mask;
    sel0[nw - 1] &= tail_mask;
    if (primary_ >= k && primary_ - k < n) {  // the $ row is stored as 0 but extends by neither symbol
        const uint64_t off = primary_ - k;
        sel0[off >> 6] &= ~(uint64_t{1} << (off & 63));
    }
    pb.sel[0] = sel0;
    pb.sel[1] = sel1;
    pb.hi = hi;
    return pb;
}

template <class FM>
bool RySearcher<FM>::match_exact_rows(int i, uint64_t& k, uint64_t& l, RowState& rs) {
    uint64_t kk = k, ll = l;
    const uint64_t* cur = rs.set;
    uint64_t alive = rs.alive;
    int buf = 0;
    for (int j = i - 1; j >= 0; --j) {
        const uint8_t c = ry_[j];
        if (c == ry_search_detail::kN) return false;
        uint64_t ok[2], ol[2];
        fm_->occ2(kk - 1, ll, ok, ol);
        const uint64_t k1 = l2_[c] + ok[c] + 1, l1 = l2_[c] + ol[c];
        if (k1 > l1) return false;
        rowset::ChildSpec spec[2];
        rowset::ChildSpec& sc = spec[c];
        sc.want = true;
        sc.count = rowset::counts_transitions_at(s_[j], p_.hi_damage_free);
        sc.hi_ref = s_[j] >> 1 ? ~uint64_t{0} : 0;
        sc.thr = 0;  // no difference left
        sc.n = l1 - k1 + 1;
        if (cur || sc.count) {  // otherwise every row stays alive with counter 0
            std::vector<uint64_t>& out = exact_[buf];
            out.resize((1 + static_cast<size_t>(planes_)) * rowset::words_for(sc.n));
            sc.out = out.data();
            rowset::split(gather(kk, ll - kk + 1, sc.count), cur, planes_, spec);
            if (sc.n_alive == 0) return false;
            cur = out.data();
            alive = sc.n_alive;
            buf ^= 1;
        } else {
            alive = sc.n;
        }
        kk = k1;
        ll = l1;
    }
    k = kk;
    l = ll;
    rs.set = cur;
    rs.n = ll - kk + 1;
    rs.alive = alive;
    return true;
}

template <class FM>
uint64_t* RySearcher<FM>::child_buffer(int c, uint64_t n, uint32_t& handle) {
    handle = arena_.alloc(n);
    if (handle != kNoRows) return arena_.get(handle);
    spill_[c].resize((1 + static_cast<size_t>(planes_)) * rowset::words_for(n));
    return spill_[c].data();
}

template <class FM>
void RySearcher<FM>::push_rows(uint64_t k, uint64_t l, uint32_t handle, uint64_t alive, bool zero, int i, int n_mm,
                               int n_hid, int n_gapo, int n_gape, int n_ins, int n_del, State state, SearchStats& st) {
    const uint64_t n = l - k + 1;
    if (alive == 0) {
        if (handle != kNoRows) arena_.free(handle, n);
        ++st.row_dead;
        return;
    }
    if (handle == kNoRows) {  // the arena is full: as without row mode
        ++st.row_fallbacks;
        push(k, l, i, n_mm, n_hid, n_gapo, n_gape, n_ins, n_del, state);
        return;
    }
    if (p_.hi_fold && !zero) {
        uint64_t* set = arena_.get(handle);
        const int v = rowset::min_counter(set, n, planes_);
        if (v > 0) {
            rowset::subtract(set, n, planes_, v);
            n_mm += v;
            n_hid += v;
        }
    }
    push(k, l, i, n_mm, n_hid, n_gapo, n_gape, n_ins, n_del, state, handle);
}

// The children of the plain expansion in search(), in the same order, with row sets. Children
// of a fresh set (every row alive, counters 0) that count nothing are fresh sets again: they
// are pushed without rows and get a fresh set when popped.
template <class FM>
void RySearcher<FM>::expand_rows(const Entry& e, const RowState& rs, int i, int md, int g, bool allow_diff,
                                 bool allow_m, bool gap_ok, int n_gaps, const uint64_t ok[2], const uint64_t ol[2],
                                 SearchStats& st) {
    using ry_search_detail::kN;
    const uint64_t k = e.k, l = e.l, n = rs.n;
    const uint64_t k1[2] = {l2_[0] + ok[0] + 1, l2_[1] + ok[1] + 1};
    const uint64_t l1[2] = {l2_[0] + ol[0], l2_[1] + ol[1]};
    const uint8_t x = ry_[i];
    const bool count = x != kN && rowset::counts_transitions_at(s_[i], p_.hi_damage_free);
    const bool fresh = rs.set == nullptr;
    ++st.row_pops;
    bool gathered = false;
    rowset::ParentBits pb;
    const auto split = [&](rowset::ChildSpec spec[2]) {
        if (!gathered) {
            pb = gather(k, n, count);
            gathered = true;
        }
        rowset::split(pb, rs.set, planes_, spec);
        st.row_words += rowset::words_for(n);
    };
    const int ge = p_.gape_mode ? 1 : 0;

    // Indels (bwtgap.c:215-243).
    if (gap_ok) {
        // A child at read index ci keeps the rows that can still complete: counter at most
        // md - g_child - D(ci), as the entry-level prune at its pop.
        const auto insertion = [&](int g_child, int n_gapo, int n_gape) {
            const int thr = md - g_child - bound_before(i);
            if (thr < 0) return;
            if (fresh) {
                push(k, l, i, e.n_mm, e.n_hid, n_gapo, n_gape, e.n_ins + 1, e.n_del, kStateI);
                return;
            }
            uint32_t h;
            uint64_t* out = child_buffer(0, n, h);
            const uint64_t alive = rowset::filter(rs.set, n, planes_, thr, out);
            push_rows(k, l, h, alive, false, i, e.n_mm, e.n_hid, n_gapo, n_gape, e.n_ins + 1, e.n_del, kStateI, st);
        };
        const auto deletions = [&](int g_child, int n_gapo, int n_gape) {
            const int thr = md - g_child - bound_before(i + 1);
            if (thr < 0) return;
            rowset::ChildSpec spec[2];
            uint32_t h[2] = {kNoRows, kNoRows};
            for (int c = 0; c < 2; ++c) {
                if (k1[c] > l1[c]) continue;
                if (fresh) {
                    push(k1[c], l1[c], i + 1, e.n_mm, e.n_hid, n_gapo, n_gape, e.n_ins, e.n_del + 1, kStateD);
                    continue;
                }
                spec[c].want = true;
                spec[c].thr = thr;
                spec[c].n = l1[c] - k1[c] + 1;
                spec[c].out = child_buffer(c, spec[c].n, h[c]);
            }
            if (!spec[0].want && !spec[1].want) return;
            split(spec);
            for (int c = 0; c < 2; ++c)
                if (spec[c].want)
                    push_rows(k1[c], l1[c], h[c], spec[c].n_alive, spec[c].zero, i + 1, e.n_mm, e.n_hid, n_gapo,
                              n_gape, e.n_ins, e.n_del + 1, kStateD, st);
        };
        if (e.state == kStateM) {
            if (e.n_gapo < p_.max_gapo) {
                insertion(g + 1, e.n_gapo + 1, e.n_gape);
                deletions(g + 1, e.n_gapo + 1, e.n_gape);
            }
        } else if (e.state == kStateI) {
            if (e.n_gape < p_.max_gape) insertion(g + ge, e.n_gapo, e.n_gape + 1);
        } else if (e.n_gape < p_.max_gape && (n_gaps < md || n < static_cast<uint64_t>(p_.max_del_occ))) {
            deletions(g + ge, e.n_gapo, e.n_gape + 1);
        }
    }

    // Match and mismatch (bwtgap.c:244-258): the match child last, as in the plain code.
    const int m = md - g;
    int order[2] = {-1, -1};  // push order of the symbols
    int is_mm[2] = {0, 0};
    if (allow_diff && allow_m) {
        if (x == kN) {
            order[0] = 1;
            order[1] = 0;
            is_mm[0] = is_mm[1] = 1;
        } else {
            order[0] = 1 - x;
            order[1] = x;
            is_mm[1 - x] = 1;
        }
    } else if (x != kN) {
        order[1] = x;
    }
    rowset::ChildSpec spec[2];
    uint32_t h[2] = {kNoRows, kNoRows};
    bool plain[2] = {false, false};
    for (const int c : order) {
        if (c < 0 || k1[c] > l1[c]) continue;
        const int thr = m - is_mm[c] - bound_before(i);
        if (thr < 0) continue;
        const bool counted = !is_mm[c] && count;
        if (fresh && !counted) {
            plain[c] = true;
            continue;
        }
        spec[c].want = true;
        spec[c].count = counted;
        spec[c].hi_ref = s_[i] >> 1 ? ~uint64_t{0} : 0;
        spec[c].thr = thr;
        spec[c].n = l1[c] - k1[c] + 1;
        spec[c].out = child_buffer(c, spec[c].n, h[c]);
    }
    if (spec[0].want || spec[1].want) split(spec);
    for (const int c : order) {
        if (c < 0) continue;
        if (plain[c])
            push(k1[c], l1[c], i, e.n_mm + is_mm[c], e.n_hid, e.n_gapo, e.n_gape, e.n_ins, e.n_del, kStateM);
        else if (spec[c].want)
            push_rows(k1[c], l1[c], h[c], spec[c].n_alive, spec[c].zero, i, e.n_mm + is_mm[c], e.n_hid, e.n_gapo,
                      e.n_gape, e.n_ins, e.n_del, kStateM, st);
    }
}

template <class FM>
void RySearcher<FM>::reset_queue(int n_buckets) {
    if (static_cast<int>(buckets_.size()) < n_buckets) buckets_.resize(n_buckets);
    // Keep the capacity for the next read, except after a rare huge search (up to -m entries,
    // 32 bytes each), which would otherwise pin its memory for the rest of the run.
    constexpr size_t kKeep = size_t{1} << 16;
    for (auto& b : buckets_) {
        if (b.capacity() > kKeep)
            std::vector<Entry>().swap(b);
        else
            b.clear();
    }
    n_buckets_ = n_buckets;
    nonempty_.assign((n_buckets + 63) / 64, 0);
    best_ = n_buckets;
    n_entries_ = 0;
    n_pushed_ = 0;
}

template <class FM>
void RySearcher<FM>::push(uint64_t k, uint64_t l, int i, int n_mm, int n_hid, int n_gapo, int n_gape,
                          int n_ins, int n_del, State state, uint32_t rows) {
    const int score = n_mm * p_.s_mm + n_gapo * p_.s_gapo + n_gape * p_.s_gape;
    // A child that its pop would discard at once is not queued: the budget and bound tests of
    // search() with this expansion's budget (no entry popped later has a larger one), and the
    // score window, which only narrows. Only the queue size (-m) and the statistics change.
    // A row set (row mode) whose entry is not queued goes back to the arena.
    const int m = push_md_ - (n_mm + n_gapo + (p_.gape_mode ? n_gape : 0));
    const int m_ry = ry_cap_ ? ry_left(n_mm, n_hid, n_gapo, n_gape) : m;
    if (m < 0 || (i > 0 && m < bound_[static_cast<size_t>(i - 1)]) || score > push_max_score_ ||
        (ry_cap_ && (m_ry < 0 || (i > 0 && m_ry < width_[static_cast<size_t>(i - 1)].bid)))) {
        if (rows != kNoRows) arena_.free(rows, l - k + 1);
        return;
    }
    const int b = score / score_unit_;
    assert(b < n_buckets_);
    buckets_[b].push_back(Entry{k, l, i, rows, static_cast<uint8_t>(n_ins), static_cast<uint8_t>(n_del),
                                static_cast<uint8_t>(n_mm), static_cast<uint8_t>(n_gapo),
                                static_cast<uint8_t>(n_gape), state, static_cast<uint8_t>(n_hid)});
    nonempty_[b >> 6] |= uint64_t{1} << (b & 63);
    if (b < best_) best_ = b;
    ++n_entries_;
    ++n_pushed_;
}

template <class FM>
typename RySearcher<FM>::Entry RySearcher<FM>::pop() {
    std::vector<Entry>& q = buckets_[best_];
    const Entry e = q.back();
    q.pop_back();
    --n_entries_;
    if (q.empty()) {
        nonempty_[best_ >> 6] &= ~(uint64_t{1} << (best_ & 63));
        size_t w = static_cast<size_t>(best_ >> 6);
        uint64_t bits = nonempty_[w] & (~uint64_t{0} << (best_ & 63));
        while (bits == 0 && ++w < nonempty_.size()) bits = nonempty_[w];
        best_ = bits ? static_cast<int>(w * 64) + __builtin_ctzll(bits) : n_buckets_;
    }
    return e;
}

template <class FM>
template <class OnHit>
void RySearcher<FM>::search(const uint8_t* s, int len, int max_diff, int ry_max_diff, SearchControl& ctl,
                            OnHit&& on_hit, SearchStats* stats) {
    using ry_search_detail::kN;
    SearchStats local;
    SearchStats& st = stats ? *stats : local;
    st = SearchStats{};
    if (len <= 0) return;
    if (max_diff > 254) throw std::invalid_argument("RySearcher: max_diff must be at most 254");
    if (ry_max_diff < 0) throw std::invalid_argument("RySearcher: ry_max_diff must be non-negative");
    ry_md_ = std::min(ry_max_diff, max_diff);
    ry_cap_ = ry_md_ < max_diff;

    s_ = s;
    ry_.resize(len);
    str_.resize(len);
    int n_n = 0;
    for (int j = 0; j < len; ++j) {
        const bool is_n = s[j] > 3;
        ry_[j] = is_n ? kN : (s[j] & 1);
        str_[j] = is_n ? kN : (1 - ry_[j]);
        n_n += is_n;
    }
    if (n_n > ry_md_) {  // bwtgap.c:121-127 (an N is an RY difference)
        st.end = SearchEnd::TooManyN;
        return;
    }

    width_.resize(len + 1);
    cal_width(str_.data(), len, width_.data());
    const Width* const W = width_.data();
    bound_.resize(len + 1);
    if (text_mode_)
        cal_bound_dna(len, bound_.data());
    else
        for (int j = 0; j <= len; ++j) bound_[j] = W[j].bid;
    const int* const B = bound_.data();
    // Seed widths: the read's first seed_len bases = the suffix of S consumed first.
    const int seed_len = p_.seed_len;
    const Width* SW = nullptr;
    if (seed_len > 0 && seed_len < len) {
        seed_width_.resize(seed_len + 1);
        cal_width(str_.data() + (len - seed_len), seed_len, seed_width_.data());
        SW = seed_width_.data();
    }
    // Row mode only where every accepted alignment is reached by a search path of its own (GAPE
    // mode, no seed: ry_search.hpp); with the seed applied, the verifier's DP can turn a path into
    // an alignment whose own path breaks the seed, and row mode may kill that path's rows.
    const bool track_rows = row_mode_ && SW == nullptr;

    // Every pushed entry has n_mm <= max_diff + 1, n_gapo <= max_gapo, n_gape <= max_gape.
    const int64_t max_score = int64_t{max_diff + 1} * p_.s_mm + int64_t{p_.max_gapo + 1} * p_.s_gapo +
                              int64_t{p_.max_gape + 1} * p_.s_gape;
    if (max_score / score_unit_ >= (int64_t{1} << 24))
        throw std::invalid_argument("RySearcher: penalties too large for the bucket queue");
    reset_queue(static_cast<int>(max_score / score_unit_) + 1);
    gapped_hits_.clear();
    gapped_masks_.clear();
    planes_ = rowset::planes_for(max_diff);
    if (row_mode_) arena_.reset(planes_, p_.hi_arena_words);
    push_md_ = max_diff;
    push_max_score_ = INT_MAX;
    push(0, n_, len, 0, 0, 0, 0, 0, 0, kStateM);

    const uint64_t max_entries = static_cast<uint64_t>(p_.max_entries);
    while (n_entries_ > 0) {
        if (n_entries_ > st.max_queue) st.max_queue = n_entries_;
        if (n_entries_ > max_entries) {
            st.aborted = true;
            st.end = SearchEnd::Aborted;
            break;
        }
        Entry e = pop();
        ++st.popped;
        const int score = score_of(e);

        // Window and stop rules (ry_search.hpp). Popped scores never decrease.
        int md = max_diff;
        if (!p_.non_stop && ctl.best_score != INT_MAX) {
            if (int64_t{score} > int64_t{ctl.best_score} + p_.s_mm) {
                st.end = SearchEnd::ScoreWindow;
                break;
            }
            if (score > ctl.best_score) {
                if (ctl.best_count > p_.max_top2) {
                    st.end = SearchEnd::Top2b;
                    break;
                }
                if (ctl.dstar >= 0 && ctl.dstar < md - 1) md = ctl.dstar + 1;
            }
        }
        push_md_ = md;
        push_max_score_ = p_.non_stop || ctl.best_score == INT_MAX || ctl.best_score > INT_MAX - p_.s_mm
                              ? INT_MAX
                              : ctl.best_score + p_.s_mm;

        // Row mode: once md has shrunk below the md of the push (the d* window), the rows that
        // can no longer complete within it die, and an entry without rows left is dropped.
        // While md == max_diff the push already applied the same threshold.
        RowState rs;
        if (e.rows != kNoRows) {
            uint64_t* set = arena_.get(e.rows);
            rs.n = e.l - e.k + 1;
            if (md < max_diff) {
                const int thr = md - (e.n_mm + e.n_gapo + (p_.gape_mode ? e.n_gape : 0)) - bound_before(e.i);
                rs.alive = thr < 0 ? 0 : rowset::filter(set, rs.n, planes_, thr, set);
                if (rs.alive == 0) {
                    release_rows(e);
                    if (thr >= 0) ++st.row_dead;
                    continue;
                }
            }
            rs.on = true;
            rs.set = set;
        }

        // Text mode: locate a single row once. An ungapped path is aligned to T[p, ...)
        // base by base, so its counted transitions are added now; the entry then waits for
        // its higher score in the queue. An entry with no difference left ends in the exact
        // match below, where the SA lookup would cost more than it saves.
        if (text_mode_ && e.k == e.l && e.n_mm + e.n_gapo + (p_.gape_mode ? e.n_gape : 0) < md) {
            release_rows(e);
            e.rows = kNoRows;
            rs = RowState{};
            e.k = fm_->sa(e.k);
            e.l = kLocated;
            ++st.located;
            if (e.n_gapo == 0) {
                const int mm = text_mismatches(e.i, len, e.k);
                if (mm > e.n_mm) {  // the RY mismatches stay, the rest are counted transitions
                    if (mm <= max_diff) push(e.k, kLocated, e.i, mm, mm - (e.n_mm - e.n_hid), 0, 0, 0, 0, kStateM);
                    continue;
                }
            }
        }
        const bool located = e.l == kLocated;

        const int g = e.n_mm + e.n_gapo + (p_.gape_mode ? e.n_gape : 0);
        const int m = md - g;
        int i = e.i;
        if (m < 0 || (i > 0 && m < B[i - 1])) {
            release_rows(e);
            continue;
        }
        // The seed limit applies to RY differences only: not to the transitions text mode
        // counted or row mode folded into n_mm (n_hid), which a plain search never sees.
        const int m_seed = p_.max_seed_diff - (g - static_cast<int>(e.n_hid));
        // RY differences left (the push tested them against the RY D array already).
        const int m_ry = ry_cap_ ? ry_left(e.n_mm, e.n_hid, e.n_gapo, e.n_gape) : m;
        if (!rs.on && track_rows && !located && e.l - e.k < p_.hi_rows) {  // a fresh row set
            rs.on = true;
            rs.n = rs.alive = e.l - e.k + 1;
        }

        uint64_t k = e.k, l = e.l;
        bool hit = i == 0;
        // No RY difference left: an exact RY match, unless text or row mode can still count a
        // transition within the budget m (their exact matches allow none).
        const bool exact_only = m == 0 || (m_ry == 0 && !located && !rs.on);
        if (!hit && exact_only && (e.state == kStateM || p_.gape_mode || e.n_gape == p_.max_gape)) {
            // No difference left: only an exact match.
            bool matched;
            if (located)
                matched = match_text(i, k);
            else if (rs.on)
                matched = match_exact_rows(i, k, l, rs);
            else
                matched = match_exact(i, k, l);
            if (!matched) {
                release_rows(e);
                continue;
            }
            if (located) k -= static_cast<uint64_t>(i);
            hit = true;
        }
        if (hit) {
            RyHit h;
            h.located = located || (text_mode_ && k == l);
            if (located) {
                h.pos = k;
            } else if (h.located) {  // a single row completed by match_exact: same key as text mode
                h.pos = fm_->sa(k);
                ++st.located;
            } else {
                h.k = k;
                h.l = l;
                if (rs.on && rs.set) {
                    if (rs.alive == RowState::kUnknown) {
                        rs.alive = 0;
                        for (uint64_t w = 0; w < rowset::words_for(rs.n); ++w) rs.alive += rowset::popcount(rs.set[w]);
                    }
                    if (rs.alive < rs.n) {
                        h.row_mask = rs.set;
                        h.n_alive = rs.alive;
                    }
                }
            }
            h.n_mm = e.n_mm;
            h.n_gapo = e.n_gapo;
            h.n_gape = e.n_gape;
            h.n_ins = e.n_ins;
            h.n_del = e.n_del;
            h.score = score;
            const uint64_t filtered = h.row_mask ? rs.n - rs.alive : 0;
            if (h.n_gapo > 0 && is_duplicate_gapped(h)) {
                ++st.duplicates;
                release_rows(e);
                continue;
            }
            ++st.hits;
            st.rows += h.located ? 1 : h.row_mask ? h.n_alive : l - k + 1;
            st.rows_filtered += filtered;
            if (rs.on) ++st.row_pops;
            on_hit(static_cast<const RyHit&>(h));
            release_rows(e);
            if (ctl.stop) {
                st.end = SearchEnd::Stopped;
                break;
            }
            continue;
        }

        --i;  // S[i] is the next symbol

        // allow_diff/allow_m: an RY difference (mismatch or gap); allow_counted: a counted
        // transition (text mode), which uses the budget but, being an RY match, not the seed's.
        bool allow_diff = true, allow_m = true, allow_counted = true;
        if (i > 0) {
            // allow_M keeps the RY widths: its argument (spec §3.6) is about RY occurrences
            // and holds for any budget m that bounds the RY differences.
            if (B[i - 1] > m - 1)
                allow_diff = allow_counted = false;
            else if (W[i - 1].bid == m - 1 && W[i].bid == m - 1 && W[i - 1].w == W[i].w)
                allow_m = false;
            // The RY budget, with the RY D array (a counted transition does not use it).
            if (ry_cap_) {
                if (W[i - 1].bid > m_ry - 1)
                    allow_diff = false;
                else if (W[i - 1].bid == m_ry - 1 && W[i].bid == m_ry - 1 && W[i - 1].w == W[i].w)
                    allow_m = false;
            }
            if (SW) {
                const int ii = i - (len - seed_len);
                if (ii > 0) {
                    if (SW[ii - 1].bid > m_seed - 1)
                        allow_diff = false;
                    else if (SW[ii - 1].bid == m_seed - 1 && SW[ii].bid == m_seed - 1 &&
                             SW[ii - 1].w == SW[ii].w)
                        allow_m = false;
                }
            }
        }
        const int n_gaps = e.n_gapo + e.n_gape;
        const int margin =
            p_.indel_end_skip +
            (p_.log_gap ? ry_search_detail::int_log2(static_cast<uint32_t>(n_gaps)) / 2 + 1 : n_gaps);
        const bool gap_ok = allow_diff && i >= margin && len - i >= margin;

        if (located) {
            // One child per operation: an insertion stays at p; a deletion or an aligned base
            // consumes T[p - 1] (nothing precedes T[0], as $ does in the index).
            const uint64_t p = k;
            if (gap_ok) {
                if (e.state == kStateM) {
                    if (e.n_gapo < p_.max_gapo) {
                        push(p, kLocated, i, e.n_mm, e.n_hid, e.n_gapo + 1, e.n_gape, e.n_ins + 1, e.n_del, kStateI);
                        if (p > 0)
                            push(p - 1, kLocated, i + 1, e.n_mm, e.n_hid, e.n_gapo + 1, e.n_gape, e.n_ins, e.n_del + 1, kStateD);
                    }
                } else if (e.state == kStateI) {
                    if (e.n_gape < p_.max_gape)
                        push(p, kLocated, i, e.n_mm, e.n_hid, e.n_gapo, e.n_gape + 1, e.n_ins + 1, e.n_del, kStateI);
                } else if (e.n_gape < p_.max_gape && p > 0 && (n_gaps < md || 1 < p_.max_del_occ)) {
                    push(p - 1, kLocated, i + 1, e.n_mm, e.n_hid, e.n_gapo, e.n_gape + 1, e.n_ins, e.n_del + 1, kStateD);
                }
            }
            if (p > 0) {
                // allow_M rules out RY mismatches only (spec §3.6): a counted transition is an
                // RY match and needs the budget alone.
                const int cls = text_class(text_.at(p - 1), s_[i]);
                if (cls == 0)
                    push(p - 1, kLocated, i, e.n_mm, e.n_hid, e.n_gapo, e.n_gape, e.n_ins, e.n_del, kStateM);
                else if (cls == 2 ? allow_counted : allow_diff && allow_m)
                    push(p - 1, kLocated, i, e.n_mm + 1, e.n_hid + (cls == 2), e.n_gapo, e.n_gape, e.n_ins, e.n_del,
                         kStateM);
            }
            continue;
        }

        uint64_t ok[2], ol[2];
        fm_->occ2(k - 1, l, ok, ol);
        if (rs.on) {
            expand_rows(e, rs, i, md, g, allow_diff, allow_m, gap_ok, n_gaps, ok, ol, st);
            release_rows(e);
            continue;
        }
        const uint64_t occ = l - k + 1;

        // Indels (bwtgap.c:215-243).
        if (gap_ok) {
            if (e.state == kStateM) {
                if (e.n_gapo < p_.max_gapo) {
                    push(k, l, i, e.n_mm, e.n_hid, e.n_gapo + 1, e.n_gape, e.n_ins + 1, e.n_del, kStateI);
                    for (int c = 0; c < 2; ++c) {
                        const uint64_t k1 = l2_[c] + ok[c] + 1, l1 = l2_[c] + ol[c];
                        if (k1 <= l1)
                            push(k1, l1, i + 1, e.n_mm, e.n_hid, e.n_gapo + 1, e.n_gape, e.n_ins, e.n_del + 1, kStateD);
                    }
                }
            } else if (e.state == kStateI) {
                if (e.n_gape < p_.max_gape)
                    push(k, l, i, e.n_mm, e.n_hid, e.n_gapo, e.n_gape + 1, e.n_ins + 1, e.n_del, kStateI);
            } else if (e.n_gape < p_.max_gape &&
                       (n_gaps < md || occ < static_cast<uint64_t>(p_.max_del_occ))) {
                for (int c = 0; c < 2; ++c) {
                    const uint64_t k1 = l2_[c] + ok[c] + 1, l1 = l2_[c] + ol[c];
                    if (k1 <= l1)
                        push(k1, l1, i + 1, e.n_mm, e.n_hid, e.n_gapo, e.n_gape + 1, e.n_ins, e.n_del + 1, kStateD);
                }
            }
        }

        // Match and mismatch (bwtgap.c:244-258); the match child is pushed last.
        const uint8_t x = ry_[i];
        const auto extend = [&](int c, int is_mm) {
            const uint64_t k1 = l2_[c] + ok[c] + 1, l1 = l2_[c] + ol[c];
            if (k1 <= l1) push(k1, l1, i, e.n_mm + is_mm, e.n_hid, e.n_gapo, e.n_gape, e.n_ins, e.n_del, kStateM);
        };
        if (allow_diff && allow_m) {
            if (x == kN) {
                extend(1, 1);
                extend(0, 1);
            } else {
                extend(1 - x, 1);
                extend(x, 0);
            }
        } else if (x != kN) {
            extend(x, 0);
        }
    }
    st.pushed = n_pushed_;
    st.row_arena_words = arena_.high_water();
    st.row_sets_live = arena_.live();
}

}  // namespace brewery

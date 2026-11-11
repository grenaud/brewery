#include "band_dp.hpp"

#include <algorithm>
#include <map>

namespace oracle {

const Label* BandDP::cell_begin(int q, int k, int s) const {
    const Row& r = rows_[static_cast<size_t>(q)];
    return r.lab.data() + r.off[static_cast<size_t>(k * 3 + s)];
}

const Label* BandDP::cell_end(int q, int k, int s) const {
    const Row& r = rows_[static_cast<size_t>(q)];
    return r.lab.data() + r.off[static_cast<size_t>(k * 3 + s + 1)];
}

bool BandDP::cell_has(int q, int k, int s, const Label& y) const {
    if (q < 0 || k < 0 || k >= W_) return false;
    for (const Label* it = cell_begin(q, k, s); it != cell_end(q, k, s); ++it)
        if (*it == y) return true;
    return false;
}

void BandDP::run(const ReadCtx& rc, const uint8_t* x, int32_t n, int32_t dlo, int32_t dhi) {
    rc_ = rc;
    x_ = x;
    n_ = n;
    dlo_ = dlo;
    W_ = dhi - dlo + 1;
    n_labels_ = n_cells_ = 0;
    const int L = rc.L, iskip = p_.indel_end_skip;
    if (rows_.size() < static_cast<size_t>(L + 1)) rows_.resize(static_cast<size_t>(L + 1));

    for (int q = 0; q <= L; ++q) {
        Row& row = rows_[static_cast<size_t>(q)];
        row.lab.clear();
        row.off.assign(static_cast<size_t>(W_ * 3 + 1), 0);
        for (int k = 0; k < W_; ++k) {
            const int32_t j = q + dlo + k;
            for (int s = 0; s < 3; ++s) {
                row.off[static_cast<size_t>(k * 3 + s)] = static_cast<uint32_t>(row.lab.size());
                if (j < 0 || j > n) continue;
                tmp_.clear();
                if (q == 0) {
                    // Virtual start: no column consumed yet. Gaps cannot come first (-i >= 2).
                    if (s == kOpM) {
                        Label st;
                        st.s0 = j;
                        tmp_.push_back(st);
                    }
                } else if (s == kOpM) {
                    if (j >= 1) {
                        const ColClass& cc = cols_(rc.seq[q - 1], x[j - 1]);
                        const bool pos = p_.positional();
                        const int cost = pos && cc.d ? p_.site_cost(q - 1, rc.seq[q - 1], L) : 0;
                        for (int ps = 0; ps < 3; ++ps)
                            for (const Label* it = cell_begin(q - 1, k, ps); it != cell_end(q - 1, k, ps); ++it) {
                                Label y = *it;
                                y.o = static_cast<uint8_t>(y.o + cc.o);
                                y.d = static_cast<uint16_t>(y.d + cc.d);
                                y.m = static_cast<uint16_t>(y.m + cc.m);
                                if (pos && cc.m) y.set_site(q - 1);
                                y.ds += cost;
                                if (rc.ry) y.v = static_cast<uint8_t>(y.v + cc.v);
                                if (budget_ok(y)) frontier_add(tmp_, y);
                            }
                    }
                } else if (s == kOpI) {
                    // Inserted read base r = q-1; predecessor (q-1, j) is on diagonal + 1.
                    if (k + 1 < W_) {
                        const int r = q - 1;
                        for (const Label* it = cell_begin(q - 1, k + 1, kOpM); it != cell_end(q - 1, k + 1, kOpM); ++it)
                            if (it->go < p_.max_gapo && end_skip_ok(r, it->go + it->ge, L, iskip)) {
                                Label y = *it;
                                ++y.go;
                                if (budget_ok(y)) frontier_add(tmp_, y);
                            }
                        for (const Label* it = cell_begin(q - 1, k + 1, kOpI); it != cell_end(q - 1, k + 1, kOpI); ++it)
                            if (it->ge < p_.max_gape && end_skip_ok(r, it->go + it->ge, L, iskip)) {
                                Label y = *it;
                                ++y.ge;
                                if (budget_ok(y)) frontier_add(tmp_, y);
                            }
                    }
                } else {
                    // Deleted reference base x[j-1], before read base r = q; predecessor (q, j-1).
                    if (k >= 1 && j >= 1) {
                        const int r = q;
                        for (const Label* it = cell_begin(q, k - 1, kOpM); it != cell_end(q, k - 1, kOpM); ++it)
                            if (it->go < p_.max_gapo && end_skip_ok(r, it->go + it->ge, L, iskip)) {
                                Label y = *it;
                                ++y.go;
                                if (budget_ok(y)) frontier_add(tmp_, y);
                            }
                        for (const Label* it = cell_begin(q, k - 1, kOpD); it != cell_end(q, k - 1, kOpD); ++it)
                            if (it->ge < p_.max_gape && end_skip_ok(r, it->go + it->ge, L, iskip)) {
                                Label y = *it;
                                ++y.ge;
                                if (budget_ok(y)) frontier_add(tmp_, y);
                            }
                    }
                }
                row.lab.insert(row.lab.end(), tmp_.begin(), tmp_.end());
                ++n_cells_;
            }
        }
        row.off[static_cast<size_t>(W_ * 3)] = static_cast<uint32_t>(row.lab.size());
        n_labels_ += row.lab.size();
    }
}

void BandDP::collect(int text, std::vector<Span>& out) const {
    const int L = rc_.L;
    for (int k = 0; k < W_; ++k) {
        const int32_t e = L + dlo_ + k;
        if (e < 0 || e > n_) continue;
        // Only M can end an alignment: a final I or D would violate the end-skip rule.
        std::map<int32_t, std::vector<Label>> by_start;
        for (const Label* it = cell_begin(L, k, kOpM); it != cell_end(L, k, kOpM); ++it)
            by_start[it->s0].push_back(*it);
        for (auto& [s0, labs] : by_start) {
            Span sp;
            sp.text = text;
            sp.s0 = s0;
            sp.e = e;
            sp.labels = std::move(labs);
            out.push_back(std::move(sp));
        }
    }
}

std::vector<uint8_t> BandDP::traceback(int32_t e, const Label& lab, bool reverse_strand) const {
    const int L = rc_.L, iskip = p_.indel_end_skip;
    int q = L, k = e - L - dlo_, s = kOpM;
    Label cur = lab;
    std::vector<uint8_t> ops;
    if (!cell_has(q, k, s, cur)) throw std::logic_error("oracle traceback: label not in end cell");
    // Candidate predecessor states, tried in op_rank order: the first feasible one gives the
    // lexicographically smallest continuation (feasibility is exact; see docs/ORACLE.md).
    int order[3] = {kOpM, kOpI, kOpD};
    std::sort(order, order + 3, [&](int a, int b) {
        return op_rank(static_cast<Op>(a), reverse_strand) < op_rank(static_cast<Op>(b), reverse_strand);
    });
    while (q > 0) {
        ops.push_back(static_cast<uint8_t>(s));
        const int32_t j = q + dlo_ + k;
        bool found = false;
        if (s == kOpM) {
            const ColClass& cc = cols_(rc_.seq[q - 1], x_[j - 1]);
            const uint8_t cv = rc_.ry ? cc.v : 0;
            const bool pos = p_.positional();
            const int cost = pos && cc.d ? p_.site_cost(q - 1, rc_.seq[q - 1], L) : 0;
            if (cur.o >= cc.o && cur.d >= cc.d && cur.m >= cc.m && cur.v >= cv && cur.ds >= cost) {
                Label y = cur;
                y.o = static_cast<uint8_t>(y.o - cc.o);
                y.d = static_cast<uint16_t>(y.d - cc.d);
                y.m = static_cast<uint16_t>(y.m - cc.m);
                y.v = static_cast<uint8_t>(y.v - cv);
                y.ds -= cost;
                if (pos && cc.m) y.clear_site(q - 1);
                for (int ps : order)
                    if (cell_has(q - 1, k, ps, y)) {
                        --q;
                        s = ps;
                        cur = y;
                        found = true;
                        break;
                    }
            }
        } else {
            // I: predecessor (q-1, k+1), inserted read base q-1. D: predecessor (q, k-1), r = q.
            const int pq = s == kOpI ? q - 1 : q, pk = s == kOpI ? k + 1 : k - 1, r = s == kOpI ? q - 1 : q;
            for (int ps : order) {
                if (ps != kOpM && ps != s) continue;
                Label y = cur;
                if (ps == kOpM) {
                    if (y.go == 0) continue;
                    --y.go;
                    if (y.go >= p_.max_gapo) continue;
                } else {
                    if (y.ge == 0) continue;
                    --y.ge;
                    if (y.ge >= p_.max_gape) continue;
                }
                if (!end_skip_ok(r, y.go + y.ge, L, iskip)) continue;
                if (cell_has(pq, pk, ps, y)) {
                    q = pq;
                    k = pk;
                    s = ps;
                    cur = y;
                    found = true;
                    break;
                }
            }
        }
        if (!found) throw std::logic_error("oracle traceback: no predecessor");
    }
    if (s != kOpM || cur.n_other() != 0 || cur.d != 0 || cur.m != 0 || cur.v != 0 || cur.ds != 0 || cur.s0 != dlo_ + k)
        throw std::logic_error("oracle traceback: did not reach the start");
    return ops;
}

}  // namespace oracle

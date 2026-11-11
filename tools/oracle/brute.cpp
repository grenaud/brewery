#include "brute.hpp"

#include <map>
#include <tuple>

namespace oracle {
namespace {

struct Alt {
    Label lab;
    std::vector<uint8_t> rops;  // reversed op string
};

class Enumerator {
public:
    Enumerator(const ReadCtx& rc, const Params& p, const ColTable& cols) : rc_(rc), p_(p), cols_(cols) {}

    void run_text(int text, const Text& t) {
        text_ = text;
        x_ = t.seq.data();
        n_ = static_cast<int32_t>(t.seq.size());
        reverse_ = t.reverse;
        for (int32_t s0 = 0; s0 < n_; ++s0) {
            Label st;
            st.s0 = s0;
            ops_.clear();
            dfs(0, s0, kOpM, st);
        }
    }

    std::map<std::tuple<int, int32_t, int32_t>, std::vector<Alt>> found;

private:
    void dfs(int q, int32_t j, int state, const Label& lab) {
        const int L = rc_.L, iskip = p_.indel_end_skip;
        if (q == L) {
            if (state == kOpM) record(j, lab);
            return;
        }
        const int t = lab.go + lab.ge;
        if (j < n_) {  // match/mismatch column
            const ColClass& cc = cols_(rc_.seq[q], x_[j]);
            Label y = lab;
            y.o = static_cast<uint8_t>(y.o + cc.o);
            y.d = static_cast<uint16_t>(y.d + cc.d);
            y.m = static_cast<uint16_t>(y.m + cc.m);
            if (p_.positional()) {
                if (cc.m) y.set_site(q);
                if (cc.d) y.ds += p_.site_cost(q, rc_.seq[q], L);
            }
            if (rc_.ry) y.v = static_cast<uint8_t>(y.v + cc.v);
            if (budget_ok(y)) {
                ops_.push_back(kOpM);
                dfs(q + 1, j + 1, kOpM, y);
                ops_.pop_back();
            }
        }
        if (end_skip_ok(q, t, L, iskip)) {
            // Insertion of read base q: opens from M (the virtual start counts as M but is
            // excluded by the end-skip rule), extends from I.
            const bool open = state == kOpM && q > 0 && lab.go < p_.max_gapo;
            const bool ext = state == kOpI && lab.ge < p_.max_gape;
            if (open || ext) {
                Label y = lab;
                if (open) ++y.go; else ++y.ge;
                if (budget_ok(y)) {
                    ops_.push_back(kOpI);
                    dfs(q + 1, j, kOpI, y);
                    ops_.pop_back();
                }
            }
            // Deletion of x[j] before read base q.
            const bool dopen = state == kOpM && q > 0 && lab.go < p_.max_gapo;
            const bool dext = state == kOpD && lab.ge < p_.max_gape;
            if (j < n_ && (dopen || dext)) {
                Label y = lab;
                if (dopen) ++y.go; else ++y.ge;
                if (budget_ok(y)) {
                    ops_.push_back(kOpD);
                    dfs(q, j + 1, kOpD, y);
                    ops_.pop_back();
                }
            }
        }
    }

    bool budget_ok(const Label& y) const { return y.n_other() <= rc_.D && (!rc_.ry || y.n_ry() <= rc_.K); }

    void record(int32_t e, const Label& lab) {
        std::vector<uint8_t> rops(ops_.rbegin(), ops_.rend());
        auto& alts = found[{text_, lab.s0, e}];
        for (Alt& a : alts)
            if (a.lab == lab) {
                if (compare_ops(rops, a.rops, reverse_) < 0) a.rops = std::move(rops);
                return;
            }
        alts.push_back({lab, std::move(rops)});
    }

    const ReadCtx& rc_;
    const Params& p_;
    const ColTable& cols_;
    int text_ = 0;
    const uint8_t* x_ = nullptr;
    int32_t n_ = 0;
    bool reverse_ = false;
    std::vector<uint8_t> ops_;
};

}  // namespace

BruteResult brute_force(const ReadCtx& rc, const Params& p, const ColTable& cols, const std::vector<Text>& texts) {
    Enumerator en(rc, p, cols);
    for (size_t t = 0; t < texts.size(); ++t) en.run_text(static_cast<int>(t), texts[t]);
    BruteResult res;
    for (auto& [key, alts] : en.found) {
        // Pareto frontier of the distinct labels of this span (same rule as the DP).
        std::vector<Label> front;
        for (const Alt& a : alts) frontier_add(front, a.lab);
        Span sp;
        sp.text = std::get<0>(key);
        sp.s0 = std::get<1>(key);
        sp.e = std::get<2>(key);
        std::vector<std::vector<uint8_t>> ops;
        for (const Label& l : front) {
            sp.labels.push_back(l);
            for (const Alt& a : alts)
                if (a.lab == l) ops.push_back(a.rops);
        }
        res.spans.push_back(std::move(sp));
        res.ops.push_back(std::move(ops));
    }
    return res;
}

}  // namespace oracle

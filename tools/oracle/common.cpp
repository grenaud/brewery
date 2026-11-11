#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>

namespace oracle {

void fail(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    char buf[2048];
    std::vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    throw Error(buf);
}

uint8_t nt4(char c) {
    switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return kN;
    }
}

int bwa_cal_maxdiff(int len, double err, double thres) {
    const double elambda = std::exp(-len * err);
    double sum = elambda, y = 1.0;
    int32_t x = 1;
    for (int k = 1; k < 1000; ++k) {
        y *= len * err;
        // bwa keeps k! in a C int, which wraps for k >= 13 (never reached for -n >= 1e-6 and
        // read lengths <= 250); the wrap is reproduced without signed overflow.
        x = static_cast<int32_t>(static_cast<uint32_t>(x) * static_cast<uint32_t>(k));
        sum += elambda * y / x;
        if (1.0 - sum < thres) return k;
    }
    return 2;
}

int bwa_approx_mapq(int c1, int c2, int n_mm, int max_diff) {
    if (c1 == 0) return 23;
    if (c1 > 1) return 0;
    if (n_mm == max_diff) return 25;
    if (c2 == 0) return 37;
    const int n = std::min(c2, 255);
    const int log_n = static_cast<int>(4.343 * std::log(n) + 0.5);
    return log_n > 23 ? 0 : 23 - log_n;
}

void Params::finalize() {
    if (max_gapo < 0 || max_gape < 0) fail("-o and the gap extension limit must be >= 0");
    if (indel_end_skip < 2)
        fail("-i %d: the oracle requires -i >= 2 (no gap can then touch a read end)", indel_end_skip);
    if (s_mm <= 0 || s_gapo <= 0 || s_gape <= 0) fail("-M, -O and -E must be > 0");
    if (!(damage >= 0.0 && damage <= 1.0)) fail("--damage must be in [0,1]");
    if (!(damage_decay >= 0.0 && damage_decay <= 1.0)) fail("--damage-decay must be in [0,1]");
    if (!(damage_floor >= 0.0 && damage_floor < 1.0)) fail("--damage-floor must be in [0,1)");
    if (read_type < 0 || read_type > 2) fail("--read-type must be both, mate1 or mate2");
    S_mm = 10 * s_mm;
    S_gapo = 10 * s_gapo;
    S_gape = 10 * s_gape;
    if (bwa_compat) {
        S_dmg = S_mm;
    } else {
        const double phred = damage > 0.0 ? -10.0 * std::log10(damage) : 1e9;
        S_dmg = static_cast<int>(std::min<double>(std::max(0.0, std::round(phred)), S_mm));
    }
    if (non_stop) max_top2 = 0x7fffffff;
    if (dmg_fnr < 0) dmg_fnr = fnr > 0 ? static_cast<double>(fnr) : 0.04;

    // Rule (b) bound for every m up to the longest supported read: upper-tail sums of the
    // binomial pmf in log space (no 1-cdf cancellation), from the top down until the tail
    // reaches the threshold.
    dmax_table_.assign(kMaxReadLen + 1, 0);
    std::vector<double> log_fact(kMaxReadLen + 1);
    for (int i = 0; i <= kMaxReadLen; ++i) log_fact[i] = std::lgamma(i + 1.0);
    const double lp = damage > 0.0 ? std::log(damage) : 0.0, lq = damage < 1.0 ? std::log1p(-damage) : 0.0;
    for (int m = 0; m <= kMaxReadLen; ++m) {
        int x = 0;
        if (damage >= 1.0) {
            x = m;
        } else if (damage > 0.0 && m > 0) {
            // tail(x) = sum_{k > x} pmf[k]; smallest x with tail(x) < dmg_fnr.
            double tail = 0.0;
            x = m;
            for (int k = m; k >= 1; --k) {
                tail += std::exp(log_fact[m] - log_fact[k] - log_fact[m - k] + k * lp + (m - k) * lq);
                if (tail < dmg_fnr) x = k - 1;
                else break;
            }
        }
        dmax_table_[m] = x;
    }
}

int Params::max_diff_for(int len) const {
    return fnr > 0 ? bwa_cal_maxdiff(len, 0.02, static_cast<double>(fnr)) : max_diff;
}

int Params::ry_max_diff_for(int len, int D) const {
    if (ry_max_diff >= 0) return std::min(ry_max_diff, D);
    if (ry_err < 0 && bwa_compat) return D;
    const double err = ry_err < 0 ? kDefaultRyErr : ry_err;
    const double thres = fnr > 0 ? static_cast<double>(fnr) : static_cast<double>(0.04f);
    return std::min(bwa_cal_maxdiff(len, err, thres), D);
}

int Params::max_gap_len(int D) const {
    // GAPE mode: every gap base is one difference, and there are at most max_gapo opens and
    // max_gape extensions in total.
    return max_gapo == 0 ? 0 : std::min(D, max_gapo + max_gape);
}

int Params::d_max(int m) const { return dmax_table_.at(static_cast<size_t>(m)); }

double Params::site_rate(int i, uint8_t b, int L) const {
    // Distance to the end where this substitution type is raised; -1: not raised (floor).
    const bool ct = (b & 1) != 0;  // read C/T: a C->T site; read A/G: a G->A site
    int x = -1;
    if (read_type == 0) {
        if (ss_library) x = ct ? std::min(i, L - 1 - i) : -1;
        else x = ct ? i : L - 1 - i;
    } else if (ss_library && read_type == 2) {
        x = ct ? -1 : i;
    } else {
        x = ct ? i : -1;
    }
    if (x < 0) return damage_floor;
    return damage_floor + (damage - damage_floor) * std::pow(1.0 - damage_decay, static_cast<double>(x));
}

int Params::site_cost(int i, uint8_t b, int L) const {
    const double r = site_rate(i, b, L);
    if (!(r > 0.0)) return S_mm;
    return static_cast<int>(std::min<double>(std::max(0.0, std::round(-10.0 * std::log10(r))), S_mm));
}

double Params::site_tail(const uint64_t* sites, const uint8_t* seq, int L, int d) const {
    if (d <= 0) return 1.0;
    // T[t] = P(X >= t), t = 1..d; T[0] = 1. Recurrence T[t] = T[t] (1 - p) + T[t-1] p, t descending.
    std::vector<double> T(static_cast<size_t>(d) + 1, 0.0);
    T[0] = 1.0;
    for (int i = 0; i < L; ++i) {
        if (!((sites[i >> 6] >> (i & 63)) & 1)) continue;
        const double p = site_rate(i, seq[i], L);
        const double q = 1.0 - p;
        for (int t = d; t >= 1; --t) T[static_cast<size_t>(t)] = T[static_cast<size_t>(t)] * q + T[static_cast<size_t>(t) - 1] * p;
    }
    return T[static_cast<size_t>(d)];
}

std::string Params::describe() const {
    char buf[512];
    std::snprintf(buf, sizeof buf,
                  "mode=%s fnr=%.9g max_diff=%d max_gapo=%d max_gape=%d iskip=%d s_mm=%d s_gapo=%d "
                  "s_gape=%d s_dmg=%d damage=%g dmg_fnr=%.9g max_top2=%d non_stop=%d ry_err=%.9g ry_max_diff=%d",
                  bwa_compat ? "compat" : "damage", static_cast<double>(fnr), max_diff, max_gapo, max_gape,
                  indel_end_skip, S_mm, S_gapo, S_gape, S_dmg, damage, dmg_fnr, max_top2, non_stop ? 1 : 0,
                  ry_err < 0 && !bwa_compat ? kDefaultRyErr : ry_err, ry_max_diff);
    std::string out = buf;
    if (positional()) {
        std::snprintf(buf, sizeof buf, " damage_decay=%.9g damage_floor=%.9g ss_library=%d read_type=%d", damage_decay,
                      damage_floor, ss_library ? 1 : 0, read_type);
        out += buf;
    }
    return out;
}

ColTable::ColTable(bool compat) {
    for (int b = 0; b < 5; ++b)
        for (int c = 0; c < 4; ++c) {
            ColClass& k = t[b][c];
            k = {0, 0, 0, 0};
            const bool cg = c == 1 || c == 2;
            if (b == kN) {
                k.o = 1;
            } else if (b == c) {
                k.m = cg ? 1 : 0;
            } else if ((b ^ c) == 2 && cg) {  // ref C read T, ref G read A
                k.d = 1;
                k.m = 1;
            } else {
                k.o = 1;
            }
            if (compat) k = {static_cast<uint8_t>(k.o + k.d), 0, 0, 0};
            k.v = b == kN || ((b ^ c) & 1) ? 1 : 0;
        }
}

int compare_ops(const std::vector<uint8_t>& a, const std::vector<uint8_t>& b, bool reverse_strand) {
    const size_t n = std::min(a.size(), b.size());
    for (size_t i = 0; i < n; ++i) {
        const int ra = op_rank(static_cast<Op>(a[i]), reverse_strand);
        const int rb = op_rank(static_cast<Op>(b[i]), reverse_strand);
        if (ra != rb) return ra - rb;
    }
    return a.size() < b.size() ? -1 : a.size() > b.size() ? 1 : 0;
}

}  // namespace oracle

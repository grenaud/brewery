#include "align/pairing.hpp"

#include "align/refine.hpp"

#include <htslib/sam.h>
#include <ksw.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>

namespace brewery {

namespace {

constexpr double kOutlierBound = 2.0;   // OUTLIER_BOUND (bwape.c:78)
constexpr uint64_t kMaxIsize = 100000;  // inserts at or above this are ignored by infer_isize
constexpr int kMinGoodPairs = 20;
constexpr int kMinIsizeMapq = 20;
constexpr int kSwMinMatchLen = 20;      // SW_MIN_MATCH_LEN (bwape.c:400)
constexpr int kSwBandwidth = 50;        // ksw_global band of bwa_sw_core
constexpr int kSwGapOpen = 5, kSwGapExt = 1;
constexpr uint64_t kNone = std::numeric_limits<uint64_t>::max();

/// g_log_n of bwase.c: (int)(4.343 * ln(i) + 0.5), with g_log_n[0] = 0.
int g_log_n(int i) {
    static const std::array<int, 256> table = [] {
        std::array<int, 256> t{};
        for (int k = 1; k < 256; ++k) t[static_cast<size_t>(k)] = static_cast<int>(4.343 * std::log(k) + 0.5);
        return t;
    }();
    return table[static_cast<size_t>(std::min(std::max(i, 0), 255))];
}

/// hash_64 of bwa's utils.h (Thomas Wang's 64-bit mix).
uint64_t hash_64(uint64_t key) {
    key += ~(key << 32);
    key ^= (key >> 22);
    key += ~(key << 13);
    key ^= (key >> 8);
    key += (key << 3);
    key ^= (key >> 15);
    key += ~(key << 27);
    key ^= (key >> 31);
    return key;
}

/// The smallest y in 1.0, 1.01, ... (< 10) at which the normal tail drops below the prior of a
/// chimeric pair at that insert size (infer_isize's high_bayesian loop).
double bayesian_sigma(double ap_prior, int64_t l_pac, double avg, double sd) {
    double y = 1.0;
    for (; y < 10.0; y += 0.01)
        if (.5 * std::erfc(y / M_SQRT2) < ap_prior / static_cast<double>(l_pac) * (y * sd + avg)) break;
    return y;
}

/// One occurrence in pairing()'s position-sorted list: x = position, y = hit << 2 | strand << 1 | end.
struct Occ {
    uint64_t x = kNone, y = kNone;
};

bool occ_less(const Occ& a, const Occ& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); }

}  // namespace

// ---------------------------------------------------------------------------------------
// The molecule-length model (outside --bwa-compat; DESIGN §7.1)
// ---------------------------------------------------------------------------------------

void MoleculeLengthPool::add(int64_t len, bool merged) {
    if (len < 1 || len >= static_cast<int64_t>(kMaxIsize)) return;
    ++counts[static_cast<int32_t>(len)];
    ++n;
    if (merged) {
        ++n_merged;
        ++merged_counts[static_cast<int32_t>(len)];
    } else {
        ++n_pairs;
    }
}

namespace {

constexpr int64_t kMinTailSamples = 80;    // K is at least this
constexpr int64_t kMinEmpiricalTail = 20;  // k_e is at least this
constexpr double kMinRate = 1e-4, kMaxRate = 2.0;
constexpr int64_t kBoundTailScales = 10;   // bound() <= T + 10 x_e

}  // namespace

MoleculeLengthModel::MoleculeLengthModel(const MoleculeLengthPool& pool, double ap_prior, int64_t l_pac,
                                         double quantile)
    : n_(pool.n), n_merged_(pool.n_merged), n_pairs_(pool.n_pairs) {
    // M: the m-th longest merged read (DESIGN §7.1).
    if (pool.n_merged > 0) {
        const auto m = std::max<uint64_t>(
            kMergeLimitRank, static_cast<uint64_t>(std::ceil(kMergeLimitFraction * static_cast<double>(pool.n_merged))));
        uint64_t seen = 0;
        for (auto it = pool.merged_counts.rbegin(); it != pool.merged_counts.rend(); ++it) {
            merge_limit_ = it->first;
            seen += it->second;
            if (seen >= m) break;  // fewer than m merged reads: the shortest of them
        }
    }
    if (pool.n < static_cast<uint64_t>(kMinSamples)) return;
    const auto n = static_cast<int64_t>(pool.n);
    const int64_t big_k = std::min(n, std::max(kMinTailSamples, static_cast<int64_t>(std::ceil(std::sqrt(static_cast<double>(n))))));
    const int64_t k_e = std::min(n, std::max(kMinEmpiricalTail, big_k / 4));
    // From the longest sample down: x_K and x_e, the longest lengths with at least K and k_e
    // samples at or above them, and the counts at or above them.
    int64_t x_big = -1, x_e = -1, at_big = 0, at_e = 0, above = 0, next_above_e = -1;
    int64_t prev_len = -1;
    for (auto it = pool.counts.rbegin(); it != pool.counts.rend(); ++it) {
        above += static_cast<int64_t>(it->second);
        if (x_e < 0 && above >= k_e) {
            x_e = it->first;
            at_e = above;
            next_above_e = prev_len;
        }
        if (x_big < 0 && above >= big_k) {
            x_big = it->first;
            at_big = above;
            break;
        }
        prev_len = it->first;
    }
    double rate = kMaxRate;
    if (x_e > x_big) {
        rate = std::log(static_cast<double>(at_big) / static_cast<double>(at_e)) / static_cast<double>(x_e - x_big);
    } else if (next_above_e > x_e) {  // ties at x_e: from x_e to the next longer length
        int64_t beyond = 0;
        for (auto it = pool.counts.upper_bound(static_cast<int32_t>(x_e)); it != pool.counts.end(); ++it)
            beyond += static_cast<int64_t>(it->second);
        rate = std::log(static_cast<double>(at_e) / static_cast<double>(std::max<int64_t>(beyond, 1))) /
               static_cast<double>(next_above_e - x_e);
    }
    // No heavier than an exponential distribution of mean x_e: a pure exponential reaches x_e at
    // the k_e / n quantile with rate ln(n / k_e) / x_e >= ln(4) / x_e, so this floor binds only on
    // ties or a flat stretch, where the two order statistics say little about the tail.
    lambda_ = std::clamp(std::max(rate, 1.0 / static_cast<double>(std::max<int64_t>(x_e, 1))), kMinRate, kMaxRate);
    x_e_ = x_e;
    // ln S(l) for l in [0, x_e]: S(l) = (samples >= l) / n.
    log_surv_.assign(static_cast<size_t>(x_e + 1), 0.0);
    int64_t below = 0;  // samples < l
    auto it = pool.counts.begin();
    for (int64_t l = 0; l <= x_e; ++l) {
        while (it != pool.counts.end() && it->first < l) {
            below += static_cast<int64_t>(it->second);
            ++it;
        }
        log_surv_[static_cast<size_t>(l)] = std::log(static_cast<double>(n - below) / static_cast<double>(n));
    }
    // Percentiles for the log: the smallest l with at least q% of the samples at or below it.
    const int qs[4] = {25, 50, 75, 99};
    int64_t cum = 0;
    int qi = 0;
    for (const auto& [len, c] : pool.counts) {
        cum += static_cast<int64_t>(c);
        while (qi < 4 && cum * 100 >= static_cast<int64_t>(qs[qi]) * n) pct_[qi++] = len;
    }
    if (quantile > 0.0 && quantile < 1.0) log_quantile_tail_ = std::log1p(-quantile);
    log_prior_ = std::log(ap_prior / static_cast<double>(std::max<int64_t>(l_pac, 1)));
    ok_ = true;
}

double MoleculeLengthModel::log_survival(int64_t l) const {
    if (l <= 0) return 0.0;
    if (l <= x_e_) return log_surv_[static_cast<size_t>(l)];
    return log_surv_[static_cast<size_t>(x_e_)] - lambda_ * static_cast<double>(l - x_e_);
}

int64_t MoleculeLengthModel::threshold(int full_len0, int full_len1) const {
    const int64_t own = std::max(full_len0, full_len1);
    if (merge_limit_ <= 0) return own;
    return std::max<int64_t>(own, std::min<int64_t>(int64_t{merge_limit_} + 1, int64_t{full_len0} + full_len1));
}

int64_t MoleculeLengthModel::bound(int64_t t) const {
    const double at_t = log_survival(t);
    const auto beyond = [&](int64_t l) {
        const double limit = log_quantile_tail_ < 0.0 ? log_quantile_tail_ : log_prior_ + std::log(static_cast<double>(l));
        return log_survival(l) - at_t < limit;
    };
    // At most T + 10 x_e: sampe's high_bayesian stops at avg + 10 sd, and 10 x_e is ten means of the
    // heaviest tail the rate floor allows.
    int64_t lo = std::max<int64_t>(t, 1);
    const int64_t hi_cap = std::max<int64_t>(t, 0) + kBoundTailScales * std::max<int64_t>(x_e_, 1);
    int64_t hi = std::min(static_cast<int64_t>(kMaxIsize), hi_cap);
    if (lo >= hi || !beyond(hi)) return hi;
    while (lo < hi) {  // the conditional tail decreases and the limit does not: one change point
        const int64_t mid = lo + (hi - lo) / 2;
        if (beyond(mid)) hi = mid;
        else lo = mid + 1;
    }
    return lo;
}

int MoleculeLengthModel::penalty(int64_t l, int64_t t) const {
    l = std::max(l, t);
    const double at_t = log_survival(t);
    const double upper = std::exp(log_survival(l) - at_t);           // P(L >= l | L >= t)
    double lower = -std::expm1(log_survival(l + 1) - at_t);          // P(L <= l | L >= t)
    // In the empirical part this is 0 up to the first sample at or above t: count half a sample.
    if (t <= x_e_) lower = std::max(lower, 0.5 / (static_cast<double>(n_) * std::exp(at_t)));
    const double p = std::max(std::min(upper, lower), 1e-300);
    return static_cast<int>(-4.343 * std::log(p) + .499);
}

int64_t MoleculeLengthModel::percentile(int q) const {
    switch (q) {
        case 25: return pct_[0];
        case 50: return pct_[1];
        case 75: return pct_[2];
        default: return pct_[3];
    }
}

InsertSizeEstimate infer_insert_size(const std::vector<PairSample>& pairs, double ap_prior, int64_t l_pac) {
    InsertSizeEstimate est;
    InsertSizeModel& ii = est.model;
    std::vector<uint64_t> isizes;
    isizes.reserve(pairs.size());
    int max_len = 1;
    for (const PairSample& p : pairs) {
        if (p.mapq[0] >= kMinIsizeMapq && p.mapq[1] >= kMinIsizeMapq) {
            // strand is ignored: the later start plus its length
            const uint64_t x = p.pos[0] < p.pos[1] ? p.pos[1] + static_cast<uint64_t>(p.len[1]) - p.pos[0]
                                                   : p.pos[0] + static_cast<uint64_t>(p.len[0]) - p.pos[1];
            if (x < kMaxIsize) isizes.push_back(x);
        }
        max_len = std::max({max_len, p.len[0], p.len[1]});
    }
    const int tot = static_cast<int>(isizes.size());
    est.n_good = tot;
    if (tot < kMinGoodPairs) {
        est.failure = "too few good pairs";
        return est;
    }
    std::sort(isizes.begin(), isizes.end());
    const auto quantile = [&](double q) { return static_cast<int>(isizes[static_cast<size_t>(static_cast<int>(tot * q + 0.5))]); };
    est.p25 = quantile(0.25);
    est.p50 = quantile(0.50);
    est.p75 = quantile(0.75);
    const int iqr = est.p75 - est.p25;
    const int low = static_cast<int>(est.p25 - kOutlierBound * iqr + .499);
    ii.low = low > max_len ? low : max_len;
    ii.high = static_cast<int>(est.p75 + kOutlierBound * iqr + .499);
    if (ii.low > ii.high) {  // bwa keeps low/high here, so nothing pairs without an earlier estimate
        est.failure = "upper bound is smaller than read length";
        return est;
    }
    uint64_t sum = 0;
    int n = 0;
    for (const uint64_t x : isizes)
        if (static_cast<int64_t>(x) >= ii.low && static_cast<int64_t>(x) <= ii.high) {
            ++n;
            sum += x;
        }
    est.n_used = n;
    const auto weird = [&] {  // bwa gets a NaN std here and resets the model
        ii.low = ii.high = ii.high_bayesian = 0;
        ii.avg = ii.std = -1.0;
        est.failure = "weird pairing";
        return est;
    };
    if (n == 0) return weird();
    ii.avg = static_cast<double>(sum) / n;
    // bwa accumulates the squared deviations onto its initial std of -1.0 (bwape.c:85, :117);
    // kept for identical estimates.
    double sq = -1.0, skewness = 0.0, kurtosis = 0.0;
    for (const uint64_t x : isizes)
        if (static_cast<int64_t>(x) >= ii.low && static_cast<int64_t>(x) <= ii.high) {
            const double d = static_cast<double>(x) - ii.avg, t = d * d;
            sq += t;
            skewness += t * d;
            kurtosis += t * t;
        }
    kurtosis = kurtosis / n / (sq / n * sq / n) - 3;
    ii.std = std::sqrt(sq / n);
    skewness = skewness / n / (ii.std * ii.std * ii.std);
    est.skewness = skewness;
    est.kurtosis = kurtosis;
    double y = bayesian_sigma(ap_prior, l_pac, ii.avg, ii.std);
    ii.high_bayesian = static_cast<int64_t>(static_cast<uint64_t>(y * ii.std + ii.avg + .499));
    int n_ap = 0;
    for (const uint64_t x : isizes) n_ap += static_cast<int64_t>(x) > ii.high_bayesian;
    ii.ap_prior = std::max(.01 * (n_ap + .01) / tot, ap_prior);
    if (std::isnan(ii.std) || est.p75 > static_cast<int>(kMaxIsize)) return weird();
    y = bayesian_sigma(ap_prior, l_pac, ii.avg, ii.std);
    ii.high_bayesian = static_cast<int64_t>(static_cast<uint64_t>(y * ii.std + ii.avg + .499));
    est.sigma = y;
    est.ok = true;
    return est;
}

int pair_ends(PairEnd p[2], const std::vector<MateHit>& hits0, const std::vector<MateHit>& hits1,
              const InsertSizeModel& ii, const PairParams& prm) {
    const std::vector<MateHit>* hits[2] = {&hits0, &hits1};
    thread_local std::vector<Occ> arr;
    arr.clear();
    for (uint64_t j = 0; j < 2; ++j)
        for (uint64_t k = 0; k < hits[j]->size(); ++k) {
            const MateHit& h = (*hits[j])[k];
            arr.push_back({h.fpos, k << 2 | static_cast<uint64_t>(h.reverse) << 1 | j});
        }
    std::sort(arr.begin(), arr.end(), occ_less);

    const uint64_t max_len = static_cast<uint64_t>(std::max(p[0].full_len, p[1].full_len));
    // The molecule-length model: this pair's threshold and bound (DESIGN §7.1).
    const MoleculeLengthModel* ml = ii.lengths.get();
    const int64_t t = ml ? ml->threshold(p[0].full_len, p[1].full_len) : 0;
    const int64_t bound = ml ? ml->bound(t) : 0;
    const auto hit_of = [&](const Occ& o) -> const MateHit& { return (*hits[o.y & 1])[o.y >> 2]; };
    uint64_t o_score = kNone, subo_score = kNone;
    int o_n = 0, subo_n = 0;
    Occ o_pos[2];
    // u: a forward occurrence of one end, v: a later reverse occurrence of the other (v >= u)
    const auto consider = [&](const Occ& u, const Occ& v) {
        if (u.x == kNone || v.x <= u.x) return;
        const uint64_t l = v.x + static_cast<uint64_t>(p[v.y & 1].len) - u.x;
        if (l < max_len) return;
        if (ml) {
            if (static_cast<int64_t>(l) > bound) return;
        } else if (!((ii.high && static_cast<int64_t>(l) <= ii.high_bayesian) ||
                     (ii.high == 0 && static_cast<int64_t>(l) <= prm.max_insert))) {
            return;
        }
        const MateHit &hu = hit_of(u), &hv = hit_of(v);
        if (hu.tid != hv.tid) return;
        uint64_t s = static_cast<uint64_t>(hv.score) + static_cast<uint64_t>(hu.score);
        if (ml)
            s += static_cast<uint64_t>(ml->penalty(static_cast<int64_t>(l), t));
        else if (ii.high)
            s += static_cast<uint64_t>(static_cast<int>(
                -4.343 * std::log(.5 * std::erfc(M_SQRT1_2 * std::fabs(static_cast<double>(l) - ii.avg) / ii.std)) + .499));
        s = s << 32 | static_cast<uint32_t>(hash_64(u.x << 32 | v.x));
        if (s >> 32 == o_score >> 32)
            ++o_n;
        else if (s >> 32 < o_score >> 32) {
            subo_n += o_n;
            o_n = 1;
        } else {
            ++subo_n;
        }
        if (s < o_score) {
            subo_score = o_score;
            o_score = s;
            o_pos[u.y & 1] = u;
            o_pos[v.y & 1] = v;
        } else if (s < subo_score) {
            subo_score = s;
        }
    };
    Occ last_pos[2][2];  // the last two forward occurrences of each end
    for (const Occ& x : arr) {
        if (x.y >> 1 & 1) {
            const uint64_t other = 1 - (x.y & 1);
            consider(last_pos[other][1], x);
            consider(last_pos[other][0], x);
        } else {
            last_pos[x.y & 1][0] = last_pos[x.y & 1][1];
            last_pos[x.y & 1][1] = x;
        }
    }
    if (o_score == kNone) return -1;

    int mapq_p = 0;  // the highest MAPQ an end can keep when it is moved
    if (o_n == 1) {
        if (subo_score == kNone)
            mapq_p = 29;
        else if (static_cast<int64_t>((subo_score >> 32) - (o_score >> 32)) > prm.s_mm)
            mapq_p = 23;
        else
            mapq_p = std::max<int64_t>(0, static_cast<int64_t>((subo_score >> 32) - (o_score >> 32)) / 2 - g_log_n(subo_n));
    }
    const auto in_pair = [&](int j) {
        return p[j].fpos == o_pos[j].x && p[j].reverse == static_cast<bool>(o_pos[j].y >> 1 & 1);
    };
    if (in_pair(0) && in_pair(1)) {
        if (p[0].mapq > 0 && p[1].mapq > 0) {
            p[0].mapq = p[1].mapq = std::min(60, p[0].mapq + p[1].mapq);
        } else {  // in this order: end 1 sees end 0's new MAPQ
            if (p[0].mapq == 0) p[0].mapq = std::min(mapq_p + 7, p[1].mapq);
            if (p[1].mapq == 0) p[1].mapq = std::min(mapq_p + 7, p[0].mapq);
        }
    } else if (in_pair(0)) {
        p[1].seq = 0;
        p[1].mapq = std::min(p[0].mapq, mapq_p);
    } else if (in_pair(1)) {
        p[0].seq = 0;
        p[0].mapq = std::min(p[1].mapq, mapq_p);
    } else {
        p[0].seq = p[1].seq = 0;
        p[0].mapq = p[1].mapq = std::max(0, mapq_p - 20);
    }
    int moved = 0;
    for (int j = 0; j < 2; ++j) {
        p[j].proper = true;
        if (in_pair(j)) continue;
        const MateHit& h = hit_of(o_pos[j]);
        p[j].hit = static_cast<int>(o_pos[j].y >> 2);
        p[j].fpos = h.fpos;
        p[j].tid = h.tid;
        p[j].reverse = h.reverse;
        p[j].n_mm = h.n_mm;
        p[j].n_gapo = h.n_gapo;
        p[j].n_gape = h.n_gape;
        moved += p[j].mapq > 0;
    }
    return moved;
}

std::vector<int8_t> rescue_score_matrix(int damage_penalty) {
    std::vector<int8_t> mat(25);
    for (int t = 0; t < 5; ++t)
        for (int q = 0; q < 5; ++q) mat[static_cast<size_t>(t * 5 + q)] = static_cast<int8_t>(t == 4 || q == 4 ? -1 : t == q ? 1 : -3);
    if (damage_penalty >= 0) {
        mat[1 * 5 + 3] = static_cast<int8_t>(-damage_penalty);  // reference C, read T
        mat[2 * 5 + 0] = static_cast<int8_t>(-damage_penalty);  // reference G, read A
    }
    return mat;
}

bool sw_align_mate(const uint8_t* seq, int len, const uint8_t* ref, int ref_len, const std::vector<int8_t>& mat,
                   SwAln& out) {
    int n_ambig = 0;
    for (int k = 0; k < len; ++k) n_ambig += seq[k] >= 4;
    if (len <= 0 || static_cast<float>(n_ambig) / static_cast<float>(len) >= 0.25f || len - n_ambig < kSwMinMatchLen)
        return false;
    if (ref_len <= 0) return false;

    const int xtra = KSW_XSUBO | KSW_XSTART | (len < 250 ? KSW_XBYTE : 0);
    // ksw_align only reads the sequences; its signature predates const.
    const kswr_t r = ksw_align(len, const_cast<uint8_t*>(seq), ref_len, const_cast<uint8_t*>(ref), 5, mat.data(),
                               kSwGapOpen, kSwGapExt, xtra, nullptr);
    if (r.score < kSwMinMatchLen || r.score2 == r.score) return false;  // poor hit or tandem hits
    if (r.qb < 0 || r.tb < 0) return false;
    std::vector<uint32_t> cigar;
    const int gscore = ksw_global(r.qe - r.qb + 1, seq + r.qb, r.te - r.tb + 1, ref + r.tb, 5, mat.data(), kSwGapOpen,
                                  kSwGapExt, kSwGapOpen, kSwGapExt, kSwBandwidth, &cigar);
    if (gscore != r.score) return false;  // the global re-alignment disagrees

    int ref_aligned = 0, read_aligned = 0;
    for (const uint32_t c : cigar) {
        const int n = static_cast<int>(bam_cigar_oplen(c));
        const uint32_t op = bam_cigar_op(c);
        if (op == BAM_CMATCH) ref_aligned += n, read_aligned += n;
        else if (op == BAM_CDEL) ref_aligned += n;
        else read_aligned += n;
    }
    if (ref_aligned < kSwMinMatchLen || read_aligned < kSwMinMatchLen) return false;

    SwAln a;
    a.fpos = static_cast<uint64_t>(r.tb);
    int x = r.tb, y = r.qb;
    for (const uint32_t c : cigar) {
        const int n = static_cast<int>(bam_cigar_oplen(c));
        switch (bam_cigar_op(c)) {
            case BAM_CMATCH:
                for (int l = 0; l < n; ++l) {
                    const uint8_t rb = ref[x + l], qb = seq[y + l];
                    if (rb < 4 && qb < 4 && rb != qb) {
                        ++a.n_mm;
                        a.n_damage += (rb == 1 && qb == 3) || (rb == 2 && qb == 0);
                    }
                }
                x += n;
                y += n;
                break;
            case BAM_CDEL:
                x += n;
                ++a.n_gapo;
                a.n_gape += n - 1;
                break;
            default:  // BAM_CINS
                y += n;
                ++a.n_gapo;
                a.n_gape += n - 1;
                break;
        }
    }
    const int head = r.qb, tail = len - (r.qe + 1);
    if (head > 0) cigar.insert(cigar.begin(), bam_cigar_gen(static_cast<uint32_t>(head), BAM_CSOFT_CLIP));
    if (tail > 0) cigar.push_back(bam_cigar_gen(static_cast<uint32_t>(tail), BAM_CSOFT_CLIP));
    a.clip = head + tail;
    a.cigar = std::move(cigar);
    out = std::move(a);
    return true;
}

void rescue_window(const PairEnd& anchor, int mate_len, const InsertSizeModel& ii, int64_t contig_beg,
                   int64_t contig_end, int64_t& beg, int64_t& end) {
    const auto apos = static_cast<int64_t>(anchor.fpos);
    if (!anchor.reverse) {  // the mate is downstream, on the reverse strand
        beg = static_cast<int64_t>(static_cast<double>(apos) + ii.avg - 3 * ii.std - mate_len * 1.5);
        end = static_cast<int64_t>(static_cast<double>(beg) + 6 * ii.std + 2 * mate_len);
        beg = std::max(beg, apos + anchor.len);
    } else {  // upstream, on the forward strand
        beg = static_cast<int64_t>(static_cast<double>(apos + anchor.len) - ii.avg - 3 * ii.std - mate_len * 0.5);
        end = static_cast<int64_t>(static_cast<double>(beg) + 6 * ii.std + 2 * mate_len);
        // bwa compares the end with the unsigned anchor position, so a negative end becomes it too
        if (end < 0 || end > apos) end = apos;
    }
    beg = std::max(beg, contig_beg);
    end = std::min(end, contig_end);
}

void rescue_window(const PairEnd& anchor, const PairEnd& mate, const MoleculeLengthModel& m, int64_t contig_beg,
                   int64_t contig_end, int64_t& beg, int64_t& end) {
    const int64_t shortest = std::max(anchor.full_len, mate.full_len);
    const int64_t longest = m.bound(m.threshold(anchor.full_len, mate.full_len));
    const auto apos = static_cast<int64_t>(anchor.fpos);
    if (!anchor.reverse) {  // the mate is downstream, on the reverse strand, and ends the molecule
        beg = apos + shortest - mate.len;
        end = apos + longest;
    } else {  // upstream, on the forward strand; the anchor ends the molecule
        const int64_t right = apos + anchor.len;
        beg = right - longest;
        end = right - shortest + mate.len;
    }
    beg = std::max({beg, contig_beg, int64_t{0}});
    end = std::min(end, contig_end);
}

bool keep_rescue(int old_n_mm, int old_n_gapo, int old_n_gape, int new_n_mm, const SwAln& sw, double ap_prior,
                 int64_t l_pac, int& mq_adjust) {
    int s_old = static_cast<int>((old_n_mm * 9 + old_n_gapo * 13 + old_n_gape * 2) / 3. * 8. + .499);
    int s_new = static_cast<int>((new_n_mm * 9 + sw.n_gapo * 13 + sw.n_gape * 2 + sw.clip * 3) / 3. * 8. + .499);
    s_old = static_cast<int>(s_old + -4.343 * std::log(ap_prior / static_cast<double>(l_pac)));
    // bwa's "+ .499" sits inside the log, so this assumed 1.5-sigma insert costs 2 (bwape.c:578)
    s_new += static_cast<int>(-4.343 * std::log(.5 * std::erfc(M_SQRT1_2 * 1.5) + .499));
    if (s_old < s_new) {
        mq_adjust = s_new - s_old;
        return false;
    }
    mq_adjust = s_old - s_new;
    return true;
}

int resolve_rescue(PairEnd p[2], const RescueTry tries[2], bool bwa_pos_quirk) {
    int k = -1, mapq = 0;
    if (tries[0].found && tries[1].found) {
        k = p[0].mapq < p[1].mapq ? 0 : 1;
        mapq = std::abs(p[1].mapq - p[0].mapq);
    } else if (tries[0].found) {
        k = 0;
        mapq = p[1].mapq;
    } else if (tries[1].found) {
        k = 1;
        mapq = p[0].mapq;
    }
    if (k < 0 || ((bwa_pos_quirk || p[k].mapped()) && p[k].fpos == tries[k].aln.fpos)) return -1;
    PairEnd &fix = p[k], &anchor = p[1 - k];
    const int cap = std::max(1, anchor.mapq - fix.mapq / 2 - 8);
    mapq = std::min(mapq, cap);
    fix.mapq = anchor.mapq = mapq;
    fix.seq = anchor.seq = std::min(anchor.seq, mapq);
    fix.mapq = std::min(fix.mapq, tries[k].mq_adjust);
    // bwa caps fix.seq by mq_adjust here, then __set_fixed overwrites it with the anchor's seQ
    const SwAln& a = tries[k].aln;
    fix.type = EndType::MateSw;
    fix.fpos = a.fpos;
    fix.seq = anchor.seq;
    fix.reverse = !anchor.reverse;
    fix.tid = anchor.tid;
    fix.hit = -1;
    fix.n_mm = a.n_mm;
    fix.n_gapo = a.n_gapo;
    fix.n_gape = a.n_gape;
    fix.proper = anchor.proper = true;
    return k;
}

}  // namespace brewery

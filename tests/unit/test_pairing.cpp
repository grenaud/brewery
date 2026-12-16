// bwa sampe's pair logic (align/pairing.hpp) against bwa 0.7.17's own code on random inputs:
// infer_isize, pairing() with the pair MAPQ rules, bwa_sw_core (with bwa's ksw_align and
// ksw_global from deps/bwa), the rescue windows, the re-evaluation of a rescued mapped end and
// the fixing step of bwa_paired_sw.
#include "align/pairing.hpp"

#include "test.hpp"

#include <htslib/sam.h>
#include <ksw.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

using namespace brewery;

namespace {

// ---------------------------------------------------------------------------------------
// bwa 0.7.17 (bwape.c:81-254 and :405-613, bwa.c:109-118, utils.h:98-109; GPLv3), verbatim
// apart from: bwa_seq_t reduced to the fields sampe uses, the .sai entries and the occurrence
// list as std::vector, std::sort for ks_introsort, no diagnostics, and the macros of
// bwa_paired_sw lifted into functions.
// ---------------------------------------------------------------------------------------
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-compare"
#pragma GCC diagnostic ignored "-Wshadow"

typedef uint64_t bwtint_t;
typedef uint16_t bwa_cigar_t;
#define SAM_FPP 2
#define FROM_M 0
#define FROM_I 1
#define FROM_D 2
#define FROM_S 3
#define __cigar_op(__cigar) ((__cigar) >> 14)
#define __cigar_len(__cigar) ((__cigar)&0x3fff)
#define __cigar_create(__op, __len) ((__op) << 14 | (__len))
#define BWA_TYPE_NO_MATCH 0
#define BWA_TYPE_UNIQUE 1
#define BWA_TYPE_REPEAT 2
#define BWA_TYPE_MATESW 3

struct isize_info_t {
    double avg, std, ap_prior;
    bwtint_t low, high, high_bayesian;
};

struct bwa_seq_t {
    bwtint_t pos = 0;
    int strand = 0, len = 0, full_len = 0, mapQ = 0, seQ = 0, n_mm = 0, n_gapo = 0, n_gape = 0, score = 0, type = 0;
    uint32_t extra_flag = 0;
};

struct pair64_t {
    uint64_t x, y;
};
struct bwt_aln1_t {  // one .sai entry of one occurrence
    int score, n_mm, n_gapo, n_gape;
};
struct pe_data_t {
    std::vector<pair64_t> arr;
    std::vector<bwt_aln1_t> aln[2];
};

int g_log_n[256];
const bool g_log_n_init = [] {
    for (int i = 1; i != 256; ++i) g_log_n[i] = (int)(4.343 * log(i) + 0.5);
    return true;
}();

static inline uint64_t hash_64(uint64_t key) {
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

void bwa_fill_scmat(int a, int b, int8_t mat[25]) {
    int i, j, k;
    for (i = k = 0; i < 4; ++i) {
        for (j = 0; j < 4; ++j) mat[k++] = i == j ? a : -b;
        mat[k++] = -1;  // ambiguous base
    }
    for (j = 0; j < 5; ++j) mat[k++] = -1;
}

#define OUTLIER_BOUND 2.0

int infer_isize(int n_seqs, bwa_seq_t* seqs[2], isize_info_t* ii, double ap_prior, int64_t L) {
    uint64_t x, *isizes, n_ap = 0;
    int n, i, tot, p25, p75, p50, max_len = 1, tmp;
    double skewness = 0.0, kurtosis = 0.0, y;

    ii->avg = ii->std = -1.0;
    ii->low = ii->high = ii->high_bayesian = 0;
    isizes = (uint64_t*)calloc(n_seqs, 8);
    for (i = 0, tot = 0; i != n_seqs; ++i) {
        bwa_seq_t* p[2];
        p[0] = seqs[0] + i;
        p[1] = seqs[1] + i;
        if (p[0]->mapQ >= 20 && p[1]->mapQ >= 20) {
            x = (p[0]->pos < p[1]->pos) ? p[1]->pos + p[1]->len - p[0]->pos : p[0]->pos + p[0]->len - p[1]->pos;
            if (x < 100000) isizes[tot++] = x;
        }
        if (p[0]->len > max_len) max_len = p[0]->len;
        if (p[1]->len > max_len) max_len = p[1]->len;
    }
    if (tot < 20) {
        free(isizes);
        return -1;
    }
    std::sort(isizes, isizes + tot);
    p25 = isizes[(int)(tot * 0.25 + 0.5)];
    p50 = isizes[(int)(tot * 0.50 + 0.5)];
    p75 = isizes[(int)(tot * 0.75 + 0.5)];
    (void)p50;
    tmp = (int)(p25 - OUTLIER_BOUND * (p75 - p25) + .499);
    ii->low = tmp > max_len ? tmp : max_len;  // ii->low is unsigned
    ii->high = (int)(p75 + OUTLIER_BOUND * (p75 - p25) + .499);
    if (ii->low > ii->high) {
        free(isizes);
        return -1;
    }
    for (i = 0, x = n = 0; i < tot; ++i)
        if (isizes[i] >= ii->low && isizes[i] <= ii->high) ++n, x += isizes[i];
    ii->avg = (double)x / n;
    for (i = 0; i < tot; ++i) {
        if (isizes[i] >= ii->low && isizes[i] <= ii->high) {
            double tmp = (isizes[i] - ii->avg) * (isizes[i] - ii->avg);
            ii->std += tmp;
            skewness += tmp * (isizes[i] - ii->avg);
            kurtosis += tmp * tmp;
        }
    }
    kurtosis = kurtosis / n / (ii->std / n * ii->std / n) - 3;
    ii->std = sqrt(ii->std / n);  // it would be better as n-1, but n is usually very large
    skewness = skewness / n / (ii->std * ii->std * ii->std);
    for (y = 1.0; y < 10.0; y += 0.01)
        if (.5 * erfc(y / M_SQRT2) < ap_prior / L * (y * ii->std + ii->avg)) break;
    ii->high_bayesian = (bwtint_t)(y * ii->std + ii->avg + .499);
    for (i = 0; i < tot; ++i)
        if (isizes[i] > ii->high_bayesian) ++n_ap;
    ii->ap_prior = .01 * (n_ap + .01) / tot;
    if (ii->ap_prior < ap_prior) ii->ap_prior = ap_prior;
    free(isizes);
    if (std::isnan(ii->std) || p75 > 100000) {
        ii->low = ii->high = ii->high_bayesian = 0;
        ii->avg = ii->std = -1.0;
        return -1;
    }
    for (y = 1.0; y < 10.0; y += 0.01)
        if (.5 * erfc(y / M_SQRT2) < ap_prior / L * (y * ii->std + ii->avg)) break;
    ii->high_bayesian = (bwtint_t)(y * ii->std + ii->avg + .499);
    return 0;
}

int pairing(bwa_seq_t* p[2], pe_data_t* d, int max_isize, int s_mm, const isize_info_t* ii) {
    int i, j, o_n, subo_n, cnt_chg = 0, low_bound = ii->low, max_len;
    uint64_t o_score, subo_score;
    pair64_t last_pos[2][2], o_pos[2];
    max_len = p[0]->full_len;
    if (max_len < p[1]->full_len) max_len = p[1]->full_len;
    if (low_bound < max_len) low_bound = max_len;
    (void)low_bound;

    // here v>=u. When ii is set, we check insert size with ii; otherwise with opt->max_isize
#define __pairing_aux(u, v)                                                                                    \
    do {                                                                                                       \
        bwtint_t l = (v).x + p[(v).y & 1]->len - ((u).x);                                                      \
        if ((u).x != (uint64_t)-1 && (v).x > (u).x && l >= max_len &&                                          \
            ((ii->high && l <= ii->high_bayesian) || (ii->high == 0 && l <= max_isize))) {                     \
            uint64_t s = d->aln[(v).y & 1][(v).y >> 2].score + d->aln[(u).y & 1][(u).y >> 2].score;            \
            s *= 10;                                                                                           \
            if (ii->high) s += (int)(-4.343 * log(.5 * erfc(M_SQRT1_2 * fabs(l - ii->avg) / ii->std)) + .499); \
            s = s << 32 | (uint32_t)hash_64((u).x << 32 | (v).x);                                              \
            if (s >> 32 == o_score >> 32)                                                                      \
                ++o_n;                                                                                         \
            else if (s >> 32 < o_score >> 32) {                                                                \
                subo_n += o_n;                                                                                 \
                o_n = 1;                                                                                       \
            } else                                                                                             \
                ++subo_n;                                                                                      \
            if (s < o_score)                                                                                   \
                subo_score = o_score, o_score = s, o_pos[(u).y & 1] = (u), o_pos[(v).y & 1] = (v);             \
            else if (s < subo_score)                                                                           \
                subo_score = s;                                                                                \
        }                                                                                                      \
    } while (0)

#define __pairing_aux2(q, w)                                                                         \
    do {                                                                                             \
        const bwt_aln1_t* r = &d->aln[(w).y & 1][(w).y >> 2];                                        \
        (q)->extra_flag |= SAM_FPP;                                                                  \
        if ((q)->pos != (w).x || (q)->strand != ((w).y >> 1 & 1)) {                                  \
            (q)->n_mm = r->n_mm;                                                                     \
            (q)->n_gapo = r->n_gapo;                                                                 \
            (q)->n_gape = r->n_gape;                                                                 \
            (q)->strand = (w).y >> 1 & 1;                                                            \
            (q)->score = r->score;                                                                   \
            (q)->pos = (w).x;                                                                        \
            if ((q)->mapQ > 0) ++cnt_chg;                                                            \
        }                                                                                            \
    } while (0)

    o_score = subo_score = (uint64_t)-1;
    o_n = subo_n = 0;
    std::sort(d->arr.begin(), d->arr.end(),
              [](const pair64_t& a, const pair64_t& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
    for (j = 0; j < 2; ++j) last_pos[j][0].x = last_pos[j][0].y = last_pos[j][1].x = last_pos[j][1].y = (uint64_t)-1;
    for (i = 0; i < (int)d->arr.size(); ++i) {
        pair64_t x = d->arr[i];
        int strand = x.y >> 1 & 1;
        if (strand == 1) {  // reverse strand, then check
            int y = 1 - (x.y & 1);
            __pairing_aux(last_pos[y][1], x);
            __pairing_aux(last_pos[y][0], x);
        } else {  // forward strand, then push
            last_pos[x.y & 1][0] = last_pos[x.y & 1][1];
            last_pos[x.y & 1][1] = x;
        }
    }
    if (o_score != (uint64_t)-1) {
        int mapQ_p = 0;  // this is the maximum mapping quality when one end is moved
        if (o_n == 1) {
            if (subo_score == (uint64_t)-1)
                mapQ_p = 29;  // no sub-optimal pair
            else if ((subo_score >> 32) - (o_score >> 32) > s_mm * 10)
                mapQ_p = 23;  // poor sub-optimal pair
            else {
                int n = subo_n > 255 ? 255 : subo_n;
                mapQ_p = ((subo_score >> 32) - (o_score >> 32)) / 2 - g_log_n[n];
                if (mapQ_p < 0) mapQ_p = 0;
            }
        }
        if ((p[0]->pos == o_pos[0].x && p[0]->strand == (o_pos[0].y >> 1 & 1)) &&
            (p[1]->pos == o_pos[1].x && p[1]->strand == (o_pos[1].y >> 1 & 1))) {  // both ends not moved
            if (p[0]->mapQ > 0 && p[1]->mapQ > 0) {
                int mapQ = p[0]->mapQ + p[1]->mapQ;
                if (mapQ > 60) mapQ = 60;
                p[0]->mapQ = p[1]->mapQ = mapQ;
            } else {
                if (p[0]->mapQ == 0) p[0]->mapQ = (mapQ_p + 7 < p[1]->mapQ) ? mapQ_p + 7 : p[1]->mapQ;
                if (p[1]->mapQ == 0) p[1]->mapQ = (mapQ_p + 7 < p[0]->mapQ) ? mapQ_p + 7 : p[0]->mapQ;
            }
        } else if (p[0]->pos == o_pos[0].x && p[0]->strand == (o_pos[0].y >> 1 & 1)) {  // [1] moved
            p[1]->seQ = 0;
            p[1]->mapQ = p[0]->mapQ;
            if (p[1]->mapQ > mapQ_p) p[1]->mapQ = mapQ_p;
        } else if (p[1]->pos == o_pos[1].x && p[1]->strand == (o_pos[1].y >> 1 & 1)) {  // [0] moved
            p[0]->seQ = 0;
            p[0]->mapQ = p[1]->mapQ;
            if (p[0]->mapQ > mapQ_p) p[0]->mapQ = mapQ_p;
        } else {  // both ends moved
            p[0]->seQ = p[1]->seQ = 0;
            mapQ_p -= 20;
            if (mapQ_p < 0) mapQ_p = 0;
            p[0]->mapQ = p[1]->mapQ = mapQ_p;
        }
        __pairing_aux2(p[0], o_pos[0]);
        __pairing_aux2(p[1], o_pos[1]);
    }
    return cnt_chg;
}

#define SW_MIN_MATCH_LEN 20

// cnt = n_mm<<16 | n_gapo<<8 | n_gape
bwa_cigar_t* bwa_sw_core(bwtint_t l_pac, const uint8_t* pacseq, int len, const uint8_t* seq, int64_t* beg, int reglen,
                         int* n_cigar, uint32_t* _cnt) {
    kswr_t r;
    uint32_t* cigar32 = 0;
    bwa_cigar_t* cigar = 0;
    uint8_t* ref_seq;
    bwtint_t k, x, y, l;
    int xtra, gscore;
    int8_t mat[25];

    bwa_fill_scmat(1, 3, mat);
    // check whether there are too many N's
    if (reglen < SW_MIN_MATCH_LEN || (int64_t)l_pac - *beg < len) return 0;
    for (k = 0, x = 0; k < len; ++k)
        if (seq[k] >= 4) ++x;
    if ((float)x / len >= 0.25 || len - x < SW_MIN_MATCH_LEN) return 0;

    // get reference subsequence
    ref_seq = (uint8_t*)calloc(reglen, 1);
    for (k = *beg, l = 0; l < reglen && k < l_pac; ++k) ref_seq[l++] = pacseq[k >> 2] >> ((~k & 3) << 1) & 3;

    // do alignment
    xtra = KSW_XSUBO | KSW_XSTART | (len < 250 ? KSW_XBYTE : 0);
    r = ksw_align(len, (uint8_t*)seq, l, ref_seq, 5, mat, 5, 1, xtra, 0);
    gscore = ksw_global(r.qe - r.qb + 1, &seq[r.qb], r.te - r.tb + 1, &ref_seq[r.tb], 5, mat, 5, 1, 50, n_cigar,
                        &cigar32);
    cigar = (bwa_cigar_t*)cigar32;
    for (k = 0; k < *n_cigar; ++k) cigar[k] = __cigar_create((cigar32[k] & 0xf), (cigar32[k] >> 4));

    if (r.score < SW_MIN_MATCH_LEN || r.score2 == r.score || gscore != r.score) {  // poor hit or tandem hits or weird alignment
        free(cigar);
        free(ref_seq);
        *n_cigar = 0;
        return 0;
    }

    // check whether the alignment is good enough
    for (k = 0, x = y = 0; k < *n_cigar; ++k) {
        bwa_cigar_t c = cigar[k];
        if (__cigar_op(c) == FROM_M)
            x += __cigar_len(c), y += __cigar_len(c);
        else if (__cigar_op(c) == FROM_D)
            x += __cigar_len(c);
        else
            y += __cigar_len(c);
    }
    if (x < SW_MIN_MATCH_LEN || y < SW_MIN_MATCH_LEN) {  // not good enough
        free(cigar);
        free(ref_seq);
        *n_cigar = 0;
        return 0;
    }

    {  // update cigar and coordinate;
        int start = r.qb, end = r.qe + 1;
        *beg += r.tb;
        cigar = (bwa_cigar_t*)realloc(cigar, sizeof(bwa_cigar_t) * (*n_cigar + 2));
        if (start) {
            memmove(cigar + 1, cigar, sizeof(bwa_cigar_t) * (*n_cigar));
            cigar[0] = __cigar_create(3, start);
            ++(*n_cigar);
        }
        if (end < len) {
            cigar[*n_cigar] = __cigar_create(3, (len - end));
            ++(*n_cigar);
        }
    }

    {  // set *cnt
        int n_mm, n_gapo, n_gape;
        n_mm = n_gapo = n_gape = 0;
        x = r.tb;
        y = r.qb;
        for (k = 0; k < *n_cigar; ++k) {
            bwa_cigar_t c = cigar[k];
            if (__cigar_op(c) == FROM_M) {
                for (l = 0; l < (__cigar_len(c)); ++l)
                    if (ref_seq[x + l] < 4 && seq[y + l] < 4 && ref_seq[x + l] != seq[y + l]) ++n_mm;
                x += __cigar_len(c), y += __cigar_len(c);
            } else if (__cigar_op(c) == FROM_D) {
                x += __cigar_len(c), ++n_gapo, n_gape += (__cigar_len(c)) - 1;
            } else if (__cigar_op(c) == FROM_I) {
                y += __cigar_len(c), ++n_gapo, n_gape += (__cigar_len(c)) - 1;
            }
        }
        *_cnt = (uint32_t)n_mm << 16 | n_gapo << 8 | n_gape;
    }

    free(ref_seq);
    return cigar;
}

// bwa_paired_sw's __set_rght_coor / __set_left_coor
void set_coor(const bwa_seq_t* _pref, const bwa_seq_t* _pmate, const isize_info_t* ii, int64_t l_pac, int64_t& _a,
              int64_t& _b) {
    if (_pref->strand == 0) {
        (_a) = (int64_t)_pref->pos + ii->avg - 3 * ii->std - _pmate->len * 1.5;
        (_b) = (_a) + 6 * ii->std + 2 * _pmate->len;
        if ((_a) < (int64_t)_pref->pos + _pref->len) (_a) = _pref->pos + _pref->len;
        if ((_b) > l_pac) (_b) = l_pac;
    } else {
        (_a) = (int64_t)_pref->pos + _pref->len - ii->avg - 3 * ii->std - _pmate->len * 0.5;
        (_b) = (_a) + 6 * ii->std + 2 * _pmate->len;
        if ((_a) < 0) (_a) = 0;
        if ((_b) > _pref->pos) (_b) = _pref->pos;
    }
}

// the re-evaluation of a rescue of a mapped end (bwape.c:568-583); returns false if rejected
bool reevaluate(const bwa_seq_t* pk, const bwa_cigar_t* cigar, int n_cigar, uint32_t cnt, const isize_info_t* ii,
                int64_t l_pac, int& mq_adjust) {
    int s_old, clip = 0, s_new;
    if (__cigar_op(cigar[0]) == 3) clip += __cigar_len(cigar[0]);
    if (__cigar_op(cigar[n_cigar - 1]) == 3) clip += __cigar_len(cigar[n_cigar - 1]);
    s_old = (int)((pk->n_mm * 9 + pk->n_gapo * 13 + pk->n_gape * 2) / 3. * 8. + .499);
    s_new = (int)(((cnt >> 16) * 9 + (cnt >> 8 & 0xff) * 13 + (cnt & 0xff) * 2 + clip * 3) / 3. * 8. + .499);
    s_old += -4.343 * log(ii->ap_prior / l_pac);
    s_new += (int)(-4.343 * log(.5 * erfc(M_SQRT1_2 * 1.5) + .499));  // assume the mapped isize is 1.5\sigma
    if (s_old < s_new) {  // reject SW alignment
        mq_adjust = s_new - s_old;
        return false;
    }
    mq_adjust = s_old - s_new;
    return true;
}

// the fixing step (bwape.c:589-613) with __set_fixed; returns the fixed end or -1
int fix_pair(bwa_seq_t* p[2], const bool found[2], const int64_t beg[2], const uint32_t cnt[2], const int mq_adjust[2]) {
    int k = -1, mapQ = 0;
    if (found[0] && found[1]) {
        k = p[0]->mapQ < p[1]->mapQ ? 0 : 1;  // p[k] to be fixed
        mapQ = abs(p[1]->mapQ - p[0]->mapQ);
    } else if (found[0])
        k = 0, mapQ = p[1]->mapQ;
    else if (found[1])
        k = 1, mapQ = p[0]->mapQ;
    if (k >= 0 && p[k]->pos != beg[k]) {
        {  // recalculate mapping quality
            int tmp = (int)p[1 - k]->mapQ - p[k]->mapQ / 2 - 8;
            if (tmp <= 0) tmp = 1;
            if (mapQ > tmp) mapQ = tmp;
            p[k]->mapQ = p[1 - k]->mapQ = mapQ;
            p[k]->seQ = p[1 - k]->seQ = p[1 - k]->seQ < mapQ ? p[1 - k]->seQ : mapQ;
            if (p[k]->mapQ > mq_adjust[k]) p[k]->mapQ = mq_adjust[k];
            if (p[k]->seQ > mq_adjust[k]) p[k]->seQ = mq_adjust[k];
        }
        bwa_seq_t *_pref = p[1 - k], *_pmate = p[k];
        _pmate->type = BWA_TYPE_MATESW;
        _pmate->pos = beg[k];
        _pmate->seQ = _pref->seQ;
        _pmate->strand = 1 - _pref->strand;
        _pmate->n_mm = cnt[k] >> 16;
        _pmate->n_gapo = cnt[k] >> 8 & 0xff;
        _pmate->n_gape = cnt[k] & 0xff;
        _pmate->extra_flag |= SAM_FPP;
        _pref->extra_flag |= SAM_FPP;
        return k;
    }
    return -1;
}

#pragma GCC diagnostic pop

// ---------------------------------------------------------------------------------------
// helpers
// ---------------------------------------------------------------------------------------

PairEnd to_end(const bwa_seq_t& s, int hit) {
    PairEnd e;
    e.type = s.type == BWA_TYPE_NO_MATCH ? EndType::NoMatch
             : s.type == BWA_TYPE_MATESW ? EndType::MateSw
             : s.type == BWA_TYPE_REPEAT ? EndType::Repeat
                                         : EndType::Unique;
    e.fpos = s.pos;
    e.tid = 0;
    e.reverse = s.strand != 0;
    e.hit = hit;
    e.n_mm = s.n_mm;
    e.n_gapo = s.n_gapo;
    e.n_gape = s.n_gape;
    e.mapq = s.mapQ;
    e.seq = s.seQ;
    e.len = s.len;
    e.full_len = s.full_len;
    e.proper = (s.extra_flag & SAM_FPP) != 0;
    return e;
}

void check_same(const PairEnd& e, const bwa_seq_t& s) {
    CHECK_EQ(e.fpos, s.pos);
    CHECK_EQ(e.reverse, s.strand != 0);
    CHECK_EQ(e.n_mm, s.n_mm);
    CHECK_EQ(e.n_gapo, s.n_gapo);
    CHECK_EQ(e.n_gape, s.n_gape);
    CHECK_EQ(e.mapq, s.mapQ);
    CHECK_EQ(e.seq, s.seQ);
    CHECK_EQ(e.proper, (s.extra_flag & SAM_FPP) != 0);
}

InsertSizeModel to_model(const isize_info_t& ii) {
    InsertSizeModel m;
    m.avg = ii.avg;
    m.std = ii.std;
    m.ap_prior = ii.ap_prior;
    m.low = static_cast<int64_t>(ii.low);
    m.high = static_cast<int64_t>(ii.high);
    m.high_bayesian = static_cast<int64_t>(ii.high_bayesian);
    return m;
}

std::vector<uint32_t> bam_cigar_of(const bwa_cigar_t* c, int n) {
    static const uint32_t kOp[4] = {BAM_CMATCH, BAM_CINS, BAM_CDEL, BAM_CSOFT_CLIP};
    std::vector<uint32_t> out;
    for (int i = 0; i < n; ++i) out.push_back(bam_cigar_gen(__cigar_len(c[i]), kOp[__cigar_op(c[i])]));
    return out;
}

int pick(std::mt19937& rng, std::initializer_list<int> values) {
    return values.begin()[rng() % values.size()];
}

}  // namespace

TEST_CASE("align.pairing.infer_insert_size_vs_bwa") {
    std::mt19937 rng(4242);
    const int64_t l_pac = 16569;
    int ok = 0, failed = 0;
    for (int iter = 0; iter < 3000; ++iter) {
        const int n = static_cast<int>(rng() % 120);
        std::vector<bwa_seq_t> s[2] = {std::vector<bwa_seq_t>(static_cast<size_t>(n)),
                                       std::vector<bwa_seq_t>(static_cast<size_t>(n))};
        std::vector<PairSample> samples(static_cast<size_t>(n));
        // a few shapes: a tight normal insert, a wide one, inserts shorter than the reads
        // (low > high), a few far outliers, and mostly-unique vs mostly-repeat pairs
        const int shape = static_cast<int>(rng() % 5);
        const double avg = shape == 2 ? 40 + rng() % 30 : 80 + rng() % 400;
        const double sd = shape == 0 ? 1 + rng() % 5 : 5 + rng() % 80;
        std::normal_distribution<double> isize(avg, sd);
        for (int i = 0; i < n; ++i) {
            bwa_seq_t* p[2] = {&s[0][static_cast<size_t>(i)], &s[1][static_cast<size_t>(i)]};
            for (bwa_seq_t* x : p) {
                x->len = 30 + static_cast<int>(rng() % 70);
                x->mapQ = pick(rng, {0, 0, 7, 20, 23, 25, 37, 37, 37});
            }
            const uint64_t a = rng() % static_cast<uint64_t>(l_pac);
            int64_t ins = std::max<int64_t>(1, std::llround(isize(rng)));
            if (rng() % 50 == 0) ins = 100000 + static_cast<int64_t>(rng() % 1000);  // ignored by bwa
            else if (rng() % 30 == 0) ins = 5000 + static_cast<int64_t>(rng() % 5000);
            const bool first_left = rng() & 1;
            p[first_left ? 0 : 1]->pos = a;
            const int64_t other = static_cast<int64_t>(a) + ins - p[first_left ? 1 : 0]->len;
            p[first_left ? 1 : 0]->pos = static_cast<uint64_t>(std::max<int64_t>(0, other));
            for (int j = 0; j < 2; ++j) {
                samples[static_cast<size_t>(i)].pos[j] = p[j]->pos;
                samples[static_cast<size_t>(i)].len[j] = p[j]->len;
                samples[static_cast<size_t>(i)].mapq[j] = p[j]->mapQ;
            }
        }
        bwa_seq_t* seqs[2] = {s[0].data(), s[1].data()};
        isize_info_t ii{};
        const double prior = rng() & 1 ? 1e-5 : 1e-3;
        const int ret = infer_isize(n, seqs, &ii, prior, l_pac);
        const InsertSizeEstimate est = infer_insert_size(samples, prior, l_pac);
        CHECK_EQ(est.ok, ret == 0);
        CHECK_EQ(est.model.low, static_cast<int64_t>(ii.low));
        CHECK_EQ(est.model.high, static_cast<int64_t>(ii.high));
        CHECK_EQ(est.model.high_bayesian, static_cast<int64_t>(ii.high_bayesian));
        CHECK_EQ(est.model.avg, ii.avg);
        CHECK_EQ(est.model.std, ii.std);
        if (ret == 0) CHECK_EQ(est.model.ap_prior, ii.ap_prior);
        (ret == 0 ? ok : failed) += 1;
    }
    CHECK(ok > 1000);
    CHECK(failed > 300);
}

TEST_CASE("align.pairing.pairing_vs_bwa") {
    std::mt19937 rng(777);
    int paired = 0, moved_cases = 0, both_moved = 0, unpaired = 0;
    for (int iter = 0; iter < 40000; ++iter) {
        bwa_seq_t s[2];
        pe_data_t d;
        std::vector<MateHit> hits[2];
        int primary[2] = {0, 0};
        const uint64_t span = 200 + rng() % 1500;
        for (int j = 0; j < 2; ++j) {
            const int n = 1 + static_cast<int>(rng() % 5);
            for (int k = 0; k < n; ++k) {
                MateHit h;
                do {
                    h.fpos = rng() % span;
                    h.reverse = rng() & 1;
                } while (std::any_of(hits[j].begin(), hits[j].end(),
                                     [&](const MateHit& o) { return o.fpos == h.fpos && o.reverse == h.reverse; }));
                const int score = pick(rng, {0, 0, 3, 6, 11, 14, 15});
                h.score = 10 * score;  // BreWeRY's units
                h.n_mm = static_cast<int>(rng() % 4);
                h.n_gapo = static_cast<int>(rng() % 2);
                h.n_gape = h.n_gapo ? static_cast<int>(rng() % 2) : 0;
                hits[j].push_back(h);
                d.aln[j].push_back({score, h.n_mm, h.n_gapo, h.n_gape});
                d.arr.push_back({h.fpos, static_cast<uint64_t>(k) << 2 | static_cast<uint64_t>(h.reverse) << 1 |
                                             static_cast<uint64_t>(j)});
            }
            int best = INT_MAX;
            for (const MateHit& h : hits[j]) best = std::min(best, h.score);
            std::vector<int> at_best;
            for (int k = 0; k < n; ++k)
                if (hits[j][static_cast<size_t>(k)].score == best) at_best.push_back(k);
            primary[j] = at_best[rng() % at_best.size()];
            const MateHit& h = hits[j][static_cast<size_t>(primary[j])];
            s[j].pos = h.fpos;
            s[j].strand = h.reverse;
            s[j].n_mm = h.n_mm;
            s[j].n_gapo = h.n_gapo;
            s[j].n_gape = h.n_gape;
            s[j].score = h.score / 10;
            s[j].type = at_best.size() > 1 ? BWA_TYPE_REPEAT : BWA_TYPE_UNIQUE;
            s[j].mapQ = s[j].seQ = at_best.size() > 1 ? 0 : pick(rng, {0, 3, 17, 23, 25, 37});
            s[j].len = 30 + static_cast<int>(rng() % 70);
            s[j].full_len = s[j].len + (rng() % 4 == 0 ? static_cast<int>(rng() % 10) : 0);
        }
        isize_info_t ii{};
        if (rng() % 3 == 0) {  // no estimate: bounded by -a
            ii.avg = ii.std = -1.0;
        } else {
            ii.avg = 80 + rng() % 400;
            ii.std = 3 + rng() % 60;
            ii.low = 40;
            ii.high = static_cast<bwtint_t>(ii.avg + 3 * ii.std);
            ii.high_bayesian = static_cast<bwtint_t>(ii.avg + (3 + rng() % 4) * ii.std);
            if (rng() % 20 == 0) ii.high_bayesian = 0;  // bwa's low > high failure without an older estimate
        }
        const int max_isize = 100 + static_cast<int>(rng() % 700);

        PairEnd e[2] = {to_end(s[0], primary[0]), to_end(s[1], primary[1])};
        bwa_seq_t* p[2] = {&s[0], &s[1]};
        const int cnt = pairing(p, &d, max_isize, 3, &ii);
        PairParams prm;
        prm.max_insert = max_isize;
        prm.s_mm = 30;
        const int moved = pair_ends(e, hits[0], hits[1], to_model(ii), prm);
        CHECK_EQ(moved < 0, (s[0].extra_flag & SAM_FPP) == 0);
        CHECK_EQ(std::max(moved, 0), cnt);
        check_same(e[0], s[0]);
        check_same(e[1], s[1]);
        for (int j = 0; j < 2; ++j) {  // a moved end points at the hit it was moved to
            const MateHit& h = (j ? hits[1] : hits[0])[static_cast<size_t>(e[j].hit)];
            CHECK_EQ(h.fpos, e[j].fpos);
            CHECK_EQ(h.reverse, e[j].reverse);
        }
        if (moved < 0) {
            ++unpaired;
        } else {
            ++paired;
            const bool m0 = e[0].hit != primary[0], m1 = e[1].hit != primary[1];
            moved_cases += m0 || m1;
            both_moved += m0 && m1;
        }
    }
    CHECK(paired > 5000);
    CHECK(unpaired > 5000);
    CHECK(moved_cases > 1000);
    CHECK(both_moved > 100);
}

TEST_CASE("align.pairing.pairs_need_one_contig") {
    // Hits on different contigs never pair (bwa pairs across the boundary of adjacent contigs).
    PairEnd e[2];
    for (int j = 0; j < 2; ++j) {
        e[j].type = EndType::Unique;
        e[j].hit = 0;
        e[j].mapq = e[j].seq = 37;
        e[j].len = e[j].full_len = 50;
    }
    e[0].fpos = 1000;
    e[1].fpos = 1150;
    e[1].reverse = true;
    std::vector<MateHit> h0{MateHit{1000, 0, 0, false, 0, 0, 0}};
    std::vector<MateHit> h1{MateHit{1150, 0, 0, true, 0, 0, 0}};
    PairParams prm;
    InsertSizeModel none;
    PairEnd a[2] = {e[0], e[1]};
    CHECK_EQ(pair_ends(a, h0, h1, none, prm), 0);
    CHECK(a[0].proper && a[1].proper);
    CHECK_EQ(a[0].mapq, 60);
    h1[0].tid = 1;
    PairEnd b[2] = {e[0], e[1]};
    CHECK_EQ(pair_ends(b, h0, h1, none, prm), -1);
    CHECK(!b[0].proper && !b[1].proper);
    CHECK_EQ(b[0].mapq, 37);
}

TEST_CASE("align.pairing.sw_core_vs_bwa") {
    // A reference with a tandem repeat (equal best and second-best local scores), reads drawn
    // from it on both strands with substitutions, indels and Ns, random reads, and windows
    // that are too short or run off the end of the reference.
    std::mt19937 rng(9001);
    const int l_pac = 3000;
    std::vector<uint8_t> ref(static_cast<size_t>(l_pac));
    for (uint8_t& b : ref) b = static_cast<uint8_t>(rng() & 3);
    for (int u = 0; u < 12; ++u)
        for (int i = 0; i < 25; ++i) ref[static_cast<size_t>(2000 + 25 * u + i)] = ref[static_cast<size_t>(2000 + i)];
    std::vector<uint8_t> pac(static_cast<size_t>(l_pac / 4 + 1));
    for (int k = 0; k < l_pac; ++k) pac[static_cast<size_t>(k >> 2)] |= static_cast<uint8_t>(ref[static_cast<size_t>(k)] << ((~k & 3) << 1));
    const std::vector<int8_t> mat = rescue_score_matrix();
    int found = 0, rejected = 0, clipped = 0, gapped = 0;
    for (int iter = 0; iter < 6000; ++iter) {
        const int len = 15 + static_cast<int>(rng() % 110);
        std::vector<uint8_t> seq;
        const int kind = static_cast<int>(rng() % 10);
        int64_t beg = rng() % static_cast<uint64_t>(l_pac);
        if (kind < 7) {  // from the reference, near the window
            const int src = static_cast<int>(rng() % static_cast<unsigned>(l_pac - len));
            seq.assign(ref.begin() + src, ref.begin() + src + len);
            if (rng() & 1) {
                std::reverse(seq.begin(), seq.end());
                for (uint8_t& b : seq) b = static_cast<uint8_t>(3 - b);  // the window is matched as is
            }
            const int n_sub = static_cast<int>(rng() % (len / 6 + 1));
            for (int i = 0; i < n_sub; ++i) seq[rng() % seq.size()] = static_cast<uint8_t>(rng() & 3);
            if (rng() % 3 == 0) {  // an indel
                const size_t at = 5 + rng() % (seq.size() - 10);
                if (rng() & 1) seq.insert(seq.begin() + static_cast<long>(at), 1 + rng() % 3, static_cast<uint8_t>(rng() & 3));
                else seq.erase(seq.begin() + static_cast<long>(at), seq.begin() + static_cast<long>(at + 1 + rng() % 3));
            }
            if (rng() % 4 == 0) {
                const int n_n = static_cast<int>(rng() % (seq.size() / 3 + 1));
                for (int i = 0; i < n_n; ++i) seq[rng() % seq.size()] = 4;
            }
            beg = std::max<int64_t>(0, src - static_cast<int64_t>(rng() % 150));
        } else if (kind == 7) {  // the tandem repeat
            seq.assign(ref.begin() + 2050, ref.begin() + 2050 + len);
            beg = 1990;
        } else {
            seq.resize(static_cast<size_t>(len));
            for (uint8_t& b : seq) b = static_cast<uint8_t>(rng() & 3);
        }
        const int n = static_cast<int>(seq.size());
        const int reglen = rng() % 10 == 0 ? static_cast<int>(rng() % 30) : 50 + static_cast<int>(rng() % 350);
        const int64_t end = std::min<int64_t>(beg + reglen, l_pac);

        int64_t bwa_beg = beg;
        int n_cigar = 0;
        uint32_t cnt = 0;
        bwa_cigar_t* c = bwa_sw_core(static_cast<bwtint_t>(l_pac), pac.data(), n, seq.data(), &bwa_beg,
                                     static_cast<int>(end - beg), &n_cigar, &cnt);
        SwAln a;
        bool ours = false;
        if (end - beg >= 20 && l_pac - beg >= n) {  // the window checks are the caller's
            ours = sw_align_mate(seq.data(), n, ref.data() + beg, static_cast<int>(end - beg), mat, a);
            if (ours) a.fpos += static_cast<uint64_t>(beg);
        }
        CHECK_EQ(ours, c != nullptr);
        if (c && ours) {
            CHECK_EQ(static_cast<int64_t>(a.fpos), bwa_beg);
            CHECK(a.cigar == bam_cigar_of(c, n_cigar));
            CHECK_EQ(a.n_mm, static_cast<int>(cnt >> 16));
            CHECK_EQ(a.n_gapo, static_cast<int>(cnt >> 8 & 0xff));
            CHECK_EQ(a.n_gape, static_cast<int>(cnt & 0xff));
            clipped += a.clip > 0;
            gapped += a.n_gapo > 0;
        }
        free(c);
        (ours ? found : rejected) += 1;
    }
    CHECK(found > 1000);
    CHECK(rejected > 1000);
    CHECK(clipped > 300);
    CHECK(gapped > 100);
}

TEST_CASE("align.pairing.rescue_window_reevaluation_and_fix_vs_bwa") {
    std::mt19937 rng(31);
    const int64_t l_pac = 16569;
    int fixed = 0, kept = 0, dropped = 0;
    for (int iter = 0; iter < 20000; ++iter) {
        isize_info_t ii{};
        ii.avg = 60 + rng() % 400;
        ii.std = 1 + rng() % 70;
        ii.ap_prior = rng() & 1 ? 1e-5 : 3.88e-4;
        bwa_seq_t s[2];
        for (bwa_seq_t& x : s) {
            x.type = pick(rng, {BWA_TYPE_NO_MATCH, BWA_TYPE_UNIQUE, BWA_TYPE_UNIQUE, BWA_TYPE_REPEAT});
            x.pos = x.type == BWA_TYPE_NO_MATCH ? 0 : rng() % static_cast<uint64_t>(l_pac);
            x.strand = x.type == BWA_TYPE_NO_MATCH ? 0 : static_cast<int>(rng() & 1);
            x.len = x.full_len = 20 + static_cast<int>(rng() % 100);
            x.mapQ = x.type == BWA_TYPE_NO_MATCH ? 0 : pick(rng, {0, 7, 17, 23, 25, 29, 37, 60});
            x.seQ = std::min(x.mapQ, pick(rng, {0, 23, 37}));
            x.n_mm = static_cast<int>(rng() % 5);
            x.n_gapo = static_cast<int>(rng() % 2);
            x.n_gape = x.n_gapo ? static_cast<int>(rng() % 3) : 0;
        }
        PairEnd e[2] = {to_end(s[0], 0), to_end(s[1], 0)};
        bool found[2] = {false, false};
        int64_t beg[2] = {0, 0};
        uint32_t cnt[2] = {0, 0};
        int mq_adjust[2] = {255, 255};
        RescueTry tries[2];
        for (int k = 0; k < 2; ++k) {
            if (s[1 - k].type == BWA_TYPE_NO_MATCH) continue;
            int64_t a = 0, b = 0, x = 0, y = 0;
            set_coor(&s[1 - k], &s[k], &ii, l_pac, a, b);
            rescue_window(e[1 - k], s[k].len, to_model(ii), 0, l_pac, x, y);
            CHECK_EQ(x, std::max<int64_t>(a, 0));
            CHECK_EQ(y, b);
            if (rng() % 3 == 0) continue;  // no SW hit
            // an SW hit with random counts and soft clips
            SwAln& sw = tries[k].aln;
            sw.n_mm = static_cast<int>(rng() % 6);
            sw.n_gapo = static_cast<int>(rng() % 2);
            sw.n_gape = sw.n_gapo ? static_cast<int>(rng() % 3) : 0;
            const int head = rng() % 3 == 0 ? static_cast<int>(rng() % 10) : 0;
            const int tail = rng() % 3 == 0 ? static_cast<int>(rng() % 10) : 0;
            std::vector<bwa_cigar_t> c;
            if (head) c.push_back(static_cast<bwa_cigar_t>(__cigar_create(3, head)));
            c.push_back(static_cast<bwa_cigar_t>(__cigar_create(0, 30)));
            if (tail) c.push_back(static_cast<bwa_cigar_t>(__cigar_create(3, tail)));
            sw.clip = head + tail;
            sw.fpos = rng() % 8 == 0 ? s[k].pos : rng() % static_cast<uint64_t>(l_pac);
            beg[k] = static_cast<int64_t>(sw.fpos);
            cnt[k] = static_cast<uint32_t>(sw.n_mm) << 16 | static_cast<uint32_t>(sw.n_gapo) << 8 |
                     static_cast<uint32_t>(sw.n_gape);
            found[k] = tries[k].found = true;
            if (s[k].type != BWA_TYPE_NO_MATCH) {
                found[k] = reevaluate(&s[k], c.data(), static_cast<int>(c.size()), cnt[k], &ii, l_pac, mq_adjust[k]);
                tries[k].found = keep_rescue(s[k].n_mm, s[k].n_gapo, s[k].n_gape, sw.n_mm, sw, ii.ap_prior, l_pac,
                                             tries[k].mq_adjust);
                CHECK_EQ(tries[k].found, found[k]);
                CHECK_EQ(tries[k].mq_adjust, mq_adjust[k]);
                (found[k] ? kept : dropped) += 1;
            }
        }
        bwa_seq_t* p[2] = {&s[0], &s[1]};
        const int k_bwa = fix_pair(p, found, beg, cnt, mq_adjust);
        const int k_ours = resolve_rescue(e, tries);
        CHECK_EQ(k_ours, k_bwa);
        check_same(e[0], s[0]);
        check_same(e[1], s[1]);
        if (k_bwa >= 0) {
            ++fixed;
            CHECK(e[k_bwa].type == EndType::MateSw);
            CHECK_EQ(e[k_bwa].hit, -1);
        }
    }
    CHECK(fixed > 3000);
    CHECK(kept > 300);
    CHECK(dropped > 300);
}

TEST_CASE("align.pairing.damage_aware_rescue_matrix") {
    const std::vector<int8_t> bwa = rescue_score_matrix(), dmg = rescue_score_matrix(1);
    int8_t ref[25];
    bwa_fill_scmat(1, 3, ref);
    CHECK(std::equal(bwa.begin(), bwa.end(), ref));
    for (int t = 0; t < 5; ++t)
        for (int q = 0; q < 5; ++q) {
            const bool damage = (t == 1 && q == 3) || (t == 2 && q == 0);
            CHECK_EQ(int{dmg[static_cast<size_t>(t * 5 + q)]}, damage ? -1 : int{ref[t * 5 + q]});
        }
    // A 40 bp mate with six C->T, one every 6 bases: bwa's +1/-3 scores reach 16 at best
    // (below SW_MIN_MATCH_LEN), the damage-aware ones 28.
    std::mt19937 rng(5);
    std::vector<uint8_t> window(200);
    for (uint8_t& b : window) b = static_cast<uint8_t>(rng() & 3);
    for (int i = 3; i < 36; i += 6) window[static_cast<size_t>(80 + i)] = 1;
    std::vector<uint8_t> read(window.begin() + 80, window.begin() + 120);
    for (int i = 3; i < 36; i += 6) read[static_cast<size_t>(i)] = 3;
    SwAln a, b;
    CHECK(!sw_align_mate(read.data(), 40, window.data(), 200, bwa, a));
    REQUIRE(sw_align_mate(read.data(), 40, window.data(), 200, dmg, b));
    CHECK_EQ(b.fpos, uint64_t{80});
    CHECK_EQ(b.n_mm, 6);
    CHECK_EQ(b.n_damage, 6);
    CHECK_EQ(b.clip, 0);
    CHECK_EQ(b.cigar.size(), size_t{1});
}

TEST_CASE("align.pairing.rescue_of_a_mate_spanning_a_long_deletion") {
    // A 151 bp mate spanning a deletion of L bp: its best local alignment keeps both halves
    // whenever L < min(halves) - 5 (gap 5 + L, match 1), so for L > 50 its reference span is
    // longer than the read by more than the global re-alignment's fixed band of 50. bwa's
    // ksw_global then scores MINUS_INF (its traceback leaves the band) and bwa_sw_core rejects
    // the hit; brewery threw "ksw_global: traceback left the band" and aborted the run. Every
    // decision and every rescued CIGAR must be bwa_sw_core's; up to L = 50 the hit is rescued
    // with the deletion.
    std::mt19937 rng(545);
    int n_long = 0, n_short = 0;
    for (const auto& mat : {rescue_score_matrix(), rescue_score_matrix(1)}) {
        for (int del = 30; del <= 80; ++del) {
            for (int rep = 0; rep < 6; ++rep) {
                const int len = 151, reglen = 1500, split = 65 + static_cast<int>(rng() % 22);
                const int at = 200 + static_cast<int>(rng() % 800);
                std::vector<uint8_t> window(static_cast<size_t>(reglen)), read;
                for (uint8_t& b : window) b = static_cast<uint8_t>(rng() & 3);
                for (int i = 0; i < split; ++i) read.push_back(window[static_cast<size_t>(at + i)]);
                for (int i = split; i < len; ++i) read.push_back(window[static_cast<size_t>(at + del + i)]);

                // bwa_sw_core's decision, from bwa's own ksw_align and score-only ksw_global
                const kswr_t r = ksw_align(len, read.data(), reglen, window.data(), 5, mat.data(), 5, 1,
                                           KSW_XSUBO | KSW_XSTART | KSW_XBYTE, nullptr);
                REQUIRE(r.qb >= 0);
                REQUIRE(r.tb >= 0);
                const int span_excess = (r.te - r.tb) - (r.qe - r.qb);
                const int gscore = ksw_global(r.qe - r.qb + 1, read.data() + r.qb, r.te - r.tb + 1, window.data() + r.tb, 5,
                                              mat.data(), 5, 1, 50, nullptr, nullptr);
                const bool bwa_ok = r.score >= 20 && r.score2 != r.score && gscore == r.score;

                SwAln a;
                bool ours = false;
                try {
                    ours = sw_align_mate(read.data(), len, window.data(), reglen, mat, a);
                } catch (const std::exception& e) {
                    brewery_test::record_failure(__FILE__, __LINE__, std::string("sw_align_mate threw: ") + e.what());
                    continue;
                }
                CHECK_EQ(ours, bwa_ok);
                if (ours && span_excess <= 50) {  // bwa's traceback stays in the band: its CIGAR is safe to ask for
                    int n_c = 0;
                    uint32_t* c = nullptr;
                    ksw_global(r.qe - r.qb + 1, read.data() + r.qb, r.te - r.tb + 1, window.data() + r.tb, 5, mat.data(), 5,
                               1, 50, &n_c, &c);
                    std::vector<uint32_t> expected(c, c + n_c);
                    free(c);
                    if (r.qb > 0) expected.insert(expected.begin(), bam_cigar_gen(static_cast<uint32_t>(r.qb), BAM_CSOFT_CLIP));
                    if (r.qe + 1 < len) expected.push_back(bam_cigar_gen(static_cast<uint32_t>(len - r.qe - 1), BAM_CSOFT_CLIP));
                    CHECK(a.cigar == expected);
                }
                if (span_excess > 50) {  // the case that threw
                    ++n_long;
                    CHECK(!bwa_ok);
                    CHECK(!ours);
                } else if (del <= 50) {
                    ++n_short;
                    CHECK(bwa_ok);
                    REQUIRE(ours);
                    CHECK_EQ(a.fpos, static_cast<uint64_t>(at));
                    CHECK_EQ(a.n_gapo, 1);
                    CHECK_EQ(a.n_gape, del - 1);
                    CHECK_EQ(static_cast<int64_t>(bam_cigar2rlen(static_cast<int>(a.cigar.size()), a.cigar.data())), static_cast<int64_t>(len + del));
                }
            }
        }
    }
    CHECK(n_long > 100);
    CHECK(n_short > 200);
}

TEST_CASE("align.pairing.rescue_at_the_first_base") {
    // bwa takes an unmapped end to be at position 0 and so refuses a rescue there; BreWeRY's
    // default mode does not.
    PairEnd e[2];
    e[0].type = EndType::Unique;
    e[0].fpos = 120;
    e[0].reverse = true;
    e[0].mapq = e[0].seq = 37;
    e[0].len = e[0].full_len = e[1].len = e[1].full_len = 50;
    RescueTry tries[2];
    tries[1].found = true;
    tries[1].aln.fpos = 0;
    PairEnd bwa[2] = {e[0], e[1]}, ours[2] = {e[0], e[1]};
    CHECK_EQ(resolve_rescue(bwa, tries), -1);
    CHECK(bwa[1].type == EndType::NoMatch);
    CHECK_EQ(resolve_rescue(ours, tries, false), 1);
    CHECK(ours[1].type == EndType::MateSw);
    CHECK(!ours[1].reverse);
    CHECK_EQ(ours[1].mapq, 29);
    CHECK(ours[0].proper && ours[1].proper);
}

// ---------------------------------------------------------------------------------------
// The molecule-length model (outside --bwa-compat; DESIGN §7.1)
// ---------------------------------------------------------------------------------------

namespace {

constexpr int64_t kChr21 = 46709983;  // l_pac of hg38 chr21

/// An aDNA-like molecule-length distribution: N molecules with log-normal lengths (median 52 bp,
/// sigma 0.35; cth842 has a median of 52 and a 99.9% quantile of 145), 35 to 300 bp, rounded
/// counts. Molecules up to `merge_max` are merged reads, the longer ones pairs.
MoleculeLengthPool adna_pool(double n_molecules, int merge_max) {
    MoleculeLengthPool pool;
    std::vector<double> w(301, 0.0);
    double total = 0.0;
    for (int l = 35; l <= 300; ++l) {
        const double z = std::log(l / 52.0) / 0.35;
        w[static_cast<size_t>(l)] = std::exp(-0.5 * z * z) / l;
        total += w[static_cast<size_t>(l)];
    }
    for (int l = 35; l <= 300; ++l) {
        const auto c = static_cast<uint64_t>(std::llround(n_molecules * w[static_cast<size_t>(l)] / total));
        for (uint64_t k = 0; k < c; ++k) pool.add(l, l <= merge_max);
    }
    return pool;
}

}  // namespace

TEST_CASE("align.pairing.molecule_model_empirical_part") {
    MoleculeLengthPool pool;
    for (int l = 1; l <= 100; ++l) pool.add(l, true);
    pool.add(0, true);       // ignored
    pool.add(100000, true);  // ignored, as infer_isize's inserts of 100,000 or more
    CHECK_EQ(pool.n, uint64_t{100});
    CHECK_EQ(pool.merged_counts.size(), size_t{100});
    const MoleculeLengthModel m(pool, 1e-5, kChr21);
    REQUIRE(m.ok());
    CHECK_EQ(m.merge_limit(), 98);  // the 3rd longest merged read
    CHECK_EQ(m.percentile(25), int64_t{25});
    CHECK_EQ(m.percentile(50), int64_t{50});
    CHECK_EQ(m.percentile(75), int64_t{75});
    CHECK_EQ(m.percentile(99), int64_t{99});
    // K = 80, k_e = 20: x_K = 21, x_e = 81; S(l) = (101 - l) / 100 up to x_e, then geometric with
    // the rate ln(S(21) / S(81)) / 60 = ln 4 / 60.
    CHECK_EQ(m.tail_start(), int64_t{81});
    CHECK(std::fabs(m.tail_rate() - std::log(4.0) / 60.0) < 1e-12);
    for (const int l : {1, 10, 50, 81})
        CHECK(std::fabs(m.log_survival(l) - std::log((101.0 - l) / 100.0)) < 1e-12);
    CHECK(std::fabs(m.log_survival(91) - (std::log(0.2) - 10 * std::log(4.0) / 60.0)) < 1e-12);
    CHECK_EQ(m.log_survival(0), 0.0);
}

TEST_CASE("align.pairing.molecule_model_geometric_tail") {
    // Exponentially decaying lengths (aDNA above the mode): the tail rate is recovered.
    MoleculeLengthPool pool;
    const double p = 0.05;
    for (int l = 30; l < 400; ++l) {
        const auto c = static_cast<uint64_t>(std::llround(1e6 * p * std::pow(1 - p, l - 30)));
        for (uint64_t k = 0; k < c; ++k) pool.add(l, false);
    }
    const MoleculeLengthModel m(pool, 1e-5, kChr21);
    REQUIRE(m.ok());
    CHECK(std::fabs(m.tail_rate() + std::log(1 - p)) < 0.003);
    // A few chimeric inserts move neither the tail nor the bound by much.
    MoleculeLengthPool with = pool;
    for (int k = 0; k < 10; ++k) with.add(50000 + 1000 * k, false);
    const MoleculeLengthModel w(with, 1e-5, kChr21);
    CHECK(std::fabs(w.tail_rate() - m.tail_rate()) < 0.003);
    CHECK(std::llabs(w.bound(100) - m.bound(100)) < 30);
}

TEST_CASE("align.pairing.molecule_model_fallback") {
    // Below 80 samples (K's minimum) there is no model: the tail rate would rest on one gap or tie.
    for (int n = 20; n < 80; ++n) {
        MoleculeLengthPool small;
        for (int k = 0; k < n; ++k) small.add(40 + (k * 37) % 60, k % 7 != 0);
        CHECK(!MoleculeLengthModel(small, 1e-5, kChr21).ok());
    }
    MoleculeLengthPool pool;
    for (int k = 0; k < 79; ++k) pool.add(60 + k % 30, true);
    CHECK(!MoleculeLengthModel(pool, 1e-5, kChr21).ok());
    pool.add(200, false);
    const MoleculeLengthModel m(pool, 1e-5, kChr21);
    CHECK(m.ok());
    CHECK_EQ(m.n_pairs(), uint64_t{1});
    // Without a model, pairs fall back to sampe's no-estimate rule (--max-insert, no penalty).
    PairEnd e[2];
    for (int j = 0; j < 2; ++j) {
        e[j].type = EndType::Unique;
        e[j].hit = 0;
        e[j].mapq = e[j].seq = 37;
        e[j].len = e[j].full_len = 50;
    }
    e[0].fpos = 1000;
    e[1].fpos = 1400;
    e[1].reverse = true;
    const std::vector<MateHit> h0{MateHit{1000, 0, 0, false, 0, 0, 0}};
    const std::vector<MateHit> h1{MateHit{1400, 0, 0, true, 0, 0, 0}};
    PairParams prm;
    prm.max_insert = 400;
    PairEnd a[2] = {e[0], e[1]};
    CHECK_EQ(pair_ends(a, h0, h1, InsertSizeModel{}, prm), -1);  // 450 > --max-insert
    prm.max_insert = 500;
    PairEnd b[2] = {e[0], e[1]};
    CHECK_EQ(pair_ends(b, h0, h1, InsertSizeModel{}, prm), 0);
}

TEST_CASE("align.pairing.molecule_model_threshold") {
    MoleculeLengthPool pairs_only;
    for (int k = 0; k < 80; ++k) pairs_only.add(200 + k, false);
    const MoleculeLengthModel p(pairs_only, 1e-5, kChr21);
    REQUIRE(p.ok());
    CHECK_EQ(p.merge_limit(), 0);
    CHECK_EQ(p.threshold(50, 60), int64_t{60});  // no merged reads: the mates' own length
    MoleculeLengthPool mixed = pairs_only;
    mixed.add(89, true);
    const MoleculeLengthModel m(mixed, 1e-5, kChr21);
    CHECK_EQ(m.merge_limit(), 89);  // fewer than 3 merged reads: the shortest of them
    CHECK_EQ(m.threshold(50, 50), int64_t{90});   // longer than the merge limit
    CHECK_EQ(m.threshold(40, 40), int64_t{80});   // mates that do not overlap cannot be merged
    CHECK_EQ(m.threshold(100, 30), int64_t{100});  // at least the longer mate
}

TEST_CASE("align.pairing.molecule_model_merge_limit_outliers") {
    // 2x50 reads, merged up to 89 bp. One or two outlier merged reads (a read labeled merged that was
    // not, a large deletion) do not raise the merge limit, so T and the bound stay put; the pool is
    // cumulative, so a single maximum would keep T = r1 + r2 for the rest of the input.
    const MoleculeLengthPool pool = adna_pool(1e5, 89);
    const MoleculeLengthModel m(pool, 1e-5, kChr21);
    REQUIRE(m.ok());
    CHECK_EQ(m.merge_limit(), 89);
    const int64_t t = m.threshold(50, 50), b = m.bound(t);
    CHECK_EQ(t, int64_t{90});
    MoleculeLengthPool one = pool;
    one.add(5000, true);
    const MoleculeLengthModel m1(one, 1e-5, kChr21);
    CHECK_EQ(m1.merge_limit(), 89);
    CHECK_EQ(m1.threshold(50, 50), t);
    CHECK(std::llabs(m1.bound(t) - b) <= 10);
    MoleculeLengthPool two = one;
    two.add(97, true);
    const MoleculeLengthModel m2(two, 1e-5, kChr21);
    CHECK_EQ(m2.merge_limit(), 89);
    CHECK_EQ(m2.threshold(50, 50), t);
    // A third one counts: three merged reads beyond 89 bp is a merge limit, not an outlier, at this
    // pool size; the cap r1 + r2 still holds.
    MoleculeLengthPool three = two;
    three.add(95, true);
    const MoleculeLengthModel m3(three, 1e-5, kChr21);
    CHECK_EQ(m3.merge_limit(), 95);
    CHECK_EQ(m3.threshold(50, 50), int64_t{96});
    CHECK_EQ(m3.threshold(40, 40), int64_t{80});
    // m grows with the merged reads: at 3 million merged reads, the 3rd longest is not enough.
    MoleculeLengthPool big;
    for (int k = 0; k < 3000000; ++k) big.add(30 + k % 60, true);  // 30 to 89 bp
    for (const int l : {300, 400, 500}) big.add(l, true);
    CHECK_EQ(MoleculeLengthModel(big, 1e-5, kChr21).merge_limit(), 89);
}

TEST_CASE("align.pairing.molecule_model_tail_floor_and_cap") {
    // A pool of 100 with 79 samples tied at 1,000 bp and 21 at 10 bp: the two order statistics give a
    // rate of ln(100 / 79) / 990, about 2.4e-4 per bp, and the Bayesian bound would be about 1000 +
    // 20 / 2.4e-4, about 85 kb. The floor 1 / x_e and the cap T + 10 x_e keep it within 11 kb.
    MoleculeLengthPool pool;
    for (int k = 0; k < 21; ++k) pool.add(10, false);
    for (int k = 0; k < 79; ++k) pool.add(1000, false);
    const MoleculeLengthModel m(pool, 1e-5, kChr21);
    REQUIRE(m.ok());
    CHECK_EQ(m.tail_start(), int64_t{1000});
    CHECK(m.tail_rate() >= 1.0 / 1000 - 1e-15);
    CHECK(m.bound(m.threshold(50, 50)) <= 50 + 10 * 1000);
    CHECK(m.bound(1000) <= 1000 + 10 * 1000);
    PairEnd anchor, mate;
    anchor.type = EndType::Unique;
    anchor.fpos = 100000;
    anchor.len = anchor.full_len = mate.len = mate.full_len = 50;
    int64_t beg = 0, end = 0;
    rescue_window(anchor, mate, m, 0, 10000000, beg, end);
    CHECK(end - beg <= 10 * 1000 + 50);
    // On aDNA lengths the floor and the cap do not bind (lambda about 0.06 per bp, B - T < 3 x_e).
    const MoleculeLengthModel a(adna_pool(1e5, 139), 1e-5, kChr21);
    REQUIRE(a.ok());
    CHECK(a.tail_rate() > 5.0 / static_cast<double>(a.tail_start()));
    const int64_t ta = a.threshold(75, 75);
    CHECK(a.bound(ta) - ta < 3 * a.tail_start());
}

TEST_CASE("align.pairing.molecule_model_conditional_bound") {
    // 100,000 aDNA molecules. With 2x75 reads leeHom merges up to 139 bp; with 2x125 up to 239 bp,
    // so there are no 2x125 pairs here: three are added, at the lengths of the simulation.
    const MoleculeLengthPool p75 = adna_pool(1e5, 139);
    REQUIRE(p75.n_pairs > 20);
    const MoleculeLengthModel m75(p75, 1e-5, kChr21);
    REQUIRE(m75.ok());
    const int64_t t75 = m75.threshold(75, 75);
    CHECK_EQ(t75, int64_t{140});
    const int64_t b75 = m75.bound(t75);
    int64_t longest = 0;
    for (const auto& [len, c] : p75.counts) longest = len;
    CHECK(b75 > longest);  // every pair of the sample is proper
    CHECK(b75 < 1000);
    // The Bayesian rule at the bound: the conditional tail is below the chimeric prior there, and
    // not one base before.
    const auto cond = [&](const MoleculeLengthModel& m, int64_t l, int64_t t) { return std::exp(m.log_survival(l) - m.log_survival(t)); };
    CHECK(cond(m75, b75, t75) < 1e-5 / kChr21 * static_cast<double>(b75));
    CHECK(cond(m75, b75 - 1, t75) >= 1e-5 / kChr21 * static_cast<double>(b75 - 1));

    MoleculeLengthPool p125 = adna_pool(1e5, 239);
    for (const int l : {252, 269, 277}) p125.add(l, false);
    const MoleculeLengthModel m125(p125, 1e-5, kChr21);
    REQUIRE(m125.ok());
    const int64_t t125 = m125.threshold(125, 125);
    CHECK(t125 > 125 && t125 <= 250);
    CHECK(m125.bound(t125) > 300);
    CHECK(m125.bound(t125) < 1000);

    // bwa's Gaussian on the same samples (as if every molecule were a pair) bounds proper pairs far
    // below the shortest 2x125 pair, and below many 2x75 pairs: the pitfall the condition avoids.
    std::vector<PairSample> all;
    for (const auto& [len, c] : p125.counts)
        for (uint64_t k = 0; k < c; ++k) {
            PairSample s;
            s.pos[0] = 1000000;
            s.pos[1] = 1000000 + static_cast<uint64_t>(len) - 30;
            s.len[0] = s.len[1] = 30;
            s.mapq[0] = s.mapq[1] = 37;
            all.push_back(s);
        }
    const InsertSizeEstimate g = infer_insert_size(all, 1e-5, kChr21);
    REQUIRE(g.ok);
    CHECK(g.model.high_bayesian < 200);

    // --proper-quantile: the bound is that quantile of the conditional distribution.
    const MoleculeLengthModel q(p75, 1e-5, kChr21, 0.99);
    const int64_t bq = q.bound(t75);
    CHECK(cond(q, bq, t75) < 0.01);
    CHECK(cond(q, bq - 1, t75) >= 0.01);
    CHECK(bq < b75);
}

TEST_CASE("align.pairing.molecule_model_penalty") {
    const MoleculeLengthPool pool = adna_pool(1e5, 89);  // 2x50: pairs from 90 bp
    const MoleculeLengthModel m(pool, 1e-5, kChr21);
    REQUIRE(m.ok());
    const int64_t t = m.threshold(50, 50), b = m.bound(t);
    CHECK_EQ(t, int64_t{90});
    // Inserts below the threshold (mates that should have been merged) cost as much as t.
    for (int64_t l = 50; l < t; ++l) CHECK_EQ(m.penalty(l, t), m.penalty(t, t));
    // Two-sided tail: down to the conditional median, then up; zero-ish at the median.
    int64_t argmin = t;
    for (int64_t l = t; l <= b; ++l)
        if (m.penalty(l, t) < m.penalty(argmin, t)) argmin = l;
    for (int64_t l = t; l < argmin; ++l) CHECK(m.penalty(l, t) >= m.penalty(l + 1, t));
    for (int64_t l = argmin; l < b; ++l) CHECK(m.penalty(l, t) <= m.penalty(l + 1, t));
    CHECK(m.penalty(argmin, t) <= 3);  // -4.343 ln(0.5), as bwa's penalty at the mean
    CHECK(m.penalty(b, t) > 90);       // phred of the chimeric prior per base at the bound

    // A stretch without samples just above T (T = M + 1, the first pair a few bp longer): the lower
    // tail counts half a sample there, not zero (which costs about 3,000).
    MoleculeLengthPool sparse;
    for (int k = 0; k < 2000; ++k) sparse.add(30 + k % 60, true);   // merged, 30 to 89 bp
    for (int k = 0; k < 40; ++k) sparse.add(96 + 3 * k, false);     // pairs from 96 bp
    const MoleculeLengthModel s(sparse, 1e-5, kChr21);
    REQUIRE(s.ok());
    const int64_t ts = s.threshold(50, 50);
    CHECK_EQ(ts, int64_t{90});
    REQUIRE(ts <= s.tail_start());
    const int nt = 40;  // samples at or above T
    for (int64_t l = 90; l <= 95; ++l) {
        CHECK_EQ(s.penalty(l, ts), static_cast<int>(-4.343 * std::log(0.5 / nt) + .499));
        CHECK(s.penalty(l, ts) < 30);
    }
    CHECK(s.penalty(96, ts) <= s.penalty(95, ts));
    CHECK_EQ(s.penalty(96, ts), static_cast<int>(-4.343 * std::log(1.0 / nt) + .499));
    // pair_ends: of two placements of the reverse mate, the likelier insert wins; one beyond the
    // bound is not a pair.
    InsertSizeModel ii;
    ii.lengths = std::make_shared<const MoleculeLengthModel>(m);
    PairEnd e[2];
    for (int j = 0; j < 2; ++j) {
        e[j].type = EndType::Repeat;
        e[j].hit = 0;
        e[j].mapq = e[j].seq = 0;
        e[j].len = e[j].full_len = 50;
    }
    e[0].type = EndType::Unique;
    e[0].mapq = e[0].seq = 37;
    e[0].fpos = 100000;
    const uint64_t near = 100000 + static_cast<uint64_t>(argmin) - 50;
    const uint64_t far = 100000 + static_cast<uint64_t>(argmin + 150) - 50;
    e[1].fpos = far;
    e[1].reverse = true;
    const std::vector<MateHit> h0{MateHit{100000, 0, 0, false, 0, 0, 0}};
    const std::vector<MateHit> h1{MateHit{far, 0, 0, true, 0, 0, 0}, MateHit{near, 0, 0, true, 0, 0, 0}};
    PairParams prm;
    PairEnd a[2] = {e[0], e[1]};
    CHECK_EQ(pair_ends(a, h0, h1, ii, prm), 1);
    CHECK(a[0].proper && a[1].proper);
    CHECK_EQ(a[1].fpos, near);
    const uint64_t beyond = 100000 + static_cast<uint64_t>(b + 1) - 50;
    const std::vector<MateHit> h2{MateHit{beyond, 0, 0, true, 0, 0, 0}};
    PairEnd c[2] = {e[0], e[1]};
    c[1].fpos = beyond;
    CHECK_EQ(pair_ends(c, h0, h2, ii, prm), -1);
    CHECK(!c[0].proper);
}

TEST_CASE("align.pairing.molecule_model_rescue_window") {
    const MoleculeLengthModel m(adna_pool(1e5, 89), 1e-5, kChr21);
    REQUIRE(m.ok());
    PairEnd anchor, mate;
    anchor.type = EndType::Unique;
    anchor.fpos = 10000;
    anchor.len = anchor.full_len = 50;
    mate.len = 45;  // -q trimmed
    mate.full_len = 50;
    const int64_t b = m.bound(m.threshold(50, 50));
    int64_t beg = 0, end = 0;
    rescue_window(anchor, mate, m, 0, 1000000, beg, end);
    CHECK_EQ(beg, int64_t{10000 + 50 - 45});  // the shortest molecule: max(full_len)
    CHECK_EQ(end, 10000 + b);
    anchor.reverse = true;
    rescue_window(anchor, mate, m, 0, 1000000, beg, end);
    CHECK_EQ(beg, 10050 - b);
    CHECK_EQ(end, int64_t{10050 - 50 + 45});
    rescue_window(anchor, mate, m, 9900, 10040, beg, end);  // clipped to the contig
    CHECK_EQ(beg, int64_t{9900});
    CHECK_EQ(end, int64_t{10040});
}

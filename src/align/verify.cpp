#include "align/verify.hpp"

#include "align/banded.hpp"
#include "align/refine.hpp"
#include "index/ry_format.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <climits>
#include <utility>

namespace brewery {

namespace {

/// Per-thread work space: verify() is const and may run on several threads at once.
struct Scratch {
    GappedAligner aligner;
    std::vector<uint8_t> fwd_read, window, target;
};

Scratch& scratch() {
    thread_local Scratch s;
    return s;
}

void reverse_complement(const uint8_t* in, size_t n, std::vector<uint8_t>& out) {
    out.resize(n);
    for (size_t k = 0; k < n; ++k) {
        const uint8_t c = in[n - 1 - k];
        out[k] = c > 3 ? c : static_cast<uint8_t>(3 - c);
    }
}

constexpr uint64_t kLoLanes = 0x5555555555555555ULL;  ///< the low bit of every 2-bit base

struct AcceptRule {
    int max_diff;
    int ry_max_diff;
    const DamageRule& damage;
    int win_diff = INT_MAX;  ///< only alignments with dna_diffs <= win_diff (Verifier::verify_in_window)
};

/// The positional dmg_score (and, with_tail, dmg_tail) of an ungapped packed comparison (DESIGN
/// §5.6): the damage and site lanes are recomputed word by word; `read` is the read in read
/// orientation (the base that decides a site's substitution type).
void packed_positional(const Reference& ref, int64_t pos, const PackedRead& r, bool reverse, const DamageProfile& prof,
                       const uint8_t* read, bool with_tail, DiffCounts& d) {
    thread_local std::vector<double> p;
    p.clear();
    int score = 0;
    const int len = r.len;
    const std::vector<uint64_t>& bases = r.bases[reverse];
    const std::vector<uint64_t>& n_lanes = r.n_lanes[reverse];
    for (size_t w = 0; w < bases.size(); ++w) {
        const int left = len - static_cast<int>(32 * w);
        const uint64_t lanes = left >= 32 ? kLoLanes : kLoLanes & ~(~uint64_t{0} >> (2 * left));
        const uint64_t t = ref.word32(pos + static_cast<int64_t>(32 * w));
        const uint64_t x = t ^ bases[w];
        const uint64_t ok = lanes & ~(n_lanes[w] & lanes);
        const uint64_t cg = (t ^ t >> 1) & kLoLanes;
        const uint64_t dmg = ~x & (x >> 1) & ok & cg;
        const uint64_t sites = with_tail ? cg & ~x & ok : dmg;
        // Lane bit 62 - 2j is base j of the word, forward offset 32 w + j: walk high bits first.
        for (uint64_t bits = sites; bits; ) {
            const int bp = 63 - __builtin_clzll(bits);
            bits &= ~(uint64_t{1} << bp);
            const int kf = static_cast<int>(32 * w) + (62 - bp) / 2;
            const int i = reverse ? len - 1 - kf : kf;
            const uint8_t b = read[i];
            if ((dmg >> bp) & 1) score += prof.cost(i, b);
            if (with_tail) p.push_back(prof.delta(i, b));
        }
    }
    d.dmg_score = score;
    if (with_tail) {
        if (reverse) std::reverse(p.begin(), p.end());
        d.dmg_tail = poisson_binomial_tail(p.data(), static_cast<int>(p.size()), d.n_damage);
    }
}

bool verify_candidate(const Reference& ref, const VerifyParams& p, int pad, const uint8_t* read, const PackedRead* packed,
                      int len, uint64_t sa_pos, int n_ins, int n_del, bool gapped, const AcceptRule* rule, DnaAln& out,
                      GappedRejects* rejects = nullptr) {
    const ScoringParams& sp = p.scoring;
    if (len <= 0) return false;
    const int64_t ry_len = static_cast<int64_t>(len) + n_del - n_ins;
    if (ry_len <= 0) return false;
    int64_t ry_pos = 0;
    bool reverse = false;
    if (!ref.sa_to_fwd(sa_pos, ry_len, ry_pos, reverse)) return false;  // spans the F|rc(F) junction
    if (!ref.within_one_contig(ry_pos, ry_len)) return false;             // hangs off a contig end
    const int tid = ref.tid_of(ry_pos);
    const int64_t contig_beg = ref.offset(tid);
    const int64_t contig_end = contig_beg + ref.seqs()[static_cast<size_t>(tid)].length;

    DnaAln a;
    a.tid = tid;
    a.reverse = reverse;
    // The positional model applies with an accepting rule that carries the read's profile.
    const DamageProfile* prof =
        rule && !sp.bwa_compat && rule->damage.positional() ? &rule->damage.profile() : nullptr;
    if (packed && !p.with_md && !gapped && ry_len == len) {
        a.diffs = count_ungapped_packed(ref, ry_pos, *packed, reverse);
        if (prof) {
            const bool with_tail = rule_b_needs_tail(a.diffs, rule->max_diff, rule->damage, sp, rule->ry_max_diff);
            if (a.diffs.n_damage > 0 || with_tail)
                packed_positional(ref, ry_pos, *packed, reverse, *prof, read, with_tail, a.diffs);
            else
                a.diffs.dmg_score = 0;
        }
        if (rule && !accept(a.diffs, rule->max_diff, rule->damage, sp, rule->ry_max_diff)) return false;
        a.fwd_pos = a.aln_pos = ry_pos;
        a.ref_len = a.aln_len = len;
        a.pos = a.fwd_pos - contig_beg;
        a.score = dna_score(a.diffs, sp);
        a.n_diff = dna_diffs(a.diffs, sp);
        out = std::move(a);  // without MD: fill_md() counts the N-hole bases too
        return true;
    }

    Scratch& s = scratch();
    const uint8_t* fwd_read = read;
    if (reverse) {
        reverse_complement(read, static_cast<size_t>(len), s.fwd_read);
        fwd_read = s.fwd_read.data();
    }
    // An ungapped comparison is only meaningful for an ungapped span.
    if (!gapped && ry_len == len) {
        s.window.resize(static_cast<size_t>(len));
        ref.fetch(ry_pos, ry_pos + len, s.window.data());
        a.fwd_pos = a.aln_pos = ry_pos;
        a.ref_len = a.aln_len = len;
        a.diffs = count_ungapped(fwd_read, len, s.window.data(), prof, reverse);
        if (rule && !accept(a.diffs, rule->max_diff, rule->damage, sp, rule->ry_max_diff)) return false;
        if (p.with_md) compute_md_nm(a.cigar, fwd_read, len, s.window.data(), a.md, a.nm);
    } else {
        // The alignment keeps the RY path's leftmost forward position (the locus): the DP pins
        // the read's 5' end on the forward strand and its 3' end on the reverse strand.
        const int64_t win_beg = ry_pos;
        const int64_t win_end = std::min(contig_end, ry_pos + ry_len + pad);
        if (rule && rejects && rejects->covers(reverse, win_beg, win_end)) return false;
        const auto win_len = static_cast<size_t>(win_end - win_beg);
        s.window.resize(win_len);
        ref.fetch(win_beg, win_end, s.window.data());

        // The DP runs in read order against the reference on the read's strand.
        GappedProblem pb;
        pb.read = read;
        pb.len = len;
        pb.tlen = static_cast<int>(win_len);
        pb.reverse = reverse;
        pb.pin_beg = !reverse;
        pb.pin_end = reverse;
        pb.damage = prof;
        if (reverse) {
            reverse_complement(s.window.data(), win_len, s.target);
            pb.target = s.target.data();
            pb.anchor_end = static_cast<int>(win_end - ry_pos);
        } else {
            pb.target = s.window.data();
            pb.anchor_end = static_cast<int>(ry_pos + ry_len - win_beg);
        }
        GapRules rules;
        rules.max_gapo = p.max_gapo;
        rules.max_gape = p.max_gape;
        rules.indel_end_skip = p.indel_end_skip;
        rules.log_gap = p.log_gap;

        GappedAln g;
        const bool ok = rule ? s.aligner.align_accepted(pb, rules, sp, rule->max_diff, rule->ry_max_diff, rule->damage, g, rule->win_diff)
                             : s.aligner.align(pb, rules, sp, g);
        if (!ok) {
            if (rule && rejects) rejects->add(reverse, win_beg, win_end);
            return false;
        }
        a.fwd_pos = a.aln_pos = reverse ? win_end - g.tend : win_beg + g.tbeg;
        a.ref_len = a.aln_len = g.tend - g.tbeg;
        a.diffs = g.diffs;
        if (g.diffs.n_gapo > 0) {
            const uint8_t* span = s.window.data() + (a.fwd_pos - win_beg);
            if (p.refine_like_bwa) {
                int64_t shift = 0;
                a.cigar = refine_gapped_like_bwa(fwd_read, len, span, static_cast<int>(a.ref_len), shift);
                a.fwd_pos += shift;
                a.ref_len = bam_cigar2rlen(static_cast<int>(a.cigar.size()), a.cigar.data());
            } else {
                a.cigar = cigar_from_ops(g.ops, reverse);
                left_align_gaps(a.cigar, fwd_read, span, prof == nullptr);
            }
        }
        if (p.with_md) compute_md_nm(a.cigar, fwd_read, len, s.window.data() + (a.fwd_pos - win_beg), a.md, a.nm);
    }
    a.pos = a.fwd_pos - contig_beg;
    a.score = dna_score(a.diffs, sp);
    a.n_diff = dna_diffs(a.diffs, sp);
    if (p.with_md) a.n_ambiguous = ref.count_ambiguous(a.fwd_pos, a.ref_len);
    out = std::move(a);
    return true;
}

}  // namespace

VerifyWork thread_verify_work() {
    const GappedAligner& a = scratch().aligner;
    return VerifyWork{a.work_cells(), a.work_labels()};
}

void PackedRead::assign(const uint8_t* read, int n) {
    len = n;
    const size_t n_words = (static_cast<size_t>(n) + 31) / 32;
    for (int o = 0; o < 2; ++o) {
        bases[o].assign(n_words, 0);
        n_lanes[o].assign(n_words, 0);
        for (int j = 0; j < n; ++j) {
            const uint8_t c = o == 0 ? read[j] : read[n - 1 - j];
            const auto w = static_cast<size_t>(j) / 32;
            const int shift = 62 - 2 * (j % 32);
            if (c > 3)
                n_lanes[o][w] |= uint64_t{1} << shift;
            else
                bases[o][w] |= static_cast<uint64_t>(o == 0 ? c : 3 - c) << shift;
        }
    }
}

DiffCounts count_ungapped_packed(const Reference& ref, int64_t pos, const PackedRead& r, bool reverse) {
    const std::vector<uint64_t>& bases = r.bases[reverse];
    const std::vector<uint64_t>& n_lanes = r.n_lanes[reverse];
    uint64_t n_tv = 0, n_ti = 0, n_dmg = 0, n_able = 0, n_n = 0;
    for (size_t w = 0; w < bases.size(); ++w) {
        const int left = r.len - static_cast<int>(32 * w);
        const uint64_t lanes = left >= 32 ? kLoLanes : kLoLanes & ~(~uint64_t{0} >> (2 * left));
        const uint64_t t = ref.word32(pos + static_cast<int64_t>(32 * w));
        const uint64_t x = t ^ bases[w];
        const uint64_t nl = n_lanes[w] & lanes, ok = lanes & ~nl;
        const uint64_t dl = x & ok;                       // transversion: the RY class differs
        const uint64_t ti = ~x & (x >> 1) & ok;           // transition
        const uint64_t cg = (t ^ t >> 1) & kLoLanes;      // reference C or G
        n_tv += ryfmt::popcount64(dl);
        n_ti += ryfmt::popcount64(ti & ~cg);              // ref A->G, T->C
        n_dmg += ryfmt::popcount64(ti & cg);              // ref C->T, G->A
        n_able += ryfmt::popcount64(cg & ~x & ok);
        n_n += ryfmt::popcount64(nl);
    }
    DiffCounts d;
    d.n_tv = static_cast<int>(n_tv + n_n);
    d.n_mm_other = static_cast<int>(n_tv + n_n + n_ti);
    d.n_damage = static_cast<int>(n_dmg);
    d.n_damageable = static_cast<int>(n_able);
    return d;
}

Verifier::Verifier(const Reference& ref, const VerifyParams& p) : ref_(ref), p_(p) {}

int Verifier::window_pad() const { return p_.max_gapo > 0 ? p_.max_gapo + std::max(p_.max_gape, 0) : 0; }

bool Verifier::verify(const uint8_t* read, int len, uint64_t sa_pos, int n_ins, int n_del, bool gapped,
                      DnaAln& out) const {
    return verify_candidate(ref_, p_, window_pad(), read, nullptr, len, sa_pos, n_ins, n_del, gapped, nullptr, out);
}

bool Verifier::verify(const uint8_t* read, int len, uint64_t sa_pos, int n_ins, int n_del, bool gapped,
                      int max_diff, int ry_max_diff, const DamageRule& damage, DnaAln& out) const {
    const AcceptRule rule{max_diff, ry_max_diff, damage};
    return verify_candidate(ref_, p_, window_pad(), read, nullptr, len, sa_pos, n_ins, n_del, gapped, &rule, out);
}

bool Verifier::verify(const uint8_t* read, const PackedRead& packed, int len, uint64_t sa_pos, int n_ins, int n_del,
                      bool gapped, int max_diff, int ry_max_diff, const DamageRule& damage, DnaAln& out,
                      GappedRejects* rejects) const {
    const AcceptRule rule{max_diff, ry_max_diff, damage};
    return verify_candidate(ref_, p_, window_pad(), read, &packed, len, sa_pos, n_ins, n_del, gapped, &rule, out,
                            rejects);
}

bool Verifier::verify_in_window(const uint8_t* read, int len, uint64_t sa_pos, int n_ins, int n_del, int max_diff,
                                int ry_max_diff, const DamageRule& damage, int win_diff, DnaAln& out) const {
    const AcceptRule rule{max_diff, ry_max_diff, damage, win_diff};
    return verify_candidate(ref_, p_, window_pad(), read, nullptr, len, sa_pos, n_ins, n_del, true, &rule, out);
}

void Verifier::fill_md(const uint8_t* read, int len, DnaAln& a) const {
    Scratch& s = scratch();
    const uint8_t* fwd_read = read;
    if (a.reverse) {
        reverse_complement(read, static_cast<size_t>(len), s.fwd_read);
        fwd_read = s.fwd_read.data();
    }
    const int64_t ref_len = a.cigar.empty() ? len : a.ref_len;
    s.window.resize(static_cast<size_t>(ref_len));
    ref_.fetch(a.fwd_pos, a.fwd_pos + ref_len, s.window.data());
    compute_md_nm(a.cigar, fwd_read, len, s.window.data(), a.md, a.nm);
    a.n_ambiguous = ref_.count_ambiguous(a.fwd_pos, a.ref_len);
}

int compare_gap_placement(const DnaAln& a, const DnaAln& b, int len) {
    const auto rank = [rev = a.reverse](uint32_t op) {
        if (op == BAM_CSOFT_CLIP) return 0;
        if (op == BAM_CDEL) return rev ? 1 : 2;
        if (op == BAM_CINS) return rev ? 2 : 3;
        return rev ? 3 : 1;
    };
    // One op run at a time, from the 3' end; an empty CIGAR is <len>M.
    struct Cursor {
        const std::vector<uint32_t>& cigar;
        bool rev;
        uint32_t full;
        size_t next = 0;
        uint32_t op = 0, left = 0;
        bool advance() {
            while (left == 0) {
                if (cigar.empty()) {
                    if (next++ > 0) return false;
                    op = BAM_CMATCH;
                    left = full;
                    continue;
                }
                if (next == cigar.size()) return false;
                const uint32_t c = cigar[rev ? next : cigar.size() - 1 - next];
                ++next;
                op = bam_cigar_op(c);
                left = bam_cigar_oplen(c);
            }
            return true;
        }
    };
    Cursor x{a.cigar, a.reverse, static_cast<uint32_t>(len)}, y{b.cigar, b.reverse, static_cast<uint32_t>(len)};
    for (;;) {
        const bool more_x = x.advance(), more_y = y.advance();
        if (!more_x || !more_y) return more_x == more_y ? 0 : more_x ? 1 : -1;
        if (x.op != y.op) return rank(x.op) < rank(y.op) ? -1 : 1;
        const uint32_t step = std::min(x.left, y.left);
        x.left -= step;
        y.left -= step;
    }
}

bool better_representative(const DnaAln& a, const DnaAln& b, int len) {
    if (a.score != b.score) return a.score < b.score;
    if (a.n_diff != b.n_diff) return a.n_diff < b.n_diff;
    const int all_a = a.diffs.mismatches() + a.diffs.gap_bases(), all_b = b.diffs.mismatches() + b.diffs.gap_bases();
    if (all_a != all_b) return all_a < all_b;
    if (a.diffs.n_gapo != b.diffs.n_gapo) return a.diffs.n_gapo < b.diffs.n_gapo;
    if (a.diffs.n_gape != b.diffs.n_gape) return a.diffs.n_gape < b.diffs.n_gape;
    if (a.diffs.n_damageable != b.diffs.n_damageable) return a.diffs.n_damageable > b.diffs.n_damageable;
    if (const int c = compare_gap_placement(a, b, len)) return c < 0;
    // Equal CIGARs (the gap placement compares every op run) at one position are one alignment.
    return a.pos < b.pos;
}

}  // namespace brewery

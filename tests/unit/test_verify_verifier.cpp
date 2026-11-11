// Verifier against a small bwa-format reference written by the test.
#include "align/verify.hpp"

#include "align/banded.hpp"
#include "test.hpp"
#include "verify_test_util.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <random>

using namespace brewery;
using namespace verify_test;

namespace {

std::string random_seq(std::mt19937& rng, size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[rng() & 3];
    return s;
}

/// Three contigs: c0 random, c1 with a homopolymer run at 50 and an N hole at [100, 115),
/// c2 random.
struct Fixture {
    brewery_test::TempDir dir;
    std::vector<uint8_t> f;
    std::unique_ptr<Reference> ref;
    int64_t l_pac = 0;

    Fixture() {
        std::mt19937 rng(42);
        std::string c1 = random_seq(rng, 200);
        c1.replace(50, 13, "GTCAAAAAAGTCC");
        c1.replace(100, 15, std::string(15, 'N'));
        const std::string prefix = dir.file("ref.fa");
        f = write_bwa_reference(prefix, {{"c0", random_seq(rng, 300)}, {"c1", c1}, {"c2", random_seq(rng, 150)}});
        ref = std::make_unique<Reference>(prefix);
        l_pac = ref->l_pac();
    }

    std::vector<uint8_t> segment(int64_t beg, int64_t end) const {
        return std::vector<uint8_t>(f.begin() + beg, f.begin() + end);
    }
    /// SA value of a hit of S = revcomp(read) covering F[fwd_pos, fwd_pos + ref_len) (spec §1.6).
    uint64_t sa_of(int64_t fwd_pos, int64_t ref_len, bool reverse) const {
        return static_cast<uint64_t>(reverse ? fwd_pos : 2 * l_pac - fwd_pos - ref_len);
    }
};

VerifyParams default_params() {
    VerifyParams p;
    p.max_gapo = 2;
    p.max_gape = 6;
    return p;
}

std::vector<uint32_t> cigar(std::initializer_list<std::pair<int, char>> ops) {
    std::vector<uint32_t> c;
    for (const auto& [n, op] : ops)
        c.push_back(bam_cigar_gen(static_cast<uint32_t>(n), op == 'M' ? BAM_CMATCH : op == 'I' ? BAM_CINS : BAM_CDEL));
    return c;
}

int count_gc(const std::vector<uint8_t>& v) {
    int n = 0;
    for (const uint8_t c : v) n += c == 1 || c == 2;
    return n;
}

}  // namespace

TEST_CASE("align.verify.verifier_exact_both_strands") {
    const Fixture fx;
    const Verifier v(*fx.ref, default_params());
    const int64_t x = fx.ref->offset(1) + 20;
    const auto seg = fx.segment(x, x + 40);
    for (const bool reverse : {false, true}) {
        const auto read = reverse ? revcomp(seg) : seg;
        DnaAln a;
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 40, reverse), 0, 0, false, a));
        CHECK_EQ(a.tid, 1);
        CHECK_EQ(a.pos, 20);
        CHECK_EQ(a.fwd_pos, x);
        CHECK_EQ(a.reverse, reverse);
        CHECK_EQ(a.ref_len, 40);
        CHECK(a.cigar.empty());
        CHECK_EQ(a.md, std::string("40"));
        CHECK_EQ(a.nm, 0);
        CHECK_EQ(a.score, 0);
        CHECK_EQ(a.n_diff, 0);
        CHECK_EQ(a.diffs.mismatches(), 0);
        CHECK_EQ(a.diffs.n_damageable, count_gc(seg));
        CHECK_EQ(a.n_ambiguous, 0);
        // The DP path finds the same alignment.
        DnaAln g;
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 40, reverse), 0, 0, true, g));
        CHECK_EQ(g.fwd_pos, x);
        CHECK(g.cigar.empty());
        CHECK_EQ(g.md, a.md);
        CHECK(g.diffs == a.diffs);
    }
}

TEST_CASE("align.verify.verifier_damage_reference_orientation") {
    const Fixture fx;
    const Verifier v(*fx.ref, default_params());
    const int64_t x = 37;
    const auto seg = fx.segment(x, x + 50);
    // Forward read: ref C -> T and G -> A are damage; ref T -> C and A -> G are not.
    {
        auto read = seg;
        int dmg = 0, other = 0;
        for (size_t k = 0; k < read.size(); ++k) {
            if (k % 3 != 0) continue;
            if (read[k] == 1) read[k] = 3, ++dmg;
            else if (read[k] == 2) read[k] = 0, ++dmg;
            else if (read[k] == 3 && other < 2) read[k] = 1, ++other;
        }
        DnaAln a;
        REQUIRE(v.verify(read.data(), 50, fx.sa_of(x, 50, false), 0, 0, false, a));
        CHECK_EQ(a.diffs.n_damage, dmg);
        CHECK_EQ(a.diffs.n_mm_other, other);
        CHECK_EQ(a.diffs.n_damageable, count_gc(seg) );
        CHECK_EQ(a.nm, dmg + other);
        CHECK_EQ(a.score, 5 * dmg + 30 * other);
        CHECK_EQ(a.n_diff, other);
    }
    // Reverse-strand read: C -> T in read orientation is G -> A on the forward strand.
    {
        auto read = revcomp(seg);
        int dmg = 0, other = 0;
        for (size_t k = 0; k < 20; ++k) {
            if (read[k] == 1) read[k] = 3, ++dmg;               // C -> T (5' damage)
            else if (read[k] == 3 && other == 0) read[k] = 1, ++other;  // T -> C: not damage
        }
        read[49] = 4;  // read N: a non-damage mismatch
        ++other;
        DnaAln a;
        REQUIRE(v.verify(read.data(), 50, fx.sa_of(x, 50, true), 0, 0, false, a));
        CHECK(a.reverse);
        CHECK_EQ(a.diffs.n_damage, dmg);
        CHECK_EQ(a.diffs.n_mm_other, other);
        CHECK_EQ(a.nm, dmg + other);
        // MD is in forward orientation: the read's 5' end is at the right; read N at the left.
        const auto fwd_read = revcomp(read);
        std::string md;
        int nm = 0;
        compute_md_nm({}, fwd_read.data(), 50, seg.data(), md, nm);
        CHECK_EQ(a.md, md);
        CHECK_EQ(a.md.substr(0, 2), std::string("0") + "ACGT"[seg[0]]);
    }
}

TEST_CASE("align.verify.verifier_rejects_junction_and_contig_ends") {
    const Fixture fx;
    const Verifier v(*fx.ref, default_params());
    const auto read = fx.segment(0, 20);
    DnaAln a;
    // S matched F[l_pac-10, l_pac+10): spans the F|rc(F) junction.
    CHECK(!v.verify(read.data(), 20, static_cast<uint64_t>(fx.l_pac - 10), 0, 0, false, a));
    CHECK(!v.verify(read.data(), 20, static_cast<uint64_t>(fx.l_pac - 10), 0, 0, true, a));
    // Hanging over the c0|c1 boundary, both strands and both paths.
    const int64_t x = fx.ref->offset(1) - 10;
    const auto seg = fx.segment(x, x + 20);
    for (const bool reverse : {false, true}) {
        const auto r = reverse ? revcomp(seg) : seg;
        CHECK(!v.verify(r.data(), 20, fx.sa_of(x, 20, reverse), 0, 0, false, a));
        CHECK(!v.verify(r.data(), 20, fx.sa_of(x, 20, reverse), 0, 0, true, a));
    }
    // Last bases of the last contig, and of c0: still inside.
    const int64_t end = fx.l_pac - 20;
    const auto last = fx.segment(end, fx.l_pac);
    CHECK(v.verify(last.data(), 20, fx.sa_of(end, 20, false), 0, 0, true, a));
    CHECK_EQ(a.tid, 2);
    CHECK_EQ(a.pos, 130);
    const auto c0_end = fx.segment(280, 300);
    CHECK(v.verify(c0_end.data(), 20, fx.sa_of(280, 20, true), 0, 0, true, a));
    CHECK_EQ(a.tid, 0);
    CHECK_EQ(a.pos, 280);
    CHECK(!v.verify(read.data(), 0, 5, 0, 0, false, a));
}

TEST_CASE("align.verify.verifier_reference_holes") {
    const Fixture fx;
    const Verifier v(*fx.ref, default_params());
    const int64_t x = fx.ref->offset(1) + 90;  // the hole is c1:[100, 115)
    const auto seg = fx.segment(x, x + 40);
    DnaAln a;
    REQUIRE(v.verify(seg.data(), 40, fx.sa_of(x, 40, false), 0, 0, false, a));
    CHECK_EQ(a.n_ambiguous, 15);
    CHECK_EQ(a.nm, 0);  // hole bases keep the random codes of the .pac, as in bwa
    REQUIRE(v.verify(seg.data(), 30, fx.sa_of(x + 10, 30, true), 0, 0, false, a));
    CHECK_EQ(a.n_ambiguous, 15);
}

TEST_CASE("align.verify.verifier_gapped_both_strands") {
    const Fixture fx;
    const Verifier v(*fx.ref, default_params());
    // A 2-bp deletion after 20 read bases, where the deleted bases cannot move left.
    int64_t x = 10;
    while (fx.f[static_cast<size_t>(x + 19)] == fx.f[static_cast<size_t>(x + 21)]) ++x;
    auto fwd_read = fx.segment(x, x + 20);
    const auto tail = fx.segment(x + 22, x + 42);
    fwd_read.insert(fwd_read.end(), tail.begin(), tail.end());
    const std::string deleted = letters(fx.segment(x + 20, x + 22));
    for (const bool reverse : {false, true}) {
        const auto read = reverse ? revcomp(fwd_read) : fwd_read;
        DnaAln a;
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 42, reverse), 0, 2, true, a));
        CHECK_EQ(a.reverse, reverse);
        CHECK_EQ(a.fwd_pos, x);
        CHECK_EQ(a.pos, x);
        CHECK_EQ(a.ref_len, 42);
        CHECK(a.cigar == cigar({{20, 'M'}, {2, 'D'}, {20, 'M'}}));
        CHECK_EQ(a.md, "20^" + deleted + "20");
        CHECK_EQ(a.nm, 2);
        CHECK_EQ(a.diffs.n_gapo, 1);
        CHECK_EQ(a.diffs.n_gape, 1);
        CHECK_EQ(a.score, 150);
        CHECK_EQ(a.n_diff, 2);
        // An RY path of the same locus whose right end is 1 base off (other gap counts) still
        // lands on it.
        DnaAln b;
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 41, reverse), 0, 1, true, b));
        CHECK_EQ(b.fwd_pos, x);
        CHECK_EQ(b.aln_pos, x);
        CHECK(b.cigar == a.cigar);
        // A path one base to the right is another locus: it is verified there and not merged
        // into the better alignment at x.
        DnaAln c;
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x + 1, 41, reverse), 0, 1, true, c));
        CHECK_EQ(c.aln_pos, x + 1);
        CHECK(c.score > a.score);
    }
}

TEST_CASE("align.verify.verifier_left_aligns_indels") {
    const Fixture fx;
    const Verifier v(*fx.ref, default_params());
    const int64_t run = fx.ref->offset(1) + 53;  // c1:[53, 59) = AAAAAA
    for (int k = 0; k < 6; ++k) CHECK_EQ(fx.f[static_cast<size_t>(run + k)], 0);
    const int64_t x = run - 15;
    // Deletion of one A of the run, and insertion of one more A.
    auto del = fx.segment(x, run);
    auto rest = fx.segment(run + 1, x + 41);
    del.insert(del.end(), rest.begin(), rest.end());
    auto ins = fx.segment(x, run);
    ins.push_back(0);
    rest = fx.segment(run, x + 39);
    ins.insert(ins.end(), rest.begin(), rest.end());
    REQUIRE(del.size() == 40u);
    REQUIRE(ins.size() == 40u);
    for (const bool reverse : {false, true}) {
        DnaAln a;
        const auto rd = reverse ? revcomp(del) : del;
        REQUIRE(v.verify(rd.data(), 40, fx.sa_of(x, 41, reverse), 0, 1, true, a));
        CHECK_EQ(a.fwd_pos, x);
        CHECK(a.cigar == cigar({{15, 'M'}, {1, 'D'}, {25, 'M'}}));
        CHECK_EQ(a.md, std::string("15^A25"));
        const auto ri = reverse ? revcomp(ins) : ins;
        REQUIRE(v.verify(ri.data(), 40, fx.sa_of(x, 39, reverse), 1, 0, true, a));
        CHECK_EQ(a.fwd_pos, x);
        CHECK(a.cigar == cigar({{15, 'M'}, {1, 'I'}, {24, 'M'}}));
        CHECK_EQ(a.md, std::string("39"));
        CHECK_EQ(a.nm, 1);
    }
}

TEST_CASE("align.verify.verifier_left_aligns_past_end_skip") {
    // bwa's search may not place a gap within -i of the read ends, but its CIGAR (ksw_global)
    // has the gap at the leftmost equivalent position regardless, and so does the verifier's.
    // On the reverse strand the read's 3' end is on the left, where a deletion needs 6 read
    // bases after it (in read order) and an insertion 5: a deletion of one A of a run that
    // starts 5 bases into a 25-bp read is searched at 6M1D19M and written 5M1D20M; likewise
    // an insertion at 5M1I19M is written 4M1I20M. Every ungapped alternative costs more.
    brewery_test::TempDir dir;
    const std::string pre = "TGCATGAT", run = "AAAAAA", s = "TCGATGCTCAGTCGAT", post = "GCATCGTA";
    const std::string prefix = dir.file("ref.fa");
    const auto f = write_bwa_reference(prefix, {{"del", pre + "CGTGC" + run + s + post}, {"ins", pre + "CGTG" + run + s + post}});
    const Reference ref(prefix);
    const auto fwd_del = codes("CGTGC" + run.substr(1) + s.substr(0, 15));
    const auto fwd_ins = codes("CGTG" + run + "A" + s.substr(0, 14));
    REQUIRE(fwd_del.size() == 25u);
    REQUIRE(fwd_ins.size() == 25u);
    const int64_t x_del = 8, x_ins = ref.offset(1) + 8;
    const auto sa_of = [&](int64_t pos, int64_t ref_len, bool reverse) {
        return static_cast<uint64_t>(reverse ? pos : 2 * ref.l_pac() - pos - ref_len);
    };
    for (const bool compat : {false, true}) {
        VerifyParams p = default_params();
        if (compat) {
            p.scoring.bwa_compat = true;
            p.scoring.s_dmg = p.scoring.s_mm;
        }
        const Verifier v(ref, p);
        for (const bool reverse : {false, true}) {
            DnaAln a;
            const auto rd = reverse ? revcomp(fwd_del) : fwd_del;
            REQUIRE(v.verify(rd.data(), 25, sa_of(x_del, 26, reverse), 0, 1, true, a));
            CHECK_EQ(a.fwd_pos, x_del);
            CHECK(a.cigar == cigar({{5, 'M'}, {1, 'D'}, {20, 'M'}}));
            CHECK_EQ(a.md, std::string("5^A20"));
            CHECK_EQ(a.diffs.n_gapo, 1);
            CHECK_EQ(a.diffs.mismatches(), 0);
            CHECK_EQ(a.score, 110);
            const auto ri = reverse ? revcomp(fwd_ins) : fwd_ins;
            REQUIRE(v.verify(ri.data(), 25, sa_of(x_ins, 24, reverse), 1, 0, true, a));
            CHECK_EQ(a.fwd_pos, x_ins);
            CHECK_EQ(a.pos, 8);
            CHECK(a.cigar == cigar({{4, 'M'}, {1, 'I'}, {20, 'M'}}));
            CHECK_EQ(a.md, std::string("24"));
            CHECK_EQ(a.nm, 1);
            CHECK_EQ(a.score, 110);
        }
    }
    // The search-order placement the CIGAR was shifted from.
    GappedAligner aligner;
    const auto rd = revcomp(fwd_del);
    std::vector<uint8_t> target(f.begin() + x_del, f.begin() + x_del + 26);
    target = revcomp(target);
    GappedProblem pb;
    pb.read = rd.data();
    pb.len = 25;
    pb.target = target.data();
    pb.tlen = 26;
    pb.reverse = true;
    pb.anchor_end = 26;
    GapRules rules;
    rules.max_gapo = 2;
    GappedAln g;
    REQUIRE(aligner.align(pb, rules, default_params().scoring, g));
    CHECK(cigar_from_ops(g.ops, true) == cigar({{6, 'M'}, {1, 'D'}, {19, 'M'}}));
}

TEST_CASE("align.verify.verifier_accept_overload") {
    const Fixture fx;
    VerifyParams p = default_params();
    const DamageBudget budget(0.3, 0.01, 256);
    {
        const Verifier v(*fx.ref, p);
        // Ungapped: the same alignment when accepted, nothing when rejected.
        const int64_t x = 120;
        auto read = fx.segment(x, x + 40);
        DnaAln a, b;
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 40, false), 0, 0, false, a));
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 40, false), 0, 0, false, 3, 3, budget, b));
        CHECK(a.diffs == b.diffs);
        CHECK_EQ(a.md, b.md);
        for (int k = 0; k < 4; ++k) read[static_cast<size_t>(5 + 9 * k)] ^= 1;  // 4 transversions
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 40, false), 0, 0, false, a));
        CHECK_EQ(a.diffs.n_mm_other, 4);
        CHECK(!v.verify(read.data(), 40, fx.sa_of(x, 40, false), 0, 0, false, 3, 3, budget, b));
        CHECK(v.verify(read.data(), 40, fx.sa_of(x, 40, false), 0, 0, false, 4, 4, budget, b));
    }
    // Gapped, bwa_compat: a 2-bp deletion 7 bases from the 3' end (150) against the
    // ungapped alignment with 4 mismatches over the shifted tail (120, 4 > max_diff 3).
    // The plain verifier returns the latter; the accept-aware one rescues the gap.
    p.scoring.s_dmg = p.scoring.s_mm;
    p.scoring.bwa_compat = true;
    const Verifier v(*fx.ref, p);
    int rescued = 0;
    for (int64_t x = 0; x + 42 <= 300; ++x) {
        auto read = fx.segment(x, x + 33);
        const auto tail = fx.segment(x + 35, x + 42);
        read.insert(read.end(), tail.begin(), tail.end());
        DnaAln plain, acc;
        if (!v.verify(read.data(), 40, fx.sa_of(x, 42, false), 0, 2, true, plain)) continue;
        if (plain.score >= 150 || accept(plain.diffs, 3, budget, p.scoring)) continue;
        REQUIRE(v.verify(read.data(), 40, fx.sa_of(x, 42, false), 0, 2, true, 3, 3, budget, acc));
        CHECK(accept(acc.diffs, 3, budget, p.scoring));
        CHECK_EQ(acc.score, 150);
        CHECK_EQ(acc.fwd_pos, x);
        CHECK_EQ(acc.diffs.gap_bases(), 2);
        ++rescued;
    }
    CHECK(rescued > 0);
}

TEST_CASE("align.verify.packed_ungapped_and_lazy_md") {
    // count_ungapped_packed against count_ungapped at every position of both strands, reads of
    // 1-100 bases (word boundaries) with damage, other substitutions and Ns; the packed verify
    // overload without MD against the plain one, and fill_md() against its MD/NM.
    const Fixture fx;
    std::mt19937 rng(77);
    VerifyParams p = default_params();
    const Verifier plain(*fx.ref, p);
    p.with_md = false;
    const Verifier lazy(*fx.ref, p);
    const DamageBudget budget(0.3, 0.01, 256);
    int n_checked = 0, n_accepted = 0, n_holes = 0;
    std::vector<uint8_t> window, fwd_read;
    for (int iter = 0; iter < 4000; ++iter) {
        const int len = 1 + static_cast<int>(rng() % 100);
        const int64_t x = static_cast<int64_t>(rng() % static_cast<uint64_t>(fx.l_pac - len + 1));
        const bool reverse = rng() % 2 == 0;
        std::vector<uint8_t> read = fx.segment(x, x + len);  // forward strand
        for (uint8_t& c : read) {
            const unsigned r = rng() % 100;
            if (r < 4) c = 4;
            else if (r < 12) c = static_cast<uint8_t>(c ^ 2);  // transition (damage or not)
            else if (r < 16) c = static_cast<uint8_t>(c ^ (1 + (rng() % 2) * 2));
        }
        fwd_read = read;
        if (reverse) {  // the read as sequenced is the reverse complement
            std::reverse(read.begin(), read.end());
            for (uint8_t& c : read) c = c > 3 ? c : static_cast<uint8_t>(3 - c);
        }
        PackedRead packed;
        packed.assign(read.data(), len);
        window = fx.segment(x, x + len);
        const DiffCounts want = count_ungapped(fwd_read.data(), len, window.data());
        const DiffCounts got = count_ungapped_packed(*fx.ref, x, packed, reverse);
        if (got != want) {
            CHECK(got == want);
            break;
        }
        ++n_checked;
        DnaAln a, b;
        const uint64_t sa = fx.sa_of(x, len, reverse);
        const bool ok_a = plain.verify(read.data(), len, sa, 0, 0, false, 4, 4, budget, a);
        const bool ok_b = lazy.verify(read.data(), packed, len, sa, 0, 0, false, 4, 4, budget, b);
        REQUIRE_EQ(ok_a, ok_b);
        if (!ok_a) continue;
        ++n_accepted;
        CHECK(a.diffs == b.diffs);
        CHECK_EQ(a.fwd_pos, b.fwd_pos);
        CHECK_EQ(a.reverse, b.reverse);
        CHECK_EQ(a.score, b.score);
        CHECK(b.md.empty());
        lazy.fill_md(read.data(), len, b);
        CHECK_EQ(a.md, b.md);
        CHECK_EQ(a.nm, b.nm);
        CHECK_EQ(a.n_ambiguous, b.n_ambiguous);
        n_holes += a.n_ambiguous > 0;
    }
    CHECK_EQ(n_checked, 4000);
    CHECK(n_accepted > 500);
    CHECK(n_holes > 0);
    // fill_md of gapped alignments (refined and not) equals the MD the verifier computes.
    for (const bool refine : {false, true}) {
        VerifyParams q = default_params();
        q.refine_like_bwa = refine;
        const Verifier with(*fx.ref, q);
        q.with_md = false;
        const Verifier without(*fx.ref, q);
        int n_gapped = 0;
        for (int64_t x = 0; x + 42 <= 300; ++x) {
            auto read = fx.segment(x, x + 20);
            const auto tail = fx.segment(x + 22, x + 42);
            read.insert(read.end(), tail.begin(), tail.end());
            for (const bool reverse : {false, true}) {
                std::vector<uint8_t> r = read;
                if (reverse) {
                    std::reverse(r.begin(), r.end());
                    for (uint8_t& c : r) c = static_cast<uint8_t>(3 - c);
                }
                DnaAln a, b;
                const uint64_t sa = fx.sa_of(x, 42, reverse);
                if (!with.verify(r.data(), 40, sa, 0, 2, true, a)) continue;
                REQUIRE(without.verify(r.data(), 40, sa, 0, 2, true, b));
                without.fill_md(r.data(), 40, b);
                CHECK_EQ(a.md, b.md);
                CHECK_EQ(a.nm, b.nm);
                CHECK_EQ(a.n_ambiguous, b.n_ambiguous);
                n_gapped += !a.cigar.empty();
            }
        }
        CHECK(n_gapped > 0);
    }
}

TEST_CASE("align.verify.verifier_random_planted") {
    // Reads planted on random loci of both strands (damage-biased substitutions, read Ns, an
    // optional indel away from the ends), handed to the verifier with the planted span as the
    // RY path. The result must be at least as good as the planted alignment and consistent
    // with the reference; the accept-aware overload must keep every rule-(a) plant. The
    // verified alignment itself is checked with refine_like_bwa off; with it on, the counts
    // stay and only CIGAR/MD/NM (and a dropped leading deletion's pos) may change.
    const Fixture fx;
    VerifyParams p = default_params();
    p.refine_like_bwa = false;
    const Verifier v(*fx.ref, p);
    VerifyParams p_refine = p;
    p_refine.refine_like_bwa = true;
    const Verifier v_refine(*fx.ref, p_refine);
    int n_refined_differs = 0;
    AlnOptions opt;
    opt.fnr = 0.01;
    const DamageBudget budget(p.scoring.damage, opt.fnr, 256);
    const int64_t hole_beg = fx.ref->offset(1) + 100, hole_end = hole_beg + 15;
    std::mt19937 rng(1022);
    int n_iter = 0, n_same_pos = 0, n_gapped = 0, n_rule_b = 0, n_rule_b_found = 0, n_holes = 0, failures = 0;
    for (; n_iter < 1500 && failures < 5; ++n_iter) {
        const int len = 25 + static_cast<int>(rng() % 50);
        const int kind = static_cast<int>(rng() % 3);  // 0 ungapped, 1 deletion, 2 insertion
        const int g = kind == 0 ? 0 : 1 + static_cast<int>(rng() % 3);
        const int n_del = kind == 1 ? g : 0, n_ins = kind == 2 ? g : 0;
        const int span = len + n_del - n_ins;
        const int tid = static_cast<int>(rng() % 3);
        const int64_t c_beg = fx.ref->offset(tid), c_len = fx.ref->seqs()[static_cast<size_t>(tid)].length;
        const int64_t x = c_beg + static_cast<int64_t>(rng() % static_cast<uint64_t>(c_len - span + 1));
        const bool reverse = rng() % 2 == 0;

        const auto seg = fx.segment(x, x + span);
        const int a = 10 + static_cast<int>(rng() % static_cast<unsigned>(len - 19));  // forward read index of the gap
        std::vector<uint8_t> fwd_read(seg.begin(), seg.begin() + (kind == 0 ? span : a));
        std::vector<uint32_t> planted;
        if (kind == 1) {
            fwd_read.insert(fwd_read.end(), seg.begin() + a + g, seg.end());
            planted = cigar({{a, 'M'}, {g, 'D'}, {len - a, 'M'}});
        } else if (kind == 2) {
            for (int k = 0; k < g; ++k) fwd_read.push_back(static_cast<uint8_t>(rng() & 3));
            fwd_read.insert(fwd_read.end(), seg.begin() + a, seg.end());
            planted = cigar({{a, 'M'}, {g, 'I'}, {len - a - g, 'M'}});
        }
        REQUIRE(static_cast<int>(fwd_read.size()) == len);
        for (auto& b : fwd_read) {
            const unsigned r = rng() % 1000;
            if (r < 150) b = b == 1 ? 3 : b == 2 ? 0 : b;    // damage where possible
            else if (r < 175) b = static_cast<uint8_t>(rng() & 3);
            else if (r < 180) b = 4;
        }
        const DiffCounts planted_diffs = count_aligned(planted, fwd_read.data(), len, fx.f.data() + x);
        const int planted_score = dna_score(planted_diffs, p.scoring);
        const auto read = reverse ? revcomp(fwd_read) : fwd_read;
        const uint64_t sa = fx.sa_of(x, span, reverse);

        DnaAln out;
        if (!v.verify(read.data(), len, sa, n_ins, n_del, kind != 0, out)) {
            ++failures;
            brewery_test::record_failure(__FILE__, __LINE__, "planted read not verified, iteration " + std::to_string(n_iter));
            continue;
        }
        // Self-consistency against the reference.
        CHECK_EQ(out.reverse, reverse);
        CHECK_EQ(out.tid, tid);
        CHECK_EQ(out.pos, out.fwd_pos - c_beg);
        CHECK(out.fwd_pos >= c_beg && out.fwd_pos + out.ref_len <= c_beg + c_len);
        int64_t ref_len = 0;
        for (const uint32_t c : out.cigar) ref_len += bam_cigar_type(bam_cigar_op(c)) & 2 ? bam_cigar_oplen(c) : 0;
        CHECK_EQ(out.ref_len, out.cigar.empty() ? len : ref_len);
        const uint8_t* at = fx.f.data() + out.fwd_pos;
        CHECK(count_aligned(out.cigar, fwd_read.data(), len, at) == out.diffs);
        std::string md;
        int nm = 0;
        compute_md_nm(out.cigar, fwd_read.data(), len, at, md, nm);
        CHECK_EQ(out.md, md);
        CHECK_EQ(out.nm, nm);
        CHECK_EQ(out.nm, out.diffs.mismatches() + out.diffs.gap_bases());
        CHECK_EQ(out.score, dna_score(out.diffs, p.scoring));
        CHECK_EQ(out.n_diff, dna_diffs(out.diffs, p.scoring));
        const int64_t holes = std::max<int64_t>(0, std::min(hole_end, out.fwd_pos + out.ref_len) - std::max(hole_beg, out.fwd_pos));
        CHECK_EQ(out.n_ambiguous, holes);
        n_holes += holes > 0;
        // Optimality: the planted alignment lies in the window and is admissible.
        CHECK(out.score <= planted_score);
        if (kind == 0) {
            CHECK_EQ(out.fwd_pos, x);
            CHECK(out.diffs == planted_diffs);
        }
        n_same_pos += out.fwd_pos == x && out.score == planted_score;
        n_gapped += out.diffs.n_gapo > 0;

        DnaAln refined;
        REQUIRE(v_refine.verify(read.data(), len, sa, n_ins, n_del, kind != 0, refined));
        CHECK(refined.diffs == out.diffs);
        CHECK_EQ(refined.score, out.score);
        CHECK_EQ(refined.n_diff, out.n_diff);
        CHECK_EQ(refined.tid, out.tid);
        CHECK_EQ(refined.pos, refined.fwd_pos - c_beg);
        CHECK_EQ(refined.ref_len, refined.cigar.empty() ? len : bam_cigar2rlen(static_cast<int>(refined.cigar.size()), refined.cigar.data()));
        CHECK(refined.fwd_pos >= out.fwd_pos && refined.fwd_pos + refined.ref_len <= out.fwd_pos + out.ref_len);
        CHECK_EQ(bam_cigar2qlen(static_cast<int>(refined.cigar.size()), refined.cigar.data()), refined.cigar.empty() ? 0 : len);
        compute_md_nm(refined.cigar, fwd_read.data(), len, fx.f.data() + refined.fwd_pos, md, nm);
        CHECK_EQ(refined.md, md);
        CHECK_EQ(refined.nm, nm);
        if (out.diffs.n_gapo == 0) CHECK(refined.cigar.empty() && refined.md == out.md);
        n_refined_differs += refined.md != out.md || refined.cigar != out.cigar;

        const int max_diff = max_diff_for_length(len, opt);
        if (!accept(planted_diffs, max_diff, budget, p.scoring)) continue;
        DnaAln acc;
        const bool found = v.verify(read.data(), len, sa, n_ins, n_del, kind != 0, max_diff, max_diff, budget, acc);
        if (found) {
            CHECK(accept(acc.diffs, max_diff, budget, p.scoring));
            CHECK(acc.fwd_pos >= c_beg && acc.fwd_pos + acc.ref_len <= c_beg + c_len);
        }
        const int all_diffs = planted_diffs.mismatches() + planted_diffs.n_gapo + planted_diffs.n_gape;
        if (all_diffs <= max_diff) {
            CHECK(found);
            if (found) CHECK(acc.score <= planted_score);
        } else {
            ++n_rule_b;
            n_rule_b_found += found;
        }
    }
    CHECK(n_same_pos > n_iter * 8 / 10);
    CHECK(n_gapped > n_iter / 3);
    CHECK(n_holes > 10);
    CHECK(n_rule_b > 50);
    CHECK(n_rule_b_found >= n_rule_b * 95 / 100);  // rule (b) is not searched exhaustively
    CHECK(n_refined_differs > 20);                  // bwa's CIGAR differs from the verified one
}

TEST_CASE("verify.representative_order_is_total") {
    // Equal score, differences, gaps and damageable sites: the canonical gap placement decides
    // (ORACLE.md §2.6), whichever alignment comes first, so the representative of a locus does
    // not depend on the order of verification (row mode changes it).
    const auto aln = [](bool reverse, std::vector<uint32_t> cigar, const char* md) {
        DnaAln a;
        a.reverse = reverse;
        a.pos = 100;
        a.cigar = std::move(cigar);
        a.md = md;
        a.diffs.n_gapo = 1;
        a.diffs.n_gape = 1;
        return a;
    };
    const auto op = [](uint32_t n, uint32_t o) { return bam_cigar_gen(n, o); };
    // Forward strand, from the 3' end (right): 36M, then D before I (M < D < I).
    const DnaAln ins = aln(false, {op(3, BAM_CMATCH), op(2, BAM_CINS), op(36, BAM_CMATCH)}, "25A13");
    const DnaAln del = aln(false, {op(5, BAM_CMATCH), op(2, BAM_CDEL), op(36, BAM_CMATCH)}, "5^AC22A13");
    CHECK(better_representative(del, ins, 41));
    CHECK(!better_representative(ins, del, 41));
    CHECK(compare_gap_placement(del, ins, 41) < 0);
    CHECK(compare_gap_placement(ins, del, 41) > 0);
    // A gap closer to the 3' end loses against an M there (gaps go left on the forward strand).
    const DnaAln late = aln(false, {op(36, BAM_CMATCH), op(2, BAM_CDEL), op(5, BAM_CMATCH)}, "x");
    CHECK(better_representative(del, late, 41));
    CHECK(!better_representative(late, del, 41));
    // Reverse strand: read from the CIGAR's first op, D < I < M.
    const DnaAln rins = aln(true, {op(36, BAM_CMATCH), op(2, BAM_CINS), op(3, BAM_CMATCH)}, "13A25");
    const DnaAln rdel = aln(true, {op(36, BAM_CMATCH), op(2, BAM_CDEL), op(5, BAM_CMATCH)}, "13A22^AC5");
    CHECK(better_representative(rdel, rins, 41));
    CHECK(!better_representative(rins, rdel, 41));
    // A soft clip ranks first; an empty CIGAR is <len>M; identical alignments tie.
    const DnaAln clip = aln(false, {op(39, BAM_CMATCH), op(2, BAM_CSOFT_CLIP)}, "39");
    CHECK(better_representative(clip, del, 41));
    const DnaAln empty = aln(false, {}, "41"), full = aln(false, {op(41, BAM_CMATCH)}, "41");
    CHECK_EQ(compare_gap_placement(empty, full, 41), 0);
    CHECK(!better_representative(empty, full, 41));
    CHECK(!better_representative(full, empty, 41));
    CHECK(!better_representative(del, del, 41));
    // Same op string: the position. The same CIGAR at the same position is the same alignment of
    // the read, so the MD string (which the engine fills only for printed alignments) never decides.
    DnaAln moved = del;
    moved.pos = 99;
    CHECK(better_representative(moved, del, 41));
    DnaAln no_md = del;
    no_md.md.clear();
    CHECK(!better_representative(del, no_md, 41));
    CHECK(!better_representative(no_md, del, 41));
    // The earlier keys still come first.
    DnaAln damageable = ins;
    damageable.diffs.n_damageable = 1;
    CHECK(better_representative(damageable, del, 41));

    // Any insertion order yields the same minimum.
    std::vector<DnaAln> all{ins, del, late, clip, full, moved};
    std::mt19937 rng(9);
    std::vector<std::string> picks;
    for (int round = 0; round < 50; ++round) {
        std::shuffle(all.begin(), all.end(), rng);
        const DnaAln* best = &all[0];
        for (const DnaAln& a : all)
            if (better_representative(a, *best, 41)) best = &a;
        picks.push_back(std::to_string(best->pos) + best->md);
    }
    CHECK(std::all_of(picks.begin(), picks.end(), [&](const std::string& p) { return p == picks[0]; }));
}

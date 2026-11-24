// The single-end engine (align/engine.hpp) on a small synthetic reference with planted
// repeats: placement on both strands, damage acceptance, counts/MAPQ/XA, -q trimming,
// gapped reads, N and boundary rejection, --max-verify sampling and thread independence.
#include "test.hpp"

#include "align/engine.hpp"
#include "align/scoring.hpp"
#include "index/ry_index.hpp"
#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <random>
#include <string>
#include <vector>

using namespace brewery;
using brewery_test::TempDir;

namespace {

std::string random_dna(std::mt19937& rng, size_t n) {
    static const char kBases[] = "ACGT";
    std::string s(n, 'A');
    for (char& c : s) c = kBases[rng() & 3];
    return s;
}

std::string cigar_string(const std::vector<uint32_t>& cigar) {
    std::string s;
    for (const uint32_t c : cigar) s += std::to_string(bam_cigar_oplen(c)) + bam_cigar_opchr(c);
    return s;
}

/// The test reference: chrA with an exact 60 bp repeat (at 300 and 1200) and a 50 bp
/// segment whose second copy (at 1500) carries one transversion; chrB plain; chrU 50
/// copies of a 40 bp unit separated by random 12 bp spacers.
struct Fixture {
    TempDir dir;
    std::string prefix;
    std::string chr_a, chr_b, chr_u, unit;

    Fixture() {
        std::mt19937 rng(20261023);
        chr_a = random_dna(rng, 2000);
        const std::string rep = chr_a.substr(300, 60);
        chr_a.replace(1200, 60, rep);
        std::string q = chr_a.substr(700, 50);
        q[25] = q[25] == 'A' || q[25] == 'G' ? 'C' : 'A';  // a transversion
        chr_a.replace(1500, 50, q);
        chr_b = random_dna(rng, 600);
        unit = random_dna(rng, 40);
        for (int i = 0; i < 50; ++i) chr_u += unit + random_dna(rng, 12);
        const std::string fasta = dir.file("ref.fa");
        brewery_test::write_file(fasta, ">chrA\n" + chr_a + "\n>chrB\n" + chr_b + "\n>chrU\n" + chr_u + "\n");
        prefix = dir.file("ref");
        const LogLevel saved = log_level();
        set_log_level(LogLevel::Warning);
        build_index(fasta, prefix, IndexBuildOptions{});
        set_log_level(saved);
    }
};

const Fixture& fixture() {
    static const Fixture f;
    return f;
}

AlnOptions adna_options() {
    AlnOptions o;
    o.fnr = 0.01;
    o.max_diff = -1;
    o.max_gapo = 2;
    o.seed_len = 16500;
    // The constant damage model (the tests below set --damage-decay themselves where they test the
    // positional model, with the floor it had when they were written).
    o.damage_decay = 0.0;
    o.damage_floor = 0.01;
    return o;
}

Read make_read(const std::string& name, const std::string& seq, ReadKind kind = ReadKind::Merged) {
    Read r;
    r.name = name;
    r.seq = seq;
    r.kind = kind;
    return r;
}

/// The first n reference C positions of seq turned into T (C->T damage).
std::string damage(std::string seq, int n) {
    for (char& c : seq)
        if (n > 0 && c == 'C') {
            c = 'T';
            --n;
        }
    return seq;
}

}  // namespace

TEST_CASE("align.engine.exact_reads_on_both_strands") {
    const Fixture& f = fixture();
    Engine e(f.prefix, adna_options());
    REQUIRE_EQ(e.references().size(), size_t{3});
    CHECK_EQ(e.references()[1].name, std::string("chrB"));

    const AlnResult fw = e.align_read(make_read("fw", f.chr_a.substr(500, 60)));
    REQUIRE(fw.mapped);
    CHECK_EQ(fw.tid, 0);
    CHECK_EQ(fw.pos, int64_t{500});
    CHECK(!fw.reverse);
    CHECK(fw.cigar.empty());
    CHECK_EQ(fw.xt, 'U');
    CHECK_EQ(fw.x0, 1);
    CHECK_EQ(fw.x1, 0);
    CHECK_EQ(int{fw.mapq}, 37);
    CHECK_EQ(fw.nm, 0);
    CHECK_EQ(fw.md, std::string("60"));
    CHECK_EQ(fw.clip_len, -1);
    CHECK(fw.xa.empty());

    const AlnResult rv = e.align_read(make_read("rv", dna::reverse_complement_copy(f.chr_b.substr(100, 50))));
    REQUIRE(rv.mapped);
    CHECK_EQ(rv.tid, 1);
    CHECK_EQ(rv.pos, int64_t{100});
    CHECK(rv.reverse);
    CHECK_EQ(int{rv.mapq}, 37);
}

TEST_CASE("align.engine.damage_rule_rescues_beyond_the_budget") {
    const Fixture& f = fixture();
    // 60 bp: D = 4 at -n 0.01. Six C->T on the forward strand, i.e. G->A in read orientation
    // on the reverse strand: beyond bwa's budget, inside the damage budget d_max(m).
    const std::string ref = f.chr_a.substr(900, 60);
    const std::string dmg = damage(ref, 6);
    AlnOptions opt = adna_options();
    Engine e(f.prefix, opt);
    for (const bool rc : {false, true}) {
        const AlnResult r = e.align_read(make_read("dmg", rc ? dna::reverse_complement_copy(dmg) : dmg));
        REQUIRE(r.mapped);
        CHECK_EQ(r.pos, int64_t{900});
        CHECK_EQ(r.reverse, rc);
        CHECK_EQ(r.n_damage, 6);
        CHECK_EQ(r.xm, 6);
        CHECK_EQ(r.nm, 6);
        CHECK_EQ(int{r.mapq}, 37);  // no non-damage mismatch: n_mm = 0 != D
    }
    CHECK_EQ(e.stats().beyond_bwa_budget, uint64_t{2});

    opt.bwa_compat = true;
    Engine compat(f.prefix, opt);
    CHECK(!compat.align_read(make_read("dmg", dmg)).mapped);
    const AlnResult four = compat.align_read(make_read("dmg4", damage(ref, 4)));
    REQUIRE(four.mapped);
    CHECK_EQ(int{four.mapq}, 25);  // bwa: n_mm == D gives 25
    CHECK_EQ(four.n_damage, 4);
}

TEST_CASE("align.engine.damage_rule_calibration") {
    // The --dmg-* knobs (docs/CALIBRATION.md) on rule-(b)-only reads: each one rejects the read
    // exactly where DamageRule's test says so, and the defaults keep the plain rule.
    const Fixture& f = fixture();
    const std::string ref = f.chr_a.substr(900, 60);
    const std::string dmg = damage(ref, 6);  // 60 bp, D = 4: rule (b) only
    const int m = static_cast<int>(std::count_if(ref.begin(), ref.end(), [](char c) { return c == 'C' || c == 'G'; }));
    const int c = m - 6;  // read C/G bases: the reference C/G minus the six C->T
    const auto mapped = [&](const AlnOptions& o, const std::string& seq) {
        Engine e(f.prefix, o);
        return e.align_read(make_read("dmg", seq)).mapped;
    };
    AlnOptions opt = adna_options();
    REQUIRE(mapped(opt, dmg));
    // Ungapped from here: with gaps, the exact verifier finds a costlier alignment that trades
    // a damage event for an insertion and a deletion (12M1D1M1I46M: d = 5, m - d = c + 1),
    // which a knob just beyond the ungapped alignment then accepts.
    opt.max_gapo = 0;

    // --dmg-min-len: rule (b) for reads of at least that length only; rule (a) is unaffected.
    opt.dmg_min_len = 60;
    CHECK(mapped(opt, dmg));
    opt.dmg_min_len = 61;
    CHECK(!mapped(opt, dmg));
    CHECK(mapped(opt, damage(ref, 4)));
    opt.dmg_min_len = 0;

    // --dmg-min-info: m - d = c matched read C/G bases.
    opt.dmg_min_info = c;
    CHECK(mapped(opt, dmg));
    opt.dmg_min_info = c + 1;
    CHECK(!mapped(opt, dmg));
    opt.dmg_min_info = 0;

    // --dmg-fnr: a delta where the -n threshold rejects six events and 1e-4 accepts them.
    double delta = 0.0;
    for (const double x : {0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1})
        if (DamageBudget(x, 0.01, 64).d_max(m) < 6 && DamageBudget(x, 1e-4, 64).d_max(m) >= 6) delta = x;
    REQUIRE(delta > 0.0);
    opt.damage = delta;
    CHECK(!mapped(opt, dmg));
    opt.dmg_fnr = 1e-4;
    CHECK(mapped(opt, dmg));
    opt.dmg_fnr = -1.0;
    opt.damage = 0.3;

    // --dmg-alpha: N * P(B_c >= c) * P(B_a <= 6) against alpha. The unique read has N = 1; the
    // damaged copy of the exact 60 bp repeat (300 and 1200) has N = 2 RY-identical loci.
    const DamageBudget budget(0.3, 0.01, 64);
    const auto log10_chance = [&](const std::string& seq, int n_dmg, uint64_t n) {
        const int n_cg = static_cast<int>(std::count_if(seq.begin(), seq.end(), [](char b) { return b == 'C' || b == 'G'; }));
        DamageRule r(budget);
        r.set_composition(n_cg, static_cast<int>(seq.size()) - n_cg, n);
        return r.log10_chance(n_dmg, n_cg + n_dmg);  // every read C/G matched: m - d = n_cg
    };
    const double lc = log10_chance(dmg, 6, 1);
    CHECK(std::fabs(lc - (log10_half_binomial_tail(c, c) + log10_half_binomial_tail(60 - c, 60 - c - 6))) < 1e-12);
    opt.dmg_alpha = std::pow(10.0, lc + 0.01);
    CHECK(mapped(opt, dmg));
    opt.dmg_alpha = std::pow(10.0, lc - 0.01);
    CHECK(!mapped(opt, dmg));
    const std::string rep = damage(f.chr_a.substr(300, 60), 6);
    const double lc_rep = log10_chance(rep, 6, 1);
    opt.dmg_alpha = std::pow(10.0, lc_rep + std::log10(1.5));
    CHECK(!mapped(opt, rep));  // N = 2
    opt.dmg_alpha = std::pow(10.0, lc_rep + std::log10(2.5));
    CHECK(mapped(opt, rep));
    opt.dmg_alpha = 0.0;

    // --dmg-mapq: a short rule-(b)-only read whose chance phred is below 37 gets that MAPQ; a
    // rule-(a) read keeps bwa's. 20 bp: D = 2; four C->T.
    opt.dmg_mapq = true;
    Engine e(f.prefix, opt);
    AlnOptions plain_opt = adna_options();
    plain_opt.max_gapo = 0;
    Engine plain(f.prefix, plain_opt);
    int n_capped = 0;
    for (int pos = 0; pos + 20 <= 2000 && n_capped < 3; pos += 7) {
        const std::string r20 = f.chr_a.substr(static_cast<size_t>(pos), 20);
        if (std::count(r20.begin(), r20.end(), 'C') < 4) continue;
        const std::string d20 = damage(r20, 4);
        const AlnResult base = plain.align_read(make_read("d20", d20));
        if (!base.mapped || base.pos != pos || base.x0 != 1 || base.mapq != 37) continue;
        const int q = chance_mapq(log10_chance(d20, 4, 1));
        const AlnResult got = e.align_read(make_read("d20", d20));
        REQUIRE(got.mapped);
        CHECK_EQ(got.pos, base.pos);
        CHECK_EQ(int{got.mapq}, std::min(37, q));
        n_capped += q < 37;
        CHECK_EQ(int{e.align_read(make_read("r20", r20)).mapq}, 37);  // exact: rule (a)
    }
    CHECK(n_capped >= 3);
    CHECK_EQ(e.stats().dmg_mapq_capped, static_cast<uint64_t>(n_capped));
}

TEST_CASE("align.engine.ry_budget") {
    const Fixture& f = fixture();
    // 60 bp, D = 4 at -n 0.01: two transversions and four C->T. RY sees the transversions only.
    std::string read = damage(f.chr_b.substr(200, 60), 4);
    const auto transversion = [](char& c) { c = c == 'A' || c == 'G' ? 'C' : 'A'; };
    for (const int i : {15, 40}) transversion(read[static_cast<size_t>(i)]);
    AlnOptions opt = adna_options();
    for (const int k : {0, 1, 2}) {
        opt.ry_max_diff = k;
        Engine e(f.prefix, opt);
        const AlnResult r = e.align_read(make_read("tv2", read));
        CHECK_EQ(r.mapped, k >= 2);  // rule (b): other = 2 <= D, d = 4 <= d_max(m)
        if (r.mapped) {
            CHECK_EQ(r.pos, int64_t{200});
            CHECK_EQ(r.n_damage, 4);
            CHECK_EQ(r.xm, 6);
        }
        // Damage alone costs no RY difference.
        CHECK(e.align_read(make_read("dmg", damage(f.chr_b.substr(200, 60), 6))).mapped);
        CHECK_EQ(e.stats().ry_below_d, uint64_t{2});  // k_RY < D = 4 for both reads
    }

    // A gapped read needs one RY difference per gap base: 2 for a 2 bp deletion.
    std::string del = f.chr_b.substr(300, 30) + f.chr_b.substr(332, 30);
    for (const int k : {1, 2}) {
        opt.ry_max_diff = k;
        Engine e(f.prefix, opt);
        const AlnResult r = e.align_read(make_read("del2", del));
        CHECK_EQ(r.mapped, k >= 2);
        if (r.mapped) CHECK_EQ(cigar_string(r.cigar), std::string("30M2D30M"));
    }

    // --ry-err: k_RY(60) = bwa_cal_maxdiff(60, E, 0.01): 2 at E = 0.005, 4 = D at bwa's 0.02.
    opt.ry_max_diff = -1;
    for (const double err : {0.005, 0.02}) {
        opt.ry_err = err;
        Engine e(f.prefix, opt);
        CHECK(e.align_read(make_read("tv2", read)).mapped);
        std::string tv3 = read;
        transversion(tv3[25]);
        CHECK_EQ(e.align_read(make_read("tv3", tv3)).mapped, err > 0.01);
    }

    // --bwa-compat keeps bwa's budget unless an RY budget is given.
    std::string tv3c = f.chr_b.substr(200, 60);
    for (const int i : {15, 25, 40}) transversion(tv3c[static_cast<size_t>(i)]);
    opt.ry_err = -1.0;
    opt.bwa_compat = true;
    CHECK(Engine(f.prefix, opt).align_read(make_read("tv3", tv3c)).mapped);
    opt.ry_max_diff = 2;
    CHECK(!Engine(f.prefix, opt).align_read(make_read("tv3", tv3c)).mapped);
}

TEST_CASE("align.engine.repeat_counts_and_xa") {
    const Fixture& f = fixture();
    Engine e(f.prefix, adna_options());
    const AlnResult r = e.align_read(make_read("rep", f.chr_a.substr(310, 40)));
    REQUIRE(r.mapped);
    CHECK_EQ(r.x0, 2);
    CHECK_EQ(r.x1, 0);
    CHECK_EQ(r.xt, 'R');
    CHECK_EQ(int{r.mapq}, 0);
    CHECK(r.pos == 310 || r.pos == 1210);
    const std::string other = r.pos == 310 ? "chrA,+1211,40M,0;" : "chrA,+311,40M,0;";
    CHECK_EQ(r.xa, other);
    // The choice among equal hits is a function of the read name only.
    const AlnResult again = e.align_read(make_read("rep", f.chr_a.substr(310, 40)));
    CHECK_EQ(again.pos, r.pos);

    // One exact locus and one with a transversion: X1 = 1, MAPQ 23, the other in XA.
    const AlnResult s = e.align_read(make_read("sub", f.chr_a.substr(700, 50)));
    REQUIRE(s.mapped);
    CHECK_EQ(s.pos, int64_t{700});
    CHECK_EQ(s.x0, 1);
    CHECK_EQ(s.x1, 1);
    CHECK_EQ(int{s.mapq}, 23);
    CHECK_EQ(s.xa, std::string("chrA,+1501,50M,1;"));

    AlnOptions no_xa = adna_options();
    no_xa.max_xa_hits = 0;
    Engine e2(f.prefix, no_xa);
    CHECK(e2.align_read(make_read("sub", f.chr_a.substr(700, 50))).xa.empty());
}

TEST_CASE("align.engine.quality_trimming") {
    CHECK_EQ(bwa_trimmed_length({}, 60, 20), 60);
    const std::vector<uint8_t> q30(60, 30);
    CHECK_EQ(bwa_trimmed_length(q30, 60, 20), 60);
    std::vector<uint8_t> q(60, 30);
    for (int i = 45; i < 60; ++i) q[static_cast<size_t>(i)] = 2;
    CHECK_EQ(bwa_trimmed_length(q, 60, 0), 60);
    CHECK_EQ(bwa_trimmed_length(q, 60, 20), 45);
    const std::vector<uint8_t> low(60, 2);
    CHECK_EQ(bwa_trimmed_length(low, 60, 20), 35);  // never below BWA_MIN_RDLEN
    CHECK_EQ(bwa_trimmed_length(std::vector<uint8_t>(30, 2), 30, 20), 30);

    const Fixture& f = fixture();
    AlnOptions opt = adna_options();
    opt.trim_qual = 20;
    Engine e(f.prefix, opt);
    // The trimmed 3' tail is random sequence; only the first 45 bases come from the reference.
    std::mt19937 rng(7);
    Read fw = make_read("trim_fw", f.chr_a.substr(1000, 45) + random_dna(rng, 15));
    fw.qual = q;
    const AlnResult a = e.align_read(fw);
    REQUIRE(a.mapped);
    CHECK_EQ(a.pos, int64_t{1000});
    CHECK_EQ(cigar_string(a.cigar), std::string("45M15S"));
    CHECK_EQ(a.clip_len, 45);
    CHECK_EQ(a.md, std::string("45"));

    Read rv = make_read("trim_rv", dna::reverse_complement_copy(f.chr_b.substr(200, 45)) + random_dna(rng, 15));
    rv.qual = q;
    const AlnResult b = e.align_read(rv);
    REQUIRE(b.mapped);
    CHECK(b.reverse);
    CHECK_EQ(b.pos, int64_t{200});
    CHECK_EQ(cigar_string(b.cigar), std::string("15S45M"));
    CHECK_EQ(b.clip_len, 45);

    Read un = make_read("trim_un", random_dna(rng, 60));
    un.qual = q;
    const AlnResult c = e.align_read(un);
    CHECK(!c.mapped);
    CHECK_EQ(c.clip_len, 45);  // XC is written for unmapped reads too
}

TEST_CASE("align.engine.gapped_reads") {
    const Fixture& f = fixture();
    Engine e(f.prefix, adna_options());
    const std::string ref = f.chr_a.substr(1000, 72);
    // 2 bp deletion after read base 35, then a 1 bp insertion: XO 1 / XG 2 and XO 1 / XG 1.
    const std::string del = ref.substr(0, 35) + ref.substr(37);
    const AlnResult d = e.align_read(make_read("del", del));
    REQUIRE(d.mapped);
    CHECK_EQ(d.pos, int64_t{1000});
    CHECK_EQ(d.xo, 1);
    CHECK_EQ(d.xg, 2);
    CHECK_EQ(d.nm, 2);
    REQUIRE_EQ(d.cigar.size(), size_t{3});
    CHECK_EQ(bam_cigar_op(d.cigar[1]), uint32_t{BAM_CDEL});
    CHECK_EQ(bam_cigar_oplen(d.cigar[1]), uint32_t{2});

    const char extra = ref[40] == 'A' ? 'C' : 'A';
    const std::string ins = ref.substr(0, 40) + extra + ref.substr(40, 30);
    const AlnResult i = e.align_read(make_read("ins", dna::reverse_complement_copy(ins)));
    REQUIRE(i.mapped);
    CHECK(i.reverse);
    CHECK_EQ(i.pos, int64_t{1000});
    CHECK_EQ(i.xo, 1);
    CHECK_EQ(i.xg, 1);
    REQUIRE_EQ(i.cigar.size(), size_t{3});
    CHECK_EQ(bam_cigar_op(i.cigar[1]), uint32_t{BAM_CINS});
}

TEST_CASE("align.engine.rejections") {
    const Fixture& f = fixture();
    Engine e(f.prefix, adna_options());
    CHECK(!e.align_read(make_read("empty", "")).mapped);
    std::string nn = f.chr_a.substr(400, 60);
    for (int i = 0; i < 5; ++i) nn[static_cast<size_t>(5 + 10 * i)] = 'N';  // 5 Ns > D = 4
    CHECK(!e.align_read(make_read("nn", nn)).mapped);
    CHECK_EQ(e.stats().too_many_n, uint64_t{1});
    nn[45] = f.chr_a[445];  // 4 Ns <= D, but each N is an RY difference: k_RY(60) = 2 by default
    CHECK(!e.align_read(make_read("n4", nn)).mapped);
    CHECK_EQ(e.stats().too_many_n, uint64_t{2});
    AlnOptions full_ry = adna_options();
    full_ry.ry_err = 0.02;  // k_RY = D = 4: mapped, XM counts the Ns
    const AlnResult four = Engine(f.prefix, full_ry).align_read(make_read("n4", nn));
    REQUIRE(four.mapped);
    CHECK_EQ(four.xm, 4);
    // Across the chrA|chrB boundary of bwa's concatenated text: never aligned.
    CHECK(!e.align_read(make_read("bridge", f.chr_a.substr(1970) + f.chr_b.substr(0, 30))).mapped);
    // Unknown index.
    CHECK_THROWS_AS(Engine(f.dir.file("missing"), adna_options()), Error);
}

TEST_CASE("align.engine.max_verify_sampling") {
    const Fixture& f = fixture();
    AlnOptions opt = adna_options();
    Engine full(f.prefix, opt);
    const AlnResult a = full.align_read(make_read("unit", f.unit));
    REQUIRE(a.mapped);
    CHECK_EQ(a.x0, 50);
    CHECK_EQ(a.xt, 'R');
    CHECK_EQ(int{a.mapq}, 0);
    CHECK(a.xa.empty());  // more than samse -n + 1 hits
    CHECK_EQ(full.stats().sampled, uint64_t{0});

    opt.max_verify = 10;
    Engine capped(f.prefix, opt);
    const AlnResult b = capped.align_read(make_read("unit", f.unit));
    REQUIRE(b.mapped);
    CHECK_EQ(b.x0, 50);  // 10 of 50 rows verified, each standing for 5 loci
    CHECK_EQ(capped.stats().sampled, uint64_t{1});
    CHECK(capped.stats().verified <= uint64_t{12});
}

TEST_CASE("align.engine.ry_repeat_with_one_dna_match") {
    // 80 copies of a 40 bp segment that are identical to it in RY but differ by 6 non-damage
    // transitions (reference T read as C, A read as G) and one exact copy: the RY hit has 81
    // rows of which only one aligns. Verifying every row (the default) finds it; a
    // --max-verify sample of 10 rows almost surely does not.
    std::mt19937 rng(4040);
    const std::string seg = random_dna(rng, 40);
    std::vector<int> sites;  // reference C/G sites outside the read's 5 terminal bases
    for (int p = 5; p < 35; ++p)
        if (seg[static_cast<size_t>(p)] == 'C' || seg[static_cast<size_t>(p)] == 'G') sites.push_back(p);
    REQUIRE(sites.size() >= 6);
    std::string ref = random_dna(rng, 300);
    const size_t exact_pos = 300 + 40 * 52 + 7;
    for (int c = 0; c < 80; ++c) {
        if (ref.size() == exact_pos - 7) ref += random_dna(rng, 7) + seg;
        std::string copy = seg;
        std::shuffle(sites.begin(), sites.end(), rng);
        for (int j = 0; j < 6; ++j) {
            char& b = copy[static_cast<size_t>(sites[static_cast<size_t>(j)])];
            b = b == 'C' ? 'T' : 'A';  // the read's C/G then faces a reference T/A: not damage
        }
        ref += copy + random_dna(rng, 12);
    }
    ref += random_dna(rng, 300);
    REQUIRE_EQ(ref.substr(exact_pos, 40), seg);
    TempDir dir;
    brewery_test::write_file(dir.file("rep.fa"), ">rep\n" + ref + "\n");
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);
    build_index(dir.file("rep.fa"), dir.file("rep"), IndexBuildOptions{});

    AlnOptions opt = adna_options();
    Engine all_rows(dir.file("rep"), opt);
    const AlnResult a = all_rows.align_read(make_read("seg", seg));
    REQUIRE(a.mapped);
    CHECK_EQ(a.pos, static_cast<int64_t>(exact_pos));
    CHECK_EQ(a.x0, 1);
    CHECK_EQ(a.nm, 0);
    CHECK_EQ(int{a.mapq}, 37);
    CHECK_EQ(all_rows.stats().sampled, uint64_t{0});

    opt.max_verify = 10;
    Engine sampled(dir.file("rep"), opt);
    const AlnResult b = sampled.align_read(make_read("seg", seg));
    CHECK_EQ(sampled.stats().sampled, uint64_t{1});
    CHECK(!b.mapped || b.pos != static_cast<int64_t>(exact_pos) || b.x0 > 1);
    set_log_level(saved);
}

TEST_CASE("align.engine.early_stop") {
    // 300 exact copies of a 40 bp unit (one RY hit of 300 rows), and a second unit with one
    // exact copy and 300 copies carrying the same transversion (c1 = 1, c2 = 300). The early stop
    // ends both reads after a few locate batches with MAPQ 0, as verifying every row gives, and
    // X0/X1 as lower bounds; --full-counts and pair mates (sampe needs every hit) verify all.
    std::mt19937 rng(5150);
    const std::string unit = random_dna(rng, 40), solo = random_dna(rng, 40);
    std::string tv = solo;
    tv[20] = tv[20] == 'A' ? 'C' : tv[20] == 'C' ? 'A' : tv[20] == 'G' ? 'T' : 'G';
    std::string ref = random_dna(rng, 200) + solo;
    for (int c = 0; c < 300; ++c) ref += unit + random_dna(rng, 10) + tv + random_dna(rng, 10);
    ref += random_dna(rng, 200);
    TempDir dir;
    brewery_test::write_file(dir.file("rep.fa"), ">rep\n" + ref + "\n");
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);
    build_index(dir.file("rep.fa"), dir.file("rep"), IndexBuildOptions{});

    AlnOptions full_opt = adna_options();
    full_opt.early_stop = false;
    Engine full(dir.file("rep"), full_opt), early(dir.file("rep"), adna_options());

    const AlnResult a = full.align_read(make_read("unit", unit)), b = early.align_read(make_read("unit", unit));
    REQUIRE(a.mapped);
    REQUIRE(b.mapped);
    CHECK_EQ(a.x0, 300);
    CHECK_EQ(int{a.mapq}, 0);
    CHECK_EQ(int{b.mapq}, 0);
    CHECK_EQ(b.xt, 'R');
    CHECK(b.x0 >= adna_options().max_xa_hits + 2);
    CHECK(b.x0 < 300);
    CHECK(a.xa.empty());
    CHECK(b.xa.empty());
    CHECK_EQ(b.nm, 0);
    CHECK_EQ(full.stats().early_stops, uint64_t{0});
    CHECK_EQ(early.stats().early_stops, uint64_t{1});
    CHECK(early.stats().verified < full.stats().verified);

    // c1 = 1 at the exact copy; c2 = 300 window loci (MAPQ 0 from about 180 on).
    const AlnResult c = full.align_read(make_read("solo", solo)), d = early.align_read(make_read("solo", solo));
    REQUIRE(c.mapped);
    REQUIRE(d.mapped);
    CHECK_EQ(c.x0, 1);
    CHECK_EQ(c.x1, 300);
    CHECK_EQ(int{c.mapq}, 0);
    CHECK_EQ(d.x0, 1);
    CHECK_EQ(approx_mapq(1, d.x1, 0, 3), 0);  // from about 180 suboptimal loci on
    CHECK(d.x1 < 300);
    CHECK_EQ(int{d.mapq}, 0);
    CHECK_EQ(d.pos, c.pos);
    CHECK_EQ(early.stats().early_stops, uint64_t{2});

    // A pair mate keeps every hit (--max-pair-occ 100000): the same counts as full.
    std::vector<ReadUnit> units(1);
    units[0].paired = true;
    units[0].r1 = make_read("pair", unit, ReadKind::Mate1);
    units[0].r2 = make_read("pair", dna::reverse_complement_copy(ref.substr(10, 40)), ReadKind::Mate2);
    std::vector<UnitResult> res;
    early.align_batch(units, res);
    CHECK_EQ(res[0].r1.x0, 300);
    CHECK_EQ(early.stats().early_stops, uint64_t{2});

    // --bwa-compat and -N turn it off.
    AlnOptions compat = adna_options();
    compat.bwa_compat = true;
    Engine e_compat(dir.file("rep"), compat);
    CHECK_EQ(e_compat.align_read(make_read("unit", unit)).x0, 300);
    CHECK_EQ(e_compat.stats().early_stops, uint64_t{0});
    set_log_level(saved);
}

TEST_CASE("align.engine.positional_damage_read_types") {
    // The positional model (DESIGN §5.6) takes the molecule ends from the read type (merged and
    // plain single reads both ends; mates and lone mates their own 5' end) and the library type,
    // in read orientation on both strands. Reads with five G->A (D = 4: only rule (b) can accept
    // them) among the first or last seven bases: the engine's verdict must be the one of the
    // profile of the expected DamageEnds (rule (b) evaluated here from that profile directly),
    // and the cases must include both verdicts. Spot checks of the design: a ds merged read's 3'
    // G->A are damage, a ds mate's are not; an ss mate 2's 5' G->A (molecule 3' C->T) are damage.
    // The constant model (decay 0) accepts every case. No gaps (-o 0): a gapped alignment could
    // trade an event for a gap.
    const Fixture& f = fixture();
    // A 60 bp read in read orientation from a unique chrA locus on the given strand, with at
    // least five G among the seven bases [from, from + 7), five of them turned into A; `target`
    // gets the reference in read orientation.
    auto find_read = [&](bool reverse, int from, int64_t& pos, std::string& target) {
        for (int64_t p = 0; p + 60 <= static_cast<int64_t>(f.chr_a.size()); ++p) {
            auto overlaps = [&](int64_t b, int64_t n) { return p < b + n && b < p + 60; };
            if (overlaps(300, 60) || overlaps(1200, 60) || overlaps(700, 50) || overlaps(1500, 50)) continue;
            std::string w = f.chr_a.substr(static_cast<size_t>(p), 60);
            if (reverse) w = dna::reverse_complement_copy(w);
            int g = 0;
            for (int i = from; i < from + 7; ++i) g += w[static_cast<size_t>(i)] == 'G';
            if (g < 5) continue;
            target = w;
            int n = 0;
            for (int i = from; i < from + 7 && n < 5; ++i)
                if (w[static_cast<size_t>(i)] == 'G') w[static_cast<size_t>(i)] = 'A', ++n;
            pos = p;
            return w;
        }
        pos = -1;
        return std::string();
    };
    struct Case {
        ReadKind kind;
        uint8_t lone;
        DamageEnds ends;  ///< the profile the engine must use
    };
    const Case cases[] = {
        {ReadKind::Merged, 0, DamageEnds::Both},  {ReadKind::Single, 0, DamageEnds::Both},
        {ReadKind::Mate1, 0, DamageEnds::Mate1},  {ReadKind::Mate2, 0, DamageEnds::Mate2},
        {ReadKind::Single, 1, DamageEnds::Mate1}, {ReadKind::Single, 2, DamageEnds::Mate2},
    };
    AlnOptions opt = adna_options();
    opt.damage = 0.5;
    opt.max_gapo = 0;
    const double fnr = 0.01;
    int n_verdict[2] = {0, 0};
    for (const bool ss : {false, true}) {
        opt.ss_library = ss;
        opt.damage_decay = 0.0;
        Engine constant(f.prefix, opt);
        opt.damage_decay = 0.2;
        Engine positional(f.prefix, opt);
        const DamageModel model = DamageModel::from_options(opt, ScoringParams::from_options(opt));
        for (const bool reverse : {false, true}) {
            for (const int from : {0, 53}) {
                int64_t pos = -1;
                std::string target;
                const std::string seq = find_read(reverse, from, pos, target);
                REQUIRE(pos >= 0);
                for (const Case& c : cases) {
                    // Rule (b) of the expected profile: d = 5 <= k_cap and P(X >= 5) >= fnr over
                    // the damageable sites in read order.
                    const DamageProfile prof = model.profile(c.ends, 60);
                    std::vector<uint8_t> rd(60);
                    std::vector<double> sites;
                    for (size_t i = 0; i < 60; ++i) {
                        rd[i] = dna::nt4(seq[i]);
                        const uint8_t tb = dna::nt4(target[i]);
                        if ((tb == 1 && (rd[i] == 1 || rd[i] == 3)) || (tb == 2 && (rd[i] == 2 || rd[i] == 0)))
                            sites.push_back(prof.delta(static_cast<int>(i), rd[i]));
                    }
                    const DamageBudget budget(opt.damage, fnr, 512);
                    DamageRule rule(budget);
                    rule.set_positional(prof, fnr, rd.data(), 60);
                    const double tail = poisson_binomial_tail(sites.data(), static_cast<int>(sites.size()), 5);
                    const bool want = rule.ok(5, static_cast<int>(sites.size())) && rule.tail_ok(5, tail);
                    ++n_verdict[want];
                    if (!ss && c.kind == ReadKind::Merged && from == 53) CHECK(want);
                    if (!ss && c.kind == ReadKind::Mate1 && from == 53) CHECK(!want);
                    if (ss && c.kind == ReadKind::Mate2 && from == 0) CHECK(want);

                    Read r = make_read("r", seq, c.kind);
                    r.lone_mate = c.lone;
                    for (Engine* e : {&positional, &constant}) {
                        const AlnResult a = e->align_read(r);
                        CHECK_EQ(a.mapped, e == &constant || want);
                        if (a.mapped) {
                            CHECK_EQ(a.pos, pos);
                            CHECK_EQ(a.reverse, reverse);
                            CHECK_EQ(a.n_damage, 5);
                        }
                    }
                }
            }
        }
    }
    CHECK(n_verdict[0] > 0);
    CHECK(n_verdict[1] > 0);
}

TEST_CASE("align.engine.batches_do_not_depend_on_threads") {
    const Fixture& f = fixture();
    std::mt19937 rng(99);
    std::vector<ReadUnit> units;
    const std::string all = f.chr_a + f.chr_b;
    for (int i = 0; i < 300; ++i) {
        ReadUnit u;
        u.id = static_cast<uint64_t>(i);
        const size_t len = 30 + rng() % 70;
        std::string s = i % 5 == 4 ? random_dna(rng, len) : all.substr(rng() % (all.size() - len), len);
        s = damage(s, static_cast<int>(rng() % 8));
        if (rng() & 1) s = dna::reverse_complement_copy(s);
        u.r1 = make_read("r" + std::to_string(i), s, ReadKind::Merged);
        if (i % 7 == 0) {
            u.paired = true;
            u.r1.kind = ReadKind::Mate1;
            u.r2 = make_read(u.r1.name, dna::reverse_complement_copy(f.chr_a.substr(300 + 3 * static_cast<size_t>(i), 50)),
                             ReadKind::Mate2);
        }
        units.push_back(std::move(u));
    }
    units[7].r1.seq = f.chr_a.substr(320, 40);  // a repeat: the random choice must not depend on threads

    AlnOptions opt = adna_options();
    std::vector<UnitResult> one, four;
    Engine e1(f.prefix, opt);
    e1.align_batch(units, one);
    opt.n_threads = 4;
    Engine e4(f.prefix, opt);
    e4.align_batch(units, four);
    REQUIRE_EQ(one.size(), units.size());
    REQUIRE_EQ(four.size(), units.size());
    int mapped = 0;
    for (size_t i = 0; i < units.size(); ++i) {
        for (int m = 0; m < (units[i].paired ? 2 : 1); ++m) {
            const AlnResult& x = m ? one[i].r2 : one[i].r1;
            const AlnResult& y = m ? four[i].r2 : four[i].r1;
            mapped += x.mapped;
            CHECK_EQ(x.mapped, y.mapped);
            CHECK_EQ(x.pos, y.pos);
            CHECK_EQ(x.reverse, y.reverse);
            CHECK_EQ(cigar_string(x.cigar), cigar_string(y.cigar));
            CHECK_EQ(x.x0, y.x0);
            CHECK_EQ(x.x1, y.x1);
            CHECK_EQ(int{x.mapq}, int{y.mapq});
            CHECK_EQ(x.md, y.md);
            CHECK_EQ(x.xa, y.xa);
            CHECK_EQ(x.n_damage, y.n_damage);
            CHECK_EQ(x.sm, y.sm);
            CHECK_EQ(x.am, y.am);
            CHECK_EQ(x.xt, y.xt);
        }
        if (units[i].paired) CHECK(one[i].r2.mapped);
        CHECK_EQ(one[i].pair.proper, four[i].pair.proper);
    }
    CHECK(mapped > 150);
    CHECK_EQ(e1.stats().reads, e4.stats().reads);
}

TEST_CASE("align.engine.pairs_follow_sampe") {
    // 80 FR pairs of 40 bp mates from 230-270 bp fragments of chrA's unique parts give the
    // batch's insert-size model; planted pairs exercise a mate rescue, a repeat mate placed by
    // its pair, a discordant pair and a pair with an unmappable mate.
    const Fixture& f = fixture();
    std::mt19937 rng(2468);
    const auto in_repeat = [](size_t b, size_t e) {
        for (const size_t r : {size_t{300}, size_t{1200}, size_t{700}, size_t{1500}})
            if (b < r + 70 && e + 10 > r) return true;
        return false;
    };
    const auto mate = [](const std::string& name, const std::string& seq, ReadKind kind) {
        return make_read(name, seq, kind);
    };
    std::vector<ReadUnit> units;
    std::vector<std::pair<int64_t, int64_t>> truth;  // fragment start, mate 2 start
    const auto add_pair = [&](const std::string& name, const std::string& s1, const std::string& s2) {
        ReadUnit u;
        u.id = units.size();
        u.paired = true;
        u.r1 = mate(name, s1, ReadKind::Mate1);
        u.r2 = mate(name, dna::reverse_complement_copy(s2), ReadKind::Mate2);
        units.push_back(std::move(u));
    };
    constexpr size_t kPairs = 80;
    while (truth.size() < kPairs) {
        const size_t len = 230 + rng() % 41, start = rng() % (f.chr_a.size() - len);
        if (in_repeat(start, start + 40) || in_repeat(start + len - 40, start + len)) continue;
        add_pair("p" + std::to_string(truth.size()), f.chr_a.substr(start, 40), f.chr_a.substr(start + len - 40, 40));
        truth.emplace_back(start, start + len - 40);
    }
    std::string bad = f.chr_a.substr(1810, 40);  // four transversions: D = 3 for 40 bp
    for (const size_t i : {8, 16, 24, 32}) bad[i] = bad[i] == 'A' ? 'C' : bad[i] == 'C' ? 'A' : bad[i] == 'G' ? 'T' : 'G';
    add_pair("rescue", f.chr_a.substr(1600, 40), bad);
    add_pair("repeat", f.chr_a.substr(1000, 40), f.chr_a.substr(1210, 40));  // also at 310
    add_pair("discordant", f.chr_a.substr(400, 40), f.chr_b.substr(200, 40));
    add_pair("lone", f.chr_a.substr(800, 40), random_dna(rng, 40));

    // --bwa-compat: sampe's Gaussian model of the batch's pairs.
    {
        AlnOptions compat = adna_options();
        compat.bwa_compat = true;
        Engine ec(f.prefix, compat);
        std::vector<UnitResult> rc;
        std::vector<ReadUnit> copy;
        for (const ReadUnit& u : units) {
            ReadUnit c;
            c.id = u.id;
            c.paired = true;
            c.r1 = make_read(u.r1.name, u.r1.seq, u.r1.kind);
            c.r2 = make_read(u.r2.name, u.r2.seq, u.r2.kind);
            copy.push_back(std::move(c));
        }
        ec.align_batch(copy, rc);
        const InsertSizeEstimate est = ec.last_insert_size();
        REQUIRE(est.ok);
        CHECK(!est.model.lengths);
        CHECK(est.model.avg > 240 && est.model.avg < 260);
        CHECK(est.model.std > 5 && est.model.std < 20);
        for (size_t i = 0; i < truth.size(); ++i) CHECK(rc[i].pair.proper);
    }

    // Default: the molecule-length model of the 80 good pairs (at least 80 samples) (no merged reads: no conditioning
    // beyond the mates' own length).
    Engine e(f.prefix, adna_options());
    std::vector<UnitResult> res;
    e.align_batch(units, res);
    const InsertSizeEstimate est = e.last_insert_size();
    REQUIRE(est.ok);
    REQUIRE(est.model.lengths);
    const MoleculeLengthModel& ml = *est.model.lengths;
    CHECK_EQ(ml.n_pairs(), uint64_t{kPairs});
    CHECK_EQ(ml.n_merged(), uint64_t{0});
    CHECK_EQ(ml.threshold(40, 40), int64_t{40});
    CHECK(est.p50 >= 240 && est.p50 <= 260);
    CHECK(ml.bound(40) > 270);
    for (size_t i = 0; i < truth.size(); ++i) {
        const UnitResult& r = res[i];
        REQUIRE(r.r1.mapped && r.r2.mapped);
        CHECK_EQ(r.r1.pos, truth[i].first);
        CHECK_EQ(r.r2.pos, truth[i].second);
        CHECK(!r.r1.reverse && r.r2.reverse);
        CHECK(r.pair.proper);
        CHECK_EQ(int{r.r1.mapq}, 60);  // 37 + 37, capped
        CHECK_EQ(int{r.r2.mapq}, 60);
        CHECK_EQ(r.r1.sm, 37);
        CHECK_EQ(r.r2.am, 37);
    }
    const UnitResult& rescue = res[kPairs];
    REQUIRE(rescue.r2.mapped);
    CHECK(rescue.pair.proper);
    CHECK_EQ(rescue.r2.xt, 'M');
    CHECK(!rescue.r2.write_x0);
    CHECK_EQ(rescue.r2.pos, int64_t{1810});
    CHECK(rescue.r2.reverse);
    CHECK_EQ(cigar_string(rescue.r2.cigar), std::string("40M"));
    CHECK_EQ(rescue.r2.nm, 4);
    CHECK_EQ(rescue.r2.xm, 4);
    // bwa_paired_sw: min(37, 37 - 0/2 - 8) for both ends and their SM
    CHECK_EQ(int{rescue.r1.mapq}, 29);
    CHECK_EQ(int{rescue.r2.mapq}, 29);
    CHECK_EQ(rescue.r1.sm, 29);
    CHECK_EQ(rescue.r2.sm, 29);

    const UnitResult& rep = res[kPairs + 1];
    REQUIRE(rep.r2.mapped);
    CHECK(rep.pair.proper);
    CHECK_EQ(rep.r2.pos, int64_t{1210});
    CHECK_EQ(rep.r2.x0, 2);  // the single-end counts stay
    // pairing either kept the primary (min(29 + 7, 37)) or moved it there (min(37, 29), SM 0)
    CHECK(rep.r2.mapq == 36 || rep.r2.mapq == 29);
    CHECK_EQ(rep.r2.sm, 0);
    CHECK_EQ(rep.r2.xa, std::string("chrA,-311,40M,0;"));  // the other copy, not the final position

    const UnitResult& disc = res[kPairs + 2];
    REQUIRE(disc.r1.mapped && disc.r2.mapped);
    CHECK(!disc.pair.proper);
    CHECK_EQ(disc.r2.tid, 1);
    CHECK_EQ(int{disc.r1.mapq}, 37);
    CHECK_EQ(disc.r1.sm, 37);
    CHECK_EQ(disc.r1.am, 37);

    const UnitResult& lone = res[kPairs + 3];
    REQUIRE(lone.r1.mapped);
    CHECK(!lone.r2.mapped);
    CHECK(!lone.pair.proper);
    CHECK_EQ(int{lone.r1.mapq}, 37);
    CHECK_EQ(lone.r1.sm, 37);
    CHECK_EQ(lone.r1.am, 0);

    const EngineStats st = e.stats();
    CHECK_EQ(st.pairs, uint64_t{kPairs + 4});
    CHECK_EQ(st.proper, uint64_t{kPairs + 2});
    CHECK_EQ(st.sw_singletons_mated, uint64_t{1});

    // Without an estimate (too few pairs) pairs are bounded by --max-insert and nothing is rescued.
    const auto copy_unit = [](const ReadUnit& u) {
        ReadUnit c;
        c.id = u.id;
        c.paired = u.paired;
        c.r1 = make_read(u.r1.name, u.r1.seq, u.r1.kind);
        c.r2 = make_read(u.r2.name, u.r2.seq, u.r2.kind);
        return c;
    };
    std::vector<ReadUnit> few;
    for (const size_t i : {size_t{0}, size_t{1}, size_t{2}, size_t{3}, size_t{4}, kPairs}) few.push_back(copy_unit(units[i]));
    AlnOptions small = adna_options();
    small.max_insert = 200;
    Engine e2(f.prefix, small);
    e2.align_batch(few, res);
    CHECK(!e2.last_insert_size().ok);
    CHECK(!res[5].r2.mapped);
    for (size_t i = 0; i < 5; ++i) CHECK_EQ(res[i].pair.proper, truth[i].second + 40 - truth[i].first <= 200);
}

TEST_CASE("align.engine.merged_reads_and_pairs_share_one_length_model") {
    // Merged reads of 35-60 bp and 2x40 pairs of 100-200 bp molecules from chrA's unique parts: the
    // pairs are scored conditional on molecules longer than the merge limit (DESIGN §7.1).
    const Fixture& f = fixture();
    std::mt19937 rng(1357);
    const auto unique_at = [](size_t b, size_t e) {
        for (const size_t r : {size_t{300}, size_t{1200}, size_t{700}, size_t{1500}})
            if (b < r + 70 && e + 10 > r) return false;
        return true;
    };
    std::vector<ReadUnit> merged, pairs;
    std::vector<int32_t> merged_lengths;
    std::vector<std::pair<int64_t, int64_t>> truth;
    while (merged.size() < 150) {
        const size_t len = 35 + std::min<size_t>(25, static_cast<size_t>(std::geometric_distribution<int>(0.12)(rng)));
        const size_t start = rng() % (f.chr_a.size() - len);
        if (!unique_at(start, start + len)) continue;
        ReadUnit u;
        u.r1 = make_read("m" + std::to_string(merged.size()), f.chr_a.substr(start, len), ReadKind::Merged);
        merged.push_back(std::move(u));
        merged_lengths.push_back(static_cast<int32_t>(len));
    }
    while (pairs.size() < 30) {
        const size_t len = 100 + rng() % 101, start = rng() % (f.chr_a.size() - len);
        if (!unique_at(start, start + 40) || !unique_at(start + len - 40, start + len)) continue;
        ReadUnit u;
        u.paired = true;
        u.r1 = make_read("p" + std::to_string(pairs.size()), f.chr_a.substr(start, 40), ReadKind::Mate1);
        u.r2 = make_read(u.r1.name, dna::reverse_complement_copy(f.chr_a.substr(start + len - 40, 40)), ReadKind::Mate2);
        pairs.push_back(std::move(u));
        truth.emplace_back(start, start + len - 40);
    }
    const auto copy_of = [](const std::vector<ReadUnit>& v) {
        std::vector<ReadUnit> out;
        for (const ReadUnit& u : v) {
            ReadUnit c;
            c.id = out.size();
            c.paired = u.paired;
            c.r1 = make_read(u.r1.name, u.r1.seq, u.r1.kind);
            if (u.paired) c.r2 = make_read(u.r2.name, u.r2.seq, u.r2.kind);
            out.push_back(std::move(c));
        }
        return out;
    };
    std::vector<ReadUnit> mixed = copy_of(merged);
    for (ReadUnit& u : copy_of(pairs)) mixed.push_back(std::move(u));
    const auto pair_results = [&](const std::vector<UnitResult>& r) {
        return std::vector<UnitResult>(r.end() - static_cast<std::ptrdiff_t>(pairs.size()), r.end());
    };
    const auto same_pairs = [](const std::vector<UnitResult>& a, const std::vector<UnitResult>& b) {
        REQUIRE_EQ(a.size(), b.size());
        for (size_t i = 0; i < a.size(); ++i) {
            CHECK_EQ(a[i].pair.proper, b[i].pair.proper);
            for (int m = 0; m < 2; ++m) {
                const AlnResult& x = m ? a[i].r2 : a[i].r1;
                const AlnResult& y = m ? b[i].r2 : b[i].r1;
                CHECK_EQ(x.mapped, y.mapped);
                CHECK_EQ(x.pos, y.pos);
                CHECK_EQ(int{x.mapq}, int{y.mapq});
                CHECK_EQ(x.sm, y.sm);
                CHECK_EQ(x.xt, y.xt);
            }
        }
    };

    Engine e(f.prefix, adna_options());
    std::vector<UnitResult> res;
    e.align_batch(mixed, res);
    const InsertSizeEstimate est = e.last_insert_size();
    REQUIRE(est.ok);
    REQUIRE(est.model.lengths);
    const MoleculeLengthModel& ml = *est.model.lengths;
    CHECK_EQ(ml.n_merged(), uint64_t{150});
    CHECK_EQ(ml.n_pairs(), uint64_t{30});
    CHECK(ml.merge_limit() >= 50 && ml.merge_limit() <= 60);
    CHECK_EQ(ml.threshold(40, 40), int64_t{ml.merge_limit()} + 1);
    const std::vector<UnitResult> mixed_pairs = pair_results(res);
    for (size_t i = 0; i < pairs.size(); ++i) {
        const UnitResult& r = mixed_pairs[i];
        REQUIRE(r.r1.mapped && r.r2.mapped);
        CHECK_EQ(r.r1.pos, truth[i].first);
        CHECK_EQ(r.r2.pos, truth[i].second);
        CHECK(r.pair.proper);
    }
    for (size_t i = 0; i < merged.size(); ++i) CHECK_EQ(molecule_length_sample(mixed[i], res[i]), int64_t{merged_lengths[i]});

    // The merged reads in a batch of their own before the pairs, or only their lengths
    // (add_molecule_lengths, as --damage auto's reused results): the same model and pairs.
    {
        Engine e2(f.prefix, adna_options());
        std::vector<ReadUnit> m = copy_of(merged), p = copy_of(pairs);
        e2.submit(m);
        e2.submit(p);
        std::vector<ReadUnit> back;
        std::vector<UnitResult> r1, r2;
        e2.collect(back, r1);
        e2.collect(back, r2);
        same_pairs(mixed_pairs, r2);
        CHECK_EQ(e2.last_insert_size().model.lengths->n(), ml.n());
    }
    {
        Engine e3(f.prefix, adna_options());
        e3.add_molecule_lengths(merged_lengths);
        std::vector<UnitResult> r;
        e3.align_batch(copy_of(pairs), r);
        same_pairs(mixed_pairs, r);
        CHECK_EQ(e3.last_insert_size().model.lengths->n_merged(), uint64_t{150});
    }
    // --bwa-compat: merged reads are no samples of sampe's model.
    {
        AlnOptions compat = adna_options();
        compat.bwa_compat = true;
        Engine c1(f.prefix, compat), c2(f.prefix, compat);
        std::vector<UnitResult> a, b;
        c1.align_batch(copy_of(mixed), a);
        c2.align_batch(copy_of(pairs), b);
        same_pairs(pair_results(a), b);
        CHECK(!c1.last_insert_size().model.lengths);
        CHECK_EQ(c1.last_insert_size().n_good, c2.last_insert_size().n_good);
    }
}

// Random reads over the fixture: damage, other transitions, transversions, a few deletions and
// unrelated reads, on both strands.
std::vector<Read> damaged_fixture_reads(const Fixture& f, uint32_t seed) {
    std::mt19937 rng(seed);
    const std::string all = f.chr_a + f.chr_b + f.chr_u;
    std::vector<Read> reads;
    for (int i = 0; i < 120; ++i) {
        const size_t len = 25 + rng() % 80;
        std::string s = i % 6 == 5 ? random_dna(rng, len) : all.substr(rng() % (all.size() - len), len);
        for (char& c : s) {
            const unsigned x = rng() % 100;
            if (x < 12) c = c == 'C' ? 'T' : c == 'G' ? 'A' : c;     // damage
            else if (x < 14) c = c == 'A' ? 'G' : c == 'T' ? 'C' : c;  // other transitions
            else if (x < 15) c = "ACGT"[rng() & 3];
        }
        if (i % 9 == 0 && s.size() > 40) s.erase(15 + rng() % 15, 1 + rng() % 2);
        if (rng() & 1) s = dna::reverse_complement_copy(s);
        reads.push_back(make_read("t" + std::to_string(i), s));
    }
    return reads;
}

void check_same_result(const AlnResult& a, const AlnResult& b) {
    CHECK_EQ(a.mapped, b.mapped);
    CHECK_EQ(a.tid, b.tid);
    CHECK_EQ(a.pos, b.pos);
    CHECK_EQ(a.reverse, b.reverse);
    CHECK_EQ(int{a.mapq}, int{b.mapq});
    CHECK_EQ(a.x0, b.x0);
    CHECK_EQ(a.x1, b.x1);
    CHECK_EQ(a.xm, b.xm);
    CHECK_EQ(a.xo, b.xo);
    CHECK_EQ(a.xg, b.xg);
    CHECK_EQ(a.nm, b.nm);
    CHECK_EQ(a.n_damage, b.n_damage);
    CHECK_EQ(cigar_string(a.cigar), cigar_string(b.cigar));
    CHECK_EQ(a.md, b.md);
    CHECK_EQ(a.xa, b.xa);
}

TEST_CASE("align.engine.text_mode_changes_no_result") {
    // The search's text mode only prunes what cannot be accepted, so every reported field
    // must be the same with it off, in both scorings, iterative and (on short reads) with -N.
    // Text mode belongs to the backtracking search.
    const Fixture& f = fixture();
    const std::vector<Read> reads = damaged_fixture_reads(f, 31337);
    // At the default RY budget text mode rarely fires; at E = 0.02 (k_RY = D) it must save work.
    for (const double ry_err : {-1.0, 0.02})
    for (const bool compat : {false, true}) {
        for (const bool non_stop : {false, true}) {
            AlnOptions opt = adna_options();
            opt.search_mode = SearchMode::Backtrack;
            opt.ry_err = ry_err;
            opt.bwa_compat = compat;
            opt.non_stop = non_stop;
            if (non_stop) opt.max_top2 = INT_MAX;
            AlnOptions on = opt, off = opt;
            on.text_mode = TextMode::On;
            off.text_mode = TextMode::Off;
            Engine with(f.prefix, on), without(f.prefix, off);
            size_t mapped = 0, n = 0;
            for (const Read& r : reads) {
                if (non_stop && r.seq.size() > 45) continue;  // -N without text mode is slow
                ++n;
                const AlnResult a = with.align_read(r), b = without.align_read(r);
                mapped += a.mapped;
                check_same_result(a, b);
            }
            CHECK(mapped * (compat ? 3 : 2) > n);  // compat maps about 40%, the default about 80%
            CHECK_EQ(without.stats().located, uint64_t{0});
            if (ry_err > 0.0 || compat) {
                CHECK(with.stats().located > 0);
                CHECK(with.stats().popped < without.stats().popped);
            }
        }
    }
}

TEST_CASE("align.engine.seed_search_changes_no_result") {
    // The seed search enumerates the backtracking search's RY candidates with the same stop
    // rules (scheme_search.hpp), so every field must be the same, at the default budget and at
    // k_RY = D, in both scorings, with and without -N, and with extra pieces. With --hi-rows and
    // with --bwa-compat, auto keeps backtracking; scheme ignores the row filter and text mode.
    const Fixture& f = fixture();
    const std::vector<Read> reads = damaged_fixture_reads(f, 4242);
    for (const double ry_err : {-1.0, 0.02})
    for (const bool compat : {false, true})
    for (const bool non_stop : {false, true}) {
        AlnOptions opt = adna_options();
        opt.ry_err = ry_err;
        opt.bwa_compat = compat;
        opt.non_stop = non_stop;
        if (non_stop) opt.max_top2 = INT_MAX;
        AlnOptions bt = opt, sc = opt, extra = opt;
        bt.search_mode = SearchMode::Backtrack;
        sc.search_mode = SearchMode::Scheme;
        extra.search_mode = SearchMode::Scheme;
        extra.seed_extra = 2;
        Engine eb(f.prefix, bt), es(f.prefix, sc), ex(f.prefix, extra);
        size_t n = 0;
        for (const Read& r : reads) {
            if (non_stop && r.seq.size() > 45) continue;
            ++n;
            const AlnResult b = eb.align_read(r);
            check_same_result(es.align_read(r), b);
            check_same_result(ex.align_read(r), b);
        }
        CHECK_EQ(es.stats().scheme, uint64_t{n});
        CHECK_EQ(eb.stats().scheme, uint64_t{0});
    }
    // Where the seed search does not apply: -e and reads longer than an active seed (-l).
    AlnOptions e = adna_options();
    e.gape_mode = false;
    e.max_gape = 3;
    e.search_mode = SearchMode::Scheme;
    Engine ee(f.prefix, e);
    AlnOptions l = adna_options();
    l.seed_len = 32;
    Engine el(f.prefix, l);
    AlnOptions h = adna_options();
    h.hi_rows = 64;
    Engine eh(f.prefix, h);
    // --search auto: the seed search by default, backtracking with --bwa-compat (text mode counts
    // transitions there and prunes damaged reads in DNA); --search scheme forces it.
    AlnOptions a = adna_options();
    Engine ea(f.prefix, a);
    AlnOptions c = adna_options();
    c.bwa_compat = true;
    Engine ec(f.prefix, c);
    c.search_mode = SearchMode::Scheme;
    Engine ecs(f.prefix, c);
    for (size_t i = 0; i < 12; ++i) {
        ee.align_read(reads[i]);
        el.align_read(reads[i]);
        eh.align_read(reads[i]);
        ea.align_read(reads[i]);
        ec.align_read(reads[i]);
        ecs.align_read(reads[i]);
    }
    CHECK_EQ(ee.stats().scheme, uint64_t{0});
    CHECK(el.stats().scheme < el.stats().reads);
    CHECK_EQ(eh.stats().scheme, uint64_t{0});
    CHECK_EQ(ea.stats().scheme, ea.stats().reads);
    CHECK_EQ(ec.stats().scheme, uint64_t{0});
    CHECK_EQ(ecs.stats().scheme, ecs.stats().reads);
}

TEST_CASE("align.engine.seed_search_queue_limit") {
    // -m caps the seed search too (16 nodes per entry): a tiny -m aborts its searches, counted
    // in stats().aborted as the backtracking search's; the exact hit (stratum 0) still maps.
    const Fixture& f = fixture();
    const std::vector<Read> reads = damaged_fixture_reads(f, 4243);
    AlnOptions opt = adna_options();
    opt.search_mode = SearchMode::Scheme;
    opt.max_entries = 1;
    AlnOptions def = adna_options();
    def.search_mode = SearchMode::Scheme;
    Engine capped(f.prefix, opt), plain(f.prefix, def);
    for (size_t i = 0; i < 12; ++i) {
        capped.align_read(reads[i]);
        plain.align_read(reads[i]);
    }
    CHECK_EQ(capped.stats().scheme, capped.stats().reads);
    CHECK(capped.stats().aborted > 0);
    CHECK_EQ(plain.stats().aborted, uint64_t{0});
}

namespace {

/// An index `name` of one contig "c0" (random A/C/G/T background with `segments` planted at the
/// given offsets), built in `dir`; returns its prefix.
std::string planted_index(const TempDir& dir, const std::string& name, uint32_t seed, size_t n,
                          const std::vector<std::pair<size_t, std::string>>& segments) {
    std::mt19937 rng(seed);
    std::string seq = random_dna(rng, n);
    for (const auto& [at, s] : segments) seq.replace(at, s.size(), s);
    const std::string fasta = dir.file(name + ".fa");
    brewery_test::write_file(fasta, ">c0\n" + seq + "\n");
    const std::string prefix = dir.file(name);
    const LogLevel saved = log_level();
    set_log_level(LogLevel::Warning);
    build_index(fasta, prefix, IndexBuildOptions{});
    set_log_level(saved);
    return prefix;
}

}  // namespace

TEST_CASE("align.engine.window_locus_with_costlier_alignment") {
    // A locus can be in the window only through an alignment that its gapped window does not
    // return first (ORACLE.md §2.7). Read: locus A with one inserted base (21M1I9M, S = 110).
    // Locus B = A with its last base changed by a transition: 21M1I9M with one more mismatch
    // (S = 140, 2 differences, in the window), but also 31M with 6 mismatches (S = 130, 4
    // differences, beyond the window d* + 1 = 2). With -n 4 and an RY budget >= 2 the RY search
    // reaches B through both paths and the gapped window yields the 31M first; B must still count
    // (X1 = 1, MAPQ 23), as with an RY budget of 1 (which excludes the 31M) and in bwa
    // (fuzz round 50078). Constant and positional models alike.
    TempDir dir;
    const std::string a = "GTAAACGATATATTTCGTACCTAGTTCATAATTTAGTATTTAATAGATAGATTCTAGTTCTAAATTTATAAAAAGTTAACATTAGAGATTC";
    const std::string b = "GTAAACGATATATTTCGTACCTAGTTCATAATTTAGTATTTAATAGATAGATTCTAGTTTTAAATTTATAAAAAGTTAACATTAGAGATTC";
    const std::string prefix = planted_index(dir, "w", 50078, 3000, {{500, a}, {2000, b}});
    const Read r = make_read("l2_143", "ATTTAGTATTTAATAGATAGATTTCTAGTTC", ReadKind::Mate2);
    for (const double decay : {0.0, 1.0}) {
        for (const int ry : {1, 2, 3}) {
            AlnOptions opt = adna_options();
            opt.fnr = -1.0;
            opt.max_diff = 4;
            opt.ry_max_diff = ry;
            opt.early_stop = false;
            opt.damage_decay = decay;
            opt.damage_floor = 0.3;
            Engine e(prefix, opt);
            const AlnResult res = e.align_read(r);
            REQUIRE(res.mapped);
            CHECK_EQ(res.pos, int64_t{530});
            CHECK_EQ(cigar_string(res.cigar), std::string("21M1I9M"));
            CHECK_EQ(res.x0, 1);
            CHECK_EQ(res.x1, 1);
            CHECK_EQ(static_cast<int>(res.mapq), 23);
        }
    }
}

TEST_CASE("align.engine.positional_mapq_near_ties") {
    // The positional model separates loci that differ only in where a damage event sits; the MAPQ
    // cap (DESIGN §5.6) keeps such near-ties near 0 instead of bwa's 23 for c1 = 1, c2 = 1. Read:
    // T at positions 3 and 4; locus A has C at 3, locus B C at 4 (one C->T each). With decay 0.3
    // the costs are 10 and 11: R = 10^-0.1, cap round(10 log10(1 + 1/R)) = 4. Constant model: a
    // tie (X0 = 2, MAPQ 0). A locus that is one transversion worse leaves bwa's MAPQ (23).
    TempDir dir;
    std::mt19937 rng(7);
    std::string core = random_dna(rng, 40);
    core[3] = 'T';
    core[4] = 'T';
    const std::string read_seq = core;
    std::string la = core, lb = core;
    la[3] = 'C';
    lb[4] = 'C';
    std::string lc = la;  // A with a transversion in the middle
    lc[20] = lc[20] == 'A' || lc[20] == 'G' ? 'C' : 'A';
    for (const bool reverse : {false, true}) {
        const auto planted = [&](const std::string& s) { return reverse ? dna::reverse_complement_copy(s) : s; };
        const std::string near_tie = planted_index(dir, reverse ? "tie_r" : "tie_f", 11, 1600, {{500, planted(la)}, {1040, planted(lb)}});
        const std::string mismatch = planted_index(dir, reverse ? "mm_r" : "mm_f", 11, 1600, {{500, planted(la)}, {1040, planted(lc)}});
        for (const double decay : {0.0, 0.3}) {
            AlnOptions opt = adna_options();
            opt.damage_decay = decay;
            {
                Engine e(near_tie, opt);
                const AlnResult res = e.align_read(make_read("r", read_seq));
                REQUIRE(res.mapped);
                if (decay == 0.0) {
                    CHECK_EQ(res.x0, 2);
                    CHECK_EQ(static_cast<int>(res.mapq), 0);
                } else {
                    CHECK_EQ(res.x0, 1);
                    CHECK_EQ(res.x1, 1);
                    CHECK_EQ(static_cast<int>(res.mapq), 4);
                }
            }
            {
                Engine e(mismatch, opt);
                const AlnResult res = e.align_read(make_read("r", read_seq));
                REQUIRE(res.mapped);
                CHECK_EQ(res.x0, 1);
                CHECK_EQ(res.x1, 1);
                CHECK_EQ(static_cast<int>(res.mapq), 23);
            }
        }
    }
}

TEST_CASE("align.engine.positional_profile_ignores_quality_trimming") {
    // -q trims bases, not the molecule: the 3' damage curve starts at the read's last base as
    // sequenced. A 50 bp merged read whose last 10 bases are trimmed (Q2) carries five G->A 10-14
    // bases from its 3' end, beyond what the floor-rate tail allows: it must be rejected like the
    // same read at full quality, while its 40 bp prefix (where the events are terminal) maps.
    TempDir dir;
    std::mt19937 rng(3);
    std::string loc;
    for (int i = 0; i < 25; ++i) loc += "AT"[rng() & 1];
    loc += std::string(15, 'G');
    for (int i = 0; i < 10; ++i) loc += "AT"[rng() & 1];
    std::string bg;
    for (int i = 0; i < 400; ++i) bg += "AT"[rng() & 1];
    std::string read_seq = loc;
    for (int i = 35; i < 40; ++i) read_seq[static_cast<size_t>(i)] = 'A';
    const std::string fasta = dir.file("t.fa");
    brewery_test::write_file(fasta, ">chrT\n" + bg + loc + bg + "\n");
    const std::string prefix = dir.file("t");
    {
        const LogLevel saved = log_level();
        set_log_level(LogLevel::Warning);
        build_index(fasta, prefix, IndexBuildOptions{});
        set_log_level(saved);
    }
    AlnOptions opt = adna_options();
    opt.damage = 0.5;
    opt.damage_decay = 0.2;
    opt.trim_qual = 20;
    Engine e(prefix, opt);
    Read trimmed = make_read("trimq", read_seq);
    trimmed.qual.assign(50, 40);
    std::fill(trimmed.qual.begin() + 40, trimmed.qual.end(), uint8_t{2});
    Read full = make_read("full", read_seq);
    full.qual.assign(50, 40);
    Read prefix40 = make_read("prefix40", read_seq.substr(0, 40));
    prefix40.qual.assign(40, 40);
    CHECK(!e.align_read(trimmed).mapped);
    CHECK(!e.align_read(full).mapped);
    const AlnResult p = e.align_read(prefix40);
    CHECK(p.mapped);
    CHECK_EQ(p.pos, int64_t{400});
}

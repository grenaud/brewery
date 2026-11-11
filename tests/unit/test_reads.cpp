#include "io/reads.hpp"
#include "util/error.hpp"

#include "helpers.hpp"

#include <algorithm>

using namespace brewery;
using namespace brewery_test;

namespace {

constexpr const char* kQ4 = "IIII";

std::string sam_line(const std::string& name, int flag, const std::string& seq = "ACGT",
                     const std::string& qual = kQ4, const std::string& tags = "") {
    std::string l = name + "\t" + std::to_string(flag) + "\t*\t0\t0\t*\t*\t0\t0\t" + seq + "\t" + qual;
    if (!tags.empty()) l += "\t" + tags;
    return l + "\n";
}

std::vector<ReadUnit> read_units(ReadSource& src) {
    std::vector<ReadUnit> units;
    ReadUnit u;
    while (src.next(u)) units.push_back(std::move(u));
    return units;
}

std::vector<ReadUnit> read_units(const std::string& path, const ReadSourceOptions& opt = {}) {
    ReadSource src(path, opt);
    return read_units(src);
}

std::string qual_string(const Read& r) {
    std::string s;
    for (uint8_t q : r.qual) s += static_cast<char>(q + 33);
    return s;
}

}  // namespace

TEST_CASE("io.reads.sam_pairing_rules") {
    TempDir tmp;
    const std::string sam = "@CO\tpairing test\n" +
                            sam_line("single", 4) +              // 0: single
                            sam_line("p1", 77) + sam_line("p1", 141) +  // 1: pair
                            sam_line("lone", 77) +               // 2: lone mate (next is single)
                            sam_line("s2", 4) +                  // 3: single
                            sam_line("rev", 141) + sam_line("rev", 77) +  // 4: pair, mate 2 first
                            sam_line("x", 77) + sam_line("y", 141) +      // 5,6: names differ -> lone x 2
                            sam_line("d", 77) + sam_line("d", 77) +       // 7,8: both R1 -> lone x 2
                            sam_line("sec", 77) + sam_line("sec", 256 + 77) +  // secondary skipped...
                            sam_line("sup", 2048 + 4) + sam_line("sec", 141) +  // ...so this pairs: 9
                            sam_line("tail", 141);               // 10: lone mate at EOF
    write_file(tmp.file("in.sam"), sam);
    ReadSource src(tmp.file("in.sam"));
    CHECK(src.format() == InputFormat::Sam);
    const std::vector<ReadUnit> u = read_units(src);
    REQUIRE_EQ(u.size(), size_t{11});
    for (size_t i = 0; i < u.size(); ++i) CHECK_EQ(u[i].id, static_cast<uint64_t>(i));

    CHECK(!u[0].paired);
    CHECK(u[0].r1.kind == ReadKind::Single);
    CHECK(u[1].paired);
    CHECK(!u[1].mate2_first);
    CHECK(u[1].r1.kind == ReadKind::Mate1);
    CHECK(u[1].r2.kind == ReadKind::Mate2);
    CHECK_EQ(u[1].r1.input_flag(), uint16_t{77});
    CHECK(!u[2].paired);
    CHECK_EQ(u[2].r1.name, std::string("lone"));
    CHECK_EQ(u[2].r1.lone_mate, uint8_t{1});
    CHECK_EQ(u[3].r1.name, std::string("s2"));
    CHECK(u[4].paired);
    CHECK(u[4].mate2_first);
    CHECK_EQ(u[4].r1.input_flag(), uint16_t{77});  // canonical slots: r1 = mate 1
    CHECK_EQ(u[4].r2.input_flag(), uint16_t{141});
    CHECK(!u[5].paired);
    CHECK(!u[6].paired);
    CHECK_EQ(u[6].r1.lone_mate, uint8_t{2});
    CHECK(!u[7].paired);
    CHECK(!u[8].paired);
    CHECK(u[9].paired);
    CHECK_EQ(u[9].r1.name, std::string("sec"));
    CHECK(!u[10].paired);
    CHECK_EQ(u[10].r1.lone_mate, uint8_t{2});

    const ReadSourceStats& s = src.stats();
    CHECK_EQ(s.records, uint64_t{16});
    CHECK_EQ(s.units, uint64_t{11});
    CHECK_EQ(s.pairs, uint64_t{3});
    CHECK_EQ(s.single, uint64_t{8});
    CHECK_EQ(s.lone_mates, uint64_t{6});
    CHECK_EQ(s.skipped_secondary, uint64_t{1});
    CHECK_EQ(s.skipped_supplementary, uint64_t{1});
    CHECK(src.header() != nullptr);
    CHECK(src.header_text().find("@CO\tpairing test") != std::string::npos);
}

TEST_CASE("io.reads.reverse_strand_restored") {
    TempDir tmp;
    const std::string sam = "@SQ\tSN:chr\tLN:100\n"
                            "fwd\t0\tchr\t10\t30\t6M\t*\t0\t0\tAACGTT\tABCDEF\tNM:i:0\n"
                            "rev\t16\tchr\t20\t30\t6M\t*\t0\t0\tAAACGT\tABCDEF\tNM:i:1\n"
                            "unm\t20\t*\t0\t0\t*\t*\t0\t0\tGGGT\tABCD\n";  // unmapped but 0x10: restored too
    write_file(tmp.file("in.sam"), sam);
    const auto u = read_units(tmp.file("in.sam"));
    REQUIRE_EQ(u.size(), size_t{3});
    CHECK_EQ(u[0].r1.seq, std::string("AACGTT"));
    CHECK_EQ(qual_string(u[0].r1), std::string("ABCDEF"));
    CHECK_EQ(u[1].r1.seq, std::string("ACGTTT"));
    CHECK_EQ(qual_string(u[1].r1), std::string("FEDCBA"));
    CHECK_EQ(u[2].r1.seq, std::string("ACCC"));
    CHECK_EQ(qual_string(u[2].r1), std::string("DCBA"));
    REQUIRE(u[1].r1.record != nullptr);
    CHECK_EQ(u[1].r1.record->core.flag, uint16_t{16});  // original record untouched
}

TEST_CASE("io.reads.missing_qualities_and_iupac") {
    TempDir tmp;
    write_file(tmp.file("in.sam"), sam_line("noq", 4, "ACRT", "*") + sam_line("eq", 4, "AC=T", kQ4));
    const auto u = read_units(tmp.file("in.sam"));
    REQUIRE_EQ(u.size(), size_t{2});
    CHECK(!u[0].r1.has_qual());
    CHECK_EQ(u[0].r1.seq, std::string("ACRT"));
    CHECK_EQ(u[1].r1.seq, std::string("ACNT"));
    CHECK_EQ(u[1].r1.qual.size(), size_t{4});
    CHECK_EQ(u[1].r1.qual[0], uint8_t{40});
}

TEST_CASE("io.reads.merged_detection_bam") {
    TempDir tmp;
    const std::string sam = sam_line("ff2", 4, "ACGT", kQ4, "FF:i:2") + sam_line("ff3", 4, "ACGT", kQ4, "FF:i:3") +
                            sam_line("ff1", 4, "ACGT", kQ4, "FF:i:1") + sam_line("M_ar", 4) +
                            sam_line("MT_ar", 4) + sam_line("T_bh", 4) + sam_line("plain", 4) +
                            sam_line("pp", 77, "ACGT", kQ4, "FF:i:2") + sam_line("pp", 141);
    write_file(tmp.file("in.sam"), sam);
    ReadSource src(tmp.file("in.sam"));
    const auto u = read_units(src);
    REQUIRE_EQ(u.size(), size_t{8});
    CHECK(u[0].r1.kind == ReadKind::Merged);
    CHECK(u[1].r1.kind == ReadKind::Merged);
    CHECK(u[2].r1.kind == ReadKind::Single);
    CHECK(u[2].r1.trimmed);
    CHECK(u[3].r1.kind == ReadKind::Merged);
    CHECK_EQ(u[3].r1.name, std::string("M_ar"));  // the name is not changed
    CHECK(u[4].r1.kind == ReadKind::Merged);
    CHECK(u[5].r1.kind == ReadKind::Single);
    CHECK(u[5].r1.trimmed);
    CHECK(u[6].r1.kind == ReadKind::Single);
    CHECK(!u[6].r1.trimmed);
    CHECK(u[7].paired);
    CHECK(u[7].r1.kind == ReadKind::Mate1);  // pairing wins over FF
    CHECK_EQ(src.stats().merged, uint64_t{4});
    CHECK_EQ(src.stats().single, uint64_t{3});
}

TEST_CASE("io.reads.qcfail_and_duplicates_are_read") {
    TempDir tmp;
    write_file(tmp.file("in.sam"), sam_line("qc", 4 + 512) + sam_line("dup", 4 + 1024) + sam_line("p", 77 + 512) +
                                       sam_line("p", 141 + 512));
    const auto u = read_units(tmp.file("in.sam"));
    REQUIRE_EQ(u.size(), size_t{3});
    CHECK_EQ(u[0].r1.input_flag(), uint16_t{516});
    CHECK_EQ(u[1].r1.input_flag(), uint16_t{1028});
    CHECK(u[2].paired);
}

TEST_CASE("io.reads.empty_header_bam") {
    // MPI raw BAM: no header text, n_ref = 0, adjacent R1/R2 with XI/YI/XJ/YJ.
    ReadSource src(data_dir() + "/rawAncientDNA.200.bam");
    CHECK(src.format() == InputFormat::Bam);
    REQUIRE(src.header() != nullptr);
    CHECK_EQ(sam_hdr_nref(src.header()), 0);
    CHECK(src.header_text().empty());
    const auto u = read_units(src);
    REQUIRE_EQ(u.size(), size_t{100});
    CHECK_EQ(src.stats().pairs, uint64_t{100});
    CHECK_EQ(src.stats().records, uint64_t{200});
    CHECK_EQ(u[0].r1.name, std::string("SN7001204_0130_AC0M6HACXX_PEdi_SS_L9302_L9303_1:1:1103:14422:76585"));
    CHECK_EQ(u[0].r1.seq.substr(0, 10), std::string("CAAGCTGGGC"));
    CHECK_EQ(u[0].r1.length(), size_t{95});
    CHECK(bam_aux_get(u[0].r1.record.get(), "XI") != nullptr);
    CHECK(bam_aux_get(u[0].r2.record.get(), "YJ") != nullptr);
}

TEST_CASE("io.reads.leehom_mixed_bam") {
    ReadSourceOptions opt;
    opt.threads = 2;
    ReadSource src(data_dir() + "/leeHom.200.bam", opt);
    const auto u = read_units(src);
    const ReadSourceStats& s = src.stats();
    CHECK_EQ(s.records, uint64_t{150});
    CHECK_EQ(s.merged, uint64_t{50});
    CHECK_EQ(s.pairs, uint64_t{50});
    CHECK_EQ(s.single, uint64_t{0});
    CHECK_EQ(s.lone_mates, uint64_t{0});
    REQUIRE_EQ(u.size(), size_t{100});
    CHECK(u[0].r1.kind == ReadKind::Merged);
    CHECK(u[1].paired);
    size_t qc_pairs = 0;
    for (const ReadUnit& x : u)
        if (x.paired && (x.r1.input_flag() & BAM_FQCFAIL) && (x.r2.input_flag() & BAM_FQCFAIL)) ++qc_pairs;
    CHECK_EQ(qc_pairs, size_t{1});
    CHECK(src.header_text().find("@PG\tID:leeHom") != std::string::npos);
}

TEST_CASE("io.reads.fastq_single_file") {
    TempDir tmp;
    const std::string fq = "@r1/1 1:N:0:ACGT\nacgtn\n+\n!+5?I\n"
                           "@M_merged\nACGT\n+\nIIII\n"
                           "@fp 1:N:0:GATCAG merged_150_15\nAC.T\n+\nIIII\n"
                           "@T_trim\nAAAA\n+\nIIII\n";
    write_file(tmp.file("in.fq"), fq);
    ReadSource src(tmp.file("in.fq"));
    CHECK(src.format() == InputFormat::Fastq);
    CHECK(src.header() == nullptr);
    const auto u = read_units(src);
    REQUIRE_EQ(u.size(), size_t{4});
    CHECK(!u[0].paired);  // /1 without -p: single-end, as bwa aln
    CHECK_EQ(u[0].r1.name, std::string("r1"));
    CHECK_EQ(u[0].r1.seq, std::string("ACGTN"));
    REQUIRE_EQ(u[0].r1.qual.size(), size_t{5});
    CHECK_EQ(u[0].r1.qual[0], uint8_t{0});
    CHECK_EQ(u[0].r1.qual[1], uint8_t{10});
    CHECK_EQ(u[0].r1.qual[4], uint8_t{40});
    CHECK(u[0].r1.kind == ReadKind::Single);
    CHECK(u[1].r1.kind == ReadKind::Merged);
    CHECK(u[2].r1.kind == ReadKind::Merged);
    CHECK_EQ(u[2].r1.seq, std::string("ACNT"));
    CHECK(u[3].r1.trimmed);
    CHECK(u[0].r1.record == nullptr);
}

TEST_CASE("io.reads.fastq_gz_matches_bam") {
    // The FASTQ twins of the MPI test data hold the same reads as the BAM.
    ReadSource fq(data_dir() + "/rawAncientDNA.100_r1.fq.gz", data_dir() + "/rawAncientDNA.100_r2.fq.gz");
    CHECK(fq.is_paired_fastq());
    ReadSource bam(data_dir() + "/rawAncientDNA.200.bam");
    const auto a = read_units(fq);
    const auto b = read_units(bam);
    REQUIRE_EQ(a.size(), size_t{100});
    REQUIRE_EQ(b.size(), size_t{100});
    for (size_t i = 0; i < a.size(); ++i) {
        CHECK(a[i].paired);
        CHECK_EQ(a[i].r1.name, b[i].r1.name);
        CHECK_EQ(a[i].r1.seq, b[i].r1.seq);
        CHECK(a[i].r1.qual == b[i].r1.qual);
        CHECK_EQ(a[i].r2.seq, b[i].r2.seq);
        CHECK(a[i].r2.qual == b[i].r2.qual);
        CHECK(a[i].r2.kind == ReadKind::Mate2);
    }
}

TEST_CASE("io.reads.two_file_errors") {
    TempDir tmp;
    write_file(tmp.file("r1.fq"), "@a/1\nACGT\n+\nIIII\n@b/1\nACGT\n+\nIIII\n");
    write_file(tmp.file("r2_short.fq"), "@a/2\nACGT\n+\nIIII\n");
    write_file(tmp.file("r2_names.fq"), "@a/2\nACGT\n+\nIIII\n@c/2\nACGT\n+\nIIII\n");
    {
        ReadSource src(tmp.file("r1.fq"), tmp.file("r2_short.fq"));
        CHECK_THROWS_AS(read_units(src), Error);
    }
    {
        ReadSource src(tmp.file("r1.fq"), tmp.file("r2_names.fq"));
        CHECK_THROWS_AS(read_units(src), Error);
    }
    CHECK_THROWS_AS(ReadSource(data_dir() + "/rawAncientDNA.200.bam", tmp.file("r1.fq")), Error);
    CHECK_THROWS_AS(ReadSource(tmp.file("r1.fq"), data_dir() + "/rawAncientDNA.200.bam"), Error);
}

TEST_CASE("io.reads.interleaved_smart_pairing") {
    TempDir tmp;
    const std::string fq = "@p1/1\nAAAA\n+\nIIII\n@p1/2\nCCCC\n+\nIIII\n"  // pair
                           "@M_m1\nGGGG\n+\nIIII\n"                         // merged single
                           "@p2\nAAAA\n+\nIIII\n@p2\nTTTT\n+\nIIII\n"      // pair without suffixes
                           "@lone/1\nACAC\n+\nIIII\n"                      // lone mate
                           "@p3/2\nGTGT\n+\nIIII\n@p3/1\nCACA\n+\nIIII\n"  // pair, mate 2 first
                           "@x/1\nAAAA\n+\nIIII\n@x/1\nAAAA\n+\nIIII\n";   // same segment twice: 2 lone
    write_file(tmp.file("il.fq"), fq);
    ReadSourceOptions opt;
    opt.interleaved = true;
    ReadSource src(tmp.file("il.fq"), opt);
    const auto u = read_units(src);
    REQUIRE_EQ(u.size(), size_t{7});
    CHECK(u[0].paired);
    CHECK_EQ(u[0].r1.seq, std::string("AAAA"));
    CHECK_EQ(u[0].r2.seq, std::string("CCCC"));
    CHECK(!u[1].paired);
    CHECK(u[1].r1.kind == ReadKind::Merged);
    CHECK(u[2].paired);
    CHECK_EQ(u[2].r2.seq, std::string("TTTT"));
    CHECK(!u[3].paired);
    CHECK_EQ(u[3].r1.lone_mate, uint8_t{1});
    CHECK(u[4].paired);
    CHECK(u[4].mate2_first);
    CHECK_EQ(u[4].r1.seq, std::string("CACA"));
    CHECK_EQ(u[4].r2.seq, std::string("GTGT"));
    CHECK(!u[5].paired);
    CHECK(!u[6].paired);
    CHECK_EQ(src.stats().lone_mates, uint64_t{3});
    CHECK_EQ(src.stats().pairs, uint64_t{3});
}

TEST_CASE("io.reads.barcode_illumina13_casava") {
    TempDir tmp;
    // Phred+64: 'h' = Q40, '@' = Q0, ';' = Solexa -5 -> clamped to 0.
    write_file(tmp.file("in.fq"), "@a 1:N:0:X\nACGTTT\n+\nh@hhh;\n"
                                  "@b 1:Y:0:X\nACGTTT\n+\nhhhhhh\n"
                                  "@c\nACG\n+\nhhh\n");  // not longer than the barcode
    ReadSourceOptions opt;
    opt.barcode_len = 3;
    opt.illumina13 = true;
    opt.casava_filter = true;
    ReadSource src(tmp.file("in.fq"), opt);
    const auto u = read_units(src);
    REQUIRE_EQ(u.size(), size_t{1});
    CHECK_EQ(u[0].r1.barcode, std::string("AcG"));  // low-quality barcode base lower-cased (bwa)
    CHECK_EQ(u[0].r1.seq, std::string("TTT"));
    REQUIRE_EQ(u[0].r1.qual.size(), size_t{3});
    CHECK_EQ(u[0].r1.qual[0], uint8_t{40});
    CHECK_EQ(u[0].r1.qual[2], uint8_t{0});
    CHECK_EQ(src.stats().skipped_filtered, uint64_t{1});
    CHECK_EQ(src.stats().skipped_short, uint64_t{1});
}

TEST_CASE("io.reads.fasta_and_empty_inputs") {
    TempDir tmp;
    write_file(tmp.file("in.fa"), ">a\nACGT\n>b\nGG\nTT\n");
    write_file(tmp.file("empty"), "");
    const auto fa = read_units(tmp.file("in.fa"));
    REQUIRE_EQ(fa.size(), size_t{2});
    CHECK(!fa[0].r1.has_qual());
    CHECK_EQ(fa[1].r1.seq, std::string("GGTT"));
    ReadSource empty(tmp.file("empty"));
    CHECK(empty.format() == InputFormat::Empty);
    CHECK(read_units(empty).empty());
}

TEST_CASE("io.reads.batches_keep_order") {
    ReadSource src(data_dir() + "/leeHom.200.bam");
    std::vector<ReadUnit> batch;
    uint64_t expected_id = 0;
    size_t n_batches = 0;
    while (src.next_batch(batch, 7) > 0) {
        ++n_batches;
        CHECK(batch.size() <= size_t{7});
        for (const ReadUnit& x : batch) CHECK_EQ(x.id, expected_id++);
    }
    CHECK_EQ(expected_id, uint64_t{100});
    CHECK_EQ(n_batches, size_t{15});

    ReadSource src2(data_dir() + "/rawAncientDNA.200.bam");
    CHECK_EQ(src2.next_batch(batch, 1000, 400), size_t{3});  // 3 pairs x 190 bases >= 400
}

TEST_CASE("io.reads.open_errors") {
    TempDir tmp;
    CHECK_THROWS_AS(ReadSource("/nonexistent/brewery/in.bam"), Error);
    write_file(tmp.file("garbage.bin"), std::string("\x01\x02\x03\x04\x05\x06\x07\x08\x00\xff", 10));
    CHECK_THROWS_AS(ReadSource(tmp.file("garbage.bin")), Error);
    write_file(tmp.file("trunc.fq"), "@a\nACGT\n+\nII");
    {
        ReadSource src(tmp.file("trunc.fq"));
        CHECK_THROWS_AS(read_units(src), Error);
    }
    // A truncated BAM (cut in the middle of the BGZF stream) is an error, not EOF.
    const std::string bam = read_file(data_dir() + "/rawAncientDNA.200.bam");
    write_file(tmp.file("trunc.bam"), bam.substr(0, bam.size() / 2));
    {
        ReadSource src(tmp.file("trunc.bam"));
        CHECK_THROWS_AS(read_units(src), Error);
    }
}

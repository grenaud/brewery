#include "io/output.hpp"
#include "io/reads.hpp"
#include "util/error.hpp"

#include "helpers.hpp"

#include <stdexcept>

using namespace brewery;
using namespace brewery_test;

namespace {

const std::vector<RefSeq> kRefs = {{"chr1", 1000}, {"chr2", 500}};

/// Header text lines of a built header.
std::vector<std::string> header_lines(const sam_hdr_t* h) {
    const std::string text(sam_hdr_str(const_cast<sam_hdr_t*>(h)), sam_hdr_length(const_cast<sam_hdr_t*>(h)));
    std::vector<std::string> lines;
    size_t i = 0;
    while (i < text.size()) {
        size_t j = text.find('\n', i);
        if (j == std::string::npos) j = text.size();
        lines.push_back(text.substr(i, j - i));
        i = j + 1;
    }
    return lines;
}

size_t index_of_prefix(const std::vector<std::string>& lines, const std::string& prefix) {
    for (size_t i = 0; i < lines.size(); ++i)
        if (lines[i].compare(0, prefix.size(), prefix) == 0) return i;
    return std::string::npos;
}

AlnResult mapped(int32_t tid, int64_t pos, bool reverse, std::vector<uint32_t> cigar = {}) {
    AlnResult a;
    a.mapped = true;
    a.tid = tid;
    a.pos = pos;
    a.reverse = reverse;
    a.mapq = 37;
    a.cigar = std::move(cigar);
    a.xt = 'U';
    a.x0 = 1;
    a.x1 = 0;
    return a;
}

/// Read backed by an input record, as ReadSource produces for BAM input.
Read read_from_sam(sam_hdr_t* h, const std::string& line, ReadKind kind = ReadKind::Single) {
    BamPtr b = parse_record(h, line);
    Read r;
    r.name = bam_get_qname(b.get());
    r.seq = seq_of(b.get());
    r.qual = qual_of(b.get());
    if (!r.qual.empty() && r.qual[0] == 0xff) r.qual.clear();
    r.kind = kind;
    r.record = std::move(b);
    return r;
}

}  // namespace

TEST_CASE("io.output.format_resolution") {
    WriterOptions o;
    CHECK(resolve_output_format(o) == OutputFormat::Sam);
    o.path = "out.bam";
    CHECK(resolve_output_format(o) == OutputFormat::Bam);
    o.path = "out.sam";
    CHECK(resolve_output_format(o) == OutputFormat::Sam);
    o.format = OutputFormat::UncompressedBam;
    CHECK(resolve_output_format(o) == OutputFormat::UncompressedBam);
}

TEST_CASE("io.output.read_group_parsing") {
    const ReadGroup rg = parse_read_group("@RG\\tID:lib1\\tSM:neandertal");
    CHECK_EQ(rg.line, std::string("@RG\tID:lib1\tSM:neandertal"));
    CHECK_EQ(rg.id, std::string("lib1"));
    CHECK_EQ(parse_read_group("@RG\tID:x").id, std::string("x"));
    CHECK_THROWS_AS(parse_read_group("ID:x"), UsageError);
    CHECK_THROWS_AS(parse_read_group("@RG\\tSM:x"), UsageError);
    CHECK_THROWS_AS(parse_read_group("@RG\\tID:x\nfoo"), UsageError);
}

TEST_CASE("io.output.header_copies_and_chains_pg") {
    const std::string input = "@HD\tVN:1.4\tSO:queryname\n"
                              "@SQ\tSN:old\tLN:5\n"
                              "@RG\tID:A\tSM:s1\n"
                              "@PG\tID:bwa\tPN:bwa\n"
                              "@PG\tID:samtools\tPN:samtools\tPP:bwa\n"
                              "@CO\tfree text\n";
    WriterOptions o;
    o.program_version = "9.9";
    o.command_line = "brewery aln\tref in.bam";
    std::string rg_id = "unset";
    SamHeaderPtr h = build_output_header(kRefs, input, o, &rg_id);
    CHECK_EQ(rg_id, std::string(""));
    const auto lines = header_lines(h.get());
    REQUIRE(!lines.empty());
    CHECK_EQ(lines[0], std::string("@HD\tVN:1.6\tSO:unsorted"));
    CHECK_EQ(sam_hdr_nref(h.get()), 2);
    CHECK_EQ(std::string(sam_hdr_tid2name(h.get(), 1)), std::string("chr2"));
    CHECK_EQ(sam_hdr_tid2len(h.get(), 1), hts_pos_t{500});
    CHECK(index_of_prefix(lines, "@SQ\tSN:old") == std::string::npos);
    CHECK(index_of_prefix(lines, "@RG\tID:A\tSM:s1") != std::string::npos);
    CHECK(index_of_prefix(lines, "@PG\tID:bwa") != std::string::npos);
    CHECK(index_of_prefix(lines, "@PG\tID:samtools") != std::string::npos);
    const size_t pg = index_of_prefix(lines, "@PG\tID:brewery");
    REQUIRE(pg != std::string::npos);
    CHECK(lines[pg].find("\tPP:samtools") != std::string::npos);
    CHECK(lines[pg].find("\tPN:brewery") != std::string::npos);
    CHECK(lines[pg].find("\tVN:9.9") != std::string::npos);
    CHECK(lines[pg].find("\tCL:brewery aln ref in.bam") != std::string::npos);  // tab sanitised
    const size_t co = index_of_prefix(lines, "@CO\tfree text");
    REQUIRE(co != std::string::npos);
    CHECK(co > pg);
}

TEST_CASE("io.output.header_pg_id_clash_and_empty_input") {
    WriterOptions o;
    SamHeaderPtr h = build_output_header(kRefs, "@PG\tID:brewery\tPN:brewery\n", o, nullptr);
    const auto lines = header_lines(h.get());
    size_t n_pg = 0;
    for (const auto& l : lines)
        if (l.compare(0, 4, "@PG\t") == 0) ++n_pg;
    CHECK_EQ(n_pg, size_t{2});
    const std::string last_pg = lines.back();
    CHECK(last_pg.compare(0, 15, "@PG\tID:brewery\t") != 0);  // a new, unique ID
    CHECK(last_pg.find("\tPP:brewery") != std::string::npos);

    SamHeaderPtr e = build_output_header({}, "", o, nullptr);
    const auto el = header_lines(e.get());
    REQUIRE_EQ(el.size(), size_t{2});
    CHECK(el[1].compare(0, 15, "@PG\tID:brewery\t") == 0);
    CHECK(el[1].find("PP:") == std::string::npos);
}

TEST_CASE("io.output.header_pg_description") {
    // @PG DS (the --damage auto estimate), with and without CL; tabs sanitised.
    WriterOptions o;
    o.program_version = "1";
    o.description = "--damage auto: rate 0.1234\t(converged)";
    auto pg_of = [&](const WriterOptions& w) {
        SamHeaderPtr h = build_output_header(kRefs, "", w, nullptr);
        const auto lines = header_lines(h.get());
        return lines[index_of_prefix(lines, "@PG\tID:brewery")];
    };
    std::string pg = pg_of(o);
    CHECK(pg.find("\tDS:--damage auto: rate 0.1234 (converged)") != std::string::npos);
    CHECK(pg.find("\tCL:") == std::string::npos);
    o.command_line = "brewery aln --damage auto";
    pg = pg_of(o);
    CHECK(pg.find("\tCL:brewery aln --damage auto\tDS:--damage auto: rate 0.1234") != std::string::npos);
    o.description.clear();
    CHECK(pg_of(o).find("DS:") == std::string::npos);
}

TEST_CASE("io.output.header_read_group_option") {
    WriterOptions o;
    o.read_group = "@RG\\tID:new\\tSM:x";
    std::string rg_id;
    SamHeaderPtr h = build_output_header(kRefs, "@RG\tID:old\n", o, &rg_id);
    CHECK_EQ(rg_id, std::string("new"));
    const auto lines = header_lines(h.get());
    CHECK(index_of_prefix(lines, "@RG\tID:old") != std::string::npos);
    CHECK(index_of_prefix(lines, "@RG\tID:new\tSM:x") != std::string::npos);
    // Same ID as the input: the input's line is kept, not duplicated.
    o.read_group = "@RG\\tID:old\\tSM:y";
    SamHeaderPtr h2 = build_output_header(kRefs, "@RG\tID:old\n", o, &rg_id);
    CHECK_EQ(sam_hdr_count_lines(h2.get(), "RG"), 1);
}

TEST_CASE("io.output.unmapped_passthrough_and_stripping") {
    SamHeaderPtr in = make_header("");
    const Read r = read_from_sam(in.get(),
                                 "q1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTA\tABCDE\tXI:Z:TGCA\tNM:i:3\tMD:Z:5\tXT:A:U"
                                 "\tYD:i:2\tX0:i:1\tXA:Z:chr,+1,5M,0;\tFF:i:2\tZQ:Z:D\tAM:i:0\tYQ:i:1\tYI:Z:@@AA");
    RecordBuilder builder(kRefs);
    BamPtr out = make_bam();
    builder.build_single(r, AlnResult{}, out.get());
    SamHeaderPtr oh = build_output_header(kRefs, "", WriterOptions{}, nullptr);
    const auto f = record_fields(oh.get(), out.get());
    REQUIRE(f.size() >= 11);
    CHECK_EQ(f[0], std::string("q1"));
    CHECK_EQ(f[1], std::string("4"));
    CHECK_EQ(f[2], std::string("*"));
    CHECK_EQ(f[3], std::string("0"));
    CHECK_EQ(f[5], std::string("*"));
    CHECK_EQ(f[9], std::string("ACGTA"));
    CHECK_EQ(f[10], std::string("ABCDE"));
    const auto tags = aux_tags(out.get());
    CHECK((tags == std::vector<std::string>{"XI", "FF", "ZQ", "YI"}));
    CHECK_EQ(aux_text(oh.get(), out.get(), "XI"), std::string("XI:Z:TGCA"));
    CHECK_EQ(aux_text(oh.get(), out.get(), "FF"), std::string("FF:i:2"));
}

TEST_CASE("io.output.mapped_reverse_tags") {
    Read r = make_read("q", "ACGTT", {10, 11, 12, 13, 14});
    AlnResult a = mapped(1, 100, true);
    a.nm = 2;
    a.md = "1A3";
    a.xm = 2;
    a.xo = 0;
    a.xg = 0;
    a.x0 = 1;
    a.x1 = 3;
    a.n_damage = 1;
    RecordBuilder builder(kRefs);
    BamPtr out = make_bam();
    builder.build_single(r, a, out.get());
    SamHeaderPtr oh = build_output_header(kRefs, "", WriterOptions{}, nullptr);
    const auto f = record_fields(oh.get(), out.get());
    CHECK_EQ(f[1], std::string("16"));
    CHECK_EQ(f[2], std::string("chr2"));
    CHECK_EQ(f[3], std::string("101"));
    CHECK_EQ(f[4], std::string("37"));
    CHECK_EQ(f[5], std::string("5M"));
    CHECK_EQ(f[6], std::string("*"));
    CHECK_EQ(f[9], std::string("AACGT"));  // reverse-complemented
    CHECK_EQ(f[10], std::string("/.-,+"));  // reversed (Q14..Q10)
    const auto tags = aux_tags(out.get());
    CHECK((tags == std::vector<std::string>{"XT", "NM", "X0", "X1", "XM", "XO", "XG", "MD", "YD"}));
    CHECK_EQ(aux_text(oh.get(), out.get(), "XT"), std::string("XT:A:U"));
    CHECK_EQ(aux_text(oh.get(), out.get(), "NM"), std::string("NM:i:2"));
    CHECK_EQ(aux_text(oh.get(), out.get(), "X1"), std::string("X1:i:3"));
    CHECK_EQ(aux_text(oh.get(), out.get(), "MD"), std::string("MD:Z:1A3"));
    CHECK_EQ(aux_text(oh.get(), out.get(), "YD"), std::string("YD:i:1"));
}

TEST_CASE("io.output.optional_bwa_tags") {
    Read r = make_read("q", "ACGTT", {});
    AlnResult a = mapped(0, 0, false, {bam_cigar_gen(2, BAM_CMATCH), bam_cigar_gen(1, BAM_CINS), bam_cigar_gen(2, BAM_CMATCH)});
    a.xt = 'M';
    a.write_x1 = false;
    a.xn = 4;
    a.sm = 25;
    a.am = 0;
    a.xa = "chr1,-5,5M,1;";
    a.clip_len = 4;
    RecordBuilder builder(kRefs, "rg1");
    BamPtr out = make_bam();
    builder.build_single(r, a, out.get());
    SamHeaderPtr oh = build_output_header(kRefs, "", WriterOptions{}, nullptr);
    const auto f = record_fields(oh.get(), out.get());
    CHECK_EQ(f[5], std::string("2M1I2M"));
    CHECK_EQ(f[10], std::string("*"));  // no qualities
    const auto tags = aux_tags(out.get());
    CHECK((tags == std::vector<std::string>{"RG", "XC", "XT", "NM", "XN", "SM", "AM", "XM", "XO", "XG", "XA", "YD"}));
    CHECK_EQ(aux_text(oh.get(), out.get(), "XA"), std::string("XA:Z:chr1,-5,5M,1;"));
    CHECK_EQ(aux_text(oh.get(), out.get(), "XC"), std::string("XC:i:4"));
    CHECK_EQ(aux_text(oh.get(), out.get(), "RG"), std::string("RG:Z:rg1"));

    // An input RG tag wins over -r.
    SamHeaderPtr in = make_header("");
    const Read with_rg = read_from_sam(in.get(), "q2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:mine");
    builder.build_single(with_rg, AlnResult{}, out.get());
    CHECK_EQ(aux_text(oh.get(), out.get(), "RG"), std::string("RG:Z:mine"));
    CHECK_EQ(aux_tags(out.get()).size(), size_t{1});
}

TEST_CASE("io.output.engine_errors_are_logic_errors") {
    RecordBuilder builder(kRefs);
    BamPtr out = make_bam();
    Read r = make_read("q", "ACGT", {});
    CHECK_THROWS_AS(builder.build_single(r, mapped(0, 0, false, {bam_cigar_gen(5, BAM_CMATCH)}), out.get()),
                    std::logic_error);
    CHECK_THROWS_AS(builder.build_single(r, mapped(2, 0, false), out.get()), std::logic_error);
    CHECK_THROWS_AS(builder.build_single(r, mapped(1, 500, false), out.get()), std::logic_error);
    CHECK_NOTHROW(builder.build_single(r, mapped(1, 499, false), out.get()));
}

TEST_CASE("io.output.pair_fields") {
    RecordBuilder builder(kRefs);
    BamPtr out = make_bam();
    Read m1 = make_read("p", "AAAAAAAAAA", {}, ReadKind::Mate1);
    Read m2 = make_read("p", "CCCCCCCCCC", {}, ReadKind::Mate2);
    PairInfo proper{true};

    // Both mapped, FR: m1 forward at 100, m2 reverse at 300 (10 bp): TLEN = 310 - 100.
    AlnResult a1 = mapped(0, 100, false), a2 = mapped(0, 300, true);
    builder.build_mate(m1, a1, m2, a2, proper, out.get());
    CHECK_EQ(out->core.flag, uint16_t{BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FMREVERSE | BAM_FREAD1});
    CHECK_EQ(out->core.mtid, 0);
    CHECK_EQ(out->core.mpos, hts_pos_t{300});
    CHECK_EQ(out->core.isize, hts_pos_t{210});
    builder.build_mate(m2, a2, m1, a1, proper, out.get());
    CHECK_EQ(out->core.flag, uint16_t{BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREVERSE | BAM_FREAD2});
    CHECK_EQ(out->core.isize, hts_pos_t{-210});
    CHECK_EQ(seq_of(out.get()), std::string("GGGGGGGGGG"));

    // Different references: no TLEN, proper flag only if the engine says so.
    AlnResult b2 = mapped(1, 5, false);
    builder.build_mate(m1, a1, m2, b2, PairInfo{}, out.get());
    CHECK_EQ(out->core.isize, hts_pos_t{0});
    CHECK_EQ(out->core.mtid, 1);
    CHECK(!(out->core.flag & BAM_FPROPER_PAIR));

    // Mate 2 unmapped: it is placed at mate 1's position; mate 1 points at itself.
    AlnResult un;
    builder.build_mate(m1, a1, m2, un, proper, out.get());
    CHECK_EQ(out->core.flag, uint16_t{BAM_FPAIRED | BAM_FMUNMAP | BAM_FREAD1});
    CHECK_EQ(out->core.tid, 0);
    CHECK_EQ(out->core.mtid, 0);
    CHECK_EQ(out->core.mpos, hts_pos_t{100});
    CHECK_EQ(out->core.isize, hts_pos_t{0});
    builder.build_mate(m2, un, m1, a1, proper, out.get());
    CHECK_EQ(out->core.flag, uint16_t{BAM_FPAIRED | BAM_FUNMAP | BAM_FREAD2});
    CHECK_EQ(out->core.tid, 0);
    CHECK_EQ(out->core.pos, hts_pos_t{100});
    CHECK_EQ(out->core.n_cigar, 0u);
    CHECK_EQ(out->core.qual, uint8_t{0});
    CHECK_EQ(seq_of(out.get()), std::string("CCCCCCCCCC"));  // original orientation

    // Both unmapped.
    builder.build_mate(m1, un, m2, un, proper, out.get());
    CHECK_EQ(out->core.flag, uint16_t{77});
    CHECK_EQ(out->core.tid, -1);
    CHECK_EQ(out->core.pos, hts_pos_t{-1});
    CHECK_EQ(out->core.mtid, -1);
    CHECK_EQ(out->core.mpos, hts_pos_t{-1});
    builder.build_mate(m2, un, m1, un, proper, out.get());
    CHECK_EQ(out->core.flag, uint16_t{141});
}

TEST_CASE("io.output.preserved_flags_and_lone_mates") {
    SamHeaderPtr in = make_header("");
    RecordBuilder builder(kRefs);
    BamPtr out = make_bam();

    Read qc = read_from_sam(in.get(), "a\t1540\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII");  // 4 + 512 + 1024
    builder.build_single(qc, mapped(0, 1, false), out.get());
    CHECK_EQ(out->core.flag, uint16_t{BAM_FQCFAIL | BAM_FDUP});

    Read lone = read_from_sam(in.get(), "b\t141\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII");
    lone.lone_mate = 2;
    builder.build_single(lone, AlnResult{}, out.get());
    CHECK_EQ(out->core.flag, uint16_t{141});
    builder.build_single(lone, mapped(0, 10, true), out.get());
    CHECK_EQ(out->core.flag, uint16_t{BAM_FPAIRED | BAM_FMUNMAP | BAM_FREAD2 | BAM_FREVERSE});
    CHECK_EQ(out->core.mtid, -1);

    Read fq_lone = make_read("c", "ACGT", {});
    fq_lone.lone_mate = 1;
    builder.build_single(fq_lone, AlnResult{}, out.get());
    CHECK_EQ(out->core.flag, uint16_t{77});

    Read qc_mate = read_from_sam(in.get(), "d\t589\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII", ReadKind::Mate1);
    Read mate2 = read_from_sam(in.get(), "d\t653\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII", ReadKind::Mate2);
    builder.build_mate(qc_mate, AlnResult{}, mate2, AlnResult{}, PairInfo{}, out.get());
    CHECK_EQ(out->core.flag, uint16_t{589});
}

TEST_CASE("io.output.barcodes") {
    RecordBuilder builder(kRefs);
    BamPtr out = make_bam();
    SamHeaderPtr oh = build_output_header(kRefs, "", WriterOptions{}, nullptr);
    Read s = make_read("s", "ACGT", {});
    s.barcode = "AcG";
    builder.build_single(s, AlnResult{}, out.get());
    CHECK_EQ(aux_text(oh.get(), out.get(), "BC"), std::string("BC:Z:AcG"));
    Read m1 = make_read("p", "ACGT", {}, ReadKind::Mate1), m2 = make_read("p", "ACGT", {}, ReadKind::Mate2);
    m1.barcode = "AA";
    m2.barcode = "TT";
    builder.build_mate(m2, AlnResult{}, m1, AlnResult{}, PairInfo{}, out.get());
    CHECK_EQ(aux_text(oh.get(), out.get(), "BC"), std::string("BC:Z:AATT"));  // bwa sampe: mate1 + mate2
}

TEST_CASE("io.output.reverse_strand_roundtrip") {
    // A reverse-strand input record is restored to sequencing orientation by ReadSource;
    // re-aligned to the reverse strand, the writer must reproduce the original SEQ/QUAL.
    TempDir tmp;
    write_file(tmp.file("in.sam"), "@SQ\tSN:chr1\tLN:1000\nr\t16\tchr1\t50\t30\t6M\t*\t0\t0\tAAACGT\tABCDEF\n");
    ReadSource src(tmp.file("in.sam"));
    ReadUnit u;
    REQUIRE(src.next(u));
    CHECK_EQ(u.r1.seq, std::string("ACGTTT"));
    RecordBuilder builder(kRefs);
    BamPtr out = make_bam();
    builder.build_single(u.r1, mapped(0, 49, true), out.get());
    CHECK_EQ(seq_of(out.get()), std::string("AAACGT"));
    CHECK((qual_of(out.get()) == std::vector<uint8_t>{32, 33, 34, 35, 36, 37}));
    builder.build_single(u.r1, AlnResult{}, out.get());  // unmapped: sequencing orientation
    CHECK_EQ(seq_of(out.get()), std::string("ACGTTT"));
}

TEST_CASE("io.output.writer_bam_roundtrip_and_order") {
    TempDir tmp;
    ReadSource src(data_dir() + "/leeHom.200.bam");
    std::vector<ReadUnit> units;
    ReadUnit u;
    while (src.next(u)) units.push_back(std::move(u));
    REQUIRE_EQ(units.size(), size_t{100});

    for (OutputFormat fmt : {OutputFormat::Bam, OutputFormat::Sam, OutputFormat::UncompressedBam}) {
        WriterOptions o;
        o.path = tmp.file(fmt == OutputFormat::Sam ? "out.sam" : "out.bam");
        o.format = fmt;
        o.threads = fmt == OutputFormat::Bam ? 2 : 0;
        o.program_version = "test";
        {
            AlignmentWriter w(o, kRefs, src.header_text());
            for (const ReadUnit& x : units) w.write(x, UnitResult{});
            w.close();
            CHECK_EQ(w.records_written(), uint64_t{150});
        }
        ReadSource back(o.path);
        CHECK(back.format() == (fmt == OutputFormat::Sam ? InputFormat::Sam : InputFormat::Bam));
        REQUIRE(back.header() != nullptr);
        CHECK_EQ(sam_hdr_nref(back.header()), 2);
        CHECK(back.header_text().find("@PG\tID:brewery\tPP:leeHom") != std::string::npos);
        size_t i = 0;
        ReadUnit v;
        while (back.next(v)) {
            REQUIRE(i < units.size());
            const ReadUnit& w0 = units[i++];
            CHECK_EQ(v.paired, w0.paired);
            CHECK_EQ(v.r1.name, w0.r1.name);
            CHECK_EQ(v.r1.seq, w0.r1.seq);
            CHECK(v.r1.qual == w0.r1.qual);
            CHECK_EQ(v.r1.input_flag(), w0.r1.input_flag());
            CHECK(v.r1.kind == w0.r1.kind);
            CHECK(aux_tags(v.r1.record.get()) == aux_tags(w0.r1.record.get()));
            if (v.paired) CHECK_EQ(v.r2.input_flag(), w0.r2.input_flag());
        }
        CHECK_EQ(i, units.size());
    }
}

TEST_CASE("io.output.writer_keeps_mate2_first_order") {
    TempDir tmp;
    write_file(tmp.file("in.sam"), "p\t141\t*\t0\t0\t*\t*\t0\t0\tCCCC\tIIII\np\t77\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII\n");
    ReadSource src(tmp.file("in.sam"));
    ReadUnit u;
    REQUIRE(src.next(u));
    REQUIRE(u.mate2_first);
    WriterOptions o;
    o.path = tmp.file("out.sam");
    {
        AlignmentWriter w(o, kRefs);
        w.write(u, UnitResult{});
        w.close();
    }
    const std::string out = read_file(o.path);
    const size_t first = out.find("p\t141");
    const size_t second = out.find("p\t77");
    REQUIRE(first != std::string::npos);
    REQUIRE(second != std::string::npos);
    CHECK(first < second);
}

TEST_CASE("io.output.writer_open_error") {
    WriterOptions o;
    o.path = "/nonexistent/brewery/dir/out.sam";
    CHECK_THROWS_AS(AlignmentWriter(o, kRefs), Error);
}

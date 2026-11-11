#include "io/read_classify.hpp"

#include "helpers.hpp"

using namespace brewery;
using namespace brewery_test;

TEST_CASE("io.classify.strip_mate_suffix") {
    std::string n = "read/1";
    CHECK_EQ(strip_mate_suffix(n), 1);
    CHECK_EQ(n, std::string("read"));
    n = "read/2";
    CHECK_EQ(strip_mate_suffix(n), 2);
    CHECK_EQ(n, std::string("read"));
    n = "read/3";
    CHECK_EQ(strip_mate_suffix(n), 0);
    CHECK_EQ(n, std::string("read/3"));
    n = "/1";  // too short to be a suffix (bwa requires length > 2)
    CHECK_EQ(strip_mate_suffix(n), 0);
    n = "a_1";
    CHECK_EQ(strip_mate_suffix(n), 0);
}

TEST_CASE("io.classify.name_prefixes") {
    CHECK(classify_name_prefix("M_read").merged);
    CHECK(classify_name_prefix("MT_read").merged);
    CHECK(!classify_name_prefix("MT_read").trimmed);
    CHECK(classify_name_prefix("T_read").trimmed);
    CHECK(!classify_name_prefix("T_read").merged);
    const EndInfo plain = classify_name_prefix("SN7001204:1:1103");
    CHECK(!plain.merged);
    CHECK(!plain.trimmed);
    CHECK(!classify_name_prefix("MX_read").merged);
    CHECK(!classify_name_prefix("M").merged);
}

TEST_CASE("io.classify.fastp_comment") {
    CHECK(has_fastp_merged_comment("1:N:0:GATCAG merged_150_15"));
    CHECK(has_fastp_merged_comment("merged_10_0"));
    CHECK(!has_fastp_merged_comment("1:N:0:GATCAG"));
    CHECK(!has_fastp_merged_comment("merged_x_1"));
    CHECK(!has_fastp_merged_comment("merged_15"));
    CHECK(!has_fastp_merged_comment("notmerged_1_2"));
    CHECK(!has_fastp_merged_comment(""));
}

TEST_CASE("io.classify.ff_tag") {
    CHECK(!classify_ff_tag(0).merged);
    CHECK(classify_ff_tag(1).trimmed);
    CHECK(classify_ff_tag(2).merged);
    CHECK(classify_ff_tag(3).merged);   // trimmed and merged -> merged
    CHECK(!classify_ff_tag(3).trimmed);
    CHECK(!classify_ff_tag(8).merged);  // isExactIndex only
}

TEST_CASE("io.classify.unpaired_record") {
    SamHeaderPtr h = make_header("");
    BamPtr ff2 = parse_record(h.get(), "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tFF:i:2");
    CHECK(classify_unpaired_record(*ff2).merged);
    BamPtr ff1 = parse_record(h.get(), "r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tFF:i:1");
    CHECK(classify_unpaired_record(*ff1).trimmed);
    BamPtr named = parse_record(h.get(), "M_r3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII");
    CHECK(classify_unpaired_record(*named).merged);
    BamPtr plain = parse_record(h.get(), "r4\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tXI:Z:AC");
    CHECK(!classify_unpaired_record(*plain).merged);
    CHECK(!classify_unpaired_record(*plain).trimmed);
}

TEST_CASE("io.classify.casava") {
    CHECK(is_casava_filtered("1:Y:0:ACGT"));
    CHECK(!is_casava_filtered("1:N:0:ACGT"));
    CHECK(!is_casava_filtered(""));
    CHECK(!is_casava_filtered("merged_1_2"));
}

TEST_CASE("io.classify.bam_pairing_rule") {
    SamHeaderPtr h = make_header("");
    auto rec = [&](const char* name, int flag) {
        return parse_record(h.get(), std::string(name) + "\t" + std::to_string(flag) + "\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII");
    };
    CHECK(bam_records_pair(*rec("a", 77), *rec("a", 141)));
    CHECK(bam_records_pair(*rec("a", 141), *rec("a", 77)));      // either order
    CHECK(bam_records_pair(*rec("a/1", 77), *rec("a/2", 141)));  // suffixes ignored
    CHECK(!bam_records_pair(*rec("a", 77), *rec("b", 141)));     // names differ
    CHECK(!bam_records_pair(*rec("a", 77), *rec("a", 77)));      // both first
    CHECK(!bam_records_pair(*rec("a", 77), *rec("a", 4)));       // second not paired
    CHECK(!bam_records_pair(*rec("a", 4), *rec("a", 4)));
    CHECK(!bam_records_pair(*rec("a", 1 + 4 + 8 + 64 + 128), *rec("a", 141)));  // both bits set
    CHECK(bam_records_pair(*rec("a", 77 + 512), *rec("a", 141 + 1024)));      // QC/dup flags irrelevant
}

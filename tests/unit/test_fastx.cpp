#include "io/fastx_reader.hpp"
#include "util/error.hpp"

#include "helpers.hpp"

#include <htslib/bgzf.h>

#include <cstring>

using namespace brewery;
using namespace brewery_test;

namespace {

const char* kFastq =
    "@r1 comment one\nACGTN\n+\nIIIII\n"
    "@r2\nAC\nGT\n+r2\nII\nII\n"  // multi-line sequence and quality
    "@r3/1\n\n+\n\n";              // empty read

std::vector<FastxRecord> read_all(const std::string& path) {
    std::unique_ptr<FastxReader> fx = FastxReader::open(path);
    std::vector<FastxRecord> out;
    FastxRecord rec;
    while (fx->next(rec)) out.push_back(rec);
    return out;
}

void check_fastq_records(const std::vector<FastxRecord>& r) {
    REQUIRE_EQ(r.size(), size_t{3});
    CHECK_EQ(r[0].name, std::string("r1"));
    CHECK_EQ(r[0].comment, std::string("comment one"));
    CHECK_EQ(r[0].seq, std::string("ACGTN"));
    CHECK_EQ(r[0].qual, std::string("IIIII"));
    CHECK_EQ(r[1].name, std::string("r2"));
    CHECK_EQ(r[1].comment, std::string(""));
    CHECK_EQ(r[1].seq, std::string("ACGT"));
    CHECK_EQ(r[1].qual, std::string("IIII"));
    CHECK_EQ(r[2].name, std::string("r3/1"));
    CHECK_EQ(r[2].seq, std::string(""));
}

}  // namespace

TEST_CASE("io.fastx.plain_fastq") {
    TempDir tmp;
    write_file(tmp.file("a.fq"), kFastq);
    check_fastq_records(read_all(tmp.file("a.fq")));
}

TEST_CASE("io.fastx.gzip_fastq") {
    TempDir tmp;
    write_gzip(tmp.file("a.fq.gz"), kFastq);
    check_fastq_records(read_all(tmp.file("a.fq.gz")));
}

TEST_CASE("io.fastx.concatenated_gzip_members") {
    TempDir tmp;
    write_gzip(tmp.file("p1.gz"), "@x\nAAAA\n+\nIIII\n");
    write_gzip(tmp.file("p2.gz"), "@y\nCCCC\n+\nIIII\n");
    write_file(tmp.file("cat.fq.gz"), read_file(tmp.file("p1.gz")) + read_file(tmp.file("p2.gz")));
    const auto r = read_all(tmp.file("cat.fq.gz"));
    REQUIRE_EQ(r.size(), size_t{2});
    CHECK_EQ(r[1].name, std::string("y"));
}

TEST_CASE("io.fastx.bgzf_fastq") {
    TempDir tmp;
    const std::string path = tmp.file("a.fq.bgz");
    BGZF* fp = bgzf_open(path.c_str(), "w");
    REQUIRE(fp != nullptr);
    REQUIRE(bgzf_write(fp, kFastq, std::strlen(kFastq)) == static_cast<ssize_t>(std::strlen(kFastq)));
    REQUIRE(bgzf_close(fp) == 0);
    std::unique_ptr<FastxReader> fx = FastxReader::open(path, 2);  // with decompression threads
    std::vector<FastxRecord> r;
    FastxRecord rec;
    while (fx->next(rec)) r.push_back(rec);
    check_fastq_records(r);
}

TEST_CASE("io.fastx.fasta_multiline") {
    TempDir tmp;
    write_file(tmp.file("a.fa"), ">c1 desc\nACGT\nACGT\n>c2\nGG\n");
    const auto r = read_all(tmp.file("a.fa"));
    REQUIRE_EQ(r.size(), size_t{2});
    CHECK_EQ(r[0].seq, std::string("ACGTACGT"));
    CHECK_EQ(r[0].qual, std::string(""));
    CHECK_EQ(r[1].name, std::string("c2"));
}

TEST_CASE("io.fastx.empty_file") {
    TempDir tmp;
    write_file(tmp.file("empty.fq"), "");
    CHECK(read_all(tmp.file("empty.fq")).empty());
}

TEST_CASE("io.fastx.truncated_quality_throws") {
    TempDir tmp;
    write_file(tmp.file("bad.fq"), "@r1\nACGT\n+\nII\n");
    CHECK_THROWS_AS(read_all(tmp.file("bad.fq")), Error);
}

TEST_CASE("io.fastx.rejects_non_fastx") {
    CHECK_THROWS_AS(FastxReader::open(data_dir() + "/rawAncientDNA.200.bam"), Error);
    CHECK_THROWS_AS(FastxReader::open("/nonexistent/brewery/file.fq"), Error);
}

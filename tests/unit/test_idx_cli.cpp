// `brewery index` option parsing.
#include "idx_test_util.hpp"

#include "cli/commands.hpp"
#include "index/reference.hpp"
#include "index/ry_index.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <sys/stat.h>

using namespace brewery;
using namespace brewery_test;

namespace {

int index_cmd(std::vector<std::string> args) {
    args.insert(args.begin(), "index");
    std::vector<char*> argv;
    for (std::string& a : args) argv.push_back(a.data());
    argv.push_back(nullptr);
    const int status = index_main(static_cast<int>(args.size()), argv.data());
    set_log_level(LogLevel::Info);
    return status;
}

bool exists(const std::string& path) {
    struct stat st {};
    return stat(path.c_str(), &st) == 0;
}

}  // namespace

TEST_CASE("index.cli.builds_with_options") {
    TempDir dir;
    const std::string fasta = dir.file("ref.fa");
    write_file(fasta, read_file(data_dir() + "/tiny_ref.fa"));

    CHECK_EQ(index_cmd({"-v", "1", fasta}), 0);  // the prefix defaults to the FASTA path, as in bwa
    for (const char* ext : {".pac", ".ann", ".amb", ".rybwt", ".rysa"}) CHECK(exists(fasta + ext));
    CHECK_EQ(RyIndex(fasta).sa_interval(), 1u);  // auto: a tiny reference gets the full SA

    CHECK_EQ(index_cmd({"-v", "1", "-a", "is", "-s", "4", "-b", "64K", "-p", dir.file("s4"), fasta}), 0);
    CHECK_EQ(RyIndex(dir.file("s4")).sa_interval(), 4u);
    CHECK_EQ(Reference(dir.file("s4")).seqs().size(), size_t{2});
    CHECK(read_file(fasta + ".pac") == read_file(dir.file("s4.pac")));
}

TEST_CASE("index.cli.usage_errors") {
    TempDir dir;
    const std::string fasta = dir.file("ref.fa");
    write_file(fasta, ">a\nACGT\n");
    const std::vector<std::vector<std::string>> bad{
        {fasta, "extra"},          {"-a", "sais", fasta}, {"-s", "3", fasta},  {"-s", "0", fasta},
        {"-s", "x", fasta},        {"-b", "100", fasta},  {"-b", "3T", fasta}, {"-v", "5", fasta},
        {"-q", fasta},             {"--frobnicate", fasta}, {"-p"},            {"-v", "1"},
        {"-v", "1", "-"},
    };
    for (const auto& args : bad) CHECK_THROWS_AS(index_cmd(args), UsageError);
    CHECK_THROWS_AS(index_cmd({"-v", "0", dir.file("missing.fa")}), Error);
    CHECK(!exists(dir.file("missing.fa.pac")));
}

TEST_CASE("index.cli.hi_plane_options") {
    TempDir dir;
    const std::string fasta = dir.file("ref.fa");
    write_file(fasta, read_file(data_dir() + "/tiny_ref.fa"));
    CHECK_EQ(index_cmd({"-v", "1", fasta}), 0);
    CHECK(exists(fasta + ".ryhi"));  // on by default
    CHECK(RyIndex(fasta).has_hi_plane());
    const std::string built = read_file(fasta + ".ryhi");

    CHECK_EQ(index_cmd({"-v", "1", "--no-hi-plane", "-p", dir.file("plain"), fasta}), 0);
    CHECK(!exists(dir.file("plain.ryhi")));
    CHECK_EQ(index_cmd({"-v", "1", "--add-hi-plane", dir.file("plain")}), 0);
    CHECK(read_file(dir.file("plain.ryhi")) == built);

    for (const auto& args : std::vector<std::vector<std::string>>{
             {"--add-hi-plane"}, {"--add-hi-plane", "-s", "4", fasta}, {"--add-hi-plane", "-p", "x", fasta},
             {"--add-hi-plane", fasta, "extra"}, {"--no-hi-plane=1", fasta}})
        CHECK_THROWS_AS(index_cmd(args), UsageError);
    CHECK_THROWS_AS(index_cmd({"-v", "0", "--add-hi-plane", dir.file("missing")}), Error);
}

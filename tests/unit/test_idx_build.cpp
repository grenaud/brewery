// brewery index: the RY FM-index and the bwa files it writes, checked against a naive suffix
// array of T$ and against `bwa index` itself.
#include "idx_test_util.hpp"

#include "index/reference.hpp"
#include "index/ry_format.hpp"
#include "index/ry_index.hpp"
#include "util/error.hpp"

#include <cstring>
#include <filesystem>
#include <random>
#include <thread>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

using namespace brewery;
using namespace brewery_test;
using namespace brewery_test::idx;

namespace {

/// Every observable of Reference and RyIndex at `prefix` against the naive model.
void check_index(const std::string& prefix, const Expected& e, std::mt19937_64& rng) {
    const Reference ref(prefix);
    REQUIRE_EQ(static_cast<size_t>(ref.l_pac()), e.fwd.size());
    REQUIRE_EQ(ref.seqs().size(), e.contigs.size());
    for (size_t i = 0; i < e.contigs.size(); ++i) {
        CHECK_EQ(ref.seqs()[i].name, e.contigs[i].name);
        CHECK_EQ(static_cast<size_t>(ref.seqs()[i].length), e.contigs[i].seq.size());
        CHECK_EQ(ref.offset(static_cast<int>(i)), e.offsets[i]);
    }
    for (size_t i = 0; i < e.fwd.size(); ++i)
        if (ref.at(static_cast<int64_t>(i)) != e.fwd[i]) {
            CHECK_EQ(ref.at(static_cast<int64_t>(i)), e.fwd[i]);
            break;
        }
    std::vector<uint8_t> all(e.fwd.size());
    ref.fetch(0, ref.l_pac(), all.data());
    CHECK(all == e.fwd);

    const RyIndex fm(prefix);
    const NaiveFm naive(ry_text(e.fwd));
    const uint64_t n = 2 * e.fwd.size();
    REQUIRE_EQ(fm.seq_len(), n);
    CHECK_EQ(fm.L2(0), uint64_t{0});
    CHECK_EQ(fm.L2(1), naive.n_r);
    CHECK_EQ(fm.L2(1), n / 2);
    CHECK_EQ(fm.L2(2), n);
    REQUIRE_EQ(fm.primary(), naive.primary);

    for (uint64_t r = 0; r <= n; ++r) {
        if (r != fm.primary() && fm.bwt_at(r) != naive.bwt[r]) {
            CHECK_EQ(fm.bwt_at(r), naive.bwt[r]);
            break;
        }
    }
    for (uint64_t r = 0; r <= n; ++r) {
        if (fm.sa(r) != naive.sa[r]) {
            IDX_FAIL("sa(%llu) = %llu, expected %llu", ull(r), ull(fm.sa(r)), ull(naive.sa[r]));
            break;
        }
    }
    // sa_batch: every row in order, in random order with repeats, and batches of every size
    // around the lane count (lanes finish and refill at different times). Its own generator keeps
    // the caller's stream (the references of later rounds) unchanged.
    {
        std::mt19937_64 batch_rng(n);
        std::vector<uint64_t> rows(n + 1), got(n + 1);
        for (uint64_t r = 0; r <= n; ++r) rows[r] = r;
        fm.sa_batch(rows.data(), rows.size(), got.data());
        for (uint64_t r = 0; r <= n; ++r)
            if (got[r] != naive.sa[r]) {
                IDX_FAIL("sa_batch: row %llu -> %llu, expected %llu", ull(r), ull(got[r]), ull(naive.sa[r]));
                break;
            }
        for (size_t len = 1; len <= 3 * RyIndex::kLocateLanes + 1; ++len) {
            rows.resize(len);
            got.assign(len, ~uint64_t{0});
            for (uint64_t& r : rows) r = batch_rng() % (n + 1);
            fm.sa_batch(rows.data(), len, got.data());
            for (size_t i = 0; i < len; ++i)
                if (got[i] != naive.sa[rows[i]]) {
                    IDX_FAIL("sa_batch(%zu rows): row %llu -> %llu, expected %llu", len, ull(rows[i]), ull(got[i]),
                             ull(naive.sa[rows[i]]));
                    break;
                }
        }
    }
    CHECK_EQ(fm.occ(~uint64_t{0}, 0), uint64_t{0});
    CHECK_EQ(fm.occ(~uint64_t{0}, 1), uint64_t{0});
    for (int c = 0; c < 2; ++c)
        for (uint64_t k = 0; k <= n; ++k)
            if (fm.occ(k, c) != naive.occ[c][k]) {
                IDX_FAIL("occ(%llu, %d) = %llu, expected %llu", ull(k), c, ull(fm.occ(k, c)), ull(naive.occ[c][k]));
                break;
            }

    // occ2 on pairs in the same block, in different blocks and with k = -1.
    for (int i = 0; i < 2000; ++i) {
        uint64_t l = rng() % (n + 1);
        uint64_t k = i % 4 == 0 ? ~uint64_t{0} : i % 4 == 1 ? l - std::min<uint64_t>(l, rng() % 64) : rng() % (n + 1);
        if (k != ~uint64_t{0} && k > l) std::swap(k, l);
        uint64_t ok[2], ol[2];
        fm.occ2(k, l, ok, ol);
        const uint64_t ek0 = k == ~uint64_t{0} ? 0 : naive.occ[0][k], ek1 = k == ~uint64_t{0} ? 0 : naive.occ[1][k];
        if (ok[0] != ek0 || ok[1] != ek1 || ol[0] != naive.occ[0][l] || ol[1] != naive.occ[1][l]) {
            IDX_FAIL("occ2(%llu, %llu) disagrees with occ", ull(k), ull(l));
            break;
        }
    }

    // Backward search (bwa's conventions, spec §1.3) of substrings of T and of random
    // patterns: the interval size is the number of occurrences, and every row locates one.
    for (int i = 0; i < 400; ++i) {
        const size_t m = 1 + rng() % 24;
        std::vector<uint8_t> p(m);
        if (i % 2 == 0 && m <= naive.text.size()) {
            const size_t from = rng() % (naive.text.size() - m + 1);
            std::copy_n(naive.text.begin() + static_cast<std::ptrdiff_t>(from), m, p.begin());
        } else {
            for (uint8_t& s : p) s = static_cast<uint8_t>(rng() & 1);
        }
        uint64_t k = 0, l = n;
        for (size_t j = m; j-- > 0 && k <= l;) {
            const int c = p[j];
            k = fm.L2(c) + fm.occ(k - 1, c) + 1;
            l = fm.L2(c) + fm.occ(l, c);
        }
        const uint64_t count = k <= l ? l - k + 1 : 0;
        if (count != naive.count(p)) {
            IDX_FAIL("backward search of a %zu-symbol pattern: %llu hits, expected %llu", m, ull(count),
                     ull(naive.count(p)));
            break;
        }
        for (uint64_t r = k; r <= l && count > 0; ++r) {
            const uint64_t pos = fm.sa(r);
            if (pos + m > n || !std::equal(p.begin(), p.end(), naive.text.begin() + static_cast<std::ptrdiff_t>(pos))) {
                IDX_FAIL("row %llu of the pattern's interval locates %llu, which is not an occurrence", ull(r), ull(pos));
                break;
            }
        }
    }
}

std::vector<Contig> random_reference(std::mt19937_64& rng, int max_contigs, int max_len) {
    std::vector<Contig> contigs = random_contigs(rng, 1 + static_cast<int>(rng() % static_cast<uint64_t>(max_contigs)), max_len);
    size_t total = 0;
    for (const Contig& c : contigs) total += c.seq.size();
    if (total == 0) contigs.push_back({"extra", "", "ACGTTGCA"});
    return contigs;
}

std::vector<std::string> list_dir(const TempDir& dir) {
    std::vector<std::string> names;
    for (const auto& entry : std::filesystem::directory_iterator(dir.path())) names.push_back(entry.path().filename());
    std::sort(names.begin(), names.end());
    return names;
}

bool have_bwa() { return run("command -v bwa > /dev/null 2>&1"); }

}  // namespace

TEST_CASE("index.build.random_references_vs_naive_suffix_array") {
    std::mt19937_64 rng(20261022);
    const uint32_t intervals[] = {1, 2, 4, 8, 32, 64};
    for (int round = 0; round < 24; ++round) {
        TempDir dir;
        const std::vector<Contig> contigs = random_reference(rng, 6, round < 12 ? 60 : 900);
        const Expected e = expected_reference(contigs);
        const uint32_t intv = intervals[round % 6];
        const std::string prefix = build(dir, "ref", contigs, options("is", intv), 1 + rng() % 80);
        CHECK_EQ(RyIndex(prefix).sa_interval(), intv);
        check_index(prefix, e, rng);
    }
}

TEST_CASE("index.build.single_base_reference") {
    std::mt19937_64 rng(5);
    for (const char* seq : {"A", "C", "G", "T", "N", "AC", "GA"}) {
        TempDir dir;
        const std::vector<Contig> contigs{{"x", "", seq}};
        check_index(build(dir, "one", contigs, options("is", 1)), expected_reference(contigs), rng);
    }
}

TEST_CASE("index.build.fixtures_rcrs_and_tiny_ref") {
    std::mt19937_64 rng(16569);
    for (const char* name : {"rCRS.fa", "tiny_ref.fa"}) {
        TempDir dir;
        const std::string fasta = data_dir() + "/" + name;
        const Expected e = expected_reference(parse_fasta(read_file(fasta)));
        set_log_level(LogLevel::Error);
        build_index(fasta, dir.file("ref"), {});
        set_log_level(LogLevel::Info);
        check_index(dir.file("ref"), e, rng);
    }
    // rCRS: 16,569 bp with a single N (the placeholder at 1-based 3107).
    TempDir dir;
    set_log_level(LogLevel::Error);
    build_index(data_dir() + "/rCRS.fa", dir.file("rcrs"), {});
    set_log_level(LogLevel::Info);
    const Reference ref(dir.file("rcrs"));
    CHECK_EQ(ref.l_pac(), int64_t{16569});
    CHECK_EQ(ref.seqs().at(0).name, std::string("chrM"));
    CHECK_EQ(ref.count_ambiguous(0, ref.l_pac()), int64_t{1});
    CHECK_EQ(ref.count_ambiguous(3106, 1), int64_t{1});
    CHECK_EQ(RyIndex(dir.file("rcrs")).seq_len(), uint64_t{33138});
}

TEST_CASE("index.build.is_and_bwtsw_give_identical_files") {
    std::mt19937_64 rng(77);
    for (int round = 0; round < 8; ++round) {
        TempDir dir;
        std::vector<Contig> contigs = random_reference(rng, 5, 1500);
        contigs.push_back({"long", "", std::string(600, 'A')});  // bwtsw needs >= 512 bp; also a low-complexity run
        for (int i = 0; i < 300; ++i) contigs.back().seq += "ACGT"[rng() % 4];
        IndexBuildOptions sw = options("bwtsw", round % 2 ? 32 : 4);
        sw.block_size = round % 3 == 0 ? 10000000 : 1024 + static_cast<int64_t>(rng() % 2048);  // several bwt_gen merges
        IndexBuildOptions is = options("is", sw.sa_interval);
        const std::string a = build(dir, "is", contigs, is);
        const std::string b = build(dir, "sw", contigs, sw);
        for (const char* ext : {".pac", ".ann", ".amb", ".rybwt", ".rysa"})
            CHECK(read_file(a + ext) == read_file(b + ext));
        if (round < 2) check_index(b, expected_reference(contigs), rng);
    }
    TempDir dir;
    IndexBuildOptions sw = options("bwtsw");
    sw.block_size = 4096;
    set_log_level(LogLevel::Error);
    build_index(data_dir() + "/rCRS.fa", dir.file("is"), options("is"));
    build_index(data_dir() + "/rCRS.fa", dir.file("sw"), sw);
    set_log_level(LogLevel::Info);
    CHECK(read_file(dir.file("is.rybwt")) == read_file(dir.file("sw.rybwt")));
    CHECK(read_file(dir.file("is.rysa")) == read_file(dir.file("sw.rysa")));
}

TEST_CASE("index.build.pac_ann_amb_identical_to_bwa_index") {
    if (!have_bwa()) {
        std::fprintf(stderr, "    (bwa not found in PATH: comparison with `bwa index` skipped)\n");
        return;
    }
    std::mt19937_64 rng(42);
    std::vector<std::vector<Contig>> refs;
    for (int i = 0; i < 6; ++i) refs.push_back(random_reference(rng, 8, 2000));
    refs.push_back({{"a", "desc here", "ACGTNNNNnnRYKacgt"}, {"empty", "", ""}, {"b", "", "A"}, {"c", "", "NNNN"},
                    {"d", "", "-ACG*T"}});
    refs.push_back(parse_fasta(read_file(data_dir() + "/rCRS.fa")));
    for (const auto& contigs : refs) {
        TempDir dir;
        const std::string ours = build(dir, "ours", contigs);
        REQUIRE(run("bwa index -p '" + dir.file("bwa") + "' '" + dir.file("ours.fa") + "' > /dev/null 2>&1"));
        for (const char* ext : {".pac", ".ann", ".amb"}) {
            const bool same = read_file(ours + ext) == read_file(dir.file("bwa") + ext);
            if (!same) IDX_FAIL("%s differs from bwa's", ext);
        }
    }
}

TEST_CASE("index.build.gzip_input_and_existing_index") {
    std::mt19937_64 rng(3);
    TempDir dir;
    const std::vector<Contig> contigs = random_reference(rng, 4, 800);
    const std::string plain = build(dir, "plain", contigs);
    write_gzip(dir.file("ref.fa.gz"), to_fasta(contigs, 70));
    set_log_level(LogLevel::Error);
    build_index(dir.file("ref.fa.gz"), dir.file("gz"), {});
    for (const char* ext : {".pac", ".ann", ".amb", ".rybwt", ".rysa"})
        CHECK(read_file(plain + ext) == read_file(dir.file("gz") + ext));

    // Rebuilding over an existing index replaces every file and leaves no temporary files.
    const std::vector<Contig> other = random_reference(rng, 3, 500);
    write_file(dir.file("other.fa"), to_fasta(other, 60));
    build_index(dir.file("other.fa"), dir.file("gz"), {});
    set_log_level(LogLevel::Info);
    check_index(dir.file("gz"), expected_reference(other), rng);
    for (const std::string& name : list_dir(dir)) CHECK(name.find("brewery-tmp") == std::string::npos);
}

TEST_CASE("index.build.gzip_input_must_be_complete") {
    // zlib >= 1.3.2 no longer reports the end of a truncated stream through gzerror(); the build
    // must not depend on it. Every cut inside a gzip file is an error, whatever the zlib.
    TempDir dir;
    std::mt19937_64 rng(31);
    const std::vector<Contig> contigs = random_reference(rng, 5, 3000);
    const std::vector<Contig> first(contigs.begin(), contigs.begin() + 2), rest(contigs.begin() + 2, contigs.end());
    write_gzip(dir.file("one.gz"), to_fasta(contigs, 60));
    const std::string gz = read_file(dir.file("one.gz"));
    REQUIRE(gz.size() > 64);

    // Concatenated members (what bgzip writes) and bytes after the last member are read.
    write_gzip(dir.file("a.gz"), to_fasta(first, 60));
    write_gzip(dir.file("b.gz"), to_fasta(rest, 60));
    write_file(dir.file("multi.fa.gz"), read_file(dir.file("a.gz")) + read_file(dir.file("b.gz")));
    set_log_level(LogLevel::Quiet);
    build_index(dir.file("multi.fa.gz"), dir.file("multi"), {});
    write_file(dir.file("padded.fa.gz"), gz + std::string(5, '\0'));
    build_index(dir.file("padded.fa.gz"), dir.file("padded"), {});
    set_log_level(LogLevel::Info);
    check_index(dir.file("multi"), expected_reference(contigs), rng);
    check_index(dir.file("padded"), expected_reference(contigs), rng);

    // A cut anywhere in the file: inside the header, the data, the trailer and between the members.
    set_log_level(LogLevel::Quiet);
    const std::string two = read_file(dir.file("a.gz")) + read_file(dir.file("b.gz"));
    const size_t cuts[] = {1, 3, 9, 12, gz.size() / 3, gz.size() / 2, gz.size() - 8, gz.size() - 4, gz.size() - 1};
    for (size_t cut : cuts) {
        write_file(dir.file("cut.fa.gz"), gz.substr(0, cut));
        CHECK_THROWS_AS(build_index(dir.file("cut.fa.gz"), dir.file("x"), {}), Error);
    }
    const size_t boundary = read_file(dir.file("a.gz")).size();
    for (size_t cut : {boundary + 1, boundary + 12, two.size() - 1}) {
        write_file(dir.file("cut2.fa.gz"), two.substr(0, cut));
        CHECK_THROWS_AS(build_index(dir.file("cut2.fa.gz"), dir.file("x"), {}), Error);
    }
    // Corrupt data in the middle.
    std::string bad = gz;
    bad[gz.size() / 2] = static_cast<char>(bad[gz.size() / 2] ^ 0x55);
    write_file(dir.file("bad.fa.gz"), bad);
    CHECK_THROWS_AS(build_index(dir.file("bad.fa.gz"), dir.file("x"), {}), Error);

    // Standard input is checked the same way.
    const int saved = dup(STDIN_FILENO);
    REQUIRE(saved >= 0);
    auto from_stdin = [&](const std::string& path, const std::string& prefix) {
        const int fd = open(path.c_str(), O_RDONLY);
        REQUIRE(fd >= 0);
        dup2(fd, STDIN_FILENO);
        close(fd);
        try {
            build_index("-", prefix, {});
        } catch (...) {
            dup2(saved, STDIN_FILENO);
            throw;
        }
        dup2(saved, STDIN_FILENO);
    };
    write_file(dir.file("cut_stdin.fa.gz"), gz.substr(0, gz.size() / 2));
    CHECK_THROWS_AS(from_stdin(dir.file("cut_stdin.fa.gz"), dir.file("y")), Error);
    CHECK_NOTHROW(from_stdin(dir.file("one.gz"), dir.file("stdin")));
    write_file(dir.file("plain.fa"), to_fasta(contigs, 60));
    CHECK_NOTHROW(from_stdin(dir.file("plain.fa"), dir.file("stdin_plain")));
    close(saved);

    // A named pipe can be read only once, so it is spooled like standard input: nothing may be lost.
    auto through_fifo = [&](const std::string& content, const std::string& prefix) {
        const std::string fifo = dir.file("input.fifo");
        REQUIRE_EQ(mkfifo(fifo.c_str(), 0600), 0);
        std::thread writer([&] {
            const int fd = open(fifo.c_str(), O_WRONLY);
            size_t done = 0;
            while (fd >= 0 && done < content.size()) {
                const ssize_t n = write(fd, content.data() + done, content.size() - done);
                if (n <= 0) break;
                done += static_cast<size_t>(n);
            }
            if (fd >= 0) close(fd);
        });
        try {
            build_index(fifo, prefix, {});
        } catch (...) {
            // unblock the writer if the build gave up before opening the pipe
            const int fd = open(fifo.c_str(), O_RDONLY | O_NONBLOCK);
            if (fd >= 0) close(fd);
            writer.join();
            std::remove(fifo.c_str());
            throw;
        }
        writer.join();
        std::remove(fifo.c_str());
    };
    CHECK_NOTHROW(through_fifo(read_file(dir.file("plain.fa")), dir.file("fifo_plain")));
    CHECK_NOTHROW(through_fifo(gz, dir.file("fifo_gz")));
    CHECK_THROWS_AS(through_fifo(gz.substr(0, gz.size() / 2), dir.file("fifo_cut")), Error);
    set_log_level(LogLevel::Info);
    check_index(dir.file("fifo_plain"), expected_reference(contigs), rng);
    check_index(dir.file("fifo_gz"), expected_reference(contigs), rng);
    check_index(dir.file("stdin"), expected_reference(contigs), rng);
    check_index(dir.file("stdin_plain"), expected_reference(contigs), rng);
    for (const std::string& name : list_dir(dir)) CHECK(name.find("brewery-tmp") == std::string::npos);
    CHECK(list_dir(dir).size() > 0);
}

TEST_CASE("index.build.errors_leave_no_files") {
    TempDir dir;
    set_log_level(LogLevel::Quiet);
    auto build_fails = [&](const std::string& fasta, const std::string& prefix, const IndexBuildOptions& opt) {
        CHECK_THROWS_AS(build_index(fasta, prefix, opt), Error);
    };
    write_file(dir.file("empty.fa"), "");
    build_fails(dir.file("empty.fa"), dir.file("x"), {});
    write_file(dir.file("headers.fa"), ">a\n>b\n");
    build_fails(dir.file("headers.fa"), dir.file("x"), {});
    write_file(dir.file("text.fa"), "this is not a FASTA file\n");
    build_fails(dir.file("text.fa"), dir.file("x"), {});
    build_fails(dir.file("missing.fa"), dir.file("x"), {});
    build_fails(dir.path().string(), dir.file("x"), {});

    std::mt19937_64 rng(9);
    std::string fasta = ">a\n";
    for (int i = 0; i < 40000; ++i) fasta += "ACGT"[rng() % 4];
    fasta += '\n';
    write_gzip(dir.file("full.fa.gz"), fasta);
    std::string gz = read_file(dir.file("full.fa.gz"));
    gz.resize(gz.size() / 2);
    write_file(dir.file("truncated.fa.gz"), gz);
    build_fails(dir.file("truncated.fa.gz"), dir.file("x"), {});

    write_file(dir.file("small.fa"), ">a\nACGTACGTAC\n");
    build_fails(dir.file("small.fa"), dir.file("no/such/dir/x"), {});
    build_fails(dir.file("small.fa"), dir.file("x"), options("bwtsw"));  // too short for bwt_gen
    build_fails(dir.file("small.fa"), dir.file("x"), options("sais"));
    build_fails(dir.file("small.fa"), dir.file("x"), options("is", 3));
    build_fails(dir.file("small.fa"), dir.file("x"), options("is", 48));
    IndexBuildOptions tiny_block;
    tiny_block.block_size = 100;
    build_fails(dir.file("small.fa"), dir.file("x"), tiny_block);
    build_fails(dir.file("small.fa"), "", {});
    set_log_level(LogLevel::Info);

    const std::vector<std::string> expected{"empty.fa", "full.fa.gz", "headers.fa", "small.fa", "text.fa",
                                            "truncated.fa.gz"};
    CHECK(list_dir(dir) == expected);
}

TEST_CASE("index.build.auto_sa_interval") {
    // The densest interval up to 8 whose packed samples (ryfmt::sa_bits(n) bits each, plus one
    // zero word) fit in 64 MiB.
    CHECK_EQ(auto_sa_interval(2 * 16569), 1u);       // rCRS: the full SA, 66 KB
    CHECK_EQ(auto_sa_interval(21474832), 1u);        // 25-bit samples: 64 MiB exactly
    CHECK_EQ(auto_sa_interval(21474833), 2u);
    CHECK_EQ(auto_sa_interval(2 * 12157105), 2u);    // S. cerevisiae
    CHECK_EQ(auto_sa_interval(2 * 46709983), 8u);    // hg38 chr21
    CHECK_EQ(auto_sa_interval(2 * uint64_t{3099750718}), 8u);  // hg38: 3.2 GB of 33-bit samples
    CHECK_EQ(kAutoSaMaxInterval, 8u);
}

TEST_CASE("index.build.packed_sa_samples") {
    CHECK_EQ(ryfmt::sa_bits(1), 1u);
    CHECK_EQ(ryfmt::sa_bits(2), 2u);
    CHECK_EQ(ryfmt::sa_bits(uint64_t{1} << 32), 33u);
    CHECK_EQ(ryfmt::sa_bits(2 * uint64_t{3099750718}), 33u);
    std::mt19937_64 rng(7);
    for (const uint32_t bits : {1u, 7u, 31u, 32u, 33u, 34u, 63u}) {
        const uint64_t n = 1000;
        std::vector<uint64_t> words(ryfmt::sa_packed_words(n, bits), 0), v(n);
        for (uint64_t i = 0; i < n; ++i) {
            v[i] = rng() & ((uint64_t{1} << bits) - 1);
            ryfmt::sa_put(words.data(), bits, i, v[i]);
        }
        bool ok = words.back() == 0;
        for (uint64_t i = 0; i < n; ++i) ok = ok && ryfmt::sa_sample(words.data(), bits, i) == v[i];
        CHECK(ok);
    }
}

TEST_CASE("index.build.resample_sa_equals_build") {
    // --resample-sa S on an index built with -s T writes the .rysa and .rybwt of a build with -s S,
    // and a version 1 (64-bit) .rysa still loads and locates the same rows.
    std::mt19937_64 rng(20261113);
    for (int round = 0; round < 6; ++round) {
        TempDir dir;
        const std::vector<Contig> contigs = random_reference(rng, 4, 400);
        const Expected e = expected_reference(contigs);
        const uint32_t from = round % 2 ? 32 : 1, to = 1u << (round % 4);
        const std::string a = build(dir, "a", contigs, options("is", from));
        const std::string b = build(dir, "b", contigs, options("is", to));
        resample_sa(a, to);
        CHECK(read_file(a + ".rysa") == read_file(b + ".rysa"));
        CHECK(read_file(a + ".rybwt") == read_file(b + ".rybwt"));
        CHECK_EQ(RyIndex(a).sa_interval(), to);
        check_index(a, e, rng);

        // version 1: header version 1, sa_bits 0, then n_sa uint64 samples
        const RyIndex fm(b);
        const uint64_t n = fm.seq_len(), n_sa = ryfmt::n_sa(n, to);
        std::string sa = read_file(b + ".rysa");
        ryfmt::SaHeader h{};
        std::memcpy(&h, sa.data(), sizeof h);
        std::vector<uint64_t> plain(n_sa);
        for (uint64_t i = 0; i < n_sa; ++i)
            plain[i] = ryfmt::sa_sample(reinterpret_cast<const uint64_t*>(sa.data() + sizeof h), h.sa_bits ? static_cast<uint32_t>(h.sa_bits) : 64, i);
        h.version = ryfmt::kVersion;
        h.sa_bits = 0;
        std::string v1(reinterpret_cast<const char*>(&h), sizeof h);
        v1.append(reinterpret_cast<const char*>(plain.data()), plain.size() * sizeof(uint64_t));
        write_file(b + ".rysa", v1);
        const RyIndex old(b);
        CHECK_EQ(old.sa_sample_bits(), 64u);
        bool same = true;
        for (uint64_t row = 0; row <= n; ++row) same = same && old.sa(row) == fm.sa(row);
        CHECK(same);
    }
}

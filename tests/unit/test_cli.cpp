#include "cli/aln_cli.hpp"
#include "util/error.hpp"

#include "test.hpp"

#include <climits>
#include <initializer_list>

using namespace brewery;

namespace {

/// Runs the parser on a list of arguments (argv[0] = "aln" is prepended).
AlnCommandLine parse(std::initializer_list<const char*> args) {
    std::vector<std::string> storage{"aln"};
    for (const char* a : args) storage.emplace_back(a);
    std::vector<char*> argv;
    for (std::string& s : storage) argv.push_back(s.data());
    argv.push_back(nullptr);
    return parse_aln_command_line(static_cast<int>(storage.size()), argv.data());
}

}  // namespace

TEST_CASE("cli.bwa_defaults") {
    const AlnCommandLine c = parse({"--bwa-defaults", "-t", "1", "ref.fa", "in.bam"});
    const AlnOptions& a = c.aln;
    CHECK_EQ(c.index_prefix, std::string("ref.fa"));
    CHECK_EQ(c.in1, std::string("in.bam"));
    CHECK(c.in2.empty());
    CHECK_EQ(a.fnr, 0.04);
    CHECK_EQ(a.max_diff, -1);
    CHECK_EQ(a.max_gapo, 1);
    CHECK_EQ(a.max_gape, 6);
    CHECK(a.gape_mode);
    CHECK_EQ(a.indel_end_skip, 5);
    CHECK_EQ(a.max_del_occ, 10);
    CHECK_EQ(a.seed_len, 32);
    CHECK_EQ(a.max_seed_diff, 2);
    CHECK_EQ(a.max_entries, 8000000);
    CHECK_EQ(a.n_threads, 1);
    CHECK_EQ(a.s_mm, 3);
    CHECK_EQ(a.s_gapo, 11);
    CHECK_EQ(a.s_gape, 4);
    CHECK_EQ(a.max_top2, 30);
    CHECK_EQ(a.trim_qual, 0);
    CHECK(!a.non_stop);
    CHECK_EQ(a.damage, 0.3);
    CHECK(!a.bwa_compat);
    CHECK_EQ(c.output.path, std::string("-"));
    CHECK(!c.output.format.has_value());
    CHECK_EQ(c.io_threads, 0);
    CHECK(!c.input.interleaved);
}

TEST_CASE("cli.adna_settings") {
    const AlnCommandLine c = parse({"-n", "0.01", "-o", "2", "-l", "16500", "-t", "8", "ref", "-", "r2.fq"});
    CHECK_EQ(c.aln.fnr, 0.01);
    CHECK_EQ(c.aln.max_diff, -1);
    CHECK_EQ(c.aln.max_gapo, 2);
    CHECK_EQ(c.aln.seed_len, 16500);
    CHECK_EQ(c.aln.n_threads, 8);
    CHECK_EQ(c.io_threads, 4);  // auto
    CHECK_EQ(c.input.threads, 4);
    CHECK_EQ(c.output.threads, 4);
    CHECK_EQ(c.in1, std::string("-"));
    CHECK_EQ(c.in2, std::string("r2.fq"));
}

TEST_CASE("cli.n_e_and_N_semantics") {
    AlnCommandLine c = parse({"-n", "4", "ref", "in"});
    CHECK_EQ(c.aln.max_diff, 4);
    CHECK(c.aln.fnr < 0);
    c = parse({"-e", "3", "ref", "in"});
    CHECK_EQ(c.aln.max_gape, 3);
    CHECK(!c.aln.gape_mode);
    c = parse({"-e", "-1", "ref", "in"});
    CHECK_EQ(c.aln.max_gape, 6);
    CHECK(c.aln.gape_mode);
    c = parse({"-N", "ref", "in"});
    CHECK(c.aln.non_stop);
    CHECK_EQ(c.aln.max_top2, INT_MAX);
}

TEST_CASE("cli.all_bwa_letters") {
    const AlnCommandLine c = parse({"-i", "7", "-d", "12", "-k", "1", "-m", "1000", "-M", "4", "-O", "12", "-E", "5",
                                    "-R", "40", "-q", "15", "-B", "4", "-I", "-Y", "-L", "-b", "ref", "in"});
    CHECK_EQ(c.aln.indel_end_skip, 7);
    CHECK_EQ(c.aln.max_del_occ, 12);
    CHECK_EQ(c.aln.max_seed_diff, 1);
    CHECK_EQ(c.aln.max_entries, 1000);
    CHECK_EQ(c.aln.s_mm, 4);
    CHECK_EQ(c.aln.s_gapo, 12);
    CHECK_EQ(c.aln.s_gape, 5);
    CHECK_EQ(c.aln.max_top2, 40);
    CHECK_EQ(c.aln.trim_qual, 15);
    CHECK_EQ(c.input.barcode_len, 4);
    CHECK(c.input.illumina13);
    CHECK(c.input.casava_filter);
    CHECK(c.aln.log_gap);
}

TEST_CASE("cli.brewery_and_output_options") {
    AlnCommandLine c = parse({"--damage", "0.5", "--bwa-compat", "-p", "-f", "out.bam", "--ubam", "-r",
                              "@RG\\tID:x", "--xa-hits", "5", "--max-insert", "1000", "--max-pair-occ", "7",
                              "--io-threads", "2", "--cram-ref", "ref.fa", "--batch-size", "10", "-v", "4", "ref",
                              "in.fq"});
    CHECK_EQ(c.aln.damage, 0.5);
    CHECK(c.aln.bwa_compat);
    CHECK(c.input.interleaved);
    CHECK_EQ(c.output.path, std::string("out.bam"));
    CHECK(c.output.format == OutputFormat::UncompressedBam);
    CHECK_EQ(c.output.read_group, std::string("@RG\\tID:x"));
    CHECK_EQ(c.aln.max_xa_hits, 5);
    CHECK_EQ(c.aln.max_insert, 1000);
    CHECK_EQ(c.aln.max_pair_occ, 7);
    CHECK_EQ(c.io_threads, 2);
    CHECK_EQ(c.input.cram_reference, std::string("ref.fa"));
    CHECK_EQ(c.batch_size, size_t{10});
    CHECK(c.verbosity == LogLevel::Debug);
    c = parse({"--out", "x.sam", "--bam", "ref", "in"});
    CHECK(c.output.format == OutputFormat::Bam);
    c = parse({"--sam", "ref", "in"});
    CHECK(c.output.format == OutputFormat::Sam);
    c = parse({"-h"});
    CHECK(c.help);
}

TEST_CASE("cli.presets") {
    // --adna: the aDNA settings; explicit options win whatever their order.
    AlnCommandLine c = parse({"--adna", "ref", "in"});
    CHECK(c.preset == Preset::Adna);
    CHECK_EQ(c.aln.fnr, 0.01);
    CHECK_EQ(c.aln.max_diff, -1);
    CHECK_EQ(c.aln.max_gapo, 2);
    CHECK_EQ(c.aln.seed_len, 16500);
    CHECK_EQ(c.aln.seed_min_len, 0);
    CHECK_EQ(c.aln.ry_err, -1.0);
    c = parse({"-n", "4", "--adna", "-l", "32", "ref", "in"});
    CHECK_EQ(c.aln.max_diff, 4);
    CHECK_EQ(c.aln.fnr, -1.0);
    CHECK_EQ(c.aln.max_gapo, 2);
    CHECK_EQ(c.aln.seed_len, 32);
    // --fast and --sensitive build on --adna.
    c = parse({"--fast", "ref", "in"});
    CHECK(c.aln.fnr > 0.01);  // a smaller difference budget
    CHECK_EQ(c.aln.max_gapo, 2);
    CHECK_EQ(c.aln.seed_len, 16500);
    CHECK_EQ(c.aln.seed_min_len, 0);
    CHECK_EQ(c.aln.ry_err, -1.0);
    CHECK_EQ(parse({"--seed-min-len", "16", "--fast", "ref", "in"}).aln.seed_min_len, 16);
    c = parse({"--sensitive", "ref", "in"});
    CHECK_EQ(c.aln.max_gapo, 2);
    CHECK_EQ(c.aln.seed_min_len, 0);
    CHECK_EQ(c.aln.fnr, 0.01);
    CHECK(c.aln.ry_err > AlnOptions::kDefaultRyErr);
    CHECK(!c.aln.dmg_mapq);
    c = parse({"--sensitive", "--ry-maxdiff", "2", "ref", "in"});
    CHECK_EQ(c.aln.ry_err, -1.0);
    CHECK_EQ(c.aln.ry_max_diff, 2);
    CHECK_EQ(parse({"--fast", "-n", "0.01", "ref", "in"}).aln.fnr, 0.01);
    // No mode: --fast (default since 2026-11-14) on every core; --bwa-defaults gives bwa's generic settings (cli.bwa_defaults).
    c = parse({"ref", "in"});
    CHECK(c.preset == Preset::Fast);
    CHECK_EQ(c.aln.fnr, 0.02);
    CHECK_EQ(c.aln.max_gapo, 2);
    CHECK_EQ(c.aln.seed_len, 16500);
    CHECK(c.aln.n_threads >= 1);
    CHECK_EQ(parse({"-t", "3", "ref", "in"}).aln.n_threads, 3);
    c = parse({"--bwa-defaults", "ref", "in"});
    CHECK(c.preset == Preset::None);
    CHECK_EQ(c.aln.fnr, 0.04);
    CHECK_EQ(c.aln.seed_len, 32);
    CHECK_THROWS_AS(parse({"--bwa-defaults", "--fast", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--adna", "--bwa-defaults", "ref", "in"}), UsageError);
    // Two modes are an error, one twice is not.
    CHECK(parse({"--fast", "--fast", "ref", "in"}).preset == Preset::Fast);
    CHECK_THROWS_AS(parse({"--fast", "--sensitive", "ref", "in"}), UsageError);
    // -t 0: every core.
    CHECK(parse({"-t", "0", "ref", "in"}).aln.n_threads >= 1);
    CHECK_THROWS_AS(parse({"-t", "-1", "ref", "in"}), UsageError);
}

TEST_CASE("cli.full_counts") {
    CHECK(parse({"ref", "in"}).aln.early_stop);
    CHECK(!parse({"--full-counts", "ref", "in"}).aln.early_stop);
}

TEST_CASE("cli.ry_budget") {
    AlnCommandLine c = parse({"ref", "in"});
    CHECK_EQ(c.aln.ry_err, -1.0);  // unset: AlnOptions::kDefaultRyErr, or none with --bwa-compat
    CHECK_EQ(c.aln.ry_max_diff, -1);
    c = parse({"--ry-err", "0.005", "--ry-maxdiff", "2", "ref", "in"});
    CHECK_EQ(c.aln.ry_err, 0.005);
    CHECK_EQ(c.aln.ry_max_diff, 2);
    c = parse({"--ry-maxdiff", "0", "ref", "in"});
    CHECK_EQ(c.aln.ry_max_diff, 0);
    CHECK_THROWS_AS(parse({"--ry-err", "0", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--ry-err", "1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--ry-err", "x", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--ry-maxdiff", "-1", "ref", "in"}), UsageError);
    CHECK(aln_usage().find("--ry-err") != std::string::npos);
}

TEST_CASE("cli.seed_search") {
    AlnCommandLine c = parse({"ref", "in"});
    CHECK(c.aln.search_mode == SearchMode::Auto);
    CHECK_EQ(c.aln.seed_extra, 0);
    CHECK_EQ(c.aln.seed_min_len, 0);
    CHECK(!c.aln.seed_fixed);
    CHECK(parse({"--search", "scheme", "ref", "in"}).aln.search_mode == SearchMode::Scheme);
    CHECK(parse({"--search", "backtrack", "ref", "in"}).aln.search_mode == SearchMode::Backtrack);
    CHECK(parse({"--search", "auto", "ref", "in"}).aln.search_mode == SearchMode::Auto);
    c = parse({"--seed-extra", "2", "--seed-min-len", "20", "ref", "in"});
    CHECK_EQ(c.aln.seed_extra, 2);
    CHECK_EQ(c.aln.seed_min_len, 20);
    CHECK(!c.aln.seed_fixed);
    c = parse({"--seed-fixed", "16", "ref", "in"});
    CHECK_EQ(c.aln.seed_min_len, 16);
    CHECK(c.aln.seed_fixed);
    CHECK_THROWS_AS(parse({"--search", "fast", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--seed-extra", "-1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--seed-fixed", "0", "ref", "in"}), UsageError);
    for (const char* o : {"--search", "--seed-extra", "--seed-min-len", "--seed-fixed"})
        CHECK(aln_usage().find(o) != std::string::npos);
}

TEST_CASE("cli.damage_calibration") {
    AlnCommandLine c = parse({"ref", "in"});  // defaults: the uncalibrated rule (b)
    CHECK_EQ(c.aln.dmg_fnr, -1.0);
    CHECK_EQ(c.aln.dmg_min_len, 0);
    CHECK_EQ(c.aln.dmg_min_info, 0);
    CHECK_EQ(c.aln.dmg_alpha, 0.0);
    CHECK(!c.aln.dmg_mapq);
    c = parse({"--dmg-fnr", "1e-4", "--dmg-min-len", "30", "--dmg-min-info", "12", "--dmg-alpha", "0.01", "--dmg-mapq",
               "ref", "in"});
    CHECK_EQ(c.aln.dmg_fnr, 1e-4);
    CHECK_EQ(c.aln.dmg_min_len, 30);
    CHECK_EQ(c.aln.dmg_min_info, 12);
    CHECK_EQ(c.aln.dmg_alpha, 0.01);
    CHECK(c.aln.dmg_mapq);
    CHECK_EQ(parse({"--dmg-alpha", "0", "ref", "in"}).aln.dmg_alpha, 0.0);
    CHECK_THROWS_AS(parse({"--dmg-fnr", "0", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--dmg-fnr", "1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--dmg-min-len", "-1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--dmg-min-info", "x", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--dmg-alpha", "-0.1", "ref", "in"}), UsageError);
    for (const char* o : {"--dmg-fnr", "--dmg-min-len", "--dmg-min-info", "--dmg-alpha", "--dmg-mapq"})
        CHECK(aln_usage().find(o) != std::string::npos);
}

TEST_CASE("cli.positional_damage") {
    // The fixed positional model (CALIBRATION.md §7): the provisional model of the default estimate, and the
    // model of a run with --damage FLOAT, --damage-decay or --damage-floor (cli.damage_auto_default).
    AlnCommandLine c = parse({"ref", "in"});
    CHECK_EQ(c.aln.damage, 0.3);
    CHECK_EQ(c.aln.damage_decay, 0.1);
    CHECK_EQ(c.aln.damage_floor, 0.1);
    CHECK(!c.aln.ss_library);
    c = parse({"--damage", "0.4", "--damage-decay", "0.3", "--damage-floor", "0.02", "--ss-library", "ref", "in"});
    CHECK_EQ(c.aln.damage, 0.4);
    CHECK_EQ(c.aln.damage_decay, 0.3);
    CHECK_EQ(c.aln.damage_floor, 0.02);
    CHECK(c.aln.ss_library);
    CHECK_EQ(parse({"--damage-decay", "1", "ref", "in"}).aln.damage_decay, 1.0);
    CHECK_THROWS_AS(parse({"--damage-decay", "-0.1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage-decay", "1.5", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage-floor", "1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage-floor", "x", "ref", "in"}), UsageError);
    for (const char* o : {"--damage-decay", "--damage-floor", "--ss-library"})
        CHECK(aln_usage().find(o) != std::string::npos);
    // Options the chosen model ignores are reported (logged by the driver), the others are not.
    CHECK(parse({"ref", "in"}).warnings.empty());
    CHECK(parse({"--damage-decay", "0.3", "--damage-floor", "0.02", "--ss-library", "ref", "in"}).warnings.empty());
    CHECK(parse({"--ss-library", "ref", "in"}).warnings.empty());  // the default model is positional
    CHECK(parse({"--damage-decay", "0", "ref", "in"}).warnings.empty());
    c = parse({"--ss-library", "--damage-decay", "0", "ref", "in"});
    REQUIRE(c.warnings.size() == 1);
    CHECK(c.warnings[0].find("--ss-library") != std::string::npos);
    c = parse({"--damage-floor", "0.2", "--damage-decay", "0", "ref", "in"});
    REQUIRE(c.warnings.size() == 1);
    CHECK(c.warnings[0].find("--damage-floor") != std::string::npos);
    c = parse({"--bwa-compat", "--damage-decay", "0.3", "--ss-library", "ref", "in"});
    REQUIRE(c.warnings.size() == 1);
    CHECK(c.warnings[0].find("--damage-decay, --ss-library") != std::string::npos);
    CHECK(c.warnings[0].find("--bwa-compat") != std::string::npos);
    CHECK(parse({"--bwa-compat", "ref", "in"}).warnings.empty());
}

TEST_CASE("cli.usage_errors") {
    CHECK_THROWS_AS(parse({"ref"}), UsageError);
    CHECK_THROWS_AS(parse({"ref", "a", "b", "c"}), UsageError);
    CHECK_THROWS_AS(parse({"-o", "x", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"-o", "-3", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"-t", "1025", "ref", "in"}), UsageError);  // -t 0 = every core (cli.presets)
    CHECK_THROWS_AS(parse({"-n", "1.5", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "abc", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"-1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"-Z", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--no-such-option", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"ref", "in", "-o"}), UsageError);  // missing argument
    CHECK_THROWS_AS(parse({"-r", "ID:x", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"-p", "ref", "r1.fq", "r2.fq"}), UsageError);
    CHECK_THROWS_AS(parse({"ref", "-", "-"}), UsageError);
    CHECK_THROWS_AS(parse({"-B", "64", "ref", "in"}), UsageError);
}

TEST_CASE("cli.usage_text_mentions_defaults") {
    const std::string u = aln_usage();
    CHECK(u.find("[0.04]") != std::string::npos);
    CHECK(u.find("-n 0.01 -o 2 -l 16500") != std::string::npos);
    CHECK(u.find("--damage") != std::string::npos);
}

TEST_CASE("cli.damage_auto") {
    AlnCommandLine c = parse({"ref", "in"});
    CHECK(c.damage_auto.enabled);  // the default (cli.damage_auto_default)
    CHECK(c.damage_auto.by_default);
    // --damage auto: the positional model, from the default model's parameters.
    c = parse({"--damage", "auto", "ref", "in"});
    CHECK(c.damage_auto.enabled);
    CHECK(!c.damage_auto.by_default);
    CHECK(c.damage_auto.positional());
    CHECK(!c.damage_auto.ss_library);
    const AlnOptions d;
    CHECK_EQ(c.damage_auto.start, d.damage);  // the provisional model is the default one
    CHECK_EQ(c.damage_auto.start_decay, d.damage_decay);
    CHECK_EQ(c.damage_auto.start_floor, d.damage_floor);
    CHECK_EQ(c.aln.damage, 0.3);
    CHECK_EQ(c.aln.damage_decay, 0.1);
    CHECK_EQ(c.aln.damage_floor, 0.1);
    CHECK(c.damage_auto.initial() == (DamageParams{0.3, 0.1, 0.1}));
    CHECK_EQ(c.damage_auto.reads(), uint64_t{10000});  // the positional fit's default
    CHECK_EQ(c.damage_auto.tol, 0.01);
    CHECK(c.damage_auto.rule == DamageAutoOptions::Rule::AB);
    CHECK(c.warnings.empty());
    c = parse({"--damage", "auto", "--ss-library", "ref", "in"});
    CHECK(c.damage_auto.ss_library);  // the curves of the estimate
    CHECK(c.warnings.empty());
    // --damage auto-const: the constant model.
    c = parse({"--damage", "auto-const", "ref", "in"});
    CHECK(c.damage_auto.enabled);
    CHECK(!c.damage_auto.positional());
    CHECK_EQ(c.aln.damage_decay, 0.0);  // implies the constant model
    CHECK_EQ(c.aln.damage, c.damage_auto.start);
    CHECK(c.damage_auto.initial() == (DamageParams{0.3, 0.0, 0.0}));
    CHECK_EQ(c.damage_auto.reads(), uint64_t{2000});
    CHECK(c.warnings.empty());
    c = parse({"--damage", "auto-const", "--damage-tol", "0.005", "--damage-est-max", "5000", "--damage-est-min", "100",
               "--damage-est-mapq", "30", "--damage-est-rule", "a", "--damage-decay", "0", "ref", "in"});
    CHECK_EQ(c.damage_auto.tol, 0.005);
    CHECK_EQ(c.damage_auto.max_units, uint64_t{5000});
    CHECK_EQ(c.damage_auto.min_reads, uint64_t{100});
    CHECK_EQ(c.damage_auto.min_mapq, 30);
    CHECK(c.damage_auto.rule == DamageAutoOptions::Rule::A);
    c = parse({"--damage", "auto", "--damage-tol", "0.02", "--damage-est-min", "100", "ref", "in"});
    CHECK_EQ(c.damage_auto.tol, 0.02);
    CHECK_EQ(c.damage_auto.min_reads, uint64_t{100});
    CHECK(c.warnings.empty());
    // The last --damage wins.
    c = parse({"--damage", "auto", "--damage", "0.2", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    CHECK_EQ(c.aln.damage, 0.2);
    CHECK_EQ(c.aln.damage_decay, 0.1);
    c = parse({"--damage", "auto", "--damage", "auto-const", "ref", "in"});
    CHECK(!c.damage_auto.positional());
    c = parse({"--damage", "auto-const", "--damage", "auto", "ref", "in"});
    CHECK(c.damage_auto.positional());
    // Positional-model options are ignored with a warning under auto-const, as under --damage-decay 0.
    CHECK_EQ(parse({"--damage", "auto-const", "--ss-library", "ref", "in"}).warnings.size(), size_t{1});
    // Errors.
    CHECK_THROWS_AS(parse({"--damage", "auto", "--bwa-compat", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto-const", "--bwa-compat", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto", "--damage-decay", "0.1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto", "--damage-decay", "0", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto", "--damage-floor", "0.01", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto-const", "--damage-decay", "0.1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto", "--damage-tol", "0.00001", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto", "--damage-est-max", "0", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto", "--damage-est-rule", "x", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "Auto", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto-c", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "1", "ref", "in"}), UsageError);
    // --damage-tol and --damage-est-* under a fixed model: a warning.
    c = parse({"--damage-tol", "0.02", "--damage-est-min", "10", "--damage", "0.2", "ref", "in"});
    REQUIRE_EQ(c.warnings.size(), size_t{1});
    CHECK(c.warnings[0].find("--damage-tol, --damage-est-min ignored: they apply to --damage auto / auto-const only") !=
          std::string::npos);
}

// The estimated positional model is the default (2026-11-14); a fixed model when a value or a model
// parameter is given; --bwa-compat turns it off.
TEST_CASE("cli.damage_auto_default") {
    const AlnOptions d;
    const auto is_default_auto = [](const AlnCommandLine& c) {
        return c.damage_auto.enabled && c.damage_auto.by_default && c.damage_auto.positional();
    };
    // 1. No damage-model option: as --damage auto, from the fixed default model, without warnings.
    AlnCommandLine c = parse({"ref", "in"});
    CHECK(is_default_auto(c));
    CHECK(!c.damage_auto.ss_library);
    CHECK(c.damage_auto.initial() == (DamageParams{d.damage, d.damage_decay, d.damage_floor}));
    CHECK_EQ(c.aln.damage, 0.3);
    CHECK_EQ(c.aln.damage_decay, 0.1);
    CHECK_EQ(c.aln.damage_floor, 0.1);
    CHECK_EQ(c.damage_auto.reads(), uint64_t{10000});
    CHECK(c.warnings.empty());
    // ... with the same settings as an explicit --damage auto (only by_default differs).
    AlnCommandLine e = parse({"--damage", "auto", "ref", "in"});
    CHECK(!e.damage_auto.by_default);
    e.damage_auto.by_default = true;
    CHECK(e.damage_auto.initial() == c.damage_auto.initial());
    CHECK_EQ(e.damage_auto.tol, c.damage_auto.tol);
    CHECK_EQ(e.damage_auto.max_units, c.damage_auto.max_units);
    CHECK_EQ(e.damage_auto.reads(), c.damage_auto.reads());
    CHECK_EQ(e.damage_auto.first(), c.damage_auto.first());
    CHECK_EQ(e.damage_auto.min_mapq, c.damage_auto.min_mapq);
    CHECK(e.damage_auto.rule == c.damage_auto.rule);
    // An explicit --damage auto after a --damage FLOAT: requested, not the default.
    c = parse({"--damage", "0.2", "--damage", "auto", "ref", "in"});
    CHECK(c.damage_auto.enabled);
    CHECK(!c.damage_auto.by_default);

    // 2. A fixed model when --damage FLOAT, --damage-decay or --damage-floor is given: the fixed default
    // model with the values given, exactly as before.
    c = parse({"--damage", "0.3", "ref", "in"});  // the old default
    CHECK(!c.damage_auto.enabled);
    CHECK_EQ(c.aln.damage, 0.3);
    CHECK_EQ(c.aln.damage_decay, 0.1);
    CHECK_EQ(c.aln.damage_floor, 0.1);
    CHECK(c.warnings.empty());
    c = parse({"--damage-floor", "0.01", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    CHECK_EQ(c.aln.damage, 0.3);
    CHECK_EQ(c.aln.damage_decay, 0.1);
    CHECK_EQ(c.aln.damage_floor, 0.01);
    CHECK(c.warnings.empty());
    c = parse({"--damage-decay", "0.25", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    CHECK_EQ(c.aln.damage, 0.3);
    CHECK_EQ(c.aln.damage_decay, 0.25);
    CHECK_EQ(c.aln.damage_floor, 0.1);
    c = parse({"--damage-decay", "0", "ref", "in"});  // the constant model at the default rate
    CHECK(!c.damage_auto.enabled);
    CHECK_EQ(c.aln.damage, 0.3);
    CHECK_EQ(c.aln.damage_decay, 0.0);
    CHECK(c.warnings.empty());
    c = parse({"--damage", "0.45", "--damage-decay", "0.2", "--damage-floor", "0.02", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    CHECK_EQ(c.aln.damage, 0.45);
    CHECK_EQ(c.aln.damage_decay, 0.2);
    CHECK_EQ(c.aln.damage_floor, 0.02);
    c = parse({"--damage", "auto", "--damage", "0.2", "ref", "in"});  // the last --damage wins
    CHECK(!c.damage_auto.enabled);
    // --damage auto-const keeps its meaning.
    c = parse({"--damage", "auto-const", "ref", "in"});
    CHECK(c.damage_auto.enabled);
    CHECK(!c.damage_auto.by_default);
    CHECK(!c.damage_auto.positional());
    CHECK_EQ(c.aln.damage_decay, 0.0);
    c = parse({"--damage", "auto-const", "--damage-decay", "0", "ref", "in"});
    CHECK(c.damage_auto.enabled);
    CHECK(!c.damage_auto.positional());
    // An explicit --damage auto with --damage-decay / --damage-floor stays an error.
    CHECK_THROWS_AS(parse({"--damage", "auto", "--damage-decay", "0.2", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage-floor", "0.01", "--damage", "auto", "ref", "in"}), UsageError);

    // 3. --bwa-compat (no damage model) turns the default estimate off silently; an explicit --damage
    // auto with it stays an error.
    c = parse({"--bwa-compat", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    CHECK(c.aln.bwa_compat);
    CHECK(c.warnings.empty());
    c = parse({"--bwa-compat", "--bwa-defaults", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    CHECK(c.warnings.empty());
    CHECK_THROWS_AS(parse({"--bwa-compat", "--damage", "auto", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--damage", "auto-const", "--bwa-compat", "ref", "in"}), UsageError);

    // 4. --damage-tol and --damage-est-* apply under the default estimate (no warning); under a fixed model
    // or --bwa-compat they are reported as ignored.
    c = parse({"--damage-tol", "0.02", "--damage-est-max", "5000", "--damage-est-min", "300", "--damage-est-first", "0",
               "--damage-est-mapq", "30", "--damage-est-rule", "a", "ref", "in"});
    CHECK(is_default_auto(c));
    CHECK_EQ(c.damage_auto.tol, 0.02);
    CHECK_EQ(c.damage_auto.max_units, uint64_t{5000});
    CHECK_EQ(c.damage_auto.reads(), uint64_t{300});
    CHECK_EQ(c.damage_auto.first(), uint64_t{300});  // 0: no coarse iteration
    CHECK_EQ(c.damage_auto.min_mapq, 30);
    CHECK(c.damage_auto.rule == DamageAutoOptions::Rule::A);
    CHECK(c.warnings.empty());
    for (const char* fixed : {"--damage", "--damage-decay", "--damage-floor"}) {
        c = parse({fixed, "0.05", "--damage-tol", "0.02", "--damage-est-rule", "a", "ref", "in"});
        CHECK(!c.damage_auto.enabled);
        REQUIRE_EQ(c.warnings.size(), size_t{1});
        CHECK(c.warnings[0].find("--damage-tol, --damage-est-rule ignored: they apply to --damage auto / auto-const "
                                 "only (a fixed damage model is used") != std::string::npos);
    }
    c = parse({"--bwa-compat", "--damage-est-mapq", "20", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    REQUIRE_EQ(c.warnings.size(), size_t{1});
    CHECK(c.warnings[0].find("--damage-est-mapq ignored: they apply to --damage auto / auto-const only (--bwa-compat "
                             "has no damage model)") != std::string::npos);

    // 5. --ss-library: the single-stranded curves of the default estimate, as with --damage auto.
    c = parse({"--ss-library", "ref", "in"});
    CHECK(is_default_auto(c));
    CHECK(c.damage_auto.ss_library);
    CHECK(c.aln.ss_library);
    CHECK(c.warnings.empty());
    c = parse({"--ss-library", "--damage", "0.3", "ref", "in"});  // the fixed model, ss curves
    CHECK(!c.damage_auto.enabled);
    CHECK(c.aln.ss_library);
    CHECK(c.warnings.empty());
    c = parse({"--ss-library", "--bwa-compat", "ref", "in"});
    CHECK(!c.damage_auto.enabled);
    REQUIRE_EQ(c.warnings.size(), size_t{1});
    CHECK(c.warnings[0].find("--ss-library ignored: --bwa-compat") != std::string::npos);

    // 6. The presets do not change the choice.
    for (const char* preset : {"--adna", "--fast", "--sensitive", "--bwa-defaults"}) {
        c = parse({preset, "ref", "in"});
        CHECK(is_default_auto(c));
        CHECK(c.warnings.empty());
        c = parse({preset, "--damage", "0.3", "ref", "in"});
        CHECK(!c.damage_auto.enabled);
        CHECK_EQ(c.aln.damage_decay, 0.1);
        c = parse({preset, "--damage", "auto", "ref", "in"});
        CHECK(c.damage_auto.enabled);
        CHECK(!c.damage_auto.by_default);
    }

    // The help text: auto is the default, the rule and the fixed model's defaults.
    const std::string u = aln_usage();
    CHECK(u.find("  --damage auto|FLOAT|auto-const\n                        damage model [auto]: auto estimates") !=
          std::string::npos);
    CHECK(u.find("a FLOAT, --damage-decay or\n                        --damage-floor gives a fixed model instead") !=
          std::string::npos);
    CHECK(u.find("(--damage 0.30:\n                        the fixed default model)") != std::string::npos);
    CHECK(u.find("molecule end (--damage-decay 0: everywhere) [0.30]") != std::string::npos);
    CHECK(u.find("for single-stranded libraries [fixed model: 0.1]") != std::string::npos);
    CHECK(u.find("rate --damage-decay decays towards [fixed model: 0.1]") != std::string::npos);
    CHECK(u.find("  --damage auto         (default) estimate the positional model") != std::string::npos);
}

TEST_CASE("cli.proper_quantile") {
    CHECK_EQ(parse({"ref", "in"}).aln.proper_quantile, 0.0);  // bwa's Bayesian bound
    AlnCommandLine c = parse({"--proper-quantile", "0.999", "ref", "in"});
    CHECK_EQ(c.aln.proper_quantile, 0.999);
    CHECK(c.warnings.empty());
    CHECK_THROWS_AS(parse({"--proper-quantile", "0", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--proper-quantile", "1", "ref", "in"}), UsageError);
    CHECK_THROWS_AS(parse({"--proper-quantile", "x", "ref", "in"}), UsageError);
    // --bwa-compat keeps sampe's Gaussian model: ignored, with a warning.
    c = parse({"--bwa-compat", "--proper-quantile", "0.99", "ref", "in"});
    CHECK_EQ(c.aln.proper_quantile, 0.0);
    REQUIRE_EQ(c.warnings.size(), size_t{1});
    CHECK(c.warnings[0].find("--proper-quantile ignored") != std::string::npos);
}

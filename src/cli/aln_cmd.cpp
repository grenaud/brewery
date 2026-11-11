// `brewery aln` driver: ReadSource -> Aligner (batch) -> AlignmentWriter.
#include "align/aligner.hpp"
#include "cli/aln_cli.hpp"
#include "cli/commands.hpp"
#include "io/output.hpp"
#include "io/reads.hpp"
#include "util/error.hpp"
#include "util/log.hpp"
#include "util/timer.hpp"

#include "brewery_version.hpp"

#include <cstdio>
#include <stdexcept>

namespace brewery {

namespace {

void log_summary(const ReadSourceStats& s, uint64_t written, const WallTimer& timer) {
    log_info("read %llu input records: %llu units = %llu single + %llu merged + %llu pairs",
             static_cast<unsigned long long>(s.records), static_cast<unsigned long long>(s.units),
             static_cast<unsigned long long>(s.single), static_cast<unsigned long long>(s.merged),
             static_cast<unsigned long long>(s.pairs));
    if (s.lone_mates)
        log_warning("%llu paired records had no adjacent mate and were aligned as single reads",
                    static_cast<unsigned long long>(s.lone_mates));
    if (s.skipped_secondary || s.skipped_supplementary)
        log_info("skipped %llu secondary and %llu supplementary records",
                 static_cast<unsigned long long>(s.skipped_secondary),
                 static_cast<unsigned long long>(s.skipped_supplementary));
    if (s.skipped_filtered) log_info("dropped %llu Casava-filtered reads (-Y)", static_cast<unsigned long long>(s.skipped_filtered));
    if (s.skipped_short)
        log_info("dropped %llu reads not longer than the barcode (-B)", static_cast<unsigned long long>(s.skipped_short));
    log_info("wrote %llu records; real %.2f s, cpu %.2f s, peak RSS %.1f MB", static_cast<unsigned long long>(written),
             timer.seconds(), process_cpu_seconds(), static_cast<double>(peak_rss_kb()) / 1024.0);
}

}  // namespace

int aln_main(int argc, char** argv, const std::string& command_line) {
    if (argc <= 1) {
        std::fputs(aln_usage().c_str(), stderr);
        return 1;
    }
    AlnCommandLine cl = parse_aln_command_line(argc, argv);
    if (cl.help) {
        std::fputs(aln_usage().c_str(), stdout);
        return 0;
    }
    set_log_level(cl.verbosity);
    for (const std::string& w : cl.warnings) log_warning("%s", w.c_str());
    WallTimer timer;
    {
        const AlnOptions& a = cl.aln;
        const std::string n = a.fnr > 0.0 ? strprintf("%g", a.fnr) : strprintf("%d", a.max_diff);
        log_info("%s: -n %s -o %d -l %d -t %d%s%s", cl.preset == Preset::None ? "bwa aln defaults" : preset_name(cl.preset),
                 n.c_str(), a.max_gapo, a.seed_len, a.n_threads,
                 a.seed_min_len > 0 ? strprintf(" --seed-%s %d", a.seed_fixed ? "fixed" : "min-len", a.seed_min_len).c_str() : "",
                 a.bwa_compat ? " --bwa-compat" : "");
    }

    // Open the input first so that a bad input path fails before the index is loaded.
    ReadSource source = cl.in2.empty() ? ReadSource(cl.in1, cl.input) : ReadSource(cl.in1, cl.in2, cl.input);
    log_debug("input %s: %s%s", cl.in1.c_str(), to_string(source.format()),
              source.is_paired_fastq() ? " (paired files)" : "");

    std::unique_ptr<Aligner> aligner = make_aligner(cl.index_prefix, cl.aln);

    WriterOptions wopt = cl.output;
    wopt.program_version = BREWERY_VERSION;
    wopt.command_line = command_line;
    AlignmentWriter writer(wopt, aligner->references(), source.header_text());

    std::vector<ReadUnit> batch;
    std::vector<UnitResult> results;
    while (source.next_batch(batch, cl.batch_size) > 0) {
        aligner->align_batch(batch, results);
        if (results.size() != batch.size())
            throw std::logic_error("aligner returned " + std::to_string(results.size()) + " results for " +
                                   std::to_string(batch.size()) + " read units");
        for (size_t i = 0; i < batch.size(); ++i) writer.write(batch[i], results[i]);
        log_debug("processed %llu units", static_cast<unsigned long long>(source.stats().units));
    }
    writer.close();
    aligner->log_summary();
    log_summary(source.stats(), writer.records_written(), timer);
    return 0;
}

}  // namespace brewery

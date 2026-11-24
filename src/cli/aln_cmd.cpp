// `brewery aln` driver: ReadSource -> Aligner (pipelined batches) -> AlignmentWriter.
#include "align/aligner.hpp"
#include "align/damage_auto.hpp"
#include "align/engine.hpp"
#include "cli/aln_cli.hpp"
#include "cli/commands.hpp"
#include "io/output.hpp"
#include "io/reads.hpp"
#include "util/error.hpp"
#include "util/log.hpp"
#include "util/timer.hpp"

#include "brewery_version.hpp"

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <deque>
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
        if (cl.damage_auto.enabled) {
            const DamageAutoOptions& da = cl.damage_auto;
            log_info("%s: %s, provisional %s, tolerance %g%s, at most %llu read units, %llu informative reads "
                     "(MAPQ >= %d, rule %s) per iteration%s",
                     da.positional() ? "--damage auto" : "--damage auto-const",
                     da.positional() ? (da.ss_library ? "positional damage model (single-stranded library)"
                                                      : "positional damage model (double-stranded library)")
                                     : "constant damage model",
                     damage_params_string(da.initial()).c_str(), da.tol,
                     da.positional() ? strprintf(" (floor %g)", da.tol * DamageAutoOptions::kFloorTolFactor).c_str() : "",
                     static_cast<unsigned long long>(da.max_units), static_cast<unsigned long long>(da.reads()),
                     da.min_mapq, da.rule == DamageAutoOptions::Rule::A ? "(a) only" : "(a) or (b)",
                     da.by_default ? strprintf("; %s", DamageAutoOptions::kDefaultNote).c_str() : "");
        } else if (!a.bwa_compat) {
            // A fixed model (--damage FLOAT, --damage-decay or --damage-floor given).
            log_info("fixed damage model: %s",
                     a.damage_decay > 0.0
                         ? strprintf("--damage %g --damage-decay %g --damage-floor %g%s", a.damage, a.damage_decay,
                                     a.damage_floor, a.ss_library ? " --ss-library" : "")
                               .c_str()
                         : strprintf("--damage %g --damage-decay 0 (constant)", a.damage).c_str());
        }
    }

    // Open the input first so that a bad input path fails before the index is loaded.
    ReadSource source = cl.in2.empty() ? ReadSource(cl.in1, cl.input) : ReadSource(cl.in1, cl.in2, cl.input);
    log_debug("input %s: %s%s", cl.in1.c_str(), to_string(source.format()),
              source.is_paired_fastq() ? " (paired files)" : "");

    std::unique_ptr<Aligner> aligner = make_aligner(cl.index_prefix, cl.aln);

    WriterOptions wopt = cl.output;
    wopt.program_version = BREWERY_VERSION;
    wopt.command_line = command_line;

    // --damage auto / auto-const (damage_auto.hpp): estimate the damage model on the first batches,
    // which are kept and aligned below with the final model, before the header (its @PG DS names
    // the parameters). On convergence, the units of the last iteration were aligned with the final
    // model already: their results (est.reuse) are written as they are.
    std::vector<std::vector<ReadUnit>> buffered;
    DamageEstimate est;
    if (cl.damage_auto.enabled) {
        WallTimer est_timer;
        est = estimate_damage(
            *aligner, cl.damage_auto,
            [&](std::vector<ReadUnit>& b) { return source.next_batch(b, cl.batch_size) > 0; }, buffered);
        const char* name = est.model == DamageAutoOptions::Model::Positional ? "--damage auto" : "--damage auto-const";
        for (size_t i = 0; i < est.iterations.size(); ++i) {
            const DamageIteration& it = est.iterations[i];
            log_info("%s iteration %zu%s: aligned at %s: %llu informative reads in %llu units, %llu events / %llu sites%s "
                     "-> %s",
                     name, i + 1, it.coarse ? " (coarse)" : "", damage_params_string(it.aligned_at).c_str(),
                     static_cast<unsigned long long>(it.counts.reads), static_cast<unsigned long long>(it.units),
                     static_cast<unsigned long long>(it.counts.events), static_cast<unsigned long long>(it.counts.sites),
                     it.estimate.positional()
                         ? strprintf(" (interior %llu / %llu)", static_cast<unsigned long long>(it.counts.interior_events()),
                                     static_cast<unsigned long long>(it.counts.interior_sites()))
                               .c_str()
                         : "",
                     damage_params_string(it.estimate).c_str());
        }
        // Too few informative reads in the whole input: a warning when the estimate was asked for, info
        // when it is only the default (small inputs would otherwise warn on every default run; the
        // records are those of the fixed default model either way).
        if (est.fallback) {
            const std::string m = strprintf(
                "%s: too few informative reads (%llu, at least --damage-est-min %llu needed) in %llu read "
                "units; using the provisional %s",
                name, static_cast<unsigned long long>(est.partial.reads),
                static_cast<unsigned long long>(cl.damage_auto.reads()),
                static_cast<unsigned long long>(est.set_units), damage_params_string(est.params).c_str());
            if (cl.damage_auto.by_default) log_info("%s", m.c_str());
            else log_warning("%s", m.c_str());
        } else if (est.too_few)
            log_warning("%s: too few informative reads for iteration %zu (%llu, %llu needed, in a whole pass over %llu "
                        "read units); using the last estimate %s",
                        name, est.iterations.size() + 1, static_cast<unsigned long long>(est.partial.reads),
                        static_cast<unsigned long long>(cl.damage_auto.reads()),
                        static_cast<unsigned long long>(est.set_units), damage_params_string(est.params).c_str());
        else if (!est.converged)
            log_warning("%s: the estimate did not converge to within %g in %zu iterations; using the last estimate %s",
                        name, cl.damage_auto.tol, est.iterations.size(), damage_params_string(est.params).c_str());
        const auto ull = [](uint64_t v) { return static_cast<unsigned long long>(v); };
        if (est.reuse.empty())
            log_info("%s; %llu read units aligned in %.2f s; re-aligning the %llu buffered read units with it",
                     est.summary().c_str(), ull(est.units_aligned), est_timer.seconds(), ull(est.buffered_units));
        else
            log_info("%s; %llu read units aligned in %.2f s; keeping the alignments of the last iteration's %llu "
                     "unpaired read units (aligned with it), aligning the other %llu buffered read units",
                     est.summary().c_str(), ull(est.units_aligned), est_timer.seconds(), ull(est.reused_units()),
                     ull(est.buffered_units - est.reused_units()));
        // Keeping the statistics of the reused iteration, which the aligner holds (damage_auto.hpp).
        aligner->restart_with_damage(est.params.end, est.params.decay, est.params.floor, !est.reuse.empty());
        wopt.description = est.summary();
    }

    AlignmentWriter writer(wopt, aligner->references(), source.header_text());

    // The batches are pipelined (DESIGN §8): up to kBatchesInFlight of them are submitted to the
    // aligner at a time, whose threads go on with the later ones while the slowest reads of a batch
    // finish; the oldest is collected and written (in input order) before the next is read. A
    // buffered batch of --damage auto with kept results (est.reuse) is written with them; only its
    // other units are submitted, as a sub-batch that holds every pair of the batch in order (pairs
    // are never kept): the same insert-size model as the whole batch (damage_auto.hpp).
    constexpr size_t kBatchesInFlight = 3;
    struct Held {
        std::vector<ReadUnit> kept_units;  ///< a buffered batch with kept results (the others moved out)
        std::vector<int64_t> kept;         ///< per unit, its index in est.reuse, or -1 (submitted)
        bool submitted = true;             ///< (a buffered batch may have nothing left to align)
        bool from_buffer = false;          ///< one of the --damage auto buffered batches
    };
    size_t buffered_left = buffered.size();  // est.reuse is released after the last buffered batch
    std::deque<Held> held;
    std::vector<ReadUnit> units;
    std::vector<UnitResult> results;
    const auto write_oldest = [&] {
        Held& h = held.front();
        units.clear();
        results.clear();
        if (h.submitted) aligner->collect(units, results);
        if (results.size() != units.size())
            throw std::logic_error("aligner returned " + std::to_string(results.size()) + " results for " +
                                   std::to_string(units.size()) + " read units");
        if (h.kept.empty()) {
            for (size_t i = 0; i < units.size(); ++i) writer.write(units[i], results[i]);
        } else {
            size_t k = 0;
            for (size_t i = 0; i < h.kept.size(); ++i) {
                if (h.kept[i] >= 0) {
                    UnitResult& r = est.reuse[static_cast<size_t>(h.kept[i])];
                    writer.write(h.kept_units[i], r);
                    r = UnitResult{};  // release it once written
                } else {
                    if (k == units.size()) throw std::logic_error("aligner returned too few read units");
                    writer.write(units[k], results[k]);
                    ++k;
                }
            }
        }
        if (h.from_buffer && --buffered_left == 0) std::vector<UnitResult>().swap(est.reuse);
        held.pop_front();
    };
    uint64_t set_pos = 0;  // estimation-set position of the buffered batch's first unit
    for (std::vector<ReadUnit>& b : buffered) {
        if (held.size() >= kBatchesInFlight) write_oldest();
        Held h;
        h.from_buffer = true;
        if (!est.reuse.empty()) {
            std::vector<ReadUnit> todo;
            std::vector<int32_t> kept_lengths;  // the kept merged reads' molecule lengths (DESIGN §7.1)
            h.kept.resize(b.size());
            for (size_t i = 0; i < b.size(); ++i) {
                h.kept[i] = est.reuse_index(set_pos + i);
                if (h.kept[i] < 0) {
                    todo.push_back(std::move(b[i]));
                } else {
                    const int64_t len = molecule_length_sample(b[i], est.reuse[static_cast<size_t>(h.kept[i])]);
                    if (len > 0) kept_lengths.push_back(static_cast<int32_t>(std::min<int64_t>(len, INT32_MAX)));
                }
            }
            set_pos += b.size();
            h.kept_units = std::move(b);
            // A batch whose units are all kept is still submitted (empty) when it has lengths to add.
            h.submitted = !todo.empty() || !kept_lengths.empty();
            if (!kept_lengths.empty()) aligner->add_molecule_lengths(std::move(kept_lengths));
            if (h.submitted) aligner->submit(todo);
        } else {
            aligner->submit(b);
        }
        held.push_back(std::move(h));
        std::vector<ReadUnit>().swap(b);  // release the memory as we go
    }
    std::vector<ReadUnit> batch;
    for (;;) {
        if (held.size() >= kBatchesInFlight) write_oldest();
        if (source.next_batch(batch, cl.batch_size) == 0) break;
        aligner->submit(batch);
        held.emplace_back();
        log_debug("read %llu units", static_cast<unsigned long long>(source.stats().units));
    }
    while (!held.empty()) write_oldest();
    writer.close();
    aligner->log_summary();
    log_summary(source.stats(), writer.records_written(), timer);
    return 0;
}

}  // namespace brewery

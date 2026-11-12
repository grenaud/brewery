#include "align/damage_auto.hpp"

#include "util/error.hpp"
#include "util/log.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace brewery {

namespace {

/// Info messages of the engine (the insert size of every sub-chunk of pairs) would repeat for
/// every estimation chunk: they are shown only at -v 4 during the estimation.
class QuietInfo {
public:
    QuietInfo() : saved_(log_level()) {
        if (saved_ == LogLevel::Info) set_log_level(LogLevel::Warning);
    }
    ~QuietInfo() { set_log_level(saved_); }
    QuietInfo(const QuietInfo&) = delete;
    QuietInfo& operator=(const QuietInfo&) = delete;

private:
    LogLevel saved_;
};

double round_rate(double x) {
    // Divided (not multiplied by kResolution), so the result is the double nearest to the
    // four-decimal number printed in the log: --damage <that number> gives the same rate.
    constexpr double kScale = DamageAutoOptions::kScale;
    const double r = std::round(x * kScale) / kScale;
    return std::clamp(r, 0.0, DamageAutoOptions::kMaxRate);
}

}  // namespace

bool damage_informative(const AlnResult& a, const DamageAutoOptions& o) {
    if (!a.mapped || a.xt != 'U' || a.x0 != 1 || static_cast<int>(a.mapq) < o.min_mapq) return false;
    if (o.rule == DamageAutoOptions::Rule::A && a.rule_b_only) return false;
    return a.n_damageable > 0 || a.n_damage > 0;
}

bool DamageCounts::add(const AlnResult& a, const DamageAutoOptions& o) {
    if (!damage_informative(a, o)) return false;
    ++reads;
    events += static_cast<uint64_t>(std::max(a.n_damage, 0));
    sites += static_cast<uint64_t>(std::max(a.n_damageable, 0));
    return true;
}

void DamageCounts::add(const UnitResult& r, bool paired, const DamageAutoOptions& o) {
    add(r.r1, o);
    if (paired) add(r.r2, o);
}

double DamageCounts::rate() const {
    if (sites == 0) return -1.0;
    return round_rate(static_cast<double>(events) / static_cast<double>(sites));
}

std::string DamageEstimate::summary() const {
    const auto ull = [](uint64_t v) { return static_cast<unsigned long long>(v); };
    uint64_t reads = 0;
    for (const DamageIteration& it : iterations) reads += it.counts.reads;
    if (fallback)
        return strprintf("--damage auto: fallback rate %.4f (too few informative reads: %llu in %llu read units)",
                         delta, ull(partial.reads), ull(set_units));
    const DamageIteration& last = iterations.back();
    return strprintf("--damage auto: rate %.4f (%s after %zu iterations over %llu read units, %llu informative reads; "
                     "last %llu events / %llu sites)",
                     delta, converged ? "converged" : "not converged", iterations.size(), ull(set_units), ull(reads),
                     ull(last.counts.events), ull(last.counts.sites));
}

DamageEstimate estimate_damage(Aligner& aligner, const DamageAutoOptions& o, const BatchSource& next,
                               std::vector<std::vector<ReadUnit>>& buffered) {
    if (!(o.tol >= DamageAutoOptions::kResolution && o.tol < 1.0))
        fail("--damage-tol must be in [%g, 1)", DamageAutoOptions::kResolution);
    if (o.max_units == 0 || o.min_reads == 0 || o.chunk_units == 0 || o.max_iterations <= 0)
        fail("--damage-est-max and --damage-est-min must be positive");
    if (!(o.start >= 0.0 && o.start < 1.0) || !(o.fallback >= 0.0 && o.fallback < 1.0))
        throw std::logic_error("estimate_damage: start/fallback rate out of range");

    DamageEstimate est;
    QuietInfo quiet;
    double rate = o.start;
    aligner.restart_with_damage(rate);
    DamageCounts acc;
    uint64_t acc_units = 0;
    std::vector<ReadUnit> chunk;
    std::vector<UnitResult> results;
    // The estimation set: the first min(max_units, input) units, walked cyclically in sub-chunks of
    // chunk_units at fixed positions of the set (unit `pos` onwards), which may span input batches:
    // the estimate does not depend on --batch-size (nor on the thread count). Its batches are
    // pulled from the input during the first pass, only as far as the next sub-chunk needs.
    std::vector<uint64_t> batch_start;  // first set position of each buffered batch
    uint64_t pulled = 0;                // units in `buffered`
    bool input_done = false;
    const auto pull_until = [&](uint64_t need) {
        while (!input_done && pulled < need) {
            std::vector<ReadUnit> batch;
            if (!next(batch) || batch.empty()) {
                input_done = true;
                break;
            }
            batch_start.push_back(pulled);
            pulled += batch.size();
            est.buffered_units += batch.size();
            buffered.push_back(std::move(batch));
        }
    };
    // Calls f(unit) for the units at set positions [from, from + n), in order.
    const auto for_units = [&](uint64_t from, size_t n, const auto& f) {
        size_t b = static_cast<size_t>(std::upper_bound(batch_start.begin(), batch_start.end(), from) - batch_start.begin()) - 1;
        size_t off = static_cast<size_t>(from - batch_start[b]);
        for (size_t i = 0; i < n; ++i) {
            while (off == buffered[b].size()) {
                ++b;
                off = 0;
            }
            f(buffered[b][off++]);
        }
    };
    uint64_t pos = 0;  // set position of the next unit to align
    bool first_pass = true;
    for (;;) {
        uint64_t n64;
        if (first_pass) {
            pull_until(std::min(pos + static_cast<uint64_t>(o.chunk_units), o.max_units));
            const uint64_t avail = std::min(pulled, o.max_units);
            if (avail <= pos) {  // the set is complete: wrap around (or stop)
                first_pass = false;
                if (est.set_units == 0 || acc_units >= est.set_units) break;  // empty, or a whole pass too few
                pos = 0;
                continue;
            }
            n64 = std::min<uint64_t>(o.chunk_units, avail - pos);
        } else {
            // Later passes stop at the end of the set, and where the units aligned at this rate
            // would cover the set twice (no unit counts twice in one iteration).
            n64 = std::min<uint64_t>({static_cast<uint64_t>(o.chunk_units), est.set_units - pos, est.set_units - acc_units});
        }
        const size_t n = static_cast<size_t>(n64);
        // ReadUnits are move-only: the sub-chunk is moved out of the batches and back.
        chunk.clear();
        for_units(pos, n, [&](ReadUnit& u) { chunk.push_back(std::move(u)); });
        aligner.align_batch(chunk, results);
        size_t i = 0;
        for_units(pos, n, [&](ReadUnit& u) { u = std::move(chunk[i++]); });
        if (results.size() != n) throw std::logic_error("estimate_damage: aligner returned too few results");
        i = 0;
        for_units(pos, n, [&](ReadUnit& u) { acc.add(results[i++], u.paired, o); });
        pos += n;
        if (first_pass) est.set_units = pos;
        est.units_aligned += n;
        acc_units += n;

        if (acc.reads >= o.min_reads && acc.sites > 0) {
            DamageIteration it;
            it.aligned_at = rate;
            it.estimate = acc.rate();
            it.counts = acc;
            it.units = acc_units;
            est.iterations.push_back(it);
            log_debug("--damage auto: iteration %zu: aligned at %.4f, %llu informative reads in %llu units: "
                      "%llu events / %llu sites = %.4f",
                      est.iterations.size(), rate, static_cast<unsigned long long>(acc.reads),
                      static_cast<unsigned long long>(acc_units), static_cast<unsigned long long>(acc.events),
                      static_cast<unsigned long long>(acc.sites), it.estimate);
            acc = DamageCounts{};
            acc_units = 0;
            const bool converged = std::fabs(it.estimate - rate) < o.tol;
            rate = it.estimate;
            if (converged) {
                est.converged = true;
                break;
            }
            if (static_cast<int>(est.iterations.size()) >= o.max_iterations) break;
            aligner.restart_with_damage(rate);
        } else if (!first_pass && acc_units >= est.set_units) {
            break;  // a whole pass over the set at this rate has too few informative reads
        }
        if (!first_pass && pos == est.set_units) pos = 0;  // end of a later pass: wrap around
    }
    est.input_ended = input_done && pulled < o.max_units;
    est.partial = acc;
    if (est.iterations.empty()) {
        est.fallback = true;
        est.delta = o.fallback;
    } else {
        est.delta = est.iterations.back().estimate;
    }
    return est;
}

}  // namespace brewery

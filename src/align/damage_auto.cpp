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
    // The estimation set: the first min(max_units, input) units, walked cyclically in sub-chunks
    // (batch b, offset off); its batches are pulled from the input during the first pass.
    size_t b = 0, off = 0;
    bool first_pass = true;
    for (;;) {
        if (b == buffered.size()) {  // end of what has been pulled
            std::vector<ReadUnit> batch;
            if (first_pass && est.set_units < o.max_units && next(batch) && !batch.empty()) {
                est.buffered_units += batch.size();
                buffered.push_back(std::move(batch));
            } else {
                if (first_pass && est.set_units < o.max_units) est.input_ended = true;
                if (est.set_units == 0 || acc_units >= est.set_units) break;  // empty, or a whole pass too few
                first_pass = false;
                b = 0;
                off = 0;
            }
        }
        std::vector<ReadUnit>& batch = buffered[b];
        // In the first pass the set grows up to max_units; later passes stop at its end.
        uint64_t start_of_batch = 0;
        for (size_t k = 0; k < b; ++k) start_of_batch += buffered[k].size();
        // Later passes also stop where the units aligned at this rate would cover the set twice.
        const uint64_t set_left = first_pass ? o.max_units - est.set_units
                                             : std::min(est.set_units - (start_of_batch + off), est.set_units - acc_units);
        const size_t n = static_cast<size_t>(
            std::min<uint64_t>({static_cast<uint64_t>(o.chunk_units), static_cast<uint64_t>(batch.size() - off), set_left}));
        if (n == 0) {  // the set ends inside this batch (max_units): wrap around
            if (acc_units >= est.set_units) break;  // a whole pass at this rate has too few informative reads
            first_pass = false;
            b = 0;
            off = 0;
            continue;
        }
        // ReadUnits are move-only: the sub-chunk is moved out of the batch and back.
        chunk.clear();
        for (size_t i = 0; i < n; ++i) chunk.push_back(std::move(batch[off + i]));
        aligner.align_batch(chunk, results);
        for (size_t i = 0; i < n; ++i) batch[off + i] = std::move(chunk[i]);
        if (results.size() != n) throw std::logic_error("estimate_damage: aligner returned too few results");
        for (size_t i = 0; i < n; ++i) acc.add(results[i], batch[off + i].paired, o);
        if (first_pass) est.set_units += n;
        est.units_aligned += n;
        acc_units += n;
        off += n;
        if (off == batch.size()) {
            ++b;
            off = 0;
        }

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
        if (!first_pass && b == buffered.size()) {  // end of a later pass: wrap around
            b = 0;
            off = 0;
        }
    }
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

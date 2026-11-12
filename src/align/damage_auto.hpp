// --damage auto: a constant damage rate estimated from the input itself (DESIGN §5.7).
//
// The rate delta of the constant model (P(ref C reads as T), equally G as A) is estimated as
//     delta_hat = sum(d) / sum(m)
// over the primaries of informative reads: mapped, unique (XT:U, X0 = 1), MAPQ >= min_mapq, not
// placed by the mate rescue, and (with Rule::A) accepted by bwa's rule (a); d = damage events
// (YD), m = damageable sites (aligned reference C read as C/T, G read as G/A).
//
// The alignments themselves depend on delta (rule (b) accepts more damage at a higher rate, and
// damage costs -10 log10 delta), so the estimate is a fixed point: starting from `start`, the
// next units are aligned at the current rate until at least `min_reads` informative reads have
// been seen at it; their delta_hat becomes the new rate (rounded to kResolution). The estimation
// has converged when a new rate differs from the one its reads were aligned with by less than
// `tol`. The units used are the estimation set, the first min(max_units, input) units: when an
// iteration needs more, the set is walked again from its start (so a small input still converges,
// on all of its reads). Without convergence after max_iterations, the last rate is used; when a
// whole pass over the set at one rate has fewer than min_reads informative reads and no iteration
// has completed, the rate falls back to `fallback`.
//
// Units are pulled from the input in its own batches, which are all kept (the input may be a
// stream): the caller re-aligns them with the final rate, after Aligner::restart_with_damage, so
// that every read of the output is aligned with that one rate and the output equals a run with
// --damage <rate> --damage-decay 0 (same batches). The estimate depends only on the input and the
// options (sub-chunks at fixed positions of the estimation set, which may span input batches;
// integer sums), not on the number of threads nor on the batch size.
#pragma once

#include "align/aligner.hpp"
#include "align/types.hpp"
#include "io/read.hpp"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace brewery {

struct DamageAutoOptions {
    /// Which alignments are informative: A = only those bwa's rule (a) accepts (d + other
    /// differences within bwa's budget), AB = also those only the damage rule (b) accepts.
    enum class Rule { A, AB };

    bool enabled = false;               ///< --damage auto
    double tol = 0.01;                  ///< --damage-tol
    uint64_t max_units = 1000000;       ///< --damage-est-max: read units used for the estimate at most
    uint64_t min_reads = 2000;          ///< --damage-est-min: informative reads per iteration
    int min_mapq = 25;                  ///< --damage-est-mapq
    Rule rule = Rule::AB;               ///< --damage-est-rule
    double start = 0.3;                 ///< provisional rate of the first iteration
    double fallback = 0.3;              ///< rate used when no iteration completes
    /// Units aligned at a time between checks (at fixed positions of the estimation set, across
    /// input batches; fixed so that the estimate depends on neither the thread count nor the
    /// batch size).
    size_t chunk_units = 4096;
    /// Iterations at most; then the last estimate is used (not converged).
    int max_iterations = 20;

    static constexpr double kScale = 10000.0;    ///< estimates are rounded to 1 / kScale (four decimals)
    static constexpr double kResolution = 1e-4;  ///< = 1 / kScale
    static constexpr double kMaxRate = 0.95;     ///< ... and capped here
};

/// Event and site sums of informative alignments.
struct DamageCounts {
    uint64_t reads = 0;   ///< informative alignments (a pair contributes up to two)
    uint64_t events = 0;  ///< sum of d
    uint64_t sites = 0;   ///< sum of m

    /// Adds `a` if it is informative under `o`; returns whether it was.
    bool add(const AlnResult& a, const DamageAutoOptions& o);
    void add(const UnitResult& r, bool paired, const DamageAutoOptions& o);
    /// sum(d) / sum(m), rounded to kResolution and capped at kMaxRate; -1 without sites.
    double rate() const;
};

/// Whether an alignment is informative for the estimate (see the file comment).
bool damage_informative(const AlnResult& a, const DamageAutoOptions& o);

struct DamageIteration {
    double aligned_at = 0.0;  ///< the rate its reads were aligned with
    double estimate = 0.0;    ///< their delta_hat
    DamageCounts counts;
    uint64_t units = 0;       ///< units aligned in this iteration
};

struct DamageEstimate {
    double delta = 0.0;       ///< the rate to align every read with
    bool converged = false;
    bool fallback = false;    ///< no iteration completed: delta = fallback
    uint64_t set_units = 0;       ///< units of the estimation set (the first min(max_units, input))
    uint64_t units_aligned = 0;   ///< units aligned for the estimate (> set_units after wrapping around)
    uint64_t buffered_units = 0;  ///< units kept in the buffered batches (>= set_units)
    bool input_ended = false;     ///< the input ended within the first max_units units
    std::vector<DamageIteration> iterations;
    DamageCounts partial;     ///< informative reads after the last completed iteration (not used)

    /// One line for the log and the @PG DS field.
    std::string summary() const;
};

/// Pulls the next input batch into `batch`; returns false (batch empty) at the end of the input.
using BatchSource = std::function<bool(std::vector<ReadUnit>& batch)>;

/// Runs the estimation (file comment). Every batch pulled from `next` is appended to `buffered`;
/// the aligner is left at the last rate it aligned with (the caller restarts it with the result).
/// Throws brewery::Error for invalid options.
DamageEstimate estimate_damage(Aligner& aligner, const DamageAutoOptions& o, const BatchSource& next,
                               std::vector<std::vector<ReadUnit>>& buffered);

}  // namespace brewery

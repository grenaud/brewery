// Interface between the `brewery aln` driver and the alignment engine.
//
// The driver reads a batch of ReadUnits, calls align_batch() once, then writes
// results[i] for units[i] in order. An implementation may use opt.n_threads
// threads internally but must return only when the whole batch is done.
#pragma once

#include "align/options.hpp"
#include "align/types.hpp"
#include "io/read.hpp"

#include <memory>
#include <string>
#include <vector>

namespace brewery {

class Aligner {
public:
    virtual ~Aligner() = default;

    /// Reference sequences in index order (written as @SQ lines; tid = position).
    virtual const std::vector<RefSeq>& references() const = 0;

    /// Aligns every unit; on return results.size() == units.size().
    virtual void align_batch(const std::vector<ReadUnit>& units, std::vector<UnitResult>& results) = 0;

    /// Logs the engine's own end-of-run statistics (called once by the driver).
    virtual void log_summary() const {}

    /// Sets the damage model (--damage `delta_end`, --damage-decay `decay`, --damage-floor `floor`;
    /// decay 0: the constant model with rate delta_end, and `floor` is ignored) and forgets
    /// everything earlier batches left behind (the insert-size model of pairs, the statistics), so
    /// that the next batches are aligned exactly as by a new aligner built with those options. Used
    /// by --damage auto (damage_auto.hpp). With `keep_statistics` the statistics (log_summary) are
    /// kept: --damage auto writes the results of the last estimation iteration, aligned since the
    /// previous restart at these parameters, so that they count once. Throws std::logic_error if the
    /// aligner does not support it.
    virtual void restart_with_damage(double delta_end, double decay, double floor, bool keep_statistics);
    void restart_with_damage(double delta_end, double decay, double floor) {
        restart_with_damage(delta_end, decay, floor, false);
    }
    /// Whether align_batch adds to the statistics (on by default). --damage auto turns them off for
    /// the pairs of an estimation iteration whose unpaired units it may reuse, since the pairs are
    /// aligned again for the output (damage_auto.hpp). An aligner without statistics ignores it.
    virtual void count_statistics(bool on) { (void)on; }
    /// The constant model with rate `delta`.
    void restart_with_damage(double delta) { restart_with_damage(delta, 0.0, 0.0); }
};

/// Loads the index named by `prefix` (<prefix>.pac/.ann/.amb/.rybwt/.rysa, written by
/// `brewery index`) and returns the engine (align/engine.hpp). Throws brewery::Error if
/// the index is missing or inconsistent.
std::unique_ptr<Aligner> make_aligner(const std::string& prefix, const AlnOptions& opt);

}  // namespace brewery

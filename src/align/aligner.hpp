// Interface between the `brewery aln` driver and the alignment engine.
//
// The driver reads batches of ReadUnits and hands them over with submit(); collect() returns them
// in the same order, with results[i] for units[i], once aligned, and the driver writes them. Several
// batches may be in flight, so that the aligner's threads go on with the next batch while the slowest
// reads of a batch finish (DESIGN §8). align_batch() aligns one batch and returns when it is done.
#pragma once

#include "align/options.hpp"
#include "align/types.hpp"
#include "io/read.hpp"

#include <cstddef>
#include <deque>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace brewery {

class Aligner {
public:
    virtual ~Aligner() = default;

    /// Reference sequences in index order (written as @SQ lines; tid = position).
    virtual const std::vector<RefSeq>& references() const = 0;

    /// Aligns every unit; on return results.size() == units.size().
    virtual void align_batch(const std::vector<ReadUnit>& units, std::vector<UnitResult>& results) = 0;

    /// Pipelined batches. submit() takes the batch over (`units` is left empty) and may return before
    /// it is aligned; collect() waits for the oldest batch submitted and not yet collected and gives
    /// it back with its results. The results of a batch are those align_batch() would give for it
    /// after the batches submitted before it (pairs depend on the batches before theirs through the
    /// insert-size model): only the timing differs. count_statistics() applies to the batches
    /// submitted while it is set. The defaults align the batch in submit(), with align_batch().
    virtual void submit(std::vector<ReadUnit>& units);
    virtual void collect(std::vector<ReadUnit>& units, std::vector<UnitResult>& results);
    /// Batches submitted and not yet collected.
    virtual size_t pending() const { return done_.size(); }
    /// Gives up the pending batches, as if they had not been submitted (they add nothing to the
    /// statistics nor to the insert-size model of pairs) except that each must still be collected:
    /// its units come back, its results are incomplete. The default can only do this with no batch
    /// pending (it has aligned them already): it throws std::logic_error otherwise.
    virtual void cancel_pending();
    /// How many batches estimate_damage may submit beyond the one it needs next, speculatively
    /// (damage_auto.hpp): 0 for an aligner that aligns in submit().
    virtual size_t speculative_batches() const { return 0; }

    /// Logs the engine's own end-of-run statistics (called once by the driver).
    virtual void log_summary() const {}

    /// Sets the damage model (--damage `delta_end`, --damage-decay `decay`, --damage-floor `floor`;
    /// decay 0: the constant model with rate delta_end, and `floor` is ignored) and forgets
    /// everything earlier batches left behind (the insert-size model of pairs, the statistics), so
    /// that the next batches are aligned exactly as by a new aligner built with those options (no batch
    /// may be pending). Used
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
    /// Molecule lengths of merged reads aligned earlier with the current options, whose results the
    /// caller writes instead of submitting them again (--damage auto's reuse): they join the
    /// molecule-length samples (DESIGN §7.1) with the next batch submitted, as if aligned in it.
    /// Called from the thread that submits. The default ignores them.
    virtual void add_molecule_lengths(std::vector<int32_t> lengths) { (void)lengths; }
    /// The constant model with rate `delta`.
    void restart_with_damage(double delta) { restart_with_damage(delta, 0.0, 0.0); }

private:
    std::deque<std::pair<std::vector<ReadUnit>, std::vector<UnitResult>>> done_;  ///< the defaults' batches
};

/// Loads the index named by `prefix` (<prefix>.pac/.ann/.amb/.rybwt/.rysa, written by
/// `brewery index`) and returns the engine (align/engine.hpp). Throws brewery::Error if
/// the index is missing or inconsistent.
std::unique_ptr<Aligner> make_aligner(const std::string& prefix, const AlnOptions& opt);

}  // namespace brewery

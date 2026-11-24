// The alignment engine (docs/DESIGN.md §4-§6): bwa aln + samse/sampe in one pass.
//
// Per read: bwa -q trimming, 2-bit encoding, D = max_diff_for_length(trimmed length),
// RY search of S = revcomp(read) (ry_search.hpp), and for every RY hit: locate its rows,
// verify each in DNA space with the accept-aware Verifier, merge the verified alignments
// by locus (forward position, strand) and feed s*, d* and the best-locus count back to the
// search. Then the reporting window, c1/c2, MAPQ, the primary hit, XA and the SAM tags.
//
// Paired units follow bwa sampe (pairing.hpp) in three passes over a batch: both mates are
// aligned single-end and keep their window loci; the batch's insert-size model is inferred
// (--bwa-compat: sampe's Gaussian of the pairs with both MAPQs >= 20, or the previous batch's
// model is kept; otherwise the molecule-length model of the merged reads and pairs of every batch
// so far, DESIGN §7.1); then each pair is paired (FR, best pair score, pair MAPQ, mates moved to
// the best pair), gets its XA, and an unpaired pair gets the Smith-Waterman mate rescue
// (damage-aware by default).
//
// Threads (DESIGN §8): a pool of opt.n_threads threads aligns the submitted batches in chunks of 64
// units, the oldest batch first, several batches in flight; pass 2 runs in submission order.
// docs/STATUS.md lists what is validated and the known differences from bwa.
#pragma once

#include "align/aligner.hpp"
#include "align/pairing.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace brewery {

/// Counters summed over every read the engine has aligned.
struct EngineStats {
    uint64_t reads = 0;
    uint64_t mapped = 0;
    uint64_t beyond_bwa_budget = 0;  ///< mapped, but the primary needs the damage rule (b)
    uint64_t dmg_mapq_capped = 0;    ///< of those, MAPQ lowered by --dmg-mapq
    uint64_t trimmed = 0;            ///< shortened by -q
    uint64_t too_many_n = 0;         ///< more Ns than the (RY) difference budget: not searched
    uint64_t ry_below_d = 0;         ///< searched with an RY budget k_RY below the DNA budget D
    uint64_t scheme = 0;             ///< searched with the seed search (--search), not backtracking
    uint64_t search_ns = 0;          ///< thread time in the RY search, verification excluded (steady clock)
    uint64_t verify_ns = 0;          ///< ... in locating and verifying its hits (on_hit)
    uint64_t aborted = 0;            ///< search stopped by the -m queue limit
    uint64_t sampled = 0;            ///< more candidate rows than --max-verify: rows were sampled
    uint64_t early_stops = 0;        ///< reads whose verification stopped early (AlnOptions::early_stop)
    uint64_t capped = 0;             ///< reads that ran out of --max-work (MAPQ 0)
    uint64_t capped_mapped = 0;      ///< of those, reported at their best locus so far
    uint64_t verified = 0;           ///< candidate rows verified in DNA space
    uint64_t window_queries = 0;     ///< loci asked for an alignment within the window's differences
    uint64_t popped = 0;             ///< search entries expanded
    uint64_t located = 0;            ///< single-row search entries switched to text mode
    uint64_t row_pops = 0;           ///< search entries handled with a row set (--hi-rows)
    uint64_t row_dead = 0;           ///< search entries dropped because row mode killed every row
    uint64_t rows_filtered = 0;      ///< candidate rows row mode removed before locating
    // sampe
    uint64_t pairs = 0;              ///< paired units
    uint64_t proper = 0;             ///< pairs flagged proper (pairing or rescue)
    uint64_t moved = 0;              ///< ends moved by pairing with a MAPQ > 0 (bwa's cnt_chg)
    uint64_t sw_singletons = 0;      ///< rescue attempts on pairs with one end unmapped
    uint64_t sw_singletons_mated = 0;
    uint64_t sw_discordant = 0;      ///< rescue attempts on unpaired pairs with both ends mapped
    uint64_t sw_discordant_fixed = 0;
    uint64_t isize_batches = 0;      ///< batches with pairs
    uint64_t isize_failed = 0;       ///< ... of them without their own insert-size estimate

    EngineStats& operator+=(const EngineStats& o);
};

class Engine final : public Aligner {
public:
    /// Loads <prefix>.pac/.ann/.amb and <prefix>.rybwt/.rysa (and <prefix>.ryhi for
    /// opt.hi_rows > 0); throws brewery::Error.
    Engine(const std::string& prefix, const AlnOptions& opt);
    ~Engine() override;
    Engine(const Engine&) = delete;
    Engine& operator=(const Engine&) = delete;

    const std::vector<RefSeq>& references() const override;

    /// Splits the batch over opt.n_threads threads; each read is aligned deterministically
    /// (ties are broken with an RNG seeded from the read name), so the output does not depend
    /// on the number of threads. Single and merged reads do not depend on the batch either;
    /// pairs do, through the batch's insert-size model, as in bwa sampe (outside --bwa-compat
    /// the model of the molecule lengths of this batch and the ones before it, DESIGN §7.1). Throws std::logic_error
    /// if a submitted batch is pending.
    void align_batch(const std::vector<ReadUnit>& units, std::vector<UnitResult>& results) override;

    /// Aligner::submit: the batch joins the queue of the worker pool (opt.n_threads threads), which
    /// takes chunks of the oldest pending batch that has some left, so that the threads go on with
    /// the next batches while the slowest reads of a batch finish (DESIGN §8).
    void submit(std::vector<ReadUnit>& units) override;
    /// Aligner::collect; rethrows the first exception a worker met in that batch.
    void collect(std::vector<ReadUnit>& units, std::vector<UnitResult>& results) override;
    size_t pending() const override;
    /// Aligner::cancel_pending: the workers stop at their next read unit of a cancelled batch.
    void cancel_pending() override;
    /// Aligner::speculative_batches: kSpeculativeBatches with more than one thread (a single thread
    /// would gain nothing from them), else 0.
    size_t speculative_batches() const override;
    static constexpr size_t kSpeculativeBatches = 16;

    void log_summary() const override;

    /// Aligner::restart_with_damage: the constant model (decay 0) or the positional model with
    /// these parameters (opt.bwa_compat must be false; throws brewery::Error otherwise or if
    /// delta_end or floor is not in [0, 1) or decay not in [0, 1]).
    void restart_with_damage(double delta_end, double decay, double floor, bool keep_statistics) override;
    using Aligner::restart_with_damage;
    /// Aligner::count_statistics: off, align_batch leaves the statistics as they were.
    void count_statistics(bool on) override;

    /// Aligns one read single-end on the calling thread (worker 0's state: do not call
    /// concurrently with itself, nor while a batch is pending).
    AlnResult align_read(const Read& read);

    /// The statistics of the batches collected (with count_statistics on) and of align_read; not
    /// while a batch is pending.
    EngineStats stats() const;

    /// The insert-size estimate of the last batch that had pairs (ok = false: that batch gave
    /// none; then the model of the batch before is used, if any); not while a batch is pending.
    InsertSizeEstimate last_insert_size() const;

    /// Aligner::add_molecule_lengths (ignored with --bwa-compat).
    void add_molecule_lengths(std::vector<int32_t> lengths) override;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

/// The molecule-length sample of an unpaired unit (DESIGN §7.1): for a merged read mapped with
/// MAPQ >= 20, the reference span of its alignment with its soft-clipped ends; else -1.
int64_t molecule_length_sample(const ReadUnit& unit, const UnitResult& result);

/// bwa's -q trimming (bwa_trim_read, spec §3.1): the length kept for `qual` (raw Phred,
/// capped at 93 as bwa caps BAM qualities) with threshold `trim_qual`; never below 35 bp
/// (BWA_MIN_RDLEN), and `len` itself when trim_qual < 1 or there are no qualities.
int bwa_trimmed_length(const std::vector<uint8_t>& qual, int len, int trim_qual);

}  // namespace brewery

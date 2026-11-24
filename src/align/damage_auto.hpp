// --damage auto and --damage auto-const: damage parameters estimated from the input itself
// (DESIGN §5.7). The positional estimate (--damage auto) is also the default of `brewery aln` when no
// --damage, --damage-decay, --damage-floor or --bwa-compat is given (DamageAutoOptions::by_default).
//
// Informative alignments. The primaries of informative reads: mapped, unique (XT:U, X0 = 1),
// MAPQ >= min_mapq, not placed by the mate rescue, and (with Rule::A) accepted by bwa's rule (a).
// A damageable site is an aligned reference C read as C/T or G read as G/A (in read orientation:
// a C->T site if the read base is C/T, a G->A site if it is G/A); a damage event is such a site
// whose read base differs (T, A).
//
// --damage auto-const (Model::Constant) estimates the rate delta of the constant model,
//     delta_hat = sum(d) / sum(m)
// over the informative alignments (d = damage events, YD; m = damageable sites).
//
// --damage auto (Model::Positional) estimates the positional model of DESIGN §5.6,
//     f(dist) = floor + (end - floor) * (1 - decay)^dist,
// dist being the distance from the molecule end where the site's substitution type is raised,
// as the read's DamageProfile defines it (merged reads ds: C->T from the 5' end, G->A from the
// 3' end; --ss-library: C->T from both ends, G->A flat; mates: C->T from their own 5' end, G->A
// flat; ss mate 2: G->A from its 5' end, C->T flat). Every damageable site of an informative
// alignment is counted in the bin of its dist (0 .. kMaxDist-1; longer distances in the last
// bin) or, on a flat curve, in the flat bin (rate floor). The read's reference bases come from the
// alignment's CIGAR and MD (forward reference orientation; reverse-strand alignments are mapped
// to read position L-1-q and complemented), the read bases from the read itself (DamageProfile
// positions are on the read as sequenced: -q trimming clips bases, not the molecule).
// (end, decay, floor) is the maximum of the binomial log-likelihood
//     sum over bins b of  e_b log f_b + (n_b - e_b) log(1 - f_b)
// (n_b sites, e_b events; f_b = f(dist_b), floor for the flat bin), with 0 <= floor <= end <= 0.95
// and decay on the grid 0.005, 0.010, ..., 0.950 (fit_damage_curve). For a fixed decay the
// log-likelihood is concave in (end, floor) (f is linear in them, the binomial log-likelihood is
// concave in f), so it is maximised by coordinate ascent: floor starts from the interior sites
// (dist >= kInteriorDist or flat; all sites if there are fewer than kMinInteriorSites of them),
// then, alternately, the best (decay, end) for that floor (every grid decay, end by golden-section
// search) and the best floor for that (decay, end) (golden-section search), until the floor stops
// changing. end and floor are rounded to four decimals, as the constant estimate.
//
// The alignments themselves depend on the parameters (rule (b) accepts more damage at a higher
// rate, damage costs -10 log10 rate), so the estimate is a fixed point: starting from the
// provisional parameters (the fixed default model 0.3 / 0.1 / 0.1; constant: 0.3), the next
// units are aligned at the current parameters until at least reads() informative reads have
// been seen at them; their estimate becomes the new parameters. The first iteration is coarse: it
// stops after first() informative reads (--damage-est-first; by default reads() / kFirstDivisor, at
// least kMinFirstReads, at most reads(), so --damage auto: 2,000 of 10,000), since the provisional
// parameters are usually far from the sample's and only a rough estimate is needed to start from. A
// coarse iteration is never accepted as converged: at least one full iteration of reads() follows.
// Small inputs skip it: when the coarse iteration has its first() reads, and the whole estimation
// set at its rate of informative reads (units / informative reads) would hold fewer than reads(), no
// full iteration could complete; the first iteration then goes on as a full one at the provisional
// parameters (as without the coarse iteration), instead of adding a pass before the fallback. The
// coarse iteration counts in max_iterations and in the iterations of summary() (which says so).
// Converged when the estimate of a full iteration is within the tolerance of the parameters its
// reads were aligned with (constant: |delta change| < tol; positional: the largest change of
// f(dist) over all dist < tol and |floor change| < tol/10; DamageAutoOptions::converged). The units
// used are the estimation set, the first min(max_units, input) units: when an iteration needs more,
// the set is walked again from its start (so a small input still converges, on all of its reads).
// Without convergence after max_iterations, the last estimate is used; when a whole pass over the
// set at one setting has fewer informative reads than the iteration needs, the last estimate is
// used if a full iteration has completed, else the provisional parameters (fallback; also when
// only the coarse iteration completed, or max_iterations is 1 with a coarse first iteration: the
// coarse estimate is never the result).
//
// The final parameters. On convergence they are the parameters the last iteration's reads were
// ALIGNED with (DamageIteration::aligned_at; its estimate is within the tolerance of them by the
// definition of convergence), so that the alignments of that iteration are exactly those of a run
// with --damage E --damage-decay D --damage-floor F and are written as they are (reuse, below).
// Without convergence: the last estimate (or the provisional parameters, fallback).
//
// Units are pulled from the input in its own batches, which are all kept (the input may be a
// stream): the caller aligns them with the final parameters, after Aligner::restart_with_damage,
// so that every read of the output is aligned with them and the output equals a run with
// --damage E --damage-decay D --damage-floor F (constant: --damage E --damage-decay 0), same
// batches. The estimate depends only on the input and the options (sub-chunks at fixed positions
// of the estimation set, which may span input batches; integer counts; a deterministic fit), not
// on the number of threads nor on the batch size.
//
// Reuse of the converged iteration (DamageEstimate::reuse). The results of the last iteration's
// units are kept (indexed by estimation-set position from reuse_from, cyclically: an iteration may
// wrap around the set, but holds no unit twice; at most max_units results, of the current
// iteration only) and, on convergence, written instead of aligning those units again. This is exact
// because the result of an unpaired unit depends only on the unit, the options and the damage
// parameters, not on the other units of its batch nor on earlier batches (checked in engine.cpp,
// 2026-11-14): Engine::Impl::align_read resets every per-read field of its Worker (loci, locus map,
// rejects, the scheme and RY searchers' queues and counters) and seeds the Worker's Rng from the
// read name (read_seed), so neither the thread that aligns a read nor that thread's history
// matters (-t 1 = -t 4); the verifier, the banded aligner and the pairing code keep only per-thread
// scratch buffers (thread_local), cleared before use; the search parameters do not depend on the
// damage model; restart_with_damage recomputes everything derived from it. The batch-dependent
// state is that of PAIRS: the insert-size model is inferred per batch (--bwa-compat: from the
// batch's pairs, falling back to the previous batch's; otherwise from the molecule lengths of the
// merged reads and pairs of this batch and the ones before it, DESIGN §7.1), and pairing and the
// mate rescue use it, so a pair aligned in an estimation sub-chunk may differ from the same pair in
// its input batch. Hence pairs are never reused: only the unpaired units (single, merged, lone mates)
// of the iteration are, and the pairs are aligned again. The units that are not reused are aligned
// in sub-batches of their input batch, which keep all of its pairs in their order, and the molecule
// lengths of its reused merged reads go with them (Aligner::add_molecule_lengths; an input batch
// without pairs or merged reads leaves the insert-size state alone), so the insert-size models, and
// the pairs' results, are those of the plain run.
// The engine's statistics (log_summary) count every output read once: the aligner is restarted
// before every iteration, and in an iteration that may be reused the pairs of each sub-chunk are
// aligned on their own call after its unpaired units, with the statistics off
// (Aligner::count_statistics; same results, as the molecule lengths of the sub-chunk's merged reads
// are pooled before the pairs' model is built), so at convergence the statistics are exactly
// those of the reused units; the caller restarts the aligner keeping them
// (Aligner::restart_with_damage(..., keep_statistics)). The statistics of the earlier iterations
// are dropped, as before.
//
// Speculation (DESIGN §8). The sub-chunks go through the aligner's pipeline (Aligner::submit); with
// Aligner::speculative_batches() > 0 (the engine with more than one thread) the sub-chunks that would
// follow in the same iteration are submitted ahead, so that the threads need not wait for the
// slowest read of a sub-chunk. They are those the loop would take next (within the units pulled
// already during the first pass), aligned at the iteration's parameters after the sub-chunks before
// them, so their results are those the loop would get; when the iteration ends, the ones it did not
// need are cancelled (Aligner::cancel_pending) and their units put back before the restart. Nothing
// the estimate or the output depends on changes.
#pragma once

#include "align/aligner.hpp"
#include "align/scoring.hpp"
#include "align/types.hpp"
#include "io/read.hpp"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace brewery {

/// Parameters of the damage model: the constant model (decay 0; `end` everywhere, floor unused) or
/// the positional model f(dist) = floor + (end - floor) (1 - decay)^dist.
struct DamageParams {
    double end = 0.3;
    double decay = 0.0;
    double floor = 0.0;

    bool positional() const { return decay > 0.0; }
    /// f(dist) as DamageModel::rate computes it (end everywhere under the constant model).
    double rate(int dist) const;
    bool operator==(const DamageParams& o) const { return end == o.end && decay == o.decay && floor == o.floor; }
};

struct DamageAutoOptions {
    /// Which alignments are informative: A = only those bwa's rule (a) accepts (d + other
    /// differences within bwa's budget), AB = also those only the damage rule (b) accepts.
    enum class Rule { A, AB };
    /// What is estimated: the constant rate (--damage auto-const) or the positional model (--damage auto).
    enum class Model { Constant, Positional };

    bool enabled = false;               ///< --damage auto or auto-const, or the default (by_default)
    Model model = Model::Positional;
    /// The positional estimate as `brewery aln`'s default (no --damage, --damage-decay or
    /// --damage-floor given; not --bwa-compat), not requested with --damage auto: logged and written
    /// to @PG DS as such, and too few informative reads is logged as info, not as a warning.
    bool by_default = false;
    bool ss_library = false;            ///< --ss-library: the curves of the positional model
    double tol = 0.01;                  ///< --damage-tol
    uint64_t max_units = 1000000;       ///< --damage-est-max: read units used for the estimate at most
    /// --damage-est-min: informative reads per iteration; 0 = the model's default (reads()).
    uint64_t min_reads = 0;
    /// --damage-est-first: informative reads of the first (coarse) iteration; -1 = the default
    /// (first()), 0 = reads() (no coarse iteration).
    int64_t first_reads = -1;
    /// Whether the converged iteration's results may be reused (file comment; tests switch it off).
    bool reuse = true;
    int min_mapq = 25;                  ///< --damage-est-mapq
    Rule rule = Rule::AB;               ///< --damage-est-rule
    /// Provisional parameters of the first iteration, also used when no iteration completes:
    /// the fixed default model of `brewery aln` (AlnOptions: --damage 0.3 --damage-decay 0.1
    /// --damage-floor 0.1, used when one of them is given; the constant model: 0.3).
    double start = 0.3;
    double start_decay = 0.1;
    double start_floor = 0.1;
    /// Units aligned at a time between checks (at fixed positions of the estimation set, across
    /// input batches; fixed so that the estimate depends on neither the thread count nor the
    /// batch size).
    size_t chunk_units = 4096;
    /// Iterations at most; then the last estimate is used (not converged).
    int max_iterations = 20;

    static constexpr double kScale = 10000.0;    ///< estimates are rounded to 1 / kScale (four decimals)
    static constexpr double kResolution = 1e-4;  ///< = 1 / kScale
    static constexpr double kMaxRate = 0.95;     ///< ... and capped here
    /// The floor's tolerance is tol * kFloorTolFactor (DESIGN §5.7: the floor applies to most sites).
    static constexpr double kFloorTolFactor = 0.1;

    /// The default of min_reads: the positional fit needs more reads than the constant rate for the
    /// same tolerance (DESIGN §5.7: with 2,000 reads its sampling error is about the default tol).
    static constexpr uint64_t kMinReadsConstant = 2000;
    static constexpr uint64_t kMinReadsPositional = 10000;

    bool positional() const { return model == Model::Positional; }
    /// The default of first_reads: reads() / kFirstDivisor, at least kMinFirstReads (chosen on the
    /// dev sets, DESIGN §5.7: 1,000-5,000 cost about the same; fewer reads make the full iteration
    /// after the coarse one converge less often, more make the coarse iteration dearer).
    static constexpr uint64_t kFirstDivisor = 5;
    static constexpr uint64_t kMinFirstReads = 2000;

    /// Informative reads per iteration: min_reads, or the model's default.
    uint64_t reads() const { return min_reads ? min_reads : positional() ? kMinReadsPositional : kMinReadsConstant; }
    /// Informative reads of the first iteration (at most reads()).
    uint64_t first() const;
    /// Whether the first iteration is coarse (first() < reads()): it is never accepted as converged.
    bool coarse_first() const { return first() < reads(); }
    /// The provisional parameters (start*, decay 0 under the constant model).
    DamageParams initial() const;
    /// Whether `estimate`, from reads aligned with `aligned_at`, ends the iteration (file comment).
    bool converged(const DamageParams& aligned_at, const DamageParams& estimate) const;

    /// Appended to the log's start line and to @PG DS when by_default.
    static constexpr const char* kDefaultNote =
        "estimated by default (no --damage, --damage-decay or --damage-floor given)";
};

/// Event and site counts of informative alignments.
struct DamageCounts {
    /// Distance bins of the positional estimate: dist 0 .. kMaxDist-1 (larger distances in the
    /// last), then the flat bin.
    static constexpr int kMaxDist = 1024;
    static constexpr size_t kFlatBin = kMaxDist;
    static constexpr size_t kBins = kMaxDist + 1;
    /// The interior sites (logging, the fit's first floor): dist >= kInteriorDist or flat.
    static constexpr int kInteriorDist = 25;

    uint64_t reads = 0;   ///< informative alignments (a pair contributes up to two)
    uint64_t events = 0;  ///< sum of d (YD)
    uint64_t sites = 0;   ///< sum of m
    /// Per-bin damageable sites and damage events (positional estimate only; empty otherwise).
    /// Sites at a reference N are not counted, so their sums can fall short of `sites`/`events`.
    std::vector<uint64_t> bin_sites, bin_events;

    /// Adds `a` if it is informative under `o` (totals only); returns whether it was.
    bool add(const AlnResult& a, const DamageAutoOptions& o);
    /// Adds `a`, the alignment of `read`, if it is informative under `o`: the totals, and with
    /// Model::Positional the sites binned by distance (add_sites). Returns whether it was.
    bool add(const AlnResult& a, const Read& read, const DamageAutoOptions& o);
    /// Both mates of a paired unit.
    void add(const UnitResult& r, const ReadUnit& u, const DamageAutoOptions& o);
    /// Totals only, from the results alone (the constant estimate).
    void add(const UnitResult& r, bool paired, const DamageAutoOptions& o);
    /// sum(d) / sum(m), rounded to kResolution and capped at kMaxRate; -1 without sites.
    double rate() const;
    /// Sites and events with dist >= kInteriorDist or on a flat curve.
    uint64_t interior_sites() const;
    uint64_t interior_events() const;
};

/// Whether an alignment is informative for the estimate (see the file comment).
bool damage_informative(const AlnResult& a, const DamageAutoOptions& o);

/// The molecule ends a read covers (DESIGN §5.6): merged, adapter-trimmed and plain single-end
/// reads both, mates and lone mates only their own 5' end.
DamageEnds damage_ends_of(const Read& read);

/// Adds the damageable sites of the mapped alignment `a` of `read` (as sequenced; its CIGAR spans
/// the whole read, -q clips included, and MD is filled) to the bins of `c` (sized on first use),
/// each at prof.dist(i, b) for read position i and read base b in read orientation. Sites at a
/// reference or read N are skipped. Throws std::logic_error if CIGAR, MD and the read disagree.
void add_damage_sites(const AlnResult& a, const Read& read, const DamageProfile& prof, DamageCounts& c);

/// The maximum-likelihood positional parameters for the binned counts (file comment); false
/// (out unchanged) without sites.
bool fit_damage_curve(const std::vector<uint64_t>& bin_sites, const std::vector<uint64_t>& bin_events,
                      DamageParams& out);

struct DamageIteration {
    DamageParams aligned_at;  ///< the parameters its reads were aligned with
    DamageParams estimate;    ///< their estimate
    DamageCounts counts;
    uint64_t units = 0;       ///< units aligned in this iteration
    bool coarse = false;      ///< the coarse first iteration (first() informative reads; never converged)
};

struct DamageEstimate {
    DamageAutoOptions::Model model = DamageAutoOptions::Model::Positional;
    bool by_default = false;  ///< DamageAutoOptions::by_default (summary() says so)
    /// The parameters to align every read with: converged, the last iteration's aligned_at; else its
    /// estimate (fallback: the provisional parameters).
    DamageParams params;
    bool converged = false;
    bool fallback = false;    ///< no full iteration completed: params = the provisional ones
    /// The last iteration ended on a whole pass over the set with too few informative reads (an
    /// earlier full iteration completed: params = its estimate, not converged).
    bool too_few = false;
    uint64_t set_units = 0;       ///< units of the estimation set (the first min(max_units, input))
    uint64_t units_aligned = 0;   ///< units aligned for the estimate (> set_units after wrapping around)
    uint64_t buffered_units = 0;  ///< units kept in the buffered batches (>= set_units)
    bool input_ended = false;     ///< the input ended within the first max_units units
    std::vector<DamageIteration> iterations;
    DamageCounts partial;     ///< informative reads after the last completed iteration (not used)
    /// Converged with a reusable last iteration (file comment): the results of its units, the unit
    /// at estimation-set position (reuse_from + i) % set_units in reuse[i]; they equal the results
    /// of the plain run with `params`, except where reuse_skip[i] (a pair: no result, aligned
    /// again). Empty otherwise.
    std::vector<UnitResult> reuse;
    std::vector<bool> reuse_skip;
    uint64_t reuse_from = 0;

    /// The index in `reuse` of the kept result of the unit at estimation-set position `pos`, or -1
    /// if it has none (not in the last iteration, or a pair).
    int64_t reuse_index(uint64_t pos) const;
    /// The units with a kept result.
    uint64_t reused_units() const;

    /// One line for the log and the @PG DS field: "--damage auto: ..." or "--damage auto-const: ...",
    /// followed by "; " DamageAutoOptions::kDefaultNote when by_default.
    std::string summary() const;
};

/// The parameters as options: "--damage E" (constant) or "--damage E --damage-decay D
/// --damage-floor F" (four decimals, the values the estimate holds exactly).
std::string damage_params_string(const DamageParams& p);

/// Pulls the next input batch into `batch`; returns false (batch empty) at the end of the input.
using BatchSource = std::function<bool(std::vector<ReadUnit>& batch)>;

/// Runs the estimation (file comment). Every batch pulled from `next` is appended to `buffered`;
/// the aligner is left at the last parameters it aligned with, with the statistics of the last
/// iteration (the caller restarts it with the result, keeping the statistics when it writes
/// `reuse`). Throws brewery::Error for invalid options.
DamageEstimate estimate_damage(Aligner& aligner, const DamageAutoOptions& o, const BatchSource& next,
                               std::vector<std::vector<ReadUnit>>& buffered);

}  // namespace brewery

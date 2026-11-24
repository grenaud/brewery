#include "align/damage_auto.hpp"

#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <cmath>
#include <deque>
#include <iterator>
#include <limits>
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

// ---- the positional fit ---------------------------------------------------------------------

/// Decay grid of the fit: kDecayStep * k for k = 1 .. kDecaySteps, in units of 1e-4 so that each
/// value is the double nearest to its decimal (as printed with four decimals).
constexpr int kDecayStepUnits = 50;  // 0.005
constexpr int kDecaySteps = 190;     // .. 0.95
/// The first floor of the fit comes from the interior sites if there are at least this many.
constexpr uint64_t kMinInteriorSites = 500;
/// Golden-section searches stop below this interval width; coordinate ascent stops when the floor
/// moves by less (both far below the four decimals of the result).
constexpr double kFitTol = 1e-9;
constexpr int kMaxFitRounds = 100;

/// The binomial log-likelihood of binned counts under f(dist) = floor + amp (1 - decay)^dist.
class CurveLikelihood {
public:
    CurveLikelihood(const std::vector<uint64_t>& sites, const std::vector<uint64_t>& events) {
        for (size_t b = 0; b < sites.size(); ++b) {
            if (sites[b] == 0) continue;
            const double n = static_cast<double>(sites[b]), e = static_cast<double>(events[b]);
            if (b == DamageCounts::kFlatBin) {
                flat_n_ += n;
                flat_e_ += e;
            } else {
                dist_.push_back(static_cast<int>(b));
                n_.push_back(n);
                e_.push_back(e);
            }
        }
        w_.assign(dist_.size(), 1.0);
    }

    /// Sets the decay: w = (1 - decay)^dist per bin, as DamageModel::rate computes it.
    void set_decay(double decay) {
        for (size_t i = 0; i < dist_.size(); ++i) w_[i] = std::pow(1.0 - decay, static_cast<double>(dist_[i]));
    }

    double operator()(double floor, double amp) const {
        double s = term(flat_n_, flat_e_, floor);
        for (size_t i = 0; i < dist_.size(); ++i) s += term(n_[i], e_[i], floor + amp * w_[i]);
        return s;
    }

private:
    static double term(double n, double e, double r) {
        double s = 0.0;
        if (e > 0.0) s += e * std::log(r);  // -inf at r = 0: no maximum there
        if (n > e) s += (n - e) * std::log1p(-r);
        return s;
    }

    std::vector<int> dist_;
    std::vector<double> n_, e_, w_;
    double flat_n_ = 0.0, flat_e_ = 0.0;
};

/// The maximum of the concave function f on [lo, hi] by golden-section search.
template <class F>
double golden_max(double lo, double hi, const F& f) {
    if (!(hi > lo)) return lo;
    const double g = (std::sqrt(5.0) - 1.0) / 2.0;
    double a = lo, b = hi;
    double x1 = b - g * (b - a), x2 = a + g * (b - a);
    double f1 = f(x1), f2 = f(x2);
    while (b - a > kFitTol) {
        if (f1 < f2) {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + g * (b - a);
            f2 = f(x2);
        } else {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = b - g * (b - a);
            f1 = f(x1);
        }
    }
    return (a + b) / 2.0;
}

}  // namespace

double DamageParams::rate(int dist) const {
    if (!positional()) return end;
    return floor + (end - floor) * std::pow(1.0 - decay, static_cast<double>(dist));
}

DamageParams DamageAutoOptions::initial() const {
    if (!positional()) return DamageParams{start, 0.0, 0.0};
    return DamageParams{start, start_decay, start_floor};
}

uint64_t DamageAutoOptions::first() const {
    if (first_reads == 0) return reads();
    const uint64_t f = first_reads > 0 ? static_cast<uint64_t>(first_reads) : std::max(reads() / kFirstDivisor, kMinFirstReads);
    return std::min(f, reads());
}

int64_t DamageEstimate::reuse_index(uint64_t pos) const {
    if (reuse.empty() || pos >= set_units) return -1;
    const uint64_t i = (pos + set_units - reuse_from) % set_units;
    return i < reuse.size() && !reuse_skip[i] ? static_cast<int64_t>(i) : -1;
}

uint64_t DamageEstimate::reused_units() const {
    return static_cast<uint64_t>(std::count(reuse_skip.begin(), reuse_skip.end(), false));
}

bool DamageAutoOptions::converged(const DamageParams& aligned_at, const DamageParams& estimate) const {
    if (!positional()) return std::fabs(estimate.end - aligned_at.end) < tol;
    // The whole curve within tol (dist 0 is the end rate; the rates of large dist approach the
    // floors, which kMaxDist covers for any grid decay to well below 1e-4), and the floor within
    // tol / 10 (DESIGN §5.7).
    if (!(std::fabs(estimate.floor - aligned_at.floor) < tol * kFloorTolFactor)) return false;
    for (int d = 0; d < DamageCounts::kMaxDist; ++d)
        if (!(std::fabs(estimate.rate(d) - aligned_at.rate(d)) < tol)) return false;
    return true;
}

bool damage_informative(const AlnResult& a, const DamageAutoOptions& o) {
    if (!a.mapped || a.xt != 'U' || a.x0 != 1 || static_cast<int>(a.mapq) < o.min_mapq) return false;
    if (o.rule == DamageAutoOptions::Rule::A && a.rule_b_only) return false;
    return a.n_damageable > 0 || a.n_damage > 0;
}

DamageEnds damage_ends_of(const Read& read) {
    if (read.kind == ReadKind::Mate1 || (read.kind == ReadKind::Single && read.lone_mate == 1)) return DamageEnds::Mate1;
    if (read.kind == ReadKind::Mate2 || (read.kind == ReadKind::Single && read.lone_mate == 2)) return DamageEnds::Mate2;
    return DamageEnds::Both;
}

namespace {

/// Walks an MD string (SAM: [0-9]+(([A-Z]|\^[A-Z]+)[0-9]+)*) along the CIGAR.
class MdCursor {
public:
    explicit MdCursor(const std::string& md) : md_(md) {}

    /// The reference base of the next aligned base, whose read base (forward strand) is `read`.
    uint8_t aligned(uint8_t read) {
        if (run_ < 0) number();
        if (run_ > 0) {
            --run_;
            return read;
        }
        if (p_ >= md_.size() || !is_base(md_[p_])) bad("a mismatched base");
        run_ = -1;
        return dna::nt4(md_[p_++]);
    }
    void deletion(uint32_t n) {
        if (run_ < 0) number();
        if (run_ != 0 || p_ >= md_.size() || md_[p_] != '^') bad("a deletion");
        ++p_;
        for (uint32_t k = 0; k < n; ++k, ++p_)
            if (p_ >= md_.size() || !is_base(md_[p_])) bad("a deleted base");
        run_ = -1;
    }
    void finish() {
        if (run_ < 0) number();
        if (run_ != 0 || p_ != md_.size()) bad("its end");
    }

private:
    static bool is_base(char c) { return c >= 'A' && c <= 'Z'; }
    void number() {
        if (p_ >= md_.size() || md_[p_] < '0' || md_[p_] > '9') bad("a number");
        long v = 0;
        while (p_ < md_.size() && md_[p_] >= '0' && md_[p_] <= '9') v = v * 10 + (md_[p_++] - '0');
        run_ = v;
    }
    [[noreturn]] void bad(const char* what) const {
        throw std::logic_error("add_damage_sites: MD '" + md_ + "' does not match the CIGAR at " + what);
    }

    const std::string& md_;
    size_t p_ = 0;
    long run_ = -1;  ///< matches left before the next MD event; -1: a number comes next
};

}  // namespace

void add_damage_sites(const AlnResult& a, const Read& read, const DamageProfile& prof, DamageCounts& c) {
    if (!a.mapped) return;
    const int len = static_cast<int>(read.seq.size());
    if (c.bin_sites.empty()) {
        c.bin_sites.assign(DamageCounts::kBins, 0);
        c.bin_events.assign(DamageCounts::kBins, 0);
    }
    // Read base at forward-strand query position q (the CIGAR's order).
    const auto fwd_base = [&](int q) -> uint8_t {
        if (!a.reverse) return dna::nt4(read.seq[static_cast<size_t>(q)]);
        const uint8_t b = dna::nt4(read.seq[static_cast<size_t>(len - 1 - q)]);
        return b > 3 ? dna::kN4 : static_cast<uint8_t>(3 - b);
    };
    MdCursor md(a.md);
    const auto site = [&](int q, uint8_t ref, uint8_t rd) {
        if (ref > 3 || rd > 3) return;
        const bool ct = ref == 1 && (rd == 1 || rd == 3);  // forward strand: ref C read as C/T
        const bool ga = ref == 2 && (rd == 2 || rd == 0);  //                 ref G read as G/A
        if (!ct && !ga) return;
        // Read orientation: a reverse-strand alignment's forward position q is read position
        // L-1-q, its bases complemented (a forward C->T site is a G->A site of the read).
        const int i = a.reverse ? len - 1 - q : q;
        const uint8_t b = a.reverse ? static_cast<uint8_t>(3 - rd) : rd;
        const int dist = prof.dist(i, b);
        const size_t bin = dist == DamageProfile::kFlat ? DamageCounts::kFlatBin
                                                         : static_cast<size_t>(std::min(dist, DamageCounts::kMaxDist - 1));
        ++c.bin_sites[bin];
        c.bin_events[bin] += rd != ref;
    };
    int q = 0;
    const auto match = [&](uint32_t n) {
        if (q + static_cast<int64_t>(n) > len) throw std::logic_error("add_damage_sites: CIGAR longer than the read");
        for (uint32_t k = 0; k < n; ++k, ++q) {
            const uint8_t rd = fwd_base(q);
            site(q, md.aligned(rd), rd);
        }
    };
    if (a.cigar.empty()) {
        match(static_cast<uint32_t>(len));
    } else {
        for (const uint32_t op : a.cigar) {
            const uint32_t n = bam_cigar_oplen(op);
            switch (bam_cigar_op(op)) {
                case BAM_CMATCH: match(n); break;
                case BAM_CINS:
                case BAM_CSOFT_CLIP: q += static_cast<int>(n); break;
                case BAM_CDEL: md.deletion(n); break;
                default: throw std::logic_error("add_damage_sites: CIGAR operation other than M/I/D/S");
            }
        }
    }
    if (q != len) throw std::logic_error("add_damage_sites: the CIGAR's query length is not the read length");
    md.finish();
}

bool DamageCounts::add(const AlnResult& a, const DamageAutoOptions& o) {
    if (!damage_informative(a, o)) return false;
    ++reads;
    events += static_cast<uint64_t>(std::max(a.n_damage, 0));
    sites += static_cast<uint64_t>(std::max(a.n_damageable, 0));
    return true;
}

bool DamageCounts::add(const AlnResult& a, const Read& read, const DamageAutoOptions& o) {
    if (!add(a, o)) return false;
    if (o.positional())
        add_damage_sites(a, read,
                         DamageModel::curves(damage_ends_of(read), static_cast<int>(read.seq.size()), o.ss_library), *this);
    return true;
}

void DamageCounts::add(const UnitResult& r, const ReadUnit& u, const DamageAutoOptions& o) {
    add(r.r1, u.r1, o);
    if (u.paired) add(r.r2, u.r2, o);
}

void DamageCounts::add(const UnitResult& r, bool paired, const DamageAutoOptions& o) {
    add(r.r1, o);
    if (paired) add(r.r2, o);
}

double DamageCounts::rate() const {
    if (sites == 0) return -1.0;
    return round_rate(static_cast<double>(events) / static_cast<double>(sites));
}

uint64_t DamageCounts::interior_sites() const {
    uint64_t n = 0;
    for (size_t b = kInteriorDist; b < bin_sites.size(); ++b) n += bin_sites[b];
    return n;
}

uint64_t DamageCounts::interior_events() const {
    uint64_t n = 0;
    for (size_t b = kInteriorDist; b < bin_events.size(); ++b) n += bin_events[b];
    return n;
}

bool fit_damage_curve(const std::vector<uint64_t>& bin_sites, const std::vector<uint64_t>& bin_events,
                      DamageParams& out) {
    if (bin_sites.size() != DamageCounts::kBins || bin_events.size() != DamageCounts::kBins)
        throw std::logic_error("fit_damage_curve: wrong number of bins");
    uint64_t n_all = 0, e_all = 0, n_in = 0, e_in = 0;
    for (size_t b = 0; b < DamageCounts::kBins; ++b) {
        if (bin_events[b] > bin_sites[b]) throw std::logic_error("fit_damage_curve: more events than sites");
        n_all += bin_sites[b];
        e_all += bin_events[b];
        if (b >= static_cast<size_t>(DamageCounts::kInteriorDist)) {
            n_in += bin_sites[b];
            e_in += bin_events[b];
        }
    }
    if (n_all == 0) return false;
    constexpr double kMax = DamageAutoOptions::kMaxRate;
    CurveLikelihood ll(bin_sites, bin_events);
    // Coordinate ascent (file comment of damage_auto.hpp) in (floor, amp = end - floor): for a
    // fixed decay the log-likelihood is concave in both, and in these coordinates a floor that
    // starts too high can come down without first lowering the end.
    double floor = n_in >= kMinInteriorSites ? static_cast<double>(e_in) / static_cast<double>(n_in)
                                             : static_cast<double>(e_all) / static_cast<double>(n_all);
    floor = std::clamp(floor, 0.0, kMax);
    double best_decay = 0.0, best_amp = 0.0;
    for (int round = 0; round < kMaxFitRounds; ++round) {
        double best = -std::numeric_limits<double>::infinity();
        for (int k = 1; k <= kDecaySteps; ++k) {
            const double decay = static_cast<double>(k * kDecayStepUnits) / DamageAutoOptions::kScale;
            ll.set_decay(decay);
            const double amp = golden_max(0.0, kMax - floor, [&](double x) { return ll(floor, x); });
            const double v = ll(floor, amp);
            if (k == 1 || v > best) {  // ties: the smallest decay
                best = v;
                best_decay = decay;
                best_amp = amp;
            }
        }
        ll.set_decay(best_decay);
        const double f = golden_max(0.0, kMax - best_amp, [&](double x) { return ll(x, best_amp); });
        const bool done = std::fabs(f - floor) < kFitTol;
        floor = f;
        if (done) break;
    }
    out.decay = best_decay;
    out.floor = round_rate(floor);
    out.end = round_rate(floor + best_amp);
    return true;
}

std::string damage_params_string(const DamageParams& p) {
    if (!p.positional()) return strprintf("--damage %.4f", p.end);
    return strprintf("--damage %.4f --damage-decay %.4f --damage-floor %.4f", p.end, p.decay, p.floor);
}

std::string DamageEstimate::summary() const {
    const auto ull = [](uint64_t v) { return static_cast<unsigned long long>(v); };
    const bool pos = model == DamageAutoOptions::Model::Positional;
    const char* name = pos ? "--damage auto" : "--damage auto-const";
    uint64_t reads = 0;
    for (const DamageIteration& it : iterations) reads += it.counts.reads;
    // The iteration count includes the coarse first iteration, if any (and says so).
    const char* first = !iterations.empty() && iterations.front().coarse ? ", the first coarse," : "";
    std::string s;
    if (fallback) {
        s = strprintf("%s: fallback %s %s (too few informative reads: %llu in %llu read units)", name,
                      pos ? "model" : "rate", pos ? damage_params_string(params).c_str() : strprintf("%.4f", params.end).c_str(),
                      ull(partial.reads), ull(set_units));
    } else if (!pos) {
        const DamageIteration& last = iterations.back();
        s = strprintf("%s: rate %.4f (%s after %zu iterations%s over %llu read units, %llu informative reads; "
                      "last %llu events / %llu sites)",
                      name, params.end, converged ? "converged" : "not converged", iterations.size(), first, ull(set_units),
                      ull(reads), ull(last.counts.events), ull(last.counts.sites));
    } else {
        const DamageIteration& last = iterations.back();
        s = strprintf("%s: %s (%s after %zu iterations%s over %llu read units, %llu informative reads; last %llu events / "
                      "%llu sites, interior %llu / %llu)",
                      name, damage_params_string(params).c_str(), converged ? "converged" : "not converged",
                      iterations.size(), first, ull(set_units), ull(reads), ull(last.counts.events), ull(last.counts.sites),
                      ull(last.counts.interior_events()), ull(last.counts.interior_sites()));
    }
    // The default run's estimate keeps the "--damage auto: " prefix (parsers of the log and of @PG DS)
    // and says at the end that it was not requested.
    if (by_default) s += std::string("; ") + DamageAutoOptions::kDefaultNote;
    return s;
}

DamageEstimate estimate_damage(Aligner& aligner, const DamageAutoOptions& o, const BatchSource& next,
                               std::vector<std::vector<ReadUnit>>& buffered) {
    if (!(o.tol >= DamageAutoOptions::kResolution && o.tol < 1.0))
        fail("--damage-tol must be in [%g, 1)", DamageAutoOptions::kResolution);
    if (o.max_units == 0 || o.chunk_units == 0 || o.max_iterations <= 0)
        fail("--damage-est-max and --damage-est-min must be positive");
    const DamageParams initial = o.initial();
    if (!(initial.end >= 0.0 && initial.end < 1.0) || !(initial.decay >= 0.0 && initial.decay <= 1.0) ||
        !(initial.floor >= 0.0 && initial.floor < 1.0) || initial.positional() != o.positional())
        throw std::logic_error("estimate_damage: provisional parameters out of range");

    DamageEstimate est;
    est.model = o.model;
    est.by_default = o.by_default;
    QuietInfo quiet;
    DamageParams params = initial;
    aligner.restart_with_damage(params.end, params.decay, params.floor);
    DamageCounts acc;
    uint64_t acc_units = 0;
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
    // The results of the current iteration's units (from set position it_from on), kept while the
    // iteration may be reused: not coarse, no paired unit (file comment).
    std::vector<UnitResult> it_results;
    std::vector<bool> it_skip;  // it_results[i] is not kept: a pair
    uint64_t it_from = 0;
    bool it_reusable = false;
    bool no_coarse = false;  // the first iteration became a full one (small input, below)

    // Sub-chunks in flight in the aligner's pipeline (Aligner::submit): the one the loop needs next
    // and, speculatively, up to aligner.speculative_batches() that follow it in the same iteration,
    // so that the aligner's threads go on while the slowest read of a sub-chunk finishes. Only the
    // timing depends on them: a sub-chunk is aligned at the parameters of its iteration, after the
    // ones before it (the pairs' insert-size models), whether speculatively or not; when an iteration
    // ends, the sub-chunks it did not need are cancelled (Aligner::cancel_pending, which undoes their
    // insert-size models) and their units put back before the aligner is restarted.
    struct Flight {
        uint64_t pos = 0;  // set position of its first unit
        size_t n = 0;
        // Aligned as two batches, its unpaired units then its pairs (without statistics), when the
        // iteration may be reused (below); paired[k]: its unit k is a pair.
        bool split = false;
        std::vector<bool> paired;
    };
    std::deque<Flight> flight;
    // ReadUnits are move-only: a sub-chunk is moved out of the batches and back.
    const auto submit_sub = [&](uint64_t from, size_t n) {
        Flight f;
        f.pos = from;
        f.n = n;
        std::vector<ReadUnit> chunk;
        chunk.reserve(n);
        for_units(from, n, [&](ReadUnit& u) { chunk.push_back(std::move(u)); });
        const bool has_pairs = std::any_of(chunk.begin(), chunk.end(), [](const ReadUnit& u) { return u.paired; });
        f.split = it_reusable && has_pairs;
        if (f.split) {
            // The iteration may be reused, but its pairs depend on their batch and are aligned again
            // for the output: they are aligned on their own here, without the aligner's statistics
            // (file comment). Their results are those of the whole sub-chunk (the unpaired units,
            // submitted first, add their molecule lengths to the pool before the pairs' model is
            // built, DESIGN §7.1; unpaired units do not depend on their batch).
            std::vector<ReadUnit> singles, pairs;
            for (ReadUnit& u : chunk) {
                f.paired.push_back(u.paired);
                (u.paired ? pairs : singles).push_back(std::move(u));
            }
            if (!singles.empty()) aligner.submit(singles);
            aligner.count_statistics(false);
            aligner.submit(pairs);
            aligner.count_statistics(true);
        } else {
            aligner.submit(chunk);
        }
        flight.push_back(std::move(f));
    };
    // The oldest sub-chunk in flight: its units back in the batches, its results in `out`.
    std::vector<ReadUnit> chunk, singles, pairs;
    std::vector<UnitResult> single_results, pair_results;
    const auto collect_sub = [&](std::vector<UnitResult>& out) {
        const Flight f = std::move(flight.front());
        flight.pop_front();
        if (f.split) {
            single_results.clear();
            if (std::count(f.paired.begin(), f.paired.end(), false) > 0) aligner.collect(singles, single_results);
            else singles.clear();
            aligner.collect(pairs, pair_results);
            if (singles.size() + pairs.size() != f.n || single_results.size() != singles.size() ||
                pair_results.size() != pairs.size())
                throw std::logic_error("estimate_damage: aligner returned too few results");
            // Back to the sub-chunk's order.
            chunk.resize(f.n);
            out.resize(f.n);
            size_t a = 0, b = 0;
            for (size_t k = 0; k < f.n; ++k) {
                if (f.paired[k]) {
                    chunk[k] = std::move(pairs[b]);
                    out[k] = std::move(pair_results[b++]);
                } else {
                    chunk[k] = std::move(singles[a]);
                    out[k] = std::move(single_results[a++]);
                }
            }
        } else {
            aligner.collect(chunk, out);
        }
        if (chunk.size() != f.n || out.size() != f.n) throw std::logic_error("estimate_damage: aligner returned too few results");
        size_t i = 0;
        for_units(f.pos, f.n, [&](ReadUnit& u) { u = std::move(chunk[i++]); });
    };
    std::vector<UnitResult> dropped;
    const auto cancel_flight = [&] {
        if (flight.empty()) return;
        aligner.cancel_pending();
        while (!flight.empty()) collect_sub(dropped);
        dropped.clear();
    };
    // Informative reads per unit so far, to keep the speculation within the iteration's likely end.
    uint64_t seen_reads = 0, seen_units = 0;

    for (;;) {
        uint64_t n64;
        if (first_pass) {
            pull_until(std::min(pos + static_cast<uint64_t>(o.chunk_units), o.max_units));
            const uint64_t avail = std::min(pulled, o.max_units);
            if (avail <= pos) {  // the set is complete: wrap around (or stop)
                first_pass = false;
                if (est.set_units == 0 || acc_units >= est.set_units) {  // empty, or a whole pass too few
                    est.too_few = true;
                    break;
                }
                pos = 0;
                continue;
            }
            n64 = std::min<uint64_t>(o.chunk_units, avail - pos);
        } else {
            // Later passes stop at the end of the set, and where the units aligned at this setting
            // would cover the set twice (no unit counts twice in one iteration).
            n64 = std::min<uint64_t>({static_cast<uint64_t>(o.chunk_units), est.set_units - pos, est.set_units - acc_units});
        }
        const size_t n = static_cast<size_t>(n64);
        bool coarse = est.iterations.empty() && o.coarse_first() && !no_coarse;
        if (acc_units == 0) {  // a new iteration
            it_from = pos;
            it_reusable = o.reuse && !coarse;
            it_results.clear();
            it_skip.clear();
        }
        if (flight.empty()) submit_sub(pos, n);
        else if (flight.front().pos != pos || flight.front().n != n)
            throw std::logic_error("estimate_damage: a speculative sub-chunk is out of step");
        // The sub-chunks that follow in this iteration, as the loop would take them if the iteration
        // goes on: within the units pulled already in the first pass (pull_until would pull nothing
        // for them: the same sizes), wrapping around in later passes; not beyond where the units in
        // flight should complete the iteration, with a margin.
        const uint64_t it_need = coarse ? o.first() : o.reads();
        while (flight.size() <= aligner.speculative_batches()) {
            uint64_t p = flight.back().pos + flight.back().n;
            uint64_t a = acc_units;  // this iteration's units once those in flight are aligned
            for (const Flight& f : flight) a += f.n;
            if (seen_units > 0 &&
                static_cast<double>(acc.reads) + static_cast<double>(seen_reads) / static_cast<double>(seen_units) *
                                                      static_cast<double>(a - acc_units) >=
                    1.25 * static_cast<double>(it_need))
                break;
            uint64_t m;
            if (first_pass) {
                if (pulled < std::min(p + static_cast<uint64_t>(o.chunk_units), o.max_units) || p >= std::min(pulled, o.max_units))
                    break;
                m = std::min<uint64_t>(o.chunk_units, std::min(pulled, o.max_units) - p);
            } else {
                if (p == est.set_units) p = 0;
                m = std::min<uint64_t>({static_cast<uint64_t>(o.chunk_units), est.set_units - p, est.set_units - a});
                if (m == 0) break;
            }
            submit_sub(p, static_cast<size_t>(m));
        }
        collect_sub(results);
        size_t i = 0;
        const uint64_t reads_before = acc.reads;
        for_units(pos, n, [&](ReadUnit& u) { acc.add(results[i++], u, o); });
        seen_reads += acc.reads - reads_before;
        seen_units += n;
        if (it_reusable) {
            i = 0;
            for_units(pos, n, [&](ReadUnit& u) {
                it_skip.push_back(u.paired);
                it_results.push_back(u.paired ? UnitResult{} : std::move(results[i]));
                ++i;
            });
        }
        pos += n;
        if (first_pass) est.set_units = pos;
        est.units_aligned += n;
        acc_units += n;

        // The positional fit needs binned sites (sites at a reference N count in `sites` only).
        const bool have_sites =
            o.positional() ? std::any_of(acc.bin_sites.begin(), acc.bin_sites.end(), [](uint64_t v) { return v > 0; })
                           : acc.sites > 0;
        if (coarse && acc.reads >= o.first() && have_sites) {
            // A small input: when the whole estimation set, at the coarse iteration's rate of
            // informative reads, holds fewer than a full iteration needs, no full iteration could
            // follow, and the coarse one would only add a pass before the fallback. The first
            // iteration then goes on as a full one, aligned at the provisional parameters (as without
            // the coarse iteration; not reused). The set is pulled only as far as that full
            // iteration would need (at most max_units). Deterministic: acc counts whole sub-chunks
            // at fixed set positions, and whether the input holds `need` units does not depend on
            // its batches.
            const uint64_t need = (o.reads() * acc_units + acc.reads - 1) / acc.reads;
            if (first_pass) pull_until(std::min(need, o.max_units));
            const uint64_t set = first_pass ? std::min(pulled, o.max_units) : est.set_units;
            if (set < need) {
                no_coarse = true;
                coarse = false;
                log_debug("--damage auto: %llu informative reads in %llu units, %llu units in the estimation set "
                          "(%llu needed for %llu): no coarse first iteration",
                          static_cast<unsigned long long>(acc.reads), static_cast<unsigned long long>(acc_units),
                          static_cast<unsigned long long>(set), static_cast<unsigned long long>(need),
                          static_cast<unsigned long long>(o.reads()));
            }
        }
        if (acc.reads >= (coarse ? o.first() : o.reads()) && have_sites) {
            DamageIteration it;
            it.aligned_at = params;
            it.coarse = coarse;
            if (o.positional()) {
                if (!fit_damage_curve(acc.bin_sites, acc.bin_events, it.estimate))
                    throw std::logic_error("estimate_damage: no binned sites");
            } else {
                it.estimate = DamageParams{acc.rate(), 0.0, 0.0};
            }
            it.counts = acc;
            it.units = acc_units;
            est.iterations.push_back(it);
            log_debug("--damage auto: iteration %zu%s: aligned at %s, %llu informative reads in %llu units: "
                      "%llu events / %llu sites (interior %llu / %llu) -> %s",
                      est.iterations.size(), coarse ? " (coarse)" : "", damage_params_string(params).c_str(),
                      static_cast<unsigned long long>(acc.reads), static_cast<unsigned long long>(acc_units),
                      static_cast<unsigned long long>(acc.events), static_cast<unsigned long long>(acc.sites),
                      static_cast<unsigned long long>(acc.interior_events()),
                      static_cast<unsigned long long>(acc.interior_sites()), damage_params_string(it.estimate).c_str());
            if (o.positional() && log_level() >= LogLevel::Debug) {
                std::string bins;
                for (int d = 0; d < DamageCounts::kInteriorDist; ++d)
                    bins += strprintf(" %d:%llu/%llu", d, static_cast<unsigned long long>(acc.bin_events[static_cast<size_t>(d)]),
                                      static_cast<unsigned long long>(acc.bin_sites[static_cast<size_t>(d)]));
                log_debug("--damage auto: iteration %zu: events/sites by distance from the molecule end:%s", est.iterations.size(),
                          bins.c_str());
            }
            acc = DamageCounts{};
            acc_units = 0;
            // A coarse iteration only gives the next one a starting point.
            const bool converged = !coarse && o.converged(params, it.estimate);
            if (converged) {
                est.converged = true;
                if (it_reusable && std::count(it_skip.begin(), it_skip.end(), false) > 0) {
                    est.reuse = std::move(it_results);
                    est.reuse_skip = std::move(it_skip);
                    est.reuse_from = it_from;
                }
                break;
            }
            params = it.estimate;
            if (static_cast<int>(est.iterations.size()) >= o.max_iterations) break;
            cancel_flight();
            aligner.restart_with_damage(params.end, params.decay, params.floor);
        } else if (!first_pass && acc_units >= est.set_units) {
            est.too_few = true;
            break;  // a whole pass over the set at this setting has too few informative reads
        }
        if (!first_pass && pos == est.set_units) pos = 0;  // end of a later pass: wrap around
    }
    cancel_flight();
    est.input_ended = input_done && pulled < o.max_units;
    est.partial = acc;
    // No full iteration completed (the coarse one is only a starting point): the provisional
    // parameters, as before the coarse iteration existed.
    const bool full = std::any_of(est.iterations.begin(), est.iterations.end(), [](const DamageIteration& it) { return !it.coarse; });
    if (!full) {
        est.fallback = true;
        est.too_few = false;
        est.params = initial;
    } else {
        // Converged: the parameters the last iteration was aligned with (its results are those of
        // a run with them; the estimate is within the tolerance of them). Else the last estimate.
        est.params = est.converged ? est.iterations.back().aligned_at : est.iterations.back().estimate;
    }
    return est;
}

}  // namespace brewery

#include "align/engine.hpp"

#include "align/damage_auto.hpp"
#include "align/banded.hpp"
#include "align/refine.hpp"
#include "align/ry_search.hpp"
#include "align/scheme_search.hpp"
#include "align/scoring.hpp"
#include "align/verify.hpp"
#include "index/reference.hpp"
#include "index/ry_index.hpp"
#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <exception>
#include <mutex>
#include <thread>
#include <unordered_map>
#include <utility>

#include <sys/stat.h>

namespace brewery {

namespace {

constexpr int kBwaMinReadLen = 35;   // BWA_MIN_RDLEN (bwtaln.h): -q never trims below this
constexpr int kMaxSearchDiff = 254;  // RySearcher's limit on the difference budget
constexpr int64_t kXtRepeatN = 10;   // samse: XT:A:N when more than 10 reference N bases are covered
constexpr size_t kUnitsPerChunk = 64;
constexpr size_t kMaxIdleBuckets = 1024;  ///< hash buckets a worker keeps between reads
constexpr size_t kLocateBatch = 64;  ///< rows located together (RyIndex::sa_batch) before verification

/// splitmix64: a small, fast generator whose whole state is one word, so that every read
/// can own a stream seeded from its name.
class Rng {
public:
    explicit Rng(uint64_t seed = 0) : s_(seed) {}
    uint64_t next() {
        uint64_t z = (s_ += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }  // [0, 1)
    size_t below(size_t n) { return static_cast<size_t>(uniform() * static_cast<double>(n)); }

private:
    uint64_t s_;
};

/// FNV-1a of the read name, mixed with the mate number so that the two mates of a pair
/// (same name) draw different streams.
uint64_t read_seed(const Read& read) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (const char c : read.name) h = (h ^ static_cast<unsigned char>(c)) * 0x100000001b3ULL;
    return h ^ (static_cast<uint64_t>(read.kind) << 56);
}

int clamp_count(double w) {
    const double r = std::round(w);
    return r >= static_cast<double>(INT_MAX) ? INT_MAX : static_cast<int>(r);
}

bool is_regular_file(const std::string& path) {
    struct stat st {};
    return stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode);
}

/// Appends the soft clip of bwa's -q trimming on the read's 3' side, merged with an
/// existing S there (bwa_correct_trimmed, spec §4.7).
void add_trim_clip(std::vector<uint32_t>& cigar, int len, int full_len, bool reverse) {
    if (len == full_len) return;
    if (cigar.empty()) cigar.push_back(bam_cigar_gen(static_cast<uint32_t>(len), BAM_CMATCH));
    const auto clip = static_cast<uint32_t>(full_len - len);
    if (!reverse) {
        if (bam_cigar_op(cigar.back()) == BAM_CSOFT_CLIP)
            cigar.back() += clip << BAM_CIGAR_SHIFT;
        else
            cigar.push_back(bam_cigar_gen(clip, BAM_CSOFT_CLIP));
    } else {
        if (bam_cigar_op(cigar.front()) == BAM_CSOFT_CLIP)
            cigar.front() += clip << BAM_CIGAR_SHIFT;
        else
            cigar.insert(cigar.begin(), bam_cigar_gen(clip, BAM_CSOFT_CLIP));
    }
}

/// One XA entry as samse prints it (bwase.c:470-484): an ungapped alternative gets
/// "<full length>M" (bwa prints the length after trimming correction), a gapped one its
/// refined CIGAR; "NM" is the search's mismatches + gap bases.
void append_xa(std::string& xa, const RefSeq& ref, bool reverse, int64_t pos, const std::vector<uint32_t>& cigar,
               int nm, int full_len) {
    xa += ref.name;
    xa += reverse ? ",-" : ",+";
    xa += std::to_string(pos + 1);
    xa += ',';
    if (cigar.empty()) {
        xa += std::to_string(full_len);
        xa += 'M';
    } else {
        for (const uint32_t c : cigar) {
            xa += std::to_string(bam_cigar_oplen(c));
            xa += bam_cigar_opchr(c);
        }
    }
    xa += ',';
    xa += std::to_string(nm);
    xa += ';';
}

int xa_nm(const DnaAln& a) { return a.diffs.mismatches() + a.diffs.gap_bases(); }

void append_xa(std::string& xa, const RefSeq& ref, const DnaAln& a, int full_len) {
    append_xa(xa, ref, a.reverse, a.pos, a.cigar, xa_nm(a), full_len);
}

/// Alignment fields of a mapped AlnResult from a verified alignment (everything except
/// MAPQ, XT, X0, X1 and XA).
void set_alignment(const DnaAln& a, int len, int full_len, AlnResult& out) {
    out.mapped = true;
    out.tid = a.tid;
    out.pos = a.pos;
    out.reverse = a.reverse;
    out.cigar = a.cigar;
    add_trim_clip(out.cigar, len, full_len, a.reverse);
    out.nm = a.nm;
    out.md = a.md;
    out.xm = a.diffs.mismatches();
    out.xo = a.diffs.n_gapo;
    out.xg = a.diffs.gap_bases();
    out.n_damage = a.diffs.n_damage;
    out.n_damageable = a.diffs.n_damageable;
    out.xn = static_cast<int>(std::min<int64_t>(a.n_ambiguous, INT_MAX));
}

/// bwa's XT: N when more than 10 reference N bases are covered, else the hit type.
char xt_of(int64_t n_ambiguous, char type) { return n_ambiguous > kXtRepeatN ? 'N' : type; }

void encode_read(const Read& read, int len, std::vector<uint8_t>& fwd, std::vector<uint8_t>& rc) {
    fwd.resize(static_cast<size_t>(len));
    rc.resize(static_cast<size_t>(len));
    for (int i = 0; i < len; ++i) fwd[static_cast<size_t>(i)] = dna::nt4(read.seq[static_cast<size_t>(i)]);
    for (int i = 0; i < len; ++i) {
        const uint8_t c = fwd[static_cast<size_t>(len - 1 - i)];
        rc[static_cast<size_t>(i)] = c > 3 ? dna::kN4 : static_cast<uint8_t>(3 - c);
    }
}

}  // namespace

EngineStats& EngineStats::operator+=(const EngineStats& o) {
    pairs += o.pairs;
    proper += o.proper;
    moved += o.moved;
    sw_singletons += o.sw_singletons;
    sw_singletons_mated += o.sw_singletons_mated;
    sw_discordant += o.sw_discordant;
    sw_discordant_fixed += o.sw_discordant_fixed;
    isize_batches += o.isize_batches;
    isize_failed += o.isize_failed;
    reads += o.reads;
    mapped += o.mapped;
    beyond_bwa_budget += o.beyond_bwa_budget;
    dmg_mapq_capped += o.dmg_mapq_capped;
    trimmed += o.trimmed;
    too_many_n += o.too_many_n;
    ry_below_d += o.ry_below_d;
    scheme += o.scheme;
    search_ns += o.search_ns;
    verify_ns += o.verify_ns;
    aborted += o.aborted;
    sampled += o.sampled;
    early_stops += o.early_stops;
    capped += o.capped;
    capped_mapped += o.capped_mapped;
    window_queries += o.window_queries;
    verified += o.verified;
    popped += o.popped;
    located += o.located;
    row_pops += o.row_pops;
    row_dead += o.row_dead;
    rows_filtered += o.rows_filtered;
    return *this;
}

int bwa_trimmed_length(const std::vector<uint8_t>& qual, int len, int trim_qual) {
    if (trim_qual < 1 || qual.empty()) return len;
    int s = 0, best = 0, best_len = len;
    for (int l = len - 1; l >= kBwaMinReadLen; --l) {
        s += trim_qual - std::min<int>(qual[static_cast<size_t>(l)], 93);
        if (s < 0) break;
        if (s > best) {
            best = s;
            best_len = l;
        }
    }
    return best_len;
}

// ---------------------------------------------------------------------------------------
// Per-thread state
// ---------------------------------------------------------------------------------------

/// The Verifier::verify call that produced an alignment; repeating it gives the same alignment.
struct VerifySource {
    uint64_t sa = 0;  ///< SA value of the candidate
    int n_ins = 0, n_del = 0;
    bool gapped = false;
};

/// A verified locus (forward position, strand) of the current read.
struct Locus {
    DnaAln aln;           ///< representative: the best of its verified alignments
    VerifySource src;     ///< how `aln` was verified
    double weight = 1.0;  ///< loci it stands for: > 1 only when its RY hit was sampled
    /// The widest gapped window verified at the locus (all of them start at the locus, so it holds
    /// every alignment of the others), for report()'s window query; has_wide false: none.
    VerifySource wide;
    bool has_wide = false;
    /// report()'s window query on `wide` (Engine::Impl::window_query): -1 not run, INT_MAX no
    /// accepted alignment in the window, else the lowest score of one.
    int wq_score = -1;
    /// Pareto frontier of (score, window differences) over every verified alignment of the
    /// locus: the locus is in the reporting window if any of them is (ORACLE.md §2.7).
    std::vector<std::pair<int, int>> frontier;

    void add_to_frontier(int score, int n_diff) {
        for (const auto& [s, d] : frontier)
            if (s <= score && d <= n_diff) return;
        frontier.erase(std::remove_if(frontier.begin(), frontier.end(),
                                      [&](const std::pair<int, int>& p) { return score <= p.first && n_diff <= p.second; }),
                       frontier.end());
        frontier.emplace_back(score, n_diff);
    }
    bool in_window(int max_score, int max_n_diff) const {
        for (const auto& [s, d] : frontier)
            if (s <= max_score && d <= max_n_diff) return true;
        return false;
    }
};

/// A window locus of a mate beyond what pairing needs (MateHit): its printed position and
/// CIGAR for XA, and how to re-verify it if pairing moves the mate there.
struct HitInfo {
    int64_t pos = 0;               ///< contig position as printed (after refinement)
    std::vector<uint32_t> cigar;   ///< as printed; empty = ungapped
    int xa_nm = 0;
    int64_t ref_shift = 0;         ///< n_del - n_ins of the verified alignment (bwa's ref_shift)
    VerifySource src;
};

/// What sampe needs of one mate after the single-end pass.
struct MateState {
    PairEnd end;                ///< sampe's per-end state, starting from the single-end result
    /// The window loci (best score first, then by position), as bwa's .sai occurrences; empty
    /// when unmapped or when there are more than --max-pair-occ occurrences.
    std::vector<MateHit> hits;
    std::vector<HitInfo> info;  ///< parallel to hits
    int64_t n_occ = 0;          ///< occurrences in the window (c1 + c2)
    int max_diff = 0;
    int ry_max_diff = 0;        ///< the RY budget k_RY its hits were verified with
    DamageRule damage;          ///< ... and the read's rule (b) test
    int64_t ref_shift = 0;      ///< the single-end primary's
};

struct Engine::Impl {
    struct Worker {
        Worker(const RyIndex& index, const SearchParams& p, const DnaText* text, bool with_scheme)
            : searcher(index, p, text), scheme(with_scheme ? std::make_unique<SchemeSearcher<RyIndex>>(index, p) : nullptr) {}

        RySearcher<RyIndex> searcher;
        std::unique_ptr<SchemeSearcher<RyIndex>> scheme;  ///< the seed search (--search), if it can apply
        std::vector<uint8_t> read, s;  ///< 2-bit read (original orientation) and S = revcomp(read)
        PackedRead packed;             ///< `read` packed for the verifier
        GappedRejects rejects;         ///< gapped windows of the current read with no accepted alignment
        DnaAln cand;
        // Loci of the current read; the first n_loci entries of `loci` are live (the rest keep
        // their buffers for the next read).
        std::vector<Locus> loci;
        size_t n_loci = 0;
        std::unordered_map<uint64_t, uint32_t> locus_of;
        double best_weight = 0.0;  ///< summed weight of the loci at score ctl.best_score
        bool pairing = false;      ///< the read is a mate whose hits sampe may need (no early stop)
        bool stopped_early = false;
        size_t next_settle_check = 0;  ///< n_loci at which outcome_settled() next counts the window
        uint64_t n_verified = 0;   ///< candidate rows verified for the current read
        bool sampled = false;
        VerifyWork work0;          ///< thread_verify_work() when the current read started
        bool capped = false;       ///< the current read ran out of --max-work
        Rng rng;
        std::vector<uint32_t> best, window, xa;
        std::vector<double> n_by_delta;  ///< report(): window loci by score difference (positional MAPQ cap)
        std::vector<uint8_t> mate_fwd, mate_rc, ref_window;  ///< pair pass scratch
        DnaAln realn;
        std::vector<uint64_t> rows;  ///< the candidate rows of a row-mode hit
        uint64_t batch_rows[kLocateBatch], batch_pos[kLocateBatch];  ///< one locate batch (on_hit)
        EngineStats stats;
        /// The cancel flag of the job whose chunk the Worker runs: once set, on_hit stops the
        /// search, so that a cancelled slow read does not hold up the pool (its result is dropped).
        const std::atomic<bool>* cancelled = nullptr;
    };

    /// The pair state that batches leave to the next ones: the last insert-size estimate, the model
    /// in use (that batch's, else the last one inferred) and the last one inferred; outside
    /// --bwa-compat, the molecule-length samples of every batch so far (DESIGN §7.1).
    struct PairState {
        InsertSizeEstimate last;
        InsertSizeModel model;
        InsertSizeModel prev;
        MoleculeLengthPool pool;
    };

    /// A batch in the worker pool (submit / align_batch until collected). Its passes: 1 aligns every
    /// read single-end (the mates of paired units keep their window loci in `mates`); 2 infers the
    /// batch's insert-size model, in submission order (Impl::infer_in_order); 3 pairs every paired
    /// unit with that model. Outside --bwa-compat a batch without pairs but with merged reads (or
    /// lengths of reused results, Engine::add_molecule_lengths) has a pass 2 too, which adds them to
    /// the molecule-length samples (DESIGN §7.1). A pass is cut into chunks of kUnitsPerChunk units
    /// (pairs in pass 3).
    /// Guarded by Impl::mutex, except what the chunks write: their own results and mates.
    struct Job {
        const std::vector<ReadUnit>* units = nullptr;  ///< &owned (submit) or the caller's (align_batch)
        std::vector<ReadUnit> owned;
        std::vector<UnitResult> results;
        std::vector<size_t> paired;    ///< the paired units, in order
        std::vector<uint32_t> slot;    ///< each paired unit's index in `paired`
        std::vector<MateState> mates;  ///< the two mates of paired[p] at 2p, 2p + 1
        std::vector<size_t> merged;    ///< the merged units, in order (outside --bwa-compat)
        std::vector<int32_t> extra_lengths;  ///< Engine::add_molecule_lengths before its submission
        bool needs_model() const { return !paired.empty() || !merged.empty() || !extra_lengths.empty(); }
        InsertSizeModel isize;         ///< pass 3's model (set by pass 2)
        PairState before;              ///< the pair state before pass 2 (cancel_pending restores it)
        bool inferred = false;         ///< pass 2 has run
        int pass = 1;                  ///< 1, 2 (waiting for the batches before it), 3, or 0: done
        size_t n_chunks = 0;           ///< of the current pass
        size_t next_chunk = 0;         ///< the next chunk to hand out
        size_t chunks_done = 0;
        bool count_stats = true;       ///< Engine::count_statistics at submission
        std::atomic<bool> cancelled{false};  ///< read by the chunks between units
        EngineStats stats;             ///< of its chunks; added to `totals` when collected
        std::exception_ptr error;      ///< the first exception of its chunks
    };

    Impl(const std::string& prefix, const AlnOptions& o);
    ~Impl();

    Worker& worker(size_t i);
    // The worker pool (DESIGN §8; the comment of Engine::submit).
    std::unique_ptr<Job> new_job(const std::vector<ReadUnit>* units);
    void enqueue(std::unique_ptr<Job> job);
    std::unique_ptr<Job> take_front();
    void pool_thread(size_t t);
    void run_chunk(Worker& w, Job& job, int pass, size_t c);
    void end_pass(Job& job);
    void infer_in_order();
    void cancel(Job& job);
    void align_read(Worker& w, const Read& read, AlnResult& out, MateState* mate = nullptr);
    DamageRule damage_rule(const Worker& w, int len, int full_len, DamageEnds ends) const;
    void on_hit(Worker& w, const RyHit& h, int len, int max_diff, int ry_max_diff, const DamageRule& damage,
                SearchControl& ctl);
    void add_alignment(Worker& w, int len, double weight, const VerifySource& src, SearchControl& ctl);
    bool outcome_settled(Worker& w, int ry_score, int max_diff, SearchControl& ctl);
    bool out_of_work(Worker& w, SearchControl& ctl);
    int window_score(Worker& w, Locus& l, int len, int max_diff, int ry_max_diff, const DamageRule& damage,
                     int max_score, int max_n_diff);
    void report(Worker& w, int len, int full_len, int max_diff, int ry_max_diff, const DamageRule& damage,
                const SearchControl& ctl,
                AlnResult& out, MateState* mate);
    void infer_insert_size_of_batch(Job& job);
    void infer_molecule_lengths_of_batch(Job& job);
    void pair_unit(Worker& w, const ReadUnit& u, MateState* m, const InsertSizeModel& isize, UnitResult& res);
    void sampe_xa(const MateState& m, const MateState& mate, int full_len, AlnResult& out) const;
    void moved_alignment(Worker& w, const MateState& m, const std::vector<uint8_t>& fwd, const std::vector<uint8_t>& rc,
                         AlnResult& out);
    void rescue_alignment(Worker& w, const SwAln& sw, int32_t tid, bool reverse, const std::vector<uint8_t>& seq,
                          int len, int full_len, AlnResult& out);

    AlnOptions opt;
    Reference ref;
    RyIndex index;
    ScoringParams scoring;
    SearchParams search;
    Verifier verifier;
    DamageBudget budget;
    DamageModel damage_model;  ///< positional model (DESIGN §5.6), or constant (--damage-decay 0)
    bool text_mode;
    bool early_stop;  ///< AlnOptions::early_stop where it applies
    int64_t max_work;  ///< AlnOptions::max_work where it applies (not with --bwa-compat); 0: none
    DnaText text;
    std::vector<int8_t> sw_matrix;    ///< mate rescue scores (damage-aware unless --bwa-compat)
    std::vector<std::unique_ptr<Worker>> workers;
    PairState pairs;          ///< after the last batch whose insert-size model was inferred
    std::vector<int32_t> pending_lengths;  ///< Engine::add_molecule_lengths, for the next batch (submitter's thread)
    bool count_stats = true;  ///< Engine::count_statistics
    EngineStats totals;       ///< of the collected batches that count (Engine::stats)

    // The worker pool: pool thread t uses workers[t]; started on the first batch.
    mutable std::mutex mutex;
    std::condition_variable work_cv;   ///< a chunk to take, or stopping
    std::condition_variable done_cv;   ///< a job is done
    std::deque<std::unique_ptr<Job>> jobs;  ///< pending, in submission order
    bool stopping = false;
    uint64_t busy_ns = 0;  ///< thread time in chunks (log_summary)
    std::chrono::steady_clock::time_point first_submit, last_collect;
    std::vector<std::thread> threads;  ///< last: joined by ~Impl before the rest goes
};

namespace {

SearchParams search_params(const AlnOptions& o, const ScoringParams& sp, uint32_t sa_interval) {
    SearchParams p;
    // About 64 LF steps of locates per D-array segment: on rCRS (interval 1) 64 rows cut the
    // search 1.3-3.4x against single rows (docs/STATUS.md §3); used in text mode only.
    p.bound_rows = static_cast<int>(std::max<uint32_t>(1, 64 / std::max<uint32_t>(sa_interval, 1)));
    p.s_mm = sp.s_mm;
    p.s_gapo = sp.s_gapo;
    p.s_gape = sp.s_gape;
    p.max_gapo = o.max_gapo;
    p.max_gape = o.max_gape;
    p.gape_mode = o.gape_mode;
    p.indel_end_skip = o.indel_end_skip;
    p.max_del_occ = o.max_del_occ;
    p.seed_len = o.seed_len;  // the searcher applies it only to reads longer than seed_len, as bwa
    p.max_seed_diff = o.max_seed_diff;
    p.max_entries = o.max_entries;
    p.max_top2 = o.max_top2;
    p.non_stop = o.non_stop;
    p.log_gap = o.log_gap;
    p.hi_rows = o.hi_rows > 0 ? static_cast<uint64_t>(o.hi_rows) : 0;
    p.hi_damage_free = !sp.bwa_compat;  // the hidden transitions that dna_diffs counts
    p.scheme_extra_pieces = o.seed_extra;
    p.scheme_seed_len = o.seed_min_len;
    p.scheme_fixed_seeds = o.seed_fixed;
    return p;
}

VerifyParams verify_params(const AlnOptions& o, const ScoringParams& sp) {
    VerifyParams p;
    p.scoring = sp;
    p.max_gapo = o.max_gapo;
    p.max_gape = o.max_gape;
    p.indel_end_skip = o.indel_end_skip;
    p.log_gap = o.log_gap;
    // bwa's ksw_global refinement is not damage-aware and can move POS or trade a gap for
    // mismatches, so its CIGAR/MD/NM need not match XM/XO/XG/YD. Only --bwa-compat, whose
    // point is to reproduce bwa's records, prints them; the default mode prints the alignment
    // that was scored.
    p.refine_like_bwa = o.bwa_compat;
    p.with_md = false;  // Engine::Impl::report() and moved_alignment() fill it for what they print
    return p;
}

/// TextMode::Auto turns text mode on in the default scoring when a locate costs at most this
/// many LF steps on average: on rCRS (SA interval 1) it saves 25-45% of the CPU time, on chr21
/// with interval 32 it costs 40-80% more (docs/STATUS.md §3).
constexpr uint32_t kTextModeMaxSaInterval = 4;

const std::string& checked_prefix(const std::string& prefix) {
    if (!is_regular_file(prefix + ".rybwt"))
        fail("cannot find the index '%s': %s.rybwt does not exist (build the index with "
             "'brewery index -p %s <ref.fa>')",
             prefix.c_str(), prefix.c_str(), prefix.c_str());
    return prefix;
}

}  // namespace

Engine::Impl::Impl(const std::string& prefix, const AlnOptions& o)
    : opt(o),
      ref(checked_prefix(prefix)),
      index(prefix, o.hi_rows > 0),
      scoring(ScoringParams::from_options(o)),
      search(search_params(o, scoring, index.sa_interval())),
      verifier(ref, verify_params(o, scoring)),
      budget(o.damage, rule_b_fnr(o), 512),
      damage_model(DamageModel::from_options(o, scoring)),
      // Not in non-GAPE mode (-e), where the DP turns a gapped path into alignments the search
      // cannot reach, which pruning the path by its counted transitions would lose (HIPLANE.md §3).
      text_mode(o.gape_mode && (o.text_mode == TextMode::On ||
                                (o.text_mode == TextMode::Auto &&
                                 (o.bwa_compat || index.sa_interval() <= kTextModeMaxSaInterval)))),
      early_stop(o.early_stop && !o.bwa_compat && !o.non_stop),
      max_work(o.bwa_compat ? 0 : o.max_work) {
    if (index.seq_len() != static_cast<uint64_t>(2 * ref.l_pac()))
        fail("'%s.rybwt' does not belong to '%s.pac' (%llu RY symbols for %lld bases; rebuild the index)",
             prefix.c_str(), prefix.c_str(), static_cast<unsigned long long>(index.seq_len()),
             static_cast<long long>(ref.l_pac()));
    text.pac = ref.pac();
    text.l_pac = static_cast<uint64_t>(ref.l_pac());
    // The budget counts damage-compatible transitions only in bwa_compat mode (dna_diffs).
    text.damage_free = !scoring.bwa_compat;
    if (opt.max_gapo < 0 || opt.max_gape < 0 || opt.max_gapo + opt.max_gape > 255)
        fail("-o and -e must be non-negative, with -o + -e at most 255");
    if (opt.max_verify < 0) fail("--max-verify must be 0 (no limit) or positive");
    if (opt.max_work < 0) fail("--max-work must be 0 (no limit) or positive");
    if (opt.hi_rows < 0) fail("--hi-rows must be at least 0");
    if (!(opt.damage_decay >= 0.0 && opt.damage_decay <= 1.0) || !(opt.damage_floor >= 0.0 && opt.damage_floor < 1.0))
        fail("--damage-decay must be in [0, 1] and --damage-floor in [0, 1)");
    if (opt.dmg_fnr >= 1.0 || opt.dmg_min_len < 0 || opt.dmg_min_info < 0 || opt.dmg_alpha < 0.0)
        fail("--dmg-fnr must be below 1, --dmg-min-len, --dmg-min-info and --dmg-alpha at least 0");
    if (opt.hi_rows > 0 && !index.has_hi_plane())
        fail("--hi-rows needs the hi-plane '%s.ryhi' (add it with 'brewery index --add-hi-plane %s')", prefix.c_str(),
             prefix.c_str());
    // The RY index cannot tell a .pac that differs from its own reference only by transitions;
    // the hi-plane holds those bases, so it must be the current .pac's.
    if (index.has_hi_plane() &&
        index.hi_pac_hash() != ryfmt::pac_hash(ref.pac(), static_cast<uint64_t>(ref.l_pac())))
        fail("'%s.ryhi' was built from another '%s.pac' (rebuild it with 'brewery index --add-hi-plane %s')",
             prefix.c_str(), prefix.c_str(), prefix.c_str());
    // A damage substitution costs as much less than a mismatch in the rescue's +1/-3 scores as it
    // does in the search's: round(3 * s_dmg / s_mm) (1 at the default --damage 0.3).
    sw_matrix = rescue_score_matrix(
        scoring.bwa_compat ? -1 : static_cast<int>(std::lround(3.0 * scoring.s_dmg / std::max(1, scoring.s_mm))));
    worker(0);  // validates the search parameters now rather than on the first batch
}

Engine::Impl::Worker& Engine::Impl::worker(size_t i) {
    // The seed search needs GAPE mode (scheme_search.hpp). --search auto leaves --hi-rows and text mode
    // with counted transitions (--bwa-compat) to backtracking: both prune damaged reads in DNA, which the
    // seed search cannot (with --bwa-compat on rCRS it is up to 35x slower; STATUS.md §6.7).
    const bool counted_text = text_mode && !text.damage_free;
    const bool with_scheme =
        opt.gape_mode && (opt.search_mode == SearchMode::Scheme ||
                          (opt.search_mode == SearchMode::Auto && opt.hi_rows == 0 && !counted_text));
    while (workers.size() <= i)
        workers.push_back(std::make_unique<Worker>(index, search, text_mode ? &text : nullptr, with_scheme));
    return *workers[i];
}

// ---------------------------------------------------------------------------------------
// The worker pool (DESIGN §8)
// ---------------------------------------------------------------------------------------
//
// The pending batches are Jobs in submission order. A pool thread takes the first chunk not yet
// handed out of the oldest job that has one, runs it unlocked, and counts it done under the lock;
// so the threads go on with the next batches while the slowest reads of a batch finish, instead
// of waiting for them at the end of every batch. The thread that ends a pass moves the job on
// (end_pass). The results do not depend on which thread aligns which unit, nor on when
// (estimate_damage's file comment): every read starts from a reset Worker and an RNG seeded from
// its name. The one state that batches pass on is the pair state (the insert-size model of the
// last batch that had one), so pass 2 runs strictly in submission order (infer_in_order), and pass
// 3 of a batch reads its own copy of its model while pass 2 of the next batch may change the pair
// state.

Engine::Impl::~Impl() {
    {
        const std::lock_guard<std::mutex> lock(mutex);
        stopping = true;
        for (const auto& j : jobs) cancel(*j);
    }
    work_cv.notify_all();
    for (std::thread& t : threads) t.join();
}

std::unique_ptr<Engine::Impl::Job> Engine::Impl::new_job(const std::vector<ReadUnit>* units) {
    auto job = std::make_unique<Job>();
    job->units = units;
    job->count_stats = count_stats;
    job->results.assign(units->size(), UnitResult{});
    for (size_t i = 0; i < units->size(); ++i) {
        const ReadUnit& u = (*units)[i];
        if (u.paired) job->paired.push_back(i);
        else if (!opt.bwa_compat && u.r1.kind == ReadKind::Merged) job->merged.push_back(i);
    }
    job->extra_lengths = std::move(pending_lengths);
    pending_lengths.clear();
    if (!job->paired.empty()) {
        job->slot.assign(units->size(), UINT32_MAX);
        for (size_t p = 0; p < job->paired.size(); ++p) job->slot[job->paired[p]] = static_cast<uint32_t>(p);
        job->mates.resize(2 * job->paired.size());
    }
    job->n_chunks = (units->size() + kUnitsPerChunk - 1) / kUnitsPerChunk;
    return job;
}

void Engine::Impl::enqueue(std::unique_ptr<Job> job) {
    if (threads.empty()) {  // the first batch: start the pool
        const size_t n_threads = static_cast<size_t>(std::max(1, opt.n_threads));
        for (size_t t = 0; t < n_threads; ++t) worker(t);
        first_submit = std::chrono::steady_clock::now();
        threads.reserve(n_threads);
        for (size_t t = 0; t < n_threads; ++t) threads.emplace_back(&Impl::pool_thread, this, t);
    }
    {
        const std::lock_guard<std::mutex> lock(mutex);
        jobs.push_back(std::move(job));
        if (jobs.back()->n_chunks == 0) end_pass(*jobs.back());  // an empty batch
    }
    work_cv.notify_all();
}

std::unique_ptr<Engine::Impl::Job> Engine::Impl::take_front() {
    std::unique_lock<std::mutex> lock(mutex);
    if (jobs.empty()) throw std::logic_error("Engine: no batch to collect");
    done_cv.wait(lock, [&] { return jobs.front()->pass == 0; });
    std::unique_ptr<Job> job = std::move(jobs.front());
    jobs.pop_front();
    last_collect = std::chrono::steady_clock::now();
    lock.unlock();
    if (job->error) std::rethrow_exception(job->error);
    if (job->count_stats && !job->cancelled) totals += job->stats;
    return job;
}

void Engine::Impl::pool_thread(size_t t) {
    Worker& w = *workers[t];
    std::unique_lock<std::mutex> lock(mutex);
    for (;;) {
        Job* job = nullptr;
        work_cv.wait(lock, [&] {
            if (stopping) return true;
            for (const auto& j : jobs)
                if ((j->pass == 1 || j->pass == 3) && j->next_chunk < j->n_chunks) {
                    job = j.get();
                    return true;
                }
            return false;
        });
        if (stopping) return;
        const int pass = job->pass;
        const size_t c = job->next_chunk++;
        lock.unlock();
        const auto t0 = std::chrono::steady_clock::now();
        const EngineStats kept = std::exchange(w.stats, EngineStats{});  // align_read's, if any
        std::exception_ptr error;
        try {
            run_chunk(w, *job, pass, c);
        } catch (...) {
            error = std::current_exception();
        }
        const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0);
        lock.lock();
        busy_ns += static_cast<uint64_t>(ns.count());
        job->stats += w.stats;  // the chunk's statistics
        w.stats = kept;
        ++job->chunks_done;
        if (error && !job->error) {
            job->error = error;
            cancel(*job);  // the other chunks of the job stop; ends it if this was the last one running
        } else if (job->pass != 0 && job->chunks_done == job->n_chunks) {
            end_pass(*job);
        }
    }
}

void Engine::Impl::run_chunk(Worker& w, Job& job, int pass, size_t c) {
    const std::vector<ReadUnit>& units = *job.units;
    const size_t n = pass == 1 ? units.size() : job.paired.size();
    const size_t end = std::min(n, (c + 1) * kUnitsPerChunk);
    w.cancelled = &job.cancelled;
    struct Reset {
        Worker& w;
        ~Reset() { w.cancelled = nullptr; }
    } reset{w};
    for (size_t i = c * kUnitsPerChunk; i < end && !job.cancelled.load(std::memory_order_relaxed); ++i) {
        if (pass == 1) {
            const ReadUnit& u = units[i];
            MateState* m = u.paired ? &job.mates[2 * job.slot[i]] : nullptr;
            align_read(w, u.r1, job.results[i].r1, m);
            if (u.paired) align_read(w, u.r2, job.results[i].r2, m + 1);
        } else {
            const size_t k = job.paired[i];
            pair_unit(w, units[k], &job.mates[2 * i], job.isize, job.results[k]);
        }
    }
}

// Under the lock: every chunk of the job's pass is done.
void Engine::Impl::end_pass(Job& job) {
    if (job.pass == 1 && !job.cancelled && job.needs_model()) {
        job.pass = 2;
        infer_in_order();
    } else {
        job.pass = 0;
    }
    if (job.pass == 0) done_cv.notify_all();
}

// Under the lock: pass 2 of the jobs waiting for it, in submission order. A job still in pass 1
// with pairs (or, outside --bwa-compat, merged reads) holds up the jobs after it; jobs without
// them, canceled jobs and finished ones leave the pair state alone (as align_batch on a batch
// without pairs did). A job without pairs is done after its pass 2.
void Engine::Impl::infer_in_order() {
    for (const auto& j : jobs) {
        if (j->pass == 0 || j->cancelled || !j->needs_model() || j->inferred) continue;
        if (j->pass == 1) break;
        j->before = pairs;
        infer_insert_size_of_batch(*j);
        j->inferred = true;
        if (j->paired.empty()) {
            j->pass = 0;
            done_cv.notify_all();
            continue;
        }
        j->pass = 3;
        j->n_chunks = (j->paired.size() + kUnitsPerChunk - 1) / kUnitsPerChunk;
        j->next_chunk = j->chunks_done = 0;
        work_cv.notify_all();
    }
}

// Under the lock: no more chunks of the job are handed out; it is done once those running end (a
// read being aligned stops at its next candidate hit, Worker::cancelled).
void Engine::Impl::cancel(Job& job) {
    job.cancelled = true;
    if (job.pass == 0) return;
    job.n_chunks = job.next_chunk;
    if (job.pass == 2 || job.chunks_done == job.n_chunks) {
        job.pass = 0;
        done_cv.notify_all();
    }
}

void Engine::Impl::align_read(Worker& w, const Read& read, AlnResult& out, MateState* mate) {
    out = AlnResult{};
    ++w.stats.reads;
    const int full_len = static_cast<int>(read.length());
    const int len = full_len == 0 ? 0 : bwa_trimmed_length(read.qual, full_len, opt.trim_qual);
    if (mate) {
        mate->end = PairEnd{};
        mate->end.len = len;
        mate->end.full_len = full_len;
        mate->hits.clear();
        mate->info.clear();
        mate->n_occ = 0;
    }
    if (full_len == 0) return;
    if (len < full_len) {
        out.clip_len = len;
        ++w.stats.trimmed;
    }

    encode_read(read, len, w.read, w.s);
    w.packed.assign(w.read.data(), len);
    const int max_diff = std::min(max_diff_for_length(len, opt), kMaxSearchDiff);
    // The RY search's own budget (DESIGN §4): the alignments it finds and the verifier accepts.
    const int ry_max_diff = ry_max_diff_for_length(len, opt, max_diff);
    w.stats.ry_below_d += ry_max_diff < max_diff;
    if (mate) {
        mate->max_diff = max_diff;
        mate->ry_max_diff = ry_max_diff;
    }

    w.n_loci = 0;
    // clear() writes every bucket: after a read with many loci, give the table back instead.
    if (w.locus_of.bucket_count() > kMaxIdleBuckets) std::unordered_map<uint64_t, uint32_t>().swap(w.locus_of);
    else w.locus_of.clear();
    w.best_weight = 0.0;
    w.n_verified = 0;
    w.rejects.clear();
    w.pairing = mate != nullptr;
    w.stopped_early = false;
    w.next_settle_check = 0;
    w.sampled = false;
    w.capped = false;
    w.work0 = thread_verify_work();
    w.rng = Rng(read_seed(read));
    // The molecule ends the read covers (DESIGN §5.6): merged, trimmed and plain single-end reads
    // both, mates and lone mates only their own 5' end.
    const DamageRule damage = damage_rule(w, len, full_len, damage_ends_of(read));
    if (mate) mate->damage = damage;

    SearchControl ctl;
    SearchStats ss;
    using Clock = std::chrono::steady_clock;
    const auto ns = [](Clock::duration d) { return static_cast<uint64_t>(std::chrono::nanoseconds(d).count()); };
    uint64_t hit_ns = 0;
    const auto hit = [&](const RyHit& h) {
        const Clock::time_point t0 = Clock::now();
        on_hit(w, h, len, max_diff, ry_max_diff, damage, ctl);
        hit_ns += ns(Clock::now() - t0);
    };
    const Clock::time_point t0 = Clock::now();
    if (w.scheme && w.scheme->supports(len)) {
        w.scheme->search(w.s.data(), len, max_diff, ry_max_diff, ctl, hit, &ss);
        ++w.stats.scheme;
    } else {
        w.searcher.search(w.s.data(), len, max_diff, ry_max_diff, ctl, hit, &ss);
    }
    const uint64_t total_ns = ns(Clock::now() - t0);
    w.stats.verify_ns += hit_ns;
    w.stats.search_ns += total_ns > hit_ns ? total_ns - hit_ns : 0;
    w.stats.popped += ss.popped;
    w.stats.located += ss.located;
    w.stats.row_pops += ss.row_pops;
    w.stats.row_dead += ss.row_dead;
    w.stats.rows_filtered += ss.rows_filtered;
    w.stats.verified += w.n_verified;
    w.stats.aborted += ss.aborted;
    if (ss.aborted)
        log_debug("read %s (%d bp): search stopped at the queue limit after %llu entries or nodes", read.name.c_str(), len,
                  static_cast<unsigned long long>(ss.popped));
    else if (ss.max_queue > static_cast<uint64_t>(opt.max_entries) / 8)
        log_debug("read %s (%d bp): %llu entries expanded, queue peaked at %llu", read.name.c_str(), len,
                  static_cast<unsigned long long>(ss.popped), static_cast<unsigned long long>(ss.max_queue));
    w.stats.too_many_n += ss.end == SearchEnd::TooManyN;
    w.stats.sampled += w.sampled;
    w.stats.early_stops += w.stopped_early;
    w.stats.capped += w.capped;
    w.stats.capped_mapped += w.capped && w.n_loci > 0;
    if (w.n_loci > 0) report(w, len, full_len, max_diff, ry_max_diff, damage, ctl, out, mate);
    // BREWERY_WORK_DIAG: one line per read with its time and work (calibration of --max-work, STATUS §6.13).
    static const bool kWorkDiag = std::getenv("BREWERY_WORK_DIAG") != nullptr;
    if (kWorkDiag) {
        const VerifyWork now = thread_verify_work();
        std::fprintf(stderr, "WORK\t%s\t%d\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%d\t%d\t%d\n", read.name.c_str(), len,
                     static_cast<unsigned long long>(ns(Clock::now() - t0)), static_cast<unsigned long long>(total_ns - hit_ns),
                     static_cast<unsigned long long>(w.n_verified), static_cast<unsigned long long>(now.cells - w.work0.cells),
                     static_cast<unsigned long long>(now.labels - w.work0.labels), static_cast<unsigned long long>(ss.popped),
                     w.n_loci > 0 ? static_cast<int>(out.mapq) : -1, static_cast<int>(w.n_loci), static_cast<int>(w.stopped_early));
    }
}

// The read's rule (b) test (DamageRule, docs/CALIBRATION.md §2): d <= d_max(m) and the --dmg-*
// knobs. N, the number of loci RY-identical to the read, is the size of the read's exact RY
// interval: one backward pass of len rank queries, only with --dmg-alpha or --dmg-mapq.
DamageRule Engine::Impl::damage_rule(const Worker& w, int len, int full_len, DamageEnds ends) const {
    DamageRule r(budget);
    if (damage_model.positional())
        // The curves measure distances on the read as sequenced (full_len): -q trims bases, not
        // the molecule, so a 3' curve still starts at the read's real 3' end.
        r.set_positional(damage_model.profile(ends, full_len), rule_b_fnr(opt), w.read.data(), len);
    if (scoring.bwa_compat || len < opt.dmg_min_len) {
        r.disable();
        return r;
    }
    r.set_min_informative(opt.dmg_min_info);
    if (opt.dmg_alpha > 0.0 || opt.dmg_mapq) {
        int n_cg = 0, n_at = 0;
        for (int i = 0; i < len; ++i) {
            const uint8_t c = w.read[static_cast<size_t>(i)];
            n_cg += c == 1 || c == 2;
            n_at += c == 0 || c == 3;
        }
        uint64_t k = 0, l = index.seq_len();  // the empty string's interval
        for (int i = len - 1; i >= 0 && k <= l; --i) {
            const uint8_t c = w.read[static_cast<size_t>(i)];
            if (c > 3) {  // an N matches no locus exactly
                k = 1;
                l = 0;
                break;
            }
            const int y = c & 1;  // RY symbol: the low bit of the 2-bit code
            uint64_t ok[2], ol[2];
            index.occ2(k - 1, l, ok, ol);
            k = index.L2(y) + ok[y] + 1;
            l = index.L2(y) + ol[y];
        }
        const uint64_t n_loci = k <= l ? l - k + 1 : 0;
        if (opt.dmg_alpha > 0.0) r.set_chance_test(n_cg, n_at, n_loci, opt.dmg_alpha);
        else r.set_composition(n_cg, n_at, n_loci);
    }
    return r;
}

// --max-work (AlnOptions::max_work): true, and ctl.stop set, once the read's verification work
// (rows verified, plus the gapped DP's cells and labels since the read started) exceeds the
// budget. Counted from the thread's DP work space, so the same for any -t and batch size.
bool Engine::Impl::out_of_work(Worker& w, SearchControl& ctl) {
    if (max_work <= 0) return false;
    if (w.capped) return true;
    const VerifyWork now = thread_verify_work();
    const uint64_t work = w.n_verified + (now.cells - w.work0.cells) / AlnOptions::kWorkCellsPerUnit +
                          (now.labels - w.work0.labels) / AlnOptions::kWorkLabelsPerUnit;
    if (work <= static_cast<uint64_t>(max_work)) return false;
    w.capped = true;
    ctl.stop = true;
    return true;
}

// Locates and verifies the rows of one RY hit (in row mode only its candidate rows). Beyond
// opt.max_verify (> 0) verified rows per read, a hit's rows are sampled systematically (a random
// offset, then evenly spaced rows: the SA order of the rows is unrelated to their positions)
// and each verified locus stands for rows/sampled loci in the counts.
void Engine::Impl::on_hit(Worker& w, const RyHit& h, int len, int max_diff, int ry_max_diff, const DamageRule& damage,
                          SearchControl& ctl) {
    const bool gapped = h.n_gapo > 0;
    if (w.cancelled && w.cancelled->load(std::memory_order_relaxed)) {
        ctl.stop = true;
        return;
    }
    if (early_stop && outcome_settled(w, h.score, max_diff, ctl)) return;
    if (out_of_work(w, ctl)) return;
    if (h.located) {  // found in the search's text mode: one occurrence, position known
        ++w.n_verified;
        if (verifier.verify(w.read.data(), w.packed, len, h.pos, h.n_ins, h.n_del, gapped, max_diff, ry_max_diff, damage,
                            w.cand, &w.rejects))
            add_alignment(w, len, 1.0, VerifySource{h.pos, h.n_ins, h.n_del, gapped}, ctl);
        return;
    }
    if (h.row_mask) {
        w.rows.clear();
        for (uint64_t b = 0; b < h.l - h.k + 1; b += 64)
            for (uint64_t bits = h.row_mask[b >> 6]; bits; bits &= bits - 1)
                w.rows.push_back(h.k + b + static_cast<uint64_t>(__builtin_ctzll(bits)));
    }
    const uint64_t n = h.row_mask ? w.rows.size() : h.l - h.k + 1;
    const auto budget_left = static_cast<uint64_t>(opt.max_verify) > w.n_verified
                                 ? static_cast<uint64_t>(opt.max_verify) - w.n_verified
                                 : 0;
    uint64_t m = n;
    double offset = 0.0;
    if (opt.max_verify > 0 && n > budget_left) {
        m = std::max<uint64_t>(budget_left, 1);
        offset = w.rng.uniform();
        w.sampled = true;
    }
    const double weight = static_cast<double>(n) / static_cast<double>(m);
    // The rows are located in batches (interleaved LF walks), then verified in row order.
    for (uint64_t j0 = 0; j0 < m; j0 += kLocateBatch) {
        const size_t nb = static_cast<size_t>(std::min<uint64_t>(kLocateBatch, m - j0));
        for (size_t b = 0; b < nb; ++b) {
            const uint64_t j = j0 + b;
            const uint64_t idx =
                m == n ? j : std::min(n - 1, static_cast<uint64_t>((static_cast<double>(j) + offset) * weight));
            w.batch_rows[b] = h.row_mask ? w.rows[idx] : h.k + idx;
        }
        index.sa_batch(w.batch_rows, nb, w.batch_pos);
        // The candidates of a batch lie anywhere in the reference: their .pac words are fetched
        // together before the comparisons, instead of one cache miss at a time.
        const int64_t span = static_cast<int64_t>(len) + h.n_del - h.n_ins;
        for (size_t b = 0; b < nb; ++b) ref.prefetch_candidate(w.batch_pos[b], span);
        for (size_t b = 0; b < nb; ++b) {
            const uint64_t sa_pos = w.batch_pos[b];
            if (!verifier.verify(w.read.data(), w.packed, len, sa_pos, h.n_ins, h.n_del, gapped, max_diff, ry_max_diff,
                                 damage, w.cand, &w.rejects))
                continue;
            add_alignment(w, len, weight, VerifySource{sa_pos, h.n_ins, h.n_del, gapped}, ctl);
        }
        w.n_verified += nb;
        if (early_stop && outcome_settled(w, h.score, max_diff, ctl)) return;
        if (out_of_work(w, ctl)) return;
        if (w.cancelled && w.cancelled->load(std::memory_order_relaxed)) {
            ctl.stop = true;
            return;
        }
    }
}

// The lossless early stop (AlnOptions::early_stop): true, and ctl.stop set, once the read's MAPQ
// is settled at 0 and nothing printed but X0/X1 can change. Every unverified candidate has RY
// score >= ry_score (the search delivers hits in score order), which bounds its DNA score from
// below; with ry_score >= s* no candidate can beat s*, so further loci only add to c1 or c2.
// c1 >= 2 gives MAPQ 0; c1 = 1 gives MAPQ 0 once approx_mapq() does on c2 alone, provided the
// best locus has fewer than D window differences (then no representative of equal score that
// replaces it can reach bwa's MAPQ 25 case, n_mm == D). XA and sampe's hit list must be complete
// whenever they are printed or used, so the stop also needs c1 + c2 above those limits.
bool Engine::Impl::outcome_settled(Worker& w, int ry_score, int max_diff, SearchControl& ctl) {
    if (w.stopped_early) return true;
    if (ctl.best_score == INT_MAX || ry_score < ctl.best_score || w.n_loci < 2) return false;
    const int64_t occ_limit = std::max<int64_t>(w.pairing ? opt.max_pair_occ : 0,
                                                opt.max_xa_hits > 0 ? int64_t{opt.max_xa_hits} + 1 : 0);
    const int64_t c1 = ctl.best_count;
    bool settled = c1 >= 2 && c1 > occ_limit;
    if (!settled && w.n_loci >= w.next_settle_check && w.n_loci > static_cast<size_t>(occ_limit)) {
        // Count the window as report() will, with the current d*.
        w.next_settle_check = w.n_loci + w.n_loci / 4 + 1;
        const int s_best = ctl.best_score;
        const int max_score = s_best > INT_MAX - scoring.s_mm ? INT_MAX : s_best + scoring.s_mm;
        const int max_n_diff = std::min(max_diff, ctl.dstar + 1);
        double c2w = 0.0;
        const Locus* best = nullptr;
        for (uint32_t i = 0; i < w.n_loci; ++i) {
            const Locus& l = w.loci[i];
            if (l.aln.score == s_best) best = &l;
            else if (l.in_window(max_score, max_n_diff)) c2w += l.weight;
        }
        const int c2 = c1 > opt.max_top2 ? 0 : clamp_count(c2w);
        if (c1 >= 2) settled = c1 + c2 > occ_limit;
        else if (best && best->aln.n_diff < max_diff)
            settled = approx_mapq(1, c2, best->aln.diffs.n_mm_other, max_diff) == 0 && 1 + c2 > occ_limit;
    }
    if (!settled) return false;
    w.stopped_early = true;
    ctl.stop = true;
    return true;
}

// Merges w.cand into its locus and keeps the search's feedback current: s* (best score),
// d* (max window differences over every alignment scoring s*, ORACLE.md §2.7) and the
// number of loci at s* (for top2b).
void Engine::Impl::add_alignment(Worker& w, int len, double weight, const VerifySource& src, SearchControl& ctl) {
    DnaAln& a = w.cand;
    const uint64_t key = static_cast<uint64_t>(a.aln_pos) << 1 | static_cast<uint64_t>(a.reverse);
    const auto [it, inserted] = w.locus_of.try_emplace(key, static_cast<uint32_t>(w.n_loci));
    const int score = a.score, n_diff = a.n_diff;
    int old_score = INT_MAX;
    Locus* locus;
    if (inserted) {
        if (w.n_loci == w.loci.size()) w.loci.emplace_back();
        locus = &w.loci[w.n_loci++];
        locus->frontier.clear();
        locus->aln = std::move(a);
        locus->src = src;
        locus->weight = weight;
        locus->has_wide = false;
        locus->wq_score = -1;
    } else {
        locus = &w.loci[it->second];
        old_score = locus->aln.score;
        if (better_representative(a, locus->aln, len)) {
            if (score < old_score) locus->weight = weight;
            locus->aln = std::move(a);
            locus->src = src;
        }
    }
    locus->add_to_frontier(score, n_diff);
    if (src.gapped || src.n_ins != src.n_del) {
        if (!locus->has_wide || src.n_del - src.n_ins > locus->wide.n_del - locus->wide.n_ins) locus->wide = src;
        locus->has_wide = true;
    }

    if (score < ctl.best_score) {
        ctl.best_score = score;
        ctl.dstar = n_diff;
        w.best_weight = locus->weight;
    } else if (score == ctl.best_score) {
        ctl.dstar = std::max(ctl.dstar, n_diff);
        if (old_score > score) w.best_weight += locus->weight;
    }
    ctl.best_count = static_cast<int64_t>(std::llround(w.best_weight));
}

// The lowest score of an accepted alignment of the locus in the reporting window (ORACLE.md §2.7:
// a locus is in the window if any of its accepted alignments is), INT_MAX if none. A gapped
// window yields its lowest-score accepted alignment, which may have more window differences than
// a costlier one (a transition-rich ungapped alignment against an indel), so the verified
// alignments alone can miss the window. With a gapped source the locus's widest window, which
// holds every alignment of the locus whose RY path the search reports, is asked for the
// lowest-score accepted alignment with at most max_n_diff differences (cached in wq_score); the
// answer joins the frontier (and becomes the representative if better, which the representative
// order allows only at an equal score). Without one the frontier is exact: the locus's only
// in-window alignments are ungapped (a gapped one has an RY path within the window's budget).
int Engine::Impl::window_score(Worker& w, Locus& l, int len, int max_diff, int ry_max_diff, const DamageRule& damage,
                               int max_score, int max_n_diff) {
    if (l.aln.score > max_score) return INT_MAX;
    if (!l.has_wide) {
        int best = INT_MAX;
        for (const auto& [sc, d] : l.frontier)
            if (sc <= max_score && d <= max_n_diff) best = std::min(best, sc);
        return best;
    }
    if (l.wq_score >= 0) return l.wq_score;
    ++w.stats.window_queries;
    l.wq_score = INT_MAX;
    DnaAln& a = w.cand;
    if (!verifier.verify_in_window(w.read.data(), len, l.wide.sa, l.wide.n_ins, l.wide.n_del, max_diff, ry_max_diff,
                                   damage, max_n_diff, a) ||
        a.score > max_score)
        return INT_MAX;
    if (a.aln_pos != l.aln.aln_pos || a.reverse != l.aln.reverse)
        throw std::logic_error("window query moved the locus");
    l.wq_score = a.score;
    l.add_to_frontier(a.score, a.n_diff);
    if (better_representative(a, l.aln, len)) {
        l.aln = std::move(a);
        l.src = l.wide;
    }
    return l.wq_score;
}

// The positional model's MAPQ cap (DESIGN §5.6): its per-position costs separate loci that the
// constant model ties, by as little as one unit, which bwa's count-based MAPQ (c1 = 1, c2 > 0:
// 23) would read as a clear unique hit. The cap is the phred-scaled posterior error of the best
// locus against the other window loci, each weighted by its likelihood ratio 10^(-(S - s*)/10)
// (S its lowest in-window score): q = round(10 log10(1 + 1/R)), R = sum of the ratios, summed by
// score difference in increasing order (the oracle sums the same terms in the same order).
static int positional_mapq_cap(const std::vector<double>& n_by_delta) {
    double r = 0.0;
    for (size_t k = 0; k < n_by_delta.size(); ++k)
        if (n_by_delta[k] > 0.0) r += n_by_delta[k] * std::pow(10.0, -static_cast<double>(k) / 10.0);
    if (!(r > 0.0)) return INT_MAX;
    return static_cast<int>(10.0 * std::log10(1.0 + 1.0 / r) + 0.5);
}

// The reporting window, counts, primary choice and SAM fields (DESIGN §6, spec §4.2-§4.8,
// ORACLE.md §2.7-§2.8).
void Engine::Impl::report(Worker& w, int len, int full_len, int max_diff, int ry_max_diff, const DamageRule& damage,
                          const SearchControl& ctl, AlnResult& out, MateState* mate) {
    const int s_best = ctl.best_score;
    const int max_score = s_best > INT_MAX - scoring.s_mm ? INT_MAX : s_best + scoring.s_mm;
    const int max_n_diff = opt.non_stop ? INT_MAX : std::min(max_diff, ctl.dstar + 1);
    double c1w = 0.0, c2w = 0.0;
    w.best.clear();
    w.window.clear();
    for (uint32_t i = 0; i < w.n_loci; ++i) {
        Locus& l = w.loci[i];
        if (l.aln.score == s_best) {
            c1w += l.weight;
            w.best.push_back(i);
        } else if (opt.non_stop || l.in_window(max_score, max_n_diff) ||
                   // A read out of --max-work gets MAPQ 0: no further DP for the window count.
                   (!w.capped && window_score(w, l, len, max_diff, ry_max_diff, damage, max_score, max_n_diff) != INT_MAX)) {
            c2w += l.weight;
            w.window.push_back(i);
        }
    }
    const int c1 = clamp_count(c1w);
    const bool top2b = c1 > opt.max_top2;  // bwa reports no suboptimal hit then (bwtgap.c:175)
    const int c2 = top2b ? 0 : clamp_count(c2w);

    const auto by_position = [&](uint32_t a, uint32_t b) {
        const DnaAln &x = w.loci[a].aln, &y = w.loci[b].aln;
        return x.aln_pos != y.aln_pos ? x.aln_pos < y.aln_pos : x.reverse < y.reverse;
    };
    std::sort(w.best.begin(), w.best.end(), by_position);
    const uint32_t primary = w.best[w.rng.below(w.best.size())];
    DnaAln& a = w.loci[primary].aln;
    verifier.fill_md(w.read.data(), len, a);

    set_alignment(a, len, full_len, out);
    out.xt = xt_of(a.n_ambiguous, c1 > 1 ? 'R' : 'U');
    out.x0 = c1;
    out.x1 = c2;
    out.write_x1 = c1 <= opt.max_top2;
    // bwa compares the best hit's mismatches (gaps excluded) with D; in damage-aware mode
    // the mismatches that count against D are the non-damage ones (ORACLE.md §2.8).
    const auto counted_mm = [&](const DnaAln& x) { return opt.bwa_compat ? x.diffs.mismatches() : x.diffs.n_mm_other; };
    out.mapq = static_cast<uint8_t>(approx_mapq(c1, c2, counted_mm(a), max_diff));
    // bwa gives a unique hit whose mismatches use up the whole budget D MAPQ 25 (a better locus may lie
    // just beyond the search). Outside --bwa-compat only the non-damage mismatches count against D, so
    // the genuine damaged reads of that class are at 37 here, and what is left at the edge of the budget
    // is mostly spurious: on development data (hg38 step sets, docs/STATUS.md 6.14) none of these reads
    // was placed correctly (8 wrong, 1,466 bacterial). Such a hit gets MAPQ 0 (so, for a mate, no rescue and no
    // insert-size sample); --bwa-compat keeps 25.
    if (!opt.bwa_compat && c1 == 1 && counted_mm(a) == max_diff) out.mapq = 0;
    // Out of --max-work: the loci not verified may include better ones or many more copies.
    if (w.capped) {
        out.mapq = 0;
        out.xt = xt_of(a.n_ambiguous, 'R');
    }
    if (damage_model.positional() && c1 == 1 && c2 > 0 && out.mapq > 0) {
        std::vector<double>& n_by_delta = w.n_by_delta;
        n_by_delta.assign(static_cast<size_t>(scoring.s_mm) + 1, 0.0);
        for (const uint32_t i : w.window) {
            Locus& l = w.loci[i];
            const int sc = opt.non_stop ? l.aln.score
                                        : window_score(w, l, len, max_diff, ry_max_diff, damage, max_score, max_n_diff);
            if (sc == INT_MAX) throw std::logic_error("window locus without a window score");
            const auto delta = static_cast<size_t>(static_cast<int64_t>(sc) - s_best);
            if (delta >= n_by_delta.size()) n_by_delta.resize(delta + 1, 0.0);
            n_by_delta[delta] += l.weight;
        }
        const int cap = positional_mapq_cap(n_by_delta);
        if (cap < out.mapq) out.mapq = static_cast<uint8_t>(std::max(cap, 0));
    }

    ++w.stats.mapped;
    const int all_diffs = a.diffs.mismatches() + a.diffs.n_gapo + (scoring.gape_mode ? a.diffs.n_gape : 0);
    w.stats.beyond_bwa_budget += all_diffs > max_diff;
    out.rule_b_only = all_diffs > max_diff;
    // --dmg-mapq: a primary that only rule (b) accepts is no more certain than the chance that
    // some RY-identical locus passes as well.
    if (opt.dmg_mapq && all_diffs > max_diff && damage.enabled()) {
        const int q = chance_mapq(damage.log10_chance(a.diffs.n_damage, a.diffs.n_damageable));
        if (q < out.mapq) {
            out.mapq = static_cast<uint8_t>(q);
            ++w.stats.dmg_mapq_capped;
        }
    }

    // The reported hits (bwa's .sai occurrences) by score, then position: XA order, and the
    // order in which sampe meets hits at the same position.
    const int64_t n_occ = static_cast<int64_t>(c1) + c2;
    const bool want_xa = !w.capped && opt.max_xa_hits > 0 && n_occ <= static_cast<int64_t>(opt.max_xa_hits) + 1;
    const bool want_hits = !w.capped && mate && n_occ <= opt.max_pair_occ;
    if (want_xa || want_hits) {
        w.xa.assign(w.best.begin(), w.best.end());
        if (!top2b) w.xa.insert(w.xa.end(), w.window.begin(), w.window.end());
        std::sort(w.xa.begin(), w.xa.end(), [&](uint32_t x, uint32_t y) {
            const DnaAln &p = w.loci[x].aln, &q = w.loci[y].aln;
            if (p.score != q.score) return p.score < q.score;
            if (p.tid != q.tid) return p.tid < q.tid;
            return p.pos != q.pos ? p.pos < q.pos : p.reverse < q.reverse;
        });
    }
    // XA (samse -n, spec §4.2/§4.8): every other reported hit when there are at most n+1
    // in total; bwa drops an alternative at the primary's forward position on either strand
    // (both taken before refinement, bwase.c:155-160). Pairs get theirs from sampe_xa().
    if (want_xa && !mate) {
        for (const uint32_t i : w.xa) {
            const DnaAln& alt = w.loci[i].aln;
            if (i == primary || alt.aln_pos == a.aln_pos) continue;
            append_xa(out.xa, ref.seqs()[static_cast<size_t>(alt.tid)], alt, full_len);
        }
    }
    if (!mate) return;

    PairEnd& e = mate->end;
    e.type = c1 > 1 || w.capped ? EndType::Repeat : EndType::Unique;
    e.fpos = static_cast<uint64_t>(a.aln_pos);
    e.tid = a.tid;
    e.reverse = a.reverse;
    e.n_mm = counted_mm(a);
    e.n_gapo = a.diffs.n_gapo;
    e.n_gape = a.diffs.n_gape;
    e.mapq = e.seq = out.mapq;
    // A capped mate counts as too repetitive for sampe's pairing (no hit list).
    mate->n_occ = w.capped ? std::max<int64_t>(n_occ, static_cast<int64_t>(opt.max_pair_occ) + 1) : n_occ;
    mate->ref_shift = a.aln_len - len;
    if (!want_hits) return;
    for (const uint32_t i : w.xa) {
        const Locus& l = w.loci[i];
        const DnaAln& x = l.aln;
        if (i == primary) e.hit = static_cast<int>(mate->hits.size());
        mate->hits.push_back(MateHit{static_cast<uint64_t>(x.aln_pos), x.score, x.tid, x.reverse, counted_mm(x),
                                     x.diffs.n_gapo, x.diffs.n_gape});
        mate->info.push_back(HitInfo{x.pos, x.cigar, xa_nm(x), x.aln_len - len, l.src});
    }
}

// ---------------------------------------------------------------------------------------
// Pairs (bwa sampe, pairing.hpp)
// ---------------------------------------------------------------------------------------

// Pass 2 of a batch (under the pool's lock, in submission order): its insert-size model, from the
// pair state the batches before it left, into job.isize; counted in the job's statistics.
void Engine::Impl::infer_insert_size_of_batch(Job& job) {
    if (!opt.bwa_compat) {
        infer_molecule_lengths_of_batch(job);
        return;
    }
    const size_t n_pairs = job.paired.size();
    std::vector<PairSample> samples(n_pairs);
    for (size_t i = 0; i < n_pairs; ++i) {
        PairSample& s = samples[i];
        for (int j = 0; j < 2; ++j) {
            const PairEnd& e = job.mates[2 * i + static_cast<size_t>(j)].end;
            s.pos[j] = e.fpos;
            s.len[j] = e.len;
            s.mapq[j] = e.mapped() ? e.mapq : 0;
        }
    }
    InsertSizeModel& isize = pairs.model;
    pairs.last = infer_insert_size(samples, opt.ap_prior, ref.l_pac());
    isize = pairs.last.model;
    const InsertSizeEstimate& e = pairs.last;
    if (e.ok) {
        log_info("insert size of %zu pairs: (25, 50, 75) percentiles (%d, %d, %d); %.3f +/- %.3f from %d pairs "
                 "in [%lld, %lld]; maximum insert %lld (%.2f sigma)",
                 n_pairs, e.p25, e.p50, e.p75, isize.avg, isize.std, e.n_used, static_cast<long long>(isize.low),
                 static_cast<long long>(isize.high), static_cast<long long>(isize.high_bayesian), e.sigma);
        pairs.prev = isize;
    } else {
        // as bwa: keep the previous batch's model, if there is one
        if (isize.avg < 0.0 && pairs.prev.avg > 0.0) isize = pairs.prev;
        log_info("insert size of %zu pairs: cannot infer it (%s, %d pairs with both MAPQs >= 20)%s", n_pairs,
                 e.failure.c_str(), e.n_good,
                 isize.avg > 0.0 ? "; using the previous batch's" : "; pairs bounded by --max-insert, no mate rescue");
    }
    if (opt.force_isize) {
        isize.low = isize.high = 0;
        isize.avg = isize.std = -1.0;
    }
    job.isize = isize;
    ++job.stats.isize_batches;
    job.stats.isize_failed += !e.ok;
}

// Pass 2 outside --bwa-compat (DESIGN §7.1): the batch's molecule-length samples join the pool,
// and a batch with pairs gets the model of the pool (every batch so far, this one included).
void Engine::Impl::infer_molecule_lengths_of_batch(Job& job) {
    const auto ull = [](uint64_t v) { return static_cast<unsigned long long>(v); };
    MoleculeLengthPool& pool = pairs.pool;
    const uint64_t merged0 = pool.n_merged, pairs0 = pool.n_pairs;
    for (const size_t i : job.merged) {
        const int64_t len = molecule_length_sample((*job.units)[i], job.results[i]);
        if (len > 0) pool.add(len, true);
    }
    for (const int32_t len : job.extra_lengths) pool.add(len, true);
    // The pairs: both ends MAPQ >= 20, one contig, FR (the forward end first); as infer_isize, the
    // insert is the later start plus its trimmed length minus the earlier start.
    std::vector<std::pair<int64_t, std::pair<int, int>>> good;  // insert, full lengths
    const size_t n_pairs = job.paired.size();
    for (size_t i = 0; i < n_pairs; ++i) {
        const PairEnd& a = job.mates[2 * i].end;
        const PairEnd& b = job.mates[2 * i + 1].end;
        if (!a.mapped() || !b.mapped() || a.mapq < 20 || b.mapq < 20 || a.tid != b.tid || a.reverse == b.reverse)
            continue;
        const PairEnd& fwd = a.reverse ? b : a;
        const PairEnd& rev = a.reverse ? a : b;
        if (rev.fpos < fwd.fpos) continue;
        const int64_t insert = static_cast<int64_t>(rev.fpos - fwd.fpos) + rev.len;
        pool.add(insert, false);
        good.emplace_back(insert, std::make_pair(a.full_len, b.full_len));
    }
    if (n_pairs == 0) return;

    InsertSizeModel& isize = pairs.model;
    isize = InsertSizeModel{};
    InsertSizeEstimate& e = pairs.last;
    e = InsertSizeEstimate{};
    e.n_good = static_cast<int>(good.size());
    auto model = std::make_shared<const MoleculeLengthModel>(pool, opt.ap_prior, ref.l_pac(), opt.proper_quantile);
    e.ok = model->ok() && !opt.force_isize;
    if (model->ok()) {
        // The prior of a chimeric pair for the rescue, as infer_isize: the batch's good pairs
        // beyond their bound.
        int n_ap = 0;
        for (const auto& [insert, lens] : good) n_ap += insert > model->bound(model->threshold(lens.first, lens.second));
        isize.ap_prior = good.empty() ? opt.ap_prior : std::max(.01 * (n_ap + .01) / static_cast<double>(good.size()), opt.ap_prior);
        e.p25 = static_cast<int>(model->percentile(25));
        e.p50 = static_cast<int>(model->percentile(50));
        e.p75 = static_cast<int>(model->percentile(75));
        // The bound of the batch's first pair, for the log.
        const PairEnd& a = job.mates[0].end;
        const PairEnd& b = job.mates[1].end;
        const int64_t t = model->threshold(a.full_len, b.full_len);
        log_info("molecule lengths: %llu samples so far (%llu merged reads, %llu pairs; this batch %llu and %llu): "
                 "(25, 50, 75, 99) percentiles (%lld, %lld, %lld, %lld), longest merged read %d, tail beyond %lld "
                 "decaying by %.4f per bp; %d+%d bp mates: molecules of at least %lld bp, proper up to %lld",
                 ull(model->n()), ull(model->n_merged()), ull(model->n_pairs()), ull(pool.n_merged - merged0),
                 ull(pool.n_pairs - pairs0), static_cast<long long>(model->percentile(25)),
                 static_cast<long long>(model->percentile(50)), static_cast<long long>(model->percentile(75)),
                 static_cast<long long>(model->percentile(99)), model->max_merged(),
                 static_cast<long long>(model->tail_start()), model->tail_rate(), a.full_len, b.full_len,
                 static_cast<long long>(t), static_cast<long long>(model->bound(t)));
        if (!opt.force_isize) isize.lengths = std::move(model);
    } else {
        e.failure = "too few molecule-length samples";
        log_info("molecule lengths: %llu samples so far (%llu merged reads, %llu pairs), fewer than %lld: pairs "
                 "bounded by --max-insert, no mate rescue",
                 ull(pool.n), ull(pool.n_merged), ull(pool.n_pairs), static_cast<long long>(MoleculeLengthModel::kMinSamples));
    }
    e.model = isize;
    if (isize.lengths) pairs.prev = isize;
    job.isize = isize;
    ++job.stats.isize_batches;
    job.stats.isize_failed += !e.ok;
}

// XA of a mate as sampe chooses it (bwape.c:369-388): an end of an unpaired pair whose mate is
// mapped may list up to -N hits (--xa-hits-disc) unless it has more than -N + 1, else -n
// (--xa-hits); none if it has more than that limit + 1. The hit at the end's final position
// (after pairing, before the rescue) is left out.
void Engine::Impl::sampe_xa(const MateState& m, const MateState& mate, int full_len, AlnResult& out) const {
    out.xa.clear();
    const PairEnd& e = m.end;
    int limit = opt.max_xa_hits;
    if (!e.proper && mate.end.mapped())
        limit = m.n_occ - 1 > opt.max_xa_hits_disc ? opt.max_xa_hits : opt.max_xa_hits_disc;
    if (limit <= 0 || m.n_occ > static_cast<int64_t>(limit) + 1) return;
    for (size_t i = 0; i < m.hits.size(); ++i) {
        const MateHit& h = m.hits[i];
        if (h.fpos == e.fpos) continue;
        const HitInfo& x = m.info[i];
        append_xa(out.xa, ref.seqs()[static_cast<size_t>(h.tid)], h.reverse, x.pos, x.cigar, x.xa_nm, full_len);
    }
}

// The alignment of a mate that pairing moved to another of its hits. bwa keeps the single-end
// primary's ref_shift for it (bwape.c:183-192), so with --bwa-compat a gapped hit is refined over
// a span of len + that ref_shift, as bwa_refine_gapped then does.
void Engine::Impl::moved_alignment(Worker& w, const MateState& m, const std::vector<uint8_t>& fwd,
                                   const std::vector<uint8_t>& rc, AlnResult& out) {
    const PairEnd& e = m.end;
    const HitInfo& info = m.info[static_cast<size_t>(e.hit)];
    const int len = e.len, full_len = e.full_len;
    DnaAln& a = w.realn;
    if (!verifier.verify(fwd.data(), len, info.src.sa, info.src.n_ins, info.src.n_del, info.src.gapped, m.max_diff,
                         m.ry_max_diff, m.damage, a))
        throw std::logic_error("Engine: a verified hit failed re-verification");
    verifier.fill_md(fwd.data(), len, a);
    if (opt.bwa_compat && a.diffs.n_gapo > 0 && info.ref_shift != m.ref_shift) {
        const int64_t rlen = len + m.ref_shift;
        const int64_t beg = a.aln_pos;
        if (rlen > 0 && ref.within_one_contig(beg, rlen)) {
            w.ref_window.resize(static_cast<size_t>(rlen));
            ref.fetch(beg, beg + rlen, w.ref_window.data());
            const uint8_t* q = a.reverse ? rc.data() : fwd.data();
            int64_t shift = 0;
            a.cigar = refine_gapped_like_bwa(q, len, w.ref_window.data(), static_cast<int>(rlen), shift);
            a.fwd_pos = beg + shift;
            a.pos = a.fwd_pos - ref.offset(a.tid);
            a.ref_len = bam_cigar2rlen(static_cast<int>(a.cigar.size()), a.cigar.data());
            compute_md_nm(a.cigar, q, len, w.ref_window.data() + shift, a.md, a.nm);
            a.n_ambiguous = ref.count_ambiguous(a.fwd_pos, a.ref_len);
        }
    }
    set_alignment(a, len, full_len, out);  // X0/X1 stay the single-end counts, as in bwa
    out.rule_b_only = !accept_rule_a(a.diffs, m.max_diff, scoring);
    out.xt = xt_of(a.n_ambiguous, out.x0 > 1 ? 'R' : 'U');
}

// A mate placed by the Smith-Waterman rescue: XT:A:M, no X0/X1 (bwa_print_sam1).
void Engine::Impl::rescue_alignment(Worker& w, const SwAln& sw, int32_t tid, bool reverse,
                                    const std::vector<uint8_t>& seq, int len, int full_len, AlnResult& out) {
    const auto fpos = static_cast<int64_t>(sw.fpos);
    const int64_t rlen = bam_cigar2rlen(static_cast<int>(sw.cigar.size()), sw.cigar.data());
    w.ref_window.resize(static_cast<size_t>(rlen));
    ref.fetch(fpos, fpos + rlen, w.ref_window.data());
    // Counts over the aligned part (the soft clips excluded).
    std::vector<uint32_t> core;
    int head = 0;
    for (size_t i = 0; i < sw.cigar.size(); ++i) {
        const uint32_t c = sw.cigar[i];
        if (bam_cigar_op(c) == BAM_CSOFT_CLIP) {
            if (i == 0) head = static_cast<int>(bam_cigar_oplen(c));
        } else {
            core.push_back(c);
        }
    }
    const int core_len = static_cast<int>(bam_cigar2qlen(static_cast<int>(core.size()), core.data()));
    const DiffCounts d = count_aligned(core, seq.data() + head, core_len, w.ref_window.data());

    out.mapped = true;
    out.tid = tid;
    out.pos = fpos - ref.offset(tid);
    out.reverse = reverse;
    out.cigar = sw.cigar;
    add_trim_clip(out.cigar, len, full_len, reverse);
    compute_md_nm(sw.cigar, seq.data(), len, w.ref_window.data(), out.md, out.nm);
    out.xm = sw.n_mm;  // bwa counts base-vs-base mismatches only
    out.xo = sw.n_gapo;
    out.xg = sw.n_gapo + sw.n_gape;
    out.n_damage = d.n_damage;
    out.n_damageable = d.n_damageable;
    out.rule_b_only = false;  // the rescue has its own scores (XT:M), not rules (a)/(b)
    const int64_t n_amb = ref.count_ambiguous(fpos, rlen);
    out.xn = static_cast<int>(std::min<int64_t>(n_amb, INT_MAX));
    out.xt = xt_of(n_amb, 'M');
    out.x0 = out.x1 = 0;
    out.write_x0 = out.write_x1 = false;
}

// pairing() + XA (bwa_cal_pac_pos_pe), then the mate rescue (bwa_paired_sw) of one pair; finally
// the SAM fields of the ends that pairing or the rescue changed, MAPQ, SM and AM.
void Engine::Impl::pair_unit(Worker& w, const ReadUnit& u, MateState* m, const InsertSizeModel& isize, UnitResult& res) {
    ++w.stats.pairs;
    PairEnd e[2] = {m[0].end, m[1].end};
    const int se_hit[2] = {e[0].hit, e[1].hit};
    const bool both_mapped = e[0].mapped() && e[1].mapped();
    const bool too_many = m[0].n_occ > opt.max_pair_occ || m[1].n_occ > opt.max_pair_occ;
    if (both_mapped && !too_many) {
        PairParams pp;
        pp.max_insert = opt.max_insert;
        pp.s_mm = scoring.s_mm;
        const int moved = pair_ends(e, m[0].hits, m[1].hits, isize, pp);
        if (moved > 0) w.stats.moved += static_cast<uint64_t>(moved);
    }
    AlnResult* out[2] = {&res.r1, &res.r2};
    const Read* reads[2] = {&u.r1, &u.r2};
    m[0].end = e[0];
    m[1].end = e[1];
    // bwa skips both ends' XA when either end has more than -o occurrences (bwape.c:331)
    for (int j = 0; j < 2; ++j)
        if (e[j].mapped() && !(both_mapped && too_many)) sampe_xa(m[j], m[1 - j], e[j].full_len, *out[j]);

    // Mate rescue: an unpaired pair with one end of MAPQ >= 17 (SW_MIN_MAPQ).
    int fixed = -1;
    SwAln sw_fixed;
    if (opt.mate_sw && (isize.avg >= 0.0 || isize.lengths) && (e[0].mapq >= 17 || e[1].mapq >= 17) && !e[0].proper) {
        const bool singleton = !e[0].mapped() || !e[1].mapped();
        ++(singleton ? w.stats.sw_singletons : w.stats.sw_discordant);
        RescueTry tries[2];
        for (int k = 0; k < 2; ++k) {
            const PairEnd& anchor = e[1 - k];
            if (!anchor.mapped()) continue;
            const int len = e[k].len;
            const int64_t contig_beg = ref.offset(anchor.tid);
            const int64_t contig_end = contig_beg + ref.seqs()[static_cast<size_t>(anchor.tid)].length;
            int64_t beg = 0, end = 0;
            if (isize.lengths) rescue_window(anchor, e[k], *isize.lengths, contig_beg, contig_end, beg, end);
            else rescue_window(anchor, len, isize, contig_beg, contig_end, beg, end);
            const int64_t reglen = end - beg;
            if (reglen < 20 || ref.l_pac() - beg < len) continue;  // bwa_sw_core's window checks
            w.ref_window.resize(static_cast<size_t>(reglen));
            ref.fetch(beg, end, w.ref_window.data());
            encode_read(*reads[k], len, w.mate_fwd, w.mate_rc);
            // a forward anchor has its mate downstream on the reverse strand
            const std::vector<uint8_t>& seq = anchor.reverse ? w.mate_fwd : w.mate_rc;
            RescueTry& t = tries[k];
            if (!sw_align_mate(seq.data(), len, w.ref_window.data(), static_cast<int>(reglen), sw_matrix, t.aln)) continue;
            t.aln.fpos += static_cast<uint64_t>(beg);
            t.found = true;
            if (e[k].mapped()) {
                const int new_mm = opt.bwa_compat ? t.aln.n_mm : t.aln.n_mm - t.aln.n_damage;
                t.found = keep_rescue(e[k].n_mm, e[k].n_gapo, e[k].n_gape, new_mm, t.aln, isize.ap_prior, ref.l_pac(),
                                      t.mq_adjust);
            }
        }
        fixed = resolve_rescue(e, tries, opt.bwa_compat);
        if (fixed >= 0) {
            ++(singleton ? w.stats.sw_singletons_mated : w.stats.sw_discordant_fixed);
            sw_fixed = std::move(tries[fixed].aln);
        }
    }

    for (int j = 0; j < 2; ++j) {
        const PairEnd& x = e[j];
        AlnResult& o = *out[j];
        if (j == fixed) {
            encode_read(*reads[j], x.len, w.mate_fwd, w.mate_rc);
            rescue_alignment(w, sw_fixed, x.tid, x.reverse, x.reverse ? w.mate_rc : w.mate_fwd, x.len, x.full_len, o);
        } else if (x.mapped() && x.hit != se_hit[j]) {
            encode_read(*reads[j], x.len, w.mate_fwd, w.mate_rc);
            moved_alignment(w, m[j], w.mate_fwd, w.mate_rc, o);
        }
        if (!o.mapped) continue;
        o.mapq = static_cast<uint8_t>(x.mapq);
        o.sm = x.seq;
        o.am = e[1 - j].mapped() ? std::min(x.seq, e[1 - j].seq) : 0;
    }
    res.pair.proper = e[0].proper && e[1].proper && res.r1.mapped && res.r2.mapped;
    w.stats.proper += res.pair.proper;
}

// ---------------------------------------------------------------------------------------
// Engine
// ---------------------------------------------------------------------------------------

Engine::Engine(const std::string& prefix, const AlnOptions& opt) : impl_(std::make_unique<Impl>(prefix, opt)) {}

Engine::~Engine() = default;

const std::vector<RefSeq>& Engine::references() const { return impl_->ref.seqs(); }

AlnResult Engine::align_read(const Read& read) {
    AlnResult r;
    impl_->align_read(impl_->worker(0), read, r);
    return r;
}

void Engine::count_statistics(bool on) { impl_->count_stats = on; }

void Engine::align_batch(const std::vector<ReadUnit>& units, std::vector<UnitResult>& results) {
    Impl& im = *impl_;
    if (pending() != 0) throw std::logic_error("Engine::align_batch: a submitted batch is pending");
    im.enqueue(im.new_job(&units));
    results = std::move(im.take_front()->results);
}

void Engine::submit(std::vector<ReadUnit>& units) {
    Impl& im = *impl_;
    std::vector<ReadUnit> owned = std::move(units);
    units.clear();
    std::unique_ptr<Impl::Job> job = im.new_job(&owned);
    job->owned = std::move(owned);  // the vector's buffer moves with it: job->units stays valid
    job->units = &job->owned;
    im.enqueue(std::move(job));
}

void Engine::collect(std::vector<ReadUnit>& units, std::vector<UnitResult>& results) {
    std::unique_ptr<Impl::Job> job = impl_->take_front();
    units = std::move(job->owned);
    results = std::move(job->results);
}

size_t Engine::pending() const {
    const std::lock_guard<std::mutex> lock(impl_->mutex);
    return impl_->jobs.size();
}

void Engine::cancel_pending() {
    Impl& im = *impl_;
    {
        const std::lock_guard<std::mutex> lock(im.mutex);
        // The pair state as before the first of them inferred its model (the later ones inferred
        // theirs after it, in submission order).
        bool restored = false;
        for (const auto& j : im.jobs) {
            if (j->cancelled) continue;
            if (j->inferred && !restored) {
                im.pairs = j->before;
                restored = true;
            }
            im.cancel(*j);
        }
    }
    im.work_cv.notify_all();
}

size_t Engine::speculative_batches() const { return impl_->opt.n_threads > 1 ? kSpeculativeBatches : 0; }

InsertSizeEstimate Engine::last_insert_size() const { return impl_->pairs.last; }

void Engine::add_molecule_lengths(std::vector<int32_t> lengths) {
    Impl& im = *impl_;
    if (im.opt.bwa_compat) return;
    im.pending_lengths.insert(im.pending_lengths.end(), lengths.begin(), lengths.end());
}

int64_t molecule_length_sample(const ReadUnit& unit, const UnitResult& result) {
    const AlnResult& r = result.r1;
    if (unit.paired || unit.r1.kind != ReadKind::Merged || !r.mapped || r.mapq < 20) return -1;
    if (r.cigar.empty()) return static_cast<int64_t>(unit.r1.length());
    int64_t span = 0;  // reference span, plus the soft-clipped ends (-q trimming)
    for (const uint32_t c : r.cigar) {
        const uint32_t op = bam_cigar_op(c);
        if (op == BAM_CSOFT_CLIP || (bam_cigar_type(op) & 2)) span += bam_cigar_oplen(c);
    }
    return span;
}

EngineStats Engine::stats() const {
    EngineStats total = impl_->totals;
    for (const auto& w : impl_->workers) total += w->stats;  // align_read's
    return total;
}

void Engine::log_summary() const {
    const EngineStats s = stats();
    const auto ull = [](uint64_t v) { return static_cast<unsigned long long>(v); };
    log_info("aligned %llu reads: %llu mapped (%.2f%%), %llu of them only through the damage rule",
             ull(s.reads), ull(s.mapped), s.reads ? 100.0 * static_cast<double>(s.mapped) / static_cast<double>(s.reads) : 0.0,
             ull(s.beyond_bwa_budget));
    log_info("search: %llu entries expanded (%llu single rows continued on the text), %llu candidate positions verified",
             ull(s.popped), ull(s.located), ull(s.verified));
    if (s.window_queries) log_debug("%llu window queries (loci outside the window by their differences alone)", ull(s.window_queries));
    if (s.scheme)
        log_info("seed search (--search): %llu reads (%llu with backtracking)", ull(s.scheme), ull(s.reads - s.scheme));
    log_info("thread time: search %.2f s, locate + verify %.2f s", 1e-9 * static_cast<double>(s.search_ns),
             1e-9 * static_cast<double>(s.verify_ns));
    if (impl_->opt.hi_rows > 0)
        log_info("row mode (--hi-rows %d): %llu entries with row sets, %llu dropped with no row left, %llu candidate "
                 "rows filtered out before locating",
                 impl_->opt.hi_rows, ull(s.row_pops), ull(s.row_dead), ull(s.rows_filtered));
    if (s.trimmed) log_info("%llu reads trimmed by -q %d", ull(s.trimmed), impl_->opt.trim_qual);
    const AlnOptions& o = impl_->opt;
    if (o.ry_max_diff >= 0)
        log_info("RY search budget: --ry-maxdiff %d (at most bwa's); %llu reads searched below bwa's budget",
                 o.ry_max_diff, ull(s.ry_below_d));
    else if (o.ry_err >= 0.0 || !o.bwa_compat)
        log_info("RY search budget: bwa_cal_maxdiff(len, %g, -n) (--ry-err; at most bwa's); %llu reads searched "
                 "below bwa's budget",
                 o.ry_err >= 0.0 ? o.ry_err : AlnOptions::kDefaultRyErr, ull(s.ry_below_d));
    if (s.too_many_n) log_info("%llu reads had more Ns than their difference budget", ull(s.too_many_n));
    if (!o.bwa_compat && (o.dmg_fnr > 0.0 || o.dmg_min_len > 0 || o.dmg_min_info > 0 || o.dmg_alpha > 0.0 || o.dmg_mapq))
        log_info("damage rule (b): --dmg-fnr %g --dmg-min-len %d --dmg-min-info %d --dmg-alpha %g%s; %llu MAPQs lowered",
                 rule_b_fnr(o), o.dmg_min_len,
                 o.dmg_min_info, o.dmg_alpha, o.dmg_mapq ? " --dmg-mapq" : "", ull(s.dmg_mapq_capped));
    if (impl_->damage_model.positional())
        log_info("positional damage model: rate floor + (%g - floor) * (1 - %g)^dist, floor %g, %s library",
                 o.damage, o.damage_decay, o.damage_floor, o.ss_library ? "single-stranded" : "double-stranded");
    if (s.aborted)
        log_warning("%llu searches stopped at the queue limit (-m %d; seed search: %llu nodes per entry); their hits "
                    "may be incomplete",
                    ull(s.aborted), impl_->opt.max_entries, ull(SchemeSearcher<RyIndex>::kNodesPerEntry));
    if (s.early_stops)
        log_info("%llu reads stopped verifying once their MAPQ was settled at 0 (X0/X1 are lower bounds; "
                 "--full-counts verifies every candidate)",
                 ull(s.early_stops));
    if (s.capped)
        log_info("%llu reads ran out of --max-work (%lld units): %llu reported at their best locus so far with MAPQ 0, "
                 "%llu unmapped",
                 ull(s.capped), static_cast<long long>(impl_->max_work), ull(s.capped_mapped), ull(s.capped - s.capped_mapped));
    if (s.sampled)
        log_info("%llu reads had more than %d candidate positions (--max-verify): sampled, X0/X1 estimated",
                 ull(s.sampled), impl_->opt.max_verify);
    if (s.pairs) {
        log_info("%llu pairs: %llu proper, %llu ends moved to their best pair; insert size inferred in %llu of %llu batches",
                 ull(s.pairs), ull(s.proper), ull(s.moved), ull(s.isize_batches - s.isize_failed), ull(s.isize_batches));
        log_info("mate rescue: %llu of %llu singletons mated (MAPQ >= 17), %llu of %llu discordant pairs fixed",
                 ull(s.sw_singletons_mated), ull(s.sw_singletons), ull(s.sw_discordant_fixed), ull(s.sw_discordant));
    }
    // The pool's utilisation: thread time in chunks (cancelled work included) over its threads' wall
    // time from the first batch submitted to the last collected (the time its threads could work).
    const Impl& im = *impl_;
    if (!im.threads.empty() && im.last_collect > im.first_submit) {
        const double wall = std::chrono::duration<double>(im.last_collect - im.first_submit).count();
        const double n = static_cast<double>(im.threads.size());
        log_info("worker threads: %zu, busy %.1f%% of the %.2f s from the first batch to the last", im.threads.size(),
                 100.0 * 1e-9 * static_cast<double>(im.busy_ns) / (n * wall), wall);
    }
}

void Engine::restart_with_damage(double delta_end, double decay, double floor, bool keep_statistics) {
    Impl& im = *impl_;
    if (pending() != 0) throw std::logic_error("Engine::restart_with_damage: a submitted batch is pending");
    if (im.opt.bwa_compat) fail("--damage auto cannot be combined with --bwa-compat");
    if (!(delta_end >= 0.0 && delta_end < 1.0)) fail("damage rate %g is not in [0, 1)", delta_end);
    if (!(decay >= 0.0 && decay <= 1.0)) fail("damage decay %g is not in [0, 1]", decay);
    if (decay > 0.0 && !(floor >= 0.0 && floor < 1.0)) fail("damage floor %g is not in [0, 1)", floor);
    // Everything Impl's constructor derives from opt.damage, opt.damage_decay and opt.damage_floor,
    // in the same order. The constant model leaves the floor as it is (it does not use it).
    im.opt.damage = delta_end;
    im.opt.damage_decay = decay;
    if (decay > 0.0) im.opt.damage_floor = floor;
    im.scoring = ScoringParams::from_options(im.opt);
    im.verifier.set_params(verify_params(im.opt, im.scoring));
    im.budget = DamageBudget(im.opt.damage, rule_b_fnr(im.opt), 512);
    im.damage_model = DamageModel::from_options(im.opt, im.scoring);
    im.sw_matrix = rescue_score_matrix(static_cast<int>(std::lround(3.0 * im.scoring.s_dmg / std::max(1, im.scoring.s_mm))));
    // The search parameters do not depend on the damage model (search_params), so the workers'
    // searchers stay valid; their statistics (unless kept) and the pair state start over.
    if (!keep_statistics) {
        im.totals = EngineStats{};
        for (auto& w : im.workers) w->stats = EngineStats{};
    }
    im.pairs = Impl::PairState{};
}

void Aligner::restart_with_damage(double, double, double, bool) {
    throw std::logic_error("this aligner cannot change its damage model");
}

void Aligner::submit(std::vector<ReadUnit>& units) {
    std::vector<UnitResult> results;
    align_batch(units, results);
    done_.emplace_back(std::move(units), std::move(results));
    units.clear();
}

void Aligner::collect(std::vector<ReadUnit>& units, std::vector<UnitResult>& results) {
    if (done_.empty()) throw std::logic_error("Aligner::collect: no batch to collect");
    units = std::move(done_.front().first);
    results = std::move(done_.front().second);
    done_.pop_front();
}

void Aligner::cancel_pending() {
    if (!done_.empty()) throw std::logic_error("Aligner::cancel_pending: the batches are aligned already");
}

std::unique_ptr<Aligner> make_aligner(const std::string& prefix, const AlnOptions& opt) {
    return std::make_unique<Engine>(prefix, opt);
}

}  // namespace brewery


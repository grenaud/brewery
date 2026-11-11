// BreWeRY oracle: exact reference aligner for small genomes (docs/ORACLE.md).
//
//   oracle [options] <ref.fa | bwa prefix> <reads.fq[.gz] | -> > out.tsv

#include <getopt.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <thread>
#include <vector>

#include "band_dp.hpp"
#include "brute.hpp"
#include "common.hpp"
#include "filter.hpp"
#include "io.hpp"
#include "report.hpp"

namespace oracle {
namespace {

enum class Engine { kDp, kBrute };

struct Options {
    Params p;
    ReportOptions ro;
    Engine engine = Engine::kDp;
    bool no_filter = false;
    bool force_fasta = false;
    bool stats = false;
    bool junctions = false;
    int threads = 1;
    int min_piece = 6;   ///< below this RY piece length the whole reference is scanned instead
    std::string ref, reads;
};

struct Stats {
    uint64_t reads = 0, aligned = 0, windows = 0, myers_cols = 0, bands = 0, band_diags = 0, cells = 0,
             labels = 0, spans = 0, full_scans = 0;
    void add(const Stats& o) {
        reads += o.reads; aligned += o.aligned; windows += o.windows; myers_cols += o.myers_cols;
        bands += o.bands; band_diags += o.band_diags; cells += o.cells; labels += o.labels;
        spans += o.spans; full_scans += o.full_scans;
    }
};

using Interval = std::pair<int32_t, int32_t>;

void merge_intervals(std::vector<Interval>& v) {
    if (v.empty()) return;
    std::sort(v.begin(), v.end());
    size_t k = 0;
    for (size_t i = 1; i < v.size(); ++i) {
        if (v[i].first <= v[k].second + 1) v[k].second = std::max(v[k].second, v[i].second);
        else v[++k] = v[i];
    }
    v.resize(k + 1);
}

class Worker {
public:
    Worker(const Options& opt, const Reference& ref, const std::vector<Text>& texts, const RyIndex* idx)
        : opt_(opt), p_(opt.p), ref_(ref), texts_(texts), idx_(idx), cols_(opt.p.bwa_compat), true_cols_(false) {}

    std::string process(const ReadRec& r) {
        ++st_.reads;
        const int L = static_cast<int>(r.seq.size());
        if (L == 0) return report_unaligned(r.name, 0, 0, "empty", opt_.ro);
        const int D = p_.max_diff_for(L);
        if (L > kMaxReadLen || (p_.positional() && L > kMaxPositionalLen))
            return report_unaligned(r.name, L, D, "too_long", opt_.ro);
        ReadCtx rc;
        rc.seq = r.seq.data();
        rc.L = L;
        rc.D = D;
        rc.G = p_.max_gap_len(D);
        rc.K = p_.ry_max_diff_for(L, D);
        rc.ry = rc.K < D;
        rc.n_N = static_cast<int>(std::count(r.seq.begin(), r.seq.end(), kN));
        // bwtgap.c:121-127; an N is also an RY difference (P5).
        if (rc.n_N > rc.K) return report_unaligned(r.name, L, D, "many_n", opt_.ro);
        ++st_.aligned;
        if (opt_.engine == Engine::kBrute) {
            BruteResult br = brute_force(rc, p_, cols_, texts_);
            st_.spans += br.spans.size();
            OpsFn ops = [&](size_t i, const Label& lab) {
                for (size_t k = 0; k < br.spans[i].labels.size(); ++k)
                    if (br.spans[i].labels[k] == lab) return br.ops[i][k];
                throw std::logic_error("oracle: brute-force label lookup");
            };
            return report_read(r.name, rc, p_, true_cols_, ref_, texts_, br.spans, ops, opt_.ro);
        }
        return process_dp(r, rc);
    }

    const Stats& stats() const { return st_; }

private:
    std::string process_dp(const ReadRec& r, const ReadCtx& rc) {
        const int L = rc.L, D = rc.D, G = rc.G;
        const size_t nt = texts_.size();
        std::vector<std::vector<Interval>> wins(nt);
        const int P = std::min(D, rc.K) + 1;
        const bool full = opt_.no_filter || L / P < opt_.min_piece;
        if (full) {
            ++st_.full_scans;
            for (size_t t = 0; t < nt; ++t) wins[t].push_back({0, static_cast<int32_t>(texts_[t].seq.size())});
        } else {
            // Pigeonhole: an admissible alignment has at most min(D, K) RY differences
            // (transversions, read Ns and gap bases; transitions vanish in RY), each touching at
            // most one of the min(D, K)+1 pieces, so one piece matches exactly in RY. Its
            // diagonal is within G of every cell of the alignment.
            ry_.resize(static_cast<size_t>(L));
            for (int i = 0; i < L; ++i) ry_[static_cast<size_t>(i)] = rc.seq[i] & 1;
            for (int k = 0; k < P; ++k) {
                const int a = k * L / P, b = (k + 1) * L / P;
                if (std::any_of(rc.seq + a, rc.seq + b, [](uint8_t c) { return c == kN; })) continue;
                idx_->find(ry_.data() + a, b - a, [&](int t, int32_t x) {
                    const int32_t n = static_cast<int32_t>(texts_[static_cast<size_t>(t)].seq.size());
                    const int32_t diag = x - a;
                    const int32_t lo = std::max<int32_t>(0, diag - G), hi = std::min<int32_t>(n, diag + L + G);
                    if (lo < hi) wins[static_cast<size_t>(t)].push_back({lo, hi - 1});
                });
            }
            for (auto& w : wins) {
                merge_intervals(w);
                for (auto& iv : w) ++iv.second;  // back to half-open
            }
        }

        myers_.set_pattern(rc.seq, L, p_.bwa_compat);
        std::vector<Span> spans;
        std::vector<size_t> span_dp;
        size_t ndp = 0;
        for (size_t t = 0; t < nt; ++t) {
            const Text& tx = texts_[t];
            bands_.clear();
            for (const Interval& w : wins[t]) {
                ++st_.windows;
                st_.myers_cols += static_cast<uint64_t>(w.second - w.first);
                // ED(e) is a lower bound on n_other of any alignment ending at e; every
                // alignment ending at e lies within G diagonals of e - L.
                myers_.scan(tx.seq.data(), w.first, w.second, [&](int32_t e, int ed) {
                    if (ed <= D) bands_.push_back({e - L - G, e - L + G});
                });
            }
            merge_intervals(bands_);
            for (const Interval& b : bands_) {
                if (ndp == dps_.size()) dps_.push_back(std::make_unique<BandDP>(p_, cols_));
                BandDP& dp = *dps_[ndp];
                dp.run(rc, tx.seq.data(), static_cast<int32_t>(tx.seq.size()), b.first, b.second);
                const size_t before = spans.size();
                dp.collect(static_cast<int>(t), spans);
                ++st_.bands;
                st_.band_diags += static_cast<uint64_t>(b.second - b.first + 1);
                st_.cells += dp.n_cells();
                st_.labels += dp.n_labels();
                if (spans.size() > before) {
                    span_dp.resize(spans.size(), ndp);
                    ++ndp;  // keep this DP for tracebacks
                }
            }
        }
        st_.spans += spans.size();
        OpsFn ops = [&](size_t i, const Label& lab) {
            const Span& sp = spans[i];
            return dps_[span_dp[i]]->traceback(sp.e, lab, texts_[static_cast<size_t>(sp.text)].reverse);
        };
        return report_read(r.name, rc, p_, true_cols_, ref_, texts_, spans, ops, opt_.ro);
    }

    const Options& opt_;
    const Params& p_;
    const Reference& ref_;
    const std::vector<Text>& texts_;
    const RyIndex* idx_;
    ColTable cols_, true_cols_;
    Myers myers_;
    std::vector<std::unique_ptr<BandDP>> dps_;
    std::vector<uint8_t> ry_;
    std::vector<Interval> bands_;
    Stats st_;
};

[[noreturn]] void usage(int status) {
    std::fprintf(status ? stderr : stdout,
        "Usage: oracle [options] <ref.fa | bwa index prefix> <reads.fq[.gz] | reads.fa | ->  > out.tsv\n"
        "\n"
        "Exact reference aligner for small genomes (docs/ORACLE.md). bwa aln option letters:\n"
        "  -n NUM     max #diff (int) or missing prob under 0.02 err rate (float) [0.04]\n"
        "  -o INT     maximum number of gap opens [1]\n"
        "  -e INT     only -1/0 (GAPE mode); see --max-gape [-1]\n"
        "  -i INT     do not put an indel within INT bp towards the ends (>= 2) [5]\n"
        "  -l INT     seed length; the seed rule is not implemented, so INT must be >= %d\n"
        "  -M INT     mismatch penalty [3]\n"
        "  -O INT     gap open penalty [11]\n"
        "  -E INT     gap extension penalty [4]\n"
        "  -R INT     stop reporting suboptimal hits if there are > INT best hits [30]\n"
        "  -N         non-iterative mode: every accepted locus is in the window\n"
        "  -t INT     threads [1]\n"
        "BreWeRY:\n"
        "  --damage F       constant C->T / G->A probability [0.3]\n"
        "  --bwa-compat     damage scored and budgeted as a mismatch, rule (b) off\n"
        "  --dmg-fnr F      threshold of rule (b) [the -n fraction, or 0.04]\n"
        "  --damage-decay F positional model: rate floor + (damage - floor) * (1 - F)^dist from the\n"
        "                   molecule ends (reads up to %d bp); 0 = constant [0]\n"
        "  --damage-floor F rate the positional model decays towards [0.01]\n"
        "  --ss-library     single-stranded library (C->T at both ends, no G->A excess)\n"
        "  --read-type T    both|mate1|mate2: molecule ends the reads cover [both]\n"
        "  --max-gape INT   maximum gap extensions (GAPE mode) [6]\n"
        "  --ry-err F       RY budget K = bwa_cal_maxdiff(L, F, -n threshold), at most D [%g;\n"
        "                   --bwa-compat: none]\n"
        "  --ry-maxdiff INT fixed RY budget K (overrides --ry-err), at most D\n"
        "Output and engine:\n"
        "  --window         add a column with every span in the reporting window\n"
        "  --max-print INT  cap on loci/spans printed per read [200]\n"
        "  --engine dp|brute  brute = exhaustive enumeration, tiny references only [dp]\n"
        "  --no-filter      skip the RY pigeonhole filter (scan the whole reference)\n"
        "  --min-piece INT  shortest RY pigeonhole piece; shorter pieces -> whole-reference scan [6]\n"
        "  --fasta          read the FASTA even if a bwa index (.pac/.ann) exists\n"
        "  --junctions      also align across contig boundaries and the F|rc(F) junction of bwa's\n"
        "                   concatenated text, and flag them (junction=SIDES:S); diagnostic only\n"
        "  --stats          print work counters to stderr\n",
        kMaxReadLen, kMaxPositionalLen, Params::kDefaultRyErr);
    std::exit(status);
}

int parse_int(const char* s, const char* what) {
    char* end = nullptr;
    const long v = std::strtol(s, &end, 10);
    if (!*s || *end) fail("%s: expected an integer, got '%s'", what, s);
    return static_cast<int>(v);
}

double parse_double(const char* s, const char* what) {
    char* end = nullptr;
    const double v = std::strtod(s, &end);
    if (!*s || *end) fail("%s: expected a number, got '%s'", what, s);
    return v;
}

Options parse_args(int argc, char** argv) {
    Options o;
    enum { kDamage = 1000, kCompat, kDmgFnr, kMaxGape, kWindow, kMaxPrint, kEngine, kNoFilter, kFasta, kStats, kMinPiece, kJunctions, kRyErr, kRyMaxDiff, kDecay, kFloor, kSs, kReadType };
    static const option longopts[] = {
        {"damage", required_argument, nullptr, kDamage},  {"bwa-compat", no_argument, nullptr, kCompat},
        {"dmg-fnr", required_argument, nullptr, kDmgFnr}, {"max-gape", required_argument, nullptr, kMaxGape},
        {"window", no_argument, nullptr, kWindow},        {"max-print", required_argument, nullptr, kMaxPrint},
        {"engine", required_argument, nullptr, kEngine},  {"no-filter", no_argument, nullptr, kNoFilter},
        {"fasta", no_argument, nullptr, kFasta},          {"stats", no_argument, nullptr, kStats},
        {"min-piece", required_argument, nullptr, kMinPiece}, {"junctions", no_argument, nullptr, kJunctions},
        {"ry-err", required_argument, nullptr, kRyErr},   {"ry-maxdiff", required_argument, nullptr, kRyMaxDiff},
        {"damage-decay", required_argument, nullptr, kDecay}, {"damage-floor", required_argument, nullptr, kFloor},
        {"ss-library", no_argument, nullptr, kSs},        {"read-type", required_argument, nullptr, kReadType},
        {"help", no_argument, nullptr, 'h'},
        {nullptr, 0, nullptr, 0}};
    int c;
    while ((c = getopt_long(argc, argv, "n:o:e:i:l:M:O:E:R:Nt:h", longopts, nullptr)) != -1) {
        switch (c) {
        case 'n':
            if (std::strchr(optarg, '.')) {
                o.p.fnr = static_cast<float>(parse_double(optarg, "-n"));
                o.p.max_diff = -1;
            } else {
                o.p.max_diff = parse_int(optarg, "-n");
                o.p.fnr = -1.0f;
            }
            break;
        case 'o': o.p.max_gapo = parse_int(optarg, "-o"); break;
        case 'e':
            if (parse_int(optarg, "-e") > 0) fail("-e > 0 (non-GAPE mode) is not supported; use --max-gape");
            break;
        case 'i': o.p.indel_end_skip = parse_int(optarg, "-i"); break;
        case 'l':
            if (parse_int(optarg, "-l") < kMaxReadLen) fail("-l: the seed rule is not implemented; use -l >= %d", kMaxReadLen);
            break;
        case 'M': o.p.s_mm = parse_int(optarg, "-M"); break;
        case 'O': o.p.s_gapo = parse_int(optarg, "-O"); break;
        case 'E': o.p.s_gape = parse_int(optarg, "-E"); break;
        case 'R': o.p.max_top2 = parse_int(optarg, "-R"); break;
        case 'N': o.p.non_stop = true; break;
        case 't': o.threads = std::max(1, parse_int(optarg, "-t")); break;
        case kDamage: o.p.damage = parse_double(optarg, "--damage"); break;
        case kCompat: o.p.bwa_compat = true; break;
        case kDecay: o.p.damage_decay = parse_double(optarg, "--damage-decay"); break;
        case kFloor: o.p.damage_floor = parse_double(optarg, "--damage-floor"); break;
        case kSs: o.p.ss_library = true; break;
        case kReadType:
            if (!std::strcmp(optarg, "both")) o.p.read_type = 0;
            else if (!std::strcmp(optarg, "mate1")) o.p.read_type = 1;
            else if (!std::strcmp(optarg, "mate2")) o.p.read_type = 2;
            else fail("--read-type: expected both, mate1 or mate2");
            break;
        case kDmgFnr: o.p.dmg_fnr = parse_double(optarg, "--dmg-fnr"); break;
        case kMaxGape: o.p.max_gape = parse_int(optarg, "--max-gape"); break;
        case kRyErr:
            o.p.ry_err = parse_double(optarg, "--ry-err");
            if (!(o.p.ry_err > 0 && o.p.ry_err < 1)) fail("--ry-err must be in (0, 1)");
            break;
        case kRyMaxDiff:
            o.p.ry_max_diff = parse_int(optarg, "--ry-maxdiff");
            if (o.p.ry_max_diff < 0) fail("--ry-maxdiff must be >= 0");
            break;
        case kWindow: o.ro.window = true; break;
        case kMaxPrint: o.ro.max_print = std::max(1, parse_int(optarg, "--max-print")); break;
        case kEngine:
            if (!std::strcmp(optarg, "dp")) o.engine = Engine::kDp;
            else if (!std::strcmp(optarg, "brute")) o.engine = Engine::kBrute;
            else fail("--engine: expected dp or brute");
            break;
        case kNoFilter: o.no_filter = true; break;
        case kFasta: o.force_fasta = true; break;
        case kStats: o.stats = true; break;
        case kJunctions: o.junctions = true; break;
        case kMinPiece: o.min_piece = std::max(1, parse_int(optarg, "--min-piece")); break;
        case 'h': usage(0);
        default: usage(1);
        }
    }
    if (argc - optind != 2) usage(1);
    o.ref = argv[optind];
    o.reads = argv[optind + 1];
    if (o.p.fnr <= 0 && o.p.max_diff < 0) fail("-n: expected a fraction or a non-negative integer");
    o.p.finalize();
    if (!(o.p.dmg_fnr > 0)) fail("--dmg-fnr must be > 0");
    return o;
}

int run(int argc, char** argv) {
    const Options opt = parse_args(argc, argv);
    const auto t0 = std::chrono::steady_clock::now();
    const Reference ref = load_reference(opt.ref, opt.force_fasta);
    std::vector<Text> texts = ref.texts;
    if (opt.junctions) texts.insert(texts.end(), ref.junctions.begin(), ref.junctions.end());
    std::unique_ptr<RyIndex> idx;
    if (opt.engine == Engine::kDp && !opt.no_filter) idx = std::make_unique<RyIndex>(texts);
    ReadReader reader(opt.reads);
    std::string engine = opt.engine == Engine::kBrute ? "brute" : opt.no_filter ? "dp-nofilter" : "dp";
    if (opt.junctions) engine += "+junctions";
    std::fputs(report_header(opt.p, ref, opt.ro, engine).c_str(), stdout);

    std::vector<std::unique_ptr<Worker>> workers;
    for (int i = 0; i < opt.threads; ++i) workers.push_back(std::make_unique<Worker>(opt, ref, texts, idx.get()));
    const size_t kBatch = 8192;
    std::vector<ReadRec> batch;
    std::vector<std::string> out;
    for (;;) {
        batch.clear();
        ReadRec rec;
        while (batch.size() < kBatch && reader.next(rec)) batch.push_back(std::move(rec));
        if (batch.empty()) break;
        out.assign(batch.size(), std::string());
        std::atomic<size_t> next{0};
        std::vector<std::exception_ptr> errs(workers.size());
        auto work = [&](size_t w) {
            try {
                for (size_t i; (i = next.fetch_add(1)) < batch.size();) out[i] = workers[w]->process(batch[i]);
            } catch (...) {
                errs[w] = std::current_exception();
                next = batch.size();
            }
        };
        std::vector<std::thread> th;
        for (size_t w = 1; w < workers.size(); ++w) th.emplace_back(work, w);
        work(0);
        for (auto& t : th) t.join();
        for (auto& e : errs)
            if (e) std::rethrow_exception(e);
        for (const auto& s : out) std::fputs(s.c_str(), stdout);
    }
    if (std::fflush(stdout) != 0) fail("error writing the output");
    if (opt.stats) {
        Stats s;
        for (const auto& w : workers) s.add(w->stats());
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::fprintf(stderr,
                     "[oracle] %llu reads (%llu aligned) in %.2f s (%.0f reads/s); windows %llu, myers columns %llu, "
                     "full scans %llu, bands %llu (diagonals %llu), DP cells %llu, labels %llu, spans %llu\n",
                     static_cast<unsigned long long>(s.reads), static_cast<unsigned long long>(s.aligned), sec,
                     s.reads / std::max(sec, 1e-9), static_cast<unsigned long long>(s.windows),
                     static_cast<unsigned long long>(s.myers_cols), static_cast<unsigned long long>(s.full_scans),
                     static_cast<unsigned long long>(s.bands), static_cast<unsigned long long>(s.band_diags),
                     static_cast<unsigned long long>(s.cells), static_cast<unsigned long long>(s.labels),
                     static_cast<unsigned long long>(s.spans));
    }
    return 0;
}

}  // namespace
}  // namespace oracle

int main(int argc, char** argv) {
    try {
        return oracle::run(argc, argv);
    } catch (const oracle::Error& e) {
        std::fprintf(stderr, "oracle: error: %s\n", e.what());
        return 1;
    } catch (const std::bad_alloc&) {
        std::fprintf(stderr, "oracle: error: out of memory\n");
        return 1;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "oracle: internal error: %s\n", e.what());
        return 2;
    }
}

#include "cli/aln_cli.hpp"

#include "util/error.hpp"

#include <getopt.h>

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <thread>
#include <vector>

namespace brewery {

namespace {

enum LongOnly : int {
    kOptBam = 256,
    kOptSam,
    kOptUbam,
    kOptDamage,
    kOptBwaCompat,
    kOptXaHits,
    kOptMaxInsert,
    kOptMaxPairOcc,
    kOptIoThreads,
    kOptCramRef,
    kOptBatchSize,
    kOptMaxVerify,
    kOptMaxWork,
    kOptXaHitsDisc,
    kOptApPrior,
    kOptNoMateSw,
    kOptForceIsize,
    kOptProperQuantile,
    kOptTextMode,
    kOptHiRows,
    kOptRyErr,
    kOptRyMaxDiff,
    kOptDmgFnr,
    kOptDmgMinLen,
    kOptDmgMinInfo,
    kOptDmgAlpha,
    kOptDmgMapq,
    kOptSearch,
    kOptSeedExtra,
    kOptSeedMinLen,
    kOptSeedFixed,
    kOptFullCounts,
    kOptAdna,
    kOptFast,
    kOptSensitive,
    kOptBwaDefaults,
    kOptDamageDecay,
    kOptDamageFloor,
    kOptSsLibrary,
    kOptDamageTol,
    kOptDamageEstMax,
    kOptDamageEstMin,
    kOptDamageEstFirst,
    kOptDamageEstMapq,
    kOptDamageEstRule,
};

constexpr const char kShortOpts[] = ":n:o:e:i:d:l:k:LR:m:t:NM:O:E:q:f:b012IYB:pr:v:h";

const option kLongOpts[] = {
    {"out", required_argument, nullptr, 'f'},
    {"bam", no_argument, nullptr, kOptBam},
    {"sam", no_argument, nullptr, kOptSam},
    {"ubam", no_argument, nullptr, kOptUbam},
    {"damage", required_argument, nullptr, kOptDamage},
    {"bwa-compat", no_argument, nullptr, kOptBwaCompat},
    {"damage-decay", required_argument, nullptr, kOptDamageDecay},
    {"damage-floor", required_argument, nullptr, kOptDamageFloor},
    {"ss-library", no_argument, nullptr, kOptSsLibrary},
    {"damage-tol", required_argument, nullptr, kOptDamageTol},
    {"damage-est-max", required_argument, nullptr, kOptDamageEstMax},
    {"damage-est-min", required_argument, nullptr, kOptDamageEstMin},
    {"damage-est-first", required_argument, nullptr, kOptDamageEstFirst},
    {"damage-est-mapq", required_argument, nullptr, kOptDamageEstMapq},
    {"damage-est-rule", required_argument, nullptr, kOptDamageEstRule},
    {"interleaved", no_argument, nullptr, 'p'},
    {"read-group", required_argument, nullptr, 'r'},
    {"xa-hits", required_argument, nullptr, kOptXaHits},
    {"max-insert", required_argument, nullptr, kOptMaxInsert},
    {"max-pair-occ", required_argument, nullptr, kOptMaxPairOcc},
    {"xa-hits-disc", required_argument, nullptr, kOptXaHitsDisc},
    {"ap-prior", required_argument, nullptr, kOptApPrior},
    {"no-mate-sw", no_argument, nullptr, kOptNoMateSw},
    {"force-isize", no_argument, nullptr, kOptForceIsize},
    {"proper-quantile", required_argument, nullptr, kOptProperQuantile},
    {"io-threads", required_argument, nullptr, kOptIoThreads},
    {"cram-ref", required_argument, nullptr, kOptCramRef},
    {"batch-size", required_argument, nullptr, kOptBatchSize},
    {"max-verify", required_argument, nullptr, kOptMaxVerify},
    {"max-work", required_argument, nullptr, kOptMaxWork},
    {"text-mode", required_argument, nullptr, kOptTextMode},
    {"hi-rows", required_argument, nullptr, kOptHiRows},
    {"ry-err", required_argument, nullptr, kOptRyErr},
    {"ry-maxdiff", required_argument, nullptr, kOptRyMaxDiff},
    {"dmg-fnr", required_argument, nullptr, kOptDmgFnr},
    {"dmg-min-len", required_argument, nullptr, kOptDmgMinLen},
    {"dmg-min-info", required_argument, nullptr, kOptDmgMinInfo},
    {"dmg-alpha", required_argument, nullptr, kOptDmgAlpha},
    {"dmg-mapq", no_argument, nullptr, kOptDmgMapq},
    {"search", required_argument, nullptr, kOptSearch},
    {"seed-extra", required_argument, nullptr, kOptSeedExtra},
    {"seed-min-len", required_argument, nullptr, kOptSeedMinLen},
    {"seed-fixed", required_argument, nullptr, kOptSeedFixed},
    {"full-counts", no_argument, nullptr, kOptFullCounts},
    {"adna", no_argument, nullptr, kOptAdna},
    {"fast", no_argument, nullptr, kOptFast},
    {"sensitive", no_argument, nullptr, kOptSensitive},
    {"bwa-defaults", no_argument, nullptr, kOptBwaDefaults},
    {"verbosity", required_argument, nullptr, 'v'},
    {"help", no_argument, nullptr, 'h'},
    {nullptr, 0, nullptr, 0},
};

std::string option_name(int c) {
    if (c < 256) return std::string("-") + static_cast<char>(c);
    for (const option* o = kLongOpts; o->name; ++o)
        if (o->val == c) return std::string("--") + o->name;
    return "?";
}

long parse_long(const char* s, int opt, long lo, long hi) {
    errno = 0;
    char* end = nullptr;
    const long v = std::strtol(s, &end, 10);
    if (end == s || *end != '\0' || errno == ERANGE || v < lo || v > hi)
        throw UsageError(strprintf("invalid value '%s' for %s (expected an integer in [%ld, %ld])", s,
                                   option_name(opt).c_str(), lo, hi));
    return v;
}

int parse_int(const char* s, int opt, int lo = 0, int hi = INT_MAX) {
    return static_cast<int>(parse_long(s, opt, lo, hi));
}

double parse_double(const char* s, int opt) {
    errno = 0;
    char* end = nullptr;
    const double v = std::strtod(s, &end);
    if (end == s || *end != '\0' || errno == ERANGE || !std::isfinite(v))
        throw UsageError(strprintf("invalid number '%s' for %s", s, option_name(opt).c_str()));
    return v;
}

// Preset values (docs/STEPS.md, Step 3 (f): chosen on the hg38 chr1 sets, checked on chr21 and rCRS).
constexpr double kAdnaFnr = 0.01;
constexpr int kAdnaMaxGapo = 2;
constexpr int kAdnaSeedLen = 16500;
constexpr double kFastFnr = 0.02;         // -n: a smaller difference budget D, damage tail and RY budget
constexpr double kSensitiveRyErr = 0.01;  // --ry-err

/// Applies preset `p` to the options of `a` whose command-line option is not in `given`.
void apply_preset(Preset p, const std::vector<int>& given, AlnOptions& a) {
    if (p == Preset::None) return;
    const auto unset = [&](std::initializer_list<int> opts) {
        for (const int o : opts)
            if (std::find(given.begin(), given.end(), o) != given.end()) return false;
        return true;
    };
    if (unset({'n'})) {
        a.fnr = p == Preset::Fast ? kFastFnr : kAdnaFnr;
        a.max_diff = -1;
    }
    if (unset({'o'})) a.max_gapo = kAdnaMaxGapo;
    if (unset({'l'})) a.seed_len = kAdnaSeedLen;
    if (p == Preset::Sensitive && unset({kOptRyErr, kOptRyMaxDiff})) a.ry_err = kSensitiveRyErr;
}

}  // namespace

AlnOptions preset_options(Preset p) {
    AlnOptions a;
    apply_preset(p, {}, a);
    return a;
}

const char* preset_name(Preset p) {
    switch (p) {
        case Preset::Adna: return "--adna";
        case Preset::Fast: return "--fast";
        case Preset::Sensitive: return "--sensitive";
        case Preset::None: break;
    }
    return "none";
}

std::string aln_usage() {
    const AlnOptions d;
    const AlnOptions adna = preset_options(Preset::Adna), fast = preset_options(Preset::Fast),
                     sens = preset_options(Preset::Sensitive);
    const AlnCommandLine c;
    const DamageAutoOptions da;
    return strprintf(
        "Usage: brewery aln [options] <idxbase> <in1> [in2]\n"
        "\n"
        "Single-pass aligner: reads BAM/SAM/CRAM/FASTQ(.gz)/FASTA from a path, '-' (stdin) or\n"
        "/dev/fd/N and writes SAM/BAM with bwa-style tags in input order. Merged/single reads and\n"
        "adjacent mate pairs may be mixed in one BAM; [in2] is the R2 FASTQ of a two-file run.\n"
        "\n"
        "Modes for ancient DNA (options given explicitly override a mode's settings):\n"
        "  --adna        -n %g -o %d -l %d: the usual aDNA settings of bwa aln\n"
        "  --fast        (default) --adna with -n %g, a smaller difference budget: damage does not\n"
        "                use the budget, so it only needs to cover divergence and sequencing errors;\n"
        "                about half of bwa aln's CPU time with its aDNA settings, more reads placed\n"
        "                and 40%% fewer decoys at MAPQ >= 25; add --seed-min-len 16 for 5x (a\n"
        "                few short reads with RY differences in every seed piece are lost;\n"
        "                docs/STEPS.md)\n"
        "  --sensitive   --adna with --ry-err %g: more RY differences (transversions, indels)\n"
        "                at about bwa aln's CPU time on hg38 chr1\n"
        "  --bwa-defaults bwa aln's generic settings (-n 0.04 -o 1 -l 32) instead of --adna\n"
        "  Without a mode, --fast is used.\n"
        "\n"
        "bwa aln options (same letters as bwa 0.7.17; [defaults] are bwa's, used with --bwa-defaults):\n"
        "  -n NUM    max #diff (int) or missing prob under 0.02 err rate (float) [%.2f]\n"
        "            (ancient DNA is usually aligned with -n 0.01 -o 2 -l 16500)\n"
        "  -o INT    maximum number of gap opens [%d]\n"
        "  -e INT    maximum number of gap extensions, -1 for disabling long gaps [-1]\n"
        "  -i INT    do not put an indel within INT bp towards the ends [%d]\n"
        "  -d INT    maximum occurrences for extending a long deletion [%d]\n"
        "  -l INT    seed length [%d]\n"
        "  -k INT    maximum differences in the seed [%d]\n"
        "  -m INT    maximum entries in the queue (seed search: 16 nodes per entry) [%d; bwa:\n"
        "            2000000, the RY search needs more]\n"
        "  -t INT    number of threads, 0 for all cores [all cores]\n"
        "  -M INT    mismatch penalty [%d]\n"
        "  -O INT    gap open penalty [%d]\n"
        "  -E INT    gap extension penalty [%d]\n"
        "  -R INT    stop searching when there are >INT equally best hits [%d]\n"
        "  -q INT    quality threshold for read trimming down to 35bp [%d]\n"
        "  -B INT    length of barcode at the 5' end of FASTQ reads (written as BC:Z) [0]\n"
        "  -L        log-scaled gap penalty for long deletions\n"
        "  -N        non-iterative mode: search for all n-difference hits (slooow)\n"
        "  -I        the FASTQ input uses Phred+64 (Illumina 1.3+) qualities\n"
        "  -Y        filter Casava-filtered sequences\n"
        "  -b        accepted for compatibility; the input format is detected automatically\n"
        "\n"
        "bwa samse/sampe options (output is written in the same pass):\n"
        "  -r, --read-group STR  read group line like '@RG\\tID:foo\\tSM:bar'; RG:Z is added to\n"
        "                        records that have none\n"
        "  --xa-hits INT         maximum number of alternative hits in XA (samse/sampe -n) [%d]\n"
        "  --xa-hits-disc INT    ... for an end of a discordant pair (sampe -N) [%d]\n"
        "  --max-insert INT      maximum insert size for a proper pair, used only when a batch\n"
        "                        gives no insert-size estimate (sampe -a) [%d]\n"
        "  --max-pair-occ INT    maximum occurrences of one end for pairing (sampe -o) [%d]\n"
        "  --ap-prior FLOAT      prior of a chimeric pair (sampe -c) [%g]\n"
        "  --no-mate-sw          disable the Smith-Waterman mate rescue (sampe -s)\n"
        "  --force-isize         ignore the insert-size estimate (sampe -A)\n"
        "  --proper-quantile FLOAT  proper pairs up to this quantile of the conditional\n"
        "                        molecule lengths instead of sampe's Bayesian bound from\n"
        "                        --ap-prior; not with --bwa-compat [Bayesian]\n"
        "  Insert sizes: by default merged reads and pairs are samples of one empirical\n"
        "  molecule-length distribution, pooled over the batches so far; a pair is scored\n"
        "  against it conditional on the molecule being too long to have been merged (longer\n"
        "  than the merge limit, the 3rd longest merged read, at most the two mates' length;\n"
        "  docs/DESIGN.md 7.1).\n"
        "  --bwa-compat: sampe's Gaussian of each batch's pairs.\n"
        "\n"
        "BreWeRY options:\n"
        "  --damage auto|FLOAT|auto-const\n"
        "                        damage model [auto]: auto estimates the positional model\n"
        "                        from the input (below); a FLOAT, --damage-decay or\n"
        "                        --damage-floor gives a fixed model instead, with the\n"
        "                        defaults below for the values not given (--damage %.2f:\n"
        "                        the fixed default model); auto-const estimates one rate\n"
        "  --damage FLOAT        fixed model: probability that a C reads as T (G as A) at a\n"
        "                        molecule end (--damage-decay 0: everywhere) [%.2f]\n"
        "  --damage-decay FLOAT  positional damage: the C->T/G->A rate at distance x from a\n"
        "                        molecule end is floor + (damage - floor) * (1 - FLOAT)^x;\n"
        "                        merged/single reads: C->T from the 5' end, G->A from the\n"
        "                        3' end; mates: C->T from their 5' end only. A damage event\n"
        "                        costs -10 log10(rate) (at most -M) and the damage rule uses\n"
        "                        the Poisson-binomial tail of the aligned C/G sites; 0 = one\n"
        "                        constant rate --damage everywhere; give --ss-library\n"
        "                        for single-stranded libraries [fixed model: %g]\n"
        "  --damage-floor FLOAT  rate --damage-decay decays towards [fixed model: %g]\n"
        "  --damage auto         (default) estimate the positional model (--damage,\n"
        "                        --damage-decay, --damage-floor) from the input: align reads\n"
        "                        with the fixed default model, fit it by maximum likelihood\n"
        "                        to the C->T/G->A events by distance from the molecule end\n"
        "                        (aligned C/G sites of unique reads with MAPQ >=\n"
        "                        --damage-est-mapq; curves as above, with --ss-library if\n"
        "                        given), repeat on the next reads until the curve changes by\n"
        "                        less than --damage-tol (the floor by less than a tenth of\n"
        "                        it), then align every read with the model the last reads\n"
        "                        were aligned with (theirs are kept, the earlier ones aligned\n"
        "                        again); logged and in @PG DS. Off with --bwa-compat\n"
        "  --damage auto-const   the same for one constant rate (implies --damage-decay 0):\n"
        "                        events/sites over all aligned C/G, provisional rate %.2f\n"
        "  --damage-tol FLOAT    convergence tolerance of --damage auto / auto-const [%g]\n"
        "  --damage-est-max INT  read units used for the estimate at most (kept in memory) [%llu]\n"
        "  --damage-est-min INT  informative reads per iteration; with fewer in the whole\n"
        "                        input, the provisional model is used (a warning when\n"
        "                        --damage auto or auto-const is given, else info)\n"
        "                        [auto %llu, auto-const %llu]\n"
        "  --damage-est-first INT informative reads of the first, coarse iteration (from the\n"
        "                        provisional model; never accepted as converged; skipped\n"
        "                        when the input is too small for a full iteration to follow);\n"
        "                        0 = as --damage-est-min [--damage-est-min / %llu, at least %llu]\n"
        "  --damage-est-mapq INT minimum MAPQ of an informative read [%d]\n"
        "  --damage-est-rule STR a|ab: informative reads accepted by bwa's rule (a) only, or\n"
        "                        also by the damage rule (b) [%s]\n"
        "  --ss-library          single-stranded library (positional model, also --damage\n"
        "                        auto): C->T at both ends of merged/single reads, no G->A\n"
        "                        excess; mate 2 shows the molecule's 3' C->T as G->A at its\n"
        "                        5' end\n"
        "  --bwa-compat          score damage like any mismatch (reproduces bwa aln's hits;\n"
        "                        no damage model, so no estimate)\n"
        "  --ry-err FLOAT        RY difference rate (transversions, Ns, gaps) of the search's\n"
        "                        budget k = bwa_cal_maxdiff(len, FLOAT, -n), at most bwa's;\n"
        "                        alignments with more RY differences are not found; 0.02 =\n"
        "                        bwa's budget [%g; --bwa-compat: 0.02]\n"
        "  --ry-maxdiff INT      fixed RY difference budget (overrides --ry-err; at most bwa's)\n"
        "  --max-verify INT      candidate positions verified per read, 0 for all; beyond that\n"
        "                        each further hit is sampled, X0/X1 are estimates and the best\n"
        "                        hit can be missed; the rows sampled depend on the order of\n"
        "                        equal-score hits, so on --search and --text-mode [%d]\n"
        "  --max-work INT        verification work per read, in candidate rows (gapped DP\n"
        "                        cells and damage-rule labels converted); a read beyond it\n"
        "                        stops and is reported at its best locus so far, MAPQ 0\n"
        "                        (a mate can still be rescued by a unique partner);\n"
        "                        0 = no limit; off with --bwa-compat [%lld]\n"
        "  --full-counts         verify every candidate: exact X0/X1 on repeats; by default a\n"
        "                        read stops verifying once its MAPQ is settled at 0 with no XA\n"
        "                        to print (X0/X1 then count the hits verified so far; same\n"
        "                        position, CIGAR and MAPQ classes; implied by --bwa-compat)\n"
        "  --text-mode STR       auto|on|off: continue single-row searches on the reference\n"
        "                        text; never changes results, except rarely on reads longer\n"
        "                        than -l; off with -e [auto: on with --bwa-compat or an\n"
        "                        index SA interval <= 4, e.g. mtDNA]\n"
        "  --hi-rows INT         filter SA intervals of at most INT rows row by row with the\n"
        "                        index's hi-plane (<idxbase>.ryhi) before locating; lossless;\n"
        "                        no effect with -e or on reads longer than -l [%d]\n"
        "  --search STR          auto|scheme|backtrack: RY search engine; scheme = exact RY\n"
        "                        pieces extended with the budget (same candidates as\n"
        "                        backtrack; same records except with --max-verify); not\n"
        "                        with -e or an active -l seed [auto: scheme\n"
        "                        where it applies, except with --hi-rows or --bwa-compat]\n"
        "  -p, --interleaved     <in1> is an interleaved paired FASTQ (mates share a name)\n"
        "  --cram-ref FILE       reference FASTA for decoding aligned CRAM input\n"
        "\n"
        "Damage rule calibration (rule (b): accepts reads beyond bwa's budget when their\n"
        "C->T/G->A count is plausible under the damage model; docs/CALIBRATION.md):\n"
        "  --dmg-fnr FLOAT       tail probability of the damage count limit [-n]\n"
        "  --dmg-min-len INT     only for reads of at least INT bp [0]\n"
        "  --dmg-min-info INT    needs at least INT read C/G bases matched by the reference [0]\n"
        "  --dmg-alpha FLOAT     needs N*p <= FLOAT: N = loci RY-identical to the read, p = chance\n"
        "                        that a random one passes as well; 0 = off [0]\n"
        "  --dmg-mapq            cap the MAPQ of hits only rule (b) accepts at phred(1-exp(-N*p))\n"
        "\n"
        "Seed search pieces (--search auto/scheme; lossy settings off by default; docs/SEEDS.md):\n"
        "  --seed-extra INT      exact RY pieces beyond the e+1 of an e-difference stratum [0]\n"
        "  --seed-min-len INT    pieces of at least INT bases: fewer than e+1 pieces on short\n"
        "                        reads, which can then lose hits; 0 = off [0]\n"
        "  --seed-fixed INT      len/INT pieces whatever the budget (lossy below e+1) [off]\n"
        "\n"
        "Output:\n"
        "  -f, --out FILE        output file [standard output]\n"
        "  --sam | --bam | --ubam  SAM, BAM or uncompressed BAM [BAM if FILE ends in .bam, else SAM]\n"
        "  --io-threads INT      htslib (de)compression threads [min(-t, 4) if -t > 1, else 0]\n"
        "  --batch-size INT      read units aligned per batch [%zu]\n"
        "  -v, --verbosity INT   0 quiet, 1 errors, 2 warnings, 3 info, 4 debug [3]\n"
        "  -h, --help            print this help\n",
        adna.fnr, adna.max_gapo, adna.seed_len, fast.fnr, sens.ry_err,
        d.fnr, d.max_gapo, d.indel_end_skip, d.max_del_occ, d.seed_len, d.max_seed_diff, d.max_entries,
        d.s_mm, d.s_gapo, d.s_gape, d.max_top2, d.trim_qual, d.max_xa_hits, d.max_xa_hits_disc,
        d.max_insert, d.max_pair_occ, d.ap_prior, d.damage, d.damage, d.damage_decay, d.damage_floor, da.start, da.tol,
        static_cast<unsigned long long>(da.max_units), static_cast<unsigned long long>(DamageAutoOptions::kMinReadsPositional),
        static_cast<unsigned long long>(DamageAutoOptions::kMinReadsConstant),
        static_cast<unsigned long long>(DamageAutoOptions::kFirstDivisor),
        static_cast<unsigned long long>(DamageAutoOptions::kMinFirstReads), da.min_mapq,
        da.rule == DamageAutoOptions::Rule::A ? "a" : "ab", AlnOptions::kDefaultRyErr, d.max_verify, static_cast<long long>(d.max_work), d.hi_rows, c.batch_size);
}

AlnCommandLine parse_aln_command_line(int argc, char** argv) {
    AlnCommandLine cl;
    AlnOptions& a = cl.aln;

    optind = 0;  // GNU: full re-initialisation, so repeated calls work
    opterr = 0;
    int c;
    std::vector<int> given;  // the options on the command line, for the presets
    bool bwa_defaults = false;
    const auto set_preset = [&](Preset p) {
        if (bwa_defaults || (cl.preset != Preset::None && cl.preset != p))
            throw UsageError(strprintf("%s and %s cannot be combined", preset_name(cl.preset), preset_name(p)));
        cl.preset = p;
    };
    while ((c = getopt_long(argc, argv, kShortOpts, kLongOpts, nullptr)) != -1) {
        given.push_back(c);
        switch (c) {
            case kOptAdna: set_preset(Preset::Adna); break;
            case kOptFast: set_preset(Preset::Fast); break;
            case kOptSensitive: set_preset(Preset::Sensitive); break;
            case kOptBwaDefaults:
                if (cl.preset != Preset::None)
                    throw UsageError(strprintf("%s and --bwa-defaults cannot be combined", preset_name(cl.preset)));
                bwa_defaults = true;
                break;
            case 'n':
                if (std::strchr(optarg, '.')) {
                    a.fnr = parse_double(optarg, c);
                    if (a.fnr <= 0.0 || a.fnr >= 1.0)
                        throw UsageError(strprintf("-n %s: a fraction must be in (0, 1)", optarg));
                    a.max_diff = -1;
                } else {
                    a.max_diff = parse_int(optarg, c);
                    a.fnr = -1.0;
                }
                break;
            case 'o': a.max_gapo = parse_int(optarg, c); break;
            case 'e': {
                const int e = parse_int(optarg, c, -1);
                if (e > 0) {
                    a.max_gape = e;
                    a.gape_mode = false;
                }
                break;
            }
            case 'i': a.indel_end_skip = parse_int(optarg, c); break;
            case 'd': a.max_del_occ = parse_int(optarg, c); break;
            case 'l': a.seed_len = parse_int(optarg, c, 1); break;
            case 'k': a.max_seed_diff = parse_int(optarg, c); break;
            case 'm': a.max_entries = parse_int(optarg, c, 1); break;
            case 't':
                a.n_threads = parse_int(optarg, c, 0, 1024);
                if (a.n_threads == 0) a.n_threads = static_cast<int>(std::clamp(std::thread::hardware_concurrency(), 1u, 1024u));
                break;
            case 'M': a.s_mm = parse_int(optarg, c); break;
            case 'O': a.s_gapo = parse_int(optarg, c); break;
            case 'E': a.s_gape = parse_int(optarg, c); break;
            case 'R': a.max_top2 = parse_int(optarg, c); break;
            case 'N':
                a.non_stop = true;
                a.max_top2 = INT_MAX;
                break;
            case 'L': a.log_gap = true; break;
            case 'q': a.trim_qual = parse_int(optarg, c); break;
            case 'B': cl.input.barcode_len = parse_int(optarg, c, 0, 63); break;
            case 'I': cl.input.illumina13 = true; break;
            case 'Y': cl.input.casava_filter = true; break;
            case 'b': break;
            case '0':
            case '1':
            case '2':
                throw UsageError(strprintf("-%c is not needed: brewery aligns single, merged and paired reads "
                                           "of one BAM in a single pass",
                                           c));
            case 'p': cl.input.interleaved = true; break;
            case 'r':
                parse_read_group(optarg);  // validate early
                cl.output.read_group = optarg;
                break;
            case 'f': cl.output.path = optarg; break;
            case kOptBam: cl.output.format = OutputFormat::Bam; break;
            case kOptSam: cl.output.format = OutputFormat::Sam; break;
            case kOptUbam: cl.output.format = OutputFormat::UncompressedBam; break;
            case kOptDamage:
                if (std::strcmp(optarg, "auto") == 0 || std::strcmp(optarg, "auto-const") == 0) {
                    cl.damage_auto.enabled = true;
                    cl.damage_auto.model = optarg[4] == '\0' ? DamageAutoOptions::Model::Positional
                                                              : DamageAutoOptions::Model::Constant;
                    a.damage = cl.damage_auto.start;
                    break;
                }
                cl.damage_auto.enabled = false;
                {
                    errno = 0;
                    char* end = nullptr;
                    a.damage = std::strtod(optarg, &end);
                    if (end == optarg || *end != '\0' || errno == ERANGE || !(a.damage >= 0.0 && a.damage < 1.0))
                        throw UsageError(
                            strprintf("--damage %s: must be a number in [0, 1), 'auto' or 'auto-const'", optarg));
                }
                break;
            case kOptDamageTol:
                cl.damage_auto.tol = parse_double(optarg, c);
                if (cl.damage_auto.tol < DamageAutoOptions::kResolution || cl.damage_auto.tol >= 1.0)
                    throw UsageError(strprintf("--damage-tol %s: must be in [%g, 1)", optarg, DamageAutoOptions::kResolution));
                break;
            case kOptDamageEstMax: cl.damage_auto.max_units = static_cast<uint64_t>(parse_long(optarg, c, 1, LONG_MAX)); break;
            case kOptDamageEstMin: cl.damage_auto.min_reads = static_cast<uint64_t>(parse_long(optarg, c, 1, LONG_MAX)); break;
            case kOptDamageEstFirst: cl.damage_auto.first_reads = parse_long(optarg, c, 0, LONG_MAX); break;
            case kOptDamageEstMapq: cl.damage_auto.min_mapq = parse_int(optarg, c, 0, 255); break;
            case kOptDamageEstRule:
                if (std::strcmp(optarg, "a") == 0) cl.damage_auto.rule = DamageAutoOptions::Rule::A;
                else if (std::strcmp(optarg, "ab") == 0) cl.damage_auto.rule = DamageAutoOptions::Rule::AB;
                else throw UsageError(strprintf("--damage-est-rule %s: expected a or ab", optarg));
                break;
            case kOptBwaCompat: a.bwa_compat = true; break;
            case kOptDamageDecay:
                a.damage_decay = parse_double(optarg, c);
                if (a.damage_decay < 0.0 || a.damage_decay > 1.0)
                    throw UsageError(strprintf("--damage-decay %s: must be in [0, 1]", optarg));
                break;
            case kOptDamageFloor:
                a.damage_floor = parse_double(optarg, c);
                if (a.damage_floor < 0.0 || a.damage_floor >= 1.0)
                    throw UsageError(strprintf("--damage-floor %s: must be in [0, 1)", optarg));
                break;
            case kOptSsLibrary: a.ss_library = true; break;
            case kOptMaxVerify: a.max_verify = parse_int(optarg, c, 0); break;
            case kOptMaxWork: a.max_work = parse_long(optarg, c, 0, LONG_MAX); break;
            case kOptFullCounts: a.early_stop = false; break;
            case kOptTextMode:
                if (std::strcmp(optarg, "auto") == 0) a.text_mode = TextMode::Auto;
                else if (std::strcmp(optarg, "on") == 0) a.text_mode = TextMode::On;
                else if (std::strcmp(optarg, "off") == 0) a.text_mode = TextMode::Off;
                else throw UsageError(strprintf("--text-mode %s: expected auto, on or off", optarg));
                break;
            case kOptHiRows: a.hi_rows = parse_int(optarg, c); break;
            case kOptRyErr:
                a.ry_err = parse_double(optarg, c);
                if (a.ry_err <= 0.0 || a.ry_err >= 1.0)
                    throw UsageError(strprintf("--ry-err %s: must be in (0, 1)", optarg));
                break;
            case kOptRyMaxDiff: a.ry_max_diff = parse_int(optarg, c); break;
            case kOptDmgFnr:
                a.dmg_fnr = parse_double(optarg, c);
                if (a.dmg_fnr <= 0.0 || a.dmg_fnr >= 1.0)
                    throw UsageError(strprintf("--dmg-fnr %s: must be in (0, 1)", optarg));
                break;
            case kOptDmgMinLen: a.dmg_min_len = parse_int(optarg, c); break;
            case kOptDmgMinInfo: a.dmg_min_info = parse_int(optarg, c); break;
            case kOptDmgAlpha:
                a.dmg_alpha = parse_double(optarg, c);
                if (a.dmg_alpha < 0.0) throw UsageError(strprintf("--dmg-alpha %s: must be at least 0", optarg));
                break;
            case kOptDmgMapq: a.dmg_mapq = true; break;
            case kOptSearch:
                if (std::strcmp(optarg, "auto") == 0) a.search_mode = SearchMode::Auto;
                else if (std::strcmp(optarg, "scheme") == 0) a.search_mode = SearchMode::Scheme;
                else if (std::strcmp(optarg, "backtrack") == 0) a.search_mode = SearchMode::Backtrack;
                else throw UsageError(strprintf("--search %s: expected auto, scheme or backtrack", optarg));
                break;
            case kOptSeedExtra: a.seed_extra = parse_int(optarg, c, 0, 64); break;
            case kOptSeedMinLen:
                a.seed_min_len = parse_int(optarg, c, 0, 100000);
                a.seed_fixed = false;
                break;
            case kOptSeedFixed:
                a.seed_min_len = parse_int(optarg, c, 1, 100000);
                a.seed_fixed = true;
                break;
            case kOptXaHits: a.max_xa_hits = parse_int(optarg, c); break;
            case kOptMaxInsert: a.max_insert = parse_int(optarg, c); break;
            case kOptMaxPairOcc: a.max_pair_occ = parse_int(optarg, c); break;
            case kOptXaHitsDisc: a.max_xa_hits_disc = parse_int(optarg, c); break;
            case kOptApPrior:
                a.ap_prior = parse_double(optarg, c);
                if (a.ap_prior <= 0.0 || a.ap_prior >= 1.0)
                    throw UsageError(strprintf("--ap-prior %s: must be in (0, 1)", optarg));
                break;
            case kOptNoMateSw: a.mate_sw = false; break;
            case kOptForceIsize: a.force_isize = true; break;
            case kOptProperQuantile:
                a.proper_quantile = parse_double(optarg, c);
                if (a.proper_quantile <= 0.0 || a.proper_quantile >= 1.0)
                    throw UsageError(strprintf("--proper-quantile %s: must be in (0, 1)", optarg));
                break;
            case kOptIoThreads: cl.io_threads = parse_int(optarg, c, 0, 1024); break;
            case kOptCramRef: cl.input.cram_reference = optarg; break;
            case kOptBatchSize: cl.batch_size = static_cast<size_t>(parse_long(optarg, c, 1, 1L << 30)); break;
            case 'v': cl.verbosity = static_cast<LogLevel>(parse_int(optarg, c, 0, 4)); break;
            case 'h': cl.help = true; return cl;
            case ':':
                throw UsageError(strprintf("option %s requires an argument",
                                           optopt ? option_name(optopt).c_str() : argv[optind - 1]));
            case '?':
            default:
                if (optopt) throw UsageError(strprintf("unknown option -%c", optopt));
                throw UsageError(strprintf("unknown option %s", argv[optind - 1]));
        }
    }

    // Defaults: the --fast mode and every core, unless --bwa-defaults or -t says otherwise. --fast is the
    // default since 2026-11-14: on the development sets (hg38 chr1, divergent hg38 chr21) it places as
    // many reads as --adna within 0.15%, more than bwa aln with the aDNA settings, at about half of
    // bwa's CPU time (docs/STATUS.md). The damage model is estimated from the input (--damage auto)
    // unless a fixed model or --bwa-compat is asked for (below; also since 2026-11-14).
    if (!bwa_defaults && cl.preset == Preset::None) cl.preset = Preset::Fast;
    apply_preset(cl.preset, given, a);
    if (std::find(given.begin(), given.end(), 't') == given.end())
        a.n_threads = static_cast<int>(std::clamp(std::thread::hardware_concurrency(), 1u, 1024u));

    // The damage model (DESIGN §5.6, §5.7). The default since 2026-11-14 is the estimated positional
    // model, as with --damage auto (DamageAutoOptions::by_default). A fixed model is used when the
    // last --damage is a FLOAT or --damage-decay / --damage-floor is given: the fixed default model
    // (AlnOptions: --damage 0.3 --damage-decay 0.1 --damage-floor 0.1) with the values given; so
    // --damage 0.3 is the fixed default model, --damage-decay 0 the constant model at the default
    // rate. --bwa-compat has no damage model, so it turns the default estimate off (silently; an
    // explicit --damage auto / auto-const with it is an error, below). The presets do not change it.
    const auto was_given = [&](int o) { return std::find(given.begin(), given.end(), o) != given.end(); };
    if (!cl.damage_auto.enabled && !a.bwa_compat && !was_given(kOptDamage) && !was_given(kOptDamageDecay) &&
        !was_given(kOptDamageFloor)) {
        cl.damage_auto.enabled = true;
        cl.damage_auto.model = DamageAutoOptions::Model::Positional;
        cl.damage_auto.by_default = true;
    }
    // Damage-model options that the chosen model ignores (DESIGN §5.6).
    std::string ignored;
    // --damage auto (DESIGN §5.7), and the default, estimate the positional model, --damage auto-const
    // the rate of the constant model; both start from the fixed default model.
    if (cl.damage_auto.enabled) {
        DamageAutoOptions& da = cl.damage_auto;
        const char* name = da.positional() ? "--damage auto" : "--damage auto-const";
        if (a.bwa_compat)
            throw UsageError(strprintf("%s cannot be combined with --bwa-compat (which has no damage model)", name));
        if (da.positional()) {
            if (was_given(kOptDamageDecay) || was_given(kOptDamageFloor))
                throw UsageError("--damage auto estimates --damage-decay and --damage-floor; it cannot be combined "
                                 "with them (--damage auto-const estimates the constant model)");
            a.damage = da.start;
            a.damage_decay = da.start_decay;
            a.damage_floor = da.start_floor;
            da.ss_library = a.ss_library;
        } else {
            if (was_given(kOptDamageDecay) && a.damage_decay > 0.0)
                throw UsageError("--damage auto-const estimates the rate of the constant model; it cannot be combined "
                                 "with --damage-decay > 0");
            a.damage_decay = 0.0;
        }
    } else {
        for (const auto& [o, name] : {std::pair<int, const char*>{kOptDamageTol, "--damage-tol"},
                                      {kOptDamageEstMax, "--damage-est-max"}, {kOptDamageEstMin, "--damage-est-min"},
                                      {kOptDamageEstFirst, "--damage-est-first"}, {kOptDamageEstMapq, "--damage-est-mapq"}, {kOptDamageEstRule, "--damage-est-rule"}})
            if (was_given(o)) ignored += std::string(ignored.empty() ? "" : ", ") + name;
        if (!ignored.empty())
            cl.warnings.push_back(ignored + " ignored: they apply to --damage auto / auto-const only" +
                                  (a.bwa_compat ? " (--bwa-compat has no damage model)"
                                                : " (a fixed damage model is used: --damage FLOAT, --damage-decay or "
                                                  "--damage-floor given)"));
        ignored.clear();
    }
    if (a.bwa_compat && was_given(kOptProperQuantile)) {
        cl.warnings.push_back("--proper-quantile ignored: --bwa-compat keeps sampe's Gaussian insert-size model");
        a.proper_quantile = 0.0;
    }
    if (a.bwa_compat) {
        for (const auto& [o, name] : {std::pair<int, const char*>{kOptDamageDecay, "--damage-decay"},
                                      {kOptDamageFloor, "--damage-floor"}, {kOptSsLibrary, "--ss-library"}})
            if (was_given(o)) ignored += std::string(ignored.empty() ? "" : ", ") + name;
        if (!ignored.empty())
            cl.warnings.push_back(ignored + " ignored: --bwa-compat scores damage as a mismatch (no damage model)");
    } else if (a.damage_decay <= 0.0) {
        for (const auto& [o, name] : {std::pair<int, const char*>{kOptDamageFloor, "--damage-floor"},
                                      {kOptSsLibrary, "--ss-library"}})
            if (was_given(o)) ignored += std::string(ignored.empty() ? "" : ", ") + name;
        if (!ignored.empty())
            cl.warnings.push_back(ignored + " ignored: the constant damage model (--damage-decay 0) has no positional "
                                            "profile; give --damage-decay > 0 for the positional model");
    }

    const int npos = argc - optind;
    if (npos < 2) throw UsageError("missing arguments: expected <idxbase> <in1> [in2]");
    if (npos > 3) throw UsageError(strprintf("too many arguments: '%s'", argv[optind + 3]));
    cl.index_prefix = argv[optind];
    cl.in1 = argv[optind + 1];
    if (npos == 3) cl.in2 = argv[optind + 2];
    if (!cl.in2.empty() && cl.input.interleaved)
        throw UsageError("-p (interleaved FASTQ) cannot be combined with a second input file");
    if (cl.in1 == "-" && cl.in2 == "-") throw UsageError("only one input can be read from standard input");

    if (cl.io_threads < 0) cl.io_threads = a.n_threads > 1 ? std::min(a.n_threads, 4) : 0;
    cl.input.threads = cl.io_threads;
    cl.output.threads = cl.io_threads;
    return cl;
}

}  // namespace brewery

// `brewery index`: FASTA -> bwa-compatible .pac/.ann/.amb + the RY FM-index (.rybwt/.rysa)
// + the hi-plane (.ryhi), or `--add-hi-plane` for an existing index.
#include "cli/commands.hpp"
#include "index/ry_index.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <getopt.h>

#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>

namespace brewery {

namespace {

std::string index_usage() {
    const IndexBuildOptions d;
    return strprintf(
        "Usage: brewery index [options] <ref.fa[.gz]>\n"
        "       brewery index [-v INT] --add-hi-plane <prefix>\n"
        "       brewery index [-v INT] --resample-sa INT <prefix>\n"
        "\n"
        "Builds <prefix>.pac/.ann/.amb (identical to `bwa index`) and the RY FM-index\n"
        "<prefix>.rybwt/.rysa of the reference and its reverse complement, plus the hi-plane\n"
        "<prefix>.ryhi (one DNA bit per BWT row, which lets `brewery aln --hi-rows` filter\n"
        "candidate rows inside the index).\n"
        "\n"
        "Options:\n"
        "  -a STR   BWT construction: is, bwtsw or auto [auto: is up to 25 Mbp, as bwa]\n"
        "  -s INT   suffix array sampling interval, a power of 2; each located candidate walks\n"
        "           about INT LF steps [auto: the densest up to 8 whose packed samples fit in\n"
        "           64 MiB: 1 for mtDNA, 2 for yeast, 8 for chr21 and hg38 (3.2 GB)]\n"
        "  -b INT   block size of the bwtsw algorithm; K, M and G suffixes allowed [%lld]\n"
        "  -p STR   prefix of the index files [the FASTA path]\n"
        "  --no-hi-plane   do not write <prefix>.ryhi (2 bits per reference base)\n"
        "  --add-hi-plane  write <prefix>.ryhi for the existing index <prefix>, without rebuilding it\n"
        "  --resample-sa INT  rewrite <prefix>.rysa of the existing index <prefix> with SA interval\n"
        "                  INT (packed samples), without rebuilding the BWT\n"
        "  -v INT   verbosity: 0 quiet, 1 errors, 2 warnings, 3 info, 4 debug [3]\n"
        "  -h       print this help (also --help)\n",
        static_cast<long long>(d.block_size));
}

long long parse_number(const char* s, char opt, bool allow_suffix) {
    errno = 0;
    char* end = nullptr;
    long long v = std::strtoll(s, &end, 10);
    if (allow_suffix && end != s && end[0] != '\0' && end[1] == '\0') {
        const long long scale = (*end == 'K' || *end == 'k')   ? 1LL << 10
                                : (*end == 'M' || *end == 'm') ? 1LL << 20
                                : (*end == 'G' || *end == 'g') ? 1LL << 30
                                                               : 0;
        if (scale && v <= LLONG_MAX / scale) {
            v *= scale;
            ++end;
        }
    }
    if (end == s || *end != '\0' || errno == ERANGE || v < 0)
        throw UsageError(strprintf("invalid value '%s' for -%c", s, opt));
    return v;
}

}  // namespace

int index_main(int argc, char** argv) {
    if (argc <= 1) {
        std::fputs(index_usage().c_str(), stderr);
        return 1;
    }
    IndexBuildOptions opt;
    std::string prefix;
    LogLevel verbosity = LogLevel::Info;

    enum : int { kOptNoHiPlane = 256, kOptAddHiPlane, kOptResampleSa };
    static const option kLongOptions[] = {{"help", no_argument, nullptr, 'h'},
                                          {"no-hi-plane", no_argument, nullptr, kOptNoHiPlane},
                                          {"add-hi-plane", no_argument, nullptr, kOptAddHiPlane},
                                          {"resample-sa", required_argument, nullptr, kOptResampleSa},
                                          {nullptr, 0, nullptr, 0}};
    bool add_hi = false, build_option = false;
    uint32_t resample = 0;
    optind = 0;  // GNU: full re-initialization, so repeated calls work
    opterr = 0;
    int c;
    while ((c = getopt_long(argc, argv, ":a:s:b:p:v:h", kLongOptions, nullptr)) != -1) {
        switch (c) {
            case kOptNoHiPlane:
                opt.hi_plane = false;
                build_option = true;
                break;
            case kOptAddHiPlane: add_hi = true; break;
            case kOptResampleSa: {
                const long long s = parse_number(optarg, 's', false);
                if (s <= 0 || s > (1LL << 20) || (s & (s - 1)) != 0)
                    throw UsageError(strprintf("--resample-sa %s: the SA interval must be a power of 2 (1, 2, 4, ..., 2^20)", optarg));
                resample = static_cast<uint32_t>(s);
                break;
            }
            case 'a':
                build_option = true;
                opt.algorithm = optarg;
                if (opt.algorithm != "auto" && opt.algorithm != "is" && opt.algorithm != "bwtsw")
                    throw UsageError(strprintf("-a %s: expected auto, is or bwtsw", optarg));
                break;
            case 's': {
                build_option = true;
                const long long s = parse_number(optarg, 's', false);
                if (s <= 0 || s > (1LL << 30) || (s & (s - 1)) != 0)
                    throw UsageError(strprintf("-s %s: the SA interval must be a power of 2 (1, 2, 4, ..., 2^30)", optarg));
                opt.sa_interval = static_cast<uint32_t>(s);
                break;
            }
            case 'b':
                build_option = true;
                opt.block_size = parse_number(optarg, 'b', true);
                if (opt.block_size < 1024 || opt.block_size > INT_MAX)
                    throw UsageError(strprintf("-b %s: the block size must be in [1024, %d]", optarg, INT_MAX));
                break;
            case 'p':
                build_option = true;
                prefix = optarg;
                break;
            case 'v': {
                const long long v = parse_number(optarg, 'v', false);
                if (v > 4) throw UsageError(strprintf("-v %s: expected a verbosity from 0 to 4", optarg));
                verbosity = static_cast<LogLevel>(v);
                break;
            }
            case 'h': std::fputs(index_usage().c_str(), stdout); return 0;
            case ':': throw UsageError(strprintf("option -%c requires an argument", optopt));
            case '?':
            default:
                if (optopt) throw UsageError(strprintf("unknown option -%c", optopt));
                throw UsageError(strprintf("unknown option '%s'", argv[optind - 1]));
        }
    }
    if (argc - optind != 1)
        throw UsageError(argc > optind ? strprintf("too many arguments: '%s'", argv[optind + 1])
                         : add_hi || resample ? "missing argument: expected <prefix>"
                                       : "missing argument: expected <ref.fa[.gz]>");
    if (resample) {
        if (build_option || add_hi) throw UsageError("--resample-sa takes only -v and the index prefix");
        set_log_level(verbosity);
        resample_sa(argv[optind], resample);
        return 0;
    }
    if (add_hi) {
        if (build_option) throw UsageError("--add-hi-plane takes only -v and the index prefix");
        set_log_level(verbosity);
        add_hi_plane(argv[optind]);
        return 0;
    }
    const std::string fasta = argv[optind];
    if (prefix.empty()) {
        if (fasta == "-") throw UsageError("-p PREFIX is required when the FASTA is read from standard input");
        prefix = fasta;
    }
    set_log_level(verbosity);
    build_index(fasta, prefix, opt);
    return 0;
}

}  // namespace brewery

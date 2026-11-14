// Command-line parsing for `brewery aln`.
#pragma once

#include "align/damage_auto.hpp"
#include "align/options.hpp"
#include "io/output.hpp"
#include "io/reads.hpp"
#include "util/log.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace brewery {

struct AlnCommandLine {
    AlnOptions aln;
    DamageAutoOptions damage_auto;   ///< --damage auto (also the default) / auto-const, --damage-tol, --damage-est-*
    ReadSourceOptions input;
    WriterOptions output;  ///< program_version / command_line are filled by the driver
    std::string index_prefix;
    std::string in1;
    std::string in2;                 ///< R2 FASTQ (two-file paired mode) or empty
    size_t batch_size = 1u << 18;    ///< read units per batch (bwa reads 0x40000 per chunk)
    int io_threads = -1;             ///< htslib threads for input and output; -1 = auto
    Preset preset = Preset::None;    ///< --adna / --fast / --sensitive, applied to the options not given
    LogLevel verbosity = LogLevel::Info;
    bool help = false;               ///< -h/--help: print usage and exit 0
    /// Options given but without effect (e.g. --ss-library under the constant damage model); the
    /// driver logs them once the log level is set.
    std::vector<std::string> warnings;
};

/// Parses `aln [options] <idxbase> <in1> [in2]`; argv[0] is "aln". Throws UsageError.
/// Re-entrant (resets getopt state), so it can be called repeatedly from tests.
AlnCommandLine parse_aln_command_line(int argc, char** argv);

/// Usage text with the current defaults.
std::string aln_usage();

/// The options a preset sets (AlnOptions with the preset applied to bwa's defaults), and its
/// name; for --help and the log.
AlnOptions preset_options(Preset p);
const char* preset_name(Preset p);

}  // namespace brewery

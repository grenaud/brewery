// brewery: subcommand dispatch and top-level error reporting.
#include "cli/commands.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include "brewery_version.hpp"

#include <htslib/hts.h>

#include <cstdio>
#include <cstring>
#include <exception>
#include <new>
#include <string>

namespace {

void print_usage(FILE* out) {
    std::fprintf(out,
                 "\n"
                 "Program: brewery (BreWeRY: bwa-aln-style ancient-DNA aligner on an RY index)\n"
                 "Version: %s (htslib %s)\n"
                 "\n"
                 "Usage:   brewery <command> [options]\n"
                 "\n"
                 "Commands:\n"
                 "  index     build the RY index of a reference (not implemented yet)\n"
                 "  aln       align reads, writing SAM/BAM in one pass\n"
                 "  version   print the version\n"
                 "\n",
                 BREWERY_VERSION, hts_version());
}

std::string join_command_line(int argc, char** argv) {
    std::string cl;
    for (int i = 0; i < argc; ++i) {
        if (i) cl += ' ';
        cl += argv[i];
    }
    return cl;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        print_usage(stderr);
        return 1;
    }
    brewery::set_log_level(brewery::LogLevel::Info);
    const std::string cmd = argv[1];
    try {
        if (cmd == "aln") return brewery::aln_main(argc - 1, argv + 1, join_command_line(argc, argv));
        if (cmd == "index") return brewery::index_main(argc - 1, argv + 1);
        if (cmd == "version" || cmd == "--version" || cmd == "-V") {
            std::printf("brewery %s\nhtslib %s\n", BREWERY_VERSION, hts_version());
            return 0;
        }
        if (cmd == "help" || cmd == "--help" || cmd == "-h") {
            print_usage(stdout);
            return 0;
        }
        std::fprintf(stderr, "brewery: error: unknown command '%s'\n", cmd.c_str());
        print_usage(stderr);
        return 1;
    } catch (const brewery::UsageError& e) {
        std::fprintf(stderr, "brewery %s: error: %s\nRun 'brewery %s --help' for the options.\n", cmd.c_str(),
                     e.what(), cmd.c_str());
        return 1;
    } catch (const brewery::Error& e) {
        std::fprintf(stderr, "brewery %s: error: %s\n", cmd.c_str(), e.what());
        return 1;
    } catch (const std::bad_alloc&) {
        std::fprintf(stderr, "brewery %s: error: out of memory\n", cmd.c_str());
        return 1;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "brewery %s: internal error: %s\n", cmd.c_str(), e.what());
        return 2;
    }
}

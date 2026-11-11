// Subcommand entry points. argv[0] is the subcommand name ("aln", "index").
// They return the process exit status; brewery::Error escapes to main().
#pragma once

#include <string>

namespace brewery {

/// `brewery aln`. `command_line` is the full invocation, recorded in @PG CL.
int aln_main(int argc, char** argv, const std::string& command_line);

/// `brewery index`.
int index_main(int argc, char** argv);

}  // namespace brewery

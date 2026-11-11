// Error types shared by all modules.
//
// Policy: anything caused by the user's input or environment (bad file, bad
// option, malformed record, I/O failure) throws brewery::Error with a message
// that can be shown verbatim. main() catches it, prints "brewery: error: ..."
// and exits with status 1. Programming errors use assert() or std::logic_error.
#pragma once

#include <stdexcept>
#include <string>

namespace brewery {

class Error : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

/// A command-line problem; main() additionally points the user at the usage text.
class UsageError : public Error {
public:
    using Error::Error;
};

/// printf-style formatting into a std::string.
std::string strprintf(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

/// Throws brewery::Error with a printf-style message.
[[noreturn]] void fail(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

/// strerror(err) as a std::string (thread-safe).
std::string errno_message(int err);

}  // namespace brewery

// Minimal thread-safe logging to stderr: "[brewery] warning: message".
#pragma once

namespace brewery {

enum class LogLevel : int { Quiet = 0, Error = 1, Warning = 2, Info = 3, Debug = 4 };

/// Global verbosity (default Info). Also sets htslib's log level to match.
void set_log_level(LogLevel level);
LogLevel log_level();
inline bool log_enabled(LogLevel level) { return static_cast<int>(level) <= static_cast<int>(log_level()); }

void log_error(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
void log_warning(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
void log_info(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
void log_debug(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

}  // namespace brewery

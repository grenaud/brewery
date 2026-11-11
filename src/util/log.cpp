#include "util/log.hpp"

#include <htslib/hts_log.h>

#include <atomic>
#include <cstdarg>
#include <cstdio>
#include <mutex>

namespace brewery {

namespace {

std::atomic<int> g_level{static_cast<int>(LogLevel::Info)};
std::mutex g_mutex;

__attribute__((format(printf, 3, 0))) void vlog(LogLevel level, const char* label, const char* fmt, va_list ap) {
    if (!log_enabled(level)) return;
    char msg[2048];
    std::vsnprintf(msg, sizeof msg, fmt, ap);
    std::lock_guard<std::mutex> lock(g_mutex);
    std::fprintf(stderr, "[brewery] %s%s\n", label, msg);
}

}  // namespace

void set_log_level(LogLevel level) {
    g_level.store(static_cast<int>(level));
    enum htsLogLevel hts = HTS_LOG_WARNING;
    switch (level) {
        case LogLevel::Quiet:   hts = HTS_LOG_OFF; break;
        case LogLevel::Error:   hts = HTS_LOG_ERROR; break;
        case LogLevel::Warning:
        case LogLevel::Info:    hts = HTS_LOG_WARNING; break;
        case LogLevel::Debug:   hts = HTS_LOG_INFO; break;
    }
    hts_set_log_level(hts);
}

LogLevel log_level() { return static_cast<LogLevel>(g_level.load()); }

#define BREWERY_DEFINE_LOG(fn, level, label) \
    void fn(const char* fmt, ...) {          \
        va_list ap;                          \
        va_start(ap, fmt);                   \
        vlog(level, label, fmt, ap);         \
        va_end(ap);                          \
    }

BREWERY_DEFINE_LOG(log_error, LogLevel::Error, "error: ")
BREWERY_DEFINE_LOG(log_warning, LogLevel::Warning, "warning: ")
BREWERY_DEFINE_LOG(log_info, LogLevel::Info, "")
BREWERY_DEFINE_LOG(log_debug, LogLevel::Debug, "debug: ")

#undef BREWERY_DEFINE_LOG

}  // namespace brewery

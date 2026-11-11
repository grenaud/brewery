// Checked binary file I/O for the index readers and writers (internal to src/index).
// Every failure throws brewery::Error naming the file.
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>

namespace brewery::index_io {

struct FileCloser {
    void operator()(std::FILE* f) const noexcept { std::fclose(f); }
};
using FilePtr = std::unique_ptr<std::FILE, FileCloser>;

/// Opens `path` for binary reading.
FilePtr open_read(const std::string& path);

uint64_t file_size(std::FILE* f, const std::string& path);

/// Reads exactly `bytes` bytes; a short read is reported as a truncated file.
void read_exact(std::FILE* f, void* buf, size_t bytes, const std::string& path);

/// A file written front to back. close() flushes and reports errors; the destructor
/// closes silently (on the error paths that skipped close()).
class OutputFile {
public:
    explicit OutputFile(std::string path);
    void write(const void* data, size_t bytes);
    void close();
    const std::string& path() const { return path_; }

private:
    std::string path_;
    FilePtr file_;
};

}  // namespace brewery::index_io

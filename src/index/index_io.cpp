#include "index/index_io.hpp"

#include "util/error.hpp"

#include <cerrno>
#include <sys/stat.h>
#include <utility>

namespace brewery::index_io {

FilePtr open_read(const std::string& path) {
    FilePtr f(std::fopen(path.c_str(), "rb"));
    if (!f) fail("cannot open '%s': %s", path.c_str(), errno_message(errno).c_str());
    return f;
}

uint64_t file_size(std::FILE* f, const std::string& path) {
    struct stat st {};
    if (fstat(fileno(f), &st) != 0) fail("cannot stat '%s': %s", path.c_str(), errno_message(errno).c_str());
    if (!S_ISREG(st.st_mode)) fail("'%s' is not a regular file", path.c_str());
    return static_cast<uint64_t>(st.st_size);
}

void read_exact(std::FILE* f, void* buf, size_t bytes, const std::string& path) {
    if (std::fread(buf, 1, bytes, f) == bytes) return;
    if (std::ferror(f)) fail("error reading '%s': %s", path.c_str(), errno_message(errno).c_str());
    fail("'%s' is truncated", path.c_str());
}

OutputFile::OutputFile(std::string path) : path_(std::move(path)), file_(std::fopen(path_.c_str(), "wb")) {
    if (!file_) fail("cannot create '%s': %s", path_.c_str(), errno_message(errno).c_str());
}

void OutputFile::write(const void* data, size_t bytes) {
    if (std::fwrite(data, 1, bytes, file_.get()) != bytes)
        fail("error writing '%s': %s", path_.c_str(), errno_message(errno).c_str());
}

void OutputFile::close() {
    if (!file_) return;
    std::FILE* f = file_.release();
    const bool flushed = std::fflush(f) == 0;
    const int flush_errno = errno;
    if (std::fclose(f) != 0 || !flushed)
        fail("error writing '%s': %s", path_.c_str(), errno_message(flushed ? errno : flush_errno).c_str());
}

}  // namespace brewery::index_io

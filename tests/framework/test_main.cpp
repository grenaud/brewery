#include "test.hpp"

#include <zlib.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unistd.h>

#ifndef BREWERY_TEST_DATA_DIR
#error "BREWERY_TEST_DATA_DIR must be defined by the build"
#endif

namespace brewery_test {

namespace {

int g_failures_in_test = 0;

}  // namespace

std::vector<TestCase>& registry() {
    static std::vector<TestCase> tests;
    return tests;
}

void record_failure(const char* file, int line, const std::string& message) {
    ++g_failures_in_test;
    std::cerr << "    " << file << ":" << line << ": FAILED " << message << "\n";
}

TempDir::TempDir() {
    std::string tmpl = (std::filesystem::temp_directory_path() / "brewery_test.XXXXXX").string();
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    if (!mkdtemp(buf.data())) throw std::runtime_error("mkdtemp failed");
    path_ = buf.data();
}

TempDir::~TempDir() {
    std::error_code ec;
    std::filesystem::remove_all(path_, ec);
}

void write_file(const std::string& path, const std::string& content) {
    std::ofstream out(path, std::ios::binary);
    out.write(content.data(), static_cast<std::streamsize>(content.size()));
    if (!out) throw std::runtime_error("cannot write " + path);
}

std::string read_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot read " + path);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

void write_gzip(const std::string& path, const std::string& content) {
    gzFile f = gzopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write " + path);
    if (!content.empty() && gzwrite(f, content.data(), static_cast<unsigned>(content.size())) <= 0) {
        gzclose(f);
        throw std::runtime_error("gzwrite failed for " + path);
    }
    if (gzclose(f) != Z_OK) throw std::runtime_error("gzclose failed for " + path);
}

std::string data_dir() { return BREWERY_TEST_DATA_DIR; }

}  // namespace brewery_test

int main(int argc, char** argv) {
    using namespace brewery_test;
    std::vector<std::string> prefixes, files;
    bool list = false;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--list") == 0) {
            list = true;
        } else if (std::strcmp(argv[i], "--file") == 0 && i + 1 < argc) {
            files.emplace_back(argv[++i]);
        } else if (argv[i][0] == '-') {
            std::cerr << "usage: " << argv[0] << " [--list] [--file SOURCE.cpp]... [NAME-PREFIX]...\n";
            return 2;
        } else {
            prefixes.emplace_back(argv[i]);
        }
    }

    int n_run = 0, n_failed = 0;
    for (const TestCase& t : registry()) {
        bool selected = prefixes.empty() && files.empty();
        for (const std::string& p : prefixes)
            if (std::strncmp(t.name, p.c_str(), p.size()) == 0) selected = true;
        for (const std::string& f : files)
            if (std::filesystem::path(t.file).filename() == f) selected = true;
        if (!selected) continue;
        if (list) {
            std::cout << t.name << "\n";
            continue;
        }
        ++n_run;
        g_failures_in_test = 0;
        try {
            t.fn();
        } catch (const AbortTest&) {
        } catch (const std::exception& e) {
            record_failure(t.file, t.line, std::string("uncaught exception: ") + e.what());
        } catch (...) {
            record_failure(t.file, t.line, "uncaught unknown exception");
        }
        if (g_failures_in_test) {
            ++n_failed;
            std::cerr << "[FAIL] " << t.name << "\n";
        } else {
            std::cerr << "[ ok ] " << t.name << "\n";
        }
    }
    if (list) return 0;
    if (n_run == 0) {
        std::cerr << "no test matched\n";
        return 1;
    }
    std::cerr << n_run - n_failed << "/" << n_run << " test cases passed\n";
    return n_failed ? 1 : 0;
}

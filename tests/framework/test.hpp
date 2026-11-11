// Minimal unit-test framework (no third-party code).
//
//   TEST_CASE("io.reads.pairing") { CHECK(x); CHECK_EQ(a, b); REQUIRE(ptr); CHECK_THROWS_AS(f(), Error); }
//
// CHECK* record a failure and continue; REQUIRE* abort the current test case.
// The runner (test_main.cpp) runs every test whose name starts with one of the
// prefixes given on the command line, or that is defined in a source file named
// with --file test_x.cpp (all tests if neither is given); --list prints names.
#pragma once

#include <cstdint>
#include <filesystem>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace brewery_test {

using TestFn = void (*)();

struct TestCase {
    const char* name;
    TestFn fn;
    const char* file;
    int line;
};

std::vector<TestCase>& registry();

struct Registrar {
    Registrar(const char* name, TestFn fn, const char* file, int line) { registry().push_back({name, fn, file, line}); }
};

/// Thrown by REQUIRE to abort a test case.
struct AbortTest {};

void record_failure(const char* file, int line, const std::string& message);

template <typename T>
std::string show(const T& v) {
    if constexpr (std::is_same_v<T, std::string> || std::is_convertible_v<T, const char*>) {
        return "\"" + std::string(v) + "\"";
    } else if constexpr (std::is_same_v<T, char>) {
        return std::string("'") + v + "'";
    } else if constexpr (std::is_same_v<T, bool>) {
        return v ? "true" : "false";
    } else if constexpr (std::is_enum_v<T>) {
        return std::to_string(static_cast<long long>(v));
    } else if constexpr (std::is_same_v<T, uint8_t> || std::is_same_v<T, int8_t>) {
        return std::to_string(static_cast<int>(v));
    } else {
        std::ostringstream os;
        os << v;
        return os.str();
    }
}

template <typename A, typename B>
bool check_eq(const A& a, const B& b, const char* ea, const char* eb, const char* file, int line) {
    if (a == b) return true;
    record_failure(file, line, std::string("CHECK_EQ(") + ea + ", " + eb + ")\n      left:  " + show(a) +
                                   "\n      right: " + show(b));
    return false;
}

/// Temporary directory removed (recursively) on destruction.
class TempDir {
public:
    TempDir();
    ~TempDir();
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;
    const std::filesystem::path& path() const { return path_; }
    std::string file(const std::string& name) const { return (path_ / name).string(); }

private:
    std::filesystem::path path_;
};

/// Writes `content` to `path` (binary); throws on failure.
void write_file(const std::string& path, const std::string& content);
std::string read_file(const std::string& path);
/// Writes `content` gzip-compressed (plain gzip, not BGZF).
void write_gzip(const std::string& path, const std::string& content);

/// Directory with the checked-in test data (tests/data), set by CMake.
std::string data_dir();

}  // namespace brewery_test

#define BT_CAT2(a, b) a##b
#define BT_CAT(a, b) BT_CAT2(a, b)

#define TEST_CASE(name)                                                                                   \
    static void BT_CAT(bt_test_fn_, __LINE__)();                                                          \
    static const ::brewery_test::Registrar BT_CAT(bt_test_reg_, __LINE__)(name, &BT_CAT(bt_test_fn_, __LINE__), \
                                                                          __FILE__, __LINE__);             \
    static void BT_CAT(bt_test_fn_, __LINE__)()

#define CHECK(cond)                                                                       \
    do {                                                                                  \
        if (!(cond)) ::brewery_test::record_failure(__FILE__, __LINE__, "CHECK(" #cond ")"); \
    } while (0)

#define REQUIRE(cond)                                                                        \
    do {                                                                                     \
        if (!(cond)) {                                                                       \
            ::brewery_test::record_failure(__FILE__, __LINE__, "REQUIRE(" #cond ")");        \
            throw ::brewery_test::AbortTest{};                                               \
        }                                                                                    \
    } while (0)

#define CHECK_EQ(a, b) ((void)::brewery_test::check_eq((a), (b), #a, #b, __FILE__, __LINE__))

#define REQUIRE_EQ(a, b)                                                                    \
    do {                                                                                    \
        if (!::brewery_test::check_eq((a), (b), #a, #b, __FILE__, __LINE__))                \
            throw ::brewery_test::AbortTest{};                                              \
    } while (0)

#define CHECK_THROWS_AS(expr, exc_type)                                                                    \
    do {                                                                                                   \
        bool bt_caught_ = false;                                                                           \
        try {                                                                                              \
            (void)(expr);                                                                                  \
        } catch (const exc_type&) {                                                                        \
            bt_caught_ = true;                                                                             \
        } catch (...) {                                                                                    \
        }                                                                                                  \
        if (!bt_caught_)                                                                                   \
            ::brewery_test::record_failure(__FILE__, __LINE__, "CHECK_THROWS_AS(" #expr ", " #exc_type ")"); \
    } while (0)

#define CHECK_NOTHROW(expr)                                                                         \
    do {                                                                                            \
        try {                                                                                       \
            (void)(expr);                                                                           \
        } catch (const std::exception& bt_e_) {                                                     \
            ::brewery_test::record_failure(__FILE__, __LINE__,                                      \
                                           std::string("CHECK_NOTHROW(" #expr "): ") + bt_e_.what()); \
        }                                                                                           \
    } while (0)

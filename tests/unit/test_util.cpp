#include "util/dna.hpp"
#include "util/error.hpp"
#include "util/timer.hpp"

#include "test.hpp"

using namespace brewery;

TEST_CASE("util.dna.nt4_codes") {
    CHECK_EQ(dna::nt4('A'), 0);
    CHECK_EQ(dna::nt4('c'), 1);
    CHECK_EQ(dna::nt4('G'), 2);
    CHECK_EQ(dna::nt4('t'), 3);
    CHECK_EQ(dna::nt4('N'), 4);
    CHECK_EQ(dna::nt4('R'), 4);
    CHECK_EQ(dna::nt4('.'), 4);
    // RY = low bit: A,G -> 0 ; C,T -> 1
    CHECK_EQ(dna::nt4('A') & 1, 0);
    CHECK_EQ(dna::nt4('G') & 1, 0);
    CHECK_EQ(dna::nt4('C') & 1, 1);
    CHECK_EQ(dna::nt4('T') & 1, 1);
}

TEST_CASE("util.dna.normalize") {
    CHECK_EQ(dna::normalize('a'), 'A');
    CHECK_EQ(dna::normalize('u'), 'T');
    CHECK_EQ(dna::normalize('r'), 'R');
    CHECK_EQ(dna::normalize('.'), 'N');
    CHECK_EQ(dna::normalize('='), 'N');
    CHECK_EQ(dna::normalize('X'), 'N');
    CHECK_EQ(dna::normalize('-'), 'N');
}

TEST_CASE("util.dna.reverse_complement") {
    std::string s = "ACGTNRYKMSWBDHV";
    dna::reverse_complement(s);
    CHECK_EQ(s, std::string("BDHVWSKMRYNACGT"));
    dna::reverse_complement(s);
    CHECK_EQ(s, std::string("ACGTNRYKMSWBDHV"));
    CHECK_EQ(dna::reverse_complement_copy("AACCGGTT"), std::string("AACCGGTT"));
    CHECK_EQ(dna::reverse_complement_copy("AAAC"), std::string("GTTT"));
    CHECK_EQ(dna::reverse_complement_copy(""), std::string(""));
}

TEST_CASE("util.error.messages") {
    CHECK_EQ(strprintf("%s=%d", "x", 42), std::string("x=42"));
    const std::string longer(2000, 'z');
    CHECK_EQ(strprintf("%s", longer.c_str()).size(), size_t{2000});
    bool caught = false;
    try {
        fail("bad %s", "thing");
    } catch (const Error& e) {
        caught = std::string(e.what()) == "bad thing";
    }
    CHECK(caught);
    CHECK(!errno_message(2).empty());
}

TEST_CASE("util.timer.monotonic") {
    WallTimer t;
    CHECK(t.seconds() >= 0.0);
    CHECK(process_cpu_seconds() >= 0.0);
    CHECK(peak_rss_kb() > 0);
}

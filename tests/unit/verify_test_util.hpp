// Helpers for the verification tests: 2-bit code conversions and a writer for bwa's
// reference files (<prefix>.pac/.ann/.amb), so the tests load a Reference exactly as the
// aligner does.
#pragma once

#include "test.hpp"
#include "util/dna.hpp"

#include <cstdint>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

namespace verify_test {

inline std::vector<uint8_t> codes(const std::string& s) {
    std::vector<uint8_t> v(s.size());
    for (size_t i = 0; i < s.size(); ++i) v[i] = brewery::dna::nt4(s[i]);
    return v;
}

inline std::string letters(const std::vector<uint8_t>& v) {
    std::string s(v.size(), 'N');
    for (size_t i = 0; i < v.size(); ++i) s[i] = "ACGTN"[v[i] > 3 ? 4 : v[i]];
    return s;
}

inline std::vector<uint8_t> revcomp(const std::vector<uint8_t>& v) {
    std::vector<uint8_t> r(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
        const uint8_t c = v[v.size() - 1 - i];
        r[i] = c > 3 ? c : static_cast<uint8_t>(3 - c);
    }
    return r;
}

inline std::vector<uint8_t> random_codes(std::mt19937& rng, size_t n) {
    std::vector<uint8_t> v(n);
    for (auto& c : v) c = static_cast<uint8_t>(rng() & 3);
    return v;
}

struct Contig {
    std::string name;
    std::string seq;  ///< ACGT plus N/IUPAC runs, which become holes as in bwa
};

/// Writes <prefix>.pac/.ann/.amb as `bwa index` does (bntseq.c add1/bns_dump): every
/// non-ACGT character is a hole base, a run of one character is one hole, and hole bases
/// get pseudo-random codes in the .pac. Returns the forward text F as 2-bit codes.
inline std::vector<uint8_t> write_bwa_reference(const std::string& prefix, const std::vector<Contig>& contigs,
                                                uint32_t seed = 11) {
    std::mt19937 rng(seed);
    std::vector<uint8_t> f;
    std::string ann, amb_lines;
    int n_holes = 0;
    for (const Contig& c : contigs) {
        const int64_t offset = static_cast<int64_t>(f.size());
        int n_ambs = 0;
        int64_t hole_beg = -1;
        char hole_char = 0;
        auto close_hole = [&](int64_t end) {
            if (hole_beg < 0) return;
            amb_lines += std::to_string(hole_beg) + " " + std::to_string(end - hole_beg) + " " + hole_char + "\n";
            hole_beg = -1;
        };
        for (size_t i = 0; i < c.seq.size(); ++i) {
            const char ch = c.seq[i];
            uint8_t code = brewery::dna::nt4(ch);
            const int64_t pos = static_cast<int64_t>(f.size());
            if (code > 3) {
                if (hole_beg < 0 || ch != hole_char) {
                    close_hole(pos);
                    hole_beg = pos;
                    hole_char = ch;
                    ++n_ambs;
                    ++n_holes;
                }
                code = static_cast<uint8_t>(rng() & 3);
            } else {
                close_hole(pos);
            }
            f.push_back(code);
        }
        close_hole(static_cast<int64_t>(f.size()));
        ann += "0 " + c.name + " (null)\n" + std::to_string(offset) + " " + std::to_string(c.seq.size()) + " " +
               std::to_string(n_ambs) + "\n";
    }
    const int64_t l_pac = static_cast<int64_t>(f.size());
    brewery_test::write_file(prefix + ".ann",
                             std::to_string(l_pac) + " " + std::to_string(contigs.size()) + " 11\n" + ann);
    brewery_test::write_file(prefix + ".amb", std::to_string(l_pac) + " " + std::to_string(contigs.size()) + " " +
                                                  std::to_string(n_holes) + "\n" + amb_lines);
    std::string pac(static_cast<size_t>((l_pac + 3) / 4), '\0');
    for (int64_t p = 0; p < l_pac; ++p)
        pac[static_cast<size_t>(p >> 2)] = static_cast<char>(static_cast<uint8_t>(pac[static_cast<size_t>(p >> 2)]) |
                                                             f[static_cast<size_t>(p)] << ((~p & 3) << 1));
    if (l_pac % 4 == 0) pac += '\0';
    pac += static_cast<char>(l_pac % 4);
    brewery_test::write_file(prefix + ".pac", pac);
    return f;
}

}  // namespace verify_test

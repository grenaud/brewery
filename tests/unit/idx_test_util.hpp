// Shared helpers for the index tests (test_idx_*.cpp): random references with bwa's N
// handling reproduced independently, a naive suffix array of T$, and index builds.
#pragma once

#include "test.hpp"

#include "index/ry_index.hpp"
#include "util/error.hpp"
#include "util/log.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <random>
#include <string>
#include <utility>
#include <vector>

/// Records a test failure with a printf-style message.
#define IDX_FAIL(...) ::brewery_test::record_failure(__FILE__, __LINE__, ::brewery::strprintf(__VA_ARGS__))

namespace brewery_test::idx {

inline unsigned long long ull(uint64_t v) { return static_cast<unsigned long long>(v); }

struct Contig {
    std::string name;
    std::string comment;
    std::string seq;  // raw FASTA characters, case and IUPAC codes kept
};

/// A run of one raw non-ACGT character inside one contig (a bwa .amb hole).
struct Hole {
    int64_t offset;
    int64_t len;
};

/// What bwa makes of a FASTA: forward codes F (non-ACGT replaced by lrand48()&3 after
/// srand48(11), in file order) and the holes.
struct Expected {
    std::vector<Contig> contigs;
    std::vector<int64_t> offsets;
    std::vector<uint8_t> fwd;
    std::vector<Hole> holes;
};

inline int nt4(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

inline Expected expected_reference(std::vector<Contig> contigs) {
    Expected e;
    srand48(11);
    for (const Contig& c : contigs) {
        e.offsets.push_back(static_cast<int64_t>(e.fwd.size()));
        char last = 0;
        for (char ch : c.seq) {
            int code = nt4(ch);
            if (code == 4) {
                if (ch == last) {
                    ++e.holes.back().len;
                } else {
                    e.holes.push_back({static_cast<int64_t>(e.fwd.size()), 1});
                }
                code = static_cast<int>(lrand48() & 3);
            }
            last = ch;
            e.fwd.push_back(static_cast<uint8_t>(code));
        }
    }
    e.contigs = std::move(contigs);
    return e;
}

inline std::string to_fasta(const std::vector<Contig>& contigs, size_t width) {
    std::string out;
    for (const Contig& c : contigs) {
        out += '>' + c.name;
        if (!c.comment.empty()) out += ' ' + c.comment;
        out += '\n';
        for (size_t i = 0; i < c.seq.size(); i += width) out += c.seq.substr(i, width) + '\n';
    }
    return out;
}

/// Minimal FASTA parser for the checked-in fixtures (no blank lines, no '\r').
inline std::vector<Contig> parse_fasta(const std::string& text) {
    std::vector<Contig> contigs;
    size_t pos = 0;
    while (pos < text.size()) {
        size_t eol = text.find('\n', pos);
        if (eol == std::string::npos) eol = text.size();
        const std::string line = text.substr(pos, eol - pos);
        pos = eol + 1;
        if (!line.empty() && line[0] == '>') {
            Contig c;
            const size_t space = line.find_first_of(" \t");
            c.name = line.substr(1, space == std::string::npos ? std::string::npos : space - 1);
            if (space != std::string::npos) c.comment = line.substr(space + 1);
            contigs.push_back(std::move(c));
        } else if (!contigs.empty()) {
            contigs.back().seq += line;
        }
    }
    return contigs;
}

/// Random multi-contig reference: mixed case, runs of N and n (adjacent runs of different
/// characters are separate holes), other IUPAC codes, contigs of length 0, 1 and 2, and
/// some repeated segments so that SA intervals of long patterns are not all singletons.
inline std::vector<Contig> random_contigs(std::mt19937_64& rng, int n_contigs, int max_len) {
    static const char kIupac[] = "RYKMSWBDHVN-";
    std::vector<Contig> contigs;
    std::string previous;
    for (int i = 0; i < n_contigs; ++i) {
        Contig c;
        c.name = "ctg" + std::to_string(i);
        if (rng() % 3 == 0) c.comment = "random contig " + std::to_string(i);
        int len = static_cast<int>(rng() % static_cast<uint64_t>(max_len + 1));
        if (i % 7 == 3) len = static_cast<int>(rng() % 3);  // 0, 1 or 2 bases
        while (static_cast<int>(c.seq.size()) < len) {
            const uint64_t r = rng() % 100;
            if (r < 3) {
                c.seq.append(1 + rng() % 20, rng() % 2 ? 'N' : 'n');
            } else if (r < 5) {
                c.seq += kIupac[rng() % (sizeof kIupac - 1)];
            } else if (r < 7 && previous.size() > 40) {
                const size_t from = rng() % (previous.size() - 30);
                c.seq += previous.substr(from, 10 + rng() % 20);
            } else {
                const bool lower = rng() % 10 == 0;
                c.seq += (lower ? "acgt" : "ACGT")[rng() % 4];
            }
        }
        c.seq.resize(static_cast<size_t>(len));
        if (!c.seq.empty()) previous = c.seq;
        contigs.push_back(std::move(c));
    }
    return contigs;
}

/// RY text T = RY(F) . RYrc(RY(F)) (no sentinel).
inline std::vector<uint8_t> ry_text(const std::vector<uint8_t>& fwd) {
    const size_t l = fwd.size();
    std::vector<uint8_t> t(2 * l);
    for (size_t i = 0; i < l; ++i) {
        t[i] = fwd[i] & 1;
        t[2 * l - 1 - i] = static_cast<uint8_t>((fwd[i] & 1) ^ 1);
    }
    return t;
}

/// Suffix array of t$ ($ smaller than every symbol) by prefix doubling; SA[0] = t.size().
inline std::vector<uint64_t> naive_sa(const std::vector<uint8_t>& t) {
    const size_t n = t.size() + 1;
    std::vector<uint64_t> sa(n), rank(n), next(n);
    for (size_t i = 0; i < n; ++i) {
        sa[i] = i;
        rank[i] = i < t.size() ? t[i] + 1u : 0u;
    }
    for (size_t k = 1;; k <<= 1) {
        auto key = [&](uint64_t i) { return std::make_pair(rank[i], i + k < n ? rank[i + k] + 1 : 0); };
        std::sort(sa.begin(), sa.end(), [&](uint64_t a, uint64_t b) { return key(a) < key(b); });
        next[sa[0]] = 0;
        for (size_t i = 1; i < n; ++i) next[sa[i]] = next[sa[i - 1]] + (key(sa[i - 1]) < key(sa[i]) ? 1 : 0);
        rank.swap(next);
        if (rank[sa[n - 1]] == n - 1) break;
    }
    return sa;
}

/// The naive FM view of t$: BWT by row (-1 for $), cumulative counts, primary.
struct NaiveFm {
    std::vector<uint8_t> text;
    std::vector<uint64_t> sa;
    std::vector<int> bwt;
    std::vector<uint64_t> occ[2];  // occ[c][k] = count of c in bwt[0..k]
    uint64_t primary = 0;
    uint64_t n_r = 0;

    explicit NaiveFm(std::vector<uint8_t> t) : text(std::move(t)), sa(naive_sa(text)) {
        const size_t rows = sa.size();
        bwt.resize(rows);
        occ[0].resize(rows);
        occ[1].resize(rows);
        uint64_t cnt[2] = {0, 0};
        for (size_t r = 0; r < rows; ++r) {
            bwt[r] = sa[r] == 0 ? -1 : text[sa[r] - 1];
            if (sa[r] == 0) primary = r;
            if (bwt[r] >= 0) ++cnt[bwt[r]];
            occ[0][r] = cnt[0];
            occ[1][r] = cnt[1];
        }
        n_r = static_cast<uint64_t>(std::count(text.begin(), text.end(), 0));
    }

    /// Occurrences of p in the text (overlapping), the backward-search count.
    uint64_t count(const std::vector<uint8_t>& p) const {
        if (p.size() > text.size()) return 0;
        uint64_t c = 0;
        for (size_t i = 0; i + p.size() <= text.size(); ++i)
            if (std::equal(p.begin(), p.end(), text.begin() + static_cast<std::ptrdiff_t>(i))) ++c;
        return c;
    }
};

/// Writes `contigs` as FASTA under `dir` and builds the index; returns the prefix.
inline std::string build(const TempDir& dir, const std::string& name, const std::vector<Contig>& contigs,
                         const brewery::IndexBuildOptions& opt = {}, size_t width = 60) {
    const std::string fasta = dir.file(name + ".fa");
    write_file(fasta, to_fasta(contigs, width));
    const std::string prefix = dir.file(name);
    const brewery::LogLevel level = brewery::log_level();
    brewery::set_log_level(brewery::LogLevel::Error);
    try {
        brewery::build_index(fasta, prefix, opt);
    } catch (...) {
        brewery::set_log_level(level);
        throw;
    }
    brewery::set_log_level(level);
    return prefix;
}

inline brewery::IndexBuildOptions options(const std::string& algorithm, uint32_t sa_interval = 32) {
    brewery::IndexBuildOptions o;
    o.algorithm = algorithm;
    o.sa_interval = sa_interval;
    return o;
}

/// Runs `cmd` through the shell; true if it exited with status 0.
inline bool run(const std::string& cmd) { return std::system(cmd.c_str()) == 0; }

}  // namespace brewery_test::idx

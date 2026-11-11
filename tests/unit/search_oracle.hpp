// Test helpers for the RY search: a brute-force enumerator of bwa's admissible alignment
// set in RY space, read simulation, reference loading and a reference copy of
// bwa_cal_maxdiff.
//
// The oracle is written from the definition of the admissible set (spec §3.10 A1-A4, A6),
// not from the search: it aligns S end to end against the text itself, with no index.
#pragma once

#include "util/dna.hpp"

#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>
#include <tuple>
#include <vector>

namespace brewery_test {

/// Multiplier for the number of random reads in the search tests: BREWERY_TEST_SCALE=<n>
/// (default 1, which keeps `ctest` fast; 4 or more for a thorough run).
inline int test_scale() {
    const char* v = std::getenv("BREWERY_TEST_SCALE");
    const int n = v ? std::atoi(v) : 1;
    return n > 0 ? n : 1;
}

/// bwa_cal_maxdiff(len, 0.02, fnr) (bwtaln.c:42-54), fnr passed as bwa's float.
inline int bwa_maxdiff(int len, float fnr) {
    const double thres = fnr;
    const double elambda = std::exp(-len * 0.02);
    double sum = elambda, y = 1.0;
    int x = 1;
    for (int k = 1; k < 1000; ++k) {
        y *= len * 0.02;
        x *= k;
        sum += elambda * y / x;
        if (1.0 - sum < thres) return k;
    }
    return 2;
}

/// The constraints that define bwa's admissible set A(read) (spec §3.10), in RY space.
struct OracleParams {
    int max_diff = 4;
    int max_gapo = 2;
    int max_gape = 6;
    bool gape_mode = true;
    int indel_end_skip = 5;
    bool log_gap = false;
    int seed_len = 0;       ///< seed active if 0 < seed_len < len
    int max_seed_diff = 2;
    /// The seed region is the set of check positions x >= len - seed_len + seed_shift
    /// (x = index of the S symbol consumed next; for a deletion the S symbol after it).
    int seed_shift = 0;
    /// The search's RY budget (ry_max_diff): at most this many RY differences (RY mismatches,
    /// counted by the ry_mismatch rule, plus gap opens and, in GAPE mode, extensions); < 0: none.
    int max_ry_diff = -1;
};

/// One admissible locus: S aligns to T[pos, pos + len + n_del - n_ins).
struct Locus {
    uint64_t pos = 0;
    int n_ins = 0, n_del = 0;
    bool operator<(const Locus& o) const { return std::tie(pos, n_ins, n_del) < std::tie(o.pos, o.n_ins, o.n_del); }
    bool operator==(const Locus& o) const { return pos == o.pos && n_ins == o.n_ins && n_del == o.n_del; }
};

/// For each admissible locus: the lowest RY score over its admissible alignments.
using LocusScores = std::map<Locus, int>;

/// Brute-force enumeration of A(read) by dynamic programming over every alignment end q in
/// T. `s`: the search string in RY (0/1, values > 1 are N). An alignment is processed from
/// S[len-1] down to S[0] (as the search does) and is a sequence of operations
///   M: S[x] against a text symbol (mismatch if different or N);
///   I: S[x] inserted (gap open after M or at the start, extension after I);
///   D: one text symbol deleted before S[x] is consumed (open after M, extension after D);
/// where x is the index of the next unconsumed S symbol. A gap operation needs
/// x >= iskip + t and len - x >= iskip + t, t = gap operations so far (-L: int_log2(t)/2+1).
/// diffs = mismatches + gap opens (+ extensions in GAPE mode) <= max_diff, gap opens <=
/// max_gapo, extensions <= max_gape; with a seed, at most max_seed_diff differences in the
/// seed region. Alignments end when S[0] is consumed, so they never end with a deletion
/// (A6). For each state only the fewest mismatches are kept: every constraint is monotone
/// in the mismatch count.
///
/// admissible_loci_ry takes the column rule as functors: mismatch(text symbol, S symbol)
/// and is_n(S symbol) (an N always mismatches and more than max_diff Ns admit nothing), so
/// the same enumeration also gives the DNA-level set of the search's text mode. With
/// op.max_ry_diff >= 0, ry_mismatch(text symbol, S symbol) marks the mismatches that are RY
/// differences (an N always is), tracked as one more state dimension; the scores count
/// `mismatch` only.
template <class Mismatch, class RyMismatch, class IsN>
LocusScores admissible_loci_ry(const std::vector<uint8_t>& text, const uint8_t* s, int len, const OracleParams& op,
                               Mismatch mismatch, RyMismatch ry_mismatch, IsN is_n, int s_mm = 30, int s_gapo = 110,
                               int s_gape = 40) {
    LocusScores out;
    const int D = op.max_diff;
    const int K = op.max_ry_diff;
    if (len <= 0 || D < 0) return out;
    if (std::count_if(s, s + len, is_n) > (K >= 0 ? std::min(D, K) : D)) return out;

    const int GO = std::min(op.max_gapo, D);
    const int G = op.gape_mode ? std::min(D, op.max_gapo + op.max_gape) : op.max_gapo + op.max_gape;
    const int NGO = GO + 1, NG = G + 1, NR = K >= 0 ? K + 1 : 1;
    enum { M = 0, I = 1, Del = 2 };
    const auto idx = [&](int st, int go, int ni, int nd, int r) {
        return (((st * NGO + go) * NG + ni) * NG + nd) * NR + r;
    };
    const int n_cells = 3 * NGO * NG * NG * NR;
    constexpr uint8_t kInf = 255;
    struct Cell {
        int st, go, ni, nd, r;
    };
    std::vector<Cell> decode(n_cells);
    for (int st = 0; st < 3; ++st)
        for (int go = 0; go < NGO; ++go)
            for (int ni = 0; ni < NG; ++ni)
                for (int nd = 0; nd < NG; ++nd)
                    for (int r = 0; r < NR; ++r) decode[idx(st, go, ni, nd, r)] = Cell{st, go, ni, nd, r};

    const bool seeded = op.seed_len > 0 && op.seed_len < len;
    const int seed_from = seeded ? len - op.seed_len + op.seed_shift : INT_MAX;
    const auto log2i = [](int v) {
        int c = 0;
        while (v > 1) v >>= 1, ++c;
        return c;
    };
    const auto margin_ok = [&](int x, int n_gaps) {
        const int t = op.log_gap ? log2i(n_gaps) / 2 + 1 : n_gaps;
        return x >= op.indel_end_skip + t && len - x >= op.indel_end_skip + t;
    };
    // Whether a state with these counters, reached by an operation at x, is admissible.
    const auto diffs_ok = [&](int mm, int go, int ge, int x, bool is_diff, int r) {
        const int d = mm + go + (op.gape_mode ? ge : 0);
        if (d > D) return false;
        if (K >= 0 && r + go + (op.gape_mode ? ge : 0) > K) return false;
        return !is_diff || x < seed_from || d <= op.max_seed_diff;
    };

    std::vector<uint8_t> cur(n_cells, kInf), nxt(n_cells, kInf);
    std::vector<int> act, nact;
    const auto relax = [](std::vector<uint8_t>& v, std::vector<int>& list, int c, int mm) {
        if (v[c] == kInf) list.push_back(c);
        if (mm < v[c]) v[c] = static_cast<uint8_t>(mm);
    };

    const int64_t n = static_cast<int64_t>(text.size());
    for (int64_t q = 0; q <= n; ++q) {
        for (int c : act) cur[c] = kInf;
        act.clear();
        relax(cur, act, idx(M, 0, 0, 0, 0), 0);
        int i = len;
        for (; i >= 1 && !act.empty(); --i) {
            const int x = i - 1;
            const auto text_left = [&](const Cell& c) { return q - (len - i) + c.ni - c.nd; };
            // Deletions stay in layer i; process by increasing n_del so that every source
            // is final before its successors are derived.
            for (int nd = 0; nd < G; ++nd) {
                for (size_t a = 0; a < act.size(); ++a) {
                    const Cell c = decode[act[a]];
                    if (c.nd != nd || c.st == I) continue;
                    const int mm = cur[act[a]];
                    const int ge = c.ni + c.nd - c.go;
                    if (text_left(c) < 1 || !margin_ok(x, c.go + ge)) continue;
                    int go2 = c.go, ge2 = ge;
                    if (c.st == M) {
                        if (++go2 > GO || go2 > op.max_gapo) continue;
                    } else if (++ge2 > op.max_gape) {
                        continue;
                    }
                    if (c.ni + nd + 1 > G || !diffs_ok(mm, go2, ge2, x, true, c.r)) continue;
                    relax(cur, act, idx(Del, go2, c.ni, nd + 1, c.r), mm);
                }
            }
            // M and I consume S[x] and lead to layer i - 1.
            for (int a : nact) nxt[a] = kInf;
            nact.clear();
            for (int a : act) {
                const Cell c = decode[a];
                const int mm = cur[a];
                const int ge = c.ni + c.nd - c.go;
                const int64_t j = text_left(c);
                if (j >= 1) {
                    const bool mis = is_n(s[x]) || mismatch(text[j - 1], s[x]);
                    const int r2 = c.r + (K >= 0 && (is_n(s[x]) || ry_mismatch(text[j - 1], s[x])) ? 1 : 0);
                    if (diffs_ok(mm + mis, c.go, ge, x, mis, r2) && r2 < NR)
                        relax(nxt, nact, idx(M, c.go, c.ni, c.nd, r2), mm + mis);
                }
                if (c.st != Del && margin_ok(x, c.go + ge) && c.ni + c.nd + 1 <= G) {
                    int go2 = c.go, ge2 = ge;
                    bool ok = true;
                    if (c.st == M)
                        ok = ++go2 <= GO && go2 <= op.max_gapo;
                    else
                        ok = ++ge2 <= op.max_gape;
                    if (ok && diffs_ok(mm, go2, ge2, x, true, c.r)) relax(nxt, nact, idx(I, go2, c.ni + 1, c.nd, c.r), mm);
                }
            }
            for (int a : act) cur[a] = kInf;
            act.clear();
            std::swap(cur, nxt);
            std::swap(act, nact);
        }
        if (i != 0) continue;
        for (int a : act) {
            const Cell c = decode[a];
            const int ge = c.ni + c.nd - c.go;
            const int score = cur[a] * s_mm + c.go * s_gapo + ge * s_gape;
            const Locus key{static_cast<uint64_t>(q - len + c.ni - c.nd), c.ni, c.nd};
            const auto it = out.find(key);
            if (it == out.end() || score < it->second) out[key] = score;
        }
    }
    for (int c : act) cur[c] = kInf;
    return out;
}

/// admissible_loci_ry where every mismatch is an RY difference.
template <class Mismatch, class IsN>
LocusScores admissible_loci_with(const std::vector<uint8_t>& text, const uint8_t* s, int len, const OracleParams& op,
                                 Mismatch mismatch, IsN is_n, int s_mm = 30, int s_gapo = 110, int s_gape = 40) {
    return admissible_loci_ry(text, s, len, op, mismatch, mismatch, is_n, s_mm, s_gapo, s_gape);
}

/// The RY admissible set: `text` and `s` in RY (0/1; s values > 1 are N).
inline LocusScores admissible_loci(const std::vector<uint8_t>& text, const uint8_t* s, int len,
                                   const OracleParams& op, int s_mm = 30, int s_gapo = 110,
                                   int s_gape = 40) {
    return admissible_loci_with(
        text, s, len, op, [](uint8_t t, uint8_t x) { return t != x; }, [](uint8_t x) { return x > 1; }, s_mm, s_gapo,
        s_gape);
}

// ---------------------------------------------------------------------------------------
// Read simulation
// ---------------------------------------------------------------------------------------

inline std::string random_dna(std::mt19937_64& rng, size_t n) {
    static const char kBases[] = "ACGT";
    std::string s(n, 'A');
    for (auto& c : s) c = kBases[rng() & 3];
    return s;
}

/// Random reference with some structure: random sequence, a diverged copy of an earlier
/// segment (a NUMT-like paralog) and a tandem repeat.
inline std::string random_reference(std::mt19937_64& rng, size_t n) {
    std::string ref = random_dna(rng, n);
    if (n < 400) return ref;
    // Diverged copy of a 100-300 bp segment.
    const size_t seg = 100 + rng() % 201;
    const size_t from = rng() % (n - seg), to = rng() % (n - seg);
    std::string copy = ref.substr(from, seg);
    for (auto& c : copy)
        if (rng() % 25 == 0) c = "ACGT"[rng() & 3];
    ref.replace(to, seg, copy);
    // Tandem repeat of a 1-6 bp unit.
    const std::string unit = random_dna(rng, 1 + rng() % 6);
    std::string rep;
    while (rep.size() < 30 + rng() % 40) rep += unit;
    ref.replace(rng() % (n - rep.size()), rep.size(), rep);
    return ref;
}

struct Mutations {
    int transitions = 0, transversions = 0, indels = 0, ns = 0;
};

/// Applies the mutations at random positions. Indels are 1-3 bp.
inline std::string mutate(std::mt19937_64& rng, std::string read, const Mutations& mu) {
    const auto pos = [&](size_t n) { return static_cast<size_t>(rng() % n); };
    for (int k = 0; k < mu.transitions && !read.empty(); ++k) {
        char& c = read[pos(read.size())];
        c = c == 'A' ? 'G' : c == 'G' ? 'A' : c == 'C' ? 'T' : c == 'T' ? 'C' : c;
    }
    for (int k = 0; k < mu.transversions && !read.empty(); ++k) {
        char& c = read[pos(read.size())];
        const bool purine = c == 'A' || c == 'G';
        c = purine ? "CT"[rng() & 1] : "AG"[rng() & 1];
    }
    for (int k = 0; k < mu.indels && read.size() > 8; ++k) {
        const size_t len = 1 + rng() % 3;
        const size_t p = 1 + pos(read.size() - 2);
        if (rng() & 1)
            read.insert(p, random_dna(rng, len));
        else
            read.erase(p, std::min(len, read.size() - p - 1));
    }
    for (int k = 0; k < mu.ns && !read.empty(); ++k) read[pos(read.size())] = 'N';
    return read;
}

/// Read classes for the bwa comparison and the micro-benchmark.
enum class ReadClass { Exact, Damaged, Transversions, Indels, Ns, Random };
constexpr ReadClass kReadClasses[] = {ReadClass::Exact, ReadClass::Damaged, ReadClass::Transversions,
                                      ReadClass::Indels, ReadClass::Ns, ReadClass::Random};

inline const char* read_class_name(ReadClass c) {
    switch (c) {
    case ReadClass::Exact: return "exact";
    case ReadClass::Damaged: return "damaged";
    case ReadClass::Transversions: return "transversions";
    case ReadClass::Indels: return "indels";
    case ReadClass::Ns: return "Ns";
    case ReadClass::Random: return "random";
    }
    return "?";
}

/// A read of about `len` bases from a random position and strand of `ref`:
///   exact          no change
///   damaged        len/8 transitions (heavy damage: invisible in RY)
///   transversions  1-3 transversions plus 0-3 transitions
///   indels         1-2 indels of 1-3 bp plus 0-2 transitions
///   Ns             1-2 Ns plus 0-1 transversion
///   random         unrelated random sequence
inline std::string simulate_read(std::mt19937_64& rng, const std::string& ref, int len, ReadClass cls) {
    if (cls == ReadClass::Random) return random_dna(rng, static_cast<size_t>(len));
    const size_t pos = rng() % (ref.size() - static_cast<size_t>(len));
    std::string read = ref.substr(pos, static_cast<size_t>(len));
    if (rng() & 1) read = brewery::dna::reverse_complement_copy(read);
    Mutations mu;
    switch (cls) {
    case ReadClass::Damaged: mu.transitions = len / 8; break;
    case ReadClass::Transversions:
        mu.transversions = 1 + static_cast<int>(rng() % 3);
        mu.transitions = static_cast<int>(rng() % 4);
        break;
    case ReadClass::Indels:
        mu.indels = 1 + static_cast<int>(rng() % 2);
        mu.transitions = static_cast<int>(rng() % 3);
        break;
    case ReadClass::Ns:
        mu.ns = 1 + static_cast<int>(rng() % 2);
        mu.transversions = static_cast<int>(rng() % 2);
        break;
    default: break;
    }
    return mutate(rng, read, mu);
}

/// Concatenated sequence of a FASTA file, upper-cased, with every non-ACGT base replaced
/// by 'A' (a fixed stand-in for bwa's random N replacement). Empty if the file is missing.
inline std::string load_fasta_acgt(const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "r");
    if (!f) return {};
    std::string seq;
    char buf[4096];
    bool header = false, line_start = true;
    while (std::fgets(buf, sizeof buf, f)) {
        for (const char* p = buf; *p; ++p) {
            if (line_start) header = *p == '>';
            line_start = *p == '\n';
            if (header || std::isspace(static_cast<unsigned char>(*p))) continue;
            const uint8_t c = brewery::dna::nt4(*p);
            seq.push_back(c > 3 ? 'A' : "ACGT"[c]);
        }
    }
    std::fclose(f);
    return seq;
}

/// rCRS from the shared development data (data/ref/rCRS/rCRS.fa next to tests/), or empty.
inline std::string load_rcrs(const std::string& test_data_dir) {
    return load_fasta_acgt(test_data_dir + "/../../data/ref/rCRS/rCRS.fa");
}

/// A DNA string written in the RY alphabet as DNA letters: R -> 'A', Y -> 'T', N -> 'N'.
/// `bwa index` on such a reference builds exactly the RY index (bwa's complement maps
/// A <-> T, and A < T keeps the RY suffix order).
inline std::string ry_as_at(const std::string& dna) {
    std::string out(dna.size(), 'N');
    for (size_t i = 0; i < dna.size(); ++i) {
        const uint8_t c = brewery::dna::nt4(dna[i]);
        if (c < 4) out[i] = (c & 1) ? 'T' : 'A';
    }
    return out;
}

/// S = revcomp(read) as 2-bit codes (4 = N).
inline std::vector<uint8_t> search_string(const std::string& read) {
    std::vector<uint8_t> s(read.size());
    for (size_t i = 0; i < read.size(); ++i) {
        const uint8_t c = brewery::dna::nt4(read[read.size() - 1 - i]);
        s[i] = c > 3 ? 4 : static_cast<uint8_t>(3 - c);
    }
    return s;
}

/// RY image of a search string (0/1, 4 = N).
inline std::vector<uint8_t> ry_image(const std::vector<uint8_t>& s) {
    std::vector<uint8_t> r(s.size());
    for (size_t i = 0; i < s.size(); ++i) r[i] = s[i] > 3 ? 4 : (s[i] & 1);
    return r;
}

}  // namespace brewery_test

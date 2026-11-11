// Nucleotide helpers shared by I/O and the engine.
//
// 2-bit code (bwa's nst_nt4_table): A=0 C=1 G=2 T=3, anything else = 4 (N).
// RY code of a base = low bit of its 2-bit code: A,G -> R=0 ; C,T -> Y=1.
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <string_view>

namespace brewery::dna {

constexpr uint8_t kN4 = 4;

namespace detail {

constexpr std::array<uint8_t, 256> make_nt4() {
    std::array<uint8_t, 256> t{};
    for (auto& v : t) v = kN4;
    t['A'] = t['a'] = 0;
    t['C'] = t['c'] = 1;
    t['G'] = t['g'] = 2;
    t['T'] = t['t'] = 3;
    return t;
}

constexpr std::array<char, 256> make_normalize() {
    std::array<char, 256> t{};
    for (auto& v : t) v = 'N';
    constexpr const char iupac[] = "ACGTNRYKMSWBDHV";
    for (const char* p = iupac; *p; ++p) {
        t[static_cast<unsigned char>(*p)] = *p;
        t[static_cast<unsigned char>(*p - 'A' + 'a')] = *p;
    }
    t['U'] = t['u'] = 'T';
    return t;
}

constexpr std::array<char, 256> make_complement() {
    std::array<char, 256> t{};
    for (auto& v : t) v = 'N';
    constexpr const char from[] = "ACGTUNRYKMSWBDHV";
    constexpr const char to[]   = "TGCAANYRMKSWVHDB";
    for (int i = 0; from[i]; ++i) t[static_cast<unsigned char>(from[i])] = to[i];
    return t;
}

}  // namespace detail

inline constexpr std::array<uint8_t, 256> kNt4Table = detail::make_nt4();
inline constexpr std::array<char, 256> kNormalizeTable = detail::make_normalize();
inline constexpr std::array<char, 256> kComplementTable = detail::make_complement();

/// 2-bit code of an ASCII base (case-insensitive); 4 for N and IUPAC ambiguity codes.
constexpr uint8_t nt4(char c) { return kNt4Table[static_cast<unsigned char>(c)]; }

/// IUPAC complement of an upper-case base (N for anything unknown).
constexpr char complement(char c) { return kComplementTable[static_cast<unsigned char>(c)]; }

/// Upper-cases IUPAC letters (U becomes T); '.', '=' and every other character become 'N'.
constexpr char normalize(char c) { return kNormalizeTable[static_cast<unsigned char>(c)]; }

void reverse_complement(std::string& seq);
std::string reverse_complement_copy(std::string_view seq);

}  // namespace brewery::dna

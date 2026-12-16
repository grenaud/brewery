// The CIGAR bwa samse/sampe prints for a gapped hit (bwa_refine_gapped, spec §4.5).
//
// bwa does not print its search alignment: it re-aligns the read end to end against the
// search span with ksw_global under its own scores (match 1, mismatch 3, N 1, gap 5 + length)
// and no end-skip rule. The result can place a gap inside the end-skip margin, trade a gap
// pair for mismatches, soft-clip a terminal insertion or drop a terminal deletion. NM/MD
// follow this CIGAR, while XM/XO/XG keep the search counts.
#pragma once

#include <cstdint>
#include <vector>

namespace brewery {

/// ksw_global2 of bwa 0.7.17 (ksw.c:504-611, MIT license, Copyright (c) 2011 Attractive
/// Chaos), ported operation for operation: banded global alignment of query[0, qlen) to
/// target[0, tlen), codes < m, `mat` an m x m score matrix indexed [target][query], gap of
/// length g costing o + g*e. Returns the score; `cigar` (BAM-encoded M/I/D, may be null)
/// receives the traceback, which prefers M over D over I from the end, so equivalent gaps
/// land leftmost. When qlen > 0 and |tlen - qlen| > w the band does not reach the last cell:
/// the score is bwa's MINUS_INF (-0x40000000) and `cigar` is left empty (bwa's traceback leaves
/// the band there, or stops short of the query's end).
int ksw_global(int qlen, const uint8_t* query, int tlen, const uint8_t* target, int m, const int8_t* mat, int o_del,
               int e_del, int o_ins, int e_ins, int w, std::vector<uint32_t>* cigar);

/// bwa_refine_gapped_core (bwase.c:169-199): `query` is the read oriented to the forward
/// strand (codes 0..3, 4 = N), `ref` the search span ref[0, rlen). Returns the CIGAR after
/// bwa's fix-ups (terminal I -> S, terminal D dropped); `pos_shift` receives the length of a
/// dropped leading deletion, by which the alignment start moves right.
std::vector<uint32_t> refine_gapped_like_bwa(const uint8_t* query, int len, const uint8_t* ref, int rlen,
                                             int64_t& pos_shift);

}  // namespace brewery

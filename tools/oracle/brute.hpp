// Brute-force reference engine for validating the filter + DP: every start position of every
// text, depth-first enumeration of every alignment path (no frontier pruning, no filter, no
// band). Only the hard constraints prune (budget, gap caps, end-skip), each of which is
// monotone along a path. Exponential in the number of gaps; for tiny references only.
#pragma once

#include <vector>

#include "common.hpp"

namespace oracle {

struct BruteResult {
    std::vector<Span> spans;
    std::vector<std::vector<std::vector<uint8_t>>> ops;  ///< [span][label] smallest reversed op string
};

BruteResult brute_force(const ReadCtx& rc, const Params& p, const ColTable& cols, const std::vector<Text>& texts);

}  // namespace oracle

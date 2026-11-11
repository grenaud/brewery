// Exact constrained alignment DP over a band of diagonals.
//
// Cells are (q, j): q read bases and the text up to position j consumed; diagonal = j - q.
// Each cell has three states (last column M, I or D) and keeps the Pareto frontier of the
// labels of all admissible partial alignments ending there (common.hpp: covers()). Because
// every constraint and objective is monotone in the label, dropping covered labels loses no
// complete alignment that could be reported (docs/ORACLE.md, "Exactness").
#pragma once

#include <cstdint>
#include <vector>

#include "common.hpp"

namespace oracle {

class BandDP {
public:
    BandDP(const Params& p, const ColTable& cols) : p_(p), cols_(cols) {}

    /// Runs the DP for the read against text x[0..n) over diagonals [dlo, dhi].
    void run(const ReadCtx& rc, const uint8_t* x, int32_t n, int32_t dlo, int32_t dhi);

    /// Appends one Span per (s0, e) that has complete alignments.
    void collect(int text, std::vector<Span>& out) const;

    /// Lexicographically smallest reversed op string (op_rank order) over all paths that end
    /// at text position e with exactly this label. The label must be in the end cell.
    std::vector<uint8_t> traceback(int32_t e, const Label& lab, bool reverse_strand) const;

    /// Work counters of the last run().
    uint64_t n_labels() const { return n_labels_; }
    uint64_t n_cells() const { return n_cells_; }

private:
    struct Row {
        std::vector<Label> lab;
        std::vector<uint32_t> off;  ///< cell c = k*3 + state: labels [off[c], off[c+1])
    };
    const Label* cell_begin(int q, int k, int s) const;
    const Label* cell_end(int q, int k, int s) const;
    bool cell_has(int q, int k, int s, const Label& y) const;
    bool budget_ok(const Label& l) const { return l.n_other() <= rc_.D && (!rc_.ry || l.n_ry() <= rc_.K); }

    const Params& p_;
    const ColTable& cols_;
    ReadCtx rc_;
    const uint8_t* x_ = nullptr;
    int32_t n_ = 0, dlo_ = 0;
    int W_ = 0;
    std::vector<Row> rows_;
    std::vector<Label> tmp_;
    uint64_t n_labels_ = 0, n_cells_ = 0;
};

}  // namespace oracle

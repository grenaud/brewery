// Turns the complete alignments of a read (spans with label frontiers) into one TSV line:
// acceptance, per-locus optimum, bwa's reporting window, c1/c2, MAPQ. docs/ORACLE.md, §5-§6.
#pragma once

#include <string>
#include <vector>

#include "common.hpp"

namespace oracle {

struct ReportOptions {
    bool window = false;   ///< add the column of window spans
    int max_print = 200;   ///< cap on listed loci/spans per read (the counts are not capped)
};

std::string report_header(const Params& p, const Reference& ref, const ReportOptions& ro, const std::string& engine);

/// `texts` are the texts the span indices refer to: ref.texts, optionally followed by
/// ref.junctions (--junctions). Junction spans only feed the `junction=` flag.
/// `true_cols` is the damage-aware column table, used to print the representative's counts
/// even in compat mode (where labels fold damage into o).
std::string report_read(const std::string& name, const ReadCtx& rc, const Params& p, const ColTable& true_cols,
                        const Reference& ref, const std::vector<Text>& texts, const std::vector<Span>& spans,
                        const OpsFn& ops, const ReportOptions& ro);

/// A read that is not aligned at all (no bases, too many Ns, ...).
std::string report_unaligned(const std::string& name, int L, int D, const std::string& flag, const ReportOptions& ro);

}  // namespace oracle

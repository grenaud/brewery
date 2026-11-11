#include "util/dna.hpp"

#include <algorithm>

namespace brewery::dna {

void reverse_complement(std::string& seq) {
    std::reverse(seq.begin(), seq.end());
    for (char& c : seq) c = complement(c);
}

std::string reverse_complement_copy(std::string_view seq) {
    std::string out(seq.size(), 'N');
    for (size_t i = 0; i < seq.size(); ++i) out[i] = complement(seq[seq.size() - 1 - i]);
    return out;
}

}  // namespace brewery::dna

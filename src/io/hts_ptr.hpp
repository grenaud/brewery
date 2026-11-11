// RAII ownership for htslib objects.
//
// The deleters ignore close errors; code that must detect write/flush errors
// (AlignmentWriter::close) releases the pointer and checks hts_close() itself.
#pragma once

#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <htslib/hts.h>
#include <htslib/sam.h>

#include <memory>
#include <new>

namespace brewery {

struct BamRecordDeleter {
    void operator()(bam1_t* b) const noexcept { bam_destroy1(b); }
};
struct SamHeaderDeleter {
    void operator()(sam_hdr_t* h) const noexcept { sam_hdr_destroy(h); }
};
struct HtsFileDeleter {
    void operator()(htsFile* f) const noexcept { hts_close(f); }
};
struct BgzfDeleter {
    void operator()(BGZF* f) const noexcept { bgzf_close(f); }
};
struct HFileDeleter {
    void operator()(hFILE* f) const noexcept { hclose_abruptly(f); }
};

using BamPtr = std::unique_ptr<bam1_t, BamRecordDeleter>;
using SamHeaderPtr = std::unique_ptr<sam_hdr_t, SamHeaderDeleter>;
using HtsFilePtr = std::unique_ptr<htsFile, HtsFileDeleter>;
using BgzfPtr = std::unique_ptr<BGZF, BgzfDeleter>;
using HFilePtr = std::unique_ptr<hFILE, HFileDeleter>;

inline BamPtr make_bam() {
    bam1_t* b = bam_init1();
    if (!b) throw std::bad_alloc();
    return BamPtr(b);
}

/// Deep copy of a record (bam_copy1); used when a Read must be duplicated.
inline BamPtr clone_bam(const bam1_t& src) {
    BamPtr b = make_bam();
    if (!bam_copy1(b.get(), &src)) throw std::bad_alloc();
    return b;
}

}  // namespace brewery

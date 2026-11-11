// Reference: bwa's .pac/.ann/.amb, contig lookup, N holes and bwa_sa2pos.
#include "idx_test_util.hpp"

#include "index/reference.hpp"
#include "util/error.hpp"

#include <random>
#include <stdexcept>

using namespace brewery;
using namespace brewery_test;
using namespace brewery_test::idx;

namespace {

/// bwa_sa2pos (bwase.c:112-123) transcribed with bwa's integer types.
bool bwa_sa2pos(uint64_t l_pac, uint64_t pos_f, int ref_len, uint64_t& pos, int& strand) {
    strand = 0;
    if (pos_f < l_pac && l_pac < pos_f + static_cast<uint64_t>(ref_len)) return false;
    const bool is_rev = pos_f >= l_pac;  // bns_depos
    if (is_rev) pos_f = (l_pac << 1) - 1 - pos_f;
    strand = !is_rev;
    if (is_rev) pos_f = pos_f + 1 < static_cast<uint64_t>(ref_len) ? 0 : pos_f - ref_len + 1;
    pos = pos_f;
    return true;
}

int expected_tid(const Expected& e, int64_t pos) {
    for (size_t i = 0; i < e.contigs.size(); ++i)
        if (e.offsets[i] <= pos && pos < e.offsets[i] + static_cast<int64_t>(e.contigs[i].seq.size()))
            return static_cast<int>(i);
    return -1;
}

int64_t expected_ambiguous(const Expected& e, int64_t beg, int64_t len) {
    int64_t n = 0;
    for (const Hole& h : e.holes)
        for (int64_t p = h.offset; p < h.offset + h.len; ++p) n += p >= beg && p < beg + len;
    return n;
}

struct Fixture {
    TempDir dir;
    Expected e;
    std::string prefix;

    Fixture(std::mt19937_64& rng, int n_contigs, int max_len) {
        std::vector<Contig> contigs = random_contigs(rng, n_contigs, max_len);
        contigs.push_back({"last", "", "ACGTNNACGTRY"});
        e = expected_reference(contigs);
        prefix = build(dir, "ref", contigs);
    }
};

}  // namespace

TEST_CASE("index.reference.contigs_holes_and_fetch") {
    std::mt19937_64 rng(11);
    for (int round = 0; round < 6; ++round) {
        Fixture f(rng, 2 + round, 400);
        const Reference ref(f.prefix);
        const int64_t l_pac = ref.l_pac();
        CHECK_EQ(ref.tid_of(-1), -1);
        CHECK_EQ(ref.tid_of(l_pac), -1);
        for (int64_t p = 0; p < l_pac; ++p)
            if (ref.tid_of(p) != expected_tid(f.e, p)) {
                IDX_FAIL("tid_of(%lld) = %d, expected %d", static_cast<long long>(p), ref.tid_of(p), expected_tid(f.e, p));
                break;
            }
        CHECK_THROWS_AS(ref.offset(static_cast<int>(ref.seqs().size())), std::out_of_range);

        for (int i = 0; i < 3000; ++i) {
            const int64_t beg = static_cast<int64_t>(rng() % static_cast<uint64_t>(l_pac + 20)) - 10;
            const int64_t len = static_cast<int64_t>(rng() % 80) - 2;
            const int64_t amb = ref.count_ambiguous(beg, len);
            if (amb != expected_ambiguous(f.e, beg, len)) {
                IDX_FAIL("count_ambiguous(%lld, %lld) = %lld, expected %lld", static_cast<long long>(beg),
                         static_cast<long long>(len), static_cast<long long>(amb),
                         static_cast<long long>(expected_ambiguous(f.e, beg, len)));
                break;
            }
            const bool inside = len > 0 && beg >= 0 && beg + len <= l_pac &&
                                expected_tid(f.e, beg) == expected_tid(f.e, beg + len - 1);
            if (ref.within_one_contig(beg, len) != inside) {
                IDX_FAIL("within_one_contig(%lld, %lld) = %d", static_cast<long long>(beg), static_cast<long long>(len),
                         static_cast<int>(!inside));
                break;
            }
            if (beg >= 0 && len >= 0 && beg + len <= l_pac) {
                std::vector<uint8_t> got(static_cast<size_t>(len));
                ref.fetch(beg, beg + len, got.data());
                if (!std::equal(got.begin(), got.end(), f.e.fwd.begin() + beg)) {
                    IDX_FAIL("fetch(%lld, %lld) differs from the expected codes", static_cast<long long>(beg),
                             static_cast<long long>(beg + len));
                    break;
                }
            }
        }
        uint8_t dummy[4];
        CHECK_THROWS_AS(ref.fetch(-1, 1, dummy), std::out_of_range);
        CHECK_THROWS_AS(ref.fetch(l_pac - 1, l_pac + 1, dummy), std::out_of_range);
        CHECK_THROWS_AS(ref.fetch(3, 2, dummy), std::out_of_range);
        CHECK_NOTHROW(ref.fetch(l_pac, l_pac, dummy));
    }
}

TEST_CASE("index.reference.pac_layout") {
    std::mt19937_64 rng(12);
    Fixture f(rng, 3, 300);
    const Reference ref(f.prefix);
    const uint8_t* pac = ref.pac();
    for (int64_t i = 0; i < ref.l_pac(); ++i)
        if ((pac[i >> 2] >> ((~i & 3) << 1) & 3) != f.e.fwd[static_cast<size_t>(i)]) {
            IDX_FAIL("pac() base %lld", static_cast<long long>(i));
            break;
        }
}

TEST_CASE("index.reference.word32") {
    std::mt19937_64 rng(14);
    Fixture f(rng, 3, 300);
    const Reference ref(f.prefix);
    for (int64_t i = 0; i <= ref.l_pac(); ++i) {
        const uint64_t w = ref.word32(i);
        for (int j = 0; j < 32; ++j) {
            const uint8_t want = i + j < ref.l_pac() ? f.e.fwd[static_cast<size_t>(i + j)] : 0;
            if ((w >> (62 - 2 * j) & 3) != want) {
                IDX_FAIL("word32(%lld) base %d", static_cast<long long>(i), j);
                return;
            }
        }
    }
}

TEST_CASE("index.reference.sa_to_fwd_matches_bwa_sa2pos") {
    std::mt19937_64 rng(13);
    Fixture f(rng, 3, 120);
    const Reference ref(f.prefix);
    const uint64_t l_pac = static_cast<uint64_t>(ref.l_pac());
    const uint64_t n = 2 * l_pac;
    // T = F . rc(F) in DNA codes.
    std::vector<uint8_t> t(n);
    for (uint64_t i = 0; i < l_pac; ++i) {
        t[i] = f.e.fwd[i];
        t[n - 1 - i] = static_cast<uint8_t>(3 - f.e.fwd[i]);
    }
    for (const int64_t len : {int64_t{1}, int64_t{2}, int64_t{7}, int64_t{30}, static_cast<int64_t>(l_pac),
                              static_cast<int64_t>(l_pac) + 3}) {
        for (uint64_t p = 0; p < n; ++p) {
            uint64_t want_pos = 0;
            int strand = 0;
            const bool want = bwa_sa2pos(l_pac, p, static_cast<int>(len), want_pos, strand);
            int64_t pos = -1;
            bool reverse = false;
            const bool got = ref.sa_to_fwd(p, len, pos, reverse);
            if (got != want || (got && (static_cast<uint64_t>(pos) != want_pos || reverse != (strand == 1)))) {
                IDX_FAIL("sa_to_fwd(%llu, %lld) disagrees with bwa_sa2pos", ull(p), static_cast<long long>(len));
                break;
            }
            // Meaning: S = T[p, p+len) is revcomp(read). Reverse-strand hits put S itself on F,
            // forward-strand hits put the read, revcomp(S), on F.
            if (!got || p + static_cast<uint64_t>(len) > n) continue;
            bool ok = pos >= 0 && static_cast<uint64_t>(pos + len) <= l_pac;
            for (int64_t j = 0; ok && j < len; ++j) {
                const uint8_t s = reverse ? t[p + static_cast<uint64_t>(j)] : static_cast<uint8_t>(3 - t[p + static_cast<uint64_t>(len - 1 - j)]);
                ok = f.e.fwd[static_cast<size_t>(pos + j)] == s;
            }
            if (!ok) {
                IDX_FAIL("sa_to_fwd(%llu, %lld) = %lld%c does not place the hit on F", ull(p),
                         static_cast<long long>(len), static_cast<long long>(pos), reverse ? '-' : '+');
                break;
            }
        }
    }
    // The F|rc(F) junction.
    int64_t pos = 0;
    bool reverse = false;
    CHECK(!ref.sa_to_fwd(l_pac - 1, 2, pos, reverse));
    CHECK(ref.sa_to_fwd(l_pac - 2, 2, pos, reverse));
    CHECK_EQ(pos, static_cast<int64_t>(l_pac - 2));
    CHECK(reverse);
    CHECK(ref.sa_to_fwd(l_pac, 2, pos, reverse));
    CHECK_EQ(pos, static_cast<int64_t>(l_pac - 2));
    CHECK(!reverse);
    CHECK(!ref.sa_to_fwd(0, 0, pos, reverse));
}

TEST_CASE("index.reference.rejects_missing_and_corrupt_files") {
    std::mt19937_64 rng(14);
    Fixture f(rng, 2, 200);
    const std::string p = f.prefix;
    CHECK_NOTHROW(Reference(p));
    CHECK_THROWS_AS(Reference(f.dir.file("nothing")), Error);

    const std::string ann = read_file(p + ".ann"), amb = read_file(p + ".amb"), pac = read_file(p + ".pac");
    auto with = [&](const std::string& ext, const std::string& content) {
        write_file(p + ext, content);
        CHECK_THROWS_AS(Reference(p), Error);
        write_file(p + ".ann", ann);
        write_file(p + ".amb", amb);
        write_file(p + ".pac", pac);
    };
    with(".ann", "");
    with(".ann", "garbage\n");
    with(".ann", ann.substr(0, ann.size() / 2));
    std::string ann_bad_offset = ann;
    ann_bad_offset[0] = static_cast<char>(ann_bad_offset[0] == '9' ? '1' : ann_bad_offset[0] + 1);  // l_pac changed
    with(".ann", ann_bad_offset);
    with(".amb", "");
    with(".amb", "1 1 0\n");
    with(".pac", pac.substr(0, pac.size() - 1));
    with(".pac", pac + "x");
    std::string pac_bad_tail = pac;
    pac_bad_tail.back() = static_cast<char>((pac_bad_tail.back() + 1) % 4);
    with(".pac", pac_bad_tail);
    std::remove((p + ".amb").c_str());
    CHECK_THROWS_AS(Reference(p), Error);
}

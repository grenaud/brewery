#include "io.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <unistd.h>

namespace oracle {
namespace {

/// glibc srand48/lrand48: X' = (0x5DEECE66D X + 0xB) mod 2^48, result X' >> 17.
class Rand48 {
public:
    explicit Rand48(uint32_t seed) : x_((static_cast<uint64_t>(seed) << 16) | 0x330E) {}
    long next() {
        x_ = (0x5DEECE66DULL * x_ + 0xB) & ((1ULL << 48) - 1);
        return static_cast<long>(x_ >> 17);
    }

private:
    uint64_t x_;
};

bool file_exists(const std::string& p) { return access(p.c_str(), R_OK) == 0; }

/// Windows of T = F.rc(F) around every boundary (Reference::junctions). An alignment that
/// crosses one has at most kMaxReadLen + its gap length <= 2 * kMaxReadLen reference bases.
void add_junctions(Reference& ref) {
    std::vector<uint8_t> T;
    std::vector<int64_t> starts;
    for (size_t t = 0; t < ref.texts.size(); t += 2) {
        starts.push_back(static_cast<int64_t>(T.size()));
        T.insert(T.end(), ref.texts[t].seq.begin(), ref.texts[t].seq.end());
    }
    const int64_t l_pac = static_cast<int64_t>(T.size());
    for (size_t t = ref.texts.size(); t > 0; t -= 2)  // rc(F): contig reverse complements, last contig first
        T.insert(T.end(), ref.texts[t - 1].seq.begin(), ref.texts[t - 1].seq.end());
    const size_t n = ref.names.size();
    // Boundary b of T, with the contig/strand on each side.
    std::vector<std::pair<int64_t, std::string>> cuts;
    for (size_t i = 1; i < n; ++i) {
        cuts.push_back({starts[i], ref.names[i - 1] + "+|" + ref.names[i] + "+"});
        cuts.push_back({2 * l_pac - starts[i], ref.names[i] + "-|" + ref.names[i - 1] + "-"});
    }
    cuts.push_back({l_pac, ref.names[n - 1] + "+|" + ref.names[n - 1] + "-"});
    const int64_t W = 2 * kMaxReadLen;
    for (const auto& [b, label] : cuts) {
        const int64_t lo = std::max<int64_t>(0, b - W), hi = std::min<int64_t>(2 * l_pac, b + W);
        Text j;
        j.seq.assign(T.begin() + lo, T.begin() + hi);
        j.cut = static_cast<int32_t>(b - lo);
        j.label = label;
        ref.junctions.push_back(std::move(j));
    }
}

Reference finish(std::vector<std::string> names, std::vector<std::vector<uint8_t>> seqs,
                 std::vector<std::vector<Hole>> holes, std::string source) {
    Reference ref;
    ref.source = std::move(source);
    for (size_t i = 0; i < names.size(); ++i) {
        if (seqs[i].empty()) fail("%s: contig '%s' is empty", ref.source.c_str(), names[i].c_str());
        ref.names.push_back(names[i]);
        ref.lengths.push_back(static_cast<int32_t>(seqs[i].size()));
        Text f;
        f.contig = static_cast<int>(i);
        f.seq = std::move(seqs[i]);
        Text r;
        r.contig = f.contig;
        r.reverse = true;
        r.seq.assign(f.seq.rbegin(), f.seq.rend());
        for (auto& c : r.seq) c = static_cast<uint8_t>(3 - c);
        ref.texts.push_back(std::move(f));
        ref.texts.push_back(std::move(r));
    }
    if (ref.names.empty()) fail("%s: no sequences", ref.source.c_str());
    holes.resize(ref.names.size());
    ref.holes = std::move(holes);
    add_junctions(ref);
    return ref;
}

/// bwa's .amb (bntseq.c bns_dump): "l_pac n_seqs n_holes", then "offset len char" per hole,
/// offsets in the concatenated forward text.
std::vector<std::vector<Hole>> load_amb(const std::string& path, const std::vector<int64_t>& offs,
                                        const std::vector<int64_t>& lens) {
    std::vector<std::vector<Hole>> holes(offs.size());
    std::ifstream in(path);
    if (!in) return holes;  // optional: only used for the ref_n flag
    int64_t l_pac = 0, n_holes = 0;
    int n_seqs = 0;
    if (!(in >> l_pac >> n_seqs >> n_holes)) fail("%s: bad header line", path.c_str());
    for (int64_t h = 0; h < n_holes; ++h) {
        int64_t off = 0, len = 0;
        std::string amb;
        if (!(in >> off >> len >> amb)) fail("%s: truncated", path.c_str());
        for (size_t i = 0; i < offs.size(); ++i) {
            const int64_t a = std::max(off, offs[i]), b = std::min(off + len, offs[i] + lens[i]);
            if (a < b) holes[i].push_back({static_cast<int32_t>(a - offs[i]), static_cast<int32_t>(b - offs[i])});
        }
    }
    for (auto& v : holes) std::sort(v.begin(), v.end(), [](const Hole& x, const Hole& y) { return x.beg < y.beg; });
    return holes;
}

Reference load_bwa(const std::string& prefix) {
    const std::string ann = prefix + ".ann", pac = prefix + ".pac";
    std::ifstream in(ann);
    if (!in) fail("cannot open %s", ann.c_str());
    int64_t l_pac = 0;
    int n_seqs = 0;
    long seed = 0;
    if (!(in >> l_pac >> n_seqs >> seed) || l_pac <= 0 || n_seqs <= 0) fail("%s: bad header line", ann.c_str());
    std::string line;
    std::getline(in, line);
    std::vector<std::string> names;
    std::vector<int64_t> offs, lens;
    for (int i = 0; i < n_seqs; ++i) {
        // "gi name [anno]" then "offset len n_ambs" (bntseq.c bns_dump)
        if (!std::getline(in, line)) fail("%s: truncated", ann.c_str());
        std::istringstream ls(line);
        std::string gi, name;
        if (!(ls >> gi >> name)) fail("%s: bad name line '%s'", ann.c_str(), line.c_str());
        int64_t off = 0, len = 0, namb = 0;
        if (!(in >> off >> len >> namb)) fail("%s: bad offset line for '%s'", ann.c_str(), name.c_str());
        std::getline(in, line);
        names.push_back(name);
        offs.push_back(off);
        lens.push_back(len);
    }
    std::ifstream pin(pac, std::ios::binary);
    if (!pin) fail("cannot open %s", pac.c_str());
    std::vector<uint8_t> bytes((std::istreambuf_iterator<char>(pin)), std::istreambuf_iterator<char>());
    // bns_fasta2bntseq (bntseq.c:311-318): ceil(l_pac/4) bytes, a 0 byte if l_pac%4 == 0, then l_pac%4.
    const size_t expect = static_cast<size_t>((l_pac + 3) / 4 + (l_pac % 4 == 0 ? 1 : 0) + 1);
    if (bytes.size() != expect || bytes.back() != l_pac % 4)
        fail("%s: size %zu does not match l_pac=%lld from %s (a forward-only .pac written by `bwa index` "
             "is expected)", pac.c_str(), bytes.size(), static_cast<long long>(l_pac), ann.c_str());
    std::vector<std::vector<uint8_t>> seqs;
    for (int i = 0; i < n_seqs; ++i) {
        if (offs[i] < 0 || lens[i] <= 0 || offs[i] + lens[i] > l_pac) fail("%s: bad contig extent", ann.c_str());
        std::vector<uint8_t> s(static_cast<size_t>(lens[i]));
        for (int64_t k = 0; k < lens[i]; ++k) {
            const int64_t l = offs[i] + k;
            s[static_cast<size_t>(k)] = (bytes[static_cast<size_t>(l >> 2)] >> ((~l & 3) << 1)) & 3;
        }
        seqs.push_back(std::move(s));
    }
    return finish(std::move(names), std::move(seqs), load_amb(prefix + ".amb", offs, lens), prefix + ".pac");
}

Reference load_fasta(const std::string& path) {
    gzFile fp = gzopen(path.c_str(), "rb");
    if (!fp) fail("cannot open %s: %s", path.c_str(), std::strerror(errno));
    std::vector<std::string> names;
    std::vector<std::vector<uint8_t>> seqs;
    std::vector<std::vector<Hole>> holes;
    Rand48 rng(11);
    std::vector<char> buf(1 << 16);
    std::string line;
    bool eof = false;
    while (!eof) {
        line.clear();
        for (;;) {
            if (!gzgets(fp, buf.data(), static_cast<int>(buf.size()))) {
                eof = true;
                break;
            }
            line += buf.data();
            if (!line.empty() && line.back() == '\n') break;
        }
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            size_t e = line.find_first_of(" \t", 1);
            names.push_back(line.substr(1, e == std::string::npos ? std::string::npos : e - 1));
            seqs.emplace_back();
            holes.emplace_back();
            continue;
        }
        if (names.empty()) fail("%s: not a FASTA file (sequence before the first '>')", path.c_str());
        for (char c : line) {
            if (c == ' ' || c == '\t') continue;
            uint8_t v = nt4(c);
            if (v > 3) {
                v = static_cast<uint8_t>(rng.next() & 3);
                const int32_t at = static_cast<int32_t>(seqs.back().size());
                if (!holes.back().empty() && holes.back().back().end == at) ++holes.back().back().end;
                else holes.back().push_back({at, at + 1});
            }
            seqs.back().push_back(v);
        }
    }
    gzclose(fp);
    return finish(std::move(names), std::move(seqs), std::move(holes), path);
}

}  // namespace

Reference load_reference(const std::string& path, bool force_fasta) {
    if (!force_fasta && file_exists(path + ".pac") && file_exists(path + ".ann")) return load_bwa(path);
    return load_fasta(path);
}

ReadReader::ReadReader(const std::string& path) : path_(path), buf_(1 << 16) {
    fp_ = path == "-" ? gzdopen(dup(STDIN_FILENO), "rb") : gzopen(path.c_str(), "rb");
    if (!fp_) fail("cannot open %s: %s", path.c_str(), std::strerror(errno));
    gzbuffer(fp_, 1 << 18);
}

ReadReader::~ReadReader() {
    if (fp_) gzclose(fp_);
}

bool ReadReader::get_line(std::string& line) {
    if (has_pending_) {
        line.swap(pending_);
        has_pending_ = false;
        return true;
    }
    line.clear();
    bool got = false;
    for (;;) {
        if (!gzgets(fp_, buf_.data(), static_cast<int>(buf_.size()))) {
            int err = 0;
            const char* msg = gzerror(fp_, &err);
            if (err != Z_OK && err != Z_STREAM_END) fail("%s: read error: %s", path_.c_str(), msg);
            break;
        }
        got = true;
        line += buf_.data();
        if (!line.empty() && line.back() == '\n') break;
    }
    while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
    return got;
}

bool ReadReader::peek_line(std::string& line) {
    if (!has_pending_) {
        if (!get_line(pending_)) return false;
        has_pending_ = true;
    }
    line = pending_;
    return true;
}

bool ReadReader::next(ReadRec& rec) {
    std::string line;
    do {
        if (!get_line(line)) return false;
    } while (line.empty());
    const char kind = line[0];
    if (kind != '@' && kind != '>')
        fail("%s: record %llu: expected '@' or '>' but found '%.20s'", path_.c_str(),
             static_cast<unsigned long long>(n_records_ + 1), line.c_str());
    size_t e = line.find_first_of(" \t", 1);
    rec.name = line.substr(1, e == std::string::npos ? std::string::npos : e - 1);
    const size_t n = rec.name.size();
    if (n > 2 && rec.name[n - 2] == '/' && (rec.name[n - 1] == '1' || rec.name[n - 1] == '2'))
        rec.name.resize(n - 2);
    rec.seq.clear();
    std::string next;
    for (;;) {
        if (!peek_line(next)) break;
        if (!next.empty() && (next[0] == '>' || (kind == '@' && next[0] == '+'))) break;
        get_line(next);
        for (char c : next) rec.seq.push_back(nt4(c));
    }
    if (kind == '@') {
        if (!get_line(next) || next.empty() || next[0] != '+')
            fail("%s: record '%s': missing '+' line", path_.c_str(), rec.name.c_str());
        size_t nq = 0;
        while (nq < rec.seq.size()) {
            if (!get_line(next)) fail("%s: record '%s': truncated quality", path_.c_str(), rec.name.c_str());
            nq += next.size();
        }
        if (nq != rec.seq.size())
            fail("%s: record '%s': %zu quality values for %zu bases", path_.c_str(), rec.name.c_str(), nq,
                 rec.seq.size());
    }
    ++n_records_;
    return true;
}

}  // namespace oracle

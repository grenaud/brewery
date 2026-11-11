#include "report.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace oracle {
namespace {

/// One accepted complete alignment (a frontier label of a span).
struct Entry {
    size_t span;
    size_t lab;
    int S;      ///< score, x10 units
    int db;     ///< budget differences: o + go + ge (+ damage in compat mode)
    int dt;     ///< all differences including damage
    int mm;     ///< mismatches for bwa_approx_mapQ's "n_mm == D" (no gaps)
    bool via_a; ///< accepted by rule (a)
};

/// (contig, strand, leftmost forward position)
using LocusKey = std::tuple<int, int, int32_t>;

struct Group {
    std::vector<size_t> entries;  ///< indices into the entry vector
    int best_S = INT_MAX;
};

std::string cigar_of(const std::vector<uint8_t>& fops) {
    static const char kOpChar[3] = {'M', 'I', 'D'};
    std::string out;
    for (size_t i = 0; i < fops.size();) {
        size_t k = i;
        while (k < fops.size() && fops[k] == fops[i]) ++k;
        out += std::to_string(k - i);
        out += kOpChar[fops[i]];
        i = k;
    }
    return out;
}

/// Ordering key of the per-locus representative (smaller is better), before the op string.
std::tuple<int, int, int, int, int, int> rep_key(const Entry& en, const Label& l) {
    return {en.S, en.db, en.dt, l.go, l.ge, -static_cast<int>(l.m)};
}

}  // namespace

std::string report_header(const Params& p, const Reference& ref, const ReportOptions& ro, const std::string& engine) {
    std::string h = "#oracle\tengine=" + engine + "\treference=" + ref.source + "\n#params\t" + p.describe() + "\n";
    h += "#name\tlen\tD\tn_acc\tbest_S\tc1\tc2\tdstar\tmapq\tc1s\tc2s\tmapq_s\tbest_loci\tflags";
    if (ro.window) h += "\twindow";
    return h + "\n";
}

std::string report_unaligned(const std::string& name, int L, int D, const std::string& flag, const ReportOptions& ro) {
    std::string s = name + "\t" + std::to_string(L) + "\t" + std::to_string(D) + "\t0\t-1\t0\t0\t-1\t0\t0\t0\t0\t*\t" +
                    (flag.empty() ? "-" : flag);
    if (ro.window) s += "\t*";
    return s + "\n";
}

std::string report_read(const std::string& name, const ReadCtx& rc, const Params& p, const ColTable& true_cols,
                        const Reference& ref, const std::vector<Text>& texts, const std::vector<Span>& spans,
                        const OpsFn& ops, const ReportOptions& ro) {
    // 1. Accepted alignments. Junction windows only contribute alignments that cross their
    // boundary (the others are copies of alignments in the contig texts).
    std::vector<Entry> ents;
    int junction_S = INT_MAX;
    const std::string* junction_label = nullptr;
    for (size_t i = 0; i < spans.size(); ++i) {
        const Text& t = texts[static_cast<size_t>(spans[i].text)];
        const bool junction = t.cut >= 0;
        if (junction && !(spans[i].s0 < t.cut && spans[i].e > t.cut)) continue;
        for (size_t k = 0; k < spans[i].labels.size(); ++k) {
            const Label& l = spans[i].labels[k];
            Entry en{i, k, 0, 0, 0, 0, false};
            en.S = p.S_mm * l.o + (p.positional() ? l.ds : p.S_dmg * l.d) + p.S_gapo * l.go + p.S_gape * l.ge;
            en.dt = l.o + l.d + l.go + l.ge;
            en.db = l.o + l.go + l.ge;  // in compat mode d == 0 and o already holds the damage
            en.mm = l.o;
            en.via_a = en.dt <= rc.D;
            // Rule (b): the binomial d <= d_max(m), or with the positional model the
            // Poisson-binomial tail of the label's sites, P(X >= d) >= dmg_fnr.
            const bool via_b = !p.bwa_compat && l.n_other() <= rc.D &&
                               (p.positional() ? p.site_tail(l.sites, rc.seq, rc.L, l.d) >= p.dmg_fnr
                                               : l.d <= p.d_max(l.m));
            if (!(en.via_a || via_b)) continue;
            if (!junction) {
                ents.push_back(en);
            } else if (en.S < junction_S) {
                junction_S = en.S;
                junction_label = &t.label;
            }
        }
    }
    auto junction_flag = [&] { return "junction=" + *junction_label + ":" + std::to_string(junction_S); };
    if (ents.empty())
        return report_unaligned(name, rc.L, rc.D, junction_label ? junction_flag() : std::string(), ro);

    auto locus_of = [&](const Span& sp) -> LocusKey {
        const Text& t = texts[static_cast<size_t>(sp.text)];
        const int32_t pos = t.reverse ? ref.lengths[static_cast<size_t>(t.contig)] - sp.e : sp.s0;
        return {t.contig, t.reverse ? 1 : 0, pos};
    };

    // 2. s*, and d* over all best-score alignments (bwa takes the first one popped).
    int sstar = INT_MAX;
    for (const Entry& en : ents) sstar = std::min(sstar, en.S);
    int dstar_max = -1, dstar_min = INT_MAX;
    for (const Entry& en : ents)
        if (en.S == sstar) {
            dstar_max = std::max(dstar_max, en.db);
            dstar_min = std::min(dstar_min, en.db);
        }

    // 3. Loci and spans.
    std::map<LocusKey, Group> loci;
    std::map<std::tuple<int, int, int32_t, int32_t>, Group> spgroups;  // locus key + reference length
    for (size_t x = 0; x < ents.size(); ++x) {
        const Span& sp = spans[ents[x].span];
        const LocusKey lk = locus_of(sp);
        Group& g = loci[lk];
        g.entries.push_back(x);
        g.best_S = std::min(g.best_S, ents[x].S);
        Group& h = spgroups[{std::get<0>(lk), std::get<1>(lk), std::get<2>(lk), sp.e - sp.s0}];
        h.entries.push_back(x);
        h.best_S = std::min(h.best_S, ents[x].S);
    }

    // Window witness: smallest score among alignments with S <= s* + s_mm and budget
    // differences <= wd (bwa's score and diff windows); INT_MAX if none.
    auto witness = [&](const Group& g, int wd, int* db_out) {
        int best = INT_MAX, bdb = INT_MAX;
        for (size_t x : g.entries) {
            const Entry& en = ents[x];
            if (!p.non_stop && (en.S > sstar + p.S_mm || en.db > wd)) continue;
            if (en.S < best || (en.S == best && en.db < bdb)) {
                best = en.S;
                bdb = en.db;
            }
        }
        if (db_out) *db_out = bdb;
        return best;
    };
    const int wd_max = std::min(rc.D, dstar_max + 1), wd_min = std::min(rc.D, dstar_min + 1);

    auto count = [&](const auto& groups, int wd, int* c1, int* c2) {
        int n1 = 0, nwin = 0;
        for (const auto& kv : groups) {
            if (kv.second.best_S == sstar) ++n1;
            if (witness(kv.second, wd, nullptr) != INT_MAX) ++nwin;
        }
        *c1 = n1;
        *c2 = n1 > p.max_top2 ? 0 : nwin - n1;  // top2b: no suboptimal hits past -R best ones
    };
    int c1, c2, c1s, c2s, c1_lo, c2_lo, c1s_lo, c2s_lo;
    count(loci, wd_max, &c1, &c2);
    count(spgroups, wd_max, &c1s, &c2s);
    count(loci, wd_min, &c1_lo, &c2_lo);
    count(spgroups, wd_min, &c1s_lo, &c2s_lo);

    // 4. Representative of each best locus.
    struct Rep {
        LocusKey key;
        size_t entry;
        std::vector<uint8_t> rops;
    };
    std::vector<Rep> reps;
    for (const auto& [key, g] : loci) {
        if (g.best_S != sstar) continue;
        std::vector<size_t> cand;
        for (size_t x : g.entries) {
            const Label& l = spans[ents[x].span].labels[ents[x].lab];
            if (cand.empty()) {
                cand.push_back(x);
                continue;
            }
            const Label& b = spans[ents[cand[0]].span].labels[ents[cand[0]].lab];
            const auto kx = rep_key(ents[x], l), kb = rep_key(ents[cand[0]], b);
            if (kx < kb) cand.assign(1, x);
            else if (kx == kb) cand.push_back(x);
        }
        const bool rev = std::get<1>(key) == 1;
        Rep r{key, cand[0], ops(ents[cand[0]].span, spans[ents[cand[0]].span].labels[ents[cand[0]].lab])};
        for (size_t i = 1; i < cand.size(); ++i) {
            auto o = ops(ents[cand[i]].span, spans[ents[cand[i]].span].labels[ents[cand[i]].lab]);
            if (compare_ops(o, r.rops, rev) < 0) {
                r.entry = cand[i];
                r.rops = std::move(o);
            }
        }
        reps.push_back(std::move(r));
    }

    // 5. MAPQ (bwa_approx_mapQ). With c1 == 1 the "n_mm == D" test depends on which best-score
    // alignment bwa reports; the representative's is used and the alternatives are flagged.
    // The positional model caps it (ORACLE.md §2.8): q <= round(10 log10(1 + 1/R)), R = sum over
    // the other window groups of 10^(-(w - s*)/10), w = the group's window witness, summed by
    // w - s* in increasing order.
    auto lr_cap = [&](const auto& groups, int n1, int n2) {
        if (!p.positional() || n1 != 1 || n2 <= 0) return INT_MAX;
        std::vector<double> nd;
        for (const auto& kv : groups) {
            if (kv.second.best_S == sstar) continue;
            const int w = witness(kv.second, wd_max, nullptr);
            if (w == INT_MAX) continue;
            const size_t delta = static_cast<size_t>(w - sstar);
            if (delta >= nd.size()) nd.resize(delta + 1, 0.0);
            nd[delta] += 1.0;
        }
        double r = 0.0;
        for (size_t k = 0; k < nd.size(); ++k)
            if (nd[k] > 0.0) r += nd[k] * std::pow(10.0, -static_cast<double>(k) / 10.0);
        if (!(r > 0.0)) return INT_MAX;
        return static_cast<int>(10.0 * std::log10(1.0 + 1.0 / r) + 0.5);
    };
    auto mapq_of = [&](int n1, int n2, const Group* best, int rep_mm, std::set<int>* alts, int cap) {
        const int q = std::min(bwa_approx_mapq(n1, n2, rep_mm, rc.D), cap);
        if (n1 == 1 && best)
            for (size_t x : best->entries)
                if (ents[x].S == sstar) {
                    const int qa = std::min(bwa_approx_mapq(n1, n2, ents[x].mm, rc.D), cap);
                    if (qa != q) alts->insert(qa);
                }
        return q;
    };
    const int rep_mm = ents[reps.front().entry].mm;
    const Group* best_locus = nullptr;
    const Group* best_span = nullptr;
    for (const auto& kv : loci)
        if (kv.second.best_S == sstar) best_locus = &kv.second;
    for (const auto& kv : spgroups)
        if (kv.second.best_S == sstar) best_span = &kv.second;
    std::set<int> alt_q, alt_qs;
    const int mapq = mapq_of(c1, c2, best_locus, rep_mm, &alt_q, lr_cap(loci, c1, c2));
    const int mapq_s = mapq_of(c1s, c2s, best_span, rep_mm, &alt_qs, lr_cap(spgroups, c1s, c2s));

    // 6. Format.
    std::string bl;
    int printed = 0;
    bool capped = false, ref_n = false;
    for (const Rep& r : reps) {
        const Entry& en = ents[r.entry];
        const Span& sp = spans[en.span];
        const Text& t = texts[static_cast<size_t>(sp.text)];
        const int32_t fpos = std::get<2>(r.key), fend = fpos + (sp.e - sp.s0);
        for (const Hole& h : ref.holes[static_cast<size_t>(t.contig)])
            ref_n = ref_n || (h.beg < fend && h.end > fpos);
        if (printed == ro.max_print) {
            capped = true;
            continue;
        }
        std::vector<uint8_t> fops(r.rops.rbegin(), r.rops.rend());  // text order
        int o = 0, d = 0, m = 0;
        int32_t j = sp.s0;
        int q = 0;
        for (uint8_t op : fops) {
            if (op == kOpM) {
                const ColClass& cc = true_cols(rc.seq[q], t.seq[static_cast<size_t>(j)]);
                o += cc.o;
                d += cc.d;
                m += cc.m;
                ++q;
                ++j;
            } else if (op == kOpI) {
                ++q;
            } else {
                ++j;
            }
        }
        if (q != rc.L || j != sp.e) throw std::logic_error("oracle: representative path does not fit its span");
        const std::string cig = cigar_of(t.reverse ? r.rops : fops);  // forward-reference order
        if (!bl.empty()) bl += ';';
        bl += (t.reverse ? '-' : '+') + ref.names[static_cast<size_t>(t.contig)] + ':' +
              std::to_string(std::get<2>(r.key) + 1) + ':' + cig + ':' + std::to_string(o) + ':' +
              std::to_string(d) + ':' + std::to_string(m);
        ++printed;
    }

    std::vector<std::string> flags;
    if (c1 > p.max_top2) flags.push_back("top2b");
    if (ref_n) flags.push_back("ref_n");
    if (junction_label && junction_S <= sstar + p.S_mm) flags.push_back(junction_flag());
    bool any_a = false, best_a = false;
    for (const Entry& en : ents) {
        any_a = any_a || en.via_a;
        best_a = best_a || (en.via_a && en.S == sstar);
    }
    if (!any_a) flags.push_back("rescued");
    if (!best_a) flags.push_back("beyond_bwa_budget");
    if (dstar_min != dstar_max && !p.non_stop)
        flags.push_back("dstar_min=" + std::to_string(dstar_min) + ",c2_dmin=" + std::to_string(c2_lo) +
                        ",c2s_dmin=" + std::to_string(c2s_lo));
    auto alt_str = [](const char* tag, const std::set<int>& s) {
        std::string r = tag;
        for (int v : s) r += (r.back() == '=' ? "" : "/") + std::to_string(v);
        return r;
    };
    if (!alt_q.empty()) flags.push_back(alt_str("mapq_alt=", alt_q));
    if (!alt_qs.empty()) flags.push_back(alt_str("mapq_s_alt=", alt_qs));

    std::string win;
    if (ro.window) {
        int nprint = 0;
        for (const auto& [key, g] : spgroups) {
            int db = 0;
            const int w = witness(g, wd_max, &db);
            if (w == INT_MAX) continue;
            if (c1 > p.max_top2 && g.best_S != sstar) continue;
            if (nprint == ro.max_print) {
                capped = true;
                break;
            }
            if (!win.empty()) win += ';';
            win += (std::get<1>(key) ? '-' : '+') + ref.names[static_cast<size_t>(std::get<0>(key))] + ':' +
                   std::to_string(std::get<2>(key) + 1) + ':' + std::to_string(std::get<3>(key)) + ':' +
                   std::to_string(w) + ':' + std::to_string(db);
            ++nprint;
        }
    }
    if (capped) flags.push_back("capped");

    std::string fl;
    for (const auto& f : flags) fl += (fl.empty() ? "" : ",") + f;
    std::string s = name + '\t' + std::to_string(rc.L) + '\t' + std::to_string(rc.D) + '\t' +
                    std::to_string(loci.size()) + '\t' + std::to_string(sstar) + '\t' + std::to_string(c1) + '\t' +
                    std::to_string(c2) + '\t' + std::to_string(dstar_max) + '\t' + std::to_string(mapq) + '\t' +
                    std::to_string(c1s) + '\t' + std::to_string(c2s) + '\t' + std::to_string(mapq_s) + '\t' + bl +
                    '\t' + (fl.empty() ? "-" : fl);
    if (ro.window) s += '\t' + (win.empty() ? std::string("*") : win);
    return s + '\n';
}

}  // namespace oracle

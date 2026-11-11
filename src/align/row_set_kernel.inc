// The row-set kernels of row_set.cpp, included twice: once compiled for BMI2 with
// ROWSET_PEXT = _pext_u64, once for the build's target with a software PEXT. Templates on the
// number of counter planes P, so that the per-word loops unroll. No include guard on purpose.

/// Rows whose bit-sliced counter c[0..P-1] exceeds thr (>= 0).
template <int P>
inline uint64_t greater_than(const uint64_t* c, int thr) {
    if (P < 31 && (thr >> P) != 0) return 0;  // every P-bit counter is <= thr
    uint64_t gt = 0, eq = ~uint64_t{0};
    for (int p = P - 1; p >= 0; --p) {
        if (thr >> p & 1) {
            eq &= c[p];
        } else {
            gt |= eq & c[p];
            eq &= ~c[p];
        }
    }
    return gt;
}

/// Appends the selected bits of 1 + P words (alive mask, then the counter planes) to the
/// planes of one child row set.
template <int P>
struct ChildWriter {
    uint64_t acc[1 + P];
    uint64_t* dst[1 + P];
    uint64_t pos = 0;   ///< bits in acc
    uint64_t word = 0;  ///< next word of each plane to write
    uint64_t alive = 0;
    uint64_t zero = 0;  ///< alive rows with counter 0 (not compacted)

    void init(uint64_t* out, uint64_t nw) {
        for (int q = 0; q <= P; ++q) {
            acc[q] = 0;
            dst[q] = out + static_cast<uint64_t>(q) * nw;
        }
    }

    void emit(const uint64_t* v, uint64_t sel) {
        const uint64_t cnt = popcount64(sel);
        alive += popcount64(v[0] & sel);
        uint64_t nonzero = 0;
        for (int p = 1; p <= P; ++p) nonzero |= v[p];
        zero |= v[0] & sel & ~nonzero;
        const uint64_t end = pos + cnt;
        for (int q = 0; q <= P; ++q) {
            const uint64_t x = ROWSET_PEXT(v[q], sel);
            if (end < 64) {
                acc[q] |= x << pos;
            } else {
                dst[q][word] = acc[q] | x << pos;
                acc[q] = pos ? x >> (64 - pos) : 0;
            }
        }
        if (end >= 64) ++word;
        pos = end & 63;
    }

    void finish() {
        if (pos)
            for (int q = 0; q <= P; ++q) dst[q][word] = acc[q];
    }
};

/// split() of a parent of at most 64 rows: every set is one word per plane.
template <int P>
void split_word(const ParentBits& pb, const uint64_t* parent, ChildSpec child[2]) {
    const uint64_t alive = parent ? parent[0] : ~uint64_t{0} >> (64 - pb.n);
    uint64_t cnt[P > 0 ? P : 1];
    for (int p = 0; p < P; ++p) cnt[p] = parent ? parent[1 + p] : 0;
    for (int c = 0; c < 2; ++c) {
        ChildSpec& spec = child[c];
        if (!spec.want) continue;
        const uint64_t sel = pb.sel[c][0];
        uint64_t v[1 + P];
        uint64_t dead = 0;
        if (spec.count) {
            uint64_t carry = pb.hi[0] ^ spec.hi_ref;
            for (int p = 0; p < P; ++p) {
                v[1 + p] = cnt[p] ^ carry;
                carry &= cnt[p];
            }
            dead = carry;
        } else {
            for (int p = 0; p < P; ++p) v[1 + p] = cnt[p];
        }
        v[0] = alive & ~(dead | greater_than<P>(v + 1, spec.thr)) & sel;
        uint64_t nonzero = 0;
        for (int p = 1; p <= P; ++p) nonzero |= v[p];
        spec.n_alive = popcount64(v[0]);
        spec.zero = (v[0] & ~nonzero) != 0;
        for (int q = 0; q <= P; ++q) spec.out[q] = ROWSET_PEXT(v[q], sel);
    }
}

template <int P>
void split_planes(const ParentBits& pb, const uint64_t* parent, ChildSpec child[2]) {
    if (pb.n <= 64) return split_word<P>(pb, parent, child);
    const uint64_t nw = words_for(pb.n);
    const uint64_t tail = pb.n & 63;
    ChildWriter<P> out[2];
    for (int c = 0; c < 2; ++c)
        if (child[c].want) out[c].init(child[c].out, words_for(child[c].n));
    for (uint64_t w = 0; w < nw; ++w) {
        const uint64_t valid = w + 1 == nw && tail ? (uint64_t{1} << tail) - 1 : ~uint64_t{0};
        const uint64_t alive = parent ? parent[w] : valid;
        uint64_t cnt[P > 0 ? P : 1];
        for (int p = 0; p < P; ++p) cnt[p] = parent ? parent[(1 + static_cast<uint64_t>(p)) * nw + w] : 0;
        for (int c = 0; c < 2; ++c) {
            const ChildSpec& spec = child[c];
            const uint64_t sel = spec.want ? pb.sel[c][w] : 0;
            if (!sel) continue;
            uint64_t v[1 + P];
            uint64_t dead = 0;
            if (spec.count) {
                uint64_t carry = pb.hi[w] ^ spec.hi_ref;
                for (int p = 0; p < P; ++p) {
                    v[1 + p] = cnt[p] ^ carry;
                    carry &= cnt[p];
                }
                dead = carry;  // the counter overflowed: it exceeds any threshold
            } else {
                for (int p = 0; p < P; ++p) v[1 + p] = cnt[p];
            }
            v[0] = alive & ~(dead | greater_than<P>(v + 1, spec.thr));
            out[c].emit(v, sel);
        }
    }
    for (int c = 0; c < 2; ++c)
        if (child[c].want) {
            out[c].finish();
            child[c].n_alive = out[c].alive;
            child[c].zero = out[c].zero != 0;
        }
}

template <int P>
uint64_t filter_planes(const uint64_t* in, uint64_t n, int thr, uint64_t* out) {
    const uint64_t nw = words_for(n);
    uint64_t alive = 0;
    for (uint64_t w = 0; w < nw; ++w) {
        uint64_t c[P > 0 ? P : 1];
        for (int p = 0; p < P; ++p) c[p] = in[(1 + static_cast<uint64_t>(p)) * nw + w];
        const uint64_t a = in[w] & ~greater_than<P>(c, thr);
        out[w] = a;
        alive += popcount64(a);
        if (out != in)
            for (int p = 0; p < P; ++p) out[(1 + static_cast<uint64_t>(p)) * nw + w] = c[p];
    }
    return alive;
}

inline void split_dispatch(const ParentBits& pb, const uint64_t* parent, int planes, ChildSpec child[2]) {
    switch (planes) {
        case 0: split_planes<0>(pb, parent, child); break;
        case 1: split_planes<1>(pb, parent, child); break;
        case 2: split_planes<2>(pb, parent, child); break;
        case 3: split_planes<3>(pb, parent, child); break;
        case 4: split_planes<4>(pb, parent, child); break;
        case 5: split_planes<5>(pb, parent, child); break;
        case 6: split_planes<6>(pb, parent, child); break;
        case 7: split_planes<7>(pb, parent, child); break;
        default: split_planes<8>(pb, parent, child); break;
    }
}

inline uint64_t filter_dispatch(const uint64_t* in, uint64_t n, int planes, int thr, uint64_t* out) {
    switch (planes) {
        case 0: return filter_planes<0>(in, n, thr, out);
        case 1: return filter_planes<1>(in, n, thr, out);
        case 2: return filter_planes<2>(in, n, thr, out);
        case 3: return filter_planes<3>(in, n, thr, out);
        case 4: return filter_planes<4>(in, n, thr, out);
        case 5: return filter_planes<5>(in, n, thr, out);
        case 6: return filter_planes<6>(in, n, thr, out);
        case 7: return filter_planes<7>(in, n, thr, out);
        default: return filter_planes<8>(in, n, thr, out);
    }
}

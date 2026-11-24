# bwa aln / samse / sampe (bwa 0.7.17-r1188): an implementation-grade specification for BreWeRY

Track: bwa-spec. Written 2026-10-22.

Source: `third_party/bwa` at tag `v0.7.17` (commit `9f26bfc`, "Released bwa-0.7.17 (r1188)").
Every `file:line` below refers to that tree. The system binary `/usr/bin/bwa` is the same version
(`[main] Version: 0.7.17-r1188`).

How this document was checked. These are not just claims from reading the code:

| check | what | result |
|---|---|---|
| Python oracle `work/bwa_spec/oracle/bwa_oracle.py` | Line-by-line re-implementation of `aln` + `samse`; small index | `.sai` **byte-identical** to `/usr/bin/bwa` for 12 option sets (3,000 reads each, synthetic 4-contig reference with Ns, IUPAC codes, repeats, damage, indels, trimming, `N` in reads, `/1` names). `samse -n 3` and `samse -n 10` SAM byte-identical. |
| C++ probe `work/bwa_spec/src/aln_probe.cpp` | Independent re-implementation of `aln`, written from this spec, with instrumentation | `.sai` byte-identical to `/usr/bin/bwa` on **hg38** for 7 option sets x 14 read classes (98 runs, 98,000 reads; `work/bwa_spec/perf/probe_vs_bwa.tsv`), and for the same 12 option sets on the synthetic reference. |
| completeness experiments | `work/bwa_spec/oracle/completeness.py` | see section 3.11 |
| targeted experiments | seed off-by-one, gap left-alignment, sampe behaviour, BWT construction on a binary (RY) text up to hg38 size | sections 3.6, 4.5, 5.9, 1.7 |

Things that come from reading the code only, not from an executed check, are marked **(code reading)**.
Anything unverified is listed in section 10.

---

## 0. Key facts for the port (summary)

1. **Text.** The FM-index is built over `T = F . revcomp(F)`, of length `n = 2*l_pac`. `F` is the
   concatenation of all contigs with **no separator**; Ns are replaced by `lrand48()&3` with `srand48(11)`.
   The suffix array is that of `T$`; `$` is implicit, and row 0 is the `$` suffix. The read is searched
   once, as `S = revcomp(read)`, with backward search. Hits in the `revcomp(F)` half are forward-strand
   hits. An RY index can keep exactly this layout, because RY complement is `x -> 1-x`
   (sections 1.3, 1.8).
2. **The D array costs no second index.** bwa computes the lower bound on differences by backward
   search of the *reversed, uncomplemented* read in the same index. This is valid because `T` is closed
   under reverse complement. It works unchanged for an RY text (section 3.2).
3. **`-n 0.01` gives** `max_diff`: 15-21 bp: 2, 22-41: 3, 42-63: 4, 64-89: 5, 90-116: 6, 117-145: 7,
   146-150: 8 (section 2.2).
4. **`-l 16500` disables seeding.** With `-l 32 -k 2` the seed rule covers only the first
   **31** bases (`seed_len-1`). This off-by-one was verified (section 3.6).
5. **Default (iterative) mode reports a window, not all hits.** The window is every admissible
   alignment with `score <= s* + s_mm` **and** `diffs <= min(max_diff, d*+1)`. Here `s*` is the optimal
   score and `d*` the number of differences of the first optimal hit popped. Two exceptions: (i) if more
   than `-R` (30) occurrences have the optimal score, suboptimal hits are dropped; (ii) the
   `max_entries` abort. `-N` lifts the window (section 3.10). Experiment: 0 unexplained discrepancies
   (section 3.11).
6. **The D-array and `allow_M` pruning are admissible** in the default (GAPE) mode. They are *not*
   admissible with `-e` (section 3.6). `gap_shadow` is a heuristic. In the experiments it never lost a
   locus.
7. **Superset criterion for BreWeRY.** Every bwa hit is an alignment of `revcomp(read)` with at most
   `max_diff` differences (mismatches + gap opens + gap extensions), at most `-o` gap opens, at most 6
   extensions, no gap within about 5 bp of either end (exact asymmetric margins in 3.5), and the seed
   rule. An exhaustive search of that set,
   or of any relaxation of it, is a guaranteed superset at the locus level. In RY space a bwa hit has
   `<= max_diff` RY differences, because transitions vanish and gaps stay (section 3.10).
8. **MAPQ (samse)** is a lookup on `c1` (number of best-score occurrences) and `c2` (number of other
   occurrences found inside the window), plus the rule "`n_mm == max_diff` gives 25". It is *not* a
   likelihood (section 4.4). Being more complete than bwa can therefore change `c2`, and so `X1`,
   `MAPQ` and `XA`.
9. **Gapped hits are re-aligned** in samse/sampe with `ksw_global`: match 1, mismatch -3, gap open 5,
   gap extend 1, band `max(50, 1.5*|rlen-len|)`. Indels are **left-aligned** (verified). Leading or
   trailing I become S, leading or trailing D are dropped (section 4.5).
10. **Performance.** With `-n 0.01 -o 2 -l 16500`, an unmappable read never closes the score window,
    so the search explores the whole `max_diff` tree (about 20k-60k nodes per read on hg38, at roughly
    0.25 us per node). Mappable reads with 3 or more mismatches are as expensive, because `best+3 >= 11`
    admits a gap open everywhere (section 6).
11. **Binary text.** bwa's `bwt_gen` (bwtsw) and `is` build the BWT of a binary {0,1} text unchanged.
    Verified against a naive suffix array (rCRS RY). `gen` and `is` are byte-identical on chr21 RY.
    hg38 RY (6.18 G symbols) took 55.8 min and 1.75 GB RSS with the default 10 M block (section 1.7).
12. **Licenses.** `bntseq.[ch]`, `bwt.[ch]`, `bwtindex.c`, `utils.[ch]`, `ksw.c`, `kseq.h` and
    `khash.h` are MIT. `is.c` is MIT (Yuta Mori). `bwt_gen.c` is GPLv2-or-later and needs `QSufSort.c`,
    which has Larsson's attribution licence. Files without a header (bwtaln, bwtgap, bwase, bwape,
    bwaseqio, bwa.c, bamlite) fall under bwa's GPLv3 (section 7). All are compatible with a GPLv3
    BreWeRY.

---

## 1. Index (track item a)

### 1.1 Files written by `bwa index`

| file | content | layout |
|---|---|---|
| `.pac` | forward reference (all contigs concatenated), 2 bits/base | byte `i` holds bases `4i..4i+3`, **MSB first**: base `l` at bits `(~l&3)<<1` (`bntseq.c:224-225`, `bwtaln.h:28`). After the data: if `l_pac%4==0` one extra `0` byte, then one byte `l_pac%4`. File size is always `floor(l_pac/4)+2`; length = `(size-2)*4 + last_byte` (`bntseq.c:309-318`, `bwtindex.c:52-63`). |
| `.ann` | contig table | line 1: `l_pac n_seqs seed`. Per contig: `gi name[ anno]` then `offset len n_ambs` (`bntseq.c:71-84`). `gi` is always 0; `anno` is the FASTA comment, or `(null)` when there is none (read back as "") (`bntseq.c:237`, `:130`). |
| `.amb` | ambiguity "holes" | line 1: `l_pac n_seqs n_holes`; then `offset len char` per hole (`bntseq.c:85-95`) |
| `.bwt` | BWT + Occ checkpoints | `primary` (u64), `L2[1..4]` (4 x u64), then `bwt_size` u32 words (`bwt.c:385-394`); see 1.4 |
| `.sa` | sampled SA | `primary`, `L2[1..4]`, `sa_intv` (written as 8 bytes from an `int`), `seq_len`, then `SA[intv], SA[2*intv], ...` as u64 (`bwt.c:396-407`) |
| `.alt` | optional; only bwa-mem uses it | `bntseq.c:179-204` |

The final `.pac` holds the **forward strand only**. The `.bwt` was built from a temporary `.pac` that
held forward + reverse complement (see 1.7).

### 1.2 bntseq: FASTA to pac, N handling

* Base coding (`nst_nt4_table`, `bntseq.c:47-64`): `A/a=0, C/c=1, G/g=2, T/t=3`, `'-'=5`, and every
  other byte, including IUPAC codes and `U`, is 4. The same table encodes reads.
* `add1()` (`bntseq.c:227-273`): for each FASTA record, `offset` is the previous offset plus the
  previous length, so contigs are adjacent with **no separator**. Every non-ACGT base (code >= 4)
  becomes a **random base** `lrand48()&3` (`:261`). The generator is seeded once per
  `bns_fasta2bntseq` call with `srand48(bns->seed = 11)` (`:290-291`).
* Holes: a run of the **same raw character** is one hole (`lasts == seq->seq.s[i]`, `:244`). So `NNNN`
  is one hole, but `NNRR`, or `Nn` (case matters), is two. `lasts` restarts at 0 for each contig, so
  holes never span contigs. A hole records `offset`, `len` and the character (`:247-256`).
* `bns_fasta2bntseq(fp, prefix, for_only)` (`:275-328`). With `for_only == 0` it appends the reverse
  complement of the whole packed forward sequence (`:301-307`). The returned `l_pac` is then `2*l_fwd`,
  and `.ann/.amb` are written with that doubled `l_pac`. `bwa index` calls it twice: first
  `for_only=0` to build the BWT (`bwtindex.c:272`), then `for_only=1` (`:306`). The second call
  overwrites `.pac/.ann/.amb` with forward-only data. Both calls reseed with 11, so the random bases
  are identical, and the forward half of the BWT text equals the final `.pac`.
  * Verified: `bwa fa2pac` (fwd+rev) of rCRS differs from an independently packed fwd+rev text only in
    bytes 777 and 7508, the single rCRS `N` at 3107 and its reverse-complement image
    (`work/bwa_spec/ry_bwt/`).
* Consequences:
  * Reads align into N regions against random bases. bwa marks this afterwards with `XN` and `XT:A:N`
    (section 4.8).
  * MD strings show the random base for N positions.
  * A BreWeRY RY text must use the **same** replacement bases, `lrand48()&3` seeded with 11 in contig
    order, if it wants hit-for-hit equality with bwa in N regions. Otherwise only reads touching Ns can
    differ.

### 1.3 The indexed text and BWT conventions

* Text `T[0..n-1]` = `F . rc(F)`, with `n = bwt->seq_len = 2*l_pac`. Here `rc(F)[j] = 3 - F[l_pac-1-j]`
  (`bntseq.c:305-306`). A sentinel `$`, smaller than every base, is implicit at `T[n]`.
* Suffix array `SA[0..n]` of `T$`: `SA[0] = n` (the `$` suffix). `B[r] = T[SA[r]-1]`, and
  `B[primary] = $` where `SA[primary] = 0`. The stored string `B0` is `B` with `$` removed (length
  `n`). `primary` is stored in the header (`bwt.h:47`).
* `L2[c]` = number of symbols `< c` in `T` (`L2[0]=0`, `L2[4]=n`). Only `L2[1..4]` is stored.
* `Occ(c,k)` = number of `c` in `B[0..k]` **inclusive**, `$` not counted. In terms of `B0` the code uses
  `k' = k - (k >= primary)` (`bwt.c:114`, `:177`). `Occ(c,-1) = 0`, with `(bwtint_t)-1` as the
  sentinel (`bwt.c:113`, `:173`). `Occ(c,n) = L2[c+1]-L2[c]` (`bwt.c:112`).
* SA interval of a string `W`: `[k,l]`, both ends inclusive. The empty string is `[0,n]`, which
  includes row 0. Backward extension by `c` (`bwt.c:249-252`, `bwtgap.c:224-226`):

  ```
  k' = L2[c] + Occ(c, k-1) + 1        // +1 skips row 0 ($)
  l' = L2[c] + Occ(c, l)
  empty iff k' > l'
  ```
* LF mapping (`bwt_invPsi`, `bwt.c:53-59`): `LF(k) = L2[B[k]] + Occ(B[k], k)`, and `LF(primary) = 0`.

### 1.4 `.bwt` Occ layout after `bwtupdate`

`bwt_bwtupdate_core` (`bwtindex.c:151-173`) interleaves checkpoints with the packed BWT:

```
for every block b of OCC_INTERVAL = 128 symbols of B0:          // bwt.h:35-37
    4 x uint64  counts of A,C,G,T in B0[0 .. 128*b - 1]        // 8 uint32 words
    8 x uint32  symbols B0[128b .. 128b+127], 16 per word, MSB first (2 bits each)
final 4 x uint64 totals                                          // bwtindex.c:168-170
```

That is 64 bytes per 128 symbols, so 4 bits/symbol in total: hg38 `.bwt` = 3,088,286,508 bytes.

* Symbol access: `bwt_B0(b,k) = bwt[(k>>7<<4) + 8 + ((k&0x7f)>>4)] >> ((~k&15)<<1) & 3`
  (`bwt.h:72-78`). The code assumes `OCC_INTERVAL == 128` (`bwt.h:34`, `:71`).
* `bwt_occ(k,c)` (`bwt.c:107-129`): checkpoint count, then `__occ_aux` over 64-bit pairs of words up
  to the word that holds `k`. That word is masked to positions `<= k`. Masked-out positions read as 0,
  which is `A`, so for `c==0` the code subtracts `~k&31` (`:125-126`).
* `bwt_occ4(k,cnt[4])` (`bwt.c:169-186`): the same, for all four symbols at once, using
  `cnt_table[256]` (one byte gives four packed 8-bit counts; `bwt.c:42-51`). Mask correction:
  `- (~k&15)` on the A count (`:184`).
* `bwt_2occ(k,l,c)` / `bwt_2occ4(k,l,...)` (`bwt.c:132-163`, `:189-220`): if `k` and `l` fall in the
  same 128-block, the checkpoint is read once and the scan continues from `k` to `l`; otherwise they
  call `bwt_occ`/`bwt_occ4` twice. The search calls `bwt_2occ4(k-1, l)` once per expanded node
  (`bwtgap.c:201`). `bwt_cal_width` and exact matching call `bwt_2occ` (`bwtaln.c:66`, `bwt.c:249`).

### 1.5 SA sampling and `bwt_sa`

* `bwt_cal_sa(bwt, intv)` (`bwt.c:62-84`). `intv` must be a power of 2; `bwa index` uses 32
  (`bwtindex.c:317`). Starting at row `isa=0` with `sa=n`, it walks `isa = LF(isa)` and `--sa` `n`
  times, storing `SA[isa]` whenever `isa % intv == 0`. Sampling is **by rank** (row index), not by
  text position. `n_sa = (n+intv)/intv`. Afterwards `sa[0]` is overwritten with `(bwtint_t)-1`.
* `bwt_sa(k)` (`bwt.c:86-96`): `s = 0; while (k % intv) { k = LF(k); ++s; }`, then return
  `s + sa[k/intv]`. This uses `SA[LF(k)] = SA[k]-1`. Walking through `primary` lands on row 0, whose
  true SA value is `n`. The `sa[0] = -1` trick makes the u64 sum come out right, because
  `SA[k] = (s + SA[k']) mod (n+1)` (comment at `:93-94`). Cost: up to `intv-1` LF steps, about 15.5 on
  average, each an Occ lookup (a cache miss on a large index).
* `.sa` size for hg38: `n/32*8` bytes = 1,544,143,256 bytes.

### 1.6 From an SA value to a forward coordinate and strand

The search string is `S = revcomp(read)`. A hit row `r` with `p = SA[r]` means that `S` aligns to
`T[p .. p+ref_len-1]`, with `ref_len = len + n_del - n_ins` (`ref_shift = n_del - n_ins`,
`bwase.c:38`). `bwa_sa2pos` (`bwase.c:112-123`):

```
p = bwt_sa(r)
if p < l_pac and p + ref_len > l_pac: return UNMAPPED          // spans the F|rc(F) junction (:118)
if p >= l_pac:                       // S matched rc(F)  ->  the read itself matches F: forward strand
    pos = (2*l_pac - 1 - p) - ref_len + 1   (clamped to 0)        // bns_depos (bntseq.h:87-90) then :121
    strand = 0
else:                                // S = rc(read) matched F  ->  read on the reverse strand
    pos = p ; strand = 1
```

* The contig is found from the leftmost forward position: `bns_pos2rid` is a binary search over
  `anns[].offset` (`bntseq.c:349-363`), called through `bns_cnt_ambi` (`bntseq.c:375-396`).
* `bns_cnt_ambi(pos, len)` returns the number of hole bases overlapping `[pos, pos+len)`. It counts
  **only the first overlapping hole** that the binary search finds (`break` at `:392`), so it
  undercounts when several holes overlap the alignment.
* Nothing stops an alignment from running past a contig end into the next contig. samse prints it,
  with flag `0x4` added (section 4.9).

### 1.7 BWT construction

`bwa_idx_build` (`bwtindex.c:256-324`):

1. `bns_fasta2bntseq(fp, prefix, 0)` writes a fwd+rc `.pac`; the returned `l_pac` is `2*l_fwd`
   (`:272`).
2. Algorithm: `-a` or auto. Auto is `bwtsw` if the returned `l_pac > 50,000,000` (forward genome
   > 25 Mbp), else `is` (`:276`). `bwtsw` is `bwt_bwtgen2(pac, bwt, block_size)` with default block
   10,000,000 (`-b`) (`:282`). `is` / `rb2` go through `bwt_pac2bwt` (`:65-127`).
3. `bwt_bwtupdate_core` interleaves the Occ checkpoints (`:291-301`).
4. `bns_fasta2bntseq(fp, prefix, 1)` rewrites `.pac/.ann/.amb` forward-only (`:302-309`).
5. `bwt_cal_sa(bwt, 32)` and `bwt_dump_sa` (`:310-321`).

The same steps are exposed as `bwa fa2pac [-f]`, `bwa pac2bwtgen` (bwt_gen), `bwa pac2bwt [-d]`
(`is`; `-d` = rope), `bwa bwtupdate` and `bwa bwt2sa [-i 32]` (`main.c`).

**`bwt_gen.c` (bwtsw; Wong Chi Kwong, from BWT-SW).** It reads the packed `.pac` from the **end**, in
blocks (`BWTIncConstructFromPacked`, `bwt_gen.c:1437-1545`). The first block is sized so that the rest
is a multiple of 16 characters. Each iteration suffix-sorts the new block with `QSufSortSuffixSort`
(`:1332`) and merges it into the BWT built so far (`BWTIncMergeBwt`, `:950`). The output is the
`$`-removed BWT and `inverseSa0`, which becomes `primary`, plus `cumulativeFreq` (`:1566-1596`).
Alphabet assumptions: `ALPHABET_SIZE 4`, `BIT_PER_CHAR 2`, `CHAR_PER_WORD 16` (`:40-43`), DNA count
tables (`:119`). Symbols must be in `0..3`, but **any subset is fine**. Working memory is `availableWord`
32-bit words (`:376-381`): about 1.8 GB for hg38 at a 10 M block, 2.2 GB at 100 M. Integer type
`bgint_t = uint64_t`, so there is no 2^31 limit.

**`is.c` (SA-IS, Yuta Mori's sais-lite).** `is_bwt(T, n)` builds a full `int` SA with an alphabet of
256 (`is.c:191-223`), so `n < 2^31` (about 2.1 G symbols). That excludes the hg38 fwd+rc text
(6.18 G), with either alphabet. Memory is about `5n` bytes. A binary alphabet is fine.

**`rb2`** (ropebwt2 rope, `bwtindex.c:96-120`) inserts symbols `c+1` (1..4) **(code reading; not
tested on binary text)**.

**Could it be fed a text over {0,1} only? Yes, unchanged.** Experiments are in `work/bwa_spec/ry_bwt/`.
`src/ry_pack.cpp` writes the RY text `RY(F) . RYrc(RY(F))` with `RYrc[i] = 1 - RY[n-1-i]` as a
bwa `.pac`.

| text | builder | wall | max RSS | check |
|---|---|---:|---:|---|
| rCRS RY (33,138 symbols) | `pac2bwtgen` and `pac2bwt` (`is`) | <1 s | - | BWT, Occ checkpoints, `primary`, `L2` and sampled SA all equal to a naive suffix array (`src/check_bwt.py`) |
| chr21 RY (93.4 M) | bwt_gen / is | 29.0 s / 23.1 s | 75 MB / 458 MB | gen and is BWT and SA byte-identical |
| chr21 DNA (93.4 M, same pipeline) | bwt_gen / is | 29.0 s / 32.1 s | 75 MB / 458 MB | gen and is BWT and SA byte-identical |
| chr21 RY / DNA | `bwtupdate`; `bwt2sa` | 0.5 s / 2.2 s; 13.9 s / 14.7 s | 71 MB | - |
| hg38 primary RY (6,176,572,802 symbols) | bwt_gen, block 10 M, 686 iterations | 55.8 min (3,283 s user) | 1.75 GB | completed; `bwtupdate` 32 s wall, 4.5 GB |
| hg38 primary RY | `bwt2sa` (intv 32) | PENDING_RY_SA | PENDING_RY_SA_RSS | - |
| hg38 primary DNA (for comparison; `bwa index -a bwtsw -b 100000000`, under load, niced) | bwt_gen, 130 iterations | 3,551 s CPU | (whole `bwa index`: 4.5 GB) | `bwtupdate` 19.9 s; `bwt_cal_sa` 1,467 s |

With a binary text, `L2 = [0, n0, n, n, n]`: no symbols 2 or 3. bwa's 2-bit layout then wastes half
the space. A 1-bit RY BWT is a trivial repack of bwt_gen's output (section 1.8).

### 1.8 What carries over to an RY index (design notes)

* **Layout.** RY complement of a base is `1-x`, both for A<->T (R<->Y) and for C<->G (Y<->R). So
  `RY(rc(F)) = RYrc(RY(F))`, and the RY text `T_RY = RY(F) . RYrc(RY(F))` keeps bwa's coordinates
  exactly: `bns_depos`, the junction test and `bwa_sa2pos` all carry over, and `n` is the same. The SA
  order differs, so the RY index needs its own `.sa`.
* `T_RY` is closed under RY reverse complement. bwa's trick of computing the D array from the reversed
  read in the same index (section 3.2) therefore stays valid.
* **Occ.** For a binary BWT, `Occ(1,k)` is a popcount and `Occ(0,k) = (k+1) - Occ(1,k) - [k >= primary]`.
  A 1-bit layout with 64-bit checkpoints needs one popcount per 64 symbols. Doubling `OCC_INTERVAL` to
  keep 64-byte lines costs nothing extra.
* **SA lookups.** RY intervals are much wider than DNA intervals for the same read (on hg38 roughly 32
  vs 16 symbols to uniqueness; see `feasibility_and_baseline.md`). DNA verification needs one `bwt_sa`
  per candidate (about 15.5 LF steps at intv 32), so SA access, not the search, can dominate. Consider a
  denser sample (intv 8-16) or sampling by text position.

---

## 2. `bwa aln` options (track item b)

### 2.1 All options (`bwtaln.c:24-40` defaults, `:237-272` parsing)

| opt | field | default | exact semantics |
|---|---|---|---|
| `-n NUM` | `fnr` / `max_diff` | `fnr = 0.04` | If the argument contains a `.`: `fnr = atof`, `max_diff = -1`, and `max_diff` is computed **per read** from its (trimmed) length (2.2). Otherwise `max_diff = atoi`, `fnr = -1` (`:239-242`). `fnr` is a C `float` (0.01 is stored as 0.0099999998). |
| `-o INT` | `max_gapo` | 1 | Maximum number of gap opens. **Clamped per batch** to `max_diff(longest read in the batch)` (`bwtaln.c:93-94`). Only `atoi`: no fraction, despite the usage text "number or fraction". |
| `-e INT` | `max_gape` | -1 (internally 6) | If `> 0`: `max_gape = INT` **and the `BWA_MODE_GAPE` bit is cleared** (`:269-272`). Gap extensions then stop counting towards `max_diff`, and `-d` becomes active. `-e 0` and negative values are no-ops: GAPE stays on with `max_gape = 6`. |
| `-i INT` | `indel_end_skip` | 5 | No indel near either end (exact rule in 3.5). |
| `-d INT` | `max_del_occ` | 10 | Long deletions (extension) are allowed only if `n_gapo+n_gape < max_diff` or the interval size is `< INT` (`bwtgap.c:234`). **Never binding in GAPE mode** (3.5). |
| `-l INT` | `seed_len` | 32 | Seed length; reads with `len <= seed_len` get no seed (`bwtaln.c:112-118`). `-l 16500` disables seeding for every realistic read. |
| `-k INT` | `max_seed_diff` | 2 | Maximum differences in the seed (3.6; the seed covers `seed_len-1` bases). |
| `-m INT` | `max_entries` | 2,000,000 | Abort the search for this read when the priority queue holds more entries than this (`bwtgap.c:139`). |
| `-t INT` | `n_threads` | 1 | Read `i` is handled by thread `i % t` (`bwtaln.c:101-103`). Output is independent of `-t`. |
| `-M INT` | `s_mm` | 3 | Mismatch penalty. Also the width of the score window (`best + s_mm`) and of the pairing threshold in sampe. |
| `-O INT` | `s_gapo` | 11 | Gap-open penalty, for the first base of a gap. |
| `-E INT` | `s_gape` | 4 | Gap-extension penalty, for each further gap base. |
| `-R INT` | `max_top2` | 30 | "top2b": stop at the first suboptimal hit if there are more than INT best-score occurrences (`bwtgap.c:175`). samse prints `X1` only if `c1 <= INT`. |
| `-N` | `mode |= NONSTOP`, `max_top2 = 0x7fffffff` | off | Non-iterative: no score window, no `max_diff` tightening (`bwtgap.c:143`, `:171`). Options are applied in argv order, so `-R` given *after* `-N` overrides `max_top2`. |
| `-q INT` | `trim_qual` | 0 | BWA 3'-quality trimming (3.1); never shortens a read below 35 bp. |
| `-L` | `mode |= LOGGAP` | off | End-skip margin uses `int_log2(n_gapo+n_gape)/2+1` instead of `n_gapo+n_gape` (`bwtgap.c:216`). |
| `-I` | `mode |= IL13` | off | Subtract 31 from every FASTQ quality character (Phred+64 to Phred+33). This affects trimming **and the QUAL printed by samse** (`bwaseqio.c:173-174`). FASTQ only: `bwa_read_bam` ignores it. |
| `-Y` | `mode |= CFY` | off | Skip FASTQ records whose comment has `Y` right after the first `:` (CASAVA-filtered) (`bwaseqio.c:166-172`). FASTQ only. |
| `-B INT` | `mode |= INT<<24` | 0 | Barcode: remove the first INT bases (at most 63) into `BC:Z` (lower-case where Q<13). FASTQ only (`bwaseqio.c:155-190`, `:162`). |
| `-b` | `mode |= BAM` | off | Input is BAM (bamlite through zlib `gzopen`; BGZF BAM only, not SAM/CRAM). |
| `-0` / `-1` / `-2` | `BAM_SE` / `BAM_READ1` / `BAM_READ2` | - | With `-b`, select records that have neither READ1 nor READ2, or READ1, or READ2. If none is given, all records are used (`bwtaln.c:148-156`, `bwaseqio.c:104-110`). See `safari_and_conventions.md` section 3.7. |
| `-f FILE` | - | stdout | Output file. |

`COMPREAD` (`0x02`) is always set. It makes the reverse complement real (`bwaseqio.c:205`) and selects
`NM` rather than `CM` in samse. The whole `gap_opt_t` (64 bytes; `bwtaln.h:105-115`) is written into
the `.sai` header (`bwtaln.c:178-179`). samse/sampe read `mode` (BAM bits, `-I`, `-B`, `COMPREAD`),
`trim_qual`, `max_diff`/`fnr` and `max_top2` from it, so these do not have to be repeated.

### 2.2 `bwa_cal_maxdiff` (`bwtaln.c:42-54`)

```
max_diff(L) = smallest k >= 1 with  P[Poisson(lambda) > k] < fnr,  lambda = 0.02 * L   (BWA_AVG_ERR, bwtaln.h:22)
            computed as: s = e^-lambda; for k = 1..999: s += e^-lambda * lambda^k / k!; if 1 - s < fnr: return k
            (returns 2 if the loop ends; int x = k! overflows for k >= 13, never reached for fnr >= 1e-6 and L <= 250)
```

It is evaluated with `L = p->len`, the length **after** `-q` trimming and barcode removal, per read
(`bwtaln.c:111`). The same formula is used again in samse/sampe for the "`n_mm == max_diff` gives
MAPQ 25" rule (`bwase.c:135`, `bwape.c:296`). Values below come from
`work/bwa_spec/tables/maxdiff_table.py`; bwa's own stderr table (`bwtaln.c:305-312`) agrees from 17 bp up.

| `-n` | max_diff by read length |
|---|---|
| **0.01** | **15-21: 2 / 22-41: 3 / 42-63: 4 / 64-89: 5 / 90-116: 6 / 117-145: 7 / 146-175: 8** (176-206: 9, 207-238: 10, 239-250: 11) |
| 0.04 (default) | 15: 1 / 16-37: 2 / 38-63: 3 / 64-92: 4 / 93-123: 5 / 124-156: 6 / 157-189: 7 |
| 0.02 | 15-28: 2 / 29-50: 3 / 51-76: 4 / 77-104: 5 / 105-134: 6 / 135-150: 7 |
| 0.001 | 15-21: 3 / 22-36: 4 / 37-55: 5 / 56-76: 6 / 77-98: 7 / 99-122: 8 / 123-148: 9 / 149-150: 10 |

Per length, `-n 0.01` (len:max_diff):

```
 15:2  16:2  17:2  18:2  19:2  20:2  21:2  22:3  23:3  24:3  25:3  26:3  27:3  28:3  29:3  30:3  31:3
 32:3  33:3  34:3  35:3  36:3  37:3  38:3  39:3  40:3  41:3  42:4  43:4  44:4  45:4  46:4  47:4  48:4
 49:4  50:4  51:4  52:4  53:4  54:4  55:4  56:4  57:4  58:4  59:4  60:4  61:4  62:4  63:4  64:5  65:5
 66:5  67:5  68:5  69:5  70:5  71:5  72:5  73:5  74:5  75:5  76:5  77:5  78:5  79:5  80:5  81:5  82:5
 83:5  84:5  85:5  86:5  87:5  88:5  89:5  90:6  91:6  92:6  93:6  94:6  95:6  96:6  97:6  98:6  99:6
100:6 101:6 102:6 103:6 104:6 105:6 106:6 107:6 108:6 109:6 110:6 111:6 112:6 113:6 114:6 115:6 116:6
117:7 118:7 119:7 120:7 121:7 122:7 123:7 124:7 125:7 126:7 127:7 128:7 129:7 130:7 131:7 132:7 133:7
134:7 135:7 136:7 137:7 138:7 139:7 140:7 141:7 142:7 143:7 144:7 145:7 146:8 147:8 148:8 149:8 150:8
```

### 2.3 Per-batch and per-read option derivation (`bwa_cal_sa_reg_gap`, `bwtaln.c:83-126`)

Reads are processed in batches of `0x40000` = 262,144 (`bwtaln.c:180`). For each batch:

```
local = *opt
if fnr > 0: local.max_diff = max_diff(longest read in batch)
local.max_gapo = min(local.max_gapo, local.max_diff)          // batch-level clamp (:94)
stack sized for aln_score(local.max_diff+1, local.max_gapo+1, local.max_gape+1)   (:95; bwtgap.c:26-29)
for each read p:
    width = bwt_cal_width(p->seq)                              // p->seq is the reversed read (3.1)
    if fnr > 0: local.max_diff = max_diff(p->len)              // per read (:111)
    local.seed_len = opt->seed_len < p->len ? opt->seed_len : 0x7fffffff
    seed_w = p->len > opt->seed_len ? bwt_cal_width(last seed_len symbols of p->seq) : none
    p->seq[j] = p->seq[j] > 3 ? 4 : 3 - p->seq[j]              // complement -> S = revcomp(read) (:116-117)
    p->aln = bwt_match_gap(S, width, seed_w, &local)
```

`max_gapo` is clamped with the *batch* maximum, not per read. This rarely matters: a short read's
smaller `max_diff` is enforced anyway through `m < 0`.

---

## 3. The search (track item c)

### 3.1 Read preprocessing (`bwa_read_seq`, `bwaseqio.c:151-221`; BAM `bwa_read_bam`, `:93-147`)

1. FASTQ/FASTA through `kseq` (gzip or plain). The read name is the first word; a trailing `/1` or
   `/2` is removed (`:207-210`, FASTQ only; BAM names are used as they are). Bases are coded with
   `nst_nt4_table`, so every non-ACGT becomes 4 (N), and `'-'` becomes 5, which is treated as N later.
2. BAM: 4-bit codes mapped `=ACMGRSVTWYHKDBN` to `{A,C,G,T}` or N (`bwaseqio.c:15`). Quality is
   `min(q+33, 126)`. If BAM flag `0x10` is set, the sequence is reverse-complemented and the quality
   reversed back to sequencing orientation (`:124-127`). Secondary and supplementary records are
   **not** filtered.
3. `-q` trimming (`bwa_trim_read`, `bwaseqio.c:80-91`), on Phred+33 qualities:

   ```
   s = 0; max = 0; max_l = len
   for l = len-1 down to 35 (BWA_MIN_RDLEN):
       s += trim_qual - (qual[l]-33)
       if s < 0: break
       if s > max: max = s, max_l = l
   len = clip_len = max_l          // full_len keeps the original length
   ```
4. `rseq` = copy of the first `len` bases, reversed **and complemented** (`COMPREAD`), padded with 0
   up to `full_len`. `seq` = the first `len` bases **reversed but not complemented** (`:202-205`). The
   comment says it is reversed back in `bwa_refine_gapped`, which is true (`bwase.c:300`).
5. In `bwa_cal_sa_reg_gap`, after `bwt_cal_width` has used the reversed read, `seq` is complemented in
   place. The search string is therefore `S = revcomp(read[0..len-1])`, and `S[len-1]` is the
   complement of the read's **first** (5') base. `aln` frees name, seq and qual after the search
   (`bwtaln.c:121-122`); samse/sampe re-read the reads from the input file.

### 3.2 The D array: `bwt_cal_width` (`bwtaln.c:57-81`)

```
// str = reversed read (uncomplemented), length len; N or '-' (>3) forces a restart
k = 0; l = n; bid = 0
for i in 0..len-1:
    c = str[i]
    if c < 4: (k, l) = backward_extend((k, l), c)
    if k > l or c > 3: (k, l) = (0, n); bid += 1            // restart AFTER the failing symbol
    width[i].w = l - k + 1; width[i].bid = bid
width[len] = {w: 0, bid: bid+1}
```

What it computes. Let `R` be the read and `str[i] = R[len-1-i]`. Each step prepends a symbol, so the
interval after processing `str[a..i]`, since the last restart at `a`, is that of `R[len-1-i .. len-1-a]`:
a substring of the read in its **forward** orientation, grown from the 3' end towards the 5' end. `T`
is closed under reverse complement, so `occ(X) = occ(rc(X))`, and `rc(R[len-1-i..len-1]) = S[0..i]`.
Hence:

* `width[i].bid` = the number of disjoint greedy segments in `S[0..i]` that do not occur in `T`. This is
  a **lower bound on the number of differences** needed to align `S[0..i]`. This is the D(i) array of
  Li and Durbin (2009), obtained without a reverse-text index.
* `width[i].w` = the size of the SA interval of the current, still unbroken segment ending at `i`.
* The bound is a valid lower bound on edit operations. Every complete segment needs at least one edit
  inside it (a mismatch, an inserted read base, or a deletion between two of its bases). An `N` counts
  as a forced difference, consistent with the search, where an N is always a mismatch.

Seed widths. When `len > seed_len`, `seed_w = bwt_cal_width(str + len - seed_len, seed_len)`
(`bwtaln.c:113-114`). This is the same computation for the last `seed_len` symbols of `str`, i.e. the
read's first `seed_len` bases. In `S` coordinates this is the suffix `S[len-seed_len .. len-1]`, which
the backward search consumes **first**.

### 3.3 Search state and the priority queue (`bwtgap.h:7-23`, `bwtgap.c:17-84`)

Entry (`gap_entry_t`):

| field | meaning |
|---|---|
| `info` | `score<<21 | i` (`bwtgap.c:61`). `i` is read back with `&0xffff` (`:142`) and is the number of not-yet-matched symbols: `S[0..i-1]` remain |
| `k, l` | SA interval of the reference string aligned to `S[i..len-1]`. For D entries the deleted reference base(s) are already prepended, so `i` stays where it was when the deletion opened |
| `n_mm, n_gapo, n_gape` | mismatches (an N is always one), gap opens, gap extensions |
| `n_ins, n_del` | inserted read bases and deleted reference bases (for `ref_shift`) |
| `state` | `M`=0, `I`=1, `D`=2: the last operation (`bwtgap.c:11-13`) |
| `last_diff_pos` | `i` if **this entry** was created by a difference (mismatch, I or D), else 0 (`:65`). It is **not** inherited, so a later match child resets it to 0 |
| `n_seed_mm` | unused |

Score: `aln_score(m,o,e) = m*s_mm + o*s_gapo + e*s_gape` (`bwtgap.c:15`). A gap of length `g`
contributes 1 open and `g-1` extensions, so `11 + 4(g-1)` by default.

Queue: an array of `n_stacks = aln_score(max_diff+1, max_gapo+1, max_gape+1)` LIFO stacks, one per
score value. `best` is the lowest non-empty score. `gap_push` appends to `stacks[score]` and lowers
`best` if needed. `gap_pop` takes the **last** entry of `stacks[best]`, then scans upward for the next
non-empty stack (`bwtgap.c:48-84`). Consequences:

* Entries are popped in non-decreasing score order. A child's score is at least its parent's, so the
  sequence of popped scores never decreases. Hits are therefore found in non-decreasing score order,
  and all hits with the optimal score `s*` are found before any worse hit.
* Within one score the order is LIFO. The match child is pushed last (3.5), so the search is
  depth-first along exact matches.

### 3.4 `bwt_match_gap` (`bwtgap.c:109-264`), complete pseudocode

```
input: S[0..L-1] (codes 0..3, N=4), W[0..L] (D array), SW (seed D array or null), opt (local)
D := opt.max_diff                       // per read
best_score := score(D+1, opt.max_gapo+1, opt.max_gape+1)   // (:112) larger than any reachable score
best_diff := D+1;  max_diff := D;  best_cnt := 0;  hits := []
if #{j : S[j] > 3} > max_diff: return []                                    // (:121-127)
Q.reset();  Q.push(i=L, k=0, l=n, all counts 0, state=M, last_diff_pos=0)   // (:130-131)
while Q not empty:                                                           // (:133)
    if |Q| > opt.max_entries: break                                          // (:139)
    e := Q.pop()                                                             // (:140)
    (k, l, i) := (e.k, e.l, e.i)
    if not NONSTOP and e.score > best_score + s_mm: break                    // (:143) score window
    g := e.n_mm + e.n_gapo + (GAPE ? e.n_gape : 0)
    m := max_diff - g;  if m < 0: continue                                   // (:145-147)
    if SW: m_seed := opt.max_seed_diff - g                                   // (:148-151)
    if i > 0 and m < W[i-1].bid: continue                                    // (:153) D-array prune
    hit := (i == 0)                                                          // (:157)
    if i > 0 and m == 0 and (e.state == M or GAPE or e.n_gape == opt.max_gape):   // (:158)
        if exact_extend(S[0..i-1], k, l) succeeds: hit := true; (k, l) := result  // bwt_match_exact_alt
        else: continue
    if hit:                                                                  // (:163-198)
        if hits empty:
            best_score := e.score;  best_diff := g
            if not NONSTOP: max_diff := min(D, best_diff + 1)               // (:172) diff window
        if e.score == best_score: best_cnt += l - k + 1                      // (:174)
        elif best_cnt > opt.max_top2: break                                  // (:175) top2b
        if e.n_gapo > 0 and some h in hits has (h.k, h.l) == (k, l): continue   // (:176-180) dedup
        gap_shadow(l - k + 1, e.last_diff_pos, W)                            // (:183) see 3.8
        hits.append({n_mm, n_gapo, n_gape, score, n_ins, n_del, k, l})
        continue
    i := i - 1                                   // S[i] is the next symbol to consume  (:200)
    (Ck, Cl) := (Occ4(k-1), Occ4(l))             // bwt_2occ4 (:201)
    allow_diff := allow_M := true                                            // (:204)
    if i > 0:
        if W[i-1].bid > m-1: allow_diff := false                             // (:207)
        elif W[i-1].bid == m-1 and W[i].bid == m-1 and W[i-1].w == W[i].w: allow_M := false   // (:208)
        ii := i - (L - opt.seed_len)
        if SW and ii > 0:                                                    // (:209-213)
            if SW[ii-1].bid > m_seed-1: allow_diff := false
            elif SW[ii-1].bid == m_seed-1 and SW[ii].bid == m_seed-1 and SW[ii-1].w == SW[ii].w: allow_M := false
    t := LOGGAP ? int_log2(e.n_gapo + e.n_gape)/2 + 1 : e.n_gapo + e.n_gape       // (:216)
    if allow_diff and i >= iskip + t and L - i >= iskip + t:                 // (:217) iskip = -i
        if e.state == M:
            if e.n_gapo < opt.max_gapo:                                      // gap open
                push(i,   k, l,   n_gapo+1, n_ins+1, state=I, diff)          // insertion consumes S[i]
                for c in 0..3: (k',l') := ext(c); if k' <= l': push(i+1, k', l', n_gapo+1, n_del+1, state=D, diff)
        elif e.state == I and e.n_gape < opt.max_gape:
                push(i, k, l, n_gape+1, n_ins+1, state=I, diff)
        elif e.state == D and e.n_gape < opt.max_gape
             and (e.n_gapo + e.n_gape < max_diff or l-k+1 < opt.max_del_occ):  // (:234)
                for c in 0..3: (k',l') := ext(c); if k' <= l': push(i+1, k', l', n_gape+1, n_del+1, state=D, diff)
    if allow_diff and allow_M:                                               // (:245-252)
        for j in 1..4:                       // c = S[i]+1, +2, +3, then S[i] itself (pushed last)
            c := (S[i] + j) & 3;  is_mm := (j != 4) or S[i] > 3
            (k',l') := ext(c); if k' <= l': push(i, k', l', n_mm+is_mm, state=M, diff=is_mm)
    elif S[i] < 4:                                                           // (:253-258)
        c := S[i]; (k',l') := ext(c); if k' <= l': push(i, k', l', state=M, no diff)
return hits                                  // in discovery order (non-decreasing score)
// ext(c) = (L2[c] + Ck[c] + 1, L2[c] + Cl[c]);  every push recomputes score = aln_score(n_mm, n_gapo, n_gape)
```

### 3.5 Transitions in detail

* **Match/mismatch (`M`)** consumes `S[i]` and prepends a reference base `c`. For a read N, all four
  `c` are mismatches. The state becomes `M`.
* **Insertion (`I`)** consumes `S[i]` and leaves the interval unchanged (a read base absent from the
  reference). Opening comes from state `M` only; extension needs state `I` and `n_gape < max_gape`.
* **Deletion (`D`)** prepends a reference base `c` without consuming `S[i]`: the entry keeps position
  `i+1`, the original `e.i`. Opening comes from `M` only; extension needs state `D`.
* **No `I`<->`D` switch.** An `I` entry cannot become `D` directly; it has to go through `M` first. A
  gap open is only possible from state `M`, and two adjacent gaps would need an `M` in between.
* **End-skip rule (`-i`, default 5).** A gap operation (open or extension) at position `i` (the value
  after `--i`) requires `i >= iskip + t` and `L - i >= iskip + t`, where `t` is the number of gap
  operations so far (`-L`: `int_log2(t)/2+1`; `int_log2(0)=0`). Read coordinates: `S[i]` is read base
  `L-1-i`, counted from the 5' end as sequenced. For the **first** gap operation (`t = 0`) the rule
  becomes: let `r` be the read index of the inserted base, or for a deletion the index of the first
  read base after it. Then `iskip-1 <= r <= L-iskip-1`. That leaves at least 4 read bases on the 5'
  side and at least 5 (insertion) or 6 (deletion) on the 3' side. The rule is asymmetric because the
  search consumes the read from its 5' end. Each further gap operation in the same read moves both
  margins in by one. Verified for single 1-bp indels in 40 bp reads (`-n 1 -o 1 -l 16500 -i 5`):
  insertions and deletions after p = 4..34 read bases are found; p = 1-3 and 35-38 are not
  (`work/bwa_spec/sims/endskip/endskip.out`; `p=1` deletion maps as `40M` with one mismatch).
* **`-d` is dead code in GAPE mode.** Reaching the extension code needs `allow_diff`, which needs
  `m >= 1` whenever `i > 0`. Entries with `m == 0` are diverted to the exact-match shortcut in GAPE
  mode (`:158`). So `n_mm + n_gapo + n_gape <= max_diff - 1`, which implies `n_gapo + n_gape < max_diff`:
  the first disjunct at `:234` is always true. `-d` only matters with `-e`.
* **Read N.** If allow_diff is false, a read N kills the path (`:253`); otherwise it is a mismatch
  against all four bases. Before the search, reads with more Ns than `max_diff` are rejected outright
  (`:121-127`).
* **Alignment ends.** On the `S[0]` side (the read's 3' end) an alignment never ends with a deletion:
  a D entry has `i >= 1`, and `i == 0` is reached only by consuming `S[0]` (M or I). On the `S[L-1]`
  side (the read's 5' end) the first step has `L - i = 1`. A gap there needs `iskip <= 1`, and then
  even a leading deletion is possible. With the default `-i 5`, every alignment starts and ends with a
  match or mismatch. In any case `bwa_refine_gapped` turns terminal I into S and drops terminal D
  (4.5).

### 3.6 Pruning rules and whether they are admissible

1. **D-array prune** (`:153`): drop the entry if the remaining prefix `S[0..i-1]` needs more
   differences than are left. `W[i-1].bid` is a valid lower bound (3.2), so this is admissible.
2. **allow_diff** (`:207`): do not place a difference at `i` if `S[0..i-1]` would then need more than
   `m-1`. This is admissible for the same reason. Note that for `i == 0` (the last symbol) the check is
   skipped: `allow_diff` stays true even when `m == 0`, which matters only in non-GAPE mode.
3. **allow_M** (`:208`). If `W[i-1].bid == W[i].bid == m-1` and `W[i-1].w == W[i].w`, positions `i-1`
   and `i` lie in the same (current, unbroken) segment, and appending `S[i]` did not shrink the
   segment's interval. In other words, every occurrence of `S[a..i-1]` is followed by `S[i]`, where `a`
   is the segment start. A mismatch at `i` would leave exactly `m-1 = bid` differences for `S[0..i-1]`.
   Each of the `m-1` complete segments then needs exactly one internal difference, so the partial
   segment `S[a..i-1]` must match exactly, and the base after it is forced to be `S[i]`, which
   contradicts the mismatch. So a mismatch at `i` is impossible: **admissible**. Gaps at `i` are still
   tried.
4. **Seed rule** (`:209-213`). While `ii = i - (L - seed_len) > 0`, a difference at `i` needs
   `SW[ii-1].bid <= m_seed - 1`, where `m_seed = k_seed - g` counts all differences so far. The seed is
   consumed first, so all of them are seed differences. The check applies for `ii >= 1`, i.e.
   `i >= L - seed_len + 1`, i.e. read positions `0 .. seed_len-2`. **The seed rule covers only the
   first `seed_len-1` bases.** Verified with 40 bp rCRS reads, one substitution at each read position,
   both strands, `bwa aln -l 32 -k 0 -n 3`: substitutions at positions 0-30 leave the read unmapped,
   positions 31-39 map (`work/bwa_spec/sims/seedtest/seedpos.out`). The seed restriction is a
   **constraint** (it defines what bwa can find), not a pruning heuristic.
5. **Non-GAPE caveat (with `-e`).** Then `m` ignores `n_gape`, but the D-array bound counts one
   difference per broken segment. A long insertion spanning two segments satisfies both segments while
   costing a single "difference", so the D prune and `allow_diff` are **not admissible** with `-e`.
   Long insertions across segment boundaries can be missed. With `m == 0`, extensions are also blocked
   for `i > 0` because `allow_diff` needs `bid <= m-1 = -1`. This does not affect the aDNA settings.
6. **Experimental check (GAPE mode, `-n 0.01 -o 2 -l 16500`).** Exhaustive search (no D prune, no
   allow_M, no shadow, no dedup) and "bounds only" gave **identical hit sets and scores for 1,000 of
   1,000 reads** while popping 16.2 M versus 7.3 M nodes (3.11).

### 3.7 Stopping rules

| rule | where | effect |
|---|---|---|
| score window | `:143` | Iterative mode: stop at the first popped entry with `score > best_score + s_mm`. Before the first hit `best_score` is unreachable, so the rule never fires and an unmappable read is searched exhaustively. |
| diff window | `:172` | At the first hit: `max_diff := min(D, best_diff+1)`. All later entries are pruned against the tighter budget. |
| top2b | `:174-175` | `best_cnt` sums the interval sizes of best-score hits. At the first **suboptimal** hit, if `best_cnt > max_top2`, stop without adding it. Because all best hits come first, this reads: "if `c1 > -R`, report no suboptimal hits". |
| queue limit | `:139` | `|Q| > max_entries` (2 M): abort and return whatever was found. That may be nothing, or not the best. On hg38 the largest queue seen was 443k entries (hum_mm3_L50, aDNA options); the limit was never reached in 98,000 searches (section 6). |
| `-N` | `:143`, `:171`, `bwtaln.c:257` | No score window, no diff window, `max_top2 = INT_MAX`: the search runs until the queue is empty or full. |

### 3.8 Duplicate removal and `gap_shadow`

* **Dedup** (`:176-180`): a hit **with at least one gap open** is dropped if an earlier hit has exactly
  the same `(k,l)`. This happens in tandem repeats, where different gap placements give the same
  aligned reference string. Mismatch-only hits are never deduplicated; two mismatch-only paths cannot
  produce the same aligned string with the same score anyway.
* **`gap_shadow(x = l-k+1, last_diff_pos, W)`** (`:86-96`, called for every added hit):

  ```
  j = 0
  for i in 0 .. last_diff_pos-1:
      if W[i].w > x: W[i].w -= x
      elif W[i].w == x: W[i].bid = 1; W[i].w = n - (++j)     // unique dummy widths
  ```
  `last_diff_pos` is non-zero only if the hit's last entry was created by a difference at `e.i > 0`.
  Given the hit logic, that means the hit was completed by the exact-match shortcut (`m == 0`) right
  after a difference. `S[0..last_diff_pos-1]` then matched exactly. For `i < last_diff_pos`, `W[i].w`
  is the occurrence count of `S[0..i]`, a single unbroken segment, since an exact occurrence exists.
  When it equals `x`, all occurrences of `S[0..i]` belong to this hit, so `bid := 1` forces at least
  one difference in `S[0..i]` for any later alignment. The only alignments removed are those that
  start at a position already reported, i.e. the same locus with a different and worse alignment. The
  subtraction branch models "occurrences already used up". If two hits share occurrences (the same
  start, different gaps), the subtraction can double-count, and in principle a genuine other locus
  could be pruned. This is the only locus-level heuristic in the search. Experiment: 0 loci lost on
  1,000 reads (3.11).

### 3.9 Output: the `.sai` file (`bwtaln.c:178-218`)

```
"SAI\1"                          4 bytes
gap_opt_t                        64 bytes (opt as parsed: max_diff=-1 and fnr=0.01f for -n 0.01)
per read, in input order:
    int32 n_aln
    n_aln x bwt_aln1_t (24 bytes):
        uint64 bits: n_mm:8 | n_gapo:8 | n_gape:8 | score:20 | n_ins:10 | n_del:10   (LSB first, GCC x86-64)
        uint64 k, uint64 l       // SA interval (rows of the text T)
```

Hits are stored in discovery order, i.e. non-decreasing score (3.3); samse depends on this.

### 3.10 What bwa is guaranteed to find (completeness)

Definitions. `S = revcomp(read)`, `L = len` (after trimming), `D = max_diff(L)`. An alignment `a` is
an end-to-end alignment of `S` to a substring of `T`. `mm(a)` counts mismatches, with every read N
counting as a mismatch; `go(a)` and `ge(a)` count gap opens and extensions. `diffs(a)` is
`mm+go+ge` (GAPE, the default) or `mm+go` (with `-e`), and `score(a) = 3mm + 11go + 4ge`.

**Admissible set** `A(read)`: alignments with

* (A1) `diffs(a) <= D`, and the read has at most `D` Ns;
* (A2) `go(a) <= min(-o, D(longest read in batch))`, `ge(a) <= max_gape` (6, or `-e`);
* (A3) the end-skip rule of 3.5 for every gap operation;
* (A4) if `L > seed_len`: at most `-k` differences placed at read positions `0..seed_len-2`;
* (A5) with `-e` only: the `-d` rule for long deletions;
* (A6) no deletion at the read's 3' end. With `-i >= 2`, no gap of any kind at either end (3.5).

**Soundness (always holds):** every reported hit is an element of `A(read)`, with exactly the reported
`n_mm`, `n_gapo`, `n_gape` and `score`.

**`-N` mode:** the reported loci are all loci of `A(read)` (GAPE mode), minus anything removed by
`gap_shadow` (3.8) and minus everything after a `max_entries` abort. The D-array and allow_M pruning
lose nothing (3.6).

**Default (iterative) mode:** let `s* = min score over A` and `d*` the `diffs` of the **first** hit
popped. If several alignments share score `s*` with different diff counts (for example 5 mismatches,
15, versus one 2-base gap, 15), `d*` depends on the LIFO order. Then:

```
reported loci = { a in A : score(a) <= s* + s_mm  and  diffs(a) <= min(D, d* + 1) }
                minus  gap_shadow losses
                minus  all a with score(a) > s*,  if (number of occurrences with score s*) > -R      [top2b]
                minus  everything after a max_entries abort
```

Before the first hit the D array is pristine, so the optimal score is always found unless the queue
overflows. Practical reading for the aDNA settings (`s_mm=3`, gap open 11):

* best hit with 0 mismatches: the window holds 0-1 mismatches; gapped hits are never reported;
* best with 1 mismatch: up to 2 mismatches;
* best with 2 mismatches (score 6): up to 3 mismatches; a gap (11) is still outside;
* best with >= 3 mismatches (score >= 9): window >= 12, so **one gap open (11) enters the window**;
* a best hit with a gap (11): window 14, so up to 4 mismatches or a 1-base gap plus 1 mismatch; the
  diff window `d*+1` limits this further.

**Not guaranteed by bwa** (what BreWeRY can find in addition): hits outside the window; hits beyond the
`-R` cap; anything after a `max_entries` abort; `gap_shadow` losses; with `-e`, insertions across D
segments; anything violating (A3)/(A4). These are design choices (seed, end-skip) or heuristics, not
correctness bugs.

**Superset criterion for BreWeRY.** If BreWeRY enumerates every alignment (or at least every locus)
with `diffs <= D`, `go <= -o`, `ge <= 6`, then every bwa hit is among them. That holds for any
relaxation of (A3)-(A5). The RY projection maps a DNA alignment to an RY alignment with the same gaps
and `mm_RY <= mm`, because transitions, including all C->T and G->A damage, vanish. Hence
`diffs_RY <= diffs <= D`, and an RY search with budget `D` is a superset at the locus level. To
reproduce bwa's *reported* set (c1, c2, X0, X1, MAPQ, XA) on top of that, compute DNA scores for all
verified hits and apply the window, top2b and `-R` exactly as above. BreWeRY's extra completeness
(no shadow losses, no queue abort) will only show up where bwa itself was truncated.

### 3.11 Completeness experiments (`work/bwa_spec/oracle/`)

Reference: the synthetic 19,487 bp four-contig set (`sims/synth`: rCRS, a mutated NUMT copy with
indels, a repeat contig with `(CA)40`, `(ACGTTGCA)20`, a 30-N hole and `NNNNRYK`, and a 60 bp contig).
Reads: 3,000, 15-150 bp, with damage, heavy damage, indels, Ns, random contaminants, contig-bridging
reads and circular-origin reads.

* **Part A, mismatch-only, real bwa.** `bwa aln -N -o 0 -m 100000000 -n 0.01 -l 16500` against a
  brute-force Hamming scan of `S` over the whole text `T`, with `Hamming <= D` and N mismatching
  everything. 3,000 reads: **0 loci missed by bwa, 0 extra** (`completeness_L45_adna.out`).
* **Part B, gapped, oracle variants, `-n 0.01 -o 2 -l 16500`, 1,000 reads <= 45 bp.**

  | variant | nodes popped | result |
  |---|---:|---|
  | V0 exhaustive (no D prune, no allow_M, no shadow, no dedup; `-N`) | 16,169,041 | reference |
  | V1 bounds only (D prune + allow_M) | 7,274,464 | identical loci **and** scores to V0 for 1,000 of 1,000 reads |
  | V2 exact bwa `-N` | 7,241,778 | 0 loci lost vs V1 (shadow and dedup removed alignments, never loci) |
  | V3 exact bwa default mode | 340,941 | equals the 3.10 window computed from V2, apart from **1 locus**: read `r00456` had 36 occurrences at the best score (> `-R 30`), so top2b dropped its 2-mismatch hit, as specified |

  Longer reads (<= 150 bp, 300 reads): PENDING_L150.

### 3.12 Consequences for an RY port of `bwt_match_gap` (derived from 3.3-3.10; not implemented here)

* **Branching.** For an RY read symbol `x`, the M step has one mismatch child (`1-x`) and the match
  child. A read N gives two mismatch children. Deletions have two children instead of four. Insertions
  are unchanged.
* **Bounds.** `bwt_cal_width` on the RY read in the RY index is a valid lower bound on **RY**
  differences, so the D prune, `allow_diff` and `allow_M` stay admissible in RY space. The `allow_M`
  argument (3.6) does not depend on alphabet size.
* **Scores.** RY score `3*mm_RY + 11*go + 4*ge` is a **lower bound** on the DNA score of every DNA
  alignment that projects onto the same RY path: same gaps, and `mm >= mm_RY`. The same holds for
  `diffs`. bwa's iterative window can therefore be reproduced exactly:
  1. Pop RY entries best-first.
  2. On an RY hit, verify each occurrence in DNA (`.pac`) and compute its DNA score.
  3. Keep the best DNA score `s*` and the `d*` of the best DNA hit.
  4. Stop when the popped RY score exceeds `s* + s_mm`. No unpopped completion can then land in bwa's
     window.
  5. Prune RY entries whose RY diffs exceed `min(D, d*+1)`.

  Until the first verified DNA hit exists, the search must run to RY budget `D`, as bwa does for
  unmappable reads.
* **Order matters for `d*`.** bwa takes `d*` from the *first* best-score hit it pops (LIFO
  tie-breaking, 3.10). An RY search will pop DNA-equal-score hits in a different order. A larger `d*`
  means a larger window, so take `d*` as the **maximum** `diffs` over all best-score DNA hits. That
  window contains bwa's whenever ties exist.
* **Constraints.** End-skip (A3) carries over unchanged, because it depends on positions only. The
  seed rule (A4) counts DNA differences and cannot be checked in RY. Dropping it, or applying it to RY
  differences only, is a relaxation, so the result is still a superset. The batch `-o` clamp (A2) and
  the N-count rejection (A1) carry over.
* **What will differ from bwa, by design.** No `gap_shadow` losses, no `max_entries` abort, more
  complete `c2` in rare cases, and the random choice among equal best hits (4.2).

---

## 4. samse (`bwase.c`) (track item d)

### 4.1 Flow (`bwa_sai2sam_se_core`, `bwase.c:507-577`)

```
bwase_initialize(): g_log_n[i] = (int)(4.343*ln(i) + 0.5), i = 1..255       (:501-505)
bns = bns_restore(prefix); srand48(bns->seed)        // seed = 11 from .ann -> deterministic  (:523-524)
read SAI magic + gap_opt_t; print header (@SQ..., -r @RG line, @PG)          (:528-534; bwa.c:380-401)
for each batch of 0x40000 reads (same trimming, from opt.mode and opt.trim_qual):
    for each read: read n_aln + aln[]; bwa_aln2seq_core(n_aln, aln, p, set_main=1, n_multi=-n)   (:543-553)
    bwa_cal_pac_pos(...)        // reloads .bwt + .sa from disk FOR EVERY BATCH (:150-151)
    bwa_refine_gapped(...)      // reads the whole .pac per batch (:293-297)
    bwa_print_sam1(..., mate = NULL)
```

### 4.2 Choosing the primary hit and counting (`bwa_aln2seq_core`, `bwase.c:22-94`)

```
if n_aln == 0: type = NO_MATCH; c1 = c2 = 0; return
best = aln[0].score; cnt = 0
for i = 0 .. while aln[i].score == best:                // aln sorted by score (3.3)
    sz = aln[i].l - aln[i].k + 1
    if drand48() * (sz + cnt) > cnt:                    // reservoir choice over all best occurrences
        take n_mm, n_gapo, n_gape, score from aln[i]; ref_shift = n_del - n_ins
        sa = aln[i].k + (bwtint_t)(sz * drand48())      // a second drand48 call, only when chosen
    cnt += sz
c1 = cnt;  c2 = sum of sizes of all remaining aln[] (all worse hits in the .sai)
type = c1 > 1 ? REPEAT : UNIQUE
```

Each best occurrence is chosen with equal probability. The `drand48` stream is shared across reads in
file order, so the output is deterministic for a given `.sai` and read order. An RY-index
implementation **cannot** reproduce the exact choice among equal hits, because the SA order differs.
The right equivalence test is "primary position is one of bwa's best-score positions, same
c1/c2/type/MAPQ".

**XA candidates** (`n_multi = samse -n`, default 3, `:50-93`): if the total number of occurrences in
`aln[]` (best and worse) is `> n+1`, there is no XA. Otherwise every occurrence of every `aln[]` entry
becomes a candidate (`gap = n_gapo+n_gape`, `mm`, `ref_shift`). The random-sampling branch is
unreachable (comment at `:78`).

### 4.3 Position and strand (`bwa_cal_pac_pos_core`, `bwase.c:131-142`; `bwa_sa2pos` 1.6)

`pos = bwa_sa2pos(sa, len + ref_shift)`. A junction-spanning hit gives `type = NO_MATCH`, i.e.
unmapped. XA candidates are converted the same way, and a candidate is **dropped** if its `pos` equals
the primary `pos` (forward coordinate only; strand is not compared) or if it spans the junction
(`:155-162`).

### 4.4 MAPQ (`bwa_approx_mapQ`, `bwase.c:101-110`)

```
max_diff = fnr > 0 ? bwa_cal_maxdiff(len, 0.02, fnr) : opt.max_diff        // len = trimmed length (:135)
if c1 == 0:        23          // unreachable for mapped reads
elif c1 > 1:        0          // repeat (several best-score occurrences)
elif n_mm == max_diff: 25      // mismatches only; gaps do not count
elif c2 == 0:      37
else:              max(0, 23 - g_log_n[min(c2, 255)])
                   // c2: 1->23, 2->20, 3->18, 4->17, 5->16, 6->15, 8->14, 10->13, 20->10, 50->6, 100->3, 150..177->1, >=178->0
```

`seQ = mapQ` (single-end MAPQ; sampe uses it). Consequences:

* `c2` counts **occurrences** inside bwa's window (3.10), including same-locus duplicates that
  `gap_shadow` did not remove. A uniquely placed read with one other hit one mismatch worse gets 23,
  not 37.
* aDNA: every damage mismatch adds to `n_mm`. A read whose best hit uses exactly `max_diff` mismatches
  gets 25 even when unique. With extra suboptimal hits found, MAPQ drops to 23 or lower.

### 4.5 `bwa_refine_gapped` (`bwase.c:287-331`, core `:169-199`)

Only for the primary when `n_gapo > 0` (and not NO_MATCH or MATESW), and for gapped XA candidates
(`:301-313`):

```
seq_reverse(len, seq)                                  // seq back to read orientation (:300)
query = strand ? rseq (revcomp of read) : seq          // aligned to the FORWARD reference
rb = pos; re = rb + len + ref_shift; ref = pac[rb..re)            (assert re <= l_pac)
w = max(SW_BW = 50, (int)(|rlen - len| * 1.5))
ksw_global(len, query, rlen, ref, m=5, mat = bwa_fill_scmat(1, 3), gapo=5, gape=1, w)   (ksw.c:504-611)
     // match +1, mismatch -3, any N -1 (bwa.c:109-118); a gap of length g costs 5 + g
fix-ups: trailing I -> S; leading I -> S; drop trailing D; drop leading D and shift pos by its length
```

* `ksw_global` is a banded global (end-to-end) DP. On ties `H` prefers the diagonal `M` (`d=0`) over
  `E`/`F` (`ksw.c:551-554`). The traceback runs from the end, so indels end up at the **leftmost**
  equivalent position. Verified: 40 reads with a 1-bp deletion or insertion inside rCRS homopolymer
  runs (length 5-7), both strands, always placed at the first base of the run
  (`work/bwa_spec/gapplace/gapplace.out`).
* The SW alignment may disagree with the backtracking alignment: different gap positions or mismatch
  counts. `XM/XO/XG` keep the **search** counts, while `NM/MD` come from the refined CIGAR.
* If the refined CIGAR could not be produced, the read becomes unmapped (`:313`), and failed XA
  candidates are removed (`:304-310`).

### 4.6 MD and NM (`bwa_cal_md1`, `bwase.c:201-249`)

These are computed against the forward `.pac`, with `rseq` for reverse-strand reads, over the CIGAR
(or `len` bases if there is no CIGAR). A mismatch is `ref != read` or read N. The ref base is printed
via `"ACGTN"`; it is never N, because `.pac` has random bases there. Deletions are written `^` plus
the ref bases. `NM` = mismatches + inserted bases + deleted bases. Soft clips are skipped.

### 4.7 Trimmed reads (`bwa_correct_trimmed`, `bwase.c:251-285`)

If `len < full_len`, an `S` of `full_len-len` is appended on the 3' side: CIGAR end for forward reads,
CIGAR start for reverse reads (merged with an existing S). Then `len = full_len`. SEQ/QUAL are printed
at full length, and `XC:i:<clip_len>` is added (`:446`).

### 4.8 The SAM record (`bwa_print_sam1`, `bwase.c:386-499`; `mate == NULL` for samse)

Mapped (`type != NO_MATCH`):

| column/tag | value |
|---|---|
| FLAG | `extra_flag` (0 in samse) `| 0x10` if strand, `| 0x4` if the alignment runs past the end of its contig (`p->pos + reflen - offset > contig_len`, `:402-403`) |
| RNAME, POS | contig of `pos` (`bns_cnt_ambi` -> `bns_pos2rid`); `POS = pos - offset + 1` |
| MAPQ | 4.4 |
| CIGAR | refined CIGAR, or `<len>M` if ungapped; plus the trimming S |
| RNEXT PNEXT TLEN | `* 0 0` |
| SEQ, QUAL | in reference orientation: reverse-complemented and reversed for strand 1 (`bwa_print_seq`, `:366-384`; `:439-442`); `*` if there is no quality |
| `RG:Z` | from `-r` |
| `BC:Z` | barcode (`-B`) |
| `XC:i` | `clip_len` if trimmed |
| `XT:A` | `"NURM"[type]` (U unique, R repeat, M mate-rescued), overridden to `N` if more than 10 reference N bases are overlapped (`nn > 10`; the count covers one hole only, 1.6) |
| `NM:i` | 4.6 (`CM:i` without COMPREAD) |
| `XN:i` | `nn`, if > 0 |
| `SM:i`, `AM:i` | sampe only |
| `X0:i` | `c1`; not printed for MATESW |
| `X1:i` | `c2`, only if `c1 <= max_top2` (`-R` from the `.sai`) |
| `XM:i`, `XO:i`, `XG:i` | `n_mm`, `n_gapo`, `n_gapo + n_gape` (search counts; XG is the total gap length in GAPE mode) |
| `MD:Z` | 4.6 |
| `XA:Z` | `name,{+|-}POS,CIGAR,NM;` per remaining candidate. CIGAR is the refined one for gapped candidates, else `<len>M`, where `len` is the **full** length after trimming correction. "NM" is `gap + mm` from the search, i.e. `n_gapo+n_gape+n_mm`, not recomputed |

Unmapped: `QNAME flag|0x4 * 0 0 * * 0 0 SEQ QUAL [RG] [BC] [XC]`. SEQ is in the original orientation
(in sampe it can be reverse-complemented, see 5.7).

Header (`bwa.c:380-401`): one `@SQ\tSN:name\tLN:len` per contig (`AH:*` for alt contigs), the `-r`
line, then `@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188\tCL:<argv>` (`main.c:68-70`).

### 4.9 Edge cases

* **Contig ends.** There are no separators, so a read overhanging a contig end aligns into the
  neighbouring contig (or into random-base N stretches) if the overhang fits in the difference budget.
  It is printed with RNAME/POS of the contig where it **starts**, flag `0x4` set, and all other fields
  (MAPQ, CIGAR, tags) present. Downstream tools will treat it as unmapped.
* **End of `F`.** The forward/reverse-complement junction is caught by `bwa_sa2pos` (unmapped).
* **Circular rCRS.** Reads spanning position 16569 -> 1 cannot align end-to-end except within the
  budget. The synthetic set included such reads (class `circ`). For BreWeRY's rCRS development, decide
  on explicit circular handling (for example indexing rCRS plus its first `L_max` bases and folding
  coordinates). bwa has none.
* **Ns in reads** are mismatches (`XM` counts them) and MD shows the reference base. Ns in the
  reference are random bases (1.2).

---

## 5. sampe (`bwape.c`) (track item e) **(code reading, plus the sanity experiment in 5.9)**

### 5.1 Options (`bwape.c:53-66`, `:740-756`)

| opt | field | default | meaning |
|---|---|---|---|
| `-a INT` | `max_isize` | 500 | Maximum insert size, **used only when the insert size could not be estimated** (`ii->high == 0`) or with `-A` |
| `-o INT` | `max_occ` | 100,000 | Skip pairing if either read has more than INT occurrences in its `.sai` (`:331`) |
| `-n INT` | `n_multi` | 3 | XA limit for reads in proper pairs (and for unpaired reads) |
| `-N INT` | `N_multi` | 10 | XA limit for discordant pairs with both ends mapped |
| `-c FLOAT` | `ap_prior` | 1e-5 | Prior of a chimeric pair (lower bound) |
| `-P` | `is_preload` | off | Load BWT+SA+PAC once; otherwise they are reloaded per batch |
| `-s` | `is_sw = 0` | SW on | Disable Smith-Waterman mate rescue |
| `-A` | `force_isize` | off | Discard the insert-size estimate, so SW rescue is off (`ii->avg < 0`) and `-a` is used |
| `-r STR`, `-f FILE` | | | read group line, output |

The pair type is always FR (`BWA_PET_STD`); other types `exit(1)` (`:211-214`). The `gap_opt_t` of
**read 2's** `.sai` overwrites read 1's for printing and max_top2 (`:658-662`).

### 5.2 Flow (`bwa_sai2sam_pe_core`, `:624-731`)

```
srand48(bns->seed)
per batch (0x40000 pairs; both files read in lockstep, names must match after /1 /2 stripping (:709)):
    bwa_cal_pac_pos_pe:                         (:260-403)
        for each pair, each end j: read aln; bwa_aln2seq (set_main, no multi) -> primary, c1, c2, type
            mapQ = seQ = bwa_approx_mapQ; pos/strand = bwa_sa2pos; junction -> NO_MATCH
            extra_flag |= 0x1 | (j==0 ? 0x40 : 0x80)
        infer_isize(...)  (5.3); if it fails, use last batch's estimate; -A discards it
        for each pair with both ends UNIQUE/REPEAT and n_occ <= max_occ: pairing() (5.4)
        XA candidates (5.7)
    bwa_paired_sw (5.6)
    bwa_refine_gapped for both ends; print r1 with mate r2, then r2 with mate r1
```

### 5.3 Insert size (`infer_isize`, `bwape.c:81-154`)

* Uses pairs with **both** `mapQ >= 20`. `x = |pos difference| + len of the later read` (strand is
  ignored), kept if `x < 100000`. Needs at least 20 such pairs, otherwise it fails.
* Quartiles `p25, p50, p75` (index `(int)(tot*q + 0.5)`).
  `low = max(longest read in batch, p25 - 2*(p75-p25))`, `high = p75 + 2*(p75-p25)`
  (`OUTLIER_BOUND 2.0`). Mean and std (divided by n) come from values in `[low, high]`.
* `high_bayesian`: the smallest `y` in `1.0, 1.01, ... < 10` with
  `0.5*erfc(y/sqrt2) < ap_prior / l_pac * (y*std + avg)` (user `-c` prior), then
  `high_bayesian = y*std + avg`. The prior used later by SW rescue is
  `ii->ap_prior = max(-c, 0.01*(n_ap+0.01)/tot)`, where `n_ap` is the number of pairs above
  `high_bayesian`.
* Verified on rCRS (5.9): percentiles (164, 181, 199), so low/high = 94/269, 179.6 +/- 25.0, maximum
  insert 307 (5.09 sigma).

### 5.4 Pairing (`pairing`, `bwape.c:156-254`)

* Every occurrence of every `.sai` entry of both ends is converted to `(pos, strand, end, aln index)`
  (`:333-366`) and the list is sorted by position. A forward-strand occurrence is remembered as one of
  the **last two** forward positions of its end. Each reverse-strand occurrence `v` is tested against
  the last two forward occurrences `u` of the **other** end (`:198-210`). Only FR orientation counts:
  the forward read must be upstream.
* Accept `(u,v)` if `v.pos > u.pos`, `isize = v.pos + len(v) - u.pos >= max(full_len)` and either
  `isize <= high_bayesian` (estimate available) or `isize <= -a` (no estimate).
* Pair score: `(score_u + score_v) * 10`, plus, with an estimate,
  `(int)(-4.343*ln(0.5*erfc(|isize-avg|/std/sqrt2)) + .499)`. Ties are broken by a hash of the
  positions (`:174`). `o_n` counts pairs at the best score, `subo_n` those below.
* If a best pair exists: both ends get `0x2` (proper pair). An end whose primary differs from the
  paired occurrence is **moved**: `pos`, `strand`, `n_mm`, `n_gapo`, `n_gape` and `score` are replaced
  (`__pairing_aux2`, `:183-192`). Quirk: `ref_shift`, `c1` and `c2` are **not** updated, so
  `X0/X1/MAPQ` describe the single-end best, and `bwa_refine_gapped` uses the old `ref_shift`.

### 5.5 Pair MAPQ (`bwape.c:217-252`)

```
mapQ_p = 0
if o_n == 1:
    if no suboptimal pair: mapQ_p = 29
    elif (subo_score - o_score) > s_mm*10: mapQ_p = 23        // > 30
    else: mapQ_p = max(0, (subo_score - o_score)/2 - g_log_n[min(subo_n,255)])
if neither end moved:
    if both mapQ > 0: both mapQ = min(60, mapQ0 + mapQ1)
    else: the end with mapQ 0 gets min(mapQ_p + 7, other's mapQ)
elif one end moved: moved.seQ = 0; moved.mapQ = min(other.mapQ, mapQ_p)
else (both moved): seQ = 0 for both; mapQ = max(0, mapQ_p - 20)
```

### 5.6 Smith-Waterman mate rescue (`bwa_paired_sw`, `bwape.c:405-622`)

* Runs only with SW enabled and an insert-size estimate. The pair must **not** be a proper pair, and
  at least one end needs `mapQ >= 17` (`SW_MIN_MAPQ`) (`:515`).
* For each mapped end `ref`, the mate is searched in a window:
  * `ref` on the forward strand: the mate is placed downstream on the reverse strand, using `rseq`:
    `[pos + avg - 3std - 1.5len, +6std + 2len]`, starting no earlier than the end of `ref`.
  * `ref` on the reverse strand: the mate is placed upstream on the forward strand:
    `[pos + len - avg - 3std - 0.5len, ...]`, ending no later than `pos`.
* `bwa_sw_core` (`:409-494`):
  * Reject if more than 25% of the bases are N or fewer than 20 are non-N.
  * Local SW: `ksw_align`, match 1, mismatch -3, gap 5+g, with `KSW_XSUBO|KSW_XSTART`.
  * Global re-alignment of the local region with `ksw_global` (band 50).
  * Reject if score < 20, if the second-best score equals the best (tandem), or if the global score
    differs from the local one.
  * Reject if fewer than 20 aligned bases on either side.
  * Unaligned ends become S. Counts `n_mm`/`n_gapo`/`n_gape` are taken from the CIGAR.
* If the end was already mapped (discordant), compare phred-like penalties (`:571-583`):
  * `s_old = (int)((9mm + 13go + 2ge)/3*8 + .499) - 4.343 ln(ii->ap_prior / l_pac)`.
  * `s_new = (int)((9mm' + 13go' + 2ge' + 3*clip)/3*8 + .499) + (int)(-4.343 ln(0.5*erfc(1.5/sqrt2) + .499))`.
    Note that the `+ .499` sits **inside** the `log`, so this term is 2, not the presumably intended 12.
  * The SW result is rejected if `s_old < s_new`. `mq_adjust[k] = |s_old - s_new|` caps the MAPQ
    afterwards.
* Fixing (`:591-613`), applied only if the new position differs from the current one:

  ```
  k = end to fix; if both rescues succeeded, the end with the lower mapQ; its mate 1-k is the anchor
  mapQ = both succeeded ? |mapQ[0] - mapQ[1]| : mapQ[1-k]
  mapQ = min(mapQ, max(1, mapQ[1-k] - mapQ[k]/2 - 8))
  mapQ[k] = mapQ[1-k] = mapQ;  seQ[k] = seQ[1-k] = min(seQ[1-k], mapQ)
  mapQ[k] = min(mapQ[k], mq_adjust[k]);  seQ[k] = min(seQ[k], mq_adjust[k])     // mq_adjust = 255 if k was unmapped
  ```
  The fixed end becomes `type = MATESW` (`XT:A:M`, no X0/X1). It gets strand `1 - anchor.strand`, the
  SW CIGAR and counts, and `seQ = anchor.seQ`. Both ends get `0x2` (`__set_fixed`, `:539-547`).

### 5.7 Output specifics in sampe (`bwa_print_sam1` with mate)

* Flags: `0x1`, `0x40`/`0x80`, `0x2` (pairing or rescue), `0x8` if the mate is unmapped, `0x20` if the
  mate is reverse.
* An **unmapped read with a mapped mate** takes the mate's `pos` **and strand**: flag `0x4`, plus `0x10`
  if the mate is reverse. CIGAR is `*`, TLEN 0, and SEQ/QUAL are printed reverse-complemented when the
  mate is reverse (`:393-397`).
* RNEXT is `=` or the mate's contig. PNEXT is the mate's POS. TLEN is `pos5(mate) - pos5(self)` on the
  same contig, else 0. `pos5` is `pos` for forward reads and the exclusive end for reverse reads
  (`:359-364`, `:430`).
* Tags `SM:i` = seQ and `AM:i` = min(seQ, mate seQ) (`:455`).
* XA (`:370-388`): for an end that is not a proper pair and whose mate is mapped, the limit is `-N`,
  unless `c1+c2-1 > -N`, in which case `-n` applies (and so no XA). Otherwise the limit is `-n`.
* Barcodes of the two ends are concatenated (`:703-706`).

### 5.8 Notes for aDNA

* Merged reads (leeHom, AdapterRemoval) are single-end, so samse applies. Unmerged pairs go through
  sampe. bwa needs two separate `.sai`/read streams in lockstep. Mixed BAMs need `-b -0/-1/-2` and
  three `aln` runs (`safari_and_conventions.md` section 3.7).
* sampe's insert-size model and SW rescue assume Illumina-like FR fragments much longer than the reads.
  aDNA fragments are often barely longer than the reads (they would have been merged otherwise).

### 5.9 Sanity experiment (`work/bwa_spec/sampe/`)

3,000 rCRS pairs, 50 bp reads, fragment length N(180, 25). 5% have read 2 carrying 8 substitutions
(`mut2`, unmappable by aln with `max_diff` 4). 3% have read 2 from a far, random place (`disc`).

* Normal pairs: flags 99/147 and 83/163, **MAPQ 60** (37 + 37 capped).
* `mut2`: 39 of 142 singletons were rescued (`[bwa_paired_sw] 39 out of 142 Q17 singletons are mated`).
  Rescued mates have `XT:A:M`, no X0/X1, soft-clipped CIGARs (e.g. `28M22S`) and **MAPQ 29** on both
  ends (`37 - 0/2 - 8`). The rest are flag 133/181 (unmapped, placed at the mate, with `0x10` copied
  from a reverse mate).
* `disc`: flags 65/129 and 81/161, MAPQ 37 each, no `0x2`. SW tried 85 of them and fixed none.

---

## 6. Performance anatomy (track item f)

### 6.1 Measured on hg38 (`work/bwa_spec/perf/`)

1,000 reads per class. Time is bwa's own `clock()` for "calculate SA coordinate" (search only), in
**ms per read**, with `-t 1` and 3 jobs in parallel on Cascade Lake. Option sets: A = `-n 0.01 -o 2
-l 16500` (aDNA), B = default, C = `-l 16500`, D = `-n 0.01`, E = `-o 2`, F = `-n 0.01 -l 16500`,
G = `-n 0.01 -o 2`. Read classes: human exact; human with k random substitutions; human with
aDNA-like damage (C->T 5', G->A 3', `p=0.35*0.65^i`); E. coli; uniform random.

| class | A_adna | B_default | C_l16500 | D_n001 | E_o2 | F_n001_l16500 | G_n001_o2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| hum_exact_L30 | 0.13 | 0.18 | 0.17 | 0.13 | 0.18 | 0.13 | 0.18 |
| hum_exact_L50 | 0.20 | 0.18 | 0.23 | 0.17 | 0.17 | 0.23 | 0.23 |
| hum_exact_L70 | 0.20 | 0.20 | 0.25 | 0.26 | 0.28 | 0.27 | 0.21 |
| hum_mm1_L50 | 0.59 | 0.45 | 0.45 | 0.36 | 0.33 | 0.47 | 0.46 |
| hum_mm2_L50 | 3.42 | 0.73 | 1.33 | 0.58 | 0.70 | 2.84 | 0.57 |
| hum_mm3_L50 | 9.78 | 0.68 | 1.01 | 0.70 | 0.71 | 11.20 | 0.94 |
| hum_mm4_L50 | 13.11 | 0.93 | 1.57 | 1.07 | 1.34 | 11.37 | 1.37 |
| hum_dmg_L50 | 0.66 | 0.36 | 0.46 | 0.38 | 0.30 | 0.83 | 0.39 |
| ecoli_L30 | 13.52 | 0.49 | 0.40 | 9.88 | 0.55 | 8.27 | 12.67 |
| ecoli_L50 | 6.74 | 0.20 | 0.21 | 0.35 | 0.22 | 5.76 | 0.30 |
| ecoli_L70 | 3.75 | 0.16 | 0.13 | 0.31 | 0.14 | 3.01 | 0.43 |
| rand_L30 | 14.65 | 0.44 | 0.40 | 9.07 | 0.45 | 9.94 | 14.46 |
| rand_L50 | 5.47 | 0.28 | 0.21 | 0.33 | 0.27 | 5.40 | 0.28 |
| rand_L70 | 3.65 | 0.13 | 0.16 | 0.37 | 0.14 | 3.40 | 0.36 |

Search-tree statistics from the instrumented re-implementation (same `.sai` as bwa; node counts are
exact, times are not comparable to bwa's):

| opts | class | D | mean D-bound | mapped % | nodes popped: mean / median / p99 | max queue | ended by: queue empty / score window / top2b / max_entries | bwa ms/read | bwa us/node |
|---|---|---:|---:|---:|---|---:|---|---:|---:|
| A | hum_exact_L30 | 3 | 0.00 | 100.0 | 79 / 82 / 114 | 196 | 0 / 907 / 93 / 0 | 0.13 | 1.65 |
| A | hum_exact_L50 | 4 | 0.00 | 100.0 | 105 / 102 / 177 | 356 | 0 / 961 / 39 / 0 | 0.20 | 1.91 |
| A | hum_exact_L70 | 5 | 0.00 | 100.0 | 127 / 122 / 221 | 516 | 0 / 972 / 28 / 0 | 0.20 | 1.57 |
| A | hum_mm1_L50 | 4 | 0.98 | 100.0 | 760 / 544 / 3042 | 14310 | 0 / 978 / 22 / 0 | 0.59 | 0.78 |
| A | hum_mm2_L50 | 4 | 1.64 | 100.0 | 14610 / 13309 / 44540 | 167907 | 0 / 980 / 20 / 0 | 3.42 | 0.23 |
| A | hum_mm3_L50 | 4 | 1.92 | 100.0 | 35033 / 24633 / 127230 | 442729 | 0 / 990 / 10 / 0 | 9.78 | 0.28 |
| A | hum_mm4_L50 | 4 | 2.04 | 100.0 | 44583 / 34766 / 123733 | 383258 | 0 / 992 / 8 / 0 | 13.11 | 0.29 |
| A | hum_dmg_L50 | 4 | 0.37 | 100.0 | 1418 / 106 / 19486 | 284594 | 0 / 969 / 31 / 0 | 0.66 | 0.47 |
| A | ecoli_L30 | 3 | 1.28 | 0.5 | 56513 / 47808 / 177223 | 142468 | 997 / 3 / 0 / 0 | 13.52 | 0.24 |
| A | ecoli_L50 | 4 | 2.78 | 0.0 | 38946 / 23866 / 328024 | 133126 | 1000 / 0 / 0 / 0 | 6.74 | 0.17 |
| A | ecoli_L70 | 5 | 3.95 | 0.0 | 21768 / 16399 / 187307 | 138134 | 1000 / 0 / 0 / 0 | 3.75 | 0.17 |
| A | rand_L30 | 3 | 1.23 | 0.4 | 58612 / 50895 / 156821 | 140477 | 997 / 3 / 0 / 0 | 14.65 | 0.25 |
| A | rand_L50 | 4 | 2.81 | 0.0 | 31140 / 24705 / 152414 | 119948 | 1000 / 0 / 0 / 0 | 5.47 | 0.18 |
| A | rand_L70 | 5 | 3.98 | 0.0 | 18763 / 17785 / 49920 | 52209 | 1000 / 0 / 0 / 0 | 3.65 | 0.19 |
| F | hum_exact_L30 | 3 | 0.00 | 100.0 | 79 / 82 / 114 | 196 | 0 / 907 / 93 / 0 | 0.13 | 1.65 |
| F | hum_exact_L50 | 4 | 0.00 | 100.0 | 105 / 102 / 177 | 356 | 0 / 961 / 39 / 0 | 0.23 | 2.20 |
| F | hum_exact_L70 | 5 | 0.00 | 100.0 | 127 / 122 / 221 | 516 | 0 / 972 / 28 / 0 | 0.27 | 2.12 |
| F | hum_mm1_L50 | 4 | 0.98 | 100.0 | 760 / 544 / 3042 | 14310 | 0 / 978 / 22 / 0 | 0.47 | 0.62 |
| F | hum_mm2_L50 | 4 | 1.64 | 100.0 | 14610 / 13309 / 44540 | 167907 | 0 / 980 / 20 / 0 | 2.84 | 0.19 |
| F | hum_mm3_L50 | 4 | 1.92 | 100.0 | 35033 / 24633 / 127230 | 440098 | 0 / 990 / 10 / 0 | 11.20 | 0.32 |
| F | hum_mm4_L50 | 4 | 2.04 | 100.0 | 44583 / 34766 / 123733 | 319974 | 0 / 992 / 8 / 0 | 11.37 | 0.26 |
| F | hum_dmg_L50 | 4 | 0.37 | 100.0 | 1418 / 106 / 19486 | 283058 | 0 / 969 / 31 / 0 | 0.83 | 0.59 |
| F | ecoli_L30 | 3 | 1.28 | 0.3 | 35520 / 31413 / 99230 | 73450 | 999 / 1 / 0 / 0 | 8.27 | 0.23 |
| F | ecoli_L50 | 4 | 2.78 | 0.0 | 26006 / 18334 / 180089 | 67357 | 1000 / 0 / 0 / 0 | 5.76 | 0.22 |
| F | ecoli_L70 | 5 | 3.95 | 0.0 | 15491 / 12483 / 106279 | 67959 | 1000 / 0 / 0 / 0 | 3.01 | 0.19 |
| F | rand_L30 | 3 | 1.23 | 0.3 | 36755 / 33120 / 86266 | 68743 | 999 / 1 / 0 / 0 | 9.94 | 0.27 |
| F | rand_L50 | 4 | 2.81 | 0.0 | 22026 / 18811 / 85160 | 60608 | 1000 / 0 / 0 / 0 | 5.40 | 0.25 |
| F | rand_L70 | 5 | 3.98 | 0.0 | 14096 / 13602 / 33584 | 27285 | 1000 / 0 / 0 / 0 | 3.40 | 0.24 |
| B | hum_exact_L30 | 2 | 0.00 | 100.0 | 79 / 82 / 114 | 196 | 0 / 907 / 93 / 0 | 0.18 | 2.29 |
| B | hum_exact_L50 | 3 | 0.00 | 100.0 | 105 / 102 / 177 | 356 | 0 / 961 / 39 / 0 | 0.18 | 1.72 |
| B | hum_exact_L70 | 4 | 0.00 | 100.0 | 127 / 122 / 221 | 516 | 0 / 972 / 28 / 0 | 0.20 | 1.57 |
| B | hum_mm1_L50 | 3 | 0.98 | 100.0 | 686 / 533 / 2792 | 14310 | 0 / 978 / 22 / 0 | 0.45 | 0.66 |
| B | hum_mm2_L50 | 3 | 1.64 | 100.0 | 1947 / 1077 / 17878 | 14792 | 0 / 980 / 20 / 0 | 0.73 | 0.37 |
| B | hum_mm3_L50 | 3 | 1.92 | 76.8 | 2674 / 1634 / 16434 | 23652 | 233 / 765 / 2 / 0 | 0.68 | 0.25 |
| B | hum_mm4_L50 | 3 | 2.04 | 5.1 | 4563 / 2427 / 28609 | 25034 | 952 / 48 / 0 / 0 | 0.93 | 0.20 |
| B | hum_dmg_L50 | 3 | 0.37 | 99.9 | 538 / 106 / 5208 | 49623 | 1 / 968 / 31 / 0 | 0.36 | 0.67 |
| B | ecoli_L30 | 2 | 1.28 | 0.0 | 1385 / 1210 / 3851 | 3130 | 1000 / 0 / 0 / 0 | 0.49 | 0.35 |
| B | ecoli_L50 | 3 | 2.78 | 0.0 | 850 / 628 / 5375 | 2170 | 1000 / 0 / 0 / 0 | 0.20 | 0.24 |
| B | ecoli_L70 | 4 | 3.95 | 0.0 | 450 / 326 / 2845 | 1735 | 1000 / 0 / 0 / 0 | 0.16 | 0.36 |
| B | rand_L30 | 2 | 1.23 | 0.1 | 1430 / 1271 / 3412 | 2538 | 1000 / 0 / 0 / 0 | 0.44 | 0.31 |
| B | rand_L50 | 3 | 2.81 | 0.0 | 725 / 637 / 2429 | 1477 | 1000 / 0 / 0 / 0 | 0.28 | 0.39 |
| B | rand_L70 | 4 | 3.98 | 0.0 | 403 / 356 / 1194 | 735 | 1000 / 0 / 0 / 0 | 0.13 | 0.32 |

`D` = max_diff. The D-bound is `W[L-1].bid`, the lower bound on differences for the whole read. "bwa us/node" = bwa ms/read divided by the mean number of popped nodes (it includes the fixed per-read cost, so it is inflated for cheap reads). Sources: `perf/anatomy_table.py`, `perf/probe2/*.tsv`, `perf/perf_times.tsv`.

### 6.2 Where the time goes (reasoning from the code, confirmed by the counts)

* **Cost per node.** Each expanded entry costs one `bwt_2occ4` (`bwtgap.c:201`): one or two random
  64-byte Occ blocks in a 3.1 GB `.bwt`, so roughly one cache/TLB miss per node. Plus up to 5 pushes
  and an ordered pop. bwa time divided by nodes is about **0.2-0.3 us per popped node** on this machine
  (for example A/rand_L30: 14.65 ms / 58.6k nodes; A/hum_mm3_L50: 9.78 ms / 35.0k). Fixed per-read
  costs: `bwt_cal_width` (2 Occ per base) and the exact path (about L pops). Together these come to
  0.13-0.2 ms for exact human reads.
* **Unmappable reads (contaminants: E. coli, random).** No hit is ever found, so `best_score` stays
  unreachable, the score window never closes (`:143`), and `max_diff` is never tightened. Of 1,000
  reads, 997-1,000 end only when the **queue empties**. In other words bwa runs a complete `-N` search
  of the whole `D`-difference tree, limited only by the D-array bound and by intervals running empty.
  The size of that tree depends on the *slack* `D - W[L-1].bid`, i.e. how many differences can be
  spent freely:
  * In hg38, a random string stops occurring after about 16-17 bases (log4 6.2e9 = 16.3). Each greedy
    segment is that long plus the failing base, so a random read gets about one break per 17-18
    bases, and an incomplete last segment does not count. Measured mean bound: random reads
    1.23 / 2.81 / 3.98 and E. coli 1.28 / 2.78 / 3.95 at 30 / 50 / 70 bp. The mean slack `D - bound`
    is 1.77 / 1.19 / 1.02 (random).
  * `-n 0.01` gives `D` = 3 at 30 bp, 4 at 50 bp, 5 at 70 bp: slack of about 1.5-2 at 30 bp but only
    about 1 at 70 bp. Hence the counter-intuitive ordering: **unmappable 30-mers are the slowest**
    (A: 13.5-14.7 ms), and 70-mers are 3.7x faster.
  * A seed only helps reads longer than `seed_len`. D/ecoli_L30 (`-n 0.01`, default seed) is still
    9.9 ms because a 30 bp read is not seeded. At 50 bp the 31 bp seed with at most 2 differences
    collapses the tree (0.35 ms).
  * With the default `-n 0.04`, `D = 2` up to 37 bp, so B/ecoli_L30 costs 0.49 ms.
* **Mappable reads.** After the first (optimal) hit, the search must still empty every queue entry
  with `score <= s* + 3`, i.e. explore every partial alignment with one more mismatch than the best,
  until its interval empties (about 16 bases in hg38) or the D bound kills it.
  * Exact reads: about 100 nodes, 0.13-0.2 ms.
  * k substitutions (A): k=1: 0.6 ms (760 nodes); k=2: 3.4 ms (14.6k); k=3: 9.8 ms (35.0k);
    k=4: 13.1 ms (44.6k).
  * The jump at k=3 is the gap open: `s* = 9` gives a window of 12, which is **at least 11**, so
    every allowed position (L - 2*5) spawns an insertion and up to four deletion children, and each of
    those survives for about 16 more bases.
  * Without the seed (`-l 16500`), differences may be placed anywhere from the very first base; with
    `-l 32 -k 2` only 2 of them can sit in the first 31 bases. Hence C (`-l 16500` alone) is already
    1.3-1.6 ms for k=2-4, versus 0.7-0.9 ms for B.
* **Damaged reads.** A true aDNA read with m damage mismatches behaves like `hum_mm{m}`. The damage
  class (mean D bound 0.37: most reads carry 0-1 damage events) costs 0.66 ms on average, but its p99 is about 20k nodes, because heavily
  damaged reads cost as much as hum_mm2-3 or contaminants.
* **The queue limit is not the bottleneck.** The largest queue seen was 443k entries (A/hum_mm3_L50),
  below `-m 2000000`, and no search was aborted.
* **Other costs.** `samse` reloads `.bwt` + `.sa` (4.6 GB for hg38) for every batch of 262,144 reads
  (`bwase.c:150-151`). Each SA lookup costs up to 31 LF steps. samse needs one lookup for the primary
  plus at most `-n`+1 for XA. sampe converts **every** occurrence of every hit of both ends (up to
  `-o` = 100,000 per end, `bwape.c:326-366`), so repeats are expensive there.

### 6.3 What this means for an RY search

* An RY search (2 symbols) has 1 alternative per mismatch instead of 3, but intervals stay non-empty
  about twice as long (about 32 vs 16 symbols in hg38). Per difference, the number of nodes before an
  interval dies is therefore about 1x32 vs 3x16: similar. The difference is in the budget. Damage
  (transitions) is free in RY, so the RY budget for a damaged read only has to cover transversions and
  gaps. For BreWeRY's superset guarantee, however, the RY search must still allow `D` RY differences.
* The D-array bound in RY space is weaker: one break per about 32 symbols, so a 30-mer has a bound of
  about 0-1. The slack for contaminants is therefore larger than in DNA. Contaminants are where bwa
  spends its time, and probably where BreWeRY will too.
* Verification in DNA needs one SA lookup per candidate occurrence (1.5, 1.8). Candidate intervals in
  RY space are wider, so SA sampling density matters more than for bwa.

---

## 7. Licenses of reusable files (track item g)

bwa as a package is GPLv3 (`COPYING`; `README.md:28`). Per-file headers:

| file | license (header) | copyright | notes for a GPLv3 BreWeRY |
|---|---|---|---|
| `bwt_gen.c` | **GPL v2 or later** | Wong Chi Kwong 2004 (BWT-SW) | compatible (use under GPLv3); keep the header |
| `QSufSort.c`, `QSufSort.h` (required by `bwt_gen.c`) | Larsson's licence: "may be used freely for any purpose", but source distributions must state the original source, retain the notice and **clearly mark alterations** | N. Jesper Larsson 1999, modified by Wong Chi Kwong 2004 | compatible; mark any changes |
| `is.c` | MIT-style (sais-lite) | Yuta Mori 2008 | keep the notice |
| `bntseq.c`, `bntseq.h` | MIT | Genome Research Ltd 2008 | keep the notice |
| `bwt.c`, `bwt.h` | MIT | Genome Research Ltd 2008 | keep the notice |
| `bwtindex.c` | MIT | Genome Research Ltd 2008 | keep the notice |
| `utils.c`, `utils.h` | MIT | Genome Research Ltd 2008 | keep the notice |
| `ksw.c` | MIT | Attractive Chaos 2011 | `ksw.h` has no header (GPLv3 by package; upstream klib is MIT) |
| `kseq.h`, `khash.h`, `kvec.h`, `ksort.h` | MIT | Attractive Chaos 2008-2011 | keep the notice |
| `kstring.c/h` | no header | - | GPLv3 by package (the upstream klib copy is MIT) |
| `bwtaln.c/h`, `bwtgap.c/h`, `bwase.c/h`, `bwape.c`, `bwaseqio.c`, `bwa.c/h`, `bamlite.c/h`, `main.c` | no header | Heng Li | GPLv3 (package licence) |
| `rope.c`, `rle.c` (rb2 builder) | no header | - | GPLv3 by package. NEWS 0.7.13 says ropebwt2 has a permissive licence upstream |

Every option is compatible with a GPLv3 BreWeRY. Obligations: keep the MIT, sais and Larsson notices,
and mark modifications to QSufSort. htslib (MIT/BSD) is handled by the scaffold track.

---

## 8. Port checklist (what BreWeRY must reproduce for bwa-equivalent output)

1. Index text `T = F . rc(F)` in RY. N bases replaced by `lrand48()&3` with `srand48(11)` in contig
   order, if N regions should behave as in bwa. Keep the `.ann/.amb` semantics, including holes being
   runs of the same character.
2. `max_diff(L)` as in 2.2, from the trimmed length. Keep the C `float` for `fnr`.
3. Read preprocessing: `-q` trimming with the 35 bp floor, `/1` `/2` stripping, BAM reverse-strand
   records flipped back, barcodes, Illumina-1.3 quality shift.
4. Hit set: the admissible set of 3.10, then the window (`best+s_mm`, `d*+1`), top2b with `-R`, and
   `c1`/`c2` as occurrence counts. To be a superset, search exhaustively within budget `D` and then
   apply the window.
5. samse: the random choice among best occurrences (equivalence class only), MAPQ table 4.4, junction
   and contig-bridging rules, `bwa_refine_gapped` with `ksw_global(1,-3,5,1,band)` (left-aligned),
   MD/NM from the refined alignment, `XM/XO/XG` from the search, `XA` rules (`n_occ <= n+1`, primary
   position excluded, "NM" = gap+mm), `X1` only if `c1 <= -R`, `XT:A:N` if more than 10 Ns,
   `XC` for trimming, tag order as in 4.8.
6. sampe: 5.3-5.7, including the quirks (FR only, last-two-forward-positions pairing, `ref_shift`
   not updated when moving).
7. Do not copy bwa's per-batch index reload or its 2-bit Occ layout for RY.

---

## 9. Artifacts and how to reproduce

All under `work/bwa_spec/`. Python is always run as `python3 -I`.

| path | purpose |
|---|---|
| `oracle/bwa_oracle.py` | Python oracle: `aln` (byte-identical `.sai`), `samse` (byte-identical SAM), `cmpsai` |
| `oracle/completeness.py`, `oracle/run_completeness.sh`, `oracle/completeness_L45_adna.out`, `oracle/completeness_L150_adna.out` | 3.11 |
| `sims/make_synth.py`, `sims/synth/` | synthetic reference + 3,000 reads; `sims/run_optsets.sh` -> `sims/optsets.out` (12 option sets byte-identical) |
| `sims/seedtest/make_seedtest.py`, `seedpos.out` | seed off-by-one (3.6) |
| `sims/endskip/make_endskip.py`, `endskip.out` | end-skip margins (3.5) |
| `gapplace/make_reads.py`, `gapplace.out` | indel left-alignment (4.5) |
| `sampe/make_pairs.py`, `pairs.sam`, `sampe.log` | 5.9 |
| `src/aln_probe.cpp` (`aln_probe`, `aln_probe2`) | C++ re-implementation with statistics (`-S`) |
| `perf/make_perf_reads.py`, `perf/run_perf.sh`, `perf/perf_times.tsv`, `perf/perf_pivot.md` | bwa timings on hg38 |
| `perf/run_probe_hg38.sh`, `perf/probe_vs_bwa.tsv`, `perf/run_probe2_hg38.sh`, `perf/probe2_vs_bwa.tsv`, `perf/summarize_probe.py`, `perf/probe_summary*.md` | hg38 byte-identity and search-tree statistics |
| `src/ry_pack.cpp`, `src/check_bwt.py`, `ry_bwt/run_chr21.sh`, `ry_bwt/run_hg38_ry.sh`, `ry_bwt/run_hg38_ry_finish.sh`, logs | BWT construction on RY text (1.7) |
| `tables/maxdiff_table.py`, `.out` | 2.2 |

```bash
cd work/bwa_spec
bash sims/run_optsets.sh                                         # oracle vs bwa, 12 option sets
g++ -O2 -march=native -std=c++17 -o src/aln_probe src/aln_probe.cpp
bash perf/run_probe_hg38.sh                                      # 98 hg38 runs vs bwa .sai (needs perf/out from run_perf.sh)
bash oracle/run_completeness.sh                                  # MAXLEN=150 NREADS=300 for the long-read variant
```

---

## 10. Unverified or open items

* sampe is specified from code reading plus one sanity experiment (5.9). There is no oracle for
  sampe. The `ref_shift` quirk (5.4) is from reading only.
* The `rb2` (rope) builder on a binary text was not tested.
* Section 3.12 (RY port) and the RY parts of 1.8 and 6.3 are derived reasoning. They have not been
  implemented or measured here.
* The `max_entries` abort was never reached in the hg38 classes (30-70 bp). Long reads (more than
  100 bp) with large `D` and no seed were not measured on hg38.
* The `gap_shadow` locus-loss scenario (overlapping occurrence sets) is a theoretical possibility. It
  was not observed in any experiment.
* The end-skip margins (3.5) were tested for a single gap operation. The `+1 per further gap
  operation` part and the `-L` variant come from the code only, although the oracle reproduces them
  byte-identically (`loggap` and `endskip` option sets).

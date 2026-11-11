# bwa 0.7.17 sources (`deps/bwa/`)

`brewery index` uses these bwa files to write `.pac/.ann/.amb` files identical to `bwa index` and to build
the BWT of the RY text; `brewery aln` uses `ksw.c` for bwa sampe's Smith-Waterman mate rescue.

- Upstream: <https://github.com/lh3/bwa>, tag `v0.7.17`, commit `9f26bfcc7780753129b60717ecab0ebba6f04b7c`
  ("Released bwa-0.7.17 (r1188)", 2017-10-23).
- **Every file is unmodified.** Each one is byte-identical to the upstream file at that commit, so there are no
  alterations to mark, in `QSufSort.c`/`QSufSort.h` or anywhere else. Check with
  `for f in deps/bwa/*.[ch] deps/bwa/COPYING; do cmp "$f" "<bwa checkout>/$(basename "$f")"; done`.
- Only `README.md`, this file, is new.

## Files and licences

| file | used for | licence (file header) |
|---|---|---|
| `bntseq.c`, `bntseq.h` | `bns_fasta2bntseq`: FASTA to `.pac/.ann/.amb`, N runs replaced by `lrand48()&3` after `srand48(11)` | MIT, Genome Research Ltd 2008 |
| `is.c` | `is_bwt`: SA-IS (sais-lite) BWT for texts below 2^31 symbols | MIT-style, Yuta Mori 2008 |
| `bwt_gen.c` | `bwt_bwtgen2`: the BWT-SW incremental construction for large texts | GPL v2 or later, Wong Chi Kwong 2004 |
| `QSufSort.c`, `QSufSort.h` | suffix sorting inside `bwt_gen.c` | N. Jesper Larsson 1999 (free use; keep the notice, state the source, mark alterations), modified by Wong Chi Kwong 2004 |
| `bwt.c`, `bwt.h` | `bwt_t`, `bwt_restore_bwt` (reads `bwt_gen`'s output), `bwt_destroy` | MIT, Genome Research Ltd 2008 |
| `utils.c`, `utils.h` | `xopen`, `err_*` file helpers used by the above | MIT, Genome Research Ltd 2008 |
| `malloc_wrap.c`, `malloc_wrap.h` | allocation wrappers (`USE_MALLOC_WRAPPERS`, as upstream builds) | no header (GPLv3, bwa's package licence) |
| `ksw.c`, `ksw.h` | `ksw_align`: the SSE2 local Smith-Waterman (best and second-best score, start and end) of `bwa_sw_core`, sampe's mate rescue (`src/align/pairing.cpp`) | MIT, Attractive Chaos 2011 |
| `kseq.h`, `khash.h`, `ksort.h`, `kvec.h` | klib headers included by the files above | MIT, Attractive Chaos 2008-2011 |
| `COPYING` | bwa's package licence | GPLv3 |

All of these licences are compatible with BreWeRY's GPLv3 (`docs/research/bwa_aln_spec.md` §7). The headers
and notices are kept as they are.

## Build

The top-level `CMakeLists.txt` builds the eight `.c` files as the static library `bwa` with
`-DUSE_MALLOC_WRAPPERS` (as bwa's Makefile does), `-UNDEBUG` (bwa's `assert`s stay active in Release builds)
and `-w` (warnings in upstream code are not BreWeRY's). `brewery_core` links it.

## How BreWeRY uses it

`src/index/ry_build.cpp` calls `bns_fasta2bntseq(fp, prefix, 1)` (the forward-only call of `bwa index`), then
builds the BWT of `T = RY(F) . RYrc(RY(F))` with `is_bwt` (text in memory, one byte per symbol) or with
`bwt_bwtgen2` (text written as a `.pac` with symbols 0/1) followed by `bwt_restore_bwt`. Both builders take a
{0,1} text unchanged (spec §1.7). BreWeRY then re-encodes the BWT into its own 1-bit `.rybwt` layout and
samples the SA itself. It does not use `bwt_bwtupdate_core` or `bwt_cal_sa`, which are in `bwtindex.c`/`bwt.c`
and need bwa's 4-bit Occ layout.

Upstream files that `bwa index` uses but BreWeRY does not need are left out: `bwtindex.c`, `bwa.c/.h`,
`rope.c/.h` and `rle.c/.h`.

`src/align/pairing.cpp` calls `ksw_align` exactly as `bwa_sw_core` (`bwape.c:409-494`) does; the global
re-alignment of the local hit uses BreWeRY's port of `ksw_global2` (`src/align/refine.hpp`).

## Behaviour to know about

- bwa's helpers call `exit()` on fatal errors: a failed allocation (malloc wrappers), a failed write, or an
  unreadable file inside `bwt_gen`. BreWeRY checks what it can beforehand (input readable, prefix writable,
  text length within the builder's limits), so only out-of-memory and disk-full conditions end the process
  this way.
- `bwt_gen` prints its own progress lines on stderr, and it does not work on very short texts. BreWeRY requires
  at least 1024 RY symbols (512 bp) for `-a bwtsw`. The automatic choice (`-a auto`) uses `is` up to 50 M
  symbols, the same threshold as `bwa index`.
- `bns_fasta2bntseq` reseeds the process-wide `drand48` generator with 11.

## Upgrading

Copy the same file list from a new bwa release, rerun the index tests (`build/tests/brewery_tests index.`), and
update the commit and table above. If a file ever has to be changed, mark the change in the file and list it
here, as the QSufSort licence requires.

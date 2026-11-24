# BreWeRY developer guide

This guide covers the source layout, how to build and test, and the contracts between modules. The
algorithm itself (RY index, search, verification, damage scoring) is described in
[DESIGN.md](DESIGN.md). Research notes are in `docs/research/`.

## 1. Layout

```
CMakeLists.txt          build: vendored htslib (ExternalProject), bwa library, brewery_core library, brewery binary, tests
deps/htslib/            htslib 1.24 release tarball, unmodified (provenance and checksum: deps/README.md)
deps/bwa/               8 C files + 4 klib headers of bwa 0.7.17, unmodified (deps/bwa/README.md): bntseq, is, bwt_gen, ksw
src/
  main.cpp              subcommand dispatch (aln, index, version, help); top-level error reporting
  version.hpp.in        -> build/generated/brewery_version.hpp (BREWERY_VERSION)
  cli/                  command-line front ends
    commands.hpp        aln_main(), index_main()
    aln_cli.{hpp,cpp}   getopt_long parsing of `brewery aln` into AlnCommandLine; usage text
    aln_cmd.cpp         the aln driver: ReadSource -> Aligner::align_batch -> AlignmentWriter
  io/                   everything that touches files
    hts_ptr.hpp         RAII unique_ptr aliases for bam1_t, sam_hdr_t, htsFile, BGZF, hFILE
    input_file.{hpp,cpp}    open a path/'-'/fd/FIFO and detect the format without consuming input
    fastx_reader.{hpp,cpp}  streaming FASTQ/FASTA (plain, gzip, BGZF) via kseq.h on a BGZF handle
    read.hpp            Read, ReadKind, ReadUnit: what the engine consumes
    read_classify.{hpp,cpp} pure helpers: /1 /2 suffixes, merged/trimmed detection, BAM pairing rule
    reads.{hpp,cpp}     ReadSource: grouping records into ReadUnits
    output.{hpp,cpp}    output header, RecordBuilder (Read + AlnResult -> bam1_t), AlignmentWriter
  index/                `brewery index` and the index the aligner loads (section 4.7)
    index_cmd.cpp       `brewery index` command line
    ry_build.cpp        build_index(): FASTA -> .pac/.ann/.amb (bwa's bntseq) -> RY BWT (bwa's is / bwt_gen)
                        -> 1-bit rank blocks (.rybwt) -> row-sampled SA by an LF walk (.rysa) + hi-plane
                        (.ryhi) in the same walk; add_hi_plane() for an existing index
    index_io.{hpp,cpp}  checked binary file I/O for the index readers and writers
    ry_format.hpp       on-disk layout of .rybwt/.rysa/.ryhi, rank helpers (popcount, LF, 64-row words)
    reference.{hpp,cpp} Reference: the 2-bit .pac, contigs, N holes, SA value -> forward position/strand
    ry_index.{hpp,cpp}  RyIndex: occ/occ2/LF/sa over the 1-bit RY BWT; the optional hi-plane
  align/                alignment engine (section 4.8)
    types.hpp           RefSeq, AlnResult, PairInfo, UnitResult: what the engine produces
    options.hpp         AlnOptions: bwa aln parameters + BreWeRY parameters
    aligner.hpp         Aligner interface + make_aligner()
    engine.{hpp,cpp}    Engine: single-end alignment of every read, then bwa sampe's pairing for paired units
    pairing.{hpp,cpp}   sampe's pieces: infer_isize, pairing + pair MAPQ, the Smith-Waterman mate rescue (bwa's ksw)
    ry_search.hpp       RySearcher: bwa's bwt_match_gap on the RY index (+ ry_search_impl.hpp, template)
    row_set.{hpp,cpp}   row mode's row sets: PEXT split kernels (row_set_kernel.inc, BMI2 + portable), arena
    scoring.{hpp,cpp}   score units, bwa_cal_maxdiff, the damage budget d_max(m), accept(), approx_mapq
    damage_auto.{hpp,cpp} --damage auto (the default) / auto-const: the iterated estimate of the positional damage model
                        (per-distance site counts from CIGAR + MD, ML fit) or of a constant rate (DESIGN §5.7)
    verify.{hpp,cpp}    Verifier: DNA verification of an RY hit, accept-aware
    banded.{hpp,cpp}    base classes, counts, MD/NM, the banded gapped DP (incl. exact rule (b))
    refine.{hpp,cpp}    bwa_refine_gapped's ksw_global and fix-ups (--bwa-compat CIGARs)
  util/
    error.{hpp,cpp}     brewery::Error / UsageError, fail(), strprintf()
    log.{hpp,cpp}       leveled, thread-safe logging to stderr (also sets htslib's log level)
    dna.{hpp,cpp}       nt4 / RY codes, IUPAC normalization, complement, reverse complement
    timer.hpp           wall clock, process CPU time, peak RSS
tests/
  framework/            minimal unit-test framework (test.hpp, test_main.cpp)
  unit/test_*.cpp       unit tests, one CTest entry per file; *_util.hpp, naive_ry_fm.hpp, search_oracle.hpp helpers
  scripts/              command-line tests (bash) + compare_sam.py (SAM checks, stdlib only)
  bench/                search_microbench.cpp (not built by CMake; see its header)
  data/                 small real and synthetic inputs (provenance: tests/data/README.md)
tools/
  oracle/               the exact reference aligner for small genomes (docs/ORACLE.md; `make -C tools/oracle`)
  validate/             the validation of docs/STATUS.md: run_engine_validation.sh (merged reads, against the
                        oracle and bwa samse) and run_pair_validation.sh (pairs, against bwa sampe), both
                        built on pair_compare.py; status_tables.py prints the tables; run_hirows_validation.sh:
                        the oracle validation with --hi-rows (docs/HIPLANE.md §4); run_positional_validation.sh:
                        the positional damage model against the oracle (DESIGN §5.6). The damage-aware runs of
                        all four use fixed models (DAMAGE_MODEL, MODELS; default the fixed default model
                        --damage 0.3 --damage-decay 0.1 --damage-floor 0.1), never the estimated default, given
                        to BreWeRY and the oracle alike; make_e2e_fixture.py and make_pe_fixture.py write the
                        cli.align fixtures
```

Every `src/**/*.cpp` except `main.cpp` is compiled into the static library `brewery_core`. The list comes
from `file(GLOB_RECURSE ... CONFIGURE_DEPENDS)`, so a new source file in `src/index/` or `src/align/` is
picked up without editing CMake. Include paths are relative to `src/` (`#include "io/reads.hpp"`). htslib
headers are included as `<htslib/sam.h>`.

## 2. Build

```sh
cmake -S . -B build && cmake --build build -j8    # Release: -O3 -DNDEBUG
(cd build && ctest)                               # CMake 3.16 has no `ctest --test-dir`
```

| setting | effect |
|---|---|
| `-DCMAKE_BUILD_TYPE=Release` (default) | `-O3 -DNDEBUG` |
| `-DCMAKE_BUILD_TYPE=ASan` | `-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined` (LeakSanitizer included) |
| `-DCMAKE_BUILD_TYPE=UBSan` | `-O1 -g -fsanitize=undefined -fno-sanitize-recover=undefined` |
| `Debug`, `RelWithDebInfo` | CMake defaults |
| `-DBREWERY_NATIVE=ON` | `-march=native` for BreWeRY code (not for htslib or bwa) |
| `-DBREWERY_POPCNT=OFF` | drop the default `-mpopcnt` (x86-64). Rank queries are popcounts; without the instruction they use a bit-twiddling count, about 20-30% slower overall |
| `-DBREWERY_WERROR=ON` | `-Werror` |
| `-DBREWERY_BUILD_TESTS=OFF` | skip the tests |

Use a separate build directory for each configuration, for example `build-asan/`. `.gitignore` covers
`/build*/`.

```sh
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=ASan && cmake --build build-asan -j8 && (cd build-asan && ctest)
```

BreWeRY code is compiled with `-Wall -Wextra -Wpedantic -Wshadow -Wformat=2 ...`. It builds without
warnings under gcc 9.4 and clang 10, including with `BREWERY_WERROR=ON`.

**htslib.** `ExternalProject_Add(htslib_build)` runs `deps/htslib/configure` in `build/deps/htslib/` with
`--disable-libcurl --disable-gcs --disable-s3 --disable-plugins --without-libdeflate`, then runs
`make lib-static`. The imported target `hts` links `libhts.a`, zlib, bz2, lzma, pthreads and libm. htslib
is always built with `-O2 -g -fPIC` and is not instrumented by the sanitizer build types. LeakSanitizer
still sees leaks of htslib objects, because it intercepts `malloc`. A clean build takes about 30 s on 8
cores, most of it in htslib.

## 3. Tests

```sh
(cd build && ctest --output-on-failure)          # everything: 28 unit + 5 command-line + 2 bench entries (~45 s with -j4, ASan ~170 s)
build/tests/brewery_tests                        # all unit tests
build/tests/brewery_tests io.reads.              # tests whose name starts with a prefix
build/tests/brewery_tests --file test_reads.cpp  # tests defined in one file (this is what CTest runs)
build/tests/brewery_tests --list
```

**Unit tests** use `tests/framework/test.hpp`:

```cpp
#include "test.hpp"        // or "helpers.hpp" for htslib record helpers
TEST_CASE("io.reads.something") {
    REQUIRE(ptr != nullptr);     // aborts the test case
    CHECK_EQ(a, b);              // records a failure and continues; prints both values
    CHECK_THROWS_AS(f(), brewery::Error);
}
```

Name test cases `<module>.<file>.<what>`. Each `tests/unit/test_<x>.cpp` becomes the CTest entry
`unit.<x>` automatically. The helpers are:

- `TempDir`, `write_file`, `read_file`, `write_gzip` and `data_dir()` in `test.hpp`;
- `parse_record` (SAM line to `bam1_t`), `record_fields`, `aux_text`, `aux_tags`, `seq_of` and `make_read`
  in `unit/helpers.hpp`.

**Command-line tests** (`tests/scripts/test_*.sh`) run the real binary. CTest passes them
`<brewery> <tests/data> <python3> <compare_sam.py>`:

- `cli.e2e` runs the raw MPI BAM (count, order, XI/YI/XJ/YJ passthrough, header) and the leeHom BAM
  (merged + pairs, FF, QC-fail, @PG chaining). It also checks that SAM input gives the same records as
  BAM input, round-trips BAM/uncompressed-BAM output, checks that paired FASTQ.gz gives the same records
  as the BAM, and tests `--batch-size`, `-r`, `version`, `index` and `-h`.
- `cli.streams` reads BAM/SAM/SAM.gz/CRAM/FASTQ(.gz)/interleaved FASTQ from stdin, pipes, `/dev/fd/N`
  (on files and on pipes), process substitution and a named FIFO. Every run must produce exactly the
  records of the regular-file run. It also covers empty input and output to a pipe and to `/dev/stdout`.
- `cli.cli_errors` checks usage errors and unreadable, truncated or inconsistent inputs. Each must exit
  with status 1 and print a clear message. The test also checks that lone mates only produce a warning.
- `cli.align` is the end-to-end alignment test: `brewery index` on `tests/data/rCRS.fa`, then `brewery aln`
  with bwa's aDNA options on the 160 reads of `rcrs_reads.fq.gz`. Default mode must equal the stored oracle
  answer (`tools/oracle/compare.py --strict`: placement, score, X0, X1, MAPQ), and so must `--bwa-compat`,
  which must also reproduce bwa 0.7.17's stored records field by field (`compare_sam.py bwa-fields`: POS,
  strand, MAPQ, CIGAR, XT NM XN X0 X1 XM XO XG MD XA). Default mode must map every read bwa maps plus 40
  damage rescues, and `-t 3 --batch-size 7` and unaligned SAM input must give the same records. On the
  122 pairs of `rcrs_pairs_r{1,2}.fq.gz` (proper, mate-rescued, discordant and singleton pairs),
  `--bwa-compat` must reproduce bwa aln + sampe record by record (`compare_sam.py bwa-pairs`: FLAG, POS,
  MAPQ, CIGAR, RNEXT/PNEXT/TLEN, XT SM AM X0 X1 NM MD XA), default mode must map every mate bwa maps,
  and `-t 3` and interleaved input must give the same records.

The engine's unit tests (`unit.engine`, `unit.search_*`, `unit.verify_*`) compare against independent
references: bwa itself (`unit.search_bwa`, skipped without `bwa` on PATH), brute-force enumerations of the
admissible alignments (`search_oracle.hpp`, `test_verify_banded.cpp`) and verbatim copies of bwa
functions (`bwa_cal_maxdiff`, `ksw_global2`). `BREWERY_TEST_SCALE=<n>` multiplies the random-case counts
of the search tests for longer runs.

The scripts treat any exit status other than the expected one as a failure. In the ASan build, a leak
report (exit status 23) therefore fails the test, error paths included. `compare_sam.py` is run with
`python3 -I`. Its `passthrough` check states exactly what an unmapped read must look like for each input
record.

## 4. Module contracts

### 4.1 Errors and logging (`util/`)

- **User-caused problems throw `brewery::Error`.** This covers bad files, malformed records, I/O failures
  and impossible option combinations. The message must be printable as is; build it with
  `fail("fmt", ...)`. Command-line problems throw `UsageError`.
- `main()` catches these, prints `brewery <cmd>: error: <message>` and exits 1. A `std::bad_alloc` also
  exits 1. Any other `std::exception` is an internal error and exits 2.
- Programming errors (an engine result that violates the contract below) throw `std::logic_error` or use
  `assert`.
- Logging goes through `log_error/log_warning/log_info/log_debug` (printf-style, thread-safe, prefixed
  `[brewery]`). `-v` sets the level, which also sets htslib's level.
- Never write to stdout except through `AlignmentWriter`, which may be writing SAM there.

### 4.2 Reads (`io/read.hpp`)

```cpp
enum class ReadKind { Single, Merged, Mate1, Mate2 };
struct Read {
    std::string name;            // /1 /2 removed (FASTQ always; BAM when 0x1 is set)
    std::string seq;             // ORIGINAL sequencing orientation, upper-case IUPAC, other symbols -> 'N'
    std::vector<uint8_t> qual;   // raw Phred (no +33), same orientation; EMPTY if the input has none
    ReadKind kind;
    bool trimmed;                // unpaired read with both ends known (FF bit 0 / T_ prefix), not merged
    uint8_t lone_mate;           // 1/2: flagged as a mate but partner missing; aligned single-end
    std::string barcode;         // -B: 5' barcode removed from FASTQ reads (BC:Z)
    BamPtr record;               // original record (SAM/BAM/CRAM input) for aux passthrough; null for FASTQ
};
struct ReadUnit { uint64_t id; bool paired; bool mate2_first; Read r1, r2; };
```

What the engine can rely on:

- `seq` is in **sequencing orientation**: its first base is the 5' end of the sequenced strand, which is
  where C→T damage is concentrated.
  - A BAM record stored reverse-complemented (0x10) has already been restored.
  - For a Merged read, both ends are molecule ends. The 5' end shows C→T, and the 3' end shows G→A
    (double-stranded library) or C→T (single-stranded library).
  - For a Single read, only the 5' end is a molecule end, unless `trimmed` is set.
  - Mates each start at a molecule 5' end.
- `dna::nt4(c)` gives the 2-bit code (A0 C1 G2 T3, 4 for N and IUPAC codes). The RY code is `nt4(c) & 1`.
- `qual` may be empty (FASTA, or BAM QUAL `*`). The engine must handle that; bwa then assumes a uniform
  quality.
- In a paired unit, `r1` is always mate 1 (`Mate1`) and `r2` is always mate 2, whatever the input order.
  `mate2_first` tells the writer to restore the input order.
- `id` is the 0-based index of the unit in the input. Output follows input order.

### 4.3 ReadSource (`io/reads.hpp`)

```cpp
ReadSource src(path, opt);                    // or ReadSource(path_r1, path_r2, opt) for two-file FASTQ
while (src.next_batch(batch, max_units, max_bases) > 0) { ... }
src.header_text();  src.header();  src.format();  src.stats();
```

- **Inputs.** `path` is a file, `-` (stdin), `/dev/fd/N` or a FIFO. The input is read exactly once, in
  one pass, and never seeked or re-opened.
- **Format detection.** Detection uses htslib (`hts_detect_format2` on a peeked buffer) and recognizes
  BAM, uncompressed BAM, SAM, SAM.gz, CRAM, FASTQ, FASTA and empty input. FASTQ/FASTA may be plain, gzip
  (including concatenated members) or BGZF. bzip2/xz/zstd input is rejected with a hint to decompress
  into a pipe.
- **SAM/BAM/CRAM grouping:**
  - Secondary (0x100) and supplementary (0x800) records are skipped and counted.
  - A record without 0x1 is a single read.
  - A 0x1 record pairs with the immediately following kept record if that record also has 0x1, the same
    QNAME (ignoring /1 /2) and the complementary 0x40/0x80 bit. Either order is accepted.
  - Otherwise the 0x1 record is a **lone mate**. It is aligned single-end, counted in `stats().lone_mates`
    and warned about (only the first 5 warnings are printed). It is never an error.
  - QC-fail and duplicate records are read like any other record.
  - The header may be completely empty (`n_ref = 0`).
- **FASTQ:**
  - One file: every record is single, and a /1 /2 suffix alone does not pair reads (bwa aln semantics).
  - Two files: record i pairs with record i. The names must match and the files must have the same
    length, otherwise `Error`.
  - Interleaved (`-p`): consecutive records with the same name pair up (bwa mem -p smart pairing).
    Anything else is single, or a lone mate if its name had /1 or /2.
  - `-I` (Phred+64), `-B` (barcode) and `-Y` (Casava filter) are applied here.
  - Qualities outside `!`..`~` are an error.
  - FASTQ is parsed with `kseq.h` on a BGZF handle, not with htslib's FASTQ-through-`sam_read1`. htslib
    1.24 can read FASTQ that way, but it drops free-text comments (fastp's `merged_*`, the Casava filter
    field) and turns every /1 /2 name into a paired record.
- **Merged/trimmed classification** (unpaired reads only):
  - **Merged:** FF bit 1 (leeHom, biohazard), an `M_`/`MT_` name prefix (AdapterRemoval) or fastp's
    `merged_<n>_<n>` comment.
  - **Trimmed:** FF bit 0 or a `T_` prefix.
  - Otherwise Single. Names are not changed.
  - AdapterRemoval v3 BAM output cannot be told apart from SE reads; those come out as Single.
- **Batching.** `next_batch` clears the batch and fills up to `max_units` units, stopping early once
  `max_bases` bases are collected (0 = no base limit).
- **Thread safety.** A ReadSource is not thread-safe. The driver owns it, and batches are handed to the
  engine.

### 4.4 Engine interface (`align/aligner.hpp`, `align/types.hpp`, `align/options.hpp`)

```cpp
class Aligner {
    virtual const std::vector<RefSeq>& references() const = 0;   // @SQ order = tid
    virtual void align_batch(const std::vector<ReadUnit>& units, std::vector<UnitResult>& results) = 0;
};
std::unique_ptr<Aligner> make_aligner(const std::string& prefix, const AlnOptions& opt);
```

**`align_batch` must:**

- set `results.size() == units.size()`, with `results[i]` belonging to `units[i]`;
- return only when the whole batch is done. It may use `opt.n_threads` threads internally.

The driver calls it once per batch from a single thread.

**`AlnResult`** (one per read; default-constructed means unmapped). All values are in SAM conventions:

| field | meaning |
|---|---|
| `mapped, tid, pos, reverse, mapq` | `tid` indexes `references()`. `pos` is the **0-based leftmost** forward-strand coordinate. `reverse` means the read aligned to the reverse strand. The engine **does not** reverse-complement SEQ/QUAL; the writer does. |
| `cigar` | BAM-encoded (`bam_cigar_gen(len, BAM_CMATCH)`, ...) in reference order. Its query length must equal the read length. Empty for a mapped read means `<len>M`. |
| `nm, md` | NM edit distance (damage substitutions included). MD without the `MD:Z:` prefix, omitted if empty. |
| `xt` | `U` unique, `R` repeat, `N` too many ambiguous reference bases, `M` mate-rescued |
| `x0, x1, write_x1` | X0 = number of best hits; X1 = suboptimal hits (bwa omits X1 when X0 > -R; set `write_x1=false`). X0/X1 are not written for `XT:M`. |
| `xm, xo, xg` | XM mismatches (damage-compatible ones included), XO gap opens, XG gap opens + extensions |
| `n_damage` | **YD:i**: substitutions explained by damage (ref C → read T, ref G → read A). The set {C→T, G→A} is closed under reverse complement, so read and reference orientation count the same. |
| `xn, sm, am, xa, clip_len` | optional bwa extras: XN if > 0, SM/AM if ≥ 0, XA if non-empty (`chr,+pos,CIGAR,NM;...`), XC if `0 ≤ clip_len < read length` (bwa `-q` trimming) |

- **Validation.** The writer checks `tid` and `pos` ranges and the CIGAR query length. A violation
  throws `std::logic_error` (an engine bug, exit status 2).
- **Pairs.** `PairInfo{proper}` sets 0x2 when both mates are mapped. `UnitResult{r1, r2, pair}`: `r2`
  and `pair` are ignored for unpaired units. The writer fills RNEXT/PNEXT/TLEN (5' to 5', as bwa) and
  places an unmapped mate at its mate's position and strand (bwa sampe); `sm`/`am` give SM/AM.
- **`AlnOptions`** holds the bwa 0.7.17 `gap_opt_t` fields with the same option letters and defaults
  (`-n 0.04`). Exactly one of `fnr` and `max_diff` is active: `-n 0.01` sets `fnr`, `-n 4` sets
  `max_diff`. `-e N` (N > 0) clears `gape_mode`. `-N` sets `max_top2 = INT_MAX`.
- **samse/sampe parameters** are `max_xa_hits`, `max_insert` and `max_pair_occ`.
- **BreWeRY parameters:**
  - `damage`, `damage_decay`, `damage_floor`: the fixed damage model (default 0.3 / 0.1 / 0.1, provisional;
    DESIGN §5.6). `brewery aln` estimates them by default (`--damage auto`, DESIGN §5.7) and uses these
    values only for a fixed model or as the provisional model of the estimate.
  - `bwa_compat` scores damage like any mismatch.
  - `max_verify` (`--max-verify`, default 0 = no cap) caps the candidate positions verified per read
    (section 4.8).
  - `early_stop` (default on; `--full-counts` clears it): the lossless early stop of section 4.8.
  - `text_mode` (`--text-mode auto|on|off`, section 4.8).
  - `max_entries` (`-m`) defaults to 8,000,000 instead of bwa's 2,000,000: the RY search queues several
    times more entries than bwa's DNA search for the same reads.
- **FASTQ preprocessing** (`-I`, `-B`, `-Y`) lives in `ReadSourceOptions`, because the reader applies
  it.

`make_aligner()` (`align/engine.cpp`) returns the `Engine` of section 4.8.

### 4.5 Output (`io/output.hpp`)

```cpp
AlignmentWriter w(writer_options, aligner->references(), source.header_text());
w.write(unit, result);   // one or two records, in input order
w.close();               // throws Error on write/flush failure; the destructor only logs
```

- **Format.** The output is SAM to stdout by default. `-f FILE` writes to a file, and a name ending in
  `.bam` selects BAM. `--sam`, `--bam` and `--ubam` force a format. BGZF compression uses
  `WriterOptions::threads` htslib threads.
- **Header**, in order:
  - `@HD VN:1.6 SO:unsorted`;
  - one `@SQ` per `RefSeq`;
  - the input's `@RG` lines, plus the `-r` line unless its ID already exists;
  - the input's `@PG` lines;
  - a new `@PG ID:brewery PN:brewery VN:<version> CL:<full command line>`, chained with `PP` to every
    end of the input's @PG chains (a clashing ID becomes `brewery.1`);
  - the input's `@CO` lines.

  The input's `@HD`, `@SQ` and other line types are dropped.
- **Records** (`RecordBuilder`, also usable on its own for tests):
  - **FLAG** keeps the input's 0x200/0x400 bits. Pairing bits come from the unit, and 0x4/0x8/0x10/0x20/0x2
    come from the results.
  - **Lone mates** keep 0x1 and 0x40/0x80 and get 0x8.
  - **Unmapped reads** follow samtools/bwa: tid/pos are -1, except that an unmapped mate of a mapped read
    takes the mate's tid/pos and RNEXT/PNEXT. A mapped read whose mate is unmapped points RNEXT/PNEXT at
    itself.
  - **TLEN** follows bwa sampe: mate 5' end minus own 5' end, when both are mapped on the same reference.
  - **SEQ/QUAL** are reverse-complemented when `reverse` is set; otherwise they are written in
    sequencing orientation.
  - **Aux tags.** The writer copies every input tag except `AM CM MD NM SM X0 X1 XA XC XG XM XN XO XT YQ
    YD`, as raw bytes and in input order. It then adds RG (from `-r`, if the record has none), BC
    (barcode) and XC. Mapped reads also get `XT NM [XN] [SM] [AM] X0 [X1] XM XO XG [MD] [XA] YD`.
- **Not thread-safe.** Call the writer from one thread, in input order.

### 4.6 Command line (`cli/`)

- `parse_aln_command_line(argc, argv)` (argv[0] = "aln") returns an `AlnCommandLine`. That holds
  `AlnOptions`, `ReadSourceOptions`, `WriterOptions`, positional arguments, `batch_size`, `io_threads`,
  `verbosity` and `help`. It throws `UsageError`. It is re-entrant because it resets `optind`, so tests
  can call it repeatedly.
- **Option letters.** Short letters follow bwa aln (`-n -o -e -i -d -l -k -m -t -M -O -E -R -N -q -I -B
  -L -Y -b`).
  - `-o` is gap opens, so output uses `-f/--out` with `--sam/--bam/--ubam`.
  - `-0/-1/-2` are rejected: one pass handles single, merged and paired reads.
  - `-p` means interleaved FASTQ.
  - `-r` sets the read group.
  - The remaining options have long names only: `--damage` (default `auto`: the estimate of
    `damage_auto.hpp`, unless `--damage FLOAT`, `--damage-decay`, `--damage-floor` or `--bwa-compat` is
    given; `DamageAutoOptions::by_default`, set in `parse_aln_command_line`), the positional damage model
    `--damage-decay/--damage-floor/--ss-library` (`DamageModel`/`DamageProfile`, scoring.hpp; DESIGN
    §5.6; the read type comes from `ReadKind` and `Read::lone_mate` in `Engine::Impl::align_read`),
    `--bwa-compat`, the rule-(b) calibration
    options `--dmg-fnr/--dmg-min-len/--dmg-min-info/--dmg-alpha/--dmg-mapq` (`DamageRule`, scoring.hpp;
    docs/CALIBRATION.md), `--xa-hits`, `--max-insert`,
    `--max-pair-occ`, `--io-threads` (auto: `min(-t, 4)` when `-t > 1`), `--cram-ref`, `--batch-size`
    (default 2^18 units) and `-v/--verbosity`.
- **Modes** (`Preset`, options.hpp): `--adna`, `--fast`, `--sensitive` (one per command line) are applied
  after parsing to every option not given on the command line (`apply_preset`, aln_cli.cpp: the values are
  the `kAdna*`, `kFast*`, `kSensitive*` constants there); `preset_options()` gives a mode's settings (for
  `--help`). `-t 0` means every core.
- **Driver order.** `aln_cmd.cpp` opens the input before loading the index, so a bad input path fails
  fast. It then loads the index, opens the writer, and loops over batches through align and write.
  Finally it logs a summary: read counts by kind, lone mates, skipped records, time, CPU and peak RSS.

### 4.7 Index (`index/`)

```
brewery index [-a auto|is|bwtsw] [-s INT] [-b INT[K|M|G]] [-p PREFIX] [--no-hi-plane] [-v 0-4] <ref.fa[.gz]|->
brewery index [-v 0-4] --add-hi-plane <prefix>
```

- **Files.** `<prefix>.pac/.ann/.amb` are written by bwa's own `bns_fasta2bntseq` and are byte-identical to
  `bwa index`'s (N runs become seeded random bases, holes are listed in `.amb`). `<prefix>.rybwt` holds the
  BWT of the RY text `T = RY(F)·RY(rc(F))` in 64-byte blocks (a running count of Y, then 448 BWT bits);
  `<prefix>.rysa` the SA sampled by row (`-s`, a power of 2; default `auto_sa_interval`: the densest
  interval up to 32 whose samples fit in 64 MiB, so 1 for mtDNA, 16 for chr21, 32 for hg38). Both start with a 64-byte header
  (magic, version, sizes); little-endian only, and the loader rejects other versions. Layout:
  `index/ry_format.hpp`. `<prefix>.ryhi` (optional, written by default, `--no-hi-plane` skips it) is the
  hi-plane: one bit per BWT row, the high bit of the DNA code of the BWT character, tied to its `.rybwt` by
  a hash; `--add-hi-plane` writes it for an existing index with one LF walk. Format, checks and costs:
  [HIPLANE.md](HIPLANE.md) §1.
- **Build.** The prefix defaults to the FASTA path (`-p` is required for `-`). `-a auto` uses bwa's `is`
  up to 2·l_pac = 50 M symbols and `bwt_gen` above. Everything is written under a temporary prefix and
  renamed on success, so a failed build leaves no files. rCRS: 0.03 s; chr21: 49 s and 98 MB.
- **`Reference`** (`index/reference.hpp`): the 2-bit forward text (`at`, `fetch`, `pac()`), contigs
  (`seqs`, `offset`, `tid_of`), exact N-hole counts (`count_ambiguous`), and `sa_to_fwd` (bwa_sa2pos:
  an SA value + reference length -> leftmost forward position and strand; false across the F|rc(F)
  junction).
- **`RyIndex`** (`index/ry_index.hpp`): bwa's row and interval conventions (rows 0..n, inclusive
  intervals, `occ(-1) = 0`), `occ`, `occ2` (both symbols at two rows), `bwt_at`, `L2`, and `sa(row)`.
  Rows are sampled, so `sa` walks LF to a sampled row: about `-s` steps on average (geometrically
  distributed), the dominant cost of every locate; `sa_batch(rows, n, out)` locates several rows with
  `kLocateLanes` (16) interleaved, prefetching LF walks. `RyIndex(prefix, load_hi_plane)` also loads the
  hi-plane if present (`has_hi_plane`, `hi_at`, and `bwt_bits`/`hi_bits`/`row_bits`: 64 consecutive rows
  from any start row, the words row mode feeds to PEXT).

### 4.8 Alignment engine (`align/`)

**Per read** (`Engine::align_read`, one `Worker` per thread):

1. `-q` trimming as `bwa_trim_read` (`bwa_trimmed_length`, never below 35 bp; XC when trimmed). The
   trimmed bases are 2-bit encoded (4 = N) and `D = max_diff_for_length(trimmed length)`, bwa's
   `bwa_cal_maxdiff` bit for bit.
2. `RySearcher::search(S = revcomp(read), D)` (`ry_search.hpp`): bwa's `bwt_match_gap` on the RY index.
   A read with more Ns than D is not searched. Each hit (an SA interval with path counters) goes to the
   callback, which locates its rows 64 at a time (`RyIndex::sa_batch`) and verifies them in row order.
   Before each hit and after each locate batch, `outcome_settled()` applies the lossless early stop: when
   the hit's RY score is at least s* and the read's MAPQ is settled at 0 with no XA to print (c1 ≥ 2 and
   c1 > `--xa-hits` + 1, or c1 = 1 with `approx_mapq(1, c2) = 0` and fewer than D window differences at the
   best locus; never for pair mates with at most `--max-pair-occ` hits, `-N` or `--bwa-compat`), it sets
   `ctl.stop`; X0/X1 then count the loci verified so far (`EngineStats::early_stops`). With `--max-verify N` (N > 0) at
   most N rows are verified per read; a later hit with more rows than the remaining budget is sampled
   systematically (a random offset, then evenly spaced rows), and each verified locus then stands for
   rows/samples loci in X0/X1, which become estimates (logged). Sampling can lose the best hit of an
   RY-repetitive read, so the default verifies every row.
3. `Verifier::verify` with the accept-aware overload (`verify.hpp`): ungapped hits a word at a time (the
   read packed once per read, `PackedRead`, against `Reference::word32`; the reference `.pac` buffer has
   `kPacPad` zero bytes after it), gapped
   hits (n_gapo > 0) by a banded DP that keeps the hit's leftmost forward position (the locus), after a
   Myers bit-vector lower bound (`GappedAligner::min_differences`) has rejected the hopeless ones. Only
   alignments that `accept()` takes are returned (rule (a): all differences ≤ D; rule (b): non-damage
   differences ≤ D and damage ≤ d_max(damageable sites)), the lowest-score one per candidate, exactly for
   both rules. The engine runs the verifier without MD (`VerifyParams::with_md = false`): MD, NM and
   the N-hole count are filled by `Verifier::fill_md` for the printed alignments only.
4. Alignments are merged by locus (forward position, strand). A locus keeps the best one (score, window
   differences, all differences, gap opens, gap extensions, most damageable sites) and the Pareto set of
   (score, differences) of all of them, for the window. The callback keeps the search's `SearchControl`
   current: `best_score` = s*, `dstar` = the max differences over alignments at s*, `best_count` = loci at s*.
5. Report: the window is `S ≤ s* + s_mm` and differences ≤ min(D, d*+1) (every accepted locus with -N);
   c1 = loci at s*, c2 = the other window loci, or 0 when c1 > -R. The primary is drawn uniformly from
   the best loci (sorted by position) with a splitmix64 stream seeded from the read name, so the output
   does not depend on threads or batch size. MAPQ is `approx_mapq(c1, c2, n_mm, D)` with n_mm = the
   primary's mismatches (all in `--bwa-compat`, non-damage ones by default), as bwa compares mismatches
   without gaps. Tags XT (N when more than 10 reference N bases are covered), X0, X1 (omitted when
   c1 > -R), XM (all mismatches), XO, XG, NM, MD, YD (damage), XN, and XA when c1 + c2 ≤ samse -n + 1
   (by score then position; an alternative at the primary's position on either strand is dropped, as in
   samse).
6. CIGAR/MD/NM: with `--bwa-compat` gapped hits are re-aligned as `bwa_refine_gapped` does
   (`refine.hpp`), so the records equal bwa's; by default the scored alignment itself is printed (gaps
   left-aligned), so CIGAR, MD and NM always agree with XM/XO/XG/YD. The `-q` soft clip is added on the
   read's 3' side.

**Not aligned:** candidates that cross the F|rc(F) junction or a contig end (bwa reports these reads
unmapped or flagged 0x4). Reference N holes keep bwa's random `.pac` bases and are only counted (XN).

**Threads.** `align_batch` hands chunks of 64 units to `opt.n_threads` threads through an atomic counter.
Each thread owns a `Worker` (searcher, buffers, statistics); `Reference`, `RyIndex` and `Verifier` are
shared read-only (the verifier's DP scratch is `thread_local`). An exception in a worker stops the others
and is rethrown.

**Pairs** (`Engine::align_batch`, `pairing.hpp`), bwa sampe's three passes over a batch (`--batch-size`,
default 262,144 units = sampe's 0x40000 reads):

1. Every read single-end (steps 1-6); a mate keeps every window locus (`MateHit`) for pairing.
2. With `--bwa-compat`, `infer_insert_size` (bwa's `infer_isize`) over the batch's pairs; without an
   estimate the previous batch's model is used, else pairs are bounded by `--max-insert` and nothing is
   rescued. Otherwise the batch's merged reads and pairs join the molecule-length pool
   (`MoleculeLengthPool`, every batch so far) and the batch gets its `MoleculeLengthModel` (DESIGN §7.1;
   fewer than 80 samples: the `--max-insert` fallback). A batch with merged reads but no pairs runs this
   pass too, to add its samples.
3. Per pair, `pair_ends` (bwa's `pairing`: FR orientation, best pair score = both scores + insert
   penalty, sampe's MAPQ rules; an end moves to its hit in the best pair), XA as sampe chooses it, then
   the mate rescue (`bwa_paired_sw`: local SW in the window the insert-size model gives, damage-aware
   scores by default: a C->T/G->A costs `round(3 s_dmg / s_mm)` instead of 3). SM/AM, proper flag.
   `--bwa-compat` reproduces bwa sampe's records, including its refusal to rescue at reference
   position 0.

**Text mode** (`ry_search.hpp`, `AlnOptions::text_mode`): once a search entry's interval is a single row,
the searcher can locate it and continue on the 2-bit text, counting the transitions that count against
the budget. Its D array is DNA-aware: a segment locates the rows of its RY interval once there are at
most `SearchParams::bound_rows` (64 / SA interval) and ends when none matches in DNA. It only prunes what
cannot be accepted (tests compare it with text mode off and with brute force). `Auto` enables it with
`--bwa-compat`, where damage is invisible in RY but counts in DNA, and with any index whose SA interval
is at most 4 (mtDNA), where locates are cheap; elsewhere (chr21, interval 16) the lookups cost more than
they save in the default scoring.

**Row mode** (`--hi-rows T`, `SearchParams::hi_rows`, off by default; [HIPLANE.md](HIPLANE.md)): an entry
whose interval has at most T rows carries a row set (alive mask + bit-sliced counters of the hidden
transitions that count against the budget, from the hi-plane), extended by PEXT (`align/row_set.hpp`) and
kept in a bounded arena. Rows that can no longer be accepted die, an entry without rows is dropped, and
hits carry `RyHit::row_mask`, so the engine locates and verifies only the surviving rows. A child that
`push()` discards before queueing returns its row set to the arena (`SearchStats::row_sets_live` is 0 after
a search that runs dry). Lossless (the engine's output is identical with it on and off; tests
`unit.engine_hirows`, `unit.search_rows`), also with seeding: an entry keeps the transitions that the fold
(or text mode) moved into `n_mm` in `n_hid`, and the seed test uses `n_mm - n_hid`. Off unless GAPE mode
(with `-e` the banded DP reaches alignments no search path reaches). The `.ryhi` (version 2) records
the `.pac` hash; the engine rejects a plane of another `.pac`. The engine's representative order is total
(`better_representative`, `verify.hpp`), so no output depends on the order of verification. It gains only with `--bwa-compat` where locates are
expensive: T = 1024 cuts CPU by 41% and 16% on the chr21 sets (SA interval 16) and changes rCRS by -13% to
+5%; with the default scoring it is 7-32% slower (HIPLANE.md §5-6). `bench/run_hirows.sh` measures it.

**Statistics** (`Engine::stats`, `log_summary`): reads, mapped, mapped only through rule (b), trimmed,
too many Ns, queue-limit aborts (`-m`), sampled reads, verified positions, expanded entries; with
`--hi-rows`, entries with row sets, entries dropped with no row left and rows filtered out of hits.

## 5. Conventions

- **Language.** C++17. Use RAII for every htslib object (`io/hts_ptr.hpp`) and no naked
  `new`/`delete`/`free` for owned objects. The code must run clean under ASan/LSan/UBSan.
- **Errors.** Error messages name the file and say what was expected.
- **Comments.** Comments explain intent, conventions and non-obvious decisions, not what the next line
  does.
- **Sources.** New modules go into `src/<module>/` with headers next to their sources. Their tests go
  into `tests/unit/test_<module>.cpp`.
- **Test data.** Keep test data small (≤ 100 KB per file) and record how each file was made in
  `tests/data/README.md`.
- **Vendored code.** Do not modify vendored code in `deps/`.

# Vendored third-party code

## htslib 1.24 (`deps/htslib/`)

- Source: <https://github.com/samtools/htslib/releases/download/1.24/htslib-1.24.tar.bz2>
- SHA-256 of the tarball: `28a8de191381c7a97a35675ceac76fa1ea95e7b678d6a2e9d600a7874e4077de`. This matches the
  digest GitHub publishes for the release asset (checked 2026-10-22).
- The directory is the tarball extracted without changes. `diff -r` against a fresh extraction shows no
  differences. Do not edit files in it. The build is out of tree (`build/deps/htslib/`), so building does
  not modify the source.
- License: MIT/Expat, with some files under the modified 3-clause BSD license (`deps/htslib/LICENSE`). Both
  are compatible with BreWeRY's GPLv3.
- How it is built: the top-level `CMakeLists.txt` runs htslib's own `configure` and `make lib-static`
  through `ExternalProject`, with `--disable-libcurl --disable-gcs --disable-s3 --disable-plugins
  --without-libdeflate`. Only `libhts.a` is linked, together with zlib, libbz2, liblzma and pthreads.
  htscodecs is the copy bundled in the tarball.

To upgrade: download the new release into a fresh directory and verify its digest. Then replace
`deps/htslib/` with the extracted tree and update this file. Rebuild from a clean build directory.

## Unit-test framework

`tests/framework/` is a small framework written for BreWeRY (`TEST_CASE`, `CHECK`, `REQUIRE`, ...). It is
not third-party code.

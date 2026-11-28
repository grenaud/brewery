#!/usr/bin/env bash
# Build a fully static, portable brewery executable for Linux x86-64 from a given commit and pack it
# for a GitHub release.
#
#   tools/release/build_static.sh <commit-ish> <outdir> [name]
#
# The commit is checked out in a detached scratch worktree and built as Release with
# BREWERY_NATIVE=OFF, BREWERY_POPCNT=ON and no tests. Commits that have the BREWERY_STATIC option get
# -DBREWERY_STATIC=ON; older ones (for example the paper binary, 16a9bed) get the equivalent cache
# variables and linker flags from this script. The result is
#
#   <outdir>/brewery-<name>-linux-x86_64.tar.gz
#
# holding brewery-<name>-linux-x86_64/{brewery, LICENSE, LICENSE-htslib, README.md, BUILD-INFO.txt}.
# <name> defaults to the tag that points at the commit, else its short hash.
#
# Environment: CC, CXX (default cc, c++), JOBS (default 6), WORKDIR (scratch directory; default a new
# temporary directory, removed at the end), KEEP_WORKDIR=1 keeps the worktree and the build.
set -euo pipefail

usage() { echo "usage: $0 <commit-ish> <outdir> [name]" >&2; exit 2; }
[[ $# -ge 2 && $# -le 3 ]] || usage
REF=$1
OUTDIR=$2
CC=${CC:-cc}
CXX=${CXX:-c++}
JOBS=${JOBS:-6}

[[ $(uname -s) == Linux && $(uname -m) == x86_64 ]] || { echo "error: builds on Linux x86-64 only" >&2; exit 1; }
REPO=$(git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)
COMMIT=$(git -C "$REPO" rev-parse --verify "${REF}^{commit}")
SHORT=$(git -C "$REPO" rev-parse --short=7 "$COMMIT")
if [[ $# -eq 3 ]]; then
    NAME=$3
else
    NAME=$(git -C "$REPO" describe --tags --exact-match "$COMMIT" 2>/dev/null || echo "$SHORT")
fi
PKG=brewery-${NAME}-linux-x86_64
mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)

if [[ -n ${WORKDIR:-} ]]; then
    mkdir -p "$WORKDIR"
    WORK=$(cd "$WORKDIR" && pwd)/$PKG
    [[ ! -e $WORK ]] || { echo "error: $WORK exists" >&2; exit 1; }
    mkdir "$WORK"
else
    WORK=$(mktemp -d "${TMPDIR:-/tmp}/brewery-static.XXXXXX")
fi
SRC=$WORK/src
BUILD=$WORK/build
cleanup() {
    if [[ ${KEEP_WORKDIR:-0} != 1 ]]; then
        git -C "$REPO" worktree remove --force "$SRC" 2>/dev/null || true
        rm -rf "$WORK"
    fi
}
trap cleanup EXIT

git -C "$REPO" worktree add --detach "$SRC" "$COMMIT" >/dev/null

# Static archives the toolchain links against (fails early when one is missing).
archive() {
    local p
    p=$("$CC" -print-file-name="$1")
    [[ $p == /* && -f $p ]] || { echo "error: $1 not found (static development package missing?)" >&2; exit 1; }
    echo "$p"
}
for a in libc.a libm.a libpthread.a libz.a libbz2.a liblzma.a; do archive "$a" >/dev/null; done
"$CXX" -print-file-name=libstdc++.a | grep -q '^/' || { echo "error: libstdc++.a not found" >&2; exit 1; }

CMAKE_ARGS=(-S "$SRC" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release
            -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX"
            -DBREWERY_NATIVE=OFF -DBREWERY_POPCNT=ON -DBREWERY_BUILD_TESTS=OFF)
if grep -q 'option(BREWERY_STATIC' "$SRC/CMakeLists.txt"; then
    CMAKE_ARGS+=(-DBREWERY_STATIC=ON)
    MODE="BREWERY_STATIC=ON"
else
    # No BREWERY_STATIC option at this commit: hand find_package the archives and link statically.
    Z=$(archive libz.a); BZ=$(archive libbz2.a); XZ=$(archive liblzma.a)
    CMAKE_ARGS+=(-DZLIB_LIBRARY="$Z" -DZLIB_LIBRARY_RELEASE="$Z"
                 -DBZIP2_LIBRARY_RELEASE="$BZ" -DBZIP2_LIBRARIES="$BZ"
                 -DLIBLZMA_LIBRARY="$XZ" -DLIBLZMA_LIBRARY_RELEASE="$XZ"
                 "-DCMAKE_EXE_LINKER_FLAGS=-static -Wl,--whole-archive -lpthread -Wl,--no-whole-archive")
    MODE="commit predates BREWERY_STATIC: archives and -static passed by build_static.sh"
fi

echo "== configure $SHORT ($MODE)"
cmake "${CMAKE_ARGS[@]}" >"$WORK/configure.log" 2>&1 || { cat "$WORK/configure.log"; exit 1; }
echo "== build"
cmake --build "$BUILD" --target brewery -- -j"$JOBS" >"$WORK/build.log" 2>&1 || { tail -50 "$WORK/build.log"; exit 1; }
BIN=$BUILD/brewery

# Checks: no program interpreter, no dynamic section, runs.
if readelf -lW "$BIN" | grep -q 'INTERP' || readelf -dW "$BIN" | grep -q 'NEEDED'; then
    echo "error: $BIN is not fully static" >&2; readelf -dW "$BIN" >&2; exit 1
fi
"$BIN" version >/dev/null
VERSION_OUT=$("$BIN" version | paste -sd, - | sed 's/,/, /g')

# Flags as the build used them.
COMPILE_FLAGS=$(python3 -I -c '
import json, sys, shlex
for e in json.load(open(sys.argv[1])):
    if e["file"].endswith("/src/main.cpp"):
        a = shlex.split(e["command"])
        print(" ".join(x for x in a[1:] if x.startswith(("-O", "-m", "-f", "-D", "-std", "-pthread"))))
        break
' "$BUILD/compile_commands.json")
LINK_FLAGS=$(grep -oE ' (-static|-pthread|-Wl,[^ ]+|-l[a-z0-9_]+|/[^ ]+\.a)' "$BUILD/CMakeFiles/brewery.dir/link.txt" \
             | grep -v "$BUILD" | sed 's/^ //' | while read -r f; do [[ $f == /* ]] && realpath "$f" || echo "$f"; done \
             | paste -sd' ' -)
HTS_CFLAGS=$(sed -n 's/^CFLAGS *= *//p' "$BUILD/deps/htslib/config.mk" 2>/dev/null || echo '?')

STAGE=$WORK/stage/$PKG
mkdir -p "$STAGE"
install -m 755 "$BIN" "$STAGE/brewery"
strip --strip-all "$STAGE/brewery"
install -m 644 "$SRC/LICENSE" "$STAGE/LICENSE"
install -m 644 "$SRC/deps/htslib/LICENSE" "$STAGE/LICENSE-htslib"
install -m 644 "$SRC/README.md" "$STAGE/README.md"
GLIBC=$(getconf GNU_LIBC_VERSION 2>/dev/null | sed 's/^glibc //' || true)
cat >"$STAGE/BUILD-INFO.txt" <<INFO
BreWeRY static executable: $PKG

commit:     $COMMIT ($(git -C "$REPO" describe --tags --always "$COMMIT"))
version:    $VERSION_OUT
built:      $(date -u '+%Y-%m-%d %H:%M UTC') on $(. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME" || uname -sr)
compiler:   $("$CXX" --version | head -1); C: $("$CC" --version | head -1)
cmake:      -DCMAKE_BUILD_TYPE=Release -DBREWERY_NATIVE=OFF -DBREWERY_POPCNT=ON -DBREWERY_BUILD_TESTS=OFF
            ($MODE)
cxx flags:  $COMPILE_FLAGS
htslib:     CFLAGS $HTS_CFLAGS
link:       $LINK_FLAGS
libraries:  glibc ${GLIBC:-?}, libstdc++ and libgcc of the compiler, zlib, bzip2, liblzma, $("$BIN" version | grep -o 'htslib [0-9.]*' || echo htslib), all linked statically
binary:     static, x86-64 with POPCNT (stripped); runs on any Linux x86-64 CPU since 2008, no other dependency
script:     tools/release/build_static.sh
INFO

tar -C "$WORK/stage" --owner=0 --group=0 --numeric-owner --sort=name -czf "$OUTDIR/$PKG.tar.gz" "$PKG"
echo "== wrote $OUTDIR/$PKG.tar.gz"
cat "$STAGE/BUILD-INFO.txt"

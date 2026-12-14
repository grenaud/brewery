cmake_minimum_required(VERSION 3.16)

project(BreWeRY
    VERSION 1.0.2
    DESCRIPTION "Ancient-DNA short-read aligner with an RY-alphabet FM-index"
    LANGUAGES C CXX)

# ---------------------------------------------------------------------------
# Build types and options
# ---------------------------------------------------------------------------
set(BREWERY_BUILD_TYPES Release Debug RelWithDebInfo ASan UBSan)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type: ${BREWERY_BUILD_TYPES}" FORCE)
endif()
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS ${BREWERY_BUILD_TYPES})

option(BREWERY_NATIVE "Compile BreWeRY sources with -march=native" OFF)
option(BREWERY_POPCNT "Compile BreWeRY sources with -mpopcnt (x86-64; every CPU since 2008 has it)" ON)
option(BREWERY_WERROR "Treat compiler warnings as errors" OFF)
option(BREWERY_BUILD_TESTS "Build the unit tests and register CTest tests" ON)
option(BREWERY_STATIC "Link the brewery executable fully statically (portable Linux binary)" OFF)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_C_FLAGS_RELEASE   "-O3 -DNDEBUG")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

# ASan = AddressSanitizer + LeakSanitizer + UBSan; UBSan = UndefinedBehaviorSanitizer only.
set(BREWERY_ASAN_FLAGS  "-fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer")
set(BREWERY_UBSAN_FLAGS "-fsanitize=undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer")
foreach(lang C CXX)
    set(CMAKE_${lang}_FLAGS_ASAN  "-O1 -g ${BREWERY_ASAN_FLAGS}")
    set(CMAKE_${lang}_FLAGS_UBSAN "-O1 -g ${BREWERY_UBSAN_FLAGS}")
endforeach()
set(CMAKE_EXE_LINKER_FLAGS_ASAN     "${BREWERY_ASAN_FLAGS}")
set(CMAKE_SHARED_LINKER_FLAGS_ASAN  "${BREWERY_ASAN_FLAGS}")
set(CMAKE_EXE_LINKER_FLAGS_UBSAN    "${BREWERY_UBSAN_FLAGS}")
set(CMAKE_SHARED_LINKER_FLAGS_UBSAN "${BREWERY_UBSAN_FLAGS}")

# ---------------------------------------------------------------------------
# Vendored htslib (deps/htslib, pristine release tarball), built statically
# out of tree with its own configure. Features whose headers are missing on
# the build host (libcurl, libdeflate) and the plugin/GCS/S3 machinery are off.
# ---------------------------------------------------------------------------
# A static build looks for the .a archives of zlib, bzip2 and liblzma, not the .so files
# find_package returns by default (tools/release/build_static.sh).
if(BREWERY_STATIC)
    set(CMAKE_FIND_LIBRARY_SUFFIXES .a)
endif()
find_package(ZLIB REQUIRED)
find_package(BZip2 REQUIRED)
find_package(LibLZMA REQUIRED)
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

include(ExternalProject)
include(ProcessorCount)
ProcessorCount(BREWERY_NPROC)
if(BREWERY_NPROC EQUAL 0)
    set(BREWERY_NPROC 4)
endif()

set(HTSLIB_SOURCE_DIR ${PROJECT_SOURCE_DIR}/deps/htslib)
set(HTSLIB_BINARY_DIR ${PROJECT_BINARY_DIR}/deps/htslib)
set(HTSLIB_LIBRARY    ${HTSLIB_BINARY_DIR}/libhts.a)
if(NOT EXISTS ${HTSLIB_SOURCE_DIR}/configure)
    message(FATAL_ERROR "Vendored htslib not found in ${HTSLIB_SOURCE_DIR}")
endif()

if(CMAKE_GENERATOR MATCHES "Makefiles")
    set(HTSLIB_MAKE "$(MAKE)")          # share the parent make's job server
else()
    find_program(HTSLIB_MAKE NAMES gmake make)
    if(NOT HTSLIB_MAKE)
        message(FATAL_ERROR "make is required to build the vendored htslib")
    endif()
    set(HTSLIB_MAKE ${HTSLIB_MAKE} -j${BREWERY_NPROC})
endif()

# htslib is built with its own generated config.h, so keep the caller's include-path variables out of its compiles.
# A system htslib directory in C_INCLUDE_PATH, especially with a trailing ':' (which makes '.' a system directory,
# so gcc drops htslib's -I.), makes <config.h> resolve to the system copy; with libcurl enabled there, the final
# link fails with an undefined reference to hfile_plugin_init_libcurl. The compiler is therefore run through
# env -u (the build command itself must stay "$(MAKE) ..." to keep the parent's job server).
set(HTSLIB_CC "env -u C_INCLUDE_PATH -u CPLUS_INCLUDE_PATH -u CPATH ${CMAKE_C_COMPILER}")

# Cross compiling (a toolchain file sets CMAKE_SYSTEM_NAME): htslib's configure must be told the
# host triplet, or it tries to run a test program built for the target and stops; its Makefile
# hard-codes AR = ar, so the toolchain's archiver is passed to make.
set(HTSLIB_CONFIGURE_HOST "")
if(CMAKE_CROSSCOMPILING)
    if(CMAKE_C_COMPILER_TARGET)
        set(HTSLIB_HOST_TRIPLET ${CMAKE_C_COMPILER_TARGET})
    else()
        execute_process(COMMAND ${CMAKE_C_COMPILER} -dumpmachine
                        OUTPUT_VARIABLE HTSLIB_HOST_TRIPLET OUTPUT_STRIP_TRAILING_WHITESPACE)
    endif()
    set(HTSLIB_CONFIGURE_HOST --host=${HTSLIB_HOST_TRIPLET})
endif()

ExternalProject_Add(htslib_build
    SOURCE_DIR        ${HTSLIB_SOURCE_DIR}
    BINARY_DIR        ${HTSLIB_BINARY_DIR}
    CONFIGURE_COMMAND ${HTSLIB_SOURCE_DIR}/configure ${HTSLIB_CONFIGURE_HOST}
                      --disable-libcurl --disable-gcs --disable-s3 --disable-plugins
                      --without-libdeflate --enable-bz2 --enable-lzma
                      "CC=${HTSLIB_CC}" AR=${CMAKE_AR} RANLIB=${CMAKE_RANLIB} "CFLAGS=-O2 -g -fPIC"
    BUILD_COMMAND     ${HTSLIB_MAKE} AR=${CMAKE_AR} lib-static
    INSTALL_COMMAND   ""
    BUILD_BYPRODUCTS  ${HTSLIB_LIBRARY}
    LOG_CONFIGURE     ON
    LOG_BUILD         ON
    LOG_OUTPUT_ON_FAILURE ON)

add_library(hts STATIC IMPORTED GLOBAL)
set_target_properties(hts PROPERTIES
    IMPORTED_LOCATION ${HTSLIB_LIBRARY}
    INTERFACE_INCLUDE_DIRECTORIES ${HTSLIB_SOURCE_DIR})
target_link_libraries(hts INTERFACE
    ZLIB::ZLIB BZip2::BZip2 LibLZMA::LibLZMA Threads::Threads m)
add_dependencies(hts htslib_build)

# ---------------------------------------------------------------------------
# Vendored bwa 0.7.17 sources (deps/bwa, unmodified; see deps/bwa/README.md):
# bwa-compatible .pac/.ann/.amb (bntseq) and the BWT builders (is, bwt_gen) for
# `brewery index`, and ksw (local Smith-Waterman) for sampe's mate rescue. Built as
# upstream builds them (malloc wrappers, assertions kept) and without warnings, which
# belong to upstream.
# ---------------------------------------------------------------------------
set(BWA_SOURCE_DIR ${PROJECT_SOURCE_DIR}/deps/bwa)
add_library(bwa STATIC
    ${BWA_SOURCE_DIR}/bntseq.c
    ${BWA_SOURCE_DIR}/bwt.c
    ${BWA_SOURCE_DIR}/bwt_gen.c
    ${BWA_SOURCE_DIR}/QSufSort.c
    ${BWA_SOURCE_DIR}/is.c
    ${BWA_SOURCE_DIR}/ksw.c
    ${BWA_SOURCE_DIR}/utils.c
    ${BWA_SOURCE_DIR}/malloc_wrap.c)
target_include_directories(bwa INTERFACE ${BWA_SOURCE_DIR})
# ksw.c includes <emmintrin.h> (SSE2). On AArch64 a NEON shim of the intrinsics it uses stands in.
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)$")
    target_include_directories(bwa BEFORE PRIVATE ${PROJECT_SOURCE_DIR}/deps/compat/neon)
endif()
target_compile_definitions(bwa PRIVATE USE_MALLOC_WRAPPERS)
target_compile_options(bwa PRIVATE -w -UNDEBUG)
target_link_libraries(bwa PUBLIC ZLIB::ZLIB m)

# ---------------------------------------------------------------------------
# BreWeRY
# ---------------------------------------------------------------------------
set(BREWERY_GENERATED_DIR ${PROJECT_BINARY_DIR}/generated)
configure_file(${PROJECT_SOURCE_DIR}/src/version.hpp.in
               ${BREWERY_GENERATED_DIR}/brewery_version.hpp @ONLY)

add_library(brewery_warnings INTERFACE)
target_compile_options(brewery_warnings INTERFACE
    -Wall -Wextra -Wpedantic -Wshadow -Wnon-virtual-dtor -Wcast-align
    -Woverloaded-virtual -Wformat=2 -Wimplicit-fallthrough
    $<$<BOOL:${BREWERY_WERROR}>:-Werror>)

add_library(brewery_arch INTERFACE)
# No fused multiply-add contraction: the positional damage tail (scoring.hpp) must give the same
# doubles in the verifier, the banded DP and the oracle (DESIGN §5.6), with or without -march=native.
target_compile_options(brewery_arch INTERFACE -ffp-contract=off)
if(BREWERY_NATIVE)
    target_compile_options(brewery_arch INTERFACE -march=native)
elseif(BREWERY_POPCNT AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
    # The rank queries of the RY index (and so every search step and SA lookup) are popcounts;
    # without the instruction they fall back to a slower bit-twiddling count (ry_format.hpp).
    target_compile_options(brewery_arch INTERFACE -mpopcnt)
endif()

# Every src/**/*.cpp except main.cpp goes into the core library, so new modules
# (index, align) are picked up without editing this file.
file(GLOB_RECURSE BREWERY_CORE_SOURCES CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/src/*.cpp)
list(REMOVE_ITEM BREWERY_CORE_SOURCES ${PROJECT_SOURCE_DIR}/src/main.cpp)

add_library(brewery_core STATIC ${BREWERY_CORE_SOURCES})
target_include_directories(brewery_core PUBLIC
    ${PROJECT_SOURCE_DIR}/src ${BREWERY_GENERATED_DIR})
target_link_libraries(brewery_core
    PUBLIC hts brewery_arch
    PRIVATE brewery_warnings bwa)

add_executable(brewery ${PROJECT_SOURCE_DIR}/src/main.cpp)
target_link_libraries(brewery PRIVATE brewery_core brewery_warnings)
set_target_properties(brewery PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR})
if(BREWERY_STATIC)
    # Fully static: glibc, libstdc++ and libgcc too. Before glibc 2.34 libpthread is a separate
    # archive whose weak symbols libstdc++ tests at run time, so the whole archive is linked in
    # (from 2.34 on it is an empty stub and this is a no-op).
    target_link_options(brewery PRIVATE -static)
    target_link_libraries(brewery PRIVATE -Wl,--whole-archive -lpthread -Wl,--no-whole-archive)
endif()
install(TARGETS brewery RUNTIME DESTINATION bin)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(BREWERY_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

message(STATUS "BreWeRY ${PROJECT_VERSION}: build type ${CMAKE_BUILD_TYPE}, "
               "native=${BREWERY_NATIVE}, popcnt=${BREWERY_POPCNT}, static=${BREWERY_STATIC}, "
               "tests=${BREWERY_BUILD_TESTS}")

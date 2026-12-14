/*
 * Minimal SSE2 -> NEON shim for bwa 0.7.17's ksw.c on AArch64.
 *
 * deps/bwa/ksw.c includes <emmintrin.h> unconditionally. On aarch64 this directory is put on the
 * include path of the bwa target only, so ksw.c builds unmodified. Only the 17 intrinsics ksw.c uses
 * are provided, each with the exact SSE2 semantics (saturating u8/u16/i16 arithmetic, byte shifts
 * that shift in zeros, zero-extended _mm_extract_epi16, sign-bit _mm_movemask_epi8).
 *
 * __m128i is declared like GCC's x86 header: a 16-byte generic vector with may_alias, so ksw_qinit's
 * int8_t/int16_t writes followed by __m128i loads stay well defined. GCC and Clang convert between
 * same-size vector types with a cast (bit reinterpretation).
 */
#ifndef BREWERY_COMPAT_NEON_EMMINTRIN_H
#define BREWERY_COMPAT_NEON_EMMINTRIN_H

#if !defined(__aarch64__) && !defined(__ARM_NEON)
#error "compat/neon/emmintrin.h is for ARM NEON targets only"
#endif

#include <arm_neon.h>
#include <stdint.h>

typedef long long __m128i __attribute__((__vector_size__(16), __may_alias__));

#define BREWERY_SSE_INLINE static inline __attribute__((__always_inline__, __unused__))

BREWERY_SSE_INLINE __m128i _mm_set1_epi8(char a) { return (__m128i)vdupq_n_s8((int8_t)a); }
BREWERY_SSE_INLINE __m128i _mm_set1_epi16(short a) { return (__m128i)vdupq_n_s16((int16_t)a); }
BREWERY_SSE_INLINE __m128i _mm_set1_epi32(int a) { return (__m128i)vdupq_n_s32((int32_t)a); }

BREWERY_SSE_INLINE __m128i _mm_load_si128(const __m128i *p) { return *p; }
BREWERY_SSE_INLINE void _mm_store_si128(__m128i *p, __m128i a) { *p = a; }

/* unsigned 8-bit, saturating */
BREWERY_SSE_INLINE __m128i _mm_adds_epu8(__m128i a, __m128i b) { return (__m128i)vqaddq_u8((uint8x16_t)a, (uint8x16_t)b); }
BREWERY_SSE_INLINE __m128i _mm_subs_epu8(__m128i a, __m128i b) { return (__m128i)vqsubq_u8((uint8x16_t)a, (uint8x16_t)b); }
BREWERY_SSE_INLINE __m128i _mm_max_epu8(__m128i a, __m128i b) { return (__m128i)vmaxq_u8((uint8x16_t)a, (uint8x16_t)b); }
BREWERY_SSE_INLINE __m128i _mm_cmpeq_epi8(__m128i a, __m128i b) { return (__m128i)vceqq_u8((uint8x16_t)a, (uint8x16_t)b); }

/* 16-bit */
BREWERY_SSE_INLINE __m128i _mm_adds_epi16(__m128i a, __m128i b) { return (__m128i)vqaddq_s16((int16x8_t)a, (int16x8_t)b); }
BREWERY_SSE_INLINE __m128i _mm_subs_epu16(__m128i a, __m128i b) { return (__m128i)vqsubq_u16((uint16x8_t)a, (uint16x8_t)b); }
BREWERY_SSE_INLINE __m128i _mm_max_epi16(__m128i a, __m128i b) { return (__m128i)vmaxq_s16((int16x8_t)a, (int16x8_t)b); }
BREWERY_SSE_INLINE __m128i _mm_cmpgt_epi16(__m128i a, __m128i b) { return (__m128i)vcgtq_s16((int16x8_t)a, (int16x8_t)b); }

/* Bit i of the result is the top bit of byte i. */
BREWERY_SSE_INLINE int _mm_movemask_epi8(__m128i a)
{
	static const uint8_t w[16] = { 1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128 };
	uint8x16_t t = vmulq_u8(vshrq_n_u8((uint8x16_t)a, 7), vld1q_u8(w));
	return (int)vaddv_u8(vget_low_u8(t)) | ((int)vaddv_u8(vget_high_u8(t)) << 8);
}

/* Byte shifts of the whole register (imm is a constant in 1..15, as in ksw.c), zeros shifted in.
 * Lane 0 is the lowest-addressed byte on little-endian AArch64, as on x86. */
#define _mm_slli_si128(a, imm) ((__m128i)vextq_u8(vdupq_n_u8(0), (uint8x16_t)(a), 16 - (imm)))
#define _mm_srli_si128(a, imm) ((__m128i)vextq_u8((uint8x16_t)(a), vdupq_n_u8(0), (imm)))

/* Zero-extended 16-bit lane (imm constant). */
#define _mm_extract_epi16(a, imm) ((int)vgetq_lane_u16((uint16x8_t)(a), (imm)))

#endif

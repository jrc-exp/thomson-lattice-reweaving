// Outward-rounded dyadic integer-interval evaluator for the s = 1 Thomson
// potential on the unit sphere.
//
// Each input point is supplied as a containing binary64 box [lx, ux] x [ly, uy]
// x [lz, uz] on the 2^-53 grid. For every pair (i, j) with j < i, squared chord
// bounds are evaluated with IEEE-754 directed rounding, converted to 52-bit
// fixed-point reciprocal bounds, and accumulated in unsigned 128-bit integers.
// No solver code or approximate reciprocal instructions are used.

#include <algorithm>
#include <cmath>
#include <cstdint>

// Directed conversion from binary64 to uint64_t needs AVX-512DQ.
#if defined(__AVX512F__) && defined(__AVX512DQ__)
#define THOMSON_AVX512 1
#include <immintrin.h>
#else
#include <cfenv>
#pragma STDC FENV_ACCESS ON
#endif

#if defined(_WIN32)
#define EXPORT_API extern "C" __declspec(dllexport)
#else
#define EXPORT_API extern "C" __attribute__((visibility("default")))
#endif

struct U128 {
    uint64_t lo = 0;
    uint64_t hi = 0;

    inline void add(uint64_t v) {
        uint64_t next = lo + v;
        if (next < lo) {
            ++hi;
        }
        lo = next;
    }

    inline void add(const U128& o) {
        uint64_t next = lo + o.lo;
        hi += o.hi + (next < lo ? 1ULL : 0ULL);
        lo = next;
    }

    inline bool operator<(const U128& o) const {
        return hi < o.hi || (hi == o.hi && lo < o.lo);
    }
};

#if defined(THOMSON_AVX512)

struct VecAcc {
    __m512i sum{};
    __m512i carry{};

    inline void push(__m512i x) {
        __m512i z = _mm512_add_epi64(sum, x);
        __mmask8 wrap = _mm512_cmp_epu64_mask(z, sum, _MM_CMPINT_LT);
        carry = _mm512_mask_add_epi64(carry, wrap, carry, _mm512_set1_epi64(1));
        sum = z;
    }

    U128 value() const {
        alignas(64) uint64_t lo[8], hi[8];
        _mm512_store_si512(lo, sum);
        _mm512_store_si512(hi, carry);
        U128 acc;
        for (int i = 0; i < 8; ++i) {
            acc.add(U128{lo[i], hi[i]});
        }
        return acc;
    }
};

EXPORT_API int dyadic(int n, const double* x, uint64_t* dst) {
    if (n < 2 || n > 200000) return -1;
    constexpr int DN = _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC;
    constexpr int UP = _MM_FROUND_TO_POS_INF | _MM_FROUND_NO_EXC;

    __m512d one = _mm512_set1_pd(1.0);
    __m512d zero = _mm512_setzero_pd();
    __m512d scale = _mm512_set1_pd(0x1p52);
    __m512d high = _mm512_set1_pd(4096.0);
    VecAcc lo_acc{}, hi_acc{};

    for (int i = 1; i < n; ++i) {
        __m512d left[3], right[3];
        for (int k = 0; k < 3; ++k) {
            left[k] = _mm512_set1_pd(x[i + k * n]);
            right[k] = _mm512_set1_pd(x[i + (k + 3) * n]);
        }
        for (int j = 0; j < i; j += 8) {
            __mmask8 mask = static_cast<__mmask8>((1u << std::min(i - j, 8)) - 1u);
            __m512d d2_lo = zero, d2_hi = zero;
            for (int k = 0; k < 3; ++k) {
                __m512d l = _mm512_maskz_loadu_pd(mask, x + j + k * n);
                __m512d u = _mm512_maskz_loadu_pd(mask, x + j + (k + 3) * n);
                __m512d v = _mm512_max_pd(
                    _mm512_sub_round_pd(left[k], u, DN),
                    _mm512_sub_round_pd(l, right[k], DN));
                __m512d w = _mm512_max_pd(
                    _mm512_sub_round_pd(right[k], l, UP),
                    _mm512_sub_round_pd(u, left[k], UP));
                v = _mm512_max_pd(zero, v);
                d2_lo = _mm512_fmadd_round_pd(v, v, d2_lo, DN);
                d2_hi = _mm512_fmadd_round_pd(w, w, d2_hi, UP);
            }
            __m512d inv_lo = _mm512_maskz_div_round_pd(mask, one, _mm512_sqrt_round_pd(d2_hi, UP), DN);
            __m512d inv_hi = _mm512_maskz_div_round_pd(mask, one, _mm512_sqrt_round_pd(d2_lo, DN), UP);
            if (_mm512_cmp_pd_mask(inv_hi, high, _CMP_NLT_UQ) ||
                _mm512_cmp_pd_mask(inv_lo, inv_hi, _CMP_NLE_UQ)) {
                return -2;
            }
            lo_acc.push(_mm512_cvt_roundpd_epu64(inv_lo * scale, DN));
            hi_acc.push(_mm512_cvt_roundpd_epu64(inv_hi * scale, UP));
        }
    }

    U128 lo = lo_acc.value(), hi = hi_acc.value();
    if (hi < lo) return -3;
    dst[0] = lo.lo;
    dst[1] = lo.hi;
    dst[2] = hi.lo;
    dst[3] = hi.hi;
    return 0;
}

#else

// Portable IEEE-754 directed-rounding fallback for CPUs without AVX-512.
EXPORT_API int dyadic(int n, const double* x, uint64_t* dst) {
    if (n < 2 || n > 200000) return -1;
    const int saved_round = std::fegetround();
    if (saved_round < 0) return -4;
    auto set_round = [saved_round](int mode) {
        if (std::fesetround(mode) == 0) return true;
        std::fesetround(saved_round);
        return false;
    };
    constexpr double scale = 0x1p52;
    constexpr double high = 4096.0;
    U128 lo_acc{}, hi_acc{};

    for (int i = 1; i < n; ++i) {
        const double li0 = x[i + 0 * n], li1 = x[i + 1 * n], li2 = x[i + 2 * n];
        const double ri0 = x[i + 3 * n], ri1 = x[i + 4 * n], ri2 = x[i + 5 * n];

        for (int j = 0; j < i; ++j) {
            const double lj0 = x[j + 0 * n], lj1 = x[j + 1 * n], lj2 = x[j + 2 * n];
            const double rj0 = x[j + 3 * n], rj1 = x[j + 4 * n], rj2 = x[j + 5 * n];

            if (!set_round(FE_DOWNWARD)) return -4;
            double v0 = std::max(0.0, std::max(li0 - rj0, lj0 - ri0));
            double v1 = std::max(0.0, std::max(li1 - rj1, lj1 - ri1));
            double v2 = std::max(0.0, std::max(li2 - rj2, lj2 - ri2));
            double d2_lo = v0 * v0 + v1 * v1 + v2 * v2;
            double d_lo = std::sqrt(d2_lo);

            if (!set_round(FE_UPWARD)) return -4;
            double w0 = std::max(ri0 - lj0, rj0 - li0);
            double w1 = std::max(ri1 - lj1, rj1 - li1);
            double w2 = std::max(ri2 - lj2, rj2 - li2);
            double d2_hi = w0 * w0 + w1 * w1 + w2 * w2;
            double d_hi = std::sqrt(d2_hi);
            double inv_hi = 1.0 / d_lo;

            if (!set_round(FE_DOWNWARD)) return -4;
            double inv_lo = 1.0 / d_hi;

            if (!(inv_hi < high) || !(inv_lo <= inv_hi)) {
                std::fesetround(saved_round);
                return -2;
            }
            uint64_t q_lo = static_cast<uint64_t>(std::floor(inv_lo * scale));
            uint64_t q_hi = static_cast<uint64_t>(std::ceil(inv_hi * scale));
            lo_acc.add(q_lo);
            hi_acc.add(q_hi);
        }
    }

    if (std::fesetround(saved_round) != 0) return -4;
    if (hi_acc < lo_acc) return -3;
    dst[0] = lo_acc.lo;
    dst[1] = lo_acc.hi;
    dst[2] = hi_acc.lo;
    dst[3] = hi_acc.hi;
    return 0;
}

#endif

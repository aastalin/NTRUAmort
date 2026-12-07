// Scratch prototype (not part of the project): generic register-blocked multiply-accumulate for
// one-hot layers. One call processes a block of S consecutive sources of one residue class
// against K one-hot keys of D rows each:
//     o[s + v] += sum_d a[s][d] * key[v][d]        (slot-wise, N slots, 8 per vector)
// Outputs 0..K-2 of the block arrive as partial sums in `carry` (K-1 rows); after the block,
// outputs 0..S-1 are complete and are reduced to [0, Q) and stored to outs[s]; outputs S..S+K-2
// leave as partial sums in `carry`. DERIVED: key 0 is not stored; its product is
//     p0 = a[s][0] + KC - p1 - ... - p_{K-1}      (KC = multiple of Q above the subtrahends)
// which is <g^-1(c), K_0> mod Q for an exact gadget (P2_DERIVE_K0).
// Keys: one panel per layer, [g = slot vector][v][d][8 lanes] as uint32 (32 bytes per chunk).
#pragma once
#include <immintrin.h>
#include <cstdint>
#include <cstring>
#include <cmath>

namespace bm {

// ---------------- products
struct MulIFMA {   // acc + a*b, exact for a*b < 2^52 (vpmadd52luq: 1 uop)
  static inline __m512i mac(__m512i acc, __m512i a, __m512i b) { return _mm512_madd52lo_epu64(acc, a, b); }
};
struct MulU32 {    // acc + a*b, exact for a, b < 2^32 (vpmuludq + vpaddq: 2 uops)
  static inline __m512i mac(__m512i acc, __m512i a, __m512i b) { return _mm512_add_epi64(acc, _mm512_mul_epu32(a, b)); }
};

// ---------------- reductions of an unreduced 64-bit sum to [0, Q)
struct RedSplit52 {   // IFMA; x < 2^63: x = hi 2^51 + lo, x' = lo + hi (2^51 mod Q) < 2^52, then Barrett-52
  __m512i c51, R, negQ, mask52, mask51, vQ;
  explicit RedSplit52(uint64_t Q) {
    c51 = _mm512_set1_epi64((int64_t)((1ULL << 51) % Q));
    R = _mm512_set1_epi64((int64_t)(((unsigned __int128)1 << 52) / Q));
    negQ = _mm512_set1_epi64((int64_t)((1ULL << 52) - Q));
    mask52 = _mm512_set1_epi64((int64_t)((1ULL << 52) - 1)); mask51 = _mm512_set1_epi64((int64_t)((1ULL << 51) - 1));
    vQ = _mm512_set1_epi64((int64_t)Q);
  }
  inline __m512i operator()(__m512i x) const {
    const __m512i z = _mm512_setzero_si512();
    __m512i xp = _mm512_madd52lo_epu64(_mm512_and_si512(x, mask51), _mm512_srli_epi64(x, 51), c51);
    __m512i qh = _mm512_madd52hi_epu64(z, xp, R);
    __m512i r = _mm512_and_si512(_mm512_madd52lo_epu64(xp, qh, negQ), mask52);
    return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ));
  }
};
struct RedDoubleMullo {   // AVX512DQ, no IFMA; x < 2^62: qe = trunc(RZ(RZ(x) * RZ(1/Q))) in {floor(x/Q)-1, floor(x/Q)}
  __m512d inv; __m512i vQ;
  explicit RedDoubleMullo(uint64_t Q) {
    // 1/Q rounded toward zero
    double d = 1.0 / (double)Q;
    while (std::fma(d, (double)Q, -1.0) > 0.0) d = std::nextafter(d, 0.0);   // exact sign of d Q - 1
    inv = _mm512_set1_pd(d); vQ = _mm512_set1_epi64((int64_t)Q);
  }
  inline __m512i operator()(__m512i x) const {
    __m512d xd = _mm512_cvt_roundepu64_pd(x, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
    __m512d qd = _mm512_mul_round_pd(xd, inv, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
    __m512i qe = _mm512_cvttpd_epu64(qd);
    __m512i r = _mm512_sub_epi64(x, _mm512_mullo_epi64(qe, vQ));
    return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ));
  }
};

static inline __m512i ld32(const uint32_t* p) { return _mm512_cvtepu32_epi64(_mm256_load_si256((const __m256i*)p)); }

// ---------------- the one-hot scatter block
// a: S*D row pointers (a[s*D + d]); panel: layer key panel; outs: S output rows; carry: K-1 rows
// (contiguous, stride N). first: the carried outputs start at zero (first block of a class).
template <class Mul, class Red, int S, int K, int D, bool DERIVED, bool KEYS_IN_REGS>
__attribute__((noinline)) void scatter_block(const uint64_t* const* a, const uint32_t* panel, uint64_t* const* outs,
                                             uint64_t* carry, bool first, size_t N, const Red& red, uint64_t KCval) {
  constexpr int KS = DERIVED ? K - 1 : K;      // stored keys (v = 1..K-1 when derived)
  constexpr int NO = S + K - 1;
  const __m512i KC = _mm512_set1_epi64((int64_t)KCval);
  for (size_t g = 0; g < N / 8; g++) {
    const uint32_t* pg = panel + g * (KS * D * 8);
    __m512i kv[KEYS_IN_REGS ? KS * D : 1];
    if constexpr (KEYS_IN_REGS) {
#pragma GCC unroll 64
      for (int i = 0; i < KS * D; i++) kv[i] = ld32(pg + 8 * i);
    }
    __m512i o[NO];
#pragma GCC unroll 16
    for (int t = 0; t < NO; t++) o[t] = (t < K - 1 && !first) ? _mm512_load_si512(carry + t * N + 8 * g) : _mm512_setzero_si512();
#pragma GCC unroll 16
    for (int s = 0; s < S; s++) {
      __m512i x[D];
#pragma GCC unroll 16
      for (int d = 0; d < D; d++) x[d] = _mm512_load_si512(a[s * D + d] + 8 * g);
      if constexpr (DERIVED) {
        __m512i p[K];
        __m512i sum = _mm512_setzero_si512();
#pragma GCC unroll 16
        for (int v = 1; v < K; v++) {
          __m512i acc = _mm512_setzero_si512();
#pragma GCC unroll 16
          for (int d = 0; d < D; d++) acc = Mul::mac(acc, x[d], KEYS_IN_REGS ? kv[(v - 1) * D + d] : ld32(pg + 8 * ((v - 1) * D + d)));
          p[v] = acc; sum = _mm512_add_epi64(sum, acc);
        }
        p[0] = _mm512_sub_epi64(_mm512_add_epi64(x[0], KC), sum);
#pragma GCC unroll 16
        for (int v = 0; v < K; v++) o[s + v] = _mm512_add_epi64(o[s + v], p[v]);
      } else {
#pragma GCC unroll 16
        for (int v = 0; v < K; v++) {
          __m512i acc = o[s + v];
#pragma GCC unroll 16
          for (int d = 0; d < D; d++) acc = Mul::mac(acc, x[d], KEYS_IN_REGS ? kv[v * D + d] : ld32(pg + 8 * (v * D + d)));
          o[s + v] = acc;
        }
      }
    }
#pragma GCC unroll 16
    for (int t = 0; t < S; t++) _mm512_store_si512(outs[t] + 8 * g, red(o[t]));
#pragma GCC unroll 16
    for (int t = S; t < NO; t++) _mm512_store_si512(carry + (t - S) * N + 8 * g, o[t]);
  }
}

// Same block with the keys read from K*D separate 64-bit rows (today's Poly storage, folded), streamed
template <class Mul, class Red, int S, int K, int D>
__attribute__((noinline)) void scatter_block_rows(const uint64_t* const* a, const uint64_t* const* krows, uint64_t* const* outs,
                                                  uint64_t* carry, bool first, size_t N, const Red& red) {
  constexpr int NO = S + K - 1;
  for (size_t g = 0; g < N / 8; g++) {
    __m512i o[NO];
#pragma GCC unroll 16
    for (int t = 0; t < NO; t++) o[t] = (t < K - 1 && !first) ? _mm512_load_si512(carry + t * N + 8 * g) : _mm512_setzero_si512();
#pragma GCC unroll 16
    for (int s = 0; s < S; s++) {
      __m512i x[D];
#pragma GCC unroll 16
      for (int d = 0; d < D; d++) x[d] = _mm512_load_si512(a[s * D + d] + 8 * g);
#pragma GCC unroll 16
      for (int v = 0; v < K; v++) {
        __m512i acc = o[s + v];
#pragma GCC unroll 16
        for (int d = 0; d < D; d++) acc = Mul::mac(acc, x[d], _mm512_load_si512(krows[v * D + d] + 8 * g));
        o[s + v] = acc;
      }
    }
#pragma GCC unroll 16
    for (int t = 0; t < S; t++) _mm512_store_si512(outs[t] + 8 * g, red(o[t]));
#pragma GCC unroll 16
    for (int t = S; t < NO; t++) _mm512_store_si512(carry + (t - S) * N + 8 * g, o[t]);
  }
}

// ---------------- single key (1-bit CMux / P0 ep_ntt): out[s] = add[s] + sum_d a[s][d] key[d], reduced
template <class Mul, class Red, int S, int D>
__attribute__((noinline)) void single_block(const uint64_t* const* a, const uint32_t* panel, const uint64_t* const* add,
                                            uint64_t* const* outs, size_t N, const Red& red) {
  for (size_t g = 0; g < N / 8; g++) {
    const uint32_t* pg = panel + g * (D * 8);
    __m512i kv[D];
#pragma GCC unroll 16
    for (int d = 0; d < D; d++) kv[d] = ld32(pg + 8 * d);
#pragma GCC unroll 16
    for (int s = 0; s < S; s++) {
      __m512i acc = _mm512_load_si512(add[s] + 8 * g);
#pragma GCC unroll 16
      for (int d = 0; d < D; d++) acc = Mul::mac(acc, _mm512_load_si512(a[s * D + d] + 8 * g), kv[d]);
      _mm512_store_si512(outs[s] + 8 * g, red(acc));
    }
  }
}

}  // namespace bm

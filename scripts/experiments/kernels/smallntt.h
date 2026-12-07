// Scratch prototype (not part of the project): negacyclic NTT engines for the accumulator
// ring N = 1024 that reuse HEXL's own twiddle tables and butterfly order, without HEXL's
// per-stage Harvey corrections. Two arithmetic back ends:
//   IFMA : 52-bit Shoup multiply with vpmadd52{lo,hi}uq (needs every multiplicand < 2^52)
//   U32  : 32-bit Shoup multiply with vpmuludq (needs every multiplicand < 2^32)
// Forward (Cooley-Tukey, natural -> bit-reversed, same as HEXL ComputeForward) and inverse
// (Gentleman-Sande, bit-reversed -> natural, N^-1 folded into the last stage, same as HEXL
// ComputeInverse). Output canonical ([0,Q)) or lazy (bound documented per function).
#pragma once
#include <hexl/hexl.hpp>
#include <immintrin.h>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>

namespace sk {

using AV = intel::hexl::AlignedVector64<uint64_t>;

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t q) { return (uint64_t)((unsigned __int128)a * b % q); }
static inline uint64_t powmod(uint64_t a, uint64_t e, uint64_t q) { uint64_t r = 1; while (e) { if (e & 1) r = mulmod(r, a, q); a = mulmod(a, a, q); e >>= 1; } return r; }

// ---------------------------------------------------------------- arithmetic back ends
struct ArithIFMA {
  static constexpr int BITS = 52;               // multiplicands must be < 2^52
  __m512i negQ, mask, vQ, twoQ, R;              // R = floor(2^52/Q)
  explicit ArithIFMA(uint64_t Q) {
    negQ = _mm512_set1_epi64((int64_t)((1ULL << 52) - Q));
    mask = _mm512_set1_epi64((int64_t)((1ULL << 52) - 1));
    vQ = _mm512_set1_epi64((int64_t)Q); twoQ = _mm512_set1_epi64((int64_t)(2 * Q));
    R = _mm512_set1_epi64((int64_t)(((unsigned __int128)1 << 52) / Q));
  }
  static uint64_t precon(uint64_t w, uint64_t Q) { return (uint64_t)(((unsigned __int128)w << 52) / Q); }
  // w*y mod Q in [0, 2Q) for y < 2^52 (Shoup; wp = floor(w 2^52 / Q))
  inline __m512i mulmod(__m512i y, __m512i w, __m512i wp) const {
    const __m512i z = _mm512_setzero_si512();
    __m512i qh = _mm512_madd52hi_epu64(z, wp, y);
    __m512i t = _mm512_madd52lo_epu64(z, w, y);
    return _mm512_and_si512(_mm512_madd52lo_epu64(t, qh, negQ), mask);
  }
  // x - floor(x R / 2^52) Q in [0, 2Q) for x < 2^52 (Barrett, R = floor(2^52/Q))
  inline __m512i reduce2(__m512i x) const {
    const __m512i z = _mm512_setzero_si512();
    __m512i qh = _mm512_madd52hi_epu64(z, x, R);
    return _mm512_and_si512(_mm512_madd52lo_epu64(x, qh, negQ), mask);
  }
  // x mod Q in [0, Q) for x < 2^52
  inline __m512i reduce(__m512i x) const { __m512i r = reduce2(x); return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ)); }
};

struct ArithU32 {
  static constexpr int BITS = 32;               // multiplicands must be < 2^32
  __m512i vQ, twoQ, R;                          // R = floor(2^32/Q)
  explicit ArithU32(uint64_t Q) {
    vQ = _mm512_set1_epi64((int64_t)Q); twoQ = _mm512_set1_epi64((int64_t)(2 * Q));
    R = _mm512_set1_epi64((int64_t)((1ULL << 32) / Q));
  }
  static uint64_t precon(uint64_t w, uint64_t Q) { return (uint64_t)((w << 32) / Q); }
  inline __m512i mulmod(__m512i y, __m512i w, __m512i wp) const {
    __m512i qh = _mm512_srli_epi64(_mm512_mul_epu32(wp, y), 32);
    return _mm512_sub_epi64(_mm512_mul_epu32(w, y), _mm512_mul_epu32(qh, vQ));
  }
  inline __m512i reduce2(__m512i x) const {   // x < 2^32 -> [0, 2Q)
    __m512i qh = _mm512_srli_epi64(_mm512_mul_epu32(x, R), 32);
    return _mm512_sub_epi64(x, _mm512_mul_epu32(qh, vQ));
  }
  inline __m512i reduce(__m512i x) const { __m512i r = reduce2(x); return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ)); }
};

// ---------------------------------------------------------------- engine
template <class A>
struct SmallNtt {
  size_t N; uint64_t Q;
  std::vector<uint64_t> W, Wp;          // forward twiddles (HEXL order: W[m+i] for stage m, group i)
  AV W4, Wp4, W2, Wp2, W1, Wp1;          // lane-expanded forward twiddles for t = 4, 2, 1
  std::vector<uint64_t> V, Vp;           // inverse twiddles (HEXL order: consecutive per stage)
  AV V1, Vp1, V2, Vp2, V4, Vp4;          // lane-expanded inverse twiddles for t = 1, 2, 4
  uint64_t ninv, ninv_p, nw, nw_p;       // last inverse stage: N^-1 and W_last N^-1
  std::vector<int> inv_correct;          // U32 inverse: reduce the sum path after stage s?
  A ar;

  SmallNtt(const intel::hexl::NTT& h, size_t n, uint64_t q) : N(n), Q(q), ar(q) {
    if (N != 1024) throw std::runtime_error("prototype: N = 1024 only");
    const auto& rp = h.GetRootOfUnityPowers();
    const auto& ip = h.GetInvRootOfUnityPowers();
    W.assign(rp.begin(), rp.end()); V.assign(ip.begin(), ip.end());
    Wp.resize(N); Vp.resize(N);
    for (size_t k = 0; k < N; k++) { Wp[k] = A::precon(W[k], Q); Vp[k] = A::precon(V[k], Q); }
    const size_t m4 = N / 8, m2 = N / 4, m1 = N / 2;
    for (size_t k = 0; k < m4 / 2; k++) for (int l = 0; l < 8; l++) { size_t g = m4 + 2 * k + (l / 4); W4.push_back(W[g]); Wp4.push_back(Wp[g]); }
    for (size_t k = 0; k < m2 / 4; k++) for (int l = 0; l < 8; l++) { size_t g = m2 + 4 * k + (l / 2); W2.push_back(W[g]); Wp2.push_back(Wp[g]); }
    for (size_t k = 0; k < m1 / 8; k++) for (int l = 0; l < 8; l++) { size_t g = m1 + 8 * k + l; W1.push_back(W[g]); Wp1.push_back(Wp[g]); }
    // inverse: stage t=1 uses V[1 .. N/2], t=2 uses V[1+N/2 ..], t=4 V[1+N/2+N/4 ..], ...
    size_t idx = 1;
    for (size_t k = 0; k < N / 16; k++) for (int l = 0; l < 8; l++) { size_t g = idx + 8 * k + l; V1.push_back(V[g]); Vp1.push_back(Vp[g]); }
    idx += N / 2;
    for (size_t k = 0; k < N / 16; k++) for (int l = 0; l < 8; l++) { size_t g = idx + 4 * k + (l / 2); V2.push_back(V[g]); Vp2.push_back(Vp[g]); }
    idx += N / 4;
    for (size_t k = 0; k < N / 16; k++) for (int l = 0; l < 8; l++) { size_t g = idx + 2 * k + (l / 4); V4.push_back(V[g]); Vp4.push_back(Vp[g]); }
    // last stage
    const uint64_t wl = V[N - 1];
    ninv = powmod(N % Q, Q - 2, Q); ninv_p = A::precon(ninv, Q);
    nw = mulmod(ninv, wl, Q); nw_p = A::precon(nw, Q);
    // bounds (units of Q). Forward: input < 1, +2 per stage, multiplicand of stage s < 1+2(s-1).
    if ((double)(1 + 2 * 9) * (double)Q >= std::ldexp(1.0, A::BITS)) throw std::runtime_error("forward: Q too large for this back end (19Q >= 2^BITS)");
    if ((double)(1 + 2 * 10) * (double)Q >= std::ldexp(1.0, A::BITS)) throw std::runtime_error("forward: Q too large for the final Barrett (21Q >= 2^BITS)");
    // Inverse: b = bound (units of Q) of every value entering a stage; the sum path doubles
    // (X + Y < 2b), the product path is reset to [0, 2Q); T = X - Y + cQ < 2cQ with c = pow2ceil(b).
    // A Barrett reduction of the sum path (to [0, 2Q)) is inserted after stage s whenever the next
    // stage would put T or X + Y at or above 2^BITS.
    inv_correct.assign(10, 0);
    auto p2c = [](double b) { double c = 1; while (c < b) c *= 2; return c; };
    const double lim = std::ldexp(1.0, A::BITS);
    double b = 1;
    for (int s = 0; s < 10; s++) {
      if (2 * p2c(b) * (double)Q >= lim || 2 * b * (double)Q >= lim) throw std::runtime_error("inverse: bound violated");
      double nb = std::max(2 * b, 2.0);
      if (s + 1 < 10 && (2 * p2c(nb) * (double)Q >= lim || 2 * nb * (double)Q >= lim)) { inv_correct[s] = 1; nb = 2.0; }
      b = nb;
    }
  }

  // ---- forward
  static inline void fbfly(const A& ar, __m512i& X, __m512i& Y, __m512i w, __m512i wp) {
    __m512i T = ar.mulmod(Y, w, wp);                 // [0, 2Q)
    Y = _mm512_add_epi64(X, _mm512_sub_epi64(ar.twoQ, T));
    X = _mm512_add_epi64(X, T);
  }
  // in place; input < Q. REDUCE: output canonical; else output < 21Q, == HEXL mod Q
  template <bool REDUCE>
  void forward(uint64_t* a) const {
    const A ar = this->ar;   // local copy: keeps the constants in registers (stores through __m512i may alias members)
    size_t t = N / 2;
    for (size_t m = 1; t >= 8; m <<= 1, t >>= 1) {
      for (size_t i = 0; i < m; i++) {
        const __m512i w = _mm512_set1_epi64((int64_t)W[m + i]), wp = _mm512_set1_epi64((int64_t)Wp[m + i]);
        uint64_t* x = a + 2 * i * t; uint64_t* y = x + t;
        for (size_t j = 0; j < t; j += 8) {
          __m512i X = _mm512_load_si512(x + j), Y = _mm512_load_si512(y + j);
          fbfly(ar, X, Y, w, wp);
          _mm512_store_si512(x + j, X); _mm512_store_si512(y + j, Y);
        }
      }
    }
    const __m512i i4x = _mm512_setr_epi64(0, 1, 2, 3, 8, 9, 10, 11), i4y = _mm512_setr_epi64(4, 5, 6, 7, 12, 13, 14, 15);
    const __m512i i2x = _mm512_setr_epi64(0, 1, 4, 5, 8, 9, 12, 13), i2y = _mm512_setr_epi64(2, 3, 6, 7, 10, 11, 14, 15);
    const __m512i i2a = _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11), i2b = _mm512_setr_epi64(4, 5, 12, 13, 6, 7, 14, 15);
    const __m512i i1x = _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14), i1y = _mm512_setr_epi64(1, 3, 5, 7, 9, 11, 13, 15);
    const __m512i i1a = _mm512_setr_epi64(0, 8, 1, 9, 2, 10, 3, 11), i1b = _mm512_setr_epi64(4, 12, 5, 13, 6, 14, 7, 15);
    for (size_t k = 0; k < N / 16; k++) {
      __m512i v0 = _mm512_load_si512(a + 16 * k), v1 = _mm512_load_si512(a + 16 * k + 8);
      __m512i X = _mm512_permutex2var_epi64(v0, i4x, v1), Y = _mm512_permutex2var_epi64(v0, i4y, v1);
      fbfly(ar, X, Y, _mm512_load_si512(&W4[8 * k]), _mm512_load_si512(&Wp4[8 * k]));
      _mm512_store_si512(a + 16 * k, _mm512_permutex2var_epi64(X, i4x, Y));
      _mm512_store_si512(a + 16 * k + 8, _mm512_permutex2var_epi64(X, i4y, Y));
    }
    for (size_t k = 0; k < N / 16; k++) {
      __m512i v0 = _mm512_load_si512(a + 16 * k), v1 = _mm512_load_si512(a + 16 * k + 8);
      __m512i X = _mm512_permutex2var_epi64(v0, i2x, v1), Y = _mm512_permutex2var_epi64(v0, i2y, v1);
      fbfly(ar, X, Y, _mm512_load_si512(&W2[8 * k]), _mm512_load_si512(&Wp2[8 * k]));
      _mm512_store_si512(a + 16 * k, _mm512_permutex2var_epi64(X, i2a, Y));
      _mm512_store_si512(a + 16 * k + 8, _mm512_permutex2var_epi64(X, i2b, Y));
    }
    for (size_t k = 0; k < N / 16; k++) {
      __m512i v0 = _mm512_load_si512(a + 16 * k), v1 = _mm512_load_si512(a + 16 * k + 8);
      __m512i X = _mm512_permutex2var_epi64(v0, i1x, v1), Y = _mm512_permutex2var_epi64(v0, i1y, v1);
      fbfly(ar, X, Y, _mm512_load_si512(&W1[8 * k]), _mm512_load_si512(&Wp1[8 * k]));
      __m512i o0 = _mm512_permutex2var_epi64(X, i1a, Y), o1 = _mm512_permutex2var_epi64(X, i1b, Y);
      if (REDUCE) { o0 = ar.reduce(o0); o1 = ar.reduce(o1); }
      _mm512_store_si512(a + 16 * k, o0); _mm512_store_si512(a + 16 * k + 8, o1);
    }
  }

  // ---- inverse (Gentleman-Sande); X' = X + Y (lazy), Y' = W (X - Y + cQ) in [0, 2Q)
  template <bool CORR>
  static inline void ibfly(const A& ar, __m512i& X, __m512i& Y, __m512i w, __m512i wp, __m512i cQ) {
    __m512i T = _mm512_sub_epi64(_mm512_add_epi64(X, cQ), Y);
    X = _mm512_add_epi64(X, Y);
    if (CORR) X = ar.reduce2(X);   // sum path back to [0, 2Q) (X + Y < 2^BITS by the planner)
    Y = ar.mulmod(T, w, wp);
  }
  // in place; input < Q (bit-reversed NTT values); output canonical natural-order coefficients
  void inverse(uint64_t* a) const {
    const A ar = this->ar;
    double bound = 1;   // in units of Q, of every value entering the stage
    const __m512i i1x = _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14), i1y = _mm512_setr_epi64(1, 3, 5, 7, 9, 11, 13, 15);
    const __m512i i1a = _mm512_setr_epi64(0, 8, 1, 9, 2, 10, 3, 11), i1b = _mm512_setr_epi64(4, 12, 5, 13, 6, 14, 7, 15);
    const __m512i i2x = _mm512_setr_epi64(0, 1, 4, 5, 8, 9, 12, 13), i2y = _mm512_setr_epi64(2, 3, 6, 7, 10, 11, 14, 15);
    const __m512i i2a = _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11), i2b = _mm512_setr_epi64(4, 5, 12, 13, 6, 7, 14, 15);
    const __m512i i4x = _mm512_setr_epi64(0, 1, 2, 3, 8, 9, 10, 11), i4y = _mm512_setr_epi64(4, 5, 6, 7, 12, 13, 14, 15);
    auto cq_for = [&](double b) { uint64_t c = 1; while ((double)c < b) c <<= 1; return _mm512_set1_epi64((int64_t)(c * Q)); };
    auto next = [&](int s, double b) { double nb = std::max(2 * b, 2.0); return inv_correct[s] ? 2.0 : nb; };
    // stage 0: t = 1
    {
      const __m512i cQ = cq_for(bound);
      for (size_t k = 0; k < N / 16; k++) {
        __m512i v0 = _mm512_load_si512(a + 16 * k), v1 = _mm512_load_si512(a + 16 * k + 8);
        __m512i X = _mm512_permutex2var_epi64(v0, i1x, v1), Y = _mm512_permutex2var_epi64(v0, i1y, v1);
        if (inv_correct[0]) ibfly<true>(ar, X, Y, _mm512_load_si512(&V1[8 * k]), _mm512_load_si512(&Vp1[8 * k]), cQ);
        else ibfly<false>(ar, X, Y, _mm512_load_si512(&V1[8 * k]), _mm512_load_si512(&Vp1[8 * k]), cQ);
        _mm512_store_si512(a + 16 * k, _mm512_permutex2var_epi64(X, i1a, Y));
        _mm512_store_si512(a + 16 * k + 8, _mm512_permutex2var_epi64(X, i1b, Y));
      }
      bound = next(0, bound);
    }
    // stage 1: t = 2
    {
      const __m512i cQ = cq_for(bound);
      for (size_t k = 0; k < N / 16; k++) {
        __m512i v0 = _mm512_load_si512(a + 16 * k), v1 = _mm512_load_si512(a + 16 * k + 8);
        __m512i X = _mm512_permutex2var_epi64(v0, i2x, v1), Y = _mm512_permutex2var_epi64(v0, i2y, v1);
        if (inv_correct[1]) ibfly<true>(ar, X, Y, _mm512_load_si512(&V2[8 * k]), _mm512_load_si512(&Vp2[8 * k]), cQ);
        else ibfly<false>(ar, X, Y, _mm512_load_si512(&V2[8 * k]), _mm512_load_si512(&Vp2[8 * k]), cQ);
        _mm512_store_si512(a + 16 * k, _mm512_permutex2var_epi64(X, i2a, Y));
        _mm512_store_si512(a + 16 * k + 8, _mm512_permutex2var_epi64(X, i2b, Y));
      }
      bound = next(1, bound);
    }
    // stage 2: t = 4
    {
      const __m512i cQ = cq_for(bound);
      for (size_t k = 0; k < N / 16; k++) {
        __m512i v0 = _mm512_load_si512(a + 16 * k), v1 = _mm512_load_si512(a + 16 * k + 8);
        __m512i X = _mm512_permutex2var_epi64(v0, i4x, v1), Y = _mm512_permutex2var_epi64(v0, i4y, v1);
        if (inv_correct[2]) ibfly<true>(ar, X, Y, _mm512_load_si512(&V4[8 * k]), _mm512_load_si512(&Vp4[8 * k]), cQ);
        else ibfly<false>(ar, X, Y, _mm512_load_si512(&V4[8 * k]), _mm512_load_si512(&Vp4[8 * k]), cQ);
        _mm512_store_si512(a + 16 * k, _mm512_permutex2var_epi64(X, i4x, Y));
        _mm512_store_si512(a + 16 * k + 8, _mm512_permutex2var_epi64(X, i4y, Y));
      }
      bound = next(2, bound);
    }
    // stages 3..8: t = 8 .. N/4, broadcast twiddles
    size_t idx = 1 + N / 2 + N / 4 + N / 8;
    int s = 3;
    for (size_t t = 8, m = N / 16; m > 1; t <<= 1, m >>= 1, s++) {
      const __m512i cQ = cq_for(bound);
      for (size_t i = 0; i < m; i++) {
        const __m512i w = _mm512_set1_epi64((int64_t)V[idx + i]), wp = _mm512_set1_epi64((int64_t)Vp[idx + i]);
        uint64_t* x = a + 2 * i * t; uint64_t* y = x + t;
        for (size_t j = 0; j < t; j += 8) {
          __m512i X = _mm512_load_si512(x + j), Y = _mm512_load_si512(y + j);
          if (inv_correct[s]) ibfly<true>(ar, X, Y, w, wp, cQ); else ibfly<false>(ar, X, Y, w, wp, cQ);
          _mm512_store_si512(x + j, X); _mm512_store_si512(y + j, Y);
        }
      }
      idx += m;
      bound = next(s, bound);
    }
    // last stage: X' = (X + Y) N^-1, Y' = (X - Y) W N^-1, canonical
    {
      const __m512i cQ = cq_for(bound);
      const __m512i vn = _mm512_set1_epi64((int64_t)ninv), vnp = _mm512_set1_epi64((int64_t)ninv_p);
      const __m512i vw = _mm512_set1_epi64((int64_t)nw), vwp = _mm512_set1_epi64((int64_t)nw_p);
      uint64_t* x = a; uint64_t* y = a + N / 2;
      for (size_t j = 0; j < N / 2; j += 8) {
        __m512i X = _mm512_load_si512(x + j), Y = _mm512_load_si512(y + j);
        __m512i T = _mm512_sub_epi64(_mm512_add_epi64(X, cQ), Y);
        __m512i S = _mm512_add_epi64(X, Y);
        X = ar.mulmod(S, vn, vnp); Y = ar.mulmod(T, vw, vwp);
        X = _mm512_min_epu64(X, _mm512_sub_epi64(X, ar.vQ));
        Y = _mm512_min_epu64(Y, _mm512_sub_epi64(Y, ar.vQ));
        _mm512_store_si512(x + j, X); _mm512_store_si512(y + j, Y);
      }
    }
  }
};

}  // namespace sk

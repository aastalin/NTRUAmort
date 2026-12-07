#ifndef KERNELS_IMPL_H_
#define KERNELS_IMPL_H_

//---------------------------------------------------------------------------
//   R4-2: the kernel templates (design_kernels 3, 4, 5.2)
//
//   Included ONLY by the kernel translation units src/kernels/scalar.cpp,
//   avx512.cpp and ifma.cpp, each after defining
//     KERN_NS      its namespace: scalar, avx512 or ifma;
//     KERN_AVX512  1 if the TU is compiled with -mavx512f -mavx512dq -mavx512vl
//                  (the U32 engine, the DoubleMullo reduction);
//     KERN_IFMA    1 if also with -mavx512ifma (the IFMA52 engine, Split52).
//   Everything below lives in kern::KERN_NS::(anonymous namespace): each TU
//   gets its own copy with internal linkage, so no two TUs share a symbol and
//   the linker can never call an AVX-512 copy from the portable path (the ODR
//   rule of design_kernels 6.3, checked by scripts/check_isa.sh). For the same
//   reason this header includes no STL and calls no inline function of
//   another header: plain loops, intrinsics and include/kernels/abi.h only.
//   Nothing here allocates, throws or prints: the dispatcher (dispatch.cpp)
//   checks every bound and builds every table before a kernel runs, and the
//   tables are read-only afterwards (any thread may call any kernel).
//
//   Arithmetic (design_kernels 3, Lemma S). w < Q, w' = floor(w 2^beta / Q):
//     Shoup:   q = floor(w' y / 2^beta), T = w y - q Q in [0, 2Q) for y < 2^beta
//     Barrett: R = floor(2^beta / Q), x - floor(x R / 2^beta) Q in [0, 2Q) for x < 2^beta
//   IFMA52 (beta = 52): q = madd52hi(w', y); T = (lo52(w y) + lo52(q (2^52 - Q))) mod 2^52,
//   exact because 0 <= T < 2^52. U32 (beta = 32): vpmuludq on the low 32 bits of each lane,
//   T = w y - q Q in 64 bits.
//---------------------------------------------------------------------------

#if !defined(KERN_NS) || !defined(KERN_AVX512) || !defined(KERN_IFMA)
#error "include/kernels/impl.h belongs to the kernel TUs (src/kernels/*.cpp): define KERN_NS, KERN_AVX512 and KERN_IFMA first"
#endif

#include <cstddef>
#include <cstdint>
#include "kernels/abi.h"
#if KERN_AVX512
#include <immintrin.h>
#endif

namespace kern {
namespace KERN_NS {
namespace {

constexpr std::size_t kN = kNttN;

//---------------------------
//   Reductions of a 64-bit sum to [0, Q) (design_kernels 5.2)
//---------------------------

// The scalar path: helper::LazyReducer's arithmetic, re-implemented here (ODR rule). x < 2^62,
// 2^11 < Q < 2^31: the double quotient estimate is off by at most one.
struct RedScalar {
    uint64_t Q;
    double inv;
    explicit RedScalar(const RedData& r) : Q(r.Q), inv(r.inv_rn) {}
    uint64_t operator()(uint64_t x) const {
        const uint64_t qe = static_cast<uint64_t>(static_cast<double>(x)*inv);
        int64_t r = static_cast<int64_t>(x - qe*Q);
        r += static_cast<int64_t>(Q) & -static_cast<int64_t>(r<0);
        r -= static_cast<int64_t>(Q) & -static_cast<int64_t>(r>=static_cast<int64_t>(Q));
        return static_cast<uint64_t>(r);
    }
};

template <class R>
void red_row_scalar(const RedData* rd, uint64_t* out, const uint64_t* in, std::size_t len)
{
    const R red(*rd);
    for( std::size_t k=0; k<len; k++ ) out[k] = red(in[k]);
}

#if KERN_AVX512

inline __m512i bcast(uint64_t v) { return _mm512_set1_epi64(static_cast<long long>(v)); }

template <bool AL> inline __m512i load(const uint64_t* p) {
    if constexpr( AL ) return _mm512_load_si512(p);
    else               return _mm512_loadu_si512(p);
}
template <bool AL> inline void store(uint64_t* p, __m512i v) {
    if constexpr( AL ) _mm512_store_si512(p, v);
    else               _mm512_storeu_si512(p, v);
}

// DoubleMullo (AVX512DQ, no IFMA): x < 2^62, 3 2^10 < Q < 2^31. With x_d = RZ(x) and
// q_d = RZ(x_d RZ(1/Q)) (RZ: rounded toward zero), x/Q - 3 2^-52 x/Q < q_d <= x/Q, so
// floor(q_d) is floor(x/Q) or one less and r = x - floor(q_d) Q is in [0, 2Q); one min.
struct RedDoubleMullo {
    __m512d inv;
    __m512i vQ;
    explicit RedDoubleMullo(const RedData& r) : inv(_mm512_set1_pd(r.inv_rz)), vQ(bcast(r.Q)) {}
    __m512i operator()(__m512i x) const {
        const __m512d xd = _mm512_cvt_roundepu64_pd(x, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
        const __m512d qd = _mm512_mul_round_pd(xd, inv, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
        const __m512i qe = _mm512_cvttpd_epu64(qd);
        const __m512i r  = _mm512_sub_epi64(x, _mm512_mullo_epi64(qe, vQ));
        return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ));
    }
};

template <class R>
void red_row_simd(const RedData* rd, uint64_t* out, const uint64_t* in, std::size_t len)
{
    const R red(*rd);
    std::size_t k = 0;
    for( ; k+8<=len; k+=8 ) _mm512_storeu_si512(out + k, red(_mm512_loadu_si512(in + k)));
    if( k<len ) {
        const __mmask8 m = static_cast<__mmask8>((1u << (len - k)) - 1u);
        _mm512_mask_storeu_epi64(out + k, m, red(_mm512_maskz_loadu_epi64(m, in + k)));
    }
}

//---------------------------
//   Arithmetic policies of the NTT engine
//---------------------------

// U32 (beta = 32): every multiplicand below 2^32
struct ArithU32 {
    __m512i vQ, twoQ, R;
    explicit ArithU32(const NttData& d) : vQ(bcast(d.Q)), twoQ(bcast(2*d.Q)), R(bcast(d.barrett)) {}
    // w y mod Q in [0, 2Q) for y < 2^32 (Shoup, wp = floor(w 2^32 / Q))
    __m512i mulmod(__m512i y, __m512i w, __m512i wp) const {
        const __m512i qh = _mm512_srli_epi64(_mm512_mul_epu32(wp, y), 32);
        return _mm512_sub_epi64(_mm512_mul_epu32(w, y), _mm512_mul_epu32(qh, vQ));
    }
    // x - floor(x R / 2^32) Q in [0, 2Q) for x < 2^32 (Barrett, R = floor(2^32 / Q))
    __m512i reduce2(__m512i x) const {
        const __m512i qh = _mm512_srli_epi64(_mm512_mul_epu32(x, R), 32);
        return _mm512_sub_epi64(x, _mm512_mul_epu32(qh, vQ));
    }
    __m512i reduce(__m512i x) const { const __m512i r = reduce2(x); return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ)); }
};

#if KERN_IFMA

// Split52 (IFMA): x < 2^63, Q < 2^39. x = hi 2^51 + lo, x' = lo + hi (2^51 mod Q) < 2^51 + 2^12 Q
// < 2^52 (one madd52lo, exact), then Barrett-52 to [0, 2Q) and one min.
struct RedSplit52 {
    __m512i c51, R, negQ, mask52, mask51, vQ;
    explicit RedSplit52(const RedData& r)
        : c51(bcast(r.c51)), R(bcast(r.r52)), negQ(bcast((uint64_t(1) << 52) - r.Q)),
          mask52(bcast((uint64_t(1) << 52) - 1)), mask51(bcast((uint64_t(1) << 51) - 1)), vQ(bcast(r.Q)) {}
    __m512i operator()(__m512i x) const {
        const __m512i z  = _mm512_setzero_si512();
        const __m512i xp = _mm512_madd52lo_epu64(_mm512_and_si512(x, mask51), _mm512_srli_epi64(x, 51), c51);
        const __m512i qh = _mm512_madd52hi_epu64(z, xp, R);
        const __m512i r  = _mm512_and_si512(_mm512_madd52lo_epu64(xp, qh, negQ), mask52);
        return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ));
    }
};

// IFMA52 (beta = 52): every multiplicand below 2^52
struct ArithIFMA52 {
    __m512i vQ, twoQ, R, negQ, mask52;
    explicit ArithIFMA52(const NttData& d)
        : vQ(bcast(d.Q)), twoQ(bcast(2*d.Q)), R(bcast(d.barrett)), negQ(bcast((uint64_t(1) << 52) - d.Q)),
          mask52(bcast((uint64_t(1) << 52) - 1)) {}
    // w y mod Q in [0, 2Q) for y < 2^52 (Shoup, wp = floor(w 2^52 / Q))
    __m512i mulmod(__m512i y, __m512i w, __m512i wp) const {
        const __m512i z  = _mm512_setzero_si512();
        const __m512i qh = _mm512_madd52hi_epu64(z, wp, y);
        const __m512i t  = _mm512_madd52lo_epu64(z, w, y);
        return _mm512_and_si512(_mm512_madd52lo_epu64(t, qh, negQ), mask52);
    }
    // x - floor(x R / 2^52) Q in [0, 2Q) for x < 2^52 (Barrett, R = floor(2^52 / Q))
    __m512i reduce2(__m512i x) const {
        const __m512i qh = _mm512_madd52hi_epu64(_mm512_setzero_si512(), x, R);
        return _mm512_and_si512(_mm512_madd52lo_epu64(x, qh, negQ), mask52);
    }
    __m512i reduce(__m512i x) const { const __m512i r = reduce2(x); return _mm512_min_epu64(r, _mm512_sub_epi64(r, vQ)); }
};

#endif  // KERN_IFMA

//---------------------------
//   AccNtt<Arith>: the negacyclic NTT of the accumulator ring (N = 1024) on HEXL's tables
//   (design_kernels 4). Same network as HEXL: forward Cooley-Tukey with twiddle W[m + i] for
//   group i of the stage with m groups (natural -> bit-reversed order), inverse Gentleman-Sande
//   with consecutive twiddles per stage and N^-1 folded into the last stage (bit-reversed ->
//   natural); with canonical outputs it is therefore bit-identical to HEXL ComputeForward /
//   ComputeInverse(., ., 1, 1) (Lemmas U, M, S).
//---------------------------

// lane permutations of a block of 16 values held in two vectors v0 (values 0..7), v1 (8..15):
// x / y gather the X and Y operands of the stage with butterfly distance T, a / b put them back
template <int T> struct Perm;
template <> struct Perm<4> {
    static __m512i x() { return _mm512_setr_epi64(0, 1, 2, 3, 8, 9, 10, 11); }
    static __m512i y() { return _mm512_setr_epi64(4, 5, 6, 7, 12, 13, 14, 15); }
    static __m512i a() { return x(); }
    static __m512i b() { return y(); }
};
template <> struct Perm<2> {
    static __m512i x() { return _mm512_setr_epi64(0, 1, 4, 5, 8, 9, 12, 13); }
    static __m512i y() { return _mm512_setr_epi64(2, 3, 6, 7, 10, 11, 14, 15); }
    static __m512i a() { return _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11); }
    static __m512i b() { return _mm512_setr_epi64(4, 5, 12, 13, 6, 7, 14, 15); }
};
template <> struct Perm<1> {
    static __m512i x() { return _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14); }
    static __m512i y() { return _mm512_setr_epi64(1, 3, 5, 7, 9, 11, 13, 15); }
    static __m512i a() { return _mm512_setr_epi64(0, 8, 1, 9, 2, 10, 3, 11); }
    static __m512i b() { return _mm512_setr_epi64(4, 12, 5, 13, 6, 14, 7, 15); }
};

// forward butterfly without correction: (X, Y) -> (X + T, X + 2Q - T), T = W Y mod Q in [0, 2Q)
template <class A>
inline void fwd_bfly(const A& ar, __m512i& X, __m512i& Y, __m512i w, __m512i wp)
{
    const __m512i T = ar.mulmod(Y, w, wp);
    Y = _mm512_add_epi64(X, _mm512_sub_epi64(ar.twoQ, T));
    X = _mm512_add_epi64(X, T);
}

// forward stage t = 4, 2 or 1 over the whole row (64 blocks of 16 values), twiddles lane-expanded;
// the t = 1 stage (the last) applies the output mode
template <class A, bool AL, int T, int MODE>
inline void fwd_small(const A& ar, uint64_t* a, const uint64_t* w, const uint64_t* wp)
{
    const __m512i ix = Perm<T>::x(), iy = Perm<T>::y(), ia = Perm<T>::a(), ib = Perm<T>::b();
    for( std::size_t k=0; k<kN/16; k++ ) {
        const __m512i v0 = load<AL>(a + 16*k), v1 = load<AL>(a + 16*k + 8);
        __m512i X = _mm512_permutex2var_epi64(v0, ix, v1), Y = _mm512_permutex2var_epi64(v0, iy, v1);
        fwd_bfly(ar, X, Y, _mm512_load_si512(w + 8*k), _mm512_load_si512(wp + 8*k));
        if constexpr( MODE==0 )      { X = ar.reduce(X);  Y = ar.reduce(Y); }    // CANON: [0, Q)
        else if constexpr( MODE==1 ) { X = ar.reduce2(X); Y = ar.reduce2(Y); }   // TWO_Q: [0, 2Q)
        store<AL>(a + 16*k, _mm512_permutex2var_epi64(X, ia, Y));
        store<AL>(a + 16*k + 8, _mm512_permutex2var_epi64(X, ib, Y));
    }
}

// Forward NTT, canonical input; MODE 0 / 1 / 2 = CANON / TWO_Q / RAW output. The values after
// stage s stay below (1 + 2s) Q: multiplicands below 19 Q, raw outputs below 21 Q (the
// dispatcher checked 19 Q < 2^beta and 21 Q < 2^beta). out may be in.
template <class A, bool AL, int MODE>
void ntt_fwd(const NttData& d, uint64_t* out, const uint64_t* in)
{
    const A ar(d);   // a local copy keeps the constants in registers
    // stages t = N/2 .. 8: m groups of t butterflies, the group's twiddle broadcast; the first
    // stage reads the input, every later one works in place on out
    std::size_t t = kN/2;
    for( std::size_t m=1; t>=8; m<<=1, t>>=1 ) {
        const uint64_t* src = (m==1) ? in : out;
        for( std::size_t i=0; i<m; i++ ) {
            const __m512i w = bcast(d.W[m+i]), wp = bcast(d.Wp[m+i]);
            const uint64_t* xs = src + 2*i*t;
            uint64_t* xd = out + 2*i*t;
            for( std::size_t j=0; j<t; j+=8 ) {
                __m512i X = load<AL>(xs + j), Y = load<AL>(xs + t + j);
                fwd_bfly(ar, X, Y, w, wp);
                store<AL>(xd + j, X);
                store<AL>(xd + t + j, Y);
            }
        }
    }
    fwd_small<A, AL, 4, 2>(ar, out, d.W4, d.Wp4);
    fwd_small<A, AL, 2, 2>(ar, out, d.W2, d.Wp2);
    fwd_small<A, AL, 1, MODE>(ar, out, d.W1, d.Wp1);
}

// inverse butterfly: (X, Y) -> (X + Y, W (X - Y + c Q) mod Q); entering values below b Q with
// c >= b a power of two, so X - Y + c Q is in (0, 2 c Q); RED: the sum path back to [0, 2Q)
template <class A, bool RED>
inline void inv_bfly(const A& ar, __m512i& X, __m512i& Y, __m512i w, __m512i wp, __m512i cQ)
{
    const __m512i T = _mm512_sub_epi64(_mm512_add_epi64(X, cQ), Y);
    X = _mm512_add_epi64(X, Y);
    if constexpr( RED ) X = ar.reduce2(X);
    Y = ar.mulmod(T, w, wp);
}

// inverse stage t = 1, 2 or 4 (s = 0, 1, 2) over the whole row; src = in for the first stage
template <class A, bool AL, bool RED, int T>
inline void inv_small(const A& ar, uint64_t* out, const uint64_t* src, const uint64_t* w, const uint64_t* wp, __m512i cQ)
{
    const __m512i ix = Perm<T>::x(), iy = Perm<T>::y(), ia = Perm<T>::a(), ib = Perm<T>::b();
    for( std::size_t k=0; k<kN/16; k++ ) {
        const __m512i v0 = load<AL>(src + 16*k), v1 = load<AL>(src + 16*k + 8);
        __m512i X = _mm512_permutex2var_epi64(v0, ix, v1), Y = _mm512_permutex2var_epi64(v0, iy, v1);
        inv_bfly<A, RED>(ar, X, Y, _mm512_load_si512(w + 8*k), _mm512_load_si512(wp + 8*k), cQ);
        store<AL>(out + 16*k, _mm512_permutex2var_epi64(X, ia, Y));
        store<AL>(out + 16*k + 8, _mm512_permutex2var_epi64(X, ib, Y));
    }
}

template <class A, bool AL, int T>
inline void inv_small_stage(const A& ar, const NttData& d, unsigned s, uint64_t* out, const uint64_t* src,
                            const uint64_t* w, const uint64_t* wp)
{
    const __m512i cQ = bcast(d.inv_cq[s]);
    if( (d.inv_reduce >> s) & 1u ) inv_small<A, AL, true, T>(ar, out, src, w, wp, cQ);
    else                           inv_small<A, AL, false, T>(ar, out, src, w, wp, cQ);
}

// inverse stage with m groups of t >= 8 butterflies (s = 3 .. 8), the group's twiddle broadcast
template <class A, bool AL, bool RED>
inline void inv_wide(const A& ar, uint64_t* out, std::size_t t, std::size_t m, const uint64_t* w, const uint64_t* wp, __m512i cQ)
{
    for( std::size_t i=0; i<m; i++ ) {
        const __m512i vw = bcast(w[i]), vwp = bcast(wp[i]);
        uint64_t* x = out + 2*i*t;
        for( std::size_t j=0; j<t; j+=8 ) {
            __m512i X = load<AL>(x + j), Y = load<AL>(x + t + j);
            inv_bfly<A, RED>(ar, X, Y, vw, vwp, cQ);
            store<AL>(x + j, X);
            store<AL>(x + t + j, Y);
        }
    }
}

// Inverse NTT, canonical input, canonical output. The sum path doubles per stage (no correction)
// except after the stages the dispatcher's planner marked in inv_reduce (U32 only: where the next
// stage would break 2 c Q < 2^beta or 2 b Q < 2^beta). The last stage folds N^-1 (sum) and
// W_last N^-1 (difference) in, as HEXL does, and subtracts Q once. out may be in.
template <class A, bool AL>
void ntt_inv(const NttData& d, uint64_t* out, const uint64_t* in)
{
    const A ar(d);
    inv_small_stage<A, AL, 1>(ar, d, 0, out, in,  d.V1, d.Vp1);
    inv_small_stage<A, AL, 2>(ar, d, 1, out, out, d.V2, d.Vp2);
    inv_small_stage<A, AL, 4>(ar, d, 2, out, out, d.V4, d.Vp4);
    std::size_t idx = 1 + kN/2 + kN/4 + kN/8;
    unsigned s = 3;
    for( std::size_t t=8, m=kN/16; m>1; t<<=1, m>>=1, s++ ) {
        const __m512i cQ = bcast(d.inv_cq[s]);
        if( (d.inv_reduce >> s) & 1u ) inv_wide<A, AL, true>(ar, out, t, m, d.V + idx, d.Vp + idx, cQ);
        else                           inv_wide<A, AL, false>(ar, out, t, m, d.V + idx, d.Vp + idx, cQ);
        idx += m;
    }
    const __m512i cQ = bcast(d.inv_cq[kNttStages-1]);
    const __m512i vn = bcast(d.ninv), vnp = bcast(d.ninv_p), vw = bcast(d.nw), vwp = bcast(d.nw_p);
    uint64_t* x = out;
    uint64_t* y = out + kN/2;
    for( std::size_t j=0; j<kN/2; j+=8 ) {
        const __m512i X = load<AL>(x + j), Y = load<AL>(y + j);
        const __m512i T = _mm512_sub_epi64(_mm512_add_epi64(X, cQ), Y);
        __m512i u = ar.mulmod(_mm512_add_epi64(X, Y), vn, vnp);
        __m512i v = ar.mulmod(T, vw, vwp);
        u = _mm512_min_epu64(u, _mm512_sub_epi64(u, ar.vQ));
        v = _mm512_min_epu64(v, _mm512_sub_epi64(v, ar.vQ));
        store<AL>(x + j, u);
        store<AL>(y + j, v);
    }
}

// the exported entry points: aligned loads and stores when both rows are 64-byte aligned
inline bool aligned64(const void* a, const void* b) {
    return ((reinterpret_cast<std::uintptr_t>(a) | reinterpret_cast<std::uintptr_t>(b)) & 63u)==0;
}

template <class A>
void fwd_entry(const NttData* d, uint64_t* out, const uint64_t* in, FwdMode mode)
{
    if( aligned64(out, in) ) {
        if( mode==FwdMode::CANON )      ntt_fwd<A, true, 0>(*d, out, in);
        else if( mode==FwdMode::TWO_Q ) ntt_fwd<A, true, 1>(*d, out, in);
        else                            ntt_fwd<A, true, 2>(*d, out, in);
    } else {
        if( mode==FwdMode::CANON )      ntt_fwd<A, false, 0>(*d, out, in);
        else if( mode==FwdMode::TWO_Q ) ntt_fwd<A, false, 1>(*d, out, in);
        else                            ntt_fwd<A, false, 2>(*d, out, in);
    }
}

template <class A>
void inv_entry(const NttData* d, uint64_t* out, const uint64_t* in)
{
    if( aligned64(out, in) ) ntt_inv<A, true>(*d, out, in);
    else                     ntt_inv<A, false>(*d, out, in);
}

#endif  // KERN_AVX512

}  // namespace
}  // namespace KERN_NS
}  // namespace kern

#endif

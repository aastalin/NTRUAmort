#ifndef KERNELS_IMPL_H_
#define KERNELS_IMPL_H_

//---------------------------------------------------------------------------
//   R4-2: the kernel templates (design_kernels 3, 4, 5): the reductions, the
//   NTT engine, and (R4-2b) the blocks of the multiply-accumulate
//
//   Included ONLY by the kernel translation units src/kernels/scalar.cpp,
//   avx512.cpp, ifma.cpp and ifma_u32.cpp, each after defining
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


//---------------------------
//   R4-2b: the blocks of the multiply-accumulate (design_kernels 5; plan 3.6; the contract and the
//   modes: include/kernels/abi.h). Exactness (design_kernels 3): every product is exact for the MAC
//   arithmetic and every sum stays below the reduction's input bound (the plan checked both,
//   include/kernels/Bounds.h), so a reduced output is the canonical residue of the same sum of
//   products as the reference body's: the same value (Lemma U), whatever the order of the sums.
//   In-place rule: each slot vector's loads all come before its stores; wrapped sources read the
//   digit rows lane-reversed (aut(c) is the reversal of the slots: NttTables::aut_is_reversal) and
//   row 0 from the copies the block makes first.
//---------------------------

// one lane per slot: the scalar TU (no AVX-512)
struct LaneS {
    typedef uint64_t V;
    static constexpr std::size_t kLanes = 1;
    template <bool AL> static V ld(const uint64_t* p) { return *p; }
    template <bool AL> static void st(uint64_t* p, V v) { *p = v; }
    template <bool AL> static V ld_rev(const uint64_t* p) { return *p; }   // the caller passes the mirrored slot
    template <bool AL> static V ld_key(const uint32_t* p) { return *p; }
    static V ldu_key(const uint64_t* p) { return *p; }
    static V zero() { return 0; }
    static V add(V a, V b) { return a + b; }
    static V sub(V a, V b) { return a - b; }
    static V set1(uint64_t x) { return x; }
    // the mode-dependent rows of a block (abi.h): a load or store that the mask switches off
    typedef bool Mask;
    static Mask mask(bool on) { return on; }
    static V ld_mask(Mask m, const uint64_t* p) { return m ? *p : 0; }
    static void st_mask(uint64_t* p, Mask m, V v) { if( m ) *p = v; }
    static V add_mask(V a, Mask m, V b) { return m ? a + b : a; }
};

// the scalar MAC: helper::mul_u32's products (operands below 2^32) and the scalar reduction (x < 2^62)
struct MacScalar {
    typedef LaneS O;
    RedScalar red;
    explicit MacScalar(const RedData& r) : red(r) {}
    static uint64_t mac(uint64_t acc, uint64_t a, uint64_t b) {
        return acc + static_cast<uint64_t>(static_cast<uint32_t>(a))*static_cast<uint32_t>(b);
    }
    static void fence(uint64_t&) {}   // R4-3b: see MacU32::fence
    uint64_t reduce(uint64_t x) const { return red(x); }
};

#if KERN_AVX512

// 8 lanes of 64 bits per slot vector
struct LaneZ {
    typedef __m512i V;
    static constexpr std::size_t kLanes = 8;
    template <bool AL> static V ld(const uint64_t* p) { return load<AL>(p); }
    template <bool AL> static void st(uint64_t* p, V v) { store<AL>(p, v); }
    // the 8 slots at p in reverse lane order: with the slot vector mirrored by the caller, slot k of
    // aut(c) = slot N-1-k of c (vpermq)
    template <bool AL> static V ld_rev(const uint64_t* p) {
        return _mm512_permutexvar_epi64(_mm512_setr_epi64(7, 6, 5, 4, 3, 2, 1, 0), load<AL>(p));
    }
    // 8 u32 panel words widened to 64-bit lanes (vpmovzxdq); a chunk of 8 words is 32 bytes, so a
    // 64-byte aligned panel gives 32-byte aligned chunks
    template <bool AL> static V ld_key(const uint32_t* p) {
        if constexpr( AL ) return _mm512_cvtepu32_epi64(_mm256_load_si256(reinterpret_cast<const __m256i*>(p)));
        else               return _mm512_cvtepu32_epi64(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)));
    }
    // a RowsU64 key row (a Poly row: never assumed aligned)
    static V ldu_key(const uint64_t* p) { return _mm512_loadu_si512(p); }
    static V zero() { return _mm512_setzero_si512(); }
    static V add(V a, V b) { return _mm512_add_epi64(a, b); }
    static V sub(V a, V b) { return _mm512_sub_epi64(a, b); }
    static V set1(uint64_t x) { return bcast(x); }
    // the mode-dependent rows of a block (abi.h: carry in, head, head_out, tail, the first K-1 outputs):
    // masked loads and stores, all lanes or none, so that one body serves every mode without a branch
    // (a run-time branch made GCC merge the paths through stack slots). A masked-off lane is never
    // accessed (fault suppression); the unaligned forms take any address, aligned rows at full speed.
    typedef __mmask8 Mask;
    static Mask mask(bool on) { return on ? __mmask8(0xFF) : __mmask8(0); }
    static V ld_mask(Mask m, const uint64_t* p) { return _mm512_maskz_loadu_epi64(m, p); }
    static void st_mask(uint64_t* p, Mask m, V v) { _mm512_mask_storeu_epi64(p, m, v); }
    static V add_mask(V a, Mask m, V b) { return _mm512_mask_add_epi64(a, m, a, b); }
};

// U32: vpmuludq multiplies the low 32 bits of each lane (operands below 2^32), vpaddq accumulates;
// R: the TU's reduction (avx512: DoubleMullo, x < 2^62; ifma: Split52, x < 2^63)
template <class R>
struct MacU32 {
    typedef LaneZ O;
    R red;
    explicit MacU32(const RedData& r) : red(r) {}
    static __m512i mac(__m512i acc, __m512i a, __m512i b) { return _mm512_add_epi64(acc, _mm512_mul_epu32(a, b)); }
    // R4-3b: an empty asm on a sum ends GCC's reassociation of the vpaddq chains there: in the K = 8 key-major loop
    // GCC would otherwise compute the products of many (v, d) first and add them later in a balanced tree, keeping
    // the products live (272-418 zmm stack accesses per K = 8 body at D = 3, 4); the IFMA52 accumulate (vpmadd52luq)
    // and the scalar products need none
    static void fence(__m512i& v) { asm("" : "+v"(v)); }
    __m512i reduce(__m512i x) const { return red(x); }
};

#if KERN_IFMA
// IFMA52: vpmadd52luq adds the low 52 bits of the product of the lanes' low 52 bits: exact when
// every product is below 2^52 and the 64-bit sum does not wrap; Split52 reduces sums below 2^63
struct MacIFMA52 {
    typedef LaneZ O;
    RedSplit52 red;
    explicit MacIFMA52(const RedData& r) : red(r) {}
    static __m512i mac(__m512i acc, __m512i a, __m512i b) { return _mm512_madd52lo_epu64(acc, a, b); }
    static void fence(__m512i&) {}   // R4-3b: see MacU32::fence
    __m512i reduce(__m512i x) const { return red(x); }
};
#endif

#endif  // KERN_AVX512

// a row copy (the LAST / LAST_TAIL blocks' copies of row 0 of the wrapped sources)
template <class O, bool AL>
inline void copy_row(uint64_t* dst, const uint64_t* src)
{
    for( std::size_t k=0; k<kN; k+=O::kLanes ) O::template st<AL>(dst + k, O::template ld<AL>(src + k));
}

inline std::uintptr_t addr(const void* p) { return reinterpret_cast<std::uintptr_t>(p); }

// the panel words of slot vector k0 (its first slot): chunk k0/8 of `words` u32 per slot vector,
// lane k0 % 8 (0 for 8 lanes)
inline const uint32_t* panel_at(const uint32_t* panel, std::size_t words, std::size_t k0)
{
    return panel + (k0 >> 3)*words + (k0 & 7);
}

// for d in [0, D) with f(d): fully unrolled for a compile-time D, a plain loop for the generic body
// (D = 0: n = the runtime D)
template <unsigned D, class F>
inline void for_d(std::size_t n, F&& f)
{
    if constexpr( D!=0 ) {
#pragma GCC unroll 16
        for( std::size_t d=0; d<D; d++ ) f(d);
    } else {
#pragma GCC unroll 1
        for( std::size_t d=0; d<n; d++ ) f(d);
    }
}

//---------------------------
//   scatter_block: the layers m >= 1 (K one-hot keys: 4 for 2-bit layers, 8 for Stack A's 3-bit layers,
//   R4-3b; abi.h ScatterArgs)
//   D = 0: the generic body (runtime D = A.D). Per slot vector: outputs o[0..S+K-2] in registers
//   (with a wrap: o[0..S-1] and the wrapped terms w[0..K-2]); source s adds its K pairs (s, v):
//   o[s + v] += sum_d a[s][d] key[v][d], or, for a pair that wraps (LAST / LAST_TAIL and
//   s + v >= S), w[s + v - S] += sum_d aut(a[s][d]) merged[v][d]. DER: key 0 is not stored,
//   p_0 = a[s][0] + kc - (p_1 + ... + p_{K-1}) (p_v of a wrapped pair included: the derivation
//   needs it, as in the reference body).
//   One body per (arithmetic, alignment, S, K, D, derived, wrap, exact); the mode's FIRST bit and LAST
//   versus LAST_TAIL are run-time flags of the body, applied with masked loads and stores (no branch),
//   so that the table's mode entries share it (compile time and code size). Loop order: source-major
//   (per source s its D operand rows, each times the K keys); the K = 8 MIDDLE shape runs key-major
//   (per row d the S operands, each key widened once for all of them: register pressure, R4-3b).
//---------------------------

// S sources, K keys (K = 4: S = kBlockS = 4; K = 8, Stack A's 3-bit layers: S = kBlockS8 = 8, critique F5,
// S >= K - 1). EXACT: row 0 of a source is the source itself (an exact gadget, P0-A folding), overwritten in
// place by its output, so the wrapped sources' row 0 is copied first and DER may be used; an approximate
// gadget (APPROX_ACC, Stack A) has only digit rows (EXACT = false: no copy, every row read lane-reversed in
// place, no DER).
template <class M, bool AL, unsigned S, unsigned K, unsigned D, bool DER, bool WRAP, bool EXACT>
__attribute__((noinline)) void scatter_body(const ScatterArgs& A, const RedData& rd, unsigned mode)
{
    typedef typename M::O O;
    typedef typename O::V V;
    static_assert(EXACT || !DER, "K_0 is derived only for an exact gadget (<g^-1(c), g> = c)");
    constexpr unsigned K1 = K - 1;
    constexpr unsigned NO = WRAP ? S : S + K1;   // outputs held in registers
    constexpr unsigned KS = DER ? K - 1 : K;     // stored one-hot keys
    constexpr unsigned W0 = S - K1;              // the first source with a wrapped pair
    constexpr bool KM = K==8 && !WRAP && !DER;   // R4-3b: key-major order (below)
    static_assert(K>=2 && S>=K1, "a block holds at least K-1 sources (critique F5): every wrap is in the last block");
    const bool first = (mode & FIRST)!=0;
    const bool last = WRAP && (mode & LAST)!=0;  // else LAST_TAIL (with WRAP)
    const std::size_t Dn = D ? D : A.D;
    const M ar(rd);
    const V kc = O::set1(DER ? A.kc : 0);
    const std::size_t c1 = KS*Dn*8, cm = K1*Dn*8;    // u32 words per slot vector: one-hot and merged panels
    // the mode's rows (masked loads and stores; a switched-off one points at a row of the block, untouched)
    uint64_t* const dummy = A.outs[S-1];
    const typename O::Mask m_cin = O::mask(!first), m_low = O::mask(!first || last), m_head = O::mask(first && !last),
                           m_fl = O::mask(first && last), m_hout = O::mask(last && !first), m_tail = O::mask(WRAP && !last);
    const uint64_t* cin[K1];
    uint64_t *hst[K1], *lo[K1], *hout[K1], *tl[K1];   // the mode's rows (dummy where the mode has none)
    for( unsigned t=0; t<K1; t++ ) {
        cin[t]  = first ? dummy : A.carry_in[t];
        hst[t]  = (first && !last) ? A.head[t] : dummy;
        lo[t]   = (!first || last) ? A.outs[t] : dummy;
        hout[t] = (last && !first) ? A.head_out[t] : dummy;
        tl[t]   = (WRAP && !last) ? A.tail[t] : dummy;
    }
    const uint64_t* hin[K1];
    for( unsigned t=0; t<K1; t++ ) hin[t] = (last && !first) ? A.head[t] : dummy;
    if constexpr( WRAP && EXACT ) {
        for( unsigned s=W0; s<S; s++ ) copy_row<O, AL>(A.row0[s - W0], A.a[s*Dn]);
    }
    for( std::size_t k0=0; k0<kN; k0+=O::kLanes ) {
        const std::size_t kr = kN - O::kLanes - k0;   // the mirrored slot vector
        const uint32_t* pk = panel_at(A.panel, c1, k0);
        V o[NO], w[K1], h[K1];
#pragma GCC unroll 16
        for( unsigned t=0; t<NO; t++ ) o[t] = t<K1 ? O::ld_mask(m_cin, cin[t] + k0) : O::zero();
#pragma GCC unroll 16
        for( unsigned u=0; u<K1; u++ ) w[u] = O::zero();
        if constexpr( WRAP ) {
#pragma GCC unroll 16
            for( unsigned u=0; u<K1; u++ ) h[u] = O::ld_mask(m_hout, hin[u] + k0);
        }
        if constexpr( KM ) {
            // R4-3b, key-major order (K = 8, the MIDDLE shape; critique_feasibility 4.1-4.2): per digit row d the S
            // operand vectors are loaded once, then each (v, d) key is widened once (one vpmovzxdq) and multiplied into
            // the S outputs it feeds. Live: the S + K - 1 = 15 outputs, the S = 8 operands of row d, one key and the
            // reduction's constants, within the 32 zmm registers. In the source-major order below (S3b's, kept for
            // K = 4 and the wrap shape) GCC keeps the K D widened keys live across the S sources (24 / 32 of them at
            // D = 3 / 4 for K = 8) and spills them. Same products and sums, exact: the same outputs and carries.
            for_d<D>(Dn, [&](std::size_t d) {
                V x[S];
#pragma GCC unroll 16
                for( unsigned s=0; s<S; s++ ) x[s] = O::template ld<AL>(A.a[s*Dn + d] + k0);
#pragma GCC unroll 16
                for( unsigned v=0; v<K; v++ ) {
                    const V kv = O::template ld_key<AL>(pk + (v*Dn + d)*8);
#pragma GCC unroll 16
                    for( unsigned s=0; s<S; s++ ) {
                        o[s+v] = ar.mac(o[s+v], x[s], kv);
                        M::fence(o[s+v]);
                    }
                }
            });
        } else {
#pragma GCC unroll 16
            for( unsigned s=0; s<S; s++ ) {
                const uint64_t* const* as = A.a + s*Dn;
                if constexpr( DER ) {
                    V p[K];
#pragma GCC unroll 16
                    for( unsigned v=1; v<K; v++ ) p[v] = O::zero();
                    for_d<D>(Dn, [&](std::size_t d) {
                        const V x = O::template ld<AL>(as[d] + k0);
#pragma GCC unroll 16
                        for( unsigned v=1; v<K; v++ ) p[v] = ar.mac(p[v], x, O::template ld_key<AL>(pk + ((v-1)*Dn + d)*8));
                    });
                    V sum = p[1];
#pragma GCC unroll 16
                    for( unsigned v=2; v<K; v++ ) sum = O::add(sum, p[v]);
                    p[0] = O::sub(O::add(O::template ld<AL>(as[0] + k0), kc), sum);
#pragma GCC unroll 16
                    for( unsigned v=0; v<K; v++ ) {
                        if( !WRAP || s+v<S ) o[s+v] = O::add(o[s+v], p[v]);
                    }
                } else {
                    for_d<D>(Dn, [&](std::size_t d) {
                        const V x = O::template ld<AL>(as[d] + k0);
#pragma GCC unroll 16
                        for( unsigned v=0; v<K; v++ ) {
                            if( !WRAP || s+v<S ) o[s+v] = ar.mac(o[s+v], x, O::template ld_key<AL>(pk + (v*Dn + d)*8));
                        }
                    });
                }
                if constexpr( WRAP ) {
                    if( s>=W0 ) {
                        // the pairs v = S-s .. K-1 wrap: merged keys times the automorphism of source s
                        const uint32_t* pm = panel_at(A.merged, cm, k0);
                        for_d<D>(Dn, [&](std::size_t d) {
                            const V x = O::template ld_rev<AL>((d || !EXACT ? as[d] : A.row0[s - W0]) + kr);
#pragma GCC unroll 16
                            for( unsigned v=S-s; v<K; v++ ) w[s+v-S] = ar.mac(w[s+v-S], x, O::template ld_key<AL>(pm + ((v-1)*Dn + d)*8));
                        });
                    }
                }
            }
        }
        // stores: every load of this slot vector is above. Outputs 0..K-2: FIRST|MIDDLE and FIRST|LAST_TAIL
        // store them unreduced into the head; FIRST|LAST (M = S) completes them with the wrapped terms here
        if constexpr( WRAP ) {
#pragma GCC unroll 16
            for( unsigned t=0; t<K1; t++ ) o[t] = O::add_mask(o[t], m_fl, w[t]);
        }
#pragma GCC unroll 16
        for( unsigned t=0; t<K1; t++ ) {
            O::st_mask(hst[t] + k0, m_head, o[t]);
            O::st_mask(lo[t] + k0, m_low, ar.reduce(o[t]));
        }
#pragma GCC unroll 16
        for( unsigned t=K1; t<S; t++ ) O::template st<AL>(A.outs[t] + k0, ar.reduce(o[t]));
        if constexpr( !WRAP ) {
#pragma GCC unroll 16
            for( unsigned t=S; t<S+K1; t++ ) O::template st<AL>(A.carry_out[t-S] + k0, o[t]);
        } else {
            // LAST: the head outputs complete (reduced into head_out); LAST_TAIL: the wrapped terms are the tail
#pragma GCC unroll 16
            for( unsigned u=0; u<K1; u++ ) {
                O::st_mask(hout[u] + k0, m_hout, ar.reduce(O::add(h[u], w[u])));
                O::st_mask(tl[u] + k0, m_tail, w[u]);
            }
        }
    }
}

// every row the scatter body loads or stores with an alignment-sensitive instruction in this mode
template <unsigned S, unsigned K, unsigned MODE, bool EXACT>
inline bool scatter_aligned(const ScatterArgs& A, std::size_t Dn)
{
    constexpr unsigned K1 = K - 1;
    constexpr bool kF = (MODE & FIRST)!=0, kW = (MODE & (LAST | LAST_TAIL))!=0, kL = (MODE & LAST)!=0, kT = (MODE & LAST_TAIL)!=0;
    std::uintptr_t m = addr(A.panel);
    for( std::size_t i=0; i<S*Dn; i++ ) m |= addr(A.a[i]);
    for( unsigned t=(kF && !kL ? K1 : 0); t<S; t++ ) m |= addr(A.outs[t]);
    for( unsigned t=0; t<K1; t++ ) {
        if( !kF ) m |= addr(A.carry_in[t]);
        if( !kW ) m |= addr(A.carry_out[t]);
        if( (kF && !kL) || (kL && !kF) ) m |= addr(A.head[t]);
        if( kL && !kF ) m |= addr(A.head_out[t]);
        if( kT ) m |= addr(A.tail[t]);
        if( kW && EXACT ) m |= addr(A.row0[t]);
    }
    if( kW ) m |= addr(A.merged);
    return (m & 63u)==0;
}

// The body a table entry runs: its own D for the blocks of the class's interior (FIRST|MIDDLE,
// MIDDLE: every block but one per class), the runtime-D body for the wrap shape (LAST, LAST_TAIL and
// their FIRST variants: one block per class or piece, at most 1 in 8 blocks of any layer of the
// presets, M >= 32) and for every D outside 2..8. Compile time and code size: about 80 bodies per
// MAC arithmetic instead of 200.
template <unsigned D, bool WRAP> constexpr unsigned body_d() { return WRAP ? 0 : D; }

// R4-3b: the D of the entries of a (K, exactness) table: S3b's K = 4 exact entries have their own D for
// every D = 2..8; the Stack A entries (K = 8, and the approximate gadgets' K = 4) only for D = 3 and 4,
// the digit rows of the documented configurations (A4 and ACC_DROP_BITS layers: 3, A5 and E4: 4); every
// other D slot holds the runtime-D entry (D = 0: correct, slower; S4_spec 3.N: compile time and code size)
template <unsigned K, bool EXACT> constexpr unsigned entry_d(unsigned D) { return ((K==4 && EXACT) || D==3 || D==4) ? D : 0; }

// the exported entry of a mode: the aligned body when every row is 64-byte aligned, else the generic
// unaligned one (one lane: no alignment to test)
template <class M, unsigned S, unsigned K, unsigned D, bool DER, unsigned MODE, bool EXACT = true>
void scatter_entry(const ScatterArgs* A, const RedData* r)
{
    constexpr bool kW = (MODE & (LAST | LAST_TAIL))!=0;
    constexpr unsigned BD = body_d<D, kW>();
    if constexpr( M::O::kLanes==1 ) {
        scatter_body<M, false, S, K, BD, DER, kW, EXACT>(*A, *r, MODE);
    } else {
        if( scatter_aligned<S, K, MODE, EXACT>(*A, D ? D : A->D) ) scatter_body<M, true, S, K, BD, DER, kW, EXACT>(*A, *r, MODE);
        else                                                        scatter_body<M, false, S, K, 0, DER, kW, EXACT>(*A, *r, MODE);
    }
}

//---------------------------
//   split_block: layer 0 (K = 2U one-hot keys, U output offsets; abi.h SplitArgs)
//   Per source: P_v = <a[s], key_v> reduced (DER: P_0 = c + (K-1) Q - P_1 - ... - P_{K-1}, reduced,
//   as derive_p0), then o[s + u] += m+_s P_{2u} + m-_s P_{2u+1}; a pair that wraps (LAST /
//   LAST_TAIL, s + u >= S) adds m-_s R_{2u} + m+_s R_{2u+1} to w[s + u - S], R_v = <aut(a[s]),
//   merged_v> reduced (the automorphism turns X^a into X^-a: the monomials swap). Modes as the
//   scatter block's, with U-1 carry / head / tail rows.
//---------------------------

// S sources (S >= U - 1), K = 2U keys; EXACT as in scatter_body (an approximate gadget: no copy, no DER)
template <class M, bool AL, unsigned S, unsigned K, unsigned D, bool DER, bool WRAP, bool EXACT>
__attribute__((noinline)) void split_body(const SplitArgs& A, const RedData& rd, unsigned mode)
{
    typedef typename M::O O;
    typedef typename O::V V;
    static_assert(EXACT || !DER, "K_0 is derived only for an exact gadget");
    constexpr unsigned U = K/2, U1 = U - 1;
    constexpr unsigned NO = WRAP ? S : S + U1;
    constexpr unsigned KS = DER ? K - 1 : K;
    constexpr unsigned KM = K - 2;               // merged keys v = 2..K-1
    constexpr unsigned W0 = S - U1;
    constexpr unsigned V0 = DER ? 1 : 0;         // the first stored one-hot key
    static_assert(K>=4 && K % 2==0 && S>=U1, "the first layer has K = 2U >= 4 keys and S >= U-1");
    const bool first = (mode & FIRST)!=0;
    const bool last = WRAP && (mode & LAST)!=0;
    const std::size_t Dn = D ? D : A.D;
    const M ar(rd);
    const V qd = O::set1(DER ? (K - 1)*rd.Q : 0);
    const std::size_t c1 = KS*Dn*8, cm = KM*Dn*8;
    // the mode's rows, as in scatter_body (masked loads and stores)
    uint64_t* const dummy = A.outs[S-1];
    const typename O::Mask m_cin = O::mask(!first), m_low = O::mask(!first || last), m_head = O::mask(first && !last),
                           m_fl = O::mask(first && last), m_hout = O::mask(last && !first), m_tail = O::mask(WRAP && !last);
    const uint64_t* cin[U1 ? U1 : 1];
    const uint64_t* hin[U1 ? U1 : 1];
    uint64_t *hst[U1 ? U1 : 1], *lo[U1 ? U1 : 1], *hout[U1 ? U1 : 1], *tl[U1 ? U1 : 1];
    for( unsigned t=0; t<U1; t++ ) {
        cin[t]  = first ? dummy : A.carry_in[t];
        hin[t]  = (last && !first) ? A.head[t] : dummy;
        hst[t]  = (first && !last) ? A.head[t] : dummy;
        lo[t]   = (!first || last) ? A.outs[t] : dummy;
        hout[t] = (last && !first) ? A.head_out[t] : dummy;
        tl[t]   = (WRAP && !last) ? A.tail[t] : dummy;
    }
    if constexpr( WRAP && EXACT ) {
        for( unsigned s=W0; s<S; s++ ) copy_row<O, AL>(A.row0[s - W0], A.a[s*Dn]);
    }
    for( std::size_t k0=0; k0<kN; k0+=O::kLanes ) {
        const std::size_t kr = kN - O::kLanes - k0;
        const uint32_t* pk = panel_at(A.panel, c1, k0);
        V o[NO], w[U1 ? U1 : 1], h[U1 ? U1 : 1];
#pragma GCC unroll 16
        for( unsigned t=0; t<NO; t++ ) o[t] = t<U1 ? O::ld_mask(m_cin, cin[t] + k0) : O::zero();
#pragma GCC unroll 16
        for( unsigned u=0; u<U1; u++ ) w[u] = O::zero();
        if constexpr( WRAP ) {
#pragma GCC unroll 16
            for( unsigned u=0; u<U1; u++ ) h[u] = O::ld_mask(m_hout, hin[u] + k0);
        }
#pragma GCC unroll 16
        for( unsigned s=0; s<S; s++ ) {
            const uint64_t* const* as = A.a + s*Dn;
            V P[K];
#pragma GCC unroll 16
            for( unsigned v=V0; v<K; v++ ) P[v] = O::zero();
            for_d<D>(Dn, [&](std::size_t d) {
                const V x = O::template ld<AL>(as[d] + k0);
#pragma GCC unroll 16
                for( unsigned v=V0; v<K; v++ ) P[v] = ar.mac(P[v], x, O::template ld_key<AL>(pk + ((v - V0)*Dn + d)*8));
            });
#pragma GCC unroll 16
            for( unsigned v=V0; v<K; v++ ) P[v] = ar.reduce(P[v]);
            if constexpr( DER ) {
                V sum = P[1];
#pragma GCC unroll 16
                for( unsigned v=2; v<K; v++ ) sum = O::add(sum, P[v]);
                P[0] = ar.reduce(O::sub(O::add(O::template ld<AL>(as[0] + k0), qd), sum));
            }
            const V mp = O::template ld<AL>(A.mono_pos[s] + k0), mn = O::template ld<AL>(A.mono_neg[s] + k0);
#pragma GCC unroll 16
            for( unsigned u=0; u<U; u++ ) {
                if( !WRAP || s+u<S ) o[s+u] = ar.mac(ar.mac(o[s+u], mp, P[2*u]), mn, P[2*u+1]);
            }
            if constexpr( WRAP ) {
                if( s>=W0 ) {
                    // offsets u = S-s .. U-1 wrap: R_v = <aut(a[s]), merged_v>, v = 2u, 2u+1
                    const uint32_t* pm = panel_at(A.merged, cm, k0);
                    V R[K];
#pragma GCC unroll 16
                    for( unsigned v=2; v<K; v++ ) R[v] = O::zero();
                    for_d<D>(Dn, [&](std::size_t d) {
                        const V x = O::template ld_rev<AL>((d || !EXACT ? as[d] : A.row0[s - W0]) + kr);
#pragma GCC unroll 16
                        for( unsigned v=2*(S-s); v<K; v++ ) R[v] = ar.mac(R[v], x, O::template ld_key<AL>(pm + ((v-2)*Dn + d)*8));
                    });
#pragma GCC unroll 16
                    for( unsigned u=S-s; u<U; u++ ) {
                        w[s+u-S] = ar.mac(ar.mac(w[s+u-S], mn, ar.reduce(R[2*u])), mp, ar.reduce(R[2*u+1]));
                    }
                }
            }
        }
        if constexpr( WRAP ) {
#pragma GCC unroll 16
            for( unsigned t=0; t<U1; t++ ) o[t] = O::add_mask(o[t], m_fl, w[t]);
        }
#pragma GCC unroll 16
        for( unsigned t=0; t<U1; t++ ) {
            O::st_mask(hst[t] + k0, m_head, o[t]);
            O::st_mask(lo[t] + k0, m_low, ar.reduce(o[t]));
        }
#pragma GCC unroll 16
        for( unsigned t=U1; t<S; t++ ) O::template st<AL>(A.outs[t] + k0, ar.reduce(o[t]));
        if constexpr( !WRAP ) {
#pragma GCC unroll 16
            for( unsigned t=S; t<S+U1; t++ ) O::template st<AL>(A.carry_out[t-S] + k0, o[t]);
        } else {
#pragma GCC unroll 16
            for( unsigned u=0; u<U1; u++ ) {
                O::st_mask(hout[u] + k0, m_hout, ar.reduce(O::add(h[u], w[u])));
                O::st_mask(tl[u] + k0, m_tail, w[u]);
            }
        }
    }
}

template <unsigned S, unsigned K, unsigned MODE, bool EXACT>
inline bool split_aligned(const SplitArgs& A, std::size_t Dn)
{
    constexpr unsigned U1 = K/2 - 1;
    constexpr bool kF = (MODE & FIRST)!=0, kW = (MODE & (LAST | LAST_TAIL))!=0, kL = (MODE & LAST)!=0, kT = (MODE & LAST_TAIL)!=0;
    std::uintptr_t m = addr(A.panel);
    for( std::size_t i=0; i<S*Dn; i++ ) m |= addr(A.a[i]);
    for( unsigned s=0; s<S; s++ ) m |= addr(A.mono_pos[s]) | addr(A.mono_neg[s]);
    for( unsigned t=(kF && !kL ? U1 : 0); t<S; t++ ) m |= addr(A.outs[t]);
    for( unsigned t=0; t<U1; t++ ) {
        if( !kF ) m |= addr(A.carry_in[t]);
        if( !kW ) m |= addr(A.carry_out[t]);
        if( (kF && !kL) || (kL && !kF) ) m |= addr(A.head[t]);
        if( kL && !kF ) m |= addr(A.head_out[t]);
        if( kT ) m |= addr(A.tail[t]);
        if( kW && EXACT ) m |= addr(A.row0[t]);
    }
    if( kW ) m |= addr(A.merged);
    return (m & 63u)==0;
}

template <class M, unsigned S, unsigned K, unsigned D, bool DER, unsigned MODE, bool EXACT = true>
void split_entry(const SplitArgs* A, const RedData* r)
{
    constexpr bool kW = (MODE & (LAST | LAST_TAIL))!=0;
    constexpr unsigned BD = body_d<D, kW>();
    if constexpr( M::O::kLanes==1 ) {
        split_body<M, false, S, K, BD, DER, kW, EXACT>(*A, *r, MODE);
    } else {
        if( split_aligned<S, K, MODE, EXACT>(*A, D ? D : A->D) ) split_body<M, true, S, K, BD, DER, kW, EXACT>(*A, *r, MODE);
        else                                                      split_body<M, false, S, K, 0, DER, kW, EXACT>(*A, *r, MODE);
    }
}

//---------------------------
//   single_block: K = 1 (abi.h SingleArgs); one key of D rows (RowsU64) for S = 1..4 sources:
//   out[s] = (extra: 0, add[s], or x_s y_s) + sum_d a[s][d] key[d], reduced. All S sums are held
//   until every load of the slot vector is done (outs may alias any source's rows). The extra term
//   is a run-time flag of the body (one branch per slot vector).
//---------------------------

template <class M, bool AL, unsigned S, unsigned D>
__attribute__((noinline)) void single_body(const SingleArgs& A, const RedData& rd, int extra)
{
    typedef typename M::O O;
    typedef typename O::V V;
    const std::size_t Dn = D ? D : A.D;
    const M ar(rd);
    for( std::size_t k0=0; k0<kN; k0+=O::kLanes ) {
        V acc[S];
        if( extra==static_cast<int>(SingleExtra::ADD) ) {
#pragma GCC unroll 16
            for( unsigned s=0; s<S; s++ ) acc[s] = O::template ld<AL>(A.add[s] + k0);
        } else if( extra==static_cast<int>(SingleExtra::MUL) ) {
#pragma GCC unroll 16
            for( unsigned s=0; s<S; s++ ) acc[s] = ar.mac(O::zero(), O::template ld<AL>(A.mul_x[s] + k0), O::template ld<AL>(A.mul_y[s] + k0));
        } else {
#pragma GCC unroll 16
            for( unsigned s=0; s<S; s++ ) acc[s] = O::zero();
        }
        for_d<D>(Dn, [&](std::size_t d) {
            const V key = O::ldu_key(A.keys[d] + k0);
#pragma GCC unroll 16
            for( unsigned s=0; s<S; s++ ) acc[s] = ar.mac(acc[s], O::template ld<AL>(A.a[s*Dn + d] + k0), key);
        });
#pragma GCC unroll 16
        for( unsigned s=0; s<S; s++ ) O::template st<AL>(A.outs[s] + k0, ar.reduce(acc[s]));
    }
}

template <unsigned S, int EXTRA>
inline bool single_aligned(const SingleArgs& A, std::size_t Dn)
{
    std::uintptr_t m = 0;
    for( std::size_t i=0; i<S*Dn; i++ ) m |= addr(A.a[i]);
    for( unsigned s=0; s<S; s++ ) {
        m |= addr(A.outs[s]);
        if( EXTRA==1 ) m |= addr(A.add[s]);
        if( EXTRA==2 ) m |= addr(A.mul_x[s]) | addr(A.mul_y[s]);
    }
    return (m & 63u)==0;   // the key rows (RowsU64) are always read unaligned
}

// the exported entry: S = 4 runs the body of its own D; the remainders S = 1..3 (the sign step's
// skipped rows, the ends of row ranges: rare) the runtime-D body of their S, as every D outside 2..8
template <class M, unsigned S, unsigned D, int EXTRA>
void single_entry(const SingleArgs* A, const RedData* r)
{
    constexpr unsigned BD = S==kMaxBlockS ? D : 0;
    if constexpr( M::O::kLanes==1 ) {
        single_body<M, false, S, BD>(*A, *r, EXTRA);
    } else {
        if( single_aligned<S, EXTRA>(*A, D ? D : A->D) ) single_body<M, true, S, BD>(*A, *r, EXTRA);
        else                                              single_body<M, false, S, 0>(*A, *r, EXTRA);
    }
}

//---------------------------
//   The block table of one MAC arithmetic (abi.h BlockSet), built at compile time: a constant
//   (no code runs at start-up in a kernel TU)
//---------------------------

template <unsigned... I> struct Seq {};
typedef Seq<0, 1, 2, 3, 4, 5, 6, 7> DSlotSeq;        // the kDSlots D slots: D = 2..8, then the generic one
typedef Seq<0, 1, 2, 3, 4, 5> ModeSeq;               // the kBlockModes modes
typedef Seq<0, 1, 2, 3> SSeq;                        // S - 1 of the single blocks
static_assert(kDSlots==8 && kDGeneric==7 && kBlockModes==6 && kMaxBlockS==4, "the sequences above follow abi.h");

constexpr unsigned slot_d(unsigned i) { return i<kDGeneric ? kMinD + i : 0; }   // 0: the generic entry
constexpr unsigned slot_mode(unsigned mi) {                                       // abi.h kBlockModes index
    return ((mi & 1u) ? FIRST : 0u) | ((mi >> 1)==0 ? MIDDLE : (mi >> 1)==1 ? LAST : LAST_TAIL);
}

template <class M, unsigned S, unsigned K, bool DER, bool EXACT, unsigned MI, unsigned... I>
constexpr void fill_scatter_d(ScatterFn (&row)[kDSlots], Seq<I...>) {
    ((row[I] = &scatter_entry<M, S, K, entry_d<K, EXACT>(slot_d(I)), DER, slot_mode(MI), EXACT>), ...);
}
template <class M, unsigned S, unsigned K, bool DER, bool EXACT, unsigned... MI>
constexpr void fill_scatter(ScatterFn (&rows)[kBlockModes][kDSlots], Seq<MI...>) { (fill_scatter_d<M, S, K, DER, EXACT, MI>(rows[MI], DSlotSeq{}), ...); }

template <class M, unsigned S, unsigned K, bool DER, bool EXACT, unsigned MI, unsigned... I>
constexpr void fill_split_d(SplitFn (&row)[kDSlots], Seq<I...>) {
    ((row[I] = &split_entry<M, S, K, entry_d<K, EXACT>(slot_d(I)), DER, slot_mode(MI), EXACT>), ...);
}
template <class M, unsigned S, unsigned K, bool DER, bool EXACT, unsigned... MI>
constexpr void fill_split(SplitFn (&rows)[kBlockModes][kDSlots], Seq<MI...>) { (fill_split_d<M, S, K, DER, EXACT, MI>(rows[MI], DSlotSeq{}), ...); }

template <class M, int EXTRA, unsigned S1, unsigned... I>
constexpr void fill_single_d(SingleFn (&row)[kDSlots], Seq<I...>) { ((row[I] = &single_entry<M, S1 + 1, slot_d(I), EXTRA>), ...); }
template <class M, int EXTRA, unsigned... S1>
constexpr void fill_single(SingleFn (&rows)[kMaxBlockS][kDSlots], Seq<S1...>) { (fill_single_d<M, EXTRA, S1>(rows[S1], DSlotSeq{}), ...); }

// K = 4 (K slot 0, S = kBlockS = 4) scatter and split blocks of exact gadgets with PanelU32 keys, single
// blocks with RowsU64 keys (design A5). R4-3b (Stack A) adds, as further instantiations of the same
// templates and after them: the approximate gadgets' K = 4 scatter and split blocks (exactness index 1),
// and the K = 8 scatter blocks (K slot 1, S = kBlockS8 = 8) of exact and approximate gadgets; stored K_0
// only (no K = 8 or approximate DERIVED blocks), no K = 8 split (layer 0 has K = 4).
template <class M>
constexpr BlockSet make_block_set(MacArith arith, const char* name, unsigned sum_bits)
{
    BlockSet b{};
    b.arith = arith;
    b.name = name;
    b.sum_bits = sum_bits;
    constexpr int P = static_cast<int>(KeyAccess::PanelU32), R = static_cast<int>(KeyAccess::RowsU64);
    constexpr unsigned S4 = kBlockS, S8 = kBlockS8;
    constexpr unsigned EX = 0, AP = 1;   // the exactness index: exact, approximate gadget
    fill_scatter<M, S4, 4, false, true>(b.scatter[0][EX][P][0], ModeSeq{});
    fill_scatter<M, S4, 4, true, true>(b.scatter[0][EX][P][1], ModeSeq{});
    fill_split<M, S4, 4, false, true>(b.split[0][EX][P][0], ModeSeq{});
    fill_split<M, S4, 4, true, true>(b.split[0][EX][P][1], ModeSeq{});
    fill_single<M, 0>(b.single[R][0], SSeq{});
    fill_single<M, 1>(b.single[R][1], SSeq{});
    fill_single<M, 2>(b.single[R][2], SSeq{});
    // R4-3b
    fill_scatter<M, S4, 4, false, false>(b.scatter[0][AP][P][0], ModeSeq{});
    fill_split<M, S4, 4, false, false>(b.split[0][AP][P][0], ModeSeq{});
    fill_scatter<M, S8, 8, false, true>(b.scatter[1][EX][P][0], ModeSeq{});
    fill_scatter<M, S8, 8, false, false>(b.scatter[1][AP][P][0], ModeSeq{});
    return b;
}

}  // namespace
}  // namespace KERN_NS
}  // namespace kern

#endif

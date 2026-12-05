#ifndef PROFILE_H_
#define PROFILE_H_

//---------------------------------------------------------------------------
//   P0-0: transform / multiply-accumulate counters and segmented timers
//
//   Everything below is compiled away unless ENABLE_PROFILE is defined.
//   Counters are kept per ring (accumulator ring of degree N modulo Q, base
//   ring of degree n modulo q) and per bootstrap stage (category).  Timers
//   are kept per kind of work (segment).  Segments never nest, so their sum
//   is directly comparable with the wall-clock time of the bootstrap.
//---------------------------------------------------------------------------

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#if defined(__x86_64__) || defined(__i386__)
#include <x86intrin.h>
#endif

namespace prof {

// Stage of the bootstrap that the work belongs to.
enum Cat : int {
    CAT_SIGN = 0,   // sign step (external product with bsk_sgn)
    CAT_CMUX,       // MPMul CMux layers (external product with bsk_pos)
    CAT_AUTKS,      // automorphism key switch of wrapped entries
    CAT_CONV,       // domain conversions of whole accumulators outside the above
    CAT_EXTKS,      // modulus switch + external key switch
    CAT_OTHER,      // anything else (key generation, tests, ...)
    CAT_COUNT
};

// Kind of work.
enum Seg : int {
    SEG_NTT = 0,    // forward / inverse NTT
    SEG_DECOMP,     // gadget decomposition
    SEG_MAC,        // pointwise multiply-accumulate of an inner product
    SEG_MOVE,       // rotations, automorphisms, monomial products, copies, add/sub
    SEG_COUNT
};

enum Ring : int { RING_ACC = 0, RING_BASE = 1, RING_COUNT };

inline const char* cat_name(int c) {
    static const char* names[CAT_COUNT] = { "sign", "cmux", "autKS", "conv", "extKS", "other" };
    return (c>=0 && c<CAT_COUNT) ? names[c] : "?";
}

inline const char* seg_name(int s) {
    static const char* names[SEG_COUNT] = { "transform (NTT/INTT)", "digit decomposition",
                                            "pointwise mult-acc", "rotation / move" };
    return (s>=0 && s<SEG_COUNT) ? names[s] : "?";
}

struct State {
    uint64_t acc_mod = 0;                         // modulus of the accumulator ring
    uint64_t fwd[RING_COUNT][CAT_COUNT] = {};     // forward NTTs
    uint64_t inv[RING_COUNT][CAT_COUNT] = {};     // inverse NTTs
    uint64_t mac[RING_COUNT][CAT_COUNT] = {};     // pointwise mult-acc of one ring element (length N or n)
    uint64_t decomp[RING_COUNT][CAT_COUNT] = {};  // gadget decompositions of one ring element
    uint64_t ticks[CAT_COUNT][SEG_COUNT] = {};    // time-stamp-counter ticks per stage and segment
    int cat = CAT_OTHER;
};

inline State S;

inline void set_acc_modulus(uint64_t mod) { S.acc_mod = mod; }
inline int  ring_of(uint64_t mod) { return (mod==S.acc_mod) ? RING_ACC : RING_BASE; }

inline void reset() {
    const uint64_t m = S.acc_mod;
    S = State();
    S.acc_mod = m;
}

inline uint64_t now_ticks() {
#if defined(__x86_64__) || defined(__i386__)
    return __rdtsc();
#else
    return static_cast<uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count());
#endif
}

// Ticks per microsecond, calibrated once against steady_clock (~20 ms busy wait).
inline double ticks_per_us() {
    static double tpu = [] {
        auto c0 = std::chrono::steady_clock::now();
        uint64_t t0 = now_ticks();
        while( std::chrono::steady_clock::now()-c0 < std::chrono::milliseconds(20) ) { }
        uint64_t t1 = now_ticks();
        auto c1 = std::chrono::steady_clock::now();
        double us = std::chrono::duration<double, std::micro>(c1-c0).count();
        return static_cast<double>(t1-t0)/us;
    }();
    return tpu;
}

struct CatScope {
    int prev;
    explicit CatScope(int c) : prev(S.cat) { S.cat = c; }
    ~CatScope() { S.cat = prev; }
};

struct SegScope {
    int cat, seg;
    uint64_t t0;
    explicit SegScope(int s) : cat(S.cat), seg(s), t0(now_ticks()) { }
    ~SegScope() { S.ticks[cat][seg] += now_ticks()-t0; }
};

inline void count_fwd(uint64_t mod, uint64_t k=1)    { S.fwd[ring_of(mod)][S.cat] += k; }
inline void count_inv(uint64_t mod, uint64_t k=1)    { S.inv[ring_of(mod)][S.cat] += k; }
inline void count_mac(uint64_t mod, uint64_t k=1)    { S.mac[ring_of(mod)][S.cat] += k; }
inline void count_decomp(uint64_t mod, uint64_t k=1) { S.decomp[ring_of(mod)][S.cat] += k; }

}  // namespace prof


#define PROF_CONCAT_(a, b) a##b
#define PROF_CONCAT(a, b)  PROF_CONCAT_(a, b)

#ifdef ENABLE_PROFILE
#define PROF_CAT(c)                prof::CatScope PROF_CONCAT(_prof_cat_, __LINE__)(c)
#define PROF_SEG(s)                prof::SegScope PROF_CONCAT(_prof_seg_, __LINE__)(s)
#define PROF_COUNT_FWD(mod, k)     prof::count_fwd((mod), (k))
#define PROF_COUNT_INV(mod, k)     prof::count_inv((mod), (k))
#define PROF_COUNT_MAC(mod, k)     prof::count_mac((mod), (k))
#define PROF_COUNT_DECOMP(mod, k)  prof::count_decomp((mod), (k))
#else
#define PROF_CAT(c)                ((void)0)
#define PROF_SEG(s)                ((void)0)
#define PROF_COUNT_FWD(mod, k)     ((void)0)
#define PROF_COUNT_INV(mod, k)     ((void)0)
#define PROF_COUNT_MAC(mod, k)     ((void)0)
#define PROF_COUNT_DECOMP(mod, k)  ((void)0)
#endif

#endif

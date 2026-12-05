#ifndef PROFILE_REPORT_H_
#define PROFILE_REPORT_H_

//---------------------------------------------------------------------------
//   P0-0 report: counters and segment times per message, HEXL NTT timing
//---------------------------------------------------------------------------

#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
#include <chrono>
#include <hexl/hexl.hpp>
#include "Profile.h"

namespace prof {

// Instruction-set path HEXL takes for an NTT modulo `mod` on this CPU.
// Mirrors the dispatch in hexl/ntt/ntt-internal.cpp and hexl/util/cpu-features.hpp;
// assumes libhexl itself was compiled with AVX512 support
// (check with: nm -C libhexl.a | grep ForwardTransformToBitReverseAVX512).
inline const char* hexl_ntt_path(uint64_t mod) {
#if defined(__x86_64__) || defined(__i386__)
    const bool no_dq   = std::getenv("HEXL_DISABLE_AVX512DQ") != nullptr;
    const bool no_ifma = no_dq || std::getenv("HEXL_DISABLE_AVX512IFMA") != nullptr;
    const bool dq   = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq")
                   && __builtin_cpu_supports("avx512vl") && !no_dq;
    const bool ifma = __builtin_cpu_supports("avx512ifma") && !no_ifma;
    if( ifma && mod < (1ULL<<50) ) return "AVX512-IFMA (52-bit lanes)";
    if( dq ) return (mod < (1ULL<<30)) ? "AVX512-DQ (32-bit lanes)" : "AVX512-DQ (64-bit lanes)";
#endif
    return "native radix-2 (no AVX512)";
}

// Average time of one forward / inverse NTT of the given size (microseconds).
inline void bench_hexl_ntt(size_t degree, uint64_t mod, size_t iters, double& fwd_us, double& inv_us) {
    intel::hexl::NTT engine(degree, mod);
    std::vector<uint64_t> a(degree), b(degree);
    std::mt19937_64 gen(12345);
    for( auto& x : a ) x = gen() % mod;

    for( int i=0; i<200; i++ ) engine.ComputeForward(b.data(), a.data(), 1, 1);   // warm-up

    auto t0 = std::chrono::steady_clock::now();
    for( size_t i=0; i<iters; i++ ) engine.ComputeForward(b.data(), a.data(), 1, 1);
    auto t1 = std::chrono::steady_clock::now();
    for( size_t i=0; i<iters; i++ ) engine.ComputeInverse(a.data(), b.data(), 1, 1);
    auto t2 = std::chrono::steady_clock::now();

    fwd_us = std::chrono::duration<double, std::micro>(t1-t0).count() / static_cast<double>(iters);
    inv_us = std::chrono::duration<double, std::micro>(t2-t1).count() / static_cast<double>(iters);
}

// Print the counters collected since the last prof::reset().
//   t_bs_us : wall-clock time of the measured bootstraps (microseconds)
//   slots   : number of messages they produced (n * iterations)
//   eps_main: number of accumulator external products (sign + CMux) in that time
inline void print_report(double t_bs_us, double slots, double eps_main,
                         size_t N, uint64_t Q, size_t n, uint64_t q)
{
    const double tpu = ticks_per_us();

    printf("P0-0 profile (all numbers per message = total / %.0f slots unless noted)\n", slots);
    printf("  %-9s %-6s | %10s %10s %10s %10s\n", "ring", "stage", "fwd NTT", "inv NTT", "mult-acc", "decomp");
    for( int r=0; r<RING_COUNT; r++ ) {
        for( int c=0; c<CAT_COUNT; c++ ) {
            if( !(S.fwd[r][c] | S.inv[r][c] | S.mac[r][c] | S.decomp[r][c]) ) continue;
            printf("  %-9s %-6s | %10.2f %10.2f %10.2f %10.2f\n",
                   r==RING_ACC ? "acc (N)" : "base (n)", cat_name(c),
                   S.fwd[r][c]/slots, S.inv[r][c]/slots, S.mac[r][c]/slots, S.decomp[r][c]/slots);
        }
    }

    const double main_tr = static_cast<double>(S.fwd[RING_ACC][CAT_SIGN] + S.inv[RING_ACC][CAT_SIGN]
                                             + S.fwd[RING_ACC][CAT_CMUX] + S.inv[RING_ACC][CAT_CMUX]);
    double acc_tr = 0, base_tr = 0, acc_mac = 0;
    for( int c=0; c<CAT_COUNT; c++ ) {
        acc_tr  += static_cast<double>(S.fwd[RING_ACC][c]  + S.inv[RING_ACC][c]);
        base_tr += static_cast<double>(S.fwd[RING_BASE][c] + S.inv[RING_BASE][c]);
        acc_mac += static_cast<double>(S.mac[RING_ACC][c]);
    }
    printf("  transforms, main loop (sign + cmux) : %10.2f / message\n", main_tr/slots);
    printf("  transforms, accumulator ring (all)  : %10.2f / message\n", acc_tr/slots);
    printf("  transforms, base ring (n=%zu)       : %10.2f / message\n", n, base_tr/slots);
    printf("  length-N pointwise mult-acc (all)   : %10.2f / message\n", acc_mac/slots);
    if( eps_main>0 ) {
        printf("  transforms per external product     : %10.3f (main loop)\n", main_tr/eps_main);
    }

    double seg_total[SEG_COUNT] = {};
    double main_seg[SEG_COUNT] = {};
    double all = 0;
    for( int c=0; c<CAT_COUNT; c++ ) {
        for( int s=0; s<SEG_COUNT; s++ ) {
            double us = static_cast<double>(S.ticks[c][s]) / tpu;
            seg_total[s] += us;
            all += us;
            if( c==CAT_SIGN || c==CAT_CMUX ) main_seg[s] += us;
        }
    }

    printf("  segment times (us per message; %% of bootstrap wall-clock):\n");
    for( int s=0; s<SEG_COUNT; s++ ) {
        printf("    %-22s %10.3f  (%5.1f%%)\n", seg_name(s), seg_total[s]/slots, 100.0*seg_total[s]/t_bs_us);
    }
    printf("    %-22s %10.3f  (%5.1f%%)\n", "untimed (loops, alloc)", (t_bs_us-all)/slots, 100.0*(t_bs_us-all)/t_bs_us);
    printf("    %-22s %10.3f\n", "total", t_bs_us/slots);

    printf("  by stage (us per message):\n");
    for( int c=0; c<CAT_COUNT; c++ ) {
        double us = 0;
        for( int s=0; s<SEG_COUNT; s++ ) us += static_cast<double>(S.ticks[c][s]) / tpu;
        if( us>0 ) printf("    %-8s %10.3f\n", cat_name(c), us/slots);
    }

    if( eps_main>0 ) {
        double ep_us = 0;
        for( int s=0; s<SEG_COUNT; s++ ) ep_us += main_seg[s];
        printf("  one main-loop external product (sign or cmux), timed part = %.3f us:\n", ep_us/eps_main);
        for( int s=0; s<SEG_COUNT; s++ ) {
            printf("    %-22s %10.3f us\n", seg_name(s), main_seg[s]/eps_main);
        }
    }

    double fwd_us = 0, inv_us = 0;
    bench_hexl_ntt(N, Q, 20000, fwd_us, inv_us);
    printf("  HEXL NTT (N=%zu, Q=%lu): forward %.3f us, inverse %.3f us, path %s\n",
           N, Q, fwd_us, inv_us, hexl_ntt_path(Q));
    bench_hexl_ntt(n, q, 2000, fwd_us, inv_us);
    printf("  HEXL NTT (n=%zu, q=%lu): forward %.3f us, inverse %.3f us, path %s\n",
           n, q, fwd_us, inv_us, hexl_ntt_path(q));
}

}  // namespace prof

#endif

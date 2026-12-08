#ifndef PARAM_H_
#define PARAM_H_

#include <cstddef>
#include <cstdint>
#include <vector>


//---------------------------------------------------------------------------
//   Noise distribution of the bootstrapping keys (EncV) and ksk_aut  (P1)
//---------------------------------------------------------------------------

struct NoiseDist {
    enum Kind : int { TERNARY = 0, UNIFORM = 1, CBD = 2 };
    Kind     kind  = TERNARY;   // TERNARY: P(0)=1/2, P(+-1)=1/4
    uint32_t param = 0;         // UNIFORM: values -B..B with B = param; CBD: param = eta pairs

    double variance() const {
        switch( kind ) {
            case UNIFORM: return static_cast<double>(param)*(param+1)/3.0;
            case CBD:     return static_cast<double>(param)/2.0;
            default:      return 0.5;
        }
    }
};


//---------------------------------------------------------------------------
//   R4-1: external key switch at a raised modulus Q' (two keys only, cmake -DKS_QBITS=b)
//
//   Q' = ks_mod_for_bits(b), b in 22..30: the largest prime = 1 mod 2^14 below 2^b, so it has an
//   n-point negacyclic NTT for every n <= 8192 and bit width b. Q' <= 2^30 keeps the lazily reduced
//   key switch (at least 4 products per reduction) and the 32-bit KSK words.
//   Default gadget at Q' (KS_QBITS without KS_BQ/KS_DROP): two digits of w' = floor((b-1)/3) bits
//   above drop' = b - 2w' dropped bits, B' = 2^w' (ks_default_base / ks_default_drop).
//   This file is the one source of truth for the table and the default gadget: CMake and
//   scripts/noise_model.py read the "case <b>: return <value>;" lines below.
//---------------------------------------------------------------------------

inline uint64_t ks_mod_for_bits(int b) {
    switch( b ) {
        case 22: return 4079617;
        case 23: return 8273921;
        case 24: return 16760833;
        case 25: return 33538049;
        case 26: return 67043329;
        case 27: return 133857281;
        case 28: return 268369921;
        case 29: return 536690689;
        case 30: return 1073692673;
        default: return 0;
    }
}

inline uint64_t ks_default_base(int b) {
    switch( b ) {
        case 22: return 128;
        case 23: return 128;
        case 24: return 128;
        case 25: return 256;
        case 26: return 256;
        case 27: return 256;
        case 28: return 512;
        case 29: return 512;
        case 30: return 512;
        default: return 0;
    }
}

inline uint64_t ks_default_drop(int b) {
    switch( b ) {
        case 22: return 8;
        case 23: return 9;
        case 24: return 10;
        case 25: return 9;
        case 26: return 10;
        case 27: return 11;
        case 28: return 10;
        case 29: return 11;
        case 30: return 12;
        default: return 0;
    }
}

// b of the raised key switch (cmake -DKS_QBITS=b); 0 = the external key switch runs at q
#if defined(KS_QBITS_OVERRIDE)
    static uint64_t ks_qbits = KS_QBITS_OVERRIDE;
#else
    static uint64_t ks_qbits = 0;
#endif


//---------------------------------------------------------------------------
//   Base ring, external key switch and blind-rotation shape
//
//   amortized_bq / amortized_dropq: base and dropped bits of the external key-switch gadget, at q;
//   in a KS_QBITS build at Q' (KS_BQ/KS_DROP when given, else the default gadget above).
//   paper_ks_bq / paper_ks_dropq: the set's own gadget at q (the paper's). A KS_QBITS build keeps it
//   for the schemes whose key switch stays at q (the tests' one-key schemes, gen_amortized_keys()).
//---------------------------------------------------------------------------

#if defined(CONFIG_NATIVE_1024) || defined(CONFIG_NATIVE_2048) || defined(CONFIG_NATIVE_4096) || defined(CONFIG_NATIVE_8192)
#define NTRU_NATIVE_CONFIG 1
#endif

#if defined(CONFIG_AMORTIZED_1024)
    static uint64_t native_bQ = 8;             // unused by the amortized scheme
    static uint64_t native_bq = 4;
    // Not 128-bit secure per the security review (sparse key of weight 78, variance 0.076:
    // beta about 208-260 under the DvW estimator). Kept for reproducing the paper only.
    static uint64_t q = 796673;
    static uint64_t n = 1024;
#if defined(KS_BQ_OVERRIDE)
    static uint64_t amortized_bq    = KS_BQ_OVERRIDE;     // cmake -DKS_BQ= -DKS_DROP= (at Q' with KS_QBITS)
    static uint64_t amortized_dropq = KS_DROP_OVERRIDE;
#elif defined(KS_QBITS_OVERRIDE)
    static uint64_t amortized_bq    = ks_default_base(KS_QBITS_OVERRIDE);   // R4-1: default gadget at Q'
    static uint64_t amortized_dropq = ks_default_drop(KS_QBITS_OVERRIDE);
#else
    static uint64_t amortized_bq    = 1ULL<<1;   // l_q = 15
    static uint64_t amortized_dropq = 5;
#endif
    static uint64_t paper_ks_bq    = 1ULL<<1;   // R4-1: the gadget at q of the #else branch above
    static uint64_t paper_ks_dropq = 5;
#ifdef HAMMING_OVERRIDE
    static uint64_t hamming = HAMMING_OVERRIDE;   // P3-A: cmake -DHAMMING= (default 78)
#else
    static uint64_t hamming = 78;
#endif
#ifdef LPOS_OVERRIDE
    static size_t   l_pos = LPOS_OVERRIDE;   // cmake -DL_POS= (default 6)
#else
    static size_t   l_pos = 6;
#endif
    #define PAPER_AUT_WIDTHS 2,2,2,2,2,2,2,2,2,2   // B_aut = 4

#elif defined(CONFIG_AMORTIZED_2048)
    static uint64_t native_bQ = 8;             // unused by the amortized scheme
    static uint64_t native_bq = 4;
    static uint64_t q = 946177;
    static uint64_t n = 2048;
#if defined(KS_BQ_OVERRIDE)
    static uint64_t amortized_bq    = KS_BQ_OVERRIDE;     // cmake -DKS_BQ= -DKS_DROP= (at Q' with KS_QBITS)
    static uint64_t amortized_dropq = KS_DROP_OVERRIDE;
#elif defined(KS_QBITS_OVERRIDE)
    static uint64_t amortized_bq    = ks_default_base(KS_QBITS_OVERRIDE);   // R4-1: default gadget at Q'
    static uint64_t amortized_dropq = ks_default_drop(KS_QBITS_OVERRIDE);
#elif defined(KS_PARAM_SHORT)
    static uint64_t amortized_bq    = 1ULL<<3;   // l_q = 5
    static uint64_t amortized_dropq = 5;
#else
    static uint64_t amortized_bq    = 1ULL<<2;   // l_q = 7
    static uint64_t amortized_dropq = 6;
#endif
    static uint64_t paper_ks_bq    = 1ULL<<2;   // R4-1: the gadget at q of the #else branch above
    static uint64_t paper_ks_dropq = 6;
#ifdef HAMMING_OVERRIDE
    static uint64_t hamming = HAMMING_OVERRIDE;   // P3-A: cmake -DHAMMING= (default 46)
#else
    static uint64_t hamming = 46;
#endif
#ifdef LPOS_OVERRIDE
    static size_t   l_pos = LPOS_OVERRIDE;   // cmake -DL_POS= (default 7)
#else
    static size_t   l_pos = 7;
#endif
    #define PAPER_AUT_WIDTHS 3,3,3,3,3,3,3         // B_aut = 8

#elif defined(CONFIG_AMORTIZED_4096)
    static uint64_t native_bQ = 4;             // unused by the amortized scheme
    static uint64_t native_bq = 4;
    static uint64_t q = 1892353;
    static uint64_t n = 4096;
#if defined(KS_BQ_OVERRIDE)
    static uint64_t amortized_bq    = KS_BQ_OVERRIDE;     // cmake -DKS_BQ= -DKS_DROP= (at Q' with KS_QBITS)
    static uint64_t amortized_dropq = KS_DROP_OVERRIDE;
#elif defined(KS_QBITS_OVERRIDE)
    static uint64_t amortized_bq    = ks_default_base(KS_QBITS_OVERRIDE);   // R4-1: default gadget at Q'
    static uint64_t amortized_dropq = ks_default_drop(KS_QBITS_OVERRIDE);
#elif defined(KS_PARAM_SHORT)
    static uint64_t amortized_bq    = 1ULL<<3;   // l_q = 5
    static uint64_t amortized_dropq = 6;
#else
    static uint64_t amortized_bq    = 1ULL<<2;   // l_q = 8
    static uint64_t amortized_dropq = 5;
#endif
    static uint64_t paper_ks_bq    = 1ULL<<2;   // R4-1: the gadget at q of the #else branch above
    static uint64_t paper_ks_dropq = 5;
#ifdef HAMMING_OVERRIDE
    static uint64_t hamming = HAMMING_OVERRIDE;   // P3-A: cmake -DHAMMING= (default 32)
#else
    static uint64_t hamming = 32;
#endif
#ifdef LPOS_OVERRIDE
    static size_t   l_pos = LPOS_OVERRIDE;   // cmake -DL_POS= (default 9)
#else
    static size_t   l_pos = 9;
#endif
    #define PAPER_AUT_WIDTHS 4,4,4,4,4             // B_aut = 16

#elif defined(CONFIG_AMORTIZED_8192)
    static uint64_t native_bQ = 2048;             // unused by the amortized scheme
    static uint64_t native_bq = 8;
    static uint64_t q = 5767169;
    static uint64_t n = 8192;
#if defined(KS_BQ_OVERRIDE)
    static uint64_t amortized_bq    = KS_BQ_OVERRIDE;     // cmake -DKS_BQ= -DKS_DROP= (at Q' with KS_QBITS)
    static uint64_t amortized_dropq = KS_DROP_OVERRIDE;
#elif defined(KS_QBITS_OVERRIDE)
    static uint64_t amortized_bq    = ks_default_base(KS_QBITS_OVERRIDE);   // R4-1: default gadget at Q'
    static uint64_t amortized_dropq = ks_default_drop(KS_QBITS_OVERRIDE);
#elif defined(KS_PARAM_SHORT)
    static uint64_t amortized_bq    = 1ULL<<5;   // l_q = 3
    static uint64_t amortized_dropq = 8;
#else
    static uint64_t amortized_bq    = 1ULL<<4;   // l_q = 4
    static uint64_t amortized_dropq = 7;
#endif
    static uint64_t paper_ks_bq    = 1ULL<<4;   // R4-1: the gadget at q of the #else branch above
    static uint64_t paper_ks_dropq = 7;
#ifdef HAMMING_OVERRIDE
    static uint64_t hamming = HAMMING_OVERRIDE;   // P3-A: cmake -DHAMMING= (default 26)
#else
    static uint64_t hamming = 26;
#endif
#ifdef LPOS_OVERRIDE
    static size_t   l_pos = LPOS_OVERRIDE;   // cmake -DL_POS= (default 10)
#else
    static size_t   l_pos = 10;
#endif
    #define PAPER_AUT_WIDTHS 4,4,4,4,4             // B_aut = 16

#elif defined(CONFIG_NATIVE_1024)
    static uint64_t q = 249857;
    static uint64_t Q = 1205174273;
    static uint64_t n = 1024;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 4;
    static uint64_t hamming = 70;
    static size_t   l_pos = 6;

#elif defined(CONFIG_NATIVE_2048)
    static uint64_t q = 430081;
    static uint64_t Q = 1205174273;
    static uint64_t n = 2048;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 4;
    static uint64_t hamming = 42;
    static size_t   l_pos = 8;

#elif defined(CONFIG_NATIVE_4096)
    static uint64_t q = 557057;
    static uint64_t Q = 1205174273;
    static uint64_t n = 4096;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 4;
    static uint64_t hamming = 31;
    static size_t   l_pos = 9;

#elif defined(CONFIG_NATIVE_8192)
    static uint64_t q = 1376257;
    static uint64_t Q = 1205174273;
    static uint64_t n = 8192;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 8;
    static uint64_t hamming = 25;
    static size_t   l_pos = 11;

#else
#error "no parameter set selected (cmake -DPARAM=CONFIG_AMORTIZED_2048 ...)"
#endif


//---------------------------------------------------------------------------
//   Accumulator ring (P1): Q, noise of bsk / ksk_aut, gadget digit widths
//
//   ACC_PARAM_PAPER (default)  Q = 925,697     ternary (var 0.5)         widths 4,4,4,4,4
//   ACC_PARAM_VAR2             Q = 5,308,417   uniform {-2..2} (var 2)   widths 6,6,6,5
//   ACC_PARAM_VAR4             Q = 11,778,049  uniform {-3..3} (var 4)   widths 6,6,6,6
//   ACC_PARAM_VAR8             Q = 25,417,729  CBD, 16 pairs (var 8)     widths 7,6,6,6
//   ACC_PARAM_VAR16 (R4-4)     Q = 52,746,241  CBD, 32 pairs (var 16)    widths 7,7,6,6   MSG_BITS >= 2
//   ACC_PARAM_VAR32 (R4-4)     Q = 106,524,673 CBD, 64 pairs (var 32)    widths 7,7,7,6   MSG_BITS >= 2
//   ACC_PARAM_VAR64 (R4-4)     Q = 203,274,241 CBD, 128 pairs (var 64)   widths 7,7,7,7   MSG_BITS >= 3
//   ACC_PARAM_VAR128 (R4-4)    Q = 403,150,849 CBD, 256 pairs (var 128)  widths 8,7,7,7   MSG_BITS >= 3
//   Widths are listed from the lowest digit. Every Q is a prime = 1 mod 2048.
//   f_Q = 1 + 2p f' (p = 2^MSG_BITS; 1 + 4f' for NAND) with f' ternary in every set; only EncV and
//   ksk_aut use the wider noise, so the noise may be as wide as Var(f_Q) = 2p^2 (CMake and
//   gen_sk_key() check it; design_presets 3.1).
//   VAR16-VAR128: Q extrapolated from the DvW fit (instance S5), not estimated: no security claim
//   before the estimators of docs/estimator_inputs.md section 6 pass. VAR16 / VAR32 / VAR128 take the
//   largest such prime below the fit; VAR64 the largest below 2^27.599 (21 Q < 2^32, plan C1).
//   VAR128 is experimental: its Q is the fit prime, outside the decision rule 'largest passing
//   candidate <= 2^27.6' (plan C1), whose s2 = 128 candidate would be 201,564,161.
//   The automorphism gadget uses the accumulator widths, except in the paper set.
//   Each field can be overridden from cmake: ACC_Q, ACC_NOISE, ACC_WIDTHS, AUT_WIDTHS.
//   CMake and scripts/noise_model.py read the four #define lines of each block below: keep them
//   together, in this order, with no comment or other line between them.
//---------------------------------------------------------------------------

#if defined(NTRU_NATIVE_CONFIG)
    // The native scheme keeps its own accumulator ring; these only let main.cpp compile.
    static uint64_t amortized_bq    = native_bq;
    static uint64_t amortized_dropq = 0;
    static uint64_t paper_ks_bq     = native_bq;
    static uint64_t paper_ks_dropq  = 0;
    #define ACC_PRESET_NOISE   NoiseDist::TERNARY, 0
    #define ACC_PRESET_WIDTHS  11,11,11
    #define AUT_PRESET_WIDTHS  11,11,11
#else
    static uint64_t N = 1024;
#if defined(ACC_PARAM_VAR2)
    #define ACC_PRESET_Q       5308417
    #define ACC_PRESET_NOISE   NoiseDist::UNIFORM, 2
    #define ACC_PRESET_WIDTHS  6,6,6,5
    #define AUT_PRESET_WIDTHS  6,6,6,5
#elif defined(ACC_PARAM_VAR4)
    #define ACC_PRESET_Q       11778049
    #define ACC_PRESET_NOISE   NoiseDist::UNIFORM, 3
    #define ACC_PRESET_WIDTHS  6,6,6,6
    #define AUT_PRESET_WIDTHS  6,6,6,6
#elif defined(ACC_PARAM_VAR8)
    #define ACC_PRESET_Q       25417729
    #define ACC_PRESET_NOISE   NoiseDist::CBD, 16
    #define ACC_PRESET_WIDTHS  7,6,6,6
    #define AUT_PRESET_WIDTHS  7,6,6,6
#elif defined(ACC_PARAM_VAR16)
    #define ACC_PRESET_Q       52746241
    #define ACC_PRESET_NOISE   NoiseDist::CBD, 32
    #define ACC_PRESET_WIDTHS  7,7,6,6
    #define AUT_PRESET_WIDTHS  7,7,6,6
#elif defined(ACC_PARAM_VAR32)
    #define ACC_PRESET_Q       106524673
    #define ACC_PRESET_NOISE   NoiseDist::CBD, 64
    #define ACC_PRESET_WIDTHS  7,7,7,6
    #define AUT_PRESET_WIDTHS  7,7,7,6
#elif defined(ACC_PARAM_VAR64)
    #define ACC_PRESET_Q       203274241
    #define ACC_PRESET_NOISE   NoiseDist::CBD, 128
    #define ACC_PRESET_WIDTHS  7,7,7,7
    #define AUT_PRESET_WIDTHS  7,7,7,7
#elif defined(ACC_PARAM_VAR128)
    #define ACC_PRESET_Q       403150849
    #define ACC_PRESET_NOISE   NoiseDist::CBD, 256
    #define ACC_PRESET_WIDTHS  8,7,7,7
    #define AUT_PRESET_WIDTHS  8,7,7,7
#else
    #define ACC_PRESET_Q       925697
    #define ACC_PRESET_NOISE   NoiseDist::TERNARY, 0
    #define ACC_PRESET_WIDTHS  4,4,4,4,4
    #define AUT_PRESET_WIDTHS  PAPER_AUT_WIDTHS
#endif
#if defined(ACC_Q_OVERRIDE)
    static uint64_t Q = ACC_Q_OVERRIDE;
#else
    static uint64_t Q = ACC_PRESET_Q;
#endif
#endif

#if defined(ACC_NOISE_KIND_OVERRIDE)
    static NoiseDist acc_noise = { static_cast<NoiseDist::Kind>(ACC_NOISE_KIND_OVERRIDE), ACC_NOISE_PARAM_OVERRIDE };
#else
    static NoiseDist acc_noise = { ACC_PRESET_NOISE };
#endif
#if defined(ACC_WIDTHS_OVERRIDE)
    static std::vector<uint32_t> acc_gadget_widths = { ACC_WIDTHS_OVERRIDE };
#else
    static std::vector<uint32_t> acc_gadget_widths = { ACC_PRESET_WIDTHS };
#endif
#if defined(AUT_WIDTHS_OVERRIDE)
    static std::vector<uint32_t> aut_gadget_widths = { AUT_WIDTHS_OVERRIDE };
#else
    static std::vector<uint32_t> aut_gadget_widths = { AUT_PRESET_WIDTHS };
#endif


//---------------------------------------------------------------------------
//   R4-3 (Stack A): the P2 schedule (include/Schedule.h), P2 builds only (CMake checks both options)
//
//   p2_schedule_spec  cmake -DP2_SCHEDULE=<spec>: the P2 layers first to last, e.g. "2,3,3" or "2/A5,3/A4,3/A5";
//                     "" (unset) = today's layout 2,2,...[,1]
//   acc_drop_bits     cmake -DACC_DROP_BITS=W: untagged P2 layers use the default gadget without its lowest digit
//                     (W = that digit's width; mean-zero rounding); 0 (unset) = the exact default gadget
//   Each definition exists only when its option is set, so default builds keep today's compile flags.
//---------------------------------------------------------------------------

#if defined(P2_SCHEDULE_SPEC)
    static const char* p2_schedule_spec = P2_SCHEDULE_SPEC;
#else
    static const char* p2_schedule_spec = "";
#endif
#if defined(ACC_DROP_BITS_OVERRIDE)
    static uint32_t acc_drop_bits = ACC_DROP_BITS_OVERRIDE;
#else
    static uint32_t acc_drop_bits = 0;
#endif

#endif

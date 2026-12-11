#ifndef NOISE_MODEL_H_
#define NOISE_MODEL_H_

//---------------------------------------------------------------------------
//   P0-C: output-noise model of the amortized bootstrap (paper Sec. 5.4)
//
//   E_out <= (q/Q)^2 [ E_ACC0 + h (l_pos+1) dE_ep + c_aut E_ksaut ] + E_ms + E_ks
//     dE_ep   = N s2 sum_j gamma_j^2,   gamma_j^2 = (4^{w_j} + 2) / 12
//     E_ksaut = N s2 sum_j gamma_aut_j^2
//     E_ACC0  = 4 N v,  E_ms = 1 + 16 N v
//     E_ks    = n N l_q gamma_q^2 sigma^2 + N 4^{drop_q}/12 * 16 v
//   paper model:     c_aut = h l_pos   (one automorphism key switch per CMux layer)
//   corrected model: c_aut = 1         (every output accumulator wraps at most once)
//   p_fail = erfc((q/16 - 5/4) / sqrt(2 E_out))
//   s2 = noise variance of bsk / ksk_aut, v = variance of f' (ternary, 0.5),
//   sigma^2 = noise variance of the external key-switching key (ternary, 0.5).
//   Same formulas as scripts/noise_model.py; for P2 with an odd number of bits the C++ model
//   also counts one E_ksaut for the last 1-bit layer (noise_model.py --p2-odd-ksaut).
//
//   P3-C (messages in Z_p, f_Q = 1 + 2p f'): the three terms that come from f' scale with
//   Var(2p f'_i) = 4p^2 v instead of 16 v:
//     E_ACC0 = p^2 N v,  E_ms = 1 + 4p^2 N v,  E_ks rounding part = N 4^{drop_q}/12 * 4p^2 v
//   (p = 2 gives the formulas above). A LUT output read by the next bootstrap, alone (kappa = 1)
//   or in a sum of kappa outputs, fails when the input error leaves half a box, q/(4p); the
//   input is also rounded to Z_2N, which adds E_round = (q/2N)^2 h/12 (not in the paper model):
//     p_fail = erfc(q/(4p) / sqrt(2 (kappa E_out + E_round)))
//
//   P3-A (two keys): the base-2 switch F -> f_s of the bootstrap input, with NAF digits (mean 0),
//   adds V_2k = n W (sigma_e^2 + 1/12), W the mean NAF weight of a centred uniform x mod q (about l/3):
//   the switching key's errors are Gaussians of standard deviation sigma_e rounded to integers, of
//   variance sigma_e^2 + 1/12 (R4 final, V5; 1.0833 at sigma_e = 1 [Exact to 4 digits], where n W sigma_e^2
//   alone made the [two-key switch] probe read 1.041 [M, S5a T2 / T3]).
//   NAND: the paper's formula bounds the sum of the two inputs by 4 E_out (q/16 per output), so
//   the independent switch noise enters as E_eff = E_out + V_2k/4; LUT: kappa E_out + E_round + V_2k.
//
//   R4-1 (two keys, external key switch at a raised modulus Q' under F, gadget (B', l', drop') at
//   Q'): the accumulators are switched Q -> Q' instead of Q -> q, and the n-ring result Q' -> q.
//   E_ms and E_ks are then replaced by (true rounding variances, design_ks 3.1, with the /12 of
//   critique F8; fv = 4p^2 v, vF = Var(F_i) = 1/2):
//     E_ms = (q/Q')^2 (1 + N fv)/12 + n vF/12          Q -> Q' rounding times f_Q, Q' -> q rounding times F
//     E_ks = (q/Q')^2 [n N l' gamma^2(w') sigma^2 + N 4^{drop'}/12 fv]
//   and every formula above applies unchanged. The default (key switch at q) keeps the paper's
//   E_ms = 1 + N fv (12 times the rounding variance), so the published numbers do not move.
//
//   R4-3 (Stack A, design_stacka 4.1): with a P2 schedule (include/Schedule.h) the blind-rotation
//   bracket is summed per layer m, per key coefficient:
//     digit_m   = u_m N s2 sum_{kept j} gamma2(w_j)    u_m = 2^k one-hot keys (6 for a 2-bit layer with
//                                                      K_0 derived), 1 for the 1-bit CMux tail
//     dropped_m = (1 + N fv) gamma2(W_m)               approximate gadget only: the selected candidate's
//                                                      -f_Q eps term (eps of variance gamma2(W)), once
//     bracket   = E_ACC0 + h sum_m (digit_m + dropped_m) + E_ksaut (once, only with a tail)
//   E_P2 = (q/Q)^2 bracket + E_ms + E_ks as before. Without a schedule (ModelInputs::layers null) the
//   arithmetic is today's, so the default model lines do not move. Same formula as noise_model.py.
//   The model is conservative by 1-5 % in sigma per layer [Exact moments, design_stacka 4.1: the top
//   digit of a 25-bit Q is narrower than gamma2 assumes].
//---------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>
#include "helper.h"

namespace noise {

inline double gamma2(uint32_t w) { return (std::ldexp(1.0, 2*static_cast<int>(w)) + 2.0) / 12.0; }

inline double gadget_gamma2_sum(const helper::Gadget& g) {
    double s = 0;
    for( auto w : g.width ) s += gamma2(w);
    return s;
}

// R4-3: one layer of a P2 schedule, per key coefficient (see the header comment): its bits k, its noise units u, the
// sum of gamma2 over its gadget's kept widths, and the dropped bits W of an approximate gadget (0: exact)
struct LayerTerm { uint32_t k = 2; double units = 4; double gsum = 0; uint32_t drop = 0; };   // gsum: sum gamma2 over the kept widths
// u: 2^k one-hot keys; a 2-bit layer with K_0 derived 6 (K_0 = g - K_1 - K_2 - K_3 carries three noises); the tail 1
inline double layer_units(uint32_t k, bool k0_derived) {
    return k==1 ? 1.0 : (k==2 && k0_derived) ? 6.0 : std::ldexp(1.0, static_cast<int>(k));
}
// the digit and dropped parts of one layer at ring degree N_, key noise s2 and fv = Var(2p f'_i) = 4 p^2 v
inline void layer_noise(const LayerTerm& t, double N_, double s2, double fv, double& digit, double& dropped) {
    digit   = t.units*N_*s2*t.gsum;
    dropped = t.drop ? (1.0 + N_*fv)*gamma2(t.drop) : 0.0;
}

struct Budget {
    double scale;       // (q/Q)^2
    double E_acc0, dE_ep, E_ksaut, E_ms, E_ks;
    double blind_paper, blind_corrected;   // bracket terms, before scaling
    double E_paper, E_corrected;
    // P2: 2-bit layers add `units` external-product noises each (4, or 6 with K_0 derived),
    // an odd last 1-bit layer one more plus at most one automorphism key switch
    double blind_p2 = 0, E_p2 = 0;
    // P3-C
    uint64_t p = 2;        // message modulus
    double E_round = 0;    // rounding of the input phase to Z_2N, (q/2N)^2 h/12
    // P3-A
    double V_2k = 0;       // two-key switch of the bootstrap input (0 with one key)
    // R4-1: external key switch at q_ks = Q' (0: at q). E_ms and E_ks above are then the raised-mode
    // terms, E_ms = E_ms1 + E_ms2 and E_ks = E_ks_gadget + E_ks_drop, all at the scale of q
    uint64_t q_ks = 0;
    double ks_scale = 0;                     // (q/Q')^2
    double E_ms1 = 0, E_ms2 = 0;             // Q -> Q' rounding times f_Q (scaled), Q' -> q rounding times F
    double E_ks_gadget = 0, E_ks_drop = 0;   // KSK noise times the digits, dropped bits times f_Q (both scaled)
    // R4-3: with a P2 schedule, h * sum over its layers (before (q/Q)^2) of digit + dropped, and of the dropped parts
    // alone; blind_p2 and E_p2 above are then the schedule's (0 and today's P2 model without a schedule)
    double E_layers = 0, E_dropped = 0;
};

// R4-0: everything the output-noise model reads. main.cpp's build_model() is the one place that
// fills it for a build; later steps append fields whose defaults keep today's arithmetic.
struct ModelInputs {
    size_t n = 0;  uint64_t q = 0;  size_t N = 0;  uint64_t Q = 0;  uint64_t h = 0;  size_t lpos = 0;
    const helper::Gadget* gQ   = nullptr;   // accumulator gadget (EncV)
    const helper::Gadget* gAut = nullptr;   // automorphism key-switch gadget
    const helper::Gadget* gq   = nullptr;   // external key-switch gadget
    double s2 = 0;            // noise variance of bsk / ksk_aut
    double v = 0.5;           // variance of f' (ternary)
    double sigma2 = 0.5;      // noise variance of the external KSK
    uint64_t p_msg = 2;       // message modulus p (2: NAND)
    uint64_t q_ks = 0;        // modulus of the external key switch; 0 or q: at q; else the raised Q' (R4-1)
    double vF = 0.5;          // variance of the dense key F (used with a raised key-switch modulus)
    // R4-3: the P2 schedule's per-layer bracket, layers in schedule order (nullptr: today's arithmetic), and whether
    // the schedule ends with a 1-bit tail (E_ksaut once)
    const std::vector<LayerTerm>* layers = nullptr;
    bool layers_tail = false;
};

inline Budget budget(const ModelInputs& in)
{
    if( !in.gQ || !in.gAut || !in.gq ) throw std::runtime_error("noise::budget: a gadget is missing in ModelInputs");
    const helper::Gadget& gQ   = *in.gQ;
    const helper::Gadget& gAut = *in.gAut;
    const helper::Gadget& gq   = *in.gq;
    const uint64_t h = in.h;
    const size_t lpos = in.lpos;

    Budget b{};
    const double dn = static_cast<double>(in.n), dN = static_cast<double>(in.N);
    const double fv = 4.0*static_cast<double>(in.p_msg)*static_cast<double>(in.p_msg)*in.v;   // Var(2p f'_i): 16v for p = 2
    b.p       = in.p_msg;
    b.scale   = std::pow(static_cast<double>(in.q)/static_cast<double>(in.Q), 2.0);
    b.E_acc0  = dN*fv/4.0;
    b.dE_ep   = dN*in.s2*gadget_gamma2_sum(gQ);
    b.E_ksaut = dN*in.s2*gadget_gamma2_sum(gAut);
    b.E_ms    = 1.0 + dN*fv;
    b.E_ks    = dn*dN*static_cast<double>(gq.L)*gamma2(static_cast<uint32_t>(gq.logb))*in.sigma2
              + dN*(std::ldexp(1.0, 2*static_cast<int>(gq.drop))/12.0)*fv;
    b.E_round = std::pow(static_cast<double>(in.q)/(2.0*dN), 2.0)*static_cast<double>(h)/12.0;
    if( in.q_ks!=0 && in.q_ks!=in.q ) {
        // R4-1: external key switch at Q' = q_ks with the gadget gq at Q' (see the header comment)
        const double s = std::pow(static_cast<double>(in.q)/static_cast<double>(in.q_ks), 2.0);
        b.q_ks        = in.q_ks;
        b.ks_scale    = s;
        b.E_ms1       = s*(1.0 + dN*fv)/12.0;
        b.E_ms2       = dn*in.vF/12.0;
        b.E_ks_gadget = s*(dn*dN*static_cast<double>(gq.L)*gamma2(static_cast<uint32_t>(gq.logb))*in.sigma2);
        b.E_ks_drop   = s*(dN*(std::ldexp(1.0, 2*static_cast<int>(gq.drop))/12.0)*fv);
        b.E_ms        = b.E_ms1 + b.E_ms2;
        b.E_ks        = b.E_ks_gadget + b.E_ks_drop;
    }

    const double hh = static_cast<double>(h);
    b.blind_paper     = b.E_acc0 + hh*static_cast<double>(lpos+1)*b.dE_ep + hh*static_cast<double>(lpos)*b.E_ksaut;
    b.blind_corrected = b.E_acc0 + hh*static_cast<double>(lpos+1)*b.dE_ep + b.E_ksaut;
    b.E_paper     = b.scale*b.blind_paper     + b.E_ms + b.E_ks;
    b.E_corrected = b.scale*b.blind_corrected + b.E_ms + b.E_ks;

    const double layers2 = static_cast<double>((lpos+1)/2);
    const double last1   = static_cast<double>((lpos+1)%2);
#ifdef P2_DERIVE_K0
    const double units = 6.0;
#else
    const double units = 4.0;
#endif
    b.blind_p2 = b.E_acc0 + hh*(units*layers2 + last1)*b.dE_ep + last1*b.E_ksaut;
    b.E_p2     = b.scale*b.blind_p2 + b.E_ms + b.E_ks;
    if( in.layers ) {
        // R4-3: the schedule's bracket (header comment), summed layer by layer in schedule order as noise_model.py
        // does; every other term (paper / corrected models, dE_ep of gQ, the KS terms) stays as above
        double sum = 0, dropped = 0;
        for( const LayerTerm& t : *in.layers ) {
            double digit = 0, drop = 0;
            layer_noise(t, dN, in.s2, fv, digit, drop);
            sum     += digit + drop;
            dropped += drop;
        }
        b.E_layers  = hh*sum;
        b.E_dropped = hh*dropped;
        b.blind_p2  = b.E_acc0 + b.E_layers + (in.layers_tail ? b.E_ksaut : 0.0);
        b.E_p2      = b.scale*b.blind_p2 + b.E_ms + b.E_ks;
    }
    return b;
}

// the original positional interface (tests use it), a thin wrapper: same arithmetic
inline Budget budget(size_t n_, uint64_t q_, size_t N_, uint64_t Q_, uint64_t h, size_t lpos,
                     const helper::Gadget& gQ, const helper::Gadget& gAut, const helper::Gadget& gq,
                     double s2, double v=0.5, double sigma2=0.5, uint64_t p_msg=2)
{
    ModelInputs in;
    in.n = n_;  in.q = q_;  in.N = N_;  in.Q = Q_;  in.h = h;  in.lpos = lpos;
    in.gQ = &gQ;  in.gAut = &gAut;  in.gq = &gq;
    in.s2 = s2;  in.v = v;  in.sigma2 = sigma2;  in.p_msg = p_msg;
    return budget(in);
}

// log2 of erfc(t/sqrt(2E)), with an asymptotic expansion once erfc underflows
inline double log2_erfc_threshold(double t, double E) {
    const double x = t / std::sqrt(2.0*E);
    const double p = std::erfc(x);
    if( p>1e-300 ) return std::log2(p);
    const double ln = -x*x - std::log(x*std::sqrt(M_PI)) + std::log1p(-1.0/(2*x*x) + 3.0/(4*x*x*x*x));
    return ln / std::log(2.0);
}

// NAND (paper): log2 of erfc((q/16 - 5/4)/sqrt(2E))
inline double log2_pfail(double E, uint64_t q_) {
    return log2_erfc_threshold(static_cast<double>(q_)/16.0 - 1.25, E);
}

// P3-A: NAND with the two-key switch (E_eff = E_out + V_2k/4; = log2_pfail with one key)
inline double log2_pfail_nand(const Budget& b, double E_out, uint64_t q_) {
    return log2_pfail(E_out + b.V_2k/4.0, q_);
}

// P3-C: a LUT output read by the next bootstrap (kappa outputs summed), see the header comment
inline double log2_pfail_lut(const Budget& b, double E_out, uint64_t q_, double kappa=1.0) {
    return log2_erfc_threshold(static_cast<double>(q_)/(4.0*static_cast<double>(b.p)), kappa*E_out + b.E_round + b.V_2k);
}

// P3-A: variance of the two-key switch, n W (sigma_e^2 + 1/12) (NAF digits). R4 final (V5): gen_two_key_ksk() draws
// llround(N(0, sigma_e^2)), and the rounding adds 1/12 to the variance of every error. 0 without the switch
// (sigma_e <= 0), as two_key_variance() of noise_model.py
inline double two_key_variance(size_t n_, double sigma_e, uint64_t q_) {
    if( !(sigma_e>0) ) return 0.0;
    return static_cast<double>(n_)*helper::naf_weight_mean(q_)*(sigma_e*sigma_e + 1.0/12.0);
}

// P3-A: the largest sigma_e whose switch noise keeps p_fail <= 2^target (0 if E_out alone misses it). R4-4: a LUT
// output read in a sum of kappa outputs (LUT_KAPPA; the NAND formula has no kappa). The bisection finds the largest
// V; R4 final (V5): sigma_e = sqrt(max(0, V/(n W) - 1/12)), the inverse of two_key_variance(), 0 when even the
// rounding alone (n W/12) misses the target (noise_model.py's two_key_sigma_for() bisects on sigma_e: same value)
inline double two_key_sigma_for(const Budget& b, double E_out, size_t n_, uint64_t q_, double target, bool lut,
                                double kappa = 1.0)
{
    Budget t = b;
    auto lp = [&](double V) { t.V_2k = V; return lut ? log2_pfail_lut(t, E_out, q_, kappa) : log2_pfail_nand(t, E_out, q_); };
    if( lp(0.0) > target ) return 0.0;
    double lo = 0.0, hi = 1.0;
    while( lp(hi) <= target ) hi *= 2.0;
    for( int it=0; it<200; it++ ) {
        const double mid = 0.5*(lo+hi);
        (lp(mid) <= target ? lo : hi) = mid;
    }
    const double nW = static_cast<double>(n_)*helper::naf_weight_mean(q_);
    return std::sqrt(std::max(0.0, lo/nW - 1.0/12.0));
}

// R4-4 (design_presets 4.2): the floor of sigma_e, sigma_min = max(1, q / 2^b) (TWO_KEY_QSIGMA_BITS=b; GP25's level
// is b = 15); b = 0 (unset): 1
inline double two_key_sigma_floor(uint64_t q_, unsigned qsigma_bits)
{
    if( qsigma_bits==0 ) return 1.0;
    return std::max(1.0, static_cast<double>(q_)/std::ldexp(1.0, static_cast<int>(qsigma_bits)));
}

// R4-4: sigma_e of a two-key build: sigma_set (TWO_KEY_SIGMA) if > 0, else the largest within 2^target for a sum of
// kappa outputs (LUT; NAND ignores kappa); ok iff the result is >= the floor (with qsigma_bits = 0: sigma >= 1)
struct TwoKeyChoice { double sigma = 0, sigma_auto = 0, sigma_min = 1; bool ok = false; };
inline TwoKeyChoice choose_two_key_sigma(const Budget& b, double E_out, size_t n_, uint64_t q_, double target, bool lut,
                                         double kappa, double sigma_set, unsigned qsigma_bits)
{
    TwoKeyChoice c;
    c.sigma_min = two_key_sigma_floor(q_, qsigma_bits);
    if( sigma_set>0 ) {
        c.sigma = sigma_set;
        c.ok = c.sigma>=c.sigma_min;
    } else {
        c.sigma_auto = two_key_sigma_for(b, E_out, n_, q_, target, lut, kappa);
        c.sigma = c.sigma_auto;
        c.ok = c.sigma_auto>=c.sigma_min;
    }
    return c;
}

inline void print(const Budget& b, uint64_t q_) {
    printf("  noise model (variances; P0-C):\n");
    printf("    E_ACC0=%.4g  dE_ep=%.4g  E_ksaut=%.4g  E_ms=%.4g  E_ks=%.4g  (q/Q)^2=%.4g\n",
           b.E_acc0, b.dE_ep, b.E_ksaut, b.E_ms, b.E_ks, b.scale);
    if( b.q_ks ) {
        printf("    E_ms and E_ks are raised-mode terms (R4-1, key switch at Q'=%lu, (q/Q')^2=%.4g): E_ms = %.4g (Q -> Q' "
               "rounding) + %.4g (Q' -> q rounding, n vF/12); E_ks = %.4g (KSK noise) + %.4g (dropped bits)\n",
               static_cast<unsigned long>(b.q_ks), b.ks_scale, b.E_ms1, b.E_ms2, b.E_ks_gadget, b.E_ks_drop);
    }
    printf("    paper model     : sigma=%9.1f  p_fail=2^%.1f\n", std::sqrt(b.E_paper), log2_pfail(b.E_paper, q_));
    printf("    corrected model : sigma=%9.1f  p_fail=2^%.1f   (E_ksaut counted once)\n",
           std::sqrt(b.E_corrected), log2_pfail(b.E_corrected, q_));
    printf("    P2 model        : sigma=%9.1f  p_fail=2^%.1f   (2-bit selection)\n",
           std::sqrt(b.E_p2), log2_pfail(b.E_p2, q_));
    if( b.p!=2 ) printf("    (p_fail above: NAND threshold q/16 - 5/4; the LUT threshold follows)\n");
}

// P3-C: the LUT failure probability for the model used by this build (E_out). R4-4: with a kappa other than 1 or 2
// (LUT_KAPPA) the p_fail line also gives the sum of kappa outputs
inline void print_lut(const Budget& b, double E_out, uint64_t q_, const char* label, double kappa = 1.0) {
    printf("  LUT model (P3-C, p=%lu, %s): sigma=%.1f, half box q/(4p)=%.0f, rounding to Z_2N sigma=%.1f\n",
           static_cast<unsigned long>(b.p), label, std::sqrt(E_out), static_cast<double>(q_)/(4.0*b.p), std::sqrt(b.E_round));
    if( kappa==1.0 || kappa==2.0 ) {
        printf("    p_fail per output read by the next bootstrap: 2^%.1f (alone), 2^%.1f (sum of two outputs)\n",
               log2_pfail_lut(b, E_out, q_, 1.0), log2_pfail_lut(b, E_out, q_, 2.0));
    } else {
        printf("    p_fail per output read by the next bootstrap: 2^%.1f (alone), 2^%.1f (sum of two outputs), 2^%.1f (sum of %g "
               "outputs, LUT_KAPPA)\n", log2_pfail_lut(b, E_out, q_, 1.0), log2_pfail_lut(b, E_out, q_, 2.0),
               log2_pfail_lut(b, E_out, q_, kappa), kappa);
    }
}

// R4-0 (moved here from main.cpp by R4-4, unchanged): exact equal-tailed 95% interval [lo, hi] of a
// Poisson(lambda) count: P(X < lo) <= 2.5% and P(X > hi) <= 2.5%
inline std::pair<uint64_t, uint64_t> poisson_interval95(double lambda)
{
    if( !(lambda>0) ) return {0, 0};
    const double log_l = std::log(lambda);
    const uint64_t stop = static_cast<uint64_t>(lambda + 40.0*std::sqrt(lambda) + 100.0);
    double cdf = 0;
    uint64_t lo = 0;
    bool have_lo = false;
    for( uint64_t x=0; ; x++ ) {
        cdf += std::exp(static_cast<double>(x)*log_l - lambda - std::lgamma(static_cast<double>(x)+1.0));
        if( !have_lo && cdf>0.025 ) { lo = x; have_lo = true; }
        if( cdf>=0.975 || x>=stop ) return {lo, x};
    }
}

// R4-4: the same with tail probability `tail` on each side, P(X < lo) <= tail and P(X > hi) <= tail
// (FAILURE_PROBABILITY: 0.005, a 99% interval; the tests: 0.0005)
inline std::pair<uint64_t, uint64_t> poisson_interval(double lambda, double tail)
{
    if( !(lambda>0) ) return {0, 0};
    const double log_l = std::log(lambda);
    const uint64_t stop = static_cast<uint64_t>(lambda + 40.0*std::sqrt(lambda) + 100.0);
    double cdf = 0;
    uint64_t lo = 0;
    bool have_lo = false;
    for( uint64_t x=0; ; x++ ) {
        cdf += std::exp(static_cast<double>(x)*log_l - lambda - std::lgamma(static_cast<double>(x)+1.0));
        if( !have_lo && cdf>tail ) { lo = x; have_lo = true; }
        if( cdf>=1.0-tail || x>=stop ) return {lo, x};
    }
}

// R4-4: P(|X| > t) for X ~ N(mu, s^2): a LUT output whose error is X decrypts to the wrong value (half box
// t = q/(4p)); the formula of NoiseStats::pr_fail_gaussian
inline double lut_dec_prob(double mu, double s, double t)
{
    if( !(s>0) ) return std::abs(mu)>t ? 1.0 : 0.0;
    return 0.5*( std::erfc((t-mu)/(s*std::sqrt(2.0))) + std::erfc((t+mu)/(s*std::sqrt(2.0))) );
}

// R4-4: P(|X + Z| > t, |X| <= t) / P(|X| <= t) for X ~ N(mu, s^2), Z ~ N(0, sz^2): the next bootstrap misreads an
// input whose own decryption was right (X its error, Z the rounding to Z_2N and the two-key switch, sz^2 =
// E_round + V_2k). The integral of phi((x - mu)/s)/s [Q((t - x)/sz) + Q((t + x)/sz)] over [-t, t], Q(y) =
// erfc(y/sqrt 2)/2, by the midpoint rule with 20000 equal steps.
inline double lut_misread_prob(double mu, double s, double sz, double t)
{
    if( !(s>0) || !(sz>0) || !(t>0) ) return 0.0;
    const int steps = 20000;
    const double h = 2.0*t/steps;
    const double inv_s = 1.0/s, inv_sz2 = 1.0/(sz*std::sqrt(2.0));
    const double norm = 1.0/(s*std::sqrt(2.0*M_PI));
    double sum = 0.0;
    for( int i=0; i<steps; i++ ) {
        const double x = -t + (static_cast<double>(i)+0.5)*h;
        const double u = (x-mu)*inv_s;
        const double dens = norm*std::exp(-0.5*u*u);
        sum += dens*0.5*( std::erfc((t-x)*inv_sz2) + std::erfc((t+x)*inv_sz2) );
    }
    const double inside = 1.0 - lut_dec_prob(mu, s, t);
    return inside>0 ? sum*h/inside : 0.0;
}

}  // namespace noise

#endif

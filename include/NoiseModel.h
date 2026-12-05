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
//---------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include "helper.h"

namespace noise {

inline double gamma2(uint32_t w) { return (std::ldexp(1.0, 2*static_cast<int>(w)) + 2.0) / 12.0; }

inline double gadget_gamma2_sum(const helper::Gadget& g) {
    double s = 0;
    for( auto w : g.width ) s += gamma2(w);
    return s;
}

struct Budget {
    double scale;       // (q/Q)^2
    double E_acc0, dE_ep, E_ksaut, E_ms, E_ks;
    double blind_paper, blind_corrected;   // bracket terms, before scaling
    double E_paper, E_corrected;
    // P2: 2-bit layers add `units` external-product noises each (4, or 6 with K_0 derived),
    // an odd last 1-bit layer one more plus at most one automorphism key switch
    double blind_p2 = 0, E_p2 = 0;
};

inline Budget budget(size_t n_, uint64_t q_, size_t N_, uint64_t Q_, uint64_t h, size_t lpos,
                     const helper::Gadget& gQ, const helper::Gadget& gAut, const helper::Gadget& gq,
                     double s2, double v=0.5, double sigma2=0.5)
{
    Budget b{};
    const double dn = static_cast<double>(n_), dN = static_cast<double>(N_);
    b.scale   = std::pow(static_cast<double>(q_)/static_cast<double>(Q_), 2.0);
    b.E_acc0  = 4.0*dN*v;
    b.dE_ep   = dN*s2*gadget_gamma2_sum(gQ);
    b.E_ksaut = dN*s2*gadget_gamma2_sum(gAut);
    b.E_ms    = 1.0 + 16.0*dN*v;
    b.E_ks    = dn*dN*static_cast<double>(gq.L)*gamma2(static_cast<uint32_t>(gq.logb))*sigma2
              + dN*(std::ldexp(1.0, 2*static_cast<int>(gq.drop))/12.0)*16.0*v;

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
    return b;
}

// log2 of erfc((q/16 - 5/4)/sqrt(2E)), with an asymptotic expansion once erfc underflows
inline double log2_pfail(double E, uint64_t q_) {
    const double x = (static_cast<double>(q_)/16.0 - 1.25) / std::sqrt(2.0*E);
    const double p = std::erfc(x);
    if( p>1e-300 ) return std::log2(p);
    const double ln = -x*x - std::log(x*std::sqrt(M_PI)) + std::log1p(-1.0/(2*x*x) + 3.0/(4*x*x*x*x));
    return ln / std::log(2.0);
}

inline void print(const Budget& b, uint64_t q_) {
    printf("  noise model (variances; P0-C):\n");
    printf("    E_ACC0=%.4g  dE_ep=%.4g  E_ksaut=%.4g  E_ms=%.4g  E_ks=%.4g  (q/Q)^2=%.4g\n",
           b.E_acc0, b.dE_ep, b.E_ksaut, b.E_ms, b.E_ks, b.scale);
    printf("    paper model     : sigma=%9.1f  p_fail=2^%.1f\n", std::sqrt(b.E_paper), log2_pfail(b.E_paper, q_));
    printf("    corrected model : sigma=%9.1f  p_fail=2^%.1f   (E_ksaut counted once)\n",
           std::sqrt(b.E_corrected), log2_pfail(b.E_corrected, q_));
    printf("    P2 model        : sigma=%9.1f  p_fail=2^%.1f   (2-bit selection)\n",
           std::sqrt(b.E_p2), log2_pfail(b.E_p2, q_));
}

}  // namespace noise

#endif

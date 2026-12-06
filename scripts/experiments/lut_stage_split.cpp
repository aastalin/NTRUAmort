// Stage split of the LUT bootstrap error (P3-C noise check; docs/IMPROVEMENTS.md, section 5).
// For one key set and p (argv[1], default 4): blind-rotation error in the Q domain, the error
// accumulated through the modulus switch, and the external key switch split into the rounding
// term of the approximate gadget (sum_i eps_i f_Q[i]) and the KSK-noise term, each against the
// corresponding term of include/NoiseModel.h. Research harness, not part of the build.
//
// Build (n=4096, VAR8, from the repository root, HEXL in /usr/local):
//   g++ -O2 -std=gnu++20 -DACC_PARAM_VAR8 -DCONFIG_AMORTIZED_4096 -DMSG_BITS=1 -DBENCH_ITERS=1 \
//       -DFAIL_KEYS=1 -DFAIL_TRIALS=1 -Iinclude -I/usr/local/include scripts/experiments/lut_stage_split.cpp \
//       src/NTRU.cpp src/P2.cpp -L/usr/local/lib -lhexl -o lut_stage_split
//   ./lut_stage_split 8 1      # p = 8, one trial
#include <cstdio>
#include <cstring>
#include <cmath>
#include "NTRU.h"
#include "NoiseModel.h"

static int64_t centred(uint64_t v, uint64_t m) { return v > m/2 ? (int64_t)v - (int64_t)m : (int64_t)v; }

int main(int argc, char** argv) {
    const uint64_t p = argc > 1 ? std::stoull(argv[1]) : 4;
    const int trials = argc > 2 ? std::atoi(argv[2]) : 2;
    AmortizedScheme s;
    s.set_message_modulus(p);
    s.gen_sk_key();
    s.gen_evk_key((5*q+4)/8);
    s.gen_gadget_matrix(amortized_bq, amortized_dropq, acc_gadget_widths, aut_gadget_widths);
    s.gen_bs_key((Q+2)/4);
    s.gen_ks_key();
    s.gen_automorphism_ks_key();
    s.prepare_ntt_keys();
    auto model = noise::budget(n, q, N, Q, hamming, l_pos, s.gadget_Q, s.gadget_aut, s.gadget_q, acc_noise.variance(), 0.5, 0.5, p);

    // f_Q centred
    const Poly& fQ = s.get_acc_sk();
    std::vector<int64_t> fq(N);
    for (size_t i = 0; i < N; i++) fq[i] = centred(fQ[i], Q);

    double ss_br = 0, ss_ms = 0, ss_ks = 0, ss_out = 0, ss_brq = 0; size_t cnt = 0;
    double sum_br = 0;
    for (int t = 0; t < trials; t++) {
        Poly m = generate_random_message(n, q, p);
        auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
        auto lut = s.make_lut(random_lut_table(p, true));
        Poly scaled = s.scale_to_exponent(ct);
        intel::hexl::AlignedVector64<uint64_t> acc_mem(n*N), buf_mem(n*N);
        uint64_t* acc = acc_mem.data(); uint64_t* buf = buf_mem.data();
        const size_t wrap = s.first_wrapping_acc();
        for (size_t k = 0; k < n; k++) std::memcpy(acc + k*N, k < wrap ? lut.tv_ntt.data() : lut.tv_wrap_ntt.data(), N*8);
        for (size_t i = 0; i < hamming; i++) {
            s.sign_rotate_ntt(acc, scaled, s.get_bsk_sgn()[i]);
            s.mpmul_ntt(acc, buf, s.get_bsk_pos()[i], s.get_ksk_aut());
        }
        // Q-domain phase of (ACC_k + offset) and its modulus switch, per slot
        std::vector<uint64_t> coeff(N);
        std::vector<int64_t> ph_ms(n);
        for (size_t k = 0; k < n; k++) {
            s.get_engine_Q().ComputeInverse(coeff.data(), acc + k*N, 1, 1);
            for (auto& c : coeff) c = (c + lut.offset) % Q;
            // constant coefficient of coeff * f_Q (negacyclic), exact in __int128
            __int128 a = (__int128)coeff[0] * fq[0];
            for (size_t i = 1; i < N; i++) a -= (__int128)coeff[N-i] * fq[i];
            int64_t phQ = (int64_t)(((a % (__int128)Q) + Q) % Q);
            const uint64_t L = lut.table[m[k]];
            const int64_t centreQ = (int64_t)((Q*L + p) / (2*p));
            int64_t eQ = centred((uint64_t)((phQ - centreQ + (int64_t)Q) % (int64_t)Q), Q);
            ss_br += (double)eQ*eQ; sum_br += eQ;
            ss_brq += std::pow((double)eQ * (double)q / (double)Q, 2);
            // modulus switch to q, phase with the centred f_Q (as the external KS uses it)
            __int128 b = 0;
            for (size_t i = 0; i < N; i++) {
                const uint64_t cq = (uint64_t)(((__int128)coeff[(N-i)%N] * q * 2 + Q) / (2*(__int128)Q)) % q;   // round
                const int64_t sgn = (i == 0) ? 1 : -1;
                b += (__int128)sgn * (__int128)cq * fq[i];
            }
            int64_t phq = (int64_t)(((b % (__int128)q) + q) % q);
            const int64_t centreq = (int64_t)((q*L + p) / (2*p));
            int64_t eq = centred((uint64_t)((phq - centreq + (int64_t)q) % (int64_t)q), q);
            ph_ms[k] = eq;
            ss_ms += (double)eq*eq;
        }
        // external KS split: rounding of the approximate gadget times f_Q, and the rest
        if (t == 0) {
            std::vector<Poly> res = create_poly_vector(n, N, q);
            Poly cf(N, Q);
            for (size_t k = 0; k < n; k++) {
                s.get_engine_Q().ComputeInverse(cf.data(), acc + k*N, 1, 1);
                cf += lut.offset;
                s.modulusSwitching(res[k], cf, q);
            }
            std::vector<__int128> R(n, 0);
            std::vector<Poly> dec = create_poly_vector(s.l_q, n, q);
            Poly pi(n, q);
            double sum_e2 = 0, sum_e = 0; size_t ne = 0;
            for (size_t i = 0; i < N; i++) {
                for (size_t k = 0; k < n; k++) {
                    const uint64_t v = (i == 0) ? res[k][0] : res[k][N-i];
                    pi[k] = (i == 0 || v == 0) ? v : q - v;
                }
                helper::gadget_decomposition(dec, pi, s.gadget_q);
                for (size_t k = 0; k < n; k++) {
                    __int128 rep = 0;
                    for (size_t j = 0; j < s.l_q; j++) rep += (__int128)centred(dec[j][k], q) * (__int128)s.gadget_q.mat[j];
                    int64_t eps = centred((uint64_t)((((__int128)pi[k] - rep) % (__int128)q + q) % q), q);
                    sum_e2 += (double)eps*eps; sum_e += eps; ne++;
                    R[k] += (__int128)eps * fq[i];
                }
            }
            double ssR = 0; for (size_t k = 0; k < n; k++) ssR += (double)R[k]*(double)R[k];
            printf("  rounding eps: mean %.3f, E[eps^2] %.2f (uniform width 2^%lu: %.2f); E[f_Q^2] %.2f (model %.2f)\n",
                   sum_e/ne, sum_e2/ne, s.gadget_q.drop, (std::ldexp(1.0, 2*(int)s.gadget_q.drop)-1)/12.0,
                   [&]{ double a=0; for (size_t i=1;i<N;i++) a += (double)fq[i]*fq[i]; return a/(N-1); }(), 2.0*p*p);
            printf("  rounding part sum_i eps_i f_Q[i]: rms %.0f, model sqrt(N 4^drop/12 4p^2 v) %.0f\n",
                   std::sqrt(ssR/n), std::sqrt(N*(std::ldexp(1.0, 2*(int)s.gadget_q.drop)/12.0)*2.0*p*p));
            Poly out0 = s.keySwitching(res);
            auto ph0 = s.phase(out0);
            double ssG = 0, ssK = 0;
            for (size_t k = 0; k < n; k++) {
                // phase of the switched ct minus the exact phase sum_i pi_i f_Q[i] (mod q): KS error
                __int128 b = 0;
                for (size_t i = 0; i < N; i++) {
                    const uint64_t v = (i == 0) ? res[k][0] : res[k][N-i];
                    const int64_t piv = (i == 0 || v == 0) ? (int64_t)v : (int64_t)(q - v);
                    b += (__int128)piv * fq[i];
                }
                const int64_t exact = (int64_t)(((b % (__int128)q) + q) % q);
                int64_t eks = centred((uint64_t)((((int64_t)ph0[k] - exact) % (int64_t)q + (int64_t)q) % (int64_t)q), q);
                ssK += (double)eks*eks;
                const double g = (double)eks + (double)R[k];
                ssG += g*g;
            }
            printf("  KS error rms %.0f; minus the rounding part: rms %.0f, model sqrt(n N l_q gamma^2 sigma^2) %.0f\n",
                   std::sqrt(ssK/n), std::sqrt(ssG/n), std::sqrt((double)n*N*s.l_q*noise::gamma2((uint32_t)s.gadget_q.logb)*0.5));
        }
        Poly out = s.finalize_ntt(acc, lut.offset);
        auto ph = s.phase(out);
        for (size_t k = 0; k < n; k++) {
            const uint64_t L = lut.table[m[k]];
            const int64_t centreq = (int64_t)((q*L + p) / (2*p));
            int64_t eo = centred((uint64_t)((ph[k] - centreq + (int64_t)q) % (int64_t)q), q);
            ss_out += (double)eo*eo;
            const double eks = (double)(eo - ph_ms[k]);
            ss_ks += eks*eks;
            cnt++;
        }
    }
    const double scale = model.scale;
    printf("p=%lu n=%lu  slots=%zu\n", p, n, cnt);
    printf("  blind rotation (Q domain): rms %.0f (mean %.0f), model sqrt(bracket) %.0f, ratio %.3f\n",
           std::sqrt(ss_br/cnt), sum_br/cnt, std::sqrt(model.blind_corrected), std::sqrt(ss_br/cnt/model.blind_corrected));
    printf("  ... scaled to q: rms %.0f\n", std::sqrt(ss_brq/cnt));
    printf("  after modulus switch (q domain): rms %.0f; model sqrt(scale*bracket + E_ms) %.0f\n",
           std::sqrt(ss_ms/cnt), std::sqrt(scale*model.blind_corrected + model.E_ms));
    printf("  external KS part: rms %.0f; model sqrt(E_ks) %.0f\n", std::sqrt(ss_ks/cnt), std::sqrt(model.E_ks));
    printf("  output: rms %.0f; model %.0f; ratio %.3f\n", std::sqrt(ss_out/cnt), std::sqrt(model.E_corrected), std::sqrt(ss_out/cnt/model.E_corrected));
    return 0;
}

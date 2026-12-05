#include <iostream>
#include <type_traits>
#include "NTRU.h"
#include "NoiseModel.h"
#ifdef ENABLE_PROFILE
#include "ProfileReport.h"
#endif
#ifdef RUN_TESTS
#include "Tests.h"
#endif

#ifndef BENCH_ITERS
#define BENCH_ITERS 1
#endif
const int iter = BENCH_ITERS;   // timed bootstraps per BOOTSTRAP run (cmake -DBENCH_ITERS=)

#ifndef FAIL_TRIALS
#define FAIL_TRIALS 100
#endif

// P3-C: message bits k (cmake -DMSG_BITS=k). 1 = the binary NAND experiments; k >= 2 = lookup
// tables on Z_p, p = 2^k, with a padding bit
#ifndef MSG_BITS
#define MSG_BITS 1
#endif
const uint64_t MSG_P = uint64_t(1) << MSG_BITS;

// P3-A: two keys (cmake -DTWO_KEY=ON); sigma_e of the switching key (0 = the largest one that
// keeps the predicted p_fail at 2^-64)
#ifndef TWO_KEY_SIGMA
#define TWO_KEY_SIGMA 0
#endif
const double TWO_KEY_TARGET = -64.0;
const char* BOLD_CYAN  = "\033[1;36m";
const char* BOLD_WHITE = "\033[1;37m";
const char* BR_YELLOW  = "\033[93m";
const char* GREEN      = "\033[32m";
const char* RED        = "\033[91m";
const char* YELLOW     = "\033[33m";
const char* RESET      = "\033[0m";
const char* LINE       = "--------------------------------------------------";


//---------------------------
//   Bootstrapping (native)
//---------------------------

void benchmark_native_bootstrapping()
{
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Start Native Bootstrapping", RESET);

    NativeScheme scheme;
    uint64_t delta_q   = (q+2) / 4;
    uint64_t delta_Q   = (Q+2) / 4;
    uint64_t delta_evk = (5*q+4) / 8;

    Timer timer("Total");

    printf("\n%s%s%s\n", BR_YELLOW, "Key Generation ...", RESET);

    auto t0 = timer.GetElapsedMicroseconds();
    scheme.gen_sk_key();
    scheme.gen_evk_key(delta_evk);
    scheme.gen_gadget_matrix(native_bq, native_bQ, 0, 0);
    scheme.gen_bs_key(delta_Q);
    scheme.gen_ks_key();
    auto t1 = timer.GetElapsedMicroseconds();

    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    scheme.get_sk().print("  > f ");
    scheme.get_sk_inv().print("  > f'");
    printf("  Accumulator scheme: N=%lu, Q=%lu\n", N, Q);
    scheme.get_acc_sk().print("  > f_bs ");
    scheme.get_acc_inv().print("  > f'_bs");

    printf("\n%s%s%s\n", BR_YELLOW, "Sampling ...", RESET);

    Poly pt_a = generate_random_binary(n, q);
    Poly pt_b = generate_random_binary(n, q);

    Poly gt(n, q);
    for( size_t i=0; i<n; i++ ) gt[i] = (pt_a[i]+pt_b[i])<2 ? 1 : 0;

    auto t2 = timer.GetElapsedMicroseconds();
    auto ct_a  = scheme.encrypt(pt_a, delta_q);
    auto ct_b  = scheme.encrypt(pt_b, delta_q);

    auto t3 = timer.GetElapsedMicroseconds();
    auto out = scheme.nand(ct_a, ct_b);
    auto t4 = timer.GetElapsedMicroseconds();

    printf("\n%s%s%d%s%s\n", BR_YELLOW, "Bootstrapping (iteration: ", iter, ") ...", RESET);

    Poly bs(n, q);

#ifdef ENABLE_PROFILE
    scheme.reset_ep_count();
    prof::reset();
#endif

    std::vector<double> t_iter;
    auto t5 = timer.GetElapsedMicroseconds();
    for( size_t i=0; i<iter; i++ ) {
        auto s = timer.GetElapsedMicroseconds();
        bs = scheme.bootstrapping(out);
        t_iter.push_back(static_cast<double>(timer.GetElapsedMicroseconds()-s));
    }
    auto t6 = timer.GetElapsedMicroseconds();

    auto f   = scheme.get_sk();
    auto res = poly_mul(bs, f, n, q);
    for( size_t i=0; i<res.size(); i++ ) {
        res[i] = ((4*res[i] + q/2) / q ) % 2;
    }

    bool is_passed = equal(gt, res);
    double t_keygen  = (double)(t1-t0);
    double t_encrypt = (double)(t3-t2)/2.0;
    double t_he_nand = (double)(t4-t3);
    double t_bs      = (double)(t6-t5);

    printf("\n%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s | %-12s | %-12s%s\n", BOLD_WHITE, "Operation", "Time (us)", "Time (ms)", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);

    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "KeyGen", RESET, t_keygen, t_keygen/1000.0);
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Encrypt", RESET, t_encrypt, t_encrypt/1000.0);
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Hom. NAND", RESET, t_he_nand, t_he_nand/1000.0);

    printf("%s%s (n=%d):%s\n", BOLD_WHITE, "Bootstrap", iter, RESET);
    printf("  %-18s | %12.2f | %12.4f\n", "Latency", t_bs/iter, (t_bs/iter)/1000.0);
    printf("  %-18s | %12.2f | %12.4f\n", "Amortized", t_bs/(n*iter), (t_bs/(n*iter))/1000.0);
    if( iter>1 ) {
        double m1 = 0, m2 = 0, lo = t_iter[0], hi = t_iter[0];
        for( double t : t_iter ) { m1 += t; m2 += t*t; lo = std::min(lo, t); hi = std::max(hi, t); }
        m1 /= iter;
        const double sd = std::sqrt(std::max(0.0, m2/iter - m1*m1));
        printf("  %-18s | %12.2f | %12.4f   (std %.4f ms, min %.4f, max %.4f over %d runs)\n", "Amortized (stats)",
               m1/n, m1/n/1000.0, sd/n/1000.0, lo/n/1000.0, hi/n/1000.0, iter);
    }

#ifdef ENABLE_PROFILE
    uint64_t ep_total = scheme.get_ep_count()       / iter;
    uint64_t ep_sign  = scheme.get_ep_count_sign()  / iter;
    uint64_t ep_mpmul = scheme.get_ep_count_mpmul() / iter;
    uint64_t ep_aut   = scheme.get_ep_count_aut()   / iter;
    uint64_t ep_ks    = scheme.get_ep_count_ks()    / iter;
    printf("%s%s:%s\n", BOLD_WHITE, "External Products (\u5916\u7a4d)", RESET);
    printf("  %-18s | %12lu\n", "Total / bootstrap", ep_total);
    if( ep_sign )  printf("  %-18s | %12lu\n", "  - sign_rotate (l_Q)", ep_sign);
    if( ep_mpmul ) printf("  %-18s | %12lu\n", "  - mpmul (l_Q)", ep_mpmul);
    if( ep_aut )   printf("  %-18s | %12lu\n", "  - autKeySwitch (l_aut)", ep_aut);
    if( ep_ks )    printf("  %-18s | %12lu\n", "  - keySwitch (l_q)", ep_ks);
    printf("  %-18s | %12.4f\n", "Amortized / slot", (double)ep_total/(double)n);
    prof::print_report(t_bs, static_cast<double>(n*iter),
                       static_cast<double>(scheme.get_ep_count()-scheme.get_ep_count_ks()), N, Q, n, q);
#endif

    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s%s : %s%s%s\n", BOLD_WHITE, "Verification", RESET, is_passed ? GREEN : RED, is_passed ? "✔ PASS" : "✘ FAIL", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
}


// ksk_aut is needed by the 1-bit blind rotation, and by P2 only for an odd last 1-bit layer
bool needs_ksk_aut(const AmortizedScheme& scheme) {
#if defined(BLIND_ROTATION_P2)
    return scheme.p2_has_last();
#else
    (void)scheme;
    return true;
#endif
}


// model of this build: P2 or the corrected one, with the message modulus and the two-key switch
noise::Budget build_model(AmortizedScheme& scheme, double* E_build=nullptr)
{
    auto b = noise::budget(n, q, N, Q, hamming, l_pos, scheme.gadget_Q, scheme.gadget_aut, scheme.gadget_q,
                           acc_noise.variance(), 0.5, 0.5, scheme.message_modulus());
    if( scheme.two_key() && scheme.two_key_sigma()>0 ) {
        b.V_2k = noise::two_key_variance(n, scheme.two_key_sigma(), q);
    }
#if defined(BLIND_ROTATION_P2)
    if( E_build ) *E_build = b.E_p2;
#else
    if( E_build ) *E_build = b.E_corrected;
#endif
    return b;
}

// keygen steps shared by every experiment: message modulus and two-key mode before gen_sk_key()
void pre_keygen(AmortizedScheme& scheme)
{
    scheme.set_message_modulus(MSG_P);
#ifdef TWO_KEY
    scheme.set_two_key(true);
#endif
}

// P3-A: the F -> f_s switching key, after gen_gadget_matrix(); sigma_e set or chosen from the model
void setup_two_key(AmortizedScheme& scheme)
{
#ifdef TWO_KEY
    double sigma = TWO_KEY_SIGMA;
    if( !(sigma>0) ) {
        double E_build = 0;
        auto b = build_model(scheme, &E_build);
        sigma = noise::two_key_sigma_for(b, E_build, n, q, TWO_KEY_TARGET, MSG_BITS>1);
        if( !(sigma>=1.0) ) {
            // a sigma_e near 0 would give the noiseless ratio F / f_s the design forbids: refuse
            throw std::runtime_error("TWO_KEY: this parameter set leaves no room for the switch noise at p_fail 2^-64 "
                                     "(sigma_e < 1); use a set with more room (e.g. -DACC_PARAM=VAR8) or set "
                                     "-DTWO_KEY_SIGMA explicitly");
        }
    }
    scheme.gen_two_key_ksk(sigma);
#else
    (void)scheme;
#endif
}


//---------------------------
//   Parameter report (doc: "measurement and reporting")
//---------------------------

void print_parameter_report(AmortizedScheme& scheme)
{
    const char* dist_name[3] = { "ternary", "uniform", "centered binomial" };
    printf("\n%sParameters%s\n", BOLD_WHITE, RESET);
#if defined(CONFIG_AMORTIZED_1024)
    printf("  %sWARNING: n=1024 is estimated below 128-bit security; paper reproduction only%s\n", RED, RESET);
#endif
    printf("  n=%lu  N=%lu  q=%lu  Q=%lu  h=%lu  R_pos=2^%zu\n", n, N, q, Q, hamming, l_pos);
    printf("  bsk/ksk_aut noise: %s (param %u), variance %.3g\n",
           dist_name[acc_noise.kind], acc_noise.param, acc_noise.variance());
    printf("  gadgets: base (B_q=%lu, l_q=%zu, drop_q=%lu)  accumulator %s  automorphism %s\n",
           scheme.gadget_q.base, scheme.l_q, scheme.gadget_q.drop,
           helper::gadget_str(scheme.gadget_Q).c_str(), helper::gadget_str(scheme.gadget_aut).c_str());

#if defined(LEGACY_BOOTSTRAP)
    printf("  blind rotation: original implementation (LEGACY_BOOTSTRAP)\n");
#elif defined(BLIND_ROTATION_P2)
    printf("  blind rotation: P2, %zu two-bit layers%s, %zu EncV per key coefficient%s\n", scheme.p2_layers2(),
           scheme.p2_has_last() ? " + one 1-bit layer" : "", scheme.p2_encv_per_coeff(),
  #ifdef P2_DERIVE_K0
           " (K_0 of each 2-bit layer not stored: <g^-1(c),K_0> = c - P_1 - P_2 - P_3)"
  #else
           ""
  #endif
           );
#else
    printf("  blind rotation: P0 (NTT-domain accumulators, 1-bit CMux), %zu EncV per key coefficient\n", l_pos+1);
#endif
#if MSG_BITS > 1
    printf("  messages (P3-C): Z_%lu with a padding bit, phase m q/(2p); accumulator key f_Q = 1 + %lu f'\n",
           scheme.message_modulus(), 2*scheme.message_modulus());
#endif

    const double MiB = 1024.0*1024.0;
    const double ct_b   = static_cast<double>(n)*8;
#if defined(BLIND_ROTATION_P2)
    const double encv = static_cast<double>(scheme.p2_encv_per_coeff());
#else
    const double encv = static_cast<double>(l_pos+1);
#endif
    const double bsk_b  = static_cast<double>(hamming)*encv*scheme.l_Q*N*8;
    const double aut_b  = static_cast<double>(scheme.get_ksk_aut().size())*N*8;   // 0 if not generated
    const double ksk_b  = static_cast<double>(N)*scheme.l_q*n*4;   // P3-B: 32-bit words
    const double tk_b   = static_cast<double>(scheme.two_key_ksk_bytes());   // P3-A: 0 with one key
    char tk_txt[64] = "";
    if( tk_b>0 ) snprintf(tk_txt, sizeof(tk_txt), "two-key KSK %.2f MiB, ", tk_b/MiB);
    printf("  sizes (BSK, ksk_aut: 8-byte words; KSK: 4-byte words): ciphertext %.1f KiB, BSK %.2f MiB, ksk_aut %.3f MiB, KSK %.2f MiB, %skeys %.2f MiB\n",
           ct_b/1024.0, bsk_b/MiB, aut_b/MiB, ksk_b/MiB, tk_txt, (bsk_b+aut_b+ksk_b+tk_b)/MiB);

    double E_build = 0;
    auto model = build_model(scheme, &E_build);
    noise::print(model, q);
#if defined(BLIND_ROTATION_P2)
    const char* model_name = "P2 model";
#else
    const char* model_name = "corrected model";
#endif
    if( scheme.two_key() ) {
        const auto& g = scheme.two_key_gadget();
        printf("  two keys (P3-A): users and the external KSK under a dense ternary F; blind rotation under a sparse f_s (h=%lu)\n", hamming);
        printf("    switch F -> f_s: base 2, l=%zu NAF digits, sigma_e=%.2f (2^%.2f, %s), V_2k = n W sigma_e^2 = %.4g (sigma %.1f, W=%.3f)\n",
               g.L, scheme.two_key_sigma(), std::log2(scheme.two_key_sigma()),
               TWO_KEY_SIGMA>0 ? "set with TWO_KEY_SIGMA" : "largest within the p_fail target", model.V_2k, std::sqrt(model.V_2k),
               helper::naf_weight_mean(q));
        printf("    %s: p_fail with the switch 2^%.1f (without 2^%.1f); q/sigma_e = 2^%.2f\n", model_name,
               MSG_BITS>1 ? noise::log2_pfail_lut(model, E_build, q, 1.0) : noise::log2_pfail_nand(model, E_build, q),
               MSG_BITS>1 ? noise::log2_erfc_threshold(q/(4.0*model.p), E_build + model.E_round)
                          : noise::log2_pfail(E_build, q),
               std::log2(static_cast<double>(q)/scheme.two_key_sigma()));
    }
#if MSG_BITS > 1
    noise::print_lut(model, E_build, q, model_name);
    const double lp = noise::log2_pfail_lut(model, E_build, q, 1.0);
#else
    (void)model_name;
    const double lp = noise::log2_pfail_nand(model, E_build, q);
#endif
    if( lp > -64.0 ) {
        printf("  %sWARNING: predicted p_fail 2^%.1f is above the 2^-64 target%s\n", RED, lp, RESET);
    }

    printf("  security inputs (run the original estimators; nothing is estimated here):\n");
    printf("    accumulator ring, DvW estimator: N=%lu, Q=%lu, variance %.3g (noise of bsk/ksk_aut)\n",
           N, Q, acc_noise.variance());
    if( scheme.two_key() ) {
        const double se = scheme.two_key_sigma();
        printf("    base ring, user key F (ternary, P(0) = 1/2): DvW estimator n=%lu, q=%lu, variance 0.5 (key and noise alike)\n", n, q);
        printf("    base ring, sparse key f_s: Lattice Estimator n=%lu, q=%lu, secret sparse ternary weight %lu, error Gaussian "
               "sigma_e=%.2f; samples: n from K_0 alone, up to %zu n from all K_l (errors e_l - 2 e_(l-1), sigma_e sqrt 5)\n",
               n, q, hamming, se, scheme.two_key_gadget().L);
        printf("    base ring, sparse key f_s: DvW estimator n=%lu, q=%lu, variance min(h/n, sigma_e^2 + 1/2) = %.4f\n", n, q,
               std::min(static_cast<double>(hamming)/static_cast<double>(n), se*se + 0.5));
        return;
    }
    printf("    base ring, DvW estimator: n=%lu, q=%lu, variance h/n = %.4f (sparse key)\n",
           n, q, static_cast<double>(hamming)/static_cast<double>(n));
    printf("    base ring, Lattice Estimator: n=%lu, q=%lu, secret sparse ternary weight %lu, error ternary (var 0.5)\n",
           n, q, hamming);
}


//---------------------------
//   Bootstrapping (amorted)
//---------------------------

void benchmark_amortized_bootstrapping()
{
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Start Amortized Bootstrapping", RESET);

    AmortizedScheme scheme;
    uint64_t delta_q   = (q+2) / 4;
    uint64_t delta_Q   = (Q+2) / 4;
    uint64_t delta_evk = (5*q+4) / 8;

    Timer timer("Total");

    printf("\n%s%s%s\n", BR_YELLOW, "Key Generation ...", RESET);

    auto t0 = timer.GetElapsedMicroseconds();
    pre_keygen(scheme);
    scheme.gen_sk_key();
    scheme.gen_evk_key(delta_evk);
    scheme.gen_gadget_matrix(amortized_bq, amortized_dropq, acc_gadget_widths, aut_gadget_widths);
    setup_two_key(scheme);
#ifdef BLIND_ROTATION_P2
    scheme.gen_bs_key_p2(delta_Q);
#else
    scheme.gen_bs_key(delta_Q);
#endif
    scheme.gen_ks_key();
    if( needs_ksk_aut(scheme) ) scheme.gen_automorphism_ks_key();
    auto t1 = timer.GetElapsedMicroseconds();
    print_parameter_report(scheme);

    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    scheme.get_sk().print("  > f ");
    scheme.get_sk_inv().print("  > f'");
    printf("  Accumulator scheme: N=%lu, Q=%lu\n", N, Q);
    scheme.get_acc_sk().print("  > f_bs ");
    scheme.get_acc_inv().print("  > f'_bs");

    printf("\n%s%s%s\n", BR_YELLOW, "Sampling ...", RESET);

#if MSG_BITS > 1
    // P3-C: random messages in Z_p and a random lookup table
    (void)delta_q;
    const uint64_t delta_m = AmortizedScheme::msg_delta(q, MSG_P);
    Poly pt = generate_random_message(n, q, MSG_P);
    const auto lut = scheme.make_lut(random_lut_table(MSG_P, false));
    printf("  LUT on Z_%lu:", MSG_P);
    for( auto v : lut.table ) printf(" %lu", v);
    printf("\n");

    Poly gt(n, q);
    for( size_t i=0; i<n; i++ ) gt[i] = lut.table[pt[i]];

    auto t2 = timer.GetElapsedMicroseconds();
    auto out = scheme.encrypt(pt, delta_m);
    auto t3 = timer.GetElapsedMicroseconds();
    auto t4 = t3;
#else
    Poly pt_a = generate_random_binary(n, q);
    Poly pt_b = generate_random_binary(n, q);

    Poly gt(n, q);
    for( size_t i=0; i<n; i++ ) gt[i] = (pt_a[i]+pt_b[i])<2 ? 1 : 0;

    auto t2 = timer.GetElapsedMicroseconds();
    auto ct_a  = scheme.encrypt(pt_a, delta_q);
    auto ct_b  = scheme.encrypt(pt_b, delta_q);

    auto t3 = timer.GetElapsedMicroseconds();
    auto out = scheme.nand(ct_a, ct_b);
    auto t4 = timer.GetElapsedMicroseconds();
#endif

    printf("\n%s%s%d%s%s\n", BR_YELLOW, "Bootstrapping (iteration: ", iter, ") ...", RESET);

    Poly bs(n,q);

#ifdef ENABLE_PROFILE
    scheme.reset_ep_count();
    prof::reset();
#endif

    std::vector<double> t_iter;
    auto t5 = timer.GetElapsedMicroseconds();
    for( size_t i=0; i<iter; i++ ) {
        auto s = timer.GetElapsedMicroseconds();
#if MSG_BITS > 1
        bs = scheme.bootstrapping_lut(out, lut);
#else
        bs = scheme.bootstrapping(out);
#endif
        t_iter.push_back(static_cast<double>(timer.GetElapsedMicroseconds()-s));
    }
    auto t6 = timer.GetElapsedMicroseconds();

#if MSG_BITS > 1
    auto res = scheme.decrypt_msg(bs, MSG_P);
    double t_encrypt = (double)(t3-t2);
#else
    auto f   = scheme.get_sk();
    auto res = poly_mul(bs, f, n, q);
    for( size_t i=0; i<res.size(); i++ ) {
        res[i] = ((4*res[i] + q/2) / q ) % 2;
    }
    double t_encrypt = (double)(t3-t2)/2.0;
#endif

    bool is_passed = equal(gt, res);
    double t_keygen  = (double)(t1-t0);
    double t_he_nand = (double)(t4-t3);
    double t_bs      = (double)(t6-t5);

    printf("\n%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s | %-12s | %-12s%s\n", BOLD_WHITE, "Operation", "Time (us)", "Time (ms)", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);

    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "KeyGen", RESET, t_keygen, t_keygen/1000.0);
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Encrypt", RESET, t_encrypt, t_encrypt/1000.0);
#if MSG_BITS > 1
    (void)t_he_nand;
    printf("%s%s (LUT on Z_%lu, n=%d):%s\n", BOLD_WHITE, "Bootstrap", MSG_P, iter, RESET);
#else
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Hom. NAND", RESET, t_he_nand, t_he_nand/1000.0);
    printf("%s%s (n=%d):%s\n", BOLD_WHITE, "Bootstrap", iter, RESET);
#endif
    printf("  %-18s | %12.2f | %12.4f\n", "Latency", t_bs/iter, (t_bs/iter)/1000.0);
    printf("  %-18s | %12.2f | %12.4f\n", "Amortized", t_bs/(n*iter), (t_bs/(n*iter))/1000.0);
    if( iter>1 ) {
        double m1 = 0, m2 = 0, lo = t_iter[0], hi = t_iter[0];
        for( double t : t_iter ) { m1 += t; m2 += t*t; lo = std::min(lo, t); hi = std::max(hi, t); }
        m1 /= iter;
        const double sd = std::sqrt(std::max(0.0, m2/iter - m1*m1));
        printf("  %-18s | %12.2f | %12.4f   (std %.4f ms, min %.4f, max %.4f over %d runs)\n", "Amortized (stats)",
               m1/n, m1/n/1000.0, sd/n/1000.0, lo/n/1000.0, hi/n/1000.0, iter);
    }

#ifdef ENABLE_PROFILE
    uint64_t ep_total = scheme.get_ep_count()       / iter;
    uint64_t ep_sign  = scheme.get_ep_count_sign()  / iter;
    uint64_t ep_mpmul = scheme.get_ep_count_mpmul() / iter;
    uint64_t ep_aut   = scheme.get_ep_count_aut()   / iter;
    uint64_t ep_ks    = scheme.get_ep_count_ks()    / iter;
    printf("%s%s:%s\n", BOLD_WHITE, "External Products", RESET);
    printf("  %-18s | %12lu\n", "Total / bootstrap", ep_total);
    if( ep_sign )  printf("  %-18s | %12lu\n", "  - sign (l_Q)", ep_sign);
    if( ep_mpmul ) printf("  %-18s | %12lu\n", "  - mpmul (l_Q)", ep_mpmul);
    if( ep_aut )   printf("  %-18s | %12lu\n", "  - autKS (l_aut)", ep_aut);
    if( ep_ks )    printf("  %-18s | %12lu\n", "  - extKS (l_q)", ep_ks);
    printf("  %-18s | %12.4f\n", "Amortized / slot", (double)ep_total/(double)n);
    prof::print_report(t_bs, static_cast<double>(n*iter),
                       static_cast<double>(scheme.get_ep_count_sign()+scheme.get_ep_count_mpmul()), N, Q, n, q);
#endif

    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s%s : %s%s%s\n", BOLD_WHITE, "Verification", RESET, is_passed ? GREEN : RED, is_passed ? "✔ PASS" : "✘ FAIL", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
}


//---------------------------
//   Key Distribution
//---------------------------

void amortized_key_distribution()
{
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Experiment: Reject Sampling", RESET);
#if defined(CONFIG_AMORTIZED_1024)
    printf("  %sWARNING: n=1024 is estimated below 128-bit security; paper reproduction only%s\n", RED, RESET);
#endif

    AmortizedScheme scheme;
    scheme.degree_upper_bound_test(100000);

    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
}


//---------------------------
//   Failure Prob
//---------------------------

NoiseStats stats_fresh;
NoiseStats stats_bootstrap;
NoiseStats stats_two_key;   // P3-A: noise added by the switch F -> f_s

// P3-A: error of the switch, phase under f_s of the switched ciphertext minus the phase under F
inline void record_two_key_noise(AmortizedScheme& scheme, Poly& ct)
{
    if( !scheme.two_key() ) return;
    Poly sw = scheme.key_switch_to_sparse(ct);
    auto a = scheme.phase_bs(sw);
    auto b = scheme.phase(ct);
    std::vector<int64_t> errs(n);
    const int64_t qq = static_cast<int64_t>(q);
    for( size_t i=0; i<n; i++ ) {
        int64_t e = (static_cast<int64_t>(a[i]) - static_cast<int64_t>(b[i])) % qq;
        if( e >  qq/2 ) e -= qq;
        if( e < -qq/2 ) e += qq;
        errs[i] = e;
    }
    stats_two_key.record_vector(errs);
}

template <typename Scheme>
std::vector<int64_t> compute_signed_noise(Scheme& scheme, Poly& c, const Poly& m, uint64_t q, uint64_t delta)
{
    auto r = scheme.phase(c);
    const size_t n = r.size();
    std::vector<int64_t> errs(n);
    int64_t half_q = static_cast<int64_t>(q / 2);

    for( size_t i=0; i<n; i++ ) {
        int64_t r_i  = static_cast<int64_t>(r[i]);
        int64_t m_i  = static_cast<int64_t>(m[i]);
        int64_t e_i  = r_i-static_cast<int64_t>(delta)*m_i;
        e_i %= static_cast<int64_t>(q);
        if( e_i> half_q ) e_i -= static_cast<int64_t>(q);
        if( e_i<-half_q ) e_i += static_cast<int64_t>(q);
        errs[i] = e_i;
    }
    return errs;
}

void print_failure_summary(double threshold, const noise::Budget* model, size_t keys);

template <typename Scheme>
void failure_test(Scheme& scheme, size_t TRIALS, double threshold, const noise::Budget* model=nullptr,
                  bool summary=true, size_t keys=1)
{
    NoiseStats key_stats;   // this key set only
    uint64_t delta_q   = (q+2) / 4;
    uint64_t delta_Q   = (Q+2) / 4;
    uint64_t delta_evk = (5*q+4) / 8;

    Poly gt(n,q);
    for( size_t i=0; i<TRIALS; i++ ) {
        Poly pt_a = generate_random_binary(n, q);
        Poly pt_b = generate_random_binary(n, q);

        auto ct_a  = scheme.encrypt(pt_a, delta_q);
        auto ct_b  = scheme.encrypt(pt_b, delta_q);

        auto err_fresh = compute_signed_noise(scheme, ct_a, pt_a, q, delta_q);
        stats_fresh.record_vector(err_fresh);
        for( auto e:err_fresh ) stats_fresh.track_failure(e, threshold);

        auto out = scheme.nand(ct_a, ct_b);
        if constexpr( std::is_same_v<Scheme, AmortizedScheme> ) record_two_key_noise(scheme, out);
        auto bs  = scheme.bootstrapping(out);
        for( size_t j=0; j<n; j++ ) gt[j] = (pt_a[j]+pt_b[j])<2 ? 1 : 0;

        auto err_bs = compute_signed_noise(scheme, bs, gt, q, delta_q);
        stats_bootstrap.record_vector(err_bs);
        key_stats.record_vector(err_bs);
        for( auto e:err_bs ) stats_bootstrap.track_failure(e, threshold);

        if( (i+1)%100 == 0 ) {
            printf("  trial %lu/%lu\n", i+1, TRIALS);
        }
    }
    printf("  this key set: %zu samples, mean %.1f, sigma %.1f, rms %.1f\n",
           key_stats.count(), key_stats.mean(), key_stats.sigma(), key_stats.rms());
    if( !summary ) return;
    print_failure_summary(threshold, model, keys);
}

void print_failure_summary(double threshold, const noise::Budget* model, size_t keys)
{
    printf("\n=== Empirical noise (%zu samples, %zu key set%s; pooled) ===\n", stats_bootstrap.count(), keys, keys>1 ? "s" : "");
    if( keys==1 ) printf("(one key set: the mean and the Gaussian p_fail describe this key; pool several with -DFAIL_KEYS=k)\n");
    stats_fresh.print    ("fresh    ", threshold);
    stats_bootstrap.print("bootstrap", threshold);
    if( model ) {
        // the model's E_out is the variance over keys and data: compare it with the RMS error
        // (sigma around the mean plus the key-dependent mean)
        const double r = stats_bootstrap.rms();
        printf("[bootstrap] measured rms / model sigma: paper %.3f, corrected %.3f, P2 %.3f%s\n",
               r/std::sqrt(model->E_paper), r/std::sqrt(model->E_corrected), r/std::sqrt(model->E_p2),
#if defined(BLIND_ROTATION_P2)
               "  (this build: P2)"
#else
               "  (this build: 1-bit CMux; compare with corrected)"
#endif
               );
    }

    if( stats_two_key.count() && model ) {
        printf("[two-key switch] count=%zu  mean=%.2f  sigma=%.2f  rms=%.2f  max|err|=%.0f; rms / model sqrt(V_2k) = %.3f\n",
               stats_two_key.count(), stats_two_key.mean(), stats_two_key.sigma(), stats_two_key.rms(),
               stats_two_key.max_abs(), stats_two_key.rms()/std::sqrt(model->V_2k));
    }

    printf("\n--- Empirical failure rates ---\n");
    printf("fresh    : %zu/%zu = %.3e\n",
        stats_fresh.failures(),
        stats_fresh.total_fail_checks(),
        stats_fresh.pr_fail_empirical());

    printf("bootstrap: %zu/%zu = %.3e\n",
        stats_bootstrap.failures(),
        stats_bootstrap.total_fail_checks(),
        stats_bootstrap.pr_fail_empirical());
}

#if MSG_BITS > 1
// P3-C: error of a ciphertext of m in Z_p (phase centre round(q m/(2p)))
std::vector<int64_t> lut_noise(AmortizedScheme& scheme, Poly& c, const Poly& m, uint64_t p)
{
    auto r = scheme.phase(c);
    std::vector<int64_t> errs(n);
    const int64_t qq = static_cast<int64_t>(q);
    for( size_t i=0; i<n; i++ ) {
        const int64_t centre = static_cast<int64_t>((q*m[i] + p) / (2*p));
        int64_t e = (static_cast<int64_t>(r[i]) - centre) % qq;
        if( e >  qq/2 ) e -= qq;
        if( e < -qq/2 ) e += qq;
        errs[i] = e;
    }
    return errs;
}

size_t lut_wrong = 0, lut_outputs = 0, lut_restarts = 0;

// P3-C: a chain of LUT bootstraps. From the second trial on, the input is the previous output, so
// every bootstrap but the first reads bootstrapped noise, as in a real circuit. Random
// permutations keep the messages uniform; every output is decrypted and checked (a wrong output
// restarts the chain from a fresh encryption, so one failure does not spread).
void failure_test_lut(AmortizedScheme& scheme, size_t TRIALS, double threshold, const noise::Budget* model,
                      bool summary, size_t keys)
{
    NoiseStats key_stats;   // this key set only
    const uint64_t p = scheme.message_modulus();
    const uint64_t delta_m = AmortizedScheme::msg_delta(q, p);

    auto fresh = [&](Poly& msg, Poly& ct) {
        msg = generate_random_message(n, q, p);
        ct  = scheme.encrypt(msg, delta_m);
        auto err_fresh = lut_noise(scheme, ct, msg, p);
        stats_fresh.record_vector(err_fresh);
        for( auto e:err_fresh ) stats_fresh.track_failure(e, threshold);
    };
    Poly msg(n, q), ct(n, q), gt(n, q);
    fresh(msg, ct);
    for( size_t i=0; i<TRIALS; i++ ) {
        const auto lut = scheme.make_lut(random_lut_table(p, true));
        record_two_key_noise(scheme, ct);
        Poly bs = scheme.bootstrapping_lut(ct, lut);
        for( size_t j=0; j<n; j++ ) gt[j] = lut.table[msg[j]];

        auto err_bs = lut_noise(scheme, bs, gt, p);
        stats_bootstrap.record_vector(err_bs);
        key_stats.record_vector(err_bs);
        for( auto e:err_bs ) stats_bootstrap.track_failure(e, threshold);

        auto dec = scheme.decrypt_msg(bs, p);
        size_t wrong = 0;
        for( size_t j=0; j<n; j++ ) wrong += (dec[j]!=gt[j]);
        lut_wrong += wrong;
        lut_outputs += n;
        if( wrong ) { ++lut_restarts; fresh(msg, ct); }
        else        { msg = gt; ct = bs; }

        if( (i+1)%100 == 0 ) {
            printf("  trial %lu/%lu\n", i+1, TRIALS);
        }
    }
    printf("  this key set: %zu samples, mean %.1f, sigma %.1f, rms %.1f\n",
           key_stats.count(), key_stats.mean(), key_stats.sigma(), key_stats.rms());
    if( !summary ) return;
    print_failure_summary(threshold, model, keys);
    if( model ) {
        // measured output rms, the rounding to Z_2N (model) and, with two keys, the measured switch noise
        noise::Budget b = *model;
        const bool tk = stats_two_key.count()>0;
        b.V_2k = tk ? stats_two_key.rms()*stats_two_key.rms() : 0.0;
        const double r = stats_bootstrap.rms();
        printf("[LUT] p_fail from the measured rms (+ rounding to Z_2N%s): 2^%.1f alone, 2^%.1f in a sum of two\n",
               tk ? " + measured two-key switch" : "",
               noise::log2_pfail_lut(b, r*r, q, 1.0), noise::log2_pfail_lut(b, r*r, q, 2.0));
    }
    printf("LUT outputs decrypted to the wrong value: %zu/%zu (chain restarted %zu times)\n",
           lut_wrong, lut_outputs, lut_restarts);
}
#endif

#ifndef FAIL_KEYS
#define FAIL_KEYS 1
#endif

// FAIL_TRIALS trials split over FAIL_KEYS freshly generated key sets; statistics are pooled.
// The output error has a fixed mean per key set, so pooling several keys estimates the model's
// E_out (variance over keys and data) better than many trials on one key.
void failure_amortized_test(size_t TRIALS, double threshold) {
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Experiment: Failure Probability (Amortized)", RESET);

    const size_t keys = std::max<size_t>(1, std::min<size_t>(FAIL_KEYS, TRIALS));
    for( size_t k=0; k<keys; k++ ) {
        AmortizedScheme scheme;
        uint64_t delta_Q   = (Q+2) / 4;
        uint64_t delta_evk = (5*q+4) / 8;

        pre_keygen(scheme);
        scheme.gen_sk_key();
        scheme.gen_evk_key(delta_evk);
        scheme.gen_gadget_matrix(amortized_bq, amortized_dropq, acc_gadget_widths, aut_gadget_widths);
        setup_two_key(scheme);
#ifdef BLIND_ROTATION_P2
        scheme.gen_bs_key_p2(delta_Q);
#else
        scheme.gen_bs_key(delta_Q);
#endif
        scheme.gen_ks_key();
        if( needs_ksk_aut(scheme) ) scheme.gen_automorphism_ks_key();

        if( k==0 ) print_parameter_report(scheme);
        printf("\n  key set %zu / %zu\n", k+1, keys);

        auto model = build_model(scheme);
        const size_t trials = TRIALS/keys + (k < TRIALS%keys ? 1 : 0);
#if MSG_BITS > 1
        failure_test_lut(scheme, trials, threshold, &model, k+1==keys, keys);
#else
        failure_test(scheme, trials, threshold, &model, k+1==keys, keys);
#endif
    }
}

void failure_native_test(size_t TRIALS, double threshold) {
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Experiment: Failure Probability (Native)", RESET);

    NativeScheme scheme;
    uint64_t delta_q   = (q+2) / 4;
    uint64_t delta_Q   = (Q+2) / 4;
    uint64_t delta_evk = (5*q+4) / 8;
    
    scheme.gen_sk_key();
    scheme.gen_evk_key(delta_evk);
    scheme.gen_gadget_matrix(native_bq, native_bQ, 0, 0);
    scheme.gen_bs_key(delta_Q);
    scheme.gen_ks_key();

    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    printf("  Accumulator scheme: N=%lu, Q=%lu\n", N, Q);
    failure_test(scheme, TRIALS, threshold);
}


#ifdef ENABLE_MEMORY_CHECK
//---------------------------
//   Memory Footprint
//---------------------------

size_t poly_bytes(const Poly& p) {
    size_t total = sizeof(Poly);
    total += p.size()*sizeof(uint64_t);
    return total;
}

size_t poly_vec_bytes(const std::vector<Poly>& v) {
    size_t total = sizeof(v);
    total += v.capacity()*sizeof(Poly);
    for( const auto& p : v ) {
        total += p.size()*sizeof(uint64_t);
    }
    return total;
}

size_t poly_2d_vec_bytes(const std::vector<std::vector<Poly>>& vv) {
    size_t total = sizeof(vv);
    total += vv.capacity()*sizeof(std::vector<Poly>);
    for( const auto& v : vv ) {
        total += poly_vec_bytes(v)-sizeof(v);
    }
    return total;
}

size_t poly_3d_vec_bytes(const std::vector<std::vector<std::vector<Poly>>>& vvv) {
    size_t total = sizeof(vvv);
    total += vvv.capacity()*sizeof(std::vector<std::vector<Poly>>);
    for (const auto& vv : vvv) {
        total += poly_2d_vec_bytes(vv)-sizeof(vv);
    }
    return total;
}

void measure_amortized(AmortizedScheme& scheme) {
    printf("\n=== Amortized Scheme: in-memory sizes ===\n");

    Poly pt(n, q);
    auto ct = scheme.encrypt(pt, (q + 2) / 4);
    size_t ct_bytes = poly_bytes(ct);
    printf("  Single Ctxt    : %10zu bytes = %8.2f KB\n",
           ct_bytes, ct_bytes / 1024.0);

    // bsk_pos: vector<vector<vector<Poly>>>
    size_t bsk_pos_bytes = poly_3d_vec_bytes(scheme.get_bsk_pos());
    printf("  bsk_pos        : %10zu bytes = %8.2f MB\n",
           bsk_pos_bytes, bsk_pos_bytes / 1024.0 / 1024.0);

    // bsk_sgn: vector<vector<Poly>>
    size_t bsk_sgn_bytes = poly_2d_vec_bytes(scheme.get_bsk_sgn());
    printf("  bsk_sgn        : %10zu bytes = %8.2f MB\n",
           bsk_sgn_bytes, bsk_sgn_bytes / 1024.0 / 1024.0);

    // ksk_aut: vector<Poly>
    size_t ksk_aut_bytes = poly_vec_bytes(scheme.get_ksk_aut());
    printf("  ksk_aut        : %10zu bytes = %8.2f MB\n",
           ksk_aut_bytes, ksk_aut_bytes / 1024.0 / 1024.0);

    // ksk: 32-bit words (P3-B)
    size_t ksk_bytes = scheme.ksk_bytes() + sizeof(std::vector<uint32_t>);
    printf("  KSK            : %10zu bytes = %8.2f MB\n",
           ksk_bytes, ksk_bytes / 1024.0 / 1024.0);

    size_t p2_bytes = 0;
    if( scheme.has_p2_keys() ) {
        for( const auto& coeff : scheme.get_p2_layers() ) {
            for( const auto& layer : coeff ) {
                for( const auto& key : layer.onehot ) p2_bytes += poly_vec_bytes(key);
                for( const auto& key : layer.merged ) p2_bytes += poly_vec_bytes(key);
            }
        }
        p2_bytes += poly_2d_vec_bytes(scheme.get_p2_last());
    }
    if( p2_bytes ) {
        printf("  bsk (P2)       : %10zu bytes = %8.2f MB\n", p2_bytes, p2_bytes / 1024.0 / 1024.0);
    }

    size_t two_key_bytes = scheme.two_key_ksk_bytes();
    if( two_key_bytes ) {
        printf("  two-key KSK    : %10zu bytes = %8.2f MB\n", two_key_bytes, two_key_bytes / 1024.0 / 1024.0);
    }

    size_t bsk_total = bsk_pos_bytes + bsk_sgn_bytes + p2_bytes;
    size_t total = bsk_total + ksk_aut_bytes + ksk_bytes + two_key_bytes;
    printf("  BSK total      : %10zu bytes = %8.2f MB\n",
           bsk_total, bsk_total / 1024.0 / 1024.0);
    printf("  All keys       : %10zu bytes = %8.2f MB\n",
           total, total / 1024.0 / 1024.0);
}

void run_size_amortized_measurement() {
    printf("\n%s%s%s\n", BOLD_CYAN, "Experiment: Memory Footprint", RESET);
    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    printf("  Accumulator: N=%lu, Q=%lu\n", N, Q);

    {
        AmortizedScheme scheme;
        pre_keygen(scheme);
        scheme.gen_sk_key();
        scheme.gen_evk_key((5*q+4) / 8);
        scheme.gen_gadget_matrix(amortized_bq, amortized_dropq, acc_gadget_widths, aut_gadget_widths);
        setup_two_key(scheme);
#ifdef BLIND_ROTATION_P2
        scheme.gen_bs_key_p2((Q+2) / 4);
#else
        scheme.gen_bs_key((Q+2) / 4);
#endif
        scheme.gen_ks_key();
        if( needs_ksk_aut(scheme) ) scheme.gen_automorphism_ks_key();
        measure_amortized(scheme);
    }
}
#endif


int run_experiment() {
#if defined(RUN_TESTS)
    return tests::run_all();
#elif defined(REJECT_SAMPLING)
    amortized_key_distribution();
#elif defined(FAILURE_PROBABILITY)

  #if defined(CONFIG_AMORTIZED_1024) || defined(CONFIG_AMORTIZED_2048) || defined(CONFIG_AMORTIZED_4096) || defined(CONFIG_AMORTIZED_8192) 
    // NAND: q/16 per output (paper); LUT (P3-C): half a box, q/(4p)
    failure_amortized_test(FAIL_TRIALS, MSG_BITS > 1 ? static_cast<double>(q)/(4.0*MSG_P) : static_cast<double>(q)/16.0);
  #else
    failure_native_test(FAIL_TRIALS, static_cast<double>(q)/16.0);
  #endif

#elif defined(CONFIG_AMORTIZED_1024) || defined(CONFIG_AMORTIZED_2048) || defined(CONFIG_AMORTIZED_4096) || defined(CONFIG_AMORTIZED_8192) 
    benchmark_amortized_bootstrapping();

  #ifdef ENABLE_MEMORY_CHECK
    run_size_amortized_measurement();
  #endif

#elif defined(CONFIG_NATIVE_1024) || defined(CONFIG_NATIVE_2048) || defined(CONFIG_NATIVE_4096) || defined(CONFIG_NATIVE_8192)
    benchmark_native_bootstrapping();
#else
    benchmark_amortized_bootstrapping();
#endif
    return 0;
}

int main() {
    try {
        return run_experiment();
    } catch( const std::exception& e ) {
        // e.g. TWO_KEY on a set without room for the switch noise, or an h too small for R_pos;
        // flush stdout first so that a combined log keeps the order of events
        fflush(stdout);
        fprintf(stderr, "%serror: %s%s\n", RED, e.what(), RESET);
        return 1;
    }
}

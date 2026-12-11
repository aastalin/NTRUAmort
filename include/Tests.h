#ifndef TESTS_H_
#define TESTS_H_

//---------------------------------------------------------------------------
//   Unit and bit-exactness tests (cmake -DSELECTED_FUNC=TEST)
//---------------------------------------------------------------------------

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <random>
#include <string>
#include <tuple>
#include <vector>
#include "NTRU.h"
#include "NoiseModel.h"
#include "Schedule.h"

namespace tests {

inline int failures = 0;
inline int checks   = 0;

inline bool check(bool ok, const char* what) {
    ++checks;
    if( ok ) printf("    [ ok ] %s\n", what);
    else   { ++failures; printf("    [FAIL] %s\n", what); }
    std::fflush(stdout);   // R4-3b: every check line reaches a log before whatever runs next (a crash loses none)
    return ok;
}

inline uint64_t hash_words(const uint64_t* p, size_t len) {
    uint64_t h = 0x243F6A8885A308D3ULL ^ len;
    for( size_t i=0; i<len; i++ ) {
        uint64_t x = p[i] + 0x9E3779B97F4A7C15ULL + (h<<6) + (h>>2);
        x ^= x >> 31; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 29;
        h ^= x;
    }
    return h;
}

inline Poly random_poly(size_t len, uint64_t mod, std::mt19937_64& gen) {
    Poly p(len, mod);
    for( size_t i=0; i<len; i++ ) p[i] = gen() % mod;
    return p;
}

// R4-4 (design_presets 3.8, plan C16): a test scheme draws the build's accumulator noise unless that is wider than
// its key f_Q = 1 + 2p f' allows (variance > 2p^2: VAR16+ builds); then CBD(4p^2) (variance 2p^2). Call it after
// set_message_modulus() and before gen_sk_key(). Throws for p > 16 when a fit is needed (CBD(4p^2) would need
// eta > 1024). Every key generation of a test scheme goes through it (the keygen_* helpers below call it).
inline void fit_test_noise(AmortizedScheme& s) {
    const uint64_t p = s.message_modulus();
    if( !(s.acc_noise_variance() > 2.0*static_cast<double>(p)*static_cast<double>(p)) ) return;
    if( p>16 ) throw std::runtime_error("fit_test_noise: p = " + std::to_string(p) + " would need CBD(4p^2) with eta > 1024");
    s.set_acc_noise(NoiseDist{NoiseDist::CBD, static_cast<uint32_t>(4*p*p)});
}

// the canonical key-generation sequence (include/NTRU.h) with the 1-bit keys and ksk_aut, which
// the tests compare against; the tests set the message modulus and the two-key mode themselves
inline void keygen_amortized(AmortizedScheme& scheme) {
    fit_test_noise(scheme);   // R4-4
    gen_amortized_keys(scheme, KeygenSteps{});
}

// the same with two keys: the F -> f_s switching key with a given sigma_e
inline void keygen_two_key(AmortizedScheme& scheme, double sigma_e) {
    scheme.set_two_key(true);
    fit_test_noise(scheme);   // R4-4
    KeygenSteps steps;
    steps.two_key = [sigma_e](AmortizedScheme& s) { s.gen_two_key_ksk(sigma_e); };
    gen_amortized_keys(scheme, steps);
}

// f() throws an exception whose message contains `needle`
template <typename F>
inline bool throws_with(F&& f, const char* needle) {
    try { f(); } catch( const std::exception& e ) { return std::string(e.what()).find(needle)!=std::string::npos; }
    return false;
}

inline std::vector<Poly> folded(std::vector<Poly> key, const helper::Gadget& g) {
    AmortizedScheme::fold_key(key, g, Q, true);
    return key;
}

// copy of one of the scheme's keys in the original (unfolded) form, whatever state the scheme's
// keys are in (bootstrapping_ntt() folds them in place, bootstrapping_legacy() unfolds them)
inline std::vector<Poly> original_form(const AmortizedScheme& scheme, std::vector<Poly> key, const helper::Gadget& g) {
    if( scheme.ntt_keys_ready() ) AmortizedScheme::fold_key(key, g, Q, false);
    return key;
}


//---------------------------
//   NTT-domain tables
//---------------------------

inline void test_ntt_tables(AmortizedScheme& scheme)
{
    printf("  [ntt] monomial table and automorphism permutation (N=%lu, Q=%lu)\n", N, Q);
    auto& engine = scheme.get_engine_Q();
    const NttTables& t = scheme.get_ntt_tables();

    auto monomial_coeffs = [](std::vector<uint64_t>& x, uint64_t a) {
        std::fill(x.begin(), x.end(), 0);
        const uint64_t r = a % (2*N);
        if( r<N ) x[r] = 1; else x[r-N] = Q-1;
    };

    std::vector<uint64_t> x(N), xh(N), y(N), yh(N), m(N), mn(N);
    bool mono_ok = true, neg_ok = true, rev_ok = true;
    for( uint64_t a=0; a<=2*N; a++ ) {
        monomial_coeffs(x, a);
        monomial_coeffs(y, 2*N - (a % (2*N)));
        engine.ComputeForward(xh.data(), x.data(), 1, 1);
        engine.ComputeForward(yh.data(), y.data(), 1, 1);
        t.monomial_pair(m.data(), mn.data(), a);
        mono_ok &= (m==xh);
        neg_ok  &= (mn==yh);
        for( size_t i=0; i<N; i++ ) rev_ok &= (yh[i]==xh[N-1-i]);
    }
    check(mono_ok, "table NTT(X^a) == HEXL NTT(X^a), all a in [0,2N]");
    check(neg_ok,  "table NTT(X^-a) == HEXL NTT(X^-a), all a in [0,2N]");

    std::mt19937_64 gen(7);
    bool aut_ok = true, aut_rev = true;
    std::vector<uint64_t> ch(N), cah(N), out(N);
    for( int trial=0; trial<20; trial++ ) {
        Poly c  = random_poly(N, Q, gen);
        Poly ca = helper::automorphism(c, -1);
        engine.ComputeForward(ch.data(),  static_cast<const Poly&>(c).data(),  1, 1);
        engine.ComputeForward(cah.data(), static_cast<const Poly&>(ca).data(), 1, 1);
        t.automorphism(out.data(), ch.data());
        aut_ok &= (out==cah);
        for( size_t i=0; i<N; i++ ) aut_rev &= (cah[i]==ch[N-1-i]);
    }
    check(aut_ok, "NTT-domain automorphism == NTT(c(X^-1)) for random c");
    check(aut_rev && rev_ok, "NTT(c(X^-1)) is the reversal of NTT(c) (assumed by the original mpmul)");
    check(aut_rev==t.aut_is_reversal, "reversal flag of the permutation table is consistent");
}


//---------------------------
//   Digit decomposition
//---------------------------

inline void test_decomposition(AmortizedScheme& scheme)
{
    printf("  [decomp] raw decomposition == gadget_decomposition, and sum g_j d_j == x\n");
    std::mt19937_64 gen(11);
    const char* names[2] = { "gadget_Q", "gadget_aut" };
    helper::Gadget* gadgets[2] = { &scheme.gadget_Q, &scheme.gadget_aut };

    for( int gi=0; gi<2; gi++ ) {
        helper::Gadget& g = *gadgets[gi];
        std::vector<Poly> vec = create_poly_vector(g.L, N, Q);
        std::vector<uint64_t> raw(g.L*N), tmp(N);
        bool same = true, exact = true;
        for( int trial=0; trial<50; trial++ ) {
            Poly src = random_poly(N, Q, gen);
            if( trial==0 ) {
                const uint64_t edge[] = { 0, 1, 2, Q-1, Q-2, Q/2, Q/2+1, (Q-g.offmod)%Q, (2*Q-g.offmod-1)%Q };
                for( size_t i=0; i<sizeof(edge)/sizeof(edge[0]); i++ ) src[i] = edge[i];
            }
            helper::gadget_decomposition(vec, src, g);
            helper::gadget_decompose_raw(raw.data(), static_cast<const Poly&>(src).data(), N, Q, g, 0, tmp.data());
            for( size_t j=0; j<g.L; j++ ) {
                for( size_t k=0; k<N; k++ ) same &= (raw[j*N+k]==static_cast<const Poly&>(vec[j])[k]);
            }
            for( size_t k=0; k<N; k++ ) {
                uint64_t acc = 0;
                for( size_t j=0; j<g.L; j++ ) acc = (acc + mul_mod_u64(g.mat[j] % Q, raw[j*N+k], Q)) % Q;
                exact &= (acc==static_cast<const Poly&>(src)[k]);
            }
        }
        char msg[160];
        snprintf(msg, sizeof(msg), "%s (L=%zu): digits identical to gadget_decomposition", names[gi], g.L);
        check(same, msg);
        snprintf(msg, sizeof(msg), "%s: exact, sum_j g_j d_j == x (mod Q)", names[gi]);
        check(exact, msg);
    }
}


//---------------------------
//   R4-0: gadget kinds
//---------------------------

inline void test_gadget_kinds(AmortizedScheme& scheme)
{
    printf("  [gadget] default gadget, gadget kinds, and the consumers that refuse a kind\n");
    using helper::Gadget;
    const Gadget d;
    check(d.mat.empty() && d.base==0 && d.L==0 && d.logb==0 && d.mask==0 && d.thres==0 && d.offmod==0 && d.drop==0
          && d.width.empty() && d.shift.empty() && d.kind==Gadget::EXACT && d.rows()==0 && d.fwd()==0,
          "a default-constructed Gadget is empty (L = 0, kind EXACT, no forward NTT), not uninitialised");

    const Gadget& gq = scheme.gadget_q;
    const Gadget& gQ = scheme.gadget_Q;
    char msg[200];
    snprintf(msg, sizeof(msg), "external key-switch gadget (drop %lu) is %s", static_cast<unsigned long>(gq.drop),
             helper::gadget_kind_name(gq.kind));
    check(gq.kind==(gq.drop ? Gadget::APPROX_KS : Gadget::EXACT), msg);
    check(gQ.kind==Gadget::EXACT && scheme.gadget_aut.kind==Gadget::EXACT && gQ.rows()==gQ.L && gQ.j0()==1 && gQ.fwd()==gQ.L-1,
          "accumulator and automorphism gadgets are EXACT: L operand rows, digits 1..L-1 forward-transformed");
    const Gadget ks = helper::init_gadget(4, q, 6);
    check(ks.kind==Gadget::APPROX_KS && helper::init_gadget(2, q, 0).kind==Gadget::EXACT,
          "init_gadget: APPROX_KS with dropped bits, EXACT without");

    std::vector<Poly> key = create_poly_vector(ks.L, n, q);
    check(throws_with([&]{ AmortizedScheme::fold_key(key, ks, q, true); }, "APPROX_KS gadget"),
          "fold_key refuses the APPROX_KS gadget and names it");
    std::vector<uint64_t> raw(ks.L*n), tmp(n), src(n, 1);
    check(throws_with([&]{ helper::gadget_decompose_raw(raw.data(), src.data(), n, q, ks, 1, tmp.data()); }, "APPROX_KS gadget"),
          "gadget_decompose_raw refuses the APPROX_KS gadget and names it");
    std::vector<Poly> dec = create_poly_vector(ks.L, n, q);
    check(!throws_with([&]{ helper::gadget_decomposition(dec, Poly(n, q), ks); }, ""),
          "gadget_decomposition takes the APPROX_KS gadget");

    // R4-3: a copy of gadget_Q relabelled APPROX_ACC keeps drop 0 and would decompose with W = 0 (wrong digits, no
    // error): gadget_decompose_raw's field check refuses it. A real APPROX_ACC gadget (init_gadget_widths with W > 0,
    // here A4 = gadget_tag('A', 4, Q)) is decomposed from j0 = 0 only.
    Gadget relabelled = gQ;
    relabelled.kind = Gadget::APPROX_ACC;
    const Gadget acc = helper::gadget_tag('A', 4, Q);
    std::vector<Poly> vec = create_poly_vector(acc.L, N, Q);
    std::vector<uint64_t> raw_acc(std::max(gQ.L, acc.L)*N), tmp_acc(N), src_acc(N, 1);
    const std::string relabelled_msg = "APPROX_ACC gadget " + helper::gadget_str(relabelled) + ": not an approximate "
                                       "accumulator gadget as init_gadget_widths(widths, mod, W) builds it";
    const std::string j0_msg = "APPROX_ACC gadget " + helper::gadget_str(acc) + ": an approximate accumulator gadget "
                               "decomposes from digit j0 = 0";
    check(throws_with([&]{ helper::gadget_decompose_raw_check(relabelled); }, relabelled_msg.c_str())
          && throws_with([&]{ helper::gadget_decompose_raw(raw_acc.data(), src_acc.data(), N, Q, relabelled, 0, tmp_acc.data()); },
                         relabelled_msg.c_str()),
          "a copy of gadget_Q relabelled APPROX_ACC (drop 0) is refused by gadget_decompose_raw's field check, which names it");
    check(!throws_with([&]{ helper::gadget_decompose_raw_check(acc); }, "")
          && !throws_with([&]{ helper::gadget_decompose_raw(raw_acc.data(), src_acc.data(), N, Q, acc, 0, tmp_acc.data()); }, "")
          && throws_with([&]{ helper::gadget_decompose_raw(raw_acc.data(), src_acc.data(), N, Q, acc, 1, tmp_acc.data()); },
                         j0_msg.c_str())
          && acc.kind==Gadget::APPROX_ACC && acc.rows()==acc.L && acc.j0()==0 && acc.fwd()==acc.L,
          "APPROX_ACC (init_gadget_widths with W > 0): gadget_decompose_raw takes it with j0 = 0 and refuses j0 = 1; all "
          "kept digits forward-transformed");
    check(throws_with([&]{ helper::gadget_decomposition(vec, Poly(N, Q), acc); }, "APPROX_ACC gadget")
          && throws_with([&]{ AmortizedScheme::fold_key(vec, acc, Q, true); }, "APPROX_ACC gadget"),
          "APPROX_ACC: refused by gadget_decomposition and fold_key, which name it");

    // widths that do not cover log2 Q: the error names the CMake option
    AmortizedScheme t;
    check(throws_with([&]{ t.gen_gadget_matrix(amortized_bq, amortized_dropq, acc_gadget_widths, {3, 3}); }, "-DAUT_WIDTHS"),
          "automorphism widths not covering log2 Q: the error names -DAUT_WIDTHS");
    check(throws_with([&]{ t.gen_gadget_matrix(amortized_bq, amortized_dropq, {3, 3}, aut_gadget_widths); }, "-DACC_WIDTHS"),
          "accumulator widths not covering log2 Q: the error names -DACC_WIDTHS");
}


//---------------------------
//   P1: key noise and mixed-radix gadgets
//---------------------------

inline void test_p1_noise_and_gadgets()
{
    printf("  [p1] key-noise samplers and mixed-radix gadgets\n");

    // samplers: mean, variance, support
    const NoiseDist dists[4] = { {NoiseDist::TERNARY, 0}, {NoiseDist::UNIFORM, 2},
                                 {NoiseDist::UNIFORM, 3}, {NoiseDist::CBD, 16} };
    const int64_t bound[4] = { 1, 2, 3, 16 };
    for( int d=0; d<4; d++ ) {
        Poly p(1<<16, Q);
        double s1 = 0, s2 = 0;
        size_t cnt = 0;
        bool in_range = true;
        for( int rep=0; rep<16; rep++ ) {
            generate_acc_noise(p, dists[d]);
            for( size_t i=0; i<p.size(); i++ ) {
                const uint64_t x = static_cast<const Poly&>(p)[i];
                const int64_t v = (x>Q/2) ? static_cast<int64_t>(x)-static_cast<int64_t>(Q) : static_cast<int64_t>(x);
                in_range &= (v>=-bound[d] && v<=bound[d]);
                s1 += v; s2 += static_cast<double>(v)*v; cnt++;
            }
        }
        const double mean = s1/cnt, var = s2/cnt - mean*mean, want = dists[d].variance();
        char msg[160];
        snprintf(msg, sizeof(msg), "noise kind %d param %u: variance %.4f (want %.4f), mean %.4f, %zu samples",
                 static_cast<int>(dists[d].kind), dists[d].param, var, want, mean, cnt);
        check(in_range && std::fabs(var-want)<0.01*want && std::fabs(mean)<0.01*std::sqrt(want), msg);
    }

    // gadgets of every accumulator preset: exact recomposition and digit ranges
    struct Preset { uint64_t mod; std::vector<uint32_t> widths; };
    const Preset presets[] = { {925697, {4,4,4,4,4}}, {5308417, {6,6,6,5}}, {11778049, {6,6,6,6}},
                               {25417729, {7,6,6,6}}, {25417729, {5,5,5,5,5}}, {925697, {3,3,3,3,3,3,3}} };
    std::mt19937_64 gen(23);
    for( const auto& pr : presets ) {
        bool ok = (pr.mod % 2048==1) && intel::hexl::IsPrime(pr.mod);
        helper::Gadget g = helper::init_gadget_widths(pr.widths, pr.mod);
        const size_t len = 4096;
        std::vector<uint64_t> src(len), raw(g.L*len), tmp(len);
        for( size_t k=0; k<len; k++ ) src[k] = gen() % pr.mod;
        src[0] = 0; src[1] = pr.mod-1; src[2] = pr.mod/2; src[3] = (pr.mod-g.offmod) % pr.mod;
        helper::gadget_decompose_raw(raw.data(), src.data(), len, pr.mod, g, 0, tmp.data());
        for( size_t k=0; k<len; k++ ) {
            uint64_t acc = 0;
            for( size_t j=0; j<g.L; j++ ) {
                const uint64_t x = raw[j*len+k];
                const int64_t d = (x>pr.mod/2) ? static_cast<int64_t>(x)-static_cast<int64_t>(pr.mod) : static_cast<int64_t>(x);
                const int64_t half = int64_t(1) << (g.width[j]-1);
                ok &= (d>=-half && d<half);
                acc = (acc + mul_mod_u64(g.mat[j] % pr.mod, x, pr.mod)) % pr.mod;
            }
            ok &= (acc==src[k]);
        }
        char msg[160];
        snprintf(msg, sizeof(msg), "Q=%lu prime, =1 mod 2048; gadget %s exact with balanced digits",
                 pr.mod, helper::gadget_str(g).c_str());
        check(ok, msg);
    }
}


//---------------------------
//   P0-B: lazy reduction
//---------------------------

inline void test_lazy_reduction()
{
    printf("  [lazy] LazyReducer and lazily reduced inner products\n");
    std::mt19937_64 gen(17);
    bool red_ok = true;
    for( uint64_t mod : { (uint64_t)Q, (uint64_t)q, (uint64_t)925697, (uint64_t)5308417,
                          (uint64_t)11778049, (uint64_t)25417729, (uint64_t)5767169 } ) {
        if( mod>=(1ULL<<31) ) continue;
        helper::LazyReducer red(mod);
        // edge values around multiples of mod and the top of the valid range
        std::vector<uint64_t> xs = { 0, 1, mod-1, mod, mod+1, 2*mod-1, 2*mod, (1ULL<<62)-1, (1ULL<<53)-1, (1ULL<<53), (1ULL<<53)+1 };
        for( uint64_t k : { (uint64_t)3, (uint64_t)1000003, (uint64_t)(((1ULL<<62)-1)/mod) } ) {
            for( int64_t d=-2; d<=2; d++ ) xs.push_back(k*mod + d);
        }
        for( int i=0; i<2000000; i++ ) xs.push_back(gen() >> 2);            // uniform in [0, 2^62)
        for( int i=0; i<2000000; i++ ) xs.push_back(gen() >> (2 + gen()%40)); // all magnitudes
        for( uint64_t x : xs ) {
            if( x>=(1ULL<<62) ) continue;
            red_ok &= (red.reduce(x)==x % mod);
        }
    }
    check(red_ok, "reduce(x) == x mod Q for x < 2^62 (edge cases + 4M random values per modulus)");

    helper::LazyReducer red(Q);
    bool ip_ok = true;
    const size_t len = 1024;
    std::vector<std::vector<uint64_t>> A(12, std::vector<uint64_t>(len)), B(12, std::vector<uint64_t>(len));
    std::vector<uint64_t> add(len), out(len), out2(len);
    for( size_t L=1; L<=11; L++ ) {
        for( int trial=0; trial<4; trial++ ) {
            for( size_t j=0; j<L; j++ ) for( size_t k=0; k<len; k++ ) {
                A[j][k] = (trial==0) ? Q-1 : gen() % Q;
                B[j][k] = (trial==0) ? Q-1 : gen() % Q;
            }
            for( size_t k=0; k<len; k++ ) add[k] = (trial==0) ? Q-1 : gen() % Q;
            const uint64_t* a[12]; const uint64_t* b[12];
            for( size_t j=0; j<L; j++ ) { a[j] = A[j].data(); b[j] = B[j].data(); }
            for( int use_add=0; use_add<2; use_add++ ) {
                helper::inner_product_lazy(out.data(), a, b, L, use_add ? add.data() : nullptr, len, red);
                for( size_t k=0; k<len; k++ ) {
                    uint64_t ref = use_add ? add[k] : 0;
                    for( size_t j=0; j<L; j++ ) ref = (ref + mul_mod_u64(A[j][k], B[j][k], Q)) % Q;
                    ip_ok &= (out[k]==ref);
                }
            }
            // in place: out is the first operand
            out2 = A[0];
            a[0] = out2.data();
            helper::inner_product_lazy(out2.data(), a, b, L, nullptr, len, red);
            for( size_t k=0; k<len; k++ ) {
                uint64_t ref = 0;
                for( size_t j=0; j<L; j++ ) ref = (ref + mul_mod_u64(A[j][k], B[j][k], Q)) % Q;
                ip_ok &= (out2[k]==ref);
            }
        }
    }
    check(ip_ok, "inner_product_lazy == term-by-term modular sum, L = 1..11, with/without addend, in place");

    // P2's unreduced accumulation: assign + accumulate, then one reduction (template and generic L)
    bool acc_ok = true;
    std::vector<uint64_t> accu(len);
    for( size_t L=1; L<=12; L++ ) {
        std::vector<std::vector<uint64_t>> A2(L, std::vector<uint64_t>(len)), B2(L, std::vector<uint64_t>(len));
        const uint64_t* a[12]; const uint64_t* b[12];
        for( size_t j=0; j<L; j++ ) {
            for( size_t k=0; k<len; k++ ) { A2[j][k] = gen() % Q; B2[j][k] = gen() % Q; }
            a[j] = A2[j].data(); b[j] = B2[j].data();
        }
        helper::inner_product_accum(accu.data(), a, b, L, len, true);
        helper::inner_product_accum(accu.data(), a, b, L, len, false);   // twice the sum
        helper::reduce_row(out.data(), accu.data(), len, red);
        for( size_t k=0; k<len; k++ ) {
            uint64_t ref = 0;
            for( size_t j=0; j<L; j++ ) ref = (ref + mul_mod_u64(A2[j][k], B2[j][k], Q)) % Q;
            acc_ok &= (out[k]==(2*ref) % Q);
        }
    }
    check(acc_ok, "inner_product_accum (assign, accumulate) + reduce_row, L = 1..12");
}


//---------------------------
//   External product
//---------------------------

inline void test_external_product(AmortizedScheme& scheme)
{
    printf("  [ep] ep_ntt (folded key) == original external products\n");
    scheme.restore_legacy_keys();   // the comparisons below copy the scheme's keys in their original form
    auto& engine = scheme.get_engine_Q();
    std::mt19937_64 gen(13);
    std::vector<Poly> vec = create_poly_vector(scheme.l_Q, N, Q);
    std::vector<uint64_t> dh(N), out(N);

    // bootstrapping key, gadget_Q
    std::vector<Poly> key   = scheme.get_bsk_pos()[0][0];
    std::vector<Poly> key_f = folded(key, scheme.gadget_Q);
    bool ok = true;
    for( int trial=0; trial<20; trial++ ) {
        Poly D  = random_poly(N, Q, gen);
        Poly cu = D;
        scheme.external_product_ntt(cu, key, vec);
        engine.ComputeForward(dh.data(), static_cast<const Poly&>(D).data(), 1, 1);
        scheme.ep_ntt(out.data(), dh.data(), key_f, scheme.gadget_Q);
        ok &= (std::memcmp(out.data(), cu.get_ntt_data(), N*sizeof(uint64_t))==0);
    }
    check(ok, "bsk: ep_ntt == external_product_ntt (20 random inputs)");

    // automorphism key-switching key, gadget_aut
    std::vector<Poly> aut_f = folded(scheme.get_ksk_aut(), scheme.gadget_aut);
    ok = true;
    for( int trial=0; trial<20; trial++ ) {
        Poly ct  = random_poly(N, Q, gen);
        Poly res(N, Q);
        scheme.autKeySwitching(res, ct);
        engine.ComputeForward(dh.data(), static_cast<const Poly&>(ct).data(), 1, 1);
        scheme.ep_ntt(out.data(), dh.data(), aut_f, scheme.gadget_aut);
        ok &= (std::memcmp(out.data(), res.get_ntt_data(), N*sizeof(uint64_t))==0);
    }
    check(ok, "ksk_aut: ep_ntt == autKeySwitching (20 random inputs)");

    // folding is exactly invertible
    std::vector<Poly> back = key_f;
    AmortizedScheme::fold_key(back, scheme.gadget_Q, Q, false);
    ok = true;
    for( size_t j=0; j<key.size(); j++ ) {
        ok &= (std::memcmp(back[j].get_ntt_data(), key[j].get_ntt_data(), N*sizeof(uint64_t))==0);
    }
    check(ok, "fold_key(unfold(fold(K))) == K");
}


//---------------------------
//   External key switch (P0-B) vs the original term-by-term reduction
//---------------------------

inline Poly reference_key_switch(AmortizedScheme& scheme, std::vector<Poly>& ct)
{
    // copy of the original NTRUScheme::keySwitching (EltwiseMultMod + EltwiseAddMod per term), at the
    // scheme's key-switch modulus m (q, or R4-1's raised Q', then switched Q' -> q like keySwitching)
    const uint64_t m = scheme.ks_modulus();
    auto& engine = scheme.get_engine_ks();
    std::vector<uint64_t> kj(n);
    std::vector<Poly> decomp = create_poly_vector(scheme.l_q, n, m);
    Poly pi(n, m), res(n, m), tmp(n, m);
    uint64_t* tmp_ptr = tmp.get_ntt_data();
    uint64_t* res_ptr = res.get_ntt_data();
    for( size_t i=0; i<N; i++ ) {
        uint64_t* ptr = pi.data();
        if( i==0 ) {
            for( size_t k=0; k<n; k++ ) ptr[k] = static_cast<const Poly&>(ct[k])[0];
        } else {
            for( size_t k=0; k<n; k++ ) {
                uint64_t v = static_cast<const Poly&>(ct[k])[N-i];
                ptr[k] = (v==0) ? 0 : (m-v);
            }
        }
        helper::gadget_decomposition(decomp, pi, scheme.gadget_q);
        for( size_t j=0; j<scheme.l_q; j++ ) {
            uint64_t* a_ptr = decomp[j].get_ntt_data(&engine);
            const uint32_t* k32 = scheme.ksk_ntt(i, j);
            for( size_t k=0; k<n; k++ ) kj[k] = k32[k];
            intel::hexl::EltwiseMultMod(tmp_ptr, a_ptr, kj.data(), n, m, 1);
            intel::hexl::EltwiseAddMod(res_ptr, res_ptr, tmp_ptr, n, m);
        }
    }
    res.inverse_ntt_to_coeff(&engine);
    if( !scheme.ks_raised() ) return res;
    Poly out(n, q);
    scheme.modulusSwitching(out, res, q);
    return out;
}

inline void test_key_switch(AmortizedScheme& scheme)
{
    printf("  [extKS] lazily reduced external key switch == original\n");
    std::mt19937_64 gen(19);
    bool ok = true;
    for( int trial=0; trial<2; trial++ ) {
        std::vector<Poly> ct;
        for( size_t k=0; k<n; k++ ) ct.push_back(random_poly(N, q, gen));
        Poly ref = reference_key_switch(scheme, ct);
        Poly res = scheme.keySwitching(ct);
        ok &= equal(ref, res);
    }
    check(ok, "keySwitching == original term-by-term version (2 random inputs)");

    // R4-0: the gather reads the input rows through const access only. The non-const Poly::data()
    // would clear their NTT flags (a write to shared rows; a data race once threads gather).
    std::vector<Poly> ct;
    for( size_t k=0; k<n; k++ ) ct.push_back(random_poly(N, q, gen));
    Poly ref = scheme.keySwitching(ct);
    for( auto& p : ct ) p.mark_ntt_only();   // flags only: the coefficients stay what they are
    Poly res = scheme.keySwitching(ct);
    bool flags = true;
    for( const auto& p : ct ) flags &= p.ntt_cached();
    check(flags && equal(ref, res), "keySwitching gathers through const access: the input rows' NTT flags stay set");
}


//---------------------------
//   Blind rotation, bit-exact after every product
//---------------------------

inline void test_bootstrap_bit_exact(AmortizedScheme& scheme)
{
    printf("  [boot] P0-A bootstrap == original bootstrap, compared after every sign step and CMux layer\n");
    scheme.restore_legacy_keys();   // the legacy steps below use the scheme's keys in their original form
    auto& engine = scheme.get_engine_Q();
    const uint64_t delta_q = (q+2)/4;

    Poly pt_a = generate_random_binary(n, q);
    Poly pt_b = generate_random_binary(n, q);
    auto ct_a = scheme.encrypt(pt_a, delta_q);
    auto ct_b = scheme.encrypt(pt_b, delta_q);
    auto ct   = scheme.nand(ct_a, ct_b);
    Poly scaled = scheme.scale_to_exponent(ct);

    std::vector<Poly> aut_f = folded(scheme.get_ksk_aut(), scheme.gadget_aut);

    // original state
    std::vector<Poly> ACC(n, scheme.get_test_vector());
    std::vector<Poly> vec = create_poly_vector(scheme.l_Q, N, Q);
    std::vector<Poly> buf = create_poly_vector(n, N, Q);

    // P0-A state
    intel::hexl::AlignedVector64<uint64_t> acc_mem(n*N), buf_mem(n*N);
    uint64_t* acc  = acc_mem.data();
    uint64_t* nbuf = buf_mem.data();
    for( size_t k=0; k<n; k++ ) std::memcpy(acc + k*N, scheme.get_test_vector_ntt().data(), N*sizeof(uint64_t));

    bool all_ok = true;
    size_t products = 0;
    std::vector<uint64_t> layer_hash(l_pos*n);

    for( size_t k=0; k<hamming && all_ok; k++ ) {
        std::vector<Poly> sgn = scheme.get_bsk_sgn()[k];
        std::vector<Poly> sgn_f = folded(sgn, scheme.gadget_Q);
        std::vector<std::vector<Poly>> pos = scheme.get_bsk_pos()[k];
        std::vector<std::vector<Poly>> pos_f = pos;
        for( auto& key : pos_f ) AmortizedScheme::fold_key(key, scheme.gadget_Q, Q, true);

        // sign step
        scheme.sign_rotate(ACC, scaled, sgn);
        scheme.sign_rotate_ntt(acc, scaled, sgn_f);
        for( size_t j=0; j<n; j++ ) {
            if( std::memcmp(ACC[j].get_ntt_data(&engine), acc + j*N, N*sizeof(uint64_t))!=0 ) {
                printf("    mismatch after sign step: key coefficient %zu, accumulator %zu\n", k, j);
                all_ok = false;
                break;
            }
        }
        products++;
        if( !all_ok ) break;

        // CMux layers: hash every accumulator after every layer of the new path,
        // then compare inside the original mpmul()
        scheme.mpmul_ntt(acc, nbuf, pos_f, aut_f, [&](size_t layer, const uint64_t* a) {
            for( size_t j=0; j<n; j++ ) layer_hash[layer*n+j] = hash_words(a + j*N, N);
        });
        scheme.mpmul(ACC, pos, vec, buf, [&](size_t layer, std::vector<Poly>& A) {
            if( !all_ok ) return;
            for( size_t j=0; j<n; j++ ) {
                if( hash_words(A[j].get_ntt_data(&engine), N)!=layer_hash[layer*n+j] ) {
                    printf("    mismatch after CMux layer %zu: key coefficient %zu, accumulator %zu\n", layer, k, j);
                    all_ok = false;
                    return;
                }
            }
            products++;
        });
    }
    char msg[200];
    snprintf(msg, sizeof(msg), "all %zu accumulators identical after each of %zu products (h=%lu, l_pos=%zu)",
             (size_t)n, products, hamming, l_pos);
    check(all_ok, msg);

    // modulus switch + external key switch
    std::vector<Poly> res = create_poly_vector(n, N, q);
    for( size_t k=0; k<n; k++ ) {
        Poly a = ACC[k];
        a += (Q + 4) / 8;
        scheme.modulusSwitching(res[k], a, q);
    }
    Poly out_legacy = scheme.keySwitching(res);
    Poly out_new    = scheme.finalize_ntt(acc);
    check(equal(out_legacy, out_new), "bootstrapped ciphertexts identical (after modulus + key switch)");

    // end-to-end through the public entry points (keys folded / restored automatically)
    Poly bs_legacy = scheme.bootstrapping_legacy(ct);
    Poly bs_ntt    = scheme.bootstrapping_ntt(ct);
    check(equal(bs_legacy, bs_ntt), "bootstrapping_ntt(ct) == bootstrapping_legacy(ct)");
    check(equal(bs_legacy, out_legacy), "same output as the step-by-step run");

    Poly f  = scheme.get_sk();
    auto ph = poly_mul(bs_ntt, f, n, q);
    bool dec_ok = true;
    for( size_t i=0; i<n; i++ ) {
        uint64_t bit = ((4*ph[i] + q/2) / q) % 2;
        dec_ok &= (bit == static_cast<uint64_t>((pt_a[i]+pt_b[i])<2 ? 1 : 0));
    }
    check(dec_ok, "bootstrapped NAND decrypts correctly");
}


//---------------------------
//   P2: single layers (phase of every output) and end to end
//---------------------------

// centered phase c * f_Q of an accumulator ciphertext given in NTT form
inline std::vector<int64_t> acc_phase(AmortizedScheme& scheme, const uint64_t* c_hat)
{
    auto& engine = scheme.get_engine_Q();
    Poly fq = scheme.get_acc_sk();
    std::vector<uint64_t> fh(N), prod(N), coeff(N);
    engine.ComputeForward(fh.data(), static_cast<const Poly&>(fq).data(), 1, 1);
    for( size_t i=0; i<N; i++ ) prod[i] = mul_mod_u64(c_hat[i], fh[i], Q);
    engine.ComputeInverse(coeff.data(), prod.data(), 1, 1);
    std::vector<int64_t> out(N);
    for( size_t i=0; i<N; i++ ) out[i] = (coeff[i]>Q/2) ? static_cast<int64_t>(coeff[i])-static_cast<int64_t>(Q) : static_cast<int64_t>(coeff[i]);
    return out;
}

// accumulators with phase exactly M_s (random, |M_s| < Q/4): c_s = M_s / f_Q
inline void random_accumulators(AmortizedScheme& scheme, uint64_t* acc, std::vector<Poly>& msgs, std::mt19937_64& gen)
{
    auto& engine = scheme.get_engine_Q();
    Poly finv = scheme.get_acc_inv();
    std::vector<uint64_t> fih(N), mh(N);
    engine.ComputeForward(fih.data(), static_cast<const Poly&>(finv).data(), 1, 1);
    msgs.clear();
    for( size_t s=0; s<n; s++ ) {
        Poly m(N, Q);
        for( size_t i=0; i<N; i++ ) {
            const int64_t v = static_cast<int64_t>(gen() % (Q/2)) - static_cast<int64_t>(Q/4);
            m[i] = (v<0) ? Q - static_cast<uint64_t>(-v) : static_cast<uint64_t>(v);
        }
        engine.ComputeForward(mh.data(), static_cast<const Poly&>(m).data(), 1, 1);
        for( size_t i=0; i<N; i++ ) acc[s*N+i] = mul_mod_u64(mh[i], fih[i], Q);
        msgs.push_back(m);
    }
}

inline void test_p2_layers(AmortizedScheme& scheme)
{
    printf("  [p2] one layer: every output has the phase of the selected candidate (+ noise)\n");
    std::mt19937_64 gen(29);
    intel::hexl::AlignedVector64<uint64_t> acc(n*N), work(n*N);
    std::vector<Poly> msgs;
    random_accumulators(scheme, acc.data(), msgs, gen);

    // per-layer noise: 4 external products (6 with K_0 derived), N s2 sum gamma_j^2 each
    const double model_var = AmortizedScheme::p2_layer_noise_units()*static_cast<double>(N)*scheme.acc_noise_variance()
                           * noise::gadget_gamma2_sum(scheme.gadget_Q);
    Poly scaled(n, q);
    for( size_t s=0; s<n; s++ ) scaled[s] = gen() % (2*N+1);

    for( size_t layer=0; layer<scheme.p2_layers2(); layer++ ) {
        const size_t w = (layer==0) ? 1 : (size_t(1) << (2*layer-1));
        bool all_ok = true;
        double s2 = 0, worst = 0;
        size_t cnt = 0, wrapped = 0;
        for( size_t digit=0; digit<4; digit++ ) {
            auto key = scheme.make_p2_layer(layer, digit, (Q+2)/4);
            std::memcpy(work.data(), acc.data(), n*N*sizeof(uint64_t));
            if( layer==0 ) scheme.p2_layer0(work.data(), scaled, key);
            else           scheme.p2_layer2(work.data(), layer, key);

            const size_t shift = (layer==0) ? (digit>>1) : digit*w;   // source offset of the selected candidate
            for( size_t t=0; t<n; t++ ) {
                const bool wrap = t<shift;
                const size_t src = wrap ? n+t-shift : t-shift;
                Poly e = msgs[src];
                if( layer==0 ) {
                    // sign bit: digit&1 (1 = rotate by -a)
                    const int64_t a = static_cast<int64_t>(static_cast<const Poly&>(scaled)[src]);
                    e = helper::rotate(e, (digit & 1) ? -a : a);
                }
                if( wrap ) e = helper::automorphism(e, -1);
                const auto ph = acc_phase(scheme, work.data() + t*N);
                for( size_t i=0; i<N; i++ ) {
                    const uint64_t ev = static_cast<const Poly&>(e)[i];
                    const int64_t want = (ev>Q/2) ? static_cast<int64_t>(ev)-static_cast<int64_t>(Q) : static_cast<int64_t>(ev);
                    int64_t d = (ph[i] - want) % static_cast<int64_t>(Q);
                    if( d >  static_cast<int64_t>(Q/2) ) d -= static_cast<int64_t>(Q);
                    if( d < -static_cast<int64_t>(Q/2) ) d += static_cast<int64_t>(Q);
                    s2 += static_cast<double>(d)*d;
                    worst = std::max(worst, std::fabs(static_cast<double>(d)));
                    cnt++;
                }
                if( wrap ) wrapped++;
            }
            all_ok &= (worst < static_cast<double>(Q)/16);
        }
        const double sigma = std::sqrt(s2/cnt), model = std::sqrt(model_var);
        char msg[240];
        snprintf(msg, sizeof(msg), "layer %zu (w=%zu): 4 digits x %lu outputs (%zu wrapped) select correctly; "
                 "noise sigma %.0f vs model %.0f (ratio %.3f), max %.0f",
                 layer, w, n, wrapped, sigma, model, sigma/model, worst);
        check(all_ok && sigma/model>0.85 && sigma/model<1.05, msg);
    }
}

// one 2-bit layer at the largest shift with at least 4 sources per residue class (M = 4 or 8)
inline void test_p2_small_m(AmortizedScheme& scheme)
{
    size_t layer = 1;
    while( (n >> (2*(layer+1)-1)) >= 4 ) layer++;
    const size_t w = size_t(1) << (2*layer-1);
    printf("  [p2] scatter with few sources per class: layer %zu, w=%zu, M=%lu\n", layer, w, n/w);

    std::mt19937_64 gen(31);
    intel::hexl::AlignedVector64<uint64_t> acc(n*N), work(n*N);
    std::vector<Poly> msgs;
    random_accumulators(scheme, acc.data(), msgs, gen);
    bool ok = true;
    double worst = 0;
    for( size_t digit=0; digit<4; digit++ ) {
        auto key = scheme.make_p2_layer(layer, digit, (Q+2)/4);
        std::memcpy(work.data(), acc.data(), n*N*sizeof(uint64_t));
        scheme.p2_layer2(work.data(), layer, key);
        const size_t shift = digit*w;
        for( size_t t=0; t<n; t++ ) {
            const bool wrap = t<shift;
            Poly e = msgs[wrap ? n+t-shift : t-shift];
            if( wrap ) e = helper::automorphism(e, -1);
            const auto ph = acc_phase(scheme, work.data() + t*N);
            for( size_t i=0; i<N; i++ ) {
                const uint64_t ev = static_cast<const Poly&>(e)[i];
                const int64_t want = (ev>Q/2) ? static_cast<int64_t>(ev)-static_cast<int64_t>(Q) : static_cast<int64_t>(ev);
                int64_t d = (ph[i] - want) % static_cast<int64_t>(Q);
                if( d >  static_cast<int64_t>(Q/2) ) d -= static_cast<int64_t>(Q);
                if( d < -static_cast<int64_t>(Q/2) ) d += static_cast<int64_t>(Q);
                worst = std::max(worst, std::fabs(static_cast<double>(d)));
            }
        }
    }
    ok = worst < static_cast<double>(Q)/16;
    char msg[160];
    snprintf(msg, sizeof(msg), "4 digits x %lu outputs select correctly (max noise %.0f)", n, worst);
    check(ok, msg);
}

// the 1-bit CMux used as the odd last P2 layer: shift 2^(l_pos-1), wrapped entries through ksk_aut
inline void test_p2_last_layer(AmortizedScheme& scheme)
{
    const size_t rot = size_t(1) << (l_pos-1);
    printf("  [p2] last 1-bit layer (cmux_layer_ntt, shift %zu, wraps through ksk_aut)\n", rot);
    std::mt19937_64 gen(37);
    intel::hexl::AlignedVector64<uint64_t> acc(n*N), work(n*N);
    std::vector<Poly> msgs;
    random_accumulators(scheme, acc.data(), msgs, gen);
    std::vector<Poly> aut_f = folded(original_form(scheme, scheme.get_ksk_aut(), scheme.gadget_aut), scheme.gadget_aut);
    double worst = 0;
    for( int bit=0; bit<2; bit++ ) {
        std::vector<Poly> key = scheme.encrypt_onehot(bit==1, (Q+2)/4);
        AmortizedScheme::fold_key(key, scheme.gadget_Q, Q, true);
        scheme.cmux_layer_ntt(acc.data(), work.data(), rot, key, aut_f);
        const size_t shift = bit ? rot : 0;
        for( size_t t=0; t<n; t++ ) {
            const bool wrap = t<shift;
            Poly e = msgs[wrap ? n+t-shift : t-shift];
            if( wrap ) e = helper::automorphism(e, -1);
            const auto ph = acc_phase(scheme, work.data() + t*N);
            for( size_t i=0; i<N; i++ ) {
                const uint64_t ev = static_cast<const Poly&>(e)[i];
                const int64_t want = (ev>Q/2) ? static_cast<int64_t>(ev)-static_cast<int64_t>(Q) : static_cast<int64_t>(ev);
                int64_t d = (ph[i] - want) % static_cast<int64_t>(Q);
                if( d >  static_cast<int64_t>(Q/2) ) d -= static_cast<int64_t>(Q);
                if( d < -static_cast<int64_t>(Q/2) ) d += static_cast<int64_t>(Q);
                worst = std::max(worst, std::fabs(static_cast<double>(d)));
            }
        }
    }
    char msg[160];
    snprintf(msg, sizeof(msg), "bit 0 and 1 x %lu outputs (%zu wrapped) select correctly (max noise %.0f)", n, rot, worst);
    check(worst < static_cast<double>(Q)/16, msg);
}

inline void test_p2_end_to_end(AmortizedScheme& scheme)
{
    printf("  [p2] end to end: P2 bootstrap decrypts like the 1-bit bootstrap\n");
    scheme.gen_bs_key_p2((Q+2)/4);
    const uint64_t delta_q = (q+2)/4;
    Poly f = scheme.get_sk();
    for( int trial=0; trial<2; trial++ ) {
        Poly pt_a = generate_random_binary(n, q);
        Poly pt_b = generate_random_binary(n, q);
        auto ct_a = scheme.encrypt(pt_a, delta_q);
        auto ct_b = scheme.encrypt(pt_b, delta_q);
        auto ct   = scheme.nand(ct_a, ct_b);

        Poly bs1 = scheme.bootstrapping_ntt(ct);
        Poly bs2 = scheme.bootstrapping_p2(ct);
        auto ph1 = poly_mul(bs1, f, n, q);
        auto ph2 = poly_mul(bs2, f, n, q);
        bool same = true, correct = true;
        double s1 = 0, s2 = 0;
        for( size_t i=0; i<n; i++ ) {
            const uint64_t gt = (pt_a[i]+pt_b[i])<2 ? 1 : 0;
            const uint64_t b1 = ((4*ph1[i] + q/2) / q) % 2;
            const uint64_t b2 = ((4*ph2[i] + q/2) / q) % 2;
            same &= (b1==b2);
            correct &= (b2==gt);
            for( int which=0; which<2; which++ ) {
                const uint64_t phv = which ? static_cast<const Poly&>(ph2)[i] : static_cast<const Poly&>(ph1)[i];
                int64_t e = static_cast<int64_t>(phv) - static_cast<int64_t>(delta_q*gt);
                e %= static_cast<int64_t>(q);
                if( e >  static_cast<int64_t>(q/2) ) e -= static_cast<int64_t>(q);
                if( e < -static_cast<int64_t>(q/2) ) e += static_cast<int64_t>(q);
                (which ? s2 : s1) += static_cast<double>(e)*e;
            }
        }
        char msg[200];
        snprintf(msg, sizeof(msg), "trial %d: P2 output decrypts to NAND and equals the 1-bit result "
                 "(output sigma 1-bit %.0f, P2 %.0f)", trial, std::sqrt(s1/n), std::sqrt(s2/n));
        check(same && correct, msg);
    }
}


//---------------------------
//   P3-C: multi-bit LUT
//---------------------------

// nearest multiple of Q/(2p) to v: index u in [0, 2p) and distance |v - round(u Q/(2p))| (mod Q)
inline std::pair<uint64_t, int64_t> nearest_step(uint64_t v, uint64_t p) {
    const uint64_t u = static_cast<uint64_t>((static_cast<unsigned __int128>(v)*(4*p) + Q) / (2*Q)) % (2*p);
    const uint64_t centre = static_cast<uint64_t>((static_cast<unsigned __int128>(u)*Q + p) / (2*p)) % Q;
    int64_t d = static_cast<int64_t>(v) - static_cast<int64_t>(centre);
    if( d >  static_cast<int64_t>(Q/2) ) d -= static_cast<int64_t>(Q);
    if( d < -static_cast<int64_t>(Q/2) ) d += static_cast<int64_t>(Q);
    return { u, d<0 ? -d : d };
}

// (tv X^e)_0 + offset for every e in [0, 2N): L(m) Q/(2p) on the box of each message m, and a
// multiple of Q/(2p) (within rounding) everywhere, so that 2p f' times it vanishes mod Q
inline void test_lut_test_vector()
{
    printf("  [lut] test vector: (tv X^e)_0 + offset for all e in [0, 2N), p = 2, 4, 8, 16\n");
    std::mt19937_64 gen(11);
    for( uint64_t p : {2ULL, 4ULL, 8ULL, 16ULL} ) {
        AmortizedScheme s;   // the test vector needs no keys
        s.set_message_modulus(p);
        std::vector<uint64_t> table(p);
        for( auto& v : table ) v = gen() % p;
        const auto lut = s.make_lut(table);

        const size_t box = N/p;
        bool in_box = true, steps = true;
        int64_t worst = 0;
        Poly rot(N, Q);
        for( size_t e=0; e<2*N; e++ ) {
            helper::rotate(rot, lut.tv, static_cast<int64_t>(e));
            const uint64_t v = (static_cast<const Poly&>(rot)[0] + lut.offset) % Q;
            const auto [u, dist] = nearest_step(v, p);
            worst = std::max(worst, dist);
            steps &= (dist<=1);
            const size_t m = ((e + box/2) % (2*N)) / box;   // message box; m >= p: padding half
            if( m<p ) in_box &= (u==table[m]);
        }
        char msg[200];
        snprintf(msg, sizeof(msg), "p=%lu: every box reads its table entry, every exponent a multiple of Q/(2p) "
                 "(max rounding %ld)", static_cast<unsigned long>(p), static_cast<long>(worst));
        check(in_box && steps, msg);
    }
    bool threw = false;
    try { AmortizedScheme s; s.set_message_modulus(3); } catch( const std::exception& ) { threw = true; }
    check(threw, "p not a power of two is rejected");
}

// output error of a LUT bootstrap: rms over the slots and the number of wrong decryptions (and, if
// mean is given, the mean error over the slots; if step is given, the slot-to-slot spread
// sqrt(sum_i (e_i - e_{i+1})^2 / (2 (n - 1))), which leaves out whatever neighbouring slots share)
inline std::pair<double, size_t> lut_output_check(AmortizedScheme& s, Poly& out, const Poly& expect, uint64_t p,
                                                  double* mean = nullptr, double* step = nullptr)
{
    auto dec = s.decrypt_msg(out, p);
    auto ph  = s.phase(out);
    size_t wrong = 0;
    double s1 = 0, ss = 0, sd = 0;
    int64_t prev = 0;
    for( size_t i=0; i<n; i++ ) {
        wrong += (dec[i]!=expect[i]);
        const uint64_t centre = (q*expect[i] + p) / (2*p);
        int64_t e = static_cast<int64_t>(static_cast<const Poly&>(ph)[i]) - static_cast<int64_t>(centre);
        e %= static_cast<int64_t>(q);
        if( e >  static_cast<int64_t>(q/2) ) e -= static_cast<int64_t>(q);
        if( e < -static_cast<int64_t>(q/2) ) e += static_cast<int64_t>(q);
        s1 += static_cast<double>(e);
        ss += static_cast<double>(e)*e;
        if( i>0 ) sd += static_cast<double>(e - prev)*static_cast<double>(e - prev);
        prev = e;
    }
    if( mean ) *mean = s1/n;
    if( step ) *step = std::sqrt(sd/(2.0*(n - 1)));
    return { std::sqrt(ss/n), wrong };
}

// p = 2 on the binary keys (f_Q = 1 + 4f'): a table bootstrap with the LUT encoding
inline void test_lut_binary(AmortizedScheme& scheme)
{
    printf("  [lut] p=2 on the binary keys: NOT and constant tables\n");
    for( const auto& table : { std::vector<uint64_t>{1, 0}, std::vector<uint64_t>{1, 1} } ) {
        const auto lut = scheme.make_lut(table);
        Poly m = generate_random_message(n, q, 2);
        auto ct = scheme.encrypt(m, AmortizedScheme::msg_delta(q, 2));
        Poly out = scheme.bootstrapping_ntt(ct, lut);
        Poly expect(n, q);
        for( size_t i=0; i<n; i++ ) expect[i] = table[m[i]];
        const auto [rms, wrong] = lut_output_check(scheme, out, expect, 2);
        char msg[200];
        snprintf(msg, sizeof(msg), "table {%lu,%lu}: %zu/%lu outputs wrong (output rms %.0f)",
                 static_cast<unsigned long>(table[0]), static_cast<unsigned long>(table[1]), wrong,
                 static_cast<unsigned long>(n), rms);
        check(wrong==0, msg);
    }
}

// p > 2 end to end: keys with f_Q = 1 + 2p f'; random messages and a random table through the P0
// path, the original path (bit-exact), P2 (same decryption), and a second bootstrap that reads the
// first one's output (bootstrapped input noise). Output noise against the p-aware noise model. The
// external key switch at q gives every key set a fixed share of the slots' errors: its digits have
// mean -1/2 (base 4: -2..1, R4-1), and that mean times the fixed KSK noise is the same in every
// bootstrap of the key set, a slow pattern over the slots (a random walk in the slot index). Its slot
// average is the key's own offset, about 0.2 sigma from key set to key set (one key's rms carried it
// up to 1.18 times the model); the rest varies much more: 0.25 sigma rms on average and 0.58 at most
// over 40 key sets of an n=2048 build whose noise is 98 % key switch (ACC_Q=203274241, widths 7,7,7,7),
// and about 0.7 sigma in the key set that carried the spread around the mean to 1.19 times the model
// (S6 M-3).
// So the slot-to-slot spread (neighbouring slots differenced: the pattern cancels, independent noise
// does not) is held to the model without the digit mean's part D = n N l_q sigma^2 / 4 (the model
// counts E[d^2] = gamma2 = 1/4 + the digits' variance in its KSK-noise term: one sixth of that term at
// base 4, half at base 2; D = 0 when the key switch runs at a raised Q', which scales it by (q/Q')^2),
// so it reads about 1 at any base. The other two are bounded relative to their own size: the pattern's
// variance over the slots (mean about (2/3) D) below 10 D / E + 0.1 sigma^2 (15 times that mean plus
// room for the estimate's sampling error when D is 0; the 1.19 key set needed about 9 times), and the
// mean (key-to-key sd sqrt(D / 3E): 0.16 sigma at base 4, 0.38 at base 2) below max(1, 5 sqrt(D / 3E)).
inline void test_lut_end_to_end(uint64_t p)
{
    printf("  [lut] end to end, p=%lu: f_Q = 1 + %lu f', P0 == original path, P2, chained bootstrap\n",
           static_cast<unsigned long>(p), static_cast<unsigned long>(2*p));
    AmortizedScheme s;
    s.set_message_modulus(p);
    keygen_amortized(s);
    bool threw = false;
    try { s.set_message_modulus(2); } catch( const std::exception& ) { threw = true; }
    check(threw, "set_message_modulus() after the accumulator key is rejected");

    const auto model = noise::budget(n, q, N, Q, hamming, l_pos, s.gadget_Q, s.gadget_aut, s.gadget_q,
                                     s.acc_noise_variance(), 0.5, 0.5, p);
    Poly m = generate_random_message(n, q, p);
    auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
    const auto L1 = s.make_lut(random_lut_table(p, false));
    const auto L2 = s.make_lut(random_lut_table(p, false));
    Poly e1(n, q), e2(n, q);
    for( size_t i=0; i<n; i++ ) { e1[i] = L1.table[m[i]]; e2[i] = L2.table[e1[i]]; }

    Poly out = s.bootstrapping_ntt(ct, L1);
    double mean1 = 0, step1 = 0;
    const auto [rms1, wrong1] = lut_output_check(s, out, e1, p, &mean1, &step1);
    const double sigma   = std::sqrt(model.E_corrected);
    const double d_mean  = s.ks_raised() ? 0.0                                       // the digit mean's part D
                         : 0.25*static_cast<double>(n)*static_cast<double>(N)*static_cast<double>(s.gadget_q.L)*0.5;
    const double spread  = std::sqrt(std::max(0.0, rms1*rms1 - mean1*mean1))/sigma;
    const double slot    = step1/std::sqrt(model.E_corrected - d_mean);             // slot to slot, against E - D
    const double pattern = std::sqrt(std::max(0.0, spread*spread - step1*step1/model.E_corrected));   // the key set's
    const double pat_cap = std::sqrt(10.0*d_mean/model.E_corrected + 0.1);                            // slot pattern
    const double off_cap = std::max(1.0, 5.0*std::sqrt(d_mean/(3.0*model.E_corrected)));
    const double offset  = mean1/sigma;
    char msg[320];
    snprintf(msg, sizeof(msg), "P0 path: %zu/%lu outputs wrong (p=%lu); slot-to-slot spread / sqrt(E - D) %.3f; over sqrt(E): the "
             "key's slot pattern %.3f (cap %.2f), mean %+.3f (cap %.2f), spread around the mean %.3f, rms %.3f (sqrt(E) %.0f, D/E %.3f, "
             "half box %.0f)", wrong1, static_cast<unsigned long>(n), static_cast<unsigned long>(p), slot, pattern, pat_cap, offset, off_cap,
             spread, rms1/sigma, sigma, d_mean/model.E_corrected, q/(4.0*p));
    check(wrong1==0 && slot>0.8 && slot<1.15 && pattern<pat_cap && std::fabs(offset)<off_cap, msg);

    Poly out_legacy = s.bootstrapping_legacy(ct, L1);
    check(hash_words(static_cast<const Poly&>(out_legacy).data(), n)==hash_words(static_cast<const Poly&>(out).data(), n),
          "original path with the same test vector and offset: identical ciphertext");

    Poly out2 = s.bootstrapping_ntt(out, L2);
    const auto [rms2, wrong2] = lut_output_check(s, out2, e2, p);
    snprintf(msg, sizeof(msg), "second bootstrap of the output: %zu/%lu outputs wrong (rms %.0f)",
             wrong2, static_cast<unsigned long>(n), rms2);
    check(wrong2==0, msg);

    s.gen_bs_key_p2((Q+2)/4);
    Poly out_p2 = s.bootstrapping_p2(ct, L1);
    const auto [rms3, wrong3] = lut_output_check(s, out_p2, e1, p);
    snprintf(msg, sizeof(msg), "P2 path: %zu/%lu outputs wrong; output rms / P2 model = %.3f",
             wrong3, static_cast<unsigned long>(n), rms3/std::sqrt(model.E_p2));
    check(wrong3==0, msg);
}

//---------------------------
//   P3-A: two keys
//---------------------------

// F -> f_s switch: c' f_s - c F = sum_l d_l e_l, variance n W (sigma_e^2 + 1/12) (NAF digits; the e_l are rounded
// Gaussians, R4 final V5); then NAND end to end with users under F and the blind rotation under f_s (P0, original and
// P2 paths)
inline void test_two_key()
{
    const double sigma_e = 40.0;
    printf("  [twokey] dense user key F, sparse bootstrapping key f_s, switch with sigma_e=%.0f (base 2, NAF)\n", sigma_e);
    AmortizedScheme s;
    keygen_two_key(s, sigma_e);

    size_t wF = 0, ws = 0;
    for( size_t i=0; i<n; i++ ) { wF += (s.get_sk()[i]!=0); ws += (s.bs_key()[i]!=0); }
    const auto gaps = sparse_key_gaps(sparse_key_positions(s.bs_key()));
    char msg[240];
    // F is ternary with P(0) = 1/2, so its weight is Binomial(n, 1/2): within n/2 +- n/10 except with
    // probability 1.3e-10 at n = 1024 and below 1e-18 for n >= 2048
    snprintf(msg, sizeof(msg), "F dense (weight %zu of %lu, about n/2), f_s sparse (weight %zu = h) and accepted at R_pos=2^%zu",
             wF, static_cast<unsigned long>(n), ws, l_pos);
    check(10*wF > 4*n && 10*wF < 6*n && ws==hamming && sparse_key_accepted(gaps, size_t(1) << l_pos), msg);

    // the switch on uniform ciphertexts: error = phase under f_s - phase under F
    std::mt19937_64 gen(5);
    double ss = 0;
    size_t cnt = 0;
    for( int t=0; t<4; t++ ) {
        Poly c = random_poly(n, q, gen);
        Poly sw = s.key_switch_to_sparse(c);
        auto a = s.phase_bs(sw);
        auto b = s.phase(c);
        for( size_t i=0; i<n; i++ ) {
            int64_t e = (static_cast<int64_t>(a[i]) - static_cast<int64_t>(b[i])) % static_cast<int64_t>(q);
            if( e >  static_cast<int64_t>(q/2) ) e -= static_cast<int64_t>(q);
            if( e < -static_cast<int64_t>(q/2) ) e += static_cast<int64_t>(q);
            ss += static_cast<double>(e)*e;
            cnt++;
        }
    }
    const double model = noise::two_key_variance(n, sigma_e, q);
    const double ratio = std::sqrt(ss/cnt)/std::sqrt(model);
    snprintf(msg, sizeof(msg), "switch error rms / model sqrt(n W (sigma_e^2 + 1/12)) = %.3f (l=%zu, NAF weight W=%.3f, model sigma %.0f)",
             ratio, s.two_key_gadget().L, helper::naf_weight_mean(q), std::sqrt(model));
    check(ratio>0.95 && ratio<1.05, msg);

    // NAF digits: sum_l 2^l d_l = centred x, digits in {-1,0,1}, no two adjacent nonzeros
    {
        Poly c = random_poly(n, q, gen);
        std::vector<Poly> d = create_poly_vector(s.two_key_gadget().L, n, q);
        helper::naf_decomposition(d, c);
        bool ok = true;
        for( size_t j=0; j<n; j++ ) {
            int64_t x = 0, prev = 0;
            for( size_t l=s.two_key_gadget().L; l-->0; ) {
                const uint64_t v = static_cast<const Poly&>(d[l])[j];
                const int64_t dl = v==0 ? 0 : (v==1 ? 1 : (v==q-1 ? -1 : 99));
                ok &= (dl!=99) && !(dl!=0 && prev!=0);
                prev = dl;
                x = 2*x + dl;
            }
            const int64_t cx = static_cast<int64_t>(c[j]) > static_cast<int64_t>(q/2) ? static_cast<int64_t>(c[j]) - static_cast<int64_t>(q) : static_cast<int64_t>(c[j]);
            ok &= (x==cx);
        }
        check(ok, "NAF digits: in {-1,0,1}, non-adjacent, sum 2^l d_l = centred x");
    }

    // NAND end to end on the P0 path; output noise is that of the one-key scheme
    const uint64_t delta_q = (q+2)/4;
    Poly pt_a = generate_random_binary(n, q);
    Poly pt_b = generate_random_binary(n, q);
    auto ct_a = s.encrypt(pt_a, delta_q);
    auto ct_b = s.encrypt(pt_b, delta_q);
    auto ct   = s.nand(ct_a, ct_b);
    Poly expect(n, q);
    for( size_t i=0; i<n; i++ ) expect[i] = (pt_a[i]+pt_b[i])<2 ? 1 : 0;
    Poly bs = s.bootstrapping_ntt(ct);
    const auto [rms, wrong] = lut_output_check(s, bs, expect, 2);
    auto bmodel = noise::budget(n, q, N, Q, hamming, l_pos, s.gadget_Q, s.gadget_aut, s.gadget_q, s.acc_noise_variance());
    snprintf(msg, sizeof(msg), "NAND under F, bootstrapped under f_s: %zu/%lu wrong; output rms / corrected model = %.3f",
             wrong, static_cast<unsigned long>(n), rms/std::sqrt(bmodel.E_corrected));
    check(wrong==0, msg);

    // the original path with the same keys: identical ciphertext (both switch first)
    Poly bs_legacy = s.bootstrapping_legacy(ct);
    check(hash_words(static_cast<const Poly&>(bs_legacy).data(), n)==hash_words(static_cast<const Poly&>(bs).data(), n),
          "original path with two keys: identical ciphertext");

    // P2 keys from f_s
    s.gen_bs_key_p2((Q+2)/4);
    Poly bs2 = s.bootstrapping_p2(ct);
    const auto [rms2, wrong2] = lut_output_check(s, bs2, expect, 2);
    snprintf(msg, sizeof(msg), "P2 path with two keys: %zu/%lu wrong (rms %.0f)", wrong2, static_cast<unsigned long>(n), rms2);
    check(wrong2==0, msg);

    bool threw = false;
    try { AmortizedScheme t; fit_test_noise(t); t.gen_sk_key(); t.set_two_key(true); } catch( const std::exception& ) { threw = true; }
    check(threw, "set_two_key() after gen_sk_key() is rejected");
    threw = false;
    try { s.gen_two_key_ksk(0.5); } catch( const std::exception& ) { threw = true; }
    check(threw, "sigma_e < 1 (almost the noiseless ratio F / f_s) is rejected");
}

// p = 4 lookup table under two keys, P0 and P2 paths. The table is not symmetric, so an
// accumulator that wraps but starts from tv (instead of tv(X^-1)) would read the wrong entry:
// this checks that the wrap rule uses the sparse key's positions (first_wrapping_acc on f_s)
inline void test_two_key_lut()
{
    const uint64_t p = 4;
    const double sigma_e = 8.0;
    printf("  [twokey] p=%lu lookup table under two keys (sigma_e=%.0f), P0 and P2 paths\n", static_cast<unsigned long>(p), sigma_e);
    AmortizedScheme s;
    s.set_message_modulus(p);
    keygen_two_key(s, sigma_e);

    const auto lut = s.make_lut({1, 3, 0, 2});
    Poly m = generate_random_message(n, q, p);
    auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
    Poly expect(n, q);
    for( size_t i=0; i<n; i++ ) expect[i] = lut.table[m[i]];

    const size_t wrap = s.first_wrapping_acc();
    const auto pos = sparse_key_positions(s.bs_key());
    char msg[240];
    snprintf(msg, sizeof(msg), "wrapping accumulators follow f_s: first_wrapping_acc = n - s_max(f_s) = %zu", wrap);
    check(!pos.empty() && wrap==n-pos[0], msg);

    Poly out = s.bootstrapping_ntt(ct, lut);
    const auto [rms, wrong] = lut_output_check(s, out, expect, p);
    snprintf(msg, sizeof(msg), "P0 path: %zu/%lu outputs wrong (rms %.0f)", wrong, static_cast<unsigned long>(n), rms);
    check(wrong==0, msg);

    s.gen_bs_key_p2((Q+2)/4);
    Poly out2 = s.bootstrapping_p2(ct, lut);
    const auto [rms2, wrong2] = lut_output_check(s, out2, expect, p);
    snprintf(msg, sizeof(msg), "P2 path: %zu/%lu outputs wrong (rms %.0f)", wrong2, static_cast<unsigned long>(n), rms2);
    check(wrong2==0, msg);
}

//---------------------------
//   R4-1: external key switch at a raised modulus Q' under the dense user key F
//---------------------------

// the noise model of a scheme whose key switch is at its ks_modulus() (raised terms when raised)
inline noise::Budget scheme_model(const AmortizedScheme& s, uint64_t p)
{
    noise::ModelInputs in;
    in.n = n;  in.q = q;  in.N = N;  in.Q = Q;  in.h = hamming;  in.lpos = l_pos;
    in.gQ = &s.gadget_Q;  in.gAut = &s.gadget_aut;  in.gq = &s.gadget_q;
    in.s2 = s.acc_noise_variance();   // R4-4: the scheme's noise (fit_test_noise)
    in.p_msg = p;
    if( s.ks_raised() ) in.q_ks = s.ks_modulus();
    return noise::budget(in);
}

// two keys with the key switch at Q', gadget (B', drop') at Q', in the canonical key-generation order
inline void keygen_raised(AmortizedScheme& s, uint64_t p, uint64_t Qk, uint64_t base, uint64_t drop, double sigma_e)
{
    s.set_message_modulus(p);
    s.set_two_key(true);
    s.set_ks_modulus(Qk);
    fit_test_noise(s);   // R4-4
    s.gen_sk_key();
    s.gen_evk_key((5*q+4) / 8);
    s.gen_gadget_matrix(base, drop, acc_gadget_widths, aut_gadget_widths);
    s.gen_two_key_ksk(sigma_e);
    s.gen_bs_key((Q+2) / 4);
    s.gen_ks_key();
    s.gen_automorphism_ks_key();
}

// R4-4 part two: keygen_raised's key set (two keys, the key switch at Qk with the gadget (base, drop), sigma_e) with the
// P2 schedule `spec` set right after gen_gadget_matrix() (S4a's rule) and P2 keys instead of P0 keys; ksk_aut only if
// the schedule ends with a 1-bit tail
inline void keygen_raised_schedule(AmortizedScheme& s, uint64_t p, uint64_t Qk, uint64_t base, uint64_t drop,
                                   double sigma_e, const std::string& spec)
{
    s.set_message_modulus(p);
    s.set_two_key(true);
    s.set_ks_modulus(Qk);
    fit_test_noise(s);   // R4-4
    s.gen_sk_key();
    s.gen_evk_key((5*q+4) / 8);
    s.gen_gadget_matrix(base, drop, acc_gadget_widths, aut_gadget_widths);
    s.set_p2_schedule(spec, 0);   // R4-3: draws no random number
    s.gen_two_key_ksk(sigma_e);
    s.gen_bs_key_p2((Q+2) / 4);
    s.gen_ks_key();
    if( s.p2_has_last() ) s.gen_automorphism_ks_key();
}

// decompose xs (values mod `mod`) with g; the largest |sum_j g_j d_j - x| (centred mod `mod`) and
// whether every digit, centred, lies in [-2^(w_j-1), 2^(w_j-1))
inline std::pair<int64_t, bool> recomposition_check(const helper::Gadget& g, const Poly& xs, uint64_t mod)
{
    std::vector<Poly> d = create_poly_vector(g.L, xs.size(), mod);
    helper::gadget_decomposition(d, xs, g);
    const int64_t m = static_cast<int64_t>(mod);
    int64_t worst = 0;
    bool digits = true;
    for( size_t i=0; i<xs.size(); i++ ) {
        __int128 rec = 0;
        for( size_t j=0; j<g.L; j++ ) {
            const uint64_t v = static_cast<const Poly&>(d[j])[i];
            const int64_t c = (v>mod/2) ? static_cast<int64_t>(v)-m : static_cast<int64_t>(v);
            const int64_t half = int64_t(1) << (g.width[j]-1);
            digits &= (c>=-half && c<half);
            rec += static_cast<__int128>(c)*static_cast<__int128>(g.mat[j]);
        }
        int64_t e = static_cast<int64_t>(((static_cast<__int128>(static_cast<const Poly&>(xs)[i]) - rec) % m + m) % m);
        if( e>m/2 ) e -= m;
        worst = std::max(worst, e<0 ? -e : e);
    }
    return { worst, digits };
}

// design_ks 9: checks 1-11 (check 4 per critique F7), with Q' = ks_mod_for_bits(28), its default
// gadget (512, 2, 10), p = 4 and sigma_e = 8, whatever the build's own key-switch options are
inline void test_raised_ks()
{
    const int bits = 28;
    const uint64_t p  = 4;
    const uint64_t Qk = ks_mod_for_bits(bits);
    const uint64_t Bk = ks_default_base(bits), dk = ks_default_drop(bits);
    const double sigma_e = 8.0;
    printf("  [ksraise] external key switch at Q'=%lu (2^%d table prime) under F, default gadget (B'=%lu, drop'=%lu), "
           "p=%lu, sigma_e=%.0f\n", static_cast<unsigned long>(Qk), bits, static_cast<unsigned long>(Bk),
           static_cast<unsigned long>(dk), static_cast<unsigned long>(p), sigma_e);
    char msg[320];

    // 1. refusals: one key (also set_two_key(false) once raised); a modulus that is not a prime = 1 mod 2n
    // in (q, 2^30]; after gen_sk_key()
    check(throws_with([&]{ AmortizedScheme t; t.set_ks_modulus(Qk); }, "needs two keys")
          && throws_with([&]{ AmortizedScheme t; t.set_two_key(true); t.set_ks_modulus(Qk); t.set_two_key(false); }, "needs two keys"),
          "set_ks_modulus with one key is refused (the KSK would put the sparse key at Q'), and so is set_two_key(false) after it");
    struct Bad { uint64_t mod; const char* reason; };
    const Bad bad[] = { { (1ULL<<28)+1, "must be prime" }, { 268435399, "= 1 mod 2n" },
                        { 786433, "q < Q' <= 2^30" }, { 2147352577, "q < Q' <= 2^30" } };
    bool refused = true;
    for( const auto& b : bad ) {
        refused &= throws_with([&]{ AmortizedScheme t; t.set_two_key(true); t.set_ks_modulus(b.mod); }, b.reason);
    }
    check(refused, "set_ks_modulus refuses 2^28+1 (composite), 268435399 (prime, not = 1 mod 2n), 786433 (< q) and "
                   "2147352577 (> 2^30), naming the reason");

    AmortizedScheme s;
    keygen_raised(s, p, Qk, Bk, dk, sigma_e);
    check(throws_with([&]{ s.set_ks_modulus(ks_mod_for_bits(27)); }, "before gen_sk_key"),
          "set_ks_modulus after gen_sk_key() is refused");

    // 2. the gadget at Q' and the KSK words
    {
        uint32_t mx = 0;
        for( size_t i=0; i<N; i++ ) {
            for( size_t j=0; j<s.l_q; j++ ) {
                const uint32_t* k = s.ksk_ntt(i, j);
                for( size_t t=0; t<n; t++ ) mx = std::max(mx, k[t]);
            }
        }
        snprintf(msg, sizeof(msg), "gadget at Q': l'=%zu digits of 2^%lu, drop'=%lu; every KSK word < Q' (max %u); KSK %zu bytes = N l' n 4",
                 s.l_q, static_cast<unsigned long>(s.gadget_q.logb), static_cast<unsigned long>(s.gadget_q.drop), mx, s.ksk_bytes());
        check(s.ks_raised() && s.ks_modulus()==Qk && s.l_q==2 && s.gadget_q.base==Bk && s.gadget_q.drop==dk && mx<Qk
              && s.ksk_bytes()==static_cast<size_t>(N)*2*n*4, msg);
    }

    // 3. decomposition at Q': random values and the edges 0, Q'-1, Q'/2, Q'/2+1
    {
        std::mt19937_64 gen(3);
        Poly x(n, Qk);
        const uint64_t edge[4] = { 0, Qk-1, Qk/2, Qk/2+1 };
        for( size_t i=0; i<n; i++ ) x[i] = (i<4) ? edge[i] : gen() % Qk;
        const auto [worst, digits] = recomposition_check(s.gadget_q, x, Qk);
        snprintf(msg, sizeof(msg), "decomposition at Q': digits in [-B'/2, B'/2), sum_j g_j d_j within 2^(drop'-1) = %lld of x "
                 "mod Q' (max %lld; edges 0, Q'-1, Q'/2, Q'/2+1)", 1LL << (dk-1), static_cast<long long>(worst));
        check(digits && worst<=(int64_t(1) << (dk-1)), msg);
    }

    // 4. critique F7: no lost-carry guard. Q' = 2^24 - 16383 with (16, 2, 16): every input whose top
    //    digit wraps (t = x + offset in [2^24 - 2^15, Q'-1]), and every x in that range, still
    //    reconstructs within 2^15 (exhaustive, 16,385 values each)
    {
        const uint64_t Qc = 16760833;
        const uint64_t lo = (uint64_t(1) << 24) - (uint64_t(1) << 15);
        bool built = true;
        helper::Gadget g;
        try { g = helper::init_gadget(16, Qc, 16); } catch( const std::exception& ) { built = false; }
        int64_t worst = -1;
        bool digits = false;
        if( built ) {
            Poly xs(2*(Qc-lo), Qc);
            for( uint64_t v=lo; v<Qc; v++ ) {
                xs[v-lo] = v;                                      // x in [2^24 - 2^15, Q'-1]
                xs[(Qc-lo) + (v-lo)] = (v + Qc - g.offmod) % Qc;   // x + offset = v: the top digit wraps
            }
            std::tie(worst, digits) = recomposition_check(g, xs, Qc);
        }
        snprintf(msg, sizeof(msg), "init_gadget(16, 16760833, 16) builds (no lost-carry guard) and all 16,385 inputs in "
                 "[2^24 - 2^15, Q'-1] and the 16,385 whose top digit wraps reconstruct within 2^15 mod Q' (max %lld)",
                 static_cast<long long>(worst));
        check(built && digits && worst>=0 && worst<=(int64_t(1) << 15), msg);
    }

    // 5. the lazily reduced key switch at Q' == term by term at Q', then the same Q' -> q
    {
        std::mt19937_64 gen(19);
        bool ok = true;
        for( int trial=0; trial<2; trial++ ) {
            std::vector<Poly> ct;
            for( size_t k=0; k<n; k++ ) ct.push_back(random_poly(N, Qk, gen));
            Poly ref = reference_key_switch(s, ct);
            Poly res = s.keySwitching(ct);
            ok &= equal(ref, res) && res.mod()==q;
        }
        check(ok, "keySwitching at Q' == term-by-term EltwiseMultMod/EltwiseAddMod at Q' followed by the same Q' -> q "
                  "(2 random inputs, result at q)");
    }

    const auto model = scheme_model(s, p);

    // 6. pipeline Q -> Q' -> KS -> q: 2 x n random accumulators through finalize_ntt()
    {
        std::mt19937_64 gen(11);
        NoiseStats st;
        for( int t=0; t<2; t++ ) st.record_vector(s.ks_pipeline_errors(gen, (Q+4)/8));
        const double sm = std::sqrt(model.E_ms + model.E_ks);
        const double r = st.rms()/sm;
        snprintf(msg, sizeof(msg), "Q -> Q' -> key switch at Q' -> q on %zu random slots: error rms %.1f, model sqrt(E_ms + E_ks) "
                 "%.1f, ratio %.3f (band 0.95-1.05; mean %.2f)", st.count(), st.rms(), sm, r, st.mean());
        check(r>0.95 && r<1.05, msg);
    }

    // 7-9. p = 4 table: P0 path (0 wrong, rms against the corrected model), original path identical, P2 path
    {
        const auto lut = s.make_lut({1, 3, 0, 2});
        Poly m = generate_random_message(n, q, p);
        auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
        Poly expect(n, q);
        for( size_t i=0; i<n; i++ ) expect[i] = lut.table[m[i]];

        Poly out = s.bootstrapping_ntt(ct, lut);
        const auto [rms, wrong] = lut_output_check(s, out, expect, p);
        const double ratio = rms/std::sqrt(model.E_corrected);
        snprintf(msg, sizeof(msg), "P0 path, p=4 table: %zu/%lu outputs wrong; output rms / corrected model = %.3f (band 0.8-1.15; "
                 "model sigma %.0f)", wrong, static_cast<unsigned long>(n), ratio, std::sqrt(model.E_corrected));
        check(wrong==0 && ratio>0.8 && ratio<1.15, msg);

        Poly out_l = s.bootstrapping_legacy(ct, lut);
        check(hash_words(static_cast<const Poly&>(out_l).data(), n)==hash_words(static_cast<const Poly&>(out).data(), n),
              "original path with the raised key switch: identical ciphertext");

        s.gen_bs_key_p2((Q+2)/4);
        Poly out2 = s.bootstrapping_p2(ct, lut);
        const auto [rms2, wrong2] = lut_output_check(s, out2, expect, p);
        snprintf(msg, sizeof(msg), "P2 path, p=4 table: %zu/%lu outputs wrong (rms %.0f, P2 model sigma %.0f)",
                 wrong2, static_cast<unsigned long>(n), rms2, std::sqrt(model.E_p2));
        check(wrong2==0, msg);
    }

    // 10. NAND (p = 2 keys) through the raised key switch
    {
        AmortizedScheme t;
        keygen_raised(t, 2, Qk, Bk, dk, sigma_e);
        const uint64_t delta_q = (q+2)/4;
        Poly pt_a = generate_random_binary(n, q);
        Poly pt_b = generate_random_binary(n, q);
        auto ct_a = t.encrypt(pt_a, delta_q);
        auto ct_b = t.encrypt(pt_b, delta_q);
        auto ct   = t.nand(ct_a, ct_b);
        Poly expect(n, q);
        for( size_t i=0; i<n; i++ ) expect[i] = (pt_a[i]+pt_b[i])<2 ? 1 : 0;
        Poly bs = t.bootstrapping_ntt(ct);
        const auto [rms, wrong] = lut_output_check(t, bs, expect, 2);
        snprintf(msg, sizeof(msg), "NAND (p=2 keys) through the raised key switch: %zu/%lu wrong (rms %.0f, corrected model sigma %.0f)",
                 wrong, static_cast<unsigned long>(n), rms, std::sqrt(scheme_model(t, 2).E_corrected));
        check(wrong==0, msg);
    }

    // 11. the build's own Q' and gadget at Q' (KS_QBITS builds)
#ifdef KS_QBITS_OVERRIDE
    {
        const int b = static_cast<int>(ks_qbits);
        const uint64_t Qb = ks_mod_for_bits(b);
        bool ok = Qb!=0 && intel::hexl::IsPrime(Qb) && Qb % (uint64_t(1) << 14)==1 && std::bit_width(Qb-1)==static_cast<unsigned>(b);
        size_t L = 0;
        if( ok ) {
            const helper::Gadget g = helper::init_gadget(amortized_bq, Qb, amortized_dropq);
            L = g.L;
            ok &= (L>=1 && L<=4);
        }
        snprintf(msg, sizeof(msg), "this build (KS_QBITS=%d): Q'=%lu is prime, = 1 mod 2^14, %d bits; its gadget at Q' "
                 "(%lu, %zu, %lu) has l' <= 4", b, static_cast<unsigned long>(Qb), b, static_cast<unsigned long>(amortized_bq),
                 L, static_cast<unsigned long>(amortized_dropq));
        check(ok, msg);
    }
#else
    printf("    [skip] check 11 (the build's Q' and its gadget at Q'): this build has no KS_QBITS\n");
#endif
}

//---------------------------
//   R4-4: [p4b] the accumulator noise of 4b, [p4c] the rejection-sampling delta and the sigma_e floor,
//   [lut34] 3/4-bit lookup tables end to end. The three groups run after every other group, so the
//   earlier groups draw the keys they always drew in a FIXED_SEED build.
//---------------------------

// R4-4: the UNIFORM and CBD branches of generate_acc_noise() at 29ddfcf (src/NTRU.cpp:22-42), verbatim, on a given
// generator: [p4b] sampler checks that the eta <= 32 and UNIFORM paths draw exactly what they drew before
inline void ref_acc_noise_29ddfcf(Poly& poly, const NoiseDist& dist, std::mt19937_64& gen)
{
    const uint64_t mod = poly.mod();
    uint64_t* ptr = poly.data();
    const size_t len = poly.size();

    if( dist.kind==NoiseDist::UNIFORM ) {
        // uniform on {-B..B}, rejection sampling (no modulo bias)
        const uint64_t B = dist.param;
        const uint64_t m = 2*B+1;
        const uint64_t limit = (UINT64_MAX / m) * m;
        for( size_t i=0; i<len; i++ ) {
            uint64_t r;
            do { r = gen(); } while( r>=limit );
            const int64_t v = static_cast<int64_t>(r % m) - static_cast<int64_t>(B);
            ptr[i] = (v<0) ? mod - static_cast<uint64_t>(-v) : static_cast<uint64_t>(v);
        }
    } else if( dist.kind==NoiseDist::CBD ) {
        // centered binomial: sum of eta differences of fair bits (variance eta/2)
        const uint32_t eta = dist.param;
        if( eta<1 || eta>32 ) throw std::runtime_error("CBD: eta must be in [1,32]");
        const uint64_t mask = (eta==32) ? 0xFFFFFFFFULL : ((1ULL<<eta)-1);
        for( size_t i=0; i<len; i++ ) {
            const uint64_t r = gen();
            const int64_t v = static_cast<int64_t>(std::popcount(r & mask)) - static_cast<int64_t>(std::popcount((r>>32) & mask));
            ptr[i] = (v<0) ? mod - static_cast<uint64_t>(-v) : static_cast<uint64_t>(v);
        }
    } else {
        throw std::runtime_error("unknown noise distribution");
    }
}

// [p4b] sampler: checks 1-3 and 3b of the S5a spec (4.2); only generators the test creates
inline void test_p4b_sampler()
{
    printf("  [p4b] sampler: eta <= 32 and UNIFORM unchanged, multi-word CBD up to eta = 1024, the VAR16-VAR128 presets\n");
    char msg[320];
    const size_t len = size_t(1) << 16;

    // 1. eta <= 32 and UNIFORM: the same coefficients and the same generator state as the 29ddfcf code
    {
        const NoiseDist ds[] = { {NoiseDist::CBD, 1}, {NoiseDist::CBD, 2}, {NoiseDist::CBD, 16}, {NoiseDist::CBD, 31},
                                 {NoiseDist::CBD, 32}, {NoiseDist::UNIFORM, 1}, {NoiseDist::UNIFORM, 2},
                                 {NoiseDist::UNIFORM, 3}, {NoiseDist::UNIFORM, 4} };
        bool same = true;
        uint64_t seed = 0x52344234;
        for( const auto& d : ds ) {
            std::mt19937_64 g1(seed), g2(seed);
            Poly a(len, Q), b(len, Q);
            generate_acc_noise_with(a, d, g1);
            ref_acc_noise_29ddfcf(b, d, g2);
            same &= std::memcmp(static_cast<const Poly&>(a).data(), static_cast<const Poly&>(b).data(), len*sizeof(uint64_t))==0;
            same &= g1()==g2();
            ++seed;
        }
        check(same, "CBD eta in {1, 2, 16, 31, 32} and UNIFORM B in {1, 2, 3, 4}: the same 2^16 coefficients (memcmp) and the "
                    "same generator state afterwards as the 29ddfcf sampler");
    }

    // 2. multi-word CBD: variance eta/2 within 1% (about 7 standard errors at 2^20 samples), mean, support, and
    //    exactly ceil(eta/32) words per coefficient
    for( uint32_t eta : { 33u, 48u, 64u, 96u, 128u, 256u, 1024u } ) {
        const NoiseDist d{NoiseDist::CBD, eta};
        std::mt19937_64 g1(0x434244 + eta), g2(0x434244 + eta);
        Poly p(len, Q);
        double s1 = 0, s2 = 0;
        size_t cnt = 0;
        bool in_range = true;
        for( int rep=0; rep<16; rep++ ) {
            generate_acc_noise_with(p, d, g1);
            for( size_t i=0; i<len; i++ ) {
                const uint64_t x = static_cast<const Poly&>(p)[i];
                const int64_t v = (x>Q/2) ? static_cast<int64_t>(x)-static_cast<int64_t>(Q) : static_cast<int64_t>(x);
                in_range &= (v>=-static_cast<int64_t>(eta) && v<=static_cast<int64_t>(eta));
                s1 += static_cast<double>(v); s2 += static_cast<double>(v)*static_cast<double>(v); cnt++;
            }
        }
        g2.discard(static_cast<unsigned long long>(cnt)*((eta+31)/32));
        const bool words = g1()==g2();
        const double mean = s1/static_cast<double>(cnt), var = s2/static_cast<double>(cnt) - mean*mean, want = d.variance();
        snprintf(msg, sizeof(msg), "CBD eta=%u (%u words per coefficient): variance %.4f (want %.1f, within 1%%), mean %+.4f, |v| <= eta, "
                 "%zu samples at Q=%lu, generator advanced by exactly %u words per coefficient", eta, (eta+31)/32, var, want, mean,
                 cnt, static_cast<unsigned long>(Q), (eta+31)/32);
        check(in_range && words && std::fabs(var-want)<0.01*want && std::fabs(mean)<0.01*std::sqrt(want), msg);
    }

    // 3. the sampler's range; TERNARY has its own generator
    {
        Poly p(16, Q);
        std::mt19937_64 g(1);
        const bool lo = throws_with([&]{ generate_acc_noise_with(p, NoiseDist{NoiseDist::CBD, 0}, g); }, "eta must be in [1,1024]");
        const bool hi = throws_with([&]{ generate_acc_noise_with(p, NoiseDist{NoiseDist::CBD, 1025}, g); }, "eta must be in [1,1024]");
        const bool ter = throws_with([&]{ generate_acc_noise_with(p, NoiseDist{NoiseDist::TERNARY, 0}, g); }, "own generator");
        check(lo && hi && ter, "CBD eta = 0 and eta = 1025 throw (eta must be in [1,1024]); generate_acc_noise_with refuses TERNARY");
    }

    // 3b. the four R4-4 presets of include/Param.h: Q prime, = 1 mod 2048, the gadget exact with balanced digits
    {
        struct Preset { const char* name; uint64_t mod; std::vector<uint32_t> widths; uint32_t eta; };
        const Preset presets[] = { {"VAR16", 52746241, {7,7,6,6}, 32}, {"VAR32", 106524673, {7,7,7,6}, 64},
                                   {"VAR64", 203274241, {7,7,7,7}, 128}, {"VAR128", 403150849, {8,7,7,7}, 256} };
        std::mt19937_64 gen(0x50344232);
        bool ok = true;
        std::string names;
        for( const auto& pr : presets ) {
            uint64_t wsum = 0;
            for( auto w : pr.widths ) wsum += w;
            ok &= (pr.mod % 2048==1) && intel::hexl::IsPrime(pr.mod) && static_cast<uint64_t>(std::bit_width(pr.mod-1))==wsum;
            helper::Gadget g = helper::init_gadget_widths(pr.widths, pr.mod);
            const size_t m = 4096;
            std::vector<uint64_t> src(m), raw(g.L*m), tmp(m);
            for( size_t k=0; k<m; k++ ) src[k] = gen() % pr.mod;
            src[0] = 0; src[1] = pr.mod-1; src[2] = pr.mod/2; src[3] = (pr.mod-g.offmod) % pr.mod;
            helper::gadget_decompose_raw(raw.data(), src.data(), m, pr.mod, g, 0, tmp.data());
            for( size_t k=0; k<m; k++ ) {
                uint64_t acc = 0;
                for( size_t j=0; j<g.L; j++ ) {
                    const uint64_t x = raw[j*m+k];
                    const int64_t dd = (x>pr.mod/2) ? static_cast<int64_t>(x)-static_cast<int64_t>(pr.mod) : static_cast<int64_t>(x);
                    const int64_t half = int64_t(1) << (g.width[j]-1);
                    ok &= (dd>=-half && dd<half);
                    acc = (acc + mul_mod_u64(g.mat[j] % pr.mod, x, pr.mod)) % pr.mod;
                }
                ok &= (acc==src[k]);
            }
            names += std::string(names.empty() ? "" : ", ") + pr.name + " Q=" + std::to_string(pr.mod) + " " + helper::gadget_str(g)
                   + " CBD(" + std::to_string(pr.eta) + ")";
        }
        snprintf(msg, sizeof(msg), "R4-4 presets %s: Q prime, = 1 mod 2048, widths summing to bit_width(Q-1), gadgets exact with "
                 "balanced digits (4096 values incl. 0, Q-1, Q/2)", names.c_str());
        check(ok, msg);
    }
}

// [p4b] rule: checks 4-6 of the S5a spec (4.2); the accepted gen_sk_key() calls draw from the shared samplers
inline void test_p4b_rule()
{
    printf("  [p4b] rule: the noise must not be wider than f_Q = 1 + 2p f' (variance 2p^2; design_presets 3.1)\n");
    // 4. refused above 2p^2 (before any draw), accepted up to it (equality included)
    {
        auto keygen = [](uint64_t p, uint32_t eta) {
            AmortizedScheme t;
            t.set_message_modulus(p);
            t.set_acc_noise(NoiseDist{NoiseDist::CBD, eta});
            t.gen_sk_key();
        };
        const bool r1 = throws_with([&]{ keygen(2, 64); }, "exceeds Var(f_Q) = 2p^2 = 8");
        const bool r2 = throws_with([&]{ keygen(4, 128); }, "exceeds Var(f_Q) = 2p^2 = 32");
        bool accepted = true;
        for( const auto& [p, eta] : { std::pair<uint64_t, uint32_t>{2, 16}, {4, 64}, {8, 256} } ) {
            try { keygen(p, eta); } catch( const std::exception& ) { accepted = false; }
        }
        check(r1 && r2 && accepted, "gen_sk_key() refuses (p=2, CBD<64>: variance 32 > 8) and (p=4, CBD<128>: 64 > 32) with the "
                                    "rule's message, and accepts (p=2, CBD<16>), (p=4, CBD<64>), (p=8, CBD<256>) (variance = 2p^2)");
    }
    // 5. set_acc_noise() after gen_sk_key(), and outside the sampler's range
    {
        AmortizedScheme t;
        fit_test_noise(t);
        t.gen_sk_key();
        const bool late = throws_with([&]{ t.set_acc_noise(NoiseDist{NoiseDist::CBD, 16}); }, "must come before gen_sk_key()");
        AmortizedScheme u;
        const bool eta = throws_with([&]{ u.set_acc_noise(NoiseDist{NoiseDist::CBD, 1025}); }, "eta in [1,1024]");
        const bool b0  = throws_with([&]{ u.set_acc_noise(NoiseDist{NoiseDist::UNIFORM, 0}); }, "B >= 1");
        check(late && eta && b0, "set_acc_noise() after gen_sk_key() throws; CBD eta = 1025 and UNIFORM B = 0 throw");
    }
    // 6. the native scheme keeps the bound 8 (its key f_acc = 1 + 4f')
    if( acc_noise.variance()>8.0 ) {
        char msg[200];
        snprintf(msg, sizeof(msg), "NativeScheme refuses this build's noise (variance %g > 8): \"(0, 8]\"", acc_noise.variance());
        check(throws_with([&]{ NativeScheme ns; }, "(0, 8]"), msg);
    } else {
        printf("    [skip] check 6 (NativeScheme refuses a noise wider than 8): this build's variance is %g <= 8\n", acc_noise.variance());
    }
}

// [p4b] build: checks 7-8 of the S5a spec (4.2), in builds whose noise is wider than 8 (VAR16+)
inline void test_p4b_build(AmortizedScheme& scheme)
{
    const double v = acc_noise.variance();
    if( !(v>8.0) ) {
        printf("  [p4b] build: [skip] this build's accumulator noise has variance %g <= 8 (checks 7-8 run in VAR16+ builds)\n", v);
        return;
    }
    printf("  [p4b] build: accumulator noise of variance %g at Q=%lu (2^%.3f)\n", v, static_cast<unsigned long>(Q),
           std::log2(static_cast<double>(Q)));
    char msg[320];
    // 7. the binary test scheme was fitted to CBD(16)
    const NoiseDist& d = scheme.acc_noise_dist();
    snprintf(msg, sizeof(msg), "run_all's binary scheme was keyed with CBD<16> (variance %g = 2p^2 at p=2) at the build's Q=%lu: the "
             "binary groups ran every kernel at this Q", scheme.acc_noise_variance(), static_cast<unsigned long>(Q));
    check(d.kind==NoiseDist::CBD && d.param==16 && scheme.acc_noise_variance()==8.0, msg);
    // 8. the smallest p whose key takes the build's noise keeps it
    uint64_t p_min = 2;
    while( 2.0*static_cast<double>(p_min)*static_cast<double>(p_min) < v ) p_min *= 2;
    AmortizedScheme t;
    t.set_message_modulus(p_min);
    fit_test_noise(t);
    snprintf(msg, sizeof(msg), "p_min = %lu (2p^2 = %lu >= %g): fit_test_noise() keeps the build's noise (variance %g); the end-to-end "
             "test at the build's noise is %s", static_cast<unsigned long>(p_min), static_cast<unsigned long>(2*p_min*p_min), v,
             t.acc_noise_variance(), p_min<=4 ? "[lut] p=4" : (p_min<=8 ? "[lut34] p=8" : "[lut34] p=16"));
    check(t.acc_noise_variance()==v, msg);
}

// [p4c] delta: checks 1-3 of the S5a spec (4.2); no keys
inline void test_p4c_delta()
{
    printf("  [p4c] delta: -log2 p_acc of the sparse key's rejection rule (design_presets 4.4)\n");
    char msg[320];
    // 1. the exact values of the S5a spec, appendix A.3 (exact counts, double logs)
    struct Pt { size_t n, h, lpos; double delta; };
    const Pt pts[] = { {2048, 46, 7, 4.829192716524915}, {2048, 35, 7, 9.443675790759414}, {2048, 35, 8, 0.5063248177499912},
                       {4096, 32, 9, 0.724475313635758}, {4096, 26, 9, 1.453421932039305}, {4096, 26, 10, 0.020929329330803676},
                       {8192, 26, 10, 1.4571775051286977}, {8192, 23, 10, 2.071300616387333}, {8192, 23, 11, 0.044738883648997446},
                       {1024, 78, 6, 0.7004730790196811} };
    double worst = 0;
    for( const auto& pt : pts ) {
        const double d = sparse_key_delta_bits(pt.n, pt.h, size_t(1) << pt.lpos);
        worst = std::max(worst, std::fabs(d - pt.delta)/std::max(1.0, pt.delta));
    }
    snprintf(msg, sizeof(msg), "sparse_key_delta_bits at the 10 points of the exact table (n 1024..8192, h 23..78): largest error "
             "%.2e x max(1, delta) (tolerance 1e-9)", worst);
    check(worst<=1e-9, msg);

    // 2. brute force: every position set, highest first as sparse_key_positions() returns them
    {
        bool ok = true;
        double worst_bf = 0;
        size_t cases = 0;
        for( size_t nn : { size_t(9), size_t(12), size_t(16) } ) {
            for( size_t h=1; h<=5; h++ ) {
                for( size_t R : { size_t(2), size_t(3), size_t(4), size_t(8), size_t(20) } ) {
                    uint64_t count = 0, total = 0;
                    // the h-subsets of [0, nn) as bit masks
                    for( uint32_t mask=0; mask<(1u<<nn); mask++ ) {
                        if( static_cast<size_t>(std::popcount(mask))!=h ) continue;
                        std::vector<size_t> pos;
                        for( size_t i=nn; i-->0; ) if( mask & (1u<<i) ) pos.push_back(i);   // descending
                        ++total;
                        count += sparse_key_accepted(sparse_key_gaps(pos), R) ? 1 : 0;
                    }
                    const double d = sparse_key_delta_bits(nn, h, R);
                    if( count==0 ) {
                        ok &= std::isinf(d);
                    } else {
                        const double want = std::log2(static_cast<double>(total)) - std::log2(static_cast<double>(count));
                        const double err = std::fabs(d - want)/std::max(1.0, want);
                        worst_bf = std::max(worst_bf, err);
                        ok &= err<=1e-12;
                    }
                    ++cases;
                }
            }
        }
        snprintf(msg, sizeof(msg), "brute force over every position set (n in {9, 12, 16}, h = 1..5, R in {2, 3, 4, 8, 20}: %zu cases): "
                 "largest error %.2e x max(1, delta) (tolerance 1e-12)", cases, worst_bf);
        check(ok, msg);
    }

    // 3. this build's (n, h, l_pos), as the report's rejection-sampling line
    const double d = sparse_key_delta_bits(n, hamming, size_t(1) << l_pos);
    printf("    this build: n=%lu, h=%lu, R_pos=2^%zu: p_acc=%.6g, delta = %.4f bits\n", static_cast<unsigned long>(n),
           static_cast<unsigned long>(hamming), l_pos, std::exp2(-d), d);
}

// [p4c] floor: checks 4-6 of the S5a spec (4.2); on noise:: functions with the models of run_all's scheme
inline void test_p4c_floor(AmortizedScheme& scheme)
{
    printf("  [p4c] floor: sigma_e >= sigma_min = max(1, q/2^b) and kappa in the automatic sigma_e (design_presets 4.2)\n");
    char msg[400];
#if defined(BLIND_ROTATION_P2)
    auto E_of = [](const noise::Budget& b) { return b.E_p2; };
#else
    auto E_of = [](const noise::Budget& b) { return b.E_corrected; };
#endif
    // 4. the floor
    {
        bool ok = noise::two_key_sigma_floor(q, 0)==1.0;
        for( unsigned b : { 8u, 15u, 22u } ) {
            ok &= noise::two_key_sigma_floor(q, b)==std::max(1.0, static_cast<double>(q)/std::ldexp(1.0, static_cast<int>(b)));
        }
        snprintf(msg, sizeof(msg), "two_key_sigma_floor(q=%lu, b) = max(1, q/2^b) for b in {8, 15, 22} (%.4f, %.4f, %.4f), 1 for b = 0",
                 static_cast<unsigned long>(q), noise::two_key_sigma_floor(q, 8), noise::two_key_sigma_floor(q, 15),
                 noise::two_key_sigma_floor(q, 22));
        check(ok, msg);
    }
    // 5. choose_two_key_sigma on the p = 4 model, at a target 10 bits above its p_fail without the switch
    {
        noise::Budget b = scheme_model(scheme, 4);
        const double E = E_of(b);
        b.V_2k = 0;
        const double T = noise::log2_pfail_lut(b, E, q, 1.0) + 10.0;
        const auto a = noise::choose_two_key_sigma(b, E, n, q, T, true, 1.0, 0.0, 0);
        unsigned bits = 0;   // the largest b in 8..22 whose floor is above sigma_auto
        for( unsigned bb=8; bb<=22; bb++ ) if( static_cast<double>(q)/std::ldexp(1.0, static_cast<int>(bb)) > a.sigma_auto ) bits = bb;
        bool ok = a.ok && a.sigma_auto>1.0 && a.sigma==a.sigma_auto && bits!=0;
        noise::TwoKeyChoice lo{}, top{}, below{}, at{};
        if( bits ) {
            lo    = noise::choose_two_key_sigma(b, E, n, q, T, true, 1.0, 0.0, bits);
            top   = noise::choose_two_key_sigma(b, E, n, q, T, true, 1.0, 0.0, 22);
            below = noise::choose_two_key_sigma(b, E, n, q, T, true, 1.0, lo.sigma_min - 0.5, bits);
            at    = noise::choose_two_key_sigma(b, E, n, q, T, true, 1.0, lo.sigma_min, bits);
            ok &= !lo.ok && lo.sigma_auto==a.sigma_auto && lo.sigma_min==noise::two_key_sigma_floor(q, bits)
                  && top.ok && top.sigma==a.sigma_auto && !below.ok && at.ok && at.sigma==lo.sigma_min;
        }
        snprintf(msg, sizeof(msg), "p=4 model, target 2^%.1f: sigma_auto = %.3f > 1 (ok); b=%u: floor %.3f > sigma_auto, refused "
                 "(sigma_auto and sigma_min reported); b=22: floor %.3f, ok with sigma = sigma_auto; TWO_KEY_SIGMA = floor - 0.5 "
                 "refused, = floor accepted", T, a.sigma_auto, bits, lo.sigma_min, top.sigma_min);
        check(ok, msg);
    }
    // 6. kappa = 2: kappa E_out + E_round + V_2k is constant at the target, so sigma(1)^2 - sigma(2)^2 = E_out / (n W);
    //    the NAND formula has no kappa
    {
        noise::Budget b = scheme_model(scheme, 4);
        const double E = E_of(b);
        b.V_2k = 0;
        const double T = noise::log2_pfail_lut(b, E, q, 2.0) + 10.0;
        const double s1 = noise::two_key_sigma_for(b, E, n, q, T, true, 1.0);
        const double s2 = noise::two_key_sigma_for(b, E, n, q, T, true, 2.0);
        const double W = helper::naf_weight_mean(q);
        const double want = E/(static_cast<double>(n)*W);
        const double rel = std::fabs((s1*s1 - s2*s2) - want)/want;
        noise::Budget bn = scheme_model(scheme, 2);
        const double En = E_of(bn);
        bn.V_2k = 0;
        const double Tn = noise::log2_pfail_nand(bn, En, q) + 10.0;
        const double n1 = noise::two_key_sigma_for(bn, En, n, q, Tn, false, 1.0);
        const double n2 = noise::two_key_sigma_for(bn, En, n, q, Tn, false, 2.0);
        snprintf(msg, sizeof(msg), "kappa = 2 at the target 2^%.1f: sigma_e %.4f -> %.4f, sigma(1)^2 - sigma(2)^2 = %.6g, E_out/(n W) "
                 "= %.6g (relative difference %.1e, tolerance 1e-6); NAND: kappa changes nothing (%.4f == %.4f)",
                 T, s1, s2, s1*s1 - s2*s2, want, rel, n1, n2);
        check(s2>0 && s2<s1 && rel<1e-6 && n1==n2 && n1>0, msg);
    }
}

// wrong outputs of one bootstrap against the output-decryption event, at the model (strict or Poisson) and from the
// measured errors (the Poisson lambda); t = q/(4p), the half box. [lut34]'s rule (its lambda until R4-4 part two),
// shared with [lutsched]
inline bool lut_wrong_rule(size_t wrong, double rms, double mean, double E_model, double t, std::string& text)
{
    const double log2n = std::log2(static_cast<double>(n));
    const double lp_model = log2n + std::log2(noise::lut_dec_prob(0.0, std::sqrt(E_model), t));
    const double s_meas = std::sqrt(std::max(0.0, rms*rms - mean*mean));
    const double lambda = static_cast<double>(n)*noise::lut_dec_prob(mean, s_meas, t);
    char buf[240];
    if( lp_model < -10.0 ) {
        snprintf(buf, sizeof(buf), "%zu wrong (model n p_dec = 2^%.1f < 2^-10: none allowed)", wrong, lp_model);
        text = buf;
        return wrong==0;
    }
    const auto [lo, hi]     = noise::poisson_interval(lambda, 0.0005);
    const auto [lo95, hi95] = noise::poisson_interval95(lambda);
    snprintf(buf, sizeof(buf), "%zu wrong (model n p_dec = 2^%.1f; measured lambda = n p_dec(mean, s) = %.3g, Poisson 99.9%% interval "
             "[%llu, %llu], 95%% [%llu, %llu])", wrong, lp_model, lambda, static_cast<unsigned long long>(lo),
             static_cast<unsigned long long>(hi), static_cast<unsigned long long>(lo95), static_cast<unsigned long long>(hi95));
    text = buf;
    return wrong>=lo && wrong<=hi;
}

// [lut34] p = 8 and 16 end to end (design_presets 2.7), with two keys and the external key switch at the 2^28 table
// prime with its default gadget (512, 2, 10), sigma_e = 1, as [ksraise]: at q the key switch's rounding term alone
// exceeds the 3/4-bit half box. The count of wrong outputs is the output decryption of a bootstrap of a fresh
// encryption (its misread probability is nil), so its expected value is n P(|X| > q/(4p)), X ~ N(mean, s^2) with the
// output errors' measured mean and spread; 0 wrong outputs are required where the model's n p_dec < 2^-10, else the
// count must lie in the exact Poisson 99.9% interval (a test needs a false-alarm rate far below 5%).
inline void test_lut_end_to_end_raised(uint64_t p)
{
    const int bits = 28;
    printf("  [lut34] end to end, p=%lu: two keys, key switch at Q'=%lu (2^%d table prime, gadget (%lu, 2, %lu)), sigma_e=1; "
           "P0 == original path, chained bootstrap, P2\n", static_cast<unsigned long>(p), static_cast<unsigned long>(ks_mod_for_bits(bits)),
           bits, static_cast<unsigned long>(ks_default_base(bits)), static_cast<unsigned long>(ks_default_drop(bits)));
    AmortizedScheme s;
    keygen_raised(s, p, ks_mod_for_bits(bits), ks_default_base(bits), ks_default_drop(bits), 1.0);
    noise::Budget model = scheme_model(s, p);
    const double t = static_cast<double>(q)/(4.0*static_cast<double>(p));
    const double log2n = std::log2(static_cast<double>(n));
    char msg[480];

    // wrong outputs of one bootstrap against the output-decryption event (lut_wrong_rule)
    auto wrong_rule = [&](size_t wrong, double rms, double mean, double E_model, std::string& text) {
        return lut_wrong_rule(wrong, rms, mean, E_model, t, text);
    };

    Poly m = generate_random_message(n, q, p);
    auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
    const auto L1 = s.make_lut(random_lut_table(p, false));
    const auto L2 = s.make_lut(random_lut_table(p, false));
    Poly e1(n, q), e2(n, q);
    for( size_t i=0; i<n; i++ ) { e1[i] = L1.table[m[i]]; e2[i] = L2.table[e1[i]]; }

    // 1. P0 path
    Poly out = s.bootstrapping_ntt(ct, L1);
    double mean1 = 0;
    const auto [rms1, wrong1] = lut_output_check(s, out, e1, p, &mean1);
    {
        std::string w;
        const bool w_ok = wrong_rule(wrong1, rms1, mean1, model.E_corrected, w);
        const double r = rms1/std::sqrt(model.E_corrected);
        snprintf(msg, sizeof(msg), "P0 path: output rms / corrected model = %.3f (band 0.85-1.15; mean %+.3f sigma, model sigma %.0f, "
                 "half box %.0f); %s", r, mean1/std::sqrt(model.E_corrected), std::sqrt(model.E_corrected), t, w.c_str());
        check(r>=0.85 && r<=1.15 && w_ok, msg);
    }

    // 2. original path
    Poly out_legacy = s.bootstrapping_legacy(ct, L1);
    check(hash_words(static_cast<const Poly&>(out_legacy).data(), n)==hash_words(static_cast<const Poly&>(out).data(), n),
          "original path with the same test vector and offset: identical ciphertext");

    // 3. chained second bootstrap (reads a bootstrapped input: strict only, where the next-bootstrap model allows it)
    {
        noise::Budget b = model;
        b.V_2k = noise::two_key_variance(n, 1.0, q);
        const double lp_next = log2n + noise::log2_pfail_lut(b, model.E_corrected, q, 1.0);
        if( lp_next < -10.0 && wrong1==0 ) {
            Poly out2 = s.bootstrapping_ntt(out, L2);
            const auto [rms2, wrong2] = lut_output_check(s, out2, e2, p);
            snprintf(msg, sizeof(msg), "chained second bootstrap of the output: %zu/%lu outputs wrong (rms %.0f; model next-bootstrap "
                     "n p_fail = 2^%.1f)", wrong2, static_cast<unsigned long>(n), rms2, lp_next);
            check(wrong2==0, msg);
        } else {
            printf("    [skip] check 3 (chained second bootstrap, 0 wrong): the model's next-bootstrap n p_fail is 2^%.1f%s\n", lp_next,
                   lp_next < -10.0 ? " but the first bootstrap had wrong outputs" : " >= 2^-10");
        }
    }

    // 4. P2 path
    s.gen_bs_key_p2((Q+2)/4);
    Poly out_p2 = s.bootstrapping_p2(ct, L1);
    double mean3 = 0;
    const auto [rms3, wrong3] = lut_output_check(s, out_p2, e1, p, &mean3);
    {
        std::string w;
        const bool w_ok = wrong_rule(wrong3, rms3, mean3, model.E_p2, w);
        const double r = rms3/std::sqrt(model.E_p2);
        snprintf(msg, sizeof(msg), "P2 path: output rms / P2 model = %.3f (band 0.85-1.15; mean %+.3f sigma, model sigma %.0f); %s",
                 r, mean3/std::sqrt(model.E_p2), std::sqrt(model.E_p2), w.c_str());
        check(r>=0.85 && r<=1.15 && w_ok, msg);
    }
}

// [lut34] check 5: the two probabilities of FAILURE_PROBABILITY's LUT chain (output decryption, misread input; main.cpp
// print_lut_tails) at the reference points of the S5a spec, appendix A.5 (Simpson rule, 1.2 million points); no keys
inline void test_lut_tail_helpers()
{
    printf("  [lut34] the LUT chain's output-decryption and misread probabilities (FAILURE_PROBABILITY)\n");
    struct Ref { double mu, s, sz, t, mis, dec; };
    const Ref refs[] = { {0, 4100, 900, 14784, 1.853639682399e-04, 3.111284444950e-04},
                         {800, 4000, 900, 14784, 1.739981836689e-04, 2.850415441210e-04},
                         {0, 7100, 1500, 29568, 2.209782671123e-05, 3.120259965008e-05},
                         {-300, 2500, 2000, 7392, 1.947864087515e-02, 3.324585504357e-03} };
    double worst = 0;
    for( const auto& r : refs ) {
        worst = std::max(worst, std::fabs(noise::lut_misread_prob(r.mu, r.s, r.sz, r.t)/r.mis - 1.0));
        worst = std::max(worst, std::fabs(noise::lut_dec_prob(r.mu, r.s, r.t)/r.dec - 1.0));
    }
    const double tiny = noise::lut_misread_prob(0, 4100, 1e-9*14784, 14784);
    char msg[240];
    snprintf(msg, sizeof(msg), "lut_dec_prob and lut_misread_prob at the 4 reference points: largest relative error %.2e (tolerance "
             "1e-6); lut_misread_prob with sz = 1e-9 t: %.2e (< 1e-12)", worst, tiny);
    check(worst<1e-6 && tiny<1e-12, msg);
}

//---------------------------
//   R4-5: [threads] the planner, the pieces and seams of the P2 layers, the row ranges of the
//   row-parallel stages and the owner partial sums of the external key switch
//---------------------------
//
// Every check compares the refactored functions with the 7010691 bodies (src/P2_ref.cpp), bit for
// bit (memcmp), on random canonical arrays and random keys from local generators: equality needs no
// encryption. Only T5 draws from the samplers' streams (the keys of one scheme with a raised key
// switch); the group runs after the others (only [seed] follows, which checks that two key sets
// differ), so the earlier groups draw what they always drew. The owners are simulated
// (BootContext::plan_owners, plan_reverse): one thread runs the P owners one after the other,
// forward or reversed, which exercises every piece, seam and fix-up of the P-owner plan in any build.
// OpenMP builds (THREADS >= 2, not ENABLE_PROFILE) add real teams: T = 2, 3, 4 threads under both
// schedules, with the default owners (4T dynamic, T static) and with forced owners, and the tests
// T6 (end to end), T8 (a layer inside an active outer region) and T9 (an exception inside a region).
// T6 draws keys and inputs from the samplers too (after every earlier group, as T5).

// one way of running a stage: T threads (1: none), the schedule, forced owners P (0: the context's
// own) and reversed owner order
struct ThreadCase {
    int T = 1;
    par::Sched sched = par::Sched::Dynamic;
    int P = 0;
    bool rev = false;
};

inline void apply_case(BootContext& ctx, const ThreadCase& c)
{
    ctx.set_threads(c.T);
    ctx.sched = c.sched;
    ctx.plan_owners = c.P;
    ctx.plan_reverse = c.rev;
}

inline std::string case_name(const ThreadCase& c)
{
    std::string s = "T=" + std::to_string(c.T);
    if( c.T>1 ) s += std::string(" ") + par::sched_name(c.sched);
    if( c.P ) s += " P=" + std::to_string(c.P);
    if( c.rev ) s += " reversed";
    return s;
}

// simulated owners P in Ps (forward and reversed, one thread); in OpenMP builds also real teams
// T = 2, 3, 4 under both schedules with the default owners and with P = `forced` owners, and T = 4
// dynamic with P = `many` owners reversed
inline std::vector<ThreadCase> thread_cases(const std::vector<int>& Ps, int forced, int many)
{
    std::vector<ThreadCase> cs;
    for( int P : Ps ) for( int rev=0; rev<2; rev++ ) cs.push_back({ 1, par::Sched::Dynamic, P, rev==1 });
    if( par::threads_enabled() ) {
        for( int T : { 2, 3, 4 } ) {
            for( par::Sched s : { par::Sched::Dynamic, par::Sched::Static } ) {
                cs.push_back({ T, s, 0, false });
                cs.push_back({ T, s, forced, false });
            }
        }
        cs.push_back({ 4, par::Sched::Dynamic, many, true });
    }
    return cs;
}

// text for the check lines: which real teams ran (OpenMP builds), and the largest actual team seen
inline std::string real_teams_note(int largest)
{
    if( !par::threads_enabled() ) {
        return par::openmp_build() ? "; real teams: none (ENABLE_PROFILE build: one thread)" : "; real teams: none (serial build)";
    }
    return "; real teams T = 2, 3, 4 x dynamic/static (default owners and forced owners), T = 4 with many owners reversed: largest actual team "
           + std::to_string(largest);
}

// rows mod Q in the form of the keys: NTT values only (no coefficients)
inline std::vector<Poly> random_ntt_rows(size_t rows, std::mt19937_64& gen)
{
    std::vector<Poly> k = create_poly_vector(rows, N, Q);
    for( auto& p : k ) {
        uint64_t* d = p.get_ntt_data();
        for( size_t i=0; i<N; i++ ) d[i] = gen() % Q;
        p.mark_ntt_only();
        p.release_coeff();
    }
    return k;
}

// random keys of one 2-bit layer: K_0 stored or derived (onehot[0] empty), merged keys where they wrap;
// R4-2b: with the explicit K_0 flag and the u32 panels of the blocks (as make_p2_layer gives a blocked plan's keys)
inline AmortizedScheme::P2Layer random_p2_layer(size_t layer, size_t L, bool k0_derived, std::mt19937_64& gen)
{
    AmortizedScheme::P2Layer key;
    for( size_t v=(k0_derived ? 1 : 0); v<4; v++ ) key.onehot[v] = random_ntt_rows(L, gen);
    for( size_t v=(layer==0 ? 2 : 1); v<4; v++ ) key.merged[v] = random_ntt_rows(L, gen);
    key.k0_derived = k0_derived;
    AmortizedScheme::pack_p2_layer(key, layer, Q);
    return key;
}

// R4-2: the P2 layers term by term (design_presets 3.8: the reference of [p4b-bounds], and of [threads] T2
// where the 7010691 oracle does not take the build's Q). Exact arithmetic only: every sum of products in
// 128 bits, reduced once with %, so none of the lazy reductions, in-place reductions, derivations or seams
// of the code under test is involved. The digit rows come from HEXL's NTT at the ring's modulus and
// helper::gadget_decompose_raw, as in the oracles (decompose_ntt_ref), not from the kernel engines.
namespace lm {

using u128 = unsigned __int128;

// D[0] = the source (NTT values), D[j] = NTT(digit j of INTT(source)), j = 1..L-1
inline void digit_rows(const AccRing& R, const uint64_t* src, std::vector<uint64_t>& D, std::vector<uint64_t>& tmp)
{
    const size_t L = R.g->L;
    D.assign(L*N, 0);
    tmp.assign(2*N, 0);
    std::copy(src, src + N, D.begin());
    R.hexl->ComputeInverse(tmp.data(), src, 1, 1);
    helper::gadget_decompose_raw(D.data() + N, tmp.data(), N, R.Q, *R.g, 1, tmp.data() + N);
    for( size_t j=1; j<L; j++ ) R.hexl->ComputeForward(D.data() + j*N, D.data() + j*N, 1, 1);
}

// out = sum_j rows[j] key[j] mod Q, slot by slot
inline void product(uint64_t* out, const std::vector<uint64_t>& rows, const std::vector<Poly>& key, uint64_t Qm)
{
    const size_t L = key.size();
    for( size_t k=0; k<N; k++ ) {
        u128 s = 0;
        for( size_t j=0; j<L; j++ ) s += u128(rows[j*N + k])*key[j].get_ntt_data()[k];
        out[k] = static_cast<uint64_t>(s % Qm);
    }
}

// P_v of one source, v = 0..3 (K_0 derived: P_0 = c - P_1 - P_2 - P_3, as the layers define it)
inline void products(uint64_t* P, const std::vector<uint64_t>& D, const AmortizedScheme::P2Layer& key, uint64_t Qm)
{
    const bool derived = key.k0_derived;
    for( size_t v=(derived ? 1 : 0); v<4; v++ ) product(P + v*N, D, key.onehot[v], Qm);
    if( derived ) for( size_t k=0; k<N; k++ ) P[k] = (D[k] + 3*Qm - P[N+k] - P[2*N+k] - P[3*N+k]) % Qm;
}

inline void automorphism_rows(const AccRing& R, const std::vector<uint64_t>& D, std::vector<uint64_t>& Dr)
{
    Dr.assign(D.size(), 0);
    for( size_t j=0; j<D.size()/N; j++ ) R.tab->automorphism(Dr.data() + j*N, D.data() + j*N);
}

inline void add_row(uint64_t* o, const uint64_t* x, uint64_t Qm)
{
    for( size_t k=0; k<N; k++ ) { const uint64_t s = o[k] + x[k]; o[k] = s>=Qm ? s - Qm : s; }
}

// 2-bit layer m >= 1 (K = 4): output t of class r = sum_v P_v(source t - v); a source index below 0
// wraps to t - v + M, whose automorphism (digit rows permuted) meets the merged key K'_v
inline void layer2(const AccRing& R, const uint64_t* in, uint64_t* out, size_t layer, const AmortizedScheme::P2Layer& key)
{
    const uint64_t Qm = R.Q;
    const size_t w = size_t(1) << (2*layer-1), M = n/w;
    std::fill(out, out + n*N, 0);
    std::vector<uint64_t> D, tmp, Dr, P(4*N), W(N);
    for( size_t r=0; r<w; r++ ) {
        for( size_t i=0; i<M; i++ ) {
            digit_rows(R, in + (r + i*w)*N, D, tmp);
            products(P.data(), D, key, Qm);
            if( i+3>=M ) automorphism_rows(R, D, Dr);
            for( size_t v=0; v<4; v++ ) {
                const size_t t = i + v;
                if( t<M ) {
                    add_row(out + (r + t*w)*N, P.data() + v*N, Qm);
                } else {
                    product(W.data(), Dr, key.merged[v], Qm);
                    add_row(out + (r + (t-M)*w)*N, W.data(), Qm);
                }
            }
        }
    }
}

// the first layer (K = 4, offsets 0 and 1): output t = X^{a_t} P_0(t) + X^{-a_t} P_1(t) + X^{a_{t-1}} P_2(t-1)
// + X^{-a_{t-1}} P_3(t-1); output 0 takes source n-1's automorphism with the merged keys and the monomials
// swapped (aut(X^a c) = X^{-a} aut(c)): X^{-a_{n-1}} W_2 + X^{a_{n-1}} W_3
inline void layer0(const AccRing& R, const uint64_t* in, uint64_t* out, const Poly& scaled, const AmortizedScheme::P2Layer& key)
{
    const uint64_t Qm = R.Q;
    std::fill(out, out + n*N, 0);
    std::vector<uint64_t> D, tmp, Dr, P(4*N), W(2*N), mp(N), mn(N), term(N);
    auto mono = [&](const uint64_t* x0, const uint64_t* m0, const uint64_t* x1, const uint64_t* m1) {
        for( size_t k=0; k<N; k++ ) term[k] = static_cast<uint64_t>((u128(x0[k])*m0[k] + u128(x1[k])*m1[k]) % Qm);
        return term.data();
    };
    for( size_t s=0; s<n; s++ ) {
        digit_rows(R, in + s*N, D, tmp);
        products(P.data(), D, key, Qm);
        R.tab->monomial_pair(mp.data(), mn.data(), scaled[s]);
        add_row(out + s*N, mono(P.data(), mp.data(), P.data() + N, mn.data()), Qm);
        if( s+1<n ) {
            add_row(out + (s+1)*N, mono(P.data() + 2*N, mp.data(), P.data() + 3*N, mn.data()), Qm);
        } else {
            automorphism_rows(R, D, Dr);
            product(W.data(), Dr, key.merged[2], Qm);
            product(W.data() + N, Dr, key.merged[3], Qm);
            add_row(out, mono(W.data(), mn.data(), W.data() + N, mp.data()), Qm);
        }
    }
}

// the P0 sign step (R4-2, [p4b-bounds]): row k with a = scaled[k] != 0 becomes ACC NTT(X^a) + <g^-1(D), bsk>
// with D = ACC (NTT(X^-a) - NTT(X^a)) mod Q (folded keys: digit row 0 is D itself); a row with a = 0 is
// unchanged (the skip rule). Every sum in 128 bits, one % per output.
inline void sign_step(const AccRing& R, const uint64_t* in, uint64_t* out, const Poly& scaled, const std::vector<Poly>& bsk)
{
    const uint64_t Qm = R.Q;
    const size_t L = R.g->L;
    std::vector<uint64_t> Drow(N), D, tmp, mp(N), mn(N);
    for( size_t k=0; k<n; k++ ) {
        const uint64_t* acc = in + k*N;
        uint64_t* o = out + k*N;
        if( scaled[k]==0 ) { std::copy(acc, acc + N, o); continue; }
        R.tab->monomial_pair(mp.data(), mn.data(), scaled[k]);
        for( size_t i=0; i<N; i++ ) Drow[i] = static_cast<uint64_t>(u128(acc[i])*((mn[i] + Qm - mp[i]) % Qm) % Qm);
        digit_rows(R, Drow.data(), D, tmp);
        for( size_t i=0; i<N; i++ ) {
            u128 s = u128(acc[i])*mp[i];
            for( size_t j=0; j<L; j++ ) s += u128(D[j*N + i])*bsk[j].get_ntt_data()[i];
            o[i] = static_cast<uint64_t>(s % Qm);
        }
    }
}

// random rows mod Qm in the form of the keys (NTT values only); high: in the top sixteenth [Q - Q/16, Q),
// which about doubles the sums of products with random operands (closer to the bounds' worst case)
inline std::vector<Poly> random_rows(size_t rows, uint64_t Qm, std::mt19937_64& gen, bool high = false)
{
    std::vector<Poly> k = create_poly_vector(rows, N, Qm);
    for( auto& p : k ) {
        uint64_t* d = p.get_ntt_data();
        for( size_t i=0; i<N; i++ ) d[i] = high ? Qm - 1 - gen() % (Qm/16) : gen() % Qm;
        p.mark_ntt_only();
        p.release_coeff();
    }
    return k;
}

inline AmortizedScheme::P2Layer random_layer(size_t layer, size_t L, bool k0_derived, uint64_t Qm, std::mt19937_64& gen, bool high = false)
{
    AmortizedScheme::P2Layer key;
    for( size_t v=(k0_derived ? 1 : 0); v<4; v++ ) key.onehot[v] = random_rows(L, Qm, gen, high);
    for( size_t v=(layer==0 ? 2 : 1); v<4; v++ ) key.merged[v] = random_rows(L, Qm, gen, high);
    key.k0_derived = k0_derived;   // R4-2b: explicit (the rings at other moduli run the reference bodies: no panels)
    return key;
}

// R4-3 (Stack A): the operand rows of a source at the ring's gadget, as the layers take them (AmortizedScheme::mac_operands):
// an exact gadget the source and NTT(digit j), j = 1..L-1 (digit_rows); an approximate one NTT(digit j) of its L kept
// digits, j = 0..L-1 (no source row: its keys are not folded)
inline void operand_rows(const AccRing& R, const uint64_t* src, std::vector<uint64_t>& D, std::vector<uint64_t>& tmp)
{
    const helper::Gadget& g = *R.g;
    if( g.kind!=helper::Gadget::APPROX_ACC ) {
        digit_rows(R, src, D, tmp);
        return;
    }
    D.assign(g.L*N, 0);
    tmp.assign(2*N, 0);
    R.hexl->ComputeInverse(tmp.data(), src, 1, 1);
    helper::gadget_decompose_raw(D.data(), tmp.data(), N, R.Q, g, 0, tmp.data() + N);
    for( size_t j=0; j<g.L; j++ ) R.hexl->ComputeForward(D.data() + j*N, D.data() + j*N, 1, 1);
}

// P_v of one source, v < K (K_0 derived, which only a K = 4 layer with an exact gadget has: P_0 = c - P_1 - P_2 - P_3, D[0] = c)
inline void products_k(uint64_t* P, size_t K, const std::vector<uint64_t>& D, const AmortizedScheme::P2Layer& key, uint64_t Qm)
{
    const bool derived = key.k0_derived;
    for( size_t v=(derived ? 1 : 0); v<K; v++ ) product(P + v*N, D, key.onehot[v], Qm);
    if( derived ) for( size_t k=0; k<N; k++ ) P[k] = (D[k] + 3*Qm - P[N+k] - P[2*N+k] - P[3*N+k]) % Qm;
}

// R4-3: the shift w of a layer shape from its gap-bit offset b (first layer 1, else 2^b), computed here and not by
// p2::LayerShape::shift(): the tests' references take it from the shape's fields, so a wrong shift() in the code under test
// shows as a wrong selection instead of moving the reference with it
inline size_t shape_shift(const p2::LayerShape& s) { return s.first ? 1 : size_t(1) << s.bit_offset; }

// R4-3 (spec S4 4.1): any one-hot layer term by term, generalising layer0 / layer2 (the reference of [p2k] T3 and T11): the
// first layer (s.first: K = 4, outputs s and s+1 of source s with the monomials of `scaled`) or a middle layer of K = 4 or 8
// one-hot keys at w = 2^b (shape_shift; output t of a class sums P_v of its source t - v), at the ring's gadget, exact or
// approximate (operand_rows); a candidate that wraps meets the merged key on the automorphism of the source's operand rows
// (first layer: with the monomials swapped, aut(X^a c) = X^-a aut(c)). Every sum in 128 bits, one % per product row.
inline void layer_k(const AccRing& R, const uint64_t* in, uint64_t* out, const p2::LayerShape& s, const AmortizedScheme::P2Layer& key,
                    const Poly* scaled)
{
    const uint64_t Qm = R.Q;
    const size_t K = s.K;
    std::fill(out, out + n*N, 0);
    std::vector<uint64_t> D, tmp, Dr, P(K*N), W(2*N), mp(N), mn(N), term(N);
    if( s.first ) {
        auto mono = [&](const uint64_t* x0, const uint64_t* m0, const uint64_t* x1, const uint64_t* m1) {
            for( size_t k=0; k<N; k++ ) term[k] = static_cast<uint64_t>((u128(x0[k])*m0[k] + u128(x1[k])*m1[k]) % Qm);
            return term.data();
        };
        for( size_t src=0; src<n; src++ ) {
            operand_rows(R, in + src*N, D, tmp);
            products_k(P.data(), K, D, key, Qm);
            R.tab->monomial_pair(mp.data(), mn.data(), (*scaled)[src]);
            bool rev = false;
            for( size_t u=0; u<K/2; u++ ) {
                const size_t t = src + u;   // output offset u: one-hot keys 2u (X^a) and 2u+1 (X^-a)
                if( t<n ) {
                    add_row(out + t*N, mono(P.data() + 2*u*N, mp.data(), P.data() + (2*u+1)*N, mn.data()), Qm);
                } else {
                    if( !rev ) { automorphism_rows(R, D, Dr); rev = true; }
                    product(W.data(), Dr, key.merged[2*u], Qm);
                    product(W.data() + N, Dr, key.merged[2*u+1], Qm);
                    add_row(out + (t-n)*N, mono(W.data(), mn.data(), W.data() + N, mp.data()), Qm);
                }
            }
        }
        return;
    }
    const size_t w = shape_shift(s), M = n/w;
    for( size_t r=0; r<w; r++ ) {
        for( size_t i=0; i<M; i++ ) {
            operand_rows(R, in + (r + i*w)*N, D, tmp);
            products_k(P.data(), K, D, key, Qm);
            if( i+K-1>=M ) automorphism_rows(R, D, Dr);
            for( size_t v=0; v<K; v++ ) {
                const size_t t = i + v;
                if( t<M ) {
                    add_row(out + (r + t*w)*N, P.data() + v*N, Qm);
                } else {
                    product(W.data(), Dr, key.merged[v], Qm);
                    add_row(out + (r + (t-M)*w)*N, W.data(), Qm);
                }
            }
        }
    }
}

// R4-3: random keys of a one-hot layer of shape s: K = s.K one-hot keys (K_0 stored or derived) and the merged keys of the
// digits that can wrap (first layer v >= 2, middle v >= 1), `rows` rows each mod Qm (high: in [Qm - Qm/16, Qm)); no panels
inline AmortizedScheme::P2Layer random_layer_k(const p2::LayerShape& s, size_t rows, bool k0_derived, uint64_t Qm, std::mt19937_64& gen,
                                               bool high = false)
{
    AmortizedScheme::P2Layer key;
    for( size_t v=(k0_derived ? 1 : 0); v<s.K; v++ ) key.onehot[v] = random_rows(rows, Qm, gen, high);
    for( size_t v=(s.first ? 2 : 1); v<s.K; v++ ) key.merged[v] = random_rows(rows, Qm, gen, high);
    key.k0_derived = k0_derived;
    key.K = s.K;
    key.sched_layer = UINT32_MAX;
    return key;
}

}  // namespace lm

// R4-3 (spec S4 4.1): random keys of a one-hot layer of any shape at the build's Q (random_p2_layer above: today's layers),
// packed as panels where `ring` runs the layer blocked (its p2_blocked), as make_p2_layer packs (R4-3b: the panels of the
// layer's shape, K keys)
inline AmortizedScheme::P2Layer random_p2_layer(const p2::LayerShape& s, size_t rows, bool k0_derived, std::mt19937_64& gen,
                                                const AccRing* ring = nullptr)
{
    AmortizedScheme::P2Layer key = lm::random_layer_k(s, rows, k0_derived, Q, gen);
    if( ring && ring->p2_blocked(s, *ring->g, k0_derived) ) AmortizedScheme::pack_p2_layer(key, s, Q);
    return key;
}

// The scratch rows of a reused context hold what the previous stage left there (ctx0 runs layer
// after layer and bootstrap after bootstrap), while a fresh context's rows are zero-filled (resize).
// A kernel that adds the first contribution to a row (a seam row, a P2 row, a key-switch accumulator
// or partial sum) instead of assigning it is therefore invisible on a fresh context. T2, T4 and T5
// run every case twice on one context: fresh, which also sizes the context for the case (the stages
// only grow their rows), and again after make_rows_stale() has filled every scratch row with a
// pattern. The pattern is below 2^60, so a sum wrongly added to it stays within the reducers' input
// bound: the result is wrong, not undefined.
constexpr uint64_t kStaleWord = 0x0F0F0F0F0F0F0F0FULL;

inline void make_rows_stale(BootContext& ctx)
{
    auto fill = [](uint64_t* p, size_t len) { std::fill(p, p + len, kStaleWord); };
    for( auto& w : ctx.ws ) {
        for( auto* v : { &w.coeff, &w.t, &w.dig, &w.D, &w.m, &w.R, &w.KS, &w.p2, &w.ks, &w.blk } ) fill(v->data(), v->size());
        fill(w.fin.data(), w.fin.size());
    }
    fill(ctx.seams.data(), ctx.seams.size());
    for( auto& p : ctx.ks_part ) fill(p.data(), p.size());
    for( auto& r : ctx.res ) fill(r.data(), r.size());
    fill(ctx.acc.data(), ctx.acc.size());
    fill(ctx.buf.data(), ctx.buf.size());
}

// run(stale) runs a stage on fresh input and returns whether the output equals the reference. It is
// called on the fresh context (stale = false), then after make_rows_stale(ctx) (stale = true). The
// result is nullptr if both runs are right, else the run that went wrong first.
template <class Run>
inline const char* fresh_then_stale(BootContext& ctx, Run&& run)
{
    if( !run(false) ) return "fresh context";
    make_rows_stale(ctx);
    if( !run(true) ) return "stale rows";
    return nullptr;
}

// T1: the planner (pure: no keys)
inline void test_threads_planner()
{
    printf("  [threads] T1: layer planner invariants\n");
    size_t plans = 0, fails = 0;
    std::string first_fail;
    const int T4 = 4*par::max_threads();
    for( size_t nn : { size_t(1024), size_t(2048), size_t(4096), size_t(8192) } ) {
        for( size_t K : { size_t(4), size_t(8), size_t(16) } ) {
            for( size_t S : { size_t(4), size_t(8), size_t(16) } ) {
                for( size_t w=1; nn/w>=K; w*=2 ) {
                    const size_t M = nn/w;
                    const size_t A = par::layer_align(S, K, M);
                    std::vector<int> Ps;
                    for( int P=1; P<=64; P++ ) Ps.push_back(P);
                    Ps.push_back(T4);
                    Ps.push_back(static_cast<int>(nn/A));
                    // more owners than blocks, so some owners are empty: the dynamic schedule's 4T
                    // owners reach 4 kMaxThreads = 4096
                    Ps.push_back(static_cast<int>(2*nn/A));
                    Ps.push_back(4*par::kMaxThreads);
                    for( int P : Ps ) {
                        plans++;
                        const par::LayerPlan p = par::plan_layer(nn, w, P, A);
                        bool ok = p.first.size()==static_cast<size_t>(P)+1 && p.first[0]==0 && p.first[P]==p.pieces.size();
                        // the pieces partition [0, n) in class-major order; lengths are multiples of A and >= K-1
                        size_t x = 0, split = 0;
                        for( size_t a=0; ok && a<p.pieces.size(); a++ ) {
                            const par::Piece& pc = p.pieces[a];
                            const size_t len = pc.i1 - pc.i0;
                            ok &= p.x_of(pc)==x && pc.i1>pc.i0 && pc.i1<=M && len%A==0 && len>=K-1
                                  && pc.whole==(pc.i0==0 && pc.i1==M);
                            x += len;
                            split += pc.whole ? 0 : 1;
                        }
                        ok &= x==nn && split==p.seams && p.seams<=2*static_cast<size_t>(P-1);
                        if( P==1 ) ok &= p.seams==0 && p.pieces.size()==w;   // one owner: every piece a whole class
                        // owner ranges: contiguous, sizes differ by at most A
                        size_t lo = nn, hi = 0;
                        for( int o=0; ok && o<P; o++ ) {
                            ok &= p.first[o]<=p.first[o+1];
                            size_t sz = 0;
                            for( uint32_t c=p.first[o]; c<p.first[o+1]; c++ ) sz += p.pieces[c].i1 - p.pieces[c].i0;
                            lo = std::min(lo, sz);
                            hi = std::max(hi, sz);
                        }
                        ok &= hi-lo<=A;
                        // seam slots distinct; pred ends where the piece starts; one pred cycle per split class
                        std::vector<char> used(p.seams, 0);
                        for( size_t a=0; ok && a<p.pieces.size(); a++ ) {
                            const par::Piece& pc = p.pieces[a];
                            if( pc.whole ) { ok &= pc.pred==a; continue; }
                            ok &= pc.seam<p.seams && !used[pc.seam];
                            if( ok ) used[pc.seam] = 1;
                            const par::Piece& pr = p.pieces[pc.pred];
                            ok &= pr.r==pc.r && !pr.whole && pr.i1==(pc.i0==0 ? M : pc.i0);
                        }
                        for( size_t a=0; ok && a<p.pieces.size(); ) {
                            size_t b = a;
                            while( b<p.pieces.size() && p.pieces[b].r==p.pieces[a].r ) b++;
                            if( p.pieces[a].whole ) {
                                ok &= b-a==1;
                            } else {
                                size_t steps = 0, c = a;
                                do { c = p.pieces[c].pred; steps++; } while( c!=a && steps<=b-a );
                                ok &= c==a && steps==b-a;
                            }
                            a = b;
                        }
                        if( !ok && !fails++ ) {
                            // appended piece by piece: GCC 13's -Wstringop-overflow misreads "literal" + std::string (an insert at
                            // position 0) when LTO inlines it here in the sanitizer builds (a false positive)
                            for( const std::string& part : { std::string("n="), std::to_string(nn), std::string(" w="), std::to_string(w),
                                                             std::string(" K="), std::to_string(K), std::string(" A="), std::to_string(A),
                                                             std::string(" P="), std::to_string(P) } ) {
                                first_fail += part;
                            }
                        }
                    }
                }
            }
        }
    }
    char msg[512];
    snprintf(msg, sizeof(msg), "%zu plans (n = 1024..8192, every shift with M = n/w >= K, K = 4/8/16, S = 4/8/16 -> A = min(max(S,K),M), "
             "P = 1..64, 4T, n/A, and 2n/A and %d with empty owners): pieces partition [0,n) in class order, lengths multiples of A "
             "and >= K-1, P = 1 gives whole classes only, seams <= 2(P-1), owner ranges differ by <= A, pred one cycle per split "
             "class%s%s", plans, 4*par::kMaxThreads, fails ? "; first failure: " : "", first_fail.c_str());
    check(fails==0, msg);
    check(throws_with([]{ par::plan_layer(1024, 512, 4, 4); }, "plan_layer") && throws_with([]{ par::plan_layer(1024, 4, 0, 4); }, "plan_layer")
          && throws_with([]{ par::plan_layer(1000, 4, 4, 4); }, "plan_layer"),
          "plan_layer refuses an alignment above M = n/w, P = 0 and an n that is not a power of two");
}

// T2/T3: the P2 layers (first layer and every m >= 1 layer of the build, plus the layer with the
// fewest sources per class, M = 4 or 8) on random arrays and keys, K_0 stored and derived
inline void test_threads_layers(AmortizedScheme& scheme)
{
    printf("  [threads] T2/T3: P2 layers run as pieces (simulated owners; real teams in OpenMP builds) == the 7010691 layer bodies\n");
    std::mt19937_64 gen(43);
    const size_t L = scheme.gadget_Q.L;
    intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), work(n*N);
    for( auto& x : src ) x = gen() % Q;
    Poly scaled(n, q);
    for( size_t s=0; s<n; s++ ) scaled[s] = gen() % (2*N);

    std::vector<size_t> layers;
    for( size_t m=0; m<scheme.p2_layers2(); m++ ) layers.push_back(m);
    size_t small = 1;
    while( (n >> (2*(small+1)-1)) >= 4 ) small++;
    if( std::find(layers.begin(), layers.end(), small)==layers.end() ) layers.push_back(small);

    for( size_t layer : layers ) {
        const size_t w = (layer==0) ? 1 : (size_t(1) << (2*layer-1));
        const size_t M = n/w;
        const size_t A = par::layer_align(AmortizedScheme::kBlockS, 4, M);
        const std::vector<int> Ps = { 1, 3, 7, 64, static_cast<int>(n/A) };
        const auto cases = thread_cases(Ps, 7, static_cast<int>(n/A));
        for( int derived=0; derived<2; derived++ ) {
            const auto key = random_p2_layer(layer, L, derived==1, gen);
            // R4-2: the 7010691 bodies are exact where 7010691 ran: below Q = 2^26 for a derived K_0 (above,
            // p2_layer2_ref refuses it), and while four sources' L products fit 2^62 for a stored one. Elsewhere
            // (e.g. the Q = 108,986,369 build of critique F3) the term-by-term model of the layer is the reference.
            const AccRing ring = scheme.acc_ring();
            const bool oracle = layer==0 ? kern::bounds::layer0_ok(4, Q)
                              : (derived==1 ? Q<(uint64_t(1) << 26) : kern::bounds::src_per_reduce(L, Q)>=4);
            if( oracle ) {
                std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
                if( layer==0 ) scheme.p2_layer0_ref(ref.data(), scaled, key);
                else           scheme.p2_layer2_ref(ref.data(), layer, key);
            } else {
                if( layer==0 ) lm::layer0(ring, src.data(), ref.data(), scaled, key);
                else           lm::layer2(ring, src.data(), ref.data(), layer, key);
            }
            const std::string ref_name = oracle ? std::string("p2_layer") + (layer==0 ? "0" : "2") + "_ref"
                                                : std::string("the term-by-term model (") + (layer==0 ? "p2_layer0_ref would pass 2^62: 4(Q-1)^2 >= 2^62"
                                                  : derived==1 ? "p2_layer2_ref refuses a derived K_0 from Q = 2^26 on"
                                                               : "p2_layer2_ref would pass 2^62: src_per_reduce < 4") + ")";
            bool ok = true;
            size_t most = 0;
            int largest = 0;
            std::string bad;
            for( const auto& c : cases ) {
                BootContext ctx;
                apply_case(ctx, c);
                const char* wrong = fresh_then_stale(ctx, [&](bool) {
                    std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                    if( layer==0 ) scheme.p2_layer0(ctx, work.data(), scaled, key);
                    else           scheme.p2_layer2(ctx, work.data(), layer, key);
                    return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                });
                // helper::str_cat, not "literal" + std::string: GCC 13 under LTO misreads that insert at position 0 here in the
                // sanitizer builds (a false -Wstringop-overflow, recheck A8)
                if( wrong && bad.empty() ) bad = helper::str_cat({ " (first difference: ", case_name(c), ", ", wrong, ")" });
                ok &= !wrong;
                if( !ctx.plans.empty() ) most = std::max(most, ctx.plans.back().seams);
                largest = std::max(largest, ctx.last_team);
            }
            char msg[640];
            snprintf(msg, sizeof(msg), "%slayer %zu (w=%zu, M=%zu, A=%zu), K_0 %s: P = 1, 3, 7, 64, %zu owners, forward and reversed, "
                     "fresh and on stale rows (up to %zu split pieces)%s: memcmp-equal to %s%s", layer<scheme.p2_layers2() ? "" : "T3: ",
                     layer, w, M, A, derived ? "derived" : "stored", n/A, most, real_teams_note(largest).c_str(),
                     ref_name.c_str(), bad.c_str());
            check(ok, msg);
        }
    }
}

// T4: the row-parallel stages: the sign step (in place), the CMux layers of the P0 path and the odd
// 1-bit layer of P2 (out of place), by contiguous row ranges
inline void test_threads_rows(AmortizedScheme& scheme)
{
    printf("  [threads] T4: sign step, CMux layers and the odd 1-bit layer by row ranges (simulated; real teams in OpenMP builds) == the 7010691 bodies\n");
    std::mt19937_64 gen(47);
    const auto bsk = random_ntt_rows(scheme.gadget_Q.L, gen);
    const auto ksk = random_ntt_rows(scheme.gadget_aut.L, gen);
    intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), work(n*N);
    for( auto& x : src ) x = gen() % Q;
    Poly scaled(n, q);
    for( size_t s=0; s<n; s++ ) scaled[s] = (s%97==5) ? 0 : gen() % (2*N);   // some zero exponents: the skip rule
    const std::vector<int> Ps = { 1, 2, 3, 7, 64 };
    const auto cases = thread_cases(Ps, 7, 64);
    char msg[640];
    int largest = 0;

    std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
    scheme.sign_rotate_ntt_ref(ref.data(), scaled, bsk);
    bool ok = true;
    for( const auto& c : cases ) {
        BootContext ctx;
        apply_case(ctx, c);
        ok &= !fresh_then_stale(ctx, [&](bool) {
            std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
            scheme.sign_rotate_ntt(ctx, work.data(), scaled, bsk);
            return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
        });
        largest = std::max(largest, ctx.last_team);
    }
    snprintf(msg, sizeof(msg), "sign step: P = 1, 2, 3, 7, 64 row ranges, forward and reversed, fresh and on stale rows (zero exponents "
             "skipped)%s: memcmp-equal to sign_rotate_ntt_ref", real_teams_note(largest).c_str());
    check(ok, msg);

    auto cmux_ok = [&](size_t rot) {
        scheme.cmux_layer_ntt_ref(src.data(), ref.data(), rot, bsk, ksk);
        bool same = true;
        largest = 0;
        for( const auto& c : cases ) {
            BootContext ctx;
            apply_case(ctx, c);
            same &= !fresh_then_stale(ctx, [&](bool stale) {
                // the output rows: zero, then (stale) as a reused buf holds them
                std::fill(work.begin(), work.end(), stale ? kStaleWord : 0);
                scheme.cmux_layer_ntt(ctx, src.data(), work.data(), rot, bsk, ksk);
                return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
            });
            largest = std::max(largest, ctx.last_team);
        }
        return same;
    };
    ok = true;
    for( size_t i=0; i+1<l_pos; i++ ) ok &= cmux_ok(size_t(1) << i);
    snprintf(msg, sizeof(msg), "CMux layers rot = 1 .. 2^%zu (P0 path; rows j < rot through ksk_aut): P = 1, 2, 3, 7, 64 row ranges, "
             "forward and reversed, fresh and on stale rows%s: memcmp-equal to cmux_layer_ntt_ref", l_pos-2, real_teams_note(largest).c_str());
    check(ok, msg);
    ok = cmux_ok(size_t(1) << (l_pos-1));
    snprintf(msg, sizeof(msg), "CMux layer rot = 2^%zu, the last P0 layer and the odd 1-bit P2 layer: P = 1, 2, 3, 7, 64 row ranges, "
             "forward and reversed, fresh and on stale rows%s: memcmp-equal to cmux_layer_ntt_ref", l_pos-1, real_teams_note(largest).c_str());
    check(ok, msg);
}

// T5: finalize_ntt (rows) + keySwitching (owner partial sums over the index i < N), at q and at a
// raised Q'
inline void test_threads_finalize_ks(AmortizedScheme& scheme)
{
    printf("  [threads] T5: finalize_ntt and keySwitching with owner partial sums (simulated; real teams in OpenMP builds) == the 7010691 bodies and the term-by-term key switch\n");
    const std::vector<int> Ps = { 1, 2, 3, 4, 7 };   // 7 divides neither n nor N
    const auto cases = thread_cases(Ps, 7, 64);
    auto run = [&](AmortizedScheme& s, const char* where) {
        std::mt19937_64 gen(53);
        char msg[640];
        intel::hexl::AlignedVector64<uint64_t> acc(n*N);
        for( auto& x : acc ) x = gen() % Q;
        const uint64_t offset = (Q+4)/8;
        const Poly ref = s.finalize_ntt_ref(acc.data(), offset);
        bool ok = equal(ref, s.finalize_ntt(acc.data(), offset));
        int largest = 0;
        for( const auto& c : cases ) {
            BootContext ctx;
            apply_case(ctx, c);
            ok &= !fresh_then_stale(ctx, [&](bool) { return equal(ref, s.finalize_ntt(ctx, acc.data(), offset)); });
            largest = std::max(largest, ctx.last_team);
        }
        snprintf(msg, sizeof(msg), "finalize_ntt, key switch at %s = %lu: owners 1, 2, 3, 4, 7 (row ranges and index ranges), forward and "
                 "reversed, fresh and on stale rows, and ctx0 (%d thread%s)%s: equal to finalize_ntt_ref", where,
                 static_cast<unsigned long>(s.ks_modulus()), s.threads(), s.threads()==1 ? "" : "s", real_teams_note(largest).c_str());
        check(ok, msg);

        std::vector<Poly> ct;
        for( size_t k=0; k<n; k++ ) ct.push_back(random_poly(N, s.ks_modulus(), gen));
        const Poly ks_ref = s.keySwitching_ref(ct);
        ok = equal(ks_ref, reference_key_switch(s, ct)) && equal(ks_ref, s.keySwitching(ct));
        largest = 0;
        for( const auto& c : cases ) {
            BootContext ctx;
            apply_case(ctx, c);
            ok &= !fresh_then_stale(ctx, [&](bool) { return equal(ks_ref, s.keySwitching(ct, &ctx)); });
            largest = std::max(largest, ctx.last_team);
        }
        snprintf(msg, sizeof(msg), "keySwitching at %s = %lu: owners 1, 2, 3, 4, 7, forward and reversed, fresh and on stale rows, and "
                 "without a context%s: equal to keySwitching_ref and to the term-by-term version", where,
                 static_cast<unsigned long>(s.ks_modulus()), real_teams_note(largest).c_str());
        check(ok, msg);
    };
    run(scheme, "q");
    // two keys with the key switch at Q' = the 2^28 table prime and its default gadget (as [ksraise]);
    // only the keys the key switch needs
    AmortizedScheme s;
    s.set_two_key(true);
    s.set_ks_modulus(ks_mod_for_bits(28));
    fit_test_noise(s);   // R4-4
    s.gen_sk_key();
    s.gen_gadget_matrix(ks_default_base(28), ks_default_drop(28), acc_gadget_widths, aut_gadget_widths);
    s.gen_ks_key();
    run(s, "Q'");
}

// T6 (OpenMP builds): whole bootstraps through the public entry points with a context of 1 thread, of
// 4 threads (dynamic) and of 4 threads (static) give the same ciphertext (hash), and the 1-thread
// output decrypts correctly: NAND on the P0 and on the P2 path (the main test scheme), and a p = 4
// table with two keys and the key switch at the raised Q' (the 2^28 table prime, its default gadget,
// sigma_e = 8, as [ksraise]) on both paths.
inline void test_threads_end_to_end(AmortizedScheme& scheme)
{
    if( !par::threads_enabled() ) {
        printf("  [threads] T6: [skip] end to end with real teams: %s\n",
               par::openmp_build() ? "ENABLE_PROFILE build (one thread)" : "serial build (no OpenMP)");
        return;
    }
    printf("  [threads] T6: whole bootstraps at T = 1 and T = 4 (dynamic, static): identical ciphertexts\n");
    const ThreadCase cs[3] = { { 1, par::Sched::Dynamic, 0, false }, { 4, par::Sched::Dynamic, 0, false }, { 4, par::Sched::Static, 0, false } };
    char msg[400];
    // boot(ctx) -> ciphertext; correct(out) -> the 1-thread output decrypts as expected
    auto compare = [&](const char* what, auto&& boot, auto&& correct) {
        uint64_t h[3] = { 0, 0, 0 };
        int team = 0;
        bool dec = false;
        for( int c=0; c<3; c++ ) {
            BootContext ctx;
            apply_case(ctx, cs[c]);
            Poly out = boot(ctx);
            h[c] = hash_words(static_cast<const Poly&>(out).data(), out.size());
            if( c==0 ) dec = correct(out);
            else       team = std::max(team, ctx.last_team);
        }
        snprintf(msg, sizeof(msg), "%s: T = 1, T = 4 dynamic, T = 4 static (largest actual team %d): ciphertext hashes %016llx %s %016llx %s "
                 "%016llx; T = 1 output %s", what, team, static_cast<unsigned long long>(h[0]), h[1]==h[0] ? "==" : "!=",
                 static_cast<unsigned long long>(h[1]), h[2]==h[0] ? "==" : "!=", static_cast<unsigned long long>(h[2]),
                 dec ? "decrypts correctly" : "DOES NOT DECRYPT");
        check(h[0]==h[1] && h[0]==h[2] && dec, msg);
    };

    // NAND on the main test scheme (1-bit keys from keygen, P2 keys from [p2] or made here)
    {
        const uint64_t delta_q = (q+2)/4;
        Poly pt_a = generate_random_binary(n, q);
        Poly pt_b = generate_random_binary(n, q);
        auto ct_a = scheme.encrypt(pt_a, delta_q);
        auto ct_b = scheme.encrypt(pt_b, delta_q);
        auto ct   = scheme.nand(ct_a, ct_b);
        auto nand_ok = [&](Poly& out) {
            Poly f = scheme.get_sk();
            auto ph = poly_mul(out, f, n, q);
            bool ok = true;
            for( size_t i=0; i<n; i++ ) ok &= (((4*static_cast<const Poly&>(ph)[i] + q/2) / q) % 2)==static_cast<uint64_t>((pt_a[i]+pt_b[i])<2 ? 1 : 0);
            return ok;
        };
        compare("P0 path, NAND", [&](BootContext& ctx) { return scheme.bootstrapping_ntt(ctx, ct); }, nand_ok);
        if( !scheme.has_p2_keys() ) scheme.gen_bs_key_p2((Q+2)/4);
        compare("P2 path, NAND", [&](BootContext& ctx) { return scheme.bootstrapping_p2(ctx, ct); }, nand_ok);
    }

    // p = 4 table, two keys, key switch at Q'
    {
        const uint64_t p = 4;
        AmortizedScheme s;
        keygen_raised(s, p, ks_mod_for_bits(28), ks_default_base(28), ks_default_drop(28), 8.0);
        s.gen_bs_key_p2((Q+2)/4);
        const auto lut = s.make_lut({1, 3, 0, 2});
        Poly m = generate_random_message(n, q, p);
        auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
        Poly expect(n, q);
        for( size_t i=0; i<n; i++ ) expect[i] = lut.table[m[i]];
        auto lut_ok = [&](Poly& out) { return lut_output_check(s, out, expect, p).second==0; };
        compare("P0 path, p = 4 table, two keys, key switch at Q' = 2^28 prime",
                [&](BootContext& ctx) { return s.bootstrapping_ntt(ctx, ct, lut); }, lut_ok);
        compare("P2 path, p = 4 table, two keys, key switch at Q' = 2^28 prime",
                [&](BootContext& ctx) { return s.bootstrapping_p2(ctx, ct, lut); }, lut_ok);
    }
}

// T8: the thread count. set_threads(4) gives 4 threads only where threads are enabled: a serial build
// (and an ENABLE_PROFILE build) clamps every count to 1, so it never runs part of a plan; elsewhere
// counts are clamped to 1..kMaxThreads. The workspace: the public ep_ntt / decompose_ntt wrappers
// take any gadget and size thread 0's digit rows for it, and the kernel refuses rows that do not fit
// a gadget instead of writing past them. OpenMP builds: a layer and a row stage called from inside an
// active outer region (the nested region gets a team of 1 although 4 threads are requested, rule R7)
// are still exact.
inline void test_threads_robustness(AmortizedScheme& scheme)
{
    printf("  [threads] T8: thread counts are clamped; workspaces fit any gadget; a stage inside an active outer region is exact\n");
    char msg[640];
    const int saved = scheme.threads();
    scheme.set_threads(4);    const int t4 = scheme.threads();
    scheme.set_threads(0);    const int t0 = scheme.threads();
    scheme.set_threads(5000); const int tb = scheme.threads();
    scheme.set_threads(saved);
    BootContext ctx;
    ctx.set_threads(4);
    const bool en = par::threads_enabled();
    const bool ok = en ? (t4==4 && t0==1 && tb==par::kMaxThreads && ctx.team()==4) : (t4==1 && t0==1 && tb==1 && ctx.team()==1);
    snprintf(msg, sizeof(msg), "set_threads(4), (0), (5000) give %d, %d, %d threads (%s), and a context's set_threads(4) a team of %d",
             t4, t0, tb, en ? "OpenMP build: 4, 1, 1024 expected" : (par::openmp_build() ? "ENABLE_PROFILE build: 1, 1, 1 expected"
                                                                              : "serial build: 1, 1, 1 expected"), ctx.team());
    check(ok, msg);

    // the public ep_ntt wrapper with an exact gadget of 15 digits (the most a gadget may have; longer
    // than gadget_Q and gadget_aut): out = d_hat key_0 + sum_{j>=1} NTT(d_j) key_j mod Q, with d_j the
    // raw digits of INTT(d_hat), and digit_ntt(j) holds NTT(d_j). A workspace whose digit rows are
    // empty is refused for that gadget.
    {
        const size_t Lg = helper::kMaxTerms - 1;
        const uint32_t wd = static_cast<uint32_t>((std::bit_width(Q-1) + Lg - 1) / Lg);
        const helper::Gadget g = helper::init_gadget_widths(std::vector<uint32_t>(Lg, wd), Q);
        std::mt19937_64 gen(67);
        const auto key = random_ntt_rows(Lg, gen);
        std::vector<uint64_t> d_hat(N), out(N), coeff(N), raw(Lg*N), tmp(N), dj(N), expect(N);
        for( auto& x : d_hat ) x = gen() % Q;
        std::string err;
        try { scheme.ep_ntt(out.data(), d_hat.data(), key, g); } catch( const std::exception& e ) { err = std::string(" (threw: ") + e.what() + ")"; }
        auto& engine = scheme.get_engine_Q();
        engine.ComputeInverse(coeff.data(), d_hat.data(), 1, 1);
        helper::gadget_decompose_raw(raw.data(), coeff.data(), N, Q, g, 0, tmp.data());
        const size_t rows = scheme.context().ws[0].dig.size()/N;
        bool same = err.empty() && rows>=Lg-1;
        for( size_t k=0; k<N; k++ ) expect[k] = mul_mod_u64(d_hat[k], key[0].get_ntt_data()[k], Q);
        for( size_t j=1; same && j<Lg; j++ ) {
            engine.ComputeForward(dj.data(), raw.data() + j*N, 1, 1);
            same &= std::memcmp(dj.data(), scheme.digit_ntt(j), N*sizeof(uint64_t))==0;
            for( size_t k=0; k<N; k++ ) expect[k] = (expect[k] + mul_mod_u64(dj[k], key[j].get_ntt_data()[k], Q)) % Q;
        }
        same &= out==expect;
        ThreadWs small;   // accumulator rows, but no digit rows
        small.coeff.resize(N);
        small.t.resize(N);
        const bool refused = throws_with([&]{ scheme.decompose_ntt(small, d_hat.data(), g); }, "decompose_ntt");
        snprintf(msg, sizeof(msg), "ep_ntt with a gadget of %zu digits of %u bits (gadget_Q %zu, gadget_aut %zu digits): thread 0 now has "
                 "%zu digit rows, and the digits and the output equal the raw decomposition's; a workspace without digit rows is "
                 "refused for it%s%s", Lg, wd, scheme.gadget_Q.L, scheme.gadget_aut.L, rows, refused ? "" : " (NOT refused)", err.c_str());
        check(same && refused, msg);
    }

#ifdef _OPENMP
    if( !en ) return;
    std::mt19937_64 gen(59);
    const size_t layer = 1;
    const auto key = random_p2_layer(layer, scheme.gadget_Q.L, false, gen);
    const auto bsk = random_ntt_rows(scheme.gadget_Q.L, gen);
    intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), ref2(n*N), work(n*N), work2(n*N);
    for( auto& x : src ) x = gen() % Q;
    Poly scaled(n, q);
    for( size_t s=0; s<n; s++ ) scaled[s] = gen() % (2*N);
    std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
    scheme.p2_layer2_ref(ref.data(), layer, key);
    std::memcpy(ref2.data(), src.data(), n*N*sizeof(uint64_t));
    scheme.sign_rotate_ntt_ref(ref2.data(), scaled, bsk);
    std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
    std::memcpy(work2.data(), src.data(), n*N*sizeof(uint64_t));

    BootContext c4;
    c4.set_threads(4);
    const int levels = omp_get_max_active_levels();
    omp_set_max_active_levels(1);   // no nested parallelism: the inner regions get a team of 1
    int outer = 0, inner = 0, inner2 = 0;
    bool threw = false;
    PAR_OMP(parallel num_threads(2))
    {
        PAR_OMP(single)
        {
            outer = omp_get_num_threads();
            try {
                scheme.p2_layer2(c4, work.data(), layer, key);
                inner = c4.last_team;
                scheme.sign_rotate_ntt(c4, work2.data(), scaled, bsk);
                inner2 = c4.last_team;
            } catch( ... ) { threw = true; }
        }
    }
    omp_set_max_active_levels(levels);
    const bool same = !threw && std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0
                      && std::memcmp(work2.data(), ref2.data(), n*N*sizeof(uint64_t))==0;
    snprintf(msg, sizeof(msg), "inside an active region of %d threads, a context of 4 threads (%d owners) runs the 2-bit layer 1 and the sign "
             "step with actual teams of %d and %d: memcmp-equal to p2_layer2_ref and sign_rotate_ntt_ref%s", outer, c4.owners(), inner,
             inner2, threw ? " (an exception was thrown)" : "");
    check(same && (outer<2 || (inner==1 && inner2==1)), msg);
#endif
}

// T9: an exception inside a region (a test hook that throws in every piece of a P2 layer) is caught by
// the thread that throws it and rethrown after the region (no std::terminate): the lowest thread id's
// (thread 0's under the static schedule, which always gives thread 0 an owner); the context then
// runs the layer again exactly. Serial builds: simulated owners (thread 0 only).
inline void test_threads_exceptions(AmortizedScheme& scheme)
{
    printf("  [threads] T9: an exception thrown inside a region is rethrown after it\n");
    std::mt19937_64 gen(61);
    const size_t layer = 1;
    const auto key = random_p2_layer(layer, scheme.gadget_Q.L, false, gen);
    intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), work(n*N);
    for( auto& x : src ) x = gen() % Q;
    std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
    scheme.p2_layer2_ref(ref.data(), layer, key);

    std::vector<ThreadCase> cases = { { 1, par::Sched::Dynamic, 7, false } };
    if( par::threads_enabled() ) {
        cases.push_back({ 4, par::Sched::Dynamic, 0, false });
        cases.push_back({ 4, par::Sched::Static, 0, false });
        cases.push_back({ 3, par::Sched::Static, 7, true });
    }
    bool ok = true;
    std::string seen;
    for( const auto& c : cases ) {
        BootContext ctx;
        apply_case(ctx, c);
        std::vector<char> threw(static_cast<size_t>(std::max(1, ctx.team())), 0);   // written by each thread in its own slot
        ctx.piece_hook = [&threw](const par::Piece& pc) {
            const int t = par::thread_id();
            threw[static_cast<size_t>(t)] = 1;
            throw std::runtime_error("T9 hook: thread " + std::to_string(t) + " piece r=" + std::to_string(pc.r) + " i0=" + std::to_string(pc.i0));
        };
        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
        std::string what;
        try {
            scheme.p2_layer2(ctx, work.data(), layer, key);
        } catch( const std::runtime_error& e ) {
            what = e.what();
        }
        int lowest = -1;
        for( size_t t=0; t<threw.size(); t++ ) if( threw[t] ) { lowest = static_cast<int>(t); break; }
        const std::string want = "T9 hook: thread " + std::to_string(lowest) + " ";
        bool good = lowest>=0 && what.rfind(want, 0)==0;
        if( c.sched==par::Sched::Static || c.T==1 ) good &= (lowest==0);
        // the context still works: the same layer without the hook is exact
        ctx.piece_hook = nullptr;
        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
        scheme.p2_layer2(ctx, work.data(), layer, key);
        good &= std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
        ok &= good;
        seen += (seen.empty() ? "" : "; ") + case_name(c) + ": '" + (what.empty() ? std::string("nothing thrown") : what) + "'";
    }
    std::string msg = "a hook throwing in every piece of layer 1: rethrown after the region with the lowest thrower's message "
                      "(thread 0 under the static schedule), then the layer runs exactly without the hook (" + seen + ")";
    check(ok, msg.c_str());
}

//---------------------------
//   R4-2: kernels (include/kernels/Kernels.h). Every back end the hardware runs is tested, whatever
//   NTRU_KERNELS or HEXL_DISABLE_* say (they choose the scheme's back end, not what is tested here).
//---------------------------

namespace kt {

using u128 = unsigned __int128;

// An independent model of the NTT engines (design_kernels 4.2, 4.3), written from the design and not
// from include/kernels/impl.h: HEXL's network on HEXL's tables, Shoup products with beta-bit quotients
// (q = floor(floor(w 2^beta / Q) y / 2^beta), T = w y - q Q), the forward without any correction, the
// inverse with a reduction planner of its own. Its raw outputs equal the engine's bit for bit, so the
// largest values it records are the ones the engine meets: the planner's stage bounds are checked
// against them.
struct NttModel {
    static constexpr size_t kN = 1024;
    uint64_t Q;
    unsigned beta;
    std::vector<uint64_t> W, V;
    uint64_t R;                                  // floor(2^beta / Q)
    // the model's own inverse plan: b_s, c_s (units of Q), reductions, or refused
    bool plan_ok = true;
    uint32_t reduce = 0;
    uint64_t b[10] = {}, c[10] = {};
    // the largest values met
    uint64_t fwd_val[11] = {};                   // after forward stage s (0: the input)
    uint64_t fwd_mult[10] = {};                  // multiplicand of forward stage s
    uint64_t inv_in[10] = {};                    // a value entering inverse stage s
    uint64_t inv_mult[10] = {};                  // X - Y + c Q of inverse stage s
    uint64_t inv_sum[10] = {};                   // X + Y of inverse stage s (before a reduction)
    bool overflow = false;                       // a multiplicand or a Barrett input reached 2^beta

    NttModel(const intel::hexl::NTT& h, unsigned beta_)
        : Q(h.GetModulus()), beta(beta_), W(h.GetRootOfUnityPowers().begin(), h.GetRootOfUnityPowers().end()),
          V(h.GetInvRootOfUnityPowers().begin(), h.GetInvRootOfUnityPowers().end()),
          R(static_cast<uint64_t>((u128(1) << beta) / Q))
    {
        // design_kernels 4.3: b_0 = 1, b_{s+1} = max(2 b_s, 2); reduce the sum path after stage s when
        // stage s+1 would break 2 c Q < 2^beta or 2 b Q < 2^beta (c = the power of two >= b)
        auto c_of = [](uint64_t x) { uint64_t r = 1; while( r<x ) r *= 2; return r; };
        auto fits = [&](uint64_t bb) { return u128(2)*c_of(bb)*Q < (u128(1) << beta) && u128(2)*bb*Q < (u128(1) << beta); };
        uint64_t bb = 1;
        for( unsigned s=0; s<10; s++ ) {
            if( !fits(bb) ) { plan_ok = false; return; }
            b[s] = bb;
            c[s] = c_of(bb);
            uint64_t nb = std::max<uint64_t>(2*bb, 2);
            if( s<9 && !fits(nb) ) { reduce |= 1u << s; nb = 2; }
            bb = nb;
        }
    }
    uint64_t mul(uint64_t y, uint64_t w) {
        if( y>>beta ) overflow = true;
        const uint64_t wp = static_cast<uint64_t>((u128(w) << beta) / Q);
        const uint64_t qq = static_cast<uint64_t>((u128(wp)*y) >> beta);
        return static_cast<uint64_t>(u128(w)*y - u128(qq)*Q);
    }
    uint64_t barrett(uint64_t x) {
        if( x>>beta ) overflow = true;
        return x - static_cast<uint64_t>((u128(x)*R) >> beta)*Q;
    }
    // mode 0 / 1 / 2: CANON / TWO_Q / RAW
    void forward(uint64_t* a, int mode) {
        for( size_t k=0; k<kN; k++ ) fwd_val[0] = std::max(fwd_val[0], a[k]);
        unsigned s = 0;
        for( size_t m=1, t=kN/2; m<kN; m*=2, t/=2, s++ ) {
            for( size_t i=0; i<m; i++ ) {
                const uint64_t w = W[m+i];
                for( size_t j=2*i*t; j<2*i*t+t; j++ ) {
                    const uint64_t X = a[j], Y = a[j+t];
                    fwd_mult[s] = std::max(fwd_mult[s], Y);
                    const uint64_t T = mul(Y, w);
                    a[j] = X + T;
                    a[j+t] = X + 2*Q - T;
                }
            }
            for( size_t k=0; k<kN; k++ ) fwd_val[s+1] = std::max(fwd_val[s+1], a[k]);
        }
        if( mode<2 ) {
            for( size_t k=0; k<kN; k++ ) {
                a[k] = barrett(a[k]);
                if( mode==0 && a[k]>=Q ) a[k] -= Q;
            }
        }
    }
    void inverse(uint64_t* a) {
        size_t idx = 1;
        for( unsigned s=0; s<10; s++ ) {
            const size_t t = size_t(1) << s, m = kN/(2*t);
            const uint64_t cQ = c[s]*Q;
            for( size_t i=0; i<m; i++ ) {
                const bool last = (s==9);
                for( size_t j=2*i*t; j<2*i*t+t; j++ ) {
                    const uint64_t X = a[j], Y = a[j+t];
                    inv_in[s] = std::max({ inv_in[s], X, Y });
                    const uint64_t T = X + cQ - Y, S = X + Y;
                    inv_mult[s] = std::max(inv_mult[s], T);
                    inv_sum[s] = std::max(inv_sum[s], S);
                    if( last ) {
                        // HEXL's last stage: the sum times N^-1, the difference times W_last N^-1
                        const uint64_t ninv = mulmod_pow(kN % Q, Q - 2), nw = static_cast<uint64_t>(u128(ninv)*V[kN-1] % Q);
                        uint64_t u = mul(S, ninv), v = mul(T, nw);
                        a[j] = u>=Q ? u - Q : u;
                        a[j+t] = v>=Q ? v - Q : v;
                    } else {
                        a[j] = ((reduce >> s) & 1u) ? barrett(S) : S;
                        a[j+t] = mul(T, V[idx+i]);
                    }
                }
            }
            idx += m;
        }
    }
    uint64_t mulmod_pow(uint64_t x, uint64_t e) const {
        uint64_t r = 1 % Q;
        while( e ) { if( e & 1 ) r = static_cast<uint64_t>(u128(r)*x % Q); x = static_cast<uint64_t>(u128(x)*x % Q); e >>= 1; }
        return r;
    }
};

inline std::string units(uint64_t v, uint64_t Q) {
    char buf[32];
    snprintf(buf, sizeof(buf), "%.2fQ", static_cast<double>(v)/static_cast<double>(Q));
    return buf;
}

inline std::string pow2s(uint64_t v) {
    char buf[32];
    snprintf(buf, sizeof(buf), "2^%.2f", std::log2(static_cast<double>(std::max<uint64_t>(v, 1))));
    return buf;
}

// a prime = 1 mod 2048 at or above x (deterministic, HEXL's primality test)
inline uint64_t ntt_prime_from(uint64_t x) {
    uint64_t c = (x/2048)*2048 + 1;
    if( c<x ) c += 2048;
    while( !intel::hexl::IsPrime(c) ) c += 2048;
    return c;
}

// One engine at one modulus against HEXL (T1): 2N basis vectors x {1, Q-1}, all-(Q-1), alternating,
// 150 random and 150 small signed digits; forward CANON == HEXL ComputeForward(.,.,1,1), TWO_Q / RAW
// == HEXL mod Q below 2Q / 21Q, inverse == HEXL ComputeInverse(.,.,1,1); out of place and in place,
// aligned and unaligned rows; the model reproduces the engine's raw forward and its inverse; the
// planner's stage bounds hold for every value the model meets.
inline void engine_case(intel::hexl::NTT& h, const kern::AccNtt& e, const char* what)
{
    const size_t N1 = NttModel::kN;
    const uint64_t Qm = h.GetModulus();
    const unsigned bt = kern::beta(e.arith());
    NttModel model(h, bt);
    intel::hexl::AlignedVector64<uint64_t> x(N1), rf(N1), ri(N1), y(N1), z(N1), ubuf(2*N1 + 16);
    uint64_t* ua = ubuf.data() + 1;              // 8 bytes past a 64-byte boundary: unaligned rows
    uint64_t* ub = ubuf.data() + N1 + 9;
    std::vector<uint64_t> m(N1);
    std::mt19937_64 gen(Qm ^ 0x4b45524e);       // the test's own stream (no sampler is touched)
    size_t inputs = 0, bad_basis = 0, bad_other = 0, bad_lazy = 0, bad_place = 0, bad_model = 0;
    uint64_t raw_max = 0, two_max = 0;
    const size_t total = 2*N1 + 2 + 300;
    for( size_t it=0; it<total; it++ ) {
        if( it<2*N1 ) { std::fill(x.begin(), x.end(), 0); x[it/2] = (it & 1) ? Qm-1 : 1; }
        else if( it==2*N1 )   std::fill(x.begin(), x.end(), Qm-1);
        else if( it==2*N1+1 ) for( size_t k=0; k<N1; k++ ) x[k] = (k & 1) ? Qm-1 : 0;
        else if( it % 2 )     for( auto& v : x ) v = gen() % Qm;
        else                  for( auto& v : x ) v = (gen() % 128 + Qm - 64) % Qm;   // small signed digits
        inputs++;
        size_t& bad = it<2*N1 ? bad_basis : bad_other;
        h.ComputeForward(rf.data(), x.data(), 1, 1);
        h.ComputeInverse(ri.data(), x.data(), 1, 1);
        // out of place, aligned
        e.forward(y.data(), x.data(), kern::FwdMode::CANON);
        bad += !std::equal(y.begin(), y.end(), rf.begin());
        e.inverse(z.data(), x.data());
        bad += !std::equal(z.begin(), z.end(), ri.begin());
        // lazy modes: the NTT mod Q, below their bound
        e.forward(y.data(), x.data(), kern::FwdMode::TWO_Q);
        for( size_t k=0; k<N1; k++ ) { bad_lazy += (y[k]>=2*Qm || y[k] % Qm!=rf[k]); two_max = std::max(two_max, y[k]); }
        e.forward(y.data(), x.data(), kern::FwdMode::RAW);
        for( size_t k=0; k<N1; k++ ) { bad_lazy += (y[k]>=21*Qm || y[k] % Qm!=rf[k]); raw_max = std::max(raw_max, y[k]); }
        // the model: raw forward and inverse equal the engine's
        std::copy(x.begin(), x.end(), m.begin());
        model.forward(m.data(), 2);
        bad_model += !std::equal(m.begin(), m.end(), y.begin());
        std::copy(x.begin(), x.end(), m.begin());
        model.inverse(m.data());
        bad_model += !std::equal(m.begin(), m.end(), z.begin());
        // in place (aligned), and unaligned rows: out of place, in place, and mixed
        std::copy(x.begin(), x.end(), y.begin());
        e.forward(y.data(), y.data(), kern::FwdMode::CANON);
        bad_place += !std::equal(y.begin(), y.end(), rf.begin());
        std::copy(x.begin(), x.end(), y.begin());
        e.inverse(y.data(), y.data());
        bad_place += !std::equal(y.begin(), y.end(), ri.begin());
        std::copy(x.begin(), x.end(), ua);
        e.forward(ub, ua, kern::FwdMode::CANON);
        bad_place += !std::equal(ub, ub + N1, rf.begin());
        e.inverse(ub, ua);
        bad_place += !std::equal(ub, ub + N1, ri.begin());
        e.forward(ua, ua, kern::FwdMode::CANON);
        bad_place += !std::equal(ua, ua + N1, rf.begin());
        std::copy(x.begin(), x.end(), ua);
        e.inverse(ua, ua);
        bad_place += !std::equal(ua, ua + N1, ri.begin());
        e.forward(ub, x.data(), kern::FwdMode::CANON);   // aligned input, unaligned output
        bad_place += !std::equal(ub, ub + N1, rf.begin());
        e.inverse(y.data(), ub);                           // unaligned input, aligned output: back to x
        bad_place += !std::equal(y.begin(), y.end(), x.begin());
    }
    // the planner's stage bounds against the largest values met (forward: (1 + 2s) Q after stage s and
    // below 2^beta for every multiplicand; inverse: below b_s Q entering stage s, X - Y + c Q below
    // 2 c_s Q and X + Y below 2 b_s Q, all below 2^beta)
    const kern::InvPlan& ip = e.inv_plan();
    bool bounds_ok = !model.overflow && model.plan_ok && ip.ok && ip.reduce==model.reduce;
    for( unsigned s=0; s<=10; s++ ) bounds_ok &= model.fwd_val[s] < kern::bounds::fwd_stage_bound(s)*Qm;
    for( unsigned s=0; s<10; s++ ) {
        bounds_ok &= model.fwd_mult[s] < (u128(1) << bt);
        bounds_ok &= ip.b[s]==model.b[s] && ip.c[s]==model.c[s];
        bounds_ok &= model.inv_in[s] < ip.b[s]*Qm;
        bounds_ok &= model.inv_mult[s] < 2*ip.c[s]*Qm && model.inv_mult[s] < (u128(1) << bt);
        bounds_ok &= model.inv_sum[s] < 2*ip.b[s]*Qm;
    }
    bounds_ok &= raw_max < kern::bounds::kFwdRawBound*Qm && two_max < 2*Qm;
    uint64_t inv_mult_max = 0;
    for( unsigned s=0; s<10; s++ ) inv_mult_max = std::max(inv_mult_max, model.inv_mult[s]);
    const bool ok = bad_basis==0 && bad_other==0 && bad_lazy==0 && bad_place==0 && bad_model==0 && bounds_ok;
    std::string msg = std::string(what) + " Q=" + std::to_string(Qm) + " (" + pow2s(Qm) + "), " + std::to_string(inputs)
        + " inputs (2N basis x {1,Q-1}, all-(Q-1), alternating, 150 random, 150 small digits): mismatches basis "
        + std::to_string(bad_basis) + ", others " + std::to_string(bad_other) + ", TWO_Q/RAW " + std::to_string(bad_lazy)
        + ", in place / unaligned " + std::to_string(bad_place) + ", model " + std::to_string(bad_model)
        + "; inverse plan " + std::to_string(ip.reductions()) + " reductions (" + ip.stages() + ")"
        + (ip.reduce==model.reduce ? " = the model's" : " != the model's")
        + "; max raw forward " + units(raw_max, Qm) + " < 21Q, TWO_Q " + units(two_max, Qm) + " < 2Q, forward multiplicand "
        + units(model.fwd_mult[9], Qm) + " < 19Q, inverse multiplicand " + pow2s(inv_mult_max) + " < 2^" + std::to_string(bt)
        + (bounds_ok ? ", every stage within its bound" : ", A STAGE BOUND FAILS");
    check(ok, msg.c_str());
}

}  // namespace kt

// T1 [kern-ntt]: the NTT engines against HEXL, their refusals, the dispatcher's plans, and the scheme's
// decomposition under every back end
inline void test_kern_ntt(AmortizedScheme& scheme)
{
    const kern::Caps caps = kern::detect();
    const bool run_ifma = caps.hw_ifma() && caps.built_ifma, run_u32 = caps.hw_avx512() && caps.built_avx512;
    printf("  [kern-ntt] NTT engines (N=1024) against HEXL; CPU %s, %s; IFMA52 engine %s, U32 engine %s\n",
           caps.cpu_flags().c_str(), caps.env().c_str(), run_ifma ? "tested" : "skipped (hardware or build)",
           run_u32 ? "tested" : "skipped (hardware or build)");
    const size_t N1 = kern::kNttN;

    // the moduli: paper, VAR2, VAR4, VAR8, item 4's 2^26.7, the largest U32 prime of plan C1 (2^27.6),
    // the build's Q, and a 2^29 prime the IFMA52 engine takes and the U32 engine must refuse
    std::vector<uint64_t> Qs = { 925697, 5308417, 11778049, 25417729, 108986369, 203274241 };
    if( N==N1 && std::find(Qs.begin(), Qs.end(), Q)==Qs.end() ) Qs.push_back(Q);
    const uint64_t Q29 = 536881153;
    Qs.push_back(Q29);
    bool primes = true;
    for( uint64_t Qm : Qs ) primes &= intel::hexl::IsPrime(Qm) && Qm % 2048==1;
    check(primes, "every test modulus is a prime = 1 mod 2048 (HEXL's primality test)");
    for( uint64_t Qm : Qs ) {
        intel::hexl::NTT h(N1, Qm);
        for( kern::Arith a : { kern::Arith::IFMA52, kern::Arith::U32 } ) {
            if( !(a==kern::Arith::IFMA52 ? run_ifma : run_u32) ) continue;
            const unsigned bt = kern::beta(a);
            const bool expect = kern::bounds::fwd_mult_ok(Qm, bt) && kern::bounds::fwd_final_ok(Qm, bt);
            std::unique_ptr<kern::AccNtt> e;
            std::string refused;
            try { e = std::make_unique<kern::AccNtt>(h, a); }
            catch( const kern::BoundError& ex ) { refused = ex.what(); }
            if( !e ) {
                // the refusal names the binding bound 21 Q < 2^beta (which 19 Q >= 2^beta implies), as the plan's verdict does
                const std::string msg = std::string(kern::name(a)) + " Q=" + std::to_string(Qm) + ": refused, as 21Q < 2^"
                                      + std::to_string(bt) + " fails (" + refused + ")";
                check(!expect && refused.find("21 Q < 2^" + std::to_string(bt) + " fails")!=std::string::npos, msg.c_str());
                continue;
            }
            if( !expect ) { check(false, (std::string(kern::name(a)) + " Q=" + std::to_string(Qm) + ": accepted although a forward bound fails").c_str()); continue; }
            kt::engine_case(h, *e, kern::name(a));
        }
    }

    // refusals and the bounds at their boundaries: 21Q < 2^32 holds at Q = 204,522,252 and fails at
    // 204,522,253 (critique_feasibility 6.7: accepts 203,274,241); the IFMA52 forward refuses a prime
    // above 2^52/21; N != 1024 is refused; the inverse planner refuses where even a reduced sum path
    // breaks 2 b Q < 2^beta (U32: Q >= 2^30)
    {
        namespace kb = kern::bounds;
        bool ok = kb::fwd_final_ok(204522252, 32) && !kb::fwd_final_ok(204522253, 32) && kb::fwd_final_ok(203274241, 32)
               && kb::fwd_mult_ok(226050910, 32) && !kb::fwd_mult_ok(226050911, 32)
               && kb::fwd_final_ok(214457125112880, 52) && !kb::fwd_final_ok(214457125112881, 52);
        std::string seen;
        // a prime with 19 Q < 2^52 <= 21 Q: only the final Barrett step's bound fails
        const uint64_t Qbig = kt::ntt_prime_from(214457125112881);
        ok &= kb::fwd_mult_ok(Qbig, 52) && !kb::fwd_final_ok(Qbig, 52);
        if( run_ifma ) {
            intel::hexl::NTT hb(N1, Qbig);
            const bool t = throws_with([&] { kern::AccNtt e(hb, kern::Arith::IFMA52); }, "21 Q < 2^52 fails");
            ok &= t;
            seen += "IFMA52 at " + std::to_string(Qbig) + " (19Q < 2^52 <= 21Q) " + (t ? "refused" : "NOT REFUSED AS EXPECTED") + "; ";
        }
        if( run_u32 ) {
            intel::hexl::NTT h512(512, 25417729);
            const bool t = throws_with([&] { kern::AccNtt e(h512, kern::Arith::U32); }, "N = 1024 only");
            ok &= t;
            seen += std::string("N=512 ") + (t ? "refused" : "NOT REFUSED AS EXPECTED") + "; ";
        }
        // an engine the hardware cannot run is refused when it is built (kern::Unavailable), not with a
        // SIGILL at its first call: the caps of a CPU without IFMA, and of one without AVX-512 (for the
        // kernel TUs this binary has); the engines of this CPU's caps are accepted
        {
            intel::hexl::NTT h8(N1, 25417729);
            kern::Caps no_ifma = caps, no_avx512;
            no_ifma.avx512ifma = false;
            auto refused_hw = [&](kern::Arith a, const kern::Caps& c) {
                try { kern::AccNtt e(h8, a, c); }
                catch( const kern::Unavailable& ex ) { return std::string(ex.what()).find("the CPU or the OS cannot run it")!=std::string::npos; }
                catch( const std::exception& ) { return false; }
                return false;
            };
            bool t = true;
            if( caps.built_ifma ) t &= refused_hw(kern::Arith::IFMA52, no_ifma) && refused_hw(kern::Arith::IFMA52, no_avx512);
            if( caps.built_avx512 ) t &= refused_hw(kern::Arith::U32, no_avx512);
            if( run_u32 ) t &= !throws_with([&] { kern::AccNtt e(h8, kern::Arith::U32, no_ifma); }, "");
            if( run_ifma ) t &= !throws_with([&] { kern::AccNtt e(h8, kern::Arith::IFMA52); }, "");
            ok &= t;
            seen += std::string("engines without the hardware (caps without IFMA / AVX-512) ") + (t ? "refused" : "NOT REFUSED AS EXPECTED") + "; ";
        }
        const kern::InvPlan p30 = kern::plan_inverse((uint64_t(1) << 30) + 1, 32), p29 = kern::plan_inverse((uint64_t(1) << 30) - 1, 32);
        ok &= !p30.ok && p30.refused.find("2 c Q < 2^32")!=std::string::npos && p29.ok;
        const kern::InvPlan pi = kern::plan_inverse(Q29, 52), p8 = kern::plan_inverse(25417729, 32), p26 = kern::plan_inverse(108986369, 32);
        ok &= pi.ok && pi.reduce==0 && p8.reductions()==1 && p26.reductions()==2;
        seen += "U32 inverse plans: 2^30+1 refused (" + p30.refused + "), 2^30-1 " + std::to_string(p29.reductions())
              + " reductions, VAR8 " + std::to_string(p8.reductions()) + ", 108986369 " + std::to_string(p26.reductions())
              + "; IFMA52 at 2^29: " + std::to_string(pi.reductions());
        check(ok, ("bounds at their boundaries (21Q<2^32 at 204522252/204522253, 19Q<2^32 at 226050910/226050911, "
                   "21Q<2^52 at 214457125112880/1) and the refusals: " + seen).c_str());
    }

    // the dispatcher: AUTO picks the CPU's best (ifma, else avx512, else scalar) and says why; a forced
    // back end the CPU, HEXL_DISABLE_* or the build lacks throws kern::Unavailable (never a silent
    // fallback); a bound that fails at Q, or N != 1024, gives HEXL's NTT with a note
    {
        const kern::Shape sh{ 4, 4, 4, false };
        kern::Caps none, dq, all;
        dq.avx512f = dq.avx512dq = dq.avx512vl = dq.os_avx512 = dq.built_avx512 = dq.built_ifma = true;
        all = dq;
        all.avx512ifma = true;
        kern::Caps noifma = all, nodq = all, unbuilt = all;
        noifma.disable_ifma = true;
        nodq.disable_dq = true;
        unbuilt.built_ifma = false;
        auto resolved = [&](const kern::Caps& c) { return kern::make_plan(kern::Backend::AUTO, "test", c, 25417729, N1, sh).resolved; };
        bool ok = resolved(all)==kern::Backend::IFMA && resolved(dq)==kern::Backend::AVX512 && resolved(none)==kern::Backend::SCALAR
               && resolved(noifma)==kern::Backend::AVX512 && resolved(nodq)==kern::Backend::SCALAR && resolved(unbuilt)==kern::Backend::AVX512;
        auto unavailable = [&](kern::Backend b, const kern::Caps& c, const char* needle) {
            try { kern::make_plan(b, "test", c, 25417729, N1, sh); }
            catch( const kern::Unavailable& ex ) { return std::string(ex.what()).find(needle)!=std::string::npos; }
            return false;
        };
        ok &= unavailable(kern::Backend::IFMA, dq, "lacks AVX-512 IFMA") && unavailable(kern::Backend::AVX512, none, "lacks AVX-512")
           && unavailable(kern::Backend::IFMA, noifma, "HEXL_DISABLE_AVX512IFMA") && unavailable(kern::Backend::AVX512, nodq, "HEXL_DISABLE_AVX512DQ")
           && unavailable(kern::Backend::IFMA, unbuilt, "no ifma kernel TU");
        const kern::Plan pq = kern::make_plan(kern::Backend::AVX512, "test", all, Q29, N1, sh);
        const kern::Plan pn = kern::make_plan(kern::Backend::IFMA, "test", all, 25417729, 2048, sh);
        const kern::Plan pi = kern::make_plan(kern::Backend::IFMA, "test", all, 25417729, N1, sh);
        const kern::Plan ph = kern::make_plan(kern::Backend::HEXL, "test", all, 25417729, N1, sh);
        ok &= pq.resolved==kern::Backend::AVX512 && pq.ntt==kern::NttEngine::HEXL && pq.ntt_note.find("21 Q < 2^32 fails")!=std::string::npos;
        ok &= pn.ntt==kern::NttEngine::HEXL && pn.ntt_note.find("N = 2048")!=std::string::npos;
        // R4-2b: the MAC plan per layer type: IFMA52 blocks reading TWO_Q digit rows at VAR8 (2 Q^2 < 2^52, 21 Q^2 not), hexl
        // the reference bodies everywhere
        const kern::MacStep& pm = pi.mac.at(kern::MacLayer::P2_MIDDLE);
        ok &= pi.ntt==kern::NttEngine::IFMA52 && ph.ntt==kern::NttEngine::HEXL && pm.path==kern::MacPath::BLOCKED
              && pm.set->arith==kern::MacArith::IFMA52 && pm.fwd==kern::FwdMode::TWO_Q && !ph.mac.any_blocked();
        ok &= pi.line().rfind("ifma (requested ifma by test)", 0)==0;
        check(ok, "dispatch: auto -> ifma / avx512 (no IFMA, HEXL_DISABLE_AVX512IFMA, no ifma TU) / scalar (no AVX-512, "
                  "HEXL_DISABLE_AVX512DQ); forcing a back end that is not offered throws kern::Unavailable with the reason; "
                  "U32 at 2^29 and N=2048 fall back to HEXL's NTT with the violated bound in the plan");
    }

    // the scheme: set_kernels() before key generation, refused after it; the decomposition
    // (decompose_ntt_to) of every back end this process may use gives hexl's digit rows bit for bit
    // (CANON), and TWO_Q / RAW rows equal to them mod Q below 2Q / 21Q
    {
        const bool late = throws_with([&] { scheme.set_kernels(kern::Backend::HEXL); }, "must come before gen_sk_key()");
        std::vector<kern::Backend> bs = { kern::Backend::HEXL, kern::Backend::SCALAR };
        if( caps.avx512() ) bs.push_back(kern::Backend::AVX512);
        if( caps.ifma() )   bs.push_back(kern::Backend::IFMA);
        bs.push_back(kern::Backend::AUTO);
        const bool at_q = ks_qbits!=0;
        std::mt19937_64 gen(0x6b65726e);
        const size_t rows = 8;
        intel::hexl::AlignedVector64<uint64_t> src(rows*N), ref, dig;
        for( auto& v : src ) v = gen() % Q;
        bool same = true, lazy = true;
        std::string names;
        for( kern::Backend b : bs ) {
            AmortizedScheme s;
            s.set_kernels(b);
            s.gen_gadget_matrix(at_q ? paper_ks_bq : amortized_bq, at_q ? paper_ks_dropq : amortized_dropq, acc_gadget_widths, aut_gadget_widths);
            for( const helper::Gadget* g : { &s.gadget_Q, &s.gadget_aut } ) {
                const size_t L1 = g->fwd();
                std::vector<uint64_t> canon(rows*L1*N);
                dig.assign(L1*N, 0);
                for( size_t r=0; r<rows; r++ ) {
                    s.decompose_ntt_to(src.data() + r*N, *g, s.context().ws[0], dig.data());
                    std::copy(dig.begin(), dig.end(), canon.begin() + r*L1*N);
                    for( kern::FwdMode md : { kern::FwdMode::TWO_Q, kern::FwdMode::RAW } ) {
                        s.decompose_ntt_to(src.data() + r*N, *g, s.context().ws[0], dig.data(), md);
                        const uint64_t bound = kern::AccNtt::fwd_bound(md)*Q;
                        for( size_t k=0; k<L1*N; k++ ) lazy &= dig[k]<bound && dig[k] % Q==canon[r*L1*N + k];
                    }
                }
                if( b==kern::Backend::HEXL ) ref.insert(ref.end(), canon.begin(), canon.end());
            }
            if( b!=kern::Backend::HEXL ) {
                // the same rows, gadget_Q then gadget_aut, as hexl's
                std::vector<uint64_t> again;
                for( const helper::Gadget* g : { &s.gadget_Q, &s.gadget_aut } ) {
                    const size_t L1 = g->fwd();
                    dig.assign(L1*N, 0);
                    for( size_t r=0; r<rows; r++ ) {
                        s.decompose_ntt_to(src.data() + r*N, *g, s.context().ws[0], dig.data());
                        again.insert(again.end(), dig.begin(), dig.end());
                    }
                }
                same &= again.size()==ref.size() && std::equal(again.begin(), again.end(), ref.begin());
            }
            names += std::string(names.empty() ? "" : ", ") + kern::name(b) + " -> " + kern::name(s.kernel_plan().resolved)
                   + " (NTT " + kern::name(s.kernel_plan().ntt) + ")";
        }
        const std::string msg = "set_kernels() after gen_sk_key() is refused; decompose_ntt_to of gadget_Q and gadget_aut on "
                                + std::to_string(rows) + " random rows under " + names
                                + ": CANON digit rows identical to hexl's, TWO_Q / RAW rows == them mod Q below 2Q / 21Q";
        check(late && same && lazy, msg.c_str());
    }
}

// T2 [kern-red]: the reductions of a 64-bit sum (Split52, DoubleMullo, the scalar path) against x mod Q
// on edge values (0, Q-1, Q, 2^51 +- 1, 2^52 +- 1, 2^62 - 1, kQ +- 2 for k from 1 to floor((2^62-1)/Q):
// the first and last 4096, the powers of two and their neighbours, 100,000 random k) and 4M random
// values below 2^62; Split52 also on [2^62, 2^63). Every hardware path runs, whatever NTRU_KERNELS says.
inline void test_kern_red()
{
    const kern::Caps caps = kern::detect();
    const kern::Table* ts = kern::table(kern::Backend::SCALAR);
    const kern::Table* ta = (caps.hw_avx512() && caps.built_avx512) ? kern::table(kern::Backend::AVX512) : nullptr;
    const kern::Table* ti = (caps.hw_ifma() && caps.built_ifma) ? kern::table(kern::Backend::IFMA) : nullptr;
    printf("  [kern-red] reductions of 64-bit sums: scalar, DoubleMullo %s, Split52 %s\n",
           ta ? "(avx512)" : "skipped (hardware or build)", ti ? "(ifma)" : "skipped (hardware or build)");
    std::vector<uint64_t> Qs = { 925697, 5308417, 11778049, 25417729, 108986369, 203274241 };
    if( std::find(Qs.begin(), Qs.end(), Q)==Qs.end() ) Qs.push_back(Q);
    const uint64_t lim62 = (uint64_t(1) << 62) - 1, lim63 = (uint64_t(1) << 63) - 1;
    for( uint64_t Qm : Qs ) {
        const kern::RedData rd = kern::make_red_data(Qm);
        std::mt19937_64 gen(Qm * 0x9E3779B97F4A7C15ULL);
        // values for every path (x < 2^62), then the extra Split52 range [2^62, 2^63)
        auto edges = [&](uint64_t lim, std::vector<uint64_t>& v) {
            for( uint64_t x : { uint64_t(0), uint64_t(1), Qm-1, Qm, Qm+1, 2*Qm-1, 2*Qm, (uint64_t(1) << 51) - 1, uint64_t(1) << 51,
                                (uint64_t(1) << 51) + 1, (uint64_t(1) << 52) - 1, uint64_t(1) << 52, (uint64_t(1) << 52) + 1, lim62, lim } ) {
                if( x<=lim ) v.push_back(x);
            }
            const uint64_t kmax = lim/Qm;
            auto around = [&](uint64_t k) {   // kQ - 2 .. kQ + 2, those within the bound
                const unsigned __int128 kq = static_cast<unsigned __int128>(k)*Qm;
                for( unsigned d=0; d<=4; d++ ) {
                    const unsigned __int128 x = kq + d;
                    if( k>=1 && x>=2 && x - 2<=lim ) v.push_back(static_cast<uint64_t>(x - 2));
                }
            };
            for( uint64_t k=1; k<=4096 && k<=kmax; k++ ) around(k);
            for( uint64_t k=(kmax>4096 ? kmax-4096 : 1); k<=kmax; k++ ) around(k);
            for( unsigned j=0; j<64 && (uint64_t(1) << j)<=kmax; j++ ) { around((uint64_t(1) << j) - 1); around(uint64_t(1) << j); around((uint64_t(1) << j) + 1); }
            for( int i=0; i<100000; i++ ) around(1 + gen() % kmax);
        };
        std::vector<uint64_t> v62, v63;
        edges(lim62, v62);
        for( int i=0; i<(1 << 22); i++ ) v62.push_back(gen() & lim62);
        edges(lim63, v63);
        for( int i=0; i<(1 << 20); i++ ) v63.push_back(gen() & lim63);
        std::vector<uint64_t> out;
        auto run = [&](kern::RedRowFn f, const std::vector<uint64_t>& v) {
            out.assign(v.size(), 0);
            f(&rd, out.data(), v.data(), v.size());
            size_t bad = 0;
            for( size_t k=0; k<v.size(); k++ ) bad += out[k]!=v[k] % Qm;
            // in place, and an odd length (the vector kernels' masked tail)
            std::vector<uint64_t> w(v.begin(), v.begin() + 1001);
            f(&rd, w.data(), w.data(), w.size());
            for( size_t k=0; k<w.size(); k++ ) bad += w[k]!=v[k] % Qm;
            return bad;
        };
        std::string msg = "Q=" + std::to_string(Qm) + ": " + std::to_string(v62.size()) + " values below 2^62 (edges, kQ+-2, 4M random)";
        bool ok = kern::bounds::lazy_reducer_ok(Qm) && kern::bounds::doublemullo_ok(Qm) && kern::bounds::split52_ok(Qm);
        const size_t bs = run(ts->red_scalar, v62);
        ok &= bs==0;
        msg += ": scalar " + std::to_string(bs) + " wrong";
        if( ta ) { const size_t b = run(ta->red_doublemullo, v62); ok &= b==0; msg += ", DoubleMullo " + std::to_string(b) + " wrong"; }
        if( ti ) {
            const size_t b = run(ti->red_split52, v62) + run(ti->red_split52, v63);
            ok &= b==0;
            msg += ", Split52 " + std::to_string(b) + " wrong (also " + std::to_string(v63.size()) + " values below 2^63)";
        }
        check(ok, msg.c_str());
    }
    namespace kb = kern::bounds;
    check(kb::split52_ok((uint64_t(1) << 39) - 1) && !kb::split52_ok(uint64_t(1) << 39) && kb::doublemullo_ok(3073) && !kb::doublemullo_ok(3072)
          && kb::doublemullo_ok((uint64_t(1) << 31) - 1) && !kb::doublemullo_ok(uint64_t(1) << 31)
          && kb::lazy_reducer_ok(2049) && !kb::lazy_reducer_ok(2048) && kb::lazy_reducer_ok((uint64_t(1) << 31) - 1) && !kb::lazy_reducer_ok(uint64_t(1) << 31),
          "the reductions' modulus bounds at their boundaries: Split52 Q < 2^39, DoubleMullo 3*2^10 < Q < 2^31, LazyReducer 2^11 < Q < 2^31");
}


//---------------------------
//   R4-2b: T3 [kern-mac] the blocks of the multiply-accumulate (design_kernels 5, 10; plan 3.6)
//---------------------------
//
// Every block set the hardware runs (scalar; avx512 U32; ifma IFMA52 and U32, whatever NTRU_KERNELS
// says) at the moduli of design_kernels 7 (paper, VAR2, VAR4, VAR8, 108,986,369, 203,274,241, and the
// build's Q), against a term-by-term reference written from the reference bodies' semantics (each
// product (a mod Q)(b mod Q) mod Q, u128): whole classes and classes split into pieces, so that every
// mode runs and two or more consecutive blocks pass their carries (scatter and split: M = 16 whole
// FIRST|MIDDLE, MIDDLE, LAST; pieces 4 + 8 + 4 and 8 + 8 with seam fix-ups: MIDDLE into the tail,
// FIRST|LAST_TAIL, LAST_TAIL; M = 4: FIRST|LAST), stored and derived K_0, D = 1..9 (1 and 9: the
// runtime-D body; 2..8 their own) and the generic entry at D = 4, digit rows at the bound of every
// forward mode the bounds accept (A = 1, 2, 4, 21), random and all-maximal rows (maximal at every D and
// A), aligned and unaligned rows and panels; single blocks S = 1..4 with no extra term, an addend or an
// extra product, out of place, in place over row 0, the addend or the extra-product row, and over
// another source's row (maximal rows at every S, D, A and extra term).
// Unreduced rows (head, tail, carry) are checked congruent to the reference partial sums and below the
// plan's bound; the bounds (Kernels.h block_verdicts) at their boundaries, in independent u128 arithmetic.
// R4-3b (Stack A): the K = 8 scatter blocks (S = 8) of exact and approximate gadgets and the K = 4 scatter and
// split blocks of approximate gadgets (every operand row a digit row, the class rows only written), at the paper
// Q, VAR8, 108,986,369, 203,274,241 and the build's Q: M = 32 whole classes (FIRST|MIDDLE, MIDDLE, LAST, carries
// over three blocks), pieces 8 + 16 + 8 and 16 + 16 (MIDDLE into the tail, FIRST|LAST_TAIL, LAST_TAIL), M = 8
// (FIRST|LAST); K = 4 as above; D = 1..9 (own bodies D = 3, 4, every other D the runtime-D entry), digit rows
// at the bound A of every forward mode for every row, all-maximal rows, aligned rows, all rows unaligned, and
// exactly one unaligned row (an operand row or an output row of a block's last source, a carry / tail, head or
// row-0 copy row, the merged panel): the entry must take the unaligned body; the entries' layout, the lookups and
// the approximate bounds (all-digit sums, derived K_0 refused) at their boundaries.
// Every word of the test buffers outside the rows (the gaps between the arena's rows, the panel copies' and single
// keys' padding) holds a canary: after every class and single run the arena's must be unchanged (a store past or
// before a row; the rows share one allocation, so the sanitizers do not see it), and a load of one that the block
// uses makes its output wrong (zeros would add nothing). stdout is flushed before every block call.

namespace kmt {

using u128 = unsigned __int128;
constexpr size_t kN = kern::kNttN;

struct MacSet { std::string label; const kern::BlockSet* set; };

// the block sets this CPU and this binary run, independent of NTRU_KERNELS
inline std::vector<MacSet> mac_sets(const kern::Caps& caps)
{
    std::vector<MacSet> v;
    if( const kern::BlockSet* b = kern::block_set(kern::Backend::SCALAR, kern::MacArith::SCALAR) ) v.push_back({ "scalar SCALAR", b });
    if( caps.hw_avx512() && caps.built_avx512 ) {
        if( const kern::BlockSet* b = kern::block_set(kern::Backend::AVX512, kern::MacArith::U32) ) v.push_back({ "avx512 U32", b });
    }
    if( caps.hw_ifma() && caps.built_ifma ) {
        if( const kern::BlockSet* b = kern::block_set(kern::Backend::IFMA, kern::MacArith::IFMA52) ) v.push_back({ "ifma IFMA52", b });
        if( const kern::BlockSet* b = kern::block_set(kern::Backend::IFMA, kern::MacArith::U32) ) v.push_back({ "ifma U32", b });
    }
    return v;
}

inline uint64_t mm(uint64_t a, uint64_t b, uint64_t Q) {
    if( Q<=(uint64_t(1) << 32) ) return ((a % Q)*(b % Q)) % Q;   // (Q-1)^2 < 2^64: exact in 64 bits
    return static_cast<uint64_t>((u128(a % Q)*(b % Q)) % Q);
}

// the value of every test-buffer word outside the rows (above every bound, low 32 bits nonzero: a block that loads it
// and uses it gets a wrong output, where zeros would add nothing)
constexpr uint64_t kCanary = 0xC3A5C85C97CB3127ULL;

// rows of N words in one 64-byte aligned arena: each row on a 64-byte boundary, or one word past it, in a slot of
// N + 8 words. The rows start zeroed; every other word (the gaps between the rows, the slots never handed out) holds
// kCanary. All rows share one allocation (the sanitizers do not see a row's end) and in production the accumulator
// rows are contiguous: a block that stores one slot vector past or before a row would overwrite its neighbour.
// clobbered() counts the words outside the rows that lost their canary (a slot handed out again, the split blocks'
// monomial scratch rows, is counted before it is refilled).
struct Arena {
    static constexpr size_t kSlot = kN + 8;
    intel::hexl::AlignedVector64<uint64_t> buf;
    std::vector<uint8_t> off;   // per slot: the word offset of its row (0, 1), 2: never handed out
    size_t next = 0, lost = 0;
    bool unaligned;
    Arena(size_t rows, bool una) : buf(rows*kSlot + 16, kCanary), off(rows, 2), unaligned(una) {}
    uint64_t* row(bool una_one = false) {   // una_one: this row one word past the boundary (R4-3b: one unaligned row)
        if( next + kSlot + 8>buf.size() ) throw std::logic_error("kmt::Arena: too few rows");
        const size_t j = next/kSlot, o = (unaligned || una_one) ? 1 : 0;
        if( off[j]<2 ) {
            lost += slot_clobbered(j);
            std::fill(buf.data() + next, buf.data() + next + kSlot, kCanary);
        }
        off[j] = static_cast<uint8_t>(o);
        uint64_t* p = buf.data() + next + o;
        std::fill(p, p + kN, uint64_t(0));
        next += kSlot;
        return p;
    }
    // the words of slot j outside its row (the whole slot if it has none) that do not hold kCanary
    size_t slot_clobbered(size_t j) const {
        const uint64_t* b = buf.data() + j*kSlot;
        const size_t lo = off[j]<2 ? off[j] : kSlot, hi = off[j]<2 ? off[j] + kN : kSlot;
        size_t bad = 0;
        for( size_t w=0; w<lo; w++ ) bad += b[w]!=kCanary ? 1 : 0;
        for( size_t w=hi; w<kSlot; w++ ) bad += b[w]!=kCanary ? 1 : 0;
        return bad;
    }
    size_t clobbered() const {
        size_t bad = lost;
        for( size_t j=0; j<off.size(); j++ ) bad += slot_clobbered(j);
        for( size_t i=off.size()*kSlot; i<buf.size(); i++ ) bad += buf[i]!=kCanary ? 1 : 0;
        return bad;
    }
};

// One class of M sources of a layer: the source rows (row 0, canonical) and D - 1 digit rows each
// (below A Q), the keys (one-hot v0..K-1, v0 = 1 when derived; merged v >= 1 for a middle layer, v >= 2
// for layer 0) and their panels, layer 0's monomial rows, and the reference: the contribution of
// source s to output t (mod Q, slot by slot), from which every output and every partial sum follows.
struct ClassCase {
    bool split = false;            // layer 0 (split blocks) or a middle layer (scatter blocks)
    bool exact = true;             // R4-3b: false: an approximate gadget (D digit rows per source, no source row)
    uint64_t Q = 0;
    size_t M = 0, D = 0, K = 4;
    size_t S = 4;                  // sources per block: 4 (K = 4), 8 (K = 8)
    uint64_t A = 1;
    bool derived = false;
    std::vector<uint64_t> src, dig, key1h, keym, mp, mn;
    kern::KeyPanel p1, pm;
    uint64_t kc = 0;
    // scatter: cp[(s*K + v)*N] = <a_s, K_v> mod Q (derived v = 0: a_s[0] - sum_{v>=1}, mod Q),
    //          cw[(s*K + v)*N] = <aut(a_s), K'_v> mod Q for the pairs that wrap
    // split:   cp = P_v(s), cw = R_v(s) (v >= 2, the wrapping source)
    std::vector<uint64_t> cp, cw;
    size_t R() const { return split ? K/2 - 1 : K - 1; }   // carry / head / tail rows
    size_t U() const { return split ? K/2 : K; }           // outputs a source feeds
    size_t nd() const { return exact ? D - 1 : D; }         // digit rows per source
    size_t d0() const { return exact ? 1 : 0; }             // the operand index of the first digit row
    // the class row of source s: an exact gadget's operand row 0 (the source itself); an approximate gadget's
    // accumulator row, which only receives the output (the reference never reads it)
    const uint64_t* row0(size_t s) const { return src.data() + s*kN; }
    const uint64_t* digit(size_t s, size_t d) const { return dig.data() + (s*nd() + d - d0())*kN; }   // d >= d0()
    const uint64_t* opnd(size_t s, size_t d) const { return d<d0() ? row0(s) : digit(s, d); }          // operand row d

    // contribution of source s to output t (mod Q) at slot k
    uint64_t contrib(size_t t, size_t s, size_t k) const {
        const size_t u = s<=t ? t - s : t + M - s;
        if( u>=U() ) return 0;
        const bool wrap = s>t;
        if( !split ) return wrap ? cw[(s*K + u)*kN + k] : cp[(s*K + u)*kN + k];
        const uint64_t a = mp[s*kN + k], b = mn[s*kN + k];
        if( !wrap ) return (mm(a, cp[(s*K + 2*u)*kN + k], Q) + mm(b, cp[(s*K + 2*u + 1)*kN + k], Q)) % Q;
        return (mm(b, cw[(s*K + 2*u)*kN + k], Q) + mm(a, cw[(s*K + 2*u + 1)*kN + k], Q)) % Q;   // the monomials swap
    }
    // sum over the sources [lo, hi) of their contributions to output t, mod Q: only the U sources t - u (mod M),
    // u < U, feed output t (distinct, U <= M), so only they are visited
    uint64_t partial(size_t t, size_t lo, size_t hi, size_t k) const {
        uint64_t r = 0;
        for( size_t u=0; u<U(); u++ ) {
            const size_t s = (t + M - u) % M;
            if( s>=lo && s<hi ) r = (r + contrib(t, s, k)) % Q;
        }
        return r;
    }
};

// rows of the pattern: random below the bound, or every word at its largest value
inline void fill(uint64_t* p, size_t len, uint64_t bound, bool maxed, std::mt19937_64& gen)
{
    for( size_t k=0; k<len; k++ ) p[k] = maxed ? bound - 1 : gen() % bound;
}

// (R4-3b: K = 8 for a middle layer, blocks of S = 8; exact = false: an approximate gadget, no derived K_0)
inline ClassCase make_case(bool split, uint64_t Q, size_t M, size_t D, uint64_t A, bool derived, bool maxed, uint64_t seed,
                           size_t Kc = 4, bool exact = true)
{
    ClassCase c;
    c.split = split; c.Q = Q; c.M = M; c.D = D; c.A = A; c.derived = derived;
    c.K = Kc; c.S = Kc==8 ? kern::kBlockS8 : kern::kBlockS; c.exact = exact;
    if( (Kc!=4 && (split || Kc!=8)) || (derived && !exact) ) throw std::logic_error("kmt::make_case: no such block shape");
    const size_t K = c.K;
    std::mt19937_64 gen(seed);
    c.src.resize(M*kN);
    c.dig.resize(M*c.nd()*kN + 1);
    c.key1h.assign(K*D*kN, 0);
    c.keym.assign(K*D*kN, 0);
    fill(c.src.data(), M*kN, Q, maxed, gen);
    fill(c.dig.data(), M*c.nd()*kN, A*Q, maxed, gen);
    const size_t v0 = derived ? 1 : 0, vm = split ? 2 : 1;
    for( size_t v=v0; v<K; v++ ) fill(c.key1h.data() + v*D*kN, D*kN, Q, maxed, gen);
    for( size_t v=vm; v<K; v++ ) fill(c.keym.data() + v*D*kN, D*kN, Q, maxed, gen);
    if( split ) {
        c.mp.resize(M*kN);
        c.mn.resize(M*kN);
        fill(c.mp.data(), M*kN, Q, maxed, gen);
        fill(c.mn.data(), M*kN, Q, maxed, gen);
    }
    // panels: one-hot keys v0..K-1, merged keys vm..K-1 (KeyPanel::pack checks every word < Q)
    std::vector<const uint64_t*> r1, rm;
    for( size_t v=v0; v<K; v++ ) for( size_t d=0; d<D; d++ ) r1.push_back(c.key1h.data() + (v*D + d)*kN);
    for( size_t v=vm; v<K; v++ ) for( size_t d=0; d<D; d++ ) rm.push_back(c.keym.data() + (v*D + d)*kN);
    c.p1.pack(r1.data(), K - v0, D, Q);
    c.pm.pack(rm.data(), K - vm, D, Q);
    kern::BlockShape sh;
    sh.kind = kern::BlockKind::SCATTER; sh.K = K; sh.D = D; sh.A = A; sh.derived = derived;
    c.kc = (!split && derived) ? kern::block_kc(Q, sh) : 0;
    // the reference: term by term
    auto opnd = [&](size_t s, size_t d, size_t k) { return c.opnd(s, d)[k]; };
    c.cp.assign(M*K*kN, 0);
    c.cw.assign(M*K*kN, 0);
    for( size_t s=0; s<M; s++ ) {
        for( size_t k=0; k<kN; k++ ) {
            uint64_t sum = 0;
            for( size_t v=v0; v<K; v++ ) {
                uint64_t p = 0;
                for( size_t d=0; d<D; d++ ) p = (p + mm(opnd(s, d, k), c.key1h[(v*D + d)*kN + k], Q)) % Q;
                c.cp[(s*K + v)*kN + k] = p;
                sum = (sum + p) % Q;
            }
            // derived: <g^-1(c), K_0> = c - sum_{v>=1} <g^-1(c), K_v> (exact gadget; c = row 0)
            if( derived ) c.cp[(s*K)*kN + k] = (c.row0(s)[k] % Q + Q - sum) % Q;
        }
        // the sources whose pairs wrap: s >= M - (U-1); merged keys times aut(a_s), aut(x)[k] = x[N-1-k]
        const size_t U = c.U();
        if( s + (U - 1)>=M ) {
            for( size_t v=vm; v<K; v++ ) {
                const size_t u = split ? v/2 : v;
                if( s + u<M ) continue;
                for( size_t k=0; k<kN; k++ ) {
                    uint64_t p = 0;
                    for( size_t d=0; d<D; d++ ) p = (p + mm(opnd(s, d, kN - 1 - k), c.keym[(v*D + d)*kN + k], Q)) % Q;
                    c.cw[(s*K + v)*kN + k] = p;
                }
            }
        }
    }
    return c;
}

struct RunStats {
    size_t runs = 0, blocks = 0, bad_out = 0, bad_part = 0, over = 0;
    size_t clobbered = 0;          // test-buffer words outside the rows that lost their canary (stores past or before a row)
    uint64_t max_unreduced = 0;
    std::string first_bad;
    void bad(const std::string& w) { if( first_bad.empty() ) first_bad = w; }
};

// R4-3b: the one row a run_class call places one word past a 64-byte boundary (all other rows aligned), so that
// an entry must notice it and run its unaligned body: kOddOperand the last digit row of the last source of every
// block (an exact gadget with D = 1 has none), kOddOut the class row of the last source of every block (its
// output; an exact gadget's operand row 0 too), kOddCarry carry and tail row R-1 of every piece, kOddHead head
// row R-1, kOddCopy row-0 copy R-1 (exact gadgets), kOddMerged the merged panel (4 bytes past its boundary)
enum OddRow : int { kOddNone = 0, kOddOperand, kOddOut, kOddCarry, kOddHead, kOddCopy, kOddMerged };
inline const char* odd_name(int o)
{
    switch( o ) {
        case kOddOperand: return "one unaligned operand row";
        case kOddOut:     return "one unaligned output row";
        case kOddCarry:   return "one unaligned carry / tail row";
        case kOddHead:    return "one unaligned head row";
        case kOddCopy:    return "one unaligned row-0 copy";
        case kOddMerged:  return "unaligned merged panel";
        default:          return "aligned";
    }
}

// Runs one class with the block set's entries: cuts = the piece boundaries 0 = c_0 < c_1 < ... = M (one
// piece: a whole class), as the threads' planner cuts a class (pieces of a multiple of S sources). The
// class rows are updated in place; split pieces leave head and tail rows that the fix-up adds
// (u128, then mod Q, as p2_fixup's reduce(head + tail)) after every piece ran. Every unreduced row a
// block leaves (head, tail, carry) is checked against the reference partial sum mod Q and the bound.
// generic: the table's runtime-D entry (kDGeneric) instead of D's own. head_inplace: a whole class's
// LAST block completes its head in place (head_out = head), the test then copies it to rows 0..R-1.
// R4-3b: c.K = 8 (K slot 1, S = 8) and approximate cases (exactness index 1: the operand rows are the digit
// rows only, the class rows are only written, row0 is null); odd: one unaligned row (OddRow). After the run,
// the arena's words outside the rows must still hold kCanary (st.clobbered).
inline void run_class(const kern::BlockSet& bs, const kern::RedData& rd, const ClassCase& c, const std::vector<size_t>& cuts,
                      bool unaligned, bool unaligned_panel, bool generic, bool head_inplace, uint64_t bound, RunStats& st,
                      const std::string& label, int odd = kOddNone)
{
    // every line printed so far reaches a redirected log before a block runs (stdout is block-buffered in a file:
    // a block that faults would otherwise take the last check lines with it)
    std::fflush(stdout);
    const size_t M = c.M, D = c.D, R = c.R(), S = c.S, nd = c.nd(), d0 = c.d0();
    const size_t P = cuts.size() - 1;
    const bool whole = P==1;
    Arena ar(M + M*nd + P*4*R + 2*S + 8, unaligned);
    std::vector<uint64_t*> acc(M), dig(M*nd + 1);
    for( size_t s=0; s<M; s++ ) { acc[s] = ar.row(odd==kOddOut && s % S==S - 1); std::memcpy(acc[s], c.row0(s), kN*8); }
    for( size_t s=0; s<M; s++ ) {
        for( size_t j=0; j<nd; j++ ) {
            dig[s*nd + j] = ar.row(odd==kOddOperand && s % S==S - 1 && j + 1==nd);
            std::memcpy(dig[s*nd + j], c.digit(s, j + d0), kN*8);
        }
    }
    std::vector<std::vector<uint64_t*>> head(P), tail(P), carry(P), copy(P);
    for( size_t p=0; p<P; p++ ) {
        for( size_t u=0; u<R; u++ ) {
            const bool lastrow = u + 1==R;
            head[p].push_back(ar.row(odd==kOddHead && lastrow));
            tail[p].push_back(ar.row(odd==kOddCarry && lastrow));
            carry[p].push_back(ar.row(odd==kOddCarry && lastrow));
            copy[p].push_back(ar.row(odd==kOddCopy && lastrow));
        }
    }
    // the panels as the block reads them: the KeyPanel's (64-byte aligned), or copies 4 bytes past it (the copy's
    // other words: kCanary's low half)
    intel::hexl::AlignedVector64<uint32_t> pb1, pbm;
    const uint32_t* pan1 = c.p1.data();
    const uint32_t* panm = c.pm.data();
    if( unaligned_panel ) {
        pb1.assign(c.p1.bytes()/4 + 16, static_cast<uint32_t>(kCanary));
        std::memcpy(pb1.data() + 1, c.p1.data(), c.p1.bytes());
        pan1 = pb1.data() + 1;
    }
    if( unaligned_panel || odd==kOddMerged ) {
        pbm.assign(c.pm.bytes()/4 + 16, static_cast<uint32_t>(kCanary));
        std::memcpy(pbm.data() + 1, c.pm.data(), c.pm.bytes());
        panm = pbm.data() + 1;
    }
    auto bad_row = [&](const uint64_t* row, size_t t, size_t lo, size_t hi, const char* what) {
        for( size_t k=0; k<kN; k++ ) {
            st.max_unreduced = std::max(st.max_unreduced, row[k]);
            if( row[k]>=bound ) { st.over++; st.bad(label + ": " + what + " row above the bound"); return; }
            if( row[k] % c.Q!=c.partial(t, lo, hi, k) ) { st.bad_part++; st.bad(label + ": " + what + " row not the partial sum mod Q"); return; }
        }
    };
    const uint64_t* a[kern::kBlockS8*kern::kMaxGenericD];
    uint64_t* outs[kern::kBlockS8];
    // the table slot of the case: K slot (K = 4: 0, K = 8: 1) and exactness (exact 0, approximate 1)
    const unsigned kslot = c.K==8 ? 1 : 0, exs = c.exact ? 0 : 1;
    for( size_t p=0; p<P; p++ ) {
        const size_t i0 = cuts[p], i1 = cuts[p+1];
        const size_t nb = (i1 - i0)/S;
        for( size_t b=0; b<nb; b++ ) {
            const size_t j0 = i0 + b*S;
            const bool first = b==0, lastb = b + 1==nb;
            unsigned mode = first ? kern::FIRST : 0u;
            if( lastb && i1==M ) mode |= whole ? kern::LAST : kern::LAST_TAIL;
            else                 mode |= kern::MIDDLE;
            for( size_t s=0; s<S; s++ ) {
                for( size_t d=0; d<D; d++ ) a[s*D + d] = d<d0 ? acc[j0 + s] : dig[(j0 + s)*nd + d - d0];
                outs[s] = acc[j0 + s];
            }
            uint64_t* hout[8];
            for( size_t u=0; u<R; u++ ) hout[u] = head_inplace ? head[p][u] : acc[u];
            // a split piece that ends inside the class: its last block's carry-out is its tail
            uint64_t* const* cout = (lastb && i1<M) ? tail[p].data() : carry[p].data();
            const unsigned slot = generic ? kern::kDGeneric : kern::d_slot(D);
            const int der = c.derived ? 1 : 0, pa = static_cast<int>(kern::KeyAccess::PanelU32);
            if( !c.split ) {
                kern::ScatterArgs A{};
                A.a = a; A.panel = pan1; A.merged = panm; A.row0 = c.exact ? copy[p].data() : nullptr; A.outs = outs;
                A.carry_in = carry[p].data(); A.carry_out = cout; A.head = head[p].data(); A.head_out = hout; A.tail = tail[p].data();
                A.kc = c.kc; A.D = static_cast<uint32_t>(D);
                kern::ScatterFn f = bs.scatter[kslot][exs][pa][der][kern::mode_index(mode)][slot];
                if( !f ) { st.bad_out++; st.bad(label + ": no entry for " + kern::mode_name(mode)); return; }
                f(&A, &rd);
            } else {
                kern::SplitArgs A{};
                const uint64_t* mps[kern::kBlockS8];
                const uint64_t* mns[kern::kBlockS8];
                for( size_t s=0; s<S; s++ ) { mps[s] = c.mp.data() + (j0 + s)*kN; mns[s] = c.mn.data() + (j0 + s)*kN; }
                // layer 0's monomial rows live in the workspace: copy them into the arena (aligned or not)
                uint64_t* mrow[2*kern::kBlockS8];
                for( size_t s=0; s<S; s++ ) {
                    mrow[2*s] = ar.row(); std::memcpy(mrow[2*s], mps[s], kN*8); mps[s] = mrow[2*s];
                    mrow[2*s + 1] = ar.row(); std::memcpy(mrow[2*s + 1], mns[s], kN*8); mns[s] = mrow[2*s + 1];
                }
                A.a = a; A.panel = pan1; A.merged = panm; A.mono_pos = mps; A.mono_neg = mns; A.row0 = c.exact ? copy[p].data() : nullptr;
                A.outs = outs; A.carry_in = carry[p].data(); A.carry_out = cout; A.head = head[p].data(); A.head_out = hout;
                A.tail = tail[p].data(); A.D = static_cast<uint32_t>(D);
                kern::SplitFn f = bs.split[kslot][exs][pa][der][kern::mode_index(mode)][slot];
                if( !f ) { st.bad_out++; st.bad(label + ": no entry for " + kern::mode_name(mode)); return; }
                f(&A, &rd);
                ar.next -= 2*S*(kN + 8);   // the monomial rows are scratch
            }
            st.blocks++;
            // the unreduced rows this block left
            if( first && !(mode & kern::LAST) ) {
                for( size_t u=0; u<R; u++ ) bad_row(head[p][u], i0 + u, i0, j0 + S, "head");
            }
            if( (mode & kern::MIDDLE) && !(lastb && i1<M) ) {
                for( size_t u=0; u<R; u++ ) bad_row(carry[p][u], j0 + S + u, i0, j0 + S, "carry");
            }
        }
        if( !whole ) {
            for( size_t u=0; u<R; u++ ) bad_row(tail[p][u], i1<M ? i1 + u : u, i0, i1, "tail");
        } else if( head_inplace && R ) {
            for( size_t u=0; u<R; u++ ) std::memcpy(acc[u], head[p][u], kN*8);
        }
    }
    // the seam fix-ups: rows i0..i0+R-1 of every split piece = (head + its predecessor's tail) mod Q,
    // the sum below 2^62 (p2_fixup reduces it with helper::LazyReducer)
    if( !whole ) {
        for( size_t p=0; p<P; p++ ) {
            const size_t q = p ? p - 1 : P - 1;
            for( size_t u=0; u<R; u++ ) {
                for( size_t k=0; k<kN; k++ ) {
                    const u128 h = head[p][u][k], t = tail[q][u][k];
                    if( h + t>=(u128(1) << 62) ) { st.over++; st.bad(label + ": head + tail >= 2^62"); }
                    acc[cuts[p] + u][k] = static_cast<uint64_t>((h + t) % c.Q);
                }
            }
        }
    }
    for( size_t t=0; t<M; t++ ) {
        for( size_t k=0; k<kN; k++ ) {
            if( acc[t][k]!=c.partial(t, 0, M, k) ) { st.bad_out++; st.bad(label + ": output " + std::to_string(t) + " differs"); break; }
        }
    }
    if( const size_t cl = ar.clobbered() ) { st.clobbered += cl; st.bad(label + ": " + std::to_string(cl) + " words outside the rows written"); }
    st.runs++;
}

// the bound of the unreduced rows of a class case: the plan's output bound (Kernels.h block_verdicts); R4-3b:
// an approximate case's scatter output sums D digit products per source, computed here (the stored scatter
// bound of Bounds.h for exact cases, as before)
inline uint64_t case_bound(const ClassCase& c)
{
    namespace kb = kern::bounds;
    const u128 dig = (u128(c.A)*c.Q - 1)*(c.Q - 1);
    const u128 b = c.split ? kb::split_out_sum(c.K, c.Q) + 1
                 : c.derived ? kb::scatter_derived_sum(c.K, c.Q, c.D, c.A, c.kc) + 1
                 : !c.exact ? u128(c.K)*c.D*dig + 1
                            : kb::scatter_sum(c.K, c.Q, c.D, c.A) + 1;
    return b>~uint64_t(0) ? ~uint64_t(0) : static_cast<uint64_t>(b);
}

// one single-block case: S sources of D rows, one key (RowsU64 rows, read unaligned like a Poly's), the
// extra term, the aliasing of the outputs; the reference out[s] = extra + sum_d a[s][d] key[d] mod Q;
// the arena's words outside the rows still hold kCanary afterwards (st.clobbered)
inline void run_single(const kern::BlockSet& bs, const kern::RedData& rd, uint64_t Q, size_t S, size_t D, uint64_t A,
                       kern::SingleExtra ex, int alias, bool unaligned, bool maxed, uint64_t seed, RunStats& st, const std::string& label)
{
    std::fflush(stdout);   // as run_class: the lines printed so far reach a redirected log before the block runs
    std::mt19937_64 gen(seed);
    Arena ar(S*D + 4*S + 4, unaligned);
    std::vector<uint64_t*> a(S*D), add(S), mx(S), my(S), outs(S);
    for( size_t s=0; s<S; s++ ) {
        for( size_t d=0; d<D; d++ ) { a[s*D + d] = ar.row(); fill(a[s*D + d], kN, d ? A*Q : Q, maxed, gen); }
        add[s] = ar.row(); fill(add[s], kN, Q, maxed, gen);
        mx[s] = ar.row(); fill(mx[s], kN, Q, maxed, gen);
        my[s] = ar.row(); fill(my[s], kN, Q, maxed, gen);
    }
    // the key: D rows of a std::vector, 8 bytes past a 64-byte boundary (as a Poly's rows may be; the words between
    // them: kCanary)
    std::vector<uint64_t> kbuf(D*(kN + 8) + 16, kCanary);
    std::vector<const uint64_t*> key(D);
    for( size_t d=0; d<D; d++ ) {
        uint64_t* r = kbuf.data() + d*(kN + 8);
        while( (reinterpret_cast<uintptr_t>(r) & 63)!=8 ) r++;
        fill(r, kN, Q, maxed, gen);
        key[d] = r;
    }
    // the reference, from the inputs before any store
    std::vector<uint64_t> ref(S*kN);
    for( size_t s=0; s<S; s++ ) {
        for( size_t k=0; k<kN; k++ ) {
            uint64_t r = ex==kern::SingleExtra::ADD ? add[s][k] % Q : ex==kern::SingleExtra::MUL ? mm(mx[s][k], my[s][k], Q) : 0;
            for( size_t d=0; d<D; d++ ) r = (r + mm(a[s*D + d][k], key[d][k], Q)) % Q;
            ref[s*kN + k] = r;
        }
    }
    // alias 0: separate output rows; 1: in place over row 0; 2: over the extra term's row (none: row 0);
    // 3: over the next source's extra-term row (none: its row 0): every load of a slot vector comes first
    for( size_t s=0; s<S; s++ ) {
        uint64_t* own = ex==kern::SingleExtra::ADD ? add[s] : ex==kern::SingleExtra::MUL ? mx[s] : a[s*D];
        const size_t n1 = (s + 1) % S;
        uint64_t* next = ex==kern::SingleExtra::ADD ? add[n1] : ex==kern::SingleExtra::MUL ? mx[n1] : a[n1*D];
        outs[s] = alias==0 ? ar.row() : alias==1 ? a[s*D] : alias==2 ? own : next;
    }
    kern::SingleArgs Ar{};
    std::vector<const uint64_t*> ca(a.begin(), a.end()), cadd(add.begin(), add.end()), cmx(mx.begin(), mx.end()), cmy(my.begin(), my.end());
    Ar.a = ca.data(); Ar.keys = key.data(); Ar.add = cadd.data(); Ar.mul_x = cmx.data(); Ar.mul_y = cmy.data(); Ar.outs = outs.data();
    Ar.D = static_cast<uint32_t>(D); Ar.S = static_cast<uint32_t>(S);
    kern::SingleFn f = kern::single_fn(bs, kern::KeyAccess::RowsU64, ex, S, D);
    f(&Ar, &rd);
    st.blocks++;
    st.runs++;
    for( size_t s=0; s<S; s++ ) {
        if( std::memcmp(outs[s], ref.data() + s*kN, kN*8)!=0 ) { st.bad_out++; st.bad(label); break; }
    }
    if( const size_t cl = ar.clobbered() ) { st.clobbered += cl; st.bad(label + ": " + std::to_string(cl) + " words outside the rows written"); }
}

// the largest Q with pred(Q) (pred holds at lo, fails at hi), by bisection
template <class F>
inline uint64_t boundary(uint64_t lo, uint64_t hi, F&& pred)
{
    while( hi - lo>1 ) { const uint64_t m = lo + (hi - lo)/2; (pred(m) ? lo : hi) = m; }
    return lo;
}

}  // namespace kmt

// T3 [kern-mac]: every block of the table against the term-by-term reference, for every block set the
// hardware runs; the panels, the entries and the bounds the plan checks
inline void test_kern_mac()
{
    const kern::Caps caps = kern::detect();
    const std::vector<kmt::MacSet> sets = kmt::mac_sets(caps);
    std::string names;
    for( const auto& m : sets ) names += (names.empty() ? "" : ", ") + m.label + " (" + m.set->name + ")";
    printf("  [kern-mac] blocks of the MAC: %s\n", names.c_str());
    namespace kb = kern::bounds;
    using u128 = unsigned __int128;
    const size_t kN = kern::kNttN;

    // the table: every K = 4 PanelU32 scatter / split entry of an exact gadget and every RowsU64 single entry is there,
    // the other key accesses are null; R4-3b: K slot 1 (K = 8) holds the stored scatter entries of exact and approximate
    // gadgets, the approximate K = 4 slot the stored scatter and split entries; derived K_0 at K = 8 or with an
    // approximate gadget, and the K = 8 split, are null; in the Stack A slots the D slots other than 3 and 4 hold the
    // runtime-D entry (the generic slot's); the dispatcher's lookups refuse shapes outside the table
    {
        bool ok = !sets.empty();
        size_t entries = 0, stacka = 0;
        std::string why;
        auto need = [&](bool c, const std::string& w) { if( !c && why.empty() ) why = w; ok &= c; };
        for( const auto& m : sets ) {
            const kern::BlockSet& b = *m.set;
            const int P = static_cast<int>(kern::KeyAccess::PanelU32), R = static_cast<int>(kern::KeyAccess::RowsU64);
            for( int der=0; der<2; der++ ) for( unsigned mi=0; mi<kern::kBlockModes; mi++ ) for( unsigned ds=0; ds<kern::kDSlots; ds++ ) {
                ok &= b.scatter[0][0][P][der][mi][ds]!=nullptr && b.split[0][0][P][der][mi][ds]!=nullptr;
                ok &= b.scatter[0][0][R][der][mi][ds]==nullptr && b.split[0][0][R][der][mi][ds]==nullptr;
                entries += 2;
                // R4-3b: (K slot, exactness) = (0, approximate), (1, exact), (1, approximate)
                for( unsigned ks=0; ks<kern::kKSlots; ks++ ) for( unsigned ex=0; ex<kern::kExactSlots; ex++ ) {
                    if( ks==0 && ex==0 ) continue;
                    const bool sc = der==0, sp = der==0 && ks==0;   // stored only; no K = 8 split
                    need((b.scatter[ks][ex][P][der][mi][ds]!=nullptr)==sc, m.label + " scatter[" + std::to_string(ks) + "][" + std::to_string(ex)
                         + "][P][" + std::to_string(der) + "]");
                    need((b.split[ks][ex][P][der][mi][ds]!=nullptr)==sp, m.label + " split[" + std::to_string(ks) + "][" + std::to_string(ex)
                         + "][P][" + std::to_string(der) + "]");
                    need(b.scatter[ks][ex][R][der][mi][ds]==nullptr && b.split[ks][ex][R][der][mi][ds]==nullptr, m.label + " RowsU64 entries");
                    stacka += (sc ? 1 : 0) + (sp ? 1 : 0);
                    // the own-D rule: D = 3, 4 their own entry, every other D slot the generic slot's entry
                    if( sc ) {
                        const kern::ScatterFn g = b.scatter[ks][ex][P][0][mi][kern::kDGeneric];
                        const unsigned D = ds<kern::kDGeneric ? kern::kMinD + ds : 0;
                        need((b.scatter[ks][ex][P][0][mi][ds]==g)==(D!=3 && D!=4), m.label + " scatter D slot rule, D=" + std::to_string(D));
                    }
                    if( sp ) {
                        const kern::SplitFn g = b.split[ks][ex][P][0][mi][kern::kDGeneric];
                        const unsigned D = ds<kern::kDGeneric ? kern::kMinD + ds : 0;
                        need((b.split[ks][ex][P][0][mi][ds]==g)==(D!=3 && D!=4), m.label + " split D slot rule, D=" + std::to_string(D));
                    }
                }
            }
            for( unsigned e=0; e<kern::kSingleExtras; e++ ) for( unsigned s=0; s<kern::kMaxBlockS; s++ ) for( unsigned ds=0; ds<kern::kDSlots; ds++ ) {
                ok &= b.single[R][e][s][ds]!=nullptr && b.single[P][e][s][ds]==nullptr;
                entries++;
            }
            ok &= b.sum_bits==(b.arith==kern::MacArith::SCALAR || std::string(b.name).find("DoubleMullo")!=std::string::npos ? 62u : 63u);
            ok &= throws_with([&] { kern::scatter_fn(b, 16, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 4); }, "K = 16")
               && throws_with([&] { kern::split_fn(b, 2, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 4); }, "K = 2")
               && throws_with([&] { kern::scatter_fn(b, 4, kern::KeyAccess::RowsU64, false, kern::MIDDLE, 4); }, "not instantiated")
               && throws_with([&] { kern::scatter_fn(b, 4, kern::KeyAccess::PanelU32, false, kern::LAST | kern::MIDDLE, 4); }, "block mode")
               && throws_with([&] { kern::split_fn(b, 4, kern::KeyAccess::PanelU32, true, kern::FIRST, 4); }, "block mode")
               && throws_with([&] { kern::scatter_fn(b, 4, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 0); }, "D = 0")
               && throws_with([&] { kern::scatter_fn(b, 4, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 17); }, "D = 17")
               && throws_with([&] { kern::single_fn(b, kern::KeyAccess::RowsU64, kern::SingleExtra::ADD, 5, 4); }, "S = 5")
               && throws_with([&] { kern::single_fn(b, kern::KeyAccess::PanelU32, kern::SingleExtra::ADD, 4, 4); }, "not instantiated");
            ok &= kern::scatter_fn(b, 4, kern::KeyAccess::PanelU32, true, kern::FIRST | kern::LAST_TAIL, 9)==b.scatter[0][0][P][1][5][kern::kDGeneric]
               && kern::single_fn(b, kern::KeyAccess::RowsU64, kern::SingleExtra::MUL, 3, 5)==b.single[R][2][2][3];
            // R4-3b lookups: K = 8 -> K slot 1, exact = false -> the approximate entries; the null entries are refused
            need(kern::scatter_fn(b, 8, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 4)==b.scatter[1][0][P][0][0][kern::d_slot(4)]
                 && kern::scatter_fn(b, 8, kern::KeyAccess::PanelU32, false, kern::FIRST | kern::LAST, 3, false)==b.scatter[1][1][P][0][3][kern::d_slot(3)]
                 && kern::scatter_fn(b, 4, kern::KeyAccess::PanelU32, false, kern::LAST_TAIL, 9, false)==b.scatter[0][1][P][0][4][kern::kDGeneric]
                 && kern::split_fn(b, 4, kern::KeyAccess::PanelU32, false, kern::FIRST | kern::MIDDLE, 4, false)==b.split[0][1][P][0][1][kern::d_slot(4)]
                 && kern::scatter_fn(b, 4, kern::KeyAccess::PanelU32, true, kern::MIDDLE, 4)==b.scatter[0][0][P][1][0][kern::d_slot(4)],
                 m.label + " R4-3b lookups");
            need(throws_with([&] { kern::scatter_fn(b, 8, kern::KeyAccess::PanelU32, true, kern::MIDDLE, 4); }, "K=8 exact PanelU32 derived MIDDLE scatter block in the table (not instantiated)")
                 && throws_with([&] { kern::scatter_fn(b, 4, kern::KeyAccess::PanelU32, true, kern::MIDDLE, 4, false); }, "K=4 approximate PanelU32 derived MIDDLE scatter block in the table (not instantiated)")
                 && throws_with([&] { kern::split_fn(b, 4, kern::KeyAccess::PanelU32, true, kern::LAST, 3, false); }, "not instantiated")
                 && throws_with([&] { kern::split_fn(b, 8, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 4); }, "K=8 exact PanelU32 stored MIDDLE split block in the table (not instantiated)")
                 && throws_with([&] { kern::split_fn(b, 8, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 4, false); }, "not instantiated")
                 && throws_with([&] { kern::scatter_fn(b, 8, kern::KeyAccess::RowsU64, false, kern::MIDDLE, 4, false); }, "not instantiated")
                 && throws_with([&] { kern::scatter_fn(b, 8, kern::KeyAccess::PanelU32, false, kern::MIDDLE, 17, false); }, "D = 17"),
                 m.label + " R4-3b refusals");
        }
        ok &= kern::mode_index(kern::MIDDLE)==0 && kern::mode_index(kern::FIRST | kern::MIDDLE)==1 && kern::mode_index(kern::LAST)==2
           && kern::mode_index(kern::FIRST | kern::LAST)==3 && kern::mode_index(kern::LAST_TAIL)==4 && kern::mode_index(kern::FIRST | kern::LAST_TAIL)==5
           && kern::d_slot(1)==kern::kDGeneric && kern::d_slot(2)==0 && kern::d_slot(8)==6 && kern::d_slot(9)==kern::kDGeneric
           && kern::kKSlots==2 && kern::kExactSlots==2 && kern::kBlockS==4 && kern::kBlockS8==8;
        check(ok, ("block tables: " + std::to_string(entries) + " entries of S3b's (K=4 exact PanelU32 scatter/split, RowsU64 single) and "
                   + std::to_string(stacka) + " of R4-3b's (K=8 exact and approximate scatter, K=4 approximate scatter/split; stored K_0) in "
                   + std::to_string(sets.size()) + " block sets; derived K_0 at K=8 or approximate, the K=8 split and the other key accesses "
                   "null; own entries at D=3, 4 only in the R4-3b slots; the lookups refuse K=16, K=2, null entries, invalid modes, D outside "
                   "1..16, S outside 1..4" + (why.empty() ? "" : "; FIRST FAILURE: " + why)).c_str());
    }

    // KeyPanel::pack: the layout [g][v][d][8 lanes], 64-byte aligned; a word >= Q is refused and leaves the panel as it was
    {
        const uint64_t Qp = 25417729;
        std::mt19937_64 gen(0x50414e45);
        const size_t nk = 3, D = 5;
        std::vector<uint64_t> rows(nk*D*kN);
        for( auto& x : rows ) x = gen() % Qp;
        std::vector<const uint64_t*> rp;
        for( size_t i=0; i<nk*D; i++ ) rp.push_back(rows.data() + i*kN);
        kern::KeyPanel kp;
        kp.pack(rp.data(), nk, D, Qp);
        bool ok = kp.keys()==nk && kp.D()==D && kp.bytes()==nk*D*kN*4 && (reinterpret_cast<uintptr_t>(kp.data()) & 63)==0;
        for( size_t v=0; v<nk; v++ ) for( size_t d=0; d<D; d++ ) for( size_t k=0; k<kN; k++ ) ok &= kp.at(v, d, k)==rows[(v*D + d)*kN + k];
        for( size_t g=0; g<kN/8; g++ ) for( size_t l=0; l<8; l++ ) ok &= kp.data()[(g*nk*D + 2*D + 4)*8 + l]==rows[(2*D + 4)*kN + 8*g + l];
        rows[(1*D + 2)*kN + 777] = Qp;
        ok &= throws_with([&] { kp.pack(rp.data(), nk, D, Qp); }, "key 1 row 2 slot 777: 25417729 >= Q");
        ok &= kp.keys()==nk && kp.at(1, 2, 777)!=Qp;
        std::vector<const uint64_t*> rn(rp);
        rn[4] = nullptr;
        ok &= throws_with([&] { kp.pack(rn.data(), nk, D, Qp); }, "null");
        check(ok, "KeyPanel::pack: 3 keys x 5 rows into [g][v][d][8 lanes] u32 (64-byte aligned), every word equal; a word >= Q and a "
                  "null row are refused (the panel unchanged)");
    }

    // the bounds the plan checks (Kernels.h block_verdicts), each at its boundary and one step past it,
    // in independent u128 arithmetic: IFMA52 A Q^2 < 2^52 (A = 1, 2, 4, 21: 2^26 for canonical rows), U32
    // operands A Q <= 2^32, the scatter output sum against 2^62 (DoubleMullo, scalar) and 2^63 (Split52),
    // the seam fix-up against 2^62, the derived constant, split and single sums
    {
        bool ok = true;
        std::string seen;
        const u128 p52 = u128(1) << 52, p62 = u128(1) << 62, p63 = u128(1) << 63;
        auto refused = [&](kern::MacArith a, unsigned bits, uint64_t Qx, const kern::BlockShape& b, const char* needle) {
            const std::string r = kern::block_refusal(a, bits, Qx, b);
            return !r.empty() && r.find(needle)!=std::string::npos;
        };
        auto accepted = [&](kern::MacArith a, unsigned bits, uint64_t Qx, const kern::BlockShape& b) { return kern::block_refusal(a, bits, Qx, b).empty(); };
        kern::BlockShape sing;
        sing.kind = kern::BlockKind::SINGLE; sing.K = 1; sing.D = 4; sing.extra = kern::SingleExtra::ADD; sing.seams = false;
        for( uint64_t A : { uint64_t(1), uint64_t(2), uint64_t(4), uint64_t(21) } ) {
            const uint64_t Qb = kmt::boundary(1 << 12, uint64_t(1) << 27, [&](uint64_t x) { return u128(A)*x*x<p52; });
            sing.A = A;
            const bool t = accepted(kern::MacArith::IFMA52, 63, Qb, sing) && refused(kern::MacArith::IFMA52, 63, Qb + 1, sing, "IFMA52 products");
            ok &= t && (A!=1 || Qb==(uint64_t(1) << 26) - 1);
            seen += "IFMA52 A=" + std::to_string(A) + " up to Q=" + std::to_string(Qb) + (t ? "" : " WRONG") + "; ";
        }
        // the operand bound binds before the sums only for wide rows (A = 8, 21; at A = 1 the sums fail first)
        for( uint64_t A : { uint64_t(8), uint64_t(21) } ) {
            const uint64_t Qb = (uint64_t(1) << 32)/A;
            sing.A = A; sing.D = 2;
            const bool t = accepted(kern::MacArith::U32, 63, Qb, sing) && refused(kern::MacArith::U32, 63, Qb + 1, sing, "U32 operands")
                        && accepted(kern::MacArith::SCALAR, 63, Qb, sing) && refused(kern::MacArith::SCALAR, 63, Qb + 1, sing, "SCALAR operands");
            ok &= t && (A!=21 || Qb==204522252);
            seen += "U32 A=" + std::to_string(A) + " up to Q=" + std::to_string(Qb) + (t ? "" : " WRONG") + "; ";
        }
        // scatter K = 4, D = 4, A = 1, stored: 4 ((Q-1)^2 + 3 (Q-1)^2) = 16 (Q-1)^2 against 2^62 and 2^63
        kern::BlockShape sc;
        sc.kind = kern::BlockKind::SCATTER; sc.K = 4; sc.D = 4; sc.A = 1; sc.seams = false;
        auto out16 = [](uint64_t x) { return u128(16)*(x - 1)*(x - 1); };
        const uint64_t Q62 = kmt::boundary(1 << 20, uint64_t(1) << 31, [&](uint64_t x) { return out16(x)<p62; });
        const uint64_t Q63 = kmt::boundary(1 << 20, uint64_t(1) << 31, [&](uint64_t x) { return out16(x)<p63; });
        bool t = accepted(kern::MacArith::U32, 62, Q62, sc) && refused(kern::MacArith::U32, 62, Q62 + 1, sc, "scatter output")
              && accepted(kern::MacArith::U32, 63, Q63, sc) && refused(kern::MacArith::U32, 63, Q63 + 1, sc, "scatter output");
        sc.seams = true;
        t = t && accepted(kern::MacArith::U32, 63, Q62, sc) && refused(kern::MacArith::U32, 63, Q62 + 1, sc, "seam fix-up");
        ok &= t;
        seen += "U32 scatter K=4 D=4 output < 2^62 up to Q=" + std::to_string(Q62) + ", < 2^63 up to " + std::to_string(Q63)
              + ", with seams < 2^62 up to " + std::to_string(Q62) + (t ? "" : " WRONG") + "; ";
        // derived: KC = 3 D A Q^2 (a multiple of Q above the subtrahends), output Q - 1 + KC + 3 src
        sc.derived = true; sc.seams = false; sc.A = 2;
        const uint64_t Qd = kmt::boundary(1 << 20, uint64_t(1) << 31, [&](uint64_t x) {
            const u128 kc = u128(3)*4*2*x*x, src = u128(x - 1)*(x - 1) + u128(3)*(2*u128(x) - 1)*(x - 1);
            return kc<p62 && u128(x - 1) + kc + 3*src<p62; });
        // the subtrahends' bound 3 src = 12 mod Q: the largest multiple of Q below it does not cover them, the next one does
        const u128 need = 3*(u128(Qd - 1)*(Qd - 1) + u128(3)*(2*u128(Qd) - 1)*(Qd - 1)), lo = need/Qd*Qd;
        t = kern::block_kc(Qd, sc)==static_cast<uint64_t>(u128(24)*Qd*Qd) && kb::derived_kc_covers(4, Qd, 4, 2, u128(24)*Qd*Qd)
         && lo<need && !kb::derived_kc_covers(4, Qd, 4, 2, lo) && kb::derived_kc_covers(4, Qd, 4, 2, lo + Qd)
         && !kb::derived_kc_covers(4, Qd, 4, 2, u128(24)*Qd*Qd + 1)
         && accepted(kern::MacArith::U32, 62, Qd, sc) && !accepted(kern::MacArith::U32, 62, Qd + 1, sc);
        ok &= t;
        seen += "derived TWO_Q D=4 KC=24Q^2, output < 2^62 up to Q=" + std::to_string(Qd) + (t ? "" : " WRONG") + "; ";
        // split K = 4: 4 (Q-1)^2 and the P_v of D products; single with an extra product
        kern::BlockShape spl;
        spl.kind = kern::BlockKind::SPLIT; spl.K = 4; spl.D = 2; spl.A = 1; spl.seams = true;
        const uint64_t Qs = kmt::boundary(1 << 20, uint64_t(1) << 32, [&](uint64_t x) { return u128(4)*(x - 1)*(x - 1)<p62; });
        t = accepted(kern::MacArith::U32, 62, Qs, spl) && refused(kern::MacArith::U32, 62, Qs + 1, spl, "split output");
        kern::BlockShape sm = sing;
        sm.A = 1; sm.D = 15; sm.extra = kern::SingleExtra::MUL;
        const uint64_t Qm = kmt::boundary(1 << 20, uint64_t(1) << 32, [&](uint64_t x) { return u128(16)*(x - 1)*(x - 1)<p62; });
        t = t && accepted(kern::MacArith::U32, 62, Qm, sm) && refused(kern::MacArith::U32, 62, Qm + 1, sm, "single output");
        ok &= t;
        seen += "split output 4(Q-1)^2 < 2^62 up to Q=" + std::to_string(Qs) + ", single D=15 + product up to Q=" + std::to_string(Qm) + (t ? "" : " WRONG");
        // the design's examples: VAR8 TWO_Q under IFMA52, RAW refused; VAR4 RAW accepted; 108,986,369 refuses IFMA52, takes U32
        kern::BlockShape v8 = sc;
        v8.derived = false; v8.seams = true; v8.D = 5; v8.A = 2;
        ok &= accepted(kern::MacArith::IFMA52, 63, 25417729, v8);
        v8.A = 21;
        ok &= refused(kern::MacArith::IFMA52, 63, 25417729, v8, "IFMA52 products") && accepted(kern::MacArith::IFMA52, 63, 11778049, v8);
        v8.A = 1;
        ok &= refused(kern::MacArith::IFMA52, 63, 108986369, v8, "IFMA52 products") && accepted(kern::MacArith::U32, 63, 108986369, v8);
        check(ok, ("block bounds at their boundaries (independent u128): " + seen).c_str());
    }

    // R4-3b: the bounds of the Stack A blocks at their boundaries (independent u128): an approximate gadget's rows are
    // all digit rows below A Q (no canonical source row), so a source sums D (A Q - 1)(Q - 1); the products' bound
    // A Q^2 < 2^52 is the same; K = 8 multiplies the scatter sum by 8; derived K_0 is refused for approximate shapes
    {
        bool ok = true;
        std::string seen;
        const u128 p52 = u128(1) << 52, p62 = u128(1) << 62, p63 = u128(1) << 63;
        auto refused = [&](kern::MacArith a, unsigned bits, uint64_t Qx, const kern::BlockShape& b, const char* needle) {
            const std::string r = kern::block_refusal(a, bits, Qx, b);
            return !r.empty() && r.find(needle)!=std::string::npos;
        };
        auto accepted = [&](kern::MacArith a, unsigned bits, uint64_t Qx, const kern::BlockShape& b) { return kern::block_refusal(a, bits, Qx, b).empty(); };
        auto prod = [](uint64_t x, uint64_t A) { return (u128(A)*x - 1)*(x - 1); };
        // IFMA52 products of an approximate K = 8 scatter: A Q^2 < 2^52 for every row (A = 1, 2, 4, 21)
        kern::BlockShape ap;
        ap.kind = kern::BlockKind::SCATTER; ap.K = 8; ap.D = 3; ap.exact = false; ap.seams = true;
        for( uint64_t A : { uint64_t(1), uint64_t(2), uint64_t(4), uint64_t(21) } ) {
            const uint64_t Qb = kmt::boundary(1 << 12, uint64_t(1) << 27, [&](uint64_t x) { return u128(A)*x*x<p52; });
            ap.A = A;
            const bool t = accepted(kern::MacArith::IFMA52, 63, Qb, ap) && refused(kern::MacArith::IFMA52, 63, Qb + 1, ap, "IFMA52 products");
            ok &= t;
            seen += "IFMA52 K=8 approximate A=" + std::to_string(A) + " up to Q=" + std::to_string(Qb) + (t ? "" : " WRONG") + "; ";
        }
        // scatter K = 8, D = 4, A = 2: approximate 8 * 4 (2Q-1)(Q-1) and exact 8 ((Q-1)^2 + 3 (2Q-1)(Q-1)) against 2^62 / 2^63
        // (U32 operands far below 2^32 here); at the approximate boundary + 1 the exact shape still holds (a smaller sum)
        for( bool seams : { false, true } ) for( unsigned bits : { 62u, 63u } ) {
            if( seams && bits==62 ) continue;
            const unsigned lim = seams ? 62 : bits;
            const u128 pl = u128(1) << lim;
            kern::BlockShape a8 = ap, e8 = ap;
            a8.D = e8.D = 4; a8.A = e8.A = 2; a8.seams = e8.seams = seams; e8.exact = true;
            const uint64_t Qa = kmt::boundary(1 << 20, uint64_t(1) << 31, [&](uint64_t x) { return u128(8)*4*prod(x, 2)<pl; });
            const uint64_t Qe = kmt::boundary(1 << 20, uint64_t(1) << 31, [&](uint64_t x) { return u128(8)*(prod(x, 1) + 3*prod(x, 2))<pl; });
            const char* what = seams ? "seam fix-up" : "scatter output, approximate gadget";
            const bool t = accepted(kern::MacArith::U32, bits, Qa, a8) && refused(kern::MacArith::U32, bits, Qa + 1, a8, what)
                        && accepted(kern::MacArith::U32, bits, Qa + 1, e8) && Qe>Qa
                        && accepted(kern::MacArith::U32, bits, Qe, e8) && refused(kern::MacArith::U32, bits, Qe + 1, e8, seams ? "seam fix-up" : "scatter output");
            ok &= t;
            seen += std::string("U32 K=8 D=4 A=2 ") + (seams ? "with seams < 2^62" : bits==62 ? "< 2^62" : "< 2^63") + ": approximate up to Q="
                  + std::to_string(Qa) + ", exact up to Q=" + std::to_string(Qe) + (t ? "" : " WRONG") + "; ";
        }
        // K = 4 approximate scatter D = 5, A = 4 against 2^62: 4 * 5 (4Q-1)(Q-1)
        {
            kern::BlockShape a4 = ap;
            a4.K = 4; a4.D = 5; a4.A = 4; a4.seams = false;
            const uint64_t Qa = kmt::boundary(1 << 20, uint64_t(1) << 31, [&](uint64_t x) { return u128(4)*5*prod(x, 4)<p62; });
            const bool t = accepted(kern::MacArith::SCALAR, 62, Qa, a4) && refused(kern::MacArith::SCALAR, 62, Qa + 1, a4, "scatter output, approximate");
            ok &= t;
            seen += "SCALAR K=4 approximate D=5 A=4 up to Q=" + std::to_string(Qa) + (t ? "" : " WRONG") + "; ";
        }
        // split K = 4 approximate, D = 4, A = 2, no seams: P_v = 4 (2Q-1)(Q-1) binds (the output 4 (Q-1)^2 is half of it); the
        // exact P_v = (Q-1)^2 + 3 (2Q-1)(Q-1) is smaller and still holds one step past the approximate boundary
        {
            kern::BlockShape sp;
            sp.kind = kern::BlockKind::SPLIT; sp.K = 4; sp.D = 4; sp.A = 2; sp.exact = false; sp.seams = false;
            kern::BlockShape se = sp;
            se.exact = true;
            const uint64_t Qa = kmt::boundary(1 << 20, uint64_t(1) << 31, [&](uint64_t x) { return u128(4)*prod(x, 2)<p63; });
            const bool t = accepted(kern::MacArith::U32, 63, Qa, sp) && refused(kern::MacArith::U32, 63, Qa + 1, sp, "split P_v, approximate gadget")
                        && accepted(kern::MacArith::U32, 63, Qa + 1, se) && u128(4)*Qa*Qa<p63;
            ok &= t;
            seen += "split K=4 approximate D=4 A=2 P_v < 2^63 up to Q=" + std::to_string(Qa) + (t ? "" : " WRONG") + "; ";
        }
        // derived K_0 refused for approximate shapes (scatter and split), at a Q where every sum holds; KC 0 for them
        {
            kern::BlockShape ds = ap, dsp;
            ds.K = 4; ds.D = 4; ds.A = 1; ds.derived = true;
            dsp.kind = kern::BlockKind::SPLIT; dsp.K = 4; dsp.D = 4; dsp.A = 1; dsp.derived = true; dsp.exact = false;
            kern::BlockShape de = ds;
            de.exact = true;
            const bool t = refused(kern::MacArith::IFMA52, 63, 925697, ds, "derived K_0") && refused(kern::MacArith::IFMA52, 63, 925697, dsp, "derived K_0")
                        && accepted(kern::MacArith::IFMA52, 63, 925697, de) && kern::block_kc(925697, ds)==0 && kern::block_kc(925697, de)!=0;
            ok &= t;
            seen += std::string("derived K_0 refused for approximate scatter and split") + (t ? "" : " WRONG") + "; ";
        }
        // S4_spec 3.N's examples: VAR8 TWO_Q (A = 2) under IFMA52: 2 Q^2 = 1.29e15 < 2^52; K = 8, D = 4: 8 * 4 * 2 Q^2 = 4.1e16 < 2^62
        {
            kern::BlockShape v8 = ap;
            v8.D = 4; v8.A = 2;
            const bool t = accepted(kern::MacArith::IFMA52, 63, 25417729, v8) && u128(2)*25417729*25417729<p52
                        && u128(8)*4*2*u128(25417729)*25417729<p62;
            v8.A = 21;
            ok &= t && refused(kern::MacArith::IFMA52, 63, 25417729, v8, "IFMA52 products");
            seen += std::string("VAR8 K=8 approximate D=4: TWO_Q accepted, RAW(21) refused") + (t ? "" : " WRONG");
        }
        check(ok, ("R4-3b block bounds at their boundaries (independent u128): " + seen).c_str());
    }

    // the blocks against the reference
    std::vector<uint64_t> Qs = { 925697, 5308417, 11778049, 25417729, 108986369, 203274241 };
    if( N==kN && std::find(Qs.begin(), Qs.end(), Q)==Qs.end() ) Qs.push_back(Q);
    for( uint64_t Qm : Qs ) {
        const kern::RedData rd = kern::make_red_data(Qm);
        std::vector<kmt::RunStats> st(sets.size());
        std::vector<std::string> refusals(sets.size());
        std::vector<std::string> As(sets.size());
        // which A each set takes at Qm (the plan's checks, with the seams of split pieces)
        auto takes = [&](size_t i, kern::BlockKind kind, size_t D, uint64_t A, bool derived) {
            kern::BlockShape b;
            b.kind = kind; b.K = kind==kern::BlockKind::SINGLE ? 1 : 4; b.D = D; b.A = A; b.derived = derived;
            b.extra = kern::SingleExtra::MUL; b.seams = kind!=kern::BlockKind::SINGLE;
            return kern::block_refusal(sets[i].set->arith, sets[i].set->sum_bits, Qm, b);
        };
        uint64_t seed = Qm*0x9E3779B97F4A7C15ULL;
        // class cases: (kind, D, A, derived, maxed, M); the case's data and reference are shared by every set
        struct CaseSpec { bool split; size_t D; uint64_t A; bool derived, maxed; };
        std::vector<CaseSpec> specs;
        // maximal rows (every word Q - 1, every digit word A Q - 1: the worst-case sums) at every D of the table, the generic
        // D = 1 and 9 included (D = 1 has no digit rows: A = 1 only)
        for( bool split : { false, true } ) {
            for( size_t D=1; D<=9; D++ ) for( bool der : { false, true } ) specs.push_back({ split, D, 1, der, false });
            for( uint64_t A : { uint64_t(1), uint64_t(2), uint64_t(4), uint64_t(21) } )
                for( size_t D=(A==1 ? 1 : 2); D<=9; D++ ) for( bool der : { false, true } ) specs.push_back({ split, D, A, der, true });
        }
        size_t cases = 0;
        for( const CaseSpec& sp : specs ) {
            const kern::BlockKind kind = sp.split ? kern::BlockKind::SPLIT : kern::BlockKind::SCATTER;
            // a case only some set takes still runs for those; one no set takes is skipped (its refusal is tested above)
            std::vector<bool> run(sets.size());
            bool any = false;
            for( size_t i=0; i<sets.size(); i++ ) {
                const std::string r = takes(i, kind, sp.D, sp.A, sp.derived);
                run[i] = r.empty();
                any |= run[i];
                if( !run[i] && refusals[i].empty() ) refusals[i] = r;
            }
            if( !any ) continue;
            for( size_t M : { size_t(16), size_t(4) } ) {
                const kmt::ClassCase c = kmt::make_case(sp.split, Qm, M, sp.D, sp.A, sp.derived, sp.maxed, seed++);
                cases++;
                const uint64_t bound = kmt::case_bound(c);
                for( size_t i=0; i<sets.size(); i++ ) {
                    if( !run[i] ) continue;
                    if( As[i].find("A=" + std::to_string(sp.A) + " ")==std::string::npos ) As[i] += "A=" + std::to_string(sp.A) + " ";
                    const std::string lab = sets[i].label + std::string(sp.split ? " split" : " scatter") + " D=" + std::to_string(sp.D)
                                          + " A=" + std::to_string(sp.A) + (sp.derived ? " derived" : " stored") + (sp.maxed ? " max" : "")
                                          + " M=" + std::to_string(M);
                    if( M==4 ) {
                        kmt::run_class(*sets[i].set, rd, c, { 0, 4 }, false, false, false, false, bound, st[i], lab + " FIRST|LAST");
                        continue;
                    }
                    kmt::run_class(*sets[i].set, rd, c, { 0, 16 }, false, false, false, false, bound, st[i], lab + " whole");
                    kmt::run_class(*sets[i].set, rd, c, { 0, 4, 12, 16 }, false, false, false, false, bound, st[i], lab + " pieces 4+8+4");
                    kmt::run_class(*sets[i].set, rd, c, { 0, 8, 16 }, false, false, false, false, bound, st[i], lab + " pieces 8+8");
                    if( sp.A==1 && !sp.maxed && (sp.D==5 || sp.D==9) ) {
                        // unaligned rows and panels (the runtime-D body), the generic entry at a D with its own, the head completed in place
                        kmt::run_class(*sets[i].set, rd, c, { 0, 16 }, true, true, false, false, bound, st[i], lab + " whole, unaligned rows and panels");
                        kmt::run_class(*sets[i].set, rd, c, { 0, 4, 12, 16 }, true, false, false, false, bound, st[i], lab + " pieces, unaligned rows");
                        kmt::run_class(*sets[i].set, rd, c, { 0, 8, 16 }, false, true, false, false, bound, st[i], lab + " pieces, unaligned panels");
                        kmt::run_class(*sets[i].set, rd, c, { 0, 16 }, false, false, true, true, bound, st[i], lab + " whole, generic entry, head in place");
                    }
                }
            }
        }
        // single blocks: S = 1..4, D = 1..9, every extra term and aliasing; maximal rows at every S, D, extra term and A; unaligned rows
        size_t singles = 0;
        for( size_t i=0; i<sets.size(); i++ ) {
            for( size_t S=1; S<=4; S++ ) for( size_t D=1; D<=9; D++ ) {
                for( kern::SingleExtra ex : { kern::SingleExtra::NONE, kern::SingleExtra::ADD, kern::SingleExtra::MUL } ) {
                    if( !takes(i, kern::BlockKind::SINGLE, D, 1, false).empty() ) continue;
                    for( int alias=0; alias<4; alias++ ) {
                        kmt::run_single(*sets[i].set, rd, Qm, S, D, 1, ex, alias, false, false, seed + S*1000 + D*10 + alias, st[i],
                                        sets[i].label + " single S=" + std::to_string(S) + " D=" + std::to_string(D) + " " + kern::name(ex)
                                        + " alias " + std::to_string(alias));
                        singles++;
                    }
                    if( D==4 || D==9 ) {
                        kmt::run_single(*sets[i].set, rd, Qm, S, D, 1, ex, 1, true, false, seed + 77, st[i], sets[i].label + " single unaligned");
                        singles++;
                    }
                }
            }
            for( uint64_t A : { uint64_t(1), uint64_t(2), uint64_t(4), uint64_t(21) } ) for( size_t D=(A==1 ? 1 : 2); D<=9; D++ ) {
                if( !takes(i, kern::BlockKind::SINGLE, D, A, false).empty() ) continue;
                for( size_t S=1; S<=4; S++ ) {
                    for( kern::SingleExtra ex : { kern::SingleExtra::NONE, kern::SingleExtra::ADD, kern::SingleExtra::MUL } ) {
                        kmt::run_single(*sets[i].set, rd, Qm, S, D, A, ex, 2, false, true, seed + A, st[i], sets[i].label + " single max S="
                                        + std::to_string(S) + " D=" + std::to_string(D) + " A=" + std::to_string(A) + " " + kern::name(ex));
                        singles++;
                    }
                }
            }
        }
        for( size_t i=0; i<sets.size(); i++ ) {
            const kmt::RunStats& s = st[i];
            const bool ok = s.bad_out==0 && s.bad_part==0 && s.over==0 && s.clobbered==0 && (s.runs>0 || !refusals[i].empty());
            std::string msg = sets[i].label + " Q=" + std::to_string(Qm) + ": ";
            if( s.runs==0 ) msg += "every block refused, as the plan's check says (" + refusals[i] + ")";
            else msg += std::to_string(s.runs) + " class / single runs, " + std::to_string(s.blocks) + " blocks (digit rows " + As[i]
                      + "), outputs " + std::to_string(s.bad_out) + " wrong, unreduced rows " + std::to_string(s.bad_part) + " not the partial sum, "
                      + std::to_string(s.over) + " above the bound (largest " + kt::pow2s(s.max_unreduced) + "), "
                      + std::to_string(s.clobbered) + " words outside the rows written"
                      + (refusals[i].empty() ? "" : "; refused: " + refusals[i]);
            if( !s.first_bad.empty() ) msg += "; FIRST FAILURE: " + s.first_bad;
            check(ok, msg.c_str());
        }
        printf("        (Q=%lu: %zu class cases, %zu single cases)\n", static_cast<unsigned long>(Qm), cases, singles);
    }

    // R4-3b: the Stack A blocks against the same term-by-term reference: K = 8 scatter (S = 8) of exact and approximate
    // gadgets, K = 4 scatter and split of approximate gadgets (operand rows: D digit rows, the class rows only written,
    // row0 null), at the paper Q, VAR8, 108,986,369, 203,274,241 and the build's Q. Per (shape, D, A): M = 4S whole
    // (FIRST|MIDDLE, MIDDLE, LAST), pieces S + 2S + S (MIDDLE into the tail, FIRST|LAST_TAIL) and 2S + 2S (LAST_TAIL),
    // M = S (FIRST|LAST); random rows (A = 1) and maximal rows (every word Q - 1, every digit word A Q - 1) at D = 1..9
    // and every A a set takes; at D = 4 and 9 all rows unaligned, unaligned panels, the generic entry with the head
    // completed in place; at VAR8 and D = 3 (an own-D body) exactly one unaligned row of each kind
    {
        struct StackaShape { const char* name; bool split; size_t K; bool exact; };
        const StackaShape shapes[] = { { "K=8 exact scatter", false, 8, true }, { "K=8 approximate scatter", false, 8, false },
                                       { "K=4 approximate scatter", false, 4, false }, { "K=4 approximate split", true, 4, false } };
        std::vector<uint64_t> Qn = { 925697, 25417729, 108986369, 203274241 };
        if( N==kN && std::find(Qn.begin(), Qn.end(), Q)==Qn.end() ) Qn.push_back(Q);
        for( uint64_t Qm : Qn ) {
            const kern::RedData rd = kern::make_red_data(Qm);
            std::vector<kmt::RunStats> st(sets.size());
            std::vector<std::string> refusals(sets.size()), As(sets.size());
            std::vector<size_t> odd_runs(sets.size(), 0);
            uint64_t seed = Qm*0x2545F4914F6CDD1DULL;
            size_t cases = 0;
            for( const StackaShape& sh : shapes ) {
                const size_t S = sh.K==8 ? kern::kBlockS8 : kern::kBlockS;
                struct Spec { size_t D; uint64_t A; bool maxed; };
                std::vector<Spec> specs;
                for( size_t D=1; D<=9; D++ ) specs.push_back({ D, 1, false });
                for( uint64_t A : { uint64_t(1), uint64_t(2), uint64_t(4), uint64_t(21) } ) {
                    for( size_t D=(A==1 ? 1 : 2); D<=9; D++ ) specs.push_back({ D, A, true });
                }
                for( const Spec& sp : specs ) {
                    kern::BlockShape b;
                    b.kind = sh.split ? kern::BlockKind::SPLIT : kern::BlockKind::SCATTER;
                    b.K = sh.K; b.D = sp.D; b.A = sp.A; b.exact = sh.exact; b.seams = true;
                    std::vector<bool> run(sets.size());
                    bool any = false;
                    for( size_t i=0; i<sets.size(); i++ ) {
                        const std::string r = kern::block_refusal(sets[i].set->arith, sets[i].set->sum_bits, Qm, b);
                        run[i] = r.empty();
                        any |= run[i];
                        if( !run[i] && refusals[i].empty() ) refusals[i] = r;
                    }
                    if( !any ) continue;
                    for( size_t M : { 4*S, S } ) {
                        const kmt::ClassCase c = kmt::make_case(sh.split, Qm, M, sp.D, sp.A, false, sp.maxed, seed++, sh.K, sh.exact);
                        cases++;
                        const uint64_t bound = kmt::case_bound(c);
                        for( size_t i=0; i<sets.size(); i++ ) {
                            if( !run[i] ) continue;
                            if( As[i].find("A=" + std::to_string(sp.A) + " ")==std::string::npos ) As[i] += "A=" + std::to_string(sp.A) + " ";
                            const std::string lab = sets[i].label + " " + sh.name + " D=" + std::to_string(sp.D) + " A=" + std::to_string(sp.A)
                                                  + (sp.maxed ? " max" : "") + " M=" + std::to_string(M);
                            const kern::BlockSet& bs = *sets[i].set;
                            if( M==S ) {
                                kmt::run_class(bs, rd, c, { 0, S }, false, false, false, false, bound, st[i], lab + " FIRST|LAST");
                                continue;
                            }
                            const std::vector<size_t> whole = { 0, 4*S }, p3 = { 0, S, 3*S, 4*S }, p2 = { 0, 2*S, 4*S };
                            kmt::run_class(bs, rd, c, whole, false, false, false, false, bound, st[i], lab + " whole");
                            kmt::run_class(bs, rd, c, p3, false, false, false, false, bound, st[i], lab + " pieces S+2S+S");
                            kmt::run_class(bs, rd, c, p2, false, false, false, false, bound, st[i], lab + " pieces 2S+2S");
                            if( sp.A==1 && !sp.maxed && (sp.D==4 || sp.D==9) ) {
                                kmt::run_class(bs, rd, c, whole, true, true, false, false, bound, st[i], lab + " whole, unaligned rows and panels");
                                kmt::run_class(bs, rd, c, p3, true, false, false, false, bound, st[i], lab + " pieces, unaligned rows");
                                kmt::run_class(bs, rd, c, p2, false, true, false, false, bound, st[i], lab + " pieces, unaligned panels");
                                kmt::run_class(bs, rd, c, whole, false, false, true, true, bound, st[i], lab + " whole, generic entry, head in place");
                            }
                            if( sp.A==1 && !sp.maxed && sp.D==3 && Qm==25417729 ) {
                                for( int odd=kmt::kOddOperand; odd<=kmt::kOddMerged; odd++ ) {
                                    if( odd==kmt::kOddCopy && !sh.exact ) continue;   // no row-0 copies (row0 null)
                                    const std::string lo = lab + ", " + kmt::odd_name(odd);
                                    kmt::run_class(bs, rd, c, whole, false, false, false, false, bound, st[i], lo + ", whole", odd);
                                    kmt::run_class(bs, rd, c, p3, false, false, false, false, bound, st[i], lo + ", pieces S+2S+S", odd);
                                    kmt::run_class(bs, rd, c, p2, false, false, false, false, bound, st[i], lo + ", pieces 2S+2S", odd);
                                    odd_runs[i] += 3;
                                }
                            }
                        }
                    }
                }
            }
            for( size_t i=0; i<sets.size(); i++ ) {
                const kmt::RunStats& s = st[i];
                const bool ok = s.bad_out==0 && s.bad_part==0 && s.over==0 && s.clobbered==0 && (s.runs>0 || !refusals[i].empty());
                std::string msg = "R4-3b " + sets[i].label + " Q=" + std::to_string(Qm) + " (K=8 exact / approximate scatter, K=4 approximate "
                                  "scatter / split): ";
                if( s.runs==0 ) msg += "every block refused, as the plan's check says (" + refusals[i] + ")";
                else msg += std::to_string(s.runs) + " class runs (" + std::to_string(odd_runs[i]) + " with one unaligned row), "
                          + std::to_string(s.blocks) + " blocks (digit rows " + As[i] + "), outputs " + std::to_string(s.bad_out) + " wrong, unreduced rows "
                          + std::to_string(s.bad_part) + " not the partial sum, " + std::to_string(s.over) + " above the bound (largest "
                          + kt::pow2s(s.max_unreduced) + "), " + std::to_string(s.clobbered) + " words outside the rows written"
                          + (refusals[i].empty() ? "" : "; refused: " + refusals[i]);
                if( !s.first_bad.empty() ) msg += "; FIRST FAILURE: " + s.first_bad;
                check(ok, msg.c_str());
            }
            printf("        (R4-3b Q=%lu: %zu class cases)\n", static_cast<unsigned long>(Qm), cases);
        }
    }
    std::fflush(stdout);   // [kern-mac]'s lines are in a redirected log whatever a later group does
}


//---------------------------
//   R4-2: [p4b-bounds] the reference path's sums at Q >= 2^26 (design_presets 3.5, 3.8; critique F12)
//---------------------------
//
// helper.h's inner products and the P2 layers (the MAC of every back end in S3a) at the moduli of
// design_presets 3.2 (ς² = 32 / 64 / 128 and one above): every bound at its boundary in exact integer
// arithmetic, independently of include/kernels/Bounds.h, and the code on both sides of each boundary
// against term by term references: inner_product_lazy around L (Q-1)^2 + Q < 2^62 (one reduction, then
// the chunked loop), and the P2 layers of this scheme's code run at a ring of each modulus (AccRing,
// gadgets of L = 1..15 digits) around src_per_reduce >= 4 (in-place reductions below), >= 1 (refused
// below) and the unreduced K_0 derivation (the reduced one beyond), stored and derived K_0, with pieces
// and seams (simulated owners 1, 7 reversed, n/A; fresh and stale rows), HEXL's NTT and every engine the
// hardware runs at that modulus; keys in the top sixteenth of [0, Q), so that the sums come near the
// bounds (the rows each run leaves are checked below 2^62). Then the reducers, mul_u32, the modulus switch and HEXL's NTT up to
// 2^30.4 (design_presets 3.5 item 4: re-checked, not assumed). Local generators only.

// R4-2b: T4 [kern-layer] and T5 [kern-boot]: the blocked bodies against the reference bodies, for every back end the
// hardware runs (whatever NTRU_KERNELS and HEXL_DISABLE_* say: the engines and block sets this CPU and binary run)
namespace klt {

// the capabilities the [kern-*] groups test: the hardware and the built TUs (HEXL_DISABLE_* cleared)
inline kern::Caps hw_caps()
{
    kern::Caps c = kern::detect();
    c.disable_dq = c.disable_ifma = false;
    return c;
}

// the back ends with blocks that this CPU and binary run: scalar, avx512, ifma
inline std::vector<kern::Backend> block_backends(const kern::Caps& c)
{
    std::vector<kern::Backend> v = { kern::Backend::SCALAR };
    if( c.avx512() ) v.push_back(kern::Backend::AVX512);
    if( c.ifma() )   v.push_back(kern::Backend::IFMA);
    return v;
}

// one ring per back end over the scheme's keys: the plan of that back end (its MAC plan and its NTT engine) on the
// scheme's ring (gadgets, tables, reducer); the object must stay where it is (the ring points to its plan)
struct BackendRing {
    kern::Backend b = kern::Backend::HEXL;
    kern::Plan plan;
    std::unique_ptr<kern::AccNtt> eng;
    AccRing ring;
    std::string label;
};

// "ifma: P2 layer 0 IFMA52 TWO_Q, ..." (the path of each layer type the test runs)
inline std::string step_note(const kern::MacPlan& m, std::initializer_list<kern::MacLayer> ls)
{
    std::string s;
    for( kern::MacLayer l : ls ) {
        const kern::MacStep& st = m.at(l);
        s += std::string(s.empty() ? "" : ", ") + kern::name(l) + " ";
        s += st.path==kern::MacPath::BLOCKED ? std::string(kern::name(st.set->arith)) + "/" + kern::name(st.fwd) : std::string("reference body");
    }
    return s;
}

inline std::vector<std::unique_ptr<BackendRing>> backend_rings(AmortizedScheme& scheme, const kern::Caps& caps)
{
    std::vector<std::unique_ptr<BackendRing>> v;
    for( kern::Backend b : block_backends(caps) ) {
        auto r = std::make_unique<BackendRing>();
        r->b = b;
        r->plan = scheme.kernel_plan_for(b, caps, "[kern-*] test");
        if( r->plan.ntt!=kern::NttEngine::HEXL ) {
            r->eng = std::make_unique<kern::AccNtt>(scheme.get_engine_Q(), r->plan.ntt==kern::NttEngine::IFMA52 ? kern::Arith::IFMA52 : kern::Arith::U32, caps);
        }
        r->ring = scheme.acc_ring();
        r->ring.eng = r->eng.get();
        r->ring.mac = &r->plan.mac;
        r->label = std::string(kern::name(b)) + " (NTT " + kern::name(r->plan.ntt) + ")";
        v.push_back(std::move(r));
    }
    return v;
}

// the reference: the scheme's ring with the reference bodies (no MAC plan) and HEXL's NTT
inline AccRing reference_ring(const AmortizedScheme& scheme)
{
    AccRing r = scheme.acc_ring();
    r.mac = nullptr;
    r.eng = nullptr;
    return r;
}

// R4-3b: the [p2k] schedules of this build's l_pos that the [kern-*] groups run (test_schedules, defined with the [p2k]
// tests further down): (a) Stack A and (b) with K = 8 layers, or with exact2 (exact 2-bit schedules only, for
// P2_DERIVE_K0 builds) (d). Empty for a bit count test_schedules does not cover.
inline std::vector<std::string> p2k_specs(bool exact2);

// R4-3b: one plan per back end with blocks like backend_rings, made for the scheme's shape plus the P2 shapes `shapes`
// (kern::Shape::p2_shapes: the per-shape steps a schedule's plan has); the rings are built per gadget (shape_ring)
inline std::vector<std::unique_ptr<BackendRing>> shape_plans(AmortizedScheme& scheme, const kern::Caps& caps,
                                                             const std::vector<kern::P2Shape>& shapes)
{
    std::vector<std::unique_ptr<BackendRing>> v;
    kern::Shape sh = scheme.kernel_plan().shape;
    sh.p2_shapes = shapes;
    for( kern::Backend b : block_backends(caps) ) {
        auto r = std::make_unique<BackendRing>();
        r->b = b;
        r->plan = kern::make_plan(b, "[kern-layer] R4-3b shapes", caps, Q, N, sh);
        if( r->plan.ntt!=kern::NttEngine::HEXL ) {
            r->eng = std::make_unique<kern::AccNtt>(scheme.get_engine_Q(), r->plan.ntt==kern::NttEngine::IFMA52 ? kern::Arith::IFMA52 : kern::Arith::U32, caps);
        }
        r->label = std::string(kern::name(b)) + " (NTT " + kern::name(r->plan.ntt) + ")";
        v.push_back(std::move(r));
    }
    return v;
}

// R4-3b review (coverage): the step a one-hot layer must run under a MAC plan, written out here apart from the dispatch's
// p2_blocked_rule (an exact K = 4 layer whose gadget fits its layer type's step runs that step, every other one-hot layer
// its shape's step, a tail neither), and two steps compared by content (they may come from different plans). [kern-layer]
// (6) and [kern-boot] check every layer with them, so a rule or a plan that silently leaves a layer with a block on the
// reference body fails a check instead of only lowering a printed count.
inline const kern::MacStep* expected_p2_step(const kern::MacPlan& mac, const p2::LayerShape& s, const helper::Gadget& g, bool derived)
{
    if( s.tail ) return nullptr;
    const bool exact = g.kind==helper::Gadget::EXACT && g.drop==0;
    if( !exact && g.kind!=helper::Gadget::APPROX_ACC ) return nullptr;
    if( exact && s.K==4 ) {
        const kern::MacLayer l = kern::MacPlan::p2(s.first, derived);
        if( g.L>=1 && g.L<=mac.at(l).D ) return mac.blocked(l) ? &mac.at(l) : nullptr;
    }
    return mac.p2_step(p2_mac_shape(s, g, derived));
}
inline bool same_step(const kern::MacStep* a, const kern::MacStep* b)
{
    if( !a || !b ) return !a && !b;
    return a->set==b->set && a->fwd==b->fwd && a->K==b->K && a->exact==b->exact && a->D==b->D && a->generic==b->generic;
}
inline std::string step_name(const kern::MacStep* st)
{
    return st ? std::string(kern::name(st->set->arith)) + "/" + kern::name(st->fwd) : std::string("the reference body");
}

// the scheme's ring for the gadget g (ring_for: g's reference plan) under the plan and engine of br (null: the reference
// bodies and HEXL's NTT)
inline AccRing shape_ring(const AmortizedScheme& scheme, const helper::Gadget& g, const BackendRing* br)
{
    AccRing r = scheme.ring_for(g);
    r.mac = br ? &br->plan.mac : nullptr;
    r.eng = br ? br->eng.get() : nullptr;
    return r;
}

}  // namespace klt

// T4 [kern-layer]: the same accumulators and the same keys through the reference body and the blocked body of each back
// end (one AccRing per back end: its MAC plan and NTT engine over the same Poly keys and panels), memcmp of all n x N
// words: (1) every 2-bit layer of the build and the layer with the fewest sources per class (M = 4 or 8), every digit
// (the test_p2_layers loop, the scheme's keys of the build's K_0 form), whole classes; (2) the same layers with random
// keys, K_0 stored and derived, as pieces: simulated owners P = 1, 3, 7, 64, n/A forward and reversed, fresh and on
// stale rows, and real teams T = 2, 3, 4 in OpenMP builds; (3) the odd 1-bit layer (cmux_layer_ntt, rows j < rot
// through ksk_aut) by row ranges; (4) the P0 path: the sign step and every CMux layer of two key coefficients, the
// array hashed after each layer; (5) ep_ntt with both extra terms. R4-3b (spec S4 4.2): (6) the Stack A shapes (K = 8,
// approximate gadgets, exact K = 4 with more digits) on the per-shape steps of every back end, the same way, and against
// lm::layer_k; (7) the per-shape plan's choices (exactness in the bounds, null table entries, the generic-D flag).
inline void test_kern_layer(AmortizedScheme& scheme)
{
    printf("  [kern-layer] T4: the blocked bodies of every back end == the reference bodies (same accumulators, same keys, memcmp)\n");
    const kern::Caps caps = klt::hw_caps();
    auto rings = klt::backend_rings(scheme, caps);
    const AccRing ref_ring = klt::reference_ring(scheme);
    const size_t L = scheme.gadget_Q.L;
    std::mt19937_64 gen(0x6b6c6179);
    intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), work(n*N), src2(n*N);
    for( auto& x : src ) x = gen() % Q;
    Poly scaled(n, q);
    for( size_t s=0; s<n; s++ ) scaled[s] = (s%89==3) ? 0 : gen() % (2*N);
    std::string bes;
    for( const auto& r : rings ) bes += std::string(bes.empty() ? "" : ", ") + r->label;
    printf("    back ends: %s\n", bes.c_str());

    char msg[900];

    // (0) the MAC plan per Q range (design_kernels 7; B2): the block set and the forward mode the plan gives a consumer, at
    // the presets' moduli and at the boundaries of the IFMA52 products A Q^2 < 2^52 (RAW A = 21, TWO_Q A = 2, CANON A = 1),
    // the U32 operands A Q <= 2^32 and the sums (shape: D = 5, the n=2048 parity row's gadget); and the refusals
    {
        namespace kb = kern::bounds;
        kern::Shape sh;
        sh.L_acc = 5; sh.L_aut = 4; sh.K = 4;
        auto step = [&](kern::Backend b, kern::NttEngine e, uint64_t Qx, kern::MacLayer l) { return kern::plan_mac(b, caps, Qx, kern::kNttN, sh, e).at(l); };
        auto is = [&](const kern::MacStep& st, kern::MacArith a, kern::FwdMode f) {
            return st.path==kern::MacPath::BLOCKED && st.set->arith==a && st.fwd==f && st.verdicts.size()>=2;
        };
        // the largest Q with A Q^2 < 2^52
        auto qmax52 = [](uint64_t A) { uint64_t x = static_cast<uint64_t>(std::sqrt(std::ldexp(1.0, 52)/static_cast<double>(A)));
                                       while( kb::mac_ifma52_ok(x + 1, A) ) x++;
                                       while( !kb::mac_ifma52_ok(x, A) ) x--;
                                       return x; };
        const kern::MacLayer mid = kern::MacLayer::P2_MIDDLE;
        bool ok = true;
        std::string seen;
        if( caps.ifma() ) {
            const kern::Backend I = kern::Backend::IFMA;
            const kern::NttEngine E = kern::NttEngine::IFMA52;
            const uint64_t r21 = qmax52(21), r2 = qmax52(2), r1 = qmax52(1);
            ok &= is(step(I, E, 925697, mid), kern::MacArith::IFMA52, kern::FwdMode::RAW) && is(step(I, E, 5308417, mid), kern::MacArith::IFMA52, kern::FwdMode::RAW)
               && is(step(I, E, 11778049, mid), kern::MacArith::IFMA52, kern::FwdMode::RAW)
               && is(step(I, E, 25417729, mid), kern::MacArith::IFMA52, kern::FwdMode::TWO_Q)
               && is(step(I, E, r21, mid), kern::MacArith::IFMA52, kern::FwdMode::RAW) && is(step(I, E, r21 + 1, mid), kern::MacArith::IFMA52, kern::FwdMode::TWO_Q)
               && is(step(I, E, r2, mid), kern::MacArith::IFMA52, kern::FwdMode::TWO_Q) && is(step(I, E, r2 + 1, mid), kern::MacArith::IFMA52, kern::FwdMode::CANON)
               && is(step(I, E, r1, mid), kern::MacArith::IFMA52, kern::FwdMode::CANON) && step(I, E, r1 + 1, mid).set->arith==kern::MacArith::U32
               && is(step(I, E, 108986369, mid), kern::MacArith::U32, kern::FwdMode::RAW)
               && is(step(I, E, 203274241, mid), kern::MacArith::U32, kern::FwdMode::TWO_Q);
            seen = "ifma: IFMA52 RAW up to Q = " + std::to_string(r21) + " (21Q^2<2^52), TWO_Q up to " + std::to_string(r2) + ", CANON up to "
                 + std::to_string(r1) + ", then U32 (108986369: RAW; 203274241: TWO_Q, RAW sums 340 Q^2 >= 2^63); ";
            // the seam bound: p2_fixup adds a head and a tail with LazyReducer (x < 2^62) whatever the blocks' reduction, so the plan
            // checks every P2 layer type's output sum against 2^62 too. Where U32 + Split52's own bound (2^63) holds and only the seam's
            // fails, the plan must take the next mode, or the reference body: K_0 derived at 108,986,369 (RAW 570 Q^2 -> TWO_Q), K_0
            // stored at 400,000,000 (TWO_Q 36 Q^2 -> CANON), layer 0 at 1,200,000,000 (CANON 4 Q^2 -> the reference body); in each case
            // the refused mode fails the seam verdict and nothing else
            auto seam_only = [&](uint64_t Qx, kern::BlockKind kind, uint64_t A, bool derived) {
                kern::BlockShape b;
                b.kind = kind; b.K = 4; b.D = sh.L_acc; b.A = A; b.derived = derived; b.seams = true;
                const std::string r = kern::block_refusal(kern::MacArith::U32, 63, Qx, b);
                b.seams = false;
                return r.find("seam fix-up")!=std::string::npos && kern::block_refusal(kern::MacArith::U32, 63, Qx, b).empty();
            };
            const kern::MacStep first_big = step(I, E, 1200000000, kern::MacLayer::P2_FIRST);
            const bool seams_ok = is(step(I, E, 108986369, kern::MacLayer::P2_MIDDLE_DERIVED), kern::MacArith::U32, kern::FwdMode::TWO_Q)
                && seam_only(108986369, kern::BlockKind::SCATTER, kb::kFwdRawBound, true)
                && is(step(I, E, 400000000, mid), kern::MacArith::U32, kern::FwdMode::CANON)
                && seam_only(400000000, kern::BlockKind::SCATTER, 2, false)
                && first_big.path==kern::MacPath::HELPER && first_big.why.find("seam fix-up")!=std::string::npos
                && seam_only(1200000000, kern::BlockKind::SPLIT, 1, false);
            ok &= seams_ok;
            seen += std::string("the seam bound head + tail < 2^62 applied") + (seams_ok ? "" : " NOT")
                  + " (U32 + Split52: K_0 derived at 108986369 TWO_Q, RAW refused by it alone; stored at 400000000 CANON, TWO_Q refused by "
                    "it alone; layer 0 at 1200000000 the reference body, CANON refused by it alone); ";
        }
        if( caps.avx512() ) {
            ok &= is(step(kern::Backend::AVX512, kern::NttEngine::U32, 25417729, mid), kern::MacArith::U32, kern::FwdMode::RAW)
               && is(step(kern::Backend::AVX512, kern::NttEngine::HEXL, 25417729, mid), kern::MacArith::U32, kern::FwdMode::RAW)
               && step(kern::Backend::AVX512, kern::NttEngine::HEXL, 25417729, mid).A==4;
            seen += "avx512: U32 RAW (engine A = 21; HEXL's NTT A = 4); ";
        }
        const kern::MacStep sc = step(kern::Backend::SCALAR, kern::NttEngine::HEXL, 25417729, mid);
        ok &= is(sc, kern::MacArith::SCALAR, kern::FwdMode::RAW) && sc.A==4;
        // refusals: hexl, N = 2048, an automorphism that is not the reversal (P2 only), a sum bound that no mode meets
        ok &= step(kern::Backend::HEXL, kern::NttEngine::HEXL, 25417729, mid).path==kern::MacPath::HELPER;
        ok &= kern::plan_mac(kern::Backend::SCALAR, caps, 25417729, 2048, sh, kern::NttEngine::HEXL).at(mid).why.find("N = 2048")!=std::string::npos;
        kern::Shape nr = sh;
        nr.aut_reversal = false;
        const kern::MacPlan pnr = kern::plan_mac(kern::Backend::SCALAR, caps, 25417729, kern::kNttN, nr, kern::NttEngine::HEXL);
        ok &= pnr.at(mid).path==kern::MacPath::HELPER && pnr.at(mid).why.find("aut_is_reversal")!=std::string::npos
           && pnr.at(kern::MacLayer::SINGLE_ADD).path==kern::MacPath::BLOCKED;
        // the scalar reduction's sums (2^62): K D (Q-1)^2 > 2^62 at Q = 2^29.9 with D = 5 -> the reference body, with the inequality
        const kern::MacStep big = step(kern::Backend::SCALAR, kern::NttEngine::HEXL, 1000000007, mid);
        ok &= big.path==kern::MacPath::HELPER && big.why.find("fails")!=std::string::npos && !big.verdicts.empty();
        seen += "scalar: SCALAR RAW (HEXL's NTT, A = 4); refused: hexl, N = 2048, aut not the reversal (P2 only), sums at Q = 10^9+7";
        snprintf(msg, sizeof(msg), "kern::plan_mac per Q range (P2 layers m>=1, D=5): %s", seen.c_str());
        check(ok, msg);
    }

    std::vector<size_t> layers;
    for( size_t m=0; m<scheme.p2_layers2(); m++ ) layers.push_back(m);
    size_t small = 1;
    while( (n >> (2*(small+1)-1)) >= 4 ) small++;
    if( std::find(layers.begin(), layers.end(), small)==layers.end() ) layers.push_back(small);
    auto run_layer = [&](const AccRing& ring, BootContext& ctx, uint64_t* acc, size_t layer, const AmortizedScheme::P2Layer& key) {
        if( layer==0 ) scheme.p2_layer0(ring, ctx, acc, scaled, key);
        else           scheme.p2_layer2(ring, ctx, acc, layer, key);
    };

    // (1) the scheme's keys, every layer and digit, whole classes
    {
        bool ok = true;
        size_t runs = 0;
        std::string bad, notes;
        for( size_t layer : layers ) {
            const size_t w = layer==0 ? 1 : size_t(1) << (2*layer-1);
            for( size_t digit=0; digit<4; digit++ ) {
                AmortizedScheme::P2Layer key = scheme.make_p2_layer(layer, digit, (Q+2)/4);
                if( !key.has_panels() ) AmortizedScheme::pack_p2_layer(key, layer, Q);
                BootContext c0;
                std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
                run_layer(ref_ring, c0, ref.data(), layer, key);
                for( const auto& r : rings ) {
                    BootContext ctx;
                    std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                    run_layer(r->ring, ctx, work.data(), layer, key);
                    runs++;
                    if( std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))!=0 ) {
                        ok = false;
                        if( bad.empty() ) bad = " (first difference: " + r->label + ", layer " + std::to_string(layer) + " w=" + std::to_string(w)
                                              + ", digit " + std::to_string(digit) + ")";
                    }
                }
            }
        }
        for( const auto& r : rings ) {
            notes += std::string(notes.empty() ? "" : "; ") + kern::name(r->b) + ": "
                   + klt::step_note(r->plan.mac, { kern::MacPlan::p2(true, false), kern::MacPlan::p2(false, false),
                                                   kern::MacPlan::p2(true, true), kern::MacPlan::p2(false, true) });
        }
        std::string ls;
        for( size_t layer : layers ) ls += std::string(ls.empty() ? "" : ", ") + std::to_string(layer) + " (M=" + std::to_string(layer==0 ? n : n >> (2*layer-1)) + ")";
        snprintf(msg, sizeof(msg), "the scheme's keys: layers %s x 4 digits, whole classes, %zu blocked runs: memcmp-equal to the reference "
                 "bodies (%s)%s", ls.c_str(), runs, notes.c_str(), bad.c_str());
        check(ok, msg);
    }

    // (2) random keys, K_0 stored and derived, as pieces
    for( size_t layer : layers ) {
        const size_t w = layer==0 ? 1 : size_t(1) << (2*layer-1);
        const size_t M = n/w;
        const size_t A = par::layer_align(AmortizedScheme::kBlockS, 4, M);
        const std::vector<int> Ps = { 1, 3, 7, 64, static_cast<int>(n/A) };
        const auto cases = thread_cases(Ps, 7, static_cast<int>(n/A));
        for( int derived=0; derived<2; derived++ ) {
            const auto key = random_p2_layer(layer, L, derived==1, gen);
            BootContext c0;
            std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
            run_layer(ref_ring, c0, ref.data(), layer, key);
            bool ok = true;
            size_t most = 0;
            int largest = 0;
            std::string bad;
            for( const auto& r : rings ) {
                for( const auto& c : cases ) {
                    BootContext ctx;
                    apply_case(ctx, c);
                    const char* wrong = fresh_then_stale(ctx, [&](bool) {
                        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                        run_layer(r->ring, ctx, work.data(), layer, key);
                        return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                    });
                    if( wrong && bad.empty() ) bad = " (first difference: " + r->label + ", " + case_name(c) + ", " + wrong + ")";
                    ok &= !wrong;
                    if( !ctx.plans.empty() ) most = std::max(most, ctx.plans.back().seams);
                    largest = std::max(largest, ctx.last_team);
                }
            }
            snprintf(msg, sizeof(msg), "layer %zu (w=%zu, M=%zu, A=%zu), random keys, K_0 %s, every back end: P = 1, 3, 7, 64, %zu owners, "
                     "forward and reversed, fresh and on stale rows (up to %zu split pieces)%s: memcmp-equal to the reference body%s",
                     layer, w, M, A, derived ? "derived" : "stored", n/A, most, real_teams_note(largest).c_str(), bad.c_str());
            check(ok, msg);
        }
    }

    // (3) the odd 1-bit layer: the CMux at shift 2^(l_pos-1), rows j < rot through ksk_aut, by row ranges
    {
        scheme.prepare_ntt_keys();   // ksk_aut folded (idempotent)
        const size_t rot = size_t(1) << (l_pos-1);
        std::vector<Poly> key = scheme.encrypt_onehot(true, (Q+2)/4);
        AmortizedScheme::fold_key(key, scheme.gadget_Q, Q, true);
        const std::vector<Poly>& ksk = scheme.get_ksk_aut();
        const std::vector<int> Ps = { 1, 2, 3, 7, 64 };
        const auto cases = thread_cases(Ps, 7, 64);
        BootContext c0;
        std::fill(ref.begin(), ref.end(), 0);
        scheme.cmux_layer_ntt(ref_ring, c0, src.data(), ref.data(), rot, key, ksk);
        bool ok = true;
        int largest = 0;
        std::string bad, notes;
        for( const auto& r : rings ) {
            notes += std::string(notes.empty() ? "" : "; ") + kern::name(r->b) + ": "
                   + klt::step_note(r->plan.mac, { kern::MacLayer::SINGLE_ADD, kern::MacLayer::SINGLE_NONE });
            for( const auto& c : cases ) {
                BootContext ctx;
                apply_case(ctx, c);
                const char* wrong = fresh_then_stale(ctx, [&](bool stale) {
                    std::fill(work.begin(), work.end(), stale ? kStaleWord : 0);
                    scheme.cmux_layer_ntt(r->ring, ctx, src.data(), work.data(), rot, key, ksk);
                    return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                });
                if( wrong && bad.empty() ) bad = " (first difference: " + r->label + ", " + case_name(c) + ", " + wrong + ")";
                ok &= !wrong;
                largest = std::max(largest, ctx.last_team);
            }
        }
        snprintf(msg, sizeof(msg), "odd 1-bit layer (cmux_layer_ntt, rot = 2^%zu, rows j < rot through ksk_aut), every back end: P = 1, 2, 3, 7, 64 "
                 "row ranges, forward and reversed, fresh and on stale rows%s: memcmp-equal to the reference body (%s)%s",
                 l_pos-1, real_teams_note(largest).c_str(), notes.c_str(), bad.c_str());
        check(ok, msg);
    }

    // (4) the P0 path: the sign step and every CMux layer of two key coefficients, hashed after each layer
    {
        scheme.prepare_ntt_keys();
        const auto& bsk_sgn = scheme.get_bsk_sgn();
        const auto& bsk_pos = scheme.get_bsk_pos();
        const auto& ksk = scheme.get_ksk_aut();
        const size_t coeffs = std::min<size_t>(2, bsk_sgn.size());
        auto p0_hashes = [&](const AccRing& ring, BootContext& ctx) {
            std::vector<uint64_t> h;
            std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
            uint64_t* acc = work.data();
            uint64_t* buf = src2.data();
            for( size_t k=0; k<coeffs; k++ ) {
                scheme.sign_rotate_ntt(ring, ctx, acc, scaled, bsk_sgn[k]);
                h.push_back(hash_words(acc, n*N));
                for( size_t i=0; i<l_pos; i++ ) {
                    scheme.cmux_layer_ntt(ring, ctx, acc, buf, size_t(1) << i, bsk_pos[k][i], ksk);
                    std::swap(acc, buf);
                    h.push_back(hash_words(acc, n*N));
                }
            }
            return h;
        };
        BootContext c0;
        const std::vector<uint64_t> href = p0_hashes(ref_ring, c0);
        std::vector<ThreadCase> cases = { { 1, par::Sched::Dynamic, 0, false }, { 1, par::Sched::Dynamic, 3, true }, { 1, par::Sched::Dynamic, 7, false } };
        if( par::threads_enabled() ) cases.push_back({ 4, par::Sched::Dynamic, 0, false });
        bool ok = coeffs>0;
        int largest = 0;
        std::string bad, notes;
        for( const auto& r : rings ) {
            notes += std::string(notes.empty() ? "" : "; ") + kern::name(r->b) + ": "
                   + klt::step_note(r->plan.mac, { kern::MacLayer::SINGLE_MUL, kern::MacLayer::SINGLE_ADD, kern::MacLayer::SINGLE_NONE });
            for( const auto& c : cases ) {
                BootContext ctx;
                apply_case(ctx, c);
                const std::vector<uint64_t> h = p0_hashes(r->ring, ctx);
                if( h!=href ) {
                    ok = false;
                    size_t i = 0;
                    while( i<h.size() && h[i]==href[i] ) i++;
                    if( bad.empty() ) bad = " (first difference: " + r->label + ", " + case_name(c) + ", layer " + std::to_string(i) + ")";
                }
                largest = std::max(largest, ctx.last_team);
            }
        }
        snprintf(msg, sizeof(msg), "P0 path: sign step and %zu CMux layers of %zu key coefficients (scheme keys), every back end, P = 1, 3 "
                 "reversed, 7%s: the array's hash after each of the %zu layers equals the reference bodies' (%s)%s",
                 l_pos, coeffs, par::threads_enabled() ? " and T = 4" : "", href.size(), notes.c_str(), bad.c_str());
        check(ok, msg);
    }

    // (5) ep_ntt with an addend and an extra product together (its contract allows both; no caller passes both): a single block
    // takes one extra term, so such a step runs the reference body under every plan; out = <., key> + add + mul_a mul_b
    {
        scheme.prepare_ntt_keys();
        const std::vector<Poly>& key = scheme.get_bsk_sgn()[0];
        std::vector<uint64_t> dh(N), add(N), x(N), y(N), o_mul(N), o_both(N), first(N);
        for( size_t k=0; k<N; k++ ) { dh[k] = gen() % Q; add[k] = gen() % Q; x[k] = gen() % Q; y[k] = gen() % Q; }
        AmortizedScheme t;   // no keys: its plan is rebound per back end; ep_ntt takes the key and the gadget as arguments
        bool ok = true;
        std::string seen;
        std::vector<kern::Backend> bs = { kern::Backend::HEXL };
        for( kern::Backend b : klt::block_backends(caps) ) bs.push_back(b);
        for( size_t i=0; i<bs.size(); i++ ) {
            t.rebind_kernels_for_test(bs[i], &caps);
            t.ep_ntt(o_mul.data(), dh.data(), key, scheme.gadget_Q, nullptr, x.data(), y.data());
            t.ep_ntt(o_both.data(), dh.data(), key, scheme.gadget_Q, add.data(), x.data(), y.data());
            bool sum = true;
            for( size_t k=0; k<N; k++ ) sum &= o_both[k]==(o_mul[k] + add[k]) % Q;
            if( i==0 ) first = o_both;
            ok &= sum && o_both==first;
            seen += std::string(seen.empty() ? "" : ", ") + kern::name(bs[i]) + (sum ? "" : " (addend dropped)")
                  + (t.kernel_plan().mac.blocked(kern::MacLayer::SINGLE_MUL) ? " (sign step blocked)" : "");
        }
        snprintf(msg, sizeof(msg), "ep_ntt with an addend and an extra product: the extra product's output plus the addend, equal under %s",
                 seen.c_str());
        check(ok, msg);
    }

    // (6) R4-3b (spec S4 4.2): the Stack A layers on the blocks of every back end (the per-shape steps of spec S4 3.N). Shapes:
    // every one-hot layer of the [p2k] schedules of this l_pos, (a) Stack A and (b) with K = 8 layers (klt::p2k_specs), and the
    // fixed shapes of [p2k] T3 / T4: the first layer A5; middle K = 4 A4 at b = 1 and E5 / A4 at b = l_pos - 2; K = 8 E4 / A4 at
    // b = 1 and E4 / A5 at b = l_pos - 3; M = K: K = 8 at w = n/8 and K = 4 at w = n/4, E4 / A4 each; all but the exact K = 4
    // layers with at most L_acc digits (the layer types' steps: (1), (2) above). K_0 stored (an exact K = 4 shape also derived),
    // random keys and their panels, the same for every back end. One plan per back end made with these shapes
    // (klt::shape_plans: the per-shape steps of a schedule's plan), the ring of each shape's gadget under it. Per shape: the
    // reference body (no MAC plan, HEXL's NTT) == lm::layer_k; under every back end the step the dispatch takes has the shape's
    // K, exactness and D (critique F6 of the S4b review) and is the plan's step of that shape, and the layer, as a whole class
    // and as pieces (P = 1, 3, 7, 64, n/A owners, forward and reversed, fresh and on stale rows; real teams in OpenMP builds),
    // gives the reference body's n x N words (memcmp)
    {
        struct SC { p2::LayerShape sh; helper::Gadget g; bool der; std::string label; };
        std::vector<SC> cases;
        auto add = [&](p2::LayerShape sh, const helper::Gadget& g, const std::string& label) {
            sh.gadget = 0;
            const bool exact = g.kind==helper::Gadget::EXACT && g.drop==0;
            if( exact && sh.K==4 && g.L<=L ) return;   // the layer types' steps: (1), (2)
            for( int der=0; der<(exact && sh.K==4 ? 2 : 1); der++ ) {
                bool dup = false;
                for( const SC& c : cases ) {
                    dup |= c.sh.first==sh.first && c.sh.K==sh.K && c.sh.bit_offset==sh.bit_offset && c.der==(der==1)
                         && p2::detail::same_gadget(c.g, g);
                }
                if( !dup ) cases.push_back({ sh, g, der==1, label });
            }
        };
        auto shape = [](bool first, uint32_t k, uint32_t b) {
            p2::LayerShape s;
            s.first = first;
            s.k = k;
            s.K = uint32_t(1) << k;
            s.bit_offset = first ? 0 : b;
            return s;
        };
        for( const std::string& spec : klt::p2k_specs(false) ) {
            const p2::Schedule S = p2::Schedule::parse(spec, Q, l_pos, scheme.gadget_Q, 0);
            for( size_t m=0; m<S.layers.size(); m++ ) {
                if( !S.layers[m].tail ) add(S.layers[m], S.gadgets[S.layers[m].gadget], "schedule " + spec + " layer " + std::to_string(m));
            }
        }
        const uint32_t lp = static_cast<uint32_t>(l_pos), nb = static_cast<uint32_t>(std::bit_width(n)) - 1;
        auto tag = [](char kind, size_t Lt) { return helper::gadget_tag(kind, Lt, Q); };
        add(shape(true, 2, 0), tag('A', 5), "T3 first A5");
        add(shape(false, 2, 1), tag('A', 4), "T3 K = 4 A4 at b = 1");
        if( lp>=3 ) {
            add(shape(false, 2, lp-2), tag('E', 5), "T3 K = 4 E5 at b = l_pos - 2");
            add(shape(false, 2, lp-2), tag('A', 4), "T3 K = 4 A4 at b = l_pos - 2");
        }
        add(shape(false, 3, 1), tag('E', 4), "T3 K = 8 E4 at b = 1");
        add(shape(false, 3, 1), tag('A', 4), "T3 K = 8 A4 at b = 1");
        if( lp>=4 ) {
            add(shape(false, 3, lp-3), tag('E', 4), "T3 K = 8 E4 at b = l_pos - 3");
            add(shape(false, 3, lp-3), tag('A', 5), "T3 K = 8 A5 at b = l_pos - 3");
        }
        add(shape(false, 3, nb-3), tag('E', 4), "T4 K = 8 E4 at M = 8");
        add(shape(false, 3, nb-3), tag('A', 4), "T4 K = 8 A4 at M = 8");
        add(shape(false, 2, nb-2), tag('E', 4), "T4 K = 4 E4 at M = 4");
        add(shape(false, 2, nb-2), tag('A', 4), "T4 K = 4 A4 at M = 4");

        std::vector<kern::P2Shape> pshapes;
        for( const SC& c : cases ) {
            const kern::P2Shape p = p2_mac_shape(c.sh, c.g, c.der);
            if( std::find(pshapes.begin(), pshapes.end(), p)==pshapes.end() ) pshapes.push_back(p);
        }
        const auto plans = klt::shape_plans(scheme, caps, pshapes);
        std::vector<size_t> nblocked(plans.size(), 0);
        for( const SC& c : cases ) {
            const p2::LayerShape& sh = c.sh;
            const bool exact = c.g.kind==helper::Gadget::EXACT && c.g.drop==0;
            AmortizedScheme::P2Layer key = lm::random_layer_k(sh, c.g.rows(), c.der, Q, gen);
            AmortizedScheme::pack_p2_layer(key, sh, Q);
            const Poly* sc = sh.first ? &scaled : nullptr;
            const size_t w = lm::shape_shift(sh), M = n/w, A = par::layer_align(AmortizedScheme::kBlockS, sh.K, M);
            const auto tcs = thread_cases({ 1, 3, 7, 64, static_cast<int>(n/A) }, 7, static_cast<int>(n/A));
            std::string err, bad, notes;
            auto runs = [&](auto&& f) {
                try { f(); return true; }
                catch( const std::exception& e ) { if( err.empty() ) err = e.what(); return false; }
            };
            const AccRing R0 = klt::shape_ring(scheme, c.g, nullptr);
            lm::layer_k(R0, src.data(), src2.data(), sh, key, sc);
            bool ok = runs([&] {
                BootContext c0;
                std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
                scheme.p2_layer(R0, c0, ref.data(), sh, key, sc);
            });
            const bool ref_model = ok && std::memcmp(ref.data(), src2.data(), n*N*sizeof(uint64_t))==0;
            ok &= ref_model;
            size_t most = 0;
            int largest = 0;
            for( size_t bi=0; bi<plans.size(); bi++ ) {
                const klt::BackendRing& br = *plans[bi];
                const AccRing R = klt::shape_ring(scheme, c.g, &br);
                const kern::MacStep* st = R.p2_blocked(sh, c.g, c.der);
                const kern::MacStep* want = klt::expected_p2_step(br.plan.mac, sh, c.g, c.der);   // R4-3b review (coverage)
                notes += std::string(notes.empty() ? "" : ", ") + kern::name(br.b) + " ";
                if( !klt::same_step(st, want) ) {
                    ok = false;
                    notes += "(dispatch NOT the plan's step " + klt::step_name(want) + ") ";
                }
                if( st ) {
                    nblocked[bi]++;
                    const bool f6 = st->K==sh.K && st->exact==exact && st->D==c.g.rows()
                                 && st==br.plan.mac.p2_step(p2_mac_shape(sh, c.g, c.der));
                    ok &= f6;
                    notes += std::string(kern::name(st->set->arith)) + "/" + kern::name(st->fwd) + (st->generic ? " (generic D)" : "")
                           + (f6 ? "" : " (step NOT of this shape)");
                } else {
                    notes += "reference body";
                }
                const bool whole = runs([&] {
                    BootContext c1;
                    std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                    scheme.p2_layer(R, c1, work.data(), sh, key, sc);
                }) && std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                if( !whole && bad.empty() ) bad = "; first difference: " + br.label + ", whole classes";
                ok &= whole;
                for( const auto& tc : tcs ) {
                    BootContext ctx;
                    apply_case(ctx, tc);
                    const char* wrong = nullptr;
                    const bool ran = runs([&] {
                        wrong = fresh_then_stale(ctx, [&](bool) {
                            std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                            scheme.p2_layer(R, ctx, work.data(), sh, key, sc);
                            return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                        });
                    });
                    if( (!ran || wrong) && bad.empty() ) bad = "; first difference: " + br.label + ", " + case_name(tc) + ", " + (ran ? wrong : "threw");
                    ok &= ran && !wrong;
                    if( !ctx.plans.empty() ) most = std::max(most, ctx.plans.back().seams);
                    largest = std::max(largest, ctx.last_team);
                }
            }
            char m6[1500];
            snprintf(m6, sizeof(m6), "R4-3b %s: %s, %s, K_0 %s: the reference body %s lm::layer_k; %s; whole classes and P = 1, 3, 7, 64, "
                     "%zu owners (A = %zu), forward and reversed, fresh and on stale rows (up to %zu split pieces)%s: memcmp-equal to the "
                     "reference body%s%s%s", c.label.c_str(), kern::name(p2_mac_shape(sh, c.g, c.der)).c_str(), helper::gadget_str(c.g).c_str(),
                     c.der ? "derived" : "stored", ref_model ? "==" : "!=", notes.c_str(), n/A, A, most, real_teams_note(largest).c_str(),
                     bad.c_str(), err.empty() ? "" : "; threw: ", err.c_str());
            check(ok, m6);
        }
        std::string counts;
        for( size_t bi=0; bi<plans.size(); bi++ ) {
            counts += std::string(counts.empty() ? "" : ", ") + kern::name(plans[bi]->b) + " " + std::to_string(nblocked[bi]) + "/"
                    + std::to_string(cases.size());
        }
        printf("    R4-3b shapes run blocked (the rest on the reference body, as their plans' bounds say): %s\n", counts.c_str());
    }

    // (7) R4-3b: the per-shape plan (kern::plan_mac over Shape::p2_shapes; the S4b review's F1, F2, F6). Exactness reaches the
    // bound checks: an approximate K = 8 layer sums D digit products per source, so at Q = 108,986,369 with D = 3 it takes TWO_Q
    // where the exact one takes the engine's RAW (ifma: U32 + Split52, avx512: U32 + DoubleMullo; 504 Q^2 > 2^62 > 344 Q^2), and at
    // 203,274,241 under scalar with D = 4 CANON where the exact one takes HEXL's RAW (A = 4; 128 Q^2 > 2^62 > 104 Q^2) [Exact]. A null
    // table entry refuses a set instead of failing at the lookup: K = 8 or approximate with K_0 derived plan the reference body,
    // naming the missing entry (F1). MacStep::generic says when the table has no body of the shape's own D (F2): it equals "the
    // MIDDLE (first layer: split) entry is the generic slot's" of the chosen set, for K = 8 and approximate D = 2..5 and K = 4
    // exact D = 4, 5. A plan without shapes has no shape step and its kernels: line text has no schedule part (today's layout).
    {
        bool ok = true;
        std::string seen;
        auto steps_of = [&](kern::Backend b, kern::NttEngine e, uint64_t Qx, const std::vector<kern::P2Shape>& ps) {
            kern::Shape sh;
            sh.L_acc = L; sh.L_aut = scheme.gadget_aut.L; sh.K = 4;
            sh.p2_shapes = ps;
            return kern::plan_mac(b, caps, Qx, kern::kNttN, sh, e);
        };
        auto mid = [](size_t K, size_t D, bool exact, bool derived = false) {
            kern::P2Shape p;
            p.first = false; p.K = K; p.D = D; p.exact = exact; p.derived = derived;
            return p;
        };
        auto is = [](const kern::MacStep* st, kern::MacArith a, kern::FwdMode f, uint64_t A) {
            return st && st->path==kern::MacPath::BLOCKED && st->set->arith==a && st->fwd==f && st->A==A;
        };
        // F6 at the U32 edge under scalar (HEXL's NTT: RAW = 4, CANON)
        {
            const kern::MacPlan m = steps_of(kern::Backend::SCALAR, kern::NttEngine::HEXL, 203274241, { mid(8, 4, false), mid(8, 4, true) });
            const bool f = is(m.p2_step(mid(8, 4, false)), kern::MacArith::SCALAR, kern::FwdMode::CANON, 1)
                        && is(m.p2_step(mid(8, 4, true)), kern::MacArith::SCALAR, kern::FwdMode::RAW, 4);
            ok &= f;
            seen += std::string("scalar at 203274241, K = 8 D = 4: approximate CANON, exact RAW (A = 4)") + (f ? "" : " NOT");
        }
        // F6 at F3 under ifma / avx512 (the engines' RAW = 21)
        if( caps.ifma() ) {
            const kern::MacPlan m = steps_of(kern::Backend::IFMA, kern::NttEngine::IFMA52, 108986369, { mid(8, 3, false), mid(8, 3, true) });
            const bool f = is(m.p2_step(mid(8, 3, false)), kern::MacArith::U32, kern::FwdMode::TWO_Q, 2)
                        && is(m.p2_step(mid(8, 3, true)), kern::MacArith::U32, kern::FwdMode::RAW, kern::bounds::kFwdRawBound);
            ok &= f;
            seen += std::string("; ifma at 108986369, K = 8 D = 3: approximate U32 TWO_Q, exact U32 RAW") + (f ? "" : " NOT");
        }
        if( caps.avx512() ) {
            const kern::MacPlan m = steps_of(kern::Backend::AVX512, kern::NttEngine::U32, 108986369, { mid(8, 3, false), mid(8, 3, true) });
            const bool f = is(m.p2_step(mid(8, 3, false)), kern::MacArith::U32, kern::FwdMode::TWO_Q, 2)
                        && is(m.p2_step(mid(8, 3, true)), kern::MacArith::U32, kern::FwdMode::RAW, kern::bounds::kFwdRawBound);
            ok &= f;
            seen += std::string("; avx512 at 108986369: the same") + (f ? "" : " NOT");
        }
        // F1: null entries (K = 8 with K_0 derived; approximate with K_0 derived) plan the reference body, naming the entry
        {
            const kern::MacPlan m = steps_of(kern::Backend::SCALAR, kern::NttEngine::HEXL, Q, { mid(8, 3, true, true), mid(4, 3, false, true) });
            const kern::MacStep* d8 = m.shape_step(mid(8, 3, true, true));
            const kern::MacStep* da = m.shape_step(mid(4, 3, false, true));
            const bool f = d8 && d8->path==kern::MacPath::HELPER && d8->why.find("no K=8 exact PanelU32 derived")!=std::string::npos
                        && d8->why.find("block in the table")!=std::string::npos && !m.p2_step(mid(8, 3, true, true))
                        && da && da->path==kern::MacPath::HELPER && da->why.find("no K=4 approximate PanelU32 derived")!=std::string::npos;
            ok &= f;
            seen += std::string("; K = 8 and approximate with K_0 derived: the reference body (no block in the table)") + (f ? "" : " NOT");
        }
        // F2: generic against the table's entries, for the set each step chose
        {
            std::vector<kern::P2Shape> ps;
            for( size_t D=2; D<=5; D++ ) { ps.push_back(mid(8, D, true)); ps.push_back(mid(8, D, false)); ps.push_back(mid(4, D, false)); }
            ps.push_back(mid(4, 5, true));
            kern::P2Shape fa;   // the first layer, approximate, D = 2 and 4 (split entries)
            fa.first = true; fa.K = 4; fa.exact = false;
            for( size_t D : { 2, 4 } ) { fa.D = D; ps.push_back(fa); }
            const kern::MacPlan m = steps_of(kern::Backend::SCALAR, kern::NttEngine::HEXL, Q, ps);
            size_t agree = 0, gen_n = 0, blocked_n = 0;
            for( const auto& [p, st] : m.shape_steps ) {
                if( st.path!=kern::MacPath::BLOCKED ) continue;
                blocked_n++;
                const unsigned ks = p.K==8 ? 1u : 0u, ex = p.exact ? 0u : 1u, ka = static_cast<unsigned>(kern::KeyAccess::PanelU32);
                const unsigned mi = kern::mode_index(kern::MIDDLE);
                const bool tab_generic = p.first ? st.set->split[ks][ex][ka][0][mi][kern::d_slot(p.D)]==st.set->split[ks][ex][ka][0][mi][kern::kDGeneric]
                                                 : st.set->scatter[ks][ex][ka][0][mi][kern::d_slot(p.D)]==st.set->scatter[ks][ex][ka][0][mi][kern::kDGeneric];
                agree += st.generic==tab_generic ? 1 : 0;
                gen_n += st.generic ? 1 : 0;
            }
            const bool f = agree==blocked_n && blocked_n>0 && m.shape_steps.size()==ps.size();
            ok &= f;
            seen += "; MacStep::generic agrees with the table for " + std::to_string(agree) + " of the " + std::to_string(blocked_n)
                  + " blocked of " + std::to_string(ps.size()) + " shapes (" + std::to_string(gen_n) + " on the generic body)";
        }
        // today's layout: no shape steps, no schedule part in the line
        {
            const kern::MacPlan m0 = steps_of(kern::Backend::SCALAR, kern::NttEngine::HEXL, Q, {});
            const kern::MacPlan m1 = steps_of(kern::Backend::SCALAR, kern::NttEngine::HEXL, Q, { mid(8, 3, false) });
            const bool f = m0.shape_steps.empty() && m0.line(true, false).find("schedule shapes")==std::string::npos
                        && m1.line(true, false).find("schedule shapes (R4-3b): middle K=8 D=3 approximate: scatter blocks")!=std::string::npos;
            ok &= f;
            seen += std::string("; a plan without shapes has no schedule part in its line, one with a K = 8 shape lists it") + (f ? "" : " NOT");
        }
        snprintf(msg, sizeof(msg), "R4-3b per-shape plan: %s", seen.c_str());
        check(ok, msg);
    }
}

// T5 [kern-boot]: per mode one key generation with keep_poly_keys (P0 NAND and P2 NAND on one key set, p = 4 LUT on P2,
// two-key P2 NAND), then the same ciphertexts bootstrapped under hexl and every back end with blocks (rebind_kernels_for_test:
// a new plan and NTT engine over the kept keys, panels packed from them): the output ciphertexts are hash-identical.
// R4-3b (spec S4 4.2): the same for one key set per Stack A schedule (the build's, then [p2k]'s (a) and (b))
inline void test_kern_boot()
{
    printf("  [kern-boot] T5: the same ciphertexts bootstrapped under hexl and every back end (rebind_kernels_for_test): identical outputs\n");
    const kern::Caps caps = klt::hw_caps();
    std::vector<kern::Backend> bs = { kern::Backend::HEXL };
    for( kern::Backend b : klt::block_backends(caps) ) bs.push_back(b);
    std::string names;
    for( kern::Backend b : bs ) names += std::string(names.empty() ? "" : ", ") + kern::name(b);
    char msg[600];
    // the outputs of boot() under every back end, and what each back end's plan ran
    auto compare = [&](AmortizedScheme& s, const char* what, const std::function<Poly()>& boot) {
        std::vector<uint64_t> h;
        std::string err, notes;
        for( kern::Backend b : bs ) {
            try {
                s.rebind_kernels_for_test(b, &caps);
                const Poly out = boot();
                h.push_back(hash_words(out.data(), n));
                const kern::MacPlan& m = s.kernel_plan().mac;
                size_t blocked = 0;
                for( unsigned i=0; i<kern::kMacLayers; i++ ) blocked += m.blocked(static_cast<kern::MacLayer>(i)) ? 1 : 0;
                notes += std::string(notes.empty() ? "" : ", ") + kern::name(b) + " " + std::to_string(blocked) + "/7";
            } catch( const std::exception& e ) {
                if( err.empty() ) err = std::string(" (") + kern::name(b) + " threw: " + e.what() + ")";
                h.push_back(0);
            }
        }
        bool same = err.empty();
        for( size_t i=1; i<h.size(); i++ ) same &= h[i]==h[0];
        snprintf(msg, sizeof(msg), "%s: output hash %016llx under %s (layer types blocked: %s)%s", what, static_cast<unsigned long long>(h[0]),
                 same ? names.c_str() : "SOME back ends differ", notes.c_str(), err.c_str());
        check(same, msg);
        s.rebind_kernels_for_test(kern::Backend::HEXL, &caps);
    };
    const uint64_t delta_q = (q+2)/4;
    {
        AmortizedScheme s;
        s.set_keep_poly_keys(true);
        keygen_amortized(s);          // P0 keys and ksk_aut
        s.gen_bs_key_p2((Q+2)/4);     // P2 keys, kept
        Poly pt_a = generate_random_binary(n, q), pt_b = generate_random_binary(n, q);
        auto ct_a = s.encrypt(pt_a, delta_q), ct_b = s.encrypt(pt_b, delta_q);
        Poly ct = s.nand(ct_a, ct_b);
        compare(s, "P0 NAND (bootstrapping_ntt)", [&] { Poly c = ct; return s.bootstrapping_ntt(c); });
        compare(s, "P2 NAND (bootstrapping_p2)", [&] { Poly c = ct; return s.bootstrapping_p2(c); });
    }
    {
        const uint64_t p = 4;
        AmortizedScheme s;
        s.set_message_modulus(p);
        s.set_keep_poly_keys(true);
        KeygenSteps steps;
        steps.p2_keys = true;
        fit_test_noise(s);   // R4-4
        gen_amortized_keys(s, steps);
        const auto lut = s.make_lut(random_lut_table(p, false));
        Poly m = generate_random_message(n, q, p);
        Poly ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
        compare(s, "p = 4 LUT on the P2 path (bootstrapping_p2)", [&] { Poly c = ct; return s.bootstrapping_p2(c, lut); });
    }
    {
        AmortizedScheme s;
        s.set_two_key(true);
        s.set_keep_poly_keys(true);
        KeygenSteps steps;
        steps.two_key = [](AmortizedScheme& t) { t.gen_two_key_ksk(40.0); };
        steps.p2_keys = true;
        fit_test_noise(s);   // R4-4
        gen_amortized_keys(s, steps);
        Poly pt_a = generate_random_binary(n, q), pt_b = generate_random_binary(n, q);
        auto ct_a = s.encrypt(pt_a, delta_q), ct_b = s.encrypt(pt_b, delta_q);
        Poly ct = s.nand(ct_a, ct_b);
        compare(s, "two-key P2 NAND (bootstrapping_p2)", [&] { Poly c = ct; return s.bootstrapping_p2(c); });
    }
    // C1: key generation without keep_poly_keys under a back end with blocks (the hardware's widest, whatever NTRU_KERNELS says).
    // R4-3 (spec S4 3.C; recheck A4): decided per layer by the dispatch's predicate p2_blocked_rule under that plan: a layer
    // the plan runs blocked gets panels and gen_bs_key_p2 releases its Poly keys right after packing it; any other layer
    // keeps its Poly keys and has no panels. The expectation does not come from that predicate: the scheme keeps today's
    // layout here (tests::keygen_amortized), whose layers are exact K = 4 layers with gadget_Q (L = L_acc, the D of S3b's type
    // steps), so each one runs blocked iff the plan blocks its P2 layer type, as S3b's C1 expected (panels per type), and
    // p2_blocked_rule must say the same. Spec 3.P item 3: the per-layer release then equals S3b's whole-build rule (release
    // only when both P2 layer types of the build's K_0 form run blocked) on every plan that blocks both types or neither,
    // which every plan of the matrix and of the section-4.3 builds does; checked here too (on a plan that blocks only one
    // type the sizes line would differ from S3b's). A released layer keeps only its panels: the reference body and a rebind
    // to hexl refuse it, and the blocked P2 bootstrap still decrypts to NAND, the same bits as the P0 path of the same keys
    {
#ifdef P2_DERIVE_K0
        const bool der = true;
#else
        const bool der = false;
#endif
        const kern::Backend b = klt::block_backends(caps).back();
        AmortizedScheme s;
        s.rebind_kernels_for_test(b, &caps);   // before key generation: the plan the keys are made under
        keygen_amortized(s);
        s.gen_bs_key_p2((Q+2)/4);
        const kern::MacPlan& m = s.kernel_plan().mac;
        const p2::Schedule& S = s.p2_schedule();
        const auto& P2 = s.get_p2_layers();
        const bool b_first = m.blocked(kern::MacPlan::p2(true, der)), b_mid = m.blocked(kern::MacPlan::p2(false, der));
        const bool both = b_first && b_mid;   // S3b's whole-build rule
        bool ok = !s.keep_poly_keys() && S.is_default;
        size_t layers = 0, released = 0, blocked = 0, rule_differs = 0, rel_k = SIZE_MAX, rel_m = 0;
        for( size_t k=0; k<P2.size(); k++ ) {
            for( size_t l=0; l<P2[k].size(); l++ ) {
                const AmortizedScheme::P2Layer& key = P2[k][l];
                const p2::LayerShape& sh = S.layers.at(l);
                // S3b's per-type expectation for today's layout, independent of p2_blocked_rule
                const bool bl = sh.first ? b_first : b_mid;
                const bool rule = p2_blocked_rule(&m, sh, S.gadgets.at(sh.gadget), der)!=nullptr;
                layers++;
                blocked += bl ? 1 : 0;
                rule_differs += rule!=bl ? 1 : 0;
                const bool empty = std::all_of(key.onehot.begin(), key.onehot.end(), [](const std::vector<Poly>& v) { return v.empty(); })
                                && std::all_of(key.merged.begin(), key.merged.end(), [](const std::vector<Poly>& v) { return v.empty(); });
                released += key.poly_released ? 1 : 0;
                if( key.poly_released && rel_k==SIZE_MAX ) { rel_k = k; rel_m = l; }
                // panels where the plan runs the layer's type blocked (make_p2_layer packs those), released iff so
                ok &= key.poly_released==bl && empty==bl && key.has_panels()==bl && key.k0_derived==der && key.K==sh.K && key.sched_layer==l;
            }
        }
        ok &= rule_differs==0;
        const AmortizedScheme::P2KeyBytes bytes = s.p2_key_bytes();
        ok &= layers>0 && (released==layers ? bytes.poly==0 : bytes.poly>0) && (bytes.panels>0)==(blocked>0);
        std::string refusals;
        if( released ) {
            // the reference body (the layer's ring without a MAC plan) and a rebind to hexl need the Poly keys: both refuse,
            // naming the cause, before anything changes
            std::vector<uint64_t> acc(n*N, 0);
            BootContext ctx;
            AccRing ref = s.layer_ring(rel_m);
            ref.mac = nullptr;
            ref.eng = nullptr;
            const Poly zero(n, q);
            const bool body = throws_with([&] { s.p2_layer(ref, ctx, acc.data(), S.layers[rel_m], P2[rel_k][rel_m], rel_m==0 ? &zero : nullptr); },
                                          "released");
            const bool rebind = throws_with([&] { s.rebind_kernels_for_test(kern::Backend::HEXL, &caps); }, "released");
            ok &= body && rebind && s.kernel_plan().resolved==b;
            refusals = body ? "; the reference body refuses" : "; the reference body does NOT refuse";
            refusals += rebind ? ", a rebind to hexl refuses" : ", a rebind to hexl does NOT refuse";
        }
        // the blocked P2 bootstrap with the panels only: NAND, and the same bits as the P0 path (whose keys stay Poly rows)
        const uint64_t dq = (q+2)/4;
        Poly pt_a = generate_random_binary(n, q), pt_b = generate_random_binary(n, q);
        auto ct_a = s.encrypt(pt_a, dq), ct_b = s.encrypt(pt_b, dq);
        Poly ct = s.nand(ct_a, ct_b);
        Poly c1 = ct, c2 = ct;
        Poly bs0 = s.bootstrapping_ntt(c1), bs2 = s.bootstrapping_p2(c2);
        Poly f = s.get_sk();
        auto ph0 = poly_mul(bs0, f, n, q), ph2 = poly_mul(bs2, f, n, q);
        size_t wrong = 0;
        for( size_t i=0; i<n; i++ ) {
            const uint64_t gt = (pt_a[i] + pt_b[i])<2 ? 1 : 0;
            const uint64_t bit0 = ((4*ph0[i] + q/2)/q) % 2;
            const uint64_t bit2 = ((4*ph2[i] + q/2)/q) % 2;
            wrong += (bit2!=gt || bit0!=bit2) ? 1 : 0;
        }
        ok &= wrong==0;
        const bool s3b_same = both ? released==layers : released==0;   // S3b's whole-build rule on this plan
        ok &= s3b_same;
        char msg1[900];
        snprintf(msg1, sizeof(msg1), "key generation under %s without keep_poly_keys: %zu of %zu P2 layers released their Poly keys "
                 "after packing (today's layout; the plan blocks P2 layer 0: %s, layers m>=1: %s; expected: panels and released "
                 "iff the layer's type runs blocked, %zu layers; p2_blocked_rule %s; S3b's whole-build rule would release %s: %s), "
                 "panels %.2f MiB, Poly rows %.2f MiB%s; the P2 bootstrap on the panels decrypts to NAND like the P0 path (%zu of %zu "
                 "slots wrong)", kern::name(b), released, layers, b_first ? "yes" : "no", b_mid ? "yes" : "no", blocked,
                 rule_differs ? "DISAGREES" : "agrees on every layer", both ? "all" : "none", s3b_same ? "the same" : "DIFFERENT",
                 bytes.panels/1048576.0, bytes.poly/1048576.0, refusals.c_str(), wrong, static_cast<size_t>(n));
        check(ok, msg1);
    }

    // R4-3b (spec S4 4.2): one key set per Stack A schedule, bootstrapped under hexl and every back end with blocks
    // (rebind_kernels_for_test: the plan of each back end made with the schedule's shapes, panels of each layer's own shape
    // packed from the kept Poly keys): identical outputs. The schedules: the build's own (P2_SCHEDULE / ACC_DROP_BITS) when it
    // sets one, then the [p2k] schedules (a) Stack A and (b) with K = 8 layers of this l_pos (P2_DERIVE_K0 builds, which refuse
    // approximate and 3-bit layers: (d), an exact 2-bit schedule whose first layer has more digits than the build's gadget, a
    // derived exact K = 4 shape step). Two keys and the key switch at the raised Q' where the build sets KS_QBITS, else one key
    // and the key switch at q. These key generations draw from the RNG: in FIXED_SEED builds the groups after [kern-boot]
    // draw other keys than before R4-3b (their checks do not depend on which).
    {
        std::vector<std::pair<std::string, uint32_t>> scheds;
        if( *p2_schedule_spec || acc_drop_bits ) scheds.push_back({ p2_schedule_spec, acc_drop_bits });
#ifdef P2_DERIVE_K0
        const std::vector<std::string> specs = klt::p2k_specs(true);
#else
        const std::vector<std::string> specs = klt::p2k_specs(false);
#endif
        for( const std::string& sp : specs ) {
            if( std::find(scheds.begin(), scheds.end(), std::make_pair(sp, uint32_t(0)))==scheds.end() ) scheds.push_back({ sp, 0 });
        }
        if( scheds.empty() ) {
            printf("    skip: R4-3b key sets: no schedule for l_pos = %zu (test_schedules covers 7..11 bits) and none set by the build\n", l_pos);
        }
        const bool raised = ks_qbits!=0;
        for( const auto& [spec, drop] : scheds ) {
            AmortizedScheme s;
            if( raised ) {
                s.set_two_key(true);
                s.set_ks_modulus(ks_mod_for_bits(static_cast<int>(ks_qbits)));
            }
            s.set_keep_poly_keys(true);
            fit_test_noise(s);   // R4-4
            KeygenSteps steps;
            steps.p2_keys = true;
            const std::string sp = spec;
            const uint32_t db = drop;
            steps.p2_schedule = [sp, db](AmortizedScheme& t) { t.set_p2_schedule(sp, db); };
            if( raised ) steps.two_key = [](AmortizedScheme& t) { t.gen_two_key_ksk(40.0); };
            gen_amortized_keys(s, steps);
            Poly pt_a = generate_random_binary(n, q), pt_b = generate_random_binary(n, q);
            auto ct_a = s.encrypt(pt_a, delta_q), ct_b = s.encrypt(pt_b, delta_q);
            const Poly ct = s.nand(ct_a, ct_b);
            const p2::Schedule& S = s.p2_schedule();
            std::vector<uint64_t> h;
            std::string err, notes;
            // R4-3b review (coverage): every one-hot layer runs the step of a plan made here with the schedule's shapes
            // (computed from the layers, not by kernel_shape()): first the production plan (set_p2_schedule's re-plan,
            // before any rebind; under hexl both sides are the reference body), then each back end after the rebind
            std::vector<kern::P2Shape> pshapes;
            for( size_t m=0; m<S.layers.size(); m++ ) {
                if( S.layers[m].tail ) continue;
                const AccRing r = s.layer_ring(m);
                const kern::P2Shape p = p2_mac_shape(S.layers[m], *r.g, s.get_p2_layers()[0][m].k0_derived);
                if( std::find(pshapes.begin(), pshapes.end(), p)==pshapes.end() ) pshapes.push_back(p);
            }
            kern::Shape osh = s.kernel_plan().shape;
            osh.p2_shapes = pshapes;
            std::string wrong;
            auto layers_as_planned = [&](const kern::Plan& op, const std::string& under) {
                for( size_t m=0; m<S.layers.size() && wrong.empty(); m++ ) {
                    if( S.layers[m].tail ) continue;
                    const AccRing r = s.layer_ring(m);
                    const bool der = s.get_p2_layers()[0][m].k0_derived;
                    const kern::MacStep* st = r.p2_blocked(S.layers[m], *r.g, der);
                    const kern::MacStep* want = klt::expected_p2_step(op.mac, S.layers[m], *r.g, der);
                    if( !klt::same_step(st, want) ) {
                        wrong = "; " + under + ", layer " + std::to_string(m) + ": dispatch " + klt::step_name(st)
                              + ", the plan with the schedule's shapes " + klt::step_name(want);
                    }
                }
            };
            try {
                const kern::Plan& kp = s.kernel_plan();
                layers_as_planned(kern::make_plan(kp.requested, "[kern-boot] the schedule's shapes", kp.caps, kp.Q, kp.N, osh),
                                  std::string("production plan (") + kern::name(kp.resolved) + ")");
            } catch( const std::exception& e ) {
                if( err.empty() ) err = std::string(" (production plan check threw: ") + e.what() + ")";
            }
            for( kern::Backend b : bs ) {
                try {
                    s.rebind_kernels_for_test(b, &caps);
                    Poly c = ct;
                    const Poly out = s.bootstrapping_p2(c);
                    h.push_back(hash_words(out.data(), n));
                    layers_as_planned(kern::make_plan(b, "[kern-boot] the schedule's shapes", caps, Q, N, osh), kern::name(b));
                    // the layers this back end's plan runs blocked (the dispatch's predicate), and its shape steps
                    size_t blocked = 0, onehot = 0;
                    for( size_t m=0; m<S.layers.size(); m++ ) {
                        if( S.layers[m].tail ) continue;
                        onehot++;
                        const AccRing r = s.layer_ring(m);
                        blocked += r.p2_blocked(S.layers[m], *r.g, s.get_p2_layers()[0][m].k0_derived) ? 1 : 0;
                    }
                    notes += std::string(notes.empty() ? "" : ", ") + kern::name(b) + " " + std::to_string(blocked) + "/" + std::to_string(onehot);
                } catch( const std::exception& e ) {
                    if( err.empty() ) err = std::string(" (") + kern::name(b) + " threw: " + e.what() + ")";
                    h.push_back(0);
                }
            }
            bool same = err.empty();
            for( size_t i=1; i<h.size(); i++ ) same &= h[i]==h[0];
            try { s.rebind_kernels_for_test(kern::Backend::HEXL, &caps); } catch( const std::exception& e ) { same = false; err += e.what(); }
            err = wrong + err;
            char m8[1100];
            snprintf(m8, sizeof(m8), "R4-3b P2 NAND under schedule %s%s%s (%s, key switch at %s): output hash %016llx under %s (one-hot layers "
                     "blocked: %s)%s", spec.empty() ? "(today's layout)" : spec.c_str(), drop ? ", ACC_DROP_BITS=" : "",
                     drop ? std::to_string(drop).c_str() : "", raised ? "two keys" : "one key", raised ? "Q'" : "q",
                     static_cast<unsigned long long>(h.empty() ? 0 : h[0]), same ? names.c_str() : "SOME back ends differ", notes.c_str(), err.c_str());
            check(same && wrong.empty(), m8);
        }
    }
}

namespace pbt {

using u128 = unsigned __int128;
const u128 kTwo62 = u128(1) << 62;

// an exact gadget of L digits that covers Q: balanced widths (at most 30 bits each for L >= 1, Q < 2^30)
inline std::vector<uint32_t> widths_for(size_t L, uint64_t Qm)
{
    const uint32_t bits = static_cast<uint32_t>(std::bit_width(Qm - 1));
    std::vector<uint32_t> w(L, bits / static_cast<uint32_t>(L));
    for( size_t j=0; j<bits % L; j++ ) w[j]++;
    return w;
}

// a ring at another modulus: HEXL's NTT, the NTT tables, a gadget of L digits, and an engine of the
// kernel back ends (none: HEXL's NTT)
struct TestRing {
    uint64_t Qm;
    intel::hexl::NTT hexl;
    NttTables tab;
    helper::Gadget g;
    TestRing(uint64_t Q_, size_t L) : Qm(Q_), hexl(N, Q_), g(helper::init_gadget_widths(widths_for(L, Q_), Q_)) { tab.init(hexl, N, Q_); }
    // R4-3: a ring with a given gadget of Q_ (exact or approximate, e.g. helper::gadget_tag('A', 4, Q_)); its plan is
    // planned for the gadget's operand rows (rows() = L)
    TestRing(uint64_t Q_, const helper::Gadget& g_) : Qm(Q_), hexl(N, Q_), g(g_) { tab.init(hexl, N, Q_); }
    AccRing ring(const kern::AccNtt* eng) {
        AccRing r;
        r.Q = Qm;
        r.red = helper::LazyReducer(Qm);
        r.g = &g;
        r.tab = &tab;
        r.hexl = &hexl;
        r.eng = eng;
        r.ref = kern::plan_reference(Qm, g.L, g.L, 4);
        return r;
    }
};

inline uint64_t powmod(uint64_t x, uint64_t e, uint64_t m)
{
    uint64_t r = 1 % m;
    while( e ) { if( e & 1 ) r = static_cast<uint64_t>(u128(r)*x % m); x = static_cast<uint64_t>(u128(x)*x % m); e >>= 1; }
    return r;
}

// the largest L in 1..cap with pred(L), 0 if none
template <class F>
inline size_t last_true(size_t cap, F&& pred) { size_t r = 0; for( size_t L=1; L<=cap; L++ ) if( pred(L) ) r = L; return r; }

}  // namespace pbt

inline void test_p4b_bounds(AmortizedScheme& scheme)
{
    using pbt::u128;
    using pbt::kTwo62;
    namespace kb = kern::bounds;
    const kern::Caps caps = kern::detect();
    const bool run_ifma = caps.hw_ifma() && caps.built_ifma, run_u32 = caps.hw_avx512() && caps.built_avx512;
    printf("  [p4b-bounds] the reference path's sums at Q >= 2^26 (design_presets 3.5): bounds at their boundaries, inner_product_lazy, "
           "the P2 layers at rings of each Q (HEXL%s%s), reducers up to 2^30.4\n", run_ifma ? ", IFMA52" : "", run_u32 ? ", U32" : "");
    const std::vector<uint64_t> Qs = { 106524673, 203274241, 403150849, 872132609 };
    bool primes = true;
    for( uint64_t Qm : Qs ) primes &= intel::hexl::IsPrime(Qm) && Qm % 2048==1;
    check(primes, "the [p4b-bounds] moduli 106524673 (2^26.67), 203274241 (2^27.60), 403150849 (2^28.59), 872132609 (2^29.70) are primes = 1 mod 2048");

    // ---- (1) every bound at its boundary, recomputed here in u128 (the first step past it fails)
    struct Thresholds { uint64_t T; size_t L4, L1, Ld; };
    std::vector<Thresholds> th;
    for( uint64_t Qm : Qs ) {
        const u128 q2 = u128(Qm - 1)*(Qm - 1);
        Thresholds t{};
        // the chunk of inner_product_lazy: T products plus a reduced value fit, T + 1 do not
        t.T = kb::max_sum_terms(Qm, 1);
        bool ok = u128(t.T)*q2 + Qm < kTwo62 && u128(t.T + 1)*q2 + Qm >= kTwo62;
        // inner_product_lazy: one reduction up to L = T, the chunked loop (chunk T) from T + 1
        ok &= kb::ip_lazy_ok(t.T, Qm) && !kb::ip_lazy_ok(t.T + 1, Qm) && helper::ip_lazy_chunk(t.T, Qm)==0
              && helper::ip_lazy_chunk(t.T + 1, Qm)==t.T;
        // src_per_reduce(L): s sources of L products on top of a reduced value fit, s + 1 do not (F12(d))
        for( size_t L=1; L<=64; L++ ) {
            const uint64_t s = kb::src_per_reduce(L, Qm);
            ok &= u128(s)*L*q2 + Qm < kTwo62 && u128(s + 1)*L*q2 + Qm >= kTwo62;
        }
        t.L4 = pbt::last_true(1024, [&](size_t L) { return kb::src_per_reduce(L, Qm)>=4; });
        t.L1 = pbt::last_true(1024, [&](size_t L) { return kb::src_per_reduce(L, Qm)>=1; });
        // the unreduced K_0 derivation: its largest output Q - 1 + 3 L Q^2 + 3 L (Q-1)^2 stays below 2^62 up to Ld
        auto unred = [&](size_t L) { return u128(Qm) + u128(3)*L*Qm*Qm + u128(3)*L*q2 < kTwo62; };
        t.Ld = pbt::last_true(1024, [&](size_t L) { return kb::derived_k0_unreduced_ok(L, Qm); });
        ok &= t.Ld>=1 ? unred(t.Ld) && !unred(t.Ld + 1) && !kb::derived_k0_unreduced_ok(t.Ld + 1, Qm) : !unred(1);
        // the plan follows the bounds: in place below 4 sources per reduction, refused at 0, reduced derivation past
        // Ld; a layer body with K = 8 one-hot keys (critique F12(c)) reduces in place below 8 (L8 + 1: 4 <= spr < 8)
        const size_t L8 = pbt::last_true(1024, [&](size_t L) { return kb::src_per_reduce(L, Qm)>=8; });
        for( size_t L : { size_t(1), t.L4, t.L4 + 1, t.L1, t.L1 + 1, t.Ld, t.Ld + 1, L8, L8 + 1 } ) {
            if( L==0 ) continue;
            const kern::RefPlan p = kern::plan_reference(Qm, L, L, 4);
            ok &= p.spr==kb::src_per_reduce(L, Qm) && p.in_place(false, 4)==(p.spr<4) && p.derived_unreduced==(L<=t.Ld)
                  && p.in_place(true, 4)==(!p.derived_unreduced && p.spr<4) && p.in_place(false, 8)==(p.spr<8)
                  && kern::ref_refusal(p, kern::RefStage::P2_MIDDLE_STORED).empty()==(p.spr>=1)
                  && kern::ref_refusal(p, kern::RefStage::P2_MIDDLE_DERIVED).empty()==(p.derived_unreduced || p.spr>=1)
                  && (!p.derived_unreduced || p.k3==static_cast<uint64_t>(u128(3)*L*Qm*Qm));
        }
        th.push_back(t);
        char msg[512];
        snprintf(msg, sizeof(msg), "Q=%lu: inner_product_lazy reduces once up to L=%lu and every %lu products from L=%lu; src_per_reduce >= 4 "
                 "(one reduction per output) up to L=%zu, in place below, >= 1 up to L=%zu (refused above); the unreduced K_0 derivation up to "
                 "L=%zu (reduced above); each in u128 at the boundary and one step past it, and the plan (kern::plan_reference) agrees",
                 static_cast<unsigned long>(Qm), static_cast<unsigned long>(t.T), static_cast<unsigned long>(t.T),
                 static_cast<unsigned long>(t.T + 1), t.L4, t.L1, t.Ld);
        check(ok, msg);
    }
    {
        // layer 0: 4 (Q-1)^2 < 2^62 holds at Q = 2^30 and fails at 2^30 + 1; the sign step's (Q-1)(2Q-1) < 2^62
        // at its largest Q (found by bisection) and one above; the design's 6L(Q-1)^2+Q for the derived K_0
        // against the exact bound over the moduli and L = 1..64
        const uint64_t q30 = uint64_t(1) << 30;
        bool ok = kb::layer0_ok(4, q30) && !kb::layer0_ok(4, q30 + 1) && u128(4)*(q30 - 1)*(q30 - 1) < kTwo62 && u128(4)*q30*q30>=kTwo62;
        uint64_t lo = q30, hi = uint64_t(1) << 31;   // sign_step_ok(lo), !sign_step_ok(hi)
        ok &= kb::sign_step_ok(lo) && !kb::sign_step_ok(hi);
        while( hi - lo>1 ) { const uint64_t mid = lo + (hi - lo)/2; (kb::sign_step_ok(mid) ? lo : hi) = mid; }
        ok &= u128(lo - 1)*(2*u128(lo) - 1) < kTwo62 && u128(lo)*(2*u128(lo) + 1)>=kTwo62;
        const kern::RefPlan p0 = kern::plan_reference(q30 + 1, 4, 4, 4), ps = kern::plan_reference(lo + 1, 4, 4, 4);
        ok &= kern::ref_refusal(p0, kern::RefStage::P2_LAYER0).find("4 (Q-1)^2 < 2^62 fails")!=std::string::npos
              && kern::ref_refusal(ps, kern::RefStage::P0_SIGN).find("(Q-1)(2Q-1) < 2^62 fails")!=std::string::npos
              && kern::ref_refusal(kern::plan_reference(lo, 4, 4, 4), kern::RefStage::P0_SIGN).empty();
        size_t differ = 0;
        for( uint64_t Qm : Qs ) for( size_t L=1; L<=64; L++ ) differ += kb::derived_k0_unreduced_ok(L, Qm)!=(u128(6)*L*(Qm - 1)*(Qm - 1) + Qm < kTwo62);
        // a modulus where counting the reduced residue as a term (critique F12(d)) changes the count: at
        // 140086388 (not prime: arithmetic only) 234 products fit on a residue below Q, 235 only on 0
        const uint64_t Qf = 140086388;
        const u128 qf2 = u128(Qf - 1)*(Qf - 1);
        ok &= kb::src_per_reduce(1, Qf)==234 && kb::max_sum_terms(Qf, 1)==234 && u128(234)*qf2 + Qf < kTwo62
              && u128(235)*qf2 + Qf>=kTwo62 && u128(235)*qf2<kTwo62;
        char msg[640];
        snprintf(msg, sizeof(msg), "layer 0: 4(Q-1)^2 < 2^62 at Q = 2^30, not at 2^30+1 (the plan refuses the layer there); sign step: "
                 "(Q-1)(2Q-1) < 2^62 up to Q = %lu (2^%.4f), refused at %lu; F12(d): at Q = 140086388 the reduced residue counted as "
                 "a term leaves 234 products, not 235; the design's 6L(Q-1)^2+Q and the exact derived bound disagree at %zu of the %zu "
                 "(Q, L) above", static_cast<unsigned long>(lo), std::log2(static_cast<double>(lo)),
                 static_cast<unsigned long>(lo + 1), differ, Qs.size()*64);
        check(ok, msg);
    }

    // ---- (2) inner_product_lazy on both sides of its boundary, against the term-by-term mul_mod_u64 sums: all
    // operands Q-1 (the largest sums) and random ones, with and without an addend, and in place: out over a[0],
    // over a[L-1] (the P0 sign step's extra product ACC NTT(X^a) with out = ACC, which the chunked loop reads in
    // its last chunk: reviewer finding R-R1), over a middle operand and over the addend
    for( size_t qi=0; qi<Qs.size(); qi++ ) {
        const uint64_t Qm = Qs[qi], T = th[qi].T;
        const helper::LazyReducer red(Qm);
        std::mt19937_64 gen(Qm ^ 0x1b0);
        // 4T + 8 products of Q-1 exceed 2^64: there one reduction at the end would wrap, so only the chunked loop is right
        std::vector<size_t> Ls = { 1, 4, 15, T - 1, T, T + 1, T + 2, 2*T + 3, 4*T + 8 };
        std::sort(Ls.begin(), Ls.end());
        Ls.erase(std::unique(Ls.begin(), Ls.end()), Ls.end());
        const size_t len = 256, Lmax = Ls.back();
        std::vector<uint64_t> A(Lmax*len), B(Lmax*len), add(len), out(len), expect(len);
        std::vector<const uint64_t*> a(Lmax), b(Lmax);
        bool ok = true;
        std::string paths, bad;
        static const char* const kUse[] = { "out", "out+add", "out=a[0]", "out=a[L-1]", "out=a[L/2]", "out=add" };
        for( size_t L : Ls ) {
            for( int pat=0; pat<2; pat++ ) {
                for( auto& x : A ) x = pat==0 ? Qm - 1 : gen() % Qm;
                for( auto& x : B ) x = pat==0 ? Qm - 1 : gen() % Qm;
                for( auto& x : add ) x = pat==0 ? Qm - 1 : gen() % Qm;
                for( size_t j=0; j<L; j++ ) { a[j] = A.data() + j*len; b[j] = B.data() + j*len; }
                for( int use=0; use<6; use++ ) {
                    const bool with_add = use==1 || use==5;
                    for( size_t k=0; k<len; k++ ) {
                        uint64_t e = with_add ? add[k] : 0;
                        for( size_t j=0; j<L; j++ ) e = (e + mul_mod_u64(A[j*len + k], B[j*len + k], Qm)) % Qm;
                        expect[k] = e;
                    }
                    bool same;
                    if( use<2 ) {
                        helper::inner_product_lazy(out.data(), a.data(), b.data(), L, with_add ? add.data() : nullptr, len, red);
                        same = out==expect;
                    } else if( use<5 ) {
                        // out is a copy of operand row j, passed as that operand too
                        const size_t j = use==2 ? 0 : use==3 ? L - 1 : L/2;
                        std::vector<uint64_t> io(A.begin() + j*len, A.begin() + (j + 1)*len);
                        a[j] = io.data();
                        helper::inner_product_lazy(io.data(), a.data(), b.data(), L, nullptr, len, red);
                        same = io==expect;
                        a[j] = A.data() + j*len;
                    } else {
                        std::vector<uint64_t> io(add);
                        helper::inner_product_lazy(io.data(), a.data(), b.data(), L, io.data(), len, red);
                        same = io==expect;
                    }
                    ok &= same;
                    if( !same ) bad += " L=" + std::to_string(L) + " " + kUse[use] + (pat==0 ? " (all Q-1)" : " (random)");
                }
            }
            const uint64_t c = helper::ip_lazy_chunk(L, Qm);
            ok &= (c==0)==(L<=T) && (c==0 || c==T);
            paths += (paths.empty() ? "" : ", ") + std::string("L=") + std::to_string(L) + (c ? " chunked" : " once");
        }
        const std::string msg = "Q=" + std::to_string(Qm) + ": inner_product_lazy == term-by-term mul_mod_u64 sums (all Q-1 and random "
                                "operands, with and without an addend, in place over a[0], a[L-1] (the sign step), a middle operand and "
                                "the addend; at L = 4T+8 one reduction would wrap 2^64): " + paths + (bad.empty() ? "" : "; WRONG:" + bad);
        check(ok, msg.c_str());
    }

    // ---- (3) the P2 layers of this scheme's code at a ring of each modulus, against the term-by-term model
    intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), work(n*N);
    Poly scaled(n, q);
    {
        std::mt19937_64 g0(0x5ca1ed);
        for( size_t s=0; s<n; s++ ) scaled[s] = g0() % (2*N);
    }
    const size_t A1 = par::layer_align(AmortizedScheme::kBlockS, 4, n/2);
    std::vector<ThreadCase> cases = { { 1, par::Sched::Dynamic, 1, false }, { 1, par::Sched::Dynamic, 7, true },
                                      { 1, par::Sched::Dynamic, static_cast<int>(n/A1), false } };
    if( par::threads_enabled() ) cases.push_back({ 4, par::Sched::Dynamic, static_cast<int>(n/A1), false });   // a real team of 4
    for( size_t qi=0; qi<Qs.size(); qi++ ) {
        const uint64_t Qm = Qs[qi];
        const Thresholds& t = th[qi];
        // L around the boundaries that fall in 1..15 (the most digits a gadget has), and 1, 4, 15
        std::vector<size_t> Ls = { 1, 4, 15 };
        for( size_t L : { t.L4, t.L4 + 1, t.L1, t.L1 + 1, t.Ld, t.Ld + 1 } ) if( L>=1 && L<=15 ) Ls.push_back(L);
        for( size_t L=1; L<=15; L++ ) if( kb::src_per_reduce(L, Qm)==2 ) { Ls.push_back(L); break; }   // the first L with spr = 2
        std::sort(Ls.begin(), Ls.end());
        Ls.erase(std::unique(Ls.begin(), Ls.end()), Ls.end());
        std::mt19937_64 gen(Qm ^ 0x9b4);
        for( auto& x : src ) x = gen() % Qm;
        std::string seen, refused;
        bool ok = true;
        for( size_t L : Ls ) {
            pbt::TestRing tr(Qm, L);
            std::vector<std::unique_ptr<kern::AccNtt>> engines;
            if( run_ifma ) engines.push_back(std::make_unique<kern::AccNtt>(tr.hexl, kern::Arith::IFMA52));
            if( run_u32 && kb::fwd_final_ok(Qm, 32) && kb::fwd_mult_ok(Qm, 32) ) engines.push_back(std::make_unique<kern::AccNtt>(tr.hexl, kern::Arith::U32));
            const AccRing R = tr.ring(nullptr);
            for( int derived=0; derived<2; derived++ ) {
                const auto key = lm::random_layer(1, L, derived==1, Qm, gen, true);   // keys in [Q - Q/16, Q)
                const std::string refusal = kern::ref_refusal(R.ref, derived ? kern::RefStage::P2_MIDDLE_DERIVED : kern::RefStage::P2_MIDDLE_STORED);
                if( !refusal.empty() ) {
                    BootContext ctx;
                    std::string what;
                    try { scheme.p2_layer2(R, ctx, work.data(), 1, key); } catch( const std::runtime_error& e ) { what = e.what(); }
                    const bool good = what.find("L (Q-1)^2 + Q < 2^62")!=std::string::npos && what.find("fail")!=std::string::npos;
                    ok &= good;
                    refused += (refused.empty() ? "" : ", ") + std::string("L=") + std::to_string(L) + (derived ? " derived" : " stored")
                             + (good ? " refused" : " NOT REFUSED AS EXPECTED");
                    continue;
                }
                lm::layer2(R, src.data(), ref.data(), 1, key);
                bool same = true, below = true;
                auto run = [&](const AccRing& Re, const ThreadCase& c) {
                    BootContext ctx;
                    apply_case(ctx, c);
                    same &= !fresh_then_stale(ctx, [&](bool stale) {
                        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                        scheme.p2_layer2(Re, ctx, work.data(), 1, key);
                        // every partial sum a fresh run leaves in its rows (the workspace's head, ring and product rows,
                        // and the seam rows' head and tail sums) stays below the reducer's bound 2^62: without the
                        // in-place reductions the ring rows of L = 2..6 at 872132609 reach 4 L (Q-1)^2 > 2^62
                        if( !stale ) {
                            for( const auto& tw : ctx.ws ) for( uint64_t x : tw.p2 ) below &= x<(uint64_t(1) << 62);
                            for( uint64_t x : ctx.seams ) below &= x<(uint64_t(1) << 62);
                            // where the plan does not reduce a seam's two partial sums first, the fix-up adds them
                            // unreduced: head + its predecessor's tail must be below 2^62 too (seam rows as
                            // AmortizedScheme::seam_row lays them out: slot, head/tail, row u of K-1 = 3)
                            if( !Re.ref.in_place(derived==1, 4) && !ctx.plans.empty() ) {
                                const par::LayerPlan& pl = ctx.plans.back();
                                auto seam = [&](const par::Piece& pc, bool tail, size_t u) {
                                    return ctx.seams.data() + ((static_cast<size_t>(pc.seam)*2 + (tail ? 1 : 0))*3 + u)*N;
                                };
                                for( const auto& pc : pl.pieces ) {
                                    if( pc.whole ) continue;
                                    for( size_t u=0; u<3; u++ ) {
                                        const uint64_t* h = seam(pc, false, u);
                                        const uint64_t* tl = seam(pl.pieces[pc.pred], true, u);
                                        for( size_t k=0; k<N; k++ ) below &= u128(h[k]) + tl[k] < kTwo62;
                                    }
                                }
                            }
                        }
                        return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                    });
                };
                for( const auto& c : cases ) run(R, c);
                for( const auto& e : engines ) run(tr.ring(e.get()), cases[1]);
                ok &= same && below;
                const kern::RefPlan& p = R.ref;
                seen += (seen.empty() ? "" : "; ") + std::string("L=") + std::to_string(L) + (derived ? " derived " : " stored ")
                      + (derived && p.derived_unreduced ? "unreduced" : derived ? "reduced" : "")
                      + (p.in_place(derived==1, 4) ? std::string(derived ? ", " : "") + "in place every " + std::to_string(p.spr)
                                                : std::string(derived ? "" : "once"))
                      + (same && below ? "" : " FAILED");
            }
        }
        // layer 0 at the largest L of the list: its P_v by inner_product_lazy (chunked where L > T), four products per output
        {
            const size_t L = Ls.back();
            pbt::TestRing tr(Qm, L);
            const AccRing R = tr.ring(nullptr);
            for( int derived=0; derived<2; derived++ ) {
                const auto key = lm::random_layer(0, L, derived==1, Qm, gen, true);
                lm::layer0(R, src.data(), ref.data(), scaled, key);
                bool same = true;
                for( const auto& c : cases ) {
                    BootContext ctx;
                    apply_case(ctx, c);
                    same &= !fresh_then_stale(ctx, [&](bool) {
                        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                        scheme.p2_layer0(R, ctx, work.data(), scaled, key);
                        return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                    });
                }
                ok &= same;
                seen += "; layer 0 L=" + std::to_string(L) + (derived ? " derived" : " stored") + (helper::ip_lazy_chunk(L, Qm) ? " (chunked P_v)" : "")
                      + (same ? "" : " FAILED");
            }
        }
        const std::string msg = "Q=" + std::to_string(Qm) + ": P2 layer 1 (and layer 0) at a ring of this modulus, owners 1, 7 reversed, "
                                + std::to_string(n/A1) + (par::threads_enabled() ? " (and on a real team of 4)" : "")
                                + ", fresh and stale, HEXL" + (run_ifma ? " + IFMA52" : "")
                                + (run_u32 && kb::fwd_final_ok(Qm, 32) ? " + U32" : "") + " engines: memcmp-equal to the term-by-term "
                                "model, every workspace and seam row left below 2^62: " + seen + (refused.empty() ? "" : "; " + refused);
        check(ok, msg.c_str());
    }

    // ---- (3b) the P0 sign step of this scheme's code at a ring (reviewer finding R-R1): its inner product has L + 1
    // terms, the last one ACC NTT(X^a) with out = ACC. At 872132609 (T = 6) L = 5 reduces once, L = 6 and 15 take
    // the chunked loop; at 1416849409 (2^30.4, T = 2; layer 0 is refused there, the sign step is not) every L >= 2
    // is chunked; at the largest prime = 1 mod 2048 with (Q-1)(2Q-1) < 2^62 the step runs, at the next one it is
    // refused before any row is computed. Owners 1, 7 reversed, n/A (and a real team of 4), fresh and stale rows,
    // HEXL's NTT and the IFMA52 engine (U32 refuses these moduli), accumulators in the top sixteenth of [0, Q),
    // some zero exponents (the skip rule), against the term-by-term model.
    {
        const uint64_t Q304 = kt::ntt_prime_from(static_cast<uint64_t>(std::ldexp(std::pow(2.0, 0.4), 30)));
        uint64_t Qsign = (uint64_t(1518500250)/2048)*2048 + 1;   // the largest prime = 1 mod 2048 the sign step takes
        while( !intel::hexl::IsPrime(Qsign) ) Qsign -= 2048;
        const uint64_t Qover = kt::ntt_prime_from(Qsign + 1);     // the next one
        Poly sc(n, q);
        {
            std::mt19937_64 g0(0x51e9);
            for( size_t s=0; s<n; s++ ) sc[s] = (s % 97==5) ? 0 : g0() % (2*N);
        }
        struct SignCase { uint64_t Qm; std::vector<size_t> Ls; };
        const std::vector<SignCase> scs = { { Qs[3], { 5, 6, 15 } }, { Q304, { 2, 15 } }, { Qsign, { 2 } } };
        for( const auto& sc0 : scs ) {
            const uint64_t Qm = sc0.Qm;
            std::mt19937_64 gen(Qm ^ 0x5197);
            for( auto& x : src ) x = Qm - 1 - gen() % (Qm/16);
            bool ok = kb::sign_step_ok(Qm);
            std::string seen;
            for( size_t L : sc0.Ls ) {
                pbt::TestRing tr(Qm, L);
                std::vector<std::unique_ptr<kern::AccNtt>> engines;
                if( run_ifma ) engines.push_back(std::make_unique<kern::AccNtt>(tr.hexl, kern::Arith::IFMA52));
                if( run_u32 && kb::fwd_final_ok(Qm, 32) ) engines.push_back(std::make_unique<kern::AccNtt>(tr.hexl, kern::Arith::U32));
                const AccRing R = tr.ring(nullptr);
                const auto bsk = lm::random_rows(L, Qm, gen, true);
                lm::sign_step(R, src.data(), ref.data(), sc, bsk);
                bool same = true;
                auto run = [&](const AccRing& Re, const ThreadCase& c) {
                    BootContext ctx;
                    apply_case(ctx, c);
                    same &= !fresh_then_stale(ctx, [&](bool) {
                        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                        scheme.sign_rotate_ntt(Re, ctx, work.data(), sc, bsk);
                        return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                    });
                };
                for( const auto& c : cases ) run(R, c);
                for( const auto& e : engines ) run(tr.ring(e.get()), cases[1]);
                ok &= same;
                const uint64_t chunk = helper::ip_lazy_chunk(L + 1, Qm);
                seen += (seen.empty() ? "" : ", ") + std::string("L=") + std::to_string(L)
                      + (chunk ? " chunked (a reduction every " + std::to_string(chunk) + " products)" : std::string(" once"))
                      + (same ? "" : " FAILED");
            }
            std::string msg = "Q=" + std::to_string(Qm) + ": the P0 sign step at a ring of this modulus (L + 1 products, out = ACC = the "
                              "last operand), owners 1, 7 reversed, " + std::to_string(n/A1) + (par::threads_enabled() ? " (and on a real team of 4)" : "")
                            + ", fresh and stale, HEXL" + (run_ifma ? " + IFMA52" : "") + ": memcmp-equal to the term-by-term model: " + seen;
            if( Qm==Qsign ) {
                // one prime further the step is refused, with the violated inequality, before any row is computed
                pbt::TestRing tr(Qover, 2);
                const AccRing R = tr.ring(nullptr);
                const auto bsk = lm::random_rows(2, Qover, gen);
                BootContext ctx;
                std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                const bool refused = throws_with([&] { scheme.sign_rotate_ntt(R, ctx, work.data(), sc, bsk); }, "(Q-1)(2Q-1) < 2^62 fails");
                const bool untouched = std::memcmp(work.data(), src.data(), n*N*sizeof(uint64_t))==0;
                ok &= !kb::sign_step_ok(Qover) && refused && untouched;
                msg += "; the largest such prime with (Q-1)(2Q-1) < 2^62; at the next one, " + std::to_string(Qover) + ", the step is "
                     + (refused && untouched ? "refused before any row is computed" : "NOT REFUSED AS EXPECTED");
            }
            check(ok, msg.c_str());
        }
    }

    // ---- (4) up to 2^30.4: LazyReducer, mul_u32, the modulus switch, HEXL's NTT
    {
        const uint64_t Q304 = kt::ntt_prime_from(static_cast<uint64_t>(std::ldexp(std::pow(2.0, 0.4), 30)));
        uint64_t Qtop = ((uint64_t(1) << 31)/2048)*2048 + 1;   // the largest prime = 1 mod 2048 below 2^31
        while( Qtop>(uint64_t(1) << 31) || !intel::hexl::IsPrime(Qtop) ) Qtop -= 2048;
        std::vector<uint64_t> Ms = Qs;
        Ms.push_back(Q304);
        bool red_ok = true, mul_ok = true;
        size_t values = 0;
        for( uint64_t Qm : { Qs[0], Qs[1], Qs[2], Qs[3], Q304, Qtop } ) {
            const helper::LazyReducer red(Qm);
            std::mt19937_64 gen(Qm ^ 0x4ed);
            const uint64_t lim = (uint64_t(1) << 62) - 1, kmax = lim/Qm;
            std::vector<uint64_t> xs = { 0, 1, Qm - 1, Qm, Qm + 1, 2*Qm - 1, lim };
            auto around = [&](uint64_t k) { for( uint64_t d=0; d<=4; d++ ) { const u128 x = u128(k)*Qm + d; if( x>=2 && x - 2<=lim ) xs.push_back(static_cast<uint64_t>(x - 2)); } };
            for( uint64_t k=1; k<=2000 && k<=kmax; k++ ) { around(k); around(kmax + 1 - k); }
            for( unsigned j=0; j<63 && (uint64_t(1) << j)<=kmax; j++ ) around(uint64_t(1) << j);
            for( int i=0; i<200000; i++ ) xs.push_back(gen() & lim);
            for( uint64_t x : xs ) red_ok &= red.reduce(x)==x % Qm;
            values += xs.size();
            // mul_u32 on operands below 2^32: the residues, the sign step's value below 2Q, 2^32 - 1
            const uint64_t ops[] = { 0, 1, Qm - 1, 2*Qm - 1, (uint64_t(1) << 31) - 1, uint64_t(1) << 31, (uint64_t(1) << 32) - 1 };
            for( uint64_t x : ops ) for( uint64_t y : ops ) mul_ok &= u128(helper::mul_u32(x, y))==u128(x)*y;
            for( int i=0; i<10000; i++ ) { const uint64_t x = gen() >> 32, y = gen() >> 32; mul_ok &= u128(helper::mul_u32(x, y))==u128(x)*y; }
        }
        // the modulus switch (double) from each modulus to q and the Q' table (2^22..2^30): round(x' new/old) for the
        // centred x', exact (128-bit) unless within 2^-21 of a tie, where either neighbour is allowed
        size_t mis = 0, near = 0, other = 0, tried = 0;
        std::vector<uint64_t> targets = { q };
        for( unsigned b=22; b<=30; b++ ) targets.push_back(ks_mod_for_bits(b));
        for( uint64_t old : Ms ) {
            std::mt19937_64 gen(old ^ 0x5e7);
            for( uint64_t nw : targets ) {
                std::vector<uint64_t> xs = { 0, 1, 2, (old - 1)/2, (old + 1)/2, old - 2, old - 1 };
                for( uint64_t k=0; k<200; k++ ) {   // inputs next to a rounding tie: x' new/old near k + 1/2
                    const uint64_t x = static_cast<uint64_t>((u128(2*k + 1)*old + nw)/(2*nw));
                    for( uint64_t d : { x - 1, x, x + 1 } ) if( d<old ) xs.push_back(d);
                }
                // the closest a value gets to a tie: 2 x new = +-j (mod old) puts x new/old at j/(2 old) from one (j odd)
                const uint64_t inv2n = pbt::powmod(static_cast<uint64_t>(u128(2*nw) % old), old - 2, old);
                for( uint64_t j=1; j<=41; j+=2 ) {
                    const uint64_t x = static_cast<uint64_t>(u128(j)*inv2n % old);
                    xs.push_back(x);
                    xs.push_back(old - x);
                }
                for( int i=0; i<2000; i++ ) xs.push_back(gen() % old);
                Poly in(xs.size(), old), out(xs.size(), nw);
                for( size_t i=0; i<xs.size(); i++ ) in[i] = xs[i];
                scheme.modulusSwitching(out, in, nw);
                for( size_t i=0; i<xs.size(); i++ ) {
                    const __int128 xc = xs[i]>old/2 ? static_cast<__int128>(xs[i]) - old : static_cast<__int128>(xs[i]);
                    const __int128 num = 2*xc*static_cast<__int128>(nw) + old, den = 2*static_cast<__int128>(old);
                    __int128 yf = num/den;                                  // floor((x' new/old) + 1/2)
                    if( num % den!=0 && num<0 ) yf -= 1;
                    const __int128 r2 = num - yf*den;                       // distance to the rounding step, units 1/den
                    // just above a tie the double may round down (yf - 1), just below the next one up (yf + 1)
                    const bool above = static_cast<double>(r2)<std::ldexp(static_cast<double>(den), -21);
                    const bool below = static_cast<double>(den - r2)<std::ldexp(static_cast<double>(den), -21);
                    auto canon = [&](__int128 y) { y %= static_cast<__int128>(nw); if( y<0 ) y += nw; return static_cast<uint64_t>(y); };
                    const uint64_t got = out[i];
                    tried++;
                    if( above || below ) {
                        near++;
                        if( got!=canon(yf) ) { other++; if( got!=canon(above ? yf - 1 : yf + 1) ) mis++; }
                    }
                    else if( got!=canon(yf) ) mis++;
                    if( got>=nw ) mis++;
                }
            }
        }
        // HEXL's NTT at each modulus and at 2^30.4: inverse(forward(a)) = a, and the negacyclic product
        // NTT^-1(NTT(a) NTT(b)) = a b mod (X^N + 1, Q) (schoolbook in 128 bits); the NTT tables accept its roots
        bool ntt_ok = true;
        for( uint64_t Qm : Ms ) {
            intel::hexl::NTT h(N, Qm);
            NttTables tab;
            try { tab.init(h, N, Qm); } catch( const std::exception& ) { ntt_ok = false; continue; }
            std::mt19937_64 gen(Qm ^ 0x77);
            std::vector<uint64_t> a(N), b(N), fa(N), fb(N), c(N), back(N);
            for( int trial=0; trial<2; trial++ ) {
                for( size_t k=0; k<N; k++ ) { a[k] = trial ? Qm - 1 : gen() % Qm; b[k] = gen() % Qm; }
                h.ComputeForward(fa.data(), a.data(), 1, 1);
                h.ComputeInverse(back.data(), fa.data(), 1, 1);
                ntt_ok &= back==a;
                h.ComputeForward(fb.data(), b.data(), 1, 1);
                for( size_t k=0; k<N; k++ ) fa[k] = mul_mod_u64(fa[k], fb[k], Qm);
                h.ComputeInverse(c.data(), fa.data(), 1, 1);
                std::vector<u128> pos(N, 0), neg(N, 0);
                for( size_t i=0; i<N; i++ ) for( size_t j=0; j<N; j++ ) {
                    const u128 pr = u128(a[i])*b[j];
                    if( i + j<N ) pos[i + j] += pr; else neg[i + j - N] += pr;
                }
                for( size_t k=0; k<N; k++ ) ntt_ok &= c[k]==static_cast<uint64_t>((pos[k] % Qm + Qm - neg[k] % Qm) % Qm);
            }
        }
        char msg[640];
        snprintf(msg, sizeof(msg), "up to 2^30.4 (Q = %lu = 2^%.3f; reducers also at %lu = 2^%.4f): LazyReducer == x mod Q on %zu values below "
                 "2^62 %s; mul_u32 exact on operands below 2^32 %s; modulus switch to q and Q' (2^22..2^30) on %zu inputs: %zu wrong "
                 "(%zu within 2^-21 of a tie, %zu of them on the other neighbour); HEXL's NTT round trip and negacyclic product %s",
                 static_cast<unsigned long>(Q304), std::log2(static_cast<double>(Q304)), static_cast<unsigned long>(Qtop),
                 std::log2(static_cast<double>(Qtop)), values, red_ok ? "ok" : "WRONG", mul_ok ? "ok" : "WRONG", tried, mis, near,
                 other, ntt_ok ? "ok" : "WRONG");
        check(red_ok && mul_ok && mis==0 && ntt_ok, msg);
    }
}


//---------------------------
//   R4-0: FIXED_SEED
//---------------------------

// The samplers keep one stream each for the whole process, so the key sets of one run differ
// (FAILURE_PROBABILITY with FAIL_KEYS > 1 needs that), also when every stream has a fixed seed.
inline void test_seed()
{
#ifdef NTRU_FIXED_SEED
    printf("  [seed] FIXED_SEED=%s: two key generations in one process give different keys\n",
           NTRU_SEED_STRING(NTRU_FIXED_SEED));
    AmortizedScheme a, b;
    keygen_amortized(a);
    keygen_amortized(b);
    const bool bsk = std::memcmp(a.get_bsk_sgn()[0][0].get_ntt_data(), b.get_bsk_sgn()[0][0].get_ntt_data(),
                                 N*sizeof(uint64_t))!=0;
    const bool ksk = std::memcmp(a.ksk_ntt(0, 0), b.ksk_ntt(0, 0), n*sizeof(uint32_t))!=0;
    check(!equal(a.get_sk(), b.get_sk()) && !equal(a.get_acc_sk(), b.get_acc_sk()) && bsk && ksk,
          "the second key set differs from the first (f, f_Q, BSK, KSK)");
#endif
}

//---------------------------
//   R4-3 (Stack A): the approximate accumulator gadget
//---------------------------

namespace approx {

// every field of two gadgets equal
inline bool same_gadget(const helper::Gadget& a, const helper::Gadget& b) {
    return a.mat==b.mat && a.base==b.base && a.L==b.L && a.logb==b.logb && a.mask==b.mask && a.thres==b.thres
        && a.offmod==b.offmod && a.drop==b.drop && a.width==b.width && a.shift==b.shift && a.kind==b.kind;
}

// the offset O = 2^(W-1) + sum_j 2^(w_j-1) 2^s_j mod `mod` and the shifts s_j = W + sum_{i<j} w_i of an APPROX_ACC
// gadget, from its dropped bits and kept widths only (design_stacka 2.1), not from its offmod / shift fields
inline uint64_t offset_mod(const helper::Gadget& g, uint64_t mod, std::vector<uint32_t>* shifts = nullptr) {
    uint64_t O = uint64_t(1) << (g.drop-1), pos = g.drop;
    if( shifts ) shifts->clear();
    for( uint32_t w : g.width ) {
        if( shifts ) shifts->push_back(static_cast<uint32_t>(pos));
        O += (uint64_t(1) << (w-1)) << pos;
        pos += w;
    }
    return O % mod;
}

// what check_digits() found for one gadget
struct DigitStats {
    size_t values = 0, ties = 0;      // residues checked; ties among them (x + O = 0 mod 2^W)
    bool range = true;                // every digit a residue in [-2^(w_j-1), 2^(w_j-1))
    bool bound = true;                // |eps| <= 2^(W-1)
    bool tie_iff = true;              // |eps| = 2^(W-1) for the ties and only for them
    bool tie_even = true;             // a tie leaves an even kept part
    bool kept = true;                 // the kept part is floor(t / 2^W) (minus one for a tie with it odd)
    double s1 = 0, s2 = 0;            // sum eps and eps^2 over the uniform sample
    size_t count = 0;
};

// T1: the L kept digits d_j of the residues xs by gadget_decompose_raw (APPROX_ACC gadget g, modulus mod, j0 = 0),
// against design_stacka 2.1 with O and s_j recomputed here: x = sum_j 2^s_j d_j + eps (mod mod) with |eps| <=
// 2^(W-1); the kept part T = sum_j (d_j + 2^(w_j-1)) 2^(s_j-W) is floor(t / 2^W) for t = (x + O) mod `mod`, minus
// one for a tie (t = 0 mod 2^W) with floor(t / 2^W) odd, so a tie ends at an even T and |eps| = 2^(W-1), and no
// other residue reaches |eps| = 2^(W-1). The first n_stat residues are the uniform sample of the moments of eps.
inline void check_digits(const helper::Gadget& g, uint64_t mod, const std::vector<uint64_t>& xs, size_t n_stat, DigitStats& st)
{
    const size_t L = g.L;
    const uint64_t W = g.drop, low = (uint64_t(1) << W) - 1;
    const int64_t M = int64_t(1) << (W-1), smod = static_cast<int64_t>(mod);
    std::vector<uint32_t> s;
    const uint64_t Om = offset_mod(g, mod, &s);
    const size_t chunk = size_t(1) << 15;
    std::vector<uint64_t> out(L*chunk), tmp(chunk);
    for( size_t i0=0; i0<xs.size(); i0+=chunk ) {
        const size_t len = std::min(chunk, xs.size()-i0);
        helper::gadget_decompose_raw(out.data(), xs.data()+i0, len, mod, g, 0, tmp.data());
        for( size_t k=0; k<len; k++ ) {
            const uint64_t x = xs[i0+k];
            bool in_range = true;
            int64_t sum = 0;   // sum_j 2^s_j d_j: below 2^62 in magnitude for digits in range
            uint64_t T = 0;
            for( size_t j=0; j<L; j++ ) {
                const uint64_t r = out[j*len+k];
                const int64_t d = (r>mod/2) ? static_cast<int64_t>(r)-smod : static_cast<int64_t>(r);
                const int64_t h = int64_t(1) << (g.width[j]-1);
                in_range = r<mod && d>=-h && d<h;
                if( !in_range ) break;
                sum += d*(int64_t(1) << s[j]);
                T += static_cast<uint64_t>(d+h) << (s[j]-W);
            }
            st.range &= in_range;
            if( !in_range ) continue;
            int64_t e = (static_cast<int64_t>(x) - sum) % smod;   // eps, centred
            if( e<0 ) e += smod;
            if( e>smod/2 ) e -= smod;
            uint64_t t = x + Om;
            t -= (t>=mod) ? mod : 0;
            const bool tie = (t & low)==0;
            st.bound    &= (e>=-M && e<=M);
            st.tie_iff  &= (tie==(e==M || e==-M));
            st.tie_even &= (!tie || (T & 1)==0);
            st.kept     &= (T==(t >> W) - (tie ? ((t >> W) & 1) : 0));
            st.ties     += tie ? 1 : 0;
            if( i0+k<n_stat ) { st.s1 += static_cast<double>(e); st.s2 += static_cast<double>(e)*static_cast<double>(e); st.count++; }
        }
        st.values += len;
    }
}

}  // namespace approx

// T1 [approx] (spec S4 3.A, 4.1): APPROX_ACC gadgets A3..A6 at the build's Q and at 108,986,369 / 203,274,241 (the F3
// and U32 edge moduli), ACC_DROP_BITS's form of gadget_Q and the most kept digits (15): 4M uniform residues, the edge
// values (0, 1, 2, Q-1, Q-2, Q/2, the rounding boundaries x = k 2^W - O + {-1, 0, 1} and x = k 2^W + {-1, 0, 1}) and
// every tie (all t = k 2^W < Q): digits in range, x = sum_j g_j d_j + eps (mod Q) with |eps| <= 2^(W-1), the ties (and
// only they) at |eps| = 2^(W-1) with an even kept part; |mean eps| < 4 sigma / sqrt(count) and E[eps^2] / gamma2(W) in
// [0.99, 1.01]. Then the construction errors (W = 0 is the exact gadget, W >= bit_width(Q-1), w = 0, coverage, 62
// bits, D + 1 > kMaxTerms), balanced_widths and gadget_tag, and the consumers that refuse APPROX_ACC.
inline void test_approx_decomposition(const AmortizedScheme& scheme)
{
    printf("  [approx] T1: approximate accumulator gadgets: mean-zero rounding (ties to even), digits, construction errors, "
           "refusals\n");
    using helper::Gadget;
    char msg[512];

    // balanced widths (the twin of noise_model.balanced_widths) at the three moduli of the test matrix
    struct Bal { uint64_t mod; size_t L; std::vector<uint32_t> w; };
    const Bal bal[] = { {25417729, 3, {9,8,8}},    {25417729, 4, {7,6,6,6}},    {25417729, 5, {5,5,5,5,5}},    {25417729, 6, {5,4,4,4,4,4}},
                        {108986369, 3, {9,9,9}},   {108986369, 4, {7,7,7,6}},   {108986369, 5, {6,6,5,5,5}},   {108986369, 6, {5,5,5,4,4,4}},
                        {203274241, 3, {10,9,9}},  {203274241, 4, {7,7,7,7}},   {203274241, 5, {6,6,6,5,5}},   {203274241, 6, {5,5,5,5,4,4}} };
    bool bal_ok = true;
    for( const auto& b : bal ) bal_ok &= (helper::balanced_widths(b.mod, b.L)==b.w);
    check(bal_ok, "balanced_widths: L = 3..6 at Q = 25,417,729 / 108,986,369 / 203,274,241 (e.g. 7,6,6,6 at VAR8, L = 4)");

    // the fields of A4 and E4 at VAR8's Q
    {
        const uint64_t Q8 = 25417729;
        const Gadget a = helper::gadget_tag('A', 4, Q8), e = helper::gadget_tag('E', 4, Q8);
        const bool a_ok = a.kind==Gadget::APPROX_ACC && a.drop==7 && a.L==3 && a.width==std::vector<uint32_t>{6,6,6}
            && a.shift==std::vector<uint32_t>{7,13,19} && a.mat==std::vector<uint64_t>{1ULL<<7, 1ULL<<13, 1ULL<<19}
            && a.offmod==((1ULL<<6) + (32ULL<<7) + (32ULL<<13) + (32ULL<<19)) % Q8
            && a.base==0 && a.logb==0 && a.mask==0 && a.thres==0 && a.rows()==3 && a.j0()==0 && a.fwd()==3
            && helper::gadget_str(a)=="{~7|6,6,6}" && helper::gadget_name(a)=="APPROX_ACC gadget {~7|6,6,6}";
        const bool e_ok = approx::same_gadget(e, helper::init_gadget_widths({7,6,6,6}, Q8)) && e.kind==Gadget::EXACT
            && helper::gadget_str(e)=="{7,6,6,6}" && e.rows()==4 && e.j0()==1 && e.fwd()==3;
        check(a_ok && e_ok, "VAR8: A4 = {~7|6,6,6} (drop 7, shifts 7,13,19, offset 2^6 + sum_j 2^(w_j-1) 2^s_j, base 0; 3 rows, "
              "3 forward NTTs; named \"APPROX_ACC gadget {~7|6,6,6}\"); E4 = init_gadget_widths({7,6,6,6}) (EXACT, \"{7,6,6,6}\")");
    }

    // the gadgets whose digits are checked
    struct Case { std::string name; Gadget g; uint64_t mod; size_t n_stat; };
    std::vector<Case> cases;
    std::vector<uint64_t> mods = { Q };
    for( uint64_t m : { uint64_t(108986369), uint64_t(203274241) } ) if( m!=Q ) mods.push_back(m);
    for( uint64_t m : mods ) {
        for( size_t L=3; L<=6; L++ ) cases.push_back({ "A" + std::to_string(L), helper::gadget_tag('A', L, m), m, size_t(1) << 22 });
    }
    const Gadget& gQ = scheme.gadget_Q;
    if( gQ.L>=2 ) {
        cases.push_back({ "ACC_DROP_BITS=" + std::to_string(gQ.width[0]) + " form of gadget_Q " + helper::gadget_str(gQ),
                          helper::init_gadget_widths(std::vector<uint32_t>(gQ.width.begin()+1, gQ.width.end()), Q, gQ.width[0]),
                          Q, size_t(1) << 22 });
        // the gadget the run time gives the untagged P2 layers under ACC_DROP_BITS=W (include/Schedule.h; with an empty
        // P2_SCHEDULE: today's layout)
        const p2::Schedule sd = p2::Schedule::parse("", Q, l_pos, gQ, gQ.width[0]);
        const p2::Schedule st = p2::Schedule::today(l_pos, gQ);
        bool same_layers = sd.layers.size()==st.layers.size();
        for( size_t m=0; m<sd.layers.size() && same_layers; m++ ) {
            same_layers &= sd.layers[m].k==st.layers[m].k && sd.layers[m].bit_offset==st.layers[m].bit_offset && sd.layers[m].gadget==0;
        }
        check(sd.gadgets.size()==1 && approx::same_gadget(sd.gadgets[0], cases.back().g) && same_layers && !sd.is_default
              && st.is_default && approx::same_gadget(st.gadgets[0], gQ),
              "Schedule::parse(\"\", Q, l_pos, gadget_Q, W) (ACC_DROP_BITS=W alone): this form on today's layers, which "
              "Schedule::today() lays out with gadget_Q");
    } else {
        printf("    skip: gadget_Q %s has one digit: ACC_DROP_BITS has no form at this build's gadget\n", helper::gadget_str(gQ).c_str());
    }
    const uint32_t B = static_cast<uint32_t>(std::bit_width(Q-1));
    if( B>=16 ) {
        cases.push_back({ "15 kept digits of 1 bit", helper::init_gadget_widths(std::vector<uint32_t>(15, 1), Q, B-15), Q, size_t(1) << 20 });
    }

    std::mt19937_64 gen(29);
    for( const auto& c : cases ) {
        const Gadget& g = c.g;
        const uint64_t m = c.mod, W = g.drop, top = (m-1) >> W;   // the ties t = k 2^W < m: k = 0..top
        std::vector<uint32_t> s;
        const uint64_t Om = approx::offset_mod(g, m, &s);
        bool fields = g.kind==Gadget::APPROX_ACC && g.offmod==Om && g.shift==s && g.rows()==g.L && g.j0()==0 && g.fwd()==g.L;
        for( size_t j=0; j<g.L && fields; j++ ) fields &= (g.mat[j]==(uint64_t(1) << s[j]));
        std::vector<uint64_t> xs(c.n_stat);
        for( auto& x : xs ) x = gen() % m;
        for( uint64_t x : { uint64_t(0), uint64_t(1), uint64_t(2), m-1, m-2, m/2, m/2+1 } ) xs.push_back(x);
        std::vector<uint64_t> ks = { 0, 1, 2, 3, top/2, top-1, top };
        for( int i=0; i<57; i++ ) ks.push_back(gen() % (top+1));
        for( uint64_t k : ks ) {
            for( uint64_t d : { m-1, uint64_t(0), uint64_t(1) } ) {   // -1, 0, +1
                const uint64_t t = ((k << W) + d) % m;
                xs.push_back((t + m - Om) % m);   // (x + O) mod m = t: next to a rounding boundary
                xs.push_back(t);                  // x = k 2^W + d
            }
        }
        const size_t n_edges = xs.size() - c.n_stat;
        for( uint64_t k=0; k<=top; k++ ) xs.push_back(((k << W) + m - Om) % m);   // every tie
        approx::DigitStats st;
        approx::check_digits(g, m, xs, c.n_stat, st);

        snprintf(msg, sizeof(msg), "%s %s at Q=%lu: %zu residues (%zu uniform, %zu edge values, all %lu ties): fields, digits "
                 "in range, |eps| <= 2^%lu, |eps| = 2^%lu exactly at the ties, ties to an even kept part",
                 c.name.c_str(), helper::gadget_str(g).c_str(), m, st.values, c.n_stat, n_edges, top+1, W-1, W-1);
        check(fields && st.range && st.bound && st.tie_iff && st.tie_even && st.kept && st.ties>=top+1 && st.values==xs.size(), msg);
        const double n_s = static_cast<double>(st.count), mean = st.s1/n_s, ex2 = st.s2/n_s;
        const double sd = std::sqrt(std::max(0.0, ex2 - mean*mean)), lim = 4.0*sd/std::sqrt(n_s), ratio = ex2/noise::gamma2(static_cast<uint32_t>(W));
        snprintf(msg, sizeof(msg), "%s at Q=%lu, %zu uniform residues: mean eps %.4f (|mean| < 4 sigma/sqrt(n) = %.4f), "
                 "E[eps^2]/gamma2(%lu) = %.5f (in [0.99, 1.01])", c.name.c_str(), m, st.count, mean, lim, W, ratio);
        check(st.count==c.n_stat && std::fabs(mean)<lim && ratio>=0.99 && ratio<=1.01, msg);
    }

    // construction errors at the build's Q: each names the gadget (spec S4 3.A)
    const std::vector<uint32_t> b4 = helper::balanced_widths(Q, 4);
    check(approx::same_gadget(helper::init_gadget_widths(b4, Q, 0), helper::init_gadget_widths(b4, Q))
          && helper::init_gadget_widths(b4, Q, 0).kind==Gadget::EXACT,
          "W = 0: init_gadget_widths(widths, Q, 0) is today's exact gadget (every field equal), never an APPROX_ACC one");
    auto refused = [&](const std::vector<uint32_t>& w, uint32_t drop, const char* why) {
        const std::string name = "APPROX_ACC gadget " + helper::approx_acc_str(drop, w);
        return throws_with([&]{ helper::init_gadget_widths(w, Q, drop); }, name.c_str())
            && throws_with([&]{ helper::init_gadget_widths(w, Q, drop); }, why);
    };
    check(refused({1}, B, "must be in 1..") && !throws_with([&]{ helper::init_gadget_widths({1}, Q, B-1); }, ""),
          "W >= bit_width(Q-1) refused (it would drop every bit); W = bit_width(Q-1) - 1 with one 1-bit digit accepted");
    check(refused({0, 30}, 1, "digit width must be in [1,30] (got 0)") && refused({31}, 1, "digit width must be in [1,30] (got 31)"),
          "a kept digit of 0 or 31 bits refused");
    check(refused({B-2}, 1, "must cover log2(mod)") && refused({}, 5, "no kept digit"),
          "W + sum w < bit_width(Q-1) refused (the gadget would not cover Q); no kept digit refused");
    check(refused({30, 30}, 3, "too large"), "W + sum w > 62 refused");
    if( B>=17 ) {
        check(refused(std::vector<uint32_t>(16, 1), B-16, "too many gadget digits"),
              "16 kept digits refused (D + 1 > kMaxTerms = 16); 15 are accepted (checked above)");
    }
    check(throws_with([&]{ helper::balanced_widths(Q, 0); }, "must be >= 1")
          && throws_with([&]{ helper::balanced_widths(Q, B+1); }, "cannot split")
          && helper::balanced_widths(Q, B)==std::vector<uint32_t>(B, 1),
          "balanced_widths: L = 0 and L > bit_width(Q-1) refused; L = bit_width(Q-1) gives 1-bit digits");
    check(throws_with([&]{ helper::gadget_tag('A', 1, Q); }, "A1: an approximate gadget needs L >= 2")
          && throws_with([&]{ helper::gadget_tag('Z', 4, Q); }, "unknown gadget kind 'Z'")
          && throws_with([&]{ helper::gadget_tag('E', 16, Q); }, "too many gadget digits")
          && approx::same_gadget(helper::gadget_tag('E', 4, Q), helper::init_gadget_widths(b4, Q))
          && approx::same_gadget(helper::gadget_tag('A', 4, Q), helper::init_gadget_widths({b4[1], b4[2], b4[3]}, Q, b4[0])),
          "gadget_tag: E<L> = the balanced exact gadget, A<L> = it without its lowest digit; A1, an unknown kind and E16 refused");

    // the consumers: fold_key and gadget_decomposition refuse APPROX_ACC; gadget_decompose_raw takes j0 = 0 only; its
    // check accepts the fields init_gadget_widths builds and nothing else
    const Gadget a4 = helper::gadget_tag('A', 4, Q);
    std::vector<Poly> vec = create_poly_vector(a4.L, N, Q);
    std::vector<uint64_t> raw(std::max(gQ.L, a4.L)*N), tmp(N), src(N, 1);
    check(throws_with([&]{ helper::gadget_decomposition(vec, Poly(N, Q), a4); }, "APPROX_ACC gadget")
          && throws_with([&]{ AmortizedScheme::fold_key(vec, a4, Q, true); }, "APPROX_ACC gadget"),
          "gadget_decomposition and fold_key refuse an APPROX_ACC gadget and name it");
    check(throws_with([&]{ helper::gadget_decompose_raw(raw.data(), src.data(), N, Q, a4, 1, tmp.data()); }, "got j0 = 1")
          && throws_with([&]{ helper::gadget_decompose_raw(raw.data(), src.data(), N, Q, a4, 2, tmp.data()); }, "got j0 = 2"),
          "gadget_decompose_raw throws for j0 != 0 with an APPROX_ACC gadget");
    Gadget relabelled = gQ, moved = a4, based = a4;
    relabelled.kind = Gadget::APPROX_ACC;   // drop 0
    moved.shift[0] = 0;                     // shift[0] != drop
    based.base = 8;
    check(!throws_with([&]{ helper::gadget_decompose_raw_check(a4); }, "")
          && throws_with([&]{ helper::gadget_decompose_raw_check(relabelled); }, "relabelled APPROX_ACC with drop 0")
          && throws_with([&]{ helper::gadget_decompose_raw_check(moved); }, "not an approximate accumulator gadget")
          && throws_with([&]{ helper::gadget_decompose_raw_check(based); }, "not an approximate accumulator gadget"),
          "gadget_decompose_raw_check accepts a built APPROX_ACC gadget, refuses a relabelled drop-0 copy of gadget_Q and "
          "copies with shift[0] != W or a base");
}

// T2 [approx] (spec S4 4.1, 3.E): ep_ntt with an approximate gadget (A3, A4, A5 at the build's Q; the key unfolded: every
// kept digit is an operand row) against a coefficient-domain reference: the kept digits of INTT(d_hat) by
// gadget_decompose_raw (j0 = 0), their NTT (HEXL), the products with the key's rows and the sum mod Q in 128 bits, plus
// the addend (a CMux step) or the extra product (the sign step); 20 inputs per gadget, bit-exact, under hexl and every back
// end with blocks (rebind_kernels_for_test on a scheme without keys, as [kern-layer] (5)): an approximate gadget takes no
// single block in S4a (blocked_step's exact-gadget rule), so the reference path runs under every plan, with the plan's
// NTT engine for the decomposition.
inline void test_approx_ep(AmortizedScheme& scheme)
{
    printf("  [approx] T2: ep_ntt with an approximate gadget == the coefficient-domain reference (decompose, NTT, multiply, sum mod Q)\n");
    const kern::Caps caps = klt::hw_caps();
    std::vector<kern::Backend> bs = { kern::Backend::HEXL };
    for( kern::Backend b : klt::block_backends(caps) ) bs.push_back(b);
    auto& engine = scheme.get_engine_Q();
    AmortizedScheme t;   // no keys: its plan is rebound per back end; ep_ntt takes the key and the gadget as arguments
    std::mt19937_64 gen(0x5432a7);
    constexpr int kInputs = 20;
    std::string names;
    for( kern::Backend b : bs ) { names += names.empty() ? "" : ", "; names += kern::name(b); }
    char msg[512];
    for( size_t Lt : { size_t(3), size_t(4), size_t(5) } ) {
        const helper::Gadget g = helper::gadget_tag('A', Lt, Q);
        const size_t R = g.rows();
        const std::vector<Poly> key = random_ntt_rows(R, gen);
        // the inputs (d_hat, addend, extra product's rows) and the reference outputs: the kept digits of INTT(d_hat) (HEXL),
        // their NTT (HEXL), the products with the key's rows, the extra term, summed in 128 bits and reduced once
        std::vector<std::vector<uint64_t>> d_hat(kInputs), add(kInputs), xa(kInputs), xb(kInputs), expect(kInputs);
        std::vector<uint64_t> coeff(N), tmp(N), raw(R*N), out(N);
        for( int i=0; i<kInputs; i++ ) {
            for( auto* v : { &d_hat[i], &add[i], &xa[i], &xb[i] } ) { v->resize(N); for( auto& x : *v ) x = gen() % Q; }
            const int form = i % 3;   // 0: no extra term, 1: an addend (CMux), 2: an extra product (sign step)
            engine.ComputeInverse(coeff.data(), d_hat[i].data(), 1, 1);
            helper::gadget_decompose_raw(raw.data(), coeff.data(), N, Q, g, 0, tmp.data());
            for( size_t j=0; j<R; j++ ) engine.ComputeForward(raw.data() + j*N, raw.data() + j*N, 1, 1);
            expect[i].resize(N);
            for( size_t k=0; k<N; k++ ) {
                unsigned __int128 sum = 0;
                for( size_t j=0; j<R; j++ ) sum += static_cast<unsigned __int128>(raw[j*N + k])*key[j].get_ntt_data()[k];
                if( form==1 ) sum += add[i][k];
                if( form==2 ) sum += static_cast<unsigned __int128>(xa[i][k])*xb[i][k];
                expect[i][k] = static_cast<uint64_t>(sum % Q);
            }
        }
        bool ok = true;
        std::string bad;
        size_t runs = 0;
        for( kern::Backend b : bs ) {
            t.rebind_kernels_for_test(b, &caps);
            for( int i=0; i<kInputs; i++ ) {
                const int form = i % 3;
                std::fill(out.begin(), out.end(), 0);
                t.ep_ntt(out.data(), d_hat[i].data(), key, g, form==1 ? add[i].data() : nullptr, form==2 ? xa[i].data() : nullptr,
                         form==2 ? xb[i].data() : nullptr);
                runs++;
                if( out!=expect[i] ) {
                    ok = false;
                    if( bad.empty() ) {
                        char where[128];
                        snprintf(where, sizeof(where), " (first difference: %s, input %d)", kern::name(b), i);
                        bad = where;
                    }
                }
            }
        }
        t.rebind_kernels_for_test(kern::Backend::HEXL, &caps);
        snprintf(msg, sizeof(msg), "A%zu %s (%zu rows, %zu forward NTTs per source): %d inputs (none / addend / extra product), %zu runs "
                 "under %s: ep_ntt == the coefficient-domain reference%s", Lt, helper::gadget_str(g).c_str(), R, g.fwd(), kInputs, runs,
                 names.c_str(), bad.c_str());
        check(ok, msg);
    }
}


//---------------------------
//   R4-3 (Stack A): P2 schedules and their layers ([p2k]; spec S4 4.1)
//---------------------------

namespace p2k {

// every field of two reference plans equal
inline bool same_ref(const kern::RefPlan& a, const kern::RefPlan& b)
{
    return a.Q==b.Q && a.L==b.L && a.L_aut==b.L_aut && a.K==b.K && a.reducer==b.reducer && a.ip_chunk==b.ip_chunk
        && a.ip_once_acc==b.ip_once_acc && a.ip_once_sign==b.ip_once_sign && a.ip_once_aut==b.ip_once_aut && a.spr==b.spr
        && a.derived_unreduced==b.derived_unreduced && a.k3==b.k3 && a.layer0==b.layer0 && a.sign==b.sign;
}

// the 7010691 oracles (p2_layer0_ref / p2_layer2_ref) are exact where 7010691 ran ([threads] T2's rule): layer 0 while
// 4 (Q-1)^2 < 2^62, a derived K_0 below Q = 2^26, a stored one while four sources' L products fit 2^62
inline bool oracle_ok(size_t layer, bool derived, size_t L)
{
    return layer==0 ? kern::bounds::layer0_ok(4, Q) : (derived ? Q<(uint64_t(1) << 26) : kern::bounds::src_per_reduce(L, Q)>=4);
}

// gen_gadget_matrix() as gen_amortized_keys() calls it for a scheme whose key switch stays at q (the gadget at q in a
// KS_QBITS build)
inline void gadget_matrix(AmortizedScheme& t)
{
    const bool at_q = ks_qbits!=0 && !t.ks_raised();
    t.gen_gadget_matrix(at_q ? paper_ks_bq : amortized_bq, at_q ? paper_ks_dropq : amortized_dropq, acc_gadget_widths, aut_gadget_widths);
}

// today's layout as a P2_SCHEDULE text for these bits: 2,2,...[,1]
inline std::string twos(size_t bits)
{
    std::string s;
    for( size_t i=0; i<bits/2; i++ ) { s += s.empty() ? "" : ","; s += "2"; }
    if( bits % 2 ) { s += s.empty() ? "" : ","; s += "1"; }
    return s;
}

}  // namespace p2k

// T6 [p2k] (spec S4 4.1, 3.P items 2-4 and 6): today's schedule through the generalised code is today's. A key
// generation without P2_SCHEDULE / ACC_DROP_BITS (set_keep_poly_keys(true): the oracles read the Poly keys) has
// Schedule::today() with gadget_Q (layers, shifts, digits, EncV, rows); layer_ring(m) is acc_ring() (gadget values,
// reference plan, MAC plan, engines); every layer and digit through p2_layer at layer_ring(m) and through the wrappers
// p2_layer0 / p2_layer2 is memcmp-equal to the _ref oracle (or, where the oracle does not take the build's Q, the
// term-by-term model), K_0 as the build stores it (and stored too in P2_DERIVE_K0 builds); the P2 bootstrap's output
// equals a bootstrap composed of the _ref layers, cmux_layer_ntt_ref and finalize_ntt_ref; and the model: budget()
// without layers equals today's P2 formula, and today's schedule as per-layer terms gives the same E_p2 within 1e-12
// (critique F12(g)).
inline void test_p2k_default()
{
    printf("  [p2k] T6: today's schedule through the generalised code == today's (schedule, rings, layers vs the _ref oracles, "
           "bootstrap, model)\n");
#ifdef P2_DERIVE_K0
    const bool der = true;
#else
    const bool der = false;
#endif
    char msg[1024];
    AmortizedScheme s;
    s.set_keep_poly_keys(true);
    fit_test_noise(s);   // R4-4: the build's noise unless wider than 2p^2 (VAR16+)
    KeygenSteps steps;
    steps.p2_keys = true;
    gen_amortized_keys(s, steps);
    const p2::Schedule& S = s.p2_schedule();
    const size_t a = (l_pos+1)/2;
    const bool tail = (l_pos+1)%2!=0;
    const size_t L = s.gadget_Q.L;

    // (a) the schedule: today's layout 2,2,...[,1] with one gadget, gadget_Q
    {
        bool ok = S.is_default && S.text.empty() && S.gadgets.size()==1 && approx::same_gadget(S.gadgets[0], s.gadget_Q)
               && S.layers.size()==a + (tail ? 1 : 0) && S.onehot_layers()==a && S.has_tail()==tail && !S.any_approx() && !S.any_k3()
               && s.p2_layers2()==a && s.p2_has_last()==tail && s.get_p2_layers().size()==hamming && s.get_p2_layers()[0].size()==a
               && s.get_p2_last().size()==hamming && (s.get_ksk_aut().size()==(tail ? s.l_aut : 0));
        std::string shifts;
        for( size_t m=0; ok && m<S.layers.size(); m++ ) {
            const p2::LayerShape& l = S.layers[m];
            const bool is_tail = tail && m+1==S.layers.size();
            const uint32_t b = m==0 ? 0 : is_tail ? static_cast<uint32_t>(l_pos-1) : static_cast<uint32_t>(2*m-1);
            ok &= l.k==(is_tail ? 1u : 2u) && l.K==(is_tail ? 1u : 4u) && l.bit_offset==b && l.gadget==0 && l.first==(m==0)
                && l.tail==is_tail && l.shift()==(m==0 ? size_t(1) : size_t(1) << b);
            shifts += shifts.empty() ? "" : ",";
            shifts += std::to_string(l.shift());
        }
        // EncV: 6 + 7 (a-1) + tail (K_0 derived: 5 + 6 (a-1) + tail), each of l_Q rows; the keys hold them
        const size_t encv = (der ? 5 + 6*(a-1) : 6 + 7*(a-1)) + (tail ? 1 : 0);
        ok &= s.p2_encv_per_coeff()==encv && S.encv_per_coeff(der)==encv && S.rows_per_coeff(der)==encv*s.l_Q;
        size_t stored = 0;
        for( const auto& key : s.get_p2_layers()[0] ) {
            for( const auto& v : key.onehot ) stored += v.empty() ? 0 : 1;
            for( const auto& v : key.merged ) stored += v.empty() ? 0 : 1;
            ok &= key.K==4 && key.k0_derived==der && !key.poly_released;
        }
        ok &= stored + (s.get_p2_last()[0].empty() ? 0 : 1)==encv;
        // the digits of every gap < 2^l_pos and both signs: p2::digit of the schedule's layers == p2_digit of today's
        bool dig = true;
        for( size_t gap=0; gap<(size_t(1) << l_pos); gap++ ) {
            for( size_t sb=0; sb<2; sb++ ) {
                for( size_t m=0; m<a; m++ ) dig &= p2::digit(S.layers[m], l_pos, gap, sb)==AmortizedScheme::p2_digit(m, gap, sb);
                if( tail ) dig &= p2::digit(S.layers.back(), l_pos, gap, sb)==((gap >> (l_pos-1)) & 1);
            }
        }
        snprintf(msg, sizeof(msg), "a key generation without P2_SCHEDULE / ACC_DROP_BITS: today's layout (%zu two-bit layers%s, shifts %s, "
                 "one gadget = gadget_Q %s), EncV %zu / rows %zu per key coefficient (today's formula%s; the keys hold them), ksk_aut %s; "
                 "the digits of all %zu gaps x 2 signs = p2_digit's", a, tail ? " + a 1-bit tail" : "", shifts.c_str(),
                 helper::gadget_str(s.gadget_Q).c_str(), encv, encv*s.l_Q, der ? ", K_0 derived" : "", tail ? "made (a tail)" : "not made (no tail)",
                 size_t(1) << l_pos);
        check(ok && dig, msg);
    }

    // (b) the rings: layer_ring(m) of every layer and ring_for(gadget_Q) are acc_ring()
    {
        const AccRing base = s.acc_ring();
        bool ok = true;
        for( size_t m=0; m<S.layers.size(); m++ ) {
            const AccRing r = s.layer_ring(m);
            ok &= r.Q==base.Q && r.red.mod==base.red.mod && r.red.inv==base.red.inv && approx::same_gadget(*r.g, *base.g)
               && r.tab==base.tab && r.hexl==base.hexl && r.eng==base.eng && p2k::same_ref(r.ref, base.ref)
               && p2k::same_ref(r.ref, s.kernel_plan().ref) && r.mac==base.mac && r.g_aut==base.g_aut;
        }
        const AccRing rf = s.ring_for(s.gadget_Q);
        ok &= rf.g==&s.gadget_Q && p2k::same_ref(rf.ref, base.ref) && rf.mac==base.mac;
        snprintf(msg, sizeof(msg), "layer_ring(m) of all %zu layers and ring_for(gadget_Q) = acc_ring(): gadget values, reference plan "
                 "(every field = kplan.ref), MAC plan, engines, tables, ksk_aut gadget", S.layers.size());
        check(ok, msg);
    }

    // (c) every one-hot layer and digit, whole classes: p2_layer at layer_ring(m) and the wrapper, against the oracle
    {
        std::mt19937_64 gen(0x7006a);
        intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), work(n*N);
        for( auto& x : src ) x = gen() % Q;
        Poly scaled(n, q);
        for( size_t i=0; i<n; i++ ) scaled[i] = (i%97==3) ? 0 : gen() % (2*N);
        std::vector<bool> forms = { der };
        if( der ) forms.push_back(false);   // P2_DERIVE_K0 builds: the stored form too (the general make_p2_layer)
        bool ok = true;
        size_t runs = 0;
        std::string bad, refs;
        for( size_t m=0; m<a; m++ ) {
            const p2::LayerShape& sh = S.layers[m];
            const AccRing R = s.layer_ring(m);
            for( bool d : forms ) {
                const bool oracle = p2k::oracle_ok(m, d, L);
                if( !oracle ) {
                    refs += refs.empty() ? "" : ", ";
                    refs += "layer ";
                    refs += std::to_string(m);
                    refs += d ? " derived" : " stored";
                }
                for( size_t digit=0; digit<4; digit++ ) {
                    const AmortizedScheme::P2Layer key = d==der ? s.make_p2_layer(sh, digit, (Q+2)/4)
                                                                : s.make_p2_layer(sh, s.gadget_Q, digit, (Q+2)/4, d);
                    ok &= key.K==4 && key.k0_derived==d && key.sched_layer==(d==der ? m : UINT32_MAX);
                    std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
                    if( oracle ) {
                        if( m==0 ) s.p2_layer0_ref(ref.data(), scaled, key);
                        else       s.p2_layer2_ref(ref.data(), m, key);
                    } else {
                        if( m==0 ) lm::layer0(R, src.data(), ref.data(), scaled, key);
                        else       lm::layer2(R, src.data(), ref.data(), m, key);
                    }
                    // p2_layer at layer_ring(m) on a context of one thread; the wrapper on the scheme's ctx0 (THREADS builds: its
                    // team, e.g. OMP_NUM_THREADS = 4)
                    for( int path=0; path<2; path++ ) {
                        BootContext ctx;
                        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                        if( path==0 )    s.p2_layer(R, ctx, work.data(), sh, key, m==0 ? &scaled : nullptr);
                        else if( m==0 )  s.p2_layer0(work.data(), scaled, key);
                        else             s.p2_layer2(work.data(), m, key);
                        runs++;
                        if( std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))!=0 ) {
                            ok = false;
                            if( bad.empty() ) {
                                char where[160];
                                snprintf(where, sizeof(where), " (first difference: layer %zu, K_0 %s, digit %zu, %s)", m, d ? "derived" : "stored",
                                         digit, path==0 ? "p2_layer at layer_ring" : "the wrapper");
                                bad = where;
                            }
                        }
                    }
                }
            }
        }
        snprintf(msg, sizeof(msg), "every one-hot layer x 4 digits (keys of the schedule form%s), %zu runs: p2_layer at layer_ring(m) "
                 "(one thread) and p2_layer0 / p2_layer2 on ctx0 (%d thread%s) memcmp-equal to p2_layer0_ref / p2_layer2_ref%s%s (plan: %s)%s",
                 der ? ", K_0 derived, and the general form with K_0 stored" : ", K_0 stored", runs, s.context().team(),
                 s.context().team()==1 ? "" : "s",
                 refs.empty() ? "" : "; the term-by-term model where the oracle does not take this Q: ", refs.c_str(),
                 kern::name(s.kernel_plan().resolved), bad.c_str());
        check(ok, msg);
    }

    // (d) the bootstrap: bootstrapping_p2 (blind_rotate_p2 + finalize_ntt) == a bootstrap composed of the oracles
    {
        bool oracles = true;
        for( size_t m=0; m<a; m++ ) oracles &= p2k::oracle_ok(m, der, L);
        if( !oracles ) {
            printf("    skip: the bootstrap composed of the _ref oracles (they do not take Q = %lu with this build's K_0 form; the layers "
                   "above use the term-by-term model there)\n", static_cast<unsigned long>(Q));
        } else {
            const uint64_t dq = (q+2)/4;
            Poly pt_a = generate_random_binary(n, q), pt_b = generate_random_binary(n, q);
            auto ct_a = s.encrypt(pt_a, dq), ct_b = s.encrypt(pt_b, dq);
            const Poly ct = s.nand(ct_a, ct_b);
            Poly c1 = ct;
            Poly bs = s.bootstrapping_p2(c1);
            // composed: the keys as bootstrapping_p2 left them (ksk_aut folded), today's layer order, the NAND test vector
            s.prepare_ntt_keys();
            const Poly scaled = s.scale_to_exponent(ct);   // one key: bs_input(ct) = ct
            intel::hexl::AlignedVector64<uint64_t> A(n*N), B(n*N);
            for( size_t k=0; k<n; k++ ) std::memcpy(A.data() + k*N, s.get_test_vector_ntt().data(), N*sizeof(uint64_t));
            uint64_t* acc = A.data();
            uint64_t* buf = B.data();
            const auto& P = s.get_p2_layers();
            const auto& last = s.get_p2_last();
            for( size_t k=0; k<hamming; k++ ) {
                s.p2_layer0_ref(acc, scaled, P[k][0]);
                for( size_t m=1; m<a; m++ ) s.p2_layer2_ref(acc, m, P[k][m]);
                if( tail ) {
                    s.cmux_layer_ntt_ref(acc, buf, size_t(1) << (l_pos-1), last[k], s.get_ksk_aut());
                    std::swap(acc, buf);
                }
            }
            const Poly bs_ref = s.finalize_ntt_ref(acc, s.nand_offset());
            Poly f = s.get_sk();
            auto ph = poly_mul(bs, f, n, q);
            size_t wrong = 0;
            for( size_t i=0; i<n; i++ ) wrong += (((4*ph[i] + q/2)/q) % 2)!=((pt_a[i] + pt_b[i])<2 ? 1u : 0u) ? 1 : 0;
            // "0 wrong" is required only where the model's n p_fail < 2^-10 (spec S4 4: a weak build cannot fail by chance)
            noise::ModelInputs in;
            in.n = n;  in.q = q;  in.N = N;  in.Q = Q;  in.h = hamming;  in.lpos = l_pos;
            in.gQ = &s.gadget_Q;  in.gAut = &s.gadget_aut;  in.gq = &s.gadget_q;
            in.s2 = s.acc_noise_variance();   // R4-4: the scheme's noise
            const double lp = noise::log2_pfail(noise::budget(in).E_p2, q);
            const bool count_wrong = std::log2(static_cast<double>(n)) + lp < -10.0;
            char note[96] = "";
            if( !count_wrong ) snprintf(note, sizeof(note), " (not checked: the model's n p_fail = 2^%.1f >= 2^-10)", std::log2(static_cast<double>(n)) + lp);
            snprintf(msg, sizeof(msg), "bootstrapping_p2 (blind_rotate_p2 + finalize_ntt) == a bootstrap composed of p2_layer0_ref, "
                     "p2_layer2_ref%s and finalize_ntt_ref (h = %lu key coefficients): output hash %016llx vs %016llx; NAND, %zu of %lu slots wrong%s",
                     tail ? ", cmux_layer_ntt_ref" : "", static_cast<unsigned long>(hamming),
                     static_cast<unsigned long long>(hash_words(static_cast<const Poly&>(bs).data(), n)),
                     static_cast<unsigned long long>(hash_words(bs_ref.data(), n)),
                     wrong, static_cast<unsigned long>(n), note);
            check(equal(bs, bs_ref) && (wrong==0 || !count_wrong), msg);
        }
    }

    // (e) the model: without layers today's arithmetic; today's schedule as per-layer terms: the same E_p2 within 1e-12
    {
        noise::ModelInputs in;
        in.n = n;  in.q = q;  in.N = N;  in.Q = Q;  in.h = hamming;  in.lpos = l_pos;
        in.gQ = &s.gadget_Q;  in.gAut = &s.gadget_aut;  in.gq = &s.gadget_q;
        in.s2 = s.acc_noise_variance();   // R4-4: the scheme's noise
        in.p_msg = s.message_modulus();
        const noise::Budget b0 = noise::budget(in);
        const noise::Budget bw = noise::budget(n, q, N, Q, hamming, l_pos, s.gadget_Q, s.gadget_aut, s.gadget_q, s.acc_noise_variance(),
                                               0.5, 0.5, s.message_modulus());
        const double hh = static_cast<double>(hamming), units = noise::layer_units(2, der);
        const double blind = b0.E_acc0 + hh*(units*static_cast<double>(a) + (tail ? 1.0 : 0.0))*b0.dE_ep + (tail ? b0.E_ksaut : 0.0);
        const double E = b0.scale*blind + b0.E_ms + b0.E_ks;
        std::vector<noise::LayerTerm> terms;
        for( const p2::LayerShape& l : S.layers ) {
            noise::LayerTerm t;
            t.k = l.k;
            t.units = noise::layer_units(l.k, der && l.k==2);
            t.gsum = noise::gadget_gamma2_sum(S.gadgets[l.gadget]);
            t.drop = 0;
            terms.push_back(t);
        }
        in.layers = &terms;
        in.layers_tail = S.has_tail();
        const noise::Budget b1 = noise::budget(in);
        const double rel = std::fabs(b1.E_p2 - b0.E_p2)/b0.E_p2, relb = std::fabs(b1.blind_p2 - b0.blind_p2)/b0.blind_p2;
        const double relf = std::fabs(E - b0.E_p2)/b0.E_p2;
        const bool same_rest = b1.E_paper==b0.E_paper && b1.E_corrected==b0.E_corrected && b1.dE_ep==b0.dE_ep && b1.E_ksaut==b0.E_ksaut
                            && b1.E_ms==b0.E_ms && b1.E_ks==b0.E_ks && b1.E_acc0==b0.E_acc0;
        snprintf(msg, sizeof(msg), "model: budget() without layers == the positional wrapper (E_p2 %.17g), E_layers = E_dropped = 0, today's "
                 "P2 formula within %.1e (FMA contraction aside); today's schedule as %zu per-layer terms (units %g, gamma2 sum of gadget_Q): "
                 "E_p2 relative difference %.2e, bracket %.2e (<= 1e-12), E_dropped 0, every other term identical",
                 b0.E_p2, relf, terms.size(), units, rel, relb);
        check(b0.E_p2==bw.E_p2 && b0.blind_p2==bw.blind_p2 && b0.E_layers==0 && b0.E_dropped==0 && relf<=1e-13 && rel<=1e-12 && relb<=1e-12
              && b1.E_dropped==0 && b1.E_layers>0 && same_rest, msg);
    }
}

// T9 [p2k] (spec S4 4.1): rejections, each with its message checked: the schedule parser (bit sum, a 1-bit layer not last,
// a first layer of 3 or 1 bits, k > 3, L > 15, A1, ACC_DROP_BITS other than the default gadget's lowest width) directly and
// through set_p2_schedule; set_p2_schedule after the P2 keys and before gen_gadget_matrix(); in P2_DERIVE_K0 builds
// set_p2_schedule with an approximate or a 3-bit layer (elsewhere a skip line); the general make_p2_layer with a derived
// K_0 for an approximate or a K = 8 layer; fold_key on APPROX_ACC; p2_layer with keys of the wrong K and with a shape that
// is no one-hot layer. (That noise = false throws outside TEST builds is the reviewer's item: a TEST build cannot see it.)
inline void test_p2k_rejections(AmortizedScheme& scheme)
{
    printf("  [p2k] T9: rejections (parser, set_p2_schedule order and P2_DERIVE_K0, derived approximate / K = 8 keys, fold_key, "
           "wrong-K keys)\n");
    const helper::Gadget& gQ = scheme.gadget_Q;
    const size_t bits = l_pos + 1;
    char msg[700];
    auto parse = [&](const std::string& spec, uint32_t drop) { return p2::Schedule::parse(spec, Q, l_pos, gQ, drop); };
    // the rules of include/Schedule.h, each on a schedule that breaks only it (the other layers of 2 bits)
    {
        struct Case { std::string spec; uint32_t drop; std::string needle; };
        // (messages built with helper::str_cat: no "literal" + std::string under LTO, recheck A8)
        using helper::str_cat;
        const size_t sum = 2*(bits/2 + 1);   // 2-bit layers only, one more than fits: no other rule is broken
        std::vector<Case> cases = {
            { p2k::twos(sum), 0, str_cat({ "the bits sum to ", std::to_string(sum), ", l_pos + 1 = ", std::to_string(bits) }) },
            { str_cat({ "2,1,", p2k::twos(bits-3) }), 0, "layer 1: a 1-bit layer must be last" },
            { str_cat({ "3,", p2k::twos(bits-3) }), 0, "layer 0: a 3-bit first layer is not supported" },
            { str_cat({ "1,", p2k::twos(bits-1) }), 0, "layer 0: a 1-bit first layer is not supported" },
            { str_cat({ "2,4,", p2k::twos(bits-6) }), 0, "layer 1: '4': k must be 1, 2 or 3" },
            { str_cat({ "2/E16,", p2k::twos(bits-2) }), 0, "layer 0: E16: L must be in 2..15" },
            { str_cat({ "2/A1,", p2k::twos(bits-2) }), 0, "layer 0: A1: an approximate gadget needs L >= 2" },
        };
        if( gQ.L>=2 ) {
            cases.push_back({ "", static_cast<uint32_t>(gQ.width[0] + 1),
                              str_cat({ "the default gadget's lowest digit is ", std::to_string(gQ.width[0]), " bits" }) });
        } else {
            cases.push_back({ "", 1, "has one digit" });
        }
        bool ok = true;
        std::string bad;
        AmortizedScheme t;   // gadgets only: set_p2_schedule parses against gadget_Q and throws before it changes anything
        p2k::gadget_matrix(t);
        for( const Case& c : cases ) {
            const bool direct = throws_with([&]{ parse(c.spec, c.drop); }, c.needle.c_str());
            const bool via = throws_with([&]{ t.set_p2_schedule(c.spec, c.drop); }, c.needle.c_str());
            if( !(direct && via) && bad.empty() ) bad = str_cat({ " (NOT refused as expected: '", c.spec, "', drop ", std::to_string(c.drop), ")" });
            ok &= direct && via;
        }
        snprintf(msg, sizeof(msg), "Schedule::parse and set_p2_schedule refuse, naming the layer and the rule: the bit sum (l_pos + 1 = %zu), "
                 "a 1-bit layer not last, a first layer of 3 or of 1 bit, k = 4, E16, A1, %s%s", bits,
                 gQ.L>=2 ? "ACC_DROP_BITS other than gadget_Q's lowest width" : "ACC_DROP_BITS with a one-digit gadget_Q", bad.c_str());
        check(ok, msg);
    }
    // the order: before gen_gadget_matrix() (the default gadget does not exist) and after the P2 keys
    {
        AmortizedScheme before;
        const bool no_gadget = throws_with([&]{ before.set_p2_schedule(p2k::twos(bits), 0); }, "must come after gen_gadget_matrix()");
        AmortizedScheme t;
        fit_test_noise(t);   // R4-4
        t.gen_sk_key();
        p2k::gadget_matrix(t);
        const bool accepted = !throws_with([&]{ t.set_p2_schedule("", 0); }, "");   // today's layout again
        t.gen_bs_key_p2((Q+2)/4);
        const bool after = throws_with([&]{ t.set_p2_schedule(p2k::twos(bits), 0); }, "must come before gen_bs_key_p2()");
        check(no_gadget && accepted && after && t.p2_schedule().is_default,
              "set_p2_schedule before gen_gadget_matrix() and after gen_bs_key_p2() refused, naming the order; between them an empty "
              "schedule keeps today's layout");
    }
    // P2_DERIVE_K0: an approximate gadget or a 3-bit layer cannot have its K_0 derived (design_stacka 2.4)
#ifdef P2_DERIVE_K0
    {
        AmortizedScheme t;
        p2k::gadget_matrix(t);
        const bool approx = throws_with([&]{ t.set_p2_schedule(helper::str_cat({ "2/A4,", p2k::twos(bits-2) }), 0); }, "P2_DERIVE_K0 does not go with");
        const bool k3 = throws_with([&]{ t.set_p2_schedule(helper::str_cat({ "2,3,", p2k::twos(bits-5) }), 0); }, "P2_DERIVE_K0 does not go with");
        const bool drop = gQ.L<2 || throws_with([&]{ t.set_p2_schedule("", static_cast<uint32_t>(gQ.width[0])); }, "P2_DERIVE_K0 does not go with");
        const bool exact = !throws_with([&]{ t.set_p2_schedule(helper::str_cat({ "2/E5,", p2k::twos(bits-2) }), 0); }, "");
        check(approx && k3 && drop && exact, "P2_DERIVE_K0 build: set_p2_schedule refuses an /A4 layer, a 3-bit layer and ACC_DROP_BITS "
              "(the derivation needs <g^-1(c), g> = c), and takes an exact 2-bit schedule (2/E5,...)");
    }
#else
    printf("    skip: set_p2_schedule's P2_DERIVE_K0 refusal (approximate and 3-bit layers) needs a P2_DERIVE_K0 build\n");
#endif
    // the general make_p2_layer: a derived K_0 only for K = 4 with an exact gadget (every build); fold_key on APPROX_ACC
    {
        p2::LayerShape mid4, mid8;
        mid4.bit_offset = 1;
        mid8.k = 3; mid8.K = 8; mid8.bit_offset = 1;
        const helper::Gadget a4 = helper::gadget_tag('A', 4, Q);
        const char* needle = "a derived K_0 needs K = 4 one-hot keys and an exact gadget";
        const bool approx4 = throws_with([&]{ scheme.make_p2_layer(mid4, a4, 0, (Q+2)/4, true); }, needle);
        const bool exact8 = throws_with([&]{ scheme.make_p2_layer(mid8, gQ, 0, (Q+2)/4, true); }, needle);
        std::vector<Poly> rows = create_poly_vector(a4.L, N, Q);
        const bool fold = throws_with([&]{ AmortizedScheme::fold_key(rows, a4, Q, true); }, "fold_key: APPROX_ACC gadget");
        check(approx4 && exact8 && fold, "make_p2_layer(shape, g, ..., derived = true) refuses an approximate K = 4 layer and an exact "
              "K = 8 layer (K_0 = g - K_1 - K_2 - K_3 needs <g^-1(c), g> = c and K = 4); fold_key refuses APPROX_ACC");
    }
    // p2_layer: keys of the wrong K, a 3-bit first layer, a middle layer with fewer than K sources per class (checked before
    // any row is computed: the accumulators stay as they are)
    {
        std::mt19937_64 gen(0x7009);
        const auto key4 = random_p2_layer(1, gQ.L, false, gen);
        intel::hexl::AlignedVector64<uint64_t> acc(n*N);
        for( auto& x : acc ) x = gen() % Q;
        const uint64_t h0 = hash_words(acc.data(), n*N);
        const AccRing ring = scheme.acc_ring();
        Poly scaled(n, q);
        p2::LayerShape mid8, first8, deep;
        mid8.k = 3; mid8.K = 8; mid8.bit_offset = 1;
        first8.k = 3; first8.K = 8; first8.first = true;
        deep.bit_offset = static_cast<uint32_t>(std::bit_width(n) - 2);   // w = n/2: M = 2 < K = 4
        BootContext ctx;
        const bool wrong_k = throws_with([&]{ scheme.p2_layer(ring, ctx, acc.data(), mid8, key4, nullptr); },
                                         "p2_layer2: the layer's keys have K = 4 one-hot keys, its shape K = 8");
        const bool first = throws_with([&]{ scheme.p2_layer(ring, ctx, acc.data(), first8, key4, &scaled); }, "p2_layer0: invalid layer");
        const bool small = throws_with([&]{ scheme.p2_layer(ring, ctx, acc.data(), deep, key4, nullptr); }, "p2_layer2: invalid layer");
        check(wrong_k && first && small && hash_words(acc.data(), n*N)==h0,
              "p2_layer refuses keys of K = 4 for a K = 8 shape, a 3-bit first layer and a layer with M = n/w < K, before any row "
              "is computed (the accumulators unchanged)");
    }
}

//---------------------------
//   R4-3 (Stack A): layers of every shape, the dropped term, end to end, the model, pieces ([p2k] T3-T5, T7, T7b, T8, T11;
//   spec S4 4, 4.1)
//---------------------------

// The schedules of the [p2k] tests (spec S4 4), keyed by the bit count l_pos + 1 of the build (7..11): (a) a Stack A schedule,
// (b) one with K = 8 layers (exact; at n = 2048 one of them approximate), (c) an exact mixed schedule with an exact K = 4
// layer at a shift today's layouts never use and/or a 1-bit tail, (d) an exact 2-bit schedule whose first layer has another
// L than the build's gadget. The tags are valid at every Q of the test matrix (balanced_widths re-balances them per Q). Null
// for any other bit count: the callers print one skip line naming l_pos and check nothing there.
struct TestSchedules { const char* a; const char* b; const char* c; const char* d; };

inline const TestSchedules* test_schedules(size_t lpos)
{
    static const TestSchedules rows[] = {
        { "2/A4,3/A4,2/A4",      "2,3,2",    "2,2,2,1",   "2/E5,2,2,1" },       //  7 bits (n = 1024)
        { "2/A5,3/A4,3/A5",      "2,3,3/A4", "2,3,2,1",   "2/E5,2,2,2" },       //  8 (n = 2048: (c)'s layer 2 at w = 16, M = 128)
        { "2/A4,3/A4,2/A4,2/A4", "2,3,3,1",  "2,3,2,2",   "2/E5,2,2,2,1" },     //  9 (n = 2048 with L_POS = 8)
        { "2/A4,3/A4,3/A4,2/A4", "2,3,3,2",  "2,3,2,2,1", "2/E5,2,2,2,2" },     // 10 (n = 4096: (b)'s last at w = 128, M = 32)
        { "2/A4,3/A4,3/A4,3/A4", "2,3,3,3",  "2,3,3,2,1", "2/E5,2,2,2,2,1" },   // 11 (n = 8192)
    };
    const size_t bits = lpos + 1;
    return bits>=7 && bits<=11 ? &rows[bits-7] : nullptr;
}

// R4-3b: the [kern-*] groups' schedules (declared in namespace klt, above the groups)
inline std::vector<std::string> klt::p2k_specs(bool exact2)
{
    const TestSchedules* ts = test_schedules(l_pos);
    if( !ts ) return {};
    if( exact2 ) return { ts->d };
    return { ts->a, ts->b };
}

namespace p2k {

using u128 = unsigned __int128;

#ifdef P2_DERIVE_K0
constexpr bool kDeriveBuild = true;
#else
constexpr bool kDeriveBuild = false;
#endif

inline void no_schedules(const char* who)
{
    printf("    skip: %s: test_schedules has no schedules for l_pos = %zu (l_pos + 1 = %zu bits; it covers 7..11 bits)\n", who, l_pos, l_pos+1);
}

// the K_0 form of a one-hot layer in these tests: derived only where the build derives, and then only for K = 4 with an
// exact gadget (approximate and K = 8 layers store K_0: design_stacka 2.4)
inline bool derived_for(const p2::LayerShape& s, const helper::Gadget& g)
{
    return kDeriveBuild && !s.tail && s.K==4 && g.kind==helper::Gadget::EXACT && g.drop==0;
}

inline p2::LayerShape first_shape() { p2::LayerShape s; s.first = true; return s; }   // k = 2, K = 4, gap bit 0
inline p2::LayerShape middle_shape(uint32_t k, uint32_t b) { p2::LayerShape s; s.k = k; s.K = uint32_t(1) << k; s.bit_offset = b; return s; }
inline p2::LayerShape tail_shape(uint32_t b) { p2::LayerShape s; s.k = 1; s.K = 1; s.bit_offset = b; s.tail = true; return s; }

inline std::string shape_name(const p2::LayerShape& s)
{
    char b[112];
    if( s.first )     snprintf(b, sizeof(b), "first layer (k=2, K=4)");
    else if( s.tail ) snprintf(b, sizeof(b), "1-bit tail at b=%u (rot=%zu)", s.bit_offset, lm::shape_shift(s));
    else              snprintf(b, sizeof(b), "middle K=%u at b=%u (w=%zu, M=%zu)", s.K, s.bit_offset, lm::shape_shift(s),
                               static_cast<size_t>(n)/lm::shape_shift(s));
    return b;
}

// "A4 {~7|6,6,6}"
inline std::string tag_name(char kind, size_t L, const helper::Gadget& g)
{
    char b[16];
    snprintf(b, sizeof(b), "%c%zu ", kind, L);
    std::string s = b;
    s += helper::gadget_str(g);
    return s;
}

// an exception from a layer call fails the check that made it (its message kept) instead of ending the run
template <class F>
inline bool runs(F&& f, std::string& err)
{
    try {
        f();
        return true;
    } catch( const std::exception& e ) {
        if( err.empty() ) err = e.what();
        return false;
    }
}

inline int64_t centred(uint64_t v, uint64_t mod) { return v>mod/2 ? static_cast<int64_t>(v) - static_cast<int64_t>(mod) : static_cast<int64_t>(v); }

// the phase c f_Q of accumulator rows (NTT form) of a scheme, centred mod Q (acc_phase, with NTT(f_Q) computed once)
struct PhaseOf {
    AmortizedScheme& s;
    std::vector<uint64_t> fh, prod;
    std::vector<int64_t> out;
    explicit PhaseOf(AmortizedScheme& s_) : s(s_), fh(N), prod(N), out(N) {
        const Poly fq = s.get_acc_sk();
        s.get_engine_Q().ComputeForward(fh.data(), fq.data(), 1, 1);
    }
    const std::vector<int64_t>& operator()(const uint64_t* c_hat) {
        for( size_t i=0; i<N; i++ ) prod[i] = mul_mod_u64(c_hat[i], fh[i], Q);
        s.get_engine_Q().ComputeInverse(prod.data(), prod.data(), 1, 1);
        for( size_t i=0; i<N; i++ ) out[i] = centred(prod[i], Q);
        return out;
    }
};

// output t of a one-hot layer of shape s for the digit `digit` (first layer: d = sign + 2 v0, offset v0, X^-a for an odd d;
// middle layer: offset digit * w), or of the 1-bit tail for the bit `digit` (offset rot): the source it selects, whether that
// candidate wraps (then through the automorphism) and the sign of its monomial (first layer: +1 X^a, -1 X^-a)
struct Candidate { size_t src = 0; bool wrap = false; int sign = 0; };

inline Candidate candidate(const p2::LayerShape& s, size_t digit, size_t t)
{
    const size_t off = s.first ? (digit >> 1) : digit*lm::shape_shift(s);   // the test's own shift (lm::shape_shift)
    Candidate c;
    c.wrap = t<off;
    c.src = c.wrap ? n + t - off : t - off;
    c.sign = s.first ? ((digit & 1) ? -1 : 1) : 0;
    return c;
}

// a source polynomial (its phase, or a term of it) as the selected candidate carries it: times its monomial X^(+-a_src), then
// through the automorphism if it wraps (aut(X^a m) = X^-a aut(m))
inline Poly candidate_poly(const Poly& m, const Candidate& c, const Poly& scaled)
{
    Poly e = m;
    if( c.sign ) {
        const int64_t a = static_cast<int64_t>(scaled[c.src]);
        e = helper::rotate(e, c.sign>0 ? a : -a);
    }
    if( c.wrap ) e = helper::automorphism(e, -1);
    return e;
}

// the phase error of every output of a layer (rows `out`) against its selected candidate (source phases msgs), coefficient
// by coefficient, centred mod Q: f(candidate, errors of the output)
template <class F>
inline void phase_errors(PhaseOf& phase, const uint64_t* out, const p2::LayerShape& sh, size_t digit, const std::vector<Poly>& msgs,
                         const Poly& scaled, F&& f)
{
    std::vector<int64_t> err(N);
    for( size_t t=0; t<n; t++ ) {
        const Candidate c = candidate(sh, digit, t);
        const Poly e = candidate_poly(msgs[c.src], c, scaled);
        const std::vector<int64_t>& ph = phase(out + t*N);
        for( size_t i=0; i<N; i++ ) {
            int64_t d = (ph[i] - centred(e[i], Q)) % static_cast<int64_t>(Q);
            if( d >  static_cast<int64_t>(Q/2) ) d -= static_cast<int64_t>(Q);
            if( d < -static_cast<int64_t>(Q/2) ) d += static_cast<int64_t>(Q);
            err[i] = d;
        }
        f(c, err);
    }
}

// |f_Q|^2 of a scheme's accumulator key (centred coefficients): the dropped term's variance is |f_Q|^2 gamma2(W) (design_stacka 2.2)
inline double fq_norm2(const AmortizedScheme& s)
{
    const Poly& f = s.get_acc_sk();
    double sum = 0;
    for( size_t i=0; i<N; i++ ) { const double c = static_cast<double>(centred(f[i], Q)); sum += c*c; }
    return sum;
}

// the dropped part eps of a residue x for the approximate gadget g, by design_stacka 2.1 from its dropped bits W and kept
// widths alone (Om = approx::offset_mod(g, mod), not g.offmod; not gadget_decompose_raw): t = (x + O) mod `mod`, the kept part
// T = floor(t / 2^W), minus one for a tie (t = 0 mod 2^W) with T odd; the kept digits represent 2^W T - (O - 2^(W-1)), so
// eps = x - 2^W T + O - 2^(W-1), centred mod `mod` (in [-2^(W-1), 2^(W-1)])
inline int64_t dropped_part(const helper::Gadget& g, uint64_t mod, uint64_t Om, uint64_t x)
{
    const uint64_t W = g.drop, half = uint64_t(1) << (W-1);
    const uint64_t t = (x + Om) % mod;
    uint64_t T = t >> W;
    if( (t & ((uint64_t(1) << W) - 1))==0 && (T & 1) ) T--;
    const uint64_t rep = static_cast<uint64_t>((u128(T) << W) % mod);   // 2^W T mod `mod`
    const uint64_t off = (Om + mod - half % mod) % mod;                   // O - 2^(W-1) mod `mod`
    return centred(static_cast<uint64_t>((u128(x) + mod - rep + off) % mod), mod);
}

// a key set of the canonical sequence with the P2 schedule `spec` (P2_SCHEDULE's form; "" = today's layout) set right after
// gen_gadget_matrix() (KeygenSteps::p2_schedule): the P0 keys and ksk_aut of KeygenSteps{} (the P0 path to compare with), then
// the P2 keys of the schedule with their Poly keys kept (T7b runs the hexl ring and every back end over them); two keys with
// sigma_e > 0 (the caller sets set_two_key(true))
inline void keygen_schedule(AmortizedScheme& s, const std::string& spec, double sigma_e = 0)
{
    s.set_keep_poly_keys(true);
    fit_test_noise(s);   // R4-4: after the caller's set_message_modulus()
    KeygenSteps steps;
    steps.p2_schedule = [spec](AmortizedScheme& t) { t.set_p2_schedule(spec, 0); };
    if( sigma_e>0 ) steps.two_key = [sigma_e](AmortizedScheme& t) { t.gen_two_key_ksk(sigma_e); };
    gen_amortized_keys(s, steps);
    s.gen_bs_key_p2((Q+2)/4);
}

// the output-noise model of a key set with its P2 schedule: main.cpp build_model()'s per-layer terms (units 2^k, 6 for a
// derived 2-bit layer; gamma2 over the kept widths; the dropped bits; E_ksaut once with a tail), at the scheme's message
// modulus and key-switch modulus (scheme_model's inputs); today's layout: today's arithmetic
inline noise::Budget schedule_model(const AmortizedScheme& s, std::vector<noise::LayerTerm>& terms)
{
    noise::ModelInputs in;
    in.n = n;  in.q = q;  in.N = N;  in.Q = Q;  in.h = hamming;  in.lpos = l_pos;
    in.gQ = &s.gadget_Q;  in.gAut = &s.gadget_aut;  in.gq = &s.gadget_q;
    in.s2 = s.acc_noise_variance();   // R4-4: the scheme's noise
    in.p_msg = s.message_modulus();
    if( s.ks_raised() ) in.q_ks = s.ks_modulus();
    const p2::Schedule& S = s.p2_schedule();
    terms.clear();
    if( !S.is_default ) {
        for( const p2::LayerShape& l : S.layers ) {
            const helper::Gadget& g = S.gadgets.at(l.gadget);
            noise::LayerTerm t;
            t.k = l.k;
            t.units = noise::layer_units(l.k, derived_for(l, g));
            t.gsum = noise::gadget_gamma2_sum(g);
            t.drop = static_cast<uint32_t>(g.drop);
            terms.push_back(t);
        }
        in.layers = &terms;
        in.layers_tail = S.has_tail();
    }
    return noise::budget(in);
}

// one key's output error over the model sigma ([lut]'s measure): the spread around the mean, the mean (the key's own offset
// of the external key switch at q, which the model leaves out) and the rms; the wrong decryptions
struct OutNoise { size_t wrong = 0; double spread = 0, offset = 0, rms = 0; };

inline OutNoise out_noise(AmortizedScheme& s, Poly& out, const Poly& expect, uint64_t p, double sigma)
{
    double mean = 0;
    const auto [rms, wrong] = lut_output_check(s, out, expect, p, &mean);
    OutNoise o;
    o.wrong = wrong;
    o.spread = std::sqrt(std::max(0.0, rms*rms - mean*mean))/sigma;
    o.offset = mean/sigma;
    o.rms = rms/sigma;
    return o;
}

// "0 wrong" is a check only where the model's n p_fail < 2^-10 (spec S4 4): else the note names the value
inline bool counts_wrong(double log2_pfail, char* note, size_t len)
{
    const double v = std::log2(static_cast<double>(n)) + log2_pfail;
    if( v < -10.0 ) { snprintf(note, len, "n p_fail = 2^%.1f", v); return true; }
    snprintf(note, len, "0 wrong NOT checked: the model's n p_fail = 2^%.1f >= 2^-10", v);
    return false;
}

// T7's noise measure: the blind rotation's accumulators (the [blind rotation] probe of spec S4 3.G, recomputed here). Per
// slot k the constant coefficient of (INTT(acc_k) + offset) f_Q, which finalize_ntt adds the offset to and the key switch
// extracts, minus round(Q L_k / (2p)) for the slot's expected output L_k, centred mod Q; the rms over the n slots, or over
// the slots that use marks (null: all n, the same arithmetic as without it). (The
// test vector's coefficients plus the offset are multiples of Q/(2p) up to rounding, so 2p f' times them vanishes mod Q up
// to a few units: make_lut's design.) Its model is the schedule's bracket sqrt(blind_p2), in the Q domain: the noise the
// layers and their gadgets make, without the modulus switch and the external key switch, which E_p2 adds and the schedule
// leaves as they are.
inline double acc_rms(AmortizedScheme& s, const uint64_t* acc, uint64_t offset, const std::vector<uint64_t>& L, uint64_t p,
                      const std::vector<char>* use = nullptr)
{
    const Poly fq = s.get_acc_sk();
    std::vector<int64_t> f(N);
    for( size_t i=0; i<N; i++ ) f[i] = centred(fq[i], Q);
    std::vector<uint64_t> c(N);
    const int64_t sQ = static_cast<int64_t>(Q);
    double ss = 0;
    size_t used = 0;
    for( size_t k=0; k<n; k++ ) {
        if( use && !(*use)[k] ) continue;
        used++;
        s.get_engine_Q().ComputeInverse(c.data(), acc + k*N, 1, 1);
        // the constant coefficient of a negacyclic product: x_0 f_0 - sum_{i >= 1} x_i f_{N-i}
        __int128 sum = static_cast<__int128>(c[0] + offset)*f[0];
        for( size_t i=1; i<N; i++ ) sum -= static_cast<__int128>(c[i] + offset)*f[N-i];
        const int64_t v = static_cast<int64_t>(sum % static_cast<__int128>(sQ));
        const int64_t want = static_cast<int64_t>((u128(L[k])*Q + p)/(2*p));   // round(Q L / (2p))
        int64_t e = (v - want) % sQ;
        if( e >  sQ/2 ) e -= sQ;
        if( e < -sQ/2 ) e += sQ;
        ss += static_cast<double>(e)*static_cast<double>(e);
    }
    return used ? std::sqrt(ss/static_cast<double>(used)) : 0.0;
}

// T7's band on the blind rotation: rms / sqrt(blind_p2) in [0.8, 1.15] (expected 0.95-0.99: the per-layer model is
// conservative by 1-5 %, design_stacka 4.1)
inline bool acc_band(double r) { return r>=0.8 && r<=1.15; }

}  // namespace p2k

// T3 [p2k] (spec S4 4.1): one layer of every shape at the build's Q, keys of the general make_p2_layer(s, g, ...) (noisy),
// rings ring_for(g): the first layer (k = 2) and middle layers of K = 4 and 8 at b = 1 and at the highest shift a schedule of
// this l_pos gives them (b = l_pos - k), each with an exact and an approximate gadget, and the 1-bit tail (exact and
// approximate gadget; its ksk_aut steps keep gadget_aut), every digit. Every output, wrapped ones included, has the phase of
// its selected candidate plus noise below Q/16; the noise of all outputs against the per-layer model (noise::layer_noise:
// u N s2 sum gamma2 over the kept widths, and for an approximate gadget the selected candidate's dropped term with the key's
// actual |f_Q|^2; the tail: one EncV, and only when its bit is 1 the dropped term and, for its rows j < rot, ksk_aut's
// noise) in [0.85, 1.05] (expected 0.95-0.99: the top digit of Q is narrower than gamma2 assumes, design_stacka 4.1), at
// p = 2 (the shared scheme) and p = 4 (a scheme of its own: f_Q = 1 + 8 f', the dropped term 4 times larger). Then the
// in-place reductions of a K = 8 body (critique F12(c)): K = 8 layers, K_0 stored, keys in [Q - Q/16, Q), at rings of
// 403,150,849 (E4 and A5: src_per_reduce 7, below 8 but not below 4: a K = 8 body reduces in place where a K = 4 one would
// not; A4: 9, no reduction) and 872,132,609 (E4: 1; A4: 2), as whole classes, simulated pieces (stale rows; the fix-up then
// reduces both partial sums) and real teams, against lm::layer_k, every workspace and seam row a fresh run leaves below 2^62.
inline void test_p2k_single_layer(AmortizedScheme& scheme)
{
    printf("  [p2k] T3: one layer of every shape (first; middle K = 4 / 8 at b = 1 and b = l_pos - k; the 1-bit tail; exact and approximate "
           "gadgets; every digit) at p = 2 and 4: selection and noise / per-layer model; in-place reductions of K = 8 bodies at 403,150,849 "
           "and 872,132,609\n");
    char msg[1400];
    AmortizedScheme s4;   // p = 4: what the layers need (f_Q, the gadgets, ksk_aut), no other key
    s4.set_message_modulus(4);
    fit_test_noise(s4);   // R4-4
    s4.gen_sk_key();
    p2k::gadget_matrix(s4);
    s4.gen_automorphism_ks_key();
    const uint32_t lp = static_cast<uint32_t>(l_pos);
    struct Case { p2::LayerShape sh; char kind[2]; size_t L[2]; };
    const Case cases[] = {
        { p2k::first_shape(),         { 'E', 'A' }, { 4, 5 } },
        { p2k::middle_shape(2, 1),    { 'E', 'A' }, { 4, 4 } },
        { p2k::middle_shape(2, lp-2), { 'E', 'A' }, { 5, 4 } },
        { p2k::middle_shape(3, 1),    { 'E', 'A' }, { 4, 4 } },
        { p2k::middle_shape(3, lp-3), { 'E', 'A' }, { 4, 5 } },
        { p2k::tail_shape(lp-1),      { 'E', 'A' }, { 4, 4 } },
    };
    std::mt19937_64 gen(0x70703);
    intel::hexl::AlignedVector64<uint64_t> acc(n*N), work(n*N);
    for( AmortizedScheme* sp : { &scheme, &s4 } ) {
        AmortizedScheme& s = *sp;
        std::vector<Poly> msgs;
        random_accumulators(s, acc.data(), msgs, gen);
        Poly scaled(n, q);
        for( size_t i=0; i<n; i++ ) scaled[i] = (i%97==3) ? 0 : gen() % (2*N);
        const double nf = p2k::fq_norm2(s), dN = static_cast<double>(N), fv = (nf - 1.0)/dN;   // 1 + N fv = |f_Q|^2 (this key's)
        const double s2 = s.acc_noise_variance();   // R4-4: the scheme's noise
        const std::vector<Poly> aut_f = folded(original_form(s, s.get_ksk_aut(), s.gadget_aut), s.gadget_aut);
        const double E_ksaut = dN*s2*noise::gadget_gamma2_sum(s.gadget_aut);
        p2k::PhaseOf phase(s);
        BootContext ctx;
        ctx.set_threads(s.threads());
        ctx.sched = s.schedule();
        for( const Case& c : cases ) {
            const p2::LayerShape& sh = c.sh;
            bool ok = true;
            std::string parts, err;
            for( int gi=0; gi<2; gi++ ) {
                const helper::Gadget g = helper::gadget_tag(c.kind[gi], c.L[gi], Q);
                const bool der = p2k::derived_for(sh, g);
                const AccRing R = s.ring_for(g);
                noise::LayerTerm term;
                term.k = sh.k;
                term.units = noise::layer_units(sh.k, der);
                term.gsum = noise::gadget_gamma2_sum(g);
                term.drop = static_cast<uint32_t>(g.drop);
                double digit_var = 0, dropped_var = 0;
                noise::layer_noise(term, dN, s2, fv, digit_var, dropped_var);
                double se = 0, model = 0, worst = 0;
                size_t outs = 0, wrapped = 0;
                const bool blocked = R.p2_blocked(sh, g, der)!=nullptr;
                const size_t digits = sh.tail ? 2 : sh.K;
                for( size_t d=0; d<digits && ok; d++ ) {
                    const bool ran = p2k::runs([&] {
                        if( sh.tail ) {
                            std::vector<Poly> key = s.encrypt_onehot(d==1, (Q+2)/4, g);
                            if( g.kind==helper::Gadget::EXACT ) AmortizedScheme::fold_key(key, g, Q, true);
                            s.cmux_layer_ntt(R, ctx, acc.data(), work.data(), lm::shape_shift(sh), key, aut_f);   // out of place
                        } else {
                            const AmortizedScheme::P2Layer key = s.make_p2_layer(sh, g, d, (Q+2)/4, der);
                            std::memcpy(work.data(), acc.data(), n*N*sizeof(uint64_t));
                            s.p2_layer(R, ctx, work.data(), sh, key, sh.first ? &scaled : nullptr);
                        }
                    }, err);
                    if( !ran ) { ok = false; break; }
                    p2k::phase_errors(phase, work.data(), sh, d, msgs, scaled, [&](const p2k::Candidate& cd, const std::vector<int64_t>& e) {
                        double var = digit_var;
                        if( !sh.tail || d==1 ) var += dropped_var + (sh.tail && cd.wrap ? E_ksaut : 0.0);
                        for( int64_t x : e ) {
                            se += static_cast<double>(x)*static_cast<double>(x);
                            worst = std::max(worst, std::fabs(static_cast<double>(x)));
                        }
                        model += var*dN;
                        outs++;
                        wrapped += cd.wrap ? 1 : 0;
                    });
                }
                const double ratio = model>0 ? std::sqrt(se/model) : 0.0;
                ok &= worst<static_cast<double>(Q)/16 && ratio>=0.85 && ratio<=1.05;
                char part[300];
                snprintf(part, sizeof(part), "%s%s%s: %zu outputs (%zu wrapped), sigma/model %.3f, max %.0f%s", parts.empty() ? "" : "; ",
                         p2k::tag_name(c.kind[gi], c.L[gi], g).c_str(), der ? " (K_0 derived)" : "", outs, wrapped, ratio, worst,
                         blocked ? " (S3b's blocks)" : "");
                parts += part;
            }
            snprintf(msg, sizeof(msg), "p=%lu, %s, every digit: every output selects its candidate (max noise < Q/16), noise / per-layer "
                     "model in [0.85, 1.05] (the dropped term with this key's |f_Q|^2 = %.0f): %s%s%s",
                     static_cast<unsigned long>(s.message_modulus()), p2k::shape_name(sh).c_str(), nf, parts.c_str(),
                     err.empty() ? "" : "; threw: ", err.c_str());
            check(ok, msg);
        }
    }

    // (b) in-place reductions of K = 8 bodies at rings of other moduli (pbt::TestRing from a gadget)
    {
        const kern::Caps caps = kern::detect();
        const bool run_ifma = caps.hw_ifma() && caps.built_ifma, run_u32 = caps.hw_avx512() && caps.built_avx512;
        struct IpCase { uint64_t Qm; char kind; size_t L; uint64_t spr; };
        const IpCase ips[] = { { 403150849, 'E', 4, 7 }, { 403150849, 'A', 5, 7 }, { 403150849, 'A', 4, 9 },
                               { 872132609, 'E', 4, 1 }, { 872132609, 'A', 4, 2 } };
        const p2::LayerShape sh = p2k::middle_shape(3, 1);
        const size_t M = n/lm::shape_shift(sh), A = par::layer_align(AmortizedScheme::kBlockS, sh.K, M), KR = sh.K - 1;
        const std::vector<ThreadCase> tcs = thread_cases({ 1, 3, 7, static_cast<int>(n/A) }, 7, static_cast<int>(n/A));
        intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N);
        for( const IpCase& ic : ips ) {
            const helper::Gadget g = helper::gadget_tag(ic.kind, ic.L, ic.Qm);
            pbt::TestRing tr(ic.Qm, g);
            const AccRing R = tr.ring(nullptr);
            std::mt19937_64 g2(ic.Qm ^ (ic.L << 8) ^ static_cast<uint64_t>(ic.kind));
            for( auto& x : src ) x = g2() % ic.Qm;
            const AmortizedScheme::P2Layer key = lm::random_layer_k(sh, g.rows(), false, ic.Qm, g2, true);   // keys in [Q - Q/16, Q)
            lm::layer_k(R, src.data(), ref.data(), sh, key, nullptr);
            std::vector<std::unique_ptr<kern::AccNtt>> engines;
            std::string engs = "HEXL";
            if( run_ifma ) { engines.push_back(std::make_unique<kern::AccNtt>(tr.hexl, kern::Arith::IFMA52)); engs += " + IFMA52"; }
            if( run_u32 && kern::bounds::fwd_final_ok(ic.Qm, 32) && kern::bounds::fwd_mult_ok(ic.Qm, 32) ) {
                engines.push_back(std::make_unique<kern::AccNtt>(tr.hexl, kern::Arith::U32));
                engs += " + U32";
            }
            const bool in8 = R.ref.in_place(false, 8), in4 = R.ref.in_place(false, 4);
            bool same = true, below = true;
            int largest = 0;
            size_t most = 0;
            std::string bad, err;
            auto run = [&](const AccRing& Re, const ThreadCase& c, const char* eng) {
                BootContext ctx;
                apply_case(ctx, c);
                const char* wrong = nullptr;
                const bool ran = p2k::runs([&] {
                    wrong = fresh_then_stale(ctx, [&](bool stale) {
                        std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                        scheme.p2_layer(Re, ctx, work.data(), sh, key, nullptr);
                        if( !stale ) {
                            // every partial sum a fresh run leaves (workspace rows, seam rows) below 2^62; where the plan does
                            // not reduce a seam's two partial sums first, head + its predecessor's tail below 2^62 too (seam
                            // rows as AmortizedScheme::seam_row lays them out: slot, head/tail, row u of K - 1 = 7)
                            for( const auto& tw : ctx.ws ) for( uint64_t x : tw.p2 ) below &= x<(uint64_t(1) << 62);
                            for( uint64_t x : ctx.seams ) below &= x<(uint64_t(1) << 62);
                            if( !in8 && !ctx.plans.empty() ) {
                                const par::LayerPlan& pl = ctx.plans.back();
                                auto seam = [&](const par::Piece& pc, bool tail, size_t u) {
                                    return ctx.seams.data() + ((static_cast<size_t>(pc.seam)*2 + (tail ? 1 : 0))*KR + u)*N;
                                };
                                for( const auto& pc : pl.pieces ) {
                                    if( pc.whole ) continue;
                                    for( size_t u=0; u<KR; u++ ) {
                                        const uint64_t* h = seam(pc, false, u);
                                        const uint64_t* tl = seam(pl.pieces[pc.pred], true, u);
                                        for( size_t k=0; k<N; k++ ) below &= pbt::u128(h[k]) + tl[k] < pbt::kTwo62;
                                    }
                                }
                            }
                        }
                        return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                    });
                }, err);
                if( (!ran || wrong) && bad.empty() ) {
                    bad = "; first difference: ";
                    bad += case_name(c);
                    bad += ", ";
                    bad += eng;
                    bad += ", ";
                    bad += ran ? wrong : "threw";
                }
                same &= ran && !wrong;
                if( !ctx.plans.empty() ) most = std::max(most, ctx.plans.back().seams);
                largest = std::max(largest, ctx.last_team);
            };
            for( const auto& c : tcs ) run(R, c, "HEXL");
            for( const auto& e : engines ) run(tr.ring(e.get()), tcs[1], kern::name(e->arith()));
            const bool plan_ok = R.ref.spr==ic.spr && in8==(ic.spr<8) && in4==(ic.spr<4);
            snprintf(msg, sizeof(msg), "Q=%lu %s (%zu rows): src_per_reduce %lu (expected %lu), in place with K = 8: %s, with K = 4: %s; middle "
                     "K=8 at b=1, K_0 stored, keys in [Q-Q/16, Q): P = 1, 3, 7, %zu owners, forward and reversed, fresh and on stale rows "
                     "(up to %zu split pieces)%s, %s engines: memcmp-equal to lm::layer_k, every workspace and seam row below 2^62%s%s%s",
                     static_cast<unsigned long>(ic.Qm), p2k::tag_name(ic.kind, ic.L, g).c_str(), g.rows(), static_cast<unsigned long>(R.ref.spr),
                     static_cast<unsigned long>(ic.spr), in8 ? "yes" : "no", in4 ? "yes" : "no", n/A, most, real_teams_note(largest).c_str(),
                     engs.c_str(), below ? "" : " (a row was NOT below 2^62)", bad.c_str(), err.empty() ? "" : (std::string("; threw: ") += err).c_str());
            check(same && below && plan_ok, msg);
        }
    }
}

// T4 [p2k] (spec S4 4.1): the smallest classes a middle layer takes, M = n/w = K (one block per class in S3b's and S4b's
// blocks, FIRST | LAST): K = 8 at w = n/8 and K = 4 at w = n/4, an exact and an approximate gadget, every digit (keys of the
// general make_p2_layer, rings ring_for(g)): every output selects its candidate (max noise < Q/16)
inline void test_p2k_small_m(AmortizedScheme& scheme)
{
    printf("  [p2k] T4: the smallest classes (M = K): K = 8 at w = n/8 and K = 4 at w = n/4, exact and approximate gadgets, every digit\n");
    const uint32_t lg = static_cast<uint32_t>(std::bit_width(n)) - 1;   // log2 n
    std::mt19937_64 gen(0x70704);
    intel::hexl::AlignedVector64<uint64_t> acc(n*N), work(n*N);
    std::vector<Poly> msgs;
    random_accumulators(scheme, acc.data(), msgs, gen);
    const Poly scaled(n, q);   // middle layers: no monomials
    p2k::PhaseOf phase(scheme);
    BootContext ctx;
    ctx.set_threads(scheme.threads());
    ctx.sched = scheme.schedule();
    char msg[900];
    for( const p2::LayerShape& sh : { p2k::middle_shape(3, lg-3), p2k::middle_shape(2, lg-2) } ) {
        bool ok = true;
        std::string parts, err;
        for( char kind : { 'E', 'A' } ) {
            const helper::Gadget g = helper::gadget_tag(kind, 4, Q);
            const bool der = p2k::derived_for(sh, g);
            const AccRing R = scheme.ring_for(g);
            double worst = 0;
            size_t outs = 0, wrapped = 0;
            for( size_t d=0; d<sh.K && ok; d++ ) {
                const bool ran = p2k::runs([&] {
                    const AmortizedScheme::P2Layer key = scheme.make_p2_layer(sh, g, d, (Q+2)/4, der);
                    std::memcpy(work.data(), acc.data(), n*N*sizeof(uint64_t));
                    scheme.p2_layer(R, ctx, work.data(), sh, key, nullptr);
                }, err);
                if( !ran ) { ok = false; break; }
                p2k::phase_errors(phase, work.data(), sh, d, msgs, scaled, [&](const p2k::Candidate& cd, const std::vector<int64_t>& e) {
                    for( int64_t x : e ) worst = std::max(worst, std::fabs(static_cast<double>(x)));
                    outs++;
                    wrapped += cd.wrap ? 1 : 0;
                });
            }
            ok &= worst<static_cast<double>(Q)/16;
            char part[200];
            snprintf(part, sizeof(part), "%s%s%s: %zu outputs (%zu wrapped), max noise %.0f%s", parts.empty() ? "" : "; ",
                     p2k::tag_name(kind, 4, g).c_str(), der ? " (K_0 derived)" : "", outs, wrapped, worst,
                     R.p2_blocked(sh, g, der) ? " (S3b's blocks)" : "");
            parts += part;
        }
        snprintf(msg, sizeof(msg), "%s, every digit: every output selects its candidate (max noise < Q/16): %s%s%s", p2k::shape_name(sh).c_str(),
                 parts.c_str(), err.empty() ? "" : "; threw: ", err.c_str());
        check(ok, msg);
    }
}

// T5 [p2k] (spec S4 4.1; design_stacka 2.2): the dropped term alone. With keys without noise (make_p2_layer(s, g, ..., noise =
// false): TEST builds only) of an approximate gadget an output is exactly its selected candidate minus that candidate's
// dropped part eps (c = sum_j g_j d_j + eps, coefficient by coefficient), so its phase error must be exactly -f_Q eps, through
// the candidate's monomial (first layer) and automorphism (wraps), coefficient by coefficient mod Q, with eps recomputed here
// from each source's coefficients by design_stacka 2.1's rounding (ties to even), not by the code under test, and f_Q eps by
// NTT products. Over the n outputs of the last digit (every source selected once; the most wrapped outputs) the phase error's
// variance / (|f_Q|^2 gamma2(W)) in [0.97, 1.03] and |mean| < 4 standard errors (one batch per output: its N coefficients
// share one convolution with f_Q). The first layer and middle layers of K = 4 and 8.
inline void test_p2k_dropped(AmortizedScheme& scheme)
{
    printf("  [p2k] T5: the dropped term alone (noiseless keys, approximate gadgets): every output's phase error == -f_Q eps of its "
           "candidate, exactly; its variance / (|f_Q|^2 gamma2(W)) and mean\n");
    const uint32_t lp = static_cast<uint32_t>(l_pos);
    struct Case { p2::LayerShape sh; size_t L; };
    const Case cases[] = { { p2k::first_shape(), 5 }, { p2k::middle_shape(2, lp-2), 4 }, { p2k::middle_shape(3, lp-3), 4 },
                           { p2k::middle_shape(3, 1), 5 } };
    std::mt19937_64 gen(0x70705);
    intel::hexl::AlignedVector64<uint64_t> acc(n*N), work(n*N);
    std::vector<Poly> msgs;
    random_accumulators(scheme, acc.data(), msgs, gen);
    Poly scaled(n, q);
    for( size_t i=0; i<n; i++ ) scaled[i] = (i%101==5) ? 0 : gen() % (2*N);
    auto& engine = scheme.get_engine_Q();
    std::vector<uint64_t> fh(N), coeff(N), eh(N);
    {
        const Poly fq = scheme.get_acc_sk();
        engine.ComputeForward(fh.data(), fq.data(), 1, 1);
    }
    const double nf = p2k::fq_norm2(scheme);
    p2k::PhaseOf phase(scheme);
    BootContext ctx;
    ctx.set_threads(scheme.threads());
    ctx.sched = scheme.schedule();
    char msg[900];
    for( const Case& c : cases ) {
        const p2::LayerShape& sh = c.sh;
        const helper::Gadget g = helper::gadget_tag('A', c.L, Q);
        const uint64_t W = g.drop, Om = approx::offset_mod(g, Q);
        const int64_t half = int64_t(1) << (W-1);
        // M_s - f_Q eps_s (coefficients mod Q) of every source s
        std::vector<Poly> mfe;
        mfe.reserve(n);
        bool eps_range = true;
        for( size_t s=0; s<n; s++ ) {
            engine.ComputeInverse(coeff.data(), acc.data() + s*N, 1, 1);
            for( size_t i=0; i<N; i++ ) {
                const int64_t e = p2k::dropped_part(g, Q, Om, coeff[i]);
                eps_range &= e>=-half && e<=half;
                eh[i] = e<0 ? Q - static_cast<uint64_t>(-e) : static_cast<uint64_t>(e);
            }
            engine.ComputeForward(eh.data(), eh.data(), 1, 1);
            for( size_t i=0; i<N; i++ ) eh[i] = mul_mod_u64(eh[i], fh[i], Q);
            engine.ComputeInverse(eh.data(), eh.data(), 1, 1);
            Poly m(N, Q);
            const Poly& ms = msgs[s];
            for( size_t i=0; i<N; i++ ) m[i] = ms[i]>=eh[i] ? ms[i] - eh[i] : ms[i] + Q - eh[i];
            mfe.push_back(std::move(m));
        }
        const AccRing R = scheme.ring_for(g);
        size_t mismatched = 0, outs = 0, wrapped = 0;
        double s1 = 0, s2 = 0, b1 = 0, b2 = 0;
        std::string err;
        bool ran_all = true;
        for( size_t d=0; d<sh.K; d++ ) {
            const bool ran = p2k::runs([&] {
                const AmortizedScheme::P2Layer key = scheme.make_p2_layer(sh, g, d, (Q+2)/4, false, false);
                std::memcpy(work.data(), acc.data(), n*N*sizeof(uint64_t));
                scheme.p2_layer(R, ctx, work.data(), sh, key, sh.first ? &scaled : nullptr);
            }, err);
            if( !ran ) { ran_all = false; break; }
            const bool stats = d+1==sh.K;
            for( size_t t=0; t<n; t++ ) {
                const p2k::Candidate cd = p2k::candidate(sh, d, t);
                const Poly pred = p2k::candidate_poly(mfe[cd.src], cd, scaled);   // the candidate's phase minus f_Q eps
                const Poly cand = p2k::candidate_poly(msgs[cd.src], cd, scaled);
                const std::vector<int64_t>& ph = phase(work.data() + t*N);
                double bs = 0;
                for( size_t i=0; i<N; i++ ) {
                    mismatched += ph[i]!=p2k::centred(pred[i], Q) ? 1 : 0;
                    if( !stats ) continue;
                    int64_t x = (ph[i] - p2k::centred(cand[i], Q)) % static_cast<int64_t>(Q);
                    if( x >  static_cast<int64_t>(Q/2) ) x -= static_cast<int64_t>(Q);
                    if( x < -static_cast<int64_t>(Q/2) ) x += static_cast<int64_t>(Q);
                    s1 += static_cast<double>(x);
                    s2 += static_cast<double>(x)*static_cast<double>(x);
                    bs += static_cast<double>(x);
                }
                if( stats ) {
                    const double bm = bs/static_cast<double>(N);
                    b1 += bm;
                    b2 += bm*bm;
                    outs++;
                    wrapped += cd.wrap ? 1 : 0;
                }
            }
        }
        const double cnt = static_cast<double>(outs)*static_cast<double>(N);
        const double mean = cnt>0 ? s1/cnt : 0, var = cnt>0 ? s2/cnt - mean*mean : 0, ratio = var/(nf*noise::gamma2(static_cast<uint32_t>(W)));
        const double no = static_cast<double>(outs);
        const double bvar = outs>1 ? (b2 - b1*b1/no)/(no - 1) : 0, se_mean = std::sqrt(std::max(0.0, bvar)/std::max(1.0, no));
        const bool ok = ran_all && eps_range && mismatched==0 && outs==n && ratio>=0.97 && ratio<=1.03 && std::fabs(mean)<4*se_mean;
        snprintf(msg, sizeof(msg), "%s, %s, %u digits x %lu outputs: phase error == -f_Q eps of the selected candidate in %s (%zu coefficients "
                 "differ); last digit (%zu wrapped outputs): variance / (|f_Q|^2 gamma2(%lu)) = %.4f (|f_Q|^2 = %.0f), mean %.2f (4 standard "
                 "errors over the outputs: %.2f)%s%s", p2k::shape_name(sh).c_str(), p2k::tag_name('A', c.L, g).c_str(), sh.K,
                 static_cast<unsigned long>(n), mismatched==0 && ran_all ? "every coefficient" : "NOT every coefficient", mismatched, wrapped,
                 static_cast<unsigned long>(W), ratio, nf, mean, 4*se_mean, eps_range ? "" : "; an eps outside [-2^(W-1), 2^(W-1)]",
                 err.empty() ? "" : (std::string("; threw: ") += err).c_str());
        check(ok, msg);
    }
}

// T7b [p2k] (spec S4 4.1, 3.P item 7): one key set of a schedule (its Poly keys kept), key coefficients 0 and h - 1: every
// layer of the schedule in order (one-hot layers by p2_layer, the tail by cmux_layer_ntt with ksk_aut) on the same random
// accumulators through the hexl ring (layer_ring(m) without a MAC plan, HEXL's NTT) and through the scheme's ring under every
// back end with blocks (rebind_kernels_for_test, per layer: exact K = 4 layers on S3b's blocks, at new shifts too, next to the
// reference bodies of K = 8 and approximate layers, with that back end's NTT engine; the scheme's team): memcmp of all n x N
// words after every layer
inline void test_p2k_backends(AmortizedScheme& s, const char* label, const std::string& spec)
{
    char msg[1000];
    const kern::Caps caps = klt::hw_caps();
    const kern::Backend orig = s.kernel_plan().resolved;
    s.prepare_ntt_keys();
    const p2::Schedule& S = s.p2_schedule();
    const auto& P = s.get_p2_layers();
    const auto& last = s.get_p2_last();
    const auto& ksk = s.get_ksk_aut();
    std::mt19937_64 gen(0x7b7b0 + spec.size());
    intel::hexl::AlignedVector64<uint64_t> src(n*N), A(n*N), A2(n*N), B(n*N), B2(n*N);
    for( auto& x : src ) x = gen() % Q;
    Poly scaled(n, q);
    for( size_t i=0; i<n; i++ ) scaled[i] = (i%89==7) ? 0 : gen() % (2*N);
    const size_t coeffs[2] = { 0, hamming-1 };
    bool ok = true;
    size_t nruns = 0;
    std::string bad, err, notes;
    for( kern::Backend b : klt::block_backends(caps) ) {
        std::string blk;
        const bool ran = p2k::runs([&] {
            s.rebind_kernels_for_test(b, &caps);
            BootContext ch, cb;
            cb.set_threads(s.threads());
            cb.sched = s.schedule();
            std::memcpy(A.data(), src.data(), n*N*sizeof(uint64_t));
            std::memcpy(B.data(), src.data(), n*N*sizeof(uint64_t));
            uint64_t* a = A.data();
            uint64_t* a2 = A2.data();
            uint64_t* bb = B.data();
            uint64_t* b2 = B2.data();
            for( size_t k : coeffs ) {
                for( size_t m=0; m<S.layers.size(); m++ ) {
                    const p2::LayerShape& sh = S.layers[m];
                    const AccRing rb = s.layer_ring(m);
                    AccRing rh = rb;
                    rh.mac = nullptr;
                    rh.eng = nullptr;
                    if( sh.tail ) {
                        s.cmux_layer_ntt(rh, ch, a, a2, lm::shape_shift(sh), last[k], ksk);
                        std::swap(a, a2);
                        s.cmux_layer_ntt(rb, cb, bb, b2, lm::shape_shift(sh), last[k], ksk);
                        std::swap(bb, b2);
                    } else {
                        s.p2_layer(rh, ch, a, sh, P[k][m], m==0 ? &scaled : nullptr);
                        s.p2_layer(rb, cb, bb, sh, P[k][m], m==0 ? &scaled : nullptr);
                        if( k==0 && rb.p2_blocked(sh, *rb.g, P[k][m].k0_derived) ) {
                            blk += blk.empty() ? "" : ",";
                            blk += std::to_string(m);
                        }
                    }
                    nruns++;
                    if( std::memcmp(a, bb, n*N*sizeof(uint64_t))!=0 ) {
                        ok = false;
                        if( bad.empty() ) {
                            char where[128];
                            snprintf(where, sizeof(where), "; first difference: %s, key coefficient %zu, layer %zu", kern::name(b), k, m);
                            bad = where;
                        }
                    }
                }
            }
        }, err);
        ok &= ran;
        notes += notes.empty() ? "" : ", ";
        notes += kern::name(b);
        notes += blk.empty() ? " (no layer blocked)" : " (S3b's blocks: layers ";
        if( !blk.empty() ) { notes += blk; notes += ")"; }
    }
    std::string err2;
    ok &= p2k::runs([&] { s.rebind_kernels_for_test(orig, &caps); }, err2);
    snprintf(msg, sizeof(msg), "T7b schedule %s %s: key coefficients 0 and h-1, %zu layers each, %zu layer runs: the hexl ring and the scheme's "
             "ring under %s memcmp-equal after every layer%s%s%s", label, spec.empty() ? "(today's layout)" : spec.c_str(), S.layers.size(),
             nruns, notes.c_str(), bad.c_str(), err.empty() && err2.empty() ? "" : "; threw: ", err.empty() ? err2.c_str() : err.c_str());
    check(ok, msg);
}

// T7 (NAND part) for one schedule, then T7b on its keys
inline void test_p2k_nand(const char* label, const std::string& spec)
{
    char msg[1000], note[96];
    AmortizedScheme s;
    p2k::keygen_schedule(s, spec);
    std::vector<noise::LayerTerm> terms;
    const noise::Budget b = p2k::schedule_model(s, terms);
    const double sigma = std::sqrt(b.E_p2);
    const double lp = std::max(noise::log2_pfail(b.E_p2, q), noise::log2_pfail(b.E_corrected, q));   // the P2 and the P0 path
    const bool count = p2k::counts_wrong(lp, note, sizeof(note));
    const uint64_t dq = (q+2)/4;
    Poly pt_a = generate_random_binary(n, q), pt_b = generate_random_binary(n, q);
    auto ct_a = s.encrypt(pt_a, dq), ct_b = s.encrypt(pt_b, dq);
    const Poly ct = s.nand(ct_a, ct_b);
    Poly expect(n, q);
    for( size_t i=0; i<n; i++ ) expect[i] = (pt_a[i] + pt_b[i])<2 ? 1 : 0;
    // the blind rotation alone (its accumulators: T7's noise band), then its finalize: the same calls as bootstrapping_p2
    BootContext ctx;
    ctx.set_threads(s.threads());
    ctx.sched = s.schedule();
    Poly c3 = ct;
    std::vector<uint64_t> bits(n);
    for( size_t i=0; i<n; i++ ) bits[i] = expect[i];
    const uint64_t* acc = s.blind_rotate_p2(ctx, c3);
    const double r_acc = p2k::acc_rms(s, acc, s.nand_offset(), bits, 2)/std::sqrt(b.blind_p2);
    const Poly parts = s.finalize_ntt(ctx, acc, s.nand_offset());
    Poly c2 = ct, c0 = ct;
    Poly bs2 = s.bootstrapping_p2(c2);
    Poly bs0 = s.bootstrapping_ntt(c0);
    const bool same = equal(parts, bs2);
    const Poly d2 = s.decrypt_msg(bs2, 2), d0 = s.decrypt_msg(bs0, 2);
    size_t differ = 0;
    for( size_t i=0; i<n; i++ ) differ += d2[i]!=d0[i] ? 1 : 0;
    const p2k::OutNoise o = p2k::out_noise(s, bs2, expect, 2, sigma);
    const p2::Schedule& S = s.p2_schedule();
    snprintf(msg, sizeof(msg), "T7 NAND under schedule %s %s (%zu EncV / %zu rows per key coefficient): %zu of %lu outputs wrong, %zu differ from "
             "the P0 path (%s); blind rotation (accumulators) rms / the schedule's bracket sqrt(blind_p2) %.0f: %.3f; bootstrapping_p2 %s "
             "finalize_ntt(blind_rotate_p2); output error / sqrt(E_p2) %.1f (external key switch %.0f %% of E_p2): spread %.3f, mean %+.3f, "
             "rms %.3f", label, spec.empty() ? "(today's layout)" : spec.c_str(), S.encv_per_coeff(p2k::kDeriveBuild),
             S.rows_per_coeff(p2k::kDeriveBuild), o.wrong, static_cast<unsigned long>(n), differ, note, std::sqrt(b.blind_p2), r_acc,
             same ? "==" : "!=", sigma, 100.0*b.E_ks/b.E_p2, o.spread, o.offset, o.rms);
    check((!count || (o.wrong==0 && differ==0)) && same && p2k::acc_band(r_acc), msg);
    test_p2k_backends(s, label, spec);
}

// T7 (LUT part): p = 4 with a table that is not symmetric (an accumulator that wraps must start from tv(X^-1): with tv it
// would read another entry), then a second bootstrap of its output (bootstrapped input noise). The second blind
// rotation's band reads the slots whose first bootstrap decrypted right: where the 0-wrong check is off (n p_fail >=
// 2^-10), a wrong slot makes the second blind rotation select another entry of {2,0,3,1} than l2 expects, an error of
// k Q/(2p) (k = 2 or 3 for its neighbours, several sqrt(blind_p2)) that is not blind-rotation noise. With no wrong slot
// every slot is read, as before.
inline void test_p2k_lut(const char* label, const std::string& spec)
{
    const uint64_t p = 4;
    char msg[1000], note[96];
    AmortizedScheme s;
    s.set_message_modulus(p);
    p2k::keygen_schedule(s, spec);
    std::vector<noise::LayerTerm> terms;
    const noise::Budget b = p2k::schedule_model(s, terms);
    const double sigma = std::sqrt(b.E_p2);
    const bool count = p2k::counts_wrong(noise::log2_pfail_lut(b, b.E_p2, q, 1.0), note, sizeof(note));
    const auto lut1 = s.make_lut({ 1, 3, 0, 2 }), lut2 = s.make_lut({ 2, 0, 3, 1 });
    Poly m = generate_random_message(n, q, p);
    auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
    Poly e1(n, q), e2(n, q);
    std::vector<uint64_t> l1(n), l2(n);
    for( size_t i=0; i<n; i++ ) { e1[i] = lut1.table[m[i]]; e2[i] = lut2.table[e1[i]]; l1[i] = e1[i]; l2[i] = e2[i]; }
    BootContext ctx;
    ctx.set_threads(s.threads());
    ctx.sched = s.schedule();
    const double sb = std::sqrt(b.blind_p2);
    Poly c1 = ct;
    const double r1 = p2k::acc_rms(s, s.blind_rotate_p2(ctx, c1, lut1), lut1.offset, l1, p)/sb;   // the blind rotations alone (T7's band)
    Poly out1 = s.bootstrapping_p2(ct, lut1);
    const p2k::OutNoise o1 = p2k::out_noise(s, out1, e1, p, sigma);
    const Poly d1 = s.decrypt_msg(out1, p);
    std::vector<char> right(n);
    size_t n_right = 0;
    for( size_t i=0; i<n; i++ ) { right[i] = (d1[i]==e1[i]); n_right += right[i]; }
    Poly c2 = out1;
    const double r2 = p2k::acc_rms(s, s.blind_rotate_p2(ctx, c2, lut2), lut2.offset, l2, p, &right)/sb;
    Poly out2 = s.bootstrapping_p2(out1, lut2);
    const p2k::OutNoise o2 = p2k::out_noise(s, out2, e2, p, sigma);
    snprintf(msg, sizeof(msg), "T7 p=4 lookup table {1,3,0,2} (wrapping accumulators start from tv(X^-1)) under schedule %s %s: %zu of %lu outputs "
             "wrong (%s), blind rotation rms / sqrt(blind_p2) %.0f: %.3f, output error / sqrt(E_p2) %.1f: spread %.3f, mean %+.3f, rms %.3f; a "
             "second bootstrap of the output with {2,0,3,1}: %zu wrong, blind rotation %.3f (the %zu slots the first decrypted right), "
             "output spread %.3f, mean %+.3f, rms %.3f", label,
             spec.empty() ? "(today's layout)" : spec.c_str(), o1.wrong, static_cast<unsigned long>(n), note, sb, r1, sigma, o1.spread,
             o1.offset, o1.rms, o2.wrong, r2, n_right, o2.spread, o2.offset, o2.rms);
    check((!count || (o1.wrong==0 && o2.wrong==0)) && p2k::acc_band(r1) && p2k::acc_band(r2), msg);
}

// T7 (two keys): NAND under the dense key F, the blind rotation under f_s (its P2 keys follow the schedule)
inline void test_p2k_two_key(const char* label, const std::string& spec)
{
    const double sigma_e = 40.0;
    char msg[900], note[96];
    AmortizedScheme s;
    s.set_two_key(true);
    p2k::keygen_schedule(s, spec, sigma_e);
    std::vector<noise::LayerTerm> terms;
    noise::Budget b = p2k::schedule_model(s, terms);
    b.V_2k = noise::two_key_variance(n, sigma_e, q);
    const double sigma = std::sqrt(b.E_p2);
    const bool count = p2k::counts_wrong(noise::log2_pfail_nand(b, b.E_p2, q), note, sizeof(note));
    const uint64_t dq = (q+2)/4;
    Poly pt_a = generate_random_binary(n, q), pt_b = generate_random_binary(n, q);
    auto ct_a = s.encrypt(pt_a, dq), ct_b = s.encrypt(pt_b, dq);
    Poly ct = s.nand(ct_a, ct_b);
    Poly expect(n, q);
    for( size_t i=0; i<n; i++ ) expect[i] = (pt_a[i] + pt_b[i])<2 ? 1 : 0;
    BootContext ctx;
    ctx.set_threads(s.threads());
    ctx.sched = s.schedule();
    std::vector<uint64_t> bits(n);
    for( size_t i=0; i<n; i++ ) bits[i] = expect[i];
    Poly c1 = ct;
    const double r_acc = p2k::acc_rms(s, s.blind_rotate_p2(ctx, c1), s.nand_offset(), bits, 2)/std::sqrt(b.blind_p2);   // under f_s
    Poly bs = s.bootstrapping_p2(ct);
    const p2k::OutNoise o = p2k::out_noise(s, bs, expect, 2, sigma);
    snprintf(msg, sizeof(msg), "T7 two-key P2 NAND (sigma_e = %.0f) under schedule %s %s: %zu of %lu outputs wrong (%s), blind rotation rms / "
             "sqrt(blind_p2) %.0f: %.3f, output error / sqrt(E_p2) %.1f: spread %.3f, mean %+.3f, rms %.3f", sigma_e, label,
             spec.empty() ? "(today's layout)" : spec.c_str(), o.wrong, static_cast<unsigned long>(n), note, std::sqrt(b.blind_p2), r_acc,
             sigma, o.spread, o.offset, o.rms);
    check((!count || o.wrong==0) && p2k::acc_band(r_acc), msg);
}

// T7 [p2k] (spec S4 4.1): end to end under the schedules of test_schedules(l_pos): NAND under (a), (b) and (c) decrypts to
// NAND and to the P0 path's bits (bootstrapping_ntt of the same keys); a p = 4 lookup table that is not symmetric under (a)
// and a second bootstrap of its output; two-key P2 NAND under (a); in P2_DERIVE_K0 builds every part with (d) and today's
// layout instead (a skip line for (a)-(c)). "0 wrong" where the model's n p_fail < 2^-10 (otherwise the line says it is not
// checked and names the value). The noise band [0.8, 1.15] applies to the blind rotation of every bootstrap: the rms of its
// accumulators' extracted values (p2k::acc_rms) / the schedule's bracket sqrt(blind_p2), which is what a schedule changes.
// The output error / sqrt(E_p2) (spread around the mean, mean, rms) is printed, not checked: E_p2 adds the modulus switch
// and the external key switch at q, which no schedule changes and which dominates it where Q is large (95 % of E_p2 at the
// U32 edge Q = 203,274,241 [Mod]), and one key's key switch carries an offset structure the model leaves out ([lut]'s note
// above; at the U32 edge one NAND key set of five gave an output spread of 1.170, rms 1.193 [M]). T7b runs on each NAND
// key set.
inline void test_p2k_end_to_end()
{
    printf("  [p2k] T7/T7b: bootstraps under test_schedules(l_pos) (NAND vs the P0 path, a p = 4 table with a wrap start and a "
           "chained bootstrap, two keys); each NAND key set's layers under hexl and every back end\n");
    const TestSchedules* ts = test_schedules(l_pos);
    if( !ts ) { p2k::no_schedules("T7 and T7b"); return; }
    std::vector<std::pair<std::string, std::string>> nand, one;
    if( p2k::kDeriveBuild ) {
        printf("    skip: schedules (a) %s, (b) %s, (c) %s: a P2_DERIVE_K0 build takes exact 2-bit schedules only (set_p2_schedule "
               "refuses approximate and 3-bit layers): (d) %s and today's layout instead\n", ts->a, ts->b, ts->c, ts->d);
        nand = { { "(d)", ts->d }, { "today", "" } };
        one = nand;
    } else {
        nand = { { "(a)", ts->a }, { "(b)", ts->b }, { "(c)", ts->c } };
        one = { { "(a)", ts->a } };
    }
    for( const auto& [label, spec] : nand ) test_p2k_nand(label.c_str(), spec);
    for( const auto& [label, spec] : one ) test_p2k_lut(label.c_str(), spec);
    for( const auto& [label, spec] : one ) test_p2k_two_key(label.c_str(), spec);
}

namespace p2k {

// T8's constants: /home/user/r4_notes/S4a/t8_constants.py on scripts/noise_model.py (%.17g; python.md section 11)
struct T8Layer { uint32_t k; double units, gsum; uint32_t drop; };
struct T8Case {
    size_t n; uint64_t q, Q, h; size_t lpos; uint64_t p, q_ks, ks_B, ks_l, ks_drop;   // q_ks 0: the key switch at q
    const char* spec; const char* text; bool derived; std::vector<T8Layer> layers; bool tail;
    double E_layers, E_dropped, blind_p2, E_p2, log2_pfail;
    size_t encv, rows; uint64_t bsk, transforms, macs;
};

inline const std::vector<T8Case>& t8_cases()
{
    static const std::vector<T8Case> cases = {
        { 2048, 946177, 25417729, 46, 7, 2, 0, 4, 7, 6, "2/A5,3/A4,3/A5", "2/A5,3/A4,3/A5", false, {{2, 4.0, 342.0, 5}, {3, 8.0, 1024.5, 7}, {3, 8.0, 342.0, 5}}, false,
          5214106647.0, 579073047.0, 5214108695.0, 21039668.469002567, -123.91524007352984,
          36, 129, 48611328, 644, 3496 },
        { 2048, 946177, 25417729, 46, 7, 4, 0, 4, 7, 6, "2/A5,3/A4,3/A5", "2/A5,3/A4,3/A5", false, {{2, 4.0, 342.0, 5}, {3, 8.0, 1024.5, 7}, {3, 8.0, 342.0, 5}}, false,
          6951113751.0, 2316080151.0, 6951121943.0, 31859843.181235053, -80.90549591049664,
          36, 129, 48611328, 644, 3496 },
        { 2048, 946177, 25417729, 46, 7, 4, 67043329, 64, 3, 8, "2/A5,3/A4,3/A5", "2/A5,3/A4,3/A5", false, {{2, 4.0, 342.0, 5}, {3, 8.0, 1024.5, 7}, {3, 8.0, 342.0, 5}}, false,
          6951113751.0, 2316080151.0, 6951121943.0, 9881911.4131829068, -240.26131182157727,
          36, 129, 48611328, 644, 3496 },
        { 2048, 946177, 25417729, 46, 7, 2, 0, 4, 7, 6, "2,3,2,1", "2/E4,3/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          15310684160.0, 0.0, 15330265088.0, 35057693.092291035, -75.612764976979363,
          29, 116, 43712512, 736, 3312 },
        { 2048, 946177, 25417729, 46, 7, 4, 0, 4, 7, 6, "2,3,2,1", "2/E4,3/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          15310684160.0, 0.0, 15330271232.0, 43470885.606072351, -60.452721162145622,
          29, 116, 43712512, 736, 3312 },
        { 2048, 946177, 25417729, 46, 7, 4, 67043329, 64, 3, 8, "2,3,2,1", "2/E4,3/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          15310684160.0, 0.0, 15330271232.0, 21492953.838020202, -117.04568516953573,
          29, 116, 43712512, 736, 3312 },
        { 2048, 946177, 25417729, 46, 7, 2, 0, 4, 7, 6, "", "2/E4,2/E4,2/E4,2/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}}, false,
          14410055680.0, 0.0, 14410057728.0, 33782555.685366683, -78.354879150325814,
          27, 108, 40697856, 736, 3128 },
        { 2048, 946177, 25417729, 46, 7, 4, 0, 4, 7, 6, "", "2/E4,2/E4,2/E4,2/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}}, false,
          14410055680.0, 0.0, 14410063872.0, 42195748.199147999, -62.161795351840333,
          27, 108, 40697856, 736, 3128 },
        { 2048, 946177, 25417729, 46, 7, 4, 67043329, 64, 3, 8, "", "2/E4,2/E4,2/E4,2/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}}, false,
          14410055680.0, 0.0, 14410063872.0, 20217816.431095846, -123.94125652668666,
          27, 108, 40697856, 736, 3128 },
        { 2048, 946177, 25417729, 46, 7, 4, 0, 4, 7, 6, "", "2/E4,2/E4,2/E4,2/E4", true, {{2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}}, false,
          21615083520.0, 0.0, 21615091712.0, 52179802.78953445, -50.966994847680532,
          23, 92, 34668544, 736, 2392 },
        { 4096, 1892353, 25417729, 32, 9, 2, 0, 4, 8, 5, "2/A4,3/A4,3/A4,2/A4", "2/A4,3/A4,3/A4,2/A4", false, {{2, 4.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {2, 4.0, 1024.5, 7}}, false,
          7877601984.0, 1432005312.0, 7877604032.0, 69537212.938046053, -149.26394207149031,
          43, 129, 33816576, 512, 2432 },
        { 4096, 1892353, 25417729, 32, 9, 4, 0, 4, 8, 5, "2/A4,3/A4,3/A4,2/A4", "2/A4,3/A4,3/A4,2/A4", false, {{2, 4.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {2, 4.0, 1024.5, 7}}, false,
          12173093568.0, 5727496896.0, 12173101760.0, 95468113.885350659, -107.14830389325937,
          43, 129, 33816576, 512, 2432 },
        { 4096, 1892353, 25417729, 32, 9, 4, 133857281, 256, 2, 11, "2/A4,3/A4,3/A4,2/A4", "2/A4,3/A4,3/A4,2/A4", false, {{2, 4.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {2, 4.0, 1024.5, 7}}, false,
          12173093568.0, 5727496896.0, 12173101760.0, 74340678.296811268, -135.78837694876881,
          43, 129, 33816576, 512, 2432 },
        { 4096, 1892353, 25417729, 32, 9, 2, 0, 4, 8, 5, "2,3,2,2,1", "2/E4,3/E4,2/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          13157007360.0, 0.0, 13176588288.0, 98908531.603576079, -105.9231637066885,
          36, 144, 37748736, 640, 2816 },
        { 4096, 1892353, 25417729, 32, 9, 4, 0, 4, 8, 5, "2,3,2,2,1", "2/E4,3/E4,2/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          13157007360.0, 0.0, 13176594432.0, 101030293.65866536, -101.55078680654759,
          36, 144, 37748736, 640, 2816 },
        { 4096, 1892353, 25417729, 32, 9, 4, 133857281, 256, 2, 11, "2,3,2,2,1", "2/E4,3/E4,2/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          13157007360.0, 0.0, 13176594432.0, 79902858.070125967, -126.82459109080439,
          36, 144, 37748736, 640, 2816 },
        { 4096, 1892353, 25417729, 32, 9, 2, 0, 4, 8, 5, "", "2/E4,2/E4,2/E4,2/E4,2/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}}, false,
          12530483200.0, 0.0, 12530485248.0, 95327298.415891051, -109.78190139772865,
          34, 136, 35651584, 640, 2688 },
        { 4096, 1892353, 25417729, 32, 9, 4, 0, 4, 8, 5, "", "2/E4,2/E4,2/E4,2/E4,2/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}}, false,
          12530483200.0, 0.0, 12530491392.0, 97449060.470980316, -105.08343172839494,
          34, 136, 35651584, 640, 2688 },
        { 4096, 1892353, 25417729, 32, 9, 4, 133857281, 256, 2, 11, "", "2/E4,2/E4,2/E4,2/E4,2/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}}, false,
          12530483200.0, 0.0, 12530491392.0, 76321624.882440925, -132.45090718313227,
          34, 136, 35651584, 640, 2688 },
        { 4096, 1892353, 25417729, 32, 9, 4, 0, 4, 8, 5, "", "2/E4,2/E4,2/E4,2/E4,2/E4", true, {{2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}}, false,
          18795724800.0, 0.0, 18795732992.0, 132176170.1697443, -78.737707396564147,
          29, 116, 30408704, 640, 2048 },
        { 8192, 5767169, 25417729, 26, 10, 2, 0, 16, 4, 7, "2/A4,3/A4,3/A4,3/A4", "2/A4,3/A4,3/A4,3/A4", false, {{2, 4.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}}, false,
          7273392828.0, 1163504316.0, 7273394876.0, 746349006.94714952, -129.62543989871293,
          51, 153, 32587776, 416, 2288 },
        { 8192, 5767169, 25417729, 26, 10, 4, 0, 16, 4, 7, "2/A4,3/A4,3/A4,3/A4", "2/A4,3/A4,3/A4,3/A4", false, {{2, 4.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}}, false,
          10763479740.0, 4653591228.0, 10763487932.0, 959603519.3852458, -99.811009776577549,
          51, 153, 32587776, 416, 2288 },
        { 8192, 5767169, 25417729, 26, 10, 4, 133857281, 256, 2, 11, "2/A4,3/A4,3/A4,3/A4", "2/A4,3/A4,3/A4,3/A4", false, {{2, 4.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}, {3, 8.0, 1024.5, 7}}, false,
          10763479740.0, 4653591228.0, 10763487932.0, 660425943.19385791, -142.43412189693868,
          51, 153, 32587776, 416, 2288 },
        { 8192, 5767169, 25417729, 26, 10, 2, 0, 16, 4, 7, "2,3,3,2,1", "2/E4,3/E4,3/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          12726272000.0, 0.0, 12745852928.0, 1028079793.2707512, -94.986835693645162,
          44, 176, 37486592, 520, 2704 },
        { 8192, 5767169, 25417729, 26, 10, 4, 0, 16, 4, 7, "2,3,3,2,1", "2/E4,3/E4,3/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          12726272000.0, 0.0, 12745859072.0, 1061659117.5735781, -90.664079403309501,
          44, 176, 37486592, 520, 2704 },
        { 8192, 5767169, 25417729, 26, 10, 4, 133857281, 256, 2, 11, "2,3,3,2,1", "2/E4,3/E4,3/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {3, 8.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          12726272000.0, 0.0, 12745859072.0, 762481541.38219011, -124.22972073205443,
          44, 176, 37486592, 520, 2704 },
        { 8192, 5767169, 25417729, 26, 10, 2, 0, 16, 4, 7, "", "2/E4,2/E4,2/E4,2/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          10690068480.0, 0.0, 10709649408.0, 923252819.1115191, -105.41358009970348,
          35, 140, 29818880, 624, 2288 },
        { 8192, 5767169, 25417729, 26, 10, 4, 0, 16, 4, 7, "", "2/E4,2/E4,2/E4,2/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          10690068480.0, 0.0, 10709655552.0, 956832143.41434598, -100.08602890789996,
          35, 140, 29818880, 624, 2288 },
        { 8192, 5767169, 25417729, 26, 10, 4, 133857281, 256, 2, 11, "", "2/E4,2/E4,2/E4,2/E4,2/E4,1/E4", false, {{2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {2, 4.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          10690068480.0, 0.0, 10709655552.0, 657654567.22295797, -143.00504922332451,
          35, 140, 29818880, 624, 2288 },
        { 8192, 5767169, 25417729, 26, 10, 4, 0, 16, 4, 7, "", "2/E4,2/E4,2/E4,2/E4,2/E4,1/E4", true, {{2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {2, 6.0, 2390.0, 0}, {1, 1.0, 2390.0, 0}}, true,
          15780577280.0, 0.0, 15800164352.0, 1218899578.8124263, -79.516898641261818,
          30, 120, 25559040, 624, 1768 },
    };
    return cases;
}

}  // namespace p2k

// T8 [p2k] (spec S4 4.1): the C++ model against noise_model.py: noise::budget() with explicit inputs (n = 2048 / 4096 / 8192
// VAR8 sets: q, h, l_pos, N = 1024, Q = 25,417,729, s2 = 8, gadget_Q = aut gadget = {7,6,6,6}, the external key switch's
// gadget, all built here; three schedules each: the Stack A schedule of test_schedules (a), an exact mixed schedule with a
// tail (c), today's layout; the key switch at q (p = 2 and 4) and raised (p = 4); today's layout with K_0 derived) against
// the Python role's constants: the per-layer terms Schedule::parse gives (k, units, gamma2 sum, dropped bits) exactly;
// E_layers, E_dropped, the bracket, E_p2 and log2 p_fail within 1e-9 relative; EncV and rows per key coefficient, the BSK
// (h rows N 8 bytes), transforms (h sum_m (1 + g_m.fwd())) and MACs (the C++ profile's convention: K' R per source and
// layer, K monomial products in the first layer) per message exactly. Independent of the build's parameters.
inline void test_p2k_model()
{
    printf("  [p2k] T8: noise::budget() with explicit inputs == noise_model.py's constants (n = 2048 / 4096 / 8192 VAR8, three schedules, "
           "KS at q and raised, K_0 derived): 1e-9; EncV, rows, BSK, transforms, MACs exact\n");
    const uint64_t QV = 25417729;
    const helper::Gadget gQ = helper::init_gadget_widths({ 7, 6, 6, 6 }, QV), gAut = gQ;
    char msg[900];
    for( size_t nn : { size_t(2048), size_t(4096), size_t(8192) } ) {
        size_t cnt = 0;
        bool ok = true;
        double worst = 0;
        std::string bad;
        for( const p2k::T8Case& c : p2k::t8_cases() ) {
            if( c.n!=nn ) continue;
            cnt++;
            const char* what = nullptr;
            std::string err;
            const bool ran = p2k::runs([&] {
                const helper::Gadget gq = helper::init_gadget(c.ks_B, c.q_ks ? c.q_ks : c.q, c.ks_drop);
                const p2::Schedule S = p2::Schedule::parse(c.spec, c.Q, c.lpos, gQ, 0);
                std::vector<noise::LayerTerm> terms;
                uint64_t tr = 0, macs = 0;
                for( const p2::LayerShape& l : S.layers ) {
                    const helper::Gadget& g = S.gadgets.at(l.gadget);
                    const bool der = c.derived && !l.tail && l.K==4 && g.kind==helper::Gadget::EXACT && g.drop==0;
                    noise::LayerTerm t;
                    t.k = l.k;
                    t.units = noise::layer_units(l.k, der);
                    t.gsum = noise::gadget_gamma2_sum(g);
                    t.drop = static_cast<uint32_t>(g.drop);
                    terms.push_back(t);
                    tr += 1 + g.fwd();
                    macs += (l.K - (der ? 1 : 0))*g.rows() + (l.first ? l.K : 0);
                }
                bool lay = gq.L==c.ks_l && terms.size()==c.layers.size() && S.has_tail()==c.tail;
                for( size_t i=0; lay && i<terms.size(); i++ ) {
                    lay &= terms[i].k==c.layers[i].k && terms[i].units==c.layers[i].units && terms[i].gsum==c.layers[i].gsum
                        && terms[i].drop==c.layers[i].drop;
                }
                if( !lay ) { what = "the layer terms or the key-switch gadget"; return; }
                noise::ModelInputs in;
                in.n = c.n;  in.q = c.q;  in.N = 1024;  in.Q = c.Q;  in.h = c.h;  in.lpos = c.lpos;
                in.gQ = &gQ;  in.gAut = &gAut;  in.gq = &gq;
                in.s2 = 8.0;  in.v = 0.5;  in.sigma2 = 0.5;  in.p_msg = c.p;  in.q_ks = c.q_ks;  in.vF = 0.5;
                in.layers = &terms;
                in.layers_tail = S.has_tail();
                const noise::Budget b = noise::budget(in);
                const double lp = c.p>2 ? noise::log2_pfail_lut(b, b.E_p2, c.q, 1.0) : noise::log2_pfail(b.E_p2, c.q);
                auto rel = [&](double x, double ref) { const double r = ref!=0 ? std::fabs(x - ref)/std::fabs(ref) : std::fabs(x); worst = std::max(worst, r); return r<=1e-9; };
                if( !(rel(b.E_layers, c.E_layers) && rel(b.E_dropped, c.E_dropped) && rel(b.blind_p2, c.blind_p2) && rel(b.E_p2, c.E_p2)
                      && rel(lp, c.log2_pfail)) ) {
                    what = "the model values";
                    return;
                }
                const size_t encv = S.encv_per_coeff(c.derived), rows = S.rows_per_coeff(c.derived);
                if( encv!=c.encv || rows!=c.rows || c.h*rows*1024*8!=c.bsk || c.h*tr!=c.transforms || c.h*macs!=c.macs ) what = "the counts";
            }, err);
            if( !ran ) what = "an exception";
            if( what ) {
                ok = false;
                if( bad.empty() ) {
                    bad = "; first difference: ";
                    bad += c.text;
                    bad += c.derived ? " (K_0 derived)" : "";
                    char b[64];
                    snprintf(b, sizeof(b), " p=%lu%s: ", static_cast<unsigned long>(c.p), c.q_ks ? " raised" : "");
                    bad += b;
                    bad += what;
                    if( !err.empty() ) { bad += " ("; bad += err; bad += ")"; }
                }
            }
        }
        snprintf(msg, sizeof(msg), "n=%zu: %zu cases (Stack A, exact mixed with a tail, today's layout; KS at q p = 2 / 4, raised p = 4; K_0 "
                 "derived): layer terms, EncV, rows, BSK, transforms, MACs exact, E_layers, E_dropped, bracket, E_p2, log2 p_fail within 1e-9 "
                 "(largest relative difference %.2e)%s", nn, cnt, worst, bad.c_str());
        check(ok && cnt==10, msg);
    }
}

// T11 [p2k] (spec S4 4.1): the Stack A shapes as pieces and teams (R4-5's rules for layers of any K): every one-hot layer of
// the build's schedules (a) and (b) of test_schedules(l_pos) that is no exact K = 4 layer, and a middle K = 4 approximate
// layer (so: the first layer approximate; middle K = 8 exact and approximate; middle K = 4 approximate), on random
// accumulators and keys (K_0 stored) at ring_for(g) of the shared scheme: simulated owners P = 1, 3, 7, 64, n/A, forward and
// reversed, fresh and on stale rows (fresh_then_stale), and real teams T = 2, 3, 4 in OpenMP builds: memcmp-equal to the same
// body with one owner and to lm::layer_k. Then an exact K = 4 middle layer at a shift today's layouts never use (b = 4: w =
// 16; today's middle layers sit at odd b) through the shared scheme's ring under every back end with blocks (S3b's blocks at
// that shift) against the hexl ring and lm::layer_k, K_0 stored and derived, with the same pieces and teams.
inline void test_p2k_pieces(AmortizedScheme& scheme)
{
    printf("  [p2k] T11: the Stack A shapes as pieces (P = 1, 3, 7, 64, n/A, both orders, fresh and stale) and real teams == one owner == "
           "lm::layer_k; an exact K = 4 layer at b = 4 on S3b's blocks of every back end == the hexl ring\n");
    char msg[1100];
    struct ShapeCase { p2::LayerShape sh; helper::Gadget g; std::string label; };
    std::vector<ShapeCase> shapes;
    auto add = [&](p2::LayerShape sh, const helper::Gadget& g, const std::string& label) {
        sh.gadget = 0;
        const bool exact4 = sh.K==4 && g.kind==helper::Gadget::EXACT;
        for( const auto& c : shapes ) {
            if( c.sh.first==sh.first && c.sh.K==sh.K && c.sh.bit_offset==sh.bit_offset && approx::same_gadget(c.g, g) ) return;
        }
        if( !exact4 ) shapes.push_back({ sh, g, label });
    };
    const TestSchedules* ts = test_schedules(l_pos);
    if( ts ) {
        for( const char* spec : { ts->a, ts->b } ) {
            const p2::Schedule S = p2::Schedule::parse(spec, Q, l_pos, scheme.gadget_Q, 0);
            for( size_t m=0; m<S.layers.size(); m++ ) {
                if( S.layers[m].tail ) continue;
                char lb[96];
                snprintf(lb, sizeof(lb), "%s layer %zu", spec, m);
                add(S.layers[m], S.gadgets[S.layers[m].gadget], lb);
            }
        }
    } else {
        p2k::no_schedules("T11's schedule layers (the fixed Stack A shapes below run)");
        add(p2k::first_shape(), helper::gadget_tag('A', 4, Q), "first A4");
        add(p2k::middle_shape(3, 1), helper::gadget_tag('E', 4, Q), "middle K = 8 E4 at b = 1");
        add(p2k::middle_shape(3, 1), helper::gadget_tag('A', 4, Q), "middle K = 8 A4 at b = 1");
    }
    bool k4a = false;
    for( const auto& c : shapes ) k4a |= !c.sh.first && c.sh.K==4;
    if( !k4a ) add(p2k::middle_shape(2, 1), helper::gadget_tag('A', 4, Q), "middle K = 4 A4 at b = 1");

    std::mt19937_64 gen(0x70711);
    intel::hexl::AlignedVector64<uint64_t> src(n*N), ref(n*N), work(n*N);
    for( auto& x : src ) x = gen() % Q;
    Poly scaled(n, q);
    for( size_t s=0; s<n; s++ ) scaled[s] = (s%83==2) ? 0 : gen() % (2*N);
    for( const ShapeCase& c : shapes ) {
        const p2::LayerShape& sh = c.sh;
        const AccRing R = scheme.ring_for(c.g);
        const bool der = p2k::derived_for(sh, c.g);
        const AmortizedScheme::P2Layer key = random_p2_layer(sh, c.g.rows(), der, gen, &R);
        const Poly* sc = sh.first ? &scaled : nullptr;
        lm::layer_k(R, src.data(), ref.data(), sh, key, sc);
        const size_t M = n/lm::shape_shift(sh), A = par::layer_align(AmortizedScheme::kBlockS, sh.K, M);
        const std::vector<ThreadCase> cases = thread_cases({ 1, 3, 7, 64, static_cast<int>(n/A) }, 7, static_cast<int>(n/A));
        std::string bad, err;
        bool one = false, ok = true;
        size_t most = 0;
        int largest = 0;
        ok &= p2k::runs([&] {
            BootContext c1;
            std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
            scheme.p2_layer(R, c1, work.data(), sh, key, sc);
            one = std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
        }, err);
        ok &= one;
        for( const auto& tc : cases ) {
            BootContext ctx;
            apply_case(ctx, tc);
            const char* wrong = nullptr;
            const bool ran = p2k::runs([&] {
                wrong = fresh_then_stale(ctx, [&](bool) {
                    std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                    scheme.p2_layer(R, ctx, work.data(), sh, key, sc);
                    return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                });
            }, err);
            if( (!ran || wrong) && bad.empty() ) {
                bad = "; first difference: ";
                bad += case_name(tc);
                bad += ", ";
                bad += ran ? wrong : "threw";
            }
            ok &= ran && !wrong;
            if( !ctx.plans.empty() ) most = std::max(most, ctx.plans.back().seams);
            largest = std::max(largest, ctx.last_team);
        }
        snprintf(msg, sizeof(msg), "%s: %s, %s, K_0 %s: one owner %s lm::layer_k; P = 1, 3, 7, 64, %zu owners (A = %zu), forward and reversed, "
                 "fresh and on stale rows (up to %zu split pieces)%s: memcmp-equal to it%s%s%s", c.label.c_str(), p2k::shape_name(sh).c_str(),
                 helper::gadget_str(c.g).c_str(), der ? "derived" : "stored", one ? "==" : "!=", n/A, A, most, real_teams_note(largest).c_str(),
                 bad.c_str(), err.empty() ? "" : "; threw: ", err.c_str());
        check(ok, msg);
    }

    // an exact K = 4 middle layer at b = 4 (w = 16) on S3b's blocks of every back end against the hexl ring
    {
        const kern::Caps caps = klt::hw_caps();
        auto rings = klt::backend_rings(scheme, caps);
        const AccRing ref_ring = klt::reference_ring(scheme);
        const p2::LayerShape sh = p2k::middle_shape(2, 4);
        const size_t M = n/lm::shape_shift(sh), A = par::layer_align(AmortizedScheme::kBlockS, sh.K, M);
        const std::vector<ThreadCase> cases = thread_cases({ 1, 3, 7, 64, static_cast<int>(n/A) }, 7, static_cast<int>(n/A));
        for( int derived=0; derived<2; derived++ ) {
            const AmortizedScheme::P2Layer key = random_p2_layer(1, scheme.gadget_Q.L, derived==1, gen);   // panels packed
            intel::hexl::AlignedVector64<uint64_t> model(n*N);
            lm::layer_k(ref_ring, src.data(), model.data(), sh, key, nullptr);
            std::string bad, err, notes;
            bool ok = true;
            int largest = 0;
            size_t most = 0;
            ok &= p2k::runs([&] {
                BootContext c1;
                std::memcpy(ref.data(), src.data(), n*N*sizeof(uint64_t));
                scheme.p2_layer(ref_ring, c1, ref.data(), sh, key, nullptr);
            }, err);
            const bool ref_model = std::memcmp(ref.data(), model.data(), n*N*sizeof(uint64_t))==0;
            ok &= ref_model;
            size_t blocked = 0;
            for( const auto& r : rings ) {
                const kern::MacStep* st = r->ring.p2_blocked(sh, *r->ring.g, derived==1);
                blocked += st ? 1 : 0;
                notes += notes.empty() ? "" : ", ";
                notes += kern::name(r->b);
                notes += " ";
                if( st ) { notes += kern::name(st->set->arith); notes += "/"; notes += kern::name(st->fwd); }
                else notes += "reference body";
                for( const auto& tc : cases ) {
                    BootContext ctx;
                    apply_case(ctx, tc);
                    const char* wrong = nullptr;
                    const bool ran = p2k::runs([&] {
                        wrong = fresh_then_stale(ctx, [&](bool) {
                            std::memcpy(work.data(), src.data(), n*N*sizeof(uint64_t));
                            scheme.p2_layer(r->ring, ctx, work.data(), sh, key, nullptr);
                            return std::memcmp(work.data(), ref.data(), n*N*sizeof(uint64_t))==0;
                        });
                    }, err);
                    if( (!ran || wrong) && bad.empty() ) {
                        bad = "; first difference: ";
                        bad += r->label;
                        bad += ", ";
                        bad += case_name(tc);
                        bad += ", ";
                        bad += ran ? wrong : "threw";
                    }
                    ok &= ran && !wrong;
                    if( !ctx.plans.empty() ) most = std::max(most, ctx.plans.back().seams);
                    largest = std::max(largest, ctx.last_team);
                }
            }
            snprintf(msg, sizeof(msg), "exact K = 4 at a new shift, %s, %s, K_0 %s: the hexl ring %s lm::layer_k; under %s: P = 1, 3, 7, 64, %zu "
                     "owners, forward and reversed, fresh and on stale rows (up to %zu split pieces)%s: memcmp-equal to the hexl ring%s%s%s",
                     p2k::shape_name(sh).c_str(), helper::gadget_str(scheme.gadget_Q).c_str(), derived ? "derived" : "stored",
                     ref_model ? "==" : "!=", notes.c_str(), n/A, most, real_teams_note(largest).c_str(), bad.c_str(),
                     err.empty() ? "" : "; threw: ", err.c_str());
            check(ok && blocked>0, msg);
        }
    }
}

//---------------------------
//   R4-4 part two: [lutsched] 3/4-bit lookup tables under the Phase-B P2 schedules
//---------------------------

// R4-4 part two: the Phase-B shapes (design_presets 2.5, plan 7.2-7.3: 3-bit 2^-100 and 4-bit 2^-94) by l_pos + 1;
// tags re-balance at every Q (balanced widths), so every TEST build's Q takes them. Each row also holds the shape's
// EncV and rows per key coefficient, which check S compares with the scheme's (exact, independent of Q: K one-hot keys
// plus K - 2 merged keys in the first layer and K - 1 in a middle layer; A<L> keeps L - 1 rows, E<L> L rows)
struct LutSchedShape { size_t bits; uint64_t p; const char* spec; size_t encv, rows; };

inline const LutSchedShape* lut_sched_shape(size_t lpos, uint64_t p)   // nullptr: no shape for this bit count
{
    static const LutSchedShape shapes[] = {
        {  8,  8, "2/A5,3/A4,3/A4",      36, 114 },   // n = 2048
        {  8, 16, "2/E5,3/A6,3/A6",      36, 180 },
        { 10,  8, "2/A4,3/A4,3/A4,2/A4", 43, 129 },   // n = 4096
        { 10, 16, "2/A6,3/A5,3/A5,2/A6", 43, 185 },
        { 11,  8, "2/A4,3/A4,3/A4,3/A4", 51, 153 },   // n = 8192
        { 11, 16, "2/A6,3/A5,3/A5,3/A5", 51, 210 },
    };
    for( const auto& r : shapes ) if( r.bits==lpos+1 && r.p==p ) return &r;
    return nullptr;
}

// [lutsched] R4-4 part two (design_presets 2.5, 2.7): p = 8 or 16 end to end under the Phase-B shape of this l_pos,
// two keys, the key switch at the 2^28 table prime with its default gadget, sigma_e = 1 ([lut34]'s setting), the
// build's Q and noise (fit_test_noise). Check S: the scheme runs the shape (its schedule, compared with the shape
// string split here, and the shape's EncV / rows per coefficient). Check A: the blind rotation rms / sqrt(blind_p2)
// in p2k::acc_band, the output rms / sqrt(E_p2) in [0.85, 1.15], wrong outputs by lut_wrong_rule; check B: a chained
// second bootstrap, 0 wrong where the model's next-bootstrap n p_fail < 2^-10 (else a skip line). A skip line for
// other bit counts and in P2_DERIVE_K0 builds (set_p2_schedule refuses approximate and 3-bit layers there).
inline void test_lut_sched(uint64_t p)
{
    const int bits = 28;
    const LutSchedShape* sh = lut_sched_shape(l_pos, p);
    printf("  [lutsched] p=%lu end to end under the Phase-B P2 schedule of l_pos + 1 = %zu bits (%s): two keys, key switch at Q'=%lu "
           "(2^%d table prime, gadget (%lu, 2, %lu)), sigma_e=1; S: the scheme's schedule, A: blind rotation and output, B: chained "
           "bootstrap\n", static_cast<unsigned long>(p), l_pos+1, sh ? sh->spec : "none", static_cast<unsigned long>(ks_mod_for_bits(bits)),
           bits, static_cast<unsigned long>(ks_default_base(bits)), static_cast<unsigned long>(ks_default_drop(bits)));
    if( !sh ) {
        printf("    [skip] p=%lu: no Phase-B shape for l_pos + 1 = %zu bits (the shapes cover 8, 10 and 11 bits: n = 2048, 4096 and "
               "8192 at their l_pos)\n", static_cast<unsigned long>(p), l_pos+1);
        return;
    }
    if( p2k::kDeriveBuild ) {
        printf("    [skip] p=%lu, %s: a P2_DERIVE_K0 build takes exact 2-bit schedules only (set_p2_schedule refuses approximate and "
               "3-bit layers)\n", static_cast<unsigned long>(p), sh->spec);
        return;
    }
    const std::string spec = sh->spec;
    AmortizedScheme s;
    keygen_raised_schedule(s, p, ks_mod_for_bits(bits), ks_default_base(bits), ks_default_drop(bits), 1.0, spec);
    char msg[1000];

    // check S: the scheme runs the shape. The expected layers come from splitting the shape string here, not from
    // p2::Schedule::parse (the code under test)
    {
        struct Want { uint32_t k; std::string tag; char kind; size_t L; };
        std::vector<Want> want;
        for( size_t pos=0; pos<=spec.size(); ) {
            const size_t end = std::min(spec.find(',', pos), spec.size());
            const std::string tok = spec.substr(pos, end-pos);   // k/XL
            const size_t slash = tok.find('/');
            Want w;
            w.k = static_cast<uint32_t>(std::stoul(tok.substr(0, slash)));
            w.tag = tok.substr(slash+1);
            w.kind = w.tag[0];
            w.L = static_cast<size_t>(std::stoul(w.tag.substr(1)));
            want.push_back(w);
            pos = end+1;
        }
        const p2::Schedule& S = s.p2_schedule();
        bool ok = !S.is_default && S.text==spec && S.layers.size()==want.size() && S.tags.size()==want.size();
        std::string layers;
        for( size_t m=0; m<S.layers.size(); m++ ) {
            const p2::LayerShape& l = S.layers[m];
            const helper::Gadget& g = S.gadgets.at(l.gadget);
            const std::string tag = m<S.tags.size() ? S.tags[m] : "?";
            layers += (m ? ", " : "") + std::to_string(l.k) + "/" + tag + " " + helper::gadget_str(g);
            if( m<want.size() && m<S.tags.size() ) {
                const bool approx = want[m].kind=='A';
                ok &= l.k==want[m].k && l.K==(uint32_t(1) << want[m].k) && tag==want[m].tag
                      && g.kind==(approx ? helper::Gadget::APPROX_ACC : helper::Gadget::EXACT)
                      && g.rows()==(approx ? want[m].L-1 : want[m].L);
            }
        }
        const size_t encv = S.encv_per_coeff(false), encv_s = s.p2_encv_per_coeff(), rows = S.rows_per_coeff(false);
        ok &= encv==sh->encv && encv_s==sh->encv && rows==sh->rows;
        snprintf(msg, sizeof(msg), "S p=%lu, shape %s: the scheme's schedule '%s'%s, %zu layers: %s; EncV / rows per key coefficient "
                 "%zu / %zu (scheme EncV %zu), the shape's %zu / %zu", static_cast<unsigned long>(p), sh->spec, S.text.c_str(),
                 S.is_default ? " (today's layout)" : "", S.layers.size(), layers.c_str(), encv, rows, encv_s, sh->encv, sh->rows);
        check(ok, msg);
    }

    // the model of the key set with its schedule (the scheme's noise); the two-key switch at sigma_e = 1 for check B
    std::vector<noise::LayerTerm> terms;
    noise::Budget b = p2k::schedule_model(s, terms);
    b.V_2k = noise::two_key_variance(n, 1.0, q);
    const double sb = std::sqrt(b.blind_p2), sigma = std::sqrt(b.E_p2);
    const double t = static_cast<double>(q)/(4.0*static_cast<double>(p));
    const helper::Gadget& gk = s.gadget_q;   // the external key switch's gadget at Q'
    char ks[96];
    snprintf(ks, sizeof(ks), "KS (B, l, drop) = (%lu, %zu, %lu) at Q'=%lu", static_cast<unsigned long>(gk.base), gk.L,
             static_cast<unsigned long>(gk.drop), static_cast<unsigned long>(s.ks_modulus()));

    const auto lut1 = s.make_lut(random_lut_table(p, false));
    const auto lut2 = s.make_lut(random_lut_table(p, false));
    Poly m = generate_random_message(n, q, p);
    auto ct = s.encrypt(m, AmortizedScheme::msg_delta(q, p));
    Poly e1(n, q), e2(n, q);
    std::vector<uint64_t> l1(n);
    for( size_t i=0; i<n; i++ ) { e1[i] = lut1.table[m[i]]; e2[i] = lut2.table[e1[i]]; l1[i] = e1[i]; }

    // check A: the blind rotation alone (T7's measure), then the bootstrap's output
    BootContext ctx;
    ctx.set_threads(s.threads());
    ctx.sched = s.schedule();
    Poly c1 = ct;
    const double r_acc = p2k::acc_rms(s, s.blind_rotate_p2(ctx, c1, lut1), lut1.offset, l1, p)/sb;
    Poly out1 = s.bootstrapping_p2(ct, lut1);
    double mean1 = 0;
    const auto [rms1, wrong1] = lut_output_check(s, out1, e1, p, &mean1);
    {
        std::string w;
        const bool w_ok = lut_wrong_rule(wrong1, rms1, mean1, b.E_p2, t, w);
        const double r_out = rms1/sigma;
        snprintf(msg, sizeof(msg), "A p=%lu, shape %s, Q=%lu, s2=%g, %s: blind rotation rms / sqrt(blind_p2) %.0f: %.3f (band 0.8-1.15); "
                 "output rms / sqrt(E_p2) %.0f: %.3f (band 0.85-1.15; mean %+.3f sigma, half box %.0f); %s", static_cast<unsigned long>(p),
                 sh->spec, static_cast<unsigned long>(Q), s.acc_noise_variance(), ks, sb, r_acc, sigma, r_out, mean1/sigma, t, w.c_str());
        check(p2k::acc_band(r_acc) && r_out>=0.85 && r_out<=1.15 && w_ok, msg);
    }

    // check B: a chained second bootstrap reads the first one's output (strict only, where the next-bootstrap model allows it)
    const double lp_next = std::log2(static_cast<double>(n)) + noise::log2_pfail_lut(b, b.E_p2, q, 1.0);
    if( lp_next < -10.0 && wrong1==0 ) {
        Poly out2 = s.bootstrapping_p2(out1, lut2);
        const auto [rms2, wrong2] = lut_output_check(s, out2, e2, p);
        snprintf(msg, sizeof(msg), "B p=%lu, shape %s: chained second bootstrap of the output: %zu of %lu outputs wrong (rms %.0f; model "
                 "next-bootstrap n p_fail = 2^%.1f < 2^-10: none allowed)", static_cast<unsigned long>(p), sh->spec, wrong2,
                 static_cast<unsigned long>(n), rms2, lp_next);
        check(wrong2==0, msg);
    } else {
        printf("    [skip] check B, p=%lu (chained second bootstrap, 0 wrong): the model's next-bootstrap n p_fail is 2^%.1f%s\n",
               static_cast<unsigned long>(p), lp_next, lp_next < -10.0 ? " but the first bootstrap had wrong outputs" : " >= 2^-10");
    }
}

// Test groups, by the tag each prints. NTRU_TESTS=<tag>[,<tag>...] (case-insensitive) runs only
// those groups; without it every group runs.
inline int run_all()
{
    printf("\nTests: n=%lu, q=%lu, N=%lu, Q=%lu, h=%lu, l_pos=%zu\n", n, q, N, Q, hamming, l_pos);
    AmortizedScheme scheme;   // keys below, once the group filter is known to be valid
    printf("  kernels: %s\n", scheme.kernel_plan().line().c_str());   // R4-2: the back end of the tests' schemes

#ifdef NTRU_FIXED_SEED
    const char* seed_skip = nullptr;
#else
    const char* seed_skip = "needs a FIXED_SEED build";
#endif
    struct Group { const char* tag; std::function<void()> run; const char* skip = nullptr; };
    const std::vector<Group> groups = {
        { "ntt",    [&]{ test_ntt_tables(scheme); } },
        { "decomp", [&]{ test_decomposition(scheme); } },
        { "gadget", [&]{ test_gadget_kinds(scheme); } },
        { "p1",     [&]{ test_p1_noise_and_gadgets(); } },
        { "lazy",   [&]{ test_lazy_reduction(); } },
        { "ep",     [&]{ test_external_product(scheme); } },
        { "extKS",  [&]{ test_key_switch(scheme); } },
        { "boot",   [&]{ test_bootstrap_bit_exact(scheme); } },
        { "p2",     [&]{ test_p2_layers(scheme); test_p2_small_m(scheme); test_p2_last_layer(scheme); test_p2_end_to_end(scheme); } },
        { "lut",    [&]{ test_lut_test_vector(); test_lut_binary(scheme); test_lut_end_to_end(4); } },
        { "twokey", [&]{ test_two_key(); test_two_key_lut(); } },
        { "ksraise", [&]{ test_raised_ks(); } },
        { "threads", [&]{ test_threads_planner(); test_threads_layers(scheme); test_threads_rows(scheme); test_threads_finalize_ks(scheme);
                          test_threads_robustness(scheme); test_threads_exceptions(scheme); test_threads_end_to_end(scheme); } },
        { "kern-ntt", [&]{ test_kern_ntt(scheme); } },
        { "kern-red", [&]{ test_kern_red(); } },
        { "kern-mac", [&]{ test_kern_mac(); } },
        { "kern-layer", [&]{ test_kern_layer(scheme); } },
        { "kern-boot", [&]{ test_kern_boot(); } },
        { "p4b-bounds", [&]{ test_p4b_bounds(scheme); } },
        { "seed",   [&]{ test_seed(); }, seed_skip },
        // R4-4: after every other group (their FIXED_SEED keys stay as they were)
        { "p4b",    [&]{ test_p4b_sampler(); test_p4b_rule(); test_p4b_build(scheme); } },
        { "p4c",    [&]{ test_p4c_delta(); test_p4c_floor(scheme); } },
        { "lut34",  [&]{ test_lut_end_to_end_raised(8); test_lut_end_to_end_raised(16); test_lut_tail_helpers(); } },
        { "approx", [&]{ test_approx_decomposition(scheme); test_approx_ep(scheme); } },   // R4-3, after the existing groups (their key draws stay)
        { "p2k",    [&]{ test_p2k_single_layer(scheme); test_p2k_small_m(scheme); test_p2k_dropped(scheme); test_p2k_default();
                         test_p2k_end_to_end(); test_p2k_model(); test_p2k_rejections(scheme); test_p2k_pieces(scheme); } },   // R4-3: P2 schedules (T3-T9, T11)
        { "lutsched", [&]{ test_lut_sched(8); test_lut_sched(16); } },   // R4-4 part two, after every existing group (their key draws stay)
    };

    auto lower = [](std::string t) {
        for( auto& c : t ) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        return t;
    };
    std::vector<std::string> wanted;
    auto selected = [&](const Group& g) {
        return wanted.empty() || std::find(wanted.begin(), wanted.end(), lower(g.tag))!=wanted.end();
    };
    const char* filter = std::getenv("NTRU_TESTS");
    if( filter && *filter ) {
        std::string list = filter;
        for( size_t pos=0; pos<=list.size(); ) {
            const size_t end = std::min(list.find(',', pos), list.size());
            std::string tag = list.substr(pos, end-pos);
            tag.erase(0, tag.find_first_not_of(' '));
            tag.erase(tag.find_last_not_of(' ')+1);
            if( !tag.empty() ) wanted.push_back(lower(tag));
            pos = end+1;
        }
        for( const auto& w : wanted ) {
            bool known = false;
            for( const auto& g : groups ) known |= (lower(g.tag)==w);
            if( !known ) {
                printf("NTRU_TESTS=%s: unknown group '%s'; the groups are:", filter, w.c_str());
                for( const auto& g : groups ) printf(" %s", g.tag);
                printf("\n");
                return 2;
            }
        }
        // every selected group is skipped in this build (e.g. [seed] without FIXED_SEED): no check
        // would run, so say why instead of reporting "0 checks, 0 failed" as a success
        if( std::none_of(groups.begin(), groups.end(), [&](const Group& g) { return selected(g) && !g.skip; }) ) {
            printf("NTRU_TESTS=%s: every selected group is skipped in this build:", filter);
            for( const auto& g : groups ) if( selected(g) ) printf(" [%s] (%s)", g.tag, g.skip);
            printf("\n");
            return 2;
        }
    }
    keygen_amortized(scheme);

    std::string skipped;
    for( const auto& g : groups ) {
        if( !selected(g) || g.skip ) {
            skipped += std::string(skipped.empty() ? "" : ", ") + "[" + g.tag + "]" + (g.skip ? std::string(" (") + g.skip + ")" : "");
            continue;
        }
        g.run();
    }
    if( !skipped.empty() ) {
        const std::string why = wanted.empty() ? "" : std::string(" (NTRU_TESTS=") + filter + ")";
        printf("\nskipped groups%s: %s\n", why.c_str(), skipped.c_str());
    }

    printf("\n%d checks, %d failed\n", checks, failures);
    if( checks==0 ) {   // the groups that ran made no check: not a success
        printf("no check ran\n");
        return 2;
    }
    return failures ? 1 : 0;
}

}  // namespace tests

#endif

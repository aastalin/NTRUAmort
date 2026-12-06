#ifndef NTRU_H_
#define NTRU_H_

#include <array>
#include <cassert>
#include <functional>
#include "Param.h"
#include "helper.h"
#include "NTTDomain.h"


// P1: noise of the bootstrapping keys (EncV) and of ksk_aut, distribution chosen in Param.h
void generate_acc_noise(Poly& poly, const NoiseDist& dist);

// Non-zero positions of a sparse key, highest first, and the gaps the blind rotation walks:
// d_i = p_i - p_{i+1} for i < h-1, d_{h-1} = p_{h-1}. Key generation and the REJECT_SAMPLING
// Monte Carlo share this rule: a key is accepted iff every d_i < R_pos (last term included).
std::vector<size_t> sparse_key_positions(const Poly& key);
std::vector<size_t> sparse_key_gaps(const std::vector<size_t>& positions);
bool sparse_key_accepted(const std::vector<size_t>& gaps, size_t R_pos);


//---------------------------
//   Basic Scheme (shared)
//---------------------------

class NTRUScheme {

protected:
    Poly f, finv, f_acc, finv_acc;
    Poly evk;
    // P3-B: external key-switching key in the NTT domain as 32-bit words (q < 2^32), laid out
    // [i < N][j < l_q][k < n]: half the size of 64-bit Poly storage, same values
    std::vector<uint32_t> ksk32;

    std::unique_ptr<intel::hexl::NTT> engine_q;
    std::unique_ptr<intel::hexl::NTT> engine_Q;

    Poly T;
    uint64_t Q_div_8;

    helper::LazyReducer red_q, red_Q;   // P0-B

    // R4-1: modulus of the external key switch, q_ks = q (default) or a raised prime Q' (two keys only,
    // AmortizedScheme::set_ks_modulus()). engine_ks / red_ks are engine_q / red_q at q; in raised mode
    // the n-point engine at Q' is owned here, and finv_ks_ntt holds NTT(F^-1 mod Q').
    uint64_t q_ks = 0;
    std::unique_ptr<intel::hexl::NTT> engine_ks_own;
    intel::hexl::NTT* engine_ks = nullptr;
    helper::LazyReducer red_ks;
    std::vector<uint64_t> finv_ks_ntt;

    Poly tmp_q, tmp_Q;
public:
    size_t l_q;
    helper::Gadget gadget_q;

    size_t l_Q;
    helper::Gadget gadget_Q;

    NTRUScheme();

    /* gen keys */
    void gen_gadget_matrix(uint64_t base_q, uint64_t base_Q, uint64_t drop_q, uint64_t drop_Q);
    void gen_evk_key(uint64_t delta);
    void gen_ks_key();

    /* basic */
    Poly encrypt(Poly& data, uint64_t delta);
    Poly decrypt(Poly& ct, uint64_t delta);
    // P3-C: message m in Z_p with a padding bit, phase m q/(2p) + e; returns round(2p phase/q) mod 2p
    // (a value >= p means the padding bit is set, i.e. |e| reached q/(4p) or the message was >= p)
    Poly decrypt_msg(Poly& ct, uint64_t p);
    Poly nand(Poly& a, Poly&b);

    /* accumulator */
    std::vector<Poly> encryptVec(Poly& data, uint64_t delta);
    void external_product_ntt(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec);
    void external_product(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec);

    /* bootstrapping */
    void modulusSwitching(Poly& res, const Poly& ct, uint64_t new_mod);
    // External key switch of the n accumulators (degree N, read through const access only). They must
    // be at the key-switch modulus ks_modulus(): q by default; the raised Q' in raised mode (R4-1),
    // where the n-ring result is then switched Q' -> q. The result is always at q.
    Poly keySwitching(const std::vector<Poly>& ct);

    /* R4-1: modulus of the external key switch (q, or the raised Q' of a two-key scheme) */
    uint64_t ks_modulus() const { return q_ks; }
    bool ks_raised() const { return q_ks!=q; }

    /* NTT engines (tests) */
    intel::hexl::NTT& get_engine_Q() { return *engine_Q; }
    intel::hexl::NTT& get_engine_q() { return *engine_q; }
    intel::hexl::NTT& get_engine_ks() { return *engine_ks; }   // the q engine unless raised
    const Poly& get_test_vector() const { return T; }

    /* get keys */
    const Poly& get_sk() const { return f; }
    const Poly& get_sk_inv() const { return finv; }
    const Poly& get_acc_sk() const { return f_acc; }
    const Poly& get_acc_inv() const { return finv_acc; }
    const uint32_t* ksk_ntt(size_t i, size_t j) const { return ksk32.data() + (i*l_q + j)*n; }   // P3-B
    size_t ksk_bytes() const { return ksk32.size()*sizeof(uint32_t); }

#ifdef ENABLE_PROFILE
    /* External-product counters */
    uint64_t ep_count       = 0;   // total external products (all kinds)
    uint64_t ep_count_sign  = 0;   // (amortized) sign_rotate      (l_Q)
    uint64_t ep_count_mpmul = 0;   // (amortized) mpmul            (l_Q)
    uint64_t ep_count_aut   = 0;   // (amortized) autKeySwitching  (l_Q)
    uint64_t ep_count_ks    = 0;   // keySwitching                 (l_q)
    void reset_ep_count() {
        ep_count = ep_count_sign = ep_count_mpmul = ep_count_aut = ep_count_ks = 0;
    }
    uint64_t get_ep_count()       const { return ep_count; }
    uint64_t get_ep_count_sign()  const { return ep_count_sign; }
    uint64_t get_ep_count_mpmul() const { return ep_count_mpmul; }
    uint64_t get_ep_count_aut()   const { return ep_count_aut; }
    uint64_t get_ep_count_ks()    const { return ep_count_ks; }
#endif

    /* Analysis */
    Poly phase(Poly& c);
};


//---------------------------
//   Native Scheme
//---------------------------

class NativeScheme : public NTRUScheme {

private:
    std::vector<std::vector<Poly>> bsk0;
    std::vector<std::vector<Poly>> bsk1;

public:
    NativeScheme();

    /* gen keys */
    void gen_sk_key();
    void gen_bs_key(uint64_t delta);

    /* accumulator */
    void cmux(std::vector<Poly>& out, Poly& temp, uint64_t ci, const std::vector<Poly>& _bsk0, const std::vector<Poly>& _bsk1);

    /* bootstrapping */
    Poly bootstrapping(const Poly& ct);   // reads ct through const access only
};


//---------------------------
//   Amortized Scheme
//---------------------------

class AmortizedScheme : public NTRUScheme {

public:
    /* P2: keys of one 2-bit layer of one key coefficient (all folded, NTT form) */
    struct P2Layer {
        std::array<std::vector<Poly>, 4> onehot;   // EncV([digit == v])
        std::array<std::vector<Poly>, 4> merged;   // (e + g [digit == v] f_Q(X^-1)) / f_Q; empty where unused
    };

    /* P3-C: test vector of a lookup table L: Z_p -> Z_p (messages with a padding bit) */
    struct Lut {
        uint64_t p = 0;                  // message modulus the table was made for
        std::vector<uint64_t> table;     // L(m), m < p
        Poly tv;                         // test vector (coefficients): odd multiples of Q/(4p)
        std::vector<uint64_t> tv_ntt;    // NTT(tv)
        Poly tv_wrap;                    // tv(X^-1): start of the accumulators that wrap (see make_lut)
        std::vector<uint64_t> tv_wrap_ntt;
        uint64_t offset = 0;             // round(Q/(4p)), added to every coefficient before the modulus switch
    };

private:
    /* P3-C: message modulus p = 2^k; the accumulator key is f_Q = 1 + 2p f' */
    uint64_t msg_p = 2;
    bool acc_key_ready = false;

    /* P3-A: two keys (f holds the dense user key F, f_s the sparse bootstrapping key) */
    bool two_key_on = false;
    Poly f_s, f_s_inv;
    helper::Gadget gadget_2k;
    std::vector<std::vector<uint64_t>> ksk_2k;   // [l] NTT((e_l + B^l F) / f_s)
    double sigma_2k = 0;
    Poly bs_input(Poly& ct) { return two_key_on ? key_switch_to_sparse(ct) : ct; }

    /* R4-1: NTT(F^-1 mod Q') into finv_ks_ntt (raised mode); false if F is not invertible mod Q' */
    bool inverse_mod_ks(const Poly& F, std::vector<uint64_t>& workspace);

    /* P2: 2-bit selection with shared decomposition (src/P2.cpp) */
    std::vector<std::vector<P2Layer>> p2_layers;   // [key coefficient][2-bit layer]
    std::vector<std::vector<Poly>> p2_last;        // [key coefficient] EncV(bit) of an odd last 1-bit layer
    std::vector<uint64_t> p2_ws;

    std::vector<std::vector<std::vector<Poly>>> bsk_pos;
    std::vector<std::vector<Poly>> bsk_sgn;
    std::vector<Poly> ksk_aut;

    /* P0-A: NTT-domain blind rotation */
    NttTables ntt_tab;
    std::vector<uint64_t> T_ntt;    // NTT of the test vector
    bool keys_folded = false;       // keys hold (K_0, K_j - g_j K_0) instead of (K_0, K_j)
    std::vector<uint64_t> ws_coeff, ws_t, ws_dig, ws_D, ws_m, ws_R, ws_KS;

public:
    using LegacyLayerHook = std::function<void(size_t layer, std::vector<Poly>& ACC)>;
    using NttLayerHook    = std::function<void(size_t layer, const uint64_t* acc)>;

    size_t l_aut;
    helper::Gadget gadget_aut;

    AmortizedScheme();

    /* gen keys */
    void gen_sk_key();
    void gen_bs_key(uint64_t delta);
    void gen_automorphism_ks_key();
    // base (B_q, drop_q) for the external key switch; exact gadgets with per-digit widths for
    // the accumulator (gadget_Q) and the automorphism key switch (gadget_aut)
    void gen_gadget_matrix(uint64_t base_q, uint64_t drop_q,
                           const std::vector<uint32_t>& widths_Q, const std::vector<uint32_t>& widths_aut);

    /* accumulator (original implementation, kept as the bit-exact reference) */
    void sign_rotate(std::vector<Poly>& ACC, const Poly& ci, std::vector<Poly>& bsk);
    void mpmul(std::vector<Poly>& ACC, std::vector<std::vector<Poly>>& bsk, std::vector<Poly>& vec, std::vector<Poly>& buf,
               const LegacyLayerHook& layer_hook = {});

    /* accumulator (P0-A: accumulators stay in the NTT domain) */
    static void fold_key(std::vector<Poly>& key, const helper::Gadget& g, uint64_t mod, bool to_folded);
    void prepare_ntt_keys();      // fold bsk_sgn, bsk_pos, ksk_aut in place (idempotent)
    void restore_legacy_keys();   // undo prepare_ntt_keys()
    bool ntt_keys_ready() const { return keys_folded; }
    const NttTables& get_ntt_tables() const { return ntt_tab; }
    const std::vector<uint64_t>& get_test_vector_ntt() const { return T_ntt; }

    // out = <g^{-1}(INTT(d_hat)), key> + add + mul_a*mul_b   (add, mul_a/mul_b optional; reduced once)
    // digits j >= 1 of g^{-1}(INTT(d_hat)), forward-transformed, into the digit workspace (1 INTT + L-1 NTT)
    void decompose_ntt(const uint64_t* d_hat, const helper::Gadget& g);
    const uint64_t* digit_ntt(size_t j) const { return ws_dig.data() + (j-1)*N; }   // j >= 1
    void ep_ntt(uint64_t* out, const uint64_t* d_hat, const std::vector<Poly>& key, const helper::Gadget& g,
                const uint64_t* add=nullptr, const uint64_t* mul_a=nullptr, const uint64_t* mul_b=nullptr);
    void sign_rotate_ntt(uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk);
    void mpmul_ntt(uint64_t*& acc, uint64_t*& buf, const std::vector<std::vector<Poly>>& bsk,
                   const std::vector<Poly>& ksk, const NttLayerHook& layer_hook = {});
    // INTT, + offset (Q/8 for NAND, Q/(4p) for a LUT) to every coefficient, modulus switch, external key switch
    Poly finalize_ntt(const uint64_t* acc) { return finalize_ntt(acc, Q_div_8); }
    Poly finalize_ntt(const uint64_t* acc, uint64_t offset);
    void cmux_layer_ntt(const uint64_t* acc, uint64_t* buf, size_t rot,
                        const std::vector<Poly>& bsk, const std::vector<Poly>& ksk);

    /* P2: 2-bit selection, shared decomposition, automorphism merged into the keys */
    size_t p2_layers2() const { return (l_pos+1)/2; }    // number of 2-bit layers (first one carries the sign)
    bool   p2_has_last() const { return (l_pos+1)%2; }   // odd number of bits: last layer is a 1-bit CMux
    size_t p2_encv_per_coeff() const {   // stored EncV per key coefficient
#ifdef P2_DERIVE_K0
        return 5 + 6*(p2_layers2()-1) + (p2_has_last() ? 1 : 0);   // K_0 of every 2-bit layer derived
#else
        return 6 + 7*(p2_layers2()-1) + (p2_has_last() ? 1 : 0);
#endif
    }
    std::vector<Poly> encrypt_onehot(bool bit, uint64_t delta);
    std::vector<Poly> encrypt_merged(bool bit);
    P2Layer make_p2_layer(size_t layer, size_t digit, uint64_t delta);   // keys of one 2-bit layer, folded
    static double p2_layer_noise_units();                                // 4, or 6 with K_0 derived
    void gen_bs_key_p2(uint64_t delta);
    bool has_p2_keys() const { return !p2_layers.empty(); }
    const std::vector<std::vector<P2Layer>>& get_p2_layers() const { return p2_layers; }
    const std::vector<std::vector<Poly>>& get_p2_last() const { return p2_last; }
    static size_t p2_digit(size_t layer, size_t gap, size_t sign_bit);   // digit of a key coefficient in a 2-bit layer
    void p2_layer0(uint64_t* acc, const Poly& scaled, const P2Layer& key);
    void p2_layer2(uint64_t* acc, size_t layer, const P2Layer& key);
    // accumulators j < first_wrapping_acc() start from tv, the others (they wrap) from tv_wrap;
    // the NAND test vector is even, so the binary scheme uses T for both
    Poly bootstrapping_p2(Poly& ct) { return bootstrapping_p2(ct, T_ntt.data(), T_ntt.data(), Q_div_8); }
    Poly bootstrapping_p2(Poly& ct, const Lut& lut) { return bootstrapping_p2(ct, lut.tv_ntt.data(), lut.tv_wrap_ntt.data(), lut.offset); }
    Poly bootstrapping_p2(Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset);

    /* P3-C: multi-bit LUT. Messages m in Z_p, p = 2^k, with a padding bit: phase m q/(2p) (+ noise
       below q/(4p)). The bootstrap returns an encryption of L(m) with the same encoding. Only the
       accumulator key (f_Q = 1 + 2p f'), the test vector and the final offset depend on p. */
    void set_message_modulus(uint64_t p);   // before gen_sk_key(); p = 2 (default) is the binary scheme
    uint64_t message_modulus() const { return msg_p; }
    static uint64_t msg_delta(uint64_t mod, uint64_t p) { return (mod + p) / (2*p); }   // round(mod/(2p))
    Lut make_lut(const std::vector<uint64_t>& table) const;
    Poly bootstrapping_lut(Poly& ct, const Lut& lut);   // P0, P2 or LEGACY path, like bootstrapping()
    // the accumulator that starts at index j is shifted by s_max (highest position of f) in total,
    // so it wraps (exactly once) iff j >= n - s_max
    size_t first_wrapping_acc() const;

    /* P3-A: two keys. Users' ciphertexts, the NAND key and the external KSK (the target of the
       bootstrap) are under a dense ternary base key F, kept in f; the blind rotation uses a sparse
       key f_s. Before the blind rotation one base-2 gadget key switch moves the input from F to f_s:
         K_l = (e_l + 2^l F) / f_s,   e_l of standard deviation sigma_e >= 1,
       so f_s is only seen through noise sigma_e. With NAF digits it adds n W sigma_e^2 to the input
       noise, W the mean NAF weight mod q (about l/3). Never switch with the noiseless ratio F / f_s:
       it would move every low-noise ciphertext under F, and the KSK, to f_s. */
    void set_two_key(bool on);                         // before gen_sk_key(); not false while the key switch is raised (R4-1)
    bool two_key() const { return two_key_on; }
    void gen_two_key_ksk(double sigma_e);
    Poly key_switch_to_sparse(Poly& ct);               // c' with c' f_s = c F + sum_l d_l e_l
    const Poly& bs_key() const { return two_key_on ? f_s : f; }   // sparse key of the blind rotation
    Poly phase_bs(Poly& c) { return poly_mul(c, two_key_on ? f_s : f, *engine_q, n, q); }
    double two_key_sigma() const { return sigma_2k; }
    const helper::Gadget& two_key_gadget() const { return gadget_2k; }
    size_t two_key_ksk_bytes() const { return ksk_2k.size()*n*sizeof(uint64_t); }

    /* R4-1: external key switch at a raised modulus Q' under the dense user key F (two keys only).
       finalize_ntt() / bootstrapping_legacy() then switch the accumulators Q -> Q' (instead of
       Q -> q), the KSK is (e_ij + g'_j f_Q[i]) F^-1 mod Q' with a gadget at Q', and keySwitching()
       switches the n-ring ciphertext Q' -> q. Users' encryption, NAND/evk and the F -> f_s switch stay
       at q. Call after set_two_key(true), before gen_gadget_matrix() and gen_sk_key(); Q' must be a
       prime = 1 mod 2n with q < Q' <= 2^30 (Q' != Q); set_ks_modulus(q) restores the default (until
       then set_two_key(false) is refused). */
    void set_ks_modulus(uint64_t mod);

    /* bootstrapping */
    Poly scale_to_exponent(const Poly& ct) const;
    Poly bootstrapping(Poly& ct);          // P0-A path; the original one with -DLEGACY_BOOTSTRAP
    Poly bootstrapping_ntt(Poly& ct) { return bootstrapping_ntt(ct, T_ntt.data(), T_ntt.data(), Q_div_8); }
    Poly bootstrapping_ntt(Poly& ct, const Lut& lut) { return bootstrapping_ntt(ct, lut.tv_ntt.data(), lut.tv_wrap_ntt.data(), lut.offset); }
    Poly bootstrapping_ntt(Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset);
    Poly bootstrapping_legacy(Poly& ct) { return bootstrapping_legacy(ct, T, T, Q_div_8); }
    Poly bootstrapping_legacy(Poly& ct, const Lut& lut) { return bootstrapping_legacy(ct, lut.tv, lut.tv_wrap, lut.offset); }
    Poly bootstrapping_legacy(Poly& ct, const Poly& tv, const Poly& tv_wrap, uint64_t offset);
    void autKeySwitching(Poly& res, Poly& ct);

    /* Analysis */
    void degree_upper_bound_test(size_t count);
    // R4-1: the error finalize_ntt() adds to the phase, on n random accumulators c_k (uniform mod Q,
    // drawn from gen): slot k of finalize_ntt(NTT(c), offset) minus (q/Q) ((c_k + offset) f_Q)_0,
    // the latter exact; centred mod q and rounded to an integer. Changes no key.
    std::vector<int64_t> ks_pipeline_errors(std::mt19937_64& gen, uint64_t offset);

    const std::vector<std::vector<std::vector<Poly>>>& get_bsk_pos() const { return bsk_pos; }
    const std::vector<std::vector<Poly>>& get_bsk_sgn() const { return bsk_sgn; }
    const std::vector<Poly>& get_ksk_aut() const { return ksk_aut; }
};


//---------------------------
//   R4-0: canonical key-generation sequence (amortized scheme)
//---------------------------
//
// One sequence for BOOTSTRAP, FAILURE_PROBABILITY, MEMORY_CHECK (main.cpp keygen_amortized()) and
// the tests. The steps that draw random numbers keep the order they have always had, so a
// FIXED_SEED build draws the same keys; later additions must only insert steps that draw none.
// set_message_modulus() and set_two_key() come first (they shape gen_sk_key()).
struct KeygenSteps {
    std::function<void(AmortizedScheme&)> two_key;   // after gen_gadget_matrix(): the F -> f_s switching key
    bool p2_keys = false;                            // gen_bs_key_p2() instead of gen_bs_key()
    bool ksk_aut = true;                             // gen_automorphism_ks_key()
};

inline void gen_amortized_keys(AmortizedScheme& scheme, const KeygenSteps& steps)
{
    scheme.gen_sk_key();
    scheme.gen_evk_key((5*q+4) / 8);
    // R4-1: in a KS_QBITS build amortized_bq/amortized_dropq are the gadget at Q'; a scheme whose key
    // switch stays at q there (the tests' one-key schemes) uses the set's own gadget at q
    const bool at_q = ks_qbits!=0 && !scheme.ks_raised();
    scheme.gen_gadget_matrix(at_q ? paper_ks_bq : amortized_bq, at_q ? paper_ks_dropq : amortized_dropq,
                             acc_gadget_widths, aut_gadget_widths);
    if( steps.two_key ) steps.two_key(scheme);
    if( steps.p2_keys ) scheme.gen_bs_key_p2((Q+2) / 4);
    else                scheme.gen_bs_key((Q+2) / 4);
    scheme.gen_ks_key();
    if( steps.ksk_aut ) scheme.gen_automorphism_ks_key();
}


#endif

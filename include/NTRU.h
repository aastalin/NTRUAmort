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
    Poly nand(Poly& a, Poly&b);

    /* accumulator */
    std::vector<Poly> encryptVec(Poly& data, uint64_t delta);
    void external_product_ntt(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec);
    void external_product(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec);

    /* bootstrapping */
    void modulusSwitching(Poly& res, const Poly& ct, uint64_t new_mod);
    Poly keySwitching(std::vector<Poly>& ct);

    /* NTT engines (tests) */
    intel::hexl::NTT& get_engine_Q() { return *engine_Q; }
    intel::hexl::NTT& get_engine_q() { return *engine_q; }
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
    Poly bootstrapping(Poly& ct);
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

private:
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
    void sign_rotate(std::vector<Poly>& ACC, Poly& ci, std::vector<Poly>& bsk);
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
    Poly finalize_ntt(const uint64_t* acc);   // INTT, + Q/8, modulus switch, external key switch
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
    Poly bootstrapping_p2(Poly& ct);

    /* bootstrapping */
    Poly scale_to_exponent(const Poly& ct) const;
    Poly bootstrapping(Poly& ct);          // P0-A path; the original one with -DLEGACY_BOOTSTRAP
    Poly bootstrapping_ntt(Poly& ct);
    Poly bootstrapping_legacy(Poly& ct);
    void autKeySwitching(Poly& res, Poly& ct);

    /* Analysis */
    void degree_upper_bound_test(size_t count);

    const std::vector<std::vector<std::vector<Poly>>>& get_bsk_pos() const { return bsk_pos; }
    const std::vector<std::vector<Poly>>& get_bsk_sgn() const { return bsk_sgn; }
    const std::vector<Poly>& get_ksk_aut() const { return ksk_aut; }
};


#endif

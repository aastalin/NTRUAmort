#ifndef NTRU_H_
#define NTRU_H_

#include <cassert>
#include "Param.h"
#include "helper.h"


//---------------------------
//   Basic Scheme (shared)
//---------------------------

class NTRUScheme {

protected:
    Poly f, finv, f_acc, finv_acc;
    Poly evk;
    std::vector<std::vector<Poly>> ksk;

    std::unique_ptr<intel::hexl::NTT> engine_q;
    std::unique_ptr<intel::hexl::NTT> engine_Q;

    Poly T;
    uint64_t Q_div_8;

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

    /* get keys */
    const Poly& get_sk() const { return f; }
    const Poly& get_sk_inv() const { return finv; }
    const Poly& get_acc_sk() const { return f_acc; }
    const Poly& get_acc_inv() const { return finv_acc; }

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

private:
    std::vector<std::vector<std::vector<Poly>>> bsk_pos;
    std::vector<std::vector<Poly>> bsk_sgn;
    std::vector<Poly> ksk_aut;

public:

    size_t l_aut;
    helper::Gadget gadget_aut;

    AmortizedScheme();

    /* gen keys */
    void gen_sk_key();
    void gen_bs_key(uint64_t delta);
    void gen_automorphism_ks_key();
    void gen_gadget_matrix(uint64_t base_q, uint64_t base_Q, uint64_t base_aut,
                           uint64_t drop_q, uint64_t drop_Q, uint64_t drop_aut);

    /* accumulator */
    void sign_rotate(std::vector<Poly>& ACC, Poly& ci, std::vector<Poly>& bsk);
    void mpmul(std::vector<Poly>& ACC, std::vector<std::vector<Poly>>& bsk, std::vector<Poly>& vec, std::vector<Poly>& buf);

    /* bootstrapping */
    Poly bootstrapping(Poly& ct);
    void autKeySwitching(Poly& res, Poly& ct);

    /* Analysis */
    void degree_upper_bound_test(size_t count);

#ifdef ENABLE_MEMORY_CHECK
    const std::vector<std::vector<std::vector<Poly>>>& get_bsk_pos() const { return bsk_pos; }
    const std::vector<std::vector<Poly>>& get_bsk_sgn() const { return bsk_sgn; }
    const std::vector<Poly>& get_ksk_aut() const { return ksk_aut; }
    const std::vector<std::vector<Poly>>& get_ksk()  const { return ksk; }
#endif
};


#endif

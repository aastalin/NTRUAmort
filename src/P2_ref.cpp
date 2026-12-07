#include <cstring>
#include "NTRU.h"

//---------------------------------------------------------------------------
//   R4-5: reference oracles (plan 3.11), called only by the tests
//
//   The bodies of the functions the threads refactor replaced, as they were
//   at 7010691 (the R4-1 end), copied with mechanical renames only: the
//   function names get "_ref", and the object members ws_coeff, ws_t,
//   ws_dig, ws_D, ws_m, ws_R, ws_KS and p2_ws (which the refactor removed)
//   become the members of a workspace of their own (RefWs), sized as the
//   7010691 constructor and functions sized them. decompose_ntt and ep_ntt
//   come along, so the oracles call none of the refactored member functions
//   (only the helper.h kernels, HEXL and the NTT tables); finalize_ntt_ref()
//   ends in keySwitching_ref(). They are the bit-exact oracles of the
//   [threads] tests (pieces, seams, row splits, owner partial sums) and of
//   the later kernel and Stack A steps. Keep the bodies as they are: a
//   change belongs in the new code, which the tests compare with these.
//
//   R4-2: a helper.h function the oracles share with the new code and a
//   later step changes stays as it was for them (the R4-5 rule):
//   inner_product_lazy_r45 below is helper::inner_product_lazy of 40678cc,
//   whose calls here are renamed to it. The 40678cc version refused moduli
//   from 2^26 on; there the copy computes the same residues with 128-bit
//   sums and %, independently of helper.h's new chunked loop. The other
//   bodies keep their 7010691 conditions, e.g. p2_layer2_ref still refuses
//   the derived K_0 from Q = 2^26 on (the tests then use their term-by-term
//   model of the layer instead).
//---------------------------------------------------------------------------

struct AmortizedScheme::RefWs {
    std::vector<uint64_t> coeff, t, dig, D, m, R, KS, p2;
    RefWs() { for( auto* w : { &coeff, &t, &D, &m, &R, &KS } ) w->assign(N, 0); }   // dig, p2: on first use
};

// helper::inner_product_lazy as of 40678cc (out may alias a[0] or add), for the oracles of this file
static void inner_product_lazy_r45(uint64_t* out, const uint64_t* const* a, const uint64_t* const* b,
                                   size_t L, const uint64_t* add, size_t len, const helper::LazyReducer& red)
{
    if( red.mod >= (1ULL<<26) ) {
        // R4-2: 40678cc threw here ("modulus must be below 2^26"); exact 128-bit sums instead
        for( size_t k=0; k<len; k++ ) {
            unsigned __int128 s = add ? add[k] : 0;
            for( size_t j=0; j<L; j++ ) s += static_cast<unsigned __int128>(a[j][k])*b[j][k];
            out[k] = static_cast<uint64_t>(s % red.mod);
        }
        return;
    }
#define IP_CASE(l) case l: \
        if( add ) helper::inner_product_kernel<l, true >(out, a, b, add, len, red); \
        else      helper::inner_product_kernel<l, false>(out, a, b, add, len, red); \
        return;
    switch( L ) {
        IP_CASE(1) IP_CASE(2) IP_CASE(3) IP_CASE(4) IP_CASE(5)
        IP_CASE(6) IP_CASE(7) IP_CASE(8) IP_CASE(9) IP_CASE(10)
        default: break;
    }
#undef IP_CASE
    if( L+1 > red.max_terms() ) throw std::runtime_error("inner_product_lazy: too many terms");
    for( size_t k=0; k<len; k++ ) {
        uint64_t s = add ? add[k] : 0;
        for( size_t j=0; j<L; j++ ) s += helper::mul_u32(a[j][k], b[j][k]);
        out[k] = red.reduce(s);
    }
}

// ct is read through the const overloads only: the non-const Poly::data() would clear the NTT
// flags of every input row (a write, and a data race once several threads gather from the rows)
// R4-1: everything runs at the key-switch modulus m = q_ks (q, or Q' in raised mode, where the n-ring
// result is switched Q' -> q at the end: ct F = (q/Q') (ct' F) + r F, |r_i| <= 1/2).
Poly NTRUScheme::keySwitching_ref(const std::vector<Poly>& ct)
{
    PROF_CAT(prof::CAT_EXTKS);
    const uint64_t m = q_ks;
    if( ct.size()!=n ) throw std::runtime_error("keySwitching: expects n accumulators");
    for( const auto& c : ct ) {
        if( c.mod()!=m || c.size()!=N ) {
            throw std::runtime_error("keySwitching: the accumulators must have degree N and be at the key-switch modulus "
                                     + std::to_string(m) + " (got degree " + std::to_string(c.size()) + " mod "
                                     + std::to_string(c.mod()) + ")");
        }
    }
    std::vector<Poly> decomp = create_poly_vector(l_q, n, m);
    Poly pi(n, m), res(n, m);

    auto engine = engine_ks;
    uint64_t* res_ptr = res.get_ntt_data();

    // P0-B: N*l_q products accumulate unreduced; reduce only if the 64-bit bound is reached
    std::vector<uint64_t> acc(n, 0);
    const uint64_t max_terms = red_ks.max_terms();
    uint64_t terms = 0;

    for( size_t i=0; i<N; i++ ) {

        uint64_t* ptr = pi.data();
        {
            PROF_SEG(prof::SEG_MOVE);
            if( i==0 ) {
                for( size_t k=0; k<n; k++ ) ptr[k] = ct[k].data()[0];
            } else {
                for( size_t k=0; k<n; k++ ) {
                    const uint64_t* row = ct[k].data();
                    uint64_t v = row[N-i];
                    ptr[k] = (v==0) ? 0 : (m-v);
                }
            }
        }

#ifdef ENABLE_PROFILE
        ++ep_count; ++ep_count_ks;
#endif

        {
            PROF_SEG(prof::SEG_DECOMP);
            PROF_COUNT_DECOMP(m, 1);
            helper::gadget_decomposition(decomp, pi, gadget_q);
        }
        for( size_t j=0; j<l_q; j++ ) {
            const uint64_t* a_ptr = decomp[j].get_ntt_data(engine);
            const uint32_t* b_ptr = ksk_ntt(i, j);
            PROF_SEG(prof::SEG_MAC);
            if( terms+1>max_terms ) {
                for( size_t k=0; k<n; k++ ) acc[k] = red_ks.reduce(acc[k]);
                terms = 1;
            }
            uint64_t* acc_ptr = acc.data();
            for( size_t k=0; k<n; k++ ) acc_ptr[k] += helper::mul_u32(a_ptr[k], b_ptr[k]);
            terms++;
        }
        PROF_COUNT_MAC(m, l_q);
    }
    for( size_t k=0; k<n; k++ ) res_ptr[k] = red_ks.reduce(acc[k]);
    res.inverse_ntt_to_coeff(engine);
    if( ks_raised() ) {
        PROF_SEG(prof::SEG_MOVE);
        Poly out(n, q);
        modulusSwitching(out, res, q);
        return out;
    }
    return res;
}

// out = <g^{-1}(INTT(d_hat)), key> in the NTT domain, key folded by fold_key().
// One inverse NTT and L-1 forward NTTs.
void AmortizedScheme::decompose_ntt_ref(RefWs& rw, const uint64_t* d_hat, const helper::Gadget& g)
{
    const size_t L = g.L;
    if( rw.dig.size()<(L-1)*N ) rw.dig.assign((L-1)*N, 0);
    auto engine = engine_Q.get();

    {
        PROF_COUNT_INV(Q, 1);
        PROF_SEG(prof::SEG_NTT);
        engine->ComputeInverse(rw.coeff.data(), d_hat, 1, 1);
    }
    {
        PROF_COUNT_DECOMP(Q, 1);
        PROF_SEG(prof::SEG_DECOMP);
        helper::gadget_decompose_raw(rw.dig.data(), rw.coeff.data(), N, Q, g, 1, rw.t.data());
    }
    for( size_t j=1; j<L; j++ ) {
        uint64_t* dj = rw.dig.data() + (j-1)*N;
        PROF_COUNT_FWD(Q, 1);
        PROF_SEG(prof::SEG_NTT);
        engine->ComputeForward(dj, dj, 1, 1);
    }
}

void AmortizedScheme::ep_ntt_ref(RefWs& rw, uint64_t* out, const uint64_t* d_hat, const std::vector<Poly>& key, const helper::Gadget& g,
                             const uint64_t* add, const uint64_t* mul_a, const uint64_t* mul_b)
{
#ifdef ENABLE_PROFILE
    ++ep_count;
#endif
    const size_t L = g.L;
    decompose_ntt_ref(rw, d_hat, g);
    {
        PROF_SEG(prof::SEG_MAC);
        if( L+1>helper::kMaxTerms ) throw std::runtime_error("ep_ntt: too many gadget digits");
        const uint64_t* a[helper::kMaxTerms];
        const uint64_t* b[helper::kMaxTerms];
        size_t t = 0;
        a[t] = d_hat; b[t] = key[0].get_ntt_data(); t++;
        for( size_t j=1; j<L; j++ ) { a[t] = rw.dig.data()+(j-1)*N; b[t] = key[j].get_ntt_data(); t++; }
        if( mul_a ) { a[t] = mul_a; b[t] = mul_b; t++; }
        PROF_COUNT_MAC(Q, t);   // the extra X^a * ACC term of the sign step included
        inner_product_lazy_r45(out, a, b, t, add, N, red_Q);
    }
}

// ACC_k <- X^{a_k} ACC_k + ep(ACC_k (X^{-a_k} - X^{a_k}), bsk): same CMux as sign_rotate(),
// with the rotations done as products by NTT(X^{+-a}) taken from a table.
void AmortizedScheme::sign_rotate_ntt_ref(uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk)
{
    RefWs rw;   // R4-5: the 7010691 members ws_* / p2_ws
    PROF_CAT(prof::CAT_SIGN);
    for( size_t k=0; k<n; k++ ) {
        const uint64_t a = scaled[k];
        if( a==0 ) continue;   // same skip rule as sign_rotate() (val==0)

        uint64_t* acc_k = acc + k*N;
        {
            PROF_SEG(prof::SEG_MOVE);
            // m = NTT(X^a), D^ = ACC^ * (NTT(X^-a) - m)
            const uint64_t mask = 2*N-1;
            const uint64_t* pw = ntt_tab.psi_pow.data();
            const uint64_t* ex = ntt_tab.slot_exp.data();
            uint64_t* m = rw.m.data();
            uint64_t* D = rw.D.data();
            for( size_t i=0; i<N; i++ ) {
                const uint64_t e  = ex[i]*a;
                const uint64_t mp = pw[e & mask];
                const uint64_t mn = pw[(0-e) & mask];
                m[i] = mp;
                D[i] = red_Q.reduce(helper::mul_u32(acc_k[i], mn + Q - mp));
            }
            PROF_COUNT_MAC(Q, 1);   // D^ = ACC^ (NTT(X^-a) - NTT(X^a))
        }

#ifdef ENABLE_PROFILE
        ++ep_count_sign;
#endif

        // ACC^ <- ep(D^) + ACC^ * m, one reduction
        ep_ntt_ref(rw, acc_k, rw.D.data(), bsk, gadget_Q, nullptr, acc_k, rw.m.data());
    }
}

// buf_j = CMux(bit; ACC_j, ACC_{j-rot}); entries j < rot take KS(aut(ACC_{n-rot+j})) instead
void AmortizedScheme::cmux_layer_ntt_ref(const uint64_t* acc, uint64_t* buf, size_t rot,
                                     const std::vector<Poly>& bsk, const std::vector<Poly>& ksk)
{
    RefWs rw;   // R4-5: the 7010691 members ws_* / p2_ws
    const size_t len = n;
    for( size_t j=0; j<rot; j++ ) {
        const uint64_t* acc_j = acc + j*N;
        uint64_t* out = buf + j*N;
        {
            PROF_CAT(prof::CAT_AUTKS);
            {
                PROF_SEG(prof::SEG_MOVE);
                ntt_tab.automorphism(rw.R.data(), acc + (len-rot+j)*N);
            }
#ifdef ENABLE_PROFILE
            ++ep_count_aut;
#endif
            ep_ntt_ref(rw, rw.KS.data(), rw.R.data(), ksk, gadget_aut);
        }

        PROF_CAT(prof::CAT_CMUX);
        {
            PROF_SEG(prof::SEG_MOVE);
            intel::hexl::EltwiseSubMod(rw.D.data(), rw.KS.data(), acc_j, N, Q);
        }
#ifdef ENABLE_PROFILE
        ++ep_count_mpmul;
#endif
        ep_ntt_ref(rw, out, rw.D.data(), bsk, gadget_Q, acc_j);
    }
    for( size_t j=rot; j<len; j++ ) {
        PROF_CAT(prof::CAT_CMUX);
        const uint64_t* acc_j = acc + j*N;
        uint64_t* out = buf + j*N;
        {
            PROF_SEG(prof::SEG_MOVE);
            intel::hexl::EltwiseSubMod(rw.D.data(), acc + (j-rot)*N, acc_j, N, Q);
        }
#ifdef ENABLE_PROFILE
        ++ep_count_mpmul;
#endif
        ep_ntt_ref(rw, out, rw.D.data(), bsk, gadget_Q, acc_j);
    }
}

Poly AmortizedScheme::finalize_ntt_ref(const uint64_t* acc, uint64_t offset)
{
    // R4-1: the accumulators are switched Q -> q_ks (q, or Q' in raised mode); keySwitching() ends at q
    std::vector<Poly> res = create_poly_vector(n, N, q_ks);
    Poly coeff(N, Q);
    for( size_t k=0; k<n; k++ ) {
        {
            PROF_CAT(prof::CAT_CONV);
            PROF_COUNT_INV(Q, 1);
            PROF_SEG(prof::SEG_NTT);
            engine_Q->ComputeInverse(coeff.data(), acc + k*N, 1, 1);
        }
        PROF_CAT(prof::CAT_EXTKS);
        PROF_SEG(prof::SEG_MOVE);
        coeff += offset;
        modulusSwitching(res[k], coeff, q_ks);
    }
    return keySwitching_ref(res);
}

// P_0 = <g^-1(c), K_0> for a layer whose K_0 is not stored: since K_0 = g - K_1 - K_2 - K_3 and
// <g^-1(c), g> = c exactly (exact gadget), P_0 = c - P_1 - P_2 - P_3 (mod Q); noise -(e_1+e_2+e_3)
static inline void derive_p0(uint64_t* p0, const uint64_t* c, const uint64_t* p1, const uint64_t* p2,
                             const uint64_t* p3, size_t len, const helper::LazyReducer& red)
{
    const uint64_t q3 = 3*red.mod;
    for( size_t k=0; k<len; k++ ) p0[k] = red.reduce(c[k] + q3 - p1[k] - p2[k] - p3[k]);
}

// The same without any reduction, for the 2-bit layers m >= 1, whose P_v are only accumulated:
// with P_1..P_3 unreduced (each below L Q^2), c + K - P_1 - P_2 - P_3 with K = 3 L Q^2 (a
// multiple of Q) is positive, below 3 L Q^2 + Q, and = P_0 mod Q. An output then sums at most
// 6 L Q^2 + Q < 2^59 (Q < 2^26, L <= 15) before its single reduction.
static inline void derive_p0_unreduced(uint64_t* p0, const uint64_t* c, const uint64_t* p1, const uint64_t* p2,
                                       const uint64_t* p3, size_t len, uint64_t K)
{
    for( size_t k=0; k<len; k++ ) p0[k] = c[k] + K - p1[k] - p2[k] - p3[k];
}

// First layer: sign and the lowest gap bit, outputs t <- sources t (v0=0) and t-1 (v0=1).
void AmortizedScheme::p2_layer0_ref(uint64_t* acc, const Poly& scaled, const P2Layer& key)
{
    // R4-2b: the oracle reads the Poly keys (a layer packed and released at key generation has none left)
    if( key.poly_released ) throw std::runtime_error("p2_layer0_ref: the layer's Poly keys were released (set_keep_poly_keys(true) before key generation)");
    RefWs rw;   // R4-5: the 7010691 members ws_* / p2_ws
    PROF_CAT(prof::CAT_SIGN);
    const size_t L = gadget_Q.L;
    if( rw.p2.size()<(12+L)*N ) rw.p2.assign((12+L)*N, 0);
    uint64_t* ws = rw.p2.data();
    uint64_t* P[4]  = { ws, ws+N, ws+2*N, ws+3*N };   // <c_s, K_u>, reduced
    uint64_t* R[2]  = { ws+4*N, ws+5*N };             // <aut(c_{n-1}), K'_2>, <.., K'_3>
    uint64_t* mp    = ws+6*N;                         // NTT(X^{a_s})
    uint64_t* mn    = ws+7*N;                         // NTT(X^{-a_s})
    uint64_t* carry = ws+8*N;                         // partial sum of output s+1 (unreduced)
    uint64_t* first = ws+9*N;                         // partial sum of output 0 (unreduced)
    uint64_t* rev   = ws+10*N;                        // L rows: automorphism of the decomposition

    const uint64_t* a[helper::kMaxTerms];
    const uint64_t* b[helper::kMaxTerms];

    for( size_t s=0; s<n; s++ ) {
        uint64_t* src = acc + s*N;
        const bool wrap = (s+1==n);

#ifdef ENABLE_PROFILE
        ++ep_count; ++ep_count_sign;   // P2: one shared decomposition = one "external product"
#endif
        decompose_ntt_ref(rw, src, gadget_Q);
        a[0] = src;
        for( size_t j=1; j<L; j++ ) a[j] = (rw.dig.data() + (j-1)*N);

        {
            PROF_SEG(prof::SEG_MAC);
            const bool k0_derived = key.k0_derived;   // R4-2b: explicit (was: onehot[0] empty)
            PROF_COUNT_MAC(Q, (k0_derived ? 3 : 4)*L);
            for( size_t u=(k0_derived ? 1 : 0); u<4; u++ ) {
                for( size_t j=0; j<L; j++ ) b[j] = key.onehot[u][j].get_ntt_data();
                inner_product_lazy_r45(P[u], a, b, L, nullptr, N, red_Q);
            }
            if( k0_derived ) derive_p0(P[0], src, P[1], P[2], P[3], N, red_Q);
        }
        if( wrap ) {
            {
                PROF_SEG(prof::SEG_MOVE);
                for( size_t j=0; j<L; j++ ) ntt_tab.automorphism(rev + j*N, a[j]);
            }
            PROF_COUNT_MAC(Q, 2*L);
            PROF_SEG(prof::SEG_MAC);
            const uint64_t* ar[helper::kMaxTerms];
            for( size_t j=0; j<L; j++ ) ar[j] = rev + j*N;
            for( size_t u=0; u<2; u++ ) {
                for( size_t j=0; j<L; j++ ) b[j] = key.merged[2+u][j].get_ntt_data();
                inner_product_lazy_r45(R[u], ar, b, L, nullptr, N, red_Q);
            }
        }
        {
            PROF_SEG(prof::SEG_MOVE);
            ntt_tab.monomial_pair(mp, mn, scaled[s]);
        }

        PROF_COUNT_MAC(Q, 4);   // monomial products
        PROF_SEG(prof::SEG_MAC);
        const uint64_t* m2[2]  = { mp, mn };
        const uint64_t* p01[2] = { P[0], P[1] };
        const uint64_t* p23[2] = { P[2], P[3] };
        // output s: X^{a_s} <c_s,K_0> + X^{-a_s} <c_s,K_1>, plus what source s-1 left in carry
        if( s==0 ) {
            helper::inner_product_accum(first, m2, p01, 2, N, true);
        } else {
            helper::inner_product_accum(carry, m2, p01, 2, N, false);
            helper::reduce_row(src, carry, N, red_Q);                  // output s is complete
        }
        if( !wrap ) {
            // output s+1: X^{a_s} <c_s,K_2> + X^{-a_s} <c_s,K_3>
            helper::inner_product_accum(carry, m2, p23, 2, N, true);
        } else {
            // output 0 takes aut(c_{n-1}): aut(X^a c) = X^-a aut(c), so the monomials swap
            const uint64_t* m2sw[2] = { mn, mp };
            const uint64_t* r23[2]  = { R[0], R[1] };
            helper::inner_product_accum(first, m2sw, r23, 2, N, false);
            helper::reduce_row(acc, first, N, red_Q);                  // output 0 is complete
        }
    }
}

// 2-bit layer m >= 1: output t selects c_{t - v w}, w = 2^(2m-1), v = 2 gap bits.
void AmortizedScheme::p2_layer2_ref(uint64_t* acc, size_t layer, const P2Layer& key)
{
    // R4-2b: the oracle reads the Poly keys (a layer packed and released at key generation has none left)
    if( key.poly_released ) throw std::runtime_error("p2_layer2_ref: the layer's Poly keys were released (set_keep_poly_keys(true) before key generation)");
    RefWs rw;   // R4-5: the 7010691 members ws_* / p2_ws
    PROF_CAT(prof::CAT_CMUX);
    const size_t L = gadget_Q.L;
    const size_t w = size_t(1) << (2*layer-1);
    const size_t M = n / w;   // sources per residue class
    if( layer==0 || M<4 ) throw std::runtime_error("p2_layer2: invalid layer");
    if( rw.p2.size()<(12+L)*N ) rw.p2.assign((12+L)*N, 0);

    uint64_t* ws = rw.p2.data();
    uint64_t* head[3] = { ws, ws+N, ws+2*N };                  // outputs 0,1,2 of the class (wrapped terms come last)
    uint64_t* ring[4] = { ws+3*N, ws+4*N, ws+5*N, ws+6*N };    // outputs i..i+3 ahead of the current source
    uint64_t* rev = ws+7*N;                                    // L rows
    uint64_t* P[4] = { ws+(7+L)*N, ws+(8+L)*N, ws+(9+L)*N, ws+(10+L)*N };   // unreduced <c_s, K_v> (K_0 derived)
    const bool k0_derived = key.k0_derived;   // R4-2b: explicit (was: onehot[0] empty)
    if( k0_derived && (Q>=(uint64_t(1) << 26) || L>15) ) throw std::runtime_error("p2_layer2: bound of the unreduced K_0 derivation");
    const uint64_t K3 = 3*static_cast<uint64_t>(L)*Q*Q;   // multiple of Q above P_1 + P_2 + P_3

    const uint64_t* a[helper::kMaxTerms];
    const uint64_t* ar[helper::kMaxTerms];
    const uint64_t* b[helper::kMaxTerms];

    for( size_t r=0; r<w; r++ ) {
        for( size_t i=0; i<M; i++ ) {
            uint64_t* src = acc + (r + i*w)*N;

#ifdef ENABLE_PROFILE
            ++ep_count; ++ep_count_mpmul;
#endif
            decompose_ntt_ref(rw, src, gadget_Q);
            a[0] = src;
            for( size_t j=1; j<L; j++ ) a[j] = (rw.dig.data() + (j-1)*N);

            if( i+3>=M ) {
                PROF_SEG(prof::SEG_MOVE);
                for( size_t j=0; j<L; j++ ) {
                    ntt_tab.automorphism(rev + j*N, a[j]);
                    ar[j] = rev + j*N;
                }
            }
            {
                PROF_SEG(prof::SEG_MAC);
                if( k0_derived ) {
                    // P_1..P_3 of this source are needed for P_0 even when their output wraps;
                    // nothing is reduced here (the outputs are reduced once, when complete)
                    PROF_COUNT_MAC(Q, 3*L);
                    for( size_t v=1; v<4; v++ ) {
                        for( size_t j=0; j<L; j++ ) b[j] = key.onehot[v][j].get_ntt_data();
                        helper::inner_product_accum(P[v], a, b, L, N, true);
                    }
                    derive_p0_unreduced(P[0], src, P[1], P[2], P[3], N, K3);
                }
                for( size_t v=0; v<4; v++ ) {
                    const size_t t = i + v;   // class index of the output fed by (source i, digit v)
                    if( t<M ) {
                        uint64_t* dst = (t<3) ? head[t] : ring[t & 3];
                        const bool assign = (t<3) ? (i==0) : (v==3);   // first contribution
                        if( k0_derived ) {
                            helper::accumulate_row(dst, P[v], N, assign);
                        } else {
                            PROF_COUNT_MAC(Q, L);
                            for( size_t j=0; j<L; j++ ) b[j] = key.onehot[v][j].get_ntt_data();
                            helper::inner_product_accum(dst, a, b, L, N, assign);
                        }
                    } else {
                        PROF_COUNT_MAC(Q, L);
                        for( size_t j=0; j<L; j++ ) b[j] = key.merged[v][j].get_ntt_data();
                        helper::inner_product_accum(head[t-M], ar, b, L, N, false);
                    }
                }
                // output i got its last contribution (from source i itself); it replaces source i
                if( i>=3 ) helper::reduce_row(src, ring[i & 3], N, red_Q);
            }
        }
        PROF_SEG(prof::SEG_MAC);
        for( size_t t=0; t<3; t++ ) helper::reduce_row(acc + (r + t*w)*N, head[t], N, red_Q);
    }
}

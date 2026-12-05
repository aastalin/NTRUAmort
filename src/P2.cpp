#include <cstring>
#include "NTRU.h"

//---------------------------------------------------------------------------
//   P2: 2-bit selection with a shared decomposition
//
//   The l_pos+1 bits of every non-zero key coefficient (sign s, gap bits
//   v_0 .. v_{l_pos-1}) are processed two at a time.  Instead of one CMux
//   per bit ("decompose a difference, multiply by one key"), every
//   accumulator c_s is decomposed once per layer and multiplied by four
//   one-hot keys K_v = EncV([digit == v]); the results are scattered to the
//   four outputs that may select c_s:
//       2-bit layer m >= 1, shift w = 2^(2m-1), digit v = v_{2m-1} + 2 v_{2m}:
//           c'_t = sum_v <g^-1(c_{t - v w}), K_v>
//       first layer, digit d = s + 2 v_0 (s = 1 for a key coefficient -1):
//           c'_t = X^{a_t} <c_t, K_0> + X^{-a_t} <c_t, K_1>
//                + X^{a_{t-1}} <c_{t-1}, K_2> + X^{-a_{t-1}} <c_{t-1}, K_3>
//   A candidate that wraps (t - v w < 0) is the automorphism of c_{n+t-v w}:
//   its decomposition is the slot permutation of the digits already
//   computed, and the key K'_v = (e + g [digit == v] f_Q(X^-1)) / f_Q does
//   the key switch and the selection at once (first layer: the automorphism
//   turns X^a into X^-a, so the two monomials swap).  An odd last bit uses
//   the 1-bit CMux of P0-A (with ksk_aut).
//   Sources of a layer are visited per residue class mod w, so an output is
//   final four sources after its first contribution and can be written back
//   in place of the source it replaces: no second accumulator array.
//   All keys are folded (P0-A) and inner products are reduced lazily (P0-B).
//---------------------------------------------------------------------------

size_t AmortizedScheme::p2_digit(size_t layer, size_t gap, size_t sign_bit)
{
    if( layer==0 ) return sign_bit + 2*(gap & 1);
    return ((gap >> (2*layer-1)) & 1) + 2*((gap >> (2*layer)) & 1);
}

std::vector<Poly> AmortizedScheme::encrypt_onehot(bool bit, uint64_t delta)
{
    Poly m(N, Q);
    m[0] = bit ? 1 : 0;
    std::vector<Poly> key = encryptVec(m, delta);
    for( auto& p : key ) { p.mark_ntt_only(); p.release_coeff(); }
    return key;
}

// K'_j = (e_j + g_j * bit * f_Q(X^-1)) * f_Q^-1: ksk_aut with gadget_Q, message multiplied by bit
std::vector<Poly> AmortizedScheme::encrypt_merged(bool bit)
{
    const Poly f_conj = helper::automorphism(f_acc, -1);
    std::vector<Poly> key = create_poly_vector(l_Q, N, Q);

    Poly r(N, Q);
    auto engine = engine_Q.get();
    const uint64_t* finv_ntt = finv_acc.get_ntt_data(engine);

    for( size_t j=0; j<l_Q; j++ ) {
        generate_acc_noise(r, acc_noise);
        if( bit ) {
            const uint64_t g = gadget_Q.mat[j] % Q;
            uint64_t* rp = r.data();
            for( size_t i=0; i<N; i++ ) {
                uint64_t v = rp[i] + mul_mod_u64(g, f_conj[i], Q);
                rp[i] = (v>=Q) ? v-Q : v;
            }
        }
        const uint64_t* r_ntt = r.get_ntt_data(engine);
        uint64_t* k_ntt = key[j].get_ntt_data();
        intel::hexl::EltwiseMultMod(k_ntt, r_ntt, finv_ntt, N, Q, 1);
        key[j].mark_ntt_only();
        key[j].release_coeff();
    }
    return key;
}

double AmortizedScheme::p2_layer_noise_units()
{
#ifdef P2_DERIVE_K0
    return 6.0;   // K_0 = g - K_1 - K_2 - K_3 carries three noises
#else
    return 4.0;
#endif
}

AmortizedScheme::P2Layer AmortizedScheme::make_p2_layer(size_t layer, size_t digit, uint64_t delta)
{
    P2Layer key;
#ifdef P2_DERIVE_K0
    // K_0 is not stored: K_0 = g - K_1 - K_2 - K_3 (the one-hot keys sum to the noiseless
    // encryption g of 1), so <g^-1(c), K_0> = c - P_1 - P_2 - P_3 is derived where it is used
    for( size_t v=1; v<4; v++ ) key.onehot[v] = encrypt_onehot(v==digit, delta);
#else
    for( size_t v=0; v<4; v++ ) key.onehot[v] = encrypt_onehot(v==digit, delta);
#endif
    // only candidates with v*w >= 1 can wrap (first layer: v0 = 1, i.e. digits 2, 3)
    for( size_t v=(layer==0 ? 2 : 1); v<4; v++ ) key.merged[v] = encrypt_merged(v==digit);

    for( size_t v=0; v<4; v++ ) {
        if( !key.onehot[v].empty() ) fold_key(key.onehot[v], gadget_Q, Q, true);
        if( !key.merged[v].empty() ) fold_key(key.merged[v], gadget_Q, Q, true);
    }
    return key;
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

void AmortizedScheme::gen_bs_key_p2(uint64_t delta)
{
    const Poly& sk = bs_key();   // P3-A: the sparse key (f, or f_s in two-key mode)
    const std::vector<size_t> pos  = sparse_key_positions(sk);
    const std::vector<size_t> gaps = sparse_key_gaps(pos);
    assert(static_cast<size_t>(hamming)==pos.size());

    const size_t a = p2_layers2();
    printf("P2 keys: h=%lu, %zu two-bit layers%s, %zu EncV per key coefficient%s\n", hamming, a,
           p2_has_last() ? " + one 1-bit layer" : "", p2_encv_per_coeff(),
#ifdef P2_DERIVE_K0
           " (K_0 not stored: derived as c - P_1 - P_2 - P_3)"
#else
           ""
#endif
           );

    p2_layers.assign(hamming, std::vector<P2Layer>(a));
    p2_last.assign(hamming, std::vector<Poly>());

    for( size_t k=0; k<hamming; k++ ) {
        const size_t sign_bit = (sk[pos[k]]==1) ? 0 : 1;   // as bsk_sgn
        for( size_t m=0; m<a; m++ ) p2_layers[k][m] = make_p2_layer(m, p2_digit(m, gaps[k], sign_bit), delta);

        if( p2_has_last() ) {
            const bool bit = (gaps[k] >> (l_pos-1)) & 1;
            p2_last[k] = encrypt_onehot(bit, delta);
            fold_key(p2_last[k], gadget_Q, Q, true);
        }
    }
}

// First layer: sign and the lowest gap bit, outputs t <- sources t (v0=0) and t-1 (v0=1).
void AmortizedScheme::p2_layer0(uint64_t* acc, const Poly& scaled, const P2Layer& key)
{
    PROF_CAT(prof::CAT_SIGN);
    const size_t L = gadget_Q.L;
    if( p2_ws.size()<(12+L)*N ) p2_ws.assign((12+L)*N, 0);
    uint64_t* ws = p2_ws.data();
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
        decompose_ntt(src, gadget_Q);
        a[0] = src;
        for( size_t j=1; j<L; j++ ) a[j] = digit_ntt(j);

        {
            PROF_SEG(prof::SEG_MAC);
            const bool k0_derived = key.onehot[0].empty();
            PROF_COUNT_MAC(Q, (k0_derived ? 3 : 4)*L);
            for( size_t u=(k0_derived ? 1 : 0); u<4; u++ ) {
                for( size_t j=0; j<L; j++ ) b[j] = key.onehot[u][j].get_ntt_data();
                helper::inner_product_lazy(P[u], a, b, L, nullptr, N, red_Q);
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
                helper::inner_product_lazy(R[u], ar, b, L, nullptr, N, red_Q);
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
void AmortizedScheme::p2_layer2(uint64_t* acc, size_t layer, const P2Layer& key)
{
    PROF_CAT(prof::CAT_CMUX);
    const size_t L = gadget_Q.L;
    const size_t w = size_t(1) << (2*layer-1);
    const size_t M = n / w;   // sources per residue class
    if( layer==0 || M<4 ) throw std::runtime_error("p2_layer2: invalid layer");
    if( p2_ws.size()<(12+L)*N ) p2_ws.assign((12+L)*N, 0);

    uint64_t* ws = p2_ws.data();
    uint64_t* head[3] = { ws, ws+N, ws+2*N };                  // outputs 0,1,2 of the class (wrapped terms come last)
    uint64_t* ring[4] = { ws+3*N, ws+4*N, ws+5*N, ws+6*N };    // outputs i..i+3 ahead of the current source
    uint64_t* rev = ws+7*N;                                    // L rows
    uint64_t* P[4] = { ws+(7+L)*N, ws+(8+L)*N, ws+(9+L)*N, ws+(10+L)*N };   // unreduced <c_s, K_v> (K_0 derived)
    const bool k0_derived = key.onehot[0].empty();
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
            decompose_ntt(src, gadget_Q);
            a[0] = src;
            for( size_t j=1; j<L; j++ ) a[j] = digit_ntt(j);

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

Poly AmortizedScheme::bootstrapping_p2(Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset)
{
    if( !has_p2_keys() ) throw std::runtime_error("P2 keys missing: call gen_bs_key_p2()");
    // ksk_aut is used only by an odd last 1-bit layer; the merged keys replace it everywhere else
    if( p2_has_last() && ksk_aut.size()!=l_aut ) throw std::runtime_error("ksk_aut missing: call gen_automorphism_ks_key()");
    prepare_ntt_keys();   // folds ksk_aut if present; P2 keys are folded when generated

    Poly scaled = scale_to_exponent(bs_input(ct));

    intel::hexl::AlignedVector64<uint64_t> acc_mem(n*N), buf_mem(p2_has_last() ? n*N : 0);
    uint64_t* acc = acc_mem.data();
    uint64_t* buf = buf_mem.data();
    const size_t wrap = first_wrapping_acc();
    for( size_t k=0; k<n; k++ ) std::memcpy(acc + k*N, k<wrap ? tv_ntt : tv_wrap_ntt, N*sizeof(uint64_t));

    const size_t a = p2_layers2();
    for( size_t k=0; k<hamming; k++ ) {
        p2_layer0(acc, scaled, p2_layers[k][0]);
        for( size_t m=1; m<a; m++ ) p2_layer2(acc, m, p2_layers[k][m]);
        if( p2_has_last() ) {
            cmux_layer_ntt(acc, buf, size_t(1) << (l_pos-1), p2_last[k], ksk_aut);
            std::swap(acc, buf);
        }
    }
    return finalize_ntt(acc, offset);
}

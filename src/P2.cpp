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
        generate_acc_noise(r, acc_noise_);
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
    // R4-2b: the K_0 form, explicit (released Poly keys are empty too), and the u32 panels the blocks read, packed after
    // folding where the plan runs this layer's type blocked (design_kernels 5.3)
#ifdef P2_DERIVE_K0
    key.k0_derived = true;
#endif
    if( kplan.mac.blocked(kern::MacPlan::p2(layer==0, key.k0_derived)) ) pack_p2_layer(key, layer, Q);
    return key;
}

// R4-2b: the panels of a layer from its (folded) Poly keys: one-hot v0..3 (v0 = 1 with K_0 derived), merged 1..3 (layer
// 0: 2..3), L rows each; KeyPanel::pack checks every word < mod before it stores any
void AmortizedScheme::pack_p2_layer(P2Layer& key, size_t layer, uint64_t mod)
{
    if( key.poly_released ) throw std::runtime_error("pack_p2_layer: the layer's Poly keys were released (only its panels remain)");
    const size_t v0 = key.k0_derived ? 1 : 0, vm = layer==0 ? 2 : 1;
    if( key.k0_derived!=key.onehot[0].empty() ) throw std::logic_error("pack_p2_layer: P2Layer::k0_derived does not match its keys");
    const size_t L = key.onehot[1].size();
    std::vector<const uint64_t*> r1, rm;
    for( size_t v=v0; v<4; v++ ) {
        if( key.onehot[v].size()!=L || L==0 ) throw std::runtime_error("pack_p2_layer: one-hot key " + std::to_string(v) + " has "
                                                                     + std::to_string(key.onehot[v].size()) + " rows, expected " + std::to_string(L));
        for( size_t d=0; d<L; d++ ) r1.push_back(static_cast<const Poly&>(key.onehot[v][d]).get_ntt_data());
    }
    for( size_t v=vm; v<4; v++ ) {
        if( key.merged[v].size()!=L ) throw std::runtime_error("pack_p2_layer: merged key " + std::to_string(v) + " has "
                                                             + std::to_string(key.merged[v].size()) + " rows, expected " + std::to_string(L));
        for( size_t d=0; d<L; d++ ) rm.push_back(static_cast<const Poly&>(key.merged[v][d]).get_ntt_data());
    }
    key.onehot_p.pack(r1.data(), 4 - v0, L, mod);
    key.merged_p.pack(rm.data(), 4 - vm, L, mod);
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
// Q - 1 + 3 L Q^2 + 3 L (Q-1)^2 before its single reduction: below 2^62 where the plan says so
// (kern::RefPlan::derived_unreduced; every Q < 2^26 with L <= 15: < 2^59), else the reduced
// derivation runs (P_1..P_3 by inner_product_lazy, then derive_p0).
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

    // R4-2b: where the plan runs every P2 layer type of this build blocked (with panels), each layer's Poly keys are
    // released right after the layer is packed (so the peak memory falls with the BSK), unless keep_poly_keys is set
    // (tests); under hexl, or when any layer type runs on the reference body, they stay
#ifdef P2_DERIVE_K0
    const bool derived = true;
#else
    const bool derived = false;
#endif
    const bool release = !keep_poly_keys_ && kplan.mac.blocked(kern::MacPlan::p2(true, derived))
                       && kplan.mac.blocked(kern::MacPlan::p2(false, derived));

    for( size_t k=0; k<hamming; k++ ) {
        const size_t sign_bit = (sk[pos[k]]==1) ? 0 : 1;   // as bsk_sgn
        for( size_t m=0; m<a; m++ ) {
            p2_layers[k][m] = make_p2_layer(m, p2_digit(m, gaps[k], sign_bit), delta);
            if( release ) {
                P2Layer& key = p2_layers[k][m];
                if( !key.has_panels() ) throw std::logic_error("gen_bs_key_p2: a layer to release has no panels");
                for( auto& v : key.onehot ) std::vector<Poly>().swap(v);
                for( auto& v : key.merged ) std::vector<Poly>().swap(v);
                key.poly_released = true;
            }
        }

        if( p2_has_last() ) {
            const bool bit = (gaps[k] >> (l_pos-1)) & 1;
            p2_last[k] = encrypt_onehot(bit, delta);
            fold_key(p2_last[k], gadget_Q, Q, true);
        }
    }
}


//---------------------------------------------------------------------------
//   R4-5: layers as pieces
//
//   The n sources of a layer are divided into pieces (include/Threads.h):
//   contiguous sources [i0, i1) of one residue class r (source i is row
//   r + i w). A piece that is a whole class runs the class's loop as it
//   always ran. A piece that is not (it shares its class with other pieces)
//   reads and writes only its own rows, writes the outputs it completes in
//   place, and leaves R = K-1 seam rows of each kind (first layer: U-1):
//     head: its first outputs i0 .. i0+R-1 without the contributions of the
//           sources before i0;
//     tail: the contributions of its last sources to the outputs after i1
//           (one-hot keys), or, for the class's last piece, to outputs
//           0 .. R-1 of the class (merged keys, automorphism).
//   After every piece of the layer is done, each split piece writes rows
//   i0 .. i0+R-1 = reduce(head + its predecessor's tail). A split piece has
//   at least A >= K-1 sources, so the first contribution to each of its seam
//   rows comes from its own sources (assigned there, added afterwards).
//   Every partial sum is an unreduced sum of the same non-negative products
//   as in the serial loop, below the same bound, so the reduced outputs are
//   the same residues for any division (design_threads 3.1).
//
//   R4-2: the bodies take the accumulator ring (AccRing) as a parameter: the
//   scheme's own, or a test's at another modulus. Its plan (kern::RefPlan,
//   design_presets 3.5 items 2-3; critique F12(d)) keeps every row below the
//   reducer's bound 2^62. With src_per_reduce >= K (every Q < 2^26) the rows
//   are reduced once, when complete, as before. Below K (stored K_0, and the
//   reduced derivation of a derived K_0) every row, head and tail rows
//   included, is reduced in place after each src_per_reduce contributions
//   (counted from its first, assigned contribution), and a fix-up reduces
//   both partial sums before it adds them. A reduction is exact mod Q, so the
//   outputs are the same residues as without it.
//---------------------------------------------------------------------------

// P2 rows of every thread: (3K + L) N words. First layer: K products, K-2 wrapped products, two
// monomial rows, U-1 ring rows, U-1 head rows, L rev rows (3K - 2 + L); middle layers: K-1 head
// rows, K ring rows, L rev rows, K product rows (3K - 1 + L). L: the digits of the ring's gadget g.
// R4-2b: blocked: the blocks' rows instead (BlkRows: carry, head and row-0 rows, monomials, S x g.fwd() digit rows)
void AmortizedScheme::prepare_p2_ws(BootContext& ctx, size_t K, const helper::Gadget& g, bool blocked) const
{
    prepare_ws(ctx, &g);
    if( blocked ) {
        prepare_blk(ctx, g.fwd());
        return;
    }
    const size_t need = (3*K + g.L)*N;
    for( auto& w : ctx.ws ) if( w.p2.size()<need ) w.p2.resize(need);
}

void AmortizedScheme::prepare_seams(BootContext& ctx, size_t rows) const
{
    if( ctx.seams.size()<rows*N ) ctx.seams.resize(rows*N);
}

// rows i0 .. i0+R-1 of the split piece pc (all its sources were read by its owner before this runs)
void AmortizedScheme::p2_fixup(const AccRing& ring, BootContext& ctx, uint64_t* acc, const par::LayerPlan& plan, size_t R,
                               const par::Piece& pc, bool split_reduce)
{
    PROF_SEG(prof::SEG_MAC);
    const helper::LazyReducer& red = ring.red;
    const par::Piece& pred = plan.pieces[pc.pred];
    for( size_t u=0; u<R; u++ ) {
        const uint64_t* h = seam_row(ctx, pc, R, false, u);
        const uint64_t* t = seam_row(ctx, pred, R, true, u);
        uint64_t* dst = acc + (pc.r + (pc.i0+u)*plan.w)*N;
        if( split_reduce ) { for( size_t k=0; k<N; k++ ) dst[k] = red.reduce(red.reduce(h[k]) + red.reduce(t[k])); }
        else               { for( size_t k=0; k<N; k++ ) dst[k] = red.reduce(h[k] + t[k]); }
    }
}

// One parallel region per layer (par::region): the owners of the plan are dealt over the ACTUAL team
// (rule R7), one at a time (dynamic schedule) or round robin (static), and each runs its pieces with
// the workspace of the thread that runs it; then, only if some piece is split, a barrier and the seam
// fix-ups (owners dealt statically: a fix-up reads only seam rows, complete after the barrier, and
// writes rows no piece writes). One thread (and every build without OpenMP) runs every owner in
// order: with one owner that is the serial loop of every class. The checks and the sizing of the
// layer happen before, in p2_layer0 / p2_layer2 (serial).
template <class PieceFn>
void AmortizedScheme::run_layer(const AccRing& ring, BootContext& ctx, uint64_t* acc, const par::LayerPlan& plan, size_t R,
                                bool split_reduce, PieceFn&& piece)
{
    const int P = plan.P;
    par::region(ctx, P, ctx.sched==par::Sched::Dynamic,
        [&](ThreadWs& w, int oo) {
            const int o = ctx.owner_at(oo, P);
            for( uint32_t x=plan.first[o]; x<plan.first[o+1]; x++ ) {
                const par::Piece& pc = plan.pieces[x];
                if( ctx.piece_hook ) ctx.piece_hook(pc);
                piece(w, pc);
            }
        },
        plan.seams ? P : 0,
        [&](ThreadWs&, int oo) {
            const int o = ctx.owner_at(oo, P);
            for( uint32_t x=plan.first[o]; x<plan.first[o+1]; x++ ) {
                const par::Piece& pc = plan.pieces[x];
                if( !pc.whole ) p2_fixup(ring, ctx, acc, plan, R, pc, split_reduce);
            }
        });
}

// First layer: sign and the lowest k-1 gap bits; source s feeds outputs s .. s+U-1 (U = K/2 offsets
// u, one-hot keys 2u (X^{a_s}) and 2u+1 (X^{-a_s})). K = 4: outputs t <- sources t (v0=0) and t-1 (v0=1).
// Output s is complete after source s and replaces it; the class's head outputs 0 .. U-2 also take
// the wrapped terms of the last U-1 sources (merged keys on the automorphism) and are complete last.
template <size_t K>
void AmortizedScheme::p2_first_piece(const AccRing& ring_Q, BootContext& ctx, ThreadWs& w, uint64_t* acc, const Poly& scaled,
                                     const P2Layer& key, const par::Piece& pc)
{
    static_assert(K>=4 && (K & (K-1))==0, "the first layer has K = 2^k one-hot keys, k >= 2");
    static_assert(K<=std::tuple_size<decltype(P2Layer::onehot)>::value, "P2Layer holds fewer one-hot keys than K");
    constexpr size_t U  = K/2;   // output offsets
    constexpr size_t U1 = U-1;   // ring, head and seam rows
    PROF_CAT(prof::CAT_SIGN);
    const helper::Gadget& g = *ring_Q.g;
    const helper::LazyReducer& red = ring_Q.red;
    const NttTables& tab = *ring_Q.tab;
    const uint64_t Qr = ring_Q.Q;   // the profile's counts (by modulus)
    (void)Qr;
    const size_t L = g.L;
    const size_t i0 = pc.i0, i1 = pc.i1;
    uint64_t* ws = w.p2.data();
    uint64_t* P[K];                                   // <c_s, K_v>, reduced
    for( size_t v=0; v<K; v++ ) P[v] = ws + v*N;
    uint64_t* Rw[K-2];                                // <aut(c_s), K'_v>, v = 2 .. K-1, reduced (wrapping sources)
    for( size_t v=2; v<K; v++ ) Rw[v-2] = ws + (K+v-2)*N;
    uint64_t* mp = ws + (2*K-2)*N;                    // NTT(X^{a_s})
    uint64_t* mn = ws + (2*K-1)*N;                    // NTT(X^{-a_s})
    uint64_t* ring[U1];                               // partial sums of outputs s+1 .. s+U-1 (unreduced); K = 4: the carry
    uint64_t* head[U1];                               // outputs i0 .. i0+U-2 (unreduced): own rows if whole (K = 4: output 0), else seam rows
    uint64_t* tail[U1];                               // split piece: what its last sources give outputs i1 .. (or, last piece, 0 ..)
    for( size_t u=0; u<U1; u++ ) {
        ring[u] = ws + (2*K+u)*N;
        head[u] = pc.whole ? ws + (2*K+U1+u)*N : seam_row(ctx, pc, U1, false, u);
        tail[u] = pc.whole ? nullptr : seam_row(ctx, pc, U1, true, u);
    }
    uint64_t* rev = ws + (2*K+2*U1)*N;                // L rows: automorphism of the decomposition
    const bool k0_derived = key.k0_derived;

    const uint64_t* a[helper::kMaxTerms];
    const uint64_t* b[helper::kMaxTerms];

    for( size_t s=i0; s<i1; s++ ) {
        uint64_t* src = acc + s*N;
        const size_t u_wrap = (s+U1>=n) ? n-s : U;    // offsets u >= u_wrap wrap to output s + u - n

#ifdef ENABLE_PROFILE
        ++ep_count; ++ep_count_sign;   // P2: one shared decomposition = one "external product"
#endif
        decompose_ring(ring_Q, w, src, w.dig.data(), kern::FwdMode::CANON);
        a[0] = src;
        for( size_t j=1; j<L; j++ ) a[j] = w.dig.data() + (j-1)*N;

        {
            PROF_SEG(prof::SEG_MAC);
            PROF_COUNT_MAC(Qr, (k0_derived ? K-1 : K)*L);
            for( size_t v=(k0_derived ? 1 : 0); v<K; v++ ) {
                for( size_t j=0; j<L; j++ ) b[j] = key.onehot[v][j].get_ntt_data();
                helper::inner_product_lazy(P[v], a, b, L, nullptr, N, red);
            }
            if constexpr( K==4 ) {
                if( k0_derived ) derive_p0(P[0], src, P[1], P[2], P[3], N, red);
            }
        }
        if( u_wrap<U ) {
            {
                PROF_SEG(prof::SEG_MOVE);
                for( size_t j=0; j<L; j++ ) tab.automorphism(rev + j*N, a[j]);
            }
            PROF_COUNT_MAC(Qr, (K-2*u_wrap)*L);
            PROF_SEG(prof::SEG_MAC);
            const uint64_t* ar[helper::kMaxTerms];
            for( size_t j=0; j<L; j++ ) ar[j] = rev + j*N;
            for( size_t v=2*u_wrap; v<K; v++ ) {
                for( size_t j=0; j<L; j++ ) b[j] = key.merged[v][j].get_ntt_data();
                helper::inner_product_lazy(Rw[v-2], ar, b, L, nullptr, N, red);
            }
        }
        {
            PROF_SEG(prof::SEG_MOVE);
            tab.monomial_pair(mp, mn, scaled[s]);
        }

        PROF_COUNT_MAC(Qr, K);   // monomial products
        PROF_SEG(prof::SEG_MAC);
        const uint64_t* m2[2]   = { mp, mn };
        const uint64_t* m2sw[2] = { mn, mp };   // aut(X^a c) = X^-a aut(c): the monomials swap
        // offset 0 first: output s is completed (and its ring row freed) before offset U-1 assigns
        // output s+U-1 to that row
        for( size_t u=0; u<U; u++ ) {
            const size_t t = s + u;   // output
            if( u<u_wrap ) {
                const uint64_t* pv[2] = { P[2*u], P[2*u+1] };
                if( t<i0+U1 ) {
                    // output i0 .. i0+U-2 of the piece: first contribution from source i0
                    helper::inner_product_accum(head[t-i0], m2, pv, 2, N, s==i0);
                } else if( t<i1 ) {
                    uint64_t* r = ring[t % U1];
                    helper::inner_product_accum(r, m2, pv, 2, N, u==U1);   // first contribution: offset U-1
                    if( u==0 ) helper::reduce_row(src, r, N, red);       // output s is complete
                } else {
                    helper::inner_product_accum(tail[t-i1], m2, pv, 2, N, u==U1);   // the next piece's head
                }
            } else {
                const uint64_t* rv[2] = { Rw[2*u-2], Rw[2*u-1] };
                if( pc.whole ) helper::inner_product_accum(head[t-n], m2sw, rv, 2, N, false);
                else           helper::inner_product_accum(tail[t-n], m2sw, rv, 2, N, u==U1);
            }
        }
        // whole class: its head outputs 0 .. U-2 took their last (wrapped) terms from source n-1
        if( pc.whole && s+1==n ) {
            for( size_t u=0; u<U1; u++ ) helper::reduce_row(acc + u*N, head[u], N, red);   // output u is complete
        }
    }
}

// Middle layer m >= 1 (K one-hot keys): output t of class r selects c_{t - v w}, w = 2^(2m-1), v the
// layer's digit; source i of the class feeds outputs i .. i+K-1. Output t >= K-1 is complete after
// source t and replaces it; the class's head outputs 0 .. K-2 also take the wrapped terms of the last
// K-1 sources (merged keys on the automorphism) and are complete after the class.
template <size_t K>
void AmortizedScheme::p2_mid_piece(const AccRing& ring_Q, BootContext& ctx, ThreadWs& w, uint64_t* acc, size_t layer, const P2Layer& key,
                                   const par::Piece& pc)
{
    static_assert(K>=4 && (K & (K-1))==0, "a middle layer has K = 2^k one-hot keys, k >= 2");
    static_assert(K<=std::tuple_size<decltype(P2Layer::onehot)>::value, "P2Layer holds fewer one-hot keys than K");
    constexpr size_t K1 = K-1;   // head, tail and seam rows
    PROF_CAT(prof::CAT_CMUX);
    const helper::Gadget& g = *ring_Q.g;
    const helper::LazyReducer& red = ring_Q.red;
    const NttTables& tab = *ring_Q.tab;
    const uint64_t Qr = ring_Q.Q;   // the profile's counts (by modulus)
    (void)Qr;
    const size_t L = g.L;
    const size_t wd = size_t(1) << (2*layer-1);
    const size_t M = n / wd;   // sources per residue class
    const size_t r = pc.r, i0 = pc.i0, i1 = pc.i1;

    uint64_t* ws = w.p2.data();
    uint64_t* head[K1];   // outputs i0 .. i0+K-2 (wrapped terms come last): own rows if whole, else seam rows
    uint64_t* tail[K1];   // split piece: outputs i1 .. i1+K-2, or (last piece of the class) the wrapped terms of 0 .. K-2
    for( size_t u=0; u<K1; u++ ) {
        head[u] = pc.whole ? ws + u*N : seam_row(ctx, pc, K1, false, u);
        tail[u] = pc.whole ? nullptr : seam_row(ctx, pc, K1, true, u);
    }
    uint64_t* ring[K];    // outputs i .. i+K-1 ahead of the current source
    for( size_t v=0; v<K; v++ ) ring[v] = ws + (K1+v)*N;
    uint64_t* rev = ws + (2*K-1)*N;                                         // L rows
    uint64_t* P[K];       // <c_s, K_v> (K_0 derived): unreduced, or reduced by the reduced derivation
    for( size_t v=0; v<K; v++ ) P[v] = ws + (2*K-1+L+v)*N;
    const bool k0_derived = key.k0_derived;
    // R4-2 (design_presets 3.5 items 2, 3): the derived K_0 is derived unreduced (k3 = 3 L Q^2: a
    // multiple of Q above P_1 + P_2 + P_3) where the ring's plan allows it, else from reduced P_v; with
    // fewer than K sources per reduction (stored K_0, or the reduced derivation's wrapped terms) a row is
    // reduced in place whenever its contributions since its assignment reach a multiple of spr. The
    // guard takes this body's K (critique F12(c)): an output sums K contributions, whatever K the plan
    // was made for.
    const bool unreduced = k0_derived && ring_Q.ref.derived_unreduced;
    const uint64_t K3 = ring_Q.ref.k3;
    const uint64_t spr = ring_Q.ref.in_place(k0_derived, K) ? ring_Q.ref.spr : 0;
    auto filled = [&](uint64_t* dst, size_t cnt) {   // cnt: contributions in dst, from its first (assigned) one
        if( spr && cnt<K && cnt % spr==0 ) helper::reduce_row(dst, dst, N, red);
    };

    const uint64_t* a[helper::kMaxTerms];
    const uint64_t* ar[helper::kMaxTerms];
    const uint64_t* b[helper::kMaxTerms];

    for( size_t i=i0; i<i1; i++ ) {
        uint64_t* src = acc + (r + i*wd)*N;

#ifdef ENABLE_PROFILE
        ++ep_count; ++ep_count_mpmul;
#endif
        decompose_ring(ring_Q, w, src, w.dig.data(), kern::FwdMode::CANON);
        a[0] = src;
        for( size_t j=1; j<L; j++ ) a[j] = w.dig.data() + (j-1)*N;

        if( i+K1>=M ) {
            PROF_SEG(prof::SEG_MOVE);
            for( size_t j=0; j<L; j++ ) {
                tab.automorphism(rev + j*N, a[j]);
                ar[j] = rev + j*N;
            }
        }
        {
            PROF_SEG(prof::SEG_MAC);
            if( k0_derived ) {
                // P_1..P_{K-1} of this source are needed for P_0 even when their output wraps; unreduced
                // (the outputs are reduced once, when complete), or reduced first where the plan says so
                PROF_COUNT_MAC(Qr, (K-1)*L);
                for( size_t v=1; v<K; v++ ) {
                    for( size_t j=0; j<L; j++ ) b[j] = key.onehot[v][j].get_ntt_data();
                    if( unreduced ) helper::inner_product_accum(P[v], a, b, L, N, true);
                    else            helper::inner_product_lazy(P[v], a, b, L, nullptr, N, red);
                }
                if constexpr( K==4 ) {
                    if( unreduced ) derive_p0_unreduced(P[0], src, P[1], P[2], P[3], N, K3);
                    else            derive_p0(P[0], src, P[1], P[2], P[3], N, red);
                }
            }
            for( size_t v=0; v<K; v++ ) {
                const size_t t = i + v;   // class index of the output fed by (source i, digit v)
                if( t<M ) {
                    uint64_t* dst;
                    bool assign;   // first contribution
                    size_t cnt;    // contributions in dst with this one
                    if( t<i0+K1 )   { dst = head[t-i0];  assign = (i==i0); cnt = i-i0+1; }   // from source i0
                    else if( t<i1 ) { dst = ring[t % K]; assign = (v==K1); cnt = K-v; }
                    else            { dst = tail[t-i1];  assign = (v==K1); cnt = K-v; }      // the next piece's head
                    if( k0_derived ) {
                        helper::accumulate_row(dst, P[v], N, assign);
                    } else {
                        PROF_COUNT_MAC(Qr, L);
                        for( size_t j=0; j<L; j++ ) b[j] = key.onehot[v][j].get_ntt_data();
                        helper::inner_product_accum(dst, a, b, L, N, assign);
                    }
                    filled(dst, cnt);
                } else {
                    PROF_COUNT_MAC(Qr, L);
                    for( size_t j=0; j<L; j++ ) b[j] = key.merged[v][j].get_ntt_data();
                    // whole class: into its own head (after its other terms: t-M+1 from sources 0 .. t-M);
                    // split: the last piece's tail
                    if( pc.whole ) {
                        helper::inner_product_accum(head[t-M], ar, b, L, N, false);
                        filled(head[t-M], t-M+1 + K-v);
                    } else {
                        helper::inner_product_accum(tail[t-M], ar, b, L, N, v==K1);
                        filled(tail[t-M], K-v);
                    }
                }
            }
            // output i got its last contribution (from source i itself); it replaces source i
            if( i>=i0+K1 ) helper::reduce_row(src, ring[i % K], N, red);
        }
    }
    if( pc.whole ) {
        PROF_SEG(prof::SEG_MAC);
        for( size_t t=0; t<K1; t++ ) helper::reduce_row(acc + (r + t*wd)*N, head[t], N, red);
    }
}

// The plan of the first layer (one class of n sources, K = 4, U-1 = 1 seam row of each kind) and of
// 2-bit layer m >= 1 (w = 2^(2m-1) classes of M = n/w sources, K - 1 = 3 seam rows of each kind), with
// the seam rows of their split pieces sized. Serial: called before the layer's region.
const par::LayerPlan& AmortizedScheme::p2_plan0(BootContext& ctx) const
{
    constexpr size_t K = 4, R = K/2 - 1;
    const par::LayerPlan& plan = ctx.plan(1, par::layer_align(kBlockS, K, n));
    if( plan.seams ) prepare_seams(ctx, plan.seams*2*R);
    return plan;
}

const par::LayerPlan& AmortizedScheme::p2_plan2(BootContext& ctx, size_t layer) const
{
    constexpr size_t K = 4, R = K-1;
    const size_t w = size_t(1) << (2*layer-1);
    const par::LayerPlan& plan = ctx.plan(w, par::layer_align(kBlockS, K, n/w));
    if( plan.seams ) prepare_seams(ctx, plan.seams*2*R);
    return plan;
}

std::vector<const par::LayerPlan*> AmortizedScheme::p2_plans(BootContext& ctx)
{
    std::vector<std::pair<size_t, size_t>> keys;   // (w, A) of every layer, as p2_plan0 / p2_plan2 make them
    keys.push_back({ 1, par::layer_align(kBlockS, 4, n) });
    for( size_t m=1; m<p2_layers2(); m++ ) {
        const size_t w = size_t(1) << (2*m-1);
        keys.push_back({ w, par::layer_align(kBlockS, 4, n/w) });
    }
    // the plan cache is cleared when it reaches 64 plans: make room first, so that no plan made here
    // is dropped (deque references stay valid as long as the cache is not cleared)
    if( ctx.plans.size()+keys.size()>=64 ) ctx.plans.clear();
    for( size_t m=0; m<keys.size(); m++ ) {
        if( m==0 ) p2_plan0(ctx);
        else       p2_plan2(ctx, m);
    }
    std::vector<const par::LayerPlan*> out;
    for( const auto& [w, A] : keys ) out.push_back(&ctx.plan(w, A));   // cached now: nothing is added or cleared
    return out;
}

// decompose_ntt(w, src, g) at a ring: the digit rows 1..L-1 of the ring's gadget (or of g) into dig_out, in the forward
// output mode of their consumer (R4-2b: CANON for the reference bodies; a blocked layer type's mode from the ring's MAC
// plan). The layers' checks at a ring: AmortizedScheme::check_ring, src/NTRU.cpp.
void AmortizedScheme::decompose_ring(const AccRing& ring, ThreadWs& w, const uint64_t* src, uint64_t* dig_out, kern::FwdMode mode)
{
    decompose_ring(ring, *ring.g, w, src, dig_out, mode);
}

void AmortizedScheme::decompose_ring(const AccRing& ring, const helper::Gadget& g, ThreadWs& w, const uint64_t* src, uint64_t* dig_out,
                                     kern::FwdMode mode)
{
    const size_t L = g.L, F = g.fwd();
    // the rows are sized before (prepare_p2_ws, prepare_ws, prepare_blk); a gadget they do not fit is refused instead of
    // written past (decompose_at writes g.fwd() digit rows): the thread's digit rows, or one source's in the blocks' rows
    const bool in_dig = dig_out==w.dig.data();
    const bool in_blk = !w.blk.empty() && dig_out>=w.blk.data() && dig_out<w.blk.data() + w.blk.size();
    const bool fits = in_dig ? w.dig.size()>=F*N : in_blk ? w.blk_fwd>=F : dig_out!=nullptr;
    if( L==0 || !fits || w.coeff.size()<N || w.t.size()<N ) {
        throw std::runtime_error("decompose_ntt: the workspace rows do not fit a gadget of " + std::to_string(L)
                                 + " digits (size them with prepare_ws())");
    }
    decompose_at(*ring.hexl, ring.eng, ring.Q, src, g, w, dig_out, mode);
}


//---------------------------------------------------------------------------
//   R4-2b: the P2 layers as blocks of the MAC (include/kernels/abi.h; design_kernels 5.4; plan 3.6)
//
//   A piece runs as blocks of S = 4 consecutive sources of its class (its length is a multiple of the
//   alignment A = min(4, M), M >= 4): the S sources are decomposed (the digit rows of source s in the
//   blocks' rows, in the forward mode of the ring's plan), then one block call adds their products into
//   the outputs they feed, stores the outputs it completes in place over the sources (reduced), and
//   leaves the others as unreduced partial sums: the carry rows (the next block), the head rows (FIRST:
//   the class's or the piece's first outputs, which still need the wrapped terms or the predecessor's
//   tail), the tail rows (the wrapped terms of a piece that ends the class, LAST_TAIL; or the carry-out
//   of the last block of a piece that ends inside its class). A whole class runs FIRST ... MIDDLE ...
//   LAST, whose last block completes the head outputs into rows 0..R-1 of the class: the order of the
//   reference body. Same products, same sums below the reducers' bounds (the plan checked them), so the
//   same canonical outputs (design_kernels 3), and the same seam rows mod Q for p2_fixup. The profile
//   counts the reference body's MAC per source.
//---------------------------------------------------------------------------

namespace {

// the block mode of block b of the nb blocks of piece pc in a class of M sources (plan 3.6)
unsigned piece_block_mode(size_t b, size_t nb, const par::Piece& pc, size_t M)
{
    unsigned mode = b==0 ? kern::FIRST : 0u;
    if( b+1==nb && pc.i1==M ) mode |= pc.whole ? kern::LAST : kern::LAST_TAIL;
    else                      mode |= kern::MIDDLE;
    return mode;
}

// the index of a mode in LayerBlocks (abi.h kBlockModes: (FIRST ? 1 : 0) + 2 (MIDDLE 0, LAST 1, LAST_TAIL 2))
unsigned mode_slot(unsigned mode)
{
    return ((mode & kern::FIRST) ? 1u : 0u) + 2u*((mode & kern::LAST) ? 1u : (mode & kern::LAST_TAIL) ? 2u : 0u);
}

// the panels a blocked P2 layer needs: one-hot v0..3, merged 1..3 (layer 0: 2..3), L rows each
void check_p2_panels(const AmortizedScheme::P2Layer& key, bool first, size_t L, const char* who)
{
    const size_t k1 = key.k0_derived ? 3 : 4, km = first ? 2 : 3;
    if( !key.has_panels() || key.onehot_p.keys()!=k1 || key.merged_p.keys()!=km || key.onehot_p.D()!=L || key.merged_p.D()!=L ) {
        throw std::logic_error(std::string(who) + ": the ring's MAC plan runs this layer blocked, but its keys are not packed as "
                               "panels of " + std::to_string(k1) + " one-hot and " + std::to_string(km) + " merged keys of "
                               + std::to_string(L) + " rows (AmortizedScheme::pack_p2_layer)");
    }
}

// the K_0 form and the Poly keys of a layer the reference body runs
void check_p2_key(const AmortizedScheme::P2Layer& key, const char* who)
{
    if( !key.poly_released && key.k0_derived!=key.onehot[0].empty() ) {
        throw std::logic_error(std::string(who) + ": P2Layer::k0_derived does not match its keys (K_0 "
                               + (key.onehot[0].empty() ? "not stored" : "stored") + ")");
    }
}

void check_p2_poly(const AmortizedScheme::P2Layer& key, const char* who)
{
    if( key.poly_released ) {
        throw std::runtime_error(std::string(who) + ": the reference body needs the layer's Poly keys, which were released after "
                                 "packing (the plan ran every P2 layer type blocked at key generation; call "
                                 "set_keep_poly_keys(true) before it)");
    }
}

}  // namespace

AmortizedScheme::LayerBlocks AmortizedScheme::p2_blocks(const kern::MacStep& st, bool first, bool derived, size_t L)
{
    LayerBlocks lb;
    lb.st = &st;
    for( unsigned mi=0; mi<kern::kBlockModes; mi++ ) {
        const unsigned mode = ((mi & 1u) ? kern::FIRST : 0u) | ((mi >> 1)==0 ? kern::MIDDLE : (mi >> 1)==1 ? kern::LAST : kern::LAST_TAIL);
        if( first ) lb.split[mi] = kern::split_fn(*st.set, 4, kern::KeyAccess::PanelU32, derived, mode, L);
        else        lb.scatter[mi] = kern::scatter_fn(*st.set, 4, kern::KeyAccess::PanelU32, derived, mode, L);
    }
    return lb;
}

// First layer (split blocks): per block, the S sources' digit rows and monomial pairs, then one call
template <size_t K>
void AmortizedScheme::p2_first_blocks(const AccRing& ring_Q, BootContext& ctx, ThreadWs& w, uint64_t* acc, const Poly& scaled,
                                      const P2Layer& key, const par::Piece& pc, const LayerBlocks& lb)
{
    static_assert(K==4, "the split blocks of R4-2b: K = 4 one-hot keys (K = 8: Stack A)");
    constexpr size_t S = BlkRows::kS, U = K/2, U1 = U-1;
    PROF_CAT(prof::CAT_SIGN);
    const helper::Gadget& g = *ring_Q.g;
    const NttTables& tab = *ring_Q.tab;
    const kern::MacStep& st = *lb.st;
    const uint64_t Qr = ring_Q.Q;   // the profile's counts (by modulus)
    (void)Qr;
    const size_t L = g.L;
    const size_t i0 = pc.i0, i1 = pc.i1;
    uint64_t* head[U1];    // output i0 (unreduced, FIRST): own row if whole, else the seam row
    uint64_t* tail[U1];    // split piece: the carry-out of its last block, or (the class's last piece) the wrapped terms
    uint64_t* hout[U1];    // a whole class's LAST block completes output 0 into acc row 0
    uint64_t* carry[U1];
    uint64_t* row0[U1];    // the copy of the wrapped source's row 0
    for( size_t u=0; u<U1; u++ ) {
        head[u]  = pc.whole ? BlkRows::row(w, BlkRows::head(u)) : seam_row(ctx, pc, U1, false, u);
        tail[u]  = pc.whole ? nullptr : seam_row(ctx, pc, U1, true, u);
        hout[u]  = acc + u*N;
        carry[u] = BlkRows::row(w, BlkRows::carry(u));
        row0[u]  = BlkRows::row(w, BlkRows::row0(u));
    }
    const uint64_t* a[S*helper::kMaxTerms];
    const uint64_t* mps[S];
    const uint64_t* mns[S];
    uint64_t* outs[S];
    kern::SplitArgs A{};
    A.a = a; A.panel = key.onehot_p.data(); A.merged = key.merged_p.data(); A.mono_pos = mps; A.mono_neg = mns;
    A.row0 = row0; A.outs = outs; A.carry_in = carry; A.head = head; A.head_out = hout; A.tail = tail;
    A.D = static_cast<uint32_t>(L);
    const size_t nb = (i1 - i0)/S;
    for( size_t b=0; b<nb; b++ ) {
        const size_t j0 = i0 + b*S;
        for( size_t s=0; s<S; s++ ) {
            uint64_t* src = acc + (j0 + s)*N;
#ifdef ENABLE_PROFILE
            ++ep_count; ++ep_count_sign;   // P2: one shared decomposition = one "external product"
#endif
            uint64_t* dig = BlkRows::dig(w, s);
            decompose_ring(ring_Q, w, src, dig, st.fwd);
            mac_operands(src, g, dig, a + s*L);
            outs[s] = src;
            uint64_t* mp = BlkRows::row(w, BlkRows::mono(2*s));
            uint64_t* mn = BlkRows::row(w, BlkRows::mono(2*s + 1));
            {
                PROF_SEG(prof::SEG_MOVE);
                tab.monomial_pair(mp, mn, scaled[j0 + s]);
            }
            mps[s] = mp;
            mns[s] = mn;
        }
        const unsigned mode = piece_block_mode(b, nb, pc, n);
        A.carry_out = (b+1==nb && i1<n) ? tail : carry;   // a piece that ends inside the class: its carry-out is its tail
        PROF_SEG(prof::SEG_MAC);
#ifdef ENABLE_PROFILE
        // the reference body's count per source: (K or K-1) L key products, K monomial products, and for a source whose
        // offsets wrap (s + U-1 >= n) the merged products of the wrapped offsets
        for( size_t s=0; s<S; s++ ) {
            const size_t i = j0 + s;
            const size_t u_wrap = (i + U1>=n) ? n - i : U;
            PROF_COUNT_MAC(Qr, (key.k0_derived ? K-1 : K)*L + K + (u_wrap<U ? (K - 2*u_wrap)*L : 0));
        }
#endif
        lb.split[mode_slot(mode)](&A, &ring_Q.mac->red);
    }
}

// Middle layer m >= 1 (scatter blocks): per block, the S sources' digit rows, then one call
template <size_t K>
void AmortizedScheme::p2_mid_blocks(const AccRing& ring_Q, BootContext& ctx, ThreadWs& w, uint64_t* acc, size_t layer, const P2Layer& key,
                                    const par::Piece& pc, const LayerBlocks& lb)
{
    static_assert(K==4, "the scatter blocks of R4-2b: K = 4 one-hot keys (K = 8: Stack A)");
    constexpr size_t S = BlkRows::kS, K1 = K-1;
    PROF_CAT(prof::CAT_CMUX);
    const helper::Gadget& g = *ring_Q.g;
    const kern::MacStep& st = *lb.st;
    const uint64_t Qr = ring_Q.Q;   // the profile's counts (by modulus)
    (void)Qr;
    const size_t L = g.L;
    const size_t wd = size_t(1) << (2*layer-1);
    const size_t M = n / wd;   // sources per residue class
    const size_t r = pc.r, i0 = pc.i0, i1 = pc.i1;
    uint64_t* head[K1];    // outputs i0 .. i0+K-2 (unreduced, FIRST): own rows if whole, else the seam rows
    uint64_t* tail[K1];    // split piece: the carry-out of its last block, or (the class's last piece) the wrapped terms
    uint64_t* hout[K1];    // a whole class's LAST block completes outputs 0 .. K-2 into the class's rows
    uint64_t* carry[K1];
    uint64_t* row0[K1];    // copies of the wrapped sources' row 0
    for( size_t u=0; u<K1; u++ ) {
        head[u]  = pc.whole ? BlkRows::row(w, BlkRows::head(u)) : seam_row(ctx, pc, K1, false, u);
        tail[u]  = pc.whole ? nullptr : seam_row(ctx, pc, K1, true, u);
        hout[u]  = acc + (r + u*wd)*N;
        carry[u] = BlkRows::row(w, BlkRows::carry(u));
        row0[u]  = BlkRows::row(w, BlkRows::row0(u));
    }
    const uint64_t* a[S*helper::kMaxTerms];
    uint64_t* outs[S];
    kern::ScatterArgs A{};
    A.a = a; A.panel = key.onehot_p.data(); A.merged = key.merged_p.data(); A.row0 = row0; A.outs = outs;
    A.carry_in = carry; A.head = head; A.head_out = hout; A.tail = tail; A.kc = st.kc;
    A.D = static_cast<uint32_t>(L);
    const size_t nb = (i1 - i0)/S;
    for( size_t b=0; b<nb; b++ ) {
        const size_t j0 = i0 + b*S;
        for( size_t s=0; s<S; s++ ) {
            uint64_t* src = acc + (r + (j0 + s)*wd)*N;
#ifdef ENABLE_PROFILE
            ++ep_count; ++ep_count_mpmul;
#endif
            uint64_t* dig = BlkRows::dig(w, s);
            decompose_ring(ring_Q, w, src, dig, st.fwd);
            mac_operands(src, g, dig, a + s*L);
            outs[s] = src;
        }
        const unsigned mode = piece_block_mode(b, nb, pc, M);
        A.carry_out = (b+1==nb && i1<M) ? tail : carry;   // a piece that ends inside the class: its carry-out is its tail
        PROF_SEG(prof::SEG_MAC);
#ifdef ENABLE_PROFILE
        // the reference body's count per source: K L (stored); (K-1) L for P_1..P_{K-1} plus L per wrapped pair (derived)
        for( size_t s=0; s<S; s++ ) {
            const size_t i = j0 + s;
            size_t macs = key.k0_derived ? (K-1)*L : K*L;
            if( key.k0_derived ) for( size_t v=0; v<K; v++ ) if( i + v>=M ) macs += L;
            PROF_COUNT_MAC(Qr, macs);
        }
#endif
        lb.scatter[mode_slot(mode)](&A, &ring_Q.mac->red);
    }
}

// First layer: sign and the lowest gap bit, outputs t <- sources t (v0=0) and t-1 (v0=1).
void AmortizedScheme::p2_layer0(const AccRing& ring, BootContext& ctx, uint64_t* acc, const Poly& scaled, const P2Layer& key)
{
    constexpr size_t K = 4;
    check_ring(ring, "p2_layer0");
    check_p2_key(key, "p2_layer0");
    constexpr size_t R = K/2 - 1;   // seam rows: U-1
    // R4-2b: the split blocks where the ring's MAC plan runs this layer type blocked (it checked their bounds)
    if( const kern::MacStep* st = ring.blocked(kern::MacPlan::p2(true, key.k0_derived), ring.g->L) ) {
        check_p2_panels(key, true, ring.g->L, "p2_layer0");
        const LayerBlocks lb = p2_blocks(*st, true, key.k0_derived, ring.g->L);
        prepare_p2_ws(ctx, K, *ring.g, true);
        const par::LayerPlan& plan = p2_plan0(ctx);
        run_layer(ring, ctx, acc, plan, R, false,
                  [&](ThreadWs& w, const par::Piece& pc) { p2_first_blocks<K>(ring, ctx, w, acc, scaled, key, pc, lb); });
        return;
    }
    check_p2_poly(key, "p2_layer0");
    // R4-2: an output sums K products of reduced values: K (Q-1)^2 < 2^62 (fails from Q = 2^30 on)
    const std::string why = kern::ref_refusal(ring.ref, kern::RefStage::P2_LAYER0);
    if( !why.empty() ) throw std::runtime_error("p2_layer0: " + why);
    prepare_p2_ws(ctx, K, *ring.g);
    const par::LayerPlan& plan = p2_plan0(ctx);
    run_layer(ring, ctx, acc, plan, R, false, [&](ThreadWs& w, const par::Piece& pc) { p2_first_piece<K>(ring, ctx, w, acc, scaled, key, pc); });
}

// 2-bit layer m >= 1: output t selects c_{t - v w}, w = 2^(2m-1), v = 2 gap bits.
void AmortizedScheme::p2_layer2(const AccRing& ring, BootContext& ctx, uint64_t* acc, size_t layer, const P2Layer& key)
{
    constexpr size_t K = 4;
    if( layer==0 || 2*layer-1>=static_cast<size_t>(std::bit_width(n)) ) throw std::runtime_error("p2_layer2: invalid layer");
    const size_t w = size_t(1) << (2*layer-1);
    const size_t M = n / w;   // sources per residue class
    if( M<K ) throw std::runtime_error("p2_layer2: invalid layer");
    check_ring(ring, "p2_layer2");
    check_p2_key(key, "p2_layer2");
    const bool k0_derived = key.k0_derived;
    constexpr size_t R = K-1;   // seam rows
    // R4-2b: the scatter blocks where the ring's MAC plan runs this layer type blocked: its bounds hold for every sum,
    // the seam rows' too (head + tail < 2^62), so p2_fixup adds them without reducing them first
    if( const kern::MacStep* st = ring.blocked(kern::MacPlan::p2(false, k0_derived), ring.g->L) ) {
        check_p2_panels(key, false, ring.g->L, "p2_layer2");
        const LayerBlocks lb = p2_blocks(*st, false, k0_derived, ring.g->L);
        prepare_p2_ws(ctx, K, *ring.g, true);
        const par::LayerPlan& plan = p2_plan2(ctx, layer);
        run_layer(ring, ctx, acc, plan, R, false,
                  [&](ThreadWs& tw, const par::Piece& pc) { p2_mid_blocks<K>(ring, ctx, tw, acc, layer, key, pc, lb); });
        return;
    }
    check_p2_poly(key, "p2_layer2");
    // R4-2 (design_presets 3.5 items 2, 3; replaces 40678cc's refusal of a derived K_0 for Q >= 2^26 or
    // L > 15): the ring's plan picks the in-place reductions and the reduced derivation; the layer is
    // refused only where not even one source's L products fit before a reduction
    const std::string why = kern::ref_refusal(ring.ref, k0_derived ? kern::RefStage::P2_MIDDLE_DERIVED : kern::RefStage::P2_MIDDLE_STORED);
    if( !why.empty() ) throw std::runtime_error("p2_layer2: " + why);
    prepare_p2_ws(ctx, K, *ring.g);
    const par::LayerPlan& plan = p2_plan2(ctx, layer);
    run_layer(ring, ctx, acc, plan, R, ring.ref.in_place(k0_derived, K),
              [&](ThreadWs& tw, const par::Piece& pc) { p2_mid_piece<K>(ring, ctx, tw, acc, layer, key, pc); });
}

// R4-5: acc (and buf, for an odd last layer) are the context's, allocated once; the rows are set from
// the test vectors here, and buf is written in full by the 1-bit layer before it is read.
Poly AmortizedScheme::bootstrapping_p2(BootContext& ctx, Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset)
{
    if( !has_p2_keys() ) throw std::runtime_error("P2 keys missing: call gen_bs_key_p2()");
    // ksk_aut is used only by an odd last 1-bit layer; the merged keys replace it everywhere else
    if( p2_has_last() && ksk_aut.size()!=l_aut ) throw std::runtime_error("ksk_aut missing: call gen_automorphism_ks_key()");
    prepare_ntt_keys();   // folds ksk_aut if present; P2 keys are folded when generated

    Poly scaled = scale_to_exponent(bs_input(ct));

    prepare_arrays(ctx, p2_has_last());
    uint64_t* acc = ctx.acc.data();
    uint64_t* buf = ctx.buf.data();
    init_arrays(ctx, tv_ntt, tv_wrap_ntt);

    const size_t a = p2_layers2();
    for( size_t k=0; k<hamming; k++ ) {
        p2_layer0(ctx, acc, scaled, p2_layers[k][0]);
        for( size_t m=1; m<a; m++ ) p2_layer2(ctx, acc, m, p2_layers[k][m]);
        if( p2_has_last() ) {
            cmux_layer_ntt(ctx, acc, buf, size_t(1) << (l_pos-1), p2_last[k], ksk_aut);
            std::swap(acc, buf);
        }
    }
    return finalize_ntt(ctx, acc, offset);
}

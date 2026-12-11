#include <cstring>
#include <type_traits>
#include "NTRU.h"
#include "NoiseModel.h"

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
//
//   R4-3 (Stack A, spec S4 3.B-3.G; design_stacka 3): the layers follow a
//   schedule (include/Schedule.h): the first layer (2 bits, K = 4), middle
//   layers of k = 2 or 3 bits (K = 2^k one-hot keys, K - 1 merged keys) at
//   their shift w = 2^b, and an optional 1-bit CMux tail, each with its own
//   gadget: exact (folded keys, operand rows the source and digits 1..L-1)
//   or approximate (APPROX_ACC: the L kept digit rows, keys not folded). The
//   bodies take the operand rows from mac_operands and K as a template
//   argument (4 or 8); today's layout (2,2,...[,1] with gadget_Q) runs the
//   same calls as before.
//---------------------------------------------------------------------------

size_t AmortizedScheme::p2_digit(size_t layer, size_t gap, size_t sign_bit)
{
    if( layer==0 ) return sign_bit + 2*(gap & 1);
    return ((gap >> (2*layer-1)) & 1) + 2*((gap >> (2*layer)) & 1);
}

std::vector<Poly> AmortizedScheme::encrypt_onehot(bool bit, uint64_t delta)
{
    return encrypt_onehot(bit, delta, gadget_Q);
}

// R4-3: EncV([bit]) with the rows of the gadget g (encryptVec: one noise draw per row, none with noise = false)
std::vector<Poly> AmortizedScheme::encrypt_onehot(bool bit, uint64_t delta, const helper::Gadget& g, bool noise)
{
    Poly m(N, Q);
    m[0] = bit ? 1 : 0;
    std::vector<Poly> key = encryptVec(m, delta, g, noise);
    for( auto& p : key ) { p.mark_ntt_only(); p.release_coeff(); }
    return key;
}

std::vector<Poly> AmortizedScheme::encrypt_merged(bool bit)
{
    return encrypt_merged(bit, gadget_Q);
}

// K'_j = (e_j + g_j * bit * f_Q(X^-1)) * f_Q^-1: ksk_aut with the gadget g (R4-3: g.rows() rows of values g.mat[j]; with
// gadget_Q the rows and draws of before), message multiplied by bit. noise = false (TEST builds only, as encryptVec):
// e_j = 0 and no draw.
std::vector<Poly> AmortizedScheme::encrypt_merged(bool bit, const helper::Gadget& g, bool noise)
{
#if !defined(RUN_TESTS)
    if( !noise ) {
        throw std::logic_error("encrypt_merged: noiseless keys are for SELECTED_FUNC=TEST only (a row without noise is g_j m "
                               "f_Q(X^-1) / f_Q in the clear)");
    }
#endif
    const Poly f_conj = helper::automorphism(f_acc, -1);
    const size_t R = g.rows();
    std::vector<Poly> key = create_poly_vector(R, N, Q);

    Poly r(N, Q);
    auto engine = engine_Q.get();
    const uint64_t* finv_ntt = finv_acc.get_ntt_data(engine);

    for( size_t j=0; j<R; j++ ) {
        if( noise ) {
            generate_acc_noise(r, acc_noise_);
        } else {
            uint64_t* rp = r.data();
            std::fill(rp, rp + N, uint64_t(0));
        }
        if( bit ) {
            const uint64_t gj = g.mat[j] % Q;
            uint64_t* rp = r.data();
            for( size_t i=0; i<N; i++ ) {
                uint64_t v = rp[i] + mul_mod_u64(gj, f_conj[i], Q);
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

// R4-3: the noise units of a 2-bit layer (include/NoiseModel.h: 2^k one-hot keys, 6 for a derived K_0)
double AmortizedScheme::p2_layer_noise_units()
{
#ifdef P2_DERIVE_K0
    return noise::layer_units(2, true);    // K_0 = g - K_1 - K_2 - K_3 carries three noises: 6
#else
    return noise::layer_units(2, false);   // 4
#endif
}

// today's layout: layer `layer` of 2 bits (first: sign and gap bit 0; m >= 1: gap bits 2m-1, 2m at w = 2^(2m-1)) with
// gadget_Q, K_0 derived in P2_DERIVE_K0 builds: exactly the keys (and RNG draws) of before
AmortizedScheme::P2Layer AmortizedScheme::make_p2_layer(size_t layer, size_t digit, uint64_t delta)
{
    p2::LayerShape s;   // k = 2, K = 4
    s.first = (layer==0);
    s.bit_offset = layer==0 ? 0 : static_cast<uint32_t>(2*layer-1);
    return make_p2_layer(s, gadget_Q, digit, delta, sched_k0_derived(s, gadget_Q));
}

// R4-3 (spec S4 3.C), the general form. With K_0 derived it is not stored: K_0 = g - K_1 - K_2 - K_3 (the one-hot keys
// sum to the noiseless encryption g of 1), so <g^-1(c), K_0> = c - P_1 - P_2 - P_3 is derived where it is used: that
// needs <g^-1(c), g> = c (an exact gadget; an approximate one gives c - eps) and is written for K = 4 only.
AmortizedScheme::P2Layer AmortizedScheme::make_p2_layer(const p2::LayerShape& s, const helper::Gadget& g, size_t digit, uint64_t delta,
                                                        bool derived, bool noise)
{
    const size_t K = s.K;
    if( s.tail || (K!=4 && K!=8) || K!=(size_t(1) << s.k) || (s.first && K!=4) ) {
        throw std::invalid_argument(helper::str_cat({ "make_p2_layer: a one-hot layer has K = 2^k = 4 or 8 keys (the first layer 4), got k = ",
                                                      std::to_string(s.k), ", K = ", std::to_string(K),
                                                      s.tail ? " (the 1-bit tail is a CMux layer)" : "" }));
    }
    if( digit>=K ) {
        throw std::invalid_argument(helper::str_cat({ "make_p2_layer: digit ", std::to_string(digit), " of a layer of K = ", std::to_string(K),
                                                      " keys" }));
    }
    helper::gadget_decompose_raw_check(g);   // exact, or approximate as init_gadget_widths builds it
    const bool exact = g.kind==helper::Gadget::EXACT && g.drop==0;
    if( derived && (K!=4 || !exact) ) {
        throw std::invalid_argument(helper::str_cat({ "make_p2_layer: a derived K_0 needs K = 4 one-hot keys and an exact gadget (K_0 = g - "
                                                      "K_1 - K_2 - K_3 needs <g^-1(c), g> = c, which an approximate gadget does not give; "
                                                      "design_stacka 2.4), got K = ", std::to_string(K), " and ", helper::gadget_name(g) }));
    }
    if( g.rows()==0 || g.rows()+1>helper::kMaxTerms ) {
        throw std::invalid_argument(helper::str_cat({ "make_p2_layer: ", helper::gadget_name(g), " has ", std::to_string(g.rows()),
                                                      " rows (1..15)" }));
    }
    P2Layer key;
    key.K = static_cast<uint32_t>(K);
    key.sched_layer = UINT32_MAX;
    for( size_t v=(derived ? 1 : 0); v<K; v++ ) key.onehot[v] = encrypt_onehot(v==digit, delta, g, noise);
    // only candidates with v*w >= 1 can wrap (first layer: offset v/2 >= 1, i.e. digits 2..K-1)
    for( size_t v=(s.first ? 2 : 1); v<K; v++ ) key.merged[v] = encrypt_merged(v==digit, g, noise);

    // P0-A folding for an exact gadget; an approximate gadget's keys stay as they are (every operand row is a digit row)
    if( exact ) {
        for( size_t v=0; v<K; v++ ) {
            if( !key.onehot[v].empty() ) fold_key(key.onehot[v], g, Q, true);
            if( !key.merged[v].empty() ) fold_key(key.merged[v], g, Q, true);
        }
    }
    // R4-2b: the K_0 form, explicit (released Poly keys are empty too), and the u32 panels the blocks read, packed where the
    // plan runs such a layer blocked (design_kernels 5.3; R4-3: p2_blocked_rule): an exact gadget's keys after folding, an
    // approximate gadget's right after encryption (they are not folded); R4-3b: the panels of the layer's shape (K keys)
    key.k0_derived = derived;
    if( p2_blocked_rule(&kplan.mac, s, g, derived) ) pack_p2_layer(key, s, Q);
    return key;
}

// the schedule form: layer m of the schedule (the shape compared field by field), its gadget, the build's K_0 form
AmortizedScheme::P2Layer AmortizedScheme::make_p2_layer(const p2::LayerShape& s, size_t digit, uint64_t delta, bool noise)
{
    size_t m = 0;
    while( m<sched_.layers.size() ) {
        const p2::LayerShape& l = sched_.layers[m];
        if( l.k==s.k && l.K==s.K && l.bit_offset==s.bit_offset && l.gadget==s.gadget && l.first==s.first && l.tail==s.tail ) break;
        m++;
    }
    if( m==sched_.layers.size() || s.tail ) {
        throw std::invalid_argument(helper::str_cat({ "make_p2_layer: the shape (k = ", std::to_string(s.k), ", gap bits from ",
                                                      std::to_string(s.bit_offset), ") is not a one-hot layer of the scheme's schedule" }));
    }
    const helper::Gadget& g = sched_.gadgets.at(s.gadget);
    P2Layer key = make_p2_layer(s, g, digit, delta, sched_k0_derived(s, g), noise);
    key.sched_layer = static_cast<uint32_t>(m);
    return key;
}

// R4-2b: the panels of a layer from its Poly keys (folded for an exact gadget): one-hot v0..K-1 (v0 = 1 with K_0 derived),
// merged 2..K-1 (the first layer) or 1..K-1, L rows each; KeyPanel::pack checks every word < mod before it stores any.
// R4-3b: K = s.K one-hot keys (4 or 8), every key's rows checked against L (the rows of key v0)
void AmortizedScheme::pack_p2_layer(P2Layer& key, const p2::LayerShape& s, uint64_t mod)
{
    if( key.poly_released ) throw std::runtime_error("pack_p2_layer: the layer's Poly keys were released (only its panels remain)");
    const size_t K = s.K;
    if( s.tail || (K!=4 && K!=8) || (s.first && K!=4) || key.K!=K ) {
        throw std::logic_error("pack_p2_layer: keys of K = " + std::to_string(key.K) + " for a layer of K = " + std::to_string(K)
                               + (s.tail ? " (the 1-bit tail has no panels)" : "") + " (one-hot layers have K = 4 or 8, the first K = 4)");
    }
    const size_t v0 = key.k0_derived ? 1 : 0, vm = s.first ? 2 : 1;
    if( key.k0_derived!=key.onehot[0].empty() ) throw std::logic_error("pack_p2_layer: P2Layer::k0_derived does not match its keys");
    const size_t L = key.onehot[v0].size();
    std::vector<const uint64_t*> r1, rm;
    for( size_t v=v0; v<K; v++ ) {
        if( key.onehot[v].size()!=L || L==0 ) throw std::runtime_error("pack_p2_layer: one-hot key " + std::to_string(v) + " has "
                                                                     + std::to_string(key.onehot[v].size()) + " rows, expected " + std::to_string(L));
        for( size_t d=0; d<L; d++ ) r1.push_back(static_cast<const Poly&>(key.onehot[v][d]).get_ntt_data());
    }
    for( size_t v=vm; v<K; v++ ) {
        if( key.merged[v].size()!=L ) throw std::runtime_error("pack_p2_layer: merged key " + std::to_string(v) + " has "
                                                             + std::to_string(key.merged[v].size()) + " rows, expected " + std::to_string(L));
        for( size_t d=0; d<L; d++ ) rm.push_back(static_cast<const Poly&>(key.merged[v][d]).get_ntt_data());
    }
    key.onehot_p.pack(r1.data(), K - v0, L, mod);
    key.merged_p.pack(rm.data(), K - vm, L, mod);
}

// today's layout: 2-bit layer `layer` (0 = the first), K = 4 (S3b's form; its callers pack today's layers)
void AmortizedScheme::pack_p2_layer(P2Layer& key, size_t layer, uint64_t mod)
{
    if( key.K!=4 ) {
        throw std::logic_error("pack_p2_layer(key, layer, mod): today's 2-bit layers have K = 4 keys, got K = " + std::to_string(key.K)
                               + " (pack a layer of another shape with pack_p2_layer(key, shape, mod))");
    }
    p2::LayerShape s;   // k = 2, K = 4
    s.first = (layer==0);
    s.bit_offset = layer==0 ? 0 : static_cast<uint32_t>(2*layer-1);
    pack_p2_layer(key, s, mod);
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

    // R4-3: the layers of the schedule (today's layout unless set_p2_schedule() set another)
    const p2::Schedule& S = sched_;
    const size_t a = S.onehot_layers();
#ifdef P2_DERIVE_K0
    const bool derived_build = true;
    const char* derived_note = " (K_0 not stored: derived as c - P_1 - P_2 - P_3)";
#else
    const bool derived_build = false;
    const char* derived_note = "";
#endif
    if( S.is_default ) {
        printf("P2 keys: h=%lu, %zu two-bit layers%s, %zu EncV per key coefficient%s\n", hamming, a,
               p2_has_last() ? " + one 1-bit layer" : "", p2_encv_per_coeff(), derived_note);
    } else {
        printf("P2 keys: h=%lu, schedule %s, %zu EncV / %zu rows per key coefficient%s\n", hamming, S.text.c_str(),
               S.encv_per_coeff(derived_build), S.rows_per_coeff(derived_build), derived_note);
    }

    p2_layers.assign(hamming, std::vector<P2Layer>(a));
    p2_last.assign(hamming, std::vector<Poly>());

    // R4-2b: a layer that runs blocked (with panels) has its Poly keys released right after it is packed (so the peak
    // memory falls with the BSK), unless keep_poly_keys is set (tests); a layer the reference body runs keeps them.
    // R4-3: decided per layer, with the dispatch's predicate (p2_blocked_rule): on every plan that blocks all P2 layer
    // types or none (every plan of the bitid matrix and of the TEST builds, recheck R12) the rule of before.
    for( size_t k=0; k<hamming; k++ ) {
        const size_t sign_bit = (sk[pos[k]]==1) ? 0 : 1;   // as bsk_sgn
        for( size_t m=0; m<a; m++ ) {
            const p2::LayerShape& s = S.layers[m];
            const helper::Gadget& g = S.gadgets[s.gadget];
            P2Layer& key = p2_layers[k][m];
            key = make_p2_layer(s, g, p2::digit(s, l_pos, gaps[k], sign_bit), delta, sched_k0_derived(s, g));
            key.sched_layer = static_cast<uint32_t>(m);
            if( !keep_poly_keys_ && p2_blocked_rule(&kplan.mac, s, g, key.k0_derived) ) {
                if( !key.has_panels() ) throw std::logic_error("gen_bs_key_p2: a layer to release has no panels");
                for( auto& v : key.onehot ) std::vector<Poly>().swap(v);
                for( auto& v : key.merged ) std::vector<Poly>().swap(v);
                key.poly_released = true;
            }
        }

        // the 1-bit tail: EncV(gap bit l_pos-1) with its layer's gadget (folded if exact), today's call last
        if( S.has_tail() ) {
            const p2::LayerShape& t = S.layers.back();
            const helper::Gadget& g = S.gadgets[t.gadget];
            p2_last[k] = encrypt_onehot(p2::digit(t, l_pos, gaps[k], sign_bit)==1, delta, g);
            if( g.kind==helper::Gadget::EXACT && !g.drop ) fold_key(p2_last[k], g, Q, true);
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
// rows, K ring rows, L rev rows, K product rows (3K - 1 + L). L: the digits of the ring's gadget g
// (R4-3: its operand rows g.rows(); K = 8, L = 4: 28 rows = 224 KiB).
// R4-2b: blocked: the blocks' rows instead (BlkRows: carry, head and row-0 rows, monomials, S x g.fwd() digit rows; R4-3b:
// a K = 8 layer's BlkRows8 in the same allocation)
void AmortizedScheme::prepare_p2_ws(BootContext& ctx, size_t K, const helper::Gadget& g, bool blocked) const
{
    prepare_ws(ctx, &g);
    if( blocked ) {
        prepare_blk(ctx, g.fwd(), K);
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
// layer happen before, in p2_layer (serial; R4-3: p2_layer0 / p2_layer2 are its wrappers).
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
    static_assert(K==4, "R4-3: the first layer has 2 bits, K = 4 (k_0 = 2; critique_feasibility 9 item 5)");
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
        // R4-3: exact gadget: the source and the digit rows 1..L-1 (folded keys); approximate: the L kept digit rows
        mac_operands(src, g, w.dig.data(), a);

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

// Middle layer (K one-hot keys) at shift wd (today's layer m: wd = 2^(2m-1); R4-3: any middle layer of a schedule,
// K = 4 or 8): output t of class r selects c_{t - v wd}, v the layer's digit; source i of the class feeds outputs
// i .. i+K-1. Output t >= K-1 is complete after source t and replaces it; the class's head outputs 0 .. K-2 also take
// the wrapped terms of the last K-1 sources (merged keys on the automorphism) and are complete after the class.
template <size_t K>
void AmortizedScheme::p2_mid_piece(const AccRing& ring_Q, BootContext& ctx, ThreadWs& w, uint64_t* acc, size_t wd, const P2Layer& key,
                                   const par::Piece& pc)
{
    static_assert(K>=4 && (K & (K-1))==0, "a middle layer has K = 2^k one-hot keys, k >= 2");
    static_assert(K<=std::tuple_size<decltype(P2Layer::onehot)>::value, "P2Layer holds fewer one-hot keys than K");
    static_assert(K==4 || K==8, "R4-3: middle layers of 2 or 3 bits (K = 16 is not written: critique_feasibility 9 item 5)");
    constexpr size_t K1 = K-1;   // head, tail and seam rows
    PROF_CAT(prof::CAT_CMUX);
    const helper::Gadget& g = *ring_Q.g;
    const helper::LazyReducer& red = ring_Q.red;
    const NttTables& tab = *ring_Q.tab;
    const uint64_t Qr = ring_Q.Q;   // the profile's counts (by modulus)
    (void)Qr;
    const size_t L = g.L;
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
        // R4-3: exact gadget: the source and the digit rows 1..L-1 (folded keys); approximate: the L kept digit rows
        mac_operands(src, g, w.dig.data(), a);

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

// The plan of a one-hot layer of shape s, with the seam rows of its split pieces sized. Serial: called before the
// layer's region. The first layer: one class of n sources (w = 1), K = 4, U-1 = 1 seam row of each kind; a middle
// layer at w = s.shift(): w classes of M = n/w sources, K-1 seam rows of each kind (3 for K = 4, 7 for K = 8). The
// alignment A = layer_align(kBlockS, K, M) = min(max(S, K), M) (R4-3: K = 8 gives A = min(8, M) whatever S).
const par::LayerPlan& AmortizedScheme::p2_plan(BootContext& ctx, const p2::LayerShape& s) const
{
    const size_t K = s.K, w = s.shift();
    const size_t R = s.first ? K/2 - 1 : K - 1;
    const par::LayerPlan& plan = ctx.plan(w, par::layer_align(kBlockS, K, n/w));
    if( plan.seams ) prepare_seams(ctx, plan.seams*2*R);
    return plan;
}

// R4-3: the plans of the schedule's one-hot layers, in schedule order (today's layout: the first layer, then the 2-bit
// layers m >= 1, as before)
std::vector<const par::LayerPlan*> AmortizedScheme::p2_plans(BootContext& ctx)
{
    std::vector<std::pair<size_t, size_t>> keys;   // (w, A) of every layer, as p2_plan makes them
    std::vector<const p2::LayerShape*> shapes;
    for( const p2::LayerShape& s : sched_.layers ) {
        if( s.tail ) continue;
        const size_t w = s.shift();
        keys.push_back({ w, par::layer_align(kBlockS, s.K, n/w) });
        shapes.push_back(&s);
    }
    // the plan cache is cleared when it reaches 64 plans: make room first, so that no plan made here
    // is dropped (deque references stay valid as long as the cache is not cleared)
    if( ctx.plans.size()+keys.size()>=64 ) ctx.plans.clear();
    for( const p2::LayerShape* s : shapes ) p2_plan(ctx, *s);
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
    // (R4-3b: a pointer into the blocks' rows must also end inside them: the K = 8 layout's sources reach further)
    const bool in_dig = dig_out==w.dig.data();
    const bool in_blk = !w.blk.empty() && dig_out>=w.blk.data() && dig_out<w.blk.data() + w.blk.size();
    const bool fits = in_dig ? w.dig.size()>=F*N
                    : in_blk ? w.blk_fwd>=F && static_cast<size_t>(dig_out - w.blk.data()) + F*N<=w.blk.size()
                    : dig_out!=nullptr;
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

// the panels a blocked P2 layer needs: one-hot v0..K-1, merged 1..K-1 (the first layer: 2..K-1), L rows each (R4-3b: K = 4 or 8)
void check_p2_panels(const AmortizedScheme::P2Layer& key, const p2::LayerShape& s, size_t L, const char* who)
{
    const size_t K = s.K, k1 = key.k0_derived ? K-1 : K, km = s.first ? K-2 : K-1;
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

// R4-3b: K (4 or 8) and the gadget's exactness passed to the lookups explicitly (their default is exact = true)
AmortizedScheme::LayerBlocks AmortizedScheme::p2_blocks(const kern::MacStep& st, bool first, size_t K, bool derived, bool exact, size_t L)
{
    LayerBlocks lb;
    lb.st = &st;
    for( unsigned mi=0; mi<kern::kBlockModes; mi++ ) {
        const unsigned mode = ((mi & 1u) ? kern::FIRST : 0u) | ((mi >> 1)==0 ? kern::MIDDLE : (mi >> 1)==1 ? kern::LAST : kern::LAST_TAIL);
        if( first ) lb.split[mi] = kern::split_fn(*st.set, K, kern::KeyAccess::PanelU32, derived, mode, L, exact);
        else        lb.scatter[mi] = kern::scatter_fn(*st.set, K, kern::KeyAccess::PanelU32, derived, mode, L, exact);
    }
    return lb;
}

// First layer (split blocks): per block, the S sources' digit rows and monomial pairs, then one call
template <size_t K>
void AmortizedScheme::p2_first_blocks(const AccRing& ring_Q, BootContext& ctx, ThreadWs& w, uint64_t* acc, const Poly& scaled,
                                      const P2Layer& key, const par::Piece& pc, const LayerBlocks& lb)
{
    static_assert(K==4, "the split blocks: K = 4 one-hot keys (the first layer has 2 bits: k_0 = 2, critique_feasibility 9 item 5)");
    constexpr size_t S = BlkRows::kS, U = K/2, U1 = U-1;
    PROF_CAT(prof::CAT_SIGN);
    const helper::Gadget& g = *ring_Q.g;
    const NttTables& tab = *ring_Q.tab;
    const kern::MacStep& st = *lb.st;
    const uint64_t Qr = ring_Q.Q;   // the profile's counts (by modulus)
    (void)Qr;
    const size_t L = g.L;
    // R4-3b: an approximate gadget (APPROX_ACC) has only digit rows: no source row to copy (abi.h: row0 unused)
    const bool exact = g.kind==helper::Gadget::EXACT && g.drop==0;
    const size_t i0 = pc.i0, i1 = pc.i1;
    uint64_t* head[U1];    // output i0 (unreduced, FIRST): own row if whole, else the seam row
    uint64_t* tail[U1];    // split piece: the carry-out of its last block, or (the class's last piece) the wrapped terms
    uint64_t* hout[U1];    // a whole class's LAST block completes output 0 into acc row 0
    uint64_t* carry[U1];
    uint64_t* row0[U1];    // the copy of the wrapped source's row 0 (exact gadgets)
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
    A.row0 = exact ? row0 : nullptr; A.outs = outs; A.carry_in = carry; A.head = head; A.head_out = hout; A.tail = tail;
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

// Middle layer at shift wd (scatter blocks; R4-3: any middle layer of a schedule, the wrapped sources of a class read
// lane-reversed whatever wd is): per block, the S sources' digit rows, then one call. R4-3b (Stack A): K = 4 (S = 4,
// BlkRows) or K = 8 (S = 8 >= K - 1, critique F5: BlkRows8, 7 carry / head / tail rows); an approximate gadget's operand rows
// are its L digit rows (mac_operands), with no row-0 copy (abi.h: row0 unused)
template <size_t K>
void AmortizedScheme::p2_mid_blocks(const AccRing& ring_Q, BootContext& ctx, ThreadWs& w, uint64_t* acc, size_t wd, const P2Layer& key,
                                    const par::Piece& pc, const LayerBlocks& lb)
{
    static_assert(K==4 || K==8, "the scatter blocks: K = 4 (2-bit layers) or 8 (Stack A's 3-bit layers) one-hot keys");
    using Rows = std::conditional_t<K==8, BlkRows8, BlkRows>;
    constexpr size_t S = Rows::kS, K1 = K-1;
    static_assert(S>=K1 && Rows::kR>=K1, "a block holds at least K-1 sources, and the layout K-1 carry, head and row-0 rows");
    PROF_CAT(prof::CAT_CMUX);
    const helper::Gadget& g = *ring_Q.g;
    const kern::MacStep& st = *lb.st;
    const uint64_t Qr = ring_Q.Q;   // the profile's counts (by modulus)
    (void)Qr;
    const size_t L = g.L;
    const bool exact = g.kind==helper::Gadget::EXACT && g.drop==0;
    const size_t M = n / wd;   // sources per residue class
    const size_t r = pc.r, i0 = pc.i0, i1 = pc.i1;
    uint64_t* head[K1];    // outputs i0 .. i0+K-2 (unreduced, FIRST): own rows if whole, else the seam rows
    uint64_t* tail[K1];    // split piece: the carry-out of its last block, or (the class's last piece) the wrapped terms
    uint64_t* hout[K1];    // a whole class's LAST block completes outputs 0 .. K-2 into the class's rows
    uint64_t* carry[K1];
    uint64_t* row0[K1];    // copies of the wrapped sources' row 0 (exact gadgets)
    for( size_t u=0; u<K1; u++ ) {
        head[u]  = pc.whole ? Rows::row(w, Rows::head(u)) : seam_row(ctx, pc, K1, false, u);
        tail[u]  = pc.whole ? nullptr : seam_row(ctx, pc, K1, true, u);
        hout[u]  = acc + (r + u*wd)*N;
        carry[u] = Rows::row(w, Rows::carry(u));
        row0[u]  = Rows::row(w, Rows::row0(u));
    }
    const uint64_t* a[S*helper::kMaxTerms];
    uint64_t* outs[S];
    kern::ScatterArgs A{};
    A.a = a; A.panel = key.onehot_p.data(); A.merged = key.merged_p.data(); A.row0 = exact ? row0 : nullptr; A.outs = outs;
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
            uint64_t* dig = Rows::dig(w, s);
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

// First layer: sign and the lowest gap bit, outputs t <- sources t (v0=0) and t-1 (v0=1). R4-3: today's first layer
// (k = 2, K = 4, shift 1) through p2_layer.
void AmortizedScheme::p2_layer0(const AccRing& ring, BootContext& ctx, uint64_t* acc, const Poly& scaled, const P2Layer& key)
{
    p2::LayerShape s;   // k = 2, K = 4, gap bit 0
    s.first = true;
    p2_layer(ring, ctx, acc, s, key, &scaled);
}

// 2-bit layer m >= 1: output t selects c_{t - v w}, w = 2^(2m-1), v = 2 gap bits. R4-3: today's layer m (k = 2, K = 4,
// gap bits 2m-1 and 2m) through p2_layer.
void AmortizedScheme::p2_layer2(const AccRing& ring, BootContext& ctx, uint64_t* acc, size_t layer, const P2Layer& key)
{
    if( layer==0 || 2*layer-1>=static_cast<size_t>(std::bit_width(n)) ) throw std::runtime_error("p2_layer2: invalid layer");
    p2::LayerShape s;   // k = 2, K = 4
    s.bit_offset = static_cast<uint32_t>(2*layer-1);
    p2_layer(ring, ctx, acc, s, key, nullptr);
}

// R4-3 (spec S4 3.D): one one-hot layer of any shape at a ring. The messages keep today's prefixes ("p2_layer0: " for
// the first layer, "p2_layer2: " for the others).
void AmortizedScheme::p2_layer(const AccRing& ring, BootContext& ctx, uint64_t* acc, const p2::LayerShape& s, const P2Layer& key,
                               const Poly* scaled)
{
    const char* who = s.first ? "p2_layer0" : "p2_layer2";
    const size_t K = s.K;
    // the shape: K = 2^k = 4 or 8 one-hot keys; the first layer K = 4 at gap bit 0 (shift 1); a middle layer at w = 2^b,
    // b >= 1, with M = n / w >= K sources per class; the 1-bit tail is a CMux layer (cmux_layer_ntt), not one of these
    const bool b_ok = s.first ? s.bit_offset==0 : (s.bit_offset>=1 && s.bit_offset<static_cast<uint32_t>(std::bit_width(n)));
    const size_t M = b_ok ? n / s.shift() : 0;
    if( s.tail || (K!=4 && K!=8) || K!=(size_t(1) << s.k) || (s.first && K!=4) || !b_ok || M<K ) {
        throw std::runtime_error(helper::str_cat({ who, ": invalid layer (k = ", std::to_string(s.k), ", K = ", std::to_string(K),
                                                   ", gap bits from ", std::to_string(s.bit_offset), s.first ? ", first" : "",
                                                   s.tail ? ", tail" : "", ": a one-hot layer has K = 2^k = 4 or 8 keys, the first K = 4 "
                                                   "at gap bit 0, a middle one M = n/w >= K sources per class)" }));
    }
    if( s.first && !scaled ) throw std::logic_error(helper::str_cat({ who, ": the first layer needs the scaled exponents" }));
    check_ring(ring, who);
    check_p2_key(key, who);
    const helper::Gadget& g = *ring.g;
    const size_t L = g.rows();
    const bool derived = key.k0_derived;
    if( key.K!=K ) {
        throw std::runtime_error(helper::str_cat({ who, ": the layer's keys have K = ", std::to_string(key.K), " one-hot keys, its shape K = ",
                                                   std::to_string(K) }));
    }
    if( derived && (K!=4 || g.kind!=helper::Gadget::EXACT || g.drop) ) {
        throw std::runtime_error(helper::str_cat({ who, ": a derived K_0 needs K = 4 one-hot keys and an exact gadget (<g^-1(c), g> = c; "
                                                   "design_stacka 2.4), got K = ", std::to_string(K), " and ", helper::gadget_name(g) }));
    }
    // the Poly keys of an unreleased layer: one-hot v0..K-1, merged (first: 2..K-1, else 1..K-1), L rows each (a released
    // layer has none: its panels' D is checked against L on the blocked path, and the reference path refuses it)
    if( !key.poly_released ) {
        const size_t v0 = derived ? 1 : 0, vm = s.first ? 2 : 1;
        for( size_t v=v0; v<K; v++ ) {
            if( key.onehot[v].size()!=L || (v>=vm && key.merged[v].size()!=L) ) {
                throw std::runtime_error(helper::str_cat({ who, ": key ", std::to_string(v), " has ", std::to_string(key.onehot[v].size()),
                                                           " one-hot and ", std::to_string(key.merged[v].size()), " merged rows; the ring's ",
                                                           helper::gadget_name(g), " has ", std::to_string(L), " rows" }));
            }
        }
    }
    const size_t w = s.shift();
    const size_t R = s.first ? K/2 - 1 : K - 1;   // seam rows: U-1 (first), K-1 (middle)
    // R4-2b: the blocks where the ring's MAC plan runs this layer blocked (R4-3: p2_blocked_rule; R4-3b: the step of the
    // layer's type, an exact K = 4 layer with L <= its D, or of the layer's shape: K = 8 layers and approximate gadgets too).
    // The plan checked their bounds for every sum, the seam rows' too: head + tail < 2^62, so p2_fixup adds them without
    // reducing them first
    if( const kern::MacStep* st = ring.p2_blocked(s, g, derived) ) {
        const bool exact = g.kind==helper::Gadget::EXACT && g.drop==0;
        // the step's bounds are for this layer: its K, its gadget's exactness (an approximate layer checked as exact could
        // take a lazier forward mode than its sums allow, critique F6 of the S4b review) and at least its L rows
        if( st->K!=K || st->exact!=exact || L<1 || L>st->D ) {
            throw std::logic_error(helper::str_cat({ who, ": the plan's step was checked for K = ", std::to_string(st->K), ", ",
                                                     st->exact ? "an exact" : "an approximate", " gadget, D <= ", std::to_string(st->D),
                                                     ", not this layer (K = ", std::to_string(K), ", ", helper::gadget_name(g), ")" }));
        }
        check_p2_panels(key, s, L, who);
        const LayerBlocks lb = p2_blocks(*st, s.first, K, derived, exact, L);
        prepare_p2_ws(ctx, K, g, true);
        if( K==8 ) {
            // rule R6: every thread's blocks' rows hold the K = 8 layout (BlkRows8: 21 fixed rows, 8 sources of g.fwd() digit
            // rows) before the region starts
            for( const ThreadWs& tw : ctx.ws ) {
                if( tw.blk_fwd<g.fwd() || tw.blk.size()<BlkRows8::words(tw.blk_fwd) ) {
                    throw std::logic_error(helper::str_cat({ who, ": a workspace's blocks' rows (", std::to_string(tw.blk.size()),
                                                             " words for ", std::to_string(tw.blk_fwd), " digit rows) do not hold a K = 8 "
                                                             "layer's (", std::to_string(BlkRows8::words(g.fwd())), " words)" }));
                }
            }
        }
        const par::LayerPlan& plan = p2_plan(ctx, s);
        if( s.first ) {
            run_layer(ring, ctx, acc, plan, R, false,
                      [&](ThreadWs& tw, const par::Piece& pc) { p2_first_blocks<4>(ring, ctx, tw, acc, *scaled, key, pc, lb); });
        } else if( K==4 ) {
            run_layer(ring, ctx, acc, plan, R, false,
                      [&](ThreadWs& tw, const par::Piece& pc) { p2_mid_blocks<4>(ring, ctx, tw, acc, w, key, pc, lb); });
        } else {
            run_layer(ring, ctx, acc, plan, R, false,
                      [&](ThreadWs& tw, const par::Piece& pc) { p2_mid_blocks<8>(ring, ctx, tw, acc, w, key, pc, lb); });
        }
        return;
    }
    check_p2_poly(key, who);
    // R4-2: layer 0: an output sums K products of reduced values: K (Q-1)^2 < 2^62 (fails from Q = 2^30 on); middle layers
    // (design_presets 3.5 items 2, 3; replaces 40678cc's refusal of a derived K_0 for Q >= 2^26 or L > 15): the ring's
    // plan picks the in-place reductions and the reduced derivation; the layer is refused only where not even one
    // source's L products fit before a reduction
    const std::string why = kern::ref_refusal(ring.ref, s.first ? kern::RefStage::P2_LAYER0
                                                        : derived ? kern::RefStage::P2_MIDDLE_DERIVED : kern::RefStage::P2_MIDDLE_STORED);
    if( !why.empty() ) throw std::runtime_error(helper::str_cat({ who, ": ", why }));
    prepare_p2_ws(ctx, K, g);
    const par::LayerPlan& plan = p2_plan(ctx, s);
    if( s.first ) {
        run_layer(ring, ctx, acc, plan, R, false, [&](ThreadWs& tw, const par::Piece& pc) { p2_first_piece<4>(ring, ctx, tw, acc, *scaled, key, pc); });
    } else if( K==4 ) {
        run_layer(ring, ctx, acc, plan, R, ring.ref.in_place(derived, 4),
                  [&](ThreadWs& tw, const par::Piece& pc) { p2_mid_piece<4>(ring, ctx, tw, acc, w, key, pc); });
    } else {
        // K = 8: the in-place reductions follow this body's K (critique F12(c): an output sums 8 contributions)
        run_layer(ring, ctx, acc, plan, R, ring.ref.in_place(derived, 8),
                  [&](ThreadWs& tw, const par::Piece& pc) { p2_mid_piece<8>(ring, ctx, tw, acc, w, key, pc); });
    }
}

// R4-5: acc (and buf, for a 1-bit tail) are the context's, allocated once; the rows are set from the test vectors
// here, and buf is written in full by the 1-bit layer before it is read. R4-3: the layers of the schedule, each at its
// ring (layer_ring: its gadget), the tail's CMux with ksk_aut (gadget_aut: critique F4).
const uint64_t* AmortizedScheme::blind_rotate_p2(BootContext& ctx, Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt)
{
    if( !has_p2_keys() ) throw std::runtime_error("P2 keys missing: call gen_bs_key_p2()");
    // ksk_aut is used only by the 1-bit tail; the merged keys replace it everywhere else
    const bool tail = p2_has_last();
    if( tail && ksk_aut.size()!=l_aut ) throw std::runtime_error("ksk_aut missing: call gen_automorphism_ks_key()");
    prepare_ntt_keys();   // folds ksk_aut if present; P2 keys are folded when generated (an approximate gadget's: never)

    Poly scaled = scale_to_exponent(bs_input(ct));

    prepare_arrays(ctx, tail);
    uint64_t* acc = ctx.acc.data();
    uint64_t* buf = ctx.buf.data();
    init_arrays(ctx, tv_ntt, tv_wrap_ntt);

    const size_t a = sched_.onehot_layers();
    for( size_t k=0; k<hamming; k++ ) {
        for( size_t m=0; m<a; m++ ) p2_layer(layer_ring(m), ctx, acc, sched_.layers[m], p2_layers[k][m], m==0 ? &scaled : nullptr);
        if( tail ) {
            const size_t t = sched_.layers.size() - 1;
            cmux_layer_ntt(layer_ring(t), ctx, acc, buf, sched_.layers[t].shift(), p2_last[k], ksk_aut);
            std::swap(acc, buf);
        }
    }
    return acc;
}

// keeps bootstrapping_lut's check (and its message)
const uint64_t* AmortizedScheme::blind_rotate_p2(BootContext& ctx, Poly& ct, const Lut& lut)
{
    if( lut.p!=msg_p || lut.tv_ntt.size()!=N ) {
        throw std::runtime_error("bootstrapping_lut: the LUT was made for another message modulus");
    }
    return blind_rotate_p2(ctx, ct, lut.tv_ntt.data(), lut.tv_wrap_ntt.data());
}

Poly AmortizedScheme::bootstrapping_p2(BootContext& ctx, Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset)
{
    const uint64_t* acc = blind_rotate_p2(ctx, ct, tv_ntt, tv_wrap_ntt);
    return finalize_ntt(ctx, acc, offset);
}

#include <iostream>
#include "NTRU.h"


//---------------------------
//   P1: key noise
//---------------------------

void generate_acc_noise(Poly& poly, const NoiseDist& dist)
{
    par::assert_serial("generate_acc_noise");   // R4-5, rule R4: no sampler inside a parallel region
    if( dist.kind==NoiseDist::TERNARY ) {
        generate_random_ternary(poly);
        return;
    }

    static std::mt19937_64 gen = make_seeded_rng();
    generate_acc_noise_with(poly, dist, gen);
}

// R4-4: the UNIFORM loop and the eta <= 32 CBD loop are the 29ddfcf code (same gen() calls in the same order);
// eta > 32 draws ceil(eta/32) words per coefficient (critique_correctness F10)
void generate_acc_noise_with(Poly& poly, const NoiseDist& dist, std::mt19937_64& gen)
{
    if( dist.kind==NoiseDist::TERNARY ) {
        throw std::runtime_error("generate_acc_noise_with: TERNARY has its own generator (generate_random_ternary); use "
                                 "generate_acc_noise");
    }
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
        if( eta<1 || eta>1024 ) throw std::runtime_error("CBD: eta must be in [1,1024]");
        if( eta<=32 ) {
            const uint64_t mask = (eta==32) ? 0xFFFFFFFFULL : ((1ULL<<eta)-1);
            for( size_t i=0; i<len; i++ ) {
                const uint64_t r = gen();
                const int64_t v = static_cast<int64_t>(std::popcount(r & mask)) - static_cast<int64_t>(std::popcount((r>>32) & mask));
                ptr[i] = (v<0) ? mod - static_cast<uint64_t>(-v) : static_cast<uint64_t>(v);
            }
        } else {
            // R4-4: W = ceil(eta/32) words per coefficient; words 0..W-2 give 32 pairs each, the last one
            // eta - 32(W-1) pairs (1..32), so exactly eta pairs in total and |v| <= eta
            const uint32_t W = (eta + 31)/32;
            const uint32_t last = eta - 32*(W-1);
            const uint64_t mask_last = (last==32) ? 0xFFFFFFFFULL : ((1ULL<<last)-1);
            for( size_t i=0; i<len; i++ ) {
                int64_t v = 0;
                for( uint32_t w=0; w<W; w++ ) {
                    const uint64_t mask = (w+1<W) ? 0xFFFFFFFFULL : mask_last;
                    const uint64_t r = gen();
                    v += static_cast<int64_t>(std::popcount(r & mask)) - static_cast<int64_t>(std::popcount((r>>32) & mask));
                }
                ptr[i] = (v<0) ? mod - static_cast<uint64_t>(-v) : static_cast<uint64_t>(v);
            }
        }
    } else {
        throw std::runtime_error("unknown noise distribution");
    }
}


//---------------------------
//   Sparse key: positions, gaps and the rejection rule
//---------------------------

std::vector<size_t> sparse_key_positions(const Poly& key)
{
    std::vector<size_t> pos;
    for( size_t i=key.size(); i-->0; ) {
        if( key[i]!=0 ) pos.push_back(i);
    }
    return pos;
}

std::vector<size_t> sparse_key_gaps(const std::vector<size_t>& positions)
{
    const size_t h = positions.size();
    std::vector<size_t> gaps(h);
    for( size_t i=0; i<h; i++ ) gaps[i] = (i+1==h) ? positions[i] : positions[i]-positions[i+1];
    return gaps;
}

bool sparse_key_accepted(const std::vector<size_t>& gaps, size_t R_pos)
{
    for( auto d : gaps ) if( d>=R_pos ) return false;
    return true;
}

double sparse_key_delta_bits(size_t n, size_t h, size_t R)
{
    if( h==0 ) return 0.0;
    if( h>n || R==0 ) return INFINITY;   // no key of this weight, or none accepted
    // F[s] 2^scale = the ways the first j gaps (each in [1, R-1]) sum to s; P = running sums of F; one more gap:
    // newF[0] = 0, newF[s] = P[s-1] for 1 <= s < r, newF[s] = P[s-1] - P[s-r] for s >= r (r = min(R, n))
    const size_t r = std::min(R, n);
    std::vector<double> F(n, 0.0), P(n, 0.0);
    F[0] = 1.0;
    int scale = 0;
    for( size_t j=1; j<h; j++ ) {
        double run = 0.0;
        for( size_t s=0; s<n; s++ ) { run += F[s]; P[s] = run; }
        double mx = 0.0;
        F[0] = 0.0;
        for( size_t s=1; s<n; s++ ) {
            F[s] = (s<r) ? P[s-1] : P[s-1] - P[s-r];
            mx = std::max(mx, F[s]);
        }
        if( !(mx>0.0) ) return INFINITY;   // the gaps do not fit in [0, n): count 0
        int e = 0;
        std::frexp(mx, &e);
        for( size_t s=0; s<n; s++ ) F[s] = std::ldexp(F[s], -e);
        scale += e;
    }
    // the last gap d_(h-1) = p_(h-1) in [0, R-1] with s + d <= n - 1: min(R, n - s) choices
    double count = 0.0;
    for( size_t s=0; s<n; s++ ) count += F[s]*static_cast<double>(std::min(R, n-s));
    if( !(count>0.0) ) return INFINITY;
    double log2_total = 0.0;   // log2 C(n, h)
    for( size_t i=0; i<h; i++ ) log2_total += std::log2(static_cast<double>(n-i)/static_cast<double>(h-i));
    return log2_total - (std::log2(count) + static_cast<double>(scale));
}


/* Basic Scheme */

NTRUScheme::NTRUScheme() : f(n, q), finv(n, q), evk(n, q), f_acc(N, Q), finv_acc(N, Q)
{
    acc_noise_ = acc_noise;   // R4-4: the build's noise (AmortizedScheme::set_acc_noise() may replace it)
    // P1: Q and q are parameters now; HEXL does not check them in release builds
    if( Q % (2*N)!=1 || !intel::hexl::IsPrime(Q) ) throw std::runtime_error("Q must be a prime = 1 mod 2N");
    if( q % (2*n)!=1 || !intel::hexl::IsPrime(q) ) throw std::runtime_error("q must be a prime = 1 mod 2n");
    // R4-4: the upper bound is the key's: 8 for the native scheme (its constructor), 2p^2 for the amortized one
    // (gen_sk_key(), once p is set)
    if( !(acc_noise_.variance()>0.0) ) {
        throw std::runtime_error("bsk/ksk_aut noise variance must be > 0");
    }

    Q_div_8 = (Q + 4) / 8;
    T = Poly(N, Q);
    for( size_t i=0; i<N/2; i++ ) T[i] = Q-Q_div_8;
    for( size_t i=N/2; i<N; i++ ) T[i] = Q_div_8;

    engine_q = std::make_unique<intel::hexl::NTT>(n, q);
    engine_Q = std::make_unique<intel::hexl::NTT>(N, Q);

    tmp_Q = Poly(N, Q);
    tmp_q = Poly(n, q);

    red_q = helper::LazyReducer(q);
    red_Q = helper::LazyReducer(Q);

    // R4-1: the external key switch runs at q unless AmortizedScheme::set_ks_modulus() raises it
    q_ks = q;
    engine_ks = engine_q.get();
    red_ks = red_q;

    prof::set_acc_modulus(Q);
}


//---------------------------
//   Generate Keys
//---------------------------

void NTRUScheme::gen_evk_key(uint64_t delta)
{
    Poly g(n, q);
    generate_random_ternary(g);
    g += delta;
    evk = poly_mul(g, finv, *engine_q, n, q);
}

// KSK_{i,j} = (e_ij + g_j f_Q[i]) f^-1 at the key-switch modulus m = q_ks: q, or in raised mode (R4-1)
// Q' with the gadget at Q' and F^-1 mod Q' (f holds the dense user key F with two keys). The noise
// e_ij is drawn as at q (same random words), so only the modulus of the stored values changes.
void NTRUScheme::gen_ks_key()
{
    const uint64_t m = q_ks;
    if( m>=(1ULL<<32) ) throw std::runtime_error("32-bit KSK storage needs a key-switch modulus < 2^32");
    if( ks_raised() && finv_ks_ntt.size()!=n ) {
        throw std::runtime_error("gen_ks_key: F^-1 mod Q' is missing (gen_sk_key() makes it after set_ks_modulus())");
    }
    ksk32.assign(static_cast<size_t>(N)*l_q*n, 0);
    std::vector<uint64_t> tmp(n);

    Poly r(n, m);
    auto engine = engine_ks;
    uint64_t* finv_ntt = ks_raised() ? finv_ks_ntt.data() : finv.get_ntt_data(engine);

    for( size_t i=0; i<N; i++ ) {
        int64_t  val   = (f_acc[i]>Q/2) ? static_cast<int64_t>(f_acc[i])-static_cast<int64_t>(Q) : static_cast<int64_t>(f_acc[i]);
        uint64_t val_q = (val<0) ? static_cast<uint64_t>(val+m) : static_cast<uint64_t>(val);

        for( size_t j=0; j<l_q; j++ ) {
            generate_random_ternary(r);
            uint64_t data = static_cast<uint64_t>((static_cast<unsigned __int128>(gadget_q.mat[j])*val_q) % m);
            data += r[0];
            r[0]  = (data>=m) ? (data-m) : data;

            uint64_t* r_ntt = r.get_ntt_data(engine);
            intel::hexl::EltwiseMultMod(tmp.data(), r_ntt, finv_ntt, n, m, 1);
            uint32_t* dst = ksk32.data() + (i*l_q + j)*n;
            for( size_t k=0; k<n; k++ ) dst[k] = static_cast<uint32_t>(tmp[k]);
        }
    }
}

void NTRUScheme::gen_gadget_matrix(uint64_t base_q, uint64_t base_Q, uint64_t drop_q, uint64_t drop_Q)
{
    gadget_q = helper::init_gadget(base_q, q_ks, drop_q);   // at the key-switch modulus (q here)
    l_q = gadget_q.L;

    gadget_Q = helper::init_gadget(base_Q, Q, drop_Q);
    l_Q = gadget_Q.L;
    printf("Gadget decomposition: (b_q,l_q,drop_q)=(%lu,%lu,%lu) (b_Q,l_Q,drop_Q)=(%lu,%lu,%lu)\n", base_q, l_q, drop_q, base_Q, l_Q, drop_Q);
}


//---------------------------
//   Basic
//---------------------------

Poly NTRUScheme::encrypt(Poly& data, uint64_t delta)
{
    Poly g(n, q);
    generate_random_ternary(g);
    g += delta*data;
    auto c = poly_mul(g, finv, *engine_q, n, q);
    return c;
}

Poly NTRUScheme::decrypt(Poly& ct, uint64_t delta)
{
    auto res = poly_mul(ct, f, *engine_q, n, q);
    for( size_t i=0; i<res.size(); i++ ) {
        res[i] = ((2*res[i] + q/2) / q ) % 2;
    }
    return res;
}

Poly NTRUScheme::decrypt_msg(Poly& ct, uint64_t p)
{
    auto res = poly_mul(ct, f, *engine_q, n, q);
    for( size_t i=0; i<res.size(); i++ ) {
        // round(2p phase / q) mod 2p
        const unsigned __int128 num = static_cast<unsigned __int128>(res[i])*(4*p) + q;
        res[i] = static_cast<uint64_t>(num / (2*q)) % (2*p);
    }
    return res;
}

Poly NTRUScheme::nand(Poly& a, Poly&b)
{
    assert(a.size()==b.size());
    auto res = (evk - a) - b;
    return res;
}


//---------------------------
//   Accumulator
//---------------------------

std::vector<Poly> NTRUScheme::encryptVec(Poly& data, uint64_t delta)
{
    return encryptVec(data, delta, gadget_Q);
}

// R4-3: the rows of the gadget g (a P2 schedule layer's; gadget_Q above: the same loop and draws as before). noise =
// false (TEST builds only, spec S4 3.O): e_j stays 0 and nothing is drawn.
std::vector<Poly> NTRUScheme::encryptVec(Poly& data, uint64_t delta, const helper::Gadget& g, bool noise)
{
#if !defined(RUN_TESTS)
    if( !noise ) {
        throw std::logic_error("encryptVec: noiseless keys are for SELECTED_FUNC=TEST only (a row without noise is g_j m in the "
                               "clear: a BSK made of such rows would publish the key's selection bits)");
    }
#endif
    const size_t R = g.rows();
    std::vector<Poly> vec = create_poly_vector(R, N, Q);

    Poly e(N, Q);
    auto engine = engine_Q.get();
    for( size_t i=0; i<R; i++ ) {
        if( noise ) generate_acc_noise(e, acc_noise_);
        poly_mul(vec[i], e, finv_acc, *engine_Q, N, Q);
        vec[i] += g.mat[i]*data;
        vec[i].get_ntt_data(engine);
    }
    return vec;
}

void NTRUScheme::external_product_ntt(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec)
{
#ifdef ENABLE_PROFILE
    ++ep_count;
#endif

    {
        PROF_SEG(prof::SEG_DECOMP);
        PROF_COUNT_DECOMP(Q, 1);
        helper::gadget_decomposition(vec, cu, gadget_Q);
    }

    uint64_t* tmp_ptr = tmp_Q.get_ntt_data();
    uint64_t* res_ptr = cu.get_ntt_data();

    auto engine = engine_Q.get();
    {
        uint64_t* a_ptr = vec[0].get_ntt_data(engine);
        uint64_t* b_ptr = cv[0].get_ntt_data(engine);
        PROF_SEG(prof::SEG_MAC);
        intel::hexl::EltwiseMultMod(res_ptr, a_ptr, b_ptr, N, Q, 1);
    }
    for( size_t i=1; i<l_Q; i++ ) {
        uint64_t* a_ptr = vec[i].get_ntt_data(engine);
        uint64_t* b_ptr = cv[i].get_ntt_data(engine);
        PROF_SEG(prof::SEG_MAC);
        intel::hexl::EltwiseMultMod(tmp_ptr, a_ptr, b_ptr, N, Q, 1);
        intel::hexl::EltwiseAddMod(res_ptr, res_ptr, tmp_ptr, N, Q);
    }
    PROF_COUNT_MAC(Q, l_Q);
    cu.mark_ntt_only();
}

void NTRUScheme::external_product(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec)
{
    external_product_ntt(cu, cv, vec);
    cu.inverse_ntt_to_coeff(engine_Q.get());
}


//---------------------------
//   Bootstrapping
//---------------------------

void NTRUScheme::modulusSwitching(Poly& res, const Poly& ct, uint64_t new_mod)
{
    const size_t len = ct.size();
    const uint64_t old_mod = ct.mod();
    if( old_mod==new_mod ) {
        res = ct;
        return;
    }

    const uint64_t* in = ct.data();
    uint64_t* out = res.data();
    const double scale = static_cast<double>(new_mod)/static_cast<double>(old_mod);
    const uint64_t old_half = old_mod/2;

    for( size_t i=0; i<len; i++ ) {
        int64_t x = (in[i]>old_half) ? static_cast<int64_t>(in[i])-static_cast<int64_t>(old_mod) : static_cast<int64_t>(in[i]);
        int64_t y = static_cast<int64_t>(std::llround(static_cast<double>(x)*scale));
        out[i] = (y<0) ? static_cast<uint64_t>(y+static_cast<int64_t>(new_mod)) : static_cast<uint64_t>(y);
    }
}

// ct is read through the const overloads only: the non-const Poly::data() would clear the NTT
// flags of every input row (a write, and a data race once several threads gather from the rows)
// R4-1: everything runs at the key-switch modulus m = q_ks (q, or Q' in raised mode, where the n-ring
// result is switched Q' -> q at the end: ct F = (q/Q') (ct' F) + r F, |r_i| <= 1/2).
Poly NTRUScheme::keySwitching(const std::vector<Poly>& ct, BootContext* ctx)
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
    helper::gadget_decomposition_check(gadget_q);
    if( l_q!=gadget_q.L || l_q==0 || l_q>32 ) throw std::runtime_error("keySwitching: the key-switch gadget is not set up (gen_gadget_matrix())");

    // R4-5: owners and their rows are set up here, serially. Owner o sums the products of the indices
    // i in its range of [0, N) (split_range), lazily reduced as before (P0-B), and reduces once; the
    // reduced partial sums are added mod q_ks in owner order. Every reduction is exact, so the result
    // is the canonical sum for any number of owners; one owner is the serial loop, reduction points
    // included. With T threads there is one owner per thread (ctx->ks_owners()), dealt over the actual
    // team in one region; each thread sums into its own lazy accumulator (ThreadWs::ks), which
    // ks_partial() clears for every owner. Without a context (the native scheme) a local workspace
    // serves as the one owner.
    std::unique_ptr<ThreadWs> local;
    const int P = ctx ? ctx->ks_owners() : 1;
    if( ctx ) {
        prepare_ks_context(*ctx);
    } else {
        local = std::make_unique<ThreadWs>();
        prepare_ks(*local);
    }
    ThreadWs& w0 = ctx ? ctx->ws[0] : *local;

    Poly res(n, m);
    auto engine = engine_ks;
    uint64_t* res_ptr = res.get_ntt_data();

    if( P==1 ) {
        ks_partial(w0, ct, 0, N, res_ptr);
    } else {
        par::region(*ctx, P, ctx->sched==par::Sched::Dynamic, [&](ThreadWs& w, int oo) {
            const int o = ctx->owner_at(oo, P);
            size_t i_b, i_e;
            par::split_range(N, P, o, i_b, i_e);
            ks_partial(w, ct, i_b, i_e, ctx->ks_part[o].data());
        });
        PROF_SEG(prof::SEG_MAC);
        for( size_t k=0; k<n; k++ ) {
            uint64_t s = 0;
            for( int o=0; o<P; o++ ) {
                s += ctx->ks_part[o][k];
                s -= m & -static_cast<uint64_t>(s>=m);
            }
            res_ptr[k] = s;
        }
    }
    res.inverse_ntt_to_coeff(engine);
    if( ks_raised() ) {
        PROF_SEG(prof::SEG_MOVE);
        Poly out(n, q);
        modulusSwitching(out, res, q);
        return out;
    }
    return res;
}

// key-switch rows of one thread: gather row, accumulator, l_q digit rows (n words each, at q_ks)
void NTRUScheme::prepare_ks(ThreadWs& w) const
{
    const size_t need = (l_q + 2)*n;
    if( w.ks.size()<need ) w.ks.resize(need);
}

void NTRUScheme::prepare_ks_context(BootContext& ctx) const
{
    const size_t T = static_cast<size_t>(ctx.team());
    if( ctx.ws.size()<T ) ctx.ws.resize(T);
    if( ctx.err.size()<T ) ctx.err.resize(T);
    for( auto& w : ctx.ws ) prepare_ks(w);
    const int P = ctx.ks_owners();
    if( P>1 ) {
        if( ctx.ks_part.size()<static_cast<size_t>(P) ) ctx.ks_part.resize(P);
        for( int o=0; o<P; o++ ) if( ctx.ks_part[o].size()<n ) ctx.ks_part[o].resize(n);
    }
}

// sum_{i in [i_b, i_e)} sum_j NTT(d_ij) * KSK_{i,j}, d_ij the gadget digits of column N-i of ct
// (negated for i > 0), into part (reduced). The P0-B loop of the external key switch: the products
// accumulate unreduced, and the accumulator is reduced only when the 64-bit bound is reached.
// ct is read through const access only (rule R5).
void NTRUScheme::ks_partial(ThreadWs& w, const std::vector<Poly>& ct, size_t i_b, size_t i_e, uint64_t* part)
{
    const uint64_t m = q_ks;
    auto engine = engine_ks;
    uint64_t* pi  = w.ks.data();         // gathered column
    uint64_t* acc = pi + n;              // unreduced sums
    uint64_t* dig[32];                   // l_q digit rows, transformed in place
    for( size_t j=0; j<l_q; j++ ) dig[j] = acc + (j+1)*n;
    std::memset(acc, 0, n*sizeof(uint64_t));

    const uint64_t max_terms = red_ks.max_terms();
    uint64_t terms = 0;

    for( size_t i=i_b; i<i_e; i++ ) {

        {
            PROF_SEG(prof::SEG_MOVE);
            if( i==0 ) {
                for( size_t k=0; k<n; k++ ) pi[k] = ct[k].data()[0];
            } else {
                for( size_t k=0; k<n; k++ ) {
                    const uint64_t* row = ct[k].data();
                    uint64_t v = row[N-i];
                    pi[k] = (v==0) ? 0 : (m-v);
                }
            }
        }

#ifdef ENABLE_PROFILE
        ++ep_count; ++ep_count_ks;
#endif

        {
            PROF_SEG(prof::SEG_DECOMP);
            PROF_COUNT_DECOMP(m, 1);
            helper::gadget_decomposition_rows(dig, pi, n, m, gadget_q);
        }
        for( size_t j=0; j<l_q; j++ ) {
            uint64_t* a_ptr = dig[j];
            {
                PROF_COUNT_FWD(m, 1);
                PROF_SEG(prof::SEG_NTT);
                engine->ComputeForward(a_ptr, a_ptr, 1, 1);
            }
            const uint32_t* b_ptr = ksk_ntt(i, j);
            PROF_SEG(prof::SEG_MAC);
            if( terms+1>max_terms ) {
                for( size_t k=0; k<n; k++ ) acc[k] = red_ks.reduce(acc[k]);
                terms = 1;
            }
            for( size_t k=0; k<n; k++ ) acc[k] += helper::mul_u32(a_ptr[k], b_ptr[k]);
            terms++;
        }
        PROF_COUNT_MAC(m, l_q);
    }
    for( size_t k=0; k<n; k++ ) part[k] = red_ks.reduce(acc[k]);
}


//---------------------------
//   Analysis
//---------------------------

Poly NTRUScheme::phase(Poly& c) {
    return poly_mul(c, f, *engine_q, n, q);
}





/* Native Scheme */

NativeScheme::NativeScheme() : NTRUScheme()
{
    // the native key f_acc = 1 + 4f' (f' ternary) has variance 8: wider noise would need a wider f' (doc P1)
    if( acc_noise_.variance()>8.0 ) throw std::runtime_error("bsk/ksk_aut noise variance must be in (0, 8]");
}


//---------------------------
//   Generate Keys
//---------------------------

void NativeScheme::gen_sk_key()
{
    std::vector<uint64_t> workspace(n);
    uint64_t* f_ptr = finv.get_ntt_data();

    while( true ) {
        generate_random_ternary(f);
        if( !find_inverse(f_ptr, f, *engine_q, workspace, n, q) ) continue;
        f.inverse_ntt_to_coeff(engine_q.get());
        finv.inverse_ntt_to_coeff(engine_q.get());
        break;
    }

    workspace.resize(N);
    uint64_t* inv_ptr = finv_acc.get_ntt_data();

    while( true ) {
        generate_random_ternary(f_acc);
        f_acc *= 4; f_acc[0] += 1;
        if( !find_inverse(inv_ptr, f_acc, *engine_Q, workspace, N, Q) ) continue;
        f_acc.inverse_ntt_to_coeff(engine_Q.get());
        finv_acc.inverse_ntt_to_coeff(engine_Q.get());
        break;
    }
}

void NativeScheme::gen_bs_key(uint64_t delta)
{
    auto len = f.size();
    bsk0.resize(len);
    bsk1.resize(len);

    Poly f0(N,Q);
    Poly f1(N,Q);

    for( size_t i=0; i<len; i++ ) {
        uint64_t val = f[i];
        f0[0] = (val==1);
        f1[0] = (val==q-1);

        bsk0[i] = encryptVec(f0, delta);
        bsk1[i] = encryptVec(f1, delta);
    }
}


//---------------------------
//   Accumulator
//---------------------------

void NativeScheme::cmux(std::vector<Poly>& out, Poly& temp, uint64_t ci,
                                const std::vector<Poly>& _bsk0, const std::vector<Poly>& _bsk1)
{
    int64_t val = (ci>q/2) ? static_cast<int64_t>(ci)-static_cast<int64_t>(q) : static_cast<int64_t>(ci);
    if( val==0 ) {
        for( size_t i=0; i<l_Q; i++ ) {
            std::memset(out[i].data(), 0, out[i].size()*sizeof(uint64_t));
            out[i][0] = gadget_Q.mat[i] % Q;
        }
        return;
    }

    for( size_t i=0; i<l_Q; i++ ) {
        helper::rotate(out[i], _bsk0[i], val);
        out[i] -= _bsk0[i];
        helper::rotate(temp, _bsk1[i], -val);
        out[i] += temp;
        out[i] -= _bsk1[i];

        uint64_t g = gadget_Q.mat[i] % Q;
        out[i][0] = (out[i][0] >= Q - g) ? (out[i][0] + g - Q) : (out[i][0] + g);
    }
}


//---------------------------
//   Bootstrapping
//---------------------------

Poly NativeScheme::bootstrapping(const Poly& ct)
{
    Poly scaled(n, q);
    for( size_t i=0; i<n; i++ ) scaled[i] = (ct[i] * 2 * N + q/2) / q;
    auto conjugated = helper::automorphism(scaled, -1);

    std::vector<Poly> res = create_poly_vector(n, N, q);
    std::vector<Poly> vec = create_poly_vector(l_Q, N, Q);
    std::vector<Poly> buffer = create_poly_vector(l_Q, N, Q);

    for( size_t k=0; k<n; k++ ) {
        Poly ACC = T;
        for( size_t i=0; i<n; i++ ) {
            int64_t ci = helper::rotated_coeff(conjugated, k, i);
            if( ci==0 ) continue;

            PROF_CAT(prof::CAT_CMUX);
            {
                PROF_SEG(prof::SEG_MOVE);
                cmux(buffer, tmp_Q, ci, bsk0[i], bsk1[i]);
            }
            external_product(ACC, buffer, vec);
        }
        PROF_CAT(prof::CAT_EXTKS);
        PROF_SEG(prof::SEG_MOVE);
        ACC += Q_div_8;
        modulusSwitching(res[k], ACC, q);
    }
    return keySwitching(res);
}





/* Amortized Scheme */

AmortizedScheme::AmortizedScheme() : NTRUScheme(), f_s(n, q), f_s_inv(n, q)
{
    // the CMux layers shift by 2^i, i < l_pos: every shift must stay below n
    if( l_pos<1 || (size_t(1) << l_pos) > n ) throw std::runtime_error("l_pos must satisfy 1 <= l_pos and 2^l_pos <= n");
    if( hamming<1 || hamming>n ) throw std::runtime_error("the sparse-key weight h must be in [1, n]");
    ntt_tab.init(*engine_Q, N, Q);

    T_ntt.assign(N, 0);
    engine_Q->ComputeForward(T_ntt.data(), static_cast<const Poly&>(T).data(), 1, 1);

    // R4-5: ctx0 starts with THREADS (or OMP_NUM_THREADS) and NTRU_THREAD_SCHED (one thread without
    // OpenMP and in ENABLE_PROFILE builds)
    const par::ThreadDefaults d = par::thread_defaults();
    ctx0.set_threads(d.threads);
    ctx0.sched = d.sched;
    prepare_ws(ctx0);   // every thread's accumulator-ring rows (the digit rows follow the gadgets when they exist)

    // R4-2: the kernel back end this process asks for (NTRU_KERNELS, else the build's KERNELS), read once,
    // before any key is generated; a back end the CPU lacks throws (main() prints it and exits 1)
    const kern::Request& kr = kern::process_request();
    apply_kernels(kr.backend, kr.source, kern::detect());

    // R4-3: today's P2 layout from the start (gen_gadget_matrix() sets it again with gadget_Q), so that the P2 counts
    // (p2_layers2(), p2_has_last(), p2_encv_per_coeff()) hold before the gadgets exist, as they did
    sched_ = p2::Schedule::today(l_pos, gadget_Q);
    plan_schedule_refs();
}


//---------------------------
//   R4-2: kernel back end of the accumulator ring
//---------------------------

// what the plan's bound verdicts depend on: the gadgets (before gen_gadget_matrix(), the build's widths),
// the one-hot keys of a layer, whether K_0 is derived, and (R4-2b) whether the automorphism is the slot reversal.
// R4-3b (spec S4 3.N): a schedule other than today's layout adds the shapes of its one-hot layers (their gadgets' rows and
// exactness, the K_0 form the build gives each), once each, except the exact K = 4 layers with at most L_acc digits: the
// P2 layer types' steps (D = L_acc) serve those (p2_blocked_rule), so their shapes are not planned again. Today's layout
// adds none: its plan, and the kernels: line, are S3b's.
kern::Shape AmortizedScheme::kernel_shape() const
{
    kern::Shape sh;
    sh.L_acc = gadget_Q.L ? gadget_Q.L : acc_gadget_widths.size();
    sh.L_aut = gadget_aut.L ? gadget_aut.L : aut_gadget_widths.size();
#if defined(BLIND_ROTATION_P2)
    sh.K = 4;
#else
    sh.K = 1;
#endif
#if defined(P2_DERIVE_K0)
    sh.k0_derived = true;
#endif
    sh.aut_reversal = ntt_tab.aut_is_reversal;
    if( !sched_.is_default ) {
        for( const p2::LayerShape& s : sched_.layers ) {
            if( s.tail ) continue;
            const helper::Gadget& g = sched_.gadgets.at(s.gadget);
            const kern::P2Shape p = p2_mac_shape(s, g, sched_k0_derived(s, g));
            if( p.exact && p.K==4 && p.D>=1 && p.D<=sh.L_acc ) continue;   // the P2 layer type's step
            if( std::find(sh.p2_shapes.begin(), sh.p2_shapes.end(), p)==sh.p2_shapes.end() ) sh.p2_shapes.push_back(p);
        }
    }
    return sh;
}

// the plan (and, when it picks one, the NTT engine built from HEXL's engine of (N, Q)): made whole
// before either member changes, so a refused request (kern::Unavailable) leaves the scheme as it was
void AmortizedScheme::apply_kernels(kern::Backend b, const std::string& source, const kern::Caps& caps)
{
    kern::Plan plan = kern::make_plan(b, source, caps, Q, N, kernel_shape());
    std::unique_ptr<kern::AccNtt> engine;
    if( plan.ntt!=kern::NttEngine::HEXL ) {
        engine = std::make_unique<kern::AccNtt>(*engine_Q, plan.ntt==kern::NttEngine::IFMA52 ? kern::Arith::IFMA52 : kern::Arith::U32, caps);
    }
    kplan = std::move(plan);
    acc_ntt = std::move(engine);
}

void AmortizedScheme::set_kernels(kern::Backend b)
{
    if( acc_key_ready ) {
        throw std::runtime_error(std::string("set_kernels(") + kern::name(b) + ") must come before gen_sk_key(): the kernels "
                                 "are fixed before key generation");
    }
    apply_kernels(b, std::string("set_kernels(") + kern::name(b) + ")", kern::detect());
}

kern::Plan AmortizedScheme::kernel_plan_for(kern::Backend b, const kern::Caps& caps, const std::string& source) const
{
    return kern::make_plan(b, source, caps, Q, N, kernel_shape());
}

// R4-2b (tests): the plan of another back end over the same keys. The panels are the same u32 words for every
// block set (KeyPanel), so a layer keeps or gets them; the Poly keys stay as they are (none is released here).
// R4-3 (spec S4 3.C; recheck A3): per layer of the schedule, with the predicate of the dispatch, the packing and the
// release (p2_blocked_rule under the new plan): S3b's refusal per layer (a released layer that the new plan runs on the
// reference body, or blocked without panels), packing only the layers it runs blocked that have no panels (exact K = 4:
// a K = 8 or approximate layer never gets a 4-key panel), no panel removed. A scheme without P2 keys has no layer to
// check (also before gen_gadget_matrix()).
void AmortizedScheme::rebind_kernels_for_test(kern::Backend b, const kern::Caps* caps)
{
    const kern::Caps c = caps ? *caps : kern::detect();
    const std::string source = std::string("rebind_kernels_for_test(") + kern::name(b) + ")";
    kern::Plan plan = kern::make_plan(b, source, c, Q, N, kernel_shape());
    auto blocked = [&](size_t m, const P2Layer& key) {
        const p2::LayerShape& s = sched_.layers.at(m);
        return p2_blocked_rule(&plan.mac, s, sched_.gadgets.at(s.gadget), key.k0_derived)!=nullptr;
    };
    // every P2 layer the new plan runs on the reference body needs its Poly keys; one it runs blocked needs panels,
    // packed from the Poly keys if it has none: checked for every layer before anything changes
    for( size_t k=0; k<p2_layers.size(); k++ ) {
        for( size_t m=0; m<p2_layers[k].size(); m++ ) {
            const P2Layer& key = p2_layers[k][m];
            if( key.poly_released && (!blocked(m, key) || !key.has_panels()) ) {
                throw std::runtime_error(source + ": key coefficient " + std::to_string(k) + ", layer " + std::to_string(m)
                                         + ": its Poly keys were released at key generation; call set_keep_poly_keys(true) before it");
            }
        }
    }
    std::unique_ptr<kern::AccNtt> engine;
    if( plan.ntt!=kern::NttEngine::HEXL ) {
        engine = std::make_unique<kern::AccNtt>(*engine_Q, plan.ntt==kern::NttEngine::IFMA52 ? kern::Arith::IFMA52 : kern::Arith::U32, c);
    }
    for( size_t k=0; k<p2_layers.size(); k++ ) {
        for( size_t m=0; m<p2_layers[k].size(); m++ ) {
            P2Layer& key = p2_layers[k][m];
            if( blocked(m, key) && !key.has_panels() ) pack_p2_layer(key, sched_.layers[m], Q);   // R4-3b: the layer's own shape
        }
    }
    kplan = std::move(plan);
    acc_ntt = std::move(engine);
}

void AmortizedScheme::set_keep_poly_keys(bool on)
{
    if( has_p2_keys() ) throw std::runtime_error("set_keep_poly_keys() must come before gen_bs_key_p2()");
    keep_poly_keys_ = on;
}

// plan 3.5: exact gadgets: the source (row 0: P0-A folding, the key is folded) and the digit rows 1..L-1
size_t AmortizedScheme::mac_operands(const uint64_t* src, const helper::Gadget& g, const uint64_t* dig, const uint64_t** a)
{
    if( g.kind==helper::Gadget::APPROX_ACC ) {
        for( size_t j=0; j<g.L; j++ ) a[j] = dig + j*N;   // every kept digit row (Stack A)
        return g.L;
    }
    a[0] = src;
    for( size_t j=1; j<g.L; j++ ) a[j] = dig + (j-1)*N;
    return g.L;
}

size_t AmortizedScheme::P2Layer::poly_bytes() const
{
    size_t b = 0;
    for( const auto* set : { &onehot, &merged } ) {
        for( const auto& key : *set ) for( const auto& p : key ) b += p.size()*sizeof(uint64_t);
    }
    return b;
}

AmortizedScheme::P2KeyBytes AmortizedScheme::p2_key_bytes() const
{
    P2KeyBytes b;
    for( const auto& coeff : p2_layers ) {
        for( const auto& layer : coeff ) {
            b.poly += layer.poly_bytes();
            b.panels += layer.panel_bytes();
        }
    }
    for( const auto& key : p2_last ) for( const auto& p : key ) b.last += p.size()*sizeof(uint64_t);
    return b;
}


//---------------------------
//   R4-5: serial set-up of a bootstrap context
//---------------------------

// The checks a stage makes once, before any of its rows is computed (rule R6): the kernels inside
// then meet no configuration they would refuse. Same conditions and messages as the kernels' own.
// R4-2: inner_product_lazy takes every modulus the reducer takes (design_presets 3.5 item 1: one
// reduction while L (Q-1)^2 + Q < 2^62, else the chunked loop); what remains to check is that one
// product fits on top of a reduced value, (Q-1)^2 + Q < 2^62 (always, for Q < 2^31).
void AmortizedScheme::check_acc_config(const helper::Gadget& g) const
{
    if( g.L+1>helper::kMaxTerms ) throw std::runtime_error("ep_ntt: too many gadget digits");
    const std::string ip = kern::ref_refusal(kplan.ref, kern::RefStage::INNER_PRODUCT);
    if( !ip.empty() ) throw std::runtime_error(ip);
    helper::gadget_decompose_raw_check(g);
}

// R4-2: the checks of a stage at a ring (the P2 layers, the sign step), before any row is computed (rule
// R6): the ring is consistent (its tables, engines, reducer and plan are for its modulus and gadget), the
// gadget fits the kernels' operand arrays and the decomposition, and one product fits the reducer
// (kern::ref_refusal). For the scheme's ring these are check_acc_config(gadget_Q)'s checks.
void AmortizedScheme::check_ring(const AccRing& ring, const char* who)
{
    const std::string at = std::string(who) + ": ";
    if( !ring.g || !ring.tab || !ring.hexl ) throw std::logic_error(at + "the ring has no gadget, NTT tables or HEXL engine");
    if( ring.red.mod!=ring.Q || ring.tab->Q!=ring.Q || ring.hexl->GetModulus()!=ring.Q || ring.hexl->GetDegree()!=N
        || (ring.eng && ring.eng->modulus()!=ring.Q) || ring.ref.Q!=ring.Q || ring.ref.L!=ring.g->L ) {
        throw std::logic_error(at + "the ring's reducer, tables, engines or plan are not for its modulus " + std::to_string(ring.Q)
                               + " and gadget of " + std::to_string(ring.g->L) + " digits");
    }
    if( ring.g->L+1>helper::kMaxTerms ) throw std::runtime_error("ep_ntt: too many gadget digits");
    const std::string ip = kern::ref_refusal(ring.ref, kern::RefStage::INNER_PRODUCT);
    if( !ip.empty() ) throw std::runtime_error(ip);
    helper::gadget_decompose_raw_check(*ring.g);
    // R4-2b: the ring's MAC plan is for its modulus (its reductions' constants), and the P2 layers' lane-reversed reads
    // need the automorphism to be the slot reversal (the plan refuses them otherwise; a ring with other tables must not
    // carry such a plan)
    if( ring.mac ) {
        if( ring.mac->Q!=ring.Q || ring.mac->red.Q!=ring.Q ) {
            throw std::logic_error(at + "the ring's MAC plan is for Q = " + std::to_string(ring.mac->Q) + ", not " + std::to_string(ring.Q));
        }
        bool p2_blocked = false;
        for( bool f : { true, false } ) for( bool d : { false, true } ) p2_blocked |= ring.mac->blocked(kern::MacPlan::p2(f, d));
        for( const auto& ps : ring.mac->shape_steps ) p2_blocked |= ps.second.path==kern::MacPath::BLOCKED;   // R4-3b: the P2 shapes
        if( p2_blocked && !ring.tab->aut_is_reversal ) {
            throw std::logic_error(at + "the ring's MAC plan runs P2 layers blocked, but its automorphism is not the slot reversal");
        }
    }
}

AccRing AmortizedScheme::acc_ring() const
{
    AccRing r;
    r.Q = Q;
    r.red = red_Q;
    r.g = &gadget_Q;
    r.tab = &ntt_tab;
    r.hexl = engine_Q.get();
    r.eng = acc_ntt.get();
    r.ref = kplan.ref;
    r.mac = &kplan.mac;   // R4-2b
    r.g_aut = &gadget_aut;
    return r;
}

//---------------------------
//   R4-3 (Stack A): P2 schedules (spec S4 3.B-3.D)
//---------------------------

// the reference plan of each gadget of the schedule: the call make_plan makes for gadget_Q (dispatch.cpp: plan_reference(Q,
// max(L_acc, 1), max(L_aut, 1), 4)), so a gadget equal to gadget_Q gets kplan.ref's values. Serial (rule R5).
void AmortizedScheme::plan_schedule_refs()
{
    const size_t La = std::max<size_t>(kplan.shape.L_aut, 1);
    sched_ref_.clear();
    for( const helper::Gadget& g : sched_.gadgets ) sched_ref_.push_back(kern::plan_reference(Q, std::max<size_t>(g.L, 1), La, 4));
}

bool AmortizedScheme::sched_k0_derived(const p2::LayerShape& s, const helper::Gadget& g)
{
#if defined(P2_DERIVE_K0)
    return !s.tail && s.K==4 && g.kind==helper::Gadget::EXACT && g.drop==0;
#else
    (void)s;
    (void)g;
    return false;
#endif
}

void AmortizedScheme::set_p2_schedule(const std::string& spec, uint32_t drop_bits)
{
    const std::string at = helper::str_cat({ "set_p2_schedule('", spec, "', ", std::to_string(drop_bits), "): " });
    if( has_p2_keys() ) throw std::runtime_error(helper::str_cat({ at, "must come before gen_bs_key_p2() (the P2 keys follow the schedule)" }));
    if( gadget_Q.L==0 ) {
        throw std::runtime_error(helper::str_cat({ at, "must come after gen_gadget_matrix() (the schedule's untagged layers take gadget_Q)" }));
    }
    p2::Schedule s = p2::Schedule::parse(spec, Q, l_pos, gadget_Q, drop_bits);
#if defined(P2_DERIVE_K0)
    if( s.any_approx() || s.any_k3() ) {
        throw std::runtime_error(helper::str_cat({ at, "P2_DERIVE_K0 does not go with an approximate gadget or a 3-bit layer: deriving "
                                 "K_0 = g - K_1 - K_2 - K_3 needs <g^-1(c), g> = c, which an approximate gadget does not give (it gives "
                                 "c - eps), and a derived 3-bit layer would cost 14 noise units instead of 8 (design_stacka 2.4)" }));
    }
#endif
    // a middle layer at shift w = 2^b needs M = n / w >= K sources per class: b + k <= l_pos and 2^l_pos <= n (the
    // constructor) give it; checked here too, before anything changes
    for( size_t m=0; m<s.layers.size(); m++ ) {
        const p2::LayerShape& l = s.layers[m];
        const size_t M = l.bit_offset<static_cast<uint32_t>(std::bit_width(n)) ? (n >> l.bit_offset) : 0;
        if( !l.tail && M<l.K ) {
            throw std::logic_error(helper::str_cat({ at, "layer ", std::to_string(m), ": n / w = ", std::to_string(M), " < K = ",
                                                     std::to_string(l.K), " sources per class" }));
        }
    }
    // R4-3b (spec S4 3.N): the kernel plan follows the schedule (its P2 shapes, kernel_shape()), made as gen_gadget_matrix()
    // makes it: the same request, source and CPU, so the same back end and NTT engine. Made whole before anything stays
    // changed: if it throws, the schedule of before is restored.
    p2::Schedule before = std::move(sched_);
    sched_ = std::move(s);
    kern::Plan plan;
    try {
        plan = kern::make_plan(kplan.requested, kplan.source, kplan.caps, Q, N, kernel_shape());
        if( plan.ntt!=kplan.ntt || plan.resolved!=kplan.resolved ) {
            throw std::logic_error(helper::str_cat({ at, "the kernel plan changed its back end or NTT engine" }));
        }
    } catch( ... ) {
        sched_ = std::move(before);
        throw;
    }
    kplan = std::move(plan);
    plan_schedule_refs();   // after the plan: it reads kplan.shape.L_aut
}

AccRing AmortizedScheme::layer_ring(size_t m) const
{
    const p2::LayerShape& s = sched_.layers.at(m);
    AccRing r = acc_ring();
    r.g = &sched_.gadgets.at(s.gadget);
    r.ref = sched_ref_.at(s.gadget);
    return r;
}

AccRing AmortizedScheme::ring_for(const helper::Gadget& g) const
{
    AccRing r = acc_ring();
    r.g = &g;
    r.ref = kern::plan_reference(Q, std::max<size_t>(g.L, 1), std::max<size_t>(kplan.shape.L_aut, 1), 4);
    return r;
}

// Every thread's accumulator-ring rows: N words each, and the forward digit rows (g.fwd(): rows 1..L-1
// of an exact gadget, the rows decompose_ntt_to writes) of the longest of gadget_Q, gadget_aut (a
// scheme before gen_gadget_matrix() has none) and, when given, the gadget `other` (a caller of the
// public wrappers, or a ring). Sizes only grow.
void AmortizedScheme::prepare_ws(BootContext& ctx, const helper::Gadget* other) const
{
    const size_t T = static_cast<size_t>(ctx.team());
    if( ctx.ws.size()<T ) ctx.ws.resize(T);
    if( ctx.err.size()<T ) ctx.err.resize(T);
    const size_t rows = std::max<size_t>({ gadget_Q.fwd(), gadget_aut.fwd(), other ? other->fwd() : size_t(0) });
    for( auto& w : ctx.ws ) {
        for( auto* v : { &w.coeff, &w.t, &w.D, &w.m, &w.R, &w.KS } ) if( v->size()<N ) v->resize(N);
        if( w.dig.size()<rows*N ) w.dig.resize(rows*N);
    }
}

// R4-2b: the blocks' rows (BlkRows) of every thread for F digit rows per source: called serially by a stage whose ring
// runs a blocked path, never otherwise (hexl's workspaces stay as they were). Sizes only grow; the layout follows F.
// R4-3b: K = 8 (a K = 8 layer's blocks) sizes the allocation for BlkRows8 too: max(words(F), words8(F)) words, re-sized
// whenever it is smaller than that, also when blk_fwd already covers F (a K = 8 layer after a K = 4 layer of the same F).
// For K = 4 the sizes are S3b's.
void AmortizedScheme::prepare_blk(BootContext& ctx, size_t F, size_t K) const
{
    prepare_ws(ctx);
    for( auto& w : ctx.ws ) {
        const size_t Fn = std::max(F, w.blk_fwd);
        const size_t need = K==8 ? std::max(BlkRows::words(Fn), BlkRows8::words(Fn)) : BlkRows::words(Fn);
        if( w.blk_fwd==Fn && w.blk.size()>=need ) continue;
        if( w.blk.size()<need ) w.blk.resize(need);
        w.blk_fwd = Fn;
    }
}

// the n x N accumulator array (and the second one of the 1-bit layers): allocated once per context and
// not initialised (par::RawArray); every row is written in full (test vectors, or a whole layer) before
// it is read, so the old contents never matter, and the threads that write a row first touch its pages
void AmortizedScheme::prepare_arrays(BootContext& ctx, bool need_buf) const
{
    ctx.acc.allocate(n*N);
    if( need_buf ) ctx.buf.allocate(n*N);
}

// accumulator k starts from tv_ntt, or from tv_wrap_ntt if it wraps (k >= wrap): rows [k_b, k_e)
void AmortizedScheme::init_rows(uint64_t* acc, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, size_t wrap,
                                size_t k_b, size_t k_e) const
{
    for( size_t k=k_b; k<k_e; k++ ) std::memcpy(acc + k*N, k<wrap ? tv_ntt : tv_wrap_ntt, N*sizeof(uint64_t));
}

// R4-5: the test-vector rows of ctx.acc in one region, contiguous row ranges per thread (the parallel
// first touch of the array; buf is first written by its 1-bit layer, also in parallel)
void AmortizedScheme::init_arrays(BootContext& ctx, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt)
{
    const size_t wrap = first_wrapping_acc();
    prepare_ws(ctx);
    uint64_t* acc = ctx.acc.data();
    par::run_rows(ctx, n, true, [&](ThreadWs&, size_t k_b, size_t k_e) { init_rows(acc, tv_ntt, tv_wrap_ntt, wrap, k_b, k_e); });
}

// R4-5: everything a bootstrap of this build needs in ctx (see NTRU.h); the same sizing calls as the
// stages make, so the sizes are the ones a bootstrap reaches, and nothing is allocated afterwards
void AmortizedScheme::prepare_context(BootContext& ctx)
{
    prepare_ws(ctx);
    // R4-2b: the blocks' rows where the plan runs a stage of this build blocked (none under hexl)
    const kern::MacPlan& mac = kplan.mac;
    const size_t F = std::max(gadget_Q.fwd(), gadget_aut.fwd());
#if defined(BLIND_ROTATION_P2)
    if( has_p2_keys() ) {
        // R4-3: every layer of the schedule as its call sizes it: a one-hot layer the reference body's rows (K, its gadget)
        // or, where p2_blocked_rule runs it blocked, the blocks' rows; the tail its gadget's digit rows and, for an exact
        // gadget whose CMux step the plan runs blocked, the single blocks' rows (cmux_layer_ntt). For today's layout these
        // are the calls of before (sizes only grow, so the order does not matter).
        for( size_t m=0; m<sched_.layers.size(); m++ ) {
            const p2::LayerShape& s = sched_.layers[m];
            const helper::Gadget& g = sched_.gadgets[s.gadget];
            if( s.tail ) {
                prepare_ws(ctx, &g);
                if( g.kind==helper::Gadget::EXACT && !g.drop && mac.single(kern::SingleExtra::ADD, g.L) ) {
                    prepare_blk(ctx, std::max(g.fwd(), gadget_aut.fwd()));
                }
                continue;
            }
            const bool derived = p2_layers[0].at(m).k0_derived;
            prepare_p2_ws(ctx, s.K, g, p2_blocked_rule(&mac, s, g, derived)!=nullptr);
        }
        p2_plans(ctx);   // sizes the seam rows of every layer
        prepare_arrays(ctx, p2_has_last());
    }
#elif !defined(LEGACY_BOOTSTRAP)
    if( mac.single(kern::SingleExtra::ADD, gadget_Q.L) || mac.single(kern::SingleExtra::MUL, gadget_Q.L) ) prepare_blk(ctx, F);
    prepare_arrays(ctx, true);
#endif
#if !defined(LEGACY_BOOTSTRAP)
    if( ctx.res.size()!=n || ctx.res[0].size()!=N || ctx.res[0].mod()!=q_ks ) ctx.res = create_poly_vector(n, N, q_ks);
#endif
    if( gadget_q.L ) prepare_ks_context(ctx);
}


//---------------------------
//   Generate Keys
//---------------------------

void AmortizedScheme::gen_sk_key()
{
    // R4-4 (design_presets 3.1): the noise must not be wider than the key f_Q = 1 + 2p f' (variance 2p^2)
    const double cap = 2.0*static_cast<double>(msg_p)*static_cast<double>(msg_p);
    if( acc_noise_.variance()>cap ) {
        char buf[512];
        snprintf(buf, sizeof(buf), "gen_sk_key: the bsk/ksk_aut noise variance %g exceeds Var(f_Q) = 2p^2 = %g (p = %lu, f_Q = 1 + "
                 "2p f'): the key would be the narrower side of the accumulator instance (design_presets 3.1); use a message "
                 "modulus with 2p^2 >= %g (MSG_BITS) or narrower noise (ACC_PARAM, ACC_NOISE, set_acc_noise())",
                 acc_noise_.variance(), cap, static_cast<unsigned long>(msg_p), acc_noise_.variance());
        throw std::runtime_error(buf);
    }
    std::vector<uint64_t> workspace(n);
    // P3-A: in two-key mode the sparse key is f_s, and f holds the dense user key F
    Poly& sk     = two_key_on ? f_s : f;
    Poly& sk_inv = two_key_on ? f_s_inv : finv;
    uint64_t* f_ptr = sk_inv.get_ntt_data();

    // The accepted key is the first sample that passes both checks, in either order; the gap rule
    // is checked first because it is cheap (with a small h, e.g. -DHAMMING=35 at n=2048, only about
    // 1 key in 700 passes it). A bound on the tries turns an h that is far too small into an error.
    const size_t B = size_t(1) << l_pos;
    const uint64_t max_tries = 100000000;
    for( uint64_t tries=1; ; tries++ ) {
        if( tries>max_tries ) {
            throw std::runtime_error("gen_sk_key: no sparse key passed the gap rule in 1e8 tries; h is too small for "
                                     "R_pos = 2^l_pos (see scripts/noise_model.py pacc)");
        }
        generate_sparse_ternary(sk, hamming);
        if( !sparse_key_accepted(sparse_key_gaps(sparse_key_positions(sk)), B) ) continue;
        if( !find_inverse(f_ptr, sk, *engine_q, workspace, n, q) ) continue;
        sk.inverse_ntt_to_coeff(engine_q.get());
        sk_inv.inverse_ntt_to_coeff(engine_q.get());
        break;
    }
    if( two_key_on ) {
        uint64_t* F_ptr = finv.get_ntt_data();
        while( true ) {
            generate_random_ternary(f);
            if( !find_inverse(F_ptr, f, *engine_q, workspace, n, q) ) continue;
            f.inverse_ntt_to_coeff(engine_q.get());
            // R4-1: with the key switch at Q', F must also be invertible mod Q' (else redraw: this changes
            // the random stream in raised mode only); NTT(F^-1 mod Q') is kept for gen_ks_key()
            if( ks_raised() && !inverse_mod_ks(f, workspace) ) continue;
            finv.inverse_ntt_to_coeff(engine_q.get());
            break;
        }
    }

    workspace.resize(N);
    uint64_t* inv_ptr = finv_acc.get_ntt_data();

    while( true ) {
        generate_random_ternary(f_acc);
        f_acc *= 2*msg_p; f_acc[0] += 1;   // P3-C: f_Q = 1 + 2p f' (p = 2: 1 + 4f', the binary scheme)
        if( !find_inverse(inv_ptr, f_acc, *engine_Q, workspace, N, Q) ) continue;
        f_acc.inverse_ntt_to_coeff(engine_Q.get());
        finv_acc.inverse_ntt_to_coeff(engine_Q.get());
        break;
    }
    acc_key_ready = true;
}

void AmortizedScheme::gen_bs_key(uint64_t delta)
{
    printf("Reject Sampling: h=%ld, L_pos=%ld, B=%u\n", hamming, l_pos, (1<<l_pos));

    const Poly& sk = bs_key();   // P3-A: the sparse key (f, or f_s in two-key mode)
    const std::vector<size_t> idx  = sparse_key_positions(sk);
    const std::vector<size_t> gaps = sparse_key_gaps(idx);
    assert(static_cast<size_t>(hamming)==idx.size());

    Poly v0(N,Q), v1(N,Q);
    v0[0] = 0; v1[0] = 1;

    bsk_pos.resize(hamming);
    bsk_sgn.resize(hamming);

    for( size_t i=0; i<hamming; i++ ) {
        bsk_pos[i].resize(l_pos);
        size_t val = gaps[i];

        for( size_t j=0; j<l_pos; j++ ) {
            auto v = (val&1) ? v1 : v0;
            bsk_pos[i][j] = encryptVec(v, delta);
            val >>= 1;
        }
        auto v = (sk[idx[i]]==1) ? v0 : v1;
        bsk_sgn[i] = encryptVec(v, delta);
    }

    for( auto& row : bsk_pos ) {
        for( auto& ct : row ) {
            for( auto& p : ct ) { p.mark_ntt_only(); p.release_coeff(); }
        }
    }

    for( auto& ct : bsk_sgn ) {
        for( auto& p : ct ) { p.mark_ntt_only(); p.release_coeff(); }
    }
}

void AmortizedScheme::gen_automorphism_ks_key()
{
    auto f_acc_conjugated = helper::automorphism(f_acc, -1);
    ksk_aut = create_poly_vector(l_aut, N, Q);

    Poly r(N, Q);
    auto engine = engine_Q.get();
    uint64_t* finv_ntt = finv_acc.get_ntt_data(engine);

    for( size_t j=0; j<l_aut; j++ ) {

        const uint64_t g = gadget_aut.mat[j];
        generate_acc_noise(r, acc_noise_);

        for( size_t i=0; i<N; i++ ) {
            uint64_t add = static_cast<uint64_t>((static_cast<unsigned __int128>(g) * f_acc_conjugated[i]) % Q);

            r[i] += add;
            if( r[i]>=Q ) r[i] -= Q;
        }
        uint64_t* r_ntt = r.get_ntt_data(engine);
        uint64_t* ksk_aut_ntt = ksk_aut[j].get_ntt_data();
        intel::hexl::EltwiseMultMod(ksk_aut_ntt, r_ntt, finv_ntt, N, Q, 1);
        ksk_aut[j].mark_ntt_only();
        ksk_aut[j].release_coeff();
    }
}

void AmortizedScheme::gen_gadget_matrix(uint64_t base_q, uint64_t drop_q,
                                        const std::vector<uint32_t>& widths_Q, const std::vector<uint32_t>& widths_aut)
{
    gadget_q = helper::init_gadget(base_q, q_ks, drop_q);   // R4-1: at the key-switch modulus (q, or Q')
    l_q = gadget_q.L;

    // both exact gadgets must cover log2 Q; the error names the option that sets the widths (the
    // automorphism gadget keeps its preset widths when only ACC_Q or ACC_WIDTHS is given)
    auto check_cover = [](const std::vector<uint32_t>& w, const char* which, const char* option) {
        uint64_t total = 0;
        std::string ws;
        for( size_t j=0; j<w.size(); j++ ) { total += w[j]; ws += (j ? "," : "") + std::to_string(w[j]); }
        const uint64_t bits = std::bit_width(Q-1);
        if( !w.empty() && total<bits ) {
            throw std::runtime_error(std::string(which) + " gadget widths {" + ws + "} cover " + std::to_string(total)
                                     + " bits, but Q = " + std::to_string(Q) + " needs " + std::to_string(bits)
                                     + ": give widths that cover it with " + option);
        }
    };
    check_cover(widths_Q, "accumulator", "-DACC_WIDTHS=...");
    check_cover(widths_aut, "automorphism", "-DAUT_WIDTHS=... (ACC_WIDTHS does not change the automorphism gadget)");

    gadget_Q = helper::init_gadget_widths(widths_Q, Q);
    l_Q = gadget_Q.L;

    gadget_aut = helper::init_gadget_widths(widths_aut, Q);
    l_aut = gadget_aut.L;

    // R4-3: today's P2 layout with gadget_Q (set_p2_schedule() may replace it before the P2 keys); no random number is
    // drawn. R4-3b: set before the kernel plan, which follows the schedule (kernel_shape(): today's layout adds no P2 shape)
    sched_ = p2::Schedule::today(l_pos, gadget_Q);

    // R4-2: the kernel plan's bound verdicts at these gadgets (same request and CPU: the same back end and
    // engine, which stays as it is)
    const kern::NttEngine engine_before = kplan.ntt;
    kplan = kern::make_plan(kplan.requested, kplan.source, kplan.caps, Q, N, kernel_shape());
    if( kplan.ntt!=engine_before ) throw std::logic_error("gen_gadget_matrix: the kernel plan changed its NTT engine");

    // R4-3: the reference plans of the schedule's gadgets (gadget_Q's: kplan.ref's values), after the plan (they read its
    // shape's L_aut)
    plan_schedule_refs();

    printf("Gadget decomposition: (b_q,l_q,drop_q)=(%lu,%lu,%lu) widths_Q=%s (l_Q=%lu) widths_aut=%s (l_aut=%lu)\n",
           base_q, l_q, drop_q, helper::gadget_str(gadget_Q).c_str(), l_Q, helper::gadget_str(gadget_aut).c_str(), l_aut);
    printf("Accumulator: Q=%lu, bsk/ksk_aut noise variance %.3g\n", Q, acc_noise_.variance());
}


//---------------------------
//   Accumulator
//---------------------------

void AmortizedScheme::sign_rotate(std::vector<Poly>& ACC, const Poly& ci, std::vector<Poly>& bsk)
{
    PROF_CAT(prof::CAT_SIGN);
    auto len = ACC.size();
    std::vector<Poly> vec = create_poly_vector(l_Q, N, Q);
    auto engine = engine_Q.get();

    Poly p(N, Q);
    Poly out(N, Q);
    for( size_t k=0; k<len; k++ ) {
        const uint64_t c = ci[k];
        int64_t val = (c>Q/2) ? static_cast<int64_t>(c)-static_cast<int64_t>(Q) : static_cast<int64_t>(c);
        if( val==0 ) continue;

        {
            PROF_SEG(prof::SEG_MOVE);
            helper::rotate(p,   ACC[k],  val);
            helper::rotate(out, ACC[k], -val);
            intel::hexl::EltwiseSubMod(out.data(), out.data(), p.data(), N, Q);
        }

#ifdef ENABLE_PROFILE
        ++ep_count_sign;
#endif

        external_product_ntt(out, bsk, vec);

        uint64_t* p_ptr   = p.get_ntt_data(engine);
        uint64_t* out_ptr = out.get_ntt_data();
        PROF_SEG(prof::SEG_MOVE);
        intel::hexl::EltwiseAddMod(out_ptr, out_ptr, p_ptr, N, Q);
        std::swap(ACC[k], out);
    }
}

void AmortizedScheme::mpmul(std::vector<Poly>& ACC, std::vector<std::vector<Poly>>& bsk,
        std::vector<Poly>& vec, std::vector<Poly>& buf, const LegacyLayerHook& layer_hook)
{
    auto len = ACC.size();
    auto engine = engine_Q.get();
    {
        PROF_CAT(prof::CAT_CONV);
        for( size_t j=0; j<len; j++ ) ACC[j].get_ntt_data(engine);
    }

    Poly conj(N, Q);
    uint64_t* conj_ptr = conj.get_ntt_data();

    for( size_t i=0; i<l_pos; i++ ) {
        size_t rot = 1ULL << i;

        for( size_t j=0; j<rot; j++ ) {
            {
                PROF_CAT(prof::CAT_AUTKS);
                const uint64_t* rot_ptr = ACC[len-rot+j].get_ntt_data(engine);
                {
                    PROF_SEG(prof::SEG_MOVE);
                    for( size_t k=0; k<N; k++ ) conj_ptr[k] = rot_ptr[N-1-k];
                }

                conj.mark_ntt_only();
                conj.inverse_ntt_to_coeff(engine);
                autKeySwitching(buf[j], conj);
            }

            PROF_CAT(prof::CAT_CMUX);
            const uint64_t* acc_ptr = ACC[j].get_ntt_data(engine);
            uint64_t* buf_ptr = buf[j].get_ntt_data(engine);
            {
                PROF_SEG(prof::SEG_MOVE);
                intel::hexl::EltwiseSubMod(buf_ptr, buf_ptr, acc_ptr, N, Q);
            }
            buf[j].inverse_ntt_to_coeff(engine);

#ifdef ENABLE_PROFILE
            ++ep_count_mpmul;
#endif

            external_product_ntt(buf[j], bsk[i], vec);
            PROF_SEG(prof::SEG_MOVE);
            intel::hexl::EltwiseAddMod(buf_ptr, buf_ptr, acc_ptr, N, Q);
        }
        for( size_t j=rot; j<len; j++ ) {
            PROF_CAT(prof::CAT_CMUX);
            const uint64_t* rot_ptr = ACC[j-rot].get_ntt_data(engine);
            const uint64_t* acc_ptr = ACC[j].get_ntt_data(engine);
            uint64_t* buf_ptr = buf[j].get_ntt_data();
            {
                PROF_SEG(prof::SEG_MOVE);
                intel::hexl::EltwiseSubMod(buf_ptr, rot_ptr, acc_ptr, N, Q);
            }

            buf[j].mark_ntt_only();
            buf[j].inverse_ntt_to_coeff(engine);

#ifdef ENABLE_PROFILE
            ++ep_count_mpmul;
#endif

            external_product_ntt(buf[j], bsk[i], vec);
            PROF_SEG(prof::SEG_MOVE);
            intel::hexl::EltwiseAddMod(buf_ptr, buf_ptr, acc_ptr, N, Q);
        }
        std::swap(ACC, buf);
        if( layer_hook ) layer_hook(i, ACC);
    }
    PROF_CAT(prof::CAT_CONV);
    for( size_t j=0; j<len; j++ ) ACC[j].inverse_ntt_to_coeff(engine);
}


//---------------------------
//   Bootstrapping
//---------------------------

Poly AmortizedScheme::scale_to_exponent(const Poly& ct) const
{
    Poly scaled(n, q);
    for( size_t i=0; i<n; i++ ) scaled[i] = (ct[i]*2*N + q/2) / q;
    return scaled;
}

Poly AmortizedScheme::bootstrapping(BootContext& ctx, Poly& ct)
{
#if defined(LEGACY_BOOTSTRAP)
    return bootstrapping_legacy(ctx, ct);
#elif defined(BLIND_ROTATION_P2)
    return bootstrapping_p2(ctx, ct);
#else
    return bootstrapping_ntt(ctx, ct);
#endif
}

// R4-5: the original blind rotation stays serial (member temporaries, keys unfolded in place); only
// its external key switch takes the context
Poly AmortizedScheme::bootstrapping_legacy(BootContext& ctx, Poly& ct, const Poly& tv, const Poly& tv_wrap, uint64_t offset)
{
    if( bsk_sgn.size()!=hamming || bsk_pos.size()!=hamming ) throw std::runtime_error("1-bit bootstrapping keys missing: call gen_bs_key()");
    if( ksk_aut.size()!=l_aut ) throw std::runtime_error("ksk_aut missing: call gen_automorphism_ks_key()");
    if( keys_folded ) restore_legacy_keys();

    Poly scaled = scale_to_exponent(bs_input(ct));

    std::vector<Poly> ACC(n, tv);
    for( size_t k=first_wrapping_acc(); k<n; k++ ) ACC[k] = tv_wrap;
    std::vector<Poly> vec = create_poly_vector(l_Q, N, Q);
    std::vector<Poly> buf = create_poly_vector(n, N, Q);

    for( size_t k=0; k<hamming; k++ ) {
        sign_rotate(ACC, scaled, bsk_sgn[k]);
        mpmul(ACC, bsk_pos[k], vec, buf);
    }

    // R4-1: Q -> q_ks (q, or Q' in raised mode); keySwitching() ends at q
    std::vector<Poly> res = create_poly_vector(n, N, q_ks);
    {
        PROF_CAT(prof::CAT_EXTKS);
        PROF_SEG(prof::SEG_MOVE);
        for( size_t k=0; k<n; k++ ) {
            ACC[k] += offset;
            modulusSwitching(res[k], ACC[k], q_ks);
        }
    }
    return keySwitching(res, &ctx);
}

//---------------------------
//   P0-A: NTT-domain accumulators
//---------------------------

// Exact gadget, sum_j g_j d_j = D (mod Q) and NTT is linear, so
//   sum_j NTT(d_j) * K_j = NTT(D) * K_0 + sum_{j>=1} NTT(d_j) * (K_j - g_j K_0).
// Folding the key once lets an external product skip the NTT of digit 0.
void AmortizedScheme::fold_key(std::vector<Poly>& key, const helper::Gadget& g, uint64_t mod, bool to_folded)
{
    if( g.kind!=helper::Gadget::EXACT || g.drop ) {
        throw std::runtime_error("fold_key: " + helper::gadget_name(g) + ": folding (K_0, K_j - g_j K_0) needs an "
                                 "exact gadget (sum_j g_j d_j = x)");
    }
    if( key.size()!=g.L ) throw std::runtime_error("fold_key: key/gadget length mismatch");

    const uint64_t* k0 = key[0].get_ntt_data();
    const size_t len = key[0].size();
    for( size_t j=1; j<g.L; j++ ) {
        const uint64_t gj = g.mat[j] % mod;
        const uint64_t s  = to_folded ? (mod-gj) % mod : gj;
        uint64_t* kj = key[j].get_ntt_data();
        for( size_t i=0; i<len; i++ ) {
            uint64_t v = kj[i] + mul_mod_u64(s, k0[i], mod);
            kj[i] = (v>=mod) ? v-mod : v;
        }
    }
}

void AmortizedScheme::prepare_ntt_keys()
{
    if( keys_folded ) return;
    for( auto& key : bsk_sgn ) fold_key(key, gadget_Q, Q, true);
    for( auto& row : bsk_pos ) for( auto& key : row ) fold_key(key, gadget_Q, Q, true);
    if( !ksk_aut.empty() ) fold_key(ksk_aut, gadget_aut, Q, true);   // P2 with an even bit count has none
    keys_folded = true;
}

void AmortizedScheme::restore_legacy_keys()
{
    if( !keys_folded ) return;
    for( auto& key : bsk_sgn ) fold_key(key, gadget_Q, Q, false);
    for( auto& row : bsk_pos ) for( auto& key : row ) fold_key(key, gadget_Q, Q, false);
    if( !ksk_aut.empty() ) fold_key(ksk_aut, gadget_aut, Q, false);
    keys_folded = false;
}

// R4-2 (plan 3.5): the digit rows j0..L-1 of g^{-1}(INTT(d_hat)) into dig_out, forward-transformed: one
// inverse NTT into w's coefficient row, the decomposition, and g.fwd() forward NTTs in place. The NTTs run
// on the plan's engine; without one, on HEXL's (the R4-5 calls). Every mode's output is the NTT mod Q:
// CANON canonical (both engines: bit-identical), TWO_Q below 2Q, RAW below 21Q (HEXL: output factor 4,
// below 4Q). The inverse output is always canonical (the decomposition needs it).
void AmortizedScheme::decompose_ntt_to(const uint64_t* d_hat, const helper::Gadget& g, ThreadWs& w, uint64_t* dig_out,
                                       kern::FwdMode mode)
{
    decompose_at(*engine_Q, acc_ntt.get(), Q, d_hat, g, w, dig_out, mode);
}

// the body of decompose_ntt_to on given engines at modulus mod (R4-2: also the P2 layers of a ring at
// another modulus, AccRing)
void AmortizedScheme::decompose_at(intel::hexl::NTT& hexl, const kern::AccNtt* eng, uint64_t mod, const uint64_t* d_hat,
                                   const helper::Gadget& g, ThreadWs& w, uint64_t* dig_out, kern::FwdMode mode)
{
    if( g.L==0 || w.coeff.size()<N || w.t.size()<N ) {
        throw std::runtime_error("decompose_ntt: the workspace rows do not fit a gadget of " + std::to_string(g.L)
                                 + " digits (size them with prepare_ws())");
    }
    {
        PROF_COUNT_INV(mod, 1);
        PROF_SEG(prof::SEG_NTT);
        if( eng ) eng->inverse(w.coeff.data(), d_hat);
        else      hexl.ComputeInverse(w.coeff.data(), d_hat, 1, 1);
    }
    {
        PROF_COUNT_DECOMP(mod, 1);
        PROF_SEG(prof::SEG_DECOMP);
        helper::gadget_decompose_raw(dig_out, w.coeff.data(), N, mod, g, g.j0(), w.t.data());
    }
    const size_t rows = g.fwd();
    for( size_t r=0; r<rows; r++ ) {
        uint64_t* dj = dig_out + r*N;
        PROF_COUNT_FWD(mod, 1);
        PROF_SEG(prof::SEG_NTT);
        if( eng ) eng->forward(dj, dj, mode);
        else      hexl.ComputeForward(dj, dj, 1, mode==kern::FwdMode::RAW ? 4 : 1);
    }
}

// out = <g^{-1}(INTT(d_hat)), key> in the NTT domain, key folded by fold_key().
// One inverse NTT and L-1 forward NTTs, into the rows of the thread's workspace w (prepare_ws()).
void AmortizedScheme::decompose_ntt(ThreadWs& w, const uint64_t* d_hat, const helper::Gadget& g)
{
    const size_t L = g.L;
    // the rows are sized before (prepare_ws(): for gadget_Q and gadget_aut, and the wrappers for their
    // g); a gadget they do not fit is refused here instead of written past (inside a region the
    // exception is rethrown after it, rule R6). decompose_ntt_to writes g.fwd() digit rows.
    if( L==0 || w.dig.size()<g.fwd()*N || w.coeff.size()<N || w.t.size()<N ) {
        throw std::runtime_error("decompose_ntt: the workspace rows do not fit a gadget of " + std::to_string(L)
                                 + " digits (size them with prepare_ws())");
    }
    decompose_ntt_to(d_hat, g, w, w.dig.data());
}

//---------------------------
//   R4-2b: single blocks (K = 1) of the P0 path and the odd 1-bit layer (include/kernels/abi.h)
//---------------------------

namespace {

// the extra term of an external product from ep_ntt's optional arguments (a single block takes one: an addend together
// with an extra product runs the reference body, see blocked_step)
kern::SingleExtra single_extra(const uint64_t* add, const uint64_t* mul_a)
{
    return mul_a ? kern::SingleExtra::MUL : add ? kern::SingleExtra::ADD : kern::SingleExtra::NONE;
}

// R4-3: the single blocks (and S3b's P2 blocks) take exact gadgets only: their operand rows start with the source (P0-A
// folding); an approximate gadget's rows are all digit rows, which the reference path takes (mac_operands)
bool exact_gadget(const helper::Gadget& g)
{
    return g.kind==helper::Gadget::EXACT && g.drop==0;
}

// the blocked single step of an external product with the gadget g under the MAC plan m, or null (the reference body):
// ep_ntt's contract allows an addend and an extra product together (no caller passes both), the blocks take one.
// R4-3 (spec S4 3.E; recheck A2): exact gadgets only (an approximate one runs the reference path; S4b may add blocks)
const kern::MacStep* blocked_step(const kern::MacPlan& m, const helper::Gadget& g, const uint64_t* add, const uint64_t* mul_a)
{
    if( !exact_gadget(g) ) return nullptr;
    return (add && mul_a) ? nullptr : m.single(single_extra(add, mul_a), g.L);
}

// the entry of a blocked single step for S sources of L digits (the plan made sure it exists)
kern::SingleFn single_entry(const kern::MacStep& st, kern::SingleExtra e, size_t S, size_t L)
{
    return st.set->single[static_cast<unsigned>(kern::KeyAccess::RowsU64)][static_cast<unsigned>(e)][S-1][kern::d_slot(L)];
}

// one external product as a single block (S = 1): out = extra + <operand rows, key>, reduced once; the digit rows of
// d_hat are in dig (decomposed by the caller in the step's forward mode). The reference's inner_product_lazy sums the
// same products and reduces to [0, Q) too (any chunking): the same residue (Lemma U).
void single_one(const kern::MacStep& st, const kern::RedData& red, const helper::Gadget& g, const uint64_t* dig, uint64_t* out,
                const uint64_t* d_hat, const std::vector<Poly>& key, const uint64_t* add, const uint64_t* mul_a, const uint64_t* mul_b)
{
    const size_t L = g.L;
    if( L+1>helper::kMaxTerms ) throw std::runtime_error("ep_ntt: too many gadget digits");   // checked before any region
    if( key.size()<L ) throw std::runtime_error("ep_ntt: the key has fewer rows than the gadget has digits");
    if( add && mul_a ) throw std::logic_error("ep_ntt: a single block takes an addend or an extra product, not both");
    const uint64_t* a[helper::kMaxTerms];
    const uint64_t* keys[helper::kMaxTerms];
    AmortizedScheme::mac_operands(d_hat, g, dig, a);
    for( size_t j=0; j<L; j++ ) keys[j] = key[j].get_ntt_data();
    const uint64_t* ad[1] = { add };
    const uint64_t* mx[1] = { mul_a };
    const uint64_t* my[1] = { mul_b };
    uint64_t* outs[1] = { out };
    kern::SingleArgs A{};
    A.a = a; A.keys = keys; A.add = ad; A.mul_x = mx; A.mul_y = my; A.outs = outs;
    A.D = static_cast<uint32_t>(L); A.S = 1;
    single_entry(st, single_extra(add, mul_a), 1, L)(&A, &red);
}

}  // namespace

AmortizedScheme::LayerBlocks AmortizedScheme::single_blocks(const kern::MacStep& st, kern::SingleExtra e, size_t L)
{
    LayerBlocks lb;
    lb.st = &st;
    for( size_t S=1; S<=kern::kMaxBlockS; S++ ) lb.single[S-1] = kern::single_fn(*st.set, kern::KeyAccess::RowsU64, e, S, L);
    return lb;
}

void AmortizedScheme::ep_ntt(ThreadWs& w, uint64_t* out, const uint64_t* d_hat, const std::vector<Poly>& key, const helper::Gadget& g,
                             const uint64_t* add, const uint64_t* mul_a, const uint64_t* mul_b)
{
#ifdef ENABLE_PROFILE
    ++ep_count;
#endif
    const size_t L = g.L;
    // R4-2b: one single block where the plan runs this step blocked for g (its digit rows in the step's forward mode);
    // R4-3: exact gadgets only
    if( const kern::MacStep* st = blocked_step(kplan.mac, g, add, mul_a) ) {
        if( L==0 || w.dig.size()<g.fwd()*N || w.coeff.size()<N || w.t.size()<N ) {
            throw std::runtime_error("decompose_ntt: the workspace rows do not fit a gadget of " + std::to_string(L)
                                     + " digits (size them with prepare_ws())");
        }
        decompose_ntt_to(d_hat, g, w, w.dig.data(), st->fwd);
        PROF_SEG(prof::SEG_MAC);
        PROF_COUNT_MAC(Q, L + (mul_a ? 1 : 0));   // the extra X^a * ACC term of the sign step included
        single_one(*st, kplan.mac.red, g, w.dig.data(), out, d_hat, key, add, mul_a, mul_b);
        return;
    }
    decompose_ntt(w, d_hat, g);
    {
        PROF_SEG(prof::SEG_MAC);
        if( L+1>helper::kMaxTerms ) throw std::runtime_error("ep_ntt: too many gadget digits");   // checked before any region
        const uint64_t* a[helper::kMaxTerms];
        const uint64_t* b[helper::kMaxTerms];
        // R4-3: the operand rows of g (mac_operands: an exact gadget's d_hat and digit rows 1..L-1 with the folded key, as
        // before; an approximate gadget's L kept digit rows with the unfolded key), then the extra product
        size_t t = mac_operands(d_hat, g, w.dig.data(), a);
        for( size_t j=0; j<t; j++ ) b[j] = key[j].get_ntt_data();
        if( mul_a ) { a[t] = mul_a; b[t] = mul_b; t++; }
        PROF_COUNT_MAC(Q, t);   // the extra X^a * ACC term of the sign step included
        helper::inner_product_lazy(out, a, b, t, add, N, red_Q);
    }
}

// R4-2: ep_ntt(w, ...) at a ring: the same calls, with the gadget g (the ring's, or its g_aut), its decomposition
// engines (decompose_ring) and its reducer; for the scheme's ring (acc_ring()) exactly ep_ntt(w, ..., g, ...).
// R4-2b: one single block where the ring's plan runs the step blocked for g.
void AmortizedScheme::ep_ring(const AccRing& ring, const helper::Gadget& g, ThreadWs& w, uint64_t* out, const uint64_t* d_hat,
                              const std::vector<Poly>& key, const uint64_t* add, const uint64_t* mul_a, const uint64_t* mul_b)
{
#ifdef ENABLE_PROFILE
    ++ep_count;
#endif
    const size_t L = g.L;
    if( ring.mac ) {
        if( const kern::MacStep* st = blocked_step(*ring.mac, g, add, mul_a) ) {   // R4-3: exact gadgets only
            decompose_ring(ring, g, w, d_hat, w.dig.data(), st->fwd);
            PROF_SEG(prof::SEG_MAC);
            PROF_COUNT_MAC(ring.Q, L + (mul_a ? 1 : 0));   // the extra X^a * ACC term of the sign step included
            single_one(*st, ring.mac->red, g, w.dig.data(), out, d_hat, key, add, mul_a, mul_b);
            return;
        }
    }
    decompose_ring(ring, g, w, d_hat, w.dig.data(), kern::FwdMode::CANON);
    {
        PROF_SEG(prof::SEG_MAC);
        if( L+1>helper::kMaxTerms ) throw std::runtime_error("ep_ntt: too many gadget digits");   // checked before any region
        const uint64_t* a[helper::kMaxTerms];
        const uint64_t* b[helper::kMaxTerms];
        // R4-3: the operand rows of g (mac_operands, as ep_ntt), then the extra product
        size_t t = mac_operands(d_hat, g, w.dig.data(), a);
        for( size_t j=0; j<t; j++ ) b[j] = key[j].get_ntt_data();
        if( mul_a ) { a[t] = mul_a; b[t] = mul_b; t++; }
        PROF_COUNT_MAC(ring.Q, t);   // the extra X^a * ACC term of the sign step included
        helper::inner_product_lazy(out, a, b, t, add, N, ring.red);
    }
}

// ACC_k <- X^{a_k} ACC_k + ep(ACC_k (X^{-a_k} - X^{a_k}), bsk): same CMux as sign_rotate(),
// with the rotations done as products by NTT(X^{+-a}) taken from a table.
// R4-5: rows are independent and each is updated in place by its owner only, in one region (row
// ranges of par::run_rows; one range for one thread: the serial loop).
// R4-2: at a ring, as the P2 layers (the scheme's acc_ring(): check_ring makes check_acc_config(gadget_Q)'s
// checks there; a test's ring at another modulus runs the same code). The ring's plan refuses the step
// where ACC (NTT(X^-a) + Q - NTT(X^a)) can reach 2^62, (Q-1)(2Q-1) >= 2^62.
// R4-2b: where the ring's MAC plan runs the sign step blocked, the active rows of each range go through single
// blocks of up to S rows (sign_rotate_blocks); the D rows are computed as before (the refusal above stays).
void AmortizedScheme::sign_rotate_ntt(const AccRing& ring, BootContext& ctx, uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk)
{
    check_ring(ring, "sign_rotate_ntt");
    const std::string sign = kern::ref_refusal(ring.ref, kern::RefStage::P0_SIGN);   // R4-2: (Q-1)(2Q-1) < 2^62
    if( !sign.empty() ) throw std::runtime_error("sign_rotate_ntt: " + sign);
    prepare_ws(ctx, ring.g);
    // R4-3: single blocks for an exact gadget only (blocked_step's rule; the P0 sign step's gadget is gadget_Q)
    if( const kern::MacStep* st = exact_gadget(*ring.g) ? ring.blocked(kern::MacLayer::SINGLE_MUL, ring.g->L) : nullptr ) {
        if( bsk.size()<ring.g->L ) throw std::runtime_error("sign_rotate_ntt: the key has fewer rows than the gadget has digits");
        const LayerBlocks lb = single_blocks(*st, kern::SingleExtra::MUL, ring.g->L);
        prepare_blk(ctx, ring.g->fwd());
        par::run_rows(ctx, n, false, [&](ThreadWs& w, size_t k_b, size_t k_e) { sign_rotate_blocks(ring, w, acc, scaled, bsk, k_b, k_e, lb); });
        return;
    }
    par::run_rows(ctx, n, false, [&](ThreadWs& w, size_t k_b, size_t k_e) { sign_rotate_rows(ring, w, acc, scaled, bsk, k_b, k_e); });
}

void AmortizedScheme::sign_rotate_rows(const AccRing& ring, ThreadWs& w, uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk,
                                       size_t k_b, size_t k_e)
{
    PROF_CAT(prof::CAT_SIGN);
    const uint64_t Qr = ring.Q;
    const helper::LazyReducer red = ring.red;
    const uint64_t* pw = ring.tab->psi_pow.data();
    const uint64_t* ex = ring.tab->slot_exp.data();
    for( size_t k=k_b; k<k_e; k++ ) {
        const uint64_t a = scaled[k];
        if( a==0 ) continue;   // same skip rule as sign_rotate() (val==0)

        uint64_t* acc_k = acc + k*N;
        {
            PROF_SEG(prof::SEG_MOVE);
            // m = NTT(X^a), D^ = ACC^ * (NTT(X^-a) - m)
            const uint64_t mask = 2*N-1;
            uint64_t* m = w.m.data();
            uint64_t* D = w.D.data();
            for( size_t i=0; i<N; i++ ) {
                const uint64_t e  = ex[i]*a;
                const uint64_t mp = pw[e & mask];
                const uint64_t mn = pw[(0-e) & mask];
                m[i] = mp;
                D[i] = red.reduce(helper::mul_u32(acc_k[i], mn + Qr - mp));
            }
            PROF_COUNT_MAC(Qr, 1);   // D^ = ACC^ (NTT(X^-a) - NTT(X^a))
        }

#ifdef ENABLE_PROFILE
        ++ep_count_sign;
#endif

        // ACC^ <- ep(D^) + ACC^ * m, one reduction: out = acc_k is also the extra product's operand, which
        // inner_product_lazy reads before it stores the slot (in the chunked loop too)
        ep_ring(ring, *ring.g, w, acc_k, w.D.data(), bsk, nullptr, acc_k, w.m.data());
    }
}

// R4-2b: the sign step's active rows (a != 0, the same skip rule) gathered into single blocks of up to S rows: per row
// m = NTT(X^a) and D^ = ACC^ (NTT(X^-a) - m) as sign_rotate_rows computes them (in the blocks' rows), its decomposition,
// then one block per group: ACC^_k <- <operand rows of D^_k, bsk> + ACC^_k m_k, in place over ACC^_k (the block reads
// every row of a slot vector before it stores it: the aliasing of the reference, abi.h). A range's last group may hold
// 1..3 rows (remainders).
void AmortizedScheme::sign_rotate_blocks(const AccRing& ring, ThreadWs& w, uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk,
                                         size_t k_b, size_t k_e, const LayerBlocks& lb)
{
    PROF_CAT(prof::CAT_SIGN);
    constexpr size_t S = BlkRows::kS;
    const helper::Gadget& g = *ring.g;
    const kern::MacStep& st = *lb.st;
    const uint64_t Qr = ring.Q;
    const helper::LazyReducer red = ring.red;
    const uint64_t* pw = ring.tab->psi_pow.data();
    const uint64_t* ex = ring.tab->slot_exp.data();
    const size_t L = g.L;
    const uint64_t* keys[helper::kMaxTerms];
    for( size_t j=0; j<L; j++ ) keys[j] = bsk[j].get_ntt_data();
    const uint64_t* a[S*helper::kMaxTerms];
    const uint64_t* mx[S];
    const uint64_t* my[S];
    uint64_t* outs[S];
    kern::SingleArgs A{};
    A.a = a; A.keys = keys; A.mul_x = mx; A.mul_y = my; A.outs = outs; A.D = static_cast<uint32_t>(L);
    for( size_t k=k_b; k<k_e; ) {
        size_t cnt = 0;
        for( ; k<k_e && cnt<S; k++ ) {
            const uint64_t av = scaled[k];
            if( av==0 ) continue;   // same skip rule as sign_rotate() (val==0)
            uint64_t* acc_k = acc + k*N;
            uint64_t* m = BlkRows::row(w, BlkRows::m(cnt));
            uint64_t* D = BlkRows::row(w, BlkRows::d(cnt));
            {
                PROF_SEG(prof::SEG_MOVE);
                // m = NTT(X^a), D^ = ACC^ * (NTT(X^-a) - m)
                const uint64_t mask = 2*N-1;
                for( size_t i=0; i<N; i++ ) {
                    const uint64_t e  = ex[i]*av;
                    const uint64_t mp = pw[e & mask];
                    const uint64_t mn = pw[(0-e) & mask];
                    m[i] = mp;
                    D[i] = red.reduce(helper::mul_u32(acc_k[i], mn + Qr - mp));
                }
                PROF_COUNT_MAC(Qr, 1);   // D^ = ACC^ (NTT(X^-a) - NTT(X^a))
            }
#ifdef ENABLE_PROFILE
            ++ep_count_sign; ++ep_count;
#endif
            uint64_t* dig = BlkRows::dig(w, cnt);
            decompose_ring(ring, w, D, dig, st.fwd);
            mac_operands(D, g, dig, a + cnt*L);
            mx[cnt] = acc_k;
            my[cnt] = m;
            outs[cnt] = acc_k;
            cnt++;
        }
        if( cnt==0 ) break;
        PROF_SEG(prof::SEG_MAC);
        PROF_COUNT_MAC(Qr, cnt*(L + 1));   // the extra X^a * ACC term included, as ep_ring counts it
        A.S = static_cast<uint32_t>(cnt);
        lb.single[cnt-1](&A, &ring.mac->red);
    }
}

// Same layers as mpmul(); wrapped entries use the NTT-domain automorphism and ep_ntt with ksk_aut.
void AmortizedScheme::mpmul_ntt(BootContext& ctx, uint64_t*& acc, uint64_t*& buf, const std::vector<std::vector<Poly>>& bsk,
                                const std::vector<Poly>& ksk, const NttLayerHook& layer_hook)
{
    for( size_t i=0; i<l_pos; i++ ) {
        cmux_layer_ntt(ctx, acc, buf, 1ULL << i, bsk[i], ksk);
        std::swap(acc, buf);
        if( layer_hook ) layer_hook(i, acc);
    }
}

// buf_j = CMux(bit; ACC_j, ACC_{j-rot}); entries j < rot take KS(aut(ACC_{n-rot+j})) instead.
// R4-5: out of place (acc is only read), so the rows can be divided among owners in any way; one
// region per layer (row ranges of par::run_rows).
// R4-2b: at a ring (the scheme's acc_ring(): exactly the checks and calls of before), with single blocks of up to S
// rows where the ring's plan runs the CMux steps (and, for the rows j < rot, the ksk_aut steps) blocked.
// R4-3 (spec S4 3.E; recheck A2): the P2 tail runs at its layer's ring (its gadget, possibly approximate: then the CMux
// steps run the reference path); the blocked path needs exact gadgets (the CMux step's and the ksk_aut step's, which
// is always the preset's gadget_aut: critique F4).
void AmortizedScheme::cmux_layer_ntt(const AccRing& ring, BootContext& ctx, const uint64_t* acc, uint64_t* buf, size_t rot,
                                     const std::vector<Poly>& bsk, const std::vector<Poly>& ksk)
{
    const helper::Gadget& ga = ring.aut_gadget();
    check_ring(ring, "cmux_layer_ntt");
    if( rot ) {
        if( ga.L+1>helper::kMaxTerms ) throw std::runtime_error("ep_ntt: too many gadget digits");
        helper::gadget_decompose_raw_check(ga);
    }
    prepare_ws(ctx, ring.g);
    if( rot ) prepare_ws(ctx, &ga);
    const kern::MacStep* sa = exact_gadget(*ring.g) ? ring.blocked(kern::MacLayer::SINGLE_ADD, ring.g->L) : nullptr;
    const kern::MacStep* sn = rot && exact_gadget(ga) ? ring.blocked(kern::MacLayer::SINGLE_NONE, ga.L) : nullptr;
    if( sa && (!rot || sn) ) {
        if( bsk.size()<ring.g->L || (rot && ksk.size()<ga.L) ) {
            throw std::runtime_error("cmux_layer_ntt: a key has fewer rows than its gadget has digits");
        }
        const LayerBlocks la = single_blocks(*sa, kern::SingleExtra::ADD, ring.g->L);
        const LayerBlocks ln = sn ? single_blocks(*sn, kern::SingleExtra::NONE, ga.L) : LayerBlocks{};
        prepare_blk(ctx, std::max(ring.g->fwd(), rot ? ga.fwd() : size_t(0)));
        par::run_rows(ctx, n, false, [&](ThreadWs& w, size_t j_b, size_t j_e) { cmux_layer_blocks(ring, w, acc, buf, rot, bsk, ksk, j_b, j_e, ln, la); });
        return;
    }
    par::run_rows(ctx, n, false, [&](ThreadWs& w, size_t j_b, size_t j_e) { cmux_layer_rows(ring, w, acc, buf, rot, bsk, ksk, j_b, j_e); });
}

void AmortizedScheme::cmux_layer_rows(const AccRing& ring, ThreadWs& w, const uint64_t* acc, uint64_t* buf, size_t rot,
                                      const std::vector<Poly>& bsk, const std::vector<Poly>& ksk, size_t j_b, size_t j_e)
{
    const size_t len = n;
    const helper::Gadget& ga = ring.aut_gadget();
    for( size_t j=j_b; j<std::min(rot, j_e); j++ ) {
        const uint64_t* acc_j = acc + j*N;
        uint64_t* out = buf + j*N;
        {
            PROF_CAT(prof::CAT_AUTKS);
            {
                PROF_SEG(prof::SEG_MOVE);
                ring.tab->automorphism(w.R.data(), acc + (len-rot+j)*N);
            }
#ifdef ENABLE_PROFILE
            ++ep_count_aut;
#endif
            ep_ring(ring, ga, w, w.KS.data(), w.R.data(), ksk, nullptr, nullptr, nullptr);
        }

        PROF_CAT(prof::CAT_CMUX);
        {
            PROF_SEG(prof::SEG_MOVE);
            intel::hexl::EltwiseSubMod(w.D.data(), w.KS.data(), acc_j, N, ring.Q);
        }
#ifdef ENABLE_PROFILE
        ++ep_count_mpmul;
#endif
        ep_ring(ring, *ring.g, w, out, w.D.data(), bsk, acc_j, nullptr, nullptr);
    }
    for( size_t j=std::max(rot, j_b); j<j_e; j++ ) {
        PROF_CAT(prof::CAT_CMUX);
        const uint64_t* acc_j = acc + j*N;
        uint64_t* out = buf + j*N;
        {
            PROF_SEG(prof::SEG_MOVE);
            intel::hexl::EltwiseSubMod(w.D.data(), acc + (j-rot)*N, acc_j, N, ring.Q);
        }
#ifdef ENABLE_PROFILE
        ++ep_count_mpmul;
#endif
        ep_ring(ring, *ring.g, w, out, w.D.data(), bsk, acc_j, nullptr, nullptr);
    }
}

// R4-2b: the rows [j_b, j_e) of a CMux layer in single blocks of up to S rows; a block never mixes rows j < rot with
// rows j >= rot. Rows j < rot: R_j = aut(ACC_{n-rot+j}), its decomposition (g_aut), one ksk_aut block into S KS rows
// (CAT_AUTKS), then D_j = KS_j - ACC_j; rows j >= rot: D_j = ACC_{j-rot} - ACC_j. Then the D rows' decompositions and
// one CMux block: buf_j = <operand rows of D_j, bsk> + ACC_j (CAT_CMUX). Out of place: acc is only read.
void AmortizedScheme::cmux_layer_blocks(const AccRing& ring, ThreadWs& w, const uint64_t* acc, uint64_t* buf, size_t rot,
                                        const std::vector<Poly>& bsk, const std::vector<Poly>& ksk, size_t j_b, size_t j_e,
                                        const LayerBlocks& lb_aut, const LayerBlocks& lb_cmux)
{
    constexpr size_t S = BlkRows::kS;
    const size_t len = n;
    const helper::Gadget& g = *ring.g;
    const helper::Gadget& ga = ring.aut_gadget();
    const size_t L = g.L, La = ga.L;
    const uint64_t Qr = ring.Q;
    const kern::RedData& red = ring.mac->red;
    const uint64_t* kb[helper::kMaxTerms];
    const uint64_t* kk[helper::kMaxTerms];
    for( size_t j=0; j<L; j++ ) kb[j] = bsk[j].get_ntt_data();
    if( rot ) for( size_t j=0; j<La; j++ ) kk[j] = ksk[j].get_ntt_data();
    const uint64_t* a[S*helper::kMaxTerms];
    const uint64_t* add[S];
    uint64_t* outs[S];
    for( size_t j0=j_b; j0<j_e; ) {
        const bool wrapped = j0<rot;
        const size_t j1 = std::min(j0 + S, wrapped ? std::min(rot, j_e) : j_e);
        const size_t cnt = j1 - j0;
        if( wrapped ) {
            PROF_CAT(prof::CAT_AUTKS);
            for( size_t s=0; s<cnt; s++ ) {
                const size_t j = j0 + s;
                uint64_t* R = BlkRows::row(w, BlkRows::r(s));
                {
                    PROF_SEG(prof::SEG_MOVE);
                    ring.tab->automorphism(R, acc + (len-rot+j)*N);
                }
#ifdef ENABLE_PROFILE
                ++ep_count_aut; ++ep_count;
#endif
                uint64_t* dig = BlkRows::dig(w, s);
                decompose_ring(ring, ga, w, R, dig, lb_aut.st->fwd);
                mac_operands(R, ga, dig, a + s*La);
                outs[s] = BlkRows::row(w, BlkRows::ks(s));
            }
            kern::SingleArgs A{};
            A.a = a; A.keys = kk; A.outs = outs; A.D = static_cast<uint32_t>(La); A.S = static_cast<uint32_t>(cnt);
            PROF_SEG(prof::SEG_MAC);
            PROF_COUNT_MAC(Qr, cnt*La);
            lb_aut.single[cnt-1](&A, &red);
        }
        PROF_CAT(prof::CAT_CMUX);
        for( size_t s=0; s<cnt; s++ ) {
            const size_t j = j0 + s;
            const uint64_t* acc_j = acc + j*N;
            uint64_t* D = BlkRows::row(w, BlkRows::d(s));
            {
                PROF_SEG(prof::SEG_MOVE);
                intel::hexl::EltwiseSubMod(D, wrapped ? BlkRows::row(w, BlkRows::ks(s)) : acc + (j-rot)*N, acc_j, N, Qr);
            }
#ifdef ENABLE_PROFILE
            ++ep_count_mpmul; ++ep_count;
#endif
            uint64_t* dig = BlkRows::dig(w, s);
            decompose_ring(ring, g, w, D, dig, lb_cmux.st->fwd);
            mac_operands(D, g, dig, a + s*L);
            add[s] = acc_j;
            outs[s] = buf + j*N;
        }
        {
            kern::SingleArgs A{};
            A.a = a; A.keys = kb; A.add = add; A.outs = outs; A.D = static_cast<uint32_t>(L); A.S = static_cast<uint32_t>(cnt);
            PROF_SEG(prof::SEG_MAC);
            PROF_COUNT_MAC(Qr, cnt*L);
            lb_cmux.single[cnt-1](&A, &red);
        }
        j0 = j1;
    }
}

// R4-5: the finalize rows live in the context (allocated once, n x N at q_ks) and are written row by
// row: each row has one owner and every coefficient of it is written.
Poly AmortizedScheme::finalize_ntt(BootContext& ctx, const uint64_t* acc, uint64_t offset)
{
    // R4-1: the accumulators are switched Q -> q_ks (q, or Q' in raised mode); keySwitching() ends at q
    prepare_ws(ctx);
    if( ctx.res.size()!=n || ctx.res[0].size()!=N || ctx.res[0].mod()!=q_ks ) ctx.res = create_poly_vector(n, N, q_ks);
    std::vector<Poly>& res = ctx.res;
    par::run_rows(ctx, n, false, [&](ThreadWs& w, size_t k_b, size_t k_e) { finalize_rows(w, res, acc, offset, k_b, k_e); });
    return keySwitching(ctx.res, &ctx);
}

void AmortizedScheme::finalize_rows(ThreadWs& w, std::vector<Poly>& res, const uint64_t* acc, uint64_t offset,
                                    size_t k_b, size_t k_e)
{
    Poly& coeff = w.fin;
    for( size_t k=k_b; k<k_e; k++ ) {
        {
            PROF_CAT(prof::CAT_CONV);
            PROF_COUNT_INV(Q, 1);
            PROF_SEG(prof::SEG_NTT);
            // R4-2: the plan's engine (HEXL's without one); canonical either way. The Poly row of w.fin
            // is not 64-byte aligned: the engine then uses unaligned loads and stores.
            if( acc_ntt ) acc_ntt->inverse(coeff.data(), acc + k*N);
            else          engine_Q->ComputeInverse(coeff.data(), acc + k*N, 1, 1);
        }
        PROF_CAT(prof::CAT_EXTKS);
        PROF_SEG(prof::SEG_MOVE);
        coeff += offset;
        modulusSwitching(res[k], coeff, q_ks);
    }
}

// R4-5: acc and buf are the context's (allocated once); the rows are set from the test vectors here,
// and buf is written in full by each CMux layer before it is read.
Poly AmortizedScheme::bootstrapping_ntt(BootContext& ctx, Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset)
{
    if( bsk_sgn.size()!=hamming || bsk_pos.size()!=hamming ) throw std::runtime_error("1-bit bootstrapping keys missing: call gen_bs_key()");
    if( ksk_aut.size()!=l_aut ) throw std::runtime_error("ksk_aut missing: call gen_automorphism_ks_key()");
    if( !keys_folded ) prepare_ntt_keys();

    Poly scaled = scale_to_exponent(bs_input(ct));

    prepare_arrays(ctx, true);
    uint64_t* acc = ctx.acc.data();
    uint64_t* buf = ctx.buf.data();
    init_arrays(ctx, tv_ntt, tv_wrap_ntt);

    for( size_t k=0; k<hamming; k++ ) {
        sign_rotate_ntt(ctx, acc, scaled, bsk_sgn[k]);
        mpmul_ntt(ctx, acc, buf, bsk_pos[k], ksk_aut);
    }
    return finalize_ntt(ctx, acc, offset);
}


//---------------------------
//   P3-C: multi-bit LUT
//---------------------------
//
// Message m in Z_p (p = 2^k) with a padding bit: the base-ring phase is m q/(2p) + e with
// |e| < q/(4p). Scaled to Z_2N it is m N/p (+ noise): a box of N/p exponents per message.
// After the blind rotation the accumulator of slot K holds tv X^e, e the scaled phase of slot K,
// so the constant coefficient c(e) = (tv X^e)_0 is the looked-up value; c(e + N) = -c(e).
//
// Wrapping: the accumulator that ends at slot K < s_max (s_max the highest position of f) starts
// at index K + n - s_max. It receives the wrapped terms W first, then the automorphism aut
// (X -> X^-1, with the key switch), then the other terms U; its phase exponent is e = U - W.
// Started from tv it would end as aut(tv X^W) X^U = aut(tv X^-e), whose constant coefficient is
// c(-e). Those accumulators therefore start from tv_wrap = aut(tv) and end as
// aut(aut(tv) X^W) X^U = tv X^e. The NAND test vector is even (c(-e) = c(e)), which is why the
// binary scheme never needed this; it still starts every accumulator from T (bit-exact).
//
// Every tv coefficient is an odd multiple of Q/(4p) and the offset Q/(4p) is added to every
// coefficient at the end, so each coefficient of the final message is a multiple of Q/(2p)
// whatever sign the rotations gave it. With f_Q = 1 + 2p f' the f' part then vanishes mod Q (up
// to rounding), as Q/8 and f_Q = 1 + 4f' do for p = 2.
//   e in [0, N - box/2) : L(round(e/box)) Q/(2p) - offset
//   e in [N - box/2, N) : offset - L(0) Q/(2p), so that e + N (phases just below 0, message 0)
//                         reads L(0) Q/(2p) - offset
// The rest of [N - box/2, 2N - box/2) is the padding half of the circle (phase >= q/2 - q/(4p)):
// it gives some multiple of Q/(2p), not a table entry.

void AmortizedScheme::set_message_modulus(uint64_t p)
{
    if( acc_key_ready ) throw std::runtime_error("set_message_modulus() must come before gen_sk_key() (f_Q = 1 + 2p f')");
    if( p<2 || (p & (p-1)) || p>N/2 ) throw std::runtime_error("message modulus p must be a power of two in [2, N/2]");
    msg_p = p;
}

// R4-4: the noise of bsk / ksk_aut; gen_sk_key() checks it against 2p^2 (design_presets 3.1)
void AmortizedScheme::set_acc_noise(const NoiseDist& d)
{
    if( acc_key_ready ) throw std::runtime_error("set_acc_noise() must come before gen_sk_key() (the keys are drawn with it)");
    switch( d.kind ) {
        case NoiseDist::TERNARY: break;
        case NoiseDist::UNIFORM:
            if( d.param<1 ) throw std::runtime_error("set_acc_noise: UNIFORM needs B >= 1 (values -B..B)");
            break;
        case NoiseDist::CBD:
            if( d.param<1 || d.param>1024 ) throw std::runtime_error("set_acc_noise: CBD needs eta in [1,1024] (the sampler's limit)");
            break;
        default:
            throw std::runtime_error("set_acc_noise: unknown noise distribution");
    }
    if( !(d.variance()>0.0) ) throw std::runtime_error("set_acc_noise: the noise variance must be > 0");
    acc_noise_ = d;
}

AmortizedScheme::Lut AmortizedScheme::make_lut(const std::vector<uint64_t>& table) const
{
    const uint64_t p = msg_p;
    if( table.size()!=p ) throw std::runtime_error("make_lut: the table needs p entries");
    for( auto v : table ) if( v>=p ) throw std::runtime_error("make_lut: table values must be < p");

    // round(Q t / (4p)) mod Q for odd t (no ties: Q t is odd and 4p is even)
    auto odd_multiple = [&](int64_t t) -> uint64_t {
        const uint64_t a = static_cast<uint64_t>(t<0 ? -t : t);
        const uint64_t r = static_cast<uint64_t>((static_cast<unsigned __int128>(Q)*a + 2*p) / (4*p)) % Q;
        return (t<0 && r) ? Q-r : r;
    };

    const size_t box = N/p, half = box/2;
    std::vector<uint64_t> c(N);
    for( size_t e=0; e<N; e++ ) {
        c[e] = (e+half < N) ? odd_multiple(2*static_cast<int64_t>(table[(e+half)/box]) - 1)
                            : odd_multiple(1 - 2*static_cast<int64_t>(table[0]));
    }

    Lut lut;
    lut.p = p;
    lut.table = table;
    lut.tv = Poly(N, Q);
    lut.tv[0] = c[0];                                                // (tv X^0)_0 = tv_0
    for( size_t j=1; j<N; j++ ) lut.tv[j] = c[N-j] ? Q-c[N-j] : 0;   // (tv X^e)_0 = -tv_{N-e}
    lut.tv_ntt.assign(N, 0);
    engine_Q->ComputeForward(lut.tv_ntt.data(), static_cast<const Poly&>(lut.tv).data(), 1, 1);
    lut.tv_wrap = helper::automorphism(lut.tv, -1);
    lut.tv_wrap_ntt.assign(N, 0);
    engine_Q->ComputeForward(lut.tv_wrap_ntt.data(), static_cast<const Poly&>(lut.tv_wrap).data(), 1, 1);
    lut.offset = (Q + 2*p) / (4*p);                                  // round(Q/(4p))
    return lut;
}

//---------------------------
//   P3-A: two keys
//---------------------------

void AmortizedScheme::set_two_key(bool on)
{
    if( acc_key_ready ) throw std::runtime_error("set_two_key() must come before gen_sk_key()");
    // R4-1: a raised key switch needs two keys: set_ks_modulus() refuses one key, and this refuses going back to one
    if( !on && ks_raised() ) {
        throw std::runtime_error("set_two_key(false): the key switch is at the raised modulus Q' = " + std::to_string(q_ks) +
                                 ", which needs two keys (with one key the external KSK would put the sparse key at Q'); "
                                 "call set_ks_modulus(q) first");
    }
    two_key_on = on;
}

//---------------------------
//   R4-1: external key switch at a raised modulus Q' under the dense user key F
//---------------------------

void AmortizedScheme::set_ks_modulus(uint64_t mod)
{
    const std::string what = "set_ks_modulus(" + std::to_string(mod) + "): ";
    if( acc_key_ready ) throw std::runtime_error(what + "must come before gen_sk_key() (F^-1 mod Q' and the KSK are made from it)");
    if( gadget_q.L!=0 ) throw std::runtime_error(what + "must come before gen_gadget_matrix() (the gadget is built at the key-switch modulus)");
    if( mod==q ) {   // the default: the key switch at q
        q_ks = q;
        engine_ks_own.reset();
        engine_ks = engine_q.get();
        red_ks = red_q;
        finv_ks_ntt.clear();
        return;
    }
    if( !two_key_on ) {
        throw std::runtime_error(what + "a raised key-switch modulus needs two keys (call set_two_key(true) first): with one key the "
                                 "external KSK would put the sparse key at Q', a modulus its security estimates do not cover");
    }
    if( mod<=q || mod>(1ULL<<30) ) {
        throw std::runtime_error(what + "Q' must satisfy q < Q' <= 2^30 (q = " + std::to_string(q) + "; 2^30 keeps the lazily "
                                 "reduced key switch and the 32-bit KSK words)");
    }
    if( mod%(2*n)!=1 ) throw std::runtime_error(what + "Q' must be = 1 mod 2n (2n = " + std::to_string(2*n) + ") for the n-point NTT");
    if( !intel::hexl::IsPrime(mod) ) throw std::runtime_error(what + "Q' must be prime");
    if( mod==Q ) throw std::runtime_error(what + "Q' must differ from the accumulator modulus Q (transforms are counted by modulus)");
    q_ks = mod;
    engine_ks_own = std::make_unique<intel::hexl::NTT>(n, mod);
    engine_ks = engine_ks_own.get();
    red_ks = helper::LazyReducer(mod);
    finv_ks_ntt.clear();
}

// finv_ks_ntt = NTT(F^-1 mod Q') for the dense key F (coefficients 0, 1, q-1 at q); false if F is not
// invertible mod Q'. F is read through const access only.
bool AmortizedScheme::inverse_mod_ks(const Poly& F, std::vector<uint64_t>& workspace)
{
    Poly Fk(n, q_ks);
    for( size_t i=0; i<n; i++ ) {
        const uint64_t v = F[i];
        Fk[i] = (v==q-1) ? q_ks-1 : v;
    }
    finv_ks_ntt.assign(n, 0);
    if( find_inverse(finv_ks_ntt.data(), Fk, *engine_ks, workspace, n, q_ks) ) return true;
    finv_ks_ntt.clear();
    return false;
}

// K_l = (e_l + 2^l F) / f_s in NTT form, l < bit_width(q-1); e_l rounded Gaussian of standard
// deviation sigma_e: llround() adds 1/12 to its variance, so the model's switch noise is
// n W (sigma_e^2 + 1/12) (R4 final, V5: include/NoiseModel.h two_key_variance(); nothing changes
// here). The switch decomposes with NAF digits (mean 0). Balanced digits of a larger
// base were dropped: their top digit is far from uniform (mean down to about -B/4 for these q), so
// the switch error became mostly a fixed per-key offset and exceeded n l gamma^2 sigma_e^2.
// sigma_e >= 1: below that most e_l are 0 and K_l is the forbidden noiseless ratio 2^l F / f_s.
void AmortizedScheme::gen_two_key_ksk(double sigma_e)
{
    if( !two_key_on ) throw std::runtime_error("gen_two_key_ksk: call set_two_key(true) before gen_sk_key()");
    if( !acc_key_ready ) throw std::runtime_error("gen_two_key_ksk: call gen_sk_key() first");
    if( !(sigma_e>=1.0) || sigma_e>static_cast<double>(q)/64.0 ) {
        throw std::runtime_error("gen_two_key_ksk: sigma_e must be in [1, q/64]");
    }
    gadget_2k = helper::init_gadget(2, q, 0);
    sigma_2k = sigma_e;

    par::assert_serial("gen_two_key_ksk");   // R4-5, rule R4
    static std::mt19937_64 gen = make_seeded_rng();
    std::normal_distribution<double> gauss(0.0, sigma_e);
    const int64_t qq = static_cast<int64_t>(q);

    auto engine = engine_q.get();
    uint64_t* fs_inv_ntt = f_s_inv.get_ntt_data(engine);
    const Poly& F = f;
    Poly e(n, q);
    ksk_2k.assign(gadget_2k.L, std::vector<uint64_t>(n));
    for( size_t l=0; l<gadget_2k.L; l++ ) {
        const uint64_t g = gadget_2k.mat[l] % q;
        for( size_t i=0; i<n; i++ ) {
            int64_t v = std::llround(gauss(gen)) % qq;
            if( v<0 ) v += qq;
            const uint64_t gF = static_cast<uint64_t>((static_cast<unsigned __int128>(g)*F[i]) % q);
            e[i] = (static_cast<uint64_t>(v) + gF) % q;
        }
        intel::hexl::EltwiseMultMod(ksk_2k[l].data(), e.get_ntt_data(engine), fs_inv_ntt, n, q, 1);
    }
}

// c' = sum_l d_l K_l with c = sum_l B^l d_l: c' f_s = sum_l d_l e_l + c F
Poly AmortizedScheme::key_switch_to_sparse(Poly& ct)
{
    if( ksk_2k.empty() || ksk_2k.size()!=gadget_2k.L ) throw std::runtime_error("two-key switching key missing: call gen_two_key_ksk()");
    auto engine = engine_q.get();
    std::vector<Poly> digits = create_poly_vector(gadget_2k.L, n, q);
    helper::naf_decomposition(digits, ct);

    // products < q^2 < 2^46 and at most 32 digits: the sum stays below 2^51, one reduction
    // (mul_u32 needs both factors below 2^32: q < 2^32 is checked in gen_ks_key)
    std::vector<uint64_t> acc(n, 0);
    for( size_t l=0; l<gadget_2k.L; l++ ) {
        const uint64_t* d = digits[l].get_ntt_data(engine);
        const uint64_t* k = ksk_2k[l].data();
        for( size_t i=0; i<n; i++ ) acc[i] += helper::mul_u32(d[i], k[i]);
    }
    Poly res(n, q);
    uint64_t* r = res.get_ntt_data();
    for( size_t i=0; i<n; i++ ) r[i] = red_q.reduce(acc[i]);
    res.inverse_ntt_to_coeff(engine);
    return res;
}

size_t AmortizedScheme::first_wrapping_acc() const
{
    const auto pos = sparse_key_positions(bs_key());   // decreasing; the gaps sum to pos[0] = s_max
    if( pos.empty() ) throw std::runtime_error("first_wrapping_acc: no secret key");
    return n - pos[0];
}

Poly AmortizedScheme::bootstrapping_lut(BootContext& ctx, Poly& ct, const Lut& lut)
{
    if( lut.p!=msg_p || lut.tv_ntt.size()!=N ) {
        throw std::runtime_error("bootstrapping_lut: the LUT was made for another message modulus");
    }
#if defined(LEGACY_BOOTSTRAP)
    return bootstrapping_legacy(ctx, ct, lut);
#elif defined(BLIND_ROTATION_P2)
    return bootstrapping_p2(ctx, ct, lut);
#else
    return bootstrapping_ntt(ctx, ct, lut);
#endif
}

void AmortizedScheme::autKeySwitching(Poly& res, Poly& ct)
{
#ifdef ENABLE_PROFILE
    ++ep_count; ++ep_count_aut;
#endif

    std::vector<Poly> decomp = create_poly_vector(l_aut, N, Q);

    auto engine = engine_Q.get();
    uint64_t* tmp_ptr = tmp_Q.get_ntt_data();
    uint64_t* res_ptr = res.get_ntt_data();

    {
        PROF_SEG(prof::SEG_DECOMP);
        PROF_COUNT_DECOMP(Q, 1);
        helper::gadget_decomposition(decomp, ct, gadget_aut);
    }
    {
        uint64_t* a_ptr = decomp[0].get_ntt_data(engine);
        uint64_t* b_ptr = ksk_aut[0].get_ntt_data();
        PROF_SEG(prof::SEG_MAC);
        intel::hexl::EltwiseMultMod(res_ptr, a_ptr, b_ptr, N, Q, 1);
    }
    for( size_t j=1; j<l_aut; j++ ) {
        uint64_t* a_ptr = decomp[j].get_ntt_data(engine);
        uint64_t* b_ptr = ksk_aut[j].get_ntt_data();
        PROF_SEG(prof::SEG_MAC);
        intel::hexl::EltwiseMultMod(tmp_ptr, a_ptr, b_ptr, N, Q, 1);
        intel::hexl::EltwiseAddMod(res_ptr, res_ptr, tmp_ptr, N, Q);
    }
    PROF_COUNT_MAC(Q, l_aut);
    res.mark_ntt_only();
}


//---------------------------
//   Analysis
//---------------------------

// R4-1: finalize_ntt() adds `offset` to every coefficient, switches Q -> q_ks, key-switches to the
// key-switch target (f: F with two keys, the sparse key with one) and, raised, switches Q' -> q, so
// slot k of its result has the phase (q/Q) phi_k + error, phi_k = ((c_k + offset) f_Q)_0 mod Q. phi_k
// is computed exactly (__int128, O(nN)) and the error, num/Q with num = phase_k Q - q phi_k centred
// mod qQ, is rounded to an integer (at most 1/12 of variance, far below E_ms + E_ks).
std::vector<int64_t> AmortizedScheme::ks_pipeline_errors(std::mt19937_64& gen, uint64_t offset)
{
    std::vector<int64_t> fq(N);   // f_Q, centred (read through const access)
    const Poly& fa = f_acc;
    for( size_t i=0; i<N; i++ ) fq[i] = (fa[i]>Q/2) ? static_cast<int64_t>(fa[i])-static_cast<int64_t>(Q) : static_cast<int64_t>(fa[i]);
    offset %= Q;

    intel::hexl::AlignedVector64<uint64_t> acc(n*N);
    std::vector<uint64_t> c(N), phi(n);
    for( size_t k=0; k<n; k++ ) {
        for( size_t i=0; i<N; i++ ) c[i] = gen() % Q;
        // (c' f_Q)_0 = c'_0 f_Q[0] - sum_{i>=1} c'_{N-i} f_Q[i] (negacyclic), c' = c + offset mod Q
        auto cp = [&](size_t i) -> __int128 { const uint64_t v = c[i] + offset; return static_cast<__int128>(v>=Q ? v-Q : v); };
        __int128 a = cp(0)*fq[0];
        for( size_t i=1; i<N; i++ ) a -= cp(N-i)*fq[i];
        a %= static_cast<__int128>(Q);
        if( a<0 ) a += Q;
        phi[k] = static_cast<uint64_t>(a);
        engine_Q->ComputeForward(acc.data() + k*N, c.data(), 1, 1);
    }
    Poly out = finalize_ntt(acc.data(), offset);
    const Poly ph = phase(out);

    std::vector<int64_t> errs(n);
    const __int128 qQ = static_cast<__int128>(q)*Q;
    for( size_t k=0; k<n; k++ ) {
        __int128 num = (static_cast<__int128>(ph[k])*Q - static_cast<__int128>(q)*phi[k]) % qQ;
        if( num<0 ) num += qQ;
        if( num>qQ/2 ) num -= qQ;
        const __int128 e = (num>=0) ? (num + Q/2)/Q : -((-num + Q/2)/Q);
        errs[k] = static_cast<int64_t>(e);
    }
    return errs;
}

void AmortizedScheme::degree_upper_bound_test(size_t count)
{

    printf("Sampling %zu keys with N=%zu h=%zu\n", count, n, hamming);

    const int num_buckets = std::bit_width(n);
    std::vector<uint64_t> buckets(num_buckets, 0);
    std::vector<uint64_t> workspace(n);

    for( size_t i=0; i<count; i++ ) {

        Poly key(n, q), inv(n,q);
        uint64_t* inv_ptr = inv.get_ntt_data();

        while( true ) {
            generate_sparse_ternary(key, hamming);
            if( !find_inverse(inv_ptr, key, *engine_q, workspace, n, q) ) continue;

            key.inverse_ntt_to_coeff(engine_q.get());
            inv.inverse_ntt_to_coeff(engine_q.get());
            break;
        }

        // same rule as gen_sk_key(): a key passes at R_pos iff max gap < R_pos (last term included)
        const std::vector<size_t> gaps = sparse_key_gaps(sparse_key_positions(key));
        assert(static_cast<size_t>(hamming)==gaps.size());

        size_t m = 0;
        for( auto v : gaps ) if( v>m ) m = v;
        int k = (m==0) ? 0 : (std::bit_width(m) - 1);
        if( k>=num_buckets ) k = num_buckets-1;
        buckets[k]++;

        if( (i+1)%10000 == 0 ) printf("  %zu / %zu\n", (i+1), count);
    }

    printf("Results for n=%zu, h=%zu, samples=%zu\n", n, hamming, count);
    printf("(delta=-log2(pass_rate); pass at B means max|d[i]|<B)\n\n");

    printf("  B       log2(B)  pass_count   pass_rate        delta\n");
    printf("  ------  -------  -----------  --------------   --------\n");

    uint64_t cum = 0;
    for( int k=0; k<num_buckets; k++ ) {
        uint64_t pass = cum;
        double rate = static_cast<double>(pass)/static_cast<double>(count);

        if( k>=1 && k<=20) {
            if( pass==0 ) {
                printf("  2^%-4d  %-7d  %-11llu  %-14s   %s\n", k, k, (unsigned long long)pass, "0", "-");
            } else {
                double delta = -std::log2(rate);
                printf("  2^%-4d  %-7d  %-11llu  %-14.6g   %.3f\n", k, k, (unsigned long long)pass, rate, delta);
            }
        }
        cum += buckets[k];
        if( pass==static_cast<uint64_t>(count) ) break;
    }

    printf("\nRaw histogram (bucket k: max|d[i]| in [2^k, 2^{k+1})):\n");
    for( int k=0; k<num_buckets; k++ ) {
        if( buckets[k]>0 ) {
            printf("  k=%2d  [%8llu, %8llu)  count=%llu\n", k, (unsigned long long)(1ULL<<k),
                      (unsigned long long)(1ULL<<(k+1)), (unsigned long long)buckets[k]);
        }
    }
}

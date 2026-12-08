#ifndef NTRU_H_
#define NTRU_H_

#include <array>
#include <cassert>
#include <deque>
#include <exception>
#include <functional>
#include "Param.h"
#include "helper.h"
#include "Schedule.h"
#include "NTTDomain.h"
#include "Threads.h"
#include "kernels/Kernels.h"


// P1: noise of the bootstrapping keys (EncV) and of ksk_aut, distribution chosen in Param.h
void generate_acc_noise(Poly& poly, const NoiseDist& dist);
// R4-4: the UNIFORM and CBD samplers of generate_acc_noise on a given generator (tests: fixed seeds). CBD<eta>,
// 1 <= eta <= 1024: eta <= 32 draws one 64-bit word per coefficient (the 29ddfcf code: bits 0..eta-1 minus bits
// 32..32+eta-1); eta > 32 draws W = ceil(eta/32) words, words 0..W-2 with 32-bit masks and the last with
// eta - 32(W-1) bits (1..32), and sums popcount(r & m) - popcount((r >> 32) & m) over them (variance eta/2).
// Throws for TERNARY, which has its own generator (generate_random_ternary).
void generate_acc_noise_with(Poly& poly, const NoiseDist& dist, std::mt19937_64& gen);

// Non-zero positions of a sparse key, highest first, and the gaps the blind rotation walks:
// d_i = p_i - p_{i+1} for i < h-1, d_{h-1} = p_{h-1}. Key generation and the REJECT_SAMPLING
// Monte Carlo share this rule: a key is accepted iff every d_i < R_pos (last term included).
std::vector<size_t> sparse_key_positions(const Poly& key);
std::vector<size_t> sparse_key_gaps(const std::vector<size_t>& positions);
bool sparse_key_accepted(const std::vector<size_t>& gaps, size_t R_pos);
// R4-4: delta = -log2 p_acc of the rule above for a weight-h key of [0, n) and R = R_pos: count(h) / C(n, h) with
// count(h) = sum_s F_(h-1)(s) min(R, n - s), F_j(s) the ways j gaps in [1, R-1] sum to s (noise_model.py
// pacc_counts), in double: F rescaled by a power of two after each step (frexp), log2 C(n, h) as
// sum_(i<h) log2((n - i)/(h - i)). h = 0 gives 0; count 0 gives +infinity. O(h n).
double sparse_key_delta_bits(size_t n, size_t h, size_t R);


//---------------------------
//   R4-5: per-thread workspaces and the bootstrap context
//---------------------------
//
// Everything a bootstrap writes lives in a BootContext, one per concurrent bootstrap: the
// accumulator arrays, the finalize rows, the seam rows of split pieces, the key-switch partial
// sums, the cached layer plans, and one ThreadWs per thread with the scratch rows of the external
// products, the P2 layers, the finalize rows and the key switch. Keys and tables are only read
// (through const access, rule R5). AmortizedScheme owns ctx0, which every signature without a
// context uses. Each stage sizes what it needs serially, before it starts (before any parallel
// region), so nothing is allocated while rows are computed.
// One ThreadWs per thread, 64-byte aligned (its rows are separate aligned allocations; the only
// field a region writes in place is fin's flags, by the owning thread).
struct alignas(64) ThreadWs {
    // accumulator ring, N words each: INTT of a source (coeff), decomposition scratch (t), sign-step
    // rows (D, m), automorphism and key-switch rows of a wrapped CMux row (R, KS); dig: digit rows
    // 1..L-1 of the longest accumulator gadget
    intel::hexl::AlignedVector64<uint64_t> coeff, t, dig, D, m, R, KS;
    intel::hexl::AlignedVector64<uint64_t> p2;   // P2 layer rows: (3K + L) N for K one-hot keys
    intel::hexl::AlignedVector64<uint64_t> ks;   // external key switch: gather row, accumulator, l_q digit rows ((l_q + 2) n, at q_ks)
    intel::hexl::AlignedVector64<uint64_t> blk;  // R4-2b: the rows of the blocked MAC (BlkRows; empty where no plan runs a block)
    size_t blk_fwd = 0;                          // R4-2b: the digit rows per source blk was laid out for
    Poly fin;                                    // finalize: one accumulator in the coefficient domain (N at Q)

    ThreadWs() : fin(N, Q) {}
    size_t bytes() const {
        size_t w = coeff.size() + t.size() + dig.size() + D.size() + m.size() + R.size() + KS.size() + p2.size() + ks.size() + blk.size();
        return (w + fin.size())*sizeof(uint64_t);
    }
};

// R4-2b: the rows of the blocked MAC in ThreadWs::blk (include/kernels/abi.h, the blocks' contract), sized serially by
// AmortizedScheme::prepare_blk() only where a ring's MAC plan runs a blocked path (so hexl's workspaces, and the report's
// "context: workspaces" line, stay as they were). Rows of the accumulator ring (kNttN words, the blocks' ring), 64-byte
// aligned. The fixed rows come first, each followed by 8 words of padding, so that consecutive rows sit 64 bytes apart
// mod 4096: the rows one block reads and writes together are at distinct offsets mod 4096 (4K aliasing between the
// stores of a slot vector and the loads of the next ones; S3a timing F-T7). The rows a block stores into come first
// (carry, head, the row-0 copies; the KS outputs of a ksk_aut step), then the rows it only reads (monomials; the single
// steps' R, D and m rows), then the digit rows of the S sources: source s's F rows are contiguous (the decomposition
// writes N-word rows), each source's set 64 bytes further mod 4096 than the one before. The P2 layers and the single
// steps never run at the same time on one workspace: they share the fixed rows.
struct BlkRows {
    static constexpr size_t kS = kern::kBlockS;          // sources per block (K = 4 layers and single blocks)
    static constexpr size_t kR = 3;                      // carry / head / row-0 rows: K - 1 for K = 4 (layer 0 uses U - 1 = 1 of each)
    static constexpr size_t kN = kern::kNttN;
    static constexpr size_t kPad = 8;                    // words: a 64-byte stagger
    static constexpr size_t kStride = kN + kPad;         // words per fixed row
    static constexpr size_t kFixed = 3*kR + 2*kS;        // fixed rows (17)
    // P2 layers
    static constexpr size_t carry(size_t u) { return u; }
    static constexpr size_t head(size_t u)  { return kR + u; }
    static constexpr size_t row0(size_t u)  { return 2*kR + u; }
    static constexpr size_t mono(size_t i)  { return 3*kR + i; }        // i < 2S: source s's X^a (2s) and X^-a (2s+1)
    // single steps
    static constexpr size_t ks(size_t s)    { return s; }               // KS outputs of a ksk_aut step
    static constexpr size_t r(size_t s)     { return kS + s; }          // automorphisms of accumulator rows
    static constexpr size_t d(size_t s)     { return 2*kS + s; }        // D rows (the inputs of the decompositions)
    static constexpr size_t m(size_t s)     { return 3*kS + s; }        // NTT(X^a) of the sign step
    static constexpr size_t words(size_t F) { return kFixed*kStride + kS*(F*kN + kPad); }
    static uint64_t* row(ThreadWs& w, size_t i) { return w.blk.data() + i*kStride; }
    // the w.blk_fwd digit rows of source s (N-word rows, contiguous)
    static uint64_t* dig(ThreadWs& w, size_t s) { return w.blk.data() + kFixed*kStride + s*(w.blk_fwd*kN + kPad); }
};

// R4-3b (Stack A, spec S4 3.N): the rows of a K = 8 layer's blocks (S = 8 sources, K - 1 = 7 carry / head / row-0 rows) in the
// same ThreadWs::blk allocation, laid out as BlkRows (the 64-byte stagger mod 4096, the stored rows first, then source s's F
// digit rows contiguous, each source's set 64 bytes further). BlkRows (S3b's K = 4 layout) is unchanged, so the K = 4 layers
// and the single steps keep their offsets; a K = 8 layer is a middle layer (no monomial rows) and never runs at the same time
// as another layer on one workspace. prepare_blk(ctx, F, 8) sizes blk for both layouts.
struct BlkRows8 {
    static constexpr size_t kS = kern::kBlockS8;         // sources per block (K = 8 layers)
    static constexpr size_t kR = 7;                      // carry / head / row-0 rows: K - 1
    static constexpr size_t kN = BlkRows::kN;
    static constexpr size_t kPad = BlkRows::kPad;
    static constexpr size_t kStride = BlkRows::kStride;
    static constexpr size_t kFixed = 3*kR;               // fixed rows (21)
    static constexpr size_t carry(size_t u) { return u; }
    static constexpr size_t head(size_t u)  { return kR + u; }
    static constexpr size_t row0(size_t u)  { return 2*kR + u; }
    static constexpr size_t words(size_t F) { return kFixed*kStride + kS*(F*kN + kPad); }   // the spec's words8(F)
    static uint64_t* row(ThreadWs& w, size_t i) { return w.blk.data() + i*kStride; }
    static uint64_t* dig(ThreadWs& w, size_t s) { return w.blk.data() + kFixed*kStride + s*(w.blk_fwd*kN + kPad); }
};

struct BootContext {
    int threads = 1;                                  // threads of one bootstrap (set_threads(): 1 without OpenMP)
    par::Sched sched = par::Sched::Dynamic;           // how owners are dealt to threads (OpenMP builds)
    std::vector<ThreadWs> ws;                         // one per thread
    par::RawArray acc, buf;                           // n x N accumulators; buf only for 1-bit layers (P0 path, odd P2 layer);
                                                      // not initialised: first touched by the threads that set the rows
    intel::hexl::AlignedVector64<uint64_t> seams;     // head and tail rows of the split pieces of a layer
    std::vector<Poly> res;                            // finalize rows: n accumulators of degree N at q_ks
    std::vector<intel::hexl::AlignedVector64<uint64_t>> ks_part;   // reduced key-switch partial sums, one per owner (n words)
    std::deque<par::LayerPlan> plans;                 // cached layer plans (deque: references stay valid)
    std::vector<std::exception_ptr> err;              // one slot per thread (rule R6, for the parallel regions)
    int last_team = 0;                                // actual team size of the last region (set by its thread 0)
    int max_team = 0;                                 // largest actual team of the regions since a caller last set it
                                                      // to 0 (the reports' core-time: OpenMP may give fewer threads
                                                      // than team(), e.g. under OMP_THREAD_LIMIT or OMP_DYNAMIC)

    // tests only (simulated pieces in any build): force P owners, and run the owners in reverse order
    int plan_owners = 0;
    bool plan_reverse = false;
    // tests only (T9): called before every piece of a P2 layer, on the thread that runs it
    std::function<void(const par::Piece&)> piece_hook;

    // threads of this context's bootstraps: T in 1..kMaxThreads; always 1 without OpenMP and in
    // ENABLE_PROFILE builds (the profile counters are not thread-safe), so that a serial build never
    // runs part of a plan
    void set_threads(int T) {
        threads = par::threads_enabled() ? std::max(1, std::min(T, par::kMaxThreads)) : 1;
    }
    // the team a parallel region of this context asks for (the actual team may be smaller: work is
    // always dealt over the actual one, rule R7)
    int team() const { return par::threads_enabled() ? std::max(1, std::min(threads, par::kMaxThreads)) : 1; }

    // owners of a P2 layer: plan_owners when set; otherwise 1 for one thread, and 4T (dynamic) or
    // T (static) for T threads
    int owners() const {
        if( plan_owners>0 ) return plan_owners;
        const int T = team();
        if( T<=1 ) return 1;
        return sched==par::Sched::Dynamic ? 4*T : T;
    }
    // owners of the external key switch (index ranges of i < N, one reduced partial sum each, added in
    // owner order): plan_owners when set, otherwise one per thread
    int ks_owners() const { return plan_owners>0 ? plan_owners : team(); }
    // the owner that runs as number oo of P (plan_reverse: the last owner first)
    int owner_at(int oo, int P) const { return plan_reverse ? P-1-oo : oo; }
    // the plan of a layer with shift w and alignment A over the n sources, for owners() owners
    const par::LayerPlan& plan(size_t w, size_t A) {
        const int P = owners();
        for( const auto& p : plans ) if( p.matches(n, w, P, A) ) return p;
        if( plans.size()>=64 ) plans.clear();         // tests vary P; a bootstrap needs a handful
        plans.push_back(par::plan_layer(n, w, P, A));
        return plans.back();
    }

    // memory held (for ENABLE_MEMORY_CHECK and the report of threaded builds)
    size_t workspace_bytes() const { size_t b = 0; for( const auto& w : ws ) b += w.bytes(); return b; }
    size_t array_bytes() const {
        size_t b = (acc.size() + buf.size())*sizeof(uint64_t);
        for( const auto& r : res ) b += r.size()*sizeof(uint64_t);
        for( const auto& p : ks_part ) b += p.size()*sizeof(uint64_t);
        return b;
    }
    size_t seam_bytes() const { return seams.size()*sizeof(uint64_t); }
};

namespace par {

// One parallel region of ctx's team (a team of one without OpenMP, in ENABLE_PROFILE builds or for
// one thread: then the units simply run in order on thread 0). Phase 1: unit1(w, u) for u in
// [0, units1), dealt dynamically (dynamic = true: omp for schedule(dynamic,1)) or statically over the
// ACTUAL team (rule R7). Then, only if units2 > 0, a barrier and phase 2: unit2(w, u) for u in
// [0, units2), dealt statically. w is the ThreadWs of the executing thread. Exceptions are caught by
// the thread that throws them and the lowest thread id's is rethrown after the region (rule R6).
// The workspaces (ctx.ws, at least ctx.team() of them) and everything the units write must be sized
// before the call: nothing is allocated inside a region.
template <class U1, class U2>
inline void region(BootContext& ctx, int units1, bool dynamic, U1&& unit1, int units2, U2&& unit2)
{
    const int T = ctx.team();
    if( ctx.ws.size()<static_cast<size_t>(T) ) throw std::logic_error("par::region: the workspaces are not sized for the team");
    clear_errors(ctx.err, static_cast<size_t>(T));
    PAR_OMP(parallel num_threads(T) if(T>1))
    {
        const int tid = thread_id();
        ThreadWs& w = ctx.ws[static_cast<size_t>(tid)];
        if( tid==0 ) {
            ctx.last_team = team_size();
            ctx.max_team = std::max(ctx.max_team, ctx.last_team);
        }
        deal(units1, dynamic, ctx.err, [&](int u) { unit1(w, u); });
        if( units2>0 ) {
            PAR_OMP(barrier)
            deal(units2, false, ctx.err, [&](int u) { unit2(w, u); });
        }
    }
    rethrow_first(ctx.err);
}

template <class U1>
inline void region(BootContext& ctx, int units, bool dynamic, U1&& unit)
{
    region(ctx, units, dynamic, std::forward<U1>(unit), 0, [](ThreadWs&, int) {});
}

// A row-parallel stage over rows [0, total) in one region: rows(w, b, e) for disjoint ranges that
// cover [0, total). The ranges: ctx.plan_owners contiguous ranges when set (tests; in ctx's dealing
// order, owner_at), else one range for one thread; with T threads, chunks of kRowChunk rows dealt
// dynamically (dynamic schedule), or T contiguous ranges dealt statically (static schedule, and always
// with first_touch: the accumulator arrays are first written by the thread of each range).
// Every row is computed by the same code whatever the division (rule R2), so the result is too.
template <class RowFn>
inline void run_rows(BootContext& ctx, size_t total, bool first_touch, RowFn&& rows)
{
    const int T = ctx.team();
    const bool dynamic = ctx.sched==Sched::Dynamic && !first_touch;
    int P = 1;
    size_t chunk = 0;
    if( ctx.plan_owners>0 )  P = ctx.plan_owners;
    else if( T<=1 )          P = 1;
    else if( dynamic )       { chunk = kRowChunk; P = static_cast<int>((total + chunk - 1)/chunk); }
    else                     P = T;
    region(ctx, P, dynamic, [&](ThreadWs& w, int oo) {
        const int o = ctx.owner_at(oo, P);
        size_t b, e;
        if( chunk ) { b = static_cast<size_t>(o)*chunk; e = std::min(total, b + chunk); }
        else        split_range(total, P, o, b, e);
        if( b<e ) rows(w, b, e);
    });
}

}  // namespace par


// R4-3b: the shape of a one-hot P2 layer of shape s with the gadget g and the K_0 form `derived`, as the MAC plan checks it
// (kern::P2Shape: D = the gadget's operand rows, exact = an exact gadget without dropped bits)
inline kern::P2Shape p2_mac_shape(const p2::LayerShape& s, const helper::Gadget& g, bool derived)
{
    kern::P2Shape p;
    p.first = s.first;
    p.K = s.K;
    p.D = g.rows();
    p.exact = g.kind==helper::Gadget::EXACT && g.drop==0;
    p.derived = derived;
    return p;
}

// R4-3 (Stack A, spec S4 3.D): the one rule that decides whether a one-hot P2 layer of shape s with the gadget g (K_0
// derived or stored) runs a blocked MAC under the MAC plan `mac` (null: the reference bodies), or the reference body
// (null result). The dispatch (AccRing::p2_blocked), the packing of a layer's keys (make_p2_layer), the release of
// their Poly keys (gen_bs_key_p2), rebind_kernels_for_test, the context sizing and the reports all ask it, so they never
// disagree. R4-3b (spec S4 3.N, the S4b rule): an exact K = 4 layer with at most the D operand rows the plan's step of its
// type (first or middle, K_0 form) checked its bounds for (they grow with D) runs that step, S3b's blocked(type, L), or the
// reference body where that step is the reference body (today's layout and every default build: S3b's rule); every other
// one-hot layer (K = 8, an approximate gadget, an exact K = 4 layer with more digits) runs the step the plan made for its
// shape (kern::MacPlan::p2_step: the schedule's shapes, kern::Shape::p2_shapes), or the reference body where the plan has
// none or refused it. The 1-bit tail is a CMux layer (single blocks, cmux_layer_ntt): never a P2 block.
inline const kern::MacStep* p2_blocked_rule(const kern::MacPlan* mac, const p2::LayerShape& s, const helper::Gadget& g, bool derived)
{
    if( !mac || s.tail ) return nullptr;
    const bool exact = g.kind==helper::Gadget::EXACT && g.drop==0;
    if( !exact && g.kind!=helper::Gadget::APPROX_ACC ) return nullptr;   // an accumulator gadget is exact or APPROX_ACC
    if( exact && s.K==4 ) {
        const kern::MacLayer l = kern::MacPlan::p2(s.first, derived);
        const kern::MacStep& st = mac->at(l);
        if( g.L>=1 && g.L<=st.D ) return mac->blocked(l) ? &st : nullptr;
    }
    return mac->p2_step(p2_mac_shape(s, g, derived));
}


//---------------------------
//   R4-2: the accumulator ring as the P2 layer bodies see it (design_presets 3.5)
//---------------------------
//
// The modulus and its reducer, the accumulator gadget, the NTT tables (automorphism, monomials), the
// engines of the decomposition and the reference path's plan of the sums (kern::RefPlan: the chunked
// inner products, the in-place reductions of the middle layers below 4 sources per reduction, the
// reduced K_0 derivation, the refusals). AmortizedScheme::acc_ring() is the scheme's own, made per
// layer call (serially, before the layer's region); the [p4b-bounds] tests build one at another
// modulus and gadget, and the same layer code runs there. A ring only points to objects that outlive
// the call.
// R4-2b: the ring's MAC plan (kern::MacPlan: per layer type the blocks or the reference body, and the forward
// mode of each decomposition's consumer) sits next to the engine and the reference plan: the scheme's (acc_ring()
// points to kplan.mac), or a test's for another back end over the same keys; null (the tests' rings at other
// moduli) runs the reference body of every layer type. The CMux layers at a ring also take g_aut, the gadget of
// their ksk_aut step (null: g).
// R4-3 (Stack A): a P2 schedule's layers each run at a ring with their own gadget (AmortizedScheme::layer_ring);
// whether a layer runs blocked is decided per layer by p2_blocked_rule (R4-3b: on the plan's step of the layer's type or
// of its shape).
struct AccRing {
    uint64_t Q = 0;
    helper::LazyReducer red;
    const helper::Gadget* g = nullptr;            // the accumulator gadget (L = g->L)
    const NttTables* tab = nullptr;               // automorphism and monomials at Q
    intel::hexl::NTT* hexl = nullptr;             // HEXL's NTT at Q (ComputeForward/Inverse are not const in HEXL)
    const kern::AccNtt* eng = nullptr;            // the kernel plan's NTT engine at Q (null: HEXL's)
    kern::RefPlan ref;                            // kern::plan_reference(Q, g->L, ...)
    const kern::MacPlan* mac = nullptr;           // R4-2b: the MAC plan (null: the reference bodies)
    const helper::Gadget* g_aut = nullptr;        // R4-2b: the ksk_aut gadget of the CMux layers at this ring (null: g)

    const helper::Gadget& aut_gadget() const { return g_aut ? *g_aut : *g; }
    // the blocked step of a layer type for a gadget of L digits, or null (the reference body runs)
    const kern::MacStep* blocked(kern::MacLayer l, size_t L) const {
        if( !mac || !mac->blocked(l) ) return nullptr;
        const kern::MacStep& s = mac->at(l);
        return L>=1 && L<=s.D ? &s : nullptr;
    }
    // R4-3: the MAC step a P2 layer of shape s with the gadget g (the ring's) runs here, or null for the reference body
    // (p2_blocked_rule)
    const kern::MacStep* p2_blocked(const p2::LayerShape& s, const helper::Gadget& g, bool k0_derived) const {
        return p2_blocked_rule(mac, s, g, k0_derived);
    }
};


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
    // R4-4: noise of bsk / ksk_aut (and of the P2 keys) of this scheme: the build's acc_noise (ACC_PARAM /
    // ACC_NOISE) unless AmortizedScheme::set_acc_noise() replaced it before gen_sk_key()
    NoiseDist acc_noise_;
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
    // R4-4: the noise of bsk / ksk_aut that this scheme's keys are drawn with
    double acc_noise_variance() const { return acc_noise_.variance(); }
    const NoiseDist& acc_noise_dist() const { return acc_noise_; }

    /* basic */
    Poly encrypt(Poly& data, uint64_t delta);
    Poly decrypt(Poly& ct, uint64_t delta);
    // P3-C: message m in Z_p with a padding bit, phase m q/(2p) + e; returns round(2p phase/q) mod 2p
    // (a value >= p means the padding bit is set, i.e. |e| reached q/(4p) or the message was >= p)
    Poly decrypt_msg(Poly& ct, uint64_t p);
    Poly nand(Poly& a, Poly&b);

    /* accumulator */
    std::vector<Poly> encryptVec(Poly& data, uint64_t delta);   // the rows of gadget_Q: encryptVec(data, delta, gadget_Q)
    // R4-3: g.rows() rows, row j = e_j / f_Q + g.mat[j] data, one noise draw e_j per row in row order (with gadget_Q
    // exactly the rows and draws of the signature above). noise = false: e_j = 0 and no draw; for SELECTED_FUNC=TEST builds
    // only (elsewhere it throws std::logic_error): such a row is g_j m in the clear, and a BSK made of them would publish
    // the key's selection bits (spec S4 3.O)
    std::vector<Poly> encryptVec(Poly& data, uint64_t delta, const helper::Gadget& g, bool noise = true);
    void external_product_ntt(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec);
    void external_product(Poly& cu, std::vector<Poly>& cv, std::vector<Poly>& vec);

    /* bootstrapping */
    void modulusSwitching(Poly& res, const Poly& ct, uint64_t new_mod);
    // External key switch of the n accumulators (degree N, read through const access only). They must
    // be at the key-switch modulus ks_modulus(): q by default; the raised Q' in raised mode (R4-1),
    // where the n-ring result is then switched Q' -> q. The result is always at q.
    // R4-5: with a context, each of its owners() owners sums the products of a range of the index
    // i < N into a private lazily reduced accumulator and reduces it; the partial sums are added mod
    // q_ks in owner order. Without one (the native scheme) it runs as one owner, i.e. the serial loop.
    Poly keySwitching(const std::vector<Poly>& ct, BootContext* ctx = nullptr);
    // the products of the indices i in [i_b, i_e), reduced, into part (n words), with w's key-switch rows
    void ks_partial(ThreadWs& w, const std::vector<Poly>& ct, size_t i_b, size_t i_e, uint64_t* part);
    void prepare_ks(ThreadWs& w) const;   // size w's key-switch rows for the gadget at q_ks
    // R4-5: ctx's workspaces (one per thread of ctx.team()), their key-switch rows and the partial sums
    // of ctx.ks_owners() owners, sized serially before the key switch's region
    void prepare_ks_context(BootContext& ctx) const;
    // R4-5: the 7010691 body of keySwitching() (src/P2_ref.cpp): the bit-exact oracle of the tests
    Poly keySwitching_ref(const std::vector<Poly>& ct);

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
    /* P2: keys of one one-hot layer of one key coefficient (NTT form; folded for an exact gadget). R4-3: a layer of a
       schedule has K = 4 or 8 one-hot keys (entries 0..K-1 used) with its own gadget's rows; an approximate gadget's keys
       are not folded (fold_key needs an exact gadget) */
    struct P2Layer {
        std::array<std::vector<Poly>, 8> onehot;   // EncV([digit == v]), v < K (entry 0 empty with K_0 derived)
        std::array<std::vector<Poly>, 8> merged;   // (e + g [digit == v] f_Q(X^-1)) / f_Q for the digits that can wrap: v >= 2
                                                   // (first layer), v >= 1 (middle layers); empty where unused
        // R4-2b: K_0 derived (not stored: onehot[0] empty); explicit, because released Poly keys are empty too
        bool k0_derived = false;
        // R4-2b: the same keys as 32-bit panels (kern::KeyPanel, design_kernels 5.3), what the blocks read: the
        // one-hot keys v = v0..K-1 (v0 = 1 with K_0 derived) and the merged keys v = 1..K-1 (the first layer: 2..K-1), L
        // rows each (R4-3b: K = 4 or 8, L the layer gadget's rows). Packed by pack_p2_layer() where the plan runs the layer
        // blocked (p2_blocked_rule; and by tests): an exact gadget's keys after folding, an approximate one's right after
        // encryption (they are not folded).
        kern::KeyPanel onehot_p, merged_p;
        // R4-2b: the Poly keys were released after packing (gen_bs_key_p2, when the plan runs every P2 layer type
        // blocked and keep_poly_keys is off): only the panels remain; the reference bodies refuse such a layer
        bool poly_released = false;
        bool has_panels() const { return !onehot_p.empty() && !merged_p.empty(); }
        size_t poly_bytes() const;    // the bytes of the Poly keys' NTT rows
        size_t panel_bytes() const { return onehot_p.bytes() + merged_p.bytes(); }
        uint32_t K = 4;               // R4-3: the layer's one-hot keys (4 or 8)
        uint32_t sched_layer = 0;     // R4-3: index of its layer in the scheme's schedule (keys made outside it: UINT32_MAX;
                                      // the dispatch never reads it, it takes the shape and the ring from its arguments)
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
    std::vector<std::vector<P2Layer>> p2_layers;   // [key coefficient][one-hot layer of the schedule]
    std::vector<std::vector<Poly>> p2_last;        // [key coefficient] EncV(bit) of the 1-bit tail (an odd last layer)

    /* R4-3 (Stack A): the P2 schedule (include/Schedule.h): today's layout from the constructor and gen_gadget_matrix()
       (with gadget_Q), or what set_p2_schedule() sets; and the reference plan of each of its gadgets, computed as make_plan
       computes kplan.ref for gadget_Q (so a gadget equal to gadget_Q gets kplan.ref's values). Both are set serially by
       the constructor, gen_gadget_matrix() and set_p2_schedule() only, never lazily: contexts may bootstrap
       concurrently and only read them (rule R5). */
    p2::Schedule sched_;
    std::vector<kern::RefPlan> sched_ref_;
    void plan_schedule_refs();   // sched_ref_ from sched_.gadgets
    // the K_0 form a P2_DERIVE_K0 build gives a layer of the schedule: derived only for K = 4 with an exact gadget
    static bool sched_k0_derived(const p2::LayerShape& s, const helper::Gadget& g);

    std::vector<std::vector<std::vector<Poly>>> bsk_pos;
    std::vector<std::vector<Poly>> bsk_sgn;
    std::vector<Poly> ksk_aut;

    /* P0-A: NTT-domain blind rotation */
    NttTables ntt_tab;
    std::vector<uint64_t> T_ntt;    // NTT of the test vector
    bool keys_folded = false;       // keys hold (K_0, K_j - g_j K_0) instead of (K_0, K_j)

    /* R4-5: the context of the signatures without one (was: the members ws_*, p2_ws and per-call arrays) */
    BootContext ctx0;

    /* R4-2: the kernel back end of the accumulator ring (include/kernels/Kernels.h): its plan and, when
       the plan picks a custom NTT engine, the engine (null: HEXL's NTT). Made serially (constructor,
       set_kernels(), gen_gadget_matrix()) and only read afterwards: any thread may call the engine. */
    kern::Plan kplan;
    std::unique_ptr<kern::AccNtt> acc_ntt;
    void apply_kernels(kern::Backend b, const std::string& source, const kern::Caps& caps);
    kern::Shape kernel_shape() const;   // the gadgets (the build's widths before gen_gadget_matrix()), the NTT tables
    /* R4-2b: keep the Poly keys of the P2 layers after packing their panels (set_keep_poly_keys(); tests) */
    bool keep_poly_keys_ = false;

    /* R4-5: serial set-up of a context, before a stage runs (sizes only grow) */
    void check_acc_config(const helper::Gadget& g) const;                        // configuration checks before any region (R6)
    // R4-2: the same checks for a stage at a ring (the scheme's acc_ring(), or a test's), and that the ring's
    // reducer, tables, engines and plan are for its modulus and gadget
    static void check_ring(const AccRing& ring, const char* who);
    void prepare_arrays(BootContext& ctx, bool need_buf) const;                  // acc (and buf), n x N
    // P2 layer rows of every thread (g: the ring's gadget): the reference bodies' rows, or (blocked, R4-2b) the blocks' rows
    void prepare_p2_ws(BootContext& ctx, size_t K, const helper::Gadget& g, bool blocked = false) const;
    // R4-2b: every thread's rows of the blocked MAC (BlkRows) for F digit rows per source (sizes only grow); R4-3b: K = 8
    // (a K = 8 layer's blocks) sizes them for BlkRows8 too, in the same allocation
    void prepare_blk(BootContext& ctx, size_t F, size_t K = 4) const;
    void prepare_seams(BootContext& ctx, size_t rows) const;                     // `rows` seam rows of N words
    void init_rows(uint64_t* acc, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, size_t wrap, size_t k_b, size_t k_e) const;
    // the accumulator rows from the test vectors, in one region (each thread first-touches its rows)
    void init_arrays(BootContext& ctx, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt);
    // R4-3: the plan of a one-hot P2 layer of shape s (its shift w = s.shift(), alignment A = layer_align(kBlockS, K, n/w)),
    // with its seam rows sized: K - 1 per split piece of a middle layer, U - 1 = K/2 - 1 of the first (serial)
    const par::LayerPlan& p2_plan(BootContext& ctx, const p2::LayerShape& s) const;
    uint64_t* seam_row(BootContext& ctx, const par::Piece& pc, size_t R, bool tail, size_t u) const {
        return ctx.seams.data() + ((static_cast<size_t>(pc.seam)*2 + (tail ? 1 : 0))*R + u)*N;
    }
    // run the pieces of a layer plan owner by owner, then (only if some piece is split) the seam
    // fix-ups: R seam rows per split piece (split_reduce: their partial sums are reduced first, see
    // p2_fixup). piece(ws, pc) computes one piece.
    template <class PieceFn>
    void run_layer(const AccRing& ring, BootContext& ctx, uint64_t* acc, const par::LayerPlan& plan, size_t R, bool split_reduce,
                   PieceFn&& piece);
    // R4-2 (plan 3.5): the body of decompose_ntt_to on the given engines at modulus mod (the scheme's
    // engine_Q, acc_ntt and Q; a test ring's own)
    static void decompose_at(intel::hexl::NTT& hexl, const kern::AccNtt* eng, uint64_t mod, const uint64_t* d_hat,
                             const helper::Gadget& g, ThreadWs& w, uint64_t* dig_out, kern::FwdMode mode);
    // decompose_ntt(w, src, g) at a ring: the digit rows 1..L-1 of its gadget (or of g) into dig_out (g.fwd() rows), in the
    // forward output mode of their consumer (R4-2b: the plan's mode of a blocked layer type; CANON for the reference bodies)
    static void decompose_ring(const AccRing& ring, ThreadWs& w, const uint64_t* src, uint64_t* dig_out, kern::FwdMode mode);
    static void decompose_ring(const AccRing& ring, const helper::Gadget& g, ThreadWs& w, const uint64_t* src, uint64_t* dig_out,
                               kern::FwdMode mode);
    // ep_ntt(w, ...) at a ring with the gadget g (the ring's, or its g_aut), the ring's engines and reducer (the sign step of
    // sign_rotate_rows, the CMux steps of cmux_layer_rows); R4-2b: one single block where the ring's plan runs the step blocked
    void ep_ring(const AccRing& ring, const helper::Gadget& g, ThreadWs& w, uint64_t* out, const uint64_t* d_hat,
                 const std::vector<Poly>& key, const uint64_t* add, const uint64_t* mul_a, const uint64_t* mul_b);

    /* R4-2b: the blocked bodies (src/P2.cpp, src/NTRU.cpp): the reference bodies' outputs bit for bit (abi.h contract).
       The entries of one layer call (one per block mode or remainder S), looked up serially before its region. */
    struct LayerBlocks {
        const kern::MacStep* st = nullptr;
        kern::ScatterFn scatter[kern::kBlockModes] = {};
        kern::SplitFn split[kern::kBlockModes] = {};
        kern::SingleFn single[kern::kMaxBlockS] = {};   // S = 1..4
    };
    // the scatter (middle) or split (first) entries of a P2 layer of K one-hot keys and L operand rows per source, its K_0
    // form and its gadget's exactness (R4-3b: passed explicitly, critique F6 of the S4b review: an approximate layer looked
    // up as exact would copy row 0 into null rows); the plan checked that every entry exists (F1)
    static LayerBlocks p2_blocks(const kern::MacStep& st, bool first, size_t K, bool derived, bool exact, size_t L);
    static LayerBlocks single_blocks(const kern::MacStep& st, kern::SingleExtra e, size_t L);
    // P2 pieces as blocks of S = 4 sources (plan 3.6: FIRST ... MIDDLE ... LAST, LAST_TAIL or a MIDDLE whose carry-out is the tail);
    // R4-3: a middle layer at its shift wd (source i of class r is row r + i wd); R4-3b: K = 8 middle layers in blocks of S = 8
    // (BlkRows8), approximate gadgets with every operand row a digit row (mac_operands; no row-0 copy)
    template <size_t K>
    void p2_first_blocks(const AccRing& ring, BootContext& ctx, ThreadWs& w, uint64_t* acc, const Poly& scaled, const P2Layer& key,
                         const par::Piece& pc, const LayerBlocks& lb);
    template <size_t K>
    void p2_mid_blocks(const AccRing& ring, BootContext& ctx, ThreadWs& w, uint64_t* acc, size_t wd, const P2Layer& key,
                       const par::Piece& pc, const LayerBlocks& lb);
    // the rows k_b..k_e of the sign step / j_b..j_e of a CMux layer in single blocks of up to S rows (remainders S = 1..3)
    void sign_rotate_blocks(const AccRing& ring, ThreadWs& w, uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk,
                            size_t k_b, size_t k_e, const LayerBlocks& lb);
    void cmux_layer_blocks(const AccRing& ring, ThreadWs& w, const uint64_t* acc, uint64_t* buf, size_t rot, const std::vector<Poly>& bsk,
                           const std::vector<Poly>& ksk, size_t j_b, size_t j_e, const LayerBlocks& lb_aut, const LayerBlocks& lb_cmux);

    /* R4-5: reference oracles (src/P2_ref.cpp): the 7010691 bodies with a workspace of their own */
    struct RefWs;
    void decompose_ntt_ref(RefWs& rw, const uint64_t* d_hat, const helper::Gadget& g);
    void ep_ntt_ref(RefWs& rw, uint64_t* out, const uint64_t* d_hat, const std::vector<Poly>& key, const helper::Gadget& g,
                    const uint64_t* add=nullptr, const uint64_t* mul_a=nullptr, const uint64_t* mul_b=nullptr);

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

    /* R4-5: threads and contexts. Every function below that takes no context uses ctx0 (thread 0's
       workspace). The ThreadWs overloads are the kernels: they write only the rows given to them and
       the workspace, throw nothing for a configuration the context-level checks accepted, and run on
       any thread. */
    BootContext& context() { return ctx0; }
    // threads of ctx0's bootstraps. ctx0 starts from par::thread_defaults(): THREADS, or OMP_NUM_THREADS
    // when set (OpenMP builds), and NTRU_THREAD_SCHED. An explicit count is not overridden. Without
    // OpenMP and in ENABLE_PROFILE builds every count is clamped to 1 (a serial build never runs part
    // of a plan; the profile counters are not thread-safe).
    void set_threads(int T) { ctx0.set_threads(T); }
    int threads() const { return ctx0.threads; }
    void set_schedule(par::Sched s) { ctx0.sched = s; }
    par::Sched schedule() const { return ctx0.sched; }
    // accumulator-ring rows of every thread, sized for gadget_Q and gadget_aut, and for the gadget `other`
    // when one is given (the public decompose_ntt / ep_ntt wrappers take any gadget; a ring has its own):
    // the digit rows follow g.fwd(), the rows decompose_ntt_to writes
    void prepare_ws(BootContext& ctx, const helper::Gadget* other = nullptr) const;
    // R4-5: size everything a bootstrap of this build needs in ctx, for ctx's thread count and schedule:
    // every thread's workspace (accumulator-ring, P2 and key-switch rows), the accumulator arrays, the
    // finalize rows, the key-switch partial sums, the plans of the P2 layers and their seam rows.
    // Serial; a bootstrap that follows allocates nothing. The report calls it for its byte counts, the
    // thread sweep before it times a thread count.
    void prepare_context(BootContext& ctx);
    // R4-5: the plans of this build's P2 layers (first layer, then every 2-bit layer) for ctx's owners
    std::vector<const par::LayerPlan*> p2_plans(BootContext& ctx);

    /* R4-2: kernels. The constructor applies the process's request (NTRU_KERNELS, else the build's
       KERNELS; kern::process_request()); set_kernels() replaces it before gen_sk_key() (tests) and
       throws after it. A back end the CPU (or HEXL_DISABLE_*, or the build) does not offer throws
       kern::Unavailable: never a silent fallback. Every back end gives bit-identical outputs. */
    void set_kernels(kern::Backend b);
    const kern::Plan& kernel_plan() const { return kplan; }
    const kern::AccNtt* acc_engine() const { return acc_ntt.get(); }   // null: HEXL's NTT

    /* R4-2b: the blocked MAC (the plan's MacPlan per layer type; the blocks' contract: include/kernels/abi.h) */
    // keep the P2 layers' Poly keys after their panels are packed: before gen_bs_key_p2() (tests: the reference bodies,
    // the P2_ref oracles and rebind_kernels_for_test() need them). Off by default: gen_bs_key_p2() then releases each
    // layer's Poly keys right after packing it, where the plan runs every P2 layer type of the build blocked.
    void set_keep_poly_keys(bool on);
    bool keep_poly_keys() const { return keep_poly_keys_; }
    // R4-3b: the keys of a one-hot P2 layer of shape s as u32 panels, from its Poly keys: one-hot v0..K-1 (v0 = 1 with K_0
    // derived), merged 2..K-1 (the first layer) or 1..K-1, L rows each (every key's row count checked, every word < mod);
    // replaces its panels. K = s.K must be the keys' K
    static void pack_p2_layer(P2Layer& key, const p2::LayerShape& s, uint64_t mod);
    // today's layout (S3b's form): 2-bit layer `layer` (0: the first), K = 4; throws for keys of another K
    static void pack_p2_layer(P2Layer& key, size_t layer, uint64_t mod);
    // tests only: re-plan the kernels for back end b after key generation (set_kernels() refuses then), with the CPU's
    // capabilities caps (default: kern::detect()): a new plan and NTT engine, and the panels of every P2 layer packed from
    // its kept Poly keys where the new plan runs it blocked (a layer whose Poly keys were released keeps its panels; one
    // the new plan runs on the reference body needs its Poly keys: throws otherwise). R4-3: decided per layer of the
    // schedule by p2_blocked_rule (the dispatch's predicate); R4-3b: the new plan is made with the schedule's shapes
    // (kernel_shape()) and every layer gets the panels of its own shape (K keys, its gadget's rows); panels are never removed
    void rebind_kernels_for_test(kern::Backend b, const kern::Caps* caps = nullptr);
    // the plan of back end b on a CPU with caps for this scheme's ring (tests: one AccRing per back end over the same keys)
    kern::Plan kernel_plan_for(kern::Backend b, const kern::Caps& caps, const std::string& source) const;
    // plan 3.5: the operand rows of a MAC into a: exact gadgets the source and the digit rows 1..L-1 (P0-A folding; dig holds
    // g.fwd() rows); returns their number, L
    static size_t mac_operands(const uint64_t* src, const helper::Gadget& g, const uint64_t* dig, const uint64_t** a);
    // the P2 keys as stored: the layers' Poly keys (NTT rows), their panels, the odd layer's Poly keys (8-byte words)
    struct P2KeyBytes { size_t poly = 0, panels = 0, last = 0; };
    P2KeyBytes p2_key_bytes() const;
    // plan 3.5: 1 INTT of d_hat + g.fwd() forward NTTs: the digit rows j0..L-1 of g^{-1}(INTT(d_hat))
    // (g.fwd() rows of N words) into dig_out, forward-transformed in output mode `mode` (S3a: always
    // CANON), with w's coefficient and scratch rows. The NTTs run on the plan's engine (HEXL's when
    // there is none). dig_out must hold g.fwd() rows; the decomposition and ep_ntt use it.
    void decompose_ntt_to(const uint64_t* d_hat, const helper::Gadget& g, ThreadWs& w, uint64_t* dig_out,
                          kern::FwdMode mode = kern::FwdMode::CANON);

    // out = <g^{-1}(INTT(d_hat)), key> + add + mul_a*mul_b   (add, mul_a/mul_b optional; reduced once)
    // digits j >= 1 of g^{-1}(INTT(d_hat)), forward-transformed, into the digit workspace (1 INTT + L-1 NTT).
    // The wrappers without a workspace take any gadget g and size thread 0's digit rows for it; the
    // ThreadWs kernels refuse a workspace whose digit rows do not fit g (sized by prepare_ws()).
    void decompose_ntt(const uint64_t* d_hat, const helper::Gadget& g) { prepare_ws(ctx0, &g); decompose_ntt(ctx0.ws[0], d_hat, g); }
    void decompose_ntt(ThreadWs& w, const uint64_t* d_hat, const helper::Gadget& g);
    const uint64_t* digit_ntt(size_t j) const { return ctx0.ws[0].dig.data() + (j-1)*N; }   // j >= 1, after decompose_ntt()
    void ep_ntt(uint64_t* out, const uint64_t* d_hat, const std::vector<Poly>& key, const helper::Gadget& g,
                const uint64_t* add=nullptr, const uint64_t* mul_a=nullptr, const uint64_t* mul_b=nullptr) {
        check_acc_config(g);
        prepare_ws(ctx0, &g);
        ep_ntt(ctx0.ws[0], out, d_hat, key, g, add, mul_a, mul_b);
    }
    void ep_ntt(ThreadWs& w, uint64_t* out, const uint64_t* d_hat, const std::vector<Poly>& key, const helper::Gadget& g,
                const uint64_t* add=nullptr, const uint64_t* mul_a=nullptr, const uint64_t* mul_b=nullptr);
    // sign step: ACC_k <- X^{a_k} ACC_k + ep(ACC_k (X^{-a_k} - X^{a_k}), bsk), in place, row by row
    void sign_rotate_ntt(uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk) { sign_rotate_ntt(ctx0, acc, scaled, bsk); }
    void sign_rotate_ntt(BootContext& ctx, uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk) {
        sign_rotate_ntt(acc_ring(), ctx, acc, scaled, bsk);
    }
    // R4-2: the sign step at a ring (the scheme's acc_ring(), or a test's at another modulus and gadget; bsk:
    // L folded key rows at the ring's modulus), as the P2 layers; it throws, before any row is computed,
    // where the ring's plan refuses it ((Q-1)(2Q-1) >= 2^62)
    void sign_rotate_ntt(const AccRing& ring, BootContext& ctx, uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk);
    void sign_rotate_rows(const AccRing& ring, ThreadWs& w, uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk,
                          size_t k_b, size_t k_e);
    void mpmul_ntt(uint64_t*& acc, uint64_t*& buf, const std::vector<std::vector<Poly>>& bsk,
                   const std::vector<Poly>& ksk, const NttLayerHook& layer_hook = {}) { mpmul_ntt(ctx0, acc, buf, bsk, ksk, layer_hook); }
    void mpmul_ntt(BootContext& ctx, uint64_t*& acc, uint64_t*& buf, const std::vector<std::vector<Poly>>& bsk,
                   const std::vector<Poly>& ksk, const NttLayerHook& layer_hook = {});
    // INTT, + offset (Q/8 for NAND, Q/(4p) for a LUT) to every coefficient, modulus switch, external key switch
    Poly finalize_ntt(const uint64_t* acc) { return finalize_ntt(ctx0, acc, Q_div_8); }
    Poly finalize_ntt(const uint64_t* acc, uint64_t offset) { return finalize_ntt(ctx0, acc, offset); }
    Poly finalize_ntt(BootContext& ctx, const uint64_t* acc, uint64_t offset);
    void finalize_rows(ThreadWs& w, std::vector<Poly>& res, const uint64_t* acc, uint64_t offset, size_t k_b, size_t k_e);
    // one CMux layer, out of place: buf_j = CMux(bit; acc_j, acc_{j-rot}), rows j < rot through ksk_aut
    void cmux_layer_ntt(const uint64_t* acc, uint64_t* buf, size_t rot,
                        const std::vector<Poly>& bsk, const std::vector<Poly>& ksk) { cmux_layer_ntt(ctx0, acc, buf, rot, bsk, ksk); }
    void cmux_layer_ntt(BootContext& ctx, const uint64_t* acc, uint64_t* buf, size_t rot,
                        const std::vector<Poly>& bsk, const std::vector<Poly>& ksk) { cmux_layer_ntt(acc_ring(), ctx, acc, buf, rot, bsk, ksk); }
    // R4-2b: a CMux layer at a ring (the scheme's acc_ring(), or a test's for another back end: its gadget for the CMux
    // steps, its g_aut for the ksk_aut steps): single blocks where the ring's plan runs those steps blocked
    void cmux_layer_ntt(const AccRing& ring, BootContext& ctx, const uint64_t* acc, uint64_t* buf, size_t rot,
                        const std::vector<Poly>& bsk, const std::vector<Poly>& ksk);
    void cmux_layer_rows(const AccRing& ring, ThreadWs& w, const uint64_t* acc, uint64_t* buf, size_t rot,
                         const std::vector<Poly>& bsk, const std::vector<Poly>& ksk, size_t j_b, size_t j_e);

    /* P2: 2-bit selection, shared decomposition, automorphism merged into the keys. R4-3: over the schedule's layers
       (today's layout 2,2,...[,1] unless set_p2_schedule() set another): the counts below are the schedule's */
    size_t p2_layers2() const { return sched_.onehot_layers(); }   // one-hot layers (k >= 2; the first carries the sign)
    bool   p2_has_last() const { return sched_.has_tail(); }       // the schedule ends with a 1-bit CMux tail (today: odd bits)
    size_t p2_encv_per_coeff() const {   // stored EncV per key coefficient
#ifdef P2_DERIVE_K0
        return sched_.encv_per_coeff(true);    // K_0 of every exact K = 4 layer derived (today: every 2-bit layer)
#else
        return sched_.encv_per_coeff(false);
#endif
    }
    // today's keys: EncV / merged keys with the rows of gadget_Q (wrappers of the gadget forms below)
    std::vector<Poly> encrypt_onehot(bool bit, uint64_t delta);
    std::vector<Poly> encrypt_merged(bool bit);
    // R4-3: the same with the rows of a gadget g (g.rows() rows, values g.mat[j]); noise = false only in TEST builds (encryptVec)
    std::vector<Poly> encrypt_onehot(bool bit, uint64_t delta, const helper::Gadget& g, bool noise = true);
    std::vector<Poly> encrypt_merged(bool bit, const helper::Gadget& g, bool noise = true);
    // today's layout: the keys of 2-bit layer `layer` (0 = the first) with gadget_Q, folded, K_0 derived in P2_DERIVE_K0
    // builds (the shape of that layer through the general form below)
    P2Layer make_p2_layer(size_t layer, size_t digit, uint64_t delta);
    // R4-3 (spec S4 3.C), the general form: the keys of one one-hot layer of shape s with the gadget g (at Q) for the digit
    // `digit` < K: one-hot v = (derived ? 1 : 0)..K-1, then merged v = (s.first ? 2 : 1)..K-1 (today's order for K = 4: the
    // default RNG stream is unchanged); folded for an exact g, not for an approximate one; derived (K_0 not stored) only
    // for K = 4 with an exact g (else it throws: <g^-1(c), g> = c fails for an approximate gadget, design_stacka 2.4);
    // packed as panels where the scheme's plan runs such a layer blocked (p2_blocked_rule); K = s.K, sched_layer =
    // UINT32_MAX. Any build (the tests make keys of gadgets outside the schedule with it); noise = false: TEST builds only
    P2Layer make_p2_layer(const p2::LayerShape& s, const helper::Gadget& g, size_t digit, uint64_t delta, bool derived,
                          bool noise = true);
    // the schedule form: s is one-hot layer m of p2_schedule() (equal shape), g its gadget, derived as the build derives
    // (P2_DERIVE_K0, K = 4, exact g); sched_layer = m
    P2Layer make_p2_layer(const p2::LayerShape& s, size_t digit, uint64_t delta, bool noise = true);
    static double p2_layer_noise_units();                                // 4, or 6 with K_0 derived (noise::layer_units(2, .))
    void gen_bs_key_p2(uint64_t delta);
    bool has_p2_keys() const { return !p2_layers.empty(); }
    const std::vector<std::vector<P2Layer>>& get_p2_layers() const { return p2_layers; }
    const std::vector<std::vector<Poly>>& get_p2_last() const { return p2_last; }
    static size_t p2_digit(size_t layer, size_t gap, size_t sign_bit);   // digit of a key coefficient in a 2-bit layer of today's layout

    /* R4-3 (Stack A): P2 schedules (include/Schedule.h; spec S4 3.B-3.G) */
    // the schedule of the P2 layers: spec as P2_SCHEDULE takes it (e.g. "2/A5,3/A4,3/A5"; "" = today's layout) and
    // drop_bits as ACC_DROP_BITS (the untagged layers take gadget_Q without its lowest digit, which must be drop_bits
    // wide; 0 = gadget_Q). After gen_gadget_matrix() (which sets today's layout), before gen_bs_key_p2(); it throws
    // otherwise, for a schedule Schedule::parse refuses, and in P2_DERIVE_K0 builds for an approximate or 3-bit layer. An
    // empty spec with drop_bits = 0 keeps today's schedule. Recomputes the reference plans of the schedule's gadgets;
    // draws no random number.
    void set_p2_schedule(const std::string& spec, uint32_t drop_bits);
    const p2::Schedule& p2_schedule() const { return sched_; }
    // the scheme's ring for layer m of the schedule: acc_ring() with the layer's gadget and that gadget's reference plan
    // (cached by gen_gadget_matrix() / set_p2_schedule(); for today's layout exactly acc_ring()'s values). The ring
    // points into the schedule: valid until set_p2_schedule() or gen_gadget_matrix() changes it. Read-only: any thread.
    AccRing layer_ring(size_t m) const;
    // the same ring for any gadget g of the accumulator ring (tests: gadgets outside the schedule): its reference plan is
    // computed here (serially, by the caller), nothing is cached; g must outlive the ring
    AccRing ring_for(const helper::Gadget& g) const;
    // one one-hot P2 layer of shape s (first: K = 4 at shift 1; middle: K = 4 or 8 at w = s.shift()) with the keys `key`
    // at a ring (its gadget g = *ring.g is the layer's); scaled: the exponents of the first layer (nullptr for a middle
    // layer). Every check comes before any row is computed (rule R6): the shape, check_ring, the keys' K_0 form, K and
    // rows (g.rows() each, unless released). Then the blocks where ring.p2_blocked(s, g, derived) says so (R4-3b: the plan's
    // step of the layer's type or shape; its K and exactness checked against the layer's, the panels of the layer's shape
    // checked, and before a K = 8 layer's region every thread's blocks' rows), else the reference body (K-templated, K = 4
    // or 8) with the ring's plan's refusal and in-place reductions (in_place(derived, K): the body's K)
    void p2_layer(const AccRing& ring, BootContext& ctx, uint64_t* acc, const p2::LayerShape& s, const P2Layer& key, const Poly* scaled);
    // R4-3 (spec S4 3.G): the blind rotation of bootstrapping_p2 up to the accumulators (the same calls in the same order):
    // returns the array that holds the result (ctx.acc, or ctx.buf after an odd number of tail swaps); the two-key input
    // switch happens inside (bs_input). The binary form starts every accumulator from T; the LUT form keeps
    // bootstrapping_lut's check of the table (its message) and starts from the LUT's test vectors.
    const uint64_t* blind_rotate_p2(BootContext& ctx, Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt);
    const uint64_t* blind_rotate_p2(BootContext& ctx, Poly& ct) { return blind_rotate_p2(ctx, ct, T_ntt.data(), T_ntt.data()); }
    const uint64_t* blind_rotate_p2(BootContext& ctx, Poly& ct, const Lut& lut);
    uint64_t nand_offset() const { return Q_div_8; }   // the binary finalize offset (Q/8)
    // R4-5: a layer runs as the pieces of its plan (src/P2.cpp), then the seam fix-ups. With one owner
    // (the serial build) every piece is a whole class and runs the loop of the class unchanged.
    static constexpr size_t kBlockS = 4;   // sources per kernel block (alignment A = min(max(S, K), M))
    void p2_layer0(uint64_t* acc, const Poly& scaled, const P2Layer& key) { p2_layer0(ctx0, acc, scaled, key); }
    void p2_layer0(BootContext& ctx, uint64_t* acc, const Poly& scaled, const P2Layer& key) { p2_layer0(acc_ring(), ctx, acc, scaled, key); }
    void p2_layer2(uint64_t* acc, size_t layer, const P2Layer& key) { p2_layer2(ctx0, acc, layer, key); }
    void p2_layer2(BootContext& ctx, uint64_t* acc, size_t layer, const P2Layer& key) { p2_layer2(acc_ring(), ctx, acc, layer, key); }
    // R4-2: the layers at a ring (the scheme's acc_ring(), or a test's ring at another modulus and gadget);
    // they throw, before any row is computed, where the ring's plan refuses them (kern::ref_refusal).
    // R4-3: today's first layer / 2-bit layer m >= 1 (w = 2^(2m-1)) as wrappers: p2_layer with that layer's shape
    AccRing acc_ring() const;
    void p2_layer0(const AccRing& ring, BootContext& ctx, uint64_t* acc, const Poly& scaled, const P2Layer& key);
    void p2_layer2(const AccRing& ring, BootContext& ctx, uint64_t* acc, size_t layer, const P2Layer& key);
    // first layer, K one-hot keys (U = K/2 output offsets): sources [pc.i0, pc.i1) of the single class;
    // a split piece leaves U-1 head and U-1 tail rows in its seam slot. R4-3: K = 4 only (k_0 = 2); the operand rows of
    // the ring's gadget (mac_operands: exact or approximate)
    template <size_t K>
    void p2_first_piece(const AccRing& ring, BootContext& ctx, ThreadWs& w, uint64_t* acc, const Poly& scaled, const P2Layer& key,
                        const par::Piece& pc);
    // middle layer at shift wd (R4-3: any one-hot layer m >= 1 of a schedule; today's layer m: wd = 2^(2m-1)), K = 4 or 8
    // one-hot keys: sources [pc.i0, pc.i1) of class pc.r; a split piece leaves K-1 head and K-1 tail rows in its seam
    // slot. R4-2: where the ring's plan has fewer than K sources per reduction (stored K_0, or derived and reduced),
    // every row is reduced in place after each src_per_reduce contributions (design_presets 3.5 item 2; the body's K,
    // critique F12(c))
    template <size_t K>
    void p2_mid_piece(const AccRing& ring, BootContext& ctx, ThreadWs& w, uint64_t* acc, size_t wd, const P2Layer& key,
                      const par::Piece& pc);
    // after every piece of the plan: rows i0 .. i0+R-1 of split piece pc = reduce(head + tail of its
    // predecessor); split_reduce (the in-place reductions of a middle layer): reduce(reduce(head) +
    // reduce(tail)), as each partial sum is only below 2^62 by itself
    void p2_fixup(const AccRing& ring, BootContext& ctx, uint64_t* acc, const par::LayerPlan& plan, size_t R, const par::Piece& pc,
                  bool split_reduce);
    // accumulators j < first_wrapping_acc() start from tv, the others (they wrap) from tv_wrap;
    // the NAND test vector is even, so the binary scheme uses T for both.
    // R4-3: = finalize_ntt(ctx, blind_rotate_p2(ctx, ct, tv_ntt, tv_wrap_ntt), offset): the same calls as before
    Poly bootstrapping_p2(Poly& ct) { return bootstrapping_p2(ctx0, ct, T_ntt.data(), T_ntt.data(), Q_div_8); }
    Poly bootstrapping_p2(Poly& ct, const Lut& lut) { return bootstrapping_p2(ctx0, ct, lut); }
    Poly bootstrapping_p2(Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset) {
        return bootstrapping_p2(ctx0, ct, tv_ntt, tv_wrap_ntt, offset);
    }
    Poly bootstrapping_p2(BootContext& ctx, Poly& ct) { return bootstrapping_p2(ctx, ct, T_ntt.data(), T_ntt.data(), Q_div_8); }
    Poly bootstrapping_p2(BootContext& ctx, Poly& ct, const Lut& lut) {
        return bootstrapping_p2(ctx, ct, lut.tv_ntt.data(), lut.tv_wrap_ntt.data(), lut.offset);
    }
    Poly bootstrapping_p2(BootContext& ctx, Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset);

    /* P3-C: multi-bit LUT. Messages m in Z_p, p = 2^k, with a padding bit: phase m q/(2p) (+ noise
       below q/(4p)). The bootstrap returns an encryption of L(m) with the same encoding. Only the
       accumulator key (f_Q = 1 + 2p f'), the test vector and the final offset depend on p. */
    void set_message_modulus(uint64_t p);   // before gen_sk_key(); p = 2 (default) is the binary scheme
    // R4-4: noise of bsk / ksk_aut; before gen_sk_key(); default: the build's ACC_PARAM / ACC_NOISE. gen_sk_key()
    // refuses a variance above Var(f_Q) = 2p^2 (design_presets 3.1)
    void set_acc_noise(const NoiseDist& d);
    uint64_t message_modulus() const { return msg_p; }
    static uint64_t msg_delta(uint64_t mod, uint64_t p) { return (mod + p) / (2*p); }   // round(mod/(2p))
    Lut make_lut(const std::vector<uint64_t>& table) const;
    Poly bootstrapping_lut(Poly& ct, const Lut& lut) { return bootstrapping_lut(ctx0, ct, lut); }   // P0, P2 or LEGACY path, like bootstrapping()
    Poly bootstrapping_lut(BootContext& ctx, Poly& ct, const Lut& lut);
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

    /* bootstrapping (R4-5: every entry point also takes a context; without one it uses ctx0) */
    Poly scale_to_exponent(const Poly& ct) const;
    Poly bootstrapping(Poly& ct) { return bootstrapping(ctx0, ct); }   // P0-A path; the original one with -DLEGACY_BOOTSTRAP
    Poly bootstrapping(BootContext& ctx, Poly& ct);
    Poly bootstrapping_ntt(Poly& ct) { return bootstrapping_ntt(ctx0, ct, T_ntt.data(), T_ntt.data(), Q_div_8); }
    Poly bootstrapping_ntt(Poly& ct, const Lut& lut) { return bootstrapping_ntt(ctx0, ct, lut); }
    Poly bootstrapping_ntt(Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset) {
        return bootstrapping_ntt(ctx0, ct, tv_ntt, tv_wrap_ntt, offset);
    }
    Poly bootstrapping_ntt(BootContext& ctx, Poly& ct) { return bootstrapping_ntt(ctx, ct, T_ntt.data(), T_ntt.data(), Q_div_8); }
    Poly bootstrapping_ntt(BootContext& ctx, Poly& ct, const Lut& lut) {
        return bootstrapping_ntt(ctx, ct, lut.tv_ntt.data(), lut.tv_wrap_ntt.data(), lut.offset);
    }
    Poly bootstrapping_ntt(BootContext& ctx, Poly& ct, const uint64_t* tv_ntt, const uint64_t* tv_wrap_ntt, uint64_t offset);
    // the original blind rotation stays serial (member temporaries, keys unfolded in place); its
    // external key switch takes the context
    Poly bootstrapping_legacy(Poly& ct) { return bootstrapping_legacy(ctx0, ct, T, T, Q_div_8); }
    Poly bootstrapping_legacy(Poly& ct, const Lut& lut) { return bootstrapping_legacy(ctx0, ct, lut); }
    Poly bootstrapping_legacy(Poly& ct, const Poly& tv, const Poly& tv_wrap, uint64_t offset) {
        return bootstrapping_legacy(ctx0, ct, tv, tv_wrap, offset);
    }
    Poly bootstrapping_legacy(BootContext& ctx, Poly& ct) { return bootstrapping_legacy(ctx, ct, T, T, Q_div_8); }
    Poly bootstrapping_legacy(BootContext& ctx, Poly& ct, const Lut& lut) { return bootstrapping_legacy(ctx, ct, lut.tv, lut.tv_wrap, lut.offset); }
    Poly bootstrapping_legacy(BootContext& ctx, Poly& ct, const Poly& tv, const Poly& tv_wrap, uint64_t offset);
    void autKeySwitching(Poly& res, Poly& ct);

    /* R4-5: reference oracles (src/P2_ref.cpp), called by the tests only: the 7010691 bodies of the
       functions above, each with a workspace of its own. finalize_ntt_ref() ends in keySwitching_ref(). */
    void p2_layer0_ref(uint64_t* acc, const Poly& scaled, const P2Layer& key);
    void p2_layer2_ref(uint64_t* acc, size_t layer, const P2Layer& key);
    void sign_rotate_ntt_ref(uint64_t* acc, const Poly& scaled, const std::vector<Poly>& bsk);
    void cmux_layer_ntt_ref(const uint64_t* acc, uint64_t* buf, size_t rot,
                            const std::vector<Poly>& bsk, const std::vector<Poly>& ksk);
    Poly finalize_ntt_ref(const uint64_t* acc, uint64_t offset);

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
// R4-3: the P2 schedule is set right after gen_gadget_matrix() and before the two-key step (no RNG; setup_two_key's
// model then follows the schedule), and with P2 keys ksk_aut is made iff the schedule has a 1-bit tail (decided after
// the schedule is set; for today's layout iff l_pos + 1 is odd, as before).
struct KeygenSteps {
    std::function<void(AmortizedScheme&)> two_key;   // after gen_gadget_matrix(): the F -> f_s switching key
    bool p2_keys = false;                            // gen_bs_key_p2() instead of gen_bs_key()
    bool ksk_aut = true;                             // gen_automorphism_ks_key() (without P2 keys; with them: the schedule's tail)
    std::function<void(AmortizedScheme&)> p2_schedule;   // R4-3: after gen_gadget_matrix(), before two_key: set_p2_schedule()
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
    if( steps.p2_schedule ) steps.p2_schedule(scheme);   // R4-3: draws no random number
    if( steps.two_key ) steps.two_key(scheme);
    if( steps.p2_keys ) scheme.gen_bs_key_p2((Q+2) / 4);
    else                scheme.gen_bs_key((Q+2) / 4);
    scheme.gen_ks_key();
    // R4-3: P2 keys need ksk_aut only for the schedule's 1-bit tail (the merged keys replace it everywhere else)
    if( steps.p2_keys ? scheme.p2_has_last() : steps.ksk_aut ) scheme.gen_automorphism_ks_key();
}


#endif

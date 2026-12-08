#ifndef KERNELS_KERNELS_H_
#define KERNELS_KERNELS_H_

//---------------------------------------------------------------------------
//   R4-2: kernel back ends of the accumulator ring (design_kernels 6-8; plan W2)
//
//   Back ends (cmake -DKERNELS=..., the build default; the environment
//   variable NTRU_KERNELS=hexl|scalar|avx512|ifma|auto overrides it at run
//   time, read once, before key generation):
//     hexl    HEXL's NTT and helper.h's MAC: the code paths of R4-5 (default)
//     scalar  the portable kernels: HEXL's NTT (design_kernels 6.1) and the blocked MAC with
//             uint64_t loops
//     avx512  the U32 NTT engine (AVX-512 F/DQ/VL), the U32 blocks (DoubleMullo)
//     ifma    the IFMA52 NTT engine (AVX-512 IFMA), the IFMA52 blocks (Split52), and U32 blocks
//             with Split52 where the IFMA52 products are refused (Q >= 2^26)
//     auto    the widest kernel ISA the CPU offers: ifma, else avx512, else scalar. Not the
//             fastest everywhere: on a CPU without AVX-512 it is scalar, whose blocks (baseline
//             x86-64 uint64_t loops) are slower than helper.h's MAC compiled with -march=native
//             (hot micro-benchmark on the development VM, docs/IMPROVEMENTS.md R4-2 part b), so
//             hexl is the faster choice there
//   Every back end gives outputs bit-identical to hexl, for every Q the build
//   accepts (design_kernels 3, Lemmas U / M / S): everything stored between
//   kernel calls is canonical, and an engine copies HEXL's twiddle tables and
//   walks HEXL's network, so with canonical outputs it computes HEXL's map.
//   The blocked MAC (R4-2b) plugs into the same plan and tables (the blocks
//   below; their contract in include/kernels/abi.h; which layer runs them is
//   the plan's choice per ring).
//
//   Files: Bounds.h (the inequalities), abi.h (what the kernel TUs export),
//   impl.h (the templates; kernel TUs only), src/kernels/dispatch.cpp (this
//   header's functions), src/kernels/{scalar,avx512,ifma,ifma_u32}.cpp (the
//   kernel TUs, each with its own ISA flags and namespace; ifma_u32.cpp is the
//   second TU of the ifma namespace).
//---------------------------------------------------------------------------

#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <hexl/hexl.hpp>
#include "kernels/Bounds.h"
#include "kernels/abi.h"

namespace kern {

enum class Backend : uint8_t { HEXL, SCALAR, AVX512, IFMA, AUTO };
enum class NttEngine : uint8_t { HEXL, U32, IFMA52 };   // the NTT of the accumulator ring
// the MAC of a layer type: helper.h's lazily reduced inner products (the reference bodies of src/P2.cpp and
// src/NTRU.cpp), or the blocks of a block set (R4-2b; include/kernels/abi.h)
enum class MacPath : uint8_t { HELPER, BLOCKED };

const char* name(Backend b);      // "hexl", "scalar", "avx512", "ifma", "auto"
const char* name(NttEngine e);    // "HEXL", "U32", "IFMA52"
const char* name(FwdMode m);      // "CANON", "TWO_Q", "RAW"
const char* name(Arith a);        // "U32", "IFMA52"
unsigned beta(Arith a);           // 32, 52
// hexl, scalar, avx512, ifma or auto (any case); false for anything else
bool parse_backend(const std::string& s, Backend& out);

// A back end the CPU (or the build, or HEXL_DISABLE_*) does not offer was forced: never a silent
// fallback. main() prints the message and exits 1.
struct Unavailable : std::runtime_error { using std::runtime_error::runtime_error; };
// An engine refused a modulus: the message names the violated inequality (the dispatcher then
// runs HEXL for that component and the plan says so).
struct BoundError : std::runtime_error { using std::runtime_error::runtime_error; };


//---------------------------
//   CPU capabilities (CPUID + XGETBV, as HEXL's cpu_features)
//---------------------------

struct Caps {
    bool avx512f = false, avx512dq = false, avx512vl = false, avx512ifma = false;   // CPUID leaf 7
    bool os_avx512 = false;            // XGETBV: the OS saves the opmask and ZMM state (XCR0 & 0xE6)
    bool disable_dq = false;           // HEXL_DISABLE_AVX512DQ is set (any value; it also disables IFMA)
    bool disable_ifma = false;         // HEXL_DISABLE_AVX512IFMA is set (any value)
    bool built_avx512 = false;         // the kernel TUs of this binary (CMake: the compiler took the flags)
    bool built_ifma = false;

    // what the hardware runs: CPU and OS (the tests use these, whatever HEXL_DISABLE_* says)
    bool hw_avx512() const { return avx512f && avx512dq && avx512vl && os_avx512; }
    bool hw_ifma() const   { return hw_avx512() && avx512ifma; }
    // what a back end may use: the hardware, as HEXL sees it (HEXL_DISABLE_*), and the build
    bool avx512() const { return hw_avx512() && !disable_dq && built_avx512; }
    bool ifma() const   { return avx512() && hw_ifma() && !disable_ifma && built_ifma; }
    std::string cpu_flags() const;     // e.g. "avx512f/dq/vl/ifma", or "no AVX-512"
    std::string env() const;           // e.g. "HEXL_DISABLE_AVX512IFMA=1, HEXL_DISABLE_AVX512DQ unset"
};
Caps detect();

// The back end this process asks for: NTRU_KERNELS when set, else the build default (KERNELS).
// Read once; an invalid NTRU_KERNELS throws std::runtime_error naming the accepted values.
struct Request {
    Backend backend = Backend::HEXL;
    std::string source;                // "KERNELS=HEXL (build default)", "NTRU_KERNELS=auto", ...
};
const Request& process_request();
Backend build_default();


//---------------------------
//   Bound verdicts and the plan (design_kernels 7)
//---------------------------

// one inequality of design_kernels 7 at this Q: what it guards, the inequality with numbers, and
// whether it holds
struct Verdict {
    std::string what;
    std::string inequality;
    bool holds = false;
    std::string otherwise;             // what runs instead when it fails (a fallback or "refused"); empty if nothing
};

// The inverse NTT's reduction plan for (Q, beta) (design_kernels 4.3): b_s, c_s (units of Q) of
// the values entering stage s, the stages after which the sum path is Barrett-reduced, or the
// inequality that no plan satisfies.
struct InvPlan {
    bool ok = false;
    std::string refused;               // the violated inequality, when !ok
    uint64_t b[kNttStages] = {};
    uint64_t c[kNttStages] = {};
    uint32_t reduce = 0;               // bit s: reduce after stage s
    int reductions() const { int r = 0; for( unsigned s=0; s<kNttStages; s++ ) r += (reduce >> s) & 1u; return r; }
    std::string stages() const;        // e.g. "after stage 6" or "none"
};
InvPlan plan_inverse(uint64_t Q, unsigned beta);
// the forward engine's bounds at (Q, beta): empty if 19 Q < 2^beta and 21 Q < 2^beta hold, else the
// violated inequality: 21 Q < 2^beta (the raw outputs, the final Barrett step's input; it implies the
// multiplicands' 19 Q < 2^beta), as the plan's verdict names it
std::string forward_refusal(uint64_t Q, unsigned beta);

// R4-3b (Stack A): the shape of a one-hot P2 layer of a schedule that the plan checks on its own (MacPlan::shape_steps):
// the first layer (split blocks, K = 4) or a middle layer (scatter blocks, K = 4 or 8), the operand rows D of its gadget
// (an exact gadget's L digits, row 0 the source; an approximate gadget's L kept digit rows), whether the gadget is exact,
// and the K_0 form of its keys
struct P2Shape {
    bool first = false;
    size_t K = 4;
    size_t D = 0;
    bool exact = true;
    bool derived = false;
    bool operator==(const P2Shape& o) const {
        return first==o.first && K==o.K && D==o.D && exact==o.exact && derived==o.derived;
    }
};
std::string name(const P2Shape& s);   // e.g. "middle K=8 D=3 approximate", "first K=4 D=5 exact"

// what the plan's bound verdicts depend on besides Q (from the scheme's gadgets)
struct Shape {
    size_t L_acc = 0;                  // digits of the accumulator gadget (operand rows D of a MAC)
    size_t L_aut = 0;                  // digits of the automorphism gadget
    size_t K = 4;                      // one-hot keys of a 2-bit layer (P2), 1 on the P0 path
    bool k0_derived = false;           // P2_DERIVE_K0
    // R4-2b: NttTables::aut_is_reversal of the ring: the automorphism c(X) -> c(X^-1) is the reversal of the
    // slots, so the blocks read a wrapped source's rows lane-reversed (abi.h); otherwise the P2 layers run the
    // reference bodies (the plan says so)
    bool aut_reversal = true;
    // R4-3b: the one-hot layers of a P2 schedule that the P2 layer types above do not serve (K = 8 layers, approximate
    // gadgets, exact K = 4 layers with more than L_acc digits), each planned on its own (MacPlan::shape_steps); empty for
    // today's layout, whose plan and report line are then S3b's
    std::vector<P2Shape> p2_shapes;
};


//---------------------------
//   R4-2b: the MAC plan of a ring (design_kernels 5, 7; plan 3.5, 3.6)
//
//   Per layer type: the path (BLOCKED: the blocks of a block set; HELPER: the reference body, helper.h),
//   the block set (its MAC arithmetic and reduction), the forward output mode of the digit rows the
//   layer reads (its decomposition's consumer: TWO_Q or RAW only where every product and sum bound holds
//   with those rows; CANON otherwise, and always for the reference bodies), and every bound verdict of the
//   chosen block (include/kernels/Bounds.h, exact u128). A bound that fails for every block set and every
//   forward mode sends the layer type to the reference body; the plan says why. S = kBlockS = 4 sources per
//   block for every K = 4 layer, so the threads' alignment stays par::layer_align(4, K, M) = min(4, M).
//   R4-3b (Stack A): the one-hot layers of a P2 schedule that the layer types do not serve are planned per shape
//   (P2Shape: K = 8 layers with S = kBlockS8 = 8 sources per block and the alignment par::layer_align(4, 8, M) =
//   min(8, M); approximate gadgets; exact K = 4 layers with more digits than the types' D).
//   Made serially (scheme set-up, set_p2_schedule(), rebind_kernels_for_test(), a test's ring), read-only afterwards:
//   the layer bodies read it inside the parallel regions.
//---------------------------

// The layer types of the plan (the P2 layers in both K_0 forms: the tests run both in every build)
enum class MacLayer : uint8_t {
    P2_FIRST = 0,         // P2 layer 0 (split blocks, PanelU32 keys), K_0 stored
    P2_FIRST_DERIVED,     //   K_0 derived
    P2_MIDDLE,            // P2 layers m >= 1 (scatter blocks, PanelU32 keys), K_0 stored
    P2_MIDDLE_DERIVED,    //   K_0 derived
    SINGLE_NONE,          // single blocks (RowsU64 keys): the ksk_aut step of a CMux layer (no extra term)
    SINGLE_ADD,           //   a CMux step (the P0 CMux layers, the odd 1-bit layer of P2): + acc_j
    SINGLE_MUL,           //   the P0 sign step: + ACC NTT(X^a), in place over ACC
};
constexpr unsigned kMacLayers = 7;
const char* name(MacLayer l);   // e.g. "P2 layer 0", "P2 layers m>=1 (K_0 derived)", "sign step"

// the plan of one layer type (R4-3b: or of one P2Shape)
struct MacStep {
    MacPath path = MacPath::HELPER;
    const BlockSet* set = nullptr;     // BLOCKED: the blocks (abi.h BlockSet: arithmetic, reduction, sum bound)
    FwdMode fwd = FwdMode::CANON;      // forward output mode of the digit rows the layer reads (HELPER: CANON)
    uint64_t A = 1;                    // their bound in units of Q (1 CANON, 2 TWO_Q, 21 the engines' RAW, 4 HEXL's RAW)
    size_t D = 0;                      // operand rows per source the bounds hold for (single blocks: the longest gadget)
    size_t K = 4;                      // R4-3b: the one-hot keys the bounds hold for (1: single blocks)
    bool exact = true;                 // R4-3b: the bounds are an exact gadget's (false: an approximate gadget's, all D rows digit rows)
    uint64_t kc = 0;                   // derived scatter blocks: KC = (K-1) D A Q^2 (block_kc)
    bool generic = false;              // D has no body of its own in the table (S3b's K = 4: outside 2..8; R4-3b's K = 8 and
                                       // approximate entries: other than 3, 4): the runtime-D body runs every block (correct, slower)
    std::string why;                   // HELPER: why the reference body runs
    std::vector<Verdict> verdicts;     // BLOCKED: the chosen block's bounds; HELPER: the failed bound, if one failed
};

struct MacPlan {
    Backend backend = Backend::HEXL;   // the resolved back end it was made for (HEXL: every layer type HELPER)
    uint64_t Q = 0;
    NttEngine ntt = NttEngine::HEXL;   // the engine of the decompositions (HEXL's RAW is its output factor 4)
    RedData red{};                     // the reductions' constants at Q (the blocks take them)
    MacStep step[kMacLayers];

    const MacStep& at(MacLayer l) const { return step[static_cast<unsigned>(l)]; }
    bool blocked(MacLayer l) const { return at(l).path==MacPath::BLOCKED; }
    // the layer type of a P2 layer: layer 0 (first) or m >= 1, with its K_0 form
    static MacLayer p2(bool first, bool derived) {
        return first ? (derived ? MacLayer::P2_FIRST_DERIVED : MacLayer::P2_FIRST) : (derived ? MacLayer::P2_MIDDLE_DERIVED : MacLayer::P2_MIDDLE);
    }
    bool any_blocked() const { for( const MacStep& s : step ) if( s.path==MacPath::BLOCKED ) return true; return false; }
    // the single-block step of an extra term for a gadget of D digits: null when that step runs the reference
    // body, or when D exceeds the digits its bounds were checked for (they grow with D)
    const MacStep* single(SingleExtra e, size_t D) const {
        const MacStep& s = step[static_cast<unsigned>(MacLayer::SINGLE_NONE) + static_cast<unsigned>(e)];
        return (s.path==MacPath::BLOCKED && D>=1 && D<=s.D) ? &s : nullptr;
    }
    // R4-3b (Stack A): the steps of the schedule's P2 shapes (Shape::p2_shapes, in that order), made with the layer
    // types' selection; a shape is found by equality of every field (no lazy planning: a shape the plan was not made
    // for has no step, and its layer runs the reference body)
    std::vector<std::pair<P2Shape, MacStep>> shape_steps;
    // the step of shape s, whatever its path (null: the plan has no such shape)
    const MacStep* shape_step(const P2Shape& s) const {
        for( const auto& ps : shape_steps ) if( ps.first==s ) return &ps.second;
        return nullptr;
    }
    // the blocked step of shape s, or null (the reference body runs)
    const MacStep* p2_step(const P2Shape& s) const {
        const MacStep* st = shape_step(s);
        return st && st->path==MacPath::BLOCKED ? st : nullptr;
    }
    // the "MAC ..." part of the kernels: report line: per layer type the path, the block set, the forward mode,
    // S and the alignment, the key access, and every bound verdict with its inequality (p2_build: the P2
    // layers are listed first, in the build's K_0 form). R4-3b: then the schedule's P2 shapes, when the plan has any
    std::string line(bool p2_build, bool derived_build) const;
};

// The MAC plan of a ring for a resolved back end (never AUTO): Q, N (the blocks serve N = 1024), the gadgets
// (shape: L_acc, L_aut, aut_reversal), the engine that decomposes (ntt: HEXL's forward has CANON and RAW = output factor 4 only)
// and the block sets the CPU and the binary run (caps: hw_avx512() / hw_ifma() and the built TUs, not
// HEXL_DISABLE_*: make_plan() honours those when it resolves the back end). Per layer type, the first
// (block set, forward mode) whose every bound holds, block sets in the back end's order (ifma: IFMA52, then
// U32 with Split52; avx512: U32 with DoubleMullo; scalar: SCALAR) and forward modes from the laziest (RAW,
// TWO_Q, CANON). hexl: every layer type HELPER. R4-3b: the same selection for every shape of shape.p2_shapes (its K,
// D, exactness and K_0 form passed to the bound checks explicitly), where a set must also hold the table entry of every
// block mode such a layer runs (a null entry, e.g. a K = 8 layer with K_0 derived, refuses the set)
MacPlan plan_mac(Backend resolved, const Caps& caps, uint64_t Q, size_t N, const Shape& shape, NttEngine ntt);

// The reference path's sums at Q (design_presets 3.5 items 1-4; critique_correctness F12(c, d)): how
// helper.h's inner products and the P2 layers of src/P2.cpp (the MAC of every back end in S3a) keep
// each sum below the reducer's input bound 2^62. Below Q = 2^26 every field is the code path of
// 40678cc (one reduction per inner product and per output, the unreduced K_0 derivation). Made at
// set-up (scheme construction, gen_gadget_matrix(); the tests make it for other moduli), read-only
// afterwards: the layer bodies read it inside the parallel regions. The P2 fields are for the layers'
// K = 4 one-hot keys whatever the build (the tests run P2 layers in P0 builds too); the middle
// layers' in-place reductions take the K of the layer body that asks (in_place()).
struct RefPlan {
    uint64_t Q = 0;
    size_t L = 0;                      // digits of the accumulator gadget
    size_t L_aut = 0;                  // digits of the automorphism gadget
    size_t K = 4;                      // one-hot keys of a P2 layer (layer 0's bound K (Q-1)^2 < 2^62)
    bool reducer = false;              // 2^11 < Q < 2^31 (helper::LazyReducer, helper::mul_u32)
    // inner_product_lazy (helper::ip_lazy_chunk): one reduction while L (Q-1)^2 + Q < 2^62 (the
    // template kernels), else a reduction every ip_chunk products
    uint64_t ip_chunk = 0;             // floor((2^62 - 1 - Q) / (Q-1)^2), >= 1 for every Q < 2^31
    bool ip_once_acc = true;           // at L (P2 sources, CMux steps), L + 1 (the P0 sign step) and L_aut
    bool ip_once_sign = true;
    bool ip_once_aut = true;
    // P2 middle layers, stored K_0 (and the wrapped terms of the reduced derivation): sources of L
    // products each that fit on top of a reduced value; below K the rows are reduced in place every
    // spr contributions; 0 = not even one source fits (the layer is refused)
    uint64_t spr = 0;
    // P2 middle layers, derived K_0: one reduction per output while 3 L Q^2 + 3 L (Q-1)^2 + Q < 2^62
    // (the unreduced derivation with the multiple k3 = 3 L Q^2 of Q), else the reduced derivation
    // (P_1..P_3 reduced by inner_product_lazy, P_0 = c - P_1 - P_2 - P_3 reduced, as layer 0 does)
    bool derived_unreduced = true;
    uint64_t k3 = 0;                   // 3 L Q^2 when derived_unreduced, else 0 (unused)
    bool layer0 = true;                // P2 layer 0: K (Q-1)^2 < 2^62, else refused
    bool sign = true;                  // P0 sign step: (Q-1)(2Q-1) < 2^62, else refused

    // in-place reductions of the rows of a middle layer with K one-hot keys (stored K_0, or derived and
    // reduced): an output sums K contributions, so its rows are reduced in place when spr < K. K is the
    // layer body's own (its template K; critique F12(c)), not the plan's.
    bool in_place(bool derived, size_t K_layer) const { return !(derived && derived_unreduced) && spr<K_layer; }
};
RefPlan plan_reference(uint64_t Q, size_t L, size_t L_aut, size_t K = 4);
// the stages of the reference path a plan may refuse
enum class RefStage : uint8_t { P2_LAYER0, P2_MIDDLE_STORED, P2_MIDDLE_DERIVED, P0_SIGN, INNER_PRODUCT };
// "" if the stage runs at this plan, else why not: the violated inequality with its numbers
std::string ref_refusal(const RefPlan& r, RefStage s);

struct Plan {
    Backend requested = Backend::HEXL;
    std::string source;                // where the request came from
    Backend resolved = Backend::HEXL;  // never AUTO
    std::string why;                   // why this back end (auto: the widest the CPU offers)
    Caps caps;
    uint64_t Q = 0;
    size_t N = 0;
    Shape shape;
    NttEngine ntt = NttEngine::HEXL;
    std::string ntt_note;              // why HEXL runs where the back end has an engine (a bound, N)
    InvPlan inv_u32, inv_ifma52;       // the inverse planner at beta = 32 and 52
    MacPlan mac;                       // R4-2b: the MAC per layer type, with the forward mode of each decomposition's consumer
    RefPlan ref;                       // the reference path's sums (helper.h and the P2 layers)
    std::vector<Verdict> verdicts;     // every bound of design_kernels 7 at this Q and shape (the reference path, the engines)

    // the "kernels:" report line (without the leading "kernels: "): one line, never a BITID line
    std::string line() const;
};

// The plan of a requested back end on this CPU for the accumulator ring (N, Q) and the scheme's
// shape. AUTO resolves to ifma, else avx512, else scalar (Caps::ifma(), Caps::avx512()); a forced
// back end the CPU, the OS, HEXL_DISABLE_* or the build does not offer throws Unavailable. A
// component whose bounds fail at this Q runs HEXL instead, and the plan says why.
Plan make_plan(Backend requested, const std::string& source, const Caps& caps, uint64_t Q, size_t N, const Shape& shape);


//---------------------------
//   The NTT engine (design_kernels 4)
//---------------------------

// The kernel table of a back end (nullptr for hexl, or a TU this binary lacks) and of an arithmetic
const Table* table(Backend b);
const Table* table_for(Arith a);   // the TU that holds the engine of arithmetic a (nullptr if not built)

// AccNtt: the correction-free negacyclic NTT of the accumulator ring, built from HEXL's engine of
// (N, Q): it copies HEXL's twiddle tables and walks HEXL's network, so its canonical outputs equal
// HEXL ComputeForward / ComputeInverse(., ., 1, 1). Forward: Cooley-Tukey without per-stage
// correction (multiplicands below 19 Q, raw outputs below 21 Q; needs 21 Q < 2^beta); output mode
// CANON (Barrett + one min), TWO_Q (Barrett) or RAW. Inverse: Gentleman-Sande with the sum-path
// reductions of plan_inverse(), N^-1 and W_last N^-1 folded into the last stage, output canonical.
// Built serially (scheme set-up), immutable afterwards: forward() and inverse() are const and use
// only the rows they are given, so any thread may call them. Rows may be 64-byte aligned (aligned
// loads and stores) or not (a Poly's rows); in place or out of place; inputs canonical.
class AccNtt {
public:
    // throws BoundError naming the violated inequality (N != 1024, 21 Q >= 2^beta, no inverse plan),
    // std::runtime_error if this binary lacks the kernel TU of `a`, and Unavailable if the hardware
    // (caps: CPU and OS, Caps::hw_avx512() / hw_ifma()) cannot run it, instead of a SIGILL at the first
    // call. HEXL_DISABLE_* do not matter here: make_plan() honours them when it picks an engine, and
    // the tests run every engine the hardware runs.
    AccNtt(const intel::hexl::NTT& hexl, Arith a, const Caps& caps = detect());
    AccNtt(const AccNtt&) = delete;
    AccNtt& operator=(const AccNtt&) = delete;

    void forward(uint64_t* out, const uint64_t* in, FwdMode mode = FwdMode::CANON) const { fwd_fn_(&d_, out, in, mode); }
    void inverse(uint64_t* out, const uint64_t* in) const { inv_fn_(&d_, out, in); }

    Arith arith() const { return arith_; }
    uint64_t modulus() const { return d_.Q; }
    const InvPlan& inv_plan() const { return plan_; }
    const NttData& data() const { return d_; }                         // the tables (tests)
    static uint64_t fwd_bound(FwdMode m) { return bounds::fwd_mode_bound(static_cast<int>(m)); }   // units of Q

private:
    Arith arith_;
    intel::hexl::AlignedVector64<uint64_t> store_;   // every table, in 64-byte aligned blocks
    NttData d_{};
    InvPlan plan_;
    FwdFn fwd_fn_ = nullptr;
    InvFn inv_fn_ = nullptr;
};


//---------------------------
//   Reductions of 64-bit sums (design_kernels 5.2; the blocks of the MAC reduce with them)
//---------------------------

RedData make_red_data(uint64_t Q);   // the constants of Split52, DoubleMullo and the scalar reduction


//---------------------------
//   R4-2b: the blocks of the multiply-accumulate (design_kernels 5; plan 3.6; the contract, the modes
//   and the in-place rule: include/kernels/abi.h)
//
//   Each kernel TU exports, per MAC arithmetic it holds, a BlockSet (abi.h): scalar SCALAR (the
//   scalar reduction), avx512 U32 (DoubleMullo), ifma IFMA52 and U32 (Split52; the U32 set is compiled
//   in src/kernels/ifma_u32.cpp). An entry is found by K, exactness, key access, derived, mode and D
//   (scatter, split) or key access, extra term, S and D (single); the entries of D = 2..8 run bodies of
//   their own D for the interior blocks of a class (and S = 4 single blocks), every other entry the
//   runtime-D body (D = 1, 9..16; the one block per class that wraps; single remainders S = 1..3;
//   unaligned rows). Instantiated: K = 4 scatter and split of exact gadgets (stored and derived K_0)
//   with PanelU32 keys, single blocks with RowsU64 keys (design A5); R4-3b (Stack A): K = 8 scatter
//   blocks (S = 8) of exact and approximate gadgets and K = 4 scatter and split blocks of approximate
//   gadgets, stored K_0 and PanelU32 keys, with bodies of their own D for D = 3 and 4 only (every other D
//   on the runtime-D body). Every other combination is a null entry (derived K_0 at K = 8 or with an
//   approximate gadget, the K = 8 split, RowsU64 scatter / split, PanelU32 single).
//---------------------------

const char* name(MacArith a);      // "SCALAR", "U32", "IFMA52"
const char* name(KeyAccess k);     // "RowsU64", "PanelU32"
const char* name(SingleExtra e);   // "none", "addend", "extra product"
std::string mode_name(unsigned mode);   // e.g. "FIRST|MIDDLE"

// the block set of a MAC arithmetic in a back end's kernel TU (null: the binary has none: hexl, a TU the
// compiler could not build, or an arithmetic the back end does not hold)
const BlockSet* block_set(Backend b, MacArith a);

// table indices: the D slot (2..8: their own, every other D: kDGeneric) and the mode (abi.h
// kBlockModes: FIRST|MIDDLE, MIDDLE, FIRST|LAST, LAST, FIRST|LAST_TAIL, LAST_TAIL; anything else throws
// std::invalid_argument)
inline unsigned d_slot(size_t D) { return (D>=kMinD && D<=kMaxD) ? static_cast<unsigned>(D - kMinD) : kDGeneric; }
unsigned mode_index(unsigned mode);
// the entries; std::invalid_argument for a shape outside the table (K other than 4 and 8, D outside 1..16,
// S outside 1..4, an invalid mode) or an entry the set does not instantiate (null). K = 4: K slot 0 (S =
// kBlockS = 4 sources per block), K = 8: K slot 1 (S = kBlockS8 = 8); exact = false: the entries of an
// approximate gadget (APPROX_ACC: every operand row a digit row, ScatterArgs / SplitArgs row0 unused)
ScatterFn scatter_fn(const BlockSet& b, size_t K, KeyAccess ka, bool derived, unsigned mode, size_t D, bool exact = true);
SplitFn split_fn(const BlockSet& b, size_t K, KeyAccess ka, bool derived, unsigned mode, size_t D, bool exact = true);
SingleFn single_fn(const BlockSet& b, KeyAccess ka, SingleExtra e, size_t S, size_t D);
// true when D runs the generic runtime-D body in every entry (the plan line warns: correct, slower)
inline bool generic_d(size_t D) { return d_slot(D)==kDGeneric; }

// What a block computes, for its bound checks (include/kernels/Bounds.h, exact u128 tests)
enum class BlockKind : uint8_t { SCATTER, SPLIT, SINGLE };
const char* name(BlockKind k);     // "scatter", "split", "single"
struct BlockShape {
    BlockKind kind = BlockKind::SCATTER;
    size_t K = 4;                        // one-hot keys (single: 1)
    size_t D = 4;                        // operand rows per source (row 0 canonical for an exact gadget)
    uint64_t A = 1;                      // the digit rows' bound in units of Q (AccNtt::fwd_bound; HEXL's lazy output: 4)
    bool derived = false;                // K_0 derived (scatter, split; exact gadgets only)
    SingleExtra extra = SingleExtra::NONE;
    bool seams = true;                   // the head / tail rows of split pieces are summed by p2_fixup (scatter, split)
    bool exact = true;                   // R4-3b: false for an approximate gadget (APPROX_ACC): all D rows are digit rows below A Q
};
// KC of a derived scatter block: (K-1) D A Q^2 (bounds::derived_kc), a multiple of Q above the subtrahends;
// 0 when the shape is not a derived scatter of an exact gadget. Throws std::overflow_error when it does not
// fit 64 bits.
uint64_t block_kc(uint64_t Q, const BlockShape& b);
// every bound the block assumes at Q with the MAC arithmetic a and a reduction of sums below 2^sum_bits:
// the products (IFMA52: A Q^2 < 2^52 per operand row; U32 / SCALAR: A Q <= 2^32), the sums of an output
// (and of a P_v, of the derived constant), and, with seams, the fix-up's sums against 2^62. R4-3b: an
// approximate shape (exact = false) sums D digit products per source (bounds::block_src), and its derived
// K_0 is refused (a verdict that fails)
std::vector<Verdict> block_verdicts(MacArith a, unsigned sum_bits, uint64_t Q, const BlockShape& b);
// "" when every one holds, else the first violated inequality with its numbers
std::string block_refusal(MacArith a, unsigned sum_bits, uint64_t Q, const BlockShape& b);

// The hot micro-benchmark of the blocks (the profile report's lines; src/kernels/bench.cpp, a library TU with
// the library's flags, so that its reference loops are the code the reference bodies run): per block kind
// (scatter MIDDLE, split MIDDLE, single with an addend; K = 4, S = 4, D rows, canonical rows at Q; R4-3b:
// and the K = 8, S = 8 scatter MIDDLE block of an approximate gadget with D - 1 digit rows, the A<D>
// layer of a D-digit gadget, when D >= 2), us per source of the reference (helper.h as p2_mid_piece /
// p2_first_piece / ep_ntt call it) and of the block of every MAC arithmetic this CPU and binary run
// (whatever NTRU_KERNELS says); a set whose bounds fail at Q is listed in `skipped`. Medians of `reps`
// interleaved repetitions of `iters` calls. One block's rows and keys stay in L1/L2: not the bootstrap's
// in-situ cost.
struct BlockBenchRow {
    std::string label;
    double ref_us = 0;
    std::vector<std::pair<std::string, double>> sets;   // (BlockSet name, us per source)
    std::string skipped;
};
std::vector<BlockBenchRow> bench_blocks(uint64_t Q, size_t D, size_t reps = 7, size_t iters = 300);

// The keys of a layer as a PanelU32 panel (design_kernels 5.3): one 64-byte aligned uint32_t array,
// [g = slot vector][v][d][8 lanes], so that the K D chunks of one slot vector are contiguous. Built
// serially (key generation), read-only afterwards.
class KeyPanel {
public:
    // rows[v*D + d] (v < nkeys, d < D): the folded NTT rows of the keys, kNttN canonical words each;
    // throws std::runtime_error naming the first word >= Q (or Q >= 2^32): nothing is packed then
    void pack(const uint64_t* const* rows, size_t nkeys, size_t D, uint64_t Q);
    void clear() { w_.clear(); w_.shrink_to_fit(); keys_ = D_ = 0; }
    const uint32_t* data() const { return w_.empty() ? nullptr : w_.data(); }
    bool empty() const { return w_.empty(); }
    size_t keys() const { return keys_; }
    size_t D() const { return D_; }
    size_t bytes() const { return w_.size()*sizeof(uint32_t); }
    // word d of key v at slot k (tests)
    uint32_t at(size_t v, size_t d, size_t k) const { return w_[((k >> 3)*keys_*D_ + v*D_ + d)*8 + (k & 7)]; }
private:
    intel::hexl::AlignedVector64<uint32_t> w_;
    size_t keys_ = 0, D_ = 0;
};


}  // namespace kern

#endif

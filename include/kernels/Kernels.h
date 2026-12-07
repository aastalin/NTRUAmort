#ifndef KERNELS_KERNELS_H_
#define KERNELS_KERNELS_H_

//---------------------------------------------------------------------------
//   R4-2: kernel back ends of the accumulator ring (design_kernels 6-8; plan W2)
//
//   Back ends (cmake -DKERNELS=..., the build default; the environment
//   variable NTRU_KERNELS=hexl|scalar|avx512|ifma|auto overrides it at run
//   time, read once, before key generation):
//     hexl    HEXL's NTT and helper.h's MAC: the code paths of R4-5 (default)
//     scalar  the portable kernels; in S3a HEXL's NTT and helper.h's MAC
//     avx512  the U32 NTT engine (AVX-512 F/DQ/VL), helper.h's MAC
//     ifma    the IFMA52 NTT engine (AVX-512 IFMA), helper.h's MAC
//     auto    the best the CPU and the bounds allow: ifma, else avx512, else scalar
//   Every back end gives outputs bit-identical to hexl, for every Q the build
//   accepts (design_kernels 3, Lemmas U / M / S): everything stored between
//   kernel calls is canonical, and an engine copies HEXL's twiddle tables and
//   walks HEXL's network, so with canonical outputs it computes HEXL's map.
//   The blocked MAC (S3b) plugs into the same plan and tables (the block
//   contract below, the reductions of include/kernels/impl.h).
//
//   Files: Bounds.h (the inequalities), abi.h (what the kernel TUs export),
//   impl.h (the templates; kernel TUs only), src/kernels/dispatch.cpp (this
//   header's functions), src/kernels/{scalar,avx512,ifma}.cpp (the kernel TUs,
//   each with its own ISA flags and namespace).
//---------------------------------------------------------------------------

#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <hexl/hexl.hpp>
#include "kernels/Bounds.h"
#include "kernels/abi.h"

namespace kern {

enum class Backend : uint8_t { HEXL, SCALAR, AVX512, IFMA, AUTO };
enum class NttEngine : uint8_t { HEXL, U32, IFMA52 };   // the NTT of the accumulator ring
enum class MacPath : uint8_t { HELPER };                // S3a: helper.h's lazily reduced inner products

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

// what the plan's bound verdicts depend on besides Q (from the scheme's gadgets)
struct Shape {
    size_t L_acc = 0;                  // digits of the accumulator gadget (operand rows D of a MAC)
    size_t L_aut = 0;                  // digits of the automorphism gadget
    size_t K = 4;                      // one-hot keys of a 2-bit layer (P2), 1 on the P0 path
    bool k0_derived = false;           // P2_DERIVE_K0
};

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
    std::string why;                   // why this back end (auto: the CPU's best)
    Caps caps;
    uint64_t Q = 0;
    size_t N = 0;
    Shape shape;
    NttEngine ntt = NttEngine::HEXL;
    std::string ntt_note;              // why HEXL runs where the back end has an engine (a bound, N)
    FwdMode fwd = FwdMode::CANON;      // forward output mode of the decomposition (S3a: CANON)
    InvPlan inv_u32, inv_ifma52;       // the inverse planner at beta = 32 and 52
    MacPath mac = MacPath::HELPER;
    RefPlan ref;                       // the reference path's sums (helper.h and the P2 layers)
    std::vector<Verdict> verdicts;     // every bound of design_kernels 7 at this Q and shape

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
//   Reductions of 64-bit sums (design_kernels 5.2; tests now, the blocked MAC in S3b)
//---------------------------

RedData make_red_data(uint64_t Q);   // the constants of Split52, DoubleMullo and the scalar reduction


//---------------------------
//   The block contract of the blocked MAC (plan 3.6; declared here in S3a, implemented in S3b)
//
//   scatter_block<Mul, Red, S, K, D, DERIVED, MODE, KeyAccess>: S sources of one residue class,
//   K one-hot keys of D rows each; o[s + v] += sum_d a[s][d] key[v][d] slot-wise. Outputs
//   0..K-2 arrive as partial sums (carry), outputs 0..S-1 leave complete and reduced (in place),
//   outputs S..S+K-2 leave in the carry. MODE: FIRST (head rows assigned, unreduced) combined
//   with one of MIDDLE, LAST (the wrapped terms use the merged keys on the automorphism copies
//   and complete the head) or LAST_TAIL (a split piece that ends the class: the wrapped terms go
//   to its tail, nothing is reduced there). A one-block piece is FIRST|MIDDLE, FIRST|LAST (a
//   whole class with M = S) or FIRST|LAST_TAIL. split_block covers layer 0 (K = 4, 8: products
//   reduced to P_u, then the per-source monomials), single_block K = 1 (the P0 sign and CMux
//   steps, the odd 1-bit layer). In-place rule: every load of slot vector g precedes its stores;
//   wrapped sources read copies (materialised rev rows, or lane-reversed workspace digit rows).
//   The reference bodies (src/P2_ref.cpp, the hexl back end) are the semantics; the blocks must
//   equal them bit for bit.
//---------------------------

enum BlockMode : unsigned { FIRST = 1u, MIDDLE = 2u, LAST = 4u, LAST_TAIL = 8u };
enum class KeyAccess : uint8_t { RowsU64, PanelU32 };   // today's folded Poly rows, or 32-bit panels

// the rows of one scatter block (S sources, K keys, D operand rows)
struct ScatterArgs {
    const uint64_t* const* a = nullptr;        // S*D operand rows: a[s*D + d] (row 0 = the source for exact gadgets)
    const uint64_t* const* keys = nullptr;     // KeyAccess::RowsU64: K*D key rows (K-1 when DERIVED)
    const uint32_t* panel = nullptr;           // KeyAccess::PanelU32: [g][v][d][8 lanes]
    const uint64_t* const* rev = nullptr;      // LAST / LAST_TAIL: automorphism rows of the wrapped sources
    const uint64_t* const* merged = nullptr;   // LAST / LAST_TAIL: merged keys
    uint64_t* const* outs = nullptr;           // S output rows (in place over the sources)
    uint64_t* carry = nullptr;                 // K-1 rows, stride N
    uint64_t* head = nullptr;                  // K-1 rows (FIRST: assigned; LAST: completed)
    uint64_t* tail = nullptr;                  // K-1 rows (LAST_TAIL)
    uint64_t kc = 0;                           // DERIVED: KC = (K-1) D A Q^2 (bounds::derived_kc)
    size_t N = kNttN;
};
// the rows of a first-layer block (K = 2U keys, U output offsets)
struct SplitArgs {
    const uint64_t* const* a = nullptr;        // S*D operand rows
    const uint64_t* const* keys = nullptr;
    const uint32_t* panel = nullptr;
    const uint64_t* const* mono_pos = nullptr; // S rows NTT(X^{a_s})
    const uint64_t* const* mono_neg = nullptr; // S rows NTT(X^{-a_s})
    uint64_t* const* outs = nullptr;
    uint64_t* carry = nullptr;                 // U-1 rows
    uint64_t* first = nullptr;                 // U-1 rows: the class's head outputs
    size_t N = kNttN;
};
// the rows of a single-key block (K = 1): out[s] = add[s] (or x_s y_s) + sum_d a[s][d] key[d], reduced
struct SingleArgs {
    const uint64_t* const* a = nullptr;        // S*D operand rows
    const uint64_t* const* keys = nullptr;     // D key rows
    const uint32_t* panel = nullptr;
    const uint64_t* const* add = nullptr;      // S addend rows, or null
    const uint64_t* const* mul_x = nullptr;    // S extra-product rows (the sign step's X^a ACC), or null
    const uint64_t* const* mul_y = nullptr;
    uint64_t* const* outs = nullptr;
    size_t N = kNttN;
};
typedef void (*ScatterFn)(const ScatterArgs& args, const RedData& red);
typedef void (*SplitFn)(const SplitArgs& args, const RedData& red);
typedef void (*SingleFn)(const SingleArgs& args, const RedData& red);

}  // namespace kern

#endif

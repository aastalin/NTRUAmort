#ifndef KERNELS_ABI_H_
#define KERNELS_ABI_H_

//---------------------------------------------------------------------------
//   R4-2: what the dispatcher hands to the kernel translation units
//
//   src/kernels/dispatch.cpp (an ordinary TU of the library) checks every
//   bound, builds every table and picks a kernel TU; the kernel TUs
//   src/kernels/{scalar,avx512,ifma}.cpp, compiled with their own ISA flags,
//   each export one Table of function pointers and nothing else (R4-2b: the
//   second ifma TU, ifma_u32.cpp, exports the one BlockSet the ifma Table
//   points to). This header
//   is the whole interface between the two sides: plain data, enums and
//   function-pointer types only (no STL, no inline function, no template), so
//   that a kernel TU shares no code with any other TU (the ODR rule of
//   design_kernels 6.3; scripts/check_isa.sh checks it).
//---------------------------------------------------------------------------

#include <cstddef>
#include <cstdint>

namespace kern {

// Output range of a forward transform (design_kernels 4.2). In every mode the output is the NTT
// mod Q; CANON is canonical (bit-identical to HEXL ComputeForward(.,.,1,1)), TWO_Q is below 2Q,
// RAW below 21Q (the engines' raw output; HEXL's output_mod_factor 4 gives less than 4Q).
// The blocked MAC (R4-2b) takes TWO_Q or RAW digit rows where its bounds allow (the plan's choice per
// consumer); the inverse transform and the decomposition always see canonical rows.
enum class FwdMode : int { CANON = 0, TWO_Q = 1, RAW = 2 };

// Arithmetic of an NTT engine: Shoup multiplications and Barrett reductions with beta-bit quotients
enum class Arith : int { U32 = 0, IFMA52 = 1 };   // beta = 32 (vpmuludq) or 52 (vpmadd52{lo,hi}uq)

constexpr std::size_t kNttN      = 1024;   // the ring the engines serve: the accumulator ring
constexpr unsigned    kNttStages = 10;     // log2(kNttN)

// The tables and constants of one engine, owned by kern::AccNtt (every array 64-byte aligned).
// Forward: HEXL's GetRootOfUnityPowers() W, twiddle W[m + i] for group i of the stage with m
// groups; the t = 4, 2, 1 stages read lane-expanded copies (8 lanes per 16-element block).
// Inverse: HEXL's GetInvRootOfUnityPowers() V, consecutive per stage, lane-expanded for
// t = 1, 2, 4; the last stage multiplies the sum by N^-1 and the difference by W_last N^-1.
// Every *p array holds the Shoup factors floor(w 2^beta / Q) of its twiddles.
struct NttData {
    uint64_t Q;
    unsigned beta;                               // 32 or 52
    const uint64_t* W;  const uint64_t* Wp;      // kNttN entries
    const uint64_t* W4; const uint64_t* Wp4;     // kNttN/2 entries each: lane l of block k
    const uint64_t* W2; const uint64_t* Wp2;
    const uint64_t* W1; const uint64_t* Wp1;
    const uint64_t* V;  const uint64_t* Vp;      // kNttN entries
    const uint64_t* V1; const uint64_t* Vp1;     // kNttN/2 entries each
    const uint64_t* V2; const uint64_t* Vp2;
    const uint64_t* V4; const uint64_t* Vp4;
    uint64_t ninv, ninv_p;                       // N^-1 mod Q and its Shoup factor
    uint64_t nw, nw_p;                           // W_last N^-1 mod Q and its Shoup factor
    uint64_t barrett;                            // floor(2^beta / Q)
    uint32_t inv_reduce;                         // bit s: Barrett-reduce the sum path after inverse stage s
    uint64_t inv_cq[kNttStages];                 // c_s Q of inverse stage s
};

// Constants of the reductions of a 64-bit sum to [0, Q) (design_kernels 5.2)
struct RedData {
    uint64_t Q;
    uint64_t r52;     // floor(2^52 / Q)            (Barrett-52, Split52)
    uint64_t c51;     // 2^51 mod Q                 (Split52)
    double   inv_rz;  // 1/Q rounded toward zero    (DoubleMullo)
    double   inv_rn;  // 1/Q rounded to nearest     (the scalar reduction, helper::LazyReducer's)
};

// out = NTT(in) in the given output mode; in place (out == in) or out of place; in canonical
typedef void (*FwdFn)(const NttData* d, uint64_t* out, const uint64_t* in, FwdMode mode);
// out = INTT(in), canonical; in place or out of place; in canonical
typedef void (*InvFn)(const NttData* d, uint64_t* out, const uint64_t* in);
// out[k] = in[k] mod Q for len words (in place allowed), within the reduction's input bound
typedef void (*RedRowFn)(const RedData* r, uint64_t* out, const uint64_t* in, std::size_t len);

//---------------------------
//   R4-2b: the blocks of the multiply-accumulate (design_kernels 5; plan 3.6)
//
//   A block computes, slot by slot (8 slots per vector), the products of S sources of one residue
//   class with the keys of a layer and adds them into the outputs the sources feed:
//     scatter (layers m >= 1, K one-hot keys of D rows; K = 4: 2-bit layers, K = 8: Stack A's 3-bit layers,
//             R4-3b):  o[s + v] += sum_d a[s][d] key[v][d]
//     split   (layer 0, K = 2U keys): P_v = <a[s], key_v> reduced, then o[s + u] += m+_s P_2u + m-_s P_2u+1
//     single  (K = 1: the P0 sign and CMux steps, the odd 1-bit layer, the ksk_aut step):
//             out[s] = (addend | x_s y_s | 0) + sum_d a[s][d] key[d], reduced
//   Operand rows: a[s*D + d]. Exact gadgets: d = 0 the source row itself (canonical), d >= 1 its
//   digit rows (below A Q for the forward mode the plan chose: A = 1 CANON, 2 TWO_Q, 21 the engines'
//   RAW, 4 HEXL's lazy output). Approximate gadgets (APPROX_ACC, Stack A; R4-3b): no source row, every
//   a[s*D + d] (d = 0..D-1) a digit row below A Q. Keys are canonical. Outputs 0..S-1 of a block leave
//   complete and reduced (in place over the sources' rows: outs[s] may be a[s*D] for an exact gadget;
//   for an approximate one outs[s] is the source row, which no operand row is); the outputs the next
//   block completes leave as unreduced partial sums (carry). Modes (a K-key block; plan 3.6):
//     FIRST      the block's first K-1 outputs are the class's (or the piece's) head: assigned
//                unreduced into head[] (no carry comes in);
//     MIDDLE     carry in (K-1 rows, not with FIRST), carry out: outputs S..S+K-2;
//     LAST       the class's last block: the pairs s + v >= S wrap to the class's outputs 0..K-2:
//                the merged keys times the automorphism (the lane-reversed rows) of source s; with
//                FIRST (M = S) they are added in registers, otherwise into head[] and the completed
//                head outputs are reduced into head_out[];
//     LAST_TAIL  a split piece that ends the class: the wrapped terms are assigned unreduced into
//                tail[] (the seam fix-up adds them to the first piece's head).
//   Valid modes: FIRST|MIDDLE, MIDDLE, FIRST|LAST, LAST, FIRST|LAST_TAIL, LAST_TAIL. A split piece
//   that ends inside the class ends with a MIDDLE block whose carry_out rows are its tail.
//   In-place rule: within a slot vector every load precedes every store (outs may alias the
//   sources' row 0, carry_out may be carry_in, head_out may be head); the lane-reversed reads of a
//   LAST / LAST_TAIL block read the digit rows (never written by a block) and, for an exact gadget,
//   copies of row 0 that the block makes into row0[] before its first store (an approximate gadget
//   has no source row: no copy). No pointer is __restrict.
//   Bounds (the caller's plan checks them, include/kernels/Bounds.h): every product exact for the
//   MAC arithmetic (IFMA52: below 2^52; U32 and scalar: operands below 2^32) and every reduced sum
//   below 2^sum_bits of the BlockSet.
//   Alignment: an entry runs its aligned instantiation when every row it loads or stores with an
//   alignment-sensitive instruction is 64-byte aligned (operands, panels, outputs, carry, head,
//   tail, copies, addends, extra-product rows), otherwise the unaligned generic runtime-D
//   instantiation (rows of a std::vector or a Poly: tests). RowsU64 key rows (Poly rows) are always
//   read with unaligned loads.
//---------------------------

constexpr unsigned kBlockS = 4;          // sources per block of the K = 4 layers (critique F5: S = min(max(S_pref, K), M))
constexpr unsigned kBlockS8 = 8;         // R4-3b: sources per block of the K = 8 layers (S >= K - 1, critique F5)
constexpr unsigned kMaxBlockS = 4;       // single blocks: S = 1..4 (remainders)

// one bit each; a block's mode is FIRST combined with one of MIDDLE, LAST, LAST_TAIL
enum BlockMode : unsigned { FIRST = 1u, MIDDLE = 2u, LAST = 4u, LAST_TAIL = 8u };
// table index of a mode: (FIRST ? 1 : 0) + 2 (MIDDLE: 0, LAST: 1, LAST_TAIL: 2)
constexpr unsigned kBlockModes = 6;

enum class KeyAccess : int { RowsU64 = 0, PanelU32 = 1 };   // folded Poly rows (unaligned), or 32-bit panels
constexpr unsigned kKeyAccesses = 2;

// the multiply of a MAC: IFMA52 vpmadd52luq (every product below 2^52), U32 vpmuludq + vpaddq
// (operands below 2^32), SCALAR uint64_t (u32 x u32) products, as helper::mul_u32
enum class MacArith : int { SCALAR = 0, U32 = 1, IFMA52 = 2 };
constexpr unsigned kMacAriths = 3;

// the D slots of the tables: D = 2..8 a slot each, every other D (1, 9..16) the generic slot kDGeneric (the runtime-D
// entry). Own-D bodies behind the slots: S3b's K = 4 exact scatter / split entries and the S = 4 single entries for
// every D = 2..8; R4-3b's Stack A scatter / split entries (K = 8, approximate K = 4) for D = 3 and 4 only, their other
// D slots hold the generic slot's entry (impl.h entry_d); a wrap shape (LAST, LAST_TAIL) runs the runtime-D body in
// every entry (impl.h body_d), and so do the single remainders S = 1..3
constexpr unsigned kMinD = 2, kMaxD = 8;
constexpr unsigned kDGeneric = kMaxD - kMinD + 1;   // the table slot of the generic entry
constexpr unsigned kDSlots = kDGeneric + 1;
constexpr unsigned kMaxGenericD = 16;               // the generic entry takes 1 <= D <= 16

// K slots of the scatter and split tables: slot 0 is K = 4 with S = kBlockS = 4 sources per block; slot 1
// (R4-3b, Stack A's 3-bit middle layers) is K = 8 with S = kBlockS8 = 8 (S >= K - 1, critique F5: every
// wrapped pair falls in the class's last block). Split slot 1 is null: the first layer has K = 4 (k_0 = 2,
// critique_feasibility 9 item 5).
constexpr unsigned kKSlots = 2;

// R4-3b: the exactness index of the scatter and split tables: 0 an exact gadget (row 0 of a source is the
// source itself, P0-A folding), 1 an approximate gadget (APPROX_ACC: digit rows only). Derived K_0 needs an
// exact gadget (<g^-1(c), g> = c): the approximate derived entries are null, and so are the K = 8 derived
// ones (no DERIVED blocks for K = 8 layers, S4_spec 0.3).
constexpr unsigned kExactSlots = 2;

// single blocks: what the D products are added to
enum class SingleExtra : int { NONE = 0, ADD = 1, MUL = 2 };   // nothing (ksk_aut step), an addend row, x_s y_s (sign step)
constexpr unsigned kSingleExtras = 3;

// Scatter block: S sources of one class (kBlockS for K = 4, kBlockS8 for K = 8), K one-hot keys of D rows
// (K - 1 with DERIVED, key 0 derived: p_0 = a[s][0] + kc - sum_{v >= 1} p_v, kc a multiple of Q above the
// subtrahends; exact gadgets only)
struct ScatterArgs {
    const uint64_t* const* a;        // S*D operand rows, a[s*D + d] (approximate gadgets: every row a digit row)
    const uint32_t* panel;           // PanelU32 one-hot panel [g][v'][d][8 lanes], v' = v (stored) or v - 1 (derived)
    const uint32_t* merged;          // PanelU32 merged panel [g][v-1][d][8], v = 1..K-1 (LAST, LAST_TAIL)
    const uint64_t* const* keys;     // RowsU64 one-hot key rows [v'*D + d] (not instantiated: every RowsU64 scatter entry is null)
    const uint64_t* const* mkeys;    // RowsU64 merged key rows [(v-1)*D + d]
    uint64_t* const* row0;           // LAST, LAST_TAIL of an exact gadget: K-1 rows; the block copies row 0 of the wrapped sources
                                     // s >= S-K+1 into row0[s-(S-K+1)]. Unused (may be null) for an approximate gadget
    uint64_t* const* outs;           // S output rows (the complete outputs 0..S-1; FIRST: K-1..S-1)
    const uint64_t* const* carry_in; // K-1 rows (not FIRST)
    uint64_t* const* carry_out;      // K-1 rows (MIDDLE), may be carry_in
    uint64_t* const* head;           // K-1 rows: FIRST (assigned, unreduced), LAST without FIRST (read)
    uint64_t* const* head_out;       // K-1 rows: LAST without FIRST (head + wrapped terms, reduced), may be head
    uint64_t* const* tail;           // K-1 rows: LAST_TAIL (the wrapped terms, assigned, unreduced)
    uint64_t kc;                     // DERIVED: the constant KC (bounds::derived_kc)
    uint32_t D;                      // operand rows per source (the generic entry's D; the others' must equal theirs)
};

// Split block (layer 0): S sources, K = 2U one-hot keys (K - 1 with DERIVED: P_0 = c + (K-1) Q - sum P_v,
// reduced), U output offsets, U - 1 carry / head / tail rows; merged keys v = 2..K-1 for the wrapped sources
struct SplitArgs {
    const uint64_t* const* a;        // S*D operand rows (approximate gadgets: every row a digit row)
    const uint32_t* panel;           // PanelU32 one-hot panel [g][v'][d][8]
    const uint32_t* merged;          // PanelU32 merged panel [g][v-2][d][8], v = 2..K-1 (LAST, LAST_TAIL)
    const uint64_t* const* keys;     // RowsU64 (not instantiated: every RowsU64 split entry is null)
    const uint64_t* const* mkeys;
    const uint64_t* const* mono_pos; // S rows NTT(X^{a_s}), canonical
    const uint64_t* const* mono_neg; // S rows NTT(X^{-a_s}), canonical
    uint64_t* const* row0;           // LAST, LAST_TAIL of an exact gadget: U-1 rows (row 0 copies of the sources s >= S-U+1);
                                     // unused (may be null) for an approximate gadget
    uint64_t* const* outs;           // S output rows
    const uint64_t* const* carry_in; // U-1 rows
    uint64_t* const* carry_out;      // U-1 rows
    uint64_t* const* head;           // U-1 rows
    uint64_t* const* head_out;       // U-1 rows
    uint64_t* const* tail;           // U-1 rows
    uint32_t D;
};

// Single block (K = 1): out[s] = (extra) + sum_d a[s][d] key[d], reduced, for S = 1..4 sources (one key)
struct SingleArgs {
    const uint64_t* const* a;        // S*D operand rows
    const uint64_t* const* keys;     // RowsU64: D key rows (Poly rows: unaligned loads)
    const uint32_t* panel;           // PanelU32 [g][d][8] (not instantiated)
    const uint64_t* const* add;      // SingleExtra::ADD: S addend rows (canonical)
    const uint64_t* const* mul_x;    // SingleExtra::MUL: S rows x_s (canonical)
    const uint64_t* const* mul_y;    // SingleExtra::MUL: S rows y_s (canonical)
    uint64_t* const* outs;           // S output rows; may alias a[s*D], add[s] or mul_x[s]
    uint32_t D;
    uint32_t S;                      // 1..4: the entry of the table slot S - 1 (checked by the dispatcher)
};

typedef void (*ScatterFn)(const ScatterArgs* args, const RedData* red);
typedef void (*SplitFn)(const SplitArgs* args, const RedData* red);
typedef void (*SingleFn)(const SingleArgs* args, const RedData* red);

// The blocks of one MAC arithmetic in one kernel TU (null entries: not instantiated)
struct BlockSet {
    MacArith arith;
    const char* name;                // e.g. "IFMA52 + Split52"
    unsigned sum_bits;               // the reduction's input bound: every reduced sum below 2^sum_bits (62 or 63)
    // [K slot][exactness: exact, approximate][key access][derived][mode][D]
    ScatterFn scatter[kKSlots][kExactSlots][kKeyAccesses][2][kBlockModes][kDSlots];
    SplitFn   split[kKSlots][kExactSlots][kKeyAccesses][2][kBlockModes][kDSlots];
    SingleFn  single[kKeyAccesses][kSingleExtras][kMaxBlockS][kDSlots];  // [key access][extra][S-1][D]
};

// What a kernel TU exports. Rows may be 64-byte aligned or not: the kernels test the pointers and
// use aligned loads and stores when every row of a call is aligned (the workspace and accumulator
// rows), unaligned ones otherwise (rows of a Poly). A null entry: the TU has no such kernel.
struct Table {
    const char* isa;              // "scalar", "avx512", "ifma"
    FwdFn    fwd_u32;             // U32 NTT engine           (avx512)
    InvFn    inv_u32;
    FwdFn    fwd_ifma52;          // IFMA52 NTT engine        (ifma)
    InvFn    inv_ifma52;
    RedRowFn red_split52;         // Split52 reduction        (ifma)
    RedRowFn red_doublemullo;     // DoubleMullo reduction    (avx512)
    RedRowFn red_scalar;          // scalar reduction         (scalar)
    const BlockSet* mac[kMacAriths];   // R4-2b: the blocks per MAC arithmetic (scalar: SCALAR; avx512: U32; ifma: IFMA52 and U32)
};

// One per kernel TU; the dispatcher links only the TUs CMake built (NTRU_KERN_AVX512, NTRU_KERN_IFMA).
namespace scalar { const Table* table(); }
namespace avx512 { const Table* table(); }
namespace ifma   { const Table* table(); }

}  // namespace kern

#endif

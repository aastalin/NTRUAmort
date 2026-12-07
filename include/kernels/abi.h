#ifndef KERNELS_ABI_H_
#define KERNELS_ABI_H_

//---------------------------------------------------------------------------
//   R4-2: what the dispatcher hands to the kernel translation units
//
//   src/kernels/dispatch.cpp (an ordinary TU of the library) checks every
//   bound, builds every table and picks a kernel TU; the kernel TUs
//   src/kernels/{scalar,avx512,ifma}.cpp, compiled with their own ISA flags,
//   each export one Table of function pointers and nothing else. This header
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
// S3a only uses CANON; TWO_Q and RAW are for the blocked MAC of S3b (where its bounds allow).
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
    const void* blocks;           // S3b: the block kernels of the MAC (plan 3.6); null in S3a
};

// One per kernel TU; the dispatcher links only the TUs CMake built (NTRU_KERN_AVX512, NTRU_KERN_IFMA).
namespace scalar { const Table* table(); }
namespace avx512 { const Table* table(); }
namespace ifma   { const Table* table(); }

}  // namespace kern

#endif

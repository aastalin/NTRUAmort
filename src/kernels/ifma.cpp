//---------------------------------------------------------------------------
//   R4-2: the AVX-512 IFMA kernels (kern::ifma)
//
//   Compiled with -mavx512f -mavx512dq -mavx512vl -mavx512ifma (and without
//   LTO), only when the compiler accepts these flags (CMakeLists.txt). The
//   IFMA52 NTT engine (design_kernels 4: Shoup and Barrett with
//   vpmadd52{lo,hi}uq, every multiplicand below 2^52), the Split52 reduction
//   (design_kernels 5.2), and the blocks of the MAC (R4-2b) with IFMA52
//   products (below 2^52) and Split52 (sums below 2^63). The ifma back end's
//   U32 blocks (U32 products with Split52, for the moduli where the IFMA52
//   products are refused: Q >= 2^26, design_kernels 7) are compiled in the
//   second ifma TU, src/kernels/ifma_u32.cpp; this table holds their address.
//   Exports one table (include/kernels/abi.h) and nothing else.
//---------------------------------------------------------------------------

#define KERN_NS ifma
#define KERN_AVX512 1
#define KERN_IFMA 1
#include "kernels/impl.h"

namespace kern {
namespace ifma {

extern constinit const BlockSet blocks_u32;   // src/kernels/ifma_u32.cpp

namespace {

constexpr BlockSet kBlocksIFMA52 = make_block_set<MacIFMA52>(MacArith::IFMA52, "IFMA52 + Split52", 63);

const Table kTable = {
    "ifma",
    nullptr, nullptr,                                   // U32 NTT: the avx512 TU
    &fwd_entry<ArithIFMA52>, &inv_entry<ArithIFMA52>,   // IFMA52 NTT engine
    &red_row_simd<RedSplit52>,                          // Split52 reduction
    nullptr,                                            // DoubleMullo: the avx512 TU
    nullptr,                                            // scalar reduction: the scalar TU
    { nullptr, &blocks_u32, &kBlocksIFMA52 },           // the MAC blocks: U32 (ifma_u32.cpp) and IFMA52
};

}  // namespace

const Table* table() { return &kTable; }

}  // namespace ifma
}  // namespace kern

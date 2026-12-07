//---------------------------------------------------------------------------
//   R4-2: the AVX-512 IFMA kernels (kern::ifma)
//
//   Compiled with -mavx512f -mavx512dq -mavx512vl -mavx512ifma (and without
//   LTO), only when the compiler accepts these flags (CMakeLists.txt). The
//   IFMA52 NTT engine (design_kernels 4: Shoup and Barrett with
//   vpmadd52{lo,hi}uq, every multiplicand below 2^52) and the Split52
//   reduction (design_kernels 5.2). Exports one table (include/kernels/abi.h)
//   and nothing else.
//---------------------------------------------------------------------------

#define KERN_NS ifma
#define KERN_AVX512 1
#define KERN_IFMA 1
#include "kernels/impl.h"

namespace kern {
namespace ifma {
namespace {

const Table kTable = {
    "ifma",
    nullptr, nullptr,                                   // U32 NTT: the avx512 TU
    &fwd_entry<ArithIFMA52>, &inv_entry<ArithIFMA52>,   // IFMA52 NTT engine
    &red_row_simd<RedSplit52>,                          // Split52 reduction
    nullptr,                                            // DoubleMullo: the avx512 TU
    nullptr,                                            // scalar reduction: the scalar TU
    nullptr,                                            // S3b: block kernels
};

}  // namespace

const Table* table() { return &kTable; }

}  // namespace ifma
}  // namespace kern

//---------------------------------------------------------------------------
//   R4-2: the portable kernels (kern::scalar)
//
//   Compiled without AVX-512 (-mno-avx512f, no -march; see CMakeLists.txt) and
//   without LTO: the path of CPUs without AVX-512 and the reference of the
//   vector kernels: the scalar reduction of a 64-bit sum (the arithmetic of
//   helper::LazyReducer) and the blocks of the MAC (R4-2b) with uint64_t loops
//   (helper::mul_u32's products, the scalar reduction: sums below 2^62). The
//   scalar back end keeps HEXL's NTT (design_kernels 6.1).
//   Exports one table (include/kernels/abi.h) and nothing else.
//---------------------------------------------------------------------------

#define KERN_NS scalar
#define KERN_AVX512 0
#define KERN_IFMA 0
#include "kernels/impl.h"

namespace kern {
namespace scalar {
namespace {

constexpr BlockSet kBlocks = make_block_set<MacScalar>(MacArith::SCALAR, "SCALAR + scalar reduction", 62);

const Table kTable = {
    "scalar",
    nullptr, nullptr,                   // U32 NTT: not in this TU
    nullptr, nullptr,                   // IFMA52 NTT: not in this TU
    nullptr,                            // Split52
    nullptr,                            // DoubleMullo
    &red_row_scalar<RedScalar>,         // scalar reduction
    { &kBlocks, nullptr, nullptr },     // the MAC blocks: SCALAR (U32, IFMA52: the vector TUs)
};

}  // namespace

const Table* table() { return &kTable; }

}  // namespace scalar
}  // namespace kern

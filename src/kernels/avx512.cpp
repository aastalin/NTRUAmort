//---------------------------------------------------------------------------
//   R4-2: the AVX-512 kernels without IFMA (kern::avx512)
//
//   Compiled with -mavx512f -mavx512dq -mavx512vl -mno-avx512ifma (and without
//   LTO; see CMakeLists.txt): the back end of AVX-512 CPUs without IFMA. The
//   U32 NTT engine (design_kernels 4: Shoup and Barrett with vpmuludq, every
//   multiplicand below 2^32), the DoubleMullo reduction (design_kernels 5.2), and
//   the blocks of the MAC (R4-2b) with U32 products (vpmuludq, operands below
//   2^32) and DoubleMullo (sums below 2^62).
//   Exports one table (include/kernels/abi.h) and nothing else; must contain
//   no vpmadd52 instruction (scripts/check_isa.sh).
//---------------------------------------------------------------------------

#define KERN_NS avx512
#define KERN_AVX512 1
#define KERN_IFMA 0
#include "kernels/impl.h"

namespace kern {
namespace avx512 {
namespace {

constexpr BlockSet kBlocksU32 = make_block_set<MacU32<RedDoubleMullo>>(MacArith::U32, "U32 + DoubleMullo", 62);

const Table kTable = {
    "avx512",
    &fwd_entry<ArithU32>, &inv_entry<ArithU32>,   // U32 NTT engine
    nullptr, nullptr,                             // IFMA52 NTT: the ifma TU
    nullptr,                                      // Split52: the ifma TU
    &red_row_simd<RedDoubleMullo>,                // DoubleMullo reduction
    nullptr,                                      // scalar reduction: the scalar TU
    { nullptr, &kBlocksU32, nullptr },            // the MAC blocks: U32
};

}  // namespace

const Table* table() { return &kTable; }

}  // namespace avx512
}  // namespace kern

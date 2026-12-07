//---------------------------------------------------------------------------
//   R4-2b: the U32 blocks of the ifma back end (kern::ifma, second TU)
//
//   The blocks of the MAC with U32 products (vpmuludq, operands below 2^32)
//   and the Split52 reduction (sums below 2^63): what the ifma back end runs
//   where the IFMA52 products are refused (Q >= 2^26; design_kernels 7). A TU
//   of its own only so that the two block sets of the ifma back end compile in
//   parallel (each about as long as the avx512 TU); compiled with the ifma
//   TU's flags (Split52 uses vpmadd52) and the same ODR rule: impl.h's code in
//   this TU's anonymous namespace, one exported object, constant-initialized
//   (no code runs at start-up), whose address src/kernels/ifma.cpp puts into
//   the ifma table. scripts/check_isa.sh counts it as an ifma TU.
//---------------------------------------------------------------------------

#define KERN_NS ifma
#define KERN_AVX512 1
#define KERN_IFMA 1
#include "kernels/impl.h"

namespace kern {
namespace ifma {

extern constinit const BlockSet blocks_u32;
constinit const BlockSet blocks_u32 = make_block_set<MacU32<RedSplit52>>(MacArith::U32, "U32 + Split52", 63);

}  // namespace ifma
}  // namespace kern

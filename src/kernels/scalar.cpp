//---------------------------------------------------------------------------
//   R4-2: the portable kernels (kern::scalar)
//
//   Compiled without AVX-512 (-mno-avx512f, no -march; see CMakeLists.txt) and
//   without LTO: the path of CPUs without AVX-512 and the reference of the
//   vector kernels. In S3a it holds the scalar reduction of a 64-bit sum (the
//   arithmetic of helper::LazyReducer); the scalar back end runs HEXL's NTT and
//   helper.h's MAC until the blocked MAC of S3b brings its own loops.
//   Exports one table (include/kernels/abi.h) and nothing else.
//---------------------------------------------------------------------------

#define KERN_NS scalar
#define KERN_AVX512 0
#define KERN_IFMA 0
#include "kernels/impl.h"

namespace kern {
namespace scalar {
namespace {

const Table kTable = {
    "scalar",
    nullptr, nullptr,                   // U32 NTT: not in this TU
    nullptr, nullptr,                   // IFMA52 NTT: not in this TU
    nullptr,                            // Split52
    nullptr,                            // DoubleMullo
    &red_row_scalar<RedScalar>,         // scalar reduction
    nullptr,                            // S3b: block kernels
};

}  // namespace

const Table* table() { return &kTable; }

}  // namespace scalar
}  // namespace kern

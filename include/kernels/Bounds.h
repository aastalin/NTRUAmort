#ifndef KERNELS_BOUNDS_H_
#define KERNELS_BOUNDS_H_

//---------------------------------------------------------------------------
//   R4-2: the exactness bounds of the kernels and of the reference path
//
//   Every inequality of design_kernels 4.2, 4.3, 5.2 and 7 (and design_presets
//   3.5, critique_correctness F12(d)) as an exact integer test (unsigned
//   __int128: no rounding, no overflow for Q < 2^62). One source for the plan
//   (include/kernels/Kernels.h), the NTT engine and the tests, which evaluate
//   each test at its boundary. Dependency-free, so that any header can use it.
//
//   Units: Q is the accumulator modulus; "A" is the bound of an operand row in
//   units of Q (1 for canonical rows, 2 for TWO_Q rows, 21 for RAW forward
//   outputs); beta is the quotient width of an NTT engine's Shoup and Barrett
//   steps (52 for IFMA52, 32 for U32).
//---------------------------------------------------------------------------

#include <cstdint>

namespace kern {
namespace bounds {

using u128 = unsigned __int128;

constexpr u128 pow2(unsigned e) { return u128(1) << e; }

// ---- the NTT engine for N = 1024 (10 stages; design_kernels 4.2, 4.3)

constexpr unsigned kStages = 10;

// Forward (Cooley-Tukey, no per-stage correction): with canonical input the values after stage s
// are below (1 + 2s) Q, so the multiplicand of stage s (1-based) is below (2s - 1) Q, at most
// 19 Q at the last stage, and the raw output is below 21 Q.
constexpr uint64_t kFwdMultBound = 19;   // units of Q
constexpr uint64_t kFwdRawBound  = 21;   // units of Q
constexpr uint64_t fwd_stage_bound(unsigned s) { return 1 + 2*uint64_t(s); }   // after stage s (s = 0: the input)
// every multiplicand of the forward transform is below 2^beta: 19 Q < 2^beta
constexpr bool fwd_mult_ok(uint64_t Q, unsigned beta) { return u128(kFwdMultBound)*Q < pow2(beta); }
// the final Barrett step of the CANON / TWO_Q outputs takes the raw output: 21 Q < 2^beta
constexpr bool fwd_final_ok(uint64_t Q, unsigned beta) { return u128(kFwdRawBound)*Q < pow2(beta); }
// the output bound of a forward output mode, in units of Q (0 = CANON, 1 = TWO_Q, 2 = RAW)
constexpr uint64_t fwd_mode_bound(int mode) { return mode==0 ? 1 : mode==1 ? 2 : kFwdRawBound; }

// Inverse (Gentleman-Sande): b_s bounds (in units of Q) the values entering stage s, c_s is the
// smallest power of two >= b_s. The butterfly forms X + Y < 2 b_s Q (sum path) and multiplies
// X - Y + c_s Q < 2 c_s Q (product path, reset to [0, 2Q)). A stage is exact iff both are below
// 2^beta (the sum path is the multiplicand of the last stage, and the input of a Barrett step
// where the planner reduces it).
constexpr uint64_t pow2_ceil(uint64_t b) { uint64_t c = 1; while( c<b ) c <<= 1; return c; }
constexpr bool inv_stage_ok(uint64_t Q, uint64_t b, unsigned beta) {
    return u128(2)*pow2_ceil(b)*Q < pow2(beta) && u128(2)*b*Q < pow2(beta);
}

// ---- the multiply-accumulate (design_kernels 5.2; the blocks of the MAC, R4-2b)

// IFMA52 products (vpmadd52luq keeps the low 52 bits): an operand below A Q times a canonical
// key word: A Q Q < 2^52 (canonical operands: Q < 2^26)
constexpr bool mac_ifma52_ok(uint64_t Q, uint64_t A) { return u128(A)*Q*Q < pow2(52); }
// U32 products (vpmuludq, as helper::mul_u32): both operands below 2^32: A Q <= 2^32
constexpr bool mac_u32_operands_ok(uint64_t Q, uint64_t A) { return u128(A)*Q <= pow2(32); }
// one output: `terms` products of an operand below A Q and a key word below Q, plus one reduced
// residue (a carry or an addend), below the reducers' input bound 2^62
constexpr bool sum_ok(uint64_t terms, uint64_t Q, uint64_t A = 1) {
    return u128(terms)*(u128(A)*Q - 1)*(Q - 1) + Q < pow2(62);
}
// the most such terms before a reduction is due (0 if not even one fits)
constexpr uint64_t max_sum_terms(uint64_t Q, uint64_t A = 1) {
    return (u128(A)*Q - 1)*(Q - 1)==0 ? ~uint64_t(0)
         : uint64_t((pow2(62) - 1 - Q) / ((u128(A)*Q - 1)*(Q - 1)));
}
// derived K_0 in a block (design_kernels 5.2): KC = (K-1) D A Q^2 is a multiple of Q above the
// subtrahends; an output then stays below Q + 2 KC
constexpr u128 derived_kc(uint64_t K, uint64_t D, uint64_t Q, uint64_t A = 1) { return u128(K - 1)*D*A*Q*Q; }
constexpr bool derived_kc_ok(uint64_t K, uint64_t D, uint64_t Q, uint64_t A = 1) {
    return Q + 2*derived_kc(K, D, Q, A) < pow2(62);
}

// ---- the blocks of the MAC (R4-2b; design_kernels 5.2, 7; critique_correctness F6, F12(f))
//
// The operand rows of a block: row 0 the source itself (canonical, at most Q - 1), rows 1..D-1 its digit
// rows below A Q (at most A Q - 1; A = 1 CANON, 2 TWO_Q, 21 the engines' RAW output, 4 HEXL's lazy
// output); keys, monomials and the sign step's rows are canonical. A sum is reduced by the MAC's
// reduction, whose input bound is 2^sum_bits (Split52: 63; DoubleMullo, the scalar reduction: 62); the
// head and tail rows of split pieces are added by p2_fixup with helper::LazyReducer: below 2^62.
// R4-3b: an approximate gadget (APPROX_ACC, Stack A; exact = false below) has no source row: all D
// operand rows of a source are digit rows below A Q, so its D products sum to D (A Q - 1)(Q - 1); the
// products' bound A Q^2 < 2^52 (IFMA52) and A Q <= 2^32 (U32, scalar) is the same; no derived K_0.

// one product of a row below A Q and a canonical word: (A Q - 1)(Q - 1)
constexpr u128 block_prod(uint64_t Q, uint64_t A) { return (u128(A)*Q - 1)*(Q - 1); }
// the D products of one source: row 0 canonical, D - 1 digit rows below A Q (exact gadget), or D digit
// rows below A Q (approximate gadget)
constexpr u128 block_src(uint64_t Q, uint64_t D, uint64_t A, bool exact = true) {
    return exact ? block_prod(Q, 1) + u128(D - 1)*block_prod(Q, A) : u128(D)*block_prod(Q, A);
}
// the multiply: IFMA52 keeps the low 52 bits of a product: exact when A Q^2 < 2^52 for every operand
// row (mac_ifma52_ok above; the source row, the monomials and the extra product: Q^2 < 2^52); U32 and the
// scalar products take the low 32 bits of each operand: A Q <= 2^32 (mac_u32_operands_ok above)
// scatter, stored K_0: an output sums the D products of K sources (the carry, head and tail rows hold
// partial sums of one output); K = 4 or 8
constexpr u128 scatter_sum(uint64_t K, uint64_t Q, uint64_t D, uint64_t A, bool exact = true) { return u128(K)*block_src(Q, D, A, exact); }
// scatter, derived K_0: kc must be a multiple of Q at or above the K - 1 subtrahends (derived_kc above
// gives (K-1) D A Q^2); p_0 <= Q - 1 + kc - 0, and an output sums p_0 of one source and the products of
// K - 1 others (one-hot or merged keys: the same bound)
constexpr bool derived_kc_covers(uint64_t K, uint64_t Q, uint64_t D, uint64_t A, u128 kc) {
    return Q>0 && kc % Q==0 && kc>=u128(K - 1)*block_src(Q, D, A);
}
constexpr u128 scatter_derived_sum(uint64_t K, uint64_t Q, uint64_t D, uint64_t A, u128 kc) {
    return u128(Q - 1) + kc + u128(K - 1)*block_src(Q, D, A);
}
// split (layer 0, K = 2U keys): each P_v sums one source's D products before its reduction; an output sums
// U pairs of products of canonical values (K products); the derived P_0 = c + (K-1) Q - sum P_v < K Q
constexpr u128 split_out_sum(uint64_t K, uint64_t Q) { return u128(K)*(Q - 1)*(Q - 1); }
constexpr u128 split_sum(uint64_t K, uint64_t Q, uint64_t D, uint64_t A, bool exact = true) {
    const u128 p = block_src(Q, D, A, exact), o = split_out_sum(K, Q);
    return p>o ? p : o;
}
// single (K = 1): the D products and the extra term: an addend (at most Q - 1) or a product of two
// canonical values (the sign step's ACC NTT(X^a)); extra: 0 none, 1 addend, 2 product
constexpr u128 single_sum(uint64_t Q, uint64_t D, uint64_t A, int extra, bool exact = true) {
    return block_src(Q, D, A, exact) + (extra==1 ? u128(Q - 1) : extra==2 ? u128(Q - 1)*(Q - 1) : u128(0));
}
// a sum below the reduction's input bound 2^bits
constexpr bool below_bits(u128 x, unsigned bits) { return x<pow2(bits); }

// ---- the reference path (helper.h, src/P2.cpp; design_presets 3.5 items 1-4, critique F12(c, d))
//
// helper::LazyReducer::reduce takes x < 2^62. A running sum that starts from a reduced value (an
// addend, a carry, a row reduced in place: below Q) and adds `terms` products of canonical residues
// stays at or below Q - 1 + terms (Q-1)^2: hence the "+ Q" of the sums below. Below Q = 2^26 every
// condition holds for every gadget (L <= 15), so the code paths of 40678cc run unchanged.

// inner_product_lazy: L products of canonical residues plus an addend below Q, reduced once (the
// template kernels); otherwise the chunked loop reduces the running sum every max_sum_terms(Q)
// products (above, A = 1: floor((2^62 - 1 - Q) / (Q-1)^2), at least 1 for every Q < 2^31)
constexpr bool ip_lazy_ok(uint64_t L, uint64_t Q) { return u128(L)*(Q - 1)*(Q - 1) + Q < pow2(62); }
// p2_layer2, stored K_0: the sources whose L products may enter an output before it must be
// reduced, the reduced residue counted as one term (critique_correctness F12(d)); 0 if not even
// one source fits (L (Q-1)^2 + Q >= 2^62). Below K (the contributions of one output) the rows
// are reduced in place every src_per_reduce contributions.
constexpr uint64_t src_per_reduce(uint64_t L, uint64_t Q) {
    return uint64_t((pow2(62) - 1 - Q) / (u128(L)*(Q - 1)*(Q - 1)));
}
// derived K_0 without reductions (src/P2.cpp derive_p0_unreduced): P_0 = c + K3 - P_1 - P_2 - P_3
// with K3 = 3 L Q^2 (a multiple of Q above P_1 + P_2 + P_3) is below Q + 3 L Q^2, and an output
// sums P_0 of one source and P_1, P_2, P_3 (or wrapped products) of three others: at most
// Q - 1 + 3 L Q^2 + 3 L (Q-1)^2. (design_presets 3.5 writes 6 L (Q-1)^2 + Q, which leaves out
// the 3 L (2Q - 1) by which K3 exceeds 3 L (Q-1)^2.) Otherwise the reduced derivation runs.
constexpr u128 derived_k3(uint64_t L, uint64_t Q) { return u128(3)*L*Q*Q; }
constexpr bool derived_k0_unreduced_ok(uint64_t L, uint64_t Q) {
    return derived_k3(L, Q) + u128(3)*L*(Q - 1)*(Q - 1) + Q < pow2(62);
}
// P2 layer 0 (p2_first_piece): an output sums K products of reduced values (K/2 offsets, two
// monomial products each), its first contribution assigned: K (Q-1)^2 < 2^62 (fails from 2^30)
constexpr bool layer0_ok(uint64_t K, uint64_t Q) { return u128(K)*(Q - 1)*(Q - 1) < pow2(62); }
// the P0 sign step (sign_rotate_rows): ACC (NTT(X^-a) + Q - NTT(X^a)) multiplies a residue by a
// value below 2Q before one reduction: (Q-1)(2Q-1) < 2^62 (fails from about 2^30.5)
constexpr bool sign_step_ok(uint64_t Q) { return u128(Q - 1)*(u128(2)*Q - 1) < pow2(62); }

// ---- reductions of a 64-bit sum to [0, Q) (design_kernels 5.2)

// helper::LazyReducer (and the scalar kernels): x < 2^62, 2^11 < Q < 2^31 (the operands of
// helper::mul_u32 are then below 2^32, the sign step's value below 2Q too)
constexpr bool lazy_reducer_ok(uint64_t Q) { return Q>(uint64_t(1) << 11) && Q<(uint64_t(1) << 31); }
// Split52 (IFMA): x < 2^63; x = hi 2^51 + lo, lo + hi (2^51 mod Q) < 2^51 + 2^12 Q < 2^52 needs Q < 2^39
constexpr bool split52_ok(uint64_t Q) { return Q>1 && Q<(uint64_t(1) << 39); }
// DoubleMullo (AVX512DQ): x < 2^62; the quotient estimate RZ(RZ(x) RZ(1/Q)) is off by less than
// 3 2^-52 x / Q < 3 2^10 / Q, below 1 for Q > 3 2^10; vpmullq and the double need Q < 2^31
constexpr bool doublemullo_ok(uint64_t Q) { return Q>3*(uint64_t(1) << 10) && Q<(uint64_t(1) << 31); }

}  // namespace bounds
}  // namespace kern

#endif

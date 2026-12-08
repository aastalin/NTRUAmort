#ifndef HELPER_H_
#define HELPER_H_

#include <algorithm>
#include <bit>
#include <cstring>
#include <initializer_list>
#include <string>
#include <string_view>
#include "Util.h"
#include "kernels/Bounds.h"


namespace helper{


//---------------------------
//   Rotate
//---------------------------

inline void automorphism(Poly& res, const Poly& src, int64_t k) {
    assert(k==-1);
    const size_t len = src.size();
    const uint64_t mod = src.mod();

    uint64_t* out = res.data();
    const uint64_t* in = src.data();
    out[0] = in[0];
    for( size_t i=1; i<len; i++ ) {
        out[len-i] = (in[i]==0) ? 0 : (mod-in[i]);
    }
}

inline Poly automorphism(const Poly& src, int64_t k) {
    Poly res(src.size(), src.mod());
    automorphism(res, src, k);
    return res;
}

inline uint64_t rotated_coeff(const Poly& src, size_t r, size_t i) {
    const uint64_t* in = src.data();
    if( i<r ) {
        uint64_t v = in[src.size()-r+i];
        return v ? (src.mod()-v) : 0;
    } else return in[i-r];
}

inline void rotate(Poly& res, const Poly& src, int64_t r) {
    const size_t len = src.size();
    const uint64_t mod = src.mod();

    const int64_t period = static_cast<int64_t>(2 * N);
    r = r % period;
    if( r<0  ) r  += period;
    if( r==0 ) { res = src; return; }

    const uint64_t* src_ptr = src.data();
    uint64_t* dst_ptr = res.data();

    if( r<(int64_t)len ) {
        const size_t neg_count = (size_t)r;
        const uint64_t* neg_src = src_ptr+len-r;
        for( size_t i=0; i<neg_count; i++ ) {
            uint64_t val = neg_src[i];
            dst_ptr[i] = (mod-val) & -(uint64_t)(val!=0);
        }
        std::memcpy(dst_ptr+r, src_ptr, (len-r)*sizeof(uint64_t));
    } else {
        size_t k = (size_t)r -len;
        std::memcpy(dst_ptr, src_ptr+len-k, k*sizeof(uint64_t));
        const uint64_t* neg_src = src_ptr;
        for( size_t i=0; i <len-k; i++ ) {
            uint64_t val = neg_src[i];
            dst_ptr[k+i] = (mod-val) & -(uint64_t)(val!=0);
        }
    }
}

inline Poly rotate(const Poly& src, int64_t r) {
    Poly res(src.size(), src.mod());
    rotate(res, src, r);
    return res;
}


//---------------------------
//   P0-B: lazily reduced inner products
//---------------------------

// Residues below 2^25 multiply to less than 2^50, so thousands of products fit in a 64-bit
// accumulator. Inner products are accumulated unreduced and reduced once at the end.
struct LazyReducer {
    uint64_t mod = 0;
    double   inv = 0.0;

    LazyReducer() = default;
    explicit LazyReducer(uint64_t m) : mod(m), inv(1.0/static_cast<double>(m)) {
        if( m<=(1ULL<<11) || m>=(1ULL<<31) ) throw std::runtime_error("LazyReducer: modulus must be in (2^11, 2^31)");
    }

    // largest number of products of residues that may be summed before reduce()
    uint64_t max_terms() const { return ((1ULL<<62)-1) / ((mod-1)*(mod-1)); }

    // x mod `mod` for x < 2^62: the double quotient estimate is off by at most one
    inline uint64_t reduce(uint64_t x) const {
        const uint64_t qe = static_cast<uint64_t>(static_cast<double>(x)*inv);
        int64_t r = static_cast<int64_t>(x - qe*mod);
        r += static_cast<int64_t>(mod) & -static_cast<int64_t>(r<0);
        r -= static_cast<int64_t>(mod) & -static_cast<int64_t>(r>=static_cast<int64_t>(mod));
        return static_cast<uint64_t>(r);
    }
};

constexpr size_t kMaxTerms = 16;   // terms of one inner product (digits + extra product)

inline uint64_t mul_u32(uint64_t a, uint64_t b) {
    return static_cast<uint64_t>(static_cast<uint32_t>(a)) * static_cast<uint32_t>(b);
}

template <size_t L, bool ADD>
inline void inner_product_kernel(uint64_t* out, const uint64_t* const* a, const uint64_t* const* b,
                                 const uint64_t* add, size_t len, const LazyReducer red)
{
    const uint64_t* A[L];
    const uint64_t* B[L];
    for( size_t j=0; j<L; j++ ) { A[j] = a[j]; B[j] = b[j]; }
    // out may be the same array as an input (same index only): no loop-carried dependence
#pragma GCC ivdep
    for( size_t k=0; k<len; k++ ) {
        uint64_t s = ADD ? add[k] : 0;
        for( size_t j=0; j<L; j++ ) s += mul_u32(A[j][k], B[j][k]);
        out[k] = red.reduce(s);
    }
}

// R4-2 (design_presets 3.5 item 1): how inner_product_lazy sums L products at modulus `mod`:
// 0 = one reduction at the end (L (mod-1)^2 + mod < 2^62; every mod < 2^26 with L <= 15), else the
// chunk of the chunked loop: the products per reduction of the running sum, floor((2^62 - 1 - mod) /
// (mod-1)^2), at least 1 for every modulus LazyReducer takes
inline uint64_t ip_lazy_chunk(size_t L, uint64_t mod) {
    return kern::bounds::ip_lazy_ok(L, mod) ? 0 : kern::bounds::max_sum_terms(mod);
}

// The chunked loop of inner_product_lazy, slot by slot: the running sum (the addend, or the reduced
// sum of the chunks before, below mod, plus at most `per` products) stays below 2^62. out[k] is
// stored only after every term of slot k has been read, so out may alias any operand row or add
// (same index), as in the template kernels: the P0 sign step passes out = a[L-1] (its extra product
// ACC NTT(X^a)), which a later chunk reads.
inline void inner_product_chunked(uint64_t* out, const uint64_t* const* a, const uint64_t* const* b, size_t L,
                                  const uint64_t* add, size_t len, const LazyReducer& red, uint64_t per)
{
    if( per==0 ) throw std::runtime_error("inner_product_lazy: (Q-1)^2 + Q < 2^62 fails: not even one product fits");
    const size_t c = static_cast<size_t>(std::min<uint64_t>(L, per));   // products per chunk
    for( size_t k=0; k<len; k++ ) {
        uint64_t s = add ? add[k] : 0;
        for( size_t j0=0; j0<L; j0+=c ) {
            if( j0 ) s = red.reduce(s);
            const size_t j1 = std::min(L, j0 + c);
            for( size_t j=j0; j<j1; j++ ) s += mul_u32(a[j][k], b[j][k]);
        }
        out[k] = red.reduce(s);
    }
}

// out[k] = (sum_{j<L} a[j][k]*b[j][k] + add[k]) mod red.mod.
// Inputs are canonical residues (< mod < 2^31); `add` may be null; `out` may alias any a[j] or add
// (same index: every term of a slot is read before the slot is stored).
// R4-2: while L (mod-1)^2 + mod < 2^62 (always below 2^26) the sum is reduced once, by the template
// kernels as before; otherwise every ip_lazy_chunk(L, mod) products (the chunked loop).
inline void inner_product_lazy(uint64_t* out, const uint64_t* const* a, const uint64_t* const* b,
                               size_t L, const uint64_t* add, size_t len, const LazyReducer& red)
{
    if( !kern::bounds::ip_lazy_ok(L, red.mod) ) {
        inner_product_chunked(out, a, b, L, add, len, red, kern::bounds::max_sum_terms(red.mod));
        return;
    }
#define IP_CASE(l) case l: \
        if( add ) inner_product_kernel<l, true >(out, a, b, add, len, red); \
        else      inner_product_kernel<l, false>(out, a, b, add, len, red); \
        return;
    switch( L ) {
        IP_CASE(1) IP_CASE(2) IP_CASE(3) IP_CASE(4) IP_CASE(5)
        IP_CASE(6) IP_CASE(7) IP_CASE(8) IP_CASE(9) IP_CASE(10)
        default: break;
    }
#undef IP_CASE
    for( size_t k=0; k<len; k++ ) {
        uint64_t s = add ? add[k] : 0;
        for( size_t j=0; j<L; j++ ) s += mul_u32(a[j][k], b[j][k]);
        out[k] = red.reduce(s);
    }
}


// P2: acc[k] = (assign ? 0 : acc[k]) + sum_{j<L} a[j][k]*b[j][k], left unreduced.
// The caller keeps the running sum below 2^62 and reduces it with reduce_row().
template <size_t L, bool ASSIGN>
inline void inner_product_accum_kernel(uint64_t* acc, const uint64_t* const* a, const uint64_t* const* b, size_t len)
{
    const uint64_t* A[L];
    const uint64_t* B[L];
    for( size_t j=0; j<L; j++ ) { A[j] = a[j]; B[j] = b[j]; }
#pragma GCC ivdep
    for( size_t k=0; k<len; k++ ) {
        uint64_t s = ASSIGN ? 0 : acc[k];
        for( size_t j=0; j<L; j++ ) s += mul_u32(A[j][k], B[j][k]);
        acc[k] = s;
    }
}

inline void inner_product_accum(uint64_t* acc, const uint64_t* const* a, const uint64_t* const* b,
                                size_t L, size_t len, bool assign)
{
#define IPA_CASE(l) case l: \
        if( assign ) inner_product_accum_kernel<l, true >(acc, a, b, len); \
        else         inner_product_accum_kernel<l, false>(acc, a, b, len); \
        return;
    switch( L ) {
        IPA_CASE(1) IPA_CASE(2) IPA_CASE(3) IPA_CASE(4) IPA_CASE(5)
        IPA_CASE(6) IPA_CASE(7) IPA_CASE(8)
        default: break;
    }
#undef IPA_CASE
    for( size_t k=0; k<len; k++ ) {
        uint64_t s = assign ? 0 : acc[k];
        for( size_t j=0; j<L; j++ ) s += mul_u32(a[j][k], b[j][k]);
        acc[k] = s;
    }
}

// P2 (K_0 derived): acc[k] = (assign ? 0 : acc[k]) + v[k], unreduced
inline void accumulate_row(uint64_t* acc, const uint64_t* v, size_t len, bool assign) {
    if( assign ) { for( size_t k=0; k<len; k++ ) acc[k] = v[k]; }
    else         { for( size_t k=0; k<len; k++ ) acc[k] += v[k]; }
}

inline void reduce_row(uint64_t* out, const uint64_t* acc, size_t len, const LazyReducer& red) {
    for( size_t k=0; k<len; k++ ) out[k] = red.reduce(acc[k]);
}


//---------------------------
//   Gadget
//---------------------------

// R4-0: every gadget carries its kind, and each consumer checks it.
//   EXACT       sum_j g_j d_j = x exactly. Built by init_gadget(B, mod, 0) and init_gadget_widths().
//               Accepted everywhere; the only kind fold_key() accepts.
//   APPROX_KS   the external key switch's gadget: drop > 0 low bits dropped, rounded half up,
//               uniform base. Built by init_gadget(B, mod, drop > 0). Only gadget_decomposition().
//   APPROX_ACC  R4-3 (Stack A): an approximate accumulator gadget. The lowest W = drop bits are rounded
//               away with mean-zero rounding (ties to even) and only the L kept digits are stored and
//               multiplied: x = sum_j g_j d_j + eps (mod Q), |eps| <= 2^(W-1). Built by
//               init_gadget_widths(widths, mod, W > 0) and gadget_tag('A', L, mod). Refused by fold_key()
//               and gadget_decomposition(); decomposed by gadget_decompose_raw() with j0 = 0 (every kept
//               digit is forward-transformed: L transforms per source, like the exact L+1-digit gadget).
// Default member initialisers: a default-constructed gadget is empty (L = 0), never garbage.
struct Gadget {
    enum Kind : uint8_t { EXACT = 0, APPROX_KS = 1, APPROX_ACC = 2 };
    std::vector<uint64_t> mat;
    uint64_t base = 0;
    size_t L = 0;
    uint64_t logb = 0;
    uint64_t mask = 0;
    uint64_t thres = 0;
    uint64_t offmod = 0;
    uint64_t drop = 0;
    std::vector<uint32_t> width;   // bits of digit j (low to high)
    // bit position of digit j, per kind: EXACT and APPROX_ACC: the absolute position (mat[j] = 2^shift[j];
    // APPROX_ACC: shift[0] = drop); APPROX_KS: the position above the dropped bits (mat[j] = 2^(drop + shift[j]))
    std::vector<uint32_t> shift;
    Kind kind = EXACT;

    size_t rows() const { return L; }                          // operand rows of one MAC
    size_t j0()   const { return kind==APPROX_ACC ? 0 : 1; }   // first digit that is forward-transformed
    size_t fwd()  const { return L>j0() ? L-j0() : 0; }        // forward NTTs per decomposed source
};

inline Gadget init_gadget(uint64_t base, uint64_t mod, uint64_t drop) {
    if( base<2 || (base&(base-1))!= 0 ) throw std::runtime_error("base must be a power of two");

    const uint64_t logb = std::countr_zero(base);
    const uint64_t bits = std::bit_width(mod-1);
    if( drop>=bits ) throw std::runtime_error("drop must be smaller than log2(mod)");

    size_t l = static_cast<size_t>((bits-drop+logb-1) / logb);
    if( l>32 ) throw std::runtime_error("too many gadget digits (gadget_decomposition handles at most 32)");
    std::vector<uint64_t> matrix(l);

    uint64_t val = 1ULL << drop;
    for( size_t i=0; i<l; i++ ) {
        matrix[i] = val;
        val *= base;
    }

    const uint64_t mask  = base - 1;
    const uint64_t thres = base >> 1;

    uint64_t offset = 0;
    uint64_t term   = thres << drop;
    for( size_t i=0; i<l; i++ ) {
        offset += term;
        term <<= logb;
    }
    const uint64_t  offmod  = offset % mod;

    std::vector<uint32_t> width(l, static_cast<uint32_t>(logb));
    std::vector<uint32_t> shift(l);
    for( size_t i=0; i<l; i++ ) shift[i] = static_cast<uint32_t>(i*logb);

    return {matrix, base, l, logb, mask, thres, offmod, drop, width, shift, drop ? Gadget::APPROX_KS : Gadget::EXACT};
}

// R4-3: "{~W|w0,w1,...}", the name of an approximate accumulator gadget in error messages (gadget_str's format)
inline std::string approx_acc_str(uint64_t drop, const std::vector<uint32_t>& widths) {
    std::string s = "{~" + std::to_string(drop) + "|";
    for( size_t j=0; j<widths.size(); j++ ) s += (j ? "," : "") + std::to_string(widths[j]);
    return s + "}";
}

// R4-3 (Stack A): the APPROX_ACC gadget of init_gadget_widths(widths, mod, drop = W > 0) (design_stacka 2.1): the
// lowest W bits are dropped, the kept digits `widths` (low to high) sit above them: shift[j] = W + sum_{i<j} w_i,
// mat[j] = 2^shift[j], offmod = (2^(W-1) + sum_j 2^(w_j-1) 2^shift[j]) mod `mod` (2^(W-1) rounds to the nearest
// multiple of 2^W), drop = W, base = logb = mask = thres = 0 (no uniform-base path can take it).
inline Gadget init_gadget_approx_acc(const std::vector<uint32_t>& widths, uint64_t mod, uint32_t drop) {
    const std::string at = "init_gadget_widths: APPROX_ACC gadget " + approx_acc_str(drop, widths) + " at Q = "
                         + std::to_string(mod) + ": ";
    const uint64_t bits = std::bit_width(mod-1);
    if( widths.empty() ) throw std::runtime_error(at + "no kept digit (an approximate gadget keeps at least one digit)");
    // W >= bit_width(mod-1) would drop every bit: |eps| <= 2^(W-1) >= Q/2, no decomposition at all
    if( drop<1 || drop>=bits ) {
        throw std::runtime_error(at + "the dropped bits W = " + std::to_string(drop) + " must be in 1.." + std::to_string(bits-1)
                                 + " (bit_width(Q-1) - 1: W >= bit_width(Q-1) would drop every bit)");
    }
    uint64_t total = drop;
    for( auto w : widths ) {
        if( w<1 || w>30 ) throw std::runtime_error(at + "gadget digit width must be in [1,30] (got " + std::to_string(w) + ")");
        total += w;
    }
    // the inner-product kernels hold the digits plus one extra term in arrays of kMaxTerms
    if( widths.size()>kMaxTerms-1 ) {
        throw std::runtime_error(at + "too many gadget digits (at most " + std::to_string(kMaxTerms-1) + " kept digits)");
    }
    if( total<bits ) {
        throw std::runtime_error(at + "the dropped and kept bits W + sum w = " + std::to_string(total)
                                 + " must cover log2(mod) = bit_width(Q-1) = " + std::to_string(bits));
    }
    if( total>62 ) throw std::runtime_error(at + "gadget widths too large (W + sum w = " + std::to_string(total) + " > 62)");

    const size_t L = widths.size();
    std::vector<uint64_t> matrix(L);
    std::vector<uint32_t> shift(L);
    uint64_t s = drop, offset = uint64_t(1) << (drop-1);   // W + sum w <= 62: no term or sum overflows
    for( size_t j=0; j<L; j++ ) {
        shift[j]  = static_cast<uint32_t>(s);
        matrix[j] = uint64_t(1) << s;
        offset   += (uint64_t(1) << (widths[j]-1)) << s;
        s += widths[j];
    }
    return {matrix, 0, L, 0, 0, 0, offset % mod, drop, widths, shift, Gadget::APPROX_ACC};
}

// P1: exact gadget with per-digit widths (low to high), e.g. {7,6,6,6} for Q < 2^25.
// g_j = 2^{w_0+...+w_{j-1}}; digits are balanced, d_j in [-2^{w_j-1}, 2^{w_j-1}).
// R4-3: drop = 0 is that exact gadget (the code below, unchanged). drop = W > 0 builds the APPROX_ACC gadget
// that drops W bits and keeps the digits `widths` (init_gadget_approx_acc above; its checks: 1 <= W <=
// bit_width(mod-1) - 1, every w in 1..30, at most kMaxTerms - 1 kept digits, W + sum w >= bit_width(mod-1) and
// <= 62; each error names the gadget).
inline Gadget init_gadget_widths(const std::vector<uint32_t>& widths, uint64_t mod, uint32_t drop = 0) {
    if( drop ) return init_gadget_approx_acc(widths, mod, drop);
    if( widths.empty() ) throw std::runtime_error("gadget widths must not be empty");
    const uint64_t bits = std::bit_width(mod-1);
    uint64_t total = 0;
    for( auto w : widths ) {
        if( w<1 || w>30 ) throw std::runtime_error("gadget digit width must be in [1,30]");
        total += w;
    }
    if( total<bits ) throw std::runtime_error("gadget widths must cover log2(mod) (exact gadget)");
    if( total>62 )   throw std::runtime_error("gadget widths too large");
    // the inner-product kernels hold the digits plus one extra term in arrays of kMaxTerms
    if( widths.size()>kMaxTerms-1 ) throw std::runtime_error("too many gadget digits (at most 15)");

    const size_t L = widths.size();
    std::vector<uint64_t> matrix(L);
    std::vector<uint32_t> shift(L);
    uint64_t s = 0, offset = 0;
    for( size_t j=0; j<L; j++ ) {
        shift[j]  = static_cast<uint32_t>(s);
        matrix[j] = uint64_t(1) << s;
        offset   += (uint64_t(1) << (widths[j]-1)) << s;
        s += widths[j];
    }
    const bool uniform = std::all_of(widths.begin(), widths.end(), [&](uint32_t w) { return w==widths[0]; });
    const uint64_t logb = uniform ? widths[0] : 0;
    const uint64_t base = uniform ? (uint64_t(1) << logb) : 0;
    return {matrix, base, L, logb, uniform ? base-1 : 0, uniform ? base>>1 : 0, offset % mod, 0, widths, shift, Gadget::EXACT};
}

// R4-3: L digits covering bit_width(mod-1) bits as equal as possible, wider digits first (low to high); the twin
// of noise_model.balanced_widths (Q = 25,417,729, L = 4: 7,6,6,6). Throws for L < 1 or a width below 1.
inline std::vector<uint32_t> balanced_widths(uint64_t mod, size_t L) {
    const uint64_t bits = std::bit_width(mod-1);
    if( L<1 ) throw std::runtime_error("balanced_widths: the number of digits must be >= 1 (got " + std::to_string(L) + ")");
    const uint64_t w = bits / L, r = bits % L;
    if( w<1 ) {
        throw std::runtime_error("balanced_widths: cannot split " + std::to_string(bits) + " bits into " + std::to_string(L)
                                 + " digits");
    }
    std::vector<uint32_t> out(L, static_cast<uint32_t>(w));
    for( size_t j=0; j<r; j++ ) out[j] = static_cast<uint32_t>(w+1);
    return out;
}

// R4-3: the gadget of a schedule tag at modulus mod: 'E' -> E<L>, the balanced exact L-digit gadget; 'A' -> A<L>,
// the same with its lowest digit dropped (W = b[0], kept b[1..L-1] for b = balanced_widths(mod, L); L >= 2). Both
// cost L transforms per source; E<L> has L rows, A<L> L - 1. E.g. at Q = 25,417,729: E4 = {7,6,6,6}, A4 = {~7|6,6,6}.
inline Gadget gadget_tag(char kind, size_t L, uint64_t mod) {
    if( kind=='E' ) return init_gadget_widths(balanced_widths(mod, L), mod);
    if( kind=='A' ) {
        if( L<2 ) {
            throw std::runtime_error("gadget_tag: A" + std::to_string(L) + ": an approximate gadget needs L >= 2 (it drops "
                                     "the lowest of L balanced digits and keeps L - 1)");
        }
        const std::vector<uint32_t> b = balanced_widths(mod, L);
        return init_gadget_widths(std::vector<uint32_t>(b.begin()+1, b.end()), mod, b[0]);
    }
    throw std::runtime_error(std::string("gadget_tag: unknown gadget kind '") + kind + "' (E: exact, A: approximate)");
}

// R4-3: a message from its parts, appended one by one: GCC 13 under LTO (the sanitizer builds) reports a false
// -Wstringop-overflow for "literal" + std::string (an insert at position 0) where it inlines it (recheck A8)
inline std::string str_cat(std::initializer_list<std::string_view> parts) {
    size_t len = 0;
    for( std::string_view p : parts ) len += p.size();
    std::string s;
    s.reserve(len);
    for( std::string_view p : parts ) s.append(p.data(), p.size());
    return s;
}

// "{7,6,6,6}"; R4-3: an APPROX_ACC gadget prints its dropped bits first, "{~7|6,6,6}"
inline std::string gadget_str(const Gadget& g) {
    std::string s = g.kind==Gadget::APPROX_ACC ? "{~" + std::to_string(g.drop) + "|" : "{";
    for( size_t j=0; j<g.L && j<g.width.size(); j++ ) s += (j ? "," : "") + std::to_string(g.width[j]);
    return s + "}";
}

inline const char* gadget_kind_name(Gadget::Kind k) {
    switch( k ) {
        case Gadget::EXACT:      return "EXACT";
        case Gadget::APPROX_KS:  return "APPROX_KS";
        case Gadget::APPROX_ACC: return "APPROX_ACC";
    }
    return "unknown kind";
}

// for error messages, e.g. "APPROX_KS gadget {2,2,2,2,2,2,2} (drop 6)", "APPROX_ACC gadget {~7|6,6,6}" (gadget_str
// already shows an APPROX_ACC gadget's dropped bits)
inline std::string gadget_name(const Gadget& g) {
    std::string s = std::string(gadget_kind_name(g.kind)) + " gadget " + gadget_str(g);
    if( g.drop && g.kind!=Gadget::APPROX_ACC ) s += " (drop " + std::to_string(g.drop) + ")";
    return s;
}

inline void gadget_decomposition_check(const Gadget& g) {
    if( g.kind==Gadget::APPROX_ACC ) {
        throw std::runtime_error("gadget_decomposition: " + gadget_name(g) + ": the accumulator's approximate "
                                 "gadget rounds to mean zero; this decomposition rounds half up (external key switch)");
    }
    if( g.drop && !g.base ) throw std::runtime_error("approximate gadget must have a uniform base");
}

// R4-5: the digits of gadget_decomposition() into the rows out[0..g.L-1] (len words each) of the
// len residues mod `mod` in src_ptr; the external key switch decomposes into workspace rows. The
// caller checks the gadget first (gadget_decomposition_check), so this throws nothing.
inline void gadget_decomposition_rows(uint64_t* const* out, const uint64_t* src_ptr, size_t len, uint64_t mod, const Gadget& g)
{
    const size_t level = g.L;
    const uint64_t logb  = g.logb;
    const uint64_t mask  = g.mask;
    const uint64_t thres = g.thres;
    const uint64_t  offmod  = g.offmod;

    if( g.drop ) {
        const int64_t  smod = static_cast<int64_t>(mod);
        const uint64_t rnd  = uint64_t(1) << (g.drop-1);

        for( size_t j=0; j<len; j++ ) {
            uint64_t t = src_ptr[j] + g.offmod;
            t -= mod & -static_cast<uint64_t>(t>=mod);
            uint64_t y = (t+rnd) >> g.drop;

            for( size_t i=0; i<level; i++ ) {
                const int64_t d = static_cast<int64_t>(y&mask) - static_cast<int64_t>(thres);
                y >>= logb;
                out[i][j] = static_cast<uint64_t>(d + (smod&-static_cast<int64_t>(d<0)));
            }
        }
        return;
    }

    if( g.base ) {
        // uniform digit width: the original loop (kept as is, it is the reference path's speed)
        for( size_t j=0; j<len; j++ ) {
            uint64_t x = src_ptr[j];
            uint64_t temp = x + offmod;
            temp -= mod & -(static_cast<uint64_t>(temp>=mod));

            for( size_t i=0; i<level; i++ ) {
                uint64_t digit = temp & mask;
                temp >>= logb;
                uint64_t borrow = static_cast<uint64_t>(digit<thres);
                out[i][j] = digit - thres + (borrow*mod);
            }
        }
        return;
    }

    // mixed digit widths (P1 gadgets such as 7,6,6,6)
    for( size_t j=0; j<len; j++ ) {
        uint64_t x = src_ptr[j];
        uint64_t temp = x + offmod;
        temp -= mod & -(static_cast<uint64_t>(temp>=mod));

        for( size_t i=0; i<level; i++ ) {
            const uint64_t mask_i  = (uint64_t(1) << g.width[i]) - 1;
            const uint64_t thres_i = uint64_t(1) << (g.width[i]-1);
            uint64_t digit = (temp >> g.shift[i]) & mask_i;
            uint64_t borrow = static_cast<uint64_t>(digit<thres_i);
            out[i][j] = digit - thres_i + (borrow*mod);
        }
    }
}

inline void gadget_decomposition(std::vector<Poly>& vec, const Poly& src, const Gadget& g)
{
    gadget_decomposition_check(g);
    const size_t len = src.size();
    const uint64_t mod = src.mod();

    const size_t level = g.L;
    if( vec.size()!=level ) throw std::runtime_error("vec size mismatch");

    uint64_t* out[32];
    for( size_t i=0; i<level; i++ ) {
        if( vec[i].size()!=len ) throw std::runtime_error("output poly mismatch");
        out[i] = vec[i].data();
    }
    gadget_decomposition_rows(out, src.data(), len, mod, g);
}

// P3-A: non-adjacent form of the centred x in (-mod/2, mod/2): x = sum_l 2^l d_l with
// d_l in {-1, 0, 1}. vec.size() = bit_width(mod-1) digits always suffice. Unlike the balanced
// base-2 digits {-1, 0} (mean -1/2), NAF digits have mean 0 (NAF(-x) = -NAF(x)) and
// E[d^2] about 1/3, so a key switch with them has no key-dependent offset per coefficient.
inline void naf_decomposition(std::vector<Poly>& vec, const Poly& src)
{
    const size_t len = src.size();
    const uint64_t mod = src.mod();
    const size_t L = vec.size();
    if( L==0 || L>64 ) throw std::runtime_error("naf_decomposition: bad digit count");
    uint64_t* out[64];
    for( size_t l=0; l<L; l++ ) {
        if( vec[l].size()!=len ) throw std::runtime_error("naf_decomposition: output poly mismatch");
        out[l] = vec[l].data();
    }
    const uint64_t* in = src.data();
    for( size_t j=0; j<len; j++ ) {
        int64_t x = (in[j] > mod/2) ? static_cast<int64_t>(in[j]) - static_cast<int64_t>(mod) : static_cast<int64_t>(in[j]);
        for( size_t l=0; l<L; l++ ) {
            const int64_t d = (x & 1) ? 2 - (x & 3) : 0;   // x & 3 = x mod 4, also for negative x
            x = (x - d) / 2;
            out[l][j] = (d<0) ? mod-1 : static_cast<uint64_t>(d);
        }
        if( x!=0 ) throw std::runtime_error("naf_decomposition: too few digits");
    }
}

// P3-A: mean NAF weight sum_l d_l^2 of a uniform x mod `mod`, centred; weight(x) = popcount(x ^ 3x)
inline double naf_weight_mean(uint64_t mod)
{
    static std::vector<std::pair<uint64_t, double>> cache;
    for( const auto& c : cache ) if( c.first==mod ) return c.second;
    uint64_t total = 0;
    for( uint64_t x=1; x<=mod/2; x++ ) total += static_cast<uint64_t>(std::popcount(x ^ (3*x)));
    const double w = 2.0*static_cast<double>(total)/static_cast<double>(mod);   // x and -x, plus x = 0
    cache.emplace_back(mod, w);
    return w;
}

// R4-3: an APPROX_ACC gadget has the fields init_gadget_widths(widths, mod, W > 0) builds: drop = W >= 1, L >= 1
// kept digits of 1..30 bits, shift[0] = W and shift[j] = shift[j-1] + width[j-1], mat[j] = 2^shift[j], W + sum w <=
// 62, base = logb = mask = thres = 0. A gadget merely relabelled APPROX_ACC (drop 0) would decompose with W = 0:
// wrong digits and no error, so it is refused.
inline bool approx_acc_fields_ok(const Gadget& g)
{
    if( g.kind!=Gadget::APPROX_ACC || g.drop<1 || g.L<1 || g.L>kMaxTerms-1 || g.width.size()!=g.L || g.shift.size()!=g.L
        || g.mat.size()!=g.L || g.base!=0 || g.logb!=0 || g.mask!=0 || g.thres!=0 ) return false;
    uint64_t s = g.drop;
    for( size_t j=0; j<g.L; j++ ) {
        if( g.width[j]<1 || g.width[j]>30 || g.shift[j]!=s || s+g.width[j]>62 || g.mat[j]!=(uint64_t(1) << s) ) return false;
        s += g.width[j];
    }
    return true;
}

// the gadgets gadget_decompose_raw() refuses (R4-5: also checked once before a stage starts).
// R4-3: EXACT (drop 0) as before; APPROX_ACC accepted with the fields init_gadget_widths(widths, mod, W) builds
// (approx_acc_fields_ok); APPROX_KS refused. The kind and fields only: j0 is checked by gadget_decompose_raw().
inline void gadget_decompose_raw_check(const Gadget& g)
{
    if( g.kind==Gadget::APPROX_KS ) {
        throw std::runtime_error("gadget_decompose_raw: " + gadget_name(g) + " is the external key switch's "
                                 "approximate gadget (dropped bits, rounded half up): use gadget_decomposition()");
    }
    if( g.kind==Gadget::APPROX_ACC ) {
        if( !approx_acc_fields_ok(g) ) {
            throw std::runtime_error("gadget_decompose_raw: " + gadget_name(g) + ": not an approximate accumulator gadget as "
                                     "init_gadget_widths(widths, mod, W) builds it (W >= 1 dropped bits, shift[0] = W, base 0; "
                                     "a gadget relabelled APPROX_ACC with drop 0 would decompose with W = 0)");
        }
        return;
    }
    if( g.kind!=Gadget::EXACT || g.drop ) {
        throw std::runtime_error("gadget_decompose_raw: " + gadget_name(g) + ": only exact gadgets are decomposed here");
    }
}

// R4-3 (design_stacka 2.1): the L kept digits of an APPROX_ACC gadget (j0 = 0) written to out + j*len. t = (x +
// offmod) mod `mod`, whose offset holds 2^(W-1), so floor(t / 2^W) is x rounded to the nearest multiple of 2^W; a
// tie (t mod 2^W = 0: x exactly halfway) with floor(t / 2^W) odd steps down by 2^W, i.e. rounds half to even (E[eps]
// = 0; branch-free: compare, mask, subtract). The step clears bit W of t, so it never borrows past digit 0. Then
// digit j = ((t >> shift[j]) mod 2^w_j) - 2^(w_j-1) as for exact gadgets, stored as a residue mod `mod`; x = sum_j
// g_j d_j + eps (mod Q), eps in [-2^(W-1), 2^(W-1)]. `tmp` holds len words (it may be src).
inline void gadget_decompose_raw_approx_acc(uint64_t* out, const uint64_t* src, size_t len, uint64_t mod,
                                            const Gadget& g, uint64_t* tmp)
{
    const uint64_t offmod = g.offmod;
    const uint64_t W      = g.drop;
    const uint64_t low    = (uint64_t(1) << W) - 1;
    for( size_t k=0; k<len; k++ ) {
        uint64_t t = src[k] + offmod;
        t -= mod & -static_cast<uint64_t>(t>=mod);
        const uint64_t tie = static_cast<uint64_t>((t & low)==0) & (t >> W) & 1;
        tmp[k] = t - (tie << W);
    }
    for( size_t j=0; j<g.L; j++ ) {
        const uint64_t sh    = g.shift[j];
        const uint64_t mask  = (uint64_t(1) << g.width[j]) - 1;
        const uint64_t thres = uint64_t(1) << (g.width[j]-1);
        uint64_t* o = out + j*len;
        for( size_t k=0; k<len; k++ ) {
            const uint64_t digit = (tmp[k] >> sh) & mask;
            o[k] = digit - thres + (mod & -static_cast<uint64_t>(digit<thres));
        }
    }
}

// Digits j0..L-1 of an exact gadget (drop==0) written to out + (j-j0)*len, as values
// mod `mod`. Produces the same digits as gadget_decomposition(); `tmp` holds len words.
// Digit j0 is usually 1: the lowest digit is never needed in the NTT domain (P0-A).
// R4-3: an APPROX_ACC gadget takes j0 = 0 only (g.j0(): every kept digit is forward-transformed) and is decomposed
// by gadget_decompose_raw_approx_acc(); the exact loops below are unchanged.
inline void gadget_decompose_raw(uint64_t* out, const uint64_t* src, size_t len, uint64_t mod,
                                 const Gadget& g, size_t j0, uint64_t* tmp)
{
    gadget_decompose_raw_check(g);
    if( g.kind==Gadget::APPROX_ACC ) {
        if( j0!=0 ) {
            throw std::runtime_error("gadget_decompose_raw: " + gadget_name(g) + ": an approximate accumulator gadget "
                                     "decomposes from digit j0 = 0 (all its kept digits are forward-transformed), got j0 = "
                                     + std::to_string(j0));
        }
        gadget_decompose_raw_approx_acc(out, src, len, mod, g, tmp);
        return;
    }

    const uint64_t offmod = g.offmod;
    for( size_t k=0; k<len; k++ ) {
        uint64_t t = src[k] + offmod;
        tmp[k] = t - (mod & -static_cast<uint64_t>(t>=mod));
    }
    for( size_t j=j0; j<g.L; j++ ) {
        const uint64_t sh    = g.shift[j];
        const uint64_t mask  = (uint64_t(1) << g.width[j]) - 1;
        const uint64_t thres = uint64_t(1) << (g.width[j]-1);
        uint64_t* o = out + (j-j0)*len;
        for( size_t k=0; k<len; k++ ) {
            const uint64_t digit = (tmp[k] >> sh) & mask;
            o[k] = digit - thres + (mod & -static_cast<uint64_t>(digit<thres));
        }
    }
}


}


#endif

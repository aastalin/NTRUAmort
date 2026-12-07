#ifndef HELPER_H_
#define HELPER_H_

#include <algorithm>
#include <bit>
#include <cstring>
#include <string>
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
//   APPROX_ACC  an approximate accumulator gadget (mean-zero rounding; not built yet). Refused by
//               fold_key() and gadget_decomposition(). Its consumer is gadget_decompose_raw() with
//               j0 = 0, which refuses it too until the mean-zero rounding is implemented there.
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
    std::vector<uint32_t> shift;   // bit position of digit j above the dropped bits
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

// P1: exact gadget with per-digit widths (low to high), e.g. {7,6,6,6} for Q < 2^25.
// g_j = 2^{w_0+...+w_{j-1}}; digits are balanced, d_j in [-2^{w_j-1}, 2^{w_j-1}).
inline Gadget init_gadget_widths(const std::vector<uint32_t>& widths, uint64_t mod) {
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

inline std::string gadget_str(const Gadget& g) {
    if( g.L==0 ) return "{}";
    std::string s = "{";
    for( size_t j=0; j<g.L; j++ ) s += std::to_string(g.width[j]) + (j+1<g.L ? "," : "}");
    return s;
}

inline const char* gadget_kind_name(Gadget::Kind k) {
    switch( k ) {
        case Gadget::EXACT:      return "EXACT";
        case Gadget::APPROX_KS:  return "APPROX_KS";
        case Gadget::APPROX_ACC: return "APPROX_ACC";
    }
    return "unknown kind";
}

// for error messages, e.g. "APPROX_KS gadget {2,2,2,2,2,2,2} (drop 6)"
inline std::string gadget_name(const Gadget& g) {
    std::string s = std::string(gadget_kind_name(g.kind)) + " gadget " + gadget_str(g);
    if( g.drop ) s += " (drop " + std::to_string(g.drop) + ")";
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

// the gadgets gadget_decompose_raw() refuses (R4-5: also checked once before a stage starts)
inline void gadget_decompose_raw_check(const Gadget& g)
{
    if( g.kind==Gadget::APPROX_KS ) {
        throw std::runtime_error("gadget_decompose_raw: " + gadget_name(g) + " is the external key switch's "
                                 "approximate gadget (dropped bits, rounded half up): use gadget_decomposition()");
    }
    if( g.kind==Gadget::APPROX_ACC ) {
        throw std::runtime_error("gadget_decompose_raw: " + gadget_name(g) + ": the mean-zero rounding of approximate "
                                 "accumulator gadgets is not implemented yet; only exact gadgets are decomposed here");
    }
    if( g.kind!=Gadget::EXACT || g.drop ) {
        throw std::runtime_error("gadget_decompose_raw: " + gadget_name(g) + ": only exact gadgets are decomposed here");
    }
}

// Digits j0..L-1 of an exact gadget (drop==0) written to out + (j-j0)*len, as values
// mod `mod`. Produces the same digits as gadget_decomposition(); `tmp` holds len words.
// Digit j0 is usually 1: the lowest digit is never needed in the NTT domain (P0-A).
inline void gadget_decompose_raw(uint64_t* out, const uint64_t* src, size_t len, uint64_t mod,
                                 const Gadget& g, size_t j0, uint64_t* tmp)
{
    gadget_decompose_raw_check(g);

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

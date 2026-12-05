#ifndef HELPER_H_
#define HELPER_H_

#include <cstring>
#include "Util.h"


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
//   Gadget
//---------------------------

struct Gadget {
    std::vector<uint64_t> mat;
    uint64_t base;
    size_t L;
    uint64_t logb;
    uint64_t mask;
    uint64_t thres;
    uint64_t offmod;
    uint64_t drop;
    std::vector<uint32_t> width;   // bits of digit j (low to high)
    std::vector<uint32_t> shift;   // bit position of digit j above the dropped bits
};

inline Gadget init_gadget(uint64_t base, uint64_t mod, uint64_t drop) {
    if( base<2 || (base&(base-1))!= 0 ) throw std::runtime_error("base must be a power of two");

    const uint64_t logb = std::countr_zero(base);
    const uint64_t bits = std::bit_width(mod-1);
    if( drop>=bits ) throw std::runtime_error("drop must be smaller than log2(mod)");

    size_t l = static_cast<size_t>((bits-drop+logb-1) / logb);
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

    return {matrix, base, l, logb, mask, thres, offmod, drop, width, shift};
}

inline void gadget_decomposition(std::vector<Poly>& vec, const Poly& src, Gadget& g)
{
    const size_t len = src.size();
    const uint64_t mod = src.mod();

    const size_t level = g.L;
    if( vec.size()!=level ) throw std::runtime_error("vec size mismatch");

    const uint64_t logb  = g.logb;
    const uint64_t mask  = g.mask;
    const uint64_t thres = g.thres;
    const uint64_t  offmod  = g.offmod;
    const uint64_t* src_ptr = src.data();

    uint64_t* out[32];
    for( size_t i=0; i<level; i++ ) {
        if( vec[i].size()!=len ) throw std::runtime_error("output poly mismatch");
        out[i] = vec[i].data();
    }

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
}

// Digits j0..L-1 of an exact gadget (drop==0) written to out + (j-j0)*len, as values
// mod `mod`. Produces the same digits as gadget_decomposition(); `tmp` holds len words.
// Digit j0 is usually 1: the lowest digit is never needed in the NTT domain (P0-A).
inline void gadget_decompose_raw(uint64_t* out, const uint64_t* src, size_t len, uint64_t mod,
                                 const Gadget& g, size_t j0, uint64_t* tmp)
{
    if( g.drop ) throw std::runtime_error("gadget_decompose_raw: exact gadget (drop==0) required");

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

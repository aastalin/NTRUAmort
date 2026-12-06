#ifndef DATA_H_
#define DATA_H_

#include <iostream>
#include "Profile.h"


class Poly {
private:
    bool ntt_valid = false;
    bool ntt_only  = false;
    std::vector<uint64_t> coeff;
    std::vector<uint64_t> ntt;
    uint64_t _mod;
    uint64_t _len;

    static inline uint64_t add_mod(uint64_t a, uint64_t b, uint64_t mod) {
        return (a>=mod-b) ? (a+b-mod) : (a+b);
    }

public:
    Poly() = default;
    Poly(size_t degree, uint64_t mod) : coeff(degree, 0), _mod(mod), _len(degree) {}
    Poly(std::vector<uint64_t> c, uint64_t mod) : coeff(std::move(c)), _mod(mod), _len(coeff.size()) {}

    Poly(const Poly& other) = default;
    Poly& operator=(const Poly& other) = default;
    Poly(Poly&&) = default; 
    Poly& operator=(Poly&&) = default;

    // The non-const data() and operator[] assume a write and clear the NTT flags. Code that only
    // reads (in particular a gather from Polys another thread may read too) must use the const
    // overloads, which write nothing.
    uint64_t* data() {
        ntt_valid = false;
        ntt_only  = false;
        return coeff.data();
    }
    const uint64_t* data() const { return coeff.data(); }
    bool ntt_cached() const { return ntt_valid; }   // the NTT form is up to date (tests)

    /* ntt */
    uint64_t* get_ntt_data(intel::hexl::NTT* ntt_engine=nullptr) {
        if( ntt.size()!=_len ) ntt.resize(_len);
        if( !ntt_valid && ntt_engine ) {
            PROF_COUNT_FWD(_mod, 1);
            PROF_SEG(prof::SEG_NTT);
            ntt_engine->ComputeForward(ntt.data(), coeff.data(), 1, 1);
            ntt_valid = true;
        }
        return ntt.data();
    }
    const uint64_t* get_ntt_data() const { return ntt.data(); }

    void inverse_ntt_to_coeff(intel::hexl::NTT* ntt_engine) {
        if( !ntt_engine ) {
            throw std::runtime_error("Inverse NTT failed");
            return;
        }
        PROF_COUNT_INV(_mod, 1);
        PROF_SEG(prof::SEG_NTT);
        ntt_engine->ComputeInverse(coeff.data(), ntt.data(), 1, 1);
        ntt_only = false;
    }

    void mark_ntt_only() {
        ntt_valid = true;
        ntt_only  = true;
    }

    void release_coeff() {
        coeff.clear();
        coeff.shrink_to_fit();
    }
    /* end ntt */

    uint64_t& operator[](size_t i) {
        ntt_valid = false;
        ntt_only  = false;
        return coeff[i];
    }

    const uint64_t& operator[](size_t i) const {
        return coeff[i];
    }

    size_t size() const { return _len; }
    uint64_t mod() const { return _mod; }

    /* operator */
    Poly operator+(const Poly& other) const {
        Poly res(_len, _mod);
        intel::hexl::EltwiseAddMod(res.data(), coeff.data(), other.coeff.data(), _len, _mod);
        return res;
    }

    Poly& operator+=(const Poly& other) {
        intel::hexl::EltwiseAddMod(coeff.data(), coeff.data(), other.coeff.data(), _len, _mod);
        ntt_valid = false;
        ntt_only  = false;
        return *this;
    }

    Poly operator+(uint64_t scalar) const {
        uint64_t s = scalar % _mod;

        Poly res(_len, _mod);
        auto ptr = res.data();
        for( size_t i=0; i<_len; i++ ) ptr[i] = add_mod(coeff[i], s, _mod);
        return res;
    }

    Poly& operator+=(uint64_t scalar) {
        uint64_t s = scalar % _mod;
        for( size_t i=0; i<_len; i++ ) coeff[i] = add_mod(coeff[i], s, _mod);
        ntt_valid = false;
        ntt_only  = false;
        return *this;
    }

    friend Poly operator+(uint64_t scalar, const Poly& p) {
        return p + scalar;
    }

    Poly operator-(const Poly& other) const {
        Poly res(_len, _mod);
        intel::hexl::EltwiseSubMod(res.data(), coeff.data(), other.coeff.data(), _len, _mod);
        return res;
    }

    Poly& operator-=(const Poly& other) {
        intel::hexl::EltwiseSubMod(coeff.data(), coeff.data(), other.coeff.data(), _len, _mod);
        ntt_valid = false;
        ntt_only  = false;
        return *this;
    }

    Poly operator*(uint64_t scalar) const {
        uint64_t s = scalar % _mod;
        Poly res(_len, _mod);
        auto ptr = res.data();
        for( size_t i=0; i<_len; i++ ) ptr[i] = (coeff[i] * s) % _mod;
        return res;
    }

    Poly& operator*=(uint64_t scalar) {
        uint64_t s = scalar % _mod;
        for( size_t i=0; i<_len; i++ ) coeff[i] = (coeff[i] * s) % _mod;
        ntt_valid = false;
        ntt_only  = false;
        return *this;
    }

    friend Poly operator*(uint64_t scalar, const Poly& p) {
        return p * scalar;
    }
    /* end operator */

    inline void print(const std::string& label, size_t limit = 10) const {
        printf("%s (size: %lu, mod: %lu, ntt: %d) : [", label.c_str(), _len, _mod, ntt_valid);
        size_t len = std::min(coeff.size(), limit);

        for( size_t i=0; i<len; i++ ) {
            int64_t val = coeff[i]>_mod/2 ? static_cast<int64_t>(coeff[i]) - static_cast<int64_t>(_mod) : coeff[i];
            printf("%ld%s", val, (i==len-1 ? "" : ", "));
        }

        if( _len>limit ) {
            int64_t val = coeff[_len-1]>_mod/2 ? static_cast<int64_t>(coeff[_len-1]) - static_cast<int64_t>(_mod) : coeff[_len-1];
            printf(", ..., %ld", val);
        }
        printf("]\n");
    }
};


inline std::vector<Poly> create_poly_vector(size_t size, int len, uint64_t mod) {
    std::vector<Poly> res;
    res.reserve(size);
    for( size_t i=0; i<size; i++ ) res.emplace_back(len, mod);
    return res;
}


#endif

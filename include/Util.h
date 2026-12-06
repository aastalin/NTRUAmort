#ifndef UTIL_H_
#define UTIL_H_

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <random>
#include <stdexcept>
#include <vector>
#include <chrono>
#include <optional>
#include <hexl/hexl.hpp>
#include "Data.h"
#include "Threads.h"


//---------------------------
//   Timer
//---------------------------

class Timer {
public:
    Timer(const char* _name) : name(_name), stopped(false) {
        auto time = std::chrono::high_resolution_clock::now();
        start = std::chrono::time_point_cast<std::chrono::microseconds>(time).time_since_epoch().count();
    }

    ~Timer() { if(!stopped) Stop(); }

    void Stop() {
        auto time = std::chrono::high_resolution_clock::now();
        long long end = std::chrono::time_point_cast<std::chrono::microseconds>(time).time_since_epoch().count();

        auto duration = end - start;
        double ms = duration * 0.001;

        printf("\033[33m[%s]\033[0m %lldus (%.3fms)\n", name, duration, ms);
        stopped = true;
    }

    long long GetElapsedMicroseconds() const {
        if( stopped ) return 0;
        auto time = std::chrono::high_resolution_clock::now();
        long long end = std::chrono::time_point_cast<std::chrono::microseconds>(time).time_since_epoch().count();

        return end - start;
    }

private:
    const char* name;
    long long start;
    bool stopped;
};


//---------------------------
//   Noise
//---------------------------

class NoiseStats {
private:
    // running central moments (Welford / Terriberry): mean, M2, M3, M4
    double _mean = 0.0, M2 = 0.0, M3 = 0.0, M4 = 0.0;
    double _max_abs = 0.0;
    size_t _count = 0;
    size_t fail_count = 0;
    size_t fail_total = 0;

public:
    void record(int64_t signed_err) {
        const double e  = static_cast<double>(signed_err);
        const double n1 = static_cast<double>(_count);
        _count++;
        const double nn = static_cast<double>(_count);
        const double d  = e - _mean;
        const double dn = d / nn;
        const double dn2 = dn*dn;
        const double t1 = d*dn*n1;
        _mean += dn;
        M4 += t1*dn2*(nn*nn - 3*nn + 3) + 6*dn2*M2 - 4*dn*M3;
        M3 += t1*dn*(nn - 2) - 3*dn*M2;
        M2 += t1;
        _max_abs = std::max(_max_abs, std::abs(e));
    }

    void record_vector(const std::vector<int64_t>& errs) {
        for( auto e:errs ) record(e);
    }

    double mean() const { return _mean; }
    double variance() const { return (_count<2) ? 0.0 : M2/static_cast<double>(_count); }
    double sigma()  const { return std::sqrt(variance()); }
    double max_abs() const { return _max_abs; }
    size_t count()   const { return _count; }

    // sample skewness and excess kurtosis (both 0 for a Gaussian)
    double skewness() const {
        return (M2>0) ? std::sqrt(static_cast<double>(_count))*M3/std::pow(M2, 1.5) : 0.0;
    }
    double excess_kurtosis() const {
        return (M2>0) ? static_cast<double>(_count)*M4/(M2*M2) - 3.0 : 0.0;
    }

    size_t failures() const { return fail_count; }
    size_t total_fail_checks() const { return fail_total; }

    // root mean square error: what the noise model's E_out (variance over keys and data) predicts.
    // For one key the error has a fixed mean (the top gadget digit is not centred), so
    // sigma alone underestimates it.
    double rms() const { return std::sqrt(variance() + _mean*_mean); }

    // P[|err| >= threshold] for a Gaussian with the measured mean and sigma
    double pr_fail_gaussian(double threshold) const {
        double s = sigma();
        if( s<=0 ) return 0.0;
        return 0.5*( std::erfc((threshold-_mean)/(s*std::sqrt(2.0))) + std::erfc((threshold+_mean)/(s*std::sqrt(2.0))) );
    }

    void track_failure(int64_t signed_err, double threshold) {
        if( std::abs(static_cast<double>(signed_err))>=threshold ) fail_count++;
        fail_total++;
    }
    double pr_fail_empirical() const {
        return fail_total ? static_cast<double>(fail_count)/fail_total : 0.0;
    }

    void print(const char* label, double threshold) const {
        double p_fail = pr_fail_gaussian(threshold);
        double p_fail_log2 = (p_fail>0.0) ? std::log2(p_fail) : -INFINITY;
        std::printf("[%s] count=%zu  mean=%.2f  sigma=%.2f  rms=%.2f  max|err|=%.0f (%.2f rms)  skew=%.4f  excess kurtosis=%.4f\n",
                    label, _count, mean(), sigma(), rms(), max_abs(), rms()>0 ? max_abs()/rms() : 0.0,
                    skewness(), excess_kurtosis());
        std::printf("[%s] threshold=%.0f  Gaussian Pr_fail (measured mean and sigma)=%.3e (2^%.1f)\n",
                    label, threshold, p_fail, p_fail_log2);
    }
};


//---------------------------
//   Verify
//---------------------------

inline bool equal(const Poly& a, const Poly& b) {
    if( a.size()!=b.size() ) return false;
    for( size_t i=0; i<a.size(); i++ ) {
        if( a[i]!=b[i]) return false;
    }
    return true;
}


//---------------------------
//   Random
//---------------------------

// Every sampler's generator is seeded from 256 bits of std::random_device. The original code
// seeded each mt19937_64 from one 32-bit value, so the keys and noise of a run came from one of
// 2^32 streams, open to a seed search whatever the lattice parameters (found in the P3-A review).
// mt19937_64 is still not a cryptographic generator; this is research code.
// R4-5: the generators are static and not thread-safe, and their call order defines the keys, so
// every sampler starts with par::assert_serial() (rule R4: no random number inside a parallel region).
#ifdef NTRU_FIXED_SEED
// R4-0, cmake -DFIXED_SEED=s (bit-identity checks only, never real keys): the k-th generator
// created, k = 0, 1, ... in the order the samplers are first used, is seeded with seed_seq{s, k}.
// The seed is read as a decimal string, as the reference patch of the bit-identity protocol reads
// its NTRU_FIXED_SEED environment variable, so both give the same streams.
#define NTRU_SEED_STRING_(x) #x
#define NTRU_SEED_STRING(x) NTRU_SEED_STRING_(x)
inline std::mt19937_64 make_seeded_rng() {
    static uint64_t calls = 0;
    std::seed_seq seq{ static_cast<uint64_t>(std::strtoull(NTRU_SEED_STRING(NTRU_FIXED_SEED), nullptr, 10)), calls++ };
    return std::mt19937_64(seq);
}
#else
inline std::mt19937_64 make_seeded_rng() {
    std::random_device rd;
    std::seed_seq seq{ rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd() };
    return std::mt19937_64(seq);
}
#endif


//---------------------------
//   R4-0: ciphertext hash (CIPHERTEXT_HASH, FAILURE_HASH lines of the bit-identity protocol)
//---------------------------

// Mixes coefficients in index order into h; add() of several ciphertexts folds them in order.
struct CoeffHash {
    uint64_t h = 0x243F6A8885A308D3ULL;
    void add(const Poly& c) {
        const uint64_t* p = c.data();
        for( size_t i=0; i<c.size(); i++ ) {
            uint64_t x = p[i] + 0x9E3779B97F4A7C15ULL + (h<<6) + (h>>2);
            x ^= x >> 31; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 29;
            h ^= x;
        }
    }
};

inline Poly generate_random_binary(size_t size, uint64_t mod) {
    par::assert_serial("generate_random_binary");
    Poly poly(size, mod);

    static std::mt19937_64 gen = make_seeded_rng();
    std::uniform_int_distribution<int> dist(0, 1);

    for( size_t i=0; i<size; i++ ) poly[i] = dist(gen);
    return poly;
}

// P3-C: random messages in Z_p, and random lookup tables Z_p -> Z_p (a permutation keeps the
// messages of a chain of bootstraps uniform)
inline Poly generate_random_message(size_t size, uint64_t mod, uint64_t p) {
    par::assert_serial("generate_random_message");
    Poly poly(size, mod);
    static std::mt19937_64 gen = make_seeded_rng();
    std::uniform_int_distribution<uint64_t> dist(0, p-1);
    for( size_t i=0; i<size; i++ ) poly[i] = dist(gen);
    return poly;
}

inline std::vector<uint64_t> random_lut_table(uint64_t p, bool permutation) {
    par::assert_serial("random_lut_table");
    static std::mt19937_64 gen = make_seeded_rng();
    std::vector<uint64_t> t(p);
    if( permutation ) {
        for( uint64_t i=0; i<p; i++ ) t[i] = i;
        std::shuffle(t.begin(), t.end(), gen);
    } else {
        std::uniform_int_distribution<uint64_t> dist(0, p-1);
        for( auto& v : t ) v = dist(gen);
    }
    return t;
}

inline void generate_random_ternary(Poly& poly) {
    par::assert_serial("generate_random_ternary");
    const size_t size = poly.size();
    const uint64_t mod = poly.mod();

    uint64_t* ptr = poly.data();
    static std::mt19937_64 gen = make_seeded_rng();

    // mapping table： index 0->0, 1->1, 2->-1, 3->0
    const uint64_t map[4] = {0, 1, mod-1, 0};

    size_t i = 0;
    while( i<size ) {
        uint64_t r = gen();
        for( int j=0; j<32 && i<size; j++ ) {
            uint64_t val = r & 0x3;
            ptr[i++] = map[val];
            r >>= 2;
        }
    }
}

inline void generate_sparse_ternary(Poly& poly, uint64_t h) {
    par::assert_serial("generate_sparse_ternary");
    const size_t size = poly.size();
    const uint64_t mod = poly.mod();
    const uint64_t neg_val = mod-1;
    if( h>size ) throw std::runtime_error("generate_sparse_ternary: weight h larger than the degree");

    uint64_t* p = poly.data();
    for( size_t i=0; i<size; i++ ) p[i] = 0;

    static std::mt19937_64 gen = make_seeded_rng();
    std::uniform_int_distribution<int> dist(0, 1);

    for( size_t i=0; i<h; i++ ) {
        poly[i] = (gen()&1) ? 1 : neg_val;
    }

    for( size_t i=0; i<h; i++ ) {
        std::uniform_int_distribution<size_t> dist(i, size-1);
        size_t target = dist(gen);

        if( i!=target ) {
            std::swap(poly[i], poly[target]);
        }
    }
}


//---------------------------
//   Algebra
//---------------------------

inline uint64_t scalar_inverse_mod(uint64_t a, uint64_t mod) {
    int64_t res = 1;
    int64_t exp = mod - 2;
    int64_t base = a % mod;

    while( exp>0 ) {
        if( exp%2==1 ) res = (__uint128_t)res * base % mod;
        base = (__uint128_t)base * base % mod;
        exp /= 2;
    }
    return res;
}

inline uint64_t mul_mod_u64(uint64_t a, uint64_t b, uint64_t mod) {
    return static_cast<uint64_t>((static_cast<unsigned __int128>(a)*b) % mod);
}

inline bool find_inverse(uint64_t* out, Poly& key, intel::hexl::NTT& ntt_engine, std::vector<uint64_t>& prefix, size_t degree, uint64_t mod) {
    uint64_t* key_ptr = key.get_ntt_data(&ntt_engine);

    prefix.resize(degree);

    uint64_t acc = 1;
    for( size_t i=0; i<degree; i++ ) {
        if( key_ptr[i]==0 ) return false;
        prefix[i] = acc;
        acc = mul_mod_u64(acc, key_ptr[i], mod);
    }
    acc = scalar_inverse_mod(acc, mod);
    for( size_t i=degree; i-->0; ) {
        out[i] = mul_mod_u64(acc, prefix[i], mod);
        acc = mul_mod_u64(acc, key_ptr[i], mod);
    }
    return true;
}


//---------------------------
//   Polynomial
//---------------------------

inline void poly_mul(Poly& res, Poly& a, Poly& b, intel::hexl::NTT& ntt_engine, size_t degree, uint64_t mod) {
    uint64_t* a_ptr = a.get_ntt_data(&ntt_engine);
    uint64_t* b_ptr = b.get_ntt_data(&ntt_engine);
    uint64_t* res_ptr = res.get_ntt_data();

    intel::hexl::EltwiseMultMod(res_ptr, a_ptr, b_ptr, degree, mod, 1);
    res.inverse_ntt_to_coeff(&ntt_engine);
}

inline Poly poly_mul(Poly& a, Poly& b, intel::hexl::NTT& ntt_engine, size_t degree, uint64_t mod) {
    Poly res(degree, mod);
    poly_mul(res, a, b, ntt_engine, degree, mod);
    return res;
}

inline Poly poly_mul(Poly& a, Poly& b, size_t degree, uint64_t mod) {

    Poly res(degree, mod);
    if( mod%(2*degree)==1 && (degree&(degree-1))==0 ) {
        intel::hexl::NTT ntt_engine(degree, mod);

        uint64_t* a_ptr = a.get_ntt_data(&ntt_engine);
        uint64_t* b_ptr = b.get_ntt_data(&ntt_engine);
        uint64_t* res_ptr = res.get_ntt_data();

        intel::hexl::EltwiseMultMod(res_ptr, a_ptr, b_ptr, degree, mod, 1);
        res.inverse_ntt_to_coeff(&ntt_engine);

    } else {
        printf("  NTT not supported (N=%lu q=%lu) fallback to standard polynomial multiplication\n", degree, mod);
        Poly temp(2*degree, mod);
        for( size_t i=0; i<degree; i++ ) {
            for( size_t j=0; j<degree; j++ ) {
                auto prod = (a[i] * b[j]) % mod;
                temp[i+j] = (temp[i+j] + prod) % mod;
            }
        }

        for( size_t i=0; i<degree; i++ ) {
            int64_t val = (int64_t)temp[i] - (int64_t)temp[i+degree];
            res[i] = (val<0) ? (val+mod) % mod : val % mod;
        }
    }
    return res;
}


#endif

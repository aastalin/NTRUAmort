#ifndef NTT_DOMAIN_H_
#define NTT_DOMAIN_H_

//---------------------------------------------------------------------------
//   P0-A: helpers for working on accumulators in the NTT domain
//
//   HEXL's negacyclic NTT evaluates c(X) at the N primitive 2N-th roots of
//   unity.  Slot i holds c(psi^{e_i}) for an odd exponent e_i, so
//     NTT(X^a)[i]      = psi^{e_i * a}          (a lookup in a 2N-entry table)
//     NTT(c(X^{-1}))   = NTT(c) permuted by the slot with exponent -e_i.
//   The tables are derived from HEXL's own NTT of X, so nothing depends on
//   HEXL's slot order; the unit tests also check that the permutation is the
//   plain reversal the original mpmul() relies on.
//---------------------------------------------------------------------------

#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <hexl/hexl.hpp>

class NttTables {
public:
    size_t   N = 0;
    uint64_t Q = 0;
    std::vector<uint64_t> psi_pow;    // psi^k, k in [0, 2N)
    std::vector<uint64_t> slot_exp;   // NTT(X)[i] = psi^{slot_exp[i]}
    std::vector<uint32_t> aut_perm;   // NTT(c(X^{-1}))[i] = NTT(c)[aut_perm[i]]
    bool aut_is_reversal = false;

    void init(intel::hexl::NTT& engine, size_t degree, uint64_t mod) {
        N = degree;
        Q = mod;
        const uint64_t two_n = 2*N;

        std::vector<uint64_t> x(N, 0), xh(N, 0);
        x[1] = 1;
        engine.ComputeForward(xh.data(), x.data(), 1, 1);

        // Every slot value has order exactly 2N (its N-th power is -1); take slot 0 as psi.
        const uint64_t psi = xh[0];
        psi_pow.assign(two_n, 0);
        psi_pow[0] = 1;
        for( size_t k=1; k<two_n; k++ ) {
            psi_pow[k] = static_cast<uint64_t>((static_cast<unsigned __int128>(psi_pow[k-1])*psi) % Q);
        }
        if( psi_pow[N]!=Q-1 ) throw std::runtime_error("NttTables: NTT(X) is not a primitive 2N-th root");

        std::unordered_map<uint64_t, uint64_t> log_psi;
        log_psi.reserve(two_n);
        for( size_t k=0; k<two_n; k++ ) log_psi[psi_pow[k]] = k;

        slot_exp.assign(N, 0);
        std::vector<int64_t> slot_of_exp(two_n, -1);
        for( size_t i=0; i<N; i++ ) {
            auto it = log_psi.find(xh[i]);
            if( it==log_psi.end() || (it->second & 1)==0 || slot_of_exp[it->second]>=0 ) {
                throw std::runtime_error("NttTables: unexpected NTT slot layout");
            }
            slot_exp[i] = it->second;
            slot_of_exp[it->second] = static_cast<int64_t>(i);
        }

        aut_perm.assign(N, 0);
        aut_is_reversal = true;
        for( size_t i=0; i<N; i++ ) {
            const uint64_t e_inv = (two_n - slot_exp[i]) & (two_n-1);
            aut_perm[i] = static_cast<uint32_t>(slot_of_exp[e_inv]);
            if( aut_perm[i]!=N-1-i ) aut_is_reversal = false;
        }
    }

    // out = NTT(X^a), a >= 0
    void monomial(uint64_t* out, uint64_t a) const {
        const uint64_t mask = 2*N-1;
        for( size_t i=0; i<N; i++ ) out[i] = psi_pow[(slot_exp[i]*a) & mask];
    }

    // pos = NTT(X^a), neg = NTT(X^{-a}), a >= 0
    void monomial_pair(uint64_t* pos, uint64_t* neg, uint64_t a) const {
        const uint64_t mask = 2*N-1;
        for( size_t i=0; i<N; i++ ) {
            const uint64_t e = slot_exp[i]*a;
            pos[i] = psi_pow[e & mask];
            neg[i] = psi_pow[(0-e) & mask];
        }
    }

    // out = NTT(c(X^{-1})) given in = NTT(c); out must not alias in
    void automorphism(uint64_t* out, const uint64_t* in) const {
        if( aut_is_reversal ) {
            for( size_t i=0; i<N; i++ ) out[i] = in[N-1-i];
        } else {
            for( size_t i=0; i<N; i++ ) out[i] = in[aut_perm[i]];
        }
    }
};

#endif

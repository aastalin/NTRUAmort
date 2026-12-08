//---------------------------------------------------------------------------
//   R4-2: the dispatcher of the kernel back ends (include/kernels/Kernels.h)
//
//   An ordinary TU of the library (the library's flags; no ISA-specific code):
//   CPU detection, the request (NTRU_KERNELS or the build default), the plan
//   with every bound verdict, and the tables of the NTT engines. The kernels
//   themselves are in the kernel TUs (src/kernels/{scalar,avx512,ifma,
//   ifma_u32}.cpp), reached through their tables only.
//---------------------------------------------------------------------------

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cpuid.h>
#include <cstdio>
#include <cstdlib>
#include "kernels/Kernels.h"

#ifndef NTRU_KERNELS_DEFAULT
#define NTRU_KERNELS_DEFAULT "HEXL"
#endif

namespace kern {

namespace {

using u128 = unsigned __int128;

std::string lower(std::string s)
{
    for( auto& c : s ) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string upper(std::string s)
{
    for( auto& c : s ) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

std::string num(u128 v)
{
    if( v==0 ) return "0";
    std::string s;
    while( v ) { s.insert(s.begin(), static_cast<char>('0' + static_cast<int>(v % 10))); v /= 10; }
    return s;
}

std::string log2s(uint64_t Q)
{
    char buf[32];
    snprintf(buf, sizeof(buf), "2^%.3f", std::log2(static_cast<double>(Q)));
    return buf;
}

uint64_t mulmod(uint64_t a, uint64_t b, uint64_t q) { return static_cast<uint64_t>(u128(a)*b % q); }

uint64_t powmod(uint64_t a, uint64_t e, uint64_t q)
{
    uint64_t r = 1 % q;
    a %= q;
    while( e ) {
        if( e & 1 ) r = mulmod(r, a, q);
        a = mulmod(a, a, q);
        e >>= 1;
    }
    return r;
}

// XCR0 (XGETBV with ECX = 0); only called when CPUID says the OS enabled XSAVE (OSXSAVE)
uint64_t xgetbv0()
{
    uint32_t lo = 0, hi = 0;
    __asm__ volatile("xgetbv" : "=a"(lo), "=d"(hi) : "c"(0));
    return (static_cast<uint64_t>(hi) << 32) | lo;
}

// why a back end is not available ("" if it is)
std::string avx512_missing(const Caps& c)
{
    if( !(c.avx512f && c.avx512dq && c.avx512vl) ) return "the CPU lacks AVX-512 F/DQ/VL (CPU: " + c.cpu_flags() + ")";
    if( !c.os_avx512 ) return "the OS does not enable the AVX-512 state (XCR0)";
    if( c.disable_dq ) return "HEXL_DISABLE_AVX512DQ is set (HEXL and the kernels then treat the CPU as one without AVX-512)";
    if( !c.built_avx512 ) return "this binary has no avx512 kernel TU (the compiler did not take -mavx512f -mavx512dq -mavx512vl)";
    return "";
}

std::string ifma_missing(const Caps& c)
{
    const std::string a = avx512_missing(c);
    if( !a.empty() ) return a;
    if( !c.avx512ifma ) return "the CPU lacks AVX-512 IFMA (CPU: " + c.cpu_flags() + ")";
    if( c.disable_ifma ) return "HEXL_DISABLE_AVX512IFMA is set (HEXL and the kernels then treat the CPU as one without IFMA)";
    if( !c.built_ifma ) return "this binary has no ifma kernel TU (the compiler did not take -mavx512ifma)";
    return "";
}

std::string yes(bool b) { return b ? "yes" : "NO"; }

}  // namespace


//---------------------------
//   Names
//---------------------------

const char* name(Backend b)
{
    switch( b ) {
        case Backend::HEXL:   return "hexl";
        case Backend::SCALAR: return "scalar";
        case Backend::AVX512: return "avx512";
        case Backend::IFMA:   return "ifma";
        case Backend::AUTO:   return "auto";
    }
    return "?";
}

const char* name(NttEngine e)
{
    switch( e ) {
        case NttEngine::HEXL:   return "HEXL";
        case NttEngine::U32:    return "U32";
        case NttEngine::IFMA52: return "IFMA52";
    }
    return "?";
}

const char* name(FwdMode m)
{
    switch( m ) {
        case FwdMode::CANON: return "CANON";
        case FwdMode::TWO_Q: return "TWO_Q";
        case FwdMode::RAW:   return "RAW";
    }
    return "?";
}

const char* name(Arith a) { return a==Arith::IFMA52 ? "IFMA52" : "U32"; }

unsigned beta(Arith a) { return a==Arith::IFMA52 ? 52 : 32; }

bool parse_backend(const std::string& s, Backend& out)
{
    const std::string l = lower(s);
    for( Backend b : { Backend::HEXL, Backend::SCALAR, Backend::AVX512, Backend::IFMA, Backend::AUTO } ) {
        if( l==name(b) ) { out = b; return true; }
    }
    return false;
}


//---------------------------
//   CPU capabilities
//---------------------------

std::string Caps::cpu_flags() const
{
    if( !avx512f ) return "no AVX-512";
    std::string s = "avx512f";
    if( avx512dq )   s += "/dq";
    if( avx512vl )   s += "/vl";
    if( avx512ifma ) s += "/ifma";
    if( !os_avx512 ) s += " (AVX-512 state not enabled by the OS)";
    return s;
}

std::string Caps::env() const
{
    auto one = [](const char* v) {
        const char* e = std::getenv(v);
        return std::string(v) + (e ? "=" + std::string(e) : std::string(" unset"));
    };
    return one("HEXL_DISABLE_AVX512IFMA") + ", " + one("HEXL_DISABLE_AVX512DQ");
}

// CPUID leaf 7 (AVX-512 F, DQ, IFMA, VL) and XCR0 (the OS saves the opmask, ZMM_Hi256 and Hi16_ZMM
// state: bits 5-7, plus SSE and AVX: bits 1-2), as cpu_features does for HEXL; the environment as HEXL
// reads it (hexl/util/cpu-features.hpp: a variable that is set disables, whatever its value)
Caps detect()
{
    Caps c;
    unsigned a = 0, b = 0, cx = 0, d = 0;
    if( __get_cpuid(1, &a, &b, &cx, &d) && ((cx >> 27) & 1u) ) c.os_avx512 = (xgetbv0() & 0xE6u)==0xE6u;
    if( __get_cpuid_count(7, 0, &a, &b, &cx, &d) ) {
        c.avx512f    = (b >> 16) & 1u;
        c.avx512dq   = (b >> 17) & 1u;
        c.avx512ifma = (b >> 21) & 1u;
        c.avx512vl   = (b >> 31) & 1u;
    }
    c.disable_dq   = std::getenv("HEXL_DISABLE_AVX512DQ")!=nullptr;
    c.disable_ifma = std::getenv("HEXL_DISABLE_AVX512IFMA")!=nullptr;
#if defined(NTRU_KERN_AVX512)
    c.built_avx512 = true;
#endif
#if defined(NTRU_KERN_IFMA)
    c.built_ifma = true;
#endif
    return c;
}

Backend build_default()
{
    Backend b = Backend::HEXL;
    parse_backend(NTRU_KERNELS_DEFAULT, b);   // CMake accepts HEXL|AUTO|IFMA|AVX512|SCALAR only
    return b;
}

const Request& process_request()
{
    static const Request r = [] {
        Request q;
        const char* e = std::getenv("NTRU_KERNELS");
        if( e && *e ) {
            if( !parse_backend(e, q.backend) ) {
                throw std::runtime_error(std::string("NTRU_KERNELS=") + e + ": expected hexl, scalar, avx512, ifma or auto");
            }
            q.source = std::string("NTRU_KERNELS=") + e;
        } else {
            q.backend = build_default();
            q.source = "KERNELS=" + upper(name(q.backend)) + " (build default)";
        }
        return q;
    }();
    return r;
}


//---------------------------
//   Plans
//---------------------------

std::string InvPlan::stages() const
{
    std::string s;
    for( unsigned t=0; t<kNttStages; t++ ) if( (reduce >> t) & 1u ) s += (s.empty() ? "" : ", ") + std::to_string(t);
    return s.empty() ? "none" : "after stage " + s;
}

// design_kernels 4.3: b_0 = 1 (canonical input); the sum path doubles, the product path restarts in
// [0, 2Q): b_{s+1} = max(2 b_s, 2). A Barrett reduction of the sum path (to [0, 2Q)) is placed after
// stage s whenever stage s + 1 would break 2 c Q < 2^beta or 2 b Q < 2^beta.
InvPlan plan_inverse(uint64_t Q, unsigned beta)
{
    InvPlan p;
    uint64_t b = 1;
    for( unsigned s=0; s<kNttStages; s++ ) {
        const uint64_t c = bounds::pow2_ceil(b);
        if( !bounds::inv_stage_ok(Q, b, beta) ) {
            p.refused = "inverse stage " + std::to_string(s) + ": 2 c Q < 2^" + std::to_string(beta) + " and 2 b Q < 2^"
                      + std::to_string(beta) + " fail (b = " + std::to_string(b) + ", c = " + std::to_string(c) + ", 2 c Q = "
                      + num(u128(2)*c*Q) + ")";
            return p;
        }
        p.b[s] = b;
        p.c[s] = c;
        uint64_t nb = std::max<uint64_t>(2*b, 2);
        if( s+1<kNttStages && !bounds::inv_stage_ok(Q, nb, beta) ) {
            p.reduce |= 1u << s;
            nb = 2;
        }
        b = nb;
    }
    p.ok = true;
    return p;
}

RefPlan plan_reference(uint64_t Q, size_t L, size_t L_aut, size_t K)
{
    RefPlan r;
    r.Q = Q;
    r.L = L;
    r.L_aut = L_aut;
    r.K = K;
    r.reducer = bounds::lazy_reducer_ok(Q);
    if( Q<2 || L==0 ) return r;   // no modulus or no gadget: nothing runs (the scheme refuses both earlier)
    r.ip_chunk = bounds::max_sum_terms(Q, 1);
    r.ip_once_acc = bounds::ip_lazy_ok(L, Q);
    r.ip_once_sign = bounds::ip_lazy_ok(L + 1, Q);
    r.ip_once_aut = bounds::ip_lazy_ok(std::max<size_t>(L_aut, 1), Q);
    r.spr = bounds::src_per_reduce(L, Q);
    r.derived_unreduced = bounds::derived_k0_unreduced_ok(L, Q);
    r.k3 = r.derived_unreduced ? static_cast<uint64_t>(bounds::derived_k3(L, Q)) : 0;
    r.layer0 = bounds::layer0_ok(K, Q);
    r.sign = bounds::sign_step_ok(Q);
    return r;
}

std::string ref_refusal(const RefPlan& r, RefStage s)
{
    // the message is built only when the stage is refused (this runs once per stage, before its region)
    auto at = [&] { return " at Q = " + std::to_string(r.Q) + " (" + log2s(r.Q) + ")"; };
    if( !r.reducer ) return "2^11 < Q < 2^31 fails" + at() + " (helper::LazyReducer)";
    const u128 q2 = u128(r.Q - 1)*(r.Q - 1);
    switch( s ) {
        case RefStage::INNER_PRODUCT:
            if( r.ip_chunk==0 ) return "inner_product_lazy: (Q-1)^2 + Q < 2^62 fails" + at() + " ((Q-1)^2 + Q = " + num(q2 + r.Q) + ")";
            return "";
        case RefStage::P2_LAYER0:
            if( !r.layer0 ) {
                return std::to_string(r.K) + " (Q-1)^2 < 2^62 fails" + at() + " (" + std::to_string(r.K) + " (Q-1)^2 = " + num(q2*r.K)
                     + "): an output of the first P2 layer sums K products of reduced values";
            }
            return "";
        case RefStage::P2_MIDDLE_STORED:
            if( r.spr==0 ) {
                return "stored K_0: L (Q-1)^2 + Q < 2^62 fails" + at() + " with L = " + std::to_string(r.L) + " (L (Q-1)^2 + Q = "
                     + num(q2*r.L + r.Q) + "): not even one source's L products fit before a reduction (src_per_reduce = 0)";
            }
            return "";
        case RefStage::P2_MIDDLE_DERIVED:
            if( !r.derived_unreduced && r.spr==0 ) {
                return "derived K_0: 3 L Q^2 + 3 L (Q-1)^2 + Q < 2^62 (the unreduced derivation) and L (Q-1)^2 + Q < 2^62 (the "
                       "wrapped terms of the reduced one) fail" + at() + " with L = " + std::to_string(r.L) + " (L (Q-1)^2 + Q = "
                     + num(q2*r.L + r.Q) + ")";
            }
            return "";
        case RefStage::P0_SIGN:
            if( !r.sign ) {
                return "(Q-1)(2Q-1) < 2^62 fails" + at() + " ((Q-1)(2Q-1) = " + num(u128(r.Q - 1)*(u128(2)*r.Q - 1))
                     + "): the sign step multiplies ACC by NTT(X^-a) + Q - NTT(X^a) < 2Q before one reduction";
            }
            return "";
    }
    return "";
}

// 21 Q < 2^beta first: it is the binding bound (it implies the multiplicands' 19 Q < 2^beta), the one the
// plan's verdict "21Q<2^beta" names; the second test only states the multiplicand bound too
std::string forward_refusal(uint64_t Q, unsigned beta)
{
    const std::string pw = "2^" + std::to_string(beta);
    if( !bounds::fwd_final_ok(Q, beta) ) {
        return "forward: 21 Q < " + pw + " fails (21 Q = " + num(u128(bounds::kFwdRawBound)*Q) + ")";
    }
    if( !bounds::fwd_mult_ok(Q, beta) ) {
        return "forward: 19 Q < " + pw + " fails (19 Q = " + num(u128(bounds::kFwdMultBound)*Q) + ")";
    }
    return "";
}

const Table* table(Backend b)
{
    switch( b ) {
        case Backend::SCALAR: return scalar::table();
#if defined(NTRU_KERN_AVX512)
        case Backend::AVX512: return avx512::table();
#endif
#if defined(NTRU_KERN_IFMA)
        case Backend::IFMA:   return ifma::table();
#endif
        default: return nullptr;
    }
}

const Table* table_for(Arith a)
{
    return table(a==Arith::IFMA52 ? Backend::IFMA : Backend::AVX512);
}

Plan make_plan(Backend requested, const std::string& source, const Caps& caps, uint64_t Q, size_t N, const Shape& shape)
{
    Plan p;
    p.requested = requested;
    p.source = source;
    p.caps = caps;
    p.Q = Q;
    p.N = N;
    p.shape = shape;
    p.inv_u32 = plan_inverse(Q, 32);
    p.inv_ifma52 = plan_inverse(Q, 52);

    switch( requested ) {
        case Backend::HEXL:
        case Backend::SCALAR:
            p.resolved = requested;
            break;
        case Backend::AVX512: {
            const std::string m = avx512_missing(caps);
            if( !m.empty() ) throw Unavailable(source + ": the avx512 back end is not available: " + m + " (never a silent fallback; "
                                               "use NTRU_KERNELS=auto, scalar or hexl)");
            p.resolved = Backend::AVX512;
            break;
        }
        case Backend::IFMA: {
            const std::string m = ifma_missing(caps);
            if( !m.empty() ) throw Unavailable(source + ": the ifma back end is not available: " + m + " (never a silent fallback; "
                                               "use NTRU_KERNELS=auto, avx512, scalar or hexl)");
            p.resolved = Backend::IFMA;
            break;
        }
        case Backend::AUTO:
            if( caps.ifma() ) {
                p.resolved = Backend::IFMA;
                p.why = "the CPU has AVX-512 IFMA";
            } else if( caps.avx512() ) {
                p.resolved = Backend::AVX512;
                p.why = "no ifma: " + ifma_missing(caps);
            } else {
                p.resolved = Backend::SCALAR;
                p.why = "no avx512: " + avx512_missing(caps);
            }
            break;
    }

    // the NTT engine of the resolved back end, where its bounds hold at this Q
    if( p.resolved==Backend::AVX512 || p.resolved==Backend::IFMA ) {
        const Arith a = p.resolved==Backend::IFMA ? Arith::IFMA52 : Arith::U32;
        const InvPlan& inv = a==Arith::IFMA52 ? p.inv_ifma52 : p.inv_u32;
        std::string refusal;
        if( N!=kNttN ) refusal = "N = " + std::to_string(N) + ": the engine serves the accumulator ring N = 1024 only";
        else           refusal = forward_refusal(Q, beta(a));
        if( refusal.empty() && !inv.ok ) refusal = inv.refused;
        if( refusal.empty() ) p.ntt = a==Arith::IFMA52 ? NttEngine::IFMA52 : NttEngine::U32;
        else                  p.ntt_note = std::string(name(a)) + " engine refused at Q = " + std::to_string(Q) + " (" + refusal + "): HEXL's NTT runs";
    } else if( p.resolved==Backend::SCALAR ) {
        p.ntt_note = "the scalar back end runs HEXL's NTT (design_kernels 6.1)";
    }
    // R4-2b: the MAC of every layer type, with the forward mode of each decomposition's consumer
    p.mac = plan_mac(p.resolved, caps, Q, N, shape, p.ntt);

    // every bound of design_kernels 7 at this Q (and this shape for the sums); the blocks' bounds are the MAC
    // plan's (MacPlan::line)
    const uint64_t D  = std::max<size_t>(shape.L_acc, 1);
    const uint64_t La = std::max<size_t>(shape.L_aut, 1);
    const uint64_t K  = std::max<size_t>(shape.K, 1);
    auto add = [&](const std::string& what, const std::string& ineq, bool holds, const std::string& otherwise = "") {
        p.verdicts.push_back({ what, ineq, holds, otherwise });
    };
    add("NTT IFMA52 forward", "21Q<2^52", bounds::fwd_mult_ok(Q, 52) && bounds::fwd_final_ok(Q, 52));
    add("NTT IFMA52 inverse", "2bQ<2^52 every stage, " + std::to_string(p.inv_ifma52.reductions()) + " reductions", p.inv_ifma52.ok);
    add("NTT U32 forward", "21Q<2^32", bounds::fwd_mult_ok(Q, 32) && bounds::fwd_final_ok(Q, 32));
    add("NTT U32 inverse", p.inv_u32.ok ? "2bQ<2^32 every stage, " + std::to_string(p.inv_u32.reductions()) + " reduction"
                                          + (p.inv_u32.reductions()==1 ? "" : "s") + " (" + p.inv_u32.stages() + ")"
                                        : p.inv_u32.refused, p.inv_u32.ok);

    // the reference path (helper.h and the P2 layers: the MAC of every back end in S3a; design_presets 3.5):
    // a bound that fails selects a fallback (said after NO), or the stage refuses to run
    p.ref = plan_reference(Q, D, La, 4);
    const RefPlan& r = p.ref;
    const uint64_t Lip = std::max<uint64_t>(K>1 ? D : D + 1, La);   // most products of one inner product: L (P2), L + 1 (P0 sign step), L_aut
    add("inner_product_lazy", "L(Q-1)^2+Q<2^62, L=" + std::to_string(Lip), bounds::ip_lazy_ok(Lip, Q),
        "chunked: a reduction every " + num(r.ip_chunk) + " products");
    if( K>1 ) {
        add("P2 layer 0", "4(Q-1)^2<2^62", r.layer0, "refused");
        if( shape.k0_derived ) {
            add("derived K_0 unreduced", "3LQ^2+3L(Q-1)^2+Q<2^62", r.derived_unreduced,
                r.spr==0 ? std::string("refused: L(Q-1)^2+Q<2^62 fails too")
                         : "reduced derivation, P_1..P_3 reduced first" + (r.spr<4 ? ", wrapped terms reduced in place every " + num(r.spr) + " sources"
                                                                                   : std::string()));
        } else {
            add("P2 stored K_0", "src_per_reduce=floor((2^62-1-Q)/(L(Q-1)^2))=" + num(r.spr) + ">=4", r.spr>=4,
                r.spr ? "rows reduced in place every " + num(r.spr) + " sources" : std::string("refused: L(Q-1)^2+Q<2^62 fails"));
        }
    } else {
        add("P0 sign step", "(Q-1)(2Q-1)<2^62", r.sign, "refused");
    }
    add("LazyReducer", "2^11<Q<2^31", bounds::lazy_reducer_ok(Q));
    add("Split52", "Q<2^39", bounds::split52_ok(Q));
    add("DoubleMullo", "3*2^10<Q<2^31", bounds::doublemullo_ok(Q));
    return p;
}

std::string Plan::line() const
{
    std::string s = name(resolved);
    s += " (requested " + std::string(name(requested)) + " by " + source;
    if( !why.empty() ) s += ": " + why;
    s += ") | CPU " + caps.cpu_flags() + ", " + caps.env();
    s += " | NTT ";
    if( ntt==NttEngine::HEXL ) {
        s += "HEXL";
        if( !ntt_note.empty() ) s += " (" + ntt_note + ")";
    } else {
        const InvPlan& inv = ntt==NttEngine::IFMA52 ? inv_ifma52 : inv_u32;
        s += std::string(name(ntt)) + " engine (HEXL's tables, no per-stage correction): forward output mode per consumer (MAC), inverse "
           + std::to_string(inv.reductions()) + " sum-path reduction" + (inv.reductions()==1 ? "" : "s");
        if( inv.reductions() ) s += " (" + inv.stages() + ")";
    }
    s += "; U32 inverse plan: ";
    s += inv_u32.ok ? std::to_string(inv_u32.reductions()) + " (" + inv_u32.stages() + ")" : "refused";
    s += " | " + mac.line(shape.K>1, shape.k0_derived);
    char head[96];
    snprintf(head, sizeof(head), " | bounds at Q=%llu (%s), D=%zu, K=%zu: ", static_cast<unsigned long long>(Q), log2s(Q).c_str(),
             shape.L_acc, shape.K);
    s += head;
    for( size_t i=0; i<verdicts.size(); i++ ) {
        s += (i ? "; " : "") + verdicts[i].what + " " + verdicts[i].inequality + " " + yes(verdicts[i].holds);
        if( !verdicts[i].holds && !verdicts[i].otherwise.empty() ) s += " (" + verdicts[i].otherwise + ")";
    }
    return s;
}


//---------------------------
//   The NTT engine
//---------------------------

AccNtt::AccNtt(const intel::hexl::NTT& hexl, Arith a, const Caps& caps) : arith_(a)
{
    const uint64_t N = hexl.GetDegree();
    const uint64_t Q = hexl.GetModulus();
    const unsigned bt = beta(a);
    const std::string who = std::string(name(a)) + " NTT engine at Q = " + std::to_string(Q) + ": ";
    if( N!=kNttN ) throw BoundError(who + "N = " + std::to_string(N) + ", the engine serves N = 1024 only");
    const std::string fr = forward_refusal(Q, bt);
    if( !fr.empty() ) throw BoundError(who + fr);
    plan_ = plan_inverse(Q, bt);
    if( !plan_.ok ) throw BoundError(who + plan_.refused);
    const Table* t = table_for(a);
    fwd_fn_ = t ? (a==Arith::IFMA52 ? t->fwd_ifma52 : t->fwd_u32) : nullptr;
    inv_fn_ = t ? (a==Arith::IFMA52 ? t->inv_ifma52 : t->inv_u32) : nullptr;
    if( !fwd_fn_ || !inv_fn_ ) throw std::runtime_error(who + "this binary has no kernel TU with this engine");
    // the hardware, not HEXL_DISABLE_* (make_plan() honours those): a refusal here, not a SIGILL at the first call
    if( !(a==Arith::IFMA52 ? caps.hw_ifma() : caps.hw_avx512()) ) {
        throw Unavailable(who + "the CPU or the OS cannot run it (it needs AVX-512 F/DQ/VL" + (a==Arith::IFMA52 ? " and IFMA" : "")
                          + " with the AVX-512 state enabled; CPU: " + caps.cpu_flags() + ")");
    }

    // HEXL's tables: W = GetRootOfUnityPowers() (forward, W[m + i] for group i of the stage with m
    // groups), V = GetInvRootOfUnityPowers() (inverse, consecutive per stage: N/2 twiddles for t = 1
    // from V[1], N/4 for t = 2, ...); the Shoup factor of w is floor(w 2^beta / Q)
    const auto& W = hexl.GetRootOfUnityPowers();
    const auto& V = hexl.GetInvRootOfUnityPowers();
    if( W.size()!=N || V.size()!=N ) throw std::runtime_error(who + "unexpected HEXL table sizes");
    auto shoup = [&](uint64_t w) { return static_cast<uint64_t>((u128(w) << bt) / Q); };
    const size_t H = N/2;
    store_.assign(4*N + 12*H, 0);   // W, Wp, V, Vp (N each), then 12 lane-expanded tables of N/2
    uint64_t* p = store_.data();
    auto take = [&](size_t len) { uint64_t* r = p; p += len; return r; };   // multiples of 8 words: aligned
    uint64_t *w = take(N), *wp = take(N), *v = take(N), *vp = take(N);
    uint64_t *w4 = take(H), *wp4 = take(H), *w2 = take(H), *wp2 = take(H), *w1 = take(H), *wp1 = take(H);
    uint64_t *v1 = take(H), *vp1 = take(H), *v2 = take(H), *vp2 = take(H), *v4 = take(H), *vp4 = take(H);
    for( size_t k=0; k<N; k++ ) {
        w[k] = W[k]; wp[k] = shoup(W[k]);
        v[k] = V[k]; vp[k] = shoup(V[k]);
    }
    // lane l of block k (16 values, two vectors): forward t = 4 (N/8 groups of 8 values, two per
    // block), t = 2 (four groups per block), t = 1 (eight); inverse t = 1, 2, 4 likewise, from the
    // first twiddle of their stage (V[1], V[1 + N/2], V[1 + N/2 + N/4])
    for( size_t k=0; k<N/16; k++ ) {
        for( size_t l=0; l<8; l++ ) {
            const size_t i = 8*k + l;
            const size_t g4 = N/8 + 2*k + l/4, g2 = N/4 + 4*k + l/2, g1 = N/2 + 8*k + l;
            w4[i] = W[g4]; wp4[i] = shoup(W[g4]);
            w2[i] = W[g2]; wp2[i] = shoup(W[g2]);
            w1[i] = W[g1]; wp1[i] = shoup(W[g1]);
            const size_t h1 = 1 + 8*k + l, h2 = 1 + N/2 + 4*k + l/2, h4 = 1 + N/2 + N/4 + 2*k + l/4;
            v1[i] = V[h1]; vp1[i] = shoup(V[h1]);
            v2[i] = V[h2]; vp2[i] = shoup(V[h2]);
            v4[i] = V[h4]; vp4[i] = shoup(V[h4]);
        }
    }
    d_.Q = Q;
    d_.beta = bt;
    d_.W = w;   d_.Wp = wp;   d_.W4 = w4; d_.Wp4 = wp4; d_.W2 = w2; d_.Wp2 = wp2; d_.W1 = w1; d_.Wp1 = wp1;
    d_.V = v;   d_.Vp = vp;   d_.V1 = v1; d_.Vp1 = vp1; d_.V2 = v2; d_.Vp2 = vp2; d_.V4 = v4; d_.Vp4 = vp4;
    // last inverse stage, as HEXL's: the sum times N^-1, the difference times W_last N^-1 (W_last = V[N-1])
    d_.ninv = powmod(N % Q, Q - 2, Q);   // Q prime (HEXL checked it)
    d_.ninv_p = shoup(d_.ninv);
    d_.nw = mulmod(d_.ninv, V[N-1], Q);
    d_.nw_p = shoup(d_.nw);
    d_.barrett = static_cast<uint64_t>((u128(1) << bt) / Q);
    d_.inv_reduce = plan_.reduce;
    for( unsigned s=0; s<kNttStages; s++ ) d_.inv_cq[s] = plan_.c[s]*Q;
}

RedData make_red_data(uint64_t Q)
{
    RedData r{};
    r.Q = Q;
    r.r52 = static_cast<uint64_t>((u128(1) << 52) / Q);
    r.c51 = (uint64_t(1) << 51) % Q;
    // 1/Q rounded toward zero: the round-to-nearest quotient, stepped down while d Q > 1 (the sign of
    // d Q - 1 is exact: one rounding in fma)
    double d = 1.0/static_cast<double>(Q);
    while( std::fma(d, static_cast<double>(Q), -1.0)>0.0 ) d = std::nextafter(d, 0.0);
    r.inv_rz = d;
    r.inv_rn = 1.0/static_cast<double>(Q);
    return r;
}



//---------------------------
//   R4-2b: the blocks of the MAC
//---------------------------

const char* name(MacArith a)
{
    switch( a ) {
        case MacArith::SCALAR: return "SCALAR";
        case MacArith::U32:    return "U32";
        case MacArith::IFMA52: return "IFMA52";
    }
    return "?";
}

const char* name(KeyAccess k) { return k==KeyAccess::PanelU32 ? "PanelU32" : "RowsU64"; }

const char* name(SingleExtra e)
{
    switch( e ) {
        case SingleExtra::NONE: return "none";
        case SingleExtra::ADD:  return "addend";
        case SingleExtra::MUL:  return "extra product";
    }
    return "?";
}

const char* name(BlockKind k)
{
    switch( k ) {
        case BlockKind::SCATTER: return "scatter";
        case BlockKind::SPLIT:   return "split";
        case BlockKind::SINGLE:  return "single";
    }
    return "?";
}

std::string mode_name(unsigned mode)
{
    std::string s;
    for( unsigned b : { unsigned(FIRST), unsigned(MIDDLE), unsigned(LAST), unsigned(LAST_TAIL) } ) {
        if( !(mode & b) ) continue;
        if( !s.empty() ) s += "|";
        s += b==FIRST ? "FIRST" : b==MIDDLE ? "MIDDLE" : b==LAST ? "LAST" : "LAST_TAIL";
    }
    return s.empty() ? "(none)" : s;
}

const BlockSet* block_set(Backend b, MacArith a)
{
    const Table* t = table(b);
    const unsigned i = static_cast<unsigned>(a);
    return (t && i<kMacAriths) ? t->mac[i] : nullptr;
}

unsigned mode_index(unsigned mode)
{
    const unsigned f = mode & FIRST, rest = mode & ~unsigned(FIRST);
    unsigned e = 3;
    if( rest==MIDDLE ) e = 0;
    else if( rest==LAST ) e = 1;
    else if( rest==LAST_TAIL ) e = 2;
    if( e==3 ) throw std::invalid_argument("block mode " + mode_name(mode) + ": expected FIRST combined with one of MIDDLE, LAST, LAST_TAIL");
    return (f ? 1u : 0u) + 2u*e;
}

namespace {

void check_block_d(size_t D)
{
    if( D<1 || D>kMaxGenericD ) {
        throw std::invalid_argument("block: D = " + std::to_string(D) + " operand rows per source (1.." + std::to_string(kMaxGenericD) + ")");
    }
}

template <class Fn>
Fn entry_or_throw(Fn f, const BlockSet& b, const std::string& what)
{
    if( !f ) throw std::invalid_argument(std::string(b.name) + ": no " + what + " block in the table (not instantiated)");
    return f;
}

// the K slot of the scatter and split tables (abi.h kKSlots): K = 4 slot 0, K = 8 slot 1 (R4-3b)
unsigned k_slot(size_t K, const char* kind)
{
    if( K==4 ) return 0;
    if( K==8 ) return 1;
    throw std::invalid_argument(std::string(kind) + " block: K = " + std::to_string(K) + " (the table holds K = 4 and K = 8)");
}

std::string entry_name(size_t K, bool exact, KeyAccess ka, bool derived, unsigned mode, const char* kind)
{
    return "K=" + std::to_string(K) + (exact ? " exact " : " approximate ") + name(ka) + (derived ? " derived " : " stored ")
         + mode_name(mode) + " " + kind;
}

}  // namespace

ScatterFn scatter_fn(const BlockSet& b, size_t K, KeyAccess ka, bool derived, unsigned mode, size_t D, bool exact)
{
    const unsigned ks = k_slot(K, "scatter");
    check_block_d(D);
    const unsigned mi = mode_index(mode);
    return entry_or_throw(b.scatter[ks][exact ? 0 : 1][static_cast<unsigned>(ka)][derived ? 1 : 0][mi][d_slot(D)], b,
                          entry_name(K, exact, ka, derived, mode, "scatter"));
}

SplitFn split_fn(const BlockSet& b, size_t K, KeyAccess ka, bool derived, unsigned mode, size_t D, bool exact)
{
    const unsigned ks = k_slot(K, "split");
    check_block_d(D);
    const unsigned mi = mode_index(mode);
    return entry_or_throw(b.split[ks][exact ? 0 : 1][static_cast<unsigned>(ka)][derived ? 1 : 0][mi][d_slot(D)], b,
                          entry_name(K, exact, ka, derived, mode, "split"));
}

SingleFn single_fn(const BlockSet& b, KeyAccess ka, SingleExtra e, size_t S, size_t D)
{
    if( S<1 || S>kMaxBlockS ) throw std::invalid_argument("single block: S = " + std::to_string(S) + " sources (1..4)");
    check_block_d(D);
    return entry_or_throw(b.single[static_cast<unsigned>(ka)][static_cast<unsigned>(e)][S-1][d_slot(D)], b,
                          std::string(name(ka)) + " " + name(e) + " single (S=" + std::to_string(S) + ")");
}

uint64_t block_kc(uint64_t Q, const BlockShape& b)
{
    if( b.kind!=BlockKind::SCATTER || !b.derived || !b.exact ) return 0;
    const u128 kc = bounds::derived_kc(b.K, b.D, Q, std::max<uint64_t>(b.A, 1));
    if( kc>~uint64_t(0) ) throw std::overflow_error("block_kc: (K-1) D A Q^2 = " + num(kc) + " does not fit 64 bits");
    return static_cast<uint64_t>(kc);
}

std::vector<Verdict> block_verdicts(MacArith a, unsigned sum_bits, uint64_t Q, const BlockShape& b)
{
    namespace kb = bounds;
    std::vector<Verdict> v;
    const uint64_t A = std::max<uint64_t>(b.A, 1);
    const uint64_t D = std::max<size_t>(b.D, 1);
    const uint64_t K = std::max<size_t>(b.K, 1);
    const std::string pw = "2^" + std::to_string(sum_bits);
    auto add = [&](const std::string& what, const std::string& ineq, bool holds) { v.push_back({ what, ineq, holds, "" }); };
    // the products
    if( a==MacArith::IFMA52 ) {
        add("IFMA52 products", "A Q^2 < 2^52 with A = " + std::to_string(A) + " (A Q^2 = " + num(u128(A)*Q*Q) + ")", kb::mac_ifma52_ok(Q, A));
    } else {
        add(std::string(name(a)) + " operands", "A Q <= 2^32 with A = " + std::to_string(A) + " (A Q = " + num(u128(A)*Q) + ")",
            kb::mac_u32_operands_ok(Q, A));
    }
    // the sums. R4-3b: an approximate gadget (b.exact false) has no source row: D digit rows below A Q per
    // source (bounds::block_src), and no derived K_0 (<g~^-1(c), g> = c - eps: the derivation needs c)
    const bool ex = b.exact;
    const std::string src_text = ex ? "(Q-1)^2 + (D-1)(A Q - 1)(Q-1)" : "D (A Q - 1)(Q-1)";
    const std::string apx = ex ? "" : ", approximate gadget";
    if( b.derived && !ex && b.kind!=BlockKind::SINGLE ) {
        add("derived K_0", "an exact gadget (approximate: <g^-1(c), g> = c - eps, K_0 cannot be derived)", false);
    }
    u128 out = 0;
    switch( b.kind ) {
        case BlockKind::SCATTER:
            if( b.derived && ex ) {
                const u128 kc = kb::derived_kc(K, D, Q, A);
                add("derived KC", "KC = (K-1) D A Q^2 = " + num(kc) + " < 2^62, a multiple of Q at or above (K-1) (row-0 and digit products)",
                    kc<kb::pow2(62) && kb::derived_kc_covers(K, Q, D, A, kc));
                out = kb::scatter_derived_sum(K, Q, D, A, kc);
                add("scatter output (derived K_0)", "Q - 1 + KC + (K-1) (row-0 and digit products) = " + num(out) + " < " + pw,
                    kb::below_bits(out, sum_bits));
            } else {
                out = kb::scatter_sum(K, Q, D, A, ex);
                add("scatter output" + apx, "K (" + src_text + ") = " + num(out) + " < " + pw, kb::below_bits(out, sum_bits));
            }
            break;
        case BlockKind::SPLIT: {
            const u128 p = kb::block_src(Q, D, A, ex);
            add("split P_v" + apx, src_text + " = " + num(p) + " < " + pw, kb::below_bits(p, sum_bits));
            out = kb::split_out_sum(K, Q);
            add("split output", "K (Q-1)^2 = " + num(out) + " < " + pw, kb::below_bits(out, sum_bits));
            break;
        }
        case BlockKind::SINGLE: {
            const int e = static_cast<int>(b.extra);
            out = kb::single_sum(Q, D, A, e, ex);
            add(std::string("single output (") + name(b.extra) + ")" + apx,
                src_text + (e==1 ? " + Q - 1" : e==2 ? " + (Q-1)^2" : "") + " = " + num(out) + " < " + pw,
                kb::below_bits(out, sum_bits));
            break;
        }
    }
    // p2_fixup adds a split piece's head and its predecessor's tail (partial sums of one output) with
    // helper::LazyReducer (x < 2^62), whatever the kernels' reduction
    if( b.seams && b.kind!=BlockKind::SINGLE ) {
        add("seam fix-up (LazyReducer)", "head + tail <= " + num(out) + " < 2^62", kb::below_bits(out, 62));
    }
    return v;
}

std::string block_refusal(MacArith a, unsigned sum_bits, uint64_t Q, const BlockShape& b)
{
    for( const Verdict& v : block_verdicts(a, sum_bits, Q, b) ) {
        if( !v.holds ) {
            return std::string(name(b.kind)) + " block (" + name(a) + ", K=" + std::to_string(b.K) + ", D=" + std::to_string(b.D)
                 + ", A=" + std::to_string(b.A) + (b.exact ? "" : ", approximate") + ") at Q = " + std::to_string(Q) + " (" + log2s(Q)
                 + "): " + v.what + ": " + v.inequality + " fails";
        }
    }
    return "";
}

void KeyPanel::pack(const uint64_t* const* rows, size_t nkeys, size_t D, uint64_t Q)
{
    if( nkeys==0 || D==0 ) throw std::invalid_argument("KeyPanel::pack: no keys");
    if( Q==0 || Q>(uint64_t(1) << 32) ) throw std::runtime_error("KeyPanel::pack: Q = " + std::to_string(Q) + " does not give 32-bit words");
    // check every word before anything is stored: a refused key leaves the panel as it was
    for( size_t i=0; i<nkeys*D; i++ ) {
        const uint64_t* r = rows[i];
        if( !r ) throw std::invalid_argument("KeyPanel::pack: key row " + std::to_string(i) + " is null (a released key?)");
        for( size_t k=0; k<kNttN; k++ ) {
            if( r[k]>=Q ) {
                throw std::runtime_error("KeyPanel::pack: key " + std::to_string(i / D) + " row " + std::to_string(i % D) + " slot "
                                         + std::to_string(k) + ": " + std::to_string(r[k]) + " >= Q = " + std::to_string(Q)
                                         + " (keys must be canonical)");
            }
        }
    }
    intel::hexl::AlignedVector64<uint32_t> w(nkeys*D*kNttN);
    for( size_t g=0; g<kNttN/8; g++ ) {
        uint32_t* chunk = w.data() + g*nkeys*D*8;
        for( size_t i=0; i<nkeys*D; i++ ) {
            for( size_t l=0; l<8; l++ ) chunk[i*8 + l] = static_cast<uint32_t>(rows[i][8*g + l]);
        }
    }
    w_.swap(w);
    keys_ = nkeys;
    D_ = D;
}


//---------------------------
//   R4-2b: the MAC plan of a ring
//---------------------------

const char* name(MacLayer l)
{
    switch( l ) {
        case MacLayer::P2_FIRST:          return "P2 layer 0";
        case MacLayer::P2_FIRST_DERIVED:  return "P2 layer 0 (K_0 derived)";
        case MacLayer::P2_MIDDLE:         return "P2 layers m>=1";
        case MacLayer::P2_MIDDLE_DERIVED: return "P2 layers m>=1 (K_0 derived)";
        case MacLayer::SINGLE_NONE:       return "ksk_aut steps";
        case MacLayer::SINGLE_ADD:        return "CMux steps";
        case MacLayer::SINGLE_MUL:        return "sign step";
    }
    return "?";
}

namespace {

// the reduction of a block set and the moduli it takes ("" if Q is one of them); the sums' input bound is
// the set's sum_bits (block_verdicts)
std::string reduction_refusal(const BlockSet& b, uint64_t Q)
{
    if( b.arith==MacArith::SCALAR ) return bounds::lazy_reducer_ok(Q) ? "" : "the scalar reduction: 2^11 < Q < 2^31 fails";
    if( b.sum_bits>=63 )            return bounds::split52_ok(Q) ? "" : "Split52: Q < 2^39 fails";
    return bounds::doublemullo_ok(Q) ? "" : "DoubleMullo: 3*2^10 < Q < 2^31 fails";
}

bool is_p2(MacLayer l) { return static_cast<unsigned>(l)<=static_cast<unsigned>(MacLayer::P2_MIDDLE_DERIVED); }

BlockKind kind_of(MacLayer l)
{
    if( l==MacLayer::P2_FIRST || l==MacLayer::P2_FIRST_DERIVED ) return BlockKind::SPLIT;
    return is_p2(l) ? BlockKind::SCATTER : BlockKind::SINGLE;
}

}  // namespace

namespace {

// the forward output mode of the digit rows a step may take, with their bound A in units of Q
struct FwdChoice { FwdMode f; uint64_t A; };

// the mode of table slot mi (abi.h kBlockModes; the inverse of mode_index)
unsigned mode_of_slot(unsigned mi)
{
    return ((mi & 1u) ? FIRST : 0u) | ((mi >> 1)==0 ? MIDDLE : (mi >> 1)==1 ? LAST : LAST_TAIL);
}

// R4-3b (critique F1 of the S4b review): "" when the set's table holds the entry of every block mode a P2 layer of this
// shape runs (scatter or split: the K slot, the exactness, PanelU32 keys, the K_0 form, the six modes, D's slot), else what
// is missing. A null entry (the K = 8 or approximate entries with K_0 derived, the K = 8 split) refuses the set here, so
// that the layer is planned on the reference body instead of failing at the lookup
std::string entry_refusal(const BlockSet& s, const BlockShape& b)
{
    if( b.kind==BlockKind::SINGLE ) return "";
    const char* kind = b.kind==BlockKind::SPLIT ? "split" : "scatter";
    if( b.K!=4 && b.K!=8 ) return std::string(kind) + " block: K = " + std::to_string(b.K) + " (the table holds K = 4 and K = 8)";
    if( b.D<1 || b.D>kMaxGenericD ) return std::string(kind) + " block: D = " + std::to_string(b.D) + " (1.." + std::to_string(kMaxGenericD) + ")";
    const unsigned ks = b.K==4 ? 0u : 1u, ex = b.exact ? 0u : 1u, ka = static_cast<unsigned>(KeyAccess::PanelU32), der = b.derived ? 1u : 0u;
    for( unsigned mi=0; mi<kBlockModes; mi++ ) {
        const bool null = b.kind==BlockKind::SPLIT ? s.split[ks][ex][ka][der][mi][d_slot(b.D)]==nullptr
                                                   : s.scatter[ks][ex][ka][der][mi][d_slot(b.D)]==nullptr;
        if( null ) {
            return "no " + entry_name(b.K, b.exact, KeyAccess::PanelU32, b.derived, mode_of_slot(mi), kind) + " block in the table (not instantiated)";
        }
    }
    return "";
}

// One step of the plan (a layer type, or R4-3b a P2 shape): the refusals that hold for every block set, then the selection
// of plan_mac (the first block set in the back end's order, with the laziest forward mode, whose every bound holds; for P2
// layers also the table entries). b carries the shape (kind, K, D, K_0 form, extra term, seams, exactness); `generic`
// whether D runs the runtime-D body in every entry.
void plan_step(MacStep& st, BlockShape b, Backend resolved, size_t N, bool p2, bool aut_reversal,
               const std::vector<const BlockSet*>& sets, const std::vector<FwdChoice>& modes, uint64_t Q, bool generic)
{
    st.D = b.D;
    st.K = b.K;
    st.exact = b.exact;
    if( resolved==Backend::HEXL ) { st.why = "the hexl back end"; return; }
    if( N!=kNttN ) { st.why = "N = " + std::to_string(N) + ": the blocks serve the accumulator ring N = 1024 only"; return; }
    if( b.D<1 || b.D>kMaxGenericD ) {
        st.why = "D = " + std::to_string(b.D) + " operand rows per source: the blocks take 1.." + std::to_string(kMaxGenericD);
        return;
    }
    if( p2 && !aut_reversal ) {
        st.why = "the automorphism is not the reversal of the slots (NttTables::aut_is_reversal): the lane-reversed reads of "
                 "the wrapped sources do not apply";
        return;
    }
    if( sets.empty() ) { st.why = "no block set of the " + std::string(name(resolved)) + " back end runs here"; return; }
    std::string refusals;   // the most permissive form (CANON digit rows) of each set that fails
    for( const BlockSet* s : sets ) {
        const std::string rr = reduction_refusal(*s, Q);
        if( !rr.empty() ) { refusals += std::string(refusals.empty() ? "" : "; ") + s->name + ": " + rr; continue; }
        const std::string er = entry_refusal(*s, b);
        if( !er.empty() ) { refusals += std::string(refusals.empty() ? "" : "; ") + s->name + ": " + er; continue; }
        std::string last;
        for( const FwdChoice& md : modes ) {
            b.A = md.A;
            last = block_refusal(s->arith, s->sum_bits, Q, b);
            if( !last.empty() ) continue;
            st.path = MacPath::BLOCKED;
            st.set = s;
            st.fwd = md.f;
            st.A = md.A;
            st.kc = block_kc(Q, b);
            st.generic = generic;
            st.verdicts = block_verdicts(s->arith, s->sum_bits, Q, b);
            break;
        }
        if( st.path==MacPath::BLOCKED ) break;
        refusals += std::string(refusals.empty() ? "" : "; ") + s->name + ": " + last;
        for( const Verdict& v : block_verdicts(s->arith, s->sum_bits, Q, b) ) if( !v.holds ) st.verdicts.push_back(v);
    }
    if( st.path!=MacPath::BLOCKED ) st.why = "every block refused: " + refusals;
}

}  // namespace

std::string name(const P2Shape& s)
{
    return std::string(s.first ? "first" : "middle") + " K=" + std::to_string(s.K) + " D=" + std::to_string(s.D)
         + (s.exact ? " exact" : " approximate") + (s.derived ? " (K_0 derived)" : "");
}

MacPlan plan_mac(Backend resolved, const Caps& caps, uint64_t Q, size_t N, const Shape& shape, NttEngine ntt)
{
    MacPlan m;
    m.backend = resolved;
    m.Q = Q;
    m.ntt = ntt;
    if( Q>=2 ) m.red = make_red_data(Q);
    // the block sets of the back end that this CPU and this binary run, in the order they are tried
    std::vector<const BlockSet*> sets;
    auto take = [&](Backend b, MacArith a, bool runs) {
        if( !runs ) return;
        if( const BlockSet* s = block_set(b, a) ) sets.push_back(s);
    };
    switch( resolved ) {
        case Backend::IFMA:
            take(Backend::IFMA, MacArith::IFMA52, caps.hw_ifma() && caps.built_ifma);
            take(Backend::IFMA, MacArith::U32, caps.hw_ifma() && caps.built_ifma);
            break;
        case Backend::AVX512: take(Backend::AVX512, MacArith::U32, caps.hw_avx512() && caps.built_avx512); break;
        case Backend::SCALAR: take(Backend::SCALAR, MacArith::SCALAR, true); break;
        default: break;
    }
    // the forward output modes of the engine that decomposes, laziest first, with the digit rows' bound A in
    // units of Q: the kernel engines' RAW (21), TWO_Q (2), CANON; HEXL's forward has output factors 4 and 1 only
    std::vector<FwdChoice> modes;
    if( ntt==NttEngine::HEXL ) modes = { { FwdMode::RAW, 4 }, { FwdMode::CANON, 1 } };
    else                       modes = { { FwdMode::RAW, bounds::kFwdRawBound }, { FwdMode::TWO_Q, 2 }, { FwdMode::CANON, 1 } };
    const size_t L_single = std::max(shape.L_acc, shape.L_aut);

    for( unsigned i=0; i<kMacLayers; i++ ) {
        const MacLayer l = static_cast<MacLayer>(i);
        BlockShape b;
        b.kind = kind_of(l);
        if( is_p2(l) ) {
            b.K = 4;
            b.D = shape.L_acc;
            b.derived = l==MacLayer::P2_FIRST_DERIVED || l==MacLayer::P2_MIDDLE_DERIVED;
            b.seams = true;   // every P2 layer may run split pieces (threads, the [threads] tests): p2_fixup's sums too
        } else {
            b.K = 1;
            b.D = L_single;
            b.extra = static_cast<SingleExtra>(i - static_cast<unsigned>(MacLayer::SINGLE_NONE));
            b.seams = false;
        }
        plan_step(m.step[i], b, resolved, N, is_p2(l), shape.aut_reversal, sets, modes, Q, generic_d(b.D));
    }
    // R4-3b: the schedule's P2 shapes, each with its K, D, exactness and K_0 form passed explicitly to the bound checks and
    // the table lookups (BlockShape::exact defaults to true: an approximate layer checked as exact could take a lazier mode
    // than its sums allow, critique F6 of the S4b review). The own-D bodies of R4-3b's entries (K = 8, approximate gadgets)
    // are D = 3 and 4 only (include/kernels/impl.h entry_d; critique F2): every other D runs the runtime-D body
    for( const P2Shape& p : shape.p2_shapes ) {
        BlockShape b;
        b.kind = p.first ? BlockKind::SPLIT : BlockKind::SCATTER;
        b.K = p.K;
        b.D = p.D;
        b.derived = p.derived;
        b.exact = p.exact;
        b.seams = true;
        const bool generic = (p.K==8 || !p.exact) ? (p.D!=3 && p.D!=4) : generic_d(p.D);
        MacStep st;
        plan_step(st, b, resolved, N, true, shape.aut_reversal, sets, modes, Q, generic);
        m.shape_steps.emplace_back(p, std::move(st));
    }
    return m;
}

std::string MacPlan::line(bool p2_build, bool derived_build) const
{
    if( backend==Backend::HEXL ) return "MAC helper.h (u32 products, LazyReducer): the reference bodies of every layer type";
    // the build's layer types first (with every verdict), then the other K_0 form of the P2 layers (the tests')
    std::vector<MacLayer> full, brief;
    if( p2_build ) {
        full.push_back(p2(true, derived_build));
        full.push_back(p2(false, derived_build));
    }
    full.push_back(MacLayer::SINGLE_ADD);
    full.push_back(MacLayer::SINGLE_NONE);
    full.push_back(MacLayer::SINGLE_MUL);
    for( bool d : { false, true } ) {
        for( bool f : { true, false } ) {
            const MacLayer l = p2(f, d);
            if( std::find(full.begin(), full.end(), l)==full.end() ) brief.push_back(l);
        }
    }
    auto step_text = [&](MacLayer l) {
        const MacStep& st = at(l);
        std::string t = std::string(name(l)) + ": ";
        if( st.path!=MacPath::BLOCKED ) return t + "reference body (" + st.why + ")";
        t += std::string(name(kind_of(l))) + " blocks " + st.set->name + ", keys " + (is_p2(l) ? "u32 panels" : "8-byte rows")
           + ", digit rows " + name(st.fwd) + " (below " + std::to_string(st.A) + "Q)";
        if( st.kc ) t += ", KC=(K-1)DAQ^2=" + num(st.kc);
        if( st.generic ) t += ", WARNING: D=" + std::to_string(st.D) + " runs the generic runtime-D body (correct, slower)";
        return t;
    };
    std::string s = "MAC per layer type: ";
    for( size_t i=0; i<full.size(); i++ ) s += (i ? "; " : "") + step_text(full[i]);
    s += "; tests only: ";
    for( size_t i=0; i<brief.size(); i++ ) s += (i ? "; " : "") + step_text(brief[i]);
    s += "; S=" + std::to_string(kBlockS) + " sources per block, pieces aligned to min(4,M) sources (par::layer_align(4,K,M)), "
         "wrapped sources read lane-reversed (row 0 copied)";
    // R4-3b (Stack A): the schedule's P2 shapes that the layer types above do not serve, each with its own step: K = 8 layers
    // in blocks of S = 8 sources (pieces aligned to min(8,M) sources), approximate gadgets without the row-0 copy (every row
    // a digit row, read lane-reversed). Absent for today's layout (the line above is then S3b's, unchanged)
    if( !shape_steps.empty() ) {
        s += "; schedule shapes (R4-3b): ";
        for( size_t i=0; i<shape_steps.size(); i++ ) {
            const P2Shape& p = shape_steps[i].first;
            const MacStep& st = shape_steps[i].second;
            s += (i ? "; " : "") + name(p) + ": ";
            if( st.path!=MacPath::BLOCKED ) { s += "reference body (" + st.why + ")"; continue; }
            const size_t S = p.K==8 ? kBlockS8 : kBlockS;
            s += std::string(p.first ? "split" : "scatter") + " blocks " + st.set->name + ", keys u32 panels, digit rows " + name(st.fwd)
               + " (below " + std::to_string(st.A) + "Q), S=" + std::to_string(S) + " sources per block, pieces aligned to min("
               + std::to_string(std::max<size_t>(S, p.K)) + ",M) sources" + (p.exact ? "" : ", no row-0 copy (every row a digit row)");
            if( st.kc ) s += ", KC=(K-1)DAQ^2=" + num(st.kc);
            if( st.generic ) s += ", WARNING: D=" + std::to_string(st.D) + " runs the generic runtime-D body (correct, slower)";
        }
    }
    s += " | MAC bounds:";
    for( MacLayer l : full ) {
        const MacStep& st = at(l);
        if( st.verdicts.empty() ) continue;
        s += std::string(" ") + name(l) + ":";
        for( size_t i=0; i<st.verdicts.size(); i++ ) {
            s += std::string(i ? ";" : "") + " " + st.verdicts[i].what + " " + st.verdicts[i].inequality + " " + yes(st.verdicts[i].holds);
        }
        s += ".";
    }
    for( const auto& [p, st] : shape_steps ) {
        if( st.verdicts.empty() ) continue;
        s += " " + name(p) + ":";
        for( size_t i=0; i<st.verdicts.size(); i++ ) {
            s += std::string(i ? ";" : "") + " " + st.verdicts[i].what + " " + st.verdicts[i].inequality + " " + yes(st.verdicts[i].holds);
        }
        s += ".";
    }
    return s;
}

}  // namespace kern

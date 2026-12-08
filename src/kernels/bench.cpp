//---------------------------------------------------------------------------
//   R4-2b: the hot micro-benchmark of the blocks of the MAC (kern::bench_blocks)
//
//   An ordinary TU of the library (the library's flags, like dispatch.cpp; not
//   a kernel TU): its reference loops call helper.h as the reference bodies do
//   (src/P2.cpp, src/NTRU.cpp) and are compiled as they are (-march=native),
//   so that the profile report's reference figure is that code's. The blocks
//   run through the kernel tables. One block's rows and keys stay in L1/L2:
//   a hot micro-benchmark, not the bootstrap's in-situ cost. R4-3b adds the
//   K = 8 (S = 8) scatter block of an approximate gadget.
//---------------------------------------------------------------------------

#include <algorithm>
#include <cassert>
#include <chrono>
#include <functional>
#include <random>
#include "Param.h"
#include "helper.h"
#include "kernels/Kernels.h"

namespace kern {

std::vector<BlockBenchRow> bench_blocks(uint64_t Q, size_t D, size_t reps, size_t iters)
{
    std::vector<BlockBenchRow> out;
    const size_t NN = kNttN, S = kBlockS, K = 4;
    if( D<1 || D>kMaxGenericD || !bounds::lazy_reducer_ok(Q) || reps==0 || iters==0 ) return out;
    const helper::LazyReducer red(Q);
    const RedData rd = make_red_data(Q);
    std::mt19937_64 gen(4321);
    auto rows = [&](size_t r) { intel::hexl::AlignedVector64<uint64_t> v(r*NN); for( auto& x : v ) x = gen() % Q; return v; };
    auto src = rows(S), dig = rows(S*(D>1 ? D - 1 : 1)), keys = rows(K*D), mono = rows(2*S), add = rows(S);
    intel::hexl::AlignedVector64<uint64_t> ring(K*NN, 0), P(K*NN, 0), carry(3*NN, 0), res(S*NN, 0);
    std::vector<const uint64_t*> krow(K*D);
    for( size_t i=0; i<K*D; i++ ) krow[i] = keys.data() + i*NN;
    KeyPanel panel;
    panel.pack(krow.data(), K, D, Q);
    const uint64_t* a[kBlockS*kMaxGenericD];
    for( size_t s=0; s<S; s++ ) {
        a[s*D] = src.data() + s*NN;
        for( size_t d=1; d<D; d++ ) a[s*D + d] = dig.data() + (s*(D - 1) + d - 1)*NN;
    }
    uint64_t* outs[kBlockS];
    uint64_t* rr[kBlockS];
    const uint64_t* adds[kBlockS];
    const uint64_t* mps[kBlockS];
    const uint64_t* mns[kBlockS];
    uint64_t* cr[3] = { carry.data(), carry.data() + NN, carry.data() + 2*NN };
    for( size_t s=0; s<S; s++ ) {
        outs[s] = src.data() + s*NN; rr[s] = res.data() + s*NN; adds[s] = add.data() + s*NN;
        mps[s] = mono.data() + 2*s*NN; mns[s] = mono.data() + (2*s + 1)*NN;
    }
    // the reference work of S interior sources (stored K_0; every row canonical before and after)
    const uint64_t* b[helper::kMaxTerms];
    auto ref_scatter = [&]() {   // p2_mid_piece: K inner_product_accum into the ring rows, reduce_row into the source
        for( size_t s=0; s<S; s++ ) {
            for( size_t v=0; v<K; v++ ) {
                for( size_t d=0; d<D; d++ ) b[d] = krow[v*D + d];
                helper::inner_product_accum(ring.data() + ((s + v) % K)*NN, a + s*D, b, D, NN, v==K-1);
            }
            helper::reduce_row(outs[s], ring.data() + (s % K)*NN, NN, red);
        }
    };
    auto ref_split = [&]() {     // p2_first_piece: K reduced P_v, the monomial products, reduce_row, the carry
        for( size_t s=0; s<S; s++ ) {
            for( size_t v=0; v<K; v++ ) {
                for( size_t d=0; d<D; d++ ) b[d] = krow[v*D + d];
                helper::inner_product_lazy(P.data() + v*NN, a + s*D, b, D, nullptr, NN, red);
            }
            const uint64_t* m2[2] = { mps[s], mns[s] };
            const uint64_t* p01[2] = { P.data(), P.data() + NN };
            const uint64_t* p23[2] = { P.data() + 2*NN, P.data() + 3*NN };
            helper::inner_product_accum(ring.data(), m2, p01, 2, NN, false);
            helper::reduce_row(outs[s], ring.data(), NN, red);
            helper::inner_product_accum(ring.data(), m2, p23, 2, NN, true);
        }
    };
    auto ref_single = [&]() {    // ep_ntt's CMux step: inner_product_lazy with the addend
        for( size_t s=0; s<S; s++ ) helper::inner_product_lazy(rr[s], a + s*D, krow.data(), D, adds[s], NN, red);
    };
    const Caps caps = detect();
    std::vector<const BlockSet*> sets;
    if( const BlockSet* x = block_set(Backend::SCALAR, MacArith::SCALAR) ) sets.push_back(x);
    if( caps.hw_avx512() && caps.built_avx512 ) if( const BlockSet* x = block_set(Backend::AVX512, MacArith::U32) ) sets.push_back(x);
    if( caps.hw_ifma() && caps.built_ifma ) {
        if( const BlockSet* x = block_set(Backend::IFMA, MacArith::IFMA52) ) sets.push_back(x);
        if( const BlockSet* x = block_set(Backend::IFMA, MacArith::U32) ) sets.push_back(x);
    }
    auto timed = [&](const std::function<void()>& f, size_t srcs) {   // us per source of `iters` calls of srcs sources
        const auto t0 = std::chrono::steady_clock::now();
        for( size_t i=0; i<iters; i++ ) f();
        return std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count()/static_cast<double>(iters*srcs);
    };
    auto median = [](std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size()/2]; };
    for( int kind=0; kind<3; kind++ ) {
        BlockBenchRow row;
        row.label = kind==0 ? "scatter MIDDLE (PanelU32)" : kind==1 ? "split MIDDLE, layer 0 (PanelU32)" : "single + addend (RowsU64)";
        BlockShape sh;
        sh.kind = kind==0 ? BlockKind::SCATTER : kind==1 ? BlockKind::SPLIT : BlockKind::SINGLE;
        sh.K = kind==2 ? 1 : K; sh.D = D; sh.A = 1; sh.extra = SingleExtra::ADD; sh.seams = false;
        std::vector<std::function<void()>> fns;
        fns.push_back(kind==0 ? std::function<void()>(ref_scatter) : kind==1 ? std::function<void()>(ref_split) : std::function<void()>(ref_single));
        std::vector<std::string> names;
        for( const BlockSet* bs : sets ) {
            const std::string why = block_refusal(bs->arith, bs->sum_bits, Q, sh);
            if( !why.empty() ) { row.skipped += std::string(row.skipped.empty() ? "" : "; ") + bs->name + " refused at this Q"; continue; }
            names.push_back(bs->name);
            if( kind==0 ) {
                const ScatterFn f = scatter_fn(*bs, K, KeyAccess::PanelU32, false, MIDDLE, D);
                fns.push_back([&, f]() {
                    ScatterArgs A{};
                    A.a = a; A.panel = panel.data(); A.merged = panel.data(); A.outs = outs; A.carry_in = cr; A.carry_out = cr;
                    A.D = static_cast<uint32_t>(D);
                    f(&A, &rd);
                });
            } else if( kind==1 ) {
                const SplitFn f = split_fn(*bs, K, KeyAccess::PanelU32, false, MIDDLE, D);
                fns.push_back([&, f]() {
                    SplitArgs A{};
                    A.a = a; A.panel = panel.data(); A.merged = panel.data(); A.mono_pos = mps; A.mono_neg = mns; A.outs = outs;
                    A.carry_in = cr; A.carry_out = cr; A.D = static_cast<uint32_t>(D);
                    f(&A, &rd);
                });
            } else {
                const SingleFn f = single_fn(*bs, KeyAccess::RowsU64, SingleExtra::ADD, S, D);
                fns.push_back([&, f]() {
                    SingleArgs A{};
                    A.a = a; A.keys = krow.data(); A.add = adds; A.outs = rr; A.D = static_cast<uint32_t>(D); A.S = static_cast<uint32_t>(S);
                    f(&A, &rd);
                });
            }
        }
        std::vector<std::vector<double>> t(fns.size());
        for( auto& f : fns ) for( int i=0; i<20; i++ ) f();   // warm-up
        for( size_t r=0; r<reps; r++ ) for( size_t j=0; j<fns.size(); j++ ) t[j].push_back(timed(fns[j], S));
        row.ref_us = median(t[0]);
        for( size_t j=1; j<fns.size(); j++ ) row.sets.push_back({ names[j-1], median(t[j]) });
        out.push_back(row);
    }

    // R4-3b: the K = 8 scatter MIDDLE block (S = 8 sources) of an approximate gadget with D8 = D - 1 digit rows per
    // source (the A<D> layer of a D-digit gadget: no source row, the outputs separate from the operand rows), against
    // the reference body's MAC of that layer (p2_mid_piece<8> through mac_operands: K inner_product_accum of the D8
    // digit rows into the ring rows, reduce_row into the output)
    if( D>=2 ) {
        const size_t S8 = kBlockS8, K8 = 8, K81 = K8 - 1, D8 = D - 1;
        auto dig8 = rows(S8*D8), keys8 = rows(K8*D8), out8 = rows(S8);
        intel::hexl::AlignedVector64<uint64_t> ring8(K8*NN, 0), carry8(K81*NN, 0);
        std::vector<const uint64_t*> krow8(K8*D8), a8(S8*D8);
        for( size_t i=0; i<K8*D8; i++ ) krow8[i] = keys8.data() + i*NN;
        for( size_t i=0; i<S8*D8; i++ ) a8[i] = dig8.data() + i*NN;
        KeyPanel panel8;
        panel8.pack(krow8.data(), K8, D8, Q);
        uint64_t* outs8[kBlockS8];
        uint64_t* cr8[8];
        for( size_t s=0; s<S8; s++ ) outs8[s] = out8.data() + s*NN;
        for( size_t u=0; u<K81; u++ ) cr8[u] = carry8.data() + u*NN;
        auto ref_scatter8 = [&]() {
            for( size_t s=0; s<S8; s++ ) {
                for( size_t v=0; v<K8; v++ ) {
                    for( size_t d=0; d<D8; d++ ) b[d] = krow8[v*D8 + d];
                    helper::inner_product_accum(ring8.data() + ((s + v) % K8)*NN, a8.data() + s*D8, b, D8, NN, v==K81);
                }
                helper::reduce_row(outs8[s], ring8.data() + (s % K8)*NN, NN, red);
            }
        };
        BlockBenchRow row;
        row.label = "scatter MIDDLE K=8 S=8, approximate D=" + std::to_string(D8) + " (PanelU32)";
        BlockShape sh;
        sh.kind = BlockKind::SCATTER; sh.K = K8; sh.D = D8; sh.A = 1; sh.seams = false; sh.exact = false;
        std::vector<std::function<void()>> fns;
        std::vector<std::string> names;
        fns.push_back(ref_scatter8);
        for( const BlockSet* bs : sets ) {
            const std::string why = block_refusal(bs->arith, bs->sum_bits, Q, sh);
            if( !why.empty() ) { row.skipped += std::string(row.skipped.empty() ? "" : "; ") + bs->name + " refused at this Q"; continue; }
            names.push_back(bs->name);
            const ScatterFn f = scatter_fn(*bs, K8, KeyAccess::PanelU32, false, MIDDLE, D8, false);
            fns.push_back([&, f]() {
                ScatterArgs A{};
                A.a = a8.data(); A.panel = panel8.data(); A.merged = panel8.data(); A.outs = outs8; A.carry_in = cr8; A.carry_out = cr8;
                A.D = static_cast<uint32_t>(D8);
                f(&A, &rd);
            });
        }
        std::vector<std::vector<double>> t(fns.size());
        for( auto& f : fns ) for( int i=0; i<20; i++ ) f();   // warm-up
        for( size_t r=0; r<reps; r++ ) for( size_t j=0; j<fns.size(); j++ ) t[j].push_back(timed(fns[j], S8));
        row.ref_us = median(t[0]);
        for( size_t j=1; j<fns.size(); j++ ) row.sets.push_back({ names[j-1], median(t[j]) });
        out.push_back(row);
    }
    return out;
}

}  // namespace kern

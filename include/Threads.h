#ifndef THREADS_H_
#define THREADS_H_

//---------------------------------------------------------------------------
//   R4-5: thread helpers and the piece planner of the one-hot layers
//
//   One bootstrap is divided into work units that never share a written row:
//     - pieces of a P2 layer (this planner): contiguous sources of one
//       residue class; a piece that is not a whole class leaves K-1 head and
//       K-1 tail rows ("seams") that are added after the pieces are done;
//     - row ranges of the row-parallel stages (split_range): the P0 sign step
//       and CMux layers, the odd 1-bit P2 layer, the finalize rows, and the
//       index range i < N of the external key switch.
//   Every row is computed by the same code whatever the division, and every
//   split sum is a sub-sum of the same non-negative integers as the serial
//   loop's, so all outputs are bit-identical for any division (partial-sum
//   lemma, design_threads 3.1). A division into one owner (P = 1) is the
//   serial code: every piece is a whole class, layer 0 included.
//
//   Without OpenMP every helper reports one thread (thread 0 of a team of 1).
//---------------------------------------------------------------------------

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace par {

// how owners are dealt to threads (OpenMP builds; the output is the same either way)
enum class Sched : uint8_t { Dynamic, Static };

inline int thread_id() {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

// size of the team that runs the current region: the ACTUAL team, which may be smaller than the
// requested thread count (nested regions, OMP_THREAD_LIMIT); work is dealt over this (rule R7)
inline int team_size() {
#ifdef _OPENMP
    return omp_get_num_threads();
#else
    return 1;
#endif
}

inline int max_threads() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

inline bool in_parallel() {
#ifdef _OPENMP
    return omp_in_parallel()!=0;
#else
    return false;
#endif
}

// A piece: sources [i0, i1) of residue class r of a layer with w classes of M = n/w sources each
// (source i of class r is row r + i w).
//   whole: [i0, i1) = [0, M); it runs the serial loop of its class unchanged.
//   pred:  for a piece that is not whole, the piece of the same class that ends where this one
//          starts (at i0, or at M when i0 == 0: the class's last piece holds the wrapped terms);
//          for a whole piece, the piece itself.
//   seam:  for a piece that is not whole, its seam slot (head and tail rows); unused otherwise.
struct Piece {
    uint32_t r = 0, i0 = 0, i1 = 0;
    uint32_t pred = 0;
    uint32_t seam = 0;
    bool whole = true;
};

// The pieces of one layer for P owners. Pieces are stored owner by owner; the owners' ranges are
// contiguous and increasing in the class-major source order x = r M + i, so the whole array is
// sorted by x and the pieces of one class are adjacent.
struct LayerPlan {
    size_t n = 0, w = 0, M = 0, A = 0;
    int P = 1;
    std::vector<Piece> pieces;
    std::vector<uint32_t> first;   // pieces of owner o: [first[o], first[o+1])
    size_t seams = 0;              // pieces that are not whole classes (one seam slot each)

    bool matches(size_t n_, size_t w_, int P_, size_t A_) const { return n==n_ && w==w_ && P==P_ && A==A_; }
    size_t x_of(const Piece& pc) const { return static_cast<size_t>(pc.r)*M + pc.i0; }   // first source, class-major
};

// Alignment of the cut points of a layer (critique_correctness F5): A = min(max(S, K), M), with S
// the block size of the layer's kernel (4 today; 8 for K = 8) and K = 2^k the layer's one-hot keys.
// Every piece is then a whole number of blocks, and A >= K - 1 makes a seam involve exactly two
// pieces (a split piece has at least K - 1 sources, so all first contributions to its head and
// tail rows come from its own sources).
inline size_t layer_align(size_t S, size_t K, size_t M) { return std::min(std::max(S, K), M); }

inline bool is_pow2(size_t x) { return x && !(x & (x-1)); }

// Cut the n sources of a layer (w classes of M = n/w, class-major order) into P contiguous owner
// ranges of about n/P sources: cut point t is floor(n t / P) rounded to a multiple of A (half up),
// cut[0] = 0, cut[P] = n. Each range is cut again at class boundaries into pieces. Because A
// divides M, every cut point, and so every piece, is a multiple of A sources. Owners may be empty
// (P > n/A). Range sizes differ by at most A; with P | n/A they are all n/P.
inline LayerPlan plan_layer(size_t n, size_t w, int P, size_t A)
{
    if( !is_pow2(n) || !is_pow2(w) || w>n || !is_pow2(A) || A>n/w || P<1 ) {
        throw std::invalid_argument("plan_layer: needs powers of two n, w <= n and A <= M = n/w, and P >= 1 (got n="
                                    + std::to_string(n) + " w=" + std::to_string(w) + " P=" + std::to_string(P)
                                    + " A=" + std::to_string(A) + ")");
    }
    LayerPlan p;
    p.n = n; p.w = w; p.M = n/w; p.A = A; p.P = P;
    const size_t M = p.M;
    std::vector<size_t> cut(static_cast<size_t>(P)+1);
    for( int t=0; t<=P; t++ ) {
        size_t x = (n*static_cast<size_t>(t)) / static_cast<size_t>(P);
        x = ((x + A/2) / A) * A;
        cut[t] = std::min(x, n);
    }
    cut[0] = 0; cut[P] = n;
    for( int t=1; t<=P; t++ ) cut[t] = std::max(cut[t], cut[t-1]);

    p.first.assign(static_cast<size_t>(P)+1, 0);
    for( int t=0; t<P; t++ ) {
        p.first[t] = static_cast<uint32_t>(p.pieces.size());
        size_t x = cut[t];
        while( x<cut[t+1] ) {
            const size_t r = x / M, i0 = x % M;
            const size_t y = std::min((r+1)*M, cut[t+1]);
            Piece pc;
            pc.r  = static_cast<uint32_t>(r);
            pc.i0 = static_cast<uint32_t>(i0);
            pc.i1 = static_cast<uint32_t>(i0 + (y-x));
            pc.whole = (pc.i0==0 && pc.i1==M);
            p.pieces.push_back(pc);
            x = y;
        }
    }
    p.first[P] = static_cast<uint32_t>(p.pieces.size());

    // seam slots and predecessors: the pieces are sorted by x, so the pieces of a class form a run;
    // pred of a split piece is the one before it in the run, or (i0 == 0) the run's last piece
    for( size_t a=0; a<p.pieces.size(); ) {
        size_t b = a;
        while( b<p.pieces.size() && p.pieces[b].r==p.pieces[a].r ) b++;
        for( size_t c=a; c<b; c++ ) {
            Piece& pc = p.pieces[c];
            if( pc.whole ) { pc.pred = static_cast<uint32_t>(c); continue; }
            pc.seam = static_cast<uint32_t>(p.seams++);
            pc.pred = static_cast<uint32_t>(pc.i0==0 ? b-1 : c-1);
        }
        a = b;
    }
    return p;
}

// [begin, end) of owner t when `total` items are split into T contiguous ranges
inline void split_range(size_t total, int T, int t, size_t& begin, size_t& end) {
    begin = (total*static_cast<size_t>(t)) / static_cast<size_t>(T);
    end   = (total*static_cast<size_t>(t+1)) / static_cast<size_t>(T);
}

}  // namespace par

#endif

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
//
//   OpenMP runtime (THREADS >= 2 builds): one parallel region per stage
//   (BootContext, include/NTRU.h). Inside a region the rules of
//   design_threads 3.2 hold: one writer per row per stage, whole rows only,
//   no floating-point or atomic reduction across threads, no random number
//   (assert_serial), shared Polys through const access only, no exception
//   leaves a region (guarded, rethrow_first), work dealt over the ACTUAL
//   team (deal), and no thread-dependent code path.
//---------------------------------------------------------------------------

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>
#include <sched.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// OpenMP directives that vanish without OpenMP (no unknown-pragma warnings in serial builds):
// PAR_OMP(parallel num_threads(T) if(T>1)) is #pragma omp parallel num_threads(T) if(T>1)
#ifdef _OPENMP
#define PAR_PRAGMA_(x) _Pragma(#x)
#define PAR_OMP(...) PAR_PRAGMA_(omp __VA_ARGS__)
#else
#define PAR_OMP(...)
#endif

namespace par {

// how owners are dealt to threads (OpenMP builds; the output is the same either way)
enum class Sched : uint8_t { Dynamic, Static };

inline const char* sched_name(Sched s) { return s==Sched::Dynamic ? "dynamic" : "static"; }

// Most threads of one bootstrap: CMake refuses a larger THREADS; OMP_NUM_THREADS and set_threads()
// are capped here.
constexpr int kMaxThreads = 1024;

// Rows per unit of the row-parallel stages under the dynamic schedule (P0 sign step and CMux layers,
// the odd 1-bit P2 layer, the finalize rows): the wrapped CMux rows cost about twice as much, and
// chunks of 16 rows dealt one at a time absorb that and the machine's noise (design_threads 5.4).
constexpr size_t kRowChunk = 16;

// true in builds with OpenMP (THREADS >= 2)
constexpr bool openmp_build() {
#ifdef _OPENMP
    return true;
#else
    return false;
#endif
}

// true where a bootstrap may run on several threads: OpenMP builds without ENABLE_PROFILE (the
// profile counters are global and not thread-safe, so profiled bootstraps run on one thread)
constexpr bool threads_enabled() {
#if defined(_OPENMP) && !defined(ENABLE_PROFILE)
    return true;
#else
    return false;
#endif
}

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

// The team an (empty) region of T threads gets here and now: T, unless OMP_THREAD_LIMIT, OMP_DYNAMIC
// (which follows the machine's load) or an enclosing region gives fewer; 1 without OpenMP. For the
// reports only: every stage deals its work over the actual team of its own region (rule R7).
inline int probe_team(int T) {
    int team = 1;
    (void)T;
    PAR_OMP(parallel num_threads(T) if(T>1))
    {
        if( thread_id()==0 ) team = team_size();
    }
    return team;
}

// R4-2 (C5; the R4-5 timing's finding F-T1): the CPUs a region of T threads may run on, the union of
// its threads' affinity masks, each read by the thread itself inside the region (sched_getaffinity(0)
// is the calling thread's mask). Under OMP_PROC_BIND libgomp binds every thread to its place, the
// initial thread at start-up already, so the main thread's own mask (one place, e.g. one core with
// OMP_PLACES=cores) says nothing about the team; the union counts the places the team is spread over.
// A process confined to fewer CPUs (taskset -c 0) gives every thread that mask, so the union is small
// and the report still warns. Without OpenMP, or for one thread: the calling thread's mask. 0 if a
// mask cannot be read. For the reports only.
inline int team_cpus(int T) {
    cpu_set_t all;
    CPU_ZERO(&all);
    bool ok = true;
    (void)T;
    PAR_OMP(parallel num_threads(T) if(T>1))
    {
        cpu_set_t mine;
        CPU_ZERO(&mine);
        const bool got = sched_getaffinity(0, sizeof(mine), &mine)==0;
        PAR_OMP(critical(par_team_cpus))
        {
            if( got ) CPU_OR(&all, &all, &mine);
            else      ok = false;
        }
    }
    return ok ? CPU_COUNT(&all) : 0;
}

// Rule R4: no random number is drawn inside a parallel region. The samplers keep static generators
// (include/Util.h), which are not thread-safe, and the order in which they are called defines the
// keys of a FIXED_SEED build. Every sampler calls this first; in an OpenMP build a call from inside
// an active region stops the program (a programming error, never a run-time condition).
inline void assert_serial(const char* what) {
#ifdef _OPENMP
    if( omp_in_parallel() ) {
        std::fprintf(stderr, "%s: called inside a parallel region (rule R4: random numbers are drawn serially)\n", what);
        std::abort();
    }
#else
    (void)what;
#endif
}

// Rule R6: no exception leaves a parallel region (OpenMP would call std::terminate). A throw inside
// a region is caught by the thread that throws and kept in its slot (the first one per thread); the
// slots are sized and cleared before the region, and after it the lowest thread id's exception is
// rethrown (all slots cleared). The kernels inside a region throw nothing for a configuration the
// checks before the region accepted: this is the safety net.
inline void clear_errors(std::vector<std::exception_ptr>& err, size_t T) {
    if( err.size()<T ) err.resize(T);
    std::fill(err.begin(), err.end(), nullptr);
}

template <class F>
inline void guarded(std::exception_ptr& slot, F&& f) {
    try { f(); } catch( ... ) { if( !slot ) slot = std::current_exception(); }
}

inline void rethrow_first(std::vector<std::exception_ptr>& err) {
    std::exception_ptr first;
    for( auto& e : err ) {
        if( e && !first ) first = e;
        e = nullptr;
    }
    if( first ) std::rethrow_exception(first);
}

// Inside a region (or outside any, as thread 0 of a team of 1): unit(u) for every u in [0, units),
// dealt over the ACTUAL team (rule R7), dynamically one unit at a time (omp for schedule(dynamic,1)),
// or statically u = tid, tid + team, ... Each call is guarded (rule R6); after an exception the thread
// carries on with its other units, so that every thread reaches the barriers that follow. `dynamic`
// must be the same on every thread of the team.
template <class F>
inline void deal(int units, bool dynamic, std::vector<std::exception_ptr>& err, F&& unit)
{
    const int tid = thread_id(), team = team_size();
    std::exception_ptr& slot = err[static_cast<size_t>(tid)];
    if( dynamic && team>1 ) {
        PAR_OMP(for schedule(dynamic, 1) nowait)
        for( int u=0; u<units; u++ ) guarded(slot, [&]{ unit(u); });
    } else {
        for( int u=tid; u<units; u+=team ) guarded(slot, [&]{ unit(u); });
    }
}

// The thread count and schedule a bootstrap context starts with (AmortizedScheme's ctx0), and where
// they came from (report wording).
struct ThreadDefaults {
    int threads = 1;
    Sched sched = Sched::Dynamic;
    int threads_cmake = 1;          // THREADS of the build (NTRU_THREADS; 1 = serial build)
    std::string threads_from;       // e.g. "THREADS=4; OMP_NUM_THREADS unset"
    std::string sched_from;         // e.g. "NTRU_THREAD_SCHED unset"
};

// a positive decimal integer (leading/trailing blanks allowed) at the start of s, up to a comma; 0 if none
inline long parse_count(const char* s) {
    if( !s ) return 0;
    while( *s==' ' || *s=='\t' ) s++;
    if( !std::isdigit(static_cast<unsigned char>(*s)) ) return 0;
    long v = 0;
    while( std::isdigit(static_cast<unsigned char>(*s)) ) {
        v = v*10 + (*s - '0');
        if( v>1000000 ) v = 1000000;
        s++;
    }
    while( *s==' ' || *s=='\t' ) s++;
    return (*s=='\0' || *s==',') ? v : 0;
}

// R4-5 run-time defaults (design_threads 4.3, 9.2):
//  - OpenMP builds: OMP_NUM_THREADS (a positive integer, or a list whose first entry counts, as in
//    OpenMP) overrides THREADS; any other value is ignored (and noted), as libgomp ignores it. The
//    count is capped at kMaxThreads. ENABLE_PROFILE builds run one thread.
//  - serial builds: one thread; OMP_NUM_THREADS is ignored (and noted).
//  - NTRU_THREAD_SCHED = dynamic (default) or static, case-insensitive; any other value is an error.
inline ThreadDefaults thread_defaults()
{
    ThreadDefaults d;
#ifdef NTRU_THREADS
    d.threads_cmake = NTRU_THREADS;
#endif
    const char* env = std::getenv("OMP_NUM_THREADS");
    const bool env_set = env && *env;
    const long env_n = env_set ? parse_count(env) : 0;
    const std::string env_txt = !env_set ? "OMP_NUM_THREADS unset"
                              : (env_n>0 ? "OMP_NUM_THREADS=" + std::string(env)
                                         : "OMP_NUM_THREADS='" + std::string(env) + "' ignored (not a positive integer)");
    if( !openmp_build() ) {
        d.threads = 1;
        d.threads_from = "serial build: THREADS=1, no OpenMP" + std::string(env_set ? "; " + env_txt + (env_n>0 ? " ignored" : "") : "");
    } else if( !threads_enabled() ) {
        d.threads = 1;
        d.threads_from = "ENABLE_PROFILE: profiled bootstraps run on one thread; THREADS=" + std::to_string(d.threads_cmake)
                       + (env_set ? "; " + env_txt + (env_n>0 ? " ignored" : "") : "");
    } else if( env_n>0 ) {
        d.threads = static_cast<int>(std::min<long>(env_n, kMaxThreads));
        d.threads_from = env_txt + " (overrides THREADS=" + std::to_string(d.threads_cmake) + ")"
                       + (env_n>kMaxThreads ? ", capped at " + std::to_string(kMaxThreads) : "");
    } else {
        d.threads = std::max(1, std::min(d.threads_cmake, kMaxThreads));
        d.threads_from = "THREADS=" + std::to_string(d.threads_cmake) + "; " + env_txt;
    }

    // the schedule only matters where threads are enabled; elsewhere the variable is ignored (and noted)
    const char* s = std::getenv("NTRU_THREAD_SCHED");
    if( !s || !*s ) {
        d.sched_from = "NTRU_THREAD_SCHED unset";
    } else if( !threads_enabled() ) {
        d.sched_from = "NTRU_THREAD_SCHED=" + std::string(s) + " ignored (" + (openmp_build() ? "ENABLE_PROFILE build" : "serial build") + ")";
    } else {
        std::string v(s);
        for( auto& c : v ) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        if( v=="dynamic" )     d.sched = Sched::Dynamic;
        else if( v=="static" ) d.sched = Sched::Static;
        else throw std::invalid_argument("NTRU_THREAD_SCHED must be dynamic or static (got '" + std::string(s) + "')");
        d.sched_from = "NTRU_THREAD_SCHED=" + std::string(s);
    }
    return d;
}

// A 64-byte aligned array of words that is NOT initialised when it is allocated, so that its pages
// are first touched by the threads that write them (the accumulator arrays: every row is written in
// full before it is read). Copies are deep. allocate() keeps the array when the size is unchanged.
class RawArray {
    uint64_t* p_ = nullptr;
    size_t n_ = 0;
    static uint64_t* alloc(size_t words) {
        if( !words ) return nullptr;
        const size_t bytes = ((words*sizeof(uint64_t) + 63)/64)*64;
        void* p = std::aligned_alloc(64, bytes);
        if( !p ) throw std::bad_alloc();
        return static_cast<uint64_t*>(p);
    }
public:
    RawArray() = default;
    ~RawArray() { std::free(p_); }
    RawArray(const RawArray& o) : p_(alloc(o.n_)), n_(o.n_) { if( n_ ) std::memcpy(p_, o.p_, n_*sizeof(uint64_t)); }
    RawArray& operator=(const RawArray& o) {
        if( this!=&o ) { RawArray t(o); std::swap(p_, t.p_); std::swap(n_, t.n_); }
        return *this;
    }
    RawArray(RawArray&& o) noexcept : p_(o.p_), n_(o.n_) { o.p_ = nullptr; o.n_ = 0; }
    RawArray& operator=(RawArray&& o) noexcept { std::swap(p_, o.p_); std::swap(n_, o.n_); return *this; }

    void allocate(size_t words) {
        if( words==n_ ) return;
        std::free(p_);
        p_ = nullptr; n_ = 0;
        p_ = alloc(words);
        n_ = words;
    }
    uint64_t* data() { return p_; }
    const uint64_t* data() const { return p_; }
    size_t size() const { return n_; }
};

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

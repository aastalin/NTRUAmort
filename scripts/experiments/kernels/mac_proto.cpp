// Scratch: correctness (bit-exact canonical outputs) and timing of the blocked MAC kernels
// (blockmac.h) against the current helper.h kernels, VAR8 modulus, N = 1024.
// Build and run: build_and_run.sh in this directory (scripts/README.md).
#include "blockmac.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <string>
#include <vector>

static constexpr size_t N = 1024;
static uint64_t Q = 25417729ULL;
static inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
template <class T> T* aalloc(size_t n) { return (T*)std::aligned_alloc(64, ((n * sizeof(T) + 63) / 64) * 64); }

// ---- copied from include/helper.h (current kernels) ----
struct LazyReducer {
  uint64_t mod = 0; double inv = 0.0;
  explicit LazyReducer(uint64_t m) : mod(m), inv(1.0 / double(m)) {}
  inline uint64_t reduce(uint64_t x) const {
    const uint64_t qe = static_cast<uint64_t>(static_cast<double>(x) * inv);
    int64_t r = static_cast<int64_t>(x - qe * mod);
    r += static_cast<int64_t>(mod) & -static_cast<int64_t>(r < 0);
    r -= static_cast<int64_t>(mod) & -static_cast<int64_t>(r >= static_cast<int64_t>(mod));
    return static_cast<uint64_t>(r);
  }
};
inline uint64_t mul_u32(uint64_t a, uint64_t b) { return uint64_t(uint32_t(a)) * uint32_t(b); }
template <size_t L, bool ASSIGN>
__attribute__((noinline)) void ipa_kernel(uint64_t* acc, const uint64_t* const* a, const uint64_t* const* b, size_t len) {
  const uint64_t* A[L]; const uint64_t* B[L];
  for (size_t j = 0; j < L; j++) { A[j] = a[j]; B[j] = b[j]; }
#pragma GCC ivdep
  for (size_t k = 0; k < len; k++) { uint64_t s = ASSIGN ? 0 : acc[k]; for (size_t j = 0; j < L; j++) s += mul_u32(A[j][k], B[j][k]); acc[k] = s; }
}
template <size_t L>
__attribute__((noinline)) void ipl_kernel(uint64_t* out, const uint64_t* const* a, const uint64_t* const* b, const uint64_t* add, size_t len, const LazyReducer red) {
  const uint64_t* A[L]; const uint64_t* B[L];
  for (size_t j = 0; j < L; j++) { A[j] = a[j]; B[j] = b[j]; }
#pragma GCC ivdep
  for (size_t k = 0; k < len; k++) { uint64_t s = add[k]; for (size_t j = 0; j < L; j++) s += mul_u32(A[j][k], B[j][k]); out[k] = red.reduce(s); }
}
__attribute__((noinline)) void reduce_row(uint64_t* out, const uint64_t* acc, size_t len, const LazyReducer& red) {
  for (size_t k = 0; k < len; k++) out[k] = red.reduce(acc[k]);
}
__attribute__((noinline)) void derive_p0_unreduced(uint64_t* p0, const uint64_t* c, const uint64_t* p1, const uint64_t* p2, const uint64_t* p3, size_t len, uint64_t K) {
  for (size_t k = 0; k < len; k++) p0[k] = c[k] + K - p1[k] - p2[k] - p3[k];
}
__attribute__((noinline)) void accumulate_row(uint64_t* acc, const uint64_t* v, size_t len, bool assign) {
  if (assign) { for (size_t k = 0; k < len; k++) acc[k] = v[k]; } else { for (size_t k = 0; k < len; k++) acc[k] += v[k]; }
}
// ---------------------------------------------------------

struct Layer {   // K keys x D rows: 64-bit Poly-like rows (current) and a u32 panel (new)
  int K, D, KS; bool derived;
  std::vector<uint64_t*> rows;    // [v*D + d], v = 0..K-1 (row of v = 0 unused when derived)
  uint32_t* panel;                // [g][v'][d][8], v' over stored keys
};
static Layer make_layer(int K, int D, bool derived, std::mt19937_64& rng) {
  Layer L{K, D, derived ? K - 1 : K, derived, {}, nullptr};
  for (int i = 0; i < K * D; i++) { uint64_t* r = aalloc<uint64_t>(N); for (size_t k = 0; k < N; k++) r[k] = rng() % Q; L.rows.push_back(r); }
  L.panel = aalloc<uint32_t>(L.KS * D * N);
  for (size_t g = 0; g < N / 8; g++)
    for (int vs = 0; vs < L.KS; vs++) for (int d = 0; d < D; d++) for (int l = 0; l < 8; l++) {
      const int v = derived ? vs + 1 : vs;
      L.panel[g * (L.KS * D * 8) + (vs * D + d) * 8 + l] = (uint32_t)L.rows[v * D + d][8 * g + l];
    }
  return L;
}
static inline uint64_t mm(uint64_t a, uint64_t b) { return (uint64_t)((unsigned __int128)a * b % Q); }

int main(int argc, char** argv) {
  if (argc > 1) Q = strtoull(argv[1], 0, 10);
  std::mt19937_64 rng(1);
  LazyReducer lred(Q);
  bm::RedSplit52 r52(Q);
  bm::RedDoubleMullo rdm(Q);
  const int MAXS = 4, MAXD = 7;
  // sources: S*D rows (row d = 0 is the source accumulator itself, canonical)
  std::vector<uint64_t*> src(MAXS * MAXD);
  for (auto& p : src) { p = aalloc<uint64_t>(N); for (size_t k = 0; k < N; k++) p[k] = rng() % Q; }
  uint64_t* outmem = aalloc<uint64_t>(8 * N); uint64_t* carry = aalloc<uint64_t>(7 * N); uint64_t* ring = aalloc<uint64_t>(8 * N);
  uint64_t* tmp = aalloc<uint64_t>(4 * N);
  uint64_t* outs[8]; for (int i = 0; i < 8; i++) outs[i] = outmem + i * N;
  bool all_ok = true;

  // ---- correctness of the scatter block: two consecutive blocks (carry), vs scalar reference
  auto check_scatter = [&](const char* name, int K, int D, bool derived, auto&& kern) {
    Layer L = make_layer(K, D, derived, rng);
    const int S = 4;
    const uint64_t KC = (uint64_t)(K - 1) * D * Q * Q;    // multiple of Q above p_1 + ... + p_{K-1}
    std::vector<std::vector<uint64_t>> ref(S + S + K - 1, std::vector<uint64_t>(N, 0));
    // block 0 sources = src rows, block 1 sources = the same rows rotated by one source
    auto arow = [&](int blk, int s, int d) { return src[((s + blk) % S) * MAXD + d]; };
    for (int blk = 0; blk < 2; blk++)
      for (int s = 0; s < S; s++)
        for (int v = 0; v < K; v++) {
          auto& dst = ref[blk * S + s + v];
          for (size_t k = 0; k < N; k++) {
            uint64_t p = 0;
            for (int d = 0; d < D; d++) p = (p + mm(arow(blk, s, d)[k], L.rows[v * D + d][k])) % Q;
            if (derived && v == 0) {   // derived K_0 for the test keys: p0 = c - sum_{v>=1} p_v (mod Q)
              uint64_t sum = 0;
              for (int u = 1; u < K; u++) for (int d = 0; d < D; d++) sum = (sum + mm(arow(blk, s, d)[k], L.rows[u * D + d][k])) % Q;
              p = (arow(blk, s, 0)[k] + Q - sum) % Q;
            }
            dst[k] = (dst[k] + p) % Q;
          }
        }
    bool ok = true;
    for (int blk = 0; blk < 2; blk++) {
      const uint64_t* a[MAXS * MAXD];
      for (int s = 0; s < S; s++) for (int d = 0; d < D; d++) a[s * D + d] = arow(blk, s, d);
      kern(a, L.panel, outs, carry, blk == 0, KC);
      for (int t = 0; t < S; t++) for (size_t k = 0; k < N; k++) ok &= (outs[t][k] == ref[blk * S + t][k]);
    }
    for (int t = 0; t < K - 1; t++) for (size_t k = 0; k < N; k++) ok &= (lred.reduce(carry[t * N + k]) == ref[2 * S + t][k]);
    printf("  %-58s %s\n", name, ok ? "bit-exact" : "MISMATCH");
    all_ok &= ok;
    return L;
  };
  using namespace bm;
  printf("correctness (Q=%lu):\n", Q);
  Layer L44 = check_scatter("IFMA S4 K4 D4 (2-bit, L4, K_0 stored)", 4, 4, false, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulIFMA, RedSplit52, 4, 4, 4, false, true>(a, p, o, c, f, N, r52, KC); });
  check_scatter("U32  S4 K4 D4 (2-bit, L4, K_0 stored)", 4, 4, false, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulU32, RedDoubleMullo, 4, 4, 4, false, true>(a, p, o, c, f, N, rdm, KC); });
  Layer L44d = check_scatter("IFMA S4 K4 D4 derived K_0", 4, 4, true, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulIFMA, RedSplit52, 4, 4, 4, true, true>(a, p, o, c, f, N, r52, KC); });
  check_scatter("U32  S4 K4 D4 derived K_0", 4, 4, true, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulU32, RedDoubleMullo, 4, 4, 4, true, true>(a, p, o, c, f, N, rdm, KC); });
  Layer L45 = check_scatter("IFMA S4 K4 D5 (L5) keys in registers", 4, 5, false, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulIFMA, RedSplit52, 4, 4, 5, false, true>(a, p, o, c, f, N, r52, KC); });
  Layer L43 = check_scatter("IFMA S4 K4 D3 (approx gadget, L-1 = 3)", 4, 3, false, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulIFMA, RedSplit52, 4, 4, 3, false, true>(a, p, o, c, f, N, r52, KC); });
  Layer L83 = check_scatter("IFMA S4 K8 D3 (3-bit, approx) keys streamed", 8, 3, false, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulIFMA, RedSplit52, 4, 8, 3, false, false>(a, p, o, c, f, N, r52, KC); });
  check_scatter("U32  S4 K8 D3 (3-bit, approx) keys streamed", 8, 3, false, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulU32, RedDoubleMullo, 4, 8, 3, false, false>(a, p, o, c, f, N, rdm, KC); });
  Layer L84 = check_scatter("IFMA S4 K8 D4 (3-bit, exact L4) keys streamed", 8, 4, false, [&](auto a, auto p, auto o, auto c, bool f, uint64_t KC) { scatter_block<MulIFMA, RedSplit52, 4, 8, 4, false, false>(a, p, o, c, f, N, r52, KC); });
  // reductions on edge values
  {
    bool ok = true;
    std::vector<uint64_t> xs = {0, 1, Q - 1, Q, Q + 1, 2 * Q - 1, (1ULL << 51) - 1, 1ULL << 51, (1ULL << 52) - 1, 1ULL << 52, (1ULL << 62) - 1};
    for (int i = 0; i < 2000000; i++) xs.push_back(rng() >> (2 + rng() % 50));
    for (uint64_t k : {(uint64_t)7, (uint64_t)(((1ULL << 62) - 1) / Q)}) for (int dd = -2; dd <= 2; dd++) xs.push_back(k * Q + dd);
    alignas(64) uint64_t in[8], o1[8], o2[8];
    for (size_t i = 0; i + 8 <= xs.size(); i += 8) {
      for (int l = 0; l < 8; l++) in[l] = xs[i + l] & ((1ULL << 62) - 1);
      __m512i x = _mm512_load_si512(in);
      _mm512_store_si512(o1, r52(x)); _mm512_store_si512(o2, rdm(x));
      for (int l = 0; l < 8; l++) ok &= (o1[l] == in[l] % Q) && (o2[l] == in[l] % Q);
    }
    printf("  %-58s %s\n", "reductions Split52 / DoubleMullo, x < 2^62, 2M values + edges", ok ? "exact" : "MISMATCH");
    all_ok &= ok;
  }
  if (!all_ok) { printf("FAILED\n"); return 1; }

  // ---------------- timing (per source; median / min over interleaved rounds)
  struct V { std::string name; std::function<void()> f; int per; std::vector<double> t; };
  std::vector<V> vs;
  const uint64_t* a4[MAXS * MAXD]; for (int s = 0; s < 4; s++) for (int d = 0; d < 4; d++) a4[s * 4 + d] = src[s * MAXD + d];
  const uint64_t* a5[MAXS * MAXD]; for (int s = 0; s < 4; s++) for (int d = 0; d < 5; d++) a5[s * 5 + d] = src[s * MAXD + d];
  const uint64_t* a3[MAXS * MAXD]; for (int s = 0; s < 4; s++) for (int d = 0; d < 3; d++) a3[s * 3 + d] = src[s * MAXD + d];
  const uint64_t KC44 = 3ULL * 4 * Q * Q;
  // current: per source, 4 inner_product_accum (L=4) into the ring + one reduce_row
  vs.push_back({"A  current, 2-bit L4 K_0 stored (helper.h)", [&] {
    for (int s = 0; s < 4; s++) {
      const uint64_t* a[4] = {a4[s * 4], a4[s * 4 + 1], a4[s * 4 + 2], a4[s * 4 + 3]};
      for (int v = 0; v < 4; v++) { const uint64_t* b[4] = {L44.rows[v * 4], L44.rows[v * 4 + 1], L44.rows[v * 4 + 2], L44.rows[v * 4 + 3]};
        if (v == 3) ipa_kernel<4, true>(ring + ((s + v) & 3) * N, a, b, N); else ipa_kernel<4, false>(ring + ((s + v) & 3) * N, a, b, N); }
      reduce_row(outs[s], ring + (s & 3) * N, N, lred);
    } }, 4, {}});
  vs.push_back({"B  IFMA S4xK4xD4, u32 keys in regs, Split52", [&] { scatter_block<MulIFMA, RedSplit52, 4, 4, 4, false, true>(a4, L44.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  vs.push_back({"B' U32  S4xK4xD4, u32 keys in regs, double+vpmullq", [&] { scatter_block<MulU32, RedDoubleMullo, 4, 4, 4, false, true>(a4, L44.panel, outs, carry, false, N, rdm, 0); }, 4, {}});
  vs.push_back({"B\" IFMA S4xK4xD4, keys streamed from L1", [&] { scatter_block<MulIFMA, RedSplit52, 4, 4, 4, false, false>(a4, L44.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  vs.push_back({"Br IFMA S4xK4xD4, keys = 16 u64 Poly rows", [&] { scatter_block_rows<MulIFMA, RedSplit52, 4, 4, 4>(a4, L44.rows.data(), outs, carry, false, N, r52); }, 4, {}});
  vs.push_back({"Br' U32 S4xK4xD4, keys = 16 u64 Poly rows", [&] { scatter_block_rows<MulU32, RedDoubleMullo, 4, 4, 4>(a4, L44.rows.data(), outs, carry, false, N, rdm); }, 4, {}});
  vs.push_back({"Ad current, derived K_0", [&] {
    for (int s = 0; s < 4; s++) {
      const uint64_t* a[4] = {a4[s * 4], a4[s * 4 + 1], a4[s * 4 + 2], a4[s * 4 + 3]};
      for (int v = 1; v < 4; v++) { const uint64_t* b[4] = {L44d.rows[v * 4], L44d.rows[v * 4 + 1], L44d.rows[v * 4 + 2], L44d.rows[v * 4 + 3]}; ipa_kernel<4, true>(tmp + v * N, a, b, N); }
      derive_p0_unreduced(tmp, a4[s * 4], tmp + N, tmp + 2 * N, tmp + 3 * N, N, KC44);
      for (int v = 0; v < 4; v++) accumulate_row(ring + ((s + v) & 3) * N, tmp + v * N, N, v == 3);
      reduce_row(outs[s], ring + (s & 3) * N, N, lred);
    } }, 4, {}});
  vs.push_back({"Bd IFMA S4 derived K_0 (12 key regs)", [&] { scatter_block<MulIFMA, RedSplit52, 4, 4, 4, true, true>(a4, L44d.panel, outs, carry, false, N, r52, KC44); }, 4, {}});
  vs.push_back({"Bd' U32 S4 derived K_0", [&] { scatter_block<MulU32, RedDoubleMullo, 4, 4, 4, true, true>(a4, L44d.panel, outs, carry, false, N, rdm, KC44); }, 4, {}});
  vs.push_back({"A5 current, 2-bit L5", [&] {
    for (int s = 0; s < 4; s++) {
      const uint64_t* a[5] = {a5[s * 5], a5[s * 5 + 1], a5[s * 5 + 2], a5[s * 5 + 3], a5[s * 5 + 4]};
      for (int v = 0; v < 4; v++) { const uint64_t* b[5] = {L45.rows[v * 5], L45.rows[v * 5 + 1], L45.rows[v * 5 + 2], L45.rows[v * 5 + 3], L45.rows[v * 5 + 4]};
        if (v == 3) ipa_kernel<5, true>(ring + ((s + v) & 3) * N, a, b, N); else ipa_kernel<5, false>(ring + ((s + v) & 3) * N, a, b, N); }
      reduce_row(outs[s], ring + (s & 3) * N, N, lred);
    } }, 4, {}});
  vs.push_back({"B5 IFMA S4xK4xD5, keys in regs", [&] { scatter_block<MulIFMA, RedSplit52, 4, 4, 5, false, true>(a5, L45.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  vs.push_back({"B5s IFMA S4xK4xD5, keys streamed", [&] { scatter_block<MulIFMA, RedSplit52, 4, 4, 5, false, false>(a5, L45.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  Layer L47 = make_layer(4, 7, false, rng);
  const uint64_t* a7[MAXS * MAXD]; for (int s = 0; s < 4; s++) for (int d = 0; d < 7; d++) a7[s * 7 + d] = src[s * MAXD + d];
  vs.push_back({"A7 current, 2-bit L7 (S1 fallback gadget)", [&] {
    for (int s = 0; s < 4; s++) {
      const uint64_t* a[7]; for (int d = 0; d < 7; d++) a[d] = a7[s * 7 + d];
      for (int v = 0; v < 4; v++) { const uint64_t* b[7]; for (int d = 0; d < 7; d++) b[d] = L47.rows[v * 7 + d];
        if (v == 3) ipa_kernel<7, true>(ring + ((s + v) & 3) * N, a, b, N); else ipa_kernel<7, false>(ring + ((s + v) & 3) * N, a, b, N); }
      reduce_row(outs[s], ring + (s & 3) * N, N, lred);
    } }, 4, {}});
  vs.push_back({"B7 IFMA S4xK4xD7, keys streamed", [&] { scatter_block<MulIFMA, RedSplit52, 4, 4, 7, false, false>(a7, L47.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  vs.push_back({"B7' U32 S4xK4xD7, keys streamed", [&] { scatter_block<MulU32, RedDoubleMullo, 4, 4, 7, false, false>(a7, L47.panel, outs, carry, false, N, rdm, 0); }, 4, {}});
  vs.push_back({"B3 IFMA S4xK4xD3 (approx, L-1 digits)", [&] { scatter_block<MulIFMA, RedSplit52, 4, 4, 3, false, true>(a3, L43.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  vs.push_back({"A83 current-style 3-bit K8 D3 (8 x ipa)", [&] {
    for (int s = 0; s < 4; s++) {
      const uint64_t* a[3] = {a3[s * 3], a3[s * 3 + 1], a3[s * 3 + 2]};
      for (int v = 0; v < 8; v++) { const uint64_t* b[3] = {L83.rows[v * 3], L83.rows[v * 3 + 1], L83.rows[v * 3 + 2]};
        if (v == 7) ipa_kernel<3, true>(ring + ((s + v) & 7) * N, a, b, N); else ipa_kernel<3, false>(ring + ((s + v) & 7) * N, a, b, N); }
      reduce_row(outs[s], ring + (s & 7) * N, N, lred);
    } }, 4, {}});
  vs.push_back({"B83 IFMA S4xK8xD3 (3-bit approx), keys streamed", [&] { scatter_block<MulIFMA, RedSplit52, 4, 8, 3, false, false>(a3, L83.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  vs.push_back({"B83' U32 S4xK8xD3, keys streamed", [&] { scatter_block<MulU32, RedDoubleMullo, 4, 8, 3, false, false>(a3, L83.panel, outs, carry, false, N, rdm, 0); }, 4, {}});
  vs.push_back({"Br83 IFMA S4xK8xD3, keys = 24 u64 Poly rows", [&] { scatter_block_rows<MulIFMA, RedSplit52, 4, 8, 3>(a3, L83.rows.data(), outs, carry, false, N, r52); }, 4, {}});
  vs.push_back({"B84 IFMA S4xK8xD4 (3-bit exact L4), keys streamed", [&] { scatter_block<MulIFMA, RedSplit52, 4, 8, 4, false, false>(a4, L84.panel, outs, carry, false, N, r52, 0); }, 4, {}});
  // single key (P0 ep_ntt / 1-bit CMux): current inner_product_lazy with addend vs blocked
  vs.push_back({"C0 current 1-bit CMux ep (ipl L4 + add)", [&] {
    for (int s = 0; s < 4; s++) { const uint64_t* a[4] = {a4[s * 4], a4[s * 4 + 1], a4[s * 4 + 2], a4[s * 4 + 3]};
      const uint64_t* b[4] = {L44.rows[0], L44.rows[1], L44.rows[2], L44.rows[3]}; ipl_kernel<4>(outs[s], a, b, src[(s + 1) % 4 * MAXD], N, lred); } }, 4, {}});
  vs.push_back({"C1 IFMA single key S4xD4 + add", [&] { const uint64_t* add[4] = {src[MAXD], src[2 * MAXD], src[3 * MAXD], src[0]};
    single_block<MulIFMA, RedSplit52, 4, 4>(a4, L44.panel, add, outs, N, r52); }, 4, {}});
  vs.push_back({"C1' U32 single key S4xD4 + add", [&] { const uint64_t* add[4] = {src[MAXD], src[2 * MAXD], src[3 * MAXD], src[0]};
    single_block<MulU32, RedDoubleMullo, 4, 4>(a4, L44.panel, add, outs, N, rdm); }, 4, {}});
  vs.push_back({"R  reduce_row alone (current, per row)", [&] { reduce_row(outs[0], ring, N, lred); }, 1, {}});

  const int R = 61, IT = 200;
  for (int r = 0; r < R; r++) for (auto& v : vs) { double t0 = now(); for (int i = 0; i < IT; i++) v.f(); v.t.push_back((now() - t0) / IT / v.per * 1e6); }
  printf("timing (us per source; %d interleaved rounds of %d calls; N=%zu, Q=%lu)\n", R, IT, N, Q);
  for (auto& v : vs) { std::sort(v.t.begin(), v.t.end()); printf("  %-52s min %6.3f  median %6.3f  p75 %6.3f\n", v.name.c_str(), v.t[0], v.t[R / 2], v.t[3 * R / 4]); }
  return 0;
}

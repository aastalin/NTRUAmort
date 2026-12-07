// Scratch: one P2 2-bit layer step in situ (per source: INTT + decomposition + 3 forward NTTs +
// MAC + in-place write-back, class order r + i w, w = 8) over an n x N accumulator array.
//   A: today's code path (HEXL NTTs, helper.h decomposition and MAC + reduce_row)
//   B: A with the blocked IFMA MAC (S=4, in-register reduction)
//   C: B with the correction-free IFMA NTTs (inverse and forward, canonical outputs)
//   U: all-U32 (vpmuludq NTTs and MAC, double+vpmullq reduction): the non-IFMA fallback
// Not a bootstrap (no wrap handling, random data). Run under HEXL_DISABLE_AVX512IFMA=1 to time
// today's code on HEXL's non-IFMA path (C and U do not use HEXL).
#include "smallntt.h"
#include "blockmac.h"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <string>

static constexpr size_t N = 1024;
static size_t L = 4;   // gadget digits: 4 -> widths 7,6,6,6; 5 -> 5,5,5,5,5
static constexpr uint64_t Q = 25417729ULL;
static inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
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
template <size_t LL, bool ASSIGN>
__attribute__((noinline)) void ipa(uint64_t* acc, const uint64_t* const* a, const uint64_t* const* b, size_t len) {
  const uint64_t* A[LL]; const uint64_t* B[LL];
  for (size_t j = 0; j < LL; j++) { A[j] = a[j]; B[j] = b[j]; }
#pragma GCC ivdep
  for (size_t k = 0; k < len; k++) { uint64_t s = ASSIGN ? 0 : acc[k]; for (size_t j = 0; j < LL; j++) s += mul_u32(A[j][k], B[j][k]); acc[k] = s; }
}
__attribute__((noinline)) void reduce_row(uint64_t* out, const uint64_t* acc, size_t len, const LazyReducer& red) {
  for (size_t k = 0; k < len; k++) out[k] = red.reduce(acc[k]);
}
// helper.h gadget_decompose_raw, widths 7,6,6,6, digits 1..3
__attribute__((noinline)) void decompose(uint64_t* out, const uint64_t* src, uint64_t* tmp) {
  const uint32_t w4[4] = {7, 6, 6, 6}, s4[4] = {0, 7, 13, 19}, w5[5] = {5, 5, 5, 5, 5}, s5[5] = {0, 5, 10, 15, 20};
  const uint32_t* width = (L == 4) ? w4 : w5; const uint32_t* shift = (L == 4) ? s4 : s5;
  uint64_t offset = 0; for (size_t j = 0; j < L; j++) offset += (uint64_t(1) << (width[j] - 1)) << shift[j];
  const uint64_t offmod = offset % Q;
  for (size_t k = 0; k < N; k++) { uint64_t t = src[k] + offmod; tmp[k] = t - (Q & -uint64_t(t >= Q)); }
  for (size_t j = 1; j < L; j++) {
    const uint64_t sh = shift[j], mask = (uint64_t(1) << width[j]) - 1, thres = uint64_t(1) << (width[j] - 1);
    uint64_t* o = out + (j - 1) * N;
    for (size_t k = 0; k < N; k++) { const uint64_t d = (tmp[k] >> sh) & mask; o[k] = d - thres + (Q & -uint64_t(d < thres)); }
  }
}

int main(int argc, char** argv) {
  const size_t n = argc > 1 ? strtoul(argv[1], 0, 10) : 2048;
  const int reps = argc > 2 ? atoi(argv[2]) : 7;
  L = argc > 3 ? strtoul(argv[3], 0, 10) : 4;
  const size_t D = L;
  intel::hexl::NTT h(N, Q);
  sk::SmallNtt<sk::ArithIFMA> ni(h, N, Q);
  sk::SmallNtt<sk::ArithU32> nu(h, N, Q);
  LazyReducer lred(Q);
  bm::RedSplit52 r52(Q);
  bm::RedDoubleMullo rdm(Q);
  std::mt19937_64 rng(3);
  // keys: 4 one-hot keys x 4 rows: 64-bit rows (A) and a u32 panel (B, C, U)
  sk::AV k64(4 * D * N);
  for (auto& v : k64) v = rng() % Q;
  uint32_t* panel = (uint32_t*)std::aligned_alloc(64, 4 * D * N * 4);
  for (size_t g = 0; g < N / 8; g++) for (size_t i = 0; i < 4 * D; i++) for (int l = 0; l < 8; l++) panel[g * (4 * D * 8) + i * 8 + l] = (uint32_t)k64[i * N + 8 * g + l];
  const uint64_t* kp[20]; for (size_t i = 0; i < 4 * D; i++) kp[i] = k64.data() + i * N;

  sk::AV acc(n * N), coeff(N), tmp(N), dig(4 * (D - 1) * N), ring(4 * N), carry(3 * N);
  for (auto& v : acc) v = rng() % Q;
  const size_t w = 8, M = n / w;

  auto run = [&](int cfg) {
    for (size_t r = 0; r < w; r++) {
      if (cfg == 0) {
        for (size_t i = 0; i < M; i++) {
          uint64_t* row = acc.data() + (r + i * w) * N;
          h.ComputeInverse(coeff.data(), row, 1, 1);
          decompose(dig.data(), coeff.data(), tmp.data());
          for (size_t j = 0; j + 1 < D; j++) h.ComputeForward(dig.data() + j * N, dig.data() + j * N, 1, 1);
          const uint64_t* a[5] = {row, dig.data(), dig.data() + N, dig.data() + 2 * N, dig.data() + 3 * N};
          for (int v = 0; v < 4; v++) {
            if (D == 4) { if (v == 3) ipa<4, true>(ring.data() + ((i + v) & 3) * N, a, kp + v * 4, N); else ipa<4, false>(ring.data() + ((i + v) & 3) * N, a, kp + v * 4, N); }
            else        { if (v == 3) ipa<5, true>(ring.data() + ((i + v) & 3) * N, a, kp + v * 5, N); else ipa<5, false>(ring.data() + ((i + v) & 3) * N, a, kp + v * 5, N); }
          }
          reduce_row(row, ring.data() + (i & 3) * N, N, lred);
        }
      } else {
        for (size_t i = 0; i < M; i += 4) {
          const uint64_t* a[20];
          uint64_t* outs[4];
          for (int s = 0; s < 4; s++) {
            uint64_t* row = acc.data() + (r + (i + s) * w) * N;
            uint64_t* d = dig.data() + s * (D - 1) * N;
            if (cfg == 1) { h.ComputeInverse(coeff.data(), row, 1, 1); }
            else { std::memcpy(coeff.data(), row, N * 8); if (cfg == 2) ni.inverse(coeff.data()); else nu.inverse(coeff.data()); }
            decompose(d, coeff.data(), tmp.data());
            for (size_t j = 0; j + 1 < D; j++) {
              if (cfg == 1) h.ComputeForward(d + j * N, d + j * N, 1, 1);
              else if (cfg == 2) ni.forward<true>(d + j * N);
              else nu.forward<true>(d + j * N);
            }
            a[s * D] = row; for (size_t j = 1; j < D; j++) a[s * D + j] = d + (j - 1) * N;
            outs[s] = row;
          }
          if (D == 4) {
            if (cfg == 3) bm::scatter_block<bm::MulU32, bm::RedDoubleMullo, 4, 4, 4, false, false>(a, panel, outs, carry.data(), i == 0, N, rdm, 0);
            else          bm::scatter_block<bm::MulIFMA, bm::RedSplit52, 4, 4, 4, false, false>(a, panel, outs, carry.data(), i == 0, N, r52, 0);
          } else {
            if (cfg == 3) bm::scatter_block<bm::MulU32, bm::RedDoubleMullo, 4, 4, 5, false, false>(a, panel, outs, carry.data(), i == 0, N, rdm, 0);
            else          bm::scatter_block<bm::MulIFMA, bm::RedSplit52, 4, 4, 5, false, false>(a, panel, outs, carry.data(), i == 0, N, r52, 0);
          }
        }
      }
    }
  };
  const char* names[4] = {"A today (HEXL NTT, helper.h MAC)", "B A + blocked IFMA MAC", "C B + correction-free IFMA NTTs", "U all-U32 (no IFMA instructions)"};
  run(0); run(1); run(2); run(3);   // warm-up
  std::vector<double> t[4];
  for (int rep = 0; rep < reps; rep++) for (int c = 0; c < 4; c++) { double t0 = now(); run(c); t[c].push_back((now() - t0) / n * 1e6); }
  printf("n=%zu (%zu MiB array), L=%zu, us per source = one P2 2-bit-layer step; %d interleaved reps; HEXL %s\n", n, n * N * 8 >> 20, L, reps,
         getenv("HEXL_DISABLE_AVX512IFMA") ? "IFMA disabled (AVX512-DQ path)" : "default (IFMA)");
  double base = 0;
  std::vector<double> ratio[4];
  for (int c = 0; c < 4; c++) for (int rep = 0; rep < reps; rep++) ratio[c].push_back(t[c][rep] / t[0][rep]);
  for (int c = 0; c < 4; c++) {
    std::sort(ratio[c].begin(), ratio[c].end());
    std::sort(t[c].begin(), t[c].end());
    double med = t[c][t[c].size() / 2];
    if (c == 0) base = med;
    printf("  %-36s min %6.2f  median %6.2f  max %6.2f   median/A %.3f   paired ratio median %.3f (range %.3f-%.3f)\n", names[c], t[c].front(), med, t[c].back(), med / base,
           ratio[c][reps / 2], ratio[c].front(), ratio[c].back());
  }
}

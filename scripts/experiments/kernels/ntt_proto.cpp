// Scratch: bit-exactness and timing of the correction-free NTT engines (smallntt.h) against HEXL.
// Build and run: build_and_run.sh in this directory (HEXL prefix as --hexl DIR or HEXL_DIR; scripts/README.md).
#include "smallntt.h"
#include <algorithm>
#include <chrono>
#include <cstring>
#include <random>
#include <string>
#include <functional>

using namespace sk;
static constexpr size_t N = 1024;
static inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
template <class F> double med_us(F&& f, int inner, int trials = 15) {
  std::vector<double> t;
  for (int r = 0; r < trials; r++) { double t0 = now(); for (int i = 0; i < inner; i++) f(i); t.push_back((now() - t0) / inner * 1e6); }
  std::sort(t.begin(), t.end()); return t[trials / 2];
}

template <class A>
bool check_engine(const char* name, intel::hexl::NTT& h, uint64_t Q) {
  SmallNtt<A>* e = nullptr;
  try { e = new SmallNtt<A>(h, N, Q); } catch (const std::exception& ex) { printf("  %-5s Q=%-10lu : refused (%s)\n", name, Q, ex.what()); return true; }
  std::mt19937_64 rng(Q ^ 77);
  AV x(N), ref(N), y(N), ri(N), yi(N);
  size_t nf = 0, nl = 0, ni = 0, tested = 0; uint64_t lazymax = 0;
  auto one = [&]() {
    h.ComputeForward(ref.data(), x.data(), 1, 1);
    y = x; e->template forward<true>(y.data());
    for (size_t k = 0; k < N; k++) nf += (y[k] != ref[k]);
    y = x; e->template forward<false>(y.data());
    for (size_t k = 0; k < N; k++) { nl += (y[k] % Q != ref[k]); lazymax = std::max(lazymax, y[k]); }
    h.ComputeInverse(ri.data(), x.data(), 1, 1);
    yi = x; e->inverse(yi.data());
    for (size_t k = 0; k < N; k++) ni += (yi[k] != ri[k]);
    tested++;
  };
  // basis: e_i (value 1 and value Q-1) proves the linear maps are identical
  for (size_t i = 0; i < N; i++) { std::fill(x.begin(), x.end(), 0); x[i] = 1; one(); x[i] = Q - 1; one(); }
  // extremes and random
  std::fill(x.begin(), x.end(), Q - 1); one();
  for (size_t k = 0; k < N; k++) x[k] = (k & 1) ? Q - 1 : 0; one();
  for (int t = 0; t < 300; t++) { for (auto& v : x) v = (t & 1) ? rng() % Q : ((rng() % 128) + Q - 64) % Q; one(); }
  int corr = 0; for (int c : e->inv_correct) corr += c;
  printf("  %-5s Q=%-10lu (2^%.2f): %zu inputs; forward canonical mismatches %zu, lazy mismatches %zu (max lazy %.2f Q), inverse mismatches %zu; inverse sum-path reductions: %d stages\n",
         name, Q, std::log2((double)Q), tested, nf, nl, (double)lazymax / (double)Q, ni, corr);
  delete e;
  return nf == 0 && nl == 0 && ni == 0;
}

int main(int argc, char** argv) {
  const bool bench_only = argc > 1 && std::string(argv[1]) == "bench";
  const uint64_t Qs[] = {925697ULL, 5308417ULL, 11778049ULL, 25417729ULL, 108986369ULL, 0};
  bool ok = true;
  if (!bench_only) {
    printf("bit-exactness vs HEXL ComputeForward/ComputeInverse(.,.,1,1):\n");
    for (int i = 0; Qs[i]; i++) {
      intel::hexl::NTT h(N, Qs[i]);
      ok &= check_engine<ArithIFMA>("IFMA", h, Qs[i]);
      ok &= check_engine<ArithU32>("U32", h, Qs[i]);
    }
    // a large NTT prime (2^29.x) where the U32 forward must refuse
    { uint64_t Qb = 0; for (uint64_t k = (1ULL << 29) / 2048; ; k++) { uint64_t c = k * 2048 + 1; if (intel::hexl::IsPrime(c)) { Qb = c; break; } }
      intel::hexl::NTT h(N, Qb); ok &= check_engine<ArithIFMA>("IFMA", h, Qb); ok &= check_engine<ArithU32>("U32", h, Qb); }
    printf("%s\n", ok ? "ALL BIT-EXACT" : "MISMATCH");
  }
  // timing at VAR8
  const uint64_t Q = 25417729ULL;
  intel::hexl::NTT h(N, Q);
  SmallNtt<ArithIFMA> fi(h, N, Q);
  SmallNtt<ArithU32> fu(h, N, Q);
  std::mt19937_64 rng(5);
  AV x(N), y(N);
  for (auto& v : x) v = rng() % Q;
  const char* env = getenv("HEXL_DISABLE_AVX512IFMA");
  printf("timing N=1024 Q=%lu (us per transform; 101 interleaved rounds of 1000 calls; HEXL path %s)\n", Q, env ? "AVX512-DQ (IFMA disabled)" : "default");
  struct V { const char* name; std::function<void()> f; std::vector<double> t; };
  std::vector<V> vs;
  vs.push_back({"HEXL fwd(1,1)", [&] { h.ComputeForward(y.data(), x.data(), 1, 1); }, {}});
  vs.push_back({"HEXL fwd(1,4)", [&] { h.ComputeForward(y.data(), x.data(), 1, 4); }, {}});
  vs.push_back({"HEXL inv(1,1)", [&] { h.ComputeInverse(y.data(), x.data(), 1, 1); }, {}});
  vs.push_back({"copy 8KiB", [&] { std::memcpy(y.data(), x.data(), N * 8); }, {}});
  vs.push_back({"IFMA fwd canon", [&] { std::memcpy(y.data(), x.data(), N * 8); fi.forward<true>(y.data()); }, {}});
  vs.push_back({"IFMA fwd lazy", [&] { std::memcpy(y.data(), x.data(), N * 8); fi.forward<false>(y.data()); }, {}});
  vs.push_back({"IFMA inv canon", [&] { std::memcpy(y.data(), x.data(), N * 8); fi.inverse(y.data()); }, {}});
  vs.push_back({"U32 fwd canon", [&] { std::memcpy(y.data(), x.data(), N * 8); fu.forward<true>(y.data()); }, {}});
  vs.push_back({"U32 fwd lazy", [&] { std::memcpy(y.data(), x.data(), N * 8); fu.forward<false>(y.data()); }, {}});
  vs.push_back({"U32 inv canon", [&] { std::memcpy(y.data(), x.data(), N * 8); fu.inverse(y.data()); }, {}});
  for (int r = 0; r < 101; r++) for (auto& v : vs) { double t0 = now(); for (int i = 0; i < 1000; i++) v.f(); v.t.push_back((now() - t0) / 1000 * 1e6); }
  for (auto& v : vs) { std::sort(v.t.begin(), v.t.end()); printf("  %-16s min %.3f  p25 %.3f  median %.3f  p75 %.3f\n", v.name, v.t[0], v.t[25], v.t[50], v.t[75]); }
  return ok ? 0 : 1;
}

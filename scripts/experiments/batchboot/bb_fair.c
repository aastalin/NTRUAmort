/* Driver for the BatchBoot artifact (Zenodo 10.5281/zenodo.17936945, CC-BY-4.0), written for a
 * same-machine comparison with NTRU amortized bootstrapping. Not part of the artifact.
 *
 *   bb_fair pub   <set>   run the artifact's own batch_bootstrap_process(set), unchanged
 *   bb_fair fixed <set>   same key distribution as the artifact, but
 *                           - a constant number of base-4 digits (EMPmul layers) per term:
 *                             d_gap = digits4(bound-1) for the first position and every gap,
 *                             d_end = digits4(h*(bound-1)) for the last term, instead of only the
 *                             digits each secret gap needs. The total, d_gap * (distinct
 *                             positions) + d_end, still varies a little with the key;
 *                           - a uniform 64-bit `a` (the artifact samples a_j = random() < 2^31,
 *                             which modulus-switches to 0, so the X^{-a_j} rotations never run);
 *                           - key coefficients zeroed before use, randomness from getrandom().
 *   <set> = 2, 4, 6 or 8 (Boot2/4/6/8 of the paper's Table 10). Run one bootstrap per process.
 *
 * Timing as in the artifact: clock() around batch_bootstrap() only (no keygen, no Rlk switch),
 * plus wall-clock time. Prints the number of EMPmul layers executed per batch.
 *
 * With a full-width `a`, b is uniform, and a slot whose initial rotation is 0 mod 2N would hit an
 * artifact bug: torus_polynomial_mul_by_xai (MOSFHET src/polynomial.c) returns without writing
 * when the exponent is 0 mod 2N, so batch_bootstrap keeps the previous slot's test vector (or
 * uninitialised memory for slot 0). `fixed` therefore redraws the input until no slot hits it;
 * this does not change the timed work. The error count printed by `fixed` is a functional check,
 * not a noise or p_fail statistic.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/random.h>
#include "batchBoot.h"

static uint64_t rnd64(void) {
  uint64_t x;
  if (getrandom(&x, sizeof x, 0) != (ssize_t)sizeof x) { perror("getrandom"); exit(1); }
  return x;
}
static uint32_t rnd_below(uint32_t m) {
  const uint64_t lim = UINT64_MAX - UINT64_MAX % m;
  uint64_t x;
  do x = rnd64(); while (x >= lim);
  return (uint32_t)(x % m);
}
static uint32_t digits4(uint32_t v) { uint32_t d = 0; while (v) { d++; v >>= 2; } return d; }

/* Same distribution as the artifact's trlwe_new_binary_key_with_hw_balance: positions are
 * cumulative sums of h gaps uniform in [0, bound); repeated positions collapse. */
static TRLWE_Key key_artifact_distribution(uint32_t n, uint32_t h, uint32_t bound, double sigma) {
  TRLWE_Key key = trlwe_alloc_key(n, 1, sigma);
  memset(key->s[0]->coeffs, 0, sizeof(Torus) * n);
  uint32_t pos = 0;
  for (uint32_t j = 0; j < h; j++) { pos += rnd_below(bound); key->s[0]->coeffs[pos] = 1; }
  polynomial_torus_to_DFT(key->s_dft[0], key->s[0]);
  return key;
}
/* Same distribution as the artifact's trlwe_new_binary_key_with_hw (gaps uniform in [1, n/h-1]). */
static TRLWE_Key key_dense_artifact_distribution(uint32_t N, uint32_t h, double sigma) {
  TRLWE_Key key = trlwe_alloc_key(N, 1, sigma);
  memset(key->s[0]->coeffs, 0, sizeof(Torus) * N);
  const uint32_t max = N / h - 1;
  uint32_t idx = 0;
  for (uint32_t j = 0; j < h; j++) { idx += rnd_below(max) + 1; key->s[0]->coeffs[idx] = 1; }
  polynomial_torus_to_DFT(key->s_dft[0], key->s[0]);
  return key;
}
static TRLWE sample_full_a(TorusPolynomial m, TRLWE_Key key) {
  const uint32_t N = key->s[0]->N;
  TRLWE res = trlwe_alloc_new_sample(1, N);
  for (uint32_t j = 0; j < N; j++) res->a[0]->coeffs[j] = rnd64();
  generate_torus_normal_random_array(res->b->coeffs, key->sigma, N);
  polynomial_mul_addto_torus(res->b, res->a[0], key->s[0]);
  for (uint32_t j = 0; j < (uint32_t)m->N; j++) res->b->coeffs[j] += m->coeffs[j];
  return res;
}
static double wall_ms(void) {
  struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec * 1e3 + t.tv_nsec / 1e6;
}

static void run_fixed(int choose) {
  int pre; uint32_t N, n, h, hN, bound;
  switch (choose) {   /* values copied from the artifact's batch_bootstrap_process */
    case 2: pre = 3; N = 2048; n = 2048; h = 39; hN = 512; bound = 16; break;
    case 4: pre = 5; N = 2048; n = 2048; h = 42; hN = 512; bound = 16; break;
    case 6: pre = 7; N = 4096; n = 4096; h = 33; hN = 512; bound = 64; break;
    case 8: pre = 9; N = 8192; n = 4096; h = 34; hN = 128; bound = 64; break;
    default: fprintf(stderr, "set must be 2, 4, 6 or 8\n"); exit(1);
  }
  const double key_sigma = pow(2, -53), key_sigma_N = pow(2, -53);
  const uint32_t l_bsk = 1, B_bsk = 23, l_auk = 1, B_auk = 23, k = 1;

  TRLWE_Key key_n = key_artifact_distribution(n, h, bound, key_sigma);
  TRLWE_Key key_N = key_dense_artifact_distribution(N, hN, key_sigma_N);

  TorusPolynomial m = polynomial_new_torus_polynomial(n);
  for (uint32_t i = 0; i < n; i++) m->coeffs[i] = int2torus(rnd_below((1u << pre) / 2), pre);
  /* redraw until no slot's initial rotation is 0 mod 2N (artifact bug, see the header) */
  TRLWE rlwe = NULL;
  uint32_t draws = 0, bad;
  do {
    if (rlwe) free_trlwe(rlwe);
    rlwe = sample_full_a(m, key_n);
    draws++;
    bad = 0;
    for (uint32_t i = 0; i < n; i++) {   /* same bi as batch_bootstrap (batchBoot_fullCase.c) */
      const uint64_t bi = torus2int(rlwe->b->coeffs[i], (int)log2(2 * N)) + N / (1u << pre);
      if ((bi & (2 * (uint64_t)N - 1)) == 0) bad++;
    }
  } while (bad > 0 && draws < 1000);
  if (bad > 0) { fprintf(stderr, "could not draw an input without zero rotations\n"); exit(1); }

  TorusPolynomial testP = polynomial_new_torus_polynomial(N);
  for (size_t j = 0; j < N; j++) {   /* as in the artifact */
    uint64_t coe = (int)round((double)(j * (1 << pre)) / (double)(2 * N));
    testP->coeffs[N - j - 1] = int2torus(-coe, pre);
  }
  TRLWE_KS_Key *auk = trlwe_new_automorphism_KS_keyset(key_N, true, l_auk, B_auk);
  TRGSW_Key rgsw_key = trgsw_new_key(key_N, l_bsk, B_bsk);
  TRGSW_DFT *bsk[4][4] = {{NULL}}, *tau_bsk[4][4] = {{NULL}};
  TRGSW enc[4] = {0}; TRGSW_DFT enc_dft[4] = {0};
  create_bsk(bsk, tau_bsk, enc, enc_dft, rgsw_key, l_bsk, B_bsk, k, N);

  /* diff[0] = first position, diff[1..] = gaps, diff[last] = last position (as in the artifact) */
  uint32_t *pos = malloc(sizeof(uint32_t) * (n + 1)), cnt = 0;
  for (uint32_t i = 0; i < n; i++) if (key_n->s[0]->coeffs[i] == 1) pos[cnt++] = i;
  const uint32_t diffnum = cnt + 1;
  uint32_t *diff = malloc(sizeof(uint32_t) * diffnum);
  diff[0] = pos[0];
  for (uint32_t i = 1; i < cnt; i++) diff[i] = pos[i] - pos[i - 1];
  diff[cnt] = pos[cnt - 1];

  /* Constant structure: digits for gaps < bound, and for end terms < h*(bound-1)+1 */
  const uint32_t d_gap = digits4(bound - 1), d_end = digits4(h * (bound - 1));
  if (3u * (1u << (2 * (d_end - 1))) >= n) { fprintf(stderr, "end-term digits exceed EMPmul range\n"); exit(1); }
  uint32_t all_lv[100] = {0}, layers = 0;
  int **all_rows = malloc(sizeof(int *) * 100);
  for (size_t i = 0; i < 100; i++) all_rows[i] = calloc(100, sizeof(int));
  for (uint32_t i = 0; i < diffnum; i++) {
    const uint32_t want = (i == diffnum - 1) ? d_end : d_gap;   /* first position < bound too */
    uint32_t v = diff[i];
    while (v > 0) { all_rows[i][all_lv[i]++] = v % 4; v >>= 2; }
    if (all_lv[i] > want) { fprintf(stderr, "digit overflow\n"); exit(1); }
    while (all_lv[i] < want) all_rows[i][all_lv[i]++] = 0;   /* zero digit = identity layer */
    layers += all_lv[i];
  }
  bsk_head_list all_list = create_bsk_head_list(diffnum, all_lv, all_rows, bsk, tau_bsk);
  for (uint32_t i = 0; i < diffnum; i++) all_lv[i] <<= 1;

  const double w0 = wall_ms(); const clock_t c0 = clock();
  TRLWE out = batch_bootstrap(testP, rlwe, all_list, auk, N, n, k, l_bsk, B_bsk, pre, diffnum, all_lv);
  const clock_t c1 = clock(); const double w1 = wall_ms();
  const double ms = (double)(c1 - c0) * 1000 / CLOCKS_PER_SEC;
  printf("set Boot%d fixed: unique h=%u, layers/batch=%u (gap digits %u, end digits %u), input draws %u\n",
         choose, cnt, layers, d_gap, d_end, draws);
  printf("Total time: %f ms, amortized time: %f ms (wall %f ms)\n", ms, ms / n, (w1 - w0) / n);

  TorusPolynomial plain = polynomial_new_torus_polynomial(N);
  trlwe_phase(plain, out, key_N);
  int error = 0; const uint32_t times = N / n;
  for (uint32_t i = 0; i < n; i++)
    if (torus2int(plain->coeffs[times * i], pre) != torus2int(m->coeffs[i], pre)) error++;
  printf("The number of coefficient errors: %d\n", error);
  /* process exits right after; memory is released by the OS */
}

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: %s pub|fixed <2|4|6|8>\n", argv[0]); return 1; }
  const int choose = atoi(argv[2]);
  if (!strcmp(argv[1], "pub")) batch_bootstrap_process(choose);
  else if (!strcmp(argv[1], "fixed")) run_fixed(choose);
  else { fprintf(stderr, "mode must be pub or fixed\n"); return 1; }
  return 0;
}

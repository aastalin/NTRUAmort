#!/bin/bash
# Build bb_fair (our driver) against the BatchBoot artifact (Zenodo 10.5281/zenodo.17936945,
# batchBoot.zip, unpacked to <src_root>), with the flags of the artifact's Makefile and
# third-party/MOSFHET/Makefile.def defaults: FFT_LIB=spqlios_avx512, A_PRNG=vaes, ENABLE_VAES=true,
# OPT_FLAGS=-O3 -fwhole-program -flto. Needs AVX-512 and VAES.
#   usage: build.sh <src_root> <out_bin>
#   then:  <out_bin> pub 2      (the artifact's own Boot2 run)
#          <out_bin> fixed 2    (constant layer count, full-width a; see bb_fair.c)
set -euo pipefail
SRC="$1"; OUT="$2"; shift 2
M="$SRC/third-party/MOSFHET"
MS=(keyswitch.c bootstrap.c bootstrap_ga.c tlwe.c trlwe.c trgsw.c misc.c polynomial.c register.c
    sha3/fips202.c fft/karatsuba.c trlwe_compressed_vaes.c rnd/aes_rng.c
    fft/spqlios/spqlios-fft-avx512.s fft/spqlios/spqlios-ifft-avx512.s
    fft/spqlios/spqlios-fft-impl-avx512.c fft/spqlios/fft_processor_spqlios.c)
FILES=("$(dirname "$0")/bb_fair.c" "$SRC"/src/*.c)
for f in "${MS[@]}"; do FILES+=("$M/src/$f"); done
FLAGS=(-Wall -Wno-unused-function -Wno-unused-result -funroll-all-loops -march=native
       -DUSE_COMPRESSED_TRLWE -DNDEBUG -DVAES_OPT -DUSE_SPQLIOS -DAVX512_OPT -I"$M/include")
gcc -o "$OUT" "${FILES[@]}" -g -O3 -mfma -mavx2 -mavx512f -mvaes -Wall -Wextra \
    -O3 -fwhole-program -flto "${FLAGS[@]}" -I"$SRC/include" -I"$M/include" -DUSE_SHAKE "$@" -lm

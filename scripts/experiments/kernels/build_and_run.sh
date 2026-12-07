#!/bin/sh
# R4-2 kernel prototypes (design_kernels 4, 5, 11): the measurement of gate G-K0 on the target host
# (c8a.xlarge; plan 8.2). Builds the three prototypes from the sources next to this script into a
# directory outside the repository and runs them, after printing the host (lscpu, SMT, compiler):
#   ntt_proto    the correction-free NTT engines (smallntt.h: IFMA52 and U32) against HEXL, bit for bit on
#                every preset modulus, then timed against HEXL's NTT (also with HEXL_DISABLE_AVX512IFMA=1)
#   mac_proto    the register-blocked multiply-accumulate (blockmac.h) against helper.h's kernels,
#                bit for bit, then timed (VAR8 Q and the paper Q)
#   layer_proto  one P2 2-bit layer step in situ: A today's code path, B with the blocked IFMA MAC,
#                C B with the IFMA NTTs, U all-U32 (n = 2048 L4 and L5, n = 8192 L4; HEXL IFMA off)
# G-K0 reads the "C ..." row of "layer_proto 2048 ... L=5": median/A <= 0.85 passes (plan 2.1, 8.2).
#
#   sh scripts/experiments/kernels/build_and_run.sh [--hexl DIR] [--out DIR] [--cpu N] [--quick] > results_c8a.txt 2>&1
#
#   --hexl DIR  HEXL's install prefix (DIR/include/hexl/hexl.hpp, DIR/lib/libhexl.a or .so); default
#               $HEXL_DIR, else /usr/local (the prefix CMakeLists.txt uses)
#   --out DIR   where the binaries go (created); default $OUT, else ${TMPDIR:-/tmp}/ntru_kernel_proto
#   --cpu N     the CPU taskset pins every run to; default $CPU, else 2 (no taskset: not pinned)
#   --quick     a short run: every bit-exactness check, but fewer timing rounds and layers
#               (about 20 s on the development VM; the full run takes about 40 s there, build included)
# Needs a C++20 compiler ($CXX, default g++) and AVX-512 F/DQ/VL; the IFMA rows need AVX-512 IFMA
# (Zen 4/5, Ice Lake and later). Exit status: 0 if every bit-exactness check passed.
set -eu

HERE=$(cd "$(dirname "$0")" && pwd)
HEXL=${HEXL_DIR:-/usr/local}
OUTDIR=${OUT:-${TMPDIR:-/tmp}/ntru_kernel_proto}
PIN=${CPU:-2}
QUICK=0
while [ $# -gt 0 ]; do
    case "$1" in
        --hexl)  HEXL="$2"; shift 2 ;;
        --out)   OUTDIR="$2"; shift 2 ;;
        --cpu)   PIN="$2"; shift 2 ;;
        --quick) QUICK=1; shift ;;
        -h|--help) awk 'NR>1 && /^#/ { print; next } NR>1 { exit }' "$0"; exit 0 ;;
        *) echo "build_and_run.sh: unknown argument '$1' (see --help)" >&2; exit 2 ;;
    esac
done
case "$OUTDIR" in
    "$HERE"|"$HERE"/*) echo "build_and_run.sh: --out must be outside the source directory $HERE" >&2; exit 2 ;;
esac
if [ ! -f "$HEXL/include/hexl/hexl.hpp" ]; then
    echo "build_and_run.sh: no HEXL headers under $HEXL/include (give the install prefix with --hexl DIR or HEXL_DIR)" >&2
    exit 2
fi
mkdir -p "$OUTDIR"

CXX=${CXX:-g++}
FL="-std=c++20 -O3 -march=native -mprefer-vector-width=512"
RUN=""
if command -v taskset >/dev/null 2>&1; then RUN="taskset -c $PIN"; fi

echo "== host"
date -u '+%Y-%m-%d %H:%M:%S UTC'
uname -srm
if command -v lscpu >/dev/null 2>&1; then lscpu; echo; lscpu -C 2>/dev/null || true; fi
echo "SMT active: $(cat /sys/devices/system/cpu/smt/active 2>/dev/null || echo unknown)"
grep -o -w -E 'avx512(f|dq|vl|ifma)' /proc/cpuinfo 2>/dev/null | sort -u | tr '\n' ' '; echo
$CXX --version | head -1
echo "HEXL: $HEXL; sources: $HERE; binaries: $OUTDIR; pinned: ${RUN:-no (taskset missing)}; quick: $QUICK"
if command -v git >/dev/null 2>&1 && git -C "$HERE" rev-parse --short HEAD >/dev/null 2>&1; then
    echo "repository: $(git -C "$HERE" rev-parse --short HEAD)$(git -C "$HERE" diff --quiet -- . 2>/dev/null || echo ' (prototypes modified)')"
fi

echo "== build"
$CXX $FL -I"$HEXL/include" -o "$OUTDIR/ntt_proto" "$HERE/ntt_proto.cpp" -L"$HEXL/lib" -lhexl
$CXX $FL -o "$OUTDIR/mac_proto" "$HERE/mac_proto.cpp"
$CXX $FL -I"$HEXL/include" -o "$OUTDIR/layer_proto" "$HERE/layer_proto.cpp" -L"$HEXL/lib" -lhexl
echo "ok"

status=0
run() {   # run a prototype, report its exit status, keep going
    echo "== $*"
    rc=0
    "$@" || rc=$?
    if [ "$rc" -ne 0 ]; then echo "!! exit status $rc from: $*"; status=1; fi
}
cd "$OUTDIR"
run $RUN ./ntt_proto                                           # bit-exactness (all presets) + timing, HEXL default path
run env HEXL_DISABLE_AVX512IFMA=1 $RUN ./ntt_proto bench       # HEXL's non-IFMA path for comparison
run $RUN ./mac_proto                                           # VAR8 Q
if [ "$QUICK" = 1 ]; then
    run $RUN ./layer_proto 2048 3 5                            # G-K0 row (few rounds)
else
    run $RUN ./mac_proto 925697                                # paper Q
    run $RUN ./layer_proto 2048 15 4
    run $RUN ./layer_proto 2048 15 5                           # G-K0 row
    run $RUN ./layer_proto 8192 5 4
    run env HEXL_DISABLE_AVX512IFMA=1 $RUN ./layer_proto 2048 9 4
fi
echo "== done: $([ $status = 0 ] && echo 'every run exited 0' || echo 'a run FAILED (see !! above)')"
exit $status

#!/bin/bash
# T8 (R4-2): static instruction-set and ODR checks of the kernel TUs (design_kernels 6.3 and 10).
#
#   check_isa.sh BUILD_DIR [--hexl LIBHEXL_A]
#
# BUILD_DIR is a configured and built tree (cmake -S . -B BUILD_DIR ...; make -C BUILD_DIR): its
# ntru_bench and the object files of ntru_kern (the kernel TUs), ntru_lib and ntru_bench are read,
# nothing is built. Checks:
#   1. no vpmadd52* instruction in any function of kern::avx512 or kern::scalar, in the kernel
#      objects and in the binary (an AVX-512 CPU without IFMA must be able to run them);
#   2. no zmm register in any function of kern::scalar (the portable path);
#   3. ODR: no weak or COMDAT symbol defined in a kernel TU is also defined by another TU of the link
#      (the objects of ntru_lib and ntru_bench, and libhexl.a); otherwise the linker may keep one TU's
#      copy, compiled with other ISA flags, for every caller;
#   and, so that a pass means something: the binary holds functions of kern::scalar and kern::avx512
#   (and kern::ifma when its TU is built), and the ifma TU does contain vpmadd52 instructions.
# Functions are classified by their mangled names (namespace kern::scalar is _ZN4kern6scalar...).
# Exit 0 if every check passes, 1 on a violation, 2 on a usage error (missing files or tools).
# Tools: objdump, readelf, gcc-nm (or NM=...; it reads the LTO objects of ntru_lib), c++filt.
set -u
set -o pipefail

usage() { awk 'NR == 1 { next } /^#/ { sub(/^# ?/, ""); print; next } { exit }' "$0"; exit 2; }
die() { echo "check_isa.sh: error: $*" >&2; exit 2; }

[ $# -ge 1 ] || usage
case "$1" in -h|--help) usage ;; esac
BUILD=$1; shift
HEXL_A=""
while [ $# -gt 0 ]; do
    case "$1" in
        --hexl) [ $# -ge 2 ] || usage; HEXL_A=$2; shift ;;
        -h|--help) usage ;;
        *) die "unknown option '$1'" ;;
    esac
    shift
done

NM=${NM:-gcc-nm}
for tool in objdump readelf c++filt "$NM"; do
    command -v "$tool" > /dev/null 2>&1 || die "$tool not found (NM=... names another nm that reads LTO objects)"
done
[ -d "$BUILD" ] || die "$BUILD is not a directory"
BIN=$BUILD/ntru_bench
[ -x "$BIN" ] || die "$BIN not found: build the tree first (make -C $BUILD)"
KDIR=$BUILD/CMakeFiles/ntru_kern.dir/src/kernels
[ -f "$KDIR/scalar.cpp.o" ] || die "$KDIR/scalar.cpp.o not found: a tree older than R4-2, or not built"
if [ -z "$HEXL_A" ]; then
    # CMakeLists.txt links HEXL from HEXL_DIR/lib (/usr/local/ by default)
    HEXL_DIR=$(sed -n 's/^set(HEXL_DIR "\(.*\)")$/\1/p' "$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$BUILD/CMakeCache.txt")/CMakeLists.txt" 2>/dev/null)
    HEXL_A=${HEXL_DIR:-/usr/local/}/lib/libhexl.a
fi
[ -f "$HEXL_A" ] || die "libhexl.a not found at $HEXL_A (give --hexl PATH)"

KOBJS=()
for t in scalar avx512 ifma; do [ -f "$KDIR/$t.cpp.o" ] && KOBJS+=("$KDIR/$t.cpp.o"); done
OTHER=()
while IFS= read -r f; do OTHER+=("$f"); done < <(find "$BUILD/CMakeFiles" -name '*.o' ! -path '*/ntru_kern.dir/*' ! -path '*/CMakeScratch/*' \
                                                     ! -path '*/CompilerId*' | sort)
[ ${#OTHER[@]} -gt 0 ] || die "no object file of ntru_lib or ntru_bench under $BUILD/CMakeFiles"

fail=0
TMP=$(mktemp -d "${TMPDIR:-/tmp}/check_isa.XXXXXX") || die "mktemp failed"
trap 'rm -rf "$TMP"' EXIT

# per function of the kernel namespaces: "<ns> <mangled> <instructions> <vpmadd52> <zmm>"
scan() {   # $1 = object or binary
    objdump -d --no-show-raw-insn "$1" | awk '
        function flush() { if (ns != "") printf "%s %s %d %d %d\n", ns, fn, ni, nm, nz }
        /^[0-9a-f]+ <[^>]*>:$/ {
            flush()
            fn = $2; sub(/^</, "", fn); sub(/>:$/, "", fn)
            ns = ""; ni = 0; nm = 0; nz = 0
            if (fn ~ /^_ZN[KVRO]*4kern6scalar/)      ns = "scalar"
            else if (fn ~ /^_ZN[KVRO]*4kern6avx512/) ns = "avx512"
            else if (fn ~ /^_ZN[KVRO]*4kern4ifma/)   ns = "ifma"
            next
        }
        ns != "" && /^ +[0-9a-f]+:\t/ { ni++; if ($0 ~ /vpmadd52/) nm++; if ($0 ~ /zmm/) nz++ }
        END { flush() }'
}

check_scan() {   # $1 = file, $2 = label
    local f=$1 label=$2 out
    out=$TMP/scan.$$.$RANDOM
    scan "$f" > "$out" || { echo "  $label: objdump failed"; fail=1; return; }
    awk -v L="$label" '
        { n[$1]++; ins[$1] += $3; m[$1] += $4; z[$1] += $5 }
        $1 == "avx512" && $4 > 0 { print "  VIOLATION " L ": vpmadd52 in kern::avx512 function " $2; bad = 1 }
        $1 == "scalar" && $4 > 0 { print "  VIOLATION " L ": vpmadd52 in kern::scalar function " $2; bad = 1 }
        $1 == "scalar" && $5 > 0 { print "  VIOLATION " L ": zmm register in kern::scalar function " $2; bad = 1 }
        END {
            s = ""
            for (k in n) s = s sprintf("%s%s %d functions, %d instructions, vpmadd52 %d, zmm %d", (s == "" ? "" : "; "), k, n[k], ins[k], m[k], z[k])
            print "  " L ": " (s == "" ? "no kernel function" : s)
            exit bad
        }' "$out" | c++filt
    [ "${PIPESTATUS[0]}" -eq 0 ] || fail=1
    cp "$out" "$TMP/last_scan"
}

echo "check_isa.sh: $BUILD"
echo "1-2. instructions (vpmadd52 only in kern::ifma, no zmm in kern::scalar):"
for o in "${KOBJS[@]}"; do check_scan "$o" "object $(basename "$o")"; done
check_scan "$BIN" "binary ntru_bench"
# sanity: the binary has the kernel functions the build compiled, and the IFMA ones use IFMA
for t in scalar avx512 ifma; do
    [ -f "$KDIR/$t.cpp.o" ] || continue
    if ! awk -v t="$t" '$1 == t { f = 1 } END { exit !f }' "$TMP/last_scan"; then
        echo "  VIOLATION: the binary has no function of kern::$t although its TU is built (stripped binary?)"; fail=1
    fi
done
if [ -f "$KDIR/ifma.cpp.o" ] && ! awk '$1 == "ifma" { m += $4 } END { exit !(m > 0) }' "$TMP/last_scan"; then
    echo "  VIOLATION: no vpmadd52 in the kern::ifma functions of the binary: the instruction check would see nothing"; fail=1
fi

echo "3. ODR (weak and COMDAT symbols of the kernel TUs against the other TUs and libhexl.a):"
: > "$TMP/others"
for o in "${OTHER[@]}" "$HEXL_A"; do
    "$NM" --defined-only "$o" 2>/dev/null | awk 'NF >= 3 { print $3 }' >> "$TMP/others"
done
sort -u "$TMP/others" -o "$TMP/others"
nothers=$(wc -l < "$TMP/others")
[ "$nothers" -gt 0 ] || die "$NM listed no symbol of the other objects (an nm without LTO support? set NM=gcc-nm)"
for o in "${KOBJS[@]}"; do
    {
        nm --defined-only "$o" | awk '$2 ~ /^[WVu]$/ { print $3 }'
        readelf -gW "$o" | sed -n 's/^COMDAT group section \[ *[0-9]*\] `[^`]*'"'"' \[\(.*\)\] contains.*/\1/p'
    } | sort -u > "$TMP/weak"
    nweak=$(wc -l < "$TMP/weak")
    shared=$(comm -12 "$TMP/weak" "$TMP/others")
    if [ -n "$shared" ]; then
        echo "  VIOLATION $(basename "$o"): weak/COMDAT symbols also defined by another TU:"
        echo "$shared" | c++filt | sed 's/^/    /'
        fail=1
    else
        echo "  $(basename "$o"): $nweak weak/COMDAT symbols, none defined by another TU"
    fi
done
echo "  (other TUs: ${#OTHER[@]} objects of ntru_lib / ntru_bench and $(basename "$HEXL_A"), $nothers defined symbols)"

if [ $fail -ne 0 ]; then echo "check_isa.sh: FAIL"; exit 1; fi
echo "check_isa.sh: PASS"
exit 0

#!/bin/bash
# T8 (R4-2): static instruction-set and ODR checks of the kernel TUs (design_kernels 6.3 and 10).
#
#   check_isa.sh BUILD_DIR [--hexl LIBHEXL_A]
#
# BUILD_DIR is a configured and built tree (cmake -S . -B BUILD_DIR ...; make -C BUILD_DIR): its
# ntru_bench and the object files of ntru_kern (the kernel TUs), ntru_lib and ntru_bench are read,
# nothing is built. The kernel TUs and their instruction-set class: scalar.cpp (scalar), avx512.cpp
# (avx512), ifma.cpp and ifma_u32.cpp (ifma: R4-2b compiles the ifma back end's U32 blocks in a second
# TU with the same flags). Checks:
#   1. no vpmadd52* instruction in any function of an avx512 or scalar kernel TU, in the kernel
#      objects and in the binary (an AVX-512 CPU without IFMA must be able to run them);
#   2. no zmm register in any function of the scalar kernel TU (the portable path);
#   3. ODR: no weak or COMDAT symbol defined in a kernel TU is also defined by another TU of the link
#      (the other kernel TUs, the objects of ntru_lib and ntru_bench, and libhexl.a); otherwise the
#      linker may keep one TU's copy, compiled with other ISA flags, for every caller;
#   and, so that a pass means something: the binary holds functions of every kernel TU the build
#   compiled, and the ifma TUs' functions do contain vpmadd52 instructions.
# A function belongs to a TU by where it is defined, whatever its name: in a kernel object every
# function is that TU's (kern::<isa>, its anonymous namespace, or any other name: the blocks of the
# MAC (R4-2b) included); in the binary, a function is a TU's if that TU's object defines a function
# of its name (every FUNC symbol of the object, local ones included). A name two kernel objects define
# counts for both (ifma.cpp and ifma_u32.cpp instantiate some of the same internal templates).
# Information (not a check): zmm stack accesses (spill stores and reloads relative to rsp / rbp) of
# the MIDDLE-shape scatter bodies with their own D (the hot blocks of the layers m >= 1: K = 4 with
# S = 4, and, R4-3b, K = 8 with S = 8 in key-major order; exact and approximate gadgets), per TU and
# D, with a WARNING when an IFMA52 K = 4 exact one with D <= 5, or an IFMA52 K = 8 one, has any (the
# design keeps them at 0).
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

KTUS=()
for t in scalar avx512 ifma ifma_u32; do [ -f "$KDIR/$t.cpp.o" ] && KTUS+=("$t"); done
OTHER=()
while IFS= read -r f; do OTHER+=("$f"); done < <(find "$BUILD/CMakeFiles" -name '*.o' ! -path '*/ntru_kern.dir/*' ! -path '*/CMakeScratch/*' \
                                                     ! -path '*/CompilerId*' | sort)
[ ${#OTHER[@]} -gt 0 ] || die "no object file of ntru_lib or ntru_bench under $BUILD/CMakeFiles"

fail=0
TMP=$(mktemp -d "${TMPDIR:-/tmp}/check_isa.XXXXXX") || die "mktemp failed"
trap 'rm -rf "$TMP"' EXIT

# the functions each kernel object defines, "<tu> <mangled>" (every FUNC symbol, local ones included)
: > "$TMP/fnames"
for t in "${KTUS[@]}"; do
    readelf -sW "$KDIR/$t.cpp.o" | awk -v t="$t" '$4 == "FUNC" && $7 != "UND" { print t, $8 }' >> "$TMP/fnames" \
        || die "readelf failed on $KDIR/$t.cpp.o"
done

# per function: "<tu> <mangled> <instructions> <vpmadd52> <zmm>". $2 = the TU of every function of the file
# (a kernel object), or "" (the binary: the TU(s) whose object defines the function's name, else none)
scan() {   # $1 = object or binary, $2 = TU or ""
    objdump -d --no-show-raw-insn "$1" | awk -v tu="$2" -v names="$TMP/fnames" '
        BEGIN {
            if (tu == "") while ((getline line < names) > 0) {
                split(line, f, " ")
                owner[f[2]] = (f[2] in owner) ? owner[f[2]] " " f[1] : f[1]
            }
        }
        function flush(   n, i, ts) {
            if (fn == "") return
            if (tu != "") { print tu, fn, ni, nm, nz; return }
            if (!(fn in owner)) return
            n = split(owner[fn], ts, " ")
            for (i = 1; i <= n; i++) print ts[i], fn, ni, nm, nz
        }
        /^[0-9a-f]+ <[^>]*>:$/ {
            flush()
            fn = $2; sub(/^</, "", fn); sub(/>:$/, "", fn)
            ni = 0; nm = 0; nz = 0
            next
        }
        fn != "" && /^ +[0-9a-f]+:\t/ { ni++; if ($0 ~ /vpmadd52/) nm++; if ($0 ~ /zmm/) nz++ }
        END { flush() }'
}

check_scan() {   # $1 = file, $2 = TU or "", $3 = label
    local f=$1 tu=$2 label=$3 out
    out=$TMP/scan.$$.$RANDOM
    scan "$f" "$tu" > "$out" || { echo "  $label: objdump failed"; fail=1; return; }
    awk -v L="$label" '
        function cls(t) { return t ~ /^ifma/ ? "ifma" : t }
        { n[$1]++; ins[$1] += $3; m[$1] += $4; z[$1] += $5 }
        cls($1) == "avx512" && $4 > 0 { print "  VIOLATION " L ": vpmadd52 in a function of the avx512 TU: " $2; bad = 1 }
        cls($1) == "scalar" && $4 > 0 { print "  VIOLATION " L ": vpmadd52 in a function of the scalar TU: " $2; bad = 1 }
        cls($1) == "scalar" && $5 > 0 { print "  VIOLATION " L ": zmm register in a function of the scalar TU: " $2; bad = 1 }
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
echo "1-2. instructions (vpmadd52 only in the ifma TU, no zmm in the scalar TU; every function of each kernel TU):"
for t in "${KTUS[@]}"; do check_scan "$KDIR/$t.cpp.o" "$t" "object $t.cpp.o"; done
check_scan "$BIN" "" "binary ntru_bench"
# sanity: the binary has functions of every kernel TU the build compiled, and the ifma ones use IFMA
for t in "${KTUS[@]}"; do
    if ! awk -v t="$t" '$1 == t { f = 1 } END { exit !f }' "$TMP/last_scan"; then
        echo "  VIOLATION: the binary has no function of the $t TU although it is built (stripped binary?)"; fail=1
    fi
done
for t in "${KTUS[@]}"; do
    case "$t" in ifma*) ;; *) continue ;; esac
    if ! awk -v t="$t" '$1 == t { m += $4 } END { exit !(m > 0) }' "$TMP/last_scan"; then
        echo "  VIOLATION: no vpmadd52 in the $t TU's functions of the binary: the instruction check would see nothing"; fail=1
    fi
done

# information: zmm stack accesses of the hot scatter bodies (MIDDLE shape, own D), per kernel TU: K = 4 (S = 4) and,
# R4-3b, K = 8 (S = 8, key-major order), of exact and approximate gadgets. --show-all-symbols: a body GCC folded into
# another with the same code (identical code folding: an approximate gadget's MIDDLE body is the exact one's) is an
# alias at the same address, listed with the counts of that code.
echo "   zmm stack accesses (spills) of the MIDDLE scatter bodies (information; K=4 S=4 and K=8 S=8, exact and approximate gadgets,"
echo "   stored (s) / derived (d) K_0, by D):"
for t in "${KTUS[@]}"; do
    objdump -d --no-show-raw-insn --show-all-symbols -C "$KDIR/$t.cpp.o" | awk -v t="$t" '
        function record(fn,   s, mac, f, d, der, k, key) {
            gsub(/kern::[a-z0-9_]+::\(anonymous namespace\)::/, "", fn)
            # scatter_body<Mac, true, S, K, D, derived, false, exact>: aligned, (S, K) = (4, 4) or (8, 8), its own D (not 0:
            # the runtime-D body), the MIDDLE shape (no wrap)
            if (!match(fn, /scatter_body<[A-Za-z0-9_]+(<[A-Za-z0-9_]+>)?, true, (4u, 4u|8u, 8u), [1-9][0-9]*u, (false|true), false, (true|false)>/)) return
            s = substr(fn, RSTART, RLENGTH)
            split(s, f, ", ")
            mac = f[1]; sub(/^scatter_body</, "", mac)
            k = f[4]; sub(/u$/, "", k)
            d = f[5]; sub(/u$/, "", d); der = f[6]
            key = mac ": K" k (f[8] ~ /^false/ ? " approximate" : "")
            if (key in seen_d && index(seen_d[key], " D" d (der == "true" ? "d" : "s") "=")) return
            seen_d[key] = seen_d[key] " D" d (der == "true" ? "d" : "s") "=" nz
            if (!(key in seen)) { seen[key] = 1; order[++no] = key }
            if (mac == "MacIFMA52" && k == "4" && f[8] ~ /^true/ && der == "false" && d + 0 <= 5 && nz > 0) warn = warn " D=" d "(" nz ")"
            if (mac == "MacIFMA52" && k == "8" && nz > 0) warn8 = warn8 " D=" d (f[8] ~ /^false/ ? " approximate" : "") "(" nz ")"
        }
        function flush(   i) {
            for (i = 1; i <= ng; i++) record(grp[i])
            ng = 0
        }
        /^[0-9a-f]+ <.*>:$/ {
            name = $0; sub(/^[0-9a-f]+ </, "", name); sub(/>:$/, "", name)
            if (ng > 0 && ni == 0) { grp[++ng] = name; next }   # another symbol at the same address
            flush(); grp[ng = 1] = name; nz = 0; ni = 0; next
        }
        ng > 0 && /^ +[0-9a-f]+:\t/ { ni++; if ($0 ~ /zmm/ && $0 ~ /\(%(rsp|rbp)\)/) nz++ }
        END {
            flush()
            for (i = 1; i <= no; i++) print "     " t ": " order[i] ":" seen_d[order[i]]
            if (warn != "") print "     WARNING " t ": zmm spills in the IFMA52 K=4 stored blocks with D <= 5:" warn
            if (warn8 != "") print "     WARNING " t ": zmm spills in the IFMA52 K=8 (key-major) blocks:" warn8
        }'
done

echo "3. ODR (weak and COMDAT symbols of each kernel TU against every other TU: the other kernel TUs, ntru_lib, ntru_bench, libhexl.a):"
: > "$TMP/others"
for o in "${OTHER[@]}" "$HEXL_A"; do
    "$NM" --defined-only "$o" 2>/dev/null | awk 'NF >= 3 { print $3 }' >> "$TMP/others"
done
sort -u "$TMP/others" -o "$TMP/others"
nothers=$(wc -l < "$TMP/others")
[ "$nothers" -gt 0 ] || die "$NM listed no symbol of the other objects (an nm without LTO support? set NM=gcc-nm)"
for t in "${KTUS[@]}"; do
    "$NM" --defined-only "$KDIR/$t.cpp.o" | awk 'NF >= 3 { print $3 }' | sort -u > "$TMP/defs.$t" || die "$NM failed on $t.cpp.o"
done
for t in "${KTUS[@]}"; do
    o=$KDIR/$t.cpp.o
    {
        nm --defined-only "$o" | awk '$2 ~ /^[WVu]$/ { print $3 }'
        readelf -gW "$o" | sed -n 's/^COMDAT group section \[ *[0-9]*\] `[^`]*'"'"' \[\(.*\)\] contains.*/\1/p'
    } | sort -u > "$TMP/weak"
    nweak=$(wc -l < "$TMP/weak")
    # every other TU of the link: the non-kernel objects and libhexl.a, and the other kernel objects
    cp "$TMP/others" "$TMP/others.$t"
    for u in "${KTUS[@]}"; do [ "$u" = "$t" ] || cat "$TMP/defs.$u" >> "$TMP/others.$t"; done
    sort -u "$TMP/others.$t" -o "$TMP/others.$t"
    shared=$(comm -12 "$TMP/weak" "$TMP/others.$t")
    if [ -n "$shared" ]; then
        echo "  VIOLATION $t.cpp.o: weak/COMDAT symbols also defined by another TU:"
        echo "$shared" | c++filt | sed 's/^/    /'
        fail=1
    else
        echo "  $t.cpp.o: $nweak weak/COMDAT symbols, none defined by another TU"
    fi
done
echo "  (the other TUs of a kernel TU: the other kernel objects among ${KTUS[*]}, and ${#OTHER[@]} objects of ntru_lib /" \
     "ntru_bench and $(basename "$HEXL_A") with $nothers defined symbols)"

if [ $fail -ne 0 ]; then echo "check_isa.sh: FAIL"; exit 1; fi
echo "check_isa.sh: PASS"
exit 0

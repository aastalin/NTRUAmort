#!/bin/bash
# Bit-identity protocol (R4-0): record the BITID, CIPHERTEXT_HASH and FAILURE_HASH lines of a matrix
# of FIXED_SEED builds, or check a tree against such a record (a "golden" file).
#
#   bitid.sh record OUT    [--quick|--full] [--src DIR] [--build DIR] [--cmake '<-D options>'] [--env '<VAR=v ...>'] [--only NAME[,NAME]]
#   bitid.sh check GOLDEN  [same options]
#   bitid.sh compare GOLDEN NEW   (two existing records, nothing is built or run)
#
# Every configuration is configured out of tree with -DFIXED_SEED=7 plus its own options (and the
# --cmake extras), built (ntru_bench) and run twice: BOOTSTRAP with -DBENCH_ITERS=1, and
# FAILURE_PROBABILITY with -DFAIL_TRIALS=4 -DFAIL_KEYS=2 (LEGACY configurations: BOOTSTRAP only).
# The function is chosen at compile time, so each configuration is built once per function.
# "check" prints a PASS/FAIL table per configuration and exits 1 on any changed or missing line;
# lines that exist only in the new tree are listed as "added" and do not fail.
# Golden files are machine-specific: keep them outside the repository (the script refuses to
# write a record or a build directory inside the source tree).
set -u
set -o pipefail

SEED=7
usage() {
    sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'
    exit 2
}
die() { echo "bitid.sh: error: $*" >&2; exit 2; }

# compare a golden record with a new one: key = every word but the last, value = the last word;
# a key that repeats gets #2, #3, ... Only the configurations of the new record are compared.
compare() {   # $1 = golden, $2 = new
    awk '
    function kv(line,   n, a, i) {
        n = split(line, a, " "); KEY = a[1]
        for (i = 2; i < n; i++) KEY = KEY " " a[i]
        VAL = a[n]
    }
    /^#/ || NF < 3 { next }
    FNR == NR { kv($0); c = ++gc[KEY]; if (c > 1) KEY = KEY "#" c
                gv[KEY] = VAL; gk[++gn] = KEY; gcf[$1 " " $2] = 1; next }
    { kv($0); c = ++nc[KEY]; if (c > 1) KEY = KEY "#" c
      nv[KEY] = VAL; nk[++nn] = KEY; cf = $1 " " $2
      if (!(cf in ran)) { ran[cf] = 1; order[++ncf] = cf }
      if (($3 == "BUILD" && VAL != "ok") || ($3 == "EXIT" && VAL != "0")) note[++nnote] = $0 }
    END {
        for (i = 1; i <= gn; i++) {
            k = gk[i]; split(k, w, " "); cf = w[1] " " w[2]
            if (!(cf in ran)) { notrun[cf] = 1; continue }
            if (k in nv) {
                if (nv[k] == gv[k]) same[cf]++
                else { changed[cf]++; det[++nd] = sprintf("  changed  %s: %s -> %s", k, gv[k], nv[k]) }
            } else { missing[cf]++; det[++nd] = sprintf("  missing  %s (golden %s)", k, gv[k]) }
        }
        for (i = 1; i <= nn; i++) {
            k = nk[i]; split(k, w, " "); cf = w[1] " " w[2]
            if (!(k in gv)) { added[cf]++; add[++na] = sprintf("  added    %s %s", k, nv[k]) }
        }
        printf "%-24s %-20s %-9s %6s %8s %8s %6s\n", "CONFIGURATION", "FUNCTION", "STATUS", "same", "changed", "missing", "added"
        bad = 0
        for (i = 1; i <= ncf; i++) {
            cf = order[i]; split(cf, w, " ")
            st = (cf in gcf) ? ((changed[cf] + missing[cf]) ? "FAIL" : "PASS") : "NO-GOLDEN"
            if (st == "FAIL") bad = 1
            printf "%-24s %-20s %-9s %6d %8d %8d %6d\n", w[1], w[2], st, same[cf], changed[cf], missing[cf], added[cf]
        }
        nr = 0; for (cf in notrun) nr++
        if (nr) printf "(%d configuration/function pairs of the golden file were not run here)\n", nr
        for (i = 1; i <= nnote; i++) printf "(note, new record: %s)\n", note[i]
        if (nd) { print ""; print "changed or missing lines:"; for (i = 1; i <= nd; i++) print det[i] }
        if (na) { print ""; print "added lines (not failures):"; for (i = 1; i <= na; i++) print add[i] }
        print ""
        print (bad ? "bitid check: FAIL" : "bitid check: PASS")
        exit bad
    }' "$1" "$2"
}

[ $# -ge 2 ] || usage
MODE=$1; FILE=$2; shift 2
case "$MODE" in record|check|compare) ;; *) usage ;; esac
if [ "$MODE" = compare ]; then
    [ $# -eq 1 ] || usage
    [ -f "$FILE" ] || die "golden file $FILE not found"
    [ -f "$1" ] || die "record $1 not found"
    compare "$FILE" "$1"
    exit
fi

MATRIX=quick
SRC=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${TMPDIR:-/tmp}/ntru_bitid
CMAKE_EXTRA=""
RUN_ENV=""
ONLY=""
while [ $# -gt 0 ]; do
    case "$1" in
        --quick) MATRIX=quick ;;
        --full)  MATRIX=full ;;
        --src)   [ $# -ge 2 ] || usage; SRC=$2; shift ;;
        --build) [ $# -ge 2 ] || usage; BUILD=$2; shift ;;
        --cmake) [ $# -ge 2 ] || usage; CMAKE_EXTRA=$2; shift ;;
        --env)   [ $# -ge 2 ] || usage; RUN_ENV=$2; shift ;;
        --only)  [ $# -ge 2 ] || usage; ONLY=$2; shift ;;
        -h|--help) usage ;;
        *) die "unknown option '$1'" ;;
    esac
    shift
done

[ -f "$SRC/CMakeLists.txt" ] || die "--src $SRC has no CMakeLists.txt"
SRC=$(realpath "$SRC")
BUILD=$(realpath -m "$BUILD")
case "$BUILD/" in "$SRC"/*) die "--build $BUILD is inside the source tree $SRC (build out of tree only)" ;; esac
mkdir -p "$BUILD" || die "cannot create --build $BUILD"
if [ "$MODE" = record ]; then
    case "$(realpath -m "$FILE")" in "$SRC"/*) die "$FILE is inside the source tree: golden files are machine-specific, keep them outside the repository" ;; esac
    mkdir -p "$(dirname "$FILE")" || die "cannot create the directory of $FILE"
else
    [ -f "$FILE" ] || die "golden file $FILE not found"
fi
for v in $RUN_ENV; do
    case "$v" in *=*) ;; *) die "--env expects VAR=value words (got '$v')" ;; esac
done

# configurations: "name|options"; LEGACY ones run BOOTSTRAP only
P2="-DACC_PARAM=VAR8 -DENABLE_P2=ON"
CONFIGS=()
add_n() {   # the full matrix rows of one ring degree
    local n=$1 P="-DPARAM=CONFIG_AMORTIZED_$1" parity
    case $n in
        2048) parity="$P2 -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 -DMSG_BITS=2" ;;
        4096) parity="$P2 -DACC_WIDTHS=5,5,5,5,5 -DKS_PARAM=SHORT -DMSG_BITS=2" ;;
        8192) parity="$P2 -DKS_BQ=8 -DKS_DROP=5 -DMSG_BITS=2" ;;
    esac
    CONFIGS+=("${n}_paper_p0|$P"
              "${n}_var8_p0|$P -DACC_PARAM=VAR8"
              "${n}_var8_p2|$P $P2"
              "${n}_var8_p2_lut2|$P $P2 -DMSG_BITS=2"
              "${n}_var8_p2_twokey|$P $P2 -DTWO_KEY=ON"
              "${n}_parity|$P $parity"
              "${n}_var8_p2_k0|$P $P2 -DP2_DERIVE_K0=ON"
              "${n}_paper_legacy|$P -DLEGACY_BOOTSTRAP=ON")
}
if [ "$MATRIX" = quick ]; then
    P="-DPARAM=CONFIG_AMORTIZED_2048"
    CONFIGS=("2048_paper_p0|$P"
             "2048_var8_p2|$P $P2"
             "2048_var8_p2_lut2|$P $P2 -DMSG_BITS=2"
             "2048_var8_p2_twokey|$P $P2 -DTWO_KEY=ON")
else
    for n in 2048 4096 8192; do add_n $n; done
fi
if [ -n "$ONLY" ]; then
    SELECTED=()
    for name in ${ONLY//,/ }; do
        found=""
        for c in "${CONFIGS[@]}"; do [ "${c%%|*}" = "$name" ] && { SELECTED+=("$c"); found=1; }; done
        [ -n "$found" ] || die "--only: no configuration '$name' in the $MATRIX matrix (names: $(for c in "${CONFIGS[@]}"; do printf '%s ' "${c%%|*}"; done))"
    done
    CONFIGS=("${SELECTED[@]}")
fi

# run the matrix; record lines "<config> <function> <line>"
run_matrix() {   # $1 = record file
    local rec=$1 total=0 i=0 c name opts fn dir fopts rc cache home
    for c in "${CONFIGS[@]}"; do
        case "$c" in *LEGACY_BOOTSTRAP=ON*) total=$((total+1)) ;; *) total=$((total+2)) ;; esac
    done
    {
        echo "# bitid record ($MODE): matrix $MATRIX, FIXED_SEED=$SEED"
        echo "# src $SRC ($(git -C "$SRC" rev-parse --short HEAD 2>/dev/null || echo 'not a git tree')$( [ -n "$(git -C "$SRC" status --porcelain 2>/dev/null)" ] && echo ', modified'))"
        echo "# cmake extras: '$CMAKE_EXTRA'; run env: '$RUN_ENV'; $(date -u '+%Y-%m-%d %H:%M UTC'), $(hostname)"
    } > "$rec"
    for c in "${CONFIGS[@]}"; do
        name=${c%%|*}; opts=${c#*|}
        for fn in BOOTSTRAP FAILURE_PROBABILITY; do
            case "$opts" in *LEGACY_BOOTSTRAP=ON*) [ $fn = BOOTSTRAP ] || continue ;; esac
            i=$((i+1))
            dir=$BUILD/$name/$fn
            fopts="-DBENCH_ITERS=1"
            [ $fn = FAILURE_PROBABILITY ] && fopts="-DFAIL_TRIALS=4 -DFAIL_KEYS=2"
            # a build directory made from another source tree is started afresh; the cache is
            # always dropped, so that no cached option (ENABLE_PROFILE, ...) leaks between runs
            cache=$dir/CMakeCache.txt
            if [ -f "$cache" ]; then
                home=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$cache")
                [ "$home" = "$SRC" ] || rm -rf "$dir"
            fi
            mkdir -p "$dir"
            rm -f "$cache"
            printf '[%d/%d] %-22s %-19s ' "$i" "$total" "$name" "$fn" >&2
            # shellcheck disable=SC2086  (options are words)
            if ! cmake -S "$SRC" -B "$dir" -DFIXED_SEED=$SEED $opts $fopts $CMAKE_EXTRA -DSELECTED_FUNC=$fn > "$dir/cmake.log" 2>&1; then
                echo "$name $fn BUILD failed" >> "$rec"; echo "cmake FAILED ($dir/cmake.log)" >&2; continue
            fi
            if ! nice -n 10 make -C "$dir" -j4 ntru_bench > "$dir/make.log" 2>&1; then
                echo "$name $fn BUILD failed" >> "$rec"; echo "make FAILED ($dir/make.log)" >&2; continue
            fi
            echo "$name $fn BUILD ok" >> "$rec"
            # shellcheck disable=SC2086
            (cd "$dir" && env $RUN_ENV nice -n 10 ./ntru_bench > run.log 2>&1); rc=$?
            echo "$name $fn EXIT $rc" >> "$rec"
            grep -a -E '^(BITID |CIPHERTEXT_HASH |FAILURE_HASH )' "$dir/run.log" | sed "s/^/$name $fn /" >> "$rec" || true
            echo "exit $rc, $(grep -a -c -E '^(BITID |CIPHERTEXT_HASH |FAILURE_HASH )' "$dir/run.log") lines" >&2
        done
    done
}

if [ "$MODE" = record ]; then
    run_matrix "$FILE"
    echo "bitid.sh: recorded $(grep -vc '^#' "$FILE") lines in $FILE" >&2
    exit 0
fi
NEW=$BUILD/last_check.txt
run_matrix "$NEW"
echo "bitid.sh: new record in $NEW" >&2
compare "$FILE" "$NEW"

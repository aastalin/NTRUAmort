#!/bin/bash
# Bit-identity protocol (R4-0): record the BITID, CIPHERTEXT_HASH and FAILURE_HASH lines of a matrix
# of FIXED_SEED builds, or check a tree against such a record (a "golden" file).
#
#   bitid.sh record OUT    [--quick|--full] [--src DIR] [--build DIR] [--cmake '<-D options>'] [--env '<VAR=v ...>'] [--only NAME[,NAME]]
#   bitid.sh check GOLDEN  [same options]
#   bitid.sh compare GOLDEN NEW [--only NAME[,NAME]]   (two existing records, nothing is built or run)
#
# Every configuration is configured out of tree with -DFIXED_SEED=7 plus its own options (and the
# --cmake extras), built (ntru_bench) and run twice: BOOTSTRAP with -DBENCH_ITERS=1, and
# FAILURE_PROBABILITY with -DFAIL_TRIALS=4 -DFAIL_KEYS=2 (LEGACY configurations: BOOTSTRAP only).
# The function is chosen at compile time, so each configuration is built once per function.
# "check" prints a PASS/FAIL table per configuration and function and exits 1 on any changed or
# missing line, on a golden pair (configuration, function) of the selected configurations that the
# new record lacks, on a build or run that failed in the new tree, and when no pair was compared;
# lines that exist only in the new tree are listed as "added" and do not fail.
# "record" exits 1 when a build or run failed (the record is still written). Errors in the
# arguments exit 2. Golden files are machine-specific: keep them outside the repository (the
# script refuses to write a record or a build directory inside the source tree).
#
# Threads (R4-5): every output is bit-identical for any thread count and schedule, so a threaded
# tree is checked against the serial golden with every line equal, e.g.
#   bitid.sh check GOLDEN --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=4'
#   (then --env 'OMP_NUM_THREADS=1', and --env 'OMP_NUM_THREADS=4 NTRU_THREAD_SCHED=static').
# The record keeps each run's thread count and schedule (from its "threads:" report line) as a
# comment, and record/check print how many runs used which; that is not part of the comparison.
# Runs with other --env values reuse a build directory: cmake and make rebuild nothing then.
#
# Kernels (R4-2): every back end gives bit-identical outputs, so a tree run under another back end is
# checked against the same golden with every line equal, e.g.
#   bitid.sh check GOLDEN --full --env 'NTRU_KERNELS=auto'   (or avx512, scalar, hexl; or --cmake '-DKERNELS=AUTO')
# The record keeps each run's resolved back end (from its "kernels:" report line) as a comment, and
# record/check print how many runs used which (e.g. "kernels=avx512 in 51 runs"); not compared either.
set -u
set -o pipefail

SEED=7
usage() {   # the comment block above
    awk 'NR == 1 { next } /^#/ { sub(/^# ?/, ""); print; next } { exit }' "$0"
    exit 2
}
die() { echo "bitid.sh: error: $*" >&2; exit 2; }

# number of record lines (not comments, at least 3 words) of $1
records() { awk '!/^#/ && NF >= 3 { n++ } END { print n + 0 }' < "$1"; }

# Compare a golden record with a new one. A line's key is every word but the last and its value is
# the last word, compared as text (0 and -0, or 1 and 1.0, differ); a key that repeats gets #2, #3, ...
# Only the configurations named in $3 are compared (space-separated; empty: all), in both records.
# Every golden pair (configuration, function) of those must be in the new record (else MISSING);
# a new pair without golden lines is NO-GOLDEN (not a failure); a pair whose build or run failed in
# the new record fails; and at least one pair must be in both records.
compare() {   # $1 = golden, $2 = new, $3 = configurations
    BITID_GOLDEN=$1 awk -v SEL="$3" '
    function kv(line,   n, a, i) {
        n = split(line, a, " "); KEY = a[1]
        for (i = 2; i < n; i++) KEY = KEY " " a[i]
        VAL = a[n] ""
    }
    BEGIN {
        nsel = split(SEL, s, " "); for (i = 1; i <= nsel; i++) sel[s[i]] = 1
        GOLDEN = ENVIRON["BITID_GOLDEN"]   # not -v, which would expand backslashes in the path
        while ((getline line < GOLDEN) > 0) {
            if (line ~ /^#/ || split(line, f, " ") < 3) continue
            cf = f[1] " " f[2]
            if (nsel && !(f[1] in sel)) { if (!(cf in outside)) { outside[cf] = 1; nout++ }; continue }
            kv(line); c = ++gc[KEY]; if (c > 1) KEY = KEY "#" c
            gv[KEY] = VAL; gk[++gn] = KEY
            if (!(cf in gcf)) { gcf[cf] = 1; gorder[++ngp] = cf }
        }
        close(GOLDEN)
    }
    /^#/ || NF < 3 { next }
    nsel && !($1 in sel) { next }
    { kv($0); c = ++nc[KEY]; if (c > 1) KEY = KEY "#" c
      nv[KEY] = VAL; nk[++nn] = KEY; cf = $1 " " $2
      if (!(cf in ran)) { ran[cf] = 1; order[++np] = cf }
      if (($3 == "BUILD" && VAL != "ok") || ($3 == "EXIT" && VAL != "0")) { broken[cf] = 1; bl[++nb] = $0 } }
    END {
        for (i = 1; i <= ngp; i++) if (!(gorder[i] in ran)) { absent[gorder[i]] = 1; order[++np] = gorder[i] }
        for (i = 1; i <= gn; i++) {
            k = gk[i]; split(k, w, " "); cf = w[1] " " w[2]
            if (k in nv) {
                if (nv[k] == gv[k]) same[cf]++
                else { changed[cf]++; det[++nd] = sprintf("  changed  %s: %s -> %s", k, gv[k], nv[k]) }
            } else {
                missing[cf]++
                if (!(cf in absent)) det[++nd] = sprintf("  missing  %s (golden %s)", k, gv[k])
            }
        }
        for (i = 1; i <= nn; i++) {
            k = nk[i]; split(k, w, " "); cf = w[1] " " w[2]
            if (!(k in gv)) { added[cf]++; add[++na] = sprintf("  added    %s %s", k, nv[k]) }
        }
        printf "%-24s %-20s %-9s %6s %8s %8s %6s\n", "CONFIGURATION", "FUNCTION", "STATUS", "same", "changed", "missing", "added"
        bad = 0; compared = 0
        for (i = 1; i <= np; i++) {
            cf = order[i]; split(cf, w, " ")
            if (cf in absent)   st = "MISSING"
            else if (cf in gcf) { compared++; st = ((changed[cf] + missing[cf]) || (cf in broken)) ? "FAIL" : "PASS" }
            else                st = (cf in broken) ? "FAIL" : "NO-GOLDEN"
            if (st == "FAIL" || st == "MISSING") bad = 1
            printf "%-24s %-20s %-9s %6d %8d %8d %6d\n", w[1], w[2], st, same[cf], changed[cf], missing[cf], added[cf]
        }
        if (nout) printf "(%d configuration/function pairs of the golden file are outside the selected configurations: not compared)\n", nout
        if (nb) { print ""; print "builds or runs that failed in the new record (failures):"; for (i = 1; i <= nb; i++) print "  " bl[i] }
        if (nd) { print ""; print "changed or missing lines:"; for (i = 1; i <= nd; i++) print det[i] }
        if (na) { print ""; print "added lines (not failures):"; for (i = 1; i <= na; i++) print add[i] }
        print ""
        if (!compared) { bad = 1; print "no configuration/function pair is in both records: nothing was compared" }
        print (bad ? "bitid check: FAIL" : "bitid check: PASS")
        exit bad
    }' < "$2"
}

[ $# -ge 2 ] || usage
MODE=$1; FILE=$2; shift 2
case "$MODE" in record|check|compare) ;; *) usage ;; esac
if [ "$MODE" = compare ]; then
    [ $# -ge 1 ] || usage
    NEW=$1; shift
    ONLY=""
    while [ $# -gt 0 ]; do
        case "$1" in
            --only) [ $# -ge 2 ] || usage; ONLY=$2; shift ;;
            -h|--help) usage ;;
            *) die "compare takes only --only (got '$1')" ;;
        esac
        shift
    done
    [ -f "$FILE" ] && [ -r "$FILE" ] || die "golden file $FILE not found"
    [ -f "$NEW" ] && [ -r "$NEW" ] || die "record $NEW not found"
    [ "$(realpath "$FILE")" != "$(realpath "$NEW")" ] || die "$FILE and $NEW are the same file: nothing to compare"
    [ "$(records "$FILE")" -gt 0 ] || die "golden file $FILE has no record lines (empty, or only the header of an interrupted record)"
    for name in ${ONLY//,/ }; do
        cat "$FILE" "$NEW" | awk -v n="$name" '!/^#/ && $1 == n { f = 1 } END { exit !f }' \
            || die "--only: no configuration '$name' in $FILE or $NEW"
    done
    compare "$FILE" "$NEW" "${ONLY//,/ }"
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
for v in $RUN_ENV; do
    case "$v" in *=*) ;; *) die "--env expects VAR=value words (got '$v')" ;; esac
done

# configurations: "name|options"; LEGACY ones run BOOTSTRAP only
P2="-DACC_PARAM=VAR8 -DENABLE_P2=ON"
# R4-1: the raised external key switch (2-bit LUT, two keys, claim 2^-120): n=2048 at 2^26 with the
# gadget (64, 3, 8), n=4096/8192 at 2^27 with the default gadget of include/Param.h
raised() {   # $1 = n
    local r="$P2 -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120"
    case $1 in
        2048) echo "$r -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8" ;;
        *)    echo "$r -DKS_QBITS=27" ;;
    esac
}
# R4-3 (Stack A): the P2 schedule of the plan 7.1 preset of each n (items 1 + 3: the raised preset plus this schedule)
stacka() {   # $1 = n
    case $1 in
        2048) echo "2/A4,3/A4,3/A4" ;;
        4096) echo "2/A4,3/A4,3/A4,2/A4" ;;
        8192) echo "2/A4,3/A4,3/A4,3/A4" ;;
    esac
}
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
              "${n}_paper_legacy|$P -DLEGACY_BOOTSTRAP=ON"
              "${n}_raised|$P $(raised $n)")
    # R4-3 (Stack A): the preset with its schedule; n=2048 also the 2^-100 point (the parity row's flags plus a schedule)
    # and an exact NAND schedule with K = 8 layers; n=8192 untagged layers with ACC_DROP_BITS (every layer A4)
    CONFIGS+=("${n}_stacka|$P $(raised $n) -DP2_SCHEDULE=$(stacka $n)")
    case $n in
        2048) CONFIGS+=("2048_stacka_q|$P $P2 -DMSG_BITS=2 -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 -DP2_SCHEDULE=2/A5,3/A4,3/A5"
                        "2048_stacka_exact|$P $P2 -DP2_SCHEDULE=2,3,3") ;;
        8192) CONFIGS+=("8192_stacka_drop|$P $P2 -DMSG_BITS=2 -DKS_BQ=8 -DKS_DROP=5 -DP2_SCHEDULE=2,3,3,3 -DACC_DROP_BITS=7") ;;
    esac
}
if [ "$MATRIX" = quick ]; then
    P="-DPARAM=CONFIG_AMORTIZED_2048"
    CONFIGS=("2048_paper_p0|$P"
             "2048_var8_p2|$P $P2"
             "2048_var8_p2_lut2|$P $P2 -DMSG_BITS=2"
             "2048_var8_p2_twokey|$P $P2 -DTWO_KEY=ON"
             "2048_raised|$P $(raised 2048)"
             "2048_stacka|$P $(raised 2048) -DP2_SCHEDULE=$(stacka 2048)")
else
    for n in 2048 4096 8192; do add_n $n; done
    # R4-4 (full matrix only, n=2048): the 4b presets (4-word and 8-word CBD keys, Q >= 2^26, MSG_BITS=3), the
    # sigma_e floor with a smaller h, and kappa. Their pairs are NO-GOLDEN against a golden older than R4-4.
    P="-DPARAM=CONFIG_AMORTIZED_2048"
    CONFIGS+=("2048_var16_lut2|$P -DACC_PARAM=VAR16 -DENABLE_P2=ON -DMSG_BITS=2"
              "2048_var64_lut3|$P -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DTWO_KEY_SIGMA=2 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6"
              "2048_var128_lut3|$P -DACC_PARAM=VAR128 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DTWO_KEY_SIGMA=2 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6"
              "2048_qsigma_h35|$P $P2 -DTWO_KEY=ON -DHAMMING=35 -DL_POS=8 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26"
              "2048_kappa2|$P $P2 -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-56 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DLUT_KAPPA=2")
    # R4-4 part two (full matrix only): the Phase-B 3-bit and 4-bit lines of n=2048 (K = 8 approximate layers at Q >= 2^26,
    # 4-word CBD keys, an exact first layer with L > L_Q) and the n=8192 4c line with Stack A (h = 23, the sigma_e floor)
    CONFIGS+=("2048_lut3_B|$P -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4"
              "2048_lut4_B|$P -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DP2_SCHEDULE=2/E5,3/A6,3/A6"
              "8192_4c_13|-DPARAM=CONFIG_AMORTIZED_8192 $P2 -DTWO_KEY=ON -DHAMMING=23 -DL_POS=10 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4")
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
NAMES=$(for c in "${CONFIGS[@]}"; do printf '%s ' "${c%%|*}"; done)
NEW=$BUILD/last_check.txt

# the record (or golden) file must not be one that this run rewrites or deletes
guard_file() {   # $1 = file, $2 = what it is
    local f c
    f=$(realpath -m "$1")
    [ "$MODE" = record ] || [ "$f" != "$NEW" ] || die "$2 $1 is the file this check writes its new record to: copy it elsewhere first"
    for c in "${CONFIGS[@]}"; do
        case "$f" in "$BUILD/${c%%|*}"/*) die "$2 $1 is inside $BUILD/${c%%|*}, a build directory that this run rebuilds" ;; esac
    done
}
if [ "$MODE" = record ]; then
    case "$(realpath -m "$FILE")" in "$SRC"/*) die "$FILE is inside the source tree: golden files are machine-specific, keep them outside the repository" ;; esac
    guard_file "$FILE" "record"
    mkdir -p "$(dirname "$FILE")" || die "cannot create the directory of $FILE"
else
    [ -f "$FILE" ] && [ -r "$FILE" ] || die "golden file $FILE not found"
    guard_file "$FILE" "golden file"
    [ "$(records "$FILE")" -gt 0 ] || die "golden file $FILE has no record lines (empty, or only the header of an interrupted record)"
    awk -v SEL="$NAMES" 'BEGIN { n = split(SEL, s, " "); for (i = 1; i <= n; i++) sel[s[i]] = 1 }
         !/^#/ && NF >= 3 && ($1 in sel) { f = 1; exit } END { exit !f }' < "$FILE" \
        || die "golden file $FILE has no line of the selected configurations ($NAMES): nothing could be compared"
fi
mkdir -p "$BUILD" || die "cannot create --build $BUILD"

# R4-5: "<T> <schedule>" of a run, from the first "threads:" line of its report ("1 -" for one
# thread, "? -" when the report has no such line, e.g. a tree older than R4-5 or a failed run)
run_threads() {   # $1 = run.log
    local line t s
    line=$(grep -a -m1 '^  threads: ' "$1" 2>/dev/null)
    [ -n "$line" ] || { echo "? -"; return; }
    t=$(echo "$line" | sed -n 's/^  threads: \([0-9][0-9]*\).*/\1/p')
    s=$(echo "$line" | sed -n 's/.*, schedule \([a-z][a-z]*\) .*/\1/p')
    echo "${t:-?} ${s:--}"
}

# R4-2: the back end a run resolved to, from the first "kernels:" line of its report (the first word
# after "kernels: "; "?" when the report has no such line, e.g. a tree older than R4-2 or a failed run)
run_kernels() {   # $1 = run.log
    local k
    k=$(grep -a -m1 '^  kernels: ' "$1" 2>/dev/null | sed -n 's/^  kernels: \([a-z0-9]*\).*/\1/p')
    echo "${k:-?}"
}

# how many runs of a record used which back end
kernels_summary() {   # $1 = record
    awk '/^# kernels / { k = $5; n[k]++; if (!(k in seen)) { seen[k] = 1; o[++m] = k } }
         END { if (!m) { print "kernels of the runs: not recorded (a record older than R4-2)"; exit }
               s = ""; for (i = 1; i <= m; i++) s = s (i > 1 ? ", " : "") (o[i] == "?" ? "unknown (no kernels: line)" : "kernels=" o[i]) " in " n[o[i]] " run" (n[o[i]] == 1 ? "" : "s")
               print "kernels of the runs (from their kernels: report lines): " s }' < "$1"
}

# how many runs of a record used which thread count and schedule
threads_summary() {   # $1 = record
    awk '/^# threads / { k = $5 ($6 == "-" ? "" : " " $6); n[k]++; if (!(k in seen)) { seen[k] = 1; o[++m] = k } }
         END { if (!m) { print "threads of the runs: not recorded (a record older than R4-5)"; exit }
               s = ""; for (i = 1; i <= m; i++) s = s (i > 1 ? ", " : "") (o[i] == "? -" || o[i] == "?" ? "unknown (no threads: line)" : "T=" o[i]) " in " n[o[i]] " run" (n[o[i]] == 1 ? "" : "s")
               print "threads of the runs (from their threads: report lines): " s }' < "$1"
}

# run the matrix; record lines "<config> <function> <line>"
run_matrix() {   # $1 = record file
    local rec=$1 total=0 i=0 c name opts fn dir fopts rc cache home thr kb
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
            # R4-5: threads and schedule of the run; R4-2: its resolved kernel back end (comments: never compared)
            thr=$(run_threads "$dir/run.log")
            echo "# threads $name $fn $thr" >> "$rec"
            kb=$(run_kernels "$dir/run.log")
            echo "# kernels $name $fn $kb" >> "$rec"
            echo "exit $rc, $(grep -a -c -E '^(BITID |CIPHERTEXT_HASH |FAILURE_HASH )' "$dir/run.log") lines, threads $thr, kernels $kb" >&2
        done
    done
}

if [ "$MODE" = record ]; then
    run_matrix "$FILE"
    echo "bitid.sh: recorded $(grep -vc '^#' "$FILE") lines in $FILE" >&2
    threads_summary "$FILE" >&2
    kernels_summary "$FILE" >&2
    failed=$(awk '!/^#/ && (($3 == "BUILD" && $4 != "ok") || ($3 == "EXIT" && $4 != "0"))' < "$FILE")
    if [ -n "$failed" ]; then
        printf 'bitid.sh: these builds or runs failed, so %s is not a usable golden file:\n%s\n' "$FILE" "$failed" >&2
        exit 1
    fi
    exit 0
fi
run_matrix "$NEW"
echo "bitid.sh: new record in $NEW" >&2
threads_summary "$NEW"
kernels_summary "$NEW"
compare "$FILE" "$NEW" "$NAMES"

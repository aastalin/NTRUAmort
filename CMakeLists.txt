cmake_minimum_required(VERSION 3.10)
project(AmortNTRU)

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_STANDARD 20)

# Options added with the P0-P3 changes (ACC_*, KS_PARAM, FAIL_TRIALS, LEGACY_BOOTSTRAP,
# ENABLE_P2, P2_DERIVE_K0, MSG_BITS, ...) apply only to the cmake run that passes them: they are read once
# and removed from the cache, so re-running `cmake .` without them goes back to the defaults
# instead of silently reusing an earlier experiment's parameters. (ENABLE_PROFILE and
# ENABLE_MEMORY_CHECK keep their original, cached behaviour.)
macro(run_option VAR DEFAULT)
    if(DEFINED ${VAR})
        set(_run_option_value "${${VAR}}")
        unset(${VAR} CACHE)
        set(${VAR} "${_run_option_value}")
    else()
        set(${VAR} "${DEFAULT}")
    endif()
endmacro()

set(HEXL_DIR "/usr/local/")
include_directories("${HEXL_DIR}/include")
link_directories("${HEXL_DIR}/lib")



set(CONFIGS_AMORTIZED
    "CONFIG_AMORTIZED_1024" "CONFIG_AMORTIZED_2048" "CONFIG_AMORTIZED_4096" "CONFIG_AMORTIZED_8192"
)
set(CONFIGS_NATIVE
    "CONFIG_NATIVE_1024"    "CONFIG_NATIVE_2048"    "CONFIG_NATIVE_4096"    "CONFIG_NATIVE_8192"
)
set(ALLOWED_FUNCTIONS
    "BOOTSTRAP" "REJECT_SAMPLING" "FAILURE_PROBABILITY" "TEST"
)

if(NOT SELECTED_FUNC IN_LIST ALLOWED_FUNCTIONS)
    message(STATUS "Invalid function selected: '${SELECTED_FUNC}'. Defaulting to bootstrap.")
endif()

set(IS_VALID_CONFIG FALSE)
if(SELECTED_FUNC STREQUAL "REJECT_SAMPLING" OR SELECTED_FUNC STREQUAL "TEST")
    if(PARAM IN_LIST CONFIGS_AMORTIZED)
        set(IS_VALID_CONFIG TRUE)
    endif()
else()
    if(PARAM IN_LIST CONFIGS_AMORTIZED OR PARAM IN_LIST CONFIGS_NATIVE)
        set(IS_VALID_CONFIG TRUE)
    endif()
endif()

if(IS_VALID_CONFIG)
    add_definitions(-D${PARAM})
else()
    message(STATUS "Invalid or unsupported parameter ('${PARAM}') for function '${SELECTED_FUNC}'. Defaulting to CONFIG_AMORTIZED_2048.")
    set(PARAM "CONFIG_AMORTIZED_2048")
    add_definitions(-DCONFIG_AMORTIZED_2048)
endif()

if(PARAM STREQUAL "CONFIG_AMORTIZED_1024")
    message(WARNING "CONFIG_AMORTIZED_1024 is estimated below 128-bit security (sparse key of weight 78, "
                    "variance 0.076: DvW beta about 208-260, i.e. 91-106 bits). Use it only to reproduce the paper.")
endif()

# Number of NAND + bootstrap trials of FAILURE_PROBABILITY (each gives n noise samples), the
# number of freshly generated key sets they are split over, and timed bootstraps per BOOTSTRAP run
run_option(FAIL_KEYS "1")
if(NOT FAIL_KEYS MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "FAIL_KEYS must be a positive integer (got '${FAIL_KEYS}')")
endif()
add_definitions(-DFAIL_KEYS=${FAIL_KEYS})
run_option(BENCH_ITERS "1")
if(NOT BENCH_ITERS MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "BENCH_ITERS must be a positive integer (got '${BENCH_ITERS}')")
endif()
add_definitions(-DBENCH_ITERS=${BENCH_ITERS})
run_option(FAIL_TRIALS "100")
if(NOT FAIL_TRIALS MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "FAIL_TRIALS must be a positive integer (got '${FAIL_TRIALS}')")
endif()
if(FAIL_TRIALS LESS 100)
    message(WARNING "FAIL_TRIALS=${FAIL_TRIALS}: the doc asks for at least 100 NAND + bootstrap runs per parameter set")
endif()
add_definitions(-DFAIL_TRIALS=${FAIL_TRIALS})

# P3-C: message bits k of the BOOTSTRAP / FAILURE_PROBABILITY experiments. 1 = binary NAND
# (default, unchanged); k >= 2 = random lookup tables on Z_p, p = 2^k, with a padding bit
# (accumulator key f_Q = 1 + 2p f'). Whatever this is, TEST checks the test vector for
# p = 2..16 and runs p = 2 (binary keys) and p = 4 end to end.
run_option(MSG_BITS "1")
if(NOT MSG_BITS MATCHES "^[1-9]$")
    message(FATAL_ERROR "MSG_BITS must be 1..9 (got '${MSG_BITS}')")
endif()
if(MSG_BITS GREATER 1 AND NOT PARAM IN_LIST CONFIGS_AMORTIZED)
    message(FATAL_ERROR "MSG_BITS > 1 (P3-C lookup tables) needs an amortized parameter set")
endif()
add_definitions(-DMSG_BITS=${MSG_BITS})

# P3-A: two keys. TWO_KEY=ON: users' ciphertexts, the NAND key and the external KSK under a
# dense ternary key F, the blind rotation under the sparse key f_s, one F -> f_s gadget key
# switch per bootstrap (base 2, NAF digits). TWO_KEY_SIGMA: standard deviation of the
# switching-key noise, >= 1 (default: the largest that keeps the predicted p_fail at 2^-64, or at
# 2^(P_FAIL_CLAIM - 2) when P_FAIL_CLAIM is given (R4-1); a set without that room is an error).
# HAMMING: weight h of the sparse key (amortized sets; the note's 35/26/23 assume two keys).
run_option(TWO_KEY OFF)
run_option(TWO_KEY_SIGMA "")
run_option(HAMMING "")
run_option(L_POS "")   # position bits l_pos (R_pos = 2^l_pos) of the amortized sets
if(TWO_KEY)
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "TWO_KEY needs an amortized parameter set")
    endif()
    add_definitions(-DTWO_KEY)
endif()
if(NOT TWO_KEY_SIGMA STREQUAL "")
    # R4-4 review: at most 6 digits before the point (gen_two_key_ksk() allows sigma_e <= q/64 < 10^5 anyway): a longer
    # integer such as 18446744073709551616 would wrap in the compiler's integer literal, to 0 = "automatic"
    if(NOT TWO_KEY_SIGMA MATCHES "^[1-9][0-9]?[0-9]?[0-9]?[0-9]?[0-9]?([.][0-9]+)?$")
        message(FATAL_ERROR "TWO_KEY_SIGMA must be a number >= 1 (got '${TWO_KEY_SIGMA}'): below 1 most "
                            "switching-key noise is 0, i.e. the noiseless ratio F/f_s; at most 6 digits before the point "
                            "(a longer integer literal could wrap in the compiler)")
    endif()
    if(NOT TWO_KEY)
        message(WARNING "TWO_KEY_SIGMA only matters with TWO_KEY=ON")
    endif()
    add_definitions(-DTWO_KEY_SIGMA=${TWO_KEY_SIGMA})
endif()
if(NOT HAMMING STREQUAL "")
    if(NOT HAMMING MATCHES "^[1-9][0-9]*$")
        message(FATAL_ERROR "HAMMING must be a positive integer (got '${HAMMING}')")
    endif()
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "HAMMING applies to the amortized parameter sets")
    endif()
    string(REGEX MATCH "[0-9]+$" _param_n "${PARAM}")
    if(HAMMING GREATER _param_n)
        message(FATAL_ERROR "HAMMING=${HAMMING} exceeds n=${_param_n}")
    endif()
    if(NOT TWO_KEY)
        message(WARNING "HAMMING=${HAMMING} without TWO_KEY: a lighter sparse key is then the users' key itself; "
                        "the design note's smaller weights assume the two-key mode")
    endif()
    add_definitions(-DHAMMING_OVERRIDE=${HAMMING})
endif()
if(NOT L_POS STREQUAL "")
    if(NOT L_POS MATCHES "^[1-9][0-9]*$" OR L_POS GREATER 13)
        message(FATAL_ERROR "L_POS must be an integer in 1..13 (got '${L_POS}')")
    endif()
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "L_POS applies to the amortized parameter sets")
    endif()
    # the CMux layer shifts 2^i, i < l_pos, must stay below n: 2^l_pos <= n
    string(REGEX MATCH "[0-9]+$" _lpos_n "${PARAM}")
    math(EXPR _lpos_r "1 << ${L_POS}")
    if(_lpos_r GREATER _lpos_n)
        message(FATAL_ERROR "L_POS=${L_POS} gives R_pos=${_lpos_r} > n=${_lpos_n}")
    endif()
    add_definitions(-DLPOS_OVERRIDE=${L_POS})
endif()

# R4-4: TWO_KEY_QSIGMA_BITS=b (8..22): the floor sigma_e >= sigma_min = max(1, q / 2^b) of the F -> f_s switch; the
# automatic sigma_e (or TWO_KEY_SIGMA) below it is an error naming both numbers. GP25's level is b = 15. The f_s
# estimate must be run at sigma_min (design_presets 4.2, 4.5).
run_option(TWO_KEY_QSIGMA_BITS "")
if(NOT TWO_KEY_QSIGMA_BITS STREQUAL "")
    if(NOT TWO_KEY_QSIGMA_BITS MATCHES "^([89]|1[0-9]|2[0-2])$")
        message(FATAL_ERROR "TWO_KEY_QSIGMA_BITS must be an integer in 8..22 (q/sigma_min = 2^b) (got '${TWO_KEY_QSIGMA_BITS}')")
    endif()
    if(NOT TWO_KEY)
        message(FATAL_ERROR "TWO_KEY_QSIGMA_BITS needs TWO_KEY=ON: it is the floor of sigma_e of the F -> f_s switch")
    endif()
    add_definitions(-DTWO_KEY_QSIGMA_BITS=${TWO_KEY_QSIGMA_BITS})
endif()
# the default weight h of the parameter set SET in include/Param.h (the #else of its HAMMING_OVERRIDE; "?" if not found)
function(param_h_set_h SET OUT)
    file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/Param.h" _ph)
    set(_h "?")
    string(FIND "${_ph}" "defined(${SET})" _p)
    if(_p GREATER_EQUAL 0)
        math(EXPR _p "${_p} + 8")
        string(SUBSTRING "${_ph}" ${_p} -1 _blk)
        string(FIND "${_blk}" "defined(CONFIG_" _next)
        if(_next GREATER_EQUAL 0)
            string(SUBSTRING "${_blk}" 0 ${_next} _blk)
        endif()
        if(_blk MATCHES "#else[ \t\r\n]+static uint64_t hamming = ([0-9]+);")
            set(_h "${CMAKE_MATCH_1}")
        endif()
    endif()
    set(${OUT} "${_h}" PARENT_SCOPE)
endfunction()
if(TWO_KEY AND NOT HAMMING STREQUAL "" AND TWO_KEY_QSIGMA_BITS STREQUAL "")
    param_h_set_h(${PARAM} _set_h)
    if(_set_h MATCHES "^[0-9]+$" AND HAMMING LESS _set_h)
        message(WARNING "HAMMING=${HAMMING} is below the set's h=${_set_h} without TWO_KEY_QSIGMA_BITS: the f_s security is "
                        "unverified at the chosen sigma_e (GP25's floor q/sigma_e = 2^15 is -DTWO_KEY_QSIGMA_BITS=15; "
                        "design_presets 4.2, 4.5)")
    endif()
endif()

# R4-4: LUT_KAPPA=k (>= 1): the next bootstrap reads sums of kappa outputs (sum of w^2 = kappa); the report's
# predicted p_fail, its warning, the claim lines and the automatic sigma_e use kappa (design_presets 2.7)
run_option(LUT_KAPPA "")
if(NOT LUT_KAPPA STREQUAL "")
    # R4-4 review: at most 6 digits before the point: a longer integer such as 18446744073709551616 would wrap in the
    # compiler's integer literal (to kappa 0)
    if(NOT LUT_KAPPA MATCHES "^[1-9][0-9]?[0-9]?[0-9]?[0-9]?[0-9]?([.][0-9]+)?$")
        message(FATAL_ERROR "LUT_KAPPA must be a number >= 1, e.g. 2 or 1.5 (got '${LUT_KAPPA}'), with at most 6 digits before "
                            "the point (a longer integer literal could wrap in the compiler)")
    endif()
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "LUT_KAPPA applies to the amortized parameter sets")
    endif()
    if(MSG_BITS EQUAL 1)
        message(WARNING "LUT_KAPPA only matters for lookup tables (MSG_BITS >= 2): the NAND formula has no kappa")
    endif()
    if(SELECTED_FUNC STREQUAL "FAILURE_PROBABILITY")
        message(WARNING "LUT_KAPPA with FAILURE_PROBABILITY: the chain reads single outputs (kappa = 1): its wrong-output counts "
                        "and their lambdas use kappa = 1; the claim gate applies the kappa formula to the measured rms "
                        "(critique_feasibility 6.5)")
    endif()
    add_definitions(-DLUT_KAPPA=${LUT_KAPPA})
endif()

# R4-0: FIXED_SEED=s makes every run reproducible: the k-th random generator created (k = 0, 1, ...
# in the order the samplers are first used) is seeded with seed_seq{s, k}. For bit-identity checks
# (scripts/bitid.sh) only, never for real keys.
run_option(FIXED_SEED "")
if(NOT FIXED_SEED STREQUAL "")
    if(NOT FIXED_SEED MATCHES "^[0-9]+$")
        message(FATAL_ERROR "FIXED_SEED must be a non-negative integer (got '${FIXED_SEED}')")
    endif()
    message(WARNING "FIXED_SEED: reproducible keys, for bit-identity checks only, never for real keys")
    add_definitions(-DNTRU_FIXED_SEED=${FIXED_SEED})
endif()

# R4-0: P_FAIL_CLAIM=c, the claimed log2 failure probability (e.g. -120). FAILURE_PROBABILITY then
# checks the measured output noise against it (claim gate) and the parameter report compares the
# model with it and with c - 2. R4-1: in a TWO_KEY build without TWO_KEY_SIGMA it also sets the
# target of sigma_e: the largest sigma_e whose model p_fail is <= 2^(c - 2) (a fixed 2-bit margin;
# 2^-64 without P_FAIL_CLAIM). It changes no other key or parameter.
run_option(P_FAIL_CLAIM "")
if(NOT P_FAIL_CLAIM STREQUAL "")
    if(NOT P_FAIL_CLAIM MATCHES "^-[1-9][0-9]?[0-9]?$")
        message(FATAL_ERROR "P_FAIL_CLAIM must be a negative integer in -999..-1, the claimed log2 p_fail (got '${P_FAIL_CLAIM}')")
    endif()
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "P_FAIL_CLAIM applies to the amortized parameter sets (the native ones have no noise model)")
    endif()
    add_definitions(-DP_FAIL_CLAIM=${P_FAIL_CLAIM})
endif()
if(NOT P_FAIL_CLAIM STREQUAL "" AND TWO_KEY AND TWO_KEY_SIGMA STREQUAL "")
    math(EXPR _claim_target "${P_FAIL_CLAIM} - 2")
    set(_claim_note " (also the two-key sigma_e target: p_fail <= 2^${_claim_target})")
else()
    set(_claim_note "")
endif()
message(STATUS "Checks: FIXED_SEED=${FIXED_SEED} P_FAIL_CLAIM=${P_FAIL_CLAIM}${_claim_note}")

if(SELECTED_FUNC STREQUAL "REJECT_SAMPLING")
    add_definitions(-DREJECT_SAMPLING)
elseif(SELECTED_FUNC STREQUAL "FAILURE_PROBABILITY")
    add_definitions(-DFAILURE_PROBABILITY)
elseif(SELECTED_FUNC STREQUAL "TEST")
    add_definitions(-DRUN_TESTS)
endif()


# P1: accumulator ring (Q, noise of bsk / ksk_aut, gadget widths), see include/Param.h. R4-4: VAR16-VAR128 take
# noise of variance 16-128, which needs MSG_BITS >= 2 / 2 / 3 / 3 (the cap below); their Q is extrapolated from
# the DvW fit, not estimated (instance S5), and VAR128 is experimental (design_presets 3.1-3.2)
run_option(ACC_PARAM "PAPER")   # PAPER | VAR2 | VAR4 | VAR8 | VAR16 | VAR32 | VAR64 | VAR128
if(NOT ACC_PARAM MATCHES "^(PAPER|VAR2|VAR4|VAR8|VAR16|VAR32|VAR64|VAR128)$")
    message(FATAL_ERROR "ACC_PARAM must be PAPER, VAR2, VAR4, VAR8, VAR16, VAR32, VAR64 or VAR128 (got '${ACC_PARAM}')")
endif()
add_definitions(-DACC_PARAM_${ACC_PARAM})

# P1: shorter external key switch (l_q 7/8/4 -> 5/5/3); meant for ACC_PARAM=VAR8 at a 2^-64 target
run_option(KS_PARAM "PAPER")    # PAPER | SHORT
if(KS_PARAM STREQUAL "SHORT")
    add_definitions(-DKS_PARAM_SHORT)
    if(PARAM STREQUAL "CONFIG_AMORTIZED_1024")
        message(WARNING "KS_PARAM=SHORT has no effect for CONFIG_AMORTIZED_1024 (no short set defined)")
    elseif(NOT ACC_PARAM STREQUAL "VAR8")
        message(WARNING "KS_PARAM=SHORT is meant for ACC_PARAM=VAR8 (doc P1: it spends the variance-8 margin); "
                        "with ACC_PARAM=${ACC_PARAM} the predicted p_fail is above 2^-64")
    endif()
elseif(NOT KS_PARAM STREQUAL "PAPER")
    message(FATAL_ERROR "KS_PARAM must be PAPER or SHORT (got '${KS_PARAM}')")
endif()

# Explicit external key-switch gadget of the amortized sets: base KS_BQ (a power of two) and
# KS_DROP dropped low bits, l_q = ceil((log2 q - KS_DROP) / log2 KS_BQ). Give both or neither;
# it replaces KS_PARAM. Used for the 2-bit parity configurations in docs/COMPARISON.md.
run_option(KS_BQ "")
run_option(KS_DROP "")
if(NOT KS_BQ STREQUAL "" OR NOT KS_DROP STREQUAL "")
    if(KS_BQ STREQUAL "" OR KS_DROP STREQUAL "")
        message(FATAL_ERROR "KS_BQ and KS_DROP must be given together")
    endif()
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "KS_BQ/KS_DROP apply to the amortized parameter sets")
    endif()
    if(NOT KS_PARAM STREQUAL "PAPER")
        message(FATAL_ERROR "KS_BQ/KS_DROP replace KS_PARAM=${KS_PARAM}: give one or the other")
    endif()
    if(NOT KS_BQ MATCHES "^(2|4|8|16|32|64|128|256|512|1024)$")
        message(FATAL_ERROR "KS_BQ must be a power of two in 2..1024 (got '${KS_BQ}')")
    endif()
    # the upper bound KS_DROP < log2 q is checked when the gadget is built (helper::init_gadget)
    if(NOT KS_DROP MATCHES "^(0|[1-9][0-9]?)$")
        message(FATAL_ERROR "KS_DROP must be a non-negative integer below log2 q (got '${KS_DROP}')")
    endif()
    add_definitions(-DKS_BQ_OVERRIDE=${KS_BQ} -DKS_DROP_OVERRIDE=${KS_DROP})
endif()

# R4-1: external key switch at a raised modulus Q' under the dense user key F (two keys only).
# KS_QBITS=b (22..30): the accumulators are switched Q -> Q' (instead of Q -> q), the external key
# switch runs at Q' with a gadget at Q' (KSK (e + g'_j f_Q[i]) F^-1 mod Q', 32-bit words), and the
# n-ring ciphertext is switched Q' -> q. Q' is the largest prime = 1 mod 2^14 below 2^b. With
# KS_BQ/KS_DROP these are the gadget at Q'; without them the default gadget at Q' of
# include/Param.h is used (ks_mod_for_bits / ks_default_base / ks_default_drop: the one source of
# truth, which is only read here, for the STATUS line and the checks of Q' against q and ACC_Q).
run_option(KS_QBITS "")
# value of "case <b>: return <v>;" in the function FN of include/Param.h ("?" if not found)
function(param_h_case FN B OUT)
    file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/Param.h" _ph)
    string(REGEX MATCH "${FN}\\(int b\\)[^}]*case ${B}: return ([0-9]+);" _m "${_ph}")
    if(_m)
        set(${OUT} "${CMAKE_MATCH_1}" PARENT_SCOPE)
    else()
        set(${OUT} "?" PARENT_SCOPE)
    endif()
endfunction()
# value of "static uint64_t q = <v>;" in the block of the parameter set SET of include/Param.h ("?" if not found)
function(param_h_set_q SET OUT)
    file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/Param.h" _ph)
    string(REGEX MATCH "defined\\(${SET}\\)[^#]*static uint64_t q = ([0-9]+);" _m "${_ph}")
    if(_m)
        set(${OUT} "${CMAKE_MATCH_1}" PARENT_SCOPE)
    else()
        set(${OUT} "?" PARENT_SCOPE)
    endif()
endfunction()
# l' = ceil((b - DROP) / log2 BASE), the digits helper::init_gadget gives a gadget of base BASE (a power of
# two in 2..1024) at a b-bit Q' ("?" if BASE or DROP is not such a number)
function(ks_gadget_len B BASE DROP OUT)
    set(_len "?")
    if(DROP MATCHES "^[0-9]+$")
        foreach(_w RANGE 1 10)
            math(EXPR _p "1 << ${_w}")
            if(_p EQUAL BASE)
                math(EXPR _len "(${B} - ${DROP} + ${_w} - 1) / ${_w}")
            endif()
        endforeach()
    endif()
    set(${OUT} "${_len}" PARENT_SCOPE)
endfunction()
if(NOT KS_QBITS STREQUAL "")
    if(NOT KS_QBITS MATCHES "^(2[2-9]|30)$")
        message(FATAL_ERROR "KS_QBITS must be an integer in 22..30, the bit width of the raised key-switch modulus Q' (got '${KS_QBITS}')")
    endif()
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "KS_QBITS applies to the amortized parameter sets")
    endif()
    if(NOT TWO_KEY)
        message(FATAL_ERROR "KS_QBITS needs TWO_KEY=ON: with one key the external KSK would put the sparse key at Q', a modulus "
                            "0.5-10.4 bits above the q its security estimates were made for (design_ks 7.5); with two keys the "
                            "KSK is under the dense user key F")
    endif()
    if(KS_PARAM STREQUAL "SHORT")
        message(FATAL_ERROR "KS_QBITS and KS_PARAM=SHORT (a gadget at q) do not go together: give KS_BQ/KS_DROP for the gadget "
                            "at Q', or neither for the default gadget at Q'")
    endif()
    param_h_case(ks_mod_for_bits ${KS_QBITS} _ks_mod)
    # q < Q', as AmortizedScheme::set_ks_modulus() requires (q of the set from include/Param.h; e.g. the
    # n=8192 set cannot take b = 22)
    param_h_set_q(${PARAM} _ks_q)
    if(_ks_mod MATCHES "^[0-9]+$" AND _ks_q MATCHES "^[0-9]+$" AND NOT _ks_mod GREATER _ks_q)
        message(FATAL_ERROR "KS_QBITS=${KS_QBITS}: Q' = ${_ks_mod} is not above q = ${_ks_q} of ${PARAM} (include/Param.h); the "
                            "raised key switch needs q < Q': take a larger KS_QBITS")
    endif()
    if(NOT KS_BQ STREQUAL "")
        # KS_BQ/KS_DROP (checked above) are the gadget at Q': l' = ceil((b - KS_DROP) / log2 KS_BQ)
        if(KS_DROP GREATER_EQUAL KS_QBITS)
            message(FATAL_ERROR "KS_DROP=${KS_DROP} must be below KS_QBITS=${KS_QBITS}: the gadget at Q' keeps the top "
                                "b - KS_DROP bits")
        endif()
        ks_gadget_len(${KS_QBITS} ${KS_BQ} ${KS_DROP} _ks_l)
        if(_ks_l GREATER 4)
            message(FATAL_ERROR "KS_QBITS=${KS_QBITS} with KS_BQ=${KS_BQ} KS_DROP=${KS_DROP} gives l' = ${_ks_l} digits at Q' (at most 4): "
                                "in a KS_QBITS build KS_BQ/KS_DROP are the gadget at Q', not at q (e.g. KS_QBITS=26 KS_BQ=64 "
                                "KS_DROP=8 gives l' = 3); give neither for the default gadget at Q'")
        endif()
        set(_ks_gadget "(B', l', drop') = (${KS_BQ}, ${_ks_l}, ${KS_DROP}) from -DKS_BQ/-DKS_DROP")
    else()
        param_h_case(ks_default_base ${KS_QBITS} _ks_base)
        param_h_case(ks_default_drop ${KS_QBITS} _ks_drop)
        ks_gadget_len(${KS_QBITS} ${_ks_base} ${_ks_drop} _ks_l)
        set(_ks_gadget "(B', l', drop') = (${_ks_base}, ${_ks_l}, ${_ks_drop}), the default of include/Param.h")
    endif()
    if(P_FAIL_CLAIM STREQUAL "" AND TWO_KEY_SIGMA STREQUAL "")
        message(WARNING "KS_QBITS without P_FAIL_CLAIM or TWO_KEY_SIGMA: sigma_e of the F -> f_s switch then targets p_fail 2^-64 "
                        "and uses up the gain of the raised key switch (design_ks 5.3); give e.g. -DP_FAIL_CLAIM=-120 (sigma_e "
                        "target 2^-122) or -DTWO_KEY_SIGMA")
    endif()
    add_definitions(-DKS_QBITS_OVERRIDE=${KS_QBITS})
    message(STATUS "External key switch: KS_QBITS=${KS_QBITS}: at Q' = ${_ks_mod} (two keys, include/Param.h), gadget at Q' ${_ks_gadget}")
else()
    message(STATUS "External key switch: KS_QBITS=: at q")
endif()
if(NOT P_FAIL_CLAIM STREQUAL "" AND TWO_KEY AND KS_QBITS STREQUAL "")
    message(WARNING "P_FAIL_CLAIM with TWO_KEY but without KS_QBITS: the external key switch at q leaves a per-key offset "
                    "(digits of mean -1/2) worth more than the claim's 2-bit margin (critique F2), so the claim gate will "
                    "usually fail; KS_QBITS moves the key switch to Q'")
endif()

# Optional overrides of single accumulator parameters (empty = use the preset)
run_option(ACC_Q      "")   # override Q: a prime Q = 1 mod 2N below 2^31 (both checked at run time)
run_option(ACC_NOISE  "")   # override bsk/ksk_aut noise: TERNARY, UNIFORM<B> (values -B..B) or CBD<eta>
run_option(ACC_WIDTHS "")   # override accumulator gadget digit widths, low to high, e.g. 6,6,6,6
run_option(AUT_WIDTHS "")   # override automorphism gadget digit widths
# R4-2: ACC_Q is a decimal number below 2^31 (helper::LazyReducer, the 32-bit products of the inner
# products); from 2^26 on the reference path keeps its sums below 2^62 by the exact bounds of
# design_presets 3.5 (chunked inner products, in-place reductions of the P2 layers, the reduced K_0
# derivation), and the kernels: report line says what runs. Primality and Q = 1 mod 2N stay run-time
# checks. No leading zero: the value becomes a C++ literal, where a leading 0 means octal.
if(NOT ACC_Q STREQUAL "")
    if(NOT ACC_Q MATCHES "^[1-9][0-9]*$")
        message(FATAL_ERROR "ACC_Q must be a decimal number without sign or leading zeros (got '${ACC_Q}'): a prime "
                            "Q = 1 mod 2N below 2147483648 = 2^31")
    endif()
    string(LENGTH "${ACC_Q}" _acc_q_digits)
    if(_acc_q_digits GREATER 10 OR ACC_Q GREATER_EQUAL 2147483648)
        message(FATAL_ERROR "ACC_Q=${ACC_Q} must be below 2147483648 = 2^31 (helper::LazyReducer and the 32-bit products "
                            "of the inner products take Q < 2^31)")
    endif()
endif()
# R4-1: Q' must differ from Q (AmortizedScheme::set_ks_modulus() counts transforms by modulus); no preset Q
# is a prime of the Q' table, so only ACC_Q can collide
if(NOT KS_QBITS STREQUAL "" AND ACC_Q AND ACC_Q EQUAL _ks_mod)
    message(FATAL_ERROR "ACC_Q=${ACC_Q} is the Q' of KS_QBITS=${KS_QBITS}: the raised key-switch modulus must differ from the "
                        "accumulator modulus Q (transforms are counted by modulus); take another KS_QBITS or ACC_Q")
endif()
if(ACC_Q)
    add_definitions(-DACC_Q_OVERRIDE=${ACC_Q})
endif()
# R4-4: B and eta are 1 to 4 digits without a leading zero (a leading 0 would make the C++ literal octal; a longer
# number would overflow CMake's integer arithmetic below). Their upper limit is the cap 2p^2 of the block after
# the widths check (and eta <= 1024, the sampler's); the kind and parameter are kept in _acc_noise_kind /
# _acc_noise_param, since every later MATCHES overwrites CMAKE_MATCH_1.
set(_acc_noise_kind "")
set(_acc_noise_param "")
if(ACC_NOISE)
    if(ACC_NOISE STREQUAL "TERNARY")
        set(_acc_noise_kind "TERNARY")
        set(_acc_noise_param 0)
        add_definitions(-DACC_NOISE_KIND_OVERRIDE=0 -DACC_NOISE_PARAM_OVERRIDE=0)
    elseif(ACC_NOISE MATCHES "^UNIFORM([1-9][0-9]?[0-9]?[0-9]?)$")
        set(_acc_noise_kind "UNIFORM")
        set(_acc_noise_param "${CMAKE_MATCH_1}")
        add_definitions(-DACC_NOISE_KIND_OVERRIDE=1 -DACC_NOISE_PARAM_OVERRIDE=${_acc_noise_param})
    elseif(ACC_NOISE MATCHES "^CBD([1-9][0-9]?[0-9]?[0-9]?)$")
        set(_acc_noise_kind "CBD")
        set(_acc_noise_param "${CMAKE_MATCH_1}")
        if(_acc_noise_param GREATER 1024)
            message(FATAL_ERROR "ACC_NOISE=${ACC_NOISE}: eta must be 1..1024 (the CBD sampler draws at most 32 words of 32 "
                                "pairs per coefficient)")
        endif()
        add_definitions(-DACC_NOISE_KIND_OVERRIDE=2 -DACC_NOISE_PARAM_OVERRIDE=${_acc_noise_param})
    else()
        message(FATAL_ERROR "ACC_NOISE must be TERNARY, UNIFORM<B> or CBD<eta>, with B and eta written as 1 to 4 digits "
                            "without a leading zero (got '${ACC_NOISE}')")
    endif()
endif()
if(ACC_WIDTHS)
    add_definitions(-DACC_WIDTHS_OVERRIDE=${ACC_WIDTHS})
endif()
if(AUT_WIDTHS)
    add_definitions(-DAUT_WIDTHS_OVERRIDE=${AUT_WIDTHS})
endif()
# R4-2 (critique_correctness F3): the accumulator and automorphism gadgets are exact, so each one's digit
# widths must sum to at least bit_width(Q - 1), else key generation throws (helper::init_gadget_widths).
# ACC_Q, ACC_WIDTHS and AUT_WIDTHS override the preset separately (ACC_WIDTHS does not change the
# automorphism gadget): with any of them, the effective Q and widths are checked here and the option to
# give is named. The presets (Q, widths, the paper set's PAPER_AUT_WIDTHS) are read from include/Param.h,
# the one source of truth ("?" if not found: then only key generation checks).
# R4-4: also the preset noise (OUT_KIND TERNARY|UNIFORM|CBD, OUT_PARAM its number; "?" if not found)
function(param_h_acc_preset ACCP SET OUT_Q OUT_ACC OUT_AUT OUT_KIND OUT_PARAM)
    file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/Param.h" _ph)
    if(ACCP STREQUAL "PAPER")
        set(_head "#else")   # the paper set is the #else of the ACC_PARAM_VAR* chain
    else()
        set(_head "defined\\(ACC_PARAM_${ACCP}\\)")
    endif()
    set(_q "?")
    set(_acc "?")
    set(_aut "?")
    set(_kind "?")
    set(_param "?")
    string(REGEX MATCH "${_head}[ \t\r\n]+#define ACC_PRESET_Q[ \t]+([0-9]+)[^#]*#define ACC_PRESET_NOISE[ \t]+NoiseDist::(TERNARY|UNIFORM|CBD),[ \t]*([0-9]+)[^#]*#define ACC_PRESET_WIDTHS[ \t]+([0-9,]+)[^#]*#define AUT_PRESET_WIDTHS[ \t]+([A-Z_0-9,]+)"
           _m "${_ph}")
    if(_m)
        set(_q "${CMAKE_MATCH_1}")
        set(_kind "${CMAKE_MATCH_2}")
        set(_param "${CMAKE_MATCH_3}")
        set(_acc "${CMAKE_MATCH_4}")
        set(_aut "${CMAKE_MATCH_5}")
    endif()
    if(_aut STREQUAL "PAPER_AUT_WIDTHS")
        # the paper set's automorphism widths are defined in the block of the parameter set SET
        set(_aut "?")
        string(FIND "${_ph}" "defined(${SET})" _p)
        if(_p GREATER_EQUAL 0)
            math(EXPR _p "${_p} + 8")
            string(SUBSTRING "${_ph}" ${_p} -1 _blk)
            string(FIND "${_blk}" "defined(CONFIG_" _next)
            if(_next GREATER_EQUAL 0)
                string(SUBSTRING "${_blk}" 0 ${_next} _blk)
            endif()
            if(_blk MATCHES "#define PAPER_AUT_WIDTHS[ \t]+([0-9,]+)")
                set(_aut "${CMAKE_MATCH_1}")
            endif()
        endif()
    endif()
    set(${OUT_Q} "${_q}" PARENT_SCOPE)
    set(${OUT_ACC} "${_acc}" PARENT_SCOPE)
    set(${OUT_AUT} "${_aut}" PARENT_SCOPE)
    set(${OUT_KIND} "${_kind}" PARENT_SCOPE)
    set(${OUT_PARAM} "${_param}" PARENT_SCOPE)
endfunction()
# the sum of the numbers in a width list such as 7,6,6,6
function(widths_sum W OUT)
    string(REGEX MATCHALL "[0-9]+" _ws "${W}")
    set(_s 0)
    foreach(_w IN LISTS _ws)
        math(EXPR _s "${_s} + ${_w}")
    endforeach()
    set(${OUT} "${_s}" PARENT_SCOPE)
endfunction()
if(PARAM IN_LIST CONFIGS_AMORTIZED)
    param_h_acc_preset(${ACC_PARAM} ${PARAM} _pre_q _pre_acc _pre_aut _pre_kind _pre_param)
endif()
if(PARAM IN_LIST CONFIGS_AMORTIZED AND (ACC_Q OR ACC_WIDTHS OR AUT_WIDTHS))
    if(ACC_Q)
        set(_eff_q "${ACC_Q}")
        set(_q_from "ACC_Q=${ACC_Q}")
    else()
        set(_eff_q "${_pre_q}")
        set(_q_from "Q = ${_pre_q} (the preset of ACC_PARAM=${ACC_PARAM})")
    endif()
    if(ACC_WIDTHS)
        set(_eff_acc "${ACC_WIDTHS}")
        set(_acc_from "ACC_WIDTHS=${ACC_WIDTHS}")
    else()
        set(_eff_acc "${_pre_acc}")
        set(_acc_from "the preset widths ${_pre_acc} of ACC_PARAM=${ACC_PARAM}")
    endif()
    if(AUT_WIDTHS)
        set(_eff_aut "${AUT_WIDTHS}")
        set(_aut_from "AUT_WIDTHS=${AUT_WIDTHS}")
    else()
        set(_eff_aut "${_pre_aut}")
        set(_aut_from "the preset widths ${_pre_aut} of ACC_PARAM=${ACC_PARAM} (${PARAM}; ACC_WIDTHS does not change them)")
    endif()
    if(_eff_q MATCHES "^[1-9][0-9]*$" AND _eff_acc MATCHES "[0-9]" AND _eff_aut MATCHES "[0-9]")
        # bit_width(Q - 1): the bits an exact gadget must cover
        math(EXPR _v "${_eff_q} - 1")
        set(_q_bits 0)
        while(_v GREATER 0)
            math(EXPR _v "${_v} >> 1")
            math(EXPR _q_bits "${_q_bits} + 1")
        endwhile()
        widths_sum("${_eff_acc}" _acc_sum)
        widths_sum("${_eff_aut}" _aut_sum)
        if(_acc_sum LESS _q_bits)
            message(FATAL_ERROR "ACC_WIDTHS: the accumulator gadget widths (${_acc_from}) cover ${_acc_sum} bits, but ${_q_from} "
                                "needs bit_width(Q-1) = ${_q_bits}: give -DACC_WIDTHS=... that sum to at least ${_q_bits} (key "
                                "generation would refuse the gadget)")
        endif()
        if(_aut_sum LESS _q_bits)
            message(FATAL_ERROR "AUT_WIDTHS: the automorphism gadget widths (${_aut_from}) cover ${_aut_sum} bits, but ${_q_from} "
                                "needs bit_width(Q-1) = ${_q_bits}: give -DAUT_WIDTHS=... that sum to at least ${_q_bits} (critique "
                                "F3; key generation would refuse the gadget)")
        endif()
    else()
        message(WARNING "the preset Q or gadget widths of ACC_PARAM=${ACC_PARAM} were not found in include/Param.h: the gadget "
                        "widths are checked against Q at key generation only")
    endif()
endif()
# R4-4 (design_presets 3.1, 3.6; plan 3.12): the accumulator noise must not be wider than the key f_Q = 1 + 2p f'
# (p = 2^MSG_BITS), whose variance is 2p^2: 8 at MSG_BITS=1, 32 at 2, 128 at 3, 512 at 4. In units of 6 x variance
# (integers): TERNARY 3, UNIFORM<B> 2B(B+1), CBD<eta> 3 eta; the cap 6 x 2p^2 = 12 << (2 MSG_BITS). The noise of
# the build: ACC_NOISE if given, else the preset of ACC_PARAM (amortized sets) or TERNARY (native sets, whose
# Param.h block ignores ACC_PARAM). TEST and REJECT_SAMPLING are exempt (the tests choose p themselves and fit the
# noise to it, fit_test_noise in include/Tests.h; REJECT_SAMPLING draws no accumulator key): there only the
# sampler's limits apply (CBD eta <= 1024 above, UNIFORM B(B+1)/3 <= 512, the 4-bit cap).
if(ACC_NOISE)
    set(_noise_kind "${_acc_noise_kind}")
    set(_noise_param "${_acc_noise_param}")
    set(_noise_from "ACC_NOISE=${ACC_NOISE}")
elseif(PARAM IN_LIST CONFIGS_AMORTIZED)
    if(NOT _pre_kind MATCHES "^(TERNARY|UNIFORM|CBD)$" OR NOT _pre_param MATCHES "^[0-9]+$")
        message(FATAL_ERROR "the accumulator noise of ACC_PARAM=${ACC_PARAM} was not found in include/Param.h (#define "
                            "ACC_PRESET_NOISE in its block): the cap 2p^2 cannot be checked")
    endif()
    set(_noise_kind "${_pre_kind}")
    set(_noise_param "${_pre_param}")
    set(_noise_from "ACC_PARAM=${ACC_PARAM}")
else()
    set(_noise_kind "TERNARY")
    set(_noise_param 0)
    set(_noise_from "${PARAM} (its accumulator noise is ternary)")
endif()
if(_noise_kind STREQUAL "UNIFORM")
    math(EXPR _noise_var6 "2 * ${_noise_param} * (${_noise_param} + 1)")
    set(_noise_name "UNIFORM<${_noise_param}>")
elseif(_noise_kind STREQUAL "CBD")
    math(EXPR _noise_var6 "3 * ${_noise_param}")
    set(_noise_name "CBD<${_noise_param}>")
else()
    set(_noise_var6 3)
    set(_noise_name "TERNARY")
endif()
# the variance printed exactly: var6 / 6 is an integer, x.5 (CBD with an odd eta) or x.67 (UNIFORM: B(B+1) mod 3 is
# 0 or 2); TERNARY 0.5
math(EXPR _nv_int "${_noise_var6} / 6")
math(EXPR _nv_rem "${_noise_var6} % 6")
if(_nv_rem EQUAL 0)
    set(_noise_var "${_nv_int}")
elseif(_nv_rem EQUAL 3)
    set(_noise_var "${_nv_int}.5")
elseif(_nv_rem EQUAL 4)
    set(_noise_var "${_nv_int}.67")
else()
    set(_noise_var "${_noise_var6}/6")
endif()
math(EXPR _noise_cap6 "12 << (2 * ${MSG_BITS})")
math(EXPR _noise_cap "2 << (2 * ${MSG_BITS})")
if(SELECTED_FUNC STREQUAL "TEST" OR SELECTED_FUNC STREQUAL "REJECT_SAMPLING")
    set(_noise_cap_applied FALSE)
    if(_noise_kind STREQUAL "UNIFORM" AND _noise_var6 GREATER 3072)
        message(FATAL_ERROR "${_noise_from}: accumulator noise ${_noise_name} has variance ${_noise_var} > 512: the tests fit the "
                            "noise to Var(f_Q) = 2p^2 of their message modulus, at most 512 (p = 16; design_presets 3.8)")
    endif()
else()
    set(_noise_cap_applied TRUE)
    if(_noise_var6 GREATER _noise_cap6 AND NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        # R4-4 review: the native sets take no MSG_BITS > 1 (see MSG_BITS above), so no message modulus admits a wider
        # noise; their key f_acc = 1 + 4f' keeps the old limit (NativeScheme refuses the same at run time)
        message(FATAL_ERROR "${_noise_from} (accumulator noise ${_noise_name}, variance ${_noise_var}) is too wide for the native "
                            "parameter sets: their accumulator key f_acc = 1 + 4f' has variance 8 and MSG_BITS > 1 needs an "
                            "amortized set, so the noise variance must be at most 8 (CBD<eta> with eta <= 16, UNIFORM<B> with "
                            "B <= 4; design_presets 3.1)")
    endif()
    if(_noise_var6 GREATER _noise_cap6)
        set(_k_min 1)
        while(_k_min LESS 10)
            math(EXPR _c6 "12 << (2 * ${_k_min})")
            if(NOT _noise_var6 GREATER _c6)
                break()
            endif()
            math(EXPR _k_min "${_k_min} + 1")
        endwhile()
        if(_k_min LESS 10)
            set(_needs "needs MSG_BITS >= ${_k_min}")
        else()
            set(_needs "is wider than 2p^2 at every MSG_BITS (at most 9: 2p^2 = 524288)")
        endif()
        message(FATAL_ERROR "${_noise_from} (accumulator noise ${_noise_name}, variance ${_noise_var}) ${_needs}: the noise must "
                            "not be wider than the key f_Q = 1 + 2p f' (variance 2p^2 = 8 at MSG_BITS=1, 32 at 2, 128 at 3, 512 at "
                            "4; this build: MSG_BITS=${MSG_BITS}, 2p^2 = ${_noise_cap}), or the key becomes the narrower side of "
                            "the accumulator instance (design_presets 3.1)")
    endif()
endif()
if(_noise_var6 GREATER 48 AND PARAM IN_LIST CONFIGS_AMORTIZED)
    if(ACC_Q)
        set(_s5_q "${ACC_Q}")
    else()
        set(_s5_q "${_pre_q}")
    endif()
    set(_s5_more "")
    if(NOT ACC_Q AND ACC_PARAM MATCHES "^VAR(16|32|64|128)$")
        set(_s5_more "; the preset Q is extrapolated from the DvW fit")
    endif()
    if(ACC_PARAM STREQUAL "VAR128")
        string(APPEND _s5_more ". VAR128 is experimental, not a preset of the decision rule: the LWE view of f' is at the edge "
                               "at this Q (design_presets 3.2)")
    endif()
    message(WARNING "accumulator noise variance ${_noise_var} > 8 (${_noise_from}): instance S5: this (Q = ${_s5_q}, variance "
                    "${_noise_var}) pair is not covered by any estimate; NOT estimated; no security claim before the estimators "
                    "of docs/estimator_inputs.md section 6 pass (design_presets 3.2, 3.7)${_s5_more}")
    if(SELECTED_FUNC STREQUAL "TEST")
        message(STATUS "TEST: the tests choose their message modulus; a test whose p cannot take this noise draws CBD(4p^2) "
                       "instead (fit_test_noise, design_presets 3.8)")
    endif()
elseif(ACC_PARAM STREQUAL "VAR128" AND PARAM IN_LIST CONFIGS_AMORTIZED)
    message(WARNING "ACC_PARAM=VAR128 is experimental, not a preset of the decision rule: the LWE view of f' is at the edge at "
                    "its Q (design_presets 3.2); here its noise is ${_noise_name} (${_noise_from})")
endif()
message(STATUS "Accumulator: ACC_PARAM=${ACC_PARAM} KS_PARAM=${KS_PARAM} KS_BQ=${KS_BQ} KS_DROP=${KS_DROP} ACC_Q=${ACC_Q} ACC_NOISE=${ACC_NOISE} ACC_WIDTHS=${ACC_WIDTHS} AUT_WIDTHS=${AUT_WIDTHS}")
if(_noise_cap_applied)
    set(_cap_note "")
else()
    set(_cap_note " [TEST/REJECT_SAMPLING: cap not applied]")
endif()
message(STATUS "Item 4 (R4-4): accumulator noise ${_noise_name} (variance ${_noise_var}) <= 2p^2 = ${_noise_cap} at MSG_BITS=${MSG_BITS}${_cap_note}; "
               "LUT_KAPPA=${LUT_KAPPA} TWO_KEY_QSIGMA_BITS=${TWO_KEY_QSIGMA_BITS}")
if(ACC_Q OR ACC_NOISE OR ACC_WIDTHS OR AUT_WIDTHS)
    message(WARNING "Accumulator parameters overridden (ACC_Q/ACC_NOISE/ACC_WIDTHS/AUT_WIDTHS): "
                    "check the predicted p_fail in the parameter report and rerun the security estimators")
endif()


option(ENABLE_PROFILE "Enable profiling logs" OFF)
option(ENABLE_MEMORY_CHECK "Enable memory footprint" OFF)
run_option(LEGACY_BOOTSTRAP OFF)   # use the original (pre-P0) blind rotation
run_option(ENABLE_P2 OFF)          # P2: 2-bit selection with shared decomposition (different key format)
run_option(P2_DERIVE_K0 OFF)       # P2: derive K_0 = g - K_1 - K_2 - K_3 instead of storing it (6 noise units per layer)
if(LEGACY_BOOTSTRAP AND ENABLE_P2)
    message(FATAL_ERROR "LEGACY_BOOTSTRAP and ENABLE_P2 select different blind rotations; use one")
endif()
if(P2_DERIVE_K0 AND NOT ENABLE_P2)
    message(WARNING "P2_DERIVE_K0 only matters with ENABLE_P2=ON")
endif()
if(ENABLE_P2 AND ACC_PARAM STREQUAL "PAPER" AND NOT ACC_Q)
    message(WARNING "ENABLE_P2 with the paper accumulator (Q = 925,697): P2 doubles the blind-rotation noise and "
                    "the predicted p_fail misses 2^-64 (n=2048: 2^-48). P2 is meant on top of P1: use ACC_PARAM=VAR8 (or VAR4).")
endif()

# R4-3 (Stack A, include/Schedule.h). P2_SCHEDULE: the P2 layers first to last, comma-separated, each k[/(A|E)L]: the
# first layer has 2 bits (the sign and gap bit 0: k_0 = 2), then layers of 2 or 3 bits (4 or 8 one-hot keys) and a
# 1-bit CMux tail, only last; the bits sum to l_pos + 1. /E<L> is the balanced exact L-digit gadget, /A<L> the same
# without its lowest digit (APPROX_ACC: the lowest bits rounded away with mean zero), L in 2..15; untagged layers take
# the default gadget. ACC_DROP_BITS=W: the untagged layers drop the default gadget's lowest digit (W must be its width:
# nothing is re-balanced). Unset (the default), today's layout and gadget, bit-identically, and no definition is added.
# The key generation checks the schedule again (include/Schedule.h), which is authoritative.
run_option(P2_SCHEDULE "")     # R4-3: P2 layers first to last, e.g. 2,3,3 or 2/A5,3/A4,3/A5 (first layer: 2 bits = sign + gap bit 0)
run_option(ACC_DROP_BITS "")   # R4-3: untagged P2 layers drop the lowest digit of the default gadget (W = its width; mean-zero rounding)
# the default l_pos of the parameter set SET: "static size_t l_pos = <v>;" in its block of include/Param.h ("?" if not found)
function(param_h_set_lpos SET OUT)
    file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/Param.h" _ph)
    set(_v "?")
    string(FIND "${_ph}" "defined(${SET})" _p)
    if(_p GREATER_EQUAL 0)
        math(EXPR _p "${_p} + 8")
        string(SUBSTRING "${_ph}" ${_p} -1 _blk)
        string(FIND "${_blk}" "defined(CONFIG_" _next)
        if(_next GREATER_EQUAL 0)
            string(SUBSTRING "${_blk}" 0 ${_next} _blk)
        endif()
        if(_blk MATCHES "static size_t[ \t]+l_pos = ([0-9]+);")
            set(_v "${CMAKE_MATCH_1}")
        endif()
    endif()
    set(${OUT} "${_v}" PARENT_SCOPE)
endfunction()
set(_p2s_k3 FALSE)
if(NOT P2_SCHEDULE STREQUAL "" OR NOT ACC_DROP_BITS STREQUAL "")
    if(NOT ENABLE_P2)
        message(FATAL_ERROR "P2_SCHEDULE/ACC_DROP_BITS need ENABLE_P2=ON (P0 and the legacy path keep the exact gadget)")
    endif()
    if(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(FATAL_ERROR "P2_SCHEDULE/ACC_DROP_BITS apply to the amortized parameter sets")
    endif()
endif()
if(NOT P2_SCHEDULE STREQUAL "")
    if(NOT P2_SCHEDULE MATCHES "^2(/[AE]([2-9]|1[0-5]))?(,[1-3](/[AE]([2-9]|1[0-5]))?)*$")
        message(FATAL_ERROR "P2_SCHEDULE='${P2_SCHEDULE}' is not a schedule: comma-separated layers k[/(A|E)L] first to last, k in "
                            "1..3, L in 2..15, the first layer of 2 bits (the sign and gap bit 0: k_0 = 2), e.g. 2,3,3 or 2/A5,3/A4,3/A5")
    endif()
    string(REPLACE "," ";" _p2s_layers "${P2_SCHEDULE}")
    list(LENGTH _p2s_layers _p2s_n)
    set(_p2s_sum 0)
    set(_p2s_m 0)
    foreach(_p2s_layer IN LISTS _p2s_layers)
        string(SUBSTRING "${_p2s_layer}" 0 1 _p2s_k)
        math(EXPR _p2s_sum "${_p2s_sum} + ${_p2s_k}")
        math(EXPR _p2s_last "${_p2s_n} - 1")
        if(_p2s_k EQUAL 1 AND _p2s_m LESS _p2s_last)
            message(FATAL_ERROR "P2_SCHEDULE='${P2_SCHEDULE}': layer ${_p2s_m}: a 1-bit layer must be last (the CMux tail)")
        endif()
        if(_p2s_k EQUAL 3)
            set(_p2s_k3 TRUE)
        endif()
        math(EXPR _p2s_m "${_p2s_m} + 1")
    endforeach()
    if(NOT L_POS STREQUAL "")
        set(_p2s_lpos "${L_POS}")
        set(_p2s_lpos_from "L_POS=${L_POS}")
    else()
        param_h_set_lpos(${PARAM} _p2s_lpos)
        set(_p2s_lpos_from "the default of ${PARAM} in include/Param.h; L_POS changes it")
    endif()
    if(_p2s_lpos MATCHES "^[0-9]+$")
        math(EXPR _p2s_bits "${_p2s_lpos} + 1")
        if(NOT _p2s_sum EQUAL _p2s_bits)
            message(FATAL_ERROR "P2_SCHEDULE='${P2_SCHEDULE}': the bits sum to ${_p2s_sum}, l_pos + 1 = ${_p2s_bits} (l_pos = "
                                "${_p2s_lpos}: ${_p2s_lpos_from}); a key coefficient has the sign and l_pos gap bits")
        endif()
    else()
        message(WARNING "P2_SCHEDULE: the default l_pos of ${PARAM} was not found in include/Param.h: the bit sum is checked at "
                        "key generation only")
    endif()
endif()
if(NOT ACC_DROP_BITS STREQUAL "")
    if(NOT ACC_DROP_BITS MATCHES "^[1-9][0-9]?$" OR ACC_DROP_BITS GREATER 20)
        message(FATAL_ERROR "ACC_DROP_BITS must be an integer in 1..20, the width of the default gadget's lowest digit (got "
                            "'${ACC_DROP_BITS}')")
    endif()
    if(ACC_WIDTHS)
        set(_adb_widths "${ACC_WIDTHS}")
        set(_adb_from "ACC_WIDTHS=${ACC_WIDTHS}")
    else()
        param_h_acc_preset(${ACC_PARAM} ${PARAM} _adb_q _adb_widths _adb_aut _adb_kind _adb_param)
        set(_adb_from "the preset widths ${_adb_widths} of ACC_PARAM=${ACC_PARAM}")
    endif()
    string(REGEX MATCHALL "[0-9]+" _adb_list "${_adb_widths}")
    list(LENGTH _adb_list _adb_n)
    if(_adb_n EQUAL 0)
        message(WARNING "ACC_DROP_BITS: the preset gadget widths of ACC_PARAM=${ACC_PARAM} were not found in include/Param.h: "
                        "ACC_DROP_BITS is checked at key generation only")
    elseif(_adb_n LESS 2)
        message(FATAL_ERROR "ACC_DROP_BITS=${ACC_DROP_BITS}: the default gadget (${_adb_from}) has one digit: dropping it would keep "
                            "none; ACC_DROP_BITS needs a default gadget of at least 2 digits")
    else()
        list(GET _adb_list 0 _adb_w0)
        if(NOT ACC_DROP_BITS EQUAL _adb_w0)
            message(FATAL_ERROR "ACC_DROP_BITS=${ACC_DROP_BITS}: the default gadget's lowest digit is ${_adb_w0} bits (${_adb_from}); "
                                "ACC_DROP_BITS drops exactly that digit and re-balances nothing: give -DACC_DROP_BITS=${_adb_w0}")
        endif()
    endif()
endif()
if(P2_DERIVE_K0 AND (NOT ACC_DROP_BITS STREQUAL "" OR P2_SCHEDULE MATCHES "/A" OR _p2s_k3))
    message(FATAL_ERROR "P2_DERIVE_K0 does not go with ACC_DROP_BITS, an /A tag or a 3-bit layer (P2_SCHEDULE='${P2_SCHEDULE}' "
                        "ACC_DROP_BITS='${ACC_DROP_BITS}'): deriving K_0 = g - K_1 - K_2 - K_3 needs <g^-1(c), g> = c, which an "
                        "approximate gadget does not give (it gives c - eps), and a derived 3-bit layer would cost 14 noise units "
                        "instead of 8 (design_stacka 2.4)")
endif()
# definitions only when set: the default build keeps today's compile flags (an empty -DACC_DROP_BITS_OVERRIDE= would not
# compile); include/Param.h falls back to "" and 0. main.cpp's setup_p2_schedule reads them at key generation (it calls
# AmortizedScheme::set_p2_schedule only when one of them is set).
if(NOT P2_SCHEDULE STREQUAL "")
    add_definitions(-DP2_SCHEDULE_SPEC="${P2_SCHEDULE}")
endif()
if(NOT ACC_DROP_BITS STREQUAL "")
    add_definitions(-DACC_DROP_BITS_OVERRIDE=${ACC_DROP_BITS})
endif()

# R4-2: kernel back end of the accumulator ring (include/kernels/Kernels.h). KERNELS is the build default:
# HEXL (default: HEXL's NTT and helper.h's MAC, the code paths of R4-5), SCALAR (HEXL's NTT, design_kernels
# 6.1, and the portable blocked MAC: uint64_t loops), AVX512 (the U32 NTT engine and U32 blocks), IFMA (the
# IFMA52 NTT engine and IFMA52 blocks) or AUTO (the widest the CPU offers: ifma, else avx512, else scalar).
# At run time NTRU_KERNELS=hexl|scalar|avx512|ifma|auto overrides it (read once, before key generation); a
# back end the CPU lacks is an error (exit 1), never a silent fallback. Every back end gives bit-identical
# outputs. The kernel TUs (src/kernels/{scalar,avx512,ifma,ifma_u32}.cpp) get their own ISA flags and no LTO
# (the object library ntru_kern below); the two IFMA TUs only when the compiler takes their flags.
run_option(KERNELS "HEXL")
if(NOT KERNELS MATCHES "^(HEXL|AUTO|IFMA|AVX512|SCALAR)$")
    message(FATAL_ERROR "KERNELS must be HEXL, AUTO, IFMA, AVX512 or SCALAR (got '${KERNELS}'); NTRU_KERNELS="
                        "hexl|scalar|avx512|ifma|auto picks one at run time")
endif()
include(CheckCXXCompilerFlag)
check_cxx_compiler_flag("-mavx512f" NTRU_CC_MAVX512F)
check_cxx_compiler_flag("-mavx512dq" NTRU_CC_MAVX512DQ)
check_cxx_compiler_flag("-mavx512vl" NTRU_CC_MAVX512VL)
check_cxx_compiler_flag("-mavx512ifma" NTRU_CC_MAVX512IFMA)
if(NTRU_CC_MAVX512F AND NTRU_CC_MAVX512DQ AND NTRU_CC_MAVX512VL)
    set(NTRU_CC_AVX512 TRUE)
else()
    set(NTRU_CC_AVX512 FALSE)
endif()
if(NTRU_CC_AVX512 AND NTRU_CC_MAVX512IFMA)
    set(NTRU_CC_IFMA TRUE)
else()
    set(NTRU_CC_IFMA FALSE)
endif()
if(KERNELS STREQUAL "IFMA" AND NOT NTRU_CC_IFMA)
    message(FATAL_ERROR "KERNELS=IFMA: the compiler cannot build AVX512-IFMA code (it does not take -mavx512f -mavx512dq "
                        "-mavx512vl -mavx512ifma); use KERNELS=AUTO, AVX512, SCALAR or HEXL")
endif()
if(KERNELS STREQUAL "AVX512" AND NOT NTRU_CC_AVX512)
    message(FATAL_ERROR "KERNELS=AVX512: the compiler cannot build AVX-512 code (it does not take -mavx512f -mavx512dq "
                        "-mavx512vl); use KERNELS=AUTO, SCALAR or HEXL")
endif()
if(LEGACY_BOOTSTRAP AND NOT KERNELS STREQUAL "HEXL")
    message(WARNING "KERNELS=${KERNELS} with LEGACY_BOOTSTRAP: the kernels serve the P0/P2 blind rotations only; "
                    "LEGACY_BOOTSTRAP runs the original code (HEXL)")
endif()
add_definitions(-DNTRU_KERNELS_DEFAULT="${KERNELS}")
set(_kern_tus "scalar")
if(NTRU_CC_AVX512)
    string(APPEND _kern_tus " avx512")
endif()
if(NTRU_CC_IFMA)
    string(APPEND _kern_tus " ifma")
endif()

message(STATUS "Blind rotation: LEGACY_BOOTSTRAP=${LEGACY_BOOTSTRAP} ENABLE_P2=${ENABLE_P2} P2_DERIVE_K0=${P2_DERIVE_K0} P2_SCHEDULE=${P2_SCHEDULE} ACC_DROP_BITS=${ACC_DROP_BITS} MSG_BITS=${MSG_BITS} TWO_KEY=${TWO_KEY} HAMMING=${HAMMING} L_POS=${L_POS} "
               "KERNELS=${KERNELS} (NTRU_KERNELS overrides it at run time; kernel TUs: ${_kern_tus}); "
               "cached: ENABLE_PROFILE=${ENABLE_PROFILE} ENABLE_MEMORY_CHECK=${ENABLE_MEMORY_CHECK}")

if(LEGACY_BOOTSTRAP)
    add_definitions(-DLEGACY_BOOTSTRAP)
endif()
if(ENABLE_P2)
    add_definitions(-DBLIND_ROTATION_P2)
endif()
if(P2_DERIVE_K0)
    add_definitions(-DP2_DERIVE_K0)
endif()

if(ENABLE_PROFILE)
    add_definitions(-DENABLE_PROFILE)
endif()

if(ENABLE_MEMORY_CHECK)
    add_definitions(-DENABLE_MEMORY_CHECK)
endif()

# R4-5: threads of one bootstrap. THREADS=1 (default) is the serial build, without OpenMP. THREADS=k
# (2..1024) builds with OpenMP and runs each bootstrap on k threads; at run time OMP_NUM_THREADS
# overrides k and NTRU_THREAD_SCHED=dynamic|static picks the schedule (default dynamic). Every output
# is bit-identical to the serial build for any thread count and schedule (docs/IMPROVEMENTS.md, R4-5).
# BENCH_THREADS=t1,t2,... (BOOTSTRAP, OpenMP builds): after the usual run, the same bootstrap (same
# keys, same input) is timed for every listed thread count, interleaved round by round for
# BENCH_ITERS rounds, and the outputs are compared. Throughput (several bootstraps at once) is
# measured with separate processes; there is no option for it.
run_option(THREADS "1")
if(NOT THREADS MATCHES "^[1-9][0-9]*$" OR THREADS GREATER 1024)
    message(FATAL_ERROR "THREADS must be an integer in 1..1024 (got '${THREADS}'); 1 is the serial build without OpenMP")
endif()
run_option(BENCH_THREADS "")
if(SELECTED_FUNC STREQUAL "REJECT_SAMPLING" OR SELECTED_FUNC STREQUAL "FAILURE_PROBABILITY" OR SELECTED_FUNC STREQUAL "TEST")
    set(_func_bootstrap FALSE)
else()
    set(_func_bootstrap TRUE)   # BOOTSTRAP, also what an unset or invalid SELECTED_FUNC runs
endif()
if(NOT BENCH_THREADS STREQUAL "")
    if(NOT BENCH_THREADS MATCHES "^[1-9][0-9]*(,[1-9][0-9]*)*$")
        message(FATAL_ERROR "BENCH_THREADS must be a comma-separated list of positive integers, e.g. 1,2,3,4 (got '${BENCH_THREADS}')")
    endif()
    string(REPLACE "," ";" _bench_threads_list "${BENCH_THREADS}")
    foreach(_t IN LISTS _bench_threads_list)
        if(_t GREATER 1024)
            message(FATAL_ERROR "BENCH_THREADS=${BENCH_THREADS}: every entry must be in 1..1024 (got ${_t})")
        endif()
    endforeach()
    if(THREADS LESS 2)
        message(FATAL_ERROR "BENCH_THREADS=${BENCH_THREADS} needs an OpenMP build: give THREADS=<k>, k >= 2, as well "
                            "(e.g. -DTHREADS=4 -DBENCH_THREADS=1,2,3,4)")
    endif()
    if(ENABLE_PROFILE)
        message(FATAL_ERROR "BENCH_THREADS with ENABLE_PROFILE: profiled bootstraps run on one thread (the profile counters are "
                            "not thread-safe), so every entry would time one thread; ENABLE_PROFILE is cached: pass "
                            "-DENABLE_PROFILE=OFF")
    endif()
    if(NOT _func_bootstrap)
        message(WARNING "BENCH_THREADS only affects SELECTED_FUNC=BOOTSTRAP (this build: ${SELECTED_FUNC}): no thread sweep runs")
    elseif(NOT PARAM IN_LIST CONFIGS_AMORTIZED)
        message(WARNING "BENCH_THREADS has no effect with ${PARAM}: the native scheme stays serial and has no thread sweep")
    endif()
    add_definitions(-DBENCH_THREADS_LIST=${BENCH_THREADS})
endif()
if(THREADS GREATER 1)
    find_package(OpenMP COMPONENTS CXX)
    if(NOT OpenMP_CXX_FOUND)
        message(FATAL_ERROR "THREADS=${THREADS} needs OpenMP for C++ (GCC: libgomp; Clang: libomp), which CMake did not find: "
                            "install it, or build the serial code (THREADS=1, the default)")
    endif()
    cmake_host_system_information(RESULT _ncpu QUERY NUMBER_OF_LOGICAL_CORES)
    if(THREADS GREATER _ncpu)
        message(WARNING "THREADS=${THREADS} exceeds the ${_ncpu} logical CPUs of this host: oversubscribed threads are slow "
                        "(OpenMP threads spin while they wait); OMP_NUM_THREADS sets the count at run time")
    endif()
    if(LEGACY_BOOTSTRAP)
        message(WARNING "THREADS with LEGACY_BOOTSTRAP: the original blind rotation stays serial; only its external key switch "
                        "runs on the threads")
    endif()
    if(PARAM IN_LIST CONFIGS_NATIVE)
        message(WARNING "THREADS with ${PARAM}: the native scheme stays serial")
    endif()
    if(ENABLE_PROFILE)
        message(WARNING "THREADS with ENABLE_PROFILE: the profile counters are not thread-safe, so the profiled bootstraps run "
                        "on one thread (set_threads() clamps to 1)")
    endif()
    add_definitions(-DNTRU_THREADS=${THREADS})
    message(STATUS "Threads: THREADS=${THREADS} (OpenMP ${OpenMP_CXX_VERSION}; OMP_NUM_THREADS overrides it at run time, "
                   "NTRU_THREAD_SCHED=dynamic|static) BENCH_THREADS=${BENCH_THREADS}")
else()
    message(STATUS "Threads: THREADS=1 (serial build, no OpenMP) BENCH_THREADS=${BENCH_THREADS}")
endif()


include_directories(include)

# R4-2: the kernel TUs, each with its own ISA flags and namespace (include/kernels/impl.h), outside LTO and
# IPO (the library builds with -flto): an object library without INTERPROCEDURAL_OPTIMIZATION, linked into
# ntru_lib. No -march=native here: the scalar TU has no AVX-512 (no zmm), the avx512 TU no IFMA (no
# vpmadd52); scripts/check_isa.sh checks both and the ODR rule.
set(_kern_common -O3 -fno-lto)
set(_kern_avx512 -mavx512f -mavx512dq -mavx512vl -mprefer-vector-width=512)
set_source_files_properties(src/kernels/scalar.cpp PROPERTIES COMPILE_OPTIONS "${_kern_common};-mno-avx512f")
set(_kern_sources src/kernels/scalar.cpp)
if(NTRU_CC_AVX512)
    set_source_files_properties(src/kernels/avx512.cpp PROPERTIES COMPILE_OPTIONS "${_kern_common};${_kern_avx512};-mno-avx512ifma")
    list(APPEND _kern_sources src/kernels/avx512.cpp)
endif()
if(NTRU_CC_IFMA)
    # R4-2b: the ifma back end's blocks in two TUs (IFMA52 here, U32 with Split52 in ifma_u32.cpp), compiled in parallel
    set_source_files_properties(src/kernels/ifma.cpp src/kernels/ifma_u32.cpp PROPERTIES COMPILE_OPTIONS "${_kern_common};${_kern_avx512};-mavx512ifma")
    list(APPEND _kern_sources src/kernels/ifma.cpp src/kernels/ifma_u32.cpp)
endif()
add_library(ntru_kern OBJECT ${_kern_sources})
set_target_properties(ntru_kern PROPERTIES INTERPROCEDURAL_OPTIMIZATION FALSE)

add_library(ntru_lib src/NTRU.cpp src/P2.cpp src/P2_ref.cpp   # P2_ref.cpp: R4-5 reference oracles (tests)
            src/kernels/dispatch.cpp src/kernels/bench.cpp $<TARGET_OBJECTS:ntru_kern>)   # bench.cpp: R4-2b profile bench
if(NTRU_CC_AVX512)
    target_compile_definitions(ntru_lib PRIVATE NTRU_KERN_AVX512=1)
endif()
if(NTRU_CC_IFMA)
    target_compile_definitions(ntru_lib PRIVATE NTRU_KERN_IFMA=1)
endif()
if(THREADS GREATER 1)
    # PUBLIC: main.cpp (tests, reports) is compiled with OpenMP too, so _OPENMP is the same in every unit
    target_link_libraries(ntru_lib PUBLIC OpenMP::OpenMP_CXX)
endif()

target_compile_options(ntru_lib PRIVATE
    -O3
    -march=native
    -flto
    -fomit-frame-pointer
    # GCC prefers 256-bit vectors on many AVX-512 CPUs; the lazily reduced inner products
    # (P0-B/P2) and the digit decomposition are about 20% faster with 512-bit ones here.
    # Exact integer arithmetic, so results do not depend on it.
    -mprefer-vector-width=512
)
set_target_properties(ntru_lib PROPERTIES INTERPROCEDURAL_OPTIMIZATION TRUE)

add_executable(ntru_bench main.cpp)

target_link_libraries(ntru_bench PRIVATE ntru_lib hexl)
set_target_properties(ntru_bench PROPERTIES INTERPROCEDURAL_OPTIMIZATION TRUE)

cmake_minimum_required(VERSION 3.10)
project(AmortNTRU)

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_STANDARD 20)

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
if(SELECTED_FUNC STREQUAL "REJECT_SAMPLING")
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

# Number of NAND + bootstrap trials of FAILURE_PROBABILITY (each gives n noise samples)
set(FAIL_TRIALS "100" CACHE STRING "Trials of the FAILURE_PROBABILITY experiment")
add_definitions(-DFAIL_TRIALS=${FAIL_TRIALS})

if(SELECTED_FUNC STREQUAL "REJECT_SAMPLING")
    add_definitions(-DREJECT_SAMPLING)
elseif(SELECTED_FUNC STREQUAL "FAILURE_PROBABILITY")
    add_definitions(-DFAILURE_PROBABILITY)
elseif(SELECTED_FUNC STREQUAL "TEST")
    add_definitions(-DRUN_TESTS)
endif()


# P1: accumulator ring (Q, noise of bsk / ksk_aut, gadget widths), see include/Param.h
set(ACC_PARAM "PAPER" CACHE STRING "Accumulator preset: PAPER | VAR2 | VAR4 | VAR8")
set_property(CACHE ACC_PARAM PROPERTY STRINGS PAPER VAR2 VAR4 VAR8)
if(NOT ACC_PARAM MATCHES "^(PAPER|VAR2|VAR4|VAR8)$")
    message(FATAL_ERROR "ACC_PARAM must be PAPER, VAR2, VAR4 or VAR8 (got '${ACC_PARAM}')")
endif()
add_definitions(-DACC_PARAM_${ACC_PARAM})

# P1: shorter external key switch (l_q 7/8/4 -> 5/5/3); meant for ACC_PARAM=VAR8 at a 2^-64 target
set(KS_PARAM "PAPER" CACHE STRING "External key switch: PAPER | SHORT")
set_property(CACHE KS_PARAM PROPERTY STRINGS PAPER SHORT)
if(KS_PARAM STREQUAL "SHORT")
    add_definitions(-DKS_PARAM_SHORT)
elseif(NOT KS_PARAM STREQUAL "PAPER")
    message(FATAL_ERROR "KS_PARAM must be PAPER or SHORT (got '${KS_PARAM}')")
endif()

# Optional overrides of single accumulator parameters (empty = use the preset)
set(ACC_Q      "" CACHE STRING "Override Q (prime, Q = 1 mod 2N, Q < 2^26)")
set(ACC_NOISE  "" CACHE STRING "Override bsk/ksk_aut noise: TERNARY, UNIFORM<B> (values -B..B) or CBD<eta>")
set(ACC_WIDTHS "" CACHE STRING "Override accumulator gadget digit widths, low to high, e.g. 6,6,6,6")
set(AUT_WIDTHS "" CACHE STRING "Override automorphism gadget digit widths")
if(ACC_Q)
    add_definitions(-DACC_Q_OVERRIDE=${ACC_Q})
endif()
if(ACC_NOISE)
    if(ACC_NOISE STREQUAL "TERNARY")
        add_definitions(-DACC_NOISE_KIND_OVERRIDE=0 -DACC_NOISE_PARAM_OVERRIDE=0)
    elseif(ACC_NOISE MATCHES "^UNIFORM([0-9]+)$")
        add_definitions(-DACC_NOISE_KIND_OVERRIDE=1 -DACC_NOISE_PARAM_OVERRIDE=${CMAKE_MATCH_1})
    elseif(ACC_NOISE MATCHES "^CBD([0-9]+)$")
        add_definitions(-DACC_NOISE_KIND_OVERRIDE=2 -DACC_NOISE_PARAM_OVERRIDE=${CMAKE_MATCH_1})
    else()
        message(FATAL_ERROR "ACC_NOISE must be TERNARY, UNIFORM<B> or CBD<eta> (got '${ACC_NOISE}')")
    endif()
endif()
if(ACC_WIDTHS)
    add_definitions(-DACC_WIDTHS_OVERRIDE=${ACC_WIDTHS})
endif()
if(AUT_WIDTHS)
    add_definitions(-DAUT_WIDTHS_OVERRIDE=${AUT_WIDTHS})
endif()
message(STATUS "Accumulator: ACC_PARAM=${ACC_PARAM} KS_PARAM=${KS_PARAM} ACC_Q=${ACC_Q} ACC_NOISE=${ACC_NOISE} ACC_WIDTHS=${ACC_WIDTHS} AUT_WIDTHS=${AUT_WIDTHS}")


option(ENABLE_PROFILE "Enable profiling logs" OFF)
option(ENABLE_MEMORY_CHECK "Enable memory footprint" OFF)
option(LEGACY_BOOTSTRAP "Use the original (pre-P0) blind rotation" OFF)
option(ENABLE_P2 "P2: 2-bit selection with shared decomposition (different key format)" OFF)
option(P2_DERIVE_K0 "P2: derive K_0 = g - K_1 - K_2 - K_3 instead of storing it (6 noise units per layer)" OFF)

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


include_directories(include)
add_library(ntru_lib src/NTRU.cpp src/P2.cpp)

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

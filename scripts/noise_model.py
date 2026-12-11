#!/usr/bin/env python3
"""Parameter / noise / cost model for NTRU amortized bootstrapping (TCHES code).

Implements the models of the design note "NTRU Amortized Bootstrapping 實作改進方向"
(sections 現況基準, P0-C, P1, P2, 必修的正確性與安全性項目 and the appendix
"附錄：雜訊模型、成本模型與驗證範圍"):

* noise models
    paper     : TCHES §5.4 upper bound, E_ksaut counted h*l_pos times
    corrected : P0-C, E_ksaut counted once (an accumulator wraps around at most once)
    p2        : 2-bit selection with shared decomposition, h*(4a+b)*dE_ep
* main-loop transform counts (legacy / after P0-A / P2), pointwise MACs, EncV counts,
  key sizes and the post-P0-A cost model
* the exact acceptance probability p_acc of the keygen rejection rule and delta = -log2 p_acc
* a joint-search scaffold and the inputs for the security estimators
* P3-C (multi-bit LUT, messages in Z_p, f_Q = 1 + 2p f'): the f'-dependent terms with
  Var(2p f'_i) = 4p^2 v, the LUT failure probability (half box q/(4p), plus the rounding of the
  input to Z_2N), and the external key-switch gadget each p needs (`lut`)
* P3-A (two keys): the noise V_2k of the F -> f_s switch (NAF digits for base 2), its place in
  the failure probability, and the largest sigma_e each set allows (`twokey`)
* R4-1 (two keys, external key switch at a raised modulus Q' under F): the accumulators are switched
  Q -> Q', the key switch runs at Q' with a gadget at Q', the n-ring result is switched Q' -> q
  (eval/lut/twokey --ks-qbits b). Q' and the default gadget come from include/Param.h
  (ks_mod_for_bits / ks_default_base / ks_default_drop), the one source of truth; `estimator-inputs`
  lists the new instance S4 (F at Q') and f_s at the floor sigma_e = 1
* R4-2b (kernels): the BSK as the kernels store it (32-bit key panels for the P2 one-hot and merged keys,
  eval --kernels panel32), the kernels' MAC plan (block set and forward output mode per layer type, from the
  bounds of include/kernels/Bounds.h) and the segment cost model with unit-cost sets shared with Stack A
  (eval --cost segments --unit-costs hexl-vm|kernels-vm|FILE.json)
* R4-3 (Stack A): P2 schedules of 2- and 3-bit layers with a gadget per layer, exact E<L> or approximate A<L>
  (the lowest digit dropped with mean-zero rounding): the per-layer noise model of include/NoiseModel.h, counts,
  sizes, the per-layer MAC plan and segment costs (eval/lut --schedule, --acc-drop-bits, --blocks), and the
  schedule search engine (`schedule`, search_schedules: one Pareto DP per unit-cost set)
* R4-4 (item 4 without Stack A): 4b, the accumulator noise may be as wide as the key f_Q = 1 + 2p f'
  (s2 <= Var(f_Q) = 2p^2, Params.check()), with the 4b candidates s2 = 16 / 32 / 64 / 128 (P4B_CANDIDATES: Q
  extrapolated from a fit to the DvW boundary of the P1 presets, instance S5, NOT estimated; eval/lut --acc,
  eval --acc-q S2=Q, `accvar`); 4c, the floor sigma_e >= sigma_min = max(1, q/2^b) of the F -> f_s switch
  (eval/twokey --qsigma-bits b, CMake TWO_KEY_QSIGMA_BITS) and twokey --h / --lpos; 4a, kappa (LUT_KAPPA: the next
  bootstrap reads sums of kappa outputs) in the automatic sigma_e and the claim (eval/twokey --kappa);
  `estimator-inputs` sections 6 (S5: the 4b Q and the LWE view of f') and 7 (f_s at sigma_min) list the inputs the
  original estimators must confirm
* R4-4 part two (item 4 with Stack A): `lutpresets`, the 3/4-bit LUT presets per item subset (today, 1 = Phase A,
  1+3, 1+4b, 1+3+4b = Phase B, and the 4c rows) under one cost set, a thin wrapper of search_schedules, with their
  CMake lines (VAR16..VAR128, LUT_KAPPA, TWO_KEY_QSIGMA_BITS) and --acc-q for the re-derivation once the
  estimators answer; twokey --schedule / --acc-drop-bits (the 4c rows with Stack A); schedule --acc-q (the 4b Q)
  and --qsigma-bits (the floor sigma_min as the feasibility point)

Standard library only.  NOTHING here runs a lattice estimator: every security number must
come from the original Sage scripts (see the `estimator-inputs` subcommand).

Subcommands (run `noise_model.py <cmd> -h` for the options):
    tables            reproduce the numbers of the design note (doc vs computed, match flag)
    eval              full noise budget / counts / sizes / cost of one configuration
    pacc              exact p_acc and delta of the rejection rule (+ the C++ experiment table)
    search            joint parameter search scaffold (P1 "重跑 joint search")
    estimator-inputs  ready-to-paste Sage snippets and a record template
    lut               P3-C: noise and p_fail of 2^k-message lookup tables, and the KS gadget they need
    twokey            P3-A: largest switching-key noise sigma_e per set, q/sigma_e, smaller h
    schedule          R4-3: Stack A schedule search (P2 layers and gadgets x external-KS gadgets)
    lutpresets        R4-4 part two: the 3/4-bit LUT presets per item subset (Phase A, Phase B, 4c), one cost set
    accvar            R4-4 4b: the DvW fit, candidate Q per noise variance s2 > 8 and their kernel limits
    selftest          internal consistency checks of this script
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import re
import sys
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from itertools import accumulate, combinations
from operator import mul
from pathlib import Path

# ---------------------------------------------------------------------------
# Constants (doc: 現況基準 and the appendix)
# ---------------------------------------------------------------------------

N_ACC = 1024            # accumulator ring degree N
V_FPRIME = 0.5          # variance v of the ternary f' in f_Q = 1 + 4 f'
SIGMA2_BASE = 0.5       # noise variance of the external (base-ring) key-switching key
MIB = 1 << 20
NS_DOC = (2048, 4096, 8192)        # parameter sets kept by the doc
NS_ALL = (1024, 2048, 4096, 8192)  # including n = 1024 (P0-C table only)
KS_BASES = (2, 4, 8, 16, 32)       # external key-switch gadget bases considered
KS_BASES_RAISED = KS_BASES + (64, 128, 256, 512, 1024)   # R4-1: bases of a gadget at Q' (CMake KS_BQ: 2..1024)
KS_MAX_L_RAISED = 4                # R4-1: CMake refuses a gadget at Q' with more digits (l' <= 4)
V_F = 0.5                          # R4-1: variance of the dense user key F (ternary, P(0) = 1/2)


class InputError(ValueError):
    """Invalid command-line input; main() prints it as 'prog cmd: error: ...' (exit code 2)."""


# ---------------------------------------------------------------------------
# Gadgets
# ---------------------------------------------------------------------------

def log2_pow2(b: int) -> int:
    """log2 of a power-of-two gadget base (rejects other bases, like helper::init_gadget)."""
    if b < 2 or b & (b - 1):
        raise ValueError(f"gadget base must be a power of two >= 2 (got {b})")
    return b.bit_length() - 1


def gadget_len(mod: int, base: int, drop: int = 0) -> int:
    """Number of digits exactly as helper::init_gadget in the C++ code:
    l = ceil((bit_width(mod - 1) - drop) / log2(base))."""
    bits = (mod - 1).bit_length()
    if not 0 <= drop < bits:
        raise ValueError(f"drop = {drop} must lie in [0, {bits})")
    return -(-(bits - drop) // log2_pow2(base))


def uniform_widths(mod: int, base: int) -> tuple[int, ...]:
    """Digit widths of the exact (drop = 0) power-of-two gadget of the C++ code."""
    return (log2_pow2(base),) * gadget_len(mod, base, 0)


def balanced_widths(mod: int, L: int) -> tuple[int, ...]:
    """L mixed-radix digits covering bit_width(mod - 1) bits, as equal as possible, wider
    digits first (low to high), e.g. Q = 25,417,729 and L = 4 give (7, 6, 6, 6)."""
    bits = (mod - 1).bit_length()
    if L < 1:
        raise ValueError(f"the number of digits must be >= 1 (got {L})")
    w, r = divmod(bits, L)
    if w < 1:
        raise ValueError(f"cannot split {bits} bits into {L} digits")
    return (w + 1,) * r + (w,) * (L - r)


def gamma2(w: int) -> float:
    """E[d^2] of a balanced digit uniform on [-2^(w-1), 2^(w-1)): (4^w + 2) / 12."""
    return (4 ** w + 2) / 12


def fmt_widths(ws) -> str:
    """Compact digit-width list: '[4]x5' or '7,6,6,6'."""
    ws = tuple(ws)
    return f"[{ws[0]}]x{len(ws)}" if len(set(ws)) == 1 else ",".join(map(str, ws))


def parse_widths(s: str) -> tuple[int, ...]:
    """'4,4,4,4,4' or '4x5' -> (4, 4, 4, 4, 4); at least one width, every width >= 1."""
    m = re.fullmatch(r"\s*(\d+)\s*[x*]\s*(\d+)\s*", s)
    try:
        ws = (int(m.group(1)),) * int(m.group(2)) if m else tuple(int(t) for t in s.split(",") if t.strip())
    except ValueError:
        raise InputError(f"invalid digit widths {s!r} (expected e.g. 7,6,6,6 or 4x5)") from None
    if not ws or min(ws) < 1:
        raise InputError(f"invalid digit widths {s!r}: need at least one digit, every width >= 1")
    return ws


def parse_int_list(s: str) -> list[int]:
    try:
        return [int(t) for t in s.split(",") if t.strip()]
    except ValueError:
        raise InputError(f"invalid integer list {s!r} (expected e.g. 3,4,5)") from None


# ---------------------------------------------------------------------------
# Failure probability
# ---------------------------------------------------------------------------

def _log2_erfc_asymptotic(x: float) -> float:
    """erfc(x) ~ exp(-x^2)/(x sqrt(pi)) * sum_k (-1)^k (2k-1)!!/(2x^2)^k  (x large)."""
    t, s, term = 1.0 / (2.0 * x * x), 1.0, 1.0
    for k in range(1, 8):
        term *= -(2 * k - 1) * t
        s += term
    return (-x * x - math.log(x * math.sqrt(math.pi)) + math.log(s)) / math.log(2)


def log2_erfc(x: float) -> float:
    """log2(erfc(x)); math.erfc is used until ~1e-270, the asymptotic expansion beyond."""
    if x < 25.0:
        return math.log2(math.erfc(x))
    return _log2_erfc_asymptotic(x)


def erfc_arg_for_log2(target: float) -> float:
    """Inverse of log2_erfc on x >= 0 (bisection)."""
    lo, hi = 0.0, 64.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if log2_erfc(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def threshold(q: int) -> float:
    """Decryption margin of the appendix formula: q/16 - 5/4."""
    return q / 16 - 5 / 4


def log2_pfail(q: int, E_out: float) -> float:
    """p_fail = erfc((q/16 - 5/4) / sqrt(2 E_out)), as log2."""
    return log2_erfc(threshold(q) / math.sqrt(2.0 * E_out))


def sigma_from_log2_pfail(q: int, lp: float) -> float:
    """sigma whose model p_fail is 2^lp (the doc's 'measured sigma from measured p_fail')."""
    return threshold(q) / (math.sqrt(2.0) * erfc_arg_for_log2(lp))


# ---------------------------------------------------------------------------
# Primes
# ---------------------------------------------------------------------------

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)   # deterministic below 3.3e24


def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin (exact for n < 3.3e24)."""
    if n < 2:
        return False
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def ntt_friendly(p: int, ring_degree: int) -> bool:
    """Prime with p = 1 (mod 2 * ring_degree)."""
    return p % (2 * ring_degree) == 1 and is_prime(p)


def ntt_primes(m: int, lo: int, hi: int) -> list[int]:
    """Primes p = 1 (mod m) with lo <= p <= hi, ascending."""
    first = lo + (1 - lo) % m
    return [x for x in range(first, hi + 1, m) if is_prime(x)]


def ntt_primes_below(m: int, x: int, k: int) -> list[int]:
    """The k largest primes p = 1 (mod m) with p < x, descending."""
    out, c = [], x - 1 - (x - 2) % m
    while len(out) < k and c > 1:
        if is_prime(c):
            out.append(c)
        c -= m
    return out


# ---------------------------------------------------------------------------
# Parameter sets
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Params:
    """A complete parameter set.  Accumulator and automorphism gadgets are digit widths
    (bits, low to high); the external key-switch gadget is (B_q, drop_q) as in the C++ code,
    at q, or at Q' = ks_mod when ks_qbits is set (R4-1)."""

    name: str
    n: int                       # base ring dimension
    q: int                       # base modulus
    h: int                       # Hamming weight of the sparse ternary base key
    l_pos: int                   # position bits, R_pos = 2^l_pos
    Q: int                       # accumulator modulus
    s2: float                    # noise variance of bsk / ksk_aut (varsigma^2)
    acc_widths: tuple[int, ...]  # accumulator gadget, L_Q digits
    aut_widths: tuple[int, ...]  # automorphism gadget, L_aut digits
    Bq: int                      # external key-switch gadget base
    drop_q: int                  # low bits dropped by the external (approximate) gadget
    N: int = N_ACC
    v: float = V_FPRIME
    sigma2: float = SIGMA2_BASE
    msg_bits: int = 1            # P3-C: messages in Z_p, p = 2^msg_bits (1 = the binary scheme)
    tk_sigma: float = 0.0        # P3-A: noise sigma_e of the F -> f_s switching key (0 = one key; base 2, NAF)
    ks_qbits: int = 0            # R4-1: external key switch at Q' = ks_mod_for_bits(b) under F (0: at q); two keys only
    v_F: float = V_F             # R4-1: variance of F (the Q' -> q rounding multiplies F)
    schedule: tuple | None = None   # R4-3: the P2 schedule, one LayerSpec per layer first to last (parse_schedule);
                                    #       None: today's layout through today's arithmetic (every default output)
    acc_drop: int = 0            # R4-3: ACC_DROP_BITS W of the build (untagged layers drop the default gadget's lowest
                                 #       digit); informational: the dropped bits are in the schedule's LayerSpecs

    @property
    def p_msg(self) -> int:
        return 1 << self.msg_bits

    @property
    def ks_mod(self) -> int:
        """Modulus of the external key switch: q, or (R4-1) Q' = ks_mod_for_bits(ks_qbits) of
        include/Param.h (the table is read from there, see ks_table())."""
        if not self.ks_qbits:
            return self.q
        tab = ks_table()
        if self.ks_qbits not in tab.mod:
            raise InputError(f"ks_qbits = {self.ks_qbits} is not in the Q' table of {tab.path} "
                             f"(b = {min(tab.mod)}..{max(tab.mod)})")
        return tab.mod[self.ks_qbits]

    @property
    def l_q(self) -> int:
        """Digits of the external key-switch gadget, at ks_mod (l' at Q' in raised mode)."""
        return gadget_len(self.ks_mod, self.Bq, self.drop_q)

    @property
    def L_Q(self) -> int:
        return len(self.acc_widths)

    @property
    def L_aut(self) -> int:
        return len(self.aut_widths)

    @property
    def bits(self) -> int:
        """Bits selected per nonzero key coefficient: the sign plus l_pos position bits."""
        return self.l_pos + 1

    @property
    def R(self) -> int:
        return 1 << self.l_pos

    @property
    def layers(self) -> tuple[int, int]:
        """P2 layering (a, b): a 2-bit layers and b in {0, 1} 1-bit layers, divmod(l_pos+1, 2)."""
        return divmod(self.bits, 2)

    def describe(self) -> str:
        ks = (f"(B_q,l_q,drop)=({self.Bq},{self.l_q},{self.drop_q})" if not self.ks_qbits else
              f"KS at Q'={self.ks_mod:,} (KS_QBITS={self.ks_qbits}): (B',l',drop')=({self.Bq},{self.l_q},{self.drop_q})")
        return (f"n={self.n} q={self.q:,} h={self.h} l_pos={self.l_pos} (R_pos={self.R}) | "
                f"N={self.N} Q={self.Q:,} s2={self.s2:g} acc={fmt_widths(self.acc_widths)} "
                f"aut={fmt_widths(self.aut_widths)} | " + ks)

    def warnings(self) -> list[str]:
        out, qbits = [], (self.Q - 1).bit_length()
        if self.ks_qbits and self.l_q > KS_MAX_L_RAISED:
            out.append(f"gadget at Q' (B',l',drop')=({self.Bq},{self.l_q},{self.drop_q}) has more than {KS_MAX_L_RAISED} "
                       f"digits: CMake refuses it (with KS_QBITS, KS_BQ/KS_DROP are the gadget at Q', not at q)")
        if sum(self.acc_widths) < qbits:
            out.append(f"accumulator gadget {fmt_widths(self.acc_widths)} covers {sum(self.acc_widths)} < {qbits} bits of Q")
        if sum(self.aut_widths) < qbits:
            out.append(f"automorphism gadget {fmt_widths(self.aut_widths)} covers {sum(self.aut_widths)} < {qbits} bits of Q")
        if not ntt_friendly(self.q, self.n):
            out.append(f"q = {self.q:,} is not a prime = 1 mod 2n")
        if not ntt_friendly(self.Q, self.N):
            out.append(f"Q = {self.Q:,} is not a prime = 1 mod 2N")
        if not 0 < self.h <= self.n:
            out.append(f"h = {self.h} outside (0, n]")
        return out

    def check(self) -> None:
        """Raise InputError for values the model cannot evaluate (warnings() lists the rest)."""
        if self.n < 1 or self.N < 2:
            raise InputError(f"need n >= 1 and N >= 2 (got n={self.n}, N={self.N})")
        if self.q < 2 or self.Q < 2:
            raise InputError(f"need q >= 2 and Q >= 2 (got q={self.q}, Q={self.Q})")
        if not 0 < self.h <= self.n:
            raise InputError(f"need 0 < h <= n (got h={self.h}, n={self.n})")
        if self.l_pos < 0:
            raise InputError(f"need l_pos >= 0 (got {self.l_pos})")
        if min(self.s2, self.v, self.sigma2) < 0:
            raise InputError(f"variances must be >= 0 (got s2={self.s2:g}, v={self.v:g}, sigma2={self.sigma2:g})")
        if self.v_F < 0:
            raise InputError(f"the variance v_F of F must be >= 0 (got {self.v_F:g})")
        if not 1 <= self.msg_bits or self.p_msg > self.N // 2:
            raise InputError(f"need 1 <= msg_bits and p = 2^msg_bits <= N/2 (got msg_bits={self.msg_bits})")
        cap = 2 * self.p_msg * self.p_msg     # R4-4 (4b): Var(f_Q) = 4p^2 Var(f') with f' ternary (0.5), as C++
        if self.s2 > cap:
            k = msg_bits_for_noise(self.s2)
            hint = (f"use --msg-bits >= {k}" if k is not None and 1 << k <= self.N // 2 else
                    f"no message modulus p <= N/2 = {self.N // 2} admits it")
            raise InputError(f"s2 = {self.s2:g} exceeds Var(f_Q) = 2p^2 = {cap} at msg_bits={self.msg_bits} (p={self.p_msg}): "
                             f"the noise must not be wider than the key f_Q = 1 + 2p f' (design_presets 3.1); {hint}")
        for what, ws in (("accumulator", self.acc_widths), ("automorphism", self.aut_widths)):
            if not ws or min(ws) < 1:
                raise InputError(f"{what} gadget needs at least one digit, every width >= 1 (got {ws})")
        if self.ks_qbits:
            self.check_raised()
        self.l_q                     # raises ValueError for a bad external KS gadget (B_q, drop)
        if self.schedule is not None:
            check_schedule(self)
        if self.ks_qbits and not self.tk_sigma > 0:
            raise InputError(f"the raised key switch (ks_qbits = {self.ks_qbits}) needs two keys (tk_sigma > 0): with one "
                             "key the KSK would put the sparse key at Q', a modulus no estimate covers (design_ks 7.5)")

    def check_raised(self) -> None:
        """R4-1: Q' must be in the table and pass AmortizedScheme::set_ks_modulus (prime, = 1 mod 2n,
        q < Q' <= 2^30); the table guarantees the prime."""
        tab = ks_table()
        if self.ks_qbits not in tab.mod:
            raise InputError(f"ks_qbits = {self.ks_qbits} is not in the Q' table of {tab.path} "
                             f"(b = {min(tab.mod)}..{max(tab.mod)})")
        Qk = tab.mod[self.ks_qbits]
        if not self.q < Qk <= 1 << 30:
            raise InputError(f"Q' = {Qk:,} (ks_qbits = {self.ks_qbits}) must lie in (q, 2^30] = ({self.q:,}, 2^30] "
                             "(AmortizedScheme::set_ks_modulus)")
        if Qk % (2 * self.n) != 1:
            raise InputError(f"Q' = {Qk:,} is not = 1 mod 2n = {2 * self.n}: no n-point NTT "
                             "(AmortizedScheme::set_ks_modulus)")


@dataclass(frozen=True)
class AccCandidate:
    """An accumulator candidate: P1 (doc table 候選的組合) or R4-4 4b (P4B_CANDIDATES)."""

    s2: float
    sampler: str
    Q: int
    widths: tuple[int, ...]
    beta_doc: float | None  # beta from the doc (Python port of the DvW estimator), not computed here; None: never estimated


P1_CANDIDATES = (
    AccCandidate(0.5, "ternary (current)", 925_697, (4, 4, 4, 4, 4), 335.3),
    AccCandidate(2.0, "uniform {-2..2}", 5_308_417, (6, 6, 6, 5), 335.1),
    AccCandidate(4.0, "uniform {-3..3}", 11_778_049, (6, 6, 6, 6), 335.6),
    AccCandidate(8.0, "centered binomial, 16 pairs", 25_417_729, (7, 6, 6, 6), 335.1),
)

# R4-4 (4b; design_presets 3.2, 3.4; plan C1): noise CBD(2 s2), allowed when s2 <= Var(f_Q) = 2p^2 (msg_bits >= 2 / 2 /
# 3 / 3). Q extrapolated from the DvW fit (instance S5), NOT estimated: the largest prime = 1 mod 2048 below the fit
# boundary dvw_log2Q(s2), except VAR64, the largest below 2^27.599 (21 Q < 2^32, plan C1; the fit prime 209,651,713 is
# above it). VAR128 is experimental: its Q is the fit prime, outside the decision rule "the largest passing candidate
# <= 2^27.6" (plan C1), whose s2 = 128 candidate would be 201,564,161. Kept apart from P1_CANDIDATES (tables unchanged);
# include/Param.h ACC_PARAM_VAR16..VAR128 hold the same values (selftest).
P4B_CANDIDATES = (
    AccCandidate(16.0, "centered binomial, 32 pairs", 52_746_241, (7, 7, 6, 6), None),
    AccCandidate(32.0, "centered binomial, 64 pairs", 106_524_673, (7, 7, 7, 6), None),
    AccCandidate(64.0, "centered binomial, 128 pairs", 203_274_241, (7, 7, 7, 7), None),     # < 2^27.6 (C1)
    AccCandidate(128.0, "centered binomial, 256 pairs (experimental)", 403_150_849, (8, 7, 7, 7), None),
)

Q_PAPER = 925_697
ACC_BASE_PAPER = 16

PAPER_BASE = {   # include/Param.h, CONFIG_AMORTIZED_<n>
    1024: dict(q=796_673, h=78, l_pos=6, Bq=2, drop_q=5, aut_base=4),
    2048: dict(q=946_177, h=46, l_pos=7, Bq=4, drop_q=6, aut_base=8),
    4096: dict(q=1_892_353, h=32, l_pos=9, Bq=4, drop_q=5, aut_base=16),
    8192: dict(q=5_767_169, h=26, l_pos=10, Bq=16, drop_q=7, aut_base=16),
}

PAPER_DATA = {   # 【論文】 numbers quoted by the doc (measured or published)
    1024: dict(pfail_meas=-69.8),
    2048: dict(ms=3.41, gp25_ms=2.53, pfail_pred=-64.2, pfail_meas=-76.8, bsk_mb=14.51, ksk_mb=112.52),
    4096: dict(ms=3.01, gp25_ms=2.36, pfail_pred=-64.4, pfail_meas=-110.5, bsk_mb=12.62, ksk_mb=256.59),
    8192: dict(ms=2.68, gp25_ms=2.29, pfail_pred=-64.5, pfail_meas=-103.7, bsk_mb=11.28, ksk_mb=256.30),
}

# "Short KS" for s2 = 8 (doc P1 結果: l_q 7->5, 8->5, 4->3): (B_q, drop_q) per n.
SHORT_KS = {2048: (8, 5), 4096: (8, 6), 8192: (32, 8)}


def acc_candidate(s2: float) -> AccCandidate:
    """The accumulator candidate with noise variance s2: P1 first, then the R4-4 4b candidates."""
    for c in P1_CANDIDATES + P4B_CANDIDATES:
        if c.s2 == s2:
            return c
    raise ValueError(f"no accumulator candidate with s2 = {s2:g} (P1: {', '.join(f'{c.s2:g}' for c in P1_CANDIDATES)}; "
                     f"R4-4 4b: {', '.join(f'{c.s2:g}' for c in P4B_CANDIDATES)})")


def msg_bits_for_noise(s2: float) -> int | None:
    """R4-4 (design_presets 3.1): the smallest message bits k >= 1 whose key f_Q = 1 + 2p f' (p = 2^k) is at least as
    wide as noise of variance s2, i.e. 2 4^k >= s2 (None for a non-finite s2)."""
    if not math.isfinite(s2):
        return None
    k = 1
    while 2 * 4 ** k < s2:
        k += 1
    return k


@lru_cache(maxsize=None)
def acc_fit() -> tuple[float, float]:
    """R4-4 (design_presets 3.2): (A, B) of the least-squares fit (ln Q)^2 = A + B ln s2 over the four P1 presets,
    whose Q sit at the DvW boundary beta = 335 (N = 1024; the doc's Python port).  Computed here, never the design's
    rounded 214.23 / 36.77 (they move three fit primes)."""
    xs = [math.log(c.s2) for c in P1_CANDIDATES]
    ys = [math.log(c.Q) ** 2 for c in P1_CANDIDATES]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    B = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return my - B * mx, B


def dvw_log2Q(s2: float) -> float:
    """log2 Q of the fit's DvW boundary at noise variance s2: sqrt(A + B ln s2) / ln 2 (above s2 = 8 an
    extrapolation [Inf], not an estimate)."""
    A, B = acc_fit()
    return math.sqrt(A + B * math.log(s2)) / math.log(2)


def dvw_log2Q_linear(s2: float) -> float:
    """The second extrapolation form of design_presets 3.2: log2 Q linear in log2 s2 through the last two P1 presets
    (VAR4, VAR8: +1.1097 bit per doubling); it gives more than the fit above s2 = 8, and the design takes the fit."""
    (s_a, Q_a), (s_b, Q_b) = ((c.s2, c.Q) for c in P1_CANDIDATES[-2:])
    slope = (math.log2(Q_b) - math.log2(Q_a)) / (math.log2(s_b) - math.log2(s_a))
    return math.log2(Q_b) + slope * math.log2(s2 / s_b)


def prime_below(x_bits: float, m: int = 2 * N_ACC) -> int:
    """The largest prime = 1 (mod m) below 2^x_bits (design_presets' model4.py)."""
    c = int(2 ** x_bits)
    c = (c - 1) // m * m + 1
    while c > m:
        if is_prime(c):
            return c
        c -= m
    raise ValueError(f"no prime = 1 mod {m} below 2^{x_bits:g}")


def paper_params(n: int) -> Params:
    """Paper parameter set (Param.h): Q = 925,697, gadget 16 (5 digits), s2 = 0.5."""
    c = PAPER_BASE[n]
    return Params(name=f"paper-{n}", n=n, q=c["q"], h=c["h"], l_pos=c["l_pos"], Q=Q_PAPER, s2=0.5,
                  acc_widths=uniform_widths(Q_PAPER, ACC_BASE_PAPER),
                  aut_widths=uniform_widths(Q_PAPER, c["aut_base"]), Bq=c["Bq"], drop_q=c["drop_q"])


def p1_params(n: int, s2: float, *, L: int | None = None, widths=None, aut_widths=None,
              short_ks: bool = False) -> Params:
    """Paper base parameters with the P1 accumulator candidate of variance s2.
    Accumulator widths: the doc's (default), balanced over L digits, or explicit.
    Automorphism widths default to the accumulator widths.  short_ks applies SHORT_KS[n]."""
    c = acc_candidate(s2)
    w = tuple(widths) if widths else (balanced_widths(c.Q, L) if L else c.widths)
    p = replace(paper_params(n), name=f"p1-s2={s2:g}-{n}", Q=c.Q, s2=c.s2, acc_widths=w,
                aut_widths=tuple(aut_widths) if aut_widths else w)
    if short_ks:
        B, drop = SHORT_KS[n]
        p = replace(p, name=p.name + "-shortks", Bq=B, drop_q=drop)
    return p


# ---------------------------------------------------------------------------
# Noise model
# ---------------------------------------------------------------------------

MODELS = ("paper", "corrected", "p2")


@dataclass(frozen=True)
class Noise:
    """Every term of the output-noise budget (appendix formula)."""

    model: str
    q: int
    scale: float          # (q/Q)^2
    E_acc0: float         # 4 N v  (P3-C: p^2 N v)
    dE_ep: float          # N s2 sum_j gamma2(w_j)
    n_ep: int             # number of dE_ep terms
    E_ksaut: float        # N s2 sum_j gamma2(w_aut_j)
    n_aut: int            # number of E_ksaut terms
    E_ms: float           # 1 + 16 N v  (P3-C: 1 + 4p^2 N v)
    E_ks_gadget: float    # n N l_q gamma2(log2 B_q) sigma^2
    E_ks_round: float     # N 4^drop/12 * 16 v  (P3-C: * 4p^2 v)
    p: int = 2            # P3-C message modulus
    E_round: float = 0.0  # P3-C: rounding of the input phase to Z_2N, (q/2N)^2 h/12
    V_2k: float = 0.0     # P3-A: noise of the F -> f_s switch of the bootstrap input
    # R4-1: external key switch at q_ks = Q' (0: at q). E_ms, E_ks_gadget and E_ks_round above are then
    # the raised terms (true rounding variances, all at the scale of q): E_ms = E_ms1 + E_ms2,
    # E_ks_gadget = (q/Q')^2 n N l' gamma2(w') sigma^2, E_ks_round = (q/Q')^2 N 4^drop'/12 fv
    q_ks: int = 0
    ks_scale: float = 0.0  # (q/Q')^2
    E_ms1: float = 0.0     # (q/Q')^2 (1 + N fv)/12: Q -> Q' rounding times f_Q
    E_ms2: float = 0.0     # n v_F/12: Q' -> q rounding times F
    # R4-3 (P2 schedule): h * sum over the layers of (digit + dropped) noise, and its dropped parts (layer_terms);
    # n_ep is 0 then and n_aut is 1 iff the schedule ends with a 1-bit tail. 0.0 without a schedule
    E_layers: float = 0.0
    E_dropped: float = 0.0

    @property
    def bracket(self) -> float:
        if self.E_layers:   # R4-3: the order of include/NoiseModel.h's budget(): E_ACC0 + E_layers + [tail] E_ksaut
            return self.E_acc0 + self.E_layers + self.n_aut * self.E_ksaut
        return self.E_acc0 + self.n_ep * self.dE_ep + self.n_aut * self.E_ksaut

    @property
    def E_br(self) -> float:
        return self.scale * self.bracket

    @property
    def E_ks(self) -> float:
        return self.E_ks_gadget + self.E_ks_round

    @property
    def E_out(self) -> float:
        return self.E_br + self.E_ms + self.E_ks

    @property
    def sigma(self) -> float:
        return math.sqrt(self.E_out)

    @property
    def log2_pfail(self) -> float:
        """NAND; with two keys the switch noise enters as E_out + V_2k/4 (the paper's formula
        bounds the sum of the two inputs by 4 E_out)."""
        return log2_pfail(self.q, self.E_out + self.V_2k / 4)

    def log2_pfail_lut(self, kappa: float = 1.0) -> float:
        """P3-C: an output read by the next bootstrap alone (kappa = 1) or in a sum of kappa
        outputs fails when the input error leaves half a box:
        erfc(q/(4p) / sqrt(2 (kappa E_out + E_round + V_2k)))."""
        return log2_erfc(self.q / (4 * self.p) / math.sqrt(2.0 * (kappa * self.E_out + self.E_round + self.V_2k)))


def ep_terms(model: str, h: int, l_pos: int, *, odd_ksaut: bool = False,
             k0_derived: bool = False) -> tuple[int, int]:
    """(# dE_ep terms, # E_ksaut terms) inside the bracket.

    paper     : h(l_pos+1), h l_pos
    corrected : h(l_pos+1), 1
    p2        : h(4a+b), 0   [+1 E_ksaut if odd_ksaut and b = 1; 6 instead of 4 per 2-bit
                layer if k0_derived, i.e. K_0 not stored: <g^-1(c), K_0> = c - P_1 - P_2 - P_3 at use]
    """
    bits = l_pos + 1
    if model == "paper":
        return h * bits, h * l_pos
    if model == "corrected":
        return h * bits, 1
    if model == "p2":
        a, b = divmod(bits, 2)
        return h * ((6 if k0_derived else 4) * a + b), (1 if (b and odd_ksaut) else 0)
    raise ValueError(f"unknown model {model!r}")


def E_ks_terms(n: int, N: int, l_q: int, Bq: int, drop: int, sigma2: float, v: float,
               p_msg: int = 2) -> tuple[float, float]:
    """External key switch: (gadget part n N l_q gamma2 sigma^2, rounding part N 4^drop/12 16 v);
    with messages in Z_p the rounding part multiplies Var(2p f'_i) = 4p^2 v instead of 16 v."""
    return n * N * l_q * gamma2(log2_pow2(Bq)) * sigma2, N * (4 ** drop / 12) * 4 * p_msg * p_msg * v


def raised_terms(p: Params) -> dict:
    """R4-1 (design_ks 3.1 with the /12 of critique F8; same arithmetic as include/NoiseModel.h):
    the accumulators are switched Q -> Q' instead of Q -> q, the key switch runs at Q' with the
    gadget (B_q, drop_q) at Q', and the n-ring result is switched Q' -> q:
        E_ms = (q/Q')^2 (1 + N fv)/12 + n v_F/12
        E_ks = (q/Q')^2 [n N l' gamma2(log2 B') sigma^2 + N 4^drop'/12 fv]."""
    fv = 4 * p.p_msg * p.p_msg * p.v
    Qk = p.ks_mod
    s = (p.q / Qk) ** 2
    ms1, ms2 = s * (1 + p.N * fv) / 12, p.n * p.v_F / 12
    return dict(q_ks=Qk, ks_scale=s, E_ms1=ms1, E_ms2=ms2, E_ms=ms1 + ms2,
                E_ks_gadget=s * (p.n * p.N * p.l_q * gamma2(log2_pow2(p.Bq)) * p.sigma2),
                E_ks_round=s * (p.N * (4 ** p.drop_q / 12) * fv))


def noise(p: Params, model: str = "corrected", *, odd_ksaut: bool = False,
          k0_derived: bool = False) -> Noise:
    """Output-noise budget of p under the paper / corrected (P0-C) / P2 model; with ks_qbits set,
    E_ms and E_ks are the raised-mode terms of raised_terms() (R4-1).  R4-3: with a P2 schedule (p.schedule) the P2
    model is the per-layer bracket of include/NoiseModel.h: n_ep = 0, E_layers = h sum_m (digit_m + dropped_m)
    (layer_terms), and E_ksaut once iff the schedule ends with a 1-bit tail (the C++ rule: odd_ksaut is ignored);
    the paper and corrected models ignore the schedule."""
    n_ep, n_aut = ep_terms(model, p.h, p.l_pos, odd_ksaut=odd_ksaut, k0_derived=k0_derived)
    fv = 4 * p.p_msg * p.p_msg * p.v          # Var(2p f'_i): 16 v for the binary scheme
    if p.ks_qbits:
        ks = raised_terms(p)
    else:   # the default keeps the paper's E_ms = 1 + N fv (12 times the rounding variance)
        ks_g, ks_r = E_ks_terms(p.n, p.N, p.l_q, p.Bq, p.drop_q, p.sigma2, p.v, p.p_msg)
        ks = dict(E_ms=1 + p.N * fv, E_ks_gadget=ks_g, E_ks_round=ks_r)
    if model == "p2" and p.schedule is not None:
        terms = layer_terms(p, k0_derived)
        n_ep, n_aut = 0, int(schedule_has_tail(p.schedule))
        ks |= dict(E_layers=p.h * sum(t["digit"] + t["dropped"] for t in terms),
                   E_dropped=p.h * sum(t["dropped"] for t in terms))
    return Noise(model=model, q=p.q, scale=(p.q / p.Q) ** 2, E_acc0=p.N * fv / 4,
                 dE_ep=p.N * p.s2 * sum(map(gamma2, p.acc_widths)), n_ep=n_ep,
                 E_ksaut=p.N * p.s2 * sum(map(gamma2, p.aut_widths)), n_aut=n_aut,
                 p=p.p_msg, E_round=(p.q / (2 * p.N)) ** 2 * p.h / 12,
                 V_2k=two_key_variance(p.n, p.q, p.tk_sigma), **ks)


@lru_cache(maxsize=None)
def naf_weight_mean(q: int) -> float:
    """P3-A: mean NAF weight sum_l d_l^2 of a uniform x mod q, centred (weight(x) = popcount(x ^ 3x))."""
    return 2 * sum((x ^ (3 * x)).bit_count() for x in range(1, q // 2 + 1)) / q


def two_key_variance(n: int, q: int, sigma_e: float) -> float:
    """P3-A: V_2k = n W (sigma_e^2 + 1/12) with W the mean NAF weight (base-2 switch; 0 without two keys).  R4 final
    (V5): the switching key's errors are llround(N(0, sigma_e^2)) (src/NTRU.cpp gen_two_key_ksk), whose variance is
    sigma_e^2 + 1/12 (Var(round N(0, 1)) = 1.0833); the same arithmetic as include/NoiseModel.h two_key_variance."""
    return n * naf_weight_mean(q) * (sigma_e * sigma_e + 1.0 / 12.0) if sigma_e > 0 else 0.0


def two_key_sigma_floor(q: int, qsigma_bits: int) -> float:
    """R4-4 (4c, design_presets 4.2): the floor sigma_min = max(1, q / 2^b) of sigma_e (CMake TWO_KEY_QSIGMA_BITS=b;
    b = 0, unset: 1, the floor every two-key build keeps)."""
    return max(1.0, q / 2 ** qsigma_bits) if qsigma_bits else 1.0


def two_key_sigma_for(p: Params, model: str, target: float, lut: bool = False, kappa: float = 1.0, **kw) -> float:
    """P3-A: the largest sigma_e with p_fail <= 2^target (0 if the one-key scheme misses it).  R4-4: with lut the
    next bootstrap reads sums of kappa outputs (LUT_KAPPA); the NAND formula has no kappa.  The bisection runs on
    sigma_e through noise() (V_2k = two_key_variance), so it needs no inversion: it gives the sigma_e of
    include/NoiseModel.h two_key_sigma_for, which bisects on V and returns sqrt(max(0, V/(n W) - 1/12)) (R4 final, V5;
    0 when even the smallest sigma_e > 0, V = n W/12, misses the target)."""
    def lp(sig):
        r = noise(replace(p, tk_sigma=sig), model, **kw)
        return r.log2_pfail_lut(kappa) if lut else r.log2_pfail
    if lp(0.0) > target:
        return 0.0
    lo, hi = 0.0, 1.0
    while lp(hi) <= target:
        hi *= 2
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if lp(mid) <= target else (lo, mid)
    return lo


# ---------------------------------------------------------------------------
# Counts, key sizes and cost model
# ---------------------------------------------------------------------------

SCHEMES = ("legacy", "p0a", "p2")


def ext_products_per_msg(p: Params) -> int:
    """External products per message in the main loop: h (l_pos + 1)."""
    return p.h * p.bits


def transforms_per_msg(p: Params, scheme: str) -> int:
    """Main-loop N-point transforms per message:
    legacy h(l_pos+1)(L_Q+1), after P0-A h(l_pos+1)L_Q, P2 h(a+b)L_Q."""
    if scheme == "legacy":
        return p.h * p.bits * (p.L_Q + 1)
    if scheme == "p0a":
        return p.h * p.bits * p.L_Q
    if scheme == "p2":
        if p.schedule is not None:        # R4-3: h sum_m L_m (L transforms per source and layer, exact or not)
            return p.h * sum(s.L for s in p.schedule)
        a, b = p.layers
        return p.h * (a + b) * p.L_Q
    raise ValueError(scheme)


def macs_per_msg(p: Params, scheme: str, k0_derived: bool = False) -> int:
    """Length-N pointwise multiply-accumulates per message.  legacy/P0-A: h(l_pos+1)L_Q.
    P2: 4 one-hot keys x L_Q digits per 2-bit layer, L_Q per 1-bit layer, i.e.
    h(4 L_Q a + L_Q b), which is the doc's h(16a + L_Q b) at L_Q = 4; with K_0 derived at use
    (P2_DERIVE_K0) 3 keys per 2-bit layer.  Like the doc's formula, this leaves out the monomial
    products of the first layer and the merged-key products of wrapped candidates (the C++
    profile counts them: e.g. 3,128 instead of 2,944 at n=2048, VAR8).
    R4-3, with a P2 schedule: the C++ profile's convention instead, h sum_m (K'_m R_m + K in layer 0) with K' = K - 1
    for a derived K_0 and R_m rows per key (the tail: R); only the layer-0 wrap extras h 2 R_0 / n are left out
    (mac_wrap_extra).  For today's layout the two conventions differ by exactly 4 h (spec S4 3.K)."""
    if scheme in ("legacy", "p0a"):
        return p.h * p.bits * p.L_Q
    if scheme == "p2":
        if p.schedule is not None:
            check_schedule_k0(p.schedule, k0_derived)
            return p.h * sum(layer_macs(s, m == 0, k0_derived) for m, s in enumerate(p.schedule))
        a, b = p.layers
        return p.h * ((3 if k0_derived else 4) * p.L_Q * a + p.L_Q * b)
    raise ValueError(scheme)


def encv_per_coeff(p: Params, scheme: str, k0_derived: bool = False) -> int:
    """EncV ciphertexts per nonzero key coefficient.  legacy/P0-A: l_pos+1.  P2: first layer
    4 one-hot + 2 automorphism-merged, each further 2-bit layer 4 + 3, an odd 1-bit layer 1;
    one fewer per 2-bit layer with K_0 derived at use (P2_DERIVE_K0).  R4-3, with a P2 schedule: the sum of the
    layers' EncV (layer_encv: first K + K - 2, middle K + K - 1, tail 1; one fewer for a derived K_0)."""
    if scheme in ("legacy", "p0a"):
        return p.bits
    if p.schedule is not None:
        check_schedule_k0(p.schedule, k0_derived)
        return sum(layer_encv(s, m == 0, k0_derived) for m, s in enumerate(p.schedule))
    a, b = p.layers
    if k0_derived:
        return (5 + 6 * (a - 1) if a else 0) + b
    return (6 + 7 * (a - 1) if a else 0) + b


def bsk_bytes(p: Params, scheme: str, k0_derived: bool = False, word_bytes: int = 8, *, blocks: str = "current") -> int:
    """BSK size: h * EncV * L_Q * N words (no container overhead).

    word_bytes is the word size of the P2 one-hot and automorphism-merged keys: 8 for Poly rows (the hexl back
    end; also the parameter-derived size the C++ report prints as BITID size.bsk_bytes under every back end),
    4 for the 32-bit key panels of the R4-2b kernels (kern::KeyPanel, every value < Q < 2^32).  The P0-path keys
    (legacy, p0a: bsk_sgn / bsk_pos) and the keys of an odd last 1-bit layer (p2_last) stay 8-byte Poly rows
    under every back end (spec R4-2b A5), so word_bytes changes only the 2-bit layers' share.
    R4-3, with a P2 schedule: h N sum_m EncV_m R_m words (R_m rows per EncV of layer m's gadget); word_bytes = 4
    applies to the one-hot layers that run blocked (layer_blocked: since R4-3b every one-hot layer, the back end's
    bounds not consulted, as for today's layout; S4a's rule: exact K = 4 layers with L <= L_Q), the tail stays
    8-byte rows."""
    if scheme not in SCHEMES:
        raise ValueError(scheme)
    if word_bytes not in (4, 8):
        raise ValueError(f"word_bytes must be 8 (Poly rows) or 4 (32-bit key panels), not {word_bytes}")
    if scheme == "p2" and p.schedule is not None:
        check_schedule_k0(p.schedule, k0_derived)
        words = 0
        for m, s in enumerate(p.schedule):
            wb = word_bytes if (word_bytes == 4 and s.k >= 2 and layer_blocked(p, m, blocks)) else 8
            words += layer_encv(s, m == 0, k0_derived) * s.rows * wb
        return p.h * p.N * words
    encv = encv_per_coeff(p, scheme, k0_derived)
    if word_bytes == 8 or scheme != "p2":
        return p.h * encv * p.L_Q * p.N * 8
    b = p.layers[1]                       # p2_last: one EncV per key coefficient, 8-byte rows
    return p.h * p.L_Q * p.N * ((encv - b) * word_bytes + b * 8)


def ksk_aut_bytes(p: Params) -> int:
    return p.L_aut * p.N * 8


def ksk_bytes(p: Params, word_bytes: int = 4) -> int:
    """External KSK: N * l_q polynomials of R_q, n words each; 4-byte words since P3-B (the
    paper's sizes, compared in `tables`, are 8-byte words)."""
    return p.N * p.l_q * p.n * word_bytes


def ntt_cost(k: int) -> float:
    """C_k = k log2 k."""
    return k * math.log2(k)


def cost_terms(p: Params, scheme: str = "p0a", *, odd_ksaut: bool = False) -> dict[str, float]:
    """Post-P0-A cost model per bootstrap (appendix), split into its terms:
        Cost = [h n (l_pos+1) L_Q + n + h (2^l_pos - 1) L_aut] C_N + (N l_q + 1) C_n.
    P2 replaces (l_pos+1) by the number of layers a+b and drops the automorphism term; with
    odd_ksaut an odd last 1-bit layer keeps its h 2^(l_pos-1) wrap-arounds through ksk_aut.
    R4-3, with a P2 schedule: main = h n sum_m L_m, and the tail's wrap-arounds are always counted (the C++ rule)."""
    CN, Cn = ntt_cost(p.N), ntt_cost(p.n)
    if scheme == "p0a":
        main, aut = p.h * p.n * p.bits * p.L_Q, p.h * (2 ** p.l_pos - 1) * p.L_aut
    elif scheme == "p2" and p.schedule is not None:
        main = p.h * p.n * sum(s.L for s in p.schedule)
        aut = p.h * 2 ** (p.l_pos - 1) * p.L_aut if schedule_has_tail(p.schedule) else 0
    elif scheme == "p2":
        a, b = p.layers
        main = p.h * p.n * (a + b) * p.L_Q
        aut = p.h * 2 ** (p.l_pos - 1) * p.L_aut if (b and odd_ksaut) else 0
    else:
        raise ValueError(f"the cost model is defined after P0-A ('p0a') and for 'p2', not {scheme!r}")
    return {"main loop": main * CN, "final INTT (n)": p.n * CN, "automorphism KS": aut * CN,
            "external KS": (p.N * p.l_q + 1) * Cn}


def cost_per_msg(p: Params, scheme: str = "p0a", **kw) -> float:
    """Cost per message in units of one N-point transform C_N."""
    return sum(cost_terms(p, scheme, **kw).values()) / p.n / ntt_cost(p.N)


# ---------------------------------------------------------------------------
# R4-2b: the kernels' MAC plan and the segment cost model (design_kernels 7, 12; design_stacka 4.4)
# ---------------------------------------------------------------------------

KERNEL_LAYOUTS = ("hexl", "panel32")             # eval --kernels: the P2 keys as 8-byte Poly rows / 32-bit panels
BACKENDS = ("hexl", "scalar", "avx512", "ifma")  # resolved kernel back ends (include/kernels/Kernels.h)
LAYER_TYPES = ("first", "middle", "odd", "aut")  # P2 layer types of the MAC plan (mac_plan)
MAC_PATHS = ("IFMA52", "U32", "SCALAR", "HELPER")   # the block sets' MAC arithmetics; HELPER: the reference body
FWD_MODES = ("RAW", "TWO_Q", "CANON")            # forward output modes of a decomposition, laziest first
ENGINE_RAW_BOUND = 21                            # the NTT engines' RAW forward output is below 21 Q (Bounds.h)
# the MAC arithmetics of a back end in the plan's order, with the input bound (bits) of their reduction:
# Split52 63, DoubleMullo and the scalar reduction 62 (include/kernels/Bounds.h, abi.h BlockSet::sum_bits)
_BACKEND_MACS = {"ifma": (("IFMA52", 63), ("U32", 63)), "avx512": (("U32", 62),), "scalar": (("SCALAR", 62),)}
_BACKEND_NTT_BETA = {"ifma": 52, "avx512": 32}   # quotient width of the back end's NTT engine (scalar: HEXL's NTT)
_BACKEND_NTT_ENGINE = {"ifma": "IFMA52", "avx512": "U32"}   # the engine's name (C++ kern::NttEngine)


def block_bounds_ok(arith: str, Q: int, kind: str, D: int, A: int = 1, *, K: int = 4, derived: bool = False,
                    extra: int = 0, sum_bits: int = 63, seams: bool = True, exact: bool = True) -> bool:
    """Every bound one block of the R4-2b MAC assumes, as kern::block_verdicts (include/kernels/Bounds.h; exact
    integers).  Operand rows: row 0 the source (canonical), D - 1 digit rows below A Q (A = 1 CANON, 2 TWO_Q,
    21 the engines' RAW, 4 HEXL's RAW); keys canonical.
      products  IFMA52: A Q^2 < 2^52;  U32 and SCALAR: A Q <= 2^32 (both operands below 2^32)
      sums      below 2^sum_bits, with src = (Q-1)^2 + (D-1)(A Q - 1)(Q-1), one source's D products:
                scatter K src; derived K_0: Q - 1 + KC + (K-1) src with KC = (K-1) D A Q^2 < 2^62 (a multiple
                of Q at or above (K-1) src); split (layer 0): src and K (Q-1)^2; single: src, plus Q - 1 with
                an addend (extra = 1) or (Q-1)^2 with an extra product (extra = 2)
      seams     a scatter or split output below 2^62 (p2_fixup adds head and tail with LazyReducer).
    R4-3 (spec S4 3.K, 3.N): exact = False is the all-digit form of an approximate gadget's shape: every one of the
    D operand rows is a digit row below A Q, src = D (A Q - 1)(Q - 1); a derived K_0 is refused (False)."""
    if arith == "IFMA52":
        if not A * Q * Q < 1 << 52:
            return False
    elif arith in ("U32", "SCALAR"):
        if not A * Q <= 1 << 32:
            return False
    else:
        raise ValueError(f"unknown MAC arithmetic {arith!r}")
    if not exact:
        if derived:
            return False
        src = D * (A * Q - 1) * (Q - 1)
    else:
        src = (Q - 1) ** 2 + (D - 1) * (A * Q - 1) * (Q - 1)
    if kind == "scatter":
        if derived:
            kc = (K - 1) * D * A * Q * Q
            if not (kc < 1 << 62 and kc >= (K - 1) * src):
                return False
            out = Q - 1 + kc + (K - 1) * src
        else:
            out = K * src
        sums = (out,)
    elif kind == "split":
        out = K * (Q - 1) ** 2
        sums = (src, out)
    elif kind == "single":
        out = src + (Q - 1 if extra == 1 else (Q - 1) ** 2 if extra == 2 else 0)
        sums = (out,)
    else:
        raise ValueError(f"unknown block kind {kind!r}")
    if any(s >= 1 << sum_bits for s in sums):
        return False
    return not (seams and kind != "single" and out >= 1 << 62)


def ntt_engine(Q: int, backend: str) -> str | None:
    """The NTT engine the back end runs at Q: IFMA52 (ifma) or U32 (avx512) where 21 Q < 2^beta (beta = 52 / 32);
    None where HEXL's NTT runs: under hexl and scalar, and where an engine back end's engine is refused at Q (C++
    kern::Plan::ntt_note "... engine refused at Q = ...: HEXL's NTT runs")."""
    beta = _BACKEND_NTT_BETA.get(backend)
    return _BACKEND_NTT_ENGINE[backend] if beta and ENGINE_RAW_BOUND * Q < 1 << beta else None


def fwd_modes(Q: int, backend: str) -> tuple[tuple[str, int], ...]:
    """Forward output modes the back end's decomposition gives at Q, laziest first, with the digit rows' bound
    A in units of Q.  An NTT engine (ifma: IFMA52, avx512: U32; it needs 21 Q < 2^beta, beta = 52 / 32) gives
    RAW (21), TWO_Q (2) and CANON (1); HEXL's NTT (scalar, or an engine refused at Q) gives RAW = its output
    factor 4, and CANON."""
    if ntt_engine(Q, backend):
        return (("RAW", ENGINE_RAW_BOUND), ("TWO_Q", 2), ("CANON", 1))
    return (("RAW", 4), ("CANON", 1))


def mac_plan(p: Params, backend: str = "ifma", *, k0_derived: bool = False) -> dict[str, tuple[str, str]]:
    """(MAC path, forward output mode) per P2 layer type, chosen as the R4-2b plan does (kern::plan_mac; spec
    B1, B2): the first (block set, forward mode) whose every bound holds (block_bounds_ok), block sets in the
    back end's order (ifma: IFMA52, then U32, both with Split52; avx512: U32 with DoubleMullo; scalar: SCALAR)
    and modes from the laziest (fwd_modes).  HELPER (the reference body, canonical digit rows) when none holds,
    and for every layer type under hexl.  The layer types and their blocks:
        first   layer 0: split block, K = 4, D = L_Q
        middle  the 2-bit layers m >= 1: scatter block, K = 4, D = L_Q, K_0 stored or derived
        odd     an odd last 1-bit layer: single block with an addend
        aut     its ksk_aut steps: single block without an extra term
    Single blocks are checked at the longest gadget, D = max(L_Q, L_aut); the 2-bit layers with their seams
    (any of them may run split pieces).  NttTables::aut_is_reversal is assumed (the [ntt] test checks it)."""
    if backend == "hexl":
        return {t: ("HELPER", "CANON") for t in LAYER_TYPES}
    if backend not in _BACKEND_MACS:
        raise ValueError(f"unknown kernel back end {backend!r} (one of {', '.join(BACKENDS)})")
    Ds = max(p.L_Q, p.L_aut)
    shapes = {"first": dict(kind="split", D=p.L_Q), "middle": dict(kind="scatter", D=p.L_Q, derived=k0_derived),
              "odd": dict(kind="single", D=Ds, extra=1), "aut": dict(kind="single", D=Ds, extra=0)}
    modes = fwd_modes(p.Q, backend)
    return {t: next(((arith, m) for arith, bits in _BACKEND_MACS[backend] for m, A in modes
                     if block_bounds_ok(arith, p.Q, A=A, sum_bits=bits, **shape)), ("HELPER", "CANON"))
            for t, shape in shapes.items()}


def plan_layer_types(p: Params) -> tuple[str, ...]:
    """The P2 layer types a configuration runs: first (a >= 1), middle (a >= 2), odd and aut (b = 1)."""
    a, b = p.layers
    return tuple(t for t, on in (("first", a >= 1), ("middle", a >= 2), ("odd", b), ("aut", b)) if on)


# Unit costs of the segment model, us per unit on the machine a set was measured on.  The keys are those of
# design_stacka 4.4, shared with Stack A (item 3), which extends cost_segments() to k = 3 / 4 layers:
#   c_tr    one N-point transform of the blind rotation (inverse or forward; L per source and layer)
#   c_mac   one length-N key-digit product of a 2-bit layer (one-hot or merged key row times one operand row,
#           its share of the reductions included)
#   c_dec   one gadget decomposition (per source and layer, and per ksk_aut step)
#   c_move  the moves of one source in a 2-bit layer (rotations, automorphism rows, monomial pairs, copies)
#   c_mono  one monomial product of layer 0 (K per source)
#   c_mac1  one key-digit product of a single-key step (the odd 1-bit layer and its ksk_aut steps)
#   c_move1 the moves of one source in the odd 1-bit layer (the difference acc_{j-rot} - acc_j)
#   c_fixed per message, by n: what runs outside the layers (the final inverse transforms, the modulus switch,
#           the conversion, untimed loops), without the external key switch's digits
#   c_ks    per message and external key-switch digit, by n
# c_tr may be given per forward mode of the layer type's digit rows (RAW, TWO_Q, CANON), c_mac / c_mono / c_mac1
# per MAC path (IFMA52, U32, SCALAR, HELPER), c_fixed and c_ks per n; mac_plan() under the set's back end picks
# the variant of each layer type.  R4 final (S5m-R1): c_tr's RAW / TWO_Q / CANON of an ifma or avx512 set price its
# NTT engine (IFMA52, U32); where the engine is refused at Q (21 Q >= 2^beta), HEXL's NTT runs (fwd_modes gives its
# RAW, output factor 4, and CANON under the same names) and is priced at c_tr's own entries "HEXL/RAW" and
# "HEXL/CANON" (_unit_tr); a set without them is refused there.  hexl and scalar sets run HEXL's NTT at every Q:
# their RAW / CANON price it.
UNIT_COST_KEYS = ("c_tr", "c_mac", "c_dec", "c_move", "c_mono", "c_mac1", "c_move1", "c_fixed", "c_ks")
# R4-3: c_mac may also be given per MAC path for the K = 8 one-hot layers ("<path>/K8"); a K = 8 layer of a set
# without its K8 variant is priced at the path's value (_unit_mac)
HEXL_TR_MODES = ("HEXL/RAW", "HEXL/CANON")       # c_tr of HEXL's NTT where an engine back end falls back to it
UNIT_COST_VARIANTS = {"c_tr": FWD_MODES + HEXL_TR_MODES, "c_mac": MAC_PATHS + tuple(f"{x}/K8" for x in MAC_PATHS),
                      "c_mono": MAC_PATHS, "c_mac1": MAC_PATHS}
UNIT_COST_BY_N = ("c_fixed", "c_ks")
COST_SEGMENTS = ("transforms", "MAC", "decomposition", "move", "fixed", "external KS")

# Round 1 (design_stacka 4.4 'hexl-vm', the values of its prototype; design_kernels 12) [M-prev]: the P2-VAR8
# profiles of round 1 on the dev VM, before the R4-5 64-byte alignment of the workspaces (pre-alignment: the
# aligned code runs about x1.15 faster on the VM).  Per unit at n = 2048: 8.317 us of transforms per layer step
# of L = 4 transforms, 5.079 us of MAC per layer step of 17 key-digit products (0.2988 us each; the monomial
# products at the same cost), 0.822 us decomposition, 0.309 us moves; the odd 1-bit layer 0.40 us per product
# and 1.25 us of moves per source (n = 8192); per n, the part outside the layers measured at that n's default
# external KS (l_q0 = 7 / 8 / 4 digits) with 2.0 / 2.0 / 3.5 us per digit: c_fixed below leaves those digits out
# (design_stacka's c_fixed(n) - l_q0 c_ks(n)), so that c_fixed + l_q c_ks = its c_fixed(n) + (l_q - l_q0) c_ks.
# These were the 'hexl-vm' preset until the R4-2b timing (the old values, kept with their source; the selftest
# checks cost_segments() against design_stacka 4.4's formula and round 1's measured total with them).  The old
# 'kernels-vm' was round 1 x factors of the ifma back end [Mod]: transforms CANON 0.97, TWO_Q 0.95, RAW 0.91 (in
# situ, R4-2a [M]); MAC of the 2-bit layers IFMA52 0.235, U32 0.305, single key and monomial products IFMA52 0.45,
# U32 0.51 (midpoints of design_kernels 9.1, hot micro-benchmark figures); moves 0.9 (design_stacka 4.4 [A]); HELPER,
# decomposition, c_move1, c_fixed, c_ks 1.0.
_ROUND1_VM = dict(c_tr=8.317 / 4, c_mac=0.2988, c_dec=0.822, c_move=0.309, c_mono=0.2988, c_mac1=0.40, c_move1=1.25,
                  c_fixed={2048: 88.457 - 7 * 2.0, 4096: 89.565 - 8 * 2.0, 8192: 102.014 - 4 * 3.5},
                  c_ks={2048: 2.0, 4096: 2.0, 8192: 3.5})
# The presets since the R4-2b timing [M] (docs/IMPROVEMENTS.md, R4-2 part b, "VM 計時 [M]"): the ENABLE_PROFILE build
# of the n=2048 parity row (VAR8 L5 + KS(4,8,4), code b5047b3, BENCH_ITERS=5), one binary, NTRU_KERNELS=hexl and
# auto alternated in 20 ABAB pairs (taskset -c 2 nice -n 10, dev VM, 2026-12-07); per count, each side's median:
#   c_tr = main-loop transforms / 920; c_dec, c_move = main-loop decomposition, moves / 184 source steps (main loop:
#     the profile's per-EP lines x 184 EPs per message); the main-loop MAC is 3680 c_mac + 184 c_mono, split by the
#     share f0 of layer 0 in it, which the in-process A/B measured per back end (24 rounds: hexl 0.322, ifma 0.359):
#     c_mac = (1 - f0) MAC / 2760, c_mono = (f0 MAC - 920 c_mac) / 184; c_fixed(2048) = total - main-loop segments
#     - 8 c_ks(2048).  Measured (us/msg): hexl transforms 1601.4, MAC 1015.0, decomposition 167.0, moves 59.9,
#     outside the layers 95.9; ifma 1528.7, 261.4, 163.9, 55.8, 93.6 (the selftest checks that the presets give them).
#   Not measured at that row [A]: c_mac1 and c_move1 (no odd layer at n = 2048) are round 1's x this step's c_mac /
#     c_move over round 1's (0.835 / 1.053); c_fixed(4096 / 8192) round 1's x c_fixed(2048) over round 1's (1.073 hexl,
#     1.042 ifma); c_ks(n) round 1's [M-prev] (one l_q per run cannot separate it from c_fixed).
#   kernels-vm (backend ifma: the IFMA52 engine; at VAR8 IFMA52 blocks and TWO_Q digit rows for every layer type):
#     c_tr[TWO_Q], c_mac / c_mono[IFMA52], c_dec, c_move, c_fixed from the auto side; c_tr[CANON] and c_tr[RAW] =
#     c_tr[TWO_Q] x the R4-2a in-situ ratios of one P2 layer step's transforms (CANON 0.9565, TWO_Q 0.941, RAW 0.907
#     of HEXL) [M, R4-2a]; U32 (the ifma back end's U32 + Split52 blocks at Q >= 2^26): c_mac / c_mono from the avx512
#     side of the same binary under HEXL_DISABLE_AVX512IFMA=1 (U32 + DoubleMullo blocks, 6 ABAB pairs; f0 0.342 from
#     its own in-process A/B; the R4-2b gate measured U32 + Split52 x0.401 and DoubleMullo x0.402 of the reference in
#     situ) [M]; single key: c_mac1 = hexl-vm's x the profile's hot "single + addend" bench line (IFMA52 0.475, U32 +
#     Split52 0.483; the scatter and split blocks' in-situ ratios were within 0-6 % of their hot ones that day) [M, hot
#     micro-benchmark]; HELPER (a layer type whose bounds fail runs the reference body) = hexl-vm's; c_move1 =
#     hexl-vm's [A].
#   R4-3b (spec S4 3.N, 6.3): kernels-vm's c_mac "IFMA52/K8" and "U32/K8", one key-digit product of a K = 8 one-hot
#     layer on its blocks (K slot 1, S = 8), from S4b's timing: the profile build of the n=2048 2^-100 point
#     (2/A5,3/A4,3/A5 + KS(4,8,4); layer 0 K = 4, layers 1-2 K = 8), 16 two-process ABAB pairs of one binary, hexl
#     against auto (IFMA52 + Split52 blocks) and against HEXL_DISABLE_AVX512IFMA=1 (the avx512 back end's U32 +
#     DoubleMullo blocks, the proxy the K = 4 U32 values came from), the same counts under every back end: the
#     medians of the pairs' MAC-segment ratios r = 0.22695 (IFMA52) and 0.32327 (U32) [M] (_R4_3B_MAC_RATIO).  Per key
#     coefficient the point's MAC is 72 c_mac + 4 c_mono on the reference body (hexl-vm's, = kernels-vm's HELPER)
#     and 16 c_mac + 4 c_mono (layer 0, priced at the set's K = 4 values [A]) + 56 c_mac["<path>/K8"] on the blocks,
#     so c_mac["<path>/K8"] = (r (72 x 0.2494 + 4 x 0.5291) - 16 c_mac - 4 c_mono) / 56: IFMA52 0.04929 (x0.198 of
#     the reference product; the S4b gate's in-situ harness had 0.218), U32 0.07319 (x0.293; the gate's U32 +
#     Split52 0.314).  They differ from the K = 4 values by -18.8 % and -16.7 %, more than 10 %, so the variants
#     stay (spec S4 6.3).  No K = 4 value and no label changed: schedule-free outputs stay byte-identical.
UNIT_COSTS = {
    "hexl-vm": dict(name="hexl-vm", backend="hexl",
                    label="dev VM, hexl back end: R4-2b ABAB profile of the n=2048 parity row (b5047b3, 20 pairs, "
                          "medians per count) [M]; c_mac1, c_move1, c_fixed(4096/8192) round 1 rescaled, c_ks "
                          "round 1 [A]",
                    c_tr=1.741, c_mac=0.2494, c_dec=0.9075, c_move=0.3255, c_mono=0.5291,
                    c_mac1=0.3338, c_move1=1.317, c_fixed={2048: 79.9, 4096: 78.95, 8192: 94.45},
                    c_ks={2048: 2.0, 4096: 2.0, 8192: 3.5}),
    "kernels-vm": dict(
        name="kernels-vm", backend="ifma",
        label="dev VM, ifma back end: R4-2b ABAB profile of the n=2048 parity row (b5047b3, 20 pairs, auto side, "
              "medians per count) [M]; c_tr CANON / RAW from the R4-2a in-situ ratios, U32 from the avx512 side "
              "(HEXL_DISABLE_AVX512IFMA=1), single key from the hot bench line, HELPER = hexl-vm's [M]; c_move1, "
              "c_fixed(4096/8192), c_ks as hexl-vm [A]",
        c_tr={"RAW": 1.602, "TWO_Q": 1.662, "CANON": 1.689},
        c_mac={"IFMA52": 0.06072, "U32": 0.08791, "HELPER": 0.2494, "IFMA52/K8": 0.04929, "U32/K8": 0.07319},
        c_dec=0.8905, c_move=0.3035,
        c_mono={"IFMA52": 0.206, "U32": 0.2459, "HELPER": 0.5291},
        c_mac1={"IFMA52": 0.1584, "U32": 0.1612, "HELPER": 0.3338},
        c_move1=1.317, c_fixed={2048: 77.61, 4096: 76.68, 8192: 91.74},
        c_ks={2048: 2.0, 4096: 2.0, 8192: 3.5}),
}
# The R4-2b timing's measured segments at the n=2048 parity row (medians of the 20 ABAB pairs, us per message; main loop
# = sign + cmux; outside = conversion, external KS stage and untimed), which the presets reproduce (selftest)
_R4_2B_PROFILE = {"hexl-vm": dict(transforms=1601.4, MAC=1015.0, decomposition=167.0, move=59.9, outside=95.9),
                  "kernels-vm": dict(transforms=1528.7, MAC=261.4, decomposition=163.9, move=55.8, outside=93.6)}
# The R4-3b timing's MAC-segment ratios (medians of 16 ABAB pairs of the profile build at the n=2048 2^-100 point, the
# blocks against hexl; spec S4 6.3), from which kernels-vm's "<path>/K8" values come (selftest)
_R4_3B_MAC_RATIO = {"IFMA52": 0.22695, "U32": 0.32327}
DEFAULT_COST_SETS = ("hexl-vm", "kernels-vm")


def unit_cost_set(spec) -> dict:
    """A checked unit-cost set: a preset name (UNIT_COSTS), a dict, or the path of a JSON file
    (eval --unit-costs FILE.json) holding one object, us per unit, e.g.
        {"name": "c8a-auto", "label": "c8a.xlarge, NTRU_KERNELS=auto, profile of <commit> [M]", "backend": "ifma",
         "c_tr": {"TWO_Q": 1.1, "CANON": 1.15}, "c_mac": {"IFMA52": 0.08}, "c_dec": 0.6, "c_move": 0.2,
         "c_mono": 0.1, "c_mac1": 0.15, "c_move1": 0.9, "c_fixed": {"2048": 50.0}, "c_ks": {"2048": 5.0}}
    Every key of UNIT_COST_KEYS is needed, unless "base" names a preset that supplies the missing ones.
    "backend" (hexl, scalar, avx512 or ifma; default hexl) is the kernel back end the costs were measured
    under: mac_plan() then picks the variant of c_tr / c_mac / c_mono / c_mac1 per layer type.  An avx512 or ifma
    set priced at a Q where its NTT engine is refused (21 Q >= 2^32 / 2^52) needs c_tr "HEXL/RAW" and "HEXL/CANON",
    the price of HEXL's NTT, which runs there (_unit_tr).  Keys starting with "_" are comments; "name" defaults
    to the file name, "label" to the file's path."""
    preset = isinstance(spec, str) and spec in UNIT_COSTS
    if isinstance(spec, dict):
        raw, origin = spec, str(spec.get("name", "unit costs"))
    elif preset:
        raw, origin = UNIT_COSTS[spec], spec
    else:
        try:
            with open(spec, encoding="utf-8") as f:
                raw = json.load(f)
        except OSError as e:
            raise InputError(f"unit costs {spec!r}: neither a preset ({', '.join(UNIT_COSTS)}) nor a readable JSON "
                             f"file ({e.strerror or e})") from None
        except ValueError as e:
            raise InputError(f"unit costs {spec}: invalid JSON ({e})") from None
        origin = str(spec)
    if not isinstance(raw, dict):
        raise InputError(f"unit costs {origin}: the JSON must hold one object")
    meta = ("name", "label", "backend", "base")
    unknown = [k for k in raw if k not in UNIT_COST_KEYS + meta and not str(k).startswith("_")]
    if unknown:
        raise InputError(f"unit costs {origin}: unknown key(s) {', '.join(map(repr, unknown))} (keys: "
                         f"{', '.join(UNIT_COST_KEYS + meta)}; keys starting with '_' are comments)")
    merged = {}
    if "base" in raw:
        if raw["base"] not in UNIT_COSTS:
            raise InputError(f"unit costs {origin}: base {raw['base']!r} is not a preset ({', '.join(UNIT_COSTS)})")
        merged.update(UNIT_COSTS[raw["base"]])
    for k, v in raw.items():
        if k == "base" or str(k).startswith("_"):
            continue
        if isinstance(v, dict) and isinstance(merged.get(k), dict):
            merged[k] = {**merged[k], **v}   # the base's variants or n, then this object's (n compared as numbers below)
        else:
            merged[k] = v
    name = str(raw.get("name") or (spec if preset else Path(origin).stem))
    if raw.get("label"):
        label = str(raw["label"])
    else:
        label = origin + (f" (the keys it leaves out from {raw['base']})" if "base" in raw else "")
    backend = merged.get("backend", "hexl")
    if backend not in BACKENDS:
        raise InputError(f"unit costs {name}: backend {backend!r} is not one of {', '.join(BACKENDS)}")
    missing = [k for k in UNIT_COST_KEYS if k not in merged]
    if missing:
        raise InputError(f"unit costs {name}: missing {', '.join(missing)} (or give \"base\": a preset)")

    def number(key, v):
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v < 0:
            raise InputError(f"unit costs {name}: {key} must be a number >= 0 (us), not {v!r}")
        return float(v)
    out = dict(name=name, label=label, backend=backend)
    for k in UNIT_COST_KEYS:
        v = merged[k]
        if not isinstance(v, dict):
            out[k] = number(k, v)
            continue
        if not v:
            raise InputError(f"unit costs {name}: {k} is an empty object")
        if k in UNIT_COST_BY_N:
            d = {}
            for x, y in v.items():
                try:
                    nn = int(x)
                except (TypeError, ValueError):
                    nn = 0
                if nn < 1:
                    raise InputError(f"unit costs {name}: {k} is given per n: {x!r} is not a ring dimension")
                d[nn] = number(f"{k}[{x}]", y)
            out[k] = d
        elif k in UNIT_COST_VARIANTS:
            bad = [x for x in v if x not in UNIT_COST_VARIANTS[k]]
            if bad:
                raise InputError(f"unit costs {name}: {k} variant(s) {', '.join(map(repr, bad))}: "
                                 f"allowed {', '.join(UNIT_COST_VARIANTS[k])}")
            out[k] = {x: number(f"{k}[{x}]", y) for x, y in v.items()}
        else:
            raise InputError(f"unit costs {name}: {k} must be a number (variants: {', '.join(UNIT_COST_VARIANTS)}; "
                             f"per n: {', '.join(UNIT_COST_BY_N)})")
    return out


def _unit(C: dict, key: str, variant) -> float:
    """The unit cost `key` of set C for a variant (a forward mode, a MAC path, or n)."""
    v = C[key]
    if not isinstance(v, dict):
        return v
    if variant not in v:
        what = f"n = {variant}" if key in UNIT_COST_BY_N else str(variant)
        raise InputError(f"unit costs {C['name']}: {key} has no value for {what} (given: {', '.join(map(str, v))})")
    return v[variant]


def hexl_ntt_fallback(C: dict, Q: int) -> str | None:
    """R4 final (S5m-R1): where set C's back end has an NTT engine that is refused at Q, the reason ("U32 engine
    refused at Q = ...: 21 Q >= 2^32"): HEXL's NTT runs and c_tr is read at "HEXL/<mode>"; else None."""
    backend = C["backend"]
    if backend not in _BACKEND_NTT_BETA or ntt_engine(Q, backend):
        return None
    return (f"{_BACKEND_NTT_ENGINE[backend]} engine refused at Q = {Q:,}: {ENGINE_RAW_BOUND} Q >= "
            f"2^{_BACKEND_NTT_BETA[backend]}")


def _unit_tr(C: dict, Q: int, fwd: str) -> float:
    """c_tr of set C for one transform with forward mode fwd at Q, priced as the NTT that runs there (every c_tr
    lookup of the cost model goes through here, whatever the layer's MAC path, HELPER included): the set's
    c_tr[fwd] where the back end's engine runs, and under hexl and scalar; where an engine back end falls back to
    HEXL's NTT (hexl_ntt_fallback), c_tr["HEXL/<fwd>"], and a set without it is refused (its RAW / TWO_Q / CANON
    price the engine, not HEXL's NTT)."""
    why = hexl_ntt_fallback(C, Q)
    if why is None:
        return _unit(C, "c_tr", fwd)
    v, key = C["c_tr"], f"HEXL/{fwd}"
    if not isinstance(v, dict) or key not in v:
        raise InputError(f"unit costs {C['name']}: HEXL's NTT runs under back end {C['backend']} ({why}); c_tr "
                         f"needs its own price {key!r} (us per transform of HEXL's NTT; given: "
                         + (", ".join(v) if isinstance(v, dict) else "one value for every mode") + ")")
    return v[key]


def cost_segments(p: Params, scheme: str = "p2", unit_costs="hexl-vm", *, k0_derived: bool = False,
                  blocks: str = "current") -> dict[str, float]:
    """Cost per message in us, split into segments (design_stacka 4.4; the shared function of design_kernels 12
    and plan 3.10).  Per key coefficient and source:
        2-bit layer (K = 4 keys, L = L_Q rows)   L c_tr + c_dec + c_move + K' L c_mac, plus K c_mono in layer 0
                                                 (K' = 3 with K_0 derived, as macs_per_msg)
        odd 1-bit layer                          L c_tr + c_dec + c_move1 + L c_mac1
    per message: h times their sum, plus the odd layer's ksk_aut steps (h 2^(l_pos-1) / n per message, each
    L_aut c_tr + c_dec + c_move + L_aut c_mac1), c_fixed(n) and l_q c_ks(n) (the external key switch; at Q' in
    raised mode).  c_tr is taken for the forward mode and c_mac / c_mono / c_mac1 for the MAC path that mac_plan()
    gives each layer type under the set's back end.  Like macs_per_msg, it leaves out the merged-key products of
    layer 0's wrapped sources (2 L per key coefficient).  Constant per-unit costs are an assumption [A].
    unit_costs: a preset name, a dict or a JSON path (unit_cost_set).  Returns the segments of COST_SEGMENTS
    and their "total".  Defined for the P2 blind rotation at N = 1024.
    R4-3, with a P2 schedule: per layer (cost_segments_schedule), each layer with its own L, R, K and the (MAC path,
    forward mode) mac_plan_layers(p, backend, k0_derived, blocks) gives it; without a schedule this function's
    arithmetic is unchanged (blocks does not apply)."""
    if scheme != "p2":
        raise ValueError(f"the segment cost model is defined for the P2 blind rotation ('p2'), not {scheme!r}")
    C = unit_cost_set(unit_costs)
    if p.N != N_ACC:
        raise InputError(f"the unit costs are per N = {N_ACC} transform and product; N = {p.N} has none")
    if p.schedule is not None:
        return cost_segments_schedule(p, C, k0_derived, blocks)
    plan = mac_plan(p, C["backend"], k0_derived=k0_derived)
    a, b = p.layers
    L, La, K = p.L_Q, p.L_aut, 4
    Kp = K - 1 if k0_derived else K
    tr = mac = dec = move = 0.0           # per key coefficient and source
    for m in range(a):
        path, fwd = plan["first" if m == 0 else "middle"]
        tr += L * _unit_tr(C, p.Q, fwd)
        mac += Kp * L * _unit(C, "c_mac", path) + (K * _unit(C, "c_mono", path) if m == 0 else 0.0)
        dec += C["c_dec"]
        move += C["c_move"]
    if b:
        path, fwd = plan["odd"]
        tr += L * _unit_tr(C, p.Q, fwd)
        mac += L * _unit(C, "c_mac1", path)
        dec += C["c_dec"]
        move += C["c_move1"]
    seg = {"transforms": p.h * tr, "MAC": p.h * mac, "decomposition": p.h * dec, "move": p.h * move}
    if b:                                 # the odd layer's ksk_aut steps: 2^(l_pos-1) wraps per key coefficient
        w = p.h * 2 ** (p.l_pos - 1) / p.n
        path, fwd = plan["aut"]
        seg["transforms"] += w * La * _unit_tr(C, p.Q, fwd)
        seg["MAC"] += w * La * _unit(C, "c_mac1", path)
        seg["decomposition"] += w * C["c_dec"]
        seg["move"] += w * C["c_move"]
    seg["fixed"] = _unit(C, "c_fixed", p.n)
    seg["external KS"] = p.l_q * _unit(C, "c_ks", p.n)
    seg["total"] = sum(seg[s] for s in COST_SEGMENTS)
    return seg


# ---------------------------------------------------------------------------
# R4-3 Stack A: P2 schedules, the per-layer model, counts, MAC plan and costs (design_stacka 2-4, spec S4 3.K)
# ---------------------------------------------------------------------------

SCHED_MIN_L, SCHED_MAX_L = 2, 15   # E<L> / A<L>: L in 2..15 (CMake P2_SCHEDULE; L + 1 <= helper::kMaxTerms = 16)
ACC_DROP_BITS_MAX = 20             # CMake ACC_DROP_BITS: ^[1-9][0-9]?$ and <= 20
STACKA_BLOCKS = True               # R4-3b (S4b): the C++ blocks run K = 8 and approximate layers too, so "current" (the
                                   # rule of the C++ code) is "all" (_layer_step); False gives back S4a's rule, in which
                                   # only exact K = 4 layers with L <= L_Q ran S3b's blocks
BLOCK_MODES = ("current", "all")
_HELPER = ("HELPER", "CANON")      # the reference body (digit rows CANON)
_K0_REASON = ("the derivation needs <g^-1(c), g> = c, false for an approximate gadget, and a derived 3-bit layer "
              "would cost 14 noise units instead of 8 (design_stacka 2.4)")


@dataclass(frozen=True)
class LayerSpec:
    """One layer of a P2 schedule (C++ p2::LayerShape with its gadget; design_stacka 3.1, 2.1).
      k       2 or 3: a one-hot layer of K = 2^k keys (the first layer: k = 2, the sign and gap bit 0);
              1: the 1-bit CMux tail (last only)
      widths  stored digit widths, low to high: all L digits of an exact gadget, the D = L - 1 kept digits of an
              approximate one
      drop    an approximate gadget's dropped lowest W bits (APPROX_ACC, mean-zero rounding); 0 = exact"""

    k: int
    widths: tuple[int, ...]
    drop: int = 0

    @property
    def K(self) -> int:
        """One-hot keys (1 for the tail)."""
        return 1 << self.k if self.k >= 2 else 1

    @property
    def rows(self) -> int:
        """R: rows per EncV and MAC operand rows per key (exact: the source and L - 1 digit rows; approximate: D)."""
        return len(self.widths)

    @property
    def fwd(self) -> int:
        """Forward NTTs per source: an exact gadget skips digit 0 (P0-A), an approximate one transforms every kept
        digit."""
        return self.rows if self.drop else self.rows - 1

    @property
    def L(self) -> int:
        """Digits including the dropped one = transforms per source and layer (1 inverse + fwd forward)."""
        return self.rows + (1 if self.drop else 0)

    @property
    def exact(self) -> bool:
        return self.drop == 0

    def gadget_str(self) -> str:
        """As C++ helper::gadget_str: {7,6,6,6} (exact), {~7|6,6,6} (approximate: drop | kept widths)."""
        ws = ",".join(map(str, self.widths))
        return f"{{~{self.drop}|{ws}}}" if self.drop else f"{{{ws}}}"

    def gadget_tag(self, Q: int) -> str:
        """E<L> / A<L> when the gadget is the grammar's balanced gadget of Q, else gadget_str()."""
        if SCHED_MIN_L <= self.L <= SCHED_MAX_L:
            try:
                bal = balanced_widths(Q, self.L)
            except ValueError:
                bal = None
            if bal is not None and ((self.drop,) + self.widths if self.drop else self.widths) == bal:
                return ("A" if self.drop else "E") + str(self.L)
        return self.gadget_str()

    def tag(self, Q: int) -> str:
        """The layer's token: k/E<L>, k/A<L> (P2_SCHEDULE grammar), or k/{...} for a gadget no tag names."""
        return f"{self.k}/{self.gadget_tag(Q)}"


def parse_schedule(spec: str, Q: int, l_pos: int, default_widths, drop_bits: int = 0) -> tuple[LayerSpec, ...]:
    """P2_SCHEDULE -> its layers (the grammar and the rules of C++ p2::Schedule::parse and CMake):
      layer = k[/(A|E)L], comma separated, first to last; k in {1, 2, 3}, L in 2..15;
      the first layer has k = 2 (the sign and gap bit 0: k_0 = 2, critique feas 9 item 5); a 1-bit layer (the CMux
      tail) only last; the bits sum to l_pos + 1.
    E<L> is the balanced exact L-digit gadget of Q (balanced_widths), A<L> the same with its lowest digit dropped.
    Untagged layers take the default gadget (default_widths = gadget_Q), or with drop_bits = W (ACC_DROP_BITS) its
    approximate form: W must equal its lowest width and it needs >= 2 digits; the kept digits are default_widths[1:]
    (nothing is re-balanced).  An empty spec is today's layout: 2-bit layers and a 1-bit tail iff l_pos + 1 is odd,
    all with the default gadget (so drop_bits alone makes every layer approximate).  Errors raise InputError with the
    checks, their order and their wording of p2::Schedule::parse (include/Schedule.h): "P2_SCHEDULE='spec': layer
    m: ..." with m counted from 0 (as the report numbers the layers)."""
    dw = tuple(default_widths)
    at = f"P2_SCHEDULE='{spec}'" + (f", ACC_DROP_BITS={drop_bits}" if drop_bits else "") + ": "
    gstr = "{" + ",".join(map(str, dw)) + "}"
    if drop_bits:
        if len(dw) < 2:
            raise InputError(f"{at}the default gadget {gstr} has one digit: dropping it would keep none (ACC_DROP_BITS "
                             "needs a default gadget of at least 2 digits)")
        if drop_bits != dw[0]:
            raise InputError(f"{at}the default gadget's lowest digit is {dw[0]} bits (gadget {gstr}; ACC_DROP_BITS drops "
                             f"exactly that digit and re-balances nothing: give ACC_DROP_BITS={dw[0]})")
    untagged = LayerSpec(0, dw[1:], dw[0]) if drop_bits else LayerSpec(0, dw, 0)
    bits = l_pos + 1
    if spec == "":
        a, b = divmod(bits, 2)
        return tuple(replace(untagged, k=k) for k in [2] * a + [1] * b)
    tokens = spec.split(",")
    form = " (a layer is k or k/AL or k/EL with k in 1..3 and L in 2..15, e.g. 3/A4)"
    out = []
    for m, t in enumerate(tokens):
        lm = f"{at}layer {m}: "
        tagged = len(t) > 1                # syntax: one digit k, then nothing or "/" (A|E) L, L without a leading zero
        if (t == "" or not "0" <= t[0] <= "9"
                or (tagged and not (4 <= len(t) <= 5 and t[1] == "/" and t[2] in ("A", "E") and "1" <= t[3] <= "9"
                                    and (len(t) == 4 or "0" <= t[4] <= "9")))):
            raise InputError(f"{lm}'{t}' is not a layer{form}")
        k = int(t[0])
        if not 1 <= k <= 3:
            raise InputError(f"{lm}'{t}': k must be 1, 2 or 3 (a layer of {k} bits is not supported; K = 16 and up are "
                             "not written: k_0 = 2 and k <= 3, critique_feasibility 9 item 5)")
        L = int(t[3:]) if tagged else 0
        if tagged:
            if t[2] == "A" and L < 2:
                raise InputError(f"{lm}A{L}: an approximate gadget needs L >= 2 (it drops the lowest of L balanced digits "
                                 "and keeps L - 1)")
            if not SCHED_MIN_L <= L <= SCHED_MAX_L:
                raise InputError(f"{lm}{t[2:]}: L must be in 2..15{form}")
        if m == 0 and k == 3:
            raise InputError(f"{lm}a 3-bit first layer is not supported (k_0 = 2, critique_feasibility 9 item 5)")
        if m == 0 and k == 1:
            raise InputError(f"{lm}a 1-bit first layer is not supported (the first layer holds the sign and gap bit 0: "
                             "k_0 = 2)")
        if k == 1 and m + 1 != len(tokens):
            raise InputError(f"{lm}a 1-bit layer must be last (the CMux tail)")
        if not tagged:                     # untagged: the default gadget
            out.append(replace(untagged, k=k))
            continue
        try:
            w = balanced_widths(Q, L)
        except ValueError as e:            # C++ helper::balanced_widths names itself in its message
            raise InputError(f"{lm}{t[2:]} at Q = {Q}: balanced_widths: {e}") from None
        out.append(LayerSpec(k, w[1:], w[0]) if t[2] == "A" else LayerSpec(k, w, 0))
    if sum(s.k for s in out) != bits:
        raise InputError(f"{at}the bits sum to {sum(s.k for s in out)}, l_pos + 1 = {bits} (the sign and the l_pos gap "
                         "bits of a key coefficient)")
    return tuple(out)


def today_schedule(p: Params) -> tuple[LayerSpec, ...]:
    """Today's P2 layout as a schedule: 2-bit layers and a 1-bit tail iff l_pos + 1 is odd, every layer with the
    default gadget (p.acc_widths), approximate with p.acc_drop (ACC_DROP_BITS)."""
    return parse_schedule("", p.Q, p.l_pos, p.acc_widths, p.acc_drop)


def schedule_has_tail(sched) -> bool:
    return bool(sched) and sched[-1].k == 1


def schedule_text(sched, Q: int) -> str:
    """The layers' tokens joined by commas: '2/A5,3/A4,3/A5'."""
    return ",".join(s.tag(Q) for s in sched)


def check_schedule(p: Params) -> None:
    """Raise InputError for a schedule the C++ build would refuse (Params.check)."""
    sched, bits, B = p.schedule, p.bits, (p.Q - 1).bit_length()
    if not sched:
        raise InputError("a P2 schedule needs at least one layer")
    if sum(s.k for s in sched) != bits:
        raise InputError(f"the P2 schedule's bits sum to {sum(s.k for s in sched)}, l_pos + 1 = {bits}")
    for m, s in enumerate(sched):
        where = f"P2 schedule layer {m} ({s.k}/{s.gadget_str()})"
        if s.k not in (1, 2, 3) or (m == 0 and s.k != 2) or (s.k == 1 and m != len(sched) - 1):
            raise InputError(f"{where}: k must be 2 in the first layer, 2 or 3 in the middle, 1 only last")
        if not s.widths or min(s.widths) < 1 or max(s.widths) > 30 or s.drop < 0:
            raise InputError(f"{where}: every digit width must be 1..30 and drop >= 0")
        if s.rows + 1 > 16:
            raise InputError(f"{where}: at most 15 stored digits (R + 1 <= helper::kMaxTerms = 16)")
        if s.drop > B - 1:
            raise InputError(f"{where}: an approximate gadget drops 1..{B - 1} bits of Q (W < bit_width(Q - 1))")
        if s.drop + sum(s.widths) < B:
            raise InputError(f"{where}: covers {s.drop + sum(s.widths)} < {B} bits of Q = {p.Q:,}")


def acc_drop_bits_arg(w) -> int:
    """--acc-drop-bits W as CMake accepts ACC_DROP_BITS: not given (None) -> 0, else an integer in 1..20 (CMake refuses
    0 and anything above 20 before it compares W with the default gadget's lowest width)."""
    if w is None:
        return 0
    if not 1 <= w <= ACC_DROP_BITS_MAX:
        raise InputError(f"--acc-drop-bits must be an integer in 1..{ACC_DROP_BITS_MAX} like CMake's ACC_DROP_BITS, the "
                         f"width of the default gadget's lowest digit (got {w}; leave it out for no dropped digit)")
    return w


def check_schedule_k0(sched, k0_derived: bool) -> None:
    """P2_DERIVE_K0 (K_0 derived at use) applies to exact 2-bit layers only: C++ set_p2_schedule throws for any
    approximate layer (the 1-bit tail included: Schedule::any_approx) and any 3-bit layer, as CMake refuses
    ACC_DROP_BITS, any /A tag and any 3-bit layer with P2_DERIVE_K0."""
    if not k0_derived:
        return
    for m, s in enumerate(sched):
        if s.k == 3 or not s.exact:
            raise InputError(f"P2_DERIVE_K0 with layer {m} ({s.k}/{s.gadget_str()}): K_0 is derived only in exact "
                             f"2-bit layers, and a P2_DERIVE_K0 build takes no approximate gadget in any layer (the "
                             f"1-bit tail included) and no 3-bit layer: {_K0_REASON}")


def layer_units(k: int, k0_derived: bool = False) -> float:
    """External-product noise units of one layer per key coefficient (C++ noise::layer_units): 2^k one-hot keys,
    6 for a 2-bit layer with K_0 derived at use (P2_DERIVE_K0), 1 for the 1-bit tail."""
    if k == 1:
        return 1.0
    return 6.0 if (k == 2 and k0_derived) else float(1 << k)


def layer_terms(p: Params, k0_derived: bool = False) -> list[dict]:
    """Per layer of p.schedule and key coefficient (accumulator domain, before (q/Q)^2), as C++ noise::layer_noise:
        digit   = units N s2 sum_{kept j} gamma2(w_j)          (units: layer_units)
        dropped = (1 + N fv) gamma2(W)  for an approximate layer (fv = 4 p^2 v), else 0
    (design_stacka 2.2, 4.1; spec S4 3.H).  noise() sums E_layers = h sum_m (digit_m + dropped_m) in this order."""
    sched = p.schedule if p.schedule is not None else today_schedule(p)
    check_schedule_k0(sched, k0_derived)
    fv = 4 * p.p_msg * p.p_msg * p.v
    out = []
    for s in sched:
        units = layer_units(s.k, k0_derived and s.k == 2)
        gsum = sum(map(gamma2, s.widths))
        out.append(dict(k=s.k, units=units, gsum=gsum, drop=s.drop, digit=units * p.N * p.s2 * gsum,
                        dropped=(1 + p.N * fv) * gamma2(s.drop) if s.drop else 0.0))
    return out


def layer_encv(s: LayerSpec, first: bool, k0_derived: bool = False) -> int:
    """EncV of one layer per key coefficient: K one-hot keys and the wrap-capable digits' merged keys (first layer
    K - 2: d >= 2; middle K - 1: v >= 1); one fewer with K_0 derived (exact 2-bit layers); the tail 1."""
    if s.k == 1:
        return 1
    return 2 * s.K - (2 if first else 1) - (1 if (k0_derived and s.k == 2) else 0)


def layer_macs(s: LayerSpec, first: bool, k0_derived: bool = False) -> int:
    """Key-row products per source as the C++ profile counts them: K' R (K' = K - 1 with K_0 derived), plus the K
    monomial products of layer 0; the tail R (the layer-0 wrap extras: mac_wrap_extra)."""
    if s.k == 1:
        return s.rows
    return (s.K - (1 if (k0_derived and s.k == 2) else 0)) * s.rows + (s.K if first else 0)


def rows_per_coeff(p: Params, k0_derived: bool = False) -> int:
    """Key rows per key coefficient: sum_m EncV_m R_m (today's layout: EncV L_Q)."""
    if p.schedule is None:
        return encv_per_coeff(p, "p2", k0_derived) * p.L_Q
    check_schedule_k0(p.schedule, k0_derived)
    return sum(layer_encv(s, m == 0, k0_derived) * s.rows for m, s in enumerate(p.schedule))


def mac_wrap_extra(p: Params) -> float:
    """MACs per message the C++ profile counts on top of macs_per_msg's schedule convention: the merged-key products
    of layer 0's wrapped sources, h 2 R_0 / n (layer 0 at K = 4)."""
    r0 = p.schedule[0].rows if p.schedule is not None else p.L_Q
    return p.h * 2 * r0 / p.n


def resolve_blocks(blocks: str) -> str:
    if blocks not in BLOCK_MODES:
        raise InputError(f"blocks must be one of {', '.join(BLOCK_MODES)} (got {blocks!r})")
    return "all" if (blocks == "all" or STACKA_BLOCKS) else "current"


def layer_blocked(p: Params, m: int, blocks: str = "current") -> bool:
    """Whether one-hot layer m of p.schedule runs on blocks (and stores 32-bit panels), for bsk_bytes(word_bytes=4):
    "all" (R4-3b, S4b; "current" since STACKA_BLOCKS): every one-hot layer; S4a's rule ("current" with STACKA_BLOCKS
    False): an exact K = 4 layer with L <= L_Q (the P2 type step's D = L_acc of gadget_Q).  The back end's bounds
    are not consulted, as bsk_bytes(word_bytes=4) does for today's layout: a layer whose every block fails its bounds
    on a back end runs the reference body there, and C++ keeps its keys as 8-byte rows (mac_plan_layers gives the
    plan of a back end)."""
    s = p.schedule[m]
    if s.k == 1:
        return False
    return resolve_blocks(blocks) == "all" or (s.exact and s.K == 4 and s.L <= p.L_Q)


def _own_step(p: Params, backend: str, **shape) -> tuple[str, str]:
    """The first (block set, forward mode) whose every bound holds for a block of this shape (block_bounds_ok), block
    sets in the back end's order and modes from the laziest (as kern::plan_mac's shape steps), or the reference body.
    A shape the block tables lack (include/kernels/abi.h: no K = 8 split, no K = 8 or approximate derived K_0) runs the
    reference body, as plan_mac refuses a set with a null entry; no schedule has such a layer (k_0 = 2, and K_0 is
    derived only in exact 2-bit layers)."""
    if shape.get("K", 4) == 8 and (shape["kind"] == "split" or shape.get("derived", False)):
        return _HELPER
    return next(((arith, md) for arith, sum_bits in _BACKEND_MACS[backend] for md, A in fwd_modes(p.Q, backend)
                 if block_bounds_ok(arith, p.Q, A=A, sum_bits=sum_bits, **shape)), _HELPER)


def _layer_step(p: Params, s: LayerSpec, role: str, backend: str, mode: str, types, k0_derived: bool = False):
    """(MAC path, forward mode) of one layer; role 'first' | 'middle' | 'tail'; types = mac_plan(p, backend, ...).
    The rule of the C++ code: p2_blocked_rule (include/NTRU.h) for a one-hot layer, blocked_step (src/NTRU.cpp) for
    the tail's CMux step.
      tail      an exact gadget with L <= max(L_Q, L_aut) (the single steps' D) takes mac_plan's "odd" step, any other
                tail the reference body (C++ has no single blocks of an approximate gadget)
      one-hot   an exact K = 4 layer with L <= L_Q (the P2 type step's D = L_acc) takes its type's step of mac_plan
                (first or middle: S3b's blocks, or the reference body where that step is refused); every other one-hot
                layer (K = 8, approximate, exact with L > L_Q): mode "all" (R4-3b, S4b: MacPlan::p2_step, the plan's
                shape step) its own shape (K, D = rows, exact, K_0 derived) through block_bounds_ok, mode "current"
                (S4a's rule, STACKA_BLOCKS False) the reference body.
    The shapes the C++ tables lack (a K = 8 first layer, K = 8 or approximate with K_0 derived: _own_step refuses them)
    never occur: k_0 = 2, and check_schedule_k0 derives K_0 only in exact 2-bit layers."""
    if backend == "hexl":
        return _HELPER
    if role == "tail":
        return types["odd"] if (s.exact and s.L <= max(p.L_Q, p.L_aut)) else _HELPER
    if s.exact and s.K == 4 and s.L <= p.L_Q:
        return types[role]
    if mode == "current":
        return _HELPER
    if role == "first":
        return _own_step(p, backend, kind="split", D=s.rows, K=s.K, exact=s.exact)
    return _own_step(p, backend, kind="scatter", D=s.rows, K=s.K, derived=k0_derived and s.k == 2 and s.exact,
                     exact=s.exact)


def mac_plan_layers(p: Params, backend: str = "ifma", *, k0_derived: bool = False,
                    blocks: str = "current") -> list[tuple[str, str]]:
    """(MAC path, forward mode) per layer of p.schedule (today's layout without one), first to last, by the rule of
    _layer_step.  blocks = "current" is the rule of the C++ code, since R4-3b (STACKA_BLOCKS) the same as "all": an
    exact K = 4 one-hot layer with L <= len(p.acc_widths) (the type step's D = L_acc) takes its type's entry of
    mac_plan(p, backend, k0_derived) (first or middle); every other one-hot layer (K = 8, approximate, exact with
    L > L_Q) its own shape through block_bounds_ok (K, D = rows, exact, derived), block sets in the back end's order
    and modes laziest first (as mac_plan; C++ MacPlan::p2_step); the tail takes the "odd" entry iff its gadget is
    exact and L <= max(L_Q, L_aut) (the single step's D), else the reference body ("HELPER", "CANON").  With
    STACKA_BLOCKS False "current" is S4a's rule: the own-shape layers run the reference body.  The ksk_aut steps of a
    tail keep mac_plan(...)["aut"].  hexl: every layer HELPER CANON."""
    sched = p.schedule if p.schedule is not None else today_schedule(p)
    check_schedule_k0(sched, k0_derived)
    mode = resolve_blocks(blocks)
    if backend != "hexl" and backend not in _BACKEND_MACS:
        raise ValueError(f"unknown kernel back end {backend!r} (one of {', '.join(BACKENDS)})")
    types = mac_plan(p, backend, k0_derived=k0_derived) if backend != "hexl" else None
    return [_layer_step(p, s, "tail" if s.k == 1 else "first" if m == 0 else "middle", backend, mode, types, k0_derived)
            for m, s in enumerate(sched)]


def _unit_mac(C: dict, path: str, K: int) -> float:
    """c_mac of a layer with K one-hot keys: the set's "<path>/K8" variant for K = 8 when it has one, else the
    path's value (a set without K8 variants prices a K = 8 layer at the K = 4 factor; kernels-vm has IFMA52/K8 and
    U32/K8 since R4-3b, from S4b's timing profile)."""
    v = C["c_mac"]
    if K == 8 and isinstance(v, dict) and f"{path}/K8" in v:
        return v[f"{path}/K8"]
    return _unit(C, "c_mac", path)


def cost_segments_schedule(p: Params, C: dict, k0_derived: bool = False, blocks: str = "current") -> dict[str, float]:
    """cost_segments() of a P2 schedule (C: a checked unit-cost set).  Per key coefficient and source of layer m:
        one-hot   L c_tr(fwd) + c_dec + c_move  + K' R c_mac(path, K) [+ K c_mono(path) in layer 0]   (K' = K - 1:
                  K_0 derived)
        tail      L c_tr(fwd) + c_dec + c_move1 + R c_mac1(path)
    with (path, fwd) from mac_plan_layers(p, backend, k0_derived, blocks); per message h times their sum, the
    tail's ksk_aut steps as today (h 2^(l_pos-1) / n, each L_aut c_tr + c_dec + c_move + L_aut c_mac1 on
    mac_plan's "aut" step), c_fixed(n) + l_q c_ks(n).  Like the default it leaves out the layer-0 wrap extras.
    For today's layout it is cost_segments' arithmetic term by term (same values, bit for bit)."""
    sched = p.schedule
    plan = mac_plan_layers(p, C["backend"], k0_derived=k0_derived, blocks=blocks)
    tr = mac = dec = move = 0.0           # per key coefficient and source
    for m, (s, (path, fwd)) in enumerate(zip(sched, plan)):
        tr += s.L * _unit_tr(C, p.Q, fwd)
        if s.k == 1:
            mac += s.rows * _unit(C, "c_mac1", path)
            dec += C["c_dec"]
            move += C["c_move1"]
            continue
        Kp = s.K - 1 if (k0_derived and s.k == 2) else s.K
        mac += Kp * s.rows * _unit_mac(C, path, s.K) + (s.K * _unit(C, "c_mono", path) if m == 0 else 0.0)
        dec += C["c_dec"]
        move += C["c_move"]
    seg = {"transforms": p.h * tr, "MAC": p.h * mac, "decomposition": p.h * dec, "move": p.h * move}
    if schedule_has_tail(sched):          # the tail's ksk_aut steps: 2^(l_pos-1) wraps per key coefficient
        w = p.h * 2 ** (p.l_pos - 1) / p.n
        path, fwd = _HELPER if C["backend"] == "hexl" else mac_plan(p, C["backend"], k0_derived=k0_derived)["aut"]
        seg["transforms"] += w * p.L_aut * _unit_tr(C, p.Q, fwd)
        seg["MAC"] += w * p.L_aut * _unit(C, "c_mac1", path)
        seg["decomposition"] += w * C["c_dec"]
        seg["move"] += w * C["c_move"]
    seg["fixed"] = _unit(C, "c_fixed", p.n)
    seg["external KS"] = p.l_q * _unit(C, "c_ks", p.n)
    seg["total"] = sum(seg[s] for s in COST_SEGMENTS)
    return seg


def schedule_layer_rows(p: Params, k0_derived: bool = False) -> list[dict]:
    """One dict per layer of p.schedule for eval's per-layer table and JSON (the C++ report's layer lines): k, gap
    bits, shift w (source i of a class is row r + i w), gadget, transforms, rows, one-hot and merged keys, EncV,
    noise units, digit and dropped noise per key coefficient."""
    sched = p.schedule
    terms = layer_terms(p, k0_derived)
    out, b = [], 1                        # b: the first gap bit of the next middle layer
    for m, (s, t) in enumerate(zip(sched, terms)):
        first, tail = m == 0, s.k == 1
        if first:
            gap, w = "sign + gap bit 0", 1
        elif tail:
            gap, w = f"gap bit {p.l_pos - 1}", 1 << (p.l_pos - 1)
        else:
            gap, w = f"gap bits {b}-{b + s.k - 1}", 1 << b
            b += s.k
        derived = k0_derived and s.k == 2
        onehot = 1 if tail else s.K - (1 if derived else 0)
        merged = 0 if tail else s.K - (2 if first else 1)
        out.append(dict(layer=m, k=s.k, K=s.K, bits=gap, shift=w, tag=s.gadget_tag(p.Q), gadget=s.gadget_str(),
                        widths=list(s.widths), drop=s.drop, transforms=s.L, fwd=s.fwd, rows=s.rows, onehot=onehot,
                        merged=merged, encv=layer_encv(s, first, k0_derived), units=t["units"], digit=t["digit"],
                        dropped=t["dropped"], noise=t["digit"] + t["dropped"]))
    return out


# ---------------------------------------------------------------------------
# R4-3: the schedule search engine (design_stacka 4.5, spec S4 3.K; plan 3.10: one engine, S5b's lutpresets wraps it)
# ---------------------------------------------------------------------------

def gadget_options(Q: int, Ls=(3, 4, 5, 6, 7), *, approx: bool = True, exact: bool = True) -> list[tuple]:
    """(stored widths, drop) of E<L> and A<L> at Q for each L of Ls (the tags of the grammar; design_stacka 4.5)."""
    out = []
    for L in Ls:
        try:
            w = balanced_widths(Q, L)
        except ValueError:
            continue
        if exact:
            out.append((w, 0))
        if approx and L >= 2:
            out.append((w[1:], w[0]))
    return out


def canonical_schedule(sched) -> tuple:
    """First layer, the middle layers by k descending (3-bit before 2-bit), then L, approximate before exact; the tail
    last (design_stacka 4.5 step 5: cost and noise do not depend on the middle layers' order)."""
    if len(sched) <= 2:
        return tuple(sched)
    tail = sched[-1:] if sched[-1].k == 1 else ()
    mid = sched[1:len(sched) - len(tail)]
    return (sched[0],) + tuple(sorted(mid, key=lambda s: (-s.k, s.L, s.exact, s.widths))) + tuple(tail)


def _pareto(points):
    """(cost, noise, payload) points -> the lower-left front, cost ascending and noise strictly descending (equal
    points keep the first one: the sort is stable)."""
    out = []
    for pt in sorted(points, key=lambda x: (x[0], x[1])):
        if not out or pt[1] < out[-1][1]:
            out.append(pt)
    return out


def _layer_cost(s: LayerSpec, first: bool, C: dict, step, Q: int) -> float:
    """us per key coefficient and source of one layer at Q (cost_segments_schedule's terms, K_0 stored)."""
    path, fwd = step
    if s.k == 1:
        return s.L * _unit_tr(C, Q, fwd) + C["c_dec"] + C["c_move1"] + s.rows * _unit(C, "c_mac1", path)
    c = s.L * _unit_tr(C, Q, fwd) + C["c_dec"] + C["c_move"] + s.K * s.rows * _unit_mac(C, path, s.K)
    return c + s.K * _unit(C, "c_mono", path) if first else c


def schedule_front(p: Params, C: dict, opts, *, max_k: int = 3, blocks: str = "current") -> list[tuple]:
    """The Pareto front of the schedules of p.bits bits under one cost set (design_stacka 4.5): points (us per
    message of the layers and the tail's ksk_aut steps, bracket, canonical layers).  The middle layers are
    order-free: a Pareto DP over multisets (unbounded knapsack over the options, so each multiset is built once);
    the first layer (k = 2: E/A of opts) and an optional 1-bit tail are added after.  Noise: the per-layer bracket
    with K_0 stored (E_ACC0 + h sum(digit + dropped) + E_ksaut with a tail)."""
    mode, backend = resolve_blocks(blocks), C["backend"]
    types = mac_plan(p, backend) if backend != "hexl" else None
    fv = 4 * p.p_msg * p.p_msg * p.v

    def cost(s, role):
        return p.h * _layer_cost(s, role == "first", C, _layer_step(p, s, role, backend, mode, types), p.Q)

    def nz(s):
        return p.h * (layer_units(s.k) * p.N * p.s2 * sum(map(gamma2, s.widths))
                      + ((1 + p.N * fv) * gamma2(s.drop) if s.drop else 0.0))
    bits = p.bits
    mid = [[] for _ in range(bits + 1)]
    mid[0] = [(0.0, 0.0, ())]
    for k in range(2, max_k + 1):
        for w, d in opts:
            s = LayerSpec(k, w, d)
            c, e = cost(s, "middle"), nz(s)
            for b in range(k, bits + 1):
                if mid[b - k]:
                    mid[b] = _pareto(mid[b] + [(c0 + c, e0 + e, pl + (s,)) for c0, e0, pl in mid[b - k]])
    aut = 0.0                              # the tail's ksk_aut steps, per message
    if bits >= 3:
        step = _HELPER if backend == "hexl" else mac_plan(p, backend)["aut"]
        aut = p.h * 2 ** (p.l_pos - 1) / p.n * (p.L_aut * _unit_tr(C, p.Q, step[1]) + C["c_dec"] + C["c_move"]
                                                 + p.L_aut * _unit(C, "c_mac1", step[0]))
    e_ksaut = p.N * p.s2 * sum(map(gamma2, p.aut_widths))
    tails = [(0.0, 0.0, ())] + [(cost(t, "tail") + aut, nz(t) + e_ksaut, (t,)) for t in
                                (LayerSpec(1, w, d) for w, d in opts)]
    out = []
    for w, d in opts:
        l0 = LayerSpec(2, w, d)
        c0, e0 = cost(l0, "first"), p.N * fv / 4 + nz(l0)
        for ct, et, tl in tails:
            rb = bits - 2 - len(tl)
            if rb < 0:
                continue
            out += [(c0 + cm + ct, e0 + em + et, canonical_schedule((l0,) + plm + tl)) for cm, em, plm in mid[rb]]
    return _pareto(out)


def _ks_candidates(p: Params, ks_qbits: int, max_lq: int | None) -> list[tuple[int, int, int]]:
    """(B, drop, l) of the external-KS gadgets searched: at q KS_BASES with every drop; at Q' (ks_qbits = b)
    KS_BASES_RAISED with l' <= 4 (ks_gadgets: what CMake and helper::init_gadget accept); l <= max_lq (KSK cap)."""
    pk = replace(p, ks_qbits=ks_qbits)
    return [(B, d, gadget_len(pk.ks_mod, B, d)) for B, d in ks_gadgets(pk)
            if max_lq is None or gadget_len(pk.ks_mod, B, d) <= max_lq]


def _lp_at(r: Noise, br: float, kappa: float, lut: bool) -> float:
    """log2 p_fail of budget r with its bracket replaced by br (NAND: E_out + V_2k/4; LUT: kappa E_out + E_round +
    V_2k), the same arithmetic as noise(...).log2_pfail / log2_pfail_lut for a schedule of bracket br."""
    t = replace(r, E_acc0=br, n_ep=0, n_aut=0, E_layers=0.0, E_dropped=0.0)
    return t.log2_pfail_lut(kappa) if lut else t.log2_pfail


def _sigma_e_max(p: Params, target: float, kappa: float, lut: bool) -> float:
    """The largest sigma_e of the F -> f_s switch with p_fail <= 2^target (two_key_sigma_for with kappa).  E_ksaut
    once with a 1-bit tail (odd_ksaut, the C++ rule, as the rows' p_fail): a schedule counts it itself, and a uniform
    row with a tail (n = 8192) gets the sigma_e of the C++ model (R4-4 part two, R11)."""
    def lp(sig):
        r = noise(replace(p, tk_sigma=sig), "p2", odd_ksaut=True)
        return r.log2_pfail_lut(kappa) if lut else r.log2_pfail
    if lp(0.0) > target:
        return 0.0
    lo, hi = 0.0, 1.0
    while lp(hi) <= target:
        hi *= 2
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if lp(mid) <= target else (lo, mid)
    return lo


def _uniform_layers(p: Params, L: int) -> tuple[LayerSpec, ...]:
    return parse_schedule("", p.Q, p.l_pos, balanced_widths(p.Q, L))


def _uniform_points(base: Params, C: dict, Ls) -> list[tuple]:
    """The uniform layouts as front points of cost set C: today's layout with one exact E<L> in every layer, built
    with ACC_WIDTHS = E<L> and no P2_SCHEDULE (item 1's rows; today's row is one of them), per L of Ls (an L that
    cannot split Q's bits is skipped, as in gadget_options): (us per message of the layers and the tail's ksk_aut
    steps, bracket, layers, the build's Params), the quantities of schedule_front's points."""
    out = []
    for L in Ls:
        try:
            w = balanced_widths(base.Q, L)
        except ValueError:
            continue
        pl = replace(base, acc_widths=w)
        c = cost_segments(pl, "p2", C)
        out.append((c["total"] - c["fixed"] - c["external KS"], noise(pl, "p2", odd_ksaut=True).bracket,
                    _uniform_layers(pl, L), pl))
    return out


def today_row(p: Params, target: float, C: dict, *, kappa: float = 1.0, Ls=(4, 5)) -> dict | None:
    """Today's row under cost set C (design_stacka 4.6, plan 7.1): today's layout with the uniform exact E4 or E5
    gadget (ACC_WIDTHS = E<L>, no P2_SCHEDULE), one key, the external KS at q, the cheapest (B_q, drop) meeting the
    target (ties: the shorter gadget, then the lower p_fail); None if none does."""
    best, lut = None, p.msg_bits > 1
    for L in Ls:
        pl = replace(p, acc_widths=balanced_widths(p.Q, L), schedule=None, acc_drop=0, ks_qbits=0, tk_sigma=0.0)
        for B, d, l in _ks_candidates(pl, 0, None):
            pk = replace(pl, Bq=B, drop_q=d)
            r = noise(pk, "p2", odd_ksaut=True)
            lp = r.log2_pfail_lut(kappa) if lut else r.log2_pfail
            if lp > target:
                continue
            c = cost_segments(pk, "p2", C)["total"]
            key = (c, l, lp)
            if best is None or key < best["key"]:
                best = dict(key=key, p=pk, cost=c, log2_pfail=lp, layers=_uniform_layers(p, L), uniform_L=L)
    return best


def search_schedules(p: Params, target: float, *, cost_sets=DEFAULT_COST_SETS, rank=None, blocks: str = "current",
                     ks_qbits: int = 0, two_key: bool = False, sigma_floor: float = 1.0, kappa: float = 1.0,
                     max_k: int = 3, Ls=(3, 4, 5, 6, 7), max_ksk_mib=None, uniform: bool = False, top: int = 10,
                     claim: int | None = None, fixed_sigma: bool = False, qsigma_bits: int = 0) -> list[dict]:
    """The Stack A schedule search (design_stacka 4.5; spec S4 3.K), the one engine of R4 (S5b's lutpresets passes
    exactly one cost set).  Inputs only from p: n, q, h, l_pos, Q, s2, msg_bits, the default gadget (acc_widths: the
    build's gadget_Q, whose L_acc decides which exact K = 4 layers take S3b's type steps, L <= L_acc, and which their
    own shapes; under S4a's rule only the former ran blocked) and the aut gadget (preset or explicit, critique F4);
    p's KS gadget and two-key fields are ignored.
    One DP per cost set (schedule_front): for each external-KS gadget (at q: KS_BASES and every drop; ks_qbits = b:
    at Q', KS_BASES_RAISED with l' <= 4), and each front point the gadget admits, a feasible row: log2 p_fail <=
    target with one key, or with two keys at sigma_e = sigma_floor (NAND E_out + V_2k/4; LUT kappa E_out + E_round
    + V_2k).  The front of a set holds the DP's schedules on p's gadget_Q and the uniform layouts (today's layout
    with one exact E<L> per L of Ls, built with ACC_WIDTHS = E<L> and no P2_SCHEDULE: item 1's rows, today's row
    among them; row field uniform), so a set's winner never costs more than its uniform rows at the same KS gadget,
    even where the DP prices an E<L> layer above the uniform build's (S4a's rule: L > L_Q at the reference MAC; since
    R4-3b: L < L_Q on the type step checked at D = L_Q, whose forward mode can be less lazy than at D = L).  Per set its
    `top` cheapest rows (Pareto front points x KS gadgets; per layout and digit count the gadget with the lowest
    p_fail); the set's cheapest is its winner (row field winner_of).  The returned rows are the union over the sets
    (deduplicated), each with its cost and ratio (to that set's today_row) under every set, ordered by the rank set's
    cost (default: cost_sets[0]).  max_ksk_mib: None, a number, or "today" (today's row's KSK under the rank set).
    uniform: the uniform layouts only (item 1's rows).  claim / fixed_sigma, and R4-4's qsigma_bits (the rows get
    -DTWO_KEY_QSIGMA_BITS; the search itself uses sigma_floor) and kappa (-DLUT_KAPPA), only shape the rows' cmake
    arguments.  Constant per-unit costs [A].  Every value of a row is recomputed with noise(), cost_segments() and the
    count functions of this file."""
    if not target < 0:
        raise InputError(f"the target log2 p_fail must be < 0 (got {target:g})")
    if max_k not in (2, 3):
        raise InputError(f"max_k must be 2 or 3 (K = 16 layers are not supported: critique feas 9 item 5; got {max_k})")
    Ls = tuple(Ls)
    if not Ls or any(not SCHED_MIN_L <= L <= SCHED_MAX_L for L in Ls):
        raise InputError(f"every L of Ls must be in {SCHED_MIN_L}..{SCHED_MAX_L} (got {Ls})")
    if top < 1:
        raise InputError(f"top must be >= 1 (got {top})")
    if ks_qbits and not two_key:
        raise InputError("ks_qbits (the raised key switch) needs two keys, as CMake's KS_QBITS needs TWO_KEY=ON")
    if two_key and not sigma_floor > 0:
        raise InputError(f"two keys need sigma_floor > 0 (got {sigma_floor:g})")
    if p.n not in PAPER_BASE:
        raise InputError(f"n = {p.n}: the search needs an amortized parameter set (n in {sorted(PAPER_BASE)})")
    sets = [unit_cost_set(c) for c in cost_sets]
    names = [C["name"] for C in sets]
    if len(set(names)) != len(names):
        raise InputError(f"cost sets with the same name: {', '.join(names)}")
    rank = names[0] if rank is None else rank
    if rank not in names:
        raise InputError(f"rank set {rank!r} is not one of the cost sets ({', '.join(names)})")
    lut = p.msg_bits > 1
    base = replace(p, schedule=None, acc_drop=0, ks_qbits=0, tk_sigma=0.0)
    base.check()
    if ks_qbits:                           # Q' in the table, q < Q' <= 2^30, = 1 mod 2n (as CMake / set_ks_modulus)
        replace(base, ks_qbits=ks_qbits, Bq=raised_gadget(ks_qbits)[0], drop_q=raised_gadget(ks_qbits)[1],
                tk_sigma=1.0).check()
    todays = {C["name"]: today_row(base, target, C, kappa=kappa) for C in sets}
    cap = max_ksk_mib
    if cap == "today":
        t = todays[rank]
        if t is None:
            raise InputError(f"max_ksk_mib = today: today's row misses 2^{target:g} (no KSK to cap at)")
        cap = ksk_bytes(t["p"]) / MIB
    max_lq = None
    if cap is not None:
        max_lq = math.floor(float(cap) * MIB / (p.N * p.n * 4) + 1e-9)
        if max_lq < 1:
            raise InputError(f"max_ksk_mib = {float(cap):g} leaves no external-KS gadget (one digit is "
                             f"{p.N * p.n * 4 / MIB:g} MiB)")
    tk = sigma_floor if two_key else 0.0
    gadgets = []                           # (B, drop, l, budget with that gadget and an empty bracket)
    for B, d, l in _ks_candidates(base, ks_qbits, max_lq):
        pk = replace(base, ks_qbits=ks_qbits, Bq=B, drop_q=d, tk_sigma=tk)
        gadgets.append((B, d, l, pk, noise(pk, "p2")))
    by_l = [(l, [(B, d, r0) for B, d, lg, _, r0 in gadgets if lg == l]) for l in sorted({g[2] for g in gadgets})]
    opts = gadget_options(p.Q, Ls)
    per_set, rows = {}, {}
    for C in sets:
        upts = _uniform_points(base, C, Ls)    # item 1's rows: one exact E<L> everywhere, ACC_WIDTHS = E<L>
        if uniform:
            front = _pareto(upts)
        else:
            # the DP's schedules on p's gadget_Q and the uniform layouts.  A DP point with a uniform layout's layers is
            # that layout built on gadget_Q (P2_SCHEDULE of E<L> tags): the same noise, but its plan can differ (S4a's
            # rule: E<L> layers ran blocked only if L <= L_Q; since R4-3b an E<L> layer with L < L_Q takes the type step
            # checked at D = L_Q).  Of the two builds the cheaper stays (on a tie the uniform one, the plain build), so
            # no layout is listed twice and no set's winner costs more than its uniform rows.
            dp = schedule_front(p, C, opts, max_k=max_k, blocks=blocks)
            ucost = {lay: c for c, _, lay, _ in upts}
            dcost = {lay: c for c, _, lay in dp if lay in ucost}
            front = _pareto([u for u in upts if not dcost.get(u[2], math.inf) < u[0] * (1 - 1e-12)]
                            + [(c, e, lay, None) for c, e, lay in dp
                               if lay not in ucost or c < ucost[lay] * (1 - 1e-12)])
        # the bracket of each front point as noise() computes it (the DP sums in another order)
        exact_br = [noise(pl if pl is not None else replace(base, schedule=lay), "p2", odd_ksaut=True).bracket
                    for _, _, lay, pl in front]
        cand = set()                       # front points within `top` of the first one each gadget admits
        for B, d, l, pk, r0 in gadgets:
            lo, hi = 0, len(front)         # the first front point the gadget admits (noise descends along the front)
            while lo < hi:
                mid = (lo + hi) // 2
                if _lp_at(r0, exact_br[mid], kappa, lut) <= target:
                    hi = mid
                else:
                    lo = mid + 1
            cand.update(range(lo, min(lo + top, len(front))))
        cands = []
        for i in sorted(cand):
            # the row's KS gadget: the shortest that admits the schedule (the cheapest under every set), of those the
            # one with the lowest p_fail; so one row per schedule, the same under every set
            best = None
            for l, group in by_l:
                ok = [x for x in ((_lp_at(r0, exact_br[i], kappa, lut), B, d) for B, d, r0 in group) if x[0] <= target]
                if ok:
                    best = (l,) + min(ok)
                    break
            if best is None:
                continue
            l, lp, B, d = best
            lay, pl = front[i][2], front[i][3]
            text, uni = schedule_text(lay, p.Q), pl is not None
            prow = replace(pl if uni else replace(base, schedule=lay), ks_qbits=ks_qbits, Bq=B, drop_q=d, tk_sigma=tk)
            c = cost_segments(prow, "p2", C, blocks=blocks)["total"]
            cands.append(((c, l, lp, text, uni), dict(key=(text, uni), p=prow, layers=lay, log2_pfail=lp, ks=(B, l, d),
                                                      uniform=uni)))
        cands.sort(key=lambda x: x[0])
        per_set[C["name"]] = [f["key"] for _, f in cands[:top]]
        for _, f in cands[:top]:
            rows.setdefault(f["key"], f)
    out = []
    for key, f in rows.items():
        pr = f["p"]
        costs = {C["name"]: cost_segments(pr, "p2", C, blocks=blocks)["total"] for C in sets}
        out.append(_engine_row(p, pr, f, target, costs, todays, per_set, sets, lut, kappa, two_key, sigma_floor,
                               ks_qbits, blocks, claim, fixed_sigma, qsigma_bits))
    out.sort(key=lambda r: (r["cost_us"][rank], r["ks"]["l"], r["log2_pfail"], r["schedule"], r["uniform"]))
    return out


def _engine_row(p, pr, f, target, costs, todays, per_set, sets, lut, kappa, two_key, sigma_floor, ks_qbits, blocks,
                claim, fixed_sigma, qsigma_bits=0) -> dict:
    """One result row of search_schedules (every value recomputed from the row's Params pr; f["uniform"]: a uniform
    layout, built with ACC_WIDTHS = E<L> and no P2_SCHEDULE; kappa and qsigma_bits also go into the cmake line)."""
    r = noise(pr, "p2", odd_ksaut=True)
    B, l, d = f["ks"]
    sig_max = _sigma_e_max(pr, target, kappa, lut) if two_key else None
    lay, uniform = f["layers"], f["uniform"]
    return dict(
        schedule=schedule_text(lay, p.Q), p2_schedule=None if uniform else schedule_text(lay, p.Q),
        uniform=uniform, layers=[dict(k=s.k, tag=s.gadget_tag(p.Q), gadget=s.gadget_str(), L=s.L, rows=s.rows,
                                      K=s.K, drop=s.drop) for s in lay],
        acc_widths=list(pr.acc_widths),
        ks=dict(at="Q'" if ks_qbits else "q", ks_qbits=ks_qbits, mod=pr.ks_mod, B=B, l=l, drop=d),
        log2_pfail=f["log2_pfail"], sigma=r.sigma, sigma_floor=sigma_floor if two_key else None,
        sigma_e_max=sig_max, E_dropped=r.E_dropped, bracket=r.bracket,
        transforms=transforms_per_msg(pr, "p2"), macs=macs_per_msg(pr, "p2") + (0 if not uniform else 4 * pr.h),
        mac_wrap_extra=mac_wrap_extra(pr), encv_per_coeff=encv_per_coeff(pr, "p2"), rows_per_coeff=rows_per_coeff(pr),
        bsk_bytes=bsk_bytes(pr, "p2"), bsk_panel_bytes=bsk_bytes(pr, "p2", word_bytes=4, blocks=blocks),
        ksk_bytes=ksk_bytes(pr), cost_us=costs,
        ratio={n: (c / todays[n]["cost"] if todays[n] else None) for n, c in costs.items()},
        winner_of=[n for n, keys in per_set.items() if keys and keys[0] == f["key"]],
        cmake=cmake_args(pr, uniform=uniform, two_key=two_key, claim=claim, target=target, sigma_e=sig_max,
                         fixed_sigma=sigma_floor if fixed_sigma else None, kappa=kappa, qsigma_bits=qsigma_bits))


CMAKE_CBD_MAX_ETA = 1024           # CMake ACC_NOISE=CBD<eta>: eta in 1..1024 (the sampler's limit)
CMAKE_UNIFORM_MAX_B = 9999         # CMake ACC_NOISE=UNIFORM<B>: B written with 1 to 4 digits


def cmake_noise_name(s2: float) -> str | None:
    """The CMake ACC_NOISE name of noise variance s2 (None: no CMake noise has it): TERNARY (0.5), then CBD<eta> with
    eta = 2 s2 in 1..1024 (variance eta/2), then UNIFORM<B> with B(B+1)/3 = s2, B in 1..9999 (values -B..B).  This order
    keeps every earlier line (CBD4 over UNIFORM2 at s2 = 2), so a UNIFORM name appears only where no CBD has the
    variance: B = 1 mod 3 (UNIFORM1, UNIFORM4, UNIFORM10 = 110/3, ...) or s2 > 512 (R4-4 part two)."""
    if s2 == 0.5:
        return "TERNARY"
    if not math.isfinite(s2) or s2 <= 0:
        return None
    eta = 2 * s2
    if eta == int(eta) and 1 <= eta <= CMAKE_CBD_MAX_ETA:
        return f"CBD{int(eta)}"
    b = int((math.sqrt(1 + 12 * s2) - 1) / 2)    # the B with B(B+1)/3 nearest below s2, then its neighbours
    for bb in (b - 1, b, b + 1):
        if 1 <= bb <= CMAKE_UNIFORM_MAX_B and bb * (bb + 1) / 3 == s2:
            return f"UNIFORM{bb}"
    return None


def cmake_args(pr: Params, *, uniform: bool = False, two_key: bool = False, claim=None, target: float = -64.0,
               sigma_e=None, fixed_sigma=None, kappa: float = 1.0, qsigma_bits: int = 0) -> list[str]:
    """CMake arguments of a configuration (the documented command lines of spec S4 3.M): PARAM, the accumulator
    preset (ACC_PARAM; ACC_Q / ACC_NOISE when no preset fits), ENABLE_P2, MSG_BITS, HAMMING / L_POS when not the
    config's, ACC_WIDTHS / AUT_WIDTHS when not the preset's, two keys (TWO_KEY, P_FAIL_CLAIM: sigma_e at claim - 2;
    TWO_KEY_SIGMA when the target is not claim - 2), the external KS (KS_QBITS; KS_BQ / KS_DROP unless the default
    gadget), P2_SCHEDULE (not for uniform rows), SELECTED_FUNC=BOOTSTRAP.
    R4-4 part two: the preset is looked up among the P1 candidates (exact (Q, s2)), then the 4b candidates
    (P4B_CANDIDATES) by s2: ACC_PARAM=VAR<s2>, with ACC_Q=<Q> when Q is not the candidate's (CMake keeps the preset's
    noise and widths and takes that Q); other noise variances get the CMake name of cmake_noise_name() with ACC_Q.
    kappa != 1 adds LUT_KAPPA (lookup tables, msg_bits >= 2) and qsigma_bits = b adds TWO_KEY_QSIGMA_BITS=b (two keys
    only, as CMake), both after the two-key arguments."""
    if qsigma_bits and not two_key:
        raise InputError(f"TWO_KEY_QSIGMA_BITS={qsigma_bits} is the floor of sigma_e of the F -> f_s switch: it needs two "
                         "keys (CMake TWO_KEY=ON)")
    n = pr.n
    base = PAPER_BASE[n]
    args = [f"-DPARAM=CONFIG_AMORTIZED_{n}"]
    preset = next((c for c in P1_CANDIDATES if c.Q == pr.Q and c.s2 == pr.s2), None)
    p4b = next((c for c in P4B_CANDIDATES if c.s2 == pr.s2), None)
    if preset is not None and preset.s2 != 0.5:
        args.append(f"-DACC_PARAM=VAR{preset.s2:g}")
        acc_w, aut_w = preset.widths, preset.widths
    elif preset is not None:                # the paper set: Q = 925,697, ternary
        acc_w, aut_w = uniform_widths(Q_PAPER, ACC_BASE_PAPER), uniform_widths(Q_PAPER, base["aut_base"])
    elif p4b is not None:                   # R4-4 4b: the preset's noise CBD(2 s2); its Q unless the row's differs
        args.append(f"-DACC_PARAM=VAR{p4b.s2:g}")
        if pr.Q != p4b.Q:
            args.append(f"-DACC_Q={pr.Q}")
        acc_w, aut_w = p4b.widths, p4b.widths
    else:
        nz = cmake_noise_name(pr.s2)
        args += [f"-DACC_Q={pr.Q}", f"-DACC_NOISE={nz}" if nz else f"-DACC_NOISE=?(s2={pr.s2:g}: no CMake noise)"]
        acc_w, aut_w = (), ()
    args.append("-DENABLE_P2=ON")
    if pr.msg_bits > 1:
        args.append(f"-DMSG_BITS={pr.msg_bits}")
    if pr.h != base["h"]:
        args.append(f"-DHAMMING={pr.h}")
    if pr.l_pos != base["l_pos"]:
        args.append(f"-DL_POS={pr.l_pos}")
    if tuple(pr.acc_widths) != tuple(acc_w):
        args.append(f"-DACC_WIDTHS={','.join(map(str, pr.acc_widths))}")
    if tuple(pr.aut_widths) != tuple(aut_w):
        args.append(f"-DAUT_WIDTHS={','.join(map(str, pr.aut_widths))}")
    if two_key:
        args.append("-DTWO_KEY=ON")
        if claim is not None:
            args.append(f"-DP_FAIL_CLAIM={claim}")
        if fixed_sigma is not None:
            args.append(f"-DTWO_KEY_SIGMA={fixed_sigma:g}")
        elif (claim is None or target != claim - 2) and sigma_e and sigma_e >= 1:
            args.append(f"-DTWO_KEY_SIGMA={math.floor(sigma_e * 100) / 100:.2f}")
    elif claim is not None:
        args.append(f"-DP_FAIL_CLAIM={claim}")
    if kappa != 1 and pr.msg_bits >= 2:
        args.append(f"-DLUT_KAPPA={kappa:g}")
    if qsigma_bits:
        args.append(f"-DTWO_KEY_QSIGMA_BITS={qsigma_bits}")
    if pr.ks_qbits:
        args.append(f"-DKS_QBITS={pr.ks_qbits}")
        if (pr.Bq, pr.drop_q) != raised_gadget(pr.ks_qbits):
            args += [f"-DKS_BQ={pr.Bq}", f"-DKS_DROP={pr.drop_q}"]
    elif (pr.Bq, pr.drop_q) != (base["Bq"], base["drop_q"]):
        args += [f"-DKS_BQ={pr.Bq}", f"-DKS_DROP={pr.drop_q}"]
    if not uniform and pr.schedule is not None:
        args.append(f"-DP2_SCHEDULE={schedule_text(pr.schedule, pr.Q)}")
    return args + ["-DSELECTED_FUNC=BOOTSTRAP"]


# ---------------------------------------------------------------------------
# Rejection sampling: exact p_acc
# ---------------------------------------------------------------------------

@lru_cache(maxsize=None)
def pacc_counts(n: int, R: int, h_max: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Exact acceptance counts of the keygen rejection rule for every h = 0..h_max.

    Positions p_0 > p_1 > ... > p_{h-1} >= 0 of the h nonzero coefficients; gaps
    d_i = p_i - p_{i+1} (i < h-1) and d_{h-1} = p_{h-1}.  The key is accepted iff every
    d_i < R (C++ AmortizedScheme::gen_sk_key, including the last term).  Since p_0 = sum(d),
    h-subsets of [0, n) correspond one-to-one to tuples with d_0..d_{h-2} >= 1,
    d_{h-1} >= 0 and sum(d) <= n-1, hence
        count(h) = #{d_0..d_{h-2} in [1, R-1], d_{h-1} in [0, R-1] : sum(d) <= n-1}.
    Computed with prefix-sum convolutions over s = partial sum, O(h_max * n) big-int ops.
    Returns (with_last, without_last); the second drops the condition on d_{h-1}.
    """
    F = [1] + [0] * (n - 1)                      # ways for the first j gaps to sum to s
    w_last = [min(R, n - s) for s in range(n)]   # d_{h-1} in [0, R-1] with s + d <= n-1
    w_free = [n - s for s in range(n)]           # d_{h-1} in [0, n-1-s]
    r = min(R, n)
    with_last, without_last = [1], [1]
    for h in range(1, h_max + 1):
        with_last.append(sum(map(mul, F, w_last)))
        without_last.append(sum(map(mul, F, w_free)))
        if h < h_max:                            # one more gap in [1, R-1]
            P = list(accumulate(F))              # newF[s] = P[s-1] - P[s-R]
            F = [0] + P[:r - 1] + [x - y for x, y in zip(P[r - 1:n - 1], P)]
    return tuple(with_last), tuple(without_last)


def pacc(n: int, h: int, R: int) -> tuple[int, int, int]:
    """(accepted, accepted without the last-term rule, C(n, h))."""
    w, wo = pacc_counts(n, R, h)
    return w[h], wo[h], math.comb(n, h)


def delta_bits(count: int, total: int) -> float:
    """delta = -log2(count / total) for big integers 0 <= count <= total.

    For count / total > 1/2 the difference log2(total) - log2(count) cancels catastrophically
    (p_acc close to 1), so the deficit (total - count) / total is formed in exact integer
    arithmetic (int / int is correctly rounded) and delta = -log1p(-deficit) / ln 2.  Otherwise
    delta >= 1 and the difference of the two logarithms is accurate."""
    if count == 0:
        return math.inf
    if 2 * count > total:
        return -math.log1p(-((total - count) / total)) / math.log(2)
    return math.log2(total) - math.log2(count)


# ---------------------------------------------------------------------------
# Param.h reader (optional; the C++ code is the source of truth for its own configs)
# ---------------------------------------------------------------------------

DEFAULT_PARAM_H = Path(__file__).resolve().parent.parent / "include" / "Param.h"


# R4-1: Q' = ks_mod_for_bits(b) and the default gadget at Q' (ks_default_base(b), ks_default_drop(b)).
# include/Param.h is the one source of truth: its "case <b>: return <value>;" lines are parsed here and
# no copy of the table is kept in this script. eval/lut/twokey/estimator-inputs/selftest --param-h X
# read it from X instead (set_param_h).
KS_TABLE_FUNCS = ("ks_mod_for_bits", "ks_default_base", "ks_default_drop")
_param_h_path = DEFAULT_PARAM_H


@dataclass(frozen=True)
class KsTable:
    """The R4-1 table of a Param.h: Q' = mod[b], default gadget at Q' (base[b], drop[b])."""

    path: str
    mod: dict
    base: dict
    drop: dict


def set_param_h(path) -> None:
    """Read the R4-1 table (Params.ks_mod, the default gadget) from this Param.h from now on."""
    global _param_h_path
    _param_h_path = Path(path)


@lru_cache(maxsize=None)
def _ks_table_at(path: str) -> KsTable:
    text = Path(path).read_text()
    vals = {}
    for fn in KS_TABLE_FUNCS:
        m = re.search(rf"^inline\s+uint64_t\s+{fn}\s*\(\s*int\s+\w+\s*\)\s*\{{(.*?)^\}}", text, re.M | re.S)
        if not m:
            raise ValueError(f"{path}: no 'inline uint64_t {fn}(int b)' (the R4-1 table of include/Param.h)")
        cases = re.findall(r"^\s*case\s+(\d+)\s*:\s*return\s+(\d+)\s*;", m.group(1), re.M)
        if not cases:
            raise ValueError(f"{path}: {fn}() has no 'case <b>: return <value>;' line")
        vals[fn] = {int(b): int(v) for b, v in cases}
    if len({tuple(sorted(t)) for t in vals.values()}) != 1:
        raise ValueError(f"{path}: {', '.join(KS_TABLE_FUNCS)} list different values of b")
    return KsTable(path, *(vals[fn] for fn in KS_TABLE_FUNCS))


def ks_table(path=None) -> KsTable:
    """The R4-1 table of `path`, or of the Param.h selected by set_param_h() (default: the one next to
    this script, include/Param.h)."""
    return _ks_table_at(str(path if path is not None else _param_h_path))


def raised_gadget(b: int, path=None) -> tuple[int, int]:
    """(B', drop') of the default gadget at Q' for KS_QBITS = b (raises for a b outside the table)."""
    tab = ks_table(path)
    if b not in tab.base:
        raise InputError(f"KS_QBITS = {b} is not in the Q' table of {tab.path} (b = {min(tab.base)}..{max(tab.base)})")
    return tab.base[b], tab.drop[b]


def _c_int(expr: str) -> int | None:
    """Integer value of a simple C constant expression: 925697, 1ULL<<4, (1ULL << 4)."""
    e = re.sub(r"(?<=\d)(?:ULL|ull|UL|ul|LL|ll|U|u|L|l)\b", "", expr.strip())
    m = re.fullmatch(r"\(?\s*(\d+)\s*<<\s*(\d+)\s*\)?", e)
    if m:
        return int(m.group(1)) << int(m.group(2))
    return int(e) if re.fullmatch(r"\(?\s*\d+\s*\)?", e) else None


def _strip_comment(s: str) -> str:
    return re.sub(r"//.*$", "", s).strip()


def _pp_condition(cond: str, macros: dict[str, str]) -> bool:
    """Evaluate a preprocessor condition made of defined(X), !, &&, ||, parentheses and numbers
    (anything else, e.g. comparisons, raises ValueError instead of being misread)."""
    if re.sub(r"\|\||&&|[!()\w\s]", "", cond):
        raise ValueError(f"unsupported #if expression {cond!r}")
    toks = re.findall(r"defined\s*\(\s*\w+\s*\)|defined\s+\w+|\|\||&&|!|\(|\)|\w+", cond)
    pos = 0

    def take():
        nonlocal pos
        pos += 1
        return toks[pos - 1]

    def atom() -> bool:
        t = take()
        if t == "!":
            return not atom()
        if t == "(":
            v = disj()
            take()                                  # ')'
            return v
        m = re.fullmatch(r"defined\s*\(?\s*(\w+)\s*\)?", t)
        if m:
            return m.group(1) in macros
        return bool(_c_int(macros.get(t, t)) or 0)

    def conj() -> bool:
        v = atom()
        while pos < len(toks) and toks[pos] == "&&":
            take()
            v = atom() and v
        return v

    def disj() -> bool:
        v = conj()
        while pos < len(toks) and toks[pos] == "||":
            take()
            v = conj() or v
        return v

    result = disj()
    if pos != len(toks):
        raise ValueError(f"cannot parse #if expression {cond!r}")
    return result


def preprocess_c(path, defines: dict[str, str]) -> tuple[dict[str, str], dict[str, str]]:
    """Tiny preprocessor for Param.h: follows #if/#ifdef/#ifndef/#elif/#else/#endif for the
    given -D defines and returns (macros, initializers of `static <type> name = value;`)
    of the active branches.  Enough for Param.h, not a general C preprocessor."""
    return preprocess_lines(Path(path).read_text().splitlines(), defines)


def preprocess_lines(lines, defines: dict[str, str]) -> tuple[dict[str, str], dict[str, str]]:
    macros, values = dict(defines), {}
    stack: list[list[bool]] = []                    # [parent active, branch taken, active]
    active = True
    for raw in lines:
        m = re.match(r"\s*#\s*(\w+)\s*(.*)$", raw)
        if m:
            d, rest = m.group(1), _strip_comment(m.group(2))
            if d in ("if", "ifdef", "ifndef"):
                cond = active and (_pp_condition(rest, macros) if d == "if" else (rest in macros) == (d == "ifdef"))
                stack.append([active, cond, cond])
            elif d == "elif":
                fr = stack[-1]
                fr[2] = fr[0] and not fr[1] and _pp_condition(rest, macros)
                fr[1] = fr[1] or fr[2]
            elif d == "else":
                fr = stack[-1]
                fr[2], fr[1] = fr[0] and not fr[1], True
            elif d == "endif":
                stack.pop()
            elif active and d == "define":
                name, _, val = rest.partition(" ")
                macros[name] = val.strip()
            elif active and d == "undef":
                macros.pop(rest, None)
            elif active and d == "error":
                raise ValueError(f"#error {rest}")
            active = stack[-1][2] if stack else True
            continue
        if active:
            m = re.match(r"\s*static\s+[\w:<>, ]+?\s+(\w+)\s*=\s*(.+?);", _strip_comment(raw))
            if m:
                values[m.group(1)] = m.group(2).strip()
    return macros, values


def _expand(s: str, macros: dict[str, str]) -> str:
    """Repeatedly substitute object-like macros in s."""
    for _ in range(16):
        new = re.sub(r"\b[A-Za-z_]\w*\b", lambda m: macros.get(m.group(0)) or m.group(0), s)
        if new == s:
            break
        s = new
    return s


def _noise_variance(init: str) -> float:
    """Variance of a NoiseDist initializer {KIND, param}: ternary 0.5, uniform -B..B B(B+1)/3, CBD eta/2."""
    m = re.search(r"(TERNARY|UNIFORM|CBD|\(\s*\d+\s*\))\s*,\s*(\d+)", init)
    if not m:
        raise ValueError(f"cannot parse noise distribution {init!r}")
    kind = m.group(1).strip("() ")
    kind = {"0": "TERNARY", "1": "UNIFORM", "2": "CBD"}.get(kind, kind)
    b = int(m.group(2))
    return {"TERNARY": 0.5, "UNIFORM": b * (b + 1) / 3, "CBD": b / 2}[kind]


def params_from_param_h(path, config: str, defines=()) -> Params:
    """Params of one amortized config of Param.h; `defines` are extra -D flags ('NAME' or
    'NAME=VALUE'), e.g. ACC_PARAM_VAR8 or KS_PARAM_SHORT.  Understands both the original
    layout (amortized_bQ / amortized_bA) and explicit width lists (acc/aut_gadget_widths).
    R4-1: KS_QBITS_OVERRIDE=b (CMake -DKS_QBITS=b) sets ks_qbits; without KS_BQ_OVERRIDE the default
    gadget at Q' of the Param.h table is injected as KS_BQ_OVERRIDE/KS_DROP_OVERRIDE, which selects
    the same values as Param.h's own KS_QBITS_OVERRIDE branch."""
    d = {config: ""}
    text = Path(path).read_text()
    code = re.sub(r"/\*.*?\*/", " ", "\n".join(_strip_comment(s) for s in text.splitlines()), flags=re.S)
    for x in defines:
        name, _, val = x.partition("=")
        d[name] = val
        if not re.search(rf"\b{re.escape(name)}\b", code):
            # CMake option names are not the macros Param.h tests (e.g. KS_BQ -> KS_BQ_OVERRIDE)
            print(f"warning: -D {name} is not used by {path} and has no effect; Param.h tests macros such as "
                  f"KS_BQ_OVERRIDE/KS_DROP_OVERRIDE, HAMMING_OVERRIDE, LPOS_OVERRIDE (eval also has --Bq/--drop)"
                  + ("; -DKS_QBITS=b is -D KS_QBITS_OVERRIDE=b (or eval --ks-qbits b)" if name == "KS_QBITS" else ""),
                  file=sys.stderr)
    if "KS_QBITS_OVERRIDE" in d:
        if "KS_PARAM_SHORT" in d:   # CMake refuses this pair (Param.h would silently take the KS_QBITS branch)
            raise ValueError("KS_QBITS_OVERRIDE and KS_PARAM_SHORT (a gadget at q) do not go together: give "
                             "KS_BQ_OVERRIDE/KS_DROP_OVERRIDE for the gadget at Q', or neither for the default gadget")
        b = _c_int(d["KS_QBITS_OVERRIDE"])
        if b is None:
            raise ValueError(f"KS_QBITS_OVERRIDE = {d['KS_QBITS_OVERRIDE']!r} is not an integer")
        if "KS_BQ_OVERRIDE" not in d:
            d["KS_BQ_OVERRIDE"], d["KS_DROP_OVERRIDE"] = map(str, raised_gadget(b, path))
    macros, vals = preprocess_c(path, d)

    def num(name, default=None):
        if name not in vals:
            if default is None:
                raise ValueError(f"{name} not found for {config} {list(defines)}")
            return default
        v = _c_int(_expand(vals[name], macros))
        if v is None:
            raise ValueError(f"{name} = {vals[name]!r} is not an integer constant")
        return v

    def widths(name, base_name):
        if name in vals:
            return tuple(int(t) for t in re.findall(r"\d+", _expand(vals[name], macros)))
        return uniform_widths(num("Q"), num(base_name))

    if num("amortized_dropQ", 0) or num("amortized_dropA", 0):
        raise ValueError("approximate accumulator/automorphism gadgets are not modelled")
    s2 = _noise_variance(_expand(vals["acc_noise"], macros)) if "acc_noise" in vals else 0.5
    return Params(name=" ".join([config, *defines]), n=num("n"), q=num("q"), h=num("hamming"), l_pos=num("l_pos"),
                  Q=num("Q"), s2=s2, acc_widths=widths("acc_gadget_widths", "amortized_bQ"),
                  aut_widths=widths("aut_gadget_widths", "amortized_bA"), Bq=num("amortized_bq"),
                  drop_q=num("amortized_dropq", 0), N=num("N"), ks_qbits=num("ks_qbits", 0))


# ---------------------------------------------------------------------------
# Doc-vs-computed report
# ---------------------------------------------------------------------------

def parse_doc(doc: str) -> tuple[float, int]:
    """Doc value as printed -> (value, number of decimals).  '5,437', '2^-70.1', '~39', '0.954'."""
    s = doc.replace(",", "").replace("~", "").strip()
    if s.startswith("2^"):
        s = s[2:]
    return float(s), (len(s.split(".", 1)[1]) if "." in s else 0)


def within(kind: str, doc: str, value) -> bool:
    """Tolerance rules: sigma within 0.1 %; log2 p_fail within max(0.15, half a unit of the
    doc's last digit); 'round' within half a unit of the doc's last digit; 'exact' equal."""
    if kind == "bool":
        return bool(value) == (doc.strip().lower() == "yes")
    d, dec = parse_doc(doc)
    half = 0.5 * 10.0 ** -dec
    if kind == "exact":
        return value == d
    if kind == "round":
        return abs(value - d) <= half * (1 + 1e-9)
    if kind == "sigma":
        return abs(value - d) <= 1e-3 * abs(d)
    if kind == "log2p":
        return abs(value - d) <= max(0.15, half) * (1 + 1e-9)
    raise ValueError(kind)


def show(kind: str, doc: str, value) -> str:
    if kind == "bool":
        return "yes" if value else "no"
    if kind == "exact":
        return f"{int(value):,}"
    if kind == "sigma":
        return f"{value:,.1f}"
    if kind == "log2p":
        return f"2^{value:.2f}"
    return f"{value:.{parse_doc(doc)[1] + 2}f}"


def print_table(headers, rows, out=None) -> None:
    out = out or sys.stdout
    rows = [[str(c) for c in r] for r in rows]
    w = [max([len(h)] + [len(r[i]) for r in rows]) for i, h in enumerate(headers)]
    print("| " + " | ".join(h.ljust(w[i]) for i, h in enumerate(headers)) + " |", file=out)
    print("|" + "|".join("-" * (x + 2) for x in w) + "|", file=out)
    for r in rows:
        print("| " + " | ".join(c.ljust(w[i]) for i, c in enumerate(r)) + " |", file=out)


class Report:
    """Collects doc-vs-computed checks grouped in sections.

    status: OK / ALT / MISMATCH for required checks (ALT: the doc value is reproduced only
    under an alternative assumption that is named in the note), ok / alt / DIFFERS for
    remarks (reported, never part of the exit code)."""

    def __init__(self) -> None:
        self.blocks: list[tuple[str, list]] = []
        self.checks: list[dict] = []

    def section(self, title: str) -> None:
        self.blocks.append((title, []))

    def info(self, text: str) -> None:
        self.blocks[-1][1].append(("info", text))

    def table(self, headers, rows) -> None:
        self.blocks[-1][1].append(("table", (headers, rows)))

    def check(self, item: str, doc: str, value, kind: str, *, required: bool = True,
              note: str = "", alt: tuple | None = None) -> bool:
        ok = within(kind, doc, value)
        if ok:
            status = "OK" if required else "ok"
        elif alt is not None and within(kind, doc, alt[0]):
            status = "ALT" if required else "alt"
            note = (note + "; " if note else "") + f"doc reproduced with {alt[1]}: {show(kind, doc, alt[0])}"
        else:
            status = "MISMATCH" if required else "DIFFERS"
        row = dict(section=self.blocks[-1][0], item=item, doc=doc, computed=show(kind, doc, value),
                   kind=kind, required=required, status=status, note=note,
                   value=bool(value) if kind == "bool" else value)
        self.checks.append(row)
        self.blocks[-1][1].append(("check", row))
        return ok

    def render(self, out=None) -> None:
        out = out or sys.stdout
        for title, entries in self.blocks:
            print(f"\n== {title} ==", file=out)
            buf: list[dict] = []
            for kind, payload in entries + [("end", None)]:
                if kind == "check":
                    buf.append(payload)
                    continue
                if buf:
                    print_table(["item", "doc", "computed", "match", "note"],
                                [[c["item"], c["doc"], c["computed"], c["status"], c["note"]] for c in buf], out)
                    buf = []
                if kind == "info":
                    print(payload, file=out)
                elif kind == "table":
                    print_table(*payload, out=out)

    def finish(self, strict: bool = False, as_json: bool = False) -> int:
        req = [c for c in self.checks if c["required"]]
        rem = [c for c in self.checks if not c["required"]]
        cnt = {s: sum(c["status"] == s for c in req) for s in ("OK", "ALT", "MISMATCH")}
        rcnt = {s: sum(c["status"] == s for c in rem) for s in ("ok", "alt", "DIFFERS")}
        failed = cnt["MISMATCH"] + (cnt["ALT"] if strict else 0)
        code = 0 if failed == 0 else 1
        if as_json:
            json.dump(dict(checks=self.checks, required=cnt, remarks=rcnt, strict=strict, exit_code=code),
                      sys.stdout, indent=1, ensure_ascii=False)
            print()
            return code
        self.render()
        print("\n== Summary ==")
        print(f"required checks: {len(req)}  OK {cnt['OK']}  ALT {cnt['ALT']}  MISMATCH {cnt['MISMATCH']}")
        print(f"remarks        : {len(rem)}  consistent {rcnt['ok']}  alt {rcnt['alt']}  differ {rcnt['DIFFERS']}")
        for label, rows in (("ALT (doc value reproduced only under another assumption)",
                             [c for c in self.checks if c["status"] in ("ALT", "alt")]),
                            ("MISMATCH", [c for c in req if c["status"] == "MISMATCH"]),
                            ("DIFFERS (remarks)", [c for c in rem if c["status"] == "DIFFERS"])):
            if rows:
                print(f"{label}:")
                for c in rows:
                    print(f"  - [{c['section'].split(' ')[0]}] {c['item']}: doc {c['doc']}, computed {c['computed']}"
                          + (f" ({c['note']})" if c["note"] else ""))
        print(f"exit code {code}" + ("  (--strict: ALT counts as failure)" if strict else
                                     "  (ALT counts as reproduced; use --strict to fail on ALT)"))
        return code


# ---------------------------------------------------------------------------
# Helpers for the tables
# ---------------------------------------------------------------------------

def explain_by_base_gadget(pairs, model: str, bases=KS_BASES, **kw) -> list[tuple]:
    """External-KS gadgets (B_q, drop) under which every (params, doc log2 p_fail) pair of
    `pairs` is reproduced.  Returns [(B_q, drop, l_q, [log2 p_fail...]), ...]."""
    p0 = pairs[0][0]
    hits = []
    for B in bases:
        for drop in range((p0.ks_mod - 1).bit_length()):
            vals = [noise(replace(p, Bq=B, drop_q=drop), model, **kw).log2_pfail for p, _ in pairs]
            if all(within("log2p", d, v) for (_, d), v in zip(pairs, vals)):
                hits.append((B, drop, gadget_len(p0.ks_mod, B, drop), vals))
    return hits


def pfail_checks(rep: Report, entries, model: str, **kw) -> None:
    """entries: [(item, params, doc)], all with the same base ring.  If a doc value is not
    reproduced, search for one external-KS gadget that reproduces all of them (-> ALT)."""
    vals = [noise(p, model, **kw).log2_pfail for _, p, _ in entries]
    alt_vals, alt_desc = None, None
    if not all(within("log2p", d, v) for (_, _, d), v in zip(entries, vals)):
        hits = explain_by_base_gadget([(p, d) for _, p, d in entries], model, **kw)
        if hits:
            p0 = entries[0][1]
            alt_vals = hits[0][3]
            alt_desc = ("external KS gadget (B_q,l_q,drop)=" + " or ".join(f"({B},{l},{dr})" for B, dr, l, _ in hits)
                        + f" instead of ({p0.Bq},{p0.l_q},{p0.drop_q})")
    for i, ((item, p, d), v) in enumerate(zip(entries, vals)):
        rep.check(item, d, v, "log2p", alt=(alt_vals[i], alt_desc) if alt_vals else None)


def min_digits(n: int, s2: float, model: str, target: float, Ls=range(2, 11), **kw):
    """Smallest number of balanced accumulator digits meeting log2 p_fail <= target."""
    for L in Ls:
        p = p1_params(n, s2, L=L)
        v = noise(p, model, **kw).log2_pfail
        if v <= target:
            return L, p, v
    return None


def ks_gadgets(p: Params, bases=None):
    """External-KS gadgets (B, drop) to search for p: drop over the bits of ks_mod (q, or Q' in raised
    mode); bases KS_BASES, plus 64..1024 at Q' (R4-1), where at most KS_MAX_L_RAISED digits are kept."""
    for B in bases or (KS_BASES_RAISED if p.ks_qbits else KS_BASES):
        for drop in range((p.ks_mod - 1).bit_length()):
            if not p.ks_qbits or gadget_len(p.ks_mod, B, drop) <= KS_MAX_L_RAISED:
                yield B, drop


def min_lq(p: Params, model: str, target: float, bases=None, **kw):
    """Smallest external-KS gadget length l_q (over B_q and drop, see ks_gadgets) meeting the target.
    Returns (l_q, B_q, drop, log2 p_fail) of the best option at that l_q, or None."""
    best = None
    for B, drop in ks_gadgets(p, bases):
        pp = replace(p, Bq=B, drop_q=drop)
        v = noise(pp, model, **kw).log2_pfail
        if v <= target and (best is None or (pp.l_q, v) < (best[0], best[3])):
            best = (pp.l_q, B, drop, v)
    return best


def min_lq_lut(p: Params, model: str, target: float, kappa: float = 1.0, bases=None, **kw):
    """P3-C: smallest external-KS gadget length l_q meeting the LUT target (see min_lq)."""
    best = None
    for B, drop in ks_gadgets(p, bases):
        pp = replace(p, Bq=B, drop_q=drop)
        v = noise(pp, model, **kw).log2_pfail_lut(kappa)
        if v <= target and (best is None or (pp.l_q, v) < (best[0], best[3])):
            best = (pp.l_q, B, drop, v)
    return best


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------

def _tables_baseline(rep: Report) -> None:
    rep.section("現況基準 baseline (paper sets, current code)")
    doc = {2048: ("7", "7", "368", "2,208", "9.3", "1.35", "2^-64.2"),
           4096: ("8", "5", "320", "1,920", "9.4", "1.28", "2^-64.4"),
           8192: ("4", "5", "286", "1,716", "9.4", "1.17", "2^-64.5")}
    for n in NS_DOC:
        p, m = paper_params(n), PAPER_DATA[n]
        lq, laut, ep, tr, us, slow, pf = doc[n]
        rep.check(f"n={n} l_q of base gadget (B_q={p.Bq}, drop={p.drop_q})", lq, p.l_q, "exact")
        rep.check(f"n={n} l_aut of automorphism gadget (B_aut={2 ** p.aut_widths[0]})", laut, p.L_aut, "exact")
        rep.check(f"n={n} external products/msg h(l_pos+1)", ep, ext_products_per_msg(p), "exact")
        rep.check(f"n={n} transforms/msg legacy h(l_pos+1)(L_Q+1)", tr, transforms_per_msg(p, "legacy"), "exact")
        rep.check(f"n={n} us per external product ({m['ms']} ms / EPs)", us,
                  1000 * m["ms"] / ext_products_per_msg(p), "round")
        rep.check(f"n={n} slowdown vs GP25 ({m['ms']} / {m['gp25_ms']} ms)", slow, m["ms"] / m["gp25_ms"], "round")
        rep.check(f"n={n} predicted p_fail, paper model", pf, noise(p, "paper").log2_pfail, "log2p")
    rep.info("Key sizes (raw = 8-byte words, no container overhead; the paper's MB are MiB measured with "
             "sizeof(Poly) and vector headers, ~1% more):")
    rows = []
    for n in NS_DOC:
        p, m = paper_params(n), PAPER_DATA[n]
        b, k = bsk_bytes(p, "legacy") / MIB, ksk_bytes(p, 8) / MIB
        rows.append([n, f"{b:.2f}", f"{m['bsk_mb']:.2f}", f"{m['bsk_mb'] / b:.4f}", f"{k:.2f}", f"{m['ksk_mb']:.2f}",
                     f"{m['ksk_mb'] / k:.4f}", f"{ksk_aut_bytes(p) / 1024:.0f} KiB"])
    rep.table(["n", "BSK raw MiB", "BSK paper", "ratio", "KSK raw MiB", "KSK paper", "ratio", "ksk_aut raw"], rows)


def _tables_p0c(rep: Report) -> None:
    rep.section("P0-C noise model: paper upper bound vs corrected (paper sets)")
    doc = {1024: ("5,437", "5,187", "0.954", "0.956", "2^-70.1"),
           2048: ("6,450", "5,916", "0.917", "0.911", "2^-75.7"),
           4096: ("12,874", "9,986", "0.776", "0.756", "2^-105.1"),
           8192: ("39,223", "31,386", "0.800", "0.781", "2^-99.0")}
    rows = []
    for n in NS_ALL:
        p = paper_params(n)
        a, c = noise(p, "paper"), noise(p, "corrected")
        sp, sc, r, rm, pf = doc[n]
        meas = PAPER_DATA[n]["pfail_meas"]
        rep.check(f"n={n} sigma, paper model", sp, a.sigma, "sigma")
        rep.check(f"n={n} sigma, corrected model", sc, c.sigma, "sigma")
        rep.check(f"n={n} corrected / paper", r, c.sigma / a.sigma, "round")
        rep.check(f"n={n} measured / paper (sigma from measured p_fail 2^{meas})", rm,
                  sigma_from_log2_pfail(p.q, meas) / a.sigma, "round")
        rep.check(f"n={n} p_fail, corrected model", pf, c.log2_pfail, "log2p")
        rows.append([n, f"{a.scale:.4f}", f"{a.n_ep}x{a.dE_ep:,.0f}", f"{a.n_aut}x{a.E_ksaut:,.0f}",
                     f"{a.E_br:,.0f}", f"{c.E_br:,.0f}", f"{c.E_ks:,.0f}", f"{c.E_ms:,.0f}"])
    rep.info("Noise terms (paper set): bracket = E_ACC0 + #ep*dE_ep + #aut*E_ksaut; corrected: #aut = 1")
    rep.table(["n", "(q/Q)^2", "#ep x dE_ep", "paper #aut x E_ksaut", "paper (q/Q)^2 br", "corr. (q/Q)^2 br",
               "E_ks", "E_ms"], rows)


def p1_table_params(n: int, s2: float) -> Params:
    """Params of a P1 table row: aut widths = acc widths, except for the current setup (s2 = 0.5,
    Q = 925,697), which keeps the paper's automorphism gadget (n = 2048: B_aut = 8, [3]x7;
    n = 4096 / 8192: [4]x5), i.e. the actual current parameters."""
    return p1_params(n, s2, aut_widths=paper_params(n).aut_widths if s2 == 0.5 else None)


def _tables_p1(rep: Report) -> None:
    rep.section("P1 accumulator candidates (corrected model, base gadget unchanged, aut widths = acc widths; "
                "s2=0.5 = current set with the paper aut gadget)")
    doc_log2Q = {0.5: "19.82", 2.0: "22.34", 4.0: "23.49", 8.0: "24.60"}
    doc_pf = {0.5: ("2^-76", "2^-105", "2^-99"), 2.0: ("2^-66", "2^-89", "2^-86"),
              4.0: ("2^-97", "2^-144", "2^-128"), 8.0: ("2^-110", "2^-170", "2^-146")}
    for c in P1_CANDIDATES:
        rep.check(f"s2={c.s2:g} log2 Q (Q={c.Q:,})", doc_log2Q[c.s2], math.log2(c.Q), "round")
        rep.check(f"s2={c.s2:g} Q prime and Q = 1 mod 2048", "yes", ntt_friendly(c.Q, N_ACC), "bool")
        rep.check(f"s2={c.s2:g} widths {fmt_widths(c.widths)} = balanced split of Q", "yes",
                  c.widths == balanced_widths(c.Q, len(c.widths)), "bool")
    for i, n in enumerate(NS_DOC):
        entries = []
        for c in P1_CANDIDATES:
            p = p1_table_params(n, c.s2)
            aut = f" (paper aut {fmt_widths(p.aut_widths)})" if c.s2 == 0.5 else ""
            entries.append((f"n={n} p_fail s2={c.s2:g} Q={c.Q:,}{aut}", p, doc_pf[c.s2][i]))
        pfail_checks(rep, entries, "corrected")
    for n, d5, d4 in ((2048, "1,840", "1,472"), (4096, "1,600", "1,280"), (8192, "1,430", "1,144")):
        rep.check(f"n={n} transforms/msg after P0-A, 5 digits", d5, transforms_per_msg(paper_params(n), "p0a"), "exact")
        rep.check(f"n={n} transforms/msg after P0-A + P1, 4 digits", d4,
                  transforms_per_msg(p1_params(n, 8.0), "p0a"), "exact")

    rep.section("P1 short KS (s2=8: l_q 7->5, 8->5, 4->3)")
    doc_sk = {2048: ("5", "2^-67", "80"), 4096: ("5", "2^-110", "160"), 8192: ("3", "2^-70", "192")}
    for n in NS_DOC:
        p = p1_params(n, 8.0, short_ks=True)
        lq, pf, ksk = doc_sk[n]
        rep.check(f"n={n} l_q of short-KS gadget (B_q,drop)=({p.Bq},{p.drop_q})", lq, p.l_q, "exact")
        rep.check(f"n={n} short-KS p_fail", pf, noise(p).log2_pfail, "log2p")
        rep.check(f"n={n} short-KS KSK MiB (N l_q n 8-byte words)", "~" + ksk, ksk_bytes(p, 8) / MIB, "round")
    rep.info("All external-KS gadgets with the short-KS l_q (s2=8, corrected); * = closest to the doc:")
    rows = []
    for n in NS_DOC:
        p = p1_params(n, 8.0, short_ks=True)
        d = parse_doc(doc_sk[n][1])[0]
        opts = []
        for B in KS_BASES:
            for drop in range((p.q - 1).bit_length()):
                if gadget_len(p.q, B, drop) == p.l_q:
                    v = noise(replace(p, Bq=B, drop_q=drop)).log2_pfail
                    opts.append((abs(v - d), B, drop, v))
        opts.sort()
        rows.append([n, doc_sk[n][1], " ".join(f"{'*' if k == 0 else ''}({B},{dr}):{v:.2f}"
                                              for k, (_, B, dr, v) in enumerate(opts))])
    rep.table(["n", "doc", "(B_q,drop):log2 p_fail for every gadget with that l_q"], rows)

    rep.section("P1 remarks")
    for c in P1_CANDIDATES:
        best = min(noise(p1_params(n, c.s2, L=3)).log2_pfail for n in NS_DOC)
        rep.check(f"s2={c.s2:g}: 3 digits {fmt_widths(balanced_widths(c.Q, 3))} never reach 2^-64", "yes",
                  best > -64, "bool", required=False, note=f"best of n=2048/4096/8192: 2^{best:.1f}")
    v8 = [noise(p1_params(n, 8.0)).log2_pfail for n in NS_DOC]
    rep.check("s2=8 meets 2^-100 for all three n", "yes", max(v8) <= -100, "bool", required=False,
              note="/".join(f"{v:.1f}" for v in v8))
    rep.check("BSK with 4 digits / BSK with 5 digits (doc: about 80%)", "0.8",
              bsk_bytes(p1_params(2048, 8.0), "p0a") / bsk_bytes(paper_params(2048), "p0a"), "round", required=False)


def _tables_p2(rep: Report) -> None:
    rep.section("P2 2-bit selection (on P0-A + P0-B + P1, 4 digits, base gadget unchanged)")
    doc = {2048: dict(bits="8", layers="4", tr="736", pf4="2^-66", pf8="2^-78", encv="27", encv0="8", bsk="~39",
                      mac="2,944", mac0="1,840"),
           4096: dict(bits="10", layers="5", tr="640", pf4="2^-70", pf8="2^-81", encv="34", encv0="10", bsk="~34",
                      mac="2,560", mac0="1,600"),
           8192: dict(bits="11", layers="6", tr="624", pf4="2^-89", pf8="2^-106", encv="35", encv0="11", bsk="~29",
                      mac="2,184", mac0="1,430")}
    for n in NS_DOC:
        d, p = doc[n], p1_params(n, 8.0)
        a, b = p.layers
        rep.check(f"n={n} bits l_pos+1", d["bits"], p.bits, "exact")
        rep.check(f"n={n} layers a+b (a={a}, b={b})", d["layers"], a + b, "exact")
        rep.check(f"n={n} transforms/msg h(a+b)L_Q", d["tr"], transforms_per_msg(p, "p2"), "exact")
        pfail_checks(rep, [(f"n={n} P2 p_fail s2=4 Q=11,778,049", p1_params(n, 4.0), d["pf4"]),
                           (f"n={n} P2 p_fail s2=8 Q=25,417,729", p1_params(n, 8.0), d["pf8"])], "p2")
        rep.check(f"n={n} EncV per nonzero coefficient, P2", d["encv"], encv_per_coeff(p, "p2"), "exact")
        rep.check(f"n={n} EncV per nonzero coefficient, current", d["encv0"], encv_per_coeff(p, "legacy"), "exact")
        raw = bsk_bytes(p, "p2") / MIB
        scaled = PAPER_DATA[n]["bsk_mb"] * encv_per_coeff(p, "p2") / encv_per_coeff(p, "legacy") * p.L_Q / 5
        rep.check(f"n={n} BSK MB, P2 (paper BSK x EncV ratio x 4/5)", d["bsk"], scaled, "round",
                  note=f"raw h*EncV*L_Q*N*8 B = {raw:.2f} MiB")
        rep.check(f"n={n} pointwise MACs/msg, P2 h(16a+L_Q b)", d["mac"], macs_per_msg(p, "p2"), "exact")
        rep.check(f"n={n} pointwise MACs/msg, P0-A h(l_pos+1)L_Q", d["mac0"], macs_per_msg(paper_params(n), "p0a"), "exact")
    pl = Params("p2-layer", 2048, 946_177, 1, 1, 5_308_417, 0.5, (6, 6, 6, 5), (6, 6, 6, 5), 4, 6)
    per_layer = math.sqrt(4 * noise(pl).dE_ep)
    rep.check("one 2-bit layer: model noise std sqrt(4 N s2 sum gamma2), s2=0.5, widths 6,6,6,5", "1,508",
              per_layer, "round", note=f"doc measurement 1,466 = {1466 / per_layer:.3f} x model")

    rep.section("P2 remarks")
    for n in NS_DOC:
        p, p0 = p1_params(n, 8.0), paper_params(n)
        ratio = macs_per_msg(p, "p2") / macs_per_msg(p0, "p0a")
        rep.check(f"n={n} P2 MACs / current MACs within 1.5..1.6", "yes", 1.5 <= round(ratio, 2) <= 1.6, "bool",
                  required=False, note=f"{ratio:.3f}")
        var_ratio = ep_terms("p2", p.h, p.l_pos)[0] / ep_terms("corrected", p.h, p.l_pos)[0]
        rep.check(f"n={n} blind-rotation variance P2 / 1-bit (doc: about 2x)", "2", var_ratio, "round",
                  required=False, note=f"{var_ratio:.3f}")
        bsk_ratio = bsk_bytes(p, "p2") / bsk_bytes(p0, "legacy")
        rep.check(f"n={n} BSK P2 / current (overview table: about 2.7x)", "2.7", bsk_ratio, "round",
                  required=False, note=f"{bsk_ratio:.3f}")


def _tables_remarks(rep: Report) -> None:
    rep.section("Doc remarks (P2 成本 paragraph): reported, not forced")
    doc100 = {2048: ("5", "920"), 4096: ("4", "640"), 8192: ("4", "624")}
    for n in NS_DOC:
        L, p, v = min_digits(n, 8.0, "p2", -100)
        v4 = noise(p1_params(n, 8.0), "p2").log2_pfail
        rep.check(f"n={n} P2 s2=8: digits needed for 2^-100", doc100[n][0], L, "exact", required=False,
                  note=f"{fmt_widths(p.acc_widths)} -> 2^{v:.1f}; 4 digits -> 2^{v4:.1f}")
        rep.check(f"n={n} P2 s2=8: transforms/msg at that digit count", doc100[n][1],
                  transforms_per_msg(p, "p2"), "exact", required=False)
    p = p1_params(8192, 0.5)
    v_odd = noise(p, "p2", odd_ksaut=True).log2_pfail
    rep.check("n=8192 P2 without P1 (Q=925,697, existing 5 digits): transforms/msg", "780",
              transforms_per_msg(p, "p2"), "exact", required=False)
    rep.check("n=8192 P2 without P1: p_fail (doc: exactly about 2^-64)", "2^-64", noise(p, "p2").log2_pfail,
              "log2p", required=False, note=f"with E_ksaut for the odd 1-bit layer: 2^{v_odd:.2f}")
    L, pL, vL = min_digits(2048, 0.5, "p2", -64)
    v5 = noise(p1_params(2048, 0.5, L=5), "p2").log2_pfail
    rep.check("n=2048 P2 without P1: digits needed for 2^-64", "6", L, "exact", required=False,
              note=f"{fmt_widths(pL.acc_widths)} -> 2^{vL:.2f}; 5 digits -> 2^{v5:.2f}")
    rep.check("n=2048 P2 without P1: transforms/msg", "1,104", transforms_per_msg(pL, "p2"), "exact", required=False)
    p4 = p1_params(4096, 0.5)
    lq, B, drop, v = min_lq(p4, "p2", -64)
    rep.check("n=4096 P2 without P1 (5 digits): l_q needed for 2^-64", "15", lq, "exact", required=False,
              note=f"(B_q,drop)=({B},{drop}) -> 2^{v:.2f}; current (4,8,5) -> 2^{noise(p4, 'p2').log2_pfail:.2f}")
    v_sk = noise(p1_params(4096, 8.0, short_ks=True), "p2").log2_pfail
    v_uc = noise(p1_params(4096, 8.0), "p2").log2_pfail
    rep.info(f"Consistency: 'n=4096 keeps 4 digits for 2^-100' holds with the unchanged base gadget "
             f"(P2 s2=8: 2^{v_uc:.1f}) but not with the doc's P2-table value 2^-81, which is what the short-KS "
             f"gadget (8,5,6) gives (2^{v_sk:.1f}).")


def _tables_cost(rep: Report) -> None:
    rep.section("Cost model: converted time = measured ms x transform ratio (方向總覽, P1, P2)")
    doc = {"P0-A": ("2.84", "2.51", "2.23"), "P1": ("2.27", "2.01", "1.79"), "P2": ("1.14", "1.00", "0.97")}
    for i, n in enumerate(NS_DOC):
        p0, p8 = paper_params(n), p1_params(n, 8.0)
        base, ms = transforms_per_msg(p0, "legacy"), PAPER_DATA[n]["ms"]
        for label, tr in (("P0-A", transforms_per_msg(p0, "p0a")), ("P1", transforms_per_msg(p8, "p0a")),
                          ("P2", transforms_per_msg(p8, "p2"))):
            rep.check(f"n={n} {label}: {ms} ms x {tr:,}/{base:,}", doc[label][i], ms * tr / base, "round")
    rep.check("stretch goal: GP25 n=2048 2.53 ms / 2.2 (BatchBoot speed-up)", "1.15", 2.53 / 2.2, "round")
    rep.info("Full post-P0-A cost model per message, in units of one N-point transform C_N "
             "(main loop / final INTT / automorphism KS / external KS):")
    rows = []
    for n in NS_DOC:
        for label, p, scheme in (("P0-A", paper_params(n), "p0a"), ("P1 s2=8", p1_params(n, 8.0), "p0a"),
                                 ("P2 s2=8", p1_params(n, 8.0), "p2")):
            t = {k: v / p.n / ntt_cost(p.N) for k, v in cost_terms(p, scheme).items()}
            tot = sum(t.values())
            rows.append([n, label] + [f"{x:,.1f}" for x in t.values()] +
                        [f"{tot:,.1f}", f"{100 * t['main loop'] / tot:.1f}%"])
    rep.table(["n", "scheme", "main", "INTT", "aut KS", "ext KS", "total", "main share"], rows)


def _tables_misc(rep: Report) -> None:
    rep.section("Other doc numbers")
    for n, d in ((2048, "52"), (4096, "35"), (8192, "28")):
        p = paper_params(n)
        hb = -(-p.h * p.bits // p.l_pos) - 1    # largest h_b with h_b l_pos < h (l_pos + 1)
        rep.check(f"n={n} binary key pays off iff h_binary < h(1+1/l_pos): max h_binary", d, hb, "exact")
    for n, h3, ep, red in ((2048, 35, "280", "24"), (4096, 26, "260", "19"), (8192, 23, "253", "12")):
        p = paper_params(n)
        rep.check(f"n={n} P3-A: external products/msg with h={h3}", ep, h3 * p.bits, "exact")
        rep.check(f"n={n} P3-A: reduction vs h={p.h} (%)", red, 100 * (1 - h3 / p.h), "round")
    rep.check("n=1024 base key coefficient variance h/n = 78/1024", "0.076", 78 / 1024, "round")


def _tables_info(rep: Report) -> None:
    rep.section("Rejection sampling (exact p_acc of the C++ keygen rule) and Param.h cross-check")
    rows = []
    for n in NS_ALL:
        p = paper_params(n)
        acc, acc_nolast, tot = pacc(n, p.h, p.R)
        rows.append([n, p.h, f"2^{p.l_pos}", f"{acc / tot:.6f}", f"{delta_bits(acc, tot):.4f}",
                     f"{delta_bits(acc_nolast, tot):.4f}", f"{tot / acc:.2f}"])
    rep.table(["n", "h", "R_pos", "p_acc", "delta", "delta w/o last-term rule", "keygen trials"], rows)
    param_h_crosscheck(rep, DEFAULT_PARAM_H)


def param_h_crosscheck(rep: Report, path: Path) -> None:
    """Informational: compare the C++ parameter sets (Param.h, read with the given -D flags)
    with the sets embedded here.  Never part of the exit code."""
    if not path.exists():
        rep.info(f"{path} not found: Param.h cross-check skipped")
        return
    combos = [(f"CONFIG_AMORTIZED_{n}", (), paper_params(n)) for n in NS_ALL]
    combos += [("CONFIG_AMORTIZED_2048", (f"ACC_PARAM_VAR{s2:g}",), p1_params(2048, s2)) for s2 in (2.0, 4.0, 8.0)]
    combos += [(f"CONFIG_AMORTIZED_{n}", ("KS_PARAM_SHORT",),
                replace(paper_params(n), name=f"paper-{n} + short KS", Bq=SHORT_KS[n][0], drop_q=SHORT_KS[n][1]))
               for n in NS_DOC]
    fields = ("n", "q", "h", "l_pos", "Q", "s2", "acc_widths", "aut_widths", "Bq", "drop_q", "N")
    for cfg, defs, ref in combos:
        label = " ".join([cfg, *(f"-D{d}" for d in defs)])
        try:
            ph = params_from_param_h(path, cfg, defs)
        except (ValueError, KeyError, IndexError) as e:
            rep.info(f"Param.h {label}: not comparable ({e})")
            continue
        diffs = [f"{k}: Param.h {getattr(ph, k)} vs model {getattr(ref, k)}"
                 for k in fields if getattr(ph, k) != getattr(ref, k)]
        rep.info(f"Param.h {label}: " + ("matches " + ref.name if not diffs else "DIFFERS: " + "; ".join(diffs)))


def cmd_tables(a) -> int:
    rep = Report()
    for part in (_tables_baseline, _tables_p0c, _tables_p1, _tables_p2, _tables_remarks, _tables_cost,
                 _tables_misc, _tables_info):
        part(rep)
    return rep.finish(strict=a.strict, as_json=a.json)


# ---------------------------------------------------------------------------
# eval
# ---------------------------------------------------------------------------

def parse_acc_q(items) -> dict[float, int]:
    """R4-4 eval --acc-q S2=Q (repeatable): the Q an estimator run gives for a candidate noise variance s2, e.g.
    64=209651713 -> {64.0: 209651713}. s2 must be a candidate's (P1 or 4b); each s2 at most once."""
    known = {c.s2 for c in P1_CANDIDATES + P4B_CANDIDATES}
    out: dict[float, int] = {}
    for it in items:
        s, sep, q = it.partition("=")
        try:
            s2, Q = float(s), int(q.strip().replace(",", "").replace("_", ""))
        except ValueError:
            raise InputError(f"invalid --acc-q {it!r} (expected S2=Q, e.g. 64=209651713)") from None
        if not sep or s2 not in known:
            raise InputError(f"invalid --acc-q {it!r}: S2 must be the noise variance of a candidate "
                             f"({', '.join(f'{c:g}' for c in sorted(known))})")
        if s2 in out:
            raise InputError(f"--acc-q gives s2 = {s2:g} twice")
        out[s2] = Q
    return out


def params_from_args(a) -> Params:
    """Preset (paper-<n> or a Param.h config), then --acc, then explicit overrides.
    When the accumulator changes and no automorphism gadget is given, aut widths = acc widths."""
    if a.param_h:
        try:
            p = params_from_param_h(a.param_h, a.config or f"CONFIG_AMORTIZED_{a.n or 2048}", a.define or ())
        except OSError as e:
            raise InputError(f"cannot read {a.param_h}: {e.strerror or e}") from None
        except (ValueError, KeyError, IndexError) as e:
            raise InputError(f"cannot read {a.param_h}: {e}") from None
    else:
        name = a.preset or f"paper-{a.n or 2048}"
        m = re.fullmatch(r"paper-(\d+)", name)
        if not m or int(m.group(1)) not in PAPER_BASE:
            raise InputError(f"unknown preset {name!r}; use paper-1024/2048/4096/8192")
        p = paper_params(int(m.group(1)))
    acc0 = (p.Q, p.acc_widths)
    mods: list[str] = []
    if a.acc is not None:
        c = acc_candidate(a.acc)
        p = replace(p, Q=c.Q, s2=c.s2, acc_widths=c.widths)
        mods.append(f"acc s2={c.s2:g}")
    for field, val in (("n", a.n), ("q", a.q), ("h", a.h), ("l_pos", a.lpos), ("N", a.N), ("v", a.v),
                       ("sigma2", a.sigma2), ("s2", a.s2), ("Q", a.Q)):
        if val is not None and val != getattr(p, field):
            p = replace(p, **{field: val})
            mods.append(f"{field}={val:g}" if isinstance(val, float) else f"{field}={val}")
    if getattr(a, "acc_q", None):    # R4-4: the estimator's Q for this s2 replaces the candidate's (or the preset's)
        # after the explicit overrides (R4-4 review): the s2 looked up is the configuration's own, also when --s2 sets
        # it (the counterpart of a CMake build whose ACC_NOISE sets the variance)
        if a.Q is not None:
            raise InputError("--acc-q and --Q both set Q: give one of them")
        table = parse_acc_q(a.acc_q)
        if p.s2 not in table:
            raise InputError(f"--acc-q gives Q for s2 = {', '.join(f'{s:g}' for s in table)}, not for this configuration's "
                             f"s2 = {p.s2:g}")
        Q, N = table[p.s2], p.N
        if not ntt_friendly(Q, N):
            raise InputError(f"--acc-q {p.s2:g}={Q}: Q is not a prime = 1 mod 2N = {2 * N}")
        widths = p.acc_widths if sum(p.acc_widths) >= (Q - 1).bit_length() else balanced_widths(Q, len(p.acc_widths))
        p = replace(p, Q=Q, acc_widths=widths)
        mods.append(f"Q={Q:,} for s2={p.s2:g} (--acc-q)")
    if p.Q < 2:
        raise InputError(f"need Q >= 2 (got {p.Q})")
    if a.widths is not None:
        p = replace(p, acc_widths=parse_widths(a.widths))
    elif a.acc_base is not None:
        p = replace(p, acc_widths=uniform_widths(p.Q, a.acc_base))
    elif a.L is not None:
        p = replace(p, acc_widths=balanced_widths(p.Q, a.L))
    if a.widths is not None or a.acc_base is not None or a.L is not None:
        mods.append(f"acc widths {fmt_widths(p.acc_widths)}")
    acc_changed = (p.Q, p.acc_widths) != acc0
    if a.aut_widths is not None:
        p = replace(p, aut_widths=parse_widths(a.aut_widths))
    elif a.aut_base is not None:
        p = replace(p, aut_widths=uniform_widths(p.Q, a.aut_base))
    elif acc_changed:
        p = replace(p, aut_widths=p.acc_widths)
    if a.aut_widths is not None or a.aut_base is not None:
        mods.append(f"aut widths {fmt_widths(p.aut_widths)}")
    if a.short_ks:
        if p.n not in SHORT_KS:
            raise InputError(f"--short-ks is defined for n in {sorted(SHORT_KS)}")
        if getattr(a, "ks_qbits", None) or p.ks_qbits:
            raise InputError("--short-ks (a gadget at q) and the raised key switch do not go together (CMake refuses "
                             "KS_QBITS with KS_PARAM=SHORT): give --Bq/--drop for the gadget at Q'")
        p = replace(p, Bq=SHORT_KS[p.n][0], drop_q=SHORT_KS[p.n][1])
        mods.append("short KS")
    if getattr(a, "ks_qbits", None) is not None and a.ks_qbits != p.ks_qbits:
        # R4-1: the external key switch at Q'; --Bq/--drop below are then the gadget at Q' (default: Param.h's)
        B, drop = raised_gadget(a.ks_qbits)
        p = replace(p, ks_qbits=a.ks_qbits, Bq=B, drop_q=drop)
        mods.append(f"KS at Q' (KS_QBITS={a.ks_qbits})")
    if a.Bq is not None:
        p = replace(p, Bq=a.Bq)
    if a.drop is not None:
        p = replace(p, drop_q=a.drop)
    if a.Bq is not None or a.drop is not None:
        mods.append(("KS gadget at Q' " if p.ks_qbits else "KS gadget ") + f"({p.Bq},{p.drop_q})")
    if getattr(a, "v_F", None) is not None and a.v_F != p.v_F:
        p = replace(p, v_F=a.v_F)
        mods.append(f"v_F={a.v_F:g}")
    if getattr(a, "msg_bits", None) is not None and a.msg_bits != p.msg_bits:
        p = replace(p, msg_bits=a.msg_bits)
        mods.append(f"LUT on Z_{p.p_msg}")
    if getattr(a, "schedule", None) is not None or getattr(a, "acc_drop_bits", None):
        # R4-3 (CMake -DP2_SCHEDULE= / -DACC_DROP_BITS=): the P2 layers; untagged ones take the default gadget
        # (the accumulator widths above), approximate with --acc-drop-bits
        drop = a.acc_drop_bits or 0
        p = replace(p, schedule=parse_schedule(a.schedule or "", p.Q, p.l_pos, p.acc_widths, drop), acc_drop=drop)
        mods.append(f"P2 schedule {schedule_text(p.schedule, p.Q)}" + (f" (ACC_DROP_BITS={drop})" if drop else ""))
    kappa = eval_kappa(a, p)         # R4-4: --kappa (LUT_KAPPA) and --qsigma-bits (TWO_KEY_QSIGMA_BITS), validated
    qbits = eval_qsigma_bits(a)
    sig_min = two_key_sigma_floor(p.q, qbits)
    floor_txt = f"the floor sigma_min = max(1, q/2^{qbits}) = {sig_min:.2f} (--qsigma-bits {qbits})"
    if getattr(a, "two_key_sigma", None):
        if qbits and a.two_key_sigma < sig_min:      # as setup_two_key(): an explicit TWO_KEY_SIGMA below the floor
            raise InputError(f"two keys: --two-key-sigma {a.two_key_sigma:g} is below {floor_txt}")
        p = replace(p, tk_sigma=a.two_key_sigma)
        mods.append(f"two keys sigma_e={a.two_key_sigma:g}")
    elif getattr(a, "two_key", False):
        # as the C++ setup_two_key(): the largest sigma_e whose model p_fail (this build's model and
        # formula) is <= 2^target, target = P_FAIL_CLAIM - 2 or -64; R4-4: a LUT read in sums of kappa outputs
        model, kw, target = eval_build_model(a)
        replace(p, tk_sigma=1.0).check()               # everything else must be valid before the search
        sig = two_key_sigma_for(p, model, target, p.msg_bits > 1, kappa, **kw)
        if not sig >= 1.0:
            raise InputError(f"two keys: this configuration leaves no room for the switch noise at p_fail 2^{target:g} "
                             f"({model} model, sigma_e < 1); give --two-key-sigma explicitly"
                             + (f"; {floor_txt} is not the cause" if qbits else ""))
        if sig < sig_min:
            raise InputError(f"two keys: sigma_e = {sig:.2f}, the largest within p_fail 2^{target:g} ({model} model"
                             + (f", kappa = {kappa:g}" if kappa != 1 else "") + f"), is below {floor_txt}: this "
                             "configuration cannot meet the target at the floor sigma_min (the f_s estimate must be run "
                             "there; design_presets 4.2, 4.5); use a set with more room, a weaker claim or a larger "
                             "--qsigma-bits (a lower floor q/2^b, whose f_s estimate must then pass)")
        p = replace(p, tk_sigma=sig)
        mods.append(f"two keys sigma_e={sig:.2f} (largest within 2^{target:g})")
    p = replace(p, name=p.name + (" + " + ", ".join(mods) if mods else ""))
    p.check()
    return p


def eval_build_model(a) -> tuple[str, dict, float]:
    """(model, P2 keywords, sigma_e target) of the C++ build that `eval` mirrors: the P2 model with --p2,
    else the corrected one; target P_FAIL_CLAIM - 2 (the fixed 2-bit margin) or 2^-64 (main.cpp)."""
    model = "p2" if a.p2 else "corrected"
    kw = dict(odd_ksaut=a.p2_odd_ksaut, k0_derived=a.p2_k0_derived) if a.p2 else {}
    claim = getattr(a, "p_fail_claim", None)
    if claim is not None and not -999 <= claim <= -1:
        raise InputError(f"--p-fail-claim must be a negative integer in -999..-1 like CMake's P_FAIL_CLAIM (got {claim})")
    return model, kw, (claim - 2.0 if claim is not None else -64.0)


def check_kappa(k: float | None, msg_bits: int) -> float:
    """R4-4 --kappa K of eval and twokey (CMake LUT_KAPPA, a number >= 1): the next bootstrap reads sums of K lookup-
    table outputs, so it needs msg_bits >= 2; 1 when not given."""
    if k is None:
        return 1.0
    if not (math.isfinite(k) and k >= 1):
        raise InputError(f"--kappa must be a number >= 1 like CMake's LUT_KAPPA (got {k:g})")
    if msg_bits < 2:
        raise InputError("--kappa (CMake LUT_KAPPA) is the number of lookup-table outputs the next bootstrap sums: it "
                         "needs --msg-bits >= 2 (the NAND formula has no kappa)")
    return k


def check_qsigma_bits(b: int | None) -> int:
    """R4-4 --qsigma-bits b of eval and twokey (CMake TWO_KEY_QSIGMA_BITS, 8..22): the floor sigma_e >= max(1, q/2^b);
    0 when not given."""
    if b is None:
        return 0
    if not 8 <= b <= 22:
        raise InputError(f"--qsigma-bits must be an integer in 8..22 like CMake's TWO_KEY_QSIGMA_BITS (q/sigma_min = 2^b; "
                         f"got {b})")
    return b


def eval_kappa(a, p: Params) -> float:
    """eval --kappa (check_kappa) at the configuration's message width."""
    return check_kappa(getattr(a, "kappa", None), p.msg_bits)


def eval_qsigma_bits(a) -> int:
    """eval --qsigma-bits (check_qsigma_bits); it needs two keys, as CMake's TWO_KEY_QSIGMA_BITS needs TWO_KEY."""
    b = check_qsigma_bits(getattr(a, "qsigma_bits", None))
    if b and not (getattr(a, "two_key", False) or getattr(a, "two_key_sigma", None)):
        raise InputError("--qsigma-bits (CMake TWO_KEY_QSIGMA_BITS) is the floor of sigma_e of the F -> f_s switch: it "
                         "needs --two-key or --two-key-sigma")
    return b


RAISED_PARAM_KEYS = ("ks_qbits", "v_F")                  # R4-1 fields: in the JSON only in raised mode
RAISED_NOISE_KEYS = ("q_ks", "ks_scale", "E_ms1", "E_ms2")
SCHEDULE_PARAM_KEYS = ("schedule", "acc_drop")           # R4-3 fields: in the JSON only with a P2 schedule
SCHEDULE_NOISE_KEYS = ("E_layers", "E_dropped")


def _without(d: dict, keys) -> dict:
    return {k: v for k, v in d.items() if k not in keys}


def eval_cost_segments(p: Params, sets, k0_derived: bool, blocks: str = "current") -> list[dict]:
    """eval --cost segments: per unit-cost set its segments (cost_segments), back end, plan and label.  R4-3: with
    a P2 schedule the plan is per layer ("layer m") plus the tail's ksk_aut steps ("aut").  R4 final: "ntt" names
    HEXL's NTT where an engine back end falls back to it at Q (hexl_ntt_fallback; no key otherwise)."""
    out = []
    for C in sets:
        if p.schedule is None:
            types = plan_layer_types(p)
            tplan = mac_plan(p, C["backend"], k0_derived=k0_derived)
            plan = {t: list(tplan[t]) for t in types}
        else:
            plan = {f"layer {m}": list(st) for m, st in
                    enumerate(mac_plan_layers(p, C["backend"], k0_derived=k0_derived, blocks=blocks))}
            if schedule_has_tail(p.schedule):
                plan["aut"] = list(_HELPER if C["backend"] == "hexl" else
                                   mac_plan(p, C["backend"], k0_derived=k0_derived)["aut"])
        out.append(dict(name=C["name"], backend=C["backend"], label=C["label"], plan=plan,
                        segments_us=cost_segments(p, "p2", C, k0_derived=k0_derived, blocks=blocks)))
        why = hexl_ntt_fallback(C, p.Q)   # R4 final (S5m-R1): HEXL's NTT, priced at c_tr "HEXL/<mode>"
        if why:
            out[-1]["ntt"] = f"HEXL ({why}; c_tr {', '.join(HEXL_TR_MODES)})"
    return out


def eval_schedule_dict(p: Params, k0_derived: bool, blocks: str = "current") -> dict:
    """eval --json with a P2 schedule: the per-layer table and its totals (key "schedule")."""
    r = noise(p, "p2", k0_derived=k0_derived)
    return dict(text=schedule_text(p.schedule, p.Q), acc_drop_bits=p.acc_drop, blocks=resolve_blocks(blocks),
                layers=schedule_layer_rows(p, k0_derived), has_tail=schedule_has_tail(p.schedule),
                E_layers=r.E_layers, E_dropped=r.E_dropped, transforms=transforms_per_msg(p, "p2"),
                macs=macs_per_msg(p, "p2", k0_derived), mac_wrap_extra=mac_wrap_extra(p),
                encv_per_coeff=encv_per_coeff(p, "p2", k0_derived), rows_per_coeff=rows_per_coeff(p, k0_derived),
                bsk_bytes=bsk_bytes(p, "p2", k0_derived),
                bsk_panel_bytes=bsk_bytes(p, "p2", k0_derived, word_bytes=4, blocks=blocks))


def eval_dict(p: Params, show_p2: bool, kw: dict, kernels: str = "hexl", cost_segs: list | None = None,
              kappa: float | None = None, blocks: str = "current") -> dict:
    """The JSON of eval.  kernels (R4-2b, --kernels panel32) adds "kernels" and sizes_mib.bsk_stored, cost_segs
    (--cost segments) adds "cost_segments"; with their defaults the JSON is the one of earlier rounds.  R4-3: a P2
    schedule (p.schedule) adds params.schedule / acc_drop, the P2 model's E_layers / E_dropped and the key
    "schedule" (eval_schedule_dict); without one none of them appears.  R4-4: kappa (--kappa) adds
    "log2_pfail_lut_kappa" per model and puts the LUT p_fail at sigma_e = 1 in sums of kappa outputs."""
    def kd(s):
        return s == "p2" and kw.get("k0_derived", False)
    models = ["paper", "corrected"] + (["p2"] if show_p2 else [])
    res = {m: noise(p, m, **(kw if m == "p2" else {})) for m in models}
    acc, acc_nl, tot = pacc(p.n, p.h, p.R)
    schemes = ["legacy", "p0a"] + (["p2"] if show_p2 else [])
    raised = bool(p.ks_qbits)
    k = 1.0 if kappa is None else kappa
    sched = p.schedule is not None

    def floor(r):   # R4-1: p_fail with the two-key switch at the floor sigma_e = 1 (R4-4: LUT in sums of kappa)
        f = replace(r, V_2k=two_key_variance(p.n, p.q, 1.0))
        return {"log2_pfail_sigma_e_1": f.log2_pfail, "log2_pfail_lut_sigma_e_1": f.log2_pfail_lut(k)}
    sizes = {"bsk": {s: bsk_bytes(p, s, kd(s)) / MIB for s in schemes}}
    if kernels == "panel32":   # R4-2b: the BSK as the kernels store it (32-bit panels; P0-path keys, p2_last: rows)
        sizes["bsk_stored"] = {s: bsk_bytes(p, s, kd(s), word_bytes=4, blocks=blocks) / MIB for s in schemes}
    sizes |= {"ksk_aut": ksk_aut_bytes(p) / MIB, "ksk": ksk_bytes(p) / MIB}
    pkeys = (() if raised else RAISED_PARAM_KEYS) + (() if sched else SCHEDULE_PARAM_KEYS)
    nkeys = (() if raised else RAISED_NOISE_KEYS) + (() if sched else SCHEDULE_NOISE_KEYS)
    d = dict(
        params=_without(asdict(p), pkeys)
        | {"l_q": p.l_q, "L_Q": p.L_Q, "L_aut": p.L_aut, "R_pos": p.R} | ({"ks_mod": p.ks_mod} if raised else {}),
        warnings=p.warnings(),
        noise={m: _without(asdict(r), nkeys)
               | {"bracket": r.bracket, "E_br": r.E_br, "E_ks": r.E_ks, "E_out": r.E_out,
                  "sigma": r.sigma, "log2_pfail": r.log2_pfail,
                  "log2_pfail_one_key": log2_pfail(p.q, r.E_out),
                  "log2_pfail_lut": r.log2_pfail_lut(1.0), "log2_pfail_lut_sum2": r.log2_pfail_lut(2.0)}
               | ({"log2_pfail_lut_kappa": r.log2_pfail_lut(kappa)} if kappa is not None else {})
               | (floor(r) if raised else {})
               for m, r in res.items()},
        counts={"external_products": ext_products_per_msg(p),
                "transforms": {s: transforms_per_msg(p, s) for s in schemes},
                "macs": {s: macs_per_msg(p, s, kd(s)) for s in schemes},
                "encv_per_coeff": {s: encv_per_coeff(p, s, kd(s)) for s in schemes}},
        sizes_mib=sizes,
        cost_per_msg_CN={s: cost_per_msg(p, s, **({"odd_ksaut": kw.get("odd_ksaut", False)} if s == "p2" else {}))
                         for s in schemes if s != "legacy"},
        rejection={"p_acc": acc / tot, "delta": delta_bits(acc, tot),
                   "delta_without_last_term": delta_bits(acc_nl, tot)},
    )
    if sched and show_p2:
        d["counts"]["mac_wrap_extra"] = {"p2": mac_wrap_extra(p)}
        d["counts"]["rows_per_coeff"] = {"p2": rows_per_coeff(p, kd("p2"))}
        d["schedule"] = eval_schedule_dict(p, kd("p2"), blocks)
    if kernels != "hexl":
        d["kernels"] = kernels
    if cost_segs is not None:
        d["cost_segments"] = cost_segs
    return d


def eval_claim(a, p: Params, res: dict) -> dict | None:
    """--p-fail-claim c: the build model's p_fail (this build's formula, with the two-key switch)
    against the claim and against c - 2, as main.cpp's report (1e-9 bit tolerance at c - 2)."""
    c = getattr(a, "p_fail_claim", None)
    if c is None:
        return None
    model, _, target = eval_build_model(a)
    r = res[model]
    lp = r.log2_pfail_lut(eval_kappa(a, p)) if p.msg_bits > 1 else r.log2_pfail   # R4-4: sums of kappa outputs
    return {"claim": c, "margin_target": c - 2.0, "model": model, "log2_pfail": lp, "claim_met": lp <= c,
            "margin_met": lp <= c - 2 + 1e-9,
            "two_key_target": target if getattr(a, "two_key", False) and not getattr(a, "two_key_sigma", None) else None}


def acc_rule_dict(p: Params) -> dict:
    """R4-4 (4b) eval --json "acc_rule" (only for s2 > 8): the rule s2 <= Var(f_Q) = 2p^2 (Params.check() enforces
    it) and the DvW input min(Var(f_Q), s2) = s2; s5: the (Q, s2) pair belongs to instance S5, never estimated."""
    var_fq = 2 * p.p_msg * p.p_msg
    return {"s2": p.s2, "var_fQ": var_fq, "dvw_input": min(var_fq, p.s2), "s5": True}


def acc_s5_text(p: Params) -> str:
    """R4-4 (4b) eval line for s2 > 8, the counterpart of the C++ report's S5 tag (line R1): a 4b candidate's Q is
    extrapolated from the DvW fit; any other (Q, s2) pair is not covered by any estimate."""
    c = next((c for c in P4B_CANDIDATES if c.s2 == p.s2), None)
    head = f"S5: accumulator noise variance s2 = {p.s2:g} > 8 at Q = {p.Q:,} (2^{math.log2(p.Q):.3f}): "
    if c is None or c.Q != p.Q:
        return head + "this (Q, s2) pair is not covered by any estimate (S5), not estimated (estimator-inputs section 6)"
    return (head + "Q is extrapolated from the DvW fit, not estimated (estimator-inputs section 6)"
            + ("; VAR128 is experimental: the LWE view of f' is at the edge at this Q (design_presets 3.2)"
               if c is P4B_CANDIDATES[-1] else ""))


def cmd_eval(a) -> int:
    eval_build_model(a)              # validates --p-fail-claim before any output
    if a.unit_costs and a.cost != "segments":
        raise InputError("--unit-costs gives the unit costs of --cost segments")
    if a.cost == "segments" and not a.p2:
        raise InputError("--cost segments models the P2 blind rotation: add --p2")
    acc_drop_bits_arg(a.acc_drop_bits)                              # R4-3: CMake's range 1..20 (0 is not "unset")
    if (a.schedule is not None or a.acc_drop_bits) and not a.p2:   # R4-3: CMake needs ENABLE_P2 for either option
        raise InputError("--schedule / --acc-drop-bits shape the P2 layers: add --p2 (P0 and the legacy path keep the "
                         "exact gadget)")
    if a.blocks is not None and a.schedule is None and not a.acc_drop_bits:
        raise InputError("--blocks applies to the layers of a --schedule (or --acc-drop-bits)")
    blocks = a.blocks or "current"
    p = params_from_args(a)
    kw = dict(odd_ksaut=a.p2_odd_ksaut, k0_derived=a.p2_k0_derived)
    segs = None                      # R4-2b: computed before any output (a bad unit-cost set exits 2 first)
    if a.cost == "segments":
        segs = eval_cost_segments(p, [unit_cost_set(x) for x in (a.unit_costs or DEFAULT_COST_SETS)], a.p2_k0_derived,
                                  blocks)
    kappa, qbits = eval_kappa(a, p), eval_qsigma_bits(a)     # R4-4 (1.0 and 0 when not given)
    kgiven = getattr(a, "kappa", None) is not None
    if a.json:
        d = eval_dict(p, a.p2, kw, a.kernels, segs, kappa=kappa if kgiven else None, blocks=blocks)
        claim = eval_claim(a, p, {m: noise(p, m, **(kw if m == "p2" else {})) for m in d["noise"]})
        extra = {"acc_rule": acc_rule_dict(p)} if p.s2 > 8 else {}   # R4-4 (4b): only for noise wider than VAR8's
        extra |= {"kappa": kappa} if kgiven else {}
        extra |= {"two_key_floor": {"qsigma_bits": qbits, "sigma_min": two_key_sigma_floor(p.q, qbits)}} if qbits else {}
        json.dump(d | ({"claim": claim} if claim else {}) | extra, sys.stdout, indent=1)
        print()
        return 0
    print(f"== eval: {p.name} ==\n{p.describe()}")
    for w in p.warnings():
        print(f"WARNING: {w}")
    if p.ks_qbits and getattr(a, "two_key", False) and not a.two_key_sigma and getattr(a, "p_fail_claim", None) is None:
        print("WARNING: KS_QBITS without a claim: sigma_e targets 2^-64 and uses up the gain of the raised key switch "
              "(as CMake warns); give --p-fail-claim c (target c - 2) or --two-key-sigma")
    if p.s2 > 8:                     # R4-4 (4b): instance S5, and the noise rule (as the C++ report line R1)
        print(acc_s5_text(p))
        r = acc_rule_dict(p)
        print(f"accumulator noise rule: s2 = {p.s2:g} <= Var(f_Q) = 2p^2 = {r['var_fQ']} (p = {p.p_msg}); DvW input = s2")
    models = ["paper", "corrected"] + (["p2"] if a.p2 else [])
    res = {m: noise(p, m, **(kw if m == "p2" else {})) for m in models}
    a2, b2 = p.layers
    sched = p.schedule is not None

    def row(label, formula, fn, fmt="{:,.1f}"):
        return [label, formula] + [fmt.format(fn(res[m])) for m in models]

    fv = "16 v" if p.msg_bits == 1 else f"4p^2 v, p={p.p_msg}"
    rows = [
        row("(q/Q)^2", "", lambda r: r.scale, "{:.6g}"),
        row("E_ACC0", "4 N v" if p.msg_bits == 1 else "p^2 N v", lambda r: r.E_acc0),
        row("dE_ep", "N s2 sum_j gamma2(w_j)", lambda r: r.dE_ep),
        row("  # dE_ep terms", "h(l_pos+1) | h(l_pos+1) | " + ("0 (schedule: E_layers)" if sched else "h(4a+b)"),
            lambda r: r.n_ep, "{:,}"),
        row("E_ksaut", "N s2 sum_j gamma2(w_aut_j)", lambda r: r.E_ksaut),
        row("  # E_ksaut terms", "h l_pos | 1 | " + ("1 iff a 1-bit tail" if sched else
                                                     "0 (1: odd layer + --p2-odd-ksaut)"), lambda r: r.n_aut, "{:,}"),
    ]
    if sched:                        # R4-3: the per-layer bracket of the schedule (the P2 column)
        rows += [
            row("E_layers", "h sum_m (units_m N s2 sum gamma2 + [A] (1 + N fv) gamma2(W))", lambda r: r.E_layers),
            row("  dropped parts", "h sum_m [A] (1 + N fv) gamma2(W_m)", lambda r: r.E_dropped),
        ]
    rows += [
        row("bracket", "E_ACC0 + #ep dE_ep + #aut E_ksaut" + (" + E_layers" if sched else ""), lambda r: r.bracket),
        row("(q/Q)^2 bracket", "blind rotation, scaled to q", lambda r: r.E_br),
    ]
    if p.ks_qbits:   # R4-1: E_ms and E_ks are the raised-mode terms (true rounding variances)
        rows += [
            row("Q'", f"KS_QBITS={p.ks_qbits}: largest prime = 1 mod 2^14 below 2^{p.ks_qbits}", lambda r: r.q_ks, "{:,}"),
            row("(q/Q')^2", "", lambda r: r.ks_scale, "{:.6g}"),
            row("E_ms1", f"(q/Q')^2 (1 + N ({fv}))/12: Q -> Q' rounding x f_Q", lambda r: r.E_ms1, "{:.4g}"),
            row("E_ms2", "n v_F/12: Q' -> q rounding x F", lambda r: r.E_ms2),
            row("E_ms", "E_ms1 + E_ms2 (raised; at q: 1 + N fv)", lambda r: r.E_ms),
            row("E_ks gadget", "(q/Q')^2 n N l' gamma2(log2 B') sigma^2", lambda r: r.E_ks_gadget),
            row("E_ks rounding", f"(q/Q')^2 N 4^drop'/12 * {fv}", lambda r: r.E_ks_round),
        ]
    else:
        rows += [
            row("E_ms", f"1 + N ({fv})", lambda r: r.E_ms),
            row("E_ks gadget", "n N l_q gamma2(log2 B_q) sigma^2", lambda r: r.E_ks_gadget),
            row("E_ks rounding", f"N 4^drop/12 * {fv}", lambda r: r.E_ks_round),
        ]
    rows += [
        row("E_out", "", lambda r: r.E_out),
        row("sigma", "sqrt(E_out)", lambda r: r.sigma),
        row("threshold", "q/16 - 5/4", lambda r: threshold(p.q)),
        row("log2 p_fail", "log2 erfc(thr / sqrt(2 E_out))", lambda r: log2_pfail(p.q, r.E_out), "{:.3f}"),
    ]
    floor = {}   # R4-1: the budget with the switch at the floor sigma_e = 1 (f_s gate), in raised mode or with a claim
    if p.tk_sigma > 0 and (p.ks_qbits or getattr(a, "p_fail_claim", None) is not None):
        floor = {m: replace(r, V_2k=two_key_variance(p.n, p.q, 1.0)) for m, r in res.items()}
    if p.tk_sigma > 0:
        rows += [
            row("V_2k (two keys)", "n W (sigma_e^2 + 1/12) (W = mean NAF weight)", lambda r: r.V_2k),
            row("NAND log2 p_fail", "erfc(thr / sqrt(2 (E_out + V_2k/4)))", lambda r: r.log2_pfail, "{:.3f}"),
        ]
        if floor and p.msg_bits == 1:
            rows.append(["  at sigma_e = 1", "V_2k = n W (1 + 1/12)"] + [f"{floor[m].log2_pfail:.3f}" for m in models])
    if p.msg_bits > 1:
        one = {m: replace(r, V_2k=0.0) for m, r in res.items()}   # the same budget with one key
        rows += [
            row("LUT half box", "q/(4p)", lambda r: r.q / (4 * r.p), "{:,.1f}"),
            row("E_round", "(q/2N)^2 h/12", lambda r: r.E_round),
            [f"LUT log2 p_fail", "erfc(q/(4p) / sqrt(2 (E_out + E_round)))"]
            + [f"{one[m].log2_pfail_lut(1.0):.3f}" for m in models],
            [f"  sum of 2 outputs", "erfc(q/(4p) / sqrt(2 (2 E_out + E_round)))"]
            + [f"{one[m].log2_pfail_lut(2.0):.3f}" for m in models],
        ]
        if kappa not in (1.0, 2.0):  # R4-4: --kappa K, the claimed event (a sum of K outputs)
            rows.append([f"  sum of {kappa:g} outputs", f"erfc(q/(4p) / sqrt(2 ({kappa:g} E_out + E_round)))"]
                        + [f"{one[m].log2_pfail_lut(kappa):.3f}" for m in models])
        if p.tk_sigma > 0:           # R4-4: the build's p_fail with the switch, in sums of kappa outputs
            kx = "" if kappa == 1.0 else f"{kappa:g} "
            rows += [
                row("LUT log2 p_fail, two keys", f"erfc(q/(4p) / sqrt(2 ({kx}E_out + E_round + V_2k)))",
                    lambda r: r.log2_pfail_lut(kappa), "{:.3f}"),
            ]
            if floor:
                rows.append(["  at sigma_e = 1", "V_2k = n W (1 + 1/12)"]
                            + [f"{floor[m].log2_pfail_lut(kappa):.3f}" for m in models])
    print("\n-- noise budget --")
    print_table(["term", "formula", *models], rows)
    if p.tk_sigma > 0 and getattr(a, "two_key", False) and not a.two_key_sigma:
        model, _, target = eval_build_model(a)
        print(f"two keys: sigma_e = {p.tk_sigma:.2f} (2^{math.log2(p.tk_sigma):.2f}), the largest whose {model} model "
              f"p_fail ({'LUT' if p.msg_bits > 1 else 'NAND'} formula" + (f", kappa = {kappa:g}" if kappa != 1.0 else "")
              + f") is <= 2^{target:g}"
              + (" = P_FAIL_CLAIM - 2" if getattr(a, "p_fail_claim", None) is not None else "")
              + f"; q/sigma_e = 2^{math.log2(p.q / p.tk_sigma):.2f}")
    if qbits:                        # R4-4 (4c): the floor of sigma_e (params_from_args refused a sigma_e below it)
        sig_min = two_key_sigma_floor(p.q, qbits)
        print(f"sigma_e floor: sigma_min = max(1, q/2^{qbits}) = {sig_min:.2f} (TWO_KEY_QSIGMA_BITS={qbits}); sigma_e = "
              f"{p.tk_sigma:.2f} >= sigma_min; the f_s estimate must be run at sigma_min (q/sigma_min = "
              f"2^{math.log2(p.q / sig_min):.2f}; estimator-inputs section 7)")
    claim = eval_claim(a, p, res)
    if claim:
        c, lp = claim["claim"], claim["log2_pfail"]
        print(f"claim (--p-fail-claim, CMake P_FAIL_CLAIM): p_fail <= 2^{c:g} per output; the {claim['model']} model "
              f"gives 2^{lp:.1f}" + ("" if claim["claim_met"] else ", above the claim"))
        gap = "" if claim["margin_met"] else f"{lp - (c - 2):.3g} bit "   # main.cpp: %.1f alone can round to c - 2
        print(f"claim margin: the model's 2^{lp:.1f} is {gap}{'at or below' if claim['margin_met'] else 'above'} "
              f"2^{c - 2:g} = claim - 2 (2-bit margin {'met' if claim['margin_met'] else 'NOT met'})")
    if sched:                        # R4-3: one row per layer (the C++ report's layer lines)
        lrows = schedule_layer_rows(p, a.p2_k0_derived)
        r2 = res["p2"]
        print(f"\n-- P2 schedule {schedule_text(p.schedule, p.Q)} ({'+'.join(str(s.k) for s in p.schedule)} bits, "
              + ("a 1-bit tail" if schedule_has_tail(p.schedule) else "no 1-bit tail")
              + (f", ACC_DROP_BITS={p.acc_drop}" if p.acc_drop else "") + f"): {encv_per_coeff(p, 'p2', a.p2_k0_derived)} "
              f"EncV / {rows_per_coeff(p, a.p2_k0_derived)} rows per key coefficient; noise per key coefficient before "
              "(q/Q)^2 --")
        print_table(["layer", "k", "bits", "w", "gadget", "transforms", "rows", "one-hot", "merged", "units",
                     "digit noise", "dropped", "total"],
                    [[str(x["layer"]), str(x["k"]), x["bits"], str(x["shift"]), f"{x['tag']} {x['gadget']}"
                      if x["tag"] != x["gadget"] else x["gadget"], str(x["transforms"]), str(x["rows"]),
                      str(x["onehot"]) + (" (K_0 derived)" if a.p2_k0_derived and x["k"] == 2 else ""),
                      str(x["merged"]), f"{x['units']:g}", f"{x['digit']:.4g}", f"{x['dropped']:.4g}",
                      f"{x['noise']:.4g}"] for x in lrows]
                    + [["total", "", "", "", "", str(sum(x["transforms"] for x in lrows)), "",
                        str(sum(x["onehot"] for x in lrows)), str(sum(x["merged"] for x in lrows)), "",
                        f"{sum(x['digit'] for x in lrows):.4g}", f"{sum(x['dropped'] for x in lrows):.4g}",
                        f"{sum(x['noise'] for x in lrows):.4g}"]])
        print(f"P2 schedule terms (h x sum over layers, before (q/Q)^2): E_layers {r2.E_layers:.4g} (dropped parts "
              f"{r2.E_dropped:.4g}), E_ACC0 {r2.E_acc0:.4g}, E_ksaut "
              + (f"{r2.E_ksaut:.4g} (once)" if r2.n_aut else "0 (no tail)"))

    schemes = ["legacy", "p0a"] + (["p2"] if a.p2 else [])

    def kd(s):
        return s == "p2" and a.p2_k0_derived
    print(f"\n-- counts per message (P2 layers: "
          + (f"schedule {schedule_text(p.schedule, p.Q)}" if sched else f"a={a2} two-bit, b={b2} one-bit")
          + (", K_0 derived at use" if a.p2_k0_derived else "") + ") --")
    print_table(["quantity", *schemes], [
        ["external products h(l_pos+1)", *[f"{ext_products_per_msg(p):,}"] * len(schemes)],
        ["main-loop N-point transforms", *[f"{transforms_per_msg(p, s):,}" for s in schemes]],
        ["length-N pointwise MACs" + (" (P2: the C++ profile's, monomials included)" if sched else ""),
         *[f"{macs_per_msg(p, s, kd(s)):,}" for s in schemes]],
        *([["  + layer-0 wrap extras h 2 R_0/n", *["-" for s in schemes if s != "p2"], f"{mac_wrap_extra(p):.4f}"]]
          if sched and a.p2 else []),
        ["EncV per nonzero key coefficient", *[f"{encv_per_coeff(p, s, kd(s))}" for s in schemes]],
        *([["key rows per key coefficient", *["-" for s in schemes if s != "p2"], f"{rows_per_coeff(p, kd('p2'))}"]]
          if sched and a.p2 else []),
        ["BSK MiB (raw words)", *[f"{bsk_bytes(p, s, kd(s)) / MIB:.2f}" for s in schemes]],
        *([["BSK MiB as stored (--kernels panel32)", *[f"{bsk_bytes(p, s, kd(s), word_bytes=4, blocks=blocks) / MIB:.2f}"
                                                       for s in schemes]]] if a.kernels == "panel32" else []),
    ])
    print(f"ksk_aut: {ksk_aut_bytes(p) / 1024:.1f} KiB (L_aut={p.L_aut})   "
          + (f"KSK: {ksk_bytes(p) / MIB:.2f} MiB (N l_q n 4-byte words, l_q={p.l_q})" if not p.ks_qbits else
             f"KSK at Q': {ksk_bytes(p) / MIB:.2f} MiB (N l' n 4-byte words, l'={p.l_q})"))
    if a.kernels == "panel32":       # R4-2b (spec A5, C4)
        print("kernels panel32 (R4-2b): the P2 one-hot and merged keys are 32-bit panels (4-byte words); the keys of an "
              "odd 1-bit layer (p2_last) and the P0-path keys (legacy, p0a) stay 8-byte Poly rows; the C++ BITID "
              "size.bsk_bytes stays the raw 8-byte size under every back end")
        if a.p2:
            raw = bsk_bytes(p, "p2", a.p2_k0_derived)
            st = bsk_bytes(p, "p2", a.p2_k0_derived, word_bytes=4, blocks=blocks)
            print(f"  P2 BSK as stored: {st:,} bytes = {st / MIB:.2f} MiB (raw 8-byte words: {raw:,} bytes = "
                  f"{raw / MIB:.2f} MiB" + ("; the odd layer's EncV of each key coefficient as rows" if b2 and not sched
                                            else "") + ")")
            if sched:                # R4-3: panels only for the layers that run blocked
                print(f"  R4-3: 32-bit panels for the one-hot layers that run blocked ({resolve_blocks(blocks)}: "
                      + ("every one-hot layer, the back end's bounds not consulted); a tail stays 8-byte rows"
                         if resolve_blocks(blocks) == "all" else
                         f"exact K = 4 layers with L <= L_Q = {p.L_Q}); the other layers and a tail stay 8-byte rows"))

    if segs is not None:             # R4-2b: --cost segments
        print(f"\n-- segment cost model per message, us (P2: "
              + (f"schedule {schedule_text(p.schedule, p.Q)}, blocks {resolve_blocks(blocks)}" if sched else
                 f"{a2} two-bit + {b2} one-bit layers, L_Q={p.L_Q}")
              + f", l_q={p.l_q} KS digits" + (", K_0 derived" if a.p2_k0_derived else "") + "; design_stacka 4.4) --")
        t0 = segs[0]["segments_us"]["total"]
        rows = [[s] + [f"{x['segments_us'][s]:,.2f}" for x in segs] for s in COST_SEGMENTS + ("total",)]
        rows.append([f"ratio to {segs[0]['name']}"]
                    + [f"{x['segments_us']['total'] / t0:.3f}" if t0 > 0 else "-" for x in segs])
        print_table(["segment", *[x["name"] for x in segs]], rows)
        for x in segs:
            print(f"{x['name']}: back end {x['backend']}; " + (f"NTT {x['ntt']}; " if "ntt" in x else "")
                  + "MAC path and forward mode per layer"
                  + ("" if sched else " type") + ": "
                  + ", ".join(f"{t} {path} {mode}" for t, (path, mode) in x["plan"].items()) + f" | {x['label']}")
    else:
        print("\n-- cost model per message, units of C_N = N log2 N --")
        rows = []
        for s in [x for x in schemes if x != "legacy"]:
            t = {k: v / p.n / ntt_cost(p.N) for k, v in
                 cost_terms(p, s, **({"odd_ksaut": a.p2_odd_ksaut} if s == "p2" else {})).items()}
            rows.append([s] + [f"{x:,.2f}" for x in t.values()] + [f"{sum(t.values()):,.2f}"])
        print_table(["scheme", *cost_terms(p).keys(), "total"], rows)

    acc, acc_nl, tot = pacc(p.n, p.h, p.R)
    print(f"\n-- rejection sampling (exact) --\np_acc = {acc / tot:.6g}  delta = {delta_bits(acc, tot):.4f} bits  "
          f"(without the last-term rule: delta = {delta_bits(acc_nl, tot):.4f})")
    return 0


# ---------------------------------------------------------------------------
# pacc
# ---------------------------------------------------------------------------

def cmd_pacc(a) -> int:
    if not 0 < a.h <= a.n:
        raise InputError(f"need 0 < h <= n (got h={a.h}, n={a.n})")
    if min(a.lpos, a.kmin, a.mc) < 0:
        raise InputError(f"--lpos, --kmin and --mc must be >= 0 (got {a.lpos}, {a.kmin}, {a.mc})")
    n, h, R = a.n, a.h, 1 << a.lpos
    acc, acc_nl, tot = pacc(n, h, R)
    print(f"== p_acc (exact) n={n} h={h} R_pos=2^{a.lpos}={R} ==")
    print("rule: nonzero positions sorted descending p_0 > ... > p_{h-1}; d_i = p_i - p_{i+1}, "
          "d_{h-1} = p_{h-1};\n      accept iff every d_i < R_pos (C++ AmortizedScheme::gen_sk_key, "
          "incl. the last term)")
    print(f"C(n,h)        = {tot}\naccepted      = {acc}")
    print(f"p_acc         = {acc / tot:.10g}\ndelta         = -log2 p_acc = {delta_bits(acc, tot):.6f} bits"
          f"   (expected keygen trials {tot / acc:.3f})")
    print(f"without the last-term rule: p_acc = {acc_nl / tot:.10g}, delta = {delta_bits(acc_nl, tot):.6f}")

    print("\n-- delta for R = 2^k (same layout as the C++ REJECT_SAMPLING experiment, exact) --")
    rows, mc = [], None
    if a.mc:
        rng = random.Random(a.seed)
        mc = []
        for _ in range(a.mc):
            pos = sorted(rng.sample(range(n), h), reverse=True)
            mc.append(max([pos[i] - pos[i + 1] for i in range(h - 1)] + [pos[-1]]))
    def fmt_delta(d: float) -> str:
        return f"{d:.3f}" if d >= 1e-3 else f"{d:.2e}"

    for k in range(a.kmin, a.kmax + 1):
        c = pacc_counts(n, 1 << k, h)[0][h]
        r = [f"2^{k}", k, f"{c / tot:.6g}" if c < tot else "1 (all keys)",
             "-" if c == 0 else fmt_delta(delta_bits(c, tot))]
        if mc is not None:
            ok = sum(m < (1 << k) for m in mc)
            r += [ok, f"{ok / len(mc):.6g}", "-" if ok == 0 else fmt_delta(0.0 - math.log2(ok / len(mc)))]
        rows.append(r)
        if c == tot:
            break
    hdr = ["B", "log2(B)", "pass_rate (exact)", "delta"]
    if mc is not None:
        hdr += [f"MC pass ({a.mc})", "MC rate", "MC delta"]
    print_table(hdr, rows)
    return 0


# ---------------------------------------------------------------------------
# search
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class AccOption:
    label: str
    s2: float
    Q: int
    widths: tuple[int, ...]
    aut_widths: tuple[int, ...]


def search_acc_options(a, N: int) -> tuple[list[AccOption], list[str]]:
    """Candidate accumulators: the P1 list (optionally filtered by s2), optionally the
    `acc_near` largest NTT-friendly primes below each Q, with the doc widths and balanced
    widths for every digit count in --acc-L.  Skipped, with a note: a built-in Q that is not a
    prime = 1 mod 2N (N != 1024), and every Q with bit_width(Q - 1) > sum(--aut-widths); widths
    that do not cover bit_width(Q - 1) are dropped silently.  Returns (options, notes)."""
    known = [c.s2 for c in P1_CANDIDATES]
    wide = sorted(set(a.acc or ()) & {c.s2 for c in P4B_CANDIDATES})
    if wide:                         # R4-4: the 4b candidates are wider than the binary key f_Q = 1 + 4 f'
        raise InputError(f"search models the binary scheme (p = 2): s2 = {', '.join(f'{s:g}' for s in wide)} "
                         f"{'exceeds' if len(wide) == 1 else 'exceed'} Var(f_Q) = 8; the 4b candidates need msg_bits >= 2 "
                         "(design_presets 3.1)")
    bad = sorted(set(a.acc or ()) - set(known))
    if bad:
        raise InputError(f"no P1 candidate with s2 = {', '.join(f'{s:g}' for s in bad)} "
                         f"(have {', '.join(f'{s:g}' for s in known)})")
    sel = set(a.acc) if a.acc else set(known)
    Ls = parse_int_list(a.acc_L)
    aut = parse_widths(a.aut_widths) if a.aut_widths is not None else None
    out, seen, notes, aut_short = [], set(), [], []
    for c in P1_CANDIDATES:
        if c.s2 not in sel:
            continue
        Qs = ntt_primes_below(2 * N, c.Q, a.acc_near)
        if ntt_friendly(c.Q, N):
            Qs.insert(0, c.Q)
        else:
            notes.append(f"P1 candidate Q={c.Q:,} (s2={c.s2:g}) is not a prime = 1 mod 2N = {2 * N}: skipped"
                         + ("" if a.acc_near else " (--acc-near K adds the K largest such primes below it)"))
        for Q in Qs:
            bits = (Q - 1).bit_length()
            if aut and sum(aut) < bits:
                aut_short.append(Q)
                continue
            for w in [c.widths] + [balanced_widths(Q, L) for L in Ls]:
                if sum(w) < bits or (c.s2, Q, w) in seen:
                    continue
                seen.add((c.s2, Q, w))
                out.append(AccOption(f"s2={c.s2:g}", c.s2, Q, w, aut or w))
    if aut_short:
        qs = list(dict.fromkeys(aut_short))
        shown = ", ".join(f"{Q:,} ({(Q - 1).bit_length()} bits)" for Q in qs[:4])
        notes.append(f"--aut-widths {fmt_widths(aut)} covers {sum(aut)} bits < bit_width(Q-1) of Q = {shown}"
                     + (f" and {len(qs) - 4} more" if len(qs) > 4 else "") + ": these accumulator options are skipped")
    if not out:
        raise InputError("no accumulator option left" + (": " + "; ".join(notes) if notes else ""))
    return out, notes


def ks_front(n: int, N: int, bits: int, bases, sigma2: float, v: float) -> tuple:
    """Pareto front of external-KS gadgets for a key-switch modulus of `bits` bits: per l_q the
    (B_q, drop) with the least E_ks, keeping only entries whose E_ks decreases as l_q grows.
    Entries: (l_q, B_q, drop, E_ks), ascending l_q.  The modulus is q for `search`; for a gadget at
    Q' (R4-1) pass bits(Q') and KS_BASES_RAISED: E_ks is then at the scale of Q' (both terms carry the
    same (q/Q')^2, so the front is the same) and every drop below bits(Q') is tried."""
    best: dict[int, tuple] = {}
    for B in bases:
        for drop in range(bits):
            l = -(-(bits - drop) // log2_pow2(B))
            e = sum(E_ks_terms(n, N, l, B, drop, sigma2, v))
            if l not in best or e < best[l][3]:
                best[l] = (l, B, drop, e)
    front, emin = [], math.inf
    for l in sorted(best):
        if best[l][3] < emin:
            front.append(best[l])
            emin = best[l][3]
    return tuple(front)


def first_true(n: int, pred) -> int | None:
    """Smallest i in [0, n) with pred(i), for a monotone predicate (False...False True...True)."""
    lo, hi = 0, n
    while lo < hi:
        mid = (lo + hi) // 2
        if pred(mid):
            hi = mid
        else:
            lo = mid + 1
    return lo if lo < n else None


def read_security_csv(path: str, n: int) -> list[tuple[int, int, float]]:
    """Rows (q, h, lambda0) for this n from a CSV with header n,q,h,lambda0."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        missing = sorted({"n", "q", "h", "lambda0"} - set(reader.fieldnames or ()))
        if missing:
            raise InputError(f"{path}: missing column(s) {', '.join(missing)} (header must contain n,q,h,lambda0)")
        rows = []
        for r in reader:
            try:
                if int(r["n"]) != n:
                    continue
                q, h, lam = int(r["q"]), int(r["h"]), float(r["lambda0"])
            except (TypeError, ValueError):
                raise InputError(f"{path}, line {reader.line_num}: cannot parse n,q,h,lambda0 of {r}") from None
            if not 0 < h <= n:
                raise InputError(f"{path}, line {reader.line_num}: need 0 < h <= n (got h={h}, n={n})")
            rows.append((q, h, lam))
    return rows


@dataclass(frozen=True)
class SearchSpace:
    """(q, h) points of a search: a q range (primes grouped by bit length) or CSV rows."""

    desc: str
    hs: tuple[int, ...]
    q_classes: tuple[tuple[int, tuple[int, ...]], ...] = ()   # range mode: (bits, primes ascending)
    rows: tuple[tuple[int, int, float], ...] = ()              # CSV mode: (q, h, lambda0)


def search_space(a, n: int) -> SearchSpace:
    """Search points from --security-csv, or from the q / h ranges (defaults around the paper set)."""
    if a.security_csv:
        rows = read_security_csv(a.security_csv, n)
        good = tuple(r for r in rows if ntt_friendly(r[0], n))
        skipped = len(rows) - len(good)
        return SearchSpace(f"{len(good)} (q,h) rows from {a.security_csv}"
                           + (f" ({skipped} non NTT-friendly rows skipped)" if skipped else ""),
                           tuple(sorted({h for _, h, _ in good})), rows=good)
    ref = PAPER_BASE.get(n)
    h_lo = a.h_min if a.h_min is not None else (max(2, ref["h"] - 16) if ref else 16)
    h_hi = a.h_max if a.h_max is not None else min(n, ref["h"] + 16 if ref else 96)
    if h_lo < 1 or h_hi > n:
        raise InputError(f"the h range {h_lo}..{h_hi} must lie in [1, n = {n}] (--h-min / --h-max)")
    primes = ntt_primes(2 * n, a.q_min, a.q_max)
    classes = tuple((b, tuple(q for q in primes if q.bit_length() == b))
                    for b in sorted({q.bit_length() for q in primes}))
    return SearchSpace(f"h {h_lo}..{h_hi}, q in [{a.q_min:,}, {a.q_max:,}] ({len(primes)} primes = 1 mod {2 * n})",
                       tuple(range(h_lo, h_hi + 1)), q_classes=classes)


def exact_deltas(n: int, hs, lposes) -> dict[tuple[int, int], float]:
    """delta = -log2 p_acc for every (h, l_pos), one prefix-sum pass per l_pos."""
    out = {}
    for l_pos in lposes:
        w, _ = pacc_counts(n, 1 << l_pos, max(hs))
        for h in hs:
            out[h, l_pos] = delta_bits(w[h], math.comb(n, h))
    return out


def meets_target(x_t: float, q: int, Q: int, bracket: float, E_ms: float, E_ks: float) -> bool:
    """log2 p_fail <= target  <=>  erfc argument >= x_t = erfc^-1(2^target) (erfc decreases)."""
    return threshold(q) >= x_t * math.sqrt(2 * ((q / Q) ** 2 * bracket + E_ms + E_ks))


def smallest_feasible_q(q_classes, front, feasible):
    """Smallest q of the range meeting the target with some external-KS gadget, and the
    shortest gadget feasible at that q.  Within a bit-length class the gadget lengths are
    fixed and p_fail falls as q grows, so each gadget needs only a binary search."""
    for bits, qs in q_classes:
        gadgets = front(bits)
        cand = [qs[i] for g in gadgets
                if (i := first_true(len(qs), lambda j, g=g: feasible(qs[j], g))) is not None]
        if cand:
            q = min(cand)
            return q, next(g for g in gadgets if feasible(q, g))
    return None


def search_feasible(a, n: int, N: int, model: str, space: SearchSpace, lposes, deltas, accs, front) -> list[tuple]:
    """Feasible (q, h, l_pos, delta, accumulator option, gadget, lambda0) tuples.
    Range mode keeps, per (h, l_pos, accumulator), the smallest q meeting the target;
    CSV mode keeps every row with lambda0 - delta >= --min-security and the shortest gadget."""
    x_t = erfc_arg_for_log2(a.target)
    E_acc0, E_ms = 4 * N * V_FPRIME, 1 + 16 * N * V_FPRIME
    found = []
    for h in space.hs:
        for l_pos in lposes:
            dl = deltas[h, l_pos]
            if dl > a.max_delta:
                continue
            n_ep, n_aut = ep_terms(model, h, l_pos, odd_ksaut=a.p2_odd_ksaut)
            for acc in accs:
                br = (E_acc0 + n_ep * N * acc.s2 * sum(map(gamma2, acc.widths))
                      + n_aut * N * acc.s2 * sum(map(gamma2, acc.aut_widths)))

                def feasible(q, g, acc=acc, br=br):
                    return meets_target(x_t, q, acc.Q, br, E_ms, g[3])

                if space.rows:
                    for q, hh, lam in space.rows:
                        if hh == h and lam - dl >= a.min_security:
                            g = next((g for g in front(q.bit_length()) if feasible(q, g)), None)
                            if g:
                                found.append((q, h, l_pos, dl, acc, g, lam))
                elif hit := smallest_feasible_q(space.q_classes, front, feasible):
                    found.append((hit[0], h, l_pos, dl, acc, hit[1], None))
    return found


def cmd_search(a) -> int:
    n, N = a.n, a.N
    for opt, val in (("--n", n), ("--N", N)):
        if val < 2 or val & (val - 1):
            raise InputError(f"{opt} must be a power of two >= 2 (got {val})")
    if a.lpos_min < 0:
        raise InputError(f"--lpos-min must be >= 0 (got {a.lpos_min})")
    model, scheme = ("p2", "p2") if a.p2 else (a.model, "p0a")
    kw = {"odd_ksaut": a.p2_odd_ksaut} if a.p2 else {}
    accs, acc_notes = search_acc_options(a, N)
    bases = parse_int_list(a.bases)
    for B in bases:
        log2_pow2(B)                 # rejects bases that are not powers of two
    space = search_space(a, n)
    if not space.hs:
        raise InputError(f"empty search space ({space.desc})")
    lp_hi = a.lpos_max if a.lpos_max is not None else n.bit_length() - 3
    lposes = range(a.lpos_min, lp_hi + 1)
    deltas = exact_deltas(n, space.hs, lposes)
    lq_cap = math.inf if a.max_ksk_mib is None else int(a.max_ksk_mib * MIB // (N * n * 4))

    @lru_cache(maxsize=None)
    def front(bits):     # external-KS gadgets, shortest first, KSK size capped by --max-ksk-mib
        return tuple(g for g in ks_front(n, N, bits, bases, SIGMA2_BASE, V_FPRIME) if g[0] <= lq_cap)

    results = []
    for q, h, l_pos, dl, acc, (_, B, drop, _), lam in search_feasible(a, n, N, model, space, lposes, deltas,
                                                                     accs, front):
        p = Params("search", n, q, h, l_pos, acc.Q, acc.s2, acc.widths, acc.aut_widths, B, drop, N=N)
        nz = noise(p, model, **kw)
        results.append((cost_per_msg(p, scheme, **kw), q, nz.log2_pfail, p, nz, dl, lam))
    results.sort(key=lambda r: r[:3])

    print(f"== search n={n}: model={model}, cost={'P2' if a.p2 else 'after P0-A'}, target p_fail <= 2^{a.target:g} ==")
    print(f"space: {space.desc}; l_pos {a.lpos_min}..{lp_hi}; delta <= {a.max_delta:g}; "
          f"{len(accs)} accumulator options; KS bases {','.join(map(str, bases))}"
          + (f"; KSK <= {a.max_ksk_mib:g} MiB (l_q <= {lq_cap})" if a.max_ksk_mib is not None else ""))
    for note in acc_notes:
        print(f"note: {note}")
    if space.rows:
        print(f"security: ONLY the base-ring Lattice Estimator condition lambda0 - delta >= {a.min_security:g} is "
              f"checked (lambda0 from {a.security_csv}, delta exact).\n"
              f"          NOT checked: the base-ring DvW check and the accumulator DvW requirement (beta >= 335); "
              f"run both separately with the original estimator.sage (NTRUFatigue).")
    else:
        print("security: UNCHECKED (no --security-csv). q is the smallest NTT-friendly prime meeting the p_fail "
              "target; the ranking favours small h, which only a security table can justify.")
    if n in PAPER_BASE:
        p0 = paper_params(n)
        acc0, _, tot0 = pacc(n, p0.h, p0.R)
        print(f"reference paper-{n}: h={p0.h} l_pos={p0.l_pos} q={p0.q:,} -> 2^{noise(p0, model, **kw).log2_pfail:.1f}, "
              f"{transforms_per_msg(p0, scheme):,} transforms/msg, cost {cost_per_msg(p0, scheme, **kw):,.1f} C_N/msg, "
              f"delta {delta_bits(acc0, tot0):.2f}")
    print(f"{len(results)} feasible configurations; top {min(a.top, len(results))} by cost per message:")
    rows = []
    for k, (c, q, lp, p, nz, dl, lam) in enumerate(results[:a.top], 1):
        rows.append([k, p.h, p.l_pos, f"{dl:.2f}", f"{p.s2:g}", f"{p.Q:,}", fmt_widths(p.acc_widths),
                     f"{q:,} ({q.bit_length()}b)", f"({p.Bq},{p.l_q},{p.drop_q})", f"{nz.sigma:,.0f}", f"{lp:.1f}",
                     f"{transforms_per_msg(p, scheme):,}", f"{c:,.1f}", f"{bsk_bytes(p, scheme) / MIB:.1f}",
                     f"{ksk_bytes(p) / MIB:.0f}",
                     "UNCHECKED" if lam is None else f"{lam - dl:.1f} (lambda0 {lam:g})"])
    print_table(["#", "h", "l_pos", "delta", "s2", "Q", "acc widths", "q", "(B_q,l_q,drop)", "sigma",
                 "log2 p_fail", "transforms", "cost C_N", "BSK MiB", "KSK MiB", "lambda0-delta"], rows)
    return 0


# ---------------------------------------------------------------------------
# estimator inputs
# ---------------------------------------------------------------------------

def cmd_estimator_inputs(a) -> int:
    dvw = 'combined_attack_prob({q}, {n}, {var}, ntru="circulant", fixed_tours=8)'
    try:                             # R4-1 (section 5): read the Q' table of Param.h before printing anything
        tab = ks_table()
    except (OSError, ValueError) as e:
        raise InputError(f"section 5 needs the Q' table of include/Param.h: {e}; give --param-h") from None
    print("# Estimator inputs (NOTHING is estimated by this script)\n")
    print("Run every snippet with the ORIGINAL tools and record the outputs with the template in section 4:")
    print("* DvW estimator: `estimator.sage` of https://github.com/WvanWoerden/NTRUFatigue (Sage), unmodified.")
    print("* Lattice Estimator: https://github.com/malb/lattice-estimator (Sage).")
    print("The doc's beta values came from a Python port of the DvW estimator; they are listed for comparison only.\n")
    print("Input rule (doc, 必修 item 3): feed the NARROWER of key and noise.")
    print("* accumulator ring: the noise variance s2. f_Q = 1 + 4f' has variance 8 >= s2, and any two EncV rows")
    print("  give h_a * h_b^-1, an NTRU instance whose two halves are both noise (doc P1).")
    print("* base ring: the sparse-key variance h/n (narrower than the ternary noise variance 0.5).\n")

    print("## 1. DvW estimator (Sage)\n\n```sage")
    print('load("estimator.sage")   # NTRUFatigue/estimator/estimator.sage')
    print("# accumulator ring: N = 1024, lattice dimension 2048; requirement beta >= 335")
    for c in P1_CANDIDATES:
        print(f"{dvw.format(q=c.Q, n=N_ACC, var=float(c.s2))}   # s2={c.s2:g} {c.sampler}; doc (port): beta {c.beta_doc}")
    print("# base ring: input = sparse-key variance h/n")
    for n in NS_ALL:
        p = paper_params(n)
        ref = {1024: "doc estimate beta ~208-260 (91-106 bits): below 128", 2048: "doc: beta >= 471"}.get(n, "")
        print(f"{dvw.format(q=p.q, n=n, var=repr(p.h / n))}   # n={n} h={p.h}" + (f"; {ref}" if ref else ""))
    print("# sensitivity to the scaling of the two halves: rescaling the key half to the noise width is")
    print("# equivalent (for key recovery) to an isotropic instance with variance sqrt(h/n * 0.5):")
    for n in NS_ALL:
        p = paper_params(n)
        print("# " + dvw.format(q=p.q, n=n, var=repr(math.sqrt(p.h / n * 0.5))) + f"   # n={n} balanced scaling")
    print("```\n")

    print("## 2. Lattice Estimator (Sage), base ring as LWE\n")
    print("Secret: sparse ternary of weight h, modelled (as usual) by ND.SparseTernary with exactly h/2 entries +1")
    print("and h/2 entries -1. NOTE: this differs from the C++ sampler (include/Util.h generate_sparse_ternary),")
    print("which gives each of the h nonzero coefficients an independent uniform sign, so the number of +1 entries")
    print("is Binomial(h, 1/2) rather than exactly h/2. Both have coefficient variance h/n; the C++ key space")
    print("C(n,h)*2^h is larger than the modelled C(n,h)*C(h,h/2). Record this modelling choice with lambda0.")
    print("Error: ternary with P(0) = 1/2, i.e. variance 0.5 = CenteredBinomial(1); m = n samples.")
    print("lambda0 = log2(rop) of the cheapest attack.")
    print("The doc requires lambda0 - delta >= 128 with the exact delta of section 4. ND.SparseTernary changed its")
    print("positional argument order between versions, so keywords are used.\n\n```sage")
    print("from estimator import *")
    for n in NS_ALL:
        p = paper_params(n)
        print(f"base_{n} = LWE.Parameters(n={n}, q={p.q}, Xs=ND.SparseTernary(n={n}, p={p.h // 2}, m={p.h - p.h // 2}), "
              f"Xe=ND.CenteredBinomial(1), m={n}, tag=\"ntru-amort-base-n{n}-h{p.h}\")")
        print(f"LWE.estimate(base_{n})")
    print("```\n")

    print("## 3. P3-A two keys: inputs for the dense user key F and the sparse key f_s\n")
    print("With -DTWO_KEY=ON the users' ciphertexts, evk and the external KSK are under a dense ternary F, sampled")
    print("like the noise (P(0) = 1/2, variance 0.5), so key and noise have the same width. The sparse key f_s only")
    print("appears in K_l = (e_l + 2^l F) / f_s, l < L = bit_width(q-1): K_0 is an NTRU sample with secret f_s and")
    print("error e_0 + F (variance sigma_e^2 + 1/2); K_l - 2 K_(l-1) = (e_l - 2 e_(l-1)) / f_s adds L-1 more ring")
    print("samples with error sigma_e sqrt 5. So record two Lattice Estimator runs per set: K_0 alone (m = n, error")
    print("sigma_e) and a conservative bound giving the attacker all L n samples at the smallest error (m = L n,")
    print("error sigma_e). sigma_e below is the largest value keeping the predicted p_fail at 2^-64 for the VAR8")
    print("accumulator on the P0 path (scripts/noise_model.py twokey; the C++ report prints the value of each")
    print("build). e_l are rounded Gaussians.\n")
    print("```sage")
    print('load("estimator.sage")   # DvW')
    for n in NS_DOC:
        p = paper_params(n)
        print(f"{dvw.format(q=p.q, n=n, var=0.5)}   # n={n}: user key F (ternary, P(0)=1/2) and its noise: both 0.5")
    tk_rows = []
    for n in NS_DOC:
        for h in (paper_params(n).h, TWO_KEY_H[n]):
            pp = replace(p1_params(n, 8.0), h=h)
            sig = two_key_sigma_for(pp, "corrected", -64.0)
            tk_rows.append((n, pp, h, sig))
            print(f"{dvw.format(q=pp.q, n=n, var=repr(h / n))}   # n={n}: f_s weight h={h} (key h/n narrower than "
                  f"sigma_e^2 + 1/2 = {sig * sig + 0.5:.0f})")
    print("from estimator import *   # Lattice Estimator")
    for n, pp, h, sig in tk_rows:
        L = gadget_len(pp.q, 2)
        xs = f"Xs=ND.SparseTernary(n={n}, p={h // 2}, m={h - h // 2})"
        print(f"fs_{n}_h{h} = LWE.Parameters(n={n}, q={pp.q}, {xs}, Xe=ND.DiscreteGaussian(stddev={sig:.2f}), m={n}, "
              f"tag=\"ntru-amort-twokey-fs-n{n}-h{h}-K0\")")
        print(f"LWE.estimate(fs_{n}_h{h})   # K_0 alone; sigma_e = {sig:.2f} = 2^{math.log2(sig):.2f}, q/sigma_e = 2^{math.log2(pp.q / sig):.2f}")
        print(f"fs_{n}_h{h}_all = LWE.Parameters(n={n}, q={pp.q}, {xs}, Xe=ND.DiscreteGaussian(stddev={sig:.2f}), m={L * n}, "
              f"tag=\"ntru-amort-twokey-fs-n{n}-h{h}-all\")")
        print(f"LWE.estimate(fs_{n}_h{h}_all)   # conservative: all L={L} ring samples at the smallest error")
    print("```\n")

    print("## 4. Record template (fill every ____ from the original tools)\n")
    hdr = ["set", "ring", "ring degree", "lattice dim", "modulus", "log2 mod", "input variance", "scaling",
           "beta (original Sage)", "P[DSD first]", "lambda0 (Lattice Est.)", "delta (exact, this script)",
           "lambda0 - delta", "tool commit / date"]
    rows = []
    for c in P1_CANDIDATES:
        rows.append([f"acc s2={c.s2:g}", "accumulator", N_ACC, 2 * N_ACC, f"{c.Q:,}", f"{math.log2(c.Q):.2f}",
                     f"{c.s2:g} (noise s2; key var 8)", "none: both halves noise", f"____ (port {c.beta_doc})",
                     "____", "n/a", "n/a", "n/a", "____"])
    for n in NS_ALL:
        p = paper_params(n)
        acc, _, tot = pacc(n, p.h, p.R)
        rows.append([f"paper n={n}", "base", n, 2 * n, f"{p.q:,}", f"{math.log2(p.q):.2f}",
                     f"{p.h / n:.5f} (h/n={p.h}/{n}; noise 0.5)", "narrower side (key), halves not rescaled",
                     "____", "____", "____", f"{delta_bits(acc, tot):.3f} (R_pos=2^{p.l_pos})", "____", "____"])
    for n in NS_DOC:
        p = paper_params(n)
        rows.append([f"two-key F n={n}", "base (user key F)", n, 2 * n, f"{p.q:,}", f"{math.log2(p.q):.2f}",
                     "0.5 (F and noise both P(0)=1/2)", "none: halves alike", "____", "____", "n/a", "n/a", "n/a", "____"])
    for n, pp, h, sig in tk_rows:
        acc, _, tot = pacc(n, h, pp.R)
        rows.append([f"two-key f_s n={n} h={h}", "base (sparse key)", n, 2 * n, f"{pp.q:,}", f"{math.log2(pp.q):.2f}",
                     f"{h / n:.5f} (h/n; error sigma_e={sig:.1f})", "narrower side (key), halves not rescaled",
                     "____", "____", "____ (K_0) / ____ (all K_l)", f"{delta_bits(acc, tot):.3f} (R_pos=2^{pp.l_pos})",
                     "____", "____"])
    print_table(hdr, rows)
    estimator_inputs_s4(tab, dvw, hdr)
    estimator_inputs_s5(dvw, hdr)    # R4-4: sections 6 (4b, S5) and 7 (4c, f_s at sigma_min)
    estimator_inputs_4c(dvw, hdr)
    return 0


S4_PRESETS = {2048: 26, 4096: 27, 8192: 27}                  # R4-1 presets (KS_QBITS per n, docs/IMPROVEMENTS.md)
S4_BETA_MIN = {2048: 331, 4096: 328, 8192: 324}               # DvW requirement, lattice dimension 2n (TCHES Table 4)
S4_LE_ROWS = ((2048, 26), (2048, 28), (4096, 27), (8192, 27))   # Lattice Estimator rows: presets, n=2048 2-digit option
S4_CONTINGENCY = (2.0, 8.0)        # n=2048 only: variance of F and of the KSK error with TWO_KEY_DIST (not implemented)


def estimator_inputs_s4(tab: KsTable, dvw: str, hdr) -> None:
    """estimator-inputs section 5 (R4-1): S4 = the user key F at Q' (DvW grid over the whole Q' table of
    Param.h, Lattice Estimator rows with m = 2n and m = N l'_max n), and f_s at the floor sigma_e = 1."""
    print("\n## 5. R4-1 raised KS: S4\n")
    print("With -DTWO_KEY=ON -DKS_QBITS=b the external key switch runs at Q' = ks_mod_for_bits(b) of include/Param.h,")
    print("the largest prime = 1 mod 2^14 below 2^b (b = 22..30), under the dense user key F:")
    print("KSK_ij = (e_ij + g'_j f_Q[i]) F^-1 mod Q' (i < N, j < l'). This is a new NTRU instance, S4: dimension n,")
    print("modulus Q', key F ternary with P(0) = 1/2 (variance 0.5), error e_ij of the same distribution, N l' ring")
    print("samples. Rows with f_Q[i] = 0 are e/F; the ratio of two rows is e_a/e_b. DvW input: the narrower of key and")
    print("error, 0.5. Lattice Estimator: LWE with secret F = CenteredBinomial(1) and error CenteredBinomial(1). The users'")
    print("ciphertexts and evk under F stay at q (the \"two-key F\" rows of section 3).")
    print("Gate: the R4-1 presets (n=2048: KS_QBITS=26 with the gadget (64, 3, 8); n=4096 / 8192: KS_QBITS=27 with the")
    print("default gadget (256, 2, 11); docs/IMPROVEMENTS.md) may be claimed only after 5.1-5.3 pass with the ORIGINAL")
    print("tools: DvW beta >= 331 / 328 / 324 for n = 2048 / 4096 / 8192 (lattice dimension 2n, the TCHES Table 4 cost")
    print("model), lambda0 >= 128 for S4 and lambda0 - delta >= 128 for f_s in the Lattice Estimator. Run n=2048 first:")
    print("it is the only n whose Q' may be near the DvW boundary. Record the outputs in 5.4.")
    print("Not covered by any estimator (state them as assumptions): the key cycle F -> f_s -> f_Q -> F (circular/KDM")
    print("security; the two-key mode already has it, R4-1 moves only the f_Q -> F edge to Q'); F used at two moduli")
    print("(q for users and evk, Q' for the KSK) taken as separate instances; the multi-sample lattice of several KSK rows.")

    print("\n### 5.1 DvW estimator: S4 for every b of the table\n\n```sage")
    print('load("estimator.sage")   # NTRUFatigue/estimator/estimator.sage (DvW), unmodified')
    print("# S4: dense user key F (ternary, P(0)=1/2, variance 1/2) and external-KSK error (same distribution) at Q'.")
    print("# Input = the narrower of key and error = 0.5. Requirement: beta >= "
          + " / ".join(str(S4_BETA_MIN[n]) for n in NS_DOC) + " (lattice dim " + " / ".join(str(2 * n) for n in NS_DOC) + ").")
    print("# presets: " + ", ".join(f"n={n} KS_QBITS={b}" for n, b in S4_PRESETS.items()) + "; run n=2048 first")
    for n in NS_DOC:
        for b, Qk in sorted(tab.mod.items()):
            print(f"{dvw.format(q=Qk, n=n, var=0.5)}   # S4 n={n} KS_QBITS={b} (log2 Q'={math.log2(Qk):.3f})")
            if Qk <= paper_params(n).q:   # kept from the design grid (design_ks 7.2), but not a usable configuration
                print(f"#   no need to run the line above: Q' <= q = {paper_params(n).q} at n={n}, so CMake, "
                      f"set_ks_modulus() and noise_model.py refuse KS_QBITS={b} there")
    print("# contingency (TWO_KEY_DIST=CBD<eta>: F and KSK error both variance eta/2), n=2048 only; only if S4 fails at")
    print("# n=2048 (design_ks 5.4); TWO_KEY_DIST is not implemented")
    for var in S4_CONTINGENCY:
        for b, Qk in sorted(tab.mod.items()):
            if b >= S4_PRESETS[2048]:    # the n=2048 preset's b and above (design_ks 7.2)
                print(f"{dvw.format(q=Qk, n=2048, var=var)}   # S4 n=2048 KS_QBITS={b}, variance {var}")
    print("```\n")

    print("### 5.2 Lattice Estimator: S4 as LWE\n")
    print(f"m = 2n, and m = N l'_max n with l'_max = {KS_MAX_L_RAISED}: every KSK row of the longest gadget CMake accepts at")
    print("Q' (the 3- and 4-bit lookup tables may use l' = 3-4 at the same Q', critique F9).\n\n```sage")
    print("from estimator import *   # Lattice Estimator: S4 as LWE (secret F, error e; rows with f_Q[i] = 0 have b = 0)")
    for n, b in S4_LE_ROWS:
        Qk, name = tab.mod[b], f"S4_{n}_b{b}"
        xs = "Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1)"
        print(f"{name} = LWE.Parameters(n={n}, q={Qk}, {xs}, m={2 * n}, tag=\"ntru-amort-r4-S4-n{n}-b{b}\")")
        print(f"LWE.estimate({name})")
        print(f"{name}_all = LWE.Parameters(n={n}, q={Qk}, {xs}, m={N_ACC * KS_MAX_L_RAISED * n}, "
              f"tag=\"ntru-amort-r4-S4-n{n}-b{b}-all\")")
        print(f"LWE.estimate({name}_all)   # conservative: every KSK row of a gadget with l' = {KS_MAX_L_RAISED} "
              f"(N l' = {N_ACC * KS_MAX_L_RAISED} ring samples)")
    print("```\n")

    print("### 5.3 f_s at the floor sigma_e = 1\n")
    print("Every R4 preset is a two-key build whose sigma_e is tuned (the largest within P_FAIL_CLAIM - 2), so f_s is")
    print("recorded once per n at sigma_e = 1, the floor setup_two_key() enforces: the attacks the Lattice Estimator")
    print("models do not get easier with a larger error [Inf], so one run per n covers every preset (plan C4). h is the")
    print("paper weight. K_0 alone (m = n) and all L = bit_width(q-1) ring samples (m = L n), both at error stddev")
    print("sigma_e = 1 (conservative: K_0's error e_0 + F has variance sigma_e^2 + 1/2, the differences K_l - 2 K_(l-1)")
    print("have 5 sigma_e^2). The DvW input min(h/n, sigma_e^2 + 1/2) = h/n does not depend on sigma_e: the base-ring")
    print("lines of section 1 cover f_s.\n\n```sage")
    print("from estimator import *   # Lattice Estimator")
    fs_rows = []
    for n in NS_DOC:
        p = paper_params(n)
        L, h = gadget_len(p.q, 2), p.h
        xs = f"Xs=ND.SparseTernary(n={n}, p={h // 2}, m={h - h // 2})"
        name = f"fs_{n}_h{h}_floor"
        print(f"{name} = LWE.Parameters(n={n}, q={p.q}, {xs}, Xe=ND.DiscreteGaussian(stddev=1.0), m={n}, "
              f"tag=\"ntru-amort-r4-fs-n{n}-h{h}-floor-K0\")")
        print(f"LWE.estimate({name})   # K_0 alone; sigma_e = 1, q/sigma_e = 2^{math.log2(p.q):.2f}")
        print(f"{name}_all = LWE.Parameters(n={n}, q={p.q}, {xs}, Xe=ND.DiscreteGaussian(stddev=1.0), m={L * n}, "
              f"tag=\"ntru-amort-r4-fs-n{n}-h{h}-floor-all\")")
        print(f"LWE.estimate({name}_all)   # conservative: all L={L} ring samples at the smallest error")
        fs_rows.append((n, p))
    print("```\n")

    print("### 5.4 Record template (fill every ____ from the original tools)\n")
    rows = []
    for n, b in S4_LE_ROWS:
        Qk = tab.mod[b]
        rows.append([f"S4 n={n} b={b}" + (" (preset)" if S4_PRESETS[n] == b else ""), "KSK at Q' (user key F)", n,
                     2 * n, f"{Qk:,}", f"{math.log2(Qk):.3f}", "0.5 (F and e both P(0)=1/2)", "none: halves alike",
                     f"____ (need >= {S4_BETA_MIN[n]})", "____", "____ (m=2n) / ____ (all)", "n/a",
                     "n/a (need lambda0 >= 128)", "____"])
    for n, p in fs_rows:
        acc, _, tot = pacc(n, p.h, p.R)
        rows.append([f"f_s floor n={n} h={p.h}", "base (sparse key)", n, 2 * n, f"{p.q:,}", f"{math.log2(p.q):.2f}",
                     f"{p.h / n:.5f} (h/n; error sigma_e=1)", "narrower side (key), halves not rescaled",
                     "section 1 (h/n)", "section 1", "____ (K_0) / ____ (all K_l)",
                     f"{delta_bits(acc, tot):.3f} (R_pos=2^{p.l_pos})", "____", "____"])
    print_table(hdr, rows)
    print("\nAdd a row for every other b you run (5.1 lists the whole table).")


# R4-4 (4b) LWE view of f': every accumulator preset (paper and P1 at their Q, the 4b candidates at the Param.h Q, VAR64
# also at its fit prime): (name, s2, Q, error distribution of the Lattice Estimator)
S5_LWE_ROWS = (("paper", 0.5, Q_PAPER, "ND.CenteredBinomial(1)"), ("VAR2", 2.0, 5_308_417, "ND.Uniform(-2, 2)"),
               ("VAR4", 4.0, 11_778_049, "ND.Uniform(-3, 3)"), ("VAR8", 8.0, 25_417_729, "ND.CenteredBinomial(16)"),
               *((f"VAR{c.s2:g}", c.s2, c.Q, f"ND.CenteredBinomial({int(2 * c.s2)})") for c in P4B_CANDIDATES[:3]),
               ("VAR64_fit", 64.0, 209_651_713, "ND.CenteredBinomial(128)"),
               (f"VAR{P4B_CANDIDATES[3].s2:g}", P4B_CANDIDATES[3].s2, P4B_CANDIDATES[3].Q, "ND.CenteredBinomial(256)"))
S5_BETA_MIN = 335                  # DvW requirement of the accumulator ring (N = 1024, lattice dimension 2048), as P1


def estimator_inputs_s5(dvw: str, hdr) -> None:
    """estimator-inputs section 6 (R4-4 4b, design_presets 3.2 / 3.7): S5 = the accumulator with noise wider than 8 at
    an extrapolated Q (DvW at the fit, -0.5 and -1 bit primes and the Param.h presets) and the LWE view of f' for
    every preset."""
    A, B = acc_fit()
    v128 = P4B_CANDIDATES[3]
    rule_q = prime_below(dvw_log2Q(v128.s2) - 1.0)
    print("\n## 6. R4-4 4b: accumulator noise wider than 8 (S5)\n")
    print("With R4-4 the noise of bsk/ksk_aut may be as wide as the accumulator key f_Q = 1 + 2p f' (p = 2^MSG_BITS):")
    print("s2 <= Var(f_Q) = 2p^2 (CMake, gen_sk_key() and noise_model.py refuse more), so the DvW input min(Var(f_Q), s2)")
    print("is s2. The presets ACC_PARAM=VAR16 / VAR32 / VAR64 / VAR128 (noise CBD(2 s2); MSG_BITS >= 2 / 2 / 3 / 3) take")
    print("Q from a fit to the DvW boundary of the four P1 presets, (ln Q)^2 = A + B ln s2 with "
          f"A = {A:.5f}, B = {B:.5f}")
    print("(noise_model.py accvar): Q is EXTRAPOLATED from the DvW fit (A, B), NOT estimated. No security claim for")
    print("s2 > 8 before 6.1 and 6.2 pass with the ORIGINAL tools.")
    print("A second instance DvW does not cover (design_presets 3.2): f_Q = 1 + 2p f', so every EncV or ksk_aut row c with")
    print("a guessable message gives (2p c) f' - e = -c (+ known terms) mod Q: ring-LWE with secret f' (ternary,")
    print("P(0) = 1/2) and error e, the bsk/ksk_aut noise (the \"LWE view of f'\"). It has never been run for any preset,")
    print("VAR8 and the older ones included, so 6.2 lists it for every preset.")
    print(f"Decision rule (plan C1): for each s2 the largest candidate <= 2^27.6 with beta >= {S5_BETA_MIN} (6.1) and "
          "lambda >= 128 (6.2)")
    print("becomes the preset Q; then Phase B of the 3/4-bit presets is re-derived (S5b, `lutpresets --acc-q`). VAR128")
    print(f"lies outside the rule: its preset {v128.Q:,} (2^{math.log2(v128.Q):.3f}, also above 21 Q < 2^32) is an "
          "experimental")
    print(f"placeholder at the fit prime, listed for information; the rule's s2 = {v128.s2:g} candidate would be "
          f"{rule_q:,} (2^{math.log2(rule_q):.3f}),")
    print("the -1 bit prime of 6.1.")

    print(f"\n### 6.1 DvW estimator (N = {N_ACC}, beta >= {S5_BETA_MIN})\n\n```sage")
    print('load("estimator.sage")   # NTRUFatigue/estimator/estimator.sage (DvW), unmodified')
    print(f"# S5: accumulator N = {N_ACC}, lattice dim {2 * N_ACC}; requirement beta >= {S5_BETA_MIN} (as for VAR2/4/8); "
          "input = min(Var(f_Q), s2) = s2")
    dvw_rows = []
    for c in P4B_CANDIDATES:
        for Q, role in accvar_rows(c.s2)[1]:
            dvw_rows.append((c, Q, role))
            print(f"{dvw.format(q=Q, n=N_ACC, var=float(c.s2))}   # VAR{c.s2:g}: Q = 2^{math.log2(Q):.3f}, {role}")
    print("```\n")

    print("### 6.2 Lattice Estimator: the LWE view of f' (every preset)\n")
    print("Secret f' = ND.CenteredBinomial(1) (ternary, P(0) = 1/2); error the bsk/ksk_aut noise of the preset; dimension")
    print(f"n = N = {N_ACC} (the accumulator degree, not the base n); m = 2N = {2 * N_ACC} (two ring samples) and "
          f"m = 16N = {16 * N_ACC}")
    print("(conservative: many EncV / ksk_aut rows). VAR64 also at its fit prime 209,651,713.\n\n```sage")
    print("from estimator import *   # Lattice Estimator: LWE view of the accumulator (secret f', error the bsk noise)")
    for name, s2, Q, xe in S5_LWE_ROWS:
        base = f"acc_lwe_{name}"
        for m, suf, note in ((2 * N_ACC, "", f"s2 = {s2:g}, log2(Q/sigma) = {math.log2(Q / math.sqrt(s2)):.2f}"),
                             (16 * N_ACC, "_m16N", "conservative, 16 N samples")):
            print(f"{base}{suf} = LWE.Parameters(n={N_ACC}, q={Q}, Xs=ND.CenteredBinomial(1), Xe={xe}, m={m}, "
                  f"tag=\"ntru-amort-r4-acc-lwe-{name.replace('_', '-')}-Q{Q}{suf.replace('_', '-')}\")")
            print(f"LWE.estimate({base}{suf})   # {name}: {note}")
    print("```\n")

    print("### 6.3 Record template (fill every ____ from the original tools)\n")
    rows = []
    for c, Q, role in dvw_rows:
        k = msg_bits_for_noise(c.s2)
        rows.append([f"S5 VAR{c.s2:g} {role.split(' (')[0]}", "accumulator (DvW)", N_ACC, 2 * N_ACC, f"{Q:,}", f"{math.log2(Q):.3f}",
                     f"{c.s2:g} (noise s2; key var {2 * 4 ** k} at MSG_BITS >= {k})", "none: both halves noise",
                     f"____ (need >= {S5_BETA_MIN})", "____", "n/a (LWE view: 6.2)", "n/a", "n/a", "____"])
    for name, s2, Q, xe in S5_LWE_ROWS:
        rows.append([f"acc LWE view {name}", "accumulator, LWE view of f'", N_ACC, 2 * N_ACC, f"{Q:,}",
                     f"{math.log2(Q):.3f}", f"secret 0.5 (f'); error {s2:g} ({xe.replace('ND.', '')})",
                     "LWE: secret f', error the bsk noise", "n/a (DvW: 6.1 / section 4)", "n/a",
                     "____ (m=2N) / ____ (m=16N)", "n/a", "n/a (need lambda0 >= 128)", "____"])
    print_table(hdr, rows)


R4_4_FS_ROWS = ((2048, 35, (7, 8)), (4096, 26, (9, 10)), (8192, 23, (10, 11)))   # 4c: (n, h, l_pos) of design_presets 4.3
R4_4_QSIGMA_BITS = 15             # GP25's level q/sigma_e = 2^15 (design_presets 4.3)


def estimator_inputs_4c(dvw: str, hdr) -> None:
    """estimator-inputs section 7 (R4-4 4c, design_presets 4.5): the sparse key f_s with the smaller h at the floor
    sigma_e = sigma_min = q/2^15, the weakest sigma_e a TWO_KEY_QSIGMA_BITS=15 build can pick."""
    b = R4_4_QSIGMA_BITS
    print(f"\n## 7. R4-4 4c: two keys with a smaller h, f_s at the floor sigma_min = q/2^{b}\n")
    print(f"With -DTWO_KEY=ON -DHAMMING=h -DTWO_KEY_QSIGMA_BITS={b} a build refuses a sigma_e below sigma_min = "
          f"max(1, q/2^{b})")
    print(f"(GP25's level q/sigma_e = 2^{b}). sigma_min is the weakest sigma_e such a build can pick (the automatic "
          "sigma_e, the")
    print("largest within P_FAIL_CLAIM - 2, is at or above it), so f_s is recorded at sigma_e = sigma_min. The DvW input")
    print("min(h/n, sigma_e^2 + 1/2) = h/n does not depend on sigma_e. As in section 2, ND.SparseTernary models exactly")
    print("h/2 entries +1 and h/2 entries -1, while the C++ sampler gives each of the h nonzero coefficients an "
          "independent")
    print("sign (a larger key space): record this modelling choice with lambda0. The record needs lambda0 - delta >= 128")
    print("with the exact delta of the build's l_pos (7.3; the C++ report prints it as \"rejection sampling of the "
          "sparse key\").")
    print("These configurations are candidates gated by these runs (design_presets 4.3): none is a preset before they "
          "pass.")
    print("\n### 7.1 DvW estimator (input h/n)\n\n```sage")
    print('load("estimator.sage")   # DvW: input min(h/n, sigma_e^2 + 1/2) = h/n')
    for n, h, _ in R4_4_FS_ROWS:
        q = paper_params(n).q
        print(f"{dvw.format(q=q, n=n, var=repr(h / n))}   # n={n} f_s h={h}")
    print("```\n")
    print(f"### 7.2 Lattice Estimator: K_0 alone (m = n) and all K_l (m = L n, L = bit_width(q-1)) at sigma_e = "
          f"sigma_min\n\n```sage")
    print("from estimator import *   # Lattice Estimator")
    for n, h, _ in R4_4_FS_ROWS:
        q = paper_params(n).q
        sig, L = two_key_sigma_floor(q, b), gadget_len(q, 2)
        xs = f"Xs=ND.SparseTernary(n={n}, p={h // 2}, m={h - h // 2})"
        name = f"fs_{n}_h{h}_sigmamin"
        print(f"{name} = LWE.Parameters(n={n}, q={q}, {xs}, Xe=ND.DiscreteGaussian(stddev={sig:.2f}), m={n}, "
              f"tag=\"ntru-amort-r4-4c-fs-n{n}-h{h}-sigmamin-K0\")")
        print(f"LWE.estimate({name})   # K_0 alone; sigma_e = sigma_min = q/2^{b} = {sig:.2f}")
        print(f"{name}_all = LWE.Parameters(n={n}, q={q}, {xs}, Xe=ND.DiscreteGaussian(stddev={sig:.2f}), m={L * n}, "
              f"tag=\"ntru-amort-r4-4c-fs-n{n}-h{h}-sigmamin-all\")")
        print(f"LWE.estimate({name}_all)   # conservative: all L={L} ring samples at sigma_min")
    print("```\n")
    print("### 7.3 Record template (fill every ____ from the original tools)\n")
    rows = []
    for n, h, lposes in R4_4_FS_ROWS:
        q = paper_params(n).q
        sig = two_key_sigma_floor(q, b)
        for lp in lposes:
            acc, _, tot = pacc(n, h, 1 << lp)
            rows.append([f"two-key f_s n={n} h={h} l_pos={lp}", "base (sparse key)", n, 2 * n, f"{q:,}",
                         f"{math.log2(q):.2f}", f"{h / n:.5f} (h/n; error sigma_min={sig:.2f})",
                         "narrower side (key), halves not rescaled", "____ (7.1)", "____ (7.1)",
                         "____ (K_0) / ____ (all K_l)", f"{delta_bits(acc, tot):.3f} (R_pos=2^{lp})", "____", "____"])
    print_table(hdr, rows)


# ---------------------------------------------------------------------------
# selftest
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# lut (P3-C)
# ---------------------------------------------------------------------------

LUT_ACCS = (("paper", None), ("VAR2", 2.0), ("VAR4", 4.0), ("VAR8", 8.0))


def lut_accs(spec: str | None) -> list[tuple[str, float | None]]:
    """lut --acc '8,64': the accumulators to tabulate, as (row name, s2; None = the paper set); default LUT_ACCS.
    R4-4: 16..128 are the 4b candidates (P4B_CANDIDATES)."""
    if spec is None:
        return list(LUT_ACCS)
    known = {0.5: ("paper", None)} | {c.s2: (f"VAR{c.s2:g}", c.s2) for c in P1_CANDIDATES[1:] + P4B_CANDIDATES}
    try:
        vals = [float(t) for t in spec.split(",") if t.strip()]
    except ValueError:
        raise InputError(f"invalid --acc {spec!r} (expected a comma list of s2, e.g. 8,64)") from None
    bad = [v for v in vals if v not in known]
    if not vals or bad:
        raise InputError(f"invalid --acc {spec!r}: every s2 must be an accumulator candidate "
                         f"({', '.join(f'{s:g}' for s in known)}; 0.5 = the paper set)")
    return [known[v] for v in dict.fromkeys(vals)]


def parse_targets(s: str | None) -> tuple[float, ...]:
    """--targets '-64,-100' -> (-64.0, -100.0): log2 p_fail targets, each < 0."""
    if s is None:
        return (-64.0, -100.0)
    try:
        ts = tuple(float(t) for t in s.split(",") if t.strip())
    except ValueError:
        raise InputError(f"invalid targets {s!r} (expected e.g. -64,-100)") from None
    if not ts or max(ts) >= 0:
        raise InputError(f"invalid targets {s!r}: need at least one log2 p_fail target, each < 0")
    return ts


def ks_base_params(p: Params, a) -> Params:
    """lut/twokey: R4-1 --ks-qbits b puts the external key switch at Q' with the default gadget of
    Param.h; --Bq/--drop set the gadget (at Q' with --ks-qbits, else at q)."""
    if a.ks_qbits:
        B, drop = raised_gadget(a.ks_qbits)
        p = replace(p, ks_qbits=a.ks_qbits, Bq=B, drop_q=drop)
    if a.Bq is not None:
        p = replace(p, Bq=a.Bq)
    if a.drop is not None:
        p = replace(p, drop_q=a.drop)
    replace(p, tk_sigma=max(p.tk_sigma, 1.0) if p.ks_qbits else p.tk_sigma).check()
    return p


def ks_ns(a) -> tuple[list[int], list[str]]:
    """lut/twokey: the n to tabulate (--n, else every documented n) and a note per n left out. R4-1:
    without --n, an n that cannot take --ks-qbits b (n=8192 with b=22: Q' <= q) is left out with a
    note instead of stopping the command; when no n can take it, that error stops the command."""
    if a.n or not a.ks_qbits:
        return ([a.n] if a.n else list(NS_DOC)), []
    ns, notes, first = [], [], None
    for n in NS_DOC:
        try:
            ks_base_params(replace(paper_params(n), tk_sigma=1.0), a)
            ns.append(n)
        except InputError as e:
            first = first or e
            notes.append(f"R4-1: n={n} left out: {e}")
    if not ns:
        raise first
    return ns, notes


def ks_header(a, ns) -> str:
    """lut/twokey: one line describing the raised key switch of --ks-qbits ('' at q)."""
    if not a.ks_qbits:
        given = [f"{k}={v}" for k, v in (("B_q", a.Bq), ("drop", a.drop)) if v is not None]
        return f" External KS gadget at q with {', '.join(given)}." if given else ""
    p = ks_base_params(replace(paper_params(ns[0]), tk_sigma=1.0), a)
    return (f" R4-1: external key switch at Q'={p.ks_mod:,} (KS_QBITS={p.ks_qbits}, include/Param.h) under F, "
            f"gadget at Q' (B',l',drop')=({p.Bq},{p.l_q},{p.drop_q}); E_ms/E_ks are the raised terms.")


def cmd_lut(a) -> int:
    """P3-C: lookup tables on Z_p, p = 2^k. For each base ring, accumulator set and blind
    rotation (P0 = 1-bit CMux, corrected model; P2 with E_ksaut once for an odd last layer):
    sigma and p_fail with the preset external-KS gadget, and the shortest KS gadget reaching
    2^-64 / 2^-100 (--targets) with its cost per message relative to the binary scheme on the same
    set.  k = 1 rows use the NAND formula (q/16 - 5/4); k >= 2 rows the LUT one (half box q/(4p),
    kappa outputs summed, plus the rounding of the input to Z_2N).  R4-1 --ks-qbits b: the key
    switch at Q' (gadget at Q', searched over bases 2..1024 with l' <= 4) with two keys at the
    floor sigma_e = 1.  R4-3 --schedule S / --acc-drop-bits W: the P2 rows use that P2 schedule (per-layer model, E_ksaut
    once with a tail); without --n only the n whose l_pos + 1 is the schedule's bit sum, and with --acc-drop-bits only
    the sets whose accumulator gadget's lowest digit is W bits."""
    ns, notes = ks_ns(a)
    bits = parse_int_list(a.msg_bits) if a.msg_bits else [1, 2, 3]
    targets = parse_targets(a.targets)
    raised = bool(a.ks_qbits)
    lname = "l'" if raised else "l_q"
    accs = lut_accs(getattr(a, "acc", None))

    def too_wide(k, s2):             # R4-4 (4b): the noise rule s2 <= 2p^2 refuses message width k
        return s2 is not None and k >= 1 and 2 * 4 ** k < s2
    for acc_name, s2 in accs:        # one note per accumulator
        skipped = [k for k in bits if too_wide(k, s2)]
        if skipped:
            notes.append(f"{acc_name} (s2 = {s2:g}) needs msg_bits >= {msg_bits_for_noise(s2)}: "
                         f"k = {', '.join(map(str, skipped))} skipped")
    spec, acc_drop = a.schedule, acc_drop_bits_arg(a.acc_drop_bits)
    if spec is not None or acc_drop:      # R4-3
        if spec and not a.n:
            nbits = sum(int(t[0]) for t in spec.split(",") if t and "0" <= t[0] <= "9")
            keep = [n for n in ns if PAPER_BASE[n]["l_pos"] + 1 == nbits]
            notes += [f"R4-3: n={n} left out: l_pos + 1 = {PAPER_BASE[n]['l_pos'] + 1}, the schedule has {nbits} bits"
                      for n in ns if n not in keep]
            if not keep:
                raise InputError(f"--schedule {spec}: no n with l_pos + 1 = {nbits} (n=2048: 8, 4096: 10, 8192: 11 bits)")
            ns = keep
    rows = []
    for n in ns:
        for acc_name, s2 in accs:
            ks = [k for k in bits if not too_wide(k, s2)]
            if not ks:
                continue
            base = paper_params(n) if s2 is None else p1_params(n, s2)
            if s2 is not None and s2 > 8:    # checked at an admitted message width (the cost does not depend on it)
                base = replace(base, msg_bits=msg_bits_for_noise(s2))
            base = ks_base_params(replace(base, tk_sigma=1.0) if raised else base, a)
            p2kw = {"odd_ksaut": True, "k0_derived": a.p2_k0_derived}
            for label, model, scheme, kw in (("P0", "corrected", "p0a", {}), ("P2", "p2", "p2", p2kw)):
                ckw = {"odd_ksaut": True} if scheme == "p2" else {}
                pb = base
                if scheme == "p2" and (spec is not None or acc_drop):
                    if acc_drop and base.acc_widths[0] != acc_drop:
                        notes.append(f"R4-3: n={n} {acc_name} P2 left out: ACC_DROP_BITS={acc_drop}, the lowest digit of "
                                     f"{fmt_widths(base.acc_widths)} is {base.acc_widths[0]} bits")
                        continue
                    pb = replace(base, schedule=parse_schedule(spec or "", base.Q, base.l_pos, base.acc_widths,
                                                               acc_drop), acc_drop=acc_drop)
                    label = "P2 " + schedule_text(pb.schedule, pb.Q)
                ref_cost = cost_per_msg(pb, scheme, **ckw)
                for k in ks:
                    p = replace(pb, msg_bits=k)
                    p.check()
                    r = noise(p, model, **kw)
                    lp = r.log2_pfail_lut(a.kappa) if k > 1 else r.log2_pfail
                    cells = []
                    for t in targets:
                        best = min_lq_lut(p, model, t, a.kappa, **kw) if k > 1 else min_lq(p, model, t, **kw)
                        if best is None:
                            cells.append("unreachable")
                            continue
                        l, B, drop, v = best
                        c = cost_per_msg(replace(p, Bq=B, drop_q=drop), scheme, **ckw)
                        cells.append(f"{lname}={l} ({B},{drop}) {v:.0f} cost {c / ref_cost:.3f}x")
                    rows.append([str(n), acc_name, label, str(p.p_msg), f"{r.sigma:,.1f}" if raised else f"{r.sigma:,.0f}",
                                 f"{p.q / (4 * p.p_msg) if k > 1 else threshold(p.q):,.0f}",
                                 f"({p.Bq},{p.l_q},{p.drop_q}) {lp:.1f}", *cells])
    print(f"P3-C lookup tables (kappa={a.kappa:g}; k=1 rows: binary NAND formula). Cost: the model of the appendix "
          f"per message, relative to the binary scheme with the preset KS gadget on the same set."
          + ks_header(a, ns) + (" Two keys at the floor sigma_e = 1 (p_fail with the switch); searched gadgets at Q': "
                                f"bases 2..1024, l' <= {KS_MAX_L_RAISED}." if raised else "")
          + (" R4-4 4b rows (s2 > 8): Q extrapolated from the DvW fit (S5), not estimated; their cost reference is the "
             "same set at msg_bits = 1, which the noise rule s2 <= 2p^2 refuses (a cost reference only)."
             if any(s2 is not None and s2 > 8 for _, s2 in accs) else "")
          + (" R4-3: the P2 rows use the P2 schedule of the BR column (per-layer model, E_ksaut once with a tail; cost "
             "relative to the binary scheme with the same schedule)." if (spec is not None or acc_drop) else ""))
    for note in notes:
        print(note)
    print_table(["n", "acc", "BR", "p", "sigma", "threshold",
                 "KS at Q' (B',l',drop') log2 p_fail" if raised else "preset KS (B,l_q,drop) log2 p_fail",
                 *(f"for 2^{t:g}" for t in targets)], rows)
    return 0


# ---------------------------------------------------------------------------
# twokey (P3-A)
# ---------------------------------------------------------------------------

TWO_KEY_H = {2048: 35, 4096: 26, 8192: 23}   # the design note's smaller weights


def cmd_twokey(a) -> int:
    """P3-A: for each base ring, accumulator set, blind rotation and weight h: the largest
    sigma_e of the switching key that keeps p_fail at 2^-64 / 2^-100 (--targets; NAF digits,
    base 2), the q/sigma_e it gives the sparse key, and the doc's rule of thumb (V_2k = 2 E_out).
    R4-1 --ks-qbits b: the external key switch at Q' (gadget at Q': Param.h's default or --Bq/--drop);
    sigma_e is printed with two decimals and the last column is p_fail at the floor sigma_e = 1.
    R4-4 part two --schedule S / --acc-drop-bits W (design_presets 4.2): the P2 rows use that P2 schedule (per-layer
    model, E_ksaut once with a tail) where their l_pos + 1 is its bit sum, and with W only the sets whose accumulator
    gadget's lowest digit is W bits; every other P2 row is left out with a note."""
    ns, notes = ks_ns(a)
    targets = parse_targets(a.targets)
    raised = bool(a.ks_qbits)
    kappa, qbits, h_opt, lpos_opt = twokey_options(a, ns)    # R4-4 (each None / 1.0 when not given)
    spec, acc_drop = getattr(a, "schedule", None), acc_drop_bits_arg(getattr(a, "acc_drop_bits", None))
    sched_on = spec is not None or bool(acc_drop)
    sbits = sum(int(m.group(1)) for m in (re.match(r"\s*([0-9]+)", t) for t in spec.split(",")) if m) if spec else None
    p2_rows, p2_bits = 0, set()
    rows = []
    for n in ns:
        for acc_name, s2 in LUT_ACCS:
            base = ks_base_params(paper_params(n) if s2 is None else p1_params(n, s2), a)
            if acc_drop and base.acc_widths[0] != acc_drop:   # R4-3 / R4-4 part two: as lut --acc-drop-bits
                notes.append(f"R4-3: n={n} {acc_name} P2 left out: ACC_DROP_BITS={acc_drop}, the lowest digit of "
                             f"{fmt_widths(base.acc_widths)} is {base.acc_widths[0]} bits")
            hh = TWO_KEY_H[n] if h_opt is None else h_opt
            if lpos_opt is not None:     # R4-4 --lpos L: every variant uses L
                variants = [(base.h, lpos_opt), (hh, lpos_opt)] if h_opt is None else [(hh, lpos_opt)]
            else:
                variants = [(base.h, base.l_pos), (hh, base.l_pos)] if h_opt is None else [(hh, base.l_pos)]
                acc7, _, tot7 = pacc(n, hh, base.R)
                if delta_bits(acc7, tot7) > 4:   # the smaller h costs rejection-sampling bits: also try l_pos + 1
                    variants.append((hh, base.l_pos + 1))
            for h, lp in variants:
                ph = replace(base, h=h, l_pos=lp, msg_bits=a.msg_bits)
                acc, _, tot = pacc(n, h, ph.R)
                sig_min = two_key_sigma_floor(ph.q, qbits) if qbits else None
                for label, model, kw in (("P0", "corrected", {}),
                                         ("P2", "p2", {"odd_ksaut": True, "k0_derived": a.p2_k0_derived})):
                    if label == "P2" and sched_on:   # R4-4 part two: the P2 row with the schedule
                        if acc_drop and base.acc_widths[0] != acc_drop:
                            continue
                        p2_bits.add(ph.bits)
                        if spec and sbits != ph.bits:
                            notes.append(f"R4-4: n={n} {acc_name} h/l_pos {h}/{lp}: P2 left out: l_pos + 1 = {ph.bits}, "
                                         f"the schedule has {sbits} bits")
                            continue
                        ph = replace(ph, schedule=parse_schedule(spec or "", ph.Q, lp, ph.acc_widths, acc_drop),
                                     acc_drop=acc_drop)
                        check_schedule_k0(ph.schedule, a.p2_k0_derived)
                        label = "P2 " + schedule_text(ph.schedule, ph.Q)
                        p2_rows += 1
                    r = noise(ph, model, **kw)
                    cells = [] if sig_min is None else [f"{sig_min:.2f}"]
                    for t in targets:
                        sig = two_key_sigma_for(ph, model, t, a.msg_bits > 1, kappa, **kw)
                        below = " <floor" if sig_min is not None and 1 <= sig < sig_min else ""
                        cells.append(f"{sig:6.2f} (q/s=2^{math.log2(ph.q / sig):.2f}){below}" if raised and sig >= 1 else
                                     f"{sig:6.1f} (q/s=2^{math.log2(ph.q / sig):.1f}){below}" if sig >= 1 else "none")
                    doc_sig = math.sqrt(max(0.0, 2 * r.E_out / (n * naf_weight_mean(ph.q)) - 1 / 12))   # V = 2 E_out
                    lp_doc = noise(replace(ph, tk_sigma=doc_sig), model, **kw)
                    lp_doc = lp_doc.log2_pfail_lut(kappa) if a.msg_bits > 1 else lp_doc.log2_pfail
                    cells.append(f"{doc_sig:.1f} -> 2^{lp_doc:.1f}")
                    if raised:   # R4-1: p_fail at the floor sigma_e = 1
                        f1 = noise(replace(ph, tk_sigma=1.0), model, **kw)
                        cells.append(f"2^{f1.log2_pfail_lut(kappa) if a.msg_bits > 1 else f1.log2_pfail:.1f}")
                    rows.append([str(n), acc_name, label, f"{h}/{lp}", str(ph.h * ph.bits), f"{delta_bits(acc, tot):.2f}",
                                 f"{r.sigma:,.1f}" if raised else f"{r.sigma:,.0f}", *cells])
    if sched_on and not p2_rows:     # R4-4 part two: no P2 row takes the schedule
        if spec:                     # a malformed schedule gets Schedule::parse's message first
            parse_schedule(spec, P1_CANDIDATES[-1].Q, max(sbits - 1, 0), P1_CANDIDATES[-1].widths)
        if not p2_bits:
            raise InputError(f"--acc-drop-bits {acc_drop}: no set's accumulator gadget has a lowest digit of {acc_drop} bits "
                             "(" + ", ".join(f"{nm} {(paper_params(2048) if s is None else p1_params(2048, s)).acc_widths[0]}"
                                             for nm, s in LUT_ACCS) + ")")
        raise InputError(f"--schedule {spec}: no P2 row has l_pos + 1 = {sbits} bits (the rows have l_pos + 1 = "
                         f"{', '.join(map(str, sorted(p2_bits)))}; --n picks the set, --lpos L gives L + 1)")
    print(f"P3-A two keys (base-2 NAF switch, messages Z_{1 << a.msg_bits}). sigma_e: largest switching-key noise "
          f"meeting the p_fail target; 'none' if the one-key set already misses it. "
          + ("Column 'rule V=2E_out'" if raised else "Last column") + ": the note's rule of thumb V_2k = 2 E_out and "
          "the p_fail it gives." + (" Last column: p_fail with the switch at the floor sigma_e = 1." if raised else "")
          + ks_header(a, ns) + twokey_header(kappa, qbits, h_opt, lpos_opt, spec, acc_drop))
    for note in notes:
        print(note)
    print_table(["n", "acc", "BR", "h/l_pos", "ext.prod/msg", "delta", "sigma_out",
                 *([f"sigma_min q/2^{qbits}"] if qbits else []), *(f"sigma_e @2^{t:g}" for t in targets),
                 "rule V=2E_out", *(["p_fail @sigma_e=1"] if raised else [])], rows)
    return 0


def twokey_options(a, ns) -> tuple[float, int, int | None, int | None]:
    """R4-4 twokey --kappa K (msg_bits >= 2), --qsigma-bits b (8..22), --h H (1..n), --lpos L (1..13, 2^L <= n), checked
    as CMake checks LUT_KAPPA, TWO_KEY_QSIGMA_BITS, HAMMING and L_POS. Returns (kappa or 1, b or 0, H, L)."""
    kappa, b = check_kappa(getattr(a, "kappa", None), a.msg_bits), check_qsigma_bits(getattr(a, "qsigma_bits", None))
    h, lpos = getattr(a, "h", None), getattr(a, "lpos", None)
    for n in ns:
        if h is not None and not 1 <= h <= n:
            raise InputError(f"--h {h} must lie in [1, n] (n = {n}), like CMake's HAMMING")
        if lpos is not None and not (1 <= lpos <= 13 and 1 << lpos <= n):
            raise InputError(f"--lpos {lpos} must be an integer in 1..13 with R_pos = 2^l_pos <= n (n = {n}), like CMake's "
                             "L_POS")
    return kappa, b, h, lpos


def twokey_header(kappa: float, qbits: int, h: int | None, lpos: int | None, schedule: str | None = None,
                  acc_drop: int = 0) -> str:
    """R4-4: one sentence per twokey flag given ('' without them: the output of earlier rounds); part two: the P2
    schedule (--schedule / --acc-drop-bits)."""
    out = ""
    if kappa != 1.0:
        out += f" R4-4 kappa = {kappa:g}: the next bootstrap reads sums of {kappa:g} outputs (CMake LUT_KAPPA)."
    if qbits:
        out += (f" R4-4 floor sigma_min = max(1, q/2^{qbits}) (TWO_KEY_QSIGMA_BITS={qbits}): a sigma_e below it ('<floor') "
                "is refused by the build; the f_s estimate must be run at sigma_min.")
    if h is not None or lpos is not None:
        out += (" R4-4 weights: " + (f"h = {h}" if h is not None else "the paper h and the note's smaller h")
                + (f", l_pos = {lpos} in every row" if lpos is not None else
                   ", l_pos of the set (+1 when delta > 4)") + ".")
    if schedule is not None or acc_drop:
        out += (" R4-4 part two: the P2 rows use the P2 schedule of the BR column (CMake P2_SCHEDULE"
                + (f", ACC_DROP_BITS={acc_drop}" if acc_drop else "") + "; per-layer model, E_ksaut once with a tail)"
                + ("; only the rows whose l_pos + 1 is its bit sum" if schedule else "") + ".")
    return out


# ---------------------------------------------------------------------------
# accvar (R4-4, 4b)
# ---------------------------------------------------------------------------

ACC_ALT_Q = {32.0: (108_986_369, "alt. (item 2's VAR32 test modulus)")}   # also listed by design_presets 3.2


def kernel_limits(Q: int) -> dict:
    """R4-4 (accvar, design_presets 3.5): the exact limits of include/kernels/Bounds.h at Q [Exact]:
    max_terms = floor((2^62 - 1 - Q)/(Q - 1)^2), the products inner_product_lazy sums per reduction;
    the largest L with src_per_reduce(L, Q) = floor((2^62 - 1 - Q)/(L (Q - 1)^2)) >= 4 (a 2-bit layer's K = 4
    sources stored, no in-place reduction) and >= 8 (a 3-bit layer, Stack A); the largest L of the unreduced derived
    K_0 (derived_k0_unreduced_ok: 3 L Q^2 + 3 L (Q - 1)^2 + Q < 2^62); the U32 NTT engine (21 Q < 2^32)."""
    x, d = (1 << 62) - 1 - Q, (Q - 1) ** 2
    return {"max_terms": x // d, "L_2bit_stored": x // (4 * d), "L_3bit_stored": x // (8 * d),
            "L_derived_k0": ((1 << 62) - 1 - Q) // (3 * Q * Q + 3 * d), "u32_ntt": 21 * Q < 1 << 32}


def fmt_plan(plan: dict) -> str:
    """mac_plan() as 'U32 RAW: first, odd, aut; U32 TWO_Q: middle' (or '... (every type)')."""
    groups: dict = {}
    for t in LAYER_TYPES:
        groups.setdefault(tuple(plan[t]), []).append(t)
    if len(groups) == 1:
        return " ".join(next(iter(groups))) + " (every type)"
    return "; ".join(f"{path} {mode}: {', '.join(ts)}" for (path, mode), ts in groups.items())


def accvar_rows(s2: float) -> tuple[AccCandidate, list[tuple[int, str]]]:
    """The candidate Q of accvar for s2 with their roles: a P1 s2 its preset; a 4b s2 the fit prime, the alternative
    and the Param.h preset where they differ from it, and the primes 0.5 and 1 bit below the fit."""
    c = acc_candidate(s2)
    if c in P1_CANDIDATES:
        return c, [(c.Q, "P1 preset")]
    fit = dvw_log2Q(s2)
    qf = prime_below(fit)
    out = [(qf, "fit, Param.h preset" if qf == c.Q else "fit")]
    if s2 in ACC_ALT_Q:
        out.append(ACC_ALT_Q[s2])
    if c.Q != qf:
        out.append((c.Q, "Param.h preset (plan C1: 21 Q < 2^32)"))
    q1 = prime_below(fit - 1.0)
    out += [(prime_below(fit - 0.5), "-0.5 bit"),
            (q1, "-1 bit" + (" (plan C1's s2 = 128 candidate, <= 2^27.6)" if s2 == 128 and q1 < 2 ** 27.6 else ""))]
    return c, out


def cmd_accvar(a) -> int:
    """R4-4 (4b, design_presets 3.2-3.5): the DvW fit over the P1 presets, the candidate Q per noise variance s2 with
    their kernel limits and the kernels' MAC plan.  Nothing here is a security estimate."""
    known = {c.s2 for c in P1_CANDIDATES + P4B_CANDIDATES}
    try:
        s2s = [float(t) for t in a.s2.split(",") if t.strip()]
    except ValueError:
        raise InputError(f"invalid --s2 {a.s2!r} (expected a comma list, e.g. 16,32,64,128)") from None
    bad = [s for s in s2s if s not in known]
    if not s2s or bad:
        raise InputError(f"invalid --s2 {a.s2!r}: every s2 must be an accumulator candidate "
                         f"({', '.join(f'{s:g}' for s in sorted(known))})")
    A, B = acc_fit()
    (s_a, Q_a), (s_b, Q_b) = ((c.s2, c.Q) for c in P1_CANDIDATES[-2:])
    slope = (math.log2(Q_b) - math.log2(Q_a)) / (math.log2(s_b) - math.log2(s_a))
    points = [dict(s2=c.s2, sampler=c.sampler, Q=c.Q, log2_Q=math.log2(c.Q), fit_log2_Q=dvw_log2Q(c.s2),
                   residual=dvw_log2Q(c.s2) - math.log2(c.Q)) for c in P1_CANDIDATES]
    rows = []
    for s2 in dict.fromkeys(s2s):
        c, cands = accvar_rows(s2)
        k = msg_bits_for_noise(s2)
        cq = []
        for Q, role in cands:
            w = balanced_widths(Q, 4)
            p = replace(paper_params(2048), Q=Q, s2=s2, acc_widths=w, aut_widths=w)
            cq.append(dict(Q=Q, role=role, log2_Q=math.log2(Q), prime_1_mod_2048=ntt_friendly(Q, N_ACC),
                           widths_L4=list(w), **kernel_limits(Q),
                           mac_plan={be: {t: list(v) for t, v in mac_plan(p, be).items()} for be in ("ifma", "avx512")}))
        rows.append(dict(s2=s2, sampler=c.sampler, min_msg_bits=k, var_fQ=2 * 4 ** k, fit_log2_Q=dvw_log2Q(s2),
                         linear_log2_Q=dvw_log2Q_linear(s2), preset_Q=c.Q, candidates=cq))
    note = ("Every Q here must be confirmed with the original DvW estimator (beta >= 335) and the Lattice Estimator "
            "(LWE view of f', lambda >= 128) before any security claim: estimator-inputs section 6. Plan C1's rule: "
            "per s2 the largest passing candidate <= 2^27.6 becomes the preset Q.")
    if a.json:
        json.dump(dict(label="R4-4 4b accvar: NOT a security estimate; Q extrapolated from the DvW fit [Mod], kernel "
                             "limits and MAC plan exact [Exact]",
                       fit=dict(A=A, B=B, points=points, linear_bits_per_doubling=slope), s2=rows, note=note),
                  sys.stdout, indent=1)
        print()
        return 0
    print("== accvar: R4-4 4b, accumulator noise wider than 8 (instance S5) ==")
    print("NOT a security estimate. Q above s2 = 8 is extrapolated from a fit to the DvW boundary (beta = 335, N = 1024) "
          "of the four P1 presets [Mod]; primality, the kernel limits of include/kernels/Bounds.h and the kernels' MAC "
          "plan are exact integer conditions [Exact].")
    print("\n-- DvW fit (ln Q)^2 = A + B ln s2, least squares over the P1 presets [Mod] --")
    print(f"A = {A:.5f}, B = {B:.5f}")
    print_table(["s2", "noise", "Q", "log2 Q", "fit log2 Q", "fit - log2 Q (bit)"],
                [[f"{x['s2']:g}", x["sampler"], f"{x['Q']:,}", f"{x['log2_Q']:.4f}", f"{x['fit_log2_Q']:.4f}",
                  f"{x['residual']:+.4f}"] for x in points])
    print(f"second form (design_presets 3.2): log2 Q linear in log2 s2 through VAR{s_a:g} and VAR{s_b:g}, "
          f"{slope:+.6f} bit per doubling; the design takes the fit, the lower of the two")
    print("\n-- noise variances: the rule s2 <= Var(f_Q) = 2p^2 and the extrapolated boundary [Mod] --")
    print_table(["s2", "noise", "admitted from", "fit log2 Q", "linear log2 Q", "Param.h preset Q"],
                [[f"{r['s2']:g}", r["sampler"], f"msg_bits {r['min_msg_bits']} (2p^2 = {r['var_fQ']})",
                  f"{r['fit_log2_Q']:.3f}", f"{r['linear_log2_Q']:.3f} ({r['linear_log2_Q'] - r['fit_log2_Q']:+.3f})",
                  f"{r['preset_Q']:,} (2^{math.log2(r['preset_Q']):.3f})"] for r in rows])
    print("\n-- candidate Q: kernel limits [Exact] and the kernels' MAC plan at L = 4 (balanced widths) --")
    print_table(["s2", "Q", "role", "log2 Q", "max_terms", "2-bit stored L", "3-bit stored L", "derived K_0 L",
                 "U32 NTT", "MAC plan ifma (auto)", "MAC plan avx512"],
                [[f"{r['s2']:g}", f"{x['Q']:,}", x["role"], f"{x['log2_Q']:.3f}", f"{x['max_terms']:,}",
                  f"{x['L_2bit_stored']:,}", f"{x['L_3bit_stored']:,}", f"{x['L_derived_k0']:,}",
                  "yes" if x["u32_ntt"] else "no", fmt_plan(x["mac_plan"]["ifma"]), fmt_plan(x["mac_plan"]["avx512"])]
                 for r in rows for x in r["candidates"]])
    bad = [f"{x['Q']:,}" for r in rows for x in r["candidates"] if not x["prime_1_mod_2048"]]
    print("Every Q above is a prime = 1 mod 2048." if not bad else f"NOT a prime = 1 mod 2048: {', '.join(bad)}")
    print("max_terms = floor((2^62 - 1 - Q)/(Q - 1)^2): products inner_product_lazy sums before a reduction (chunked "
          "beyond). 2-bit / 3-bit stored L: the largest L with src_per_reduce >= 4 / >= 8 (no in-place reduction in a "
          "P2 2-bit layer / a Stack A 3-bit layer). derived K_0 L: the largest L of the unreduced derivation (3 L Q^2 + "
          "3 L (Q - 1)^2 + Q < 2^62), else the reduced one runs. U32 NTT: 21 Q < 2^32. MAC plan: mac_plan() under the "
          "ifma and avx512 back ends (block set and forward mode per layer type, as the kernels choose them). The "
          "presets use L = 4: inside every limit; VAR128's 3-bit layers (Stack A) would need the chunked path (L <= 3).")
    print(note)
    return 0


# ---------------------------------------------------------------------------
# schedule (R4-3: the Stack A schedule search)
# ---------------------------------------------------------------------------

def schedule_params(a) -> Params:
    """schedule: the base configuration: a Param.h config (--param-h, --config, -D) or the P1 accumulator candidate
    --acc s2 (default 8: VAR8) at n; then --Q / --s2 (with --Q and no --widths / --aut-widths both gadgets are the
    balanced ones of the new Q with the preset's digit counts), R4-4 part two --acc-q S2=Q (eval's rule: after --s2,
    for the configuration's own s2; each gadget kept when it covers bit_width(Q - 1), else balanced with the same
    number of digits; not with --Q), --widths (the default gadget gadget_Q only: the aut gadget stays the preset's,
    critique F4), --aut-widths, --h, --lpos, --msg-bits (default 2)."""
    if a.param_h:
        try:
            p = params_from_param_h(a.param_h, a.config or f"CONFIG_AMORTIZED_{a.n}", a.define or ())
        except OSError as e:
            raise InputError(f"cannot read {a.param_h}: {e.strerror or e}") from None
        except (ValueError, KeyError, IndexError) as e:
            raise InputError(f"cannot read {a.param_h}: {e}") from None
        if p.n != a.n:
            raise InputError(f"--n {a.n} but {p.name} has n = {p.n}")
    else:
        if a.n not in PAPER_BASE:
            raise InputError(f"--n must be one of {', '.join(map(str, PAPER_BASE))} (got {a.n})")
        p = paper_params(a.n) if a.acc == 0.5 else p1_params(a.n, a.acc)
    q_changed = a.Q is not None and a.Q != p.Q
    if a.Q is not None:
        p = replace(p, Q=a.Q)
    if a.s2 is not None:
        p = replace(p, s2=a.s2)
    if getattr(a, "acc_q", None):    # R4-4 part two: the estimator's Q for this s2, as eval --acc-q
        if a.Q is not None:
            raise InputError("--acc-q and --Q both set Q: give one of them")
        table = parse_acc_q(a.acc_q)
        if p.s2 not in table:
            raise InputError(f"--acc-q gives Q for s2 = {', '.join(f'{s:g}' for s in table)}, not for this configuration's "
                             f"s2 = {p.s2:g}")
        Q = table[p.s2]
        if not ntt_friendly(Q, p.N):
            raise InputError(f"--acc-q {p.s2:g}={Q}: Q is not a prime = 1 mod 2N = {2 * p.N}")
        bits = (Q - 1).bit_length()
        p = replace(p, Q=Q, acc_widths=p.acc_widths if sum(p.acc_widths) >= bits else balanced_widths(Q, len(p.acc_widths)),
                    aut_widths=p.aut_widths if sum(p.aut_widths) >= bits else balanced_widths(Q, len(p.aut_widths)))
    if a.widths is not None:
        p = replace(p, acc_widths=parse_widths(a.widths))
    elif q_changed:
        p = replace(p, acc_widths=balanced_widths(p.Q, len(p.acc_widths)))
    if a.aut_widths is not None:
        p = replace(p, aut_widths=parse_widths(a.aut_widths))
    elif q_changed:
        p = replace(p, aut_widths=balanced_widths(p.Q, len(p.aut_widths)))
    for field, val in (("h", a.h), ("l_pos", a.lpos), ("msg_bits", a.msg_bits)):
        if val is not None:
            p = replace(p, **{field: val})
    p = replace(p, name=f"n={p.n}")
    p.check()
    return p


def cmd_schedule(a) -> int:
    """schedule: the Stack A schedule search (search_schedules) for one n and target: today's row per cost set, then
    the ranked rows with their counts, sizes, costs, ratios and CMake arguments."""
    if (a.target is None) == (a.claim is None):
        raise InputError("give exactly one of --target T (log2 p_fail) and --claim C (target C - margin)")
    if a.claim is not None and not -999 <= a.claim <= -1:
        raise InputError(f"--claim must be a negative integer in -999..-1 like CMake's P_FAIL_CLAIM (got {a.claim})")
    if a.two_key_sigma is not None and (a.two_key or a.sigma_floor is not None):
        raise InputError("--two-key-sigma s fixes sigma_e: not with --two-key / --sigma-floor")
    if a.sigma_floor is not None and not a.two_key:
        raise InputError("--sigma-floor needs --two-key")
    if a.two_key_sigma is not None and not a.two_key_sigma >= 1:
        raise InputError(f"--two-key-sigma must be >= 1 like CMake's TWO_KEY_SIGMA (got {a.two_key_sigma:g})")
    qsb = check_qsigma_bits(getattr(a, "qsigma_bits", None))     # R4-4 part two: the floor sigma_min as feasibility point
    if qsb and not a.two_key:
        raise InputError("--qsigma-bits (CMake TWO_KEY_QSIGMA_BITS) is the floor of sigma_e of the F -> f_s switch, at which "
                         "the two-key rows must meet the target: it needs --two-key")
    if qsb and a.sigma_floor is not None:
        raise InputError("--qsigma-bits sets the feasibility point sigma_min = max(1, q/2^b): not with --sigma-floor")
    target = float(a.target) if a.target is not None else a.claim - a.margin
    p = schedule_params(a)
    two_key = a.two_key or a.two_key_sigma is not None
    floor = a.two_key_sigma if a.two_key_sigma is not None else (a.sigma_floor if a.sigma_floor is not None else
                                                                 two_key_sigma_floor(p.q, qsb) if qsb else 1.0)
    cap = a.max_ksk_mib
    if cap is not None and cap != "today":
        try:
            cap = float(cap)
        except ValueError:
            raise InputError(f"--max-ksk-mib must be 'today' or a number of MiB (got {cap!r})") from None
    sets = [unit_cost_set(x) for x in (a.unit_costs or DEFAULT_COST_SETS)]
    blocks = a.blocks or "current"
    rows = search_schedules(p, target, cost_sets=sets, rank=a.rank, blocks=blocks, ks_qbits=a.ks_qbits or 0,
                            two_key=two_key, sigma_floor=floor, kappa=a.kappa, max_k=a.max_k, Ls=parse_int_list(a.L),
                            max_ksk_mib=cap, uniform=a.uniform, top=a.top, claim=a.claim,
                            fixed_sigma=a.two_key_sigma is not None, qsigma_bits=qsb)
    names = [C["name"] for C in sets]
    rank = a.rank or names[0]
    base = replace(p, schedule=None, ks_qbits=0, tk_sigma=0.0)
    todays = {C["name"]: today_row(base, target, C, kappa=a.kappa) for C in sets}
    if a.json:
        def today_json(t):
            return None if t is None else dict(
                schedule=schedule_text(t["layers"], p.Q), acc_widths=list(t["p"].acc_widths),
                ks=dict(B=t["p"].Bq, l=t["p"].l_q, drop=t["p"].drop_q), log2_pfail=t["log2_pfail"], cost_us=t["cost"],
                ksk_bytes=ksk_bytes(t["p"]), bsk_bytes=bsk_bytes(t["p"], "p2"),
                cmake=cmake_args(t["p"], uniform=True, kappa=a.kappa))
        doc = dict(params=_without(asdict(p), SCHEDULE_PARAM_KEYS + ("Bq", "drop_q", "tk_sigma", "ks_qbits")),
                   target=target, claim=a.claim, margin=a.margin if a.claim is not None else None, kappa=a.kappa,
                   two_key=two_key, sigma_floor=floor if two_key else None, ks_qbits=a.ks_qbits or 0,
                   blocks=resolve_blocks(blocks), uniform=a.uniform, max_ksk_mib=cap, rank=rank,
                   cost_sets=[dict(name=C["name"], backend=C["backend"], label=C["label"]) for C in sets],
                   today={n: today_json(t) for n, t in todays.items()}, rows=rows)
        if qsb:                     # R4-4 part two: keys only with the new flags (the default JSON is unchanged)
            doc["qsigma_bits"] = qsb
        if getattr(a, "acc_q", None):
            doc["acc_q"] = {f"{s:g}": Q for s, Q in parse_acc_q(a.acc_q).items()}
        json.dump(doc, sys.stdout, indent=1)
        print()
        return 0
    lut = p.msg_bits > 1
    print(f"== schedule: n={p.n} q={p.q:,} h={p.h} l_pos={p.l_pos} ({p.bits} bits per key coefficient) | Q={p.Q:,} "
          f"s2={p.s2:g} gadget_Q={fmt_widths(p.acc_widths)} aut={fmt_widths(p.aut_widths)} | "
          + (f"LUT p={p.p_msg}, kappa={a.kappa:g}" if lut else "NAND") + " ==")
    print(f"target: log2 p_fail <= {target:g}" + (f" (claim {a.claim} - margin {a.margin:g})" if a.claim is not None
                                                   else "")
          + ((f"; two keys, feasible at the floor sigma_min = max(1, q/2^{qsb}) = {floor:.2f} (TWO_KEY_QSIGMA_BITS={qsb})"
              if qsb else f"; two keys, feasible at sigma_e = {floor:g}")
             + (" (fixed)" if a.two_key_sigma is not None else ", sigma_e max at the target") if two_key else "; one key")
          + (f"; external KS at Q' (KS_QBITS={a.ks_qbits}, l' <= {KS_MAX_L_RAISED})" if a.ks_qbits else
             "; external KS at q")
          + (f"; KSK <= today's" if cap == "today" else f"; KSK <= {cap:g} MiB" if cap is not None else "")
          + ("; uniform exact E<L> layouts only (item 1)" if a.uniform else
             f"; schedules with layers k <= {a.max_k}, L in {a.L}, first layer k = 2, and the uniform exact E<L> "
             "layouts (item 1)"))
    print(f"blocks: {resolve_blocks(blocks)} ("
          + ("S4a: in a schedule, exact K = 4 layers with L <= L_Q run S3b's blocks, K = 8 and approximate layers the "
             "reference MAC; a uniform row (ACC_WIDTHS = E<L>) runs S3b's plan, so no set's winner costs more than its "
             "uniform rows" if resolve_blocks(blocks) == "current" else "R4-3b: exact K = 4 layers with L <= L_Q on "
             "S3b's type steps, every other one-hot layer on its own blocks where their bounds hold, a tail on the "
             "single blocks if exact with L <= max(L_Q, L_aut); K = 8 layers priced at c_mac '<path>/K8', else at the "
             "K = 4 value") + ")")
    for C in sets:
        why = hexl_ntt_fallback(C, p.Q)   # R4 final (S5m-R1)
        print(f"cost set {C['name']} (back end {C['backend']}"
              + (f"; NTT HEXL: {why}, priced at c_tr {', '.join(HEXL_TR_MODES)}" if why else "") + f"): {C['label']}")
    for n, t in todays.items():
        if t is None:
            print(f"today's row ({n}): none of E4 / E5 with a KS gadget at q meets 2^{target:g}")
            continue
        tp = t["p"]
        print(f"today's row ({n}): {schedule_text(t['layers'], p.Q)} (ACC_WIDTHS={','.join(map(str, tp.acc_widths))}) "
              f"+ KS({tp.Bq},{tp.l_q},{tp.drop_q}) at q, one key: 2^{t['log2_pfail']:.1f}, {t['cost']:,.1f} us/msg, "
              f"KSK {ksk_bytes(tp) / MIB:.0f} MiB, BSK {bsk_bytes(tp, 'p2') / MIB:.2f} MiB")
    if not rows:
        print(f"no schedule meets 2^{target:g} with these limits")
        return 0
    head = ["#", "schedule", "KS (B,l,drop)", "log2 p_fail"] + (["sigma_e max"] if two_key else []) + [
        "transforms / MACs (+wrap)", "EncV / rows", "BSK MiB (panels)", "KSK MiB"] + [
        f"{x} us (ratio)" for x in names] + ["winner of"]
    tab = []
    for i, r in enumerate(rows, 1):
        ks = r["ks"]
        tab.append([str(i), r["schedule"] + (" (uniform)" if r["uniform"] else ""),
                    f"({ks['B']},{ks['l']},{ks['drop']})" + (" at Q'" if ks["at"] == "Q'" else ""),
                    f"{r['log2_pfail']:.2f}"]
                   + ([f"{r['sigma_e_max']:.2f}"] if two_key else [])
                   + [f"{r['transforms']:,} / {r['macs']:,} (+{r['mac_wrap_extra']:.4f})",
                      f"{r['encv_per_coeff']} / {r['rows_per_coeff']}",
                      f"{r['bsk_bytes'] / MIB:.2f} ({r['bsk_panel_bytes'] / MIB:.2f})", f"{r['ksk_bytes'] / MIB:.0f}"]
                   + [f"{r['cost_us'][x]:,.1f} (x{r['ratio'][x]:.3f})" if r["ratio"][x] else f"{r['cost_us'][x]:,.1f}"
                      for x in names]
                   + [", ".join(r["winner_of"])])
    print(f"\nrows: the {a.top} cheapest feasible (Pareto) layouts of each cost set, ordered by {rank}; (uniform): built "
          "with ACC_WIDTHS = E<L> and no P2_SCHEDULE; ratios to that set's today's row; MACs as the C++ profile counts "
          "them (+ the layer-0 wrap extras); BSK as 8-byte rows (32-bit panels where layers run blocked) [Mod]")
    print_table(head, tab)
    for i, r in enumerate(rows, 1):
        if a.cmake or r["winner_of"]:
            print(f"#{i}" + (f" (winner of {', '.join(r['winner_of'])})" if r["winner_of"] else "") + ": cmake "
                  + " ".join(r["cmake"]) + " .")
    return 0


# ---------------------------------------------------------------------------
# lutpresets (R4-4 part two): the 3/4-bit LUT presets of design_presets 2.3 / 2.5, a thin wrapper of search_schedules
# ---------------------------------------------------------------------------

LUT_CELLS = ((3, -100), (4, -94), (4, -100))   # design_presets 2.5 / plan 7.2-7.3: the 4a cells (message bits, claim)
LUT_ITEMS = ("1", "3", "4b", "4c")              # plan items: 1 (key switch at Q'), 3 (Stack A), 4b (accumulator noise),
                                                # 4c (two keys with a smaller h)
LUT_S2 = (8.0, 16.0, 32.0, 64.0)                # the 4b noise of the search: design_presets 2.3's {8, ..., 2p^2} without
                                                # the experimental 128 (S5a decision 1); 8 = VAR8 itself
LUT_LS = (3, 4, 5, 6, 7, 8)                     # design_presets 2.3: E<L> / A<L> with L = 3..8
LUT_TIE = 0.005                                 # design_presets 2.3: within 0.5 % of the cheapest, the smallest s2
LUT_QSIGMA_BITS = 15                            # 4c: GP25's q/sigma_e = 2^15 (design_presets 4.3)
_LUT_SUBSETS = (("1",), ("1", "3"), ("1", "4b"), ("1", "3", "4b"))
_LUT_PHASE = {("1",): "A", ("1", "3"): "fallback", ("1", "3", "4b"): "B"}


def parse_cells(spec: str | None) -> tuple[tuple[int, int], ...]:
    """lutpresets --cells 'K:C,...': per cell the message bits K (1..9, p = 2^K <= N/2, CMake MSG_BITS) and the claim C
    (-999..-1, CMake P_FAIL_CLAIM); default LUT_CELLS = 3:-100, 4:-94, 4:-100."""
    if spec is None:
        return LUT_CELLS
    out: list[tuple[int, int]] = []
    for tok in spec.split(","):
        m = re.fullmatch(r"\s*([0-9]+)\s*:\s*(-?[0-9]+)\s*", tok)
        if not m:
            raise InputError(f"invalid --cells {spec!r}: {tok.strip()!r} is not K:C (message bits : claim, e.g. 3:-100)")
        k, c = int(m.group(1)), int(m.group(2))
        if not 1 <= k <= 9:
            raise InputError(f"invalid --cells {spec!r}: message bits {k} outside 1..9 (CMake MSG_BITS; p = 2^k <= N/2)")
        if not -999 <= c <= -1:
            raise InputError(f"invalid --cells {spec!r}: claim {c} outside -999..-1 (CMake P_FAIL_CLAIM)")
        if (k, c) in out:
            raise InputError(f"invalid --cells {spec!r}: {k}:{c} is given twice")
        out.append((k, c))
    return tuple(out)


def parse_lut_items(spec: str | None) -> frozenset[str]:
    """lutpresets --items '1,3,4b[,4c]' (default 1,3,4b): the plan items the rows may combine."""
    if spec is None:
        return frozenset(("1", "3", "4b"))
    toks = [t.strip() for t in spec.split(",")]
    bad = [t for t in toks if t not in LUT_ITEMS]
    if bad or not toks:
        raise InputError(f"invalid --items {spec!r}: items are {', '.join(LUT_ITEMS)} (1: the key switch at Q', 3: Stack A, "
                         "4b: the accumulator noise, 4c: two keys with a smaller h)")
    return frozenset(toks)


def lut_subsets(items: frozenset[str]) -> list[tuple[str, ...]]:
    """The item subsets of a cell's rows, in this order: ("today",) (one key, the key switch at q), every subset of
    items that contains 1 (design_presets 2.3: 1 = Phase A, 1+3 = plan 7.2's fallback, 1+4b, 1+3+4b = Phase B), and
    with 4c in items the same subsets with 4c (design_presets 4.3)."""
    if "1" not in items:
        raise InputError("--items must contain 1: every row of design_presets 2.3 builds on item 1 (the key switch at Q'); "
                         "today's row (the key switch at q) is always printed")
    base = [s for s in _LUT_SUBSETS if set(s) <= items]
    return [("today",)] + base + ([s + ("4c",) for s in base] if "4c" in items else [])


def lut_base(n: int, s2: float, Q: int | None, msg_bits: int, h=None, lpos=None) -> Params:
    """The base configuration of lutpresets' rows: the paper set of n with the accumulator candidate of noise variance
    s2 (VAR8, or a 4b candidate of P4B_CANDIDATES): its Q, noise and gadget for both the accumulator and the
    automorphism key (CMake's ACC_PARAM sets both; the aut gadget stays the preset's, critique F4), at msg_bits; h and
    l_pos for the 4c rows.  Q (--acc-q): the candidate's widths stay when they cover bit_width(Q - 1), else balanced
    with the same number of digits (eval --acc-q's rule)."""
    c = acc_candidate(s2)
    p = replace(paper_params(n), name=f"lutpresets n={n} s2={s2:g}", Q=c.Q, s2=c.s2, acc_widths=c.widths,
                aut_widths=c.widths, msg_bits=msg_bits)
    if Q is not None and Q != c.Q:
        w = c.widths if sum(c.widths) >= (Q - 1).bit_length() else balanced_widths(Q, len(c.widths))
        p = replace(p, Q=Q, acc_widths=w, aut_widths=w)
    if h is not None:
        p = replace(p, h=h)
    if lpos is not None:
        p = replace(p, l_pos=lpos)
    return p


def lut_references(n: int, cost_set) -> tuple[float, float]:
    """(2-bit parity row, NAND row) in us per message under cost_set: the ratio references of lutpresets
    (design_presets 2.3's "vs parity" and "vs NAND": parity_point(n); p1_params(n, 8): P2 VAR8 L4, the preset KS)."""
    C = unit_cost_set(cost_set)
    return cost_segments(parity_point(n), "p2", C)["total"], cost_segments(p1_params(n, 8.0), "p2", C)["total"]


def _lut_label(sub) -> str:
    return "+".join(sub)


def lut_rows(n: int, msg_bits: int, claim: int, *, items=frozenset(("1", "3", "4b")), cost_set="hexl-vm",
             blocks: str = "current", margin: float = 2.0, kappa: float = 1.0, s2_list=LUT_S2, acc_q=None, qbits=None,
             Ls=LUT_LS, max_k: int = 3, top: int = 1, h=None, lpos=None,
             qsigma_bits: int = LUT_QSIGMA_BITS) -> list[dict]:
    """The rows of one lutpresets cell (n, msg_bits, claim) under one cost set (design_presets 2.3, spec S5b 5.1.2):
    per subset of lut_subsets(items) its `top` cheapest rows of search_schedules, target claim - margin:
      today      VAR8, one key, the key switch at q, uniform exact layouts, no KSK cap
      1          VAR8, uniform, two keys feasible at sigma_e = 1, the key switch at Q' = KS_QBITS qbits (Phase A)
      1+3        VAR8, schedules (uniform rows compete) (plan 7.2's fallback)
      1+4b       per s2 of s2_list with s2 <= 2p^2, the 1 search at that s2's Q (acc_q, else the candidate's); the
      1+3+4b     cheapest row, of the s2 within 0.5 % of it the smallest, then the fewest KS digits (design_presets 2.3);
                 a pick of s2 = 8 is the row without 4b (same_as); 1+3+4b is Phase B
      +4c        the same with h (default TWO_KEY_H[n]), l_pos (default the set's) and the floor sigma_min = max(1,
                 q/2^qsigma_bits) as the feasibility point (design_presets 4.3)
    Each row: the engine row plus items, phase (A / B / fallback / None), rank, s2, Q, h, l_pos, vs_parity, vs_nand,
    ksk_aut_bytes (a 1-bit tail), keys_bytes = BSK + KSK + ksk_aut (8-byte BSK; keys_panel_bytes with the panels;
    the F -> f_s switching key not counted); 4b subsets s2_candidates; 4c rows sigma_min, qsigma_bits, delta_bits,
    log2_q_over_sigma_e and vs_paper_h (cost over the same subset's row at the paper h).  A subset without a row gives
    one row with schedule None and a note.  The cmake lines carry claim, kappa and (4c) TWO_KEY_QSIGMA_BITS."""
    C = unit_cost_set(cost_set)
    name, acc_q = C["name"], dict(acc_q or {})
    target = claim - margin
    b = S4_PRESETS[n] if qbits is None else qbits
    h4 = TWO_KEY_H[n] if h is None else h
    lp4 = PAPER_BASE[n]["l_pos"] if lpos is None else lpos
    par, nand = lut_references(n, C)
    cache: dict = {}

    def search(s2: float, kind: str, fourc: bool):
        key = (s2, kind, fourc)
        if key not in cache:
            base = lut_base(n, s2, acc_q.get(s2), msg_bits, *((h4, lp4) if fourc else (None, None)))
            if kind == "today":
                rows = search_schedules(base, target, cost_sets=(C,), blocks=blocks, kappa=kappa, max_k=max_k, Ls=Ls,
                                        uniform=True, top=top, claim=claim)
            else:
                floor = two_key_sigma_floor(base.q, qsigma_bits) if fourc else 1.0
                rows = search_schedules(base, target, cost_sets=(C,), blocks=blocks, ks_qbits=b, two_key=True,
                                        sigma_floor=floor, kappa=kappa, max_k=max_k, Ls=Ls, uniform=kind == "uniform",
                                        top=top, claim=claim, qsigma_bits=qsigma_bits if fourc else 0)
            cache[key] = (base, rows)
        return cache[key]

    out, first = [], {}
    for sub in lut_subsets(items):
        fourc = "4c" in sub
        kind = "today" if sub == ("today",) else "schedule" if "3" in sub else "uniform"
        extra: dict = {}
        if "4b" in sub:
            cands = []
            for s2 in s2_list:
                if msg_bits_for_noise(s2) > msg_bits:     # the noise rule s2 <= 2p^2 (design_presets 3.1)
                    continue
                base, rows = search(s2, kind, fourc)
                cands.append((rows[0]["cost_us"][name] if rows else math.inf, s2, rows[0]["ks"]["l"] if rows else 0,
                              base, rows))
            ok = [c for c in cands if c[0] < math.inf]
            if ok:
                m = min(c[0] for c in ok)
                pick = min((c for c in ok if c[0] <= m * (1 + LUT_TIE)), key=lambda c: (c[1], c[2], c[0]))
                base, rows = pick[3], pick[4]
            else:
                base, rows = lut_base(n, 8.0, acc_q.get(8.0), msg_bits, *((h4, lp4) if fourc else (None, None))), []
            extra["s2_candidates"] = [dict(s2=s2, Q=bb.Q, cost_us=None if c == math.inf else c,
                                           ratio=None if not ok or c == math.inf else c / m,
                                           schedule=rr[0]["schedule"] if rr else None,
                                           ks_l=rr[0]["ks"]["l"] if rr else None) for c, s2, _, bb, rr in cands]
            if ok and pick[1] == 8.0:                     # a 4b pick of VAR8 is the row without 4b
                extra["same_as"] = _lut_label(tuple(x for x in sub if x != "4b"))
        else:
            base, rows = search(8.0, kind, fourc)
        common = dict(items=list(sub), phase=_LUT_PHASE.get(sub) if msg_bits >= 3 else None, h=base.h, l_pos=base.l_pos)
        if fourc:
            acc, _, tot = pacc(n, base.h, base.R)
            floor = two_key_sigma_floor(base.q, qsigma_bits)
            common.update(sigma_min=floor, qsigma_bits=qsigma_bits, delta_bits=delta_bits(acc, tot))
        if not rows:
            note = (f"unreachable: no uniform layout meets 2^{target:g} with one key and the key switch at q"
                    if kind == "today" else
                    f"none meets 2^{target:g} at sigma_e >= sigma_min = {common['sigma_min']:.2f} (two keys, KS_QBITS={b})"
                    if fourc else f"none meets 2^{target:g} at sigma_e = 1 (two keys, KS_QBITS={b})")
            out.append(dict(common, rank=1, schedule=None, s2=base.s2, Q=base.Q, note=note, **extra))
            continue
        for i, r in enumerate(rows, 1):
            cost = r["cost_us"][name]
            tail = r["layers"][-1]["k"] == 1
            kab = ksk_aut_bytes(base) if tail else 0
            row = dict(common, rank=i, s2=base.s2, Q=base.Q, **r)
            row.update(vs_parity=cost / par, vs_nand=cost / nand, ksk_aut_bytes=kab,
                       keys_bytes=r["bsk_bytes"] + r["ksk_bytes"] + kab,
                       keys_panel_bytes=r["bsk_panel_bytes"] + r["ksk_bytes"] + kab, **extra)
            if fourc:
                se = r["sigma_e_max"]
                row["log2_q_over_sigma_e"] = math.log2(base.q / se) if se else None
            out.append(row)
            if i == 1:
                first[sub] = cost
    for row in out:                                   # 4c: the gain against the same items at the paper h
        sub = tuple(row["items"])
        if "4c" in sub and row["schedule"] is not None:
            ref = first.get(sub[:-1])
            row["vs_paper_h"] = row["cost_us"][name] / ref if ref else None
    return out


def _lut_ns(spec: str | None) -> list[int]:
    if spec is None:
        return list(NS_DOC)
    ns = parse_int_list(spec)
    bad = [n for n in ns if n not in NS_DOC]
    if not ns or bad:
        raise InputError(f"invalid --n {spec!r}: each n must be one of {', '.join(map(str, NS_DOC))}")
    return list(dict.fromkeys(ns))


def _lut_s2(spec: str | None) -> tuple[float, ...]:
    if spec is None:
        return LUT_S2
    try:
        vals = [float(t) for t in spec.split(",") if t.strip()]
    except ValueError:
        raise InputError(f"invalid --s2 {spec!r} (expected a comma list such as 8,16,32,64)") from None
    known = {8.0} | {c.s2 for c in P4B_CANDIDATES}
    bad = [v for v in vals if v not in known]
    if not vals or bad:
        raise InputError(f"invalid --s2 {spec!r}: every s2 must be 8 (VAR8) or a 4b candidate's ("
                         + ", ".join(f"{c.s2:g}" for c in P4B_CANDIDATES) + ")")
    return tuple(sorted(set(vals)))


def _lut_qbits(spec: str | None) -> dict[int, int]:
    """--qbits b,b,b: KS_QBITS for n = 2048, 4096, 8192 (default S4_PRESETS), each in 22..30 with Q' as CMake and
    AmortizedScheme::set_ks_modulus accept it (q < Q' <= 2^30, = 1 mod 2n)."""
    if spec is None:
        return dict(S4_PRESETS)
    vals = parse_int_list(spec)
    if len(vals) != len(NS_DOC):
        raise InputError(f"invalid --qbits {spec!r}: give three KS_QBITS, for n = {', '.join(map(str, NS_DOC))}")
    out = dict(zip(NS_DOC, vals))
    for n, b in out.items():
        if not 22 <= b <= 30:
            raise InputError(f"invalid --qbits {spec!r}: n={n}: KS_QBITS={b} outside 22..30 (CMake KS_QBITS)")
        replace(paper_params(n), ks_qbits=b).check_raised()
    return out


def cmd_lutpresets(a) -> int:
    """lutpresets (R4-4 part two; design_presets 2.3, 2.5, 2.7; plan 3.10, 7.2-7.3): per n and cell (message bits,
    claim) the rows of lut_rows() under one cost set, the documented Phase A / Phase B command lines, --json, --cmake."""
    ns = _lut_ns(a.n)
    cells = parse_cells(a.cells)
    items = parse_lut_items(a.items)
    subsets = lut_subsets(items)
    fourc = "4c" in items
    if not fourc and (a.h is not None or a.lpos is not None or a.qsigma_bits is not None):
        raise InputError("--h, --lpos and --qsigma-bits need 4c in --items: only the 4c rows take a smaller h, its l_pos "
                         "and the floor (design_presets 4.2-4.3)")
    for n in ns:
        if a.h is not None and not 1 <= a.h <= n:
            raise InputError(f"--h {a.h} must lie in [1, n] (n = {n}), like CMake's HAMMING")
        if a.lpos is not None and not (1 <= a.lpos <= 13 and 1 << a.lpos <= n):
            raise InputError(f"--lpos {a.lpos} must be an integer in 1..13 with R_pos = 2^l_pos <= n (n = {n}), like "
                             "CMake's L_POS")
    qsb = LUT_QSIGMA_BITS if a.qsigma_bits is None else check_qsigma_bits(a.qsigma_bits)
    kappa = check_kappa(a.kappa, max(k for k, _ in cells))
    s2_list = _lut_s2(a.s2)
    acc_q = parse_acc_q(a.acc_q or [])
    for s2, Q in acc_q.items():
        if s2 not in s2_list:
            raise InputError(f"--acc-q gives Q for s2 = {s2:g}, which --s2 does not list ("
                             + ",".join(f"{x:g}" for x in s2_list) + ")")
        if not ntt_friendly(Q, N_ACC):
            raise InputError(f"--acc-q {s2:g}={Q}: Q is not a prime = 1 mod 2N = {2 * N_ACC}")
    qbits = _lut_qbits(a.qbits)
    if a.unit_costs and len(a.unit_costs) > 1:
        raise InputError(f"lutpresets ranks with exactly one cost set (spec S4 3.K; got {len(a.unit_costs)} --unit-costs): "
                         "run it once per set")
    C = unit_cost_set(a.unit_costs[0] if a.unit_costs else "hexl-vm")
    blocks = a.blocks or "current"
    Ls = tuple(parse_int_list(a.L))
    margin = a.margin
    if not margin >= 0:
        raise InputError(f"--margin must be >= 0 bits between the claim and the target (got {margin:g})")
    res = []
    for n in ns:
        par, nand = lut_references(n, C)
        for k, claim in cells:
            rows = lut_rows(n, k, claim, items=items, cost_set=C, blocks=blocks, margin=margin, kappa=kappa,
                            s2_list=s2_list, acc_q=acc_q, qbits=qbits[n], Ls=Ls, max_k=a.max_k, top=a.top, h=a.h,
                            lpos=a.lpos, qsigma_bits=qsb)
            res.append(dict(n=n, msg_bits=k, claim=claim, target=claim - margin,
                            references=dict(parity_us=par, nand_us=nand), rows=rows))
    q_of = {s2: acc_q.get(s2, acc_candidate(s2).Q) for s2 in s2_list}
    if a.json:
        json.dump(dict(cost_set=dict(name=C["name"], backend=C["backend"], label=C["label"]),
                       blocks=resolve_blocks(blocks), margin=margin, kappa=kappa, qbits={n: qbits[n] for n in ns},
                       s2=list(s2_list), acc_q={f"{s:g}": Q for s, Q in acc_q.items()},
                       items=[x for x in LUT_ITEMS if x in items], L=list(Ls), max_k=a.max_k, top=a.top,
                       fourc=dict(h={n: TWO_KEY_H[n] if a.h is None else a.h for n in ns}, l_pos=a.lpos,
                                  qsigma_bits=qsb) if fourc else None,
                       cells=res), sys.stdout, indent=1)
        print()
        return 0
    cand = [f"VAR{s:g}" for s in s2_list if s > 8 and s not in acc_q]
    given = [f"VAR{s:g}" for s in s2_list if s > 8 and s in acc_q]
    desc = ((["VAR8: the P1 preset"] if 8.0 in s2_list and 8.0 not in acc_q else [])
            + (["VAR8: the Q of --acc-q [not estimated]"] if 8.0 in acc_q else [])
            + ([" / ".join(cand) + ": 4b candidates [S5: extrapolated, not estimated]"] if cand else [])
            + ([" / ".join(given) + ": the Q of --acc-q [S5: not estimated]"] if given else []))
    print(f"== lutpresets [Mod]: R4-4 4a presets (design_presets 2.3, 2.5; plan 7.2-7.3). Cost set {C['name']} "
          f"({C['label']}), blocks {resolve_blocks(blocks)}.")
    print(f"   target = claim - {margin:g} (P_FAIL_CLAIM); two-key rows feasible at sigma_e = 1, sigma_e = the largest "
          f"within the target; E<L> / A<L> with L in {','.join(map(str, Ls))}, layers k <= {a.max_k}"
          + (f"; lookup tables read in sums of kappa = {kappa:g} outputs (LUT_KAPPA)" if kappa != 1 else "") + ".")
    print("   NOT a security estimate: Q' (KS_QBITS, instance S4) and the 4b Q (instance S5) are placeholders until the "
          "estimators run (docs/estimator_inputs.md sections 5-6).")
    print(f"   4b noise s2 = {' / '.join(f'{s:g}' for s in s2_list)} at Q = "
          + " / ".join(f"{q_of[s]:,}" for s in s2_list) + " (" + "; ".join(desc) + "); --acc-q: "
          + (", ".join(f"{s:g}={Q}" for s, Q in acc_q.items()) or "none")
          + ". A 4b row takes, of the s2 <= 2p^2 within 0.5 % of the cheapest, the smallest"
          + (" (s2 = 8: the row without 4b)." if 8.0 in s2_list else "."))
    print("   keys = BSK (8-byte rows) + external KSK + ksk_aut of a 1-bit tail; the F -> f_s switching key is not counted.")
    if fourc:
        print(f"   4c rows: h = {a.h if a.h is not None else ' / '.join(str(TWO_KEY_H[n]) for n in ns)}, l_pos = "
              + (f"{a.lpos}" if a.lpos is not None else "the set's") + f", two keys feasible at the floor sigma_min = "
              f"max(1, q/2^{qsb}) (TWO_KEY_QSIGMA_BITS={qsb}); candidates, waiting for the f_s estimate at sigma_min "
              "(docs/estimator_inputs.md section 7); vs paper h = cost over the same items at the paper h.")
    for n in ns:
        pp, p1 = parity_point(n), p1_params(n, 8.0)
        cells_n = [c for c in res if c["n"] == n]
        ref = cells_n[0]["references"]
        print(f"\n== n={n} (h={PAPER_BASE[n]['h']}, l_pos={PAPER_BASE[n]['l_pos']}: {PAPER_BASE[n]['l_pos'] + 1} bits), "
              f"KS_QBITS={qbits[n]} (Q'={ks_table().mod[qbits[n]]:,}); references ({C['name']}): 2-bit parity row "
              f"(L{pp.L_Q} + KS({pp.Bq},{pp.l_q},{pp.drop_q}) at q) {ref['parity_us']:,.1f} us/msg; NAND (VAR8 "
              f"L{p1.L_Q}, KS({p1.Bq},{p1.l_q},{p1.drop_q}) at q) {ref['nand_us']:,.1f} us/msg")
        for cell in cells_n:
            k, claim, rows = cell["msg_bits"], cell["claim"], cell["rows"]
            print(f"-- {'NAND (1-bit)' if k == 1 else f'{k}-bit (p={1 << k})'}, claim 2^{claim} (target "
                  f"2^{cell['target']:g})")
            head = ["items", "schedule", "s2 (Q)", "KS (B,l,drop)",
                    "log2 p_fail @floor" if fourc else "log2 p_fail @sigma_e=1", "sigma_e max", f"{C['name']} us/msg",
                    "vs parity", "vs NAND", "BSK MiB (panels)", "KSK MiB", "keys MiB"] + (["vs paper h"] if fourc else [])
            tab, notes = [], []
            for r in rows:
                sub = tuple(r["items"])
                lab = _lut_label(sub) + (f" (Phase {r['phase']})" if r["phase"] in ("A", "B") else
                                         " (fallback)" if r["phase"] == "fallback" else "")
                if r["rank"] > 1:
                    lab = f"  #{r['rank']}"
                if r["schedule"] is None:
                    tab.append([lab, r["note"]] + [""] * (len(head) - 2))
                elif r.get("same_as") and r["rank"] == 1:
                    tab.append([lab, f"= {r['same_as']}: 4b gives no gain (s2 = 8)"] + [""] * (len(head) - 2))
                elif r.get("same_as"):
                    continue
                else:
                    ks = r["ks"]
                    se = r["sigma_e_max"]
                    tab.append([lab, r["schedule"] + (" (uniform)" if r["uniform"] else ""), f"{r['s2']:g} ({r['Q']:,})",
                                f"({ks['B']},{ks['l']},{ks['drop']}) at {ks['at']}", f"{r['log2_pfail']:.2f}",
                                "-" if se is None else f"{se:.2f}" + (f" (>= {r['sigma_min']:.2f})" if "4c" in sub else ""),
                                f"{r['cost_us'][C['name']]:,.1f}", f"x{r['vs_parity']:.3f}", f"x{r['vs_nand']:.3f}",
                                f"{r['bsk_bytes'] / MIB:.2f} ({r['bsk_panel_bytes'] / MIB:.2f})",
                                f"{r['ksk_bytes'] / MIB:.0f}", f"{r['keys_bytes'] / MIB:.1f}"]
                               + ([f"x{r['vs_paper_h']:.3f}" if r.get("vs_paper_h") else ""] if fourc else []))
                if r["rank"] == 1 and r.get("s2_candidates"):
                    notes.append(f"{_lut_label(sub)}: s2 " + ", ".join(
                        f"{c['s2']:g} " + ("none" if c["cost_us"] is None else f"x{c['ratio']:.3f}")
                        for c in r["s2_candidates"]) + " of the cheapest")
                if r["rank"] == 1 and "4c" in sub and r["schedule"] is not None:
                    notes.append(f"{_lut_label(sub)}: h={r['h']}, l_pos={r['l_pos']}: delta = {r['delta_bits']:.3f} bits "
                                 f"(lambda0 - delta >= 128), sigma_min = {r['sigma_min']:.2f}, q/sigma_e = "
                                 f"2^{r['log2_q_over_sigma_e']:.2f}")
            print_table(head, tab)
            for note in notes:
                print("   " + note)
            for r in rows:                            # Phase A, Phase B and the 4c rows; --cmake: every row
                if r["schedule"] is None:
                    continue
                main = r["rank"] == 1 and (r["phase"] in ("A", "B") or ("4c" in r["items"] and not r.get("same_as")))
                if not main and (not a.cmake or r.get("same_as")):
                    continue
                what = (f"Phase {r['phase']}" if r["phase"] in ("A", "B") else
                        "fallback" if r["phase"] == "fallback" else _lut_label(r["items"]))
                print(f"{what} (items {_lut_label(r['items'])}" + (f" = {r['same_as']}" if r.get("same_as") else "")
                      + (f", #{r['rank']}" if r["rank"] > 1 else "") + "): cmake " + " ".join(r["cmake"]) + " .")
    return 0


def cmd_selftest(a) -> int:
    fails = []

    def expect(cond, what):
        print(("ok    " if cond else "FAIL  ") + what)
        if not cond:
            fails.append(what)

    for mod, base, drop, l in ((925_697, 16, 0, 5), (925_697, 8, 0, 7), (925_697, 4, 0, 10), (796_673, 2, 5, 15),
                               (946_177, 4, 6, 7), (1_892_353, 4, 5, 8), (5_767_169, 16, 7, 4)):
        expect(gadget_len(mod, base, drop) == l, f"gadget_len({mod}, {base}, {drop}) == {l} (C++ init_gadget)")
    for c in P1_CANDIDATES:
        expect(balanced_widths(c.Q, len(c.widths)) == c.widths, f"balanced widths of {c.Q} == {c.widths}")
    expect(all(is_prime(k) == (k > 1 and all(k % d for d in range(2, int(k ** 0.5) + 1))) for k in range(5000)),
           "is_prime agrees with trial division below 5000")
    for x in (12.0, 20.0, 24.9):
        expect(abs(_log2_erfc_asymptotic(x) - math.log2(math.erfc(x))) < 1e-7, f"asymptotic log2 erfc at x={x}")
    expect(abs(erfc_arg_for_log2(log2_erfc(7.3)) - 7.3) < 1e-9, "erfc inverse round trip")
    for n in (9, 12, 16):
        for R in (2, 3, 4, 8, 20):
            for h in range(1, 6):
                brute = brute_nl = 0
                for pos in combinations(range(n), h):
                    d = [pos[i + 1] - pos[i] for i in range(h - 1)] + [pos[0]]   # ascending tuple
                    brute += max(d) < R
                    brute_nl += max(d[:-1], default=0) < R
                got, got_nl, tot = pacc(n, h, R)
                if (got, got_nl, tot) != (brute, brute_nl, math.comb(n, h)):
                    expect(False, f"pacc n={n} h={h} R={R}: {got},{got_nl} vs brute {brute},{brute_nl}")
    expect(not [f for f in fails if f.startswith("pacc")], "pacc equals brute force (n<=16, h<=5, several R)")
    expect(pacc(64, 7, 64)[0] == math.comb(64, 7), "pacc with R >= n accepts every key")
    sample = ["#ifndef G_", "#define G_", "#if defined(A) || defined(B)", "static uint64_t x = 1ULL<<3; // c",
              "#if !defined(C) && defined(A)", "#define W 7,6", "#else", "#define W 5,5", "#endif", "#elif defined(D)",
              "static uint64_t x = 2;", "#else", "#error none", "#endif",
              "static std::vector<uint32_t> w = { W };", "#endif"]
    m, v = preprocess_lines(sample, {"A": ""})
    expect(_c_int(v["x"]) == 8 and _expand(v["w"], m) == "{ 7,6 }", "preprocessor: #if/||/&&/!/#else/#define")
    m, v = preprocess_lines(sample, {"D": ""})
    expect(v["x"] == "2" and _expand(v["w"], m) == "{ W }", "preprocessor: #elif branch, macro left undefined")
    try:
        preprocess_lines(sample, {})
        expect(False, "preprocessor: #error raises")
    except ValueError:
        expect(True, "preprocessor: #error raises")
    try:
        _pp_condition("FOO > 1", {})
        expect(False, "preprocessor: unsupported condition raises")
    except ValueError:
        expect(True, "preprocessor: unsupported condition raises")
    for n in NS_DOC:   # P3-C: msg_bits = 1 is the binary model, and p scales the three f' terms by p^2/4
        b1, b2_ = noise(paper_params(n)), noise(replace(paper_params(n), msg_bits=2))
        expect(b1.E_acc0 == 4 * N_ACC * V_FPRIME and b1.E_ms == 1 + 16 * N_ACC * V_FPRIME,
               f"n={n} msg_bits=1: E_ACC0 = 4Nv, E_ms = 1 + 16Nv")
        expect(abs(b2_.E_acc0 - 4 * b1.E_acc0) < 1e-6 and abs(b2_.E_ks_round - 4 * b1.E_ks_round) < 1e-6
               and b2_.E_ks_gadget == b1.E_ks_gadget, f"n={n} p=4: f' terms x4, KS gadget term unchanged")
    expect(round(noise(replace(paper_params(2048), msg_bits=2), "corrected").sigma) == 6589,
           "n=2048 p=4 corrected sigma == C++ NoiseModel.h (6589, printed by the [lut] test)")
    for qq in (97, 946_177):   # P3-A: NAF weight by popcount(x ^ 3x) == digit-by-digit NAF
        def naf_w(x):
            w = 0
            while x:
                if x & 1:
                    x -= 2 - (x & 3)
                    w += 1
                x //= 2
            return w
        brute = sum(naf_w(abs(x if x <= qq // 2 else x - qq)) for x in range(qq)) / qq
        expect(abs(naf_weight_mean(qq) - brute) < 1e-12, f"NAF weight mean of {qq} by popcount(x^3x) == digit loop")
    expect(abs(two_key_variance(2048, 946_177, 40.0) - 2048 * naf_weight_mean(946_177) * (1600 + 1 / 12)) < 1e-6
           and noise(paper_params(2048)).V_2k == 0.0, "two-key variance n W (sigma_e^2 + 1/12); 0 with one key")

    def var_rounded(s):       # Var(llround(N(0, s^2))): the switching key's errors (src/NTRU.cpp gen_two_key_ksk)
        c = s * math.sqrt(2)
        return sum(k * k * 0.5 * (math.erfc(-(k + 0.5) / c) - math.erfc(-(k - 0.5) / c))
                   for k in range(-12 * int(s) - 12, 12 * int(s) + 13))
    vr = {s: var_rounded(s) / (s * s + 1 / 12) - 1 for s in (1.0, 2.0, 4.966395229809904, 40.0)}
    expect(abs(vr[1.0]) < 2e-8 and all(abs(v) < 1e-12 for s, v in vr.items() if s > 1),
           f"V5: Var(llround(N(0, sigma_e^2))) = sigma_e^2 + 1/12 (rel. diff {vr[1.0]:.1e} at sigma_e = 1, "
           f"<= {max(abs(v) for s, v in vr.items() if s > 1):.0e} at 2, 4.97, 40): the 1/12 of two_key_variance")
    for n in NS_DOC:
        p = p1_params(n, 8.0)
        a2, b2 = p.layers
        expect(macs_per_msg(p, "p2") == p.h * (16 * a2 + p.L_Q * b2), f"n={n} P2 MACs equal h(16a + L_Q b) at L_Q=4")
        c = cost_terms(paper_params(n))
        expect(abs(c["main loop"] / n / ntt_cost(1024) - transforms_per_msg(paper_params(n), "p0a")) < 1e-9,
               f"n={n} cost-model main loop / (n C_N) == P0-A transforms per message")
    selftest_raised(expect)
    selftest_kernels(expect)
    selftest_stacka(expect)
    selftest_ntt_price(expect)
    selftest_r4_4(expect)
    selftest_r4_4b(expect)
    print(f"\n{len(fails)} failure(s)")
    return 1 if fails else 0


# R4-4 selftest constants (spec S5a 5.4 and appendix A.2) [Exact]
P1_CANDIDATES_P0C = (   # the P1 candidates as the P0-C model (1a7ac1c) wrote them: R4-4 must leave them unchanged
    (0.5, "ternary (current)", 925_697, (4, 4, 4, 4, 4), 335.3),
    (2.0, "uniform {-2..2}", 5_308_417, (6, 6, 6, 5), 335.1),
    (4.0, "uniform {-3..3}", 11_778_049, (6, 6, 6, 6), 335.6),
    (8.0, "centered binomial, 16 pairs", 25_417_729, (7, 6, 6, 6), 335.1),
)
R4_4_FIT = ("214.2311", "36.7675")    # A, B of acc_fit() to four decimals
# kernel_limits(): max_terms, 2-bit / 3-bit stored L, derived K_0 L (= S3a's [p4b-bounds] thresholds at 106M / 203M / 403M)
R4_4_LIMITS = {25_417_729: (7138, 1784, 892, 1189), 52_746_241: (1657, 414, 207, 276), 106_524_673: (406, 101, 50, 67),
               209_651_713: (104, 26, 13, 17), 203_274_241: (111, 27, 13, 18), 403_150_849: (28, 7, 3, 4)}
# 4c: delta = -log2 p_acc of the keygen rule, (n, h, l_pos): delta (exact counts, double logs; the C++ [p4c] delta test
# holds the same literals; design_presets 4.4)
R4_4_DELTA = {(2048, 46, 7): 4.829192716524915, (2048, 35, 7): 9.443675790759414, (2048, 35, 8): 0.5063248177499912,
              (4096, 32, 9): 0.724475313635758, (4096, 26, 9): 1.453421932039305, (4096, 26, 10): 0.020929329330803676,
              (8192, 26, 10): 1.4571775051286977, (8192, 23, 10): 2.071300616387333,
              (8192, 23, 11): 0.044738883648997446, (1024, 78, 6): 0.7004730790196811}
# 4a: design_presets 1.1's reference values [Mod] (two decimals): the 2-bit parity rows' LUT p_fail and the NAND anchors
# (P2 VAR8 L4, preset KS), n = 2048 / 4096 / 8192
R4_4_REFS = {"parity": ("-146.63", "-124.74", "-136.13"), "nand": ("-78.35", "-109.78", "-105.41")}
# R4-4 C++ cross-check values (spec S5a 5.4): BITID lines (%.17g) model.sigma, two_key.sigma_e,
# two_key.log2_pfail_sigma1 (and two_key.sigma_min) of three bitid.sh full-matrix rows, BOOTSTRAP (the model does not
# depend on the keys), with the eval flags that mirror each row's CMake line (n=2048, Param.h's presets).  R4 final
# (V5): the two-key values are the post-V5 C++'s (bitid.sh record of 80a9692)
R4_4_CPP_CHECKS = {
    "2048_var64_lut3": (("-D", "ACC_PARAM_VAR64", "--p2", "--msg-bits", "3", "--two-key-sigma", "2", "--ks-qbits", "26",
                         "--Bq", "32", "--drop", "6"),
                        dict(sigma=2405.9298979312352, sigma_e=2.0, log2_pfail_sigma1=-99.098039857870873)),
    "2048_qsigma_h35": (("-D", "ACC_PARAM_VAR8", "-D", "HAMMING_OVERRIDE=35", "-D", "LPOS_OVERRIDE=8", "--p2", "--p2-odd-ksaut",
                         "--two-key", "--qsigma-bits", "15", "--p-fail-claim", "-100", "--ks-qbits", "26"),
                        dict(sigma=4312.0475553586148, sigma_e=45.244225471856275, log2_pfail_sigma1=-139.7470513965321,
                             sigma_min=28.875030517578125)),
    "2048_kappa2": (("-D", "ACC_PARAM_VAR8", "--p2", "--msg-bits", "2", "--two-key", "--p-fail-claim", "-56", "--ks-qbits", "26",
                     "--Bq", "64", "--drop", "8", "--kappa", "2"),
                    dict(sigma=4496.4226259434117, sigma_e=18.967182342084861, log2_pfail_sigma1=-64.670845567212197)),
}


def selftest_r4_4(expect) -> None:
    """R4-4 checks of selftest (spec S5a 5.4): 4b (the DvW fit, the candidates, their kernel limits, the noise rule
    s2 <= 2p^2, the P1 candidates unchanged, include/Param.h's ACC_PARAM_VAR16..VAR128 blocks, eval --acc-q)."""
    def refused(fn):
        try:
            fn()
        except ValueError:          # InputError included
            return True
        return False
    A, B = acc_fit()
    res = [dvw_log2Q(c.s2) - math.log2(c.Q) for c in P1_CANDIDATES]
    expect((f"{A:.4f}", f"{B:.4f}") == R4_4_FIT and max(map(abs, res)) < 0.005,
           f"R4-4 fit (ln Q)^2 = A + B ln s2 over the P1 presets (least squares): A = {A:.4f}, B = {B:.4f}; fit - log2 Q "
           + " / ".join(f"{r:+.4f}" for r in res) + " bit, each within 0.005")
    ok = True
    for c, bits in zip(P4B_CANDIDATES, (26, 27, 28, 29)):
        m = re.search(r"(\d+) pairs", c.sampler)
        ok &= (ntt_friendly(c.Q, N_ACC) and (c.Q - 1).bit_length() == bits == sum(c.widths)
               and c.widths == balanced_widths(c.Q, 4) and m is not None and int(m.group(1)) == 2 * c.s2
               and c.beta_doc is None and acc_candidate(c.s2) is c)
    expect(ok, "R4-4 4b candidates s2 = 16/32/64/128: Q prime = 1 mod 2048, bit_width(Q-1) = 26/27/28/29 = the sum of "
               "the balanced L = 4 widths, CBD eta = 2 s2 pairs, never estimated (beta None), found by acc_candidate()")
    q21 = -(-(1 << 32) // 21)
    v64 = acc_candidate(64.0).Q
    expect(all(c.Q == prime_below(dvw_log2Q(c.s2)) for c in P4B_CANDIDATES if c.s2 != 64.0)
           and prime_below(dvw_log2Q(64.0)) == 209_651_713 and v64 == prime_below(27.599) == 203_274_241
           and 1 << 26 <= v64 < q21,
           f"R4-4 Q of VAR16/32/128 = prime_below(fit); VAR64 = prime_below(27.599) = 203,274,241 in [2^26, "
           f"ceil(2^32/21) = {q21:,}), below the fit prime 209,651,713 (plan C1)")
    lim = {Q: tuple(kernel_limits(Q)[k] for k in ("max_terms", "L_2bit_stored", "L_3bit_stored", "L_derived_k0"))
           for Q in R4_4_LIMITS}
    expect(lim == R4_4_LIMITS and all(v[0] == ((1 << 62) - 1) // (Q - 1) ** 2 for Q, v in lim.items()),
           "R4-4 kernel limits (Bounds.h): max_terms 1657 / 406 / 104 / 28 at the fit primes, 111 at 203,274,241 (= "
           "floor((2^62-1)/(Q-1)^2)); 2-bit / 3-bit stored L and derived K_0 L as design_presets 3.5 and A.2")

    def chk(s2, k):
        return lambda: replace(p1_params(2048, s2), msg_bits=k).check()
    expect(refused(chk(32.0, 1)) and not refused(chk(32.0, 2)) and refused(chk(64.0, 2)) and not refused(chk(64.0, 3))
           and not refused(chk(8.0, 1)) and refused(lambda: replace(paper_params(2048), s2=8.5).check())
           and not refused(lambda: replace(paper_params(2048), s2=512.0, msg_bits=4).check())
           and refused(lambda: replace(paper_params(2048), s2=513.0, msg_bits=4).check()),
           "R4-4 Params.check(): s2 <= Var(f_Q) = 2p^2: s2 = 32 refused at msg_bits 1, accepted at 2; 64 refused at 2, "
           "accepted at 3; 8 at 1 and 512 at 4 accepted (equality), 8.5 at 1 and 513 at 4 refused")
    expect(tuple((c.s2, c.sampler, c.Q, c.widths, c.beta_doc) for c in P1_CANDIDATES) == P1_CANDIDATES_P0C,
           "R4-4 P1_CANDIDATES unchanged (the literal tuple of the P0-C model; tables keeps its checks)")
    try:
        got = {c.s2: params_from_param_h(_param_h_path, "CONFIG_AMORTIZED_2048", (f"ACC_PARAM_VAR{c.s2:g}",))
               for c in P4B_CANDIDATES}
        same = all((g.Q, g.s2, g.acc_widths, g.aut_widths) == (c.Q, c.s2, c.widths, c.widths)
                   for c, g in zip(P4B_CANDIDATES, got.values()))
        detail = ""
    except (OSError, ValueError, KeyError, IndexError) as e:
        same, detail = False, f" ({e})"
    expect(same, f"R4-4 {Path(_param_h_path).name} ACC_PARAM_VAR16..VAR128 (read as CMake's -D): Q, noise variance "
                 f"(CBD eta/2) and accumulator / automorphism widths == P4B_CANDIDATES" + detail)
    v64p = replace(p1_params(2048, 64.0), msg_bits=3)
    expect(parse_acc_q(["64=209651713", "32 = 108,986,369"]) == {64.0: 209_651_713, 32.0: 108_986_369}
           and all(refused(lambda x=x: parse_acc_q(x)) for x in (["3=5"], ["64:209651713"], ["64=x"], ["64=1", "64=2"]))
           and "extrapolated from the DvW fit" in acc_s5_text(v64p)
           and "not covered by any estimate" in acc_s5_text(replace(v64p, Q=209_651_713))
           and "not covered by any estimate" in acc_s5_text(replace(v64p, s2=20.0))
           and acc_rule_dict(v64p) == {"s2": 64.0, "var_fQ": 128, "dvw_input": 64.0, "s5": True},
           "R4-4 eval --acc-q S2=Q parsing (candidate s2 only, each once) and the S5 text: 'extrapolated' at a 4b "
           "candidate's Q, 'not covered by any estimate' for any other (Q, s2) pair; acc_rule s2 / 2p^2 / DvW input")
    # 4c: the rejection-sampling delta, the sigma_e floor, kappa in sigma_auto
    worst = 0.0
    for (n, h, lp), want in R4_4_DELTA.items():
        acc, _, tot = pacc(n, h, 1 << lp)
        worst = max(worst, abs(delta_bits(acc, tot) - want) / max(1.0, want))
    expect(worst < 1e-12, f"R4-4 delta = -log2 p_acc at {len(R4_4_DELTA)} points (design_presets 4.4; the literals of the "
                          f"C++ [p4c] delta test): max rel. diff {worst:.1e} (< 1e-12)")
    floors = [two_key_sigma_floor(q, 15) for q in (946_177, 1_892_353, 5_767_169)]
    expect(floors == [28.875030517578125, 57.750030517578125, 176.000030517578125]
           and two_key_sigma_floor(946_177, 0) == 1.0 and two_key_sigma_floor(946_177, 22) == 1.0
           and two_key_sigma_floor(5_767_169, 22) == 5_767_169 / 2 ** 22,
           "R4-4 floor sigma_min = max(1, q/2^b): q/2^15 = 28.875030517578125 / 57.750030517578125 / 176.000030517578125 "
           "(n = 2048 / 4096 / 8192); 1 for b = 0 and for q/2^22 < 1")
    expect(check_kappa(None, 1) == 1.0 and check_kappa(1.5, 2) == 1.5 and refused(lambda: check_kappa(2.0, 1))
           and refused(lambda: check_kappa(0.5, 2)) and refused(lambda: check_kappa(math.inf, 3))
           and check_qsigma_bits(None) == 0 and check_qsigma_bits(8) == 8 and check_qsigma_bits(22) == 22
           and refused(lambda: check_qsigma_bits(7)) and refused(lambda: check_qsigma_bits(23)),
           "R4-4 --kappa (>= 1, finite, needs msg_bits >= 2) and --qsigma-bits (8..22) checked as CMake's LUT_KAPPA and "
           "TWO_KEY_QSIGMA_BITS")
    pk, kw = replace(raised_preset(2048), tk_sigma=0.0), {"odd_ksaut": True}
    s1, s2_ = (two_key_sigma_for(pk, "p2", -58.0, True, k, **kw) for k in (1.0, 2.0))
    nw = pk.n * naf_weight_mean(pk.q)
    e_out = noise(pk, "p2", **kw).E_out
    nand = [two_key_sigma_for(replace(pk, msg_bits=1), "p2", -100.0, False, k, **kw) for k in (1.0, 2.0)]
    expect((f"{s1:.2f}", f"{s2_:.2f}") == ("42.59", "18.97") and abs((s1 * s1 - s2_ * s2_) - e_out / nw) < 1e-9 * e_out / nw
           and f"{e_out / nw:.6f}" == "1454.354928" and nand[0] == nand[1],
           f"R4-4 kappa in sigma_auto (2048_kappa2: R4-1 n=2048 preset, target -58): sigma_e {s1:.4f} (kappa 1) / "
           f"{s2_:.4f} (kappa 2); sigma(1)^2 - sigma(2)^2 = E_out/(n W) = {e_out / nw:.6f} (rel 1e-9, design_presets "
           f"4.2); NAND ignores kappa")
    # 4a: design_presets 1.1's reference values and the Phase-A sigma of E2 / E3 (C++ reports of S1 [M-prev]; sigma_e
    # with the two-key rounding of R4 final (V5): the pre-V5 reports printed 11.00 / 4.52 / 3.47)
    par = tuple(f"{noise(parity_point(n), 'p2', odd_ksaut=True).log2_pfail_lut(1.0):.2f}" for n in NS_DOC)
    nand_ref = tuple(f"{noise(p1_params(n, 8.0), 'p2', odd_ksaut=True).log2_pfail:.2f}" for n in NS_DOC)
    expect({"parity": par, "nand": nand_ref} == R4_4_REFS,
           f"R4-4 design_presets 1.1: parity rows 2^{' / 2^'.join(par)}, NAND anchors 2^{' / 2^'.join(nand_ref)} (P2)")
    got = []
    for widths, k, qb, B, drop, t in (((5,) * 5, 3, 26, 64, 8, -102.0), ((4,) + (3,) * 7, 4, 26, 32, 6, -96.0),
                                      ((4,) + (3,) * 7, 4, 27, 128, 6, -96.0)):
        p = replace(p1_params(2048, 8.0), acc_widths=widths, msg_bits=k, ks_qbits=qb, Bq=B, drop_q=drop)
        got.append((f"{noise(p, 'p2', **kw).sigma:.1f}", f"{two_key_sigma_for(p, 'p2', t, True, **kw):.2f}"))
    expect(got == [("1982.0", "10.99"), ("780.2", "4.51"), ("851.5", "3.46")],
           "R4-4 Phase A (n=2048, VAR8 P2, ACC_WIDTHS, aut 7,6,6,6): 3-bit L5 (64,3,8) at 2^26 sigma 1982.0, sigma_e 10.99 "
           "at -102 (E2); 4-bit L8 (32,4,6) at 2^26 780.2, 4.51 at -96; (128,3,6) at 2^27 851.5, 3.46 at -96 (E3)")
    # the C++ BITID of three new bitid.sh rows: eval with the same flags (the counterpart of C++ two_key.log2_pfail_sigma1
    # is eval's p_fail at sigma_e = 1, in sums of kappa outputs for a LUT)
    for row, (flags, c) in R4_4_CPP_CHECKS.items():
        try:
            a = build_parser().parse_args(["eval", "--param-h", str(_param_h_path), "--config", "CONFIG_AMORTIZED_2048", *flags])
            p = params_from_args(a)
            r = noise(p, "p2", odd_ksaut=a.p2_odd_ksaut, k0_derived=a.p2_k0_derived)
            f = replace(r, V_2k=two_key_variance(p.n, p.q, 1.0))
            got = dict(sigma=r.sigma, sigma_e=p.tk_sigma,
                       log2_pfail_sigma1=f.log2_pfail_lut(eval_kappa(a, p)) if p.msg_bits > 1 else f.log2_pfail,
                       sigma_min=two_key_sigma_floor(p.q, eval_qsigma_bits(a)))
            worst, detail = max(abs(got[k] - v) / abs(v) for k, v in c.items()), ""
        except (OSError, ValueError, KeyError, IndexError, SystemExit) as e:   # SystemExit: argparse refused a flag
            worst, detail = math.inf, f" ({e!r})"
        expect(worst < 1e-9, f"R4-4 bitid row {row}: eval {' '.join(flags)} gives the C++ BITID " + ", ".join(c)
                             + f" (max rel. diff {worst:.1e}, < 1e-9)" + detail)


# R4-4 part two selftest constants (spec S5b 5.5, Appendix A) [Mod], with the frozen design-era costs: per cell (n, message
# bits, claim) the row's schedule, KS gadget (B, l, drop) at Q', log2 p_fail at sigma_e = 1, sigma_e max and the ratio
# to the 2-bit parity row. Phase B (1+3+4b) at VAR64 = 203,274,241 = plan 7.2-7.3 (plan W6 acceptance 4)
R4_4B_PHASE_B = {
    (2048, 3, -100): ("2/A5,3/A4,3/A4", (64, 3, 8), "-107.38", "4.99", "0.717"),
    (2048, 4, -94): ("2/E5,3/A6,3/A6", (32, 4, 6), "-99.12", "2.24", "0.979"),
    (2048, 4, -100): ("2/A6,3/A6,3/A6", (32, 4, 6), "-111.51", "3.34", "1.007"),
    (4096, 3, -100): ("2/A4,3/A4,3/A4,2/A4", (64, 3, 9), "-112.85", "9.39", "0.690"),
    (4096, 4, -94): ("2/A6,3/A5,3/A5,2/A6", (32, 4, 7), "-97.20", "2.00", "0.932"),
    (4096, 4, -100): ("2/A5,3/A5,3/A6,2/A6", (32, 4, 7), "-103.17", "1.89", "0.945"),
    (8192, 3, -100): ("2/A4,3/A4,3/A4,3/A4", (64, 3, 9), "-119.50", "24.05", "0.761"),
    (8192, 4, -94): ("2/A6,3/A5,3/A5,3/A5", (32, 4, 7), "-96.56", "2.66", "0.986"),
    (8192, 4, -100): ("2/E5,3/A5,3/A5,3/A6", (32, 4, 7), "-104.44", "4.91", "1.013")}
# the same at DP's fit prime (lutpresets --acc-q 64=209651713) = design_presets 2.3 / 2.5's cells (C20 demonstrated)
R4_4B_PHASE_B_FIT = {
    (2048, 3, -100): ("2/A5,3/A4,3/A4", (64, 3, 8), "-112.66", "6.78", "0.717"),
    (2048, 4, -94): ("2/A5,3/A6,3/A6", (32, 4, 6), "-96.79", "1.43", "0.962"),
    (2048, 4, -100): ("2/A6,3/A6,3/A6", (32, 4, 6), "-113.89", "3.66", "1.007"),
    (4096, 3, -100): ("2/A4,3/A4,3/A4,2/A4", (64, 3, 9), "-118.79", "11.36", "0.690"),
    (4096, 4, -94): ("2/E5,3/A5,3/A6,2/A5", (32, 4, 7), "-99.08", "2.92", "0.922"),
    (4096, 4, -100): ("2/E5,3/A5,3/A6,2/E5", (32, 4, 7), "-102.59", "1.52", "0.935"),
    (8192, 3, -100): ("2/A4,3/A4,3/A4,3/A4", (64, 3, 9), "-125.73", "27.29", "0.761"),
    (8192, 4, -94): ("2/A6,3/A5,3/A5,3/A5", (32, 4, 7), "-100.43", "6.89", "0.986"),
    (8192, 4, -100): ("2/A5,3/A5,3/A5,3/A6", (32, 4, 7), "-105.24", "5.61", "0.999")}
# Phase A (item 1, VAR8, uniform) = plan 7.2-7.3; n=8192 sigma_e 41.83 / 16.90 = the C++ model of S5a's R1c / R2c
# reports [M-prev] and 14.95, all with E_ksaut once (R11)
R4_4B_PHASE_A = {
    (2048, 3, -100): ("2/E5,2/E5,2/E5,2/E5", (64, 3, 8), "-136.54", "10.99", "0.997"),
    (2048, 4, -94): ("2/E8,2/E8,2/E8,2/E8", (32, 4, 6), "-113.30", "4.51", "1.535"),
    (2048, 4, -100): ("2/E8,2/E8,2/E8,2/E8", (32, 4, 6), "-113.30", "3.59", "1.535"),
    (4096, 3, -100): ("2/E5,2/E5,2/E5,2/E5,2/E5", (64, 3, 9), "-164.56", "18.52", "0.999"),
    (4096, 4, -94): ("2/E7,2/E7,2/E7,2/E7,2/E7", (32, 4, 7), "-117.12", "6.67", "1.358"),
    (4096, 4, -100): ("2/E7,2/E7,2/E7,2/E7,2/E7", (32, 4, 7), "-117.12", "5.50", "1.358"),
    (8192, 3, -100): ("2/E5,2/E5,2/E5,2/E5,2/E5,1/E5", (64, 3, 9), "-184.56", "41.83", "1.207"),
    (8192, 4, -94): ("2/E7,2/E7,2/E7,2/E7,2/E7,1/E7", (32, 4, 7), "-131.80", "16.89", "1.631"),
    (8192, 4, -100): ("2/E7,2/E7,2/E7,2/E7,2/E7,1/E7", (32, 4, 7), "-131.80", "14.95", "1.631")}
# 4c with Stack A (--items 1,3,4c, rows 1+3+4c; design_presets 4.3's "1+3" rows with k_0 = 2): (n, message bits) ->
# schedule, KS, log2 p_fail at sigma_min, sigma_e max, ratio to NAND (2-bit: to the parity row), gain against the paper
# h (1+3), delta bits
R4_4B_4C = {
    (2048, 1): ("2/A4,3/A4,3/A4", (256, 2, 10), "-171.42", "62.36", "0.630", "0.769", "9.444"),
    (2048, 2): ("2/A5,3/A4,3/A4", (64, 3, 8), "-109.05", "30.94", "0.552", "0.821", "9.444"),
    (4096, 1): ("2/A4,3/A4,3/A4,2/A4", (256, 2, 11), "-159.57", "92.36", "0.686", "0.820", "1.453"),
    (8192, 1): ("2/A4,3/A4,3/A4,3/A4", (256, 2, 11), "-107.65", "185.19", "0.678", "0.891", "2.071")}


# R4-4 part two C++ cross-check values (spec S5b 5.5 item 11): BITID lines (%.17g) model.sigma, two_key.sigma_e,
# two_key.log2_pfail_sigma1, model.E_layers and model.E_dropped (and two_key.sigma_min where the row has a floor) of the
# three bitid.sh rows of R4-4 part two, BOOTSTRAP (the model does not depend on the keys), from the S5b validator's
# record of 9cd9aa4 (pre-V5: S6 updates them with V5), with the eval flags that mirror each row's CMake line
R4_4B_CPP_CHECKS = {
    "2048_lut3_B": ("CONFIG_AMORTIZED_2048",
                    ("-D", "ACC_PARAM_VAR64", "--p2", "--msg-bits", "3", "--two-key", "--p-fail-claim", "-100",
                     "--ks-qbits", "26", "--Bq", "64", "--drop", "8", "--schedule", "2/A5,3/A4,3/A4"),
                    dict(sigma=2293.9421944075448, sigma_e=4.9959388298986394, log2_pfail_sigma1=-107.40045096985837,
                         E_layers=226415880215.0, E_dropped=18525202455.0)),
    "2048_lut4_B": ("CONFIG_AMORTIZED_2048",
                    ("-D", "ACC_PARAM_VAR64", "--p2", "--msg-bits", "4", "--two-key", "--p-fail-claim", "-94",
                     "--ks-qbits", "26", "--Bq", "32", "--drop", "6", "--schedule", "2/E5,3/A6,3/A6"),
                    dict(sigma=906.56056403038122, sigma_e=2.2537634686484145, log2_pfail_sigma1=-99.18408667390581,
                         E_layers=32986373818.0, E_dropped=4124057274.0)),
    "8192_4c_13": ("CONFIG_AMORTIZED_8192",
                   ("-D", "ACC_PARAM_VAR8", "-D", "HAMMING_OVERRIDE=23", "-D", "LPOS_OVERRIDE=10", "--p2", "--two-key",
                    "--qsigma-bits", "15", "--p-fail-claim", "-100", "--ks-qbits", "27", "--schedule", "2/A4,3/A4,3/A4,3/A4"),
                   dict(sigma=20532.898236524139, sigma_e=185.19507659382987, log2_pfail_sigma1=-226.7492611159399,
                        E_layers=6434155194.0, E_dropped=1029253818.0, sigma_min=176.00003051757812)),
}


def selftest_r4_4b(expect) -> None:
    """R4-4 part two checks of selftest (spec S5b 5.5), with the frozen design-era costs (SELFTEST_DESIGN_COSTS):
    lutpresets against plan 7.2-7.3 (Phase B and A), design_presets 2.3 / 2.5 at DP's fit prime (C20), the other
    subsets, the 4c rows and the 4b choice; the rows' CMake lines (4b presets, noise names, LUT_KAPPA,
    TWO_KEY_QSIGMA_BITS); the engine's sigma_e max of uniform rows with a 1-bit tail (R11); lutpresets' input errors."""
    def refused(fn, *words):
        try:
            fn()
        except ValueError as e:     # InputError included
            return all(w in str(e) for w in words)
        return False
    D = (SELFTEST_DESIGN_COSTS,)
    cells = [(n, k, c) for n in NS_DOC for k, c in LUT_CELLS]

    def cell_row(rows, sub):
        return next(r for r in rows if tuple(r["items"]) == sub and r["rank"] == 1)

    def key(r, ref):
        ks, se = r["ks"], r["sigma_e_max"]
        return (r["schedule"], (ks["B"], ks["l"], ks["drop"]), f"{r['log2_pfail']:.2f}", None if se is None else f"{se:.2f}",
                f"{r['cost_us'][SELFTEST_DESIGN_COSTS['name']] / ref:.3f}")
    full = {c: lut_rows(*c, cost_set=SELFTEST_DESIGN_COSTS) for c in cells}
    par = {n: lut_references(n, SELFTEST_DESIGN_COSTS)[0] for n in NS_DOC}
    # 1. Phase B = plan 7.2-7.3 (VAR64 at 203,274,241, design costs)
    got = {c: key(cell_row(rows, ("1", "3", "4b")), par[c[0]]) for c, rows in full.items()}
    bad = [f"{c}: {g}" for c, g in got.items() if g != R4_4B_PHASE_B[c]]
    expect(not bad and all(cell_row(rows, ("1", "3", "4b"))["phase"] == "B" and cell_row(rows, ("1", "3", "4b"))["s2"] == 64
                           for rows in full.values()),
           "lutpresets Phase B (1+3+4b, VAR64 = 203,274,241, design-era hexl-vm) = plan 7.2-7.3 in all 9 cells: "
           "schedule, KS at Q', log2 p_fail at sigma_e = 1, sigma_e max, x parity (n=2048 3-bit 2/A5,3/A4,3/A4 (64,3,8) "
           "2^-107.40, 5.00, x0.717)" + (f" (differ: {bad})" if bad else ""))
    # 2. at DP's fit prime 209,651,713: design_presets 2.3 / 2.5's cells (C20: Phase B is an output of --acc-q)
    fit = {c: key(cell_row(lut_rows(*c, cost_set=SELFTEST_DESIGN_COSTS, acc_q={64.0: 209_651_713},
                                    items=frozenset(("1", "3", "4b"))), ("1", "3", "4b")), par[c[0]]) for c in cells}
    bad = [f"{c}: {g}" for c, g in fit.items() if g != R4_4B_PHASE_B_FIT[c]]
    moved = sum(R4_4B_PHASE_B[c][0] != R4_4B_PHASE_B_FIT[c][0] for c in cells)
    expect(not bad and moved == 4,
           "lutpresets --acc-q 64=209651713 (DP's fit prime): design_presets 2.3 / 2.5's nine Phase-B cells (middle layers "
           "in the engine's order); 4 of the 9 lines differ from those at 203,274,241 (plan C20)"
           + (f" (differ: {bad})" if bad else ""))
    # 3. Phase A = plan 7.2-7.3 (n=8192 sigma_e with E_ksaut once, R11)
    got = {c: key(cell_row(rows, ("1",)), par[c[0]]) for c, rows in full.items()}
    bad = [f"{c}: {g}" for c, g in got.items() if g != R4_4B_PHASE_A[c]]
    expect(not bad and all(cell_row(rows, ("1",))["phase"] == "A" and cell_row(rows, ("1",))["uniform"]
                           for rows in full.values()),
           "lutpresets Phase A (item 1, VAR8, uniform) = plan 7.2-7.3 in all 9 cells; n=8192 sigma_e max 41.83 / 16.90 "
           "(the C++ model of S5a's R1c / R2c reports) / 14.95" + (f" (differ: {bad})" if bad else ""))
    # 4. today / 1+3 / 1+4b (design_presets 2.3's rows; today n=8192 -131.01: the C++ rule aut = the preset's widths)
    t4, t8 = cell_row(full[(4096, 3, -100)], ("today",)), cell_row(full[(8192, 3, -100)], ("today",))
    f3 = cell_row(full[(2048, 3, -100)], ("1", "3"))
    b2, b4 = cell_row(full[(2048, 3, -100)], ("1", "4b")), cell_row(full[(4096, 3, -100)], ("1", "4b"))
    v16 = next(c for c in b2["s2_candidates"] if c["s2"] == 16.0)
    b44 = cell_row(full[(4096, 4, -94)], ("1", "4b"))     # the 0.5 % rule: VAR16, although VAR32 / VAR64 cost less
    c44 = {c["s2"]: c["ratio"] for c in b44["s2_candidates"]}
    ok = (key(t4, par[4096])[:3] == ("2/E7,2/E7,2/E7,2/E7,2/E7", (2, 18, 3), "-104.97") and t4["ks"]["at"] == "q"
          and f"{t4['cost_us'][SELFTEST_DESIGN_COSTS['name']] / par[4096]:.3f}" == "1.367" and t4["ksk_bytes"] == 288 * MIB
          and t4["sigma_e_max"] is None
          and key(t8, par[8192])[:3] == ("2/E5,2/E5,2/E5,2/E5,2/E5,1/E5", (4, 9, 5), "-131.01")
          and f"{t8['cost_us'][SELFTEST_DESIGN_COSTS['name']] / par[8192]:.3f}" == "1.216"
          and key(f3, par[2048]) == ("2/E5,3/A5,3/A5", (64, 3, 8), "-102.91", "2.28", "0.856") and f3["phase"] == "fallback"
          and b2.get("same_as") == "1" and b2["s2"] == 8.0 and key(b2, par[2048]) == R4_4B_PHASE_A[(2048, 3, -100)]
          and v16["schedule"] == "2/E5,2/E5,2/E5,2/E5" and v16["ratio"] <= 1 + LUT_TIE
          and key(b4, par[4096]) == ("2/E4,2/E4,2/E4,2/E4,2/E4", (64, 3, 9), "-112.85", "9.39", "0.819")
          and b4["s2"] == 64.0 and "same_as" not in b4
          and key(b44, par[4096]) == ("2/E6,2/E6,2/E6,2/E6,2/E6", (32, 4, 7), "-107.93", "5.26", "1.179")
          and b44["s2"] == 16.0 and 1.0 < c44[16.0] <= 1 + LUT_TIE and min(c44.values()) == 1.0
          and cell_row(full[(2048, 3, -100)], ("today",))["schedule"] is None)
    expect(ok, "lutpresets today / 1+3 / 1+4b: today n=4096 3-bit E7 x5 + KS(2,18,3) at q 2^-104.97 x1.367 KSK 288 MiB, "
               "n=8192 E5 x5 + 1/E5 (4,9,5) 2^-131.01 x1.216, n=2048 unreachable; 1+3 n=2048 2/E5,3/A5,3/A5 2^-102.91 "
               "2.28 x0.856; 1+4b n=2048 3-bit = the 1 row (VAR8: VAR16's E5 x4 ties within 0.5 %), n=4096 VAR64 E4 x5 "
               f"2^-112.85 9.39 x0.819; n=4096 4-bit 2^-94 VAR16 E6 x5 2^-107.93 5.26 x1.179 (the 0.5 % rule: VAR16 at "
               f"x{c44[16.0]:.4f} of the cheapest s2)")
    # 5. the 4c rows with Stack A (1+3+4c, design_presets 4.3's "1+3" rows, k_0 = 2)
    bad = []
    for (n, k), want in R4_4B_4C.items():
        rows = lut_rows(n, k, -100, cost_set=SELFTEST_DESIGN_COSTS, items=frozenset(("1", "3", "4c")))
        r = cell_row(rows, ("1", "3", "4c"))
        got = key(r, 1.0)[:4] + (f"{r['vs_parity'] if k == 2 else r['vs_nand']:.3f}", f"{r['vs_paper_h']:.3f}",
                                 f"{r['delta_bits']:.3f}")
        if got != want or r["sigma_min"] != two_key_sigma_floor(PAPER_BASE[n]["q"], 15) or r["h"] != TWO_KEY_H[n]:
            bad.append(f"n={n} k={k}: {got}")
    expect(not bad, "lutpresets --items 1,3,4c (h = 35 / 26 / 23, the floor q/2^15): design_presets 4.3's 1+3 rows with "
                    "k_0 = 2: n=2048 NAND 2/A4,3/A4,3/A4 (256,2,10) 2^-171.42 at sigma_min, sigma_e max 62.36, x0.630 NAND, "
                    "x0.769 against the paper h, delta 9.444; 2-bit 2/A5,3/A4,3/A4 30.94 x0.552 parity; n=4096 92.36; "
                    "n=8192 185.20 x0.891" + (f" (differ: {bad})" if bad else ""))
    # 6. the 4b choice: VAR64 in all 9 Phase-B cells by default; VAR128 (experimental, only if listed) would be cheaper
    # in 7 of 9 (ties at n = 4096 / 8192 3-bit, where the 0.5 % rule keeps VAR64)
    wide = {c: cell_row(lut_rows(*c, cost_set=SELFTEST_DESIGN_COSTS, s2_list=LUT_S2 + (128.0,)), ("1", "3", "4b"))
            for c in cells}
    n128 = sum(r["s2"] == 128.0 for r in wide.values())
    ties = [c for c, r in wide.items() if r["s2"] == 64.0
            and next(x for x in r["s2_candidates"] if x["s2"] == 128.0)["ratio"] <= 1 + LUT_TIE]
    expect(LUT_S2 == (8.0, 16.0, 32.0, 64.0) and n128 == 7 and sorted(ties) == [(4096, 3, -100), (8192, 3, -100)],
           f"lutpresets 4b choice: VAR64 in all 9 Phase-B cells with the default s2 = 8,16,32,64; with 128 listed VAR128 "
           f"is cheaper in {n128} of 9 (the default leaves the experimental VAR128 out), ties at n=4096 / 8192 3-bit")
    # 7. cmake_args: the 4b presets by s2 (ACC_PARAM=VAR<s2>, ACC_Q when the row's Q is not the candidate's), the CMake
    # noise names (TERNARY, then CBD<eta>, then UNIFORM<B>: every earlier line unchanged), LUT_KAPPA and the floor
    p64 = replace(p1_params(2048, 64.0), msg_bits=3)
    rows = [search_schedules(replace(p64, Q=Q), -102.0, cost_sets=D, ks_qbits=26, two_key=True, claim=-100, top=1)[0]
            for Q in (203_274_241, 209_651_713)]
    tail = ["-DENABLE_P2=ON", "-DMSG_BITS=3", "-DTWO_KEY=ON", "-DP_FAIL_CLAIM=-100", "-DKS_QBITS=26", "-DKS_BQ=64",
            "-DKS_DROP=8", "-DP2_SCHEDULE=2/A5,3/A4,3/A4", "-DSELECTED_FUNC=BOOTSTRAP"]
    want = [["-DPARAM=CONFIG_AMORTIZED_2048", "-DACC_PARAM=VAR64"] + tail,
            ["-DPARAM=CONFIG_AMORTIZED_2048", "-DACC_PARAM=VAR64", "-DACC_Q=209651713"] + tail]
    rk = search_schedules(replace(p1_params(2048, 8.0), msg_bits=2), -100.0, cost_sets=D, kappa=2.0, top=1)[0]
    p23 = replace(p1_params(8192, 8.0), h=23)
    rc = search_schedules(p23, -102.0, cost_sets=D, ks_qbits=27, two_key=True, claim=-100, qsigma_bits=15,
                          sigma_floor=two_key_sigma_floor(p23.q, 15), top=1)[0]
    f = replace(p64, s2=48.0)
    fn = ["-DACC_WIDTHS=7,7,7,7", "-DAUT_WIDTHS=7,7,7,7", "-DSELECTED_FUNC=BOOTSTRAP"]
    names = {s2: cmake_noise_name(s2) for s2 in (0.5, 2 / 3, 2.0, 20 / 3, 8.0, 30.0, 48.0, 110 / 3, 602.0, 513.0)}
    ok_names = (all(cmake_noise_name(e / 2) == f"CBD{e}" for e in range(2, 1025))
                and all(cmake_noise_name(b * (b + 1) / 3) == (f"CBD{b * (b + 1) * 2 // 3}" if b * (b + 1) % 3 == 0
                                                             and b * (b + 1) * 2 // 3 <= 1024 else f"UNIFORM{b}")
                        for b in range(1, 10000)))
    expect([r["cmake"] for r in rows] == want
           and " ".join(rk["cmake"]) == "-DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 "
                                        "-DLUT_KAPPA=2 -DKS_BQ=2 -DKS_DROP=4 -DP2_SCHEDULE=2/A5,3/A5,3/A6 "
                                        "-DSELECTED_FUNC=BOOTSTRAP"
           and " ".join(rc["cmake"]) == "-DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DHAMMING=23 "
                                        "-DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DTWO_KEY_QSIGMA_BITS=15 -DKS_QBITS=27 "
                                        "-DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4 -DSELECTED_FUNC=BOOTSTRAP"
           and cmake_args(f) == ["-DPARAM=CONFIG_AMORTIZED_2048", "-DACC_Q=203274241", "-DACC_NOISE=CBD96",
                                 "-DENABLE_P2=ON", "-DMSG_BITS=3"] + fn
           and cmake_args(replace(f, s2=110 / 3)) == ["-DPARAM=CONFIG_AMORTIZED_2048", "-DACC_Q=203274241",
                                                      "-DACC_NOISE=UNIFORM10", "-DENABLE_P2=ON", "-DMSG_BITS=3"] + fn
           and cmake_args(replace(f, s2=64.0, acc_widths=(4,) * 7)) == [
               "-DPARAM=CONFIG_AMORTIZED_2048", "-DACC_PARAM=VAR64", "-DENABLE_P2=ON", "-DMSG_BITS=3",
               "-DACC_WIDTHS=4,4,4,4,4,4,4", "-DSELECTED_FUNC=BOOTSTRAP"]
           and names == {0.5: "TERNARY", 2 / 3: "UNIFORM1", 2.0: "CBD4", 20 / 3: "UNIFORM4", 8.0: "CBD16", 30.0: "CBD60",
                         48.0: "CBD96", 110 / 3: "UNIFORM10", 602.0: "UNIFORM42", 513.0: None}
           and ok_names
           and refused(lambda: cmake_args(p64, qsigma_bits=15), "TWO_KEY_QSIGMA_BITS=15", "two keys"),
           "R4-4 part two cmake_args: the n=2048 Phase-B 3-bit row (design costs) -> -DACC_PARAM=VAR64 ... "
           "-DP2_SCHEDULE=2/A5,3/A4,3/A4 (spec S5b 5.3.2), at Q = 209,651,713 -DACC_PARAM=VAR64 -DACC_Q=209651713; "
           "-DLUT_KAPPA=2 (kappa 2, 2-bit 2^-100); -DTWO_KEY_QSIGMA_BITS=15 after the two-key arguments (C8192's line); "
           "s2 = 48 -> -DACC_Q -DACC_NOISE=CBD96, 110/3 -> UNIFORM10; CMake noise names TERNARY, CBD<eta> (eta 1..1024), "
           "UNIFORM<B> (B 1..9999) only where no CBD has the variance (30 -> CBD60, 602 -> UNIFORM42, 513 none); the "
           "floor without two keys refused")
    # 8. R11: the engine's sigma_e max counts E_ksaut once with a 1-bit tail, as its p_fail and the C++ model do;
    # n=8192 Phase A 4-bit 2^-94 (E7 x5 + 1/E7, (32,4,7) at 2^27): 16.894 since V5 (16.896 before V5, the sigma_e of
    # S5a's R2c report [M-prev]; 17.3687 before R11); schedule rows are unchanged (the schedule path counts the tail itself)
    p = replace(p1_params(8192, 8.0), msg_bits=4)
    r = search_schedules(p, -96.0, cost_sets=(SELFTEST_DESIGN_COSTS,), ks_qbits=27, two_key=True, uniform=True, Ls=(7,),
                         top=1, claim=-94)[0]
    ps = replace(p, schedule=parse_schedule("2/E5,2,2,2,2,1", p.Q, p.l_pos, p.acc_widths), ks_qbits=27, Bq=32, drop_q=7)
    expect(r["schedule"] == "2/E7,2/E7,2/E7,2/E7,2/E7,1/E7" and r["uniform"]
           and (r["ks"]["B"], r["ks"]["l"], r["ks"]["drop"]) == (32, 4, 7) and f"{r['sigma_e_max']:.3f}" == "16.894"
           and f"{r['log2_pfail']:.2f}" == "-131.80"
           and _sigma_e_max(ps, -96.0, 1.0, True) == two_key_sigma_for(ps, "p2", -96.0, True),
           f"R11: the engine's sigma_e max counts E_ksaut once with a 1-bit tail: n=8192 Phase A 4-bit 2^-94 "
           f"(E7 x5 + 1/E7, (32,4,7) at 2^27, 2^{r['log2_pfail']:.2f} at sigma_e = 1): {r['sigma_e_max']:.3f} (V5; "
           f"S5a's R2c report printed the pre-V5 C++ model 16.896; 17.3687 without it); a schedule's sigma_e max is unchanged")
    import contextlib
    import io

    def run_cmd(*argv):
        a = build_parser().parse_args(list(argv))
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = a.func(a)
        return rc, buf.getvalue()
    # 9. twokey --schedule (design_presets 4.2): the P2 rows with the schedule's per-layer model where l_pos + 1 is its
    # bit sum; A.3's first row (n=2048 h=35 l_pos=7 NAND, the floor q/2^15) = check 5's 1+3+4c row
    rc, txt = run_cmd("twokey", "--n", "2048", "--msg-bits", "1", "--h", "35", "--lpos", "7", "--qsigma-bits", "15",
                      "--ks-qbits", "26", "--targets=-102", "--schedule", "2/A4,3/A4,3/A4")
    tab = {tuple(c.strip() for c in ln.strip("|").split("|"))[:3]: [c.strip() for c in ln.strip("|").split("|")]
           for ln in txt.splitlines() if ln.startswith("| 2048 ")}
    v8 = tab.get(("2048", "VAR8", "P2 2/A4,3/A4,3/A4"))
    rc2, txt2 = run_cmd("twokey", "--n", "2048", "--msg-bits", "1", "--h", "35", "--targets=-102", "--schedule",
                        "2/A4,3/A4,3/A4")
    expect(rc == 0 and v8 is not None and v8[3] == "35/7" and v8[7] == "28.88" and v8[8] == "62.36 (q/s=2^13.89)"
           and ("2048", "VAR8", "P0") in tab and "R4-4 part two: the P2 rows use the P2 schedule" in txt
           and rc2 == 0 and "R4-4: n=2048 VAR8 h/l_pos 35/8: P2 left out: l_pos + 1 = 9, the schedule has 8 bits" in txt2,
           "twokey --schedule 2/A4,3/A4,3/A4 (n=2048 h=35 l_pos=7 NAND, --qsigma-bits 15, KS_QBITS 26, 2^-102): the P2 row "
           "'P2 2/A4,3/A4,3/A4' with sigma_e 62.36 (q/s=2^13.89) >= sigma_min 28.88 (= lutpresets' 1+3+4c row); without "
           "--lpos the l_pos + 1 rows (9 bits) are left out with a note")
    # 10. lutpresets: the command line end to end (text and --json); the input errors of lutpresets, twokey --schedule
    # and schedule --acc-q / --qsigma-bits (InputError: main exits 2)

    def run(*args):
        return run_cmd("lutpresets", *args)
    rc, txt = run("--n", "2048", "--cells", "3:-100")
    rcj, js = run("--n", "2048", "--cells", "3:-100", "--json")
    doc = json.loads(js)
    line = ("Phase B (items 1+3+4b): cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 "
            "-DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4 "
            "-DSELECTED_FUNC=BOOTSTRAP .")
    expect(rc == 0 == rcj and line in txt.splitlines() and "NOT a security estimate" in txt
           and "[S5: extrapolated, not estimated]" in txt and "Phase A (items 1): cmake " in txt
           and sorted(doc) == sorted(("cost_set", "blocks", "margin", "kappa", "qbits", "s2", "acc_q", "items", "L", "max_k",
                                      "top", "fourc", "cells"))
           and [tuple(r["items"]) for r in doc["cells"][0]["rows"]] == lut_subsets(frozenset(("1", "3", "4b")))
           and set(doc["cells"][0]["references"]) == {"parity_us", "nand_us"},
           "lutpresets --n 2048 --cells 3:-100: exit 0, the documented Phase B line (spec S5b 5.3.2), the S4 / S5 "
           "placeholder warning and the S5 tag; --json: the keys of spec S5b 5.1.3, one row per item subset in order")

    def lp(*args):
        return lambda: run(*args)
    errs = ((("--cells", "3-100"), ("--cells", "is not K:C")), (("--cells", "10:-100"), ("message bits 10",)),
            (("--cells", "3:-1000"), ("claim -1000",)), (("--cells", "3:0"), ("claim 0",)),
            (("--cells", "3:-100,3:-100"), ("given twice",)), (("--s2", "8,24"), ("--s2", "4b candidate")),
            (("--acc-q", "64=209651712"), ("not a prime",)), (("--acc-q", "128=403150849"), ("does not list",)),
            (("--acc-q", "3=5"), ("S2 must be",)), (("--qbits", "26,27"), ("three KS_QBITS",)),
            (("--qbits", "26,27,31"), ("outside 22..30",)), (("--qbits", "26,27,22"), ("Q'", "(q, 2^30]")),
            (("--unit-costs", "hexl-vm", "--unit-costs", "kernels-vm"), ("exactly one cost set",)),
            (("--h", "35"), ("need 4c",)), (("--qsigma-bits", "15"), ("need 4c",)), (("--items", "3,4b"), ("contain 1",)),
            (("--items", "1,5"), ("invalid --items",)), (("--items", "1,4c", "--qsigma-bits", "7"), ("8..22",)),
            (("--items", "1,4c", "--n", "2048", "--h", "3000"), ("--h 3000",)), (("--kappa", "0.5"), ("--kappa",)),
            (("--cells", "1:-100", "--kappa", "2"), ("--msg-bits >= 2",)), (("--n", "1024"), ("invalid --n",)),
            (("--margin", "-1"), ("--margin",)))
    bad = [" ".join(args) for args, words in errs if not refused(lp(*args), *words)]
    expect(not bad, f"lutpresets refuses {len(errs)} invalid inputs (InputError, exit 2): --cells syntax, message bits, "
                    "claim, duplicates; --s2 not a candidate; --acc-q not prime / not listed / not a candidate's s2; "
                    "--qbits count, range, Q' <= q; two cost sets; --h / --qsigma-bits without 4c; --items without 1; "
                    "--qsigma-bits range; --h > n; --kappa < 1 or with NAND only; --n; --margin < 0"
           + (f" (not refused as expected: {bad})" if bad else ""))
    tk = ("twokey", "--n", "2048")
    sc = ("schedule", "--n", "2048", "--target", "-100")
    errs = (((*tk, "--p2-k0-derived", "--schedule", "2/A4,3/A4,3/A4"), ("P2_DERIVE_K0",)),
            ((*tk, "--schedule", "2/A4,3/A4,2/A4,2/A4,2/A4"), ("no P2 row has l_pos + 1 = 11 bits", "8, 9")),
            ((*tk, "--schedule", "2/A4,4/A4,2/A4"), ("P2_SCHEDULE=", "k must be 1, 2 or 3")),
            ((*tk, "--acc-drop-bits", "3"), ("no set's accumulator gadget", "VAR8 7")),
            ((*tk, "--acc-drop-bits", "21"), ("1..20",)),
            ((*sc, "--acc", "64", "--msg-bits", "3", "--acc-q", "64=209651713", "--Q", "209651713"), ("both set Q",)),
            ((*sc, "--acc-q", "64=209651713"), ("not for this configuration's s2 = 8",)),
            ((*sc, "--acc", "64", "--msg-bits", "3", "--acc-q", "64=209651712"), ("not a prime",)),
            ((*sc, "--qsigma-bits", "15"), ("needs --two-key",)),
            ((*sc, "--two-key", "--qsigma-bits", "15", "--sigma-floor", "2"), ("not with --sigma-floor",)),
            ((*sc, "--two-key", "--qsigma-bits", "23"), ("8..22",)))
    bad = [" ".join(args) for args, words in errs if not refused(lambda x=args: run_cmd(*x), *words)]
    expect(not bad, f"twokey --schedule / --acc-drop-bits and schedule --acc-q / --qsigma-bits refuse {len(errs)} "
                    "invalid inputs (InputError, exit 2): K_0 derived with approximate / 3-bit layers, no row with the "
                    "schedule's bit sum, a malformed schedule, no set with the dropped width, ACC_DROP_BITS range; --acc-q "
                    "with --Q, for another s2, not prime; the floor without --two-key, with --sigma-floor, out of 8..22"
           + (f" (not refused as expected: {bad})" if bad else ""))
    # item 11: the C++ BITID of the three bitid.sh rows of R4-4 part two against eval with the same flags (the counterpart
    # of C++ two_key.log2_pfail_sigma1 is eval's p_fail at sigma_e = 1, in sums of kappa outputs for a LUT)
    for row, (config, flags, c) in R4_4B_CPP_CHECKS.items():
        try:
            a = build_parser().parse_args(["eval", "--param-h", str(_param_h_path), "--config", config, *flags])
            p = params_from_args(a)
            r = noise(p, "p2", odd_ksaut=a.p2_odd_ksaut, k0_derived=a.p2_k0_derived)
            f = replace(r, V_2k=two_key_variance(p.n, p.q, 1.0))
            got = dict(sigma=r.sigma, sigma_e=p.tk_sigma,
                       log2_pfail_sigma1=f.log2_pfail_lut(eval_kappa(a, p)) if p.msg_bits > 1 else f.log2_pfail,
                       E_layers=r.E_layers, E_dropped=r.E_dropped,
                       sigma_min=two_key_sigma_floor(p.q, eval_qsigma_bits(a)))
            worst, detail = max(abs(got[k] - v) / abs(v) for k, v in c.items()), ""
        except (OSError, ValueError, KeyError, IndexError, SystemExit) as e:   # SystemExit: argparse refused a flag
            worst, detail = math.inf, f" ({e!r})"
        expect(worst < 1e-9, f"R4-4 part two bitid row {row}: eval --config {config} {' '.join(flags)} gives the C++ BITID "
                             + ", ".join(c) + f" (max rel. diff {worst:.1e}, < 1e-9)" + detail)


# R4-1 C++ cross-check values: BITID lines (%.17g) of the three preset reports (main.cpp print_parameter_report;
# the model does not depend on the keys), and the design's two-decimal sigma_e at 2^-120 (design_ks 3.2, 8.3).  R4 final
# (V5, the switch's rounding variance n W/12): sigma_e and log2_pfail_sigma1 are the post-V5 C++ values (bitid.sh
# record of 80a9692); the design printed 7.15 / 16.96 at 2^-120 before V5, the model now gives 7.14 / 16.95
# (n = 8192's 46.25 holds)
R4_CPP_CHECKS = {
    2048: dict(sigma=4496.4226259434117, sigma_e=4.9663952298099039, log2_pfail_sigma1=-123.85495618871553,
               E_ms1=0.54389563624075343, E_ms2=85.333333333333329, E_ks_gadget=213966.36472695065,
               E_ks_drop=35643.656658597276, ksk_bytes=25165824, printed=("4496.4", "4.97", "7.14")),
    4096: dict(sigma=8736.2248644618194, sigma_e=15.401967016896471, log2_pfail_sigma1=-132.39902830847493,
               E_ms1=0.54576068885614704, E_ms2=170.66666666666666, E_ks_gadget=4578172.4806241859,
               E_ks_drop=2289016.3850757321, ksk_bytes=33554432, printed=("8736.2", "15.40", "16.95")),
    8192: dict(sigma=25644.776607000458, sigma_e=43.816684726702022, log2_pfail_sigma1=-142.99110635474469,
               E_ms1=5.0690117781944801, E_ms2=341.33333333333331, E_ks_gadget=85043905.509312883,
               E_ks_drop=21260327.563620836, ksk_bytes=67108864, printed=("25644.8", "43.82", "46.25")),
}


def raised_preset(n: int) -> Params:
    """The R4-1 preset of docs/IMPROVEMENTS.md (one key until sigma_e is set): VAR8, P2 L4, 2-bit LUT,
    n=2048 KS_QBITS=26 with the gadget (64, 3, 8), n=4096/8192 KS_QBITS=27 with Param.h's default gadget."""
    b = S4_PRESETS[n]
    B, drop = (64, 8) if n == 2048 else raised_gadget(b)
    return replace(p1_params(n, 8.0), name=f"R4-1 preset n={n}", msg_bits=2, ks_qbits=b, Bq=B, drop_q=drop)


def selftest_raised(expect) -> None:
    """R4-1 checks of selftest: the Q' table of Param.h, the default gadget, the default model untouched,
    the raised model against the C++ reports, and the Param.h reader."""
    def rel(x, y):
        return abs(x - y) / abs(y)

    def raises(fn):
        try:
            fn()
        except ValueError:
            return True
        return False
    try:
        tab = ks_table()
    except (OSError, ValueError) as e:
        expect(False, f"R4-1: cannot read the Q' table of Param.h ({e}); give --param-h")
        return
    expect(sorted(tab.mod) == list(range(22, 31)), f"R4-1 table of {Path(tab.path).name}: b = 22..30 in "
                                                    + ", ".join(KS_TABLE_FUNCS))
    text = Path(tab.path).read_text()
    for b in sorted(tab.mod):
        Qk, B, drop = tab.mod[b], tab.base[b], tab.drop[b]
        expect(is_prime(Qk) and Qk % (1 << 14) == 1 and (Qk - 1).bit_length() == b
               and Qk == ntt_primes_below(1 << 14, 1 << b, 1)[0],
               f"b={b}: Q'={Qk:,} is prime, = 1 mod 2^14, bit_length(Q'-1) = b, the largest such prime below 2^b")
        cmake = [re.search(rf"{fn}\(int b\)[^}}]*case {b}: return ([0-9]+);", text) for fn in KS_TABLE_FUNCS]
        w = (b - 1) // 3
        expect([int(m.group(1)) if m else None for m in cmake] == [Qk, B, drop] and (B, drop) == (1 << w, b - 2 * w)
               and gadget_len(Qk, B, drop) == 2,
               f"b={b}: case lines read as by CMake (param_h_case) = ({Qk}, {B}, {drop}); default gadget "
               f"w'=floor((b-1)/3)={w}, drop'=b-2w'={drop}, l'=2")
    same = True             # ks_qbits = 0: the default model is the paper's arithmetic, v_F is not used
    for n in NS_ALL:
        for k in (1, 2, 3):
            for sig in (0.0, 40.0):
                p = replace(paper_params(n), msg_bits=k, tk_sigma=sig)
                for model, kw in (("paper", {}), ("corrected", {}), ("p2", {"odd_ksaut": True})):
                    r = noise(p, model, **kw)
                    fv = 4 * p.p_msg * p.p_msg * p.v
                    same &= (r == noise(replace(p, v_F=0.37), model, **kw) and p.ks_mod == p.q
                             and (r.q_ks, r.ks_scale, r.E_ms1, r.E_ms2) == (0, 0.0, 0.0, 0.0) and r.E_ms == 1 + p.N * fv
                             and (r.E_ks_gadget, r.E_ks_round) == E_ks_terms(p.n, p.N, gadget_len(p.q, p.Bq, p.drop_q),
                                                                           p.Bq, p.drop_q, p.sigma2, p.v, p.p_msg))
    expect(same, "ks_qbits = 0: E_ms = 1 + N fv, E_ks at q, no raised term, v_F unused (paper/corrected/P2, p = 2/4/8)")
    rep = Report()
    for part in (_tables_baseline, _tables_p0c, _tables_p1, _tables_p2, _tables_remarks, _tables_cost, _tables_misc):
        part(rep)
    bad = [c["item"] for c in rep.checks if c["status"] == "MISMATCH"]
    expect(not bad, f"tables: {len(rep.checks)} checks, no MISMATCH with the R4-1 model in place" + (f" ({bad})" if bad else ""))
    for n, c in R4_CPP_CHECKS.items():
        p = raised_preset(n)
        kw = {"odd_ksaut": True}               # the C++ P2 model counts E_ksaut for an odd last layer
        r = noise(p, "p2", **kw)
        s122, s120 = (two_key_sigma_for(p, "p2", t, True, **kw) for t in (-122.0, -120.0))
        lp1 = noise(replace(p, tk_sigma=1.0), "p2", **kw).log2_pfail_lut(1.0)
        got = dict(sigma=r.sigma, sigma_e=s122, log2_pfail_sigma1=lp1, E_ms1=r.E_ms1, E_ms2=r.E_ms2,
                   E_ks_gadget=r.E_ks_gadget, E_ks_drop=r.E_ks_round)
        worst = max(rel(got[k], c[k]) for k in got)
        expect(worst < 1e-9 and ksk_bytes(p) == c["ksk_bytes"],
               f"n={n} preset (KS_QBITS={p.ks_qbits}, ({p.Bq},{p.l_q},{p.drop_q})): sigma, sigma_e at 2^-122, p_fail at "
               f"sigma_e=1, E_ms1/2, E_ks terms == C++ BITID (max rel. diff {worst:.1e}), KSK {c['ksk_bytes']:,} B")
        expect((f"{r.sigma:.1f}", f"{s122:.2f}", f"{s120:.2f}") == c["printed"],
               f"n={n} preset: sigma {c['printed'][0]}, sigma_e {c['printed'][1]} at 2^-122 and {c['printed'][2]} at 2^-120")
    for n, defs, want in ((4096, ("ACC_PARAM_VAR8", "KS_QBITS_OVERRIDE=27"), raised_preset(4096)),
                          (2048, ("ACC_PARAM_VAR8", "KS_QBITS_OVERRIDE=26", "KS_BQ_OVERRIDE=64", "KS_DROP_OVERRIDE=8"),
                           raised_preset(2048))):
        ph = params_from_param_h(tab.path, f"CONFIG_AMORTIZED_{n}", defs)
        fields = ("n", "q", "h", "l_pos", "Q", "s2", "acc_widths", "aut_widths", "Bq", "drop_q", "N", "ks_qbits")
        expect(all(getattr(ph, f) == getattr(want, f) for f in fields),
               f"Param.h -D {' -D '.join(defs)}: ks_qbits={ph.ks_qbits}, gadget at Q' ({ph.Bq},{ph.drop_q})"
               + (" (default gadget injected)" if len(defs) == 2 else ""))
    expect(raises(lambda: replace(raised_preset(2048)).check())
           and raises(lambda: replace(raised_preset(2048), ks_qbits=21, tk_sigma=1.0).check())
           and raises(lambda: replace(raised_preset(8192), ks_qbits=22, tk_sigma=1.0).check())
           and not raises(lambda: replace(raised_preset(8192), tk_sigma=1.0).check()),
           "check(): the raised key switch needs two keys, a b of the table and q < Q' (n=8192, b=22 refused)")


# R4-2b C++ cross-check values: BITID size.bsk_bytes of four configurations of the S3a bitid.sh golden (6acfae1,
# FIXED_SEED=7; the parameter-derived 8-byte size, the same under every back end: spec C4), and the size of the same
# BSK as the kernels store it (32-bit panels, the odd layer's p2_last as 8-byte rows: spec A5)
BSK_CPP_CHECKS = {   # bitid.sh configuration: (n, accumulator widths (None: VAR8's), K_0 derived, bytes, panel bytes)
    "2048_parity": (2048, (5, 5, 5, 5, 5), False, 50_872_320, 25_436_160),
    "8192_parity": (8192, None, False, 29_818_880, 15_335_424),
    "2048_var8_p2_k0": (2048, None, True, 34_668_544, 17_334_272),
    "8192_var8_p2_k0": (8192, None, True, 25_559_040, 13_205_504),
}


def parity_point(n: int) -> Params:
    """docs/COMPARISON.md's 2-bit parity configurations (bitid.sh's <n>_parity rows): VAR8, P2, p = 4;
    n=2048 L5 + KS(4,8,4), n=4096 L5 + KS(8,5,6), n=8192 L4 + KS(8,6,5)."""
    widths, (B, drop) = {2048: ((5,) * 5, (4, 4)), 4096: ((5,) * 5, SHORT_KS[4096]), 8192: (None, (8, 5))}[n]
    return replace(p1_params(n, 8.0, widths=widths), name=f"parity n={n}", Bq=B, drop_q=drop, msg_bits=2)


def selftest_kernels(expect) -> None:
    """R4-2b checks of selftest: the BSK with 32-bit panels against the C++ golden, the MAC plan's choices and
    its boundaries (spec B2), and the segment cost model against design_stacka 4.4."""
    def raises(fn):
        try:
            fn()
        except ValueError:          # InputError included
            return True
        return False

    def rel(x, y):
        return abs(x - y) / abs(y)
    # D1: BSK sizes
    for cfg, (n, widths, kd, want8, want4) in BSK_CPP_CHECKS.items():
        p = p1_params(n, 8.0, widths=widths)
        got8, got4 = bsk_bytes(p, "p2", kd), bsk_bytes(p, "p2", kd, word_bytes=4)
        expect(got8 == want8 and got4 == want4,
               f"{cfg}: BSK {got8:,} B (== C++ BITID size.bsk_bytes of the S3a golden) = {got8 / MIB:.2f} MiB, "
               f"as 32-bit panels {got4:,} B = {got4 / MIB:.3f} MiB")
    p2048, p8192 = parity_point(2048), parity_point(8192)
    s2048 = (bsk_bytes(p2048, "p2") / MIB, bsk_bytes(p2048, "p2", word_bytes=4) / MIB)
    s8192 = (bsk_bytes(p8192, "p2") / MIB, bsk_bytes(p8192, "p2", word_bytes=4) / MIB)
    expect((p2048.l_q, f"{s2048[0]:.2f}", f"{s2048[1]:.2f}") == (8, "48.52", "24.26"),
           "n=2048 parity point (L5 + KS(4,8,4)): BSK 48.52 -> 24.26 MiB with 32-bit panels")
    expect((p8192.l_q, f"{s8192[0]:.2f}", s8192[1], f"{s8192[1]:.2f}") == (6, "28.44", 14.625, "14.62"),
           "n=8192 parity point (L4 + KS(8,6,5)): BSK 28.44 -> 14.625 MiB with panels (p2_last stays 8-byte rows; "
           "printed 14.62 by %.2f in Python and C, 14.63 rounded half up), not the design's 14.22")
    same = all(bsk_bytes(p, s, kd, word_bytes=4) == bsk_bytes(p, s, kd) for p in (p2048, p8192)
               for s in ("legacy", "p0a") for kd in (False, True))
    expect(same and 2 * bsk_bytes(p2048, "p2", word_bytes=4) == bsk_bytes(p2048, "p2")
           and raises(lambda: bsk_bytes(p2048, "p2", word_bytes=2)) and raises(lambda: bsk_bytes(p2048, "p3")),
           "word_bytes: the P0-path keys (legacy, p0a) stay 8-byte rows; without an odd layer panels halve the P2 BSK; "
           "word_bytes 2 and an unknown scheme refused")
    # B2: the MAC plan (block set, forward mode) per layer type
    paper = replace(paper_params(2048), msg_bits=2)
    f3 = replace(p1_params(2048, 8.0), Q=108_986_369, acc_widths=(7, 7, 7, 6), aut_widths=(7, 7, 7, 6))
    u32e = replace(f3, Q=203_274_241, acc_widths=(7, 7, 7, 7), aut_widths=(7, 7, 7, 7))
    l7 = replace(paper, acc_widths=(3, 3, 3, 3, 3, 3, 2), aut_widths=(3, 3, 3, 3, 3, 3, 2))
    cases = (("n=2048 parity point (VAR8 L5)", p2048, "ifma", False, dict(first=("IFMA52", "TWO_Q"),
                                                                           middle=("IFMA52", "TWO_Q"))),
             ("n=8192 parity point (VAR8 L4, odd layer)", p8192, "ifma", False,
              {t: ("IFMA52", "TWO_Q") for t in LAYER_TYPES}),
             ("VAR8, K_0 derived", p2048, "ifma", True, dict(middle=("IFMA52", "TWO_Q"))),
             ("paper Q (L5)", paper, "ifma", False, dict(first=("IFMA52", "RAW"), middle=("IFMA52", "RAW"))),
             ("L7 row (paper Q, 3,3,3,3,3,3,2)", l7, "ifma", False, dict(middle=("IFMA52", "RAW"))),
             ("F3 (Q = 108,986,369, 7,7,7,6)", f3, "ifma", False, dict(first=("U32", "RAW"), middle=("U32", "RAW"),
                                                                       odd=("U32", "RAW"))),
             ("F3, K_0 derived (RAW: output >= 2^62)", f3, "ifma", True, dict(middle=("U32", "TWO_Q"))),
             ("U32 edge (Q = 203,274,241, 7,7,7,7; RAW scatter >= 2^63)", u32e, "ifma", False,
              dict(first=("U32", "RAW"), middle=("U32", "TWO_Q"))),
             ("VAR8 under avx512 (U32 + DoubleMullo)", p2048, "avx512", False, dict(middle=("U32", "RAW"))),
             ("Q = 300,000,001 under avx512 (21 Q >= 2^32: HEXL's NTT, RAW = its factor 4; scatter 52 Q^2 >= 2^62)",
              replace(u32e, Q=300_000_001), "avx512", False, dict(first=("U32", "RAW"), middle=("U32", "CANON"))),
             ("hexl", p2048, "hexl", False, {t: ("HELPER", "CANON") for t in LAYER_TYPES}))
    for label, p, be, kd, want in cases:
        got = mac_plan(p, be, k0_derived=kd)
        expect(all(got[t] == w for t, w in want.items()),
               f"MAC plan, {label}, {be}: " + ", ".join(f"{t} {got[t][0]} {got[t][1]}" for t in want))
    # B2 boundaries: IFMA52 RAW below 2^23.8 (21 Q^2 < 2^52), TWO_Q below 2^25.5 (2 Q^2 < 2^52), CANON below 2^26;
    # U32 operands A Q <= 2^32 (RAW up to 204,522,252)
    edges = []
    for A, here, nxt in ((21, "RAW", "TWO_Q"), (2, "TWO_Q", "CANON"), (1, "CANON", None)):
        Qb = math.isqrt(((1 << 52) - 1) // A)
        at, above = mac_plan(replace(p2048, Q=Qb))["middle"], mac_plan(replace(p2048, Q=Qb + 1))["middle"]
        edges.append(A * Qb * Qb < 1 << 52 <= A * (Qb + 1) ** 2 and at == ("IFMA52", here)
                     and (above[0] == "U32" if nxt is None else above == ("IFMA52", nxt)))
    Qu = (1 << 32) // 21
    edges.append(block_bounds_ok("U32", Qu, "single", 2, 21) and not block_bounds_ok("U32", Qu + 1, "single", 2, 21))
    q21, q2 = math.isqrt(((1 << 52) - 1) // 21), math.isqrt(((1 << 52) - 1) // 2)
    expect(all(edges), f"MAC plan boundaries: IFMA52 RAW up to Q = {q21:,} (2^23.8), TWO_Q up to {q2:,} (2^25.5), "
                       f"CANON up to 2^26 - 1, then U32; U32 RAW operands up to Q = {Qu:,}")
    # D2: the segment cost model
    R1, lq0 = _ROUND1_VM, {2048: (88.457, 7), 4096: (89.565, 8), 8192: (102.014, 4)}
    r1 = dict(name="round-1", backend="hexl", label="round 1 [M-prev] (the hexl-vm preset until R4-2b)", **R1)

    def stacka(p):   # design_stacka 4.4 written out (its prototype's layer_cost, aut_cost, msg_cost), round-1 units
        a, b = p.layers
        one = p.L_Q * R1["c_tr"] + R1["c_dec"] + R1["c_move"] + 4 * p.L_Q * R1["c_mac"]
        tail = p.L_Q * R1["c_tr"] + R1["c_dec"] + R1["c_move1"] + p.L_Q * R1["c_mac1"]
        aut = p.h * 2 ** (p.l_pos - 1) / p.n * (p.L_aut * R1["c_tr"] + R1["c_dec"] + R1["c_move"]
                                                + p.L_aut * R1["c_mac1"]) if b else 0.0
        return p.h * (a * one + 4 * R1["c_mono"] + b * tail) + aut + lq0[p.n][0] + (p.l_q - lq0[p.n][1]) * R1["c_ks"][p.n]
    pts = [p1_params(n, 8.0, L=L) for n in NS_DOC for L in (4, 5)] + [parity_point(n) for n in NS_DOC]
    try:
        pts += [raised_preset(n) for n in NS_DOC]
    except (OSError, ValueError):
        pass                        # Param.h unreadable: selftest_raised reports it
    worst = max(rel(cost_segments(p, "p2", r1)["total"], stacka(p)) for p in pts)
    expect(worst < 1e-12, f"cost_segments(round-1 units) == design_stacka 4.4's formula at {len(pts)} points (VAR8 "
                          f"L4/L5, the parity points and the raised presets; max rel. diff {worst:.1e})")
    t = cost_segments(p1_params(2048, 8.0), "p2", r1)["total"]
    expect(abs(t - 2761.6) < 0.5, f"the round-1 units reproduce the round-1 profile of n=2048 P2-VAR8 L4: {t:.1f} us "
                                  "per message (measured 2761.6 [M-prev]; c_fixed was derived from it)")
    ok = True
    for p in (p2048, p8192, p1_params(4096, 8.0)):
        for kd in (False, True):
            s, a, b = cost_segments(p, "p2", r1, k0_derived=kd), *p.layers
            w = p.h * 2 ** (p.l_pos - 1) / p.n if b else 0.0
            ok &= (rel(s["transforms"], (transforms_per_msg(p, "p2") + w * p.L_aut) * R1["c_tr"]) < 1e-12
                   and rel(s["MAC"], (macs_per_msg(p, "p2", kd) - b * p.h * p.L_Q) * R1["c_mac"] + 4 * p.h * R1["c_mono"]
                           + (b * p.h * p.L_Q + w * p.L_aut) * R1["c_mac1"]) < 1e-12
                   and rel(s["total"], sum(s[x] for x in COST_SEGMENTS)) < 1e-12)
    expect(ok, "segments: transforms = (transforms_per_msg + ksk_aut steps) c_tr, MAC = (macs_per_msg's products) c_mac "
               "+ 4 h c_mono (+ single-key products c_mac1), total = their sum (K_0 stored and derived)")
    worst = 0.0
    for x, want in _R4_2B_PROFILE.items():
        s = cost_segments(p2048, "p2", x)
        got = dict(transforms=s["transforms"], MAC=s["MAC"], decomposition=s["decomposition"], move=s["move"],
                   outside=s["fixed"] + s["external KS"])
        worst = max([worst] + [rel(got[k], v) for k, v in want.items()])
    expect(worst < 2e-3, f"hexl-vm and kernels-vm reproduce the R4-2b timing's profile of the n=2048 parity row "
                         f"(transforms, MAC, decomposition, moves, outside the layers; max rel. diff {worst:.1e})")
    ratios = []
    ftr = UNIT_COSTS["kernels-vm"]["c_tr"]["TWO_Q"] / UNIT_COSTS["hexl-vm"]["c_tr"]
    for p in (p2048, p8192):
        h, k = cost_segments(p, "p2", "hexl-vm"), cost_segments(p, "p2", "kernels-vm")
        ratios.append((rel(k["transforms"], ftr * h["transforms"]) < 1e-12, k["total"] / h["total"]))
    expect(all(r[0] and r[1] < 1 for r in ratios),
           f"kernels-vm at the parity points: IFMA52 TWO_Q, transforms x{ftr:.3f}, total x{ratios[0][1]:.3f} "
           f"(n=2048) / x{ratios[1][1]:.3f} (n=8192) of hexl-vm [M at n=2048; Mod elsewhere]")
    same = all(cost_segments(p2048, "p2", unit_cost_set(json.loads(json.dumps(UNIT_COSTS[x]))))
               == cost_segments(p2048, "p2", x) for x in UNIT_COSTS)
    kv = UNIT_COSTS["kernels-vm"]
    base = unit_cost_set({"name": "t", "base": "kernels-vm", "c_mac": {"IFMA52": 0.1}, "c_fixed": {"2048": 50.0}})
    expect(same and base["backend"] == "ifma" and base["c_dec"] == kv["c_dec"]
           and base["c_mac"] == dict(kv["c_mac"], IFMA52=0.1) and base["c_fixed"] == {**kv["c_fixed"], 2048: 50.0}
           and rel(cost_segments(p2048, "p2", base)["MAC"], p2048.h * (16 * 5 * 0.1 + 4 * _unit(base, "c_mono", "IFMA52")))
           < 1e-12,
           "unit-cost sets: every preset through JSON (keys per n as strings) gives the same costs; \"base\" supplies "
           "the keys, variants and n an object leaves out")
    refused = [lambda: cost_segments(p2048, "p0a"), lambda: cost_segments(replace(p2048, N=2048), "p2"),
               lambda: cost_segments(paper_params(1024), "p2"),
               lambda: unit_cost_set({"c_tr": 1.0}), lambda: unit_cost_set(dict(UNIT_COSTS["hexl-vm"], c_tx=1.0)),
               lambda: unit_cost_set(dict(UNIT_COSTS["hexl-vm"], backend="avx2")),
               lambda: unit_cost_set(dict(UNIT_COSTS["hexl-vm"], c_dec={"CANON": 1.0})),
               lambda: unit_cost_set(dict(UNIT_COSTS["hexl-vm"], c_tr={"LAZY": 1.0})),
               lambda: unit_cost_set(dict(UNIT_COSTS["hexl-vm"], c_mac=-1.0)),
               lambda: unit_cost_set(dict(UNIT_COSTS["hexl-vm"], c_ks={"x": 1.0})),
               lambda: cost_segments(f3, "p2", dict(UNIT_COSTS["kernels-vm"], c_mac={"IFMA52": 0.07}))]
    expect(all(raises(f) for f in refused),
           "refused: a scheme other than p2, N != 1024, n without c_fixed, missing, unknown and invalid keys or "
           "variants, a back end not known, a variant the plan needs (U32 at Q >= 2^26) missing")


# R4-3: a frozen copy of the design-era unit costs (design_stacka 4.4 'hexl-vm', its prototype's values, which the
# R4-2b preset hexl-vm started from), so that the cost checks below do not move when the presets are refreshed
# (S3b's and S4b's timing rewrite UNIT_COSTS); and the same values x the R4-2b kernels-vm factors as an ifma set.
SELFTEST_DESIGN_COSTS = dict(
    name="design-era hexl-vm", backend="hexl", label="frozen copy of design_stacka 4.4's hexl-vm (selftest)",
    c_tr=8.317 / 4, c_mac=0.2988, c_dec=0.822, c_move=0.309, c_mono=0.2988, c_mac1=0.40, c_move1=1.25,
    c_fixed={2048: 88.457 - 7 * 2.0, 4096: 89.565 - 8 * 2.0, 8192: 102.014 - 4 * 3.5},
    c_ks={2048: 2.0, 4096: 2.0, 8192: 3.5})
SELFTEST_DESIGN_KERNELS = dict(
    SELFTEST_DESIGN_COSTS, name="design-era kernels-vm", backend="ifma",
    label="frozen: the design-era values x the R4-2b kernels-vm factors (selftest)",
    c_tr={m: 8.317 / 4 * f for m, f in (("RAW", 0.91), ("TWO_Q", 0.95), ("CANON", 0.97))},
    c_mac={x: 0.2988 * f for x, f in (("IFMA52", 0.235), ("U32", 0.305), ("HELPER", 1.0))},
    c_mono={x: 0.2988 * f for x, f in (("IFMA52", 0.45), ("U32", 0.51), ("HELPER", 1.0))},
    c_mac1={x: 0.40 * f for x, f in (("IFMA52", 0.45), ("U32", 0.51), ("HELPER", 1.0))}, c_move=0.309 * 0.9)

# design_stacka 4.6 (hexl, KS at q, KSK <= today's): (n, msg_bits, target) -> (schedule, KS (B, l, drop), ratio)
STACKA_4_6 = {
    (2048, 2, -100.0): ("2/A5,3/A4,3/A5", (4, 8, 4), "0.781"), (2048, 2, -120.0): ("2/A5,3/A5,3/A5", (4, 8, 4), "0.842"),
    (2048, 1, -64.0): ("2/A4,3/A4,3/A4", (4, 7, 6), "0.823"),
    (4096, 2, -100.0): ("2/A4,3/A4,3/A4,2/A4", (4, 8, 5), "0.842"),
    (4096, 2, -120.0): ("2/A5,3/A5,3/A5,2/A5", (8, 5, 6), "0.861"),
    (4096, 1, -64.0): ("2/A4,3/A4,3/A4,2/A4", (8, 5, 6), "0.842"),
    (8192, 2, -100.0): ("2/A5,3/A4,3/A4,3/A4", (16, 4, 7), "0.801"),
    (8192, 2, -120.0): ("2/A4,3/A4,3/A4,3/A4", (8, 6, 5), "0.765"),
    (8192, 1, -64.0): ("2/A3,3/A4,3/A4,3/A4", (16, 4, 7), "0.728")}
# plan 7.1 (two keys, KS_QBITS, claim -120, margin 2) and spec S4 3.K's anchors: n -> (KS_QBITS, schedule,
# (B', l', drop'), ratio to today's parity row, log2 p_fail at sigma_e = 1, sigma_e max at 2^-122, transforms,
# MACs, EncV, rows, BSK bytes).  R4 final (V5): p_fail at sigma_e = 1 and sigma_e max count the switch's rounding
# (n W/12); before V5 they were -128.0815 / -135.7380 / -142.4214 and 8.7158 / 17.4705 / 43.3064
STACKA_PRESETS = {
    2048: (26, "2/A4,3/A4,3/A4", (64, 3, 8), "0.673", -128.0744, 8.7110, 552, 2944, 36, 108, 40_697_856),
    4096: (27, "2/A4,3/A4,3/A4,2/A4", (256, 2, 11), "0.689", -135.7338, 17.4681, 512, 2432, 43, 129, 33_816_576),
    8192: (27, "2/A4,3/A4,3/A4,3/A4", (256, 2, 11), "0.759", -142.4203, 43.3055, 416, 2288, 51, 153, 32_587_776)}
# spec S4 4: test_schedules(l_pos) by l_pos + 1: (a) Stack A, (b) K = 8 layers, (c) exact, new shift / tail, (d) E5
TEST_SCHEDULES = {7: ("2/A4,3/A4,2/A4", "2,3,2", "2,2,2,1", "2/E5,2,2,1"),
                  8: ("2/A5,3/A4,3/A5", "2,3,3/A4", "2,3,2,1", "2/E5,2,2,2"),
                  9: ("2/A4,3/A4,2/A4,2/A4", "2,3,3,1", "2,3,2,2", "2/E5,2,2,2,1"),
                  10: ("2/A4,3/A4,3/A4,2/A4", "2,3,3,2", "2,3,2,2,1", "2/E5,2,2,2,2"),
                  11: ("2/A4,3/A4,3/A4,3/A4", "2,3,3,3", "2,3,3,2,1", "2/E5,2,2,2,2,1")}


def selftest_stacka(expect) -> None:
    """R4-3 (Stack A) checks of selftest (spec S4 3.K): today's layout through the schedule path, the per-layer terms
    and anchors, the presets, the statistical runs' models, EncV, the parser, the MAC plan per layer, costs, the
    engine against design_stacka 4.6 and plan 7.1 (frozen design-era costs) and its ranking rule."""
    def rel(x, y):
        return abs(x - y) / abs(y)

    def raises(fn, *words):
        try:
            fn()
        except ValueError as e:              # InputError included
            return all(w in str(e) for w in words)
        return False
    Q8, A8 = 25_417_729, (7, 6, 6, 6)

    def sched(p, spec, drop=0):
        return replace(p, schedule=parse_schedule(spec, p.Q, p.l_pos, p.acc_widths, drop), acc_drop=drop)

    def s4a_rule(fn):
        """fn() under S4a's rule (STACKA_BLOCKS False: "current" runs no K = 8 / approximate blocks), flag restored."""
        global STACKA_BLOCKS
        old, STACKA_BLOCKS = STACKA_BLOCKS, False
        try:
            return fn()
        finally:
            STACKA_BLOCKS = old
    # 1. today's layout through the schedule path == today's functions (12 named configurations x K_0 stored / derived)
    ok, worst, cnt = True, 0.0, 0
    for n in NS_DOC:
        for mb, L, ks in ((1, 4, None), (2, 4, None), (2, 5, (4, 4)), (2, 5, (8, 6))):
            p = replace(p1_params(n, 8.0, L=L, aut_widths=A8), msg_bits=mb)
            if ks:
                p = replace(p, Bq=ks[0], drop_q=ks[1])
            ps = replace(p, schedule=today_schedule(p))
            for kd in (False, True):
                r0, r1 = noise(p, "p2", odd_ksaut=True, k0_derived=kd), noise(ps, "p2", k0_derived=kd)
                f = (lambda r: r.log2_pfail_lut(1.0)) if mb > 1 else (lambda r: r.log2_pfail)
                worst = max(worst, abs(f(r1) - f(r0)), rel(r1.bracket, r0.bracket))
                ok &= (macs_per_msg(ps, "p2", kd) == macs_per_msg(p, "p2", kd) + 4 * p.h
                       and mac_wrap_extra(ps) == p.h * 2 * p.L_Q / p.n
                       and transforms_per_msg(ps, "p2") == transforms_per_msg(p, "p2")
                       and encv_per_coeff(ps, "p2", kd) == encv_per_coeff(p, "p2", kd)
                       and all(bsk_bytes(ps, "p2", kd, wb) == bsk_bytes(p, "p2", kd, wb) for wb in (8, 4))
                       and rows_per_coeff(ps, kd) == encv_per_coeff(p, "p2", kd) * p.L_Q
                       and cost_terms(ps, "p2") == cost_terms(p, "p2", odd_ksaut=True)
                       and all(cost_segments(ps, "p2", C, k0_derived=kd) == cost_segments(p, "p2", C, k0_derived=kd)
                               for C in (SELFTEST_DESIGN_COSTS, SELFTEST_DESIGN_KERNELS))
                       and r1.n_ep == 0 and r1.n_aut == (p.bits % 2))
                cnt += 1
    expect(ok and worst < 1e-9,
           f"today's layout as a schedule ({cnt} cases: n=2048/4096/8192 x NAND L4, 2-bit L4, L5 KS(4,.,4), L5 KS(8,.,6) "
           f"x K_0 stored/derived): log2 p_fail == noise(p2, odd_ksaut=True) (max diff {worst:.1e}: E_ksaut once with a "
           "tail, the C++ rule), MACs == macs_per_msg + 4h (+ wrap extras h 2 L_Q/n), transforms, EncV, BSK (8 B and "
           "panels), cost_terms and cost_segments exactly")
    # 2. per-layer terms (n=2048, s2 = 8, p = 4) and the n=2048 2^-100 point
    p2048 = replace(p1_params(2048, 8.0), msg_bits=2, Bq=4, drop_q=4)
    pt = sched(p2048, "2/A5,3/A4,3/A5")
    t = layer_terms(pt)
    want = ((11_206_656.0, 2_801_749.5), (67_141_632.0, 44_746_069.5), (22_413_312.0, 2_801_749.5))
    expect([(x["digit"], x["dropped"]) for x in t] == list(want)
           and [f"{x['digit']:.3e}/{x['dropped']:.3e}" for x in t]
           == ["1.121e+07/2.802e+06", "6.714e+07/4.475e+07", "2.241e+07/2.802e+06"],
           "per-layer terms at n=2048, s2 = 8, p = 4: 2/A5 1.121e7 / 2.802e6, 3/A4 6.714e7 / 4.475e7, 3/A5 2.241e7 / "
           "2.802e6 (design_stacka 4.1)")
    r = noise(pt, "p2")
    expect(abs(r.log2_pfail_lut(1.0) + 110.0832) < 5e-5 and f"{r.sigma:.2f}" == "4790.30"
           and transforms_per_msg(pt, "p2") == 644 and macs_per_msg(pt, "p2") == 3496
           and f"{mac_wrap_extra(pt):.4f}" == "0.1797" and encv_per_coeff(pt, "p2") == 36 and rows_per_coeff(pt) == 129
           and bsk_bytes(pt, "p2") == 48_611_328 and ksk_bytes(pt) == 64 * MIB
           and f"{r.E_layers:.3g}/{r.E_dropped:.3g}" == "6.95e+09/2.32e+09",
           f"n=2048 2/A5,3/A4,3/A5 + KS(4,8,4), 2-bit: 2^{r.log2_pfail_lut(1.0):.4f}, sigma {r.sigma:.2f}, 644 / 3,496 "
           "(+0.1797) per message, 36 EncV / 129 rows, BSK 48,611,328 B, KSK 64 MiB, E_layers 6.95e9 (dropped 2.32e9)")
    # 3. the final presets (plan 7.1) and the statistical runs (spec S4 5)
    ok = True
    for n, (b, spec, (B, l, d), _, lp1, sig, tr, mac, encv, rows, bsk) in STACKA_PRESETS.items():
        pp = sched(replace(p1_params(n, 8.0), msg_bits=2, ks_qbits=b, Bq=B, drop_q=d, tk_sigma=1.0), spec)
        got = noise(pp, "p2").log2_pfail_lut(1.0)
        s122 = two_key_sigma_for(replace(pp, tk_sigma=0.0), "p2", -122.0, True)
        ok &= (pp.l_q == l and abs(got - lp1) < 5e-5 and abs(s122 - sig) < 5e-5 and transforms_per_msg(pp, "p2") == tr
               and macs_per_msg(pp, "p2") == mac and encv_per_coeff(pp, "p2") == encv and rows_per_coeff(pp) == rows
               and bsk_bytes(pp, "p2") == bsk and bsk_bytes(pp, "p2", word_bytes=4, blocks="all") == bsk // 2)
    expect(ok, "final presets (two keys, KS_QBITS 26 (64,3,8) / 27 / 27): 2^-128.0744 / -135.7338 / -142.4203 at "
               "sigma_e = 1, sigma_e max 8.7110 / 17.4681 / 43.3055 at 2^-122, 552 / 2,944, 512 / 2,432, 416 / 2,288, "
               "EncV / rows 36 / 108, 43 / 129, 51 / 153, BSK 40,697,856 / 33,816,576 / 32,587,776 B (panels: half)")
    runs = ((4096, 2, "2/A4,3/A4,3/A4,2/A4", 0, (4, 5), -107.1483, 5e-5), (8192, 2, "2,3,3,3", 7, (8, 5), -135.6168, 5e-5),
            (2048, 1, "2/A4,3/A4,3/A4", 0, (4, 6), -98.4957, 5e-5), (4096, 2, "", 7, (4, 5), -105.0822, 5e-5),
            (2048, 1, "2,3,3", 0, (4, 6), -68.64, 5e-3))
    got = []
    for n, mb, spec, drop, (B, d), want, tol in runs:
        pr = sched(replace(p1_params(n, 8.0), msg_bits=mb, Bq=B, drop_q=d), spec, drop)
        r = noise(pr, "p2")
        got.append(r.log2_pfail_lut(1.0) if mb > 1 else r.log2_pfail)
    expect(all(abs(g - w[5]) < w[6] for g, w in zip(got, runs)),
           "statistical runs' models (spec S4 5): n=4096 2/A4,3/A4,3/A4,2/A4 + KS(4,8,5) 2^-107.1483; n=8192 2,3,3,3 + "
           "ACC_DROP_BITS=7 + KS(8,6,5) -135.6168; n=2048 NAND 2/A4,3/A4,3/A4 + KS(4,7,6) -98.4957; n=4096 "
           "ACC_DROP_BITS=7 (today's layout) + KS(4,8,5) -105.0822; bitid's 2048_stacka_exact (NAND 2,3,3) -68.64 "
           f"(got {', '.join(f'{g:.4f}' for g in got)})")
    # 4. EncV, the parser, test_schedules
    L4 = LayerSpec(3, (6, 6, 6), 7)
    expect(layer_encv(L4, False) == 15 and layer_encv(LayerSpec(2, A8), True) == 6
           and layer_encv(LayerSpec(2, A8), False) == 7 and layer_encv(LayerSpec(2, A8), True, True) == 5
           and layer_encv(LayerSpec(2, A8), False, True) == 6 and layer_encv(LayerSpec(1, A8), False) == 1
           and layer_macs(L4, False) == 24 and layer_macs(LayerSpec(2, (5,) * 4, 5), True) == 20,
           "EncV per layer: 3-bit middle 15 (8 one-hot + 7 merged), 2-bit first 6 / middle 7 (5 / 6 with K_0 "
           "derived), tail 1; MACs per source: K R (+ K monomials in layer 0)")
    p8 = p1_params(2048, 8.0)
    bad = (("2,3,2", "the bits sum to 7, l_pos + 1 = 8"), ("2,1,3,2", "layer 1: a 1-bit layer must be last"),
           ("3,3,2", "layer 0: a 3-bit first layer is not supported (k_0 = 2"), ("1,3,2,2", "a 1-bit first layer"),
           ("2,4,2", "layer 1: '4': k must be 1, 2 or 3"), ("2,3/E16,3", "layer 1: E16: L must be in 2..15"),
           ("2,3/A1,3", "layer 1: A1: an approximate gadget needs L >= 2"), ("2,3/E1,3", "E1: L must be in 2..15"),
           ("2,,3,3", "layer 1: '' is not a layer"), ("2,3/X4,3", "'3/X4' is not a layer"),
           ("2,3/A04,3", "is not a layer"), ("2,3A4,3", "is not a layer"), ("2, 3,3", "' 3' is not a layer"),
           ("3/A1,3,2", "layer 0: A1:"), ("2,3/E16,1,2", "E16: L must be"))
    rej = [spec for spec, words in bad if not raises(lambda s=spec: parse_schedule(s, Q8, 7, A8), "P2_SCHEDULE='", words)]
    rej += [d for d, words in ((5, "the default gadget's lowest digit is 7 bits"),)
            if not raises(lambda dd=d: parse_schedule("2,3,3", Q8, 7, A8, dd), f"ACC_DROP_BITS={d}", words)]
    rej += ["one digit"] if not raises(lambda: parse_schedule("", Q8, 7, (25,), 25), "has one digit") else []
    rej += ["E15 at Q = 12289"] if not raises(lambda: parse_schedule("2,2/E15", 12_289, 3, (7, 7)),
                                              "layer 1: E15 at Q = 12289: balanced_widths: cannot split 14 bits") else []
    rej += [f"--acc-drop-bits {w}" for w in (0, 21, -1) if not raises(lambda ww=w: acc_drop_bits_arg(ww), "1..20")]
    rej += ["--acc-drop-bits 1 / 20 / unset"] if [acc_drop_bits_arg(w) for w in (1, 20, None)] != [1, 20, 0] else []
    expect(not rej, "parser rejections with the C++ messages (Schedule::parse): bit sum, 1-bit layer not last, 3-bit "
                    "and 1-bit first layer, k = 4, L > 15, A1, E1, empty layer, bad tags, spaces, ACC_DROP_BITS != the "
                    "lowest width, a one-digit default gadget, a tag that cannot split Q's bits; --acc-drop-bits in "
                    "CMake's 1..20" + (f" (not refused as expected: {rej})" if rej else ""))
    a4 = parse_schedule("2,3,3", Q8, 7, A8, 7)
    expect(parse_schedule("2/A5,3/A4,3/A5", Q8, 7, A8)
           == (LayerSpec(2, (5,) * 4, 5), LayerSpec(3, (6, 6, 6), 7), LayerSpec(3, (5,) * 4, 5))
           and a4 == (LayerSpec(2, (6, 6, 6), 7), LayerSpec(3, (6, 6, 6), 7), LayerSpec(3, (6, 6, 6), 7))
           and schedule_text(a4, Q8) == "2/A4,3/A4,3/A4" and parse_schedule("", Q8, 10, A8) == today_schedule(
               p1_params(8192, 8.0)) and [s.k for s in parse_schedule("", Q8, 10, A8)] == [2] * 5 + [1]
           and LayerSpec(2, (7, 6, 6, 6)).tag(Q8) == "2/E4" and LayerSpec(2, (6, 6, 6, 7)).tag(Q8) == "2/{6,6,6,7}"
           and LayerSpec(3, (6, 6, 6), 7).gadget_str() == "{~7|6,6,6}",
           "parser: E<L> / A<L> are balanced_widths(Q, L) (A drops the lowest digit), ACC_DROP_BITS=7 keeps 6,6,6 of "
           "7,6,6,6, an empty spec is today's layout (n=8192: 2,2,2,2,2,1), tags and gadget_str {~7|6,6,6}")
    ok = True
    for bits, row in TEST_SCHEDULES.items():
        for Q, ws in ((Q8, A8), (108_986_369, (7, 7, 7, 6)), (203_274_241, (7, 7, 7, 7)), (403_150_849, (8, 7, 7, 7))):
            for spec in row:
                s = parse_schedule(spec, Q, bits - 1, ws)
                ok &= sum(x.k for x in s) == bits and all(x.rows + 1 <= 16 for x in s)
    expect(ok, "spec S4 4's test_schedules(l_pos) (l_pos + 1 = 7..11, columns a-d) parse at Q = 25,417,729, "
               "108,986,369, 203,274,241 and 403,150,849")
    # 5. the MAC plan per layer: the C++ rule (p2_blocked_rule, blocked_step; since R4-3b blocks "current" == "all"),
    # S4a's rule behind the flag, the Stack A shapes at VAR8 and at the U32 moduli, and the K_0 refusal
    pq = replace(p8, msg_bits=2)
    tp, tpd = mac_plan(pq, "ifma"), mac_plan(pq, "ifma", k0_derived=True)
    i2 = ("IFMA52", "TWO_Q")
    m1 = mac_plan_layers(sched(pq, "2/E5,2,2,2"), "ifma")
    m2 = mac_plan_layers(sched(pq, "2,2/E3,2,2"), "ifma")
    m3 = mac_plan_layers(pt, "ifma")
    m5 = mac_plan_layers(sched(pq, "2,2/E5,2,2"), "ifma", k0_derived=True)
    p81 = replace(p1_params(8192, 8.0), msg_bits=2)
    m4 = [mac_plan_layers(sched(p81, f"2,2,2,2,2,1/E{L}"), "ifma")[-1] for L in (3, 4, 5)]
    m6 = mac_plan_layers(sched(p81, "2,2,2,2,2,1/A4"), "ifma")[-1]
    same = all(mac_plan_layers(x, be, blocks="all") == mac_plan_layers(x, be) for be in BACKENDS
               for x in (pt, sched(pq, "2/E5,2,2,2"), sched(p81, "2,3,3,2,1")))
    expect(STACKA_BLOCKS and resolve_blocks("current") == "all" and same and tp["middle"] == i2 and tpd["middle"] == i2
           and m1 == [i2] + [tp["middle"]] * 3 and m2 == [tp["first"], tp["middle"], tp["middle"], tp["middle"]]
           and m3 == [i2] * 3 and m5 == [tpd["first"], i2, tpd["middle"], tpd["middle"]]
           and m4 == [mac_plan(p81, "ifma")["odd"]] * 2 + [_HELPER] and m6 == _HELPER
           and mac_plan_layers(pt, "hexl") == [_HELPER] * 3
           and mac_plan_layers(replace(pq, schedule=None), "ifma") == [tp["first"]] + [tp["middle"]] * 3,
           "MAC plan per layer (R4-3b: the C++ rule, blocks current == all), n=2048 VAR8 L4, ifma: 2/E5,2,2,2 -> "
           "layer 0 on its own split block (L = 5 > L_Q = 4) IFMA52 TWO_Q, the rest the middle type step; 2,2/E3,2,2 "
           "-> every layer its type's step (L <= L_Q); 2/A5,3/A4,3/A5 (approximate, K = 8) -> IFMA52 TWO_Q; K_0 "
           "derived: 2,2/E5,2,2's E5 on its own derived scatter block; a tail E3 / E4 takes the odd step, E5 (L > "
           "max(L_Q, L_aut)) and A4 (no approximate single blocks) HELPER; hexl HELPER")
    s4a = s4a_rule(lambda: (resolve_blocks("current"), mac_plan_layers(sched(pq, "2/E5,2,2,2"), "ifma"),
                            mac_plan_layers(pt, "ifma"), mac_plan_layers(pt, "ifma", blocks="all"),
                            bsk_bytes(sched(pq, "2,3,2,1"), "p2", word_bytes=4)))
    expect(STACKA_BLOCKS and resolve_blocks("current") == "all"
           and s4a == ("current", [_HELPER] + [tp["middle"]] * 3, [_HELPER] * 3, [i2] * 3,
                       46 * 1024 * 4 * (6 * 4 + 15 * 8 + 7 * 4 + 1 * 8))
           and raises(lambda: resolve_blocks("each"), "blocks must be one of current, all"),
           "the blocks flag: STACKA_BLOCKS False gives back S4a's rule under blocks current (2/E5,2,2,2 -> layer 0 "
           "HELPER, K = 8 / approximate layers HELPER, the K = 8 layer of 2,3,2,1 as 8-byte rows) and blocks all the "
           "R4-3b plan; the flag is restored; an unknown mode refused")
    # every one-hot layer of the Stack A schedules at VAR8 (Q = 25,417,729, gadget_Q = aut 7,6,6,6) runs blocked
    specs = {n: sorted({x[0] for k, x in STACKA_4_6.items() if k[0] == n} | {STACKA_PRESETS[n][1]}
                       | set(TEST_SCHEDULES[bits][:2])) for n, bits in ((2048, 8), (4096, 10), (8192, 11))}
    want = {"ifma": i2, "avx512": ("U32", "RAW"), "scalar": ("SCALAR", "RAW")}
    bad = [f"n={n} {s} {be}" for n, ss in specs.items() for s in ss for be, w in want.items()
           if set(mac_plan_layers(sched(replace(p1_params(n, 8.0), msg_bits=2), s), be)) != {w}]
    expect(not bad, f"VAR8: every layer of the {sum(map(len, specs.values()))} Stack A schedules (design_stacka "
                    "4.6, plan 7.1, test_schedules (a) and (b) at n = 2048 / 4096 / 8192) on blocks: ifma IFMA52 TWO_Q "
                    "(RAW: 21 Q^2 >= 2^52), avx512 U32 RAW, scalar SCALAR RAW (HEXL's factor 4)"
                    + (f" (differ: {bad})" if bad else ""))
    # the U32 moduli: F3 (Q = 108,986,369, ACC_WIDTHS = AUT_WIDTHS = 7,7,7,6) and the U32 edge (203,274,241, 7,7,7,7)
    u, sc = "U32", "SCALAR"
    u32 = {(108_986_369, "2/A5,3/A4,3/A5"): ([(u, "RAW"), (u, "TWO_Q"), (u, "TWO_Q")], [(sc, "RAW")] * 3),
           (108_986_369, "2,3,3/A4"): ([(u, "RAW"), (u, "TWO_Q"), (u, "TWO_Q")], [(sc, "RAW")] * 3),
           (108_986_369, "2,2/E2,2,2"): ([(u, "RAW")] * 4, [(sc, "RAW")] * 4),
           (203_274_241, "2/A5,3/A4,3/A5"): ([(u, "RAW"), (u, "TWO_Q"), (u, "TWO_Q")],
                                             [(sc, "RAW"), (sc, "RAW"), (sc, "CANON")]),
           (203_274_241, "2/A4,3/A4,3/A4"): ([(u, "RAW"), (u, "TWO_Q"), (u, "TWO_Q")], [(sc, "RAW")] * 3),
           (203_274_241, "2,2/E2,2,2"): ([(u, "RAW")] + [(u, "TWO_Q")] * 3, [(sc, "RAW")] * 4)}
    bad = []
    for (Q, spec), (wu, ws) in u32.items():
        w = (7, 7, 7, 6) if Q == 108_986_369 else (7, 7, 7, 7)
        pu = sched(replace(p1_params(2048, 8.0), msg_bits=2, Q=Q, acc_widths=w, aut_widths=w), spec)
        got = [mac_plan_layers(pu, be) for be in ("ifma", "avx512", "scalar")]
        if got != [wu, wu, ws]:
            bad.append(f"Q={Q} {spec}: {got}")
    w = (7, 7, 7, 6)
    pu = sched(replace(p1_params(2048, 8.0), msg_bits=2, Q=108_986_369, acc_widths=w, aut_widths=w), "2,2/E5,2,2")
    got = mac_plan_layers(pu, "ifma", k0_derived=True)
    if got != [(u, "RAW")] + [(u, "TWO_Q")] * 3:
        bad.append(f"Q=108986369 2,2/E5,2,2 K_0 derived: {got}")
    expect(not bad, "U32 moduli (n=2048, 2-bit): Q = 108,986,369 (7,7,7,6): 2/A5,3/A4,3/A5 and 2,3,3/A4 -> ifma / "
                    "avx512 U32 RAW, TWO_Q, TWO_Q (K = 8 D = 3 approximate: RAW 504 Q^2 >= 2^62 > 48 Q^2; exact D = 4: "
                    "512 Q^2), scalar SCALAR RAW; 2,2/E2,2,2 U32 RAW; Q = 203,274,241 (7,7,7,7): 2/A5,3/A4,3/A5 and "
                    "2/A4,3/A4,3/A4 -> U32 RAW, TWO_Q, TWO_Q, scalar 2/A5's K = 8 D = 4 approximate layer CANON (HEXL "
                    "RAW 128 Q^2 >= 2^62 > 32 Q^2); 2,2/E2,2,2 -> the E2 layer takes the middle type step U32 TWO_Q "
                    "(D = L_Q = 4: RAW 256 Q^2 >= 2^63), not its own shape's RAW (88 Q^2); K_0 derived at 108,986,369: "
                    "2,2/E5,2,2's E5 layer on its own derived scatter block U32 TWO_Q (RAW: 315 Q^2 + 3 x 85 Q^2 = "
                    "570 Q^2 >= 2^62; stored it would be RAW, 340 Q^2)" + (f" (differ: {bad})" if bad else ""))
    # a tail's ksk_aut steps keep mac_plan's "aut" step whatever the tail's gadget: C++ cmux_layer_ntt runs the CMux step
    # and its ksk_aut steps in multi-row single blocks only when both are blocked, but otherwise cmux_layer_rows calls
    # ep_ring per step, and each ep_ring takes its own single block (blocked_step; the aut gadget is exact)
    ka = unit_cost_set(SELFTEST_DESIGN_KERNELS)
    odd, aut = mac_plan(p81, "ifma")["odd"], mac_plan(p81, "ifma")["aut"]
    s_e, s_a = (cost_segments(sched(p81, x), "p2", ka) for x in ("2,2,2,2,2,1", "2,2,2,2,2,1/A4"))
    want_mac = p81.h * (3 * ka["c_mac1"]["HELPER"] - 4 * ka["c_mac1"][odd[0]])
    want_tr = p81.h * 4 * (ka["c_tr"]["CANON"] - ka["c_tr"][odd[1]])
    plans = [x["plan"]["aut"] for x in eval_cost_segments(sched(p81, "2,2,2,2,2,1/A4"), [ka], False)]
    expect(aut != _HELPER and mac_plan_layers(sched(p81, "2,2,2,2,2,1/A4"), "ifma")[-1] == _HELPER
           and rel(s_a["MAC"] - s_e["MAC"], want_mac) < 1e-9 and rel(s_a["transforms"] - s_e["transforms"], want_tr) < 1e-9
           and plans == [list(aut)],
           "a tail's ksk_aut steps keep mac_plan's aut step whatever the tail's gadget (n=8192 2,2,2,2,2,1/A4: the CMux "
           "step HELPER, the aut steps " + " ".join(aut) + ", as with an exact tail): C++ cmux_layer_rows calls ep_ring per "
           "step, each on its own single block")
    Q = Q8
    expect(block_bounds_ok("IFMA52", Q, "scatter", 4, 2, K=8, exact=False)
           and not block_bounds_ok("IFMA52", Q, "scatter", 4, 2, K=4, derived=True, exact=False)
           and block_bounds_ok("IFMA52", Q, "split", 4, 2, K=4, exact=False)
           and not block_bounds_ok("IFMA52", Q, "scatter", 4, 21, K=8, exact=False)
           and raises(lambda: noise(sched(pq, "2/A5,3/A4,3/A5"), "p2", k0_derived=True), "P2_DERIVE_K0", "layer 0")
           and raises(lambda: macs_per_msg(sched(pq, "2,3,3"), "p2", True), "P2_DERIVE_K0", "layer 1")
           and raises(lambda: noise(sched(p81, "2,2,2,2,2,1/A4"), "p2", k0_derived=True), "P2_DERIVE_K0", "layer 5",
                      "1-bit tail")
           and noise(sched(p81, "2,2,2,2,2,1"), "p2", k0_derived=True).log2_pfail < 0
           and macs_per_msg(sched(pq, "2,2,2,2"), "p2", True) == 46 * (3 * 4 * 4 + 4),
           "all-digit block bounds (approximate shapes, src = D (A Q - 1)(Q - 1)): K = 8 D = 4 TWO_Q holds, RAW (21 Q) "
           "does not, derived refused; K_0 derived only in exact 2-bit layers (approximate / 3-bit refused, an approximate "
           "1-bit tail too, as C++ set_p2_schedule and CMake; an exact tail accepted)")
    # 6. costs per layer: the design's formula (its prototype's layer_cost), K = 8 variants, panels per layer
    def design_cost(p, sch):
        C = SELFTEST_DESIGN_COSTS
        tot = 0.0
        for m, s in enumerate(sch):
            if s.k == 1:
                tot += s.L * C["c_tr"] + C["c_dec"] + C["c_move1"] + s.rows * C["c_mac1"]
            else:
                tot += s.L * C["c_tr"] + C["c_dec"] + C["c_move"] + s.K * s.rows * C["c_mac"] + (
                    s.K * C["c_mono"] if m == 0 else 0)
        aut = p.h * 2 ** (p.l_pos - 1) / p.n * (p.L_aut * (C["c_tr"] + C["c_mac1"]) + C["c_dec"] + C["c_move"]) \
            if sch[-1].k == 1 else 0.0
        return p.h * tot + aut + C["c_fixed"][p.n] + p.l_q * C["c_ks"][p.n]
    worst = 0.0
    for n, specs in ((2048, ("2/A5,3/A4,3/A5", "2,3,2,1", "2/E5,2/A3,2/A6,2")), (4096, ("2/A4,3/A4,3/A4,2/A4",)),
                     (8192, ("2,3,3,2,1", "2/A3,3/A4,3/A4,3/A4", "2/E5,2,2,2,2,1/A4"))):
        for spec in specs:
            ps = sched(replace(p1_params(n, 8.0), msg_bits=2), spec)
            worst = max(worst, rel(cost_segments(ps, "p2", SELFTEST_DESIGN_COSTS)["total"], design_cost(ps, ps.schedule)))
    expect(worst < 1e-12 and f"{cost_segments(pt, 'p2', SELFTEST_DESIGN_COSTS)['total']:.1f}" == "2630.2",
           f"cost_segments per layer == design_stacka 4.4's formula (layer_cost, aut_cost) at 8 schedules (max rel. diff "
           f"{worst:.1e}); 2/A5,3/A4,3/A5 + KS(4,8,4): 2630.2 us (design 4.6) [Mod]")
    kv, hv = UNIT_COSTS["kernels-vm"], UNIT_COSTS["hexl-vm"]
    k8 = unit_cost_set({"name": "k8", "base": "kernels-vm", "c_mac": {"IFMA52/K8": 0.1}})
    nok8 = unit_cost_set(dict(kv, name="nok8", c_mac={x: v for x, v in kv["c_mac"].items() if not x.endswith("/K8")}))
    d_all = cost_segments(pt, "p2", k8)["MAC"] - cost_segments(pt, "p2", nok8)["MAC"]
    want_mac = 46 * (4 * 4 * kv["c_mac"]["IFMA52"] + 4 * kv["c_mono"]["IFMA52"]
                     + (8 * 3 + 8 * 4) * kv["c_mac"]["IFMA52/K8"])
    expect(rel(d_all, 46 * (8 * 3 + 8 * 4) * (0.1 - kv["c_mac"]["IFMA52"])) < 1e-12
           and cost_segments(pt, "p2", k8) == cost_segments(pt, "p2", k8, blocks="all")
           and rel(cost_segments(pt, "p2", "kernels-vm")["MAC"], want_mac) < 1e-12
           and all(abs(kv["c_mac"][f"{x}/K8"] - (r * (72 * hv["c_mac"] + 4 * hv["c_mono"])
                                                 - 16 * kv["c_mac"][x] - 4 * kv["c_mono"][x]) / 56) < 5e-6
                   for x, r in _R4_3B_MAC_RATIO.items())
           and hv["c_mac"] == kv["c_mac"]["HELPER"]
           and kv["c_mac"]["IFMA52/K8"] < kv["c_mac"]["IFMA52"] and kv["c_mac"]["U32/K8"] < kv["c_mac"]["U32"]
           and raises(lambda: unit_cost_set({"name": "x", "base": "kernels-vm", "c_mac": {"IFMA52/K4": 0.1}}), "K4"),
           "c_mac['<path>/K8'] prices the K = 8 layers, a set without it the path's K = 4 value; kernels-vm's "
           "IFMA52/K8 0.04929 and U32/K8 0.07319 us from S4b's profile MAC ratios 0.22695 / 0.32327 at 2/A5,3/A4,3/A5 "
           "less layer 0 at the K = 4 values (below them: 0.06072 / 0.08791): 2/A5,3/A4,3/A5's MAC = 46 (16 c_mac + "
           "4 c_mono + 56 c_mac['IFMA52/K8']); other variants refused")
    pm = sched(pq, "2,3,2,1")
    expect(bsk_bytes(pm, "p2", word_bytes=4) == 46 * 1024 * 4 * (6 * 4 + 15 * 4 + 7 * 4 + 1 * 8)
           and bsk_bytes(pm, "p2", word_bytes=4, blocks="all") == bsk_bytes(pm, "p2", word_bytes=4)
           and bsk_bytes(pm, "p2") == 46 * 1024 * 4 * 8 * (6 + 15 + 7 + 1),
           "BSK with panels per layer (2,3,2,1 at VAR8 L4): every one-hot layer (the K = 8 one too since R4-3b) 4-byte "
           "panels, the tail 8-byte rows")
    # 7. the engine: design_stacka 4.6 and plan 7.1 with the frozen design-era costs
    bad = []
    for (n, mb, target), (spec, ks, ratio) in STACKA_4_6.items():
        p = replace(p1_params(n, 8.0), msg_bits=mb)
        r = search_schedules(p, target, cost_sets=(SELFTEST_DESIGN_COSTS,), max_ksk_mib="today", top=2)[0]
        got = (r["schedule"], (r["ks"]["B"], r["ks"]["l"], r["ks"]["drop"]), f"{r['ratio']['design-era hexl-vm']:.3f}")
        if got != (spec, ks, ratio):
            bad.append(f"n={n} 2^{target:g}: {got}")
    expect(not bad, "engine (frozen design-era hexl-vm, KS at q, KSK <= today's): design_stacka 4.6's nine schedules, "
                    "KS gadgets and ratios, x0.781 / x0.842 / x0.801 at 2^-100" + (f" (differ: {bad})" if bad else ""))
    bad = []
    for n, (b, spec, ks, ratio, lp1, sig, *_) in STACKA_PRESETS.items():
        p = replace(p1_params(n, 8.0), msg_bits=2)
        r = search_schedules(p, -122.0, cost_sets=(SELFTEST_DESIGN_COSTS,), ks_qbits=b, two_key=True, claim=-120,
                             top=2)[0]
        want_cmake = [f"-DPARAM=CONFIG_AMORTIZED_{n}", "-DACC_PARAM=VAR8", "-DENABLE_P2=ON", "-DMSG_BITS=2",
                      "-DTWO_KEY=ON", "-DP_FAIL_CLAIM=-120", f"-DKS_QBITS={b}"] + (
            ["-DKS_BQ=64", "-DKS_DROP=8"] if n == 2048 else []) + [f"-DP2_SCHEDULE={spec}", "-DSELECTED_FUNC=BOOTSTRAP"]
        got = (r["schedule"], (r["ks"]["B"], r["ks"]["l"], r["ks"]["drop"]), f"{r['ratio']['design-era hexl-vm']:.3f}",
               r["cmake"])
        if got != (spec, ks, ratio, want_cmake) or abs(r["log2_pfail"] - lp1) > 5e-5 or abs(r["sigma_e_max"] - sig) > 5e-5:
            bad.append(f"n={n}: {got}, 2^{r['log2_pfail']:.4f}, sigma_e {r['sigma_e_max']:.4f}")
    expect(not bad, "engine: plan 7.1's presets (two keys at sigma_e = 1, KS_QBITS 26 / 27 / 27, claim -120, margin 2): "
                    "the schedules, KS gadgets at Q', x0.673 / x0.689 / x0.759, p_fail, sigma_e max and the documented "
                    "cmake lines (spec S4 3.M)" + (f" (differ: {bad})" if bad else ""))
    pw = replace(p1_params(2048, 8.0, widths=(5,) * 5, aut_widths=A8), msg_bits=2)
    r = search_schedules(pw, -100.0, cost_sets=(SELFTEST_DESIGN_COSTS,), max_ksk_mib="today", top=1)[0]
    expect(r["cmake"] == ["-DPARAM=CONFIG_AMORTIZED_2048", "-DACC_PARAM=VAR8", "-DENABLE_P2=ON", "-DMSG_BITS=2",
                          "-DACC_WIDTHS=5,5,5,5,5", "-DKS_BQ=4", "-DKS_DROP=4", "-DP2_SCHEDULE=2/A5,3/A4,3/A5",
                          "-DSELECTED_FUNC=BOOTSTRAP"],
           "engine: the n=2048 2^-100 point in the parity row's build (ACC_WIDTHS=5,5,5,5,5) gives the documented line "
           "(spec S4 3.M)")
    u = search_schedules(replace(p1_params(2048, 8.0), msg_bits=2), -120.0, cost_sets=(SELFTEST_DESIGN_COSTS,),
                         uniform=True, Ls=(4, 5), top=2)
    expect(u[0]["schedule"] == "2/E5,2/E5,2/E5,2/E5" and u[0]["p2_schedule"] is None and u[0]["macs"] == 3864
           and u[0]["ratio"]["design-era hexl-vm"] == 1.0 and "-DACC_WIDTHS=5,5,5,5,5" in u[0]["cmake"]
           and not any(x.startswith("-DP2_SCHEDULE") for x in u[0]["cmake"]),
           "engine --uniform (item 1's rows): today's parity row at 2^-120 (E5, KS(4,8,4), ACC_WIDTHS, no P2_SCHEDULE)")
    # 8. the ranking rule: one DP per set, rows ordered by the rank set, each set's winner flagged.  Under the C++ rule
    # (R4-3b) both frozen sets pick the 2^-100 point's schedule; under S4a's rule (the flag) the kernels set did not.
    sets = (SELFTEST_DESIGN_COSTS, SELFTEST_DESIGN_KERNELS)
    names = [C["name"] for C in sets]
    pr = replace(p1_params(2048, 8.0), msg_bits=2)

    def ranking():
        ok, win = True, {}
        for rk in names:
            rows = search_schedules(pr, -100.0, cost_sets=sets, rank=rk, max_ksk_mib="today", top=4)
            ok &= all(rows[i]["cost_us"][rk] <= rows[i + 1]["cost_us"][rk] for i in range(len(rows) - 1))
            ok &= rk in rows[0]["winner_of"]
            for x in names:
                w = [r for r in rows if x in r["winner_of"]]
                ok &= len(w) == 1 and w[0]["cost_us"][x] == min(r["cost_us"][x] for r in rows)
            win = {x: next(r["schedule"] + (" (uniform)" if r["uniform"] else "") for r in rows if x in r["winner_of"])
                   for x in names}
        return ok, win
    ok, win = ranking()
    ok_a, win_a = s4a_rule(ranking)
    expect(ok and ok_a and win[names[0]] == win[names[1]] == win_a[names[0]] == "2/A5,3/A4,3/A5"
           and win_a[names[1]] != win_a[names[0]],
           f"ranking: rows ordered by the rank set's cost (either set), each set's winner flagged once and cheapest "
           f"under its set; n=2048 2^-100: {win[names[0]]} under both sets (R4-3b); S4a's rule: {win_a[names[0]]} "
           f"(hexl) vs {win_a[names[1]]} (kernels)")
    # 9. the uniform rows compete.  Under S4a's rule the DP on the preset gadget_Q (L_Q = 4) priced E5 layers at the
    # reference MAC, so before they were candidates a kernel set's winner could cost more than its own today's row (L5
    # points: x1.040 / x1.125 / x1.187 with the frozen kernels set [Mod]); since R4-3b the kernels set's winner is the
    # Stack A schedule the hexl set picks.

    def uniform_rows(s4b):
        bad, seen = [], []
        for n, target in ((2048, -100.0), (2048, -120.0), (4096, -100.0), (4096, -120.0), (8192, -100.0)):
            pn = replace(p1_params(n, 8.0), msg_bits=2)
            rows = search_schedules(pn, target, cost_sets=sets, max_ksk_mib="today", top=3)
            win = {x: next(r for r in rows if x in r["winner_of"]) for x in names}
            for x, w in win.items():
                seen.append(f"{w['schedule']}{' (uniform)' if w['uniform'] else ''} x{w['ratio'][x]:.3f}")
                if not w["ratio"][x] <= 1.0:
                    bad.append(f"n={n} 2^{target:g} {x}: {seen[-1]}")
            if len({r["schedule"] for r in rows}) != len(rows):
                bad.append(f"n={n} 2^{target:g}: a layout listed twice")
            for r in rows:                     # today's layout with one exact gadget: the uniform build (never dearer)
                ls = r["layers"]
                if ([x["k"] for x in ls] == [2] * (pn.bits // 2) + [1] * (pn.bits % 2) and not r["uniform"]
                        and all(x["drop"] == 0 and x["gadget"] == ls[0]["gadget"] for x in ls)):
                    bad.append(f"n={n} 2^{target:g}: {r['schedule']} listed with P2_SCHEDULE, not as the uniform build")
            w = win[names[1]]
            if s4b and not (names[0] in w["winner_of"] and not w["uniform"] and w["ratio"][names[1]] < 1.0):
                bad.append(f"n={n} 2^{target:g}: the kernels winner {w['schedule']} is not the hexl winner")
            if not s4b and (n, target) == (4096, -120.0):
                if not (w["schedule"] == "2/E5,2/E5,2/E5,2/E5,2/E5" and w["uniform"] and w["p2_schedule"] is None
                        and w["ratio"][names[1]] == 1.0 and w["macs"] == 3328 and "-DACC_WIDTHS=5,5,5,5,5" in w["cmake"]
                        and not any(c.startswith("-DP2_SCHEDULE") for c in w["cmake"])):
                    bad.append(f"n=4096 2^-120 kernels winner: {w['schedule']} {w['cmake']}")
        return bad, seen
    bad, seen = uniform_rows(True)
    bad_a, seen_a = s4a_rule(lambda: uniform_rows(False))
    expect(not bad and not bad_a,
           "uniform rows compete (frozen sets, KS at q, KSK <= today's): no winner costs more than its set's today's "
           "row at n=2048 2^-100 / 2^-120, n=4096 2^-100 / 2^-120 and n=8192 2^-100, no layout listed twice, "
           "today's layout with one exact gadget always as the uniform build; R4-3b: the kernels set's winner is the "
           f"hexl set's (Stack A) at every point (hexl / kernels: {'; '.join(seen)}); S4a's rule: at n=4096 2^-120 "
           f"the kernels winner is today's row (uniform E5, ACC_WIDTHS=5,5,5,5,5, no P2_SCHEDULE) (hexl / kernels: "
           f"{'; '.join(seen_a)})" + (f" (differ: {bad + bad_a})" if bad or bad_a else ""))

def selftest_ntt_price(expect) -> None:
    """R4 final (S5m-R1, spec S6 D04): where an engine back end falls back to HEXL's NTT (avx512 at 21 Q >= 2^32),
    every c_tr lookup of eval --cost segments (cost_segments, cost_segments_schedule) and of schedule
    (schedule_front's layers and ksk_aut steps) reads c_tr "HEXL/<mode>", eval names the NTT, a set without the
    HEXL entries is refused, and both commands price the same schedule equally."""
    def raises(fn):
        try:
            fn()
        except ValueError:          # InputError included
            return True
        return False

    def rel(x, y):
        return abs(x - y) / abs(y)

    def sched(p, spec):
        return replace(p, schedule=parse_schedule(spec, p.Q, p.l_pos, p.acc_widths))
    eng = dict(UNIT_COSTS["kernels-vm"], name="avx512-engine", backend="avx512", label="selftest (U32 engine prices)",
               c_tr={"RAW": 1.0, "TWO_Q": 2.0, "CANON": 3.0})
    hx = dict(eng, name="avx512-hexl", label="selftest (and HEXL's)",
              c_tr={"RAW": 1.0, "TWO_Q": 2.0, "CANON": 3.0, "HEXL/RAW": 5.0, "HEXL/CANON": 7.0})
    h7 = dict(hx, name="avx512-hexl7", c_tr=dict(hx["c_tr"], **{"HEXL/RAW": 7.0}))
    qb = (1 << 32) // ENGINE_RAW_BOUND       # 204,522,252: the largest Q of the U32 engine (21 Q < 2^32)
    p128 = replace(p1_params(2048, 128.0), msg_bits=3)            # VAR128: Q = 403,150,849 (eval / schedule --acc 128)
    p64 = replace(p1_params(2048, 64.0), msg_bits=3)
    ok, n = True, 0
    for blocks in BLOCK_MODES:
        for spec in (None, "2/A4,3/A4,3/A4", "2,3,2,1", "2/E4,2/A4,3/A5,1/A4"):
            for p, fb in ((p128, True), (replace(p64, Q=qb + 1), True), (replace(p64, Q=qb), False)):
                pp = p if spec is None else sched(p, spec)
                tail = schedule_has_tail(pp.schedule) if spec else pp.layers[1] > 0
                cnt = transforms_per_msg(pp, "p2") + (pp.h * 2 ** (pp.l_pos - 1) / pp.n * pp.L_aut if tail else 0.0)
                tr = cost_segments(pp, "p2", h7, blocks=blocks)["transforms"]
                ok &= (rel(tr, 7.0 * cnt) < 1e-12) if fb else (tr <= 3.0 * cnt * (1 + 1e-12))
                n += 1
    today, plan = cost_segments(p128, "p2", hx)["transforms"], mac_plan(p128, "avx512")
    expect(ok and rel(today, p128.h * p128.L_Q * (5.0 + 3 * 7.0)) < 1e-12
           and (plan["first"], plan["middle"]) == (("U32", "RAW"), ("U32", "CANON")),
           f"HEXL's NTT priced on its own where avx512 falls back to it (21 Q >= 2^32, Q >= {qb + 1:,}): every "
           f"transform (blocked, HELPER, tail and ksk_aut steps; today's layout and three schedules, blocks current / "
           f"all; {n} cases) at c_tr HEXL/*, today's VAR128 layout first U32 RAW at HEXL/RAW and middle CANON at "
           f"HEXL/CANON ({today:,.0f} us); at Q = {qb:,} the U32 engine's prices")
    segs = eval_cost_segments(p128, [unit_cost_set(hx), unit_cost_set("kernels-vm")], False)
    below = eval_cost_segments(replace(p64, Q=qb), [unit_cost_set(hx)], False)
    expect(segs[0].get("ntt", "").startswith("HEXL (U32 engine refused at Q = 403,150,849: 21 Q >= 2^32")
           and "ntt" not in segs[1] and "ntt" not in below[0]
           and hexl_ntt_fallback(unit_cost_set("kernels-vm"), p128.Q) is None
           and hexl_ntt_fallback(unit_cost_set("hexl-vm"), p128.Q) is None,
           "eval --cost segments names HEXL's NTT where an engine back end falls back to it (avx512 at VAR128); not "
           "below the bound, not under ifma (kernels-vm: 21 Q < 2^52) nor hexl")
    worst, same = 0.0, True
    for blocks in BLOCK_MODES:
        for c, _, lay in schedule_front(p128, unit_cost_set(hx), gadget_options(p128.Q, (3, 4, 5)), blocks=blocks):
            sg = cost_segments(replace(p128, schedule=lay), "p2", hx, blocks=blocks)
            worst = max(worst, rel(c, sg["total"] - sg["fixed"] - sg["external KS"]))
    a = build_parser().parse_args(["schedule", "--n", "2048", "--msg-bits", "3", "--acc", "128", "--target", "-40",
                                   "--L", "4,5", "--top", "3"])
    rows = [r for r in search_schedules(schedule_params(a), a.target, cost_sets=(hx,), Ls=parse_int_list(a.L),
                                        top=a.top) if not r["uniform"]]
    for r in rows:
        e = build_parser().parse_args(["eval", "--acc", "128", "--msg-bits", "3", "--p2", "--cost", "segments",
                                       "--schedule", r["schedule"], "--Bq", str(r["ks"]["B"]),
                                       "--drop", str(r["ks"]["drop"])])
        got = eval_cost_segments(params_from_args(e), [unit_cost_set(hx)], e.p2_k0_derived)[0]["segments_us"]["total"]
        same &= rel(got, r["cost_us"][hx["name"]]) < 1e-12
    expect(worst < 1e-12 and rows and same,
           f"schedule prices like eval --cost segments at VAR128 with HEXL's prices: schedule_front's points (layers "
           f"+ ksk_aut steps) == cost_segments without c_fixed and the KS digits (max rel. diff {worst:.1e}, blocks "
           f"current / all), and schedule's {len(rows)} rows (2^-40, L 4 / 5) == eval --cost segments of the same "
           "schedule and KS gadget")
    refused = (lambda: cost_segments(p128, "p2", eng), lambda: cost_segments(p128, "p2", dict(eng, c_tr=1.5)),
               lambda: cost_segments(sched(p128, "2/A4,3/A4,3/A4"), "p2", eng),
               lambda: cost_segments(replace(p64, Q=qb + 1), "p2", eng),
               lambda: eval_cost_segments(p128, [unit_cost_set(eng)], False),
               lambda: search_schedules(p128, -40.0, cost_sets=(eng,), Ls=(4,), top=1),
               lambda: unit_cost_set(dict(hx, c_tr={"HEXL/TWO_Q": 1.0})))
    expect(all(raises(f) for f in refused) and not raises(lambda: cost_segments(replace(p64, Q=qb), "p2", eng)),
           f"refused: an avx512 set without c_tr HEXL/RAW, HEXL/CANON (or with one c_tr for every mode) where HEXL's "
           f"NTT runs (Q >= {qb + 1:,}; eval --cost segments and schedule), and a c_tr variant HEXL/TWO_Q; accepted "
           f"at Q = {qb:,}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    t = sub.add_parser("tables", help="reproduce the doc's numbers (doc vs computed, match flag)")
    t.add_argument("--strict", action="store_true", help="also fail on ALT rows")
    t.add_argument("--json", action="store_true", help="machine-readable output")
    t.set_defaults(func=cmd_tables)

    e = sub.add_parser("eval", help="noise budget, counts, sizes and cost of one configuration")
    e.add_argument("--preset", help="paper-1024 | paper-2048 | paper-4096 | paper-8192 (default paper-<n or 2048>)")
    e.add_argument("--param-h", help="read the base configuration from a Param.h instead of a preset")
    e.add_argument("--config", help="Param.h config name, e.g. CONFIG_AMORTIZED_2048")
    e.add_argument("-D", "--define", action="append", help="extra -D flag for --param-h (repeatable), "
                                                          "e.g. -D ACC_PARAM_VAR8 -D KS_PARAM_SHORT")
    e.add_argument("--acc", type=float, help="accumulator candidate by s2 (sets Q, s2, widths): P1 0.5, 2, 4 or 8; "
                                             "R4-4 16, 32, 64 or 128 (4b, Q extrapolated: S5; msg_bits >= 2, 2, 3, 3)")
    e.add_argument("--acc-q", action="append", metavar="S2=Q",
                   help="R4-4: Q for noise variance S2 (repeatable, e.g. 64=209651713, an estimator's answer): replaces "
                        "the Q of the candidate or preset with that s2; its widths stay if they cover Q, else balanced "
                        "with the same number of digits")
    e.add_argument("--n", type=int)
    e.add_argument("--q", type=int)
    e.add_argument("--h", type=int)
    e.add_argument("--lpos", type=int)
    e.add_argument("--Q", type=int)
    e.add_argument("--s2", type=float, help="noise variance of bsk/ksk_aut")
    e.add_argument("--widths", help="accumulator digit widths low->high, e.g. 7,6,6,6 or 4x5")
    e.add_argument("--acc-base", type=int, help="uniform accumulator gadget base (instead of --widths)")
    e.add_argument("--L", type=int, help="balanced accumulator gadget with L digits (instead of --widths)")
    e.add_argument("--aut-widths", help="automorphism digit widths (default: preset, or = accumulator widths "
                                        "when the accumulator was changed)")
    e.add_argument("--aut-base", type=int, help="uniform automorphism gadget base")
    e.add_argument("--Bq", type=int, help="external key-switch gadget base")
    e.add_argument("--drop", type=int, help="bits dropped by the external key-switch gadget")
    e.add_argument("--short-ks", action="store_true", help="external KS gadget (8,5)/(8,6)/(32,8) for n=2048/4096/8192")
    e.add_argument("--N", type=int)
    e.add_argument("--v", type=float, help="variance of f' (default 0.5)")
    e.add_argument("--sigma2", type=float, help="base KSK noise variance (default 0.5)")
    e.add_argument("--p2", action="store_true", help="also evaluate the P2 model and counts")
    e.add_argument("--p2-odd-ksaut", action="store_true", help="P2: add E_ksaut once if the last layer is 1-bit")
    e.add_argument("--p2-k0-derived", action="store_true", help="P2: K_0 derived at use (6 units per layer, 1 EncV less per layer)")
    e.add_argument("--msg-bits", type=int, help="P3-C: messages in Z_p, p = 2^k (default 1, the binary scheme)")
    e.add_argument("--two-key-sigma", type=float, help="P3-A: sigma_e of the F -> f_s switching key (base 2, NAF)")
    e.add_argument("--two-key", action="store_true",
                   help="P3-A two keys with sigma_e chosen as the C++ build does (CMake -DTWO_KEY=ON): the largest whose "
                        "model p_fail is <= 2^-64, or 2^(c-2) with --p-fail-claim c (--two-key-sigma wins)")
    e.add_argument("--p-fail-claim", type=int, help="claimed log2 p_fail c (CMake -DP_FAIL_CLAIM=c): sets the --two-key "
                                                    "target to c - 2 and prints the model against c and c - 2")
    e.add_argument("--ks-qbits", type=int, help="R4-1 (CMake -DKS_QBITS=b): external key switch at Q' (include/Param.h, "
                                                "b = 22..30) under F; needs two keys; --Bq/--drop are then the gadget "
                                                "at Q' (default: Param.h's default gadget)")
    e.add_argument("--v-F", type=float, help="R4-1: variance of the dense user key F (default 0.5)")
    e.add_argument("--kappa", type=float, help="R4-4 (CMake -DLUT_KAPPA=k, needs --msg-bits >= 2): the next bootstrap "
                                               "reads sums of k outputs: the --two-key target, the claim lines and the "
                                               "p_fail with the switch (and at sigma_e = 1) use k; adds a 'sum of k "
                                               "outputs' row")
    e.add_argument("--qsigma-bits", type=int, help="R4-4 (CMake -DTWO_KEY_QSIGMA_BITS=b, 8..22; needs --two-key or "
                                                   "--two-key-sigma): the floor sigma_e >= max(1, q/2^b); a sigma_e "
                                                   "below it is refused, as the C++ setup_two_key()")
    e.add_argument("--kernels", choices=KERNEL_LAYOUTS, default="hexl",
                   help="R4-2b: the BSK as stored: hexl (8-byte Poly rows, default) or panel32 (the kernels' 32-bit "
                        "key panels for the P2 one-hot and merged keys; p2_last and the P0-path keys stay rows)")
    e.add_argument("--cost", choices=("transforms", "segments"), default="transforms",
                   help="cost model: transforms (default: transforms in units of C_N) or segments (R4-2b: us per "
                        "message per segment from unit costs, P2 only, needs --p2)")
    e.add_argument("--unit-costs", action="append", metavar="NAME|FILE",
                   help="unit-cost set of --cost segments (repeatable; ratios to the first): a preset ("
                        + ", ".join(UNIT_COSTS) + ") or a JSON file; default " + " and ".join(DEFAULT_COST_SETS))
    e.add_argument("--schedule", metavar="S",
                   help="R4-3 (CMake -DP2_SCHEDULE=S, needs --p2): the P2 layers first to last, e.g. 2/A5,3/A4,3/A5 or "
                        "2,3,3 (k[/(A|E)L]: k = 2 first, 2 or 3 middle, 1 only last; untagged layers take the "
                        "accumulator gadget); per-layer model, counts and table")
    e.add_argument("--acc-drop-bits", type=int, metavar="W",
                   help="R4-3 (CMake -DACC_DROP_BITS=W, needs --p2): untagged P2 layers drop the accumulator gadget's "
                        "lowest digit (W = its width); alone: today's layout with every layer approximate")
    e.add_argument("--blocks", choices=BLOCK_MODES,
                   help="R4-3: which schedule layers run on the kernels' blocks (--cost segments, --kernels panel32): "
                        "current (the rule of the C++ code; default; since R4-3b the same as all) or all (exact K = 4 "
                        "layers with L <= L_Q on S3b's type steps, every other one-hot layer on its own blocks)")
    e.add_argument("--json", action="store_true")
    e.set_defaults(func=cmd_eval)

    p = sub.add_parser("pacc", help="exact rejection-sampling acceptance probability and delta")
    p.add_argument("--n", type=int, required=True)
    p.add_argument("--h", type=int, required=True)
    p.add_argument("--lpos", type=int, required=True, help="R_pos = 2^lpos")
    p.add_argument("--kmin", type=int, default=1)
    p.add_argument("--kmax", type=int, default=20)
    p.add_argument("--mc", type=int, default=0, help="also run a Monte Carlo cross-check with this many keys")
    p.add_argument("--seed", type=int, default=1)
    p.set_defaults(func=cmd_pacc)

    s = sub.add_parser("search", help="joint parameter search scaffold (q, h, l_pos, gadgets, accumulator)")
    s.add_argument("--n", type=int, default=2048)
    s.add_argument("--N", type=int, default=N_ACC)
    s.add_argument("--q-min", type=int, default=1 << 18)
    s.add_argument("--q-max", type=int, default=1 << 23)
    s.add_argument("--h-min", type=int, help="default: paper h - 16")
    s.add_argument("--h-max", type=int, help="default: paper h + 16")
    s.add_argument("--lpos-min", type=int, default=4)
    s.add_argument("--lpos-max", type=int, help="default: log2(n) - 2")
    s.add_argument("--acc", type=float, action="append", help="P1 candidate(s) by s2 (repeatable; default all)")
    s.add_argument("--acc-near", type=int, default=0, help="also try this many NTT-friendly Q below each candidate")
    s.add_argument("--acc-L", default="3,4,5", help="balanced accumulator digit counts to try besides the doc widths")
    s.add_argument("--aut-widths", help="automorphism widths (default: = accumulator widths)")
    s.add_argument("--bases", default=",".join(map(str, KS_BASES)), help="external KS gadget bases")
    s.add_argument("--target", type=float, default=-64.0, help="log2 p_fail target")
    s.add_argument("--model", choices=("corrected", "paper"), default="corrected", help="1-bit noise model")
    s.add_argument("--p2", action="store_true", help="P2 noise model and P2 cost")
    s.add_argument("--p2-odd-ksaut", action="store_true")
    s.add_argument("--max-delta", type=float, default=8.0, help="max -log2 p_acc (keygen effort)")
    s.add_argument("--max-ksk-mib", type=float, help="cap on the external KSK size N*l_q*n*4 B (MiB; 32-bit words, P3-B)")
    s.add_argument("--security-csv", help="CSV with columns n,q,h,lambda0 (Lattice Estimator)")
    s.add_argument("--min-security", type=float, default=128.0)
    s.add_argument("--top", type=int, default=15)
    s.set_defaults(func=cmd_search)

    x = sub.add_parser("estimator-inputs", help="Sage snippets and a record template for the estimators")
    x.add_argument("--param-h", help="read the R4-1 Q' table (section 5) from this Param.h (default include/Param.h)")
    x.set_defaults(func=cmd_estimator_inputs)

    def ks_options(sp):   # R4-1 options shared by lut and twokey
        sp.add_argument("--ks-qbits", type=int, help="R4-1: external key switch at Q' (include/Param.h, b = 22..30) "
                                                     "under F, with Param.h's default gadget at Q'")
        sp.add_argument("--Bq", type=int, help="external key-switch gadget base (at Q' with --ks-qbits)")
        sp.add_argument("--drop", type=int, help="bits dropped by the external key-switch gadget (at Q' with --ks-qbits)")
        sp.add_argument("--targets", help="comma list of log2 p_fail targets (default -64,-100)")
        sp.add_argument("--param-h", help="read the Q' table from this Param.h (default include/Param.h)")

    lt = sub.add_parser("lut", help="P3-C: 2^k-message lookup tables: noise, p_fail and the KS gadget they need")
    lt.add_argument("--n", type=int, choices=NS_DOC)
    lt.add_argument("--msg-bits", help="comma list of message bits k, p = 2^k (default 1,2,3)")
    lt.add_argument("--kappa", type=float, default=1.0,
                    help="outputs summed at the next bootstrap's input (default 1: an output read alone)")
    lt.add_argument("--p2-k0-derived", action="store_true", help="P2 rows with K_0 derived at use (6 units per layer)")
    lt.add_argument("--acc", help="comma list of accumulator noise variances s2 (default 0.5,2,4,8: paper, VAR2, VAR4, "
                                  "VAR8); R4-4 4b 16,32,64,128 (Q extrapolated: S5): message widths with s2 > 2p^2 are "
                                  "skipped with a note")
    lt.add_argument("--schedule", metavar="S",
                    help="R4-3: the P2 rows use this P2 schedule (e.g. 2/A5,3/A4,3/A5; only the n whose l_pos + 1 is its "
                         "bit sum; untagged layers take each set's accumulator gadget)")
    lt.add_argument("--acc-drop-bits", type=int, metavar="W",
                    help="R4-3: untagged layers of the P2 rows drop the accumulator gadget's lowest digit (W bits; "
                         "the sets whose lowest digit has another width are left out)")
    ks_options(lt)
    lt.set_defaults(func=cmd_lut)

    tk = sub.add_parser("twokey", help="P3-A: largest switching-key noise sigma_e per set and q/sigma_e")
    tk.add_argument("--n", type=int, choices=NS_DOC)
    tk.add_argument("--msg-bits", type=int, default=1, help="P3-C message bits (default 1: NAND)")
    tk.add_argument("--p2-k0-derived", action="store_true", help="P2 rows with K_0 derived at use (6 units per layer)")
    tk.add_argument("--kappa", type=float, help="R4-4 (CMake LUT_KAPPA, needs --msg-bits >= 2): the next bootstrap reads "
                                                "sums of kappa outputs (default 1)")
    tk.add_argument("--qsigma-bits", type=int, help="R4-4 (CMake TWO_KEY_QSIGMA_BITS, 8..22): column sigma_min = max(1, "
                                                    "q/2^b); a sigma_e below it is marked '<floor'")
    tk.add_argument("--h", type=int, help="R4-4: the weight of the smaller-h rows (default the note's 35/26/23), and only "
                                          "those rows (with l_pos + 1 when delta > 4)")
    tk.add_argument("--lpos", type=int, help="R4-4: l_pos of every row (1..13, 2^l_pos <= n; no l_pos + 1 row)")
    ks_options(tk)
    tk.add_argument("--schedule", metavar="S",
                    help="R4-4 part two (CMake -DP2_SCHEDULE=S): the P2 rows use this P2 schedule (per-layer model, E_ksaut "
                         "once with a tail); only rows whose l_pos + 1 is its bit sum (--lpos L: L + 1); untagged layers "
                         "take each set's accumulator gadget")
    tk.add_argument("--acc-drop-bits", type=int, metavar="W",
                    help="R4-3: untagged layers of the P2 rows drop the accumulator gadget's lowest digit (W bits; the sets "
                         "whose lowest digit has another width are left out)")
    tk.set_defaults(func=cmd_twokey)

    sc = sub.add_parser("schedule", help="R4-3: Stack A schedule search (P2 layers and gadgets x external-KS gadgets, "
                                         "one Pareto DP per unit-cost set)")
    sc.add_argument("--n", type=int, required=True, help="base ring dimension (an amortized set: 1024..8192)")
    sc.add_argument("--msg-bits", type=int, default=2, help="messages in Z_p, p = 2^k (default 2: the 2-bit LUT; 1: NAND)")
    sc.add_argument("--target", type=float, help="log2 p_fail target (one of --target / --claim)")
    sc.add_argument("--claim", type=int, help="claimed log2 p_fail C (CMake P_FAIL_CLAIM): target C - margin")
    sc.add_argument("--margin", type=float, default=2.0, help="bits between claim and target (default 2, the C++ rule)")
    sc.add_argument("--acc", type=float, default=8.0, help="accumulator candidate by s2: P1 0.5 (paper), 2, 4, 8 (default); "
                                                           "R4-4 4b 16, 32, 64, 128 (Q extrapolated: S5; --msg-bits >= 2, "
                                                           "2, 3, 3)")
    sc.add_argument("--param-h", help="read the base configuration from a Param.h instead of --acc")
    sc.add_argument("--config", help="Param.h config name (default CONFIG_AMORTIZED_<n>)")
    sc.add_argument("-D", "--define", action="append", help="extra -D flag for --param-h (repeatable)")
    sc.add_argument("--Q", type=int, help="accumulator modulus (with --s2: any (Q, s2) pair)")
    sc.add_argument("--s2", type=float, help="noise variance of bsk / ksk_aut")
    sc.add_argument("--widths", help="the default gadget gadget_Q (CMake ACC_WIDTHS): its L decides which exact K = 4 "
                                     "layers take S3b's type steps (L <= L_Q) and which their own blocks; the aut "
                                     "gadget is not changed")
    sc.add_argument("--aut-widths", help="automorphism gadget (default: the preset's, critique F4)")
    sc.add_argument("--unit-costs", action="append", metavar="NAME|FILE",
                    help="unit-cost set (repeatable; one Pareto DP each): a preset (" + ", ".join(UNIT_COSTS)
                         + ") or a JSON file; default " + " and ".join(DEFAULT_COST_SETS))
    sc.add_argument("--rank", metavar="SET", help="order the rows by this set's cost (default: the first set)")
    sc.add_argument("--blocks", choices=BLOCK_MODES, help="current (the rule of the C++ code; default; since R4-3b the "
                                                          "same as all) or all (exact K = 4 layers with L <= L_Q on "
                                                          "S3b's type steps, every other one-hot layer on its own "
                                                          "blocks)")
    sc.add_argument("--max-k", type=int, default=3, help="largest middle-layer k: 3 (default) or 2")
    sc.add_argument("--L", default="3,4,5,6,7", help="digit counts L of the E<L> / A<L> gadgets (default 3,4,5,6,7)")
    sc.add_argument("--max-ksk-mib", metavar="today|X", help="KSK cap: 'today' (today's row's KSK) or X MiB")
    sc.add_argument("--ks-qbits", type=int, help="R4-1: external key switch at Q' (b = 22..30; needs two keys)")
    sc.add_argument("--two-key", action="store_true", help="two keys: feasible at sigma_e = --sigma-floor, sigma_e max "
                                                           "printed")
    sc.add_argument("--sigma-floor", type=float, help="sigma_e at which two-key rows must meet the target (default 1)")
    sc.add_argument("--two-key-sigma", type=float, help="two keys with this fixed sigma_e (CMake TWO_KEY_SIGMA)")
    sc.add_argument("--kappa", type=float, default=1.0, help="LUT: outputs summed at the next bootstrap's input")
    sc.add_argument("--h", type=int, help="Hamming weight (CMake HAMMING)")
    sc.add_argument("--lpos", type=int, help="position bits l_pos (CMake L_POS)")
    sc.add_argument("--uniform", action="store_true", help="only today's layout with one exact E<L> (item 1's rows)")
    sc.add_argument("--top", type=int, default=10, help="rows per cost set (default 10)")
    sc.add_argument("--json", action="store_true")
    sc.add_argument("--cmake", action="store_true", help="print the cmake line of every row (default: the winners')")
    sc.add_argument("--acc-q", action="append", metavar="S2=Q",
                    help="R4-4 part two: Q for noise variance S2 (repeatable, e.g. 64=209651713, an estimator's answer), "
                         "applied after --s2 for the configuration's own s2; its gadgets stay if they cover Q, else "
                         "balanced with the same number of digits (--widths / --aut-widths win); not with --Q")
    sc.add_argument("--qsigma-bits", type=int, help="R4-4 part two (CMake TWO_KEY_QSIGMA_BITS=b, 8..22; needs --two-key, "
                                                    "not with --sigma-floor): the two-key rows must meet the target at the "
                                                    "floor sigma_min = max(1, q/2^b); their cmake lines get "
                                                    "-DTWO_KEY_QSIGMA_BITS=b")
    sc.set_defaults(func=cmd_schedule)

    lp = sub.add_parser("lutpresets", help="R4-4 part two: the 3/4-bit LUT presets per item subset (today, 1 = Phase A, "
                                           "1+3, 1+4b, 1+3+4b = Phase B, +4c), a wrapper of the schedule search")
    lp.add_argument("--n", help="comma list of n (default 2048,4096,8192)")
    lp.add_argument("--cells", metavar="K:C,...", help="cells, message bits K : claim C (CMake MSG_BITS : P_FAIL_CLAIM; "
                                                       "default 3:-100,4:-94,4:-100)")
    lp.add_argument("--items", help="plan items the rows combine: 1, 3, 4b, 4c (default 1,3,4b; 1 is required; 4c: two keys "
                                    "with a smaller h at the floor sigma_min)")
    lp.add_argument("--margin", type=float, default=2.0, help="bits between claim and target (default 2, the C++ rule)")
    lp.add_argument("--kappa", type=float, help="lookup tables read in sums of kappa outputs (CMake LUT_KAPPA; default 1)")
    lp.add_argument("--s2", help="4b noise variances of the search: 8 (VAR8) and the 4b candidates 16, 32, 64, 128 "
                                 "(default 8,16,32,64; 128 is experimental), each only where s2 <= 2p^2")
    lp.add_argument("--acc-q", action="append", metavar="S2=Q",
                    help="Q for noise variance S2 (repeatable, e.g. 64=209651713, an estimator's answer): the rows at that "
                         "s2 use it (the re-derivation of the Phase-B lines, plan C20)")
    lp.add_argument("--qbits", metavar="B,B,B", help="KS_QBITS for n = 2048, 4096, 8192 (default 26,27,27, the R4-1 presets)")
    lp.add_argument("--unit-costs", action="append", metavar="NAME|FILE",
                    help="the one unit-cost set of the ranking: a preset (" + ", ".join(UNIT_COSTS)
                         + ") or a JSON file (default hexl-vm, the default back end)")
    lp.add_argument("--blocks", choices=BLOCK_MODES, help="current (S4a: exact K = 4 layers with L <= L_Q on blocks; "
                                                          "default) or all (S4b)")
    lp.add_argument("--L", default=",".join(map(str, LUT_LS)), help="digit counts L of the E<L> / A<L> gadgets (default "
                                                                    "3,4,5,6,7,8)")
    lp.add_argument("--max-k", type=int, default=3, help="largest middle-layer k: 3 (default) or 2")
    lp.add_argument("--h", type=int, help="4c rows: Hamming weight (default 35 / 26 / 23 for n = 2048 / 4096 / 8192)")
    lp.add_argument("--lpos", type=int, help="4c rows: position bits l_pos (default the set's)")
    lp.add_argument("--qsigma-bits", type=int, help="4c rows: the floor sigma_min = max(1, q/2^b) (CMake "
                                                    "TWO_KEY_QSIGMA_BITS, 8..22; default 15)")
    lp.add_argument("--top", type=int, default=1, help="rows per item subset (default 1)")
    lp.add_argument("--json", action="store_true")
    lp.add_argument("--cmake", action="store_true", help="print the cmake line of every row (default: Phase A, Phase B "
                                                         "and the 4c rows)")
    lp.set_defaults(func=cmd_lutpresets)

    av = sub.add_parser("accvar", help="R4-4 4b: DvW fit, candidate Q per noise variance s2 > 8 and their kernel "
                                       "limits (not a security estimate)")
    av.add_argument("--s2", default="16,32,64,128",
                    help="comma list of noise variances, each a candidate's (default 16,32,64,128; 0.5..8: P1 presets)")
    av.add_argument("--json", action="store_true", help="machine-readable output")
    av.set_defaults(func=cmd_accvar)

    st = sub.add_parser("selftest", help="internal consistency checks")
    st.add_argument("--param-h", help="check the R4-1 Q' table of this Param.h (default include/Param.h)")
    st.set_defaults(func=cmd_selftest)
    return ap


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if getattr(args, "param_h", None):
            set_param_h(args.param_h)     # R4-1: the Q' table comes from the same Param.h
        return args.func(args)
    except BrokenPipeError:          # output piped into head & co.
        sys.stderr.close()
        return 0
    except (ValueError, OSError, ArithmeticError) as e:     # invalid input: argparse-style message, exit 2
        msg = f"{e.filename}: {e.strerror}" if isinstance(e, OSError) and e.strerror and e.filename else str(e)
        print(f"{parser.prog} {args.cmd}: error: {msg}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

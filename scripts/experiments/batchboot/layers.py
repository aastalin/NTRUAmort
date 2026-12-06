"""Count BatchBoot EMPmul layers per batch (one layer = one base-4 digit = 2 forward FFTs,
2 inverse FFTs and 16 Hadamard products per slot) for three structures:

  var    the published artifact: its key generator and only the digits each secret gap needs
         (src/function.c:161-175, src/batchBoot_fullCase.c:166-186);
  fixed  what `bb_fair fixed` runs: the artifact's keys, d_gap = digits4(bound-1) digits for the
         first position and every gap, d_end = digits4(h*(bound-1)) for the last term
         (bb_fair.c); the total still varies with the number of distinct positions;
  ring   keys spread over the whole ring: uniform weight-h support conditioned on first
         position and every gap < R, ceil(log4 R) digits per term and ceil(log4 n) for the last
         term. This is a model: the artifact's EMPmul needs 3*4^i < n, so a ceil(log4 n)-digit
         term does not run at n=2048 without changing the top layer.

The acceptance probability of the ring keys is counted exactly (no sampling).
Our own model of the artifact's code; nothing from the artifact is executed. Standard library only.
"""
import math
import random
from math import comb, log2

SETS = {'Boot2': (2048, 39, 16), 'Boot4': (2048, 42, 16), 'Boot6': (4096, 33, 64), 'Boot8': (4096, 34, 64)}


def digits4(v):
    d = 0
    while v > 0:
        d += 1
        v >>= 2
    return d


def artifact_key(n, h, bound, rng):
    """Same law as trlwe_new_binary_key_with_hw_balance: cumulative gaps uniform in [0, bound)."""
    pos, s = 0, set()
    for _ in range(h):
        pos += rng.randrange(bound)
        s.add(pos)
    return sorted(s)


def layers_var(p):
    """Artifact: diff[0] = first position, diff[i] = gaps, last term = last position."""
    diffs = [p[0]] + [p[i] - p[i - 1] for i in range(1, len(p))] + [p[-1]]
    return sum(digits4(d) for d in diffs)


def layers_fixed(p, h, bound):
    """bb_fair fixed: d_gap digits for the first position and each gap, d_end for the last term."""
    return digits4(bound - 1) * len(p) + digits4(h * (bound - 1))


def accept_log2(n, h, R):
    """Exact log2 Pr[first position < R and all h-1 internal gaps < R] for a uniform weight-h subset."""
    comp = [0] * n          # comp[s]: ways to write span s as h-1 gaps in [1, R-1]
    comp[0] = 1
    for _ in range(h - 1):
        pre = [0] * (n + 1)
        for i in range(n):
            pre[i + 1] = pre[i] + comp[i]
        comp = [pre[s] - pre[max(0, s - (R - 1))] if s >= 1 else 0 for s in range(n)]
    total = sum(comp[s] * max(0, min(R, n - s)) for s in range(n) if comp[s])
    return log2(total) - log2(comb(n, h)) if total else float('-inf')


def main():
    rng = random.Random(1)
    print("Artifact keys (4,000 keys per set)")
    print("set    n     h  bound | distinct pos  max pos (mean/max) | var layers | fixed layers: mean, max, 99.8% band")
    var_mean = {}
    for name, (n, h, b) in SETS.items():
        U, S, V, F = [], [], [], []
        for _ in range(4000):
            p = artifact_key(n, h, b, rng)
            U.append(len(p)); S.append(p[-1]); V.append(layers_var(p)); F.append(layers_fixed(p, h, b))
        F.sort()
        lo, hi = F[int(0.001 * len(F))], F[int(0.999 * len(F)) - 1]
        var_mean[name] = sum(V) / len(V)
        print(f"{name} {n:5d} {h:3d} {b:5d} | {sum(U)/len(U):6.1f}       {sum(S)/len(S):7.1f}/{max(S):5d}     |"
              f" {var_mean[name]:7.1f}    | {sum(F)/len(F):6.1f}, {max(F)}, {lo}-{hi}"
              f"  (closed-form mean {digits4(b-1)*(h-(h-1)/b)+digits4(h*(b-1)):.2f})")
    print()
    print("Keys over the whole ring (first position and gaps < R; exact acceptance)")
    print("set     R   delta(bits)  digits/term  ring layers  ring / artifact var")
    for name, (n, h, b) in SETS.items():
        for R in (64, 128, 256):
            lg = accept_log2(n, h, R)
            d = math.ceil(log2(R) / 2)
            ring = d * h + math.ceil(log2(n) / 2)
            print(f"{name} {R:5d}   {-lg:8.2f}       {d}          {ring:5d}       x{ring/var_mean[name]:.2f}")


if __name__ == "__main__":
    main()

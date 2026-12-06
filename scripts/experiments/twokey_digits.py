#!/usr/bin/env python3
# P3-A: why the base-2 switch uses NAF digits (docs/IMPROVEMENTS.md, section 3 P3-A and section 6
# item 10). Simulates the switch error sum_l d_l * e_l for one key and several ciphertexts, with
# the balanced base-2 digits {-1, 0} (mean -1/2) and with NAF digits {-1, 0, 1} (mean 0), and
# prints the per-key rms against the model. Needs numpy (unlike scripts/noise_model.py).
import numpy as np
rng = np.random.default_rng(1)
n, q, sigma = 2048, 946177, 40.0
L = 20
def negacyclic(a, b):
    # a, b int64 arrays of length n; returns a*b mod (X^n+1) exactly as int64 (small values)
    full = np.convolve(a, b)
    res = full[:n].copy()
    res[:len(full)-n] -= full[n:]
    return res
def std_digits(x):
    off = (1 << L) - 1
    y = (x + off % q) % q
    return [((y >> l) & 1) - 1 for l in range(L)]
def naf_digits(x):
    xs = np.where(x > q // 2, x - q, x).astype(np.int64)
    ds = []
    for l in range(L + 1):
        odd = (xs & 1) == 1
        d = np.where(odd, 2 - np.mod(xs, 4), 0)
        xs = (xs - d) // 2
        ds.append(d)
    assert np.all(xs == 0)
    return ds
for name, fn in (("standard {-1,0}", std_digits), ("NAF {-1,0,1}", naf_digits)):
    for key in range(3):
        e = [np.rint(rng.normal(0, sigma, n)).astype(np.int64) for _ in range(L + 1)]
        errs = []
        for t in range(6):
            x = rng.integers(0, q, n)
            ds = fn(x)
            err = sum(negacyclic(ds[l], e[l]) for l in range(len(ds)))
            errs.append(err)
        errs = np.array(errs, dtype=np.float64)
        m2 = np.mean(np.array([np.mean(np.array(ds_)**2) for ds_ in fn(rng.integers(0, q, n))]))
        rms = np.sqrt(np.mean(errs**2))
        mean_i = errs.mean(axis=0)
        print(f"{name:16s} key {key}: rms {rms:8.1f}  rms of per-slot mean {np.sqrt(np.mean(mean_i**2)):8.1f}  "
              f"model(gamma2=0.5) {np.sqrt(n*L*0.5)*sigma:8.1f}  model(sum E[d^2]) {np.sqrt(n*m2*len(fn(np.array([1]))))*sigma:8.1f}")

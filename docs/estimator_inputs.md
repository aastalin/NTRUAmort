<!-- 由 python3 scripts/noise_model.py estimator-inputs 產生：必修項目 2、3、P3-A、R4-1（S4、σ_e = 1 的 f_s）與 R4-4（S5：ς² > 8 的 accumulator 和 f' 的 LWE view；σ_e = σ_min = q/2^15 的 f_s）要用的輸入與紀錄樣板。用原版 estimator 跑完後，把結果填進第 4 節的表格；R4-1 的結果填進第 5.4 節，R4-4 的填進第 6.3、7.3 節。這裡沒有任何安全估算：ς² > 8 的 Q 是從 DvW 擬合外推的，沒有估算過。 -->

# Estimator inputs (NOTHING is estimated by this script)

Run every snippet with the ORIGINAL tools and record the outputs with the template in section 4:
* DvW estimator: `estimator.sage` of https://github.com/WvanWoerden/NTRUFatigue (Sage), unmodified.
* Lattice Estimator: https://github.com/malb/lattice-estimator (Sage).
The doc's beta values came from a Python port of the DvW estimator; they are listed for comparison only.

Input rule (doc, 必修 item 3): feed the NARROWER of key and noise.
* accumulator ring: the noise variance s2. f_Q = 1 + 4f' has variance 8 >= s2, and any two EncV rows
  give h_a * h_b^-1, an NTRU instance whose two halves are both noise (doc P1).
* base ring: the sparse-key variance h/n (narrower than the ternary noise variance 0.5).

## 1. DvW estimator (Sage)

```sage
load("estimator.sage")   # NTRUFatigue/estimator/estimator.sage
# accumulator ring: N = 1024, lattice dimension 2048; requirement beta >= 335
combined_attack_prob(925697, 1024, 0.5, ntru="circulant", fixed_tours=8)   # s2=0.5 ternary (current); doc (port): beta 335.3
combined_attack_prob(5308417, 1024, 2.0, ntru="circulant", fixed_tours=8)   # s2=2 uniform {-2..2}; doc (port): beta 335.1
combined_attack_prob(11778049, 1024, 4.0, ntru="circulant", fixed_tours=8)   # s2=4 uniform {-3..3}; doc (port): beta 335.6
combined_attack_prob(25417729, 1024, 8.0, ntru="circulant", fixed_tours=8)   # s2=8 centered binomial, 16 pairs; doc (port): beta 335.1
# base ring: input = sparse-key variance h/n
combined_attack_prob(796673, 1024, 0.076171875, ntru="circulant", fixed_tours=8)   # n=1024 h=78; doc estimate beta ~208-260 (91-106 bits): below 128
combined_attack_prob(946177, 2048, 0.0224609375, ntru="circulant", fixed_tours=8)   # n=2048 h=46; doc: beta >= 471
combined_attack_prob(1892353, 4096, 0.0078125, ntru="circulant", fixed_tours=8)   # n=4096 h=32
combined_attack_prob(5767169, 8192, 0.003173828125, ntru="circulant", fixed_tours=8)   # n=8192 h=26
# sensitivity to the scaling of the two halves: rescaling the key half to the noise width is
# equivalent (for key recovery) to an isotropic instance with variance sqrt(h/n * 0.5):
# combined_attack_prob(796673, 1024, 0.19515618744994995, ntru="circulant", fixed_tours=8)   # n=1024 balanced scaling
# combined_attack_prob(946177, 2048, 0.10597390598633231, ntru="circulant", fixed_tours=8)   # n=2048 balanced scaling
# combined_attack_prob(1892353, 4096, 0.0625, ntru="circulant", fixed_tours=8)   # n=4096 balanced scaling
# combined_attack_prob(5767169, 8192, 0.03983608994994363, ntru="circulant", fixed_tours=8)   # n=8192 balanced scaling
```

## 2. Lattice Estimator (Sage), base ring as LWE

Secret: sparse ternary of weight h, modelled (as usual) by ND.SparseTernary with exactly h/2 entries +1
and h/2 entries -1. NOTE: this differs from the C++ sampler (include/Util.h generate_sparse_ternary),
which gives each of the h nonzero coefficients an independent uniform sign, so the number of +1 entries
is Binomial(h, 1/2) rather than exactly h/2. Both have coefficient variance h/n; the C++ key space
C(n,h)*2^h is larger than the modelled C(n,h)*C(h,h/2). Record this modelling choice with lambda0.
Error: ternary with P(0) = 1/2, i.e. variance 0.5 = CenteredBinomial(1); m = n samples.
lambda0 = log2(rop) of the cheapest attack.
The doc requires lambda0 - delta >= 128 with the exact delta of section 4. ND.SparseTernary changed its
positional argument order between versions, so keywords are used.

```sage
from estimator import *
base_1024 = LWE.Parameters(n=1024, q=796673, Xs=ND.SparseTernary(n=1024, p=39, m=39), Xe=ND.CenteredBinomial(1), m=1024, tag="ntru-amort-base-n1024-h78")
LWE.estimate(base_1024)
base_2048 = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=23, m=23), Xe=ND.CenteredBinomial(1), m=2048, tag="ntru-amort-base-n2048-h46")
LWE.estimate(base_2048)
base_4096 = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=16, m=16), Xe=ND.CenteredBinomial(1), m=4096, tag="ntru-amort-base-n4096-h32")
LWE.estimate(base_4096)
base_8192 = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=13, m=13), Xe=ND.CenteredBinomial(1), m=8192, tag="ntru-amort-base-n8192-h26")
LWE.estimate(base_8192)
```

## 3. P3-A two keys: inputs for the dense user key F and the sparse key f_s

With -DTWO_KEY=ON the users' ciphertexts, evk and the external KSK are under a dense ternary F, sampled
like the noise (P(0) = 1/2, variance 0.5), so key and noise have the same width. The sparse key f_s only
appears in K_l = (e_l + 2^l F) / f_s, l < L = bit_width(q-1): K_0 is an NTRU sample with secret f_s and
error e_0 + F (variance sigma_e^2 + 1/2); K_l - 2 K_(l-1) = (e_l - 2 e_(l-1)) / f_s adds L-1 more ring
samples with error sigma_e sqrt 5. So record two Lattice Estimator runs per set: K_0 alone (m = n, error
sigma_e) and a conservative bound giving the attacker all L n samples at the smallest error (m = L n,
error sigma_e). sigma_e below is the largest value keeping the predicted p_fail at 2^-64 for the VAR8
accumulator on the P0 path (scripts/noise_model.py twokey; the C++ report prints the value of each
build). e_l are rounded Gaussians.

```sage
load("estimator.sage")   # DvW
combined_attack_prob(946177, 2048, 0.5, ntru="circulant", fixed_tours=8)   # n=2048: user key F (ternary, P(0)=1/2) and its noise: both 0.5
combined_attack_prob(1892353, 4096, 0.5, ntru="circulant", fixed_tours=8)   # n=4096: user key F (ternary, P(0)=1/2) and its noise: both 0.5
combined_attack_prob(5767169, 8192, 0.5, ntru="circulant", fixed_tours=8)   # n=8192: user key F (ternary, P(0)=1/2) and its noise: both 0.5
combined_attack_prob(946177, 2048, 0.0224609375, ntru="circulant", fixed_tours=8)   # n=2048: f_s weight h=46 (key h/n narrower than sigma_e^2 + 1/2 = 5149)
combined_attack_prob(946177, 2048, 0.01708984375, ntru="circulant", fixed_tours=8)   # n=2048: f_s weight h=35 (key h/n narrower than sigma_e^2 + 1/2 = 5836)
combined_attack_prob(1892353, 4096, 0.0078125, ntru="circulant", fixed_tours=8)   # n=4096: f_s weight h=32 (key h/n narrower than sigma_e^2 + 1/2 = 14561)
combined_attack_prob(1892353, 4096, 0.00634765625, ntru="circulant", fixed_tours=8)   # n=4096: f_s weight h=26 (key h/n narrower than sigma_e^2 + 1/2 = 15453)
combined_attack_prob(5767169, 8192, 0.003173828125, ntru="circulant", fixed_tours=8)   # n=8192: f_s weight h=26 (key h/n narrower than sigma_e^2 + 1/2 = 57136)
combined_attack_prob(5767169, 8192, 0.0028076171875, ntru="circulant", fixed_tours=8)   # n=8192: f_s weight h=23 (key h/n narrower than sigma_e^2 + 1/2 = 59275)
from estimator import *   # Lattice Estimator
fs_2048_h46 = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=23, m=23), Xe=ND.DiscreteGaussian(stddev=71.76), m=2048, tag="ntru-amort-twokey-fs-n2048-h46-K0")
LWE.estimate(fs_2048_h46)   # K_0 alone; sigma_e = 71.76 = 2^6.17, q/sigma_e = 2^13.69
fs_2048_h46_all = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=23, m=23), Xe=ND.DiscreteGaussian(stddev=71.76), m=40960, tag="ntru-amort-twokey-fs-n2048-h46-all")
LWE.estimate(fs_2048_h46_all)   # conservative: all L=20 ring samples at the smallest error
fs_2048_h35 = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=17, m=18), Xe=ND.DiscreteGaussian(stddev=76.39), m=2048, tag="ntru-amort-twokey-fs-n2048-h35-K0")
LWE.estimate(fs_2048_h35)   # K_0 alone; sigma_e = 76.39 = 2^6.26, q/sigma_e = 2^13.60
fs_2048_h35_all = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=17, m=18), Xe=ND.DiscreteGaussian(stddev=76.39), m=40960, tag="ntru-amort-twokey-fs-n2048-h35-all")
LWE.estimate(fs_2048_h35_all)   # conservative: all L=20 ring samples at the smallest error
fs_4096_h32 = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=16, m=16), Xe=ND.DiscreteGaussian(stddev=120.67), m=4096, tag="ntru-amort-twokey-fs-n4096-h32-K0")
LWE.estimate(fs_4096_h32)   # K_0 alone; sigma_e = 120.67 = 2^6.91, q/sigma_e = 2^13.94
fs_4096_h32_all = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=16, m=16), Xe=ND.DiscreteGaussian(stddev=120.67), m=86016, tag="ntru-amort-twokey-fs-n4096-h32-all")
LWE.estimate(fs_4096_h32_all)   # conservative: all L=21 ring samples at the smallest error
fs_4096_h26 = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=124.31), m=4096, tag="ntru-amort-twokey-fs-n4096-h26-K0")
LWE.estimate(fs_4096_h26)   # K_0 alone; sigma_e = 124.31 = 2^6.96, q/sigma_e = 2^13.89
fs_4096_h26_all = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=124.31), m=86016, tag="ntru-amort-twokey-fs-n4096-h26-all")
LWE.estimate(fs_4096_h26_all)   # conservative: all L=21 ring samples at the smallest error
fs_8192_h26 = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=239.03), m=8192, tag="ntru-amort-twokey-fs-n8192-h26-K0")
LWE.estimate(fs_8192_h26)   # K_0 alone; sigma_e = 239.03 = 2^7.90, q/sigma_e = 2^14.56
fs_8192_h26_all = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=239.03), m=188416, tag="ntru-amort-twokey-fs-n8192-h26-all")
LWE.estimate(fs_8192_h26_all)   # conservative: all L=23 ring samples at the smallest error
fs_8192_h23 = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=11, m=12), Xe=ND.DiscreteGaussian(stddev=243.46), m=8192, tag="ntru-amort-twokey-fs-n8192-h23-K0")
LWE.estimate(fs_8192_h23)   # K_0 alone; sigma_e = 243.46 = 2^7.93, q/sigma_e = 2^14.53
fs_8192_h23_all = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=11, m=12), Xe=ND.DiscreteGaussian(stddev=243.46), m=188416, tag="ntru-amort-twokey-fs-n8192-h23-all")
LWE.estimate(fs_8192_h23_all)   # conservative: all L=23 ring samples at the smallest error
```

## 4. Record template (fill every ____ from the original tools)

| set                     | ring              | ring degree | lattice dim | modulus    | log2 mod | input variance                     | scaling                                  | beta (original Sage) | P[DSD first] | lambda0 (Lattice Est.)      | delta (exact, this script) | lambda0 - delta | tool commit / date |
|-------------------------|-------------------|-------------|-------------|------------|----------|------------------------------------|------------------------------------------|----------------------|--------------|-----------------------------|----------------------------|-----------------|--------------------|
| acc s2=0.5              | accumulator       | 1024        | 2048        | 925,697    | 19.82    | 0.5 (noise s2; key var 8)          | none: both halves noise                  | ____ (port 335.3)    | ____         | n/a                         | n/a                        | n/a             | ____               |
| acc s2=2                | accumulator       | 1024        | 2048        | 5,308,417  | 22.34    | 2 (noise s2; key var 8)            | none: both halves noise                  | ____ (port 335.1)    | ____         | n/a                         | n/a                        | n/a             | ____               |
| acc s2=4                | accumulator       | 1024        | 2048        | 11,778,049 | 23.49    | 4 (noise s2; key var 8)            | none: both halves noise                  | ____ (port 335.6)    | ____         | n/a                         | n/a                        | n/a             | ____               |
| acc s2=8                | accumulator       | 1024        | 2048        | 25,417,729 | 24.60    | 8 (noise s2; key var 8)            | none: both halves noise                  | ____ (port 335.1)    | ____         | n/a                         | n/a                        | n/a             | ____               |
| paper n=1024            | base              | 1024        | 2048        | 796,673    | 19.60    | 0.07617 (h/n=78/1024; noise 0.5)   | narrower side (key), halves not rescaled | ____                 | ____         | ____                        | 0.700 (R_pos=2^6)          | ____            | ____               |
| paper n=2048            | base              | 2048        | 4096        | 946,177    | 19.85    | 0.02246 (h/n=46/2048; noise 0.5)   | narrower side (key), halves not rescaled | ____                 | ____         | ____                        | 4.829 (R_pos=2^7)          | ____            | ____               |
| paper n=4096            | base              | 4096        | 8192        | 1,892,353  | 20.85    | 0.00781 (h/n=32/4096; noise 0.5)   | narrower side (key), halves not rescaled | ____                 | ____         | ____                        | 0.724 (R_pos=2^9)          | ____            | ____               |
| paper n=8192            | base              | 8192        | 16384       | 5,767,169  | 22.46    | 0.00317 (h/n=26/8192; noise 0.5)   | narrower side (key), halves not rescaled | ____                 | ____         | ____                        | 1.457 (R_pos=2^10)         | ____            | ____               |
| two-key F n=2048        | base (user key F) | 2048        | 4096        | 946,177    | 19.85    | 0.5 (F and noise both P(0)=1/2)    | none: halves alike                       | ____                 | ____         | n/a                         | n/a                        | n/a             | ____               |
| two-key F n=4096        | base (user key F) | 4096        | 8192        | 1,892,353  | 20.85    | 0.5 (F and noise both P(0)=1/2)    | none: halves alike                       | ____                 | ____         | n/a                         | n/a                        | n/a             | ____               |
| two-key F n=8192        | base (user key F) | 8192        | 16384       | 5,767,169  | 22.46    | 0.5 (F and noise both P(0)=1/2)    | none: halves alike                       | ____                 | ____         | n/a                         | n/a                        | n/a             | ____               |
| two-key f_s n=2048 h=46 | base (sparse key) | 2048        | 4096        | 946,177    | 19.85    | 0.02246 (h/n; error sigma_e=71.8)  | narrower side (key), halves not rescaled | ____                 | ____         | ____ (K_0) / ____ (all K_l) | 4.829 (R_pos=2^7)          | ____            | ____               |
| two-key f_s n=2048 h=35 | base (sparse key) | 2048        | 4096        | 946,177    | 19.85    | 0.01709 (h/n; error sigma_e=76.4)  | narrower side (key), halves not rescaled | ____                 | ____         | ____ (K_0) / ____ (all K_l) | 9.444 (R_pos=2^7)          | ____            | ____               |
| two-key f_s n=4096 h=32 | base (sparse key) | 4096        | 8192        | 1,892,353  | 20.85    | 0.00781 (h/n; error sigma_e=120.7) | narrower side (key), halves not rescaled | ____                 | ____         | ____ (K_0) / ____ (all K_l) | 0.724 (R_pos=2^9)          | ____            | ____               |
| two-key f_s n=4096 h=26 | base (sparse key) | 4096        | 8192        | 1,892,353  | 20.85    | 0.00635 (h/n; error sigma_e=124.3) | narrower side (key), halves not rescaled | ____                 | ____         | ____ (K_0) / ____ (all K_l) | 1.453 (R_pos=2^9)          | ____            | ____               |
| two-key f_s n=8192 h=26 | base (sparse key) | 8192        | 16384       | 5,767,169  | 22.46    | 0.00317 (h/n; error sigma_e=239.0) | narrower side (key), halves not rescaled | ____                 | ____         | ____ (K_0) / ____ (all K_l) | 1.457 (R_pos=2^10)         | ____            | ____               |
| two-key f_s n=8192 h=23 | base (sparse key) | 8192        | 16384       | 5,767,169  | 22.46    | 0.00281 (h/n; error sigma_e=243.5) | narrower side (key), halves not rescaled | ____                 | ____         | ____ (K_0) / ____ (all K_l) | 2.071 (R_pos=2^10)         | ____            | ____               |

## 5. R4-1 raised KS: S4

With -DTWO_KEY=ON -DKS_QBITS=b the external key switch runs at Q' = ks_mod_for_bits(b) of include/Param.h,
the largest prime = 1 mod 2^14 below 2^b (b = 22..30), under the dense user key F:
KSK_ij = (e_ij + g'_j f_Q[i]) F^-1 mod Q' (i < N, j < l'). This is a new NTRU instance, S4: dimension n,
modulus Q', key F ternary with P(0) = 1/2 (variance 0.5), error e_ij of the same distribution, N l' ring
samples. Rows with f_Q[i] = 0 are e/F; the ratio of two rows is e_a/e_b. DvW input: the narrower of key and
error, 0.5. Lattice Estimator: LWE with secret F = CenteredBinomial(1) and error CenteredBinomial(1). The users'
ciphertexts and evk under F stay at q (the "two-key F" rows of section 3).
Gate: the R4-1 presets (n=2048: KS_QBITS=26 with the gadget (64, 3, 8); n=4096 / 8192: KS_QBITS=27 with the
default gadget (256, 2, 11); docs/IMPROVEMENTS.md) may be claimed only after 5.1-5.3 pass with the ORIGINAL
tools: DvW beta >= 331 / 328 / 324 for n = 2048 / 4096 / 8192 (lattice dimension 2n, the TCHES Table 4 cost
model), lambda0 >= 128 for S4 and lambda0 - delta >= 128 for f_s in the Lattice Estimator. Run n=2048 first:
it is the only n whose Q' may be near the DvW boundary. Record the outputs in 5.4.
Not covered by any estimator (state them as assumptions): the key cycle F -> f_s -> f_Q -> F (circular/KDM
security; the two-key mode already has it, R4-1 moves only the f_Q -> F edge to Q'); F used at two moduli
(q for users and evk, Q' for the KSK) taken as separate instances; the multi-sample lattice of several KSK rows.

### 5.1 DvW estimator: S4 for every b of the table

```sage
load("estimator.sage")   # NTRUFatigue/estimator/estimator.sage (DvW), unmodified
# S4: dense user key F (ternary, P(0)=1/2, variance 1/2) and external-KSK error (same distribution) at Q'.
# Input = the narrower of key and error = 0.5. Requirement: beta >= 331 / 328 / 324 (lattice dim 4096 / 8192 / 16384).
# presets: n=2048 KS_QBITS=26, n=4096 KS_QBITS=27, n=8192 KS_QBITS=27; run n=2048 first
combined_attack_prob(4079617, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=22 (log2 Q'=21.960)
combined_attack_prob(8273921, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=23 (log2 Q'=22.980)
combined_attack_prob(16760833, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=24 (log2 Q'=23.999)
combined_attack_prob(33538049, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=25 (log2 Q'=24.999)
combined_attack_prob(67043329, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=26 (log2 Q'=25.999)
combined_attack_prob(133857281, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=27 (log2 Q'=26.996)
combined_attack_prob(268369921, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=28 (log2 Q'=28.000)
combined_attack_prob(536690689, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=29 (log2 Q'=29.000)
combined_attack_prob(1073692673, 2048, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=30 (log2 Q'=30.000)
combined_attack_prob(4079617, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=22 (log2 Q'=21.960)
combined_attack_prob(8273921, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=23 (log2 Q'=22.980)
combined_attack_prob(16760833, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=24 (log2 Q'=23.999)
combined_attack_prob(33538049, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=25 (log2 Q'=24.999)
combined_attack_prob(67043329, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=26 (log2 Q'=25.999)
combined_attack_prob(133857281, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=27 (log2 Q'=26.996)
combined_attack_prob(268369921, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=28 (log2 Q'=28.000)
combined_attack_prob(536690689, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=29 (log2 Q'=29.000)
combined_attack_prob(1073692673, 4096, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=4096 KS_QBITS=30 (log2 Q'=30.000)
combined_attack_prob(4079617, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=22 (log2 Q'=21.960)
#   no need to run the line above: Q' <= q = 5767169 at n=8192, so CMake, set_ks_modulus() and noise_model.py refuse KS_QBITS=22 there
combined_attack_prob(8273921, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=23 (log2 Q'=22.980)
combined_attack_prob(16760833, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=24 (log2 Q'=23.999)
combined_attack_prob(33538049, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=25 (log2 Q'=24.999)
combined_attack_prob(67043329, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=26 (log2 Q'=25.999)
combined_attack_prob(133857281, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=27 (log2 Q'=26.996)
combined_attack_prob(268369921, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=28 (log2 Q'=28.000)
combined_attack_prob(536690689, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=29 (log2 Q'=29.000)
combined_attack_prob(1073692673, 8192, 0.5, ntru="circulant", fixed_tours=8)   # S4 n=8192 KS_QBITS=30 (log2 Q'=30.000)
# contingency (TWO_KEY_DIST=CBD<eta>: F and KSK error both variance eta/2), n=2048 only; only if S4 fails at
# n=2048 (design_ks 5.4); TWO_KEY_DIST is not implemented
combined_attack_prob(67043329, 2048, 2.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=26, variance 2.0
combined_attack_prob(133857281, 2048, 2.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=27, variance 2.0
combined_attack_prob(268369921, 2048, 2.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=28, variance 2.0
combined_attack_prob(536690689, 2048, 2.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=29, variance 2.0
combined_attack_prob(1073692673, 2048, 2.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=30, variance 2.0
combined_attack_prob(67043329, 2048, 8.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=26, variance 8.0
combined_attack_prob(133857281, 2048, 8.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=27, variance 8.0
combined_attack_prob(268369921, 2048, 8.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=28, variance 8.0
combined_attack_prob(536690689, 2048, 8.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=29, variance 8.0
combined_attack_prob(1073692673, 2048, 8.0, ntru="circulant", fixed_tours=8)   # S4 n=2048 KS_QBITS=30, variance 8.0
```

### 5.2 Lattice Estimator: S4 as LWE

m = 2n, and m = N l'_max n with l'_max = 4: every KSK row of the longest gadget CMake accepts at
Q' (the 3- and 4-bit lookup tables may use l' = 3-4 at the same Q', critique F9).

```sage
from estimator import *   # Lattice Estimator: S4 as LWE (secret F, error e; rows with f_Q[i] = 0 have b = 0)
S4_2048_b26 = LWE.Parameters(n=2048, q=67043329, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=4096, tag="ntru-amort-r4-S4-n2048-b26")
LWE.estimate(S4_2048_b26)
S4_2048_b26_all = LWE.Parameters(n=2048, q=67043329, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=8388608, tag="ntru-amort-r4-S4-n2048-b26-all")
LWE.estimate(S4_2048_b26_all)   # conservative: every KSK row of a gadget with l' = 4 (N l' = 4096 ring samples)
S4_2048_b28 = LWE.Parameters(n=2048, q=268369921, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=4096, tag="ntru-amort-r4-S4-n2048-b28")
LWE.estimate(S4_2048_b28)
S4_2048_b28_all = LWE.Parameters(n=2048, q=268369921, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=8388608, tag="ntru-amort-r4-S4-n2048-b28-all")
LWE.estimate(S4_2048_b28_all)   # conservative: every KSK row of a gadget with l' = 4 (N l' = 4096 ring samples)
S4_4096_b27 = LWE.Parameters(n=4096, q=133857281, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=8192, tag="ntru-amort-r4-S4-n4096-b27")
LWE.estimate(S4_4096_b27)
S4_4096_b27_all = LWE.Parameters(n=4096, q=133857281, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=16777216, tag="ntru-amort-r4-S4-n4096-b27-all")
LWE.estimate(S4_4096_b27_all)   # conservative: every KSK row of a gadget with l' = 4 (N l' = 4096 ring samples)
S4_8192_b27 = LWE.Parameters(n=8192, q=133857281, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=16384, tag="ntru-amort-r4-S4-n8192-b27")
LWE.estimate(S4_8192_b27)
S4_8192_b27_all = LWE.Parameters(n=8192, q=133857281, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=33554432, tag="ntru-amort-r4-S4-n8192-b27-all")
LWE.estimate(S4_8192_b27_all)   # conservative: every KSK row of a gadget with l' = 4 (N l' = 4096 ring samples)
```

### 5.3 f_s at the floor sigma_e = 1

Every R4 preset is a two-key build whose sigma_e is tuned (the largest within P_FAIL_CLAIM - 2), so f_s is
recorded once per n at sigma_e = 1, the floor setup_two_key() enforces: the attacks the Lattice Estimator
models do not get easier with a larger error [Inf], so one run per n covers every preset (plan C4). h is the
paper weight. K_0 alone (m = n) and all L = bit_width(q-1) ring samples (m = L n), both at error stddev
sigma_e = 1 (conservative: K_0's error e_0 + F has variance sigma_e^2 + 1/2, the differences K_l - 2 K_(l-1)
have 5 sigma_e^2). The DvW input min(h/n, sigma_e^2 + 1/2) = h/n does not depend on sigma_e: the base-ring
lines of section 1 cover f_s.

```sage
from estimator import *   # Lattice Estimator
fs_2048_h46_floor = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=23, m=23), Xe=ND.DiscreteGaussian(stddev=1.0), m=2048, tag="ntru-amort-r4-fs-n2048-h46-floor-K0")
LWE.estimate(fs_2048_h46_floor)   # K_0 alone; sigma_e = 1, q/sigma_e = 2^19.85
fs_2048_h46_floor_all = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=23, m=23), Xe=ND.DiscreteGaussian(stddev=1.0), m=40960, tag="ntru-amort-r4-fs-n2048-h46-floor-all")
LWE.estimate(fs_2048_h46_floor_all)   # conservative: all L=20 ring samples at the smallest error
fs_4096_h32_floor = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=16, m=16), Xe=ND.DiscreteGaussian(stddev=1.0), m=4096, tag="ntru-amort-r4-fs-n4096-h32-floor-K0")
LWE.estimate(fs_4096_h32_floor)   # K_0 alone; sigma_e = 1, q/sigma_e = 2^20.85
fs_4096_h32_floor_all = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=16, m=16), Xe=ND.DiscreteGaussian(stddev=1.0), m=86016, tag="ntru-amort-r4-fs-n4096-h32-floor-all")
LWE.estimate(fs_4096_h32_floor_all)   # conservative: all L=21 ring samples at the smallest error
fs_8192_h26_floor = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=1.0), m=8192, tag="ntru-amort-r4-fs-n8192-h26-floor-K0")
LWE.estimate(fs_8192_h26_floor)   # K_0 alone; sigma_e = 1, q/sigma_e = 2^22.46
fs_8192_h26_floor_all = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=1.0), m=188416, tag="ntru-amort-r4-fs-n8192-h26-floor-all")
LWE.estimate(fs_8192_h26_floor_all)   # conservative: all L=23 ring samples at the smallest error
```

### 5.4 Record template (fill every ____ from the original tools)

| set                     | ring                   | ring degree | lattice dim | modulus     | log2 mod | input variance                 | scaling                                  | beta (original Sage) | P[DSD first] | lambda0 (Lattice Est.)      | delta (exact, this script) | lambda0 - delta           | tool commit / date |
|-------------------------|------------------------|-------------|-------------|-------------|----------|--------------------------------|------------------------------------------|----------------------|--------------|-----------------------------|----------------------------|---------------------------|--------------------|
| S4 n=2048 b=26 (preset) | KSK at Q' (user key F) | 2048        | 4096        | 67,043,329  | 25.999   | 0.5 (F and e both P(0)=1/2)    | none: halves alike                       | ____ (need >= 331)   | ____         | ____ (m=2n) / ____ (all)    | n/a                        | n/a (need lambda0 >= 128) | ____               |
| S4 n=2048 b=28          | KSK at Q' (user key F) | 2048        | 4096        | 268,369,921 | 28.000   | 0.5 (F and e both P(0)=1/2)    | none: halves alike                       | ____ (need >= 331)   | ____         | ____ (m=2n) / ____ (all)    | n/a                        | n/a (need lambda0 >= 128) | ____               |
| S4 n=4096 b=27 (preset) | KSK at Q' (user key F) | 4096        | 8192        | 133,857,281 | 26.996   | 0.5 (F and e both P(0)=1/2)    | none: halves alike                       | ____ (need >= 328)   | ____         | ____ (m=2n) / ____ (all)    | n/a                        | n/a (need lambda0 >= 128) | ____               |
| S4 n=8192 b=27 (preset) | KSK at Q' (user key F) | 8192        | 16384       | 133,857,281 | 26.996   | 0.5 (F and e both P(0)=1/2)    | none: halves alike                       | ____ (need >= 324)   | ____         | ____ (m=2n) / ____ (all)    | n/a                        | n/a (need lambda0 >= 128) | ____               |
| f_s floor n=2048 h=46   | base (sparse key)      | 2048        | 4096        | 946,177     | 19.85    | 0.02246 (h/n; error sigma_e=1) | narrower side (key), halves not rescaled | section 1 (h/n)      | section 1    | ____ (K_0) / ____ (all K_l) | 4.829 (R_pos=2^7)          | ____                      | ____               |
| f_s floor n=4096 h=32   | base (sparse key)      | 4096        | 8192        | 1,892,353   | 20.85    | 0.00781 (h/n; error sigma_e=1) | narrower side (key), halves not rescaled | section 1 (h/n)      | section 1    | ____ (K_0) / ____ (all K_l) | 0.724 (R_pos=2^9)          | ____                      | ____               |
| f_s floor n=8192 h=26   | base (sparse key)      | 8192        | 16384       | 5,767,169   | 22.46    | 0.00317 (h/n; error sigma_e=1) | narrower side (key), halves not rescaled | section 1 (h/n)      | section 1    | ____ (K_0) / ____ (all K_l) | 1.457 (R_pos=2^10)         | ____                      | ____               |

Add a row for every other b you run (5.1 lists the whole table).

## 6. R4-4 4b: accumulator noise wider than 8 (S5)

With R4-4 the noise of bsk/ksk_aut may be as wide as the accumulator key f_Q = 1 + 2p f' (p = 2^MSG_BITS):
s2 <= Var(f_Q) = 2p^2 (CMake, gen_sk_key() and noise_model.py refuse more), so the DvW input min(Var(f_Q), s2)
is s2. The presets ACC_PARAM=VAR16 / VAR32 / VAR64 / VAR128 (noise CBD(2 s2); MSG_BITS >= 2 / 2 / 3 / 3) take
Q from a fit to the DvW boundary of the four P1 presets, (ln Q)^2 = A + B ln s2 with A = 214.23106, B = 36.76747
(noise_model.py accvar): Q is EXTRAPOLATED from the DvW fit (A, B), NOT estimated. No security claim for
s2 > 8 before 6.1 and 6.2 pass with the ORIGINAL tools.
A second instance DvW does not cover (design_presets 3.2): f_Q = 1 + 2p f', so every EncV or ksk_aut row c with
a guessable message gives (2p c) f' - e = -c (+ known terms) mod Q: ring-LWE with secret f' (ternary,
P(0) = 1/2) and error e, the bsk/ksk_aut noise (the "LWE view of f'"). It has never been run for any preset,
VAR8 and the older ones included, so 6.2 lists it for every preset.
Decision rule (plan C1): for each s2 the largest candidate <= 2^27.6 with beta >= 335 (6.1) and lambda >= 128 (6.2)
becomes the preset Q; then Phase B of the 3/4-bit presets is re-derived (S5b, `lutpresets --acc-q`). VAR128
lies outside the rule: its preset 403,150,849 (2^28.587, also above 21 Q < 2^32) is an experimental
placeholder at the fit prime, listed for information; the rule's s2 = 128 candidate would be 201,564,161 (2^27.587),
the -1 bit prime of 6.1.

### 6.1 DvW estimator (N = 1024, beta >= 335)

```sage
load("estimator.sage")   # NTRUFatigue/estimator/estimator.sage (DvW), unmodified
# S5: accumulator N = 1024, lattice dim 2048; requirement beta >= 335 (as for VAR2/4/8); input = min(Var(f_Q), s2) = s2
combined_attack_prob(52746241, 1024, 16.0, ntru="circulant", fixed_tours=8)   # VAR16: Q = 2^25.653, fit, Param.h preset
combined_attack_prob(37285889, 1024, 16.0, ntru="circulant", fixed_tours=8)   # VAR16: Q = 2^25.152, -0.5 bit
combined_attack_prob(26370049, 1024, 16.0, ntru="circulant", fixed_tours=8)   # VAR16: Q = 2^24.652, -1 bit
combined_attack_prob(106524673, 1024, 32.0, ntru="circulant", fixed_tours=8)   # VAR32: Q = 2^26.667, fit, Param.h preset
combined_attack_prob(108986369, 1024, 32.0, ntru="circulant", fixed_tours=8)   # VAR32: Q = 2^26.700, alt. (item 2's VAR32 test modulus)
combined_attack_prob(75323393, 1024, 32.0, ntru="circulant", fixed_tours=8)   # VAR32: Q = 2^26.167, -0.5 bit
combined_attack_prob(53256193, 1024, 32.0, ntru="circulant", fixed_tours=8)   # VAR32: Q = 2^25.666, -1 bit
combined_attack_prob(209651713, 1024, 64.0, ntru="circulant", fixed_tours=8)   # VAR64: Q = 2^27.643, fit
combined_attack_prob(203274241, 1024, 64.0, ntru="circulant", fixed_tours=8)   # VAR64: Q = 2^27.599, Param.h preset (plan C1: 21 Q < 2^32)
combined_attack_prob(148228097, 1024, 64.0, ntru="circulant", fixed_tours=8)   # VAR64: Q = 2^27.143, -0.5 bit
combined_attack_prob(104798209, 1024, 64.0, ntru="circulant", fixed_tours=8)   # VAR64: Q = 2^26.643, -1 bit
combined_attack_prob(403150849, 1024, 128.0, ntru="circulant", fixed_tours=8)   # VAR128: Q = 2^28.587, fit, Param.h preset
combined_attack_prob(285075457, 1024, 128.0, ntru="circulant", fixed_tours=8)   # VAR128: Q = 2^28.087, -0.5 bit
combined_attack_prob(201564161, 1024, 128.0, ntru="circulant", fixed_tours=8)   # VAR128: Q = 2^27.587, -1 bit (plan C1's s2 = 128 candidate, <= 2^27.6)
```

### 6.2 Lattice Estimator: the LWE view of f' (every preset)

Secret f' = ND.CenteredBinomial(1) (ternary, P(0) = 1/2); error the bsk/ksk_aut noise of the preset; dimension
n = N = 1024 (the accumulator degree, not the base n); m = 2N = 2048 (two ring samples) and m = 16N = 16384
(conservative: many EncV / ksk_aut rows). VAR64 also at its fit prime 209,651,713.

```sage
from estimator import *   # Lattice Estimator: LWE view of the accumulator (secret f', error the bsk noise)
acc_lwe_paper = LWE.Parameters(n=1024, q=925697, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=2048, tag="ntru-amort-r4-acc-lwe-paper-Q925697")
LWE.estimate(acc_lwe_paper)   # paper: s2 = 0.5, log2(Q/sigma) = 20.32
acc_lwe_paper_m16N = LWE.Parameters(n=1024, q=925697, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(1), m=16384, tag="ntru-amort-r4-acc-lwe-paper-Q925697-m16N")
LWE.estimate(acc_lwe_paper_m16N)   # paper: conservative, 16 N samples
acc_lwe_VAR2 = LWE.Parameters(n=1024, q=5308417, Xs=ND.CenteredBinomial(1), Xe=ND.Uniform(-2, 2), m=2048, tag="ntru-amort-r4-acc-lwe-VAR2-Q5308417")
LWE.estimate(acc_lwe_VAR2)   # VAR2: s2 = 2, log2(Q/sigma) = 21.84
acc_lwe_VAR2_m16N = LWE.Parameters(n=1024, q=5308417, Xs=ND.CenteredBinomial(1), Xe=ND.Uniform(-2, 2), m=16384, tag="ntru-amort-r4-acc-lwe-VAR2-Q5308417-m16N")
LWE.estimate(acc_lwe_VAR2_m16N)   # VAR2: conservative, 16 N samples
acc_lwe_VAR4 = LWE.Parameters(n=1024, q=11778049, Xs=ND.CenteredBinomial(1), Xe=ND.Uniform(-3, 3), m=2048, tag="ntru-amort-r4-acc-lwe-VAR4-Q11778049")
LWE.estimate(acc_lwe_VAR4)   # VAR4: s2 = 4, log2(Q/sigma) = 22.49
acc_lwe_VAR4_m16N = LWE.Parameters(n=1024, q=11778049, Xs=ND.CenteredBinomial(1), Xe=ND.Uniform(-3, 3), m=16384, tag="ntru-amort-r4-acc-lwe-VAR4-Q11778049-m16N")
LWE.estimate(acc_lwe_VAR4_m16N)   # VAR4: conservative, 16 N samples
acc_lwe_VAR8 = LWE.Parameters(n=1024, q=25417729, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(16), m=2048, tag="ntru-amort-r4-acc-lwe-VAR8-Q25417729")
LWE.estimate(acc_lwe_VAR8)   # VAR8: s2 = 8, log2(Q/sigma) = 23.10
acc_lwe_VAR8_m16N = LWE.Parameters(n=1024, q=25417729, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(16), m=16384, tag="ntru-amort-r4-acc-lwe-VAR8-Q25417729-m16N")
LWE.estimate(acc_lwe_VAR8_m16N)   # VAR8: conservative, 16 N samples
acc_lwe_VAR16 = LWE.Parameters(n=1024, q=52746241, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(32), m=2048, tag="ntru-amort-r4-acc-lwe-VAR16-Q52746241")
LWE.estimate(acc_lwe_VAR16)   # VAR16: s2 = 16, log2(Q/sigma) = 23.65
acc_lwe_VAR16_m16N = LWE.Parameters(n=1024, q=52746241, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(32), m=16384, tag="ntru-amort-r4-acc-lwe-VAR16-Q52746241-m16N")
LWE.estimate(acc_lwe_VAR16_m16N)   # VAR16: conservative, 16 N samples
acc_lwe_VAR32 = LWE.Parameters(n=1024, q=106524673, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(64), m=2048, tag="ntru-amort-r4-acc-lwe-VAR32-Q106524673")
LWE.estimate(acc_lwe_VAR32)   # VAR32: s2 = 32, log2(Q/sigma) = 24.17
acc_lwe_VAR32_m16N = LWE.Parameters(n=1024, q=106524673, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(64), m=16384, tag="ntru-amort-r4-acc-lwe-VAR32-Q106524673-m16N")
LWE.estimate(acc_lwe_VAR32_m16N)   # VAR32: conservative, 16 N samples
acc_lwe_VAR64 = LWE.Parameters(n=1024, q=203274241, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(128), m=2048, tag="ntru-amort-r4-acc-lwe-VAR64-Q203274241")
LWE.estimate(acc_lwe_VAR64)   # VAR64: s2 = 64, log2(Q/sigma) = 24.60
acc_lwe_VAR64_m16N = LWE.Parameters(n=1024, q=203274241, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(128), m=16384, tag="ntru-amort-r4-acc-lwe-VAR64-Q203274241-m16N")
LWE.estimate(acc_lwe_VAR64_m16N)   # VAR64: conservative, 16 N samples
acc_lwe_VAR64_fit = LWE.Parameters(n=1024, q=209651713, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(128), m=2048, tag="ntru-amort-r4-acc-lwe-VAR64-fit-Q209651713")
LWE.estimate(acc_lwe_VAR64_fit)   # VAR64_fit: s2 = 64, log2(Q/sigma) = 24.64
acc_lwe_VAR64_fit_m16N = LWE.Parameters(n=1024, q=209651713, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(128), m=16384, tag="ntru-amort-r4-acc-lwe-VAR64-fit-Q209651713-m16N")
LWE.estimate(acc_lwe_VAR64_fit_m16N)   # VAR64_fit: conservative, 16 N samples
acc_lwe_VAR128 = LWE.Parameters(n=1024, q=403150849, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(256), m=2048, tag="ntru-amort-r4-acc-lwe-VAR128-Q403150849")
LWE.estimate(acc_lwe_VAR128)   # VAR128: s2 = 128, log2(Q/sigma) = 25.09
acc_lwe_VAR128_m16N = LWE.Parameters(n=1024, q=403150849, Xs=ND.CenteredBinomial(1), Xe=ND.CenteredBinomial(256), m=16384, tag="ntru-amort-r4-acc-lwe-VAR128-Q403150849-m16N")
LWE.estimate(acc_lwe_VAR128_m16N)   # VAR128: conservative, 16 N samples
```

### 6.3 Record template (fill every ____ from the original tools)

| set                           | ring                        | ring degree | lattice dim | modulus     | log2 mod | input variance                                     | scaling                             | beta (original Sage)       | P[DSD first] | lambda0 (Lattice Est.)     | delta (exact, this script) | lambda0 - delta           | tool commit / date |
|-------------------------------|-----------------------------|-------------|-------------|-------------|----------|----------------------------------------------------|-------------------------------------|----------------------------|--------------|----------------------------|----------------------------|---------------------------|--------------------|
| S5 VAR16 fit, Param.h preset  | accumulator (DvW)           | 1024        | 2048        | 52,746,241  | 25.653   | 16 (noise s2; key var 32 at MSG_BITS >= 2)         | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR16 -0.5 bit             | accumulator (DvW)           | 1024        | 2048        | 37,285,889  | 25.152   | 16 (noise s2; key var 32 at MSG_BITS >= 2)         | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR16 -1 bit               | accumulator (DvW)           | 1024        | 2048        | 26,370,049  | 24.652   | 16 (noise s2; key var 32 at MSG_BITS >= 2)         | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR32 fit, Param.h preset  | accumulator (DvW)           | 1024        | 2048        | 106,524,673 | 26.667   | 32 (noise s2; key var 32 at MSG_BITS >= 2)         | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR32 alt.                 | accumulator (DvW)           | 1024        | 2048        | 108,986,369 | 26.700   | 32 (noise s2; key var 32 at MSG_BITS >= 2)         | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR32 -0.5 bit             | accumulator (DvW)           | 1024        | 2048        | 75,323,393  | 26.167   | 32 (noise s2; key var 32 at MSG_BITS >= 2)         | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR32 -1 bit               | accumulator (DvW)           | 1024        | 2048        | 53,256,193  | 25.666   | 32 (noise s2; key var 32 at MSG_BITS >= 2)         | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR64 fit                  | accumulator (DvW)           | 1024        | 2048        | 209,651,713 | 27.643   | 64 (noise s2; key var 128 at MSG_BITS >= 3)        | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR64 Param.h preset       | accumulator (DvW)           | 1024        | 2048        | 203,274,241 | 27.599   | 64 (noise s2; key var 128 at MSG_BITS >= 3)        | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR64 -0.5 bit             | accumulator (DvW)           | 1024        | 2048        | 148,228,097 | 27.143   | 64 (noise s2; key var 128 at MSG_BITS >= 3)        | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR64 -1 bit               | accumulator (DvW)           | 1024        | 2048        | 104,798,209 | 26.643   | 64 (noise s2; key var 128 at MSG_BITS >= 3)        | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR128 fit, Param.h preset | accumulator (DvW)           | 1024        | 2048        | 403,150,849 | 28.587   | 128 (noise s2; key var 128 at MSG_BITS >= 3)       | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR128 -0.5 bit            | accumulator (DvW)           | 1024        | 2048        | 285,075,457 | 28.087   | 128 (noise s2; key var 128 at MSG_BITS >= 3)       | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| S5 VAR128 -1 bit              | accumulator (DvW)           | 1024        | 2048        | 201,564,161 | 27.587   | 128 (noise s2; key var 128 at MSG_BITS >= 3)       | none: both halves noise             | ____ (need >= 335)         | ____         | n/a (LWE view: 6.2)        | n/a                        | n/a                       | ____               |
| acc LWE view paper            | accumulator, LWE view of f' | 1024        | 2048        | 925,697     | 19.820   | secret 0.5 (f'); error 0.5 (CenteredBinomial(1))   | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR2             | accumulator, LWE view of f' | 1024        | 2048        | 5,308,417   | 22.340   | secret 0.5 (f'); error 2 (Uniform(-2, 2))          | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR4             | accumulator, LWE view of f' | 1024        | 2048        | 11,778,049  | 23.490   | secret 0.5 (f'); error 4 (Uniform(-3, 3))          | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR8             | accumulator, LWE view of f' | 1024        | 2048        | 25,417,729  | 24.599   | secret 0.5 (f'); error 8 (CenteredBinomial(16))    | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR16            | accumulator, LWE view of f' | 1024        | 2048        | 52,746,241  | 25.653   | secret 0.5 (f'); error 16 (CenteredBinomial(32))   | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR32            | accumulator, LWE view of f' | 1024        | 2048        | 106,524,673 | 26.667   | secret 0.5 (f'); error 32 (CenteredBinomial(64))   | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR64            | accumulator, LWE view of f' | 1024        | 2048        | 203,274,241 | 27.599   | secret 0.5 (f'); error 64 (CenteredBinomial(128))  | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR64_fit        | accumulator, LWE view of f' | 1024        | 2048        | 209,651,713 | 27.643   | secret 0.5 (f'); error 64 (CenteredBinomial(128))  | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |
| acc LWE view VAR128           | accumulator, LWE view of f' | 1024        | 2048        | 403,150,849 | 28.587   | secret 0.5 (f'); error 128 (CenteredBinomial(256)) | LWE: secret f', error the bsk noise | n/a (DvW: 6.1 / section 4) | n/a          | ____ (m=2N) / ____ (m=16N) | n/a                        | n/a (need lambda0 >= 128) | ____               |

## 7. R4-4 4c: two keys with a smaller h, f_s at the floor sigma_min = q/2^15

With -DTWO_KEY=ON -DHAMMING=h -DTWO_KEY_QSIGMA_BITS=15 a build refuses a sigma_e below sigma_min = max(1, q/2^15)
(GP25's level q/sigma_e = 2^15). sigma_min is the weakest sigma_e such a build can pick (the automatic sigma_e, the
largest within P_FAIL_CLAIM - 2, is at or above it), so f_s is recorded at sigma_e = sigma_min. The DvW input
min(h/n, sigma_e^2 + 1/2) = h/n does not depend on sigma_e. As in section 2, ND.SparseTernary models exactly
h/2 entries +1 and h/2 entries -1, while the C++ sampler gives each of the h nonzero coefficients an independent
sign (a larger key space): record this modelling choice with lambda0. The record needs lambda0 - delta >= 128
with the exact delta of the build's l_pos (7.3; the C++ report prints it as "rejection sampling of the sparse key").
These configurations are candidates gated by these runs (design_presets 4.3): none is a preset before they pass.

### 7.1 DvW estimator (input h/n)

```sage
load("estimator.sage")   # DvW: input min(h/n, sigma_e^2 + 1/2) = h/n
combined_attack_prob(946177, 2048, 0.01708984375, ntru="circulant", fixed_tours=8)   # n=2048 f_s h=35
combined_attack_prob(1892353, 4096, 0.00634765625, ntru="circulant", fixed_tours=8)   # n=4096 f_s h=26
combined_attack_prob(5767169, 8192, 0.0028076171875, ntru="circulant", fixed_tours=8)   # n=8192 f_s h=23
```

### 7.2 Lattice Estimator: K_0 alone (m = n) and all K_l (m = L n, L = bit_width(q-1)) at sigma_e = sigma_min

```sage
from estimator import *   # Lattice Estimator
fs_2048_h35_sigmamin = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=17, m=18), Xe=ND.DiscreteGaussian(stddev=28.88), m=2048, tag="ntru-amort-r4-4c-fs-n2048-h35-sigmamin-K0")
LWE.estimate(fs_2048_h35_sigmamin)   # K_0 alone; sigma_e = sigma_min = q/2^15 = 28.88
fs_2048_h35_sigmamin_all = LWE.Parameters(n=2048, q=946177, Xs=ND.SparseTernary(n=2048, p=17, m=18), Xe=ND.DiscreteGaussian(stddev=28.88), m=40960, tag="ntru-amort-r4-4c-fs-n2048-h35-sigmamin-all")
LWE.estimate(fs_2048_h35_sigmamin_all)   # conservative: all L=20 ring samples at sigma_min
fs_4096_h26_sigmamin = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=57.75), m=4096, tag="ntru-amort-r4-4c-fs-n4096-h26-sigmamin-K0")
LWE.estimate(fs_4096_h26_sigmamin)   # K_0 alone; sigma_e = sigma_min = q/2^15 = 57.75
fs_4096_h26_sigmamin_all = LWE.Parameters(n=4096, q=1892353, Xs=ND.SparseTernary(n=4096, p=13, m=13), Xe=ND.DiscreteGaussian(stddev=57.75), m=86016, tag="ntru-amort-r4-4c-fs-n4096-h26-sigmamin-all")
LWE.estimate(fs_4096_h26_sigmamin_all)   # conservative: all L=21 ring samples at sigma_min
fs_8192_h23_sigmamin = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=11, m=12), Xe=ND.DiscreteGaussian(stddev=176.00), m=8192, tag="ntru-amort-r4-4c-fs-n8192-h23-sigmamin-K0")
LWE.estimate(fs_8192_h23_sigmamin)   # K_0 alone; sigma_e = sigma_min = q/2^15 = 176.00
fs_8192_h23_sigmamin_all = LWE.Parameters(n=8192, q=5767169, Xs=ND.SparseTernary(n=8192, p=11, m=12), Xe=ND.DiscreteGaussian(stddev=176.00), m=188416, tag="ntru-amort-r4-4c-fs-n8192-h23-sigmamin-all")
LWE.estimate(fs_8192_h23_sigmamin_all)   # conservative: all L=23 ring samples at sigma_min
```

### 7.3 Record template (fill every ____ from the original tools)

| set                              | ring              | ring degree | lattice dim | modulus   | log2 mod | input variance                        | scaling                                  | beta (original Sage) | P[DSD first] | lambda0 (Lattice Est.)      | delta (exact, this script) | lambda0 - delta | tool commit / date |
|----------------------------------|-------------------|-------------|-------------|-----------|----------|---------------------------------------|------------------------------------------|----------------------|--------------|-----------------------------|----------------------------|-----------------|--------------------|
| two-key f_s n=2048 h=35 l_pos=7  | base (sparse key) | 2048        | 4096        | 946,177   | 19.85    | 0.01709 (h/n; error sigma_min=28.88)  | narrower side (key), halves not rescaled | ____ (7.1)           | ____ (7.1)   | ____ (K_0) / ____ (all K_l) | 9.444 (R_pos=2^7)          | ____            | ____               |
| two-key f_s n=2048 h=35 l_pos=8  | base (sparse key) | 2048        | 4096        | 946,177   | 19.85    | 0.01709 (h/n; error sigma_min=28.88)  | narrower side (key), halves not rescaled | ____ (7.1)           | ____ (7.1)   | ____ (K_0) / ____ (all K_l) | 0.506 (R_pos=2^8)          | ____            | ____               |
| two-key f_s n=4096 h=26 l_pos=9  | base (sparse key) | 4096        | 8192        | 1,892,353 | 20.85    | 0.00635 (h/n; error sigma_min=57.75)  | narrower side (key), halves not rescaled | ____ (7.1)           | ____ (7.1)   | ____ (K_0) / ____ (all K_l) | 1.453 (R_pos=2^9)          | ____            | ____               |
| two-key f_s n=4096 h=26 l_pos=10 | base (sparse key) | 4096        | 8192        | 1,892,353 | 20.85    | 0.00635 (h/n; error sigma_min=57.75)  | narrower side (key), halves not rescaled | ____ (7.1)           | ____ (7.1)   | ____ (K_0) / ____ (all K_l) | 0.021 (R_pos=2^10)         | ____            | ____               |
| two-key f_s n=8192 h=23 l_pos=10 | base (sparse key) | 8192        | 16384       | 5,767,169 | 22.46    | 0.00281 (h/n; error sigma_min=176.00) | narrower side (key), halves not rescaled | ____ (7.1)           | ____ (7.1)   | ____ (K_0) / ____ (all K_l) | 2.071 (R_pos=2^10)         | ____            | ____               |
| two-key f_s n=8192 h=23 l_pos=11 | base (sparse key) | 8192        | 16384       | 5,767,169 | 22.46    | 0.00281 (h/n; error sigma_min=176.00) | narrower side (key), halves not rescaled | ____ (7.1)           | ____ (7.1)   | ____ (K_0) / ____ (all K_l) | 0.045 (R_pos=2^11)         | ____            | ____               |

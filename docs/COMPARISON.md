# 和 BatchBoot、GP25 的速度比較，以及 2027 年投稿的下一步

比較對象：
- BatchBoot（Li 等人，USENIX Security 2026）：論文預印本，以及它在 [Zenodo 10.5281/zenodo.17936945](https://doi.org/10.5281/zenodo.17936945) 公開的程式碼。
- GP25，也就是 AmortBoot（Guimarães、Pereira，ACM CCS 2025，[ePrint 2025/686](https://eprint.iacr.org/2025/686)）。全文伺服器拒絕自動化存取，沒有讀到。GP25 的數字只用三個來源：摘要、TCHES 論文在 c8a 上的同機重跑，以及 BatchBoot 的 Table 4。

我們這邊是本 repo 第二輪之後的程式，加上這一輪新增的 `KS_BQ`／`KS_DROP` 選項（第 9 節）。

## 0. 結論

- **對 GP25：三個 n 都比較快。**
  - 條件：2-bit 任意 LUT，每個輸出 p_fail ≤ 2^-120。這是對金鑰平均的模型值。external KS 的 digit 平均是 −1/2，個別金鑰會比平均差；n=4096 那組只有 4.7 bit 餘裕，所以還不能宣稱每把金鑰都 ≤ 2^-120，要先做第 7 節的必做 3。
  - c8a 換算時間是 1.25／1.09／0.80 ms，GP25 是 2.53／2.36／2.29 ms，約快 ×2.0／×2.2／×2.9。
  - 這些設定都用 VAR8 accumulator，安全度還沒用原版 estimator 確認。如果只用 TCHES 已分析過的 accumulator（以下都是【模型】，沒有量過時間）：
    - n=2048：L7 只到 2^-104.4（×1.23–1.55）；要到 2^-120 得用 L8（2^-124.3，成本 ×1.14，約 ×1.1–1.35）。
    - n=4096：L7 是 2^-134.2，×1.33–1.43。
    - n=8192：L6 是 2^-112.3（×1.77–2.03）；要到 2^-120 得把 KSK 加到 288 MiB（KS(4,9,5)，速度幾乎不變），或用 L7（×1.5–1.75）。
- **對 BatchBoot：只有 n=2048 的 2-bit 能直接比，目前勝負未定。**
  - 照 BatchBoot 公布的數字換算，它在 c8a 上約 1.12 ms，比我們的 1.25 ms 快約 12%。這個差距在跨機器換算的誤差範圍內。
  - 它公開的 artifact 有三處會讓計時偏快：金鑰只落在環的前段、每個 gap 的層數依秘密值而變、測試輸入的 `a` 退化。依層數模型，金鑰涵蓋整個環時，它的 EMPmul 層數約是原本的 2.3 倍。若 Table 4 是用這份程式量的，同條件下它的時間會接近它量到的 GP25。
  - 這些都是讀程式碼和模型推論的結果，必須在 c8a 上實際跑過才能寫進論文（第 4、9 節）。
- **n=4096、8192：BatchBoot 沒有 2-bit 數字。**
  - 它公布的 2-bit 參數組 N=2048，而 repacking 要求 n ∣ N，所以 batch 最多 2048。要更大的 batch 得換更大的 N，每個 message 的成本也會上升【推論】。
  - 我們的 accumulator ring 固定在 N=1024，n 變大時每個 message 的時間會下降。
- **我們落後的地方：**
  - 金鑰：112–221 MiB，是 BatchBoot 的 2–4 倍、GP25 的 7–14 倍。
  - 訊息寬度：計時過的設定只有 1–2 bit。3-bit 在模型上只有 n=8192 可行（P2 要用 L5 以上的 gadget 和 288 MiB 的 KSK），沒有量過時間；n=4096 要 L7 和 288 MiB 的 KSK。
  - 只有單執行緒的數字。
  - 我們的速度依賴 IFMA：沒有 IFMA 時慢 ×1.34–1.38。
- **投稿：**
  - 我們的 P2 和 BatchBoot 的 EMPmul（δ=2）是同一個想法，論文必須寫成它的 NTRU 版本並引用。
  - 速度以外需要另一個貢獻。第 7、8 節的建議是兩條路：用升高的模數做 external KS，解決金鑰大小問題；或補上嚴謹的安全度與 p_fail 帳目。後者可以直接用這次讀 artifact 的發現。

## 1. 標示

| 標示 | 意思 |
| --- | --- |
| 【論文】 | 論文印出的數字。TCHES 在 c8a.xlarge 上的量測是：原始程式 3.41／3.01／2.68 ms，GP25 2.53／2.36／2.29 ms。BatchBoot 的數字是在 Xeon Gold 6258R 上量的 |
| 【實測】 | 這次在開發機（4 vCPU 雲端 VM，有 AVX512-IFMA）上量的。全部單執行緒，全部 PASS |
| 【換算】 | c8a 時間 = TCHES 原始程式在 c8a 的時間 × 開發機時間 ÷ 開發機上原始程式的時間。分母是同一個 session 量的（n=2048、4096 的 L4 預設列沒有和它交錯） |
| 【模型】 | `scripts/noise_model.py` 或成本模型算的，沒有量時間 |
| 【推論】 | 從程式碼或論文推出來，沒有驗證 |

我們和 BatchBoot 的 c8a 時間都是換算或模型，不是 c8a 上的量測；TCHES 原始程式和 GP25 的 c8a 數字是 TCHES 作者量的。開發機和 c8a（AMD Zen 5）的相對速度沒有驗證過，誤差可能到 ±20%。

## 2. 各 n 的比較

2-bit 任意 LUT，下一次 bootstrap 直接讀輸出（κ = 1），單執行緒，時間是每個 message 的 amortized ms。

我們的 p_fail 有兩種寫法：
- 「模型」是 `noise_model.py` 的值。
- 「實測 RMS」是把量到的輸出誤差 RMS 代進同一條公式算出來的。

表中的 p_fail 都是對金鑰平均的模型值。external KS 的 digit 平均是 −1/2，個別金鑰的 p_fail 會比平均差：模型估最差 5% 的金鑰約差 6 bit；第二輪實測曾有一把金鑰的 RMS 高 13%，換算約差 21 bit。標「平均」的列，個別金鑰可能連 2^-100 都達不到。粗體的對等設定在 2^-100 以內有足夠餘裕，但 2^-120 只對平均成立。

### n = 2048

| 方案與設定 | p_fail | 時間（ms） | GP25 ÷ 這列 |
| --- | --- | --- | --- |
| GP25，TCHES 同機重跑 | 2^-101 到 2^-118；各 n 的對應不明 | 2.53【論文，c8a】 | 1 |
| BatchBoot Boot2 | 2^-120，只有解析式 | 3.57【論文，6258R】；c8a 換算 1.12·f（f 見第 5 節） | ×2.27（f=1） |
| 我們：P2 VAR8 L4（預設） | 2^-62.2：沒有達到對等 | 0.96（0.94–0.97）【換算】 | ×2.65 |
| **我們：P2 VAR8 L5 + KS(4,8,4)** | **模型 2^-146.6；實測 RMS 2^-139.2** | **1.25（1.24–1.27）【換算】** | **×2.03** |
| 我們，只用 TCHES 的 accumulator：L7 + KS(2,15,5) | 模型 2^-104.4 | 1.70（1.64–2.06）【模型】 | ×1.23–1.55 |

- 對等設定用 `-DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4` 編譯。開發機上是 3.161 ms，是 L4 預設 2.422 ms 的 ×1.305（模型估 ×1.25）。
- 和 BatchBoot 的比較：f = 1 時 BatchBoot 快 ×1.12，打平點是 f = 1.12。

### n = 4096

| 方案與設定 | p_fail | 時間（ms） | GP25 ÷ 這列 |
| --- | --- | --- | --- |
| GP25 | 同上 | 2.36【論文，c8a】 | 1 |
| BatchBoot | 沒有 2-bit 數字（公布的 2-bit 參數組 N=2048，repacking 要 n ∣ N） | — | — |
| 我們：P2 VAR8 L4（預設） | 2^-105.1（平均） | 0.93（0.92–0.93）【換算】 | ×2.53 |
| **我們：P2 VAR8 L5 + KS(8,5,6)** | **模型 2^-124.7（只對平均成立，餘裕 4.7 bit）；實測 RMS 2^-125.2** | **1.09（1.08–1.11）【換算】** | **×2.16** |
| 我們，只用 TCHES 的 accumulator：L7 + KS(4,8,5) | 模型 2^-134.2 | 1.71（1.65–1.77）【模型】 | ×1.33–1.43 |

- 對等設定是 `-DACC_WIDTHS=5,5,5,5,5 -DKS_PARAM=SHORT`。開發機上是 2.754 ms，是 L4 預設的 ×1.173（模型估 ×1.23）。
- 和 BatchBoot n=2048 的數字比（每個 message）：f = 1 時大約打平（×1.02），但我們的 batch 大一倍。

### n = 8192

| 方案與設定 | p_fail | 時間（ms） | GP25 ÷ 這列 |
| --- | --- | --- | --- |
| GP25 | 同上 | 2.29【論文，c8a】 | 1 |
| BatchBoot | 沒有數字 | — | — |
| 我們：P2 VAR8 L4（預設） | 2^-100.1（平均） | 0.79（0.79–0.80）【換算】 | ×2.89 |
| **我們：P2 VAR8 L4 + KS(8,6,5)** | **模型 2^-136.1** | **0.80（0.80–0.80）【換算】** | **×2.85** |
| 我們，只用 TCHES 的 accumulator：L6 + KS(8,6,5) | 模型 2^-112.3 | 1.21（1.13–1.29）【模型】 | ×1.77–2.03 |

- 對等設定是 `-DKS_BQ=8 -DKS_DROP=5`。KSK 從 128 MiB 增加到 192 MiB，開發機上 2.002 ms，只比預設多 1%。
- 這一組的雜訊這一輪沒有量。第一輪量過 L4 預設的 NAND：RMS ÷ 模型 0.963。
- 和 BatchBoot n=2048 的數字比（每個 message）：f = 1 時我們快 ×1.39。但 batch 是它的 4 倍，latency 約 6.6 s，它是 2.3 s。

GP25 摘要自己的 2-bit 數字是 1.46 ms（機器、batch 大小和執行緒數不明）。我們三個 n 的對等設定（1.25／1.09／0.80 ms）也都比它低，但兩邊條件不同，不能當成同機比較。

### 其他訊息寬度

| 寬度 | GP25 | BatchBoot | 我們 |
| --- | --- | --- | --- |
| 1 bit（NAND） | 沒有數字 | 沒有數字 | P2 VAR8：NAND p_fail 2^-78.4／2^-109.8／2^-105.4，c8a 換算 1.09／0.95／0.86 ms（第一輪） |
| 3 bit | 摘要說 2–8 bit | 沒有 3-bit 列 | n=8192 VAR8 L4 + KS(4,9,5)：P2 只有 2^-40（2^-66 是 P0 的值）。P2 改用 L5 + KS(4,9,5) 時是 2^-131（KSK 288 MiB，成本約 2-bit 對等設定的 ×1.25）；L6 + KS(8,6,5) 是 2^-114（192 MiB，×1.49）。n=4096 要 L7 + KS(2,18,3) 才到 2^-105（288 MiB，×1.42）；n=2048 到 L8 也只有約 2^-60。全部是【模型】，沒有量時間 |
| 4 bit | 8.65 ms（6258R，2^-94） | 3.6 ms（6258R，2^-94） | 現有參數做不到；第 7 節第 1、3 項做完後模型估 1.68／1.45／1.07 ms |
| 6、8 bit | 8.92、57.34 ms（6258R） | 8.43、25.11 ms（6258R） | 需要新的 NTRU 參數，不建議追 |

BatchBoot 的 4-bit 和 2-bit 幾乎一樣快（3.6 對 3.57 ms），因為 Q = 2^64 有空間。NTRU 的 DvW 上限把 Q 限制在 2^24.6 左右，所以我們的成本隨訊息寬度上升。

## 3. 這一輪新量的數字（開發機）

時間：n=2048、4096 的 L4 預設兩列各 3 次 × 3 個 bootstrap，沒有和原始程式交錯（原始程式約 10 分鐘後才量）；L5 對等設定 3 次 × 3 個 bootstrap，再加 2 次和原始程式交錯執行。n=8192 三組交錯 2 輪，每次一個 8,192 個 message 的 bootstrap。都取中位數，這次的抖動在 ±2% 內。

| n | 設定 | 開發機（ms） | 原始程式（ms，同一 session） | 加速 | c8a 換算（ms） |
| --- | --- | --- | --- | --- | --- |
| 2048 | P2 VAR8 L4，2-bit | 2.422（2.398–2.427） | 8.637（8.558–8.715） | ×3.57 | 0.96 |
| 2048 | P2 VAR8 L5 + KS(4,8,4)，2-bit | 3.161（3.157–3.189） | 同上 | ×2.73 | 1.25 |
| 4096 | P2 VAR8 L4，2-bit | 2.348（2.316–2.349） | 7.574（7.572–7.576） | ×3.23 | 0.93 |
| 4096 | P2 VAR8 L5 + KS(8,5,6)，2-bit | 2.754（2.709–2.784） | 同上 | ×2.75 | 1.09 |
| 8192 | P2 VAR8 L4，2-bit | 1.979（1.967–1.991） | 6.687（6.683–6.691） | ×3.38 | 0.79 |
| 8192 | P2 VAR8 L4 + KS(8,6,5)，2-bit | 2.002（1.998–2.007） | 同上 | ×3.34 | 0.80 |

雜訊（FAILURE_PROBABILITY，2-bit LUT 串接，每次 bootstrap 的輸入是上一次的輸出）：

| n | 設定 | 樣本 | RMS ÷ 模型 σ | 兩把金鑰各自的 RMS | p_fail：模型／實測 RMS | 錯誤輸出 |
| --- | --- | --- | --- | --- | --- | --- |
| 2048 | L5 + KS(4,8,4) | 20,480（2 把金鑰） | 1.028 | 4,151／4,299 | 2^-146.6／2^-139.2 | 0 |
| 4096 | L5 + KS(8,5,6) | 32,768（2 把金鑰） | 0.998 | 9,110／8,889 | 2^-124.7／2^-125.2 | 0 |

和前兩輪一樣，這驗證的是變異數，不是 2^-120 的尾巴。

## 4. 讀 BatchBoot artifact 發現的事

`batchBoot.zip`（sha256 `fef65fa6…b29558`）。下面的路徑都相對於解壓後的目錄，行號是這個版本的。這次只讀程式碼和做編譯檢查，沒有執行，原因見第 9 節。

### 4.1 運算後端

- 用的是 MOSFHET 的 SPQLIOS AVX-512 double FFT（`third-party/MOSFHET/Makefile.def` 第 12 行 `FFT_LIB = spqlios_avx512`），64-bit torus（沒有設定 `TORUS32`）。
- 沒有用 HEXL，也沒有用 IFMA。
- GP25 的程式也是 MOSFHET 的作者寫的，可能同樣是 FFT【推論，沒有讀到 GP25 的程式】。如果是這樣，BatchBoot 對 GP25 的倍數在運算上不受 IFMA 影響，換到 c8a 時主要剩下記憶體和快取的差異。

### 4.2 三處會讓計時偏快的地方

1. **金鑰只落在環的前段。**
   - `src/function.c` 第 163–169 行：`srandom(time(NULL))`，每個位置是前一個加上 `random() % block_size`。
   - Boot2／Boot4 的 `block_size` 是 16（`src/batchBoot_fullCase.c` 第 74 行起），所以 39 個位置都 ≤ 585（前 586 個係數內）。模擬 4,000 把金鑰：最大位置平均 293、最大 390（n=2048）。
   - Boot6／Boot8 是 64，最大位置平均約 1,050、最大約 1,450（n=4096）。
   - 位置重複時會合併，實際權重平均只有 36.6，不是 39。
   - 論文說金鑰生成「以高機率滿足 j_i − j_{i+1} < n/h」（約 52）。但均勻的稀疏金鑰要全部 gap < 53，機率只有 2^-52.3（< 64 也只有 2^-41.5）。Table 9 估的是維度 2048、權重 39 的稀疏金鑰；artifact 的金鑰只分佈在前 586 個係數，這個估計沒有涵蓋它。
2. **每個 gap 的 EMPmul 層數依秘密值而變。**
   - `src/batchBoot_fullCase.c` 第 182–183 行：每個 gap 只做它需要的 base-4 位數（`while (diff[i] > 0)`）。
   - 層數因此依 gap 大小而定，而且會出現在公開的 key list 結構裡。
   - 論文的 Algorithm 2 是每個 gap 固定 ℓ/2 層。
3. **測試輸入的 `a` 退化。**
   - `src/function.c` 第 118 行：`a_j = random() % max`，只有 31 bit。
   - MOSFHET 的 `torus2int`（`third-party/MOSFHET/src/misc.c` 第 18–22 行）在 log 2N = 12 時取 64-bit 的最高 12 bit，所以所有 a_j 都變成 0。
   - 結果：`batchBoot_fullCase.c` 第 37 行的 `if (a != 0)` 從來不成立，每次 EMPmul 之間 n 個 X^{−a_j} 旋轉都沒有執行。輸入也沒有 modulus switch 的雜訊，所以即使 artifact 印出 0 個錯誤，也不能當作 p_fail 的證據。

其他觀察，不影響計時：
- 稀疏金鑰和 N=2048 的金鑰都用 `srandom(time(NULL))` 加 glibc 的 `random()` 產生（`function.c` 第 136、163 行）。兩者在同一秒內產生，所以用同一個種子。
- 所有層共用 4 個 RGSW 密文（`function.c` 第 588 行起的 `create_bsk`）。
- 初始化的 bug：某個 slot 的旋轉量 ≡ 0 mod 2N 時，MOSFHET 的 `torus_polynomial_mul_by_xai`（`third-party/MOSFHET/src/polynomial.c` 第 174–177 行）直接返回、不寫輸出，`batch_bootstrap`（`batchBoot_fullCase.c` 第 18–24 行）就會沿用上一個 slot 的 test vector，第一個 slot 則是未初始化的記憶體。用真實輸入時，每個 slot 約有 1/(2N) 的機率出錯（Boot2 是 2^-12），比宣稱的 p_fail 高得多；artifact 的退化輸入不會觸發。修正很簡單（旋轉量為 0 時直接複製 test vector），不影響計時。

這是 benchmark 用的程式，不一定代表他們論文的實際參數。在論文裡提出之前，應該先跑過第 9 節的實驗，並和作者確認。

### 4.3 層數模型

用 `scripts/experiments/batchboot/layers.py` 算每個 batch 的 EMPmul 層數。每層每個 slot 要做 2 次 forward FFT、2 次 inverse FFT 和 16 次 Hadamard 乘積。

| 參數組 | artifact 原本（依 gap 變） | `bb_fair fixed`（每項位數固定） | 金鑰涵蓋整個環（第一個位置和 gap < 256，每項 4 位，最後一項 ⌈log4 n⌉ 位） | 涵蓋整個環 ÷ artifact 原本 |
| --- | --- | --- | --- | --- |
| Boot2（n=2048，h=39） | 70.7 | 78.2（99.8% 的金鑰在 67–83） | 162（δ = 0.32 bit） | ×2.29 |
| Boot4（n=2048，h=42） | 75.8 | 83.9（73–89） | 174（δ = 0.22 bit） | ×2.29 |
| Boot6（n=4096，h=33） | 93.7 | 103.5（93–105） | 138（δ = 10.7 bit） | ×1.47 |
| Boot8（n=4096，h=34） | 96.5 | 106.5（96–108） | 142（δ = 10.0 bit） | ×1.47 |

- `bb_fair fixed` 的總層數是 d_gap ×（不同位置的個數）+ d_end，仍隨金鑰小幅變動，約比 artifact 原本多 ×1.10。
- 第三欄是模型。δ 是精確計數的熵損失。最後一項要 ⌈log4 n⌉ 位，artifact 的 EMPmul 在 n=2048 跑不了這一層（見下）。

repacking 每個 message 只約 1 次 automorphism，EMPmul 層佔計算量的絕大部分【推論】。

如果 Table 4 是用這份程式量的，金鑰涵蓋整個環、層數固定時：
- Boot2 約是公布時間的 ×2.3，再加上 X^{−a_j} 旋轉的 5–15%：6258R 上約 8.6–9.4 ms，和它量到的 GP25（8.09 ms）差不多。
- c8a 換算（f = 1）約 2.7–2.9 ms。這種情況下，我們 n=2048 的對等設定快約 ×2.1–2.4。

以上都是【模型】。

要實作「金鑰涵蓋整個環」的版本，得改 EMPmul 的最高層。artifact 的 `IMPmul_positive`／`IMPmul_negative` 要求 3·4^i < n。n=2048 時最後一項（最後一個非零位置，最大 2047）需要 4^5 = 1024 這一位（第 6 個 base-4 位數），而 3·4^5 = 3072 > n，會讀到負的索引。可行的改法：
- 最高位改成 1-bit 層；或
- 加上循環 gap 的條件，把最後一項改成 n − p 的負向位移，再套一次 τ_{−1}。

這屬於研究設計的決定，這次沒有寫。`bb_fair fixed` 只處理第 2、3 點（第 9 節）。

### 4.4 BatchBoot 和我們重疊的部分

| BatchBoot | 我們 | 關係 |
| --- | --- | --- |
| EMPmul δ=2：one-hot 4 把金鑰、每個輸入只分解和轉換一次、τ_{−1} 併進金鑰（Bernard–Joye）、hoisting | P2 | 同一個想法；BatchBoot 先發表 |
| GP25 的 sparse-secret encapsulation（Rlk） | P3-A two-key | GP25 的想法 |
| — | sign 併進第一層、X^{±a} 移到內積外、K_0 用精確 gadget 推出、in-place scatter、奇數層 | 只有我們（BatchBoot 沒有）。其中 sign 併進第一層（和 X^{±a} 的兩個方向）來自三元金鑰；K_0 推導需要精確 gadget；in-place scatter 和奇數層是一般的實作選擇，RLWE 也能用 |
| — | P0-A 推出最低位 digit 的 transform、P0-B 延後取模 | 只有我們（需要精確 gadget 和精確 transform，單一 digit 的 FFT 用不到） |
| δ = 3、4 的分析，approximate gadget | — | 只有 BatchBoot |
| sparse packing（RLWE → MLWE）、batched circuit bootstrapping、多執行緒 | — | 只有 BatchBoot |

BatchBoot 沒有引用任何 NTRU 的 amortized bootstrapping（包括 TCHES／ePrint 2026/068）。

## 5. BatchBoot 對 GP25 的倍數能不能搬到 c8a

- 唯一的共同基準是 GP25：在 6258R 上 8.09 ms，在 c8a 上 2.53 ms，相差 ×3.20。
- 定義 f = GP25 從 6258R 到 c8a 的加速 ÷ BatchBoot 的加速。BatchBoot 在 c8a 上 = 3.57 × 2.53 ÷ 8.09 × f = 1.12·f ms。
- n=2048 打平點是 f = 1.12：f 比這個大時我們比較快，比這個小時 BatchBoot 比較快。
- 影響 f 的因素：
  - **IFMA。** 我們的程式關掉 IFMA（`HEXL_DISABLE_AVX512IFMA=1`）時慢 ×1.34–1.38【實測，兩組】。BatchBoot 不用 IFMA（4.1 節）。如果 GP25 也是 FFT，f 在運算上接近 1。
  - **記憶體。** BatchBoot 每個 accumulator 在 FFT domain 是 32 KiB，n=2048 時每個陣列 64 MiB，論文 Table 13 的 peak RAM 是 360 MB。我們 n=2048 L4 的 peak RSS 是 132.5 MiB【實測】。6258R 和 c8a 的記憶體頻寬差很多，f 可能往兩個方向偏。
  - **兩次 GP25 量測不一定是同一個基準。** BatchBoot 的 Boot2 是 2^-120，用的是 8938ab5 之前的程式；TCHES 在 c8a 的重跑是 2^-101 到 2^-118，版本不明。BatchBoot 量到的 AmortBoot（8.09 ms）是 GP25 摘要 2-bit 數字（1.46 ms，機器和執行緒數不明）的 ×5.5。這些差異都會算進 f，方向是 f > 1，也就是 BatchBoot 在 c8a 上比 1.12 ms 慢。
  - **4.2 節的三點。** 和 f 無關，但會讓公布的 3.57 ms 偏低。
- 在沒有 IFMA 的機器上（例如 BatchBoot 用的 6258R），我們會再慢 ×1.35。論文的速度主張要限定在有 IFMA 的 CPU，或補一條 32-bit lane 的 NTT 路徑。

## 6. 對等條件

| 項目 | GP25 | BatchBoot | 我們 |
| --- | --- | --- | --- |
| 功能 | 2–8 bit LUT | 2–8 bit LUT、circuit bootstrapping、8-bit 指令集 | NAND、2-bit LUT（計時過）；3-bit 只有模型：n=8192 可行，n=4096 要 288 MiB 的 KSK |
| p_fail 的根據 | 不明 | 只有解析式，沒有 FFT 誤差項，也沒有實驗 | 模型加上變異數實測（RMS ÷ 模型 0.96–1.05） |
| 安全度 | 不明 | 「>128」（lattice-estimator），但 4.2 節第 1 點的金鑰分佈沒有被估到 | 只有 TCHES 的參數組有分析。VAR8 用 Python 移植算的 β 是 335.1，門檻 335，要用原版 Sage 確認；n=4096、8192 的 base ring 和 two-key 的 f_s 還沒估 |
| 金鑰（2-bit 對等） | 17.1 MB | 59.6 MB | 112.5／122.5／220.5 MiB |
| Batch latency（c8a） | 5.2／9.7／18.8 s【換算，假設 batch = n】 | 7.32 s（6258R）；c8a 約 2.3·f s | 2.6／4.5／6.6 s【換算】 |
| 執行緒 | 單 | 單；Boot8 在 16 執行緒快 ×6.99 | 單；4 執行緒的 mini-layer 測試 throughput ×2.7–4.0（latency 沒量） |

## 7. 下一步方向

排序依據是「速度增益 × 可行性 × 新穎性」。增益是對 2-bit 對等設定的時間倍數，依序是 n = 2048／4096／8192。除了標【實測】的，其他都是模型或開發機上的小型測試。

### 先做完的三件事（不做就沒辦法投）

1. **c8a 上的同機實驗。**
   - 對象：三家，另外再加 IFMA 關閉的版本。
   - BatchBoot 要跑 `pub` 和 `fixed` 兩種；如果要主張公平性，還要加上「金鑰涵蓋整個環」的版本。
   - 估計 1–2 人週。指令見第 9 節。
2. **安全度收尾。**
   - 用原版 DvW（NTRUFatigue `estimator.sage`）和 Lattice Estimator 跑以下項目：
     - VAR8 的 accumulator。β 的餘裕只有 0.1；VAR8 過不了時，VAR4 在 n=2048、8192 不增加成本，n=4096 多 24%。
     - n=4096、8192 的 base ring。
     - two-key 的 f_s。
   - 把 key 生成換成 CSPRNG。目前是 256-bit 種子的 mt19937_64，不是 CSPRNG。
3. **p_fail 的證據。**
   - 改成平均為 0 的 KS digit，讓 p_fail 對每一把金鑰都成立。
   - 每個 n 至少 16 把金鑰的 RMS。
   - 每個 n 做一次尾巴測試：模型 p_fail 2^-12 到 2^-20，至少 10^7 個輸出，失敗數要落在二項分佈的 95% 區間內。

### 加速與功能，依序

| # | 方向 | 增益 | 代價與風險 | 新穎性 |
| --- | --- | --- | --- | --- |
| 1 | **在 dense 金鑰下用升高的模數做 external KS**：沿用 P3-A 的兩把金鑰，h 不變，σ_e ≥ 1；modulus switch 到 Q′ ≈ 2^26–2^28，在 F 底下做 KS，再切回 q | n=2048 對等設定 L5 → L4：×0.82；n=4096 對等 ×0.82；n=8192 約 ×1.0。KSK 64／80／192 → 16／32／64 MiB；只做 #1、BSK 改成 32-bit 時，總金鑰約 36／50／80 MiB（再加上 #3 是 36／49／81），n=2048 低於 BatchBoot 的 59.6 MB。也讓 3–4 bit 成為可能 | 1–2 週。新的 NTRU 實例：dense 三元 F，維度 n、模數 Q′，要跑 DvW；n=2048 最不確定。要寫明 F → f_s → f_Q → F 的 circular security 假設 | 中高：NTRU 的 external KS 受稀疏金鑰的模數上限限制，用 dense 金鑰繞開，就我們所知是新的 |
| 2 | **kernel**：IFMA（或 vpmuludq）MAC，4 個 source × 4 把金鑰做 register blocking，金鑰用 32-bit；Q < 2^25 時不需要每層修正的 IFMA NTT（和 HEXL 逐位元相同）；另外補一條沒有 IFMA 的 32-bit lane 路徑 | MAC kernel ×0.29–0.40，NTT ×0.82–0.88【開發機小型測試】。2-bit 一層的實際迴圈中位數 ×0.76（0.60–0.96），整體約快 ×1.3。n=2048 對等設定約 1.25 → 0.95 ms，f = 1 時快過 BatchBoot | 2–4 週，輸出逐位元相同，現有測試直接適用。Zen 5 上 vpmullq 比較便宜，MAC 的增益可能變小，要先在 c8a 上跑小型測試 | 低；論文寫成「NTRU 的小精確模數能做、FFT 方案用不到的事」 |
| 3 | **Stack A**：最低位 digit 改成直接捨去（approximate gadget，平均為 0 的捨入），再把省下的雜訊花在 2／3-bit 混合層，每層的 digit 數可以不同 | 2^-100：×0.78／×0.84／×0.81；2^-120：×0.84／×0.86／×0.77。BSK −4%（n=2048）、−5%（n=4096）、+14%（n=8192）（2^-100 的設定；3-bit 層要 15 個 EncV）；只做 digit 捨去時才是 −20–25% | 約 3 週，沒有新的安全假設。輸出不再和 legacy 逐位元相同，P2_DERIVE_K0 不能同時用 | 低：BatchBoot 已經分析過 δ = 3、4，也用 approximate gadget |
| 4 | **3、4-bit LUT**（需要 #1 和 #3） | 3-bit 到 2^-100 約等於一次 NAND；4-bit 2^-94 約 1.68／1.45／1.07 ms | 數週；需要 #1 的安全估計 | 中低：兩家都已經支援 2–8 bit；這一項是補功能缺口 |
| 5 | **accumulator 雜訊依訊息寬度調整**：2-bit 時 f_Q 的變異數是 32，ς² 也可以到 32 | 只有 n=2048 ×0.82；#1 在 n=2048 不成立時的替代方案 | 程式約 1 天，但要用 Sage 跑 ς² = 16、32。Q 會到 2^26.7，超過 IFMA low-half MAC 和不取模 K_0 推導的 2^26 前提 | 中 |
| 6 | **two-key 配小的 h**（P3-A，h = 35） | n=2048 ×0.77（δ = 9.44 bit）；n ≥ 4096 的 2-bit 需要的 q/σ_e 超過 GP25 的 2^15 | 只要跑 estimator | 沒有：GP25 的技術 |
| — | **多執行緒** | throughput ×2.7–4.0（mini-layer，4 執行緒，各自的陣列；c8a 的 vCPU 若是 SMT 約 2–2.6×）；單一 bootstrap 的 latency 還沒量 | 3–5 天 | 沒有，但審稿人會要；BatchBoot 有 |

不建議：
- multi-value test vector 和 many-LUT（BatchCBoot 已經用了）；
- binary 稀疏金鑰；
- 在 #2 之前做 δ=4；
- incomplete NTT；
- accumulator 陣列的 cache blocking；
- latency pipelining；
- GPU／FPGA；
- ring packing（NTRU 的雜訊放大問題，見設計文件）；
- 5 bit 以上的訊息。

#1–#3 全部做完，模型估 n=2048 約 0.6–0.8 ms，f = 1 時比 BatchBoot 公布的數字快 ×1.4–1.8。這個估計是把幾個開發機上的倍數連乘起來的。

## 8. 投稿策略（USENIX Security 2027／ACM CCS 2027）

截稿日以各自的 CFP 為準；兩個會議都有多個投稿梯次。

**不要主張的：**
- 「最小的金鑰」：目前是三家最大。
- 「NTRU 在結構上勝過 RLWE」：每層的 transform 和乘加次數相同，差別在層數和常數；Q ≤ 2^24.6 逼我們用 4–5 個 digit，抵掉了 NTRU 單一多項式的優勢。
- 不限定條件的「最快」：CKKS functional bootstrapping 在 65,536 個 slot 時是 0.15 ms，比所有 2^11–2^13 batch 的方案都快（BatchBoot Table 5）。

**可以主張的，要先做到前提：**

| 定位 | 需要的結果 | 比較適合 |
| --- | --- | --- |
| A. 有驗證過參數的快速 NTRU amortized bootstrapping | c8a 上三家加 TCHES 的表（再加上 TFHE-rs 和 OpenFHE CKKS 定位使用範圍）；所有參數組的 estimator 紀錄；每把金鑰都 ≤ 2^-128 的設定和尾巴測試；ablation；多執行緒。前提：公平比較下，n=2048 至少比 BatchBoot 快 ×1.3（第 7 節 #1、#2 做完後模型可以到） | CCS |
| B. 單一資料擁有者的批次加密謂詞運算 | LT／EQ 類運算為主的應用，例如資料庫篩選、決策樹，只需要 1–2 bit。n=8192、f = 1 時，LT 約比 BatchCBoot 快 ×2.1–2.4，EQ 約 ×1.0–1.2；MUL、ADD、MIN／MAX 比較慢【模型】。要做 gate library、端到端應用和 threat model | USENIX Security |
| C. amortized bootstrapping 實務上的安全帳目 | 三家的金鑰分佈熵（δ）、亂數來源、每把金鑰的 p_fail 差異、benchmark 的陷阱。第 4.2 節是現成的素材，但要先在 c8a 上量出影響並和作者確認。也要處理我們自己的：TCHES 原始程式的 32-bit 種子（第二輪已改）、mt19937_64 | 兩邊都可以，當成一節或主軸 |

建議：先做第 7 節的三件必做事和 #2。c8a 上公平比較已經快過 BatchBoot ×1.3 時走 A（+C 一節）；不夠時走 B（+C）。

**新穎性的寫法：**
- P2 寫成 BatchBoot EMPmul 的 NTRU 版本，只主張 4.4 節列的差異：sign 併進第一層來自三元金鑰，K_0 推導靠精確 gadget；in-place scatter 和奇數層只能算實作細節。
- two-key 引用 GP25。
- 真正新的部分要靠 #1（dense 金鑰下的 external KS）、C 類的帳目，或 B 類的應用。
- 要先決定哪些內容放進 TCHES 的修訂版；放進去的東西，對 2027 年的論文就是 prior work。

## 9. 最小實驗計畫

全部在同一台 c8a.xlarge、同一個 session 跑，單執行緒，固定 core，交錯執行，每個數字 100 次平均。

**我們（2-bit 對等設定）：**

```bash
# n=2048：P2 VAR8 L5 + KS(4,8,4)，模型 2^-146.6
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 -DMSG_BITS=2 -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# n=4096：P2 VAR8 L5 + KS(8,5,6)，模型 2^-124.7
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DKS_PARAM=SHORT -DMSG_BITS=2 -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# n=8192：P2 VAR8 L4 + KS(8,6,5)，模型 2^-136.1
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DKS_BQ=8 -DKS_DROP=5 -DMSG_BITS=2 -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

- 每組再加跑一次 `HEXL_DISABLE_AVX512IFMA=1 ./ntru_bench`，量沒有 IFMA 時的代價。
- 原始程式（tag `baseline`）要重現 3.41／3.01／2.68 ms，誤差在 ±5% 內，才能確認機器狀態。
- 雜訊：上面三組改成 `-DSELECTED_FUNC=FAILURE_PROBABILITY -DFAIL_TRIALS=160 -DFAIL_KEYS=16`。

**BatchBoot：**

```bash
scripts/experiments/batchboot/build.sh <batchBoot.zip 解壓後的目錄> ./bb_fair
```

```bash
./bb_fair pub 2
```

```bash
./bb_fair fixed 2
```

- `pub` 是 artifact 原本的 Boot2，應該接近論文的 3.57 ms 乘上機器差異。`fixed` 是同樣的金鑰分佈，但第一個位置和每個 gap 固定 d_gap 位、最後一項固定 d_end 位（總層數仍隨不同位置的個數小幅變動，約比 `pub` 多 ×1.10）；`a` 是完整 64 bit；輸入會重抽，避開 4.2 節的初始化 bug。
- 每個 process 只跑一次，重複執行 20 次以上取平均。也跑 `pub 4` 當 4-bit 的參考。
- 兩者的差距量的是 4.2 節的第 2、3 點。第 1 點（金鑰只在前段）要用 4.3 節說的改法另外實作。

**GP25：**
- 用 commit `8938ab5`（2026-08-17 修 rejection sampling）之後的版本，跑 TCHES 比較用的 2-bit 參數組，應該重現 2.53／2.36／2.29 ms。
- 記錄 p_fail、h、q/σ_e、金鑰大小、運算後端（FFT 或 NTT）和金鑰生成的 gap 規則。

**沒有 IFMA 的機器（例如 Cascade Lake）：** 重跑 GP25 和 BatchBoot `pub 2`，應該接近 8.09／3.57 ms。這樣就能直接量到 f。

**為什麼這次沒在開發機上跑 BatchBoot：** 在沒有網路、降權限的環境中執行下載的 artifact，被 auto mode 的安全分類器擋下。所以 `bb_fair` 只做了編譯檢查。如果你要在這台開發機上跑，可以在權限設定裡允許；或直接在 c8a 上跑，那裡才是論文要用的數字。

## 10. 檔案

- `scripts/experiments/batchboot/`：`build.sh`、`bb_fair.c`、`layers.py`（說明見 `scripts/README.md`）。
- `scripts/noise_model.py`：`-D` 給了 Param.h 沒用到的名稱時印出警告；CMake 的 `KS_BQ`／`KS_DROP` 在 `eval` 是 `--Bq`／`--drop`。
- `CMakeLists.txt`、`include/Param.h`：新的 `KS_BQ`／`KS_DROP` 選項。驗證過四件事：
  - 錯誤組合會被拒絕。
  - 不帶選項重跑 cmake 會回到預設。
  - `KS_DROP` 超過 log2 q 時執行時報錯。
  - 使用新選項時，TEST 的 62 項全部通過。
- 這次量測的原始紀錄：開發機的 `/home/user/builds/parity/logs/`（container 回收後就不在了，數字都已經抄進第 2、3 節）。

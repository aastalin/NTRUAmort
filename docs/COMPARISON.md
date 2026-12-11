# 和 BatchBoot、GP25 的速度比較（R4 之後），以及 2027 年投稿的下一步

比較對象：
- BatchBoot（Li 等人，USENIX Security 2026）：論文預印本，以及它在 [Zenodo 10.5281/zenodo.17936945](https://doi.org/10.5281/zenodo.17936945) 公開的程式碼。
- GP25，也就是 AmortBoot（Guimarães、Pereira，ACM CCS 2025，[ePrint 2025/686](https://eprint.iacr.org/2025/686)）。全文伺服器拒絕自動化存取，沒有讀到。GP25 的數字只用三個來源：摘要、TCHES 論文在 c8a 上的同機重跑，以及 BatchBoot 的 Table 4。

我們這邊是第四輪（R4）之後的程式：使用者列的五項（在升高的模數做 external KS、kernel、Stack A、3／4-bit LUT 與相關的雜訊調整、多執行緒）都已經做進去。下面的數字取代第三輪的版本。

## 0. 結論

條件：2-bit 任意 LUT，下一次 bootstrap 直接讀輸出（κ = 1），每個輸出宣稱 p_fail ≤ 2^-120，單執行緒，時間是每個 message 的 amortized ms。我們的 c8a 時間都是【換算】，不是 c8a 上的量測（第 1 節）。「最後的 preset」是第 1 + 3 項的 preset；用 kernel back end（`-DKERNELS=AUTO` 或 `NTRU_KERNELS=auto`）時再加上第 2 項。

- **對 GP25：三個 n 都比較快。**
  - 最後的 preset 在預設的 `hexl` build 換算到 c8a 是 0.76／0.71／0.61 ms（n = 2048／4096／8192；開發機範圍的上端 0.82／0.73／0.67 ms）【換算】。GP25 是 2.53／2.36／2.29 ms【論文】。用保守的一端（範圍的上端），快 ×3.10／×3.22／×3.40。
  - 用 kernel back end 時是 0.52／0.48／0.40 ms（上端 0.54／0.54／0.42 ms），快 ×4.73／×4.40／×5.40。這要假設 IFMA kernel 的增益能搬到 Zen 5：c8a 上的 kernel 關卡 G-K0 還沒有跑，而 Zen 5 的 `vpmullq` 比較便宜，乘加的增益可能比較小【假設】。
- **對 BatchBoot：只有 n=2048 的 2-bit 能比；f 大於打平點時我們比較快。**
  - BatchBoot 的 Boot2 換算到 c8a 是 1.12·f ms（f 的定義見第 8 節）。打平點（保守的一端）：最後的 preset `hexl` 是 f = 0.73，`auto` 是 f = 0.48；今天的對等設定 `hexl` 是 f = 1.04，`auto` 是 f = 0.75。第三輪的打平點是 f = 1.12（那時 f = 1 我們比較慢）。
  - f = 1 時，最後的 preset 快 ×1.37（`hexl`）、×2.09（`auto`）【換算】。
  - BatchBoot 公開的 artifact 有三處會讓計時偏快（第 7 節）。這些都是讀程式碼和模型推論的結果，要在 c8a 上跑過、和作者確認之後才能寫進論文。
- **n=4096、8192：BatchBoot 沒有 2-bit 數字，不比。** 它公布的 2-bit 參數組 N=2048，repacking 要求 n ∣ N，所以 batch 最多 2048【推論】。
- **安全度的條件（每個速度主張都適用）：** 這些 preset 的實例還沒有估算：Q′ 上的 S4、σ_e = 1 時的 f_s、VAR8 的 DvW 餘裕、n = 4096／8192 的 base ring；Phase B 另外還有 S5。估算不過時 preset 會換，例如 S4 在 n=2048 不過時，2-bit 的增益從 ×0.673 變成 ×0.842【模型】。
- **我們落後的地方：**
  - 金鑰：最後的 preset 是 63.12／64.91／96.52 MiB（`hexl`，BSK 存 8-byte word）或 43.72／48.78／80.98 MiB（kernel back end 的 u32 panel）。n=2048 只有 panel 的儲存低於 BatchBoot 的 59.6 MB（56.84 MiB）；GP25 的 17.1 MB（16.31 MiB）還是小很多（第 3 節）。
  - 執行緒：我們只量到 4 個執行緒，快 ×3.4–3.8【實測，開發機】；BatchBoot 公布 16 個執行緒快 ×6.99（第 4 節）。
  - 沒有 IFMA 的 AVX-512 CPU：kernel back end 只慢 ×1.08–1.15【實測，開發機關掉 IFMA 模擬】；預設的 `hexl` build 沒有 IFMA 時慢約 ×1.3。沒有 AVX-512 的 CPU 要用 `hexl`：`auto` 會選 scalar block，比 `hexl` 慢（第 5 節）。
- **3、4-bit：** Phase B 的 3-bit（2^-100）是 2-bit 對等設定時間的 ×0.73／×0.71／×0.79（`hexl`）、×0.71／×0.71／×0.72（`auto`）【實測】；4-bit 2^-94 是 ×1.00／×0.95／×1.01、×0.91／×0.93／×0.92。這些 preset 的 Q 是 S5 的暫定值，Q′ 的 S4 也還沒有估算。n=2048 的 4-bit 和 BatchBoot、GP25 的比較見第 2 節「其他訊息寬度」。
- **投稿：** P2 和 Stack A 都要寫成 BatchBoot 已有方法的 NTRU 版本；two-key 配較小的 h 是 GP25 的技術。新的部分只有第 1 項（升高模數的 external KS，文獻還沒查完）和實作。投稿之前必做的仍是 c8a 的同機實驗（含 G-K0）、安全度估算和 p_fail 的證據（第 10、11 節）。

## 1. 標示和換算方法

| 標示 | 意思 | repository 其他文件的標示 |
| --- | --- | --- |
| 【論文】 | 論文印出的數字。TCHES 在 c8a.xlarge 上量的是：原始程式 3.41／3.01／2.68 ms，GP25 2.53／2.36／2.29 ms。BatchBoot 的數字是在 Xeon Gold 6258R 上量的 | — |
| 【實測】 | 這次在開發機（4 vCPU 雲端 VM，Intel Xeon family 6 model 173，2.30 GHz，有 AVX512-IFMA）上量的，全部驗證通過 | [M] |
| 【換算】 | 換算到 c8a 的時間，算法見下面 | [E]（`docs/IMPROVEMENTS.md` 的【估算】） |
| 【模型】 | `scripts/noise_model.py` 或成本模型算的，沒有量時間 | [Mod] |
| 【推論】 | 從程式碼或論文推出來，沒有驗證 | [Inf] |
| 【假設】 | 沒有根據、先這樣假設的 | [A] |

**換算的算法。** 一列 X 的 c8a 時間 = 原始程式在 c8a 的時間（3.41／3.01／2.68 ms【論文】）× 開發機上 X ÷ 原始程式 O_n 的時間。X ÷ O_n 用同一個 session、同一輪成對量的比值：取中位數，範圍是各輪比值的最小到最大。錨點是 2026-12-11 的 S6 計時（第 6 節）。

**換算的不確定性。**
- 這個算法假設開發機和 c8a（AMD Zen 5）的相對速度，對原始程式和我們的程式一樣。這沒有驗證過，誤差可能到 ±20 %【假設】。`auto` 的列還要假設 IFMA kernel 的增益能搬到 Zen 5（G-K0 還沒有跑）。
- 原始程式用 `std::vector` 配置記憶體（malloc 的 16-byte 對齊）。用 gdb 看原始程式前 20 次 NTT 的 buffer，三個 n 都有不在 64-byte 邊界上的 buffer（位址 mod 64 是 16、32、48）【實測】。同樣的程式、libstdc++ 和 glibc 在 c8a 上大概也是同樣的位移【推論】，所以這個代價大多在比值裡抵掉。剩下的是兩台機器跨 cache line 代價的差別，方向不明，上限約 ±10 %【推論：原始程式的 transform 約佔 56 %，每次沒對齊的 transform 約 ×1.18–1.20】。只有在 c8a 上對齊、開發機上沒對齊時，所有換算才會一致偏低，最多到這個上限。

**為什麼第三輪的 1.25／1.09／0.80 ms 變了。** R4-5 把工作區對齊到 64 byte，n=2048 的單執行緒 build 在開發機上快約 ×1.15【實測，R4-5 的計時】；第三輪的 build 沒有用 gdb 檢查過【推論】。這次的對等設定換算是 1.105／1.006／0.825 ms（`hexl`），比第三輪低 12 %／8 %，n=8192 高 3 %（n=8192 的說明見第 2 節）。第三輪用舊錨點算的預期值，不能和這裡的數字放在一起比。

## 2. 2-bit LUT、每個輸出宣稱 2^-120：各 n

p_fail 的寫法：
- 「宣稱」是編譯時的 `P_FAIL_CLAIM`；「模型」是報表（= `noise_model.py`）在選定的 σ_e 下的值。所有列的模型 p_fail 都是對金鑰平均的值。
- 升高模數的 preset（第 1 項）自動選 σ_e，讓模型剛好是 2^-122（比宣稱多 2 bit 的餘裕，假設它蓋得住最高位 digit 對個別金鑰的偏差【假設】）。σ_e 是 R4 最後一步（V5）之後的值。這些 preset 另外有實測的關卡【實測】：每個 preset 16 組隨機金鑰，合併的 r 加上 2·SE_gate 不能超過 r_max，也不能有被標記的金鑰；R4 最後一步在 V5 之後重跑，做法和結果見 `docs/IMPROVEMENTS.md`。這驗證的是變異數，不是 2^-120 的尾巴；尾巴的證據是 T1–T3 在 2^-10–2^-14，用它們自己的設定。
- 今天的對等設定（KS 在 q）沿用第三輪的說明：external KS 的 digit 平均是 −1/2，個別金鑰會比平均差（模型估最差 5 % 的金鑰約差 6 bit；第二輪實測曾有一把金鑰的 RMS 高 13 %，換算約差 21 bit）。
- 不能寫成「每把金鑰都 ≤ 2^-120」。

金鑰欄是 `hexl`（BSK 存 8-byte word）／kernel back end（BSK 存 u32 panel）的總和，細節見第 3 節。開發機和 c8a 欄是 `hexl`／`auto`。c8a 的括號是開發機各輪的範圍。GP25 ÷ 這列用範圍的上端（保守的一端）。

### n = 2048

| 方案與設定 | p_fail | 金鑰 MiB | 開發機 ms【實測】 | c8a ms【換算】 | GP25 ÷ 這列 |
| --- | --- | --- | --- | --- | --- |
| GP25，TCHES 同機重跑 | 2^-101 到 2^-118；各 n 的對應不明 | 17.1 MB【論文，BatchBoot Table 4】 | — | 2.53【論文】 | 1 |
| BatchBoot Boot2 | 2^-120，只有解析式 | 59.6 MB【論文，BatchBoot Table 4】 | — | 3.57【論文，6258R】；換算 1.12·f | ×2.27（f = 1） |
| 我們：今天的對等設定，P2 VAR8 L5 + KS(4,8,4) | 模型 2^-146.6（平均） | 112.52／88.26 | 2.373／1.697 | 1.105（1.079–1.158）／0.814（0.760–0.834） | ×2.18／×3.03 |
| 我們：第 1 項的 preset（S1） | 宣稱 2^-120；模型 2^-122.0，σ_e 4.97 | 63.12／43.72 | 1.950／1.363 | 0.917（0.883–0.954）／0.647（0.602–0.673） | ×2.65／×3.76 |
| **我們：最後的 preset** | **宣稱 2^-120；模型 2^-122.0，σ_e 8.71（σ_e = 1 時 2^-128.07）** | **63.12／43.72** | **1.644／1.099** | **0.759（0.745–0.815）／0.520（0.487–0.535）** | **×3.10／×4.73** |

- 最後的 preset：`-DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A4,3/A4,3/A4 -DKERNELS=AUTO`。第 1 項的 preset 是同一行去掉 `-DP2_SCHEDULE`。`-DKERNELS=AUTO` 在有 AVX-512 的 CPU 上用 kernel back end；預設的 `hexl` 是 `-DKERNELS=HEXL` 或執行時 `NTRU_KERNELS=hexl`。
- 每一項的貢獻（開發機，同一個 session，`hexl`／`auto`）【實測】：第 1 項 R/P ×0.824／×0.791；第 3 項單獨 S/R ×0.841／×0.803；第 1 + 3 項 S/P ×0.693／×0.638；第 2 項（`auto` ÷ `hexl`）P ×0.716、S ×0.665。三項合起來 S_auto ÷ P_hexl 是 ×0.462（0.434–0.473）。
- 和 BatchBoot 比（f = 1，保守的一端）：對等設定 ×0.96（`hexl`，慢）／×1.34（`auto`）；第 1 項的 preset ×1.17／×1.66；最後的 preset ×1.37／×2.09。
- IFMA 關掉時（模擬沒有 IFMA 的 AVX-512 CPU）：`auto` 慢 ×1.084（P）、×1.123（S）【實測】。這種設定 c8a 不會跑，所以不換算。

### n = 4096

| 方案與設定 | p_fail | 金鑰 MiB | 開發機 ms【實測】 | c8a ms【換算】 | GP25 ÷ 這列 |
| --- | --- | --- | --- | --- | --- |
| GP25 | 同上 | 沒有公布的 2-bit 數字 | — | 2.36【論文】 | 1 |
| BatchBoot | 沒有 2-bit 數字 | — | — | — | — |
| 我們：今天的對等設定，P2 VAR8 L5 + KS(8,5,6) | 模型 2^-124.7（平均，只有 4.7 bit 餘裕） | 122.50／101.25 | 2.067／1.437 | 1.006（0.953–1.036）／0.704（0.683–0.723） | ×2.28／×3.26 |
| 我們：第 1 項的 preset | 宣稱 2^-120；模型 2^-122.0，σ_e 15.40 | 66.66／49.66 | 1.693／1.186 | 0.820（0.790–0.863）／0.576（0.557–0.625） | ×2.73／×3.78 |
| **我們：最後的 preset** | **宣稱 2^-120；模型 2^-122.0，σ_e 17.47（σ_e = 1 時 2^-135.73）** | **64.91／48.78** | **1.456／0.986** | **0.705（0.684–0.733）／0.480（0.461–0.536）** | **×3.22／×4.40** |

- 最後的 preset：`-DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,2/A4 -DKERNELS=AUTO`（Q′ 上用 Param.h 預設的 gadget）。
- 每一項的貢獻：第 1 項 ×0.816／×0.823；第 3 項單獨 ×0.866／×0.844；第 1 + 3 項 ×0.706／×0.671；第 2 項 P ×0.691、S ×0.672；三項合起來 ×0.482（0.442–0.513）【實測】。
- IFMA 關掉時：`auto` 慢 ×1.118（P）、×1.116（S）【實測】。

### n = 8192

| 方案與設定 | p_fail | 金鑰 MiB | 開發機 ms【實測】 | c8a ms【換算】 | GP25 ÷ 這列 |
| --- | --- | --- | --- | --- | --- |
| GP25 | 同上 | 沒有公布的 2-bit 數字 | — | 2.29【論文】 | 1 |
| BatchBoot | 沒有數字 | — | — | — | — |
| 我們：今天的對等設定，P2 VAR8 L4 + KS(8,6,5) | 模型 2^-136.1（平均） | 220.47／206.66 | 1.850／1.259 | 0.825（0.792–0.969）／0.572（0.502–0.607） | ×2.36／×3.77 |
| 我們：第 1 項的 preset | 宣稱 2^-120；模型 2^-122.0，σ_e 43.82 | 93.91／80.09 | 1.732／1.235 | 0.782（0.746–0.864）／0.569（0.494–0.590） | ×2.65／×3.88 |
| **我們：最後的 preset** | **宣稱 2^-120；模型 2^-122.0，σ_e 43.31（σ_e = 1 時 2^-142.42）** | **96.52／80.98** | **1.318／0.865** | **0.613（0.574–0.674）／0.401（0.321–0.424）** | **×3.40／×5.40** |

- 最後的 preset：`-DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4 -DKERNELS=AUTO`。
- 每一項的貢獻：第 1 項 ×0.952／×0.991（n=8192 第 1 項主要是省金鑰：KSK 192 → 64 MiB）；第 3 項單獨 ×0.772／×0.709；第 1 + 3 項 ×0.734／×0.701；第 2 項 P ×0.687、S ×0.647；三項合起來 ×0.479（0.387–0.495）【實測】。
- 這一組的 `hexl` 執行比較分散：對等設定 P 的 `hexl` 是 1.850（1.703–2.159）ms，同一個 session 稍後另一組量到的是 1.689（1.674–1.702）ms（換算 0.801 ms）。所以 n=8192 的 `hexl` 比值（例如第 1 項的 ×0.952）偏低；`auto` 的比值和模型一致。
- IFMA 關掉時：`auto` 慢 ×1.086（P）、×1.149（S）【實測】。

**只用 TCHES 已分析過的 accumulator 時**（第三輪的【模型】，只列 p_fail）：n=2048 的 L7 只到 2^-104.4，要 2^-120 得用 L8（2^-124.3）；n=4096 的 L7 是 2^-134.2；n=8192 的 L6 是 2^-112.3，要 2^-120 得把 KSK 加到 288 MiB（KS(4,9,5)）或用 L7。第三輪的時間是用舊錨點算的，這裡不再列。

GP25 摘要自己的 2-bit 數字是 1.46 ms（機器、batch 大小和執行緒數不明）。我們最後的 preset 也都比它低，但兩邊條件不同，不能當成同機比較。

### 其他訊息寬度

c8a ms【換算】是 `hexl`／`auto` 的中位數，括號是 `auto` 的範圍上端。宣稱都是每個輸出的 p_fail，模型比宣稱低 2 bit。

| 寬度與宣稱 | GP25 | BatchBoot | 我們（n = 2048／4096／8192） |
| --- | --- | --- | --- |
| 1 bit（NAND），2^-100 | 沒有數字 | 沒有數字 | 第 1 項、h = 46（R46）：0.94／0.63 ms；配較小的 h = 35（4c，GP25 的技術）：l_pos = 8 是 0.90／0.63 ms，l_pos = 7 是 0.73／0.49 ms（都只有 n=2048）。4c 加上 Stack A（「1+3」）：0.62／0.39、0.57／0.40、0.56／0.36 ms |
| 2 bit，2^-100，4c 加 Stack A | 沒有數字 | 沒有數字 | n=2048：0.65／0.42 ms |
| 3 bit，2^-100 | 摘要說 2–8 bit，沒有 3-bit 的數字 | 沒有 3-bit 列 | Phase A：1.11／0.78、0.96／0.69、0.94／0.68 ms；Phase B：0.86／0.57（≤ 0.59）、0.71／0.50（≤ 0.54）、0.63／0.43（≤ 0.48）ms |
| 4 bit，2^-94 | 8.65 ms【論文，6258R】→ 2.70 ms【換算】 | 3.6 ms【論文，6258R】→ 1.13·f ms【換算】 | Phase A：1.68／1.20、1.32／0.94、1.25／0.90 ms；Phase B：1.15／0.73（≤ 0.78）、0.94／0.67（≤ 0.69）、0.80／0.55（≤ 0.59）ms |
| 4 bit，2^-100 | — | — | Phase B：1.18／0.78（≤ 0.82）、0.93／0.68（≤ 0.70）、0.82／0.54（≤ 0.56）ms |
| 6、8 bit | 8.92、57.34 ms（6258R） | 8.43、25.11 ms（6258R） | 需要新的 NTRU 參數，不建議追 |

- 4-bit 和 BatchBoot、GP25 的比較只在 n=2048，而且要連同這些條件一起寫：它們的數字是 BatchBoot Table 4 的（6258R，單執行緒，2^-94）；我們 Phase B 的 4-bit 列 σ_e 的空間很小（2^-94 時 σ_e 2.24／2.00／2.66）；如果 G-S5 讓 Q 少一個 bit，成本會多 3 %–11 %【模型】；Phase B 的 Q（S5）和 Q′（S4）都是暫定值。在這些條件下，n=2048 的 Phase B 4-bit 2^-94 用保守的一端，對 GP25 快 ×2.27（`hexl`）／×3.47（`auto`）；對 BatchBoot，`hexl` 在 f = 1 時慢 ×0.95（打平點 f = 1.06），`auto` 快 ×1.45（打平點 f = 0.69）【換算】。
- 3-bit 在 2^-100 是 2-bit 對等設定時間的 ×0.73／×0.71／×0.79（`hexl`）、×0.71／×0.71／×0.72（`auto`）【實測】，模型估 ×0.70–0.76。
- Phase B 的 9 個指令和它們的 σ_e、p_fail 見 `docs/IMPROVEMENTS.md` R4-4 第二部分；Phase A 的見 R4-4 第一部分。
- BatchBoot 的 4-bit 和 2-bit 幾乎一樣快（3.6 對 3.57 ms），因為 Q = 2^64 有空間。NTRU 的 DvW 上限把 VAR8 的 Q 限制在 2^24.6 左右，VAR16–VAR128 的 Q 還是外推的暫定值，所以我們的成本隨訊息寬度上升。

## 3. 金鑰大小

我們的數字是報表 sizes 那一行的 MiB（2^20 byte）【實測】。`hexl` 的 BSK 是 NTT domain 的 8-byte word；kernel back end（`-DKERNELS=AUTO`、`NTRU_KERNELS=auto|avx512|ifma`）把 BSK 存成 32-bit 的 u32 panel，大小約一半。GP25 和 BatchBoot 的數字是 BatchBoot Table 4 的（6258R，batch 2048，2^-120）【論文，BatchBoot Table 4】，只有 n=2048 的這一組；MB 當成 10^6 byte【假設】。兩邊都是記憶體裡的大小，格式不同：我們是 NTT domain 的 64-bit 或 32-bit word，它們沒有寫。

| n | 設定 | BSK（`hexl`／panel） | KSK | two-key KSK | 總和（`hexl`／panel） |
| --- | --- | --- | --- | --- | --- |
| 2048 | 今天的對等設定 | 48.52／24.26 | 64.00 | — | 112.52／88.26 |
| 2048 | 第 1 項的 preset | 38.81／19.41 | 24.00 | 0.31 | 63.12／43.72 |
| 2048 | **最後的 preset** | 38.81／19.41 | 24.00 | 0.31 | **63.12／43.72** |
| 2048 | Phase B 3-bit／4-bit 2^-94／4-bit 2^-100 | 40.97／20.48、64.69／32.34、64.69／32.34 | 24.00、32.00、32.00 | 0.31 | 65.28／44.80、97.00／64.66、97.00／64.66 |
| 2048 | GP25（AmortBoot）Boot2 | | | | 17.1 MB = 16.31 MiB |
| 2048 | BatchBoot Boot2 | | | | 59.6 MB = 56.84 MiB |
| 4096 | 今天的對等設定 | 42.50／21.25 | 80.00 | — | 122.50／101.25 |
| 4096 | 第 1 項的 preset | 34.00／17.00 | 32.00 | 0.66 | 66.66／49.66 |
| 4096 | **最後的 preset** | 32.25／16.12 | 32.00 | 0.66 | **64.91／48.78** |
| 4096 | Phase B 3-bit／4-bit 2^-94／4-bit 2^-100 | 32.25／16.12、46.25／23.12、48.50／24.25 | 48.00、64.00、64.00 | 0.66 | 80.91／64.78、110.91／87.78、113.16／88.91 |
| 8192 | 今天的對等設定 | 28.44／14.62 | 192.00 | — | 220.47／206.66 |
| 8192 | 第 1 項的 preset | 28.44／14.62 | 64.00 | 1.44 | 93.91／80.09 |
| 8192 | **最後的 preset** | 31.08／15.54 | 64.00 | 1.44 | **96.52／80.98** |
| 8192 | Phase B 3-bit／4-bit 2^-94／4-bit 2^-100 | 31.08／15.54、42.66／21.33、45.70／22.85 | 96.00、128.00、128.00 | 1.44 | 128.52／112.98、172.09／150.77、175.14／152.29 |

n = 4096／8192 的 GP25 和 BatchBoot：沒有公布的 2-bit 數字。

各項對金鑰的影響：
- 第 1 項：KSK 在 Q′ 上，64 → 24、80 → 32、192 → 64 MiB【精確】；n = 2048／4096 的 accumulator 從 L5 變 L4，BSK 48.52 → 38.81、42.50 → 34.00 MiB。
- 第 2 項：u32 panel 把 BSK 減半（只有 kernel back end）。
- 第 3 項（Stack A）：BSK 對第 1 項的 preset 是 0 %／−5.1 %／+9.3 %（38.81 → 38.81、34.00 → 32.25、28.44 → 31.08 MiB）【精確】。

結論：n=2048 最後的 preset 只有在 panel 的儲存（43.72 MiB）才低於 BatchBoot 的 56.84 MiB；預設的 `hexl` build（63.12 MiB）比它大。GP25 的金鑰還是比我們小很多。讓金鑰和 back end 無關的做法（參照路徑也用 32-bit 的 BSK 列）列在第 10 節。

## 4. 多執行緒與 batch latency

我們：最後的 preset 加 `-DTHREADS=4`，同一次執行裡 T = 1 和 T = 4 各跑一次（`BENCH_THREADS=1,4`），開發機【實測】：

| n | back end | T = 1 一個 batch（s） | T = 4 一個 batch（s） | T = 4 的加速 |
| --- | --- | --- | --- | --- |
| 2048 | `hexl`／`auto` | — | 0.98／0.60（每個 message 478.4／294.9 µs） | ×3.44（3.39–3.65）／×3.68（3.60–3.72） |
| 4096 | `hexl` | 6.15、6.72 | 1.73、1.97 | ×3.56、×3.41 |
| 4096 | `auto` | 4.03、4.04 | 1.07、1.05 | ×3.78、×3.84 |
| 8192 | `hexl` | 10.48、10.56 | 3.00、2.93 | ×3.49、×3.61 |
| 8192 | `auto` | 6.90、6.88 | 1.88、2.00 | ×3.68、×3.45 |

- n=2048 是 R4-3 b 部分的計時（4 對）；n = 4096／8192 是 S6 計時的 TH 組，每種 back end 兩次。每個執行緒數的密文都相同。
- T = 4 的效率是 0.85–0.96，每個 message 的 core time 比 T = 1 多 4 %–17 %【由實測推算】。
- BatchBoot：Boot8（8-bit，batch 4096）在 16 個執行緒快 ×6.99，T = 4 快 ×3.52（Table 12：102.8 → 29.2 s）【論文】。GP25：不明（BatchBoot 量 AmortBoot 時用單執行緒，GP25 自己的全文沒有讀到）。
- c8a.xlarge 的拓撲要在 c8a 的實驗裡用 `lscpu` 確認。AWS 的 C8a 頁面說每個 vCPU 是一個沒有 SMT 的實體 core（文件審查時網路搜尋的摘要，這裡沒有驗證【假設】）；第三輪假設它是 SMT，這個說法不再當成事實。即使每個 vCPU 是一個 core，記憶體頻寬和快取的共用也和開發機不同，所以開發機的加速不能搬到 c8a。
- 主要的比較仍是單執行緒的表。

## 5. IFMA 與沒有 IFMA 的 CPU

- **kernel back end，沒有 IFMA 的 AVX-512 CPU：** 開發機上用 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto` 模擬（back end 改用 U32 的 engine 和 U32 block）。`auto` 慢 ×1.084／×1.118／×1.086（對等設定）、×1.123／×1.116／×1.149（最後的 preset）【實測，模擬】。這是軟體開關，不是在 Cascade Lake 上量的。第三輪沒有 IFMA 時慢 ×1.34–1.38（那時只有 HEXL 的 NTT）。
- **預設的 `hexl` build，沒有 IFMA：** 慢約 ×1.3【實測，R4-2 b 部分的計時：3.737 對 2.942 ms／message，沒有成對】。
- **沒有 AVX-512 的 CPU：** `auto` 選 scalar block，比 `hexl` 慢（scatter／split ×1.8–2.3，single ×4.3–4.7【實測，熱的微基準】）。這種 CPU 要用 `hexl`。`KERNELS=AUTO` 選的是硬體支援的最寬指令集，不是最快的那一個。
- 對第 8 節 f 的影響：BatchBoot 用 FFT，不用 IFMA（第 7 節）。在 6258R 這種沒有 IFMA 的 AVX-512 CPU 上，我們的 kernel back end 只會慢 ×1.08–1.15，不再是第三輪的 ×1.35，所以不需要另外補 32-bit lane 的 NTT 路徑；速度主張仍要寫明用的是哪一種 back end。

## 6. 這一輪在開發機上量的數字（R4，【實測】）

- 計時：2026-12-11 04:59–07:28 和 09:52–12:40 UTC（中間 container 重開；重開時正在量的那組從頭重量，不跨 session 配對）。開發機是 4 vCPU 的 Intel Xeon（family 6 model 173，2.30 GHz，有 AVX512-IFMA），量的時候機器上沒有其他工作（其他 process 最多佔 0.039 個 CPU）。每一次執行都驗證過解密，kernel back end 也和要求的相同。
- 做法：一輪把一組的每個 binary 各跑一次，環境（`hexl`、`auto`，部分加上關掉 IFMA 的 `noifma`）一輪一輪交替，偶數輪正序、奇數輪倒序。所以 X ÷ O、X ÷ P 用同一輪的執行，auto ÷ hexl 用相鄰兩輪的同一個 binary。原始程式 O_n 每輪都在清空的環境下跑。
- 輪數：AG 組每個環境 8 輪（`noifma` 6 輪），其他組 6 輪；比計畫的 ≥ 10 對少。中位數的標準誤差用 1.2533·sd/√k【假設：常態近似】；k 個成對比值的最小到最大，涵蓋母體中位數的機率是 0.992（k = 8）／0.969（k = 6）【精確，對獨立同分佈的比值】。

**2-bit 和 Phase A（AG 組；ms／message，中位數，`hexl`／`auto`／`noifma`）**

| binary | n=2048 | n=4096 | n=8192 |
| --- | --- | --- | --- |
| 原始程式 O | 7.327／7.195 | 6.193／5.997 | 5.891／5.899 |
| 對等設定 P | 2.373／1.697／1.837 | 2.067／1.437／1.600 | 1.850／1.259／1.370 |
| 第 1 項 R | 1.950／1.363 | 1.693／1.186 | 1.732／1.235 |
| 最後的 preset S | 1.644／1.099／1.227 | 1.456／0.986／1.094 | 1.318／0.865／1.019 |
| Phase A 3-bit A3 | 2.369／1.661 | 2.008／1.437 | 2.063／1.497 |
| Phase A 4-bit A4 | 3.608／2.554 | 2.685／1.948 | 2.761／1.987 |
| VAR16（n=2048 的 4-bit）／VAR64（n=4096 的 3-bit） | 3.212／2.299 | 1.695／1.209 | — |

| 比值（中位數 ± 標準誤差） | n=2048 | n=4096 | n=8192 |
| --- | --- | --- | --- |
| R/P（第 1 項），`hexl`／`auto` | 0.824 ± 0.008／0.791 ± 0.010 | 0.816 ± 0.008／0.823 ± 0.017 | 0.952 ± 0.032／0.991 ± 0.016 |
| S/R（第 3 項單獨） | 0.841 ± 0.011／0.803 ± 0.007 | 0.866 ± 0.007／0.844 ± 0.010 | 0.772 ± 0.014／0.709 ± 0.012 |
| S/P（第 1 + 3 項） | 0.693 ± 0.007／0.638 ± 0.009 | 0.706 ± 0.007／0.671 ± 0.018 | 0.734 ± 0.026／0.701 ± 0.013 |
| S_auto ÷ P_hexl（第 1 + 2 + 3 項） | 0.462 ± 0.005 | 0.482 ± 0.011 | 0.479 ± 0.016 |
| A3/P | 0.998／0.963 | 0.960／0.984 | 1.095／1.177 |
| A4/P | 1.513／1.501 | 1.322／1.329 | 1.462／1.609 |
| auto ÷ hexl：P／R／S | 0.716／0.694／0.665 | 0.691／0.694／0.672 | 0.687／0.721／0.647 |
| noifma ÷ auto：P／S | 1.084／1.123 | 1.118／1.116 | 1.086／1.149 |

- 和 R4-3 b 部分的計時（R4 = S/R，R5 = S/P）比：12 個比值（3 個 n × 2 種 back end × 2 種比值）的差都在兩邊標準誤差合起來的 2 倍以內，也就是一致。差最大的是 n=8192 `hexl` 的 S/P（0.734 對 0.772，2 倍標準誤差是 0.054）。
- 預期值（設計和前幾步的模型）和實測大多在 ±0.03 以內。比較明顯的差別：n=2048 `auto` 的 R/P 是 0.791，比 S3a 量的 0.835 低（第 1 項在 `auto` 下省得比較多）；n=8192 `hexl` 的 X/P 比值偏低，原因是那組 P 的 `hexl` 執行比較慢（第 2 節）。

**Phase B 和 4c（GB、G4c 組；`hexl`／`auto`）**

| n | binary | ms／message | ÷ P | c8a ms【換算】 |
| --- | --- | --- | --- | --- |
| 2048 | 3-bit 2^-100（B3） | 1.813／1.230 | 0.732／0.709 | 0.855／0.572 |
| 2048 | 4-bit 2^-94（B4a） | 2.426／1.594 | 0.999／0.910 | 1.148／0.730 |
| 2048 | 4-bit 2^-100（B4b） | 2.487／1.698 | 1.013／0.962 | 1.181／0.777 |
| 2048 | 2-bit 2^-100，4c + Stack A | 1.372／0.910 | 0.558／0.529 | 0.650／0.421 |
| 2048 | NAND，4c + Stack A | 1.326／0.843 | 0.539／0.478 | 0.617／0.393 |
| 4096 | B3 | 1.539／1.097 | 0.711／0.708 | 0.709／0.502 |
| 4096 | B4a | 2.032／1.447 | 0.946／0.927 | 0.935／0.668 |
| 4096 | B4b | 2.044／1.437 | 0.946／0.935 | 0.934／0.677 |
| 4096 | NAND，4c + Stack A | 1.244／0.865 | 0.578／0.566 | 0.570／0.403 |
| 8192 | B3 | 1.321／0.904 | 0.786／0.717 | 0.625／0.427 |
| 8192 | B4a | 1.697／1.164 | 1.009／0.916 | 0.800／0.545 |
| 8192 | B4b | 1.713／1.145 | 1.011／0.914 | 0.819／0.542 |
| 8192 | NAND，4c + Stack A | 1.171／0.776 | 0.693／0.623 | 0.558／0.362 |

- n=2048 NAND（G4c 組）：第 1 項、h = 46 是 2.023／1.361 ms（P 的 0.831／0.777）；h = 35 的 4c，l_pos = 8 是它的 0.963／0.990，l_pos = 7 是 0.773／0.782。模型估 0.930／0.973 和 0.769／0.772。
- Phase B 的模型估 B3、B4a、B4b ÷ P 是 0.724／0.974／1.002（n=2048 `hexl`）等【模型】；九格、兩種 back end 的實測和模型差 −0.034 到 +0.033。
- R4-3 b 部分的計時（R1–R7：2^-100 點、profile、preset 對 S1、對等設定、尖峰 RSS、多執行緒）見 `docs/IMPROVEMENTS.md` R4-3 b 部分的「VM 計時」；這次沒有重量的就沿用。

## 7. 讀 BatchBoot artifact 發現的事

`batchBoot.zip`（sha256 `fef65fa6…b29558`）。下面的路徑都相對於解壓後的目錄，行號是這個版本的。這些只讀程式碼和做編譯檢查，沒有執行（第 12 節）；在 c8a 上跑過、和作者確認之前，都不能當成論文的事實。

### 7.1 運算後端

- 用的是 MOSFHET 的 SPQLIOS AVX-512 double FFT（`third-party/MOSFHET/Makefile.def` 第 12 行 `FFT_LIB = spqlios_avx512`），64-bit torus（沒有設定 `TORUS32`）。
- 沒有用 HEXL，也沒有用 IFMA。
- GP25 的程式也是 MOSFHET 的作者寫的，可能同樣是 FFT【推論，沒有讀到 GP25 的程式】。如果是這樣，BatchBoot 對 GP25 的倍數在運算上不受 IFMA 影響，換到 c8a 時主要剩下記憶體和快取的差異。

### 7.2 三處會讓計時偏快的地方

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

這是 benchmark 用的程式，不一定代表他們論文的實際參數。

### 7.3 層數模型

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
- c8a 換算（f = 1）約 2.7–2.9 ms。這種情況下，用第 2 節換算的保守一端，我們 n=2048 的對等設定快 ×2.3–2.5（`hexl`）／×3.2–3.5（`auto`），最後的 preset 快 ×3.3–3.6（`hexl`）／×5.0–5.4（`auto`）。

以上都是【模型】乘上【換算】。

要實作「金鑰涵蓋整個環」的版本，得改 EMPmul 的最高層。artifact 的 `IMPmul_positive`／`IMPmul_negative` 要求 3·4^i < n。n=2048 時最後一項（最後一個非零位置，最大 2047）需要 4^5 = 1024 這一位（第 6 個 base-4 位數），而 3·4^5 = 3072 > n，會讀到負的索引。可行的改法：
- 最高位改成 1-bit 層；或
- 加上循環 gap 的條件，把最後一項改成 n − p 的負向位移，再套一次 τ_{−1}。

這屬於研究設計的決定，沒有寫。`bb_fair fixed` 只處理第 2、3 點（第 12 節）。

### 7.4 BatchBoot、GP25 和我們重疊的部分

| BatchBoot／GP25 | 我們 | 關係 |
| --- | --- | --- |
| BatchBoot 的 EMPmul δ=2：one-hot 4 把金鑰、每個輸入只分解和轉換一次、τ_{−1} 併進金鑰（Bernard–Joye）、hoisting | P2 | 同一個想法；BatchBoot 先發表 |
| BatchBoot 的 δ = 3、4 分析和 approximate gadget | Stack A（第 3 項：每層 2／3 bit、每層自己的 gadget、捨去最低位 digit） | 兩邊都有；BatchBoot 先發表。只有 NTRU 特有的部分是我們的：捨去項依 p² 縮放的雜訊、每層 schedule 的搜尋【推論】 |
| BatchBoot 的多執行緒 | 多執行緒（第 5 項） | 兩邊都有 |
| GP25 的 sparse-secret encapsulation（Rlk）和較小的 h | two-key、4c（h = 35／23） | GP25 的想法 |
| — | 第 1 項：在升高的模數 Q′ 用 dense 金鑰 F 做 external KS | 只有我們；文獻還沒查完，在查完之前不主張新穎性 |
| — | 第 2 項：不需逐層修正的 NTT、IFMA 的乘加 block | 實作上的工作，只有我們【推論】 |
| — | K_0 用精確 gadget 推出 | 只有我們；不能和 Stack A 同時用 |
| — | sign 併進第一層、X^{±a} 移到內積外、in-place scatter、奇數層 | 只有我們（BatchBoot 沒有）。sign 併進第一層（和 X^{±a} 的兩個方向）來自三元金鑰；in-place scatter 和奇數層是一般的實作選擇，RLWE 也能用 |
| — | P0-A 推出最低位 digit 的 transform、P0-B 延後取模 | 只有我們（需要精確 gadget 和精確 transform，單一 digit 的 FFT 用不到） |
| sparse packing（RLWE → MLWE）、batched circuit bootstrapping | — | 只有 BatchBoot |

BatchBoot 沒有引用任何 NTRU 的 amortized bootstrapping（包括 TCHES／ePrint 2026/068）。

## 8. BatchBoot 對 GP25 的倍數能不能搬到 c8a

- 唯一的共同基準是 GP25：在 6258R 上 8.09 ms，在 c8a 上 2.53 ms，相差 ×3.20。
- 定義 f = GP25 從 6258R 到 c8a 的加速 ÷ BatchBoot 的加速。BatchBoot 在 c8a 上 = 3.57 × 2.53 ÷ 8.09 × f = 1.12·f ms。
- n=2048 各列的打平點（用第 2 節範圍的上端；f 比它大時我們比較快）：

| 我們的列 | `hexl` | `auto` |
| --- | --- | --- |
| 今天的對等設定 | 1.04 | 0.75 |
| 第 1 項的 preset | 0.85 | 0.60 |
| 最後的 preset | 0.73 | 0.48 |
| Phase B 4-bit 2^-94（對 Boot4 的 1.13·f） | 1.06 | 0.69 |

- 影響 f 的因素：
  - **IFMA。** BatchBoot 不用 IFMA（7.1 節）。如果 GP25 也是 FFT，f 在運算上接近 1。我們這邊，kernel back end 在沒有 IFMA 的 AVX-512 CPU 上只慢 ×1.08–1.15【實測，模擬】，預設的 `hexl` build 慢約 ×1.3（第 5 節）。
  - **記憶體。** BatchBoot 每個 accumulator 在 FFT domain 是 32 KiB，n=2048 時每個陣列 64 MiB，論文 Table 13 的 peak RAM 是 360 MB。我們 n=2048 最後的 preset 的尖峰 RSS 是 102.6 MiB（`hexl`）／84.0 MiB（`auto`）【實測】。6258R 和 c8a 的記憶體頻寬差很多，f 可能往兩個方向偏。
  - **兩次 GP25 量測不一定是同一個基準。** BatchBoot 的 Boot2 是 2^-120，用的是 8938ab5 之前的程式；TCHES 在 c8a 的重跑是 2^-101 到 2^-118，版本不明。BatchBoot 量到的 AmortBoot（8.09 ms）是 GP25 摘要 2-bit 數字（1.46 ms，機器和執行緒數不明）的 ×5.5。這些差異都會算進 f，方向是 f > 1，也就是 BatchBoot 在 c8a 上比 1.12 ms 慢。
  - **7.2 節的三點。** 和 f 無關，但會讓公布的 3.57 ms 偏低。

## 9. 對等條件

| 項目 | GP25 | BatchBoot | 我們 |
| --- | --- | --- | --- |
| 功能 | 2–8 bit LUT | 2–8 bit LUT、circuit bootstrapping、8-bit 指令集 | NAND、2-bit LUT、3／4-bit LUT（Phase A、Phase B 的 preset），都計時過 |
| p_fail 的根據 | 不明 | 只有解析式，沒有 FFT 誤差項，也沒有實驗 | 模型（對金鑰平均）；每個 preset 16 組金鑰的關卡，驗證變異數（最後一步在最終程式上重跑 25 條，全部 PASS）；尾巴測試 T1–T3 在 2^-10–2^-14，用它們自己的設定【實測】 |
| 安全度 | 不明 | 「>128」（lattice-estimator），但 7.2 節第 1 點的金鑰分佈沒有被估到 | 還沒估：Q′ 的 S4、Phase B 的 S5、σ_e = 1 和 σ_min 的 f_s、VAR8 的 DvW 餘裕、n = 4096／8192 的 base ring |
| 金鑰（2-bit） | 17.1 MB（n=2048） | 59.6 MB（n=2048） | 最後的 preset 63.12／64.91／96.52 MiB（`hexl`）、43.72／48.78／80.98 MiB（panel） |
| Batch latency（c8a） | 5.2／9.7／18.8 s【換算，假設 batch = n】 | 7.32 s（6258R）；c8a 約 2.3·f s | 最後的 preset 約 1.6／2.9／5.0 s（`hexl`）、1.1／2.0／3.3 s（`auto`）【換算】；batch 大小不同，比較時要寫明 |
| 執行緒 | 不明 | Boot8 在 16 執行緒快 ×6.99 | T = 4 快 ×3.4–3.8【實測，開發機】 |

## 10. 下一步方向（2027 年投稿）

### 投稿之前必做的

1. **c8a 上的同機實驗**（第 12 節），包括 kernel 的關卡 G-K0。
2. **安全度：** G-S4（Q′ 上的實例）、G-S5（VAR16–VAR128 的 Q；之後用 `lutpresets --acc-q` 重新推導 Phase B）、σ_e = 1 和 σ_min 的 f_s、用原版 DvW 確認 VAR8、n = 4096／8192 的 base ring；金鑰生成改用 CSPRNG（目前是 256-bit 種子的 mt19937_64）。
3. **p_fail 的證據：** R4 有每個 preset 16 組金鑰的關卡和 T1–T3 的尾巴測試；論文還需要每個 n 更大的尾巴測試，以及最高位 digit 對個別金鑰的偏差。
4. **來源：** 讀 GP25 的全文（每個 n 的參數、p_fail、金鑰大小、執行緒；目前的比較只靠摘要、TCHES 的重跑和 BatchBoot 的 Table 4）；拿 BatchBoot 正式發表的 USENIX Security 2026 版本，核對這裡引用的預印本 Table 4 和 Table 12。

### 加速與功能

| 方向 | 增益 | 代價與風險 | 新穎性 |
| --- | --- | --- | --- |
| c8a 上調 R-R2（block 工作列在頁內錯開的方向）、prefetch、key-major 的變體 | 幾 %【估算】 | 要在 c8a 上量。R4-3 b 部分的計時目標都達到，沒有跑調校的那一輪，所以 R-R2 還是原樣 | 無 |
| K_0 推出時的 IFMA52 D = 4／5（R-R8：每個 slot vector 2／4 次 stack 存取） | 只影響推出 K_0 的 build；沒有 preset 用 | 低 | 無 |
| k = 4 的層（要先過 G-k4） | 未知 | 要新的 gate 和雜訊模型 | 低（BatchBoot 分析過 δ = 4） |
| `PORTABLE` binary（給沒有 IFMA 的主機） | 部署方便 | 低 | 無 |
| 參照路徑也用 32-bit 的 BSK 列 | 金鑰和 back end 無關（`hexl` 也是 panel 的大小） | 中：參照路徑要改 | 無 |
| in-place 的 1-bit 尾層 | 只有有尾層的 build；最後的 preset 都沒有尾層 | 低 | 無 |
| 5 bit 以上的訊息 | — | 需要新的 NTRU 參數 | 不建議 |

R4 計畫裡沒有做的項目和原因：`BENCH_MODE=THROUGHPUT` 和 `freeze()`、`P2_SCHEDULE_ALT`、`LUT_PRESET`（決定不做）；profile 的計數器分執行緒（profile build 只用一個執行緒）；in-place 的 1-bit 尾層（最後的 preset 沒有尾層）；`PORTABLE`；k = 4 的層（G-k4）；`TWO_KEY_DIST`（備案）。

不建議：multi-value test vector 和 many-LUT（BatchCBoot 已經用了）；binary 稀疏金鑰；incomplete NTT；accumulator 陣列的 cache blocking；latency pipelining；GPU／FPGA；ring packing（NTRU 的雜訊放大問題）；5 bit 以上的訊息。

### 定位

- **A（有驗證過參數的快速 NTRU amortized bootstrapping）：** 前提是在公平條件下，n=2048 比 BatchBoot 快 ≥ ×1.3。換算的數字在 f = 1 時是 ×1.37（`hexl`）／×2.09（`auto`），但這要在 c8a 上用同一個 session 確認，並加上安全度和 p_fail 的帳目。
- **B（單一資料擁有者的批次加密謂詞運算）和 C（amortized bootstrapping 實務上的安全帳目）：** 和第三輪相同（第 11 節）。
- 哪些內容要放進 TCHES 的修訂版，由你決定；放進去的東西，對 2027 年的論文就是 prior work。

## 11. 投稿策略（USENIX Security 2027／ACM CCS 2027）

截稿日以各自的 CFP 為準；兩個會議都有多個投稿梯次。

**不要主張的：**
- preset 的任何安全度（S4、S5、f_s、VAR8 的 DvW 餘裕、base ring 都還沒估）。
- 把我們或 BatchBoot 的 c8a 數字當成量測；把開發機的數字當成論文數字。
- 「最小的金鑰」：GP25 的比較小。
- 不限定條件的「最快」：CKKS functional bootstrapping 在 65,536 個 slot 時是 0.15 ms（BatchBoot Table 5）。
- 每把金鑰的 p_fail ≤ 2^-120 已經證明，或 2^-14 以外的尾巴證據。
- 在 n = 4096／8192 和 BatchBoot 比（沒有公布的 2-bit 數字）；batch 大小不同時比 latency 而不寫明。
- BatchBoot artifact 的問題當成論文的事實（要先在 c8a 上跑、和作者確認）。
- P2、Stack A、4c 的新穎性（分別是 BatchBoot 的 EMPmul、BatchBoot 的 δ = 3／4 和 approximate gadget、GP25 的技術）；第 1 項的新穎性要等文獻查完。
- 把開發機的多執行緒加速搬到 c8a.xlarge。
- c8a 不會跑的設定（`noifma`）的 c8a 數字；用第三輪錨點算的預期值和新的換算放在一起。
- 「NTRU 在結構上勝過 RLWE」：每層的 transform 和乘加次數相同，差別在層數和常數。

**可以主張的（每一項都要寫出旁邊的條件，preset 的主張都要加上第 0 節的安全度條件）：**
1. 開發機上，第 1 + 2 + 3 項讓 2-bit 2^-120 每個 message 的時間變成今天對等設定的 ×0.462／×0.482／×0.479【實測】；每一項的倍數見第 2 節。
2. 換算到 c8a，最後的 preset 在三個 n 都比 GP25 快 ×3.10／×3.22／×3.40（`hexl`）、×4.73／×4.40／×5.40（`auto`，要加上 G-K0／Zen 5 的條件）【換算，保守的一端】；n=2048 在 f > 0.73（`hexl`）／f > 0.48（`auto`）時比 BatchBoot 公布的 Boot2 快。
3. 宣稱的 2^-120 是對金鑰平均的模型值；升高模數的 preset 另外有 16 組金鑰的關卡（驗證變異數；最後一步在最終程式上重跑六個 2^-120 的 preset，合併 r 0.9769–0.9832，全部 PASS【實測】）。尾巴的證據是 T1–T3 在 2^-10–2^-14。
4. 金鑰：最後的 preset 用 u32 panel 時 43.72／48.78／80.98 MiB，預設的 `hexl` build 63.12／64.91／96.52 MiB；n=2048 只有 panel 的儲存低於 BatchBoot 的 59.6 MB（56.84 MiB），仍比 GP25 的 17.1 MB 大。
5. 3-bit 2^-100 的時間是 2-bit 對等設定的 ×0.71–0.79【實測】，前提是 S5 的 Q 和 Q′ 的 S4。
6. 在沒有 IFMA 的 AVX-512 CPU 上（開發機關掉 IFMA 模擬），kernel back end 只慢 ×1.08–1.15【實測，模擬】；預設的 `hexl` build 慢約 ×1.3；沒有 AVX-512 時用 `hexl`。
7. n=2048 的 4-bit 2^-94，在第 2 節列的條件下和 BatchBoot Boot4、GP25 Boot4 比。

| 定位 | 需要的結果 | 比較適合 |
| --- | --- | --- |
| A. 有驗證過參數的快速 NTRU amortized bootstrapping | c8a 上三家加 TCHES 的表（再加上 TFHE-rs 和 OpenFHE CKKS 定位使用範圍）；所有參數組的 estimator 紀錄；p_fail 的關卡和尾巴測試；ablation（第 2 節每一項的倍數）；多執行緒。前提：公平比較下，n=2048 至少比 BatchBoot 快 ×1.3 | CCS |
| B. 單一資料擁有者的批次加密謂詞運算 | LT／EQ 類運算為主的應用，例如資料庫篩選、決策樹，只需要 1–2 bit。要做 gate library、端到端應用和 threat model | USENIX Security |
| C. amortized bootstrapping 實務上的安全帳目 | 三家的金鑰分佈熵（δ）、亂數來源、每把金鑰的 p_fail 差異、benchmark 的陷阱。第 7.2 節是現成的素材，但要先在 c8a 上量出影響並和作者確認 | 兩邊都可以，當成一節或主軸 |

建議：先做第 10 節的必做事項。c8a 上公平比較確認快過 BatchBoot ×1.3 時走 A（+C 一節）；不夠時走 B（+C）。

**新穎性的寫法：**
- P2 寫成 BatchBoot EMPmul 的 NTRU 版本，只主張 7.4 節列的差異。
- Stack A 引用 BatchBoot 的 δ = 3／4 和 approximate gadget，只主張 NTRU 特有的部分。
- two-key 和 4c 引用 GP25。
- 真正新的部分要靠第 1 項（查完文獻之後）、C 類的帳目，或 B 類的應用。

## 12. 最小實驗計畫（c8a）

全部在同一台 c8a.xlarge、同一個 session 跑，單執行緒，固定 core，交錯執行，每個數字 100 次平均（`-DBENCH_ITERS=100`）。

**TCHES 原始程式（tag `baseline`）：** 要重現 3.41／3.01／2.68 ms，誤差在 ±5 % 內，才能確認機器狀態。

**我們：對等設定和最後的 preset。** 每個 binary 都跑三次：`NTRU_KERNELS=hexl`、`NTRU_KERNELS=auto`、`HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`。

```bash
# n=2048 對等設定：P2 VAR8 L5 + KS(4,8,4)
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 -DMSG_BITS=2 -DKERNELS=AUTO -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# n=4096 對等設定：P2 VAR8 L5 + KS(8,5,6)
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DKS_PARAM=SHORT -DMSG_BITS=2 -DKERNELS=AUTO -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# n=8192 對等設定：P2 VAR8 L4 + KS(8,6,5)
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DKS_BQ=8 -DKS_DROP=5 -DMSG_BITS=2 -DKERNELS=AUTO -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# n=2048 最後的 preset
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A4,3/A4,3/A4 -DKERNELS=AUTO -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# n=4096 最後的 preset
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,2/A4 -DKERNELS=AUTO -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# n=8192 最後的 preset
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4 -DKERNELS=AUTO -DBENCH_ITERS=100 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

- **Phase B 的 3-bit、4-bit：** `docs/IMPROVEMENTS.md` R4-4 第二部分的 9 個指令，加上 `-DKERNELS=AUTO -DBENCH_ITERS=100`。
- **雜訊：** 上面的設定改成 `-DSELECTED_FUNC=FAILURE_PROBABILITY -DFAIL_TRIALS=160 -DFAIL_KEYS=16`。
- **多執行緒：** 最後的 preset 加 `-DTHREADS=4 -DBENCH_THREADS=1,2,3,4 -DBENCH_ITERS=20`，`OMP_PROC_BIND=close OMP_PLACES=cores`，`NTRU_THREAD_SCHED=dynamic` 和 `static` 各一次；先記下 `lscpu`、`numactl -H` 和 `OMP_DISPLAY_ENV=true` 的輸出；T = 4 時另外跑 STREAM 看記憶體頻寬。
- **kernel 的關卡 G-K0：** 在 repository 的根目錄跑 `sh scripts/experiments/kernels/build_and_run.sh > results_c8a.txt 2>&1`，把整個檔案送回來（`scripts/README.md` 的 `experiments/` 一節）。
- **GCC 14：** 可以另外用 GCC 14 的 `-march=znver5` 編一次，看 Zen 5 的程式碼產生有沒有差別（選做）。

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

- `pub` 是 artifact 原本的 Boot2，應該接近論文的 3.57 ms 乘上機器差異。`fixed` 是同樣的金鑰分佈，但第一個位置和每個 gap 固定 d_gap 位、最後一項固定 d_end 位（總層數仍隨不同位置的個數小幅變動，約比 `pub` 多 ×1.10）；`a` 是完整 64 bit；輸入會重抽，避開 7.2 節的初始化 bug。
- 每個 process 只跑一次，重複執行 20 次以上取平均。也跑 `pub 4` 當 4-bit 的參考。
- 兩者的差距量的是 7.2 節的第 2、3 點。第 1 點（金鑰只在前段）要用 7.3 節說的改法另外實作。
- 開發機上沒有執行 BatchBoot 的 artifact（下載的程式不在這台機器上執行），只做了編譯檢查；數字要在 c8a 上量。

**GP25：**
- 用 commit `8938ab5`（2026-08-17 修 rejection sampling）之後的版本，跑 TCHES 比較用的 2-bit 參數組，應該重現 2.53／2.36／2.29 ms。
- 記錄 p_fail、h、q/σ_e、金鑰大小、運算後端（FFT 或 NTT）和金鑰生成的 gap 規則。

**沒有 IFMA 的機器（例如 Cascade Lake）：** 重跑 GP25 和 BatchBoot `pub 2`，應該接近 8.09／3.57 ms。這樣就能直接量到 f。也跑我們的 `NTRU_KERNELS=auto` 和 `hexl`，確認第 5 節的模擬。

## 13. 檔案

- 這一輪的計時、關卡和金鑰大小都抄在本文件和 `docs/IMPROVEMENTS.md` 裡。原始紀錄在開發機的筆記目錄，不在 repository 裡（container 回收後就不在了）。
- `scripts/experiments/batchboot/`：`build.sh`、`bb_fair.c`、`layers.py`（說明見 `scripts/README.md`）。
- `scripts/experiments/kernels/build_and_run.sh`：G-K0 的量測。
- `scripts/noise_model.py`：p_fail、σ_e、金鑰大小和成本的模型（`eval`、`lut`、`twokey`、`lutpresets`、`schedule`）。

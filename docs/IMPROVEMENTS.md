# NTRU Amortized Bootstrapping：改進實作紀錄

對應文件：「NTRU Amortized Bootstrapping 實作改進方向」（Dec 5, 2026）。

這份紀錄依文件的「量測與回報」格式，說明每一項改了哪裡、怎麼編譯驗證，以及在開發機上量到的數字。開發機不是論文用的 c8a.xlarge，所以時間只看倍數；換算到論文機器的數字一律標【估算】。

第一輪做了 P0、P1、P2 和必修項目；第二輪補完 P2 的「K_0 不儲存」，並實作 P3 的三項（P3-B、P3-C、P3-A）。第四輪（R4）做了使用者的五項要求（見第 1 節的 R4 總結和第 3 節的 R4-0 到 R4-5）。

## 1. 總覽

| 項目 | 狀態 | 驗證 |
| --- | --- | --- |
| 匯入原始程式（tag `baseline`） | — | 重現每個 message 368／320／286 個 external product，驗證 PASS |
| P0-0 計數與分段計時 | 完成 | 原始程式主迴圈每個 message 2,207.6 次 transform（n=2048） |
| P0-A accumulator 留在 NTT domain、最低位 digit 不做 transform | 完成，輸出逐位元相同 | TEST：每個乘積之後，全部 accumulator 都相同 |
| P0-B 內積延後取模 | 完成，輸出逐位元相同 | TEST：同上，另外對照 reducer、kernel、key switch |
| P0-C 修正雜訊模型 | 完成：C++ 模型與 Python 腳本 | 重現文件 P0-C 表；實測 RMS 與模型差距在 ±4% 內 |
| P1 程式（Q、雜訊、gadget 寬度可設定） | 完成 | 論文參數組仍逐位元相同 |
| P1 參數（VAR2／VAR4／VAR8、短 KS） | 完成；安全度要用原版 estimator 確認 | 雜訊實測與模型比對 |
| 必修 1、4、6，量測與回報 | 完成 | — |
| 必修 2、3、5 | 輸入與紀錄樣板已備；β 和 λ0 要用原版 Sage 跑 | — |
| P2 2-bit 選擇 | 完成（`-DENABLE_P2=ON`）；第二輪補上 K_0 不儲存（`-DP2_DERIVE_K0=ON`） | 單層 phase、每層雜訊、端到端解密 |
| P3-B KSK | 完成：32-bit 儲存，KSK 減半；ring packing 依文件結論不做 | KSK 的值都小於 q < 2^32（keygen 檢查）；`[extKS]` 在同一份 32-bit 金鑰上逐位元相同 |
| P3-C 多位元 LUT | 完成（`-DMSG_BITS=k`）；2-bit 可用；3-bit 在現有參數下只有 n=8192 VAR8 換更長的 KS gadget 才到 2^-64，其他要更大的 q | test vector 全指數檢查；三條路徑端到端、串接 bootstrap；雜訊對 p 版模型 |
| P3-A two-key | 完成（`-DTWO_KEY=ON`）；安全度要用原版 estimator 確認 | key switch 雜訊對模型；NAND 在三條路徑端到端 |
| 獨立審查後的修正 | 完成（兩輪） | 第一輪 5 個領域、第二輪 4 個領域各一位審查員；確認的問題全部修正，第二輪的修正再由兩位核對 |

commit 清單見最後一節。程式（P0、P2、P3）和參數（P1）分開提交。

### R4（第四輪）總結：使用者的五項

| 項目（使用者的要求） | 做了什麼（選項；預設是否改變） | 預期（使用者／設計） | 量到的（開發機）[M] | c8a【估算】 | 說明 |
| --- | --- | --- | --- | --- | --- |
| 1. 在 dense 金鑰下、用升高的模數做 external KS | `KS_QBITS`（要 `TWO_KEY`）；預設不變 | 對等設定的 ×0.82（n = 2048／4096）、×1.0（n=8192）；KSK 64／80／192 → 16／32／64 MiB [Mod，COMP3 第 7 節 #1] | R/P（第 1 項的 preset 對對等設定）`hexl` ×0.824／×0.816／×0.952、`auto` ×0.791／×0.823／×0.991 [M，S6 計時]；R4-2 第一部分的計時 ×0.842／×0.836（`hexl`）、×0.835／×0.815（`auto`），R4-5 的計時 n=8192 ×0.982 [M]。KSK 64 → 24、80 → 32、192 → 64 MiB [Exact]（n=2048 用 Q′ = 2^26 的 3 位 gadget；16 MiB 要 b = 28）；金鑰總和 112.5 → 63.1、122.5 → 66.7、220.5 → 93.9 MiB（`hexl`）[M] | 第 1 項的 preset：0.92／0.82／0.78 ms（`hexl`）、0.65／0.58／0.57 ms（`auto`） | n=8192 主要是省金鑰；要等 S4 和 f_s 的估算 |
| 2. Kernel：IFMA 乘加做 register blocking、不需逐層修正的 NTT | `KERNELS`（build 預設 `HEXL`）／`NTRU_KERNELS`（執行時）；預設不變 | 整體快 ×1.3；n=2048 對等設定 1.25 → 0.95 ms，即 ×0.76（第三輪的舊錨點）[Mod／E，COMP3 #2] | 對等設定 `auto` ÷ `hexl` ×0.716／×0.691／×0.687 [M，S6]，也就是快 ×1.40／×1.45／×1.46；R4-2 b 部分 ×0.683／×0.703／×0.746（MAC ×0.265、transform ×0.95）[M] | 對等設定 1.105 → 0.814、1.006 → 0.704、0.825 → 0.572 ms | `auto` 的換算要等 c8a 的 G-K0；沒有 IFMA 的 AVX-512 CPU 慢 ×1.08–1.12 [M，模擬]；沒有 AVX-512 時用 `hexl` |
| 3. 捨去最低位 digit，加上 2/3-bit 混合層（Stack A） | `P2_SCHEDULE`、`ACC_DROP_BITS`；預設不變 | ×0.78–0.86 [Mod，使用者／COMP3 #3] | 第 3 項單獨：n=2048 的 2^-100 點對對等設定（同一個 KS）`hexl` ×0.798、`auto` ×0.734 [M，R4-3 b]；在第 1 項之後（S/R）`hexl` ×0.841／×0.866／×0.772、`auto` ×0.803／×0.844／×0.709 [M，S6]，預期 ×0.822／×0.842／×0.764（`hexl`）[Mod]。第 1 + 3 項（S/P）`hexl` ×0.693／×0.706／×0.734、`auto` ×0.638／×0.671／×0.701 [M，S6] | 最後的 preset：0.76／0.71／0.61 ms（`hexl`）、0.52／0.48／0.40 ms（`auto`） | S/P 和 R4-3 b 的 R5 都是第 1 + 3 項合起來的增益 |
| 4a. 3/4-bit LUT | Phase A、Phase B 的指令（第 3 節 R4-4，都加 `-DKERNELS=AUTO`）、`lutpresets`；沒有 `LUT_PRESET` | 「3-bit 到 2^-100 約等於一次 NAND」；4-bit 2^-94 1.68／1.45／1.07 ms（舊錨點，第 1 + 3 項，`hexl`），換成比值是對等設定的 ×1.34／×1.33／×1.34【估算】 | 3-bit 2^-100：A3/P ×0.998／×0.960／×1.095、B3/P ×0.732／×0.711／×0.786；4-bit 2^-94：A4/P ×1.513／×1.322／×1.462、B4a/P ×0.999／×0.946／×1.009（都是 `hexl`）[M，S6]。S6 沒有量 NAND 的列 | Phase B 3-bit：0.86／0.71／0.63 ms（`hexl`）、0.57／0.50／0.43 ms（`auto`）；4-bit 2^-94：1.15／0.94／0.80、0.73／0.67／0.55 ms | Q 是 S5 的暫定值，Q′ 的 S4 也還沒估 |
| 4b. 依訊息寬度調整 accumulator 雜訊 | `ACC_PARAM=VAR16`–`VAR128`（Q 是 S5 的暫定值） | 2-bit 用 ς² = 32 時 n=2048 ×0.82 [Mod，COMP3 #5] | VAR16 的 4-bit 對 Phase A 的 4-bit ×0.894（`hexl`）／×0.895（`auto`）；VAR64 的 3-bit 對 Phase A 的 3-bit ×0.843／×0.846 [M，S6]。2-bit 沒有量，所以不是同一個比較 | — | Phase B 的指令也用 VAR64 |
| 4c. two-key 配較小的 h（GP25 的技術） | `TWO_KEY_QSIGMA_BITS`、`HAMMING`、`L_POS`；預設不變 | ×0.77（δ = 9.44 bit）[Mod，COMP3 #6] | n=2048 NAND，h = 35 對 h = 46：l_pos = 7 ×0.773（`hexl`）／×0.782（`auto`），l_pos = 8 ×0.963／×0.990 [M，S6] | h = 35、l_pos = 7：0.73／0.49 ms | 是候選；要等 σ_min 的 f_s 估算 |
| 5. 多執行緒 | `THREADS`、`BENCH_THREADS`；預設一個執行緒 | throughput ×2.7–4.0 [M，第三輪 4 個執行緒的 mini-layer 測試] | throughput：4 個 process ×3.94 [M，R4-5]。一次 bootstrap 在 T = 4 的加速（不同的量）：×3.53–3.62 [M，R4-5]；最後的 preset ×3.44（`hexl`）／×3.68（`auto`）（n=2048，R4-3 b）、×3.41–3.56／×3.78–3.84（n=4096）、×3.49–3.61／×3.45–3.68（n=8192）[M，S6] | 不換算（c8a 的拓撲要用 `lscpu` 確認） | 每個 message 的 core time 比 T = 1 多 4 %–17 %（由實測推算） |
| 1 + 2 + 3 合起來 | — | S_auto ÷ P_hexl ×0.458／×0.485／×0.512 [Mod，最後的 `UNIT_COSTS`] | ×0.462／×0.482／×0.479 [M，S6] | 0.52／0.48／0.40 ms 對對等設定 `hexl` 的 1.105／1.006／0.825 ms | 以前的預期：S4 的 ×0.46–0.48／0.49–0.50／0.52–0.55、plan 的 ×0.444／0.467／0.502 |

- 本文件的【估算】就是 `docs/COMPARISON.md` 的【換算】，即 [E]：原始程式在 c8a 的時間 × 開發機上同一輪的比值（第 5 節、COMPARISON 第 1 節）。三個 n 的數字依序是 n = 2048／4096／8192。
- R4-5 的副作用（不屬於第 1–3 項）：工作區對齊到 64 byte，單執行緒的 build 在 n=2048 快 ×1.15 [M]。所以和第三輪數字的比較都跟著變：對等設定 `hexl` 的 c8a 約 1.10 ms，第三輪是 1.25 ms【估算】。
- 不給新選項時，輸出和 970a43f 逐位元相同（R4-0 的規則；證據在各步驟的 bitid 一節），只多了新的報表行。故意改變輸出的只有 R4 最後一步的 V5（two-key 的 σ_e 改用 V_2k = n·W·(σ_e² + 1/12)）。
- 每個 preset 的數字都要加上安全度的條件：S4、S5、f_s、VAR8 的 DvW 餘裕和 base ring 都還沒估（第 7 節）。

## 2. 編譯與執行

原本的指令照舊可用：

```bash
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

預設行為的差異：
- Bootstrap 改走 P0-A／P0-B 的新路徑，輸出和原本逐位元相同。
- FAILURE_PROBABILITY 預設跑 100 次，原本寫死 3 次。
- PARAM 不合法時，退回 CONFIG_AMORTIZED_2048。

新增的 CMake 選項只在**有傳入的那一次** `cmake` 生效，不會留在 CMakeCache.txt。所以在同一個目錄換實驗時，不會沿用上一次的參數。原有的 `ENABLE_PROFILE`、`ENABLE_MEMORY_CHECK` 維持原本會被 cache 的行為；每次 cmake 都會印出它們目前的值。

| 選項 | 值（預設） | 作用 |
| --- | --- | --- |
| `SELECTED_FUNC=TEST` | | 單元測試與逐位元比對（第 4 節），只接受 amortized 參數組 |
| `LEGACY_BOOTSTRAP` | `ON`／`OFF`（OFF） | 改用原本的 blind rotation，方便在同一份程式碼下對照時間 |
| `ACC_PARAM` | `PAPER`、`VAR2`、`VAR4`、`VAR8`、`VAR16`、`VAR32`、`VAR64`、`VAR128`（PAPER） | P1 的 accumulator 參數組。R4-4：`VAR16`–`VAR128` 的雜訊變異數是 16–128，要 `MSG_BITS` ≥ 2／2／3／3（雜訊不能比金鑰 f_Q = 1 + 2p f′ 寬：ς² ≤ 2p²，cmake 檢查；TEST、REJECT_SAMPLING 例外）；它們的 Q 是從 DvW 擬合外推的，沒有估算過（instance S5），`VAR128` 是實驗性的（第 3 節 R4-4） |
| `KS_PARAM` | `PAPER`、`SHORT`（PAPER） | P1 的短 external key switch，只建議搭配 VAR8，用在 2^-64 目標 |
| `KS_BQ`、`KS_DROP` | 2 的冪次（2–1024）、非負整數（無） | 直接指定 external key switch 的 gadget：base 和捨去的低位 bit 數，l_q = ⌈(log2 q − KS_DROP)／log2 KS_BQ⌉。兩個要一起給，不能和 `KS_PARAM=SHORT` 同時用；KS_DROP 超過 log2 q 時執行時報錯。用在 `docs/COMPARISON.md` 的 2-bit 對等設定，例如 n=2048 的 (4,8,4) 是 `-DKS_BQ=4 -DKS_DROP=4`；`noise_model.py eval` 用 `--Bq 4 --drop 4`。R4-1：有 `KS_QBITS` 時，這兩個是 **Q′ 上的** gadget（見下一列） |
| `KS_QBITS` | 22–30（不設） | R4-1：external key switch 改在升高的模數 Q′（2^b 以下最大、≡ 1 mod 2^14 的質數）上、用 dense 金鑰 F 做（第 3 節 R4-1）。只限 amortized 參數組，而且要 `TWO_KEY=ON`；不能和 `KS_PARAM=SHORT` 同時用。Q′ 必須大於參數組的 q（n=8192 不能用 b = 22），也不能等於 `ACC_Q`，否則 cmake 報錯。有 `KS_BQ`／`KS_DROP` 時它們是 Q′ 上的 gadget：l′ = ⌈(b − KS_DROP)／log2 KS_BQ⌉ 超過 4、或 KS_DROP ≥ b 時 cmake 報錯；沒給時用 `include/Param.h` 的預設 gadget（兩位）。沒有 `P_FAIL_CLAIM`、也沒有 `TWO_KEY_SIGMA` 時 cmake 會警告 |
| `ACC_Q`、`ACC_NOISE`、`ACC_WIDTHS`、`AUT_WIDTHS` | 例：`11778049`、`UNIFORM3`／`CBD16`／`TERNARY`、`6,6,6,6` | 單獨覆寫 accumulator 參數；雜訊變異數必須 > 0，而且不能超過金鑰 f_Q = 1 + 2p f′ 的變異數 2p²（R4-4；p = 2^MSG_BITS，NAND 和 native 參數組是 8），gadget 最多 15 位。R4-4：`UNIFORM<B>`、`CBD<η>` 寫成 1 到 4 位數、沒有前導 0，η ≤ 1024；變異數 > 8 時 cmake 警告 instance S5（第 3 節 R4-4）。R4-2：`ACC_Q` 是沒有前導 0、< 2^31 的十進位數（cmake 檢查；質數和 ≡ 1 mod 2N 在執行時檢查），Q ≥ 2^26 也可以用（第 3 節 R4-2 第二部分的上限規劃）；只給 `ACC_Q` 時兩個 gadget 的寬度也要蓋住 log2 Q（`-DACC_WIDTHS`、`-DAUT_WIDTHS`）。R4-2 審查後：給了這四個裡的 `ACC_Q`、`ACC_WIDTHS` 或 `AUT_WIDTHS` 時，cmake 檢查實際用的 Q 和兩組寬度（覆寫的，或 `include/Param.h` 的 preset）：任一組寬度加起來小於 bit_width(Q−1) 就 FATAL_ERROR，訊息寫出該給的選項（critique F3；`ACC_WIDTHS` 不會改 automorphism gadget） |
| `ENABLE_P2` | `ON`／`OFF`（OFF） | P2 的 2-bit 選擇，金鑰格式不同；要搭配 VAR8（或 VAR4），R4-4 的 `VAR16`–`VAR128` 也可以（第 3 節 R4-4） |
| `P2_DERIVE_K0` | `ON`／`OFF`（OFF） | P2：K_0 不儲存，用到時以 c − P_1 − P_2 − P_3 推出（每層雜訊 6 個單位） |
| `P2_SCHEDULE` | 例如 `2,3,3`、`2/A5,3/A4,3/A5`（不設） | R4-3：P2 的層，由第一層到最後一層（第 3 節 R4-3）：第一層 2 bit（符號和 gap 的第 0 位），之後每層 2 或 3 bit（4 或 8 把 one-hot 金鑰），可以有最後的 1-bit CMux 層；`/E<L>` 是平衡的 L 位精確 gadget，`/A<L>` 是它捨去最低位（零平均捨入），沒標記的層用預設 gadget。cmake 檢查寫法、1-bit 層的位置和位元數 = ℓ_pos + 1；要 `ENABLE_P2`，不能和 `P2_DERIVE_K0` 一起用時（`/A` 或 3-bit 層）報錯 |
| `ACC_DROP_BITS` | 1–20（不設） | R4-3：沒標記的 P2 層用預設 gadget 捨去最低位的形式；W 必須等於它最低位的寬度（VAR8 是 7），其他位不重新平衡。只給這個選項時是今天的排法、每層近似。要 `ENABLE_P2`，不能和 `P2_DERIVE_K0` 一起用 |
| `MSG_BITS` | 1–9（1） | P3-C：k ≥ 2 時，BOOTSTRAP 和 FAILURE_PROBABILITY 改跑 Z_p（p = 2^k）上的隨機查表；1 是原本的 NAND |
| `TWO_KEY` | `ON`／`OFF`（OFF） | P3-A：使用者用 dense 金鑰 F，blind rotation 用稀疏金鑰 f_s，每次 bootstrap 先做一次 F → f_s 的 key switch |
| `TWO_KEY_SIGMA` | ≥ 1（自動） | P3-A：switching key 雜訊的標準差 σ_e。不給時取 p_fail 維持 2^-64 的最大值（有 `P_FAIL_CLAIM=c` 時是 2^(c−2)，R4-1），反推時用 V_2k = n·W·(σ_e² + 1/12)（R4 最後一步的 V5）；那組參數沒有這個空間時直接報錯，錯誤訊息寫出用的目標。R4-4 審查後：小數點前最多 6 位（更長的整數在編譯器的整數常數裡會繞回，例如 2^64 變成 0，也就是「自動」） |
| `LUT_KAPPA` | ≥ 1 的數，小數點前最多 6 位，例如 `2`、`1.5`（不設） | R4-4：下一個 bootstrap 讀的是 κ 個 LUT 輸出的和：報表預測的 p_fail、警告、claim 的兩行和自動的 σ_e 都用 κ。只限 amortized 參數組；`MSG_BITS=1`（NAND 沒有 κ）和 FAILURE_PROBABILITY（測試的鏈讀單一輸出）時 cmake 警告（第 3 節 R4-4） |
| `TWO_KEY_QSIGMA_BITS` | 8–22（不設） | R4-4：σ_e 的下限 σ_min = max(1, q/2^b)（GP25 是 b = 15）。自動的 σ_e（或 `TWO_KEY_SIGMA`）低於它時程式拒絕，寫出兩個數字；f_s 的估算要在 σ_min 上跑。要 `TWO_KEY=ON`；`HAMMING` 小於參數組的 h 又沒有它時 cmake 警告（第 3 節 R4-4） |
| `HAMMING` | 正整數、≤ n（各組原值） | 稀疏金鑰的權重 h；文件的 35／26／23 是以 two-key 為前提，沒開 `TWO_KEY` 時 cmake 會警告 |
| `L_POS` | 1–13，且 2^ℓ_pos ≤ n（各組原值） | 位置的位元數 ℓ_pos（R_pos = 2^ℓ_pos），只限 amortized 參數組；h 變小時用來壓低 rejection sampling 的 δ（第 6 節第 12 點） |
| `FAIL_TRIALS` | 正整數（100） | FAILURE_PROBABILITY 的 NAND + bootstrap 次數 |
| `FAIL_KEYS` | 正整數（1） | 把上面的次數分給幾組重新產生的金鑰，統計數字合併計算 |
| `BENCH_ITERS` | 正整數（1） | BOOTSTRAP 每次執行計時幾次 bootstrap，印出平均、標準差、最小、最大 |
| `FIXED_SEED` | 非負整數（不設） | R4-0：固定種子，整個執行可以重現（第 k 個亂數產生器用 `seed_seq{s, k}`）。只用來做逐位元比對（`scripts/bitid.sh`），絕不能用來產生真正的金鑰；cmake 會警告，報表印紅字 |
| `P_FAIL_CLAIM` | −1 到 −999（不設） | R4-0：宣稱的 log2 p_fail。參數報表拿模型和它、和它減 2 比，FAILURE_PROBABILITY 多印 claim gate（見第 3 節 R4-0）。R4-1：two-key build 沒給 `TWO_KEY_SIGMA` 時，σ_e 改取模型 p_fail ≤ 2^(c−2) 的最大值（固定 2 bit 的餘裕）；`TWO_KEY` 但沒有 `KS_QBITS` 時 cmake 會警告（在 q 的 key switch 每把金鑰有偏移，claim gate 通常會 FAIL）。除此之外不改變任何金鑰或參數 |
| `THREADS` | 1–1024（1） | R4-5：一次 bootstrap 用幾個執行緒。1 是序列 build（不用 OpenMP）；k ≥ 2 時用 OpenMP 編譯（找不到時 cmake 報錯），執行時 `OMP_NUM_THREADS` 優先於它，`NTRU_THREAD_SCHED` 選排程（`dynamic`，預設；或 `static`）。輸出和序列 build 逐位元相同，不論執行緒數和排程。LEGACY 的 blind rotation、native 參數組維持序列，`ENABLE_PROFILE` 的 build 只用一個執行緒（cmake 警告）。見第 3 節 R4-5 |
| `BENCH_THREADS` | 逗號分隔的執行緒數，例如 `1,2,3,4`（不設） | R4-5：BOOTSTRAP 在原本的計時之後，用同一組金鑰和輸入，輪流對每個執行緒數計時 `BENCH_ITERS` 輪，印出每個執行緒數的 latency、吞吐量、core-time、加速和效率，並檢查密文都相同。要 `THREADS` ≥ 2，不能和 `ENABLE_PROFILE` 一起用 |
| `KERNELS` | `HEXL`、`AUTO`、`IFMA`、`AVX512`、`SCALAR`（HEXL） | R4-2：accumulator ring 的 kernel back end 的預設值。`HEXL` 是 40678cc 的程式路徑；`SCALAR` 用 HEXL 的 NTT，`AVX512`、`IFMA` 用不需逐層修正的 NTT engine（U32／IFMA52；engine 的上限在這個 Q 不成立時用 HEXL 的 NTT，例如 `AVX512` 在 21Q ≥ 2^32）；這三個在 block 的上限成立的層型用 b 部分的 blocked MAC，其他層型走參照的程式；`AUTO` 選 CPU 有的最寬的一個：`IFMA`，否則 `AVX512`，否則 `SCALAR`（不一定最快，見第 3 節 R4-2 的 back end 表）。執行時環境變數 `NTRU_KERNELS`（`hexl`、`scalar`、`avx512`、`ifma`、`auto`）優先於它（產生金鑰之前讀一次）。每個 back end 的輸出都逐位元相同；指定 CPU 沒有的 back end 時印出原因並 exit 1。編譯器不接受 `-mavx512ifma`（或 AVX-512 F/DQ/VL）時 `IFMA`（`AVX512`）報錯；配 `LEGACY_BOOTSTRAP` 時警告。見第 3 節 R4-2 |
| `ENABLE_PROFILE` | 原有 | 現在多了 P0-0 的分項計數、分段時間與 HEXL NTT 量測 |

範例：

```bash
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DSELECTED_FUNC=TEST . && make -j4 && ./ntru_bench
```

```bash
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DENABLE_PROFILE=ON -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DSELECTED_FUNC=FAILURE_PROBABILITY -DFAIL_TRIALS=100 -DFAIL_KEYS=10 . && make -j4 && ./ntru_bench
```

```bash
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DMSG_BITS=2 -DSELECTED_FUNC=FAILURE_PROBABILITY -DFAIL_TRIALS=100 -DFAIL_KEYS=10 . && make -j4 && ./ntru_bench
```

```bash
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DTWO_KEY=ON -DHAMMING=35 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
# R4-5：4 個執行緒，再對 1–4 個執行緒各計時 5 輪
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DTHREADS=4 -DBENCH_THREADS=1,2,3,4 -DBENCH_ITERS=5 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && OMP_PROC_BIND=close OMP_PLACES=cores ./ntru_bench
```

```bash
# R4-3：Stack A，n=2048 2-bit LUT 的 2^-100 點（模型 2^-110.1；KS 在 q，只是模型點，不宣稱 p_fail）
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 -DP2_SCHEDULE=2/A5,3/A4,3/A5 -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

```bash
python3 scripts/noise_model.py tables
```

```bash
python3 scripts/noise_model.py lut
```

```bash
python3 scripts/noise_model.py twokey
```

## 3. 各項改了什麼

### P0-0 量測（`include/Profile.h`、`include/ProfileReport.h`）

- 打開 `ENABLE_PROFILE` 時，依 ring（accumulator N／base n）和階段（sign、cmux、autKS、conv、extKS），分開計數 forward NTT、inverse NTT、長度 N 的逐點乘加、digit 分解。逐點乘加的算法是：只要做一次長度 N 的模乘就算一次，包括 sign step 的單項式乘積和 P2 的單項式乘積。
- 分段計時用 rdtsc，分成 transform、digit 分解、逐點乘加、旋轉與搬移四段。各段互不重疊，加總可以直接和 bootstrap 的 wall-clock 比較；對不上的部分列為「untimed」。
- 另外單獨量 HEXL 在 (N, Q) 和 (n, q) 的 forward／inverse NTT，並印出執行時走的指令集路徑（AVX512-IFMA、AVX512-DQ 或 native）。判斷方式和 HEXL 的 dispatch 相同，前提是 libhexl 編譯時有開 AVX512。
- 這一項只加計數，不改任何計算結果。關掉 `ENABLE_PROFILE` 時，所有 macro 都展開成空。

### P0-A Accumulator 留在 NTT domain（`include/NTTDomain.h`、`src/NTRU.cpp`）

照文件的 7 個步驟實作，新路徑是 `bootstrapping_ntt()`。原本的實作保留為 `bootstrapping_legacy()`，當作逐位元比對的基準。

- 金鑰載入時折疊成 `K̂_0, K̂′_j = K̂_j − g_j K̂_0`（`fold_key`、`prepare_ntt_keys`）。兩條路徑都會自動把金鑰轉成自己需要的形式。
- `ep_ntt(D̂, K)`：1 次 inverse NTT，加上 L−1 次 forward NTT。
- Sign step 的 `NTT(X^±a)` 從一張 2N 個元素的次方表查出。這張表由 HEXL 自己對 X 做的 NTT 推出來，不依賴 slot 順序。
- Automorphism 是 NTT slot 的置換，也從同一張表推出。單元測試確認它就是原本 `mpmul` 用的前後反轉。
- 只在 modulus switch 之前，對每個 accumulator 做 1 次 inverse NTT。原本每次 MPMul 結束都要對全部 accumulator 做 INTT（每個 message h 次），這部分也省掉了。
- Digit 分解改成一位一趟（`gadget_decompose_raw`），可以向量化。

### P0-B 內積延後取模（`include/helper.h`）

- 殘數小於 2^25，乘積小於 2^50。內積先在 64-bit 累加，最後只取模一次。取模用 double 估商，x < 2^62 時正確，最多修正一步（`LazyReducer`）。
- 套用的地方：
  - `ep_ntt` 的 L 個 digit 乘積。
  - CMux 的「+ ACC_j」和 sign step 的「+ X^a ACC」，併進同一次取模。
  - External key switch 的 N·ℓ_q 個乘積也在 64-bit 累加，只在快碰到 2^62 時提前取模。
- 編譯選項加了 `-mprefer-vector-width=512`。GCC 在這顆 CPU 上預設用 256-bit 向量，改成 512-bit 後 kernel 約快 20%。所有 kernel 都是精確的整數運算，結果不受影響；如果在 c8a 上反而變慢，可以拿掉。

### P0-C 雜訊模型（`include/NoiseModel.h`、`scripts/noise_model.py`）

- C++：BOOTSTRAP 和 FAILURE_PROBABILITY 的參數報表，會印出論文版、修正版（E_ksaut 只算 1 次）和 P2 版的每一項、σ 和 p_fail。試驗結束後再印「實測 RMS ÷ 模型 σ」。
- 原始的參數搜尋程式不在 zip 裡，所以另外寫了 `scripts/noise_model.py`，只用 Python 標準函式庫：
  - `tables`：重現文件數字。
  - `eval`：算單組參數的雜訊預算、計數和大小，也可以直接讀 Param.h。
  - `pacc`：算 rejection sampling 的精確 p_acc 和 δ。
  - `search`：joint search 的骨架，照文件改了三處。
  - `estimator-inputs`：estimator 的 Sage 片段和紀錄樣板。
  - 用法見 `scripts/README.md`。

### P1 參數（`include/Param.h`、`CMakeLists.txt`）

程式（P1 (code)）：
- Q、bsk 和 ksk_aut 的雜訊分佈、accumulator 和 automorphism gadget 的各位寬度，都改成參數，也都能從 cmake 覆寫。
- 取樣器三種：三元、{−B..B} 均勻分佈（rejection sampling，沒有取模偏差）、centered binomial。只有 EncV 和 ksk_aut 用寬的雜訊；f′_Q、base scheme 的雜訊、external KSK 都維持原樣。
- Gadget 支援混合寬度（`init_gadget_widths`）。
- 啟動時檢查：Q、q 是質數且 ≡ 1 mod 2N／2n；雜訊變異數在 (0, 8] 之內（f_Q 的變異數是 8，金鑰不能比雜訊窄；R4-4 起上限是金鑰 f_Q = 1 + 2p f′ 的變異數 2p²，由 cmake 和 `gen_sk_key()` 檢查，`NativeScheme` 仍是 (0, 8]，見第 3 節 R4-4）；gadget 最多 15 位。
- 順便修好原本就編不過的 `CONFIG_NATIVE_*`。

參數（P1 (params)）：
- `VAR2`（Q=5,308,417，{−2..2}，6,6,6,5）
- `VAR4`（Q=11,778,049，{−3..3}，6,6,6,6）
- `VAR8`（Q=25,417,729，CBD 16 對，7,6,6,6）
- `KS_PARAM=SHORT`：(B_q, ℓ_q, drop) = (8,5,5)／(8,5,6)／(32,3,8)。不是搭配 VAR8 時，cmake 會出警告。
- automorphism gadget 和 accumulator gadget 用同一組寬度。E_ksaut 只算一次，影響不到 0.1 bit。

### P2 2-bit 選擇（`src/P2.cpp`）

照文件「做法」實作，用 `-DENABLE_P2=ON` 打開：
- 每層每個 accumulator 只分解一次，和 4 把 one-hot 金鑰做內積，再 scatter 給可能選到它的 4 個輸出。
- 第一層把 sign 和位置差的最低位合成一個 digit。
- 繞回的候選直接對已經算好的 digit 做 slot 置換，再搭配併入 automorphism 的金鑰；第一層的兩個單項式在繞回時對調。
- 位元數 ℓ_pos+1 是奇數時，最後一層用 P0-A 的 1-bit CMux，只有這種情況需要 ksk_aut。預設參數只有 n=8192 是這樣；n=2048 用 `-DL_POS=8` 時也是。

文件「注意事項」裡的兩點也做了：
- 依 w 的同餘類走訪。一個輸出從第一次被寫入起，再經過四個 source 就算完，然後寫回它所取代的 source 的位置，所以不需要第二份 n×N 的 accumulator 陣列。
- `-DP2_DERIVE_K0=ON`：K_0 不儲存，也不在載入時推出，而是在用到的地方推：gadget 精確，所以 ⟨g⁻¹(c), g⟩ = c，⟨g⁻¹(c), K_0⟩ = c − P_1 − P_2 − P_3（P_v = ⟨g⁻¹(c), K_v⟩，模 Q 精確）。每個 2-bit 層每個 coefficient 少存 1 個 EncV（第一層 6 → 5，其他層 7 → 6），雜訊是每層 6 個單位。n=2048／4096／8192 每個 coefficient 從 27／34／35 個 EncV 降到 23／29／30 個；n=2048 VAR8 的 BSK 從 38.81 MiB 降到 33.06 MiB。第一輪的做法是 keygen 時算出 K_0 留在記憶體，這一輪改成不存。
  - 第一版的推導每個元素多做 4 次取模，比存 K_0 慢約 30%。在 2-bit 層，P_v 只會被累加到輸出，所以現在全部不取模：P_0 = c + 3LQ² − P_1 − P_2 − P_3（3LQ² 是 Q 的倍數，結果模 Q 不變），每個輸出累加到 6LQ² + Q < 2^59 才取模一次（Q < 2^26 時；R4-2 起 Q ≥ 2^26 也可以用，那時的上限和取模後的推導見第 3 節 R4-2 第二部分）。第一層的 P_v 要乘單項式，仍然先取模。
  - 修正後是存 K_0 的 ×1.16／1.04／0.83（n=2048／4096／8192，第 5 節）。n=2048 慢約 16%，profile 裡也重現；n=8192 反而快。是真實差異還是這台 VM 的效應，要在論文機器上用 100 次平均確認。

金鑰同樣以折疊形式保存（P0-A），每個輸出只取模一次（P0-B）。每一層的金鑰由同一個函式 `make_p2_layer` 建立，keygen 和測試共用。

### P3-B KSK 用 32-bit 儲存（`include/NTRU.h`、`src/NTRU.cpp`）

- 所有參數組的 q 都小於 2^32，所以 NTT domain 的 KSK 值放得進 32 bit。改成一個 `uint32_t` 的平坦陣列（[i < N][j < ℓ_q][k < n]），keygen 時檢查 q < 2^32。
- KSK 減半：n=2048 從 112 MiB 降到 56 MiB。`keySwitching` 直接讀 32-bit 的值。數值不變，是因為 KSK 的 NTT 值都小於 q < 2^32（`gen_ks_key` 會檢查）；`[extKS]` 驗證的是在同一份 32-bit 金鑰上，延後取模和原本逐項取模的結果逐位元相同。
- 文件說 ring packing 走不通（打包後雜訊相對訊息放大，NTRU 不能像 RLWE 那樣暫時提高模數），所以沒有做。P1 的短 KS（ℓ_q 變短）和這一項疊加。

### P3-C 多位元 LUT（`src/NTRU.cpp`、`src/P2.cpp`、`include/NoiseModel.h`）

照文件的三處修改，訊息在 Z_p（p = 2^k）並保留 padding bit：
- f_Q = 1 + 2p·f′（`set_message_modulus(p)`，要在 `gen_sk_key()` 之前；p = 2 就是原本的 1 + 4f′）。
- 縮放因子 Q/(2p)：base ring 的 phase 是 m·q/(2p)，bootstrap 輸出用同樣的編碼。
- Test vector 改成查表函數（`make_lut(table)`）：
  - 每個訊息在 Z_2N 佔 N/p 個指數，以 m·N/p 為中心；比 0 小的半格經過 X^N = −1 會落到 [N − 格寬/2, N)，那裡存反號的 L(0)。
  - Test vector 的每個係數都是 Q/(4p) 的奇數倍，最後對每個係數加 offset Q/(4p)。這樣不論旋轉時帶了什麼正負號，最後的訊息都是 Q/(2p) 的倍數，2p·f′ 那一項模 Q 消失（只剩捨入）；p = 2 時就是原本的 ±Q/8 加 Q/8。

實作時發現的一點：
- 繞回的 accumulator（起始位置 j ≥ n − s_max，s_max 是 f 最高的非零位置）先收到繞回項，再做 automorphism，再收其餘項，最後查到的是 c(−e)，不是 c(e)。
- NAND 的 test vector 是偶函數（c(−e) = c(e)），所以二元版本一直看不出來。
- 解法：查表時，會繞回的 accumulator 從 tv(X^-1) 開始，最後就是 tv·X^e。二元版本照舊全部從 T 開始，輸出逐位元不變。

`bootstrapping_lut()` 走 P0、P2、LEGACY 三條路徑都可以，成本和二元版本相同（只差起始的 test vector 和最後的 offset）。`-DMSG_BITS=k` 讓 BOOTSTRAP 用隨機查表；FAILURE_PROBABILITY 改成串接：從第二次起，每次 bootstrap 的輸入都是上一次的輸出（隨機排列表，訊息維持均勻），每個輸出都解密檢查。

雜訊模型：和 f′ 有關的三項乘上 p²/4（E_ACC0 = p²Nv、E_ms = 1 + 4p²Nv、E_ks 的捨入項乘 4p²v）。LUT 的失敗條件是輸入誤差超過半格 q/(4p)：
- p_fail = erfc(q/(4p) / √(2(κ·E_out + E_round)))。
- κ 是下一次輸入由幾個輸出相加：直接當輸入時 κ = 1。
- E_round = (q/2N)²·h/12 是輸入 phase 捨入到 Z_2N 的誤差。論文模型沒有這一項（見第 6 節）。

`noise_model.py lut` 列出各參數組在 p = 2、4、8 時的 p_fail，以及達到 2^-64、2^-100 所需最短的 external KS gadget。

### P3-A Two-key（`src/NTRU.cpp`、`include/helper.h`、`include/NoiseModel.h`）

照文件的結構：
- 使用者的密文、NAND 的 evk、external KSK（bootstrap 的目標）都用 dense 三元金鑰 F。F 就放在原本的 `f`，所以 encrypt、decrypt、evk、`gen_ks_key` 都不用改。
- Blind rotation 的金鑰由稀疏金鑰 f_s 產生（`bs_key()`）：bsk、P2 金鑰、位置與符號、繞回判斷都改讀它。
- 每次 bootstrap 先把輸入從 F 換到 f_s：K_l = (e_l + 2^l·F)·f_s⁻¹，e_l 是標準差 σ_e 的捨入高斯。f_s 只透過雜訊 σ_e 出現；程式裡沒有無雜訊的 F·f_s⁻¹。σ_e 必須 ≥ 1：再小的話大部分 e_l 是 0，K_l 就等於被禁止的無雜訊比值。
- F 和雜訊一樣用 P(0) = 1/2 的三元分佈（變異數 1/2）。

和文件不同的一處：
- 文件假設 base 2 的 gadget。一般的平衡 digit 是 {−1, 0}，平均 −1/2，乘上固定的 e_l 後，每個係數會留下隨金鑰而定、像隨機遊走的偏移。
- 模擬時，單一金鑰的 RMS 在模型的 0.80 到 1.34 倍之間變動。
- 改用 NAF：digit 在 {−1, 0, 1}，沒有相鄰的非零位，平均 0。E[d²] 從 1/2 降到約 1/3。
- 這一步的雜訊是 V_2k = n·W·(σ_e² + 1/12)，W 是置中均勻 x mod q 的平均 NAF weight（約 ℓ/3）；e_l 是捨入成整數的高斯，Var(round N(0, σ_e²)) = σ_e² + 1/12（σ_e = 1 時和精確值相對差約 10^-8 [Exact]）。1/12 這一項是 R4 最後一步（V5）加的，見第 6 節。
- 更大的 base 也試過：平衡 digit 的最高位很不均勻（平均可到 −B/4），誤差大多變成每把金鑰固定的偏移，實際變異數最多是模型的 1.65 倍，所以只保留 base 2。

σ_e 的選法：
- 預設取 p_fail 仍維持 2^-64 的最大值；如果那組參數連 σ_e = 1 的空間都沒有（例如 n=2048 論文參數的 2-bit LUT，或 n=2048／4096 論文參數加 P2），程式直接報錯，不會偷偷用很小的 σ_e。
- NAND 用 E_out + V_2k/4：論文的公式把兩個輸入的和當成 4·E_out，獨立的 key switch 雜訊直接加在這個和上。
- LUT 用 κ·E_out + E_round + V_2k。
- 也可以用 `TWO_KEY_SIGMA` 指定。

報表印出 σ_e、q/σ_e、有無 key switch 的 p_fail，以及 F 和 f_s 各自的 estimator 輸入；FAILURE_PROBABILITY 另外量 key switch 的雜訊。`HAMMING` 可以把 h 改成文件的 35／26／23（h 太小、rejection sampling 一億次都不通過時，keygen 會報錯，不會無限迴圈）。`noise_model.py twokey` 列出各參數組、各 h 在 2^-64 和 2^-100 下的 σ_e 上限；`noise_model.py estimator-inputs`（`docs/estimator_inputs.md`）多了 two-key 一節：F 的 DvW 輸入，f_s 的 DvW 與 Lattice Estimator 輸入（h 用論文值與 35／26／23，σ_e 取 2^-64 的上限），紀錄表也加了這幾列。

### 必修項目與回報（`include/Util.h`、`main.cpp`、`CMakeLists.txt`）

1. n=1024：cmake 會出 warning，每個實驗也會印出提示。這組參數沒有刪掉，要刪或要重選 q、h 由你決定。
2. Base ring 的 DvW 檢查：輸入和指令都備好了（`scripts/noise_model.py estimator-inputs`、`docs/estimator_inputs.md`），但要用原版 Sage 才能跑。
3. Estimator 輸入紀錄：見 `docs/estimator_inputs.md` 的樣板。
4. keygen、bsk 產生和 REJECT_SAMPLING 的 Monte Carlo 改用同一個規則函式（`sparse_key_gaps`、`sparse_key_accepted`），規則包含最後一項。原本兩邊其實一致，這樣做是為了防止日後分歧。
5. 2^-100 的參數組：`ACC_PARAM=VAR8`，預測值 2^-110／2^-170／2^-146。
6. 雜訊統計：
   - 改用 running central moments，回報樣本數、平均、σ、RMS、最大絕對誤差（以 RMS 為單位）、偏度、超額峰度。
   - 高斯 p_fail 同時用平均和 σ 計算。
   - 和模型比的是 RMS（見第 6 節第 5 點）。
   - `FAIL_TRIALS` 預設 100；`FAIL_KEYS` 可以把試驗分給多組金鑰，再合併統計。

量測與回報：每次 BOOTSTRAP 或 FAILURE_PROBABILITY 都會印出參數報表，內容包括：
- n、N、q、Q、h、R_pos
- 雜訊分佈和變異數
- 三組 gadget
- 密文、BSK、ksk_aut、KSK 的大小
- 三個雜訊模型的預測；p_fail 達不到 2^-64 時，用紅字警告
- 兩個 estimator 需要的輸入

`BENCH_ITERS` 可以讓一次執行計時多次 bootstrap。

### R4-0 基礎（`main.cpp`、`include/helper.h`、`include/NoiseModel.h`、`include/NTRU.h`、`scripts/bitid.sh`）

這一步不改變任何預設輸出：沒有新選項時，金鑰、密文和報表上原有的每一行都和 970a43f 相同，只多了新的行。

- **逐位元比對的工具**：`FIXED_SEED`、`CIPHERTEXT_HASH`／`FAILURE_HASH` 兩行、執行結束時印出的 `BITID` 行，以及 `scripts/bitid.sh`（用法見 `scripts/README.md`）。
- **Gadget 的種類**：`helper::Gadget` 多了 `kind`（`EXACT`、`APPROX_KS`、`APPROX_ACC`），每個欄位都有預設值（預設建構的 gadget 是空的，`L = 0`，不再是未初始化的值），另有 `rows()`、`j0()`、`fwd()`。`init_gadget` 在有捨去位元時產生 `APPROX_KS`（external key switch 的 gadget），沒有時和 `init_gadget_widths` 一樣是 `EXACT`。`fold_key` 只接受 `EXACT`；`gadget_decompose_raw` 拒絕 `APPROX_KS`；`gadget_decomposition` 拒絕 `APPROX_ACC`（R4-3 起才會產生），錯誤訊息寫出 gadget 和原因。`APPROX_ACC` 要交給 `gadget_decompose_raw`（j0 = 0）分解；R4-0 時零平均的捨入還沒實作，所以那時它也拒絕 `APPROX_ACC`。R4-3 a 部分實作了捨入，從那時起接受（第 4 節的 `[gadget]`）。
- **雜訊模型的輸入**：`noise::ModelInputs` 和 `noise::budget(const ModelInputs&)`；原本按位置傳參數的 `budget(...)` 變成轉呼叫，算出的數字逐位元相同（對 7,776 組輸入比對過）。`main.cpp` 的 `build_model()` 是唯一填這個結構的地方。
- **固定的產生金鑰順序**：`main.cpp` 的 `keygen_amortized()`（BOOTSTRAP、FAILURE_PROBABILITY、MEMORY_CHECK）和測試都走 `include/NTRU.h` 的 `gen_amortized_keys()`，抽亂數的順序和原本相同。
- **FAILURE_PROBABILITY 的回報**（只多出新的行）：
  - 每組金鑰和合併：樣本數 S、平均 ÷ 模型 σ、r = RMS ÷ 模型 σ、SE = r／√(2S)，以及用這個 build 的 p_fail 公式、代入實測 RMS 算出的 p_fail。
  - 「model sanity band」（一律印出；沒有 `P_FAIL_CLAIM` 時只有這一項判斷）：合併的 r 在 [0.85, 1.05]、每組金鑰的 r 在 [0.80, 1.15]。這只檢查模型有沒有大錯，不能證明 p_fail 達到宣稱值：2 bit 的 p_fail 只對應約 1% 的 σ。R4-4：升高 KS 的 build 每組金鑰是 [0.85, 1.15]；在 q 做 key switch 的 build，每組金鑰的 band 只供參考，判斷只看合併的 band（第 3 節 R4-4）。
  - 有 `P_FAIL_CLAIM=c` 時，多印 claim gate：r_max 是這個 build 的 p_fail 公式剛好等於 2^c 時的 r；合併的 r + 2·SE ≤ r_max 才算 PASS；r_k − 2·SE_k > r_max 的金鑰組會被列出。
  - LUT（`MSG_BITS` > 1）：「wrong outputs k of N」，λ = N·p（實測 RMS），以及 Poisson 分佈精確的 95% 區間；λ < 2^-10 時 k 必須是 0。R4-4 把這一行換成兩個事件（輸出解密失敗、讀錯的輸入），各有自己的 λ 和 99% 區間：讀錯的輸出會撐大實測 RMS，這一行在剛好是高斯的尾端也幾乎總是 FAIL（第 3 節 R4-4）。
  - Probe：每個 probe 有名稱、每組金鑰和合併的統計、模型 σ 和 sanity band，由 `print_failure_summary` 印出。原本的 `[two-key switch]` 那一行不變，變成第一個 probe，另外印出每組金鑰的平均和 σ（可以看出每把金鑰的偏移），band 是 [0.95, 1.05]。
- **小修正**：`keySwitching` 只用 const 的方式讀輸入（非 const 的 `Poly::data()` 會清掉每一列的 NTT 旗標，多執行緒時是 data race）；automorphism gadget 的寬度蓋不住 log2 Q 時，錯誤訊息會指出要用 `-DAUT_WIDTHS`（`ACC_WIDTHS` 不會改 automorphism gadget），accumulator 的則指出 `-DACC_WIDTHS`。
- **測試**：`NTRU_TESTS=<tag>[,<tag>...]` 只跑指定的群組；新增 `[gadget]`、`[seed]` 和 `[extKS]` 的 const 讀取檢查（見第 4 節）。

### R4-1 在升高的模數 Q′ 做 external key switch（`include/Param.h`、`include/NTRU.h`、`src/NTRU.cpp`、`include/NoiseModel.h`、`main.cpp`、`include/Tests.h`、`CMakeLists.txt`、`scripts/bitid.sh`）

使用者的第 1 項。只有 two-key build 加上 `-DKS_QBITS=b` 時才會生效。沒有新選項時，金鑰、密文和報表上原有的每一行都和 a5be0ac 相同，只多了新的行（驗證見本節最後）。

**流程。** 以前是把 accumulator 從 Q 換到 q，再在 q 做 external key switch。現在（`KS_QBITS=b`）：
1. n 個 accumulator 從 Q 換到 Q′：c′_k = round((Q′/Q)·c_k)。這一步**取代**原本的 Q → q，所以 modulus switch 的次數不變。Q′ > Q 也沒有問題：(Q′/Q)·(phase + Q·m) ≡ (Q′/Q)·phase (mod Q′)。
2. 在 Q′ 用使用者的 dense 金鑰 F 做 external key switch，gadget (B′, l′, drop′) 在 Q′ 上：KSK_{i,j} = (e_ij + g′_j·f_Q[i])·F⁻¹ mod Q′，仍以 32-bit 的 NTT word 儲存（Q′ ≤ 2^30）。
3. 把 n-ring 的密文從 Q′ 換到 q：ct = round((q/Q′)·ct′)，所以 ct·F = (q/Q′)(ct′·F) + r·F，|r_i| ≤ 1/2。

使用者的加密、NAND 的 evk、F → f_s 的 switch 都留在 q。只有一把金鑰時不能用：那時 KSK 的目標是稀疏金鑰，它會被放到 Q′ 這個沒有估算過的模數上（依 n 和 b，比原本的 q 高 0.5–10.4 bit；三個 preset 是 6.1、6.1、4.5 bit）。

**Q′ 和預設 gadget。** `include/Param.h` 的 `ks_mod_for_bits(b)`、`ks_default_base(b)`、`ks_default_drop(b)` 是唯一的來源：cmake 只讀它，用來印 STATUS、檢查 Q′ 大於 q（q 也從 Param.h 讀）和 Q′ 不等於 `ACC_Q`；`scripts/noise_model.py` 也讀這三個函式的 `case <b>: return <value>;` 行。Q′ 是 2^b 以下最大、≡ 1 mod 2^14 的質數，所以 n ≤ 8192 都有 n 點的 NTT，而且剛好是 b 位。預設 gadget 有兩位：w′ = ⌊(b−1)/3⌋、drop′ = b − 2w′、B′ = 2^w′。

| b | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Q′ | 4,079,617 | 8,273,921 | 16,760,833 | 33,538,049 | 67,043,329 | 133,857,281 | 268,369,921 | 536,690,689 | 1,073,692,673 |
| 預設 (B′, l′, drop′) | (128, 2, 8) | (128, 2, 9) | (128, 2, 10) | (256, 2, 9) | (256, 2, 10) | (256, 2, 11) | (512, 2, 10) | (512, 2, 11) | (512, 2, 12) |

**選項**（和其他選項一樣只在傳入的那次 cmake 有效；cmake 檢查，STATUS 印出）：
- `KS_QBITS=b`（22–30）：只限 amortized 參數組。沒有 `TWO_KEY=ON`、同時給了 `KS_PARAM=SHORT`、Q′ 不大於參數組的 q（只有 n=8192 配 b = 22），或 Q′ 等於 `ACC_Q` 時，cmake 報錯（FATAL_ERROR，訊息寫出原因）；`set_ks_modulus()` 在執行時也會拒絕後兩種。程式裡是 `KS_QBITS_OVERRIDE=b`。
- 有 `KS_QBITS` 時，`KS_BQ`／`KS_DROP` 是 **Q′ 上的** gadget：cmake 算出 l′ = ⌈(b − KS_DROP)／log2 KS_BQ⌉，l′ > 4 時報錯並寫出 l′（例如 q 用的 `KS_BQ=4 KS_DROP=4` 在 b = 26 會變成 11 位），KS_DROP ≥ b 時也報錯。沒給時 cmake 不傳任何值，用 Param.h 的預設 gadget。STATUS 印出 Q′ 和 gadget 從哪裡來，例如 `External key switch: KS_QBITS=27: at Q' = 133857281 (two keys, include/Param.h), gadget at Q' (B', l', drop') = (256, 2, 11), the default of include/Param.h`。
- `P_FAIL_CLAIM=c`（R4-0 加的）現在也決定 two-key build 的 σ_e：沒給 `TWO_KEY_SIGMA` 時，取模型 p_fail ≤ 2^(c−2) 的最大 σ_e（固定 2 bit 的餘裕）。有 `TWO_KEY_SIGMA` 時以它為準，報表另外寫出模型是否達到 c − 2 和 c。沒有 `P_FAIL_CLAIM` 時目標仍是 2^-64，預設的每一行（包括 "largest within the p_fail target"）都不變。σ_e 找不到 ≥ 1 的值時，錯誤訊息寫出實際用的目標。
- 警告：`KS_QBITS` 沒有 `P_FAIL_CLAIM`、也沒有 `TWO_KEY_SIGMA` 時（σ_e 會以 2^-64 為目標，把升高模數換來的空間用掉）；`TWO_KEY` 加 `P_FAIL_CLAIM` 但沒有 `KS_QBITS` 時（在 q 的 key switch，digit 平均 −1/2，每把金鑰有固定偏移，比 2 bit 的餘裕大，claim gate 通常會 FAIL）。

**程式。**
- `AmortizedScheme::set_ks_modulus(Q′)`：在 `set_two_key(true)` 之後、`gen_gadget_matrix()` 和 `gen_sk_key()` 之前呼叫；`set_ks_modulus(q)` 回到預設，在那之前 `set_two_key(false)` 會被拒絕（升高模式只能有 two keys）。只有一把金鑰、已經產生金鑰或 gadget、Q′ 不是質數、Q′ ≢ 1 mod 2n、不在 q < Q′ ≤ 2^30 之間、或等於 accumulator 的 Q（transform 的計數是依模數分類的）時丟 `std::runtime_error`，訊息寫出原因。`main.cpp` 的 `pre_keygen()` 在 `ks_qbits != 0` 時呼叫它。
- `NTRUScheme` 多了 `q_ks`（預設 q）、Q′ 上 n 點的 HEXL NTT（只在升高模式下自己持有，否則用 q 的）、Q′ 的 `LazyReducer` 和 NTT(F⁻¹ mod Q′)，以及 `ks_modulus()`、`ks_raised()`、`get_engine_ks()`。
- `gen_sk_key()`：升高模式下 F 在 Q′ 也必須可逆，否則重抽（只有這個模式改變亂數的順序），並保存 NTT(F⁻¹ mod Q′)。
- `gen_ks_key()`、`keySwitching()`、`gen_gadget_matrix()` 在 q_ks 上運作。KSK 仍是 32-bit word；延後取模用 Q′ 的 reducer（Q′ ≤ 2^30 時每次取模之間至少 4 個乘積）。`keySwitching()` 的輸入在升高模式下是 Q′ 上的 accumulator（會檢查模數與長度），最後做 Q′ → q，輸出一律在 q。
- `finalize_ntt()`（P2 也走它）和 `bootstrapping_legacy()` 把 accumulator 換到 q_ks。
- Profile：Q′ 上 n 點的 transform 算在 base ring。
- 依 critique F7，`init_gadget` 不加「丟失進位」的檢查：最高位繞回的輸入，重組誤差仍在 2^(drop−1) 以內（`[ksraise]` 第 4 項窮舉驗證）。
- `ks_qbits == 0` 時，改過的每個函式都走 q 的分支，呼叫相同的函式、順序相同，所以輸出逐位元相同。
- `KS_QBITS` build 的 `amortized_bq`／`amortized_dropq` 是 Q′ 上的 gadget。key switch 留在 q 的 scheme（只有測試裡一把金鑰的那些）由 `gen_amortized_keys()` 改用該參數組在 q 的論文 gadget（`paper_ks_bq`／`paper_ks_dropq`），所以原有的測試在這種 build 也照常通過。

**雜訊模型**（`include/NoiseModel.h`；兩個捨入項都用真正的變異數，含 /12，依 critique F8）：

```
E_ms = (q/Q′)² (1 + N fv)/12 + n v_F/12                  Q → Q′ 的捨入乘 f_Q，Q′ → q 的捨入乘 F（v_F = 1/2，即 n/24）
E_ks = (q/Q′)² [n N l′ γ²(w′) σ² + N (4^drop′/12) fv]    gadget 和捨去位元都在 Q′，再縮放到 q（fv = 4p²v）
```

其他公式（論文、修正版、P2、NAND 與 LUT 的 p_fail、σ_e 的選法）照舊套用。預設模式不變：E_ms 仍是論文的 1 + N fv（12 倍的捨入變異數）。`noise::Budget` 記下 q_ks 和四個分項（E_ms1、E_ms2、E_ks_gadget、E_ks_drop）；報表把這兩項標成升高模式的項。

**報表**（只多出新的行）：
- Q′、2^b、Q′ 上的 gadget (B′, l′, drop′)、KSK 大小（N l′ n 4 bytes），以及 Q → Q′ → Q′ 上的 key switch → q 的流程。
- two-key build：σ_e 取最小值 1 時的 p_fail。
- 有 `P_FAIL_CLAIM` 時：模型對宣稱值 c，以及對 c − 2（2 bit 的餘裕是否達到；沒達到時另外印出高出幾 bit，因為只比 c − 2 高一點的值，印到小數一位會和 c − 2 一樣）。
- 安全度的輸入多一行 S4：DvW 是 n、Q′、變異數 0.5（F 和 KSK 的雜訊一樣）；Lattice Estimator 是 n、q = Q′、secret CBD(1)、error CBD(1)、m 從 2n 到 N l′ n（全部的 KSK 列）。
- `BITID` 多了 `param.q_ks`（一律印出）、`ks.*`（升高模式）、`claim.log2_margin_target`、`claim.margin_met`、`two_key.target`、`two_key.log2_pfail_sigma1`，以及每個 probe 的 `model_sigma`、`r`。

**FAILURE_PROBABILITY 的 `[ext KS] pipeline` probe。**
- 每次試驗的 bootstrap 之後，取 n 個隨機 accumulator（係數在 mod Q 上均勻，轉成 `finalize_ntt()` 吃的 NTT 形式）送進 `finalize_ntt()`。
- 每個 slot 輸出的 phase（乘上 key switch 的目標金鑰：two-key 是 F，一把金鑰是稀疏金鑰）和精確值 (q/Q)·((c_k + offset)·f_Q)_0 比；精確值用 __int128 算，O(nN)。
- 模型 σ 是 √(E_ms + E_ks)。升高模式的 band 是 [0.95, 1.05]；在 q 只列出、不判斷（base B_q 的 digit 平均 −1/2，每把金鑰有偏移）。每組金鑰和合併的平均與 RMS 都印出。
- 亂數來自它自己的產生器（固定常數、金鑰組、試驗編號），不呼叫 `make_seeded_rng()`，不碰其他取樣器；不改動之後的試驗會讀的狀態，它的密文也不加進 `FAILURE_HASH`。所以預設 build 原有的每一行、包括 `FAILURE_HASH`，都不變。
- LEGACY_BOOTSTRAP build 不走 `finalize_ntt()`，只印一行略過的說明。

**Presets**（寫在文件裡的指令，不是新的選項值；2-bit LUT、two-key、宣稱 2^-120）：

```bash
# n=2048
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 \
      -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
# n=4096
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 \
      -DKS_QBITS=27 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
# n=8192
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 \
      -DKS_QBITS=27 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP . && make -j4 && ./ntru_bench
```

驗證時把 `-DSELECTED_FUNC=BOOTSTRAP` 換成 `-DSELECTED_FUNC=FAILURE_PROBABILITY -DFAIL_KEYS=16 -DFAIL_TRIALS=160`（n=4096 用 96，n=8192 用 48）。

這些指令加了 `-DKERNELS=AUTO`（R4 最後一步）：有 AVX-512 的 CPU 上用 IFMA／AVX512 的 kernel，輸出和預設的 `HEXL` 逐位元相同；沒有 AVX-512 的 CPU 上 `AUTO` 選 `SCALAR`，比 `HEXL` 慢，這時去掉這個選項（見第 2 節的 `KERNELS`）。

| n | 今天的 2-bit 對等設定（一把金鑰，KS 在 q；`docs/COMPARISON.md` 第 9 節） | preset | Q′ 上的 gadget | p_fail，σ_e = 1 [Mod] | σ_e 上限，目標 2^-122 [Mod] | KSK [Mod] | 時間 [Mod] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2048 | L5 + KS(4,8,4)：2^-146.6，KSK 64 MiB | L4，`KS_QBITS=26` | (64, 3, 8) | 2^-123.9 | 4.97 | 24 MiB | ×0.82（L5 → L4） |
| 4096 | L5 + KS(8,5,6)：2^-124.7，KSK 80 MiB | L4，`KS_QBITS=27` | (256, 2, 11)，預設 | 2^-132.4 | 15.40 | 32 MiB | ×0.82（L5 → L4） |
| 8192 | L4 + KS(8,6,5)：2^-136.1，KSK 192 MiB | L4，`KS_QBITS=27` | (256, 2, 11)，預設 | 2^-143.0 | 43.82 | 64 MiB | ×1.0 |

n=2048 和 4096 的加速來自 accumulator 從 L5 降到 L4（每個 message 的 N 點 transform 920 → 736、800 → 640）；n=8192 速度不變，只是 KSK 變小。σ_e 上限是 2^-122 = 宣稱值 − 2 之下最大的 σ_e；`P_FAIL_CLAIM=-120` 時程式自動選它。

**量測 [M]**（開發機；FAILURE_PROBABILITY 用 `FAIL_KEYS=2 FAIL_TRIALS=4`，也就是每組金鑰 2 次 bootstrap；沒有 `FIXED_SEED`）：

| n | BOOTSTRAP 解密 | 報表：模型 σ／σ_e／p_fail（σ_e = 1） | KSK／全部金鑰 | 合併樣本 S | 合併 r（SE）；每組金鑰 r | 實測 RMS 代入的 p_fail | `[ext KS] pipeline` r（每組金鑰；平均 ÷ 模型） | `[two-key switch]` r | 錯誤輸出 | claim gate：r + 2SE ≤ r_max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2048 | PASS | 4496.4／4.97／2^-123.9 | 24.00／63.12 MiB | 8,192 | 0.9801（0.0077）；0.9691–0.9909 | 2^-126.6 | 1.027（1.0165／1.0370；+0.0042／-0.0072） | 1.008 | 0/8192 | 0.9954 ≤ 1.0090：PASS |
| 4096 | PASS | 8736.2／15.40／2^-132.4 | 32.00／66.66 MiB | 16,384 | 0.9762（0.0054）；0.9724–0.9800 | 2^-127.2 | 1.003（1.0060／1.0007；-0.0086／+0.0081） | 1.005 | 0/16384 | 0.9870 ≤ 1.0096：PASS |
| 8192 | PASS | 25644.8／43.82／2^-143.0 | 64.00／93.91 MiB | 32,768 | 0.9809（0.0038）；0.9756–0.9862 | 2^-125.8 | 1.006（1.0063／1.0052；+0.0120／-0.0198） | 0.998 | 0/32768 | 0.9886 ≤ 1.0103：PASS |

- 表中的「報表」三個數字（σ、σ_e、σ_e = 1 時的 p_fail）和 KSK，都和上一個表的 [Mod] 值到印出的位數相同（這些執行用的是 V5 之前的 σ_e；V5 之後的模型到印出的位數也一樣，見第 6 節）。
- 多跑一次 n=2048、8 組金鑰（`FAIL_KEYS=8 FAIL_TRIALS=16`，32,768 個樣本）：合併 r 0.9817（SE 0.0038），每組金鑰 0.975–0.987；`[ext KS] pipeline` 1.002（每組金鑰 0.990–1.013，平均 ÷ 模型都在 ±0.024 以內）；two-key switch 1.002；0 個錯誤輸出；claim gate 0.9894 ≤ 1.0090，PASS。上表 n=2048 的 1.027 是兩組金鑰下的抽樣起伏。
- 對照：key switch 還在 q 的預設 build，同一個 probe 只列出、不判斷。n=2048 VAR8 P2（`FIXED_SEED=7`，兩組金鑰）量到 0.958，兩組金鑰的平均是模型 σ 的 +0.226 和 +0.008 倍；n=2048 論文參數是 1.009，平均 +0.306、+0.232 倍。這就是 base 4 digit（平均 −1/2）留下的每把金鑰偏移；升高模數後，平均都在 ±0.024 倍以內。
- 時間（開發機，`BENCH_ITERS=2`，和今天 n=2048 的 2-bit 對等設定交錯跑 3 對；沒有 taskset）：對等設定 3.63／3.50／3.45 ms，preset 2.93／2.78／2.94 ms（每個 message），成對的比值 0.807／0.793／0.853，中位數 ×0.81，和模型的 ×0.82 一致。這台 VM 的抖動有 ±10–20%，只能看倍數。固定 core、更多對的量測見本節最後的「VM 計時 [M]」。
- 這幾次只檢查變異數和模型，看不到 2^-120 的尾端：claim gate 的 PASS 表示實測 RMS 加兩個標準誤沒有超過宣稱值對應的 r_max，不代表 p_fail 已經驗證到 2^-120。
- 正式宣稱前，請照上面的指令用 `FAIL_KEYS=16` 重跑（合併的標準誤約 0.1–0.2%）；最後一步在最終程式上跑了（下面）。

**最後一步：三個預設的 16 組金鑰關卡（V5 之後）**【實測】：bitid 的 `${n}_raised` 選項（宣稱 2^-120），用 `b33e81e` 的匯出（和最終程式只差 `include/Tests.h`，它只編進 TEST build），每條 16 組金鑰、FAIL_TRIALS 160／96／48（n = 2048／4096／8192）、沒有 `FIXED_SEED`、`NTRU_KERNELS=auto`；claim gate 的 SE 用 F4 的 max(SE, 每組金鑰 r 的標準差 ÷ √16)：

| 執行 | S | 合併 r（SE） | 每組金鑰的 r | r + 2·SE_gate ≤ r_max | claim gate | `[blind rotation]` 合併［每組金鑰］ | `[two-key switch]` | `[ext KS]` | 錯誤輸出 | σ_e／σ_e = 1 的 p_fail |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2048_raised | 327,680 | 0.9821（0.0012） | 0.974–0.996 | 0.9847 ≤ 1.0090 | PASS | 0.9818 ［0.975–0.995］ | 0.9989 | 0.9986 | 0 | 4.97／2^−123.85 |
| 4096_raised | 393,216 | 0.9830（0.0011） | 0.970–0.994 | 0.9858 ≤ 1.0096 | PASS | 0.9810 ［0.969–0.994］ | 0.9997 | 1.0014 | 0 | 15.40／2^−132.40 |
| 8192_raised | 393,216 | 0.9823（0.0011） | 0.976–0.991 | 0.9845 ≤ 1.0103 | PASS | 0.9783 ［0.970–0.985］ | 0.9995 | 0.9983 | 0 | 43.82／2^−142.99 |

- 全部 PASS：沒有被列出的金鑰組，錯誤輸出 0。R4-1 驗證時的 16 組金鑰執行（V5 之前）合併 r 是 0.9797／0.9828／0.9826，差 +0.0024／+0.0002／−0.0003。
- 報表的模型數字和 `noise_model.py eval --json` 相同（25 條一起比，相對差 ≤ 2.1e-16，見 R4-4 第二部分的重跑）【實測】。

**雜訊模型的 Python 對照** [Mod]（`scripts/noise_model.py`，用法見 `scripts/README.md` 的「R4-1」一節）：
- 同一個模型。`Params` 多了 `ks_qbits`、`v_F`，`Params.ks_mod` 從 `include/Param.h` 的 case 行讀 Q′，程式裡沒有第二份表（`--param-h` 可以換檔案）。升高模式下 E_ms、E_ks 換成上面的四項，算術和 `include/NoiseModel.h` 相同，其他公式照舊。沒有新旗標時，`tables`、`eval`、`lut`、`twokey`、`search` 的輸出和 a5be0ac 逐字相同；`selftest` 多了下面的 R4-1 檢查（全部通過），所以它的輸出不再和 a5be0ac 相同；原有的檢查行不變。
- 給和 C++ 一樣的選項，`eval` 就印出報表上的數字。對應關係：`-DKS_QBITS=b` 是 `--ks-qbits b`（或 `-D KS_QBITS_OVERRIDE=b`，沒給 `-D KS_BQ_OVERRIDE` 時和 Param.h 一樣用預設 gadget），`-DTWO_KEY=ON` 是 `--two-key`，`-DP_FAIL_CLAIM=c` 是 `--p-fail-claim c`：

```bash
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR8 \
        --ks-qbits 26 --Bq 64 --drop 8 --p2 --msg-bits 2 --two-key --p-fail-claim -120
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_4096 -D ACC_PARAM_VAR8 \
        -D KS_QBITS_OVERRIDE=27 --p2 --msg-bits 2 --two-key --p-fail-claim -120
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_8192 -D ACC_PARAM_VAR8 \
        -D KS_QBITS_OVERRIDE=27 --p2 --p2-odd-ksaut --msg-bits 2 --two-key --p-fail-claim -120
```

| n | Q′ 上的 gadget | σ（P2 模型） | σ_e 上限：2^-122／2^-120／2^-102 | p_fail：σ_e = 1／沒有 switch | E_ms1 + E_ms2 | E_ks：KSK 雜訊 + 捨去位元（佔 E_out） | KSK |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2048 | (64, 3, 8) | 4496.4 | 4.97／7.14／18.33 | 2^-123.9／2^-123.9 | 0.54 + 85.3 | 213,966 + 35,644（1.2%） | 24 MiB |
| 4096 | (256, 2, 11)，預設 | 8736.2 | 15.40／16.95／28.83 | 2^-132.4／2^-132.5 | 0.55 + 170.7 | 4,578,172 + 2,289,016（9.0%） | 32 MiB |
| 8192 | (256, 2, 11)，預設 | 25644.8 | 43.82／46.25／67.12 | 2^-143.0／2^-143.0 | 5.07 + 341.3 | 85,043,906 + 21,260,328（16.2%） | 64 MiB |

- 和三份 preset 的 C++ 報表比（這一步重新編譯 b06065f，BOOTSTRAP、`BENCH_ITERS=1`）：每份報表 37 個和模型有關的 `BITID` 值（各 E 項、σ、各個 log2 p_fail、σ_e = 1 時的 p_fail、Q′ 和 gadget、KSK 位元組數），Python 算出的和 `%.17g` 印出的完全相同；只有 σ_e 是二分搜尋，相對差 ≤ 2·10^-16。報表上人看的數字（σ、σ_e、p_fail、KSK MiB）用 `eval`、`twokey`、`lut` 各自重現，到印出的位數都相同。`selftest` 把 σ、σ_e、σ_e = 1 時的 p_fail、E_ms1、E_ms2、兩個 E_ks 項（相對誤差 < 10^-9）、設計的兩位小數（2^-120 時的 σ_e 7.14／16.95／46.25；設計印的是 V5 之前的 7.15／16.96）和 KSK 位元組數列為檢查項。
- 同一個模型也重現設計（design_ks 5.1、5.4）的其他列 [Mod]（n=2048、VAR8 P2 L4、2-bit LUT、σ_e = 1）：b = 27 預設兩位 2^-118.9（達不到 2^-122，所以 n=2048 用 b = 26 三位）、b = 28 兩位 2^-121.9、b = 29 兩位 2^-124.3、b = 30 兩位 2^-124.9、b = 25 三位 (64, 3, 7) 2^-120.3。`lut --ks-qbits b` 和 `twokey --ks-qbits b` 列出每組參數在 Q′ 上需要的 gadget 和 σ_e 上限。
- E_ms1 + E_ms2 不到 E_out 的 10^-5。KS 的兩項在 n=4096、8192 佔 9% 和 16%，這兩個 n 用兩位的預設 gadget 就夠。n=2048 的 L4 即使 KS 沒有雜訊也只到 2^-125.3（σ_e = 1），離 2^-122 只有 3.3 bit，所以要用三位。
- 下面兩組實例（S4 和 σ_e = 1 的 f_s）的確切輸入，是 `python3 scripts/noise_model.py estimator-inputs` 的第 5 節（`docs/estimator_inputs.md`）。

**安全度的關卡。** 這些 preset 只有在使用者用原版 DvW estimator（NTRUFatigue 的 `estimator.sage`）和 Lattice Estimator 跑過下面兩組實例、而且都通過之後，才能宣稱 128-bit 安全。這裡沒有估算任何安全度。
- **S4：使用者金鑰 F 在 Q′（KSK）。** 維度 n、模數 Q′，F 和 KSK 的雜訊都是 P(0) = 1/2 的三元分佈（變異數 0.5）。DvW：`combined_attack_prob(Q′, n, 0.5, ntru="circulant", fixed_tours=8)`，要求 β ≥ 331／328／324（n = 2048／4096／8192）。Lattice Estimator：n、q = Q′、secret CBD(1)、error CBD(1)，m = 2n，以及 m = N·l′_max·n（全部的 KSK 列；l′_max = 4，涵蓋之後 3、4-bit LUT 在同一個 Q′ 會用到的 gadget）。n=2048 是唯一可能接近 DvW 邊界的 n（根據 n=1024 資料外插的推論 [Inf]，不是估算），要先跑；b = 26 不通過時，可以改用較小的 b 並保留 L5（KSK 仍然變小，速度不變）。
- **f_s：σ_e 取最小值 1。** 稀疏金鑰 f_s，h 不變（46／32／26），error 是 σ_e = 1 的高斯：K_0 單獨（m = n）和全部 L 個 K_l（m = L·n）。error 越小，f_s 越容易受攻擊 [Inf]，所以 σ_e = 1 的結果涵蓋每個 preset 實際用的 σ_e（都 ≥ 1）。DvW 的輸入仍是 h/n。
- 這兩組的確切輸入（Sage 片段與紀錄表）由 `python3 scripts/noise_model.py estimator-inputs` 的「R4-1 raised KS: S4」一節印出（`docs/estimator_inputs.md`）。報表的安全度輸入也會印出每次執行的 S4 那一行。
- 仍然是假設、沒有任何 estimator 涵蓋的部分：金鑰的循環 F → f_s → f_Q → F（KDM／circular security；two-key 模式本來就有這個循環，這一步只改變 f_Q → F 這一邊的模數）；F 在 q（使用者）和 Q′（KSK）兩個模數上被當成兩個獨立的實例；多個 KSK 列組成的 multi-sample 格。

**驗證（這一步的程式，開發機）：**

- TEST：n=2048 VAR8 P2 共 85 項（原有 73 項加 `[ksraise]` 12 項）全部通過；n=2048 preset 的旗標 86 項（含第 11 項）全部通過，原有測試的金鑰在 q 用論文 gadget；n=2048 論文參數（P0 build）85 項全部通過。`NTRU_TESTS=ksraise`：n=4096、8192 VAR8 P2 各 12 項，n=4096 preset 的旗標 13 項，全部通過。
- 逐位元（`scripts/bitid.sh check`，R4-0 的 golden，a5be0ac、`FIXED_SEED=7`）：quick 矩陣原有的 8 組全部 PASS，沒有改變或缺少的行（新的 `2048_raised` 是 NO-GOLDEN）；full 矩陣裡這一步碰到的 6 列（三個 n 的對等設定、n=4096／8192 two-key、n=2048 LEGACY）11 組全部 PASS。紀錄裡多出的只有 `BITID` 行：`param.q_ks`、`[ext KS] pipeline` 的統計，two-key build 另有 `two_key.target`、`two_key.log2_pfail_sigma1` 和 probe 的 `model_sigma`、`r`。
- 整份輸出和 a5be0ac 比（`FIXED_SEED=7`，計時的數字不算）：n=2048 VAR8 P2 的 BOOTSTRAP 和 FAILURE_PROBABILITY（`FAIL_TRIALS=4 FAIL_KEYS=2`），以及論文參數 P0、2-bit LUT、two-key、對等設定、LEGACY，原本的每一行都按順序保留，只多出新的行；`CIPHERTEXT_HASH`、`FAILURE_HASH` 相同。
- `noise_model.py tables` 和 5 組現有設定的 `eval --param-h include/Param.h` 輸出，和 a5be0ac 逐字相同；`selftest` 原有的檢查行不變，只多了 R4-1 的檢查（見上面的 Python 對照；C++ 那個 commit 時 `selftest` 也還逐字相同）。
- CMake：`KS_QBITS` 沒有 `TWO_KEY`、配 `KS_PARAM=SHORT`、21／31／abc、b = 26 配 `KS_BQ=4 KS_DROP=4`（l′ = 11）、`KS_DROP` ≥ b、native 參數組、n=8192 配 b = 22（Q′ < q）、`ACC_Q` 等於 Q′，都會報錯；兩種警告各自出現；選項不會留在 cache。另外 `ENABLE_PROFILE`（Q′ 上的 transform 算在 base ring：每次 bootstrap N·l′ + 1 = 3,073 次，每個 message 1.5 次）、`ENABLE_MEMORY_CHECK`（KSK 24.00 MB）、LEGACY 加升高模數（解密 PASS）和 native 參數組都編譯、執行過。

**VM 計時 [M]**（這台 4 vCPU 的開發 VM。下面是同一台 VM 上成對量測的比值，不是論文數字；論文要用的時間只能來自使用者在 c8a 上的執行：`BENCH_ITERS=100`、固定 core、交錯）：

- 方法：程式是 7010691，`-DSELECTED_FUNC=BOOTSTRAP`。用 `taskset -c 2 nice -n 10` 執行，對等設定和 preset 成對交錯，順序 AB、BA、AB…。每次執行取報表的 `Amortized`（每個 message 的時間），比值是同一對裡的 preset ÷ 對等設定。所有執行的解密都是 PASS。
- 同一次執行裡的幾次 bootstrap 可以差 ±20%，同一個 binary 前後兩次執行也會差到 20%，所以只比成對的比值。

| n | 成對數（`BENCH_ITERS`） | 對等設定（ms／message，中位數） | preset（ms／message，中位數） | preset ÷ 對等設定：中位數（最小–最大）；7010691，工作區沒有對齊 | 模型 [Mod] |
| --- | --- | --- | --- | --- | --- |
| 2048 | 10（5） | 3.38 | 2.84 | ×0.830（0.734–0.903） | ×0.82 |
| 4096 | 6（3） | 3.12 | 2.46 | ×0.804（0.753–0.872） | ×0.82 |
| 8192 | 3（2） | 2.21 | 2.47 | ×1.148（1.011–1.175）；另加 4 對，7 對合計 ×1.115（1.011–1.175） | ×1.0 |

- n=8192 的 preset 在每一對都比較慢。對照組是 key switch 仍在 q、但用兩把金鑰（對等設定加 `-DTWO_KEY=ON`），各 4 對：兩把金鑰 ÷ 一把金鑰 ×1.073（0.977–1.147），preset ÷ 兩把金鑰在 q ×0.988（0.934–1.134）。所以在 Q′ 做 key switch 本身和模型一樣不改變速度，多出來的時間跟著 two-key 模式（P3-A）[Inf]。兩者的 transform 和乘加次數完全相同，profile 裡變慢的是主迴圈的 transform 段（+7.7%）；第二輪已經記錄過同樣的現象（第 5 節「第二輪時間量測的說明」）。R4-5 的計時找到原因：7010691 的工作區沒有 64-byte 對齊，對齊的位置隨 build 而不同（這三個 n=8192 build 只有一把金鑰的對等設定剛好對齊）；40678cc 全部對齊之後，兩把金鑰 ÷ 一把金鑰是 ×0.985，preset ÷ 對等設定是 ×0.982（第 3 節 R4-5「VM 計時 [M]」）。所以上面「跟著 two-key 模式」的推論不成立。
- 預設路徑沒有變慢：n=2048 對等設定，7010691 ÷ 970a43f，6 對（`BENCH_ITERS=3`）×1.007（0.920–1.145）。

**2026-12-07 補記：對齊之後重量。** 上表三列都是在 7010691 的 build 上量的，那時的工作區沒有 64-byte 對齊，而且對齊的位置隨 build 而不同（R4-5 的計時用 gdb 看到 n=2048 對等設定是 48／16 mod 64、n=2048 preset 是 48／32），所以 n=2048 的 ×0.830 和 n=4096 的 ×0.804 混進了這個效應。在工作區都對齊的程式（6acfae1）重量：preset 和它的對等設定是兩個 binary，`taskset -c 2 nice -n 10` 成對交錯，各 8 對（n=2048 `BENCH_ITERS=5`，n=4096 `BENCH_ITERS=3`；n=4096 的對等設定是 `-DACC_WIDTHS=5,5,5,5,5 -DKS_PARAM=SHORT`），所有執行的解密都是 PASS：

| n | `NTRU_KERNELS=hexl`（預設的路徑） | `NTRU_KERNELS=auto`（ifma） | 7010691（上表） | 模型 [Mod] |
| --- | --- | --- | --- | --- |
| 2048 | ×0.842（0.804–0.880） | ×0.835（0.789–0.904） | ×0.830 | ×0.82 |
| 4096 | ×0.836（0.779–0.923） | ×0.815（0.797–0.877） | ×0.804 | ×0.82 |

- 32 對都是 preset 比較快 [M]。所以 R4-1 的結論（n=2048、4096 的 preset 比對等設定快約 16–18%）在對齊之後仍成立；n=4096 對齊之後少了約 3 個百分點，符合舊的那一對混進了隨 build 而不同的對齊效應 [Inf，7010691 的 n=4096 build 沒有用 gdb 檢查]。n=8192 對齊之後是 ×0.982（R4-5）。兩個 back end 的比值是不同時間量的，彼此不成對；`auto` 本身的效果見第 3 節 R4-2「VM 計時 [M]」。

計數（`ENABLE_PROFILE`，不隨金鑰改變；每次 bootstrap 的精確次數是另外把 profile 的計數器在程式結束時印出來，這段程式沒有放進 repository）、extKS 段的時間（profile 每組 3 次，n=8192 4 次，取中位數）、大小（報表的 sizes 行）和產生金鑰的時間（報表的 `KeyGen`）。每格左邊是對等設定，右邊是 preset：

| n | external KS 的 n 點 transform（每次 bootstrap） | 主迴圈 N 點 transform（每個 message） | 長度 N 的乘加（每個 message） | extKS 段（µs／message） | KSK | 全部金鑰 | 產生金鑰（ms，中位數；成對比值） |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2048 | 8,193 → 3,073 | 920 → 736 | 3,864.2 → 3,128.2 | 52.9 → 34.3 | 64 → 24 MiB | 112.52 → 63.12 MiB | 246.5 → 175.0（×0.70） |
| 4096 | 5,121 → 2,049 | 800 → 640 | 3,328.1 → 2,688.1 | 53.3 → 32.8 | 80 → 32 MiB | 122.50 → 66.66 MiB | 235.4 → 182.5（×0.78） |
| 8192 | 6,145 → 2,049 | 624 → 624 | 2,294.5 → 2,294.5 | 62.7 → 35.5 | 192 → 64 MiB | 220.47 → 93.91 MiB | 437.2 → 246.8（×0.57，7 對） |

- transform 次數和設計（design_ks 第 6 節）的模型完全相同：key switch 是 N·l + 1（preset 的 l′ = 3／2／2），主迴圈是 L5 → L4 的 920 → 736、800 → 640。two-key 的 F → f_s switch 另外每次 bootstrap 用 21／22／24 個 n 點 transform（bit_width(q−1) + 1）。主迴圈的 external product 數不變（每個 message 184.5／160.25／157.75 個），L5 → L4 少的是每個 external product 的 transform（5 → 4）和乘加。
- extKS 段也包含 n 個 accumulator 從 Q 換到 q 或 Q′ 的 modulus switch。每個 message 省 19／20／27 µs，是一個 message 的 0.5–1.2%；n=2048、4096 的加速幾乎都來自主迴圈。
- KSK 和全部金鑰和設計（design_ks 5.2）的數字相同（64 → 24、80 → 32、192 → 64 MiB；112.5 → 63.1、122.5 → 66.7、220.5 → 93.9 MiB）。`ENABLE_MEMORY_CHECK` 量到的 KSK 是公式加 24 bytes，全部金鑰 112.98 → 63.50、122.90 → 66.99、220.74 → 94.18 MiB。產生金鑰變快主要是因為 KSK 變小（N·l′ 列）；n=2048、4096 的 BSK 也從 L5 變成 L4。

### R4-4 3/4-bit LUT、依訊息寬度調整 accumulator 雜訊、two-key 配較小的 h（第一部分：不需要 Stack A 的部分）（`include/Param.h`、`include/NTRU.h`、`src/NTRU.cpp`、`src/P2.cpp`、`include/NoiseModel.h`、`main.cpp`、`include/Tests.h`、`CMakeLists.txt`、`scripts/bitid.sh`、`scripts/noise_model.py`）

使用者的第 4 項：「之後依序是：3/4-bit LUT、依訊息寬度調整 accumulator 雜訊、two-key 配較小的 h（GP25 的技術）」。這一節是第一部分，只做不需要 Stack A（第 3 項）、也不依賴 R4-2 b 部分 blocked MAC 的部分（blocked MAC 已接進各層，見第 3 節 R4-2 b 部分；R4-4 接到它之後的驗證見下面「量測」的最後一項）：
- **4b**（依訊息寬度調整 accumulator 雜訊）：preset `VAR16`／`VAR32`／`VAR64`／`VAR128`、上限規則、多個 word 的 CBD 取樣器、每個 scheme 自己的雜訊、報表。
- **4c**（two-key 配較小的 h）：σ_e 的下限 `TWO_KEY_QSIGMA_BITS`、自動 σ_e 的 κ、C++ 的 rejection-sampling δ。
- **4a 不需要 schedule 的部分**：`LUT_KAPPA`、以宣稱值為準的警告、升高 KS 時每組金鑰的 band、LUT 鏈的錯誤輸出分成兩個事件、p = 8／16 的端到端測試、Phase A 的 preset（寫在文件裡的指令）和它們的 16 組金鑰關卡。

第二部分（需要 Stack A 的部分：`lutpresets`、每個 `--schedule` 選項、Phase B 的 preset、4c 配 Stack A、第 3 項在 ς² = 64 的 `[blind rotation]` probe）見下一節。這一步沒有任何計時：R4-4 設定的計時（在已接上 blocked MAC 的程式上）留到 VM 安靜的時段。

**沒有新選項時輸出逐位元相同。** 新選項是 `LUT_KAPPA`、`TWO_KEY_QSIGMA_BITS`、`ACC_PARAM=VAR16..VAR128` 和更寬的 `ACC_NOISE`；不用它們的 build 抽的亂數、金鑰和每一行 `BITID`／`CIPHERTEXT_HASH`／`FAILURE_HASH` 都不變，報表只多出新的行（下面的 R1–R3，和 LUT 的 FAILURE_PROBABILITY 換掉的 `[LUT]` Poisson 行），在 q 做 key switch 的 FAILURE_PROBABILITY 的 band 那一行多一句「只供參考」。證據 [M]（每次都用那個 commit 的 `git archive` 匯出）：加入 LUT 鏈兩個事件、4b、4c 的三個 commit 和實作的最後一個 commit 跑 `scripts/bitid.sh check S3a_6acfae1.txt --quick`，10 組都是 0 changed／0 missing／0 added（只改 Param.h 的第一個 commit 只編譯過；`Tests.h`、`bitid.sh` 的 full 矩陣列和文件那三個 commit 沒有另外跑）。實作的最後一個 commit 和審查修正之後的最後一個 commit 各跑一次 `--full`：S3a golden 的 51 組都是 0 changed／0 missing／0 added（3,684 行相同），R4-4 新的 10 組是 NO-GOLDEN，BUILD ok、EXIT 0；後者的紀錄是 S5a 的 golden 檔（`S5a_<commit>.txt`）。

**這一步沒有任何安全估算。** VAR16–VAR128 的 Q 和 σ_e 的下限 σ_min 都是佔位的值，要等使用者跑完 DvW estimator 和 Lattice Estimator（`docs/estimator_inputs.md` 第 6、7 節）才能用；在那之前不能說它們安全。報表對 VAR16–VAR128 preset 自己的 (Q, 變異數) 標 `[S5: extrapolated, not estimated]`，對其他變異數 > 8 的組合標 `[S5: not estimated]`；cmake 對每個變異數 > 8 的組合都警告「沒有任何估算涵蓋」。

#### 4b：accumulator 雜訊可以寬到 Var(f_Q) = 2p²

**規則（design_presets 3.1）。** EncV 和 `ksk_aut` 的雜訊不能比 accumulator 的金鑰窄：在 f_Q 之下任兩列就是一個兩半都是雜訊的 NTRU 實例，DvW 的輸入是兩者裡較窄的一個。P3-C 之後金鑰是 f_Q = 1 + 2p·f′（p = 2^MSG_BITS，f′ 三元、變異數 1/2），Var(f_Q) = 2p² = 8／32／128／512（MSG_BITS = 1／2／3／4），所以上限從 8 放寬成 **ς² ≤ 2p²**，DvW 的輸入是 min(Var(f_Q), ς²) = ς²。NAND（p = 2）仍是 8，二元的 build 不受影響。檢查的地方：
- cmake（BOOTSTRAP、FAILURE_PROBABILITY，以及沒有或不合法的 `SELECTED_FUNC`，它跑 BOOTSTRAP）：以 6 × 變異數為單位的整數比較（TERNARY 3、`UNIFORM<B>` 2B(B+1)、`CBD<η>` 3η，上限 12 << 2·MSG_BITS），超過就 FATAL_ERROR，訊息寫出需要的 `MSG_BITS`。preset 的雜訊從 `include/Param.h` 讀（`#define ACC_PRESET_NOISE` 那一行）；讀不到時 FATAL_ERROR，不會默默關掉檢查。native 參數組用 `ACC_NOISE`，沒給時是三元。
- `AmortizedScheme::gen_sk_key()`：第一個敘述，在抽任何亂數之前，變異數 > 2p² 就丟例外，訊息寫出兩個數字。
- `NativeScheme` 的建構子仍是 (0, 8]（它的金鑰 f_acc = 1 + 4f′），訊息和失敗的位置都和以前相同；`NTRUScheme` 的建構子只檢查 > 0。
- TEST 和 REJECT_SAMPLING 不套用上限（plan C16）：測試自己選 p，`fit_test_noise()` 把雜訊調到那個 p 容許的範圍；REJECT_SAMPLING 不抽 accumulator 金鑰。那時只剩取樣器的限制：CBD η ≤ 1024、`UNIFORM<B>` 的 B(B+1)/3 ≤ 512（4-bit 的上限）。

**Preset**（`include/Param.h`；四個區塊用和原有 preset 相同的四行格式，cmake 和 `noise_model.py` 都讀它）：

| `ACC_PARAM` | Q | log2 Q | 雜訊 | 寬度（L4） | 需要 | 參照路徑（S3a 的上限規劃，design_presets 3.5） | 狀態 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| VAR16 | 52,746,241 | 25.653 | CBD 32（ς² = 16） | 7,7,6,6 | MSG_BITS ≥ 2 | 不需要（Q < 2^26） | S5：外推、未估算 |
| VAR32 | 106,524,673 | 26.667 | CBD 64（32） | 7,7,7,6 | MSG_BITS ≥ 2 | 精確上限（`inner_product_lazy` 一次取模到 L = 406、存的 K_0 到 L = 101） | S5：外推、未估算 |
| VAR64 | 203,274,241 | 27.599 | CBD 128（64） | 7,7,7,7 | MSG_BITS ≥ 3 | 精確上限（L ≤ 111／27）；21Q < 2^32，U32 NTT 可用 | S5：外推、未估算 |
| VAR128 | 403,150,849 | 28.587 | CBD 256（128） | 8,7,7,7 | MSG_BITS ≥ 3 | 精確上限（L ≤ 28／7）；3-bit 層（第 3 項）要分段 | 實驗性；S5：外推、未估算 |

四個 Q 都是質數、≡ 1 mod 2048，寬度加起來剛好是 bit_width(Q−1) = 26／27／28／29 [Exact]。VAR16、VAR32、VAR128 是擬合邊界以下最大的這種質數；VAR64 依 plan C1 取 2^27.599 以下最大的（21Q < 2^32，比設計的擬合質數 209,651,713 低 0.04 bit，好讓沒有 IFMA 的 CPU 也能用 U32 的 NTT）。VAR128 不在 plan C1 的決定規則（「≤ 2^27.6 裡通過的最大候選」）之內：它的 Q 是擬合質數，只是實驗用的佔位值；規則在 ς² = 128 的候選會是 201,564,161（2^27.587）[Exact]。

**Q 為什麼是外推的（instance S5）。** 設計筆記在 N = 1024、β = 335 只有 ς² = 0.5／2／4／8 四個點（log2 Q = 19.82／22.34／23.49／24.60）。用 (ln Q)² = A + B·ln ς² 最小平方擬合，A = 214.231、B = 36.767，殘差 +0.0003／−0.0029／+0.0047／−0.0020 bit [Exact，對設計的數據]；ς² = 16–128 是往外推 1–4 次加倍 [Inf]。另一個形式（log2 Q 對 log2 ς² 線性，每加倍 +1.110 bit）在 16／32／64／128 分別多 0.056／0.152／0.285／0.4515 bit [Mod]，設計取較低的那個。這些 Q 是要交給 estimator 的候選，不是參數；`python3 scripts/noise_model.py accvar` 印出擬合、每個 ς² 的候選質數（擬合、−0.5、−1 bit）和每個候選的 kernel 上限。

**DvW 沒有涵蓋的另一個實例：f′ 的 LWE 看法（design_presets 3.2）。** 每一列已知訊息的 EncV 或 `ksk_aut` c 滿足 (2p·c)·f′ − e = −c + （已知項）(mod Q)：secret 是 f′（三元，變異數 1/2）、error 是 e（變異數 ς²）的 ring-LWE。固定 f′ 時 primal 攻擊只看 Q/σ，在 DvW 邊界上一起放大 ς² 和 Q 會讓這個看法變弱（Q 每加倍約 +1.0–1.1 bit，σ 只 +0.5 bit）。設計的粗略指標（2016 年的 primal-uSVP 條件，沒有 hybrid、dual 或成本模型；**不是安全估算** [Inf]）在 ς² ≥ 128 時降到 HE 標準 128-bit 點的程度，所以 VAR128 是實驗性的、再往上不提供。報表的安全度輸入多一行 Lattice Estimator 的 LWE 看法（下面的 R2），由 estimator 決定。

**取樣器（critique_correctness F10）。** `generate_acc_noise_with(poly, dist, gen)` 在給定的產生器上跑 UNIFORM 和 CBD；`generate_acc_noise()` 前三個敘述照舊（`assert_serial`、三元的分支、`static std::mt19937_64 gen = make_seeded_rng()`），再呼叫它，所以這個取樣器的產生器仍在同一個時間點建立，`FIXED_SEED` 的串流編號不變。η ≤ 32 和 UNIFORM 的迴圈原封不動（同樣的 `gen()` 呼叫、同樣的順序）；η > 32 每個係數抽 W = ⌈η/32⌉ 個 word，前 W − 1 個用 32-bit 的 mask，最後一個用 η − 32(W−1) 個 bit（1–32），加總 popcount(r & m) − popcount((r >> 32) & m)，變異數 η/2、|v| ≤ η，上限 η ≤ 1024。`_with` 拒絕 TERNARY（它有自己的產生器）。

**每個 scheme 自己的雜訊。** `NTRUScheme::acc_noise_`（從 build 的 `acc_noise` 初始化）和 `acc_noise_variance()`、`acc_noise_dist()`；`AmortizedScheme::set_acc_noise(d)` 必須在 `gen_sk_key()` 之前（之後、η 不在 [1, 1024]、B < 1、不認得的種類、變異數 ≤ 0 都丟例外）。產生金鑰的每個地方（`encryptVec`、`gen_automorphism_ks_key`、P2 的 `encrypt_merged`）都改讀這個成員；`main.cpp` 的 `pre_keygen()` 設 build 的雜訊（不抽亂數、值相同），`build_model()` 讀 scheme 的變異數。R4-3（Stack A）合併進來之後，報表和 `BITID` 的每層雜訊（`layer_noise_of`：`blind_rotation.layer<m>.noise`／`.dropped`）也讀 scheme 的變異數；BOOTSTRAP 和 FAILURE_PROBABILITY 的 scheme 用 build 的雜訊，所以這些行的值不變。

**TEST 的例外與 `fit_test_noise()`（design_presets 3.8、plan C16）。** 測試的 scheme 用 build 的雜訊，除非它比那個 scheme 的金鑰能容許的寬（變異數 > 2p²，也就是 VAR16 以上的 build 裡 p 小的測試）；那時改用 CBD(4p²)（變異數剛好 2p²）。`keygen_amortized`、`keygen_two_key`、`keygen_raised` 和測試裡直接呼叫 `gen_sk_key()` 的地方都先呼叫它；沒有呼叫的話，VAR16 以上的 build 會在規則那裡丟例外，而 `run_all` 沒有每個群組各自的 catch，之後的群組就全部不會執行。預設 build 的雜訊從不超過測試的 2p²，所以它什麼都不做。R4-3 的 `[p2k]` 合併進來之後也一樣：T3 的 p = 4 scheme、T6、T9 和 T7 的 `keygen_schedule` 在產生金鑰之前呼叫它，T3、T6 和 T7 的模型的 s2 讀 scheme 的雜訊（`acc_noise_variance()`），不讀 build 的；少了這些，VAR16 以上的 TEST build 會停在 `gen_sk_key()`（雜訊比 2p² 寬），或拿量到的雜訊和另一個變異數比。

**報表**（每個 amortized build；只多出新的行）：
- R1（在 `bsk/ksk_aut noise:` 之後）：`accumulator noise rule (R4-4): variance 8 <= Var(f_Q) = 2p^2 = 8 (p=2, f_Q = 1 + 4 f'); DvW input min(Var(f_Q), variance) = 8; Q = 25417729 = 2^24.599`（VAR8 的例子）。變異數 > 8 時：VAR16–VAR128 的 preset 組合（preset 的 Q、沒有 `ACC_Q`，而且是 preset 自己的雜訊變異數）加上 ` [S5: extrapolated, not estimated]`；其他 (Q, 變異數) 組合（`ACC_Q`，或在 preset 的 Q 上用 `ACC_NOISE` 換成別的變異數，例如 VAR64 配 `CBD100`）是 ` [S5: not estimated]`。R4-4 審查後改正：以前只看 `ACC_Q`，所以 VAR64 配 `CBD100`（變異數 50）也標成 extrapolated，可是擬合外推的只是 preset 自己的變異數；cmake 和 `noise_model.py eval` 本來就說這種組合沒有任何估算涵蓋。VAR128 的 preset Q 不論雜訊都另外寫 `VAR128 experimental: the LWE view of f' is at the edge (design_presets 3.2)`。
- R2（安全度輸入）：`accumulator ring, DvW estimator` 那一行在變異數 > 8 時加上同樣的標記；新的一行 `accumulator ring, Lattice Estimator (LWE view of f', design_presets 3.2): n=N=1024, q=Q, secret f' ternary (P(0) = 1/2: CBD(1)), error the bsk/ksk_aut noise (CBD(η), variance ς²), m = 2N = 2048 and 16N = 16384`。

#### 4c：two-key 配較小的 h

**σ_e 的下限（design_presets 4.2、4.5）。** `TWO_KEY_QSIGMA_BITS=b`（8–22，要 `TWO_KEY=ON`）：σ_e ≥ σ_min = max(1, q/2^b)。GP25 的 q/σ_e 約 2^15，所以 b = 15 時 σ_min = 28.875／57.750／176.000（n = 2048／4096／8192）[Exact]。σ_e 仍取目標之內最大的 σ_auto（不是 σ_min），讓 f_s 的餘裕最大；σ_auto < σ_min 表示這組設定在下限上達不到目標，程式拒絕並寫出兩個數字。因為 build 可以選到的最弱 σ_e 是 σ_min，**f_s 的估算必須在 σ_min 上跑**。`TWO_KEY_SIGMA` 給的值低於下限也會被拒絕。拒絕的順序（`setup_two_key()`）：
1. 給了 `TWO_KEY_SIGMA` 而低於下限：`TWO_KEY: TWO_KEY_SIGMA=s is below the floor sigma_min = max(1, q/2^b) = X (TWO_KEY_QSIGMA_BITS=b)`。
2. 自動、σ_auto < 1（模型本身就達不到目標）：原本的訊息，加上 `; the floor sigma_min = X (TWO_KEY_QSIGMA_BITS=b) is not the cause`（任何 b 都救不了）。
3. 自動、1 ≤ σ_auto < σ_min：訊息寫出 σ_auto、目標、σ_min，並說明 f_s 的估算要在 σ_min 上跑；建議換空間較大的參數組、較弱的宣稱，或**較大的** b（σ_min = max(1, q/2^b) 隨 b 變大而變小；那時 f_s 的估算要在新的、較低的下限上通過）。R4-4 審查後改正：以前（C++、`noise_model.py` 和這一段）寫「較小的 b」，方向相反，照著做永遠不會被接受。

沒有 `TWO_KEY_QSIGMA_BITS` 時下限是 1，判斷和以前的 `sigma>=1.0` 完全相同；下限只會拒絕，不改變任何選到的 σ_e，所以有下限的 build 不會改變任何原有的值。`HAMMING` 小於參數組的 h、又沒有 `TWO_KEY_QSIGMA_BITS` 時，cmake 警告（f_s 在選到的 σ_e 上沒有驗證過）。cmake 從 `include/Param.h` 讀參數組的 h。

**自動 σ_e 的 κ。** `noise::two_key_sigma_for(..., kappa)`：LUT 的 p_fail 用 κ·E_out + E_round + V_2k（`LUT_KAPPA`，見 4a）；NAND 的公式沒有 κ。κ = 1 時算術完全相同。

**Rejection-sampling 的 δ（design_presets 4.4）。** `sparse_key_delta_bits(n, h, R)`（`src/NTRU.cpp`，在 `sparse_key_accepted` 旁邊）：δ = −log2 p_acc，count(h) = Σ_s F_(h−1)(s)·min(R, n − s)，F_j(s) 是 j 個落在 [1, R−1] 的間隔加起來等於 s 的方法數（和 `noise_model.py pacc_counts` 同一個遞迴），用 double，每步以 2 的冪次縮放，log2 C(n, h) = Σ log2((n−i)/(h−i))，O(h·n)。和精確計數（大整數）的差在 10 個表列點都 ≤ 5.1·10^-14·max(1, δ)，暴力列舉 75 組小的 (n, h, R) ≤ 3.6·10^-15 [M，`[p4c] delta`]。報表的安全度輸入多一行（R3）：`rejection sampling of the sparse key (gen_sk_key): h=35, R_pos=2^8, p_acc=0.704014, delta = -log2 p_acc = 0.5063 bits (the record needs lambda0 - delta >= 128)`。

| n | h | ℓ_pos | p_acc | δ（bit）[Exact] |
| --- | --- | --- | --- | --- |
| 2048 | 46（論文） | 7 | 0.0352 | 4.829 |
| 2048 | 35 | 7／8 | 0.00144／0.704 | 9.444／0.506 |
| 4096 | 32（論文） | 9 | 0.605 | 0.724 |
| 4096 | 26 | 9／10 | 0.365／0.986 | 1.453／0.021 |
| 8192 | 26（論文） | 10 | 0.364 | 1.457 |
| 8192 | 23 | 10／11 | 0.238／0.969 | 2.071／0.045 |

**報表**（只在有 `TWO_KEY_QSIGMA_BITS` 的 build）：two-key 那一段多一行 R5，`sigma_e floor (R4-4, TWO_KEY_QSIGMA_BITS=15): sigma_min = max(1, q/2^15) = 28.88 (q/sigma_min = 2^15.00); sigma_e = 45.24 >= sigma_min; the f_s estimate must be run at sigma_min (design_presets 4.2, 4.5)`；安全度輸入在 f_s 的 Lattice Estimator 那一行之後多一行，σ_e = σ_min 的同一個實例。`BITID` 多 `two_key.qsigma_bits`、`two_key.sigma_min`。

**只用第 1 項的 4c 設定（design_presets 4.3）**：NAND、宣稱 2^-100（`P_FAIL_CLAIM=-100`）、`TWO_KEY_QSIGMA_BITS=15`；指令加了 `-DKERNELS=AUTO`（理由見 R4-1 的 preset 下面）。下表是**候選，等 f_s 在 σ_min 的估算**；需要第 3 項的列（「1+3」）屬於第二部分。

| n | h | ℓ_pos（δ） | 指令 | σ_e 上限（q/σ_e）[Mod] | σ_min [Exact] | 速度：對同一組、論文的 h [Mod] |
| --- | --- | --- | --- | --- | --- | --- |
| 2048 | 35 | 7（9.444） | `-DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DTWO_KEY=ON -DHAMMING=35 -DL_POS=7 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKERNELS=AUTO` | 48.25（2^14.26） | 28.875 | ×0.77 |
| 2048 | 35 | 8（0.506） | 同上，`-DL_POS=8` | 45.24（2^14.35） | 28.875 | ×0.91 |
| 4096 | 26 | 9（1.453） | `-DPARAM=CONFIG_AMORTIZED_4096 ... -DHAMMING=26 -DL_POS=9 ... -DKS_QBITS=27 -DKERNELS=AUTO` | 75.21（2^14.62） | 57.750 | ×0.82 |
| 4096 | 26 | 10（0.021） | 同上，`-DL_POS=10` | 72.5（2^14.67） | 57.750 | ×0.95 |
| 8192 | 23 | 10（2.071） | `-DPARAM=CONFIG_AMORTIZED_8192 ... -DHAMMING=23 -DL_POS=10 ... -DKS_QBITS=27 -DKERNELS=AUTO` | 155.66 < σ_min：程式拒絕 | 176.000 | — |

- n=8192 只用第 1 項時：σ_auto = 155.66 < σ_min = 176.00（P2 VAR8 L4 預設寬度），程式拒絕 [Mod]；設計的 E5 ×5 + 1/E5（223.6，×1.08，沒有好處）或第 3 項才有空間。
- ℓ_pos 加 1 讓 δ 幾乎變 0，但速度的好處從 ×0.77–0.82 降到 ×0.91–0.95 [Mod]。速度是設計的時間模型，不是量測。
- 3-bit、4-bit 在 q/σ_e = 2^15 都達不到（需要 2^17.1–2^19.7）[Mod]。這個技術是 GP25 的，沒有新意（plan 8.3 第 7 點）。

#### 4a：3/4-bit LUT（不需要 schedule 的部分）

**`LUT_KAPPA=k`（k ≥ 1，例如 2 或 1.5）。** 下一個 bootstrap 讀的是 κ 個輸出的和（Σw² = κ）時，報表預測的 p_fail、它的警告、claim 的兩行和自動 σ_e 都用 p_fail = erfc(q/(4p) / √(2(κ·E_out + E_round + V_2k)))。"(without 2^x)" 那一項和 `BITID two_key.log2_pfail_without` 用 κ·E_build + E_round；`lut.log2_pfail_sum2` 仍是 κ = 2。κ 不是 1 或 2 時，LUT 的 p_fail 行多一個「sum of k outputs」。報表多一行說明（R4）；`MSG_BITS=1` 時那一行寫 κ 對 NAND 沒有作用（cmake 也警告）。`BITID` 多 `lut.kappa`；κ ≠ 1 的 build 裡這些原有的值帶著 κ：`model.log2_pfail`、`claim.margin_met`、`two_key.sigma_e`（自動的 σ_e）、`two_key.log2_pfail_without`、`two_key.log2_pfail_sigma1`、`fail.pooled.log2_pfail_measured`、`fail.claim.r_max`、`fail.claim.pass`。
- FAILURE_PROBABILITY（critique_feasibility 6.5）：測試的鏈讀的是單一輸出（κ = 1），所以錯誤輸出的計數和它們的 λ 用 κ = 1；r = RMS ÷ 模型 σ 和 κ 無關；claim gate 的 r_max、「p_fail at the measured rms」和「the model itself, r = 1」用 κ 的公式，假設各輸出獨立 [A]。cmake 和報表都各有一行說明。
- 例子（bitid 的 `2048_kappa2`）：n=2048 VAR8 P2、2-bit、`KS_QBITS=26 KS_BQ=64 KS_DROP=8`、`P_FAIL_CLAIM=-56`、`LUT_KAPPA=2`：σ_e = 18.97（κ = 1 時 42.59），σ_e = 1 時 p_fail 2^-64.67；σ(1)² − σ(2)² = E_out/(n·W) = 1454.35 [Mod]。

**以宣稱值為準的警告。** 有 `P_FAIL_CLAIM` 時，紅色的警告改成 `WARNING: predicted p_fail 2^x is above the claimed 2^c (P_FAIL_CLAIM)`，在 lp > c 時印出（以前一律和 2^-64 比，宣稱值高於 −64 時那句話是錯的）。沒有 `P_FAIL_CLAIM` 時不變。

**每組金鑰的 band（plan 6.2 第 2 列）。** 升高 KS 的 build，FAILURE_PROBABILITY 的 sanity band 改成每組金鑰 r ∈ [0.85, 1.15]，那一行寫 `(raised key switch)`。在 q 做 key switch 的 build，每組金鑰的 band 只供參考（R4-4 審查後的決定，見下面的 T1）：那一行仍印 [0.80, 1.15] 和 yes／NO，後面加 `(informational with the key switch at q: its per-key offset is not in the model)`，紅色和判斷只看合併的 band。原因：在 q 時每把金鑰有 key switch 的偏移（base-B_q 的 digit 平均 −1/2），而且偏移隨輸出的位置變化，模型沒有這一項，所以單一金鑰的 r 可以超出任何固定的 band 而不表示模型錯：T1 的第 4 組金鑰 r = 1.18（平均 −0.34 σ）；第 4 節 `[lut]` 那一列的 260 把金鑰裡也有一把 1.16；`[ext KS]` probe 在 q 時同樣只供參考。合併的 band 是模型本身的範圍（E_out 是對金鑰和資料的變異數），仍然是判斷。只改報表；升高 KS 的 build 印的行和以前完全相同。

**LUT 鏈的錯誤輸出分成兩個事件（尾端的執行要靠它）。** R4-0 的 `[LUT]` Poisson 行（第 3 節 R4-0）把鏈上所有錯誤輸出和 N·p_next（下一次 bootstrap 讀錯的機率，代入實測 RMS）比。可是讀錯的輸入（bootstrap 把鏈上的輸入讀成另一個訊息）產生的輸出加密的是 T[m′] 而不是 T[m]（隨機排列的表），它的「誤差」是 (T[m′] − T[m])·q/(2p) + e，p = 16 時約 45 個模型 σ；一次讀錯就讓 T1 的合併均方多約 1%。所以即使尾端剛好是高斯，那一行也幾乎總是 FAIL：T1／T2／T3 在設計的 r 下 P(FAIL) = 1.00／0.94／1.00，模擬 C++ 的鏈 PASS 0/40、2/16、0/16 [Mod]。設計 E1 的「12 個對 11.4 個預期」其實是 12 個輸出解密失敗（[M]，設計階段 E1 的 log）對這個事件預期的 7.9 個（[Mod]），是巧合。現在：
- 錯誤輸出（`dec ≠ gt`，`lut_wrong` 照舊計所有的）裡，|e| ≥ 1.5·q/(4p) 的算**讀錯的輸入**（它的輸入被讀成另一個訊息：|誤差| ≥ 2t − |e|），其餘是**輸出解密失敗**。T1 約 0.5% 的讀錯落在 1.5t 以下、約 2·10^-4 的解密失敗在它之上，都遠小於 Poisson 的起伏 [Mod]。
- 讀錯的輸出不進入任何統計（R4-3 合併進來之後也包括 P2 build 的 `[blind rotation]` probe：同一個 slot 不記錄，見第 3 節 R4-3 的 probe）；沒有讀錯的試驗記錄的樣本和順序和以前完全相同（golden 的每一列 `fail.lut.wrong` 都是 0，所以 `BITID` 不變）。
- 每組金鑰另外數讀「鏈上的輸入」（上一次試驗的輸出）的試驗數 c_k。
- λ_dec = Σ_k N_k·P(|X_k| > q/(4p))，X_k ~ N(mean_k, σ_k²) 是第 k 組金鑰實測的（沒有讀錯的）輸出誤差；λ_mis = n·Σ_k c_k·P(|X_k + Z| > q/(4p) | |X_k| ≤ q/(4p))，Z² = E_round + V_2k（實測的 two-key switch，一把金鑰時 0）。兩個機率是 `include/NoiseModel.h` 的 `lut_dec_prob`、`lut_misread_prob`（中點法 20000 步，和 Simpson 法 120 萬點的參考值差 < 10^-8）。
- **在 q 做 key switch 時，輸出解密失敗和合併的高斯比**（R4-4 審查後的決定，見下面「量測」的 T1）。在 q 時一組金鑰的誤差不是一個高斯，而是各輸出位置的偏移構成的混合，尾端比 N(mean_k, σ_k²) 輕：T1 四組金鑰各自的高斯合起來應有超額峰度 0.090，實測合併的超額峰度是 0.011（SE 0.010），λ_dec 因此高估約 30%（324 對實測 253）。所以這時 λ_dec = N·P(|X| > q/(4p))，X ~ N(合併的平均, 合併的 σ²)（沒有讀錯的樣本）：這是模型本身的範圍（E_out 是對金鑰和資料的變異數；隨機金鑰在一個位置的偏移是許多 key switch 誤差的和，接近高斯 [Inf]），也就是設計 2.8 原本寫的「N·p(實測 RMS)」。每組金鑰的和另外印一行，只供參考。讀錯的輸入兩種模式都每組金鑰分開算：它的暴露量 c_k 取決於那組金鑰的重啟次數（雜訊寬的金鑰常重啟），合併的動差看不到這一點（T1：每組金鑰 12.4、合併 22.1、實測 17 [Mod，用 T1 的 `BITID`]）。升高 KS 時兩種算法幾乎相同（T2 63.8／63.5、T3 77.1／76.3），規則不變。
- 每個計數要落在自己精確的 Poisson **99%** 區間（λ < 2^-10 時必須是 0）；95% 區間和計數 ÷ λ 也印出來。用 99% 是因為精確的 95% 區間當作硬門檻，在 λ = 20–200 會拒絕正確的 λ 4.0–4.9% 的次數，99% 是 0.8–1.0% [Exact]。
- 報表的四行：`[LUT] wrong outputs k of N: a output-decryption failures and b misread inputs (...); c of T trials read a chained input`、`[LUT] output decryption: ...: PASS|FAIL`、`[LUT] misread inputs: ...: PASS|FAIL`、`[LUT] wrong outputs: PASS|FAIL (each count inside its exact Poisson 99% interval; 0 where lambda < 2^-10)`。在 q 做 key switch 時第二行是 `[LUT] output decryption: a failures; lambda_dec = N P(|X| > q/(4p)), X ~ N(mean, sigma^2) of the pooled measured errors (key switch at q) = ...`，有兩組以上金鑰時再多一行 `[LUT] output decryption per key set (informational with the key switch at q: ...): ... = x; count / lambda = y`。λ < 2^-10 時那一行的區間換成 `(lambda < 2^-10: no failure allowed)`；沒有鏈上輸入時 λ_mis = 0，比值印 `-`。沒有新增或改變任何 `BITID` 行。
- 驗證 [M]（開發機，「Count misread inputs apart from output-decryption failures ...」那個 commit 的匯出）：T1 的設定縮成 2 組金鑰、24 次試驗：45 個錯誤輸出 = 43 個解密失敗（λ_dec = 37.3，99% 區間 [23, 54]）+ 2 個讀錯（λ_mis = 2.06，[0, 7]），PASS；統計少了那 2 個樣本，max|e| = 20,083 < 1.5·q/(4p) = 22,176。

**Phase A 的 preset**（只用第 1 項；寫在文件裡的指令，不是新的選項值；設計的 `TWO_KEY_TARGET=-102`／`-96` 在這裡是 `P_FAIL_CLAIM=-100`／`-94`）：

```bash
# 3-bit，宣稱 2^-100；n = 2048 / 4096 / 8192（n=8192 自動多一個 1-bit 層）
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DMSG_BITS=3 \
      -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DMSG_BITS=3 \
      -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DKS_BQ=64 -DKS_DROP=9 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DMSG_BITS=3 \
      -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DKS_BQ=64 -DKS_DROP=9 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
# 4-bit，宣稱 2^-94（宣稱 2^-100 用同樣的 gadget，-DP_FAIL_CLAIM=-100）
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=4,3,3,3,3,3,3,3 -DMSG_BITS=4 \
      -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=4,4,4,4,3,3,3 -DMSG_BITS=4 \
      -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=4,4,4,4,3,3,3 -DMSG_BITS=4 \
      -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
```

驗證時把 `-DSELECTED_FUNC=BOOTSTRAP` 換成 `-DSELECTED_FUNC=FAILURE_PROBABILITY -DFAIL_KEYS=16 -DFAIL_TRIALS=160`（n=4096 用 96，n=8192 用 48）。

這些指令加了 `-DKERNELS=AUTO`（R4 最後一步）：有 AVX-512 的 CPU 上用 IFMA／AVX512 的 kernel，輸出和預設的 `HEXL` 逐位元相同；沒有 AVX-512 的 CPU 上 `AUTO` 選 `SCALAR`，比 `HEXL` 慢，這時去掉這個選項（見第 2 節的 `KERNELS`）。

| preset | n | 模型 σ [Mod] | σ_e = 1 時的 p_fail [Mod] | 自動 σ_e [Mod] |
| --- | --- | --- | --- | --- |
| 3-bit，2^-100 | 2048／4096／8192 | 1982.0／3664.1／10618.0 | 2^-136.54／2^-164.56／2^-184.56 | 10.99／18.52／41.83 |
| 4-bit，2^-94 | 2048／4096／8192 | 780.2／1807.2／5348.8 | 2^-113.30／2^-117.12／2^-131.80 | 4.51／6.67／16.89 |
| 4-bit，2^-100 | 2048／4096／8192 | 同上 | 同上 | 3.59／5.50／14.95 |

（4-bit 2^-100 的 σ_e 用和 C++ 一致的 automorphism 寬度，n=8192 是 7,6,6,6（critique_correctness F4）；設計 2.3 的 15.5 假設 aut = acc。）第 1 項的驗證用 4 組金鑰在 n=2048 量過 3-bit 和 4-bit 的設定，只當資訊用。16 組金鑰的關卡見下面的「量測」。

**模型的註記（plan C1 的 VAR64）。** 設計 2.3 的「1+4b、n=2048、3-bit、E4 ×4、(32,4,6)、2^-104.3」是在設計的擬合質數 209,651,713 上算的；改用 VAR64 的 preset 203,274,241（plan C1）時同一列是 2^-99.10（(64,3,8) 是 2^-95.26；V5 之前是 2^-99.11 和 2^-95.27），達不到 2^-100 的宣稱 [Mod]。n=4096 的 3-bit E4 ×5（下面的 B64 關卡）是 2^-112.85（V5 之前 2^-112.87），沒有問題。Phase B 要在 estimator 定下 Q 之後重新推導（第二部分）。

#### 選項

| 選項 | 值（預設） | cmake 的檢查 | 作用 |
| --- | --- | --- | --- |
| `ACC_PARAM` | 再加 `VAR16`、`VAR32`、`VAR64`、`VAR128` | 其他值 FATAL；雜訊 > 2p² 時 FATAL（寫出需要的 `MSG_BITS`；TEST、REJECT_SAMPLING 例外）；變異數 > 8 時警告 instance S5（preset Q 另外寫「從 DvW 擬合外推」），VAR128 另外警告是實驗性的 | 4b 的 preset |
| `ACC_NOISE` | `UNIFORM<B>`、`CBD<η>`：1 到 4 位數、沒有前導 0 | η ≤ 1024（取樣器）；其餘的上限是 2p²（同上）；`CBD08`、`CBD0`、5 位數都 FATAL；native 參數組仍是 8，超過時的 FATAL 寫出 native 的原因（R4-4 審查後；以前寫「needs MSG_BITS >= 2」，可是 native 參數組不接受 `MSG_BITS` > 1） | 單獨覆寫雜訊，現在可以寬到 2p² |
| `LUT_KAPPA` | ≥ 1 的數，小數點前最多 6 位，例如 `2`、`1.5`（不設） | 格式不對或 native 參數組 FATAL（R4-4 審查後加上位數的限制：2^64 以上的整數在編譯器的整數常數裡會繞回，例如 18446744073709551616 變成 κ = 0；`TWO_KEY_SIGMA` 同樣處理）；`MSG_BITS=1`、FAILURE_PROBABILITY 時警告 | 4a：預測的 p_fail、警告、claim 和自動 σ_e 用 κ 個輸出的和 |
| `TWO_KEY_QSIGMA_BITS` | 8–22（不設） | 範圍外或沒有 `TWO_KEY` 時 FATAL；`HAMMING` 小於參數組的 h 又沒有它時警告 | 4c：σ_e ≥ max(1, q/2^b)，否則執行時拒絕 |

每個選項都和其他選項一樣只在傳入的那次 cmake 有效。STATUS 多一行：`Item 4 (R4-4): accumulator noise CBD<16> (variance 8) <= 2p^2 = 8 at MSG_BITS=1; LUT_KAPPA= TWO_KEY_QSIGMA_BITS=`（TEST／REJECT_SAMPLING 另外寫 `[TEST/REJECT_SAMPLING: cap not applied]`）。

#### 測試

三個新群組排在 `seed` 之後（每個 FIXED_SEED build 裡，原有群組抽的金鑰都不變）：
- `[p4b]`：sampler（η ≤ 32 和 UNIFORM 和 29ddfcf 的取樣器逐位元相同、產生器的狀態也相同；η = 33–1024 的變異數、平均、值域，每個係數剛好用 ⌈η/32⌉ 個 word；η = 0、1025 和 TERNARY 被拒絕；四個新 preset 的 Q 和 gadget）、rule（`gen_sk_key()` 拒絕 (p=2, CBD<64>)、(p=4, CBD<128>)，接受等於 2p² 的三組；`set_acc_noise()` 的拒絕；VAR16 以上的 build：`NativeScheme` 拒絕）、build（VAR16 以上的 build：run_all 的二元 scheme 用 CBD<16>，以及在 build 的雜訊下跑端到端的是哪一個測試）。
- `[p4c]`：delta（10 個精確值、75 組暴力列舉、這個 build 的 δ）、floor（σ_min、`choose_two_key_sigma` 的四種情況、κ = 2 時 σ(1)² − σ(2)² = E_out/(n·W)，NAND 不受 κ 影響）。
- `[lut34]`：p = 8、16 端到端（two keys、key switch 在 2^28 的表中質數、預設 gadget (512, 2, 10)、σ_e = 1）：P0 路徑 RMS ÷ 修正版模型在 0.85–1.15，錯誤輸出用輸出解密的事件判斷（模型的 n·p_dec < 2^-10 時必須是 0，否則落在實測 λ 的 Poisson 99.9% 區間）；原始路徑逐位元相同；鏈上的第二次 bootstrap（只在下一次 bootstrap 的模型 n·p_fail < 2^-10 時）；P2 路徑；以及 FAILURE_PROBABILITY 兩個機率的參考值。為什麼要升高 KS：在 q 時 key switch 的捨入項就比 3/4-bit 的半格大（n=2048 VAR8 的 p = 16 每次 bootstrap 約 600 個錯誤輸出 [Mod]）。

項數（n=2048）：`[p4b]` 在變異數 ≤ 8 的 build 是 12 項（sampler 10、rule 2），VAR16 以上是 15 項（rule 多 `NativeScheme` 一項、build 2 項）；`[p4c]` 5 項；`[lut34]` 每個 p 是 3 或 4 項（鏈上第二次 bootstrap 只在模型允許時），加上機率參考值 1 項。實測 [M]（每個 commit 的匯出，開發 VM，nice 19，沒有 `FIXED_SEED`）：n=2048 VAR8 P2 全部群組 202 項（原有 177 + 25）全部通過（962 秒）；VAR32 P2 213 項（原有 184 + 29；這個 Q 不在 `[kern-*]` 列出的 Q 裡，所以原有的多 7 項）全部通過（980 秒）；VAR64 P2 206 項（177 + 29）全部通過（894 秒），是原有群組第一次在 Q = 203,274,241 上跑完全部；論文參數 P0 只跑 `NTRU_TESTS=p4b,p4c,lut34` 25 項全部通過。`[lut34]` 的模型值和設計的表相同到印出的位數，例如 VAR8 的 p = 8／16：P0 的 n·p_dec 2^-51.3／2^-5.7、P2 2^-22.6／2^1.4（P2 在 p = 16 有 4 個錯誤輸出，實測 λ = 2.22，99.9% 區間 [0, 8]）；VAR64 的 p = 16：2^-31.6／2^-14.9（都要求 0 個）。

TEST 矩陣 [M]（實作的最後一個 commit 的匯出，開發 VM，nice 19，沒有 `FIXED_SEED`；每個 build 都 exit 0）：

| Build | accumulator 的 Q | 群組 | 項數 | 失敗 | 時間 |
| --- | --- | --- | --- | --- | --- |
| n=2048 VAR8 P2 | 25,417,729 | 全部 | 202 | 0 | 453 秒 |
| n=2048 論文參數 P0 | 925,697 | 全部 | 202 | 0 | 495 秒 |
| n=4096 VAR8 P2 | 25,417,729 | `p1,p2,lut,twokey,ksraise,p4b,p4c,lut34` | 79 | 0 | 525 秒 |
| n=8192 VAR8 P2 | 25,417,729 | 同上 | 79 | 0 | 947 秒 |
| n=2048 VAR16 P2 | 52,746,241 | 全部 | 213 | 0 | 672 秒 |
| n=2048 VAR32 P2 | 106,524,673 | 全部 | 213 | 0 | 463 秒 |
| n=2048 VAR64 P2 | 203,274,241 | 全部 | 206 | 0 | 577 秒 |
| n=2048 VAR128 P2 | 403,150,849 | 全部 | 213 | 0 | 661 秒 |
| n=2048 VAR8 P2、two keys、h = 35、ℓ_pos = 8、`TWO_KEY_QSIGMA_BITS=15`、`P_FAIL_CLAIM=-100`、`KS_QBITS=26` | 25,417,729 | 全部（`[twokey]` 在 h = 35、ℓ_pos = 8 下） | 203 | 0 | 528 秒 |
| 第一列加 `THREADS=4`（`OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive`） | 25,417,729 | 全部 | 207 | 0 | 659 秒 |
| VAR64 那一列的 binary，`NTRU_KERNELS=auto`（ifma） | 203,274,241 | 全部 | 206 | 0 | 554 秒 |
| 第一列加 ASan／UBSan | 25,417,729 | `p4b,p4c,lut34` | 25（0 行 sanitizer 報告） | 0 | 312 秒 |

VAR64、VAR128 那兩列是原有的每個群組第一次在 Q = 203,274,241 和 403,150,849 上跑完全部，沒有失敗。另外：`FIXED_SEED=7` 的 TEST 在 29ddfcf 和實作的最後一個 commit 上（論文參數、以及上表的 two-key h = 35 設定）各跑一次，原有群組的每一行（208／209 行）都相同，所以新群組排在 `seed` 之後沒有改變任何原有群組的金鑰。審查修正之後的最後一個 commit 再跑一次同樣的 12 個 build，見下面「量測」最後的驗證一段。

#### 雜訊模型的 Python 對照

`scripts/noise_model.py`、`scripts/README.md` 的「R4-4」一節、`docs/estimator_inputs.md` 第 6、7 節：
- **規則和 4b 的候選。** `Params.check()` 和 C++ 的 `gen_sk_key()` 一樣拒絕 ς² > Var(f_Q) = 2p²（和 `--v` 無關，C++ 的 f′ 固定是三元）。`P4B_CANDIDATES`（ς² = 16／32／64／128，CBD(2ς²)，Q = 52,746,241／106,524,673／203,274,241／403,150,849，寬度 7,7,6,6／7,7,7,6／7,7,7,7／8,7,7,7）和 `include/Param.h` 的 `ACC_PARAM_VAR16`…`VAR128` 相同（`selftest` 會比對）；它和 `P1_CANDIDATES` 分開，所以 `tables` 不變。Q 是從四個 P1 preset 的 DvW 擬合 (ln Q)² = A + B·ln ς²（A = 214.23106、B = 36.76747，四點誤差最大 0.0047 bit [Exact 算術]）外推的 [Inf]，沒有估算（S5）。
- **`accvar`**（新指令）：擬合、每個 ς² 的候選質數（擬合、低 0.5 bit、低 1 bit，另加 108,986,369 和 VAR64 的 203,274,241），以及它們的 kernel 界限 [Exact]：max_terms 1,657／406／104／28（擬合質數）、111（203,274,241），2-bit／3-bit 儲存的 L、不 reduce 的推出 K_0 的 L、U32 NTT；還有 R4-2 b 部分的 `mac_plan` 在 ifma 和 avx512 下的選擇：VAR16 是 IFMA52 CANON（avx512：U32 RAW），VAR32 是 U32 RAW，VAR64 是 U32（第一層和單步 RAW、中間層 TWO_Q），VAR128 是 U32 TWO_Q（avx512：RAW，中間層 CANON，HEXL 的 NTT）。
- **`eval`**：`--acc 16|32|64|128`、`--acc-q S2=Q`（換成 estimator 給的 Q）；ς² > 8 時多印 S5 那一行（4b 候選自己的 (Q, ς²)：「從 DvW 擬合外推，沒有估算」；其他 (Q, ς²) 組合：「沒有任何估算涵蓋」）和雜訊規則那一行，`--json` 多 `acc_rule`。`--kappa K`（對應 `-DLUT_KAPPA`）：`--two-key` 的目標、claim 兩行、two keys 的 p_fail 和 σ_e = 1 那一列都用 K。`--qsigma-bits b`（對應 `-DTWO_KEY_QSIGMA_BITS`）：印 σ_min 那一行；σ_e 低於 σ_min 時報錯，錯誤的順序和 `setup_two_key()` 相同。另外有 `lut --acc`，以及 `twokey --kappa`、`--qsigma-bits`、`--h`、`--lpos`；`search` 仍然只算二元版本，會拒絕 4b 的 ς²。
- **R4-4 審查後的兩個修正**：`--acc-q` 改在其他明確覆寫（包括 `--s2`）之後才套用，所以查的是設定自己的 ς²（以前在 `--s2` 之前查，`ACC_NOISE` 設定變異數的 build 用 README 的對應會被拒絕）；σ_e 低於下限時的錯誤訊息改成建議較大的 `--qsigma-bits`（和 C++ 相同，見 4c）。沒有這兩個情況時輸出不變。
- **和 C++ 的一致性 [Mod]。** 用 `eval`（`--param-h include/Param.h` 加上和 build 相同的旗標；有 `ACC_WIDTHS` 時加 `--aut-widths` 給 preset 的 aut 寬度，有奇數層時加 `--p2-odd-ksaut`）算這一節每個統計執行（Phase A 的 R1a–R1c、R2a–R2c，B64、C2048，尾端的 T1–T3，以及四個資訊性執行）的模型數字，印出的位數全部和 C++ 報表相同。例如 R1a 的 σ 1982.0、σ_e = 1 時 2^-136.57、σ_e 11.00；B64 的 4566.8、2^-112.87、9.40；C2048 的 4312.0、2^-139.75、σ_e 45.25 ≥ σ_min 28.875、δ 0.506；T1／T2／T3 的 p_fail 2^-10.14／2^-13.66／2^-12.26（都是 V5 之前的報表；V5 之後 C++ 和 Python 一起變，例如 R1a 的 2^-136.54、σ_e 10.99，C2048 的 σ_e 45.24 [Mod]，見第 6 節）。三個新 bitid 列的 C++ `BITID`（`model.sigma`、`two_key.sigma_e`、`two_key.log2_pfail_sigma1`，`2048_qsigma_h35` 另有 `two_key.sigma_min`）和 Python 的比對在 `selftest` 的 `R4_4_CPP_CHECKS`：相對誤差 0（逐位元相同；容許 10^-9）。五個新列的 23 個 `BITID` 值和 `eval --json` 也全部逐位元相同 [M]。
- **`estimator-inputs` 第 6、7 節。** 第 6 節是 S5：14 行 DvW（各 ς² 的擬合、低 0.5 bit、低 1 bit 的質數，另加 108,986,369 和 203,274,241），以及每個 preset 的 f′ LWE view（VAR64 另加擬合質數 209,651,713，m = 2N 和 16N）。第 7 節是 h = 35／26／23 的 f_s 在 σ_min = q/2^15（28.88／57.75／176.00）的 DvW 和 Lattice Estimator 輸入，紀錄列帶精確的 δ（9.444／0.506、1.453／0.021、2.071／0.045 [Exact]）。**這些都還沒有跑，這一步沒有任何安全估算。**
- **`selftest`** 多 17 項：擬合、候選、kernel 界限、規則、`P1_CANDIDATES` 不變、Param.h 的四個 preset、`--acc-q` 和 S5 那一行；δ 的 10 個點（和 C++ `[p4c] delta` 用同一組數字）、σ_min、旗標的檢查、κ 的恆等式 σ(1)² − σ(2)² = E_out/(n·W)（`2048_kappa2` 那一列，目標 −58：σ_e 42.59 和 18.97）、design_presets 1.1 的六個參考值、Phase A 的 σ（1982.0、780.2、851.5）；以及三個新 bitid 列的 `R4_4_CPP_CHECKS`（把某個值改動 2·10^-9 時那一項會失敗 [M]）。
- **驗證 [M]。** `tables`、`eval`（含 `--json`）、`pacc`、`search`、`lut`、`twokey` 不加新旗標時，61 個指令的輸出和 29ddfcf 逐 byte 相同；不同的只有 `selftest`（多出的行）、`estimator-inputs`（舊的輸出是新輸出的前綴）和四個 `--help` 頁；審查修正之後在最後的 commit 上再比一次，結果相同。新旗標的錯誤情形（實作者 38 個、驗證時另外 27 個）都印一行錯誤、exit 2。

#### 量測 [M]

VM 上的 FAILURE_PROBABILITY，不是論文數字；這些數字檢查變異數和 2^-10 到 2^-14 的尾端，不是 2^-100。全部是沒有 `FIXED_SEED` 的序列 build（每次重新產生金鑰），nice 19。

**每個執行用哪一份程式。** 先跑的是 29ddfcf（基準）的匯出：這些選項在 R4-4 的程式裡抽一樣的金鑰、算一樣的統計（κ = 1、沒有下限的拒絕、η ≤ 32、沒有錯誤輸出所以沒有讀錯），只有報表的行不同；那些行（R1–R5、下限）從同一設定的 BOOTSTRAP 報表讀。4c 的執行在基準上不加 `-DTWO_KEY_QSIGMA_BITS=15`（下限只會拒絕：45.24 ≥ 28.875 等）。T1、T2 用加入 LUT 鏈兩個事件的 commit，B64、T3、I-B16、I-B32 用加入 4c 的 commit；之後的 commit 對它們的路徑只改報表文字（`FIXED_SEED` 的比對：每一行 `BITID`／雜湊相同）。審查修正之後：升高 KS 的設定（T3、R1a、C2048 的設定，`FIXED_SEED=7`）修正前後的整份輸出逐行相同，所以那些關卡不必重跑；只有在 q 做 key switch 的 T1 的判斷改了，所以 T1 用修正後的程式重跑。

**關卡**（每組 16 組金鑰；判斷：claim gate PASS 且沒有被列出的金鑰組；合併 r 在 [0.85, 1.05]；每組金鑰 r 在 [0.85, 1.15]（升高的 KS）；`[two-key switch]` 和 `[ext KS] pipeline` 在 [0.95, 1.05]；錯誤輸出 0（N·p_fail(模型) < 2^-10）；模型數字和上面的表相同到印出的位數）：

| 執行 | 設定 | 程式 | S | 合併 r（SE） | 每組金鑰的 r | 實測 RMS 的 p_fail | r + 2SE ≤ r_max | two-key | ext KS | 錯誤輸出 | 模型 σ／σ_e = 1 的 p_fail／σ_e [Mod] | 結果 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1a | n=2048 3-bit，宣稱 2^-100 | 29ddfcf | 327,680 | 0.9809（0.0012） | 0.9738–0.9873 | 2^-104.3 | 0.9834 ≤ 1.0168 | 0.998 | 0.998 | 0 | 1982.0／2^-136.57／11.00 | PASS |
| R1b | n=4096 3-bit | 29ddfcf | 393,216 | 0.9833（0.0011） | 0.9758–0.9932 | 2^-103.7 | 0.9855 ≤ 1.0196 | 1.001 | 0.999 | 0 | 3664.1／2^-164.59／18.52 | PASS |
| R1c | n=8192 3-bit | 29ddfcf | 393,216 | 0.9793（0.0011） | 0.9677–0.9894 | 2^-104.0 | 0.9815 ≤ 1.0216 | 1.001 | 0.998 | 0 | 10618.0／2^-184.56／41.83 | PASS |
| R2a | n=2048 4-bit，宣稱 2^-94 | 29ddfcf | 327,680 | 0.9983（0.0012） | 0.9908–1.0069 | 2^-96.1 | 1.0008 ≤ 1.0305 | 1.003 | 0.999 | 0 | 780.2／2^-113.39／4.52 | PASS |
| R2b | n=4096 4-bit | 29ddfcf | 393,216 | 0.9968（0.0011） | 0.9913–1.0054 | 2^-96.3 | 0.9990 ≤ 1.0228 | 1.000 | 1.001 | 0 | 1807.2／2^-117.17／6.68 | PASS |
| R2c | n=8192 4-bit | 29ddfcf | 393,216 | 0.9873（0.0011） | 0.9793–0.9954 | 2^-97.1 | 0.9896 ≤ 1.0242 | 1.001 | 1.000 | 0 | 5348.8／2^-131.81／16.90 | PASS |
| B64（4b） | n=4096 VAR64 3-bit E4 ×5，宣稱 2^-100，KS (64,3,9) 在 2^27 | 加入 4c 的 commit | 393,216 | 0.9747（0.0011） | 0.9670–0.9835 | 2^-106.2 | 0.9769 ≤ 1.0126 | 0.999 | 1.001 | 0（λ_dec 2^-112.4、λ_mis 2^-87.7） | 4566.8／2^-112.87／9.40 | PASS |
| C2048（4c） | n=2048 VAR8 P2 NAND，h = 35、ℓ_pos = 8，宣稱 2^-100，KS 在 2^26 | 29ddfcf | 327,680 | 0.9827（0.0012） | 0.9755–0.9922 | 2^-104.5 | 0.9852 ≤ 1.0142 | 1.001 | 1.001 | 0 | 4312.0／2^-139.75／45.25（≥ σ_min 28.875，δ 0.506） | PASS |

這些執行用的是 V5 之前的 σ_e（最後一步改成 n·W·(σ_e² + 1/12)，見第 6 節）。合併 r 是 0.975–0.998，沒有低於 0.95 的。B64 的報表 R1 是 `Q = 203274241 = 2^27.599 [S5: extrapolated, not estimated]`，R3 是 h = 32、R_pos = 2^9、δ = 0.7245；C2048 的 R3／R5（δ 0.5063、σ_e = 45.25 ≥ σ_min = 28.88）從 bitid 的 `2048_qsigma_h35` 那一列的 BOOTSTRAP 報表讀。

**最後一步在最終程式上重跑這八條（V5 之後）**【實測】：用 `b33e81e` 的匯出（和最終程式只差 `include/Tests.h`，它只編進 TEST build），每條 16 組金鑰、FAIL_TRIALS 160／96／48（n = 2048／4096／8192）、沒有 `FIXED_SEED`、`NTRU_KERNELS=auto`；claim gate 的 SE 用 F4 的 max(SE, 每組金鑰 r 的標準差 ÷ √16)：

| 執行 | S | 合併 r（SE） | 每組金鑰的 r | r + 2·SE_gate ≤ r_max | claim gate | `[blind rotation]` 合併［每組金鑰］ | `[two-key switch]` | `[ext KS]` | 錯誤輸出 | σ_e／σ_e = 1 的 p_fail |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1a（PA3-2048） | 327,680 | 0.9816（0.0012） | 0.972–0.989 | 0.9840 ≤ 1.0168 | PASS | 0.9804 ［0.969–0.988］ | 1.0009 | 0.9994 | 0 | 10.99／2^−136.54 |
| R1b（PA3-4096） | 393,216 | 0.9821（0.0011） | 0.972–0.990 | 0.9845 ≤ 1.0196 | PASS | 0.9801 ［0.971–0.987］ | 1.0008 | 0.9975 | 0 | 18.52／2^−164.56 |
| R1c（PA3-8192） | 393,216 | 0.9787（0.0011） | 0.974–0.990 | 0.9809 ≤ 1.0216 | PASS | 0.9754 ［0.970–0.985］ | 1.0006 | 1.0020 | 0 | 41.83／2^−184.56 |
| R2a（PA4-2048） | 327,680 | 0.9971（0.0012） | 0.985–1.010 | 1.0006 ≤ 1.0305 | PASS | 0.9958 ［0.985–1.008］ | 0.9994 | 0.9983 | 0 | 4.51／2^−113.30 |
| R2b（PA4-4096） | 393,216 | 0.9978（0.0011） | 0.989–1.003 | 1.0001 ≤ 1.0228 | PASS | 0.9974 ［0.989–1.003］ | 1.0000 | 1.0003 | 0 | 6.67／2^−117.12 |
| R2c（PA4-8192） | 393,216 | 0.9844（0.0011） | 0.979–0.991 | 0.9866 ≤ 1.0242 | PASS | 0.9822 ［0.976–0.993］ | 1.0006 | 0.9979 | 0 | 16.89／2^−131.80 |
| B64 | 393,216 | 0.9714（0.0011） | 0.961–0.981 | 0.9746 ≤ 1.0126 | PASS | 0.9703 ［0.960–0.981］ | 1.0021 | 0.9966 | 0 | 9.39／2^−112.85 |
| C2048 | 327,680 | 0.9838（0.0012） | 0.971–0.990 | 0.9864 ≤ 1.0142 | PASS | 0.9812 ［0.968–0.989］ | 1.0028 | 0.9996 | 0 | 45.24／2^−139.75 |

- 全部 PASS：沒有被列出的金鑰組，錯誤輸出 0；`[two-key switch]` 0.9994–1.0028、`[ext KS] pipeline` 0.9966–1.0020。
- 合併 r 和上表最多差 0.0033（B64 0.9747 → 0.9714），在 0.02 以內。
- σ_e 是 V5 之後的值：√(σ_e² + 1/12) 四捨五入後就是上表印的 σ_e（同一個 V 預算）；σ_e = 1 的 p_fail 因為 V_2k 多了 n·W/12 而高一點（例如 R2a 2^-113.39 → 2^-113.30）。
- 報表的模型數字和 `noise_model.py eval --json` 相同（25 條一起比，相對差 ≤ 2.1e-16，見 R4-4 第二部分的重跑）【實測】。

**尾端**（設計 2.8 的 T1–T3：驗證 2^-10 到 2^-14 的高斯尾端，不只是變異數。判斷是上面的 `[LUT] wrong outputs: PASS` 那一行：輸出解密失敗和讀錯的輸入各自落在精確的 Poisson 99% 區間；95% 區間的半寬，也就是精確度，在 T1／T2／T3 是 ±23%／±31%／±26% [Mod，在 r = 0.946／0.97／0.97]）：

| 執行 | 設定 | 程式 | 合併 r（SE） | 每組金鑰的 r | 輸出解密失敗：計數；λ；99%（95%）區間；計數 ÷ λ | 讀錯的輸入：計數；λ；99%（95%）；計數 ÷ λ | 鏈上的試驗 | 結果 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| T1（在 q 的 KS，第一次） | n=2048 VAR8 P2 L5、4-bit、一把金鑰、KS 在 q (4,9,2)，4 組 × 110 次 | 加入 LUT 鏈兩個事件的 commit | 1.0412（0.0016） | 0.9646–1.1803 | 253；每組金鑰的高斯 324；[279, 371]（[289, 360]）；0.781 **FAIL**（合併的高斯 249.4；[210, 291]，事後算的） | 17；12.4；[4, 22]（[6, 20]）；1.371 PASS | 22／110 | 原本的規則 **FAIL**（解密那一行，以及每組金鑰的 band：第 4 組 1.18） |
| T1r（重跑，修正後的規則） | 同上 | 審查修正之後的 commit | 1.0397（0.0015） | 0.9597–1.1720（只供參考） | 257；合併的高斯 243；[204, 285]（[213, 275]）；1.055 PASS（每組金鑰的高斯 297，只供參考） | 16；10.7；[3, 20]（[5, 18]）；1.491 PASS | 17／110 | **PASS** |
| T1r2（再一次，資訊用） | 同上 | 同上 | 1.0473（0.0016） | 0.9505–1.2096（只供參考） | 256；合併的高斯 267；[226, 310]（[235, 299]）；0.960 PASS（每組金鑰的高斯 377，只供參考） | 15；14.3；[6, 25]（[7, 22]）；1.050 PASS | 25／110 | **PASS** |
| T2 | n=4096 VAR8 P2 L5、4-bit、two keys、σ_e = 1、`KS_QBITS=27`，8 × 320 | 加入 LUT 鏈兩個事件的 commit | 0.9937（0.0006） | 0.9833–1.0056 | 73；63.8；[44, 85]（[49, 80]）；1.143 | 29；29.8；[17, 45]（[20, 41]）；0.974 | 227／320 | PASS |
| T3 | n=4096 VAR64 P2、4-bit、two keys、σ_e = 1、`KS_QBITS=27`，8 × 140 | 加入 4c 的 commit | 0.9904（0.0009） | 0.9772–1.0049 | 72；77.1；[55, 101]（[60, 95]）；0.934 | 25；19.5；[9, 32]（[11, 29]）；1.282 | 67／140 | PASS |

- **T1 為什麼失敗、怎麼決定。** 程式照規格算：用 `BITID` 的每組金鑰動差重算是 25.6 + 23.8 + 59.2 + 215.5 = 324.1，和報表相同；第 4 組金鑰（平均 −0.34 σ、σ 是模型的 1.129 倍、r = 1.18）就佔了 216。合併的、沒有讀錯的高斯（平均 117.7、σ 4531.0）是 249.4，實測 253。合併樣本的超額峰度是 0.011（SE 0.010），四組金鑰各自的高斯合起來卻應有 0.090：在 q 時每組金鑰的誤差尾端比高斯輕（偏移隨輸出位置變化的混合）[Inf，和 `[ext KS]` probe 每組金鑰的平均 +0.32／+0.28／−0.09／−0.40 σ 一致]。升高 KS 的 T2、T3 每組金鑰的偏移 ≤ 0.05 σ，兩種算法幾乎相同（63.8／63.5、77.1／76.3）而且都通過。所以審查後決定：在 q 做 key switch 時，解密失敗和合併的高斯比（設計 2.8 原本的規則），每組金鑰的 λ 和 band 只供參考；讀錯仍每組金鑰分開算。這個規則是看到 T1 之後才定的，所以 T1 用修正後的程式、新的金鑰重跑兩次（T1r 是正式的關卡；T1r2 多跑一次看規則在新金鑰上是否穩定），兩次都通過：計數 ÷ 合併的 λ = 1.055、0.960（第一次的 T1 事後算是 1.014），每組金鑰的高斯卻是 0.864、0.678（0.781），而且三次都有一組金鑰的 r 超過 1.15（1.17–1.21）。用 `BITID` 的動差另外重算，兩個 λ 都和報表相同（243.5／297.4、266.6／377.5）[M]。三次的合併超額峰度是 0.011、−0.011、−0.012（SE 0.010）。
- **在 q 時合併的 r 接近 band 的上緣**：三次 T1 是 1.041、1.040、1.047（band [0.85, 1.05]），`[ext KS] pipeline` 合併的 r 是 1.062、1.052、1.054，也就是 q 上的 key switch 比模型的 E_ms + E_ks 多約 11% 的變異數，應該是每把金鑰的偏移（模型沒有這一項）[Inf]。這是 R4-1 以前就有的模型性質，不是這一步改的；4 組金鑰的 T1 偶爾可能因此超過 1.05，判讀時要知道。
- **`[two-key switch]` 在 σ_e = 1 是 1.041**（T2、T3；原有的 R4-1 程式，不是這一步加的）：switching key 的雜訊先抽連續高斯再四捨五入成整數（`gen_two_key_ksk` 的 `llround`），變異數是 σ_e² 加約 1/12；σ_e = 1 時 Var(round(N(0, 1))) = 1.0833、√ = 1.0408 [Exact，四位]，就是量到的 1.041。當時的模型 V_2k = n·W·σ_e² 沒有這一項；σ_e ≥ 3.5 時只差 0.3%（上面的關卡 0.997–1.003），都在 [0.95, 1.05] 之內。R4 最後一步（V5）把它加進模型：V_2k = n·W·(σ_e² + 1/12)，每個 two-key build 的自動 σ_e 和 golden 的 `BITID` 跟著變（見第 6 節）。同一個量到的 RMS 除以新的模型值，σ_e = 1 時是 1.041／1.0408 ≈ 1.000 [M 的算術]；T2、T3 的 1.041 是當時的執行紀錄，照印出的值保留。

**資訊用的執行**（16 組金鑰；每一項都通過）：

| 執行 | 設定 | 程式 | 合併 r（SE） | 每組金鑰的 r | 實測 RMS 的 p_fail | r + 2SE ≤ r_max | two-key | ext KS | 錯誤輸出 | 模型 [Mod] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| I-C4096 | n=4096 VAR8 P2 NAND，h = 26、ℓ_pos = 9，宣稱 2^-100，KS 在 2^27 | 29ddfcf | 0.9815（0.0011） | 0.9725–0.9941 | 2^-104.2 | 0.9837 ≤ 1.0171 | 1.001 | 0.997 | 0 | 7847.4／2^-168.08／75.21（≥ 57.75，δ 1.453） |
| I-C2048-7 | C2048 但 ℓ_pos = 7 | 29ddfcf | 0.9829（0.0012） | 0.9743–0.9901 | 2^-104.4 | 0.9853 ≤ 1.0150 | 0.997 | 0.999 | 0 | 4197.3／2^-147.31／48.25（δ 9.444） |
| I-B16 | n=2048 VAR16 P2 L7 4-bit，宣稱 2^-94，KS (32,4,6) 在 2^26 | 加入 4c 的 commit | 0.9974（0.0012） | 0.9886–1.0054 | 2^-96.2 | 0.9999 ≤ 1.0327 | 1.001 | 0.999 | 0 | 753.0／2^-116.67／4.84 |
| I-B32 | n=2048 VAR32 P2 L6 4-bit，同上 | 加入 4c 的 commit | 0.9958（0.0012） | 0.9874–1.0094 | 2^-96.3 | 0.9982 ≤ 1.0259 | 1.001 | 1.000 | 0 | 847.3／2^-105.62／3.54 |

這些執行用的是 V5 之前的 σ_e（最後一步改成 n·W·(σ_e² + 1/12)，見第 6 節）。

**審查修正之後的驗證 [M]**（「Document the R4-4 measurements, review fixes and Python model」那個 commit 的 `git archive` 匯出，開發 VM，nice 19；R4-4 自己在它之後只有一個只改文件的 commit：這一段、第 3 節 P1 的一句說明和兩個數字的標記，沒有改到任何會編譯或執行的檔案；接到 R4-2 b 部分之後的改動和驗證見最後一項）：
- **bitid：** `scripts/bitid.sh check S3a_6acfae1.txt --full`：S3a golden 的 51 組都是 0 changed／0 missing／0 added（3,684 行相同），R4-4 的 10 組是 NO-GOLDEN、BUILD ok、EXIT 0（921 行）；這份紀錄就是 S5a 的 golden 檔。整份紀錄（61 組、4,605 行）和實作的最後一個 commit 的紀錄逐行相同，所以審查修正沒有改到任何 `BITID`／雜湊行。
- **TEST 矩陣**（上面「測試」那 12 個 build，同樣的選項，沒有 `FIXED_SEED`）：每個 build 都 exit 0、0 失敗，項數和實作的最後一個 commit 相同：n=2048 VAR8 P2 202（434 秒）、論文參數 P0 202（460 秒）、n=4096 79（473 秒）、n=8192 79（847 秒）、VAR16 213（420 秒）、VAR32 213（420 秒）、VAR64 206（398 秒）、VAR128 213（434 秒）、two-key h = 35 203（373 秒）、`THREADS=4` 207（537 秒）、VAR64 的 binary 用 `NTRU_KERNELS=auto` 206（404 秒）、ASan／UBSan 的 `p4b,p4c,lut34` 25（216 秒，0 行 sanitizer 報告）。
- **cmake 的情況：** 96 個全部符合，包括 non-sticky：規格 8.6 的、驗證時另加的，以及審查修正加的 15 個（`LUT_KAPPA`／`TWO_KEY_SIGMA` 小數點前 6 位可以，7 位、2^64、10^20 拒絕；native 參數組的 `CBD17`、`UNIFORM5` 和 FAILURE_PROBABILITY 的 `CBD64` 用 native 的訊息拒絕，`UNIFORM4` 可以；amortized 參數組的 `CBD17` 仍寫「needs MSG_BITS >= 2」）。
- **執行時的情況：** 22 個全部符合：規格 8.6 的四個（`TWO_KEY_SIGMA=20` 低於下限 28.88；n=8192、h = 23 的 σ_auto 155.66 低於 176.00，訊息建議較大的 `TWO_KEY_QSIGMA_BITS`；同一設定沒有下限時可以跑；宣稱 2^-200 時寫「the floor ... is not the cause」）；σ_e 剛好等於下限（28.875030517578125）可以、28.875 拒絕；C2048 的設定 b = 14 拒絕（σ_min 57.75）、b = 16 可以（14.44），n=8192 的 b = 16 可以（88.00），也就是建議的方向是對的；`LUT_KAPPA=1.5`、NAND 的 κ；C4096、C2048-7 的報表行；以及 S5 標記的九種組合：VAR32、VAR64、VAR64 配 `CBD128`（preset 自己的變異數）和 VAR128 是 `[S5: extrapolated, not estimated`，VAR8 配 `CBD64`、VAR64 配 `CBD100`、VAR64 配 `ACC_Q`、VAR16 配 `CBD64`、VAR128 配 `CBD32` 是 `[S5: not estimated`，VAR128 的 preset Q 都另帶實驗性的說明。
- **Python：** 61 個指令和 29ddfcf 比，只有允許的差別（`selftest` 多 17 行、沒有刪除；`estimator-inputs` 舊的輸出是新輸出的前綴；四個 `--help` 頁），回傳碼全部相同（57 個 0、1 個 1、3 個 2）；`selftest` 0 失敗（包括 `R4_4_CPP_CHECKS` 的三列）；`tables` exit 0；`docs/estimator_inputs.md` 等於兩行開頭的註解加上 `estimator-inputs` 的輸出；新旗標的 27 個錯誤情形都 exit 2、一行訊息；`--s2 32 --acc-q 32=106524673` 和 `--Q 106524673` 的 `--json` 除了名稱都相同；沒有 `__pycache__`。
- **統計：** 審查修正只改了在 q 做 key switch 時 LUT 尾端和每組金鑰 band 的判斷，所以只重跑 T1（上面的 T1r、T1r2，用的是修正 C++ 的最後一個 commit 的匯出，之後 R4-4 的 C++ 只在接到 R4-2 b 部分之後改了 TEST 的 `test_kern_boot`，見最後一項）。升高 KS 的關卡用 `FIXED_SEED=7` 比對修正前後的整份輸出：T3、C2048、R1a 的設定逐行相同，所以那些關卡不必重跑；在 q 的 NAND 只多 band 那一行的「只供參考」。
- **接到 R4-2 b 部分之後 [M]：** R4-4 的 commit 重新接在 R4-2 b 部分的最後一個 commit（0ac7bfe）之後（rebase），沒有衝突。之後只有一個 commit 改到會編譯的檔案：`test_kern_boot`（`[kern-boot]`）兩次直接呼叫 `gen_amortized_keys`，在 VAR16 以上的 TEST build 裡 2p² 的規則會拒絕它原本的金鑰，`run_all` 停在那裡、之後的群組都不跑，所以兩次之前都先呼叫 `fit_test_noise`（`keygen_amortized` 也是這樣做）；同一個 commit 在 `scripts/README.md` 的 `NTRU_TESTS` 清單加上 `p4b`、`p4c`、`lut34`。其他 commit 只改文件。用那個 commit 的 `git archive` 匯出驗證（開發 VM，nice 19，沒有計時）：
  - **bitid：** `scripts/bitid.sh check S3b_b5047b3.txt --full`：S3b golden 的 51 組都是 0 changed／0 missing／0 added（3,684 行相同），R4-4 的 10 組 NO-GOLDEN、BUILD ok、EXIT 0，921 行和 S5a 的 golden 逐行相同；這份紀錄就是之後的步驟要比的 golden（`S5a_merged_<commit>.txt`）。五個 R4-4 列在 `NTRU_KERNELS=auto`（ifma）和 `avx512` 下都和它逐行相同（VAR64、VAR128 的 4／8 個 word 的 CBD 金鑰走 U32 的 block）；`--quick` 在預設 build 和 `NTRU_KERNELS=auto` 下各 10 組 PASS（771 行相同）。
  - **TEST**（全部群組，沒有 `FIXED_SEED`）：n=2048 P2 的 VAR16／VAR32／VAR64／VAR128 在 `NTRU_KERNELS=hexl` 和 `auto` 下（VAR128 另加 `avx512`）都 0 失敗，233／233／226／233 項，比上面的矩陣多 `[kern-layer]` 15 項和 `[kern-boot]` 5 項；n=2048 VAR8 P2 222 項，`THREADS=4` 227 項；VAR128 加 ASan／UBSan、`NTRU_TESTS=kern-mac,kern-layer,kern-boot,p4b,p4c,lut34` 80 項（0 行 sanitizer 報告）；n=4096 VAR8 P2 的 `p1,p2,lut,twokey,ksraise,p4b,p4c,lut34` 在 `auto` 下 79 項。
  - **kernel 的 plan 和大小：** n=2048 P2 的 BOOTSTRAP 報表（VAR16、VAR32 用 `MSG_BITS=2`，VAR64、VAR128 用 3），`kernels:` 行每種層型的 block 組和 digit 列的模式都和上面 `accvar` 的 MAC plan 相同（`auto` 和 `avx512`；VAR32 以上沒有一種層型用 IFMA52 的 block，VAR128 在 avx512 下是 HEXL 的 NTT）；P2 BSK 存成 u32 panel 是 19.41 MiB（8-byte 的 word 是 38.81 MiB），VAR8 和 VAR16–VAR128 都一樣，和 `eval --kernels panel32`、`measure_amortized` 相同。
  - **Python：** 61 個指令和 0ac7bfe 比，只有允許的差別（`selftest` 多 17 行、沒有刪除；`estimator-inputs` 舊的輸出是新輸出的前綴；四個 `--help` 頁），回傳碼全部相同（57 個 0、1 個 1、3 個 2）；`selftest` 0 失敗（111 項：0ac7bfe 的 94 項加 R4-4 的 17 項）。

#### 安全度的關卡

這一步沒有任何安全估算。用到這一節任何東西之前，使用者要用原版 DvW estimator 和 Lattice Estimator 跑：
- **S5**：每個 VAR16–VAR128 的 Q，DvW（N = 1024、β ≥ 335）和 f′ 的 LWE 看法（Lattice Estimator，m = 2048 和 16384），`docs/estimator_inputs.md` 第 6 節。決定規則（plan C1）：每個 ς² 取 ≤ 2^27.6、β ≥ 335 且 λ ≥ 128 的最大候選當 preset 的 Q，之後重新推導 Phase B（第二部分）。
- **f_s 在 σ_min**：h = 35／26／23 的稀疏金鑰、σ_e = q/2^15（`docs/estimator_inputs.md` 第 7 節），紀錄 λ0 − δ ≥ 128。
- 原有的 f_s 在 σ_e = 1（第 3 節 R4-1）仍然適用於 Phase A 的 preset（它們用論文的 h）。

#### 和設計不同的地方

1. 設計的 `TWO_KEY_TARGET=t` 在這個 repository 是 `P_FAIL_CLAIM=c`（目標 c − 2）；設計的 −102／−96 就是 −100／−94。
2. VAR64 用 203,274,241（plan C1），不是設計的擬合質數 209,651,713；n=2048 3-bit 的「1+4b」列因此從 2^-104.3 變成 2^-99.10（V5 之前 2^-99.11），達不到 2^-100（上面的註記）。
3. VAR128 不在 plan C1 的決定規則之內，只是實驗性的佔位值（規則的候選是 201,564,161）。
4. 既有 preset 的 LWE 看法放在 `estimator-inputs` 的第 6 節，不是第 1 節（第 1–5 節的輸出逐字不變）。
5. `search` 只模擬二元的 scheme，所以不收 4b 的候選（明確給 `--acc 16..128` 時拒絕並寫出上限）。
6. κ 不是 `Params` 的欄位，是讀取電路的性質，當參數傳（加欄位會改變每個 `eval --json` 的輸出）。
7. p = 8／16 的端到端測試用升高的 KS、輸出解密的事件和 99.9% 的區間（設計寫 95%；測試的誤報率要遠低於 5%）。
8. 尾端的執行用兩個事件、99% 的區間判斷，並寫出精確度（T1 ±23%、T2 ±31%、T3 ±26%），不是設計 2.8 的「約 ±20%」（那是假設 100 個同一事件的失敗）。
9. 設計 2.6 的 E1 讀法：12 個是輸出解密失敗，對這個事件預期 7.9 個，不是 11.4 個。
10. δ 的容許誤差：測試要求和精確值差 ≤ 10^-9·max(1, δ)（設計寫相對 10^-6）。
11. 推出 K_0 的精確上限用 3LQ² + 3L(Q−1)² + Q < 2^62（S3a），比設計的 6L(Q−1)² + Q 嚴。
12. 審查後：在 q 做 key switch 時，LUT 鏈的輸出解密失敗和**合併的**高斯比，每組金鑰的 λ_dec 和每組金鑰的 band 只供參考（規格原本在兩種模式都用每組金鑰的高斯和 [0.80, 1.15]；T1 因此失敗，見「量測」）。升高 KS 時照舊。
13. 審查後：`[S5: extrapolated, not estimated]` 只給 preset 自己的 (Q, 變異數)（規格的條件只寫「沒有 `ACC_Q`」）。剩下一個人為的差別：(Q, ς²) 剛好等於某個 4b 候選、但 Q 是用 `ACC_Q` 給的時，C++ 寫 `[S5: not estimated]`（保守），`eval` 寫「從擬合外推」。
14. 審查後：σ_e 下限的錯誤訊息建議較大的 `TWO_KEY_QSIGMA_BITS`（規格 3.5.2 寫「較小的」，方向相反）。

### R4-4 3/4-bit LUT、依訊息寬度調整 accumulator 雜訊、two-key 配較小的 h（第二部分：需要 Stack A 的部分）（`scripts/noise_model.py`、`include/Tests.h`、`scripts/bitid.sh`）

使用者的第 4 項：「之後依序是：3/4-bit LUT、依訊息寬度調整 accumulator 雜訊、two-key 配較小的 h（GP25 的技術）」。第一部分（上一節）做了不需要 schedule 的部分；這一節是需要第 3 項（Stack A，第 3 節 R4-3）的部分：
- **`lutpresets`**（`scripts/noise_model.py`）：設計 2.3 的 preset 搜尋，是 R4-3 搜尋引擎（`schedule`）的薄包裝，印出設計 2.3 的表和設計 2.5 的指令。
- **Phase B 的 preset**（第 1 + 3 + 4b 項）：九個寫在文件裡的指令，和每個指令 16 組金鑰的關卡；關卡也讀第 3 項在 ς² = 64 的 `[blind rotation]` probe（設計 3.8 最後一行）。
- **重新推導（plan C20）**：Phase B 是 `lutpresets --acc-q` 的輸出，不是常數；estimator 定下 Q 之後重跑。
- **4c 配 Stack A（「1+3」）**：設計 4.3 需要第 3 項的列（用 k_0 = 2 重新搜尋）、`twokey --schedule`，兩個必要、四個資訊用的關卡。
- 其餘的 `--schedule` 選項：R4-3 的 `eval --schedule`、`lut --schedule` 和第一部分的 `--acc`、`--acc-q`、`--kappa`、`--qsigma-bits` 一起用；`schedule --acc-q`、`--qsigma-bits`；`schedule` 列的 cmake 指令印出 `ACC_PARAM=VAR16..VAR128`、`LUT_KAPPA`、`TWO_KEY_QSIGMA_BITS`。
- 測試 `[lutsched]` 和 `scripts/bitid.sh` full 矩陣的三組。

`LUT_PRESET`（CMake 的別名，plan W7）不做（見「和設計不同的地方」）。這一部分的計時在 R4 最後一步量了（見本節最後的「VM 計時」）。

**沒有新選項時輸出逐位元相同。** 這一部分沒有新的 C++ 選項，也沒有改任何會編譯進 `ntru_bench` 的檔案：`include/Tests.h` 只在 TEST build 編譯，`scripts/bitid.sh` 是 script，Phase B 和 4c 的指令只用已有的選項。所以每個 BOOTSTRAP、FAILURE_PROBABILITY、REJECT_SAMPLING build 的金鑰、密文、報表和每一行 `BITID`／`CIPHERTEXT_HASH`／`FAILURE_HASH` 都和合併後的 golden（`S45_18670d0.txt`，R4-3 a 部分和 R4-4 第一部分合併之後記的）相同。證據 [M]（那個 commit 的 `git archive` 匯出）：加了 bitid 三組的那個 commit 跑 `scripts/bitid.sh check S45_18670d0.txt --quick`，12 對都是 0 changed／0 missing／0 added（1,099 行相同）；`git diff --stat` 從合併後的基準到這一部分的最後一個 commit，`CMakeLists.txt`、`main.cpp`、`src/`、`include/` 裡只有 `include/Tests.h` 變了。TEST build 多一個群組 `[lutsched]`，排在每個原有群組之後（它的金鑰最後才抽）；`[lut34]` 判斷錯誤輸出的規則原封不動搬成一個函式（`lut_wrong_rule`），`FIXED_SEED=7` 的 TEST build 裡 `[lut34]` 印的行和基準逐行相同（n=2048 VAR8 P2，`[lut34]` 那一段的 20 行）。Python：沒有新旗標時原有指令的輸出逐 byte 相同，例外見下面 Python 的一段。

#### `lutpresets` 和 Python 的其餘部分


`python3 scripts/noise_model.py lutpresets` 是 R4-3 的 schedule 搜尋（`search_schedules`，`schedule` 指令用的同一個引擎）外面一層薄薄的包裝（design_presets 2.3、2.7，plan 3.10）：對每個 n 和每一格（訊息位元 : 宣稱，`--cells`，預設是 design_presets 2.5 的 3:-100、4:-94、4:-100），依序列出每個項目組合最便宜的設定：
- `today`：VAR8、一把鑰匙、KS 在 q、均一的精確排法（L = 3..8），不限 KSK；n=2048 的 3／4-bit 和每個 4-bit 格子都 unreachable，n=4096／8192 3-bit 要 288 MiB 的 KSK（×1.355／×1.206）[Mod，8f34872 的 preset]。
- `1` = **Phase A**：VAR8、均一排法、兩把鑰匙在 σ_e = 1 可行、KS 在 Q′（`KS_QBITS` 26／27／27）。
- `1+3` = plan 7.2 的 fallback（VAR8 加 schedule）。
- `1+4b`、`1+3+4b` = **Phase B**：每個 ς² ∈ {8, 16, 32, 64}（`--s2`；design_presets 2.3 的 {8, …, 2p²}，不含實驗性的 128）且 ς² ≤ 2p² 各搜一次，取最便宜的，0.5 % 以內取最小的 ς²、再取 KS 位數最少的；ς² = 8 也是候選，所以沒有好處的 4b 就是沒有 4b 的那一列（n=2048 3-bit 的 1+4b 印成「= 1: 4b gives no gain」：VAR16 的 E5 ×4 和 VAR8 的一樣貴）。
- `--items` 加 `4c` 時每個組合再加 `+4c`（h = 35／26／23、σ_e 的下限 σ_min = q/2^15 當可行點）。
規則：目標 = 宣稱 − 2（`P_FAIL_CLAIM`，`--margin`）；σ_e 上限是目標下最大的 σ_e；一次只用一組單位成本（S4 spec §3.K），預設 `hexl-vm`，因為預設的 back end 是 `KERNELS=HEXL`（S4 U2）；`--blocks current` 下 `kernels-vm` 的 K = 8 和近似層走參照的 MAC，winner 都是均一或精確 K = 4 的排法（例如 n=2048 3-bit `2/E4,2/A4,2/A4,2/E4` ×0.940 [Mod，8f34872 的 preset]），所以文件的 Phase B 行用 `hexl-vm` 排，`kernels-vm --blocks all` 的比值另外列（用 K = 4 的係數算 K = 8 的層，S4b 之後重算）。欄位：schedule、ς² (Q)、KS gadget、σ_e = 1 的 log2 p_fail、σ_e 上限、µs、相對 2-bit 對等設定和 NAND（P2 VAR8 L4）的比值、BSK（panel）、KSK、金鑰合計（F → f_s 的切換金鑰不算）；最後印 Phase A、Phase B 的 cmake 行（`--cmake` 每一列都印），`--json` 輸出全部欄位。預設的一次大約 1.5 秒 [M]（81 次搜尋）。cmake 行（`cmake_args`）現在會印 `-DACC_PARAM=VAR16`…`VAR128`（Q 不是候選的時加 `-DACC_Q`）、CMake 的雜訊名稱（`CBD<η>` η ≤ 1024、`UNIFORM<B>`）、`-DLUT_KAPPA`、`-DTWO_KEY_QSIGMA_BITS`；以前 VAR64 的列印的是 CMake 不能用的 `-DACC_NOISE=?(s2=64: no CMake noise)`。

其餘 Python 的部分：`twokey --schedule S`／`--acc-drop-bits W`（design_presets 4.2）用 schedule 的每層模型算 P2 列的 σ_e（例子見「4c 配 Stack A」）；`schedule --acc-q`、`--qsigma-bits` 讓搜尋用 4b 的 Q 和 4c 的 σ_e 下限；R11：`_sigma_e_max` 對有尾層的均一兩把鑰匙列改成和 C++ 一樣算尾層的 ksk_aut（`odd_ksaut`），例如 n=8192 4-bit 2^-94 （E7 ×5 + 1/E7）的 σ_e 上限從 17.37 變成 16.90，等於 S5a R2c 報表的 C++ 模型 [Mod；M-prev]（V5 之後是 16.89）。只用第 1 項加 4c（`1+4c`）時 n=8192 相對論文的 h 是 ×1.069，沒有好處：n=8192 的 4c 只有配 Stack A 才划算 [Mod，8f34872 的 preset]。

`selftest` 多了 `selftest_r4_4b`（spec S5b 5.5 的 11 項；第 11 項把 bitid 三組新列 `2048_lut3_B`、`2048_lut4_B`、`8192_4c_13` 的 C++ `BITID`（σ、σ_e、σ_e = 1 的 log2 p_fail、E_layers、E_dropped）和同樣旗標的 `eval` 比，相對差 < 10^-9，三列都完全相同），整個 selftest 147 項、0 失敗 [M]。逐 byte 相同 [M]：S5a 和 S4a 的 harness 加上新的指令，18670d0 和這一部分的輸出共 510 個檔案只有 5 個不同，都是預期的（selftest 多的行、`--help` 的新子指令和選項、兩個 winner 的 cmake 行多了 `-DLUT_KAPPA=2`）；`tables` 結束碼 0，`estimator-inputs` 逐 byte 相同。

#### Phase B 的 preset（寫在文件裡的指令，不是新的選項值）

Phase B 是第 1 + 3 + 4b 項一起用：VAR64（ς² = 64，Q = 203,274,241，CBD 128 的金鑰；第一部分的 4b）、Stack A 的 schedule（K = 8 的 3-bit 中間層、近似的 `A<L>` gadget；第 3 節 R4-3）、two keys（σ_e = 1 時可行）、KS 在 Q′（R4-1）。下表是 `lutpresets` 在 VAR64 = 203,274,241 的 Phase B 列（`1+3+4b`，用 `hexl-vm` 排序）。用凍結的設計期成本（`SELFTEST_DESIGN_COSTS`），同一個搜尋重現 plan 7.2–7.3 的九格：schedule、KS gadget 和比值都相同，σ_e = 1 的 p_fail 和 σ_e 上限在 V5 之後只在小數第二位不同（下表是 V5 之後的值，例如 n=2048 3-bit 的 σ_e 上限 5.00 → 4.99 [Mod]；selftest 檢查）。

| 格 | schedule | KS (B, l, drop) 在 Q′ | σ_e = 1 的 log2 p_fail [Mod] | σ_e 上限 [Mod] | 對 2-bit 對等列：設計成本／`hexl-vm`／`kernels-vm --blocks all` [Mod] | 對 NAND（`hexl-vm`）[Mod] | EncV／列 [Exact] | BSK（panel）／KSK MiB [Exact] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| n=2048 3-bit 2^-100 | `2/A5,3/A4,3/A4` | (64, 3, 8) | −107.38 | 4.99 | ×0.717／0.724／0.728 | ×0.875 | 36／114 | 40.97（20.48）／24 |
| n=2048 4-bit 2^-94 | `2/E5,3/A6,3/A6` | (32, 4, 6) | −99.12 | 2.24 | ×0.979／0.974／0.944 | ×1.177 | 36／180 | 64.69（32.34）／32 |
| n=2048 4-bit 2^-100 | `2/A6,3/A6,3/A6` | (32, 4, 6) | −111.51 | 3.34 | ×1.007／1.002／0.979 | ×1.210 | 36／180 | 64.69（32.34）／32 |
| n=4096 3-bit 2^-100 | `2/A4,3/A4,3/A4,2/A4` | (64, 3, 9) | −112.85 | 9.39 | ×0.690／0.698／0.718 | ×0.841 | 43／129 | 32.25（16.12）／48 |
| n=4096 4-bit 2^-94 | `2/A6,3/A5,3/A5,2/A6` | (32, 4, 7) | −97.20 | 2.00 | ×0.932／0.931／0.925（`kernels-vm` 選的另一列，見下） | ×1.121 | 43／185 | 46.25／64 |
| n=4096 4-bit 2^-100 | `2/A5,3/A5,3/A6,2/A6` | (32, 4, 7) | −103.17 | 1.89 | ×0.945／0.943／0.947（`kernels-vm` 選的另一列，見下） | ×1.136 | 43／194 | 48.50／64 |
| n=8192 3-bit 2^-100 | `2/A4,3/A4,3/A4,3/A4` | (64, 3, 9) | −119.50 | 24.05 | ×0.761／0.762／0.733 | ×0.764 | 51／153 | 31.08（15.54）／96 |
| n=8192 4-bit 2^-94 | `2/A6,3/A5,3/A5,3/A5` | (32, 4, 7) | −96.56 | 2.66 | ×0.986／0.976／0.921 | ×0.979 | 51／210 | 42.66（21.33）／128 |
| n=8192 4-bit 2^-100 | `2/E5,3/A5,3/A5,3/A6` | (32, 4, 7) | −104.44 | 4.91 | ×1.013／1.001／0.934 | ×1.005 | 51／225 | 45.70（22.85）／128 |

- 比值是每個 message 的模型時間對同一個 n 的 2-bit 對等列（和 NAND：VAR8 L4、preset 的 KS 在 q）的比；`hexl-vm`、`kernels-vm` 的比值標 [Mod，8f34872 的 preset]，會跟著單位成本變。`kernels-vm --blocks all` 那一欄把 K = 8 的層用 K = 4 的係數算（b 部分的 K = 8 成本還沒出來），BSK 的 panel 是那時的大小；σ_e 是 2^-(|宣稱| + 2) 之內最大的值。
- **n=2048 3-bit 的例子**：第一層 `2/A5`（Q = 203,274,241 的 28 bit 平衡成 6,6,6,5,5，捨去最低的 6 bit，留 6,6,5,5 四列），兩個 3-bit 中間層 `3/A4`（捨 7｜7,7,7，三列），2 + 3 + 3 = 8 = ℓ_pos + 1，沒有尾層；每個金鑰係數 36 個 EncV、114 列 [Exact]；KS 在 Q′ = 2^26 的表中質數、gadget (64, 3, 8)；σ_e = 5.00（2^-102 之內最大），σ_e = 1 時 p_fail 2^-107.40 [Mod]；`hexl-vm` 下是 2-bit 對等列的 ×0.724 [Mod，8f34872 的 preset]。
- **VAR64 的 Q 和 Q′ 都是佔位的值**（instance S5 和 S4，見「安全度」）。
- `kernels-vm` 只在 n=4096 4-bit 選別的列：2^-94 是 `2/E5,3/A5,3/A6,2/E5`（σ_e = 1 時 2^-99.00、σ_e 2.89、×0.925），2^-100 是 `2/A6,3/A5,3/A6,2/A5`（×0.947）[Mod]。n=4096 4-bit 2^-94 在 `hexl-vm` 的次佳就是 `2/E5,3/A5,3/A6,2/E5`（×1.0034）：在模型的精確度（±3 個百分點）之內兩者一樣。另外三格的次佳只差 1.3–1.6 %（n=8192 4-bit 2^-94 `2/A5,3/A5,3/A5,3/A6` ×1.0130、n=4096 4-bit 2^-100 `2/A5,3/A6,3/A6,2/A5` ×1.0133、n=2048 4-bit 2^-100 `2/E6,3/A6,3/A6` ×1.0156），3-bit 的次佳差 2–5 % [Mod，8f34872 的 preset]。所以單位成本一更新（b 部分的計時、最後一步）就可能換掉某個指令：每次更新後重跑預設的 `lutpresets`，把九個指令和上表比，變了的指令重跑關卡。
- `kernels-vm --blocks current`（a 部分的程式：K = 8 和近似層走參照的乘加）下勝出的是均勻或 K = 4 的排法，例如 n=2048 3-bit 的 `2/E4,2/A4,2/A4,2/E4`（×0.940）[Mod]：b 部分之前 Phase B 的指令只在 `hexl` 上快，所以文件列 `hexl-vm` 的選擇；R4 最後一步加上了 `-DKERNELS=AUTO`，和 Stack A 的指令一樣。
- 關卡現在就在佔位的 Q 上跑（下面「量測」）：它們驗證的是 estimator 改變不了的東西：ς² = 64 的 digit 模型、VAR64（Q ≥ 2^26）下 K = 8 的近似層，以及要 VAR64 才有的 `[blind rotation]` 檢查（設計 3.8）。estimator 定下 Q 之後，變了的指令在新的 Q 上重跑關卡（下面「重新推導」）。

```bash
# Phase B，3-bit，宣稱 2^-100；n = 2048 / 4096 / 8192（VAR64 的 Q 和 Q′ 是佔位的值）
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 \
      -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 \
      -DKS_QBITS=27 -DKS_BQ=64 -DKS_DROP=9 -DP2_SCHEDULE=2/A4,3/A4,3/A4,2/A4 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 \
      -DKS_QBITS=27 -DKS_BQ=64 -DKS_DROP=9 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
# 4-bit，宣稱 2^-94
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 \
      -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DP2_SCHEDULE=2/E5,3/A6,3/A6 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 \
      -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/A6,3/A5,3/A5,2/A6 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 \
      -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/A6,3/A5,3/A5,3/A5 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
# 4-bit，宣稱 2^-100
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 \
      -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DP2_SCHEDULE=2/A6,3/A6,3/A6 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 \
      -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/A5,3/A5,3/A6,2/A6 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 \
      -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/E5,3/A5,3/A5,3/A6 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
```

驗證時把 `-DSELECTED_FUNC=BOOTSTRAP` 換成 `-DSELECTED_FUNC=FAILURE_PROBABILITY -DFAIL_KEYS=16 -DFAIL_TRIALS=160`（n=4096 用 96，n=8192 用 48）。

這些指令加了 `-DKERNELS=AUTO`（R4 最後一步）：有 AVX-512 的 CPU 上用 IFMA／AVX512 的 kernel，輸出和預設的 `HEXL` 逐位元相同；沒有 AVX-512 的 CPU 上 `AUTO` 選 `SCALAR`，比 `HEXL` 慢，這時去掉這個選項（見第 2 節的 `KERNELS`）。

#### 重新推導（plan C20）

Phase B 是輸出，不是常數：搜尋讀的是 (Q, ς²)、寬度和 KS 的 Q′，VAR64 的 Q 一變，最便宜的 schedule 就可能變。示範 [Mod，凍結的設計期成本]：在設計的擬合質數 209,651,713 上（`lutpresets --acc-q 64=209651713`），搜尋給出設計 2.5 的九格（p_fail 和 σ_e 到設計的位數；中間層用搜尋引擎的順序），在 203,274,241 上給出 plan 7.2–7.3 的九格（上表）。兩者有四個指令不同：4-bit 的 n=2048 2^-94、n=4096 的兩格和 n=8192 2^-100。

| 格（Q = 209,651,713） | schedule | KS | σ_e = 1 的 log2 p_fail | σ_e 上限 | 對 2-bit 對等列（設計成本） |
| --- | --- | --- | --- | --- | --- |
| n=2048 3-bit 2^-100 | `2/A5,3/A4,3/A4` | (64, 3, 8) | −112.66 | 6.78 | ×0.717 |
| n=2048 4-bit 2^-94 | `2/A5,3/A6,3/A6` | (32, 4, 6) | −96.79 | 1.43 | ×0.962 |
| n=2048 4-bit 2^-100 | `2/A6,3/A6,3/A6` | (32, 4, 6) | −113.89 | 3.66 | ×1.007 |
| n=4096 3-bit 2^-100 | `2/A4,3/A4,3/A4,2/A4` | (64, 3, 9) | −118.79 | 11.36 | ×0.690 |
| n=4096 4-bit 2^-94 | `2/E5,3/A5,3/A6,2/A5` | (32, 4, 7) | −99.08 | 2.92 | ×0.922 |
| n=4096 4-bit 2^-100 | `2/E5,3/A5,3/A6,2/E5` | (32, 4, 7) | −102.59 | 1.52 | ×0.935 |
| n=8192 3-bit 2^-100 | `2/A4,3/A4,3/A4,3/A4` | (64, 3, 9) | −125.73 | 27.29 | ×0.761 |
| n=8192 4-bit 2^-94 | `2/A6,3/A5,3/A5,3/A5` | (32, 4, 7) | −100.43 | 6.89 | ×0.986 |
| n=8192 4-bit 2^-100 | `2/A5,3/A5,3/A5,3/A6` | (32, 4, 7) | −105.24 | 5.61 | ×0.999 |

估算回來之後的步驟：
1. 使用者跑 `docs/estimator_inputs.md` 第 5、6 節的 DvW estimator 和 Lattice Estimator；每個 ς² 取 ≤ 2^27.6、β ≥ 335 且 λ ≥ 128 的最大候選（plan C1、8.1 第 3 點）。
2. `python3 scripts/noise_model.py lutpresets --acc-q 64=<Q64>`（有 VAR32、VAR16 的結果時加 `--acc-q 32=<Q32> --acc-q 16=<Q16>`；S4 的估算改了 Q′ 時加 `--qbits b,b,b`）印出新的 Phase B 指令。VAR64 在低 1 bit 的候選也不通過時用 `--s2 16,32`（plan 7.5 的退路）。
3. 之後的一步（不是這一步）：`include/Param.h` 的 VAR16–VAR64 的 Q、`P4B_CANDIDATES` 和它們的 selftest；每個變了的指令重跑下面的關卡；計時。單位成本更新之後也照這樣重跑、比對（上面的次佳列）。
4. 在那之前，文件裡的指令就是上一小節的九行，Q 和 Q′ 標成佔位的值。

#### 4c 配 Stack A（「1+3」，設計 4.3）

第一部分的 4c 只用第 1 項（NAND、較小的 h、`TWO_KEY_QSIGMA_BITS=15`）；n=8192 那時 σ_auto = 155.66 < σ_min = 176.00，程式拒絕 [Mod]。加上第 3 項的 schedule，blind rotation 的雜訊變小，σ_e 有了空間。下表是**候選，等 f_s 在 σ_min 的估算** [Mod，凍結的設計期成本；schedule 和 `hexl-vm` 選的相同]：

| 列 | schedule | KS (B, l, drop) | σ_e = σ_min 時的 log2 p_fail（只有模型） | σ_e 上限（q/σ_e） | 對 NAND（2-bit：對 2-bit 對等列） | 對論文 h 的同一組項目 | δ（bit）[Exact] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| n=2048 h=35 ℓ_pos=7 NAND 2^-100 | `2/A4,3/A4,3/A4` | (256, 2, 10) | −171.42 | 62.36（2^13.89） | ×0.630 | ×0.769 | 9.444 |
| n=2048 h=35 ℓ_pos=8 NAND | `2/A4,3/A4,2/A4,2/A4` | (256, 2, 10) | −165.59 | 61.10（2^13.92） | ×0.750 | ×0.915 | 0.506 |
| n=2048 h=35 ℓ_pos=7 2-bit 2^-100 | `2/A5,3/A4,3/A4` | (64, 3, 8) | −109.05 | 30.94（2^14.90） | ×0.552 | ×0.821 | 9.444 |
| n=2048 h=35 ℓ_pos=8 2-bit 2^-100 | `2/A4,3/A5,2/A4,2/A4` | (64, 3, 8) | −104.48 | 29.65（2^14.96） | ×0.662 | ×0.985 | 0.506 |
| n=2048 h=35 ℓ_pos=7 2-bit 2^-120 | `2/A5,3/A4,3/A5` | (64, 3, 8) | −131.52 | 30.79（2^14.91） | ×0.598 | ×0.889 | 9.444 |
| n=4096 h=26 ℓ_pos=9 NAND | `2/A4,3/A4,3/A4,2/A4` | (256, 2, 11) | −159.57 | 92.36（2^14.32） | ×0.686 | ×0.820 | 1.453 |
| n=4096 h=26 ℓ_pos=10 NAND | `2/A4,3/A4,3/A4,3/A4` | (256, 2, 11) | −148.75 | 88.70（2^14.38） | ×0.725 | ×0.866 | 0.021 |
| n=8192 h=23 ℓ_pos=10 NAND | `2/A4,3/A4,3/A4,3/A4` | (256, 2, 11) | −107.65 | 185.19（2^14.93） | ×0.678 | ×0.891 | 2.071 |
| n=8192 h=23 ℓ_pos=11 NAND | `2/A4,3/A4,3/A4,2/A4,2/A4` | (256, 2, 11) | −106.14 | 182.88（2^14.94） | ×0.772 | ×1.014 | 0.045 |

- σ_min = q/2^15 = 28.875／57.750／176.000（n = 2048／4096／8192）[Exact]；每一列 σ_e 上限 ≥ σ_min，也就是 q/σ_e ≤ 2^15。「σ_e = σ_min 時的 p_fail」只有 Python 的模型（`twokey`、`lutpresets`）會印：C++ 報表印的是選到的 σ_e（= 目標）和 σ_e = 1 的 p_fail。
- **k_0 = 2**（第一層固定 2 bit，critique_feasibility 9 第 5 點，第 3 節 R4-3）：設計 4.3 的 ℓ_pos + 1 列（δ 幾乎是 0）用 3-bit 的第一層；k_0 = 2 時它們的好處大多沒了：對論文 h 是 ×0.915（n=2048 NAND）、×0.985（n=2048 2-bit）、×1.014（n=8192，沒有好處），設計寫 ×0.84／0.91／0.95 [Mod]。n=4096 ℓ_pos 10 本來就是 2-bit 的第一層，仍是 ×0.866（設計 ×0.87）；ℓ_pos 本身的列維持設計的 ×0.77／0.82／0.82／0.89 [Mod]。
- n=8192 是唯一需要第 3 項的 n（只用第 1 項時被拒絕，上面）。指令（C8192 關卡，NAND，Q′ 上用預設的 gadget (256, 2, 11)）：`-DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DTWO_KEY=ON -DHAMMING=23 -DL_POS=10 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4 -DKERNELS=AUTO`；n=2048 2-bit（C2048-2b 關卡）：`-DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DHAMMING=35 -DL_POS=7 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4 -DKERNELS=AUTO`。其他列的指令是同樣的形式（下面「量測」的資訊用執行）。
- Python 的 `twokey --schedule S`（`-DP2_SCHEDULE=S`）算同樣的列，例如 `twokey --n 2048 --msg-bits 1 --h 35 --lpos 7 --qsigma-bits 15 --ks-qbits 26 --targets=-102 --schedule 2/A4,3/A4,3/A4` 的 P2 列 σ_e = 62.36（σ_min 28.88）[Mod]。
- ℓ_pos + 1 的列沒有關卡；n=4096 ℓ_pos 10（×0.866）在 R4 最後一步沒有改成 preset，所以沒有關卡和計時；要不要改成 preset 由你決定（第 7 節）。

#### `[blind rotation]` probe 在 ς² = 64（設計 3.8）

R4-3 的 probe（P2 build 的 FAILURE_PROBABILITY：每個 slot 在 blind rotation 之後的 accumulator 誤差對模型的 √bracket，第 3 節 R4-3）在 R4-3 的關卡只跑過 ς² = 8。設計 3.8 的最後一行要它在 ς² = 64 也在 [0.85, 1.05]：每個 Phase B 關卡（VAR64）都讀它，合併和每組金鑰都看。

**預期的比值** [Mod，x 在 mod Q 均勻時用 C++ 的平衡分解精確算 digit 的二階動差，捨去的部分精確]：probe B3 0.963–0.964、B4 0.993–0.996、C 和 I-C 0.968–0.978；合併的 r B3 約 0.965、B4 和 I-B4fit 0.994–0.997、C 和 I-C 0.973–0.978。在 203,274,241 上 A5、A6、E5 的 digit 很窄，所以 digit 的模型幾乎精確（B4 接近 1）。同一個方法給出 design_stacka 4.1 的 E4 最高位 digit（264.1，γ² 是 341.5），也在 0.006 之內重現 R4-3 在 ς² = 8 量到的 probe。合併的 r 和預期差超過 0.02 時列出來，不算失敗。

**關卡看得到捨去項的多少** [Mod]：
- 程式的捨去項是模型的兩倍時，probe 會是 √(r² + 捨去的份量)：B3 1.006／1.014／1.007（看不出來）、B4a-2048 1.056（band 的邊上）、其他 B4 和 I-B4fit 1.102–1.148、C2048-2b 1.159、I-C2048-2b120 1.135、C8192／I-C2048／I-C4096 1.047–1.058（邊上）；claim gate 的合併比值 √(r² + E_out 裡捨去的份量) 在每個 B4、C、I 的執行和 B3-4096（1.0132 > r_max 1.0126）都會超過 r_max。
- 模型的捨去項是程式的兩倍時，probe 是 √(r²/(1 + 捨去的份量))：B3 0.919–0.927、B4 0.862–0.938、C8192／I-C2048／I-C4096 0.889–0.899，都在 band 裡；只有 C2048-2b（0.830）和 I-C2048-2b120（0.847）在 band 外。
- 所以 3-bit 的關卡檢查 ς² = 64 的 digit 項（R4-3 在 ς² = 8 驗證過），抓不到捨去項的 2 倍誤差；4-bit、C、I 的執行透過 probe 或 claim gate 抓得到不安全的方向（程式比模型吵）；安全的方向（模型太悲觀）只有 C2048-2b 和 I-C2048-2b120 看得到。捨去項的精確檢查仍是 R4-3 的 T5（`[p2k]`，VAR64 的 TEST build 也跑）。

量到的 [M]（15 個執行，每個 16 組金鑰；每一列在下面「量測」的結果表）：`[blind rotation]` probe 的合併 B3 0.9624–0.9643（每組金鑰 0.9525–0.9832）、B4 0.9931–0.9994（0.9801–1.0112）、I-B4fit 1.0025（0.9935–1.0149）、C 和 I-C 0.9627–0.9787（0.9458–1.0006）；合併的 r B3 0.9652–0.9664、B4 0.9937–0.9993、I-B4fit 1.0010、C 和 I-C 0.9669–0.9791。和每個執行的預期比，probe 差 −0.0063 到 +0.0075（I-C4096 和 I-B4fit），合併的 r 差 −0.0061 到 +0.0050，都遠小於 0.02，沒有要列出的執行；每個合併和每組金鑰都在 band 裡。上面算的捨去項 2 倍誤差，兩個方向都會讓 probe 離預期至少 0.036 [Mod]，量到的值把它們都排除了，包括關卡判斷本身看不出來的 B3。

#### 測試

**`[lutsched]`**（`include/Tests.h`，排在每個原有群組之後）：p = 8 和 16 在這個 ℓ_pos 的 Phase B 排法下端到端跑：n=2048 是 `2/A5,3/A4,3/A4`／`2/E5,3/A6,3/A6`，n=4096 是 `2/A4,3/A4,3/A4,2/A4`／`2/A6,3/A5,3/A5,2/A6`，n=8192 是 `2/A4,3/A4,3/A4,3/A4`／`2/A6,3/A5,3/A5,3/A5`（3-bit 2^-100 和 4-bit 2^-94 的 schedule；標記在每個 Q 都重新平衡，所以每個 TEST build 的 Q 都能用）。Two keys、key switch 在 2^28 的表中質數（預設 gadget (512, 2, 10)）、σ_e = 1（`[lut34]` 的設定），用 build 自己的 Q 和雜訊（`fit_test_noise`）。每個 p 三項：
- **S**：scheme 真的跑這個排法。它的 schedule（`p2_schedule()`）和這裡把排法字串照 `,`、`/` 切開的結果比，不經過要測的 `Schedule::parse`：每層的 k、K、標記、gadget 的種類和列數（`A<L>` 近似、L − 1 列；`E<L>` 精確、L 列），每個金鑰係數的 EncV 和列數等於表裡的常數（36／114、36／180、43／129、43／185、51／153、51／210 [Exact]）。
- **A**：blind rotation 的 accumulator 誤差 rms ÷ √（schedule 模型的 bracket）（T7 的量法）在 [0.8, 1.15]；輸出 rms ÷ √E_p2 在 [0.85, 1.15]；錯誤輸出用 `[lut34]` 的規則（`lut_wrong_rule`：模型的 n·p_dec < 2^-10 時必須是 0，否則在實測 λ 的 Poisson 99.9% 區間）。
- **B**：鏈上的第二次 bootstrap 讀第一次的輸出；模型的下一次 n·p_fail < 2^-10 時必須 0 錯，否則印一行略過。
- 其他位元數（例如 `L_POS=8` 的 n=2048）和 `P2_DERIVE_K0` 的 build（`set_p2_schedule` 拒絕近似和 3-bit 的層）只印略過的行，沒有檢查：這種 build 只選 `lutsched` 時 `run_all` exit 2（一個檢查都沒有），要和別的群組一起選。

雜訊的等級 [Mod]：VAR64 n=2048 p = 8：輸出 σ 2370、n·p_dec 2^-105.2、下一次 2^-90.7；p = 16：σ 1362、2^-77.8、2^-51.2（A、B 都嚴格）。VAR8 n=2048 p = 8：2^-10.5／2^-10.1（A、B 都嚴格、在邊上：兩項合起來大約每 620 次執行有一次誤報），p = 16：2^-9.9（Poisson）、B 略過（2^-8.3）。n=4096／8192 的 VAR8 build 是 Poisson 和略過；VAR64 都嚴格。

實測 [M]（`[lutsched]` 那個 commit 的匯出，開發 VM，nice 19，沒有 `FIXED_SEED`；預設旗標的 build 都是 0 個編譯警告，`-Wall -Wextra` 的警告和合併後的基準完全相同）：

| Build | 群組 | 項數 | 失敗 | 時間 |
| --- | --- | --- | --- | --- |
| n=2048 VAR64 P2 | `lutsched,lut34,p2k` | 66（6 + 9 + 51） | 0 | 317 秒 |
| 同上，`NTRU_KERNELS=auto`（ifma） | 同上 | 66 | 0 | 299 秒 |
| n=2048 VAR8 P2 | 同上 | 64（5 + 8 + 51） | 0 | 310 秒 |
| 同上，`NTRU_KERNELS=auto`（ifma） | 同上 | 64 | 0 | 284 秒 |
| n=2048 VAR64 P2，其餘的群組分兩次跑 | 和第一列合起來是全部的群組，各一次 | 109 + 164 + 66 = 339 | 0 | 276 + 256 秒 |
| n=4096 VAR64 P2 | `lutsched` | 6 | 0 | 82 秒 |
| n=8192 VAR64 P2 | `lutsched` | 6 | 0 | 143 秒 |
| n=2048 VAR8 P2，`P2_DERIVE_K0` | `lutsched` | 0（兩行略過，exit 2） | — | 1 秒 |

最後三列是開發用的樹（合併後的基準加上這個 commit 的 `Tests.h`；會編譯的檔案和匯出逐 byte 相同）。`[lutsched]` 量到的比值 [M]：blind rotation 0.958–1.031、輸出 0.966–1.031（band 0.8–1.15、0.85–1.15）；每次的錯誤輸出和鏈上第二次 bootstrap 的錯誤都是 0。

獨立驗證 [M]（validator，9cd9aa4 的匯出，每個 build 一個新目錄，全部 0 失敗）：n=2048 VAR8 P2 的全部群組 342 項（109 + 169 + 64，就是合併後基準的 337 項加 `[lutsched]` 的 5 項）；VAR64 P2 的全部群組 339 項（109 + 164 + 66），hexl 和 `NTRU_KERNELS=auto`（ifma）各跑一次；同一個 build 在 `NTRU_KERNELS=scalar` 跑 `lutsched` 6 項、`lut34,p4b` 24 項；`THREADS=4` 的 VAR8 `lutsched,lut34,p2k` 64 項、VAR64 auto `lutsched,lut34,p4b,p2k` 81 項；n=4096 VAR64 `lutsched,lut34,p2k` 66 項；n=8192 VAR64 `lutsched,p2k` 59 項；`P2_DERIVE_K0` 的 `lutsched,p2k` 52 項；ASan + UBSan 的 VAR64 `lutsched` 6 項。

突變 [M]（匯出的副本，n=2048 P2 TEST）：
- m1：helper 忽略排法（`set_p2_schedule("", 0)`）：兩個 S 失敗（今天的排法，EncV／列 27／108）；A、B 都通過，因為金鑰、模型和量法都跟著 scheme 的排法走，只有 S 看得到。
- m2：`p2k::schedule_model` 的 s2 在 VAR64 build 改成 8：兩個 A 失敗（blind rotation 2.15／2.05）。
- m3：鏈上的第二次 bootstrap 用第一張表：兩個 B 失敗（2048 個輸出全錯）。
- m4（產品程式）：`include/NoiseModel.h` 的捨去項把 f_Q 的範數固定在 p = 4 的值（p ≤ 4 時不變，p = 8／16 時小 4／16 倍）：VAR8 build 裡只有 `[lutsched]` 的兩個 A 失敗（1.44／1.89），`[lut34]`（沒有捨去項）和 `[p2k]`（p ≤ 4）全部通過；VAR64 時捨去項只佔 bracket 的 8–13 % [Mod]，這個突變看不出來。

**`scripts/bitid.sh` 的三組**（只在 `--full`）：`2048_lut3_B`、`2048_lut4_B` 是 n=2048 Phase B 的 3-bit 和 4-bit 2^-94 指令（Q ≥ 2^26 的 K = 8 近似層、4 個 word 的 CBD 金鑰、L > L_Q 的精確第一層），`8192_4c_13` 是 n=8192 配 Stack A 的 4c（h = 23、σ_e 的下限）。它們固定 `FIXED_SEED` 下這些設定的輸出，讓各個 back end 和 `THREADS=4` 可以逐行比；b 部分的 K = 8 和近似層的 block 接上之後，也用它們逐位元檢查（VAR64 的 U32、VAR8 的 IFMA52）。它們沒有 VAR64 下 K = 8 的 A5（D = 4）層，那種層由 b 部分合併之後的 TEST（n=4096／8192 p = 16 的 `[lutsched]`）和 MAC plan 的檢查涵蓋。和合併後的 golden（`S45_18670d0.txt`）比時它們是 NO-GOLDEN。紀錄 [M]（加了這三組的 commit 的匯出，`bitid.sh record ... --full --only 2048_lut3_B,2048_lut4_B,8192_4c_13`）：6 對都是 BUILD ok、EXIT 0（827 行）；BOOTSTRAP 的模型值等於上面的表：σ 2293.94／906.56／20532.90，σ_e 5.00／2.25／185.20（≥ σ_min 176.00），σ_e = 1 時 log2 p_fail −107.40／−99.18／−226.75（V5 之前；R4 最後一步的 golden `R4final_b33e81e.txt` 是 σ_e 4.99／2.24／185.19、−107.38／−99.12／−226.75，和 V5 的預測相同）；FAILURE_PROBABILITY（每組 2 把金鑰、4 次試驗，只是冒煙）合併 r 0.960／0.984／0.966、`[blind rotation]` 0.960／0.978／0.957、claim gate 通過、錯誤輸出 0。

#### 量測 [M]

VM 上的 FAILURE_PROBABILITY，不是論文數字；這些數字檢查變異數和 2^-10 到 2^-14 的尾端，不是 2^-100。每個關卡 16 組金鑰，每組金鑰 10／6／3 次 bootstrap（n = 2048／4096／8192，`FAIL_TRIALS=160／96／48`），沒有 `FIXED_SEED`，每個執行一個新的 build 目錄，nice 19，序列 build（long 的位置等太久時改用 `THREADS=4` 的 build：每個輸出和執行緒數無關，第 3 節 R4-5；表裡標出）；在合併後的基準的匯出上跑（這一部分沒有改任何會編譯的檔案，所以它代表最後的 commit）。

判斷（每個關卡都有 `P_FAIL_CLAIM`、都是升高的 KS）：claim gate PASS，而且沒有被列出的金鑰組（另外用 max(印出的 SE, 每組金鑰 r 的標準差 ÷ √16) 重算一次，和 C++ 的判斷並列）；合併 r 在 [0.85, 1.05]；每組金鑰 r 在 [0.85, 1.15]；`[blind rotation]` 合併和每組金鑰在 [0.85, 1.05]；`[two-key switch]` 和 `[ext KS] pipeline` 在 [0.95, 1.05]；錯誤輸出 0（每個關卡 λ < 2^-10）；報表的模型數字等於下表。資訊用的執行用同樣的判斷，失敗只是發現，不擋住這一步。

| 執行 | n | 設定（PARAM 和共同的旗標之外；`B` = `-DACC_PARAM=VAR64 -DENABLE_P2=ON -DTWO_KEY=ON`，`V8` = `-DACC_PARAM=VAR8 -DENABLE_P2=ON -DTWO_KEY=ON`） | S5b 執行時的模型（V5 之前）：σ／σ_e = 1 的 log2 p_fail／σ_e 上限／r_max／捨去的份量 [Mod] | 預期 probe／合併 r [Mod] | 種類 |
| --- | --- | --- | --- | --- | --- |
| B3-2048 | 2048 | `B -DMSG_BITS=3 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4` | 2293.9／−107.40／5.00／1.0125／0.082 | 0.964／0.967 | 必要 |
| B3-4096 | 4096 | `B -DMSG_BITS=3 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DKS_BQ=64 -DKS_DROP=9 -DP2_SCHEDULE=2/A4,3/A4,3/A4,2/A4` | 4566.8／−112.87／9.40／1.0126／0.100 | 0.963／0.965 | 必要 |
| B3-8192 | 8192 | `B -DMSG_BITS=3 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DKS_BQ=64 -DKS_DROP=9 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4` | 13623.3／−119.51／24.06／1.0132／0.087 | 0.963／0.966 | 必要 |
| B4a-2048 | 2048 | `B -DMSG_BITS=4 -DP_FAIL_CLAIM=-94 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DP2_SCHEDULE=2/E5,3/A6,3/A6` | 906.6／−99.18／2.25／1.0226／0.125 | 0.995／0.995 | 必要 |
| B4a-4096 | 4096 | `B -DMSG_BITS=4 -DP_FAIL_CLAIM=-94 -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/A6,3/A5,3/A5,2/A6` | 2108.8／−97.23／2.02／1.0168／0.298 | 0.994／0.994 | 必要 |
| B4a-8192 | 8192 | `B -DMSG_BITS=4 -DP_FAIL_CLAIM=-94 -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/A6,3/A5,3/A5,3/A5` | 6776.9／−96.57／2.68／1.0151／0.290 | 0.993／0.994 | 必要 |
| B4b-2048 | 2048 | `B -DMSG_BITS=4 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DP2_SCHEDULE=2/A6,3/A6,3/A6` | 795.3／−111.60／3.35／1.0259／0.255 | 0.996／0.997 | 必要 |
| B4b-4096 | 4096 | `B -DMSG_BITS=4 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/A5,3/A5,3/A6,2/A6` | 2011.0／−103.20／1.91／1.0163／0.330 | 0.994／0.995 | 必要 |
| B4b-8192 | 8192 | `B -DMSG_BITS=4 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DKS_BQ=32 -DKS_DROP=7 -DP2_SCHEDULE=2/E5,3/A5,3/A5,3/A6` | 6403.9／−104.45／4.92／1.0149／0.228 | 0.993／0.994 | 必要 |
| C8192 | 8192 | `V8 -DHAMMING=23 -DL_POS=10 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4`（NAND） | 20532.9／−226.75／185.20（≥ σ_min 176.00）／1.0231／0.160；δ 2.071；σ_min 時 −107.65（只有模型） | 0.968／0.975 | 必要 |
| C2048-2b | 2048 | `V8 -DMSG_BITS=2 -DHAMMING=35 -DL_POS=7 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4` | 3432.5／−207.53／30.94（≥ 28.875）／1.0223／0.388；δ 9.444；σ_min 時 −109.06 | 0.977／0.978 | 必要 |
| I-B4fit | 2048 | `B -DACC_Q=209651713 -DMSG_BITS=4 -DP_FAIL_CLAIM=-94 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DP2_SCHEDULE=2/A5,3/A6,3/A6`（擬合質數上的 C20 指令，報表標 `[S5: not estimated]`） | 928.9／−96.86／1.46／1.0216／0.333 | 0.995／0.996 | 資訊用 |
| I-C2048 | 2048 | `V8 -DHAMMING=35 -DL_POS=7 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DP2_SCHEDULE=2/A4,3/A4,3/A4`（NAND） | 3491.8／−211.24／62.36（≥ 28.875）／1.0215／0.167；δ 9.444；σ_min 時 −171.42 | 0.968／0.975 | 資訊用 |
| I-C4096 | 4096 | `V8 -DHAMMING=26 -DL_POS=9 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,2/A4`（NAND） | 6374.0／−252.86／92.36（≥ 57.75）／1.0258／0.182；δ 1.453；σ_min 時 −159.57 | 0.969／0.973 | 資訊用 |
| I-C2048-2b120 | 2048 | `V8 -DMSG_BITS=2 -DHAMMING=35 -DL_POS=7 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-120 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A5`（設計 4.3 的 2-bit 2^-120 列） | 2752.9／−311.77／30.79（≥ 28.875）／1.0239／0.333；δ 9.444；σ_min 時 −131.52 | 0.978／0.978 | 資訊用 |

這些執行用的是 V5 之前的 σ_e（最後一步改成 n·W·(σ_e² + 1/12)，見第 6 節）。

每個執行的「p_fail with the switch」都是目標 2^-(|宣稱| + 2)（在選到的 σ_e 上）。C8192、I-C2048、I-C4096 在 Q′ 用預設的 gadget（沒有 `KS_BQ`／`KS_DROP`）；其他列的 KS gadget 是搜尋選的。沒有跑的：4c 的 ℓ_pos + 1 列、1+3 的 VAR8 退路列、VAR128。

結果 [M]（每個執行 16 組金鑰；「重算」用 max(印出的 SE, 每組金鑰 r 的標準差 ÷ √16)，就是 R4 最後一步（F4）放進 C++ 的規則；時間是 VM 上和其他工作同時跑的牆鐘時間，只是參考，不是計時）：

| 執行 | S | 合併 r（SE） | 每組金鑰的 r | 實測 RMS 的 p_fail | r_max | C++ 的 claim gate | 用每組金鑰 SE 重算：r + 2·max(SE, SE_keys) | `[blind rotation]` 合併／每組金鑰 | `[two-key switch]` 合併（每組金鑰） | `[ext KS] pipeline` 合併（每組金鑰） | 錯誤輸出 | 模式、時間 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B4b-2048 | 327,680 | 0.9963（0.0012） | 0.9880–1.0052 | 2^-102.3 | 1.0259 | PASS | 0.9990，PASS | 0.9961／0.9855–1.0036 | 1.0071（0.9977–1.0160） | 1.0032（0.9940–1.0178） | 0／327,680 | long，14 分 |
| B4a-2048 | 327,680 | 0.9993（0.0012） | 0.9858–1.0109 | 2^-96.1 | 1.0226 | PASS | 1.0026，PASS | 0.9994／0.9874–1.0112 | 1.0091（1.0011–1.0236） | 1.0016（0.9890–1.0141） | 0／327,680 | long，40 分 |
| B4b-4096 | 393,216 | 0.9960（0.0011） | 0.9783–1.0102 | 2^-102.5 | 1.0163 | PASS | 1.0009，PASS | 0.9959／0.9817–1.0101 | 1.0105（1.0051–1.0163） | 0.9945（0.9684–1.0075） | 0／393,216 | long，43 分 |
| B4a-4096 | 393,216 | 0.9937（0.0011） | 0.9825–1.0080 | 2^-96.8 | 1.0168 | PASS | 0.9972，PASS | 0.9931／0.9801–1.0086 | 1.0103（1.0024–1.0188） | 0.9983（0.9719–1.0128） | 0／393,216 | long，22 分 |
| B3-2048 | 327,680 | 0.9652（0.0012） | 0.9577–0.9758 | 2^-107.9 | 1.0125 | PASS | 0.9680，PASS | 0.9624／0.9530–0.9748 | 1.0004（0.9900–1.0077） | 1.0018（0.9877–1.0096） | 0／327,680 | long，65 分 |
| B3-4096 | 393,216 | 0.9656（0.0011） | 0.9590–0.9741 | 2^-107.7 | 1.0126 | PASS | 0.9682，PASS | 0.9643／0.9582–0.9764 | 1.0012（0.9883–1.0090） | 0.9986（0.9844–1.0220） | 0／393,216 | long，37 分 |
| B4b-8192 | 393,216 | 0.9941（0.0011） | 0.9836–1.0051 | 2^-102.8 | 1.0149 | PASS | 0.9970，PASS | 0.9942／0.9815–1.0071 | 1.0027（0.9929–1.0131） | 0.9975（0.9863–1.0043） | 0／393,216 | long，18 分 |
| B4a-8192 | 393,216 | 0.9950（0.0011） | 0.9851–1.0008 | 2^-96.7 | 1.0151 | PASS | 0.9976，PASS | 0.9937／0.9851–0.9998 | 1.0024（0.9950–1.0131） | 0.9977（0.9845–1.0089） | 0／393,216 | long，72 分 |
| B3-8192 | 393,216 | 0.9664（0.0011） | 0.9549–0.9846 | 2^-107.4 | 1.0132 | PASS | 0.9706，PASS | 0.9636／0.9525–0.9832 | 1.0013（0.9912–1.0089） | 1.0019（0.9851–1.0189） | 0／393,216 | long，12 分 |
| C2048-2b | 327,680 | 0.9791（0.0012） | 0.9639–0.9969 | 2^-103.9 | 1.0223 | PASS | 0.9833，PASS | 0.9787／0.9637–0.9965 | 1.0013（0.9818–1.0125） | 1.0000（0.9897–1.0131） | 0／327,680 | long，10 分 |
| C8192 | 393,216 | 0.9731（0.0011） | 0.9546–0.9819 | 2^-104.4 | 1.0231 | PASS | 0.9764，PASS | 0.9664／0.9458–0.9770 | 0.9977（0.9904–1.0085） | 1.0001（0.9919–1.0069） | NAND 0／393,216 | long，10 分 |
| I-B4fit | 327,680 | 1.0010（0.0012） | 0.9906–1.0125 | 2^-95.9 | 1.0216 | PASS | 1.0042，PASS | 1.0025／0.9935–1.0149 | 1.0178（1.0075–1.0311） | 0.9992（0.9866–1.0184） | 0／327,680 | long，17 分 |
| I-C2048 | 327,680 | 0.9727（0.0012） | 0.9647–0.9913 | 2^-104.6 | 1.0215 | PASS | 0.9764，PASS | 0.9669／0.9586–0.9822 | 0.9985（0.9858–1.0130） | 0.9995（0.9923–1.0097） | NAND 0／327,680 | long，10 分 |
| I-C4096 | 393,216 | 0.9669（0.0011） | 0.9537–0.9805 | 2^-104.6 | 1.0258 | PASS | 0.9703，PASS | 0.9627／0.9531–0.9757 | 1.0002（0.9909–1.0088） | 0.9986（0.9910–1.0037） | NAND 0／393,216 | long，10 分 |
| I-C2048-2b120 | 327,680 | 0.9764（0.0012） | 0.9577–1.0014 | 2^-124.0 | 1.0239 | PASS | 0.9819，PASS | 0.9761／0.9568–1.0006 | 0.9984（0.9863–1.0166） | 0.9996（0.9925–1.0135） | 0／327,680 | long，10 分 |

- 15 個執行（11 個必要、4 個資訊用）每一項判斷都過：C++ 的 claim gate PASS，沒有列出的金鑰組；重算的 gate 也 PASS（最接近 r_max 的是 I-B4fit 1.0042 對 1.0216、B4a-2048 1.0026 對 1.0226）；合併 r 0.9652–1.0010、每組金鑰 0.9546–1.0125，三個 probe 的合併和每組金鑰都在各自的 band 裡；錯誤輸出全是 0（LUT 的每個 λ < 2^-10；NAND 0 錯）。資訊用的執行沒有任何發現。
- 實測 RMS 的 p_fail 都在宣稱之下：3-bit 2^-107.4 到 2^-107.9；4-bit 2^-100 是 2^-102.3 到 2^-102.8；4-bit 2^-94（含 I-B4fit）是 2^-95.9 到 2^-96.8；C 和 I-C 的 2^-100 是 2^-103.9 到 2^-104.6；I-C2048-2b120 是 2^-124.0。
- 報表的模型數字（σ、σ_e = 1 的 log2 p_fail、σ_e、r_max、捨去的份量、σ_min、δ）都等於上面的表。`gate_vs_eval.py` 把每個報表的 BITID 和 `noise_model.py eval --json` 逐項比了 175 項：170 項的相對差 ≤ 1e-9；δ 的 5 項 BITID 沒有，改比印出的 4 位小數，差 ≤ 2.4e-5。
- `[two-key switch]` 的合併 0.9977–1.0178：σ_e 小的執行比較高，和四捨五入多出來的約 1/12 一致。預期是 √(1 + (1/12)/σ_e²)（I-B4fit 1.019、B4b-4096 1.011、B4a-4096 1.010 [Mod]），15 個執行和它最多差 0.0034。V5 的修正把這一項放進模型以後，這個 probe 會在 1 附近。
- 和上面預期的比較見前面 probe 一節的「量到的」：probe 差 −0.0063 到 +0.0075，合併 r 差 −0.0061 到 +0.0050。

**最後一步在最終程式上重跑 11 條必要的關卡（V5 之後；資訊用的 4 條沒有重跑）**【實測】：用 `b33e81e` 的匯出（和最終程式只差 `include/Tests.h`，它只編進 TEST build），每條 16 組金鑰、FAIL_TRIALS 160／96／48（n = 2048／4096／8192）、沒有 `FIXED_SEED`、`NTRU_KERNELS=auto`；claim gate 的 SE 用 F4 的 max(SE, 每組金鑰 r 的標準差 ÷ √16)：

| 執行 | S | 合併 r（SE） | 每組金鑰的 r | r + 2·SE_gate ≤ r_max | claim gate | `[blind rotation]` 合併［每組金鑰］ | `[two-key switch]` | `[ext KS]` | 錯誤輸出 | σ_e／σ_e = 1 的 p_fail |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B4b-2048 | 327,680 | 0.9964（0.0012） | 0.985–1.007 | 0.9999 ≤ 1.0259 | PASS | 0.9958 ［0.985–1.007］ | 1.0000 | 0.9967 | 0 | 3.34／2^−111.51 |
| B4a-2048 | 327,680 | 0.9994（0.0012） | 0.989–1.011 | 1.0024 ≤ 1.0226 | PASS | 0.9984 ［0.987–1.007］ | 0.9989 | 0.9981 | 0 | 2.24／2^−99.12 |
| B4b-4096 | 393,216 | 1.0001（0.0011） | 0.985–1.016 | 1.0042 ≤ 1.0163 | PASS | 1.0003 ［0.985–1.019］ | 1.0001 | 0.9992 | 0 | 1.89／2^−103.17 |
| B4a-4096 | 393,216 | 0.9929（0.0011） | 0.984–1.004 | 0.9958 ≤ 1.0168 | PASS | 0.9924 ［0.984–1.001］ | 0.9987 | 1.0008 | 0 | 2.00／2^−97.20 |
| B3-2048 | 327,680 | 0.9657（0.0012） | 0.960–0.975 | 0.9683 ≤ 1.0125 | PASS | 0.9634 ［0.956–0.973］ | 0.9983 | 1.0030 | 0 | 4.99／2^−107.38 |
| B3-4096 | 393,216 | 0.9672（0.0011） | 0.958–0.974 | 0.9695 ≤ 1.0126 | PASS | 0.9662 ［0.959–0.974］ | 1.0020 | 0.9993 | 0 | 9.39／2^−112.85 |
| B4b-8192 | 393,216 | 0.9960（0.0011） | 0.989–1.008 | 0.9986 ≤ 1.0149 | PASS | 0.9954 ［0.988–1.005］ | 1.0007 | 0.9984 | 0 | 4.91／2^−104.44 |
| B4a-8192 | 393,216 | 0.9943（0.0011） | 0.987–1.004 | 0.9966 ≤ 1.0151 | PASS | 0.9928 ［0.983–1.002］ | 1.0015 | 0.9980 | 0 | 2.66／2^−96.56 |
| B3-8192 | 393,216 | 0.9676（0.0011） | 0.953–0.983 | 0.9709 ≤ 1.0132 | PASS | 0.9643 ［0.950–0.982］ | 1.0022 | 0.9998 | 0 | 24.05／2^−119.50 |
| C2048-2b | 327,680 | 0.9788（0.0012） | 0.965–0.993 | 0.9831 ≤ 1.0223 | PASS | 0.9786 ［0.964–0.991］ | 1.0007 | 0.9968 | 0 | 30.94／2^−207.51 |
| C8192 | 393,216 | 0.9736（0.0011） | 0.963–0.982 | 0.9764 ≤ 1.0231 | PASS | 0.9659 ［0.953–0.973］ | 0.9996 | 0.9982 | 0 | 185.19／2^−226.75 |

- 全部 PASS：沒有被列出的金鑰組，錯誤輸出 0（C8192 是 NAND）。合併 r 和上表最多差 0.0041（B4b-4096 0.9960 → 1.0001），在 0.02 以內。
- V5 的效果在這裡看得到：六條 B4 的 `[two-key switch]` 從 1.0024–1.0105（上表）變成 0.9987–1.0015。V5 之前的程式多了 n·W/12 的雜訊，在這些 σ_e（1.89–4.91）預期偏高 √(1 + 1/(12σ_e²)) = 1.0017–1.0116【換算】；B3 和 C 的 σ_e ≥ 4.99，預期只差 ≤ 0.17%，量到的都在 1 ± 0.003。
- σ_e 都是 V5 之後的值：√(σ_e² + 1/12) 四捨五入後等於上表的 σ_e【實測】。
- 模型：25 條重跑一起用 `gate_vs_eval.py` 比 C++ 報表和 `noise_model.py eval --json`，248 項沒有一項超過相對差 1e-9（數值 231 項最大 2.1e-16；4c 的 δ 3 項比印出的 4 位小數，差 ≤ 2.5e-5；schedule 14 項相同）【實測】。Python 這邊要給和 build 一樣的選項（`scripts/README.md` 的對應表）：沒有 schedule、ℓ_pos + 1 是奇數的 P2（n=8192 的 Phase A、`8192_raised`、C2048）加 `--p2-odd-ksaut`（C++ 對最後的 1-bit 層算一次 E_ksaut）；用了 `-DACC_WIDTHS` 的列加 build 的 `--aut-widths`（CMake 的 `ACC_WIDTHS` 不改 automorphism gadget，`eval --widths` 會一起改）。

#### VM 計時

R4 最後一步（S6）的計時量了這一部分和第一部分的設定（開發 VM，2026-12-11；做法和全部的數字見 `docs/COMPARISON.md` 第 6 節）。每個設定和同一個 n 的 2-bit 對等設定（P）在同一輪交錯；比值是各輪成對比值的中位數，依序是 n = 2048／4096／8192，`hexl`／`auto` [M]：
- Phase A：3-bit 2^-100 是 P 的 ×0.998／×0.960／×1.095（`hexl`）、×0.963／×0.984／×1.177（`auto`）；4-bit 2^-94 是 ×1.513／×1.322／×1.462、×1.501／×1.329／×1.609（每種 back end 8 輪）。
- Phase B（6 輪）：3-bit 2^-100 是 ×0.732／×0.711／×0.786（`hexl`）、×0.709／×0.708／×0.717（`auto`）；4-bit 2^-94 是 ×0.999／×0.946／×1.009、×0.910／×0.927／×0.916；4-bit 2^-100 是 ×1.013／×0.946／×1.011、×0.962／×0.935／×0.914。模型估 B3、B4a、B4b ÷ P 是 0.724／0.974／1.002（n=2048 `hexl`）等 [Mod]；九格、兩種 back end 的實測和模型差 −0.034 到 +0.033。
- 4b：VAR16 的 4-bit 對 Phase A 的 4-bit 是 ×0.894（`hexl`）／×0.895（`auto`）；VAR64 的 3-bit 對 Phase A 的 3-bit 是 ×0.843／×0.846。
- 4c（n=2048 NAND，只用第 1 項）：h = 35 對 h = 46，l_pos = 8 是 ×0.963／×0.990，l_pos = 7 是 ×0.773／×0.782（模型 0.930／0.973 和 0.769／0.772 [Mod]）。「1+3」的 4c：NAND 是 P 的 ×0.539／×0.578／×0.693（`hexl`）、×0.478／×0.566／×0.623（`auto`）；n=2048 的 2-bit 2^-100 是 ×0.558／×0.529。
- 換算到 c8a【估算】：Phase B 3-bit 0.86／0.71／0.63 ms（`hexl`）、0.57／0.50／0.43 ms（`auto`）；4-bit 2^-94 1.15／0.94／0.80、0.73／0.67／0.55 ms。和 BatchBoot、GP25 的 4-bit 比較及其條件見 COMPARISON.md 第 2 節「其他訊息寬度」。

#### 安全度

這一步沒有任何安全估算。VAR64 的 Q（instance S5）、Q′（`KS_QBITS`，instance S4）和 4c 的 σ_min 都是佔位的值，要等使用者跑完 DvW estimator 和 Lattice Estimator；報表、cmake 和 `lutpresets` 的 S4／S5 標記和警告都照舊。這一部分沒有新的實例：Phase B 用 VAR64 的 accumulator（`docs/estimator_inputs.md` 第 6 節）、Q′ 上的 dense F（第 5 節）和 σ_e = 1 的 f_s（第 5.3 節）；4c 用 h = 35／26／23 的 f_s 在 σ_min = q/2^15（第 7 節；ℓ_pos 只改 δ，第 7.3 節兩個 ℓ_pos 都列了）。Phase B 選到的 σ_e（1.91–24.06 [Mod]）都 ≥ 1，所以 f_s 在 σ_e = 1 的估算（plan C4）涵蓋它們；4c 的列由第 7 節在 σ_min 的估算涵蓋。

two-key switch 的四捨五入（第一部分「量測」的 `[two-key switch]` 在 σ_e = 1 是 1.041）：switching key 的雜訊先抽連續高斯再四捨五入，變異數是 σ_e² 加約 1/12，模型用 σ_e²。在這一部分的列上，總 LUT 變異數最多多 0.072 %（B4b-2048；B4a-2048 和 I-B4fit 0.068 %，其他 ≤ 0.04 %），log2 p_fail 在 σ_e 上限最多高 0.07 bit、在 σ_e = 1 最多高 0.09 bit；`[two-key switch]` probe 在每個 σ_e ≥ 1 都在 band 裡（σ_e = 1 時 1.041，2 時 1.010）[Mod]。修正（V_2k = n·W·(σ_e² + 1/12)）會改變每個 two-key 的 σ_e 和雜湊，所以在最後一步一起做；那時 σ_e 上限和 4-bit 在 σ_e = 1 的 p_fail 會在小數第二位變（例如 B4a-2048 的 σ_e 2.25 → 2.24 [Mod]），這一節的表和 selftest 的常數一起更新。

#### 和設計不同的地方

1. 設計的 `TWO_KEY_TARGET=t` 在這裡是 `P_FAIL_CLAIM=t+2`（目標是宣稱 − 2）；`lutpresets` 用 `--cells K:C`（訊息 bit：宣稱）代替設計的 `--targets`：設計的 targets 是宣稱值，而設計的格是 (3, −100)、(4, −94)、(4, −100) 三個，不是交叉乘積。
2. VAR64 = 203,274,241（plan C1），不是擬合質數 209,651,713；所以 4-bit 有四格和設計 2.5 不同（設計的格在 209,651,713 上重現，見「重新推導」）。
3. 中間層的順序用搜尋引擎的標準順序（例如 `3/A5,3/A6`），不是設計寫的 `3/A6,3/A5`；是同樣的層。
4. 4c 用 k_0 = 2（沒有 3-bit 的第一層）；ℓ_pos + 1 的列因此好處不大，沒有關卡。
5. `LUT_PRESET`（plan W7、設計 2.5 的別名）不做（critique_feasibility 8）：別名要跟著重新推導的 preset 變，又和它設定的每個旗標衝突；`lutpresets --cmake` 印出文件裡的指令，selftest 固定它們。
6. Phase B 用 `hexl-vm`（預設的 back end，`KERNELS=HEXL`）排序；`kernels-vm` 的選擇另外列。
7. 搜尋引擎在均勻、有 1-bit 尾層的列（n=8192 今天的排法）算 σ_e 上限時，E_ksaut 算一次，和 C++ 相同；以前漏掉它，σ_e 上限偏大：n=8192 Phase A 的 3-bit、4-bit 2^-94、4-bit 2^-100 是 42.02／17.37／15.48，C++ 的模型是 41.83／16.90／14.95 [Mod]（V5 之後兩邊都是 41.83／16.89／14.95）。
8. VAR128 不在搜尋的預設裡（實驗性，plan C1）：允許時 `hexl-vm` 在九格裡有七格選它 [Mod]。
9. Phase B 的關卡現在就在佔位的 Q 上跑（設計 2.8、plan W6 寫「在估算之後」），理由見上；估算之後在新的 Q 上重跑。

### R4-5 多執行緒（`include/Threads.h`、`include/NTRU.h`、`src/NTRU.cpp`、`src/P2.cpp`、`src/P2_ref.cpp`、`include/helper.h`、`include/Util.h`、`include/Tests.h`、`main.cpp`、`CMakeLists.txt`、`scripts/bitid.sh`）

使用者的第 5 項（「多執行緒也必須補上」）：一次 bootstrap 由多個執行緒一起算，輸出和單執行緒逐位元相同，不論執行緒數、排程和切法。這一步分兩部分：
- **第一部分（本節前半）：序列重構。** 把 bootstrap 會寫的狀態搬進 context，P2 的層改成一個個 piece，其他階段改成以列為單位，再加上切分的規劃器、參照實作和測試。這一部分沒有 OpenMP、沒有新選項：預設 build 的金鑰、密文和報表的每一行都和 7010691 相同（驗證見前半最後）。
- **第二部分（本節後半）：OpenMP 執行期。** `-DTHREADS=k` 的 build 用 OpenMP 把每個階段分給 k 個執行緒；執行緒數、排程、平行區域、報表、怎麼量速度，以及驗證。沒有新選項的 build 仍是第一部分的序列程式。

**為什麼切開算也逐位元相同。**
- 所有運算都是精確的模整數運算：一個輸出是一些非負整數乘積的和，最後取一次模（`LazyReducer` 的輸入上限 2^62）。
- 把這些項任意分組，各組先加（或各自先取模）再相加，得到的是同一個整數，不會溢位，取模之後是同一個標準剩餘（design_threads 3.1 的部分和引理）。
- 所以只要每個函式讀到的輸入列和序列版本相同，不論分給幾個 owner、怎麼切、哪個先做，輸出都相同。
- 平行版本要遵守的規則（design_threads 3.2 的 R1–R8，第二部分的平行區域照著做）：
  - 每一列在每個階段只有一個寫入者；整列處理，不把一列的係數分給不同執行緒（每列走同一段程式，包括 `LazyReducer` 和 `modulusSwitching` 裡的 `double`）；
  - 不跨執行緒做浮點或原子的歸約；平行區域裡不抽亂數；
  - 共用的 `Poly` 只用 const 的方式讀（非 const 的 `data()` 會寫 NTT 旗標）；
  - 例外不能跑出平行區域：設定檢查在進入之前做完；
  - 工作依實際的 team 大小分配，不依要求的執行緒數；
  - 不同的切法只改變誰來算，不改變怎麼算。

**Context 和每個執行緒的工作區（`include/NTRU.h`）。**
- `ThreadWs`，每個執行緒一個：
  - 原本 `AmortizedScheme` 的成員 `ws_coeff`、`ws_t`、`ws_dig`、`ws_D`、`ws_m`、`ws_R`、`ws_KS` 和 `p2_ws`，現在都是 64-byte 對齊的陣列；
  - external key switch 的 (l_q + 2)·n 個 word：收集列、累加列、l_q 個 digit 列，在 q_ks 上；
  - finalize 用的一列（`Poly`，N 個係數，mod Q）。
- `BootContext`，每個同時進行的 bootstrap 一個：執行緒數與排程、各執行緒的 `ThreadWs`、accumulator 陣列 acc 和 buf（n × N；buf 只在有 1-bit 層時用：P0 路徑、P2 的奇數最後一層）、seam 列、finalize 的 n 列（n × N，在 q_ks）、key switch 的部分和、快取的 layer plan、每個執行緒一個例外槽，以及測試用的 `plan_owners`、`plan_reverse`。
- `AmortizedScheme` 有一個 `ctx0`。每個 bootstrap 入口和單層函式都多了帶 `BootContext&`（或 `ThreadWs&`）的版本；原本的簽名改用 `ctx0` 和執行緒 0 的工作區，所以 `main.cpp` 和原有的測試都不用改。
- `NTRUScheme::keySwitching(ct, BootContext*)`：沒有 context 時（native scheme）就是原本的序列迴圈。
- acc、buf 和 finalize 的列在 context 裡只配置一次。以前每次 bootstrap 都重新配置並清零：n=2048 時最多 3 × 16 MiB，n=8192 時最多 3 × 64 MiB [Mod]。每次使用前每一列都會被完整寫過（test vector、整個 CMux 層、每列的 modulus switch），所以舊內容不影響結果。
- 工作區由用到它的階段在開始時配置（在任何平行區域之前），大小依 gadget 的長度，只會變大。
- `tmp_Q`、`tmp_q` 保留給 LEGACY 路徑。LEGACY 的 blind rotation 維持序列，只有最後的 external key switch 帶 context。
- `set_threads()`／`threads()`／`set_schedule()` 作用在 `ctx0`；沒有 OpenMP 的 build 裡 `set_threads()` 一律變成 1，序列 build 不可能只跑一部分的 plan（第二部分：profile build 也一樣）。

**P2 的層：piece 和 seam（`include/Threads.h`、`src/P2.cpp`）。**
- 一層有 w 個同餘類（第一層 w = 1，第 m 層 w = 2^(2m−1)），每類 M = n/w 個 source，依類別排成 x = r·M + i。
- 規劃器 `par::plan_layer(n, w, P, A)` 把 [0, n) 切成 P 個 owner 的連續範圍：第 t 個切點是 ⌊n·t/P⌋ 四捨五入到 A 的倍數。每個範圍再在類別邊界切開，得到 piece：類別 r 的 source [i0, i1)。各 owner 的範圍大小最多差 A。
- 對齊 A = min(max(S, K), M)（critique_correctness F5）：S 是 kernel 的 block 大小（目前 4），K = 2^k 是這層的 one-hot 金鑰數（目前 4）。所以每個 piece 都是整數個 block，而且至少 K − 1 個 source。
- 整個類別的 piece 照原本的迴圈算，敘述一行不變。P = 1（序列 build）時每個 piece 都是整個類別，第一層也是，所以序列 build 跑的就是原本的程式。
- 不是整個類別的 piece（split piece）只讀寫自己的列。它完成的輸出照常寫回原位，另外在自己的 seam 槽留下：
  - K − 1 列 head：它最前面 K − 1 個輸出，缺少它之前那些 source 的貢獻；
  - K − 1 列 tail：它最後幾個 source 對後面輸出的貢獻；類別的最後一個 piece 則是繞回到輸出 0..K−2 的項（merged 金鑰，automorphism）。
  - 第一層只有 U − 1 = 1 列 head 和 tail（U = K/2 個位移）。
- 所有 piece 都算完之後（多執行緒時是一個 barrier 之後），每個 split piece 把列 i0 .. i0+K−2 寫成 reduce(head + 前一個 piece 的 tail)。前一個 piece 是同類別裡結束在 i0 的那個；i0 = 0 時是類別的最後一個 piece。
- head 和 tail 是同一個輸出的部分和，加起來仍在原本的上限內（存 K_0 時 < 4LQ²，推出 K_0 時 < 6LQ² + Q < 2^59 [Mod]，Q < 2^26 時；更大的 Q 見第 3 節 R4-2 第二部分：每個部分和都 < 2^62，需要時 fix-up 先把兩個部分和各自取模），所以取模後相同。
- split piece 至少有 K − 1 個 source，所以它每一列 head、tail 的第一個貢獻都來自它自己的 source（在那裡指定，之後累加），一個 seam 只牽涉兩個 piece。
- `p2_first_piece<K>`、`p2_mid_piece<K>` 以 K 為模板參數，目前只用 K = 4（`P2Layer` 只有 4 把 one-hot 金鑰）；K = 8 在 Stack A 那一步加。推出 K_0（`P2_DERIVE_K0`）也一樣用 piece 算。
- 每層的 plan 只看 (n, w, P, A)，快取在 context 裡。

**以列為單位的階段（`src/NTRU.cpp`）。**
- P0 的 sign step（原位，每列只由它的 owner 更新）、CMux 層（out of place：acc 只讀）、P2 的奇數 1-bit 層：每個 owner 拿一段連續的列。
- `finalize_ntt`：每個 accumulator 一列（INTT、加 offset、modulus switch），寫進 context 的 finalize 列。
- External key switch：每個 owner 負責 index i < N 的一段範圍，把乘積加進自己的累加列（P0-B 的延後取模照舊），取模後得到部分和；部分和依 owner 的順序 mod q_ks 相加。升高模式最後的 Q′ → q 照舊（序列）。
  - 一個 owner 時就是原本的迴圈，連取模的位置都相同。
  - Digit 直接分解進工作區的列（`helper::gadget_decomposition_rows`，和 `gadget_decomposition` 是同一個迴圈），在原位做 NTT；digit 和收集列不再每次配置 `Poly`。

**參照實作（`src/P2_ref.cpp`）。** 7010691 的 `p2_layer0`、`p2_layer2`、`cmux_layer_ntt`、`sign_rotate_ntt`、`finalize_ntt`、`keySwitching`，以及它們用到的 `decompose_ntt`、`ep_ntt`。用 script 從 `git show 7010691:...` 複製，只做機械式的改名：函式名加 `_ref`；被移除的成員 `ws_*`、`p2_ws` 換成它們自己的工作區，大小和 7010691 相同。只有測試呼叫它們。它們是這一步、以及之後 kernel 和 Stack A 兩步的逐位元基準（plan 3.11）。
- 複製的只是這幾個函式本身：它們和被測的程式共用 `helper.h` 的分解、內積和 reducer，以及 HEXL 的 NTT。這一步只把分解的檢查拆成獨立的函式（`gadget_decomposition_check`、`gadget_decompose_raw_check`），迴圈本體逐字相同，bitid 的 51 組也證明輸出不變。之後改這些共用函式的步驟（kernel、Stack A），要讓參照實作繼續用原本的版本（例如 kernel 那一步的 `hexl` back end），它才仍是獨立的基準。

**測試 `[threads]`**（每個 TEST build 都跑，見第 4 節）：沒有 OpenMP 時用模擬的 owner，`plan_owners = P` 讓一個執行緒依序跑 P 個 owner，正向或反向，所以每個 piece、seam 和 fix-up 在任何 build 都會被測到。比對對象是參照實作，用 `memcmp` 逐位元比；陣列和金鑰都是測試自己產生的亂數（逐位元比對不需要加密）。只有 T5 為升高模數的那組 key switch 從取樣器產生金鑰；`[threads]` 排在其他群組後面（之後只有 `[seed]`，它只檢查兩組金鑰不同），所以前面的群組抽到的數不變。
- T1 規劃器：n = 1024–8192、M = n/w ≥ K 的每個位移、K = 4／8／16、S = 4／8／16（A = min(max(S, K), M)）、P = 1..64、4T、n/A，以及 owner 比 block 多、有空 owner 的 2n/A 和 4096（dynamic 排程的 4T 最多是 4 × 1024），共 23,256 個 plan [M]：piece 依類別順序剛好蓋住 [0, n)；長度是 A 的倍數且 ≥ K − 1；P = 1 時全是整個類別；seam 數 ≤ 2(P − 1)；各 owner 範圍大小最多差 A；每個被切開的類別，pred 剛好形成一個環。另外檢查不合法的輸入會被拒絕。
- T2 第一層和這個 build 的每個 2-bit 層：P = 1、3、7、64、n/A，正向和反向，K_0 存的和推出的兩種，都和 `p2_layer0_ref`／`p2_layer2_ref` 逐位元相同。
- T3 極端情況：P = n/A（每個 piece 一個 block，seam 最多）；每類 source 最少的那一層（n=2048、8192 是 M = K = 4，只有整個類別的小 piece；n=1024、4096 是 M = 8）。
- T4 sign step（含指數為 0 時跳過的規則）、每個 CMux 層、P2 的奇數 1-bit 層（位移 2^(ℓ_pos−1)）：P = 1、2、3、7、64 個列範圍，正向和反向，和參照實作逐位元相同。
- T5 `finalize_ntt` 和 `keySwitching`：owner 數 1、2、3、4、7（7 整除不了 n 和 N），正向和反向，以及不帶 context，在 q 和升高的 Q′（2^28 的表中質數，預設 gadget）各一次：和 `finalize_ntt_ref`／`keySwitching_ref` 相同，也和原本的逐項取模版本（`[extKS]` 的 `reference_key_switch`）相同。
- T2、T4、T5 的每個情況在同一個 context 上跑兩次：第一次是新的 context（同時把它配置成這個情況需要的大小），第二次之前把 context 裡所有的工作列、P2 列、seam 列、key switch 的累加列和部分和、finalize 列都填上固定的值 0x0F0F0F0F0F0F0F0F（< 2^60，加錯了也不超出 reducer 的輸入上限），CMux 的輸出列也一樣。兩次都要和參照實作逐位元相同。新的 context 的列都是 0，一列的第一個貢獻該「指定」卻寫成「累加」時，在那裡結果仍然正確；`ctx0` 和多執行緒用的 context 會留著上一層、上一次 bootstrap 的值，那時才會算錯（審查時發現：這樣改壞 seam 的程式，序列 build 原本測不到）。

**驗證（第一部分，程式是 89ff15f，開發機，序列 build）[M]：**
- TEST（全部群組）全部通過：n=2048 VAR8 P2 104 項、n=8192 VAR8 P2（有奇數 1-bit 層）107 項、n=2048 VAR8 P0（沒有 `ENABLE_P2`）104 項、n=2048 VAR8 P2 加 `P2_DERIVE_K0` 104 項、n=2048 升高模數的 preset（`-DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8`）105 項。`NTRU_TESTS=threads` 在 n=1024、4096 是 17、21 項，也全部通過。
- 逐位元（`scripts/bitid.sh check`，R4-1 的 golden `S1_7010691.txt`）：quick 矩陣 10 組全部 PASS；full 矩陣裡這一步碰到的路徑（n=8192 VAR8 P2、n=2048 VAR8 P0、n=4096 K_0 推導、n=8192 升高模數、n=2048 LEGACY、n=4096 對等設定）11 組也全部 PASS。這 21 組都沒有改變、缺少或新增的行。
- 整份報表和 7010691 比（同樣 `FIXED_SEED=7`，上面 21 組）：只有計時的數字不同，這一部分沒有新增任何報表行。native n=1024（key switch 不帶 context）的密文雜湊也和 7010691 相同。
- Profile build（`ENABLE_PROFILE`，n=2048 VAR8，P2 和 P0）：external product 數，以及每個 message 的 transform、乘加、分解次數，都和 7010691 相同。
- 測試抓不抓得到錯（在 repository 外的副本裡故意改壞）：fix-up 不加前一個 piece 的 tail 時，T2 中有 seam 的 8 項全部失敗（第一個不同出現在 P = 3），沒有 seam 的 T3 和其他項照樣通過；key switch 合併時漏掉最後一個 owner 時，T5 的 4 項全部失敗。改回原本的程式後 `[threads]` 的 19 項全部通過。
- 速度：這一部分只把狀態搬進 context、改變迴圈的切法；每層多出的只有幾個比較和一次 plan 查詢，每次 bootstrap 則少了 acc、buf 和 finalize 列的配置與清零。和 7010691 的計時比較在第二部分之後的計時階段做（這裡同時有其他工作在跑，所以不計時）；結果見本節最後的「VM 計時 [M]」：序列 build 反而快了約 15%，因為工作區改成 64-byte 對齊。

**第二部分：OpenMP 執行期。**

選項（和其他選項一樣只在傳入的那次 cmake 有效，cmake 檢查並在 STATUS 印出 `Threads: ...`）：
- `THREADS=k`（1–1024，預設 1）：
  - 1 是序列 build：不用 OpenMP，程式就是第一部分的序列程式。
  - k ≥ 2：`find_package(OpenMP)`，`ntru_lib` 和 `ntru_bench` 都用 OpenMP 編譯（GCC 是 `-fopenmp`，連 libgomp），定義 `NTRU_THREADS=k`，每次 bootstrap 預設用 k 個執行緒。找不到 OpenMP 時 cmake 報錯，訊息寫出 GCC 要 libgomp、Clang 要 libomp。
  - 格式不對（0、04、abc、1025 等）報錯。
  - 警告：k 超過這台機器的 logical CPU 數（執行緒等待時會空轉，超額時很慢）；`LEGACY_BOOTSTRAP`（原本的 blind rotation 維持序列，只有最後的 external key switch 用多執行緒）；native 參數組（維持序列）；`ENABLE_PROFILE`（profile 的計數器不是 thread-safe，profile build 的 bootstrap 一律只用一個執行緒）。
- `BENCH_THREADS=t1,t2,...`（不設）：BOOTSTRAP 在原本的計時與驗證之後，用同一組金鑰、同一個輸入，對每個列出的執行緒數計時（見下面「怎麼量速度」）。每個值 1–1024。沒有 `THREADS` ≥ 2、或和 `ENABLE_PROFILE` 一起用時報錯（每個值都只會量到一個執行緒）；`SELECTED_FUNC` 不是 BOOTSTRAP、或是 native 參數組時只警告，不會跑。
- 沒有吞吐量模式的選項（設計裡的 `BENCH_MODE=THROUGHPUT`，依 critique_feasibility 第 5、8 節拿掉）：同時做幾個獨立 bootstrap 的吞吐量，用幾個獨立的 process 量（見下）。

執行時（OpenMP build；環境變數）：
- `OMP_NUM_THREADS=k` 優先於 `THREADS`（OpenMP 的一般規則；`4,2` 這種列表取第一個值）。不是正整數時忽略（libgomp 也忽略它），報表寫出被忽略。程式裡的 `set_threads(T)` 是明確指定，不受它影響（`BENCH_THREADS` 用這個）。
- `NTRU_THREAD_SCHED=dynamic|static`（不分大小寫，預設 dynamic），其他值報錯：
  - dynamic：P2 的每一層切給 4T 個 owner，每個執行緒做完一個 owner 再拿下一個（`omp for schedule(dynamic,1)`）。以列為單位的階段（P0 的 sign step 和 CMux 層、P2 的奇數 1-bit 層、finalize 的列）每 16 列一塊，同樣做完再拿：繞回的 CMux 列（多一次 `ksk_aut` 的 external product）和機器的抖動就被吸收掉。
  - static：每層 T 個 owner，每個執行緒一個（一段連續的範圍）。
  - 兩種排程算出來的每個 piece、每一列都相同，只是誰算的不同；design_threads 在這台 VM 上量到 dynamic 比較快（第 0、5.1 節 [M]）。
- `OMP_PROC_BIND`、`OMP_PLACES`：照 OpenMP 的定義綁定執行緒，量速度時建議 `OMP_PROC_BIND=close OMP_PLACES=cores`。報表印出這兩個變數、`OMP_WAIT_POLICY` 和 affinity mask 的 CPU 數；實際的 team 比 CPU 多時印紅字警告（可以試 `OMP_WAIT_POLICY=passive`）。
- `OMP_THREAD_LIMIT`、`OMP_DYNAMIC`（以及巢狀區域）可能讓 OpenMP 給的 team 比要求的 T 小；工作照樣依實際的 team 分配（R7），輸出不變，報表寫出實際的 team（見下面的報表）。
- 序列 build 一律 1 個執行緒，不看這些變數（報表註明 `OMP_NUM_THREADS`、`NTRU_THREAD_SCHED` 被忽略）；profile build 也是 1 個執行緒。`set_threads()` 在這兩種 build 一律變成 1，其他 build 限制在 1–1024。

平行區域（每個階段一個；檢查、工作區與 seam 列的配置、plan 的查詢都在進入之前，序列地做）：
- P2 的每一層（`run_layer`）：owner 依排程分給**實際**的 team（`omp_get_num_threads()`），各用自己執行緒的工作區算它的 piece。plan 有 split piece 時，一個 barrier 之後做 seam 的 fix-up（owner 依序輪流分給各執行緒；fix-up 只讀 barrier 之前完成的 seam 列，只寫沒有 piece 會寫的列）。
- 以列為單位的階段：P0 的 sign step（原位）、每個 CMux 層（out of place）、P2 的奇數 1-bit 層、finalize 的列（INTT、加 offset、modulus switch）。
- External key switch：T 個 owner（每個執行緒一個，各是 index i < N 的一段連續範圍）。每個 owner 的乘積累加進執行它的執行緒工作區裡的延後取模累加列，取模後是這個 owner 的部分和。區域結束後，部分和依 owner 的順序 mod q_ks 相加（序列），升高模式再做 Q′ → q（序列）。
- 初始化：acc 和 buf 改成不清零的 64-byte 對齊配置（`par::RawArray`）。acc 的 test vector 列由各執行緒依連續範圍寫入，所以每一頁第一次被碰到時就分散在各執行緒（first touch；這台 VM 只有一個 NUMA node，所以只在多 socket 的機器上有差 [Inf]）；buf 第一次由 1-bit 層平行寫入。
- 留在序列的：F → f_s 的 key switch、`scale_to_exponent`、部分和的合併、LEGACY 的 blind rotation、native scheme、產生金鑰、FAILURE_PROBABILITY 的試驗迴圈（每次試驗裡的 bootstrap 用多執行緒）。這些在 n=2048 不到一次 bootstrap 的 1%（design_threads 5.11 [Mod]）。

為什麼多執行緒也逐位元相同：第一部分的部分和引理，加上 R1–R8 在程式裡的對應：
- R1、R2：每個區域裡，每一列只有一個寫入者（它的 owner，或 fix-up 時的那個 split piece），整列由同一段程式處理。
- R3：沒有跨執行緒的浮點或原子歸約；key switch 的部分和在區域之後依 owner 順序相加。
- R4：每個取樣器第一行呼叫 `par::assert_serial()`：OpenMP build 在平行區域裡呼叫取樣器時印出錯誤並 abort（這是程式錯誤，不是執行時的狀況）。
- R5：金鑰、表、輸入的 accumulator 都只用 const 的方式讀（第一部分）。
- R6：區域裡丟出的例外由丟出它的執行緒接住，存進它自己的 `std::exception_ptr` 槽；區域結束後重新丟出 thread id 最小的那個，不會讓 OpenMP 呼叫 `std::terminate`。設定檢查都在區域之前，所以這只是保險。
- R7：工作依實際的 team 分配：巢狀區域、`OMP_THREAD_LIMIT`、`OMP_DYNAMIC` 都可能給比要求少的執行緒，這時少的執行緒就多做幾個 owner。
- R8：排程只改變誰算哪個 owner，每個 piece、每一列的算法都相同。
- 所以 `CIPHERTEXT_HASH`、`FAILURE_HASH` 和每一行 `BITID` 都和執行緒數、排程、時間無關；這一部分沒有新增任何 `BITID` 行（threads 的報表行和計時行都不是 `BITID` 行），`THREADS=4` 的 build 拿序列 build 的 golden 檔比對時每一行都相同。

報表：
- BOOTSTRAP 和 FAILURE_PROBABILITY 的參數報表多兩行 `threads:`，例如 n=2048 VAR8 P2、4 個執行緒：
  ```
    threads: 4 (OMP_NUM_THREADS=4 (overrides THREADS=4)), schedule dynamic (NTRU_THREAD_SCHED unset): P2 layers in 16 owners (4 per thread, dealt one at a time): pieces per layer 16/16/16/32, split 16/16/16/0; rows in chunks of 16 dealt one at a time; external key switch in 4 index ranges
      OMP_PROC_BIND unset, OMP_PLACES unset, OMP_WAIT_POLICY unset, affinity 4 CPUs; context: workspaces 4 x 0.34 MiB, arrays 32.06 MiB, seams 0.75 MiB
  ```
  序列 build 是 `threads: 1 (serial build: THREADS=1, no OpenMP): one owner: every P2 layer runs whole classes (the serial loop)`，加上同樣的第二行。報表印出之前先把 context 配置好（`prepare_context()`：工作區、陣列、finalize 列、部分和、各層的 plan 和 seam 列），所以之後的 bootstrap 不再配置記憶體。
- 印第一行之前先開一個空的平行區域，看 OpenMP 現在給 T 個執行緒的區域多大的 team。比 T 小時，第一行在來源後面註明，例如 `threads: 4 (OMP_NUM_THREADS=4 (overrides THREADS=4); OpenMP gives a region of 4 threads a team of 2 here (OMP_THREAD_LIMIT=2, OMP_DYNAMIC unset): the work is dealt over the actual team), schedule dynamic ...`，CPU 不夠的警告也用實際的 team。`OMP_DYNAMIC=true` 時 team 隨機器的負載變，這只是印報表那一刻的值。
- BOOTSTRAP 的計時表多三行：`Throughput`（每秒 message 數 = n × 次數 ÷ 時間）、`Core-time / msg`（T × latency ÷ n；和別人單執行緒的結果比，要用這一個）、`CPU time / msg`（整個 process 的 CPU 時間 ÷ (n × 次數)，包含等待中的執行緒）。Core-time 的 T 是計時的那幾次 bootstrap 裡 OpenMP 實際給過的最大 team（`BootContext::max_team`）；和要求的 T 不同時寫成 `T = 2 threads: the largest team OpenMP gave, 4 asked for`。
- `ENABLE_MEMORY_CHECK` 多印 context 的工作區、陣列和 seam 的位元組數。

怎麼量速度：
```bash
cmake -S . -B build -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DTHREADS=4 -DBENCH_THREADS=1,2,3,4 \
      -DBENCH_ITERS=20 -DSELECTED_FUNC=BOOTSTRAP && make -C build -j4
OMP_PROC_BIND=close OMP_PLACES=cores NTRU_THREAD_SCHED=dynamic ./build/ntru_bench
OMP_PROC_BIND=close OMP_PLACES=cores NTRU_THREAD_SCHED=static  ./build/ntru_bench
```
- 一個 process、同一組金鑰和輸入。每一輪依列出的順序把每個執行緒數各跑一次，共 `BENCH_ITERS` 輪（交錯著跑，機器負載的變化平均分到每個執行緒數）；開始計時之前，先把每個執行緒數的 context 配置好。
- 每個執行緒數一列：latency 的平均、標準差、最小、最大，amortized（latency ÷ n），每秒 message 數，core-time（T × latency ÷ n），對 T = 1（清單裡沒有 1 時對第一個值）的加速和效率；OpenMP 實際給的 team 比 T 小時，在 T 後面的括號裡註明，core-time 和效率也用實際的 team 算。
- 最後一行 `ciphertexts identical across thread counts: yes (hash ... = CIPHERTEXT_HASH, ... bootstraps)`：每一次的輸出都和這次執行的 `CIPHERTEXT_HASH` 比；不同時印紅字 `NO` 和不同的那幾次。
- 吞吐量（同時做幾個獨立的 bootstrap）：同時跑幾個單執行緒的 process，每個用 `taskset -c <core>` 綁一個 core；每個 process 有自己的金鑰和陣列（n=2048 每個約 0.1–0.2 GiB [Mod]）。設計在這台 VM 上量到 4 個 process 時每個的效率是 0.88–0.98（n=2048）、0.95–0.99（n=8192）[M, design_threads 第 0 節]。
- **論文的主要比較仍是單執行緒的列**（`docs/COMPARISON.md` 第 9 節的規則）。多執行緒的數字另外列表，寫明 T、排程、綁定方式，並報 core-time per message；多執行緒的 amortized 時間不能直接和別人單執行緒的數字比。
- 開發 VM 的數字只是這台 VM 的 [M]，論文用的數字只能來自 c8a（第 7 節）。
- 加速只能在沒有其他工作的機器上量：先確認沒有其他 process 在用 CPU，不能只看 1 分鐘的 load average。`OMP_WAIT_POLICY` 沒設時，libgomp 的執行緒在每個 barrier 先空轉等待（執行緒數超過 CPU 數時才縮短空轉）；機器上還有其他工作時，空轉的執行緒和那些工作搶 CPU，T = 4 可能比 T = 2、甚至 T = 1 還慢。審查時在 1 分鐘 load 6–9 的這台 VM 上量到：n=2048 VAR8 P2、`BENCH_ITERS=2` 的 T = 4 對 T = 1 只有 ×0.77，`OMP_WAIT_POLICY=passive` 時 ×1.25；同一個 build 在空閒時是 ×3.45 [M]。所以共用、可能有其他負載的機器用 `OMP_WAIT_POLICY=passive`，並在紀錄裡寫明（報表的第二行 `threads:` 印出它）；要報的加速用空閒機器上的預設值量。

測試（第二部分新增；第 4 節的 `[threads]`）：
- OpenMP build 的 T2、T4、T5 另外用真的 team 重跑：T = 2、3、4 個執行緒，dynamic 和 static，預設的 owner 數和指定的 7 個 owner，以及 T = 4 配 n/A（T2）或 64（T4、T5）個 owner、反向。每一行寫出實際 team 的最大值；項數不變。
- T6（OpenMP build；序列 build 印一行略過）：用 T = 1、T = 4 dynamic、T = 4 static 三個 context 跑整個 bootstrap，密文雜湊都相同，T = 1 的輸出解密正確：NAND 的 P0、P2 路徑（測試主要的那組金鑰），以及 p = 4 查表、two keys、key switch 在 Q′（2^28 的表中質數，預設 gadget，σ_e = 8）的 P0、P2 路徑。
- T8：`set_threads(4)`、`(0)`、`(5000)` 在序列和 profile build 都是 1，OpenMP build 是 4、1、1024。工作區（審查後加的一項）：公開的 `ep_ntt(out, d_hat, key, g)` 拿到比 `gadget_Q`、`gadget_aut` 長的 gadget（15 位，gadget 的上限）時，把執行緒 0 的 digit 列配置到夠用，digit 和輸出都等於直接分解的結果；digit 列放不下 gadget 的工作區會被拒絕（`decompose_ntt` 丟例外，不會寫到列外面）。OpenMP build 另外在 2 個執行緒的外層平行區域裡（`omp_set_max_active_levels(1)`：巢狀區域實際只有 1 個執行緒，要求的是 4 個）跑 2-bit 層和 sign step，和參照實作逐位元相同。
- T9：在每個 piece 都丟例外的 hook：區域結束後重新丟出 thread id 最小的執行緒的例外（static 排程和單執行緒時是 thread 0），沒有 terminate；拿掉 hook 之後同一個 context 照常算出相同的結果。序列 build 用模擬的 7 個 owner，OpenMP build 另外用 T = 4 dynamic、static，以及 T = 3 static 配 7 個 owner、反向。
- 項數：每個 build 多 T8、T9 兩項（審查後 T8 再加工作區一項）；OpenMP build 再多 T6 四項和 T8 的巢狀區域一項。

`bitid.sh` 的多執行緒檢查（用法見 `scripts/README.md`）：多執行緒的 build 拿序列 build 的 golden 檔比，每一行都要相同：
```bash
scripts/bitid.sh check GOLDEN --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=4' --build B
scripts/bitid.sh check GOLDEN --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=1' --build B
scripts/bitid.sh check GOLDEN --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=4 NTRU_THREAD_SCHED=static' --build B
```
紀錄裡每次執行多一行註解 `# threads <名稱> <函式> <T> <排程>`（從報表的 `threads:` 行讀出），`record`／`check` 最後印出各種執行緒數和排程各有幾次執行，用來確認真的用了多執行緒；註解不參與比對。三次用同一個 build 目錄時 make 不會重新編譯。

**驗證（第二部分，程式是 c62417d，`bitid.sh` 是 b332c2e，開發機）[M]：**
- TEST（全部群組）：序列 build n=2048 VAR8 P2 106 項；`THREADS=4` 的 build（`OMP_NUM_THREADS=4` 和 `1`）n=2048 VAR8 P2 111／111 項、n=2048 VAR8 P0（沒有 `ENABLE_P2`）111／111 項、n=2048 升高模數的 preset 112／112 項、n=2048 `P2_DERIVE_K0` 111／111 項，全部通過。唯一的例外是 K_0 推導那組 `OMP_NUM_THREADS=1` 的第一次執行有一項失敗：`[lut]` p = 4 的 P0 路徑，輸出全部正確，但 RMS ÷ 模型 1.182，超出單一金鑰的門檻 0.8–1.15。那次新產生的金鑰本身雜訊偏高（同一組金鑰的 P2 路徑 1.092、串接 bootstrap 的 RMS 也比其他次高約 20%），原始路徑給出相同的密文，所以和多執行緒無關；TEST 的金鑰每次重新產生，重跑時是 1.005，全部通過（其他 8 次是 0.956–1.003）。`OMP_NUM_THREADS=4` 時 `[threads]` 每一行的實際 team 最大值都是 4；T8 的外層 team 是 2，兩個內層 team 都是 1。n=8192 VAR8 P2（有奇數 1-bit 層）的 `THREADS=4` build 另外跑 `NTRU_TESTS=threads`（`OMP_NUM_THREADS=4`），28 項全部通過，T6 的 P2 路徑經過奇數層；n=8192 的完整 TEST 留給驗證的步驟。
- 逐位元（`scripts/bitid.sh check S1_7010691.txt --quick`）：序列 build 10 組全部 PASS；`THREADS=4` 在 `OMP_NUM_THREADS=4`（記錄的 10 次執行都是 T=4 dynamic）和 `OMP_NUM_THREADS=1` 下也是 10 組全部 PASS；每一組都沒有改變、缺少或新增的行。
- 整份報表：序列 build 和 7010691 比（同樣 `FIXED_SEED=7`，quick 矩陣的 10 組），原有的每一行都按順序保留，只多出 `threads:` 兩行，BOOTSTRAP 另外多計時表的三行。`THREADS=4`（`OMP_NUM_THREADS=4`）和序列 build 比，只差 `threads:` 那兩行和 core-time 那行的 T。
- `BENCH_THREADS=1,2,3,4`、`BENCH_ITERS=2`（n=2048 VAR8 P2）：印出每個執行緒數一列的表，和 `ciphertexts identical across thread counts: yes`（8 次 bootstrap 的雜湊都等於 golden 的 `3a2d1604f8dc072b`）。
- 其他 build（n=2048，native 除外；`FIXED_SEED=7`，BOOTSTRAP；密文雜湊都和 golden 相同）：`THREADS=4` 加 `ENABLE_MEMORY_CHECK`（4 個執行緒的 context：工作區 4 × 0.344 MB、陣列 32.06 MB、seam 0.75 MB）；`THREADS=4` 加 `ENABLE_PROFILE`（報表 `threads: 1 (ENABLE_PROFILE: ...)`，external product 數和每個 message 的 transform、乘加、分解次數都和序列的 profile build 相同）；P0 加 `NTRU_THREAD_SCHED=static`；LEGACY；native n=1024（維持序列）。
- CMake：`THREADS` 是 0、04、abc、−2、1025，`BENCH_THREADS` 是 `1,,2`、`0,2`、`1 2`、`1,2000`，`BENCH_THREADS` 沒有 `THREADS` ≥ 2，`BENCH_THREADS` 加 `ENABLE_PROFILE`，以及找不到 OpenMP（`-DCMAKE_DISABLE_FIND_PACKAGE_OpenMP=TRUE`）時都報錯；超過 CPU 數、`LEGACY_BOOTSTRAP`、native、`ENABLE_PROFILE`、`BENCH_THREADS` 配 TEST／FAILURE_PROBABILITY／native 時警告；同一個 build 目錄重跑 cmake 不帶 `THREADS` 就回到序列 build（cache 裡沒有 `THREADS`）。序列 build 不連結 libgomp。`-Wall -Wextra` 下新程式沒有警告。
- 速度：這一部分驗證時，這台 4 vCPU 的 VM 上同時有其他測試在跑（load average 5–6），一個 4 執行緒的 bootstrap 每個執行緒只分到 20–30% 的 CPU（`top -H`），所以這裡量到的加速沒有意義（上面那次 `BENCH_THREADS`：T = 2 ×1.84、T = 4 ×1.23）。T = 4 的加速，以及序列 build 對 7010691 的速度，在計時階段於空閒的機器上量（見本節最後的「VM 計時 [M]」）。

**審查（9c03615）與修正（da6ff60）[M]：**

兩位驗證者（序列、多執行緒）和一位審查者檢查了 89ff15f–9c03615。驗證的結果：
- 逐位元（`S1_7010691.txt`，full 矩陣 51 組）：序列 build PASS（ee43944 和 9c03615 各一次）；`THREADS=4` 在 `OMP_NUM_THREADS=4`、`OMP_NUM_THREADS=1`、`OMP_NUM_THREADS=4 NTRU_THREAD_SCHED=static` 下各 51 組 PASS，每一行都和序列 build 的 golden 相同。整份報表：序列 build 只比 7010691 多出 `threads:` 兩行（BOOTSTRAP 另外多計時表的三行）；多執行緒的報表除了 `threads:` 兩行和計時的數字，和序列 build 逐行相同。
- `THREADS=4` 的完整 TEST：n=8192 VAR8 P2（`OMP_NUM_THREADS` 4／3／1）各 114 項、n=4096 升高模數的 preset（1／3／4）各 115 項，全部通過；序列 build 的 n=4096、8192 VAR8 P2 各 107 項全部通過。
- BOOTSTRAP（`FIXED_SEED=7`）：n=2048 VAR8 P2 在 T = 2、3、4、7 兩種排程各 10 次，再加 41 次其他的執行（`OMP_THREAD_LIMIT`、`OMP_DYNAMIC`、`OMP_PROC_BIND`／`OMP_PLACES`、T = 16／64／1024、`taskset`，以及 P0、升高模數、LEGACY、n=8192 的路徑），密文雜湊全部等於 golden（121 次）；FAILURE_PROBABILITY（n=2048 升高模數，`FAIL_KEYS=2 FAIL_TRIALS=8`）序列和 4 個執行緒的報表除了 `threads:` 兩行完全相同。ASan＋UBSan（`THREADS=4`）沒有報告。

找到的問題，以及 da6ff60 的處理：
1. **測試看不到 seam 的第一個貢獻寫錯**（中；序列驗證者和審查者）。T2／T3、T4、T5 每個情況都用新的 context，列都是 0：把 middle layer 一個 split piece 的 carry tail 從「指定」改成「累加」（在 repository 外的副本裡），序列 build 的 `[threads]` 21 項全部通過，`THREADS=4` 只有整個 bootstrap 的 T6 抓到。修正：每個情況在同一個 context 上跑兩次，第二次之前把工作列都填上舊值（見上面「測試 `[threads]`」）。之後 kernel（`LAST_TAIL` block）和 Stack A（K = 8 的 seam）兩步會改寫的正是這段程式。
2. **公開的 `ep_ntt`／`decompose_ntt` 拿比 `gadget_Q`、`gadget_aut` 長的 gadget 時寫到 digit 列外面**（低；序列驗證者和審查者）。7010691 是在 `decompose_ntt` 裡依 g 配置；9c03615 的 `prepare_ws` 只依 `gadget_Q`、`gadget_aut` 配置，ASan 報 heap-buffer-overflow（13 位的 gadget）。目前沒有程式傳別的 gadget，Stack A 的每層 gadget 會傳。修正：wrapper 依 g 配置執行緒 0 的 digit 列（`prepare_ws(ctx, L_other)`；R4-2 審查後是 `prepare_ws(ctx, &g)`，列數依 `g.fwd()`）；`decompose_ntt(ThreadWs&)` 在列放不下 gadget 時丟例外，不再寫到外面；T8 多一項檢查。同一個 ASan 程式在 da6ff60 沒有報告，輸出和 7010691 相同（out[0] = 2736561）。Stack A 加每層 gadget 時，`prepare_ws` 要依那些 gadget 裡最長的配置。
3. **報表和 core-time 用要求的執行緒數，不是 OpenMP 實際給的 team**（低；多執行緒驗證者和審查者）。`OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=2` 時只有 2 個執行緒在跑，報表卻寫 4 個，core-time 多算一倍，`BENCH_THREADS` 的 `4 (2)` 那一列效率是 0.48；`OMP_DYNAMIC=true` 在有負載時給 1–2 個執行緒，報表還印出 CPU 不夠的警告。修正見上面「報表」和「怎麼量速度」：同樣的執行改成印出 `OpenMP gives a region of 4 threads a team of 2 here`，core-time 用 T = 2，那一列的效率是 0.94；不再有錯的警告。密文雜湊不變。
4. **機器有其他負載時，預設的空轉等待讓 T ≤ CPU 數反而比較慢**（低；多執行緒驗證者；效能，不影響正確性）。見上面「怎麼量速度」的最後一點；報表多印 `OMP_WAIT_POLICY`。
5. **`[lut]` p = 4 的單一金鑰門檻偶爾失敗**（低；序列驗證者，既有的 P3-C 檢查）。這一步的驗證裡兩次（RMS ÷ 模型 1.170、1.182）。在 9c03615 的副本裡對 260 把新金鑰各算一次：RMS 多出來的部分是誤差的平均（q 上的 key switch 每把金鑰固定的偏移，R4-1），去掉平均之後的分散都在 0.92–1.11；唯一 RMS 超過 1.15 的金鑰（1.159）平均是 −0.60 σ、分散 0.99。模型只算變異數。修正：分散和平均分開檢查。R4 最後一步再改成相鄰 slot 的分散，平均和 slot 圖樣各有依模型的上限（第 4 節 `[lut]` 那一列）。
6. **參照實作和被測的程式共用 `helper.h` 的分解**（極小；序列驗證者）。這一步不是缺陷：迴圈本體逐字相同，bitid 也證明輸出不變；在上面「參照實作」那一段寫明共用了哪些函式，以及之後的步驟要怎麼保持參照實作獨立。
7. **T1 沒有 owner 比 block 多的 plan**（極小；序列驗證者）。dynamic 排程的 4T 在 `THREADS` 大時會超過 n/A；T1 加上 2n/A 和 4096 個 owner（23,256 個 plan，全部通過；序列驗證者另外窮舉 n = 2^10–2^14、P = 1..4100 的 122,820 個 plan，也全部通過）。

修正之後的驗證（da6ff60，開發機）：
- TEST（全部群組）n=2048 VAR8 P2：序列 build 107 項、`THREADS=4`（`OMP_NUM_THREADS=4`）112 項，全部通過；`[threads]` 在序列 build 22 項、`THREADS=4` 27 項（T2、T4、T5 的每一行都是「fresh and on stale rows」，真的 team 最大是 4）。n=8192 VAR8 P2 的 `THREADS=4` build，`NTRU_TESTS=threads`（`OMP_NUM_THREADS=4`）29 項全部通過（P 最多 2048 個 owner，T4 含奇數 1-bit 層）。
- 逐位元（`S1_7010691.txt`）：序列 build 的 quick 矩陣 10 組 PASS；`THREADS=4`、`OMP_NUM_THREADS=4` 的 full 矩陣 51 組 PASS（記錄的 51 次執行都是 T=4 dynamic），同一個 build 目錄再跑 quick 矩陣 10 組也 PASS（沒有重新編譯）；每一組都沒有改變、缺少或新增的行。序列 build 的整份報表和 7010691 比，原有的每一行都按順序保留，只多出 `threads:` 兩行（BOOTSTRAP 另外多計時表的三行）。
- 測試抓不抓得到錯（從目前的程式一次改壞一行，在 repository 外的副本裡，序列 build，`NTRU_TESTS=threads`）：沒改的 22 項全部通過；middle layer 的 carry tail 不指定（上面第 1 點那個）6 項失敗、wrapped tail 6 項、middle layer head（也影響 P = 1）8 項、第一層的 tail 2 項、第一層的 head 2 項、key switch 的累加列不清零 4 項、wrapper 不依 g 配置 1 項（T8）；拿掉 `decompose_ntt` 的檢查時 T8 寫進空的列，程式直接當掉，不會悄悄通過。
- 報表：同一個 n=2048 VAR8 P2 `THREADS=4` 的 BOOTSTRAP（`BENCH_THREADS=1,2,4`），`OMP_THREAD_LIMIT=2` 和 `OMP_NUM_THREADS=7 OMP_DYNAMIC=true` 時如第 3 點；`CIPHERTEXT_HASH` 都是 golden 的 `3a2d1604f8dc072b`。
- `-Wall -Wextra`：序列和 `THREADS=4` 的 TEST、BOOTSTRAP build 沒有新的警告。

**VM 計時 [M]**（這台 4 vCPU 的開發 VM，程式是 40678cc。下面是同一台 VM 上的加速和成對比值，不是論文數字：論文先報單執行緒的列；多執行緒另外列表，寫明 T、排程、綁定方式，並報 core-time per message。論文要用的數字只能來自 c8a，見第 7 節。）

- 方法：`-DTHREADS=4 -DBENCH_THREADS=1,2,3,4`，執行 `OMP_PROC_BIND=close OMP_PLACES=cores nice -n 10 ./ntru_bench`，`NTRU_THREAD_SCHED=dynamic` 和 `static` 各一次；沒有 `FIXED_SEED`（每個 process 用自己的金鑰）。量的時候機器上沒有其他工作：每次執行期間，其他程式平均只用 0.02–0.04 個 CPU（/proc/stat 的忙碌時間減掉這次執行自己的 CPU 時間）。加速和效率是同一個 process 裡對 T = 1 的比（同一組金鑰和輸入，各執行緒數輪流跑）。每次執行都印出 `ciphertexts identical across thread counts: yes`（20 或 12 次 bootstrap），解密都是 PASS。

| 設定（`BENCH_ITERS`） | 排程 | T = 1：latency（ms／message） | T = 2：加速（效率） | T = 3 | T = 4：latency（ms／message） | T = 4：加速（效率） | T = 4：core-time（ms／message） |
| --- | --- | --- | --- | --- | --- | --- | --- |
| n=2048 VAR8 P2，NAND（5） | dynamic | 5.28 s（2.580） | ×1.89（0.94） | ×2.77（0.92） | 1.46 s（0.713） | **×3.62（0.90）** | 2.851 |
|  | static | 5.31 s（2.593） | ×1.84（0.92） | ×2.72（0.91） | 1.49 s（0.728） | ×3.56（0.89） | 2.913 |
| n=8192 VAR8 P2，NAND，有奇數 1-bit 層（3） | dynamic | 17.00 s（2.075） | ×1.85（0.93） | ×2.77（0.92） | 4.81 s（0.587） | **×3.53（0.88）** | 2.350 |
|  | static | 17.24 s（2.104） | ×1.84（0.92） | ×2.69（0.90） | 4.81 s（0.587） | ×3.58（0.90） | 2.348 |
| n=2048 VAR8 P0，NAND（5） | dynamic | 8.06 s（3.938） | ×1.93（0.97） | ×2.93（0.98） | 2.02 s（0.987） | **×3.99（1.00）** | 3.947 |
|  | static | 8.12 s（3.963） | ×1.93（0.97） | ×2.80（0.93） | 2.11 s（1.030） | ×3.85（0.96） | 4.120 |
| n=2048 升高模數的 preset（5） | dynamic | 5.24 s（2.558） | ×1.83（0.92） | ×2.71（0.90） | 1.46 s（0.711） | **×3.60（0.90）** | 2.844 |
|  | static | 5.20 s（2.538） | ×1.80（0.90） | ×2.73（0.91） | 1.47 s（0.718） | ×3.54（0.88） | 2.871 |
| n=4096 升高模數的 preset（3） | dynamic | 8.96 s（2.187） | ×1.86（0.93） | ×2.70（0.90） | 2.50 s（0.610） | ×3.58（0.90） | 2.441 |
|  | static | 9.17 s（2.239） | ×1.80（0.90） | ×2.60（0.87） | 2.68 s（0.654） | ×3.43（0.86） | 2.614 |

- T = 4、dynamic 的加速：n=2048 P2 ×3.62、n=8192 P2 ×3.53、n=2048 P0 ×3.99、n=2048 升高模數 ×3.60，都在 ×3.0 以上（原型 ×3.50／×3.46／×3.72）。dynamic 和 static 的 T = 4 加速最多差 0.15，5 組中 4 組 dynamic 較高；兩者是不同的 process，綁定 core 時 static 也接近 dynamic。
- core-time：P2 的列在 T = 4 比 T = 1 多 10–13%（static 12–17%），多出來的是每層結束時等最慢的執行緒和 seam 的 fix-up [Inf]；P0 的列 dynamic 幾乎沒有多（+0.2%，static +4%；列之間沒有 seam）。
- 吞吐量（同時做幾個獨立的 bootstrap；沒有這個選項，用獨立的 process 量）：n=2048 升高模數的 preset，序列 build，4 個 process 同時跑，各用 `taskset -c` 綁一個 core，和單獨一個 process 交錯 3 輪：每個 process 的效率 0.970–1.003（中位數 0.985），合計 ×3.94（3.91–3.97）。同一個 preset 用一個 process、T = 4 是 ×3.60（效率 0.90），但 4 個 process 要 4 份金鑰和陣列（約 4 × 95 MiB；一個 process 用 T = 4 約 97 MiB [Mod]）。
- 序列 build 對 7010691（`taskset -c 2 nice -n 10`，AB／BA 交錯各 6 對，`BENCH_ITERS=3`；速度比 = t(7010691)／t(40678cc)）：n=2048 對等設定 ×1.154（1.144–1.190），n=2048 升高模數的 preset ×1.151（1.121–1.203），12 對都是 40678cc 比較快。
- 為什麼快了約 15%：7010691 的工作區（`ws_coeff`、`ws_dig`、`p2_ws` 等）是 `std::vector`，malloc 只保證 16-byte 對齊，落在 64-byte 邊界的哪個位置由每個 build 的配置順序決定。用 gdb 看 HEXL NTT 拿到的緩衝區（inverse NTT 的輸出列／digit 列的位址 mod 64）：7010691 的 n=2048 對等設定 48／16、n=2048 preset 48／32、n=8192 對等設定 0／0（剛好對齊）、n=8192 對等設定加 `TWO_KEY` 0／32、n=8192 preset 0／48，重跑幾次都一樣；40678cc 的 `ThreadWs` 都是 64-byte 對齊，這五個 build 都是 0／0。HEXL 的 NTT（N = 1024）在沒有對齊的緩衝區上慢 ×1.18–1.20（微基準：位址 mod 64 是 0、16、32、48 的四個緩衝區交錯量）。n=2048 對等設定的 profile（各 3 次）：計數完全相同，transform 段 ×0.840、乘加段 ×0.885、分解段 ×0.872，搬移段不變。
- R4-1 留下的問題（n=8192 兩把金鑰比一把慢）：40678cc 的序列 build，對等設定加 `TWO_KEY=ON` ÷ 對等設定是 ×0.985（0.974–1.004，4 對，`BENCH_ITERS=2`），差距不見了；同一天 7010691 的同一對是 ×1.107（1.097–1.117）。n=8192 的 preset ÷ 對等設定在 40678cc 是 ×0.982（0.966–1.026，4 對），和模型的 ×1.0 一致（R4-1 是 ×1.148）。所以那個差距來自工作區沒有對齊，不是 two-key 模式；第二輪「two-key 比較慢、計數相同」的 2%–16% 可能也是同一個原因 [Inf，那幾個 build 沒有重新檢查]。之後的步驟（kernel、Stack A）交給 HEXL 或乘加的緩衝區都要 64-byte 對齊，否則成對的比較會混進這個效應。
- 報表的兩個小問題（不影響輸出、`BITID` 行和雜湊）：
  - （R4-2 第二部分已修正，見第 3 節 R4-2「報表的 CPU 數」。）用 `OMP_PROC_BIND=close OMP_PLACES=cores` 時，`threads:` 第二行寫 `affinity 1 CPU`，並印出紅字 `WARNING: 4 threads on 1 CPU: oversubscribed threads are slow ...`。這個警告是錯的：`affinity_cpus()` 用 `sched_getaffinity(0)` 讀到的是主執行緒的 mask，而 libgomp 啟動時已經把主執行緒綁到第一個 place（一個 core）；同一批執行的 T = 4 是 ×3.5–4.0。
  - GCC 13 的 `OMP_DISPLAY_ENV=true` 對沒設的變數印出預設值（`OMP_NUM_THREADS = '1'`、`OMP_WAIT_POLICY = 'PASSIVE'`），實際上程式拿到 4 個執行緒（`omp_get_max_threads()`），等待方式也是先空轉；紀錄以報表的 `threads:` 行為準。

### R4-2 Kernel，第一部分：back end、CPU dispatch、不需逐層修正的 NTT（`include/kernels/`、`src/kernels/`、`include/NTRU.h`、`src/NTRU.cpp`、`main.cpp`、`include/Tests.h`、`CMakeLists.txt`、`scripts/bitid.sh`、`scripts/check_isa.sh`）

使用者的第 2 項（「Kernel：IFMA 乘加做 register blocking、不需逐層修正的 NTT。整體約快 1.3 倍」）分兩步做：
- 這一步（plan W2）：kernel 的架構與 CPU dispatch、不需逐層修正的 NTT engine（本節這一部分），以及 Q ≥ 2^26 的上限規劃（本節第二部分）。
- 下一步（plan W5）：register blocking 的乘加（MAC）、32-bit 的金鑰 panel、Python 的成本與大小模型。這一步把它要接的介面先定好：`include/kernels/Kernels.h` 宣告 plan 3.6 的 block 介面，`include/kernels/impl.h` 放它要用的取模方法（Split52、DoubleMullo，這一步先做單元測試）。

沒有新選項時（`KERNELS` 預設 `HEXL`，`NTRU_KERNELS` 沒設），程式走 40678cc 的路徑：金鑰、密文和報表原有的每一行都相同，只多一行 `kernels:`（驗證見本部分最後）。

**Back end。**

| back end | accumulator ring 的 NTT（N = 1024） | 乘加（b 部分起；上限不成立的層型走 `helper.h`） | CPU |
| --- | --- | --- | --- |
| `hexl` | HEXL | `helper.h`（40678cc 的參照程式） | 任何 |
| `scalar` | HEXL（scalar 一直用 HEXL 的 NTT，design_kernels 6.1） | SCALAR 的 block（`uint64_t` 迴圈，scalar 取模） | 任何 |
| `avx512` | U32 engine | U32 + DoubleMullo 的 block | AVX-512 F/DQ/VL |
| `ifma` | IFMA52 engine | IFMA52 + Split52 的 block；IFMA52 的乘積被拒絕的 Q（≥ 2^26）用 U32 + Split52 | 再加 AVX-512 IFMA |
| `auto` | CPU 有的最寬的一個：`ifma`，否則 `avx512`，否則 `scalar`（不一定最快：沒有 AVX-512 的 CPU 上是 `scalar`，它的 block 比 `hexl` 的乘加慢，見 b 部分） | | |

- `-DKERNELS=HEXL|AUTO|IFMA|AVX512|SCALAR`（預設 `HEXL`）：build 的預設 back end。和其他選項一樣只在傳入的那次 cmake 有效，值不對時報錯。編譯器不接受 `-mavx512f -mavx512dq -mavx512vl -mavx512ifma`（`check_cxx_compiler_flag`）時不編 IFMA 的 kernel，`KERNELS=IFMA` 報錯（AVX-512 F/DQ/VL 和 `KERNELS=AVX512` 也一樣）；配 `LEGACY_BOOTSTRAP` 時警告（原本的 blind rotation 不用 kernel）。STATUS 的 `Blind rotation:` 那一行印出 `KERNELS` 和編進來的 kernel TU。
- `NTRU_KERNELS=hexl|scalar|avx512|ifma|auto`（環境變數，不分大小寫）：執行時優先於 build 的預設。只在產生金鑰之前讀一次（第一個 `AmortizedScheme` 建構時）；其他值報錯並 exit 1。
- 指定一個 CPU 沒有的 back end，例如沒有 IFMA 的 CPU 上 `NTRU_KERNELS=ifma`，印出原因並 exit 1，絕不偷偷換成別的。`auto` 選 CPU 有的最寬的一個（`ifma`，否則 `avx512`，否則 `scalar`），報表寫出選了什麼、為什麼。
- CPU 的能力用 CPUID 加 XGETBV 判斷（作業系統有沒有開 AVX-512 的狀態，和 HEXL 用的 cpu_features 相同）。`HEXL_DISABLE_AVX512IFMA`、`HEXL_DISABLE_AVX512DQ` 照 HEXL 的讀法（有設就算，不看值；後者也停用 IFMA）：CPU 被當成沒有 IFMA、沒有 AVX-512。所以 `auto` 在 `HEXL_DISABLE_AVX512IFMA=1` 時選 `avx512`、在 `HEXL_DISABLE_AVX512DQ=1` 時選 `scalar`，指定被停用的 back end 是錯誤；以前「關掉 IFMA」的實驗照舊有意義（HEXL 和 kernel 都當成沒有 IFMA 的 CPU）。
- 程式裡：`AmortizedScheme::set_kernels(kern::Backend)` 在 `gen_sk_key()` 之前可以換 back end（測試用），之後丟例外（下一步的金鑰格式會跟著 back end）。`kernel_plan()` 傳回 plan，`acc_engine()` 傳回 engine（`hexl`、`scalar` 是 null）。

**報表。** BOOTSTRAP 和 FAILURE_PROBABILITY 的參數報表在 `threads:` 兩行之後、TEST 在開頭的 `Tests:` 之後，多一行 `kernels:`。例如 n=2048 VAR8 P2、`NTRU_KERNELS=auto`（實際是一行，這裡斷開）：
```
  kernels: ifma (requested auto by NTRU_KERNELS=auto: the CPU has AVX-512 IFMA) | CPU avx512f/dq/vl/ifma,
    HEXL_DISABLE_AVX512IFMA unset, HEXL_DISABLE_AVX512DQ unset | NTT IFMA52 engine (HEXL's tables, no per-stage
    correction): forward CANON, inverse 0 sum-path reductions; U32 inverse plan: 1 (after stage 6) | MAC helper.h
    (u32 products, LazyReducer) | bounds at Q=25417729 (2^24.599), D=4, K=4: NTT IFMA52 forward 21Q<2^52 yes; ...
```
- 內容：解析出的 back end；要求的 back end 和它的來源（`KERNELS=HEXL (build default)`、`NTRU_KERNELS=...` 或 `set_kernels(...)`）；`auto` 的理由；CPU 的 AVX-512 旗標和兩個 `HEXL_DISABLE_*`；NTT engine、forward 的輸出模式、inverse 的 reduction，以及 U32 的 inverse 規劃（不論用哪個 back end 都印）；乘加的路徑；design_kernels 第 7 節每一個上限在這個 Q 和 gadget 下的判斷（不等式和 yes／NO）。
- 某個元件的上限在這個 Q 不成立時，那個元件改用 HEXL，這一行寫出原因，例如 Q = 536,881,153（2^29）時的 `avx512`：`NTT HEXL (U32 engine refused at Q = 536881153 (forward: 21 Q < 2^32 fails (21 Q = 11274504213)): HEXL's NTT runs)`（審查後寫出起作用的 21Q；以前寫 19Q，那時兩個都不成立）。
- 這是報表行，不是 `BITID` 行：沒有任何 `BITID`、`CIPHERTEXT_HASH`、`FAILURE_HASH` 行和 back end 有關。`LEGACY_BOOTSTRAP` build 的這一行最後註明沒有用到 kernel。`scripts/bitid.sh` 從這一行記下每次執行實際用的 back end（`scripts/README.md`「Kernel back end 的檢查」）。

**為什麼每個 back end 都逐位元相同**（design_kernels 第 3 節）：
- 儲存的不變量：kernel 呼叫之間存下來的值（accumulator 列、金鑰、test vector、digit 列）都是 [0, Q) 的標準剩餘，和以前一樣；超過 Q 的值只出現在一次呼叫的內部。
- 引理 U：兩個實作算同一個 x ↦ M·x mod Q，又都傳回 [0, Q) 的值，結果就相同（標準剩餘唯一）[P]。
- 引理 M：engine 從同一個 HEXL `NTT` 物件複製 `GetRootOfUnityPowers()`、`GetInvRootOfUnityPowers()`，走同一個網路：forward 是 Cooley–Tukey，m 組的 stage 第 i 組用 W[m+i]；inverse 是 Gentleman–Sande，每個 stage 用連續的 twiddle，最後一個 stage 和 HEXL 一樣把和乘 N⁻¹、差乘 W_last·N⁻¹。所以是同一個線性映射。一個線性映射由它在基底上的值決定，測試對全部 2N 個單位向量（值 1 和 Q−1）和 HEXL 比，把映射釘住；以後 HEXL 換了 root 的選法也會被抓到。
- 引理 S（Shoup 乘法）：w < Q、w′ = ⌊w·2^β/Q⌋、y < 2^β 時，q̂ = ⌊w′y/2^β⌋ 滿足 wy/Q − 2 < q̂ ≤ wy/Q，所以 T = wy − q̂Q ∈ [0, 2Q) [P]。IFMA52（β = 52）的 q̂ 是 `vpmadd52huq(w′, y)`，T = (lo52(wy) + lo52(q̂(2^52 − Q))) mod 2^52，因為 0 ≤ T < 2^52 所以精確；U32（β = 32）用 `vpmuludq`（每個 lane 的低 32 bit），T = wy − q̂Q 在 64 bit 裡算。Barrett 同理：R = ⌊2^β/Q⌋，x < 2^β 時 x − ⌊xR/2^β⌋Q ∈ [0, 2Q)。
- 所以只要下面的上限成立（每個被乘數、每個 Barrett 的輸入都 < 2^β），而且 CANON 和 inverse 的輸出是標準剩餘，engine 的輸出就和 HEXL `ComputeForward`、`ComputeInverse(., ., 1, 1)` 逐位元相同。乘加這一步還是 `helper.h` 的，沒有變。

**NTT engine**（`kern::AccNtt`，accumulator ring，N = 1024；原型 design_kernels 的 `smallntt.h`，這一步重寫成 aligned／unaligned、in place／out of place 都可以，並加上輸出模式）：
- Forward：Cooley–Tukey，butterfly (X, Y) ↦ (X + T, X + 2Q − T)，T = W·Y mod Q ∈ [0, 2Q)，X 不修正。輸入是標準剩餘，第 s 個 stage 之後的值 < (1 + 2s)Q，所以第 10 個 stage 的被乘數 < 19Q，原始輸出 < 21Q [P]。要 19Q < 2^β，以及最後的 Barrett 要 21Q < 2^β：IFMA52 是 Q < 2^47.6；U32 是 Q < 2^27.6（21Q < 2^32，Q ≤ 204,522,252）。
- 輸出模式（`kern::FwdMode`）：CANON（Barrett 加一次 min，[0, Q)，就是 HEXL 的 `(1, 1)`）、TWO_Q（只做 Barrett，[0, 2Q)）、RAW（不取模，< 21Q）。每個模式的輸出都 ≡ NTT mod Q 且在上限以下。這一步只用 CANON；TWO_Q、RAW 留給下一步的乘加（在它的上限允許的地方），測試已經檢查它們。HEXL 那條路徑的 TWO_Q 給 `(1, 1)`、RAW 給 `(1, 4)`（< 4Q），也符合這兩個模式的約定。
- Inverse：Gentleman–Sande，butterfly (X, Y) ↦ (X + Y, W·(X − Y + cQ) mod Q)。進入第 s 個 stage 的值 < b_s·Q（b_0 = 1），c_s 是 ≥ b_s 的 2 的冪次，所以 X − Y + c_sQ ∈ (0, 2c_sQ)；乘的那一邊回到 [0, 2Q)，加的那一邊加倍：b_{s+1} = max(2b_s, 2)。每個 stage 要 2c_sQ < 2^β 和 2b_sQ < 2^β [P]。規劃器：下一個 stage 會違反時，在這個 stage 之後把加的那一邊用 Barrett 降到 [0, 2Q)。IFMA52 在 2^10·Q < 2^52（Q < 2^42）時一次都不用；U32 在論文的 Q 是 0 次，VAR2／VAR4／VAR8 各 1 次（stage 8／7／6 之後），108,986,369 和 203,274,241 各 2 次（stage 4、8 和 3、6 之後）[M，和原型相同]。最後一個 stage 把 N⁻¹、W_last·N⁻¹ 併進去再減一次 Q：輸出一律是標準剩餘（分解和 modulus switch 需要）。
- 上限不成立時 engine 拒絕（`kern::BoundError`，訊息寫出違反的不等式），dispatcher 改用 HEXL 的 NTT，`kernels:` 行寫出原因（見上面的例子）；N ≠ 1024 也一樣。
- 表格在 scheme 設定時（在任何平行區域之前）從 HEXL 的 engine 複製，之後只讀：`forward()`、`inverse()` 是 const，只寫給它的列，任何執行緒都可以呼叫（R4-5 的規則）。workspace 和 accumulator 的列是 64-byte 對齊的，engine 用 aligned 的 load／store；`Poly` 的列（finalize 用的 `w.fin`）沒有對齊，engine 改用 unaligned 的（依指標在執行時判斷，所以對齊不會退步）。

**接進 bootstrap 的地方：**
- `decompose_ntt_to(d_hat, g, ThreadWs&, dig_out, FwdMode = CANON)`（plan 3.5）是分解的本體：1 次 INTT、分解、`g.fwd()` 次 forward NTT，digit 列寫進 `dig_out`。有 engine 時用 engine，沒有時就是 40678cc 的 HEXL 呼叫（同樣的參數、同樣的順序）。原本的 `decompose_ntt(ThreadWs&, ...)` 變成它的 wrapper；P0 的 sign step 和 CMux 層、P2 的每一層、奇數的 1-bit 層都經過它。
- `finalize_ntt` 每一列的 INTT 也走 engine。
- 不變的：LEGACY 路徑、產生金鑰、`make_lut`、加密、external key switch（n 點的 NTT）、測試自己的 HEXL 呼叫。參照實作（`src/P2_ref.cpp`）有自己的 `decompose_ntt_ref`、`finalize_ntt_ref`，直接呼叫 HEXL，所以它們仍是獨立的逐位元基準；這一步沒有改它們用到的 `helper.h` 函式（R4-5 的說明）。
- Profile：engine 的呼叫在同樣的 `PROF_COUNT_*`、`PROF_SEG(SEG_NTT)` 裡，計數不變，transform 段就是 engine 的時間。

**程式的組成**（design_kernels 6.3）：
- `include/kernels/Kernels.h`：`Backend`、`Caps detect()`、`FwdMode`、`Plan make_plan(...)`（每個元件用哪個 engine、每一個上限的判斷和不等式、報表行）、`AccNtt`、取模的常數，以及下一步要實作的 block 介面（plan 3.6：`scatter_block`、`split_block`、`single_block` 的 mode 和參數；b 部分把它移到 `abi.h`，kernel TU 才能用，見本節 b 部分）。
- `include/kernels/Bounds.h`：所有上限的不等式，用 128-bit 整數精確地算，沒有其他相依；規劃器、engine 和測試都用它。
- `include/kernels/impl.h`：template（IFMA52 和 U32 的算術、Shoup 與 Barrett、`AccNtt<Arith>`、design_kernels 5.2 的 Split52 和 DoubleMullo）。
- `src/kernels/scalar.cpp`、`avx512.cpp`、`ifma.cpp`：各自在自己的 namespace（`kern::scalar`、`kern::avx512`、`kern::ifma`）裡 instantiate `impl.h`，只 export 一張函式表（`include/kernels/abi.h`）。b 部分加了第四個 kernel TU `ifma_u32.cpp`（ifma back end 的 U32 block，用 ifma 的編譯選項，namespace 也是 `kern::ifma`）：它沒有 `table()`，只匯出一個 `constinit` 的 `kern::ifma::blocks_u32`，ifma 的表存它的位址。編譯選項各自設定：scalar 是 `-O3 -fno-lto -mno-avx512f`；avx512 是 `-mavx512f -mavx512dq -mavx512vl -mno-avx512ifma -mprefer-vector-width=512 -O3 -fno-lto`；ifma 再加 `-mavx512ifma`，只在編譯器接受時才編。這些檔案是一個沒有 IPO／LTO、也沒有 `-march=native` 的 object library（`ntru_kern`），連進 `ntru_lib`（`ntru_lib` 用 `-flto` 編譯）。
- ODR 規則：kernel TU 不用 STL，也不用和其他 TU 共用的 inline 函式或 template；`impl.h` 的內容都在各 TU 自己的匿名 namespace 裡（internal linkage），每個 kernel TU 只有一個全域符號：`table()`（`ifma_u32.cpp` 是 `kern::ifma::blocks_u32`）。否則 linker 可能保留某個 TU 用 AVX-512 編出來的那一份共用函式，讓其他路徑也呼叫它。`scripts/check_isa.sh` 檢查這一點和指令集（`scripts/README.md`）。
- `src/kernels/dispatch.cpp` 是普通的 TU（用 library 的選項）：CPU 偵測、讀請求、規劃、從 HEXL 建 engine 的表。

**Q 的範圍與每個元件**（design_kernels 第 7 節；不等式見 `include/kernels/Bounds.h` [P]；括號裡的 reduction 是 U32 inverse 的規劃 [M]；MAC 的兩欄是下一步的乘加，這一步的 plan 已經算出它們的判斷，報表也印出）：

| Q 的範圍 | 例子 | NTT IFMA52 | NTT U32 | MAC IFMA52（下一步） | MAC U32（下一步） |
| --- | --- | --- | --- | --- | --- |
| < 2^23.8 | 論文 2^19.8、VAR2 2^22.3、VAR4 2^23.5 | 不修正 | 不修正（0–1 次） | 可，RAW 的 digit 也可（21Q·Q < 2^52） | 可 |
| 2^23.8 – 2^25.5 | VAR8 2^24.6 | 不修正 | 不修正（1 次） | 可，CANON 或 TWO_Q 的 digit（2Q·Q < 2^52） | 可 |
| 2^25.5 – 2^26 | — | 不修正 | 不修正 | 可，CANON 的 digit（Q² < 2^52） | 可 |
| 2^26 – 2^27.6 | 108,986,369（2^26.7）、203,274,241（2^27.6） | 不修正 | 不修正（2 次） | 不可（Q² ≥ 2^52） | 可：K·D·(Q−1)² + Q < 2^62 |
| 2^27.6 – 2^31 | — | 不修正 | 拒絕（21Q ≥ 2^32）→ HEXL | 不可 | 每 ⌊(2^62 − 1 − Q)/(Q−1)²⌋ 個乘積取模一次 |
| ≥ 2^31 | — | 不修正到 2^42，但 scheme 不能用這種 Q（`LazyReducer` 只到 2^31） | — | 不可 | 不可（`LazyReducer` 只到 2^31） |

- 這一步實際跑的只有兩個 NTT 欄：`avx512` 在 Q ≥ 204,522,253 時用 HEXL 的 NTT。`ifma` 在 `LazyReducer` 允許的範圍（Q < 2^31）一律用 IFMA52 engine。
- 參照路徑（`helper.h` 的 `inner_product_lazy`、P2 的 K_0）在 Q ≥ 2^26 的上限，以及 `ACC_Q` 的檢查，是本節第二部分。

**同一個 binary 上 A/B：**
```bash
cmake -S . -B build -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DSELECTED_FUNC=BOOTSTRAP \
      -DBENCH_ITERS=5 && make -C build -j4
for r in 1 2 3 4 5 6; do                       # 成對交錯：hexl, auto, hexl, auto, ...
  NTRU_KERNELS=hexl taskset -c 2 ./build/ntru_bench | grep -E '^  kernels:|Amortized'
  NTRU_KERNELS=auto taskset -c 2 ./build/ntru_bench | grep -E '^  kernels:|Amortized'
done
# 沒有 IFMA 的 CPU 的樣子：HEXL 和 kernel 都當成沒有 IFMA
HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=hexl   ./build/ntru_bench   # HEXL 的 AVX512-DQ 路徑
HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=avx512 ./build/ntru_bench   # U32 engine
```
- 一個 binary 就能比，不用重新編譯；每次執行的 `kernels:` 行寫出實際用的 back end。`ENABLE_PROFILE` 的 build 一樣可以這樣交錯，比較 transform 段（計數必須相同）。
- `FIXED_SEED` 的 build 在每個 back end 的 `CIPHERTEXT_HASH` 都必須相同；整個矩陣用 `scripts/bitid.sh check GOLDEN --env 'NTRU_KERNELS=...'`。
- 計時的規則照 plan 6.3：固定 core、成對交錯、只比成對的比值；開發 VM 的數字只是這台 VM 的 [M]。預期（design_kernels 4.4 的微基準 [M]；in situ 的量測見本節最後的「VM 計時 [M]」）：IFMA52 engine 的 forward ×0.87–0.90、inverse ×0.88–0.91（對 HEXL 的 IFMA 路徑）；U32 engine 對 HEXL 關掉 IFMA 的路徑 ×0.61–0.64；transform 段 ×0.87–0.91，bootstrap ×0.93–0.95 [Mod]。

**為什麼 `KERNELS` 預設仍是 `HEXL`：**
- 新的 back end 逐位元相同，但速度的依據只有開發 VM 上的原型 [M]。論文機器 c8a.xlarge 是 Zen 5，IFMA 和 `vpmullq` 的成本和這台 Intel VM 不同 [A]。
- 使用者在 c8a 上的關卡 G-K0（plan 8.2：原型的 `build_and_run.sh`，n=2048 L5 的 in situ C/A ≤ 0.85）還沒有跑。要不要把預設改成 `AUTO` 是使用者的決定（plan 8.3 第 1 點），在 c8a 的量測之後（乘加的 block 已在 b 部分接進 bootstrap；c8a 上要回報什麼見 b 部分的「c8a 上要回報的」）。
- 預設不變，所以沒有選項的 build 和 40678cc 走同樣的程式路徑。要用新的 kernel：編譯時 `-DKERNELS=AUTO`，或執行時 `NTRU_KERNELS=auto`。

**驗證（這一部分，開發機）[M]：**
- TEST（全部群組）：n=2048 VAR8 P2 序列 build，`NTRU_KERNELS` 沒設（`KERNELS=HEXL`）、`hexl`、`auto`（→ ifma）、`avx512`、`scalar`，以及 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`（→ avx512），各 132 項全部通過；n=2048 VAR8 P0（沒有 `ENABLE_P2`）在 `auto` 下 132 項；`THREADS=4` 的 n=2048 VAR8 P2 在 `OMP_NUM_THREADS=4 NTRU_KERNELS=auto` 下 137 項，全部通過。`[boot]`、`[p2]`、`[threads]` 等群組拿被測的程式和直接呼叫 HEXL 的參照實作逐位元比，所以在 `auto`、`avx512` 下也證明了 engine 接進 bootstrap（每一層、每一列、finalize，`THREADS=4` 時也在真的 team 上）之後仍逐位元相同。
- `[kern-ntt]`：兩個 engine 在列出的每個 Q 都是 0 個不一致；模型和 engine 的 RAW forward、inverse 逐位元相同，兩邊的 inverse 規劃也相同。觀察到的最大值：forward 的原始輸出 17.0–18.7 Q（上限 21 Q），forward 的被乘數 15.7–17.0 Q（上限 19 Q），U32 inverse 的被乘數 2^28.9–2^31.4（上限 2^32）。
- 逐位元（`scripts/bitid.sh check S2_40678cc.txt --quick`）：預設 build 10 組 PASS，沒有改變、缺少或新增的行；同一個 build 目錄加 `--env 'NTRU_KERNELS=auto'`（紀錄：`kernels=ifma in 10 runs`）、`--env 'NTRU_KERNELS=avx512'`（`kernels=avx512 in 10 runs`），以及 `--cmake '-DKERNELS=AUTO'` 的 build，也都 10 組 PASS，每一行都相同。最後的程式（eefc941）再跑一次：預設、`NTRU_KERNELS=auto`、`avx512`、`scalar`、`HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`（`kernels=avx512 in 10 runs`），以及 `THREADS=4` 的 build 在 `OMP_NUM_THREADS=4 NTRU_KERNELS=auto` 下（`T=4 dynamic in 10 runs`、`kernels=ifma in 10 runs`），全部 10 組 PASS，沒有改變、缺少或新增的行。
- 整份報表和 40678cc 比（`FIXED_SEED=7`；n=2048 VAR8 P2、論文參數 P0、升高模數的 preset，BOOTSTRAP 和 FAILURE_PROBABILITY）：原有的每一行都按順序保留，只多出 `kernels:` 一行；BOOTSTRAP 另外只有計時的數字不同。
- 其他 build：LEGACY（`NTRU_KERNELS=auto`：`kernels:` 行註明沒有用到 kernel，密文雜湊和 golden 相同）；native n=1024（沒有 `kernels:` 行）；`ENABLE_PROFILE`（`hexl` 和 `auto` 的 transform、乘加、分解次數表完全相同。profile 報表另外印一行這次執行用的 engine 的 NTT 微基準，並把 HEXL NTT 那一行的緩衝區改成 64-byte 對齊，和 bootstrap 的工作區一樣，兩行才能比）；編譯器不接受 `-mavx512ifma` 的 build（用 cache 裡的檢查結果模擬：只編 scalar 和 avx512 的 TU；`KERNELS=AUTO` 選 avx512 並寫出原因，密文雜湊相同，`NTRU_KERNELS=ifma` exit 1）。`-Wall -Wextra`：新的程式沒有警告。
- critique F3 的 build（`-DACC_Q=108986369 -DACC_WIDTHS=7,7,7,6 -DAUT_WIDTHS=7,7,7,6`）：`[kern-ntt]`、`[kern-red]` 在 `hexl`、`auto`、`avx512` 下各 25 項全部通過；plan 寫出 MAC IFMA52 不可（Q² ≥ 2^52）、MAC U32 可（K·D ≤ 388）、U32 inverse 2 次。其他群組停在 `[lazy]` 的 `inner_product_lazy: modulus must be below 2^26`：這是本節第二部分要放寬的上限。
- `scripts/check_isa.sh`：PASS（scalar 0 個 zmm、0 個 vpmadd52；avx512 0 個 vpmadd52；ifma 170 個 vpmadd52；三個 kernel TU 都沒有 weak／COMDAT 符號）。在 repository 外的副本裡故意改壞：scalar TU 用 AVX-512 編、avx512 TU 的表指向 IFMA52 engine、scalar TU 用 `std::vector`，三種都被報出，exit 1。
- 測試抓不抓得到錯（在 repository 外的副本裡，一次改壞一處，`NTRU_TESTS=kern-ntt`）：forward 用了相鄰組的 twiddle，18 項中 14 項失敗；CANON 少了最後的 Barrett，14 項失敗；規劃器把 inverse 的 reduction 放晚一個 stage，6 項失敗（每個有 reduction 的 U32 情況，加上規劃的比對）。最後這個在基底向量上不會出錯（值不夠大，不會溢位），抓到它的是隨機和極端的輸入，以及和模型規劃的比對。
- CMake：`KERNELS=FOO`、`KERNELS=auto`（小寫）報錯；`KERNELS=IFMA` 而編譯器不接受 IFMA、`KERNELS=AVX512` 而不接受 AVX-512 VL（都用 cache 裡的檢查結果模擬）報錯；`KERNELS=AUTO` 配 `LEGACY_BOOTSTRAP` 警告；同一個 build 目錄重跑 cmake 不帶 `KERNELS` 就回到 `HEXL`（cache 裡沒有 `KERNELS`）。
- 這一部分沒有計時；速度在之後的計時階段量（plan 6.3），結果見本節最後的「VM 計時 [M]」。

**第二部分：Q ≥ 2^26 的上限規劃、`ACC_Q`、`[p4b-bounds]`、報表的 CPU 數、c8a 的原型**（`include/kernels/Bounds.h`、`include/kernels/Kernels.h`、`src/kernels/dispatch.cpp`、`include/helper.h`、`include/NTRU.h`、`src/NTRU.cpp`、`src/P2.cpp`、`src/P2_ref.cpp`、`include/Threads.h`、`main.cpp`、`include/Tests.h`、`CMakeLists.txt`、`scripts/experiments/kernels/`）

40678cc 在 Q ≥ 2^26 時直接拒絕：`inner_product_lazy` 和 `check_acc_config` 丟例外，推出 K_0 的 2-bit 層在 Q ≥ 2^26 或 L > 15 時也丟例外。這一部分換成精確的上限（design_presets 3.5 第 1–4 點；critique_correctness F12(c)(d)）：每個和在取模之前都 < 2^62（`helper::LazyReducer::reduce` 的輸入上限）；上限不成立的地方改走另一條同樣精確的路，只有連一個 source 都放不下時才拒絕。這一步每個 back end 的乘加都是 `helper.h` 這條參照路徑，所以這些判斷和 back end 無關。Q < 2^26 時（gadget 最多 15 位）每個條件都成立，跑的就是 40678cc 的程式：預設 build 的輸出和每一行 `BITID` 都不變（驗證見本部分最後）。

為什麼仍然精確：從一個已取模的值（加數、進位、原位取模後的列，都 < Q）開始，加上 t 個標準剩餘的乘積，和最多是 Q − 1 + t(Q−1)²；所以每個條件都寫成「… + Q < 2^62」，也就是把取模後的值算成一項（F12(d)，和 `keySwitching` 的寫法相同）。取模是 mod Q 的精確運算：多取幾次、在哪裡取，結果都是同一個標準剩餘（第一部分的引理 U）[P]。

| 位置 | 條件（`include/kernels/Bounds.h`，128-bit 整數精確計算） | 成立 | 不成立 |
| --- | --- | --- | --- |
| `inner_product_lazy`（P0 的 sign step、CMux；P2 第一層的 P_v、繞回的項；取模後的 K_0 推導） | L(Q−1)² + Q < 2^62（L 是乘積數；sign step 是 L + 1） | template kernel，最後取模一次（和 40678cc 相同的指令） | 分段：每 T = ⌊(2^62 − 1 − Q)/(Q−1)²⌋ 個乘積取模一次（每個 Q < 2^31 都有 T ≥ 1） |
| P2 中間層，K_0 存的 | src_per_reduce = ⌊(2^62 − 1 − Q)/(L(Q−1)²)⌋ ≥ 4 | 每個輸出收齊 4 個貢獻後取模一次（和以前相同） | 1–3：每一列（ring 列，以及 split piece 的 head、tail seam 列）從它第一個、指定的貢獻算起，每 src_per_reduce 個貢獻原位取模一次；fix-up 把 head 和前一個 piece 的 tail 各自取模再相加。0：拒絕 |
| P2 中間層，K_0 推出 | 3LQ² + 3L(Q−1)² + Q < 2^62 | 不取模的推導（K3 = 3LQ²），每個輸出取模一次（和以前相同） | 取模後的推導：P_1..P_3 用 `inner_product_lazy`，P_0 = c − P_1 − P_2 − P_3 取模（第一層的做法）。繞回的項仍是 L 個不取模的乘積，所以 src_per_reduce < 4 時照上一列原位取模，= 0 時拒絕 |
| P2 第一層 | 4(Q−1)² < 2^62（每個輸出是 4 個取模後的值的乘積和） | 照常 | 拒絕（Q > 2^30） |
| P0 sign step | (Q−1)(2Q−1) < 2^62（ACC·(NTT(X^−a) + Q − NTT(X^a)) 之後取模一次） | 照常 | 拒絕（Q > 1,518,500,250 ≈ 2^30.5） |
| `LazyReducer`、`mul_u32` | 2^11 < Q < 2^31 | | scheme 無法建立；cmake 拒絕 ≥ 2^31 的 `ACC_Q` |

- 推出 K_0 的條件和 design_presets 3.5 的 6L(Q−1)² + Q < 2^62 不同：程式的 K3 = 3LQ² 比 P_1 + P_2 + P_3 的上限 3L(Q−1)² 多 3L(2Q−1)，所以一個輸出最大是 Q − 1 + 3LQ² + 3L(Q−1)²。這裡用精確的那個（比設計的嚴一點，不會更鬆）；兩種寫法在 `[p4b-bounds]` 的 4 個 Q、L = 1..64 共 256 組裡判斷都相同 [M]，差別不到 Q 的一個單位。這是第一部分 `Bounds.h` 的寫法，這裡一併修正。
- 拒絕是在階段開始之前（任何平行區域之前，R6）丟出 `std::runtime_error`，訊息寫出違反的不等式和數字，例如 `p2_layer2: stored K_0: L (Q-1)^2 + Q < 2^62 fails at Q = 872132609 (2^29.700) with L = 7 (L (Q-1)^2 + Q = 5324307002430304257): not even one source's L products fit before a reduction (src_per_reduce = 0)`。
- 這些判斷在設定時算一次（`kern::plan_reference`，存在 kernel plan 的 `RefPlan`：scheme 建構時，以及 `gen_gadget_matrix()` 依真正的 gadget 重算 plan 時），之後只讀；layer 的程式在平行區域裡讀它。

**每個 Q 跑什麼**（L 是 accumulator gadget 的位數，最多 15；每個邊界和邊界外一步都由 `[p4b-bounds]` 用 128-bit 整數另外算過 [P]）：

| Q | inner_product_lazy 一次取模到 L =（之後每 T 個） | P2 中間層，存 K_0 | P2 中間層，推 K_0 | P2 第一層 | P0 sign step | NTT（第一部分） |
| --- | --- | --- | --- | --- | --- | --- |
| < 2^26（論文、VAR2、VAR4、VAR8） | 1,024 以上 | 一次取模 | 不取模 | 照常 | 照常 | IFMA52、U32 都不需修正 |
| 106,524,673（2^26.67） | 406 | 一次（L ≤ 101） | 不取模（L ≤ 67） | 照常 | 照常 | 同上；U32 inverse 2 次 reduction |
| 108,986,369（2^26.70，critique F3 的 build） | 388 | 一次（L ≤ 97） | 不取模（L ≤ 64） | 照常 | 照常 | 同上 |
| 203,274,241（2^27.60） | 111 | 一次（L ≤ 27） | 不取模（L ≤ 18） | 照常 | 照常 | 同上（U32 到 204,522,252 為止） |
| 403,150,849（2^28.59） | 28 | L ≤ 7 一次；8–9 每 3 個、10–14 每 2 個、15 每 1 個 source 原位取模 | L ≤ 4 不取模；5 起取模後推導（8 起繞回的項也原位取模） | 照常 | 照常 | IFMA52 不需修正；U32 拒絕 → HEXL |
| 872,132,609（2^29.70） | 6 | L = 1 一次；2 每 3 個、3 每 2 個、4–6 每 1 個；L ≥ 7 拒絕 | L = 1 不取模；2–6 取模後推導；L ≥ 7 拒絕 | 照常 | 照常 | 同上 |
| 2^30 – 2^30.5（例：1,416,849,409 = 2^30.40） | 2 | L = 1 每 2 個、2 每 1 個；L ≥ 3 拒絕 | 取模後推導（L ≤ 2；L ≥ 3 拒絕） | 拒絕，所以 P2 不能跑 | 照常，P0 可以跑 | 同上 |
| 2^30.5 – 2^31 | 1–2 | 同上或拒絕 | 同上或拒絕 | 拒絕 | 拒絕 | 同上 |
| ≥ 2^31 | — | — | — | — | — | cmake 拒絕 `ACC_Q`（`LazyReducer`） |

- Q < 2^27.6（design_presets 3.4 的 VAR16、VAR32、VAR64 的候選 Q，包括 203,274,241）時每一欄都是「一次取模／不取模」：和 40678cc 同樣的程式路徑。原位取模和取模後的推導只在 2^28.5 以上、L 夠大時出現（VAR128 和更大的 ς²）。
- design_kernels 第 7 節表上的 MAC 兩欄（`MAC IFMA52`、`MAC U32`）是下一步 blocked MAC 的上限；這裡是 `helper.h` 參照路徑的上限，S3a 的每個 back end 都用它。

**程式。**
- `include/helper.h`：`inner_product_lazy` 先判斷 L(Q−1)² + Q < 2^62（每次呼叫一次 128-bit 的乘法和比較，不在迴圈裡）；成立時就是原本的 template kernel（L > 10 時是原本的迴圈）。不成立時是新的 `inner_product_chunked`：一段一段地加（每段最多 T 個乘積），段與段之間取模。審查後（見本節「審查與修正」R-R1）它逐個 slot 算：一個 slot 的每一段都加完才寫 `out[k]`，所以 `out` 可以和任何一個運算元列或 `add` 是同一個陣列（同一個 index），和 template kernel 一樣；P0 sign step 的 `out` 就是最後一項 ACC·NTT(X^a) 的運算元。（d57fd72 的版本先把第一段的結果寫進 `out`，再讀後面的段，只有 `a[0]` 和 `add` 能和 `out` 重疊。）`helper::ip_lazy_chunk(L, Q)` 傳回走哪一條（0 是一次取模，否則是 T），測試用它確認邊界兩邊各走哪一條。原本「too many terms」的例外拿掉了：Q < 2^26 時它不會發生，Q ≥ 2^26 時由分段取代。
- `src/P2.cpp`：第一層和中間層的程式以 `AccRing`（`include/NTRU.h`：模數和 reducer、gadget、NTT 表、分解用的 HEXL engine 和 kernel engine、上面的 `RefPlan`）為參數。scheme 自己的是 `acc_ring()`，原本的 `p2_layer0(ctx, …)`／`p2_layer2(ctx, …)` 用它；測試可以在另一個模數上建一個 ring，用同一份 layer 程式跑（`[p4b-bounds]`）。中間層每加一個貢獻就知道那一列已經收到幾個（從指定的那一個算起：head 列 i − i0 + 1，ring 和 tail 列 K − v，整個類別的繞回項 t − M + 1 + K − v），計數到 src_per_reduce 的倍數而且還沒收齊時原位取模。Q < 2^26 時 src_per_reduce ≥ 4，這個判斷每次都是「不取模」，乘加和取模的呼叫和 40678cc 相同。
- `src/NTRU.cpp`：`check_acc_config` 不再拒絕 Q ≥ 2^26，改成檢查分段的前提 (Q−1)² + Q < 2^62（Q < 2^31 都成立）；`sign_rotate_ntt` 在 (Q−1)(2Q−1) ≥ 2^62 時拒絕。分解的本體 `decompose_ntt_to` 改成呼叫靜態的 `decompose_at`（同樣的呼叫，engine 和模數由參數給），ring 的分解也用它。
- 參照實作（`src/P2_ref.cpp`，R4-5 的規則：共用的 `helper.h` 函式改了，參照實作就保留原本的版本）：它們改用 40678cc 的 `inner_product_lazy` 的複製（`inner_product_lazy_r45`，呼叫只改名）。40678cc 在 Q ≥ 2^26 丟例外的地方，這份複製改用 128-bit 的和再取 %（和新的分段程式無關，結果是同樣的剩餘）。`p2_layer2_ref` 其餘不變，所以它仍拒絕 Q ≥ 2^26 的推出 K_0：`[threads]` T2 在參照實作不適用的 build（推出 K_0 而 Q ≥ 2^26；存 K_0 而 src_per_reduce < 4；第一層而 4(Q−1)² ≥ 2^62）改和逐項計算的模型比（`include/Tests.h` 的 `lm::`：每個乘積和用 128-bit 加總、最後取一次 %，digit 列用 HEXL 和 `gadget_decompose_raw` 算），check 那一行寫出用的是哪一個。
- `kernels:` 行：參照路徑的判斷印成「條件 yes」或「條件 NO（改走什麼／refused）」，例如 Q = 403,150,849、L = 8 的 P2 build：`P2 stored K_0 src_per_reduce=floor((2^62-1-Q)/(L(Q-1)^2))=3>=4 NO (rows reduced in place every 3 sources)`；P2 build 另有 `P2 layer 0 4(Q-1)^2<2^62`，推出 K_0 的 build 有 `derived K_0 unreduced 3LQ^2+3L(Q-1)^2+Q<2^62`，P0 build 有 `P0 sign step (Q-1)(2Q-1)<2^62`。這仍是報表行，不是 `BITID` 行。

**`ACC_Q`**（cmake）：必須是不帶正負號、沒有前導 0 的十進位數（`^[1-9][0-9]*$`；前導 0 在 C++ 裡是八進位），最多 10 位而且 < 2147483648 = 2^31，否則 FATAL_ERROR，訊息寫出原因。原本「Q < 2^26」的註解拿掉。質數和 Q ≡ 1 mod 2N 照舊在執行時檢查。和其他選項一樣只在傳入的那次 cmake 有效。審查後 cmake 也檢查兩個 gadget 的寬度蓋得住 Q（本節「審查與修正」的 R-R4）。

**測試 `[p4b-bounds]`**（每個 TEST build，排在 `[kern-red]` 之後；只用測試自己的產生器，不碰其他群組的金鑰）：
1. 每個上限在邊界上、和邊界外一步：Q = 106,524,673、203,274,241、403,150,849、872,132,609，用 128-bit 整數另外算一次（不呼叫 `Bounds.h`），和 `Bounds.h`、`kern::plan_reference`、`kern::ref_refusal` 的判斷都相同；第一層在 2^30／2^30 + 1、sign step 在 1,518,500,250／1,518,500,251；F12(d)：Q = 140,086,388（只做算術，不必是質數）時把取模後的值算成一項會少放一個乘積（234 而不是 235），4 個測試質數上看不出這個差別。
2. `inner_product_lazy`：每個 Q、L = 1、4、15、T − 1、T、T + 1、T + 2、2T + 3、4T + 8（最後一個若只在最後取模一次會超過 2^64），全部 Q − 1 和隨機的運算元、有沒有加數、in place，和逐項 `mul_mod_u64` 的和相同；L ≤ T 走一次取模、L > T 走分段。審查後 in place 有四種：`out` 和 `a[0]`、`a[L−1]`（P0 sign step 的寫法）、中間的 `a[L/2]`、`add` 是同一個陣列。
3. P2 的層：在每個 Q 上建一個 ring（gadget 1–15 位，金鑰在 [Q − Q/16, Q) 裡，讓和接近上限），用 scheme 的 layer 程式跑第 1 層（存的和推出的 K_0），L 取在每個邊界的兩側（上表），owner 1、7（反向）、n/A（OpenMP build 另加一個真的 4 執行緒 team），新的 context 和工作列填了舊值的 context，HEXL 的 NTT 和硬體能跑的每個 engine：和逐項計算的模型逐位元相同；每次跑完，工作區和 seam 列留下的每個部分和都 < 2^62，不先取模的 fix-up 的 head + tail 也 < 2^62；src_per_reduce = 0 的 L 被拒絕，訊息寫出不等式。第一層用每個 Q 最大的 L（872,132,609 時 L = 15 > T，P_v 走分段）。
3b. （審查後加的）P0 的 sign step：scheme 的 sign step 程式在 ring 上跑（L + 1 個乘積，`out` = ACC = 最後一項的運算元），872,132,609 的 L = 5（一次取模）、6、15（分段），1,416,849,409（2^30.4，T = 2；第一層在這裡被拒絕，sign step 不會）的 L = 2、15，以及 (Q−1)(2Q−1) < 2^62 成立的最大 ≡ 1 mod 2048 質數 1,518,499,841 的 L = 2；owner 1、7（反向）、n/A（OpenMP build 另加真的 4 執行緒 team），新的和填了舊值的 context，HEXL 和 IFMA52 engine（U32 拒絕這些 Q），accumulator 在 [Q − Q/16, Q) 裡、部分 exponent 是 0（略過的規則）：和逐項計算的模型逐位元相同。下一個質數 1,518,518,273 被拒絕，在算任何一列之前、訊息寫出 (Q−1)(2Q−1) < 2^62 fails。
4. 到 2^30.4：`LazyReducer`（另外到 2^31 以下最大的 ≡ 1 mod 2048 質數）、`mul_u32`、modulus switch（double；到 q 和 Q′ 的表 2^22..2^30，包括離捨入的 tie 最近的輸入）、HEXL 的 NTT（round trip，以及和 128-bit schoolbook 比的負循環乘積）。

`LazyReducer::reduce` 在 Q ≥ 2^26 時其實到 2^64 都算得對（商的誤差 < 3·2^−53·2^38），所以少一次取模在這些 Q 不會讓輸出出錯，輸出的比對看不出來；因此第 3 項另外檢查程式留下的每一列，第 2 項用只取模一次就會超過 2^64 的長度。測試抓不抓得到錯（在 repository 外的副本裡一次改壞一處，`NTRU_TESTS=p4b-bounds`）[M]：拿掉原位取模，15 項中 2 項失敗（403,150,849 和 872,132,609 的列 ≥ 2^62）；`inner_product_lazy` 不分段，4 項失敗（每個 Q 的 L = 4T + 8）；src_per_reduce 不把取模後的值算成一項（F12(d) 的錯），1 項失敗（Q = 140,086,388 的檢查）。

**報表的 CPU 數**（R4-5 計時階段的發現 F-T1）：`threads:` 第二行的 `affinity N CPUs` 和超額的紅字警告，以前用主執行緒自己的 `sched_getaffinity(0)`，而設了 `OMP_PROC_BIND` 時 libgomp 啟動時就把主執行緒綁到第一個 place，所以 `OMP_PROC_BIND=close OMP_PLACES=cores` 會印出 `affinity 1 CPU` 和錯的警告。現在是 `par::team_cpus(T)`：開一個 T 個執行緒的區域，每個執行緒讀自己的 mask，取聯集，也就是這個 team 可以用的 CPU。`BENCH_THREADS` 的那一行也一樣。真的超額時照樣警告 [M]（`THREADS=4`、n=2048 VAR8 P2，這台 VM 4 個 core、每 core 1 個執行緒）：

| 執行方式（`OMP_NUM_THREADS=4`） | `affinity` | 警告 |
| --- | --- | --- |
| `OMP_PROC_BIND=close OMP_PLACES=cores` | 4 CPUs（以前是 1） | 沒有（以前有，是錯的） |
| 沒有綁定 | 4 CPUs | 沒有 |
| `OMP_PROC_BIND=spread OMP_PLACES=threads` | 4 CPUs | 沒有 |
| `OMP_PROC_BIND=master OMP_PLACES=cores`（4 個執行緒都綁在主執行緒的 core） | 1 CPU | `WARNING: 4 threads on 1 CPU` |
| `taskset -c 0` | 1 CPU | `WARNING: 4 threads on 1 CPU` |

**c8a 的原型**（`scripts/experiments/kernels/`）：design_kernels 的原型 `smallntt.h`、`ntt_proto.cpp`、`blockmac.h`、`mac_proto.cpp`、`layer_proto.cpp` 和 `build_and_run.sh`（沒有 binary、沒有結果檔）。script 從 repository 的任何位置都能跑：HEXL 的位置用 `--hexl DIR` 或 `HEXL_DIR`（預設 `/usr/local`，和 `CMakeLists.txt` 相同），binary 編到 repository 外面的 `--out` 目錄，開頭印出機器的資訊。使用者在 c8a.xlarge 上的跑法和要送回來的東西見 `scripts/README.md` 的 `experiments/` 一節；關卡 G-K0 是 `layer_proto 2048 15 5` 的 C 列 median/A ≤ 0.85（plan 8.2）。

**驗證（第二部分，開發機）[M]：**
- `[p4b-bounds]`：15 項全部通過（n=2048 VAR8 P2，約 45 秒）。四個 Q 的門檻就是上表；`inner_product_lazy` 在 L ≤ T 一次取模、L > T 分段，兩邊都等於逐項的和；P2 的層：403,150,849 的 L = 8／10／15 每 3／2／1 個 source 原位取模，L = 5、7、8、10、15 取模後推導；872,132,609 的 L = 2／3／4／6 每 3／2／1／1 個，L = 7、15 被拒絕（存的和推出的 K_0）；第一層在 872,132,609 的 L = 15 用分段的 P_v；全部和模型逐位元相同，留下的每一列 < 2^62。到 2^30.4：`LazyReducer` 在 132 萬個值、modulus switch 在 132,432 個輸入上都正確（其中 2,100 個離 tie 不到 2^-21，有 100 個捨入到另一邊，這在 double 的誤差以內，40678cc 起就是這樣，和 back end 無關）。
- TEST（全部群組）：n=2048 VAR8 P2 序列 build 在 `NTRU_KERNELS=hexl` 和 `auto`（→ ifma）各 147 項，n=2048 VAR8 P2 `P2_DERIVE_K0` 在 `hexl` 和 `auto` 各 147 項，全部通過；`THREADS=4` 的 n=2048 VAR8 P2 在 `OMP_NUM_THREADS=4 NTRU_KERNELS=auto` 下 152 項全部通過（`[p4b-bounds]` 的層另外在真的 4 執行緒 team 上跑，`[threads]` 的實際 team 最大是 4）。（驗證時一度在改過 `CMakeLists.txt` 之後直接 `make`：cmake 自動重跑時沒有帶原本的 `-D` 選項（選項不留在 cache），那幾個 build 變成預設的論文參數；重新用完整的選項設定後重跑，上面是重跑的結果。改了 `CMakeLists.txt` 之後要用完整的選項重跑 cmake。）
- critique F3 的 build（`-DACC_Q=108986369 -DACC_WIDTHS=7,7,7,6 -DAUT_WIDTHS=7,7,7,6`，有和沒有 `ENABLE_P2`）：整個 TEST 在 `hexl` 和 `auto` 下各 147 項，全部通過，沒有例外（第一部分時停在 `[lazy]`）。唯一一個只因為 Q 而會失敗的檢查是 `[threads]` T2 的推出 K_0：7010691 的 `p2_layer2_ref` 在 Q ≥ 2^26 拒絕推出 K_0（在 repository 外的副本裡強制用它，整個 TEST 停在 `error: p2_layer2: bound of the unreduced K_0 derivation`）。修正在測試裡：這種 build 改和逐項計算的模型比，沒有放寬任何上限。plan 在這個 Q 寫出 `inner_product_lazy ... L=4 yes`、`P2 stored K_0 src_per_reduce=...=97>=4 yes`（P0 build：`L=5 yes`、`P0 sign step ... yes`）：Q = 2^26.7 仍走 40678cc 的程式路徑。
- 逐位元（`scripts/bitid.sh check S2_40678cc.txt --quick`）：預設 build 10 組 PASS，沒有改變、缺少或新增的行（`kernels=hexl in 10 runs`）；同一個 build 目錄加 `--env 'NTRU_KERNELS=auto'`：10 組 PASS，每一行都相同（`kernels=ifma in 10 runs`）。整份報表和 40678cc 比（n=2048 VAR8 P2，`FIXED_SEED=7`）：FAILURE_PROBABILITY 只多出 `kernels:` 一行，BOOTSTRAP 另外只有計時的數字不同。
- Profile（n=2048 對等設定 `-DACC_PARAM=VAR8 -DENABLE_P2=ON -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 -DMSG_BITS=2`，`FIXED_SEED=7`）：40678cc、這一版的 `hexl` 和 `auto` 的計數表完全相同（每個 message 920 次主迴圈 transform、3,864.22 次乘加），`CIPHERTEXT_HASH` 都是 `130a55edc5127671`。
- `ACC_Q`：108986369、2147483647 通過 cmake；2147483648、4294967296、99999999999 報「must be below 2147483648」；abc、0925697、-5、1e5 報「decimal number without sign or leading zeros」；選項不留在 cache。
- 報表的 CPU 數：上表的五種執行方式。
- `scripts/experiments/kernels/build_and_run.sh`（`--quick` 約 20 秒，完整的版本約 40 秒，都含編譯，`--out` 是 repository 外的目錄）：`ALL BIT-EXACT`、每個乘加 kernel `bit-exact`、每次執行 exit 0，repository 裡沒有留下檔案。VM 上的數字（有其他工作在跑）不代表 c8a。
- `scripts/check_isa.sh`：PASS。`-Wall -Wextra`：新的程式沒有警告。
- 這一部分沒有計時。

**審查與修正（第一、第二部分之後）**

兩個 validator（NTT engine、測試矩陣）和 reviewer 檢查 d57fd72，提出 10 個發現；兩對重複的合併後是下面 8 項。每一項先重現或讀程式確認，再修正。沒有一項和 back end 有關：修正後預設 build 和每個 back end 的輸出仍和 40678cc 逐位元相同（驗證見本小節最後）。

| 編號 | 嚴重度 | 發現 | 重現 | 修正 |
| --- | --- | --- | --- | --- |
| R-R1 | 高 | 分段的 `inner_product_lazy` 先寫 `out` 再讀後面的段，P0 sign step 的 `out` 正是最後一項的運算元：分段時 P0 的密文錯 | 確認 [M] | `inner_product_chunked` 逐個 slot 算；sign step 改成以 ring 為參數，`[p4b-bounds]` 在會分段的 Q 上測它 |
| VN-1／R-R2 | 中 | `check_isa.sh` 的 ODR 檢查不比較兩個 kernel TU | 確認 [M] | 每個 kernel TU 和連結裡其他所有 TU 比，包括其他 kernel TU |
| VN-2／R-R3 | 低 | 指令檢查只看名稱是 `kern::<isa>` 的函式 | 確認 [M] | 依函式定義在哪個 object 歸屬 TU |
| R-R4 | 低 | critique F3 要的 cmake 檢查（gadget 寬度要蓋住 Q）沒有做 | 確認 [M] | cmake 檢查實際的 Q 和兩組寬度，寫出該給的選項 |
| R-R5 | 小 | 中間層原位取模的判斷用 plan 的 K = 4，不是 layer 程式的 template K（F12(c)） | 確認（讀程式；目前只有 K = 4） | `in_place(derived, K)` 由 layer 傳自己的 K |
| VM-MV-1 | 小 | U32 engine 拒絕時寫 19Q < 2^32，plan 的判斷寫 21Q | 確認（只是報表的文字） | 先檢查 21Q（它涵蓋 19Q） |
| VN-3 | 小 | digit 列的大小和檢查用 L − 1 列，`decompose_ntt_to` 寫 `g.fwd()` 列（APPROX_ACC 是 L 列） | 確認（讀程式；目前到不了） | 大小和檢查都照 `g.fwd()` |
| VN-4 | 小 | `kern::AccNtt` 建構時不檢查 CPU 能不能跑 | 確認（讀程式；目前的呼叫者都先檢查） | 硬體不支援時丟 `kern::Unavailable`，不會在第一次呼叫時 SIGILL |

**R-R1（高）：分段的內積把 P0 sign step 算錯。**
- 問題：P0 的 sign step 呼叫 `ep_ntt(w, acc_k, D, bsk, gadget_Q, nullptr, acc_k, m)`：`inner_product_lazy` 的 `out` 是 ACC_k，最後一項 ACC·NTT(X^a) 的運算元 `a[L]` 也是 ACC_k。template kernel（和 40678cc）先讀完一個 slot 的每一項才寫，所以這樣重疊沒有問題。第二部分新加的 `inner_product_chunked` 卻先把每個 slot 第一段的結果寫進 `out`，後面的段再讀 `a[L]`，讀到的已經是部分和。(L + 1)(Q−1)² + Q ≥ 2^62 時就走分段：Q = 872,132,609 的 L ≥ 6，以及 2^30 到 2^30.5 之間的每個 L ≥ 2。cmake、`check_acc_config` 和 sign step 的上限都接受這些 Q，`kernels:` 行也寫「chunked」照常跑：40678cc 在這些 Q 會丟例外，d57fd72 卻默默算出錯的密文（每個 back end 都一樣，乘加是共用的）。第二部分「每個 Q 跑什麼」表上 2^30–2^30.5 那一列寫的「照常，P0 可以跑」，要到這個修正之後才成立。
- 重現 [M]：reviewer 的單元測試（`out` = `a[L]`，和 sign step 相同）在 Q = 872,132,609 的 L = 6、7，以及 1,416,849,409 的 L = 2、3、5、6、7，1,024 個 slot 全錯；不分段的情況（872,132,609 的 L ≤ 5、403,150,849、108,986,369）0 個錯。P0 的 TEST build（`-DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DACC_Q=872132609 -DACC_WIDTHS=5,5,5,5,5,5 -DAUT_WIDTHS=5,5,5,5,5,5`）在 `NTRU_TESTS=boot` 下 5 項全部失敗：第一個 sign step 之後的 accumulator 就和原始的 bootstrap 不同，NAND 解密錯誤。
- 修正（`include/helper.h`）：`inner_product_chunked` 逐個 slot 算，每段最多 T 個乘積，段與段之間取模，一個 slot 的每一項都讀完才寫 `out[k]`。和的上限不變（加數或取模後的值 < Q，加上 T 個乘積 < 2^62）；結果是同一個標準剩餘，以前算對的地方輸出不變。`out` 可以和任何一個運算元列或 `add` 重疊（同一個 index），和 template kernel 的約定相同。
- 讓測試測得到：一般的 TEST build（Q = 25,417,729）不會分段，而 P0 的程式以前不能在別的模數上跑。現在 sign step 和 P2 的層一樣以 `AccRing` 為參數（`include/NTRU.h`、`src/NTRU.cpp`）：`sign_rotate_ntt(ctx, …)` 呼叫 `sign_rotate_ntt(acc_ring(), ctx, …)`；開始之前的檢查是 P2 用的 `check_ring`（移到 `src/NTRU.cpp`，成為 `AmortizedScheme` 的 static 成員；對 scheme 自己的 ring，就是以前 `check_acc_config(gadget_Q)` 的檢查，再加上 ring 的一致性），再來是 ring 的 plan 對 sign step 的上限；每一列的乘加是 `ep_ring`，也就是 `ep_ntt` 的本體換成 ring 的分解、reducer 和模數。scheme 自己的 ring 呼叫的 HEXL／engine、乘加和 profile 計數都和以前相同。CMux 和奇數 1-bit 層用的 `ep_ntt` 沒有改。
- 新的測試：`[p4b-bounds]` 第 2 項多了 `out` 和 `a[L−1]`、`a[L/2]`、`add` 重疊的情況，第 3b 項在 872,132,609、1,416,849,409、1,518,499,841 的 ring 上跑 scheme 的 sign step（見上面的測試列表），共多 3 項。
- 把 d57fd72 的迴圈放回去（repository 外的副本）[M]：`[p4b-bounds]` 18 項中 7 項失敗：四個 Q 的內積檢查（失敗的只有分段時的 `out = a[L−1]`，以及 2T + 3、4T + 8 的 `out = a[L/2]`；一次取模、`out = a[0]`、`out = add` 都沒錯），和三個 sign step 的檢查（只有分段的 L；872,132,609 的 L = 5 正確）。

**VN-1／R-R2、VN-2／R-R3：`scripts/check_isa.sh`。**
- 以前 ODR 檢查只把 kernel TU 和非 kernel 的 object、`libhexl.a` 比：兩個 kernel TU 共用的 inline 函式（例如放在它們都 include 的 `abi.h`，一份用 AVX-512 編、一份不用，linker 只留一份給兩邊用）會 PASS。指令檢查只看名稱是 `kern::scalar`、`kern::avx512`、`kern::ifma` 開頭的函式：avx512 TU 裡全域 namespace 的 IFMA 函式不會被掃到。validator 和 reviewer 在 repository 外故意改壞的兩個 build（共用的 inline `kern::odr_probe_k`／`kern::odr_probe`、全域的 `probe_v5_global` 用 `vpmadd52`）都印 PASS、exit 0 [M]。
- 現在函式依定義它的 object 歸屬 TU（object 裡的每個函式；binary 裡名稱是某個 kernel object 的 FUNC 符號的函式，兩個 object 都定義的名稱兩邊都算），ODR 和連結裡其他所有 TU 比，包括其他 kernel TU。同樣兩個 build 都 FAIL、exit 1，報出 `probe_v5_global` 和兩個 TU 都定義的 inline 函式；原本就抓得到的那個改壞的 build 仍 FAIL；沒有改壞的 build PASS，每個 TU 的函式數和指令數和以前相同 [M]。`scripts/README.md` 的 `check_isa.sh` 一節已更新。

**R-R4：critique F3 的 cmake 檢查。** critique_correctness F3 要求 AUT 寬度加起來 < bits(ACC_Q) 時 FATAL_ERROR 並寫出 `AUT_WIDTHS`；以前 `-DACC_Q=108986369` 不給寬度可以 cmake（rc 0），到產生金鑰時才在 `init_gadget_widths` 丟例外。現在給了 `ACC_Q`、`ACC_WIDTHS` 或 `AUT_WIDTHS` 時（amortized 參數組），cmake 從 `include/Param.h` 讀 preset 的 Q 和寬度（論文參數組的 automorphism 寬度是各參數組的 `PAPER_AUT_WIDTHS`），任一組實際的寬度加起來小於 bit_width(Q−1) 就 FATAL_ERROR，訊息寫出寬度從哪裡來（`-D` 或哪個 preset）和要給的選項。只檢查會讓產生金鑰失敗的設定，所以以前能跑的 build 都照常 [M]：`-DACC_Q=108986369` 不給寬度報 `ACC_WIDTHS`（preset 7,6,6,6 只有 25 bit，要 27），只給 `-DACC_WIDTHS=7,7,7,6` 報 `AUT_WIDTHS`，兩個都給通過；論文參數組 `-DAUT_WIDTHS=3,3`、n=4096 的 `-DAUT_WIDTHS=4,4,4,4,3`、VAR4 配 `-DACC_Q=25417729` 都報錯；對等設定（`-DACC_WIDTHS=5,5,5,5,5`，n=2048／4096）、Q = 536,881,153 配 8,8,7,7、`ACC_Q=2147483647` 配 8,8,8,7、預設 build、native 參數組都通過。16 個 ACC_PARAM × 參數組讀到的 preset 都和 `Param.h` 相同。

**其他四項（小）：**
- R-R5：`kern::RefPlan::in_place(derived, K)` 由 layer 程式傳入自己的 K（`p2_mid_piece<K>` 的 template K、`p2_layer2` 的 K = 4）：一個輸出收齊 K 個貢獻，所以 src_per_reduce < K 時原位取模。以後 K = 8 的層（Stack A、下一步的 3-bit block）在 4 ≤ src_per_reduce < 8 時也會原位取模。`RefPlan::K` 只留給第一層的上限 K(Q−1)² < 2^62。`[p4b-bounds]` 第 1 項加上 K = 8 的判斷（每個 Q 在 src_per_reduce 跨過 8 的兩側）；把判斷改回 plan 的 K，18 項中 4 項失敗 [M]。
- VM-MV-1：`kern::forward_refusal` 先檢查 21Q < 2^β（raw 輸出、最後 Barrett 的輸入；它成立時 19Q < 2^β 也成立），所以 engine 拒絕的原因和 plan 的判斷 `NTT U32 forward 21Q<2^32 NO` 寫的是同一個不等式，例如 `forward: 21 Q < 2^32 fails (21 Q = 11274504213)`。只有報表的文字改變，fallback 和輸出不變。
- VN-3：`prepare_ws(ctx, const Gadget* other)` 依 `g.fwd()`（`decompose_ntt_to` 實際寫的列數）配置 digit 列，`decompose_ntt`、`decompose_ring` 也照它檢查；`prepare_p2_ws` 改收 gadget。現在的 gadget（EXACT、APPROX_KS）`fwd()` = L − 1，大小和以前完全相同（報表的工作區大小不變）；R4-3 開放 APPROX_ACC（L 列）時不會寫出界，會先被拒絕或配置夠用。
- VN-4：`AccNtt(hexl, arith, caps = detect())` 在硬體（CPU 和作業系統，`Caps::hw_ifma()`／`hw_avx512()`）跑不了這個 engine 時丟 `kern::Unavailable`（`the CPU or the OS cannot run it`）。看的是硬體，不是 `HEXL_DISABLE_*`：選 back end 時 `make_plan` 才看那兩個變數，測試也照舊測硬體能跑的每個 engine。`[kern-ntt]` 用模擬的沒有 IFMA、沒有 AVX-512 的 caps 檢查拒絕；拿掉這個檢查，18 項中 1 項失敗 [M]。

**驗證（審查與修正，開發機）[M]：**
- TEST（全部群組）：n=2048 VAR8 P2 序列 build 在 `NTRU_KERNELS=hexl` 和 `auto`（→ ifma）各 150 項，`THREADS=4` 的 build 在 `OMP_NUM_THREADS=4` 下 `hexl` 和 `auto` 各 155 項（`[p4b-bounds]` 的 sign step 也在真的 4 執行緒 team 上跑），全部通過。
- 會分段的 P0 build（R-R1 的設定：Q = 872,132,609，寬度 5,5,5,5,5,5，sign step 有 7 個乘積 > T = 6）：整個 TEST 在 `hexl` 和 `auto` 下各 153 項全部通過，包括 `[boot]`（每個 sign step 和 CMux 層之後都和原始的 bootstrap 相同，NAND 解密正確）和 `[threads]` 的 sign step（和 7010691 的參照實作逐位元相同）；d57fd72 在 `[boot]` 就 5 項全錯。
- critique F3 的 build（`-DACC_Q=108986369 -DACC_WIDTHS=7,7,7,6 -DAUT_WIDTHS=7,7,7,6`，有和沒有 `ENABLE_P2`）：整個 TEST 在 `hexl` 和 `auto` 下各 150 項全部通過，沒有例外。
- 逐位元（從 e775c83 的 clone，`scripts/bitid.sh check S2_40678cc.txt`）：預設 build `--quick` 10 組 PASS，沒有改變、缺少或新增的行（`kernels=hexl in 10 runs`）；同一個 build 目錄加 `--env 'NTRU_KERNELS=auto'`（`kernels=ifma in 10 runs`）、`'NTRU_KERNELS=avx512'`（`kernels=avx512 in 10 runs`）各 10 組 PASS，每一行都相同；整個矩陣 `--full --env 'NTRU_KERNELS=auto'`：51 組 PASS，3,684 行都相同，沒有改變、缺少或新增的行（`kernels=ifma in 51 runs`）。
- Profile 的計數（`ENABLE_PROFILE`，`FIXED_SEED=7`）：n=2048 VAR8 P0（sign step 自己的路徑）在 40678cc、這一版的 `hexl` 和 `auto` 下，External Products 和整個計數表完全相同（每個 message 的 sign step 137.93 次 forward、45.98 次 inverse、275.87 次乘加），`CIPHERTEXT_HASH` 都是 `b464f0c3e07644a8`；n=2048 對等設定（P2）的計數表也和 40678cc 相同（920 次主迴圈 transform、3,864.22 次乘加），`CIPHERTEXT_HASH` `130a55edc5127671`。
- `scripts/check_isa.sh`：修正後的 build（序列、`THREADS=4`、上面會分段的 P0 build）PASS；三個故意改壞的 build 都 FAIL、exit 1。`-Wall -Wextra`（`THREADS=4` 的 TEST build）：22 個警告都是以前就有的，修改的程式沒有警告。
- 這一部分沒有計時。

**VM 計時 [M]**（這台 4 vCPU 的開發 VM，程式是 6acfae1。下面是同一台 VM 上成對量測的比值，不是論文數字；論文要用的數字只能來自 c8a，見第 7 節。）

- 方法：同一個 binary 用 `NTRU_KERNELS` 換 back end（`hexl` 就是 40678cc 的路徑），`taskset -c 2 nice -n 10`，成對交錯（AB、BA、AB…）；比值是新 ÷ 舊（< 1 是變快），寫中位數（最小–最大）。沒有 `FIXED_SEED`。每組開始前確認機器空閒，執行期間其他程式平均只用 0.01–0.09 個 CPU；176 次執行的解密都是 PASS，每次的 `kernels:` 行都是要求的 back end。
- 這一天 VM 的抖動比 R4-5 計時時大：同一次執行的幾次 bootstrap 差到 ±10–20%，同一個 binary 前後兩次執行差到 ±10%，比這一步的效果還大，所以只看成對的比值。Profile 的列另外寫「抵掉之後」的比值：transform 段的成對比值除以同一段程式的段（分解＋乘加＋搬移，兩個 back end 跑的程式相同）的成對比值，把整個 process 一起變快、變慢的部分抵掉。

| 比較 | 設定（`BENCH_ITERS`） | 成對數 | transform 段 | 整個 bootstrap | 預期 |
| --- | --- | --- | --- | --- | --- |
| `auto`（ifma）÷ `hexl` | n=2048 對等設定，`ENABLE_PROFILE`（5） | 20 | ×0.996（0.921–1.139）；抵掉之後 ×0.980（0.956–0.999） | ×1.008（0.935–1.141） | ×0.87–0.91；bootstrap ×0.93–0.95 [Mod] |
| `avx512` ÷ `hexl`，兩邊都 `HEXL_DISABLE_AVX512IFMA=1` | 同上 | 6 | ×0.700（0.631–0.734）；抵掉之後 ×0.676（0.664–0.692） | ×0.812（0.736–0.850） | ×0.61–0.64 |
| `auto` ÷ `hexl` | n=2048 對等設定（5） | 6 | — | ×0.985（0.875–1.064） | ×0.93–0.95 |
| `auto` ÷ `hexl` | n=2048 升高模數的 preset（5） | 6 | — | ×0.984（0.964–1.030） | |
| `auto` ÷ `hexl` | n=8192 對等設定（2） | 6 | — | ×0.996（0.943–1.026） | |

- 計數：profile 的 52 次執行（`hexl`、`ifma`、`avx512`）的計數表完全相同，也和 40678cc 相同：每個 message 920 次主迴圈 transform、3,864.22 次乘加，每次 bootstrap 377,856 個 external product。
- IFMA52 engine 在 bootstrap 裡只讓 transform 段快了約 1–3%（抵掉時只用分解和搬移兩段是 ×0.988；同一個 process 裡交錯是 ×0.97，見下面），整個 bootstrap 在雜訊之內，沒有達到預期。所以檢查了三件事 [M]：
  - engine 有沒有用到：gdb 數第一次計時的 bootstrap（`auto`）裡的呼叫：HEXL 的 NTT 只有 base ring 的 external key switch 用的 8,192 次 forward 和 1 次 inverse；accumulator ring 的 NTT 全部是 IFMA52 engine，都從 `decompose_at` 呼叫。
  - 對齊：主迴圈交給 engine 的列 mod 64 都是 0，走 aligned 的 load／store（停下來之前記到的 912,220 次 forward、228,056 次 inverse 全部是）；只有 finalize 的 `Poly` 列（48 mod 64）走 unaligned，每個 message 1 次（921 次 transform 裡的 1 次）。`hexl` 下 HEXL 拿到的也是同樣對齊的列。
  - plan：forward CANON、inverse 0 次 reduction，和設計相同。
- 為什麼比預期小 [M]：用 repository 外的小程式，在同一個 process 裡交錯量 HEXL 和這一步的 `kern::AccNtt`（VAR8 的 Q，各 200 輪）：
  - 預期的 ×0.87–0.90 是 design_kernels 4.4 的微基準。那裡的 HEXL 是 out of place（`ComputeForward(y, x, 1, 1)` 先把 8 KiB 複製到 y 再原位算），原型的數字則扣掉了複製的時間；profile 報表的 `kernel NTT` 那一行也是兩邊 out of place。bootstrap 裡每 5 次 transform 有 4 次是 digit 列上的原位 forward，HEXL 這時不用複製：cache 熱的時候 engine ÷ HEXL 在 out of place 是 ×0.91–0.93，原位只有 ×0.93–0.96。
  - inverse 讀的是 16 MiB 的 accumulator 陣列裡的一列，不在 L1、L2，兩個 back end 都多花約 1 µs：cache 熱的時候 ×0.86，照 bootstrap 的順序是 ×0.92–0.95。
  - 照一層 P2 的順序（inverse、分解、4 次原位 forward、讀 160 KiB 金鑰的乘加）量，1 次 inverse 加 4 次 forward 合計 ×0.95–0.96。同一個 process 裡放兩個 scheme（`hexl` 和 `ifma`，各自的金鑰）交錯跑整個 bootstrap，transform 段抵掉之後是 ×0.966、×0.968（兩種建構順序各 8 輪）。U32 也一樣：cache 熱、out of place 的 ×0.62–0.69，照一層的順序 ×0.70–0.71，bootstrap 裡 ×0.70。
- 所以下一步（乘加）的成本模型要用 in situ 的 NTT 因子：IFMA52 的 CANON 約 ×0.95–0.99，U32 對關掉 IFMA 的 HEXL 約 ×0.70；同樣的順序裡 engine 的 forward 用 TWO_Q 是 ×0.95、RAW 是 ×0.89 [M]。這一步單獨在這台 VM 上大約只省 bootstrap 的 1–2% [Inf]，使用者要的約 1.3 倍要靠下一步的 blocked MAC。
- 兩個 process 成對交錯時，`auto` 的乘加段相對於分解和搬移段慢了約 1.6%（20 對中 18 對；同一個 process 裡交錯時是 ×1.00），抵掉了一部分 transform 的收穫。乘加的程式兩邊相同；engine 的表（約 88 KiB）讓之後配置的列換了位置（gdb：digit 列 mod 4096 差 128 bytes，都仍 64-byte 對齊），比較可能是這種配置位置的效應 [Inf]。下一步的 blocked MAC 要注意列之間的相對位置。
- 沒有 IFMA 的機器（用 `HEXL_DISABLE_AVX512IFMA=1` 模擬）上，`avx512` 已經讓整個 bootstrap 快了約 19%（×0.81）。
- `KERNELS` 的預設仍是 `HEXL`：這台 VM 上 `auto` 的整個 bootstrap 和 `hexl` 分不出來（×0.98–1.01），c8a 上的關卡 G-K0 也還沒有跑。
- 多執行緒（參考，各 2 次）：`THREADS=4` 的 n=2048 升高模數 preset，`BENCH_THREADS=1,4`、`OMP_WAIT_POLICY=passive OMP_PROC_BIND=close OMP_PLACES=cores`：`hexl` 的 T = 1 是 3.06、T = 4 是 0.93 ms／message，`auto` 是 2.74、0.87；報表寫 `affinity 4 CPUs`，沒有錯的超額警告（第二部分「報表的 CPU 數」）。
- R4-1 的 preset ÷ 對等設定在對齊之後的重量，見第 3 節 R4-1「VM 計時 [M]」的 2026-12-07 補記。

### R4-2 Kernel，b 部分：register blocking 的乘加（MAC）（plan W5；`include/kernels/`、`src/kernels/`、`include/ProfileReport.h`、`include/Tests.h`、`CMakeLists.txt`、`scripts/check_isa.sh`）

使用者第 2 項的第二步（plan W5）分兩段交付：先是乘加的 block 本身（本小節：介面和模式、每個 back end 的實作、上限、測試 `[kern-mac]`、profile 的微基準、in situ 的乘加量測），再來是把它們接進 P2／P0 的程式（每個 ring 的 MAC plan、工作區、32-bit 金鑰 panel、大小；接在本小節之後）。到本小節為止還沒有任何 bootstrap 的程式呼叫 block：每個 back end 仍走 a 部分的路徑，所以預設 build 和每個 back end 的輸出、`BITID` 行都不變（驗證見本小節最後）。

**block 是什麼**（design_kernels 5；plan 3.6；介面在 `include/kernels/abi.h`）：一次處理同一個同餘類裡 S 個相鄰的 source，在每個 slot（8 個一組，一個 zmm）上把它們和這一層金鑰的乘積加到它們影響的輸出上：
- scatter（2-bit 層 m ≥ 1，K = 4 個 one-hot 金鑰，每個 D 列）：o[s + v] += Σ_d a[s][d]·K_v[d]。運算元列 a[s][0] 是 source 本身（精確 gadget 的 P0-A 折疊），a[s][1..D−1] 是它的 digit 列。
- split（第一層，K = 4 = 2U，U = 2 個位移）：每個 source 先算 P_v = ⟨a[s], K_v⟩ 並取模，再 o[s + u] += X^{a_s}·P_{2u} + X^{−a_s}·P_{2u+1}（單項式的列由呼叫者給）。
- single（K = 1：P0 的 sign step、CMux 層和它們 j < rot 的 ksk_aut 步驟、奇數的 1-bit 層）：out[s] =（0、加數 add[s]，或額外乘積 x_s·y_s）+ Σ_d a[s][d]·key[d]，取模；S = 1..4（不到 4 個是 sign step 略過的列和列範圍的尾端）。
- 輸出 0..S−1 在 block 結束時完成，在暫存器裡取模之後原位寫回 source 的列；下一個 block 才完成的輸出以未取模的部分和留在 carry（K − 1 列；split 是 U − 1 列）。每個輸出在每個 slot vector 只讀寫一次（參照的程式每個金鑰都讀寫一次輸出，每個輸出另外再 `reduce_row` 一次），金鑰每 S 個 source 讀一次。

**模式**（plan 3.6）：FIRST 和 MIDDLE、LAST、LAST_TAIL 之一組合，共 6 種（程式裡寫成 `FIRST|MIDDLE` 等，下表寫成 FIRST + MIDDLE）：

| 模式 | 用在 | 前 K − 1 個輸出 | 繞回的項（s + v ≥ S） | 結尾 |
| --- | --- | --- | --- | --- |
| FIRST + MIDDLE | 類別（或 piece）的第一個 block | 是 head：不取模寫進 head 列（整個類別：工作區；split piece：seam 列） | — | 寫出 carry |
| MIDDLE | 中間的 block | 加上 carry 之後完成，取模寫回 | — | 寫出 carry；在類別中間結束的 split piece（i1 < M）的最後一個 block，carry 就是它的 tail |
| FIRST + LAST | 整個類別只有一個 block（M = S = 4） | 加上繞回的項之後完成 | 在暫存器裡加到輸出 0..K−2 | — |
| LAST | 整個類別的最後一個 block | 加上 carry 之後完成 | 合併金鑰 × source 的 automorphism，加到 head，完成的 head 輸出取模寫到類別的第 0..K−2 列 | — |
| FIRST + LAST_TAIL | 只有一個 block、在類別結尾結束的 split piece | 寫進 head 列 | 不取模寫進 tail 列，之後由 seam 的 fix-up 加到第一個 piece 的 head | — |
| LAST_TAIL | 在類別結尾結束的 split piece 的最後一個 block | 加上 carry 之後完成 | 寫進 tail 列 | — |

- 繞回的 source（s ≥ S − K + 1）讀 automorphism：`NttTables::aut_is_reversal`（`[ntt]` 檢查）成立時 aut(c) 的 slot 就是 c 的 slot 倒過來，所以 block 讀鏡像位置的 slot vector（N/8 − 1 − g），再把 8 個 lane 倒過來（`vpermq`），不必另外做 automorphism 的列（參照的程式每個繞回的 source 做 L 列，算在 SEG_MOVE）。digit 列在工作區裡，block 不會寫它；第 0 列是 source 本身，會被它自己的輸出原位覆寫，所以 LAST／LAST_TAIL 的 block 寫任何東西之前先把繞回的 source 的第 0 列複製到 `row0` 列（K − 1 列；M = 4 時也一樣）。
- 原位的規則：同一個 slot vector 的每個 load 都在它的每個 store 之前；`outs` 可以是 source 的第 0 列，`carry_out` 可以是 `carry_in`，`head_out` 可以是 `head`；沒有指標標成 `__restrict`（critique_feasibility 4.2）。single block 把 S 個和都留在暫存器裡到最後才寫，所以輸出列甚至可以是另一個 source 的列。
- 模式之間只差 carry、head、tail 和前 K − 1 個輸出的讀寫，用遮罩的 load／store（`vmovdqu64` 配全開或全關的 mask；關掉的 lane 不會碰記憶體）處理，一個 body 不分支。第一版用執行時的分支，GCC 把兩條路徑經過 stack 合併：IFMA52 D = 4／5 的 body 每個 slot vector 多了 3 次 stack 的 load 和 6 次 store [M]。

**K_0 推出時**（`P2_DERIVE_K0`）：scatter 不存 K_0，p_0 = a[s][0] + KC − Σ_{v≥1} p_v。KC 是 Q 的倍數而且不小於被減的和，所以 p_0 ≥ 0 而且 ≡ ⟨a[s], K_0⟩ mod Q；任何這樣的 KC 都給出同一個剩餘（引理 U）。block 用 KC = (K−1)·D·A·Q²（`bounds::derived_kc`，A 是 digit 列的上限，見下）：參照的 K3 = 3LQ² 只是 A = 1 的情形，digit 列是 TWO_Q（< 2Q）或 RAW（< 21Q）時它不夠大，p_0 會變成負的（mod 2^64 繞回），結果錯（critique_feasibility 3.4；下面的突變檢查）。split 在取模之後推導（P_0 = c + (K−1)Q − Σ P_v，和 `derive_p0` 相同）。

**乘法和取模**（design_kernels 5.2）：

| 算術 | 指令 | 乘積精確的條件 | 取模（和的上限） | TU |
| --- | --- | --- | --- | --- |
| IFMA52 | `vpmadd52luq`（乘積的低 52 bit） | 每個運算元列 A·Q² < 2^52 | Split52（< 2^63，Q < 2^39） | `ifma.cpp` |
| U32 | `vpmuludq` + `vpaddq`（兩個運算元各取低 32 bit） | A·Q ≤ 2^32 | DoubleMullo（< 2^62）；ifma back end 在 IFMA52 被拒絕的 Q（≥ 2^26）用 Split52（< 2^63） | `avx512.cpp`；`ifma_u32.cpp` |
| SCALAR | `uint64_t` 迴圈，`helper::mul_u32` 的乘積 | A·Q ≤ 2^32 | scalar（`LazyReducer` 的算法，< 2^62） | `scalar.cpp` |

- A 是運算元列的上限（以 Q 為單位）：第 0 列（source、sign step 的 D 列、CMux 的差、R 列）是標準剩餘，A = 1；digit 列看 forward 的輸出模式：CANON 1、TWO_Q 2、engine 的 RAW 21、HEXL 的 RAW（output factor 4）4。金鑰、單項式和額外乘積的兩個列都是標準剩餘。
- 和的上限（`include/kernels/Bounds.h`，128-bit 整數精確計算；`kern::block_verdicts`／`block_refusal` 把每一條列成判斷和不等式，給下一段的 plan 用）：scatter 存 K_0 時一個輸出 ≤ K·((Q−1)² + (D−1)(AQ−1)(Q−1))；推出 K_0 時 ≤ Q − 1 + KC + (K−1)·((Q−1)² + (D−1)(AQ−1)(Q−1))，且 KC < 2^62；split 的每個 P_v ≤ (Q−1)² + (D−1)(AQ−1)(Q−1)，每個輸出 ≤ K(Q−1)²；single 是 (Q−1)² + (D−1)(AQ−1)(Q−1) 再加 Q − 1（加數）或 (Q−1)²（額外乘積）。head、tail、carry 都是同一個輸出的部分和，不會超過輸出的上限。split piece 的 fix-up 用 `LazyReducer`（< 2^62）加 head 和前一個 piece 的 tail，所以會被切成 piece 的層，輸出的上限還要 < 2^62，即使 block 自己用 Split52（< 2^63）。
- 每個 Q 範圍可以用什麼（K = 4、D = 4／5 的 scatter，含 seam 的條件；`[kern-mac]` 在列出的每個 Q 都實際跑過 [P、M]）：

| Q | 例子 | IFMA52 | U32、SCALAR |
| --- | --- | --- | --- |
| < 2^23.8 | 論文 925,697、VAR2 5,308,417、VAR4 11,778,049 | CANON、TWO_Q、HEXL 的 RAW（A = 4）、engine 的 RAW（A = 21） | 全部 |
| 2^23.8 – 2^25.5 | VAR8 25,417,729 | CANON、TWO_Q、HEXL 的 RAW；engine 的 RAW 拒絕（21Q² ≥ 2^52） | 全部 |
| 2^25.5 – 2^26 | — | CANON（HEXL 的 RAW 到 2^25） | 全部 |
| 2^26 – 2^27.6 | 108,986,369（critique F3）、203,274,241 | 拒絕（Q² ≥ 2^52） | 108,986,369：A = 1、2、4（A = 21 時推出 K_0 的輸出 > 2^62）；203,274,241：A ≤ 4（RAW 的運算元 21Q < 2^32 剛好成立，但輸出的和超過） |

  拒絕時寫出違反的不等式和數字，例如 `scatter block (IFMA52, K=4, D=4, A=21) at Q = 25417729 (2^24.599): IFMA52 products: A Q^2 < 2^52 with A = 21 (A Q^2 = 13567279897866261) fails`。哪一種層用哪個 block、哪個 forward 模式，由整合那一段的 plan 依這些判斷決定（不成立的層型走參照的程式）。

**金鑰的存取**（design_kernels 5.3）：
- `PanelU32`：每一層每組金鑰（one-hot、合併）一個 64-byte 對齊的 `uint32_t` 陣列，排成 [g = slot vector][v][d][8 個 lane]：一個 slot vector 用到的 K·D 段是連續的（K = 4、D = 5 時 640 byte），一層的金鑰是一條連續的讀取，載入時用 `vpmovzxdq` 擴成 64 bit。`kern::KeyPanel::pack()` 從折疊後的 `Poly` 列打包，每個 word 都要 < Q（< 2^32），有一個不是就拒絕並寫出位置，panel 保持原樣。one-hot 的 panel 存 K 個（推出 K_0 時 K − 1 個）金鑰，合併的存 v ≥ 1（第一層 v ≥ 2）。P2 的 BSK 因此只要一半；誰用 panel、`Poly` 的金鑰何時釋放、報表和 `BITID` 的大小，見整合那一段。
- `RowsU64`：折疊後的 `Poly` 列本身（P0 路徑的 `bsk_sgn`、`bsk_pos`、`ksk_aut`，以及奇數 1-bit 層的 `p2_last`；design A5），一律用 unaligned 的 load（`Poly` 的列不保證 64-byte 對齊；原型的 RowsU64 block 用 aligned 的 load）。
- 現在 instantiate 的組合：scatter、split 用 PanelU32，single 用 RowsU64；表裡其他組合是 null，查表時丟例外。K = 8（Stack A）會是表的第二個 K 欄，同一個 template（S = min(max(S_pref, K), M)，critique F5）。

**函式表和編譯時間**：每個 kernel TU 每種 MAC 算術匯出一個 `kern::BlockSet`（`abi.h`：名稱、和的上限 `sum_bits`、`scatter[K][金鑰存取][推出][模式][D]`、`split[...]`、`single[金鑰存取][額外項][S − 1][D]`）；`Table` 的 `const void* blocks` 換成 `const BlockSet* mac[3]`（依 SCALAR、U32、IFMA52）。D 的欄位是 2..8 各一個，再加一個執行時給 D 的通用版（D = 1、9..16）。`kern::scatter_fn`／`split_fn`／`single_fn` 依形狀查表，形狀不在表裡時丟 `std::invalid_argument`。
- 每個 entry 在執行時檢查它要讀寫的每一列（運算元、panel、輸出、carry、head、tail、複製的列、加數、額外乘積的列）是否 64-byte 對齊：全部對齊時跑 aligned 的版本，否則跑 unaligned 的通用版本（`[ep]`、`[threads]` 的測試傳 `std::vector` 的列）。`RowsU64` 的金鑰一律 unaligned 地讀，不在這個檢查裡。
- 不是每個表項都有自己的 body：類別內部的 block（FIRST|MIDDLE、MIDDLE）在 D = 2..8 各有自己的；繞回的形狀（LAST、LAST_TAIL 和它們的 FIRST 版本：每個類別或 piece 一個 block；preset 的每一層 M ≥ 32，最多 8 個 block 裡有 1 個）和 single 的 S = 1..3 用通用版；FIRST 位元和 LAST／LAST_TAIL 是 body 的執行時參數（上面的遮罩）。完整的組合（6 種模式 × 8 個 D 欄位 × 對齊與否 × 推出與否，scatter、split、single 各一份）讓 ifma TU 單獨要 47 秒才編完（整個專案原本 12 秒；模式改成執行時參數之後的中間版本，ifma TU 24.7 秒，整個 build 28 秒）[M]，而 bitid 的整個矩陣有約 100 次 build。現在每種算術約 80 個 body，ifma back end 的兩種算術分在兩個 TU：`ifma.cpp`（NTT engine、Split52、IFMA52 的 block 和函式表）和 `ifma_u32.cpp`（U32 配 Split52 的 block，用 `constinit` 的常數匯出，ifma 的表存它的位址：kernel TU 在程式啟動時不執行任何程式碼），可以平行編譯，各約 6 秒；n=2048 對等設定的 BOOTSTRAP build 從 11.8 秒變成 15.1 秒 [M]。
- kernel TU 的其他規則不變：`-fno-lto`、自己的 namespace、不用 STL、只 include `abi.h` 和 `impl.h`；`scripts/check_isa.sh` 把 `ifma_u32.cpp` 算成 ifma 類的 TU。

**暫存器**（critique_feasibility 4.1）：IFMA52、K = 4、S = 4、K_0 存的 scatter body 在 D = 2..5 沒有任何 `zmm` 的 spill（原型的 0 保留），D = 6／7／8 每個 slot vector 有 8／22／42 次 stack 存取；推出 K_0 的 D = 4／5 有 2／4 次。U32 的 block 本來就會 spill（原型也是），只記錄不調：avx512（DoubleMullo）K_0 存的 D = 4／5 是 46／84 次，ifma 的 U32（Split52）62／102 次 [M，objdump；`check_isa.sh` 每次都印這張表，IFMA52 的 D ≤ 5 有 spill 時警告]。

**為什麼逐位元相同**（design_kernels 3）：每個乘積在選定的算術下精確、每個和都在取模的上限以下（上面的判斷），所以 block 取模之後的輸出就是同一組乘積之和的標準剩餘，和參照的程式（`src/P2.cpp`、`src/NTRU.cpp`）的值相同（引理 U），和加的順序無關。head、tail、carry 只在 block 之間傳遞部分和，由下一個 block 或 fix-up 加完再取模；推出 K_0 時任何不小於被減數的 Q 的倍數都給出同一個剩餘；原位寫回由「同一個 slot vector 先讀完再寫」保證，繞回的 source 讀不會被寫的 digit 列和事先複製的第 0 列。

**測試 `[kern-mac]`**（T3；每個 TEST build，排在 `[kern-red]` 之後，只用測試自己的產生器，其他群組的金鑰不變）：硬體能跑的每一組 block（scalar；avx512 的 U32；ifma 的 IFMA52 和 U32；和 `NTRU_KERNELS` 無關），在 Q = 925,697、5,308,417、11,778,049、25,417,729、108,986,369、203,274,241 和這個 build 的 Q，對照逐項計算的參照（每個乘積 (a mod Q)(b mod Q) mod Q，128-bit；推出的 K_0 是 c − Σ_{v≥1}；繞回的項是合併的金鑰乘倒過來的 slot）：
- 整個類別和切成 piece 的類別，每種模式都跑到，而且連續兩個以上的 block 傳 carry：scatter 和 split 在 M = 16 的整個類別（FIRST|MIDDLE、MIDDLE、MIDDLE、LAST）、piece 4 + 8 + 4 和 8 + 8（MIDDLE 把 carry 寫進 tail、FIRST|LAST_TAIL、LAST_TAIL，最後做 seam 的 fix-up）、M = 4（FIRST|LAST）；K_0 存的和推出的；D = 1..9（1 和 9 是通用版）；digit 列在每個被接受的上限（A = 1、2、4、21）用最大值（全部 Q − 1 和 AQ − 1），A = 1 另外用隨機值；不對齊的列、不對齊的 panel、直接用通用版的表項、LAST 原位完成 head。每個輸出都等於參照；每個 block 留下的未取模的列（head、tail、carry）≡ 參照的部分和 mod Q，而且在 plan 的上限以下（看到的最大值到 2^61.39）。
- single：S = 1..4、D = 1..9、三種額外項；輸出另外寫、原位寫在第 0 列、寫在加數或額外乘積的列、寫在下一個 source 的列；不對齊的列；A > 1 的最大值；金鑰用 `std::vector` 裡不對齊的列（像 `Poly`）。
- 函式表：4 組 block 的 1,152 個表項（每組 288 個：scatter、split 各 2 × 6 × 8，single 3 × 4 × 8）都在，其他金鑰存取的是 null；查表拒絕 K = 8、表裡沒有的金鑰存取、不合法的模式、D 不在 1..16、S 不在 1..4。`KeyPanel::pack` 的排列逐 word 相同，拒絕 ≥ Q 的 word 和 null 的列，panel 保持原樣。
- 上限在邊界上和外一步（另外用 128-bit 算）：IFMA52 的 A·Q² < 2^52（A = 1 時到 Q = 2^26 − 1）、U32 的 A·Q ≤ 2^32（A = 21 時到 204,522,252）、U32 scatter 的輸出 < 2^62（到 2^29）和 < 2^63（到 759,250,125）、有 seam 時 < 2^62、TWO_Q 推出 K_0 的 KC = 24Q² 和輸出、split、加額外乘積的 single，以及設計的例子（VAR8 的 TWO_Q 可、RAW 拒絕；VAR4 的 RAW 可；108,986,369 拒絕 IFMA52、接受 U32）。
- 結果 [M]：n=2048 VAR8 P2 TEST build 27 項全部通過（約 15 秒）；F3 的 P2 build（Q = 108,986,369）和 U32 邊界的 build（Q = 203,274,241，寬度 7,7,7,7）也各 27 項全部通過。
- 測試抓不抓得到錯（在 repository 外的副本裡一次改壞一處，n=2048 VAR8 P2 的 TEST build，`NTRU_TESTS=kern-mac`）[M]：carry 寫到錯的 carry 列，27 項中 22 項失敗；丟掉 v = K − 1 的繞回項，22 項；KC 用今天的 3LQ²（A = 1）而 digit 列在 TWO_Q／RAW 的上限，23 項（p_0 變負、mod 2^64 繞回：head 列到 2^64，輸出錯；另加上限的檢查）；反轉的 load 少了 lane 的反轉，16 項（每一組向量的 block；scalar 沒有 lane）；single block 每個 source 算完就寫（在下一個 source 的 load 之前），22 項（輸出寫在下一個 source 的列的情況）；entry 不看對齊一律跑 aligned 的版本，不對齊的測試直接 segmentation fault；繞回的 source 從被原位覆寫的第 0 列讀（不用複製的列），22 項。

**Profile 報表**（`ENABLE_PROFILE`；`include/ProfileReport.h`、`src/kernels/bench.cpp`）：
- NTT 的兩行（HEXL 和 kernel engine）改成兩邊都原位（in place）計時，行裡寫出 `in place`：HEXL out of place 的呼叫會先複製 8 KiB 的輸入，以前讓 engine 那一行看起來比 bootstrap 裡好 3–4 個百分點（a 部分「VM 計時」的 F-T5）。這些是報表行，不是 `BITID` 行。
- 新的三行（R4-3 b 部分之後是四行，見那一節）是 block 的熱微基準，行裡標明 `hot micro-benchmark ... not the in-situ cost`：scatter MIDDLE、split MIDDLE（第一層）、single 加加數，K = 4、S = 4、D 是這個 build 的位數；每行列出參照（`helper.h`，照參照程式的呼叫方式）和硬體能跑的每一組 block，每個 source 的 µs 和比值。計時在 library 的 TU（`src/kernels/bench.cpp`，用 library 的編譯選項）：`main.cpp` 沒有 `-march=native`，參照的迴圈在那裡編會慢 2–3 倍，不是參照程式實際的速度。例如 n=2048 對等設定、`NTRU_KERNELS=auto` 的一次執行（開發 VM，熱的，不是 in situ）：scatter 參照 6.07 µs、IFMA52 1.45（×0.24）、U32 + DoubleMullo 2.36（×0.39）；split 6.78、1.81（×0.27）、2.59（×0.38）；single 1.54、0.72（×0.47）、0.74（×0.48）[M]。scalar 的 block 比參照慢：scatter、split ×1.8–2.3，single ×4.3–4.7（這一次和審查時 validator 的兩次執行，熱的微基準 [M]；審查與修正的 VM-VM-1）：scalar TU 沒有 AVX-512 也沒有 `-march`，參照卻是 `-march=native` 自動向量化的，所以在有 AVX2 的機器上 scalar 的 block 也不會比參照快 [Inf]。scalar back end 照 spec A4 用它們（整合那一段的 plan），`auto` 在沒有 AVX-512 的 CPU 上會選到它（見整合那一段的「為什麼 `KERNELS` 預設仍是 `HEXL`」）。

**In situ 的乘加 [M]**（開發 VM，進入整合之前的關卡；不是論文數字）：repository 外的程式（從 a 部分計時的 `ntt_cold.cpp` 改寫，連結 n=2048 對等設定的 library）跑對等設定的三個中間層（m = 1、2、3：M = 1024、256、64，K = 4、D = 5、Q = 25,417,729），兩份 16 MiB 的 accumulator 陣列各走一條路：參照照 `p2_mid_piece`（K_0 存的、整個類別）一個呼叫一個呼叫地重現（HEXL 的分解；`inner_product_accum` 加進 head／ring 列，繞回的 source 的 automorphism 列乘合併的金鑰（automorphism 本身算 SEG_MOVE，不計時），`reduce_row`，類別結束時 head 取模）；block 用表裡的 IFMA52 或 U32 block，整個類別 FIRST|MIDDLE、MIDDLE…、LAST（合併金鑰、倒過來的 lane、第 0 列的複製、完成 head），panel 從同樣的金鑰列打包，block 的工作列每列錯開 64 byte。金鑰照 BSK 的排法放（46 個金鑰係數 × 4 層，每列分開，48.52 MiB；panel 24.26 MiB），第 r 輪用第 r mod 46 個係數，所以每一層都從記憶體讀一次它的金鑰；digit 列由 accumulator 列真的分解出來。只計乘加（rdtsc）；兩條路在每一層裡每 64 個 source 交錯，偶數輪參照先、奇數輪 block 先；每一層之後比較兩個陣列（memcmp），每次都相同。

| block | 輪數 | 三層合計 block ÷ 參照（成對的中位數，最小–最大） | 第 1／2／3 層 | 每個 source：參照／block |
| --- | --- | --- | --- | --- |
| IFMA52 + Split52 | 300 | **×0.275（0.219–0.306）**；參照先 0.2745、block 先 0.2748 | 0.265／0.272／0.287 | 5.00／1.38 µs |
| IFMA52，TWO_Q 的 digit 列 | 200 | ×0.270（0.200–0.465） | 0.258／0.267／0.283 | 5.39／1.45 µs |
| U32 + DoubleMullo（avx512） | 300 | **×0.402（0.312–0.514）**；參照先 0.4024、block 先 0.4013 | 0.391／0.400／0.415 | 4.90／1.98 µs |
| U32 + DoubleMullo，`HEXL_DISABLE_AVX512IFMA=1` | 200 | ×0.400（0.357–0.489） | 0.388／0.396／0.413 | 5.11／2.06 µs |
| U32 + Split52（ifma 的第二個 TU） | 200 | ×0.401（0.330–0.495） | 0.387／0.398／0.415 | 4.92／1.97 µs |

- 熱的微基準（上面的 profile 行：IFMA52 ×0.22–0.24、U32 ×0.38–0.39）和 in situ 差約 3 個百分點：in situ 時兩條路都要等冷的 accumulator 列和串流進來的金鑰，block 省的是同樣的乘積以外的讀寫和取模。M = 64 的第 3 層比第 1 層高 2 個百分點：每 16 個 block 有一個 LAST（通用的 body、完成 head）。TWO_Q 的 digit 列不改變乘加的時間（它省的是 NTT 的最後一步）。
- 這是中間層的乘加。bootstrap 的乘加段還有第一層（split）和 P0 型的乘積，整個 bootstrap 的比值在整合之後的計時階段量。

**`scripts/check_isa.sh`**：block 和 NTT engine 一樣依定義它們的 object 歸屬 TU，所以「`vpmadd52` 只在 ifma 類的 TU（`ifma.cpp`、`ifma_u32.cpp`）、scalar 沒有 `zmm`、每一對 kernel TU 之間的 ODR」都涵蓋它們；另外印出上面的 spill 表（資訊）。

**驗證（這一部分，開發機）[M]：**
- TEST（全部群組）：n=2048 VAR8 P2 序列 build（程式是 fc966c7）在 `NTRU_KERNELS=hexl` 和 `auto`（→ ifma）下各 177 項全部通過（a 部分的 150 項加上 `[kern-mac]` 的 27 項）。critique F3 的 P2 build（`-DACC_Q=108986369 -DACC_WIDTHS=7,7,7,6 -DAUT_WIDTHS=7,7,7,6`）和 U32 邊界的 build（`-DACC_Q=203274241 -DACC_WIDTHS=7,7,7,7 -DAUT_WIDTHS=7,7,7,7`）：`[kern-mac]` 各 27 項全部通過（IFMA52 寫出拒絕的不等式，U32 和 scalar 的 block 都跑）。
- 逐位元（`scripts/bitid.sh check S3a_6acfae1.txt --quick`，從 fc966c7 的 clone）：預設 build 10 組 PASS，771 行相同，沒有改變、缺少或新增的行（`kernels=hexl in 10 runs`）；同一個 build 目錄加 `--env 'NTRU_KERNELS=auto'`：10 組 PASS，每一行都相同（`kernels=ifma in 10 runs`）。這一部分還沒有程式呼叫 block，這兩項確認新的 TU、函式表和報表的改動沒有改變任何輸出。
- Profile build（n=2048 對等設定，`FIXED_SEED=7`）：`hexl` 和 `auto` 的 `CIPHERTEXT_HASH` 都是 golden 的 `130a55edc5127671`，報表印出原位的 NTT 行和 block 的三行。
- `scripts/check_isa.sh`：PASS（4 個 kernel TU 都沒有 weak／COMDAT 符號，`vpmadd52` 只在兩個 ifma TU，scalar 沒有 `zmm`；spill 表如上）。
- 計時只有上面 in situ 的乘加（開發 VM 閒置，`taskset -c 2 nice -n 10`）；整個 bootstrap 的計時在整合之後的計時階段。

**b 部分的整合：每個 ring 的 MAC plan，P2 和 P0 的程式改用 block**（`include/kernels/Kernels.h`、`src/kernels/dispatch.cpp`、`include/NTRU.h`、`src/NTRU.cpp`、`src/P2.cpp`、`src/P2_ref.cpp`、`main.cpp`、`include/Tests.h`）

沒有新選項：`KERNELS`／`NTRU_KERNELS` 照舊選 back end。`hexl`（預設）每一層照舊走參照的程式（R4-5 和 a 部分的 body）；其他 back end 在 block 的上限成立的層型改用上面的 block，輸出逐位元相同（驗證見本小節最後）。

**MAC plan**（`kern::plan_mac`、`kern::MacPlan`）：
- 每個 ring 一份，放在 `AccRing::mac`，和 NTT engine（`eng`）、參照的 plan（`ref`）並列。scheme 的 ring（`acc_ring()`）指向 `kplan.mac`（`make_plan` 在建構、`gen_gadget_matrix()`、`rebind_kernels_for_test()` 時連同它一起做）；`[p4b-bounds]` 在其他模數的 ring（`TestRing::ring()`）沒有 MAC plan，所以不論 `NTRU_KERNELS` 是什麼都測參照的程式；`[kern-layer]` 為每個 back end 各做一個 ring（它自己的 MAC plan 和 NTT engine，同一組金鑰）。plan 在任何平行區域之前做好，之後只讀。
- 層型有 7 種：P2 第一層（split block）和 P2 的層 m ≥ 1（scatter block），各分 K_0 存的和推出的（測試在每個 build 都跑兩種）；single block 的三種：CMux 步驟（加 acc_j；P0 的 CMux 層和 P2 奇數的 1-bit 層）、ksk_aut 步驟（沒有額外項；CMux 層 j < rot 的列）、P0 的 sign step（額外乘積 ACC·NTT(X^a)，原位）。
- 每種層型依序試 back end 的 block 組和 forward 模式，取第一個「每個上限都成立」的（`kern::block_refusal`：乘積、和、推出 K_0 的 KC、會切成 piece 的層的 seam 和（< 2^62），加上取模方法對 Q 的限制）。block 組照 back end 的順序：ifma 是 IFMA52，再 U32 + Split52；avx512 是 U32 + DoubleMullo；scalar 是 SCALAR。forward 模式從最懶的開始：kernel engine 是 RAW（A = 21）、TWO_Q（A = 2）、CANON；HEXL 的 NTT（scalar back end，或 engine 被拒絕時）只有 RAW = output factor 4（A = 4）和 CANON。都不成立時那種層型走參照的程式，plan 寫出每一組被拒絕的不等式。`hexl`、N ≠ 1024、D 不在 1..16 時每種層型都走參照；automorphism 不是 slot 的反轉（`NttTables::aut_is_reversal`，`[ntt]` 檢查）時 P2 的層型走參照（繞回的 source 要倒過來讀），single 不受影響。
- forward 模式屬於每個分解的使用者：一個 source 的 digit 列只給它那一層的 block 用，所以每種層型有自己的模式；參照的程式一律 CANON（`helper.h` 的 `mul_u32` 和它的上限都假設標準剩餘）。single 的上限用 accumulator 和 automorphism 兩個 gadget 中較長的 D 檢查；比它長的 gadget（測試的 15 位 gadget）走參照。
- 選出來的結果（scatter，D = 5：n=2048 對等設定的 gadget；`[kern-layer]` 的第一項檢查這些點和邊界）：

| Q | ifma | avx512 | scalar |
| --- | --- | --- | --- |
| 論文 925,697、VAR2 5,308,417、VAR4 11,778,049（到 21Q² < 2^52 的最後一個 Q = 14,644,354） | IFMA52，RAW（A = 21） | | |
| VAR8 25,417,729（到 2Q² < 2^52 的 47,453,132） | IFMA52，TWO_Q（21Q² ≥ 2^52） | U32 + DoubleMullo，RAW（A = 21；HEXL 的 NTT 時 A = 4） | SCALAR，RAW（HEXL 的 NTT，A = 4） |
| 47,453,133 – 67,108,863（2^25.5 – 2^26） | IFMA52，CANON | | |
| 108,986,369（critique F3） | U32 + Split52，RAW（IFMA52 拒絕：Q² ≥ 2^52） | | |
| 203,274,241 | U32 + Split52，TWO_Q（RAW 的運算元 21Q < 2^32 成立，但和 340Q² ≥ 2^63） | | |

  空格是 `[kern-layer]` 沒有單獨檢查的組合，plan 照同樣的規則選；每個 build 實際的選擇都在它的 `kernels:` 行（驗證的 build 見本小節最後）。
- **plan 行**：`kernels:` 的 MAC 部分取代 a 部分固定的 `MAC helper.h (...)`：每種層型的路徑、block 組、金鑰的存取（P2：u32 panel；single：8-byte 的列）、digit 列的模式和上限、推出 K_0 的 KC、D 不在 2..8 時的警告（通用的 runtime-D body：正確但較慢）；S = 4、piece 的對齊 min(4, M)、繞回的 source 倒過來讀；最後 `MAC bounds:` 列出這個 build 用到的層型的每一個判斷和不等式。a 部分 bounds 段的三個 `(S3b)` 項拿掉了（它們現在是 MAC plan 的判斷）。例如 n=2048 對等設定、`NTRU_KERNELS=auto`（實際是一行，這裡斷開、省略一部分）：
```
  kernels: ifma (requested auto by NTRU_KERNELS=auto: the CPU has AVX-512 IFMA) | ... | NTT IFMA52 engine (HEXL's tables,
    no per-stage correction): forward output mode per consumer (MAC), inverse 0 sum-path reductions; U32 inverse plan: 1
    (after stage 6) | MAC per layer type: P2 layer 0: split blocks IFMA52 + Split52, keys u32 panels, digit rows TWO_Q
    (below 2Q); P2 layers m>=1: scatter blocks IFMA52 + Split52, keys u32 panels, digit rows TWO_Q (below 2Q); CMux steps:
    single blocks IFMA52 + Split52, keys 8-byte rows, digit rows TWO_Q (below 2Q); ksk_aut steps: ...; sign step: ...;
    tests only: P2 layer 0 (K_0 derived): ...; P2 layers m>=1 (K_0 derived): ..., KC=(K-1)DAQ^2=19381828425523230; S=4
    sources per block, pieces aligned to min(4,M) sources (par::layer_align(4,K,M)), wrapped sources read lane-reversed
    (row 0 copied) | MAC bounds: P2 layer 0: IFMA52 products A Q^2 < 2^52 with A = 2 (A Q^2 = 1292121895034882) yes;
    split P_v (Q-1)^2 + (D-1)(A Q - 1)(Q-1) = 5814548171808768 < 2^63 yes; split output K (Q-1)^2 = 2584243586727936 <
    2^63 yes; seam fix-up (LazyReducer) head + tail <= 2584243586727936 < 2^62 yes. P2 layers m>=1: ... | bounds at ...
```
  `hexl` 的那一段是 `MAC helper.h (u32 products, LazyReducer): the reference bodies of every layer type`。

**P2 的層**（`src/P2.cpp`）：
- `p2_layer0`／`p2_layer2` 先問 ring 的 plan（`AccRing::blocked`）：這一層的層型（第一層或 m ≥ 1，金鑰的 K_0 形式）走 block 時，在平行區域之前查好 6 種模式的表項，`run_layer` 的每個 piece 跑 `p2_first_blocks`／`p2_mid_blocks`；否則跑參照的 `p2_first_piece`／`p2_mid_piece`（沒有改）。
- 一個 piece 是同一個類別裡相鄰的 source，長度是 A = min(4, M) 的倍數（M ≥ 4），切成 S = 4 個一組的 block：先把 4 個 source 分解（digit 列寫進 block 的工作列，用 plan 給這種層型的模式），第一層另外算 4 個 source 的單項式（`monomial_pair`，SEG_MOVE），然後呼叫一次 block。模式照 plan 3.6：第一個 block 是 FIRST（head：整個類別用工作區的列，split piece 用 seam 列）；最後一個 block 在整個類別是 LAST（完成類別的前 K − 1 個輸出，寫到類別的第 0..K−2 列；第一層是第 0 列），在類別結尾結束的 split piece 是 LAST_TAIL（繞回的項寫進 tail），在類別中間結束的 split piece 是 MIDDLE，carry-out 就是它的 tail；其他是 MIDDLE。類別和 block 的順序和參照的程式相同（整個 piece 照舊一個類別、一個 block 地做）。
- seam 的 fix-up（`p2_fixup`）不變：reduce(head + 前一個 piece 的 tail)，用 `LazyReducer`。plan 已經檢查 head + tail < 2^62（seam 的判斷），所以不先各自取模（`split_reduce = false`）。
- S = 4 對每個 K = 4 的層都一樣，所以多執行緒的對齊仍是 `layer_align(4, K, M) = min(4, M)`，`plan_layer`、快取的 plan 和 `[threads]` 的測試都不用改。
- K_0 的形式：`P2Layer` 多了明確的 `k0_derived`（`make_p2_layer` 和測試的隨機層設定）。以前看 `onehot[0]` 是不是空的；金鑰釋放之後每一層的 `onehot[0]` 都是空的，所以 `src/P2.cpp`、`src/P2_ref.cpp`、`include/Tests.h` 的每一處都改用旗標，參照的程式另外檢查旗標和金鑰一致。

**P0 的 sign step、CMux 層、奇數的 1-bit 層**（`src/NTRU.cpp`）：
- sign step（`sign_rotate_ntt` at a ring）：plan 走 block 時，每個執行緒的列範圍裡 a ≠ 0 的列（略過的規則不變）每 4 列一組：每列照舊算 m = NTT(X^a) 和 D = ACC·(NTT(X^−a) − m)（寫在 block 的工作列），分解 D，然後一個 single block：ACC_k ← ⟨D_k 的運算元列, bsk⟩ + ACC_k·m_k，原位寫回 ACC_k（和參照一樣，額外乘積的運算元就是輸出；block 在同一個 slot vector 先讀完每一列才寫）。範圍的尾端剩 1–3 列時用 S = 1..3 的表項。(Q−1)(2Q−1) < 2^62 的拒絕照舊（D 列的乘法沒有變）。
- CMux 層：`cmux_layer_ntt` 多了 ring 的版本（ring 的 gadget 給 CMux 步驟，`AccRing::g_aut` 給 ksk_aut 步驟；scheme 的版本就是 `acc_ring()` 的）。CMux 步驟和（j < rot 的列的）ksk_aut 步驟都走 block 時，每 4 列一組，一組不混 j < rot 和 j ≥ rot 的列：j < rot 的列先算 R_j = aut(ACC_{n−rot+j})、分解（`gadget_aut`）、一個 ksk_aut block 寫進 4 個 KS 列（CAT_AUTKS），再 D_j = KS_j − ACC_j；j ≥ rot 的列 D_j = ACC_{j−rot} − ACC_j；然後分解 D 列，一個 CMux block：buf_j = ⟨D_j 的運算元列, bsk⟩ + ACC_j。out of place，列怎麼分都可以。參照的 `cmux_layer_rows` 改呼叫 `ep_ring(ring, g, ...)`：對 scheme 的 ring 就是以前 `ep_ntt` 的那些呼叫（同樣的 engine、Q、reducer、計數）。
- `ep_ntt`／`ep_ring`（一次一個 external product：`[ep]` 的測試，以及參照路徑裡 plan 走 block 的步驟）：plan 走 block 時用 S = 1 的 single block，digit 列在 `w.dig`。同時給加數和額外乘積時（介面允許，現在沒有呼叫者這樣做）走參照的 body：single block 只收一個額外項（審查後，R-R6）。
- 運算元列由 `AmortizedScheme::mac_operands()` 給（plan 3.5：精確 gadget 是 source 本身加 digit 1..L−1；Stack A 的近似 gadget 是全部 L 個 digit 列）；block 的程式和 `ep_ntt`／`ep_ring` 的 block 路徑用它，參照的程式沒有改。

**工作區**（`include/NTRU.h` 的 `BlkRows`）：`ThreadWs` 多了 `blk`，只在 ring 的 plan 走某個 block 時由 `prepare_blk()`（序列地）配置，所以 `hexl` 的工作區（和報表 `threads:` 的 `context: workspaces`）不變。排法：17 個固定的列（P2：carry 3、head 3、第 0 列的複製 3、單項式 8；single：KS 4、R 4、D 4、m 4；兩者不會同時用，所以共用），每列後面多 8 個 word，相鄰的列 mod 4096 差 64 byte；然後是 4 個 source 的 digit 列，每個 source 的 F 列連續（分解寫 N-word 的列），source 之間也錯開 64 byte。block 會寫的列（carry、head、複製的列、KS）排在前面，只讀的排在後面。對等設定（F = 4）每個執行緒 265 KiB；這時 P2 的層不再用參照的 `p2` 列（136 KiB）。第一層的乘積在暫存器裡，不需要 design 列的 P 列。

**金鑰的 panel 和記憶體**：
- `P2Layer` 多了 `onehot_p`、`merged_p`（`kern::KeyPanel`：one-hot 的 v0..3（推出 K_0 時 v0 = 1）、合併的 v = 1..3（第一層 2..3），每個 L 列）和 `poly_released`。`make_p2_layer` 在折疊之後打包，只在 plan 讓這一層的層型走 block 時；`AmortizedScheme::pack_p2_layer()` 是同一個打包（測試的隨機層也用它）。
- `gen_bs_key_p2`：plan 讓這個 build 的兩種 P2 層型（第一層和 m ≥ 1，build 的 K_0 形式）都走 block、又沒有 `set_keep_poly_keys(true)` 時，每一層打包之後立刻釋放它的 `Poly` 金鑰。一層一層地放，兩種格式不會同時整份存在，所以 peak RSS 跟著 BSK 下降（驗證見下）。`hexl`、任何一種 P2 層型走參照、或設了 `keep_poly_keys`（測試；要在 `gen_bs_key_p2()` 之前）時保留。奇數 1-bit 層的 `p2_last` 和 P0 的金鑰（`bsk_sgn`、`bsk_pos`、`ksk_aut`）一直是 `Poly` 的列（RowsU64），所以 n=8192 對等設定的 BSK 是 15,335,424 byte = 14.625 MiB（報表四捨五入到偶數印 14.62；design 寫的 14.22 是把 `p2_last` 也算成 panel），28.44 MiB 的一半多一點。
- 需要 `Poly` 金鑰的程式（參照的 body、`P2_ref` 的基準、`rebind_kernels_for_test()` 換到要用參照的 back end）遇到已釋放的層丟出清楚的例外，寫出要 `set_keep_poly_keys(true)`。產生金鑰之後讀 P2 金鑰的地方都檢查過：`measure_amortized` 改算 panel；FAILURE_PROBABILITY 的 probe 和 two-key 的程式不讀 P2 的金鑰。
- `AmortizedScheme::rebind_kernels_for_test(kern::Backend)`（只給測試）：產生金鑰之後換 back end（`set_kernels()` 仍然拒絕）：新的 plan 和 NTT engine；新的 plan 走 block 的層沒有 panel 時從保留的 `Poly` 金鑰打包。panel 的 word 對每一組 block 都一樣，所以已有的 panel 直接沿用。

**大小和 `BITID`**：沒有任何 `BITID` 行改變或新增：`size.bsk_bytes` 等 `size.*` 行仍是從參數算出的 8-byte 數字。參數報表的 `sizes` 行在 P2 的層存成 panel 時印出實際存的格式和 back end，例如 n=2048 對等設定、`NTRU_KERNELS=auto` 的 `BSK 24.26 MiB as u32 panels (ifma; 48.52 MiB as 8-byte words)`，`keys` 也照實際的算；`measure_amortized`（`ENABLE_MEMORY_CHECK`）印出 panel 的 byte 數。沒有 panel 時（`hexl`、P0 的 build）兩者和以前逐字相同。不同 back end 的報表只在 `kernels:` 行、`sizes` 行（存的格式）、`threads:` 的 context 行（工作區的 byte 數）和計時的行不同。

**Profile**：block 的呼叫算 SEG_MAC（LAST 類的 block 在裡面複製第 0 列；參照做的 automorphism 列算 SEG_MOVE），分解照舊算 SEG_NTT／SEG_DECOMP，單項式、automorphism、減法算 SEG_MOVE。`PROF_COUNT_MAC` 照參照的程式每個 source 計：K_0 存的 K·L，推出的 (K−1)·L 再加每個繞回的 pair L；第一層再加 K 個單項式乘積和繞回的 source 的合併乘積；sign step 每列 1 + (L + 1)；CMux 和 ksk_aut 步驟每列 L、L_aut。每個 message 的計數在每個 back end 都相同（驗證見下）。

**為什麼逐位元相同**：block 本身見上面。整合的部分：(1) plan 只在每個上限都成立時選 block，而 digit 列用的就是檢查過的模式（A 和推出 K_0 的 KC 都照那個模式算）；(2) 每一層的類別和 block 照參照的順序，每個 source 的運算元列、金鑰（panel 是同一組折疊後的 word）和單項式都和參照相同，輸出只是同一組乘積之和換一種加法順序（引理 U）；(3) kernel 呼叫之間存下的值都是標準剩餘（accumulator 列、fix-up 之後的列），未取模的部分和只在 carry、head、tail 列，它們的上限 plan 檢查過（含 fix-up 的 < 2^62）；(4) sign step 原位寫回，block 先讀完同一個 slot vector 的每一列才寫。

**測試**：
- `[kern-layer]`（T4）：硬體能跑的每個 back end（scalar；avx512；ifma；不看 `NTRU_KERNELS`，`HEXL_DISABLE_*` 也清掉）各一個 ring，同樣的 accumulator 和同樣的金鑰，和參照的 body（沒有 MAC plan 的 ring、HEXL 的 NTT）比 memcmp（全部 n × N 個 word）：(0) `plan_mac` 在每個 Q 範圍和邊界的選擇（上表）和拒絕；(1) scheme 的金鑰（`make_p2_layer`，build 的 K_0 形式，打包），每個 2-bit 層加上每個類別 source 最少的那一層（n=2048：M = 4，一個 FIRST|LAST；n=4096：M = 8，FIRST|MIDDLE 再 LAST），每個 digit，整個類別；(2) 同樣的層、隨機金鑰，K_0 存的和推出的，切成 piece：模擬的 P = 1、3、7、64、n/A 個 owner，正反兩種順序，新的和填滿 stale 值的工作區，OpenMP build 再加真的 T = 2、3、4；(3) 奇數的 1-bit 層（`cmux_layer_ntt`，rot = 2^(ℓ_pos−1)，j < rot 經過 ksk_aut），P = 1、2、3、7、64 個列範圍；(4) P0 路徑：兩個金鑰係數的 sign step 和每個 CMux 層，每一層之後比對整個陣列的 hash（P = 1、3 反向、7，OpenMP build 再加 T = 4）；(5)（審查後）`ep_ntt` 同時給加數和額外乘積，每個 back end 都等於只給額外乘積的結果加上加數。(0) 審查後另外檢查 seam 的上限：只有它不成立的三個情況（見「審查與修正」的 R-R1）。
- `[kern-boot]`（T5）：每種模式產生一次金鑰（`set_keep_poly_keys(true)`）：P0 NAND 和 P2 NAND 用同一組，p = 4 的 LUT（P2 路徑）、two-key 的 P2 NAND 各一組；同樣的密文在 `hexl` 和每個有 block 的 back end 下（`rebind_kernels_for_test`）bootstrap，輸出密文的 hash 必須相同。審查後再產生一次金鑰，不設 `keep_poly_keys`：釋放 `Poly` 金鑰之後只用 panel 跑（見「審查與修正」的 R-R5）。
- 兩個群組排在 `[kern-mac]` 之後；它們產生金鑰，所以會抽亂數，之後的 `[p4b-bounds]`、`[seed]` 只用自己的產生器或比較兩次產生的金鑰，結果不受影響。`[kern-layer]` 每個 build 14 項（n=2048 對等設定：5 層 × 2 加 4；審查後 15 項），`[kern-boot]` 4 項（審查後 5 項）。
- 既有的群組也跑 block：`NTRU_KERNELS=auto` 時 `[threads]` 的 T2／T3／T4 就是 block 對 7010691 的基準（測試的隨機層現在也打包），`[p2]`、`[lut]`、`[twokey]`、`[ksraise]` 的端到端也走 block。

**怎麼用一個 binary 比**：同一個 build 交錯執行 `NTRU_KERNELS=hexl` 和 `NTRU_KERNELS=auto`（或 `avx512`、`scalar`、`HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`）；plan 在每個 process 開始時決定，金鑰的格式跟著它（panel 在產生金鑰時打包）。`FIXED_SEED` 的 build 在每個 back end 的 `CIPHERTEXT_HASH`、`FAILURE_HASH` 和每一行 `BITID` 都必須相同（`scripts/bitid.sh check GOLDEN --env 'NTRU_KERNELS=...'`）；`ENABLE_PROFILE` 的 build 比各段的時間，計數必須相同。

**為什麼 `KERNELS` 預設仍是 `HEXL`**：開發 VM 上 `auto` 的整個 bootstrap 是 `hexl` 的 ×0.68–0.75（本小節最後的「VM 計時 [M]」），但論文的數字只用 c8a.xlarge（Zen 5，IFMA 和 `vpmullq` 的成本和這台 Intel VM 不同 [A]），而 c8a 上的關卡 G-K0 還沒有跑。要不要把預設改成 `AUTO` 由使用者決定（plan 8.3 第 1 點）。另外，scalar 的 block 在這台機器上比參照慢（熱的微基準 [M]：scatter、split ×1.8–2.3，single ×4.3–4.7）：沒有 AVX-512 的 CPU 上 `auto` 會選 `scalar`，在那裡很可能比預設的 `hexl` 慢 [Inf]。在這種 CPU 上用預設的 `hexl`；要不要讓 `auto` 在那裡改選 `hexl`、或把 scalar TU 編成 x86-64-v3（plan W7），在那種機器上比過 `hexl` 和 `scalar` 之後由使用者決定（plan 8.3）。

**Python 模型**（`scripts/noise_model.py`、`scripts/README.md`「R4-2 b 部分」；design_kernels 12、design_stacka 4.4、plan W5）：
- **BSK 實際存的大小。** `bsk_bytes(p, scheme, k0_derived=False, word_bytes=8)`：`word_bytes=4` 是 kernel 存的 32-bit panel（P2 的 one-hot 和合併金鑰）；奇數 1-bit 層的 `p2_last` 和 P0 路徑的金鑰在每個 back end 都還是 8-byte 列，不受影響。`eval --kernels panel32` 在 counts 表多一列 `BSK MiB as stored`，並印出 P2 BSK 的位元組數（`--json` 是 `sizes_mib.bsk_stored`）；預設的 `--kernels hexl` 輸出和以前逐字相同。n=2048 對等設定 48.52 → 24.26 MiB（50,872,320 → 25,436,160 byte），n=4096 對等設定 42.50 → 21.25 MiB，n=8192 對等設定 28.44 → 14.625 MiB（29,818,880 → 15,335,424 byte；`%.2f` 在 C 和 Python 都印 14.62；設計文件的 14.22 假設 `p2_last` 也打包）[Mod]；三個升高 KS 的 preset 38.81 → 19.41、34.00 → 17.00、28.44 → 14.625 MiB。這些和 C++ 的 `sizes` 行（`NTRU_KERNELS=auto`）相同。8-byte 的值和 6acfae1 golden 裡 `2048_parity`、`8192_parity`、`2048_var8_p2_k0`、`8192_var8_p2_k0` 的 `BITID size.bsk_bytes` 逐 byte 相同（`selftest`）；`BITID` 行一直是這個 8-byte 的值，所以每個 back end 都相同。
- **MAC plan 的模型。** `mac_plan(p, backend, k0_derived)` 用和 `include/kernels/Bounds.h` 相同的整數不等式（`block_bounds_ok`），照 C++ plan（`kern::plan_mac`）的規則挑每種層型的 block 組和 forward 模式（block 組依 back end 的順序，模式從最寬鬆的 RAW 試起，含 seam 的上限）：VAR8 每種層型都是 IFMA52 TWO_Q；論文的 Q（L5，也包括 L7 列）IFMA52 RAW；108,986,369 是 U32 RAW（K_0 推出時中間層 U32 TWO_Q）；203,274,241 第一層 U32 RAW、中間層 U32 TWO_Q；avx512 在 VAR8 是 U32 RAW。IFMA52 的 RAW 到 Q = 14,644,354（2^23.8）、TWO_Q 到 47,453,132（2^25.5）、CANON 到 2^26 − 1（`selftest` 在邊界上和外一步檢查）。這些和 C++ 的 `kernels:` 行、`[kern-layer]` 的第一項相同（對等設定、F3、U32 邊界、L7 的 build 都比過）；兩邊不一致時以 C++ 為準。
- **分段成本模型。** `cost_segments(p, "p2", unit_costs)` 是和 Stack A 共用的函式（design_stacka 4.4 的式子和鍵：c_tr、c_mac、c_dec、c_move、c_mono、c_mac1、c_move1、c_fixed(n)、c_ks(n)），把每個 message 的時間拆成 profile 報表的段（transforms、MAC、decomposition、move、fixed、external KS）。c_tr 依每種層型的 forward 模式取值，c_mac、c_mono、c_mac1 依它的 MAC 路徑（上面的 plan）。只算 transform 的 `cost_terms`（`tables` 用它）不變。
  - preset `hexl-vm`：design_stacka 4.4 的第一輪 profile 值，在 R4-5 對齊工作區之前量的（pre-alignment，[M-prev]）；n=2048 P2-VAR8 L4 算出 2761.5 µs，第一輪量到 2761.6。
  - preset `kernels-vm`（ifma）[Mod]：transform 用 R4-2 第一部分 in situ 量的係數（CANON ×0.97、TWO_Q ×0.95、RAW ×0.91 [M]），乘加用 design_kernels 9.1 熱微基準範圍的中點（2-bit 層 IFMA52 ×0.235、U32 ×0.305；single key 和單項式 ×0.45／×0.51），move ×0.9 [A]。kernels-vm ÷ hexl-vm：三個對等設定 ×0.711／×0.712／×0.747，三個升高 KS 的 preset ×0.715／×0.717／×0.746（n = 2048／4096／8192）[Mod]；乘加的係數換成這一部分 in situ 量到的 ×0.275，分別是 ×0.724／×0.725／×0.758 和 ×0.728／×0.730／×0.756。這只是模型；計時階段已經用這一步自己的 ABAB profile 換掉兩組 preset（見本小節最後的「VM 計時 [M]」），上面兩點是換之前的值。
  - `eval --p2 --cost segments [--unit-costs NAME|FILE.json ...]`：每組單位成本一欄、和第一組的比值，以及每組的 back end、每種層型的 MAC 路徑和 forward 模式。使用者在 c8a 上跑的 profile（`NTRU_KERNELS=hexl` 和 `auto`）可以寫成 JSON（格式、`"base"`、從 profile 報表推出每個鍵的方法見 `scripts/README.md`），用 `--unit-costs` 直接得到 c8a 上的分段比值。
- 驗證 [M]：`selftest` 多 25 項，全部通過；`tables`、`eval`（含 `--json`）、`pacc`、`search`、`estimator-inputs`、`lut`、`twokey` 不加新旗標時的輸出和 f6a6426 逐字相同（54 個指令逐 byte 比對：只有 `selftest` 多的那 25 行和 `eval --help` 的三個新旗標不同）。審查時重算了上面的大小、邊界和比值，都相同。

**c8a 上要回報的**（plan 8.2；design_kernels 11.1、11.3）：(1) `sh scripts/experiments/kernels/build_and_run.sh > results_c8a.txt 2>&1`（關卡 G-K0：`layer_proto 2048 15 5` 的 C 列 median/A ≤ 0.85）；(2) 整合之後的 BOOTSTRAP：三個對等設定，`-DBENCH_ITERS=100`，同一個 binary 交錯 `NTRU_KERNELS=hexl`、`auto`、`avx512` 和 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`，每次的 `kernels:` 行、平均 ± 標準差、`perf stat -e cycles,instructions`、peak RSS（`/usr/bin/time -v`）；(3) `-DENABLE_PROFILE=ON` 的 build 在 n=2048 對等設定下 `hexl` 和 `auto` 交錯幾次的各段時間（計數必須相同）。

**驗證（整合，開發機）[M]**（build 都在 repository 外，序列 build 除非另外寫明；開發 VM 同時跑好幾個工作，下面的時間只是參考，不是量測）：
- TEST（全部群組）：n=2048 對等設定的序列 build 在 `NTRU_KERNELS=hexl`、`auto`、`avx512`、`scalar` 和 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto` 下各 195 項全部通過；n=2048 VAR8 P0、`P2_DERIVE_K0`、critique F3 的 P2 build（Q = 108,986,369：`auto` 是 U32 + Split52 的 block，digit 列 RAW，推出 K_0 的中間層 TWO_Q）在 `auto` 下也各 195 項全部通過。`[kern-layer]` 和 `[kern-boot]`（它們自己測每個 back end）：n=2048 VAR8 P2（L4）序列 build 18 項、n=2048 對等設定和 L4 的 `THREADS=4` build（`OMP_NUM_THREADS=4`；真的 T = 2、3、4 的 team，最大的實際 team 4）各 18 項、n=4096 對等設定（M = 8 的層）20 項，全部通過。
- 逐位元（`scripts/bitid.sh check S3a_6acfae1.txt --quick`）：預設 build 10 組 PASS，771 行相同，沒有改變、缺少或新增的行（`kernels=hexl in 10 runs`）；整份報表和 S3a golden 那次執行的報表（去掉計時的行）只差 `kernels:` 那一行。同一個 build 目錄加 `--env 'NTRU_KERNELS=auto'`、`'NTRU_KERNELS=avx512'`：每一行都相同（`kernels=ifma`、`kernels=avx512 in 10 runs`）；`auto` 的報表和預設的只差 `kernels:`、`sizes`（`BSK 19.41 MiB as u32 panels (ifma; 38.81 MiB as 8-byte words)`）和 `threads:` 的 context 行（工作區 0.34 → 0.45 MiB）。`-DTHREADS=4` 的 build 加 `--env 'OMP_NUM_THREADS=4 NTRU_KERNELS=auto'`：每一行都相同（`T=4 dynamic`、`kernels=ifma in 10 runs`）。
- Profile（n=2048 對等設定，`ENABLE_PROFILE`，`FIXED_SEED=7`）：`hexl` 和 `auto` 每個 message 的計數相同（主迴圈 transform 920、accumulator ring 921、長度 N 的乘加 3,864.22，每個 external product 5.000 次 transform），`CIPHERTEXT_HASH` 都是 golden 的 `130a55edc5127671`；`kernels:` 行寫出每種層型走 IFMA52 + Split52 的 block、digit 列 TWO_Q；NTT 的行和 block 的三行都印出。
- 記憶體：n=2048 升高 KS 的 preset 的 BOOTSTRAP，peak RSS `hexl` 104,212 KiB、`auto` 84,528 KiB（少 19.2 MiB，就是 BSK 的 38.81 → 19.41 MiB；peak 沒有升高）；n=8192 對等設定 431,036 → 417,100 KiB（BSK 28.44 → 14.62 MiB，報表的 `sizes` 行寫出 `u32 panels + the odd 1-bit layer's keys as 8-byte words`）；n=2048 對等設定的 `sizes` 行是 `BSK 24.26 MiB as u32 panels (ifma; 48.52 MiB as 8-byte words)`、`keys 88.26 MiB`（`hexl`：112.52 MiB）。`ENABLE_MEMORY_CHECK` 的 build（對等設定）：`bsk (P2)` 48.98 MB → 24.29 MB（u32 panel 24.26 MB 加上空的 `Poly` vector 0.03 MB）。
- `scripts/check_isa.sh`（對等設定的 TEST build）：PASS。block 那一段的 spill 表（資訊）在 S/EXACT 變成 template 參數之後是空的（它找的是舊的 6 個參數的名字）：這一段修正了，表又和上面相同（IFMA52 D = 2..5 存的 0、D = 4／5 推出的 2／4；U32 avx512 46／84、ifma 62／102）。
- ASan + UBSan 的 TEST build（對等設定）：`NTRU_TESTS=kern-layer,threads`、`NTRU_KERNELS=auto`，36 項全部通過，沒有 sanitizer 的報告。
- 測試抓不抓得到整合的錯（repository 外的副本，一次改壞一處，對等設定的 TEST build，`NTRU_TESTS=kern-layer`）：在類別中間結束的 split piece 的最後一個 block 不把 carry 寫進 tail，14 項中 6 項失敗；在類別結尾結束的 split piece 用 LAST 而不是 LAST_TAIL，8 項；中間層的分解用 RAW 而 plan 檢查的是 TWO_Q（IFMA52 的乘積超過 2^52），9 項；推出 K_0 的 KC 照 A = 1 算（今天的 K3）而 digit 列是 TWO_Q／RAW，4 項；CMux 的一個 block 混了 j < rot 和 j ≥ rot 的列，1 項（P0 路徑：rot = 1、2 時會跨過）；整個類別的 head 寫到錯的類別列，7 項；sign step 寫到 D 列而不是原位寫回 ACC，1 項；推出 K_0 的層用了 K_0 存的表項，4 項。每一個都被 `[kern-layer]` 抓到。
- 計時：沒有（這一段只看正確性、計數和大小；整個 bootstrap 的計時見本小節最後的「VM 計時 [M]」）。

**審查與修正（b 部分）**

validator（測試矩陣）和 reviewer 檢查 8ffdd3a：validator 的每一項必要檢查都通過，另外提出 3 個觀察；reviewer 提出 10 項，它的一個突變（mA：`plan_mac` 不看 seam 的上限）沒被測試抓到，就是 R-R1。每一項先重現或讀程式確認。修正動的是測試、`ep_ntt`／`ep_ring` 的一個分派條件、註解和文件；block、plan 和上限都沒有改，預設 build 和每個 back end 的輸出仍和 6acfae1 逐位元相同（驗證見本小節最後）。

| 編號 | 嚴重度 | 發現 | 重現 | 處理 |
| --- | --- | --- | --- | --- |
| R-R1（mA） | 低 | 沒有測試檢查 `plan_mac` 對每種 P2 層型都用 seam 的上限（`p2_fixup` 用 `LazyReducer` 加 head 和 tail：< 2^62）；拿掉它的突變 mA 通過 | 確認 [M]：mA 讓 F3 的 P2 build 的 K_0 推出的中間層從 U32 TWO_Q 變成 RAW（444Q² ≥ 2^62），`NTRU_TESTS=kern-mac,kern-layer` 41 項全過 | 修正：`[kern-layer]` 第一項加三個只有 seam 不成立的情況；mA 現在 1 項失敗 |
| R-R5 | 低 | 沒有測試檢查產生金鑰時一層一層釋放 `Poly` 金鑰（C1） | 確認（讀程式：`[kern-boot]` 的金鑰都設 `keep_poly_keys`，`Tests.h` 沒有用到 `poly_released`） | 修正：`[kern-boot]` 多一次產生金鑰；不釋放的突變 1 項失敗 |
| R-R6 | 小 | `ep_ntt`／`ep_ring` 走 block 時，同時給加數和額外乘積會丟掉加數（介面允許兩個都給） | 確認（讀程式；現在沒有呼叫者兩個都給） | 修正：兩個都給時走參照的 body；`[kern-layer]` 第 5 項；拿掉修正的突變 1 項失敗 |
| R-R7 | 小 | `[kern-mac]` 全部最大值的列只在 D = 4、5（scatter、split）和 S = 4（single） | 確認（讀程式） | 修正：每個 D、每個被接受的 A、每個 S 和額外項都跑 |
| R-R3 | 低 | 文件不完整：README 的群組列表沒有 `kern-layer`、`kern-boot`，也沒寫哪些報表行因 back end 而不同；這份文件沒有 Python 模型；README 的 `check_isa.sh` 一節把這一步叫「第二部分」（這份文件的「第二部分」是 a 部分的上限規劃）；a 部分還寫每個 kernel TU 只有 `table()`、三個 kernel TU | 確認 | 修正（README、本節 a 部分、本小節的 Python 模型、第 4 節的表） |
| R-R4 | 低 | `CMakeLists.txt` 的註解還寫 scalar 的 NTT「until S3b」、三個 kernel TU（C6 沒做完） | 確認 | 修正（`dispatch.cpp` 開頭的註解也寫三個 TU，一起改） |
| R-R9 | 小 | `Kernels.h` 說 `auto` 是「CPU 和上限允許的最好的」 | 確認 | 修正：最寬的，沒有 AVX-512 的 CPU 上不是最快的 |
| VM-VM-1 | 低 | scalar 的 block 比參照的乘加慢，而沒有 AVX-512 的 CPU 上 `auto` 選 `scalar`；文件的 ×2.0–2.3 只是 scatter、split | 確認 [M]（validator 的兩次 profile，熱的微基準：scatter ×1.84／×1.80、split ×2.10／×2.34、single ×4.66／×4.25） | 文件改寫三種的比值，那種 CPU 建議用 `hexl`；`auto` 要不要改選 `hexl`（或把 scalar TU 編成 x86-64-v3，plan W7）延後給使用者決定（plan 8.3），要先在那種 CPU 上比過 |
| VM-VM-2 | 小 | n=8192 的 panel BSK 印 14.62 MiB，spec 寫 14.63 | 不是錯：15,335,424 byte 剛好是 14.625 MiB，`%.2f` 對二進位剛好的一半取偶數（C 和 Python 都印 14.62），spec 的 14.63 是同一個值四捨五入；文件寫準確值 | 不改 |
| VM-VM-3 | 小 | ASan＋UBSan 的 TEST build 連結時有一個 GCC 13 的 `-Wstringop-overflow` 警告（`Tests.h:1706`，R4-5 的 `test_threads_planner`，誤報） | 確認（validator 兩個 ASan build 的 make log） | 修正：那個字串改成逐段 append；ASan build 沒有警告了 |
| R-R2 | 低 | block 的工作列每列錯開 +64 byte，和每個 slot vector 前進的 64 byte 同向，accumulator、`blk`、seam 的配置在頁內的位置又都是 64：MIDDLE block 在 slot vector g 寫 carry 第 1、2 列，位址 mod 4096 和 g + 1、g + 2 讀的 4 個 source 列、carry 第 0、1 列相同（4K aliasing；A9 只做到一半） | 確認 [M]（reviewer 的 probe：acc 64、buf 64、blk 64、seams 64） | 延後到計時之後的 Tune 階段：只影響速度、沒有量過 [Inf]，這一階段不計時。R4-3 b 部分的計時目標都達到，沒有跑 Tune，所以還是原樣（第 7 節） |
| R-R8 | 小 | K_0 推出的 IFMA52 D = 4／5 body 每個 slot vector 有 2／4 次 `zmm` 的 stack 存取（原型 1／1） | 確認（`check_isa.sh` 的表，這一次的 build 也是） | 延後到 Tune 階段：只影響速度，preset 都不用 `P2_DERIVE_K0`；K_0 存的 body 照舊 0 次（A7） |
| R-R10 | 小 | 864fc12 自己編不起來（`CMakeLists.txt` 已經列了下一個 commit 才加的 `src/kernels/bench.cpp`） | 確認 | 不能改寫已有的 commit：`git bisect` 時用 `git bisect skip` 跳過 864fc12 |

**R-R1（mA）：plan 一定要用 seam 的上限。**
- 問題：`p2_fixup` 用 `LazyReducer`（輸入 < 2^62）把 split piece 的 head 和前一個 piece 的 tail 相加，block 的路徑上不先各自取模（`split_reduce = false`），所以 plan 對每種 P2 層型都把輸出的和也對 2^62 檢查（`BlockShape::seams`），即使 block 自己用 Split52（< 2^63）。這是唯一擋住它的地方；隨機的資料離上限很遠，端到端的 memcmp 測不到，而 `[kern-layer]` 第一項以前只檢查 K_0 存的中間層的選擇。
- 修正：第一項加三個只有 seam 的判斷不成立的情況，用 ifma 的 plan（U32 + Split52，D = 5）：Q = 108,986,369 的 K_0 推出的中間層（RAW 的輸出約 570Q²，在 2^62 和 2^63 之間）必須是 TWO_Q；Q = 400,000,000 的 K_0 存的中間層（TWO_Q 是 36Q²）必須是 CANON；Q = 1,200,000,000 的第一層（CANON 是 4Q²）必須走參照的 body，理由寫的是 seam 的不等式。每個情況也確認被拒絕的模式只違反 seam 那一條（拿掉 seam 之後 `block_refusal` 是空的）。
- 突變 mA 在新的測試下（對等設定的 TEST build，`NTRU_TESTS=kern-layer`）：15 項中 1 項失敗，寫出 `the seam bound head + tail < 2^62 applied NOT` [M]。

**R-R5：產生金鑰時釋放 `Poly` 金鑰（C1）。** `[kern-boot]` 最後多一項：一個新的 scheme 在產生金鑰之前用 `rebind_kernels_for_test` 換到硬體最寬的 back end（這台 VM 是 ifma；和 `NTRU_KERNELS` 無關），不設 `keep_poly_keys`，產生 P0 和 P2 的金鑰。plan 讓 build 的 K_0 形式的兩種 P2 層型都走 block 時，每一層都要 `poly_released`、`Poly` 的 vector 都是空的、`p2_key_bytes().poly` 是 0（否則每一層都保留），panel 照 plan 的層型都在；參照的 body（沒有 MAC plan 的 ring）和換回 `hexl` 的 `rebind_kernels_for_test` 都丟出寫著 released 的例外，plan 不變；P2 的 bootstrap 只用 panel 跑，解密是 NAND，每個 slot 都和同一組金鑰的 P0 路徑相同（P0 的金鑰一直是 `Poly` 的列）。對等設定：184 層全部釋放，panel 24.26 MiB，`Poly` 0 MiB，2,048 個 slot 0 個錯 [M]。不釋放的突變（mR）：5 項中 1 項失敗（`0 of 184 P2 layers released`）[M]。

**R-R6：同時給加數和額外乘積。** `ep_ntt(out, d_hat, key, g, add, mul_a, mul_b)` 的介面是 out = ⟨g⁻¹(INTT(d_hat)), key⟩ + add + mul_a·mul_b，參照的程式兩項都加；single block 只收一個額外項（`SingleExtra`：沒有、加數、額外乘積），以前有 `mul_a` 時選額外乘積，加數就被丟掉。現在的呼叫者沒有兩個都給（sign step 只給額外乘積，CMux 只給加數），以前的輸出都不受影響。修正：兩個都給時 `ep_ntt`、`ep_ring` 走參照的 body，`single_one` 收到兩個時丟 `std::logic_error`。`[kern-layer]` 第 5 項：一個沒有金鑰的 scheme 依序換到 `hexl`、scalar、avx512、ifma，`ep_ntt` 兩項都給的結果等於只給額外乘積的結果加上加數（mod Q），每個 back end 都相同。拿掉修正的突變（mE）：15 項中 1 項失敗，三個有 block 的 back end 都寫 `addend dropped` [M]。

**R-R7：最大值的列。** `[kern-mac]` 的類別在 D = 1..9 的每一個、A = 1、2、4、21 中被接受的每一個（D = 1 沒有 digit 列，只有 A = 1），都另跑一次全部最大值的列（每個 word Q − 1，digit 列 AQ − 1：和的最壞情況）；single 在 S = 1..4、D = 1..9、每個被接受的 A 和三種額外項都跑。每個 Q 的類別情況從 136 個變 336 個，single 從 1,872 個變 3,408 個（這台 VM 支援的四組 block 在 Q = 25,417,729；IFMA52 拒絕的 Q 少一些），全部通過 [M]。

**文件和註解（R-R3、R-R4、R-R9、VM-VM-1）：** README：`NTRU_TESTS` 的群組加 `kern-layer`、`kern-boot`；「Kernel back end 的檢查」加一點，說明哪些報表行因 back end 而不同（`kernels:`、`sizes`、`threads:` 的 context 行，都不是 `BITID` 行），例子的 golden 換成 `S3a_6acfae1.txt`；`check_isa.sh` 一節的「R4-2 第二部分」改成「R4-2 b 部分」。這份文件：a 部分的 back end 表和 `auto` 的說明（最寬的，不一定最快）、kernel TU 的列表和 ODR 的句子（第四個 TU `ifma_u32.cpp` 只匯出 `kern::ifma::blocks_u32`）；本小節的 Python 模型（model implementer 的文字，數字重算過：大小、邊界、比值都相同）；scalar 的 block 三種的比值；第 4 節的表。`CMakeLists.txt` 的 `KERNELS` 註解、`dispatch.cpp` 開頭的 TU 列表、`Kernels.h` 的 `auto`。

**VM-VM-3：** `test_threads_planner` 第一個失敗的說明以前是 `"n=" + std::to_string(nn) + ...`：`operator+(const char*, std::string&&)` 在字串開頭 insert，GCC 13 在 sanitizer build 的 LTO 連結時把它誤判成寫到大小 0 的區域（已知的誤報）。現在逐段 append，輸出相同。ASan＋UBSan 的對等設定 TEST build（validator 的選項）連結時 0 個警告（validator 的同一個 build 是 1 個）[M]。

**延後的三項：**
- R-R2（4K aliasing）：`BlkRows` 照 A9 的例子每列錯開 64 byte，各列在頁內的位置都不同；但錯開的方向和每個 slot vector 前進的方向相同，所以第 j + 1 列在 slot vector g 的位址和第 j 列在 g + 1 的位址 mod 4096 相同，而 accumulator 陣列（每列 8 KiB）、`blk`、seam 列的配置在頁內的位置都是 64 [M]（大的配置由 mmap 來，開頭留給 malloc 的標頭之後對齊到 64 [Inf]）。MIDDLE block 在 g 寫 carry 第 1、2 列，g + 1、g + 2 讀的 4 個 source 列和 carry 第 0、1 列就碰上同樣的低 12 bit：load 要等前面的 store 確認不是同一個位址。這只影響速度，沒有量過 [Inf]。R4-3 b 部分的計時目標都達到，沒有跑 Tune 階段，所以還是原樣（第 7 節）；要改時可以試：把會寫的列放在比會讀的列低的位置、錯開幾百 byte 以上（超過 store 在 store buffer 裡的幾個 slot vector），或依 accumulator 陣列的頁內位置放 `blk`，用 in situ 的計時決定。輸出和這些位置無關。
- R-R8（spill）：K_0 推出的 IFMA52 body 每個 source 先在暫存器裡留 3 個 p_v 再推出 p_0，比 K_0 存的多用幾個 `zmm` [Inf]，D = 4／5 每個 slot vector 有 2／4 次 stack 存取（一個 slot vector 約 280 個指令），原型是 1／1 [M]。只影響速度，而且只有 `P2_DERIVE_K0` 的 build 用到（preset 都不用）；Tune 階段要調時再看。`check_isa.sh` 只對 K_0 存的 D ≤ 5 警告（A7 的 0 次照舊成立），推出的照舊只列在表裡。
- R-R10：864fc12 的 `CMakeLists.txt` 已經列了 `src/kernels/bench.cpp`，檔案在下一個 commit（d4ea73d）才加，所以 864fc12 自己編不起來。已經有的 commit 不能改寫；`git bisect` 碰到它時用 `git bisect skip`。

**驗證（審查與修正，開發機）[M]**（程式是 5753cb7，從它乾淨的 worktree 編；VM 上同時有其他 workflow 的工作，下面的時間只是參考，不是量測）：
- TEST（全部群組）：n=2048 對等設定的序列 build 在 `NTRU_KERNELS=hexl` 和 `auto`（→ ifma）下各 197 項全部通過（以前 195 項：`[kern-layer]`、`[kern-boot]` 各多 1 項）；`THREADS=4` 的 build 在 `OMP_NUM_THREADS=4 NTRU_KERNELS=auto` 下 202 項全部通過（32 個 check 寫出最大的實際 team 是 4）。三次都只略過 `[seed]`（沒有 `FIXED_SEED`），兩個 build 都沒有編譯警告。
- ASan＋UBSan 的對等設定 TEST build（validator 的選項）：連結時沒有警告；`NTRU_TESTS=kern-mac,kern-layer,kern-boot`、`NTRU_KERNELS=auto`：47 項全部通過，沒有 sanitizer 的報告。
- 突變（repository 外的副本，對等設定的 TEST build，每次改壞一處）：mA（`plan_mac` 不看 seam）`[kern-layer]` 15 項中 1 項失敗；mE（拿掉 R-R6 的修正）`[kern-layer]` 15 項中 1 項；mR（不釋放 `Poly` 金鑰）`[kern-boot]` 5 項中 1 項。
- `scripts/check_isa.sh`（對等設定的 TEST build）：PASS，spill 的表和以前相同。
- 逐位元（`scripts/bitid.sh check S3a_6acfae1.txt`）：`--full --env 'NTRU_KERNELS=auto'` 51 組 PASS，3,684 行都相同，沒有改變、缺少或新增的行（`kernels=ifma in 51 runs`）；其中三個對等設定和三個升高 KS 的 preset 的 FAILURE_PROBABILITY 行（`FAILURE_HASH`、`fail.*`、`probe.*`，共 306 行）逐行相同。`--quick` 的預設 build 10 組 PASS，771 行相同，沒有改變、缺少或新增的行（`kernels=hexl in 10 runs`）；同一個 build 目錄加 `--env 'NTRU_KERNELS=auto'`、`'NTRU_KERNELS=avx512'`、`'NTRU_KERNELS=scalar'`：每一行都相同（`kernels=ifma`、`kernels=avx512`、`kernels=scalar in 10 runs`）。
- Python：`selftest` 0 個失敗（這一段沒有改 `scripts/noise_model.py`）。
- golden：之後的步驟用這一步最後的 commit 在乾淨的 worktree 上記錄的 `<golden 目錄>/S3b_<commit>.txt`（`bitid.sh record --full`，預設 build）。
- 計時：沒有（這一階段不計時；計時見下面的「VM 計時 [M]」。R-R2、R-R8 原本留給 Tune 階段；目標已經達成，依 workflow 的規則 Tune 階段只在目標沒有達成時才跑，所以兩項留給之後的步驟）。

**VM 計時 [M]**（這台 4 vCPU 的開發 VM，程式是 b5047b3。下面是同一台 VM 上成對量測的比值，不是論文數字；論文要用的數字只能來自 c8a，見第 7 節。）

- 方法：同一個 binary 用 `NTRU_KERNELS` 換 back end：`hexl` 是參照的程式（R4-5 和 a 部分的 body、HEXL 的 NTT），`auto` 在這台 VM 上是 `ifma`（IFMA52 engine、IFMA52 + Split52 的 block，每種層型的 digit 列都是 TWO_Q）。`taskset -c 2 nice -n 10`，成對交錯（AB、BA、…）；比值是新 ÷ 舊（`auto` ÷ `hexl`，< 1 是變快），寫中位數（最小–最大）。沒有 `FIXED_SEED`。每組開始前確認機器空閒（同一台 VM 上其他 workflow 的工作在計時期間暫停），每次執行期間其他程式平均只用 0.01–0.09 個 CPU；128 次執行和同一個 process 裡交錯的 36 輪，解密都正確，`kernels:` 行都是要求的 back end。這一次 VM 比 a 部分計時時安靜：同一個 binary 的執行之間差約 ±6%（a 部分 ±10%）。
- 目標（這一步的驗收第 5 項；使用者的「整體約快 1.3 倍」）：乘加段 ≤ ×0.40、整個 bootstrap ≤ ×0.77，用兩個 process 成對的中位數判斷；transform 段和搬移段只報告（預期 transform ×0.95–0.98，搬移的設計目標 ≤ ×1.00）。**兩個目標都達成**：乘加 ×0.265、整個 ×0.713（20 對）；同一個 process 裡的交錯（下面）也在目標的同一邊。

n=2048 對等設定，`ENABLE_PROFILE`（`BENCH_ITERS=5`），20 對，每個 message 的 µs（中位數）：

| 段 | `hexl` | `auto` | 成對的 `auto` ÷ `hexl` | 抵掉之後（÷ external KS 段） | 目標 |
| --- | --- | --- | --- | --- | --- |
| transform | 1620.4 | 1546.3 | ×0.952（0.909–1.038） | ×0.981（0.851–1.033） | 只報告；預期 ×0.95–0.98 |
| 乘加 | 1025.6 | 271.9 | **×0.265（0.252–0.288）** | ×0.273（0.237–0.289） | ≤ ×0.40：達成 |
| 分解 | 174.1 | 170.7 | ×0.978（0.929–1.061） | — | — |
| 搬移 | 79.8 | 76.0 | ×0.948（0.901–1.034） | ×0.973（0.871–1.021） | ≤ ×1.00：達成 |
| untimed | 41.1 | 39.1 | ×0.965（0.905–1.109） | ×0.977 | — |
| **整個 bootstrap** | 2942.0 | 2105.1 | **×0.713（0.682–0.778）** | ×0.736（0.638–0.773） | ≤ ×0.77：達成 |

- 絕對時間：`hexl` 2.942 ms／message、`auto` 2.105 ms／message（profile build，每次 5 個 bootstrap）。20 對的整個 bootstrap 都在 ×0.78 以下，19 對在 ×0.77 以下；乘加段 20 對都在 ×0.29 以下。
- 抵掉的方法：段的成對比值除以兩個 back end 跑同一段程式的段的成對比值，抵掉整個 process 一起變快、變慢的部分。這一步之後乘加段和搬移段的程式不同了；剩下的是分解段（同一個 `gadget_decompose_raw`，只有寫的列不同：block 的工作列或 `w.dig`）和 external KS 段（n 點的 HEXL NTT、它自己的乘加迴圈、modulus switch：程式和列都相同）。用 external KS 段抵掉是上表；用分解段抵掉：transform ×0.971、乘加 ×0.269、搬移 ×0.970、整個 ×0.729。分解段不完全中立：同一個 process 裡 `auto` 的分解慢約 6%（24 輪中 20 輪）——block 的程式先把 4 個 source 分解進 4 × 4 個工作列（128 KiB），參照的程式一直重用 L1 裡的同 4 列 [Inf]——所以用它抵掉會讓 `auto` 多好看 4–7%；external KS 段中立，但只有約 52 µs，一輪一輪的抖動大。
- 同一個 process 裡交錯（repository 外的小程式，從 a 部分計時的 `ab_insitu.cpp` 改寫，連結 profile build 的 library）：兩個 `AmortizedScheme`，`set_kernels(HEXL)` 和 `set_kernels(AUTO)`，各自的金鑰和密文，各先跑一次不計時的 bootstrap，再 H A、A H 交錯 12 輪，每個輸出都解密檢查，每個 bootstrap 讀全部 stage × 段的計數器。兩種建構順序：

| 建構順序 | 輪數 | transform | 乘加 | 整個 bootstrap | 整個 ÷ external KS 段 | 整個 ÷ 分解段 |
| --- | --- | --- | --- | --- | --- | --- |
| `hexl` 先 | 12 | ×0.951（0.793–1.097） | **×0.266（0.228–0.314）** | **×0.716（0.602–0.832）** | ×0.724 | ×0.673 |
| `auto` 先 | 12 | ×0.975（0.887–1.067） | **×0.275（0.253–0.302）** | **×0.736（0.672–0.806）** | ×0.759 | ×0.696 |

  同一個 process 裡前後兩個 bootstrap 仍差到 ±15%，所以每輪的範圍寬；中位數和兩個 process 的結果一致。依 stage 分開：第一層（split block）的乘加 ×0.293，中間層（scatter block）×0.249；第一層的乘加佔主迴圈乘加的 32%（`hexl`）、36%（`auto`）。
- 計數：profile 的 52 次執行（`hexl`、`ifma`、`avx512`）計數表完全相同，也和 a 部分（6acfae1）相同：每個 message 920 次主迴圈 transform、921 次 accumulator ring 的 transform、3,864.22 次長度 N 的乘加，每次 bootstrap 377,856 個 external product。
- 熱的微基準（profile 報表的 bench 行，40 次執行的中位數；不是 in situ 的成本）：原位的 NTT，engine ÷ HEXL forward ×0.939、inverse ×0.891；block ÷ 參照：scatter IFMA52 ×0.248、U32 + DoubleMullo ×0.389，split IFMA52 ×0.277，single 加加數 IFMA52 ×0.475，scalar ×2.0–2.6。這次乘加的熱微基準和 in situ（上面依 stage 分開的 ×0.249／×0.293）只差 0–6%，不像 a 部分的 NTT 差很多。
- 沒有 IFMA 的機器（同一個 profile binary，兩邊都 `HEXL_DISABLE_AVX512IFMA=1`，`avx512` ÷ `hexl`，6 對）：transform ×0.656（0.609–0.699）、乘加 **×0.379（0.353–0.408）**、整個 bootstrap **×0.610（0.568–0.653）**；`hexl` 3.737、`avx512` 2.275 ms／message。同一個 process 裡交錯（6 + 6 輪）：乘加 ×0.368、整個 ×0.587。a 部分只換 NTT 時整個是 ×0.81。

BOOTSTRAP build（沒有 profile），`auto` ÷ `hexl`，各 6 對；peak RSS 是每次執行的 `ru_maxrss`（這台 VM 沒有 `/usr/bin/time`，用一個 `wait4` 的小程式量，就是 `time -v` 印的 Maximum resident set size），6 次的中位數：

| 設定（`BENCH_ITERS`） | `hexl` ms／message | `auto` ms／message | `auto` ÷ `hexl` | peak RSS `hexl` → `auto` |
| --- | --- | --- | --- | --- |
| n=2048 對等設定（5） | 2.790 | 1.965 | **×0.683（0.667–0.734）** | 151.0 → 126.8 MiB（−24.1） |
| n=4096 對等設定（5） | 2.403 | 1.697 | **×0.703（0.652–0.747）** | 193.5 → 172.3 MiB（−21.2） |
| n=8192 對等設定（2） | 1.931 | 1.411 | **×0.746（0.672–0.768）** | 420.9 → 407.4 MiB（−13.5） |
| n=2048 升高模數的 preset（5） | 2.346 | 1.666 | **×0.713（0.689–0.750）** | 102.3 → 83.0 MiB（−19.3） |
| n=4096 升高模數的 preset（5） | 2.009 | 1.371 | **×0.697（0.650–0.727）** | 139.4 → 122.6 MiB（−16.9） |
| n=8192 升高模數的 preset（2） | 1.882 | 1.373 | **×0.725（0.629–0.761）** | 298.1 → 284.5 MiB（−13.6） |

- 36 對都是 `auto` 比較快。預期（乘加的目標成立時）是對等設定 ×0.75–0.82，實際更好。沒有 profile 的 build 比 profile build 的 ×0.713 再低一些：profile 在每一段前後讀 rdtsc，兩個 back end 都多花一樣的時間，把比值往 1 拉 [Inf]。n=8192 的比值較高：它的奇數 1-bit 層和 `ksk_aut` 走 single block（熱的微基準 ×0.48），乘加省得比較少 [Inf；下面的模型也是 ×0.75]。
- peak RSS 少的就是 BSK 打包成 u32 panel 省下的（`sizes` 行：24.26、21.25、14.62、19.41、17.00、14.62 MiB，分別是 48.52、42.50、28.44、38.81、34.00、28.44 MiB 的 8-byte 列）；`Poly` 金鑰一層一層地釋放，peak 沒有升高。
- 多執行緒（參考，各 2 次）：`THREADS=4` 的 n=2048 升高模數 preset，`BENCH_THREADS=1,4`、`BENCH_ITERS=3`、`OMP_WAIT_POLICY=passive OMP_PROC_BIND=close OMP_PLACES=cores`：`hexl` 的 T = 1 是 2.24、T = 4 是 0.687 ms／message，`auto` 是 1.63、0.470；`auto` ÷ `hexl` 在 T = 1 是 ×0.735／×0.722、T = 4 是 ×0.685／×0.683；T = 4 的加速 ×3.13–3.59，每次執行 T = 1 和 T = 4 的密文都相同。
- 單位成本：`scripts/noise_model.py` 的兩組 preset 換成這一次 profile 的值（`hexl-vm` 取 `hexl` 那邊、`kernels-vm` 取 `auto` 那邊，每個計數的中位數；8f34872）：`hexl-vm` c_tr 1.741、c_mac 0.2494、c_mono 0.5291、c_dec 0.9075、c_move 0.3255、c_fixed(2048) 79.90 µs；`kernels-vm` c_tr（TWO_Q）1.662、c_mac（IFMA52）0.06072、c_mono 0.2060、c_dec 0.8905、c_move 0.3035、c_fixed(2048) 77.61 [M]。乘加段依同一個 process 裡量到的第一層佔比分成 c_mac 和 c_mono；`kernels-vm` 的 CANON、RAW 用 a 部分 in situ 的比例，U32 用上面沒有 IFMA 那組的 `avx512` 那邊，single key 用熱的 bench 行；n=2048 量不到的 c_mac1、c_move1（奇數層）、c_ks、n = 4096／8192 的 c_fixed 沿用第一輪的值（照比例換算）[A]。兩組 preset 重現 n=2048 對等設定量到的每一段（`selftest`）。用它們算其他設定：`kernels-vm` ÷ `hexl-vm` 在三個對等設定是 ×0.716／×0.718／×0.754、三個 preset ×0.719／×0.722／×0.752 [Mod]，比上表 BOOTSTRAP 量到的高 0.006–0.033（profile 的 rdtsc 也在單位成本裡）。舊的 preset（第一輪的值和設計的係數）留在檔案裡，附來源。
- 工作列的位置（A9；同一個 process 的小程式印出、gdb 在 BOOTSTRAP binary 的 IFMA52 D = 5 MIDDLE scatter block 讀 `ScatterArgs` 確認）：`blk` 的固定列在 mod 4096 的 64、128、…、1088（每列錯開 64 byte），4 個 source 的 digit 列在 1152、1216、1280、1344（同一個 source 的 4 列是連續的 8 KiB 列，位置相同），panel 是另外的配置。但 block 的 4 個輸出／第 0 列（accumulator 的列，每列 8 KiB）都在 64，和 carry 第 0 列相同，錯開的方向又和 slot vector 前進的方向相同：就是審查的 R-R2。這只影響速度；兩個目標在現在的排法下已經達成，所以這一步不調它（依 workflow 的規則，Tune 階段只在目標沒有達成時才跑），留給之後的步驟；它值多少沒有量過 [Inf]。
- `KERNELS` 的預設仍是 `HEXL`：這台 VM 上 `auto` 快了約 1.4 倍（×0.68–0.75），而且輸出逐位元相同；但論文的數字只用 c8a.xlarge（Zen 5，IFMA 和 `vpmullq` 的成本和這台 Intel VM 不同 [A]），關卡 G-K0 也還沒有跑。要不要改成 `AUTO` 由使用者決定（plan 8.3 第 1 點）。
- 換算到 c8a 只是 [E]。當時用 COMPARISON.md 第三輪的對等設定換算值（1.25／1.09／0.80 ms）乘上表的比值，得到 0.85／0.77／0.60 ms；那些換算值來自 R4-5 對齊工作區之前的 build（這台 VM 上對齊快了約 ×1.15）。R4 最後一步用新的錨點重新換算（第 1 節的 R4 總結、COMPARISON.md 第 1 節）：對等設定在 `auto` 下是 0.814／0.704／0.572 ms，在 `hexl` 下是 1.105／1.006／0.825 ms【估算】；n=2048 低於使用者說的約 0.95 ms。Zen 5 上的增益沒有驗證過 [A]，真正的數字要等 c8a 上的執行（本小節的「c8a 上要回報的」、第 7 節）。


### R4-3 Stack A：捨去最低位 digit、2/3-bit 混合層（a 部分；`include/helper.h`、`include/Schedule.h`、`include/NoiseModel.h`、`include/Param.h`、`CMakeLists.txt`、`include/NTRU.h`、`src/NTRU.cpp`、`src/P2.cpp`、`main.cpp`、`include/Tests.h`、`scripts/noise_model.py`、`scripts/bitid.sh`）

使用者的第 3 項：「捨去最低位 digit，加上 2/3-bit 混合層：約 ×0.78–0.86」。分兩段交付。本小節是 a 部分（S4a）：近似的 accumulator gadget、P2 schedule（每層 2 或 3 bit、每層自己的 gadget）、K = 8 和近似層的參照程式、每層的雜訊模型（C++ 和 Python）、schedule 的搜尋引擎、選項、報表、`bitid.sh` 的列、測試和統計。b 部分（S4b）才做 K = 8 和近似層的 register-blocked 乘加（kernel）和 VM 計時。

沒有新選項（`P2_SCHEDULE`、`ACC_DROP_BITS` 都沒給）時，BOOTSTRAP 和 FAILURE_PROBABILITY 的金鑰、密文、報表和 `BITID` 行，以及 `ENABLE_MEMORY_CHECK` 的記憶體報表，都和 b5047b3（R4-2 b 部分審查修正後的 commit）相同。唯一的例外是 P2 build 的 FAILURE_PROBABILITY 多了 `[blind rotation]` probe 的幾行（見下）；TEST 多了兩個群組（見「測試」）。驗證見本小節最後。

a 部分是在 b5047b3 上開發的。R4-2 b 部分之後的兩個 commit（8f34872 換掉 `noise_model.py` 的單位成本 preset、0ac7bfe 的 VM 計時文件，都沒有改 C++）當時不在那個 base 裡，已經隨合併（18670d0）進入本樹。本小節用單位成本算的數字仍是 a 部分在 b5047b3 上算的，都標「b5047b3 的 preset，S3b 計時更新前」；合併後用本樹的 preset 重跑的結果見「預期的效益」，最後的數字在 b 部分（S4b）更新 `UNIT_COSTS` 之後重算（R25）。

**近似的 accumulator gadget（`APPROX_ACC`，design_stacka §2）。**
- B = bit_width(Q − 1)（VAR8 的 Q = 25,417,729 是 25）。捨去最低的 W 位，留下 D 個 digit，寬度 w_1..w_D（由低到高），W + Σw_j ≥ B。位移 s_j = W + Σ_{i<j} w_i，gadget 值 g_j = 2^{s_j}，offset O = 2^{W−1} + Σ_j 2^{w_j−1}·2^{s_j}。
- 分解（`helper::gadget_decompose_raw` 在種類上分支，精確 gadget 的迴圈一行都沒改）：t = (x + O) mod Q；若 t mod 2^W = 0 而且 ⌊t/2^W⌋ 是奇數，t −= 2^W（剛好在一半時捨入到偶數，不用分支）；d_j = ((t >> s_j) mod 2^{w_j}) − 2^{w_j−1}。所以 x ≡ Σ_j g_j d_j + ε (mod Q)，|ε| ≤ 2^{W−1}；ε 不必算出來。
- 性質 [Exact，Q = 25,417,729 的每一個剩餘]：表示式精確、每個 digit 在範圍內、E[ε] = 0（對全部剩餘剛好是 −2^{W−1}/Q：W = 7 時 −2.5·10⁻⁶）、E[ε²] = γ²(W) = (4^W + 2)/12。沒有捨入到偶數的規則時 E[ε] = −1/2。
- 成本：和精確的 L 位 gadget（L = D + 1）一樣多次 transform（1 次 INTT 加 D 次 forward NTT；精確 gadget 是 L − 1 次 forward，最低位就是 source 本身，P0-A），每把金鑰少存一列、每次乘加少一列。
- 標記：`E<L>` 是 Q 的平衡 L 位精確 gadget（`helper::balanced_widths`，寬的在低位）；`A<L>` 是同一個 gadget 捨去最低位，留 L − 1 列。VAR8：E4 = 7,6,6,6（preset）、E5 = 5,5,5,5,5（對等設定的寬度）、A4 = 捨 7｜6,6,6、A5 = 捨 5｜5,5,5,5、A3 = 捨 9｜8,8。報表和 `BITID` 把近似 gadget 寫成 `{~7|6,6,6}`。
- 其他：`helper::init_gadget_widths(widths, mod, W)` 建 gadget 並檢查 1 ≤ W ≤ B − 1、每個 w 在 1..30、W + Σw ≥ B、W + Σw ≤ 62、D + 1 ≤ `kMaxTerms`，錯誤訊息寫出 gadget；`gadget_decomposition`（external KS 的捨入法）和 `fold_key` 拒絕 `APPROX_ACC`；`gadget_decompose_raw_check` 只接受 `init_gadget_widths` 建出來的欄位（把精確 gadget 改標成 `APPROX_ACC`、drop 是 0 的拒絕），`APPROX_ACC` 只能從第 0 位開始分解。

**雜訊**（design_stacka §2.2）。EncV 的第 j 列是 e_j/f_Q + g_j·m。對近似的 digit：⟨g̃⁻¹(c), K⟩·f_Q = Σ_j d_j e_j + m·phase(c) − m·f_Q·ε。one-hot 層只有被選中的金鑰 m = 1，所以每個輸出每層多一項 −f_Q·ε，變異數 ‖f_Q‖²·γ²(W)，E‖f_Q‖² = 1 + N·fv，fv = Var(2p f′_i) = 4p²v：NAND 8、2-bit LUT 32、3-bit 128、4-bit 512。繞回的候選（合併金鑰作用在 aut(c) 上）是 −f_Q(X⁻¹)·aut(ε)，變異數相同；aut 把係數變號，所以零平均的捨入也讓這一項沒有偏差。第一層的單項式不改變範數。1-bit 尾層只有位元是 1 時才有這一項，模型照算一次（保守）。精確 gadget 最低位的雜訊是每層 2^k·N·ς²·γ²(w_0)，所以「捨去 ÷ 精確」= (1 + N fv)/(2^k N ς²)：ς² = 8 時 NAND 的 2-bit 層 0.25、3-bit 0.125，2-bit LUT 1.00／0.50 [Exact 式]。近似的那一項不隨 2^k 變大，精確的會：所以捨去最低位讓 3-bit 層划算，兩半要一起用。

**Schedule（`include/Schedule.h`，design_stacka §3）。** 一個金鑰係數的 ℓ_pos + 1 個位元（符號 s 和 gap 的位元 v_0..v_{ℓ_pos−1}）由前到後分成幾層：
- 第一層 k = 2：s 和 v_0，digit s + 2v_0，K = 4 把 one-hot 金鑰，每一列都是 source（位移 1）。k_0 = 2 是固定的（critique_feasibility §9 第 5 點：沒有 3-bit 的第一層）。
- 中間層 k = 2 或 3：gap 的位元 v_b..v_{b+k−1}，b = 1 + 前面中間層的位元數，K = 2^k = 4 或 8 把 one-hot 金鑰，位移 w = 2^b（同餘類 r 的第 i 個 source 是第 r + iw 列）；只要 2^{ℓ_pos} ≤ n（建構子檢查），每類就有 M = n/w ≥ K 個 source。
- 尾層（可有可無，只能在最後）：k = 1，v_{ℓ_pos−1}，1-bit 的 CMux，位移 2^{ℓ_pos−1}，繞回的列走 ksk_aut。
- 每層有自己的 gadget：`E<L>`、`A<L>`，或沒標記時用 P2 的預設 gadget（`gadget_Q`；有 `ACC_DROP_BITS=W` 時是它捨去最低位的形式）。
- 寫法（和 CMake、Python 相同）：`layer = k[/(A|E)L]`，逗號分隔，k ∈ {1, 2, 3}，L ∈ 2..15（A 要 L ≥ 2），第一層 k = 2，k = 1 只能在最後，位元數加起來是 ℓ_pos + 1（n = 1024／2048／4096／8192 是 7／8／10／11）。錯誤訊息寫出是哪一層（從 0 數，和報表相同）和哪一條規則，例如 `P2_SCHEDULE='3,3,2': layer 0: a 3-bit first layer is not supported (k_0 = 2, critique_feasibility 9 item 5)`。
- 每個金鑰係數的 EncV：第一層 K + (K − 2)、中間層 K + (K − 1)（3-bit 是 8 + 7 = 15）、尾層 1；K_0 推出時少 1（只有精確的 K = 4 層）。列數 = Σ EncV_m × 第 m 層 gadget 的列數，BSK = h × 列數 × N × 8 byte。
- 今天的排法 `Schedule::today()`（2,2,…[,1]，全部 `gadget_Q`）的 EncV 和列數就是今天的數字。

**選項**（`CMakeLists.txt` 的 P2 區塊、`include/Param.h`；和其他 R4 選項一樣只在傳入的那次 cmake 有效）：

| 選項 | 值（預設） | 作用和 cmake 的檢查 |
| --- | --- | --- |
| `P2_SCHEDULE` | 例如 `2,3,3`、`2/A5,3/A4,3/A5`（不設） | P2 的層，由第一層到最後一層。cmake 檢查寫法（`^2(/[AE]([2-9]\|1[0-5]))?(,[1-3](/[AE]([2-9]\|1[0-5]))?)*$`：第一層 2 bit）、1-bit 層只能在最後、位元數 = ℓ_pos + 1（ℓ_pos 是 `L_POS`，沒給時從 Param.h 讀參數組的預設值；訊息寫出兩個數）；要 `ENABLE_P2` 和 amortized 參數組。產生金鑰時 `p2::Schedule::parse` 再檢查一次（以它為準） |
| `ACC_DROP_BITS` | 1–20（不設） | 沒標記的層用預設 gadget 捨去最低位的形式。W 必須等於預設 gadget（`ACC_WIDTHS`，沒給時是 preset 的寬度）最低位的寬度，而且它至少要有 2 位：其他位照舊保留，不重新平衡。VAR8 + 7 = A4，`ACC_WIDTHS=5,5,5,5,5` + 5 = A5。只給 `ACC_DROP_BITS` 時是今天的排法，每一層都近似 |
| `P2_DERIVE_K0`（原有） | | 和 `ACC_DROP_BITS`、任何 `/A` 標記、任何 3-bit 層一起用時 cmake 報錯：推出 K_0 = g − K_1 − K_2 − K_3 需要 ⟨g⁻¹(c), g⟩ = c，近似 gadget 只給 c − ε；推出的 3-bit 層要 14 個雜訊單位而不是 8（design_stacka §2.4）。`set_p2_schedule` 在執行時也拒絕 |

- 只有給了選項時才加 `-DP2_SCHEDULE_SPEC="..."`／`-DACC_DROP_BITS_OVERRIDE=W`，預設 build 的編譯旗標和以前相同。STATUS 的 "Blind rotation:" 行印出兩個選項。
- P0 和原本的 blind rotation 一律用精確的 `gadget_Q`；`ksk_aut` 一律用 preset 的 aut gadget（精確，critique F4），不跟著層的 gadget。

**程式（a 部分）。**
- 金鑰（`make_p2_layer`、`gen_bs_key_p2`）：每一層用它自己的 gadget：one-hot v = 0..K−1（K_0 推出時從 1 開始），再來是合併金鑰 v =（第一層 2，中間層 1）..K−1，最後是尾層，和今天的順序相同，所以今天的排法抽的亂數完全一樣。精確 gadget 的金鑰照舊折疊（`fold_key`），近似的不折疊。`encryptVec`、`encrypt_onehot`、`encrypt_merged` 多了 gadget 參數（原本的簽名轉給 `gadget_Q`）。
- `set_p2_schedule(spec, W)`：在 `gen_gadget_matrix()` 之後、`gen_bs_key_p2()` 之前（`KeygenSteps::p2_schedule`，在 two-key 的 σ_e 之前：σ_e 跟著 schedule 的模型），不抽亂數；順序不對、寫法錯、`P2_DERIVE_K0` build 裡有近似或 3-bit 層時丟例外。`ksk_aut` 只有 schedule 有尾層時才產生（今天的排法就是 ℓ_pos + 1 為奇數時，和以前相同）。
- 層的 body：K ∈ {4, 8} 的參照 body（`p2_mid_piece<K>`、`p2_first_piece<4>`），運算列由 `mac_operands` 給（精確：source 加上 digit 第 1..L−1 列，今天的列；近似：L 個 digit 列，金鑰不折疊），seam 列是 K − 1（中間層）或 1（第一層），原位取模用 body 自己的 K（critique F12(c)）。每層在自己的 ring 上跑（`layer_ring(m)`：`acc_ring()` 換成該層的 gadget 和它的參照 plan）。
- 分派（`p2_layer`）在任何平行區域之前做所有檢查；`p2_blocked_rule` 是唯一的判斷：精確 gadget、K = 4、L ≤ plan 那一型的 step 檢查過的 D 時，用 S3b 的 block（新的位移也可以，例如 `2,3,2,1` 第 2 層在 w = 16、M = 128）；其他的層（K = 8、近似、L > D 的精確層）在每個 back end 都走參照 body，結果逐位元相同。打包 panel、產生金鑰後釋放 `Poly` 金鑰、`rebind_kernels_for_test` 都用同一個判斷，所以四者不會不一致（釋放是每層各自決定：只有跑 block 的層）。
- `blind_rotate_p2(ctx, ct[, tv | lut])`：`bootstrapping_p2` 到 accumulator 為止的部分（同樣的呼叫、同樣的順序），`bootstrapping_p2` = `finalize_ntt(blind_rotate_p2(...))`。尾層的 CMux：gadget 精確時才走 single block，ksk_aut 的步驟照舊用 aut gadget 自己決定。
- 一般的外積（`ep_ntt`、`ep_ring`）：參照路徑的運算列由 `mac_operands` 給；single block 只接受精確 gadget（`blocked_step`）。

**每層的雜訊模型**（`include/NoiseModel.h`，和 `scripts/noise_model.py` 同一個式子、同樣的加總順序；design_stacka §4.1）：

```
每個金鑰係數、第 m 層（Q 域，乘 (q/Q)² 之前）：
  digit_m   = u_m N ς² Σ_{保留的 j} γ²(w_j)      u_m = 2^k，K_0 推出的 2-bit 層 6，尾層 1
  dropped_m = (1 + N fv) γ²(W_m)                只有近似層
bracket = E_ACC0 + E_layers + E_ksaut（只有有尾層時，一次）    E_layers = h Σ_m (digit_m + dropped_m)
E_out   = (q/Q)² bracket + E_ms + E_ks           （E_ms、E_ks 和 R4-1 的升高模式照舊）
```

- 沒有 schedule 時 `ModelInputs::layers` 是 null，`budget()` 跑今天的算術，所以預設 build 的每一行模型數字都不變。
- 這個模型對每層的 σ 保守 1–5 %（design_stacka §4.1 的精確動差 [Exact]：25 bit 的 Q 最高位比 γ² 假設的窄）。
- C++ 和 Python 的 `budget()` 在 T8 的 30 組（n = 2048／4096／8192、三種 schedule、KS 在 q 和 Q′）相對差 0 [M，第 1 階段的交叉檢查]；spec §5 八組統計設定的 σ、p_fail、σ_e 印出的位數相同（見最後的驗證）。

**報表**（只有 schedule build；預設 build 的報表一字不改）。`blind rotation: P2, ...` 那一行換成 schedule 和每層一行；`noise::print` 之後多一行 schedule 的項；安全度的輸入多一行樣本數。n=2048 2^-100 點（`2/A5,3/A4,3/A5`、對等設定的旗標）[Mod]：

```
  blind rotation: P2 schedule 2/A5,3/A4,3/A5 (2+3+3 bits, no 1-bit tail), 36 EncV / 129 rows per key coefficient
    layer 0: k=2 sign + gap bit 0, gadget {~5|5,5,5,5} (5 transforms, 4 rows), 4 one-hot + 2 merged, noise/coeff 1.401e+07 (dropped 2.802e+06)
    layer 1: k=3 gap bits 1-3 (w=2), gadget {~7|6,6,6} (4 transforms, 3 rows), 8 one-hot + 7 merged, noise/coeff 1.119e+08 (dropped 4.475e+07)
    layer 2: k=3 gap bits 4-6 (w=16), gadget {~5|5,5,5,5} (5 transforms, 4 rows), 8 one-hot + 7 merged, noise/coeff 2.522e+07 (dropped 2.802e+06)
  ...
    P2 schedule terms (h x sum over layers, before (q/Q)^2): E_layers 6.951e+09 (dropped parts 2.316e+09), E_ACC0 8192, E_ksaut 0 (no tail)
  ...
    accumulator ring (R4-3 schedule): NTRU samples e/f_Q + g m under one f_Q, h x rows per key coefficient = 46 x 129 = 5934 (today's layout with this gadget_Q: 46 x 135 = 6210, -4.4 %); ...
```

- 每層一行：位元、位移 w、gadget、transform 數（1 次 INTT 加 forward NTT）和列數、金鑰數（K_0 推出時寫 `3 one-hot (K_0 derived)`；尾層是 `k=1 gap bit 9 (CMux tail, w=512, ksk_aut)`、`1 CMux key`）、每個金鑰係數的雜訊（近似層另外寫捨去的部分）。數字的格式和 `noise_model.py eval --schedule` 的表相同（`%.4g`），schedule 的項那一行和 Python 印的一字不差。
- schedule 的文字照給的寫；只給 `ACC_DROP_BITS` 時寫出今天的排法（例如 `2,2,2,2,2`），括號裡加 `ACC_DROP_BITS=7`（Python 印標記的形式 `2/A4,2/A4,...`：同樣的層）。
- `sizes` 行的 BSK 由列數算：h × 列數 × N × 8 byte（今天的排法就是 EncV × l_Q，同一個數）。R4-2 b 部分的 panel 版本照舊：S4a 只有跑 S3b block 的層有 panel，K = 8 和近似層的 `Poly` 金鑰留著，行裡寫 `+ the Poly keys kept as 8-byte words`（b 部分之後這些層也走 block、也打包 panel，見 R4-3 b 部分）。
- kernel back end 不是 `hexl` 時，`kernels:` 那一行後面多一行（不是 `BITID` 行），每層寫出它實際跑什麼（和分派用同一個判斷 `p2_blocked_rule`；尾層的 CMux 和 ksk_aut 步驟各自決定），例如 `2,3,2,1` 在 `NTRU_KERNELS=auto`（這台 VM 是 ifma）[M]：`P2 layers: 0 blocks IFMA52 TWO_Q; 1 reference body (K = 8: S4b); 2 blocks IFMA52 TWO_Q; 3 CMux tail single blocks IFMA52 TWO_Q, its ksk_aut steps single blocks IFMA52 TWO_Q`（`avx512` 是 `U32 RAW`，`scalar` 是 `SCALAR RAW`）；`2/A5,3/A4,3/A5` 的每一層都是 `reference body (approximate gadget: S4b)`（K = 8 的層寫 `K = 8, approximate gadget: S4b`）。這是 a 部分的輸出；b 部分之後 K = 8 和近似層也走 block（例如 `2/A5,3/A4,3/A5` 每層都是 `blocks IFMA52 TWO_Q`），參照 body 的層寫出 plan 的原因（見 R4-3 b 部分）。`hexl` 下每層都是參照 body，不印這一行；TEST 開頭的 `kernels:` 行也不印。
- `BITID`（schedule build 才有）：`blind_rotation.schedule`、`blind_rotation.layers`、`blind_rotation.rows_per_coeff`，每層 `blind_rotation.layer<m>.{k,shift,gadget,rows,transforms,encv,noise,dropped}`，以及 `model.E_layers`、`model.E_dropped`。原有的行名稱不變，值跟著 schedule（`p2_layers2` = one-hot 層數、`p2_has_last`、`encv_per_coeff`、由列數算的 `size.bsk_bytes`、`model.E_p2`……）。
- `ENABLE_MEMORY_CHECK`：`P2Layer` 的 one-hot／合併金鑰陣列從 4 格加寬到 8 格，`measure_amortized` 只算一層用到的 K 格，所以預設 build 的記憶體報表不變（不然每層多 8 × 24 = 192 byte [Exact]）。

**FAILURE_PROBABILITY 的 `[blind rotation]` probe**（P2 build；design_stacka §5.4）。每次試驗的 bootstrap 拆成 `blind_rotate_p2` + probe + `finalize_ntt`（就是 `bootstrapping()` 自己的呼叫，輸出逐位元相同）。probe 對每個 slot k：accumulator 第 k 列做 INTT、每個係數加上 finalize 的 offset、算 (係數 × f_Q) 的常數項（negacyclic，一個 N 項的和，`__int128` 精確計算）、減去期望值 round(Q·L_k/(2p))（NAND：p = 2、L_k 是 NAND 的輸出位元；LUT：表值），再取 mod Q 的中心代表，和 `scripts/experiments/lut_stage_split.cpp` 的算法相同。LUT 鏈（`failure_test_lut`）在分出讀錯的輸入（第 3 節 R4-4）之後才記錄 probe，讀錯的 slot 和其他統計一樣不記錄：那個 slot 的 accumulator 裡是另一個表值，誤差是整數個表的間距 Q/(2p)，量的是表，不是雜訊；沒有讀錯的試驗記錄的樣本和順序不變。這條規則是 R4-3 和 R4-4 合併時加的（R4-3 單獨時沒有分出讀錯，R4-4 單獨時沒有 probe）。例子 [M]（R4-4 尾端執行 T1 的設定縮小成 2 組金鑰 × 40 次試驗：n=2048 VAR8 P2、`ACC_WIDTHS=5,5,5,5,5`、`MSG_BITS=4`、`KS_BQ=4 KS_DROP=2`、`FIXED_SEED=1`）：7 個讀錯的 slot；記進 probe 時合併的 r 是 1.366（81,920 個樣本，max|err| 9,529,018，band 外），不記時是 0.978（81,913 個，和 `[bootstrap]` 的樣本數相同，max|err| 245,192）；`FAILURE_HASH` 和其他每一行都相同。模型 σ 是 √bracket（Q 域；schedule 的，或今天排法的），band [0.85, 1.05]（預期 0.95–0.99：模型保守 1–5 %）。合併和每組金鑰的行、`BITID` 的 `probe.blind_rotation.*` 都來自 probe 的登錄表，排在原有的 probe 之後。它只讀 accumulator、不抽亂數、不寫任何試驗會讀的東西，所以 `FAILURE_HASH` 和原有的每個統計數字都不變。每次試驗多 n 次 INTT 和 n·N 次乘加，不到一次試驗的 1 % [Inf]。這樣 schedule 的模型可以不經過 KS 的項單獨檢查。

**Python 的模型和搜尋引擎**（`scripts/noise_model.py`；指令和細節在 `scripts/README.md` 的 R4-3 一節）：`eval`／`lut` 的 `--schedule`、`--acc-drop-bits`、`--blocks`，每層的表和 JSON；`schedule` 子指令在分段成本模型（R4-2 b 部分的 `cost_segments`）上，對每組單位成本各跑一次 Pareto DP（design_stacka §4.5），選出每組最便宜、達到目標的 schedule 和 KS gadget，印出 cmake 行。乘加次數有兩種算法（有 schedule 時是 C++ profile 的算法，含第一層的單項式乘積；沒有時照舊），README 寫明哪一列用哪一種。

**大小和計數**（每個 message；[Exact]，BSK 是 8-byte 的列，S4a 的近似和 K = 8 層沒有 panel；b 部分之後在 `hexl` 以外的 back end 走 block 的層（VAR8 的這些設定是每一層）存成 u32 panel，大小剛好一半）：

| 設定 | schedule | EncV／列 | BSK | transform／乘加（主迴圈） |
| --- | --- | --- | --- | --- |
| n=2048 對等設定（今天，L5） | 2,2,2,2 | 27／135 | 48.52 MiB | 920／3,864（+0.22） |
| n=2048 2^-100 點 | 2/A5,3/A4,3/A5 | 36／129 | 46.36 MiB | 644／3,496（+0.18） |
| n=2048 preset（S1，今天的排法 E4） | 2,2,2,2 | 27／108 | 38.81 MiB | 736／3,128（+0.18） |
| n=2048 preset（Stack A） | 2/A4,3/A4,3/A4 | 36／108 | 38.81 MiB | 552／2,944（+0.13） |
| n=4096 preset（S1） | 2,2,2,2,2 | 34／136 | 34.00 MiB | 640／2,688（+0.06） |
| n=4096 preset（Stack A） | 2/A4,3/A4,3/A4,2/A4 | 43／129 | 32.25 MiB | 512／2,432（+0.05） |
| n=8192 preset（S1） | 2,2,2,2,2,1 | 35／140 | 28.44 MiB（+ ksk_aut） | 624／2,288（+0.03）；尾層的 ksk_aut 另外 6.50／6.50 |
| n=8192 preset（Stack A） | 2/A4,3/A4,3/A4,3/A4 | 51／153 | 31.08 MiB | 416／2,288（+0.02） |

transform 和乘加是主迴圈（sign step 加 CMux 層）的，乘加用 C++ profile 的算法（第一層的單項式乘積算進去），括號是第 0 層繞回的 source 的合併金鑰乘積 h·2R_0/n。尾層的 ksk_aut 步驟不在主迴圈裡：n=8192 的 S1 preset 每個 message 另外有 6.50 次 transform（4.88 次 forward、1.62 次 inverse）和 6.50 次乘加，所以 profile 的「length-N pointwise mult-acc (all)」是 2,294.53；Stack A 的 preset 沒有尾層，是 2,288.02（兩者的 accumulator 環 transform 總數 631.50／417.00 都多算了最後一次 INTT）。profile build（`ENABLE_PROFILE`）在 `hexl` 和 `auto` 下量到的就是表裡的數字 [M，第 3 階段的矩陣驗證；n=4096 的 S1 preset 是算的：32 × 84 + 32 × 2 × 4/4096]。n=8192 的 Stack A preset 沒有尾層：沒有 `ksk_aut`，也不需要第二個 n×N 的 accumulator 陣列（峰值少 64 MiB）。

**預期的效益**（[Mod，b5047b3 的 preset，S3b 計時更新前]；比值 = 新 ÷ 同一個目標、同一個 KS gadget 的今天的列，同一個 back end）：

| 點 | `hexl`（預設的 back end） | `auto`，a 部分之後（Stack A 的層走參照的乘加） | `auto`，b 部分之後（每層都走 block；K = 8 暫用 K = 4 的係數） |
| --- | --- | --- | --- |
| n=2048 2^-100：`2/A5,3/A4,3/A5` + KS(4,8,4) 對 L5 + KS(4,8,4) | ×0.781 | ×1.080 | ×0.740 |
| n=4096 2^-100：`2/A4,3/A4,3/A4,2/A4` + KS(4,8,5) 對 L4 | ×0.842 | ×1.152 | ×0.823 |
| n=8192 2^-100：`2/A5,3/A4,3/A4,3/A4` + KS(16,4,7) 對 L4 + 尾層 | ×0.801 | ×1.056 | ×0.732 |
| preset（items 1 + 3，2^-120）對 S1 的 preset（只有 item 1） | ×0.822／×0.842／×0.764 | ×1.131／×1.153／×1.008 | ×0.783／×0.822／×0.697 |
| 同上的 preset 對今天的對等設定（n = 2048／4096／8192） | ×0.673／×0.689／×0.759 | ×0.930／×0.950／×0.999 | ×0.644／×0.677／×0.692 |

- 這些比值來自 `schedule` 引擎的分段成本模型（b5047b3 的 `hexl-vm`、`kernels-vm` 兩組 preset，那時 kernels-vm 的 IFMA52 乘加是 round 1 × 0.235 [Mod/A]）；S3b 量到的 in situ 乘加是 IFMA52 ×0.2747、U32 ×0.4022 [M，R4-2 b 部分]。S3b 計時階段之後的 preset（8f34872）讓這些比值最多動 1.4 個百分點，每個點的 winner 都不變 [Mod，合併前把 8f34872 的 preset 套在 a 部分的 `noise_model.py` 上算的 what-if]。合併（18670d0）之後用本樹的 preset 重跑引擎的 12 個點：兩組成本的 24 個 winner 都不變，比值最多動 1.03 個百分點（2^-100 的三個點在 `hexl-vm` 下 ×0.786／×0.846／×0.801，三個 preset 對今天的對等設定 ×0.681／×0.697／×0.760）[Mod，本樹的 preset]。b 部分（S4b2）更新 `UNIT_COSTS` 之後的重算見第 1 節 R4 總結的「1 + 2 + 3 合起來」那一列（R25）。
- 校正：這個成本模型唯一一次 in situ 的檢查（S1 的 preset 對它的對等設定，hexl）量到 ×0.842／×0.836，模型是 ×0.818／×0.819 [M 對 Mod]：模型樂觀 1.7–2.4 個百分點。所以每個比值都當成 [Mod] ± 3 個百分點。
- **只有 a 部分（S4a）時**：Stack A 只在 `hexl`（預設的 back end）上變快：2^-100 的三個點 ×0.781／×0.842／×0.801，三個 preset 是今天對等設定的 ×0.673／×0.689／×0.759、S1 preset 的 ×0.822／×0.842／×0.764。`NTRU_KERNELS=auto` 下 K = 8 和近似層走參照的乘加（S3b 的 block 只跑精確 K = 4 的層），所以 Stack A 的設定比同一個目標、R4-2 b 部分 block 化的 K = 4 列慢或一樣（×1.01–1.15 [Mod，同上]；2^-100 的點 ×1.06–1.15）：在 b 部分之前，用 `auto` 時舊的列一樣快或更快。文件裡 Stack A 的指令因此在 b 部分之前是 `hexl` 的指令（R4 最後一步加上了 `-DKERNELS=AUTO`）。
- **b 部分（S4b）之後**兩個 back end 都快，「×0.78–0.86」在 block 化之後全部保留 [Mod]：transform 約佔 S3b auto 時間的 75–76 % [Mod]，Stack A 把 transform 從每個 message 920 降到 644 [Exact]，省下的乘加在 block 化之後本來就便宜。最右一欄是 a 部分寫的，K = 8 層暫用 K = 4 的乘加係數（0.235）；spec §0.2 用 K = 8 的 0.26–0.35 [E] 算是 ×0.748–0.777（2^-100 的 n=2048 點）。b 部分的 in situ 關卡量到 K = 8 的係數 f_ifma = 0.218 [M]（比 0.235 還低），模型用它和本樹的 preset 重算的比值見 `scripts/README.md` 的 R4-3 一節（b 部分的 Python）；計時階段會再量。
- 計時：a 部分沒有計時，上面的比值都是模型 [Mod，± 3 個百分點]；b 部分（S4b）的計時階段量了（`hexl` 和 `auto`，兩個 process 的 ABAB；同一個 binary 裡交錯的那一種沒有做），見 b 部分的「VM 計時 [M]」。

**為什麼預設 build 逐位元相同**（spec §3.P）：
1. gadget：drop = 0 時 `init_gadget_widths` 跑原本的程式；`gadget_decompose_raw` 在迴圈之前依種類分支，精確 gadget 的迴圈沒動。
2. 金鑰：`Schedule::today()` 重現今天的層；K = 4 精確層的 `make_p2_layer` 用和 `gadget_Q` 相同的 gadget、今天的順序呼叫 `encryptVec`（one-hot 0..3、合併 (2|1)..3、尾層最後）；沒有選項時 `setup_p2_schedule` 什麼都不做，也不抽亂數；`ksk_aut` 只在有尾層時產生，今天的排法就是 (ℓ_pos + 1) 為奇數時，和以前相同。
3. body：今天的形狀下 `mac_operands` 給今天的列、`wd = 2^(2m−1)`、`layer_ring(m)` 是今天的 gadget 和參照 plan、layer 的 plan 和 seam 是今天的 A 和 R、S3b 的 block 照舊（同樣的 step 和 panel）。金鑰的釋放改成每層各自決定，只有在 plan 讓一種 P2 層型走 block、另一種不走時才和 S3b 的規則（兩種都走 block 才釋放）不同；矩陣裡沒有這種 plan（重新檢查過 S3b 最後的 plan 行），所以 sizes 行和峰值記憶體也不變。
4. 模型：沒有選項時 `layers = nullptr`，`budget()` 跑今天的算術。
5. 報表：預設 build 沒有新的行（BOOTSTRAP 的 `BITID` 不多一行）；P2 build 的 FAILURE_PROBABILITY 只多 `[blind rotation]` probe（只讀 accumulator、不抽亂數）。
6. 檢查：T6（今天的 schedule 經過新的程式，和 `_ref` 逐位元比對，加上 bootstrap 的雜湊和模型）、`bitid.sh check`（見最後）。

**測試**（`include/Tests.h`；新群組 `approx`、`p2k` 排在 `seed` 之後，所以不改變原有群組抽的金鑰；例外是 `[kern-boot]` 兩個設了 `steps.p2_keys` 的情況，spec §3.I 的 ksk_aut 規則讓之後的亂數錯開，見第 4 節最後；`NTRU_TESTS=approx,p2k` 只跑它們）：
- `[approx]` T1（分解：A3–A6 在這個 build 的 Q、108,986,369、203,274,241 和 `ACC_DROP_BITS` 形式的預設 gadget，4M 個隨機值加邊界值，精確表示、|ε| ≤ 2^{W−1}、digit 範圍、平手捨入到偶數，|ε 的平均| < 4σ/√count，E[ε²]/γ²(W) ∈ [0.99, 1.01]；建構和分解的每一種拒絕）、T2（近似 gadget 的 `ep_ntt`：參照路徑和每個 back end，對係數域的參照逐位元相同）。
- 測試用的 schedule 不寫死在 n 上：`test_schedules(ℓ_pos)` 依位元數 ℓ_pos + 1（7–11）給 (a) 一個 Stack A 的 schedule、(b) 有 K = 8 層的（精確；n=2048 其中一層近似）、(c) 精確、有今天的排法用不到的位移的 K = 4 層和／或尾層的、(d) 第一層 L ≠ L_acc 的精確 2-bit schedule；n=2048 是 `2/A5,3/A4,3/A5`、`2,3,3/A4`、`2,3,2,1`（第 2 層在 w = 16、M = 128）、`2/E5,2,2,2`。其他位元數印一行略過。
- `[p2k]`：
  - T3（單層）：第一層（E、A）、K ∈ {4, 8} 的中間層（E、A，位移 b = 1 和最高的合法位移）、尾層（E、A），每個 digit 值，繞回的輸出；每層雜訊 σ ÷ 模型 ∈ [0.85, 1.05]（捨去的部分用這把金鑰實際的 ‖f_Q‖²）。K = 8 的原位取模（critique F12(c)；§4.3 的 build 都用不到）：E、A 的 K = 8 層在 403,150,849 和 872,132,609 的 ring 上，金鑰在 [Q − Q/16, Q)，整個類別、模擬的 piece（stale 的列）和真的 team，和 `lm::layer_k` 逐位元相同。
  - T4（M = K 的小類別：K = 8 在 w = n/8、K = 4 在 w = n/4，每個 digit，E 和 A）。
  - T5（捨去的項單獨檢查；無雜訊的金鑰只在 TEST build 存在）：近似 gadget 的第一層和 K ∈ {4, 8} 的中間層，輸出的誤差逐係數**正好**等於 −f_Q·ε_sel（繞回的用 aut，第一層用單項式；ε_sel 由被選中的 source 在係數域重算）；變異數 ÷ ‖f_Q‖²γ²(W) ∈ [0.97, 1.03]，|平均| < 4σ/√count。
  - T6（今天的排法經過新的程式和 `layer_ring`／`p2_layer`，每一層、每個 digit 和 `_ref` 逐位元比對；bootstrap 的雜湊；模型 == 今天的 E_p2，逐層重算差 1e-12 以內）、T9（parser、順序、`P2_DERIVE_K0`、`make_p2_layer` 推出 K_0、`fold_key`、錯的 K 的拒絕，訊息都檢查）。
  - T7（端到端）：(a)、(b)、(c) 跑 NAND，解密等於 NAND、也等於同一組金鑰的 P0 路徑；(a) 跑 p = 4 的非對稱查表（含繞回的起點）和一次串接的 bootstrap，以及 two-key 的 P2；`P2_DERIVE_K0` build 改跑 (d) 和今天的排法（(a)–(c) 印略過的行）。「0 錯」只在模型的 n·p_fail < 2^-10 時檢查。**band 和 spec §4.1 不同**：[0.8, 1.15] 檢查的是 blind rotation 之後的 accumulator（rms ÷ √blind_p2，和 `[blind rotation]` probe 同一個量）；輸出的 rms ÷ 模型只印出、不檢查。原因：Q 大時沒有改的 external KS 主導輸出的雜訊（U32 邊界 203,274,241：E_p2 的 95 % [Mod]），在那裡有一組金鑰的輸出分散到 1.170、rms 1.193 [M]，測到的是 KS，不是 schedule。輸出的 band 由下面的統計跑涵蓋。
  - T7b（back end 逐位元）：T7 的每個 schedule 一組 `set_keep_poly_keys(true)` 的金鑰，金鑰係數 0 和 h − 1 的每一層，在 `hexl` 的 ring（沒有 MAC plan）和每個 block back end（`rebind_kernels_for_test`，每層各自決定）上跑同一個 accumulator，每層之後 memcmp 全部 n×N 個字。
  - T8（模型）：C++ `budget()` 用明確的輸入，對 Python 產生的 30 組常數（n = 2048／4096／8192，每個 n 三種 schedule：Stack A、有尾層的精確混合、今天的排法；KS 在 q 和 Q′），相對差 1e-9 以內（實際 0）；EncV、列數、BSK 完全相同。
  - T11（piece 和 team）：每種 Stack A 的層形狀（第一層 A；中間層 K = 8 的 E／A；中間層 K = 4 的 A），模擬 P ∈ {1, 3, 7, 64, n/A} 個 owner、正反順序、新的和 stale 的列，THREADS build 再加真的 team T = 2、3、4，和單一 owner 的同一個 body 以及 `lm::layer_k` 逐位元相同；加上一個精確 K = 4 的中間層在新的位移（n=2048 是 w = 16）經過每個 block back end 的 ring 對 `hexl` 的 ring。
  - 輔助：`lm::layer_k`（任何層形狀的 128-bit 逐項模型，T3／T11 和 S4b 的 `[kern-layer]` 的獨立參照）、`random_p2_layer(shape, ...)`、從 gadget 建的 `pbt::TestRing`。
- `[kern-boot]` C1（R4-2 b 部分的測試，改成每層）：在硬體最寬的 back end 下、沒有 `keep_poly_keys` 產生今天排法的金鑰，每一層的 panel 和 `Poly` 金鑰的釋放對照 S3b 依層型的預期（今天的排法每層都是 `gadget_Q` 的精確 K = 4 層，所以那一型走 block 才有 panel、才釋放），`p2_blocked_rule` 必須在每一層和它相同，而且每層各自釋放的結果和 S3b「兩型都走 block 才全部釋放」的規則相同（spec §3.P 第 3 點：矩陣和 §4.3 的每個 plan 兩型都走或都不走 block）。（審查後修正：第 2 階段的版本拿 `p2_blocked_rule` 本身當預期，讓「第一層永遠不走 block」的突變通過全部 295 項；現在 C1 會失敗，見最後的驗證。）
- 第 1 階段 [M]：`NTRU_TESTS=approx,p2k`（T1、T2、T6、T9）在 n=2048 VAR8 P2（序列和 `THREADS=4`）、n=2048／4096 對等設定、n=8192 VAR8 P2 都是 54 項全部通過，`P2_DERIVE_K0` 55 項，`hexl` 和 `auto` 都一樣；另外 F3（Q = 108,986,369）46 項（只跑 `auto`）、P0 54 項（只跑 `hexl`）也全部通過；整個 TEST 在 n=2048 VAR8 P2 是 253 項全部通過（`hexl` 和 `auto`）。
- 第 2 階段之後的 TEST 矩陣（spec §4.3，`hexl` 和 `auto` 都跑，全部 0 失敗 [M]）：n=2048 VAR8 P2 序列 295 項、`THREADS=4`（`OMP_NUM_THREADS=4`）300 項；n=2048 對等設定 295 項；`P2_DERIVE_K0` 296 項；P0 295 項；n=4096 對等設定 `THREADS=4` 的 `p2k,threads,p2` 89 項；n=8192 VAR8 P2 `THREADS=4` 的 `p2k` 53 項；F3 和 U32 邊界的 `approx,p2k,p2,p4b-bounds` 各 114 項；ASan + UBSan 的 `approx,threads` 67 項、`p2k` 51 項，sanitizer 沒有報任何錯。真的 team：45 個（n=2048）和 36 個（n=4096）check 行寫出「largest actual team 4」。觀察到的比值（第 2、3 階段的紀錄，兩個 back end）都在 band 內：T3 的 σ ÷ 模型 0.942–1.019（band [0.85, 1.05]）、T5 的變異數 ÷ ‖f_Q‖²γ²(W) 0.9977–1.0023（[0.97, 1.03]）、T7 的 blind rotation rms ÷ √blind_p2 0.933–1.016（[0.8, 1.15]；只印出的輸出分散 0.920–1.103、rms 0.921–1.128，第 3 階段的紀錄）。
- 突變 [M]（repository 外的副本，每次改壞一處，§4.1 的清單）：平手捨入規則拿掉 → T1、T5 失敗；捨去的項每個候選都算 → T3、T8；中間層的位移差一 → T3、T4；中間層的合併金鑰只從 v ≥ 2 開始 → T3（之後在 T6 的 oracle 當掉）；在層的程式裡丟掉繞回的那一項 → T3；K = 8 的 seam 只留 3 列 → T11；近似的金鑰當成折疊過 → T2、T3，真的把它們折疊 → T3；K = 8 的原位取模用 scheme 的 `red_Q` → T3 的四個原位取模的情況；餵給 S3b block 錯的 `wd` → T7b 當掉（SIGSEGV，執行失敗）。審查加的「第一層永遠不走 block」（`p2_blocked_rule`）→ 修正後的 `[kern-boot]` C1 失敗。

**統計（FAILURE_PROBABILITY，每組 16 組新的金鑰，n = 2048／4096／8192 共 160／96／48 次試驗）**（spec §5；第 3 階段的統計驗證，程式是 e2257c7 [M]）：

| # | 設定 | 模型 [Mod] | 捨去的部分佔 E_out [Mod] | 宣稱 |
| --- | --- | --- | --- | --- |
| 1 | n=4096 `MSG_BITS=2 P2_SCHEDULE=2/A4,3/A4,3/A4,2/A4`，預設 KS (4,8,5) | 2^-107.15 | 0.33 | 無（KS 在 q，critique F2） |
| 2 | n=8192 `MSG_BITS=2 P2_SCHEDULE=2,3,3,3 ACC_DROP_BITS=7 KS_BQ=8 KS_DROP=5` | 2^-135.62 | 0.34 | 無 |
| 3 | n=2048 NAND `P2_SCHEDULE=2/A4,3/A4,3/A4`（KS (4,7,6)） | 2^-98.50 | 0.08 | 無 |
| 4 | n=2048 `MSG_BITS=2 ACC_WIDTHS=5,5,5,5,5 KS_BQ=4 KS_DROP=4 P2_SCHEDULE=2/A5,3/A4,3/A5` | 2^-110.08 | 0.14 | 無 |
| 5 | n=4096 `MSG_BITS=2 ACC_DROP_BITS=7`（今天的排法，每層 A4） | 2^-105.08 | 0.41 | 無 |
| 6–8 | 三個 preset（`bitid.sh` 的 `<n>_stacka`） | σ_e = 1 時 2^-128.07／-135.73／-142.42 | 0.44／0.43／0.36 | −120（claim gate） |

- band：合併的 r = rms ÷ 模型 σ ∈ [0.85, 1.05]（預期 0.96–0.99：數字的模型保守 1–5 %）；每組金鑰在 q（1–5）[0.80, 1.15]、升高（6–8）[0.85, 1.15]；`[blind rotation]` 合併和每組金鑰 ∈ [0.85, 1.05]；升高的 `[ext KS] pipeline` 和 `[two-key switch]` ∈ [0.95, 1.05]；錯誤輸出 0。6–8 的 claim gate：r + 2·SE ≤ r_max（r_max = 1.0093／1.0098／1.0103 [Mod，C++ 的 `ratio_at_claim`：1.009348／1.009809／1.010253，統計驗證另外用二分法算出相同的值；spec §5 寫的 1.0094 是 1.00935 再捨入一次]）。
- 怎麼跑的：沒有 `FIXED_SEED`，金鑰和訊息都是新的亂數。VM 的兩個長工作槽一直被別的 workflow 占著，所以每組設定改用 16 個 `FAIL_KEYS=1` 的 process（每個 process 一組金鑰、1/16 的試驗次數），再照 C++ 合併樣本的方式合併（樣本數加總、rms² 依樣本數加權、SE = r/√(2S)；用 6–8 驗證過，和 C++ 自己合併的 r 相差不到 10⁻¹⁴）。6–8 另外用 `THREADS=4 FAIL_KEYS=16` 的單一 process 各再跑一次（R4-5：輸出和執行緒數無關），C++ 印出它自己的 16 組金鑰的 claim gate。128 個 process 的 `FAILURE_HASH` 都不同。

結果 [M]（每組 16 組金鑰；S = 327,680／393,216 個輸出）：

| # | 合併 r（SE） | 每組金鑰的 r | `[blind rotation]` 合併；每組金鑰 | `[ext KS] pipeline` 合併；每組金鑰 | `[two-key switch]` 合併；每組金鑰 | claim gate：r + 2·SE ≤ r_max | 錯誤輸出 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 0.9866（0.0011） | 0.9641–1.0287 | 0.9755；0.9512–0.9896 | 1.0169；0.9376–1.1049（在 q：只供參考） | — | — | 0／393,216 |
| 2 | 0.9878（0.0011） | 0.9608–1.0547 | 0.9771；0.9478–0.9971 | 1.0226；0.9497–1.2674（同上） | — | — | 0／393,216 |
| 3 | 0.9873（0.0012） | 0.9383–1.1210 | 0.9657；0.9527–0.9797 | 1.0107；0.9267–1.2534（同上） | — | — | NAND 0／327,680 |
| 4 | 0.9753（0.0012） | 0.9438–1.0284 | 0.9763；0.9666–0.9903 | 0.9757；0.9197–1.0826（同上） | — | — | 0／327,680 |
| 5 | 0.9885（0.0011） | 0.9573–1.0197 | 0.9796；0.9597–1.0059 | 1.0104；0.9437–1.0812（同上） | — | — | 0／393,216 |
| 6 | 0.9731（0.0012） | 0.9575–0.9863 | 0.9729；0.9580–0.9868 | 0.9984；0.9925–1.0058 | 1.0012；0.9873–1.0163 | 0.9755 ≤ 1.0093 通過 | 0／327,680 |
| 7 | 0.9811（0.0011） | 0.9695–0.9937 | 0.9785；0.9651–0.9937 | 0.9984；0.9866–1.0082 | 1.0001；0.9910–1.0083 | 0.9833 ≤ 1.0098 通過 | 0／393,216 |
| 8 | 0.9755（0.0011） | 0.9545–0.9915 | 0.9719；0.9526–0.9880 | 0.9976；0.9868–1.0111 | 0.9999；0.9923–1.0074 | 0.9777 ≤ 1.0103 通過 | 0／393,216 |
| 6–8（16 組金鑰的單一 process） | 0.9789／0.9792／0.9800（0.0011–0.0012） | 0.9655–0.9968 | 0.9786／0.9764／0.9758 | 1.0002／1.0013／0.9982 | 1.0017／0.9995／1.0008 | 0.9813 ≤ 1.0093、0.9814 ≤ 1.0098、0.9823 ≤ 1.0103，C++ 印「PASS」 | 0 |

- 每一個 band、probe、claim gate 都通過；沒有任何一組金鑰被標出（r_k − 2·SE_k > r_max）。合併的 r 是 0.973–0.989、`[blind rotation]` 0.966–0.980，都在預期的 0.96–0.99（模型保守 1–5 %）。
- 模型：每組設定 C++ 報表的 41–56 個數字（σ、p_fail、σ_e、E_layers、E_dropped、bracket、E_out、每層的雜訊和捨去的部分、EncV、列數、BSK……）和 `noise_model.py eval` 相同（最大相對差 4.2·10⁻¹⁶），統計驗證從 `BITID` 的 gadget 字串自己重算每層的項，相對差 0；也都等於 spec §5 的模型欄。
- KS 在 q 的列（1–5）：每組金鑰輸出的分散主要來自 q 上的 external KS，不是 Stack A。最大的幾個（3 的第 1 組 1.121、2 的第 9 組 1.055）的 `[ext KS] pipeline` 是 1.253、1.267（3 的第 1 組的 KS 平均偏了 −0.27 個 σ），而它們的 `[blind rotation]` 只有 0.958、0.991。所以 KS 在 q 的 Stack A 列可能只因為 external KS 就碰到每組金鑰 [0.80, 1.15] 的邊界（3 的第 1 組到 1.121，邊界是 1.15）；這些列本來就是沒有宣稱的模型點（critique F2）。
- 靈敏度 [Mod，用量到的比值算]：如果程式的捨去項是模型的兩倍，`[blind rotation]` 會變成 1.173–1.237（1、2、5–8）、1.134（4），模型的是程式的兩倍時 0.781–0.816、0.846：兩個方向都在 [0.85, 1.05] 外（4 剛好在外）。3 的份量小（E_out 的 0.08），只會到 1.048／0.894，抓不到；所以捨去的項真正的關卡是 T5 的精確檢查（和 T3 的 band）。這些試驗驗證的是變異數和 2^-10–2^-14 的尾巴，不是 2^-120。
- 之前就有、不是 S4a 改的（這次沒有改，記下來）：(a) C++ 判斷每組金鑰的那一行對每個 build 都用 [0.80, 1.15]（`BAND_KEY_LO`，KS 在 q 的範圍），spec §5 對升高的 build 用 [0.85, 1.15]；6–8 的每組金鑰是 0.9545–0.9968，用 [0.85, 1.15] 判斷。改這個常數會改變預設的升高列（`<n>_raised`）的 FAILURE_PROBABILITY 報表，留給之後的步驟（R4-4 第一部分改了：升高的 build 用 `BAND_KEY_LO_RAISED` = 0.85）。(b) claim gate 的 SE = r/√(2S) 把所有輸出當成獨立的，但每組金鑰之間的 r 分散約是它自己抽樣誤差的兩倍：6–8 用金鑰之間算的 SE（sd(r_k)/√16 = 0.0019–0.0025）是印出的 0.0011–0.0012 的 1.7–2.2 倍；用它算每個 gate 仍然通過（最大 0.9852 ≤ 1.0098）。R4 最後一步（F4）改成這樣：K ≥ 4 組金鑰時 gate 用 SE_gate = max(r/√(2S), sd(r_k)/√K)，claim 行兩個都印出。
- 冒煙測試 [M]（不是統計：`bitid.sh --quick` 的 FAILURE_PROBABILITY，每組 2 把金鑰、4 次試驗、8192 個樣本，FIXED_SEED=7）：`2048_stacka`（n=2048 preset）的 `[blind rotation]` rms ÷ √bracket = 0.968（兩把金鑰 0.963／0.973）、合併 r = 0.9686（SE 0.0076），claim gate 通過（r + 2·SE = 0.9837 ≤ r_max 1.0093）、LUT 0／8192 錯；今天排法的 P2 列（`2048_var8_p2`、`_lut2`、`_twokey`、`2048_raised`）的 `[blind rotation]` 是 0.967／0.989／0.975／0.976，都在 [0.85, 1.05] 內；第 1 階段的 `2/A5,3/A4,3/A5` 合併 r = 0.9554。

**最後一步在最終程式上重跑三個預設（V5 之後）**【實測】：`${n}_stacka` 的選項（宣稱 2^-120），用 `b33e81e` 的匯出（和最終程式只差 `include/Tests.h`，它只編進 TEST build），每條 16 組金鑰、FAIL_TRIALS 160／96／48（n = 2048／4096／8192）、沒有 `FIXED_SEED`、`NTRU_KERNELS=auto`；claim gate 的 SE 用 F4 的 max(SE, 每組金鑰 r 的標準差 ÷ √16)：

| 執行 | S | 合併 r（SE） | 每組金鑰的 r | r + 2·SE_gate ≤ r_max | claim gate | `[blind rotation]` 合併［每組金鑰］ | `[two-key switch]` | `[ext KS]` | 錯誤輸出 | σ_e／σ_e = 1 的 p_fail |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2048_stacka | 327,680 | 0.9769（0.0012） | 0.962–0.989 | 0.9813 ≤ 1.0093 | PASS | 0.9770 ［0.963–0.989］ | 0.9989 | 0.9964 | 0 | 8.71／2^−128.07 |
| 4096_stacka | 393,216 | 0.9832（0.0011） | 0.972–0.997 | 0.9863 ≤ 1.0098 | PASS | 0.9815 ［0.967–0.993］ | 0.9995 | 1.0007 | 0 | 17.47／2^−135.73 |
| 8192_stacka | 393,216 | 0.9777（0.0011） | 0.960–0.992 | 0.9818 ≤ 1.0103 | PASS | 0.9738 ［0.955–0.991］ | 0.9995 | 0.9960 | 0 | 43.31／2^−142.42 |

- 全部 PASS：沒有被列出的金鑰組，錯誤輸出 0。合併 r 和上表 6–8（16 組金鑰的單一 process）差 −0.0020／+0.0040／−0.0023。
- 報表的模型數字和 `noise_model.py eval --json` 相同（25 條一起比，相對差 ≤ 2.1e-16，見 R4-4 第二部分的重跑）【實測】。

**安全性**（spec §3.O；報表的安全度輸入多一行樣本數）：
- 不變的：f′ 的分佈（所以 f_Q = 1 + 2p·f′）、F 和 f_s（h、gap 的規則）、每一個錯誤分佈（EncV、合併金鑰、`ksk_aut` 的 ς²，external KSK 的 σ²）、N、Q、n、q。accumulator 的實例（N, Q, ς²）不變，所以 accumulator 的 estimator 輸入不變。
- 改變的：gadget 值 g_j（仍是 2 的冪；近似 gadget 最小的是 2^W），每個金鑰係數的 EncV 數和每個 EncV 的列數，也就是同一個 f_Q 下的 NTRU 樣本 e/f_Q + g·m 的個數（h × 每個金鑰係數的列數，`ksk_aut` 另加它的列）：對今天同一個點的列 −5 % 到 +13 %，三個 preset 對 S1 的 preset 是 0／−5／+9 %（表，每一格寫出 schedule；design_stacka §7 的表只有 −4／+7、−5、+9 % 那幾格）。這個個數重不重要還沒有定論（沒有估算）。n=8192 的 preset 沒有尾層，所以沒有 `ksk_aut`。two-key build 自動選的 σ_e 跟著 schedule 的模型：2^-122 時 σ_e 的上限是 8.72／17.47／43.31（Stack A preset），S1 的是 4.97／15.40／43.82 [Mod]，都 ≥ 1；f_s 的關卡 G-f_s 要在 σ_e = 1 跑，涵蓋每個 preset [Inf，plan §5 C4]。
- 沒有新種類的實例：每個 EncV 仍是 e/f_Q + g·m 的形式，合併金鑰帶 f_Q(X⁻¹)，和 `ksk_aut` 一樣。
- 無雜訊的金鑰（`noise = false`）只在 TEST build 存在，其他 build 傳這個參數會丟例外（無雜訊的列就是明文的 g_j·m）。
- S4 沒有做任何安全度估算。

| n | 比較的列 | Stack A | 變化 [Exact] |
| --- | --- | --- | --- |
| 2048 | 今天的對等設定 L5：46 × 135 = 6,210 | 2^-100 點 `2/A5,3/A4,3/A5`：46 × 129 = 5,934 | −4.4 % |
| 2048 | 同上 | design_stacka §4.6 的 2^-120 點（KS 在 q，模型點，不是文件的指令）`2/A5,3/A5,3/A5`：46 × 144 = 6,624 | +6.7 % |
| 2048 | S1 的 preset（今天的排法，E4）：46 × 108 = 4,968 | preset `2/A4,3/A4,3/A4`：46 × 108 = 4,968 | 0 %（對 L5 的列 −20 %） |
| 4096 | 今天的 L4 列 = S1 的 preset：32 × 136 = 4,352 | 2^-100 點和 preset `2/A4,3/A4,3/A4,2/A4`：32 × 129 = 4,128 | −5.1 % |
| 8192 | 今天的 L4 列 = S1 的 preset：26 × 140 + 4（`ksk_aut`）= 3,644 | preset `2/A4,3/A4,3/A4,3/A4`（也是 `2,3,3,3` + `ACC_DROP_BITS=7`，design_stacka §4.6 的 2^-120 點）：26 × 153 = 3,978 | +9.2 % |
| 8192 | 同上 | 2^-100 點 `2/A5,3/A4,3/A4,3/A4`（模型點）：26 × 159 = 4,134 | +13.4 % |

**新穎性：低。** BatchBoot 已經分析過 δ = 3/4（Table 2、Remark 1），也用了近似 gadget [A：引自 design_stacka §8 第 5 點；R4 的規則不讀 BatchBoot 的材料，這裡沒有重新查證]。可以說是 NTRU 特有的部分：捨去的項跟著 ‖f_Q‖² = 1 + N·4p²v 走，也就是跟著 p²（fv = 8／32／128／512 對應 p = 2／4／8／16，design_stacka §2.2），所以在 ς² = 8 時，捨去最低位對 p ≤ 4 划算、對 p ≥ 8 不划算；RLWE／RGSW 裡對應的 ‖(1, s)‖² 不隨 p 變大 [Inf]。再加上每層的 gadget schedule 和它的搜尋。

**文件裡的指令**（不是 preset 的選項值；design_stacka §5.1、plan §7.6；R4 最後一步加上了 `-DKERNELS=AUTO`）：

```bash
# n=2048 2-bit LUT，模型 2^-110.1（KS 在 q：模型點，不宣稱 p_fail，critique F2）
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 \
      -DP2_SCHEDULE=2/A5,3/A4,3/A5 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
# 2-bit、宣稱 2^-120（plan 7.1；items 1 + 3）
cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 \
      -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A4,3/A4,3/A4 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_4096 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 \
      -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,2/A4 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120 \
      -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
# n=8192 2-bit：沒標記的層加 ACC_DROP_BITS=7 = 每層 A4（模型 2^-135.6）
cmake -DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DKS_BQ=8 -DKS_DROP=5 \
      -DP2_SCHEDULE=2,3,3,3 -DACC_DROP_BITS=7 -DKERNELS=AUTO -DSELECTED_FUNC=BOOTSTRAP .
```

這些指令加了 `-DKERNELS=AUTO`（R4 最後一步）：有 AVX-512 的 CPU 上用 IFMA／AVX512 的 kernel，輸出和預設的 `HEXL` 逐位元相同；沒有 AVX-512 的 CPU 上 `AUTO` 選 `SCALAR`，比 `HEXL` 慢，這時去掉這個選項（見第 2 節的 `KERNELS`）。

**`scripts/bitid.sh`**：完整矩陣多 6 組（`<n>_stacka`：三個 preset，也就是 `<n>_raised` 加上 schedule；`2048_stacka_q`：2^-100 點，對等設定的旗標加 schedule；`8192_stacka_drop`：`2,3,3,3` 加 `ACC_DROP_BITS=7`；`2048_stacka_exact`：NAND `2,3,3`，精確的 K = 8 層，模型 2^-68.64 [Mod]），`--quick` 多 `2048_stacka`。完整矩陣因此是 33 組設定、63 對（LEGACY 只跑 BOOTSTRAP）。拿比 R4-3 舊的 golden 檔比時，這幾組是 `NO-GOLDEN`（不算失敗）。

**驗證（a 部分，開發機）[M]**（每個 build、測試、`bitid.sh` 和模型的執行都經過 `heavy`；沒有計時）：
- S3b 的重新檢查（第 0 階段，spec §8 的 R1–R38）：base 是 b5047b3（R4-2 b 部分審查修正後），38 項裡 37 項成立、1 項不同、沒有擋住的。不同的是 R19：S3b 的修正把 `ep_ntt`／`ep_ring` 的 single block 路徑集中到 `blocked_step`，所以 S4a「只有精確 gadget 才走 single block」的條件放進這個函式。另外確認了 S3b 最後的 plan 行：矩陣和 §4.3 的每個 plan 都是兩種 P2 層型都走 block 或都不走，每層各自釋放 `Poly` 金鑰就和 S3b 的規則相同（sizes 行不變）。G_base = `S3b_b5047b3.txt`（S3b 的 golden，27 組設定、51 對）。S3b 之後的 0ac7bfe（= b5047b3 + 8f34872 的單位成本 preset + 計時的文件）沒有改 C++、沒有 Tune 回合，所以 G_base 仍然有效；8f34872 的 preset 當時不在 a 部分的 base（合併後已進入本樹，見「預期的效益」）。早期階段（spec §7.0）的 10 個 commit rebase 到 b5047b3 沒有衝突，第 1 階段重跑了它們的驗收。
- 第 1 階段（C++）：13 個 build 加上每個 n 的 schedule build 都 0 個編譯警告；`bitid.sh check S3b_b5047b3.txt --quick` 在 `hexl` 和 `auto` 下都 PASS，0 改變、0 缺少、0 新增；spec §5 八組統計設定和 `test_schedules` 的 (b)、(c)（n = 2048、4096）共 12 組 FIXED_SEED=7 的 BOOTSTRAP 在 `hexl` 和 `auto` 下都驗證通過、`CIPHERTEXT_HASH` 相同；CMake 的接受／拒絕表 67／67。
- 第 1 階段（Python）：`selftest` 114 項 0 失敗；預設輸出和 b5047b3 的 `noise_model.py` 逐字相同；引擎重現 design_stacka §4.6 和 plan 7.1 的 12 個點。
- 報表（第 2 階段）：
  - `bitid.sh check S3b_b5047b3.txt --quick`：最後的樹在 `hexl` 和 `NTRU_KERNELS=auto`（ifma）下都 PASS：預設的 10 對 0 改變、0 缺少；新增的行只有 4 個 P2 的 FAILURE_PROBABILITY 對各 14 行 `probe.blind_rotation.*`；`2048_stacka` 是 NO-GOLDEN（BOOTSTRAP 101 行、FAILURE_PROBABILITY 171 行）。兩個 back end 的紀錄（各 1,099 行）用 `bitid.sh compare` 比，每一行都相同，Stack A 的列和 probe 的行也是。只有報表、還沒有 probe 的那個 commit：10 對 0 改變、0 缺少、0 新增。
  - 整份報表（遮掉計時的行）和 b5047b3 比：5 個 BOOTSTRAP 和 P0 的 FAILURE_PROBABILITY 逐字相同；4 個 P2 的 FAILURE_PROBABILITY 各多 18 行（`[ext KS]` 之後 4 行 `[blind rotation]`、14 行 `BITID`），沒有少任何一行；只有報表的那個 commit 的 10 份報表都逐字相同。
  - spec §5 的 8 組設定、`2048_stacka_exact`、`2,3,2,1`（尾層）、`P2_DERIVE_K0` 的 `2/E5,2,2,2`、n=1024 的 `2/A4,3/A4,2/A4`：C++ 報表的每個模型數字（E_p2、σ、p_fail、E_layers、E_dropped、E_ACC0、E_ksaut、每層的雜訊和捨去的部分、σ_e、σ_e = 1 時的 p_fail）和 `noise_model.py eval` 相對差 0，只有 two-key 的 σ_e（兩邊各自二分搜尋）差 1 ulp（相對 3.5·10⁻¹⁶）；EncV、列數、BSK、每層的 gadget 完全相同；印出的 σ、p_fail、σ_e 和每層的雜訊位數相同，schedule 的項那一行和 Python 印的一字不差。spec §5 的 8 組和 `2,3,2,1` 的 CIPHERTEXT_HASH 和第 1 階段的相同；也在 `auto` 下跑的（run 4、5、`2048_stacka_exact`、`2/E5,2,2,2`、`2,3,2,1`，後者另外跑 `avx512`、`scalar`）每一行 `BITID` 和雜湊都和 `hexl` 的相同。
  - probe 的其他形式 [M，冒煙，每組 2 把金鑰、4 次試驗]：`P2_DERIVE_K0`（今天的排法，`bitid.sh` 的 `2048_var8_p2_k0` 旗標）和 golden 檔比 0 改變，只多 14 行 probe，`[blind rotation]` r = 0.969；`2,3,2,1`（尾層，NAND）r = 0.985，`hexl` 和 `auto` 每一行相同；`2048_stacka` 的 `THREADS=4` build（`OMP_NUM_THREADS=4`，`hexl` 和 `auto`）每一行 `BITID`（probe 和 `FAILURE_HASH` 在內）都和序列 build 的相同。P0（VAR8）的 FAILURE_PROBABILITY 和 golden 檔的 `2048_var8_p0` 每一行相同（沒有 probe）。
  - `ENABLE_MEMORY_CHECK`（n=2048 VAR8 P2，FIXED_SEED=7）：記憶體報表和 b5047b3 的逐字相同；只有第 1 階段（陣列加寬、還沒改 `measure_amortized`）的 b56ad6e 多 35,328 byte（46 × 4 層 × 192 byte）。
  - 0 個編譯警告：最後的樹 12 個、只有報表的 commit 10 個 `bitid.sh` 的 build，以及這一節另外的 build（上面的 schedule build、probe 的 FAILURE_PROBABILITY build（`THREADS=4` 在內）、P0、LEGACY 的 BOOTSTRAP 和 FAILURE_PROBABILITY、native 的 n=2048、TEST、`ENABLE_MEMORY_CHECK`）。LEGACY 的 BOOTSTRAP 用 `bitid.sh` 的 `2048_paper_legacy` 旗標，45 行和 golden 檔的相同；TEST build（第 1 階段的 `Tests.h`）的 `approx,p2k` 54 項全部通過。
- 測試（第 2 階段）：見「測試」（§4.3 的 TEST 矩陣、真的 team、觀察到的比值、突變）。
- 審查（第 3 階段，`git diff b5047b3..e2257c7` 對 spec §3.A–3.P、§4 和重新檢查的調整）：C++ 的每一項都成立：gadget 的平手規則和 digit 範圍、每層的位移和 digit、繞回的集合（第一層 v ≥ 2、中間層 v ≥ 1 的合併金鑰）、K − 1 = 7 的 seam、唯一的判斷 `p2_blocked_rule`（分派、打包、釋放、`rebind_kernels_for_test`、context 的大小）、原位取模用 body 自己的 K、亂數的順序、`sched_ref_` 只在序列的地方寫、模型的加總和單位、報表和 `BITID` 的規則、probe、CMake 的檢查和「只有給了才加定義」。另外跑過 [M]：`noise = false` 在不是 TEST 的 build 丟 `std::logic_error`（BOOTSTRAP build 裡的探針，11／11）；L = 3 < D = 4 的精確 K = 4 層（其中一層在新的位移 w = 16）在 `hexl`、ifma、avx512、scalar 下走 S3b 的 block，`CIPHERTEXT_HASH` 都相同，K_0 存的和推出的都是；n=8192 只給 `ACC_DROP_BITS=7`（每層 A4，含近似的 1-bit 尾層）端到端，每個 back end 的雜湊相同，`[blind rotation]` 0.948；把今天的排法寫成 schedule（n=2048 `2,2,2,2`、n=8192 `2,2,2,2,2,1`）和預設 build 的雜湊、每個模型數字完全相同，只多 schedule 的 `BITID` 行。找到的問題和修正見下面。
- 矩陣驗證（第 3 階段，e2257c7 的匯出）：`bitid.sh check S3b_b5047b3.txt --full` 在預設 build（`hexl`）、`THREADS=4`（`OMP_NUM_THREADS=4`）和 `NTRU_KERNELS=auto`（ifma）下都 PASS：63 對裡 G_base 的 51 對都 PASS（3,684 行相同，0 改變、0 缺少），12 對 NO-GOLDEN 正好是 6 組 Stack A 的列；新增的行只有 18 個 P2 的 FAILURE_PROBABILITY 對各 14 行 `probe.blind_rotation.*`，BOOTSTRAP 對沒有新增。三份紀錄（各 5,439 行）用 `bitid.sh compare` 比，每一行都相同，Stack A 的列也是；6 組 Stack A 的列在 `NTRU_KERNELS=avx512`、`scalar` 下每一行也都和 `hexl` 的相同；`2048_stacka`、`2048_stacka_exact` 在 `THREADS=4` 加 `auto`（dynamic；後者另跑 static）下也相同。預設列的整份報表（遮掉計時）和 G_base 自己的執行紀錄比，33 份相同、18 份只差 probe 的 18 行；`auto` 對 S3b 的 `auto` 紀錄也一樣，所以 ifma 下的 `kernels:`、`sizes`、context 行都和 S3b 的相同（每層各自釋放 `Poly` 金鑰在每個矩陣的 plan 上都和 S3b 的規則一致）。147 個 build 都 0 個編譯警告（CMake 只有原有的提示）。profile 的計數見「大小和計數」。Python：預設輸出和 b5047b3 的逐字相同（只有 `selftest` 多的行、說明文字和 argparse 的用法行不同），R4-3 的 45 個指令、引擎的 12 個點和 T8 的常數也重現；CMake 的接受／拒絕表 67／67，兩個選項不會留在 cache 裡。FIXED_SEED 的 TEST build：原有群組除了 `[kern-boot]` two-key P2 NAND 的輸出雜湊（前一個 p = 4 的情況依 ksk_aut 的規則不再產生 `ksk_aut`，之後抽的亂數錯開；每個 back end 的雜湊仍然相同）和規定要改的 `[gadget]`、C1 的文字以外，每一行都和 b5047b3 的相同。
- 統計（第 3 階段）：見「統計」。
- 修正（第 4 階段）：審查找到 5 項（1 中、1 低、3 小）、矩陣驗證 1 項（小）、統計驗證 5 項（2 小，3 低但都是之前就有、不是 S4a 的程式）：
  - `[kern-boot]` C1 拿 `p2_blocked_rule` 本身當預期，「第一層永遠不走 block」的突變（在 `p2_blocked_rule` 裡加 `if( s.first ) return nullptr;`）通過全部 295 項。重現 [M]：e2257c7 的 `Tests.h` 加這個突變，`NTRU_KERNELS=auto` 下 `kern-boot` 5 項 0 失敗，C1 印「138 of 184 ... DIFFERENT」。改成對照 S3b 依層型的預期（見「測試」）。
  - `noise_model.py` 的 `check_schedule_k0` 只看 k ≥ 2 的層，所以 `eval ... --schedule 2,2,2,1/A4 --p2-k0-derived` 給出完整的模型，CMake 和 C++ 卻拒絕這個設定：改成拒絕任何近似層（含 1-bit 尾層）和 3-bit 層，和 C++ 的 `set_p2_schedule` 相同，`selftest` 加這個拒絕。
  - 文件和註解：CMakeLists.txt 過時的「還沒有東西讀它們」；本小節計數表的乘加（每一列都寫第 0 層繞回的乘積，n=8192 的 S1 preset 另列尾層的 ksk_aut）、樣本數的表（每一格寫出 schedule）、T7 的 band 和 spec §4.1 不同（寫在「測試」）、r_max 1.0093、2 的捨去份量 0.34、KS 在 q 的每組金鑰的分散。
  - 沒有改（之前就有）：C++ 每組金鑰的 band 對升高的 build 也用 [0.80, 1.15]；claim gate 的 SE 沒有算金鑰之間的分散（見「統計」）。
  - 修正後重跑 [M]（修正後的工作樹的匯出，每一步都經過 `heavy`）：8 個 TEST build（n=2048 VAR8 P2 序列和 `THREADS=4`、對等設定、`P2_DERIVE_K0`、P0、ASan + UBSan，以及兩個突變的副本）都 0 個編譯警告，ASan + UBSan 也是（C1 新的訊息用 `snprintf`）。突變：e2257c7 的 `Tests.h` 加「第一層永遠不走 block」，`kern-boot` 5 項 0 失敗（C1 通過：重現了問題）；修正後的 `Tests.h` 加同一個突變，C1 失敗（「p2_blocked_rule DISAGREES ... DIFFERENT」）。沒有突變時：n=2048 VAR8 P2 的整個 TEST 在 `hexl` 和 `auto` 下都是 295 項 0 失敗（每個群組的項數和 e2257c7 的相同）；`kern-boot` 在 `THREADS=4`（`OMP_NUM_THREADS=4`）、對等設定、`P2_DERIVE_K0`、P0 的 build（`hexl` 和 `auto`）和 ASan + UBSan（`auto`）下都是 5 項 0 失敗，sanitizer 沒有報任何錯；每次 C1 都印「184 of 184 ... the plan blocks P2 layer 0: yes, layers m>=1: yes ... p2_blocked_rule agrees on every layer; S3b's whole-build rule would release all: the same」。Python：`selftest` 114 項 0 失敗，預設輸出和 b5047b3 的逐字相同，R4-3 的指令、引擎的 12 個點和 T8 的常數都和 e2257c7 的相同（只有那個拒絕訊息變長）；`eval --schedule 2,2,2,1/A4 --p2-k0-derived` 現在和 CMake、C++ 一樣拒絕，精確的尾層照樣接受。CMake 的接受／拒絕表 67／67。修正沒有動到 BOOTSTRAP 和 FAILURE_PROBABILITY 會編譯的程式（`Tests.h` 只在 TEST build 編譯，CMakeLists.txt 只改註解），所以上面的統計和 `bitid` 的結果也適用於最後的 commit。
  - golden：之後的步驟（S4b）用這一步最後的 commit 在乾淨的 worktree 上記錄的 `<golden 目錄>/S4a_<commit>.txt`（`bitid.sh record --full`，預設 build，33 組設定、63 對）作比較的基準。


### R4-3 Stack A：K = 8 和近似層的 block（b 部分；`include/kernels/*`、`src/kernels/*`、`include/ProfileReport.h`、`scripts/check_isa.sh`、`include/NTRU.h`、`src/NTRU.cpp`、`src/P2.cpp`、`main.cpp`、`include/Tests.h`、`scripts/noise_model.py`）

使用者第 3 項的 b 部分（S4b）：a 部分的 K = 8 層和近似 gadget 的層在 `hexl` 以外的 back end 也走 register-blocked 的乘加（R4-2 b 部分的 block 擴充到 K = 8、每個 block S = 8 個 source，以及近似 gadget），所以 Stack A 的設定在 `NTRU_KERNELS=auto`（或 `-DKERNELS=AUTO`）下也變快。每個 back end 的輸出都和 `hexl` 逐位元相同。今天的排法（沒有 `P2_SCHEDULE`、`ACC_DROP_BITS`）的 plan、報表的每一行、金鑰和輸出都和 a 部分相同；Stack A 的設定在 `hexl` 下也不變（block 只在其他 back end 跑）。分四步：block（kernel TU）、in situ 的關卡、整合（plan、分派、panel、工作區、body、測試）和 VM 計時；計時是之後的階段，結果會寫在本小節最後。

**Block（kernel TU；9d46b43、448d00a、f3fd0b4，審查後 0afebd3、3676f8b、7c576e0）。**
- 表多兩個維度：K 槽（K = 4：每個 block S = 4 個 source；K = 8：S = 8 ≥ K − 1，critique F5，所以每一對繞回的 (source, digit) 都在類別的最後一個 block）和精確度（精確 gadget：第 0 列是 source 本身，P0-A 的折疊；近似 gadget：每一列都是 digit 列，沒有第 0 列可以抄）。`kern::scatter_fn`／`split_fn(set, K, ka, derived, mode, D, exact)`：K = 8 是第 1 槽，`exact = false` 是近似 gadget 的 entry。
- 有 body 的 entry：K = 8 的 scatter（精確和近似，K_0 存的）、K = 4 近似 gadget 的 scatter 和 split（K_0 存的），金鑰都是 PanelU32；自己 D 的 body 只有 D = 3、4（A4、A5、E4 和 `ACC_DROP_BITS` 的層），其他 D 和繞回的形狀（LAST、LAST_TAIL）走 runtime-D 的 body（正確、比較慢）。null 的 entry：K_0 推出的 K = 8 和近似 gadget（推出 K_0 需要 ⟨g⁻¹(c), g⟩ = c）、K = 8 的 split（第一層一律 K = 4，k_0 = 2）、RowsU64 的 scatter／split。
- 近似 gadget 的 block 沒有第 0 列的複本：繞回的 source 的每一列都倒著讀（lane-reversed），`ScatterArgs`／`SplitArgs` 的 `row0` 不用；輸出寫回 source 的 accumulator 列，它不是任何一個運算列。
- K = 8 的 MIDDLE 形狀改成 key-major 的順序（每個 digit 列 d 先讀 S 個 source 的運算列，每把 (v, d) 金鑰只展開一次，乘進它給的 S 個輸出）：IFMA52 的 spill 從 36／114 降到 0／0（D = 3／4；先照 S3b 的順序實作再改，量的是 static 計數 [M，`check_isa.sh` 的表]）；U32 的 block 另外在每個和上加一個空的 asm（防止 GCC 把幾個 (v, d) 的乘積先算好再加），avx512 的 U32 是 43／43、ifma 的 U32 是 52／52 [M]（K = 4 近似：IFMA52 0／0、avx512 U32 20／46、ifma U32 30／62）。
- 上限（`include/kernels/Bounds.h`，`BlockShape::exact`）：近似 gadget 每個 source 有 D 個 digit 乘積，都小於 A·Q：src = D(A·Q − 1)(Q − 1)，scatter 的輸出 K·src，split 是 src 和 K(Q − 1)²，seam 的 fix-up 都要 < 2^62；推出的 K_0 是一個不成立的判斷。精確 gadget 的式子照舊。
- 代價：每個 kernel TU 的編譯 CPU 時間 ×1.55–1.66（中位數，交錯量 3 次），kernel object 的 .text 從 195–287 KB 變成 313–393 KB，TEST 的 `ntru_bench` 3.15 → 3.80 MB [M]；K = 4 精確的 scatter 和 split 的機器碼在三個向量 TU 裡和 S3b 的相同（正規化的反組譯比對），只有 GCC 的 IPA-CP 少做了幾個 single body 和 scalar TU 的推出 split body 的常數複本（同樣的原始碼、同樣的結果；scalar 和 avx512 的這些 body 沒有人計時）[M]。
- `[kern-mac]`（27 → 44 項）：每個新的 (K, D, mode, 精確度) 的 entry，兩個連續的 block 帶 carry、全部 Q − 1 的列、近似 gadget 每一列都在它的上限 A、每個上限邊界上的拒絕、Q ∈ {論文的 Q、VAR8、108,986,369、203,274,241}、對齊和沒對齊的列；審查後（3676f8b）測試列之間的每個字放 canary，每次執行後檢查（多寫或多讀一個 slot vector 會失敗，兩個這樣的突變以前通過、現在失敗 [M]），並且（7c576e0）每次呼叫 block 之前 flush stdout，當掉時 log 不會少行。spec §4.2 的五個突變（K = 8 第一個繞回的 source 錯一、近似的第 0 列從被覆寫的 source 讀、合併 panel 的索引錯一、K = 8 的 LAST_TAIL 只寫 3 列 tail、K = 8 沒對齊的列用對齊的 load）都讓 `[kern-mac]` 失敗（最後一個是 SIGSEGV）[M]。
- profile 報表的 block 熱微基準（R4-2 b 部分寫的「新的三行」）多了第四行 `scatter MIDDLE K=8 S=8, approximate D=<D-1> (PanelU32)`：K = 8、S = 8 的近似 scatter MIDDLE（一個 D 位 gadget 的 A<D> 層，D − 1 個 digit 列），同樣是熱的微基準，不是 in situ 的成本（in situ 見下一段）。例如 n=2048 對等設定、`NTRU_KERNELS=auto`（D = 4）：參照 5.572 µs、IFMA52 + Split52 1.020（×0.18），U32 ×0.28–0.29 [M，熱的微基準]。
- `scripts/check_isa.sh` 的 spill 表（資訊，不是檢查）多列 K = 8 和近似 gadget 的 MIDDLE body（見 `scripts/README.md`）。

**In situ 的關卡 [M]**（S4b 的 gate，開發 VM 的安靜時段 `gate:S4b`，`taskset -c 2 nice -n 10`；不是論文數字）：repository 外的程式（`insitu_k8.cpp`，從 R4-2 b 部分的 `insitu_mac.cpp` 改寫）在 n=2048 的 2^-100 點的兩個 K = 8 層（w = 2、M = 1024，A4；w = 16、M = 128，A5），金鑰放在 BSK 的位置（每一輪換一個金鑰係數）、兩個冷的 16 MiB accumulator 陣列、TWO_Q 的 digit 列，比較 IFMA52 的近似 scatter block 和參照的乘加（`p2_mid_piece<8>` 的呼叫方式），每次 400 輪（兩種順序各 200），每一層之後輸出相同。
- f_ifma = block ÷ 參照 = **0.218**（兩次 0.2219、0.2138；權重是兩層在參照乘加裡的比例 3/7、4/7）；preset 的層（D 3／3）0.244；U32 + Split52 0.314、U32 + DoubleMullo 0.331；K = 4 的近似 scatter（資訊）0.256–0.260。in situ ÷ 熱的微基準 ≈ 1.18（S3b 的 K = 4 是 1.15）。
- spec §0.2 估的 K = 8 係數是 0.26–0.35 [E]；量到的更低。關卡的門檻 [Mod，2^-100 點的分段]：f ≤ 0.85 才值得整合，f ≤ 0.43–0.44 時乘加的目標（R3 ≤ 0.40）就達到，f 在 (0.61, 0.85] 時才先做一次有限的 block 調校；0.218 都在門檻內，所以沒有調校，直接整合。

**Plan：每個 shape 一個 step**（`include/kernels/Kernels.h`、`src/kernels/dispatch.cpp`）。
- `kern::P2Shape`（第一層或中間層、K、D = 層的 gadget 的列數、精確與否、K_0 的形式）。`kern::Shape::p2_shapes`：schedule 不是今天的排法時，`kernel_shape()` 放入它的 one-hot 層裡 P2 層型的 step 不涵蓋的形狀（K = 8、近似 gadget、位數超過 L_acc 的精確 K = 4 層），各一次；今天的排法沒有，所以它的 plan 和 `kernels:` 行和以前一字不差。
- `plan_mac` 對每個 shape 用和 7 個層型同一段選擇（一個共用的函式：block 組依 back end 的順序、forward 模式從最懶的開始），K、D、精確度、K_0 的形式明確地傳給上限的檢查（`BlockShape::exact` 預設是 true：近似的層用精確的判斷可能拿到比它的和允許的更懶的模式，S4b 審查的 F6）；一組 block 的表裡缺少這種層要跑的任何一個 mode 的 entry 時，這組就算拒絕（F1：K = 8 或近似 gadget 推出 K_0 → 參照 body，而不是到查表時才丟例外）；`MacStep::generic` 照表裡實際有沒有自己 D 的 body（F2：K = 8 和近似的 entry 只有 D = 3、4）。`MacStep` 記下它檢查的 K 和精確度，`MacPlan::shape_steps` 是 (shape, step) 的表，`p2_step(shape)` 找完全相同的形狀（沒有的就是參照 body；不在使用時才規劃）。
- `set_p2_schedule` 換了 schedule 之後重做 plan（同樣的要求、back end 和 NTT engine，就像 `gen_gadget_matrix` 做的；失敗時恢復原來的 schedule）；`gen_gadget_matrix` 先把 schedule 設回今天的排法再重做 plan，所以第二次呼叫不會帶著舊 schedule 的形狀。
- 例子（spec §4.2 的 F6 檢查，`[kern-layer]` 的第 (7) 項）[Exact]：Q = 108,986,369（F3）的 K = 8、D = 3 近似層在 ifma／avx512 下是 U32 TWO_Q（RAW 的和 504 Q² > 2^62），精確的同樣形狀是 RAW（344 Q² < 2^62）；Q = 203,274,241 在 scalar 下 K = 8、D = 4 近似層是 CANON（HEXL 的 RAW = 4：128 Q² > 2^62），精確的是 RAW（104 Q²）。

**分派（S4b 的規則，`p2_blocked_rule`）。** 分派、打包 panel、產生金鑰後釋放 `Poly` 金鑰、`rebind_kernels_for_test`、`prepare_context` 和報表都問同一個判斷，只改了它的內容：沒有 MAC plan 或尾層 → 參照 body；精確 K = 4、L 不超過那一型的 step 的 D → S3b 那一型的 step（那一型走參照 body 時就是參照 body：今天的排法和每個預設 build 都是 S3b 的規則）；其他每個 one-hot 層 → plan 給它的形狀的 step（`p2_step`），沒有或被拒絕時是參照 body。用 scheme 自己的 plan 的 ring（`layer_ring`、`ring_for`）因此看到 schedule 的形狀；測試另外建的 ring（`ring_for(g)` 在今天排法的 scheme 上）沒有這些形狀，照舊走參照 body，也不打包 panel。分派在任何平行區域之前另外檢查 step 的 K、精確度和 D 是這一層的（不是就丟 `logic_error`）。

**金鑰 panel 和釋放。** `pack_p2_layer(key, shape, mod)`：one-hot v0..K−1（K_0 推出時 v0 = 1）、合併金鑰（第一層 2..K−1，中間層 1..K−1），每把 L 列，每把的列數都檢查；精確 gadget 的金鑰在折疊之後打包，近似的在加密之後馬上打包（它們不折疊）。原本的 `pack_p2_layer(key, layer, mod)` 只剩今天排法的包裝（K ≠ 4 丟例外）。`check_p2_panels` 用 K 檢查（one-hot K − v0 把、合併 K − 2 或 K − 1 把、D = L）。釋放照 a 部分每層各自決定；`auto` 下 Stack A 的 preset 每一層都走 block，所以 BSK 全部是 u32 panel：`2048_stacka` 38.81 → 19.41 MiB [Exact]，2^-100 點 46.36 → 23.18 MiB（`sizes` 行，[M]）。

**工作區（`include/NTRU.h` 的 `BlkRows8`）。** S3b 的 `BlkRows`（K = 4，17 個固定列）一個字都沒改（今天的層的位置不變，不會有計時的退步）；K = 8 的排法 `BlkRows8` 放在同一個 `ThreadWs::blk` 配置裡：8 個 source、7 列 carry、7 列 head、7 列第 0 列的複本（21 個固定列，沒有單項式列：K = 8 層一律是中間層），同樣每列錯開 64 byte。`prepare_blk(ctx, F, K)`：K = 8 時配置 max(words(F), words8(F)) 個字，只要配置比需要的小就重新配置（S3b 的版本在 F 已經夠時就跳過，一個 K = 4 層之後的 K = 8 層會被跳過）。K = 8 的區域開始之前檢查每個執行緒的 `blk`（rule R6）；`decompose_ring` 對指到 `blk` 裡的 digit 列另外檢查它的結尾也在配置裡面。

**Body（`src/P2.cpp`）。** `p2_mid_blocks<K>` 跑 K = 4（S = 4，`BlkRows`）和 K = 8（S = 8，`BlkRows8`，seam 7 列）；`p2_first_blocks<4>` 也跑近似 gadget 的第一層。運算列一律由 `mac_operands` 給（近似 gadget：L 個 digit 列），近似 gadget 不給 `row0`；`split_reduce` 照舊是 false（plan 檢查過 seam 的和）。layer 的 plan 不用改：K = 8 的對齊 A = min(8, M)、seam 7 列（a 部分已經是這樣）。profile 的計數照參照 body 的算法（每個 source K·L 個乘積，K_0 存的），所以 `hexl` 和 `auto` 的計數相同。

**報表。** `kernels:` 行的 MAC 一段在有形狀時多一段 `schedule shapes (R4-3b): ...`，每個形狀寫出 block 組、digit 列的模式、S、對齊、近似 gadget「no row-0 copy」，上限一段也列出它們的判斷；`P2 layers:` 行寫出每層實際跑的 step，參照 body 時寫 plan 的原因（不再是 a 部分的「S4b」）。2^-100 點在 `NTRU_KERNELS=auto`（這台 VM 是 ifma）[M]：

```
  P2 layers: 0 blocks IFMA52 TWO_Q; 1 blocks IFMA52 TWO_Q; 2 blocks IFMA52 TWO_Q
  kernels: ifma ... | MAC per layer type: ... ; schedule shapes (R4-3b): first K=4 D=4 approximate: split blocks IFMA52 + Split52,
    keys u32 panels, digit rows TWO_Q (below 2Q), S=4 sources per block, pieces aligned to min(4,M) sources, no row-0 copy (every
    row a digit row); middle K=8 D=3 approximate: scatter blocks IFMA52 + Split52, ..., S=8 sources per block, pieces aligned to
    min(8,M) sources, no row-0 copy (every row a digit row); middle K=8 D=4 approximate: ...
```

近似 gadget 的尾層仍走參照 body（single block 只接受精確 gadget；沒有 preset 用近似的尾層）。

**Python（`scripts/noise_model.py`；細節在 `scripts/README.md` 的 R4-3 一節）。** 每層的 MAC plan 用 C++ 的 S4b 規則（`STACKA_BLOCKS = True`：精確 K = 4、L ≤ L_Q 的 one-hot 層用 `mac_plan` 那一型的 step；其他 one-hot 層用自己的形狀，`block_bounds_ok` 的 K、D、精確度、K_0 形式，表裡沒有的 entry 也拒絕；尾層照舊），`kernels-vm` 的乘加多了 K = 8 的值：`"IFMA52/K8"` 0.05437 µs、`"U32/K8"` 0.07831 µs [E：preset 的參照乘積 0.2494 [M] × 關卡的 0.218／0.314 [M]]，計時階段會用它自己的量測換掉。

**測試**（`include/Tests.h`；沒有新群組，擴充原有的 `kern-*`）：
- `[kern-layer]` 加 (6)：這個 build 的 ℓ_pos 的 `[p2k]` schedule（a）Stack A 和（b）有 K = 8 層的每一個 one-hot 層形狀（P2 層型的 step 涵蓋的精確 K = 4 層除外），加上 T3／T4 的固定形狀（近似的第一層；K = 4 和 K = 8、精確和近似的中間層，在 b = 1、最高的位移和 M = K；位數超過這個 build 的 gadget 的精確 K = 4 層，K_0 存的和推出的），每個 back end 一個用這些形狀做的 plan、每個形狀的 gadget 一個 ring，同樣的隨機金鑰和 panel：分派拿到的 step 必須是 plan 給這個形狀的、K／精確度／D 都對（F6），整個類別和切成 piece（P = 1、3、7、64、n/A，正反順序，新的和 stale 的列；OpenMP build 再加真的 team）都和參照 body 的 n×N 個字 memcmp 相同，參照 body 又和 `lm::layer_k` 相同。n=2048 VAR8 P2 是 13 個形狀，三個 back end 都走 block [M]。(7)：每個形狀的 plan 的選擇（上面的 F6 例子；K = 8 和近似 gadget 推出 K_0 是參照 body、原因寫出缺少的 entry；`generic` 和表一致；沒有形狀的 plan 的行沒有 schedule 的那一段）。n=2048 VAR8 P2 的 `[kern-layer]` 從 15 項變成 29 項。
- `[kern-boot]` 加：每個 Stack A schedule 一組金鑰（build 自己的 `P2_SCHEDULE`／`ACC_DROP_BITS`，再來是 `[p2k]` 的 (a)、(b)；`P2_DERIVE_K0` build 用 (d)：第一層位數超過 build 的 gadget、K_0 推出的精確 K = 4 形狀；有 `KS_QBITS` 的 build 用 two keys 和升高的 key switch，否則一把金鑰、key switch 在 q），同樣的 NAND 密文在 `hexl` 和每個有 block 的 back end 下 bootstrap，輸出相同。n=2048 VAR8 P2 從 5 項變成 7 項。
- `tests::check()` 每一行之後 flush stdout（S4b 審查的 V1：當掉時不會少行）；`random_p2_layer(shape, ...)` 用這一層自己形狀的 panel。
- 項數：n=2048 VAR8 P2 序列 build 多 16 項（`[kern-layer]` 14、`[kern-boot]` 2）。`[kern-boot]` 新的金鑰會抽亂數，所以 `FIXED_SEED` 的 TEST build 裡排在它之後的群組（`[p4b-bounds]` 起）抽到的金鑰和以前不同（它們的檢查不依賴是哪一組金鑰）；BOOTSTRAP 和 FAILURE_PROBABILITY 不受影響。
- 突變 [M]（repository 外的副本）：見最後的驗證。

**預期的效益（b 部分之後）**（[Mod，本樹的 preset，K = 8 的係數來自 S4b 計時的 profile，見下面的「VM 計時」；`scripts/noise_model.py schedule` 的引擎，細節和每個點在 `scripts/README.md` 的 R4-3 一節]；比值 = 新 ÷ 同一組成本自己的「今天的列」，前面 `hexl-vm`、後面 `kernels-vm`）：K = 8 和近似層也跑 block 之後，`kernels-vm` 在每個點選的 schedule 和 KS gadget 都和 `hexl-vm` 相同。n=2048 的 2^-100 點 `2/A5,3/A4,3/A5` ×0.786／×0.731；plan 7.1 的三個 preset 對 S1 的升高 preset ×0.826／×0.845／×0.765 和 ×0.772／×0.813／×0.686，對今天的對等設定 ×0.681／×0.697／×0.760 和 ×0.640／×0.675／×0.680。spec §0.2 的「auto after S4b」是 ×0.78–0.82／×0.82–0.85／×0.70–0.74（K = 8 係數 0.26–0.35 [E]）。照 a 部分的校正，每個比值當成 ± 3 個百分點；量到的值在下面的「VM 計時」。

**VM 計時 [M]**（這台 4 vCPU 的開發 VM，S4 spec §6 的計時窗口 `timing:S4b`：2026-12-11 01:14–03:14 UTC，R3u 在 03:35–03:46 UTC。下面是同一台 VM 上成對量測的比值，不是論文數字；論文要用的數字只能來自 c8a，見第 7 節。）
- 做法：新的程式是 6decd43 的匯出（會編譯的檔案和本節的程式相同），舊的是 S3b 最終 commit 0ac7bfe 的匯出；`-DSELECTED_FUNC=BOOTSTRAP`、`ENABLE_PROFILE=OFF`（R3 的 profile build 除外）、`BENCH_ITERS` 5／5／2（n=2048／4096／8192），14 個 build 都 0 個編譯警告。每列是兩個 process 的 ABAB 配對（偶數對 AB、奇數對 BA；BOOTSTRAP 的列 6–8 對，profile 的列 16 對）。每次執行用 `taskset -c 2 nice -n 10`（R7 只用 `nice`），先清掉 `NTRU_*`、`HEXL_DISABLE_*`、`OMP_*`，再設這一列的環境；執行前檢查閒置（1 分鐘負載 ≤ 1.5、沒有別的重行程；窗口裡 `heavy` 的長工作暫停、短工作停掉）。比值 = B ÷ A，寫每對比值的中位數（最小–最大）。每次執行的 Verification 都 PASS，`kernels:` 行都是指定的 back end（`auto` 是 ifma）。
- 和 spec §6.1 不同：S3b 的 in-process A/B 程式（`ab_insitu.cpp`）和它的計時工具不在這次的環境裡，所以 R2、R4 只有兩個 process 的配對，R2 的目標用兩個 process 的中位數判斷。

| 列 | A → B | 預期 [Mod，本樹的 preset] | `hexl` [M] | `auto` [M] |
| --- | --- | --- | --- | --- |
| R1 | 對等設定，S3b 最終 → 新程式：n=2048／n=8192 | ×1.00 ± 3 % [A] | ×1.010（0.995–1.044）／×1.004（0.971–1.039） | ×0.994（0.951–1.049）／×0.973（0.931–0.995） |
| R2 | n=2048 對等設定 → 2^-100 點 `2/A5,3/A4,3/A5` + KS(4,8,4)，都是新程式 | `hexl` ×0.786、`auto` ×0.731 | ×0.798（0.781–0.819） | ×0.734（0.726–0.764） |
| R2 | S3b 最終的對等設定 → 2^-100 點 | — | ×0.811（0.789–0.835） | ×0.743（0.727–0.770） |
| R2 | S3b 最終的對等設定 `hexl` → 2^-100 點 `auto` | ×0.523（spec ×0.53–0.56） | — | ×0.528（0.517–0.540） |
| R4 | S1 的升高 preset（S3b 最終）→ plan 7.1 的 preset，n=2048／4096／8192 | `hexl` ×0.826／×0.845／×0.765；`auto` ×0.772／×0.813／×0.686 | ×0.839（0.817–0.858）／×0.885（0.865–0.903）／×0.779（0.752–0.798） | ×0.810（0.772–0.848）／×0.852（0.823–0.887）／×0.708（0.696–0.780） |
| R5 | 對等設定（新程式）→ plan 7.1 的 preset，n=2048／4096／8192 | `hexl` ×0.681／×0.697／×0.760；`auto` ×0.640／×0.675／×0.680 | ×0.697（0.672–0.715）／×0.723（0.699–0.738）／×0.772（0.763–0.795） | ×0.647（0.617–0.668）／×0.699（0.664–0.717）／×0.702（0.686–0.743） |

- 目標（spec §6.2）都達到，不需要調校的一輪：R3 的 MAC 段 `auto` ÷ `hexl` ×0.227 ≤ 0.40；R2 的 `auto` ×0.734 ≤ 0.85。使用者說的 ×0.78–0.86 對應 R2：`hexl` ×0.798、`auto` ×0.734。
- 各列量的是哪一項（R4 最後一步補上）：第 3 項單獨的增益是 R2（n=2048 的對等設定上）和 R4（在第 1 項的升高 preset 之後）；R5 從對等設定到 plan 7.1 的 preset，是第 1 + 3 項合起來的增益，不是第 3 項單獨的。
- R4 最後一步（S6）的計時重量了 R4 和 R5（S/R、S/P，每種 back end 8 輪）：3 個 n × 2 種 back end × 2 種比值共 12 個，和上表的差都在兩邊標準誤差合起來的 2 倍以內，也就是一致；差最大的是 n=8192 `hexl` 的 R5（S6 是 ×0.734）。S6 的數字和換算見第 1 節的 R4 總結和 COMPARISON.md 第 6 節。
- 實測減模型（百分點）：R2 `hexl` +1.2、`auto` +0.3，對 S3b 的 `hexl` +0.5；R4 `hexl` +1.4／+4.0／+1.4、`auto` +3.8／+4.0／+2.2；R5 `hexl` +1.6／+2.6／+1.2、`auto` +0.8／+2.4／+2.3。每一列量到的比值都比模型大，也就是加速都比模型估的少；a 部分的校正是模型樂觀 1.7–2.4 點。超出 ± 3 點的只有 R4 的 n=4096 `hexl` 和 n=2048／4096 `auto`。R4 的分母是 S1 的升高 preset，它對對等設定（R5 ÷ R4，兩列的中位數相除）實測是 `hexl` ×0.831／×0.817／×0.991、`auto` ×0.800／×0.820／×0.992，模型是 ×0.825／×0.825／×0.993 和 ×0.829／×0.830／×0.991：`auto` 的 n=2048 在分母那一邊就比模型快 3 點。n=4096 的 preset（`2/A4,3/A4,3/A4,2/A4`）是三個 preset 裡唯一有 K = 4 中間層的。
- **R3**（2^-100 點的 profile build，同一個 binary，`hexl` 對 `auto`，16 對）：每個 message 的段落 `auto` ÷ `hexl` 是 MAC ×0.227（0.216–0.242；812.65 → 183.68 µs）、transform ×0.945（0.897–0.979；1,003.0 → 945.4 µs）、digit 分解 ×1.030（1.000–1.041）、移動 ×0.962（0.933–0.985）、總時間 ×0.665（0.632–0.683；2,037 → 1,351 µs）。spec 預期 MAC ×0.27–0.34、transform ×0.95–0.97、總時間 ×0.68–0.71 [E]；MAC 比預期好，因為 K = 8 層的 block 比 spec 估的係數便宜。32 次執行的計數都是 transform 644、乘加 3,496.18／message，和模型（含第 0 層 wrap 的 0.18）相同。
- **R3u**（同一個 profile build，`hexl` 對 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`，也就是 avx512 back end 的 U32 + DoubleMullo block，16 對；給 §6.3 的 U32 值用）：MAC ×0.323（0.301–0.346；791.34 → 256.38 µs）、transform ×0.970（0.901–1.001）、digit 分解 ×1.015、移動 ×0.977、總時間 ×0.709（0.660–0.739；1,931 → 1,377 µs）；P2 每一層都是 U32 block，計數和 R3 相同。
- **單位成本（spec §6.3）**：`kernels-vm` 的 `c_mac["IFMA52/K8"]` 和 `c_mac["U32/K8"]` 改用 R3、R3u 的 MAC 比值 r 推算。這個點每個金鑰係數的 MAC：參照 body 是 72 c_mac + 4 c_mono（`hexl-vm` 的值）；block 是第 0 層的 16 c_mac + 4 c_mono（用這組成本 K = 4 的值 [A]），加上兩個 K = 8 層的 56 c_mac["<path>/K8"]。所以 c_mac["<path>/K8"] = (r × 20.0732 − 16 c_mac − 4 c_mono) ÷ 56：IFMA52 0.05437 → 0.04929 µs（參照乘積的 ×0.198；gate 的 harness 是 0.218），U32 0.07831 → 0.07319 µs（×0.293；gate 的 U32 + Split52 是 0.314）。和 K = 4 的值（0.06072／0.08791）差 −18.8 %／−16.7 %，都超過 10 %，所以保留。只改這兩個值：沒有 schedule 的輸出逐字不變 [M]。S5a 的 61 個指令（183 個檔）和 S4a 的 run_all（162 個檔）只有 selftest 的輸出不同，兩組 flag 的檢查（各 78 個檔）全部相同；R4-3 的 45 個指令（135 個檔）有 16 個不同，都是含 schedule 的 `eval` 和 `schedule`，只有 `kernels-vm` 的數字變，選出的 schedule、KS gadget 和 cmake 行都不變。selftest 135 項 ok、0 個失敗。9 個設計點和 3 個 preset 的 winner 都和之前相同，`kernels-vm` 的比值低 0.4–0.7 個百分點（上面「預期的效益」已經是新的值）。
- **R6**（尖峰 RSS，`getrusage` 的 `ru_maxrss`，R4／R5 各次執行的中位數）：plan 7.1 的 preset 從 `hexl` 到 `auto` 是 102.6 → 83.9、138.0 → 122.5、237.1 → 222.2 MiB，少了 18.7／15.5／14.9 MiB；BSK 在 `auto` 存成 32-bit panel 的差是 38.81 → 19.41、32.25 → 16.12、31.08 → 15.54 MiB [Exact]。n=8192 的 preset 沒有尾層的 `buf`：S1 的升高 preset（有尾層）→ preset 是 298.0 → 237.0 MiB（`hexl`）、284.4 → 222.0 MiB（`auto`），少 61.0／62.4 MiB（spec 只算 `buf` 是 −64 MiB [Exact]）。對等設定 → preset（`hexl`）：151.2 → 102.7、193.9 → 138.0、421.2 → 237.1 MiB。
- **R7**（`THREADS=4` 的 build，n=2048 的 preset，`BENCH_THREADS=1,4`，`OMP_NUM_THREADS=4`、passive、close、cores，4 對）：同一次執行裡 T = 4 對 T = 1 的加速 `hexl` ×3.44（3.39–3.65）、`auto` ×3.68（3.60–3.72）；T = 4 的 amortized `hexl` 478.4 µs、`auto` 294.9 µs／message（`auto` ÷ `hexl` ×0.613，0.596–0.653）。每個 thread 數的密文都相同。spec 引用 R4-5 的 ×3.0–3.5 [M-prev]。

**驗證 [M]**（S4b 第 2 階段的整合和 matrix；程式 503f48d、測試 fa33b61 的匯出，matrix 用 f1abdc6 的匯出（會編譯的檔案和 fa33b61 相同），覆蓋缺口的修正是 6decd43；每個 build 和執行都經過 `heavy`，開發 VM）：
- 編譯：每個 TEST build（n=2048 VAR8 P2 序列和 `THREADS=4`、對等設定 L5、`P2_DERIVE_K0`、F3（Q = 108,986,369）、U32 邊界（203,274,241）、VAR8 P0、n=4096 對等設定 `THREADS=4`、n=8192 VAR8 P2 `THREADS=4`、VAR64、VAR128、T-i，以及 ASan + UBSan）和 profile build 都是 0 個編譯警告（CMake 只有原有的「Accumulator parameters overridden」提示）。
- `bitid.sh check --quick`（503f48d；BOOTSTRAP 和 FAILURE_PROBABILITY 不編譯 `Tests.h`，所以也是 fa33b61 的結果），對 S4a 的 golden `S4a_9165a66.txt` 和合併後的 `S45_18670d0.txt`（18670d0 記錄）都是 PASS：預設（`hexl`）12 對、1,099 行相同，0 改變、0 缺少、0 新增；`NTRU_KERNELS=auto`（12 次執行都是 ifma）和 `avx512` 每一行都相同，`2048_stacka` 也是。`2048_stacka` 在 `auto` 下 `P2 layers: 0 blocks IFMA52 TWO_Q; 1 blocks IFMA52 TWO_Q; 2 blocks IFMA52 TWO_Q`、`BSK 19.41 MiB as u32 panels (ifma; 38.81 MiB as 8-byte words)`，`avx512` 下每層 `U32 RAW`。
- matrix 的 `bitid.sh`（f1abdc6 的匯出，對 `S45_18670d0.txt`）：`--full` 預設（`hexl`）和 `NTRU_KERNELS=auto`（73 次執行都是 ifma）各 73 對、6,430 行，和 golden 每一行都相同（0 改變、0 缺少、0 新增）；同一個 build 目錄的 `--quick` 在 `NTRU_KERNELS=avx512`、`scalar` 和 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`（12 次執行都是 avx512）下各 12 對、1,099 行，每一行都相同；五份紀錄兩兩比對也都相同。
- `[kern-layer]`、`[kern-boot]`（spec §4.3 的 build，`auto`；這兩個群組本來就跑每個 back end）全部 0 失敗：n=2048 VAR8 P2 `THREADS=4`（`OMP_NUM_THREADS=4`）36 項（13 個形狀的檢查行都寫「largest actual team 4」）、對等設定 L5 35 項、`P2_DERIVE_K0` 35 項（`[kern-boot]` 用 (d)：4 個 one-hot 層在三個 back end 都走 block）、F3 36 項、U32 邊界 36 項、P0 36 項、n=4096 對等設定 `THREADS=4` 32 + 7 項（14 個形狀；E5 的 K = 8 層標「generic D」）、n=8192 VAR8 P2 `THREADS=4` 34 + 7 項（16 個形狀）、VAR64 36 項、VAR128 36 項、T-i 38 項。每個 build 的形狀在三個 back end 都走 block（F3 和 U32 邊界：IFMA52 被拒絕，U32 的 K = 8 層 TWO_Q；U32 邊界的 scalar 讓近似 A5 的 K = 8 層走 CANON、精確 E4 的走 RAW（A = 4），就是 F6 的情況）。
- `[p2k]`（T7／T7b 的 schedule 現在每一層都走 block）：`THREADS=4` 51 項、`P2_DERIVE_K0` 52 項、F3 和 U32 邊界的 `approx,p2k,p2,p4b-bounds` 各 114 項、n=4096 對等設定 `THREADS=4` 的 `p2k,threads,p2` 89 項、n=8192 `THREADS=4` 的 `p2k` 53 項、VAR64 和 VAR128 的 `approx,p2k,p2` 96 和 104 項、T-i 的 `p2k` 51 項，全部 0 失敗。
- ASan + UBSan（n=2048 VAR8 P2，`auto`）：`kern-mac,kern-layer,kern-boot` 80 項、`approx,p2k,threads` 118 項，0 失敗，sanitizer 沒有報任何錯。
- 整個 TEST（n=2048 VAR8 P2 序列）：353 項（`[kern-layer]` 29、`[kern-boot]` 7），`NTRU_KERNELS=avx512`、`scalar` 和 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`（→ avx512）都 0 失敗；matrix（f1abdc6 的匯出）在 `hexl` 和 `auto`（ifma）下也是 353 項、0 失敗。其他 build 的整個 TEST（matrix，f1abdc6 的匯出，`hexl` 和 `auto` 各一次）：對等設定 L5、`P2_DERIVE_K0`、VAR8 P0 各 353 項，`THREADS=4`（`OMP_NUM_THREADS=4`）358 項，全部 0 失敗。
- profile 的計數（`ENABLE_PROFILE`，`FIXED_SEED=7`，`hexl` 和 `auto` 各一次）：5 個 build 在 `hexl` 和 `auto` 下的計數完全相同，Verification 都 PASS。5 個 build 是：n=2048 對等設定 L5；同一設定加 `2/A5,3/A4,3/A5`；n=2048／4096／8192 升高模式加 Stack A 的 schedule `2/A4,3/A4,3/A4`／`2/A4,3/A4,3/A4,2/A4`／`2/A4,3/A4,3/A4,3/A4`。比的是每個 build 的 20 行：external product 的次數，每則訊息的 NTT、乘加、分解次數，和 ciphertext 雜湊。`auto` 下有 schedule 的 build 每一層都是 `blocks IFMA52 TWO_Q`。
- commit 1 單獨（503f48d，`Tests.h` 是 18670d0 的）：TEST build 0 個編譯警告、0 個 CMake 警告；`kern-layer,p2k` 在 `auto`（ifma）下 66 項（15 + 51，和 18670d0 相同），0 失敗。
- 突變（repository 外 fa33b61 的副本，每次改一處，n=2048 VAR8 P2 TEST build）：整合的 8 個 —— plan 把每個形狀當精確 gadget 檢查（9 項失敗）、K = 8 的精確層拿 K = 4 那一型的 step（3 項）、K = 8 的合併 panel 從 v = 2 開始（7 項）、K = 8 的 block 層不管 plan 一律用 RAW 的 digit 列（7 項）、近似的 K = 8 block 層把 source 當第 0 個運算列（4 項）、K = 8 切開的 piece 用 R = 3 的 seam 列索引（5 項）、`BlkRows8` 的 head 列和 carry 列重疊（5 項）都讓 `[kern-layer]` 失敗；`prepare_blk` 留著 S3b 的跳過（K = 4 層之後同一個 F 的 K = 8 層不重新配置）讓 `[kern-boot]` 的兩組 Stack A 金鑰失敗（區域之前的檢查丟出例外）。spec §4.2 的 kernel 突變：K = 8 第一個繞回的 source 錯一、近似的第 0 列從被覆寫的 source 讀、合併 panel 的索引錯一、K = 8 的 LAST_TAIL 只寫 3 列 tail 也都讓 `[kern-layer]` 失敗（7、7、7、5 項）；K = 8 未對齊的列用對齊的 load，讓 `[kern-mac]` 在它的未對齊列當掉（SIGSEGV；`[kern-layer]` 的列都是對齊的）。13 個突變全部抓到。審查另外找到 3 個沒抓到的突變：`p2_blocked_rule` 的形狀分支回傳 nullptr（也就是 S4a 的規則，每個 K = 8／近似層默默走參照程式）、`kernel_shape()` 不規劃 schedule 的形狀、`set_p2_schedule` 留著 schedule 之前的 plan。原本每個群組都通過，因為 `[kern-layer]`、`[kern-boot]` 只印計數。6decd43 讓這兩個群組比對每一層的分派是不是 plan 的 step：對照的 plan 由測試自己用 schedule 的形狀建立，`[kern-boot]` 先比 rebind 之前的 production plan，再比每個 back end。之後這 3 個突變分別有 15、2、2 項失敗。修正後 `kern-layer,kern-boot` 在 `auto` 和 `hexl` 下各 36 項、0 失敗；項數不變，也不多抽亂數。

## 4. 測試（`-DSELECTED_FUNC=TEST`）

| 測試 | 內容 |
| --- | --- |
| `[ntt]` | 次方表的 NTT(X^±a) 和 HEXL 算的相同（a ∈ [0, 2N] 全部）；automorphism 的 slot 置換正確，而且等於前後反轉 |
| `[decomp]` | 新的分解和原本的 `gadget_decomposition` 逐位相同；Σ g_j d_j ≡ x |
| `[p1]` | 四種雜訊的平均、變異數、值域；每個 preset 的 Q 是質數、≡ 1 mod 2048、gadget 精確、digit 值域正確 |
| `[lazy]` | Reducer 的邊界值加上每個模數 4M 個隨機值；內積 kernel 在 L = 1..11（有／沒有加項、in-place）正確；P2 的累加 kernel 在 L = 1..12 正確 |
| `[ep]` | `ep_ntt` 和原本的 external product、`autKeySwitching` 逐位元相同；折疊後展開可以還原 |
| `[extKS]` | 延後取模的 external key switch，和原本逐項取模的版本逐位元相同（兩者讀同一份 32-bit 金鑰）；R4-0：輸入的每一列只用 const 方式讀取，NTT 旗標不會被清掉 |
| `[gadget]` | R4-0：預設建構的 gadget 是空的；各 gadget 的種類（external KS 是 `APPROX_KS`，accumulator 和 automorphism 是 `EXACT`）；`fold_key`、`gadget_decompose_raw` 拒絕 `APPROX_KS`，`gadget_decomposition`、`fold_key` 拒絕 `APPROX_ACC`；R4-3 起 `gadget_decompose_raw_check` 接受 `init_gadget_widths` 建的 `APPROX_ACC` gadget、拒絕改標成 `APPROX_ACC` 而 drop 是 0 的 `gadget_Q` 副本，`APPROX_ACC` 從第 1 位開始分解（j0 ≠ 0）時丟例外；錯誤訊息寫出 gadget；寬度不夠時的錯誤訊息指出 `-DAUT_WIDTHS`／`-DACC_WIDTHS` |
| `[boot]` | 同一組金鑰和輸入下，每個 sign step、每個 CMux 層之後，全部 n 個 accumulator 都和原本實作逐位元相同；最後的密文相同；解密正確 |
| `[p2]` 單層 | 每個 2-bit 層、每個 digit 值：每個輸出（含繞回的）的 phase 等於被選中候選的 phase 加上雜訊；每層雜訊 σ 對模型（4 或 6 個單位）的比值在 0.85–1.05 之間 |
| `[p2]` 邊界 | 每個同餘類只有 4 個 source（n=1024、4096 是 8 個）時的 scatter；奇數最後一層的 1-bit CMux（移位 2^(ℓ_pos−1)，繞回走 ksk_aut） |
| `[p2]` 端到端 | P2 bootstrap 的解密和 1-bit 版本相同，也等於 NAND |
| `[lut]` test vector | p = 2、4、8、16：對全部 2N 個指數，(tv·X^e)₀ + offset 在每個訊息的格子裡等於表值，而且處處是 Q/(2p) 的倍數（捨入 ≤ 1）；p 不是 2 的冪時拒絕 |
| `[lut]` p=2 | 二元金鑰上的 NOT 與常數表，全部 n 個輸出正確 |
| `[lut]` p=4 端到端 | f_Q = 1 + 8f′ 的金鑰：P0 路徑全部正確；相鄰 slot 的分散（相鄰兩格的誤差相減）÷ √(E − D) 在 0.8–1.15 之間，E 是 p 版模型，D = n·N·l_q·σ²/4 是 q 上 external KS 的 digit 平均（−1/2）在模型裡的份量（KS 在升高的 Q′ 時是 0）；這把金鑰的 slot 圖樣的變異數 < 10·D/E + 0.1 σ²，平均的絕對值 < max(1, 5·√(D/3E)) 個模型 σ（一把金鑰、一次 bootstrap；這些數、上限、去掉平均之後的分散和 RMS 都印出）。原因：digit 平均乘上固定的 KSK 雜訊，讓每把金鑰在 slot 之間有一條固定、緩慢變化的偏移；它的 slot 平均就是金鑰的固定偏移（R4-1），其餘的部分每把金鑰差很多（`ACC_Q=203274241`、widths 7,7,7,7 的 40 把：平均 0.25 σ、最大 0.58 σ），會把去掉平均之後的分散推到 1.19（R4 最後一步的 TEST 矩陣，0 個錯誤輸出）；模型把 digit 平均算成變異數，對多把金鑰平均仍然對。相鄰分散 [M]：7 種設定（n=2048 的 base 4 和 `KS_BQ=2`、對等設定、two-key，n=1024）共 58 把金鑰，0.95–1.05。以前的做法：R4-5 審查前檢查 RMS ÷ 模型（偏移大的金鑰到 1.17、1.18 而失敗）；R4-5 審查後改成去掉平均的分散在 0.8–1.15、平均小於 1 σ（n=2048 VAR8 P2、`ACC_WIDTHS=5,5,5,5,5` 的 260 把金鑰：分散 0.92–1.11，平均 −0.60～+0.41 σ [M]）。原始路徑逐位元相同；P2 路徑正確；把輸出再 bootstrap 一次也全部正確；產生金鑰之後再改 p 會被拒絕 |
| `[twokey]` | F 的權重約 n/2、f_s 權重 h 且通過 rejection 規則；key switch 雜訊 RMS ÷ 模型（V5 之後模型的變異數是 σ_e² + 1/12）在門檻 0.95–1.05 之內（V5 之前量到 0.98–1.02）；NAF digit 正確；NAND 在 P0、原始路徑（逐位元相同）、P2 路徑都正確；σ_e < 1 會被拒絕 |
| `[twokey]` LUT | two-key 下 p = 4 的非對稱查表：繞回的起點依 f_s 決定，P0、P2 路徑全部正確 |
| `[p4b]` | R4-4，每個 TEST build：η ≤ 32 和 UNIFORM 的取樣和 29ddfcf 逐位元相同（產生器的狀態也相同）；η = 33–1024 的變異數、平均、值域和每個係數用的 word 數；η = 0、1025、TERNARY 被拒絕；VAR16–VAR128 的 Q 和 gadget；`gen_sk_key()` 的 2p² 規則（拒絕和接受等號）、`set_acc_noise()` 的拒絕；VAR16 以上的 build：`NativeScheme` 拒絕、run_all 的二元 scheme 用 CBD<16>（`fit_test_noise`）（第 3 節 R4-4） |
| `[p4c]` | R4-4，每個 TEST build，不產生金鑰：`sparse_key_delta_bits` 對 10 個精確值（≤ 10^-9·max(1, δ)）和 75 組暴力列舉（≤ 10^-12）；σ_min = max(1, q/2^b)；`choose_two_key_sigma` 的四種情況；κ = 2 時 σ(1)² − σ(2)² = E_out/(n·W)（相對 10^-6），NAND 不受 κ 影響 |
| `[lut34]` | R4-4，每個 TEST build：p = 8、16 端到端，two keys、key switch 在 2^28 的表中質數（預設 gadget）、σ_e = 1：P0 路徑 RMS ÷ 修正版模型在 0.85–1.15，錯誤輸出用輸出解密的事件判斷（模型的 n·p_dec < 2^-10 時必須是 0，否則在 Poisson 99.9% 區間）；原始路徑逐位元相同；鏈上第二次 bootstrap（模型允許時）；P2 路徑；FAILURE_PROBABILITY 用的兩個機率對參考值 |
| `[lutsched]` | R4-4 第二部分，每個 TEST build，排在每個原有群組之後：p = 8、16 在這個 ℓ_pos 的 Phase B 排法下端到端（n=2048 是 `2/A5,3/A4,3/A4`、`2/E5,3/A6,3/A6`；4096、8192 見第 3 節 R4-4 第二部分），two keys、key switch 在 2^28 的表中質數、σ_e = 1：S scheme 的 schedule 和在測試裡切開的排法字串逐層相同（k、K、標記、gadget 的種類和列數），每個金鑰係數的 EncV 和列數等於表裡的常數；A blind rotation 的 rms ÷ √bracket 在 0.8–1.15、輸出 rms ÷ √E_p2 在 0.85–1.15、錯誤輸出用 `[lut34]` 的規則；B 鏈上的第二次 bootstrap（模型的下一次 n·p_fail < 2^-10 時）0 錯。其他位元數和 `P2_DERIVE_K0` 的 build 只印略過的行 |
| `[ksraise]` | R4-1，每個 TEST build 都跑（和 `KS_QBITS` 無關）：Q′ = 2^28 的表中質數、它的預設 gadget (512, 2, 10)、p = 4、σ_e = 8。(1) `set_ks_modulus` 在一把金鑰、2^28+1（合成數）、268,435,399（質數但 ≢ 1 mod 2n）、786,433（< q）、2,147,352,577（> 2^30）、`gen_sk_key()` 之後都會被拒絕並寫出原因，升高之後的 `set_two_key(false)` 也會被拒絕；(2) l′ = 2、drop′ = 10，每個 KSK word < Q′；(3) Q′ 上的分解（隨機值與 0、Q′−1、Q′/2、Q′/2+1）：digit 在 [−B′/2, B′/2)，重組誤差 ≤ 2^(drop′−1)；(4) `init_gadget(16, 16760833, 16)` 可以建立（沒有「丟失進位」的檢查），[2^24 − 2^15, Q′−1] 的 16,385 個輸入、以及最高位繞回的 16,385 個輸入，重組誤差都 ≤ 2^15（窮舉）；(5) Q′ 上延後取模的 key switch 和逐項取模的版本、加上同樣的 Q′ → q，逐位元相同；(6) 2 × n 個隨機 accumulator 經過 `finalize_ntt()`，誤差 RMS ÷ √(E_ms + E_ks) 在 0.95–1.05；(7) p = 4 查表走 P0 路徑全部正確，RMS ÷ 修正版模型在 0.8–1.15；(8) 原始路徑逐位元相同；(9) P2 路徑全部正確；(10) p = 2 的金鑰做 NAND 全部正確；(11) 只在 `KS_QBITS` build：這個 build 的 Q′ 是質數、≡ 1 mod 2^14、b 位，Q′ 上的 gadget l′ ≤ 4（其他 build 印一行略過） |
| `[threads]` | R4-5，每個 TEST build 都跑（第 3 節 R4-5）：T1 layer 的規劃器（23,256 個 plan 的不變量，含有空 owner 的 2n/A 和 4096 個 owner，以及拒絕不合法的輸入）；T2／T3 第一層、每個 2-bit 層和每類 source 最少的那一層，切成 piece（模擬 P = 1、3、7、64、n/A 個 owner，正向和反向，K_0 存的和推出的）之後和 7010691 的 layer 逐位元相同（R4-2：7010691 的 layer 不適用這個 build 的 Q 時，例如推出 K_0 而 Q ≥ 2^26，改和逐項計算的模型比，check 那一行寫出用的是哪一個）；T4 sign step、CMux 層、奇數 1-bit 層依列範圍切開後逐位元相同；T5 `finalize_ntt` 和 `keySwitching` 在 1、2、3、4、7 個 owner 下，於 q 和升高的 Q′，和 7010691 的版本以及逐項取模的 key switch 相同；T2、T4、T5 的每個情況先在新的 context、再在工作列都填上舊值的同一個 context 上各跑一次。第二部分：OpenMP build 的 T2、T4、T5 另外用真的 team 重跑（T = 2、3、4，dynamic 和 static，預設的 owner 數和指定的 7 個 owner，以及 T = 4 配 n/A 或 64 個 owner 反向），check 那一行寫出實際 team 的最大值；T6（OpenMP build）整個 bootstrap 在 T = 1、T = 4 dynamic、T = 4 static 的密文雜湊相同，T = 1 的輸出解密正確：NAND 的 P0、P2 路徑，以及 p = 4 查表、two keys、key switch 在 Q′（2^28 的表中質數）的 P0、P2 路徑；T8 `set_threads(4)`、`(0)`、`(5000)` 在序列和 profile build 都是 1，OpenMP build 是 4、1、1024；`ep_ntt` 拿到 15 位的 gadget 時把執行緒 0 的 digit 列配置到夠用、結果等於直接分解的，digit 列放不下 gadget 的工作區被拒絕；OpenMP build 在 2 個執行緒的外層平行區域裡（巢狀區域實際只有 1 個執行緒，要求的是 4 個）跑 2-bit 層和 sign step，仍和參照實作逐位元相同；T9 在每個 piece 都丟例外的 hook：區域結束後重新丟出 thread id 最小的那個（static 排程時是 thread 0），沒有 terminate，之後同一個 context 照常算出相同的結果（序列 build 用模擬的 7 個 owner，OpenMP build 另外用 T = 4 dynamic、static 和 T = 3 static 配 7 個 owner 反向） |
| `[kern-ntt]` | R4-2，每個 TEST build 都跑，測硬體能跑的每個 engine（和 `NTRU_KERNELS`、`HEXL_DISABLE_*` 無關；第 3 節 R4-2）：IFMA52 和 U32 engine 在 Q = 925,697、5,308,417、11,778,049、25,417,729、108,986,369、203,274,241、這個 build 的 Q，以及 536,881,153（2^29，只有 IFMA52；U32 必須拒絕）。每個 Q：全部 2N 個基底向量 ×｛1, Q−1｝、全部 Q−1、交錯、150 個隨機和 150 個小的有號 digit，forward CANON 和 inverse 等於 HEXL `ComputeForward`／`ComputeInverse(., ., 1, 1)`，TWO_Q／RAW ≡ HEXL mod Q 且 < 2Q／21Q，in place 和 out of place、對齊和沒對齊的列都相同。另寫一個 engine 的模型（照設計寫，有自己的 reduction 規劃器），它的 RAW forward 和 inverse 和 engine 逐位元相同，每個 stage 看到的最大值都在規劃器的上限以內，兩邊的 reduction 規劃也相同。上限在邊界上的判斷（21Q < 2^32 在 204,522,252／204,522,253，19Q < 2^32、21Q < 2^52 同樣）、IFMA52 拒絕 19Q < 2^52 ≤ 21Q 的質數、N = 512 被拒絕、拒絕的訊息寫出 21Q < 2^β、U32 的 inverse 在 Q > 2^30 無法規劃、硬體不能跑的 engine（模擬沒有 IFMA、沒有 AVX-512 的 CPU）在建構時就丟 `kern::Unavailable`；dispatcher：`auto` 的選擇、`HEXL_DISABLE_*`、指定不能用的 back end 丟 `kern::Unavailable` 並寫出原因、上限不成立時改用 HEXL 並寫出不等式；scheme：`gen_sk_key()` 之後 `set_kernels()` 被拒絕，每個可用的 back end 的 `decompose_ntt_to` 給出和 `hexl` 相同的 digit 列 |
| `[kern-red]` | R4-2：Split52、DoubleMullo 和 scalar 的取模，在每個 preset 的 Q、108,986,369、203,274,241 和這個 build 的 Q：邊界值（0、Q−1、Q、2^51 ± 1、2^52 ± 1、2^62 − 1）、kQ ± 2（k 從 1 到 ⌊(2^62−1)/Q⌋ 的頭尾各 4,096 個、2 的冪次和相鄰的值、10 萬個隨機的 k）和 4M 個 < 2^62 的隨機值都等於 x mod Q（Split52 另外到 2^63），也測 in place 和不是 8 的倍數的長度；以及三種取模對 Q 的限制在邊界上的判斷 |
| `[kern-mac]` | R4-2 b 部分，每個 TEST build，測硬體能跑的每一組乘加 block（scalar、avx512 的 U32、ifma 的 IFMA52 和 U32；和 `NTRU_KERNELS` 無關；第 3 節 R4-2 b 部分）：在 Q = 925,697、5,308,417、11,778,049、25,417,729、108,986,369、203,274,241 和這個 build 的 Q，scatter 和 split 的整個類別（M = 16：FIRST + MIDDLE、MIDDLE、LAST；M = 4：FIRST + LAST）和切成 piece 的類別（MIDDLE 把 carry 寫進 tail、FIRST + LAST_TAIL、LAST_TAIL，加上 seam 的 fix-up），K_0 存的和推出的，D = 1..9，每個 D 在 A = 1、2、4、21 中每個被接受的上限另跑一次全部最大值的列（審查後；以前只有 D = 4、5），對齊和不對齊的列與 panel；single 的 S = 1..4、三種額外項、四種輸出的重疊方式，每個 S、D、A 和額外項也用最大值的列（審查後；以前只有 S = 4）：每個輸出等於逐項計算的參照，head、tail、carry ≡ 參照的部分和 mod Q 且在上限以下；函式表的每個表項、`KeyPanel::pack`、每個上限在邊界上和外一步。R4-3 b 部分：K = 8（S = 8）和近似 gadget 的 entry（每個 mode、D = 2..8 和 generic、全部 Q − 1 的列、近似的每一列在上限 A、邊界上的拒絕），共 44 項；測試列之間放 canary（多讀或多寫一個 slot vector 會失敗），每次呼叫 block 之前 flush stdout |
| `[kern-layer]` | R4-2 b 部分的整合（T4），每個 TEST build，測硬體能跑的每個 back end（scalar、avx512、ifma；和 `NTRU_KERNELS`、`HEXL_DISABLE_*` 無關；第 3 節 R4-2 b 部分）：每個 back end 一個 ring（它的 MAC plan 和 NTT engine），同樣的 accumulator 和金鑰，和參照的 body 比 memcmp：`plan_mac` 在每個 Q 範圍和邊界的選擇，以及 seam 的上限（只有它不成立的三個情況，審查後）；scheme 的金鑰的每個 2-bit 層、每個 digit，加上 source 最少的類別（M = 4 或 8）；隨機金鑰（K_0 存的和推出的）切成 piece（P = 1、3、7、64、n/A，正反順序，新的和 stale 的工作區，OpenMP 再加 T = 2、3、4）；奇數的 1-bit 層（列範圍）；P0 路徑兩個金鑰係數的 sign step 和每個 CMux 層（每層之後的 hash）；`ep_ntt` 同時給加數和額外乘積時在每個 back end 都是兩項都加（審查後）。R4-3 b 部分：Stack A 的層形狀（`[p2k]` 的 schedule (a)、(b) 和 T3／T4 的形狀：K = 8、近似 gadget、位數較多的精確 K = 4）在每個 back end 用每個形狀自己的 step，整個類別和 piece 都和參照 body 相同、參照 body 和 `lm::layer_k` 相同，step 的 K／精確度／D 是這一層的；每個形狀的 plan 的選擇（F3、U32 邊界的精確度、null 的 entry、generic） |
| `[kern-boot]` | R4-2 b 部分的整合（T5）：P0 NAND 和 P2 NAND（同一組金鑰）、p = 4 的 LUT（P2）、two-key 的 P2 NAND，各產生一次金鑰（`set_keep_poly_keys(true)`），同樣的密文在 `hexl` 和每個有 block 的 back end 下（`rebind_kernels_for_test`）bootstrap，輸出密文的 hash 相同；審查後再產生一次金鑰（硬體最寬的 back end，沒有 `keep_poly_keys`）：每一層打包之後釋放 `Poly` 金鑰、只剩 panel，參照的 body 和換回 `hexl` 都拒絕，P2 的 bootstrap 仍解密為 NAND，和同一組金鑰的 P0 路徑相同。R4-3 起釋放是每層各自決定（`p2_blocked_rule`）：這一項對照 S3b 依層型的預期（今天的排法：那一型走 block 才有 panel、才釋放），`p2_blocked_rule` 必須每層都同意，而且結果要和 S3b「兩型都走 block 才全部釋放」的規則相同。R4-3 b 部分：每個 Stack A schedule 一組金鑰（build 自己的、`[p2k]` 的 (a)、(b)；`P2_DERIVE_K0` 是 (d)；`KS_QBITS` build 用 two keys 和升高的 key switch），NAND 在每個 back end 的輸出相同 |
| `[p4b-bounds]` | R4-2 第二部分，每個 TEST build：參照路徑（`helper.h` 的內積、P2 的層）在 Q = 106,524,673、203,274,241、403,150,849、872,132,609 的上限。每個上限在邊界上和邊界外一步用 128-bit 整數另外算，和 `Bounds.h`、plan、拒絕訊息相同（另有第一層 2^30、sign step 1,518,500,250、F12(d) 的 Q = 140,086,388）；`inner_product_lazy` 在一次取模和分段的兩側（到 4T + 8 個乘積）等於逐項 `mul_mod_u64`，`out` 和 `a[0]`、`a[L−1]`、`a[L/2]`、`add` 重疊時也是；scheme 的 P0 sign step 在 872,132,609、1,416,849,409 和 (Q−1)(2Q−1) < 2^62 的最大質數的 ring 上（一次取模和分段）和逐項計算的模型逐位元相同，再大一個質數時被拒絕；scheme 的 layer 程式在每個 Q 的 ring 上（L 在原位取模、取模後的推導、拒絕的邊界兩側，存的和推出的 K_0，owner 1、7 反向、n/A，新的和填了舊值的 context，HEXL 和每個能跑的 engine）和逐項計算的模型逐位元相同，留下的每一列 < 2^62，該拒絕的 L 被拒絕；到 2^30.4 的 `LazyReducer`、`mul_u32`、modulus switch 和 HEXL 的 NTT（第 3 節 R4-2 第二部分） |
| `[seed]` | R4-0：只在 `FIXED_SEED` build 執行（其他 build 列為略過）：同一個 process 裡兩次產生的金鑰（f、f_Q、BSK、KSK）不同 |
| `[approx]` | R4-3（第 3 節 R4-3），每個 TEST build，排在 `[seed]` 之後：T1 近似 gadget 的分解（A3–A6 在這個 build 的 Q、108,986,369、203,274,241 和 `ACC_DROP_BITS` 形式的預設 gadget；4M 個隨機值、邊界值和每一個平手的值：digit 範圍、精確表示、|ε| ≤ 2^(W−1)、平手捨入到偶數、ε 的平均和二階動差；建構和分解的每一種拒絕）；T2 近似 gadget 的 `ep_ntt` 在 `hexl` 和每個有 block 的 back end 下等於係數域的參照 |
| `[p2k]` | R4-3：P2 schedule（schedule 由 `test_schedules(ℓ_pos)` 依這個 build 的位元數給）。T3 單層（第一層、K ∈ {4, 8} 的中間層、尾層，E 和 A，每個 digit：雜訊 σ ÷ 模型 ∈ [0.85, 1.05]；K = 8 的原位取模在 403,150,849 和 872,132,609 的 ring 上和 `lm::layer_k` 逐位元相同）；T4 M = K 的小類別；T5 無雜訊的金鑰：輸出的誤差逐係數正好是 −f_Q·ε_sel，變異數 ÷ ‖f_Q‖²γ²(W) ∈ [0.97, 1.03]；T6 今天的排法經過新的程式（`layer_ring`、`p2_layer`），每一層、每個 digit 和 `_ref` 逐位元相同，bootstrap 的雜湊相同，模型和今天的 E_p2 相同（逐層重算 1e-12 以內）；T7 端到端（NAND、p = 4 的 LUT 加串接、two-key；0 錯，blind rotation 的 rms ÷ √blind_p2 ∈ [0.8, 1.15]，輸出的 rms 只印出）；T7b 每層在 `hexl` 和每個 block back end 下 memcmp；T8 C++ `budget()` 對 Python 的 30 組常數（1e-9）；T9 parser、呼叫順序、`P2_DERIVE_K0`、`make_p2_layer`、`fold_key` 和錯的 K 的拒絕（訊息都檢查）；T11 piece（P = 1、3、7、64、n/A，正反順序，stale 的列）和真的 team，以及新位移的精確 K = 4 層走 S3b 的 block（第 3 節 R4-3） |

`NTRU_TESTS=<tag>[,<tag>...]`（環境變數，不分大小寫）只跑列出的群組，最後印出略過的群組；名稱寫錯時列出可用的群組並 exit 2。選到的群組在這個 build 全部會被略過時（例如沒有 `FIXED_SEED` 的 build 只選 `seed`），印出原因並 exit 2；一個檢查都沒有執行時也是 exit 2，不當成通過。

**R4 最後一步的驗證矩陣（FINAL）**【實測】：
- TEST：30 個 build（n=2048／4096／8192；論文參數、VAR8–VAR128、對等設定、K_0 推導、two-key、`THREADS=4`、ASan + UBSan）在各 back end 下共 144 個 run。每個群組的檢查數和 S4b2、S5b、S45 各自的驗證相同（和 S5b、S45 的差別只有 S4b2 之後加的 `[kern-layer]`、`[kern-boot]` 檢查）；沒有 sanitizer 報告。沒通過的兩個都是測試本身的問題，已修正並在修正後的測試上重跑：
  - T7 的 p=4 LUT（論文參數的 P0 build）：這個設定下模型本來就預期每次約有一個錯誤輸出，而第二次 bootstrap 的參考值用的是「預期」的第一段輸出，錯的格子把比值推到 1.187。現在只算第一段解密正確的格子。
  - `[lut]` p=4（`ACC_Q=203274241`、widths 7,7,7,7）：去掉平均之後的分散 1.190，0 個錯誤輸出；原因和現在的檢查見上表 `[lut]` 那一列。
  - 另外 3 個 run 在設計上沒有檢查可跑，結束碼 2：`P2_DERIVE_K0` build 只接受精確的 2-bit schedule；ℓ_pos = 8 的 two-key build 沒有 9 bits 的 Phase B 排法。
- bitid：golden 重錄一次（和 V5 事先列出的差異完全一致），之後 `--full` 在 `auto`、`avx512`、`scalar`、`THREADS=4`，`--quick` 在 `noifma`、`-DKERNELS=AUTO` 下全部逐位元相同；每個 build 0 個編譯警告。
- profile 計數：34 個 BOOTSTRAP 設定（第 1 節計時用的設定和 2^-100 點）在 `hexl` 和 `auto` 下逐字相同。每個 message 的 transform 數和 Python 模型 34／34 相同；乘加數 29／34 相同，另外 5 個（有 1-bit 尾層、沒有 schedule 的設定）多的是尾層的 automorphism key switch（profile 的「(all)」那行算它，Python 的慣例不算），扣掉之後也相同。
- Python：`selftest` 155 項全部通過；M2 → FINAL 的預設輸出只有 V5 和 D04 預期的差異。
- 25 條 gate：見第 3 節 R4-1、R4-3、R4-4 的「最後一步」表。

**R4 結束時（FINAL）的檢查數**：n=2048 VAR8 P2 序列 build 共 358 項（`AD`、`B`、`C` 三段加上 `[lutsched]`：121 + 123 + 109 + 5），`hexl`、`auto`、`avx512`、`scalar`、`noifma` 五個 back end 都一樣；`THREADS=4` 的 build 363 項（`[threads]` 多 5 項）【實測，R4 最後一步的 TEST 矩陣 F01、F02，全部通過】。合併後（18670d0）是 337／342 項，之後 R4-3 b 部分加 16 項（`[kern-layer]` 14、`[kern-boot]` 2）、R4-4 第二部分的 `[lutsched]` 加 5 項。最後一步改過的兩項檢查（T7 第二段 LUT 的範圍、`[lut]` p=4 的 P0 檢查）只換內容，數目不變。下面三段是各步當時記下的數目，照時間順序保留。

R4-0 新增的檢查會改變 TEST 最後一行的數目（n=2048 VAR8 P2 從 62 個變成 73 個），也多一行略過的群組（沒有 `FIXED_SEED` 時是 `[seed]`）；原有的每一行檢查都不變。R4-1 的 `[ksraise]` 再加 12 項（`KS_QBITS` build 是 13 項），n=2048 VAR8 P2 變成 85 個。R4-5 的 `[threads]` 再加 9 + 2·（T2／T3 比對的層數）項：n=1024／2048／4096／8192 在預設 ℓ_pos 下是 17／19／21／21 項，n=2048 VAR8 P2 變成 104 個。第二部分在每個 build 再加 T8、T9 各一項（序列 build：`[threads]` 是 19／21／23／23 項，n=2048 VAR8 P2 共 106 個）；OpenMP build（`THREADS` ≥ 2，不含 profile build）另外加 T6 四項和 T8 的巢狀區域一項（`[threads]` 是 24／26／28／28 項，n=2048 VAR8 P2 共 111 個），序列 build 印一行 T6 略過。審查後的修正在每個 build 的 T8 再加一項（工作區配合任何 gadget）：序列 build 的 `[threads]` 是 20／22／24／24 項、OpenMP build 是 25／27／29／29 項，n=2048 VAR8 P2 共 107／112 個。`KS_QBITS` build 裡，原有測試的金鑰仍在 q 做 key switch，用的是該參數組在 q 的論文 gadget（`include/Param.h` 的 `paper_ks_bq`／`paper_ks_dropq`），因為這種 build 的 `amortized_bq`／`amortized_dropq` 是 Q′ 上的 gadget。R4-2 的 `[kern-ntt]` 在每個 build 加 18 項（這個 build 的 Q 不在列出的 Q 裡時多一項；CPU 沒有 IFMA 或沒有 AVX-512 時，那個 engine 的項目略過）、`[kern-red]` 加 7 項（同樣，這個 build 的 Q 不在列出的 Q 裡時多一項）：n=2048 VAR8 P2 序列 build 共 132 個，`THREADS=4` 的 build 137 個。兩個群組排在 `[threads]` 之後，不抽亂數（只用測試自己的產生器），所以其他群組的金鑰不變；TEST 開頭多一行 `kernels:`。R4-2 第二部分的 `[p4b-bounds]` 在每個 build 加 15 項（它的 Q 是固定的四個，和 build 無關），排在 `[kern-red]` 之後，同樣不抽亂數：n=2048 VAR8 P2 序列 build 共 147 個，`THREADS=4` 的 build 152 個。審查後的修正在 `[p4b-bounds]` 再加 P0 sign step 的 3 項（共 18 項）：n=2048 VAR8 P2 序列 build 共 150 個，`THREADS=4` 的 build 155 個。R4-2 b 部分的 `[kern-mac]` 在每個 build 加 27 項（3 項加上 6 個 Q × 4 組 block；這個 build 的 Q 不在列出的 Q 裡時每組多一項；CPU 沒有 IFMA 時少 ifma 的兩組，沒有 AVX-512 時只有 scalar），排在 `[kern-red]` 之後，不抽亂數：n=2048 VAR8 P2 序列 build 共 177 個，`THREADS=4` 的 build 182 個。b 部分的整合加 `[kern-layer]`（每個 build 14 項：plan 的檢查 1 項、scheme 金鑰的層 1 項、每一層（build 的 2-bit 層加上 source 最少的那一層）的隨機金鑰 K_0 存的和推出的各 1 項、奇數的 1-bit 層 1 項、P0 路徑 1 項；n=2048 的 build 是 5 層，14 項；n=4096 對等設定是 6 層（第 0..4 層加上 M = 8 的第 5 層），16 項）和 `[kern-boot]`（4 項），排在 `[kern-mac]` 之後；它們產生金鑰，會抽亂數，但之後的 `[p4b-bounds]`、`[seed]` 不受影響（前者只用自己的產生器，後者比較兩次產生的金鑰）：n=2048 VAR8 P2 序列 build 共 195 個，`THREADS=4` 的 build 200 個。R4-3 的 `[approx]`、`[p2k]` 排在 `[seed]` 之後（不改變原有群組抽的金鑰）：第 1 階段的 T1、T2、T6、T9 在 n=2048 VAR8 P2 是 54 項（`P2_DERIVE_K0` build 55 項），整個 TEST 253 項 [M]；其中 `[kern-boot]` 兩個設了 `steps.p2_keys` 的情況，在沒有尾層的 n = 2048、4096 不再產生 `ksk_aut`（spec 3.I 的規則），FIXED_SEED 的 TEST build 在它們之後抽的 accumulator 雜訊因此錯開，測試照樣通過（BOOTSTRAP 和 FAILURE_PROBABILITY 不受影響）。R4-2 b 部分審查修正後（b5047b3），n=2048 VAR8 P2 序列 build 是 197 個、`THREADS=4` 的 build 202 個 [M]（上面的 195／200 是修正之前的數）；R4-3 再加 `[gadget]` 2 項、`[approx]` 45 項、`[p2k]` 51 項（`P2_DERIVE_K0` build 52 項）：n=2048 VAR8 P2 序列 build 共 295 個、`THREADS=4` 的 build 300 個，對等設定和 P0 也是 295 個，`P2_DERIVE_K0` 296 個 [M]。

R4-2 b 部分審查後的修正在 `[kern-layer]`、`[kern-boot]` 各再加一項（15、5 項）：n=2048 VAR8 P2 序列 build 共 197 個，`THREADS=4` 的 build 202 個。R4-4 的 `[p4b]`、`[p4c]`、`[lut34]` 排在 `[seed]` 之後（第 3 節 R4-4），n=2048 VAR8 P2 加 25 項（12、5、8），VAR16 以上的 n=2048 P2 build 加 29 項（15、5、9）；R4-4 接到 R4-2 b 部分之後，n=2048 VAR8 P2 序列 build 共 222 個，`THREADS=4` 的 build 227 個 [M]。R4-3（a 部分，加上 K = 8 的 block：`[kern-mac]` 從 27 項變成 44 項）和 R4-4 合併之後（18670d0），n=2048 VAR8 P2 序列 build 共 337 個（197 + 17 + 25 + 98）、`THREADS=4` 的 build 342 個 [M]。

R4-3 b 部分的整合在 `[kern-layer]` 加 14 項（29 項：Stack A 的層形狀和每個形狀的 plan）、`[kern-boot]` 加 2 項（7 項：Stack A 的金鑰）：n=2048 VAR8 P2 序列 build 從合併後（18670d0）的 337 個變成 353 個、`THREADS=4` 的 build 從 342 個變成 358 個 [M]。`[kern-boot]` 新的金鑰會抽亂數（產生器依第一次使用的順序建立、之後共用），所以 FIXED_SEED 的 TEST build 裡排在它之後的群組抽到的金鑰和雜訊和以前不同（`[p4b-bounds]` 只用自己的產生器，不受影響；`[seed]` 比較兩次產生的金鑰；`[p4b]` 起的群組的檢查不依賴是哪一組金鑰），測試照樣通過；BOOTSTRAP 和 FAILURE_PROBABILITY 不受影響。

第二輪最後在 16 組設定上跑過全部測試：
- n=1024／2048／4096／8192 的論文參數；
- n=2048 的 VAR4、VAR8；n=4096、8192 的 VAR8；
- n=2048 VAR8 加上：短 KS、K_0 推導、5 位 gadget、h=35、h=35 加 ℓ_pos=8；
- n=4096 VAR8 加 K_0 推導；n=8192 VAR8 加 h=23；
- 合併最後一批修正之後，再跑一次 n=2048 論文參數。

每組 61 到 63 項檢查（P2 的層數隨 n 不同，單層測試的項數也不同），全部通過。

## 5. 量測結果（開發機）

環境：
- 硬體：Intel Xeon（Sapphire Rapids 等級，2.1 GHz，有 AVX512-IFMA）、4 vCPU 的雲端 VM
- 軟體：GCC 13.3、HEXL 1.2.5（從原始碼編譯，含 AVX512）
- 執行方式：單執行緒、out-of-source build

這台機器上，原始程式比論文的 c8a.xlarge 慢約 2.5–3 倍，而且雲端 VM 的時間每次會抖動幾個百分比。所以只看同一台機器上的倍數；「→ x ms」是把倍數套到論文的 3.41／3.01／2.68 ms 換算出來的【估算】。

第一輪的表（P0–P2）沿用第一輪的量測；第二輪的表另外量，只和同一輪的參照設定比。

### 時間（這台機器；每組 3 次，n=2048 再加 3 次和原始程式交錯執行的量測，取中位數；括號內為最小–最大）

| 設定 | n=2048 | n=4096 | n=8192 |
| --- | --- | --- | --- |
| 原始程式 | 8.73 ms (8.12–9.75) | 7.33 ms (6.99–7.62) | 6.52 ms (6.26–6.53) |
| P0-A+B（論文參數） | 4.72 ms (4.55–4.98) | 4.59 ms (4.55–4.89) | 3.78 ms (3.71–3.99) |
| P1 VAR4 | 4.29 ms (4.25–4.70) | 3.90 ms (3.77–4.05) | 3.38 ms (3.26–3.56) |
| P1 VAR8 | 4.64 ms (4.03–5.06) | 3.37 ms (3.26–3.88) | 3.18 ms (3.16–3.39) |
| P2 + VAR8 | 2.78 ms (2.55–3.10) | 2.32 ms (2.29–2.36) | 2.10 ms (2.08–2.23) |

### 對原始程式的加速（中位數相除）與換算到論文機器的時間【估算】

| 設定 | n=2048 | n=4096 | n=8192 |
| --- | --- | --- | --- |
| P0-A+B（論文參數） | 1.85×（→ 1.84 ms，低於 GP25；文件估 2.84） | 1.60×（→ 1.89 ms，低於 GP25；文件估 2.51） | 1.73×（→ 1.55 ms，低於 GP25；文件估 2.23） |
| P1 VAR4 | 2.04×（→ 1.67 ms，低於 GP25；文件估 2.27） | 1.88×（→ 1.60 ms，低於 GP25；文件估 2.01） | 1.93×（→ 1.39 ms，低於 GP25；文件估 1.79） |
| P1 VAR8 | 1.88×（→ 1.81 ms，低於 GP25；文件估 2.27） | 2.17×（→ 1.38 ms，低於 GP25；文件估 2.01） | 2.05×（→ 1.31 ms，低於 GP25；文件估 1.79） |
| P2 + VAR8 | 3.14×（→ 1.09 ms，低於 GP25；文件估 1.14） | 3.16×（→ 0.95 ms，低於 GP25；文件估 1.00） | 3.11×（→ 0.86 ms，低於 GP25；文件估 0.97） |

註（R4 最後一步補上）：第一輪的這些是 NAND 的時間，p_fail 和 2-bit LUT 都和 GP25 不同，工作區也還沒有對齊；所以表裡的「低於 GP25」不是對等的比較。對等的比較見 COMPARISON.md。量到的數字照原樣保留。

所有計時執行的解密驗證：全部 PASS。

### 每個 message 的計數（ENABLE_PROFILE）

| 設定 | n | 主迴圈 transform | accumulator ring 全部 transform | 長度 N 逐點乘加 | 每個 external product 的時間 |
| --- | --- | --- | --- | --- | --- |
| 原始演算法（LEGACY_BOOTSTRAP） | 2048 | 2,207.9 | 2,276.7 | 1,859.9 | 23.92 µs |
| P0-A+B（論文參數） | 2048 | 1,839.8 | 1,860.7 | 1,951.7 | 12.51 µs |
| P1 VAR4 | 2048 | 1,472.0 | 1,484.4 | 1,575.4 | 12.38 µs |
| P1 VAR8 | 2048 | 1,471.9 | 1,484.3 | 1,575.3 | 12.62 µs |
| P2 + VAR8 | 2048 | 736.0 | 737.0 | 3,128.2 | 14.53 µs |
| 原始演算法（LEGACY_BOOTSTRAP） | 4096 | 1,920.0 | 1,976.0 | 1,620.0 | 22.71 µs |
| P0-A+B（論文參數） | 4096 | 1,600.0 | 1,620.9 | 1,683.9 | 13.60 µs |
| P1 VAR4 | 4096 | 1,279.9 | 1,296.9 | 1,359.9 | 12.26 µs |
| P1 VAR8 | 4096 | 1,280.0 | 1,296.9 | 1,359.9 | 11.89 µs |
| P2 + VAR8 | 4096 | 640.0 | 641.0 | 2,688.1 | 13.37 µs |
| 原始演算法（LEGACY_BOOTSTRAP） | 8192 | 1,716.0 | 1,761.5 | 1,446.2 | 21.95 µs |
| P0-A+B（論文參數） | 8192 | 1,430.0 | 1,447.2 | 1,498.2 | 14.08 µs |
| P1 VAR4 | 8192 | 1,144.0 | 1,158.0 | 1,209.0 | 11.16 µs |
| P1 VAR8 | 8192 | 1,144.0 | 1,158.0 | 1,208.9 | 10.85 µs |
| P2 + VAR8 | 8192 | 624.0 | 631.5 | 2,294.5 | 14.79 µs |

### P0-0：一個主迴圈 external product 的時間分配（n=2048，µs）

| 設定 | transform | digit 分解 | 逐點乘加 | 旋轉與搬移 | 合計 |
| --- | --- | --- | --- | --- | --- |
| 原始演算法（LEGACY_BOOTSTRAP） | 13.93 | 5.60 | 2.72 | 1.67 | 23.92 |
| P0-A+B（論文參數） | 8.56 | 0.87 | 1.82 | 1.25 | 12.51 |
| P1 VAR4 | 8.46 | 0.91 | 1.75 | 1.26 | 12.38 |
| P1 VAR8 | 8.66 | 0.92 | 1.77 | 1.26 | 12.62 |
| P2 + VAR8 | 8.32 | 0.82 | 5.08 | 0.31 | 14.53 |

HEXL NTT（N=1024, Q=925697）：forward 1.419 µs，inverse 1.400 µs，路徑 AVX512-IFMA (52-bit lanes)（P0-A+B（論文參數） 的 profile 執行）。

VAR4 和 VAR8 的 transform 和乘加次數相同。n=2048 這兩組的時間差（4.29／4.64 ms）落在這台 VM 的抖動範圍內（同一組的最小與最大值差到 25%）。在論文機器上，應該以 100 次平均重新量測。

### 雜訊（FAILURE_PROBABILITY）

試驗次數為了時間有縮減：n=2048 跑 10 次，4096 跑 5 次，8192 跑 3 次；原始程式寫死 3 次。每組只用一把金鑰。RMS = √(σ²+平均²)，就是模型 E_out 對應的量（理由見第 6 節第 5 點）。「模型」欄：1-bit 版本對修正版模型，P2 對 P2 模型。

| 參數組 | n | 樣本數 | 平均 | σ | RMS | 模型 σ | RMS／模型 | 超額峰度 | 最大／σ | 高斯 p_fail（平均＋σ） | 模型 p_fail |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 原始程式（論文） | 2048 | 6,144 | — | 5,828 | — | 5,916 | 0.985（σ） | — | 4.05 | 2^-78.0（只用 σ） | 2^-75.7 |
| P0（論文參數） | 2048 | 20,480 | 478 | 5,677 | 5,697 | 5,916 | 0.963 | 0.056 | 4.54 | 2^-81.5 | 2^-75.7 |
| P1 VAR4 | 2048 | 20,480 | −1,083 | 4,937 | 5,054 | 5,210 | 0.970 | −0.003 | 3.98 | 2^-104.6 | 2^-96.8 |
| P1 VAR8 | 2048 | 20,480 | −854 | 4,747 | 4,824 | 4,881 | 0.988 | −0.006 | 4.53 | 2^-113.7 | 2^-109.8 |
| P1 VAR8 + 短 KS | 2048 | 20,480 | −63 | 6,178 | 6,178 | 6,289 | 0.982 | 0.066 | 4.19 | 2^-69.7 | 2^-67.3 |
| P2 VAR8 | 2048 | 20,480 | 1,564 | 5,699 | 5,910 | 5,812 | 1.017 | −0.024 | 4.27 | 2^-78.3 | 2^-78.4 |
| P2 VAR8，K_0 推導 | 2048 | 20,480 | 966 | 6,497 | 6,568 | 6,616 | 0.993 | 0.032 | 4.21 | 2^-62.2 | 2^-61.1 |
| P0（論文參數） | 4096 | 20,480 | −2,339 | 9,793 | 10,068 | 9,986 | 1.008 | 0.072 | 4.36 | 2^-106.0 | 2^-105.1 |
| P1 VAR8 | 4096 | 20,480 | −2,304 | 7,584 | 7,926 | 7,792 | 1.017 | 0.025 | 4.34 | 2^-173.9 | 2^-170.5 |
| P2 VAR8 | 4096 | 20,480 | 901 | 9,363 | 9,406 | 9,764 | 0.963 | 0.017 | 4.05 | 2^-118.2 | 2^-109.8 |
| P0（論文參數） | 8192 | 24,576 | 1,050 | 30,696 | 30,714 | 31,386 | 0.979 | 0.078 | 4.52 | 2^-103.2 | 2^-99.0 |
| P1 VAR8 | 8192 | 24,576 | −578 | 24,731 | 24,738 | 25,714 | 0.962 | 0.023 | 4.62 | 2^-157.3 | 2^-145.9 |
| P2 VAR8 | 8192 | 24,576 | −1,771 | 29,198 | 29,252 | 30,385 | 0.963 | 0.037 | 4.06 | 2^-113.5 | 2^-105.4 |

尾巴：超額峰度都在 −0.03 到 0.08 之間，最大誤差在 4.0–4.6 個 σ。以 2 萬多個樣本來說，這和常態分佈一致，看不出比常態更重的尾巴。

和論文 Table 9 對照：論文參數下，實測 σ ÷ 論文模型 σ 在 n=2048／4096／8192 是 0.880／0.761／0.783；論文的實測值是 0.911／0.756／0.781。

### 第二輪：時間（這台機器；每組 3 次取中位數，括號內為最小–最大；倍數是對同一列的參照設定）

| 設定 | n=2048 | n=4096 | n=8192 |
| --- | --- | --- | --- |
| NAND，P0，論文參數（基準） | 4.30 ms (4.15–4.57) | 4.23 ms (4.21–4.30) | 3.99 ms (3.84–4.56) |
| 2-bit LUT，P0，論文參數（對 P0，論文參數（基準）） | 4.16 ms (4.16–4.55)，×0.97 | 4.49 ms (4.11–4.62)，×1.06 | 3.89 ms (3.72–4.32)，×0.97 |
| NAND，P0，VAR8 | 3.93 ms (3.84–4.59) | 3.49 ms (3.46–3.52) | 2.75 ms (2.61–2.76) |
| two-key，P0，VAR8，h 不變（對 P0，VAR8） | 4.01 ms (3.89–4.11)，×1.02 | 4.03 ms (3.71–4.15)，×1.16 | 3.05 ms (2.92–3.55)，×1.11 |
| two-key，P0，VAR8，h = 35／26／23（對 P0，VAR8） | 3.12 ms (2.94–3.24)，×0.79 | 3.01 ms (2.75–3.01)，×0.86 | 2.84 ms (2.69–2.91)，×1.03 |
| NAND，P2，VAR8 | 2.27 ms (2.12–2.41) | 2.16 ms (2.05–2.21) | 2.21 ms (2.04–2.22) |
| NAND，P2，VAR8，K_0 推導（對 P2，VAR8） | 2.63 ms (2.49–2.79)，×1.16 | 2.24 ms (2.23–2.28)，×1.04 | 1.84 ms (1.82–1.96)，×0.83 |
| 2-bit LUT，P2，VAR8（對 P2，VAR8） | 2.45 ms (2.31–2.80)，×1.08 | 2.31 ms (2.12–2.44)，×1.07 | 1.93 ms (1.80–1.96)，×0.87 |
| two-key，P2，VAR8，h = 35／26／23（對 P2，VAR8） | 1.89 ms (1.80–1.97)，×0.83 | 1.60 ms (1.58–1.64)，×0.74 | 1.92 ms (1.88–1.93)，×0.87 |
| two-key，P0，VAR8，h = 35、ℓ_pos = 8（對 P0，VAR8） | 3.59 ms (3.21–3.94)，×0.91 | — | — |

所有計時執行的解密驗證：全部 PASS。

### 第二輪：金鑰大小（ENABLE_MEMORY_CHECK，MiB；KSK 是 32-bit 儲存）

| 設定 | n | BSK | KSK | 全部金鑰 |
| --- | --- | --- | --- | --- |
| NAND，P0，論文參數（基準） | 2048 | 14.51 | 56.00 | 70.57 |
| NAND，P0，論文參數（基準） | 4096 | 12.62 | 128.00 | 140.66 |
| NAND，P0，論文參數（基準） | 8192 | 11.28 | 128.00 | 139.32 |
| NAND，P2，VAR8，K_0 推導 | 2048 | 33.39 | 56.00 | 89.39 |
| NAND，P2，VAR8，K_0 推導 | 4096 | 29.28 | 128.00 | 157.29 |
| NAND，P2，VAR8，K_0 推導 | 8192 | 24.61 | 128.00 | 152.65 |

### 第二輪：雜訊（FAILURE_PROBABILITY）

LUT 的實驗是串接的：除了第一次，每次 bootstrap 的輸入都是上一次的輸出。p_fail：LUT 是「輸出直接給下一次 bootstrap」（κ = 1）；two-key 是含 key switch 的 NAND p_fail。

| 設定 | n | 樣本數 | 平均 | σ | RMS | RMS ÷ 模型 σ | 最大誤差（RMS 倍數） | 超額峰度 | p_fail | 其他 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2-bit LUT，P0，論文參數 | 2048 | 20480（2 把金鑰） | 777 | 6,511 | 6,558 | 0.995 | 3.81 | -0.0655 | 模型 2^-60.5，實測 RMS 2^-61.1 | 錯誤輸出 0/20480 |
| 2-bit LUT，P0，VAR8 | 2048 | 20480（2 把金鑰） | -156 | 5,653 | 5,655 | 0.996 | 4.86 | 0.0808 | 模型 2^-80.0，實測 RMS 2^-80.6 | 錯誤輸出 0/20480 |
| 2-bit LUT，P2，VAR8 | 2048 | 20480（2 把金鑰） | -615 | 6,374 | 6,403 | 0.986 | 3.74 | -0.0498 | 模型 2^-62.2，實測 RMS 2^-63.9 | 錯誤輸出 0/20480 |
| 2-bit LUT，P0，VAR8 | 4096 | 32768（4 把金鑰） | -353 | 7,836 | 7,844 | 0.990 | 4.28 | 0.0093 | 模型 2^-159.2，實測 RMS 2^-162.4 | 錯誤輸出 0/32768 |
| 3-bit LUT，P0，VAR8 | 4096 | 32768（4 把金鑰） | -756 | 8,184 | 8,219 | 0.973 | 4.13 | -0.0116 | 模型 2^-37.4，實測 RMS 2^-39.3 | 錯誤輸出 0/32768 |
| two-key，P0，VAR8 | 2048 | 20480（2 把金鑰） | 264 | 4,734 | 4,742 | 0.971 | 4.21 | 0.0270 | 2^-64.0（沒有 switch 時 2^-109.8） | switch RMS 8,448，對模型 0.999；σ_e = 71.8（2^6.17） |
| two-key，P0，VAR8，h=35 | 2048 | 20480（2 把金鑰） | -411 | 4,460 | 4,478 | 0.967 | 4.60 | 0.0062 | 2^-64.0（沒有 switch 時 2^-121.7） | switch RMS 9,008，對模型 1.000；σ_e = 76.4（2^6.26） |
| two-key，P2，VAR8 | 2048 | 20480（2 把金鑰） | -1,514 | 5,633 | 5,833 | 1.004 | 4.26 | 0.0280 | 2^-64.0（沒有 switch 時 2^-78.4） | switch RMS 5,639，對模型 1.001；σ_e = 47.8（2^5.58） |
| two-key，P0，VAR8，h=26 | 4096 | 32768（4 把金鑰） | -1,421 | 7,370 | 7,506 | 1.020 | 4.30 | -0.0076 | 2^-64.0（沒有 switch 時 2^-190.5） | switch RMS 21,188，對模型 0.998；σ_e = 124.3（2^6.96） |

第二輪時間量測的說明：

- 這台 VM 的時間不只有抖動，還有順序效應。各組交錯執行，每組 3 次取中位數，但同一個 binary 前後執行可以差到 20% 以上（例如 h=35、ℓ_pos=8：3.21–3.94 ms），表中的倍數要當成 ±20% 左右的量測：
  - 計時矩陣裡，two-key（h 不變）比單金鑰慢 2%–16%；另外把兩個 binary 成對重跑兩次（n=4096），慢 3% 和 7%。
  - 兩者的 transform 和乘加次數完全相同，key switch 本身每個 message 約 0.1 µs；profile 顯示變慢是所有段落均勻變慢，連 transform 段也一樣。
  - 同一批執行裡，和 two-key 無關的 HEXL NTT 微基準本身就差到 58%（forward 1.36–2.15 µs）。所以這幾個百分比分不出是 two-key 的 binary（例如記憶體配置）還是機器狀態造成的；演算法本身沒有多做事。R4-5 的計時在 R4-1 的 n=8192 build 找到同類差距的原因：工作區沒有 64-byte 對齊，隨 build 而不同（第 3 節 R4-5「VM 計時 [M]」）；這裡的差距可能也是 [Inf]。
- 2-bit LUT 和 NAND 的成本相同：P0 ×0.97–1.06，P2 ×0.87–1.08，都在抖動範圍內。blind rotation 完全一樣，只差起始的 test vector 和最後的 offset。
- h 變小的預期倍數就是 external product 數的比：
  - h = 35／26／23 是 ×0.76／0.81／0.88，h = 35 加 ℓ_pos = 8 是 ×0.86。
  - 實測 P0 是 ×0.79／0.86／1.03，P2 是 ×0.83／0.74／0.87，ℓ_pos = 8 是 ×0.91。
  - P0 在 n=8192 的值偏離預期最多，最可能是上面說的順序效應。這幾個倍數要在論文機器上用 100 次平均重量。
- P2 的 K_0 推導：第一版在 n=2048 比存 K_0 慢約 30%（profile 四對 1.10–1.39 倍），改成不取模之後是 ×1.16／1.04／0.83（第 3 節 P2）。n=2048 的約 16% 在 profile 中重現（先跑推導版仍慢 16%–17%，連 transform 段也變慢）；三個 n 平均起來大致相當。
- P2 的四列是另外一次交錯量測（K_0 推導修正之後），倍數只和同一次量測的「NAND，P2，VAR8」比。

第二輪雜訊量測的說明：

- 2-bit LUT 和 two-key 的實測 RMS 都在模型的 0.97–1.05 倍之間；LUT 的串接實驗全部解密正確。
- Two-key 的 key switch 雜訊，實測 ÷ 模型 = 0.997–1.001（NAF digit）。
- n=4096 的三組用 4 把金鑰，因為單一金鑰的 RMS 可以偏離模型到 +13%：
  - 第一次只用 1 把金鑰量 3-bit，得到 1.129。
  - 為了確認不是模型漏項，另外寫了實驗（`scripts/experiments/lut_stage_split.cpp`），把誤差拆開量：blind rotation、累積到 modulus switch、KS 丟低位的捨入項、KS 的 KSK 雜訊項。
  - p=8 兩把金鑰，實測 ÷ 模型依序是：blind rotation 0.977／0.970，累積到 modulus switch 0.976／0.968，捨入項 1.002／0.986，KSK 雜訊項 1.234／0.959，整體 1.084／0.977。p=4 一把金鑰：0.990、0.989、1.034、1.029，整體 1.007。
  - 只有 KSK 雜訊項隨金鑰明顯變動，其他各段都和模型相符。
  - 改用 4 把金鑰後，合併是 0.973，4 把各自是 0.96–1.01。表中 n=4096 的三列都是 4 把金鑰的結果。
  - 波動來自 KS digit 的平均 −1/2：乘上固定的 KSK 雜訊後，每個 slot 帶一個像隨機遊走的偏移，大小隨金鑰而定（第 6 節第 5 點）。同一組參數下，各金鑰的平均可以差到 0.44σ（two-key h=26：−3,196 對 σ 7,227）。

## 6. 和文件【估算】不同、或文件本身可能有誤的地方

1. **P0-A+B 的實際加速，比依 transform 次數換算的大。**
   - 文件用 transform 次數比換算，預期約 1.2 倍；實測是 1.6 到 1.85 倍。
   - 時間分配表顯示，原本演算法的 digit 分解約佔每個 external product 的 23%（5.6 µs）。新的逐位分解可以向量化，降到約 0.9 µs。
   - MPMul 結束時對所有 accumulator 做的 INTT（每個 message h 次）也省掉了。
   - 換句話說，「時間正比於 transform 次數」的假設對原始程式並不成立。P2 也一樣：它的逐點乘加約佔 35%。
2. **P2 表 n=4096 的 p_fail（2^-70／2^-81）**，只有在 external KS 用短 KS 的 gadget (8,5,6) 時才算得出來。照文件的假設（base gadget 不變，(4,8,5)）算出來是 2^-89.1／2^-109.8。文件同一段又說「2^-100 目標下 n=4096 維持 4 位」，這句只和 2^-109.8 一致，所以表中這兩格很可能誤用了短 KS 的 gadget。
3. **「BSK 約 2.7 倍」**：n=2048／4096 是 2.70／2.72 倍，n=8192 是 2.55 倍。
4. **BatchBoot 的倍數**：8.09／3.57 = 2.27，四捨五入是 2.3，不是 2.2。延伸目標因此是 2.53／2.27 ≈ 1.11–1.12 ms，不是 1.15 ms。
5. **每把金鑰的輸出誤差有固定的平均偏移。**
   - 來源有二：
     - 主要來源：balanced digit 落在 [−B/2, B/2)，平均是 −1/2。External key switch 的 digit 乘上固定的 KSK 雜訊後，不會被平均掉。
     - 次要來源：accumulator gadget 的最高位不置中。例如 Q=25,417,729、寬度 7,6,6,6 時，最高位落在 [−32, 16]。
   - 第一輪實測每把金鑰的平均最多約 0.27σ，例如 n=2048 P2+VAR8：1,564／5,699；n=4096 論文參數：−2,339／9,793。原始程式也一樣。第二輪有一把金鑰到 0.44σ（n=4096 two-key h=26：−3,196／7,227）。
   - 模型的 E_out 是同時對金鑰和資料取的變異數，應該拿 RMS = √(σ²+μ²) 來比。這樣比，有記錄平均值的 12 組設定都落在 0.96–1.02 之間。
   - 只用 σ 外推的單把金鑰 p_fail 會偏樂觀。現在的回報改成同時用平均和 σ 計算；`FAIL_KEYS` 可以把多組金鑰合併統計。
   - 如果要消除這個偏移，可以讓 digit 的平均為零。這不在文件範圍內，而且會改變輸出，所以沒有做。
6. **P2 加 K_0 推導**：n=2048、VAR8 時預測 p_fail 是 2^-61.1，實測（含平均）2^-62.2，不到 2^-64。所以 `P2_DERIVE_K0` 在 n=2048 要配更寬的 gadget，或不要用；參數報表會用紅字提醒。

第二輪（P3）新增：

7. **繞回的 accumulator 查到的是 −e。** 起始位置 j ≥ n − s_max 的 accumulator 先收繞回項、再做 automorphism，最後讀到 c(−e)。二元版本的 test vector 是偶函數，看不出來；任何非對稱的 test vector（多位元 LUT、二元的任意函數）都會錯約一半的輸出。第一次實作 LUT 時，n=2048 的常數表就有 46% 的輸出錯，修正後全部正確（第 3 節 P3-C）。
8. **P3-C 的成本：blind rotation 不變，只差雜訊。**
   - 和 f′ 有關的三項乘 p²/4。p = 4 時增加最多的是 external KS 丟掉低位造成的捨入項：n=2048 論文參數從 2.8M 變 11.2M。
   - 2-bit（p = 4）：n=2048 論文參數 2^-60.5，把 KS gadget 從 (4,7,6) 改成 (4,8,4) 就有 2^-75，成本 +0.1%。VAR8 不用改就是 2^-80.0；n=4096、8192 的論文參數是 2^-100.8、2^-94.3。
   - 3-bit（p = 8）：半格縮成 q/32。用現有的 KS gadget，沒有一組到得了 2^-64（最好是 n=4096 VAR8 的 2^-37.4）。換 KS gadget 只救得了 n=8192 VAR8（P0）：(4,9,5) 時是 2^-66，每個 message 的成本 +0.6%，但 KSK 從 128 MiB 變 288 MiB（要改 Param.h，沒有 cmake 選項）。其他組換什麼 gadget 都不夠（例如 n=4096 VAR8 最好 2^-47.7），要把 base ring 的 q 加大，這會牽動 base ring 的安全估算。
   - 和文件一致：加寬 f_Q 不會提高 Q 的上限。這裡 Q 沒有動，加寬 f_Q 只會增加上面三項的雜訊。
9. **論文模型少了輸入捨入到 Z_2N 的誤差。**
   - 這一項是 E_round = (q/2N)²·h/12，約是 E_out 的 1.7%–3.8%。
   - 放進 NAND 的公式（E_out + E_round/4）後，p_fail 差 0.4–1.6 bit（n=2048 論文參數 2^-75.7 → 2^-75.3；n=4096 VAR8 2^-170.5 → 2^-168.9）。
   - LUT 的 p_fail 已經包含這一項。NAND 的公式維持論文的寫法，方便和論文對照。
10. **P3-A 用 base 2 時，一般的平衡 digit 不適合。** {−1, 0} 的平均是 −1/2，乘上固定的 e_l 後，每個係數會留下隨金鑰而定的偏移。模擬三把金鑰，RMS 分別是模型的 1.34、0.91、0.80 倍。改用 NAF 之後是 0.99–1.01，而且雜訊少約 1/3（第 3 節 P3-A）。
11. **P3-A 的 σ_e 粗估大致成立，但文件的經驗法則不一定守得住 2^-64。**
    - 以 p_fail = 2^-64 為上限、VAR8（P0 與 P2，h 不變）時，σ_e 可以到 47.8–239（2^5.6–2^7.9），q/σ_e 是 2^13.7–2^14.8，和文件說的 2^6–2^7.5、2^14–2^15 同級。雜訊空間小的組（論文參數、VAR2，尤其是 P2）上限低得多，例如 n=2048 VAR2 P0 只有 19.0（2^4.2）。
    - 文件的經驗法則是「這一步的變異數不超過輸出雜訊的兩倍」。在 P0 上套用這條法則，n=2048 的論文參數掉到 2^-51.4，各 n 的 VAR2 掉到 2^-44.8 到 2^-60.2。VAR8 則守得住，例如 n=2048 是 2^-74.2。
    - 所以程式改成由 p_fail 目標決定 σ_e，不用這條經驗法則。
12. **h 降到 35 時，n=2048 的 rejection sampling 代價變大。**
    - ℓ_pos = 7 時 p_acc = 0.14%，δ = 9.4 bit（h=46 時 4.8）。Lattice Estimator 的 λ0 要扣掉這 9.4 bit；joint search 的預設上限是 δ ≤ 8。
    - 改用 ℓ_pos = 8 時 δ 只剩 0.51 bit，但 external product 變成 315 個，只少 14%，不是 24%（`-DL_POS=8` 可以直接試）。
    - n=4096 的 h=26、n=8192 的 h=23 在原本的 ℓ_pos 下，δ 只有 1.45、2.07 bit。External product 的數目和文件一致：280／260／253，少 24%／19%／12%。文件沒有提到 n=2048 這個取捨。
13. **P3-B**：文件說 KSK 佔金鑰的 89%–96%。改成 32-bit 後 KSK 減半，n=2048 從 112 MiB 變 56 MiB，金鑰總量從約 127 MiB 變約 71 MiB（記憶體量測 127.08 → 70.57）。
14. **原始程式的亂數種子只有 32 bit。** 每個取樣器的 mt19937_64 只用一個 32-bit 的 `random_device` 值當種子，所以每個取樣器的輸出只有 2^32 種可能，不論格參數多大，都能逐一窮舉種子還原。對 two-key 來說，e_l 來自單一取樣器，所以從公開的 K_0、K_1 就能找回 e_l，進而得到 f_s，不需要格攻擊。現在每個取樣器改用 8 個 `random_device` 值（256 bit）做種子。mt19937_64 本身仍不是密碼學等級的產生器。

第四輪（R4）新增：

15. **two-key 的 switching key 雜訊是捨入過的高斯，變異數多約 1/12（V5）。**
   - `gen_two_key_ksk` 先抽 N(0, σ_e²) 再用 `llround` 捨入成整數，所以變異數是 σ_e² + 1/12（σ_e = 1 時 1.0833，和 σ_e² + 1/12 的相對差約 10^-8 [Exact]）。
   - R4-4 第一部分的 T2、T3 在 σ_e = 1 量到 `[two-key switch]` 1.041 [M]，就是 √1.0833 = 1.0408。
   - R4 最後一步把模型改成 V_2k = n·W·(σ_e² + 1/12)；由目標反推 σ_e 時用 σ_e = √(max(0, V/(nW) − 1/12))，C++（`include/NoiseModel.h`）和 `scripts/noise_model.py` 用同一條式子。two-key build 的自動 σ_e、σ_e = 1 時的 p_fail 和 golden 的 `BITID` 因此在小數第二位左右變動，例如 R4-1 的 n=2048 在 2^-120 的 σ_e 上限 7.15 → 7.14、n=2048 3-bit Phase A 的 11.00 → 10.99 [Mod]；沒有 two-key 的 build 不受影響。
   - 文件裡 V5 之前的 build 量到的執行紀錄照印出的值保留，表下註明「V5 之前」。
16. **Modulus switch 有雙重捨入（原始程式就有）。** `src/NTRU.cpp` 的 modulus switch 是 `llround(double(x)·scale)`，scale = q/Q 先算成 double：乘積先在 double 裡捨入一次，再捨入成整數。S3a 用 2,100 個離 tie 不到 2^-21 的刻意構造輸入，量到 100 個被捨到另一個鄰居 [M]；誤差是 1，每個 back end 都一樣。R4 沒有改它（改了會改變輸出）。

## 7. 沒有做、或需要你在目標機器上做的事

- **安全度估算（要用原版 Sage 跑；這裡沒有 SageMath）。** `python3 scripts/noise_model.py estimator-inputs` 會印出每個實例要貼進 Sage 的指令，`docs/estimator_inputs.md` 是要填的紀錄樣板。還沒跑的有：
  - S4（R4-1：使用者金鑰 F 在 Q′）和 σ_e = 1 的 f_s：`KS_QBITS` 的 preset（也就是所有最後的 preset）要在原版 DvW estimator 和 Lattice Estimator 都通過之後才能宣稱；n=2048 先跑（`docs/estimator_inputs.md` 第 5 節，第 3 節 R4-1 的「安全度的關卡」）。
  - S5（R4-4：VAR16–VAR128 的 Q 是從 DvW 擬合外推的）和 σ_min = q/2^15 的 f_s（第 6、7 節）。estimator 定下 Q 之後，Phase B 要用 `lutpresets --acc-q` 重新推導，變了的指令在新的 Q 上重跑 16 組金鑰的關卡（第 3 節 R4-4 第二部分「重新推導」）。
  - VAR8 的 accumulator 用原版 DvW 重跑（Python 移植算的 β 是 335.1，門檻 335）；n = 4096／8192 的 base ring；two-key 的 f_s 和 h 要不要降到 35／26／23（要看這些結果和 δ，第 6 節第 12 點）。
  - 估算不過時 preset 會換。例如 S4 在 n=2048 不過時，2-bit 的增益從 ×0.673 變成 ×0.842 [Mod]。
- **c8a 上的實驗。** 論文要用的時間只能來自 c8a；這裡的數字是開發機的比值和換算（第 5 節、`docs/COMPARISON.md`）。指令在 `docs/COMPARISON.md` 第 12 節：
  - TCHES 原始程式、我們的對等設定和最後的 preset：同一個 binary 交錯 `NTRU_KERNELS=hexl`、`auto` 和 `HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto`（`-DBENCH_ITERS=100`）；Phase B 的 3／4-bit；16 組金鑰的 FAILURE_PROBABILITY。
  - kernel 的關卡 G-K0：在 repository 的根目錄跑 `sh scripts/experiments/kernels/build_and_run.sh > results_c8a.txt 2>&1`（開發 VM 上約 40 秒，含編譯；HEXL 不在 `/usr/local` 時加 `--hexl DIR`），把整個 `results_c8a.txt` 送回來。門檻是 `layer_proto 2048 15 5` 的 C 列 median/A ≤ 0.85。同一次也請送回每次執行的 `kernels:` 行、`perf stat -e cycles,instructions` 和 peak RSS（`/usr/bin/time -v`），以及 n=2048 對等設定的 `-DENABLE_PROFILE=ON` build 在 `hexl` 和 `auto` 下各段的時間（計數必須相同）。
  - GP25（2026-08-17 `8938ab5` 之後的版本）和 BatchBoot（`bb_fair pub 2`、`fixed 2`、`pub 4`）。
  - 多執行緒（design_threads 第 13 節）：先看拓撲。c8a.xlarge 的 4 個 vCPU 是不是 SMT 還沒有確認，要用 `lscpu` 看；開發機的 ×3.4–3.8 不能直接搬過去。也記下 `numactl -H` 和 `OMP_DISPLAY_ENV=true` 的輸出（GCC 13 對沒設的變數印的是預設值，執行緒數以報表的 `threads:` 行為準）。每個要報的設定跑 `-DTHREADS=4 -DBENCH_THREADS=1,2,3,4 -DBENCH_ITERS=20`、`OMP_PROC_BIND=close OMP_PLACES=cores`，`NTRU_THREAD_SCHED=dynamic` 和 `static` 各一次；量的時候機器上不能有其他工作（`OMP_WAIT_POLICY` 用預設值時，有其他負載的 T = 4 可能比 T = 1 還慢）。吞吐量另外用 4 個單執行緒的 process，每個用 `taskset` 綁一個 core。16 vCPU 以上的機器跑 T = 1、2、4、8、12、16，n=2048 和 8192（對照 BatchBoot 的 Boot8 表）。論文的主要比較仍是單執行緒的列；多執行緒另外列表，寫明 T、排程、綁定方式和 core time per message。
  - 沒有 IFMA 的主機（例如 Cascade Lake）：重跑 GP25、BatchBoot `pub 2`，以及我們的 `auto` 和 `hexl`。GCC 14 的 `-march=znver5` 可以另外編一次（選做）。
- **p_fail 的證據。** R4 有每個 preset 16 組金鑰的關卡（驗證變異數）和 T1–T3 在 2^-10–2^-14 的尾巴測試。論文還需要每個 n 更大的尾巴測試，以及最高位 digit 對個別金鑰的偏差（第 3 節 R4-1）。
- **金鑰生成的亂數。** 目前是 256-bit 種子的 mt19937_64，不是 CSPRNG，下一輪改。
- **R4 計畫裡沒有做的程式項目。** `BENCH_MODE=THROUGHPUT` 和 `freeze()`、`P2_SCHEDULE_ALT`：決定不做。profile 的計數器分執行緒：profile build 只用一個執行緒。in-place 的 1-bit 尾層：最後的 preset 都沒有尾層。`PORTABLE`（給沒有 IFMA 的主機的 binary）：沒有做。`LUT_PRESET`：沒有做，`lutpresets --cmake` 會印出 cmake 行；等 G-S4／G-S5 之後再決定。k = 4 的層：要先過 G-k4。`TWO_KEY_DIST`：備案，沒有用到。
- **還沒調的效能項目。**
  - R-R2（第 3 節 R4-2 b 部分）：block 的工作列在頁內錯開的方向，和每個 slot vector 前進的方向相同，可能有 4K aliasing；只影響速度，還沒量過【推論】。R4-3 b 部分的計時目標都達到，沒有跑調校的那一輪，所以還是原樣；要在 c8a 上量。
  - R-R8：K_0 推出的 IFMA52 D = 4／5 body 每個 slot vector 有 2／4 次 stack 存取。沒有 preset 推出 K_0。
  - VM-VM-1：沒有 AVX-512 的 CPU 上 `auto` 選 scalar block，比 `hexl` 慢（scatter／split ×1.8–2.3，single ×4.3–4.7 [M，熱的微基準]）。`KERNELS=AUTO` 選的是硬體支援的最寬指令集，不是最快的；這種 CPU 請用 `hexl`。
- **由你決定的事**（括號裡是 R4 最後一步的預設）：
  - `KERNELS` 的 build 預設（維持 `HEXL`；文件裡每個 preset 指令都加 `-DKERNELS=AUTO`）。改成 `AUTO` 只要改一行 CMake，最好在 c8a 的 G-K0 之後。
  - `LUT_PRESET`（沒有做）。
  - estimator 的結果（在你那邊跑）：結果出來之後要改 Param.h 的 Q、重新推導 Phase B、重跑關卡、記一份新的 golden。
  - `auto` 在沒有 AVX-512 的 CPU 上（維持 scalar block，文件寫明改用 `hexl`）。也可以讓 `auto` 在只有 scalar 時改選 `hexl`：程式改動小、輸出不變，最好先在這種 CPU 上量過。
  - F4 的門檻（K ≥ 4 組金鑰時，用金鑰之間的標準誤差，門檻 r + 2·SE_gate；K = 16 時單邊涵蓋 0.968，K = 4 時 0.930 [Exact]）。
  - c8a 的實驗和哪些數字進論文（`docs/COMPARISON.md` 第 12 節；GCC 13 和開發機一樣，GCC 14 選做）。
  - 其他預設：執行緒排程 `dynamic`、`FIXED_SEED` 是選項、VAR128 是實驗性的、4c 的設定是候選、CSPRNG 下一輪。
  - n=4096、l_pos = 10 的 4c 列（第 3 節 R4-4 第二部分，×0.866 [Mod]）：不是 preset，沒有關卡，只記成候選。改成 preset 要多一條關卡和一列計時。
- **n=1024**：只加了警告，沒有刪掉。要刪掉或重新選 q、h，由你決定。
- **Joint search**：`scripts/noise_model.py search` 沒有安全度表時，安全度會標成 UNCHECKED；有了 Lattice Estimator 的 λ0 表（`--security-csv`），搜尋會檢查 base ring 的 λ0 − δ ≥ 128。Base ring 和 accumulator 的 DvW 條件仍要另外用原版 `estimator.sage` 檢查。
- **和 GP25、BatchBoot 的比較**：見 `docs/COMPARISON.md`（R4 之後的版本）。

## 8. Commit 清單

| Commit | 內容 |
| --- | --- |
| `106878f` | P0-0: count transforms / mult-acc and time each kind of work |
| `e6e63b1` | P0-A: keep accumulators in the NTT domain, skip the lowest digit's NTT |
| `485bd1e` | P0-B: reduce inner products once instead of once per term |
| `314c6ab` | P0-C: noise model with the automorphism key switch counted once |
| `ab1b816` | P1 (code): configurable Q, key noise and per-digit gadget widths |
| `3a19652` | P1 (params): accumulator presets VAR2 / VAR4 / VAR8 and a shorter KS |
| `a3d2037` | Correctness/security items: n=1024 warning, noise stats, trials, report |
| `2103605` | P2: 2-bit selection with a shared decomposition (cmake -DENABLE_P2=ON) |
| `39897ba` | build: prefer 512-bit vectors for the auto-vectorized kernels |
| `1a7ac1c` | P0-C (script): noise / cost / parameter model and joint-search scaffold |
| `1e4b93c` | Review fixes: non-sticky cmake options and parameter guards |
| `fbe4ba3` | P2: one builder for the keys of a layer; tests cover P2_DERIVE_K0 |
| `747a646` | Noise reporting: RMS error, mean-aware Gaussian p_fail, p_fail warning |
| `baaadf7` | Review fixes: count all P0-A sign-step products; guard missing keys |
| `f8b5339` | P2: ksk_aut only where an odd last layer needs it; more P2 tests |
| `aac3d19` | Review fixes (doc audit): P2 settings below target, derived-K0 sizes |
| `274e52a` | Review fixes (stats/tests): pool keys, timing statistics, small fixes |
| `2f1c216` | Keep the original decomposition loop for uniform gadgets |
| `fb29526` | docs: improvement report and estimator input record template |
| `a2742ab` | P2: derive K_0 where it is used instead of storing it |
| `6e5a5c8` | P3-B: store the external KSK as 32-bit NTT words |
| `f634135` | P3-C: lookup-table bootstrapping on 2^k-element messages |
| `86347f6` | P3-A: two keys, a dense user key and a sparse bootstrapping key |
| `ac8d583` | P3-A: estimator inputs for two keys; bound the key rejection loop |
| `125fb83` | Seed every sampler from 256 bits of random_device |
| `4212218` | Review fixes (P3-A): two-key options, test, report and estimator inputs |
| `ce9f862` | Review fixes: model sizes and counts after P3-B and derived K_0, labels |
| `26f5981` | L_POS option: position bits for a smaller sparse-key weight |
| `7e2f7ff` | Fix-check follow-ups: error order, estimator doc sections, JSON field |
| `e9c190b` | P2: derive K_0 without reductions in the 2-bit layers |

R4（第四輪）的 commit 依步驟列在下表，從 `970a43f`（第三輪的最後一個 commit）開始。
- 「主線」是 first-parent 上的範圍。
- 合併進來的分支另外列出：從 merge-base 之後到分支 head。
- 括號裡是 commit 數。

| 步驟 | 主線 | 合併進來的分支 | 內容 |
| --- | --- | --- | --- |
| R4-0 | `bdf560a`–`a5be0ac`（9） | — | bit-identity 工具 `scripts/bitid.sh`、gadget 種類、模型輸入、keygen 順序 |
| R4-1 | `ef653c4`–`7bf0381`（8） | — | 升高模數 Q′ 的 external key switch（`KS_QBITS`）、Python 模型、VM 計時 |
| R4-5 | `89ff15f`–`c5a267c`（8） | — | 多執行緒：P2 layer 分段和逐列的 serial 部分、OpenMP、VM 計時 |
| R4-2 第一部分 | `199a021`–`f6a6426`（15） | — | kernel back end、CPU dispatch、不需逐層修正的 NTT、`ACC_Q`、VM 計時 |
| R4-2 b 部分 | `864fc12`–`0ac7bfe`（14） | — | register blocking 的 MAC block、per-ring MAC plan、單位成本、VM 計時 |
| R4-4 第一部分 | `7a52e8c`–`f3e4e32`（24） | — | VAR16–VAR128、σ_e 下限、κ、rejection sampling 的 δ、3/4-bit LUT 的模型和測試 |
| R4-3 a 部分 | `d97ac83`（合併） | `61d6c47`–`9165a66`（24，從 `b5047b3` 分出） | Stack A：P2 schedule、近似 accumulator gadget |
| R4-3 b 部分（MAC） | `8155364`（合併） | `9d46b43`–`7c576e0`（6，從 `0ac7bfe` 分出） | K = 8 和近似 gadget 的 MAC block |
| 合併後的修正 | `6e87219`–`740756a`（4） | — | Stack A 的雜訊模型和測試金鑰、blind-rotation probe 略過誤讀的 slot、合併後的文件 |
| R4-4 第二部分 | `1305f57`（合併） | `8794744`–`3906098`（11，從 `18670d0` 分出） | 3/4-bit LUT 和 4c 的 preset、schedule、gate 結果 |
| R4-3 b 部分（Stack A 的層） | `ffcb928`（合併） | `503f48d`–`83ae948`（7，從 `18670d0` 分出） | Stack A 的層改用 block、VM 計時、模型數字更新 |
| 最後一步 | `b33e81e`（合併）和之後的 commit | `020c8de`–`10543c6`（6，從 `18670d0` 分出） | V5（two-key 金鑰交換雜訊的捨入）、claim gate 的 SE 加上金鑰之間的差異、成本模型裡 HEXL NTT 的價格；之後是文件、Python 常數、測試修正 |

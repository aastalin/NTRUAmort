# NTRU Amortized Bootstrapping：改進實作紀錄

對應文件：「NTRU Amortized Bootstrapping 實作改進方向」（Dec 5, 2026）。

這份紀錄依文件的「量測與回報」格式，說明每一項改了哪裡、怎麼編譯驗證，以及在開發機上量到的數字。開發機不是論文用的 c8a.xlarge，所以時間只看倍數；換算到論文機器的數字一律標【估算】。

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
| P2 2-bit 選擇 | 完成（`-DENABLE_P2=ON`） | 單層 phase、每層雜訊、端到端解密 |
| 獨立審查後的修正 | 完成 | 5 個領域各一位審查員；確認的問題全部修正 |
| P3 | 研究方向，沒有實作 | — |

commit 清單見最後一節。程式（P0、P2）和參數（P1）分開提交。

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
| `ACC_PARAM` | `PAPER`、`VAR2`、`VAR4`、`VAR8`（PAPER） | P1 的 accumulator 參數組 |
| `KS_PARAM` | `PAPER`、`SHORT`（PAPER） | P1 的短 external key switch，只建議搭配 VAR8，用在 2^-64 目標 |
| `ACC_Q`、`ACC_NOISE`、`ACC_WIDTHS`、`AUT_WIDTHS` | 例：`11778049`、`UNIFORM3`／`CBD16`／`TERNARY`、`6,6,6,6` | 單獨覆寫 accumulator 參數；雜訊變異數必須在 (0, 8]，gadget 最多 15 位 |
| `ENABLE_P2` | `ON`／`OFF`（OFF） | P2 的 2-bit 選擇，金鑰格式不同；要搭配 VAR8（或 VAR4） |
| `P2_DERIVE_K0` | `ON`／`OFF`（OFF） | P2：K_0 = g − K_1 − K_2 − K_3（每層雜訊 6 個單位） |
| `FAIL_TRIALS` | 正整數（100） | FAILURE_PROBABILITY 的 NAND + bootstrap 次數 |
| `FAIL_KEYS` | 正整數（1） | 把上面的次數分給幾組重新產生的金鑰，統計數字合併計算 |
| `BENCH_ITERS` | 正整數（1） | BOOTSTRAP 每次執行計時幾次 bootstrap，印出平均、標準差、最小、最大 |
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
python3 scripts/noise_model.py tables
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
- 啟動時檢查：Q、q 是質數且 ≡ 1 mod 2N／2n；雜訊變異數在 (0, 8] 之內（f_Q 的變異數是 8，金鑰不能比雜訊窄）；gadget 最多 15 位。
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
- 位元數是奇數時（n=8192），最後一層用 P0-A 的 1-bit CMux。只有這種情況需要 ksk_aut；n=2048 和 4096 不會產生 ksk_aut。

文件「注意事項」裡的兩點也做了：
- 依 w 的同餘類走訪。一個輸出從第一次被寫入起，再經過四個 source 就算完，然後寫回它所取代的 source 的位置，所以不需要第二份 n×N 的 accumulator 陣列。
- `-DP2_DERIVE_K0=ON`：K_0 = g − K_1 − K_2 − K_3。這份程式在產生金鑰時就推出 K_0 並留在記憶體，報表會另外列出不含 K_0 的大小（也就是需要儲存或傳送的部分）。

金鑰同樣以折疊形式保存（P0-A），每個輸出只取模一次（P0-B）。每一層的金鑰由同一個函式 `make_p2_layer` 建立，keygen 和測試共用。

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

## 4. 測試（`-DSELECTED_FUNC=TEST`）

| 測試 | 內容 |
| --- | --- |
| `[ntt]` | 次方表的 NTT(X^±a) 和 HEXL 算的相同（a ∈ [0, 2N] 全部）；automorphism 的 slot 置換正確，而且等於前後反轉 |
| `[decomp]` | 新的分解和原本的 `gadget_decomposition` 逐位相同；Σ g_j d_j ≡ x |
| `[p1]` | 四種雜訊的平均、變異數、值域；每個 preset 的 Q 是質數、≡ 1 mod 2048、gadget 精確、digit 值域正確 |
| `[lazy]` | Reducer 的邊界值加上每個模數 4M 個隨機值；內積 kernel 在 L = 1..11（有／沒有加項、in-place）正確；P2 的累加 kernel 在 L = 1..12 正確 |
| `[ep]` | `ep_ntt` 和原本的 external product、`autKeySwitching` 逐位元相同；折疊後展開可以還原 |
| `[extKS]` | 延後取模的 external key switch，和原本逐項取模的版本逐位元相同 |
| `[boot]` | 同一組金鑰和輸入下，每個 sign step、每個 CMux 層之後，全部 n 個 accumulator 都和原本實作逐位元相同；最後的密文相同；解密正確 |
| `[p2]` 單層 | 每個 2-bit 層、每個 digit 值：每個輸出（含繞回的）的 phase 等於被選中候選的 phase 加上雜訊；每層雜訊 σ 對模型（4 或 6 個單位）的比值在 0.85–1.05 之間 |
| `[p2]` 邊界 | 每個同餘類只有 4 個 source 時的 scatter；奇數最後一層的 1-bit CMux（移位 2^(ℓ_pos−1)，繞回走 ksk_aut） |
| `[p2]` 端到端 | P2 bootstrap 的解密和 1-bit 版本相同，也等於 NAND |

最後在 11 組設定上跑過：n=1024／2048／4096／8192 的論文參數；n=2048 的 VAR4、VAR8；n=4096、8192 的 VAR8；n=2048 VAR8 加上短 KS、K_0 推導、5 位 gadget。每組 38 到 40 項檢查，全部通過。

## 5. 量測結果（開發機）

環境：
- 硬體：Intel Xeon（Sapphire Rapids 等級，2.1 GHz，有 AVX512-IFMA）、4 vCPU 的雲端 VM
- 軟體：GCC 13.3、HEXL 1.2.5（從原始碼編譯，含 AVX512）
- 執行方式：單執行緒、out-of-source build

這台機器上，原始程式比論文的 c8a.xlarge 慢約 2.5–3 倍，而且雲端 VM 的時間每次會抖動幾個百分比。所以只看同一台機器上的倍數；「→ x ms」是把倍數套到論文的 3.41／3.01／2.68 ms 換算出來的【估算】。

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
   - 實測每把金鑰的平均最多約 0.27σ，例如 n=2048 P2+VAR8：1,564／5,699；n=4096 論文參數：−2,339／9,793。原始程式也一樣。
   - 模型的 E_out 是同時對金鑰和資料取的變異數，應該拿 RMS = √(σ²+μ²) 來比。這樣比，有記錄平均值的 12 組設定都落在 0.96–1.02 之間。
   - 只用 σ 外推的單把金鑰 p_fail 會偏樂觀。現在的回報改成同時用平均和 σ 計算；`FAIL_KEYS` 可以把多組金鑰合併統計。
   - 如果要消除這個偏移，可以讓 digit 的平均為零。這不在文件範圍內，而且會改變輸出，所以沒有做。
6. **P2 加 K_0 推導**：n=2048、VAR8 時預測 p_fail 是 2^-61.1，實測（含平均）2^-62.2，不到 2^-64。所以 `P2_DERIVE_K0` 在 n=2048 要配更寬的 gadget，或不要用；參數報表會用紅字提醒。

## 7. 沒有做、或需要你在目標機器上做的事

- **安全估算（必修 2、3，以及 P1、P2 參數的採用條件）。** 這裡沒有 SageMath，所以 DvW estimator（NTRUFatigue 的 `estimator.sage`）和 Lattice Estimator 都沒有跑。`python3 scripts/noise_model.py estimator-inputs` 會印出每組參數要貼進 Sage 的指令，`docs/estimator_inputs.md` 是要填的紀錄樣板。文件裡的 β（335.x）來自 Python 移植版，採用 VAR2／VAR4／VAR8 之前請用原版重跑。
- **n=1024**：只加了警告，沒有刪掉。要刪掉或重新選 q、h，由你決定。
- **時間**：這台機器不是 c8a.xlarge，第 5 節只看倍數。論文格式的 100 次平均、batch latency，要在原機器上重量；GP25 基準也要用 2026-08-17 `8938ab5` 之後的版本重跑。
- **失敗機率**：程式預設 `FAIL_TRIALS=100`；第 5 節的雜訊表為了時間只跑了 3 到 10 次（每組 6k 到 25k 個樣本）。
- **Joint search**：`scripts/noise_model.py search` 已經照文件改了三處（成本、雜訊、Q 和 ς² 的候選）。沒有安全度表時，安全度會標成 UNCHECKED；有了 Lattice Estimator 的 λ0 表（`--security-csv`）才能完整搜尋。
- **P3**（two-key、KSK、多位元 LUT）：文件列為要先做分析的研究方向，沒有實作。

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

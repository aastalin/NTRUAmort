# scripts/noise_model.py：雜訊、成本與參數模型

依設計文件「NTRU Amortized Bootstrapping 實作改進方向」（現況基準、P0-C、P1、P2、必修項目、附錄）實作：

- 雜訊模型：論文版（E_ksaut 算 h·ℓ_pos 次）、修正版（P0-C，只算 1 次）、P2 版（h·(4a+b)·ΔE_ep）
- 主迴圈 transform 次數（legacy／P0-A／P2）、逐點乘加、EncV 數、金鑰大小、P0-A 之後的成本模型
- Rejection sampling 的精確 p_acc 與 δ = −log2 p_acc（大整數，和 C++ keygen 同一條規則，含最後一項）
- Joint search 骨架、estimator 的輸入與紀錄樣板
- P3-C 多位元 LUT：訊息在 Z_p（p = 2^k）時的雜訊、p_fail，以及各參數組需要的 external KS gadget（`lut`）
- P3-A two-key：F → f_s 這次 key switch 的雜訊、它在 p_fail 裡的位置，以及各參數組能用的最大 σ_e（`twokey`）
- R4-1 升高模數的 external key switch：accumulator 從 Q 換到 Q′、在 Q′ 用 F 做 key switch、再換到 q 的雜訊（`eval`／`lut`／`twokey` 的 `--ks-qbits`），以及新實例 S4 的 estimator 輸入（`estimator-inputs` 第 5 節）
- R4-4 第一部分（不需要 Stack A 的部分）：4b 依訊息寬度放寬 accumulator 雜訊（ς² ≤ Var(f_Q) = 2p²，ς² = 16／32／64／128 的候選與外推的 Q：`accvar`、`--acc`、`--acc-q`）、4c 的 σ_e 下限（`--qsigma-bits`）和 `twokey --h`／`--lpos`、4a 的 κ（`--kappa`），以及要用原版 estimator 確認的輸入（`estimator-inputs` 第 6、7 節）
- R4-2 b 部分（kernel 的乘加）：kernel 實際存的 BSK 大小（32-bit 金鑰 panel，`eval --kernels panel32`）、kernel 的 MAC plan（每種層型用哪一組 block、哪個 forward 輸出模式），以及和 Stack A 共用的分段成本模型與單位成本（`eval --cost segments --unit-costs ...`）
- R4-3 Stack A（item 3）：P2 schedule（每層 2／3 bit、每層自己的 gadget，`E<L>` 精確或 `A<L>` 捨去最低位）的每層雜訊模型、計數、MAC plan 和分段成本（`eval`／`lut` 的 `--schedule`、`--acc-drop-bits`），以及 schedule 的搜尋引擎（`schedule`）
- R4-4 第二部分（需要 Stack A 的部分）：3／4-bit LUT 的 preset 搜尋（`lutpresets`：每個項目組合最便宜的設定、Phase A／Phase B 的指令，estimator 給出 Q 之後用 `--acc-q` 重新推導）、`twokey --schedule`、`schedule --acc-q`／`--qsigma-bits`，搜尋結果的 cmake 行補上 VAR16–VAR128、`LUT_KAPPA`、`TWO_KEY_QSIGMA_BITS`

只用 Python 3 標準函式庫（3.13 測過），不需安裝套件。**本程式不估任何安全度**：β 和 λ0 一律要用原版 Sage script 跑。

## 指令

```sh
python3 scripts/noise_model.py tables              # 重現文件數字：doc / computed / match，必要項全吻合才 exit 0
python3 scripts/noise_model.py tables --strict     # ALT 也算失敗
python3 scripts/noise_model.py tables --json       # 機器可讀

python3 scripts/noise_model.py eval --preset paper-2048                 # 論文參數，兩個模型逐項列出
python3 scripts/noise_model.py eval --preset paper-8192 --acc 8 --p2    # 換 P1 候選（ς²=8），加 P2
python3 scripts/noise_model.py eval --n 2048 --Q 11778049 --s2 4 --widths 6,6,6,6 --Bq 8 --drop 5
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_4096 \
        -D ACC_PARAM_VAR8 -D KS_PARAM_SHORT --p2                         # 直接讀 C++ 的 Param.h
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 \
        -D ACC_PARAM_VAR8 --widths 5,5,5,5,5 --Bq 4 --drop 4 --p2 --msg-bits 2   # docs/COMPARISON.md 的 n=2048 對等設定：2^-146.6

python3 scripts/noise_model.py pacc --n 2048 --h 46 --lpos 7 [--mc 100000]
python3 scripts/noise_model.py search --n 2048 [--p2] [--security-csv sec.csv] [--max-ksk-mib 120]
python3 scripts/noise_model.py estimator-inputs     # Sage 片段與紀錄樣板
python3 scripts/noise_model.py lut [--n 2048] [--msg-bits 1,2,3] [--kappa 1]   # P3-C：LUT 的雜訊與需要的 KS gadget
python3 scripts/noise_model.py eval --preset paper-2048 --msg-bits 2     # 單組參數的 LUT 預算（p=4）
python3 scripts/noise_model.py twokey [--n 2048] [--msg-bits 1]          # P3-A：各組的最大 σ_e、q/σ_e、較小的 h
python3 scripts/noise_model.py eval --preset paper-2048 --acc 8 --two-key-sigma 64   # 單組參數加上 two-key（base 2、NAF）
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR8 \
        --ks-qbits 26 --Bq 64 --drop 8 --p2 --msg-bits 2 --two-key --p-fail-claim -120  # R4-1 的 n=2048 preset：σ 4496.4、σ_e 4.97
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_8192 -D ACC_PARAM_VAR8 \
        -D KS_QBITS_OVERRIDE=27 --p2 --p2-odd-ksaut --msg-bits 2 --two-key --p-fail-claim -120   # n=8192 preset，Param.h 的預設 gadget
python3 scripts/noise_model.py twokey --n 2048 --msg-bits 2 --ks-qbits 26 --Bq 64 --drop 8 --targets=-122,-120   # Q′ 上的 σ_e 上限
python3 scripts/noise_model.py lut --msg-bits 2 --ks-qbits 27 --targets=-122   # Q′ 上需要的 gadget（two keys，σ_e = 1）
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR8 \
        --widths 5,5,5,5,5 --Bq 4 --drop 4 --p2 --msg-bits 2 --kernels panel32   # R4-2b：BSK 存成 32-bit panel，48.52 → 24.26 MiB
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR8 \
        --widths 5,5,5,5,5 --Bq 4 --drop 4 --p2 --msg-bits 2 --cost segments     # 分段成本模型：hexl-vm 和 kernels-vm
python3 scripts/noise_model.py eval ... --p2 --cost segments --unit-costs hexl-vm --unit-costs c8a_auto.json   # 自己量的單位成本
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR8 \
        --Bq 4 --drop 4 --p2 --msg-bits 2 --schedule 2/A5,3/A4,3/A5   # R4-3：n=2048 2^-100 點的每層模型，2^-110.08
python3 scripts/noise_model.py schedule --n 2048 --target -100 --max-ksk-mib today        # R4-3：搜尋 schedule（design_stacka 4.6）
python3 scripts/noise_model.py schedule --n 2048 --claim -120 --two-key --ks-qbits 26    # R4-3：plan 7.1 的 preset（兩把鑰匙、KS 在 Q′）
python3 scripts/noise_model.py lutpresets                # R4-4 第二部分：3/4-bit LUT 的 Phase A／Phase B（plan 7.2–7.3）
python3 scripts/noise_model.py selftest            # 內部一致性（含 p_acc 對暴力枚舉、R4-1 對 C++ 報表、R4-2b 的大小與成本、R4-3 的模型與引擎、R4-4 第二部分的 preset）
```

`eval` 的旗標會覆寫 preset；換了 accumulator（`--acc`、`--Q`、`--widths`、`--acc-base`、`--L`）而沒指定 automorphism gadget 時，aut 寬度等於 accumulator 寬度。`--p2-odd-ksaut`（P2 奇數層仍走 ksk_aut，多算一次 E_ksaut；C++ 的 `include/NoiseModel.h` 一律這樣算，所以 n=8192 要加這個旗標才和程式的報表一致）和 `--p2-k0-derived`（K_0 不儲存、用到時推出：每層 6 個單位，每個 2-bit 層少存 1 個 EncV、少 L 個乘加）是文件沒有預設的選項；`lut`、`twokey` 也接受 `--p2-k0-derived`。

## 模型（附錄公式）

```
γ²(w) = (4^w + 2)/12            ΔE_ep = N ς² Σ γ²(w_j)        E_ksaut = N ς² Σ γ²(w_aut,j)
E_ACC0 = 4Nv   E_ms = 1 + 16Nv   E_ks = n N ℓ_q γ²(log2 B_q) σ² + N 4^drop/12 · 16v     (v = σ² = 0.5)
paper     : E_out = (q/Q)² [E_ACC0 + h(ℓ_pos+1)ΔE_ep + h ℓ_pos E_ksaut] + E_ms + E_ks
corrected : E_out = (q/Q)² [E_ACC0 + h(ℓ_pos+1)ΔE_ep + E_ksaut]        + E_ms + E_ks
p2        : E_out = (q/Q)² [E_ACC0 + h(4a+b)ΔE_ep]                      + E_ms + E_ks,  (a, b) = divmod(ℓ_pos+1, 2)
p_fail = erfc((q/16 − 5/4) / sqrt(2 E_out))       （尾端用漸近展開，不會 underflow）
Cost   = [h n (ℓ_pos+1) L_Q + n + h (2^ℓ_pos − 1) L_aut] C_N + (N ℓ_q + 1) C_n,  C_k = k log2 k
```

ℓ_q 的算法和 C++ `helper::init_gadget` 相同：ℓ = ceil((bit_width(mod−1) − drop) / log2 B)。

P3-C（訊息在 Z_p、f_Q = 1 + 2p·f′）：和 f′ 有關的三項，把 Var(4f′_i) = 16v 換成 Var(2p·f′_i) = 4p²v：

```
E_ACC0 = p² N v    E_ms = 1 + 4p² N v    E_ks 的捨入項 = N 4^drop/12 · 4p² v      （p = 2 時就是上面的式子）
E_round = (q/2N)² h/12                     輸入相位捨入到 Z_2N 的誤差（論文模型沒有這一項）
LUT p_fail = erfc( (q/(4p)) / sqrt(2 (κ E_out + E_round)) )
```

P3-A（two-key）：bootstrap 的輸入先從 F 換到 f_s，多一項

```
V_2k = n · W · (σ_e² + 1/12)       W = Σ_l E[d_l²]；base 2 用 NAF digit，W 是置中均勻 x mod q 的平均 NAF weight（約 ℓ/3）
NAND：p_fail = erfc((q/16 − 5/4) / sqrt(2 (E_out + V_2k/4)))      LUT：分母的變異數加上 V_2k
```

1/12 是 switching key 的雜訊捨入成整數多出來的變異數：Var(round N(0, σ_e²)) = σ_e² + 1/12（σ_e ≥ 1 時相對誤差 ≤ 10^-8 [Exact]；R4 最後一步加進模型，之前只有 σ_e²）。由目標反推 σ_e 時用 σ_e = √(max(0, V/(nW) − 1/12))。

NAND 用 V_2k/4，是因為論文的公式把兩個輸入的和當成 4·E_out（每個輸出 q/16），獨立的 key switch 雜訊加在這個和上。base 2 不用一般的平衡 digit {−1, 0}：它的平均是 −1/2，乘上固定的 e_l 之後，每個係數會留下隨金鑰而定的偏移（單一金鑰下 RMS 可以差到 ±35%）。NAF 的 digit 在 {−1, 0, 1}、平均 0，W 也從 ℓ/2 降到約 ℓ/3。更大的 base 一樣有這個問題，而且最高位 digit 很不均勻（平均可到 −B/4），所以程式只用 base 2。

`twokey` 對每個 n、accumulator 組、blind rotation 和 h（論文的 h 與文件的 35／26／23），列出達到 2^-64 和 2^-100 時 σ_e 的上限、對應的 q/σ_e，以及文件的經驗法則（V_2k = 2·E_out）會得到的 p_fail。`delta` 欄是 rejection sampling 的 δ，h 變小時會變大；δ 超過 4 bit 時（n=2048、h=35），另外列一行 ℓ_pos + 1 的結果（C++ 用 `-DL_POS=` 設定）。

q/(4p) 是半個格子。κ 是下一次 bootstrap 的輸入由幾個輸出相加而成：輸出直接當輸入時 κ = 1，兩個輸出相加（例如 p = 4 時用 a + b 做二輸入閘）時 κ = 2。`lut` 對每個 n、accumulator 組（paper、VAR2／4／8）、blind rotation（P0 用修正版模型，P2 用 P2 模型並把奇數層的 E_ksaut 算一次，和 C++ 相同）和 p，列出目前 KS gadget 下的 σ 與 p_fail，以及達到 2^-64、2^-100 所需最短的 KS gadget，和它相對二元版本的每 message 成本。k = 1 那幾列用 NAND 的公式。

`-D` 給的是 Param.h 裡測試的 macro 名稱，不是 CMake 選項名稱：CMake 的 `-DKS_BQ=b -DKS_DROP=d` 對應 `eval` 的 `--Bq b --drop d`（或 `-D KS_BQ_OVERRIDE=b -D KS_DROP_OVERRIDE=d`，兩個都要給），`-DHAMMING=` 對應 `-D HAMMING_OVERRIDE=`，`-DL_POS=` 對應 `-D LPOS_OVERRIDE=`，`-DKS_QBITS=b` 對應 `-D KS_QBITS_OVERRIDE=b`（或 `--ks-qbits b`，見下面「R4-1」一節）。Param.h 沒用到的 `-D` 名稱會印出警告，不會生效。比對時不看 Param.h 的註解：R4-1 的註解提到 `KS_BQ`，所以這是必要的；以前只出現在註解裡的名稱（例如 `ACC_WIDTHS`）現在也會警告。

## R4 指令一覽

R4（第四輪）每一項用到哪些子指令和選項；細節在後面各節。

| 項目 | 一節 | 子指令和選項 |
| --- | --- | --- |
| 第 1 項：在升高的模數做 external KS | R4-1 | `eval`／`lut`／`twokey` 的 `--ks-qbits`；`estimator-inputs` 第 5 節 |
| 第 2 項：kernel 的乘加 | R4-2 b 部分 | `eval --kernels`（金鑰大小、MAC plan）、`--cost segments`、`--unit-costs` |
| 第 3 項：捨去最低位 digit、2/3-bit 混合層 | R4-3 Stack A | `eval`／`lut` 的 `--schedule`、`--acc-drop-bits`、`--blocks`；搜尋用 `schedule` |
| 第 4 項，不需要第 3 項的部分 | R4-4 | `accvar`、`--acc`、`--acc-q`、`--kappa`、`--qsigma-bits`、`twokey --h`／`--lpos`；`estimator-inputs` 第 6、7 節 |
| 第 4 項，需要第 3 項的部分 | R4-4 第二部分 | `lutpresets`、`twokey --schedule`、`schedule --acc-q`／`--qsigma-bits` |
| 多執行緒 | （C++，R4-5） | 沒有 Python 的子指令；`bitid.sh --cmake '-DTHREADS=4'` 的檢查見 `bitid.sh` 一節 |

成本和時間比值取決於單位成本的 preset（`--unit-costs`，預設 `hexl-vm`；另有 `kernels-vm` 等）。所以下面依 preset 而定的數字，都寫出用的是哪一組 preset。

## R4-1：在升高的模數 Q′ 做 external key switch（`--ks-qbits`）

對應 C++ 的 `-DTWO_KEY=ON -DKS_QBITS=b`：n 個 accumulator 從 Q 換到 Q′（取代原本的 Q → q），在 Q′ 用使用者的 dense 金鑰 F 做 external key switch（gadget (B′, ℓ′, drop′) 在 Q′ 上），再把 n-ring 的密文從 Q′ 換到 q。模型是 design_ks 3.1 的式子，兩個捨入項都用真正的變異數（含 /12，critique F8），算術和 `include/NoiseModel.h` 相同：

```
s = (q/Q′)²     fv = 4p²v     v_F = Var(F_i) = 1/2（--v-F）     ℓ′ = ceil((b − drop′) / log2 B′)
E_ms = s (1 + N fv)/12  +  n v_F/12                  E_ms1：Q → Q′ 的捨入乘 f_Q；E_ms2：Q′ → q 的捨入乘 F
E_ks = s [n N ℓ′ γ²(log2 B′) σ²  +  N 4^drop′/12 · fv]     KSK 雜訊項與捨去位元項，都縮放到 q
```

其他公式（三個雜訊模型、NAND 和 LUT 的 p_fail、V_2k、σ_e 的選法）照舊。沒有 `--ks-qbits` 時（`ks_qbits = 0`）走原本的式子，E_ms 仍是論文的 1 + N fv：`tables`、`eval`、`lut`、`twokey`、`search` 沒有新旗標時的輸出和 a5be0ac 逐字相同。唯一的例外是上一節最後說的：`-D` 的名稱只出現在 Param.h 的註解裡時（例如 `-D ACC_WIDTHS=5,5,5,5,5`，以前不會生效也沒有警告），現在會多印一行警告。

- **Q′ 和預設 gadget 只有一份。** 程式讀 `include/Param.h` 裡 `ks_mod_for_bits`、`ks_default_base`、`ks_default_drop` 三個函式的 `case <b>: return <value>;` 行，路徑相對於 script；`eval`、`lut`、`twokey`、`estimator-inputs`、`selftest` 的 `--param-h` 可以換成別的 Param.h。程式裡沒有第二份表。`Params` 多了 `ks_qbits`（預設 0）和 `v_F`（預設 0.5）；`Params.ks_mod` 是 q，或表裡的 Q′；ℓ_q 和 KSK 大小都在 `ks_mod` 上算。
- **限制**（Q′ 的條件和 `set_ks_modulus()` 相同；CMake 在 configure 時就拒絕 one key、表外的 b、Q′ ≤ q 和 `KS_PARAM=SHORT`，Q′ ≤ 2^30 和 Q′ ≡ 1 mod 2n 由表保證）：只能用在 two keys（`--two-key` 或 `--two-key-sigma`）；b 必須在表裡（22–30）；q < Q′ ≤ 2^30（例如 n=8192 不能用 b = 22）、Q′ ≡ 1 mod 2n；不能和 `--short-ks`、`-D KS_PARAM_SHORT` 一起用。違反時印一行錯誤、exit 2。Q′ 上的 gadget 超過 4 位時只印警告（CMake 會拒絕這種 gadget）。
- **和 CMake 選項的對應**（照著 C++ build 的旗標給，`eval` 就會印出同一份模型）：

| CMake | `eval` |
| --- | --- |
| `-DKS_QBITS=b` | `--ks-qbits b`；或 `--param-h` 加 `-D KS_QBITS_OVERRIDE=b` |
| `-DKS_BQ=B -DKS_DROP=d`（有 `KS_QBITS` 時是 Q′ 上的 gadget） | `--Bq B --drop d`。沒給時用 Param.h 的預設 gadget：`-D KS_QBITS_OVERRIDE=b` 沒有 `-D KS_BQ_OVERRIDE` 時，程式和 Param.h 一樣補上預設 gadget |
| `-DTWO_KEY=ON` | `--two-key`：σ_e 取這個 build 的模型（有 `--p2` 時是 P2 模型，否則是修正版；`--msg-bits` > 1 時用 LUT 公式）p_fail ≤ 2^-64 的最大值，和 C++ 的 `setup_two_key()` 相同；σ_e < 1 時報錯。有 `--ks-qbits` 而沒有 claim 時，和 CMake 一樣印出警告 |
| `-DTWO_KEY_SIGMA=s` | `--two-key-sigma s`（優先於 `--two-key`） |
| `-DP_FAIL_CLAIM=c` | `--p-fail-claim c`：`--two-key` 的目標改成 2^(c−2)（固定 2 bit 的餘裕），並印出模型對 c 和 c − 2 的比較，和 C++ 報表的 claim、claim margin 兩行相同 |
| `-DENABLE_P2=ON`、`-DMSG_BITS=k` | `--p2`（n=8192 再加 `--p2-odd-ksaut`）、`--msg-bits k` |

- **`eval` 的新列**（只在升高模式）：Q′、(q/Q′)²、E_ms1、E_ms2、E_ms、縮放後的 E_ks gadget 項和捨去位元項。有 two keys 時，升高模式或有 `--p-fail-claim` 時多一列「at sigma_e = 1」（σ_e 取下限 1 時的 p_fail，f_s 的 estimator 關卡就是在這裡跑）。`--json` 在升高模式多了 `params` 的 `ks_qbits`、`v_F`、`ks_mod`，以及每個模型的 `q_ks`、`ks_scale`、`E_ms1`、`E_ms2`、`log2_pfail_sigma_e_1`、`log2_pfail_lut_sigma_e_1`；有 `--p-fail-claim` 時多一個 `claim`。預設模式的 JSON 不變。`--v-F` 改 F 的變異數，只影響 E_ms2。
- **`lut --ks-qbits b`**：key switch 在 Q′（gadget 是 Param.h 的預設，或 `--Bq`／`--drop`），two keys，σ_e 取下限 1。沒給 `--n` 時，不能用這個 b 的 n（例如 n=8192 配 b = 22）印一行原因後略過；每個 n 都不能用時才報錯。搜尋的 gadget 是 base 2–1024、drop 0 到 b − 1、ℓ′ ≤ 4。`--targets` 換掉 2^-64、2^-100 這兩個目標；值有逗號時要寫成 `--targets=-122,-120`（argparse 會把 `-122,-120` 當成選項）。
- **`twokey --ks-qbits b`**：同樣的 key switch。σ_e 印到小數兩位，最後一欄是 σ_e = 1 時的 p_fail。`--Bq`／`--drop`、`--targets` 和略過 n 的規則和 `lut` 相同。
- `search` 沒有升高模式，external KS 仍在 q。`ks_front` 本身也適用於 Q′（傳入 bits(Q′) 和 base 2–1024；兩項都乘同一個 (q/Q′)²，所以前緣不變），只是 `search` 沒有這樣用。
- **`selftest` 新增的檢查：**
  - 表裡每個 Q′ 是質數、≡ 1 mod 2^14、bit_length(Q′−1) = b，而且是 2^b 以下最大的這種質數；用 CMake `param_h_case` 的 regex 讀 case 行，得到相同的值。
  - 預設 gadget 符合 w′ = ⌊(b−1)/3⌋、drop′ = b − 2w′，ℓ′ = 2。
  - `ks_qbits = 0` 時 `noise()` 的每一項都是原本的式子（v_F 不影響），`tables` 沒有 MISMATCH。
  - 三個 preset 的 σ、σ_e（2^-122）、σ_e = 1 時的 p_fail、E_ms1、E_ms2 和兩個 E_ks 項，和 C++ 報表的 `BITID` 值相對誤差 < 10^-9（實際 ≤ 2·10^-16）。印出的位數：σ 4496.4／8736.2／25644.8，σ_e 4.97／15.40／43.82（2^-122）和 7.14／16.95／46.25（2^-120），KSK 的位元組數。
  - `-D KS_QBITS_OVERRIDE` 的讀法（補上預設 gadget），以及 `check()` 的三種拒絕。

## R4-4：依訊息寬度的 accumulator 雜訊與 two-key 的下限（`accvar`、`--acc`、`--acc-q`、`--kappa`、`--qsigma-bits`）

對應 C++ 的 R4-4 第一部分（`docs/IMPROVEMENTS.md` 的 R4-4 一節；design_presets 2.7、3、4）：4b 讓 bsk／ksk_aut 的雜訊隨訊息寬度變寬，4c 給 two-key 的 σ_e 一個下限並換成較小的 h（GP25 的技術），4a 讓下一次 bootstrap 讀 κ 個 LUT 輸出的和。**這裡沒有任何安全估算**：ς² > 8 的 Q 是從 DvW 擬合外推的（實例 S5），σ_min = q/2^15 是 GP25 的水準，兩者都要等原版 estimator 跑完（`estimator-inputs` 第 6、7 節）。沒有本節的旗標時，`tables`、`eval`（含 `--json`）、`pacc`、`search`、`lut`、`twokey` 的輸出和 0ac7bfe（R4-2 b 部分的最後一個 commit）逐字相同，`estimator-inputs` 的前 5 節也不變（61 個指令逐 byte 比對 [M]；本節是在 29ddfcf 上寫的，當時和 29ddfcf 比，結果相同，兩者之間 R4-2 b 部分換過 `--cost segments` 的單位成本）；`selftest` 多了本節最後列的檢查。

- **規則（4b）。** accumulator 的金鑰是 f_Q = 1 + 2p·f′（p = 2^k，f′ 三元、變異數 1/2），所以 Var(f_Q) = 2p²：訊息 1／2／3／4 位元時是 8／32／128／512。雜訊不能比金鑰寬，ς² ≤ 2p²，DvW 的輸入 min(Var(f_Q), ς²) 就是 ς²（design_presets 3.1）。`Params.check()` 和 C++ 的 `gen_sk_key()` 一樣拒絕 ς² > 2p²，錯誤訊息寫明需要幾位元的訊息（例如 `--acc 64` 要 `--msg-bits 3`）；這條規則和 `--v` 無關（C++ 的 f′ 固定是三元）。NAND（p = 2）仍是 8，二元設定不受影響。
- **4b 的候選**（`P4B_CANDIDATES`，和 `P1_CANDIDATES` 分開放，所以 `tables` 不變；值和 `include/Param.h` 的 `ACC_PARAM_VAR16`…`VAR128` 相同，`selftest` 會比對）：

| ς² | 雜訊 | 最少訊息位元 | Q | log2 Q | 寬度（L = 4） | 狀態 |
| --- | --- | --- | --- | --- | --- | --- |
| 16 | CBD(32) | 2 | 52,746,241 | 25.653 | 7,7,6,6 | S5：外推、未估算 |
| 32 | CBD(64) | 2 | 106,524,673 | 26.667 | 7,7,7,6 | S5：外推、未估算 |
| 64 | CBD(128) | 3 | 203,274,241 | 27.599 | 7,7,7,7 | S5：外推、未估算；2^27.599 以下最大的這種質數（21Q < 2^32，plan C1），擬合的質數 209,651,713 在它之上 |
| 128 | CBD(256) | 3 | 403,150,849 | 28.587 | 8,7,7,7 | 實驗性：擬合的質數，不在 plan C1「≤ 2^27.6 的最大通過候選」這條規則內（規則的候選是 201,564,161） |

  每個 Q 都是 ≡ 1 mod 2048 的質數，寬度的和等於 bit_width(Q−1) [Exact]。除了 VAR64，Q 都是擬合邊界以下最大的這種質數。擬合：四個 P1 preset 上 (ln Q)² = A + B·ln ς² 的最小平方，A = 214.23106、B = 36.76747，四點的誤差（擬合減實際）+0.0003／−0.0029／+0.0047／−0.0020 bit [Exact 算術]；程式自己算 A、B（`acc_fit()`），不用設計文件四捨五入的 214.23／36.77（那會換掉三個擬合質數）。另一種外推（log2 Q 對 log2 ς² 線性，過 VAR4 和 VAR8，每倍 +1.109735 bit）在 ς² = 16／32／64／128 多 0.056／0.152／0.285／0.451 bit；設計取較低的擬合 [Mod]。這些都是外推 [Inf]，不是估算。
- **`accvar [--s2 16,32,64,128] [--json]`**（新指令）：印出擬合（A、B、四點誤差、線性形式的斜率）；每個 ς² 的雜訊、最少訊息位元、擬合和線性的 log2 Q、Param.h 的 preset；每個候選 Q（擬合質數、低 0.5 和 1 bit 的質數；ς² = 32 多列 108,986,369，ς² = 64 多列 preset 203,274,241）的 kernel 界限，都是 `include/kernels/Bounds.h` 的整數條件 [Exact]：
  - max_terms = ⌊(2^62 − 1 − Q)/(Q − 1)²⌋，`inner_product_lazy` 每次 reduce 前能累加的乘積數（超過就分段）：擬合質數 1,657／406／104／28，203,274,241 是 111；
  - `src_per_reduce` ≥ 4 和 ≥ 8 的最大 L（P2 的 2-bit 層、Stack A 的 3-bit 層不必原地 reduce），以及不 reduce 的推出 K_0 的最大 L（3LQ² + 3L(Q−1)² + Q < 2^62）；preset 用 L = 4，都在界限內，VAR128 的 3-bit 層（Stack A）要走分段路徑（L ≤ 3）；
  - U32 NTT（21Q < 2^32）；
  - S3b 的 `mac_plan()` 在 ifma 和 avx512 下、L = 4 平均寬度時每種層型的 block 組和 forward 模式：VAR16 在 ifma 是 IFMA52 CANON（avx512 是 U32 RAW），VAR32 是 U32 RAW，VAR64 是 U32（第一層和單步 RAW、中間層 TWO_Q，avx512 也一樣），VAR128 在 ifma 是 U32 TWO_Q、在 avx512 是 U32 RAW 加中間層 CANON（HEXL 的 NTT）。

  最後一行提醒：每個 Q 都要用原版 DvW estimator（β ≥ 335）和 Lattice Estimator（f′ 的 LWE view，λ ≥ 128）確認；plan C1 的規則是每個 ς² 取 ≤ 2^27.6 的最大通過候選。`--s2` 也接受 0.5／2／4／8（P1 的 preset，當對照）。
- **`eval` 的新旗標：**
  - `--acc 16|32|64|128`：設 Q、ς² 和寬度（和 P1 的 `--acc` 一樣）。
  - `--acc-q S2=Q`（可重複，例如 `--acc-q 64=209651713`，也就是 estimator 給的 Q）：把這個 ς² 的候選（或 `--param-h` preset）的 Q 換掉；原本的寬度蓋得住 bit_width(Q−1) 就不變，否則用同樣位數的平均寬度；aut 寬度照原規則跟著 accumulator。它在 `--s2` 等明確的覆寫之後才套用，所以查的是設定最後的 ς²（`ACC_NOISE` 設定變異數的 build 寫 `--s2 eta/2 --acc-q eta/2=Q`；R4-4 審查後的修正）。S2 不是候選的變異數、Q 不是 ≡ 1 mod 2N 的質數、設定的 ς² 沒有對應的項、和 `--Q` 一起給時，都印一行錯誤並 exit 2。
  - ς² > 8 時，WARNING 行之後多兩行。第一行是 `S5: accumulator noise variance s2 = 64 > 8 at Q = 203,274,241 (2^27.599): Q is extrapolated from the DvW fit, not estimated (estimator-inputs section 6)`；其他 (Q, ς²) 組合（例如 `--Q` 或 `--acc-q` 給的）寫 `this (Q, s2) pair is not covered by any estimate (S5), not estimated`，和 C++ 報表的 R1 行一致（C++ 只把 preset 自己的雜訊在 preset 的 Q 上標成 extrapolated；唯一的差別是一個人為的情況：用 `ACC_Q` 剛好給出另一個 4b 候選的 (Q, ς²) 時，C++ 寫 not estimated，這裡寫從擬合外推）；VAR128 再加一句實驗性的說明。第二行是 `accumulator noise rule: s2 = 64 <= Var(f_Q) = 2p^2 = 128 (p = 8); DvW input = s2`。`--json` 多一個 `"acc_rule": {"s2", "var_fQ", "dvw_input", "s5": true}`，只在 ς² > 8 時出現。
  - `--kappa K`（≥ 1，要 `--msg-bits` ≥ 2）：C++ 用 `LUT_KAPPA` 的地方都用 K，包括 `--two-key` 的目標、claim 兩行、「LUT log2 p_fail, two keys」那一列和它下面的「at sigma_e = 1」（JSON 的 `log2_pfail_lut_sigma_e_1`，對應 BITID `two_key.log2_pfail_sigma1`），以及 `two keys: sigma_e = ...` 那一行（多寫 `kappa = K`）。「LUT log2 p_fail」（κ = 1）和「sum of 2 outputs」（κ = 2）兩列不變；K 不是 1 或 2 時多一列「sum of K outputs」。`--json` 多 `"kappa"`，以及每個模型的 `log2_pfail_lut_kappa`。
  - `--qsigma-bits b`（8–22，要 `--two-key` 或 `--two-key-sigma`）：σ_min = max(1, q/2^b)，多印一行 `sigma_e floor: sigma_min = max(1, q/2^b) = X (TWO_KEY_QSIGMA_BITS=b); ...`，`--json` 多 `"two_key_floor": {"qsigma_bits", "sigma_min"}`。σ_e 低於 σ_min 時報錯並寫出兩個數字，順序和 C++ 的 `setup_two_key()` 相同：給定的 σ_e 太小；自動的 σ_e < 1（原本的訊息，再加上「the floor ... is not the cause」）；1 ≤ σ_auto < σ_min（這個設定在下限上達不到目標，f_s 的估算也要在 σ_min 跑；建議換空間較大的參數組、較弱的宣稱，或較大的 `--qsigma-bits`，也就是較低的下限 q/2^b，那時 f_s 的估算要在新的下限通過）。
- **CMake 與 `eval` 的對應**（照 C++ build 的旗標給，`eval` 就印出同一份模型；R4-1 一節的對應照舊）：

| CMake | `eval` |
| --- | --- |
| `-DACC_PARAM=VAR16`…`VAR128` | `--acc 16`…`128`；或 `--param-h include/Param.h -D ACC_PARAM_VAR16`…`VAR128` |
| `-DACC_Q=Q` | `--acc-q S2=Q`（S2 是這個 build 的 ς²），或 `--Q Q`；`--param-h` 時也可以 `-D ACC_Q_OVERRIDE=Q` |
| `-DACC_NOISE=CBD<eta>` | `--s2 eta/2`；`--param-h` 時也可以 `-D ACC_NOISE_KIND_OVERRIDE=2 -D ACC_NOISE_PARAM_OVERRIDE=eta` |
| `-DACC_WIDTHS=w` | `--widths w`，再加 `--aut-widths` 給 preset 的 aut 寬度：C++ 的 aut gadget 不跟著 `ACC_WIDTHS` 變（critique F4），有奇數層時（例如 n=8192）才有差 |
| `-DLUT_KAPPA=k` | `--kappa k` |
| `-DTWO_KEY_QSIGMA_BITS=b` | `--qsigma-bits b` |
| `-DHAMMING=h -DL_POS=l` | `--h h --lpos l`；或 `-D HAMMING_OVERRIDE=h -D LPOS_OVERRIDE=l` |

- **`lut --acc LIST`**：要列的 accumulator（逗號分隔的 ς²：0.5 = paper、2、4、8，以及 4b 的 16、32、64、128；預設 0.5,2,4,8，輸出不變）。列名是 `paper`、`VAR2`…`VAR128`。ς² > 2p² 的訊息寬度跳過，每個 accumulator 印一行說明（`VAR64 (s2 = 64) needs msg_bits >= 3: k = 1, 2 skipped`）。4b 的列用 msg_bits = 1 的同一組參數當成本基準（規則不允許那個設定，只拿來比成本），標頭會多一句說明。
- **`twokey` 的新旗標**：`--kappa K`（要 `--msg-bits` ≥ 2；σ_e 上限、經驗法則那一欄和 σ_e = 1 那一欄的 p_fail 都用 K）；`--qsigma-bits b`（多一欄 `sigma_min q/2^b`，低於它的 σ_e 標 `<floor`）；`--h H`（只列 h = H 的列，δ > 4 時照舊多一列 ℓ_pos + 1）；`--lpos L`（每一列都用 L，不再多列 ℓ_pos + 1）。檢查和 CMake 相同：H 在 [1, n]，L 在 1–13 且 2^L ≤ n。沒有這四個旗標時輸出不變（`--targets`、`--ks-qbits` 是 R4-1 就有的）。
- **`search` 仍然只算二元版本**：它的可行性用 NAND 的公式，所以 p = 2，`--acc 16`…`128` 會被拒絕（`search models the binary scheme (p = 2): s2 = 16 exceeds Var(f_Q) = 8; ...`），預設的選項仍只有 P1。
- **`estimator-inputs` 第 6、7 節**（接在第 5.4 節後面；`docs/estimator_inputs.md` 是開頭兩行註解加上這個指令的輸出，前 5 節不變）：
  - 第 6 節（4b，S5）：規則與 DvW 輸入；Q 是從擬合 (A, B) 外推、沒有估算；f′ 的 LWE view 是 DvW 沒有涵蓋的第二個實例（每一列 EncV 或 ksk_aut 都給一個以 f′ 為 secret、bsk 雜訊為 error 的 ring-LWE 樣本），任何 preset 都沒有跑過；plan C1 的決策規則和 VAR128 的例外。6.1 是 DvW：ς² = 16／32／64／128 的擬合、低 0.5、低 1 bit 的質數，加上 108,986,369 和 VAR64 的 preset 203,274,241（共 14 行）；6.2 是 Lattice Estimator 的 LWE view：secret `ND.CenteredBinomial(1)`，error 是各 preset 的雜訊（paper `ND.CenteredBinomial(1)`、VAR2 `ND.Uniform(-2, 2)`、VAR4 `ND.Uniform(-3, 3)`、VAR8 起 `ND.CenteredBinomial(2 s2)`），n = N = 1024，m = 2048 和 16384，VAR64 另外在擬合質數 209,651,713；6.3 是每一行的紀錄樣板。
  - 第 7 節（4c）：h = 35／26／23 的 f_s 在 σ_e = σ_min = q/2^15（28.88／57.75／176.00），也就是 `TWO_KEY_QSIGMA_BITS=15` 的 build 能挑的最小 σ_e。7.1 是 DvW（輸入 h/n，和 σ_e 無關）；7.2 是 K_0 單獨（m = n）和全部 L 個 K_l（m = L·n，L = 20／21／23）；7.3 的紀錄列是 ℓ_pos 7／8、9／10、10／11，δ = 9.444／0.506、1.453／0.021、2.071／0.045 [Exact]。`ND.SparseTernary` 和 C++ 取樣器的差異和第 2 節相同。
- **C++ 這邊的對應**：TEST 多了三個群組，排在 `seed` 之後：`p4b`（取樣器、規則、ς² > 8 的 build）、`p4c`（δ、σ_e 下限、κ）、`lut34`（p = 8、16 的端到端 LUT）。下面 `bitid.sh` 一節 `NTRU_TESTS` 的群組清單也列出它們。
- **`selftest` 新增的檢查：**
  - 擬合在四個 P1 點的誤差都 < 0.005 bit，A、B 到小數 4 位是 214.2311、36.7675。
  - 4b 候選：質數、≡ 1 mod 2048、bit_width(Q−1) = 26／27／28／29 = 寬度的和（L = 4 的平均寬度）、CBD 的 η = 2ς²；VAR16／32／128 的 Q = 擬合質數，VAR64 = 2^27.599 以下最大的質數 203,274,241，在 [2^26, ⌈2^32/21⌉ = 204,522,253) 內。
  - kernel 界限：max_terms 1,657／406／104／28（擬合質數）、111（203,274,241），以及 2-bit／3-bit 儲存的 L 和推出 K_0 的 L（和 S3a 的 `[p4b-bounds]` 門檻相同）。
  - `Params.check()`：ς² = 32 在 1 位元拒絕、2 位元接受；64 在 2 位元拒絕、3 位元接受；等號（8 在 1 位元、512 在 4 位元）接受。`P1_CANDIDATES` 和 P0-C 的原始 tuple 相同。
  - `include/Param.h` 的 `ACC_PARAM_VAR16`…`VAR128` 讀出來（Q、雜訊變異數、accumulator 和 aut 寬度）和 `P4B_CANDIDATES` 相同。
  - `--acc-q` 的解析、S5 那行的兩種寫法和 `acc_rule`。
  - δ 在 design_presets 4.4 的 10 個點（和 C++ `[p4c] delta` 測試用同一組數字），相對誤差 < 10^-12。
  - σ_min：q/2^15 = 28.875030517578125／57.750030517578125／176.000030517578125（n = 2048／4096／8192），b = 0 和 q/2^22 < 1 時是 1；`--kappa`、`--qsigma-bits` 的檢查。
  - κ 的恆等式：在 R4-1 的 n=2048 preset（bitid 的 `2048_kappa2` 那一列）、目標 −58，σ_e = 42.59（κ = 1）／18.97（κ = 2），σ(1)² − σ(2)² = E_out/(n·W) = 1454.354928（相對誤差 10^-9，design_presets 4.2）；NAND 不受 κ 影響 [Mod]。
  - design_presets 1.1 的參考值：2-bit 對等設定 2^-146.63／−124.74／−136.13，NAND 錨點 2^-78.35／−109.78／−105.41 [Mod]。
  - Phase A 的 σ（S1 的 C++ 報表印的模型值 [Mod]）：3-bit L5 (64,3,8) 在 2^26 是 1982.0、σ_e 10.99（−102，E2）；4-bit L8 (32,4,6) 在 2^26 是 780.2、4.51（−96）；(128,3,6) 在 2^27 是 851.5、3.46（−96，E3）。
  - 三個新 bitid 列（`2048_var64_lut3`、`2048_qsigma_h35`、`2048_kappa2`）的 C++ `BITID` 交叉檢查（`R4_4_CPP_CHECKS`）：`model.sigma`、`two_key.sigma_e`、`two_key.log2_pfail_sigma1`（`2048_qsigma_h35` 另有 `two_key.sigma_min`），用和那一列 CMake 旗標對應的 `eval` 旗標算，相對誤差 < 10^-9（目前是 0，逐位元相同）。
- **例子：**

```sh
python3 scripts/noise_model.py accvar                     # 擬合、候選 Q、kernel 界限、MAC plan（不是安全估算）
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_4096 -D ACC_PARAM_VAR64 \
        --p2 --msg-bits 3 --two-key --p-fail-claim -100 --ks-qbits 27 --Bq 64 --drop 9
        # 4b 的 B64 閘：σ 4566.8、σ_e 9.39、σ_e = 1 時 2^-112.85 [Mod]
python3 scripts/noise_model.py eval --acc 64 --msg-bits 3 --p2 --acc-q 64=209651713   # 改用 estimator 給的 Q
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR8 \
        --p2 --msg-bits 2 --two-key --p-fail-claim -56 --ks-qbits 26 --Bq 64 --drop 8 --kappa 2
        # bitid 的 2048_kappa2：σ_e 18.97，κ = 2 時 σ_e = 1 的 p_fail 2^-64.67 [Mod]
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR8 \
        -D HAMMING_OVERRIDE=35 -D LPOS_OVERRIDE=8 --p2 --p2-odd-ksaut --two-key --qsigma-bits 15 \
        --p-fail-claim -100 --ks-qbits 26
        # 4c 的 C2048 閘（bitid 的 2048_qsigma_h35）：σ 4312.0、σ_e 45.24 ≥ σ_min 28.88、δ 0.506 [Mod]
python3 scripts/noise_model.py lut --n 4096 --acc 8,64 --msg-bits 3,4 --ks-qbits 27 --targets=-100
python3 scripts/noise_model.py twokey --n 2048 --ks-qbits 26 --targets=-102 --h 35 --qsigma-bits 15
```

## R4-4 第二部分：3/4-bit LUT 的 preset 搜尋與 two-key 的 schedule（`lutpresets`、`twokey --schedule`、`schedule --acc-q`、`--qsigma-bits`）

對應 C++ 的 R4-4 第二部分（`docs/IMPROVEMENTS.md` 的 R4-4 第二部分；design_presets 2.3、2.5、2.7、4.2、4.3，plan 3.10、7.2–7.3）：第 4 項裡需要 Stack A（R4-3）的那一半。`lutpresets` 是 R4-3 的 schedule 搜尋（`search_schedules`）外面一層薄薄的包裝，印出每個項目組合最便宜的設定，以及寫在文件裡的 Phase A／Phase B 指令；`twokey` 多了 `--schedule`，`schedule` 多了 4b 的 Q（`--acc-q`）和 σ_e 的下限（`--qsigma-bits`）；搜尋結果的 cmake 行補上 VAR16–VAR128、`LUT_KAPPA` 和 `TWO_KEY_QSIGMA_BITS`。**這裡沒有任何安全估算**：Q′（`KS_QBITS`，實例 S4）、4b 的 Q（實例 S5）和 4c 的 σ_min 都是佔位的值，要等原版 estimator 跑完（`estimator-inputs` 第 5–7 節）；輸出照舊標 `[S5: extrapolated, not estimated]`，4c 的列是「候選，等 f_s 在 σ_min 的估算」。下面依單位成本算的數字都標 [Mod，8f34872 的 preset]（S3b 計時更新後的 `hexl-vm`、`kernels-vm`；之後更新單位成本時要重算，S4b 的 K = 8 成本進來後 `kernels-vm` 的數字也會變）；`selftest` 用凍結的設計期成本，不受影響。

沒有本節的旗標時，`tables`、`eval`（含 `--json`）、`pacc`、`search`、`estimator-inputs`、`lut`、`twokey` 的輸出和 18670d0（R4-3 和 R4-4 第一部分合併後的 base）逐字相同；`schedule` 只在三種列的 cmake 行或 σ_e 上限不同（都是補正）：用 `--kappa` ≠ 1 搜出的 LUT 列多 `-DLUT_KAPPA`（以前漏了，照那一行 build 出來的 σ_e 和列上的不同）；4b 的 (Q, ς²) 和以前沒有 CMake 雜訊名稱的 ς² 改印 CMake 能用的參數（以前是 `-DACC_NOISE=?(s2=...: no CMake noise)`）；有 1-bit 尾層、兩把鑰匙的均一列的 σ_e 上限（R11，見下）。`selftest` 多了本節最後列的檢查，`--help` 多了新的子指令和選項。證據 [M]：S5a 的 61 個預設指令、S4a 的三組旗標指令（26／26／45 個）和 S4a 的 12 個引擎點，在兩邊的 `git archive` 匯出各跑一次，共 510 個 `.out`／`.err`／`.rc` 檔逐 byte 比對，只有 5 個不同，都是上面說的：`selftest`（多 12 行）、主程式、`twokey` 和 `schedule` 的 `--help`，以及 `schedule --n 2048 --target -100 --kappa 2` 兩個 winner 的 cmake 行（多 `-DLUT_KAPPA=2`）；R11 和 4b 名稱的差別不在這些指令裡出現。

**`lutpresets`**

```
python3 scripts/noise_model.py lutpresets [--n 2048,4096,8192] [--cells 3:-100,4:-94,4:-100] [--items 1,3,4b]
    [--margin 2] [--kappa 1] [--s2 8,16,32,64] [--acc-q S2=Q ...] [--qbits 26,27,27] [--unit-costs NAME|FILE]
    [--blocks current|all] [--L 3,4,5,6,7,8] [--max-k 3] [--h H] [--lpos L] [--qsigma-bits 15] [--top 1]
    [--json] [--cmake]
```

- 每個 n、每一格（`--cells K:C`：訊息位元 K 和宣稱 C，對應 CMake 的 `MSG_BITS`、`P_FAIL_CLAIM`；預設是 design_presets 2.5 的三格 3:-100、4:-94、4:-100）的目標是 C − `--margin`（預設 2，C++ 的規則）。設計寫的 `--targets` 是宣稱值，而且三格不是交叉乘積，所以這裡叫 `--cells`。
- 每一格依序列出這些項目組合（`--items`，預設 `1,3,4b`；一定要有 1）：
  - `today`：VAR8、一把鑰匙、KS 在 q（任何 gadget，不限 KSK）、均一的精確排法（`ACC_WIDTHS=E<L>`，L ∈ `--L`）；可能是 unreachable。
  - `1`（**Phase A**）：VAR8、均一排法、兩把鑰匙在 σ_e = 1 可行、external KS 在 Q′（`--qbits`，預設 26／27／27，R4-1 的 preset）。
  - `1+3`（plan 7.2 的 fallback）：同上，加上 schedule（均一排法也一起比）。
  - `1+4b`、`1+3+4b`（**Phase B**）：`--s2`（預設 8,16,32,64，也就是 design_presets 2.3 的 {8, …, 2p²}；實驗性的 128 要列出才用）裡每個 ς² ≤ 2p² 各搜一次，Q 用 `--acc-q` 給的，否則用候選的；在最便宜的 0.5 % 以內取最小的 ς²，再取 KS 位數最少的（design_presets 2.3；Q′ 每個 n 固定）。選到 ς² = 8 時那一列就是沒有 4b 的那一列，印成 `= 1: 4b gives no gain (s2 = 8)`（n=2048 3-bit 就是這樣：VAR16 的 E5 ×4 和 Phase A 的 VAR8 E5 ×4 一樣貴）。表格下面每個 4b 組合印一行各個 ς² 相對最便宜的比值。
  - `--items` 有 `4c` 時，上面每個組合再加一個 `+4c`：h = `--h`（預設 35／26／23）、ℓ_pos = `--lpos`（預設參數組的）、兩把鑰匙在下限 σ_min = max(1, q/2^b) 可行（`--qsigma-bits b`，預設 15，GP25 的水準），cmake 行多 `-DHAMMING`、`-DTWO_KEY_QSIGMA_BITS`（和參數組不同時還有 `-DL_POS`）。3／4-bit 的格子沒有 4c 的列（design_presets 4.3：要 q/σ_e ≥ 2^17.1 以上），印 `none meets 2^T at sigma_e >= sigma_min`。沒有 4c 時給 `--h`、`--lpos`、`--qsigma-bits` 會報錯。
- 一次只用一組單位成本（`--unit-costs`，預設 `hexl-vm`，也就是預設 back end `KERNELS=HEXL` 的成本；S4 spec §3.K），`--blocks` 預設 `current`。用 `kernels-vm` 排序時另外跑一次（例如 `--unit-costs kernels-vm --blocks all`）。
- 欄位：項目、schedule（均一的列標 `(uniform)`）、ς² (Q)、KS (B,l,drop) 在 q 或 Q′、log2 p_fail（兩把鑰匙在 σ_e = 1；today 是一把鑰匙；有 4c 時欄名是 `@floor`，4c 的列在 σ_min）、σ_e 上限（目標下最大的 σ_e；4c 的列寫 `(>= σ_min)`）、µs／message、相對 2-bit 對等設定和相對 NAND（P2 VAR8 L4、preset 的 KS；design_presets 的「vs NAND」）的比值、BSK MiB（括號是 panel）、KSK MiB、金鑰合計 MiB（8-byte 的 BSK + KSK + 尾層的 ksk_aut；F → f_s 的切換金鑰不算）；有 4c 時多「vs paper h」（同樣的項目在論文的 h 下的成本比），4c 的列下面多一行 δ、σ_min 和 q/σ_e。每個 n 的標頭印 Q′ 和兩個參照的 µs。
- 每一格最後印 Phase A、Phase B（3／4-bit 的格子）和 4c 各列的 `cmake ... .` 行，`--cmake` 每一列都印。`--json` 是 `{"cost_set", "blocks", "margin", "kappa", "qbits", "s2", "acc_q", "items", "L", "max_k", "top", "fourc", "cells": [{"n", "msg_bits", "claim", "target", "references": {"parity_us", "nand_us"}, "rows": [...]}]}`；每一列是引擎的那一列（`search_schedules` 的欄位）加上 `items`、`phase`（`A`、`B`、`fallback`，只有 3／4-bit 的格子）、`rank`、`s2`、`Q`、`h`、`l_pos`、`vs_parity`、`vs_nand`、`ksk_aut_bytes`、`keys_bytes`、`keys_panel_bytes`，4b 的組合再加 `s2_candidates`（選到 ς² = 8 時加 `same_as`），4c 的列加 `sigma_min`、`qsigma_bits`、`delta_bits`、`log2_q_over_sigma_e`、`vs_paper_h`；沒有列的組合是 `"schedule": null` 和一個 `note`。`--top N` 每個組合列 N 列（4b 的組合列選到的 ς² 的 N 列）。
- 錯誤（一行訊息、exit 2）：`--cells` 不是 `K:C`、K 不在 1..9、C 不在 −999..−1、同一格兩次；`--s2` 不是 8 或 4b 候選的 ς²；`--acc-q` 的 ς² 不在 `--s2` 裡、Q 不是 ≡ 1 mod 2N 的質數；`--qbits` 不是三個 22..30 的整數，或 Q′ ≤ q；超過一組 `--unit-costs`；`--items` 沒有 1；`--margin` < 0；`--kappa` < 1，或每一格都是 NAND；`--n` 不是 2048／4096／8192；`--blocks` 不是 current／all。
- 預設的一次大約 1.5 秒 [M]（81 次引擎搜尋）。

預設輸出的 Phase B（1+3+4b，VAR64 = 203,274,241，KS 在 Q′；σ_e 上限在宣稱 − 2）[Mod，8f34872 的 preset]：

| 格子 | schedule | KS (B,l,drop) | σ_e = 1 的 log2 p_fail | σ_e 上限 | ×對等設定 hexl-vm／kernels-vm（`--blocks all`） | BSK MiB（panel）／KSK MiB |
| --- | --- | --- | --- | --- | --- | --- |
| n=2048 3-bit 2^-100 | `2/A5,3/A4,3/A4` | (64,3,8) | −107.38 | 4.99 | ×0.724／×0.728 | 40.97（20.48）／24 |
| n=2048 4-bit 2^-94 | `2/E5,3/A6,3/A6` | (32,4,6) | −99.12 | 2.24 | ×0.974／×0.944 | 64.69（32.34）／32 |
| n=2048 4-bit 2^-100 | `2/A6,3/A6,3/A6` | (32,4,6) | −111.51 | 3.34 | ×1.002／×0.979 | 64.69（32.34）／32 |
| n=4096 3-bit 2^-100 | `2/A4,3/A4,3/A4,2/A4` | (64,3,9) | −112.85 | 9.39 | ×0.698／×0.718 | 32.25（16.12）／48 |
| n=4096 4-bit 2^-94 | `2/A6,3/A5,3/A5,2/A6` | (32,4,7) | −97.20 | 2.00 | ×0.931／×0.925 | 46.25（23.12）／64 |
| n=4096 4-bit 2^-100 | `2/A5,3/A5,3/A6,2/A6` | (32,4,7) | −103.17 | 1.89 | ×0.943／×0.947 | 48.50（24.25）／64 |
| n=8192 3-bit 2^-100 | `2/A4,3/A4,3/A4,3/A4` | (64,3,9) | −119.50 | 24.05 | ×0.762／×0.733 | 31.08（15.54）／96 |
| n=8192 4-bit 2^-94 | `2/A6,3/A5,3/A5,3/A5` | (32,4,7) | −96.56 | 2.66 | ×0.976／×0.921 | 42.66（21.33）／128 |
| n=8192 4-bit 2^-100 | `2/E5,3/A5,3/A5,3/A6` | (32,4,7) | −104.44 | 4.91 | ×1.001／×0.934 | 45.70（22.85）／128 |

- n=2048 的 3-bit 列就是 `cmake -DPARAM=CONFIG_AMORTIZED_2048 -DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4 -DSELECTED_FUNC=BOOTSTRAP .`（bitid 的 `2048_lut3_B`）。
- `kernels-vm --blocks all` 只有 n=4096 4-bit 兩格選別的列（上表的 kernels-vm 比值是它自己選的列）：2^-94 是 `2/E5,3/A5,3/A6,2/E5`（2^-99.00、σ_e 2.89；它在 `hexl-vm` 下是第二名，只貴 ×1.0034，在模型 ±3 % 的精度內等價），2^-100 是 `2/A6,3/A5,3/A6,2/A5`。`--blocks current`（S4a 的程式：K = 8 和近似層走參照的 MAC）下 `kernels-vm` 的 winner 都是均一或精確 K = 4 的排法，所以文件的 Phase B 行用 `hexl-vm` 排。K = 8 的層在 S4b 量到 K8 的成本之前用 K = 4 的係數 [A]。
- 另外三個 `hexl-vm` 的第二名只貴 1.3–1.6 %（n=8192 4-bit 2^-94 `2/A5,3/A5,3/A5,3/A6` ×1.0130、n=4096 4-bit 2^-100 `2/A5,3/A6,3/A6,2/A5` ×1.0133、n=2048 4-bit 2^-100 `2/E6,3/A6,3/A6` ×1.0156），所以更新單位成本時要重跑 `lutpresets`，和文件的九行比對，有變的行重跑閘（`--top 2` 會列出第二名）。
- 用凍結的設計期成本（plan 的 `hexl-vm`），Phase B 和 Phase A（1）的 18 格（schedule、KS、p_fail、σ_e 上限、比值）都和 plan 7.2–7.3 相同，只有 σ_e 上限和 σ_e = 1 時的 p_fail 因為 V5 在小數第二位不同（例如 n=2048 3-bit 的 5.00 → 4.99、2^-107.40 → 2^-107.38 [Mod]）（`selftest` 檢查；plan W6 的驗收第 4 項）。用 8f34872 的 preset，Phase A 是 ×0.997／1.512／1.512、×0.998／1.344／1.344、×1.195／1.598／1.598（plan：×0.997／1.535／1.535、×0.999／1.358／1.358、×1.207／1.631／1.631）；n=8192 的 σ_e 上限 41.83／16.89／14.95（見下面 R11；V5 之前 16.90）[Mod]。

**重新推導（plan C20）。** Phase B 是搜尋的輸出，不是常數：estimator 定下 Q 之後重跑，

```sh
python3 scripts/noise_model.py lutpresets --acc-q 64=<estimator 給的 Q>      # 也可以 --acc-q 32=<Q> --acc-q 16=<Q>；G-S4 動了 Q′ 時加 --qbits b,b,b
python3 scripts/noise_model.py lutpresets --s2 16,32                         # VAR64 在 −1 bit 也沒通過時（plan 7.5）
```

在設計的擬合質數 209,651,713（`--acc-q 64=209651713`）下，搜尋給出 design_presets 2.3／2.5 的九格（中間層照引擎的順序寫，例如 `3/A5,3/A6`），其中四行（n=2048 的 4-bit 2^-94、n=4096 的兩個 4-bit、n=8192 的 4-bit 2^-100）和 203,274,241 的不同；`selftest` 用凍結的成本檢查這九格 [Mod]。所以 Phase B 的指令要等 estimator 的 Q 再定，之後改 Param.h 的 VAR16–VAR64、`P4B_CANDIDATES` 和閘（plan 8.1 第 3 項）。

**4c 配 Stack A（「1+3」）。** `lutpresets --items 1,3,4c --cells 1:-100,2:-100`（2^-120 那一列是 `--cells 2:-120`；h = 35／26／23、σ_min = q/2^15 = 28.88／57.75／176.00、k_0 = 2）的 `1+3+4c` 列 [Mod，8f34872 的 preset]：

| 列 | schedule | KS | σ_min 時的 log2 p_fail | σ_e 上限（q/σ_e） | ×NAND（2-bit：×對等設定） | 相對論文的 h | δ（bit） |
| --- | --- | --- | --- | --- | --- | --- | --- |
| n=2048 h=35 ℓ_pos=7 NAND 2^-100 | `2/A4,3/A4,3/A4` | (256,2,10) | −171.42 | 62.36（2^13.89） | ×0.634 | ×0.771 | 9.444 |
| n=2048 h=35 ℓ_pos=7 2-bit 2^-100 | `2/A5,3/A4,3/A4` | (64,3,8) | −109.05 | 30.94（2^14.90） | ×0.558 | ×0.820 | 9.444 |
| n=2048 h=35 ℓ_pos=7 2-bit 2^-120 | `2/A5,3/A4,3/A5` | (64,3,8) | −131.52 | 30.79（2^14.91） | ×0.602 | ×0.884 | 9.444 |
| n=4096 h=26 ℓ_pos=9 NAND | `2/A4,3/A4,3/A4,2/A4` | (256,2,11) | −159.57 | 92.36（2^14.32） | ×0.690 | ×0.821 | 1.453 |
| n=8192 h=23 ℓ_pos=10 NAND | `2/A4,3/A4,3/A4,3/A4` | (256,2,11) | −107.65 | 185.19（2^14.93） | ×0.680 | ×0.892 | 2.071 |

- n=8192 只有配 Stack A 才划算（只用第 1 項時 `1+4c` 是 ×1.069）；n=4096 的 2-bit 沒有好處（×1.31 以上）；3／4-bit 沒有 4c 的列。
- 第一層固定 k_0 = 2（critique feas §9 第 5 點），所以設計裡用 3-bit 第一層、不付 δ 的 ℓ_pos + 1 列幾乎沒有好處：n=2048 NAND ℓ_pos 8 `2/A4,3/A4,2/A4,2/A4` 61.10、相對論文的 h ×0.914（設計 ×0.84），`--items 1,3,4c --lpos 8` 會列出它。
- 這些都是候選，要等 f_s 在 σ_min 的估算（`estimator-inputs` 第 7 節）。

**`twokey --schedule S [--acc-drop-bits W]`**（design_presets 4.2）：P2 那幾列用這個 schedule（每層的模型，有尾層時 E_ksaut 算一次；沒標的層用每組 accumulator 的 gadget）。只有 ℓ_pos + 1 等於 schedule 位元數的列才有 P2 列（`--lpos L` 時是 L + 1），其他的 P2 列每列印一行 `R4-4: n=<n> <acc> h/l_pos <h>/<ℓ>: P2 left out: l_pos + 1 = <b>, the schedule has <s> bits`；`--acc-drop-bits W` 時最低位不是 W 位的組沒有 P2 列（和 `lut` 相同的說明）。σ_e 用 schedule 的每層模型算，P0 的列不變，標頭多一句說明。`--p2-k0-derived` 配近似或 3-bit 的層、一列都沒有、schedule 寫錯時報錯（exit 2）。沒有這兩個旗標時輸出不變。例子（`--targets` 一定要給：`twokey` 預設是 −64、−100）：

```sh
python3 scripts/noise_model.py twokey --n 2048 --msg-bits 1 --h 35 --lpos 7 --qsigma-bits 15 --ks-qbits 26 --targets=-102 --schedule 2/A4,3/A4,3/A4
        # VAR8 的 P2 列：σ_e 62.36（q/s = 2^13.89）≥ σ_min 28.88，和 lutpresets 的 1+3+4c 列相同 [Mod]
python3 scripts/noise_model.py twokey --n 8192 --msg-bits 1 --h 23 --lpos 10 --qsigma-bits 15 --ks-qbits 27 --targets=-102 --schedule 2/A4,3/A4,3/A4,3/A4
        # 185.19 ≥ 176.00（C8192 的閘）
python3 scripts/noise_model.py twokey --n 2048 --msg-bits 2 --h 35 --lpos 7 --qsigma-bits 15 --ks-qbits 26 --Bq 64 --drop 8 --targets=-102 --schedule 2/A5,3/A4,3/A4
        # 30.94 ≥ 28.88（C2048-2b 的閘）
```

**`schedule` 的新旗標：**
- `--acc-q S2=Q`（可重複）：和 `eval --acc-q` 同一個規則，在 `--s2` 之後套用（查的是設定自己的 ς²），兩個 gadget 各自蓋得住 bit_width(Q−1) 就不變，否則用同樣位數的平均寬度；明確的 `--widths`／`--aut-widths` 優先；和 `--Q` 一起給、ς² 沒有對應的項、Q 不是 ≡ 1 mod 2N 的質數時報錯。`--json` 多 `acc_q`。
- `--qsigma-bits b`（8..22，要 `--two-key`，不能和 `--sigma-floor` 一起用）：兩把鑰匙的列要在 σ_min = max(1, q/2^b) 達到目標，標頭寫 `two keys, feasible at the floor sigma_min = max(1, q/2^b) = X (TWO_KEY_QSIGMA_BITS=b)`，cmake 行多 `-DTWO_KEY_QSIGMA_BITS=b`，`--json` 多 `qsigma_bits`。
- `--acc` 的說明改成也列 4b 的 16、32、64、128（以前只寫 P1 的；搜尋本來就接受它們）。

```sh
python3 scripts/noise_model.py schedule --n 2048 --acc 64 --acc-q 64=209651713 --msg-bits 4 --claim -94 --two-key --ks-qbits 26 --unit-costs hexl-vm
        # winner 2/A5,3/A6,3/A6（資訊性的閘 I-B4fit 的指令）：-DACC_PARAM=VAR64 -DACC_Q=209651713 ...
python3 scripts/noise_model.py schedule --n 8192 --msg-bits 1 --claim -100 --two-key --qsigma-bits 15 --h 23 --lpos 10 --ks-qbits 27 --unit-costs hexl-vm
        # winner 2/A4,3/A4,3/A4,3/A4，σ_e 上限 185.19：C8192 的指令
```

**cmake 行（`cmake_args`）的補齊**（S4a merge_notes 第 2 節第 6 項留給這一步的部分）：
- accumulator 先找 P1 的 preset（(Q, ς²) 完全相同；以前的行不變），再依 ς² 找 4b 的候選：`-DACC_PARAM=VAR<ς²>`，Q 不是候選的時（`--acc-q`、`--Q`）再加 `-DACC_Q=<Q>`（CMake 用 preset 的雜訊和寬度、換成這個 Q）；寬度和候選不同時加 `-DACC_WIDTHS`／`-DAUT_WIDTHS`。以前 VAR64 的列印成 `-DACC_Q=203274241 -DACC_NOISE=?(s2=64: no CMake noise)`，CMake 不能用。
- 其他的 ς² 用 CMake 的雜訊名稱（`cmake_noise_name`）：`TERNARY`（0.5），再來是 `CBD<η>`（η = 2ς²，1..1024），再來是 `UNIFORM<B>`（B(B+1)/3 = ς²，B 是 1..9999）；順序和以前相同，所以以前的每一行不變（ς² = 2 仍是 `CBD4`，不是 `UNIFORM2`）。`UNIFORM` 只出現在沒有 CBD 的變異數：B ≡ 1 mod 3（例如 `UNIFORM10` = 110/3）或 ς² > 512（例如 `UNIFORM42` = 602）；都沒有時照舊印 `?(s2=...: no CMake noise)`。
- 新的兩個參數：`kappa`（≠ 1 且訊息位元 ≥ 2 時加 `-DLUT_KAPPA=<k>`）和 `qsigma_bits`（加 `-DTWO_KEY_QSIGMA_BITS=<b>`，只能和兩把鑰匙一起），都放在兩把鑰匙的參數之後。`search_schedules` 多一個 `qsigma_bits` 參數，和 `claim` 一樣只影響 cmake 行（搜尋本身用 `sigma_floor`）。所以 `schedule --kappa 2` 的列現在有 `-DLUT_KAPPA=2`（以前沒有，照那一行 build 出來的 σ_e 和列上的不同）。

**σ_e 上限的修正（R11）。** 引擎的 σ_e 上限（`_sigma_e_max`）以前用 `noise(..., "p2")`，沒有 `odd_ksaut=True`，所以有 1-bit 尾層的均一列（n=8192 今天的排法）少算一次 E_ksaut，σ_e 上限偏大：n=8192 Phase A 是 42.02／17.37／15.48，C++ 的模型（S5a 的 R1c／R2c 報表 [M-prev]）是 41.83／16.90，4-bit 2^-100 是 14.95 [Mod]（V5 之後兩邊都是 41.83／16.89／14.95）。現在和那一列自己的 p_fail、C++ 一樣算一次；schedule 的列本來就自己算尾層，不變。`schedule` 的輸出只有這種列的 σ_e 上限（以及依它印出的 `-DTWO_KEY_SIGMA=`）會變。

**`eval`、`lut` 的 Phase B 例子**（R4-3 的 `--schedule` 和 R4-4 第一部分的 `--acc`、`--acc-q`、`--kappa`、`--qsigma-bits` 可以一起用）：

```sh
python3 scripts/noise_model.py eval --param-h include/Param.h --config CONFIG_AMORTIZED_2048 -D ACC_PARAM_VAR64 \
        --p2 --msg-bits 3 --two-key --p-fail-claim -100 --ks-qbits 26 --Bq 64 --drop 8 --schedule 2/A5,3/A4,3/A4
        # B3-2048 的閘：每層的表、σ 2,293.9、σ_e 4.99、σ_e = 1 時 2^-107.38 [Mod]
python3 scripts/noise_model.py eval --acc 64 --acc-q 64=209651713 --msg-bits 3 --p2 --schedule 2/A5,3/A4,3/A4
        # schedule 在 estimator 的 Q 上解析（每層的 gadget 在那個 Q 平衡）
python3 scripts/noise_model.py lut --n 2048 --acc 64 --msg-bits 3 --schedule 2/A5,3/A4,3/A4 --ks-qbits 26 --targets=-102
```

**`selftest` 新增的檢查**（`selftest_r4_4b`，用凍結的設計期成本）：
- `lutpresets` 的 Phase B 和 Phase A 在 18 格都和 plan 7.2–7.3 相同（schedule、KS、相對對等設定的比值到小數三位；σ_e = 1 的 p_fail 和 σ_e 上限在 V5 之後只在小數第二位不同；n=8192 Phase A 的 σ_e 41.83／16.89／14.95）。
- `--acc-q 64=209651713` 時是 design_presets 2.3／2.5 的九格，四行和 203,274,241 的不同（C20）。
- today、1+3、1+4b 的六格（today n=4096 3-bit E7 ×5 (2,18,3) 2^-104.97 ×1.367、KSK 288 MiB；n=8192 E5 ×5 + 1/E5 (4,9,5) 2^-131.01 ×1.216；n=2048 unreachable；1+3 n=2048 3-bit 2/E5,3/A5,3/A5；1+4b n=2048 3-bit 選 VAR8，n=4096 3-bit 選 VAR64 E4 ×5 ×0.819，n=4096 4-bit 2^-94 選 VAR16 E6 ×5 ×1.179：VAR32／VAR64 便宜 0.06 %，0.5 % 的規則留 VAR16）。
- 4c 的四列（`1+3+4c`：σ_e 62.36／30.94／92.36／185.19、相對論文的 h ×0.769／×0.821／×0.820／×0.891、δ）。
- 4b 的選擇：預設時九格都選 VAR64；列出 128 時 VAR128 在 9 格裡有 7 格更便宜（n=4096、8192 的 3-bit 一樣貴，0.5 % 的規則留 VAR64），所以預設不含它。
- cmake 行的字串（上面的 Phase B 行、`-DACC_PARAM=VAR64 -DACC_Q=209651713`、`-DLUT_KAPPA=2`、C8192 的 `-DTWO_KEY_QSIGMA_BITS=15`、`CBD96`、`UNIFORM10`，以及每個 CBD 和 UNIFORM 名稱）。
- R11：n=8192 Phase A 4-bit 2^-94 的 σ_e 上限 16.894（V5 之前 16.896）；schedule 列的 σ_e 不變。
- `twokey --schedule` 的 n=2048 例子（62.36）和沒有 `--lpos` 時的說明行。
- 指令從頭到尾跑一次（文字和 `--json`），以及 `lutpresets`、`twokey --schedule`、`schedule --acc-q`／`--qsigma-bits` 的 34 種錯誤輸入（都是 exit 2）。

## R4-2 b 部分：kernel 存的金鑰大小、MAC plan、分段成本模型（`--kernels`、`--cost segments`、`--unit-costs`）

對應 C++ 的 kernel back end（`docs/IMPROVEMENTS.md` 第 3 節 R4-2 b 部分；design_kernels 12、design_stacka 4.4）。沒有這三個旗標時，`eval`（含 `--json`）、`tables`、`pacc`、`search`、`estimator-inputs`、`lut`、`twokey` 的輸出和 f6a6426 逐字相同（R4-4 之後 `estimator-inputs` 多了第 6、7 節，f6a6426 的輸出是新輸出的前綴；R4-4 的旗標見上一節）；`selftest` 多了本節最後列的檢查。

**`--kernels hexl|panel32`：BSK 實際存的大小。**
- `hexl`（預設）：每個金鑰都是 8-byte 的 `Poly` 列，就是原本的「BSK MiB (raw words)」，也是 C++ 的 `BITID size.bsk_bytes`。後者由參數算出，每個 back end 都相同，所以 R4-2 b 部分沒有新增也沒有改動任何 `BITID` 行。
- `panel32`：kernel 的 back end（ifma、avx512、scalar）把 P2 的 one-hot 和合併金鑰打包成 32-bit 的 panel（`kern::KeyPanel`，每個值都 < Q < 2^32），這一部分減半。奇數 1-bit 層的金鑰（`p2_last`）和 P0 路徑的金鑰（`bsk_sgn`、`bsk_pos`，也就是 legacy、p0a 兩欄；`ksk_aut`）在每個 back end 都還是 8-byte 列（single block 直接讀 `Poly` 列），所以有奇數層時不是剛好一半。
- 輸出：counts 表多一列 `BSK MiB as stored (--kernels panel32)`，表下多一行說明，加 `--p2` 時再印 P2 BSK 的位元組數；`--json` 多 `"kernels": "panel32"` 和 `sizes_mib.bsk_stored`。
- 程式：`bsk_bytes(p, scheme, k0_derived=False, word_bytes=8)`；`word_bytes=4` 是 panel 的大小，只改 2-bit 層那一部分。
- 數字：n=2048 對等設定（VAR8 L5 + KS(4,8,4)）48.52 → 24.26 MiB（50,872,320 → 25,436,160 byte）；n=8192 對等設定（L4 + KS(8,6,5)）28.44 → 14.625 MiB（29,818,880 → 15,335,424 byte）。14.625 剛好在兩個百分位的中間，`%.2f` 在 Python 和 C 都印 14.62（取偶數）；設計文件的 14.22 假設 `p2_last` 也打包。
- 這是模型算的大小；C++ 報表的 sizes 行和 `measure_amortized` 印實際存的位元組數，兩邊要一致。

**MAC plan：`mac_plan(p, backend, k0_derived=False)`。** 每種 P2 層型用哪一組 block、讀的 digit 列用哪個 forward 輸出模式。規則和 C++ 的 `kern::plan_mac` 相同：依 back end 的順序找 block 組（ifma：IFMA52，再 U32，都配 Split52；avx512：U32 配 DoubleMullo；scalar：SCALAR），每一組從最寬鬆的模式（RAW、TWO_Q、CANON）試起，取第一個讓每個乘積和每個和都在上限內的組合（`block_bounds_ok`：和 `include/kernels/Bounds.h`、`kern::block_verdicts` 相同的整數不等式）。都不成立時用參照的程式（HELPER，digit 列 CANON）；`hexl` 每種層型都是 HELPER。
- 層型：`first`（第一層，split block，K = 4、D = L_Q）、`middle`（m ≥ 1 的 2-bit 層，scatter，K_0 存的或推出的）、`odd`（奇數 1-bit 層，single 加加數）、`aut`（奇數層的 ksk_aut 步驟，single）。single 用最長的 gadget D = max(L_Q, L_aut) 檢查；2-bit 層另外檢查 seam（fix-up 用 `LazyReducer` 加 head 和 tail：輸出 < 2^62）。
- digit 列的上限 A（以 Q 為單位）：NTT engine（ifma 的 IFMA52、avx512 的 U32；要 21Q < 2^β，β = 52／32）給 RAW 21、TWO_Q 2、CANON 1；HEXL 的 NTT（scalar，或 engine 在這個 Q 被拒絕）給 RAW 4（HEXL 的 output factor 4）和 CANON。
- 結果（`selftest` 檢查）：

| Q | 設定 | ifma | avx512 |
| --- | --- | --- | --- |
| 925,697（論文），L5；L7 列 3,3,3,3,3,3,2 | | IFMA52 RAW | |
| 25,417,729（VAR8，2^24.6），L4／L5 | 對等設定、preset | 每種層型 IFMA52 TWO_Q（K_0 推出時也是） | U32 RAW |
| 108,986,369（2^26.7），7,7,7,6 | critique F3 | U32 RAW；K_0 推出時 middle U32 TWO_Q（RAW 的輸出 ≥ 2^62） | |
| 203,274,241，7,7,7,7 | U32 的邊界 | first U32 RAW、middle U32 TWO_Q（RAW 的 scatter ≥ 2^63） | |
| 300,000,001，7,7,7,7 | | | 21Q ≥ 2^32：HEXL 的 NTT；first U32 RAW（A = 4）、middle U32 CANON |

- 邊界：IFMA52 的 RAW 到 Q = 14,644,354（2^23.8）、TWO_Q 到 47,453,132（2^25.5）、CANON 到 2^26 − 1，之後是 U32；U32 RAW 的運算元到 204,522,252（21Q ≤ 2^32）。
- 這是模型。C++ 的 plan 印在報表的 `kernels:` 行，兩邊應該一致；不一致時以 C++ 為準，這裡跟著改。

**分段成本模型：`cost_segments(p, scheme, unit_costs, k0_derived=False)`。** 每個 message 的時間（µs），拆成 profile 報表的段：transforms、MAC、decomposition、move、fixed、external KS，以及 total。這是和 Stack A（item 3）共用的函式（design_stacka 4.4；Stack A 會把它擴到 k = 3／4 的層）；現在只定義 P2（`scheme="p2"`）、N = 1024。只算 transform、以 C_N 為單位的 `cost_terms`（`tables` 用它）不變。

```
每個金鑰係數、每個 source：
  2-bit 層（K = 4、L = L_Q 列）：L c_tr + c_dec + c_move  + K′ L c_mac，第一層再加 K c_mono   （K′ = 3：K_0 推出）
  奇數 1-bit 層：               L c_tr + c_dec + c_move1 + L c_mac1
每個 message：h × 上面的和
  + 奇數層的 ksk_aut 步驟：每個 message h 2^(ℓ_pos−1)/n 次，每次 L_aut c_tr + c_dec + c_move + L_aut c_mac1
  + c_fixed(n) + ℓ_q c_ks(n)          （升高模式的 ℓ_q 是 Q′ 上的 ℓ′）
```

- c_tr 依那種層型的 forward 模式取值，c_mac、c_mono、c_mac1 依它的 MAC 路徑取值（上面的 plan，用這組單位成本的 back end）。和 `macs_per_msg` 一樣，不算第一層繞回的 source 的合併金鑰乘積（每個金鑰係數 2L 個）。每個單位的成本固定不變是假設 [A]；D 不在 2..8 時 block 跑通用的 body（較慢），模型不反映。c_tr 依實際跑的 NTT 取值（R4 最後一步，S5m-R1）：back end 是 ifma 或 avx512、而且它的 NTT engine 在這個 Q 能用（21Q < 2^β，β = 52／32）時，用這組單位成本 c_tr 的 RAW、TWO_Q、CANON（engine 的價錢）；engine 在這個 Q 被拒絕時（例如 avx512 在 VAR128 的 Q = 403,150,849：21Q ≥ 2^32），C++ 改用 HEXL 的 NTT（`kernels:` 行寫 `NTT HEXL (U32 engine refused ...)`），模型也改用這組的 `HEXL/RAW`、`HEXL/CANON`（HEXL 的 NTT 每次 transform 的 µs）。沒有這兩個值（或 c_tr 只給一個數）的單位成本組在這種 Q 會被拒絕，`eval --cost segments` 和 `schedule` 都一樣，錯誤訊息寫出要補哪一個值。不管那一層的 MAC 路徑是什麼（走參考 body 的 HELPER 層、尾層和它的 ksk_aut 步驟也一樣），每一個 c_tr 都經過同一個函式 `_unit_tr`。這時 `eval --cost segments` 那組成本的 plan 行寫出 `NTT HEXL (U32 engine refused at Q = ...: 21 Q >= 2^32; c_tr HEXL/RAW, HEXL/CANON)`，`--json` 的那組成本多一個 `"ntt"` 鍵，`schedule` 的 cost set 行也會寫。hexl 和 scalar 一直跑 HEXL 的 NTT，它們的 RAW、CANON 就是 HEXL 的價錢。兩個 preset 不受影響：`hexl-vm` 的 back end 是 hexl，`kernels-vm` 是 ifma（IFMA52 engine 在 21Q < 2^52 時都能用）。R4-2 a 部分在 VAR8 的 Q 量到沒有 IFMA 時 U32 engine 約是 HEXL 的 ×0.70 [M]，所以修正前這種 Q 的 transform 約被低估 1.4 倍 [Inf]：S45 驗證的 review 用 ×0.70 的假設組算出 VAR128 的總和低 13.6–20.4 % [Mod]，引擎選出的第一名也會換。
- 單位成本的鍵（design_stacka 4.4 的鍵；µs）：

| 鍵 | 一個單位 | 可以分開給的值 | profile 報表裡的段 |
| --- | --- | --- | --- |
| `c_tr` | 一次 N 點 transform（forward 或 inverse） | forward 模式：`RAW`、`TWO_Q`、`CANON`；engine 在這個 Q 被拒絕、改跑 HEXL 的 NTT 時：`HEXL/RAW`、`HEXL/CANON` | transform |
| `c_mac` | 2-bit 層一個長度 N 的金鑰列 × 運算元列（含它分攤的取模） | MAC 路徑：`IFMA52`、`U32`、`SCALAR`、`HELPER` | pointwise mult-acc |
| `c_dec` | 一次 gadget 分解 | — | digit decomposition |
| `c_move` | 2-bit 層一個 source 的移動（旋轉、automorphism、單項式、複製） | — | rotation / move |
| `c_mono` | 第一層的一個單項式乘積（每個 source K 個） | MAC 路徑 | pointwise mult-acc |
| `c_mac1` | single key 的一個乘積（奇數層和它的 ksk_aut 步驟） | MAC 路徑 | pointwise mult-acc |
| `c_move1` | 奇數層一個 source 的移動（acc_{j−rot} − acc_j） | — | rotation / move |
| `c_fixed` | 每個 message 在各層之外的時間（最後的 inverse、modulus switch、轉換、迴圈），不含 external KS 的 digit | n | 其餘 |
| `c_ks` | external KS 的一個 digit（每個 message） | n | extKS（by stage） |

- Preset（`UNIT_COSTS`）：R4-2 b 部分的計時階段（8f34872）已經用它量的 ABAB profile（b5047b3 上 n=2048 對等設定的列，20 對，每個次數取中位數 [M]）依次數推出每個單位的成本，換掉第一輪的兩組；`selftest` 檢查兩組重現 profile 的各段時間（`_R4_2B_PROFILE`）。現在的值：`hexl-vm` 是 c_tr 1.741、c_mac 0.2494、c_dec 0.9075、c_move 0.3255、c_mono 0.5291 µs [M]（c_mac1 0.3338、c_move1 1.317 和 n = 4096／8192 的 c_fixed 是第一輪的值換算的，c_ks 2.0／2.0／3.5 是第一輪的值 [A]）；`kernels-vm` 是 c_tr RAW 1.602／TWO_Q 1.662／CANON 1.689、c_mac IFMA52 0.06072／U32 0.08791／HELPER 0.2494、c_mono IFMA52 0.206／U32 0.2459、c_dec 0.8905、c_move 0.3035 µs [M]。R4-3 b 部分在 `kernels-vm` 加了 K = 8 層用的 c_mac：`IFMA52/K8` 0.04929、`U32/K8` 0.07319 µs [M, A]。它們由 S4b 計時的 MAC 段比值推出（`_R4_3B_MAC_RATIO`：IFMA52 0.22695、U32 0.32327 [M]），`selftest` 檢查這兩個值能由比值重算出來（差 < 5×10^-6）。每個值的來源見 `noise_model.py` 的 `UNIT_COSTS` 標籤。下面兩項是第一輪的值，留在 `selftest` 凍結的設計期成本裡；R4-3 一節標「b5047b3 的 preset，S3b 計時更新前」的數字用的就是它們：
  - `hexl-vm`（back end hexl）：design_stacka 4.4 的值，第一輪 P2-VAR8 的 profile（開發 VM），在 R4-5 把工作區對齊到 64 byte 之前量的（pre-alignment；對齊之後 VM 上快約 ×1.15）[M-prev]：c_tr 2.079、c_mac = c_mono 0.2988、c_dec 0.822、c_move 0.309、c_mac1 0.40、c_move1 1.25；c_ks 2.0／2.0／3.5，c_fixed 74.457／73.565／88.014（n = 2048／4096／8192）。design_stacka 的 c_fixed(n) 是在 ℓ_q0 = 7／8／4 量的 88.457／89.565／102.014，這裡扣掉 ℓ_q0·c_ks，總和相同。n=2048 P2-VAR8 L4 算出 2761.5 µs，第一輪量到 2761.6（c_fixed 就是用它推出的）。
  - `kernels-vm`（back end ifma）[Mod]：第一輪的值乘上係數。transform：CANON ×0.97、TWO_Q ×0.95、RAW ×0.91（in situ 量的，`docs/IMPROVEMENTS.md` R4-2 第一部分的「VM 計時」[M]；不是設計熱微基準的 ×0.87–0.91）。乘加：2-bit 層 IFMA52 ×0.235、U32 ×0.305，single key 和單項式 ×0.45／×0.51，都是 design_kernels 9.1 範圍的中點，熱的微基準（R4-2 b 部分「In situ 的乘加」：中間層的 block 在 in situ 是參照的 ×0.275／×0.402）。move ×0.9（design_stacka 4.4 [A]）。HELPER、分解、c_move1、c_fixed、c_ks ×1。結果：三個對等設定 ×0.711／×0.712／×0.747，三個 preset ×0.715／×0.717／×0.746（n = 2048／4096／8192）[Mod]。
- `eval --p2 --cost segments [--unit-costs X ...]`：取代原本以 C_N 為單位的成本表。印一張每段一列、每組單位成本一欄的表，最後一列是和第一組的比值；表下每組一行，寫出 back end、每種層型的 MAC 路徑和 forward 模式、這組的來源說明。`--unit-costs` 可以重複，預設 `hexl-vm` 和 `kernels-vm`；只能和 `--cost segments` 一起用，`--cost segments` 要 `--p2`。`--json` 多一個 `cost_segments` 陣列（每組：`name`、`backend`、`label`、`plan`、`segments_us`）。
- `--unit-costs FILE.json`：一個 JSON 物件，例如

```json
{"_comment": "c8a.xlarge, NTRU_KERNELS=auto, profile build at commit X, n=2048 parity row",
 "name": "c8a-auto", "label": "c8a.xlarge, auto (ifma), profile [M]", "backend": "ifma",
 "c_tr": {"TWO_Q": 1.1}, "c_mac": {"IFMA52": 0.08}, "c_mono": {"IFMA52": 0.08}, "c_dec": 0.6, "c_move": 0.2,
 "base": "kernels-vm", "c_fixed": {"2048": 50.0}, "c_ks": {"2048": 5.0}}
```

  - 每個鍵都要給，或用 `"base"` 指定一個 preset 補上沒給的鍵（上例的 c_mac1、c_move1 和其他模式、其他 n 的值）。`"backend"`（hexl、scalar、avx512、ifma；預設 hexl，用 `"base"` 時是那個 preset 的）是量的時候的 back end，決定每種層型取哪個變體；`"name"` 預設檔名，`"label"` 預設路徑；`_` 開頭的鍵是註解；依 n 給的鍵用字串（`"2048"`）。
  - 鍵、值或變體名稱不對，plan 需要的變體沒給（例如 Q ≥ 2^26 要 `U32`），這個 n 沒有 c_fixed，N ≠ 1024 時：印一行錯誤，exit 2。
- 從 profile 報表推出單位成本（給 c8a 的 JSON；`ENABLE_PROFILE` 的 n=2048 對等設定 build，同一個 binary 分別在 `NTRU_KERNELS=hexl` 和 `auto` 下跑）：
  - 「one main-loop external product (sign or cmux), timed part」那幾行是每個 source、每一層的平均：c_tr = 它的 transform ÷ 每個 external product 的 transform 數（L_Q）；c_dec = decomposition；c_move = move；c_mac = mult-acc ÷ 每個 external product 的乘積數（acc 的 sign 和 cmux 兩列的 mult-acc ÷ external product 數；c_mono 取同一個值）。
  - c_ks = by stage 的 extKS ÷ ℓ_q；c_fixed = total − timed part × 每個 message 的 external product 數 − extKS。
  - c_mac1、c_move1 只有有奇數層的設定（n=8192）才量得到，其他時候用 preset 的值（`"base"`）。forward 模式看 `kernels:` 行；只量到一種模式時，`c_tr` 只給那一個（或直接給一個數）。
- **`selftest` 新增的檢查：**
  - `bsk_bytes`：6acfae1 的 bitid golden（`S3a_6acfae1.txt`）裡 `2048_parity`、`8192_parity`、`2048_var8_p2_k0`、`8192_var8_p2_k0` 的 `BITID size.bsk_bytes` 和 8-byte 的大小逐 byte 相同，panel 的大小 25,436,160、15,335,424、17,334,272、13,205,504 byte；48.52 → 24.26 MiB、28.44 → 14.625 MiB；P0 路徑的金鑰不受 `word_bytes` 影響；拒絕 `word_bytes` 2 和不認得的 scheme。
  - `mac_plan`：上表每一格；IFMA52 的三個模式和 U32 運算元的邊界（邊界上成立、外一步不成立）。
  - `cost_segments`：`hexl-vm` 和 design_stacka 4.4 的式子（照它的原型逐項寫出來）在 12 個設定上相同（相對差 < 10^-12）；n=2048 P2-VAR8 L4 的 2761.5 對第一輪的 2761.6；每段和次數一致（transforms = 主迴圈 transform 數 × c_tr 等，K_0 存的和推出的）；`kernels-vm` 在對等設定的 transform 是 ×0.95；每個 preset 經過 JSON 之後算出相同的成本，`"base"` 有效；不合法的輸入都被拒絕。

## R4-3 Stack A：P2 schedule 的模型、計數、成本與搜尋（`--schedule`、`--acc-drop-bits`、`--blocks`、`schedule`）

對應 C++ 的 `-DP2_SCHEDULE=...` 和 `-DACC_DROP_BITS=W`（design_stacka §2–§4、S4 spec §3.K、§3.N）。沒有這些旗標時，`tables`、`eval`（含 `--json`、`--kernels panel32`、`--cost segments`）、`pacc`、`search`、`estimator-inputs`、`lut`、`twokey` 的輸出不受 R4-3 影響：a 部分（9165a66）時和它的 base b5047b3（S3b 的 fixer 之後；它的 `noise_model.py` 和 8ffdd3a、29ddfcf 的相同）逐字相同，b 部分（S4b）之後和 18670d0（b 部分的 base）逐字相同。合併（18670d0）之後本樹也有 8f34872 的 preset 和 R4-4 a 部分，所以 `--cost segments`、`estimator-inputs` 的輸出和 9165a66 的不同。`selftest` 多了本節最後列的檢查，`--help` 多了新的選項和子指令。本節用 `UNIT_COSTS` 算出的成本和比值都標 [Mod，本樹的 preset]：`hexl-vm`、`kernels-vm` 是 S3b 計時量的那兩組（8f34872），`kernels-vm` 另有 R4-3 b 部分加的 K = 8 值（見下面的成本）。S4a 寫這節時用的是 b5047b3 的 preset（S3b 計時更新前）；換成本樹的 preset 之後，S4a 規則下每個點的 winner（schedule、KS gadget、p_fail、σ_e、cmake 行）都不變，比值最多動 1.4 個百分點 [Mod]，下面的數字都已經用本樹的 preset 重算。`selftest` 的引擎檢查用凍結的設計期單位成本，不受 preset 影響。

**Schedule 的寫法**（和 C++ 的 `p2::Schedule::parse`、CMake 相同）：
- `layer = k[/(A|E)L]`，逗號分隔，從第一層寫到最後一層；k ∈ {1, 2, 3}，L ∈ 2..15，不能有空白。
- 第一層 k = 2（符號和 gap 的第 0 位；k_0 = 2，critique feas §9 第 5 點）；k = 1 是 CMux 尾層，只能在最後；各層的位元數加起來是 ℓ_pos + 1（n = 2048／4096／8192 是 8／10／11）。
- `E<L>` 是 Q 的平衡 L 位精確 gadget（`balanced_widths`，寬的在低位）；`A<L>` 是同一個 gadget 捨去最低位（APPROX_ACC：存 D = L − 1 位，捨去的 W 位做零平均的捨入）。VAR8：E4 = 7,6,6,6、E5 = 5,5,5,5,5、A4 = 捨 7｜6,6,6、A5 = 捨 5｜5,5,5,5。
- 沒標的層用預設 gadget（`gadget_Q`，也就是 `--widths` 等給的 accumulator gadget）。加 `--acc-drop-bits W`（CMake `ACC_DROP_BITS`）時改用它的近似形式：W 是 1..20 的整數（和 CMake 相同，0 也報錯），必須等於它最低位的寬度、它至少要有 2 位，其餘各位照舊保留（不重新平衡）。只給 `--acc-drop-bits` 時是今天的排法，每一層都近似。
- 錯誤訊息和 C++ 相同，例如 `P2_SCHEDULE='3,3,2': layer 0: a 3-bit first layer is not supported (k_0 = 2, critique_feasibility 9 item 5)`；層號從 0 數，和報表相同；每一層依序檢查語法、k、L、位置，最後檢查位元總數。

**每層的雜訊模型**（和 `include/NoiseModel.h` 同一個式子、同樣的加總順序）：

```
每個金鑰係數、第 m 層（Q 域，乘 (q/Q)² 之前）：
  digit_m   = u_m N ς² Σ_{保留的 j} γ²(w_j)      u_m = 2^k（one-hot 金鑰數），K_0 推出的 2-bit 層 6，尾層 1
  dropped_m = (1 + N fv) γ²(W_m)                只有近似層：被選中的候選多一項 −f_Q ε（fv = 4p²v）
bracket = E_ACC0 + h Σ_m (digit_m + dropped_m) + E_ksaut（只有有尾層時，算一次）
E_out   = (q/Q)² bracket + E_ms + E_ks           （E_ms、E_ks 不變；R4-1 的升高模式照舊）
```

- `noise(p, "p2")` 有 schedule 時：n_ep = 0、`E_layers` = h Σ(digit + dropped)、`E_dropped` = 其中捨去的部分、有尾層時 n_aut = 1；不看 `--p2-odd-ksaut`（C++ 一律這樣算）。paper 和 corrected 模型不看 schedule。沒有 schedule 時算法完全不變。
- 這個模型對每層的 σ 保守 1–5 %（design_stacka §4.1 的精確動差 [Exact]）。n=2048、ς² = 8、p = 4 的三層 `2/A5,3/A4,3/A5`：digit／捨去 1.121e7／2.802e6、6.714e7／4.475e7、2.241e7／2.802e6，加上 KS(4,8,4) 是 2^-110.08、σ 4790.30 [Mod]。
- `P2_DERIVE_K0`（`--p2-k0-derived`）只能用在精確的 2-bit 層：schedule 裡有近似的層（近似的 1-bit 尾層也算）或 3-bit 層時報錯（和 CMake 相同，C++ 的 `set_p2_schedule` 也拒絕：推出需要 ⟨g⁻¹(c), g⟩ = c，近似 gadget 不成立；3-bit 層推出要 14 個雜訊單位而不是 8）。

**乘加次數的兩種算法。**
- 沒有 schedule：`macs_per_msg(p, "p2")` 照舊，不算第一層的單項式乘積（文件的 h(16a + L_Q b)）：n=2048 對等設定 3,680 [Exact]。所有預設輸出都用這個算法。
- 有 schedule：C++ profile 的算法，第一層的 K 個單項式乘積算進去，h Σ_m (K′_m R_m + 第 0 層的 K)（K′ = K − 1：K_0 推出），尾層 R；只有第 0 層繞回的 source 的合併金鑰乘積 h·2R_0/n 另外列（`mac_wrap_extra`）。今天的排法用兩種算法正好差 4h：n=2048 對等設定 3,864 = 3,680 + 4·46 [Exact]，profile 量到 3,864.22（S3b 的矩陣驗證 [M]；多的 0.22 就是 wrap 那一項）。
- 其他計數：`transforms_per_msg` = h Σ L_m（近似層的 transform 數和同樣 L 的精確層相同）；`encv_per_coeff` = Σ EncV_m（第一層 K + K − 2、中間層 K + K − 1、尾層 1，K_0 推出少 1；3-bit 中間層 15）；`rows_per_coeff` = Σ EncV_m R_m；`bsk_bytes` = h N Σ EncV_m R_m 個字組。`word_bytes=4`（32-bit panel）只算跑 block 的 one-hot 層，尾層一律 8 byte。

**每層的 MAC plan：`mac_plan_layers(p, backend, k0_derived=False, blocks="current")`。**
- 規則和 C++ 相同（R4-3 b 部分：one-hot 層是 `p2_blocked_rule`，尾層的 CMux 步驟是 `blocked_step`）。`STACKA_BLOCKS = True`，所以 `blocks="current"`（C++ 的規則）就等於 `"all"`：
  - gadget 精確、K = 4、L ≤ L_Q 的 one-hot 層用 `mac_plan()` 那一型（first／middle）的 step（S3b 依層型規劃的，D = L_acc；那一型走參照程式時這層也走參照程式）。
  - 其他的 one-hot 層（K = 8、近似、L > L_Q 的精確層，例如 VAR8 L4 build 裡的 `2/E5`）用自己的形狀（K、D = R、精確與否、K_0 是否推出）照 `block_bounds_ok` 挑 block 組和 forward 模式，block 組照 back end 的順序、forward 模式由懶到嚴，和 `plan_mac` 相同（C++ 的 `MacPlan::p2_step`）；都不成立時走參照程式（HELPER，digit 列 CANON）。block 表裡沒有的形狀（K = 8 的第一層、K = 8 或近似且 K_0 推出）也走參照程式，schedule 裡不會有這種層（k_0 = 2，K_0 只在精確的 2-bit 層推出）。
  - 尾層在 gadget 精確且 L ≤ max(L_Q, L_aut) 時用 `odd` 的 single block，否則走參照程式（C++ 沒有近似 gadget 的 single block）。
  - L ≤ L_Q 的精確 K = 4 層和 C++ 一樣用那一型在 D = L_Q 檢查過的 step，即使用自己的形狀（D = L）可以更懶：例如 Q = 203,274,241、L_Q = 4 的 `2,2/E2,2,2`，E2 層用 middle 的 U32 TWO_Q（D = 4 時 RAW 的 256 Q² ≥ 2^63），不是 D = 2 的 RAW（88 Q²）[Exact]。
- `STACKA_BLOCKS = False` 時 `blocks="current"` 是 S4a 的規則：上面第二種層（K = 8、近似、L > L_Q 的精確層）一律走參照程式；`blocks="all"` 照樣是 R4-3 b 部分的 plan。`selftest` 用這個開關兩種規則都檢查。
- 尾層的 CMux 步驟和它的 ksk_aut 步驟各自決定：C++ 的 `cmux_layer_ntt` 在兩步都能跑 block 時一次跑最多 S 列的 single block，否則逐列呼叫 `ep_ring`，每一步再各自照 `blocked_step` 跑 S = 1 的 single block 或參照程式。ksk_aut 步驟的 gadget 是 aut gadget（一律精確，critique F4），所以它照舊用 `mac_plan()["aut"]`，尾層是近似或 L > max(L_Q, L_aut) 時也一樣；S = 1 和 S 列的每個乘積成本差別不在模型裡 [A]。
- `block_bounds_ok(..., exact=False)`：近似 gadget 的全 digit 形式，每一個運算列都是 < A Q 的 digit 列，src = D (A Q − 1)(Q − 1)；不接受 K_0 推出。VAR8：每個 Stack A 層在 ifma 上是 IFMA52 TWO_Q（RAW 的 21 Q² ≥ 2^52），avx512 是 U32 RAW，scalar 是 SCALAR RAW。Q = 108,986,369（7,7,7,6）：K = 8、D = 3 的近似層 RAW 不成立（504 Q² ≥ 2^62），用 U32 TWO_Q（48 Q²）；Q = 203,274,241（7,7,7,7）的 scalar：K = 8、D = 4 的近似層 HEXL RAW 不成立（128 Q² ≥ 2^62），用 CANON（32 Q²）[Exact]。
- 和 C++ 的比對（S5m 檢查 `mac_plan()` 的做法）：從 kernel 的公開介面（`make_plan` 的 engine、block 表、`block_refusal`）照 C++ 的規則挑每個形狀的 step，3,213 個 Q（2^12 < Q < 2^31，含 IFMA52／U32 的乘積上限和 K = 4／8、D = 1..16、精確和近似的和在 2^62／2^63 附近的 Q）× ifma、avx512、scalar × 256 個形狀（第一層或中間層、K、精確與否、K_0、D），和 `mac_plan_layers` 用的 `_own_step` 一筆都沒有不同 [Exact]。端到端也比過 C++ 實際的規則（R4-3 b 部分的 C++ commit：`p2::Schedule::parse`、`kernel_shape()` 收集形狀的迴圈、`make_plan` 的 shape step、`p2_blocked_rule` 和尾層的 `blocked_step`）：19,296 組（134 個 Q × L_Q = 4／5 的 `gadget_Q` × n = 2048／4096／8192 的 schedule × K_0 存或推出 × `ACC_DROP_BITS`；K_0 推出時有近似或 3-bit 層的 9,112 組模型拒絕，C++ 的 `set_p2_schedule` 和 CMake 也拒絕，不算）在三個 back end 上的每一層（254,064 層，222,046 層跑 block）都和 `mac_plan_layers` 相同 [Exact]。
- `mac_plan()` 本身不變（今天的排法、S3b 的檢查）。`bsk_bytes(..., word_bytes=4)`（`--kernels panel32`）把每個 one-hot 層都算成 panel、不看 back end 的 bounds（今天的排法也是這樣）；在某個 back end 上 bounds 都不成立的層，C++ 留 8 byte 的列。

**每層的成本：`cost_segments(p, "p2", unit_costs, k0_derived=False, blocks="current")`。**

```
每個金鑰係數、每個 source、第 m 層：
  one-hot 層：L c_tr(fwd) + c_dec + c_move  + K′ R c_mac(path, K)，第 0 層再加 K c_mono(path)
  尾層：      L c_tr(fwd) + c_dec + c_move1 + R c_mac1(path)
每個 message：h × 各層的和 + 尾層的 ksk_aut 步驟 + c_fixed(n) + ℓ_q c_ks(n)
```

- (path, fwd) 來自 `mac_plan_layers`。今天的排法經過這條路算出的每一段，和原本的算法逐 bit 相同（`selftest` 檢查）。
- K = 8 的乘積：`c_mac` 可以多給 `"<path>/K8"`（例如 `"IFMA52/K8"`）；沒給時 K = 8 層用該路徑 K = 4 的值。R4-3 b 部分起 `kernels-vm` 有 `"IFMA52/K8"` 0.04929 µs 和 `"U32/K8"` 0.07319 µs [M, A]，來自 S4b 的計時（S4 spec §6.3）：n=2048 2^-100 點的 profile build（第 0 層 K = 4，第 1、2 層 K = 8），同一個 binary 的 16 對 ABAB，MAC 段對 `hexl` 的比 r = 0.22695（`auto`，IFMA52 + Split52）和 0.32327（`HEXL_DISABLE_AVX512IFMA=1`，avx512 back end 的 U32 + DoubleMullo；K = 4 的 U32 值也是用這個代理）[M]。這個點每個金鑰係數的 MAC：參照 body 是 72 c_mac + 4 c_mono，block 是第 0 層的 16 c_mac + 4 c_mono（用 K = 4 的值計價 [A]）加上 56 c_mac["<path>/K8"]，所以 c_mac["<path>/K8"] = (r × (72 × 0.2494 + 4 × 0.5291) − 16 c_mac − 4 c_mono) ÷ 56，是參照乘積的 ×0.198／×0.293。之前用 S4b in-situ gate 的係數（0.218／0.314），是 0.05437／0.07831 µs。新的值比 K = 4 的值（0.06072／0.08791）低 18.8 %／16.7 %，超過 10 %，所以保留。兩個 r 放在 `_R4_3B_MAC_RATIO`，selftest 檢查兩個值是從它們算的。`kernels-vm` 的 label 沒改（`eval --cost segments` 會印它）：沒有 schedule 的輸出逐字不變。
- 用這組值，n=2048 2^-100 點（`2/A5,3/A4,3/A5` + KS(4,8,4)）在 `kernels-vm` 下是對等設定的 ×0.731，MAC 那一段 kernels-vm ÷ hexl-vm 是 ×0.227（就是 S4b 計時量到的 r，因為 K = 8 的值是從它反推的）[Mod，本樹的 preset]；S4 spec §0.2 用 K = 8 係數 0.26–0.35 [E] 估的是 ×0.74–0.78，量到的 K = 8 係數（×0.198）比那個範圍低。每單位成本固定不變是假設 [A]；K = 8 和近似層的 block 只有 D = 3、4 有自己的 body，其他 D 跑 runtime-D 的 body（C++ 的 plan 會警告），模型不分這兩種 [A]。
- `kernels-vm` 每條路徑共用一個 c_move（0.3035 µs；`hexl-vm` 0.3255 µs），跑參照程式的層也用它計價 [A]。

**`eval --p2 --schedule S [--acc-drop-bits W] [--blocks current|all]`**：
- 雜訊表的 P2 欄多 `E_layers` 和 `dropped parts` 兩列；`# dE_ep terms` 是 0，`# E_ksaut terms` 有尾層時是 1。
- 多一張每層的表：層、k、位元、shift w、gadget、transform、列數、one-hot、合併金鑰、單位、digit 雜訊、捨去雜訊、合計，最後是加總；下面一行 `P2 schedule terms (h x sum over layers, before (q/Q)^2): E_layers ...`（和 C++ 報表的寫法相同）。
- 計數表的 P2 欄用 profile 的算法，多兩列：第 0 層 wrap 的乘積和每個金鑰係數的列數。`--cost segments` 每一層一個 plan（`layer m`，有尾層時加 `aut`）；`--kernels panel32` 只把跑 block 的層算成 panel。
- `--json` 多 `params.schedule`／`acc_drop`、P2 模型的 `E_layers`／`E_dropped`、`counts.mac_wrap_extra`／`rows_per_coeff`，以及 `schedule`（每層的表和加總）。沒有 schedule 時這些都不出現。
- 沒有 `--p2` 時報錯（CMake 的兩個選項都要 `ENABLE_P2`）；`--blocks` 只能和 schedule 一起用；`--acc-drop-bits` 不在 1..20 時報錯（`lut` 也一樣）。

**`lut --schedule S [--acc-drop-bits W]`**：P2 那幾列用這個 schedule（每層模型，有尾層時 E_ksaut 算一次）。沒給 `--n` 時只列 ℓ_pos + 1 等於 schedule 位元數的 n；加 `--acc-drop-bits W` 時只列最低位是 W 位的 accumulator 組，其他的印一行原因。成本欄是同一個 schedule 下，相對二元版本（預設 KS gadget）的比值。

**`schedule`：schedule 的搜尋（`search_schedules`；S5b 的 `lutpresets` 也包裝它）。**

```sh
python3 scripts/noise_model.py schedule --n 2048 --target -100 --max-ksk-mib today        # design_stacka 4.6：2/A5,3/A4,3/A5，×0.786（hexl-vm）／×0.731（kernels-vm）[Mod，本樹的 preset]
python3 scripts/noise_model.py schedule --n 4096 --claim -120 --two-key --ks-qbits 27    # plan 7.1：2/A4,3/A4,3/A4,2/A4 + (256,2,11)
python3 scripts/noise_model.py schedule --n 8192 --msg-bits 1 --target -64 --max-ksk-mib today --json
python3 scripts/noise_model.py schedule --n 2048 --claim -120 --two-key --ks-qbits 26 --uniform --L 4,5   # 只看 item 1 的列
python3 scripts/noise_model.py schedule --n 2048 --target -100 --unit-costs hexl-vm --unit-costs c8a.json --rank c8a
```

- 輸入只取參數本身：n、q、h、ℓ_pos、Q、ς²、`--msg-bits`（預設 2）、預設 gadget（`--widths`：只改 `gadget_Q`，它的 L 決定哪些精確 K = 4 層用 S3b 依層型的 step（L ≤ L_Q）、哪些用自己的形狀）、aut gadget（preset 的，或 `--aut-widths`；critique F4）。基準是 `--acc s2`（預設 8，VAR8）或 `--param-h`／`--config`／`-D`；`--Q`、`--s2` 可以給任意的 (Q, ς²)（沒給寬度時兩個 gadget 都改成新 Q 的平衡寬度，位數照 preset）；`--h`、`--lpos` 對應 CMake 的 `HAMMING`、`L_POS`。
- 目標：`--target T`，或 `--claim C [--margin 2]`（目標 C − margin）。`--two-key`：兩把鑰匙，在 σ_e = `--sigma-floor`（預設 1）要達到目標，並列出 σ_e 上限；`--two-key-sigma s`：固定的 σ_e。`--ks-qbits b`：external KS 在 Q′（要兩把鑰匙）。LUT（p ≥ 4）用 κ E_out + E_round + V_2k（`--kappa`），NAND 用 E_out + V_2k/4。
- 演算法：每組單位成本（`--unit-costs`，可重複，預設 hexl-vm 和 kernels-vm）各跑一次 Pareto DP（design_stacka §4.5）。中間層的順序不影響成本和雜訊，所以對多重集合做 DP（選項一個一個加入，每個多重集合只產生一次），第一層（k = 2）和尾層之後再加。選項是 L ∈ `--L`（預設 3..7）的 E<L>、A<L>，中間層 k ≤ `--max-k`（3 或 2；K = 16 不支援）。每組的前緣除了 DP 的 schedule（建在 `gadget_Q` 上）之外，也放進均一的排法：今天的排法、每層同一個精確 E<L>（L ∈ `--L`），用 `ACC_WIDTHS=E<L>` build、沒有 `P2_SCHEDULE`（item 1 的列，每組「今天的列」也是其中之一）。DP 裡和某個均一排法層數、gadget 都相同的點（`P2_SCHEDULE` 全標 E<L>、建在 `gadget_Q` 上）雜訊相同，但 `current` 下它的 E<L> 層只有 L ≤ L_Q 才跑 block；兩個 build 只留比較便宜的（一樣時留均一的，也就是不加 `P2_SCHEDULE` 的 build），所以同一個排法不會列兩次，每組的 winner 也不會比同一個 KS gadget 下那組的均一列貴。對每個 external KS gadget（在 q：base 2–32、每個 drop；在 Q′：base 2–1024、ℓ′ ≤ 4，也就是 CMake 和 `init_gadget` 接受的），前緣上能讓 p_fail ≤ 目標的點都是可行的。每個排法取能讓它可行的最短 gadget（同長度取 p_fail 最低的），所以每個排法只有一列，在每組成本下都相同；`--max-ksk-mib today|X` 限制 KSK。
- 輸出：先印每組成本「今天的列」：今天的排法、精確的 E4 或 E5（`ACC_WIDTHS=E<L>`，沒有 `P2_SCHEDULE`）、一把鑰匙、KS 在 q、達到目標最便宜的 KS gadget。再印各組最便宜的 `--top`（預設 10）列的聯集，每列有：schedule（均一的列標 `(uniform)`）、KS gadget（q 或 Q′）、log2 p_fail（兩把鑰匙時在 σ_e = floor）、σ_e 上限、transform／MAC（profile 算法，括號是 wrap）、EncV／列、BSK MiB（括號是 panel）、KSK、每組的 µs 和相對那組今天的列的比值，以及它是哪幾組的 winner（`winner_of`）。依 `--rank`（預設第一組）的成本排序。每組 winner 印一行 cmake，`--cmake` 每列都印；`--json` 輸出全部欄位。
- cmake 參數：`-DPARAM`、`-DACC_PARAM`（沒有符合的 preset 時改用 `-DACC_Q`／`-DACC_NOISE`）、`-DENABLE_P2=ON`、`-DMSG_BITS`、和 config 不同時的 `-DHAMMING`／`-DL_POS`、和 preset 不同時的 `-DACC_WIDTHS`／`-DAUT_WIDTHS`、兩把鑰匙（`-DTWO_KEY=ON`；`--claim C` 時 `-DP_FAIL_CLAIM=C`，σ_e 自動取 C − 2；目標不是 C − 2 時再加 `-DTWO_KEY_SIGMA`＝σ_e 上限取到小數兩位，`--two-key-sigma s` 時就是 s）、KS（`-DKS_QBITS`；不是預設 gadget 時加 `-DKS_BQ`／`-DKS_DROP`）、`-DP2_SCHEDULE`（均一的列沒有）、`-DSELECTED_FUNC=BOOTSTRAP`。
- **`kernels-vm` 的 winner（R4-3 b 部分之後）。** K = 8 和近似層也跑 block 之後，`kernels-vm` 在每個點選的 schedule 和 KS gadget 都和 `hexl-vm` 相同（design_stacka 4.6 的九個點、plan 7.1 的三個 preset）。比值相對那組成本自己「今天的列」，前面是 `hexl-vm`、後面是 `kernels-vm` [Mod，本樹的 preset]：
  - n=2048：2^-100 `2/A5,3/A4,3/A5` ×0.786／×0.731；2^-120 `2/A5,3/A5,3/A5` ×0.844／×0.776；NAND 2^-64 `2/A4,3/A4,3/A4` ×0.826／×0.773；兩把鑰匙、claim −120（KS_QBITS 26）`2/A4,3/A4,3/A4` + (64,3,8) ×0.681／×0.640。
  - n=4096：`2/A4,3/A4,3/A4,2/A4` ×0.846／×0.814；`2/A5,3/A5,3/A5,2/A5` ×0.862／×0.817；NAND ×0.845／×0.814；兩把鑰匙 ×0.697／×0.675。
  - n=8192：`2/A5,3/A4,3/A4,3/A4` ×0.801／×0.720；`2/A4,3/A4,3/A4,3/A4` ×0.767／×0.689；NAND `2/A3,3/A4,3/A4,3/A4` ×0.731／×0.655；兩把鑰匙 ×0.760／×0.680。
  - plan 7.1 的三個 preset 對 S1 的升高 preset（今天的排法、同一個 KS）：`hexl-vm` ×0.826／×0.845／×0.765，`kernels-vm` ×0.772／×0.813／×0.686；對今天的對等設定：×0.681／×0.697／×0.760 和 ×0.640／×0.675／×0.680 [Mod，本樹的 preset]。S4 spec §0.2 的「auto after S4b」是 ×0.78–0.82／×0.82–0.85／×0.70–0.74（K = 8 係數 0.26–0.35 [E]）。
  - `--widths 5,5,5,5,5`（n=2048 2^-100）和只有 DP（不放均一的列）時，`kernels-vm` 的 winner 也一樣（×0.731；2^-120 ×0.776，n=4096 2^-120 ×0.817）[Mod，本樹的 preset]。
- **S4a 的規則（`STACKA_BLOCKS = False`）下的 `kernels-vm` winner**（S4a 的程式；只留作比較）。schedule 裡只有 L ≤ L_Q 的精確 K = 4 層跑 S3b 的 block，K = 8、近似層和 L > L_Q 的精確層用參照的乘加計價；均一的列整個照 S3b 的 plan 跑。所以 `kernels-vm` 的 winner 是今天的精確 K = 4 排法，或只混一兩個參照層、又省掉尾層的排法 [Mod，本樹的 preset]：
  - n=2048／4096：KS 在 q、KSK 上限的 2^-100、2^-120、NAND 2^-64，和兩把鑰匙、claim −120 的點，winner 都是均一的列：n=2048 的 2^-100、2^-120 和 n=4096 的 2^-120 是 E5（`ACC_WIDTHS=5,5,5,5,5`，也就是對等設定的 build，×1.000），其餘是 E4（今天的預設 build；兩把鑰匙的點就是 S1 的 preset，×0.829／×0.830）。
  - n=8192：`2/E4,3/A5,2/E4,2/E4,2/E4`（2^-100，×0.979）、`2/E4,3/A4,2/E4,2/E4,2/E4`（2^-120 ×0.917，兩把鑰匙 ×0.908）、`2/E4,3/A4,2/A3,2/E4,2/E4`（NAND，×0.908）：比今天的列便宜，因為沒有尾層（省掉 ksk_aut 的步驟）。
  - 為什麼要放均一的列：只有 DP 時，schedule 都建在 preset 的 `gadget_Q`（L_Q = 4）上，E5 層都用參照的乘加計價，n=2048 的 2^-100、2^-120 和 n=4096 的 2^-120，`kernels-vm` 的 winner 會比那組今天的列還貴（×1.026／×1.106／×1.179，n=4096 那個四層全是近似層）。`selftest` 用凍結的成本檢查這幾點的 winner 都不比今天的列貴（兩種規則都查）。
  - 引擎不會換 `gadget_Q`：要看建在別的 `ACC_WIDTHS` 上的 schedule，給 `--widths`。例如 n=2048 2^-100 加 `--widths 5,5,5,5,5` 時，S4a 規則下 `kernels-vm` 的 winner 是 `2/E4,2/E4,2/E5,2/E5`（四層都跑 block，×0.917）。
  - 這對 S4a 的程式是對的：Stack A 的設定在 S4b 之前是 hexl 的設定（S4 spec §1.4）；S4a 規則下 Stack A 的 2^-100 點在 `kernels-vm` 下是 ×1.079（n=2048）／×1.146（4096）／×1.045（8192），preset 對 S1 是 ×1.128／×1.147／×0.999。
- 整數的計數、大小和 noise 都由這個檔案的函式重算（`noise`、`cost_segments`、`macs_per_msg`、`bsk_bytes`……），引擎的 DP 只用來挑選。

**`selftest` 新增的檢查（R4-3）：**
- 今天的排法寫成 schedule（n = 2048／4096／8192 × NAND L4、2-bit L4、L5 KS(4,·,4)、L5 KS(8,·,6) × K_0 存或推出，共 24 組）：log2 p_fail 和 `noise(p, "p2", odd_ksaut=True)` 相同（schedule 這條路在有尾層時算一次 E_ksaut，和 C++ 相同；預設的 `odd_ksaut=False` 在 n=8192 差 0.10 到 2.93 bit [Mod]），MAC = `macs_per_msg` + 4h（wrap 另列），transform、EncV、BSK（8 byte 和 panel）、`cost_terms`、`cost_segments` 完全相同。
- 每層的 digit／捨去項和 n=2048 2^-100 點的數字（2^-110.0832、σ 4790.30 [Mod]；644／3,496（+0.1797）、36 EncV／129 列、BSK 48,611,328 B、KSK 64 MiB [Exact]）。
- 三個 preset（plan 7.1）：σ_e = 1 時 2^-128.0744／-135.7338／-142.4203，2^-122 時 σ_e 上限 8.7110／17.4681／43.3055 [Mod]，計數、EncV／列、BSK 40,697,856／33,816,576／32,587,776 B（panel 剛好一半）[Exact]。
- S4 spec §5 統計跑的模型：2^-107.1483、-135.6168、-98.4957、-105.0822，以及 bitid 的 `2048_stacka_exact`（NAND `2,3,3`）2^-68.64 [Mod]。
- EncV（3-bit 中間層 15 [Exact]），parser 的每一種拒絕（訊息和 C++ 相同，包括 tag 分不開 Q 的位元時 C++ `balanced_widths` 的字頭），`--acc-drop-bits` 只接受 CMake 的 1..20，S4 spec §4 的 `test_schedules` 每一格在 25,417,729、108,986,369、203,274,241、403,150,849 都解析得出來。
- 每層的 MAC plan（R4-3 b 部分：C++ 的規則，`blocks="current"` 等於 `"all"`）：`2/E5,2,2,2` 第 0 層用自己的 split block、`2,2/E3,2,2` 每層用那一型的 step、K = 8／近似層 VAR8 IFMA52 TWO_Q、K_0 推出時 L > L_Q 的精確層用自己的 derived scatter block、尾層 E5 和近似尾層 HELPER；開關（`STACKA_BLOCKS = False` 時是 S4a 的規則，跑完還原；不認得的 mode 報錯）；VAR8 的 11 個 Stack A schedule（design_stacka 4.6、plan 7.1、`test_schedules` (a)、(b)）每層在 ifma／avx512／scalar 都跑 block；Q = 108,986,369 和 203,274,241 的 U32 plan（K = 8 近似層 TWO_Q 不是 RAW、scalar 的 CANON、L ≤ L_Q 的 E2 層用 middle 那一型的 TWO_Q、K_0 推出時 108,986,369 的 E5 層用自己的 derived block，TWO_Q）。尾層近似時 CMux 步驟 HELPER、ksk_aut 步驟仍用 `mac_plan()["aut"]`（成本和精確尾層只差 CMux 那一步），全 digit 的 block 上限，K_0 推出的拒絕（近似或 3-bit 的層，近似的 1-bit 尾層也是；精確的尾層可以）。
- 每層的成本和 design_stacka 4.4 的式子相同（8 個 schedule，相對差 < 10^-12；2/A5,3/A4,3/A5 + KS(4,8,4) 是 2630.2 µs [Mod]），`"<path>/K8"` 的計價與退回（沒有 K8 值的組用 K = 4 的值），`kernels-vm` 的 K8 值 ＝ `hexl-vm` 的 c_mac × gate 的 0.218／0.314（比 K = 4 的值低），每層的 panel 大小（R4-3 b 部分起每個 one-hot 層都是 panel）。
- 引擎（用凍結的設計期單位成本，之後 preset 更新不會影響這些檢查）：design_stacka 4.6 的九個點（2^-100、2^-120、NAND 2^-64）選出相同的 schedule、KS gadget 和比值（2^-100：×0.781／×0.842／×0.801 [Mod]），plan 7.1 的三個 preset（KS 在 Q′、兩把鑰匙：×0.673／×0.689／×0.759 [Mod]、p_fail、σ_e 上限，cmake 行和 S4 spec §3.M 的文件行相同），2^-100 點在對等設定 build（`ACC_WIDTHS=5,5,5,5,5`）的 cmake 行，`--uniform` 的列；兩組成本時的排序規則（依 rank 那組排序、每組的 winner 各標一次且是那組最便宜的；兩種規則都查）；均一的列也是候選（KS 在 q、KSK 上限：n=2048 的 2^-100、2^-120，n=4096 的 2^-100、2^-120，n=8192 的 2^-100，每組的 winner 都不比那組今天的列貴，沒有排法列兩次；R4-3 b 部分的規則下兩組選同一個 Stack A schedule，n=2048 2^-100 兩組都是 `2/A5,3/A4,3/A5`；S4a 的規則下 n=4096 2^-120 的 `kernels-vm` winner 是今天的列，均一 E5、`ACC_WIDTHS=5,5,5,5,5`、沒有 `P2_SCHEDULE`，×1.000 [Mod]）。

## `experiments/`

第二輪報告引用的兩個研究用小程式，不在 CMake build 裡：

- `lut_stage_split.cpp`：把 LUT bootstrap 的誤差拆成 blind rotation、累積到 modulus switch、external KS 的捨入項與 KSK 雜訊項，各自和 `include/NoiseModel.h` 的對應項比較（編譯指令在檔頭）。
- `twokey_digits.py`：模擬 two-key 的 switch 誤差，比較 base 2 的平衡 digit {−1, 0} 和 NAF digit 在單一金鑰下的 RMS（需要 numpy）。

`docs/COMPARISON.md`（和 BatchBoot、GP25 的比較）用到的 `batchboot/`：

- `build.sh`、`bb_fair.c`：在自己的機器上編譯並執行 BatchBoot 的 artifact（[Zenodo 10.5281/zenodo.17936945](https://doi.org/10.5281/zenodo.17936945)，`batchBoot.zip`，不在本 repo）。`bb_fair` 是我們寫的 driver。
  - `bb_fair pub 2`：原樣呼叫 artifact 的 `batch_bootstrap_process(2)`（Boot2）。
  - `bb_fair fixed 2`：金鑰分佈和 artifact 相同，但每一項的 EMPmul 層數固定（第一個位置和每個 gap 用 d_gap 位，最後一項用 d_end 位；總層數仍隨不同位置的個數小幅變動），`a` 用完整 64 bit，金鑰係數先清零。輸入會重抽到沒有任何 slot 的初始旋轉量 ≡ 0 mod 2N，避開 artifact 在這種情況下沿用上一個 slot test vector 的 bug；印出的錯誤數只是功能檢查，不是雜訊統計。
  - 用法：`./build.sh <解壓後的目錄> ./bb_fair`，需要 AVX-512 和 VAES。每個 process 只跑一次 bootstrap。
  - 這兩個檔案在開發機上只做過編譯檢查，沒有執行；原因見 `docs/COMPARISON.md`。
- `layers.py`：BatchBoot 每個 batch 的 EMPmul 層數模型：artifact 原本的結構、`bb_fair fixed` 的結構，以及金鑰涵蓋整個環時的結構（接受機率和 δ 用精確計數；只用標準函式庫）。

`kernels/`：R4-2 kernel 的設計原型（design_kernels 第 4、5、11 節），也就是使用者在 c8a.xlarge 上要跑的關卡 G-K0（plan 8.2）。這些不在 CMake build 裡；repository 裡真正的實作在 `include/kernels/`、`src/kernels/`（`docs/IMPROVEMENTS.md` 第 3 節 R4-2）。

- `smallntt.h`：不需逐層修正的 NTT（IFMA52 和 U32 兩種算術、inverse 的 reduction 規劃器）；`ntt_proto.cpp`：它和 HEXL `ComputeForward`／`ComputeInverse(., ., 1, 1)` 逐位元比對（每個 preset 的 Q、108,986,369 和一個 2^29 的質數；全部基底向量、極端值和隨機輸入），再和 HEXL 的 NTT 計時。
- `blockmac.h`：register blocking 的乘加（S × K × D 的 block、Split52 和 DoubleMullo）；`mac_proto.cpp`：它和 `helper.h` 的 kernel 逐位元比對，再計時（VAR8 和論文的 Q）。
- `layer_proto.cpp`：一個 P2 2-bit 層的一步，in situ（每個 source：INTT、分解、3 次 forward NTT、乘加、寫回）：A 是今天的程式，B 換成 blocked IFMA 乘加，C 再換成不需修正的 IFMA NTT，U 全部用 U32（沒有 IFMA 指令）。
- `build_and_run.sh`：把三個原型編到 repository 外面的目錄並執行，先印出機器的資訊。

在 c8a.xlarge 上，從 repository 的根目錄：

```sh
sh scripts/experiments/kernels/build_and_run.sh > results_c8a.txt 2>&1                      # 開發 VM 上約 40 秒（含編譯）
sh scripts/experiments/kernels/build_and_run.sh --hexl /opt/hexl > results_c8a.txt 2>&1      # HEXL 不在 /usr/local 時
```

| 參數 | 預設 | 作用 |
| --- | --- | --- |
| `--hexl DIR` | 環境變數 `HEXL_DIR`，否則 `/usr/local`（和 `CMakeLists.txt` 相同） | HEXL 的安裝位置：`DIR/include/hexl/hexl.hpp`、`DIR/lib/libhexl.*` |
| `--out DIR` | 環境變數 `OUT`，否則 `${TMPDIR:-/tmp}/ntru_kernel_proto` | binary 放的目錄；不能在 script 自己的目錄裡，repository 裡不會留下 binary |
| `--cpu N` | 環境變數 `CPU`，否則 2 | 每次執行用 `taskset -c N` 固定在這個 CPU；沒有 `taskset` 時不固定 |
| `--quick` | — | 短的版本：逐位元比對照樣完整，計時的輪數和層數較少（開發 VM 上約 20 秒），只用來確認能編譯、能跑 |

- 需要 C++20 的編譯器（環境變數 `CXX`，預設 `g++`）和 AVX-512 F/DQ/VL；IFMA 的列需要 AVX-512 IFMA（c8a 的 Zen 5 有）。編譯用 `-O3 -march=native -mprefer-vector-width=512`。
- 執行順序：`ntt_proto`（逐位元比對和計時）、`HEXL_DISABLE_AVX512IFMA=1` 的 `ntt_proto bench`（HEXL 沒有 IFMA 的路徑）、`mac_proto`（VAR8）、`mac_proto 925697`（論文的 Q）、`layer_proto` 在 n=2048 L4、n=2048 L5、n=8192 L4，以及關掉 HEXL IFMA 的 n=2048 L4。任何一個逐位元比對失敗時，那一次的 exit code 不是 0，最後一行寫出來，script 也 exit 1。
- 輸出開頭是機器的資訊：日期、`uname`、`lscpu`、`lscpu -C`、SMT 是否開啟、CPU 的 AVX-512 旗標、編譯器版本、HEXL 的位置、repository 的 commit（原型被改過時會註明）。

**要送回來的**：整個 `results_c8a.txt`（包括開頭的機器資訊；不要只抄部分數字）。我們會讀：
- `ntt_proto`：`ALL BIT-EXACT`，以及 HEXL、IFMA52、U32 的 forward／inverse 時間（含 HEXL 關掉 IFMA 的那一次）：自己的 NTT 在 Zen 5 上有沒有比 HEXL 快。
- `mac_proto`：每一列的時間：IFMA52 和 U32 的乘加在 Zen 5 上差多少、S = 4 的 block、金鑰放在暫存器或從 L1 讀。
- `layer_proto 2048 15 5` 裡 `C B + correction-free IFMA NTTs` 那一列的 `median/A`：**G-K0 的門檻是 ≤ 0.85**。它和 B、U 兩列一起決定下一步（乘加，S3b）用哪個 back end、forward 用哪個輸出模式，以及 `KERNELS` 的預設要不要改成 `AUTO`（plan 8.3 第 1 點，使用者決定）。

開發 VM 上 `--quick` 和完整的版本都跑過（`docs/IMPROVEMENTS.md` 第 3 節 R4-2 第二部分）；那只是確認 script 能用，VM 的數字不代表 c8a。

## `tables` 的比對規則

- σ 相差 0.1% 以內；log2 p_fail 相差 max(0.15, 文件最後一位的半個單位)；其他數字完全相等，或在文件顯示的精度內四捨五入相同。
- 必要項：`OK`／`ALT`／`MISMATCH`。`ALT` 表示只有換一個假設才重現，假設寫在 note。預設 ALT 不算失敗，`--strict` 才算。
- 文件中的推論（remark）只回報 `ok`／`DIFFERS`，不影響 exit code。
- Param.h 交叉比對（paper 四組、`ACC_PARAM_VAR2/4/8`、`KS_PARAM_SHORT`）只是資訊，不影響 exit code。

目前的結果：131 個必要項中 129 個 OK、2 個 ALT、0 個 MISMATCH；remark 中 1 個 DIFFERS。

- **ALT：P2 表 n=4096 的 p_fail（2^-70／2^-81）。** 依文件的假設（base gadget 不變，(4,8,5)）算出來是 2^-89.1／2^-109.8。只有改用 P1 short KS 的 (8,5,6) 才得到 2^-69.6／2^-81.4。文件同一段說「2^-100 目標下 n=4096 維持 4 位」，這句只和 2^-109.8 一致，所以表中這兩格應該是誤用了 short-KS gadget。
- **DIFFERS：方向總覽說 P2 的 BSK「約 2.7 倍」。** n=2048／4096 是 2.70／2.72 倍，n=8192 是 2.55 倍。
- **資訊（不列入比對）：BatchBoot 加速比。** 文件的 8.09/3.57 = 2.266（≈ 2.27），取一位小數是 2.3，不是 2.2。照這個比值，stretch 目標是 2.53 / (8.09/3.57) = 1.12 ms（用 2.27 算是 1.11 ms），不是 1.15 ms。`tables` 仍照文件的 2.53/2.2 = 1.15 比對。
- P1 表中現況那組（ς²=0.5）用論文實際的 automorphism gadget：n=2048 是 B_aut=8（[3]×7），n=4096／8192 是 [4]×5。算出 2^-75.7／2^-105.1／2^-99.0，和 P0-C 的修正版相同（文件：2^-76／2^-105／2^-99）。

## 其他約定

- 金鑰大小不含容器開銷。BSK 和 ksk_aut 用 8-byte word 計（`eval --kernels panel32` 另外印 kernel 存的 32-bit panel 大小，見「R4-2 b 部分」）；external KSK 從 P3-B 起用 4-byte word 計（`tables` 和論文對照的那幾格仍用 8-byte）。論文的「MB」是 MiB，而且量測時含 `sizeof(Poly)` 與 vector 開銷，約多 1%。P2 表的 BSK（約 39／34／29）等於論文實測 BSK × EncV 比 × 4/5；原始字數是 38.81／34.00／28.44 MiB。
- P2 的逐點乘加取 h(4·L_Q·a + L_Q·b)。L_Q = 4 時就是文件的 h(16a + L_Q·b)。
- P1/P2 的 automorphism gadget 預設等於 accumulator gadget。例外是 `tables` 的 P1 表中現況那組（ς²=0.5），用論文的 aut gadget（見上一節）。
- δ = −log2 p_acc 由大整數計算。p_acc > 1/2 時，用整數算出 (total − count)/total，再取 −log1p(−x)/ln 2，所以 p_acc 很接近 1 時也不會因相消而失準。
- 輸入錯誤（檔案不存在或讀不到、h 不在 (0, n]、寬度格式不對、gadget base 不是 2 的冪等）只印一行 `noise_model.py <cmd>: error: ...`，exit code 2，不印 traceback。

## `search`

- 成本用 P0-A 的模型（每個 external product L 次 transform），`--p2` 改用 P2；雜訊預設用修正版，可用 `--model paper` 或 `--p2` 改。
- 列舉範圍：NTT-friendly 的 q（q ≡ 1 mod 2n，確定性 Miller–Rabin）、h、ℓ_pos、external KS gadget（B_q ∈ {2,4,8,16,32} 與 drop）、P1 的 accumulator 候選（文件寬度加上 `--acc-L` 指定位數的平均寬度，`--acc-near K` 另外加每個 Q 下面 K 個 NTT-friendly 質數）。
- 內建的 P1 Q 只在它是 Q ≡ 1 (mod 2N) 的質數時才採用。`--N` 不是 1024 時可能被略過（例如 N=2048 時 11,778,049 與 25,417,729），輸出會列一行 `note:`；可以用 `--acc-near K` 補上 Q 下面的 NTT-friendly 質數。
- `--aut-widths W` 只和 sum(W) ≥ bit_width(Q−1) 的 accumulator 選項配對，其餘略過並列 `note:`。全部被略過時直接報錯。
- 沒給 `--security-csv` 時安全度標成 **UNCHECKED**，q 取滿足 p_fail 的最小質數。這時排名一定偏向小的 h，只有安全度表才能決定 h 能多小。
- `--security-csv` 的欄位是 `n,q,h,lambda0`，λ0 由 Lattice Estimator 算出；條件是 λ0 − δ ≥ `--min-security`（預設 128），δ 由本程式精確計算。**搜尋只檢查這一條 base ring 的 Lattice Estimator 條件**。Base ring 的 DvW 檢查和 accumulator 的 DvW 要求（β ≥ 335）都不在搜尋裡，要另外用原版 `estimator.sage` 跑。輸出的 `security:` 行也會寫明這一點。
- `--max-delta` 限制 keygen 的拒絕次數（預設 δ ≤ 8），`--max-ksk-mib` 限制 KSK 大小。

## `estimator-inputs`

印出 DvW estimator（NTRUFatigue `estimator.sage`）和 Lattice Estimator 的呼叫片段，以及文件第 3 項要求的紀錄樣板（維度、模數、輸入變異數、縮放方式、β、DSD 先發生的機率、λ0、δ）。規則是金鑰和雜訊取較窄的一邊：accumulator 輸入雜訊變異數 ς²，base ring 輸入稀疏金鑰變異數 h/n；另外附上兩半平衡縮放的對照呼叫。文件裡的 β（335.3 等）來自 Python 移植版，只列出來供對照，採用前一律用原版重跑。

第 5 節「R4-1 raised KS: S4」（R4-1）：
- **S4**：使用者金鑰 F 在 Q′（KSK）。DvW 的格子是 Param.h 整張表（3 個 n × b = 22–30，共 27 行），加上 n=2048 的 contingency 10 行（F 和 KSK 雜訊的變異數 2 和 8，`TWO_KEY_DIST` 沒有實作，只在 S4 於 n=2048 不通過時才需要）。這 37 行和設計時的 `estimator_lines.txt` 相同；其中 n=8192 b=22 的 Q′ 小於 q，程式和 CMake 都不接受這個組合，所以那一行下面多一行註解，說明不用跑。
- **S4 的 Lattice Estimator**：preset（n=2048 b=26、n=4096／8192 b=27）和 n=2048 b=28，各兩行：m = 2n，以及 m = N·ℓ′_max·n，ℓ′_max = 4（CMake 接受的最長 gadget；之後 3、4-bit LUT 在同一個 Q′ 會用 ℓ′ = 3–4，critique F9）。
- **f_s 在 σ_e = 1**：每個 n 用論文的 h，K_0 單獨（m = n）和全部 L 個 K_l（m = L·n）。所有 preset 都是 two-key、σ_e ≥ 1，所以每個 n 跑一次就涵蓋全部 preset。DvW 的輸入仍是 h/n，用第 1 節的 base-ring 行。
- 最後是 S4 和 f_s 的紀錄樣板。`docs/estimator_inputs.md` 是開頭兩行註解加上這個指令的輸出，新的一節加在最後，前 4 節沒有改；開頭的註解寫明 R4-1 的結果填進第 5.4 節。

Lattice Estimator 的 secret 照常見做法用 `ND.SparseTernary` 建模，固定 h/2 個 +1、h/2 個 −1。C++ 的取樣器（include/Util.h `generate_sparse_ternary`）不一樣：h 個非零係數各自獨立、均勻地取正負號，所以 +1 的個數服從 Binomial(h, 1/2)，不一定是 h/2。兩者的係數變異數都是 h/n，但 C++ 的金鑰空間 C(n,h)·2^h 比建模的 C(n,h)·C(h,h/2) 大。程式印出的說明會寫明這個差異；紀錄 λ0 時一併註明。

## `bitid.sh`：逐位元相同的檢查（R4-0）

用固定種子編譯同一組設定，記下輸出的雜湊和模型數字，之後拿新的程式碼重跑一次比對。用途是確認重構或新功能（預設關閉時）沒有改變任何輸出。只用 bash、cmake、make、awk，不需要 Python。

```sh
scripts/bitid.sh record OUT    [--quick|--full] [--src DIR] [--build DIR] [--cmake '<-D 選項>'] [--env '<VAR=v ...>'] [--only 名稱[,名稱]]
scripts/bitid.sh check GOLDEN  [同樣的選項]
scripts/bitid.sh compare GOLDEN NEW [--only 名稱[,名稱]]   # 只比對兩份已有的紀錄，不編譯也不執行
```

| 選項 | 預設 | 作用 |
| --- | --- | --- |
| `--quick`／`--full` | `--quick` | 跑哪一組設定（見下表） |
| `--src DIR` | 這個 script 所在的 repo | 要編譯的原始碼目錄，例如另一個 commit 的 `git worktree` |
| `--build DIR` | `$TMPDIR/ntru_bitid`（沒設 `TMPDIR` 時是 `/tmp/ntru_bitid`） | build 目錄，每個設定、每個函式各一個子目錄 `<名稱>/<函式>`；不能在原始碼目錄裡面 |
| `--cmake '...'` | 無 | 每個設定都加上的 cmake 選項，例如之後步驟的新選項，或 `'-DTHREADS=4'`（R4-5，見下面「多執行緒的檢查」） |
| `--env '...'` | 無 | 執行 `ntru_bench` 時的環境變數，例如 `'NTRU_FIXED_SEED=7'`（見下面的參照版本），或 `'OMP_NUM_THREADS=4 NTRU_THREAD_SCHED=static'` |
| `--only a,b` | 全部 | 只跑、只比對列出的設定（名稱寫錯會報錯，並列出可用的名稱）；`compare` 也可以用 |

每個設定的流程：
1. 在 build 目錄 out of tree 設定：`-DFIXED_SEED=7`、該設定的選項、`--cmake` 的選項，再加上函式。
2. `nice -n 10 make -j4 ntru_bench`。
3. 執行 BOOTSTRAP（`-DBENCH_ITERS=1`）和 FAILURE_PROBABILITY（`-DFAIL_TRIALS=4 -DFAIL_KEYS=2`）；LEGACY 的設定只跑 BOOTSTRAP。函式是編譯時決定的，所以每個設定編兩次。
4. 收集 `BITID`、`CIPHERTEXT_HASH`、`FAILURE_HASH` 開頭的行，前面加上設定名稱和函式；另外記一行 `BUILD ok|failed` 和程式的 `EXIT` 碼。

每次都先刪掉 `CMakeCache.txt` 再設定，所以 `ENABLE_PROFILE` 這類會被 cache 的選項不會從上一次帶過來；build 目錄若是用別的原始碼目錄產生的，會整個重建。

| 矩陣 | 設定（名稱：cmake 選項） |
| --- | --- |
| `--quick` | n=2048：`2048_paper_p0`（論文參數、P0）、`2048_var8_p2`（`-DACC_PARAM=VAR8 -DENABLE_P2=ON`）、`2048_var8_p2_lut2`（再加 `-DMSG_BITS=2`）、`2048_var8_p2_twokey`（再加 `-DTWO_KEY=ON`）、`2048_raised`（R4-1，見下）、`2048_stacka`（R4-3，見下） |
| `--full` | n = 2048／4096／8192 各 9 組：`<n>_paper_p0`、`<n>_var8_p0`（`-DACC_PARAM=VAR8`）、`<n>_var8_p2`、`<n>_var8_p2_lut2`、`<n>_var8_p2_twokey`、`<n>_parity`（`docs/COMPARISON.md` 第 9 節的 2-bit 對等設定）、`<n>_var8_p2_k0`（再加 `-DP2_DERIVE_K0=ON`）、`<n>_paper_legacy`（`-DLEGACY_BOOTSTRAP=ON`，只跑 BOOTSTRAP）、`<n>_raised`（R4-1）；再加 R4-3 的 6 組（每個 n 的 `<n>_stacka`、`2048_stacka_q`、`2048_stacka_exact`、`8192_stacka_drop`）、R4-4 第一部分的 5 組（只在 n=2048，見下）和第二部分的 3 組（見下），共 41 組、79 對（設定 × 函式；`<n>_paper_legacy` 只跑 BOOTSTRAP） |
| R4-1 的 `<n>_raised` | 升高模數的 preset：`-DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120`，再加 n=2048 的 `-DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8`，或 n=4096／8192 的 `-DKS_QBITS=27`（Param.h 的預設 gadget） |
| R4-3 的 Stack A 列 | `<n>_stacka`：plan 7.1 的 preset，也就是 `<n>_raised` 加上 `-DP2_SCHEDULE=2/A4,3/A4,3/A4`（2048）、`2/A4,3/A4,3/A4,2/A4`（4096）、`2/A4,3/A4,3/A4,3/A4`（8192）；`2048_stacka_q`：2^-100 的點，`-DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DACC_WIDTHS=5,5,5,5,5 -DKS_BQ=4 -DKS_DROP=4 -DP2_SCHEDULE=2/A5,3/A4,3/A5`（對等設定的旗標加上 schedule）；`2048_stacka_exact`：NAND 的 `-DP2_SCHEDULE=2,3,3`（精確的 K = 8 層）；`8192_stacka_drop`：`-DMSG_BITS=2 -DKS_BQ=8 -DKS_DROP=5 -DP2_SCHEDULE=2,3,3,3 -DACC_DROP_BITS=7`（沒標記的層全部 A4） |
| R4-4 的五組（只在 `--full`，n=2048） | `2048_var16_lut2`（`-DACC_PARAM=VAR16 -DENABLE_P2=ON -DMSG_BITS=2`）、`2048_var64_lut3`（`-DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DTWO_KEY_SIGMA=2 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6`）、`2048_var128_lut3`（同上，`-DACC_PARAM=VAR128`）、`2048_qsigma_h35`（`-DACC_PARAM=VAR8 -DENABLE_P2=ON -DTWO_KEY=ON -DHAMMING=35 -DL_POS=8 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=26`）、`2048_kappa2`（`-DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-56 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DLUT_KAPPA=2`）：4 和 8 個 word 的 CBD 金鑰、Q ≥ 2^26、MSG_BITS=3、σ_e 的下限和 κ 在 `FIXED_SEED` 下的決定性，以及各 back end、執行緒數的逐行比對 |
| R4-4 第二部分的三組（只在 `--full`） | `2048_lut3_B`（`-DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=3 -DTWO_KEY=ON -DP_FAIL_CLAIM=-100 -DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8 -DP2_SCHEDULE=2/A5,3/A4,3/A4`）、`2048_lut4_B`（`-DACC_PARAM=VAR64 -DENABLE_P2=ON -DMSG_BITS=4 -DTWO_KEY=ON -DP_FAIL_CLAIM=-94 -DKS_QBITS=26 -DKS_BQ=32 -DKS_DROP=6 -DP2_SCHEDULE=2/E5,3/A6,3/A6`）：n=2048 Phase B 的 3-bit 和 4-bit 2^-94 指令（Q ≥ 2^26 的 K = 8 近似層、4 個 word 的 CBD 金鑰、L > L_Q 的精確第一層）；`8192_4c_13`（`-DPARAM=CONFIG_AMORTIZED_8192 -DACC_PARAM=VAR8 -DENABLE_P2=ON -DTWO_KEY=ON -DHAMMING=23 -DL_POS=10 -DTWO_KEY_QSIGMA_BITS=15 -DP_FAIL_CLAIM=-100 -DKS_QBITS=27 -DP2_SCHEDULE=2/A4,3/A4,3/A4,3/A4`）：n=8192 配 Stack A 的 4c（h = 23、σ_e 的下限）。這些設定在 `FIXED_SEED` 下的決定性，以及各個 back end、`THREADS=4` 的逐行比對；R4-3 b 部分的 K = 8 和近似層的 block 接上之後，用它們逐位元檢查那些 block（VAR64 的 U32、VAR8 的 IFMA52） |

合計 [Exact，數 `CONFIGS`]：`--quick` 6 組設定、12 個「設定 × 函式」；`--full` 41 組設定、79 個「設定 × 函式」（每組跑 BOOTSTRAP 和 FAILURE_PROBABILITY，三組 `<n>_paper_legacy` 只跑 BOOTSTRAP）。

R4-0 的 golden 檔（`S0_a5be0ac.txt`）沒有 `<n>_raised`，拿它來比時這幾組是 `NO-GOLDEN`，不算失敗；R4-1 結束時要另外記一份含這幾組的 golden 檔。R4-3 的 Stack A 列也一樣：拿比 R4-3 舊的 golden 檔（例如 `S3b_b5047b3.txt`）比時，它們是 `NO-GOLDEN`，P2 設定的 FAILURE_PROBABILITY 另外多出 `probe.blind_rotation.*` 的新增行（`[blind rotation]` probe，見下面「程式這邊對應的部分」）；預設的每一行都必須相同。

R4-4 的五組只在 `--full` 矩陣裡：R4-4 之前的 golden 檔（例如 `S3a_6acfae1.txt`）沒有它們，比對時是 `NO-GOLDEN`，不算失敗；R4-4 第一部分接到 R4-2 b 部分之後，另外記了一份含這五組的 golden 檔（`S5a_merged_<commit>.txt`），之後拿它比。R4-4 第二部分的三組也只在 `--full` 矩陣裡：拿 `S5a_merged_<commit>.txt` 或 R4-3 和 R4-4 合併後的 golden（`S45_18670d0.txt`）比時它們是 `NO-GOLDEN`，不算失敗；第二部分結束時另外記一份含這三組的 golden 檔（`S5b_<commit>.txt`），之後拿它比。

R4 最後一步把各分支合併，並把 two-key 的 σ_e 改成用 V_2k = n·W·(σ_e² + 1/12) 推算（V5，見上面 `twokey` 一節）。這會改變 two-key 設定的輸出，所以合併之後另外記了最後一份 golden（`R4final_<commit>.txt`，`--full` 的 41 組），之後都拿它比。拿更舊的 golden（例如 `S5b_<commit>.txt`）比時，有些差異是預期的（組數 [Exact，數 `CONFIGS`]）：
- 自動算 σ_e 的 14 組 two-key 設定：σ_e 變小，所以 F → f_s 切換金鑰的值、輸出的雜湊、量到的雜訊統計都會變；其他金鑰和亂數序列不變。
- `TWO_KEY_SIGMA` 的 2 組：金鑰、雜湊和量到的統計都不變，只有用 V_2k 算出來的數字會變。
- 其他 25 組：每一行都必須相同。

`check` 先檢查 golden 檔，再照同樣的方式跑一次（新的紀錄寫在 `<build>/last_check.txt`），最後和 golden 檔逐行比對：
- 下面幾種情況在編譯之前就拒絕（exit 2）：golden 檔沒有任何紀錄行（空檔，或中斷的 `record` 只留下開頭的註解）；golden 檔裡沒有任何一個選到的設定；golden 檔就是 `<build>/last_check.txt`，或在這次會重建的 `<build>/<名稱>/` 裡面（會被新的紀錄蓋掉或刪掉）。`record` 的輸出檔也不能放在 `<build>/<名稱>/` 裡面。
- 比對的單位是一行：最後一個字是值，前面的字是名稱；同名的行依出現順序編號。值逐字比對，不當成數字：`0` 和 `-0`、`1` 和 `1.0` 不同，只含數字的十六進位雜湊也不會被當成浮點數比較。
- 只比對選到的設定（`--quick`／`--full`，再加上 `--only`）；golden 檔裡其他設定的行不比對，表格後面會印出略過的組數。所以 `--quick` 可以拿 `--full` 的 golden 檔來比。
- 每個設定、每個函式印一行狀態，以及相同、改變、缺少、新增的行數：
  - `PASS`：兩邊都有這一組，沒有改變或缺少的行，新的 build 和執行都成功。
  - `FAIL`：有改變或缺少的行，或新的紀錄裡 build 失敗、exit code 不是 0。兩邊都失敗也算失敗；這些設定另外列在表格後面。
  - `MISSING`：golden 檔有這一組，新的紀錄卻沒有（例如紀錄被截斷），算失敗。
  - `NO-GOLDEN`：golden 檔沒有這一組（例如拿 `--quick` 的 golden 檔跑 `--full`），只要新的 build 和執行成功就不算失敗。
- 沒有任何一組是兩邊都有的（什麼都沒比到）也算失敗。
- 改變或缺少的行會逐行列出；有任何失敗就 exit 1。只在新版本出現的行列為「added」，不算失敗。參數錯誤 exit 2。
- `compare GOLDEN NEW` 用同樣的規則比對兩份已有的紀錄，例如參照版本和新版本各自 `record` 的結果，不必再跑一次。沒有 `--only` 時，golden 檔的每一組都必須出現在 NEW 裡；`--only` 只比對列出的設定（兩份紀錄都沒有的名稱會報錯）。兩個參數是同一個檔案時拒絕。

`record` 遇到 build 失敗或 exit code 不是 0 的設定時，照樣寫完紀錄，但會列出這些設定並 exit 1：這樣的紀錄不能當 golden 檔。

Golden 檔和機器有關（浮點數用 `%.17g` 印出，換 CPU 或編譯器時最後幾位可能不同），所以放在 repo 外面（下面寫成 `<golden 目錄>`）；script 不會把紀錄寫進原始碼目錄。

和沒有 `FIXED_SEED` 的舊 commit 比對時，參照版本要先加上「從環境變數 `NTRU_FIXED_SEED` 讀種子」的修補（第 k 個產生的亂數產生器用 `seed_seq{s, k}`，和這裡的 `FIXED_SEED` 相同），再用 `--env 'NTRU_FIXED_SEED=7'` 執行。舊版本只印 `CIPHERTEXT_HASH`，所以比對的是 BOOTSTRAP 的雜湊；`BITID` 行在新版本都列為 added。

```sh
git worktree add --detach /path/ref_src <參照 commit>      # 再加上種子修補
scripts/bitid.sh record <golden 目錄>/ref_quick.txt --src /path/ref_src --build /path/b_ref --env 'NTRU_FIXED_SEED=7'
scripts/bitid.sh check  <golden 目錄>/ref_quick.txt --build /path/b_new
```

### 多執行緒的檢查（R4-5）

`-DTHREADS=k` 的 build 用 OpenMP 讓一次 bootstrap 由多個執行緒一起算（`docs/IMPROVEMENTS.md` 第 3 節 R4-5）。輸出不論執行緒數和排程都和序列 build 逐位元相同，也沒有任何 `BITID`、`CIPHERTEXT_HASH`、`FAILURE_HASH` 行和執行緒有關，所以多執行緒的 build 直接拿**序列 build 的 golden 檔**比對，每一行都必須相同（沒有改變、缺少的行；也不應該有新增的行）：

```sh
G=<golden 目錄>/S1_7010691.txt     # 序列 build 的紀錄
scripts/bitid.sh check $G --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=4' --build /path/b_thr
scripts/bitid.sh check $G --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=1' --build /path/b_thr
scripts/bitid.sh check $G --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=4 NTRU_THREAD_SCHED=static' --build /path/b_thr
```

- `--cmake '-DTHREADS=4'` 加在每個設定的 cmake 選項後面；`--env` 是執行 `ntru_bench` 時的環境變數：`OMP_NUM_THREADS` 優先於 `THREADS`，`NTRU_THREAD_SCHED` 選排程（`dynamic`，預設；或 `static`）。
- 三次可以用同一個 `--build`：只有 `--env` 不同時，cmake 產生的檔案和編譯選項都相同，make 不會重新編譯，只重跑程式（n=2048 的 quick 矩陣從 322 秒降到 177 秒 [M]）。新的紀錄一律寫在 `<build>/last_check.txt`，下一次 check 會覆寫它；要留下來就先複製。
- 每次執行的報表有一行 `threads:`。紀錄裡每個設定、每個函式多一行註解 `# threads <名稱> <函式> <T> <排程>`（一個執行緒時排程是 `-`；沒有這一行的舊版本是 `?`），`record` 和 `check` 最後印出每種執行緒數、排程各有幾次執行，例如 `threads of the runs (from their threads: report lines): T=4 dynamic in 10 runs`，用來確認真的用了多執行緒。這幾行是註解，不參與比對。
- `LEGACY_BOOTSTRAP` 的設定在 `THREADS` build 裡只有最後的 external key switch 用多執行緒，cmake 會印警告；它的紀錄一樣要每一行相同。
- `BENCH_THREADS`（一個 process 裡輪流對幾個執行緒數計時）不在矩陣裡：它只印計時和一行 `ciphertexts identical across thread counts`，不產生 `BITID` 行。

### Kernel back end 的檢查（R4-2）

每個 kernel back end（`docs/IMPROVEMENTS.md` 第 3 節 R4-2）的輸出都和 `hexl` 逐位元相同，也沒有任何 `BITID`、`CIPHERTEXT_HASH`、`FAILURE_HASH` 行和 back end 有關，所以換一個 back end 的執行直接拿同一份 golden 檔比對，每一行都必須相同（沒有改變、缺少的行；和沒有選項的同一份程式比，也不應該有新增的行）：

```sh
G=<golden 目錄>/S3a_6acfae1.txt    # 6acfae1 的紀錄（R4-2 a 部分，序列 build；b 部分的每個 back end 也和它逐行相同）
scripts/bitid.sh check $G --full --env 'NTRU_KERNELS=auto' --build /path/b_new
scripts/bitid.sh check $G --full --env 'NTRU_KERNELS=avx512' --build /path/b_new
scripts/bitid.sh check $G --quick --env 'HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto' --build /path/b_new
scripts/bitid.sh check $G --quick --cmake '-DKERNELS=AUTO' --build /path/b_auto
scripts/bitid.sh check $G --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=4 NTRU_KERNELS=auto' --build /path/b_thr
```

- `NTRU_KERNELS`（`hexl`、`scalar`、`avx512`、`ifma`、`auto`）在執行時選 back end，`--env` 不同時可以共用同一個 `--build`（make 不會重新編譯）；`--cmake '-DKERNELS=...'` 改變 build 的預設，要另一個 build 目錄。
- 每次執行的報表有一行 `kernels:`，第一個字是實際用的 back end。紀錄裡每個設定、每個函式多一行註解 `# kernels <名稱> <函式> <back end>`（沒有這一行的舊版本、或執行失敗時是 `?`），`record`／`check` 最後印出每種 back end 各有幾次執行，例如 `kernels of the runs (from their kernels: report lines): kernels=avx512 in 51 runs`，用來確認真的用了那個 back end（`auto` 會印出它選到的，例如 `kernels=ifma`，`HEXL_DISABLE_AVX512IFMA=1` 時是 `kernels=avx512`）。這幾行是註解，不參與比對；比 R4-2 舊的紀錄印 `not recorded`。
- R4-2 b 部分起，P2 的層和 P0 的 sign step、CMux 層在 `hexl` 以外的 back end 走 block，報表另外有兩行和 `hexl` 不同（都不是 `BITID` 行，`check` 不比較它們）：`sizes` 行在 P2 的金鑰存成 u32 panel 時寫出實際存的格式和 back end，例如 `BSK 24.26 MiB as u32 panels (ifma; 48.52 MiB as 8-byte words)`（`size.bsk_bytes` 等 `BITID` 行仍是 8-byte 的數字，每個 back end 都相同）；`threads:` 的 context 行的工作區大小包含 block 的工作列。`kernels:` 行的 MAC 一段寫出每種層型走 block 或參照的程式、block 組、金鑰的存取和 digit 列的 forward 模式，以及每個上限的判斷。所以不同 back end 的整份報表只在 `kernels:`、`sizes`、`threads:` 的 context 行和計時的行不同；`hexl`（預設）的 `sizes` 和 context 行和 R4-2 a 部分逐字相同。R4-3 的 schedule build（`P2_SCHEDULE` 或 `ACC_DROP_BITS`）在 `hexl` 以外的 back end 另外多一行 `P2 layers:`（也不是 `BITID` 行），寫出每一層實際走哪一組 block 還是參照的 body（R4-3 b 部分起 K = 8 和近似層也走 block，參照 body 的層寫出 plan 的原因；S4a 時它們一律走參照的 body），`kernels:` 行的 MAC 一段多一段 `schedule shapes (R4-3b): ...`（schedule 的每個形狀的 step）；Stack A 的設定在 `auto` 下每層都有 panel，`sizes` 行是 panel 的大小。
- 指定一個 CPU 沒有的 back end（或被 `HEXL_DISABLE_*` 停用的）時，每次執行都 exit 1，`check` 會把這些設定列為失敗：不會偷偷換成別的 back end。
- `LEGACY_BOOTSTRAP` 的設定也印出解析出的 back end，但原本的 blind rotation 不用 kernel（報表那一行最後註明）；它的紀錄一樣要每一行相同。

### 程式這邊對應的部分

- `-DFIXED_SEED=s`（cmake，非負整數，預設不設）：程式裡每個取樣器第一次使用時建立自己的亂數產生器；第 k 個建立的用 `seed_seq{s, k}` 初始化（`include/Util.h` 的 `make_seeded_rng()`）。整個執行過程（金鑰、密文、雜訊）因此可以重現。cmake 會出 warning，BOOTSTRAP 和 FAILURE_PROBABILITY 的報表也會印一行紅字：**只能用來做比對，絕不能用來產生真正的金鑰**。沒有設定時，程式和原本完全相同（256 bit 的 `random_device` 種子）。
- `CIPHERTEXT_HASH <16 位十六進位>`：BOOTSTRAP 在計時迴圈之後，對 bootstrap 輸出的 n 個係數依序做雜湊。`FAILURE_HASH`：同一個雜湊函式依序套用到 FAILURE_PROBABILITY 每一次試驗的輸出（所有金鑰組，依試驗順序）。兩行在每個 build 都會印出。
- `BITID <名稱> <值>`：執行結束時一起印出，一行一個值，浮點數用 `%.17g`（可以逐位元還原）。包括 `param.*`（R4-1 起含 `param.q_ks`，key switch 的模數）、`gadget.*`、`blind_rotation.*`、`size.*`（位元組）、`model.*`（各 E 項、σ、log2 p_fail）、`two_key.*`、`lut.*`、`claim.*`、`ks.*`（R4-1，只在升高模式：Q′、Q′ 上的 gadget、KSK、E_ms1／E_ms2 和兩個 E_ks 項）、`sec.*`、`ciphertext_hash`、`verification`，以及 FAILURE_PROBABILITY 的 `failure_hash`、`fail.*`（每組金鑰和合併的 count、mean、rms、max，失敗數、r、SE、由實測 RMS 算出的 p_fail）、`probe.*`（每個 probe 的每組金鑰和合併統計）。人看的報表內容不變，只是多了這些行。
- R4-3（Stack A，`docs/IMPROVEMENTS.md` 第 2 節的選項表、第 3 節 R4-3）：cmake 的 `-DP2_SCHEDULE=<層>`（例如 `2/A5,3/A4,3/A5`：第一層 2 bit，之後是 2 或 3 bit 的層，可以有最後的 1-bit 層；`/E<L>`／`/A<L>` 是每層的 gadget）和 `-DACC_DROP_BITS=W`（沒標記的層用預設 gadget 捨去最低位的形式，W 必須是它最低位的寬度）。cmake 檢查寫法、1-bit 層的位置、位元數 = ℓ_pos + 1、W，以及它們不能和 `P2_DERIVE_K0` 一起用的情形（產生金鑰時再檢查一次）；兩個都要 `ENABLE_P2`。沒給時什麼都不加，報表和 `BITID` 行都和以前相同。給了時：
  - 報表的 `blind rotation:` 行寫出 schedule 和每層一行（位元、位移 w、gadget、transform、列數、金鑰數、每個金鑰係數的雜訊和其中捨去的部分）；`noise model` 之後多一行 `P2 schedule terms (h x sum over layers, before (q/Q)^2): E_layers ... (dropped parts ...), E_ACC0 ..., E_ksaut ...`（和 `noise_model.py eval --schedule` 印的一字不差）；安全度的輸入多一行 f_Q 下的 NTRU 樣本數（和同一個 `gadget_Q` 今天的排法比）；`sizes` 行的 BSK 由列數算（h × 列數 × N × 8 byte）。
  - `BITID` 多 `blind_rotation.schedule`、`blind_rotation.layers`、`blind_rotation.rows_per_coeff`，每層 `blind_rotation.layer<m>.{k,shift,gadget,rows,transforms,encv,noise,dropped}`，以及 `model.E_layers`、`model.E_dropped`；原有的行名稱不變，值跟著 schedule（例如 `blind_rotation.encv_per_coeff`、`size.bsk_bytes`、`model.E_p2`）。
- R4-3 的 `[blind rotation]` probe（每個 P2 build 的 FAILURE_PROBABILITY，不只 schedule build）：每次試驗的 bootstrap 拆成 `blind_rotate_p2` 和 `finalize_ntt`（同樣的呼叫，輸出逐位元相同），中間量每個 slot 在 Q 域的 blind rotation 誤差（INTT、加 offset、和 f_Q 的乘積的常數項、減去 round(Q·L/(2p))，和 `experiments/lut_stage_split.cpp` 的算法相同），對模型 σ = √bracket，band [0.85, 1.05]。LUT 鏈裡讀錯的輸入（R4-4：bootstrap 把鏈上的輸入讀成另一個訊息，那個 slot 的誤差是整數個 Q/(2p)）那幾個 slot 不記錄，和其他統計相同（probe 在分出讀錯之後才記錄）。報表多 `[blind rotation]` 的合併、每組金鑰和 band 的行，`BITID` 多 `probe.blind_rotation.*`（count、mean、rms、max、`model_sigma`、`r`）；它不抽亂數、不改任何試驗會讀的狀態，所以 `FAILURE_HASH` 和原有的每一行都不變。
- `NTRU_TESTS=<tag>[,<tag>...]`（執行 TEST 時的環境變數）：只跑列出的測試群組（`ntt`、`decomp`、`gadget`、`p1`、`lazy`、`ep`、`extKS`、`boot`、`p2`、`lut`、`twokey`、`ksraise`（R4-1）、`threads`（R4-5）、`kern-ntt`、`kern-red`、`kern-mac`、`kern-layer`、`kern-boot`、`p4b-bounds`（R4-2）、`seed`、`p4b`、`p4c`、`lut34`（R4-4）、`approx`、`p2k`（R4-3：近似的 gadget；P2 schedule 的層、雜訊和模型）、`lutsched`（R4-4 第二部分：p = 8、16 在 Phase B 的 schedule 下），不分大小寫）；最後印出被略過的群組。名稱寫錯時列出可用的群組並 exit 2。選到的群組在這個 build 全部會被略過時（例如沒有 `FIXED_SEED` 的 build 只選 `seed`），印出原因並 exit 2，不會產生金鑰；一個檢查都沒有執行時也是 exit 2，不會把「0 checks, 0 failed」當成通過。`[seed]` 只在 `FIXED_SEED` build 執行，檢查同一個 process 裡兩次產生的金鑰不同。

## `check_isa.sh`：kernel TU 的指令集與 ODR 檢查（R4-2，T8）

```sh
scripts/check_isa.sh BUILD_DIR [--hexl LIBHEXL_A]
```

讀一個已經編好的 build 目錄（`ntru_bench`，以及 `ntru_kern`、`ntru_lib`、`ntru_bench` 的 object 檔），不會重新編譯。kernel TU 和它們的指令集類別：`scalar.cpp`（scalar）、`avx512.cpp`（avx512）、`ifma.cpp` 和 `ifma_u32.cpp`（ifma；R4-2 b 部分把 ifma back end 的 U32 block 放在第二個 TU，用同樣的編譯選項，兩個 TU 可以平行編譯）。檢查：
1. avx512 和 scalar 類別的 kernel TU 的每個函式（kernel 的 object 檔和 binary 裡）都沒有 `vpmadd52*` 指令：沒有 IFMA 的 AVX-512 CPU 要能跑它們。乘加的 block（R4-2 b 部分）和 NTT engine 一樣，依定義它們的 object 歸屬 TU，所以也在檢查之內。
2. scalar TU 的函式沒有用到 `zmm` 暫存器（可攜的路徑）。
3. ODR：kernel TU 定義的 weak 或 COMDAT 符號，沒有一個也被這次連結的其他 TU 定義：其他的 kernel TU、`ntru_lib` 和 `ntru_bench` 的其他 object 檔，以及 `libhexl.a`。否則 linker 可能只保留其中一份，例如用 AVX-512 編出來的那份，再讓每個呼叫者都用它（`docs/IMPROVEMENTS.md` 第 3 節 R4-2 的 ODR 規則）。兩個 kernel TU 共用的 inline 函式（例如放在它們都 include 的 header 裡）也算違反。

另外確認檢查本身有看到東西：binary 裡要有每個編了的 kernel TU 的函式，兩個 ifma TU 的函式裡都要有 `vpmadd52` 指令。函式屬於哪個 TU 看它定義在哪裡，不看名稱：kernel object 裡的每個函式都屬於那個 TU（`kern::<isa>`、它的匿名 namespace，或任何其他名稱，例如全域的 helper）；binary 裡的函式，名稱是哪個 kernel object 定義的函式（object 的每個 FUNC 符號，包括 local 的），就屬於那個 TU，兩個 kernel object 都定義的名稱兩邊都算。全部通過時 exit 0，有違反時印出函式或符號並 exit 1，參數或檔案有問題時 exit 2。

- 需要 `objdump`、`readelf`、`c++filt`，以及看得懂 LTO object 的 `gcc-nm`（`ntru_lib` 用 `-flto` 編譯；可以用 `NM=...` 換）。
- `libhexl.a` 預設從 `CMakeLists.txt` 的 `HEXL_DIR`（`/usr/local/`）找，`--hexl` 可以指定。
- 輸出每個 kernel object 和 binary 裡各 TU 的函式數、指令數、`vpmadd52` 和 `zmm` 的個數，以及每個 kernel TU 的 weak／COMDAT 符號數（現在都是 0：`include/kernels/impl.h` 的內容都在各 TU 自己的匿名 namespace 裡）。
- 資訊（不是檢查，R4-2 b 部分）：每個 kernel TU 裡 K = 4、MIDDLE 形狀、有自己 D 的 scatter block（2-bit 層的熱點）每個 slot vector 讀寫 stack 的 `zmm` 次數（spill），依 MAC 算術、D 和 K_0 存的（`s`）或推出的（`d`）列出，例如 `ifma: MacIFMA52: ... D5s=0 D4s=0 ...`。IFMA52、K_0 存的、D ≤ 5 的 block 有 spill 時印 WARNING（設計要它們是 0；U32 的 block 本來就有 spill，只記錄）。R4-3 b 部分起表裡也列出 K = 8（S = 8，key-major 的順序）和近似 gadget 的 MIDDLE scatter body（`K8`、`K8 approximate`、`K4 approximate`；它們自己 D 的 body 只有 D = 3、4，所以只有 `D3s`、`D4s`），IFMA52 的 K = 8 body 有 spill 時也印 WARNING（設計是 0），`--show-all-symbols` 會解開相同程式碼的合併（近似的 MIDDLE body 是精確那一個的別名）。f3fd0b4 的數字 [M，靜態計數，blocks、reviewer、validator 的 build 都相同]：IFMA52 的 K8 `D3s=0 D4s=0`（精確和近似）、K4 近似 0／0；avx512 的 U32 K8 43／43、K4 近似 `D3s=20 D4s=46`；ifma 的 U32 K8 52／52、K4 近似 `D3s=30 D4s=62`。
- R4-2 審查後（`docs/IMPROVEMENTS.md` 第 3 節 R4-2「審查與修正」）：以前函式依 mangled name 分類，只看 `kern::scalar`、`kern::avx512`、`kern::ifma` 開頭的函式；ODR 只和非 kernel 的 object、`libhexl.a` 比。所以 avx512 TU 裡全域 namespace 的 IFMA 函式，以及 scalar 和 avx512 兩個 TU 共用的 inline 函式，都會被當成 PASS。現在這兩種都會報出來 [M]（兩個在 repository 外故意改壞的 build：以前 PASS、exit 0，現在 FAIL、exit 1）。

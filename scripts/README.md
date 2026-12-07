# scripts/noise_model.py：雜訊、成本與參數模型

依設計文件「NTRU Amortized Bootstrapping 實作改進方向」（現況基準、P0-C、P1、P2、必修項目、附錄）實作：

- 雜訊模型：論文版（E_ksaut 算 h·ℓ_pos 次）、修正版（P0-C，只算 1 次）、P2 版（h·(4a+b)·ΔE_ep）
- 主迴圈 transform 次數（legacy／P0-A／P2）、逐點乘加、EncV 數、金鑰大小、P0-A 之後的成本模型
- Rejection sampling 的精確 p_acc 與 δ = −log2 p_acc（大整數，和 C++ keygen 同一條規則，含最後一項）
- Joint search 骨架、estimator 的輸入與紀錄樣板
- P3-C 多位元 LUT：訊息在 Z_p（p = 2^k）時的雜訊、p_fail，以及各參數組需要的 external KS gadget（`lut`）
- P3-A two-key：F → f_s 這次 key switch 的雜訊、它在 p_fail 裡的位置，以及各參數組能用的最大 σ_e（`twokey`）
- R4-1 升高模數的 external key switch：accumulator 從 Q 換到 Q′、在 Q′ 用 F 做 key switch、再換到 q 的雜訊（`eval`／`lut`／`twokey` 的 `--ks-qbits`），以及新實例 S4 的 estimator 輸入（`estimator-inputs` 第 5 節）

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
python3 scripts/noise_model.py selftest            # 內部一致性（含 p_acc 對暴力枚舉、R4-1 對 C++ 報表）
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
V_2k = n · W · σ_e²       W = Σ_l E[d_l²]；base 2 用 NAF digit，W 是置中均勻 x mod q 的平均 NAF weight（約 ℓ/3）
NAND：p_fail = erfc((q/16 − 5/4) / sqrt(2 (E_out + V_2k/4)))      LUT：分母的變異數加上 V_2k
```

NAND 用 V_2k/4，是因為論文的公式把兩個輸入的和當成 4·E_out（每個輸出 q/16），獨立的 key switch 雜訊加在這個和上。base 2 不用一般的平衡 digit {−1, 0}：它的平均是 −1/2，乘上固定的 e_l 之後，每個係數會留下隨金鑰而定的偏移（單一金鑰下 RMS 可以差到 ±35%）。NAF 的 digit 在 {−1, 0, 1}、平均 0，W 也從 ℓ/2 降到約 ℓ/3。更大的 base 一樣有這個問題，而且最高位 digit 很不均勻（平均可到 −B/4），所以程式只用 base 2。

`twokey` 對每個 n、accumulator 組、blind rotation 和 h（論文的 h 與文件的 35／26／23），列出達到 2^-64 和 2^-100 時 σ_e 的上限、對應的 q/σ_e，以及文件的經驗法則（V_2k = 2·E_out）會得到的 p_fail。`delta` 欄是 rejection sampling 的 δ，h 變小時會變大；δ 超過 4 bit 時（n=2048、h=35），另外列一行 ℓ_pos + 1 的結果（C++ 用 `-DL_POS=` 設定）。

q/(4p) 是半個格子。κ 是下一次 bootstrap 的輸入由幾個輸出相加而成：輸出直接當輸入時 κ = 1，兩個輸出相加（例如 p = 4 時用 a + b 做二輸入閘）時 κ = 2。`lut` 對每個 n、accumulator 組（paper、VAR2／4／8）、blind rotation（P0 用修正版模型，P2 用 P2 模型並把奇數層的 E_ksaut 算一次，和 C++ 相同）和 p，列出目前 KS gadget 下的 σ 與 p_fail，以及達到 2^-64、2^-100 所需最短的 KS gadget，和它相對二元版本的每 message 成本。k = 1 那幾列用 NAND 的公式。

`-D` 給的是 Param.h 裡測試的 macro 名稱，不是 CMake 選項名稱：CMake 的 `-DKS_BQ=b -DKS_DROP=d` 對應 `eval` 的 `--Bq b --drop d`（或 `-D KS_BQ_OVERRIDE=b -D KS_DROP_OVERRIDE=d`，兩個都要給），`-DHAMMING=` 對應 `-D HAMMING_OVERRIDE=`，`-DL_POS=` 對應 `-D LPOS_OVERRIDE=`，`-DKS_QBITS=b` 對應 `-D KS_QBITS_OVERRIDE=b`（或 `--ks-qbits b`，見下面「R4-1」一節）。Param.h 沒用到的 `-D` 名稱會印出警告，不會生效。比對時不看 Param.h 的註解：R4-1 的註解提到 `KS_BQ`，所以這是必要的；以前只出現在註解裡的名稱（例如 `ACC_WIDTHS`）現在也會警告。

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
  - 三個 preset 的 σ、σ_e（2^-122）、σ_e = 1 時的 p_fail、E_ms1、E_ms2 和兩個 E_ks 項，和 C++ 報表的 `BITID` 值相對誤差 < 10^-9（實際 ≤ 2·10^-16）。印出的位數：σ 4496.4／8736.2／25644.8，σ_e 4.97／15.40／43.82（2^-122）和 7.15／16.96／46.25（2^-120），KSK 的位元組數。
  - `-D KS_QBITS_OVERRIDE` 的讀法（補上預設 gadget），以及 `check()` 的三種拒絕。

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

- 金鑰大小不含容器開銷。BSK 和 ksk_aut 用 8-byte word 計；external KSK 從 P3-B 起用 4-byte word 計（`tables` 和論文對照的那幾格仍用 8-byte）。論文的「MB」是 MiB，而且量測時含 `sizeof(Poly)` 與 vector 開銷，約多 1%。P2 表的 BSK（約 39／34／29）等於論文實測 BSK × EncV 比 × 4/5；原始字數是 38.81／34.00／28.44 MiB。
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
| `--quick` | n=2048：`2048_paper_p0`（論文參數、P0）、`2048_var8_p2`（`-DACC_PARAM=VAR8 -DENABLE_P2=ON`）、`2048_var8_p2_lut2`（再加 `-DMSG_BITS=2`）、`2048_var8_p2_twokey`（再加 `-DTWO_KEY=ON`）、`2048_raised`（R4-1，見下） |
| `--full` | n = 2048／4096／8192 各 9 組：`<n>_paper_p0`、`<n>_var8_p0`（`-DACC_PARAM=VAR8`）、`<n>_var8_p2`、`<n>_var8_p2_lut2`、`<n>_var8_p2_twokey`、`<n>_parity`（`docs/COMPARISON.md` 第 9 節的 2-bit 對等設定）、`<n>_var8_p2_k0`（再加 `-DP2_DERIVE_K0=ON`）、`<n>_paper_legacy`（`-DLEGACY_BOOTSTRAP=ON`，只跑 BOOTSTRAP）、`<n>_raised`（R4-1） |
| R4-1 的 `<n>_raised` | 升高模數的 preset：`-DACC_PARAM=VAR8 -DENABLE_P2=ON -DMSG_BITS=2 -DTWO_KEY=ON -DP_FAIL_CLAIM=-120`，再加 n=2048 的 `-DKS_QBITS=26 -DKS_BQ=64 -DKS_DROP=8`，或 n=4096／8192 的 `-DKS_QBITS=27`（Param.h 的預設 gadget） |

R4-0 的 golden 檔（`S0_a5be0ac.txt`）沒有 `<n>_raised`，拿它來比時這幾組是 `NO-GOLDEN`，不算失敗；R4-1 結束時要另外記一份含這幾組的 golden 檔。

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

Golden 檔和機器有關（浮點數用 `%.17g` 印出，換 CPU 或編譯器時最後幾位可能不同），所以放在 repo 外面，例如 `/home/user/builds/golden/`；script 不會把紀錄寫進原始碼目錄。

和沒有 `FIXED_SEED` 的舊 commit 比對時，參照版本要先加上「從環境變數 `NTRU_FIXED_SEED` 讀種子」的修補（第 k 個產生的亂數產生器用 `seed_seq{s, k}`，和這裡的 `FIXED_SEED` 相同），再用 `--env 'NTRU_FIXED_SEED=7'` 執行。舊版本只印 `CIPHERTEXT_HASH`，所以比對的是 BOOTSTRAP 的雜湊；`BITID` 行在新版本都列為 added。

```sh
git worktree add --detach /path/ref_src <參照 commit>      # 再加上種子修補
scripts/bitid.sh record /home/user/builds/golden/ref_quick.txt --src /path/ref_src --build /path/b_ref --env 'NTRU_FIXED_SEED=7'
scripts/bitid.sh check  /home/user/builds/golden/ref_quick.txt --build /path/b_new
```

### 多執行緒的檢查（R4-5）

`-DTHREADS=k` 的 build 用 OpenMP 讓一次 bootstrap 由多個執行緒一起算（`docs/IMPROVEMENTS.md` 第 3 節 R4-5）。輸出不論執行緒數和排程都和序列 build 逐位元相同，也沒有任何 `BITID`、`CIPHERTEXT_HASH`、`FAILURE_HASH` 行和執行緒有關，所以多執行緒的 build 直接拿**序列 build 的 golden 檔**比對，每一行都必須相同（沒有改變、缺少的行；也不應該有新增的行）：

```sh
G=/home/user/builds/golden/S1_7010691.txt     # 序列 build 的紀錄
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
G=/home/user/builds/golden/S2_40678cc.txt     # 40678cc 的紀錄（序列 build）
scripts/bitid.sh check $G --full --env 'NTRU_KERNELS=auto' --build /path/b_new
scripts/bitid.sh check $G --full --env 'NTRU_KERNELS=avx512' --build /path/b_new
scripts/bitid.sh check $G --quick --env 'HEXL_DISABLE_AVX512IFMA=1 NTRU_KERNELS=auto' --build /path/b_new
scripts/bitid.sh check $G --quick --cmake '-DKERNELS=AUTO' --build /path/b_auto
scripts/bitid.sh check $G --full --cmake '-DTHREADS=4' --env 'OMP_NUM_THREADS=4 NTRU_KERNELS=auto' --build /path/b_thr
```

- `NTRU_KERNELS`（`hexl`、`scalar`、`avx512`、`ifma`、`auto`）在執行時選 back end，`--env` 不同時可以共用同一個 `--build`（make 不會重新編譯）；`--cmake '-DKERNELS=...'` 改變 build 的預設，要另一個 build 目錄。
- 每次執行的報表有一行 `kernels:`，第一個字是實際用的 back end。紀錄裡每個設定、每個函式多一行註解 `# kernels <名稱> <函式> <back end>`（沒有這一行的舊版本、或執行失敗時是 `?`），`record`／`check` 最後印出每種 back end 各有幾次執行，例如 `kernels of the runs (from their kernels: report lines): kernels=avx512 in 51 runs`，用來確認真的用了那個 back end（`auto` 會印出它選到的，例如 `kernels=ifma`，`HEXL_DISABLE_AVX512IFMA=1` 時是 `kernels=avx512`）。這幾行是註解，不參與比對；比 R4-2 舊的紀錄印 `not recorded`。
- 指定一個 CPU 沒有的 back end（或被 `HEXL_DISABLE_*` 停用的）時，每次執行都 exit 1，`check` 會把這些設定列為失敗：不會偷偷換成別的 back end。
- `LEGACY_BOOTSTRAP` 的設定也印出解析出的 back end，但原本的 blind rotation 不用 kernel（報表那一行最後註明）；它的紀錄一樣要每一行相同。

### 程式這邊對應的部分

- `-DFIXED_SEED=s`（cmake，非負整數，預設不設）：程式裡每個取樣器第一次使用時建立自己的亂數產生器；第 k 個建立的用 `seed_seq{s, k}` 初始化（`include/Util.h` 的 `make_seeded_rng()`）。整個執行過程（金鑰、密文、雜訊）因此可以重現。cmake 會出 warning，BOOTSTRAP 和 FAILURE_PROBABILITY 的報表也會印一行紅字：**只能用來做比對，絕不能用來產生真正的金鑰**。沒有設定時，程式和原本完全相同（256 bit 的 `random_device` 種子）。
- `CIPHERTEXT_HASH <16 位十六進位>`：BOOTSTRAP 在計時迴圈之後，對 bootstrap 輸出的 n 個係數依序做雜湊。`FAILURE_HASH`：同一個雜湊函式依序套用到 FAILURE_PROBABILITY 每一次試驗的輸出（所有金鑰組，依試驗順序）。兩行在每個 build 都會印出。
- `BITID <名稱> <值>`：執行結束時一起印出，一行一個值，浮點數用 `%.17g`（可以逐位元還原）。包括 `param.*`（R4-1 起含 `param.q_ks`，key switch 的模數）、`gadget.*`、`blind_rotation.*`、`size.*`（位元組）、`model.*`（各 E 項、σ、log2 p_fail）、`two_key.*`、`lut.*`、`claim.*`、`ks.*`（R4-1，只在升高模式：Q′、Q′ 上的 gadget、KSK、E_ms1／E_ms2 和兩個 E_ks 項）、`sec.*`、`ciphertext_hash`、`verification`，以及 FAILURE_PROBABILITY 的 `failure_hash`、`fail.*`（每組金鑰和合併的 count、mean、rms、max，失敗數、r、SE、由實測 RMS 算出的 p_fail）、`probe.*`（每個 probe 的每組金鑰和合併統計）。人看的報表內容不變，只是多了這些行。
- `NTRU_TESTS=<tag>[,<tag>...]`（執行 TEST 時的環境變數）：只跑列出的測試群組（`ntt`、`decomp`、`gadget`、`p1`、`lazy`、`ep`、`extKS`、`boot`、`p2`、`lut`、`twokey`、`ksraise`（R4-1）、`threads`（R4-5）、`kern-ntt`、`kern-red`、`kern-mac`、`p4b-bounds`（R4-2）、`seed`，不分大小寫）；最後印出被略過的群組。名稱寫錯時列出可用的群組並 exit 2。選到的群組在這個 build 全部會被略過時（例如沒有 `FIXED_SEED` 的 build 只選 `seed`），印出原因並 exit 2，不會產生金鑰；一個檢查都沒有執行時也是 exit 2，不會把「0 checks, 0 failed」當成通過。`[seed]` 只在 `FIXED_SEED` build 執行，檢查同一個 process 裡兩次產生的金鑰不同。

## `check_isa.sh`：kernel TU 的指令集與 ODR 檢查（R4-2，T8）

```sh
scripts/check_isa.sh BUILD_DIR [--hexl LIBHEXL_A]
```

讀一個已經編好的 build 目錄（`ntru_bench`，以及 `ntru_kern`、`ntru_lib`、`ntru_bench` 的 object 檔），不會重新編譯。kernel TU 和它們的指令集類別：`scalar.cpp`（scalar）、`avx512.cpp`（avx512）、`ifma.cpp` 和 `ifma_u32.cpp`（ifma；R4-2 第二部分把 ifma back end 的 U32 block 放在第二個 TU，用同樣的編譯選項，兩個 TU 可以平行編譯）。檢查：
1. avx512 和 scalar 類別的 kernel TU 的每個函式（kernel 的 object 檔和 binary 裡）都沒有 `vpmadd52*` 指令：沒有 IFMA 的 AVX-512 CPU 要能跑它們。乘加的 block（R4-2 第二部分）和 NTT engine 一樣，依定義它們的 object 歸屬 TU，所以也在檢查之內。
2. scalar TU 的函式沒有用到 `zmm` 暫存器（可攜的路徑）。
3. ODR：kernel TU 定義的 weak 或 COMDAT 符號，沒有一個也被這次連結的其他 TU 定義：其他的 kernel TU、`ntru_lib` 和 `ntru_bench` 的其他 object 檔，以及 `libhexl.a`。否則 linker 可能只保留其中一份，例如用 AVX-512 編出來的那份，再讓每個呼叫者都用它（`docs/IMPROVEMENTS.md` 第 3 節 R4-2 的 ODR 規則）。兩個 kernel TU 共用的 inline 函式（例如放在它們都 include 的 header 裡）也算違反。

另外確認檢查本身有看到東西：binary 裡要有每個編了的 kernel TU 的函式，兩個 ifma TU 的函式裡都要有 `vpmadd52` 指令。函式屬於哪個 TU 看它定義在哪裡，不看名稱：kernel object 裡的每個函式都屬於那個 TU（`kern::<isa>`、它的匿名 namespace，或任何其他名稱，例如全域的 helper）；binary 裡的函式，名稱是哪個 kernel object 定義的函式（object 的每個 FUNC 符號，包括 local 的），就屬於那個 TU，兩個 kernel object 都定義的名稱兩邊都算。全部通過時 exit 0，有違反時印出函式或符號並 exit 1，參數或檔案有問題時 exit 2。

- 需要 `objdump`、`readelf`、`c++filt`，以及看得懂 LTO object 的 `gcc-nm`（`ntru_lib` 用 `-flto` 編譯；可以用 `NM=...` 換）。
- `libhexl.a` 預設從 `CMakeLists.txt` 的 `HEXL_DIR`（`/usr/local/`）找，`--hexl` 可以指定。
- 輸出每個 kernel object 和 binary 裡各 TU 的函式數、指令數、`vpmadd52` 和 `zmm` 的個數，以及每個 kernel TU 的 weak／COMDAT 符號數（現在都是 0：`include/kernels/impl.h` 的內容都在各 TU 自己的匿名 namespace 裡）。
- 資訊（不是檢查，R4-2 第二部分）：每個 kernel TU 裡 K = 4、MIDDLE 形狀、有自己 D 的 scatter block（2-bit 層的熱點）每個 slot vector 讀寫 stack 的 `zmm` 次數（spill），依 MAC 算術、D 和 K_0 存的（`s`）或推出的（`d`）列出，例如 `ifma: MacIFMA52: ... D5s=0 D4s=0 ...`。IFMA52、K_0 存的、D ≤ 5 的 block 有 spill 時印 WARNING（設計要它們是 0；U32 的 block 本來就有 spill，只記錄）。
- R4-2 審查後（`docs/IMPROVEMENTS.md` 第 3 節 R4-2「審查與修正」）：以前函式依 mangled name 分類，只看 `kern::scalar`、`kern::avx512`、`kern::ifma` 開頭的函式；ODR 只和非 kernel 的 object、`libhexl.a` 比。所以 avx512 TU 裡全域 namespace 的 IFMA 函式，以及 scalar 和 avx512 兩個 TU 共用的 inline 函式，都會被當成 PASS。現在這兩種都會報出來 [M]（兩個在 repository 外故意改壞的 build：以前 PASS、exit 0，現在 FAIL、exit 1）。

# PR #1000 の V 検証「要修正」（Major 2・Minor 4）の直し：Lean の欄を紙に合わせる

副：T-1009-z3
枝：t/1001-lean-mado（出発点 `d3a145fab33cf2e28ba030926c47a7f4b655de64`）
先に見た物：V 検証の記録（commit `0240728b009cc415a9f5570280e699df079638ad` の `design/checks/V_1000_dokuritsu2.md`）、主の頼みの文。下の直しの形は、その指摘を見た後の物で、独立の導出ではない

**読んだ版**：出発点の `formal/`・`docs/notes/192_local_balance_theorem.md`（1・2・5・9・10 節、4 節 (d)、7 節の該当の行）・`docs/notes/187_crest_convergence_theorem.md`（3.2〜3.3 節・5.1 節の (j0)〜(j4) と (ω4)・5.2 節・6 節の該当の行）。

## 1. 直す文（証明の前に固定した。前 → 今）

### M1：`G_n` と `β_n^Θ` の受け手
192 の今の `Ξ_n` は `‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹} + G_n`、`G_n = (1 + log M)(h⁴g_n + τ^{−1}β_n^Θ)`。`G_n` は 1 歩ごとには抑えられず、和だけ（`p ≤ 4` で `Σ_nτG_n ≤ Ch^{p−1/2}`）。192 の 9 節の (Z2) は、全部の列に `Cβ_n^Θ`（`j_n^頂` と `c_n`）、最大の列に `CM^{1/2}β_n^Θ` を足す（和は `Ch^p`・`Ch^{p−1/2}`）。

| 所 | 前 | 今 |
| --- | --- | --- |
| `BudgetNow.GapRun` | 欄 `Λ ρ Ξ ω` | 欄 `β`（`C·β_n^Θ`）・`Gn`（`G_n`）を足す |
| `GapConsts`・`Valid` | 10 個 | `Kβ`（`Σβ_n ≤ K_βh^p`）・`KG`（`Στ G_n ≤ K_Gh^{p−1}`）を足す |
| `Z2AllParts.parts`・`TotalLinkΩ.gap` | `J_n ≤ … + ω_n` | `J_n ≤ … + ω_n + β_n`、欄 `β_sum`。定数 `KJall` に `+K_β` |
| `Z2MaxParts.parts` | `J_n^∞ ≤ … + h^{−1/2}ω_n` | `… + h^{−1/2}ω_n + h^{−1/2}β_n`、欄 `β_sum`。`KJmax` に `+K_β` |
| `TotalRows`（10 節の (R4)） | `C₄τhX_n + C_ξτ‖ξ_θ‖ + C₄τh^{3/2}A_n` | `+ C₄τh·G_n`（引数 `Gn`） |
| `total_chain`・`total_conclusion` | — | 右辺に `C₄·hΣ_nτG_n`（結論の式では `h·y`、`y` ＝相に共通の `ΣτG_n` の上界） |
| `total_order_Ω`・`total_order`・`order_total_Ω/_R/order_total`・`TotalLinkΩ` | — | 仮定に和 `Σ_nτG_n ≤ K_Gh^{p−1}` を 1 つ足し、`CS0`・`CS` に `+C₄K_G`。**結論の次数 `h^p` は同じ** |
| `ConvergenceChain.crest_N3_now` | 1 歩 `Ξ_n ≤ C_Ξh^{−1}(max𝓔 + X)` | 1 歩 `Ξ_n ≤ C_Ξh^{−1}(max𝓔 + X) + G_n` と、和 `Σ_nτG_n ≤ K_Gh^{p_b−1}`。結論の `K` に `+K_G` |
| 段 1 の (N3) を和で置く文（`L_*_Ω`・`crest_budget*_Ω`） | — | 文は替えない。注の `Ξ_n` の字だけ |
| 例 | `G_n` の欄が無い | `G_n ≠ 0`・`β_n ≠ 0` の例 |

仮定の向き：1 歩の行は弱くなる（右辺に項が増える）。その代わり、紙が示す和の限りを仮定に足す（`G_n = β_n = 0` と置けば前の文）。

### M2：(E2) なしの数えも窓の下
187 の【出 5】の `N_n ≤ C/h` は、帰納の窓の下の文。

| 所 | 前 | 今 |
| --- | --- | --- |
| `convergence_win_noE2` | `CoreRows c R → SwRow c s R → R.Nsw ≤ C_ch^{−3} →`（窓なし）`InWin … Σb_n → …` | `convergence_win_E2` と同じ形：行は実の数 `cnt M` で読み、`cnt M ≤ C_ch^{−3}` と `Σ_{n<M}b_n ≤ B` は `InWin (q+μ)`。結論に、窓の形の上界・走りの全部での実の数・`Σb_n` の限りを足す。量化の順は `C_c → K → C_w → h₁ → h₀ → 走り`、`C_w` の式は文に出す |
| `core_of_win_noE2`（新しい） | 無し | 窓の中だけの限り ⇒ `Core`・`SwRow`・`cnt N ≤ C_ch^{−3}`・誤差の上界 2 つ。下流（`convergence_count_noE2`・`crest_*_noE2`・`prop_E_noE2`・`*_noE2_partner`・`*_noE2_fine`）の仮定を出す橋 |
| 「条件なしの数え」の字 | (E2) も窓も要らない、と読める | 「(E2) なしの数え」。(E2) が要らないの意味だけ。窓は要る |

窓の幅：`Σb_n` の窓 `𝓔_k ≤ w·h^{q+μ}`（`q = 5/2`、`q + μ ≤ 7/2`）をそのまま使う。187 の 6 節の窓（2 行めの `h^{−5/2}𝓔 → 0`。(E2) なしは `𝓔 ≤ Kh^{3.5}`、残差つきは `K(h^{3.5} + R)`・`R ≤ c₀h^{5/2+δ}`）に合う：`μ > 0` なら `h^{−5/2}·wh^{5/2+μ} → 0`、`q + μ ≤ 7/2` なら `h^{3.5} ≤ h^{q+μ}`。

### Minor
- m1：端 `(p, q) = (4.5, 4)` は、標本の数 `≍ 1/h` の列では (N3) が成らず空の文（192 の 2・3 節の断り）、を `BudgetChain` の `q` の注と README に。
- m2：`SwitchRows.Tab.Pg` を、1 歩ごとの `‖Pg_n‖ ≤ C_Pτh⁴` から、2 乗の和 `Σ_{n<M}‖Pg_n‖² ≤ C_P²T·τh⁸` に（弱い側。`‖Pg_n‖ ≤ τh⁴γ_n`・`Στγ_n² ≤ C` の形）。定数 `P_F` は替わらない。
- m3：不要（主の判断）。
- m4：`Core.ym_mem` の注に、結びの残差が 0 でない時は紙の補助の場 `ȳ = y − z`（187 の【量 3】）で読む、の断り。

## 2. 直しの結果

**結論：M1・M2・m1・m2・m4 の全部を、1 節の表のとおりに、欄を紙に合わせる道で閉じた。** 結論の次数と、定数の依り方（走りの全称の前に決まる事）は替わっていない。定数の式には `K_β`・`K_G`（和の仮定の定数）が足された。187・192 の字は替えていない。

- M1：`nonvacuous_total` の例は `G_n > 0`・`β_n > 0` で、2 つの和の仮定がどちらも等号。`nonvacuous_now`・`nonvacuous_total_Ω` は新しい欄の形に直した。
- M2：`core_of_win_noE2` と、`convergence_win_E2` と同じ形の `convergence_win_noE2`。量化の順は `c・s・C_c → K・K_D・C_w → h₁ → h₀ → 走り`（文に出ている）。`nonvacuous_win` は、(E2) ありと、なしの両方の仮定を同じ走りで満たす。
- m1：`BudgetChain` の頭の注と `q` の欄の注、README の (73)。m2：和の形で閉じた（定数は同じ）。m3：不要（主の判断）。m4：`Core.ym_mem` の注。
- 見回りで見つけて直した物：`ResidualLines.Bounds` の (R4-c)(R4-g)（3 節）。

### 仮定の向き
| 所 | 前の文と比べて |
| --- | --- |
| `Z2MaxParts`・`Z2AllParts`・`TotalLinkΩ.gap`・`TotalRows` の (R4)・`crest_N3_now` の 1 歩の行 | 弱い（右辺に `β_n`・`G_n` の項が増えた） |
| 同じ文の、和の仮定 `Σ_nβ_n ≤ K_βh^p`・`Σ_nτG_n ≤ K_Gh^{p−1}` | **足した**（前は無い。`β_n = G_n = 0`・`K_β = K_G = 0` と置けば前の文なので、全体では前の文を含む） |
| `convergence_win_noE2` の数え | 弱い（窓なし → 窓の中だけ。行は実の数 `cnt M` で読む） |
| 同じ文の、窓の定数 `C_w` | 式が替わった（前は束 `c` の `K·s` の形で文に出ず、今は `K(1 + c₂² + c₀ + √C_c)` と文に出る）。窓の線 `h₁` は前から任意の正の関数なので、強弱の差ではない |
| `SwitchRows.Tab.Pg` | 弱い（1 歩ごと → 2 乗の和。`Mτ ≤ T` で前の行から出る） |
| `ResidualLines.Bounds.rc`・`rg` | 弱い（`h²τ³ → τ³`、`h⁷ → h⁶`。`h ≤ 1` で前の行から出る）。`C₄` の式は同じ |

強めた仮定は無い。

### 名
- 足した：`ConvergenceChain.Consts.Cwin3`・`ConvergenceChain.core_of_win_noE2`、欄 `GapRun.β`・`GapRun.Gn`・`GapConsts.Kβ`・`GapConsts.KG`（`Valid` も）・`Z2MaxParts.β_sum`・`Z2AllParts.β_sum`・`TotalLinkΩ.β_sum`・`TotalLinkΩ.G_sum`。
- 消えた：無い（替えた 7 つのファイルの宣言の名を、`d3a145fa` と機械で比べた）。
- 文が替わった（名は同じ）：1 節の表の物と、`ResidualLines.Step.part_c_mid`・`part_c`・`part_g`、`Consts.CS0`・`Consts.CS`（引数 `KG`）とその補題、例 `exJ_total`・`nonvacuous_win`・`nonvacuous_total`・`nonvacuous_total_Ω`。`nonvacuous_now` は、文の字は同じで、中の構造体の欄が増えた。

## 3. 見回り：同じ 2 つの型が、ほかの欄に無いか
(ア) 紙では窓の下の文を、窓なしで置いた欄。(イ) 紙では時間の 2 乗平均か歩の和だけの物を、1 歩ごとに置いた欄。1 人（この副）が欄を 1 つずつ見た。

| 構造体 | (ア) | (イ) |
| --- | --- | --- |
| `Core` | `T`・`Rem` は窓つき。`b_sum`・`Nsw_small` は窓なしで、紙では窓の下 → `core_of_win_E2`・`core_of_win_noE2` で受ける（注に書いた）。ほか（始めの値・方式の等式・符号・(S)・残差の線）は設定か定め | 無し |
| `CoreRows` | 上の 2 つを外した物。無し | 無し |
| `SwRow`・`JRow`・`GRow` | 窓つき | 無し（和か端の値） |
| `Tab` | 窓つき（`cnt_sum` は数の定め） | **`Pg` → m2 で直した**。ほかの `h⁴` の行は 2 乗平均の列 `ρ_n` を通す |
| `RemChain.RowsAt`・`Rows` | 窓つき | 無し（`r′`・`Pg` は 2 乗平均の列 `ρ_n`・`γ_n`、反復の残りは和） |
| `StageLink.Rows` | 窓つき | 無し（4′ 行は紙も 1 歩ごと） |
| `ERow` | 窓つき | 無し（`‖g_n‖ ≤ C_gτ²` は、紙が圧力の勾配を各時刻で有界とする） |
| `HorizonPartner.Partner`・`PartnerFine` | 窓つき | 無し |
| `Link`・`LocalBase`・`LocalAllΩ`・`LocalMaxΩ` | 窓の字は無いが、使うのは段 2 の結論（誤差の大きさ）の後で、輪は無い（`Link` は窓つきの行から `StageLink.link_of_rows` で出る） | (R4) は `Ξ_n` の中の `G_n` で受け、(N3) は和の仮定。文は替えない（注の字だけ） |
| `TotalLinkΩ` | 同 | **`rows` の (R4)・`gap` → M1 で直した**。`‖ξ_θ‖_{H¹}` の行は紙の (2.5) も 1 歩ごと |
| `GapRun`・`Z2MaxParts`・`Z2AllParts` | 同 | **`β_n^Θ` が無かった → M1 で直した**。`Z2MaxParts` の滑らかな分 `C_sτh⁴` の、2 乗平均でしか読めない所は、和だけの列 `β` に入れて読む（欄の注） |
| `ResidualLines.Bounds`（頼みの一覧の外。(R4) の部品なので見た） | 1 箱の行で、窓の話は `Ξ_n`・`X_n` の側 | **`rc`（`Ch²τ³`）・`rg`（`h⁷`）は、192 の 7 節が「歩ごとには言えていない」と書く冪 → 軽いので直した**。**残り：`rf`（`h⁶`）・`rh`（`h^{11.5}`）・`ri`（`h⁸`）は、紙が歩ごとに見たのは「余りが 2 以上在る事」だけで、冪そのものは確かめていない → 直さずに主へ**（紙の字が決まれば `rc`・`rg` と同じ形で弱められる） |

見ていない所：`GapSup` の欄（頼みの一覧の外）。

ほかに見つけた字（範囲の外。直していない）：191 の S の行の「文」の欄の「`Ξ_n` ＝曲線の誤差」に、`G_n` が無い（Lean の欄でないので替えていない）。

## 4. 確かめた所と、読んだだけの所
- Lean が確かめた：1 節の表の文と、2 節の文の全部（全体の検査：5 節）。
- 自分で紙を開いて照らした：192 の 1 節の `Ξ_n`・`G_n` の行、2 節の (N3)、3 節の端の注、9 節の (Z2)、10 節の (R4)、7 節の「1 歩ごとに読めない分」。187 の 3.3 節の `Pg`、【出 5】、6 節の窓、(ω4)。
- 読んだだけ（引き直していない）：192 の 1 節の `Σ_nτG_n ≤ Ch^{p−1/2}` の導き、`Σ_nβ_n^Θ` の大きさ、187 の数えの定理。

## 5. 台本と命令
どれも、計算の台帳を通して、木の根で流した。

| 流した物 | 版 | 結果 |
| --- | --- | --- |
| `python3 -I formal/check.py run -- lake build CrestFormal.BudgetTotal` | `3d13f691` の中身 | 通った（0.75 GB） |
| 同 `CrestFormal.BudgetTotalLink`・`BudgetNowLink`・`EnergyChain`・`HorizonPartner`・`EqualFluids` | `a477a4d6` の中身 | 通った（0.88 GB） |
| 同 `CrestFormal.SwitchRows`・`RemChain`・`StageLink`・`ResidualLines`・`BoxCount`・`GapSup` | `b282f829` の中身 | 通った（0.90 GB） |
| `tools/theory/check_deps.py` | `81c5d492` の中身 | 項 154、誤り 0 |
| `tools/theory/check_deps.py --public --check` | 同 | 終了の値 0 |
| `pytest -q -p no:cacheprovider tests/test_theory_deps.py` | 同 | 52 通った |
| **`python3 -I formal/check.py`（全体。1 回だけ）** | **`81c5d492`** | **通った**：定理 1494・宣言 3231、公理は `propext`・`Classical.choice`・`Quot.sound` だけ、CPU 1249 秒（0.35 コア時間）、メモリの最大 1.27 GB |

漏えいの検査は、commit のたびに通した。`sorry`・独自の公理・`native_decide` は使っていない（全体の検査が見る）。この記録の commit は `81c5d492` の後で、`formal/`・`docs/` は検査した版と同じ（`git diff --stat 81c5d492 HEAD -- formal docs` が空）。

## 6. 言えない事
- Lean が言うのは推論の鎖だけ。`Σ_nτG_n`・`Σ_nβ_n^Θ` の上界、窓の中の数え `N_替 ≤ C_ch^{−3}`、表の 1 歩の行は、どれも名前つきの仮定で、今の CREST が満たす事は Lean の外。
- 下流の `*_noE2` の文に、窓の字は無い（走りの全部の数えを仮定に置く）。橋を通した 1 本の文は `convergence_win_noE2` だけで、`crest_*_noE2`・`prop_E_noE2` を窓つきで言い直した文は作っていない。
- `Σ_nτG_n ≤ K_Gh^{p−1}` は、紙の `Ch^{p−1/2}` より弱い側で置いた。(β₂) の下の (N3)（`q = p − 1/2`）を `G_n` の和から出す文は無い（段 1 の (N3) は和の仮定のまま）。
- `TotalLinkΩ`・`Link`・`LocalAllΩ` の例は無い（前と同じ）。
- 見回りは 1 人で、独立の確かめではない。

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

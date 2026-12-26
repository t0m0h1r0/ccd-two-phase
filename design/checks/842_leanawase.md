副：T-842-leanawase
枝：t/842-leanawase
先に見た物：頼みに名が在る `design/checks/842_leanbun_a.md`・`842_leanbun_b.md`、記憶の一覧の見出し

**進み**：済んだファイル（1 ファイルずつの確かめ、終了の値 0）：`ConvergenceChain`・`RemChain`・`SwitchRows`・`EqualFluids`・`HorizonPartner`・`BudgetTotalLink`（ここまでは 187 の 9c1a5667 の字）。次：`BudgetChain`（192 の (N3)・(R1)・(R4) と次数 q）→ `BudgetNow`・`BoxCount`・`ResidualLines`・`BudgetTotal`・`GapSup`・`StageLink`・`EnergyChain`。まだ：README、全部の確かめ。

読んだ版：Lean の基 133638878f0b746b532aba289959aa6fb69ce84a。紙の始めの版は 187 が d7ccf4f30be22aad62d4fad6cb0cd05cb143438e、192 が 0de79ae8e5711d823fdae85b8bebe6bfab69480e（187 の今の字は 9c1a56671c26eaef8abd84d1ba6b1b930ca57554。照らしはこれから）。

## 前 → 今

| ファイル | 欄・定理 | 前 | 今 | 次数・定数 |
| --- | --- | --- | --- | --- |
| `ConvergenceChain` | `Core.Rem` の Gronwall の和 | `C_LΣ(τ+b_n)𝓔_n²` | `C_LΣ(τ+b_n)·(max_{k≤n}𝓔_k)²`（`Run.Emx`） | 替わらない（`K`・`K_D`・`h₀` の式も同じ） |
| 同 | `SwRow.lemmaG` | `C_G(h⁹ + N_替h^{10})` | `C_G(h⁸ + N_替h^{10})` | 替わらない |
| 同 | `SwRow.pairs` の足す項 | `P_F(h⁸ + N_替h^{10})` | `P_F X²`（残差の分を受ける） | 替わらない |
| 同 | `horizon_step`・`convergence_run` | `𝓔_k` の列 | `M_k = max_{j≤k}𝓔_j` の列（`Run.Edm`）で Gronwall | 結論の文は同じ |
| `RemChain` | `RowsAt.row`・`sumrow`・`r_row` | `𝓔_n` | `max_{k≤n}𝓔_k` | 替わらない |
| 同 | 終わりの射影の残り | `Σ‖q′_n‖ ≤ QX` | `‖q′_n‖ ≤ C_qτh·max𝓔 + ω^q_n`、`Σω^q_n ≤ QX`（(Q) 求積の (iii)） | `C_e` に `2C_qT`。`θ ≤ 1`・`h ≤ 1` を足した |
| 同 | `rate_row` | `Cτ𝓔² + Cτ𝓔σ` | `Cτ𝓔·max𝓔 + Cτ𝓔σ` | 替わらない |
| `SwitchRows` | `r2`・`r4`・`r9` の `h⁴` | 各歩の `h⁴` | `ρ_n`、`Στρ_n² ≤ C_ρX²` | 替わらない（`P_F` の式は替わる） |
| 同 | `r4` | 𝓔 の項なし | `+ max_{k≤n}𝓔_k` | `P_M` に `C₄T` |
| 同 | 残差の分 | 無し | `res`、`Σres ≤ C_R h^{4.5}R` | `P_F` に `C_R` |
| 同 | `lemmaG_sum9`・`slip9` | 在った | 消した（`lemmaG_sum8` ＝ `SwRow.lemmaG`） | — |
| `EqualFluids` | `theorem_A_sum` の和 | `𝓔_k²` | `(max_{j≤k}𝓔_j)²` | 替わらない |
| `HorizonPartner` | `CoreRest.Rem` | `𝓔_n²` | `max_{k≤n}𝓔_k²` | 替わらない |
| `BudgetTotalLink` | `curve` | `C_Ξ(𝓔_n + X)` | `C_Ξ(max_{k≤n}𝓔_k + X)` | 替わらない |

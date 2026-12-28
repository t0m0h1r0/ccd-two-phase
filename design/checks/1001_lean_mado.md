副：T-1001-lean-mado
枝：t/1001-lean-mado
先に見た物：票 #1001 の本文、記録 `998_lean2kou.md`、頼みの文。V 検証の #997 とその枝は見ていない。

**読んだ版**：#998 の枝の先頭 `0bc25b652deae4a25ee42822874a08c64eb55842`。紙はノート 187（この版）の 5.2 節（(E2) と帰結）、3.4 節の `b_n` の段、6 節の表（4′・6・6′・7 行）、5.1 節の `Σh^{−1}‖j_n‖_∞` の段。

## 系の文（証明の前に固定した形。1 回目の commit）
窓の中の限り：`InWin r h₁ R P` ＝ `∀ w, R.h ≤ h₁ w → ∀ M ≤ R.N, (∀ k < M, 𝓔_k ≤ w·h^r) → P M`。
行の仮定（数えと `b` の限りを含まない）：`CoreRows c R` ＝ `Core` から `b_sum`・`Nsw_small` の 2 欄の限りを外した物。

1. `convergence_win_E2`（c, s, C_*, c_R）：
   `∃ K K_D C_w, C_w = K(1 + c₂² + c_R) ∧ ∀ h₁, (∀ w, 0 < h₁ w) → ∃ h₀ > 0, h₀ ≤ h₁ C_w ∧ ∀ V R cnt,`
   `(∀ M ≤ N, 歩を M に切り N_替 := cnt M と置いた走りの CoreRows・SwRow) → InWin 4 h₁ (cnt M ≤ C_*h^{−2}) → InWin 4 h₁ (Σ_{n<M}b_n ≤ B) → R ≤ c_Rh⁴ → h ≤ h₀ →`
   `𝓔_n ≤ K(h⁴ + τ² + R)`、`𝓔_n ≤ C_wh⁴`、散逸 `≤ K_D(…)²`、`cnt N ≤ C_*h^{−2}`。
   `convergence_win_E2_upper`：同じ量化で、行を `Run.Nsw` ＝先に選んだ上界の数（`≤ C_*h^{−2}`）で読む形。実の数 `cnt` は別に渡す。
2. `convergence_win_noE2`：`N_替 ≤ C_ch^{−3}` は窓なし、`b` は `InWin (q + μ)`。3.5 次。
3. 定理 A：`EqualFluids.theorem_A_win`。`b` だけ `InWin (q + μ)`。

import Mathlib
import CrestFormal.BudgetNow

/-! 研究 #842（成果物 3 の段 1 の続き）：**全運動量の欠け `S(T)` の「推論の鎖」**。
紙：`docs/notes/192_local_balance_theorem.md`（PR #885 の先頭 `ec48fe34` の版。`G_n`・`β_n^Θ` は 2026-12-28 の版）の 10 節。

**主な文は `order_total_Ω`**：点の写しの残りの和 `Σ_nΩ_n` に条件を置かず、右辺の丸めの項に残す（#1009。192 の 0 節の 2 つめの表）。系は、①`Σ_nΩ_n ≤ Kh^p`
（残差の条件 `R ≤ Ch^p` の内）で読む `order_total_R`、②(Z3) を仮定する**丸めの和の仮定つき**の `order_total`。次数は同じ（主 4・系 3.5）。
**範囲**：192 の行は 2 相の粘性が同じ時の物。

**Lean が確かめるのは鎖だけ**。10 節の表の 7 行（1 歩の、全部の箱の和の上界）・入力 (N1)(N2)・残差の線 (Z1)（系②は (Z3) も）・
(Z2) の出どころの 1 歩の分け・曲線の誤差の大きさは、名前つきの仮定で、紙の札のまま。今の CREST がこの仮定を満たす事は Lean の外。

**(R4) の行**：192 の今の字は `Cτ(hX_n + hΞ_n + h^{3/2}A_n)`（`Ξ_n = ‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹} + G_n`）。ここは、初めの 2 項に逆不等式
`h(‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹}) ≤ C‖ξ_{θ,n}‖_{H¹}` を当てた後の形 `CτhX_n + C_ξτ‖ξ_{θ,n}‖_{H¹} + CτhG_n + Cτh^{3/2}A_n` で受ける。
**`G_n` は 1 歩ごとには抑えられない分**（192 の 1 節）なので、仮定に置くのは和 `Σ_nτG_n ≤ K_Gh^{p−1}` だけ（紙の上界 `Ch^{p−1/2}` はこの内）。
次数は主 4・系 3.5 で、今の仮定だけで言え、(β₂)（Issue #892）は要らない（192 の 10 節）。(R4) の曲線の誤差の項（`G_n` の分も、和の仮定をこの弱い側で置くと）と (R6) は余り 0。

1 歩・1 箱の上界（定理 L の (R4) を含む `AllBoxes`）は、どの文も使わない。 -/

namespace CrestFormal.BudgetChain

open Finset Real

variable {ι : Type*}

/-! 1. 全運動量の欠け（192 の 10 節） -/

/-- 1 つの相・1 つの成分の分：`h²·|Σ_n Σ_e δ_e^n|`。 -/
noncomputable def Run.Stot [Fintype ι] (R : Run ι) : ℝ :=
  R.h ^ 2 * |∑ n ∈ range R.N, ∑ e, R.defect e n|

/-- **10 節の表**の「1 歩の、全部の箱の和（`h²` × 和の絶対値）」の列。`t` ＝接線の残差 `t_n = ‖σ_n·t‖_{H¹(Γ)}`、
`Ξ` ＝数値の曲線の誤差 `‖ξ_{θ,n}‖_{H¹}`、`Gn` ＝1 歩ごとには抑えられない分 `G_n`。欄の名 `S1`〜`S7` は、紙の行 (R1)〜(R7)。
**(R4) の行の `C_ξτ‖ξ_{θ,n}‖_{H¹} + CτhG_n`** は、紙の `CτhΞ_n`（`Ξ_n = ‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹} + G_n`）に逆不等式 `h‖∂_s²ν_θ‖ ≤ C‖ξ_θ‖_{H¹}` を当てた形。 -/
structure TotalRows [Fintype ι] (c : Consts) (Cx : ℝ) (R : Run ι) (t Ξ Gn : ℕ → ℝ) : Prop where
  /-- **(R1)** `Ch⁷` -/
  S1 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d1 e n| ≤ c.C1 * R.h ^ (7:ℝ)
  /-- **(R2)** `Ch³U_{n+1}` -/
  S2 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d2 e n| ≤ c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
  /-- **(R3)** `Cτh^{1/2}(A_n + E_n)` -/
  S3 : ∀ n < R.N,
    R.h ^ 2 * |∑ e, R.d3 e n| ≤ c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n)
  /-- **(R4)** `CτhX_n + C_ξτ‖ξ_{θ,n}‖_{H¹} + CτhG_n + Cτh^{3/2}A_n` -/
  S4 : ∀ n < R.N,
    R.h ^ 2 * |∑ e, R.d4 e n| ≤ c.C4 * R.τ * R.h * R.X n + Cx * R.τ * Ξ n
      + c.C4 * R.τ * R.h * Gn n + c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n
  /-- **(R5)** `Ch(s_n + t_n)` -/
  S5 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d5 e n| ≤ c.C5 * R.h * (R.s n + t n)
  /-- **(R6)** `C·J_n` -/
  S6 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d6 e n| ≤ c.C6 * R.J n
  /-- **(R7)** `C·Ω_n` -/
  S7 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d7 e n| ≤ c.C7 * R.Ω n

/-- `h^{p+1/2}` の項の定数。 -/
noncomputable def Consts.CSa (c : Consts) : ℝ :=
  c.T / c.c1 * (c.C1 + c.C2 * c.KU) + c.C3 * (√c.T * c.KA + c.T * c.KE)
    + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1) + c.C4 * (√c.T * c.KA + c.T * c.KE)

/-- (Z1)(Z2) と `‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p`・`Σ_nτG_n ≤ K_Gh^{p−1}` を入れた後の定数・丸めの項なし。`KJ` は (Z2) の全部の列の定数。 -/
noncomputable def Consts.CS0 (c : Consts) (Kt KJ Cx KΞ KG : ℝ) : ℝ :=
  c.CSa + c.C5 * (c.Ks + Kt) + c.C6 * KJ + Cx * c.T * KΞ + c.C4 * KG

/-- (Z1)〜(Z3) と `‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p`・`Σ_nτG_n ≤ K_Gh^{p−1}` を入れた後の定数（丸めの和の仮定つきの系。`CS0 + C₇K_Ω`）。 -/
noncomputable def Consts.CS (c : Consts) (Kt KJ Cx KΞ KG : ℝ) : ℝ :=
  c.CSa + c.C5 * (c.Ks + Kt) + c.C6 * KJ + c.C7 * c.KΩ + Cx * c.T * KΞ + c.C4 * KG

theorem Consts.Valid.CSa_nonneg {c : Consts} (hc : c.Valid) : 0 ≤ c.CSa := by
  have := hc.T; have := hc.c1; have := hc.C1; have := hc.C2; have := hc.C3; have := hc.C4
  have := hc.KA; have := hc.KE; have := hc.KU
  unfold Consts.CSa
  positivity

theorem Consts.CS_eq (c : Consts) (Kt KJ Cx KΞ KG : ℝ) :
    c.CS Kt KJ Cx KΞ KG = c.CS0 Kt KJ Cx KΞ KG + c.C7 * c.KΩ := by
  unfold Consts.CS Consts.CS0; ring

theorem Consts.Valid.CS_nonneg {c : Consts} (hc : c.Valid) {Kt KJ Cx KΞ KG : ℝ}
    (hKt : 0 ≤ Kt) (hKJ : 0 ≤ KJ) (hCx : 0 ≤ Cx) (hKΞ : 0 ≤ KΞ) (hKG : 0 ≤ KG) :
    0 ≤ c.CS Kt KJ Cx KΞ KG := by
  have := hc.CSa_nonneg; have := hc.C4; have := hc.C5; have := hc.C6; have := hc.C7; have := hc.Ks
  have := hc.KΩ; have := hc.T
  unfold Consts.CS
  positivity

theorem GapConsts.KJall_nonneg {g : GapConsts} (hg : g.Valid) {c : Consts} (hc : c.Valid) :
    0 ≤ g.KJall c := by
  have := hg.Kβ; have := hg.Kω; have := hg.Cρ; have := hg.Kρ; have := hg.C3p; have := hg.cξ; have := hg.KΞ
  have := hc.T; have := hc.KA; have := hc.KE
  unfold GapConsts.KJall
  positivity

theorem abs_add7 (a b c d e f g : ℝ) :
    |a + b + c + d + e + f + g| ≤ |a| + |b| + |c| + |d| + |e| + |f| + |g| := by
  have h6 := abs_add_le (a + b + c + d + e + f) g
  have h5 := abs_add_le (a + b + c + d + e) f
  have h4 := abs_add_le (a + b + c + d) e
  have h3 := abs_add_le (a + b + c) d
  have h2 := abs_add_le (a + b) c
  have h1 := abs_add_le a b
  linarith

/-- **10 節の結論の式（相ごと）**。 -/
theorem total_chain [Fintype ι] {c : Consts} (hc : c.Valid) {Cx : ℝ} {R : Run ι} {t Ξ Gn : ℕ → ℝ}
    (H : Base c R) (S : TotalRows c Cx R t Ξ Gn) :
    R.Stot ≤ c.CSa * R.h ^ (R.p + 1 / 2) + c.C5 * (R.h * ∑ n ∈ range R.N, (R.s n + t n))
      + c.C6 * ∑ n ∈ range R.N, R.J n + c.C7 * ∑ n ∈ range R.N, R.Ω n
      + Cx * ∑ n ∈ range R.N, R.τ * Ξ n + c.C4 * (R.h * ∑ n ∈ range R.N, R.τ * Gn n) := by
  have hh := H.h_pos
  have hh1 := H.h_le_one
  have hN := H.horizon
  have T0 := hc.T
  have c1p := hc.c1
  have C1p := hc.C1
  have C2p := hc.C2
  have C3p := hc.C3
  have C4p := hc.C4
  have KEp := hc.KE
  have KUp := hc.KU
  have τ0 : 0 < R.τ := lt_of_lt_of_le (mul_pos hc.c1 (by positivity)) H.G1.1
  have hp : ∀ x : ℝ, 0 < R.h ^ x := fun x => rpow_pos_of_pos hh x
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh hh1 hxy
  have h2 : (0:ℝ) ≤ R.h ^ 2 := by positivity
  have Nh : (R.N:ℝ) * R.h ^ 2 ≤ c.T / c.c1 := steps_le c1p H.G1.1 R.N hN
  have Tc : 0 ≤ c.T / c.c1 := div_nonneg T0 c1p.le
  have hsplit : ∀ x : ℝ, R.h ^ x = R.h ^ 2 * R.h ^ (x - 2) := by
    intro x
    rw [← rpow_natCast R.h 2, ← rpow_add hh]; congr 1; push_cast; ring
  have p3 := H.p_range.1
  have p45 := H.p_range.2
  -- 1 歩：(P1) と三角不等式
  have stepn : ∀ n < R.N, R.h ^ 2 * |∑ e, R.defect e n|
      ≤ c.C1 * R.h ^ (7:ℝ) + c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
        + c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n) + (c.C4 * R.τ * R.h * R.X n + Cx * R.τ * Ξ n
          + c.C4 * R.τ * R.h * Gn n + c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n)
        + c.C5 * R.h * (R.s n + t n) + c.C6 * R.J n + c.C7 * R.Ω n := by
    intro n hn
    have e : ∑ e, R.defect e n = ∑ e, R.d1 e n + ∑ e, R.d2 e n + ∑ e, R.d3 e n
        + ∑ e, R.d4 e n + ∑ e, R.d5 e n + ∑ e, R.d6 e n + ∑ e, R.d7 e n := by
      simp only [← sum_add_distrib]
      exact sum_congr rfl fun e _ => H.P1 e n hn
    have t := mul_le_mul_of_nonneg_left
      (abs_add7 (∑ e, R.d1 e n) (∑ e, R.d2 e n) (∑ e, R.d3 e n) (∑ e, R.d4 e n)
        (∑ e, R.d5 e n) (∑ e, R.d6 e n) (∑ e, R.d7 e n)) h2
    rw [e]
    have := S.S1 n hn
    have := S.S2 n hn
    have := S.S3 n hn
    have := S.S4 n hn
    have := S.S5 n hn
    have := S.S6 n hn
    have := S.S7 n hn
    simp only [mul_add] at t
    linarith
  -- 歩の和
  have main : R.Stot ≤ ∑ n ∈ range R.N,
      (c.C1 * R.h ^ (7:ℝ) + c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
        + c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n) + (c.C4 * R.τ * R.h * R.X n + Cx * R.τ * Ξ n
          + c.C4 * R.τ * R.h * Gn n + c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n)
        + c.C5 * R.h * (R.s n + t n) + c.C6 * R.J n + c.C7 * R.Ω n) := by
    calc R.Stot ≤ R.h ^ 2 * ∑ n ∈ range R.N, |∑ e, R.defect e n| :=
          mul_le_mul_of_nonneg_left (abs_sum_le_sum_abs _ _) h2
      _ = ∑ n ∈ range R.N, R.h ^ 2 * |∑ e, R.defect e n| := mul_sum _ _ _
      _ ≤ _ := sum_le_sum fun n hn => stepn n (mem_range.mp hn)
  -- (R1)
  have s1 : ∑ _n ∈ range R.N, c.C1 * R.h ^ (7:ℝ) ≤ c.T / c.c1 * c.C1 * R.h ^ (R.p + 1 / 2) := by
    rw [sum_const, card_range, nsmul_eq_mul]
    have m := mono (show R.p + 1 / 2 ≤ (7:ℝ) - 2 by linarith)
    calc (R.N:ℝ) * (c.C1 * R.h ^ (7:ℝ)) = c.C1 * ((R.N:ℝ) * R.h ^ 2) * R.h ^ ((7:ℝ) - 2) := by
          rw [hsplit 7]; ring
      _ ≤ c.C1 * (c.T / c.c1) * R.h ^ ((7:ℝ) - 2) :=
          mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left Nh C1p) (hp _).le
      _ ≤ c.C1 * (c.T / c.c1) * R.h ^ (R.p + 1 / 2) :=
          mul_le_mul_of_nonneg_left m (mul_nonneg C1p Tc)
      _ = _ := by ring
  -- (R2)
  have s2 : ∑ n ∈ range R.N, c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
      ≤ c.T / c.c1 * (c.C2 * c.KU) * R.h ^ (R.p + 1 / 2) := by
    have m := mono (show R.p + 1 / 2 ≤ 3 + R.p - 2 by linarith)
    have k : 0 ≤ c.C2 * c.KU := mul_nonneg C2p KUp
    have e : R.h ^ (3:ℝ) * R.h ^ R.p = R.h ^ 2 * R.h ^ (3 + R.p - 2) := by
      rw [← rpow_add hh, hsplit (3 + R.p)]
    calc ∑ n ∈ range R.N, c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
        ≤ ∑ _n ∈ range R.N, c.C2 * R.h ^ (3:ℝ) * (c.KU * R.h ^ R.p) :=
          sum_le_sum fun n hn =>
            mul_le_mul_of_nonneg_left
              (H.N2U (n + 1) (by have := mem_range.mp hn; omega)) (mul_nonneg C2p (hp _).le)
      _ = c.C2 * c.KU * ((R.N:ℝ) * R.h ^ 2) * R.h ^ (3 + R.p - 2) := by
          rw [sum_const, card_range, nsmul_eq_mul]
          linear_combination (R.N:ℝ) * c.C2 * c.KU * e
      _ ≤ c.C2 * c.KU * (c.T / c.c1) * R.h ^ (3 + R.p - 2) :=
          mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left Nh k) (hp _).le
      _ ≤ c.C2 * c.KU * (c.T / c.c1) * R.h ^ (R.p + 1 / 2) :=
          mul_le_mul_of_nonneg_left m (mul_nonneg k Tc)
      _ = _ := by ring
  -- (R3)：余り 0
  have s3 : ∑ n ∈ range R.N, c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n)
      ≤ c.C3 * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p + 1 / 2) := by
    have e : R.h ^ (1 / 2 : ℝ) * R.h ^ R.p = R.h ^ (R.p + 1 / 2) := by
      rw [← rpow_add hh]; congr 1; ring
    calc ∑ n ∈ range R.N, c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n)
        = c.C3 * R.h ^ (1 / 2 : ℝ) * ∑ n ∈ range R.N, R.τ * (R.A n + R.E n) := by
          rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
      _ ≤ c.C3 * R.h ^ (1 / 2 : ℝ) * ((√c.T * c.KA + c.T * c.KE) * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left (sum_tau_AE hc H) (mul_nonneg C3p (hp _).le)
      _ = c.C3 * (√c.T * c.KA + c.T * c.KE) * (R.h ^ (1 / 2 : ℝ) * R.h ^ R.p) := by ring
      _ = _ := by rw [e]
  -- (R4)
  have s4 : ∑ n ∈ range R.N, c.C4 * R.τ * R.h * R.X n
      ≤ c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p + 1 / 2) := by
    have mp := mono (show R.p - 1 / 2 ≤ R.p by linarith)
    have m4 := mono (show R.p - 1 / 2 ≤ (4:ℝ) by linarith)
    have m2p := mono (show R.p - 1 / 2 ≤ -3 + (R.p + R.p) by linarith)
    have hθ := (hp (R.p - 1 / 2)).le
    have X : ∀ n < R.N, R.X n ≤ (c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p - 1 / 2) := by
      intro n hn
      have e1 := H.N2E n hn
      have u1 := H.N2U n (by omega)
      have u2 := H.N2U (n + 1) (by omega)
      have pr : R.h ^ (-3:ℝ) * R.E n * R.U (n + 1) ≤ c.KE * c.KU * R.h ^ (R.p - 1 / 2) := by
        have kk : 0 ≤ c.KE * c.KU := mul_nonneg KEp KUp
        have kE : 0 ≤ c.KE * R.h ^ R.p := mul_nonneg KEp (hp _).le
        calc R.h ^ (-3:ℝ) * R.E n * R.U (n + 1)
            ≤ R.h ^ (-3:ℝ) * (c.KE * R.h ^ R.p) * (c.KU * R.h ^ R.p) :=
              mul_le_mul (mul_le_mul_of_nonneg_left e1 (hp _).le) u2 (H.U_nonneg _)
                (mul_nonneg (hp _).le kE)
          _ = c.KE * c.KU * (R.h ^ (-3:ℝ) * (R.h ^ R.p * R.h ^ R.p)) := by ring
          _ = c.KE * c.KU * R.h ^ (-3 + (R.p + R.p)) := by rw [← rpow_add hh, ← rpow_add hh]
          _ ≤ _ := mul_le_mul_of_nonneg_left m2p kk
      have a1 : c.KE * R.h ^ R.p ≤ c.KE * R.h ^ (R.p - 1 / 2) := mul_le_mul_of_nonneg_left mp KEp
      have a2 : c.KU * R.h ^ R.p ≤ c.KU * R.h ^ (R.p - 1 / 2) := mul_le_mul_of_nonneg_left mp KUp
      show R.E n + R.U n + R.U (n + 1) + R.h ^ (-3:ℝ) * R.E n * R.U (n + 1) + R.h ^ (4:ℝ) ≤ _
      linarith
    have k : 0 ≤ c.KE + 2 * c.KU + c.KE * c.KU + 1 := by positivity
    have e : R.h * R.h ^ (R.p - 1 / 2) = R.h ^ (R.p + 1 / 2) := by
      calc R.h * R.h ^ (R.p - 1 / 2) = R.h ^ (1:ℝ) * R.h ^ (R.p - 1 / 2) := by rw [rpow_one]
        _ = _ := by rw [← rpow_add hh]; congr 1; ring
    have kθ : 0 ≤ c.C4 * R.h * ((c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p - 1 / 2)) :=
      mul_nonneg (mul_nonneg C4p hh.le) (mul_nonneg k hθ)
    calc ∑ n ∈ range R.N, c.C4 * R.τ * R.h * R.X n
        ≤ ∑ _n ∈ range R.N,
            c.C4 * R.τ * R.h * ((c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p - 1 / 2)) :=
          sum_le_sum fun n hn =>
            mul_le_mul_of_nonneg_left (X n (mem_range.mp hn))
              (mul_nonneg (mul_nonneg C4p τ0.le) hh.le)
      _ = (R.N * R.τ)
            * (c.C4 * R.h * ((c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p - 1 / 2))) := by
          rw [sum_const, card_range, nsmul_eq_mul]; ring
      _ ≤ c.T * (c.C4 * R.h * ((c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p - 1 / 2))) :=
          mul_le_mul_of_nonneg_right hN kθ
      _ = c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1)
            * (R.h * R.h ^ (R.p - 1 / 2)) := by ring
      _ = _ := by rw [e]
  have s4A : ∑ n ∈ range R.N, c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n
      ≤ c.C4 * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p + 1 / 2) := by
    have k : 0 ≤ √c.T * c.KA + c.T * c.KE :=
      add_nonneg (mul_nonneg (Real.sqrt_nonneg _) hc.KA) (mul_nonneg T0 KEp)
    have sA : ∑ n ∈ range R.N, R.τ * R.A n ≤ (√c.T * c.KA + c.T * c.KE) * R.h ^ R.p :=
      (sum_le_sum fun n _ => mul_le_mul_of_nonneg_left
        (by linarith [H.E_nonneg n] : R.A n ≤ R.A n + R.E n) τ0.le).trans (sum_tau_AE hc H)
    have m := mono (show R.p + 1 / 2 ≤ 3 / 2 + R.p by linarith)
    calc ∑ n ∈ range R.N, c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n
        = c.C4 * R.h ^ (3 / 2 : ℝ) * ∑ n ∈ range R.N, R.τ * R.A n := by
          rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
      _ ≤ c.C4 * R.h ^ (3 / 2 : ℝ) * ((√c.T * c.KA + c.T * c.KE) * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left sA (mul_nonneg C4p (hp _).le)
      _ = c.C4 * (√c.T * c.KA + c.T * c.KE) * (R.h ^ (3 / 2 : ℝ) * R.h ^ R.p) := by ring
      _ = c.C4 * (√c.T * c.KA + c.T * c.KE) * R.h ^ (3 / 2 + R.p) := by rw [← rpow_add hh]
      _ ≤ _ := mul_le_mul_of_nonneg_left m (mul_nonneg C4p k)
  -- (R5)〜(R7)
  have s5 : ∑ n ∈ range R.N, c.C5 * R.h * (R.s n + t n) = c.C5 * (R.h * ∑ n ∈ range R.N, (R.s n + t n)) := by
    rw [mul_sum, mul_sum]; exact sum_congr rfl fun n _ => by ring
  have s6 : ∑ n ∈ range R.N, c.C6 * R.J n = c.C6 * ∑ n ∈ range R.N, R.J n := by rw [mul_sum]
  have s8 : ∑ n ∈ range R.N, Cx * R.τ * Ξ n = Cx * ∑ n ∈ range R.N, R.τ * Ξ n := by
    rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
  have s9 : ∑ n ∈ range R.N, c.C4 * R.τ * R.h * Gn n
      = c.C4 * (R.h * ∑ n ∈ range R.N, R.τ * Gn n) := by
    rw [mul_sum, mul_sum]; exact sum_congr rfl fun n _ => by ring
  have s7 : ∑ n ∈ range R.N, c.C7 * R.Ω n = c.C7 * ∑ n ∈ range R.N, R.Ω n := by rw [mul_sum]
  simp only [sum_add_distrib] at main
  rw [s5, s6, s7, s8, s9] at main
  have e : c.CSa * R.h ^ (R.p + 1 / 2) = c.T / c.c1 * c.C1 * R.h ^ (R.p + 1 / 2)
      + c.T / c.c1 * (c.C2 * c.KU) * R.h ^ (R.p + 1 / 2)
      + c.C3 * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p + 1 / 2)
      + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p + 1 / 2)
      + c.C4 * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p + 1 / 2) := by
    unfold Consts.CSa; ring
  rw [e]
  linarith

/-- 相ごとの次数・丸めの項を右辺に残した形：`Σ_nJ_n ≤ K_Jh^p`・`‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p`・`Σ_nτG_n ≤ K_Gh^{p−1}` を入れると `C·h^p + C₇Σ_nΩ_n`。
余りが 0 の行は (R6) と、(R4) の曲線の誤差の項（`G_n` の分も）の 2 つ（ほかは 1/2 以上）。 -/
theorem total_order_Ω [Fintype ι] {c : Consts} (hc : c.Valid) {Kt KJ Cx KΞ KG : ℝ} (hKt : 0 ≤ Kt)
    (hCx : 0 ≤ Cx) (hKΞ : 0 ≤ KΞ) {R : Run ι} {t Ξ Gn : ℕ → ℝ} (H : Base c R)
    (S : TotalRows c Cx R t Ξ Gn)
    (Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2))
    (Z1t : ∑ n ∈ range R.N, t n ≤ Kt * R.h ^ (R.p - 1 / 2))
    (Z2 : ∑ n ∈ range R.N, R.J n ≤ KJ * R.h ^ R.p)
    (slope : ∀ n < R.N, Ξ n ≤ KΞ * R.h ^ R.p)
    (G_sum : ∑ n ∈ range R.N, R.τ * Gn n ≤ KG * R.h ^ (R.p - 1)) :
    R.Stot ≤ c.CS0 Kt KJ Cx KΞ KG * R.h ^ R.p + c.C7 * ∑ n ∈ range R.N, R.Ω n := by
  have hh := H.h_pos
  have hp : ∀ x : ℝ, 0 < R.h ^ x := fun x => rpow_pos_of_pos hh x
  have m : R.h ^ (R.p + 1 / 2) ≤ R.h ^ R.p :=
    rpow_le_rpow_of_exponent_ge hh H.h_le_one (by linarith)
  have chain := total_chain hc H S
  have CSa0 := hc.CSa_nonneg
  have Kst : 0 ≤ c.Ks + Kt := add_nonneg hc.Ks hKt
  have a : c.CSa * R.h ^ (R.p + 1 / 2) ≤ c.CSa * R.h ^ R.p := mul_le_mul_of_nonneg_left m CSa0
  have Z : ∑ n ∈ range R.N, (R.s n + t n) ≤ (c.Ks + Kt) * R.h ^ (R.p - 1 / 2) := by
    rw [sum_add_distrib, add_mul]
    exact add_le_add Z1 Z1t
  have b5 : c.C5 * (R.h * ∑ n ∈ range R.N, (R.s n + t n))
      ≤ c.C5 * (c.Ks + Kt) * R.h ^ R.p := by
    have e : R.h * R.h ^ (R.p - 1 / 2) = R.h ^ (R.p + 1 / 2) := by
      calc R.h * R.h ^ (R.p - 1 / 2) = R.h ^ (1:ℝ) * R.h ^ (R.p - 1 / 2) := by rw [rpow_one]
        _ = _ := by rw [← rpow_add hh]; congr 1; ring
    calc c.C5 * (R.h * ∑ n ∈ range R.N, (R.s n + t n))
        ≤ c.C5 * (R.h * ((c.Ks + Kt) * R.h ^ (R.p - 1 / 2))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left Z hh.le) hc.C5
      _ = c.C5 * (c.Ks + Kt) * (R.h * R.h ^ (R.p - 1 / 2)) := by ring
      _ = c.C5 * (c.Ks + Kt) * R.h ^ (R.p + 1 / 2) := by rw [e]
      _ ≤ _ := mul_le_mul_of_nonneg_left m (mul_nonneg hc.C5 Kst)
  have b6 : c.C6 * ∑ n ∈ range R.N, R.J n ≤ c.C6 * KJ * R.h ^ R.p := by
    calc c.C6 * ∑ n ∈ range R.N, R.J n ≤ c.C6 * (KJ * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left Z2 hc.C6
      _ = _ := by ring
  have τ0 : 0 < R.τ := lt_of_lt_of_le (mul_pos hc.c1 (by positivity)) H.G1.1
  have b8 : Cx * ∑ n ∈ range R.N, R.τ * Ξ n ≤ Cx * c.T * KΞ * R.h ^ R.p := by
    have kθ : 0 ≤ KΞ * R.h ^ R.p := mul_nonneg hKΞ (hp _).le
    have sum : ∑ n ∈ range R.N, R.τ * Ξ n ≤ c.T * (KΞ * R.h ^ R.p) := by
      calc ∑ n ∈ range R.N, R.τ * Ξ n ≤ ∑ _n ∈ range R.N, R.τ * (KΞ * R.h ^ R.p) :=
            sum_le_sum fun n hn =>
              mul_le_mul_of_nonneg_left (slope n (mem_range.mp hn)) τ0.le
        _ = R.N * R.τ * (KΞ * R.h ^ R.p) := by rw [sum_const, card_range, nsmul_eq_mul]; ring
        _ ≤ _ := mul_le_mul_of_nonneg_right H.horizon kθ
    calc Cx * ∑ n ∈ range R.N, R.τ * Ξ n ≤ Cx * (c.T * (KΞ * R.h ^ R.p)) :=
          mul_le_mul_of_nonneg_left sum hCx
      _ = _ := by ring
  have b9 : c.C4 * (R.h * ∑ n ∈ range R.N, R.τ * Gn n) ≤ c.C4 * KG * R.h ^ R.p := by
    have e : R.h * R.h ^ (R.p - 1) = R.h ^ R.p := by
      calc R.h * R.h ^ (R.p - 1) = R.h ^ (1:ℝ) * R.h ^ (R.p - 1) := by rw [rpow_one]
        _ = _ := by rw [← rpow_add hh]; congr 1; ring
    calc c.C4 * (R.h * ∑ n ∈ range R.N, R.τ * Gn n)
        ≤ c.C4 * (R.h * (KG * R.h ^ (R.p - 1))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left G_sum hh.le) hc.C4
      _ = c.C4 * KG * (R.h * R.h ^ (R.p - 1)) := by ring
      _ = _ := by rw [e]
  have e : c.CS0 Kt KJ Cx KΞ KG * R.h ^ R.p = c.CSa * R.h ^ R.p + c.C5 * (c.Ks + Kt) * R.h ^ R.p
      + c.C6 * KJ * R.h ^ R.p + Cx * c.T * KΞ * R.h ^ R.p + c.C4 * KG * R.h ^ R.p := by
    unfold Consts.CS0; ring
  rw [e]
  linarith

/-- 相ごとの次数・丸めの和の仮定つきの系：(Z3) `Σ_nΩ_n ≤ K_Ωh^{p+1/2}` を足すと `h^p`（丸めの項の余りは 1/2。`Σ_nΩ_n ≤ Kh^p` でも足りる）。 -/
theorem total_order [Fintype ι] {c : Consts} (hc : c.Valid) {Kt KJ Cx KΞ KG : ℝ} (hKt : 0 ≤ Kt)
    (hCx : 0 ≤ Cx) (hKΞ : 0 ≤ KΞ) {R : Run ι} {t Ξ Gn : ℕ → ℝ} (H : Base c R)
    (S : TotalRows c Cx R t Ξ Gn)
    (Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2))
    (Z1t : ∑ n ∈ range R.N, t n ≤ Kt * R.h ^ (R.p - 1 / 2))
    (Z2 : ∑ n ∈ range R.N, R.J n ≤ KJ * R.h ^ R.p)
    (Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2))
    (slope : ∀ n < R.N, Ξ n ≤ KΞ * R.h ^ R.p)
    (G_sum : ∑ n ∈ range R.N, R.τ * Gn n ≤ KG * R.h ^ (R.p - 1)) :
    R.Stot ≤ c.CS Kt KJ Cx KΞ KG * R.h ^ R.p := by
  have t1 := total_order_Ω hc hKt hCx hKΞ H S Z1 Z1t Z2 slope G_sum
  have o := omega_le (a := 0) (θ := R.p) H.h_pos H.h_le_one hc.C7 hc.KΩ Z3 (by linarith)
  rw [rpow_zero, mul_one] at o
  rw [Consts.CS_eq, add_mul]
  linarith

/-- (P2) `Σ_eM_e^n = 0` ⇒ 付け替えは効かない：`|Σ_nΣ_eD_e^n| = ρ_α·h²·|Σ_nΣ_eδ_e^n|`。 -/
theorem total_momentum [Fintype ι] (R : Run ι) (hh : 0 < R.h) (hρ : 0 < R.ρ)
    (P2 : ∀ n < R.N, ∑ e, R.M e n = 0) :
    |∑ n ∈ range R.N, ∑ e, R.D e n| = R.ρ * R.Stot := by
  have k : R.ρ * R.h ^ 2 ≠ 0 := (mul_pos hρ (by positivity)).ne'
  have e : ∑ n ∈ range R.N, ∑ e, R.D e n
      = R.ρ * R.h ^ 2 * ∑ n ∈ range R.N, ∑ e, R.defect e n := by
    rw [mul_sum]
    refine sum_congr rfl fun n hn => ?_
    rw [← total_defect univ (fun e => R.D e n) (fun e => R.M e n) (P2 n (mem_range.mp hn)),
      mul_sum]
    exact sum_congr rfl fun e _ => by
      show R.D e n - R.M e n = R.ρ * R.h ^ 2 * ((R.D e n - R.M e n) / (R.ρ * R.h ^ 2))
      field_simp
  have k0 : 0 ≤ R.ρ * R.h ^ 2 := (mul_pos hρ (by positivity)).le
  rw [e, abs_mul, abs_of_nonneg k0]
  show _ = R.ρ * (R.h ^ 2 * |∑ n ∈ range R.N, ∑ e, R.defect e n|)
  ring

/-- **`S(T) = |Σ_nΣ_αΣ_e D^n_{e,α}| ÷ 全質量`**、全質量 `= Σ_α ρ_α|Ω_α|`（`a α = |Ω_α|`）。 -/
noncomputable def totalDefect {P : Type*} [Fintype P] [Fintype ι] (R : P → Run ι) (a : P → ℝ) : ℝ :=
  |∑ α, ∑ n ∈ range (R α).N, ∑ e, (R α).D e n| / ∑ α, (R α).ρ * a α

/-- 相ごとの上界 `B` から `S(T) ≤ B/a_min`（`a_min ≤ |Ω_α|`）。 -/
theorem totalDefect_le {P : Type*} [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
    (a : P → ℝ) {am B : ℝ} (ham : 0 < am) (ha : ∀ α, am ≤ a α) (hh : ∀ α, 0 < (R α).h)
    (hρ : ∀ α, 0 < (R α).ρ) (P2 : ∀ α, ∀ n < (R α).N, ∑ e, (R α).M e n = 0)
    (hB : ∀ α, (R α).Stot ≤ B) : totalDefect R a ≤ B / am := by
  obtain ⟨α0⟩ := ‹Nonempty P›
  have S0 : ∀ α, 0 ≤ (R α).Stot := fun α => mul_nonneg (by positivity) (abs_nonneg _)
  have B0 : 0 ≤ B := (S0 α0).trans (hB α0)
  have ρpos : 0 < ∑ α, (R α).ρ := sum_pos (fun α _ => hρ α) ⟨α0, mem_univ _⟩
  have mass : am * ∑ α, (R α).ρ ≤ ∑ α, (R α).ρ * a α := by
    rw [mul_sum]
    exact sum_le_sum fun α _ => by
      rw [mul_comm]; exact mul_le_mul_of_nonneg_left (ha α) (hρ α).le
  have mpos : 0 < ∑ α, (R α).ρ * a α := lt_of_lt_of_le (mul_pos ham ρpos) mass
  have tot : |∑ α, ∑ n ∈ range (R α).N, ∑ e, (R α).D e n| ≤ (∑ α, (R α).ρ) * B := by
    calc |∑ α, ∑ n ∈ range (R α).N, ∑ e, (R α).D e n|
        ≤ ∑ α, |∑ n ∈ range (R α).N, ∑ e, (R α).D e n| := abs_sum_le_sum_abs _ _
      _ ≤ ∑ α, (R α).ρ * B := sum_le_sum fun α _ => by
          rw [total_momentum (R α) (hh α) (hρ α) (P2 α)]
          exact mul_le_mul_of_nonneg_left (hB α) (hρ α).le
      _ = _ := by rw [sum_mul]
  unfold totalDefect
  rw [div_le_iff₀ mpos]
  have amne := ham.ne'
  calc |∑ α, ∑ n ∈ range (R α).N, ∑ e, (R α).D e n| ≤ (∑ α, (R α).ρ) * B := tot
    _ = B / am * (am * ∑ α, (R α).ρ) := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left mass (div_nonneg B0 ham.le)

/-- **10 節の結論の式**：`S(T) ≤ C(h^{p+1/2} + ΣJ_n + ΣΩ_n + hΣ(s_n + t_n) + Στ‖ξ_{θ,n}‖_{H¹} + hΣτG_n)`
（最後の 2 項は、192 の今の字の `hΣτΞ_n` に逆不等式を当てた形。`σ, j, ω, x, y` ＝相に共通の、和の上界）。 -/
theorem total_conclusion {c : Consts} (hc : c.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ}
    (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t Ξ Gn : P → ℕ → ℝ) (a : P → ℝ) (h p σ j ω x y : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (Ξ α) (Gn α) ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ 0 ≤ σ ∧ ∑ n ∈ range (R α).N, ((R α).s n + t α n) ≤ σ
        ∧ 0 ≤ j ∧ ∑ n ∈ range (R α).N, (R α).J n ≤ j
        ∧ 0 ≤ ω ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ ω
        ∧ 0 ≤ x ∧ ∑ n ∈ range (R α).N, (R α).τ * Ξ α n ≤ x
        ∧ 0 ≤ y ∧ ∑ n ∈ range (R α).N, (R α).τ * Gn α n ≤ y) →
      totalDefect R a ≤ C * (h ^ (p + 1 / 2) + j + ω + h * σ + x + h * y) := by
  have CSa0 := hc.CSa_nonneg
  have C4p := hc.C4
  have C5p := hc.C5
  have C6p := hc.C6
  have C7p := hc.C7
  refine ⟨(c.CSa + c.C5 + c.C6 + c.C7 + Cx + c.C4) / am,
    fun P ι _ _ _ R t Ξ Gn a h p σ j ω x y H => ?_⟩
  obtain ⟨α0⟩ := ‹Nonempty P›
  have hpos : 0 < h := by rw [← (H α0).2.2.1]; exact (H α0).1.h_pos
  have X0 : 0 ≤ h ^ (p + 1 / 2) := (rpow_pos_of_pos hpos _).le
  have σ0 : 0 ≤ σ := (H α0).2.2.2.2.2.2.2.1
  have j0 : 0 ≤ j := (H α0).2.2.2.2.2.2.2.2.2.1
  have ω0 : 0 ≤ ω := (H α0).2.2.2.2.2.2.2.2.2.2.2.1
  have x0 : 0 ≤ x := (H α0).2.2.2.2.2.2.2.2.2.2.2.2.2.1
  have y0 : 0 ≤ y := (H α0).2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1
  have hσ0 : 0 ≤ h * σ := mul_nonneg hpos.le σ0
  have hy0 : 0 ≤ h * y := mul_nonneg hpos.le y0
  have per : ∀ α, (R α).Stot
      ≤ (c.CSa + c.C5 + c.C6 + c.C7 + Cx + c.C4)
        * (h ^ (p + 1 / 2) + j + ω + h * σ + x + h * y) := by
    intro α
    obtain ⟨Hb, S, eh, ep, -, -, -, -, sσ, -, sj, -, sω, -, sx, -, sy⟩ := H α
    have t1 := total_chain hc Hb S
    rw [eh, ep] at t1
    have b5 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left sσ hpos.le) C5p
    have b6 := mul_le_mul_of_nonneg_left sj C6p
    have b7 := mul_le_mul_of_nonneg_left sω C7p
    have b8 := mul_le_mul_of_nonneg_left sx hCx
    have b9 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left sy hpos.le) C4p
    have k : c.CSa * h ^ (p + 1 / 2) + c.C5 * (h * σ) + c.C6 * j + c.C7 * ω + Cx * x
        + c.C4 * (h * y) ≤ (c.CSa + c.C5 + c.C6 + c.C7 + Cx + c.C4)
          * (h ^ (p + 1 / 2) + j + ω + h * σ + x + h * y) := by
      have a1 := mul_nonneg CSa0 (add_nonneg (add_nonneg (add_nonneg (add_nonneg j0 ω0) hσ0) x0) hy0)
      have a2 := mul_nonneg C5p (add_nonneg (add_nonneg (add_nonneg (add_nonneg X0 j0) ω0) x0) hy0)
      have a3 := mul_nonneg C6p (add_nonneg (add_nonneg (add_nonneg (add_nonneg X0 ω0) hσ0) x0) hy0)
      have a4 := mul_nonneg C7p (add_nonneg (add_nonneg (add_nonneg (add_nonneg X0 j0) hσ0) x0) hy0)
      have a5 := mul_nonneg hCx (add_nonneg (add_nonneg (add_nonneg (add_nonneg X0 j0) ω0) hσ0) hy0)
      have a6 := mul_nonneg C4p (add_nonneg (add_nonneg (add_nonneg (add_nonneg X0 j0) ω0) hσ0) x0)
      linarith
    linarith
  have := totalDefect_le R a ham (fun α => (H α).2.2.2.2.2.1) (fun α => (H α).1.h_pos)
    (fun α => (H α).2.2.2.2.1) (fun α => (H α).2.2.2.2.2.2.1) per
  refine this.trans (le_of_eq ?_)
  ring

/-- 相に共通の、丸めの項の大きさ `max_αΣ_nΩ_n^α`（条件ではなく、走りの量）。 -/
noncomputable def Ωmax {P : Type*} [Fintype P] [Nonempty P] (R : P → Run ι) : ℝ :=
  univ.sup' univ_nonempty fun α => ∑ n ∈ range (R α).N, (R α).Ω n

theorem le_Ωmax {P : Type*} [Fintype P] [Nonempty P] (R : P → Run ι) (α : P) :
    ∑ n ∈ range (R α).N, (R α).Ω n ≤ Ωmax R :=
  le_sup' (fun α => ∑ n ∈ range (R α).N, (R α).Ω n) (mem_univ α)

theorem Ωmax_le {P : Type*} [Fintype P] [Nonempty P] {R : P → Run ι} {b : ℝ}
    (hb : ∀ α, ∑ n ∈ range (R α).N, (R α).Ω n ≤ b) : Ωmax R ≤ b := sup'_le _ _ fun α _ => hb α

/-- **全運動量の欠け・主な文（192 の 10 節・0 節の 2 つめの表）**：`S(T) ≤ C·h^p + (C₇/a_min)·max_αΣ_nΩ_n^α`。丸めの項は条件なしで右辺に残す。
(Z2) の全部の列は仮定に置かず、
止めた残り（和 `K_ρh⁴`）・3′ の式・標本の間の `ξ` の項・標本の反復の残り・標本の点の食い違いの分 `Cβ_n^Θ`（`Z2AllParts`。その `Ξ_n` は、
192 の今の字の `‖ξ_{θ,n}‖_{H¹}` と読む）から出す。(R4) の曲線の誤差の項も、同じ `Ξ_n` で受け、1 歩ごとには抑えられない `G_n` は、
最後の仮定の和 `Σ_nτG_n ≤ K_Gh^{p−1}` で受ける。2 相の粘性が同じ時の行。 -/
theorem order_total_Ω {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt) {g : GapConsts}
    (hg : g.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ} (ham : 0 < am) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t : P → ℕ → ℝ) (G : P → GapRun) (a : P → ℝ) (h p : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (G α).Ξ (G α).Gn ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ c.Ks * (R α).h ^ ((R α).p - 1 / 2)
        ∧ ∑ n ∈ range (R α).N, t α n ≤ Kt * (R α).h ^ ((R α).p - 1 / 2)
        ∧ Z2AllParts g (R α) (G α)
        ∧ ∑ n ∈ range (R α).N, (R α).τ * (G α).Gn n ≤ g.KG * (R α).h ^ ((R α).p - 1)) →
      totalDefect R a ≤ C * h ^ p + c.C7 / am * Ωmax R := by
  have C0 : 0 ≤ c.CS0 Kt (g.KJall c) Cx g.KΞ g.KG := by
    have := hc.CSa_nonneg; have := hc.C5; have := hc.C6; have := hc.Ks
    have := hc.T; have := hg.KΞ; have := GapConsts.KJall_nonneg hg hc; have := hc.C4; have := hg.KG
    unfold Consts.CS0
    positivity
  refine ⟨c.CS0 Kt (g.KJall c) Cx g.KΞ g.KG / am, div_nonneg C0 ham.le, fun P ι _ _ _ R t G a h p H => ?_⟩
  have per : ∀ α, (R α).Stot ≤ c.CS0 Kt (g.KJall c) Cx g.KΞ g.KG * h ^ p + c.C7 * Ωmax R := by
    intro α
    obtain ⟨Hb, S, eh, ep, -, -, -, Z1, Z1t, Zp, Gs⟩ := H α
    have t1 := total_order_Ω hc hKt hCx hg.KΞ Hb S Z1 Z1t (Z2all_of_parts hc hg Hb Zp) Zp.slope Gs
    have o := mul_le_mul_of_nonneg_left (le_Ωmax R α) hc.C7
    rw [eh, ep] at t1
    linarith
  have := totalDefect_le R a ham (fun α => (H α).2.2.2.2.2.1) (fun α => (H α).1.h_pos)
    (fun α => (H α).2.2.2.2.1) (fun α => (H α).2.2.2.2.2.2.1) per
  refine this.trans (le_of_eq ?_)
  ring

/-- **系①・全運動量の次数（`R ≤ Ch^p` だけで読んだ数）：主（`p = 4`）で `Ch⁴`、系（`p = 3.5`）で `Ch^{3.5}`**。
(Z3) でなく `Σ_nΩ_n ≤ K·h^p` の下（`K` は走りの全称の前の数）。次数は②と同じ。 -/
theorem order_total_R {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt) {g : GapConsts}
    (hg : g.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ} (ham : 0 < am) (K : ℝ) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t : P → ℕ → ℝ) (G : P → GapRun) (a : P → ℝ) (h p : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (G α).Ξ (G α).Gn ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ c.Ks * (R α).h ^ ((R α).p - 1 / 2)
        ∧ ∑ n ∈ range (R α).N, t α n ≤ Kt * (R α).h ^ ((R α).p - 1 / 2)
        ∧ Z2AllParts g (R α) (G α)
        ∧ ∑ n ∈ range (R α).N, (R α).τ * (G α).Gn n ≤ g.KG * (R α).h ^ ((R α).p - 1)) →
      (∀ α, ∑ n ∈ range (R α).N, (R α).Ω n ≤ K * h ^ p) →
      (p = 4 → totalDefect R a ≤ C * h ^ (4:ℝ))
      ∧ (p = 7 / 2 → totalDefect R a ≤ C * h ^ (7 / 2 : ℝ)) := by
  obtain ⟨C, -, key⟩ := order_total_Ω hc hKt hg hCx ham
  refine ⟨C + c.C7 / am * K, fun P ι _ _ _ R t G a h p H S => ?_⟩
  have k : totalDefect R a ≤ (C + c.C7 / am * K) * h ^ p := by
    have t1 := key P ι R t G a h p H
    have o := mul_le_mul_of_nonneg_left (Ωmax_le S) (div_nonneg hc.C7 ham.le)
    rw [add_mul]
    linarith
  refine ⟨fun hp => ?_, fun hp => ?_⟩ <;> rwa [hp] at k

/-- **系②・全運動量の次数（丸めの和の仮定つき：最後の仮定が (Z3)。この次数には余分に強い）：主（`p = 4`）で `Ch⁴`、系（`p = 3.5`）で `Ch^{3.5}`**。 -/
theorem order_total {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt) {g : GapConsts}
    (hg : g.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ} (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t : P → ℕ → ℝ) (G : P → GapRun) (a : P → ℝ) (h p : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (G α).Ξ (G α).Gn ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ c.Ks * (R α).h ^ ((R α).p - 1 / 2)
        ∧ ∑ n ∈ range (R α).N, t α n ≤ Kt * (R α).h ^ ((R α).p - 1 / 2)
        ∧ Z2AllParts g (R α) (G α)
        ∧ ∑ n ∈ range (R α).N, (R α).τ * (G α).Gn n ≤ g.KG * (R α).h ^ ((R α).p - 1)
        ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ c.KΩ * (R α).h ^ ((R α).p + 1 / 2)) →
      (p = 4 → totalDefect R a ≤ C * h ^ (4:ℝ))
      ∧ (p = 7 / 2 → totalDefect R a ≤ C * h ^ (7 / 2 : ℝ)) := by
  obtain ⟨C, key⟩ := order_total_R hc hKt hg hCx ham c.KΩ
  refine ⟨C, fun P ι _ _ _ R t G a h p H => key P ι R t G a h p (fun α => ?_) fun α => ?_⟩
  · obtain ⟨a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, -⟩ := H α
    exact ⟨a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11⟩
  · obtain ⟨B, -, eh, ep, -, -, -, -, -, -, -, Z3⟩ := H α
    rw [← eh, ← ep]
    exact Z3.trans (mul_le_mul_of_nonneg_left
      (rpow_le_rpow_of_exponent_ge B.h_pos B.h_le_one (by linarith)) hc.KΩ)

/-! 2. 仮定が空でない例 -/

section ExampleTotal

variable [DecidableEq ι] {e0 : ι} {band : Finset ι} {M : ι → ℝ} {h : ℝ} {N : ℕ} {p j jinf d : ℝ}

theorem exJ_sum_single [Fintype ι] (x : ℝ) : ∑ e : ι, (if e = e0 then x else 0) = x := by
  simp

/-- 例は全運動量の行を満たす（(R6) が等号：`h²·d = J`）。 -/
theorem exJ_total [Fintype ι] (hh : 0 < h) (hd : 0 ≤ d) (hj : h ^ 2 * d = j) {t Ξ Gn : ℕ → ℝ}
    (ht : ∀ n, 0 ≤ t n) (hΞ : ∀ n, 0 ≤ Ξ n) (hG : ∀ n, 0 ≤ Gn n) :
    TotalRows exConsts 1 (exRunJ e0 band M h N p j jinf d) t Ξ Gn := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro n _
    show h ^ 2 * |∑ _e : ι, (0:ℝ)| ≤ 1 * h ^ (7:ℝ)
    rw [sum_const_zero, abs_zero, mul_zero]; positivity
  · intro n _
    show h ^ 2 * |∑ _e : ι, (0:ℝ)| ≤ 1 * h ^ (3:ℝ) * 0
    rw [sum_const_zero, abs_zero, mul_zero, mul_zero]
  · intro n _
    show h ^ 2 * |∑ _e : ι, (0:ℝ)| ≤ 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (0 + 0)
    rw [sum_const_zero, abs_zero, mul_zero, add_zero, mul_zero]
  · intro n _
    show h ^ 2 * |∑ _e : ι, (0:ℝ)| ≤ 1 * h ^ 2 * h * (exRunJ e0 band M h N p j jinf d).X n
      + 1 * h ^ 2 * Ξ n + 1 * h ^ 2 * h * Gn n + 1 * h ^ 2 * h ^ (3 / 2 : ℝ) * 0
    rw [sum_const_zero, abs_zero, mul_zero]
    have := exJ_X_nonneg (e0 := e0) (band := band) (M := M) (N := N) (p := p) (j := j)
      (jinf := jinf) (d := d) hh n
    have := hΞ n
    have := hG n
    positivity
  · intro n _
    show h ^ 2 * |∑ _e : ι, (0:ℝ)| ≤ 1 * h * (0 + t n)
    rw [sum_const_zero, abs_zero, mul_zero]
    have := ht n
    positivity
  · intro n _
    show h ^ 2 * |∑ e : ι, (if e = e0 then d else 0)| ≤ 1 * j
    rw [exJ_sum_single, abs_of_nonneg hd, one_mul, hj]
  · intro n _
    show h ^ 2 * |∑ _e : ι, (0:ℝ)| ≤ 1 * 0
    rw [sum_const_zero, abs_zero, mul_zero, mul_zero]

end ExampleTotal

/-- 全運動量：相 2 つ・箱 2 つ・`h = 1/(k+1)`、付け替えは `(1, −1)`（0 でない）、
`‖ξ_{θ,n}‖_{H¹} = h^{3.5}`・`t_n > 0`、**`G_n = h^{p−1} > 0`（和 `Σ_nτG_n = h^{p−1}` ちょうど）・`β_n = h²·h^p > 0`（和 `h^p` ちょうど）**、
欠けは (R6) の分だけ（(R4) の `ξ`・`G_n` の項は左辺 0 で成る）。
仮定が全部成り、`S(T) = h^{3.5}` ちょうど（`p = 3.5`。冪は落とせない）。 -/
theorem nonvacuous_total (k : ℕ) : ∃ (h : ℝ) (R : Bool → Run Bool) (t : Bool → ℕ → ℝ)
    (G : Bool → GapRun) (a : Bool → ℝ), h = 1 / (k + 1) ∧ 0 < h
    ∧ (∀ α, Base exConsts (R α) ∧ TotalRows exConsts 1 (R α) (t α) (G α).Ξ (G α).Gn ∧ (R α).h = h ∧ (R α).p = 7 / 2
      ∧ 0 < (R α).ρ ∧ 1 ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
      ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ exConsts.Ks * (R α).h ^ ((R α).p - 1 / 2)
      ∧ ∑ n ∈ range (R α).N, t α n ≤ 1 * (R α).h ^ ((R α).p - 1 / 2)
      ∧ Z2AllParts exGap (R α) (G α)
      ∧ ∑ n ∈ range (R α).N, (R α).τ * (G α).Gn n ≤ exGap.KG * (R α).h ^ ((R α).p - 1)
      ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ exConsts.KΩ * (R α).h ^ ((R α).p + 1 / 2)
      ∧ (R α).M true 0 = 1 ∧ (∀ n, 0 < t α n) ∧ (∀ n, 0 < (G α).Ξ n)
      ∧ (∀ n, 0 < (G α).β n) ∧ (∀ n, 0 < (G α).Gn n))
    ∧ totalDefect R a = h ^ (7 / 2 : ℝ) := by
  obtain ⟨hh, hh1, hN⟩ := ex_grid k
  obtain ⟨h, hdef⟩ : ∃ h : ℝ, h = 1 / (k + 1) := ⟨_, rfl⟩
  rw [← hdef] at hh hh1 hN
  have hp : (3:ℝ) ≤ 7 / 2 ∧ (7 / 2 : ℝ) ≤ 9 / 2 := by norm_num
  have d1 : 0 < h ^ (7 / 2 : ℝ) := rpow_pos_of_pos hh _
  have t0 : 0 < h ^ 2 * h ^ (3:ℝ) := by positivity
  have P2 : ∀ n < (k + 1) ^ 2, ∑ e : Bool, exSliver.M 1 e = 0 := fun n _ =>
    exSliver.sum_M 1 univ exSliver_facts.1 exSliver_facts.2.1
  refine ⟨h, fun _ => exRunJ true {true} (exSliver.M 1) h ((k + 1) ^ 2) (7 / 2)
      (h ^ 2 * h ^ (7 / 2 : ℝ)) 0 (h ^ (7 / 2 : ℝ)), fun _ _ => h ^ 2 * h ^ (3:ℝ),
    fun _ => ⟨0, fun _ => 0, fun _ => h ^ (7 / 2 : ℝ), fun _ => 0, fun _ => h ^ 2 * h ^ (7 / 2 : ℝ),
      fun _ => h ^ ((7:ℝ) / 2 - 1)⟩, fun _ => 1, hdef, hh,
    fun α => ⟨exJ_base hh hh1 hN hp,
      exJ_total hh d1.le rfl (fun _ => t0.le) (fun _ => d1.le) fun _ => (rpow_pos_of_pos hh _).le, rfl, rfl,
      by show (0:ℝ) < 1; norm_num, le_rfl, P2, ?_, ?_, ⟨?_, ?_, ?_, ?_, ?_, ?_⟩, ?_, ?_,
      exSliver_facts.2.2.1, fun _ => t0, fun _ => d1, fun _ => mul_pos (pow_pos hh 2) d1,
      fun _ => rpow_pos_of_pos hh _⟩, ?_⟩
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ ((7:ℝ) / 2 - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), h ^ 2 * h ^ (3:ℝ) ≤ 1 * h ^ ((7:ℝ) / 2 - 1 / 2)
    rw [sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN]
    exact le_of_eq (by norm_num)
  · intro n _
    show h ^ 2 * h ^ (7 / 2 : ℝ) ≤ 1 * 0 + 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (h ^ (9 / 2 : ℝ) + 0)
      + 1 * h ^ 2 * h ^ (7 / 2 : ℝ) + 0 + h ^ 2 * h ^ (7 / 2 : ℝ)
    have : 0 ≤ 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (h ^ (9 / 2 : ℝ) + 0) := by positivity
    have : 0 ≤ h ^ 2 * h ^ (7 / 2 : ℝ) := by positivity
    linarith
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), h ^ 2 * h ^ (7 / 2 : ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
    rw [sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN]
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (4:ℝ)
    rw [sum_const_zero]; positivity
  · intro n _
    show h ^ (7 / 2 : ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
    rw [one_mul]
  · show (7 / 2 : ℝ) ≤ 4
    norm_num
  · show ∑ _n ∈ range ((k + 1) ^ 2), h ^ 2 * h ^ ((7:ℝ) / 2 - 1) ≤ 1 * h ^ ((7:ℝ) / 2 - 1)
    rw [sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN]
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ ((7:ℝ) / 2 + 1 / 2)
    rw [sum_const_zero]; positivity
  · have D : ∑ _n ∈ range ((k + 1) ^ 2), ∑ e : Bool,
        (exSliver.M 1 e + h ^ 2 * (if e = true then h ^ (7 / 2 : ℝ) else 0))
        = h ^ (7 / 2 : ℝ) := by
      have s1 : ∑ e : Bool, (exSliver.M 1 e + h ^ 2 * (if e = true then h ^ (7 / 2 : ℝ) else 0))
          = h ^ 2 * h ^ (7 / 2 : ℝ) := by
        rw [sum_add_distrib, P2 0 (by positivity), ← mul_sum, exJ_sum_single, zero_add]
      rw [s1, sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN, one_mul]
    show |∑ _α : Bool, ∑ _n ∈ range ((k + 1) ^ 2), ∑ e : Bool,
        (exSliver.M 1 e + h ^ 2 * (if e = true then h ^ (7 / 2 : ℝ) else 0))|
        / ∑ _α : Bool, (1:ℝ) * 1 = _
    rw [D, Fintype.sum_bool, Fintype.sum_bool, abs_of_pos (by positivity)]
    ring

/-- **丸めの項が 0 でない例・全運動量（#1009）**：相 1 つ・箱 2 つ・`h = 1/(k+1)`、付け替えは `(1, −1)`、欠けは (R7) の分だけ。
`order_total_Ω` の仮定を全部満たし、`Σ_nΩ_n = h^p > 0`（(Z3) は `h → 0` で破れる：`exΩ_not_Z3`）、`S(T) = Σ_nΩ_n` ちょうど。 -/
theorem nonvacuous_total_Ω (k : ℕ) (p : ℝ) (hp : 3 ≤ p ∧ p ≤ 4) :
    ∃ (h : ℝ) (R : Unit → Run Bool), h = 1 / (k + 1) ∧ 0 < h
      ∧ (∀ α, Base exConsts (R α) ∧ TotalRows exConsts 1 (R α) (fun _ => 0) (fun _ => 0) (fun _ => 0)
        ∧ (R α).h = h ∧ (R α).p = p ∧ 0 < (R α).ρ ∧ (1:ℝ) ≤ 1 ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ exConsts.Ks * (R α).h ^ ((R α).p - 1 / 2)
        ∧ ∑ _n ∈ range (R α).N, (0:ℝ) ≤ 1 * (R α).h ^ ((R α).p - 1 / 2)
        ∧ Z2AllParts exGap (R α) ⟨0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0⟩
        ∧ ∑ _n ∈ range (R α).N, (R α).τ * (0:ℝ) ≤ exGap.KG * (R α).h ^ ((R α).p - 1))
      ∧ (R ()).M true 0 = 1 ∧ (∀ n, 0 < (R ()).Ω n)
      ∧ ∑ n ∈ range (R ()).N, (R ()).Ω n = h ^ p
      ∧ totalDefect R (fun _ => 1) = ∑ n ∈ range (R ()).N, (R ()).Ω n := by
  obtain ⟨hh, hh1, hN⟩ := ex_grid k
  obtain ⟨h, hdef⟩ : ∃ h : ℝ, h = 1 / (k + 1) := ⟨_, rfl⟩
  rw [← hdef] at hh hh1 hN
  have hp' : 3 ≤ p ∧ p ≤ 9 / 2 := ⟨hp.1, by linarith [hp.2]⟩
  obtain ⟨w, hw⟩ : ∃ w : ℝ, w = h ^ 2 * h ^ p := ⟨_, rfl⟩
  have w0 : 0 < w := by rw [hw]; positivity
  have x0 : 0 ≤ h ^ (-2:ℝ) * w := by positivity
  have sΩ : ∑ _n ∈ range ((k + 1) ^ 2), w = h ^ p := by
    rw [sum_const, card_range, nsmul_eq_mul, hw, ← mul_assoc, hN, one_mul]
  have e2 : h ^ 2 * (h ^ (-2:ℝ) * w) = w := by
    have : h ^ 2 * h ^ (-2:ℝ) = 1 := by
      rw [← rpow_natCast h 2, ← rpow_add hh]; norm_num
    rw [← mul_assoc, this, one_mul]
  have P2 : ∑ e : Bool, exSliver.M 1 e = 0 :=
    exSliver.sum_M 1 univ exSliver_facts.1 exSliver_facts.2.1
  have rows : TotalRows exConsts 1 (exRunΩ true {true} (exSliver.M 1) h ((k + 1) ^ 2) p w)
      (fun _ => 0) (fun _ => 0) (fun _ => 0) := by
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · intro n _
      show h ^ 2 * |∑ _e : Bool, (0:ℝ)| ≤ 1 * h ^ (7:ℝ)
      rw [sum_const_zero, abs_zero, mul_zero]; positivity
    · intro n _
      show h ^ 2 * |∑ _e : Bool, (0:ℝ)| ≤ 1 * h ^ (3:ℝ) * 0
      rw [sum_const_zero, abs_zero, mul_zero, mul_zero]
    · intro n _
      show h ^ 2 * |∑ _e : Bool, (0:ℝ)| ≤ 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (0 + 0)
      rw [sum_const_zero, abs_zero, mul_zero, add_zero, mul_zero]
    · intro n _
      show h ^ 2 * |∑ _e : Bool, (0:ℝ)|
        ≤ 1 * h ^ 2 * h * (exRunΩ true {true} (exSliver.M 1) h ((k + 1) ^ 2) p w).X n
          + 1 * h ^ 2 * 0 + 1 * h ^ 2 * h * 0 + 1 * h ^ 2 * h ^ (3 / 2 : ℝ) * 0
      rw [sum_const_zero, abs_zero, mul_zero]
      have := exΩ_X_nonneg (e0 := true) (band := {true}) (M := exSliver.M 1) (N := (k + 1) ^ 2)
        (p := p) (w := w) hh n
      positivity
    · intro n _
      show h ^ 2 * |∑ _e : Bool, (0:ℝ)| ≤ 1 * h * (0 + 0)
      rw [sum_const_zero, abs_zero, mul_zero, add_zero, mul_zero]
    · intro n _
      show h ^ 2 * |∑ _e : Bool, (0:ℝ)| ≤ 1 * 0
      rw [sum_const_zero, abs_zero, mul_zero, mul_zero]
    · intro n _
      show h ^ 2 * |∑ e : Bool, (if e = true then h ^ (-2:ℝ) * w else 0)| ≤ 1 * w
      rw [exJ_sum_single, abs_of_nonneg x0, e2, one_mul]
  refine ⟨h, fun _ => exRunΩ true {true} (exSliver.M 1) h ((k + 1) ^ 2) p w, hdef, hh,
    fun _ => ⟨exΩ_base hh hh1 hN hp', rows, rfl, rfl, by show (0:ℝ) < 1; norm_num, le_rfl,
      fun _ _ => P2, ?_, ?_, ⟨?_, ?_, ?_, ?_, ?_, hp.2⟩, ?_⟩, exSliver_facts.2.2.1, fun _ => w0, sΩ, ?_⟩
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · intro n _
    show (0:ℝ) ≤ 1 * 0 + 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (h ^ (9 / 2 : ℝ) + 0) + 1 * h ^ 2 * 0 + 0 + 0
    positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (4:ℝ)
    rw [sum_const_zero]; positivity
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), h ^ 2 * (0:ℝ) ≤ 1 * h ^ (p - 1)
    simp only [mul_zero, sum_const_zero]; positivity
  · show |∑ _α : Unit, ∑ _n ∈ range ((k + 1) ^ 2), ∑ e : Bool,
        (exSliver.M 1 e + h ^ 2 * (if e = true then h ^ (-2:ℝ) * w else 0))|
        / ∑ _α : Unit, (1:ℝ) * 1 = ∑ _n ∈ range ((k + 1) ^ 2), w
    have s1 : ∑ e : Bool, (exSliver.M 1 e + h ^ 2 * (if e = true then h ^ (-2:ℝ) * w else 0)) = w := by
      rw [sum_add_distrib, P2, ← mul_sum, exJ_sum_single, zero_add, e2]
    simp only [s1, univ_unique, sum_singleton]
    rw [sΩ, abs_of_pos (rpow_pos_of_pos hh _), mul_one, div_one]

end CrestFormal.BudgetChain

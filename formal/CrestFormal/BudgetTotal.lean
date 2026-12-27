import Mathlib
import CrestFormal.BudgetNow

/-! 研究 #842（成果物 3 の段 1 の続き）：**全運動量の欠け `S(T)` の「推論の鎖」**。
紙：`docs/notes/192_local_balance_theorem.md`（PR #885 の先頭 `ec48fe34` の版）の 10 節。

**Lean が確かめるのは鎖だけ**。10 節の表の 7 行（1 歩の、全部の箱の和の上界）・入力 (N1)(N2)・残差の線 (Z1)(Z3)・
(Z2) の出どころの 1 歩の分け・曲線の誤差の大きさは、名前つきの仮定で、紙の札のまま。今の CREST がこの仮定を満たす事は Lean の外。

**(R4) の行**：192 の今の字は `Cτ(hX_n + hΞ_n + h^{3/2}A_n)`（`Ξ_n = ‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹}`）。ここは、逆不等式
`hΞ_n ≤ C‖ξ_{θ,n}‖_{H¹}` の後の形 `CτhX_n + C_ξτ‖ξ_{θ,n}‖_{H¹} + Cτh^{3/2}A_n` で受ける。次数は主 4・系 3.5 で、
今の仮定だけで言え、(β₂)（Issue #892）は要らない（192 の 10 節）。(R4) の曲線の誤差の項と (R6) は余り 0。

1 歩・1 箱の上界（定理 L の (R4) を含む `AllBoxes`）は、どの文も使わない。 -/

namespace CrestFormal.BudgetChain

open Finset Real

variable {ι : Type*}

/-! 1. 全運動量の欠け（192 の 10 節） -/

/-- 1 つの相・1 つの成分の分：`h²·|Σ_n Σ_e δ_e^n|`。 -/
noncomputable def Run.Stot [Fintype ι] (R : Run ι) : ℝ :=
  R.h ^ 2 * |∑ n ∈ range R.N, ∑ e, R.defect e n|

/-- **10 節の表**の「1 歩の、全部の箱の和（`h²` × 和の絶対値）」の列。`t` ＝接線の残差 `t_n = ‖σ_n·t‖_{H¹(Γ)}`、
`Ξ` ＝数値の曲線の誤差 `‖ξ_{θ,n}‖_{H¹}`。欄の名 `S1`〜`S7` は、紙の行 (R1)〜(R7)。
**(R4) の行の `C_ξτ‖ξ_{θ,n}‖_{H¹}`** は、紙の `CτhΞ_n` に逆不等式 `h‖∂_s²ν_θ‖ ≤ C‖ξ_θ‖_{H¹}` を当てた形。 -/
structure TotalRows [Fintype ι] (c : Consts) (Cx : ℝ) (R : Run ι) (t Ξ : ℕ → ℝ) : Prop where
  /-- **(R1)** `Ch⁷` -/
  S1 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d1 e n| ≤ c.C1 * R.h ^ (7:ℝ)
  /-- **(R2)** `Ch³U_{n+1}` -/
  S2 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d2 e n| ≤ c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
  /-- **(R3)** `Cτh^{1/2}(A_n + E_n)` -/
  S3 : ∀ n < R.N,
    R.h ^ 2 * |∑ e, R.d3 e n| ≤ c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n)
  /-- **(R4)** `CτhX_n + C_ξτ‖ξ_{θ,n}‖_{H¹} + Cτh^{3/2}A_n` -/
  S4 : ∀ n < R.N,
    R.h ^ 2 * |∑ e, R.d4 e n| ≤ c.C4 * R.τ * R.h * R.X n + Cx * R.τ * Ξ n
      + c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n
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

/-- (Z1)〜(Z3) と `‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p` を入れた後の定数。`KJ` は (Z2) の全部の列の定数。 -/
noncomputable def Consts.CS (c : Consts) (Kt KJ Cx KΞ : ℝ) : ℝ :=
  c.CSa + c.C5 * (c.Ks + Kt) + c.C6 * KJ + c.C7 * c.KΩ + Cx * c.T * KΞ

theorem Consts.Valid.CSa_nonneg {c : Consts} (hc : c.Valid) : 0 ≤ c.CSa := by
  have := hc.T; have := hc.c1; have := hc.C1; have := hc.C2; have := hc.C3; have := hc.C4
  have := hc.KA; have := hc.KE; have := hc.KU
  unfold Consts.CSa
  positivity

theorem Consts.Valid.CS_nonneg {c : Consts} (hc : c.Valid) {Kt KJ Cx KΞ : ℝ}
    (hKt : 0 ≤ Kt) (hKJ : 0 ≤ KJ) (hCx : 0 ≤ Cx) (hKΞ : 0 ≤ KΞ) : 0 ≤ c.CS Kt KJ Cx KΞ := by
  have := hc.CSa_nonneg; have := hc.C5; have := hc.C6; have := hc.C7; have := hc.Ks
  have := hc.KΩ; have := hc.T
  unfold Consts.CS
  positivity

theorem GapConsts.KJall_nonneg {g : GapConsts} (hg : g.Valid) {c : Consts} (hc : c.Valid) :
    0 ≤ g.KJall c := by
  have := hg.Kω; have := hg.Cρ; have := hg.Kρ; have := hg.C3p; have := hg.cξ; have := hg.KΞ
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
theorem total_chain [Fintype ι] {c : Consts} (hc : c.Valid) {Cx : ℝ} {R : Run ι} {t Ξ : ℕ → ℝ}
    (H : Base c R) (S : TotalRows c Cx R t Ξ) :
    R.Stot ≤ c.CSa * R.h ^ (R.p + 1 / 2) + c.C5 * (R.h * ∑ n ∈ range R.N, (R.s n + t n))
      + c.C6 * ∑ n ∈ range R.N, R.J n + c.C7 * ∑ n ∈ range R.N, R.Ω n
      + Cx * ∑ n ∈ range R.N, R.τ * Ξ n := by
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
          + c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n)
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
          + c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n)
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
  have s7 : ∑ n ∈ range R.N, c.C7 * R.Ω n = c.C7 * ∑ n ∈ range R.N, R.Ω n := by rw [mul_sum]
  simp only [sum_add_distrib] at main
  rw [s5, s6, s7, s8] at main
  have e : c.CSa * R.h ^ (R.p + 1 / 2) = c.T / c.c1 * c.C1 * R.h ^ (R.p + 1 / 2)
      + c.T / c.c1 * (c.C2 * c.KU) * R.h ^ (R.p + 1 / 2)
      + c.C3 * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p + 1 / 2)
      + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1) * R.h ^ (R.p + 1 / 2)
      + c.C4 * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p + 1 / 2) := by
    unfold Consts.CSa; ring
  rw [e]
  linarith

/-- 相ごとの次数：`Σ_nJ_n ≤ K_Jh^p` と `‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p` を入れると `h^p`。
余りが 0 の行は (R6) と、(R4) の曲線の誤差の項の 2 つ（ほかは 1/2 以上）。 -/
theorem total_order [Fintype ι] {c : Consts} (hc : c.Valid) {Kt KJ Cx KΞ : ℝ} (hKt : 0 ≤ Kt)
    (hCx : 0 ≤ Cx) (hKΞ : 0 ≤ KΞ) {R : Run ι} {t Ξ : ℕ → ℝ} (H : Base c R)
    (S : TotalRows c Cx R t Ξ)
    (Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2))
    (Z1t : ∑ n ∈ range R.N, t n ≤ Kt * R.h ^ (R.p - 1 / 2))
    (Z2 : ∑ n ∈ range R.N, R.J n ≤ KJ * R.h ^ R.p)
    (Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2))
    (slope : ∀ n < R.N, Ξ n ≤ KΞ * R.h ^ R.p) :
    R.Stot ≤ c.CS Kt KJ Cx KΞ * R.h ^ R.p := by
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
  have b7 : c.C7 * ∑ n ∈ range R.N, R.Ω n ≤ c.C7 * c.KΩ * R.h ^ R.p := by
    calc c.C7 * ∑ n ∈ range R.N, R.Ω n ≤ c.C7 * (c.KΩ * R.h ^ (R.p + 1 / 2)) :=
          mul_le_mul_of_nonneg_left Z3 hc.C7
      _ = c.C7 * c.KΩ * R.h ^ (R.p + 1 / 2) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left m (mul_nonneg hc.C7 hc.KΩ)
  have e : c.CS Kt KJ Cx KΞ * R.h ^ R.p = c.CSa * R.h ^ R.p + c.C5 * (c.Ks + Kt) * R.h ^ R.p
      + c.C6 * KJ * R.h ^ R.p + c.C7 * c.KΩ * R.h ^ R.p + Cx * c.T * KΞ * R.h ^ R.p := by
    unfold Consts.CS; ring
  rw [e]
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

/-- **10 節の結論の式**：`S(T) ≤ C(h^{p+1/2} + ΣJ_n + ΣΩ_n + hΣ(s_n + t_n) + Στ‖ξ_{θ,n}‖_{H¹})`
（最後の項は、192 の今の字の `hΣτΞ_n` に逆不等式を当てた形。`σ, j, ω, x` ＝相に共通の、和の上界）。 -/
theorem total_conclusion {c : Consts} (hc : c.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ}
    (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t Ξ : P → ℕ → ℝ) (a : P → ℝ) (h p σ j ω x : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (Ξ α) ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ 0 ≤ σ ∧ ∑ n ∈ range (R α).N, ((R α).s n + t α n) ≤ σ
        ∧ 0 ≤ j ∧ ∑ n ∈ range (R α).N, (R α).J n ≤ j
        ∧ 0 ≤ ω ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ ω
        ∧ 0 ≤ x ∧ ∑ n ∈ range (R α).N, (R α).τ * Ξ α n ≤ x) →
      totalDefect R a ≤ C * (h ^ (p + 1 / 2) + j + ω + h * σ + x) := by
  have CSa0 := hc.CSa_nonneg
  have C5p := hc.C5
  have C6p := hc.C6
  have C7p := hc.C7
  refine ⟨(c.CSa + c.C5 + c.C6 + c.C7 + Cx) / am,
    fun P ι _ _ _ R t Ξ a h p σ j ω x H => ?_⟩
  obtain ⟨α0⟩ := ‹Nonempty P›
  have hpos : 0 < h := by rw [← (H α0).2.2.1]; exact (H α0).1.h_pos
  have X0 : 0 ≤ h ^ (p + 1 / 2) := (rpow_pos_of_pos hpos _).le
  have σ0 : 0 ≤ σ := (H α0).2.2.2.2.2.2.2.1
  have j0 : 0 ≤ j := (H α0).2.2.2.2.2.2.2.2.2.1
  have ω0 : 0 ≤ ω := (H α0).2.2.2.2.2.2.2.2.2.2.2.1
  have x0 : 0 ≤ x := (H α0).2.2.2.2.2.2.2.2.2.2.2.2.2.1
  have hσ0 : 0 ≤ h * σ := mul_nonneg hpos.le σ0
  have per : ∀ α, (R α).Stot
      ≤ (c.CSa + c.C5 + c.C6 + c.C7 + Cx) * (h ^ (p + 1 / 2) + j + ω + h * σ + x) := by
    intro α
    obtain ⟨Hb, S, eh, ep, -, -, -, -, sσ, -, sj, -, sω, -, sx⟩ := H α
    have t1 := total_chain hc Hb S
    rw [eh, ep] at t1
    have b5 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left sσ hpos.le) C5p
    have b6 := mul_le_mul_of_nonneg_left sj C6p
    have b7 := mul_le_mul_of_nonneg_left sω C7p
    have b8 := mul_le_mul_of_nonneg_left sx hCx
    have k : c.CSa * h ^ (p + 1 / 2) + c.C5 * (h * σ) + c.C6 * j + c.C7 * ω + Cx * x
        ≤ (c.CSa + c.C5 + c.C6 + c.C7 + Cx) * (h ^ (p + 1 / 2) + j + ω + h * σ + x) := by
      have a1 := mul_nonneg CSa0 (add_nonneg (add_nonneg (add_nonneg j0 ω0) hσ0) x0)
      have a2 := mul_nonneg C5p (add_nonneg (add_nonneg (add_nonneg X0 j0) ω0) x0)
      have a3 := mul_nonneg C6p (add_nonneg (add_nonneg (add_nonneg X0 ω0) hσ0) x0)
      have a4 := mul_nonneg C7p (add_nonneg (add_nonneg (add_nonneg X0 j0) hσ0) x0)
      have a5 := mul_nonneg hCx (add_nonneg (add_nonneg (add_nonneg X0 j0) ω0) hσ0)
      linarith
    linarith
  have := totalDefect_le R a ham (fun α => (H α).2.2.2.2.2.1) (fun α => (H α).1.h_pos)
    (fun α => (H α).2.2.2.2.1) (fun α => (H α).2.2.2.2.2.2.1) per
  refine this.trans (le_of_eq ?_)
  ring

/-- **全運動量の次数：主（`p = 4`）で `Ch⁴`、系（`p = 3.5`）で `Ch^{3.5}`**。(Z2) の全部の列は仮定に置かず、
止めた残り（和 `K_ρh⁴`）・3′ の式・標本の間の `ξ` の項（`Z2AllParts`。その `Ξ_n` は、192 の今の字の `‖ξ_{θ,n}‖_{H¹}` と
読む）から出す。(R4) の曲線の誤差の項も、同じ `Ξ_n` で受ける。 -/
theorem order_total {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt) {g : GapConsts}
    (hg : g.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ} (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t : P → ℕ → ℝ) (G : P → GapRun) (a : P → ℝ) (h p : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (G α).Ξ ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ c.Ks * (R α).h ^ ((R α).p - 1 / 2)
        ∧ ∑ n ∈ range (R α).N, t α n ≤ Kt * (R α).h ^ ((R α).p - 1 / 2)
        ∧ Z2AllParts g (R α) (G α)
        ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ c.KΩ * (R α).h ^ ((R α).p + 1 / 2)) →
      (p = 4 → totalDefect R a ≤ C * h ^ (4:ℝ))
      ∧ (p = 7 / 2 → totalDefect R a ≤ C * h ^ (7 / 2 : ℝ)) := by
  refine ⟨c.CS Kt (g.KJall c) Cx g.KΞ / am, fun P ι _ _ _ R t G a h p H => ?_⟩
  have key : totalDefect R a ≤ c.CS Kt (g.KJall c) Cx g.KΞ / am * h ^ p := by
    have per : ∀ α, (R α).Stot ≤ c.CS Kt (g.KJall c) Cx g.KΞ * h ^ p := by
      intro α
      obtain ⟨Hb, S, eh, ep, -, -, -, Z1, Z1t, Zp, Z3⟩ := H α
      rw [← eh, ← ep]
      exact total_order hc hKt hCx hg.KΞ Hb S Z1 Z1t (Z2all_of_parts hc hg Hb Zp) Z3 Zp.slope
    have := totalDefect_le R a ham (fun α => (H α).2.2.2.2.2.1) (fun α => (H α).1.h_pos)
      (fun α => (H α).2.2.2.2.1) (fun α => (H α).2.2.2.2.2.2.1) per
    refine this.trans (le_of_eq ?_)
    ring
  refine ⟨fun hp => ?_, fun hp => ?_⟩ <;> rwa [hp] at key

/-! 2. 仮定が空でない例 -/

section ExampleTotal

variable [DecidableEq ι] {e0 : ι} {band : Finset ι} {M : ι → ℝ} {h : ℝ} {N : ℕ} {p j jinf d : ℝ}

theorem exJ_sum_single [Fintype ι] (x : ℝ) : ∑ e : ι, (if e = e0 then x else 0) = x := by
  simp

/-- 例は全運動量の行を満たす（(R6) が等号：`h²·d = J`）。 -/
theorem exJ_total [Fintype ι] (hh : 0 < h) (hd : 0 ≤ d) (hj : h ^ 2 * d = j) {t Ξ : ℕ → ℝ}
    (ht : ∀ n, 0 ≤ t n) (hΞ : ∀ n, 0 ≤ Ξ n) :
    TotalRows exConsts 1 (exRunJ e0 band M h N p j jinf d) t Ξ := by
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
      + 1 * h ^ 2 * Ξ n + 1 * h ^ 2 * h ^ (3 / 2 : ℝ) * 0
    rw [sum_const_zero, abs_zero, mul_zero]
    have := exJ_X_nonneg (e0 := e0) (band := band) (M := M) (N := N) (p := p) (j := j)
      (jinf := jinf) (d := d) hh n
    have := hΞ n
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
`‖ξ_{θ,n}‖_{H¹} = h^{3.5}`・`t_n > 0`、欠けは (R6) の分だけ（(R4) の `ξ` の項は左辺 0 で成る）。
仮定が全部成り、`S(T) = h^{3.5}` ちょうど（`p = 3.5`。冪は落とせない）。 -/
theorem nonvacuous_total (k : ℕ) : ∃ (h : ℝ) (R : Bool → Run Bool) (t : Bool → ℕ → ℝ)
    (G : Bool → GapRun) (a : Bool → ℝ), h = 1 / (k + 1) ∧ 0 < h
    ∧ (∀ α, Base exConsts (R α) ∧ TotalRows exConsts 1 (R α) (t α) (G α).Ξ ∧ (R α).h = h ∧ (R α).p = 7 / 2
      ∧ 0 < (R α).ρ ∧ 1 ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
      ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ exConsts.Ks * (R α).h ^ ((R α).p - 1 / 2)
      ∧ ∑ n ∈ range (R α).N, t α n ≤ 1 * (R α).h ^ ((R α).p - 1 / 2)
      ∧ Z2AllParts exGap (R α) (G α)
      ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ exConsts.KΩ * (R α).h ^ ((R α).p + 1 / 2)
      ∧ (R α).M true 0 = 1 ∧ (∀ n, 0 < t α n) ∧ (∀ n, 0 < (G α).Ξ n))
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
    fun _ => ⟨0, fun _ => 0, fun _ => h ^ (7 / 2 : ℝ), fun _ => 0⟩, fun _ => 1, hdef, hh,
    fun α => ⟨exJ_base hh hh1 hN hp, exJ_total hh d1.le rfl (fun _ => t0.le) fun _ => d1.le, rfl, rfl,
      by show (0:ℝ) < 1; norm_num, le_rfl, P2, ?_, ?_, ⟨?_, ?_, ?_, ?_, ?_⟩, ?_,
      exSliver_facts.2.2.1, fun _ => t0, fun _ => d1⟩, ?_⟩
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ ((7:ℝ) / 2 - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), h ^ 2 * h ^ (3:ℝ) ≤ 1 * h ^ ((7:ℝ) / 2 - 1 / 2)
    rw [sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN]
    exact le_of_eq (by norm_num)
  · intro n _
    show h ^ 2 * h ^ (7 / 2 : ℝ) ≤ 1 * 0 + 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (h ^ (9 / 2 : ℝ) + 0)
      + 1 * h ^ 2 * h ^ (7 / 2 : ℝ) + 0
    have : 0 ≤ 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (h ^ (9 / 2 : ℝ) + 0) := by positivity
    linarith
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (4:ℝ)
    rw [sum_const_zero]; positivity
  · intro n _
    show h ^ (7 / 2 : ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
    rw [one_mul]
  · show (7 / 2 : ℝ) ≤ 4
    norm_num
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

end CrestFormal.BudgetChain

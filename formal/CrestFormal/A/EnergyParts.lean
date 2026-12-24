import Mathlib.Analysis.InnerProductSpace.Projection.Basic

/-! 研究 #684（台帳 `T.R4EnergyParts`。原文 #685 8029255951 の 1 節、仮定の表 8039155770、照らし C 8039173862）：
1 歩で落ちるエネルギーの内訳。`y_{n+1} = P⁺ R P₀ z`、`z = 2y_m − y_n`。
2 つの直交射影の間に写し `R` を挟んだ形で、`R` には何も仮定しない（縮小も、線形も）。

`Hn`・`H1` ＝点の集まり `Q_n`・`Q_{n+1}` の上の値の空間（重みつきの内積）。原文の「同じ点の内積」は型で書く：
段の質量・`E_n`・`P₀` の Gram・R の旧い側が `Hn`、R の新しい側・`P⁺` の Gram・`E_{n+1}` が `H1`。
点の値の写しは 2 つで、別の物：`j`（段の場）は `Q_n` の点を**半歩運んだ位置**での値、`ι`（射影の場）は**旧い配置**の
`Q_n` の点での値。重みはどちらも `Q_n`。

**含まない物**：段の解の在る事・1 つである事、力と運びの曲線を合わせ切る事（`heq` と `hc` が同じ `K`・`g` を使う事に置いてある）、
`P₀`・`P⁺` を実装が直交射影として解く事、`R` の縮小（線 (c)）、次数。
(M3) は「未判定」で、この形は採った方式ではない。 -/

namespace CrestFormal.A.EnergyParts

open scoped InnerProductSpace
open Submodule

variable {Hn H1 V W C : Type*} [NormedAddCommGroup Hn] [InnerProductSpace ℝ Hn]
  [NormedAddCommGroup H1] [InnerProductSpace ℝ H1] [AddCommGroup V] [Module ℝ V] [AddCommGroup W] [Module ℝ W]
  [NormedAddCommGroup C] [InnerProductSpace ℝ C]

/-- 直交射影の三平方：`‖x‖² = ‖x − Px‖² + ‖Px‖²`。 -/
theorem pythagoras {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] (Z : Submodule ℝ H)
    [Z.HasOrthogonalProjection] (x : H) :
    ‖x‖ ^ 2 = ‖x - Z.starProjection x‖ ^ 2 + ‖Z.starProjection x‖ ^ 2 := by
  have e : x = (x - Z.starProjection x) + Z.starProjection x := by abel
  have o : ⟪x - Z.starProjection x, Z.starProjection x⟫_ℝ = 0 :=
    starProjection_inner_eq_zero _ _ (Z.starProjection_apply_mem x)
  conv_lhs => rw [e]
  rw [norm_add_sq_real, o]; ring

/-- 射影・写し・射影の内訳（段の式なし）。`v` は `P₀z` を表す場（`ι` ＝場の、点の上の値）。`R` は任意の写し。
`‖z‖² − ‖P⁺Rv‖² = ‖z − P₀z‖² + (‖P₀z‖² − ‖Rv‖²) + ‖Rv − P⁺Rv‖²`。 -/
theorem split (ι : V →ₗ[ℝ] Hn) [(LinearMap.range ι).HasOrthogonalProjection] (Z1 : Submodule ℝ H1)
    [Z1.HasOrthogonalProjection] (R : V → H1) (z : Hn) (v : V)
    (hv : ι v = (LinearMap.range ι).starProjection z) :
    ‖z‖ ^ 2 - ‖Z1.starProjection (R v)‖ ^ 2
      = ‖z - ι v‖ ^ 2 + (‖ι v‖ ^ 2 - ‖R v‖ ^ 2) + ‖R v - Z1.starProjection (R v)‖ ^ 2 := by
  have h0 := pythagoras (LinearMap.range ι) z
  have h1 := pythagoras Z1 (R v)
  rw [← hv] at h0
  linarith

/-- 段の式を `y_m` 自身で試すと、`‖2y_m − y_n‖² = ‖y_n‖² − 2τa(y_m, y_m) − 2γ(L₁ − L₀)`。
力 `−γ⟨g, K w⟩` と運び `c₁ = c₀ + τ K y_m` が同じ `K`・同じ割線の勾配 `g` を使う。 -/
theorem stage_norm (j : W →ₗ[ℝ] Hn) (yn : Hn) (ym : W) (a : W →ₗ[ℝ] W →ₗ[ℝ] ℝ) (K : W →ₗ[ℝ] C)
    (g c0 c1 : C) (τ γ L0 L1 : ℝ)
    (heq : ∀ w : W, ⟪j ym - yn, j w⟫_ℝ + (τ / 2) * a ym w = -(τ / 2) * γ * ⟪g, K w⟫_ℝ)
    (hc : c1 - c0 = τ • K ym) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0) :
    ‖(2 : ℝ) • j ym - yn‖ ^ 2 = ‖yn‖ ^ 2 - 2 * τ * a ym ym - 2 * γ * (L1 - L0) := by
  have h := heq ym
  rw [hc, real_inner_smul_right] at hg
  have e : ‖(2 : ℝ) • j ym - yn‖ ^ 2 = ‖yn‖ ^ 2 + 4 * ⟪j ym - yn, j ym⟫_ℝ := by
    rw [← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq]
    simp only [inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_smul_right,
      real_inner_comm yn (j ym)]
    ring
  rw [e]
  linear_combination 4 * h - 2 * γ * hg

section Step

variable (ι : V →ₗ[ℝ] Hn) [(LinearMap.range ι).HasOrthogonalProjection] (Z1 : Submodule ℝ H1)
  [Z1.HasOrthogonalProjection] (R : V → H1) (j : W →ₗ[ℝ] Hn) (yn : Hn) (ym : W) (v : V) (y1 : H1)
  (a : W →ₗ[ℝ] W →ₗ[ℝ] ℝ) (K : W →ₗ[ℝ] C) (g c0 c1 : C) (τ γ L0 L1 D : ℝ)

/-- **内訳**（`T.R4EnergyParts`）：`𝒟 := E_n − τa(y_m, y_m) − E_{n+1}`、`E = ½‖y‖² + γL` と置くと
`2𝒟 = ‖(1−P₀)z‖²_n + (‖P₀z‖²_n − ‖RP₀z‖²_{n+1}) + ‖(1−P⁺)RP₀z‖²_{n+1}`。 -/
theorem energy_parts
    (heq : ∀ w : W, ⟪j ym - yn, j w⟫_ℝ + (τ / 2) * a ym w = -(τ / 2) * γ * ⟪g, K w⟫_ℝ)
    (hc : c1 - c0 = τ • K ym) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0)
    (hv : ι v = (LinearMap.range ι).starProjection ((2 : ℝ) • j ym - yn))
    (hy : y1 = Z1.starProjection (R v))
    (hD : D = (1 / 2 * ‖yn‖ ^ 2 + γ * L0) - τ * a ym ym - (1 / 2 * ‖y1‖ ^ 2 + γ * L1)) :
    2 * D = ‖((2 : ℝ) • j ym - yn) - ι v‖ ^ 2 + (‖ι v‖ ^ 2 - ‖R v‖ ^ 2)
      + ‖R v - Z1.starProjection (R v)‖ ^ 2 := by
  have s := stage_norm j yn ym a K g c0 c1 τ γ L0 L1 heq hc hg
  have p := split ι Z1 R ((2 : ℝ) • j ym - yn) v hv
  rw [hD, hy]
  linarith

/-- 仮定を足さない下からの限り：`𝒟 ≥ ½(‖P₀z‖² − ‖RP₀z‖²)`。負になり得るのは真ん中の項だけ。 -/
theorem dissipation_lower
    (heq : ∀ w : W, ⟪j ym - yn, j w⟫_ℝ + (τ / 2) * a ym w = -(τ / 2) * γ * ⟪g, K w⟫_ℝ)
    (hc : c1 - c0 = τ • K ym) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0)
    (hv : ι v = (LinearMap.range ι).starProjection ((2 : ℝ) • j ym - yn))
    (hy : y1 = Z1.starProjection (R v))
    (hD : D = (1 / 2 * ‖yn‖ ^ 2 + γ * L0) - τ * a ym ym - (1 / 2 * ‖y1‖ ^ 2 + γ * L1)) :
    1 / 2 * (‖ι v‖ ^ 2 - ‖R v‖ ^ 2) ≤ D := by
  have h := energy_parts ι Z1 R j yn ym v y1 a K g c0 c1 τ γ L0 L1 D heq hc hg hv hy hD
  nlinarith [sq_nonneg ‖((2 : ℝ) • j ym - yn) - ι v‖, sq_nonneg ‖R v - Z1.starProjection (R v)‖]

/-- `𝒟 ≥ 0`、つまり `E_{n+1} ≤ E_n − τa(y_m, y_m)`。足す仮定は、この 1 つの場で `R` がノルムを増やさない事
（`‖RP₀z‖_{n+1} ≤ ‖P₀z‖_n`。原文では、線 (c) の下の縮小の定理から来る。ここでは仮定）。 -/
theorem dissipation_nonneg
    (heq : ∀ w : W, ⟪j ym - yn, j w⟫_ℝ + (τ / 2) * a ym w = -(τ / 2) * γ * ⟪g, K w⟫_ℝ)
    (hc : c1 - c0 = τ • K ym) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0)
    (hv : ι v = (LinearMap.range ι).starProjection ((2 : ℝ) • j ym - yn))
    (hy : y1 = Z1.starProjection (R v))
    (hD : D = (1 / 2 * ‖yn‖ ^ 2 + γ * L0) - τ * a ym ym - (1 / 2 * ‖y1‖ ^ 2 + γ * L1))
    (hR : ‖R v‖ ≤ ‖ι v‖) :
    0 ≤ D ∧ 1 / 2 * ‖y1‖ ^ 2 + γ * L1 ≤ (1 / 2 * ‖yn‖ ^ 2 + γ * L0) - τ * a ym ym := by
  have h := dissipation_lower ι Z1 R j yn ym v y1 a K g c0 c1 τ γ L0 L1 D heq hc hg hv hy hD
  have s : ‖R v‖ ^ 2 ≤ ‖ι v‖ ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hR 2
  have d : 0 ≤ D := by linarith
  exact ⟨d, by linarith⟩

end Step

end CrestFormal.A.EnergyParts

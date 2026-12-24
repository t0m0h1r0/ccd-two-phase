import Mathlib

/-! 研究 #685：ノート 187 の 3.2（D1 8017990820 の確定の文）の 1 歩の恒等式。内積の空間と直交射影だけの式。
比べる相手 `cn`・`cm`・`c1` を引いた誤差の 2 乗が、1 歩でどう変わるか。次数は含まない。 -/

namespace CrestFormal.CommonTarget

open scoped InnerProductSpace
open Submodule

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- 1 歩の恒等式。`u = yn − cn`、`em = ym − cm`、`x = 2em − u`、`r = 2cm − cn − c1`、
`G = (1 − P)c1`、`ζ = (1 − P)(x + r) − G`、`P` は終わりの空間 `Z1` への直交射影で、
歩の終わりは `P (2ym − yn)`。相手と `ym`・`yn` は任意。 -/
theorem identity (Z1 : Submodule ℝ E) [Z1.HasOrthogonalProjection] (yn ym cn cm c1 : E) :
    let u := yn - cn
    let em := ym - cm
    let x := (2:ℝ) • em - u
    let r := (2:ℝ) • cm - cn - c1
    let G := c1 - Z1.starProjection c1
    let ζ := (x + r) - Z1.starProjection (x + r) - G
    ‖Z1.starProjection ((2:ℝ) • ym - yn) - c1‖ ^ 2
      = ‖u‖ ^ 2 + 4 * ⟪em - u, em⟫_ℝ + 2 * ⟪x, r⟫_ℝ + ‖r‖ ^ 2 - 2 * ⟪ζ, G⟫_ℝ - ‖ζ‖ ^ 2 := by
  intro u em x r G ζ
  set s : E := x + r with hs
  have ys : (2:ℝ) • ym - yn = s + c1 := by
    simp only [hs, x, r, u, em]; module
  have go : G ∈ Z1ᗮ := sub_starProjection_mem_orthogonal _
  have so : s - Z1.starProjection s ∈ Z1ᗮ := sub_starProjection_mem_orthogonal _
  have lhs : Z1.starProjection ((2:ℝ) • ym - yn) - c1 = Z1.starProjection s - G := by
    rw [ys, map_add]; simp only [G]; abel
  have l2 : ‖Z1.starProjection s - G‖ ^ 2 = ‖Z1.starProjection s‖ ^ 2 + ‖G‖ ^ 2 := by
    rw [norm_sub_sq_real, inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem s) go]; ring
  have py : ‖s‖ ^ 2 = ‖Z1.starProjection s‖ ^ 2 + ‖s - Z1.starProjection s‖ ^ 2 := by
    have e : s = Z1.starProjection s + (s - Z1.starProjection s) := by abel
    conv_lhs => rw [e]
    rw [norm_add_sq_real, inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem s) so]; ring
  have zg : ‖s - Z1.starProjection s‖ ^ 2 = ‖ζ‖ ^ 2 + 2 * ⟪ζ, G⟫_ℝ + ‖G‖ ^ 2 := by
    have e : s - Z1.starProjection s = ζ + G := by simp only [ζ, hs]; abel
    rw [e, norm_add_sq_real]
  have xx : ‖x‖ ^ 2 = ‖u‖ ^ 2 + 4 * ⟪em - u, em⟫_ℝ := by
    simp only [x]
    rw [← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq]
    simp only [inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_smul_right,
      real_inner_comm em u]
    ring
  have ss : ‖s‖ ^ 2 = ‖x‖ ^ 2 + 2 * ⟪x, r⟫_ℝ + ‖r‖ ^ 2 := by rw [hs, norm_add_sq_real]
  rw [lhs, l2]
  linarith

/-- 終わりの射影が落とす量は `ζ + 2G`。 -/
theorem dissipated (Z1 : Submodule ℝ E) [Z1.HasOrthogonalProjection] (yn ym cn cm c1 : E) :
    let x := (2:ℝ) • (ym - cm) - (yn - cn)
    let r := (2:ℝ) • cm - cn - c1
    let G := c1 - Z1.starProjection c1
    let ζ := (x + r) - Z1.starProjection (x + r) - G
    ((2:ℝ) • ym - yn) - Z1.starProjection ((2:ℝ) • ym - yn) = ζ + (2:ℝ) • G := by
  intro x r G ζ
  have ys : (2:ℝ) • ym - yn = (x + r) + c1 := by simp only [x, r]; module
  rw [ys, map_add]
  simp only [ζ, G]
  module

/-- 段の式が `Zm` の試しで成り、`ym`・`cm` が `Zm` に在る時の 2 項め。
`D` は段の式の残りの線形の項（`(τ/2)a(ym,·)` など）。`cm ∈ Zm` はここで使う。 -/
theorem stage_term (Zm : Submodule ℝ E) (D : E →ₗ[ℝ] ℝ) (yn ym cn cm : E)
    (hy : ym ∈ Zm) (hc : cm ∈ Zm) (step : ∀ v ∈ Zm, ⟪ym - yn, v⟫_ℝ + D v = 0) :
    ⟪(ym - cm) - (yn - cn), ym - cm⟫_ℝ = -D (ym - cm) - ⟪cm - cn, ym - cm⟫_ℝ := by
  have h := step (ym - cm) (Zm.sub_mem hy hc)
  have e : (ym - cm) - (yn - cn) = (ym - yn) - (cm - cn) := by abel
  rw [e, inner_sub_left]
  linarith

end CrestFormal.CommonTarget

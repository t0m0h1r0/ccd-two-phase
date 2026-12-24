import Mathlib.Analysis.InnerProductSpace.Projection.Basic

/-! 研究 #684（表 8024447999 の 4。原文 D10 8023871362 の 2・3 節、C 8023931443、ノート 187 の 3.2・5.2 節）：
勾配の分 `g` を抜いた残り `r′` で書いた 1 歩の恒等式。`CommonTarget` の g つきの形。
内積の空間と直交射影だけの式で、`g` の中身・大きさ・次数は含まない。
符号は `r = r′ + g`（main `a0e95938` のノート 187 の 3.2 節と同じ向き。D1 8023871888 の形は `g → −g`）。
歩の終わりは `y_{n+1} = P(2y_m − y_n)`。 -/

namespace CrestFormal.L1.OneStepG

open scoped InnerProductSpace
open Submodule

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- 1 歩の恒等式。`u = yn − cn`、`em = ym − cm`、`x = 2em − u`、`r' = 2cm − cn − c1 − g`、
`G = (1 − P)c1`、`ζ' = (1 − P)(x + r') − G`、P は終わりの空間への直交射影。相手・段の値・g は任意。 -/
theorem identity (Z1 : Submodule ℝ E) [Z1.HasOrthogonalProjection] (yn ym cn cm c1 g : E) :
    let u := yn - cn
    let em := ym - cm
    let x := (2:ℝ) • em - u
    let r' := (2:ℝ) • cm - cn - c1 - g
    let G := c1 - Z1.starProjection c1
    let ζ' := (x + r') - Z1.starProjection (x + r') - G
    ‖Z1.starProjection ((2:ℝ) • ym - yn) - c1‖ ^ 2
      = ‖u‖ ^ 2 + 4 * ⟪em - u, em⟫_ℝ + 2 * ⟪x, r'⟫_ℝ + ‖r'‖ ^ 2 - 2 * ⟪ζ', G⟫_ℝ - ‖ζ'‖ ^ 2
        + 2 * ⟪Z1.starProjection (x + r'), Z1.starProjection g⟫_ℝ + ‖Z1.starProjection g‖ ^ 2 := by
  intro u em x r' G ζ'
  set s : E := x + r' with hs
  have ys : (2:ℝ) • ym - yn = s + g + c1 := by
    simp only [hs, x, r', u, em]; module
  have go : G ∈ Z1ᗮ := sub_starProjection_mem_orthogonal _
  have so : s - Z1.starProjection s ∈ Z1ᗮ := sub_starProjection_mem_orthogonal _
  have lhs : Z1.starProjection ((2:ℝ) • ym - yn) - c1 = (Z1.starProjection s + Z1.starProjection g) - G := by
    rw [ys, map_add, map_add]; simp only [G]; abel
  have l2 : ‖(Z1.starProjection s + Z1.starProjection g) - G‖ ^ 2
      = ‖Z1.starProjection s‖ ^ 2 + 2 * ⟪Z1.starProjection s, Z1.starProjection g⟫_ℝ
        + ‖Z1.starProjection g‖ ^ 2 + ‖G‖ ^ 2 := by
    rw [norm_sub_sq_real, inner_right_of_mem_orthogonal
      (Z1.add_mem (Z1.starProjection_apply_mem s) (Z1.starProjection_apply_mem g)) go, norm_add_sq_real]
    ring
  have py : ‖s‖ ^ 2 = ‖Z1.starProjection s‖ ^ 2 + ‖s - Z1.starProjection s‖ ^ 2 := by
    have e : s = Z1.starProjection s + (s - Z1.starProjection s) := by abel
    conv_lhs => rw [e]
    rw [norm_add_sq_real, inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem s) so]; ring
  have zg : ‖s - Z1.starProjection s‖ ^ 2 = ‖ζ'‖ ^ 2 + 2 * ⟪ζ', G⟫_ℝ + ‖G‖ ^ 2 := by
    have e : s - Z1.starProjection s = ζ' + G := by simp only [ζ', hs]; abel
    rw [e, norm_add_sq_real]
  have xx : ‖x‖ ^ 2 = ‖u‖ ^ 2 + 4 * ⟪em - u, em⟫_ℝ := by
    simp only [x]
    rw [← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq]
    simp only [inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_smul_right,
      real_inner_comm em u]
    ring
  have ss : ‖s‖ ^ 2 = ‖x‖ ^ 2 + 2 * ⟪x, r'⟫_ℝ + ‖r'‖ ^ 2 := by rw [hs, norm_add_sq_real]
  rw [lhs, l2]
  linarith

/-- 終わりの射影が落とす量は `ζ' + 2G + (1 − P)g`。 -/
theorem dissipated (Z1 : Submodule ℝ E) [Z1.HasOrthogonalProjection] (yn ym cn cm c1 g : E) :
    let x := (2:ℝ) • (ym - cm) - (yn - cn)
    let r' := (2:ℝ) • cm - cn - c1 - g
    let G := c1 - Z1.starProjection c1
    let ζ' := (x + r') - Z1.starProjection (x + r') - G
    ((2:ℝ) • ym - yn) - Z1.starProjection ((2:ℝ) • ym - yn)
      = ζ' + (2:ℝ) • G + (g - Z1.starProjection g) := by
  intro x r' G ζ'
  have ys : (2:ℝ) • ym - yn = (x + r') + g + c1 := by simp only [x, r']; module
  rw [ys, map_add, map_add]
  simp only [ζ', G]
  module

/-- 続く 2 つの誤差の和（5 節の補題の段 2 の式）。`d` は終わりの相手の取り替え。
`u₁ + u = 2em + r' − ζ' − 2G + Pg + d`。 -/
theorem sum_errors (Z1 : Submodule ℝ E) [Z1.HasOrthogonalProjection] (yn ym cn cm c1 g d : E) :
    let u := yn - cn
    let em := ym - cm
    let x := (2:ℝ) • em - u
    let r' := (2:ℝ) • cm - cn - c1 - g
    let G := c1 - Z1.starProjection c1
    let ζ' := (x + r') - Z1.starProjection (x + r') - G
    (Z1.starProjection ((2:ℝ) • ym - yn) - c1 + d) + u
      = (2:ℝ) • em + r' - ζ' - (2:ℝ) • G + Z1.starProjection g + d := by
  intro u em x r' G ζ'
  have ys : (2:ℝ) • ym - yn = (x + r') + g + c1 := by simp only [x, r', u, em]; module
  rw [ys, map_add, map_add]
  simp only [ζ', G, x]
  module

/-- 3 節の畳み込み：前の歩の誤差が `u = e − Gn` の時、G との対は差の 2 乗に畳める。
`s = 2em − u + r'`、`G1 = (1 − P)c1`、`ζ' = (1 − P)s − G1`。`e`・`Gn` は任意（`e = P_n u_n` は使わない）。 -/
theorem telescope (Z1 : Submodule ℝ E) [Z1.HasOrthogonalProjection] (e Gn em r' c1 : E) :
    let s := (2:ℝ) • em - (e - Gn) + r'
    let G1 := c1 - Z1.starProjection c1
    let ζ' := s - Z1.starProjection s - G1;
    -2 * ⟪ζ', G1⟫_ℝ = -2 * ⟪(2:ℝ) • em - e + r', G1⟫_ℝ + ‖G1‖ ^ 2 - ‖Gn‖ ^ 2 + ‖G1 - Gn‖ ^ 2 := by
  intro s G1 ζ'
  have go : G1 ∈ Z1ᗮ := sub_starProjection_mem_orthogonal _
  have h1 : ⟪Z1.starProjection s, G1⟫_ℝ = 0 := inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem s) go
  have h2 : ⟪ζ', G1⟫_ℝ = ⟪(2:ℝ) • em - e + r', G1⟫_ℝ + ⟪Gn, G1⟫_ℝ - ‖G1‖ ^ 2 := by
    have : ζ' = ((2:ℝ) • em - e + r') + Gn - Z1.starProjection s - G1 := by simp only [ζ', s]; abel
    rw [this, inner_sub_left, inner_sub_left, inner_add_left, h1, real_inner_self_eq_norm_sq]
    ring
  rw [h2, norm_sub_sq_real G1 Gn, real_inner_comm Gn G1]
  ring

/-- (E2) を使わない読み：`−2⟨ζ', G⟩ − ‖ζ'‖² ≤ ‖G‖²`。 -/
theorem pair_le (z G : E) : -2 * ⟪z, G⟫_ℝ - ‖z‖ ^ 2 ≤ ‖G‖ ^ 2 := by
  have h := sq_nonneg ‖z + G‖
  rw [norm_add_sq_real] at h
  linarith

end CrestFormal.L1.OneStepG

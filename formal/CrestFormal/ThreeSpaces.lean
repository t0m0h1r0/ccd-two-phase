import Mathlib

/-! 研究 #685：段の空間 `Zm` と終わりの空間 `Z1` が前の空間と違う 1 歩の恒等式（C 8000131800 の §1、B 8000102686 の 1 節）と、
任意の空間では 2 乗の和だけでは閉じない反例（同 §2：2 本の直線の鏡映の合成は回転）。 -/

namespace CrestFormal.ThreeSpaces

open scoped InnerProductSpace
open Submodule

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- 3 つの空間の恒等式。`D` は段の式の残りの項（`(τ/2)a(y_m,·) − (τ/2)⟨f,·⟩`）。
`e = y − P₀w`、`G = (1 − P)w`、`z = 2y_m − y − w`。 -/
theorem identity (Z0 Zm Z1 : Submodule ℝ E) [Z0.HasOrthogonalProjection]
    [Zm.HasOrthogonalProjection] [Z1.HasOrthogonalProjection]
    (D : E →ₗ[ℝ] ℝ) (w y ym : E) (hy : y ∈ Z0) (hm : ym ∈ Zm)
    (step : ∀ v ∈ Zm, ⟪ym - y, v⟫_ℝ + D v = 0) :
    ‖Z1.starProjection ((2:ℝ) • ym - y - w)‖ ^ 2
      = ‖(y - Z0.starProjection w)
            + ((2:ℝ) • (w - Zm.starProjection w) - (w - Z0.starProjection w))‖ ^ 2
        - 4 * D (ym - Zm.starProjection w)
        - ‖((2:ℝ) • ym - y - w) - Z1.starProjection ((2:ℝ) • ym - y - w)‖ ^ 2 := by
  set z : E := (2:ℝ) • ym - y - w with hz
  set em : E := ym - Zm.starProjection w with hem
  set u : E := (y - Z0.starProjection w) - (w - Z0.starProjection w) with hu
  have hu' : u = y - w := by rw [hu]; abel
  set pu : E := Zm.starProjection u with hpu
  set Gm : E := w - Zm.starProjection w with hGm
  have emZ : em ∈ Zm := Zm.sub_mem hm (Zm.starProjection_apply_mem w)
  have puZ : pu ∈ Zm := Zm.starProjection_apply_mem u
  have uo : u - pu ∈ Zmᗮ := sub_starProjection_mem_orthogonal _
  have Go : Gm ∈ Zmᗮ := sub_starProjection_mem_orthogonal _
  -- 段の式：`⟪em − pu, v⟫ + D v = 0`
  have s : ∀ v ∈ Zm, ⟪em - pu, v⟫_ℝ + D v = 0 := by
    intro v hv
    have h1 := step v hv
    have h2 : ⟪ym - y, v⟫_ℝ = ⟪em - pu, v⟫_ℝ := by
      have e1 : ym - y = (em - pu) - (u - pu) - Gm := by rw [hem, hu', hGm]; abel
      rw [e1, inner_sub_left, inner_sub_left, inner_left_of_mem_orthogonal hv uo,
        inner_left_of_mem_orthogonal hv Go]
      ring
    rwa [h2] at h1
  have se := s em emZ
  -- `z` を `Zm` の分と直交の分に分ける
  set a : E := (2:ℝ) • em - pu with ha
  set b : E := (u - pu) + (2:ℝ) • Gm with hb
  have aZ : a ∈ Zm := Zm.sub_mem (Zm.smul_mem _ emZ) puZ
  have bo : b ∈ Zmᗮ := Zmᗮ.add_mem uo (Zmᗮ.smul_mem _ Go)
  have zab : z = a - b := by
    rw [hz, ha, hb, hem, hu', hGm]
    module
  have zz : ‖z‖ ^ 2 = ‖a‖ ^ 2 + ‖b‖ ^ 2 := by
    rw [zab, norm_sub_sq_real, inner_right_of_mem_orthogonal aZ bo]; ring
  have aa : ‖a‖ ^ 2 = ‖pu‖ ^ 2 - 4 * D em := by
    have : ‖a‖ ^ 2 = ‖pu‖ ^ 2 + 4 * ⟪em - pu, em⟫_ℝ := by
      rw [ha, ← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq]
      simp only [inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_smul_right,
        real_inner_comm em pu]
      ring
    rw [this]; linarith
  have tot : ‖pu‖ ^ 2 + ‖b‖ ^ 2 = ‖u + (2:ℝ) • Gm‖ ^ 2 := by
    have e2 : u + (2:ℝ) • Gm = pu + b := by rw [hb]; abel
    rw [e2, norm_add_sq_real pu b, inner_right_of_mem_orthogonal puZ bo]; ring
  have lhs : (y - Z0.starProjection w) + ((2:ℝ) • Gm - (w - Z0.starProjection w))
      = u + (2:ℝ) • Gm := by rw [hu]; abel
  have py : ‖z‖ ^ 2 = ‖Z1.starProjection z‖ ^ 2 + ‖z - Z1.starProjection z‖ ^ 2 := by
    have o : z - Z1.starProjection z ∈ Z1ᗮ := sub_starProjection_mem_orthogonal _
    have e3 : z = Z1.starProjection z + (z - Z1.starProjection z) := by abel
    conv_lhs => rw [e3]
    rw [norm_add_sq_real, inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem z) o]; ring
  rw [lhs]
  linarith [py, zz, aa, tot]

/-- 反例の回転：角 `−δ` と `δ` の直線への鏡映を続けると、角 `4δ` の回転。 -/
theorem two_reflections (δ : ℝ) (y : ℂ) :
    Complex.exp (2 * δ * Complex.I)
        * (starRingEnd ℂ) (Complex.exp (2 * (-δ) * Complex.I) * (starRingEnd ℂ) y)
      = Complex.exp (4 * δ * Complex.I) * y := by
  rw [map_mul, Complex.conj_conj, ← Complex.exp_conj, ← mul_assoc, ← Complex.exp_add]
  congr 2
  simp only [map_mul, map_neg, Complex.conj_I, Complex.conj_ofReal, map_ofNat]
  ring

/-- `N` 組の後の `w = 1` からの隔たりは `2|sin(2Nδ)|`。 -/
theorem drift (δ : ℝ) (N : ℕ) :
    ‖Complex.exp (4 * δ * Complex.I) ^ N - 1‖ = 2 * |Real.sin (2 * N * δ)| := by
  rw [← Complex.exp_nat_mul]
  have e : (N:ℂ) * (4 * δ * Complex.I) = Complex.I * ((4 * N * δ : ℝ) : ℂ) := by push_cast; ring
  rw [e, Complex.norm_exp_I_mul_ofReal_sub_one]
  rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 2)]
  congr 3; ring

end CrestFormal.ThreeSpaces

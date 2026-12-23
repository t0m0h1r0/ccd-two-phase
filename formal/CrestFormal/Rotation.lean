import Mathlib

/-! 研究 #685：定理 R（B 7996760654、C 7996781026。成立の条件の回転の形）と、④ の積の式（D 7997001795 の 1、C 7997076548）。 -/

namespace CrestFormal.Rotation

open scoped InnerProductSpace
open Submodule

variable {V W : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup W] [InnerProductSpace ℝ W]

/-- `c² + s² = 1` の回転は、2 つの成分の 2 乗の和を保つ。 -/
theorem rotate_sq (c s : ℝ) (h : c ^ 2 + s ^ 2 = 1) (x y : W) :
    ‖s • x - c • y‖ ^ 2 + ‖c • x + s • y‖ ^ 2 = ‖x‖ ^ 2 + ‖y‖ ^ 2 := by
  simp only [norm_sub_sq_real, norm_add_sq_real, inner_smul_left, inner_smul_right, norm_smul,
    Real.norm_eq_abs, mul_pow, sq_abs, RCLike.conj_to_real]
  linear_combination (‖x‖ ^ 2 + ‖y‖ ^ 2) * h

/-- 定理 R（基底が同じ）：2 相の写し `A`・`B` が `ε` 以下なら、回転で渡す形も `ε` 以下。 -/
theorem same_basis (c s ε : ℝ) (h : c ^ 2 + s ^ 2 = 1) (A B : V → V)
    (hA : ∀ x, ‖A x‖ ≤ ε * ‖x‖) (hB : ∀ x, ‖B x‖ ≤ ε * ‖x‖) (j m : V) :
    ‖s • A (c • m + s • j) - c • B (s • m - c • j)‖ ^ 2
      + ‖c • A (c • m + s • j) + s • B (s • m - c • j)‖ ^ 2 ≤ ε ^ 2 * (‖j‖ ^ 2 + ‖m‖ ^ 2) := by
  rw [rotate_sq c s h]
  have key : ∀ (F : V → V), (∀ x, ‖F x‖ ≤ ε * ‖x‖) → ∀ x, ‖F x‖ ^ 2 ≤ ε ^ 2 * ‖x‖ ^ 2 :=
    fun F hF x => by rw [← mul_pow]; exact pow_le_pow_left₀ (norm_nonneg _) (hF x) 2
  have e : ‖c • m + s • j‖ ^ 2 + ‖s • m - c • j‖ ^ 2 = ‖j‖ ^ 2 + ‖m‖ ^ 2 := by
    rw [add_comm (‖j‖ ^ 2), ← rotate_sq (W := V) c s h m j, add_comm]
  calc _ ≤ ε ^ 2 * ‖c • m + s • j‖ ^ 2 + ε ^ 2 * ‖s • m - c • j‖ ^ 2 :=
        add_le_add (key A hA _) (key B hB _)
    _ = ε ^ 2 * (‖j‖ ^ 2 + ‖m‖ ^ 2) := by rw [← mul_add, e]

/-- 定理 R（基底が違う）：線形の `A`・`B` が基底ごとに `ε` 以下なら、交差は `√(1 + 2cs)` に収まる。 -/
theorem two_bases (c s ε : ℝ) (hc : 0 ≤ c) (hs : 0 ≤ s) (h : c ^ 2 + s ^ 2 = 1) (hε : 0 ≤ ε)
    (A B : V →ₗ[ℝ] W) (j m : V) (hAj : ‖A j‖ ≤ ε * ‖j‖) (hAm : ‖A m‖ ≤ ε * ‖m‖)
    (hBj : ‖B j‖ ≤ ε * ‖j‖) (hBm : ‖B m‖ ≤ ε * ‖m‖) :
    ‖A (c • m + s • j)‖ ^ 2 + ‖B (s • m - c • j)‖ ^ 2
      ≤ ε ^ 2 * (1 + 2 * (c * s)) * (‖j‖ ^ 2 + ‖m‖ ^ 2) := by
  have sq : ∀ {x : W} {n : ℝ}, ‖x‖ ≤ ε * n → ‖x‖ ^ 2 ≤ ε ^ 2 * n ^ 2 := fun hx => by
    rw [← mul_pow]; exact pow_le_pow_left₀ (norm_nonneg _) hx 2
  have cr : ∀ {x y : W}, ‖x‖ ≤ ε * ‖j‖ → ‖y‖ ≤ ε * ‖m‖ → |⟪y, x⟫_ℝ| ≤ ε ^ 2 * (‖j‖ * ‖m‖) := by
    intro x y hx hy
    refine (abs_real_inner_le_norm _ _).trans ?_
    calc ‖y‖ * ‖x‖ ≤ (ε * ‖m‖) * (ε * ‖j‖) :=
          mul_le_mul hy hx (norm_nonneg _) (mul_nonneg hε (norm_nonneg _))
      _ = ε ^ 2 * (‖j‖ * ‖m‖) := by ring
  have a := (abs_le.1 (cr hAj hAm)).2
  have b := (abs_le.1 (cr hBj hBm)).1
  have cs : 0 ≤ c * s := mul_nonneg hc hs
  have am : 2 * (‖j‖ * ‖m‖) ≤ ‖j‖ ^ 2 + ‖m‖ ^ 2 := by nlinarith [sq_nonneg (‖j‖ - ‖m‖)]
  simp only [map_add, map_sub, map_smul, norm_add_sq_real, norm_sub_sq_real, inner_smul_left,
    inner_smul_right, norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, RCLike.conj_to_real]
  have k1 := mul_le_mul_of_nonneg_left (sq hAj) (sq_nonneg s)
  have k2 := mul_le_mul_of_nonneg_left (sq hAm) (sq_nonneg c)
  have k3 := mul_le_mul_of_nonneg_left (sq hBj) (sq_nonneg c)
  have k4 := mul_le_mul_of_nonneg_left (sq hBm) (sq_nonneg s)
  have k5 := mul_le_mul_of_nonneg_left a cs
  have k6 := mul_le_mul_of_nonneg_left b cs
  have k7 := mul_le_mul_of_nonneg_left am (mul_nonneg cs (sq_nonneg ε))
  have tot : ε ^ 2 * (‖j‖ ^ 2 + ‖m‖ ^ 2) = (c ^ 2 + s ^ 2) * (ε ^ 2 * (‖j‖ ^ 2 + ‖m‖ ^ 2)) := by
    rw [h, one_mul]
  nlinarith [k1, k2, k3, k4, k5, k6, k7, tot]

variable (K : Submodule ℝ W) [K.HasOrthogonalProjection]

/-- ④ の積の式：残り `d = r·y + g`（`y ∈ K`）が `K` の試しで `⟪d, v⟫ + J v = 0` なら、
重み `χ` の収支の残りは、印と入力の「空間との食い違い」の積と、荷重の分。 -/
theorem defect_product (J : W →ₗ[ℝ] ℝ) (r : ℝ) (y g d χ : W) (hy : y ∈ K) (hd : d = r • y + g)
    (kkt : ∀ v ∈ K, ⟪d, v⟫_ℝ + J v = 0) :
    ⟪χ, d⟫_ℝ + J χ = ⟪χ - K.starProjection χ, g - K.starProjection g⟫_ℝ
      + J (χ - K.starProjection χ) := by
  have o : χ - K.starProjection χ ∈ Kᗮ := sub_starProjection_mem_orthogonal _
  have z : ∀ v ∈ K, ⟪χ - K.starProjection χ, v⟫_ℝ = 0 := fun v hv => inner_left_of_mem_orthogonal hv o
  have h1 : ⟪χ - K.starProjection χ, d⟫_ℝ = ⟪χ - K.starProjection χ, g - K.starProjection g⟫_ℝ := by
    rw [hd, inner_add_right, inner_smul_right, z y hy, inner_sub_right,
      z _ (K.starProjection_apply_mem g)]
    ring
  have h2 := kkt _ (K.starProjection_apply_mem χ)
  rw [real_inner_comm] at h2
  rw [← h1, inner_sub_left, map_sub]
  linear_combination h2

end CrestFormal.Rotation

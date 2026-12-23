import Mathlib

/-! 研究 #685（C 7989401842・B 7992501518）：重なりの数えの Schur の試し。`e = Σ φ_i ⟪h_i, λ⟫`、
`m_i = ‖φ_i‖‖h_i‖`、重ならない組の内積は 0。 -/

namespace CrestFormal.OverlapSchur

open scoped InnerProductSpace
open Finset

variable {ι H K : Type*} [Fintype ι] [NormedAddCommGroup H] [InnerProductSpace ℝ H]
  [NormedAddCommGroup K] [InnerProductSpace ℝ K]

/-- 重みつきの Schur：`|⟪f i, f j⟫|` が「重なる組」だけで、`u i u j g i j` の形に抑えられる時。 -/
theorem norm_sq_sum_le (f : ι → H) (u : ι → ℝ) (g : ι → ι → ℝ) (A : ℝ)
    (gsym : ∀ i j, g i j = g j i) (g0 : ∀ i j, 0 ≤ g i j) (row : ∀ i, ∑ j, g i j ≤ A)
    (dom : ∀ i j, ⟪f i, f j⟫_ℝ ≤ u i * u j * g i j) :
    ‖∑ i, f i‖ ^ 2 ≤ A * ∑ i, u i ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, sum_inner]
  simp_rw [inner_sum]
  have h : ∀ i j, ⟪f i, f j⟫_ℝ ≤ (u i ^ 2 * g i j + u j ^ 2 * g i j) / 2 := by
    intro i j
    refine (dom i j).trans ?_
    nlinarith [mul_nonneg (sq_nonneg (u i - u j)) (g0 i j)]
  have s1 : ∑ i, ∑ j, u i ^ 2 * g i j ≤ A * ∑ i, u i ^ 2 := by
    rw [mul_sum]
    refine sum_le_sum fun i _ => ?_
    rw [← mul_sum, mul_comm A]
    exact mul_le_mul_of_nonneg_left (row i) (sq_nonneg _)
  have s2 : ∑ i, ∑ j, u j ^ 2 * g i j = ∑ i, ∑ j, u i ^ 2 * g i j := by
    rw [sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by rw [gsym]
  calc ∑ i, ∑ j, ⟪f i, f j⟫_ℝ ≤ ∑ i, ∑ j, (u i ^ 2 * g i j + u j ^ 2 * g i j) / 2 :=
        sum_le_sum fun i _ => sum_le_sum fun j _ => h i j
    _ = (∑ i, ∑ j, u i ^ 2 * g i j + ∑ i, ∑ j, u j ^ 2 * g i j) / 2 := by
        simp only [add_div, sum_add_distrib, sum_div]
    _ ≤ A * ∑ i, u i ^ 2 := by rw [s2]; linarith

/-- 節点ごとの試し：`‖Σ ⟪h_i, λ⟫ φ_i‖² ≤ A B ‖λ‖²`。`g`・`k` は重なる組だけで `√(m_i m_j)`（ほかは 0）。
`φ_i`・`h_i` は 0 でないとする（0 の項は前もって落とす）。 -/
theorem node_schur (φ : ι → H) (h : ι → K) (g k : ι → ι → ℝ) {A B : ℝ} (hφ : ∀ i, φ i ≠ 0)
    (hh : ∀ i, h i ≠ 0) (B0 : 0 ≤ B) (A0 : 0 ≤ A)
    (gsym : ∀ i j, g i j = g j i) (ksym : ∀ i j, k i j = k j i)
    (g0 : ∀ i j, 0 ≤ g i j) (k0 : ∀ i j, 0 ≤ k i j)
    (grow : ∀ i, ∑ j, g i j ≤ A) (krow : ∀ i, ∑ j, k i j ≤ B)
    (gdom : ∀ i j, (g i j = 0 → ⟪φ i, φ j⟫_ℝ = 0) ∧ (g i j ≠ 0 → g i j = Real.sqrt ((‖φ i‖ * ‖h i‖) * (‖φ j‖ * ‖h j‖))))
    (kdom : ∀ i j, (k i j = 0 → ⟪h i, h j⟫_ℝ = 0) ∧
      (k i j ≠ 0 → k i j = Real.sqrt ((‖φ i‖ * ‖h i‖) * (‖φ j‖ * ‖h j‖))))
    (l : K) : ‖∑ i, ⟪h i, l⟫_ℝ • φ i‖ ^ 2 ≤ A * B * ‖l‖ ^ 2 := by
  set c : ι → ℝ := fun i => ⟪h i, l⟫_ℝ with hc
  have a0 : ∀ i, 0 < ‖φ i‖ := fun i => norm_pos_iff.mpr (hφ i)
  have t0 : ∀ i, 0 < ‖h i‖ := fun i => norm_pos_iff.mpr (hh i)
  set d : ι → ℝ := fun i => ‖φ i‖ / ‖h i‖ with hd
  have d0 : ∀ i, 0 < d i := fun i => div_pos (a0 i) (t0 i)
  -- `√(d i) * ‖h i‖ = √(m i)`、`‖φ i‖ / √(d i) = √(m i)`
  have s1 : ∀ i, Real.sqrt (d i) * ‖h i‖ = Real.sqrt (‖φ i‖ * ‖h i‖) := by
    intro i
    have e : ‖φ i‖ * ‖h i‖ = d i * ‖h i‖ ^ 2 := by
      simp only [hd]; field_simp [(t0 i).ne']
    rw [e, Real.sqrt_mul (d0 i).le, Real.sqrt_sq (norm_nonneg _)]
  have s2 : ∀ i, ‖φ i‖ = Real.sqrt (d i) * Real.sqrt (‖φ i‖ * ‖h i‖) := by
    intro i
    rw [← s1, ← mul_assoc, Real.mul_self_sqrt (d0 i).le]
    simp only [hd]; field_simp [(t0 i).ne']
  have m0 : ∀ i, 0 ≤ ‖φ i‖ * ‖h i‖ := fun i => mul_nonneg (norm_nonneg _) (norm_nonneg _)
  set X : ℝ := ∑ i, d i * c i ^ 2 with hX
  have X0 : 0 ≤ X := sum_nonneg fun i _ => mul_nonneg (d0 i).le (sq_nonneg _)
  have sq : ∀ i, (Real.sqrt (d i) * |c i|) ^ 2 = d i * c i ^ 2 := by
    intro i; rw [mul_pow, Real.sq_sqrt (d0 i).le, sq_abs]
  -- 1 段目：`φ` の側
  have one : ‖∑ i, c i • φ i‖ ^ 2 ≤ A * X := by
    have := norm_sq_sum_le (fun i => c i • φ i) (fun i => Real.sqrt (d i) * |c i|) g A gsym g0 grow ?_
    · rwa [sum_congr rfl fun i _ => sq i] at this
    intro i j
    rw [real_inner_smul_left, real_inner_smul_right]
    by_cases hg : g i j = 0
    · rw [(gdom i j).1 hg, hg]; simp
    · have cs : |⟪φ i, φ j⟫_ℝ| ≤ ‖φ i‖ * ‖φ j‖ := abs_real_inner_le_norm _ _
      have eq : ‖φ i‖ * ‖φ j‖ = Real.sqrt (d i) * Real.sqrt (d j) * g i j := by
        rw [(gdom i j).2 hg, Real.sqrt_mul (m0 i)]
        conv_lhs => rw [s2 i, s2 j]
        ring
      calc c i * (c j * ⟪φ i, φ j⟫_ℝ) ≤ |c i * (c j * ⟪φ i, φ j⟫_ℝ)| := le_abs_self _
        _ = |c i| * |c j| * |⟪φ i, φ j⟫_ℝ| := by rw [abs_mul, abs_mul]; ring
        _ ≤ |c i| * |c j| * (‖φ i‖ * ‖φ j‖) := by gcongr
        _ = Real.sqrt (d i) * |c i| * (Real.sqrt (d j) * |c j|) * g i j := by rw [eq]; ring
  -- 2 段目：`h` の側
  have two : ‖∑ i, (d i * c i) • h i‖ ^ 2 ≤ B * X := by
    have := norm_sq_sum_le (fun i => (d i * c i) • h i) (fun i => Real.sqrt (d i) * |c i|) k B ksym k0 krow ?_
    · rwa [sum_congr rfl fun i _ => sq i] at this
    intro i j
    rw [real_inner_smul_left, real_inner_smul_right]
    by_cases hk : k i j = 0
    · rw [(kdom i j).1 hk, hk]; simp
    · have cs : |⟪h i, h j⟫_ℝ| ≤ ‖h i‖ * ‖h j‖ := abs_real_inner_le_norm _ _
      have eq : d i * ‖h i‖ * (d j * ‖h j‖) = Real.sqrt (d i) * Real.sqrt (d j) * k i j := by
        rw [(kdom i j).2 hk, Real.sqrt_mul (m0 i), ← s1 i, ← s1 j]
        have a := Real.mul_self_sqrt (d0 i).le
        have b := Real.mul_self_sqrt (d0 j).le
        linear_combination (-(‖h i‖ * ‖h j‖) * (Real.sqrt (d j) * Real.sqrt (d j))) * a
          - (‖h i‖ * ‖h j‖ * d i) * b
      calc d i * c i * (d j * c j * ⟪h i, h j⟫_ℝ)
          ≤ |d i * c i * (d j * c j * ⟪h i, h j⟫_ℝ)| := le_abs_self _
        _ = d i * |c i| * (d j * |c j| * |⟪h i, h j⟫_ℝ|) := by
            simp only [abs_mul, abs_of_pos (d0 i), abs_of_pos (d0 j)]
        _ ≤ d i * |c i| * (d j * |c j| * (‖h i‖ * ‖h j‖)) := by
            have := (d0 i).le; have := (d0 j).le; gcongr
        _ = |c i| * |c j| * (d i * ‖h i‖ * (d j * ‖h j‖)) := by ring
        _ = Real.sqrt (d i) * |c i| * (Real.sqrt (d j) * |c j|) * k i j := by rw [eq]; ring
  have xl : X ≤ B * ‖l‖ ^ 2 := by
    have e : X = ⟪∑ i, (d i * c i) • h i, l⟫_ℝ := by
      rw [sum_inner, hX]
      exact sum_congr rfl fun i _ => by rw [real_inner_smul_left, hc]; ring
    have le : X ≤ ‖∑ i, (d i * c i) • h i‖ * ‖l‖ := e ▸ real_inner_le_norm _ _
    have sqX : X ^ 2 ≤ (B * X) * ‖l‖ ^ 2 := by
      calc X ^ 2 ≤ (‖∑ i, (d i * c i) • h i‖ * ‖l‖) ^ 2 := by gcongr
        _ = ‖∑ i, (d i * c i) • h i‖ ^ 2 * ‖l‖ ^ 2 := by ring
        _ ≤ (B * X) * ‖l‖ ^ 2 := by gcongr
    rcases eq_or_lt_of_le X0 with z | p
    · rw [← z]; positivity
    · have : X * X ≤ (B * ‖l‖ ^ 2) * X := by nlinarith
      exact le_of_mul_le_mul_right this p
  calc ‖∑ i, c i • φ i‖ ^ 2 ≤ A * X := one
    _ ≤ A * (B * ‖l‖ ^ 2) := mul_le_mul_of_nonneg_left xl A0
    _ = A * B * ‖l‖ ^ 2 := by ring

end CrestFormal.OverlapSchur

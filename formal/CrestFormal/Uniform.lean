import CrestFormal.Chain
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-! 定理 7（研究 #684）：一様流の保存 `A c = −ΔM c` と、エネルギー保存の条件 `A + Aᵀ + ΔM = 0` の両立。
`dM` は質量の行列の差 `ΔM`（対称）。 -/

namespace CrestFormal.Uniform

open Matrix CrestFormal.Chain

variable {n k : Type*} [Fintype n] [Fintype k]

/-- 必要条件：両立する `A` が在れば、`Aᵀ c = 0` かつ `cᵀ ΔM c = 0`。 -/
theorem conserving_necessary (A dM : Matrix n n ℝ) (c : n → ℝ)
    (hu : A *ᵥ c = -(dM *ᵥ c)) (hN : A + Aᵀ + dM = 0) :
    Aᵀ *ᵥ c = 0 ∧ c ⬝ᵥ dM *ᵥ c = 0 := by
  have h : A *ᵥ c + Aᵀ *ᵥ c + dM *ᵥ c = 0 := by
    rw [← add_mulVec, ← add_mulVec, hN, zero_mulVec]
  have hT : Aᵀ *ᵥ c = 0 := by
    rw [hu, neg_add_eq_sub, sub_add_cancel] at h
    exact h
  have h2 : c ⬝ᵥ A *ᵥ c = 0 := by
    rw [← quad_transpose, hT, dotProduct_zero]
  rw [hu, dotProduct_neg, neg_eq_zero] at h2
  exact ⟨hT, h2⟩

/-- 反対称な `K` で `K c = u` と置けるのは、`c ≠ 0` で `uᵀ c = 0` の時。 -/
theorem exists_skew_map (c u : n → ℝ) (hc : c ≠ 0) (hu : u ⬝ᵥ c = 0) :
    ∃ K : Matrix n n ℝ, Kᵀ = -K ∧ K *ᵥ c = u := by
  have hcc : c ⬝ᵥ c ≠ 0 := fun h => hc (dotProduct_self_eq_zero.mp h)
  refine ⟨(c ⬝ᵥ c)⁻¹ • (vecMulVec u c - vecMulVec c u), ?_, ?_⟩
  · rw [transpose_smul, transpose_sub, transpose_vecMulVec, transpose_vecMulVec, ← smul_neg, neg_sub]
  · rw [smul_mulVec, sub_mulVec, vecMulVec_mulVec, vecMulVec_mulVec, hu]
    simp [smul_smul, hcc]

/-- 十分条件（非増加の版）：与えた対称な `N` について `cᵀ N c = −cᵀ ΔM c` なら、
`A + Aᵀ + ΔM = N` と一様流の保存を満たす `A` が作れる（`Aᵀ c = N c`）。 -/
theorem exists_operator (dM N : Matrix n n ℝ) (c : n → ℝ) (hc : c ≠ 0) (hM : dMᵀ = dM) (hN : Nᵀ = N)
    (h : c ⬝ᵥ N *ᵥ c = -(c ⬝ᵥ dM *ᵥ c)) :
    ∃ A : Matrix n n ℝ, A *ᵥ c = -(dM *ᵥ c) ∧ A + Aᵀ + dM = N := by
  set u : n → ℝ := -((1 / 2 : ℝ) • (dM *ᵥ c)) - (1 / 2 : ℝ) • (N *ᵥ c) with hu
  have huc : u ⬝ᵥ c = 0 := by
    rw [hu, sub_dotProduct, neg_dotProduct, smul_dotProduct, smul_dotProduct,
      dotProduct_comm (dM *ᵥ c), dotProduct_comm (N *ᵥ c), h]
    simp
  obtain ⟨K, hK, hKc⟩ := exists_skew_map c u hc huc
  refine ⟨(1 / 2 : ℝ) • (N - dM) + K, ?_, ?_⟩
  · rw [add_mulVec, smul_mulVec, sub_mulVec, hKc, hu]
    ext; simp [Matrix.add_apply, Matrix.sub_apply, Matrix.transpose_apply]; ring
  · rw [transpose_add, transpose_smul, transpose_sub, hM, hN, hK]
    ext; simp [Matrix.add_apply, Matrix.sub_apply, Matrix.transpose_apply]; ring

/-- 定理 7（保存の版、必要十分）：`ΔM` が対称なら、両立する `A` が在る ⇔ `cᵀ ΔM c = 0`。 -/
theorem conserving_compatible_iff (dM : Matrix n n ℝ) (c : n → ℝ) (hM : dMᵀ = dM) :
    (∃ A : Matrix n n ℝ, A *ᵥ c = -(dM *ᵥ c) ∧ A + Aᵀ + dM = 0) ↔ c ⬝ᵥ dM *ᵥ c = 0 := by
  constructor
  · rintro ⟨A, hu, hN⟩
    exact (conserving_necessary A dM c hu hN).2
  · intro h
    by_cases hc : c = 0
    · refine ⟨-((1 / 2 : ℝ) • dM), by simp [hc], ?_⟩
      rw [transpose_neg, transpose_smul, hM]
      ext; simp [Matrix.add_apply, Matrix.sub_apply, Matrix.transpose_apply]; ring
    · exact exists_operator dM 0 c hc hM (by simp) (by simp [h])

/-- 定理 7（非増加の版、必要十分）：`A + Aᵀ + ΔM ≽ 0` と両立する ⇔ `cᵀ ΔM c ≤ 0`。 -/
theorem nonincreasing_compatible_iff (dM : Matrix n n ℝ) (c : n → ℝ) (hM : dMᵀ = dM) :
    (∃ A : Matrix n n ℝ, A *ᵥ c = -(dM *ᵥ c) ∧ (A + Aᵀ + dM).PosSemidef) ↔ c ⬝ᵥ dM *ᵥ c ≤ 0 := by
  constructor
  · rintro ⟨A, hu, hN⟩
    have h := hN.dotProduct_mulVec_nonneg c
    rw [star_trivial, add_mulVec, add_mulVec, dotProduct_add, dotProduct_add, quad_transpose, hu,
      dotProduct_neg] at h
    linarith
  · intro h
    rcases h.lt_or_eq with hlt | heq
    · have hc : c ≠ 0 := by
        rintro rfl
        simp at hlt
      have hcc : c ⬝ᵥ c ≠ 0 := fun h => hc (dotProduct_self_eq_zero.mp h)
      set s : ℝ := -(c ⬝ᵥ dM *ᵥ c) with hs
      have hs0 : 0 < s := by rw [hs]; linarith
      set v : n → ℝ := (s / (c ⬝ᵥ c)) • c with hv
      set N : Matrix n n ℝ := s⁻¹ • vecMulVec v v with hNdef
      have hvc : v ⬝ᵥ c = s := by
        rw [hv, smul_dotProduct, smul_eq_mul, div_mul_cancel₀ s hcc]
      have hNT : Nᵀ = N := by rw [hNdef, transpose_smul, transpose_vecMulVec]
      have hNc : N *ᵥ c = v := by
        rw [hNdef, smul_mulVec, vecMulVec_mulVec, hvc]
        simp [smul_smul, hs0.ne']
      have hq : c ⬝ᵥ N *ᵥ c = -(c ⬝ᵥ dM *ᵥ c) := by
        rw [hNc, dotProduct_comm, hvc]
      obtain ⟨A, hu, hA⟩ := exists_operator dM N c hc hM hNT hq
      refine ⟨A, hu, ?_⟩
      rw [hA, hNdef]
      have := (posSemidef_vecMulVec_self_star v).smul (inv_nonneg.mpr hs0.le)
      simpa using this
    · obtain ⟨A, hu, hN⟩ := (conserving_compatible_iff dM c hM).mpr heq
      exact ⟨A, hu, by rw [hN]; exact PosSemidef.zero⟩

/-- 一様流が数本（`C` の列）：必要条件 `Cᵀ ΔM C = 0`。 -/
theorem conserving_necessary_multi (A dM : Matrix n n ℝ) (C : Matrix n k ℝ)
    (hu : A * C = -(dM * C)) (hN : A + Aᵀ + dM = 0) : Cᵀ * dM * C = 0 := by
  have h : Cᵀ * (A + Aᵀ + dM) * C = 0 := by rw [hN, Matrix.mul_zero, Matrix.zero_mul]
  have h1 : Cᵀ * A * C = -(Cᵀ * dM * C) := by
    rw [Matrix.mul_assoc, hu, Matrix.mul_neg, ← Matrix.mul_assoc]
  have hMT : dMᵀ = dM := by
    have e : dM = -(A + Aᵀ) := eq_neg_of_add_eq_zero_right hN
    rw [e, transpose_neg, transpose_add, transpose_transpose, add_comm]
  have h2 : Cᵀ * Aᵀ * C = -(Cᵀ * dM * C) := by
    have := congrArg transpose h1
    rw [transpose_mul, transpose_mul, transpose_transpose, transpose_neg, transpose_mul,
      transpose_mul, transpose_transpose, hMT] at this
    rw [Matrix.mul_assoc, this, Matrix.mul_assoc]
  rw [Matrix.mul_add, Matrix.mul_add, Matrix.add_mul, Matrix.add_mul, h1, h2] at h
  have : -(Cᵀ * dM * C) = 0 := by
    rw [← h]; abel
  exact neg_eq_zero.mp this

/-- 一様流が数本：`Cᵀ C` が正則で `Cᵀ ΔM C = 0` なら、両立する `A` が在る。 -/
theorem conserving_sufficient_multi [DecidableEq k] (dM : Matrix n n ℝ) (C : Matrix n k ℝ)
    (hM : dMᵀ = dM) (hdet : IsUnit (Cᵀ * C).det) (h : Cᵀ * dM * C = 0) :
    ∃ A : Matrix n n ℝ, A * C = -(dM * C) ∧ A + Aᵀ + dM = 0 := by
  set G : Matrix k k ℝ := (Cᵀ * C)⁻¹ with hG
  set V : Matrix n k ℝ := -((1 / 2 : ℝ) • (dM * C)) with hV
  have hGT : Gᵀ = G := by
    rw [hG, transpose_nonsing_inv, transpose_mul, transpose_transpose]
  have hGC : G * (Cᵀ * C) = 1 := nonsing_inv_mul _ hdet
  have hCV : Cᵀ * V = 0 := by
    rw [hV, Matrix.mul_neg, Matrix.mul_smul, ← Matrix.mul_assoc, h, smul_zero, neg_zero]
  have hVC : Vᵀ * C = 0 := by
    have := congrArg transpose hCV
    rwa [transpose_mul, transpose_transpose, transpose_zero] at this
  set K : Matrix n n ℝ := V * G * Cᵀ - C * G * Vᵀ with hK
  have hKT : Kᵀ = -K := by
    rw [hK, transpose_sub, transpose_mul, transpose_mul, transpose_mul, transpose_mul,
      transpose_transpose, transpose_transpose, hGT, neg_sub, Matrix.mul_assoc, Matrix.mul_assoc]
  have hKC : K * C = V := by
    rw [hK, Matrix.sub_mul, Matrix.mul_assoc (C * G), hVC, Matrix.mul_zero, sub_zero,
      Matrix.mul_assoc, Matrix.mul_assoc, hGC, Matrix.mul_one]
  refine ⟨-((1 / 2 : ℝ) • dM) + K, ?_, ?_⟩
  · rw [Matrix.add_mul, hKC, hV, Matrix.neg_mul, Matrix.smul_mul]
    ext; simp [Matrix.add_apply, Matrix.sub_apply, Matrix.transpose_apply]; ring
  · rw [transpose_add, transpose_neg, transpose_smul, hM, hKT]
    ext; simp [Matrix.add_apply, Matrix.sub_apply, Matrix.transpose_apply]; ring

end CrestFormal.Uniform

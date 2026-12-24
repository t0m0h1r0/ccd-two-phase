import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.LinearAlgebra.Dual.Lemmas

/-! 研究 #684（対象 6。原文 D11 8023485495 の定理 1）：拘束つきの式と、乗数つきの式の同値の代数。
`φ` は残り `Au − F`（X の上の汎関数）。A の対称・正は使わない。大きさ（inf-sup の定数の h への依り方）は含まない。 -/

namespace CrestFormal.L1.Mixed

open scoped InnerProductSpace
open LinearMap (adjoint)

section Algebra

variable {X Y : Type*} [AddCommGroup X] [Module ℝ X] [AddCommGroup Y] [Module ℝ Y]

/-- (a) `φ` が `ker B` の上で 0 ⇔ ある Λ で `φ = Λ ∘ B`（X の上で）。 -/
theorem exists_multiplier (B : X →ₗ[ℝ] Y) (φ : X →ₗ[ℝ] ℝ) :
    (∀ v, B v = 0 → φ v = 0) ↔ ∃ L : Y →ₗ[ℝ] ℝ, φ = L ∘ₗ B := by
  constructor
  · intro h
    have m : φ ∈ (LinearMap.ker B).dualAnnihilator := (Submodule.mem_dualAnnihilator φ).mpr fun v hv => h v hv
    rw [← LinearMap.range_dualMap_eq_dualAnnihilator_ker] at m
    obtain ⟨L, hL⟩ := m
    exact ⟨L, hL.symm⟩
  · rintro ⟨L, rfl⟩ v hv
    rw [LinearMap.comp_apply, hv, map_zero]

/-- (b) Λ の余りは、B の像の上で 0 の汎関数だけ。 -/
theorem multiplier_unique (B : X →ₗ[ℝ] Y) (L L' : Y →ₗ[ℝ] ℝ) :
    L ∘ₗ B = L' ∘ₗ B ↔ L - L' ∈ (LinearMap.range B).dualAnnihilator := by
  rw [Submodule.mem_dualAnnihilator]
  constructor
  · rintro h _ ⟨v, rfl⟩
    have := congrArg (fun f => f v) h
    simpa [sub_eq_zero] using this
  · intro h
    refine LinearMap.ext fun v => ?_
    have := h _ (LinearMap.mem_range_self B v)
    simpa [sub_eq_zero] using this

/-- (b) 余りの次元 ＝ 行の数 − 階数（冗長な行の数）。 -/
theorem multiplier_dim [FiniteDimensional ℝ Y] (B : X →ₗ[ℝ] Y) :
    Module.finrank ℝ (LinearMap.range B) + Module.finrank ℝ (LinearMap.range B).dualAnnihilator
      = Module.finrank ℝ Y :=
  Subspace.finrank_add_finrank_dualAnnihilator_eq (LinearMap.range B)

variable {V X' P P' M : Type*} [AddCommGroup V] [Module ℝ V] [AddCommGroup X'] [Module ℝ X']
  [AddCommGroup P] [Module ℝ P] [AddCommGroup P'] [Module ℝ P'] [AddCommGroup M] [Module ℝ M]

/-- (d) C の側の乗数は、V の上の式だけで決まる：2 つの置き方 `(X, D)`・`(X′, D′)` の解の `μ`・`μ′` は、
C が V の上で取る値では同じ。`i`・`i′` は V の埋め込み。 -/
theorem constraint_multiplier_indep (i : V →ₗ[ℝ] X) (i' : V →ₗ[ℝ] X') (D : X →ₗ[ℝ] P) (D' : X' →ₗ[ℝ] P')
    (C : X →ₗ[ℝ] M) (C' : X' →ₗ[ℝ] M) (φ : X →ₗ[ℝ] ℝ) (φ' : X' →ₗ[ℝ] ℝ)
    (hD : D ∘ₗ i = 0) (hD' : D' ∘ₗ i' = 0) (hC : C ∘ₗ i = C' ∘ₗ i') (hφ : φ ∘ₗ i = φ' ∘ₗ i')
    (p : P →ₗ[ℝ] ℝ) (p' : P' →ₗ[ℝ] ℝ) (μ μ' : M →ₗ[ℝ] ℝ)
    (h : φ = p ∘ₗ D + μ ∘ₗ C) (h' : φ' = p' ∘ₗ D' + μ' ∘ₗ C') : (μ - μ') ∘ₗ (C ∘ₗ i) = 0 := by
  refine LinearMap.ext fun v => ?_
  have e1 := congrArg (fun f => f v) hD
  have e2 := congrArg (fun f => f v) hD'
  have e3 := congrArg (fun f => f v) hC
  have e4 := congrArg (fun f => f v) hφ
  simp only [LinearMap.comp_apply, LinearMap.zero_apply] at e1 e2 e3 e4
  rw [h, h'] at e4
  simp only [LinearMap.add_apply, LinearMap.comp_apply, e1, e2, map_zero, zero_add] at e4
  simp only [LinearMap.comp_apply, LinearMap.sub_apply, LinearMap.zero_apply]
  rw [e4, e3, sub_self]

/-- (d) の逆：V ＝ `ker D` の上の式の乗数 μ は、X の上の式へ、D の側の乗数 p を足して延ばせる。 -/
theorem extend_multiplier (D : X →ₗ[ℝ] P) (C : X →ₗ[ℝ] M) (φ : X →ₗ[ℝ] ℝ) (μ : M →ₗ[ℝ] ℝ)
    (h : ∀ v, D v = 0 → φ v = μ (C v)) : ∃ p : P →ₗ[ℝ] ℝ, φ = p ∘ₗ D + μ ∘ₗ C := by
  obtain ⟨p, hp⟩ := (exists_multiplier D (φ - μ ∘ₗ C)).mp fun v hv => by
    rw [LinearMap.sub_apply, LinearMap.comp_apply, h v hv, sub_self]
  exact ⟨p, by rw [← hp, sub_add_cancel]⟩

end Algebra

section Size

variable {X Y : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]
  [NormedAddCommGroup Y] [InnerProductSpace ℝ Y] [FiniteDimensional ℝ Y]

/-- (c) `β‖λ‖ ≤ ‖Bᵀλ‖`（λ は B の像の元）なら、`φ = Bᵀλ` の乗数で `β‖λ‖ ≤ ‖φ‖` の物が在る。
β は B の 0 でない一番小さい特異値。像の外の成分を落とした代表が、余りで割ったノルムに当たる。 -/
theorem multiplier_bound (B : X →ₗ[ℝ] Y) (β : ℝ) (hB : ∀ y ∈ LinearMap.range B, β * ‖y‖ ≤ ‖adjoint B y‖) (φ : X)
    (h : ∀ v, B v = 0 → ⟪φ, v⟫_ℝ = 0) : ∃ y ∈ LinearMap.range B, adjoint B y = φ ∧ β * ‖y‖ ≤ ‖φ‖ := by
  have m : φ ∈ LinearMap.range (adjoint B) := by
    rw [← Submodule.orthogonal_orthogonal (LinearMap.range (adjoint B)), Submodule.mem_orthogonal]
    intro v hv
    rw [real_inner_comm]
    refine h v (ext_inner_right ℝ fun w => ?_)
    rw [← LinearMap.adjoint_inner_right, inner_zero_left, real_inner_comm]
    exact (Submodule.mem_orthogonal _ v).mp hv _ (LinearMap.mem_range_self _ w)
  obtain ⟨z, hz⟩ := m
  set y := (LinearMap.range B).starProjection z with hy
  have yr : y ∈ LinearMap.range B := Submodule.starProjection_apply_mem _ z
  have e : adjoint B y = φ := by
    rw [← hz]
    refine ext_inner_right ℝ fun v => ?_
    rw [LinearMap.adjoint_inner_left, LinearMap.adjoint_inner_left, hy,
      Submodule.inner_starProjection_left_eq_right,
      Submodule.starProjection_eq_self_iff.mpr (LinearMap.mem_range_self B v)]
  exact ⟨y, yr, e, e ▸ hB y yr⟩

end Size

end CrestFormal.L1.Mixed

import Mathlib

/-! 研究 #685（B 7985099301 の C の (ii)）：拘束つきの最小のノルムの直し・核への直交射影・適合の条件（Schur の形）・固有の向きごとの増幅。
有限次元の内積の空間。`V` の内積が質量 `M`、`C : V → W` が拘束の読み出し。 -/

namespace CrestFormal.SchurCorrection

open scoped InnerProductSpace
open LinearMap

variable {V W W' : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [NormedAddCommGroup W] [InnerProductSpace ℝ W] [FiniteDimensional ℝ W]
  [NormedAddCommGroup W'] [InnerProductSpace ℝ W'] [FiniteDimensional ℝ W']

/-- ① 値 `r` が取れるなら、直しは `C* y` の形で取れる（`C C* y = r`）。 -/
theorem exists_dual (C : V →ₗ[ℝ] W) (v : V) : ∃ y : W, C (adjoint C y) = C v := by
  have hp : v - (ker C).starProjection v ∈ (ker C)ᗮ := (ker C).sub_starProjection_mem_orthogonal v
  rw [orthogonal_ker] at hp
  obtain ⟨y, hy⟩ := hp
  refine ⟨y, ?_⟩
  have hk : C ((ker C).starProjection v) = 0 := (ker C).starProjection_apply_mem v
  rw [hy, map_sub, hk, sub_zero]

/-- ① と ④：`C C* y = r`・`C w = r` なら、`‖w‖² = ‖C* y‖² + ‖w − C* y‖²`。最小の直しは `C* y` でただ 1 つ。 -/
theorem pythagoras (C : V →ₗ[ℝ] W) {r y : W} {w : V} (hy : C (adjoint C y) = r) (hw : C w = r) :
    ‖w‖ ^ 2 = ‖adjoint C y‖ ^ 2 + ‖w - adjoint C y‖ ^ 2 := by
  have o : ⟪adjoint C y, w - adjoint C y⟫_ℝ = 0 := by
    rw [adjoint_inner_left, map_sub, hw, hy, sub_self, inner_zero_right]
  have := norm_add_sq_real (adjoint C y) (w - adjoint C y)
  rw [o, add_sub_cancel] at this
  linarith

theorem min_le (C : V →ₗ[ℝ] W) {r y : W} {w : V} (hy : C (adjoint C y) = r) (hw : C w = r) :
    ‖adjoint C y‖ ≤ ‖w‖ := by
  have := pythagoras C hy hw
  nlinarith [sq_nonneg ‖w - adjoint C y‖, norm_nonneg w, norm_nonneg (adjoint C y)]

theorem min_unique (C : V →ₗ[ℝ] W) {r y : W} {w : V} (hy : C (adjoint C y) = r) (hw : C w = r)
    (h : ‖w‖ ≤ ‖adjoint C y‖) : w = adjoint C y := by
  have := pythagoras C hy hw
  have z : ‖w - adjoint C y‖ ^ 2 ≤ 0 := by nlinarith [norm_nonneg w]
  have : ‖w - adjoint C y‖ = 0 := by
    nlinarith [sq_nonneg ‖w - adjoint C y‖, norm_nonneg (w - adjoint C y)]
  exact sub_eq_zero.mp (norm_eq_zero.mp this)

/-- ④ `‖c‖² = ⟪y, r⟫`（`y = S† r`、`S = C C*`）。 -/
theorem norm_sq_dual (C : V →ₗ[ℝ] W) {r y : W} (hy : C (adjoint C y) = r) :
    ‖adjoint C y‖ ^ 2 = ⟪y, r⟫_ℝ := by
  rw [← real_inner_self_eq_norm_sq, adjoint_inner_left, hy]

/-- ② 直しを引くと、拘束の核への直交射影。 -/
theorem correct_eq_projection (C : V →ₗ[ℝ] W) {v : V} {y : W} (hy : C (adjoint C y) = C v) :
    v - adjoint C y = (ker C).starProjection v := by
  symm
  refine Submodule.eq_starProjection_of_mem_orthogonal ?_ ?_
  · rw [mem_ker, map_sub, hy, sub_self]
  · rw [orthogonal_ker, sub_sub_cancel]
    exact mem_range_self _ _

/-- ③ 適合の条件：値 `r` が取れる ⇔ `r` は `C* z = 0` の `z` の全部に直交。 -/
theorem compatible_iff (C : V →ₗ[ℝ] W) (r : W) :
    (∃ w, C w = r) ↔ ∀ z, adjoint C z = 0 → ⟪z, r⟫_ℝ = 0 := by
  constructor
  · rintro ⟨w, rfl⟩ z hz
    rw [← adjoint_inner_left, hz, inner_zero_left]
  · intro h
    have : r ∈ range C := by
      rw [← Submodule.orthogonal_orthogonal (range C), Submodule.mem_orthogonal]
      intro z hz
      rw [orthogonal_range, mem_ker] at hz
      exact h z hz
    exact this

/-- ③' 2 組の拘束：`B c₀ = r_B` の 1 つを取ると、両方を満たす物が在る ⇔ Schur の式
`A P (A* y) = r_A − A c₀` が解ける（`P` ＝ `ker B` への直交射影）。 -/
theorem schur_iff (B : V →ₗ[ℝ] W) (A : V →ₗ[ℝ] W') {rB : W} {rA : W'} {c0 : V} (h0 : B c0 = rB) :
    (∃ c, B c = rB ∧ A c = rA) ↔
      ∃ y, A ((ker B).starProjection (adjoint A y)) = rA - A c0 := by
  set A' : (ker B) →ₗ[ℝ] W' := A.comp (ker B).subtype with hA'
  have key : ∀ y, ((adjoint A' y : ker B) : V) = (ker B).starProjection (adjoint A y) := by
    intro y
    symm
    refine Submodule.eq_starProjection_of_mem_orthogonal (adjoint A' y).2 ?_
    rw [Submodule.mem_orthogonal]
    intro k hk
    have e1 : ⟪k, ((adjoint A' y : ker B) : V)⟫_ℝ = ⟪A k, y⟫_ℝ := by
      have := adjoint_inner_right A' (⟨k, hk⟩ : ker B) y
      simpa [hA', Submodule.coe_inner] using this
    rw [inner_sub_right, adjoint_inner_right, e1, sub_self]
  constructor
  · rintro ⟨c, hB, hA⟩
    have hk : c - c0 ∈ ker B := by rw [mem_ker, map_sub, hB, h0, sub_self]
    obtain ⟨y, hy⟩ := exists_dual A' ⟨c - c0, hk⟩
    refine ⟨y, ?_⟩
    rw [← key]
    have : A' (adjoint A' y) = A (c - c0) := by rw [hy]; rfl
    simpa [hA', map_sub, hA] using this
  · rintro ⟨y, hy⟩
    refine ⟨c0 + (ker B).starProjection (adjoint A y), ?_, ?_⟩
    · have : B ((ker B).starProjection (adjoint A y)) = 0 := (ker B).starProjection_apply_mem _
      rw [map_add, h0, this, add_zero]
    · rw [map_add, hy]; abel

/-- ⑤ `S = C C*` の固有の向き（正規直交、固有値 `μ i ≠ 0`）で `r = Σ a i • e i` なら、最小の直しの 2 乗は `Σ a i² / μ i`。 -/
theorem amplification {ι : Type*} [Fintype ι] (C : V →ₗ[ℝ] W) {e : ι → W} (he : Orthonormal ℝ e)
    (μ a : ι → ℝ) (hμ : ∀ i, μ i ≠ 0) (hS : ∀ i, C (adjoint C (e i)) = μ i • e i) :
    C (adjoint C (∑ i, (a i / μ i) • e i)) = ∑ i, a i • e i ∧
      ‖adjoint C (∑ i, (a i / μ i) • e i)‖ ^ 2 = ∑ i, a i ^ 2 / μ i := by
  have h1 : C (adjoint C (∑ i, (a i / μ i) • e i)) = ∑ i, a i • e i := by
    simp only [map_sum, map_smul, hS, smul_smul]
    exact Finset.sum_congr rfl fun i _ => by rw [div_mul_cancel₀ _ (hμ i)]
  refine ⟨h1, ?_⟩
  rw [norm_sq_dual C h1, he.inner_sum]
  exact Finset.sum_congr rfl fun i _ => by simp; ring

end CrestFormal.SchurCorrection

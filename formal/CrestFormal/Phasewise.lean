import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Analysis.InnerProductSpace.Projection.Submodule
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
import Mathlib.Analysis.InnerProductSpace.Adjoint

/-! 研究 #685 の波 1 の足し（B 7956073233）：A9（定理 B）を 1 本で、A10 の `‖g‖ = d_L` の同定。 -/

namespace CrestFormal.Phasewise

open Submodule
open scoped RealInnerProductSpace

variable {ι : Type*} [Fintype ι] {E : ι → Type*} [∀ a, NormedAddCommGroup (E a)]
  [∀ a, InnerProductSpace ℝ (E a)]

/-- 双対のノルムの下界：全体の試しの集合 `V` が相ごとの部分空間の直和を含み、その直和の上で汎関数 `ℓ` が
相ごとの表現 `g_α ∈ V'_α` の和に一致する（圧力の汎関数はその相の `q_α` だけを見る）なら、`ρ` の重みのノルムでの
双対の上界 `N`（`∀ v ∈ V, (ℓ v)² ≤ N · Σ ρ_α‖v_α‖²`）は `Σ ρ_α⁻¹‖g_α‖²` 以上。 -/
theorem dual_bound_ge_phase_sum (ρ : ι → ℝ) (hρ : ∀ a, 0 < ρ a) (V : Set (∀ a, E a))
    (V' : ∀ a, Submodule ℝ (E a)) (hV : ∀ v : ∀ a, E a, (∀ a, v a ∈ V' a) → v ∈ V)
    (ℓ : (∀ a, E a) → ℝ) (g : ∀ a, E a) (hg : ∀ a, g a ∈ V' a)
    (hℓ : ∀ v : ∀ a, E a, (∀ a, v a ∈ V' a) → ℓ v = ∑ a, ⟪g a, v a⟫)
    (N : ℝ) (hN0 : 0 ≤ N) (hN : ∀ v ∈ V, ℓ v ^ 2 ≤ N * ∑ a, ρ a * ‖v a‖ ^ 2) :
    ∑ a, (ρ a)⁻¹ * ‖g a‖ ^ 2 ≤ N := by
  set s := ∑ a, (ρ a)⁻¹ * ‖g a‖ ^ 2 with hs
  set v : ∀ a, E a := fun a => (ρ a)⁻¹ • g a with hv
  have hm : ∀ a, v a ∈ V' a := fun a => (V' a).smul_mem _ (hg a)
  have h1 : ℓ v = s := by
    rw [hℓ v hm, hs]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [hv, real_inner_smul_right, real_inner_self_eq_norm_sq]
  have h2 : ∑ a, ρ a * ‖v a‖ ^ 2 = s := by
    rw [hs]
    refine Finset.sum_congr rfl fun a _ => ?_
    have := (hρ a).ne'
    rw [hv, norm_smul, Real.norm_of_nonneg (inv_pos.mpr (hρ a)).le]
    field_simp
  have h3 := hN v (hV v hm)
  rw [h1, h2] at h3
  have hs0 : 0 ≤ s := Finset.sum_nonneg fun a _ => mul_nonneg (inv_pos.mpr (hρ a)).le (sq_nonneg _)
  rcases hs0.lt_or_eq with h | h
  · rw [sq] at h3
    exact le_of_mul_le_mul_right h3 h
  · rw [← h]; exact hN0

/-- A9（定理 B）：相ごとの（`ρ` を含まない）下界 `m ‖q‖ₐ² ≤ k²‖g^A_α‖² + ‖g^S_α‖²` が在れば、全ての密度
`ρ_α > 0` で `m · Σ ρ_α⁻¹ n_α ≤ k² N_A + N_S`（`N_A・N_S` は全体の空間の上の双対の上界、`n_α = k²‖q_α‖²`）。 -/
theorem theorem_B (ρ n : ι → ℝ) (hρ : ∀ a, 0 < ρ a) (k m NA NS : ℝ) (V W : Set (∀ a, E a))
    (V' W' : ∀ a, Submodule ℝ (E a)) (hV : ∀ v : ∀ a, E a, (∀ a, v a ∈ V' a) → v ∈ V)
    (hW : ∀ v : ∀ a, E a, (∀ a, v a ∈ W' a) → v ∈ W)
    (ℓA ℓS : (∀ a, E a) → ℝ) (gA gS : ∀ a, E a) (hgA : ∀ a, gA a ∈ V' a) (hgS : ∀ a, gS a ∈ W' a)
    (hℓA : ∀ v : ∀ a, E a, (∀ a, v a ∈ V' a) → ℓA v = ∑ a, ⟪gA a, v a⟫)
    (hℓS : ∀ v : ∀ a, E a, (∀ a, v a ∈ W' a) → ℓS v = ∑ a, ⟪gS a, v a⟫)
    (hA0 : 0 ≤ NA) (hS0 : 0 ≤ NS)
    (hNA : ∀ v ∈ V, ℓA v ^ 2 ≤ NA * ∑ a, ρ a * ‖v a‖ ^ 2)
    (hNS : ∀ v ∈ W, ℓS v ^ 2 ≤ NS * ∑ a, ρ a * ‖v a‖ ^ 2)
    (hphase : ∀ a, m * n a ≤ k ^ 2 * ‖gA a‖ ^ 2 + ‖gS a‖ ^ 2) :
    m * ∑ a, (ρ a)⁻¹ * n a ≤ k ^ 2 * NA + NS := by
  have a1 := dual_bound_ge_phase_sum ρ hρ V V' hV ℓA gA hgA hℓA NA hA0 hNA
  have a2 := dual_bound_ge_phase_sum ρ hρ W W' hW ℓS gS hgS hℓS NS hS0 hNS
  have key : m * ∑ a, (ρ a)⁻¹ * n a
      ≤ k ^ 2 * (∑ a, (ρ a)⁻¹ * ‖gA a‖ ^ 2) + ∑ a, (ρ a)⁻¹ * ‖gS a‖ ^ 2 := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun a _ => ?_
    have := mul_le_mul_of_nonneg_left (hphase a) (inv_pos.mpr (hρ a)).le
    nlinarith [this]
  exact le_trans key (add_le_add (mul_le_mul_of_nonneg_left a1 (sq_nonneg k)) a2)

section A10

variable {H L : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [FiniteDimensional ℝ H]
  [NormedAddCommGroup L] [InnerProductSpace ℝ L] [FiniteDimensional ℝ L]

/-- A10：`W = ker B` の上の表現 `P_W c` の大きさは、`d_L = min_μ ‖c − Bᵀμ‖`（下限で、達する `μ` が在る）。 -/
theorem norm_projection_ker_eq_dist (B : H →ₗ[ℝ] L) (c : H) :
    (∃ μ : L, ‖c - B.adjoint μ‖ = ‖(LinearMap.ker B).starProjection c‖) ∧
      ∀ μ : L, ‖(LinearMap.ker B).starProjection c‖ ≤ ‖c - B.adjoint μ‖ := by
  have hperp : (LinearMap.ker B)ᗮ = LinearMap.range B.adjoint := by
    have h := LinearMap.orthogonal_range B.adjoint
    rw [LinearMap.adjoint_adjoint] at h
    rw [← h, orthogonal_orthogonal]
  constructor
  · have hmem : c - (LinearMap.ker B).starProjection c ∈ LinearMap.range B.adjoint := by
      rw [← hperp]
      exact sub_starProjection_mem_orthogonal c
    obtain ⟨μ, hμ⟩ := hmem
    exact ⟨μ, by rw [hμ, sub_sub_cancel]⟩
  · intro μ
    have h0 : (LinearMap.ker B).starProjection (B.adjoint μ) = 0 := by
      rw [starProjection_apply_eq_zero_iff, hperp]
      exact LinearMap.mem_range_self _ μ
    have : (LinearMap.ker B).starProjection c
        = (LinearMap.ker B).starProjection (c - B.adjoint μ) := by
      rw [map_sub, h0, sub_zero]
    rw [this]
    exact norm_starProjection_apply_le _ _

end A10

end CrestFormal.Phasewise

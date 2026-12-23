import Mathlib

/-! 研究 #685（B 7987053456 の C の行）：窓ごとの下界をつなぐ代数（D 7985653943 の (1)、C 7985716889）。
`z` は拘束の値の汎関数の表現（`b(ψ, λ) = ⟪z, ψ⟫`）、`W k` は窓 `k` の試す場の部分空間。 -/

namespace CrestFormal.WindowGlue

open scoped InnerProductSpace
open Finset

variable {V E X ι : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup E] [NormedSpace ℝ E] [Fintype ι] [Fintype X]

/-- 窓の場の和の重なりが `M` 倍以下なら、窓ごとの表現の 2 乗の和は `M ‖z‖²` 以下。 -/
theorem sum_window_le (W : ι → Submodule ℝ V) [∀ k, (W k).HasOrthogonalProjection] {M : ℝ}
    (hM : 0 ≤ M) (ov : ∀ ψ : ι → V, (∀ k, ψ k ∈ W k) → ‖∑ k, ψ k‖ ^ 2 ≤ M * ∑ k, ‖ψ k‖ ^ 2)
    (z : V) : ∑ k, ‖(W k).starProjection z‖ ^ 2 ≤ M * ‖z‖ ^ 2 := by
  set p : ι → V := fun k => (W k).starProjection z with hp
  set S : ℝ := ∑ k, ‖p k‖ ^ 2 with hS
  have S0 : 0 ≤ S := sum_nonneg fun k _ => sq_nonneg _
  have e : ⟪z, ∑ k, p k⟫_ℝ = S := by
    rw [inner_sum, hS]
    refine sum_congr rfl fun k _ => ?_
    have m : p k ∈ W k := (W k).starProjection_apply_mem z
    have i : ⟪p k, p k⟫_ℝ = ⟪z, p k⟫_ℝ := by
      conv_lhs => rw [show p k = (W k).starProjection z from rfl]
      rw [(W k).inner_starProjection_left_eq_right, (W k).starProjection_eq_self_iff.mpr m]
    rw [← i, real_inner_self_eq_norm_sq]
  have o := ov p fun k => (W k).starProjection_apply_mem z
  have cs : S ≤ ‖z‖ * ‖∑ k, p k‖ := e ▸ real_inner_le_norm _ _
  have sq : S ^ 2 ≤ ‖z‖ ^ 2 * (M * S) := by
    calc S ^ 2 ≤ (‖z‖ * ‖∑ k, p k‖) ^ 2 := by gcongr
      _ = ‖z‖ ^ 2 * ‖∑ k, p k‖ ^ 2 := by ring
      _ ≤ ‖z‖ ^ 2 * (M * S) := by gcongr
  rcases eq_or_lt_of_le S0 with h | h
  · rw [← h]; positivity
  · have : S * S ≤ (M * ‖z‖ ^ 2) * S := by nlinarith
    exact le_of_mul_le_mul_right this h

/-- つなぎ：窓ごとの下界 `β² q k ≤ ‖P_k z‖²` と、重みの下界 `Θ Q ≤ Σ q k` から、`β² Θ Q ≤ M ‖z‖²`。
`Q` は全体の乗数のノルムの 2 乗、`q k` は窓の重みつきの 2 乗。 -/
theorem glue (W : ι → Submodule ℝ V) [∀ k, (W k).HasOrthogonalProjection] {M : ℝ} (hM : 0 ≤ M)
    (ov : ∀ ψ : ι → V, (∀ k, ψ k ∈ W k) → ‖∑ k, ψ k‖ ^ 2 ≤ M * ∑ k, ‖ψ k‖ ^ 2) (z : V)
    {β Θ Q : ℝ} (q : ι → ℝ) (win : ∀ k, β ^ 2 * q k ≤ ‖(W k).starProjection z‖ ^ 2)
    (cover : Θ * Q ≤ ∑ k, q k) : β ^ 2 * (Θ * Q) ≤ M * ‖z‖ ^ 2 :=
  calc β ^ 2 * (Θ * Q) ≤ β ^ 2 * ∑ k, q k := mul_le_mul_of_nonneg_left cover (sq_nonneg β)
    _ = ∑ k, β ^ 2 * q k := mul_sum _ _ _
    _ ≤ ∑ k, ‖(W k).starProjection z‖ ^ 2 := sum_le_sum fun k _ => win k
    _ ≤ M * ‖z‖ ^ 2 := sum_window_le W hM ov z

/-- 重なりの定数：点ごとに 0 でない場が `M` 個以下なら、和の 2 乗は `M` 倍の 2 乗の和以下。 -/
theorem overlap_pointwise (f : ι → X → E) {M : ℕ} [DecidablePred fun v : E => v ≠ 0]
    (h : ∀ x, (univ.filter fun k => f k x ≠ 0).card ≤ M) :
    ∑ x, ‖∑ k, f k x‖ ^ 2 ≤ M * ∑ k, ∑ x, ‖f k x‖ ^ 2 := by
  rw [sum_comm (f := fun k x => ‖f k x‖ ^ 2), mul_sum]
  refine sum_le_sum fun x _ => ?_
  set s := univ.filter fun k => f k x ≠ 0 with hs
  have e : ∑ k, f k x = ∑ k ∈ s, f k x := (sum_filter_ne_zero univ).symm
  calc ‖∑ k, f k x‖ ^ 2 ≤ (∑ k ∈ s, ‖f k x‖) ^ 2 := by
        rw [e]; gcongr; exact norm_sum_le _ _
    _ ≤ s.card * ∑ k ∈ s, ‖f k x‖ ^ 2 := sq_sum_le_card_mul_sum_sq
    _ ≤ M * ∑ k, ‖f k x‖ ^ 2 := by
        refine mul_le_mul (by exact_mod_cast h x) ?_ (sum_nonneg fun _ _ => sq_nonneg _)
          (Nat.cast_nonneg _)
        exact sum_le_sum_of_subset_of_nonneg (filter_subset _ _) fun _ _ _ => sq_nonneg _

end CrestFormal.WindowGlue

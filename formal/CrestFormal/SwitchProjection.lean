import Mathlib

/-! 研究 #685（B 7994624317 の課題 2、C の定理 E1 の反例）：入れ子の空間の往復の射影と、運動量の拘束つきの最小のエネルギー。 -/

namespace CrestFormal.SwitchProjection

open scoped InnerProductSpace

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- 入れ子 `A ≤ B`：広い方へ射影してから狭い方へ射影するのは、狭い方への射影と同じ（`P_A P_B = P_A`）。 -/
theorem proj_proj (A B : Submodule ℝ H) [A.HasOrthogonalProjection] [B.HasOrthogonalProjection]
    (h : A ≤ B) (x : H) : A.starProjection (B.starProjection x) = A.starProjection x := by
  symm
  refine Submodule.eq_starProjection_of_mem_orthogonal (A.starProjection_apply_mem _) ?_
  have e : x - A.starProjection (B.starProjection x)
      = (x - B.starProjection x) + (B.starProjection x - A.starProjection (B.starProjection x)) := by
    abel
  rw [e]
  refine Aᗮ.add_mem ?_ (A.sub_starProjection_mem_orthogonal _)
  exact Submodule.orthogonal_le h (B.sub_starProjection_mem_orthogonal x)

/-- 往復の残り：`A` の状態 `x` が、広い方に居る間の任意の 1 歩 `F` を受けて戻る時、残りは `F` が動かした分以下。 -/
theorem round_trip (A : Submodule ℝ H) [A.HasOrthogonalProjection] {x : H} (hx : x ∈ A) (F : H → H) :
    ‖A.starProjection (F x) - x‖ ≤ ‖F x - x‖ := by
  have e : A.starProjection (F x) - x = A.starProjection (F x - x) := by
    rw [map_sub, A.starProjection_eq_self_iff.mpr hx]
  rw [e]
  exact A.norm_starProjection_apply_le _

/-- 運動量の拘束 `⟪g, y⟫ = p` の下で、エネルギーが予算 `½‖z‖²`（`p = ⟪g, z⟫`）以下の `y ∈ V` が**全ての** `z` で
在るなら、`g ∈ V`。45° のような余地は無い。 -/
theorem budget_forces_mem (V : Submodule ℝ H) [V.HasOrthogonalProjection] (g : H)
    (h : ∀ z : H, ∃ y ∈ V, ⟪g, y⟫_ℝ = ⟪g, z⟫_ℝ ∧ ‖y‖ ≤ ‖z‖) : g ∈ V := by
  obtain ⟨y, hy, e, n⟩ := h g
  set p := V.starProjection g with hp
  have gy : ⟪g, y⟫_ℝ = ⟪p, y⟫_ℝ := by
    rw [hp, V.inner_starProjection_left_eq_right, V.starProjection_eq_self_iff.mpr hy]
  have gg : ‖g‖ ^ 2 ≤ ‖p‖ * ‖y‖ := by
    rw [← real_inner_self_eq_norm_sq, ← e, gy]; exact real_inner_le_norm _ _
  have le : ‖g‖ ≤ ‖p‖ := by
    rcases eq_or_lt_of_le (norm_nonneg g) with h0 | h0
    · rw [← h0]; exact norm_nonneg _
    · have : ‖g‖ * ‖g‖ ≤ ‖p‖ * ‖g‖ := by
        rw [← sq]; exact gg.trans (mul_le_mul_of_nonneg_left n (norm_nonneg _))
      exact le_of_mul_le_mul_right this h0
  have pl : ‖p‖ ≤ ‖g‖ := V.norm_starProjection_apply_le g
  have pg : ⟪p, g⟫_ℝ = ‖p‖ ^ 2 := by
    have m : p ∈ V := V.starProjection_apply_mem g
    have : ⟪p, g⟫_ℝ = ⟪p, p⟫_ℝ := by
      conv_rhs => rw [show ⟪p, p⟫_ℝ = ⟪p, V.starProjection g⟫_ℝ from rfl]
      rw [← V.inner_starProjection_left_eq_right, V.starProjection_eq_self_iff.mpr m]
    rw [this, real_inner_self_eq_norm_sq]
  have z : ‖p - g‖ ^ 2 = 0 := by
    rw [norm_sub_sq_real, pg, le_antisymm pl le]; ring
  have : p = g := sub_eq_zero.mp (norm_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp z))
  rw [← this]; exact V.starProjection_apply_mem g

end CrestFormal.SwitchProjection

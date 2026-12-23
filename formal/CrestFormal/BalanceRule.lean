import Mathlib

/-! 研究 #685（D 7995440405 の定理 N）：射影の段の結果 `y₁ = P y` と、その双対の未知（`P y − y` を空間 `K` で試した値）
だけを読む規則で、重み `χ` の収支が全ての入力で厳密に成る ⇔ `χ ∈ K`。入力を部分空間に限る形も。 -/

namespace CrestFormal.BalanceRule

open scoped InnerProductSpace
open Submodule

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable (K Z : Submodule ℝ E) [K.HasOrthogonalProjection] [Z.HasOrthogonalProjection]

omit [K.HasOrthogonalProjection] in
/-- `K` に直交する入力は、`Z ≤ K` への射影で 0 になる。 -/
theorem proj_of_mem_orthogonal (hZ : Z ≤ K) {y : E} (hy : y ∈ Kᗮ) : Z.starProjection y = 0 :=
  starProjection_apply_eq_zero_iff _ |>.2 (orthogonal_le hZ hy)

/-- 定理 N（任意の入力）：`y₁` と双対の未知だけを読む規則 `f` が在る ⇔ `χ ∈ K`。 -/
theorem rule_iff (hZ : Z ≤ K) (χ : E) :
    (∃ f : E → (K → ℝ) → ℝ, ∀ y : E, ⟪χ, Z.starProjection y - y⟫_ℝ
      = f (Z.starProjection y) (fun v => ⟪Z.starProjection y - y, (v : E)⟫_ℝ)) ↔ χ ∈ K := by
  constructor
  · rintro ⟨f, hf⟩
    rw [← K.orthogonal_orthogonal, mem_orthogonal']
    intro y hy
    have h0 := hf 0
    have hy' := hf y
    rw [proj_of_mem_orthogonal K Z hZ hy] at hy'
    have d : (fun v : K => ⟪(0:E) - y, (v : E)⟫_ℝ) = fun v : K => ⟪(0:E) - 0, (v : E)⟫_ℝ := by
      funext v
      rw [zero_sub, inner_neg_left, inner_left_of_mem_orthogonal v.2 hy]
      simp
    rw [d] at hy'
    simp only [map_zero] at h0
    rw [← h0] at hy'
    simpa using hy'
  · intro hχ
    refine ⟨fun _ g => g ⟨χ, hχ⟩, fun y => ?_⟩
    exact real_inner_comm _ _

/-- 入力を部分空間 `W` に限る形：規則が在るなら、`W` の中で `K` に直交する全ての `δ` で `⟪χ, δ⟫ = 0`。 -/
theorem rule_on_necessary (hZ : Z ≤ K) (χ : E) (W : Submodule ℝ E)
    (f : E → (K → ℝ) → ℝ) (hf : ∀ y ∈ W, ⟪χ, Z.starProjection y - y⟫_ℝ
      = f (Z.starProjection y) (fun v => ⟪Z.starProjection y - y, (v : E)⟫_ℝ))
    {δ : E} (hδW : δ ∈ W) (hδ : δ ∈ Kᗮ) : ⟪χ, δ⟫_ℝ = 0 := by
  have h0 := hf 0 W.zero_mem
  have h1 := hf δ hδW
  rw [proj_of_mem_orthogonal K Z hZ hδ] at h1
  have d : (fun v : K => ⟪(0:E) - δ, (v : E)⟫_ℝ) = fun v : K => ⟪(0:E) - 0, (v : E)⟫_ℝ := by
    funext v
    rw [zero_sub, inner_neg_left, inner_left_of_mem_orthogonal v.2 hδ]
    simp
  rw [d] at h1
  simp only [map_zero] at h0
  rw [← h0] at h1
  simpa using h1

omit [K.HasOrthogonalProjection] in
/-- 同じく十分：`W` の中でその条件が成れば、規則が在る。 -/
theorem rule_on_sufficient (χ : E) (W : Submodule ℝ E)
    (h : ∀ δ ∈ W, δ ∈ Kᗮ → ⟪χ, δ⟫_ℝ = 0) :
    ∃ f : E → (K → ℝ) → ℝ, ∀ y ∈ W, ⟪χ, Z.starProjection y - y⟫_ℝ
      = f (Z.starProjection y) (fun v => ⟪Z.starProjection y - y, (v : E)⟫_ℝ) := by
  classical
  let val : E → ℝ := fun y => ⟪χ, Z.starProjection y - y⟫_ℝ
  let dat : E → E × (K → ℝ) := fun y =>
    (Z.starProjection y, fun v => ⟪Z.starProjection y - y, (v : E)⟫_ℝ)
  have key : ∀ y ∈ W, ∀ y' ∈ W, dat y = dat y' → val y = val y' := by
    intro y hy y' hy' e
    have e1 : Z.starProjection y = Z.starProjection y' := congrArg Prod.fst e
    have hk : y - y' ∈ Kᗮ := by
      rw [mem_orthogonal']
      intro v hv
      have := congrFun (congrArg Prod.snd e) ⟨v, hv⟩
      simp only [dat, e1, inner_sub_left] at this
      rw [inner_sub_left]; linarith
    have := h _ (W.sub_mem hy hy') hk
    rw [inner_sub_right] at this
    simp only [val, e1, inner_sub_right]; linarith
  refine ⟨fun a g => if H : ∃ y ∈ W, dat y = (a, g) then val H.choose else 0, fun y hy => ?_⟩
  have H : ∃ y' ∈ W, dat y' = (Z.starProjection y,
      fun v : K => ⟪Z.starProjection y - y, (v : E)⟫_ℝ) := ⟨y, hy, rfl⟩
  dsimp only
  rw [dif_pos H]
  exact key y hy _ H.choose_spec.1 H.choose_spec.2.symm

end CrestFormal.BalanceRule

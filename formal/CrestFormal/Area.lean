import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Analysis.Normed.Group.Basic

/-! 研究 #685 の (1)〜(3)（B 7970666249）：陰的中点の面積と全単射。 -/

namespace CrestFormal.Area

open Matrix
open scoped NNReal

/-- (1) 2×2 で `tr W = 0` なら `det(I + aW) = det(I − aW)`。よって `det((I−aW)⁻¹(I+aW)) = 1`。 -/
theorem det_two (W : Matrix (Fin 2) (Fin 2) ℝ) (a : ℝ) (htr : W.trace = 0)
    (hreg : (1 - a • W).det ≠ 0) : ((1 - a • W)⁻¹ * (1 + a • W)).det = 1 := by
  have h : (1 + a • W).det = (1 - a • W).det := by
    have t : W 1 1 = -W 0 0 := by
      rw [trace_fin_two] at htr; linarith
    simp only [det_fin_two, add_apply, sub_apply, smul_apply, one_apply_eq, smul_eq_mul]
    rw [one_apply_ne (by decide : (0 : Fin 2) ≠ 1), one_apply_ne (by decide : (1 : Fin 2) ≠ 0), t]
    ring
  rw [det_mul, det_nonsing_inv, h, Ring.inverse_eq_inv', inv_mul_cancel₀ hreg]

/-- (2) 3×3 で `tr W = 0` なら `det(I + aW) − det(I − aW) = 2a³ det W`。 -/
theorem det_three_diff (W : Matrix (Fin 3) (Fin 3) ℝ) (a : ℝ) (htr : W.trace = 0) :
    (1 + a • W).det - (1 - a • W).det = 2 * a ^ 3 * W.det := by
  have t : W 2 2 = -W 0 0 - W 1 1 := by
    rw [trace_fin_three] at htr; linarith
  have o : ∀ i j : Fin 3, (1 : Matrix (Fin 3) (Fin 3) ℝ) i j = if i = j then 1 else 0 := fun i j =>
    one_apply
  simp only [det_fin_three, add_apply, sub_apply, smul_apply, smul_eq_mul, o]
  simp only [Fin.reduceEq, if_true, if_false, t]
  ring

/-- (2) 3×3 では `det((I−aW)⁻¹(I+aW)) = 1 ⇔ det W = 0`（`a ≠ 0`）。 -/
theorem det_three_iff (W : Matrix (Fin 3) (Fin 3) ℝ) (a : ℝ) (ha : a ≠ 0) (htr : W.trace = 0)
    (hreg : (1 - a • W).det ≠ 0) :
    ((1 - a • W)⁻¹ * (1 + a • W)).det = 1 ↔ W.det = 0 := by
  have d := det_three_diff W a htr
  rw [det_mul, det_nonsing_inv, Ring.inverse_eq_inv', inv_mul_eq_one₀ hreg]
  constructor
  · intro h
    rw [← h, sub_self] at d
    have : a ^ 3 ≠ 0 := pow_ne_zero 3 ha
    have := mul_eq_zero.mp d.symm
    rcases this with h2 | h2
    · exact absurd h2 (mul_ne_zero two_ne_zero ‹a ^ 3 ≠ 0›)
    · exact h2
  · intro h
    rw [h, mul_zero] at d
    linarith

/-- (2) 反例：`tr W = 0` でも `det W ≠ 0` なら面積（体積）は保たれない（`diag(1,1,−2)`、`a = 1/4`）。 -/
theorem det_three_counterexample :
    ∃ W : Matrix (Fin 3) (Fin 3) ℝ, W.trace = 0 ∧ (1 - (1 / 4 : ℝ) • W).det ≠ 0 ∧
      ((1 - (1 / 4 : ℝ) • W)⁻¹ * (1 + (1 / 4 : ℝ) • W)).det ≠ 1 := by
  refine ⟨diagonal ![1, 1, -2], ?_, ?_, ?_⟩
  · simp [trace_fin_three]
    norm_num
  · have e : (1 - (1 / 4 : ℝ) • diagonal ![1, 1, -2] : Matrix (Fin 3) (Fin 3) ℝ)
        = diagonal ![3 / 4, 3 / 4, 3 / 2] := by
      ext i j; fin_cases i <;> fin_cases j <;> norm_num [diagonal, one_apply]
    rw [e, det_diagonal, Fin.prod_univ_three]; norm_num
  · have hreg : (1 - (1 / 4 : ℝ) • diagonal ![1, 1, -2] : Matrix (Fin 3) (Fin 3) ℝ).det ≠ 0 := by
      have e : (1 - (1 / 4 : ℝ) • diagonal ![1, 1, -2] : Matrix (Fin 3) (Fin 3) ℝ)
          = diagonal ![3 / 4, 3 / 4, 3 / 2] := by
        ext i j; fin_cases i <;> fin_cases j <;> norm_num [diagonal, one_apply]
      rw [e, det_diagonal, Fin.prod_univ_three]; norm_num
    rw [Ne, det_three_iff _ _ (by norm_num) (by simp [trace_fin_three]; norm_num) hreg,
      det_diagonal, Fin.prod_univ_three]
    norm_num

/-- (3) 陰的中点：`u` が Lipschitz（定数 `L`）で `(τ/2)L < 1` なら、各 `x` にただ 1 つの `y = x + τ u((x+y)/2)` が在り、
`x ↦ y` は全単射で、逆も Lipschitz（連続）。 -/
theorem midpoint_map {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    (u : E → E) (L τ : ℝ) (hL : 0 ≤ L) (hτ : 0 ≤ τ) (hu : ∀ a b, ‖u a - u b‖ ≤ L * ‖a - b‖)
    (hs : τ / 2 * L < 1) :
    ∃ Φ : E → E, (∀ x y, y = x + τ • u ((1 / 2 : ℝ) • (x + y)) ↔ y = Φ x) ∧ Function.Bijective Φ ∧
      ∀ a b, ‖a - b‖ ≤ (1 + τ / 2 * L) / (1 - τ / 2 * L) * ‖Φ a - Φ b‖ := by
  set k := τ / 2 * L with hk
  have k0 : 0 ≤ k := mul_nonneg (by linarith) hL
  have half : ∀ p q : E, ‖(1 / 2 : ℝ) • p - (1 / 2 : ℝ) • q‖ = 1 / 2 * ‖p - q‖ := by
    intro p q
    rw [← smul_sub, norm_smul, Real.norm_of_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 2)]
  have bound : ∀ (σ : ℝ), |σ| = τ → ∀ x : E,
      ContractingWith ⟨k, k0⟩ (fun y => x + σ • u ((1 / 2 : ℝ) • (x + y))) := by
    intro σ hσ x
    refine ⟨by exact_mod_cast hs, LipschitzWith.of_dist_le_mul fun a b => ?_⟩
    rw [dist_eq_norm, dist_eq_norm]
    have e : (x + σ • u ((1 / 2 : ℝ) • (x + a))) - (x + σ • u ((1 / 2 : ℝ) • (x + b)))
        = σ • (u ((1 / 2 : ℝ) • (x + a)) - u ((1 / 2 : ℝ) • (x + b))) := by
      rw [smul_sub]; abel
    rw [e, norm_smul, Real.norm_eq_abs, hσ]
    have h := hu ((1 / 2 : ℝ) • (x + a)) ((1 / 2 : ℝ) • (x + b))
    rw [half, add_sub_add_left_eq_sub] at h
    have := mul_le_mul_of_nonneg_left h hτ
    refine le_trans this (le_of_eq ?_)
    change τ * (L * (1 / 2 * ‖a - b‖)) = k * ‖a - b‖
    rw [hk]; ring
  have fw := bound τ (abs_of_nonneg hτ)
  have bw := bound (-τ) (by rw [abs_neg, abs_of_nonneg hτ])
  set Φ : E → E := fun x => ContractingWith.fixedPoint _ (fw x) with hΦ
  have spec : ∀ x y, y = x + τ • u ((1 / 2 : ℝ) • (x + y)) ↔ y = Φ x := by
    intro x y
    constructor
    · intro h; exact (fw x).fixedPoint_unique h.symm
    · rintro rfl
      exact ((fw x).fixedPoint_isFixedPt).symm
  have eq : ∀ x, Φ x = x + τ • u ((1 / 2 : ℝ) • (x + Φ x)) := fun x => (spec x _).mpr rfl
  have inv : ∀ a b, ‖a - b‖ ≤ (1 + k) / (1 - k) * ‖Φ a - Φ b‖ := by
    intro a b
    have h1 : a - b = (Φ a - Φ b)
        - τ • (u ((1 / 2 : ℝ) • (a + Φ a)) - u ((1 / 2 : ℝ) • (b + Φ b))) := by
      conv_rhs => rw [eq a, eq b]
      rw [← eq a, ← eq b, smul_sub]
      have ea := eq a; have eb := eq b
      have : Φ a - Φ b = (a - b) + (τ • u ((1 / 2 : ℝ) • (a + Φ a)) - τ • u ((1 / 2 : ℝ) • (b + Φ b))) := by
        conv_lhs => rw [ea, eb]
        rw [← ea, ← eb]; abel
      rw [this]; abel
    have h2 := hu ((1 / 2 : ℝ) • (a + Φ a)) ((1 / 2 : ℝ) • (b + Φ b))
    rw [half] at h2
    have h3 : ‖(a + Φ a) - (b + Φ b)‖ ≤ ‖a - b‖ + ‖Φ a - Φ b‖ := by
      rw [show (a + Φ a) - (b + Φ b) = (a - b) + (Φ a - Φ b) by abel]
      exact norm_add_le _ _
    have h4 : ‖a - b‖ ≤ ‖Φ a - Φ b‖ + k * (‖a - b‖ + ‖Φ a - Φ b‖) := by
      calc ‖a - b‖ ≤ ‖Φ a - Φ b‖
            + ‖τ • (u ((1 / 2 : ℝ) • (a + Φ a)) - u ((1 / 2 : ℝ) • (b + Φ b)))‖ := by
            conv_lhs => rw [h1]
            exact norm_sub_le _ _
        _ ≤ ‖Φ a - Φ b‖ + k * (‖a - b‖ + ‖Φ a - Φ b‖) := by
            rw [norm_smul, Real.norm_of_nonneg hτ]
            have h5 := mul_le_mul_of_nonneg_left h2 hτ
            have h6 := mul_le_mul_of_nonneg_left h3 k0
            have e : τ * (L * (1 / 2 * ‖(a + Φ a) - (b + Φ b)‖)) = k * ‖(a + Φ a) - (b + Φ b)‖ := by
              rw [hk]; ring
            linarith
    rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith)]
    nlinarith
  refine ⟨Φ, spec, ⟨?_, ?_⟩, inv⟩
  · intro a b h
    have := inv a b
    rw [h, sub_self, norm_zero, mul_zero] at this
    exact sub_eq_zero.mp (norm_le_zero_iff.mp this)
  · intro y
    refine ⟨ContractingWith.fixedPoint _ (bw y), ((spec _ y).mp ?_).symm⟩
    set x := ContractingWith.fixedPoint _ (bw y) with hx
    have h : y + (-τ) • u ((1 / 2 : ℝ) • (y + x)) = x := (bw y).fixedPoint_isFixedPt
    rw [add_comm x y]
    conv_lhs => rw [show y = x + τ • u ((1 / 2 : ℝ) • (y + x)) by
      conv_rhs => arg 1; rw [← h]
      rw [neg_smul]; abel]
    rw [← show y = x + τ • u ((1 / 2 : ℝ) • (y + x)) by
      conv_rhs => arg 1; rw [← h]
      rw [neg_smul]; abel]

end CrestFormal.Area

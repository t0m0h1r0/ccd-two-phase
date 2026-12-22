import Mathlib.Analysis.Matrix.Order
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.DotProduct

/-! 研究 #685 の波 1、B9：一体の TR-BDF2（`γ = 2 − √2`）は、拘束の部分空間が段の間で替わると、
エネルギーが増える例が在る（原文 #482 7887000450 の (ii-T)、C 7887522690）。
質量は単位行列、粘性は `a(y, v) = yᵀ A v`。 -/

namespace CrestFormal.TrBdf2

open Matrix

variable {n : Type*} [Fintype n]

/-- 段 1（台形）：`y_γ ∈ K_γ` で、全ての `v ∈ K_γ` に `⟨y_γ − y₀, v⟩ + (γτ/2)(a(y_γ,v) + a(y₀,v)) = 0`。 -/
def Stage1 (A : Matrix n n ℝ) (Kg : Submodule ℝ (n → ℝ)) (τ : ℝ) (y0 yg : n → ℝ) : Prop :=
  yg ∈ Kg ∧ ∀ v ∈ Kg, (yg - y0) ⬝ᵥ v + (2 - √2) * τ / 2 * (yg ⬝ᵥ A *ᵥ v + y0 ⬝ᵥ A *ᵥ v) = 0

/-- 段 2（BDF2）：`y₁ ∈ K₁` で、全ての `v ∈ K₁` に
`⟨y₁ − (y_γ/(γ(2−γ)) − (1−γ)² y₀/(γ(2−γ))), v⟩ + ((1−γ)/(2−γ)) τ a(y₁,v) = 0`。 -/
def Stage2 (A : Matrix n n ℝ) (K1 : Submodule ℝ (n → ℝ)) (τ : ℝ) (y0 yg y1 : n → ℝ) : Prop :=
  y1 ∈ K1 ∧ ∀ v ∈ K1,
    (y1 - ((1 / ((2 - √2) * (2 - (2 - √2)))) • yg
          - ((1 - (2 - √2)) ^ 2 / ((2 - √2) * (2 - (2 - √2)))) • y0)) ⬝ᵥ v
      + (1 - (2 - √2)) / (2 - (2 - √2)) * τ * (y1 ⬝ᵥ A *ᵥ v) = 0

/-- B9：対称正定値の `A`、3 つの直線の部分空間、正の刻みで、2 段の解が在り、どの解も `‖y₁‖ > ‖y₀‖`。 -/
theorem energy_growth_with_moving_constraint :
    ∃ (A : Matrix (Fin 2) (Fin 2) ℝ) (K0 Kg K1 : Submodule ℝ (Fin 2 → ℝ)) (τ : ℝ) (y0 : Fin 2 → ℝ),
      A.PosDef ∧ 0 < τ ∧ y0 ∈ K0 ∧
      (∃ yg y1, Stage1 A Kg τ y0 yg ∧ Stage2 A K1 τ y0 yg y1) ∧
      ∀ yg y1, Stage1 A Kg τ y0 yg → Stage2 A K1 τ y0 yg y1 → y0 ⬝ᵥ y0 < y1 ⬝ᵥ y1 := by
  have h2 : (√2 : ℝ) * √2 = 2 := Real.mul_self_sqrt (by norm_num)
  have h1 : (1 : ℝ) < √2 := by
    rw [Real.lt_sqrt (by norm_num)]; norm_num
  have h15 : √2 < (3 / 2 : ℝ) := by
    rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have c1 : (2 - √2) * (2 + √2) / 2 = 1 := by linear_combination (-(1 / 2 : ℝ)) * h2
  have d0 : (2 - √2) * (2 - (2 - √2)) = 2 * (√2 - 1) := by linear_combination (-1 : ℝ) * h2
  have k1 : 1 / ((2 - √2) * (2 - (2 - √2))) = (√2 + 1) / 2 := by
    rw [d0, div_eq_div_iff (by linarith) two_ne_zero]
    linear_combination (-2 : ℝ) * h2
  have k3 : (1 - (2 - √2)) / (2 - (2 - √2)) * (2 + √2) = 1 := by
    rw [show (2 : ℝ) - (2 - √2) = √2 by ring, div_mul_eq_mul_div, div_eq_one_iff_eq (by positivity)]
    linear_combination h2
  set A : Matrix (Fin 2) (Fin 2) ℝ := !![101, 10; 10, 1] with hA
  set q0 : Fin 2 → ℝ := ![1, 0] with hq0
  set q1 : Fin 2 → ℝ := ![0, 1] with hq1
  have hPD : A.PosDef := by
    refine posDef_iff_dotProduct_mulVec.mpr ⟨?_, ?_⟩
    · ext i j; fin_cases i <;> fin_cases j <;> simp [A]
    · intro x hx
      have e : star x ⬝ᵥ A *ᵥ x = (10 * x 0 + x 1) ^ 2 + (x 0) ^ 2 := by
        simp [A, mulVec, dotProduct, Fin.sum_univ_two]; ring
      rw [e]
      rcases eq_or_ne (x 0) 0 with h0 | h0
      · have h1' : x 1 ≠ 0 := by
          intro h1'
          apply hx
          funext i; fin_cases i <;> simp [h0, h1']
        rw [h0]; simpa [sq_pos_iff] using h1'
      · have : 0 < (x 0) ^ 2 := sq_pos_iff.mpr h0
        linarith [sq_nonneg (10 * x 0 + x 1)]
  -- 段 1 の解は `-5 q1`
  have s1 : ∀ yg, Stage1 A (ℝ ∙ q1) (2 + √2) q0 yg → yg = (-5 : ℝ) • q1 := by
    intro yg h
    obtain ⟨s, rfl⟩ := Submodule.mem_span_singleton.mp h.1
    have e := h.2 q1 (Submodule.mem_span_singleton_self q1)
    rw [show (2 - √2) * (2 + √2) / 2 = 1 from c1] at e
    simp [A, q0, q1, mulVec, dotProduct, Fin.sum_univ_two] at e
    have : s = -5 := by linarith
    rw [this]
  -- 段 2 の解の係数
  have s2 : ∀ y1, Stage2 A (ℝ ∙ q1) (2 + √2) q0 ((-5 : ℝ) • q1) y1 →
      y1 = (-(5 * (√2 + 1) / 4)) • q1 := by
    intro y1 h
    obtain ⟨t, rfl⟩ := Submodule.mem_span_singleton.mp h.1
    have e := h.2 q1 (Submodule.mem_span_singleton_self q1)
    rw [k3, k1] at e
    simp [A, q0, q1, mulVec, dotProduct, Fin.sum_univ_two] at e
    have : t = -(5 * (√2 + 1) / 4) := by linarith
    rw [this]
  refine ⟨A, ℝ ∙ q0, ℝ ∙ q1, ℝ ∙ q1, 2 + √2, q0, hPD, by positivity,
    Submodule.mem_span_singleton_self q0, ?_, ?_⟩
  · refine ⟨(-5 : ℝ) • q1, (-(5 * (√2 + 1) / 4)) • q1, ⟨Submodule.smul_mem _ _
      (Submodule.mem_span_singleton_self q1), ?_⟩, ⟨Submodule.smul_mem _ _
      (Submodule.mem_span_singleton_self q1), ?_⟩⟩
    · intro v hv
      obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.mp hv
      rw [c1]
      simp [A, q0, q1, mulVec, dotProduct, Fin.sum_univ_two]
      ring
    · intro v hv
      obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.mp hv
      rw [k3, k1]
      simp [A, q0, q1, mulVec, dotProduct, Fin.sum_univ_two]
      ring
  · intro yg y1 h h'
    have hg := s1 yg h
    subst hg
    rw [s2 y1 h']
    simp [q0, q1, dotProduct, Fin.sum_univ_two]
    nlinarith

end CrestFormal.TrBdf2

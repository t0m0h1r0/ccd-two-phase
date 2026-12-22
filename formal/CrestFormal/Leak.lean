import Mathlib.Analysis.Matrix.Order
import Mathlib.LinearAlgebra.Matrix.DotProduct

/-! 研究 #685 の波 3、B5：漏れの下界（ノート 95 の A 節）。`G` は基底の密度の重みの Gram 行列、
`m j` はセル `j` の質量。「`λ_max(M^{-1/2} G M^{-1/2}) ≥ L`」は、上界 `∀ x, xᵀGx ≤ L xᵀMx` を通して書く。 -/

namespace CrestFormal.Leak

open Matrix

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- 第 1 の不等式：`M` に対する `G` の上界 `Lam` は、どの対角の比 `G_jj / m_j` 以上。 -/
theorem diag_ratio_le (G : Matrix n n ℝ) (m : n → ℝ) (Lam : ℝ) (j : n) (hm : 0 < m j)
    (hL : ∀ x : n → ℝ, x ⬝ᵥ G *ᵥ x ≤ Lam * (x ⬝ᵥ diagonal m *ᵥ x)) : G j j / m j ≤ Lam := by
  have h := hL (Pi.single j 1)
  simp only [mulVec_single_one, single_one_dotProduct, col_apply, diagonal_apply_eq] at h
  rwa [div_le_iff₀ hm]

/-- 第 2 の不等式：`G_jj = ρ_L A + ρ_H B`（`A = ∫_L φ_j²`、`B = ∫_H φ_j²`）、`m_j = ρ_L h` なら、
上界は `(ρ_H/ρ_L) B / h` 以上。使うのは、基底が相手の相に届く量 `B` だけ。 -/
theorem leak_lower_bound (G : Matrix n n ℝ) (m : n → ℝ) (Lam ρL ρH h A B : ℝ) (j : n)
    (hρL : 0 < ρL) (hh : 0 < h) (hA : 0 ≤ A) (hG : G j j = ρL * A + ρH * B) (hmj : m j = ρL * h)
    (hL : ∀ x : n → ℝ, x ⬝ᵥ G *ᵥ x ≤ Lam * (x ⬝ᵥ diagonal m *ᵥ x)) :
    ρH / ρL * B / h ≤ Lam := by
  have h1 := diag_ratio_le G m Lam j (hmj ▸ mul_pos hρL hh) hL
  refine le_trans ?_ h1
  rw [hG, hmj]
  have e : ρH / ρL * B / h = ρH * B / (ρL * h) := by field_simp
  rw [e]
  have : 0 ≤ ρL * A := mul_nonneg hρL.le hA
  exact div_le_div_of_nonneg_right (by linarith) (mul_pos hρL hh).le

/-- 下界が言わない事：漏れで `M` に対する比がいくら大きくても、`G` 自身の対角の尺度の後は
条件が 1 の例が在る（`G` が対角）。この下界だけからは、尺度の後の `G` の悪条件は出ない。 -/
theorem scaled_gram_can_be_identity (R : ℝ) (hR : 0 ≤ R) :
    ∃ (G : Matrix (Fin 2) (Fin 2) ℝ) (m : Fin 2 → ℝ), (∀ i, 0 < m i) ∧ G.PosSemidef ∧
      R ≤ G 0 0 / m 0 ∧ ∀ x : Fin 2 → ℝ, x ⬝ᵥ G *ᵥ x = x ⬝ᵥ diagonal (fun i => G i i) *ᵥ x := by
  refine ⟨diagonal ![R + 1, 1], 1, fun _ => one_pos, ?_, ?_, ?_⟩
  · refine PosSemidef.diagonal fun i => ?_
    fin_cases i
    · simpa using add_nonneg hR zero_le_one
    · simp
  · simp [diagonal_apply_eq]
  · intro x
    have : (fun i : Fin 2 => diagonal ![R + 1, 1] i i) = ![R + 1, 1] := by
      funext i; exact diagonal_apply_eq _ _
    rw [this]

end CrestFormal.Leak

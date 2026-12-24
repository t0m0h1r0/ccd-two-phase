import Mathlib

/-! 研究 #684（L2 の対象 5）：ノート 187 の 5.2 節の `J = −2⟨ζ, G⟩ − ‖ζ‖²`（終わりの射影が、相手の空間に入らない分 `G` と作る項）。
内積の空間と直交射影だけの式。`G` の大きさ（補題 A・補題 G）と、運びが等長である事は含まない。 -/

namespace CrestFormal.L2.SwitchJ

open scoped InnerProductSpace
open Submodule Finset

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- `J = ‖G‖² − ‖ζ + G‖²`。 -/
theorem J_eq (ζ G : E) : -2 * ⟪ζ, G⟫_ℝ - ‖ζ‖ ^ 2 = ‖G‖ ^ 2 - ‖ζ + G‖ ^ 2 := by
  rw [norm_add_sq_real]; ring

/-- (E2) なしの上界。 -/
theorem J_le (ζ G : E) : -2 * ⟪ζ, G⟫_ℝ - ‖ζ‖ ^ 2 ≤ ‖G‖ ^ 2 := by
  rw [J_eq]; linarith [sq_nonneg ‖ζ + G‖]

/-- 上の上界で等号になるのは `ζ = −G` の時だけ。 -/
theorem J_eq_iff (ζ G : E) : -2 * ⟪ζ, G⟫_ℝ - ‖ζ‖ ^ 2 = ‖G‖ ^ 2 ↔ ζ = -G := by
  rw [J_eq, sub_eq_self, sq_eq_zero_iff, norm_eq_zero, add_eq_zero_iff_eq_neg]

/-- 散逸 `‖ζ‖²` の `1 − η` 倍を左に残す形（`η ∈ (0, 1]`）。`η = ½` で `−½‖ζ‖² + 2‖G‖²`。 -/
theorem J_le_keep (ζ G : E) {η : ℝ} (hη : 0 < η) :
    -2 * ⟪ζ, G⟫_ℝ - ‖ζ‖ ^ 2 ≤ -(1 - η) * ‖ζ‖ ^ 2 + 1 / η * ‖G‖ ^ 2 := by
  have h : 0 ≤ ‖η • ζ + G‖ ^ 2 / η := by positivity
  have e : ‖η • ζ + G‖ ^ 2 / η = η * ‖ζ‖ ^ 2 + 2 * ⟪ζ, G⟫_ℝ + 1 / η * ‖G‖ ^ 2 := by
    rw [norm_add_sq_real, norm_smul, real_inner_smul_left, Real.norm_of_nonneg hη.le]
    field_simp
  linarith

/-- 5.2 節の 3 の等式。`ζ = (1 − P)(v + G₀) − G₁`、`G₁ ⊥ Z₁`、`v = 2e_m − e_n + r′_n` は任意の元。 -/
theorem J_fold (Z1 : Submodule ℝ E) [Z1.HasOrthogonalProjection] (v G0 G1 : E) (hG : G1 ∈ Z1ᗮ) :
    let ζ := (v + G0) - Z1.starProjection (v + G0) - G1;
    -2 * ⟪ζ, G1⟫_ℝ = -2 * ⟪v, G1⟫_ℝ + ‖G1‖ ^ 2 - ‖G0‖ ^ 2 + ‖G1 - G0‖ ^ 2 := by
  intro ζ
  have o : ⟪Z1.starProjection (v + G0), G1⟫_ℝ = 0 :=
    inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem _) hG
  have z : ⟪ζ, G1⟫_ℝ = ⟪v, G1⟫_ℝ + ⟪G0, G1⟫_ℝ - ‖G1‖ ^ 2 := by
    simp only [ζ]
    rw [inner_sub_left, inner_sub_left, o, inner_add_left, real_inner_self_eq_norm_sq]; ring
  rw [z, norm_sub_sq_real, real_inner_comm G0 G1]; ring

/-- 歩で足した形：2 乗の差は端だけになり、残るのは `Σ‖G_{n+1} − G_n‖²`。
「歩の終わりの `G (n+1)` が次の歩の始めの `G` と同じ元」と読む（運びが等長で、相手の取り替え `d_n` が G を替えない事。
ここでは同じ列として書いた）。 -/
theorem J_sum (Z : ℕ → Submodule ℝ E) [∀ n, (Z n).HasOrthogonalProjection] (v G : ℕ → E)
    (hG : ∀ n, G (n + 1) ∈ (Z (n + 1))ᗮ) (N : ℕ) :
    let ζ := fun n => (v n + G n) - (Z (n + 1)).starProjection (v n + G n) - G (n + 1)
    ∑ n ∈ range N, (-2 * ⟪ζ n, G (n + 1)⟫_ℝ) = -2 * ∑ n ∈ range N, ⟪v n, G (n + 1)⟫_ℝ
      + (‖G N‖ ^ 2 - ‖G 0‖ ^ 2) + ∑ n ∈ range N, ‖G (n + 1) - G n‖ ^ 2 := by
  intro ζ
  have e : ∀ n ∈ range N, -2 * ⟪ζ n, G (n + 1)⟫_ℝ
      = -2 * ⟪v n, G (n + 1)⟫_ℝ + (‖G (n + 1)‖ ^ 2 - ‖G n‖ ^ 2) + ‖G (n + 1) - G n‖ ^ 2 := by
    intro n _
    have := J_fold (Z (n + 1)) (v n) (G n) (G (n + 1)) (hG n)
    simp only [ζ]
    linarith
  rw [sum_congr rfl e, sum_add_distrib, sum_add_distrib, ← mul_sum,
    sum_range_sub (fun n => ‖G n‖ ^ 2)]

/-- 仮定は空でない：`Z₁ = ⊥` ならどの `G₁` でもよい（`G₁ ≠ 0` の例が在る）。 -/
theorem nonvacuous : ∃ G1 : ℝ, G1 ∈ (⊥ : Submodule ℝ ℝ)ᗮ ∧ G1 ≠ 0 := ⟨1, by simp, one_ne_zero⟩

end CrestFormal.L2.SwitchJ

import Mathlib.Analysis.Matrix.Order
import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-! 研究 #685 の波 3、B2：読み `W` と質量の条件（`design/640_sgamma7_reading_conditions.md` の定理 A・B の芯）。
`vol` は体積、`ξ` は位置、`one = 1`。(R1) `W 1 = vol`、(R3) `W ξ = vol∘ξ`、(R2) `M 1 = Wᵀ 1`、(R2′) `M ξ = Wᵀ ξ`。 -/

namespace CrestFormal.Reading

open Matrix

variable {n k : Type*} [Fintype n] [Fintype k]

/-- (R1)(R3) と、対称な質量の (R2′) から、`C = M − diag vol` は `ξᵀ C ξ = 0` を満たす。 -/
theorem quad_defect_zero [DecidableEq n] (W M : Matrix n n ℝ) (vol ξ : n → ℝ)
    (h3 : W *ᵥ ξ = fun i => vol i * ξ i) (h2' : M *ᵥ ξ = Wᵀ *ᵥ ξ) :
    ξ ⬝ᵥ (M - diagonal vol) *ᵥ ξ = 0 := by
  have h : ξ ⬝ᵥ M *ᵥ ξ = ξ ⬝ᵥ (W *ᵥ ξ) := by
    rw [h2', dotProduct_mulVec, vecMul_transpose, dotProduct_comm]
  have hd : diagonal vol *ᵥ ξ = W *ᵥ ξ := by
    rw [h3]; funext i; rw [mulVec_diagonal]
  rw [sub_mulVec, dotProduct_sub, h, hd, sub_self]

/-- 端の分け：`C = C_L + C_R`（対称）で、端ごとに `1ᵀC1 = 0`・`1ᵀCξ = ∓1/24` なら、`ξᵀCξ` は
端の位置の差 `(x_R − x_L)/12` と、端からの距離だけの数の和。塊の長さに比例する項は消えない。 -/
theorem length_term (CL CR : Matrix n n ℝ) (ξ one : n → ℝ) (xL xR : ℝ) (hL : CLᵀ = CL) (hR : CRᵀ = CR)
    (aL : one ⬝ᵥ CL *ᵥ one = 0) (bL : one ⬝ᵥ CL *ᵥ ξ = -(1 / 24))
    (aR : one ⬝ᵥ CR *ᵥ one = 0) (bR : one ⬝ᵥ CR *ᵥ ξ = 1 / 24) :
    ξ ⬝ᵥ (CL + CR) *ᵥ ξ
      = (xR - xL) / 12 + (ξ - xL • one) ⬝ᵥ CL *ᵥ (ξ - xL • one)
        + (ξ - xR • one) ⬝ᵥ CR *ᵥ (ξ - xR • one) := by
  have expand : ∀ (C : Matrix n n ℝ), Cᵀ = C → ∀ x : ℝ,
      (ξ - x • one) ⬝ᵥ C *ᵥ (ξ - x • one)
        = ξ ⬝ᵥ C *ᵥ ξ - 2 * x * (one ⬝ᵥ C *ᵥ ξ) + x ^ 2 * (one ⬝ᵥ C *ᵥ one) := by
    intro C hC x
    have s : ξ ⬝ᵥ C *ᵥ one = one ⬝ᵥ C *ᵥ ξ := by
      rw [dotProduct_mulVec, ← mulVec_transpose, hC, dotProduct_comm]
    simp only [mulVec_sub, mulVec_smul, dotProduct_sub, sub_dotProduct, dotProduct_smul,
      smul_dotProduct, smul_eq_mul, s]
    ring
  rw [expand CL hL xL, expand CR hR xR, add_mulVec, dotProduct_add, aL, bL, aR, bR]
  ring

/-- **局所性（端ごとに分かれる事）を外すと、両立する**：`XᵀY` が対称で `XᵀX` が正則なら、`M X = Y` を満たす
対称な `M` が在る。`X = [1, ξ]`・`Y = Wᵀ X` に当てると、(R2)(R2′) を同時に満たす対称な質量（局所とは限らない）。 -/
theorem exists_symmetric_with [DecidableEq k] (X Y : Matrix n k ℝ) (hXY : (Xᵀ * Y)ᵀ = Xᵀ * Y)
    (hdet : IsUnit (Xᵀ * X).det) : ∃ M : Matrix n n ℝ, Mᵀ = M ∧ M * X = Y := by
  set G : Matrix k k ℝ := (Xᵀ * X)⁻¹ with hG
  have hGT : Gᵀ = G := by rw [hG, transpose_nonsing_inv, transpose_mul, transpose_transpose]
  have hGX : G * (Xᵀ * X) = 1 := nonsing_inv_mul _ hdet
  have hYX : Yᵀ * X = Xᵀ * Y := by
    have := hXY; rwa [transpose_mul, transpose_transpose] at this
  refine ⟨Y * G * Xᵀ + X * G * Yᵀ - X * G * (Xᵀ * Y) * G * Xᵀ, ?_, ?_⟩
  · have hc : (X * G * (Xᵀ * Y) * G * Xᵀ)ᵀ = X * G * (Xᵀ * Y) * G * Xᵀ := by
      simp only [transpose_mul, transpose_transpose, hGT, Matrix.mul_assoc]
      rw [← Matrix.mul_assoc Yᵀ, hYX, Matrix.mul_assoc]
    rw [transpose_sub, transpose_add, hc]
    simp only [transpose_mul, transpose_transpose, hGT, Matrix.mul_assoc]
    rw [add_comm]
  · have e1 : Y * G * Xᵀ * X = Y := by
      rw [Matrix.mul_assoc, Matrix.mul_assoc, hGX, Matrix.mul_one]
    have e2 : X * G * Yᵀ * X = X * G * (Xᵀ * Y) := by
      rw [Matrix.mul_assoc, hYX]
    have e3 : X * G * (Xᵀ * Y) * G * Xᵀ * X = X * G * (Xᵀ * Y) := by
      rw [Matrix.mul_assoc _ Xᵀ X, Matrix.mul_assoc _ G, hGX, Matrix.mul_one]
    rw [Matrix.sub_mul, Matrix.add_mul, e1, e2, e3, add_sub_cancel_right]

/-- (R1)(R3) が在れば、`X = [1, ξ]` の列で `XᵀWᵀX` は対称（上の定理の仮定は自動）。 -/
theorem moments_compatible (W : Matrix n n ℝ) (vol ξ one : n → ℝ) (hone : ∀ i, one i = 1)
    (h1 : W *ᵥ one = vol) (h3 : W *ᵥ ξ = fun i => vol i * ξ i) :
    one ⬝ᵥ Wᵀ *ᵥ ξ = ξ ⬝ᵥ Wᵀ *ᵥ one := by
  have a : one ⬝ᵥ Wᵀ *ᵥ ξ = (W *ᵥ one) ⬝ᵥ ξ := by
    rw [dotProduct_mulVec, vecMul_transpose]
  have b : ξ ⬝ᵥ Wᵀ *ᵥ one = (W *ᵥ ξ) ⬝ᵥ one := by
    rw [dotProduct_mulVec, vecMul_transpose]
  rw [a, b, h1, h3]
  simp [dotProduct, hone]


/-- 定理 A の芯：行が `ξ` を消し（(R3) の差）、端を含む行の和が、内部の流束 `g`（`g·ξ = 1`）と端の欠け `e` の
和なら、`e·ξ = −1`（欠けは 0 でない：質量を体積のままにはできない）。 -/
theorem end_defect (Δ : Matrix n n ℝ) (S : Finset n) (g e ξ : n → ℝ) (hΔ : Δ *ᵥ ξ = 0)
    (hsum : ∀ j, ∑ i ∈ S, Δ i j = g j + e j) (hg : g ⬝ᵥ ξ = 1) : e ⬝ᵥ ξ = -1 := by
  have h : ∑ i ∈ S, (Δ *ᵥ ξ) i = 0 := by simp [hΔ]
  have h' : ∑ i ∈ S, (Δ *ᵥ ξ) i = (g + e) ⬝ᵥ ξ := by
    simp only [mulVec, dotProduct]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [← Finset.sum_mul, hsum]
    rfl
  rw [h', add_dotProduct, hg] at h
  linarith

/-- 端のモーメントは仮定に置かず導く：`K = W − diag vol`（`K 1 = 0`・`K ξ = 0`）、左の端を含む行の集まり `S`、
内部の流束 `g`（`g·1 = 0`・`g·ξ = 1`、1/24 の倍率）。左の欠け `e = Σ_{i∈S} K_i − g/24` は
`e·1 = 0`・`e·ξ = −1/24`。右の欠け `Kᵀ1 − e` は `0` と `+1/24`。局所性は使わない。 -/
theorem end_moments (K : Matrix n n ℝ) (S : Finset n) (g ξ one : n → ℝ) (hone : ∀ i, one i = 1)
    (h1 : K *ᵥ one = 0) (h3 : K *ᵥ ξ = 0) (g1 : g ⬝ᵥ one = 0) (gξ : g ⬝ᵥ ξ = 1)
    (e : n → ℝ) (he : ∀ j, e j = ∑ i ∈ S, K i j - g j / 24) :
    e ⬝ᵥ one = 0 ∧ e ⬝ᵥ ξ = -(1 / 24) ∧
      (Kᵀ *ᵥ one - e) ⬝ᵥ one = 0 ∧ (Kᵀ *ᵥ one - e) ⬝ᵥ ξ = 1 / 24 := by
  have part : ∀ x : n → ℝ, K *ᵥ x = 0 → e ⬝ᵥ x = -(g ⬝ᵥ x / 24) := by
    intro x hx
    have h : ∑ i ∈ S, (K *ᵥ x) i = 0 := by simp [hx]
    have h' : ∑ i ∈ S, (K *ᵥ x) i = ∑ j, (∑ i ∈ S, K i j) * x j := by
      simp only [mulVec, dotProduct]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun j _ => (Finset.sum_mul _ _ _).symm
    have : e ⬝ᵥ x = (∑ j, (∑ i ∈ S, K i j) * x j) - g ⬝ᵥ x / 24 := by
      simp only [dotProduct, he]
      rw [Finset.sum_div, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ => by ring
    rw [this, ← h', h]
    ring
  have tot : ∀ x : n → ℝ, K *ᵥ x = 0 → (Kᵀ *ᵥ one) ⬝ᵥ x = 0 := by
    intro x hx
    rw [mulVec_transpose, ← dotProduct_mulVec, hx, dotProduct_zero]
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [part one h1, g1]; ring
  · rw [part ξ h3, gξ]
  · rw [sub_dotProduct, tot one h1, part one h1, g1]; ring
  · rw [sub_dotProduct, tot ξ h3, part ξ h3, gξ]; ring

/-- 有限の台（局所）の形の定理 B：対称な `C = C_L + C_R + R`（`R` は端に分けられない残り）で、
`C_E 1 = e_E`（上の欠け）。`ξᵀCξ = 0`（上の `quad_defect_zero`）なら、塊の長さは端の数と残りの上界で押さえられる。
指数の減衰の CCD の読みに当てるには、残り `η` の上界を別に示す必要が在る（ここでは示していない）。 -/
theorem length_bounded (CL CR Rm : Matrix n n ℝ) (ξ one : n → ℝ) (xL xR BL BR η : ℝ)
    (hL : CLᵀ = CL) (hR : CRᵀ = CR)
    (aL : one ⬝ᵥ CL *ᵥ one = 0) (bL : one ⬝ᵥ CL *ᵥ ξ = -(1 / 24))
    (aR : one ⬝ᵥ CR *ᵥ one = 0) (bR : one ⬝ᵥ CR *ᵥ ξ = 1 / 24)
    (hBL : |(ξ - xL • one) ⬝ᵥ CL *ᵥ (ξ - xL • one)| ≤ BL)
    (hBR : |(ξ - xR • one) ⬝ᵥ CR *ᵥ (ξ - xR • one)| ≤ BR)
    (hRm : |ξ ⬝ᵥ Rm *ᵥ ξ| ≤ η) (h0 : ξ ⬝ᵥ (CL + CR + Rm) *ᵥ ξ = 0) :
    (xR - xL) / 12 ≤ BL + BR + η := by
  have h := length_term CL CR ξ one xL xR hL hR aL bL aR bR
  rw [add_mulVec, dotProduct_add, h] at h0
  have a1 := (abs_le.mp hBL).1
  have a2 := (abs_le.mp hBR).1
  have a3 := (abs_le.mp hRm).1
  linarith

end CrestFormal.Reading

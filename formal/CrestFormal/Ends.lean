import CrestFormal.Reading

/-! 研究 #685 の B2 の足し 2 本（B 7956452253・E 7956444215）：定理 A と定理 B を、(R1)(R3)・(R2)(R2′)・
局所性から 1 本で出す。`K = W − diag vol`。内部の読み (R6) は、分け目の面の流束 `g`（`g·1 = 0`・`g·ξ = 1`）
として入る。局所性 (R4) は、左右の欠けの台が重ならない有限の台の形（CCD の指数の裾には当てていない）。 -/

namespace CrestFormal.Ends

open Matrix CrestFormal.Reading

variable {n : Type*} [Fintype n]

/-- 定理 A：左の欠け `e` と右の欠け `Kᵀ1 − e` の台が重ならなければ、`Kᵀ1 = 0`（質量 ＝ 体積で (R2)）は
成らない。 -/
theorem theorem_A (K : Matrix n n ℝ) (S L : Finset n) (g ξ one : n → ℝ) (hone : ∀ i, one i = 1)
    (h1 : K *ᵥ one = 0) (h3 : K *ᵥ ξ = 0) (g1 : g ⬝ᵥ one = 0) (gξ : g ⬝ᵥ ξ = 1)
    (e : n → ℝ) (he : ∀ j, e j = ∑ i ∈ S, K i j - g j / 24)
    (hL : ∀ j, j ∉ L → e j = 0) (hR : ∀ j, j ∈ L → (Kᵀ *ᵥ one - e) j = 0) :
    Kᵀ *ᵥ one ≠ 0 := by
  intro h
  have he0 : e = 0 := by
    funext j
    by_cases hj : j ∈ L
    · have := hR j hj
      rw [h] at this
      simpa using this
    · exact hL j hj
  have := (end_moments K S g ξ one hone h1 h3 g1 gξ e he).2.1
  rw [he0, zero_dotProduct] at this
  norm_num at this

/-- 定理 B（有限の台）：(R2) `Kᵀ1 = C1`・(R2′) `Kᵀξ = Cξ`、対称な `C = C_L + C_R` が端ごとに
`C_L 1 = e`・`C_R 1 = Kᵀ1 − e` と分かれるなら、塊の長さ `/12` は、端からの距離の 2 次形式の上界で
押さえられる。よって十分に長い塊では、この仮定は両立しない。端のモーメントは仮定に置かない。 -/
theorem theorem_B (K CL CR : Matrix n n ℝ) (S : Finset n) (g ξ one : n → ℝ) (xL xR BL BR : ℝ)
    (hone : ∀ i, one i = 1) (h1 : K *ᵥ one = 0) (h3 : K *ᵥ ξ = 0) (g1 : g ⬝ᵥ one = 0)
    (gξ : g ⬝ᵥ ξ = 1) (e : n → ℝ) (he : ∀ j, e j = ∑ i ∈ S, K i j - g j / 24)
    (hL : CLᵀ = CL) (hR : CRᵀ = CR)
    (eL : CL *ᵥ one = e) (eR : CR *ᵥ one = Kᵀ *ᵥ one - e)
    (hR2' : Kᵀ *ᵥ ξ = (CL + CR) *ᵥ ξ)
    (hBL : |(ξ - xL • one) ⬝ᵥ CL *ᵥ (ξ - xL • one)| ≤ BL)
    (hBR : |(ξ - xR • one) ⬝ᵥ CR *ᵥ (ξ - xR • one)| ≤ BR) :
    (xR - xL) / 12 ≤ BL + BR := by
  have m := end_moments K S g ξ one hone h1 h3 g1 gξ e he
  have sym : ∀ (C : Matrix n n ℝ), Cᵀ = C → ∀ y : n → ℝ, one ⬝ᵥ C *ᵥ y = (C *ᵥ one) ⬝ᵥ y := by
    intro C hC y
    rw [dotProduct_mulVec, ← mulVec_transpose, hC]
  have aL : one ⬝ᵥ CL *ᵥ one = 0 := by rw [sym CL hL, eL, m.1]
  have bL : one ⬝ᵥ CL *ᵥ ξ = -(1 / 24) := by rw [sym CL hL, eL, m.2.1]
  have aR : one ⬝ᵥ CR *ᵥ one = 0 := by rw [sym CR hR, eR, m.2.2.1]
  have bR : one ⬝ᵥ CR *ᵥ ξ = 1 / 24 := by rw [sym CR hR, eR, m.2.2.2]
  have h0 : ξ ⬝ᵥ (CL + CR) *ᵥ ξ = 0 := by
    rw [← hR2', dotProduct_mulVec, vecMul_transpose, h3, zero_dotProduct]
  have h := length_term CL CR ξ one xL xR hL hR aL bL aR bR
  rw [h0] at h
  have a1 := (abs_le.mp hBL).1
  have a2 := (abs_le.mp hBR).1
  linarith

end CrestFormal.Ends

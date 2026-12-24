import Mathlib.Analysis.InnerProductSpace.Orthonormal
import Mathlib.Analysis.InnerProductSpace.PiL2

/-! 研究 #684（対象 6。原文 D10 8023431554 の定理 5・系 1）：密度の重みの射影が落とす分 `1 − P` のノルムの厳密な式。
CS 分解した後の形で書く：法空間の正規直交基底は `q_i = (c_i a_i, s_i b_i)`（`a`・`b` は相ごとの正規直交の組、`c_i² + s_i² = 1`）。
CS 分解が在る事（線形代数の標準の事実）と、`‖P‖ = ‖1 − P‖`（斜めの射影の標準の事実）は、ここでは証明していない。
`r = ρ_H/ρ_L`、ノルムの重みは軽い相 1・重い相 W。`c_i` が下から抑わる事は含まない。 -/

namespace CrestFormal.L1.Angle

open scoped InnerProductSpace

variable {L H ι : Type*} [NormedAddCommGroup L] [InnerProductSpace ℝ L] [NormedAddCommGroup H] [InnerProductSpace ℝ H]
  [Fintype ι]

/-- `⟨q_i, v⟩ = c_i⟨a_i, v_L⟩ + s_i⟨b_i, v_H⟩`。 -/
noncomputable def coef (a : ι → L) (b : ι → H) (c s : ι → ℝ) (vL : L) (vH : H) (i : ι) : ℝ :=
  c i * ⟪a i, vL⟫_ℝ + s i * ⟪b i, vH⟫_ℝ

/-- 落とす分の軽い相の成分。 -/
noncomputable def dropL (a : ι → L) (b : ι → H) (c s : ι → ℝ) (r : ℝ) (vL : L) (vH : H) : L :=
  ∑ i, (coef a b c s vL vH i / (c i ^ 2 * r + s i ^ 2) * (c i * r)) • a i

/-- 落とす分の重い相の成分。 -/
noncomputable def dropH (a : ι → L) (b : ι → H) (c s : ι → ℝ) (r : ℝ) (vL : L) (vH : H) : H :=
  ∑ i, (coef a b c s vL vH i / (c i ^ 2 * r + s i ^ 2) * s i) • b i

theorem denom_pos {c s r : ℝ} (hr : 0 < r) (h : c ^ 2 + s ^ 2 = 1) : 0 < c ^ 2 * r + s ^ 2 := by
  rcases eq_or_ne c 0 with rfl | hc
  · have : s ^ 2 = 1 := by simpa using h
    rw [this]; norm_num
  · have := pow_pos (abs_pos.mpr hc) 2
    rw [sq_abs] at this
    positivity

variable {a : ι → L} {b : ι → H} (ha : Orthonormal ℝ a) (hb : Orthonormal ℝ b) (c s : ι → ℝ)
  (hcs : ∀ i, c i ^ 2 + s i ^ 2 = 1) (r : ℝ) (hr : 0 < r)

include ha hb hcs hr in
/-- 落とした残り `v − (1−P)v` は、全ての `q_i` に直交する（拘束を満たす）。落とす分は `D⁻¹q_i` の和なので、
これが密度の内積での直交射影の `1 − P`。 -/
theorem rest_orthogonal (vL : L) (vH : H) (j : ι) :
    coef a b c s (vL - dropL a b c s r vL vH) (vH - dropH a b c s r vL vH) j = 0 := by
  have h1 : ⟪a j, dropL a b c s r vL vH⟫_ℝ = coef a b c s vL vH j / (c j ^ 2 * r + s j ^ 2) * (c j * r) :=
    ha.inner_right_fintype _ j
  have h2 : ⟪b j, dropH a b c s r vL vH⟫_ℝ = coef a b c s vL vH j / (c j ^ 2 * r + s j ^ 2) * s j :=
    hb.inner_right_fintype _ j
  have d := (denom_pos hr (hcs j)).ne'
  have e : coef a b c s (vL - dropL a b c s r vL vH) (vH - dropH a b c s r vL vH) j
      = coef a b c s vL vH j - (c j * ⟪a j, dropL a b c s r vL vH⟫_ℝ + s j * ⟪b j, dropH a b c s r vL vH⟫_ℝ) := by
    rw [coef, inner_sub_right, inner_sub_right, coef]; ring
  rw [e, h1, h2]
  field_simp
  ring

/-- 1 つの角の、ノルムの 2 乗：`K² = (c²r² + W s²)(c² + s²/W)/(c²r + s²)²`。 -/
noncomputable def K2 (c s r W : ℝ) : ℝ := (c ^ 2 * r ^ 2 + W * s ^ 2) * (c ^ 2 + s ^ 2 / W) / (c ^ 2 * r + s ^ 2) ^ 2

theorem norm_sum_sq {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {e : ι → E} (he : Orthonormal ℝ e)
    (x : ι → ℝ) : ‖∑ i, x i • e i‖ ^ 2 = ∑ i, x i ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, he.inner_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [conj_trivial, sq]

include ha hb hcs hr in
/-- **定理 5（上界）**：全ての角で `K_i² ≤ M` なら `‖(1−P)v‖²_W ≤ M‖v‖²_W`。 -/
theorem drop_le (W M : ℝ) (hW : 0 < W) (hM : ∀ i, K2 (c i) (s i) r W ≤ M) (hM0 : 0 ≤ M) (vL : L) (vH : H) :
    ‖dropL a b c s r vL vH‖ ^ 2 + W * ‖dropH a b c s r vL vH‖ ^ 2 ≤ M * (‖vL‖ ^ 2 + W * ‖vH‖ ^ 2) := by
  rw [dropL, dropH, norm_sum_sq ha, norm_sum_sq hb, Finset.mul_sum, ← Finset.sum_add_distrib]
  have bL : ∑ i, ⟪a i, vL⟫_ℝ ^ 2 ≤ ‖vL‖ ^ 2 := by
    simpa only [Real.norm_eq_abs, sq_abs] using ha.sum_inner_products_le vL (s := Finset.univ)
  have bH : ∑ i, ⟪b i, vH⟫_ℝ ^ 2 ≤ ‖vH‖ ^ 2 := by
    simpa only [Real.norm_eq_abs, sq_abs] using hb.sum_inner_products_le vH (s := Finset.univ)
  have one : ∀ i, (coef a b c s vL vH i / (c i ^ 2 * r + s i ^ 2) * (c i * r)) ^ 2
      + W * (coef a b c s vL vH i / (c i ^ 2 * r + s i ^ 2) * s i) ^ 2
      ≤ M * (⟪a i, vL⟫_ℝ ^ 2 + W * ⟪b i, vH⟫_ℝ ^ 2) := by
    intro i
    set x := ⟪a i, vL⟫_ℝ
    set y := ⟪b i, vH⟫_ℝ
    have d := denom_pos hr (hcs i)
    have cs : (c i * x + s i * y) ^ 2 ≤ (c i ^ 2 + s i ^ 2 / W) * (x ^ 2 + W * y ^ 2) := by
      have : (c i ^ 2 + s i ^ 2 / W) * (x ^ 2 + W * y ^ 2) - (c i * x + s i * y) ^ 2
          = (c i * y * W - s i * x) ^ 2 / W := by field_simp; ring
      have := div_nonneg (sq_nonneg (c i * y * W - s i * x)) hW.le
      linarith
    have e : (coef a b c s vL vH i / (c i ^ 2 * r + s i ^ 2) * (c i * r)) ^ 2
        + W * (coef a b c s vL vH i / (c i ^ 2 * r + s i ^ 2) * s i) ^ 2
        = (c i ^ 2 * r ^ 2 + W * s i ^ 2) / (c i ^ 2 * r + s i ^ 2) ^ 2 * (c i * x + s i * y) ^ 2 := by
      rw [coef]; field_simp; ring
    rw [e]
    have q0 : 0 ≤ (c i ^ 2 * r ^ 2 + W * s i ^ 2) / (c i ^ 2 * r + s i ^ 2) ^ 2 := by positivity
    calc _ ≤ (c i ^ 2 * r ^ 2 + W * s i ^ 2) / (c i ^ 2 * r + s i ^ 2) ^ 2
          * ((c i ^ 2 + s i ^ 2 / W) * (x ^ 2 + W * y ^ 2)) := mul_le_mul_of_nonneg_left cs q0
      _ = K2 (c i) (s i) r W * (x ^ 2 + W * y ^ 2) := by rw [K2]; ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (hM i) (by positivity)
  refine le_trans (Finset.sum_le_sum fun i _ => one i) ?_
  rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum]
  exact mul_le_mul_of_nonneg_left (add_le_add bL (mul_le_mul_of_nonneg_left bH hW.le)) hM0

include ha hb hcs hr in
/-- **定理 5（着く）**：角 i の場 `v = (c_i a_i, (s_i/W) b_i)` は 0 でなく、`‖(1−P)v‖²_W = K_i²‖v‖²_W`。
上と合わせて `‖1 − P‖_W = max_i K_i`。 -/
theorem drop_attained [DecidableEq ι] (W : ℝ) (hW : 0 < W) (i : ι) :
    0 < ‖c i • a i‖ ^ 2 + W * ‖(s i / W) • b i‖ ^ 2 ∧
    ‖dropL a b c s r (c i • a i) ((s i / W) • b i)‖ ^ 2 + W * ‖dropH a b c s r (c i • a i) ((s i / W) • b i)‖ ^ 2
      = K2 (c i) (s i) r W * (‖c i • a i‖ ^ 2 + W * ‖(s i / W) • b i‖ ^ 2) := by
  have d := denom_pos hr (hcs i)
  have nv : ‖c i • a i‖ ^ 2 + W * ‖(s i / W) • b i‖ ^ 2 = c i ^ 2 + s i ^ 2 / W := by
    rw [norm_smul, norm_smul, ha.1, hb.1, mul_one, mul_one, Real.norm_eq_abs, Real.norm_eq_abs, sq_abs, sq_abs]
    field_simp
  have co : ∀ j, coef a b c s (c i • a i) ((s i / W) • b i) j = if j = i then c i ^ 2 + s i ^ 2 / W else 0 := by
    intro j
    rw [coef, real_inner_smul_right, real_inner_smul_right, orthonormal_iff_ite.mp ha, orthonormal_iff_ite.mp hb]
    split_ifs with h
    · subst h; ring
    · ring
  refine ⟨?_, ?_⟩
  · rw [nv]
    have := denom_pos (inv_pos.mpr hW) (show s i ^ 2 + c i ^ 2 = 1 by rw [add_comm]; exact hcs i)
    rw [div_eq_mul_inv]; linarith
  · rw [dropL, dropH, norm_sum_sq ha, norm_sum_sq hb, nv, Finset.sum_eq_single i, Finset.sum_eq_single i, co,
      ite_eq_left rfl, K2]
    · field_simp
    · intro j _ hj; rw [co, ite_eq_right hj]; ring
    · intro h; exact absurd (Finset.mem_univ i) h
    · intro j _ hj; rw [co, ite_eq_right hj]; ring
    · intro h; exact absurd (Finset.mem_univ i) h

/-- 系 1（重みなし、W = 1）：`r ≥ 1`・`c² + s² = 1`・`c ≠ 0` なら `K² ≤ 1/c²`。 -/
theorem K2_one_le (c s r : ℝ) (hr : 1 ≤ r) (h : c ^ 2 + s ^ 2 = 1) (hc : c ≠ 0) : K2 c s r 1 ≤ 1 / c ^ 2 := by
  have d := denom_pos (by linarith : 0 < r) h
  have c0 : 0 < c ^ 2 := by positivity
  rw [K2, div_one, h, mul_one, one_mul, div_le_div_iff₀ (by positivity) c0]
  have hs : s ^ 2 = 1 - c ^ 2 := by linarith
  have s0 := sq_nonneg s
  rw [hs] at s0 ⊢
  -- 差 = (1 − c²)(2c²r + 1 − c² − c²)
  have : 1 * (c ^ 2 * r + (1 - c ^ 2)) ^ 2 - (c ^ 2 * r ^ 2 + (1 - c ^ 2)) * c ^ 2
      = (1 - c ^ 2) * (2 * c ^ 2 * (r - 1) + 1) := by ring
  have := mul_nonneg s0 (by nlinarith [mul_nonneg c0.le (by linarith : 0 ≤ r - 1)] :
    0 ≤ 2 * c ^ 2 * (r - 1) + 1)
  linarith

/-- 系 1：`c = 0`（重い相が全部受け持つ）の角では、ちょうど 1。 -/
theorem K2_one_zero (s r : ℝ) (h : s ^ 2 = 1) : K2 0 s r 1 = 1 := by
  simp [K2, h]

/-- 重み `W = r` では、どの角でもちょうど 1（密度の内積の直交射影）。 -/
theorem K2_density (c s r : ℝ) (hr : 0 < r) (h : c ^ 2 + s ^ 2 = 1) : K2 c s r r = 1 := by
  have d := (denom_pos hr h).ne'
  rw [K2, div_eq_one_iff_eq (pow_ne_zero 2 d)]
  field_simp

end CrestFormal.L1.Angle

import CrestFormal.CcdSpace
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Data.Nat.Factorial.Basic

/-! 研究 #685 の (12)〜(14)（B 7970751955）：周期・等間隔の CCD の内部の 2 行の収束。
`g = h f′`、`q = h² f″`。定数は緩い（最良ではない）。 -/

namespace CrestFormal.CcdConv

open CrestFormal.CcdSpace Finset

variable {n : ℕ}

/-! ### (12) 逆作用素の上界 -/

/-- 対角が勝つ周期の式の最大値の上界。 -/
theorem dominant_bound [NeZero n] (x s : ZMod n → ℝ) (d a b B : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 2 * a + 2 * b < d)
    (h : ∀ i, d * x i + a * (x (i + 1) + x (i - 1)) + b * (x (i + 2) + x (i - 2)) = s i)
    (hs : ∀ i, |s i| ≤ B) : ∀ i, |x i| ≤ B / (d - 2 * a - 2 * b) := by
  obtain ⟨m, _, hm⟩ := Finset.exists_max_image Finset.univ (fun i => |x i|)
    ⟨(0 : ZMod n), Finset.mem_univ _⟩
  have hle : ∀ i, |x i| ≤ |x m| := fun i => hm i (Finset.mem_univ _)
  have hd0 : 0 ≤ d := by linarith
  have h1 : d * |x m| ≤ B + (2 * a + 2 * b) * |x m| := by
    have e : d * x m = s m - (a * (x (m + 1) + x (m - 1)) + b * (x (m + 2) + x (m - 2))) := by
      linarith [h m]
    calc d * |x m| = |d * x m| := by rw [abs_mul, abs_of_nonneg hd0]
      _ ≤ |s m| + |a * (x (m + 1) + x (m - 1)) + b * (x (m + 2) + x (m - 2))| := by
          rw [e]; exact abs_sub _ _
      _ ≤ B + (a * (|x m| + |x m|) + b * (|x m| + |x m|)) := by
          refine add_le_add (hs m) (le_trans (abs_add_le _ _) (add_le_add ?_ ?_))
          · rw [abs_mul, abs_of_nonneg ha]
            exact mul_le_mul_of_nonneg_left (le_trans (abs_add_le _ _) (add_le_add (hle _) (hle _))) ha
          · rw [abs_mul, abs_of_nonneg hb]
            exact mul_le_mul_of_nonneg_left (le_trans (abs_add_le _ _) (add_le_add (hle _) (hle _))) hb
      _ = B + (2 * a + 2 * b) * |x m| := by ring
  intro i
  rw [le_div_iff₀ (by linarith)]
  have : |x i| * (d - 2 * a - 2 * b) ≤ |x m| * (d - 2 * a - 2 * b) :=
    mul_le_mul_of_nonneg_right (hle i) (by linarith)
  nlinarith

/-- 2 行の左辺（値の項は除く）が残り `r1・r2` の時の上界。`D` は `r1` の 2 つ隣の差の上界。 -/
theorem inverse_bound [NeZero n] (g q r1 r2 : ZMod n → ℝ) (R1 R2 D : ℝ)
    (h1 : ∀ i, 7 / 16 * (g (i - 1) + g (i + 1)) + g i - 1 / 16 * (q (i + 1) - q (i - 1)) = r1 i)
    (h2 : ∀ i, -(1 / 8) * (q (i - 1) + q (i + 1)) + q i + 9 / 8 * (g (i + 1) - g (i - 1)) = r2 i)
    (b1 : ∀ i, |r1 i| ≤ R1) (b2 : ∀ i, |r2 i| ≤ R2) (bD : ∀ i, |r1 (i + 1) - r1 (i - 1)| ≤ D) :
    (∀ i, |g i| ≤ (40 / 3) * R1 + (4 / 3) * R2) ∧ (∀ i, |q i| ≤ 12 * D + 20 * R2) := by
  have s : ∀ i : ZMod n, i - 1 - 1 = i - 2 ∧ i - 1 + 1 = i ∧ i + 1 - 1 = i ∧ i + 1 + 1 = i + 2 := by
    intro i; refine ⟨?_, ?_, ?_, ?_⟩ <;> ring
  have key : ∀ i,
      48 * g i + 20 * (g (i + 1) + g (i - 1)) + 1 * (g (i + 2) + g (i - 2))
          = 64 * r1 i - 8 * (r1 (i - 1) + r1 (i + 1)) - 4 * r2 (i - 1) + 4 * r2 (i + 1) ∧
        48 * q i + 20 * (q (i + 1) + q (i - 1)) + 1 * (q (i + 2) + q (i - 2))
          = 64 * r2 i + 28 * (r2 (i - 1) + r2 (i + 1)) - 72 * (r1 (i + 1) - r1 (i - 1)) := by
    intro i
    obtain ⟨a, b, c, d⟩ := s i
    have x1 := h1 i; have x2 := h1 (i - 1); have x3 := h1 (i + 1)
    have y1 := h2 i; have y2 := h2 (i - 1); have y3 := h2 (i + 1)
    rw [a, b] at x2 y2; rw [c, d] at x3 y3
    constructor
    · linear_combination (64 : ℝ) * x1 - 8 * (x2 + x3) - 4 * y2 + 4 * y3
    · linear_combination (64 : ℝ) * y1 + 28 * (y2 + y3) + 72 * x2 - 72 * x3
  have R10 : 0 ≤ R1 := le_trans (abs_nonneg _) (b1 0)
  have R20 : 0 ≤ R2 := le_trans (abs_nonneg _) (b2 0)
  constructor
  · intro i
    have h := dominant_bound g _ 48 20 1 (80 * R1 + 8 * R2) (by norm_num) zero_le_one (by norm_num)
      (fun i => (key i).1) (fun j => by
        rw [abs_le]
        have p := abs_le.mp (b1 j); have pm := abs_le.mp (b1 (j - 1)); have pp := abs_le.mp (b1 (j + 1))
        have qm := abs_le.mp (b2 (j - 1)); have qp := abs_le.mp (b2 (j + 1))
        constructor <;> linarith [p.1, p.2, pm.1, pm.2, pp.1, pp.2, qm.1, qm.2, qp.1, qp.2]) i
    have e : (80 * R1 + 8 * R2) / (48 - 2 * 20 - 2 * 1) = (40 / 3) * R1 + (4 / 3) * R2 := by ring
    rwa [e] at h
  · intro i
    have h := dominant_bound q _ 48 20 1 (72 * D + 120 * R2) (by norm_num) zero_le_one (by norm_num)
      (fun i => (key i).2) (fun j => by
        rw [abs_le]
        have p := abs_le.mp (b2 j); have qm := abs_le.mp (b2 (j - 1)); have qp := abs_le.mp (b2 (j + 1))
        have d := abs_le.mp (bD j)
        constructor <;> linarith [p.1, p.2, qm.1, qm.2, qp.1, qp.2, d.1, d.2]) i
    have e : (72 * D + 120 * R2) / (48 - 2 * 20 - 2 * 1) = 12 * D + 20 * R2 := by ring
    rwa [e] at h

/-! ### (13) 打切りの上界 → 誤差 -/

/-- 厳密な jet `(G, Q)` の打切りが `T1・T2`（差 `D`）で押さえられるなら、CCD の解 `(g, q)` との差はこの上界。 -/
theorem error_of_truncation [NeZero n] (f g q G Q τ1 τ2 : ZMod n → ℝ) (T1 T2 D : ℝ)
    (h1 : Row1 f g q) (h2 : Row2 f g q)
    (e1 : ∀ i, 7 / 16 * (G (i - 1) + G (i + 1)) + G i - 1 / 16 * (Q (i + 1) - Q (i - 1))
      - 15 / 16 * (f (i + 1) - f (i - 1)) = τ1 i)
    (e2 : ∀ i, -(1 / 8) * (Q (i - 1) + Q (i + 1)) + Q i + 9 / 8 * (G (i + 1) - G (i - 1))
      - 3 * (f (i - 1) - 2 * f i + f (i + 1)) = τ2 i)
    (b1 : ∀ i, |τ1 i| ≤ T1) (b2 : ∀ i, |τ2 i| ≤ T2) (bD : ∀ i, |τ1 (i + 1) - τ1 (i - 1)| ≤ D) :
    (∀ i, |g i - G i| ≤ (40 / 3) * T1 + (4 / 3) * T2) ∧ (∀ i, |q i - Q i| ≤ 12 * D + 20 * T2) := by
  refine inverse_bound (fun i => g i - G i) (fun i => q i - Q i) (fun i => -τ1 i) (fun i => -τ2 i)
    T1 T2 D (fun i => ?_) (fun i => ?_) (fun i => by rw [abs_neg]; exact b1 i)
    (fun i => by rw [abs_neg]; exact b2 i) (fun i => ?_)
  · have a := h1 i; have b := e1 i
    linear_combination a - b
  · have a := h2 i; have b := e2 i
    linear_combination a - b
  · rw [show -τ1 (i + 1) - -τ1 (i - 1) = -(τ1 (i + 1) - τ1 (i - 1)) by ring, abs_neg]
    exact bD i

/-! ### (14) Taylor の剰余と打切り -/

section Taylor

variable (D : ℕ → ℝ → ℝ)

/-- 剰余の上界（`t ≥ 0`）。`D k` は `k` 階の導関数。 -/
theorem taylor_nonneg (N : ℕ) (hD : ∀ k < N, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (M : ℝ)
    (hM : ∀ x, |D N x| ≤ M) :
    ∀ m j, j + m = N → ∀ x t, 0 ≤ t →
      |D j (x + t) - ∑ k ∈ range m, D (j + k) x * t ^ k / (k.factorial : ℝ)|
        ≤ M * t ^ m / (m.factorial : ℝ) := by
  intro m
  induction m with
  | zero =>
    intro j hj x t _
    have : j = N := by omega
    subst this
    simpa using hM (x + t)
  | succ m ih =>
    intro j hj x t ht
    have mono : ∀ (s : ℝ) (k : ℕ),
        HasDerivAt (fun u : ℝ => u ^ (k + 1) / ((k + 1).factorial : ℝ)) (s ^ k / (k.factorial : ℝ)) s := by
      intro s k
      have h := (hasDerivAt_pow (k + 1) s).div_const ((k + 1).factorial : ℝ)
      refine h.congr_deriv ?_
      rw [Nat.factorial_succ]
      have : (k.factorial : ℝ) ≠ 0 := by positivity
      push_cast
      field_simp
    set φ : ℝ → ℝ := fun s => D j (x + s)
      - ∑ k ∈ range (m + 1), D (j + k) x * s ^ k / (k.factorial : ℝ) with hφ
    set φ' : ℝ → ℝ := fun s => D (j + 1) (x + s)
      - ∑ k ∈ range m, D (j + 1 + k) x * s ^ k / (k.factorial : ℝ) with hφ'
    have dφ : ∀ s, HasDerivAt φ (φ' s) s := by
      intro s
      have a : HasDerivAt (fun u => D j (x + u)) (D (j + 1) (x + s)) s :=
        (hD j (by omega) (x + s)).comp_const_add x s
      have b : HasDerivAt (fun u : ℝ => ∑ k ∈ range (m + 1), D (j + k) x * u ^ k / (k.factorial : ℝ))
          (∑ k ∈ range m, D (j + 1 + k) x * s ^ k / (k.factorial : ℝ)) s := by
        have e : (fun u : ℝ => ∑ k ∈ range (m + 1), D (j + k) x * u ^ k / (k.factorial : ℝ))
            = fun u => (∑ k ∈ range m, D (j + 1 + k) x * (u ^ (k + 1) / ((k + 1).factorial : ℝ)))
              + D j x := by
          funext u
          rw [sum_range_succ']
          congr 1
          · refine sum_congr rfl fun k _ => ?_
            rw [show j + (k + 1) = j + 1 + k by omega]; ring
          · simp
        rw [e]
        refine ((HasDerivAt.fun_sum (u := range m)
          (A := fun k u => D (j + 1 + k) x * (u ^ (k + 1) / ((k + 1).factorial : ℝ)))
          (A' := fun k => D (j + 1 + k) x * (s ^ k / (k.factorial : ℝ)))
          fun k _ => (mono s k).const_mul _).add_const _).congr_deriv ?_
        exact sum_congr rfl fun k _ => by rw [mul_div_assoc]
      exact a.sub b
    have bound : ∀ s ∈ Set.Ico (0 : ℝ) t, ‖φ' s‖ ≤ M * (s ^ m / (m.factorial : ℝ)) := by
      intro s hs
      have := ih (j + 1) (by omega) x s hs.1
      rw [Real.norm_eq_abs, hφ']
      rwa [mul_div_assoc] at this
    have h0 : ‖φ 0‖ ≤ M * (0 ^ (m + 1) / ((m + 1).factorial : ℝ)) := by
      have : φ 0 = 0 := by
        simp only [hφ, add_zero]
        rw [sum_range_succ']
        simp
      rw [this, norm_zero, zero_pow (Nat.succ_ne_zero m), zero_div, mul_zero]
    have key := image_norm_le_of_norm_deriv_right_le_deriv_boundary (f := φ) (f' := φ') (a := 0) (b := t)
      (B := fun s => M * (s ^ (m + 1) / ((m + 1).factorial : ℝ)))
      (B' := fun s => M * (s ^ m / (m.factorial : ℝ)))
      (fun s _ => (dφ s).continuousAt.continuousWithinAt) (fun s _ => (dφ s).hasDerivWithinAt) h0
      (fun s => (mono s m).const_mul M) bound
    have := key (Set.right_mem_Icc.mpr ht)
    rw [Real.norm_eq_abs] at this
    rwa [mul_div_assoc]

/-- 剰余の上界（どちらの向きの `t` でも）。 -/
theorem taylor_abs (N : ℕ) (hD : ∀ k < N, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (M : ℝ)
    (hM : ∀ x, |D N x| ≤ M) (m j : ℕ) (hj : j + m = N) (x t : ℝ) :
    |D j (x + t) - ∑ k ∈ range m, D (j + k) x * t ^ k / (k.factorial : ℝ)|
      ≤ M * |t| ^ m / (m.factorial : ℝ) := by
  rcases le_total 0 t with ht | ht
  · rw [abs_of_nonneg ht]; exact taylor_nonneg D N hD M hM m j hj x t ht
  · set E : ℕ → ℝ → ℝ := fun k u => (-1) ^ k * D k (-u) with hE
    have hE' : ∀ k < N, ∀ u, HasDerivAt (E k) (E (k + 1) u) u := by
      intro k hk u
      have h := ((hD k hk (-u)).comp u (hasDerivAt_neg u)).const_mul ((-1 : ℝ) ^ k)
      refine h.congr_deriv ?_
      simp only [hE, pow_succ]; ring
    have hEM : ∀ u, |E N u| ≤ M := by
      intro u; simp only [hE, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul]; exact hM _
    have h := taylor_nonneg E N hE' M hEM m j hj (-x) (-t) (by linarith)
    have e : E j (-x + -t) - ∑ k ∈ range m, E (j + k) (-x) * (-t) ^ k / (k.factorial : ℝ)
        = (-1) ^ j * (D j (x + t) - ∑ k ∈ range m, D (j + k) x * t ^ k / (k.factorial : ℝ)) := by
      simp only [hE]
      rw [mul_sub, mul_sum]
      congr 1
      · rw [show -(-x + -t) = x + t by ring]
      · refine sum_congr rfl fun k _ => ?_
        rw [neg_neg, neg_pow t, pow_add]
        have : ((-1 : ℝ) ^ k) * (-1) ^ k = 1 := by
          rw [← mul_pow]; norm_num
        linear_combination (-1 : ℝ) ^ j * D (j + k) x * t ^ k / (k.factorial : ℝ) * this
    rw [e, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul] at h
    rwa [abs_of_nonpos ht]

/-- 1 行目の打切り（点 `x`）。 -/
noncomputable def tau1 (h x : ℝ) : ℝ :=
  7 / 16 * (h * D 1 (x - h) + h * D 1 (x + h)) + h * D 1 x
    - 1 / 16 * (h ^ 2 * D 2 (x + h) - h ^ 2 * D 2 (x - h)) - 15 / 16 * (D 0 (x + h) - D 0 (x - h))

/-- 2 行目の打切り。 -/
noncomputable def tau2 (h x : ℝ) : ℝ :=
  -(1 / 8) * (h ^ 2 * D 2 (x - h) + h ^ 2 * D 2 (x + h)) + h ^ 2 * D 2 x
    + 9 / 8 * (h * D 1 (x + h) - h * D 1 (x - h)) - 3 * (D 0 (x - h) - 2 * D 0 x + D 0 (x + h))

/-- (14) 1 行目：7 階まで有界なら `|τ1| ≤ M h⁷/300`。 -/
theorem tau1_bound (hD : ∀ k < 7, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (M h x : ℝ) (hh : 0 ≤ h)
    (hM : ∀ x, |D 7 x| ≤ M) : |tau1 D h x| ≤ M * h ^ 7 / 300 := by
  have M0 : 0 ≤ M := le_trans (abs_nonneg _) (hM 0)
  have a := abs_le.mp (taylor_abs D 7 hD M hM 7 0 rfl x h)
  have b := abs_le.mp (taylor_abs D 7 hD M hM 7 0 rfl x (-h))
  have c := abs_le.mp (taylor_abs D 7 hD M hM 6 1 rfl x h)
  have d := abs_le.mp (taylor_abs D 7 hD M hM 6 1 rfl x (-h))
  have e := abs_le.mp (taylor_abs D 7 hD M hM 5 2 rfl x h)
  have f := abs_le.mp (taylor_abs D 7 hD M hM 5 2 rfl x (-h))
  simp only [sum_range_succ, sum_range_zero, abs_neg, abs_of_nonneg hh, ← sub_eq_add_neg,
    Nat.factorial] at a b c d e f
  norm_num at a b c d e f
  have c1 := mul_le_mul_of_nonneg_left c.1 hh; have c2 := mul_le_mul_of_nonneg_left c.2 hh
  have d1 := mul_le_mul_of_nonneg_left d.1 hh; have d2 := mul_le_mul_of_nonneg_left d.2 hh
  have h2 : 0 ≤ h ^ 2 := sq_nonneg h
  have e1 := mul_le_mul_of_nonneg_left e.1 h2; have e2 := mul_le_mul_of_nonneg_left e.2 h2
  have f1 := mul_le_mul_of_nonneg_left f.1 h2; have f2 := mul_le_mul_of_nonneg_left f.2 h2
  have p : 0 ≤ M * h ^ 7 := mul_nonneg M0 (pow_nonneg hh 7)
  rw [tau1, abs_le]
  constructor <;> nlinarith [a.1, a.2, b.1, b.2]

/-- (14) 2 行目：8 階まで有界なら `|τ2| ≤ M h⁸/1000`。 -/
theorem tau2_bound8 (hD : ∀ k < 8, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (M h x : ℝ) (hh : 0 ≤ h)
    (hM : ∀ x, |D 8 x| ≤ M) : |tau2 D h x| ≤ M * h ^ 8 / 1000 := by
  have M0 : 0 ≤ M := le_trans (abs_nonneg _) (hM 0)
  have a := abs_le.mp (taylor_abs D 8 hD M hM 8 0 rfl x h)
  have b := abs_le.mp (taylor_abs D 8 hD M hM 8 0 rfl x (-h))
  have c := abs_le.mp (taylor_abs D 8 hD M hM 7 1 rfl x h)
  have d := abs_le.mp (taylor_abs D 8 hD M hM 7 1 rfl x (-h))
  have e := abs_le.mp (taylor_abs D 8 hD M hM 6 2 rfl x h)
  have f := abs_le.mp (taylor_abs D 8 hD M hM 6 2 rfl x (-h))
  simp only [sum_range_succ, sum_range_zero, abs_neg, abs_of_nonneg hh, ← sub_eq_add_neg,
    Nat.factorial] at a b c d e f
  norm_num at a b c d e f
  have c1 := mul_le_mul_of_nonneg_left c.1 hh; have c2 := mul_le_mul_of_nonneg_left c.2 hh
  have d1 := mul_le_mul_of_nonneg_left d.1 hh; have d2 := mul_le_mul_of_nonneg_left d.2 hh
  have h2 : 0 ≤ h ^ 2 := sq_nonneg h
  have e1 := mul_le_mul_of_nonneg_left e.1 h2; have e2 := mul_le_mul_of_nonneg_left e.2 h2
  have f1 := mul_le_mul_of_nonneg_left f.1 h2; have f2 := mul_le_mul_of_nonneg_left f.2 h2
  have p : 0 ≤ M * h ^ 8 := mul_nonneg M0 (pow_nonneg hh 8)
  rw [tau2, abs_le]
  constructor <;> nlinarith [a.1, a.2, b.1, b.2]

/-- 2 行目：7 階だけ有界なら `|τ2| ≤ M h⁷/150`。 -/
theorem tau2_bound7 (hD : ∀ k < 7, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (M h x : ℝ) (hh : 0 ≤ h)
    (hM : ∀ x, |D 7 x| ≤ M) : |tau2 D h x| ≤ M * h ^ 7 / 150 := by
  have M0 : 0 ≤ M := le_trans (abs_nonneg _) (hM 0)
  have a := abs_le.mp (taylor_abs D 7 hD M hM 7 0 rfl x h)
  have b := abs_le.mp (taylor_abs D 7 hD M hM 7 0 rfl x (-h))
  have c := abs_le.mp (taylor_abs D 7 hD M hM 6 1 rfl x h)
  have d := abs_le.mp (taylor_abs D 7 hD M hM 6 1 rfl x (-h))
  have e := abs_le.mp (taylor_abs D 7 hD M hM 5 2 rfl x h)
  have f := abs_le.mp (taylor_abs D 7 hD M hM 5 2 rfl x (-h))
  simp only [sum_range_succ, sum_range_zero, abs_neg, abs_of_nonneg hh, ← sub_eq_add_neg,
    Nat.factorial] at a b c d e f
  norm_num at a b c d e f
  have c1 := mul_le_mul_of_nonneg_left c.1 hh; have c2 := mul_le_mul_of_nonneg_left c.2 hh
  have d1 := mul_le_mul_of_nonneg_left d.1 hh; have d2 := mul_le_mul_of_nonneg_left d.2 hh
  have h2 : 0 ≤ h ^ 2 := sq_nonneg h
  have e1 := mul_le_mul_of_nonneg_left e.1 h2; have e2 := mul_le_mul_of_nonneg_left e.2 h2
  have f1 := mul_le_mul_of_nonneg_left f.1 h2; have f2 := mul_le_mul_of_nonneg_left f.2 h2
  have p : 0 ≤ M * h ^ 7 := mul_nonneg M0 (pow_nonneg hh 7)
  rw [tau2, abs_le]
  constructor <;> nlinarith [a.1, a.2, b.1, b.2]

/-- `τ1` の 2 つ隣の差（`Δτ1`）：8 階まで有界なら `≤ M h⁸/150`。 -/
theorem tau1_diff (hD : ∀ k < 8, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (M h x : ℝ) (hh : 0 ≤ h)
    (hM : ∀ x, |D 8 x| ≤ M) : |tau1 D h (x + h) - tau1 D h (x - h)| ≤ M * h ^ 8 / 150 := by
  have M0 : 0 ≤ M := le_trans (abs_nonneg _) (hM 0)
  have d : ∀ y, HasDerivAt (tau1 D h) (tau1 (fun k => D (k + 1)) h y) y := by
    intro y
    have m : ∀ k < 8, HasDerivAt (fun z => D k (z - h)) (D (k + 1) (y - h)) y := fun k hk =>
      (hD k hk (y - h)).comp_sub_const y h
    have p : ∀ k < 8, HasDerivAt (fun z => D k (z + h)) (D (k + 1) (y + h)) y := fun k hk =>
      (hD k hk (y + h)).comp_add_const y h
    have c : ∀ k < 8, HasDerivAt (fun z => D k z) (D (k + 1) y) y := fun k hk => hD k hk y
    have l0 : (0 : ℕ) < 8 := by norm_num
    have l1 : (1 : ℕ) < 8 := by norm_num
    have l2 : (2 : ℕ) < 8 := by norm_num
    exact (((((m 1 l1).const_mul h).add ((p 1 l1).const_mul h)).const_mul (7 / 16)).add ((c 1 l1).const_mul h)
      |>.sub ((((p 2 l2).const_mul (h ^ 2)).sub ((m 2 l2).const_mul (h ^ 2))).const_mul (1 / 16))
      |>.sub (((p 0 l0).sub (m 0 l0)).const_mul (15 / 16)))
  have b : ∀ y, ‖tau1 (fun k => D (k + 1)) h y‖ ≤ M * h ^ 7 / 300 := by
    intro y
    rw [Real.norm_eq_abs]
    exact tau1_bound (fun k => D (k + 1)) (fun k hk z => hD (k + 1) (by omega) z) M h y hh (fun z => hM z)
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (s := Set.univ)
    (fun y _ => (d y).hasDerivWithinAt) (fun y _ => b y) convex_univ (Set.mem_univ (x - h))
    (Set.mem_univ (x + h))
  rw [Real.norm_eq_abs, Real.norm_of_nonneg (by linarith : (0 : ℝ) ≤ x + h - (x - h))] at this
  have e : M * h ^ 7 / 300 * (x + h - (x - h)) = M * h ^ 8 / 150 := by ring
  rwa [e] at this

/-! ### (12)〜(14) を合わせる：周期の格子で `f′_h`・`f″_h` は 6 次 -/

/-- 周期の関数の点の値：格子の隣は、座標の足し引きに対応する。 -/
theorem sample_shift [NeZero n] (h : ℝ) (F : ℝ → ℝ) (per : Function.Periodic F ((n : ℝ) * h))
    (i : ZMod n) :
    F (((i + 1).val : ℝ) * h) = F ((i.val : ℝ) * h + h) ∧
      F (((i - 1).val : ℝ) * h) = F ((i.val : ℝ) * h - h) := by
  have key : ∀ (a : ℕ), F ((((a : ZMod n)).val : ℝ) * h) = F ((a : ℝ) * h) := by
    intro a
    rw [ZMod.val_natCast]
    have e : (a : ℝ) * h = ((a % n : ℕ) : ℝ) * h + ((a / n : ℕ) : ℝ) * ((n : ℝ) * h) := by
      have h1 : ((a % n : ℕ) : ℝ) + (n : ℝ) * ((a / n : ℕ) : ℝ) = (a : ℝ) := by
        exact_mod_cast Nat.mod_add_div a n
      linear_combination (-h) * h1
    rw [e, (per.nat_mul (a / n)) _]
  have nn : 1 ≤ n := Nat.one_le_iff_ne_zero.mpr (NeZero.ne n)
  have hi : ((i.val : ℕ) : ZMod n) = i := ZMod.natCast_zmod_val i
  constructor
  · have := key (i.val + 1)
    rw [Nat.cast_add, Nat.cast_one, hi] at this
    rw [this]; push_cast; ring_nf
  · have := key (i.val + (n - 1))
    rw [Nat.cast_add, Nat.cast_sub nn, hi, ZMod.natCast_self, Nat.cast_one, zero_sub,
      ← sub_eq_add_neg] at this
    rw [this]
    have e : ((i.val + (n - 1) : ℕ) : ℝ) * h = ((i.val : ℝ) * h - h) + (n : ℝ) * h := by
      rw [Nat.cast_add, Nat.cast_sub nn]; push_cast; ring
    rw [e, per _]

/-- **CCD の収束（1 階）**：周期 `n h` の `f = D 0 ∈ C⁷`（`|f⁽⁷⁾| ≤ M₇`）の点の値に対する内部の 2 行の解 `(g, q)` は
`|g/h − f′| ≤ M₇ h⁶/18`（定数は `n`・`h` に依らない）。 -/
theorem ccd_first_sixth [NeZero n] (hD : ∀ k < 7, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (h : ℝ) (hh : 0 < h)
    (per : ∀ k < 3, Function.Periodic (D k) ((n : ℝ) * h)) (M7 : ℝ) (h7 : ∀ x, |D 7 x| ≤ M7)
    (g q : ZMod n → ℝ)
    (r1 : Row1 (fun i => D 0 ((i.val : ℝ) * h)) g q) (r2 : Row2 (fun i => D 0 ((i.val : ℝ) * h)) g q) :
    ∀ i : ZMod n, |g i / h - D 1 ((i.val : ℝ) * h)| ≤ M7 * h ^ 6 / 18 := by
  set X : ZMod n → ℝ := fun i => (i.val : ℝ) * h with hX
  set G : ZMod n → ℝ := fun i => h * D 1 (X i) with hG
  set Q : ZMod n → ℝ := fun i => h ^ 2 * D 2 (X i) with hQ
  have sh : ∀ k < 3, ∀ i : ZMod n, D k (X (i + 1)) = D k (X i + h) ∧ D k (X (i - 1)) = D k (X i - h) :=
    fun k hk i => sample_shift h (D k) (per k hk) i
  have e1 : ∀ i, 7 / 16 * (G (i - 1) + G (i + 1)) + G i - 1 / 16 * (Q (i + 1) - Q (i - 1))
      - 15 / 16 * (D 0 (X (i + 1)) - D 0 (X (i - 1))) = tau1 D h (X i) := by
    intro i
    simp only [hG, hQ, tau1, (sh 0 (by norm_num) i).1, (sh 0 (by norm_num) i).2, (sh 1 (by norm_num) i).1, (sh 1 (by norm_num) i).2, (sh 2 (by norm_num) i).1, (sh 2 (by norm_num) i).2]
  have e2 : ∀ i, -(1 / 8) * (Q (i - 1) + Q (i + 1)) + Q i + 9 / 8 * (G (i + 1) - G (i - 1))
      - 3 * (D 0 (X (i - 1)) - 2 * D 0 (X i) + D 0 (X (i + 1))) = tau2 D h (X i) := by
    intro i
    simp only [hG, hQ, tau2, (sh 0 (by norm_num) i).1, (sh 0 (by norm_num) i).2, (sh 1 (by norm_num) i).1, (sh 1 (by norm_num) i).2, (sh 2 (by norm_num) i).1, (sh 2 (by norm_num) i).2]
  have pt : Function.Periodic (tau1 D h) ((n : ℝ) * h) := by
    intro x
    have a : ∀ k < 3, ∀ y : ℝ, D k (x + (n : ℝ) * h + y) = D k (x + y) := by
      intro k hk y
      rw [add_right_comm]; exact per k hk _
    simp only [tau1, sub_eq_add_neg _ h, a 0 (by norm_num), a 1 (by norm_num), a 2 (by norm_num),
      per 1 (by norm_num) x]
  have b1 : ∀ i, |tau1 D h (X i)| ≤ M7 * h ^ 7 / 300 := fun i => tau1_bound D hD M7 h (X i) hh.le h7
  have A := error_of_truncation (fun i => D 0 (X i)) g q G Q (fun i => tau1 D h (X i))
    (fun i => tau2 D h (X i)) (M7 * h ^ 7 / 300) (M7 * h ^ 7 / 150)
    (M7 * h ^ 7 / 300 + M7 * h ^ 7 / 300) r1 r2 e1 e2 b1
    (fun i => tau2_bound7 D hD M7 h (X i) hh.le h7)
    (fun i => le_trans (abs_sub _ _) (add_le_add (b1 (i + 1)) (b1 (i - 1))))
  have M70 : 0 ≤ M7 := le_trans (abs_nonneg _) (h7 0)
  intro i
  have := A.1 i
  have e : g i / h - D 1 (X i) = (g i - G i) / h := by simp only [hG]; field_simp
  rw [e, abs_div, abs_of_pos hh, div_le_iff₀ hh]
  have p : 0 ≤ M7 * h ^ 7 := mul_nonneg M70 (pow_nonneg hh.le 7)
  have e3 : M7 * h ^ 6 / 18 * h = M7 * h ^ 7 / 18 := by ring
  rw [e3]; linarith

/-- **CCD の収束（2 階）**：`f ∈ C⁸`（`|f⁽⁷⁾| ≤ M₇`・`|f⁽⁸⁾| ≤ M₈`）なら `|q/h² − f″| ≤ M₈ h⁶/10`。 -/
theorem ccd_second_sixth [NeZero n] (hD : ∀ k < 8, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (h : ℝ) (hh : 0 < h)
    (per : ∀ k < 3, Function.Periodic (D k) ((n : ℝ) * h)) (M7 M8 : ℝ)
    (h7 : ∀ x, |D 7 x| ≤ M7) (h8 : ∀ x, |D 8 x| ≤ M8) (g q : ZMod n → ℝ)
    (r1 : Row1 (fun i => D 0 ((i.val : ℝ) * h)) g q) (r2 : Row2 (fun i => D 0 ((i.val : ℝ) * h)) g q) :
    ∀ i : ZMod n, |q i / h ^ 2 - D 2 ((i.val : ℝ) * h)| ≤ M8 * h ^ 6 / 10 := by
  set X : ZMod n → ℝ := fun i => (i.val : ℝ) * h with hX
  set G : ZMod n → ℝ := fun i => h * D 1 (X i) with hG
  set Q : ZMod n → ℝ := fun i => h ^ 2 * D 2 (X i) with hQ
  have sh : ∀ k < 3, ∀ i : ZMod n, D k (X (i + 1)) = D k (X i + h) ∧ D k (X (i - 1)) = D k (X i - h) :=
    fun k hk i => sample_shift h (D k) (per k hk) i
  have e1 : ∀ i, 7 / 16 * (G (i - 1) + G (i + 1)) + G i - 1 / 16 * (Q (i + 1) - Q (i - 1))
      - 15 / 16 * (D 0 (X (i + 1)) - D 0 (X (i - 1))) = tau1 D h (X i) := by
    intro i
    simp only [hG, hQ, tau1, (sh 0 (by norm_num) i).1, (sh 0 (by norm_num) i).2, (sh 1 (by norm_num) i).1, (sh 1 (by norm_num) i).2, (sh 2 (by norm_num) i).1, (sh 2 (by norm_num) i).2]
  have e2 : ∀ i, -(1 / 8) * (Q (i - 1) + Q (i + 1)) + Q i + 9 / 8 * (G (i + 1) - G (i - 1))
      - 3 * (D 0 (X (i - 1)) - 2 * D 0 (X i) + D 0 (X (i + 1))) = tau2 D h (X i) := by
    intro i
    simp only [hG, hQ, tau2, (sh 0 (by norm_num) i).1, (sh 0 (by norm_num) i).2, (sh 1 (by norm_num) i).1, (sh 1 (by norm_num) i).2, (sh 2 (by norm_num) i).1, (sh 2 (by norm_num) i).2]
  have pt : Function.Periodic (tau1 D h) ((n : ℝ) * h) := by
    intro x
    have a : ∀ k < 3, ∀ y : ℝ, D k (x + (n : ℝ) * h + y) = D k (x + y) := by
      intro k hk y
      rw [add_right_comm]; exact per k hk _
    simp only [tau1, sub_eq_add_neg _ h, a 0 (by norm_num), a 1 (by norm_num), a 2 (by norm_num),
      per 1 (by norm_num) x]
  have dt : ∀ i : ZMod n, tau1 D h (X (i + 1)) - tau1 D h (X (i - 1))
      = tau1 D h (X i + h) - tau1 D h (X i - h) := by
    intro i
    rw [(sample_shift h (tau1 D h) pt i).1, (sample_shift h (tau1 D h) pt i).2]
  have hD7 : ∀ k < 7, ∀ x, HasDerivAt (D k) (D (k + 1) x) x := fun k hk => hD k (by omega)
  have B := error_of_truncation (fun i => D 0 (X i)) g q G Q (fun i => tau1 D h (X i))
    (fun i => tau2 D h (X i)) (M7 * h ^ 7 / 300) (M8 * h ^ 8 / 1000) (M8 * h ^ 8 / 150) r1 r2 e1 e2
    (fun i => tau1_bound D hD7 M7 h (X i) hh.le h7) (fun i => tau2_bound8 D hD M8 h (X i) hh.le h8)
    (fun i => by rw [dt i]; exact tau1_diff D hD M8 h (X i) hh.le h8)
  have M80 : 0 ≤ M8 := le_trans (abs_nonneg _) (h8 0)
  intro i
  have := B.2 i
  have h2 : 0 < h ^ 2 := pow_pos hh 2
  have e : q i / h ^ 2 - D 2 (X i) = (q i - Q i) / h ^ 2 := by simp only [hQ]; field_simp
  rw [e, abs_div, abs_of_pos h2, div_le_iff₀ h2]
  have p : 0 ≤ M8 * h ^ 8 := mul_nonneg M80 (pow_nonneg hh.le 8)
  have e3 : M8 * h ^ 6 / 10 * h ^ 2 = M8 * h ^ 8 / 10 := by ring
  rw [e3]; linarith

end Taylor

end CrestFormal.CcdConv

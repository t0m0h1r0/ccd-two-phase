import CrestFormal.CcdConv

/-! 研究 #685 の (21)（B 7976325631、命題の形 E 7976347914）：CCD の jet の区分 5 次 Hermite の場の誤差。 -/

namespace CrestFormal.CcdField

open CrestFormal.CcdSpace CrestFormal.CcdConv Finset

/-- 区間 `[0,1]` の 5 次 Hermite の値（`a0 b0 c0` は左の値・1 階・2 階、右は `a1 b1 c1`。長さの尺度つき）。 -/
noncomputable def H (a0 b0 c0 a1 b1 c1 s : ℝ) : ℝ :=
  a0 * (1 - 10 * s ^ 3 + 15 * s ^ 4 - 6 * s ^ 5) + b0 * (s - 6 * s ^ 3 + 8 * s ^ 4 - 3 * s ^ 5)
    + c0 * (s ^ 2 / 2 - 3 * s ^ 3 / 2 + 3 * s ^ 4 / 2 - s ^ 5 / 2) + a1 * (10 * s ^ 3 - 15 * s ^ 4 + 6 * s ^ 5)
    + b1 * (-(4 * s ^ 3) + 7 * s ^ 4 - 3 * s ^ 5) + c1 * (s ^ 3 / 2 - s ^ 4 + s ^ 5 / 2)

noncomputable def H1 (a0 b0 c0 a1 b1 c1 s : ℝ) : ℝ :=
  a0 * (-(30 * s ^ 2) + 60 * s ^ 3 - 30 * s ^ 4) + b0 * (1 - 18 * s ^ 2 + 32 * s ^ 3 - 15 * s ^ 4)
    + c0 * (s - 9 * s ^ 2 / 2 + 6 * s ^ 3 - 5 * s ^ 4 / 2) + a1 * (30 * s ^ 2 - 60 * s ^ 3 + 30 * s ^ 4)
    + b1 * (-(12 * s ^ 2) + 28 * s ^ 3 - 15 * s ^ 4) + c1 * (3 * s ^ 2 / 2 - 4 * s ^ 3 + 5 * s ^ 4 / 2)

noncomputable def H2 (a0 b0 c0 a1 b1 c1 s : ℝ) : ℝ :=
  a0 * (-(60 * s) + 180 * s ^ 2 - 120 * s ^ 3) + b0 * (-(36 * s) + 96 * s ^ 2 - 60 * s ^ 3)
    + c0 * (1 - 9 * s + 18 * s ^ 2 - 10 * s ^ 3) + a1 * (60 * s - 180 * s ^ 2 + 120 * s ^ 3)
    + b1 * (-(24 * s) + 84 * s ^ 2 - 60 * s ^ 3) + c1 * (3 * s - 12 * s ^ 2 + 10 * s ^ 3)

/-- `H1`・`H2` は `H` の 1 階・2 階の導関数。 -/
theorem hasDerivAt_H (a0 b0 c0 a1 b1 c1 s : ℝ) :
    HasDerivAt (H a0 b0 c0 a1 b1 c1) (H1 a0 b0 c0 a1 b1 c1 s) s ∧
      HasDerivAt (H1 a0 b0 c0 a1 b1 c1) (H2 a0 b0 c0 a1 b1 c1 s) s := by
  have p := fun k : ℕ => hasDerivAt_pow k s
  constructor
  · have h := (((((((hasDerivAt_const s (1 : ℝ)).sub ((p 3).const_mul 10)).add ((p 4).const_mul 15)).sub
      ((p 5).const_mul 6)).const_mul a0).add (((((hasDerivAt_id s).sub ((p 3).const_mul 6)).add ((p 4).const_mul 8)).sub
      ((p 5).const_mul 3)).const_mul b0)).add (((((((p 2).div_const 2).sub (((p 3).const_mul 3).div_const 2)).add
      (((p 4).const_mul 3).div_const 2)).sub ((p 5).div_const 2)).const_mul c0))).add
      (((((p 3).const_mul 10).sub ((p 4).const_mul 15)).add ((p 5).const_mul 6)).const_mul a1)
    have h' := (h.add ((((((p 3).const_mul 4).neg).add ((p 4).const_mul 7)).sub ((p 5).const_mul 3)).const_mul b1)).add
      ((((((p 3).div_const 2).sub (p 4)).add ((p 5).div_const 2))).const_mul c1)
    refine (h'.congr_deriv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    · unfold H1; push_cast; ring
    · simp only [H, Pi.add_apply, Pi.sub_apply, Pi.neg_apply, id_eq]
  · have h := (((((((p 2).const_mul 30).neg).add ((p 3).const_mul 60)).sub ((p 4).const_mul 30)).const_mul a0).add
      (((((hasDerivAt_const s (1 : ℝ)).sub ((p 2).const_mul 18)).add ((p 3).const_mul 32)).sub
      ((p 4).const_mul 15)).const_mul b0)).add (((((hasDerivAt_id s).sub (((p 2).const_mul 9).div_const 2)).add
      ((p 3).const_mul 6)).sub (((p 4).const_mul 5).div_const 2)).const_mul c0)
    have h' := ((h.add (((((p 2).const_mul 30).sub ((p 3).const_mul 60)).add ((p 4).const_mul 30)).const_mul a1)).add
      ((((((p 2).const_mul 12).neg).add ((p 3).const_mul 28)).sub ((p 4).const_mul 15)).const_mul b1)).add
      (((((((p 2).const_mul 3).div_const 2).sub ((p 3).const_mul 4)).add (((p 4).const_mul 5).div_const 2))).const_mul c1)
    refine (h'.congr_deriv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    · unfold H2; push_cast; ring
    · simp only [H1, Pi.add_apply, Pi.sub_apply, Pi.neg_apply, id_eq]

/-- `[0,1]` の多項式は係数の絶対値の和で抑える。 -/
theorem poly_bound (s : ℝ) (h0 : 0 ≤ s) (h1 : s ≤ 1) (c : Fin 6 → ℝ) :
    |∑ k : Fin 6, c k * s ^ (k : ℕ)| ≤ ∑ k : Fin 6, |c k| := by
  refine le_trans (abs_sum_le_sum_abs _ _) (sum_le_sum fun k _ => ?_)
  rw [abs_mul, abs_pow, abs_of_nonneg h0]
  exact mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ h0 h1)

theorem term_bound (x B M b : ℝ) (hx : |x| ≤ B) (hb : |b| ≤ M) : |x * b| ≤ M * B := by
  rw [abs_mul, mul_comm M B]
  exact mul_le_mul hx hb (abs_nonneg _) (le_trans (abs_nonneg _) hx)

/-- 6 本の基底と、その導関数の `[0,1]` の上界。 -/
theorem basis_bound (s : ℝ) (h0 : 0 ≤ s) (h1 : s ≤ 1) (a0 b0 c0 a1 b1 c1 A0 B0 C0 A1 B1 C1 : ℝ)
    (ha0 : |a0| ≤ A0) (hb0 : |b0| ≤ B0) (hc0 : |c0| ≤ C0) (ha1 : |a1| ≤ A1) (hb1 : |b1| ≤ B1) (hc1 : |c1| ≤ C1) :
    |H a0 b0 c0 a1 b1 c1 s| ≤ 32 * A0 + 18 * B0 + 4 * C0 + 31 * A1 + 14 * B1 + 2 * C1 ∧
    |H1 a0 b0 c0 a1 b1 c1 s| ≤ 120 * A0 + 66 * B0 + 14 * C0 + 120 * A1 + 55 * B1 + 8 * C1 ∧
    |H2 a0 b0 c0 a1 b1 c1 s| ≤ 360 * A0 + 192 * B0 + 38 * C0 + 360 * A1 + 168 * B1 + 25 * C1 := by
  have key : ∀ (c : Fin 6 → ℝ) (p M : ℝ), p = ∑ k : Fin 6, c k * s ^ (k : ℕ) → ∑ k : Fin 6, |c k| ≤ M →
      |p| ≤ M := fun c p M e le => e ▸ le_trans (poly_bound s h0 h1 c) le
  have six : ∀ (x0 x1 x2 x3 x4 x5 : ℝ) (p0 p1 p2 p3 p4 p5 M0 M1 M2 M3 M4 M5 : ℝ), |x0| ≤ p0 → |x1| ≤ p1 →
      |x2| ≤ p2 → |x3| ≤ p3 → |x4| ≤ p4 → |x5| ≤ p5 → |M0| ≤ M0 → |M0| ≤ M0 → True := by
    intros; trivial
  have sum6 : ∀ (t0 t1 t2 t3 t4 t5 u0 u1 u2 u3 u4 u5 : ℝ), |t0| ≤ u0 → |t1| ≤ u1 → |t2| ≤ u2 → |t3| ≤ u3 →
      |t4| ≤ u4 → |t5| ≤ u5 → |t0 + t1 + t2 + t3 + t4 + t5| ≤ u0 + u1 + u2 + u3 + u4 + u5 := by
    intro t0 t1 t2 t3 t4 t5 u0 u1 u2 u3 u4 u5 h0 h1 h2 h3 h4 h5
    exact le_trans (abs_add_le _ _) (add_le_add (le_trans (abs_add_le _ _) (add_le_add (le_trans (abs_add_le _ _)
      (add_le_add (le_trans (abs_add_le _ _) (add_le_add (le_trans (abs_add_le _ _) (add_le_add h0 h1)) h2)) h3)) h4)) h5)
  refine ⟨?_, ?_, ?_⟩
  · refine sum6 _ _ _ _ _ _ _ _ _ _ _ _
      (term_bound _ _ _ _ ha0 (key ![1, 0, 0, -10, 15, -6] _ 32 ?_ ?_))
      (term_bound _ _ _ _ hb0 (key ![0, 1, 0, -6, 8, -3] _ 18 ?_ ?_))
      (term_bound _ _ _ _ hc0 (key ![0, 0, 1 / 2, -3 / 2, 3 / 2, -1 / 2] _ 4 ?_ ?_))
      (term_bound _ _ _ _ ha1 (key ![0, 0, 0, 10, -15, 6] _ 31 ?_ ?_))
      (term_bound _ _ _ _ hb1 (key ![0, 0, 0, -4, 7, -3] _ 14 ?_ ?_))
      (term_bound _ _ _ _ hc1 (key ![0, 0, 0, 1 / 2, -1, 1 / 2] _ 2 ?_ ?_))
    all_goals (simp [Fin.sum_univ_six] <;> norm_num <;> ring)
  · refine sum6 _ _ _ _ _ _ _ _ _ _ _ _
      (term_bound _ _ _ _ ha0 (key ![0, 0, -30, 60, -30, 0] _ 120 ?_ ?_))
      (term_bound _ _ _ _ hb0 (key ![1, 0, -18, 32, -15, 0] _ 66 ?_ ?_))
      (term_bound _ _ _ _ hc0 (key ![0, 1, -9 / 2, 6, -5 / 2, 0] _ 14 ?_ ?_))
      (term_bound _ _ _ _ ha1 (key ![0, 0, 30, -60, 30, 0] _ 120 ?_ ?_))
      (term_bound _ _ _ _ hb1 (key ![0, 0, -12, 28, -15, 0] _ 55 ?_ ?_))
      (term_bound _ _ _ _ hc1 (key ![0, 0, 3 / 2, -4, 5 / 2, 0] _ 8 ?_ ?_))
    all_goals (simp [Fin.sum_univ_six] <;> norm_num <;> ring)
  · refine sum6 _ _ _ _ _ _ _ _ _ _ _ _
      (term_bound _ _ _ _ ha0 (key ![0, -60, 180, -120, 0, 0] _ 360 ?_ ?_))
      (term_bound _ _ _ _ hb0 (key ![0, -36, 96, -60, 0, 0] _ 192 ?_ ?_))
      (term_bound _ _ _ _ hc0 (key ![1, -9, 18, -10, 0, 0] _ 38 ?_ ?_))
      (term_bound _ _ _ _ ha1 (key ![0, 60, -180, 120, 0, 0] _ 360 ?_ ?_))
      (term_bound _ _ _ _ hb1 (key ![0, -24, 84, -60, 0, 0] _ 168 ?_ ?_))
      (term_bound _ _ _ _ hc1 (key ![0, 3, -12, 10, 0, 0] _ 25 ?_ ?_))
    all_goals (simp [Fin.sum_univ_six] <;> norm_num <;> ring)

variable {n : ℕ}

/-- (21) 周期・CCD の節点の jet の区分 5 次の場：値 6 次・1 階 5 次・2 階 4 次（全ての点）。
`B = M₆ + h M₇ + h² M₈`。`S(x_i + s h) = H(…, s)`、`S′ = H1/h`、`S″ = H2/h²`。 -/
theorem ccd_field [NeZero n] (D : ℕ → ℝ → ℝ) (hD : ∀ k < 8, ∀ x, HasDerivAt (D k) (D (k + 1) x) x)
    (h : ℝ) (hh : 0 < h) (per : ∀ k < 3, Function.Periodic (D k) ((n : ℝ) * h)) (M6 M7 M8 : ℝ)
    (h6 : ∀ x, |D 6 x| ≤ M6) (h7 : ∀ x, |D 7 x| ≤ M7) (h8 : ∀ x, |D 8 x| ≤ M8) (g q : ZMod n → ℝ)
    (r1 : Row1 (fun i => D 0 ((i.val : ℝ) * h)) g q) (r2 : Row2 (fun i => D 0 ((i.val : ℝ) * h)) g q)
    (i : ZMod n) (s : ℝ) (s0 : 0 ≤ s) (s1 : s ≤ 1) :
    let x := (i.val : ℝ) * h
    let S := H (D 0 x) (g i) (q i) (D 0 (((i + 1).val : ℝ) * h)) (g (i + 1)) (q (i + 1))
    let S1 := H1 (D 0 x) (g i) (q i) (D 0 (((i + 1).val : ℝ) * h)) (g (i + 1)) (q (i + 1))
    let S2 := H2 (D 0 x) (g i) (q i) (D 0 (((i + 1).val : ℝ) * h)) (g (i + 1)) (q (i + 1))
    |S s - D 0 (x + s * h)| ≤ 3 * h ^ 6 * (M6 + h * M7 + h ^ 2 * M8) ∧
    |S1 s / h - D 1 (x + s * h)| ≤ 10 * h ^ 5 * (M6 + h * M7 + h ^ 2 * M8) ∧
    |S2 s / h ^ 2 - D 2 (x + s * h)| ≤ 30 * h ^ 4 * (M6 + h * M7 + h ^ 2 * M8) := by
  intro x S S1 S2
  have M60 : 0 ≤ M6 := le_trans (abs_nonneg _) (h6 0)
  have M70 : 0 ≤ M7 := le_trans (abs_nonneg _) (h7 0)
  have M80 : 0 ≤ M8 := le_trans (abs_nonneg _) (h8 0)
  have j1 := ccd_first_sixth D (fun k hk => hD k (by omega)) h hh per M7 h7 g q r1 r2
  have j2 := ccd_second_sixth D hD h hh per M7 M8 h7 h8 g q r1 r2
  have shift : ∀ k < 3, D k (((i + 1).val : ℝ) * h) = D k (x + h) := fun k hk => (sample_shift h (D k) (per k hk) i).1
  -- 節点の jet の誤差
  have eg : ∀ j : ZMod n, |g j - h * D 1 ((j.val : ℝ) * h)| ≤ M7 * h ^ 7 / 18 := by
    intro j
    have e : g j - h * D 1 ((j.val : ℝ) * h) = h * (g j / h - D 1 ((j.val : ℝ) * h)) := by
      field_simp
    rw [e, abs_mul, abs_of_pos hh]
    refine le_trans (mul_le_mul_of_nonneg_left (j1 j) hh.le) (le_of_eq (by ring))
  have eq' : ∀ j : ZMod n, |q j - h ^ 2 * D 2 ((j.val : ℝ) * h)| ≤ M8 * h ^ 8 / 10 := by
    intro j
    have e : q j - h ^ 2 * D 2 ((j.val : ℝ) * h) = h ^ 2 * (q j / h ^ 2 - D 2 ((j.val : ℝ) * h)) := by
      field_simp
    rw [e, abs_mul, abs_of_pos (pow_pos hh 2)]
    refine le_trans (mul_le_mul_of_nonneg_left (j2 j) (pow_nonneg hh.le 2)) (le_of_eq (by ring))
  set P : ℕ → ℝ → ℝ := fun j t => ∑ k ∈ range (6 - j), D (j + k) x * t ^ k / (k.factorial : ℝ) with hP
  have rem : ∀ j ≤ 2, ∀ t, 0 ≤ t → |D j (x + t) - P j t| ≤ M6 * t ^ (6 - j) / ((6 - j).factorial : ℝ) := by
    intro j hj t ht
    have := taylor_abs D 6 (fun k hk => hD k (by omega)) M6 h6 (6 - j) j (by omega) x t
    rwa [abs_of_nonneg ht] at this
  set t := s * h with ht
  have t0 : 0 ≤ t := mul_nonneg s0 hh.le
  have th : t ≤ h := mul_le_of_le_one_left hh.le s1
  have remt : ∀ j ≤ 2, |D j (x + t) - P j t| ≤ M6 * h ^ (6 - j) / ((6 - j).factorial : ℝ) := by
    intro j hj
    refine le_trans (rem j hj t t0) ?_
    exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ t0 th _) M60) (by positivity)
  -- 右端の剰余（尺度つき）と jet の誤差
  set r0 := D 0 (x + h) - P 0 h with hr0
  set r1' := h * (D 1 (x + h) - P 1 h) with hr1
  set r2' := h ^ 2 * (D 2 (x + h) - P 2 h) with hr2
  set d0 := g i - h * D 1 x with hd0
  set d1 := g (i + 1) - h * D 1 (x + h) with hd1
  set c0 := q i - h ^ 2 * D 2 x with hc0
  set c1 := q (i + 1) - h ^ 2 * D 2 (x + h) with hc1
  have br0 : |r0| ≤ M6 * h ^ 6 / 720 := by
    have := rem 0 (by omega) h hh.le
    simpa [Nat.factorial] using this
  have br1 : |r1'| ≤ M6 * h ^ 6 / 120 := by
    have := rem 1 (by omega) h hh.le
    rw [hr1, abs_mul, abs_of_pos hh]
    refine le_trans (mul_le_mul_of_nonneg_left this hh.le) (le_of_eq ?_)
    norm_num [Nat.factorial]; ring
  have br2 : |r2'| ≤ M6 * h ^ 6 / 24 := by
    have := rem 2 (by omega) h hh.le
    rw [hr2, abs_mul, abs_of_pos (pow_pos hh 2)]
    refine le_trans (mul_le_mul_of_nonneg_left this (pow_nonneg hh.le 2)) (le_of_eq ?_)
    norm_num [Nat.factorial]; ring
  have bd0 : |d0| ≤ M7 * h ^ 7 / 18 := eg i
  have bd1 : |d1| ≤ M7 * h ^ 7 / 18 := by
    have := eg (i + 1)
    rwa [shift 1 (by omega)] at this
  have bc0 : |c0| ≤ M8 * h ^ 8 / 10 := eq' i
  have bc1 : |c1| ≤ M8 * h ^ 8 / 10 := by
    have := eq' (i + 1)
    rwa [shift 2 (by omega)] at this
  have z : |(0 : ℝ)| ≤ 0 := by simp
  have bR := basis_bound s s0 s1 0 0 0 r0 r1' r2' 0 0 0 _ _ _ z z z br0 br1 br2
  have bJ := basis_bound s s0 s1 0 d0 c0 0 d1 c1 0 _ _ 0 _ _ z bd0 bc0 z bd1 bc1
  have a0 : D 0 (((i + 1).val : ℝ) * h) = P 0 h + r0 := by rw [shift 0 (by omega), hr0]; ring
  have g0 : g i = h * D 1 x + d0 := by rw [hd0]; ring
  have g1 : g (i + 1) = h * D 1 (x + h) + d1 := by rw [hd1]; ring
  have q0 : q i = h ^ 2 * D 2 x + c0 := by rw [hc0]; ring
  have q1 : q (i + 1) = h ^ 2 * D 2 (x + h) + c1 := by rw [hc1]; ring
  have D1h : h * D 1 (x + h) = h * P 1 h + r1' := by rw [hr1]; ring
  have D2h : h ^ 2 * D 2 (x + h) = h ^ 2 * P 2 h + r2' := by rw [hr2]; ring
  -- 5 次の再現
  have P0 : ∀ u, P 0 u = D 0 x + D 1 x * u + D 2 x * u ^ 2 / 2 + D 3 x * u ^ 3 / 6 + D 4 x * u ^ 4 / 24
      + D 5 x * u ^ 5 / 120 := by
    intro u; simp [hP, sum_range_succ, Nat.factorial]
  have P1 : ∀ u, P 1 u = D 1 x + D 2 x * u + D 3 x * u ^ 2 / 2 + D 4 x * u ^ 3 / 6 + D 5 x * u ^ 4 / 24 := by
    intro u; simp [hP, sum_range_succ, Nat.factorial]
  have P2 : ∀ u, P 2 u = D 2 x + D 3 x * u + D 4 x * u ^ 2 / 2 + D 5 x * u ^ 3 / 6 := by
    intro u; simp [hP, sum_range_succ, Nat.factorial]
  have split : S s = P 0 t + H 0 0 0 r0 r1' r2' s + H 0 d0 c0 0 d1 c1 s := by
    change H (D 0 x) (g i) (q i) (D 0 (((i + 1).val : ℝ) * h)) (g (i + 1)) (q (i + 1)) s = _
    rw [a0, g0, g1, q0, q1, D1h, D2h, P0 t, P0 h, P1 h, P2 h, ht]
    unfold H; ring
  have split1 : S1 s = h * P 1 t + H1 0 0 0 r0 r1' r2' s + H1 0 d0 c0 0 d1 c1 s := by
    change H1 (D 0 x) (g i) (q i) (D 0 (((i + 1).val : ℝ) * h)) (g (i + 1)) (q (i + 1)) s = _
    rw [a0, g0, g1, q0, q1, D1h, D2h, P1 t, P0 h, P1 h, P2 h, ht]
    unfold H1; ring
  have split2 : S2 s = h ^ 2 * P 2 t + H2 0 0 0 r0 r1' r2' s + H2 0 d0 c0 0 d1 c1 s := by
    change H2 (D 0 x) (g i) (q i) (D 0 (((i + 1).val : ℝ) * h)) (g (i + 1)) (q (i + 1)) s = _
    rw [a0, g0, g1, q0, q1, D1h, D2h, P2 t, P0 h, P1 h, P2 h, ht]
    unfold H2; ring
  have h6p : 0 ≤ M6 * h ^ 6 := mul_nonneg M60 (pow_nonneg hh.le 6)
  have h7p : 0 ≤ M7 * h ^ 7 := mul_nonneg M70 (pow_nonneg hh.le 7)
  have h8p : 0 ≤ M8 * h ^ 8 := mul_nonneg M80 (pow_nonneg hh.le 8)
  have three : ∀ a b c : ℝ, |a + b + c| ≤ |a| + |b| + |c| := fun a b c => abs_add_three a b c
  refine ⟨?_, ?_, ?_⟩
  · have e : S s - D 0 (x + t) = -(D 0 (x + t) - P 0 t) + H 0 0 0 r0 r1' r2' s + H 0 d0 c0 0 d1 c1 s := by
      rw [split]; ring
    rw [e]
    refine le_trans (three _ _ _) ?_
    rw [abs_neg]
    have r := remt 0 (by omega)
    norm_num [Nat.factorial] at r
    have := bR.1
    have := bJ.1
    have e2 : 3 * h ^ 6 * (M6 + h * M7 + h ^ 2 * M8) = 3 * (M6 * h ^ 6) + 3 * (M7 * h ^ 7) + 3 * (M8 * h ^ 8) := by
      ring
    rw [e2]; linarith
  · have e : S1 s / h - D 1 (x + t)
        = (-(h * (D 1 (x + t) - P 1 t)) + H1 0 0 0 r0 r1' r2' s + H1 0 d0 c0 0 d1 c1 s) / h := by
      rw [split1]; field_simp; ring
    rw [e, abs_div, abs_of_pos hh, div_le_iff₀ hh]
    refine le_trans (three _ _ _) ?_
    rw [abs_neg, abs_mul, abs_of_pos hh]
    have r : h * |D 1 (x + t) - P 1 t| ≤ M6 * h ^ 6 / 120 := by
      refine le_trans (mul_le_mul_of_nonneg_left (remt 1 (by omega)) hh.le) (le_of_eq ?_)
      norm_num [Nat.factorial]; ring
    have := bR.2.1
    have := bJ.2.1
    have e2 : 10 * h ^ 5 * (M6 + h * M7 + h ^ 2 * M8) * h
        = 10 * (M6 * h ^ 6) + 10 * (M7 * h ^ 7) + 10 * (M8 * h ^ 8) := by ring
    rw [e2]; linarith
  · have e : S2 s / h ^ 2 - D 2 (x + t)
        = (-(h ^ 2 * (D 2 (x + t) - P 2 t)) + H2 0 0 0 r0 r1' r2' s + H2 0 d0 c0 0 d1 c1 s) / h ^ 2 := by
      rw [split2]; field_simp; ring
    rw [e, abs_div, abs_of_pos (pow_pos hh 2), div_le_iff₀ (pow_pos hh 2)]
    refine le_trans (three _ _ _) ?_
    rw [abs_neg, abs_mul, abs_of_pos (pow_pos hh 2)]
    have r : h ^ 2 * |D 2 (x + t) - P 2 t| ≤ M6 * h ^ 6 / 24 := by
      refine le_trans (mul_le_mul_of_nonneg_left (remt 2 (by omega)) (pow_nonneg hh.le 2)) (le_of_eq ?_)
      norm_num [Nat.factorial]; ring
    have := bR.2.2
    have := bJ.2.2
    have e2 : 30 * h ^ 4 * (M6 + h * M7 + h ^ 2 * M8) * h ^ 2
        = 30 * (M6 * h ^ 6) + 30 * (M7 * h ^ 7) + 30 * (M8 * h ^ 8) := by ring
    rw [e2]; linarith

end CrestFormal.CcdField

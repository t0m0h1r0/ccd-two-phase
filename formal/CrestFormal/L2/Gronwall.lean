import Mathlib

/-! 研究 #684（L2 の対象 2）：ノート 187 の 3.5・5・5.2 節が使う形の離散の Grönwall。
和の形で、右辺に「ここまでの最大」と「最大と散逸の両方に掛かる 1 次の項」が在る。
`a n` ＝誤差の 2 乗、`D n` ＝足し上げた散逸。1 歩の不等式の升目の大きさは含まない。 -/

namespace CrestFormal.L2.Gronwall

open Finset

/-- 和の形の Grönwall。`m n = max_{k ≤ n} a k`（`partialSups a n`）。
重みの和は仮定で抑えず、結論の指数の中に出す。`M` より先は何も仮定しない。
右の和は `k < n`：今の歩の `a n` に掛かる項は、係数が小さい時だけ `θ` へ移せる（`sum_form_implicit`）。 -/
theorem sum_form (a D g : ℕ → ℝ) (M : ℕ) (K θ q : ℝ) (ha : ∀ n ≤ M, 0 ≤ a n) (hD : ∀ n ≤ M, 0 ≤ D n)
    (hg : ∀ n < M, 0 ≤ g n) (hK : 0 ≤ K) (h0 : 0 ≤ θ) (h1 : θ < 1)
    (step : ∀ n ≤ M, a n + D n ≤ K + ∑ k ∈ range n, g k * a k + θ * partialSups a n
      + 2 * q * √(partialSups a n + D n)) :
    ∀ n ≤ M, a n + D n / 2
      ≤ 2 / (1 - θ) * (K + 2 * q ^ 2 / (1 - θ)) * Real.exp (2 / (1 - θ) * ∑ k ∈ range n, g k) := by
  have δ0 : 0 < 1 - θ := by linarith
  set m : ℕ → ℝ := fun n => partialSups a n with hm
  have am : ∀ n, a n ≤ m n := fun n => le_partialSups a n
  have mono : ∀ {i j}, i ≤ j → m i ≤ m j := fun h => (partialSups a).monotone h
  have m0 : ∀ n ≤ M, 0 ≤ m n := fun n hn => (ha n hn).trans (am n)
  set B : ℝ := K + 2 * q ^ 2 / (1 - θ) with hB
  have B0 : 0 ≤ B := by positivity
  -- 1 次の項を割る：`2q√X ≤ ((1−θ)/2) X + 2q²/(1−θ)`
  have young : ∀ X, 0 ≤ X → 2 * q * √X ≤ (1 - θ) / 2 * X + 2 * q ^ 2 / (1 - θ) := by
    intro X hX
    have s := Real.sq_sqrt hX
    have e : (1 - θ) / 2 * X + 2 * q ^ 2 / (1 - θ) - 2 * q * √X
        = ((1 - θ) * √X - 2 * q) ^ 2 / (2 * (1 - θ)) := by
      field_simp
      nlinarith [s]
    have : 0 ≤ ((1 - θ) * √X - 2 * q) ^ 2 / (2 * (1 - θ)) := by positivity
    linarith
  -- 割った後の 1 歩
  have st : ∀ n ≤ M, a n + (1 + θ) / 2 * D n ≤ B + ∑ k ∈ range n, g k * m k + (1 + θ) / 2 * m n := by
    intro n hn
    have h := step n hn
    have y := young (m n + D n) (add_nonneg (m0 n hn) (hD n hn))
    have s : ∑ k ∈ range n, g k * a k ≤ ∑ k ∈ range n, g k * m k :=
      sum_le_sum fun k hk => mul_le_mul_of_nonneg_left (am k) (hg k (by simp at hk; omega))
    simp only [hm, hB] at *
    linarith
  -- 最大の番号で使う
  set U : ℕ → ℝ := fun n => 2 / (1 - θ) * B + 2 / (1 - θ) * ∑ k ∈ range n, g k * m k with hU
  have half : ∀ n, (1 - θ) / 2 * U n = B + ∑ k ∈ range n, g k * m k := by
    intro n; simp only [hU]; field_simp
  have mU : ∀ n ≤ M, m n ≤ U n := by
    intro n hn
    obtain ⟨j, hj, e⟩ := exists_partialSups_eq a n
    have e' : m n = a j := e
    have mj : m j = m n := le_antisymm (mono hj) (e' ▸ am j)
    have h := st j (hj.trans hn)
    have s : ∑ k ∈ range j, g k * m k ≤ ∑ k ∈ range n, g k * m k :=
      sum_le_sum_of_subset_of_nonneg (range_mono hj) fun k hk _ =>
        mul_nonneg (hg k (by simp at hk; omega)) (m0 k (by simp at hk; omega))
    have dj : 0 ≤ (1 + θ) / 2 * D j := mul_nonneg (by linarith) (hD j (hj.trans hn))
    have k1 : (1 - θ) / 2 * m n ≤ (1 - θ) / 2 * U n := by
      rw [half]; rw [mj, ← e'] at h; linarith
    exact le_of_mul_le_mul_left k1 (by linarith)
  -- `U` は 1 歩の形
  have Uexp : ∀ n ≤ M, U n ≤ 2 / (1 - θ) * B * Real.exp (2 / (1 - θ) * ∑ k ∈ range n, g k) := by
    intro n
    induction n with
    | zero => intro _; simp [hU]
    | succ n ih =>
      intro hn
      have i := ih (by omega)
      have gn := hg n (by omega)
      have c0 : 0 ≤ 2 / (1 - θ) * g n := by positivity
      have e : U (n + 1) = U n + 2 / (1 - θ) * g n * m n := by
        simp only [hU, sum_range_succ]; ring
      have u0 : 0 ≤ U n := (m0 n (by omega)).trans (mU n (by omega))
      calc U (n + 1) ≤ (1 + 2 / (1 - θ) * g n) * U n := by
            rw [e]; nlinarith [mul_le_mul_of_nonneg_left (mU n (by omega)) c0]
        _ ≤ Real.exp (2 / (1 - θ) * g n) * U n := by
            gcongr; linarith [Real.add_one_le_exp (2 / (1 - θ) * g n)]
        _ ≤ Real.exp (2 / (1 - θ) * g n)
              * (2 / (1 - θ) * B * Real.exp (2 / (1 - θ) * ∑ k ∈ range n, g k)) := by gcongr
        _ = _ := by rw [sum_range_succ, mul_add _ (∑ k ∈ range n, g k) (g n), Real.exp_add]; ring
  intro n hn
  refine le_trans ?_ (Uexp n hn)
  have h := st n hn
  have u := mU n hn
  have t : (1 + θ) / 2 * m n ≤ (1 + θ) / 2 * U n := mul_le_mul_of_nonneg_left u (by linarith)
  have d : D n / 2 ≤ (1 + θ) / 2 * D n := by nlinarith [mul_nonneg h0 (hD n hn)]
  have hh := half n
  linarith

/-- 和に自分の番号の項も入る形（`Σ_{k ≤ n}`）：`g n ≤ η`・`θ + η < 1` なら、`θ` に入れて同じ補題に帰る。 -/
theorem sum_form_implicit (a D g : ℕ → ℝ) (M : ℕ) (K θ η q : ℝ) (ha : ∀ n ≤ M, 0 ≤ a n)
    (hD : ∀ n ≤ M, 0 ≤ D n) (hg : ∀ n ≤ M, 0 ≤ g n) (hη : ∀ n ≤ M, g n ≤ η) (hK : 0 ≤ K) (h0 : 0 ≤ θ)
    (h1 : θ + η < 1)
    (step : ∀ n ≤ M, a n + D n ≤ K + ∑ k ∈ range (n + 1), g k * a k + θ * partialSups a n
      + 2 * q * √(partialSups a n + D n)) :
    ∀ n ≤ M, a n + D n / 2 ≤ 2 / (1 - (θ + η)) * (K + 2 * q ^ 2 / (1 - (θ + η)))
      * Real.exp (2 / (1 - (θ + η)) * ∑ k ∈ range n, g k) := by
  have η0 : 0 ≤ η := (hg 0 (Nat.zero_le _)).trans (hη 0 (Nat.zero_le _))
  refine sum_form a D g M K (θ + η) q ha hD (fun n hn => hg n hn.le) hK (add_nonneg h0 η0) h1
    fun n hn => (step n hn).trans ?_
  have p : g n * a n ≤ η * partialSups a n :=
    mul_le_mul (hη n hn) (le_partialSups a n) (ha n hn) η0
  rw [sum_range_succ]
  linarith

/-- 誤差の大きさの形：`𝓔_n ≤ C r`。`r` ＝ `h⁴ + …`。`K ≤ (c r)²`・`q ≤ c r`・`Σ g ≤ Λ` の時。 -/
theorem error_form (e D g : ℕ → ℝ) (M : ℕ) (K θ q c r Λ : ℝ)
    (hD : ∀ n ≤ M, 0 ≤ D n) (hg : ∀ n < M, 0 ≤ g n) (hK : 0 ≤ K) (h0 : 0 ≤ θ) (h1 : θ < 1)
    (hq : 0 ≤ q) (hc : 0 ≤ c) (hr : 0 ≤ r) (hKr : K ≤ (c * r) ^ 2) (hqr : q ≤ c * r)
    (hΛ : ∑ k ∈ range M, g k ≤ Λ)
    (step : ∀ n ≤ M, e n ^ 2 + D n ≤ K + ∑ k ∈ range n, g k * e k ^ 2
      + θ * partialSups (fun k => e k ^ 2) n + 2 * q * √(partialSups (fun k => e k ^ 2) n + D n)) :
    ∀ n ≤ M, e n ≤ 3 / (1 - θ) * Real.exp (Λ / (1 - θ)) * c * r := by
  intro n hn
  have δ0 : 0 < 1 - θ := by linarith
  have h := sum_form (fun k => e k ^ 2) D g M K θ q (fun k _ => sq_nonneg _) hD hg hK h0 h1 step n hn
  have cr : 0 ≤ c * r := mul_nonneg hc hr
  have S : ∑ k ∈ range n, g k ≤ Λ :=
    (sum_le_sum_of_subset_of_nonneg (range_mono hn) fun k hk _ => hg k (by simpa using hk)).trans hΛ
  have q2 : q ^ 2 ≤ (c * r) ^ 2 := pow_le_pow_left₀ hq hqr 2
  have x : Real.exp (2 / (1 - θ) * ∑ k ∈ range n, g k) ≤ Real.exp (Λ / (1 - θ)) ^ 2 := by
    rw [← Real.exp_nat_mul]
    refine Real.exp_le_exp.mpr ?_
    calc 2 / (1 - θ) * ∑ k ∈ range n, g k ≤ 2 / (1 - θ) * Λ := by gcongr
      _ = _ := by push_cast; ring
  have y : 2 / (1 - θ) * (K + 2 * q ^ 2 / (1 - θ)) ≤ (3 / (1 - θ)) ^ 2 * (c * r) ^ 2 := by
    have o : 1 ≤ 1 / (1 - θ) := by rw [le_div_iff₀ δ0]; linarith
    have k1 : K ≤ 1 / (1 - θ) * (c * r) ^ 2 := hKr.trans (le_mul_of_one_le_left (sq_nonneg _) o)
    have k2 : 2 * q ^ 2 / (1 - θ) ≤ 2 / (1 - θ) * (c * r) ^ 2 := by
      rw [div_mul_eq_mul_div]; gcongr
    calc 2 / (1 - θ) * (K + 2 * q ^ 2 / (1 - θ))
        ≤ 2 / (1 - θ) * (1 / (1 - θ) * (c * r) ^ 2 + 2 / (1 - θ) * (c * r) ^ 2) := by gcongr
      _ = 6 / (1 - θ) ^ 2 * (c * r) ^ 2 := by field_simp; ring
      _ ≤ 9 / (1 - θ) ^ 2 * (c * r) ^ 2 := by gcongr; norm_num
      _ = _ := by rw [div_pow]; norm_num
  have dn : 0 ≤ D n / 2 := by linarith [hD n hn]
  have z : e n ^ 2 ≤ (3 / (1 - θ) * Real.exp (Λ / (1 - θ)) * c * r) ^ 2 := by
    calc e n ^ 2 ≤ 2 / (1 - θ) * (K + 2 * q ^ 2 / (1 - θ))
          * Real.exp (2 / (1 - θ) * ∑ k ∈ range n, g k) := by linarith
      _ ≤ (3 / (1 - θ)) ^ 2 * (c * r) ^ 2 * Real.exp (Λ / (1 - θ)) ^ 2 := by gcongr
      _ = _ := by ring
  exact le_of_sq_le_sq z (by positivity)

/-- 仮定は空でない：`a = 1`・`D n = n`・`g = 1`・`K = 1`・`θ = 1/4`・`q = 1/2`（全部の項が 0 でない）。 -/
theorem nonvacuous (n : ℕ) : (1:ℝ) + n ≤ 1 + ∑ _k ∈ range n, (1:ℝ) * 1
    + 1 / 4 * partialSups (fun _ : ℕ => (1:ℝ)) n
    + 2 * (1 / 2) * √(partialSups (fun _ : ℕ => (1:ℝ)) n + n) := by
  have p : (1:ℝ) ≤ partialSups (fun _ : ℕ => (1:ℝ)) n := le_partialSups (fun _ : ℕ => (1:ℝ)) n
  have := Real.sqrt_nonneg (partialSups (fun _ : ℕ => (1:ℝ)) n + n)
  simp only [mul_one, sum_const, card_range, nsmul_eq_mul]
  linarith

/-- `θ < 1` は外せない：`θ = 1`・`K = q = 0`・`g = 0`・`D = 0` では、どんな非負の増える列も仮定を満たす。 -/
theorem theta_one_fails (C : ℝ) : ∃ a : ℕ → ℝ, (∀ n, 0 ≤ a n) ∧
    (∀ n, a n + 0 ≤ 0 + ∑ k ∈ range n, (0:ℝ) * a k + 1 * partialSups a n
      + 2 * 0 * √(partialSups a n + 0)) ∧ ∃ n, C < a n := by
  refine ⟨fun n => n, fun n => Nat.cast_nonneg n, fun n => ?_, exists_nat_gt C⟩
  have := le_partialSups (fun n : ℕ => (n:ℝ)) n
  simpa using this

/-- 指数の増えは本物：`a n = 2ⁿ` は `θ = q = 0`・`D = 0`・`g = 1`・`K = 1` で等号。 -/
theorem growth_attained (n : ℕ) : (2:ℝ) ^ n = 1 + ∑ k ∈ range n, (1:ℝ) * 2 ^ k := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ← add_assoc, ← ih, pow_succ]; ring

end CrestFormal.L2.Gronwall

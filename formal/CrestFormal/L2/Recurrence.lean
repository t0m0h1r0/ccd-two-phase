import CrestFormal.L2.Gronwall

/-! 研究 #684（L2 の対象 4）：ノート 187 の 5 節・5.2 節の 4 の、1 歩の不等式 → 3.5 節の形の文。
散逸の割り当て（`Σω_i ≤ ½`。原文は 6 等分）、`‖ζ′‖²` の割り当て、畳む項、最大に掛かる 1 次の項の足し合わせ。
1 歩の不等式の各行の大きさは仮定で、証明していない。 -/

namespace CrestFormal.L2.Recurrence

open Finset

/-- 割り当ての 1 行：`2p√X ≤ ωX + p²/ω`。 -/
theorem absorb {p X ω : ℝ} (hω : 0 < ω) (hX : 0 ≤ X) : 2 * p * √X ≤ ω * X + p ^ 2 / ω := by
  have s := Real.sq_sqrt hX
  have e : ω * X + p ^ 2 / ω - 2 * p * √X = (ω * √X - p) ^ 2 / ω := by
    field_simp
    nlinarith [s]
  have : 0 ≤ (ω * √X - p) ^ 2 / ω := by positivity
  linarith

/-- 帯の跡の行（`‖e‖²_帯 ≤ Ch‖e‖‖e‖_{H¹}` から出る 4 乗根の積）を、最大の行と散逸の行に割る。 -/
theorem quarter_row {w μ X Y : ℝ} (hw : 0 ≤ w) (hμ : 0 < μ) :
    2 * w * √(√X * √Y) ≤ w * μ * √X + w / μ * √Y := by
  have hx := Real.sqrt_nonneg X
  have hy := Real.sqrt_nonneg Y
  have h : √(√X * √Y) ≤ (μ * √X + √Y / μ) / 2 := by
    rw [Real.sqrt_le_left (by positivity)]
    have e : ((μ * √X + √Y / μ) / 2) ^ 2 - √X * √Y = ((μ * √X - √Y / μ) / 2) ^ 2 := by
      field_simp; ring
    linarith [sq_nonneg ((μ * √X - √Y / μ) / 2)]
  calc 2 * w * √(√X * √Y) ≤ 2 * w * ((μ * √X + √Y / μ) / 2) := by gcongr
    _ = _ := by ring

variable {ι : Type*} [Fintype ι]

/-- 1 歩の不等式の和。`a = 𝓔²`、`A = τa(e_m,e_m)`、`z = ‖ζ′‖²`、`F` ＝畳む項（部分和分の端など）、
`g` ＝Grönwall の重み、`s` ＝最大に掛かる 1 次の項、`p i` ＝散逸で吸う行、`t` ＝`‖ζ′‖` で吸う行、`k` ＝足す項。 -/
theorem energy_sum (a A z F g s t k : ℕ → ℝ) (p : ι → ℕ → ℝ) (ω : ι → ℝ) (M : ℕ)
    (hA : ∀ n < M, 0 ≤ A n) (hz : ∀ n < M, 0 ≤ z n) (hs : ∀ n < M, 0 ≤ s n) (hω : ∀ i, 0 < ω i)
    (hω1 : ∑ i, ω i ≤ 1 / 2)
    (step : ∀ n < M, a (n + 1) + A n + z n ≤ a n + (F (n + 1) - F n) + g n * a n
      + 2 * s n * √(partialSups a (n + 1)) + ∑ i, 2 * p i n * √(A n) + 2 * t n * √(z n) + k n) :
    ∀ n ≤ M, a n + 1 / 2 * ∑ j ∈ range n, (A j + z j)
      ≤ a 0 + (F n - F 0) + ∑ j ∈ range n, g j * a j + 2 * (∑ j ∈ range n, s j) * √(partialSups a n)
        + ∑ j ∈ range n, (k j + ∑ i, p i j ^ 2 / ω i + 2 * t j ^ 2) := by
  intro n
  induction n with
  | zero => intro _; simp
  | succ n ih =>
    intro hn
    have i := ih (by omega)
    have st := step n (by omega)
    have r1 : ∑ i, 2 * p i n * √(A n) ≤ 1 / 2 * A n + ∑ i, p i n ^ 2 / ω i := by
      calc ∑ i, 2 * p i n * √(A n) ≤ ∑ i, (ω i * A n + p i n ^ 2 / ω i) :=
            sum_le_sum fun i _ => absorb (hω i) (hA n (by omega))
        _ = (∑ i, ω i) * A n + ∑ i, p i n ^ 2 / ω i := by rw [sum_add_distrib, sum_mul]
        _ ≤ _ := by gcongr; exact hA n (by omega)
    have r2 : 2 * t n * √(z n) ≤ 1 / 2 * z n + 2 * t n ^ 2 := by
      have := absorb (p := t n) (ω := 1 / 2) (by norm_num) (hz n (by omega))
      linarith
    have mono : √(partialSups a n) ≤ √(partialSups a (n + 1)) :=
      Real.sqrt_le_sqrt ((partialSups a).monotone (Nat.le_succ n))
    have S0 : 0 ≤ ∑ j ∈ range n, s j := sum_nonneg fun j hj => hs j (by simp at hj; omega)
    have m := mul_le_mul_of_nonneg_left mono S0
    simp only [sum_range_succ]
    linarith

/-- 187 の 3.5 節・5.2 節の 4 の形：1 歩の不等式から、誤差と散逸の上界まで。
畳む項は `|F n| ≤ θ·max a`（`θ < 1`）。 -/
theorem energy_bound (a A z F g s t k : ℕ → ℝ) (p : ι → ℕ → ℝ) (ω : ι → ℝ) (M : ℕ) (θ : ℝ)
    (ha : ∀ n ≤ M, 0 ≤ a n) (hA : ∀ n < M, 0 ≤ A n) (hz : ∀ n < M, 0 ≤ z n) (hg : ∀ n < M, 0 ≤ g n)
    (hs : ∀ n < M, 0 ≤ s n) (hk : ∀ n < M, 0 ≤ k n) (hω : ∀ i, 0 < ω i) (hω1 : ∑ i, ω i ≤ 1 / 2)
    (h0 : 0 ≤ θ) (h1 : θ < 1) (hF : ∀ n ≤ M, |F n| ≤ θ * partialSups a n)
    (step : ∀ n < M, a (n + 1) + A n + z n ≤ a n + (F (n + 1) - F n) + g n * a n
      + 2 * s n * √(partialSups a (n + 1)) + ∑ i, 2 * p i n * √(A n) + 2 * t n * √(z n) + k n) :
    let K := (1 + θ) * a 0 + ∑ j ∈ range M, (k j + ∑ i, p i j ^ 2 / ω i + 2 * t j ^ 2)
    let q := ∑ j ∈ range M, s j
    ∀ n ≤ M, a n + 1 / 4 * ∑ j ∈ range n, (A j + z j)
      ≤ 2 / (1 - θ) * (K + 2 * q ^ 2 / (1 - θ)) * Real.exp (2 / (1 - θ) * ∑ j ∈ range n, g j) := by
  intro K q n hn
  have src : ∀ j < M, 0 ≤ k j + ∑ i, p i j ^ 2 / ω i + 2 * t j ^ 2 := fun j hj =>
    add_nonneg (add_nonneg (hk j hj) (sum_nonneg fun i _ => div_nonneg (sq_nonneg _) (hω i).le))
      (by positivity)
  have D0 : ∀ n ≤ M, 0 ≤ 1 / 2 * ∑ j ∈ range n, (A j + z j) := fun n hn =>
    mul_nonneg (by norm_num) (sum_nonneg fun j hj => by
      have : j < M := by simp at hj; omega
      exact add_nonneg (hA j this) (hz j this))
  have K0 : 0 ≤ K := add_nonneg (mul_nonneg (by linarith) (ha 0 (Nat.zero_le _)))
    (sum_nonneg fun j hj => src j (by simpa using hj))
  have base := energy_sum a A z F g s t k p ω M hA hz hs hω hω1 step
  have h := Gronwall.sum_form a (fun n => 1 / 2 * ∑ j ∈ range n, (A j + z j)) g M K θ q ha D0 hg K0
    h0 h1 (fun n hn => ?_) n hn
  · have e : 1 / 4 * ∑ j ∈ range n, (A j + z j) = 1 / 2 * ∑ j ∈ range n, (A j + z j) / 2 := by
      rw [← sum_div]; ring
    have e2 : (1 / 2 * ∑ j ∈ range n, (A j + z j)) / 2 = 1 / 4 * ∑ j ∈ range n, (A j + z j) := by ring
    simp only [e2] at h
    exact h
  · have b := base n hn
    have f1 := (abs_le.mp (hF n hn)).2
    have f0 := (abs_le.mp (hF 0 (Nat.zero_le _))).1
    have p0 : partialSups a 0 = a 0 := partialSups_zero a
    rw [p0] at f0
    have sub : range n ⊆ range M := range_mono hn
    have S1 : ∑ j ∈ range n, (k j + ∑ i, p i j ^ 2 / ω i + 2 * t j ^ 2)
        ≤ ∑ j ∈ range M, (k j + ∑ i, p i j ^ 2 / ω i + 2 * t j ^ 2) :=
      sum_le_sum_of_subset_of_nonneg sub fun j hj _ => src j (by simpa using hj)
    have S2 : ∑ j ∈ range n, s j ≤ q :=
      sum_le_sum_of_subset_of_nonneg sub fun j hj _ => hs j (by simpa using hj)
    have q0 : 0 ≤ q := sum_nonneg fun j hj => hs j (by simpa using hj)
    have R : √(partialSups a n) ≤ √(partialSups a n + 1 / 2 * ∑ j ∈ range n, (A j + z j)) :=
      Real.sqrt_le_sqrt (by linarith [D0 n hn])
    have R2 : (∑ j ∈ range n, s j) * √(partialSups a n)
        ≤ q * √(partialSups a n + 1 / 2 * ∑ j ∈ range n, (A j + z j)) :=
      mul_le_mul S2 R (Real.sqrt_nonneg _) q0
    simp only [K]
    linarith

/-- 仮定は空でない：全部の行が 0 でない例（`a = A = z = g = s = p = t = 1`・`k = 2`・`F = θ = 1/4`・`ω = 1/2`）。 -/
theorem nonvacuous (n : ℕ) : (1:ℝ) + 1 + 1 ≤ 1 + (1 / 4 - 1 / 4) + 1 * 1
    + 2 * 1 * √(partialSups (fun _ : ℕ => (1:ℝ)) (n + 1)) + ∑ _i : Unit, 2 * 1 * √(1:ℝ)
    + 2 * 1 * √(1:ℝ) + 2 ∧ |(1 / 4 : ℝ)| ≤ 1 / 4 * partialSups (fun _ : ℕ => (1:ℝ)) n := by
  have p : (1:ℝ) ≤ partialSups (fun _ : ℕ => (1:ℝ)) n := le_partialSups (fun _ : ℕ => (1:ℝ)) n
  have r := Real.sqrt_nonneg (partialSups (fun _ : ℕ => (1:ℝ)) (n + 1))
  constructor
  · simp only [Real.sqrt_one, univ_unique, sum_singleton]; linarith
  · rw [abs_of_pos (by norm_num)]; linarith

end CrestFormal.L2.Recurrence

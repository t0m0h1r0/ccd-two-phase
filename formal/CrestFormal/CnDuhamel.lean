import Mathlib

/-! 研究 #685（D 7995173185 の補題 2、C の離散の形）：中点の刻みで、強制が時間の差分 `ρ_{n+1} − ρ_n` の時、
誤差は `ρ` の大きさと `log N` で抑えられる（刻みと固有値の大きさに依らない）。 -/

namespace CrestFormal.CnDuhamel

open Finset

/-- 中点の刻みの核：`z ≥ 0`、`q = |2 − z|/(2 + z)` で `4z/(2+z)² · q^k ≤ 1/(k+1)`。 -/
theorem kernel_le {z : ℝ} (hz : 0 ≤ z) (k : ℕ) :
    4 * z / (2 + z) ^ 2 * |(2 - z) / (2 + z)| ^ k ≤ 1 / (k + 1) := by
  set q : ℝ := |(2 - z) / (2 + z)| with hq
  have p : (0:ℝ) < 2 + z := by linarith
  have q0 : 0 ≤ q := abs_nonneg _
  have q1 : q ≤ 1 := by
    rw [hq, abs_div, abs_of_pos p, div_le_one p, abs_le]; constructor <;> linarith
  have e : 4 * z / (2 + z) ^ 2 = (1 - q ^ 2) / 2 := by
    rw [hq, sq_abs]; field_simp; ring
  have g : ((k:ℝ) + 1) * q ^ k ≤ ∑ j ∈ range (k + 1), q ^ j := by
    have : ∑ _j ∈ range (k + 1), q ^ k ≤ ∑ j ∈ range (k + 1), q ^ j :=
      sum_le_sum fun j hj => pow_le_pow_of_le_one q0 q1 (by simp at hj; omega)
    simpa using this
  have h : ((k:ℝ) + 1) * ((1 - q) * q ^ k) ≤ 1 := by
    have m := mul_le_mul_of_nonneg_left g (show (0:ℝ) ≤ 1 - q by linarith)
    rw [mul_neg_geom_sum] at m
    nlinarith [pow_nonneg q0 (k + 1)]
  rw [e, le_div_iff₀ (by positivity)]
  have : (1 - q ^ 2) / 2 ≤ 1 - q := by nlinarith [sq_nonneg (1 - q)]
  calc (1 - q ^ 2) / 2 * q ^ k * ((k:ℝ) + 1) ≤ (1 - q) * q ^ k * ((k:ℝ) + 1) := by gcongr
    _ = ((k:ℝ) + 1) * ((1 - q) * q ^ k) := by ring
    _ ≤ 1 := h

variable {ι : Type*} [Fintype ι]

/-- 固有の座標ごとに掛ける写像の大きさ。 -/
theorem diag_le (c : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (h : ∀ i, |c i| ≤ M) (v w : EuclideanSpace ℝ ι)
    (hw : ∀ i, w i = c i * v i) : ‖w‖ ≤ M * ‖v‖ := by
  have s : ‖w‖ ^ 2 ≤ (M * ‖v‖) ^ 2 := by
    rw [mul_pow, EuclideanSpace.norm_sq_eq, EuclideanSpace.norm_sq_eq, mul_sum]
    refine sum_le_sum fun i _ => ?_
    rw [hw i, norm_mul, mul_pow, Real.norm_eq_abs]
    gcongr
    exact h i
  exact le_of_sq_le_sq s (mul_nonneg hM (norm_nonneg _))

/-- 中点の刻み `θ_{n+1} = R θ_n − (1 + τA/2)⁻¹(ρ_{n+1} − ρ_n)`（固有の座標、`z_i = τλ_i ≥ 0`）、`θ_0 = 0` なら
`‖θ_N‖ ≤ (3 + log N) · max‖ρ_n‖`。 -/
theorem bound (z : ι → ℝ) (hz : ∀ i, 0 ≤ z i) (θ ρ : ℕ → EuclideanSpace ℝ ι) (h0 : θ 0 = 0)
    (step : ∀ n i, θ (n + 1) i
      = (2 - z i) / (2 + z i) * θ n i - 2 / (2 + z i) * (ρ (n + 1) i - ρ n i))
    (N : ℕ) (hN : 1 ≤ N) {M : ℝ} (hρ : ∀ n ≤ N, ‖ρ n‖ ≤ M) : ‖θ N‖ ≤ (3 + Real.log N) * M := by
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hρ 0 (Nat.zero_le _))
  set R : ι → ℝ := fun i => (2 - z i) / (2 + z i) with hR
  set c : ι → ℝ := fun i => 2 / (2 + z i) with hc
  have p : ∀ i, (0:ℝ) < 2 + z i := fun i => by linarith [hz i]
  have c1 : ∀ i, |c i| ≤ 1 := fun i => by
    rw [hc, abs_of_pos (div_pos two_pos (p i)), div_le_one (p i)]; linarith [hz i]
  have R1 : ∀ i, |R i| ≤ 1 := fun i => by
    rw [hR, abs_div, abs_of_pos (p i), div_le_one (p i), abs_le]; constructor <;> linarith [hz i]
  have cR : ∀ i, c i * (1 - R i) = 4 * z i / (2 + z i) ^ 2 := fun i => by
    have := (p i).ne'
    simp only [hc, hR]; field_simp; ring
  -- 部分和分の形（座標ごと、長さ `n + 1`）
  have form : ∀ n i, θ (n + 1) i = -(c i * ρ (n + 1) i) + c i * R i ^ n * ρ 0 i
      + ∑ m ∈ range n, c i * (1 - R i) * R i ^ (n - 1 - m) * ρ (m + 1) i := by
    intro n i
    induction n with
    | zero =>
      rw [step 0 i, h0]; simp [hc]; ring
    | succ n ih =>
      have s : ∑ m ∈ range n, c i * (1 - R i) * R i ^ (n + 1 - 1 - m) * ρ (m + 1) i
          = R i * ∑ m ∈ range n, c i * (1 - R i) * R i ^ (n - 1 - m) * ρ (m + 1) i := by
        rw [mul_sum]
        refine sum_congr rfl fun m hm => ?_
        have e : n + 1 - 1 - m = (n - 1 - m) + 1 := by simp at hm; omega
        rw [e, pow_succ]; ring
      rw [step (n + 1) i, ih, sum_range_succ, s]
      have e0 : n + 1 - 1 - n = 0 := by omega
      rw [e0, pow_zero]
      simp only [hR, hc, pow_succ]
      ring
  obtain ⟨n, rfl⟩ : ∃ n, N = n + 1 := ⟨N - 1, by omega⟩
  -- 3 つの項の大きさ
  let a : EuclideanSpace ℝ ι := WithLp.toLp 2 fun i => -(c i * ρ (n + 1) i)
  let b : EuclideanSpace ℝ ι := WithLp.toLp 2 fun i => c i * R i ^ n * ρ 0 i
  let d : ℕ → EuclideanSpace ℝ ι := fun m =>
    WithLp.toLp 2 fun i => c i * (1 - R i) * R i ^ (n - 1 - m) * ρ (m + 1) i
  have e : θ (n + 1) = a + b + ∑ m ∈ range n, d m := by
    ext i
    simp [form n i, a, b, d, Finset.sum_apply]
  have ha : ‖a‖ ≤ M := by
    have := diag_le (fun i => -c i) zero_le_one (fun i => by rw [abs_neg]; exact c1 i) (ρ (n + 1)) a
      (fun i => by simp [a])
    exact this.trans (by rw [one_mul]; exact hρ _ le_rfl)
  have hb : ‖b‖ ≤ M := by
    have := diag_le (fun i => c i * R i ^ n) zero_le_one (fun i => by
      rw [abs_mul, abs_pow]
      exact mul_le_one₀ (c1 i) (pow_nonneg (abs_nonneg _) _) (pow_le_one₀ (abs_nonneg _) (R1 i)))
      (ρ 0) b (fun i => by simp [b])
    exact this.trans (by rw [one_mul]; exact hρ _ (Nat.zero_le _))
  have hd : ∀ m ∈ range n, ‖d m‖ ≤ 1 / (((n - 1 - m : ℕ) : ℝ) + 1) * M := by
    intro m hm
    have := diag_le (fun i => c i * (1 - R i) * R i ^ (n - 1 - m))
      (show (0:ℝ) ≤ 1 / (((n - 1 - m : ℕ) : ℝ) + 1) by positivity) (fun i => by
        rw [abs_mul, abs_pow, cR i, abs_of_nonneg (div_nonneg (by linarith [hz i]) (sq_nonneg _))]
        exact kernel_le (hz i) _) (ρ (m + 1)) (d m) (fun i => by simp [d])
    refine this.trans (mul_le_mul_of_nonneg_left (hρ _ ?_) (by positivity))
    simp at hm; omega
  have hs : ∑ m ∈ range n, 1 / (((n - 1 - m : ℕ) : ℝ) + 1) ≤ 1 + Real.log (n + 1 : ℕ) := by
    rw [sum_range_reflect (fun k : ℕ => 1 / ((k : ℝ) + 1)) n]
    have h1 : ∑ k ∈ range n, 1 / ((k : ℝ) + 1) = (harmonic n : ℝ) := by
      simp [harmonic, one_div]
    have h2 : (harmonic n : ℝ) ≤ harmonic (n + 1) := by
      rw [harmonic_succ]; push_cast; exact le_add_of_nonneg_right (by positivity)
    rw [h1]; exact h2.trans (harmonic_le_one_add_log (n + 1))
  rw [e]
  calc ‖a + b + ∑ m ∈ range n, d m‖ ≤ ‖a‖ + ‖b‖ + ‖∑ m ∈ range n, d m‖ := norm_add₃_le
    _ ≤ M + M + ∑ m ∈ range n, ‖d m‖ := by gcongr; exact norm_sum_le _ _
    _ ≤ M + M + ∑ m ∈ range n, 1 / (((n - 1 - m : ℕ) : ℝ) + 1) * M := by
        gcongr with m hm; exact hd m hm
    _ ≤ M + M + (1 + Real.log (n + 1 : ℕ)) * M := by
        rw [← sum_mul]; gcongr
    _ = (3 + Real.log (n + 1 : ℕ)) * M := by ring

end CrestFormal.CnDuhamel

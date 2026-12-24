import CrestFormal.L2.Gronwall

/-! 研究 #684（L2）：ノート 187 の 6 節の帰納（循環しない事）と、186 の 16.4 節の「A の定理」の窓ごとの縮みの骨。
1 歩・1 窓の不等式が「それより前の誤差が小さい」時にだけ成る形で、定数 `C₁` が帰納の定数 `Kb` に依らない時に閉じる。
どちらも、不等式そのものと、`C₁` が `Kb` に依らない事は仮定で、CREST で成る事は含まない。 -/

namespace CrestFormal.L2.Bootstrap

open Finset

/-- 6 節の帰納。番号 `n` の不等式は、`n` より前の全部で `𝓔_k ≤ Kb·r` の時にだけ使える（`step` の前提）。
`C₁ = 3/(1−θ)·exp(Λ/(1−θ))·c ≤ Kb` なら、全部の `n ≤ M` で `𝓔_n ≤ C₁ r ≤ Kb·r`。
`c`・`θ`・`Λ`・`K`・`q` は `Kb` より先に決まる数として置く（`Kb` に依るなら、この補題は使えない）。 -/
theorem induction_closes (e D g : ℕ → ℝ) (M : ℕ) (K θ q c r Λ Kb : ℝ) (hD : ∀ n ≤ M, 0 ≤ D n)
    (hg : ∀ n < M, 0 ≤ g n) (hK : 0 ≤ K) (h0 : 0 ≤ θ) (h1 : θ < 1) (hq : 0 ≤ q) (hc : 0 ≤ c)
    (hr : 0 ≤ r) (hKr : K ≤ (c * r) ^ 2) (hqr : q ≤ c * r) (hΛ : ∑ k ∈ range M, g k ≤ Λ)
    (hKb : 3 / (1 - θ) * Real.exp (Λ / (1 - θ)) * c ≤ Kb)
    (step : ∀ n ≤ M, (∀ k < n, e k ≤ Kb * r) → e n ^ 2 + D n ≤ K + ∑ k ∈ range n, g k * e k ^ 2
      + θ * partialSups (fun k => e k ^ 2) n + 2 * q * √(partialSups (fun k => e k ^ 2) n + D n)) :
    ∀ n ≤ M, e n ≤ 3 / (1 - θ) * Real.exp (Λ / (1 - θ)) * c * r := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    intro hn
    have prev : ∀ k < n, e k ≤ Kb * r := fun k hk =>
      (ih k hk (by omega)).trans (mul_le_mul_of_nonneg_right hKb hr)
    have S : ∑ k ∈ range n, g k ≤ Λ :=
      (sum_le_sum_of_subset_of_nonneg (range_mono hn) fun k hk _ => hg k (by simpa using hk)).trans hΛ
    exact Gronwall.error_form e D g n K θ q c r Λ (fun k hk => hD k (hk.trans hn))
      (fun k hk => hg k (by omega)) hK h0 h1 hq hc hr hKr hqr S
      (fun j hj => step j (hj.trans hn) fun k hk => prev k (by omega)) n le_rfl

/-- 窓ごとの縮み：`H_{j+1} ≤ ρH_j + s`（`ρ < 1`）なら `H_j ≤ ρ^j H_0 + s/(1−ρ)`。足す項は窓の数に依らない。
縮みは `H_j ≤ R` の間だけ成ればよい（`H_0 ≤ R`・`ρR + s ≤ R`）。 -/
theorem window_contraction (H : ℕ → ℝ) {ρ s R : ℝ} (h0 : 0 ≤ ρ) (h1 : ρ < 1) (hs : 0 ≤ s)
    (start : H 0 ≤ R) (room : ρ * R + s ≤ R) (step : ∀ j, H j ≤ R → H (j + 1) ≤ ρ * H j + s) (j : ℕ) :
    H j ≤ R ∧ H j ≤ ρ ^ j * H 0 + s / (1 - ρ) := by
  have p : 0 < 1 - ρ := by linarith
  induction j with
  | zero => exact ⟨start, by simpa using div_nonneg hs p.le⟩
  | succ j ih =>
    have h := step j ih.1
    refine ⟨h.trans (le_trans (by gcongr; exact ih.1) room), h.trans ?_⟩
    calc ρ * H j + s ≤ ρ * (ρ ^ j * H 0 + s / (1 - ρ)) + s := by gcongr; exact ih.2
      _ = _ := by field_simp; ring

/-- `ρ = 1` では足す項が窓の数だけ積もる（`H_j = j·s`）：T に依らない上界には、縮みが要る。 -/
theorem no_contraction_grows (s : ℝ) (hs : 0 < s) (C : ℝ) :
    ∃ H : ℕ → ℝ, H 0 = 0 ∧ (∀ j, H (j + 1) ≤ 1 * H j + s) ∧ ∃ j, C < H j := by
  refine ⟨fun j => j * s, by simp, fun j => le_of_eq (by push_cast; ring), ?_⟩
  obtain ⟨j, hj⟩ := exists_nat_gt (C / s)
  exact ⟨j, (div_lt_iff₀ hs).mp hj⟩

/-- `C₁` が帰納の定数に依ると、帰納は閉じない：`e_n ≤ 2·Kb·r` の型の結論からは、どの `Kb > 0` でも `e_n ≤ Kb·r` は出ない。 -/
theorem circular_fails (Kb r : ℝ) (hK : 0 < Kb) (hr : 0 < r) :
    ∃ e : ℕ → ℝ, (∀ n, (∀ k < n, e k ≤ Kb * r) → e n ≤ 2 * Kb * r) ∧ ¬ ∀ n, e n ≤ Kb * r := by
  have p : 0 < Kb * r := mul_pos hK hr
  exact ⟨fun _ => 2 * Kb * r, fun _ _ => le_rfl, fun h => by have := h 0; linarith⟩

/-- 縮みの仮定は空でない：`H_j = 2 − 2^{−j}`、`ρ = 1/2`・`s = 1`・`R = 2`。 -/
theorem nonvacuous : (2 - (1 / 2 : ℝ) ^ 0 ≤ 2) ∧ (1 / 2 : ℝ) * 2 + 1 ≤ 2 ∧
    ∀ j : ℕ, 2 - (1 / 2 : ℝ) ^ (j + 1) ≤ 1 / 2 * (2 - (1 / 2) ^ j) + 1 := by
  refine ⟨by norm_num, by norm_num, fun j => le_of_eq (by rw [pow_succ]; ring)⟩

end CrestFormal.L2.Bootstrap

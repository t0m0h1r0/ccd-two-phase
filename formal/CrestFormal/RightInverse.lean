import Mathlib

/-! 研究 #685（B 7981691764 の C の (ii)）：界面の積率の原始関数の形、近い右逆からの右逆、拘束の保存と誤差、平均と跳びの直交。 -/

namespace CrestFormal.RightInverse

open scoped InnerProductSpace
open intervalIntegral

/-- ① 閉じた曲線の部分積分（助変数 `[0, L]`、両端の値が同じ）。法線の積率 `∮μ ∂ψ` は `−∮(∂μ) ψ`。 -/
theorem moment_parts {μ μ' ψ ψ' : ℝ → ℝ} {L : ℝ} (hμ : ∀ x, HasDerivAt μ (μ' x) x)
    (hψ : ∀ x, HasDerivAt ψ (ψ' x) x) (cμ : Continuous μ') (cψ : Continuous ψ')
    (pμ : μ L = μ 0) (pψ : ψ L = ψ 0) :
    (∫ x in (0:ℝ)..L, μ x * ψ' x) = -∫ x in (0:ℝ)..L, μ' x * ψ x := by
  rw [integral_mul_deriv_eq_deriv_mul (fun x _ => hμ x) (fun x _ => hψ x)
    (cμ.intervalIntegrable _ _) (cψ.intervalIntegrable _ _), pμ, pψ]
  ring

/-- ①' 定数の乗数は `∂ψ` を見ない：`μ` に定数を足しても積率は同じ。 -/
theorem moment_const {μ ψ ψ' : ℝ → ℝ} {L : ℝ} (cμ : Continuous μ) (hψ : ∀ x, HasDerivAt ψ (ψ' x) x)
    (cψ : Continuous ψ') (pψ : ψ L = ψ 0) (c : ℝ) :
    (∫ x in (0:ℝ)..L, (μ x + c) * ψ' x) = ∫ x in (0:ℝ)..L, μ x * ψ' x := by
  have h0 : (∫ x in (0:ℝ)..L, ψ' x) = 0 := by
    rw [integral_eq_sub_of_hasDerivAt (fun x _ => hψ x) (cψ.intervalIntegrable _ _), pψ, sub_self]
  have i1 : IntervalIntegrable (fun x => μ x * ψ' x) MeasureTheory.volume 0 L :=
    (cμ.mul cψ).intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun x => c * ψ' x) MeasureTheory.volume 0 L :=
    (continuous_const.mul cψ).intervalIntegrable _ _
  simp only [add_mul]
  rw [integral_add i1 i2, integral_const_mul, h0, mul_zero, add_zero]

section
variable {V D : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup D] [NormedSpace ℝ D]

/-- ② 近い右逆 `R₀`（`‖1 − B R₀‖ ≤ q < 1`）が在れば、右逆 `R` が在り、大きさは `‖R₀‖/(1−q)` 以下。 -/
theorem right_inverse [CompleteSpace D] (B : V →L[ℝ] D) (R0 : D →L[ℝ] V) {q : ℝ} (hq : q < 1)
    (h : ‖1 - B.comp R0‖ ≤ q) :
    ∃ R : D →L[ℝ] V, B.comp R = 1 ∧ ∀ g, ‖R g‖ ≤ ‖R0‖ / (1 - q) * ‖g‖ := by
  set T : D →L[ℝ] D := B.comp R0 with hT
  have hu : IsUnit T := by
    have := isUnit_one_sub_of_norm_lt_one (x := 1 - T) (lt_of_le_of_lt h hq)
    rwa [sub_sub_cancel] at this
  obtain ⟨u, hu⟩ := hu
  set S : D →L[ℝ] D := ((u⁻¹ : (D →L[ℝ] D)ˣ) : D →L[ℝ] D) with hS
  have hTS : T * S = 1 := by rw [← hu, hS]; exact u.mul_inv
  refine ⟨R0.comp S, ?_, fun g => ?_⟩
  · rw [← ContinuousLinearMap.comp_assoc, ← hT]; exact hTS
  · have hy : T (S g) = g := by
      have := congrArg (fun f : D →L[ℝ] D => f g) hTS
      simpa using this
    have h1 : S g = g + (1 - T) (S g) := by simp [hy]
    have h2 : ‖S g‖ ≤ ‖g‖ + q * ‖S g‖ :=
      calc ‖S g‖ = ‖g + (1 - T) (S g)‖ := by rw [← h1]
        _ ≤ ‖g‖ + ‖(1 - T) (S g)‖ := norm_add_le _ _
        _ ≤ ‖g‖ + q * ‖S g‖ := by gcongr; exact (1 - T).le_of_opNorm_le h _
    have h3 : ‖S g‖ ≤ ‖g‖ / (1 - q) := by
      rw [le_div_iff₀ (by linarith)]; nlinarith
    calc ‖R0 (S g)‖ ≤ ‖R0‖ * ‖S g‖ := R0.le_opNorm _
      _ ≤ ‖R0‖ * (‖g‖ / (1 - q)) := by gcongr
      _ = ‖R0‖ / (1 - q) * ‖g‖ := by ring

/-- ③ 右逆 `R` で直すと拘束 `B z = 0` を満たし、`B u = 0` の `u` との差は、直す前の差と、直しの大きさの和以下。 -/
theorem correct_bound (B : V →L[ℝ] D) (R : D →L[ℝ] V) (hR : B.comp R = 1) {C : ℝ}
    (hC : ∀ g, ‖R g‖ ≤ C * ‖g‖) (u v : V) (hu : B u = 0) :
    B (v - R (B v)) = 0 ∧ ‖u - (v - R (B v))‖ ≤ ‖u - v‖ + C * ‖B (v - u)‖ := by
  have hBR : ∀ g, B (R g) = g := fun g => by
    have := congrArg (fun f : D →L[ℝ] D => f g) hR
    simpa using this
  refine ⟨by rw [map_sub, hBR, sub_self], ?_⟩
  have e : B v = B (v - u) := by rw [map_sub, hu, sub_zero]
  have s : u - (v - R (B v)) = (u - v) + R (B (v - u)) := by rw [← e]; abel
  rw [s]
  exact (norm_add_le _ _).trans (by gcongr; exact hC _)

/-- ③' 拘束を満たす `v` は直しで替わらない。 -/
theorem correct_id (B : V →L[ℝ] D) (R : D →L[ℝ] V) (v : V) (hv : B v = 0) : v - R (B v) = v := by
  rw [hv, map_zero, sub_zero]

end

/-- ④ 重み `ρ_α/(ρ_L+ρ_H)` の平均 `A` と跳び `J`：相の値は `A ± wJ` に分かれ、密度の 2 次形式は交差の項なしに分かれる。 -/
theorem mean_jump {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] (ρL ρH : ℝ)
    (hs : ρL + ρH ≠ 0) (vL vH A J : H)
    (hA : A = (ρL / (ρL + ρH)) • vL + (ρH / (ρL + ρH)) • vH) (hJ : J = vL - vH) :
    vL = A + (ρH / (ρL + ρH)) • J ∧ vH = A - (ρL / (ρL + ρH)) • J ∧
      ρL * ‖vL‖ ^ 2 + ρH * ‖vH‖ ^ 2 = (ρL + ρH) * ‖A‖ ^ 2 + ρL * ρH / (ρL + ρH) * ‖J‖ ^ 2 := by
  have w : ρL / (ρL + ρH) + ρH / (ρL + ρH) = 1 := by rw [← add_div, div_self hs]
  have eL : vL = A + (ρH / (ρL + ρH)) • J := by
    have : A + (ρH / (ρL + ρH)) • J = (ρL / (ρL + ρH) + ρH / (ρL + ρH)) • vL := by
      rw [hA, hJ, add_smul, smul_sub]; abel
    rw [this, w, one_smul]
  have eH : vH = A - (ρL / (ρL + ρH)) • J := by
    have : A - (ρL / (ρL + ρH)) • J = (ρL / (ρL + ρH) + ρH / (ρL + ρH)) • vH := by
      rw [hA, hJ, add_smul, smul_sub]; abel
    rw [this, w, one_smul]
  refine ⟨eL, eH, ?_⟩
  rw [eL, eH, norm_add_sq_real, norm_sub_sq_real]
  simp only [norm_smul, inner_smul_right, mul_pow, Real.norm_eq_abs, sq_abs]
  field_simp
  ring

end CrestFormal.RightInverse

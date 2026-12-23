import CrestFormal.Projection
import CrestFormal.EnergyForm

/-! 研究 #685 の (29)(30)（B 7978245994、命題の形 E 7978289388）：1 歩の保存とエネルギー（定理 D の有限次元の形）と継ぎ目。
3 つの配置は 1 つの内積の空間 `H` に同じと見なす（運びは等長で、定数は定数に写る、という仮定に当たる）。 -/

namespace CrestFormal.StepTheorem

open scoped InnerProductSpace

variable {H C : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [NormedAddCommGroup C] [InnerProductSpace ℝ C]

/-- `Πk = k − (⟨n,k⟩/⟨n,d⟩) d`。 -/
noncomputable def proj (n d k : C) : C := k - (⟪n, k⟫_ℝ / ⟪n, d⟫_ℝ) • d

/-- 段の式と面積の条件から：`τ⟨ḡ, Π(K y_m)⟩ = L₁ − L₀`。 -/
theorem work (g n d c0 c1 k : C) (τ lam L0 L1 : ℝ) (hd : ⟪n, d⟫_ℝ ≠ 0) (hc : c1 = c0 + τ • k + lam • d)
    (ha : ⟪n, c1 - c0⟫_ℝ = 0) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0) : τ * ⟪g, proj n d k⟫_ℝ = L1 - L0 := by
  have e : c1 - c0 = τ • k + lam • d := by rw [hc]; abel
  rw [e, inner_add_right, real_inner_smul_right, real_inner_smul_right] at ha hg
  have hl : lam = -(τ * ⟪n, k⟫_ℝ) / ⟪n, d⟫_ℝ := by
    rw [eq_div_iff hd]; linarith
  rw [← hg, proj, inner_sub_right, real_inner_smul_right, hl]
  field_simp
  ring

/-- (29b)(29c)(29d)：1 歩の段の式・面積の条件・射影から、エネルギーの不等式・運動量・一様な流れ。
(29a)（相の質量）と解の存在は含まない。 -/
theorem step_theorem (Zm Z1 : Submodule ℝ H) [Z1.HasOrthogonalProjection] (ym y0 f y1 : H) (hym : ym ∈ Zm)
    (a : H →ₗ[ℝ] H →ₗ[ℝ] ℝ) (ha : ∀ v, 0 ≤ a v v) (K : H →ₗ[ℝ] C) (g n d c0 c1 : C) (γ τ lam L0 L1 : ℝ)
    (hτ : 0 ≤ τ) (hd : ⟪n, d⟫_ℝ ≠ 0)
    (heq : ∀ v ∈ Zm, ⟪ym - y0, v⟫_ℝ + (τ / 2) * a ym v
      = -(τ / 2) * γ * ⟪g, proj n d (K v)⟫_ℝ + (τ / 2) * ⟪f, v⟫_ℝ)
    (hc : c1 = c0 + τ • K ym + lam • d) (hA : ⟪n, c1 - c0⟫_ℝ = 0) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0)
    (hy1 : y1 = Z1.starProjection ((2 : ℝ) • ym - y0)) :
    (∀ G0 G1 : ℝ, τ * ⟪f, ym⟫_ℝ = -(G1 - G0) →
      1 / 2 * ‖y1‖ ^ 2 + γ * L1 + G1 ≤ 1 / 2 * ‖y0‖ ^ 2 + γ * L0 + G0 - τ * a ym ym) ∧
    (∀ e ∈ Zm, e ∈ Z1 → a ym e = 0 → ⟪g, proj n d (K e)⟫_ℝ = 0 → ⟪y1, e⟫_ℝ = ⟪y0, e⟫_ℝ + τ * ⟪f, e⟫_ℝ) ∧
    (∀ E : Submodule ℝ H, E ≤ Zm → E ≤ Z1 → (∀ e ∈ E, a ym e = 0) → (∀ e ∈ E, ⟪g, proj n d (K e)⟫_ℝ = 0) →
      f = 0 → 0 ≤ γ * (L1 - L0) → y0 ∈ E → y1 = y0) := by
  have w := work g n d c0 c1 (K ym) τ lam L0 L1 hd hc hA hg
  have en : ‖y1‖ ^ 2 ≤ ‖y0‖ ^ 2 - 2 * τ * a ym ym - 2 * γ * (L1 - L0) + 2 * τ * ⟪f, ym⟫_ℝ := by
    have h1 := Projection.energy_nonincreasing Z1 ((2 : ℝ) • ym - y0)
    rw [← hy1] at h1
    have h2 : ‖(2 : ℝ) • ym - y0‖ ^ 2 = ‖y0‖ ^ 2 + 4 * ⟪ym - y0, ym⟫_ℝ := by
      rw [norm_sub_sq_real, norm_smul, mul_pow, inner_sub_left, real_inner_self_eq_norm_sq,
        real_inner_smul_left, real_inner_comm ym y0, Real.norm_ofNat]
      ring
    have h3 := heq ym hym
    have h4 : (τ / 2) * γ * ⟪g, proj n d (K ym)⟫_ℝ = γ * (L1 - L0) / 2 := by
      rw [← w]; ring
    linarith
  have mom : ∀ e ∈ Zm, e ∈ Z1 → a ym e = 0 → ⟪g, proj n d (K e)⟫_ℝ = 0 →
      ⟪y1, e⟫_ℝ = ⟪y0, e⟫_ℝ + τ * ⟪f, e⟫_ℝ := by
    intro e em e1 ae ge
    have h := heq e em
    rw [ae, ge, inner_sub_left] at h
    rw [hy1, Projection.balance_of_mem Z1 e _ e1, inner_sub_left, real_inner_smul_left]
    linarith
  refine ⟨fun G0 G1 hG => by linarith, mom, fun E Em E1 ae ge hf hγ h0 => ?_⟩
  have m := mom y0 (Em h0) (E1 h0) (ae _ h0) (ge _ h0)
  rw [hf, inner_zero_left, mul_zero, add_zero, real_inner_self_eq_norm_sq] at m
  rw [hf, inner_zero_left, mul_zero, add_zero] at en
  have diss : 0 ≤ τ * a ym ym := mul_nonneg hτ (ha _)
  have : ‖y1 - y0‖ ^ 2 ≤ 0 := by
    rw [norm_sub_sq_real, m]; linarith
  have : ‖y1 - y0‖ = 0 := pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm this (sq_nonneg _))
  exact sub_eq_zero.mp (norm_eq_zero.mp this)

/-- (30) 継ぎ目つきの n 歩：`T'` は歩の終わりの、古い計量の運動エネルギー。 -/
theorem seam_growth (T T' Φ ε : ℕ → ℝ) (hε : ∀ n, 0 ≤ ε n) (hΦ : ∀ n, 0 ≤ Φ n)
    (step : ∀ n, T' n + Φ (n + 1) ≤ T n + Φ n) (seam : ∀ n, T (n + 1) ≤ (1 + ε n) * T' n) (N : ℕ) :
    T N + Φ N ≤ (∏ n ∈ Finset.range N, (1 + ε n)) * (T 0 + Φ 0) := by
  refine EnergyForm.growth_product (fun n => T n + Φ n) ε N (fun n _ => ?_) fun n _ => by have := hε n; linarith
  have h1 := seam n
  have h2 := mul_le_mul_of_nonneg_left (step n) (show 0 ≤ 1 + ε n by have := hε n; linarith)
  have h3 := mul_nonneg (hε n) (hΦ (n + 1))
  nlinarith

end CrestFormal.StepTheorem

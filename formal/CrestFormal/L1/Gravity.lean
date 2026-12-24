import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-! 研究 #684（対象 6。原文 D4 8016705048 の 1・2 節、確かめ E 8016735921）：重力の位置エネルギーの離散の勾配。
`E` は位置エネルギー `[ρ]g∫y`、`A c = B c c` は囲む面積（2 次）、`k = [ρ]g`。線分の上の平均の勾配
`ḡ·v = ∫₀¹ DE(c₀ + θΔc)·v dθ`。面積の求積が厳密である事（`E`・`A` がこの形である事）は仮定。
重力は方式に入れていない（〔切〕のまま）。この文は「入れるなら両立する形が在る」までで、採用の文ではない。 -/

namespace CrestFormal.L1.Gravity

open scoped InnerProductSpace
open intervalIntegral

variable {C : Type*} [NormedAddCommGroup C] [InnerProductSpace ℝ C]

/-- 線分の上の平均の勾配。 -/
noncomputable def meanGrad (E : C → ℝ) (c0 c1 v : C) : ℝ :=
  ∫ θ in (0:ℝ)..1, fderiv ℝ E (c0 + θ • (c1 - c0)) v

/-- 割線の性質：`ḡ·(c₁ − c₀) = E(c₁) − E(c₀)`。 -/
theorem secant (E : C → ℝ) (hE : ContDiff ℝ 1 E) (c0 c1 : C) : meanGrad E c0 c1 (c1 - c0) = E c1 - E c0 := by
  have hd : ∀ θ : ℝ, HasDerivAt (fun θ : ℝ => E (c0 + θ • (c1 - c0)))
      (fderiv ℝ E (c0 + θ • (c1 - c0)) (c1 - c0)) θ := by
    intro θ
    have h1 : HasDerivAt (fun θ : ℝ => c0 + θ • (c1 - c0)) (c1 - c0) θ := by
      simpa using ((hasDerivAt_id θ).smul_const (c1 - c0)).const_add c0
    exact ((hE.differentiable one_ne_zero _).hasFDerivAt).comp_hasDerivAt θ h1
  have hc : Continuous fun θ : ℝ => fderiv ℝ E (c0 + θ • (c1 - c0)) (c1 - c0) :=
    ((hE.continuous_fderiv one_ne_zero).comp (by fun_prop)).clm_apply continuous_const
  rw [meanGrad, integral_eq_sub_of_hasDerivAt (fun θ _ => hd θ) (hc.intervalIntegrable _ _)]
  simp

/-- 並進で `E` が `s·k·A` だけ替わるなら、並進の向きの微分は `k·A`。 -/
theorem deriv_translation (E A : C → ℝ) (hE : ContDiff ℝ 1 E) (k : ℝ) (e : C)
    (hT : ∀ c, ∀ s : ℝ, E (c + s • e) = E c + s * (k * A c)) (c : C) : fderiv ℝ E c e = k * A c := by
  have h1 : HasDerivAt (fun s : ℝ => c + s • e) e 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).smul_const e).const_add c
  have h2 : HasDerivAt (fun s : ℝ => E (c + s • e)) (fderiv ℝ E (c + (0:ℝ) • e) e) 0 :=
    ((hE.differentiable one_ne_zero _).hasFDerivAt).comp_hasDerivAt (0:ℝ) h1
  rw [zero_smul, add_zero] at h2
  have h3 : HasDerivAt (fun s : ℝ => E (c + s • e)) (k * A c) 0 := by
    have : (fun s : ℝ => E (c + s • e)) = fun s => E c + s * (k * A c) := funext fun s => hT c s
    rw [this]
    simpa using ((hasDerivAt_id (0:ℝ)).mul_const (k * A c)).const_add (E c)
  exact h2.unique h3

/-- 鉛直の並進との対：`ḡ·e_y = k((A₀ + A₁)/2 − A(Δc)/6)`。両端の面積が同じでも、`A(Δc)` の分だけ合わない。 -/
theorem vertical (E : C → ℝ) (hE : ContDiff ℝ 1 E) (B : C →ₗ[ℝ] C →ₗ[ℝ] ℝ) (k : ℝ) (e : C)
    (hT : ∀ c, ∀ s : ℝ, E (c + s • e) = E c + s * (k * B c c)) (c0 c1 : C) :
    meanGrad E c0 c1 e = k * ((B c0 c0 + B c1 c1) / 2 - B (c1 - c0) (c1 - c0) / 6) := by
  set D := c1 - c0 with hD
  have h1 : ∀ θ : ℝ, fderiv ℝ E (c0 + θ • D) e
      = k * B c0 c0 + θ * (k * (B c0 D + B D c0)) + θ ^ 2 * (k * B D D) := by
    intro θ
    rw [deriv_translation E (fun c => B c c) hE k e hT]
    simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul]
    ring
  have h2 : B c1 c1 = B c0 c0 + (B c0 D + B D c0) + B D D := by
    have : c1 = c0 + D := by rw [hD]; abel
    rw [this]
    simp only [map_add, LinearMap.add_apply]
    ring
  have i1 : IntervalIntegrable (fun θ : ℝ => k * B c0 c0 + θ * (k * (B c0 D + B D c0))) MeasureTheory.volume 0 1 :=
    (by fun_prop : Continuous fun θ : ℝ => k * B c0 c0 + θ * (k * (B c0 D + B D c0))).intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun θ : ℝ => θ ^ 2 * (k * B D D)) MeasureTheory.volume 0 1 :=
    (by fun_prop : Continuous fun θ : ℝ => θ ^ 2 * (k * B D D)).intervalIntegrable _ _
  have i3 : IntervalIntegrable (fun θ : ℝ => θ * (k * (B c0 D + B D c0))) MeasureTheory.volume 0 1 :=
    (by fun_prop : Continuous fun θ : ℝ => θ * (k * (B c0 D + B D c0))).intervalIntegrable _ _
  have key : meanGrad E c0 c1 e = ∫ θ in (0:ℝ)..1,
      (k * B c0 c0 + θ * (k * (B c0 D + B D c0)) + θ ^ 2 * (k * B D D)) := integral_congr fun θ _ => h1 θ
  rw [key, integral_add i1 i2, integral_add intervalIntegrable_const i3, integral_mul_const, integral_mul_const,
    integral_mul_const, integral_const, integral_id, integral_pow, h2]
  norm_num
  ring

/-- **両立する勾配**：`ḡ′ = ḡ + (k/6)A(Δc)·z`、`z ⟂ Δc, e_x`、`⟨z, e_y⟩ = 1` は、割線の性質・水平・鉛直の全部を満たす
（面積の条件 `A₀ = A₁` の下で `ḡ′·e_y = kA₀`）。 -/
theorem compatible (E : C → ℝ) (hE : ContDiff ℝ 1 E) (B : C →ₗ[ℝ] C →ₗ[ℝ] ℝ) (k : ℝ) (ex ey z : C)
    (hx : ∀ c, ∀ s : ℝ, E (c + s • ex) = E c)
    (hy : ∀ c, ∀ s : ℝ, E (c + s • ey) = E c + s * (k * B c c)) (c0 c1 : C) (hA : B c1 c1 = B c0 c0)
    (z1 : ⟪z, c1 - c0⟫_ℝ = 0) (z2 : ⟪z, ex⟫_ℝ = 0) (z3 : ⟪z, ey⟫_ℝ = 1) :
    let g' := fun v => meanGrad E c0 c1 v + k / 6 * B (c1 - c0) (c1 - c0) * ⟪z, v⟫_ℝ
    g' (c1 - c0) = E c1 - E c0 ∧ g' ex = 0 ∧ g' ey = k * B c0 c0 := by
  refine ⟨?_, ?_, ?_⟩
  · change meanGrad E c0 c1 (c1 - c0) + _ * ⟪z, c1 - c0⟫_ℝ = _
    rw [secant E hE, z1, mul_zero, add_zero]
  · change meanGrad E c0 c1 ex + _ * ⟪z, ex⟫_ℝ = _
    have h : meanGrad E c0 c1 ex = 0 := by
      have := vertical E hE 0 0 ex (fun c s => by rw [hx]; simp) c0 c1
      simpa using this
    rw [h, z2, mul_zero, add_zero]
  · change meanGrad E c0 c1 ey + _ * ⟪z, ey⟫_ℝ = _
    rw [vertical E hE B k ey hy, z3, hA]
    ring

/-- `e_y` が `e_x` と `Δc` の張る空間に無ければ、上の `z` は在る。 -/
theorem exists_dir (ex ey D : C) (h : ey ∉ Submodule.span ℝ {ex, D}) :
    ∃ z : C, ⟪z, D⟫_ℝ = 0 ∧ ⟪z, ex⟫_ℝ = 0 ∧ ⟪z, ey⟫_ℝ = 1 := by
  set S := Submodule.span ℝ ({ex, D} : Set C) with hS
  have : FiniteDimensional ℝ S := FiniteDimensional.span_of_finite ℝ (Set.toFinite _)
  set w := ey - S.starProjection ey with hw
  have wo : w ∈ Sᗮ := Submodule.sub_starProjection_mem_orthogonal _
  have w0 : w ≠ 0 := by
    intro h0
    exact h (by rw [sub_eq_zero.mp h0]; exact S.starProjection_apply_mem ey)
  have we : ⟪w, ey⟫_ℝ = ‖w‖ ^ 2 := by
    have : ey = w + S.starProjection ey := by rw [hw]; abel
    conv_lhs => rw [this]
    rw [inner_add_right, real_inner_self_eq_norm_sq, Submodule.inner_left_of_mem_orthogonal
      (S.starProjection_apply_mem ey) wo, add_zero]
  have o : ∀ v ∈ S, ⟪(‖w‖ ^ 2)⁻¹ • w, v⟫_ℝ = 0 := fun v hv => by
    rw [real_inner_smul_left, Submodule.inner_left_of_mem_orthogonal hv wo, mul_zero]
  refine ⟨(‖w‖ ^ 2)⁻¹ • w, o D (Submodule.subset_span (by simp)), o ex (Submodule.subset_span (by simp)), ?_⟩
  rw [real_inner_smul_left, we, inv_mul_cancel₀]
  exact pow_ne_zero 2 (norm_ne_zero_iff.mpr w0)

end CrestFormal.L1.Gravity

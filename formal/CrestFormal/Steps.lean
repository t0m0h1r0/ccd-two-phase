import CrestFormal.Area
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.FDeriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Normed.Ring.Units
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.LinearAlgebra.Determinant
import Mathlib.LinearAlgebra.Trace
import Mathlib.MeasureTheory.Function.Jacobian

/-! 研究 #685 の (16)〜(20)・(22)・(23)（B 7976325631、命題の形 E 7976347914・7976443613）。 -/

namespace CrestFormal.Steps

open scoped InnerProductSpace NNReal ENNReal Topology
open MeasureTheory

section Midpoint

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

/-- (16) 陰的中点の写像は C¹ で、`DΦ(x) = (I − aW)⁻¹(I + aW)`（`W = Du((x+Φx)/2)`、`a = τ/2`）。
`I − aW` の可逆は結論（`T` は `I − aW` に等しい連続線形の同型）。 -/
theorem midpoint_deriv (u : E → E) (L τ : ℝ) (hτ : 0 ≤ τ) (hL : 0 ≤ L) (hu1 : ContDiff ℝ 1 u)
    (hu : ∀ a b, ‖u a - u b‖ ≤ L * ‖a - b‖) (hs : τ / 2 * L < 1)
    (Φ : E → E) (spec : ∀ x y, y = x + τ • u ((1 / 2 : ℝ) • (x + y)) ↔ y = Φ x) :
    ContDiff ℝ 1 Φ ∧ ∀ x, ∃ T : E ≃L[ℝ] E,
      (T : E →L[ℝ] E) = 1 - (τ / 2) • fderiv ℝ u ((1 / 2 : ℝ) • (x + Φ x)) ∧
      HasFDerivAt Φ ((T.symm : E →L[ℝ] E).comp (1 + (τ / 2) • fderiv ℝ u ((1 / 2 : ℝ) • (x + Φ x)))) x := by
  set a := τ / 2 with ha
  have a0 : 0 ≤ a := by rw [ha]; linarith
  set g : E → E := fun x => (1 / 2 : ℝ) • (x + Φ x) with hg
  have eq : ∀ x, Φ x = x + τ • u (g x) := fun x => (spec x _).mpr rfl
  have left : ∀ x, g x - a • u (g x) = x := by
    intro x
    have e : g x = x + a • u (g x) := by
      conv_lhs => rw [hg]
      simp only []
      conv_lhs => rw [eq x]
      rw [ha]; module
    conv_lhs => arg 1; rw [e]
    abel
  have lip : ∀ x y, ‖g x - g y‖ ≤ 1 / (1 - a * L) * ‖x - y‖ := by
    intro x y
    have e : g x - g y = (x - y) + a • (u (g x) - u (g y)) := by
      conv_rhs => rw [← left x, ← left y]
      rw [left x, left y]
      have h1 : x = g x - a • u (g x) := (left x).symm
      have h2 : y = g y - a • u (g y) := (left y).symm
      have gen : ∀ p q r s z w : E, z = p - a • r → w = q - a • s → p - q = (z - w) + a • (r - s) := by
        intro p q r s z w h1 h2; rw [h1, h2, smul_sub]; abel
      exact gen _ _ _ _ _ _ h1 h2
    have h3 : ‖g x - g y‖ ≤ ‖x - y‖ + a * L * ‖g x - g y‖ := by
      conv_lhs => rw [e]
      refine le_trans (norm_add_le _ _) ?_
      rw [norm_smul, Real.norm_of_nonneg a0, mul_assoc]
      exact add_le_add le_rfl (mul_le_mul_of_nonneg_left (hu _ _) a0)
    rw [div_mul_eq_mul_div, one_mul, le_div_iff₀ (by linarith)]
    nlinarith
  have gcont : Continuous g := by
    have : LipschitzWith (Real.toNNReal (1 / (1 - a * L))) g := by
      refine LipschitzWith.of_dist_le_mul fun x y => ?_
      rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ (div_nonneg zero_le_one (by linarith))]
      exact lip x y
    exact this.continuous
  have small : ∀ m, ‖a • fderiv ℝ u m‖ < 1 := by
    intro m
    have hL' : ‖fderiv ℝ u m‖ ≤ L := by
      have : LipschitzWith (Real.toNNReal L) u := by
        refine LipschitzWith.of_dist_le_mul fun x y => ?_
        rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hL]; exact hu x y
      have := norm_fderiv_le_of_lipschitz ℝ (x₀ := m) this
      rwa [Real.coe_toNNReal _ hL] at this
    rw [norm_smul, Real.norm_of_nonneg a0]
    exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left hL' a0) hs
  set U : E → (E →L[ℝ] E)ˣ := fun x => Units.oneSub (a • fderiv ℝ u (g x)) (small _) with hU
  set T : E → E ≃L[ℝ] E := fun x => ContinuousLinearEquiv.unitsEquiv ℝ E (U x) with hT
  have Tval : ∀ x, ((T x : E ≃L[ℝ] E) : E →L[ℝ] E) = 1 - a • fderiv ℝ u (g x) := fun x => rfl
  have gderiv : ∀ x, HasFDerivAt g ((T x).symm : E →L[ℝ] E) x := by
    intro x
    have hf : HasFDerivAt (fun m => m - a • u m) ((T x : E ≃L[ℝ] E) : E →L[ℝ] E) (g x) := by
      rw [Tval]
      exact (hasFDerivAt_id (g x)).sub (((hu1.differentiable one_ne_zero) (g x)).hasFDerivAt.const_smul a)
    exact HasFDerivAt.of_local_left_inverse gcont.continuousAt hf (Filter.Eventually.of_forall left)
  have Φg : Φ = fun x => (2 : ℝ) • g x - x := by
    funext x; simp only [hg]; module
  have Φderiv : ∀ x, HasFDerivAt Φ (((T x).symm : E →L[ℝ] E).comp (1 + a • fderiv ℝ u (g x))) x := by
    intro x
    have h := ((gderiv x).const_smul (2 : ℝ)).sub (hasFDerivAt_id x)
    have e : (2 : ℝ) • ((T x).symm : E →L[ℝ] E) - ContinuousLinearMap.id ℝ E
        = ((T x).symm : E →L[ℝ] E).comp (1 + a • fderiv ℝ u (g x)) := by
      have inv : ((T x).symm : E →L[ℝ] E).comp ((T x : E ≃L[ℝ] E) : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E :=
        ContinuousLinearEquiv.coe_symm_comp_coe (T x)
      have two : (1 : E →L[ℝ] E) + a • fderiv ℝ u (g x)
          = (2 : ℝ) • (1 : E →L[ℝ] E) - ((T x : E ≃L[ℝ] E) : E →L[ℝ] E) := by
        rw [Tval]; module
      rw [two, ContinuousLinearMap.comp_sub, ContinuousLinearMap.comp_smul, inv]
      rfl
    rw [e] at h
    rw [Φg]; rw [← Φg]
    conv => arg 1; rw [Φg]
    exact h
  refine ⟨?_, fun x => ⟨T x, Tval x, Φderiv x⟩⟩
  have gC1 : ContDiff ℝ 1 g := by
    refine contDiff_one_iff_fderiv.mpr ⟨fun x => (gderiv x).differentiableAt, ?_⟩
    have e : fderiv ℝ g = fun x => Ring.inverse (1 - a • fderiv ℝ u (g x)) := by
      funext x
      rw [(gderiv x).fderiv]
      have : (1 : E →L[ℝ] E) - a • fderiv ℝ u (g x) = (U x : E →L[ℝ] E) := rfl
      rw [this, Ring.inverse_unit]
      rfl
    rw [e]
    refine continuous_iff_continuousAt.mpr fun x => ?_
    have c : Continuous fun x => (1 : E →L[ℝ] E) - a • fderiv ℝ u (g x) :=
      continuous_const.sub (((hu1.continuous_fderiv one_ne_zero).comp gcont).const_smul a)
    have h1 : ContinuousAt Ring.inverse ((1 : E →L[ℝ] E) - a • fderiv ℝ u (g x)) :=
      NormedRing.inverse_continuousAt (U x)
    exact ContinuousAt.comp (g := Ring.inverse) h1 c.continuousAt
  rw [Φg]
  exact ContDiff.sub (ContDiff.const_smul (2 : ℝ) gC1) contDiff_id

end Midpoint

section Area2

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E]

/-- 2 次元・跡 0 なら `det(I + aW) = det(I − aW)`。 -/
theorem det_pm (h2 : Module.finrank ℝ E = 2) (W : E →ₗ[ℝ] E) (a : ℝ) (tr : LinearMap.trace ℝ E W = 0) :
    LinearMap.det (LinearMap.id + a • W) = LinearMap.det (LinearMap.id - a • W) := by
  set b := Module.finBasisOfFinrankEq ℝ E h2
  have t : (LinearMap.toMatrix b b W) 1 1 = -(LinearMap.toMatrix b b W) 0 0 := by
    rw [LinearMap.trace_eq_matrix_trace ℝ b, Matrix.trace_fin_two] at tr; linarith
  rw [← LinearMap.det_toMatrix b, ← LinearMap.det_toMatrix b]
  simp only [map_add, map_sub, map_smul, LinearMap.toMatrix_id, Matrix.det_fin_two, Matrix.add_apply,
    Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul,
    Matrix.one_apply_ne (show (0 : Fin 2) ≠ 1 by decide), Matrix.one_apply_ne (show (1 : Fin 2) ≠ 0 by decide), t]
  ring

variable [MeasurableSpace E] [BorelSpace E]

/-- (17) 2 次元で `tr Du = 0` なら `det DΦ = 1`、可測な `Ω` で `vol(Φ(Ω)) = vol(Ω)`。 -/
theorem midpoint_area (h2 : Module.finrank ℝ E = 2) (μ : Measure E) [μ.IsAddHaarMeasure] (u : E → E)
    (L τ : ℝ) (hτ : 0 ≤ τ) (hL : 0 ≤ L) (hu1 : ContDiff ℝ 1 u) (hu : ∀ a b, ‖u a - u b‖ ≤ L * ‖a - b‖)
    (hs : τ / 2 * L < 1) (htr : ∀ x, LinearMap.trace ℝ E (fderiv ℝ u x : E →ₗ[ℝ] E) = 0)
    (Φ : E → E) (spec : ∀ x y, y = x + τ • u ((1 / 2 : ℝ) • (x + y)) ↔ y = Φ x)
    (Ω : Set E) (hΩ : MeasurableSet Ω) :
    (∀ x, (fderiv ℝ Φ x).det = 1) ∧ μ (Φ '' Ω) = μ Ω := by
  have : CompleteSpace E := FiniteDimensional.complete ℝ E
  obtain ⟨c1, d⟩ := midpoint_deriv u L τ hτ hL hu1 hu hs Φ spec
  have det1 : ∀ x, (fderiv ℝ Φ x).det = 1 := by
    intro x
    obtain ⟨T, Tv, Td⟩ := d x
    rw [Td.fderiv]
    set W := fderiv ℝ u ((1 / 2 : ℝ) • (x + Φ x)) with hW
    have same := det_pm h2 (W : E →ₗ[ℝ] E) (τ / 2) (htr _)
    have Tl : ((T : E →L[ℝ] E) : E →ₗ[ℝ] E) = LinearMap.id - (τ / 2) • (W : E →ₗ[ℝ] E) := by
      rw [Tv]; rfl
    have comp : (((T.symm : E →L[ℝ] E).comp (1 + (τ / 2) • W) : E →L[ℝ] E) : E →ₗ[ℝ] E)
        = ((T.symm : E →L[ℝ] E) : E →ₗ[ℝ] E) ∘ₗ (LinearMap.id + (τ / 2) • (W : E →ₗ[ℝ] E)) := rfl
    have inv : ((T.symm : E →L[ℝ] E) : E →ₗ[ℝ] E) ∘ₗ ((T : E →L[ℝ] E) : E →ₗ[ℝ] E) = LinearMap.id := by
      ext v; simp
    change LinearMap.det (((T.symm : E →L[ℝ] E).comp (1 + (τ / 2) • W) : E →L[ℝ] E) : E →ₗ[ℝ] E) = 1
    rw [comp, LinearMap.det_comp, same, ← Tl, ← LinearMap.det_comp, inv, LinearMap.det_id]
  refine ⟨det1, ?_⟩
  have diff : Differentiable ℝ Φ := c1.differentiable one_ne_zero
  have hinj : Function.Injective Φ := by
    obtain ⟨Φ', s', bij, -⟩ := CrestFormal.Area.midpoint_map u L τ hL hτ hu hs
    have : Φ = Φ' := funext fun x => (s' x (Φ x)).mp ((spec x _).mpr rfl)
    rw [this]; exact bij.injective
  have h := lintegral_abs_det_fderiv_eq_addHaar_image μ hΩ
    (fun x _ => (diff x).hasFDerivAt.hasFDerivWithinAt) hinj.injOn
  simp only [det1, abs_one, ENNReal.ofReal_one, setLIntegral_one] at h
  exact h.symm

end Area2

section Transport

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- (18) 純輸送の 1 歩の 2 乗の収支。`U` は線形の等長、`P` は直交射影。 -/
theorem transport_identity (K : Submodule ℝ H) [K.HasOrthogonalProjection] (U : H →ₗᵢ[ℝ] H) (u w : H) :
    ‖K.starProjection (U u) - U w‖ ^ 2
      = ‖u - w‖ ^ 2 - ‖U (u - w) - K.starProjection (U (u - w))‖ ^ 2 + ‖U w - K.starProjection (U w)‖ ^ 2 := by
  set P := K.starProjection with hP
  set e := U (u - w) with he
  set z := U w with hz
  have pyth : ∀ a b : H, ‖P a + (b - P b)‖ ^ 2 = ‖P a‖ ^ 2 + ‖b - P b‖ ^ 2 := by
    intro a b
    have o : ⟪P a, b - P b⟫_ℝ = 0 := by
      rw [real_inner_comm]
      exact K.starProjection_inner_eq_zero b _ (K.starProjection_apply_mem a)
    rw [norm_add_sq_real, o]; ring
  have d : P (U u) - z = P e + -(z - P z) := by
    have : U u = e + z := by rw [he, hz, map_sub]; abel
    rw [this, map_add]; abel
  have s1 : ‖P e + -(z - P z)‖ ^ 2 = ‖P e‖ ^ 2 + ‖z - P z‖ ^ 2 := by
    have := pyth e (-z)
    rw [map_neg] at this
    rw [show -(z - P z) = -z - -(P z) by abel, this, show -z - -(P z) = -(z - P z) by abel, norm_neg]
  have s2 : ‖e‖ ^ 2 = ‖P e‖ ^ 2 + ‖e - P e‖ ^ 2 := by
    have := pyth e e
    rwa [add_sub_cancel] at this
  have n : ‖e‖ = ‖u - w‖ := U.norm_map _
  rw [d, s1, ← n, s2]; ring

/-- (19) 歩ごとに (18)：`‖e_N‖² ≤ ‖e₀‖² + Σ ‖(I−P_n)U_n w_n‖²`。 -/
theorem transport_sum (K : ℕ → Submodule ℝ H) [∀ n, (K n).HasOrthogonalProjection] (U : ℕ → H →ₗᵢ[ℝ] H)
    (u w : ℕ → H) (hu : ∀ n, u (n + 1) = (K n).starProjection (U n (u n))) (hw : ∀ n, w (n + 1) = U n (w n))
    (N : ℕ) : ‖u N - w N‖ ^ 2 ≤ ‖u 0 - w 0‖ ^ 2
      + ∑ n ∈ Finset.range N, ‖U n (w n) - (K n).starProjection (U n (w n))‖ ^ 2 := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ, hu, hw, transport_identity]
    nlinarith [sq_nonneg ‖U N (u N - w N) - (K N).starProjection (U N (u N - w N))‖]

end Transport

/-- (20) 計量が歩ごとに `(1+δ_n)` 倍までずれる形。`Q n` は歩 `n` の 2 乗のノルム（`xᵀM_n x`）。 -/
theorem metric_growth {V : Type*} (Q : ℕ → V → ℝ) (e : ℕ → V) (ε δ : ℕ → ℝ) (hδ : ∀ n, 0 ≤ δ n)
    (step : ∀ n, Q n (e (n + 1)) ≤ Q n (e n) + ε n ^ 2) (drift : ∀ n x, Q (n + 1) x ≤ (1 + δ n) * Q n x)
    (N : ℕ) : Q N (e N) ≤ (∏ n ∈ Finset.range N, (1 + δ n)) * (Q 0 (e 0) + ∑ n ∈ Finset.range N, ε n ^ 2) := by
  have one : ∀ N, 1 ≤ ∏ n ∈ Finset.range N, (1 + δ n) := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      rw [Finset.prod_range_succ]
      nlinarith [hδ N]
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.prod_range_succ, Finset.sum_range_succ]
    have d0 : 0 ≤ 1 + δ N := by have := hδ N; linarith
    refine le_trans (drift N _) (le_trans (mul_le_mul_of_nonneg_left (step N) d0) ?_)
    set p := ∏ n ∈ Finset.range N, (1 + δ n)
    set s := ∑ n ∈ Finset.range N, ε n ^ 2
    have h1 : Q N (e N) + ε N ^ 2 ≤ p * (Q 0 (e 0) + s + ε N ^ 2) := by
      have := mul_le_mul_of_nonneg_right (one N) (sq_nonneg (ε N))
      nlinarith
    have := mul_le_mul_of_nonneg_left h1 d0
    refine le_trans this (le_of_eq (by ring))

/-- (22) 面積一定の停留点の形（`ḡ = λn`）では、表面の力は全ての `k` で 0。段の式の解は `ŷ = 0` だけで、`u₁ = 0`。 -/
theorem rest_force {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] (g n d k : H) (lam : ℝ)
    (hg : g = lam • n) (hnd : ⟪n, d⟫_ℝ ≠ 0) (σ : ℝ) :
    -σ * ⟪g, k - (⟪n, k⟫_ℝ / ⟪n, d⟫_ℝ) • d⟫_ℝ = 0 := by
  have : ⟪n, k - (⟪n, k⟫_ℝ / ⟪n, d⟫_ℝ) • d⟫_ℝ = 0 := by
    rw [inner_sub_right, real_inner_smul_right, div_mul_cancel₀ _ hnd, sub_self]
  rw [hg, real_inner_smul_left, this, mul_zero, mul_zero]

theorem rest_step {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] (a : H →ₗ[ℝ] H →ₗ[ℝ] ℝ)
    (ha : ∀ x, 0 ≤ a x x) (τ : ℝ) (hτ : 0 ≤ τ) (y : H) :
    (∀ v, ⟪y - 0, v⟫_ℝ + (τ / 2) * a y v = 0) ↔ y = 0 := by
  constructor
  · intro h
    have h1 := h y
    rw [sub_zero] at h1
    have : ⟪y, y⟫_ℝ ≤ 0 := by nlinarith [mul_nonneg (show (0 : ℝ) ≤ τ / 2 by linarith) (ha y)]
    exact inner_self_eq_zero.mp (le_antisymm this real_inner_self_nonneg)
  · rintro rfl v
    simp

section Energy

variable {C : Type*}

/-- (23a) 相対エネルギー。`vn` は `‖u_n‖_n`、`V = E_pot`。`c_n ∈ 𝒩` と歩の不等式は仮定。 -/
theorem relative_energy (vn : ℕ → ℝ) (c : ℕ → C) (V A : C → ℝ) (Nb : Set C) (X : C)
    (low : ∀ x ∈ Nb, A x = A (c 0) → V X ≤ V x) (hc : ∀ n, c n ∈ Nb) (hA : ∀ n, A (c n) = A (c 0))
    (hv : ∀ n, 0 ≤ vn n)
    (step : ∀ n, 1 / 2 * vn (n + 1) ^ 2 + V (c (n + 1)) - V X ≤ 1 / 2 * vn n ^ 2 + V (c n) - V X) (n : ℕ) :
    1 / 2 * vn n ^ 2 ≤ 1 / 2 * vn n ^ 2 + V (c n) - V X ∧
      1 / 2 * vn n ^ 2 + V (c n) - V X ≤ 1 / 2 * vn 0 ^ 2 + V (c 0) - V X ∧
      vn n ≤ Real.sqrt (2 * (1 / 2 * vn 0 ^ 2 + V (c 0) - V X)) := by
  have mono : ∀ n, 1 / 2 * vn n ^ 2 + V (c n) - V X ≤ 1 / 2 * vn 0 ^ 2 + V (c 0) - V X := by
    intro n
    induction n with
    | zero => exact le_rfl
    | succ n ih => exact le_trans (step n) ih
  have h1 := low _ (hc n) (hA n)
  have first : 1 / 2 * vn n ^ 2 ≤ 1 / 2 * vn n ^ 2 + V (c n) - V X := by linarith
  refine ⟨first, mono n, ?_⟩
  refine Real.le_sqrt_of_sq_le ?_
  have := le_trans first (mono n)
  linarith

/-- (23b′) 等周の不足 `η` つき：`L(c_n) ≥ √(4πA₀) − η` なら `½‖u_n‖² ≤ E_rel^0 + ση`。(23b) は `η = 0`。 -/
theorem length_energy (vn : ℕ → ℝ) (c : ℕ → C) (Ln : C → ℝ) (σ A0 η : ℝ) (hσ : 0 ≤ σ)
    (iso : ∀ n, Real.sqrt (4 * Real.pi * A0) - η ≤ Ln (c n))
    (step : ∀ n, 1 / 2 * vn (n + 1) ^ 2 + σ * Ln (c (n + 1)) ≤ 1 / 2 * vn n ^ 2 + σ * Ln (c n)) (n : ℕ) :
    1 / 2 * vn n ^ 2 ≤ 1 / 2 * vn 0 ^ 2 + σ * Ln (c 0) - σ * Real.sqrt (4 * Real.pi * A0) + σ * η := by
  have mono : ∀ n, 1 / 2 * vn n ^ 2 + σ * Ln (c n) ≤ 1 / 2 * vn 0 ^ 2 + σ * Ln (c 0) := by
    intro n
    induction n with
    | zero => exact le_rfl
    | succ n ih => exact le_trans (step n) ih
  have := mul_le_mul_of_nonneg_left (iso n) hσ
  rw [mul_sub] at this
  linarith [mono n]

/-- (23b) 等周の不等式は仮定（`L² ≥ 4πA₀`・`L ≥ 0`）。 -/
theorem iso_of_sq (L A0 : ℝ) (hL : 0 ≤ L) (h : 4 * Real.pi * A0 ≤ L ^ 2) : Real.sqrt (4 * Real.pi * A0) ≤ L :=
  Real.sqrt_le_iff.mpr ⟨hL, h⟩

/-- (23b) 閉じた曲線 1 つ・重力なし：等周の不等式（仮定）から `‖u_n‖ ≤ √(2 E_rel^0)`（`L(X*) = √(4πA₀)`）。 -/
theorem length_bound (vn : ℕ → ℝ) (c : ℕ → C) (Ln : C → ℝ) (σ A0 : ℝ) (hσ : 0 ≤ σ) (hv : ∀ n, 0 ≤ vn n)
    (hL : ∀ n, 0 ≤ Ln (c n)) (iso : ∀ n, 4 * Real.pi * A0 ≤ Ln (c n) ^ 2)
    (step : ∀ n, 1 / 2 * vn (n + 1) ^ 2 + σ * Ln (c (n + 1)) ≤ 1 / 2 * vn n ^ 2 + σ * Ln (c n)) (n : ℕ) :
    vn n ≤ Real.sqrt (2 * (1 / 2 * vn 0 ^ 2 + σ * Ln (c 0) - σ * Real.sqrt (4 * Real.pi * A0))) := by
  have h := length_energy vn c Ln σ A0 0 hσ (fun n => by simpa using iso_of_sq _ _ (hL n) (iso n)) step n
  refine Real.le_sqrt_of_sq_le ?_
  linarith

/-- (23) の系（軽い相、有限の求積の形）：`ρ ≥ ρL > 0` の点の和は `Σ w|u|² ≤ (Σ wρ|u|²)/ρL`。 -/
theorem light_phase {ι : Type*} (s t : Finset ι) (hts : t ⊆ s) (w ρ q : ι → ℝ) (ρL B : ℝ) (hρ : 0 < ρL)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hρ0 : ∀ i ∈ s, 0 ≤ ρ i) (hq : ∀ i ∈ s, 0 ≤ q i) (hl : ∀ i ∈ t, ρL ≤ ρ i)
    (hB : ∑ i ∈ s, w i * ρ i * q i ≤ B) : ∑ i ∈ t, w i * q i ≤ B / ρL := by
  rw [le_div_iff₀ hρ, Finset.sum_mul]
  refine le_trans (Finset.sum_le_sum fun i hi => ?_) (le_trans
    (Finset.sum_le_sum_of_subset_of_nonneg hts fun i hi _ => ?_) hB)
  · have := mul_le_mul_of_nonneg_left (hl i hi) (mul_nonneg (hw i (hts hi)) (hq i (hts hi)))
    refine le_trans this (le_of_eq (by ring))
  · exact mul_nonneg (mul_nonneg (hw i hi) (hρ0 i hi)) (hq i hi)

end Energy

end CrestFormal.Steps

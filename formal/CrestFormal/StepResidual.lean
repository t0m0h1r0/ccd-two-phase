import CrestFormal.StepTheorem

/-! 研究 #685 の (32)(33)（B 7978887441、命題の形 E 7978923620）：残差の足し上がり・点の値の半内積のままの 1 歩。 -/

namespace CrestFormal.StepResidual

open scoped InnerProductSpace
open Finset

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- (32) の 1 歩：段の残差 `q`・射影の残り `q′` を持つ解と、厳密な解の差。`q` は `Z` への射影で効く。 -/
theorem residual_step (Z Y : Submodule ℝ H) [Z.HasOrthogonalProjection] [Y.HasOrthogonalProjection]
    (a : H →ₗ[ℝ] H →ₗ[ℝ] ℝ) (ha : ∀ v, 0 ≤ a v v) (τ : ℝ) (hτ : 0 ≤ τ) (f q q' y z ys zs : H)
    (hy : ys ∈ Z) (hz : zs ∈ Z) (ey : ∀ v ∈ Z, ⟪ys - y, v⟫_ℝ + (τ / 2) * a ys v = (τ / 2) * ⟪f, v⟫_ℝ)
    (ez : ∀ v ∈ Z, ⟪zs - z, v⟫_ℝ + (τ / 2) * a zs v = (τ / 2) * ⟪f, v⟫_ℝ + ⟪q, v⟫_ℝ) :
    ‖(Y.starProjection ((2 : ℝ) • zs - z) + q') - Y.starProjection ((2 : ℝ) • ys - y)‖
      ≤ ‖z - y‖ + 2 * ‖Z.starProjection q‖ + ‖q'‖ := by
  set e := zs - ys with he
  set e0 := z - y with he0
  set p := Z.starProjection q with hp
  have em : e ∈ Z := Z.sub_mem hz hy
  have qp : ⟪q, e⟫_ℝ = ⟪p, e⟫_ℝ := by
    rw [hp, Z.inner_starProjection_left_eq_right, Z.starProjection_eq_self_iff.mpr em]
  have h : ⟪e - e0, e⟫_ℝ + (τ / 2) * a e e = ⟪p, e⟫_ℝ := by
    have h1 := ez e em
    have h2 := ey e em
    have s : ⟪e - e0, e⟫_ℝ = ⟪zs - z, e⟫_ℝ - ⟪ys - y, e⟫_ℝ := by
      rw [← inner_sub_left]; congr 1; rw [he, he0]; abel
    have l : a e e = a zs e - a ys e := by
      rw [← LinearMap.sub_apply, ← map_sub, ← he]
    rw [s, l, ← qp]; linarith
  rw [inner_sub_left, real_inner_self_eq_norm_sq] at h
  have diss : 0 ≤ (τ / 2) * a e e := mul_nonneg (by linarith) (ha e)
  have ne : ‖e‖ ≤ ‖e0‖ + ‖p‖ := by
    have c1 := real_inner_le_norm e0 e
    have c2 := real_inner_le_norm p e
    have : ‖e‖ * ‖e‖ ≤ (‖e0‖ + ‖p‖) * ‖e‖ := by nlinarith
    rcases eq_or_lt_of_le (norm_nonneg e) with h0 | h0
    · rw [← h0]; positivity
    · exact le_of_mul_le_mul_right this h0
  have refl : ‖(2 : ℝ) • e - e0‖ ≤ ‖e0‖ + 2 * ‖p‖ := by
    refine (sq_le_sq₀ (norm_nonneg _) (by positivity)).mp ?_
    have id : ‖(2 : ℝ) • e - e0‖ ^ 2 = ‖e0‖ ^ 2 + 4 * (‖e‖ ^ 2 - ⟪e0, e⟫_ℝ) := by
      rw [norm_sub_sq_real, norm_smul, mul_pow, real_inner_smul_left, real_inner_comm e e0, Real.norm_ofNat]
      ring
    have c2 := real_inner_le_norm p e
    have := mul_le_mul_of_nonneg_left ne (norm_nonneg p)
    rw [id]; nlinarith
  have d : (Y.starProjection ((2 : ℝ) • zs - z) + q') - Y.starProjection ((2 : ℝ) • ys - y)
      = Y.starProjection ((2 : ℝ) • e - e0) + q' := by
    have : (2 : ℝ) • e - e0 = ((2 : ℝ) • zs - z) - ((2 : ℝ) • ys - y) := by rw [he, he0]; module
    rw [this, map_sub Y.starProjection ((2 : ℝ) • zs - z)]; abel
  rw [d]
  exact le_trans (norm_add_le _ _)
    (add_le_add (le_trans (Y.norm_starProjection_apply_le _) refl) le_rfl)

/-- (32) n 歩。空間・`a`・力は両方の列で同じ（解に依る分は含まない）。 -/
theorem residual_sum (Z Y : ℕ → Submodule ℝ H) [∀ n, (Z n).HasOrthogonalProjection]
    [∀ n, (Y n).HasOrthogonalProjection] (a : ℕ → H →ₗ[ℝ] H →ₗ[ℝ] ℝ) (ha : ∀ n v, 0 ≤ a n v v) (τ : ℝ)
    (hτ : 0 ≤ τ) (f q q' y z ys zs : ℕ → H) (hy : ∀ n, ys n ∈ Z n) (hz : ∀ n, zs n ∈ Z n)
    (ey : ∀ n, ∀ v ∈ Z n, ⟪ys n - y n, v⟫_ℝ + (τ / 2) * a n (ys n) v = (τ / 2) * ⟪f n, v⟫_ℝ)
    (ez : ∀ n, ∀ v ∈ Z n, ⟪zs n - z n, v⟫_ℝ + (τ / 2) * a n (zs n) v = (τ / 2) * ⟪f n, v⟫_ℝ + ⟪q n, v⟫_ℝ)
    (yn : ∀ n, y (n + 1) = (Y n).starProjection ((2 : ℝ) • ys n - y n))
    (zn : ∀ n, z (n + 1) = (Y n).starProjection ((2 : ℝ) • zs n - z n) + q' n) (N : ℕ) :
    ‖z N - y N‖ ≤ ‖z 0 - y 0‖ + ∑ n ∈ range N, (2 * ‖(Z n).starProjection (q n)‖ + ‖q' n‖) ∧
      ‖z N - y N‖ ≤ ‖z 0 - y 0‖ + ∑ n ∈ range N, (2 * ‖q n‖ + ‖q' n‖) := by
  have main : ‖z N - y N‖ ≤ ‖z 0 - y 0‖ + ∑ n ∈ range N, (2 * ‖(Z n).starProjection (q n)‖ + ‖q' n‖) := by
    induction N with
    | zero => simp
    | succ N ih =>
      rw [sum_range_succ, yn, zn]
      have := residual_step (Z N) (Y N) (a N) (ha N) τ hτ (f N) (q N) (q' N) (y N) (z N) (ys N) (zs N)
        (hy N) (hz N) (ey N) (ez N)
      linarith
  refine ⟨main, le_trans main (add_le_add le_rfl (sum_le_sum fun n _ => ?_))⟩
  have := (Z n).norm_starProjection_apply_le (q n)
  linarith

section Points

variable {X U V C : Type*} [Fintype X] [NormedAddCommGroup U] [InnerProductSpace ℝ U] [AddCommGroup V]
  [Module ℝ V] [NormedAddCommGroup C] [InnerProductSpace ℝ C]

/-- 点の値の半内積 `Σ w_x ρ_x ⟨(Eu)_x, (Ev)_x⟩`。`E` は単射でなくてよい。 -/
noncomputable def form (w ρ : X → ℝ) (E : V →ₗ[ℝ] (X → U)) : V →ₗ[ℝ] V →ₗ[ℝ] ℝ :=
  LinearMap.mk₂ ℝ (fun u v => ∑ x, w x * ρ x * ⟪E u x, E v x⟫_ℝ)
    (fun u u' v => by simp only [map_add, Pi.add_apply, inner_add_left, mul_add, sum_add_distrib])
    (fun c u v => by
      simp only [map_smul, Pi.smul_apply, real_inner_smul_left, smul_eq_mul, mul_sum]
      exact sum_congr rfl fun x _ => by ring)
    (fun u v v' => by simp only [map_add, Pi.add_apply, inner_add_right, mul_add, sum_add_distrib])
    (fun c u v => by
      simp only [map_smul, Pi.smul_apply, real_inner_smul_right, smul_eq_mul, mul_sum]
      exact sum_congr rfl fun x _ => by ring)

theorem form_symm (w ρ : X → ℝ) (E : V →ₗ[ℝ] (X → U)) (u v : V) : form w ρ E u v = form w ρ E v u :=
  sum_congr rfl fun x _ => by rw [real_inner_comm]

theorem form_nonneg (w ρ : X → ℝ) (hw : ∀ x, 0 ≤ w x) (hρ : ∀ x, 0 < ρ x) (E : V →ₗ[ℝ] (X → U)) (u : V) :
    0 ≤ form w ρ E u u :=
  sum_nonneg fun x _ => mul_nonneg (mul_nonneg (hw x) (hρ x).le) real_inner_self_nonneg

/-- (33) 点の値の半内積のままの 1 歩（29b・29c・29d）。`y₁` は `Z₁` の中の最小の**どれか 1 つ**。
`F` は力の仕事の 1 次の形。29d の一致は、重みが正の点の値。 -/
theorem step_points (w ρ : X → ℝ) (hw : ∀ x, 0 ≤ w x) (hρ : ∀ x, 0 < ρ x) (E : V →ₗ[ℝ] (X → U))
    (Zm Z1 : Submodule ℝ V) (ym y0 y1 : V) (hym : ym ∈ Zm) (a : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (ha : ∀ v, 0 ≤ a v v)
    (F : V →ₗ[ℝ] ℝ) (K : V →ₗ[ℝ] C) (g n d c0 c1 : C) (γ τ lam L0 L1 : ℝ) (hτ : 0 ≤ τ) (hd : ⟪n, d⟫_ℝ ≠ 0)
    (heq : ∀ v ∈ Zm, form w ρ E (ym - y0) v + (τ / 2) * a ym v
      = -(τ / 2) * γ * ⟪g, StepTheorem.proj n d (K v)⟫_ℝ + (τ / 2) * F v)
    (hc : c1 = c0 + τ • K ym + lam • d) (hA : ⟪n, c1 - c0⟫_ℝ = 0) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0)
    (hy1 : y1 ∈ Z1) (hmin : ∀ v ∈ Z1, form w ρ E (y1 - ((2 : ℝ) • ym - y0)) (y1 - ((2 : ℝ) • ym - y0))
      ≤ form w ρ E (v - ((2 : ℝ) • ym - y0)) (v - ((2 : ℝ) • ym - y0))) :
    (∀ G0 G1 : ℝ, τ * F ym = -(G1 - G0) →
      1 / 2 * form w ρ E y1 y1 + γ * L1 + G1 ≤ 1 / 2 * form w ρ E y0 y0 + γ * L0 + G0 - τ * a ym ym) ∧
    (∀ e ∈ Zm, e ∈ Z1 → a ym e = 0 → ⟪g, StepTheorem.proj n d (K e)⟫_ℝ = 0 →
      form w ρ E y1 e = form w ρ E y0 e + τ * F e) ∧
    (∀ S : Submodule ℝ V, S ≤ Zm → S ≤ Z1 → (∀ e ∈ S, a ym e = 0) →
      (∀ e ∈ S, ⟪g, StepTheorem.proj n d (K e)⟫_ℝ = 0) → F = 0 → 0 ≤ γ * (L1 - L0) → y0 ∈ S →
      ∀ x, 0 < w x → E y1 x = E y0 x) := by
  set B := form w ρ E with hB
  have sym : ∀ u v, B u v = B v u := form_symm w ρ E
  have pos : ∀ u, 0 ≤ B u u := form_nonneg w ρ hw hρ E
  set r := (2 : ℝ) • ym - y0 with hr
  have quad : ∀ u v : V, ∀ t : ℝ, B (u + t • v) (u + t • v) = B u u + 2 * t * B u v + t ^ 2 * B v v := by
    intro u v t
    simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul, sym v u]
    ring
  have orth : ∀ v ∈ Z1, B (y1 - r) v = 0 := by
    intro v hv
    set c := B (y1 - r) v with hc'
    set m := B v v with hm
    have m0 : 0 ≤ m := pos v
    have key : ∀ t : ℝ, 0 ≤ 2 * t * c + t ^ 2 * m := by
      intro t
      have h := hmin (y1 + t • v) (Z1.add_mem hy1 (Z1.smul_mem t hv))
      have e : y1 + t • v - r = (y1 - r) + t • v := by abel
      rw [e, quad] at h
      linarith
    have m1 : 0 < m + 1 := by linarith
    have h := key (-c / (m + 1))
    have e : 2 * (-c / (m + 1)) * c + (-c / (m + 1)) ^ 2 * m = -(c ^ 2 * (m + 2)) / (m + 1) ^ 2 := by
      field_simp; ring
    rw [e] at h
    have h' : 0 ≤ -(c ^ 2 * (m + 2)) := by
      have := mul_nonneg h (sq_nonneg (m + 1))
      rwa [div_mul_cancel₀ _ (pow_ne_zero 2 m1.ne')] at this
    have : c ^ 2 ≤ 0 := by nlinarith
    exact pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm this (sq_nonneg c))
  have contr : B y1 y1 ≤ B r r := by
    have h := quad y1 (r - y1) 1
    rw [one_smul, add_sub_cancel] at h
    have o : B y1 (r - y1) = 0 := by
      have := orth y1 hy1
      rw [sym] at this
      have e : B y1 (r - y1) = -(B y1 (y1 - r)) := by rw [← map_neg, neg_sub]
      rw [e, this, neg_zero]
    rw [o] at h
    have := pos (r - y1)
    linarith
  have refl : B r r = B y0 y0 + 4 * B (ym - y0) ym := by
    simp only [hr, map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul, sym y0 ym]
    ring
  have work := StepTheorem.work g n d c0 c1 (K ym) τ lam L0 L1 hd hc hA hg
  have en : B y1 y1 ≤ B y0 y0 - 2 * τ * a ym ym - 2 * γ * (L1 - L0) + 2 * τ * F ym := by
    have h3 := heq ym hym
    have h4 : (τ / 2) * γ * ⟪g, StepTheorem.proj n d (K ym)⟫_ℝ = γ * (L1 - L0) / 2 := by
      rw [← work]; ring
    linarith
  have mom : ∀ e ∈ Zm, e ∈ Z1 → a ym e = 0 → ⟪g, StepTheorem.proj n d (K e)⟫_ℝ = 0 →
      B y1 e = B y0 e + τ * F e := by
    intro e em e1 ae ge
    have h := heq e em
    rw [ae, ge, map_sub, LinearMap.sub_apply] at h
    have o := orth e e1
    rw [map_sub, LinearMap.sub_apply, sub_eq_zero] at o
    have re : B r e = 2 * B ym e - B y0 e := by
      simp only [hr, map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul]
    rw [o, re]; linarith
  refine ⟨fun G0 G1 hG => by linarith, mom, fun S Sm S1 ae ge hF hγ h0 x hx => ?_⟩
  have m := mom y0 (Sm h0) (S1 h0) (ae _ h0) (ge _ h0)
  rw [hF, LinearMap.zero_apply, mul_zero, add_zero] at m
  rw [hF, LinearMap.zero_apply, mul_zero, add_zero] at en
  have diss : 0 ≤ τ * a ym ym := mul_nonneg hτ (ha _)
  have z : B (y1 - y0) (y1 - y0) = 0 := by
    have e : B (y1 - y0) (y1 - y0) = B y1 y1 - 2 * B y1 y0 + B y0 y0 := by
      simp only [map_sub, LinearMap.sub_apply, sym y0 y1]; ring
    have := pos (y1 - y0)
    rw [e] at this ⊢
    rw [m] at this ⊢
    linarith
  have each := (sum_eq_zero_iff_of_nonneg fun x _ =>
    mul_nonneg (mul_nonneg (hw x) (hρ x).le) real_inner_self_nonneg).mp z x (mem_univ x)
  have : ⟪E (y1 - y0) x, E (y1 - y0) x⟫_ℝ = 0 :=
    (mul_eq_zero.mp each).resolve_left (mul_pos hx (hρ x)).ne'
  have := inner_self_eq_zero.mp this
  rwa [map_sub, Pi.sub_apply, sub_eq_zero] at this

end Points

end CrestFormal.StepResidual

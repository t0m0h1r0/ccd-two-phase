import CrestFormal.StepTheorem
import Mathlib.MeasureTheory.Integral.Bochner.Set

/-! 研究 #684（対象 5。原文 ノート 186 の 5 節の定理 D の (a)(b)(H1)(H2)）：`StepTheorem` が仮定に置いていた 2 つを外す。
(1) 相の質量と、(H1)（相ごとに面積を保つ写像）から (H2)（運んだ場の重みつきの内積が替わらない）が出る事。
(2) 3 つの配置を 1 つの空間と見なさず、別々の空間と等長の運び `J0`・`J1` で書いた 1 歩の定理。
(H1) を CREST の写像が満たすか、重力の交換、解の存在は含まない。 -/

namespace CrestFormal.L1.StepD

open scoped InnerProductSpace
open MeasureTheory

/-! ## (1) 相の質量と運んだ内積 -/

section Phases

variable {X ι F : Type*} [MeasurableSpace X] [Fintype ι] [NormedAddCommGroup F] [InnerProductSpace ℝ F]
  (vol : Measure X) (Ω0 Ω1 : ι → Set X) (Φ : ι → X → X)

/-- (a) 相の質量 `ρ_α·|Ω_α|` は、相ごとに厳密に保たれる。 -/
theorem phase_mass (hΦ : ∀ α, MeasurePreserving (Φ α) (vol.restrict (Ω0 α)) (vol.restrict (Ω1 α)))
    (ρ : ι → ℝ) (α : ι) : ρ α * vol.real (Ω1 α) = ρ α * vol.real (Ω0 α) := by
  have h := (hΦ α).measure_preimage (s := Set.univ) MeasurableSet.univ.nullMeasurableSet
  rw [Set.preimage_univ, Measure.restrict_apply_univ, Measure.restrict_apply_univ] at h
  rw [Measure.real, Measure.real, h]

/-- (H1) ⇒ (H2)：密度の重みの内積 `Σ_α ρ_α∫_{Ω_α}⟨u, v⟩` は、運びで替わらない（相が替わっても、写像が相ごとに違っても）。
`u α`・`v α` は、新しい配置の相 α の場。 -/
theorem transported_inner (hΦ : ∀ α, MeasurePreserving (Φ α) (vol.restrict (Ω0 α)) (vol.restrict (Ω1 α)))
    (hm : ∀ α, MeasurableEmbedding (Φ α)) (ρ : ι → ℝ) (u v : ι → X → F) :
    ∑ α, ρ α * ∫ x in Ω0 α, ⟪u α (Φ α x), v α (Φ α x)⟫_ℝ ∂vol
      = ∑ α, ρ α * ∫ x in Ω1 α, ⟪u α x, v α x⟫_ℝ ∂vol :=
  Finset.sum_congr rfl fun α _ => by
    rw [(hΦ α).integral_comp (hm α) (fun x => ⟪u α x, v α x⟫_ℝ)]

/-- 運んだ場の全運動量（定数 e との内積）も替わらない。 -/
theorem transported_momentum (hΦ : ∀ α, MeasurePreserving (Φ α) (vol.restrict (Ω0 α)) (vol.restrict (Ω1 α)))
    (hm : ∀ α, MeasurableEmbedding (Φ α)) (ρ : ι → ℝ) (u : ι → X → F) (e : F) :
    ∑ α, ρ α * ∫ x in Ω0 α, ⟪u α (Φ α x), e⟫_ℝ ∂vol = ∑ α, ρ α * ∫ x in Ω1 α, ⟪u α x, e⟫_ℝ ∂vol :=
  transported_inner vol Ω0 Ω1 Φ hΦ hm ρ u fun _ _ => e

end Phases

/-! ## (2) 3 つの配置を別々の空間に置いた 1 歩 -/

variable {H0 Hm H1 C : Type*} [NormedAddCommGroup H0] [InnerProductSpace ℝ H0]
  [NormedAddCommGroup Hm] [InnerProductSpace ℝ Hm] [NormedAddCommGroup H1] [InnerProductSpace ℝ H1]
  [NormedAddCommGroup C] [InnerProductSpace ℝ C]

/-- 定理 D の (b)(c)(d)：旧い配置 `H0`・中点 `Hm`・新しい配置 `H1` は別々の空間で、運び `J0`・`J1` は等長（(H2)）。
`y1 = P₁ J1(2ym − J0 y0)`。`e0` は旧い配置の定数の場で、`J0 e0`・`J1(J0 e0)` が中点・新しい配置の定数の場。 -/
theorem step (J0 : H0 ≃ₗᵢ[ℝ] Hm) (J1 : Hm ≃ₗᵢ[ℝ] H1) (Zm : Submodule ℝ Hm) (Z1 : Submodule ℝ H1)
    [Z1.HasOrthogonalProjection] (y0 : H0) (ym f : Hm) (y1 : H1) (hym : ym ∈ Zm)
    (a : Hm →ₗ[ℝ] Hm →ₗ[ℝ] ℝ) (ha : ∀ v, 0 ≤ a v v) (K : Hm →ₗ[ℝ] C) (g n d c0 c1 : C) (γ τ lam L0 L1 : ℝ)
    (hτ : 0 ≤ τ) (hd : ⟪n, d⟫_ℝ ≠ 0)
    (heq : ∀ v ∈ Zm, ⟪ym - J0 y0, v⟫_ℝ + (τ / 2) * a ym v
      = -(τ / 2) * γ * ⟪g, StepTheorem.proj n d (K v)⟫_ℝ + (τ / 2) * ⟪f, v⟫_ℝ)
    (hc : c1 = c0 + τ • K ym + lam • d) (hA : ⟪n, c1 - c0⟫_ℝ = 0) (hg : ⟪g, c1 - c0⟫_ℝ = L1 - L0)
    (hy1 : y1 = Z1.starProjection (J1 ((2 : ℝ) • ym - J0 y0))) :
    (∀ G0 G1 : ℝ, τ * ⟪f, ym⟫_ℝ = -(G1 - G0) →
      1 / 2 * ‖y1‖ ^ 2 + γ * L1 + G1 ≤ 1 / 2 * ‖y0‖ ^ 2 + γ * L0 + G0 - τ * a ym ym) ∧
    (∀ e0 : H0, J0 e0 ∈ Zm → J1 (J0 e0) ∈ Z1 → a ym (J0 e0) = 0 →
      ⟪g, StepTheorem.proj n d (K (J0 e0))⟫_ℝ = 0 → ⟪y1, J1 (J0 e0)⟫_ℝ = ⟪y0, e0⟫_ℝ + τ * ⟪f, J0 e0⟫_ℝ) ∧
    (∀ E : Submodule ℝ H0, (∀ e ∈ E, J0 e ∈ Zm) → (∀ e ∈ E, J1 (J0 e) ∈ Z1) → (∀ e ∈ E, a ym (J0 e) = 0) →
      (∀ e ∈ E, ⟪g, StepTheorem.proj n d (K (J0 e))⟫_ℝ = 0) → f = 0 → 0 ≤ γ * (L1 - L0) → y0 ∈ E →
      y1 = J1 (J0 y0)) := by
  set Z1' : Submodule ℝ Hm := Z1.map (J1.symm.toLinearEquiv : H1 →ₗ[ℝ] Hm) with hZ
  have hP : ∀ x, Z1'.starProjection x = J1.symm (Z1.starProjection (J1 x)) := by
    intro x
    have := Submodule.starProjection_map_apply J1.symm Z1 x
    rwa [LinearIsometryEquiv.symm_symm] at this
  have mem : ∀ x, J1 x ∈ Z1 → x ∈ Z1' := fun x hx =>
    Submodule.mem_map.mpr ⟨J1 x, hx, J1.symm_apply_apply x⟩
  have hy : J1.symm y1 = Z1'.starProjection ((2 : ℝ) • ym - J0 y0) := by rw [hP, hy1]
  obtain ⟨en, mom, unif⟩ := StepTheorem.step_theorem Zm Z1' ym (J0 y0) f (J1.symm y1) hym a ha K g n d c0 c1
    γ τ lam L0 L1 hτ hd heq hc hA hg hy
  refine ⟨fun G0 G1 h => ?_, fun e0 h1 h2 h3 h4 => ?_, fun E h1 h2 h3 h4 h5 h6 h7 => ?_⟩
  · have := en G0 G1 h
    rwa [LinearIsometryEquiv.norm_map, LinearIsometryEquiv.norm_map] at this
  · have := mom (J0 e0) h1 (mem _ h2) h3 h4
    rw [LinearIsometryEquiv.inner_map_map] at this
    rw [← this, ← J1.inner_map_map, J1.apply_symm_apply]
  · have := unif (E.map (J0.toLinearEquiv : H0 →ₗ[ℝ] Hm)) ?_ ?_ ?_ ?_ h5 h6 (Submodule.mem_map_of_mem h7)
    · rw [← this, J1.apply_symm_apply]
    · rintro _ ⟨e, he, rfl⟩; exact h1 e he
    · rintro _ ⟨e, he, rfl⟩; exact mem _ (h2 e he)
    · rintro _ ⟨e, he, rfl⟩; exact h3 e he
    · rintro _ ⟨e, he, rfl⟩; exact h4 e he

end CrestFormal.L1.StepD

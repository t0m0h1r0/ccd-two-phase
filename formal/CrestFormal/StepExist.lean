import Mathlib.Algebra.Order.Star.Real
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Analysis.InnerProductSpace.Projection.Minimal
import Mathlib.Analysis.LocallyConvex.Separation
import Mathlib.Analysis.Convex.Topology

/-! 研究 #685 の (26)(27)（B 7977227558・7977250276、命題の形 E 7977243092）：段の解の一意の存在・重み。 -/

namespace CrestFormal.StepExist

open scoped InnerProductSpace
open Finset

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- 有限個の点の Minty の不等式は、球の中に共通の解を持つ。 -/
theorem minty_finite (F : E → E) (mono : ∀ x y, 0 ≤ ⟪F x - F y, x - y⟫_ℝ) (R : ℝ) (hR : 0 ≤ R)
    {ι : Type*} [Fintype ι] (x : ι → E) (hx : ∀ i, x i ∈ Metric.closedBall (0 : E) R) :
    ∃ y ∈ Metric.closedBall (0 : E) R, ∀ i, 0 ≤ ⟪F (x i), x i - y⟫_ℝ := by
  classical
  by_contra hne
  push Not at hne
  set g : E → (ι → ℝ) := fun y i => ⟪F (x i), x i - y⟫_ℝ with hg
  set P : Set (ι → ℝ) := {p | ∀ i, 0 ≤ p i} with hP
  set C : Set (ι → ℝ) := g '' Metric.closedBall (0 : E) R with hC
  have gc : Continuous g := continuous_pi fun i => continuous_const.inner (continuous_const.sub continuous_id)
  have Cc : IsCompact C := (isCompact_closedBall _ _).image gc
  have Cconv : Convex ℝ C := by
    rintro _ ⟨y, hy, rfl⟩ _ ⟨z, hz, rfl⟩ a b ha hb hab
    refine ⟨a • y + b • z, (convex_closedBall (0 : E) R) hy hz ha hb hab, ?_⟩
    funext i
    simp only [hg, Pi.add_apply, Pi.smul_apply, smul_eq_mul, inner_sub_right, inner_add_right,
      real_inner_smul_right]
    linear_combination (-⟪F (x i), x i⟫_ℝ) * hab
  have Pconv : Convex ℝ P := by
    intro p hp q hq a b ha hb _ i
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    exact add_nonneg (mul_nonneg ha (hp i)) (mul_nonneg hb (hq i))
  have Pcl : IsClosed P := by
    have : P = ⋂ i, {p : ι → ℝ | 0 ≤ p i} := by ext p; simp [hP]
    rw [this]; exact isClosed_iInter fun i => isClosed_le continuous_const (continuous_apply i)
  have dis : Disjoint C P := by
    rw [Set.disjoint_left]
    rintro _ ⟨y, hy, rfl⟩ hp
    obtain ⟨i, hi⟩ := hne y hy
    exact absurd (hp i) (not_le.mpr hi)
  obtain ⟨f, u, v, hfC, huv, hfP⟩ := geometric_hahn_banach_compact_closed Cconv Cc Pconv Pcl dis
  set l : ι → ℝ := fun i => f (Pi.single i 1) with hl
  have fsum : ∀ p : ι → ℝ, f p = ∑ i, p i * l i := by
    intro p
    conv_lhs => rw [← Finset.univ_sum_single p]
    rw [map_sum]
    refine sum_congr rfl fun i _ => ?_
    have : Pi.single i (p i) = p i • (Pi.single i (1 : ℝ) : ι → ℝ) := by
      rw [← Pi.single_smul', smul_eq_mul, mul_one]
    rw [this, map_smul, smul_eq_mul]
  have v0 : v < 0 := by
    have := hfP 0 (fun i => le_refl _)
    rwa [map_zero] at this
  have l0 : ∀ i, 0 ≤ l i := by
    intro i
    by_contra hneg
    push Not at hneg
    have t0 : 0 ≤ v / l i := div_nonneg_of_nonpos v0.le hneg.le
    have mem : Pi.single i (v / l i) ∈ P := by
      intro j
      by_cases h : j = i
      · subst h; rw [Pi.single_eq_same]; exact t0
      · rw [Pi.single_eq_of_ne h]
    have := hfP _ mem
    have e : Pi.single i (v / l i) = (v / l i) • (Pi.single i (1 : ℝ) : ι → ℝ) := by
      rw [← Pi.single_smul', smul_eq_mul, mul_one]
    rw [e, map_smul, smul_eq_mul] at this
    change v < v / l i * l i at this
    rw [div_mul_cancel₀ _ hneg.ne] at this
    exact lt_irrefl _ this
  have neg : ∀ y ∈ Metric.closedBall (0 : E) R, ∑ i, g y i * l i < 0 := by
    intro y hy
    have := hfC _ ⟨y, hy, rfl⟩
    rw [fsum] at this
    linarith
  have z0 : (0 : E) ∈ Metric.closedBall (0 : E) R := by simpa using hR
  have Lpos : 0 < ∑ i, l i := by
    refine lt_of_le_of_ne (sum_nonneg fun i _ => l0 i) fun h => ?_
    have all : ∀ i, l i = 0 := fun i =>
      (sum_eq_zero_iff_of_nonneg fun i _ => l0 i).mp h.symm i (mem_univ i)
    have := neg 0 z0
    simp [all] at this
  set L := ∑ i, l i with hLdef
  set w : ι → ℝ := fun i => l i / L with hw
  have w0 : ∀ i, 0 ≤ w i := fun i => div_nonneg (l0 i) Lpos.le
  have w1 : ∑ i, w i = 1 := by
    simp only [hw, ← Finset.sum_div, ← hLdef]; exact div_self Lpos.ne'
  set y := ∑ i, w i • x i with hy
  have ymem : y ∈ Metric.closedBall (0 : E) R :=
    (convex_closedBall (0 : E) R).sum_mem (fun i _ => w0 i) w1 fun i _ => hx i
  have neg' : ∑ i, w i * ⟪F (x i), x i - y⟫_ℝ < 0 := by
    have e : ∑ i, w i * ⟪F (x i), x i - y⟫_ℝ = (∑ i, g y i * l i) / L := by
      rw [sum_div]; refine sum_congr rfl fun i _ => ?_
      simp only [hw, hg]; ring
    rw [e]; exact div_neg_of_neg_of_pos (neg y ymem) Lpos
  have yx : ∀ i, x i - y = ∑ j, w j • (x i - x j) := by
    intro i
    simp only [smul_sub, sum_sub_distrib, ← sum_smul, w1, one_smul, ← hy]
  set S := ∑ i, ∑ j, w i * w j * ⟪F (x i), x i - x j⟫_ℝ with hS
  have e1 : ∑ i, w i * ⟪F (x i), x i - y⟫_ℝ = S := by
    refine sum_congr rfl fun i _ => ?_
    rw [yx i, inner_sum, mul_sum]
    refine sum_congr rfl fun j _ => ?_
    rw [real_inner_smul_right]; ring
  have e2 : S = ∑ i, ∑ j, w i * w j * ⟪F (x j), x j - x i⟫_ℝ := by
    rw [hS, sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  have pos : 0 ≤ S + S := by
    conv_rhs => arg 2; rw [e2]
    rw [hS, ← sum_add_distrib]
    refine sum_nonneg fun i _ => ?_
    rw [← sum_add_distrib]
    refine sum_nonneg fun j _ => ?_
    have m := mono (x i) (x j)
    have neg_sw : x j - x i = -(x i - x j) := (neg_sub _ _).symm
    rw [neg_sw, inner_neg_right]
    rw [inner_sub_left] at m
    have := mul_nonneg (mul_nonneg (w0 i) (w0 j)) m
    linear_combination this
  rw [e1] at neg'
  linarith

/-- 連続で単調な `M` に対し、`y + M y = b` はただ 1 つの解を持つ（有限次元）。 -/
theorem monotone_solve (M : E → E) (hc : Continuous M) (hm : ∀ x y, 0 ≤ ⟪M x - M y, x - y⟫_ℝ) (b : E) :
    ∃! y, y + M y = b := by
  set F : E → E := fun y => y + M y - b with hF
  have strong : ∀ x y, ‖x - y‖ ^ 2 ≤ ⟪F x - F y, x - y⟫_ℝ := by
    intro x y
    have e : F x - F y = (x - y) + (M x - M y) := by simp only [hF]; abel
    rw [e, inner_add_left, real_inner_self_eq_norm_sq]
    linarith [hm x y]
  have mono : ∀ x y, 0 ≤ ⟪F x - F y, x - y⟫_ℝ := fun x y => le_trans (sq_nonneg _) (strong x y)
  have Fc : Continuous F := (continuous_id.add hc).sub continuous_const
  set R := ‖F 0‖ + 1 with hR
  have R0 : 0 ≤ R := by positivity
  set B := Metric.closedBall (0 : E) R with hB
  set S : B → Set E := fun x => {y | 0 ≤ ⟪F x.1, x.1 - y⟫_ℝ} with hS
  have closed : ∀ x, IsClosed (S x) := fun x =>
    isClosed_le continuous_const (continuous_const.inner (continuous_const.sub continuous_id))
  have ne : (B ∩ ⋂ x, S x).Nonempty := by
    refine (isCompact_closedBall (0 : E) R).inter_iInter_nonempty S closed fun t => ?_
    obtain ⟨y, hy, h⟩ := minty_finite F mono R R0 (fun i : t => i.1.1) (fun i => i.1.2)
    exact ⟨y, hy, Set.mem_iInter₂.mpr fun x hx => h ⟨x, hx⟩⟩
  obtain ⟨y, hyB, hyS⟩ := ne
  have minty : ∀ x ∈ B, 0 ≤ ⟪F x, x - y⟫_ℝ := fun x hx => Set.mem_iInter.mp hyS ⟨x, hx⟩
  have stam : ∀ x ∈ B, 0 ≤ ⟪F y, x - y⟫_ℝ := by
    intro x hx
    set φ : ℝ → ℝ := fun t => ⟪F (y + t • (x - y)), x - y⟫_ℝ with hφ
    have φc : Continuous φ :=
      (Fc.comp (continuous_const.add (continuous_id.smul continuous_const))).inner continuous_const
    have pos : ∀ t ∈ Set.Ioc (0 : ℝ) 1, 0 ≤ φ t := by
      intro t ht
      have mem : y + t • (x - y) ∈ B :=
        (convex_closedBall (0 : E) R).add_smul_sub_mem hyB hx ⟨ht.1.le, ht.2⟩
      have := minty _ mem
      rw [add_sub_cancel_left, real_inner_smul_right] at this
      exact nonneg_of_mul_nonneg_right this ht.1
    have lim : Filter.Tendsto φ (nhdsWithin 0 (Set.Ioi 0)) (nhds (φ 0)) :=
      (φc.tendsto 0).mono_left nhdsWithin_le_nhds
    have ev : ∀ᶠ t in nhdsWithin (0 : ℝ) (Set.Ioi 0), 0 ≤ φ t := by
      filter_upwards [Ioc_mem_nhdsGT (show (0 : ℝ) < 1 by norm_num)] with t ht using pos t ht
    have := ge_of_tendsto lim ev
    simpa [hφ] using this
  have inner_lt : ‖y‖ < R := by
    have z : (0 : E) ∈ B := by simpa [hB] using R0
    have h1 := stam 0 z
    have h2 := strong y 0
    rw [sub_zero, inner_sub_left] at h2
    rw [zero_sub, inner_neg_right] at h1
    have h3 := neg_le_of_abs_le (abs_real_inner_le_norm (F 0) y)
    have : ‖y‖ ^ 2 ≤ ‖F 0‖ * ‖y‖ := by linarith
    have : ‖y‖ ≤ ‖F 0‖ := by
      rcases eq_or_lt_of_le (norm_nonneg y) with h | h
      · rw [← h]; exact norm_nonneg _
      · exact le_of_mul_le_mul_right (by nlinarith) h
    linarith
  have zero : F y = 0 := by
    by_contra h0
    have n0 : 0 < ‖F y‖ := norm_pos_iff.mpr h0
    set δ := (R - ‖y‖) / ‖F y‖ with hδ
    have δ0 : 0 < δ := div_pos (by linarith) n0
    have mem : y - δ • F y ∈ B := by
      rw [hB, mem_closedBall_zero_iff]
      refine le_trans (norm_sub_le _ _) ?_
      rw [norm_smul, Real.norm_of_nonneg δ0.le, hδ, div_mul_cancel₀ _ n0.ne']
      linarith
    have := stam _ mem
    rw [sub_sub_cancel_left, inner_neg_right, real_inner_smul_right, real_inner_self_eq_norm_sq] at this
    have : 0 < δ * ‖F y‖ ^ 2 := mul_pos δ0 (pow_pos n0 2)
    linarith
  have sol : y + M y = b := sub_eq_zero.mp zero
  refine ⟨y, sol, fun z hz => ?_⟩
  have hz' : F z = 0 := sub_eq_zero.mpr hz
  have := strong z y
  rw [hz', zero, sub_self, inner_zero_left] at this
  have : ‖z - y‖ = 0 := by
    have := le_antisymm this (sq_nonneg _)
    exact pow_eq_zero_iff two_ne_zero |>.mp this
  exact sub_eq_zero.mp (norm_eq_zero.mp this)

variable {C : Type*} [NormedAddCommGroup C] [InnerProductSpace ℝ C] [FiniteDimensional ℝ C]

/-- (26b) 固定の空間・固定の界面の段：`G` が連続で単調・`a` が半正定値（対称は要らない）・`σ, τ ≥ 0` なら、解が在ってただ 1 つ。
(26a) は `σ = 0`。 -/
theorem step_exists (Km : Submodule ℝ E) (a : E →ₗ[ℝ] E →ₗ[ℝ] ℝ) (ha : ∀ x, 0 ≤ a x x) (τ σ : ℝ) (hτ : 0 ≤ τ)
    (hσ : 0 ≤ σ) (K : E →ₗ[ℝ] C) (G : C → C) (Gc : Continuous G) (Gm : ∀ c c', 0 ≤ ⟪G c - G c', c - c'⟫_ℝ)
    (c0 : C) (y0 f : E) :
    ∃! y, y ∈ Km ∧ ∀ v ∈ Km, ⟪y - y0, v⟫_ℝ + (τ / 2) * a y v
      + (τ / 2) * σ * ⟪G (c0 + (τ / 2) • K y), K v⟫_ℝ = (τ / 2) * ⟪f, v⟫_ℝ := by
  -- `a` を `Km` の上の写しにする
  let A : Km →ₗ[ℝ] Km :=
    { toFun := fun y => (InnerProductSpace.toDual ℝ Km).symm
        (LinearMap.toContinuousLinearMap ((a y.1).comp Km.subtype))
      map_add' := fun x y => by
        rw [← map_add]; congr 1; ext v; simp
      map_smul' := fun r x => by
        rw [RingHom.id_apply, show r • (InnerProductSpace.toDual ℝ Km).symm
          (LinearMap.toContinuousLinearMap ((a x.1).comp Km.subtype))
          = (InnerProductSpace.toDual ℝ Km).symm (r • LinearMap.toContinuousLinearMap ((a x.1).comp Km.subtype)) by
            rw [LinearIsometryEquiv.map_smulₛₗ]; simp]
        congr 1; ext v; simp }
  have Aval : ∀ y v : Km, ⟪A y, v⟫_ℝ = a y.1 v.1 := fun y v => by
    change ⟪(InnerProductSpace.toDual ℝ Km).symm _, v⟫_ℝ = _
    rw [InnerProductSpace.toDual_symm_apply]; rfl
  set KK : Km →ₗ[ℝ] C := K ∘ₗ Km.subtype with hKK
  set M : Km → Km := fun y => (τ / 2) • A y + ((τ / 2) * σ) • LinearMap.adjoint KK (G (c0 + (τ / 2) • KK y)) with hM
  have t0 : 0 ≤ τ / 2 := by linarith
  have Mc : Continuous M := by
    refine (Continuous.const_smul (A.continuous_of_finiteDimensional) (τ / 2)).add (Continuous.const_smul ?_ ((τ / 2) * σ))
    exact (LinearMap.adjoint KK).continuous_of_finiteDimensional.comp
      (Gc.comp (continuous_const.add (KK.continuous_of_finiteDimensional.const_smul _)))
  have Mm : ∀ x y, 0 ≤ ⟪M x - M y, x - y⟫_ℝ := by
    intro x y
    have e : M x - M y = (τ / 2) • A (x - y) + ((τ / 2) * σ) • LinearMap.adjoint KK
        (G (c0 + (τ / 2) • KK x) - G (c0 + (τ / 2) • KK y)) := by
      simp only [hM, map_sub, smul_sub]; abel
    rw [e, inner_add_left, real_inner_smul_left, real_inner_smul_left, Aval, LinearMap.adjoint_inner_left]
    have h1 := mul_nonneg t0 (ha (x - y).1)
    have h2 := Gm (c0 + (τ / 2) • KK x) (c0 + (τ / 2) • KK y)
    rw [add_sub_add_left_eq_sub, ← smul_sub, ← map_sub, real_inner_smul_right] at h2
    have h3 := mul_nonneg hσ h2
    nlinarith
  set b : Km := Km.orthogonalProjection (y0 + (τ / 2) • f) with hb
  have iff : ∀ y : Km, y + M y = b ↔ ∀ v ∈ Km, ⟪y.1 - y0, v⟫_ℝ + (τ / 2) * a y.1 v
      + (τ / 2) * σ * ⟪G (c0 + (τ / 2) • K y.1), K v⟫_ℝ = (τ / 2) * ⟪f, v⟫_ℝ := by
    intro y
    have val : ∀ v : Km, ⟪y + M y - b, v⟫_ℝ = ⟪y.1 - y0, v.1⟫_ℝ + (τ / 2) * a y.1 v.1
        + (τ / 2) * σ * ⟪G (c0 + (τ / 2) • K y.1), K v.1⟫_ℝ - (τ / 2) * ⟪f, v.1⟫_ℝ := by
      intro v
      have bv : ⟪b, v⟫_ℝ = ⟪y0, v.1⟫_ℝ + (τ / 2) * ⟪f, v.1⟫_ℝ := by
        rw [hb, Submodule.inner_orthogonalProjectionOnto_eq_of_mem_right, inner_add_left, real_inner_smul_left]
      have Mv : ⟪M y, v⟫_ℝ = (τ / 2) * a y.1 v.1 + (τ / 2) * σ * ⟪G (c0 + (τ / 2) • K y.1), K v.1⟫_ℝ := by
        simp only [hM]
        rw [inner_add_left, real_inner_smul_left, real_inner_smul_left, Aval, LinearMap.adjoint_inner_left]
        rfl
      rw [inner_sub_left, inner_add_left, bv, Mv, Submodule.coe_inner, inner_sub_left]; ring
    constructor
    · intro h v hv
      have := val ⟨v, hv⟩
      rw [h, sub_self, inner_zero_left] at this
      dsimp only at this
      linarith
    · intro h
      have z : y + M y - b = 0 := by
        refine inner_self_eq_zero (𝕜 := ℝ).mp ?_
        rw [val, h _ (y + M y - b).2, sub_self]
      exact sub_eq_zero.mp z
  obtain ⟨y, hy, uniq⟩ := monotone_solve M Mc Mm b
  refine ⟨y.1, ⟨y.2, (iff y).mp hy⟩, fun z hz => ?_⟩
  have := uniq ⟨z, hz.1⟩ ((iff ⟨z, hz.1⟩).mpr hz.2)
  exact congrArg Subtype.val this

/-- (26c) 線分の長さの離散の勾配 `g(a₀,a) = (a₀+a)/(‖a₀‖+‖a‖)`。 -/
noncomputable def segGrad (a0 a : E) : E := (‖a0‖ + ‖a‖)⁻¹ • (a0 + a)

/-- (26c) `g·(a − a₀) = ‖a‖ − ‖a₀‖`。 -/
theorem segGrad_secant (a0 a : E) (h : 0 < ‖a0‖ + ‖a‖) : ⟪segGrad a0 a, a - a0⟫_ℝ = ‖a‖ - ‖a0‖ := by
  have e : ⟪a0 + a, a - a0⟫_ℝ = (‖a0‖ + ‖a‖) * (‖a‖ - ‖a0‖) := by
    rw [inner_add_left, inner_sub_right, inner_sub_right, real_inner_comm a a0, real_inner_self_eq_norm_sq,
      real_inner_self_eq_norm_sq]; ring
  rw [segGrad, real_inner_smul_left, e, ← mul_assoc, inv_mul_cancel₀ h.ne', one_mul]

/-- (26c) `a₀ ≠ 0` なら `g(a₀, ·)` は単調（全ての `a, b`）で連続。 -/
theorem segGrad_monotone (a0 : E) (h0 : a0 ≠ 0) :
    (∀ a b, 0 ≤ ⟪segGrad a0 a - segGrad a0 b, a - b⟫_ℝ) ∧ Continuous (segGrad a0) := by
  have α0 : 0 < ‖a0‖ := norm_pos_iff.mpr h0
  refine ⟨fun a b => ?_, ?_⟩
  swap
  · refine Continuous.smul (Continuous.inv₀ (continuous_const.add continuous_norm) fun a => ?_)
      (continuous_const.add continuous_id)
    exact (add_pos_of_pos_of_nonneg α0 (norm_nonneg a)).ne'
  have s0 : 0 < ‖a0‖ + ‖a‖ := add_pos_of_pos_of_nonneg α0 (norm_nonneg _)
  have t0 : 0 < ‖a0‖ + ‖b‖ := add_pos_of_pos_of_nonneg α0 (norm_nonneg _)
  set α := ‖a0‖ with hα
  set x := ‖a‖ with hx
  set y := ‖b‖ with hy
  set c := ⟪a, b⟫_ℝ with hc
  set p := ⟪a0, a⟫_ℝ with hp
  set q := ⟪a0, b⟫_ℝ with hq
  have e : ⟪segGrad a0 a - segGrad a0 b, a - b⟫_ℝ
      = ((α + y) * (p - q + x ^ 2 - c) - (α + x) * (p - q + c - y ^ 2)) / ((α + x) * (α + y)) := by
    have ha : ⟪a0 + a, a - b⟫_ℝ = p - q + x ^ 2 - c := by
      rw [inner_add_left, inner_sub_right, inner_sub_right, real_inner_self_eq_norm_sq]; ring
    have hb : ⟪a0 + b, a - b⟫_ℝ = p - q + c - y ^ 2 := by
      rw [inner_add_left, inner_sub_right, inner_sub_right, real_inner_comm a b, real_inner_self_eq_norm_sq]; ring
    rw [segGrad, segGrad, inner_sub_left, real_inner_smul_left, real_inner_smul_left, ha, hb, ← hα, ← hx, ← hy]
    field_simp
  rw [e]
  refine div_nonneg ?_ (mul_pos s0 t0).le
  have D2 : ‖a - b‖ ^ 2 = x ^ 2 + y ^ 2 - 2 * c := by
    rw [norm_sub_sq_real, ← hx, ← hy, ← hc]; ring
  have dD : |x - y| ≤ ‖a - b‖ := abs_norm_sub_norm_le a b
  have pq : |p - q| ≤ α * ‖a - b‖ := by
    rw [hp, hq, ← inner_sub_right]
    exact abs_real_inner_le_norm _ _
  have cxy : c ≤ x * y := real_inner_le_norm a b
  have x0 : 0 ≤ x := norm_nonneg _
  have y0 : 0 ≤ y := norm_nonneg _
  have D0 : 0 ≤ ‖a - b‖ := norm_nonneg _
  have prod : (x - y) * (p - q) ≤ α * ‖a - b‖ ^ 2 := by
    refine le_trans (le_abs_self _) ?_
    rw [abs_mul]
    refine le_trans (mul_le_mul dD pq (abs_nonneg _) D0) (le_of_eq (by ring))
  have rest : 0 ≤ (x + y) * (x * y - c) := mul_nonneg (add_nonneg x0 y0) (by linarith)
  have id : (α + y) * (p - q + x ^ 2 - c) - (α + x) * (p - q + c - y ^ 2)
      = α * (x ^ 2 + y ^ 2 - 2 * c) - (x - y) * (p - q) + (x + y) * (x * y - c) := by ring
  rw [id, ← D2]; linarith

/-- (26c) 長さの項 `G(c) = Σ Dᵢ† g(a₀ᵢ, bᵢ + Dᵢ c)`（`a₀ᵢ ≠ 0`）は連続で単調：`step_exists` の仮定を満たす。 -/
theorem length_gradient_monotone {C : Type*} [NormedAddCommGroup C] [InnerProductSpace ℝ C]
    [FiniteDimensional ℝ C] {ι : Type*} (s : Finset ι) (a0 b : ι → E) (D : ι → C →ₗ[ℝ] E) (w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h0 : ∀ i ∈ s, a0 i ≠ 0) :
    let G : C → C := fun c => ∑ i ∈ s, w i • LinearMap.adjoint (D i) (segGrad (a0 i) (b i + D i c))
    Continuous G ∧ ∀ c c', 0 ≤ ⟪G c - G c', c - c'⟫_ℝ := by
  intro G
  refine ⟨continuous_finsetSum s fun i hi => ?_, fun c c' => ?_⟩
  · refine Continuous.const_smul ?_ (w i)
    exact (LinearMap.adjoint (D i)).continuous_of_finiteDimensional.comp
      ((segGrad_monotone (a0 i) (h0 i hi)).2.comp (continuous_const.add (D i).continuous_of_finiteDimensional))
  · simp only [G, ← Finset.sum_sub_distrib, sum_inner]
    refine Finset.sum_nonneg fun i hi => ?_
    rw [← smul_sub, ← map_sub, real_inner_smul_left, LinearMap.adjoint_inner_left]
    have := (segGrad_monotone (a0 i) (h0 i hi)).1 (b i + D i c) (b i + D i c')
    rw [add_sub_add_left_eq_sub, ← map_sub] at this
    exact mul_nonneg (hw i hi) this

/-- (27) 重みの上界。 -/
theorem weight_bound (eL eH : E) (ρL ρH wL wH : ℝ) (hL : 0 < ρL) (hH : 0 < ρH) :
    ‖wL • eL + wH • eH‖ ^ 2 ≤ (wL ^ 2 / ρL + wH ^ 2 / ρH) * (ρL * ‖eL‖ ^ 2 + ρH * ‖eH‖ ^ 2) := by
  have h : ‖wL • eL + wH • eH‖ ≤ |wL| * ‖eL‖ + |wH| * ‖eH‖ := by
    refine le_trans (norm_add_le _ _) (le_of_eq ?_)
    rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs]
  refine le_trans (pow_le_pow_left₀ (norm_nonneg _) h 2) ?_
  have id : (wL ^ 2 / ρL + wH ^ 2 / ρH) * (ρL * ‖eL‖ ^ 2 + ρH * ‖eH‖ ^ 2) - (|wL| * ‖eL‖ + |wH| * ‖eH‖) ^ 2
      = (|wL| * ρH * ‖eH‖ - |wH| * ρL * ‖eL‖) ^ 2 / (ρL * ρH) := by
    rw [← sq_abs wL, ← sq_abs wH]; field_simp; ring
  have : 0 ≤ (|wL| * ρH * ‖eH‖ - |wH| * ρL * ‖eL‖) ^ 2 / (ρL * ρH) :=
    div_nonneg (sq_nonneg _) (mul_pos hL hH).le
  linarith

/-- (27) 等号：`e_α = (w_α/ρ_α) v`。 -/
theorem weight_equality (v : E) (ρL ρH wL wH : ℝ) (hL : 0 < ρL) (hH : 0 < ρH) :
    ‖wL • ((wL / ρL) • v) + wH • ((wH / ρH) • v)‖ ^ 2
      = (wL ^ 2 / ρL + wH ^ 2 / ρH) * (ρL * ‖(wL / ρL) • v‖ ^ 2 + ρH * ‖(wH / ρH) • v‖ ^ 2) := by
  have c : 0 ≤ wL ^ 2 / ρL + wH ^ 2 / ρH :=
    add_nonneg (div_nonneg (sq_nonneg _) hL.le) (div_nonneg (sq_nonneg _) hH.le)
  have e : wL • ((wL / ρL) • v) + wH • ((wH / ρH) • v) = (wL ^ 2 / ρL + wH ^ 2 / ρH) • v := by
    rw [smul_smul, smul_smul, ← add_smul]; congr 1; ring
  rw [e, norm_smul, norm_smul, norm_smul, Real.norm_of_nonneg c, mul_pow, mul_pow, mul_pow]
  simp only [Real.norm_eq_abs, sq_abs]
  field_simp

/-- (27) 和 1 の重みで係数が最小なのは `ρ_α/(ρ_L+ρ_H)` だけ。½ ではその `(1+r)²/(4r)` 倍。 -/
theorem weight_optimal (ρL ρH wL : ℝ) (hL : 0 < ρL) (hH : 0 < ρH) :
    1 / (ρL + ρH) ≤ wL ^ 2 / ρL + (1 - wL) ^ 2 / ρH ∧
      (wL ^ 2 / ρL + (1 - wL) ^ 2 / ρH = 1 / (ρL + ρH) ↔ wL = ρL / (ρL + ρH)) ∧
      (1 / 2) ^ 2 / ρL + (1 / 2) ^ 2 / ρH = (1 + ρH / ρL) ^ 2 / (4 * (ρH / ρL)) * (1 / (ρL + ρH)) := by
  have s : 0 < ρL + ρH := by linarith
  have id : wL ^ 2 / ρL + (1 - wL) ^ 2 / ρH - 1 / (ρL + ρH)
      = (wL * (ρL + ρH) - ρL) ^ 2 / (ρL * ρH * (ρL + ρH)) := by
    field_simp; ring
  have den : 0 < ρL * ρH * (ρL + ρH) := mul_pos (mul_pos hL hH) s
  refine ⟨?_, ?_, ?_⟩
  · have := div_nonneg (sq_nonneg (wL * (ρL + ρH) - ρL)) den.le
    linarith
  · rw [← sub_eq_zero, id, div_eq_zero_iff, or_iff_left den.ne', pow_eq_zero_iff two_ne_zero, sub_eq_zero,
      eq_div_iff s.ne']
  · field_simp; ring

end CrestFormal.StepExist

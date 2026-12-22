import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Analysis.InnerProductSpace.Projection.Submodule
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional

/-! 研究 #685 の波 1：射影を使う命題（A1・A2・A3・A10・B8 と、A9 の抽象の部分）。
`ρ` の重みの L² は、内積の空間の内積として読む（`ρ > 0` の時）。 -/

namespace CrestFormal.Projection

open Submodule
open scoped RealInnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

section A1

variable (K : Submodule ℝ E) [K.HasOrthogonalProjection]

/-- A1：直交射影はエネルギーを増やさない。 -/
theorem energy_nonincreasing (x : E) : ‖K.starProjection x‖ ^ 2 ≤ ‖x‖ ^ 2 :=
  pow_le_pow_left₀ (norm_nonneg _) (norm_starProjection_apply_le K x) 2

/-- A1：`K` の中で最も近い。 -/
theorem best_approximation (x v : E) (hv : v ∈ K) : ‖x - K.starProjection x‖ ≤ ‖x - v‖ := by
  rw [starProjection_minimal]
  exact ciInf_le ⟨0, Set.forall_mem_range.mpr fun _ => norm_nonneg _⟩ (⟨v, hv⟩ : K)

/-- A1：`K` に在る場は動かない。 -/
theorem fixes (x : E) (hx : x ∈ K) : K.starProjection x = x :=
  starProjection_eq_self_iff.mpr hx

end A1

section A2

/-- A2：拘束を外した試しの空間 `V`、拘束を満たす部分空間 `Z ≤ V`。射影の結果 `u⁺ = P_Z u*` と、
乗数の働き（`V` の上の汎関数 `v ↦ ⟪u* − u⁺, v⟫`）の 2 つが同じ 2 つの入力が、`w` の収支 `⟪u⁺ − u*, w⟫` も同じに
する（収支が `(u⁺, λ)` だけで決まる）のは、`w ∈ V` の時に限る。 -/
theorem balance_determined_iff (V Z : Submodule ℝ E) [FiniteDimensional ℝ V] [Z.HasOrthogonalProjection]
    (hZ : Z ≤ V) (w : E) :
    (∀ u u' : E, Z.starProjection u = Z.starProjection u' →
        (∀ v ∈ V, ⟪u - Z.starProjection u, v⟫ = ⟪u' - Z.starProjection u', v⟫) →
        ⟪Z.starProjection u - u, w⟫ = ⟪Z.starProjection u' - u', w⟫) ↔ w ∈ V := by
  constructor
  · intro h
    have key : ∀ u ∈ Vᗮ, ⟪u, w⟫ = 0 := by
      intro u hu
      have hP : Z.starProjection u = 0 := by
        rw [starProjection_apply_eq_zero_iff]
        exact orthogonal_le hZ hu
      have := h u 0 (by rw [hP, map_zero]) (by
        intro v hv
        rw [hP, map_zero, sub_zero, sub_zero, inner_zero_left]
        exact inner_left_of_mem_orthogonal hv hu)
      rw [hP, map_zero, zero_sub, sub_zero, inner_neg_left, inner_zero_left] at this
      exact neg_eq_zero.mp this
    have : w ∈ Vᗮᗮ := (mem_orthogonal _ _).mpr key
    rwa [orthogonal_orthogonal] at this
  · intro hw u u' _ hlam
    have h := hlam w hw
    rw [← neg_sub u, inner_neg_left, ← neg_sub u', inner_neg_left, h]

end A2

section A3

/-- A3：(ii-M) の 1 段。`y_m ∈ K_m` は中点の式の解（**存在は仮定**）、`y₁ = P₁(2 y_m − y₀)`。
`a` はどんな 2 変数の関数でもよい（`τ` と `a` の符号は要らない）。 -/
theorem midpoint_energy (Km K1 : Submodule ℝ E) [K1.HasOrthogonalProjection] (a : E → E → ℝ)
    (τ : ℝ) (y0 ym f : E) (hym : ym ∈ Km)
    (heq : ∀ v ∈ Km, ⟪ym - y0, v⟫ + τ / 2 * a ym v = τ / 2 * ⟪f, v⟫) :
    ‖K1.starProjection ((2 : ℝ) • ym - y0)‖ ^ 2
      ≤ ‖y0‖ ^ 2 - 2 * τ * a ym ym + 2 * τ * ⟪f, ym⟫ := by
  have h1 := energy_nonincreasing K1 ((2 : ℝ) • ym - y0)
  have h2 : ‖(2 : ℝ) • ym - y0‖ ^ 2 = ‖y0‖ ^ 2 + 4 * ⟪ym - y0, ym⟫ := by
    rw [norm_sub_sq_real, norm_smul, mul_pow, inner_sub_left, real_inner_self_eq_norm_sq,
      real_inner_smul_left, real_inner_comm ym y0, Real.norm_ofNat]
    ring
  have h3 := heq ym hym
  linarith

end A3

section A10

/-- A10：軽い相だけの許容の動き `W` の上の式 `ρ ⟪u, v⟫ = ℓ v` から、`W` の上の表現 `g` を使って
`P_W u = g / ρ`。よって `‖u‖ ≥ ‖g‖ / ρ`（`‖g‖` が原文の `d_L`）。 -/
theorem light_phase_lower_bound (W : Submodule ℝ E) [W.HasOrthogonalProjection] (ρ : ℝ) (hρ : 0 < ρ)
    (u g : E) (hg : g ∈ W) (h : ∀ v ∈ W, ρ * ⟪u, v⟫ = ⟪g, v⟫) :
    W.starProjection u = ρ⁻¹ • g ∧ ‖g‖ / ρ ≤ ‖u‖ := by
  have hP : W.starProjection u = ρ⁻¹ • g := by
    apply eq_starProjection_of_mem_of_inner_eq_zero (W.smul_mem _ hg)
    intro w hw
    rw [inner_sub_left, real_inner_smul_left, ← h w hw, inv_mul_cancel_left₀ hρ.ne', sub_self]
  refine ⟨hP, ?_⟩
  have := norm_starProjection_apply_le W u
  rwa [hP, norm_smul, norm_inv, Real.norm_of_nonneg hρ.le, inv_mul_eq_div] at this

end A10

section A9

/-- A9（抽象の部分 1）：部分空間を狭めると、射影の大きさ（双対のノルム）は増えない。 -/
theorem projection_norm_mono (U' U : Submodule ℝ E) [U'.HasOrthogonalProjection]
    [U.HasOrthogonalProjection] (h : U' ≤ U) (q : E) :
    ‖U'.starProjection q‖ ≤ ‖U.starProjection q‖ := by
  have : U'.starProjection (U.starProjection q) = U'.starProjection q := by
    have := congrArg (fun T : E →L[ℝ] E => T q) (starProjection_comp_starProjection_of_le h)
    simpa using this
  rw [← this]
  exact norm_starProjection_apply_le U' _

/-- A9（抽象の部分 2）：相ごとの下界 `c_α` が在れば、密度の重み `1/ρ_α` つきの和の下界は `min c_α`。
`F_α` は相 α だけの量（原文の `k_h²‖P q_α‖² + S⁰_α(q_α)`）、`N_α` は `k_h²‖q_α‖²`。 -/
theorem phasewise_lower_bound {ι : Type*} [Fintype ι] (ρ c F N : ι → ℝ) (m total : ℝ)
    (hρ : ∀ a, 0 < ρ a) (hm : ∀ a, m ≤ c a) (hN : ∀ a, 0 ≤ N a) (hF : ∀ a, c a * N a ≤ F a)
    (htot : ∑ a, (ρ a)⁻¹ * F a ≤ total) :
    m * ∑ a, (ρ a)⁻¹ * N a ≤ total := by
  refine le_trans ?_ htot
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun a _ => ?_
  have hi : 0 ≤ (ρ a)⁻¹ := (inv_pos.mpr (hρ a)).le
  calc m * ((ρ a)⁻¹ * N a) = (ρ a)⁻¹ * (m * N a) := by ring
    _ ≤ (ρ a)⁻¹ * F a :=
      mul_le_mul_of_nonneg_left (le_trans (mul_le_mul_of_nonneg_right (hm a) (hN a)) (hF a)) hi

end A9

section B8

/-- B8 の対：指示関数 `w` が `V` に在れば、射影は `w` の収支を自分で保つ（足す拘束が要らない）。 -/
theorem balance_of_mem (V : Submodule ℝ E) [V.HasOrthogonalProjection] (w f : E) (hw : w ∈ V) :
    ⟪V.starProjection f, w⟫ = ⟪f, w⟫ := by
  rw [inner_starProjection_left_eq_right, starProjection_eq_self_iff.mpr hw]

/-- B8：指示関数の無い空間に、収支の拘束を足すと、エネルギーが増える（`V = span (1,2)`、`w = (1,0)`、
`f = (1,0)`：拘束 `⟪v, w⟫ = ⟪f, w⟫` を満たす `V` の元は `(1,2)` だけで、`‖v‖² = 5 > 1`）。 -/
theorem constrained_energy_increase :
    ∃ (V : Submodule ℝ (EuclideanSpace ℝ (Fin 2))) (w f : EuclideanSpace ℝ (Fin 2)),
      w ∉ V ∧ (∃ v ∈ V, ⟪v, w⟫ = ⟪f, w⟫) ∧ ∀ v ∈ V, ⟪v, w⟫ = ⟪f, w⟫ → ‖f‖ ^ 2 < ‖v‖ ^ 2 := by
  set e : EuclideanSpace ℝ (Fin 2) := !₂[1, 2] with he
  set w : EuclideanSpace ℝ (Fin 2) := !₂[1, 0] with hwdef
  have hw1 : ‖w‖ ^ 2 = 1 := by
    rw [EuclideanSpace.norm_sq_eq]
    simp [hwdef, Fin.sum_univ_two]
  have hew : ⟪e, w⟫ = 1 := by simp [he, hwdef, PiLp.inner_apply, Fin.sum_univ_two]
  refine ⟨ℝ ∙ e, w, w, ?_, ⟨e, mem_span_singleton_self e, ?_⟩, ?_⟩
  · intro h
    obtain ⟨t, ht⟩ := mem_span_singleton.mp h
    have h0 := congrArg (fun v : EuclideanSpace ℝ (Fin 2) => v 0) ht
    have h1 := congrArg (fun v : EuclideanSpace ℝ (Fin 2) => v 1) ht
    simp [he, hwdef] at h0 h1
    rw [h1] at h0
    simp at h0
  · rw [hew, real_inner_self_eq_norm_sq, hw1]
  · intro v hv hc
    obtain ⟨t, rfl⟩ := mem_span_singleton.mp hv
    have ht : t = 1 := by
      rwa [real_inner_smul_left, hew, mul_one, real_inner_self_eq_norm_sq, hw1] at hc
    subst ht
    rw [one_smul, hw1, EuclideanSpace.norm_sq_eq]
    norm_num [he, Fin.sum_univ_two]

end B8

end CrestFormal.Projection

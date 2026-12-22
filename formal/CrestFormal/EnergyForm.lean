import Mathlib.Algebra.Order.Star.Real
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Topology.MetricSpace.ProperSpace

/-! 研究 #685 の (4)〜(9)（B 7970666249、命題の形 E 7970785652）：エネルギーの形・実現できる運動量。 -/

namespace CrestFormal.EnergyForm

open Matrix
open scoped InnerProductSpace

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- 対称な行列の双線形の形は対称。 -/
theorem bil_symm {M : Matrix n n ℝ} (hM : M.IsSymm) (a b : n → ℝ) : a ⬝ᵥ M *ᵥ b = b ⬝ᵥ M *ᵥ a := by
  rw [dotProduct_mulVec, ← mulVec_transpose, hM.eq, dotProduct_comm]

theorem quad_smul (M : Matrix n n ℝ) (t : ℝ) (a : n → ℝ) :
    (t • a) ⬝ᵥ M *ᵥ (t • a) = t ^ 2 * (a ⬝ᵥ M *ᵥ a) := by
  rw [mulVec_smul, smul_dotProduct, dotProduct_smul, smul_eq_mul, smul_eq_mul]; ring

theorem quad_continuous (M : Matrix n n ℝ) : Continuous fun a : n → ℝ => a ⬝ᵥ M *ᵥ a := by
  unfold dotProduct mulVec dotProduct; fun_prop

/-- 単位球の上の最大から、全ての `a` の上界を出す（`M` は `W` の上で正定値）。 -/
theorem bound_on (W : Submodule ℝ (n → ℝ)) (M R : Matrix n n ℝ) (hW : W ≠ ⊥)
    (hpos : ∀ a ∈ W, a ≠ 0 → 0 < a ⬝ᵥ M *ᵥ a) :
    ∃ a₀ ∈ W, a₀ ≠ 0 ∧ ∀ a ∈ W, |a ⬝ᵥ R *ᵥ a| ≤ |a₀ ⬝ᵥ R *ᵥ a₀| / (a₀ ⬝ᵥ M *ᵥ a₀) * (a ⬝ᵥ M *ᵥ a) := by
  set s : Set (n → ℝ) := Metric.sphere 0 1 ∩ (W : Set (n → ℝ)) with hs
  have comp : IsCompact s := (isCompact_sphere _ _).inter_right W.closed_of_finiteDimensional
  have unit : ∀ a ∈ W, a ≠ 0 → ‖a‖⁻¹ • a ∈ s := by
    intro a ha h0
    refine ⟨?_, W.smul_mem _ ha⟩
    rw [mem_sphere_zero_iff_norm]; exact norm_smul_inv_norm h0
  have ne : s.Nonempty := by
    obtain ⟨a, ha, h0⟩ := (Submodule.ne_bot_iff W).mp hW
    exact ⟨_, unit a ha h0⟩
  have nz : ∀ a ∈ s, a ≠ 0 := by
    intro a ha h; rw [h] at ha
    have := ha.1; rw [mem_sphere_zero_iff_norm, norm_zero] at this
    exact zero_ne_one this
  have cont : ContinuousOn (fun a => |a ⬝ᵥ R *ᵥ a| / (a ⬝ᵥ M *ᵥ a)) s :=
    ((quad_continuous R).abs.continuousOn).div (quad_continuous M).continuousOn
      fun a ha => (hpos a ha.2 (nz a ha)).ne'
  obtain ⟨a₀, h₀, mx⟩ := comp.exists_isMaxOn ne cont
  refine ⟨a₀, h₀.2, nz a₀ h₀, fun a ha => ?_⟩
  by_cases h0 : a = 0
  · simp [h0]
  have m := mx (unit a ha h0)
  simp only [Set.mem_setOf_eq] at m
  have t0 : (0 : ℝ) < ‖a‖⁻¹ := inv_pos.mpr (norm_pos_iff.mpr h0)
  rw [quad_smul, quad_smul, abs_mul, abs_of_nonneg (sq_nonneg _),
    mul_div_mul_left _ _ (pow_ne_zero 2 t0.ne')] at m
  exact (div_le_iff₀ (hpos a ha h0)).mp m

/-- (4) `M` 対称正定値・`R` 対称：`|aᵀRa| ≤ ε aᵀMa`。`ε` は達せられ、その `a` は一般固有値の式 `Ra = λMa`、`|λ| = ε` を満たす
（従って `ε` は一般固有値の絶対値の最大）。 -/
theorem generalized_bound [Nonempty n] (M R : Matrix n n ℝ) (hM : M.PosDef) (hR : R.IsSymm) :
    ∃ ε : ℝ, 0 ≤ ε ∧ (∀ a, |a ⬝ᵥ R *ᵥ a| ≤ ε * (a ⬝ᵥ M *ᵥ a)) ∧
      (∃ (a : n → ℝ) (l : ℝ), a ≠ 0 ∧ |l| = ε ∧ R *ᵥ a = l • (M *ᵥ a)) ∧
      ∀ (a : n → ℝ) (l : ℝ), a ≠ 0 → R *ᵥ a = l • (M *ᵥ a) → |l| ≤ ε := by
  have Ms : M.IsSymm := by simpa [Matrix.IsSymm, Matrix.IsHermitian] using hM.1
  have pos : ∀ a : n → ℝ, a ≠ 0 → 0 < a ⬝ᵥ M *ᵥ a := fun a h => by
    simpa using hM.dotProduct_mulVec_pos h
  have top : (⊤ : Submodule ℝ (n → ℝ)) ≠ ⊥ := by
    rw [Ne, Submodule.eq_bot_iff]
    intro h
    obtain ⟨i⟩ := ‹Nonempty n›
    exact one_ne_zero (congrFun (h (fun _ => (1 : ℝ)) trivial) i)
  obtain ⟨a₀, -, h0, b⟩ := bound_on ⊤ M R top fun a _ h => pos a h
  set ε := |a₀ ⬝ᵥ R *ᵥ a₀| / (a₀ ⬝ᵥ M *ᵥ a₀) with hε
  have e0 : 0 ≤ ε := div_nonneg (abs_nonneg _) (pos a₀ h0).le
  have bd : ∀ a, |a ⬝ᵥ R *ᵥ a| ≤ ε * (a ⬝ᵥ M *ᵥ a) := fun a => b a trivial
  have att : |a₀ ⬝ᵥ R *ᵥ a₀| = ε * (a₀ ⬝ᵥ M *ᵥ a₀) := by
    rw [hε, div_mul_cancel₀ _ (pos a₀ h0).ne']
  -- 半正定値の形が 0 になる点では、行列を掛けた値が 0
  have key : ∀ σ : ℝ, |σ| = 1 → a₀ ⬝ᵥ R *ᵥ a₀ = σ * (ε * (a₀ ⬝ᵥ M *ᵥ a₀)) →
      R *ᵥ a₀ = (σ * ε) • (M *ᵥ a₀) := by
    intro σ hσ h
    have σ2 : σ * σ = 1 := by rw [← abs_mul_abs_self, hσ, one_mul]
    have psd : (ε • M - σ • R).PosSemidef := by
      refine PosSemidef.of_dotProduct_mulVec_nonneg ?_ fun x => ?_
      · change (ε • M - σ • R)ᴴ = ε • M - σ • R
        rw [conjTranspose_eq_transpose_of_trivial, transpose_sub, transpose_smul, transpose_smul, Ms.eq, hR.eq]
      · have h1 : σ * (x ⬝ᵥ R *ᵥ x) ≤ |x ⬝ᵥ R *ᵥ x| := by
          refine le_trans (le_abs_self _) (le_of_eq ?_)
          rw [abs_mul, hσ, one_mul]
        have h2 := bd x
        simp only [star_trivial, sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul]
        linarith
    have z : star a₀ ⬝ᵥ (ε • M - σ • R) *ᵥ a₀ = 0 := by
      simp only [star_trivial, sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul]
      rw [h, ← mul_assoc σ, σ2, one_mul, sub_self]
    have := psd.dotProduct_mulVec_zero_iff.mp z
    rw [sub_mulVec, smul_mulVec, smul_mulVec, sub_eq_zero] at this
    calc R *ᵥ a₀ = (σ * σ) • (R *ᵥ a₀) := by rw [σ2, one_smul]
      _ = (σ * ε) • (M *ᵥ a₀) := by rw [mul_smul, ← this, smul_smul]
  refine ⟨ε, e0, bd, ?_, ?_⟩
  · rcases abs_cases (a₀ ⬝ᵥ R *ᵥ a₀) with ⟨h, -⟩ | ⟨h, -⟩
    · exact ⟨a₀, 1 * ε, h0, by rw [one_mul, abs_of_nonneg e0],
        key 1 abs_one (by rw [one_mul, ← att, h])⟩
    · refine ⟨a₀, -1 * ε, h0, by rw [neg_one_mul, abs_neg, abs_of_nonneg e0], key (-1) (by simp) ?_⟩
      rw [← att, h]; ring
  · intro a l ha h
    have := bd a
    rw [h, dotProduct_smul, smul_eq_mul, abs_mul, abs_of_pos (pos a ha)] at this
    exact le_of_mul_le_mul_right this (pos a ha)

/-- 半正定値の形が 0 の点は、行列の核。 -/
theorem psd_zero {M : Matrix n n ℝ} (hM : M.PosSemidef) (a : n → ℝ) : a ⬝ᵥ M *ᵥ a = 0 ↔ M *ᵥ a = 0 := by
  have := hM.dotProduct_mulVec_zero_iff (x := a)
  rwa [star_trivial] at this

/-- (5) `M` 半正定値・`R` 対称：ある `ε` で `|aᵀRa| ≤ ε aᵀMa` ⇔ `ker M ⊆ ker R`。 -/
theorem bounded_iff_ker (M R : Matrix n n ℝ) (hM : M.PosSemidef) (hR : R.IsSymm) :
    (∃ ε : ℝ, ∀ a, |a ⬝ᵥ R *ᵥ a| ≤ ε * (a ⬝ᵥ M *ᵥ a)) ↔ ∀ a, M *ᵥ a = 0 → R *ᵥ a = 0 := by
  have Ms : M.IsSymm := by simpa [Matrix.IsSymm, Matrix.IsHermitian] using hM.1
  have expand : ∀ (S : Matrix n n ℝ), S.IsSymm → ∀ (a b : n → ℝ) (t : ℝ),
      (a + t • b) ⬝ᵥ S *ᵥ (a + t • b) = a ⬝ᵥ S *ᵥ a + 2 * t * (b ⬝ᵥ S *ᵥ a) + t ^ 2 * (b ⬝ᵥ S *ᵥ b) := by
    intro S hS a b t
    have h := bil_symm hS a b
    simp only [mulVec_add, mulVec_smul, add_dotProduct, dotProduct_add, dotProduct_smul, smul_dotProduct,
      smul_eq_mul, h]
    ring
  constructor
  · rintro ⟨ε, h⟩ a ha
    have zM : a ⬝ᵥ M *ᵥ a = 0 := (psd_zero hM a).mpr ha
    have zR : a ⬝ᵥ R *ᵥ a = 0 := by
      have := h a; rw [zM, mul_zero] at this; exact abs_nonpos_iff.mp this
    have orth : ∀ b, b ⬝ᵥ R *ᵥ a = 0 := by
      intro b
      set x := b ⬝ᵥ R *ᵥ a with hx
      set c := |ε * (b ⬝ᵥ M *ᵥ b)| + |b ⬝ᵥ R *ᵥ b| with hc
      have bnd : ∀ t : ℝ, 2 * t * x ≤ t ^ 2 * c := by
        intro t
        have h1 := h (a + t • b)
        have mm : (a + t • b) ⬝ᵥ M *ᵥ (a + t • b) = t ^ 2 * (b ⬝ᵥ M *ᵥ b) := by
          rw [expand M Ms, zM, ha, dotProduct_zero]; ring
        rw [mm, expand R hR, zR, zero_add, ← hx] at h1
        have h2 := le_trans (le_abs_self _) h1
        have h3 := mul_le_mul_of_nonneg_left (le_abs_self (ε * (b ⬝ᵥ M *ᵥ b))) (sq_nonneg t)
        have h4 := mul_le_mul_of_nonneg_left (neg_abs_le (b ⬝ᵥ R *ᵥ b)) (sq_nonneg t)
        rw [hc]; linarith
      have c0 : 0 ≤ c := by positivity
      have c1 : 0 < c + 1 := by linarith
      have := bnd (x / (c + 1))
      have e : (x / (c + 1)) ^ 2 * c - 2 * (x / (c + 1)) * x = -(x ^ 2 * (c + 2)) / (c + 1) ^ 2 := by
        field_simp; ring
      have : 0 ≤ -(x ^ 2 * (c + 2)) / (c + 1) ^ 2 := by rw [← e]; linarith
      have : 0 ≤ -(x ^ 2 * (c + 2)) := by
        have := mul_nonneg this (sq_nonneg (c + 1))
        rwa [div_mul_cancel₀ _ (pow_ne_zero 2 c1.ne')] at this
      have : x ^ 2 ≤ 0 := by nlinarith
      exact pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm this (sq_nonneg x))
    exact dotProduct_self_eq_zero.mp (orth (R *ᵥ a))
  · intro hk
    obtain ⟨W, hW⟩ := Submodule.exists_isCompl (LinearMap.ker M.mulVecLin)
    have split : ∀ a : n → ℝ, ∃ w ∈ W, a ⬝ᵥ R *ᵥ a = w ⬝ᵥ R *ᵥ w ∧ a ⬝ᵥ M *ᵥ a = w ⬝ᵥ M *ᵥ w := by
      intro a
      have : a ∈ LinearMap.ker M.mulVecLin ⊔ W := by rw [hW.sup_eq_top]; trivial
      obtain ⟨v, hv, w, hw, rfl⟩ := Submodule.mem_sup.mp this
      have Mv : M *ᵥ v = 0 := by simpa using hv
      have Rv := hk v Mv
      refine ⟨w, hw, ?_, ?_⟩
      · rw [add_comm, ← one_smul ℝ v, expand R hR, Rv, bil_symm hR v w, Rv]; simp
      · rw [add_comm, ← one_smul ℝ v, expand M Ms, Mv, bil_symm Ms v w, Mv]; simp
    by_cases hb : W = ⊥
    · refine ⟨0, fun a => ?_⟩
      obtain ⟨w, hw, e1, -⟩ := split a
      rw [hb, Submodule.mem_bot] at hw
      rw [e1, hw]; simp
    have pos : ∀ a ∈ W, a ≠ 0 → 0 < a ⬝ᵥ M *ᵥ a := by
      intro a ha h0
      have nn : 0 ≤ a ⬝ᵥ M *ᵥ a := by simpa using hM.dotProduct_mulVec_nonneg a
      refine lt_of_le_of_ne nn fun h => h0 ?_
      have ak : a ∈ LinearMap.ker M.mulVecLin := by simpa using (psd_zero hM a).mp h.symm
      exact Submodule.disjoint_def.mp hW.disjoint a ak ha
    obtain ⟨a₀, -, -, b⟩ := bound_on W M R hb pos
    refine ⟨|a₀ ⬝ᵥ R *ᵥ a₀| / (a₀ ⬝ᵥ M *ᵥ a₀), fun a => ?_⟩
    obtain ⟨w, hw, e1, e2⟩ := split a
    rw [e1, e2]; exact b w hw

/-- (6) `E_{k+1} ≤ (1+ε_k) E_k`・`1+ε_k ≥ 0` ⇒ `E_n ≤ Π (1+ε_k) E_0`（`E` の非負は要らない）。 -/
theorem growth_product (E ε : ℕ → ℝ) (N : ℕ) (h : ∀ k < N, E (k + 1) ≤ (1 + ε k) * E k)
    (hp : ∀ k < N, 0 ≤ 1 + ε k) : E N ≤ (∏ k ∈ Finset.range N, (1 + ε k)) * E 0 := by
  induction N with
  | zero => simp
  | succ N ih =>
    have h1 := ih (fun k hk => h k (by omega)) (fun k hk => hp k (by omega))
    refine le_trans (h N (by omega)) ?_
    refine le_trans (mul_le_mul_of_nonneg_left h1 (hp N (by omega))) (le_of_eq ?_)
    rw [Finset.prod_range_succ]; ring

section Realize

variable {C V : Type*} [NormedAddCommGroup C] [InnerProductSpace ℝ C] [FiniteDimensional ℝ C]
  [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]

/-- (7) 前半：`P` が実現できる ⇔ `P ⊥ ker B†`。`C` の内積は `ZᵀMZ`（正定値）、`B = QZ`。 -/
theorem realizable_iff (B : C →ₗ[ℝ] V) (P : V) :
    (∃ c, B c = P) ↔ ∀ y, LinearMap.adjoint B y = 0 → ⟪y, P⟫_ℝ = 0 := by
  have h : (LinearMap.range B)ᗮ = LinearMap.ker (LinearMap.adjoint B) := LinearMap.orthogonal_range B
  have : P ∈ LinearMap.range B ↔ P ∈ (LinearMap.ker (LinearMap.adjoint B))ᗮ := by
    rw [← h, Submodule.orthogonal_orthogonal]
  rw [← LinearMap.mem_range, this, Submodule.mem_orthogonal]
  simp only [LinearMap.mem_ker]

/-- (7) 後半：実現できる `P` には `B(B†y) = P` の `y` が在り、`c* = B†y` が `‖c‖` の最小で、`‖c*‖² = ⟨y, P⟩`
（エネルギーの最小は `½⟨y, P⟩`、`y` は `(B B†) y = P` の解）。 -/
theorem minimal_energy (B : C →ₗ[ℝ] V) (P : V) (hP : ∃ c, B c = P) :
    ∃ y, B (LinearMap.adjoint B y) = P ∧ ‖LinearMap.adjoint B y‖ ^ 2 = ⟪y, P⟫_ℝ ∧
      ∀ c, B c = P → ‖LinearMap.adjoint B y‖ ≤ ‖c‖ := by
  have ker_eq : LinearMap.ker (LinearMap.adjoint (B ∘ₗ LinearMap.adjoint B)) = LinearMap.ker (LinearMap.adjoint B) := by
    rw [LinearMap.adjoint_comp, LinearMap.adjoint_adjoint, LinearMap.ker_self_comp_adjoint]
  obtain ⟨y, hy⟩ : ∃ y, (B ∘ₗ LinearMap.adjoint B) y = P := by
    rw [realizable_iff]
    intro z hz
    have : z ∈ LinearMap.ker (LinearMap.adjoint B) := by rw [← ker_eq]; exact hz
    exact (realizable_iff B P).mp hP z this
  have hy' : B (LinearMap.adjoint B y) = P := hy
  have norm2 : ‖LinearMap.adjoint B y‖ ^ 2 = ⟪y, P⟫_ℝ := by
    rw [← real_inner_self_eq_norm_sq, LinearMap.adjoint_inner_left, hy']
  refine ⟨y, hy', norm2, fun c hc => ?_⟩
  set s := LinearMap.adjoint B y with hs
  have orth : ⟪s, c - s⟫_ℝ = 0 := by
    rw [hs, LinearMap.adjoint_inner_left, map_sub, ← hs, hc, hy', sub_self, inner_zero_right]
  have pyth : ‖c‖ ^ 2 = ‖s‖ ^ 2 + ‖c - s‖ ^ 2 := by
    conv_lhs => rw [show c = s + (c - s) by abel]
    rw [norm_add_sq_real, orth]; ring
  exact (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (by nlinarith [sq_nonneg ‖c - s‖])

/-- (9) 実現できる運動量の次元 ≤ 係数の空間の次元。 -/
theorem realizable_dim (B : C →ₗ[ℝ] V) : Module.finrank ℝ (LinearMap.range B) ≤ Module.finrank ℝ C :=
  LinearMap.finrank_range_le B

end Realize

/-- (8) 重み `a_i = w_i ρ_i ≥ 0` の有限の求積：`½|P|²/m ≤ ½ Σ a_i |u_i|²`。 -/
theorem momentum_energy {ι V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] (s : Finset ι) (a : ι → ℝ)
    (u : ι → V) (ha : ∀ i ∈ s, 0 ≤ a i) (hm : 0 < ∑ i ∈ s, a i) :
    (1 / 2) * ‖∑ i ∈ s, a i • u i‖ ^ 2 / (∑ i ∈ s, a i) ≤ (1 / 2) * ∑ i ∈ s, a i * ‖u i‖ ^ 2 := by
  have h1 : ‖∑ i ∈ s, a i • u i‖ ≤ ∑ i ∈ s, a i * ‖u i‖ := by
    refine le_trans (norm_sum_le _ _) (le_of_eq (Finset.sum_congr rfl fun i hi => ?_))
    rw [norm_smul, Real.norm_of_nonneg (ha i hi)]
  have h2 : (∑ i ∈ s, a i * ‖u i‖) ^ 2 ≤ (∑ i ∈ s, a i) * ∑ i ∈ s, a i * ‖u i‖ ^ 2 := by
    refine Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul s ha (fun i hi => ?_) fun i _ => by ring
    exact mul_nonneg (ha i hi) (sq_nonneg _)
  have h3 := le_trans (pow_le_pow_left₀ (norm_nonneg _) h1 2) h2
  rw [div_le_iff₀ hm]; nlinarith

end CrestFormal.EnergyForm

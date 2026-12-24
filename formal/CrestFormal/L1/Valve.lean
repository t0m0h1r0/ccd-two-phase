import Mathlib.Analysis.InnerProductSpace.Spectrum
import CrestFormal.StepExist

/-! 研究 #684（対象 6。原文 D3 8023592305 の 2 節）：終わりの射影の弁の代数。
`Z` は終わりの空間（有限次元）、`A` は `a⁺` の作用素（対称・半正定値）、`y0` は弁を閉じた時の終わりの速度 `P⁺(z+c)`。
`y ϑ` は `y ϑ + ϑ·A(y ϑ) = y0` の解。「要る量が `½‖(y⁺)′‖²` より小さい」（原文の 1 節）は仮定に置く。
弁は紙の候補で、採用ではない。 -/

namespace CrestFormal.L1.Valve

open scoped InnerProductSpace

variable {Z : Type*} [NormedAddCommGroup Z] [InnerProductSpace ℝ Z] [FiniteDimensional ℝ Z]

/-- 弁の式の解は、どの `ϑ ≥ 0` でも在ってただ 1 つ。 -/
theorem exists_unique (A : Z →ₗ[ℝ] Z) (hp : ∀ x, 0 ≤ ⟪A x, x⟫_ℝ) (y0 : Z) (t : ℝ) (ht : 0 ≤ t) :
    ∃! y, y + t • A y = y0 :=
  StepExist.monotone_solve (fun y => t • A y) ((LinearMap.continuous_of_finiteDimensional A).const_smul t)
    (fun x y => by
      rw [← smul_sub, ← map_sub, real_inner_smul_left]
      exact mul_nonneg ht (hp _)) y0

omit [FiniteDimensional ℝ Z] in
/-- 運動量と一様な流れ：`Ae = 0` の e との対は、弁で替わらない。 -/
theorem momentum (A : Z →ₗ[ℝ] Z) (hs : ∀ x y, ⟪A x, y⟫_ℝ = ⟪x, A y⟫_ℝ) (y0 y e : Z) (t : ℝ)
    (hy : y + t • A y = y0) (he : A e = 0) : ⟪y, e⟫_ℝ = ⟪y0, e⟫_ℝ := by
  rw [← hy, inner_add_left, real_inner_smul_left, hs, he, inner_zero_right, mul_zero, add_zero]

/-- 単調：`s ≤ t` なら `‖y t‖² + ‖y s − y t‖² ≤ ‖y s‖²`。A の対称は使わない。 -/
theorem antitone (A : Z →ₗ[ℝ] Z) (hp : ∀ x, 0 ≤ ⟪A x, x⟫_ℝ)
    (y0 x y : Z) (s t : ℝ) (h0 : 0 ≤ s) (hst : s ≤ t) (hx : x + s • A x = y0) (hy : y + t • A y = y0) :
    ‖y‖ ^ 2 + ‖x - y‖ ^ 2 ≤ ‖x‖ ^ 2 := by
  -- `y = w + sAw` と置くと `x − y = (t − s)Aw`
  obtain ⟨w, hw, -⟩ := exists_unique A hp y s h0
  have hx' : x = y + (t - s) • A w := by
    refine (exists_unique A hp y0 s h0).unique hx ?_
    have e : A y = A w + s • A (A w) := by rw [← hw, map_add, map_smul]
    change y + (t - s) • A w + s • A (y + (t - s) • A w) = y0
    rw [← hy, map_add, map_smul, e]
    module
  have k : 0 ≤ ⟪y, (t - s) • A w⟫_ℝ := by
    rw [real_inner_smul_right]
    refine mul_nonneg (by linarith) ?_
    rw [← hw, inner_add_left, real_inner_smul_left, real_inner_comm, real_inner_self_eq_norm_sq]
    have := hp w
    positivity
  have d : x - y = (t - s) • A w := by rw [hx']; abel
  rw [d]
  conv_rhs => rw [hx']
  rw [norm_add_sq_real]
  linarith

omit [FiniteDimensional ℝ Z] in
/-- `ϑ` の値について連続：`‖y s − y t‖ ≤ |t − s|·‖A(y t)‖`。 -/
theorem lipschitz (A : Z →ₗ[ℝ] Z) (hp : ∀ x, 0 ≤ ⟪A x, x⟫_ℝ) (y0 x y : Z) (s t : ℝ) (h0 : 0 ≤ s)
    (hx : x + s • A x = y0) (hy : y + t • A y = y0) : ‖x - y‖ ≤ |t - s| * ‖A y‖ := by
  have e : (x - y) + s • A (x - y) = (t - s) • A y := by
    have h : x + s • A x = y + t • A y := hx.trans hy.symm
    rw [map_sub, smul_sub, sub_smul]
    calc x - y + (s • A x - s • A y) = (x + s • A x) - y - s • A y := by abel
      _ = t • A y - s • A y := by rw [h]; abel
  have h1 : ‖x - y‖ ^ 2 ≤ ‖x - y‖ * (|t - s| * ‖A y‖) := by
    have h2 : ⟪(t - s) • A y, x - y⟫_ℝ = ‖x - y‖ ^ 2 + s * ⟪A (x - y), x - y⟫_ℝ := by
      rw [← e, inner_add_left, real_inner_self_eq_norm_sq, real_inner_smul_left]
    have h3 := real_inner_le_norm ((t - s) • A y) (x - y)
    rw [norm_smul, Real.norm_eq_abs] at h3
    have := mul_nonneg h0 (hp (x - y))
    linarith
  rcases eq_or_lt_of_le (norm_nonneg (x - y)) with h | h
  · rw [← h]; positivity
  · exact le_of_mul_le_mul_left (by rw [← sq]; exact h1) h

/-- `y0 = p + Aq`・`Ap = 0` の時、`‖y t‖² ≤ ‖p‖² + C/t`（`C = ⟨Aq,q⟩ + ‖Aq‖‖q‖`）。p は `y0` の、`ker A`（定数の場）の成分。 -/
theorem decay (A : Z →ₗ[ℝ] Z) (hs : ∀ x y, ⟪A x, y⟫_ℝ = ⟪x, A y⟫_ℝ) (hp : ∀ x, 0 ≤ ⟪A x, x⟫_ℝ)
    (p q y : Z) (t : ℝ) (ht : 0 < t) (hq : A p = 0) (hy : y + t • A y = p + A q) :
    ‖y‖ ^ 2 ≤ ‖p‖ ^ 2 + (⟪A q, q⟫_ℝ + ‖A q‖ * ‖q‖) / t := by
  set z := y - p with hz
  have ez : z + t • A z = A q := by
    rw [hz, map_sub, hq, sub_zero]
    calc y - p + t • A y = (y + t • A y) - p := by abel
      _ = A q := by rw [hy]; abel
  have zn : ‖z‖ ≤ ‖A q‖ := by
    have h := antitone A hp (A q) (A q) z 0 t le_rfl ht.le (by rw [zero_smul, add_zero]) ez
    exact (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (by nlinarith [sq_nonneg ‖A q - z‖])
  have pz : ⟪p, z⟫_ℝ = 0 := by
    rw [real_inner_comm, momentum A hs (A q) z p t ez hq, hs, hq, inner_zero_right]
  have ny : ‖y‖ ^ 2 = ‖p‖ ^ 2 + ‖z‖ ^ 2 := by
    have : y = p + z := by rw [hz]; abel
    rw [this, norm_add_sq_real, pz]; ring
  have h1 : ‖z‖ ^ 2 + t * ⟪A z, z⟫_ℝ = ⟪A z, q⟫_ℝ := by
    have := congrArg (fun v => ⟪v, z⟫_ℝ) ez
    simp only [inner_add_left, real_inner_smul_left, real_inner_self_eq_norm_sq] at this
    rw [this, hs, real_inner_comm]
  have h2 : ⟪z, q⟫_ℝ + t * ⟪A z, q⟫_ℝ = ⟪A q, q⟫_ℝ := by
    have := congrArg (fun v => ⟪v, q⟫_ℝ) ez
    simpa only [inner_add_left, real_inner_smul_left] using this
  have h3 : -(‖A q‖ * ‖q‖) ≤ ⟪z, q⟫_ℝ := by
    have h := (abs_le.mp (abs_real_inner_le_norm z q)).1
    have := mul_le_mul_of_nonneg_right zn (norm_nonneg q)
    linarith
  have h4 := mul_nonneg ht.le (hp z)
  rw [ny]
  have : ‖z‖ ^ 2 ≤ (⟪A q, q⟫_ℝ + ‖A q‖ * ‖q‖) / t := by
    rw [le_div_iff₀ ht]
    nlinarith
  linarith

/-- **弁は 1 つに決まる**：`A` の像と核で `y0 = p + Aq`（`Ap = 0`）と分け、目標 `T` が `T > ‖p‖²` なら、
`‖y ϑ‖² ≤ T` となる `ϑ ≥ 0` の中に一番小さい物が在る。始めから `‖y0‖² ≤ T` なら `ϑ = 0`。 -/
theorem exists_least (A : Z →ₗ[ℝ] Z) (hs : ∀ x y, ⟪A x, y⟫_ℝ = ⟪x, A y⟫_ℝ) (hp : ∀ x, 0 ≤ ⟪A x, x⟫_ℝ)
    (p q : Z) (hq : A p = 0) (T : ℝ) (hT : ‖p‖ ^ 2 < T) :
    ∃ θ, IsLeast {t : ℝ | 0 ≤ t ∧ ∀ y, y + t • A y = p + A q → ‖y‖ ^ 2 ≤ T} θ ∧
      (‖p + A q‖ ^ 2 ≤ T → θ = 0) := by
  set S := {t : ℝ | 0 ≤ t ∧ ∀ y, y + t • A y = p + A q → ‖y‖ ^ 2 ≤ T} with hS
  have ne : S.Nonempty := by
    set K := ⟪A q, q⟫_ℝ + ‖A q‖ * ‖q‖ with hK
    have K0 : 0 ≤ K := add_nonneg (hp q) (by positivity)
    have d0 : 0 < T - ‖p‖ ^ 2 := by linarith
    have t0 : 0 < K / (T - ‖p‖ ^ 2) + 1 := by positivity
    refine ⟨K / (T - ‖p‖ ^ 2) + 1, t0.le, fun y hy => ?_⟩
    have h := decay A hs hp p q y _ t0 hq hy
    have : K / (K / (T - ‖p‖ ^ 2) + 1) ≤ T - ‖p‖ ^ 2 := by
      rw [div_le_iff₀ t0]
      have : (T - ‖p‖ ^ 2) * (K / (T - ‖p‖ ^ 2) + 1) = K + (T - ‖p‖ ^ 2) := by field_simp
      linarith
    linarith
  have bd : BddBelow S := ⟨0, fun t ht => ht.1⟩
  have hθ0 : 0 ≤ sInf S := le_csInf ne fun t ht => ht.1
  have mem : sInf S ∈ S := by
    refine ⟨hθ0, fun y hy => ?_⟩
    -- S の点 t ↓ sInf S で `‖y‖ ≤ ‖y t‖ + (t − θ)‖Ay‖`
    by_contra hne
    push Not at hne
    have T0 : 0 ≤ T := le_trans (sq_nonneg _) hT.le
    have g0 : 0 < ‖y‖ - Real.sqrt T := by
      have := Real.lt_sqrt_of_sq_lt (x := Real.sqrt T) (y := ‖y‖ ^ 2) (by rwa [Real.sq_sqrt T0])
      rw [Real.sqrt_sq (norm_nonneg y)] at this
      linarith
    have δ0 : 0 < (‖y‖ - Real.sqrt T) / (‖A y‖ + 1) := by positivity
    obtain ⟨t, ht, hlt⟩ := Real.lt_sInf_add_pos ne δ0
    obtain ⟨x, hx, -⟩ := exists_unique A hp (p + A q) t ht.1
    have h1 := lipschitz A hp (p + A q) x y t (sInf S) ht.1 hx hy
    have h2 : ‖x‖ ≤ Real.sqrt T := Real.le_sqrt_of_sq_le (ht.2 x hx)
    have h3 : sInf S ≤ t := csInf_le bd ht
    rw [abs_of_nonpos (by linarith)] at h1
    have h4 : (t - sInf S) * (‖A y‖ + 1) < ‖y‖ - Real.sqrt T := by
      rw [← lt_div_iff₀ (by positivity)]; linarith
    have h5 : ‖y‖ ≤ ‖x‖ + ‖x - y‖ := by
      have := norm_sub_le x (x - y)
      rwa [sub_sub_cancel] at this
    nlinarith [norm_nonneg (A y)]
  refine ⟨sInf S, ⟨mem, fun t ht => csInf_le bd ht⟩, fun h => ?_⟩
  refine le_antisymm (csInf_le bd ⟨le_rfl, fun y hy => ?_⟩) hθ0
  rw [zero_smul, add_zero] at hy
  rwa [hy]

/-- `y0 = p + Aq`・`Ap = 0` の分けは、いつも在る（A が対称だから）。p は `ker A` への直交射影。 -/
theorem exists_split (A : Z →ₗ[ℝ] Z) (hs : ∀ x y, ⟪A x, y⟫_ℝ = ⟪x, A y⟫_ℝ) (y0 : Z) :
    ∃ p q, A p = 0 ∧ y0 = p + A q := by
  have h : y0 - (LinearMap.range A).starProjection y0 ∈ (LinearMap.range A)ᗮ :=
    Submodule.sub_starProjection_mem_orthogonal _
  obtain ⟨q, hq⟩ : (LinearMap.range A).starProjection y0 ∈ LinearMap.range A := Submodule.starProjection_apply_mem _ _
  refine ⟨y0 - (LinearMap.range A).starProjection y0, q, ext_inner_right ℝ fun v => ?_, by rw [hq]; abel⟩
  rw [hs, inner_zero_left]
  exact Submodule.inner_left_of_mem_orthogonal (LinearMap.mem_range_self A v) h

end CrestFormal.L1.Valve

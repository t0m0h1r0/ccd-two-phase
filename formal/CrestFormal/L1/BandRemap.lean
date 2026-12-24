import CrestFormal.L1.Contraction

/-! 研究 #684（表 8024447999 の 2・3。原文 D7 8023370746 の 2 節・8023489142・8023568930・8023720984、
D1 8023583024 の ③、C 8023608867、D6 8023803426）：固定幅の再写像の作り `Q = BCᵀ + D(Aᵀ − GCᵀ)` の代数。
帯の幅そのものと、CREST の空間が仮定を満たすかは含まない。 -/

namespace CrestFormal.L1.BandRemap

open scoped InnerProductSpace
open LinearMap (adjoint)

variable {U V W : Type*} [NormedAddCommGroup U] [InnerProductSpace ℝ U] [FiniteDimensional ℝ U]
  [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [NormedAddCommGroup W] [InnerProductSpace ℝ W] [FiniteDimensional ℝ W]

/-- `G = AᵀA`。 -/
noncomputable def gram (A : U →ₗ[ℝ] V) : U →ₗ[ℝ] U := adjoint A ∘ₗ A

/-- `N = AᵀA − BᵀB`。 -/
noncomputable def gap (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) : U →ₗ[ℝ] U := gram A - gram B

/-- `Q = B Cᵀ + D (Aᵀ − G Cᵀ)`。 -/
noncomputable def band (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (C : U →ₗ[ℝ] V) (D : U →ₗ[ℝ] W) : V →ₗ[ℝ] W :=
  B ∘ₗ adjoint C + D ∘ₗ (adjoint A - gram A ∘ₗ adjoint C)

/-! ## 2 次形式の道具 -/

theorem gram_inner (A : U →ₗ[ℝ] V) (x y : U) : ⟪gram A x, y⟫_ℝ = ⟪A x, A y⟫_ℝ := by
  rw [gram, LinearMap.comp_apply, LinearMap.adjoint_inner_left]

theorem gap_inner (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (x y : U) :
    ⟪gap A B x, y⟫_ℝ = ⟪A x, A y⟫_ℝ - ⟪B x, B y⟫_ℝ := by
  rw [gap, LinearMap.sub_apply, inner_sub_left, gram_inner, gram_inner]

theorem gap_symm (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (x y : U) : ⟪gap A B x, y⟫_ℝ = ⟪gap A B y, x⟫_ℝ := by
  rw [gap_inner, gap_inner, real_inner_comm (A y), real_inner_comm (B y)]

omit [FiniteDimensional ℝ U] [FiniteDimensional ℝ V] in
/-- 対称な T の 2 次形式が、T と G の間で `|⟨Tx,x⟩| ≤ η⟨Gx,x⟩` なら、対も同じ大きさ。 -/
theorem polar (T : U →ₗ[ℝ] U) (hT : ∀ x y, ⟪T x, y⟫_ℝ = ⟪T y, x⟫_ℝ) (A : U →ₗ[ℝ] V) (η : ℝ)
    (h : ∀ x, |⟪T x, x⟫_ℝ| ≤ η * ‖A x‖ ^ 2) (r s : U) :
    ⟪T r, s⟫_ℝ ^ 2 ≤ (η * ‖A r‖ ^ 2) * (η * ‖A s‖ ^ 2) := by
  have key : ∀ t : ℝ, 0 ≤ (η * ‖A s‖ ^ 2) * (t * t) + (-2 * ⟪T r, s⟫_ℝ) * t + η * ‖A r‖ ^ 2 := by
    intro t
    have h1 := (abs_le.mp (h (r + t • s))).2
    have h2 := (abs_le.mp (h (r - t • s))).1
    simp only [map_add, map_sub, map_smul, inner_add_left, inner_add_right, inner_sub_left, inner_sub_right,
      real_inner_smul_left, real_inner_smul_right, hT s r, norm_add_sq_real, norm_sub_sq_real, norm_smul,
      mul_pow, Real.norm_eq_abs, sq_abs] at h1 h2
    nlinarith
  have := discrim_le_zero key
  rw [discrim] at this
  nlinarith

/-- `a² ≤ b(ca)`・`a, b, c ≥ 0` なら `a ≤ cb`。 -/
theorem cancel {a b c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (h : a ^ 2 ≤ b * (c * a)) : a ≤ c * b := by
  rcases eq_or_lt_of_le ha with rfl | h0
  · positivity
  · exact le_of_mul_le_mul_right (by nlinarith) h0

/-- 随伴の大きさ：`‖Tᵀw‖² ≤ K‖w‖²` なら `‖Tx‖² ≤ K‖x‖²`。 -/
theorem of_adjoint_bound (T : V →ₗ[ℝ] W) (K : ℝ) (hK : 0 ≤ K) (h : ∀ w, ‖adjoint T w‖ ^ 2 ≤ K * ‖w‖ ^ 2) (x : V) :
    ‖T x‖ ^ 2 ≤ K * ‖x‖ ^ 2 := by
  have e : ‖T x‖ ^ 2 = ⟪adjoint T (T x), x⟫_ℝ := by
    rw [LinearMap.adjoint_inner_left, real_inner_self_eq_norm_sq]
  refine cancel (sq_nonneg _) (sq_nonneg _) hK ?_
  have cs := abs_real_inner_le_norm (adjoint T (T x)) x
  have := pow_le_pow_left₀ (abs_nonneg _) cs 2
  rw [sq_abs, ← e, mul_pow] at this
  nlinarith [h (T x), sq_nonneg ‖x‖]

/-! ## 作りの代数 -/

section Algebra

variable (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (C : U →ₗ[ℝ] V) (D : U →ₗ[ℝ] W)

omit [FiniteDimensional ℝ W] in
/-- `CᵀA = I` なら `QA = B`。 -/
theorem band_comp (hC : ∀ u, adjoint C (A u) = u) : band A B C D ∘ₗ A = B := by
  refine LinearMap.ext fun u => ?_
  simp only [band, gram, LinearMap.comp_apply, LinearMap.add_apply, LinearMap.sub_apply, hC, sub_self, map_zero,
    add_zero]

theorem band_adjoint (w : W) :
    adjoint (band A B C D) w = C (adjoint B w) + (A (adjoint D w) - C (gram A (adjoint D w))) := by
  refine ext_inner_right ℝ fun v => ?_
  rw [LinearMap.adjoint_inner_left]
  simp only [band, LinearMap.add_apply, LinearMap.sub_apply, LinearMap.comp_apply, map_sub, inner_add_left,
    inner_add_right, inner_sub_left, inner_sub_right]
  have k : ⟪C (gram A (adjoint D w)), v⟫_ℝ = ⟪w, D (gram A (adjoint C v))⟫_ℝ := by
    rw [← LinearMap.adjoint_inner_right C, gram_inner, real_inner_comm, ← gram_inner, real_inner_comm,
      LinearMap.adjoint_inner_left D]
  rw [k, ← LinearMap.adjoint_inner_right C, LinearMap.adjoint_inner_left B, ← LinearMap.adjoint_inner_right A,
    LinearMap.adjoint_inner_left D]

/-- `DᵀB = I` なら `BᵀQ = Aᵀ − NCᵀ`。随伴で `Qᵀ B r = A r − C N r`。 -/
theorem band_adjoint_apply (hD : ∀ u, adjoint D (B u) = u) (r : U) :
    adjoint (band A B C D) (B r) = A r - C (gap A B r) := by
  rw [band_adjoint, hD, gap, LinearMap.sub_apply, map_sub, gram, gram, LinearMap.comp_apply, LinearMap.comp_apply]
  abel

/-- 運動量：`Ne = 0` の場 e で `QᵀBe = Ae`。 -/
theorem band_momentum (hD : ∀ u, adjoint D (B u) = u) (e : U) (he : gap A B e = 0) :
    adjoint (band A B C D) (B e) = A e := by
  rw [band_adjoint_apply A B C D hD, he, map_zero, sub_zero]

/-- 左逆 `CᵀA = I` が在れば、`G = AᵀA` の逆 `Gi` は在る。 -/
theorem exists_gram_inv (hC : ∀ u, adjoint C (A u) = u) : ∃ Gi : U →ₗ[ℝ] U, ∀ u, gram A (Gi u) = u := by
  have inj : Function.Injective (gram A) := by
    rw [injective_iff_map_eq_zero]
    intro u hu
    have : ⟪A u, A u⟫_ℝ = 0 := by rw [← gram_inner, hu, inner_zero_left]
    rw [← hC u, inner_self_eq_zero.mp this, map_zero]
  exact ⟨(LinearEquiv.ofInjectiveEndo _ inj).symm.toLinearMap, fun u =>
    (LinearEquiv.ofInjectiveEndo _ inj).apply_symm_apply u⟩

/-- `F = C − A G⁻¹`。 -/
noncomputable def off (Gi : U →ₗ[ℝ] U) : U →ₗ[ℝ] V := C - A ∘ₗ Gi

/-- `x = Br + t`（`Bᵀt = 0`）に分けると、`‖Qᵀx‖² = ⟨Hr, G⁻¹Hr⟩ + ‖F(Nr + GDᵀt)‖²`、`‖x‖² = ‖Br‖² + ‖t‖²`。 -/
theorem split (hC : ∀ u, adjoint C (A u) = u) (hD : ∀ u, adjoint D (B u) = u) (Gi : U →ₗ[ℝ] U)
    (hGi : ∀ u, gram A (Gi u) = u) (x : W) :
    ∃ (r : U) (t : W), adjoint B t = 0 ∧ ‖x‖ ^ 2 = ‖B r‖ ^ 2 + ‖t‖ ^ 2 ∧
      ‖adjoint (band A B C D) x‖ ^ 2 = ⟪gram B r, Gi (gram B r)⟫_ℝ
        + ‖off A C Gi (gap A B r) + off A C Gi (gram A (adjoint D t))‖ ^ 2 := by
  have hGi' : ∀ u, Gi (gram A u) = u := by
    intro u
    have h0 : gram A (Gi (gram A u) - u) = 0 := by rw [map_sub, hGi, sub_self]
    have : ⟪A (Gi (gram A u) - u), A (Gi (gram A u) - u)⟫_ℝ = 0 := by rw [← gram_inner, h0, inner_zero_left]
    have h1 := hC (Gi (gram A u) - u)
    rw [inner_self_eq_zero.mp this, map_zero] at h1
    exact (sub_eq_zero.mp h1.symm)
  obtain ⟨r, hr⟩ : (LinearMap.range B).starProjection x ∈ LinearMap.range B :=
    (LinearMap.range B).starProjection_apply_mem x
  have tp : x - B r ∈ (LinearMap.range B)ᗮ := by
    rw [hr]; exact Submodule.sub_starProjection_mem_orthogonal _
  have ht : adjoint B (x - B r) = 0 := by
    refine ext_inner_right ℝ fun u => ?_
    rw [LinearMap.adjoint_inner_left, inner_zero_left]
    exact Submodule.inner_left_of_mem_orthogonal (LinearMap.mem_range_self B u) tp
  refine ⟨r, x - B r, ht, ?_, ?_⟩
  · have e : x = B r + (x - B r) := by abel
    conv_lhs => rw [e]
    rw [norm_add_sq_real, Submodule.inner_right_of_mem_orthogonal (LinearMap.mem_range_self B r) tp]
    ring
  · set t := x - B r with hx
    have q1 : adjoint (band A B C D) x = A (Gi (gram B r))
        - (off A C Gi (gap A B r) + off A C Gi (gram A (adjoint D t))) := by
      have e : x = B r + t := by rw [hx]; abel
      rw [e, map_add, band_adjoint_apply A B C D hD, band_adjoint, ht]
      simp only [off, gap, LinearMap.sub_apply, LinearMap.comp_apply, map_sub, map_zero, hGi']
      abel
    have o : ∀ a b, ⟪A a, off A C Gi b⟫_ℝ = 0 := by
      intro a b
      have h1 : ⟪A a, A (Gi b)⟫_ℝ = ⟪a, b⟫_ℝ := by
        rw [real_inner_comm, ← gram_inner, hGi, real_inner_comm]
      rw [off, LinearMap.sub_apply, inner_sub_right, ← LinearMap.adjoint_inner_left C, hC, LinearMap.comp_apply,
        h1, sub_self]
    rw [q1, norm_sub_sq_real, inner_add_right, o, o, ← real_inner_self_eq_norm_sq (A _), ← gram_inner, hGi]
    ring

end Algebra

/-- **定理 L**：`N ≽ 0`、(i) `2f²n + ν ≤ 1`、(ii) `t ⊥ Im B` で `2‖FGDᵀt‖² ≤ ‖t‖²` なら、作った `Q` は縮小。
`f ≥ ‖F‖`・`n ≥ ‖N‖`、ν は `N ≼ νG` の数（`N ≽ 0` の下で `‖G^{-1/2}NG^{-1/2}‖ ≤ ν` と同じ）。 -/
theorem theorem_L (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (C : U →ₗ[ℝ] V) (D : U →ₗ[ℝ] W) (Gi : U →ₗ[ℝ] U)
    (hC : ∀ u, adjoint C (A u) = u) (hD : ∀ u, adjoint D (B u) = u) (hGi : ∀ u, gram A (Gi u) = u)
    (hN : ∀ c, ‖B c‖ ≤ ‖A c‖) (f n ν : ℝ) (hn : 0 ≤ n) (hν : 0 ≤ ν)
    (hF : ∀ u, ‖off A C Gi u‖ ≤ f * ‖u‖) (hNn : ∀ u, ‖gap A B u‖ ≤ n * ‖u‖)
    (hNν : ∀ u, ⟪gap A B u, u⟫_ℝ ≤ ν * ⟪gram A u, u⟫_ℝ) (hi : 2 * f ^ 2 * n + ν ≤ 1)
    (hii : ∀ t, adjoint B t = 0 → 2 * ‖off A C Gi (gram A (adjoint D t))‖ ^ 2 ≤ ‖t‖ ^ 2) :
    band A B C D ∘ₗ A = B ∧ (∀ r, adjoint (band A B C D) (B r) = A r - C (gap A B r)) ∧
      ∀ x, ‖band A B C D x‖ ≤ ‖x‖ := by
  refine ⟨band_comp A B C D hC, band_adjoint_apply A B C D hD, ?_⟩
  have npos : ∀ u, 0 ≤ ⟪gap A B u, u⟫_ℝ := by
    intro u
    rw [gap_inner, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
    have := pow_le_pow_left₀ (norm_nonneg _) (hN u) 2
    linarith
  -- N の半正定値の Cauchy–Schwarz
  have cs : ∀ r s, ⟪gap A B r, s⟫_ℝ ^ 2 ≤ ⟪gap A B r, r⟫_ℝ * ⟪gap A B s, s⟫_ℝ := by
    intro r s
    have key : ∀ t : ℝ, 0 ≤ ⟪gap A B s, s⟫_ℝ * (t * t) + (2 * ⟪gap A B r, s⟫_ℝ) * t + ⟪gap A B r, r⟫_ℝ := by
      intro t
      have h := npos (r + t • s)
      simp only [map_add, map_smul, inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right,
        gap_symm A B s r] at h
      nlinarith
    have := discrim_le_zero key
    rw [discrim] at this
    nlinarith
  suffices h : ∀ x, ‖adjoint (band A B C D) x‖ ≤ ‖x‖ by
    intro x
    have := Remap.adjoint_contraction _ h x
    rwa [LinearMap.adjoint_adjoint] at this
  intro x
  refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
  obtain ⟨r, t, ht, hx, hq⟩ := split A B C D hC hD Gi hGi x
  set b := ⟪gap A B r, r⟫_ℝ with hb
  set s := Gi (gap A B r) with hs
  have Gs : gram A s = gap A B r := hGi _
  -- ⟨Nr, G⁻¹Nr⟩ ≤ ν⟨Nr, r⟩
  have b1 : ⟪gap A B r, s⟫_ℝ ≤ ν * b := by
    have q0 : ⟪gap A B r, s⟫_ℝ = ⟪gram A s, s⟫_ℝ := by rw [Gs]
    refine cancel ?_ (npos r) hν (le_trans (cs r s) (mul_le_mul_of_nonneg_left ?_ (npos r)))
    · rw [q0, gram_inner]; exact real_inner_self_nonneg
    · rw [q0]; exact hNν s
  -- ‖Nr‖² ≤ n⟨Nr, r⟩
  have b2 : ‖gap A B r‖ ^ 2 ≤ n * b := by
    refine cancel (sq_nonneg _) (npos r) hn ?_
    have h1 := cs r (gap A B r)
    rw [real_inner_self_eq_norm_sq] at h1
    refine le_trans h1 (mul_le_mul_of_nonneg_left ?_ (npos r))
    calc ⟪gap A B (gap A B r), gap A B r⟫_ℝ ≤ ‖gap A B (gap A B r)‖ * ‖gap A B r‖ := real_inner_le_norm _ _
      _ ≤ n * ‖gap A B r‖ * ‖gap A B r‖ := mul_le_mul_of_nonneg_right (hNn _) (norm_nonneg _)
      _ = n * ‖gap A B r‖ ^ 2 := by ring
  -- ⟨Hr, G⁻¹Hr⟩ = ⟨Hr, r⟩ − ⟨Nr, r⟩ + ⟨Nr, G⁻¹Nr⟩
  have b3 : ⟪gram B r, Gi (gram B r)⟫_ℝ = ‖B r‖ ^ 2 - b + ⟪gap A B r, s⟫_ℝ := by
    have e1 : gram B r = gram A r - gap A B r := by rw [gap, LinearMap.sub_apply]; abel
    have e2 : Gi (gram B r) = r - s := by
      have h0 : gram A (Gi (gram B r) - (r - s)) = 0 := by
        rw [map_sub, hGi, map_sub, Gs, e1, sub_self]
      have h1 : ⟪A (Gi (gram B r) - (r - s)), A (Gi (gram B r) - (r - s))⟫_ℝ = 0 := by
        rw [← gram_inner, h0, inner_zero_left]
      have h2 := hC (Gi (gram B r) - (r - s))
      rw [inner_self_eq_zero.mp h1, map_zero] at h2
      exact sub_eq_zero.mp h2.symm
    have e3 : ⟪gram A r, s⟫_ℝ = b := by
      rw [gram_inner, real_inner_comm, ← gram_inner, Gs]
    have e4 : ‖B r‖ ^ 2 = ⟪gram A r, r⟫_ℝ - b := by
      rw [hb, gap_inner, gram_inner, real_inner_self_eq_norm_sq (B r)]; ring
    rw [e2, e1, inner_sub_left, inner_sub_right, inner_sub_right, e3, e4]
    ring
  have b4 : ‖off A C Gi (gap A B r) + off A C Gi (gram A (adjoint D t))‖ ^ 2 ≤ 2 * f ^ 2 * n * b + ‖t‖ ^ 2 := by
    have h1 := pow_le_pow_left₀ (norm_nonneg _)
      (norm_add_le (off A C Gi (gap A B r)) (off A C Gi (gram A (adjoint D t)))) 2
    have h2 := pow_le_pow_left₀ (norm_nonneg _) (hF (gap A B r)) 2
    rw [mul_pow] at h2
    have h3 := mul_le_mul_of_nonneg_left b2 (sq_nonneg f)
    have h4 := hii t ht
    nlinarith [sq_nonneg (‖off A C Gi (gap A B r)‖ - ‖off A C Gi (gram A (adjoint D t))‖)]
  have b5 := mul_le_mul_of_nonneg_right hi (npos r)
  rw [hq, hx, b3]
  nlinarith

/-- **定理 L′**：`−εG ≼ N ≼ νG`（`ε ≥ 0`、`ν < 1`）、`η = max ε ν`、(ii) なら
`‖Qx‖² ≤ (1 + ε + 2f²gη²/(1 − ν))‖x‖²`。`g ≥ ‖G‖`、`f ≥ ‖F‖`。 -/
theorem theorem_L' (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (C : U →ₗ[ℝ] V) (D : U →ₗ[ℝ] W) (Gi : U →ₗ[ℝ] U)
    (hC : ∀ u, adjoint C (A u) = u) (hD : ∀ u, adjoint D (B u) = u) (hGi : ∀ u, gram A (Gi u) = u)
    (f g ε ν : ℝ) (hg : 0 ≤ g) (hε : 0 ≤ ε) (hν : ν < 1)
    (hF : ∀ u, ‖off A C Gi u‖ ≤ f * ‖u‖) (hGg : ∀ u, ‖gram A u‖ ≤ g * ‖u‖)
    (hlo : ∀ u, -ε * ⟪gram A u, u⟫_ℝ ≤ ⟪gap A B u, u⟫_ℝ)
    (hup : ∀ u, ⟪gap A B u, u⟫_ℝ ≤ ν * ⟪gram A u, u⟫_ℝ)
    (hii : ∀ t, adjoint B t = 0 → 2 * ‖off A C Gi (gram A (adjoint D t))‖ ^ 2 ≤ ‖t‖ ^ 2) (x : V) :
    ‖band A B C D x‖ ^ 2 ≤ (1 + ε + 2 * f ^ 2 * g * max ε ν ^ 2 / (1 - ν)) * ‖x‖ ^ 2 := by
  set η := max ε ν with hη
  have η0 : 0 ≤ η := le_trans hε (le_max_left _ _)
  have ν1 : 0 < 1 - ν := by linarith
  set K := 2 * f ^ 2 * g * η ^ 2 / (1 - ν) with hK
  have K0 : 0 ≤ K := by positivity
  have gA : ∀ u, ⟪gram A u, u⟫_ℝ = ‖A u‖ ^ 2 := fun u => by rw [gram_inner, real_inner_self_eq_norm_sq]
  have gN : ∀ u, ⟪gap A B u, u⟫_ℝ = ‖A u‖ ^ 2 - ‖B u‖ ^ 2 := fun u => by
    rw [gap_inner, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
  refine of_adjoint_bound _ _ (by linarith) (fun x => ?_) x
  obtain ⟨r, t, ht, hx, hq⟩ := split A B C D hC hD Gi hGi x
  -- H ≼ (1+ε)G
  have hH : ∀ u, ‖B u‖ ^ 2 ≤ (1 + ε) * ‖A u‖ ^ 2 := by
    intro u
    have := hlo u
    rw [gA, gN] at this
    linarith
  have a1 : ⟪gram B r, Gi (gram B r)⟫_ℝ ≤ (1 + ε) * ‖B r‖ ^ 2 := by
    set s := Gi (gram B r) with hs
    have q0 : ⟪gram B r, s⟫_ℝ = ‖A s‖ ^ 2 := by rw [← gA, hs, hGi]
    have q1 : ⟪gram B r, s⟫_ℝ ^ 2 ≤ ‖B r‖ ^ 2 * ‖B s‖ ^ 2 := by
      have := pow_le_pow_left₀ (abs_nonneg _) (abs_real_inner_le_norm (B r) (B s)) 2
      rwa [sq_abs, mul_pow, ← gram_inner] at this
    refine cancel (by rw [q0]; positivity) (sq_nonneg _) (by linarith) (le_trans q1 ?_)
    rw [q0]
    exact mul_le_mul_of_nonneg_left (hH s) (sq_nonneg _)
  have a2 : ‖gap A B r‖ ^ 2 ≤ g * η ^ 2 * ‖A r‖ ^ 2 := by
    have ab : ∀ u, |⟪gap A B u, u⟫_ℝ| ≤ η * ‖A u‖ ^ 2 := by
      intro u
      have h1 := hlo u
      have h2 := hup u
      rw [gA] at h1 h2
      have e1 := mul_le_mul_of_nonneg_right (le_max_left ε ν) (sq_nonneg ‖A u‖)
      have e2 := mul_le_mul_of_nonneg_right (le_max_right ε ν) (sq_nonneg ‖A u‖)
      rw [← hη] at e1 e2
      exact abs_le.mpr ⟨by linarith, by linarith⟩
    have p := polar (gap A B) (gap_symm A B) A η ab r (gap A B r)
    rw [real_inner_self_eq_norm_sq] at p
    have q : ‖A (gap A B r)‖ ^ 2 ≤ g * ‖gap A B r‖ ^ 2 := by
      rw [← gA]
      calc ⟪gram A (gap A B r), gap A B r⟫_ℝ ≤ ‖gram A (gap A B r)‖ * ‖gap A B r‖ := real_inner_le_norm _ _
        _ ≤ g * ‖gap A B r‖ * ‖gap A B r‖ := mul_le_mul_of_nonneg_right (hGg _) (norm_nonneg _)
        _ = g * ‖gap A B r‖ ^ 2 := by ring
    have h := cancel (a := ‖gap A B r‖ ^ 2) (b := η ^ 2 * ‖A r‖ ^ 2) (c := g) (sq_nonneg _) (by positivity) hg
      (le_trans p (by
        have := mul_le_mul_of_nonneg_left q (show 0 ≤ η ^ 2 * ‖A r‖ ^ 2 by positivity)
        nlinarith))
    linarith
  have a3 : (1 - ν) * ‖A r‖ ^ 2 ≤ ‖B r‖ ^ 2 := by
    have := hup r
    rw [gA, gN] at this
    linarith
  have a4 : 2 * f ^ 2 * ‖gap A B r‖ ^ 2 ≤ K * ‖B r‖ ^ 2 := by
    calc 2 * f ^ 2 * ‖gap A B r‖ ^ 2 ≤ 2 * f ^ 2 * (g * η ^ 2 * ‖A r‖ ^ 2) :=
          mul_le_mul_of_nonneg_left a2 (by positivity)
      _ = K * ((1 - ν) * ‖A r‖ ^ 2) := by rw [hK]; field_simp
      _ ≤ K * ‖B r‖ ^ 2 := mul_le_mul_of_nonneg_left a3 K0
  have a5 : ‖off A C Gi (gap A B r) + off A C Gi (gram A (adjoint D t))‖ ^ 2
      ≤ 2 * f ^ 2 * ‖gap A B r‖ ^ 2 + ‖t‖ ^ 2 := by
    have h1 := pow_le_pow_left₀ (norm_nonneg _)
      (norm_add_le (off A C Gi (gap A B r)) (off A C Gi (gram A (adjoint D t)))) 2
    have h2 := pow_le_pow_left₀ (norm_nonneg _) (hF (gap A B r)) 2
    rw [mul_pow] at h2
    have h4 := hii t ht
    nlinarith [sq_nonneg (‖off A C Gi (gap A B r)‖ - ‖off A C Gi (gram A (adjoint D t))‖)]
  have a6 : 0 ≤ (ε + K) * ‖t‖ ^ 2 := by positivity
  rw [hq, hx]
  nlinarith

/-! ## 場を E だけ替えて、運動量を厳密にする（補題 6） -/

/-- **補題 6**：`Q = Q₀ + E Cᵀ`（`Q₀` は上の作り、E は新しい点の重みの平方根を掛けた場の替わり）。
定数の場 `e` が空間に在り（`Ae = a`・`Be = b`）、`Eᵀb = Ne` なら、`QA = B + E`、`Qᵀb = a`、
一様な流れ `Qa = b` は `Ee = 0` と同じ。`Ne = 0` は要らない。 -/
theorem lemma_6 (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (C : U →ₗ[ℝ] V) (D : U →ₗ[ℝ] W) (E : U →ₗ[ℝ] W)
    (hC : ∀ u, adjoint C (A u) = u) (hD : ∀ u, adjoint D (B u) = u) (e : U) (hE : adjoint E (B e) = gap A B e) :
    (band A B C D + E ∘ₗ adjoint C) ∘ₗ A = B + E ∧
      adjoint (band A B C D + E ∘ₗ adjoint C) (B e) = A e ∧
      (∀ y, ⟪B e, (band A B C D + E ∘ₗ adjoint C) y⟫_ℝ = ⟪A e, y⟫_ℝ) ∧
      ((band A B C D + E ∘ₗ adjoint C) (A e) = B e ↔ E e = 0) := by
  have h1 : (band A B C D + E ∘ₗ adjoint C) ∘ₗ A = B + E := by
    rw [LinearMap.add_comp, band_comp A B C D hC]
    congr 1
    exact LinearMap.ext fun u => by rw [LinearMap.comp_apply, LinearMap.comp_apply, hC]
  have h2 : adjoint (band A B C D + E ∘ₗ adjoint C) (B e) = A e := by
    rw [map_add, LinearMap.add_apply, band_adjoint_apply A B C D hD, LinearMap.adjoint_comp,
      LinearMap.adjoint_adjoint, LinearMap.comp_apply, hE, sub_add_cancel]
  refine ⟨h1, h2, fun y => by rw [← LinearMap.adjoint_inner_left, h2], ?_⟩
  have h3 : (band A B C D + E ∘ₗ adjoint C) (A e) = B e + E e := by
    rw [← LinearMap.comp_apply, h1, LinearMap.add_apply]
  rw [h3, add_eq_left]

omit [FiniteDimensional ℝ W] in
/-- 補題 6 の大きさ：`‖Q‖ ≤ ‖Q₀‖ + ‖E‖‖C‖`（作用素のノルムの上界 `q`・`p`・`k` で）。 -/
theorem lemma_6_norm (Q0 : V →ₗ[ℝ] W) (C : U →ₗ[ℝ] V) (E : U →ₗ[ℝ] W) (q p k : ℝ) (hp : 0 ≤ p)
    (hQ : ∀ x, ‖Q0 x‖ ≤ q * ‖x‖) (hE : ∀ u, ‖E u‖ ≤ p * ‖u‖) (hC : ∀ x, ‖adjoint C x‖ ≤ k * ‖x‖) (x : V) :
    ‖(Q0 + E ∘ₗ adjoint C) x‖ ≤ (q + p * k) * ‖x‖ := by
  calc ‖(Q0 + E ∘ₗ adjoint C) x‖ ≤ ‖Q0 x‖ + ‖E (adjoint C x)‖ := norm_add_le _ _
    _ ≤ q * ‖x‖ + p * (k * ‖x‖) :=
      add_le_add (hQ x) (le_trans (hE _) (mul_le_mul_of_nonneg_left (hC x) hp))
    _ = (q + p * k) * ‖x‖ := by ring

/-! ## 場の替わりの下界（補題 5・7） -/

section Lower

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- 台が `s` に在る点の値の、重みつきの和の上界（補題 7 の芯。`s` が全部なら補題 5）。 -/
theorem weighted_sum_le (m' : κ → ℝ) (hm' : ∀ j, 0 < m' j) (s : Finset κ) (w : κ → ℝ) (hw : ∀ j ∉ s, w j = 0) :
    |∑ j, m' j * w j| ≤ Real.sqrt (∑ j ∈ s, m' j) * Real.sqrt (∑ j, m' j * w j ^ 2) := by
  have e1 : ∑ j, m' j * w j = ∑ j ∈ s, m' j * w j :=
    (Finset.sum_subset (Finset.subset_univ s) fun j _ hj => by rw [hw j hj, mul_zero]).symm
  have e2 : ∑ j, m' j * w j ^ 2 = ∑ j ∈ s, m' j * w j ^ 2 :=
    (Finset.sum_subset (Finset.subset_univ s) fun j _ hj => by rw [hw j hj]; ring).symm
  rw [e1, e2, ← Real.sqrt_mul (Finset.sum_nonneg fun j _ => (hm' j).le)]
  refine Real.abs_le_sqrt ?_
  exact Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul s (fun j _ => (hm' j).le)
    (fun j _ => mul_nonneg (hm' j).le (sq_nonneg _)) fun j _ => le_of_eq (by ring)

variable (m : ι → ℝ) (m' : κ → ℝ) (hm' : ∀ j, 0 < m' j) (Vm : U →ₗ[ℝ] (ι → ℝ)) (Vp : U →ₗ[ℝ] (κ → ℝ))

omit [FiniteDimensional ℝ U] in
include hm' in
/-- **補題 5**：運動量を厳密に保つどの R でも、場の替わりは `|D_c|/√Σm⁺` 以上（`D_c = m⁻ᵀV⁻c − m⁺ᵀV⁺c`）。 -/
theorem lemma_5 (R : (ι → ℝ) →ₗ[ℝ] (κ → ℝ)) (hb : ∀ y, ∑ j, m' j * R y j = ∑ i, m i * y i) (c : U) :
    |∑ i, m i * Vm c i - ∑ j, m' j * Vp c j|
      ≤ Real.sqrt (∑ j, m' j) * Real.sqrt (∑ j, m' j * (R (Vm c) j - Vp c j) ^ 2) := by
  have h := weighted_sum_le m' hm' Finset.univ (fun j => R (Vm c) j - Vp c j) fun j hj => absurd (Finset.mem_univ j) hj
  simpa only [mul_sub, Finset.sum_sub_distrib, hb] using h

omit [FiniteDimensional ℝ U] in
include hm' in
/-- 補題 5 の等号：場をそのまま写す `R₀` に一様な直しを足した R は、運動量を厳密に保ち、全ての c で等号に達する。 -/
theorem lemma_5_eq [Nonempty κ] (R0 : (ι → ℝ) →ₗ[ℝ] (κ → ℝ)) (h0 : R0 ∘ₗ Vm = Vp) :
    ∃ R : (ι → ℝ) →ₗ[ℝ] (κ → ℝ), (∀ y, ∑ j, m' j * R y j = ∑ i, m i * y i) ∧
      ∀ c, Real.sqrt (∑ j, m' j) * Real.sqrt (∑ j, m' j * (R (Vm c) j - Vp c j) ^ 2)
        = |∑ i, m i * Vm c i - ∑ j, m' j * Vp c j| := by
  set S := ∑ j, m' j with hS
  have S0 : 0 < S := Finset.sum_pos (fun j _ => hm' j) Finset.univ_nonempty
  let R : (ι → ℝ) →ₗ[ℝ] (κ → ℝ) :=
    { toFun := fun y j => R0 y j + (∑ i, m i * y i - ∑ k, m' k * R0 y k) / S
      map_add' := fun x y => by
        ext j
        simp only [map_add, Pi.add_apply, mul_add, Finset.sum_add_distrib]; ring
      map_smul' := fun t y => by
        ext j
        simp only [map_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, mul_left_comm _ t, ← Finset.mul_sum]
        ring }
  have hR : ∀ y j, R y j = R0 y j + (∑ i, m i * y i - ∑ k, m' k * R0 y k) / S := fun y j => rfl
  refine ⟨R, fun y => ?_, fun c => ?_⟩
  · simp only [hR, mul_add, Finset.sum_add_distrib, ← Finset.sum_mul]
    rw [← hS]; field_simp; ring
  · have e : ∀ j, R (Vm c) j - Vp c j = (∑ i, m i * Vm c i - ∑ k, m' k * Vp c k) / S := by
      intro j
      rw [hR, ← h0, LinearMap.comp_apply]; ring
    simp only [e, ← Finset.sum_mul]
    rw [← hS, ← Real.sqrt_mul S0.le, ← Real.sqrt_sq_eq_abs]
    congr 1
    field_simp

end Lower

/-! ## 空でない事 -/

/-- 定理 L の仮定を全部満たす例：`A(u) = (u₀, u₁, 0)`、`B = diag(1, 1/2)`、`C(u) = (u₀, u₁, (u₀+u₁)/4)`、`D = diag(1, 2)`。
`N = diag(0, 3/4)` は 0 でなく核を持ち、`F ≠ 0`。`f = 3/8`・`n = ν = 3/4`。 -/
theorem example_L : ∃ (A : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3))
    (B D Gi : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2))
    (C : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3)) (f n ν : ℝ),
    (∀ u, adjoint C (A u) = u) ∧ (∀ u, adjoint D (B u) = u) ∧ (∀ u, gram A (Gi u) = u) ∧
    (∀ c, ‖B c‖ ≤ ‖A c‖) ∧ 0 ≤ n ∧ 0 ≤ ν ∧ (∀ u, ‖off A C Gi u‖ ≤ f * ‖u‖) ∧ (∀ u, ‖gap A B u‖ ≤ n * ‖u‖) ∧
    (∀ u, ⟪gap A B u, u⟫_ℝ ≤ ν * ⟪gram A u, u⟫_ℝ) ∧ 2 * f ^ 2 * n + ν ≤ 1 ∧
    (∀ t, adjoint B t = 0 → 2 * ‖off A C Gi (gram A (adjoint D t))‖ ^ 2 ≤ ‖t‖ ^ 2) ∧
    (∃ u, off A C Gi u ≠ 0) ∧ (∃ u, u ≠ 0 ∧ gap A B u = 0) ∧ ∃ u, gap A B u ≠ 0 := by
  let A : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3) :=
    { toFun := fun x => !₂[x 0, x 1, 0]
      map_add' := fun x y => by ext i; fin_cases i <;> simp
      map_smul' := fun t x => by ext i; fin_cases i <;> simp }
  let C : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3) :=
    { toFun := fun x => !₂[x 0, x 1, (x 0 + x 1) / 4]
      map_add' := fun x y => by ext i; fin_cases i <;> simp <;> ring
      map_smul' := fun t x => by ext i; fin_cases i <;> simp <;> ring }
  let dg : ℝ → EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2) := fun q =>
    { toFun := fun x => !₂[x 0, q * x 1]
      map_add' := fun x y => by ext i; fin_cases i <;> simp <;> ring
      map_smul' := fun t x => by ext i; fin_cases i <;> simp <;> ring }
  have i2 : ∀ x y : EuclideanSpace ℝ (Fin 2), ⟪x, y⟫_ℝ = x 0 * y 0 + x 1 * y 1 := by
    intro x y; simp [PiLp.inner_apply, Fin.sum_univ_two, mul_comm]
  have i3 : ∀ x y : EuclideanSpace ℝ (Fin 3), ⟪x, y⟫_ℝ = x 0 * y 0 + x 1 * y 1 + x 2 * y 2 := by
    intro x y; simp [PiLp.inner_apply, Fin.sum_univ_three, mul_comm]
  have A0 : ∀ x, A x = !₂[x 0, x 1, 0] := fun _ => rfl
  have C0 : ∀ x, C x = !₂[x 0, x 1, (x 0 + x 1) / 4] := fun _ => rfl
  have d0 : ∀ q x, dg q x = !₂[x 0, q * x 1] := fun _ _ => rfl
  have CA : ∀ u, adjoint C (A u) = u := by
    intro u
    refine ext_inner_right ℝ fun v => ?_
    rw [LinearMap.adjoint_inner_left, i3, i2, A0, C0]; simp
  have DB : ∀ u, adjoint (dg 2) (dg (1 / 2) u) = u := by
    intro u
    refine ext_inner_right ℝ fun v => ?_
    rw [LinearMap.adjoint_inner_left, i2, i2, d0, d0]; simp; ring
  have GA : ∀ u, gram A u = u := by
    intro u
    refine ext_inner_right ℝ fun v => ?_
    rw [gram_inner, i3, i2, A0, A0]; simp
  have GN : ∀ u, gap A (dg (1 / 2)) u = !₂[0, 3 / 4 * u 1] := by
    intro u
    refine ext_inner_right ℝ fun v => ?_
    rw [gap_inner, i3, i2, i2, A0, A0, d0, d0]; simp; ring
  have FF : ∀ u, off A C LinearMap.id u = !₂[0, 0, (u 0 + u 1) / 4] := by
    intro u
    rw [off, LinearMap.sub_apply, LinearMap.comp_apply, LinearMap.id_apply, A0, C0]
    ext i; fin_cases i <;> simp
  have Bt : ∀ t, adjoint (dg (1 / 2)) t = 0 → t = 0 := by
    intro t ht
    have h : ∀ v, ⟪t, dg (1 / 2) v⟫_ℝ = 0 := fun v => by rw [← LinearMap.adjoint_inner_left, ht, inner_zero_left]
    have h1 := h (dg 2 t)
    have h2 : dg (1 / 2) (dg 2 t) = t := by rw [d0, d0]; ext i; fin_cases i <;> simp
    rw [h2] at h1
    exact inner_self_eq_zero.mp h1
  have n2 : ∀ x : EuclideanSpace ℝ (Fin 2), ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 := fun x => by
    rw [← real_inner_self_eq_norm_sq, i2]; ring
  have n3 : ∀ x : EuclideanSpace ℝ (Fin 3), ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := fun x => by
    rw [← real_inner_self_eq_norm_sq, i3]; ring
  refine ⟨A, dg (1 / 2), dg 2, LinearMap.id, C, 3 / 8, 3 / 4, 3 / 4, CA, DB, fun u => by rw [LinearMap.id_apply, GA],
    fun c => ?_, by norm_num, by norm_num, fun u => ?_, fun u => ?_, fun u => ?_, by norm_num, fun t ht => ?_,
    ⟨!₂[1, 0], ?_⟩, ⟨!₂[1, 0], ?_, ?_⟩, ⟨!₂[0, 1], ?_⟩⟩
  · refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    rw [n2, n3, d0, A0]; simp; nlinarith [sq_nonneg (c 1)]
  · refine (sq_le_sq₀ (norm_nonneg _) (by positivity)).mp ?_
    rw [mul_pow, n3, n2, FF]; simp; nlinarith [sq_nonneg (u 0 - u 1), sq_nonneg (u 0), sq_nonneg (u 1)]
  · refine (sq_le_sq₀ (norm_nonneg _) (by positivity)).mp ?_
    rw [mul_pow, n2, n2, GN]; simp; nlinarith [sq_nonneg (u 0), sq_nonneg (u 1)]
  · rw [GN, GA, i2, i2]; simp; nlinarith [sq_nonneg (u 0), sq_nonneg (u 1)]
  · rw [Bt t ht]; simp
  · intro h
    have := congrArg (fun z => z 2) h
    rw [FF] at this; simp at this
  · intro h
    have := congrArg (fun z => z 0) h
    simp at this
  · rw [GN]; ext i; fin_cases i <;> simp
  · intro h
    have := congrArg (fun z => z 1) h
    rw [GN] at this; simp at this

end CrestFormal.L1.BandRemap

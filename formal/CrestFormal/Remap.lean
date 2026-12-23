import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Spectrum
import Mathlib.Analysis.InnerProductSpace.Projection.Basic

/-! 研究 #685 の (28)（命題の形 E 7977322821）：空間が替わる時の写しの条件。 -/

namespace CrestFormal.Remap

open scoped InnerProductSpace
open LinearMap (adjoint)

variable {V W P U : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [NormedAddCommGroup W] [InnerProductSpace ℝ W] [FiniteDimensional ℝ W]
  [NormedAddCommGroup P] [InnerProductSpace ℝ P] [FiniteDimensional ℝ P]
  [NormedAddCommGroup U] [InnerProductSpace ℝ U] [FiniteDimensional ℝ U]

/-- 縮小の随伴は縮小。 -/
theorem adjoint_contraction (T : V →ₗ[ℝ] W) (h : ∀ x, ‖T x‖ ≤ ‖x‖) (y : W) : ‖adjoint T y‖ ≤ ‖y‖ := by
  have e : ‖adjoint T y‖ ^ 2 = ⟪y, T (adjoint T y)⟫_ℝ := by
    rw [← real_inner_self_eq_norm_sq, LinearMap.adjoint_inner_left]
  have le : ‖adjoint T y‖ ^ 2 ≤ ‖y‖ * ‖adjoint T y‖ := by
    rw [e]; exact le_trans (real_inner_le_norm _ _) (mul_le_mul_of_nonneg_left (h _) (norm_nonneg _))
  rcases eq_or_lt_of_le (norm_nonneg (adjoint T y)) with h0 | h0
  · rw [← h0]; exact norm_nonneg _
  · exact le_of_mul_le_mul_right (by nlinarith) h0

/-- (28a) `‖Tx‖ ≤ ‖x‖`・`A T = B` の `T` が在る ⇔ 全ての `p` で `‖B†p‖ ≤ ‖A†p‖`。 -/
theorem exists_contraction_iff (A : W →ₗ[ℝ] P) (B : V →ₗ[ℝ] P) :
    (∃ T : V →ₗ[ℝ] W, (∀ x, ‖T x‖ ≤ ‖x‖) ∧ A ∘ₗ T = B) ↔ ∀ p, ‖adjoint B p‖ ≤ ‖adjoint A p‖ := by
  constructor
  · rintro ⟨T, hT, rfl⟩ p
    rw [LinearMap.adjoint_comp]
    exact adjoint_contraction T hT _
  · intro h
    obtain ⟨r, hr⟩ := (adjoint A).rangeRestrict.exists_rightInverse_of_surjective (adjoint A).range_rangeRestrict
    set Q := (LinearMap.range (adjoint A)).orthogonalProjection with hQ
    set S : W →ₗ[ℝ] V := adjoint B ∘ₗ r ∘ₗ Q.toLinearMap with hS
    have Ar : ∀ z : LinearMap.range (adjoint A), adjoint A (r z) = z.1 := by
      intro z
      have := congrArg (fun f => (f z : W)) hr
      simpa using this
    have Sc : ∀ w, ‖S w‖ ≤ ‖w‖ := by
      intro w
      change ‖adjoint B (r (Q w))‖ ≤ ‖w‖
      refine le_trans (h _) ?_
      rw [Ar]
      exact (LinearMap.range (adjoint A)).norm_orthogonalProjection_apply_le w
    have SA : S ∘ₗ adjoint A = adjoint B := by
      ext p
      change adjoint B (r (Q (adjoint A p))) = adjoint B p
      have q : Q (adjoint A p) = ⟨adjoint A p, LinearMap.mem_range_self _ p⟩ :=
        Submodule.orthogonalProjectionOnto_mem_subspace_eq_self
          (⟨adjoint A p, LinearMap.mem_range_self _ p⟩ : LinearMap.range (adjoint A))
      rw [q]
      set x := r ⟨adjoint A p, LinearMap.mem_range_self _ p⟩ with hx
      have k : adjoint A (x - p) = 0 := by rw [map_sub, hx, Ar, sub_self]
      have := h (x - p)
      rw [k, norm_zero, norm_le_zero_iff, map_sub, sub_eq_zero] at this
      exact this
    refine ⟨adjoint S, adjoint_contraction S Sc, ?_⟩
    have := congrArg adjoint SA
    rwa [LinearMap.adjoint_comp, LinearMap.adjoint_adjoint, LinearMap.adjoint_adjoint] at this

/-- `‖Tᵀ‖ ≤ 1` の欠けを埋める `J`：`‖Jw‖² + ‖T†w‖² = ‖w‖²`、`J` は対称。 -/
theorem defect (T : V →ₗ[ℝ] W) (h : ∀ x, ‖T x‖ ≤ ‖x‖) :
    ∃ J : W →ₗ[ℝ] W, adjoint J = J ∧ ∀ w, ‖J w‖ ^ 2 + ‖adjoint T w‖ ^ 2 = ‖w‖ ^ 2 := by
  set D : W →ₗ[ℝ] W := LinearMap.id - T ∘ₗ adjoint T with hD
  have Ds : D.IsSymmetric := by
    intro x y
    simp only [hD, LinearMap.sub_apply, LinearMap.id_apply, LinearMap.comp_apply, inner_sub_left, inner_sub_right]
    rw [← LinearMap.adjoint_inner_right T, LinearMap.adjoint_inner_left]
  have Dq : ∀ w, ⟪D w, w⟫_ℝ = ‖w‖ ^ 2 - ‖adjoint T w‖ ^ 2 := by
    intro w
    simp only [hD, LinearMap.sub_apply, LinearMap.id_apply, LinearMap.comp_apply, inner_sub_left]
    rw [← LinearMap.adjoint_inner_right, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
  set b := Ds.eigenvectorBasis rfl with hb
  set l := Ds.eigenvalues rfl with hl
  have Db : ∀ i, D (b i) = l i • b i := fun i => Ds.apply_eigenvectorBasis rfl i
  have l0 : ∀ i, 0 ≤ l i := by
    intro i
    have h1 := Dq (b i)
    rw [Db, real_inner_smul_left, real_inner_self_eq_norm_sq, b.orthonormal.1 i] at h1
    have h2 := adjoint_contraction T h (b i)
    rw [b.orthonormal.1 i] at h2
    have := pow_le_pow_left₀ (norm_nonneg _) h2 2
    nlinarith
  set J : W →ₗ[ℝ] W := b.toBasis.constr ℝ fun i => Real.sqrt (l i) • b i with hJ
  have Jb : ∀ i, J (b i) = Real.sqrt (l i) • b i := fun i => by
    rw [hJ, ← b.coe_toBasis, Module.Basis.constr_basis]
  have Js : J.IsSymmetric := by
    have : ∀ i j, ⟪J (b i), b j⟫_ℝ = ⟪b i, J (b j)⟫_ℝ := by
      intro i j
      rw [Jb, Jb, real_inner_smul_left, real_inner_smul_right]
      rcases eq_or_ne i j with rfl | hij
      · rfl
      · rw [b.orthonormal.2 hij, mul_zero, mul_zero]
    have e : (innerₗ W) ∘ₗ J = (innerₗ W).compl₂ J := by
      refine b.toBasis.ext fun i => b.toBasis.ext fun j => ?_
      simpa using this i j
    intro x y
    have := congrArg (fun f => f x y) e
    simpa using this
  have JJ : J ∘ₗ J = D := by
    refine b.toBasis.ext fun i => ?_
    rw [LinearMap.comp_apply, b.coe_toBasis, Jb, map_smul, Jb, smul_smul, Real.mul_self_sqrt (l0 i), Db]
  refine ⟨J, ((LinearMap.isSymmetric_iff_isSelfAdjoint J).mp Js), fun w => ?_⟩
  have : ‖J w‖ ^ 2 = ⟪D w, w⟫_ℝ := by
    rw [← real_inner_self_eq_norm_sq, ← JJ, LinearMap.comp_apply, Js, real_inner_comm]
  rw [this, Dq]; ring

/-- (28b) 保つ流れ `T X = Y` も課す時の必要十分条件。 -/
theorem exists_contraction_flow_iff (A : W →ₗ[ℝ] P) (B : V →ₗ[ℝ] P) (X : U →ₗ[ℝ] V) (Y : U →ₗ[ℝ] W) :
    (∃ T : V →ₗ[ℝ] W, (∀ x, ‖T x‖ ≤ ‖x‖) ∧ A ∘ₗ T = B ∧ T ∘ₗ X = Y) ↔
      A ∘ₗ Y = B ∘ₗ X ∧ (∀ z, ‖Y z‖ ≤ ‖X z‖) ∧ ∀ p, ‖adjoint B p‖ ≤ ‖adjoint A p‖ := by
  constructor
  · rintro ⟨T, hT, rfl, rfl⟩
    exact ⟨(LinearMap.comp_assoc _ _ _).symm, fun z => hT _,
      (exists_contraction_iff A _).mp ⟨T, hT, rfl⟩⟩
  · rintro ⟨hAY, hYX, hBA⟩
    set R := LinearMap.range X with hR
    obtain ⟨r, hr⟩ := X.rangeRestrict.exists_rightInverse_of_surjective X.range_rangeRestrict
    have Xr : ∀ a : R, X (r a) = a.1 := fun a => by
      have := congrArg (fun f => (f a : V)) hr
      simpa using this
    set T0 : R →ₗ[ℝ] W := Y ∘ₗ r with hT0
    have T0c : ∀ a, ‖T0 a‖ ≤ ‖a‖ := fun a => by
      refine le_trans (hYX _) (le_of_eq ?_)
      rw [Xr]; rfl
    have T0X : ∀ z, T0 ⟨X z, LinearMap.mem_range_self X z⟩ = Y z := fun z => by
      have k : X (r ⟨X z, LinearMap.mem_range_self X z⟩ - z) = 0 := by rw [map_sub, Xr, sub_self]
      have := hYX (r ⟨X z, LinearMap.mem_range_self X z⟩ - z)
      rw [k, norm_zero, norm_le_zero_iff, map_sub, sub_eq_zero] at this
      exact this
    have AT0 : A ∘ₗ T0 = B ∘ₗ R.subtype := by
      ext a
      change A (Y (r a)) = B a.1
      have := congrArg (fun f => f (r a)) hAY
      simp only [LinearMap.comp_apply] at this
      rw [this, Xr]
    obtain ⟨J, Jadj, Jn⟩ := defect T0 T0c
    set ιK := (Rᗮ).subtype with hιK
    -- 残りの部分に (28a) を当てる
    have cond : ∀ p, ‖adjoint (B ∘ₗ ιK) p‖ ≤ ‖adjoint (A ∘ₗ J) p‖ := by
      intro p
      have subadj : ∀ (S : Submodule ℝ V) (v : V), adjoint S.subtype v = S.orthogonalProjection v := by
        intro S v
        refine ext_inner_right ℝ fun w => ?_
        rw [LinearMap.adjoint_inner_left, Submodule.coe_inner, Submodule.subtype_apply,
          Submodule.coe_orthogonalProjection_apply, S.inner_starProjection_left_eq_right,
          S.starProjection_eq_self_iff.mpr w.2]
      have e1 : adjoint (B ∘ₗ ιK) p = (Rᗮ).orthogonalProjection (adjoint B p) := by
        rw [LinearMap.adjoint_comp, LinearMap.comp_apply, hιK, subadj]
      have e2 : adjoint (A ∘ₗ J) p = J (adjoint A p) := by
        rw [LinearMap.adjoint_comp, LinearMap.comp_apply, Jadj]
      have e3 : adjoint T0 (adjoint A p) = R.orthogonalProjection (adjoint B p) := by
        rw [← LinearMap.comp_apply, ← LinearMap.adjoint_comp, AT0, LinearMap.adjoint_comp,
          LinearMap.comp_apply, subadj]
      have pyth := Submodule.norm_sq_eq_add_norm_sq_projection (adjoint B p) R
      have j := Jn (adjoint A p)
      rw [e3] at j
      have mono := pow_le_pow_left₀ (norm_nonneg _) (hBA p) 2
      rw [e1, e2]
      exact (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (by linarith)
    obtain ⟨Γ, Γc, ΓB⟩ := (exists_contraction_iff (A ∘ₗ J) (B ∘ₗ ιK)).mpr cond
    set T : V →ₗ[ℝ] W := T0 ∘ₗ R.orthogonalProjection.toLinearMap
      + J ∘ₗ Γ ∘ₗ (Rᗮ).orthogonalProjection.toLinearMap with hT
    refine ⟨T, fun x => ?_, ?_, ?_⟩
    · set a := R.orthogonalProjection x with ha
      set c := Γ ((Rᗮ).orthogonalProjection x) with hc
      have Tx : T x = T0 a + J c := rfl
      set t := T x with ht
      have h1 : ‖t‖ ^ 2 = ⟪a, adjoint T0 t⟫_ℝ + ⟪c, J t⟫_ℝ := by
        rw [← real_inner_self_eq_norm_sq]
        conv_lhs => arg 2; rw [Tx]
        have J' : ⟪c, J t⟫_ℝ = ⟪J c, t⟫_ℝ := by
          conv_lhs => rw [← Jadj]
          rw [LinearMap.adjoint_inner_right]
        rw [LinearMap.adjoint_inner_right, J', ← inner_add_left, ← Tx]
      have h2 : ‖t‖ ^ 2 ≤ ‖a‖ * ‖adjoint T0 t‖ + ‖c‖ * ‖J t‖ := by
        rw [h1]; exact add_le_add (real_inner_le_norm _ _) (real_inner_le_norm _ _)
      have h3 := Jn t
      have cb : ‖c‖ ≤ ‖(Rᗮ).orthogonalProjection x‖ := Γc _
      have pyth := Submodule.norm_sq_eq_add_norm_sq_projection x R
      have h4 : ‖a‖ ^ 2 + ‖c‖ ^ 2 ≤ ‖x‖ ^ 2 := by
        have := pow_le_pow_left₀ (norm_nonneg _) cb 2
        rw [ha]; linarith
      have cs : (‖a‖ * ‖adjoint T0 t‖ + ‖c‖ * ‖J t‖) ^ 2 ≤ ‖x‖ ^ 2 * ‖t‖ ^ 2 := by
        have lag : (‖a‖ * ‖adjoint T0 t‖ + ‖c‖ * ‖J t‖) ^ 2
            ≤ (‖a‖ ^ 2 + ‖c‖ ^ 2) * (‖J t‖ ^ 2 + ‖adjoint T0 t‖ ^ 2) := by
          nlinarith [sq_nonneg (‖a‖ * ‖J t‖ - ‖c‖ * ‖adjoint T0 t‖)]
        rw [h3] at lag
        exact le_trans lag (mul_le_mul_of_nonneg_right h4 (sq_nonneg _))
      have h5 := le_trans (pow_le_pow_left₀ (sq_nonneg _) h2 2) cs
      rcases eq_or_lt_of_le (norm_nonneg t) with t0 | t0
      · rw [← t0]; exact norm_nonneg _
      · have : ‖t‖ ^ 2 ≤ ‖x‖ ^ 2 := le_of_mul_le_mul_right (by nlinarith) (pow_pos t0 2)
        exact (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp this
    · ext x
      change A (T0 (R.orthogonalProjection x) + J (Γ ((Rᗮ).orthogonalProjection x))) = B x
      have h1 := congrArg (fun f => f (R.orthogonalProjection x)) AT0
      have h2 := congrArg (fun f => f ((Rᗮ).orthogonalProjection x)) ΓB
      simp only [LinearMap.comp_apply] at h1 h2
      rw [map_add, h1, h2, hιK, Submodule.subtype_apply, Submodule.subtype_apply, ← map_add,
        Submodule.coe_orthogonalProjection_apply, Submodule.coe_orthogonalProjection_apply,
        R.starProjection_add_starProjection_orthogonal]
    · ext z
      change T0 (R.orthogonalProjection (X z)) + J (Γ ((Rᗮ).orthogonalProjection (X z))) = Y z
      have m : X z ∈ R := LinearMap.mem_range_self X z
      have p1 : R.orthogonalProjection (X z) = ⟨X z, m⟩ :=
        Submodule.orthogonalProjectionOnto_mem_subspace_eq_self (⟨X z, m⟩ : R)
      have p2 : (Rᗮ).orthogonalProjection (X z) = 0 :=
        Submodule.orthogonalProjectionOnto_orthogonal_apply_eq_zero m
      rw [p1, p2, map_zero, map_zero, add_zero, T0X]

/-- (28c) 同じ内積の空間の部分空間で `A = Q|V⁺`・`B = Q|V⁻`。条件は射影の長さの比べ。
`V⁻ ⊆ V⁺` なら成り、`V⁺ ⊆ V⁻` では「`Q†p` の `V⁻` への射影が全て `V⁺` に在る」と同値。 -/
theorem subspace_condition (Vm Vp : Submodule ℝ V) (Q : V →ₗ[ℝ] P) :
    ((∀ p, ‖adjoint (Q ∘ₗ Vm.subtype) p‖ ≤ ‖adjoint (Q ∘ₗ Vp.subtype) p‖) ↔
        ∀ p, ‖Vm.starProjection (adjoint Q p)‖ ≤ ‖Vp.starProjection (adjoint Q p)‖) ∧
      (Vm ≤ Vp → ∀ q : V, ‖Vm.starProjection q‖ ≤ ‖Vp.starProjection q‖) ∧
      (Vp ≤ Vm → ∀ q : V, ‖Vm.starProjection q‖ ≤ ‖Vp.starProjection q‖ ↔ Vm.starProjection q ∈ Vp) := by
  have subadj : ∀ (S : Submodule ℝ V) (v : V), adjoint S.subtype v = S.orthogonalProjection v := by
    intro S v
    refine ext_inner_right ℝ fun w => ?_
    rw [LinearMap.adjoint_inner_left, Submodule.coe_inner, Submodule.subtype_apply,
      Submodule.coe_orthogonalProjection_apply, S.inner_starProjection_left_eq_right,
      S.starProjection_eq_self_iff.mpr w.2]
  have nrm : ∀ (S : Submodule ℝ V) p, ‖adjoint (Q ∘ₗ S.subtype) p‖ = ‖S.starProjection (adjoint Q p)‖ := by
    intro S p
    rw [LinearMap.adjoint_comp, LinearMap.comp_apply, subadj]; rfl
  have comp : ∀ {S T : Submodule ℝ V}, S ≤ T → ∀ q, S.starProjection (T.starProjection q) = S.starProjection q := by
    intro S T h q
    have := congrArg (fun f => f q) (Submodule.starProjection_comp_starProjection_of_le h)
    simpa using this
  refine ⟨by simp only [nrm], fun h q => ?_, fun h q => ?_⟩
  · rw [← comp h q]; exact Vm.norm_starProjection_apply_le _
  · have e : Vp.starProjection q = Vp.starProjection (Vm.starProjection q) := (comp h q).symm
    set w := Vm.starProjection q
    rw [e]
    constructor
    · intro le
      have eq : ‖Vp.starProjection w‖ = ‖w‖ := le_antisymm (Vp.norm_starProjection_apply_le _) le
      exact Vp.mem_iff_norm_starProjection w |>.mpr eq
    · intro m
      rw [Vp.starProjection_eq_self_iff.mpr m]

end CrestFormal.Remap

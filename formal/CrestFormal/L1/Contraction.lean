import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.Matrix.PosDef
import CrestFormal.Remap

/-! 研究 #684（表 8024447999 の 1。原文 C 8021105762 の 1 節、D7 8023370746 の 1 節、D3 8023420802）：
`QA = B`・`‖Q‖ ≤ 1` の解の全部と、運動量の帰結。`A` は旧い点、`B` は新しい点の値（重みの平方根を掛けた後）。
一般の文で、CREST の文ではない。 -/

namespace CrestFormal.L1.Contraction

open scoped InnerProductSpace
open LinearMap (adjoint)

variable {U V W : Type*} [NormedAddCommGroup U] [InnerProductSpace ℝ U] [FiniteDimensional ℝ U]
  [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [NormedAddCommGroup W] [InnerProductSpace ℝ W] [FiniteDimensional ℝ W]

/-- 在る ⇔ `BᵀB ≼ AᵀA`（階数落ちも込み）。(28a) の随伴の形。 -/
theorem exists_iff (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) :
    (∃ Q : V →ₗ[ℝ] W, (∀ x, ‖Q x‖ ≤ ‖x‖) ∧ Q ∘ₗ A = B) ↔ ∀ c, ‖B c‖ ≤ ‖A c‖ := by
  constructor
  · rintro ⟨Q, hQ, rfl⟩ c
    exact hQ _
  · intro h
    obtain ⟨T, hT, e⟩ := (Remap.exists_contraction_iff (adjoint A) (adjoint B)).mpr
      (by simpa only [LinearMap.adjoint_adjoint] using h)
    refine ⟨adjoint T, Remap.adjoint_contraction T hT, ?_⟩
    have := congrArg adjoint e
    rwa [LinearMap.adjoint_comp, LinearMap.adjoint_adjoint, LinearMap.adjoint_adjoint] at this

/-- 行列の半正定値 `AᵀA − BᵀB ≽ 0` は、上の条件と同じ。 -/
theorem posSemidef_iff {m n k : Type*} [Fintype m] [Fintype n] [Fintype k] (A : Matrix m k ℝ) (B : Matrix n k ℝ) :
    (A.transpose * A - B.transpose * B).PosSemidef ↔
      ∀ c : k → ℝ, B.mulVec c ⬝ᵥ B.mulVec c ≤ A.mulVec c ⬝ᵥ A.mulVec c := by
  have q : ∀ c : k → ℝ, c ⬝ᵥ (A.transpose * A - B.transpose * B).mulVec c
      = A.mulVec c ⬝ᵥ A.mulVec c - B.mulVec c ⬝ᵥ B.mulVec c := by
    intro c
    rw [Matrix.sub_mulVec, dotProduct_sub, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
      Matrix.dotProduct_mulVec c A.transpose, Matrix.dotProduct_mulVec c B.transpose, Matrix.vecMul_transpose,
      Matrix.vecMul_transpose]
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  constructor
  · rintro ⟨-, h⟩ c
    have := h c
    rw [star_trivial, q] at this
    linarith
  · intro h
    refine ⟨?_, fun c => ?_⟩
    · rw [Matrix.IsHermitian, Matrix.conjTranspose_eq_transpose_of_trivial, Matrix.transpose_sub,
        Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.transpose_transpose]
    · rw [star_trivial, q]
      linarith [h c]

/-- `G G' G = G` の `G'` は、いつも在る（擬似逆はその 1 つ）。 -/
theorem exists_ginv (G : U →ₗ[ℝ] U) : ∃ G' : U →ₗ[ℝ] U, ∀ u, G (G' (G u)) = G u := by
  obtain ⟨r, hr⟩ := G.rangeRestrict.exists_rightInverse_of_surjective G.range_rangeRestrict
  refine ⟨r ∘ₗ (LinearMap.range G).orthogonalProjectionOnto.toLinearMap, fun u => ?_⟩
  have q : (LinearMap.range G).orthogonalProjectionOnto (G u) = ⟨G u, LinearMap.mem_range_self _ u⟩ :=
    Submodule.orthogonalProjectionOnto_mem_subspace_eq_self
      (⟨G u, LinearMap.mem_range_self _ u⟩ : LinearMap.range G)
  have := congrArg (fun f => (f ⟨G u, LinearMap.mem_range_self _ u⟩ : U)) hr
  change G (r ((LinearMap.range G).orthogonalProjectionOnto (G u))) = G u
  rw [q]
  simpa using this

/-- `G = AᵀA` の一般逆で `A G' Aᵀ A = A`。 -/
theorem ginv_left (A : U →ₗ[ℝ] V) (G' : U →ₗ[ℝ] U)
    (hG : ∀ u, adjoint A (A (G' (adjoint A (A u)))) = adjoint A (A u)) (u : U) :
    A (G' (adjoint A (A u)) - u) = 0 := by
  have h : adjoint A (A (G' (adjoint A (A u)) - u)) = 0 := by
    rw [map_sub, map_sub, hG, sub_self]
  have : ⟪A (G' (adjoint A (A u)) - u), A (G' (adjoint A (A u)) - u)⟫_ℝ = 0 := by
    rw [← LinearMap.adjoint_inner_left, h, inner_zero_left]
  exact inner_self_eq_zero.mp this

/-- 解の全部：`Q = B G' Aᵀ + E`、`E A = 0`、`E Eᵀ ≼ I − B G' Bᵀ`。`G'` は `G = AᵀA` の一般逆なら何でもよい。 -/
theorem all_solutions (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (h : ∀ c, ‖B c‖ ≤ ‖A c‖) (G' : U →ₗ[ℝ] U)
    (hG : ∀ u, adjoint A (A (G' (adjoint A (A u)))) = adjoint A (A u)) (Q : V →ₗ[ℝ] W) :
    ((∀ x, ‖Q x‖ ≤ ‖x‖) ∧ Q ∘ₗ A = B) ↔
      ∃ E : V →ₗ[ℝ] W, Q = B ∘ₗ G' ∘ₗ adjoint A + E ∧ E ∘ₗ A = 0 ∧
        ∀ w, ‖adjoint E w‖ ^ 2 ≤ ‖w‖ ^ 2 - ⟪w, B (G' (adjoint B w))⟫_ℝ := by
  set Q0 : V →ₗ[ℝ] W := B ∘ₗ G' ∘ₗ adjoint A with hQ0
  have B0 : ∀ u, B (G' (adjoint A (A u))) = B u := by
    intro u
    have h1 := h (G' (adjoint A (A u)) - u)
    rw [ginv_left A G' hG, norm_zero, norm_le_zero_iff, map_sub, sub_eq_zero] at h1
    exact h1
  have Q0A : Q0 ∘ₗ A = B := LinearMap.ext B0
  have Q0adj : ∀ w, adjoint Q0 w = A (adjoint G' (adjoint B w)) := by
    intro w
    rw [hQ0, LinearMap.adjoint_comp, LinearMap.adjoint_comp, LinearMap.adjoint_adjoint]
    rfl
  have Q0n : ∀ w, ‖adjoint Q0 w‖ ^ 2 = ⟪w, B (G' (adjoint B w))⟫_ℝ := by
    intro w
    rw [← real_inner_self_eq_norm_sq, LinearMap.adjoint_inner_left, Q0adj]
    change ⟪w, B (G' (adjoint A (A (adjoint G' (adjoint B w)))))⟫_ℝ = _
    rw [B0, ← LinearMap.adjoint_inner_left, LinearMap.adjoint_inner_right, real_inner_comm,
      LinearMap.adjoint_inner_left]
  have split : ∀ E : V →ₗ[ℝ] W, E ∘ₗ A = 0 → ∀ w,
      ‖adjoint (Q0 + E) w‖ ^ 2 = ⟪w, B (G' (adjoint B w))⟫_ℝ + ‖adjoint E w‖ ^ 2 := by
    intro E hE w
    have o : ⟪adjoint Q0 w, adjoint E w⟫_ℝ = 0 := by
      rw [Q0adj, LinearMap.adjoint_inner_right, ← LinearMap.comp_apply, hE, LinearMap.zero_apply, inner_zero_left]
    rw [map_add, LinearMap.add_apply, norm_add_sq_real, o, Q0n]
    ring
  constructor
  · rintro ⟨hQ, QA⟩
    have hE : (Q - Q0) ∘ₗ A = 0 := by rw [LinearMap.sub_comp, QA, Q0A, sub_self]
    refine ⟨Q - Q0, by abel, hE, fun w => ?_⟩
    have s := split _ hE w
    rw [add_sub_cancel] at s
    have := pow_le_pow_left₀ (norm_nonneg _) (Remap.adjoint_contraction Q hQ w) 2
    linarith
  · rintro ⟨E, rfl, hE, hb⟩
    refine ⟨fun x => ?_, by rw [LinearMap.add_comp, Q0A, hE, add_zero]⟩
    have c : ∀ w, ‖adjoint (Q0 + E) w‖ ≤ ‖w‖ := by
      intro w
      refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
      rw [split E hE]
      linarith [hb w]
    have := Remap.adjoint_contraction _ c x
    rwa [LinearMap.adjoint_adjoint] at this

omit [FiniteDimensional ℝ U] in
/-- 補題 1：どの縮小の `Q` にも掛かる条件 `‖QᵀBc − Ac‖² ≤ cᵀNc`。 -/
theorem defect_bound (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (Q : V →ₗ[ℝ] W) (hQ : ∀ x, ‖Q x‖ ≤ ‖x‖) (QA : Q ∘ₗ A = B)
    (c : U) : ‖adjoint Q (B c) - A c‖ ^ 2 ≤ ‖A c‖ ^ 2 - ‖B c‖ ^ 2 := by
  have e : Q (A c) = B c := by rw [← QA]; rfl
  have h := pow_le_pow_left₀ (norm_nonneg _) (Remap.adjoint_contraction Q hQ (B c)) 2
  rw [norm_sub_sq_real, LinearMap.adjoint_inner_left, e, real_inner_self_eq_norm_sq]
  linarith

/-- 系：`cᵀNc = 0` の場 c の運動量は、どの点の値 y でも厳密に保たれる。 -/
theorem momentum (A : U →ₗ[ℝ] V) (B : U →ₗ[ℝ] W) (Q : V →ₗ[ℝ] W) (hQ : ∀ x, ‖Q x‖ ≤ ‖x‖) (QA : Q ∘ₗ A = B)
    (c : U) (hc : ‖B c‖ = ‖A c‖) : adjoint Q (B c) = A c ∧ ∀ y, ⟪B c, Q y⟫_ℝ = ⟪A c, y⟫_ℝ := by
  have h := defect_bound A B Q hQ QA c
  rw [hc, sub_self] at h
  have e : adjoint Q (B c) = A c :=
    sub_eq_zero.mp (norm_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm h (sq_nonneg _))))
  exact ⟨e, fun y => by rw [← LinearMap.adjoint_inner_left, e]⟩

/-! ## 重みつきの点の形（C 8021105762 の 1 節） -/

section Points

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- 点の値に重みの平方根を掛ける。 -/
noncomputable def scale (m : ι → ℝ) : (ι → ℝ) →ₗ[ℝ] EuclideanSpace ℝ ι where
  toFun y := WithLp.toLp 2 fun i => Real.sqrt (m i) * y i
  map_add' x y := by ext i; simp [mul_add]
  map_smul' t y := by ext i; simp; ring

/-- 重みの平方根で割る。 -/
noncomputable def unscale (m : ι → ℝ) : EuclideanSpace ℝ ι →ₗ[ℝ] (ι → ℝ) where
  toFun y := fun i => (Real.sqrt (m i))⁻¹ * y i
  map_add' x y := by ext i; simp [mul_add]
  map_smul' t y := by ext i; simp; ring

omit [Fintype ι] in
theorem unscale_scale {m : ι → ℝ} (hm : ∀ i, 0 < m i) (y : ι → ℝ) : unscale m (scale m y) = y := by
  ext i
  have := (Real.sqrt_pos.mpr (hm i)).ne'
  simp [unscale, scale, this]

omit [Fintype ι] in
theorem scale_unscale {m : ι → ℝ} (hm : ∀ i, 0 < m i) (y : EuclideanSpace ℝ ι) : scale m (unscale m y) = y := by
  ext i
  have := (Real.sqrt_pos.mpr (hm i)).ne'
  simp [unscale, scale, this]

theorem inner_scale {m : ι → ℝ} (hm : ∀ i, 0 < m i) (x y : ι → ℝ) :
    ⟪scale m x, scale m y⟫_ℝ = ∑ i, m i * (x i * y i) := by
  rw [PiLp.inner_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  have := Real.mul_self_sqrt (hm i).le
  simp only [scale, LinearMap.coe_mk, AddHom.coe_mk, RCLike.inner_apply, conj_trivial]
  linear_combination (x i * y i) * this

theorem norm_scale {m : ι → ℝ} (hm : ∀ i, 0 < m i) (y : ι → ℝ) : ‖scale m y‖ ^ 2 = ∑ i, m i * y i ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, inner_scale hm]
  simp only [sq]

variable (m : ι → ℝ) (m' : κ → ℝ) (hm : ∀ i, 0 < m i) (hm' : ∀ j, 0 < m' j)
  (Vm : U →ₗ[ℝ] (ι → ℝ)) (Vp : U →ₗ[ℝ] (κ → ℝ))

include hm hm' in
/-- 系の点の形：縮小で場をそのまま写す R は、両側で 2 乗の和が等しい場 c の運動量を、どの点の値でも保つ。 -/
theorem momentum_points (R : (ι → ℝ) →ₗ[ℝ] (κ → ℝ))
    (hR : ∀ y, ∑ j, m' j * R y j ^ 2 ≤ ∑ i, m i * y i ^ 2) (hV : R ∘ₗ Vm = Vp) (c : U)
    (hc : ∑ j, m' j * Vp c j ^ 2 = ∑ i, m i * Vm c i ^ 2) (y : ι → ℝ) :
    ∑ j, m' j * (Vp c j * R y j) = ∑ i, m i * (Vm c i * y i) := by
  have hQ : ∀ x, ‖(scale m' ∘ₗ R ∘ₗ unscale m) x‖ ≤ ‖x‖ := by
    intro x
    refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    have h := hR (unscale m x)
    rw [← norm_scale hm, scale_unscale hm] at h
    simpa only [LinearMap.comp_apply, norm_scale hm'] using h
  have QA : (scale m' ∘ₗ R ∘ₗ unscale m) ∘ₗ (scale m ∘ₗ Vm) = scale m' ∘ₗ Vp := by
    refine LinearMap.ext fun u => ?_
    simp only [LinearMap.comp_apply, unscale_scale hm, ← hV]
  have hn : ‖(scale m' ∘ₗ Vp) c‖ = ‖(scale m ∘ₗ Vm) c‖ := by
    refine (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    simpa only [LinearMap.comp_apply, norm_scale hm, norm_scale hm'] using hc
  have := (momentum _ _ _ hQ QA c hn).2 (scale m y)
  simpa only [LinearMap.comp_apply, unscale_scale hm, inner_scale hm, inner_scale hm'] using this

include hm hm' in
/-- C の文：(a) `R1 = 1`、(b) `m⁺ᵀR = m⁻ᵀ`、(c) `RᵀM⁺R ≼ M⁻`、(d) `RV⁻ = V⁺` を全部満たす R が在る
⇔ 質量が等しく `G⁺ ≼ G⁻`。定数が空間に在る事（`c1`）を使う。 -/
theorem remap_iff (c1 : U) (h1 : Vm c1 = 1) (h1' : Vp c1 = 1) :
    (∃ R : (ι → ℝ) →ₗ[ℝ] (κ → ℝ), R 1 = 1 ∧ (∀ y, ∑ j, m' j * R y j = ∑ i, m i * y i) ∧
        (∀ y, ∑ j, m' j * R y j ^ 2 ≤ ∑ i, m i * y i ^ 2) ∧ R ∘ₗ Vm = Vp) ↔
      ∑ j, m' j = ∑ i, m i ∧ ∀ c, ∑ j, m' j * Vp c j ^ 2 ≤ ∑ i, m i * Vm c i ^ 2 := by
  constructor
  · rintro ⟨R, ha, hb, hc, rfl⟩
    refine ⟨?_, fun c => hc _⟩
    have := hb 1
    rw [ha] at this
    simpa using this
  · rintro ⟨hM, hG⟩
    obtain ⟨Q, hQ, QA⟩ := (exists_iff (scale m ∘ₗ Vm) (scale m' ∘ₗ Vp)).mpr fun c => by
      refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
      simpa only [LinearMap.comp_apply, norm_scale hm, norm_scale hm'] using hG c
    have hV : (unscale m' ∘ₗ Q ∘ₗ scale m) ∘ₗ Vm = Vp := by
      refine LinearMap.ext fun u => ?_
      have := congrArg (fun f => unscale m' (f u)) QA
      simpa only [LinearMap.comp_apply, unscale_scale hm'] using this
    have hC : ∀ y, ∑ j, m' j * (unscale m' ∘ₗ Q ∘ₗ scale m) y j ^ 2 ≤ ∑ i, m i * y i ^ 2 := by
      intro y
      rw [← norm_scale hm, ← norm_scale hm']
      simp only [LinearMap.comp_apply, scale_unscale hm']
      exact pow_le_pow_left₀ (norm_nonneg _) (hQ _) 2
    refine ⟨unscale m' ∘ₗ Q ∘ₗ scale m, ?_, fun y => ?_, hC, hV⟩
    · rw [← h1, ← LinearMap.comp_apply _ Vm, hV, h1']
    · have := momentum_points m m' hm hm' Vm Vp _ hC hV c1 (by simpa [h1, h1'] using hM) y
      simpa [h1, h1'] using this

end Points

/-- 空でない事：`A = [[1,0],[0,2]]`、`B = I`（N は 0 でなく、定数の向きに当たる 1 本めで核を持つ）。 -/
theorem example_nonempty : ∃ A B : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2),
    (∀ c, ‖B c‖ ≤ ‖A c‖) ∧ (∃ c, c ≠ 0 ∧ ‖B c‖ = ‖A c‖) ∧ ∃ c, ‖B c‖ < ‖A c‖ := by
  let A : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2) :=
    { toFun := fun x => !₂[x 0, 2 * x 1]
      map_add' := fun x y => by ext i; fin_cases i <;> simp <;> ring
      map_smul' := fun t x => by ext i; fin_cases i <;> simp <;> ring }
  have hA : ∀ x, ‖A x‖ ^ 2 = x 0 ^ 2 + 4 * x 1 ^ 2 := by
    intro x
    rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_two]
    simp only [A, LinearMap.coe_mk, AddHom.coe_mk]
    simp
    ring
  have hB : ∀ x : EuclideanSpace ℝ (Fin 2), ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 := by
    intro x
    rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_two]
  refine ⟨A, LinearMap.id, fun c => ?_, ⟨!₂[1, 0], ?_, ?_⟩, ⟨!₂[0, 1], ?_⟩⟩
  · refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    rw [LinearMap.id_apply, hA, hB]
    nlinarith [sq_nonneg (c 1)]
  · intro h
    have := congrArg (fun f => f 0) h
    simp at this
  · refine (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    rw [LinearMap.id_apply, hA, hB]
    simp
  · refine (sq_lt_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    rw [LinearMap.id_apply, hA, hB]
    simp

end CrestFormal.L1.Contraction

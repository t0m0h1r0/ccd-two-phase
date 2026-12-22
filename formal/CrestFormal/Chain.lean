import Mathlib.Analysis.Matrix.Order
import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.Analysis.InnerProductSpace.Adjoint

/-! 定理 1〜6（研究 #684、原文は研究 #145 7953343889）。質量の行列が変わる段の、離散連鎖律とエネルギー。 -/

namespace CrestFormal.Chain

open Matrix

variable {n r m : Type*} [Fintype n] [Fintype r] [Fintype m]

/-- 運動エネルギー `E = aᵀ M a / 2`。 -/
noncomputable def energy (M : Matrix n n ℝ) (a : n → ℝ) : ℝ := (1 / 2) * (a ⬝ᵥ M *ᵥ a)

/-- 定理 1：反対称行列の 2 次形式は 0。 -/
theorem quad_skew (K : Matrix n n ℝ) (hK : Kᵀ = -K) (w : n → ℝ) : w ⬝ᵥ K *ᵥ w = 0 := by
  have h : w ⬝ᵥ K *ᵥ w = w ⬝ᵥ Kᵀ *ᵥ w := by
    rw [dotProduct_mulVec, ← mulVec_transpose, dotProduct_comm]
  rw [hK, neg_mulVec, dotProduct_neg] at h
  linarith

/-- 2 次形式の転置は同じ値。 -/
theorem quad_transpose (A : Matrix n n ℝ) (w : n → ℝ) : w ⬝ᵥ Aᵀ *ᵥ w = w ⬝ᵥ A *ᵥ w := by
  rw [mulVec_transpose, dotProduct_comm, ← dotProduct_mulVec]

/-- `M = Sᵀ S` の時の内積。 -/
theorem gram_dot (S : Matrix r n ℝ) (u v : n → ℝ) : u ⬝ᵥ (Sᵀ * S) *ᵥ v = (S *ᵥ u) ⬝ᵥ (S *ᵥ v) := by
  rw [← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose]

/-- 定理 2 (a)：因子を与えた代数の恒等式。因子に対称・正方・正則は要らない。 -/
theorem chain_rule (Sp Sm : Matrix r n ℝ) (ap am w : n → ℝ)
    (hw : (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am) :
    energy (Spᵀ * Sp) ap - energy (Smᵀ * Sm) am
      = w ⬝ᵥ ((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am)
        - (1 / 2) * (w ⬝ᵥ (Spᵀ * Sp - Smᵀ * Sm) *ᵥ w) := by
  have hm : Sm *ᵥ am = Sp *ᵥ w + Sm *ᵥ w - Sp *ᵥ ap := by
    rw [add_mulVec] at hw; rw [hw]; abel
  simp only [energy, sub_mulVec, dotProduct_sub, gram_dot, hm, add_dotProduct, dotProduct_add,
    sub_dotProduct]
  rw [dotProduct_comm (Sm *ᵥ w) (Sp *ᵥ w), dotProduct_comm (Sp *ᵥ ap) (Sp *ᵥ w),
    dotProduct_comm (Sp *ᵥ ap) (Sm *ᵥ w)]
  ring

section Sqrt

open scoped MatrixOrder

variable [DecidableEq n]

/-- 定理 2 (b)：対称半正定値の行列は、対称半正定値の平方根を持つ。 -/
theorem exists_psd_sqrt (M : Matrix n n ℝ) (hM : M.PosSemidef) :
    ∃ S : Matrix n n ℝ, S.PosSemidef ∧ Sᵀ * S = M := by
  have h0 : (0 : Matrix n n ℝ) ≤ M := nonneg_iff_posSemidef.mpr hM
  have hS : (CFC.sqrt M).PosSemidef := nonneg_iff_posSemidef.mp (CFC.sqrt_nonneg M)
  refine ⟨CFC.sqrt M, hS, ?_⟩
  have ht : (CFC.sqrt M)ᵀ = CFC.sqrt M := by
    have := hS.isHermitian.eq
    rwa [conjTranspose_eq_transpose_of_trivial] at this
  rw [ht]
  exact CFC.sqrt_mul_sqrt_self M h0

end Sqrt

/-- 定理 2 (c)：因子が対称半正定値なら、中間の速度 `w` が在る。 -/
theorem exists_mid_velocity [DecidableEq n] (Sp Sm : Matrix n n ℝ) (hp : Sp.PosSemidef)
    (hm : Sm.PosSemidef) (ap am : n → ℝ) :
    ∃ w : n → ℝ, (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am := by
  set T := toEuclideanLin (Sp + Sm) with hT
  have hsym : T.IsSymmetric := isSymmetric_toEuclideanLin_iff.mpr (hp.add hm).isHermitian
  have htp : Spᵀ = Sp := by
    simpa [conjTranspose_eq_transpose_of_trivial] using hp.isHermitian.eq
  have htm : Smᵀ = Sm := by
    simpa [conjTranspose_eq_transpose_of_trivial] using hm.isHermitian.eq
  have hb : WithLp.toLp 2 (Sp *ᵥ ap + Sm *ᵥ am) ∈ LinearMap.range T := by
    rw [← Submodule.orthogonal_orthogonal (LinearMap.range T), hsym.orthogonal_range]
    rw [Submodule.mem_orthogonal]
    intro z hz
    have hz' : (Sp + Sm) *ᵥ z.ofLp = 0 := by
      have := congrArg WithLp.ofLp (LinearMap.mem_ker.mp hz)
      rw [add_mulVec]
      simpa [hT, toLpLin_apply] using this
    have hq : z.ofLp ⬝ᵥ Sp *ᵥ z.ofLp + z.ofLp ⬝ᵥ Sm *ᵥ z.ofLp = 0 := by
      rw [← dotProduct_add, ← add_mulVec, hz', dotProduct_zero]
    have h1 := hp.dotProduct_mulVec_nonneg z.ofLp
    have h2 := hm.dotProduct_mulVec_nonneg z.ofLp
    simp only [star_trivial] at h1 h2
    have zp : Sp *ᵥ z.ofLp = 0 := hp.dotProduct_mulVec_zero_iff.mp (by
      simp only [star_trivial]; linarith)
    have zm : Sm *ᵥ z.ofLp = 0 := hm.dotProduct_mulVec_zero_iff.mp (by
      simp only [star_trivial]; linarith)
    have key : ∀ (S : Matrix n n ℝ), Sᵀ = S → S *ᵥ z.ofLp = 0 → ∀ a, (S *ᵥ a) ⬝ᵥ z.ofLp = 0 := by
      intro S hS hz0 a
      rw [dotProduct_comm, dotProduct_mulVec, ← mulVec_transpose, hS, hz0, zero_dotProduct]
    rw [EuclideanSpace.inner_eq_star_dotProduct]
    simp only [star_trivial]
    rw [add_dotProduct, key Sp htp zp, key Sm htm zm, add_zero]
  obtain ⟨w, hw⟩ := hb
  refine ⟨w.ofLp, ?_⟩
  have := congrArg WithLp.ofLp hw
  rw [add_mulVec]
  simpa [hT, toLpLin_apply] using this

/-- 一般の因子では `w` は在るとは限らない（`S₊ = I`、`S₋ = −I`）。 -/
theorem no_mid_velocity_general_factors :
    ∃ (Sp Sm : Matrix (Fin 1) (Fin 1) ℝ) (ap am : Fin 1 → ℝ),
      ¬ ∃ w, (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am := by
  refine ⟨1, -1, fun _ => 1, fun _ => 0, ?_⟩
  rintro ⟨w, hw⟩
  have := congrFun hw 0
  rw [add_neg_cancel, zero_mulVec, one_mulVec, neg_mulVec, one_mulVec] at this
  simp at this

/-- 定理 3：固定した作用素 `A` と、関係を満たす任意の `w` についての文。 -/
theorem energy_balance (Sp Sm : Matrix r n ℝ) (A : Matrix n n ℝ) (ap am w : n → ℝ)
    (hw : (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am)
    (hmom : ((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + A *ᵥ w = 0) :
    energy (Spᵀ * Sp) ap - energy (Smᵀ * Sm) am
      = -(1 / 2) * (w ⬝ᵥ (A + Aᵀ + (Spᵀ * Sp - Smᵀ * Sm)) *ᵥ w) := by
  rw [chain_rule Sp Sm ap am w hw, eq_neg_of_add_eq_zero_left hmom]
  simp only [dotProduct_neg, add_mulVec, dotProduct_add, quad_transpose]
  ring

/-- 非線形の作用素 `𝒜` の連立の解。**解の存在は仮定で、証明していない。** -/
def IsSolution (Sp Sm : Matrix r n ℝ) (𝒜 : (n → ℝ) → (n → ℝ) → (n → ℝ) → Matrix n n ℝ)
    (ap am w : n → ℝ) : Prop :=
  (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am ∧
    ((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + 𝒜 ap am w *ᵥ w = 0

/-- 定理 3（実の解についての文）：作用素は解の所で評価する。 -/
theorem energy_balance_solution (Sp Sm : Matrix r n ℝ)
    (𝒜 : (n → ℝ) → (n → ℝ) → (n → ℝ) → Matrix n n ℝ) (ap am w : n → ℝ)
    (h : IsSolution Sp Sm 𝒜 ap am w) :
    energy (Spᵀ * Sp) ap - energy (Smᵀ * Sm) am
      = -(1 / 2) * (w ⬝ᵥ (𝒜 ap am w + (𝒜 ap am w)ᵀ + (Spᵀ * Sp - Smᵀ * Sm)) *ᵥ w) :=
  energy_balance Sp Sm _ ap am w h.1 h.2

/-- 定理 4：`A + Aᵀ + ΔM = 0` ならエネルギーは保存する。 -/
theorem energy_conserved (Sp Sm : Matrix r n ℝ) (A : Matrix n n ℝ) (ap am w : n → ℝ)
    (hw : (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am)
    (hmom : ((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + A *ᵥ w = 0)
    (hN : A + Aᵀ + (Spᵀ * Sp - Smᵀ * Sm) = 0) :
    energy (Spᵀ * Sp) ap = energy (Smᵀ * Sm) am := by
  have h := energy_balance Sp Sm A ap am w hw hmom
  rw [hN, zero_mulVec, dotProduct_zero] at h
  linarith

/-- 定理 4：`A + Aᵀ + ΔM ≽ 0` ならエネルギーは増えない。 -/
theorem energy_nonincreasing (Sp Sm : Matrix r n ℝ) (A : Matrix n n ℝ) (ap am w : n → ℝ)
    (hw : (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am)
    (hmom : ((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + A *ᵥ w = 0)
    (hN : (A + Aᵀ + (Spᵀ * Sp - Smᵀ * Sm)).PosSemidef) :
    energy (Spᵀ * Sp) ap ≤ energy (Smᵀ * Sm) am := by
  have h := energy_balance Sp Sm A ap am w hw hmom
  have hq := hN.dotProduct_mulVec_nonneg w
  rw [star_trivial] at hq
  linarith

/-- 定理 4（実の解についての文、保存）。 -/
theorem energy_conserved_solution (Sp Sm : Matrix r n ℝ)
    (𝒜 : (n → ℝ) → (n → ℝ) → (n → ℝ) → Matrix n n ℝ) (ap am w : n → ℝ)
    (h : IsSolution Sp Sm 𝒜 ap am w)
    (hN : 𝒜 ap am w + (𝒜 ap am w)ᵀ + (Spᵀ * Sp - Smᵀ * Sm) = 0) :
    energy (Spᵀ * Sp) ap = energy (Smᵀ * Sm) am :=
  energy_conserved Sp Sm _ ap am w h.1 h.2 hN

/-- 定理 4（実の解についての文、非増加）。 -/
theorem energy_nonincreasing_solution (Sp Sm : Matrix r n ℝ)
    (𝒜 : (n → ℝ) → (n → ℝ) → (n → ℝ) → Matrix n n ℝ) (ap am w : n → ℝ)
    (h : IsSolution Sp Sm 𝒜 ap am w)
    (hN : (𝒜 ap am w + (𝒜 ap am w)ᵀ + (Spᵀ * Sp - Smᵀ * Sm)).PosSemidef) :
    energy (Spᵀ * Sp) ap ≤ energy (Smᵀ * Sm) am :=
  energy_nonincreasing Sp Sm _ ap am w h.1 h.2 hN

/-- 反例（研究 #482 7947250981）：空になるセルでは、条件 `A + Aᵀ + ΔM = 0` を満たす作用素でも、解が無い。
因子 `diag(1, √2)`・`diag(0, √3)` は、`diag(1, 2)`・`diag(0, 3)` の対称半正定値の平方根。 -/
theorem no_solution_emptying_cell :
    let Sm : Matrix (Fin 2) (Fin 2) ℝ := !![1, 0; 0, √2]
    let Sp : Matrix (Fin 2) (Fin 2) ℝ := !![0, 0; 0, √3]
    let A : Matrix (Fin 2) (Fin 2) ℝ := !![1/2, 1/2; -1/2, -1/2]
    let am : Fin 2 → ℝ := ![1, 1/4]
    Smᵀ * Sm = !![1, 0; 0, 2] ∧ Spᵀ * Sp = !![0, 0; 0, 3] ∧
    A + Aᵀ + (Spᵀ * Sp - Smᵀ * Sm) = 0 ∧
    ¬ ∃ ap w : Fin 2 → ℝ, (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am ∧
      ((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + A *ᵥ w = 0 := by
  intro Sm Sp A am
  have h2 : (√2 : ℝ) * √2 = 2 := Real.mul_self_sqrt (by norm_num)
  have h3 : (√3 : ℝ) * √3 = 3 := Real.mul_self_sqrt (by norm_num)
  have hSm : Smᵀ * Sm = !![1, 0; 0, 2] := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [Sm, Matrix.mul_apply, Fin.sum_univ_two, h2]
  have hSp : Spᵀ * Sp = !![0, 0; 0, 3] := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [Sp, Matrix.mul_apply, Fin.sum_univ_two, h3]
  refine ⟨hSm, hSp, ?_, ?_⟩
  · rw [hSm, hSp]
    have hT : Aᵀ = !![1/2, -1/2; 1/2, -1/2] := by
      ext i j; fin_cases i <;> fin_cases j <;> rfl
    rw [hT]
    ext i j; fin_cases i <;> fin_cases j <;>
      norm_num [A, Matrix.add_apply, Matrix.sub_apply, Matrix.of_apply]
  · rintro ⟨ap, w, hw, hmom⟩
    rw [hSm, hSp] at hmom
    have r0 := congrFun hw 0
    have r1 := congrFun hw 1
    have m0 := congrFun hmom 0
    have m1 := congrFun hmom 1
    simp [Sm, Sp, am, mulVec, dotProduct, Fin.sum_univ_two] at r0 r1
    simp [A, am, mulVec, dotProduct, Fin.sum_univ_two, vecHead, vecTail] at m0 m1
    norm_num at m0 m1
    have w1 : w 1 = 1 := by rw [r0] at m0; linarith
    have ap1 : ap 1 = 1 / 2 := by rw [r0, w1] at m1; linarith
    rw [w1, ap1] at r1
    have p2 : (0 : ℝ) < √2 := Real.sqrt_pos.mpr (by norm_num)
    have p3 : (0 : ℝ) < √3 := Real.sqrt_pos.mpr (by norm_num)
    linarith

/-- 定理 5：拘束の部分空間 `w = Z q`。射影した運動量の式で足りる。 -/
theorem energy_conserved_subspace (Sp Sm : Matrix r n ℝ) (A : Matrix n n ℝ) (Z : Matrix n m ℝ)
    (ap am : n → ℝ) (q : m → ℝ)
    (hw : (Sp + Sm) *ᵥ (Z *ᵥ q) = Sp *ᵥ ap + Sm *ᵥ am)
    (hmom : Zᵀ *ᵥ (((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + A *ᵥ (Z *ᵥ q)) = 0)
    (hN : Zᵀ * (A + Aᵀ + (Spᵀ * Sp - Smᵀ * Sm)) * Z = 0) :
    energy (Spᵀ * Sp) ap = energy (Smᵀ * Sm) am := by
  have move : ∀ v : n → ℝ, (Z *ᵥ q) ⬝ᵥ v = q ⬝ᵥ Zᵀ *ᵥ v := by
    intro v; rw [dotProduct_mulVec, vecMul_transpose]
  have h1 : (Z *ᵥ q) ⬝ᵥ (((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + A *ᵥ (Z *ᵥ q)) = 0 := by
    rw [move, hmom, dotProduct_zero]
  have h2 : (Z *ᵥ q) ⬝ᵥ (A + Aᵀ + (Spᵀ * Sp - Smᵀ * Sm)) *ᵥ (Z *ᵥ q) = 0 := by
    rw [move, mulVec_mulVec, mulVec_mulVec, hN, zero_mulVec, dotProduct_zero]
  rw [dotProduct_add] at h1
  rw [add_mulVec, add_mulVec, dotProduct_add, dotProduct_add, quad_transpose] at h2
  have h := chain_rule Sp Sm ap am _ hw
  linarith

/-- 定理 5（必要性）：対称な `N` の 2 次形式が全ての `q` で 0 なら `N = 0`。
`N = Zᵀ (A + Aᵀ + ΔM) Z` に当てる。これは 2 次形式についての必要性で、解が全ての `q` を取る事は言わない。 -/
theorem symm_quad_zero_iff [DecidableEq m] (N : Matrix m m ℝ) (hN : Nᵀ = N) :
    (∀ q : m → ℝ, q ⬝ᵥ N *ᵥ q = 0) ↔ N = 0 := by
  constructor
  · intro h
    ext i j
    have d : ∀ k, N k k = 0 := by
      intro k
      have := h (Pi.single k 1)
      simpa [mulVec_single_one, single_one_dotProduct, col_apply] using this
    have := h (Pi.single i 1 + Pi.single j 1)
    rw [mulVec_add, add_dotProduct, dotProduct_add, dotProduct_add] at this
    simp only [mulVec_single_one, single_one_dotProduct, col_apply, d i, d j] at this
    have s : N j i = N i j := by
      have := congrFun (congrFun hN i) j
      simpa using this
    show N i j = 0
    linarith
  · rintro rfl q
    rw [zero_mulVec, dotProduct_zero]

/-- 定理 5：1 つの `w` で保存するのに、行列全体が 0 である必要は無い。 -/
theorem single_vector_not_enough :
    ∃ (N : Matrix (Fin 2) (Fin 2) ℝ) (w : Fin 2 → ℝ), Nᵀ = N ∧ w ⬝ᵥ N *ᵥ w = 0 ∧ N ≠ 0 := by
  refine ⟨!![1, 0; 0, -1], ![1, 1], ?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp
  · simp [mulVec, dotProduct, Fin.sum_univ_two]
  · intro h
    have := congrFun (congrFun h 0) 0
    simp at this

/-- 定理 6：`B w = 0` なら圧力の仕事は 0。 -/
theorem pressure_work (B : Matrix m n ℝ) (w : n → ℝ) (lam : m → ℝ) (hB : B *ᵥ w = 0) :
    w ⬝ᵥ Bᵀ *ᵥ lam = 0 := by
  rw [dotProduct_mulVec, vecMul_transpose, hB, zero_dotProduct]

/-- 定理 6 の使い道：乗数の項が在っても、エネルギーの式は変わらない。 -/
theorem energy_balance_multiplier (Sp Sm : Matrix r n ℝ) (A : Matrix n n ℝ) (B : Matrix m n ℝ)
    (ap am w : n → ℝ) (lam : m → ℝ)
    (hw : (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am)
    (hmom : ((Spᵀ * Sp) *ᵥ ap - (Smᵀ * Sm) *ᵥ am) + A *ᵥ w + Bᵀ *ᵥ lam = 0)
    (hB : B *ᵥ w = 0) :
    energy (Spᵀ * Sp) ap - energy (Smᵀ * Sm) am
      = -(1 / 2) * (w ⬝ᵥ (A + Aᵀ + (Spᵀ * Sp - Smᵀ * Sm)) *ᵥ w) := by
  have h1 := congrArg (fun v => w ⬝ᵥ v) hmom
  simp only [dotProduct_add, dotProduct_zero, pressure_work B w lam hB, add_zero] at h1
  rw [chain_rule Sp Sm ap am w hw]
  simp only [add_mulVec, dotProduct_add, quad_transpose]
  linarith

/-- 注意の反例：前後の状態が拘束を満たしても（`B a₊ = B a₋ = 0`）、中間の `w` は満たすとは限らない。 -/
theorem constraint_not_inherited :
    ∃ (Sp Sm : Matrix (Fin 2) (Fin 2) ℝ) (B : Matrix (Fin 1) (Fin 2) ℝ) (ap am w : Fin 2 → ℝ),
      Sp.PosSemidef ∧ Sm.PosSemidef ∧ (Sp + Sm) *ᵥ w = Sp *ᵥ ap + Sm *ᵥ am ∧
      B *ᵥ ap = 0 ∧ B *ᵥ am = 0 ∧ B *ᵥ w ≠ 0 := by
  refine ⟨diagonal ![1, 2], 1, !![1, -1], ![1, 1], 0, ![1/2, 2/3], ?_, PosSemidef.one, ?_, ?_, ?_, ?_⟩
  · refine PosSemidef.diagonal ?_
    intro i; fin_cases i <;> simp
  · rw [add_mulVec, one_mulVec, one_mulVec]
    ext i; fin_cases i <;> norm_num [mulVec_diagonal]
  · ext i; fin_cases i; simp [mulVec, dotProduct, Fin.sum_univ_two]
  · simp
  · intro h
    have := congrFun h 0
    norm_num [mulVec, dotProduct, Fin.sum_univ_two] at this

end CrestFormal.Chain

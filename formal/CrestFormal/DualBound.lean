import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.PosDef

/-! 研究 #685 の (10)(11)（B 7970666249、命題の形 E 7970785652）：弱い双対の上界・拘束つきの増分のノルム。 -/

namespace CrestFormal.DualBound

open Matrix
open scoped InnerProductSpace

/-- (10) `r = DF`（辺の流束の網の発散）・`‖F_f‖ ≤ Cℓ_f` ⇒ 全ての `y` で `Σ_v ⟨y_v, r_v⟩ ≤ C Σ_f ℓ_f ‖y_src − y_dst‖`。 -/
theorem weak_dual {V F E : Type*} [Fintype V] [Fintype F] [DecidableEq V] [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (src dst : F → V) (Fl : F → E) (ℓ : F → ℝ) (C : ℝ) (hF : ∀ f, ‖Fl f‖ ≤ C * ℓ f)
    (r : V → E) (hr : ∀ v, r v = ∑ f, ((if src f = v then Fl f else 0) - (if dst f = v then Fl f else 0)))
    (y : V → E) : ∑ v, ⟪y v, r v⟫_ℝ ≤ C * ∑ f, ℓ f * ‖y (src f) - y (dst f)‖ := by
  have e : ∑ v, ⟪y v, r v⟫_ℝ = ∑ f, ⟪y (src f) - y (dst f), Fl f⟫_ℝ := by
    simp only [hr, inner_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun f _ => ?_
    simp only [inner_sub_right, inner_sub_left, Finset.sum_sub_distrib, apply_ite (inner ℝ _), inner_zero_right,
      Finset.sum_ite_eq, Finset.mem_univ, if_true]
  rw [e, Finset.mul_sum]
  refine Finset.sum_le_sum fun f _ => ?_
  refine le_trans (real_inner_le_norm _ _) ?_
  have := mul_le_mul_of_nonneg_left (hF f) (norm_nonneg (y (src f) - y (dst f)))
  refine le_trans this (le_of_eq (by ring))

variable {n k m : Type*} [Fintype n] [Fintype k] [Fintype m] [DecidableEq n] [DecidableEq k] [DecidableEq m]

/-- `Zᵀr = 0 ⇔ r ∈ range Bᵀ`（`range Z = ker B`）。 -/
theorem annihilator_iff (B : Matrix m n ℝ) (Z : Matrix n k ℝ) (hZ : ∀ x, B *ᵥ x = 0 ↔ ∃ c, Z *ᵥ c = x)
    (r : n → ℝ) : Zᵀ *ᵥ r = 0 ↔ ∃ l, Bᵀ *ᵥ l = r := by
  have adj : ∀ (c : k → ℝ), r ⬝ᵥ Z *ᵥ c = (Zᵀ *ᵥ r) ⬝ᵥ c := fun c => by
    rw [dotProduct_mulVec, ← mulVec_transpose]
  constructor
  · intro h
    set T : EuclideanSpace ℝ n →ₗ[ℝ] EuclideanSpace ℝ m := toEuclideanLin B with hT
    have ad : LinearMap.adjoint T = toEuclideanLin Bᵀ := by
      rw [hT, ← toEuclideanLin_conjTranspose_eq_adjoint, conjTranspose_eq_transpose_of_trivial]
    have mem : WithLp.toLp 2 r ∈ LinearMap.range (LinearMap.adjoint T) := by
      have e : (LinearMap.range (LinearMap.adjoint T)) = (LinearMap.ker T)ᗮ := by
        rw [← LinearMap.orthogonal_ker T]
      rw [e, Submodule.mem_orthogonal]
      intro x hx
      have Bx : B *ᵥ x.ofLp = 0 := by
        have := congrArg WithLp.ofLp (LinearMap.mem_ker.mp hx)
        simpa [hT, toLpLin_apply] using this
      obtain ⟨c, hc⟩ := (hZ _).mp Bx
      rw [EuclideanSpace.inner_eq_star_dotProduct]
      simp only [star_trivial]
      rw [← hc, adj, h, zero_dotProduct]
    obtain ⟨l, hl⟩ := mem
    refine ⟨l.ofLp, ?_⟩
    rw [ad] at hl
    have := congrArg WithLp.ofLp hl
    simpa [toLpLin_apply] using this
  · rintro ⟨l, rfl⟩
    have z : ∀ c, (Zᵀ *ᵥ (Bᵀ *ᵥ l)) ⬝ᵥ c = 0 := by
      intro c
      have Bz : B *ᵥ (Z *ᵥ c) = 0 := (hZ _).mpr ⟨c, rfl⟩
      rw [← adj, mulVec_transpose, ← dotProduct_mulVec, Bz, dotProduct_zero]
    exact dotProduct_self_eq_zero.mp (z _)

/-- (11) `G = ZᵀMZ` 正定値、`Gc = Zᵀr`、`δa = Zc` ⇒ `‖δa‖²_M = (Zᵀr)ᵀ G⁻¹ (Zᵀr)`、0 になる ⇔ `r ∈ range Bᵀ`。 -/
theorem constrained_norm (B : Matrix m n ℝ) (M : Matrix n n ℝ) (Z : Matrix n k ℝ)
    (hZ : ∀ x, B *ᵥ x = 0 ↔ ∃ c, Z *ᵥ c = x) (hG : (Zᵀ * M * Z).PosDef) (r : n → ℝ) (c : k → ℝ)
    (hc : (Zᵀ * M * Z) *ᵥ c = Zᵀ *ᵥ r) :
    (Z *ᵥ c) ⬝ᵥ M *ᵥ (Z *ᵥ c) = (Zᵀ *ᵥ r) ⬝ᵥ (Zᵀ * M * Z)⁻¹ *ᵥ (Zᵀ *ᵥ r) ∧
      ((Z *ᵥ c) ⬝ᵥ M *ᵥ (Z *ᵥ c) = 0 ↔ ∃ l, Bᵀ *ᵥ l = r) := by
  set G := Zᵀ * M * Z with hGd
  have q : (Z *ᵥ c) ⬝ᵥ M *ᵥ (Z *ᵥ c) = c ⬝ᵥ G *ᵥ c := by
    rw [hGd, ← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec c Zᵀ, vecMul_transpose]
  have inv : G⁻¹ *ᵥ (Zᵀ *ᵥ r) = c := by
    rw [← hc, mulVec_mulVec, nonsing_inv_mul _ ((isUnit_iff_isUnit_det G).mp hG.isUnit), one_mulVec]
  refine ⟨?_, ?_⟩
  · rw [q, inv, hc, dotProduct_comm]
  · rw [q, ← annihilator_iff B Z hZ r]
    constructor
    · intro h
      have : c = 0 := by
        by_contra h0
        have := hG.dotProduct_mulVec_pos h0
        rw [star_trivial, h] at this
        exact lt_irrefl _ this
      rw [← hc, this, mulVec_zero]
    · intro h
      have : c = 0 := by rw [← inv, h, mulVec_zero]
      rw [this, zero_dotProduct]

end CrestFormal.DualBound

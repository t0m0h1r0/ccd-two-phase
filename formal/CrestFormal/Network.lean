import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.PiL2

/-! 研究 #685 A13 の (12)〜(15)（B 7959111337）：面の流束の網。面 `e` は `src e` から `dst e` へ向く。 -/

namespace CrestFormal.Network

open Finset

variable {V Ed : Type*} [Fintype V] [Fintype Ed] [DecidableEq V]
variable {M : Type*} [NormedAddCommGroup M] [NormedSpace ℝ M]

/-- 頂点の出入りの和 `(DF)_v`。 -/
def div (src dst : Ed → V) (F : Ed → M) (v : V) : M :=
  ∑ e, ((if src e = v then F e else 0) - (if dst e = v then F e else 0))

/-- 集合 `S` の和は、集合の内と外をまたぐ面だけ。 -/
theorem sum_div (src dst : Ed → V) (F : Ed → M) (S : Finset V) :
    ∑ v ∈ S, div src dst F v
      = ∑ e, ((if src e ∈ S then F e else 0) - (if dst e ∈ S then F e else 0)) := by
  simp only [div]
  rw [Finset.sum_comm]
  refine sum_congr rfl fun e _ => ?_
  rw [sum_sub_distrib, sum_ite_eq, sum_ite_eq]

/-- `S` の縁の面（片方の端だけが `S`）。 -/
def boundary (src dst : Ed → V) (S : Finset V) : Finset Ed :=
  univ.filter fun e => ¬ (src e ∈ S ↔ dst e ∈ S)

/-- (13) 切り口の条件は必要（ベクトルの値・どのノルムでも）：`‖F_e‖ ≤ C ℓ_e` なら
`‖Σ_{v∈S} (DF)_v‖ ≤ C Σ_{e∈∂S} ℓ_e`。 -/
theorem cut_necessary (src dst : Ed → V) (F : Ed → M) (ℓ : Ed → ℝ) (C : ℝ)
    (hF : ∀ e, ‖F e‖ ≤ C * ℓ e) (S : Finset V) :
    ‖∑ v ∈ S, div src dst F v‖ ≤ C * ∑ e ∈ boundary src dst S, ℓ e := by
  have e1 : ∑ v ∈ S, div src dst F v
      = ∑ e ∈ boundary src dst S, ((if src e ∈ S then F e else 0) - (if dst e ∈ S then F e else 0)) := by
    rw [sum_div, boundary, sum_filter]
    refine sum_congr rfl fun e _ => ?_
    by_cases h : (src e ∈ S ↔ dst e ∈ S)
    · rw [if_neg (not_not_intro h)]
      by_cases hs : src e ∈ S
      · rw [if_pos hs, if_pos (h.mp hs), sub_self]
      · rw [if_neg hs, if_neg (mt h.mpr hs), sub_self]
    · rw [if_pos h]
  rw [e1, mul_sum]
  refine le_trans (norm_sum_le _ _) (sum_le_sum fun e he => ?_)
  have h : ¬ (src e ∈ S ↔ dst e ∈ S) := (mem_filter.mp he).2
  by_cases hs : src e ∈ S
  · have hd : dst e ∉ S := fun hd => h ⟨fun _ => hd, fun _ => hs⟩
    rw [if_pos hs, if_neg hd, sub_zero]; exact hF e
  · have hd : dst e ∈ S := by
      by_contra hd
      exact h ⟨fun x => absurd x hs, fun x => absurd x hd⟩
    rw [if_neg hs, if_pos hd, zero_sub, norm_neg]; exact hF e

/-- (14) `C` の下界：どの集合 `S`（小さい面だけで切れる物を含む）でも `‖Σ_S r‖ / Σ_{∂S} ℓ ≤ C`。 -/
theorem cut_lower_bound (src dst : Ed → V) (F : Ed → M) (ℓ : Ed → ℝ) (C : ℝ)
    (hF : ∀ e, ‖F e‖ ≤ C * ℓ e) (S : Finset V) (hS : 0 < ∑ e ∈ boundary src dst S, ℓ e) :
    ‖∑ v ∈ S, div src dst F v‖ / (∑ e ∈ boundary src dst S, ℓ e) ≤ C := by
  rw [div_le_iff₀ hS]
  exact cut_necessary src dst F ℓ C hF S

/-- (12) つながった閉じたグラフでは、`DF = r` が解ける ⇔ `Σ r = 0`。 -/
theorem solvable_iff [DecidableEq Ed] (src dst : Ed → V)
    (conn : ∀ φ : V → ℝ, (∀ e, φ (src e) = φ (dst e)) → ∀ v w, φ v = φ w) (r : V → ℝ) :
    (∃ F : Ed → ℝ, div src dst F = r) ↔ ∑ v, r v = 0 := by
  constructor
  · rintro ⟨F, rfl⟩
    rw [sum_div]
    simp
  · intro hr
    let D : EuclideanSpace ℝ Ed →ₗ[ℝ] EuclideanSpace ℝ V :=
      { toFun := fun F => WithLp.toLp 2 (div src dst F.ofLp)
        map_add' := fun a b => by
          ext v
          simp only [PiLp.add_apply, div]
          rw [← sum_add_distrib]
          refine sum_congr rfl fun e _ => ?_
          split_ifs <;> simp <;> ring
        map_smul' := fun t a => by
          ext v
          simp only [PiLp.smul_apply, div, RingHom.id_apply, smul_eq_mul, mul_sum]
          refine sum_congr rfl fun e _ => ?_
          split_ifs <;> simp <;> ring }
    have hmem : WithLp.toLp 2 r ∈ LinearMap.range D := by
      rw [← Submodule.orthogonal_orthogonal (LinearMap.range D), Submodule.mem_orthogonal]
      intro z hz
      have hz' : ∀ e, z.ofLp (src e) = z.ofLp (dst e) := by
        intro e
        have h := (Submodule.mem_orthogonal _ _).mp hz (D (EuclideanSpace.single e 1))
          (LinearMap.mem_range_self _ _)
        have hd : div src dst (Pi.single e (1 : ℝ)) = Pi.single (src e) 1 - Pi.single (dst e) 1 := by
          funext v
          simp only [div, Pi.sub_apply]
          rw [sum_eq_single e]
          · simp [Pi.single_apply, eq_comm]
          · intro b _ hb; simp [hb]
          · simp
        have : D (EuclideanSpace.single e 1)
            = EuclideanSpace.single (src e) 1 - EuclideanSpace.single (dst e) 1 := by
          ext v
          have := congrFun hd v
          simp only [Pi.sub_apply, Pi.single_apply] at this
          simpa [D, EuclideanSpace.single, Pi.single_apply] using this
        rw [this, inner_sub_left, EuclideanSpace.inner_single_left, EuclideanSpace.inner_single_left] at h
        simp at h
        linarith
      by_cases hV : Nonempty V
      · obtain ⟨v0⟩ := hV
        have c : ∀ v, z.ofLp v = z.ofLp v0 := fun v => conn _ hz' v v0
        rw [EuclideanSpace.inner_eq_star_dotProduct]
        simp only [star_trivial, dotProduct, c, ← sum_mul, hr, zero_mul]
      · rw [EuclideanSpace.inner_eq_star_dotProduct]
        have : IsEmpty V := not_nonempty_iff.mp hV
        simp [dotProduct]
    obtain ⟨F, hF⟩ := hmem
    exact ⟨F.ofLp, congrArg WithLp.ofLp hF⟩

/-! ### (15) ベクトルの値（ユークリッドのノルム）では、切り口の条件は十分でない。三角形、`ℓ = 1`。 -/

/-- 120° ずつの 3 つの単位の向き。 -/
noncomputable def u : Fin 3 → EuclideanSpace ℝ (Fin 2) :=
  ![!₂[1, 0], !₂[-(1 / 2), √3 / 2], !₂[-(1 / 2), -(√3 / 2)]]

def s3 : Fin 3 → Fin 3 := ![0, 1, 2]
def d3 : Fin 3 → Fin 3 := ![1, 2, 0]

theorem u_sum : u 0 + u 1 + u 2 = 0 := by
  ext i; fin_cases i <;> simp [u] <;> ring

theorem u_norm (i : Fin 3) : ‖u i‖ = 1 := by
  have h3 : (√3 : ℝ) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h : ‖u i‖ ^ 2 = 1 := by
    rw [EuclideanSpace.norm_sq_eq]
    fin_cases i <;> simp [u, Fin.sum_univ_two, div_pow, h3] <;> norm_num
  have := norm_nonneg (u i)
  nlinarith

theorem u_diff_norm (e : Fin 3) : ‖u (s3 e) - u (d3 e)‖ = √3 := by
  have h3 : (√3 : ℝ) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h : ‖u (s3 e) - u (d3 e)‖ ^ 2 = 3 := by
    rw [EuclideanSpace.norm_sq_eq]
    fin_cases e <;> simp [u, s3, d3, Fin.sum_univ_two] <;> ring_nf <;> rw [h3] <;> norm_num
  rw [← h, Real.sqrt_sq (norm_nonneg _)]

theorem div3 (F : Fin 3 → EuclideanSpace ℝ (Fin 2)) :
    div s3 d3 F 0 = F 0 - F 2 ∧ div s3 d3 F 1 = F 1 - F 0 ∧ div s3 d3 F 2 = F 2 - F 1 := by
  refine ⟨?_, ?_, ?_⟩ <;> simp [div, s3, d3, Fin.sum_univ_three] <;> abel

/-- 最大のノルムは `2/√3` 以上（`> 1`）：`DF = 2u` なら、どれかの面で `‖F_e‖ ≥ 2/√3`。 -/
theorem vector_lower_bound (F : Fin 3 → EuclideanSpace ℝ (Fin 2)) (C : ℝ) (hF : ∀ e, ‖F e‖ ≤ C)
    (hr : ∀ v, div s3 d3 F v = (2 : ℝ) • u v) : 2 / √3 ≤ C := by
  have h3 : (0 : ℝ) < √3 := Real.sqrt_pos.mpr (by norm_num)
  have key : ∑ e, inner ℝ (F e) (u (s3 e) - u (d3 e)) = ∑ v, inner ℝ (div s3 d3 F v) (u v) := by
    obtain ⟨a, b, c⟩ := div3 F
    have sv : s3 0 = 0 ∧ s3 1 = 1 ∧ s3 2 = 2 ∧ d3 0 = 1 ∧ d3 1 = 2 ∧ d3 2 = 0 := by decide
    obtain ⟨s0, s1, s2, t0, t1, t2⟩ := sv
    simp only [Fin.sum_univ_three, a, b, c, s0, s1, s2, t0, t1, t2, inner_sub_left, inner_sub_right]
    ring
  have lhs : ∑ v, inner ℝ (div s3 d3 F v) (u v) = 6 := by
    have : ∀ v, inner ℝ (div s3 d3 F v) (u v) = (2 : ℝ) := by
      intro v
      rw [hr v, real_inner_smul_left, real_inner_self_eq_norm_sq, u_norm]; norm_num
    simp only [this]
    simp; norm_num
  have rhs : ∑ e, inner ℝ (F e) (u (s3 e) - u (d3 e)) ≤ 3 * (C * √3) := by
    have : ∀ e, inner ℝ (F e) (u (s3 e) - u (d3 e)) ≤ C * √3 := by
      intro e
      refine le_trans (real_inner_le_norm _ _) ?_
      rw [u_diff_norm]
      exact mul_le_mul_of_nonneg_right (hF e) h3.le
    refine le_trans (sum_le_sum fun e _ => this e) ?_
    simp
  rw [key, lhs] at rhs
  rw [div_le_iff₀ h3]
  linarith

/-- その下界は達し、切り口の条件は `C = 1` で全ての `S` について成る。 -/
theorem vector_counterexample :
    (∀ S : Finset (Fin 3), ‖∑ v ∈ S, (2 : ℝ) • u v‖ ≤ 1 * ∑ _e ∈ boundary s3 d3 S, (1 : ℝ)) ∧
      (∃ F : Fin 3 → EuclideanSpace ℝ (Fin 2), ∀ v, div s3 d3 F v = (2 : ℝ) • u v) ∧
      ¬ ∃ F : Fin 3 → EuclideanSpace ℝ (Fin 2), (∀ v, div s3 d3 F v = (2 : ℝ) • u v) ∧ ∀ e, ‖F e‖ ≤ 1 := by
  refine ⟨?_, ?_, ?_⟩
  · intro S
    have hs := u_sum
    have n2 : ∀ i, ‖(2 : ℝ) • u i‖ = 2 := by
      intro i; rw [norm_smul, u_norm]; norm_num
    have pair : ∀ a b c : Fin 3, u a + u b + u c = 0 → ‖(2 : ℝ) • u a + (2 : ℝ) • u b‖ = 2 := by
      intro a b c h
      have : (2 : ℝ) • u a + (2 : ℝ) • u b = -((2 : ℝ) • u c) := by
        rw [eq_neg_iff_add_eq_zero, ← smul_add, ← smul_add, h, smul_zero]
      rw [this, norm_neg, n2]
    have cases : S = ∅ ∨ S = {0} ∨ S = {1} ∨ S = {2} ∨ S = {0, 1} ∨ S = {0, 2} ∨ S = {1, 2} ∨
        S = {0, 1, 2} := by
      revert S; decide
    have b1 : ∀ v : Fin 3, (boundary s3 d3 {v}).card = 2 := by decide
    have b2 : (boundary s3 d3 {0, 1}).card = 2 ∧ (boundary s3 d3 {0, 2}).card = 2 ∧
        (boundary s3 d3 {1, 2}).card = 2 := by decide
    have b3 : (boundary s3 d3 {0, 1, 2}).card = 0 ∧ (boundary s3 d3 ∅).card = 0 := by decide
    rw [one_mul, sum_const, nsmul_one]
    rcases cases with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
    · simp [b3.2]
    · rw [sum_singleton, n2, b1]; norm_num
    · rw [sum_singleton, n2, b1]; norm_num
    · rw [sum_singleton, n2, b1]; norm_num
    · rw [sum_pair (by decide), pair 0 1 2 hs, b2.1]; norm_num
    · rw [sum_pair (by decide), pair 0 2 1 (by rw [← hs]; abel), b2.2.1]; norm_num
    · rw [sum_pair (by decide), pair 1 2 0 (by rw [← hs]; abel), b2.2.2]; norm_num
    · have : ∑ v ∈ ({0, 1, 2} : Finset (Fin 3)), (2 : ℝ) • u v = 0 := by
        rw [sum_insert (by decide), sum_pair (by decide), ← smul_add, ← smul_add, ← add_assoc, hs,
          smul_zero]
      rw [this, norm_zero, b3.1]; norm_num
  · refine ⟨fun e => (2 / 3 : ℝ) • (u (s3 e) - u (d3 e)), fun v => ?_⟩
    have hs : u 2 = -(u 0 + u 1) := by
      rw [eq_neg_iff_add_eq_zero, add_comm]; exact u_sum
    obtain ⟨a, b, c⟩ := div3 (fun e => (2 / 3 : ℝ) • (u (s3 e) - u (d3 e)))
    fin_cases v
    · show div s3 d3 _ 0 = _
      rw [a]
      show (2 / 3 : ℝ) • (u 0 - u 1) - (2 / 3 : ℝ) • (u 2 - u 0) = (2 : ℝ) • u 0
      rw [hs]; module_nf
    · show div s3 d3 _ 1 = _
      rw [b]
      show (2 / 3 : ℝ) • (u 1 - u 2) - (2 / 3 : ℝ) • (u 0 - u 1) = (2 : ℝ) • u 1
      rw [hs]; module_nf
    · show div s3 d3 _ 2 = _
      rw [c]
      show (2 / 3 : ℝ) • (u 2 - u 0) - (2 / 3 : ℝ) • (u 1 - u 2) = (2 : ℝ) • u 2
      rw [hs]; module_nf
  · rintro ⟨F, hr, hF⟩
    have h := vector_lower_bound F 1 hF hr
    have h3 : (0 : ℝ) < √3 := Real.sqrt_pos.mpr (by norm_num)
    have : √3 < 2 := by
      rw [Real.sqrt_lt' (by norm_num)]; norm_num
    rw [div_le_iff₀ h3] at h
    linarith

end CrestFormal.Network

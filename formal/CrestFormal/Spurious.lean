import CrestFormal.Projection
import Mathlib.Analysis.InnerProductSpace.Adjoint

/-! 研究 #685 A14・A12・A11 の (1)〜(11)（B 7959111337）。 -/

namespace CrestFormal.Spurious

open scoped RealInnerProductSpace
open Submodule

/-! ### A14 -/

section Two

variable {HL HH : Type*} [NormedAddCommGroup HL] [InnerProductSpace ℝ HL]
  [NormedAddCommGroup HH] [InnerProductSpace ℝ HH]

/-- (1) 2 相の上界：試す集合 `V` で `ρ_L⟪u_L,v_L⟫ + ρ_H⟪u_H,v_H⟫ = ℓ v`、`|ℓ v| ≤ D_L‖v_L‖ + D_H‖v_H‖`
なら、`ρ` のノルムと軽い相の大きさが下の式で押さえられる（`u ∈ V`。格子の量は入らない）。 -/
theorem two_phase_bound (V : Set (HL × HH)) (ℓ : HL × HH → ℝ) (u : HL × HH) (hu : u ∈ V)
    (ρL ρH DL DH : ℝ) (hL : 0 < ρL) (hH : 0 < ρH)
    (heq : ∀ v ∈ V, ρL * ⟪u.1, v.1⟫ + ρH * ⟪u.2, v.2⟫ = ℓ v)
    (hb : ∀ v ∈ V, |ℓ v| ≤ DL * ‖v.1‖ + DH * ‖v.2‖) :
    ρL * ‖u.1‖ ^ 2 + ρH * ‖u.2‖ ^ 2 ≤ DL ^ 2 / ρL + DH ^ 2 / ρH ∧
      ‖u.1‖ ^ 2 ≤ (DL ^ 2 / ρL + DH ^ 2 / ρH) / ρL := by
  set a := ‖u.1‖ with ha
  set b := ‖u.2‖ with hbb
  set X := ρL * a ^ 2 + ρH * b ^ 2 with hX
  set K := DL ^ 2 / ρL + DH ^ 2 / ρH with hK
  have hXl : X ≤ DL * a + DH * b := by
    have e := heq u hu
    rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at e
    have := le_trans (le_abs_self _) (hb u hu)
    rw [← e] at this
    exact this
  have hX0 : 0 ≤ X := by positivity
  have hK0 : 0 ≤ K := by positivity
  have cs : (DL * a + DH * b) ^ 2 ≤ K * X := by
    have e : K * X - (DL * a + DH * b) ^ 2 = (DL * ρH * b - DH * ρL * a) ^ 2 / (ρL * ρH) := by
      rw [hK, hX]; field_simp; ring
    have : 0 ≤ (DL * ρH * b - DH * ρL * a) ^ 2 / (ρL * ρH) := by positivity
    linarith
  have hXK : X ≤ K := by
    have h2 : X ^ 2 ≤ K * X := le_trans (pow_le_pow_left₀ hX0 hXl 2) cs
    rcases hX0.lt_or_eq with h | h
    · rw [sq] at h2; exact le_of_mul_le_mul_right h2 h
    · rw [← h]; exact hK0
  refine ⟨hXK, ?_⟩
  rw [le_div_iff₀ hL, mul_comm]
  have : 0 ≤ ρH * b ^ 2 := by positivity
  linarith [hX ▸ hXK]

/-- (3) 軽い相の下界：軽い相だけの試し `w`（`w_H = 0`）が `V` に在れば `‖u_L‖ ≥ |ℓ w| / (ρ_L‖w_L‖)`。 -/
theorem light_lower_bound (V : Set (HL × HH)) (ℓ : HL × HH → ℝ) (u : HL × HH) (ρL ρH : ℝ) (hL : 0 < ρL)
    (heq : ∀ v ∈ V, ρL * ⟪u.1, v.1⟫ + ρH * ⟪u.2, v.2⟫ = ℓ v) (w : HL) (hw : (w, (0 : HH)) ∈ V)
    (hw0 : w ≠ 0) : |ℓ (w, 0)| / (ρL * ‖w‖) ≤ ‖u.1‖ := by
  have e := heq _ hw
  simp only [inner_zero_right, mul_zero, add_zero] at e
  rw [div_le_iff₀ (mul_pos hL (norm_pos_iff.mpr hw0)), ← e, abs_mul, abs_of_pos hL]
  calc ρL * |⟪u.1, w⟫| ≤ ρL * (‖u.1‖ * ‖w‖) := mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) hL.le
    _ = ‖u.1‖ * (ρL * ‖w‖) := by ring

/-- (3) 反例：`ρ_L → 0` で軽い相の大きさは有界でない（1 次元の例、解は `u = 1/ρ_L`）。 -/
theorem light_unbounded : ∀ M : ℝ, ∃ ρL u : ℝ, 0 < ρL ∧ (∀ v : ℝ, ρL * ⟪u, v⟫ = v) ∧ M < ‖u‖ := by
  intro M
  have hp : (0 : ℝ) < |M| + 1 := by positivity
  refine ⟨(|M| + 1)⁻¹, |M| + 1, inv_pos.mpr hp, fun v => ?_, ?_⟩
  · have : ⟪(|M| + 1), v⟫ = v * (|M| + 1) := rfl
    rw [this]; field_simp
  · rw [Real.norm_of_nonneg hp.le]
    linarith [le_abs_self M]

/-- (3) 結びの在る例（`H` 側も動く）：`V = {(v_L, h) : v_L の第 1 成分 = h}`、荷重は `v_L` の第 2 成分。
解は `u = ((0, 1/ρ_L), 0)` で、`ρ_L → 0` で有界でない。 -/
theorem coupled_unbounded : ∀ M : ℝ, ∃ (ρL a b h : ℝ), 0 < ρL ∧ a = h ∧
    (∀ v1 v2 k : ℝ, v1 = k → ρL * (a * v1 + b * v2) + 1 * (h * k) = v2) ∧ M < b := by
  intro M
  have hp : (0 : ℝ) < |M| + 1 := by positivity
  refine ⟨(|M| + 1)⁻¹, 0, |M| + 1, 0, inv_pos.mpr hp, rfl, fun v1 v2 k _ => ?_, ?_⟩
  · field_simp; ring
  · linarith [le_abs_self M]

end Two

section Image

variable {X Λ : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]
  [NormedAddCommGroup Λ] [InnerProductSpace ℝ Λ] [FiniteDimensional ℝ Λ]

/-- (2) `V = ker C` の上の解 `u`（`⟪u,v⟫ = ⟪f,v⟫`）は、`f ∈ range Cᵀ` の時、かつその時に限り 0。 -/
theorem spurious_zero_iff (C : X →ₗ[ℝ] Λ) (f u : X) (hu : u ∈ LinearMap.ker C)
    (h : ∀ v ∈ LinearMap.ker C, ⟪u, v⟫ = ⟪f, v⟫) : u = 0 ↔ f ∈ LinearMap.range C.adjoint := by
  have hperp : (LinearMap.ker C)ᗮ = LinearMap.range C.adjoint := by
    have h' := LinearMap.orthogonal_range C.adjoint
    rw [LinearMap.adjoint_adjoint] at h'
    rw [← h', orthogonal_orthogonal]
  rw [← hperp, mem_orthogonal]
  constructor
  · intro h0 v hv
    rw [real_inner_comm, ← h v hv, h0, inner_zero_left]
  · intro hf
    have := h u hu
    rw [real_inner_comm u f, hf u hu] at this
    exact inner_self_eq_zero.mp this

end Image

section Midpoint

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- 中点の 1 歩 `y₁ − y₀ + τ A ((y₀+y₁)/2) = τ g` の大きさの伸びは `τ‖g‖` 以下（`A` は単調、`τ ≥ 0`）。 -/
theorem midpoint_step_growth (A : E →ₗ[ℝ] E) (hA : ∀ x, 0 ≤ ⟪A x, x⟫) (τ : ℝ) (hτ : 0 ≤ τ)
    (y0 y1 g : E) (h : y1 - y0 + τ • A ((1 / 2 : ℝ) • (y0 + y1)) = τ • g) :
    ‖y1‖ ≤ ‖y0‖ + τ * ‖g‖ := by
  set m := (1 / 2 : ℝ) • (y0 + y1) with hm
  have hd : y1 - y0 = τ • g - τ • A m := eq_sub_of_add_eq h
  have e : ‖y1‖ ^ 2 - ‖y0‖ ^ 2 = 2 * ⟪y1 - y0, m⟫ := by
    rw [hm, real_inner_smul_right, inner_sub_left, inner_add_right, inner_add_right,
      real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, real_inner_comm y1 y0]
    ring
  have b : ⟪y1 - y0, m⟫ ≤ τ * (‖g‖ * ‖m‖) := by
    rw [hd, inner_sub_left, real_inner_smul_left, real_inner_smul_left]
    have h1 := mul_le_mul_of_nonneg_left (real_inner_le_norm g m) hτ
    have h2 := mul_nonneg hτ (hA m)
    linarith
  have mn : ‖m‖ ≤ (‖y0‖ + ‖y1‖) / 2 := by
    rw [hm, norm_smul, Real.norm_of_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 2)]
    have := norm_add_le y0 y1
    linarith
  have key : (‖y1‖ - ‖y0‖) * (‖y1‖ + ‖y0‖) ≤ (τ * ‖g‖) * (‖y1‖ + ‖y0‖) := by
    have := mul_le_mul_of_nonneg_left mn (mul_nonneg hτ (norm_nonneg g))
    nlinarith
  rcases (add_nonneg (norm_nonneg y1) (norm_nonneg y0)).lt_or_eq with hs | hs
  · have := le_of_mul_le_mul_right key hs
    linarith
  · have : ‖y1‖ = 0 := by linarith [norm_nonneg y0, norm_nonneg y1]
    rw [this]
    positivity

/-- (4) 固定の空間・一定の力・初めが 0 の中点の歩：`‖yₙ‖ ≤ n τ‖g‖`、定常の解 `A S = g` が在れば
`‖yₙ‖ ≤ 2‖S‖`。**解の列の存在は仮定。** -/
theorem midpoint_bounds (A : E →ₗ[ℝ] E) (hA : ∀ x, 0 ≤ ⟪A x, x⟫) (τ : ℝ) (hτ : 0 ≤ τ) (g : E)
    (y : ℕ → E) (h0 : y 0 = 0)
    (hstep : ∀ n, y (n + 1) - y n + τ • A ((1 / 2 : ℝ) • (y n + y (n + 1))) = τ • g) (n : ℕ) :
    ‖y n‖ ≤ n * (τ * ‖g‖) ∧ ∀ S : E, A S = g → ‖y n‖ ≤ 2 * ‖S‖ := by
  constructor
  · induction n with
    | zero => simp [h0]
    | succ k ih =>
      have := midpoint_step_growth A hA τ hτ (y k) (y (k + 1)) g (hstep k)
      push_cast
      linarith
  · intro S hS
    have hz : ∀ k, ‖y k - S‖ ≤ ‖S‖ := by
      intro k
      induction k with
      | zero => simp [h0]
      | succ k ih =>
        have hs : (y (k + 1) - S) - (y k - S) + τ • A ((1 / 2 : ℝ) • ((y k - S) + (y (k + 1) - S)))
            = τ • (0 : E) := by
          have e : (1 / 2 : ℝ) • ((y k - S) + (y (k + 1) - S))
              = (1 / 2 : ℝ) • (y k + y (k + 1)) - S := by
            module_nf
          have e2 : (y (k + 1) - S) - (y k - S) = y (k + 1) - y k := by abel
          rw [e, e2, map_sub, hS, smul_sub, smul_zero, add_sub_assoc', hstep k, sub_self]
        have := midpoint_step_growth A hA τ hτ (y k - S) (y (k + 1) - S) 0 hs
        rw [norm_zero, mul_zero, add_zero] at this
        exact le_trans this ih
    have := norm_le_norm_add_norm_sub' (y n) S
    have := hz n
    linarith

/-- (4) 段の値の式：`(I + τA/2) R = I − τA/2` を満たす `R` について、`yₙ = S − Rⁿ S`
（`I + τA/2` が単射の時）。 -/
theorem midpoint_value (A R : E →ₗ[ℝ] E) (τ : ℝ) (g S : E) (hS : A S = g)
    (hR : ∀ x, R x + (τ / 2) • A (R x) = x - (τ / 2) • A x)
    (hinj : Function.Injective fun x => x + (τ / 2) • A x)
    (y : ℕ → E) (h0 : y 0 = 0)
    (hstep : ∀ n, y (n + 1) - y n + τ • A ((1 / 2 : ℝ) • (y n + y (n + 1))) = τ • g) (n : ℕ) :
    y n = S - (R ^ n) S := by
  have hz : ∀ k, y k - S = (R ^ k) (-S) := by
    intro k
    induction k with
    | zero => simp [h0]
    | succ k ih =>
      have key : y (k + 1) - S = R (y k - S) := by
        apply hinj
        show (y (k + 1) - S) + (τ / 2) • A (y (k + 1) - S) = R (y k - S) + (τ / 2) • A (R (y k - S))
        rw [hR]
        have h := hstep k
        rw [map_smul, map_add, smul_smul] at h
        rw [map_sub, map_sub, hS, smul_sub, smul_sub]
        have e : τ • g = (τ / 2) • g + (τ / 2) • g := by rw [← add_smul, add_halves]
        have e2 : (τ * (1 / 2)) • (A (y k) + A (y (k + 1))) = (τ / 2) • A (y k) + (τ / 2) • A (y (k + 1)) := by
          rw [smul_add, mul_one_div]
        rw [e, e2] at h
        have : y (k + 1) = y k + ((τ / 2) • g + (τ / 2) • g) - ((τ / 2) • A (y k) + (τ / 2) • A (y (k + 1))) := by
          rw [← h]; abel
        conv_lhs => arg 1; rw [this]
        abel
      rw [key, ih, pow_succ', Module.End.mul_apply]
  have := hz n
  rw [map_neg] at this
  rw [sub_eq_iff_eq_add] at this
  rw [this]; abel

/-- (4) 段の値 `y_m = (yₙ + yₙ₊₁)/2`：`S − y_m` は `w + (τ/2) A w = Rⁿ S` の解 `w`。 -/
theorem midpoint_stage_value (A R : E →ₗ[ℝ] E) (τ : ℝ) (g S : E) (hS : A S = g)
    (hR : ∀ x, R x + (τ / 2) • A (R x) = x - (τ / 2) • A x)
    (hinj : Function.Injective fun x => x + (τ / 2) • A x)
    (y : ℕ → E) (h0 : y 0 = 0)
    (hstep : ∀ n, y (n + 1) - y n + τ • A ((1 / 2 : ℝ) • (y n + y (n + 1))) = τ • g) (n : ℕ) :
    let w := S - (1 / 2 : ℝ) • (y n + y (n + 1))
    w + (τ / 2) • A w = (R ^ n) S := by
  intro w
  have e1 := midpoint_value A R τ g S hS hR hinj y h0 hstep n
  have e2 := midpoint_value A R τ g S hS hR hinj y h0 hstep (n + 1)
  have hw : w = (1 / 2 : ℝ) • ((R ^ n) S + R ((R ^ n) S)) := by
    simp only [w, e1, e2, pow_succ', Module.End.mul_apply]
    module_nf
  set z := (R ^ n) S
  rw [hw, map_smul, map_add]
  have h := hR z
  have : (τ / 2) • A (R z) = z - (τ / 2) • A z - R z := by
    rw [← h]; abel
  rw [smul_comm (τ / 2) (1 / 2 : ℝ), smul_add (τ / 2), this]
  module_nf

end Midpoint

/-! ### A12 -/

section Gravity

open Matrix

variable {κ : Type*} [Fintype κ]

/-- (5) 表面張力の仕事：`c₁ = c₀ + τ k + λ d`（`k = K* y_m`）、面積の条件 `n·(c₁−c₀) = 0`、
`Π v = v − d (n·v)/(n·d)`、長さの離散の勾配 `ḡ·(c₁−c₀) = ΔL` なら、`τ ḡ·(Π k) = ΔL`。 -/
theorem surface_work (c0 c1 k d n g : κ → ℝ) (τ lam ΔL : ℝ) (hc : c1 = c0 + τ • k + lam • d)
    (hn : n ⬝ᵥ (c1 - c0) = 0) (hd : n ⬝ᵥ d ≠ 0) (hg : g ⬝ᵥ (c1 - c0) = ΔL) :
    τ * (g ⬝ᵥ (k - ((n ⬝ᵥ k) / (n ⬝ᵥ d)) • d)) = ΔL := by
  have e : c1 - c0 = τ • k + lam • d := by rw [hc]; abel
  have h1 : τ * (n ⬝ᵥ k) + lam * (n ⬝ᵥ d) = 0 := by
    rw [e, dotProduct_add, dotProduct_smul, dotProduct_smul, smul_eq_mul, smul_eq_mul] at hn
    exact hn
  have hl : lam = -(τ * (n ⬝ᵥ k)) / (n ⬝ᵥ d) := by
    rw [eq_div_iff hd]; linarith
  rw [← hg, e, hl, dotProduct_add, dotProduct_sub, dotProduct_smul, dotProduct_smul, dotProduct_smul,
    smul_eq_mul, smul_eq_mul, smul_eq_mul]
  field_simp
  ring

/-- (6) 2 次の面積 `A(c) = cᵀQc/2 + bᵀc`（`Q` は対称）：中点の法線 `n = Q(c₀+c₁)/2 + b` が移動に直交すれば、
面積は厳密に保たれる。 -/
theorem area_exact (Q : Matrix κ κ ℝ) (hQ : Qᵀ = Q) (b c0 c1 : κ → ℝ)
    (h : (Q *ᵥ ((1 / 2 : ℝ) • (c0 + c1)) + b) ⬝ᵥ (c1 - c0) = 0) :
    (1 / 2) * (c1 ⬝ᵥ Q *ᵥ c1) + b ⬝ᵥ c1 = (1 / 2) * (c0 ⬝ᵥ Q *ᵥ c0) + b ⬝ᵥ c0 := by
  have s : (Q *ᵥ c0) ⬝ᵥ c1 = (Q *ᵥ c1) ⬝ᵥ c0 := by
    rw [dotProduct_comm, dotProduct_mulVec, ← mulVec_transpose, hQ]
  simp only [mulVec_smul, mulVec_add, add_dotProduct, smul_dotProduct, dotProduct_sub, smul_eq_mul] at h
  rw [s] at h
  rw [dotProduct_comm c1, dotProduct_comm c0 (Q *ᵥ c0)]
  linarith

end Gravity

section Energy

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- (7) 全エネルギー：力の仕事が `τ⟪f, y_m⟫ = −σΔL − ΔG`（表面と重力の項が同じ写像で閉じる）なら、
(ii-M) の 1 段で `‖y‖²/2 + σL + G` は `τ a(y_m,y_m)` 以上減る。 -/
theorem total_energy (Km K1 : Submodule ℝ E) [K1.HasOrthogonalProjection] (a : E → E → ℝ)
    (τ σ L0 L1 G0 G1 : ℝ) (y0 ym f : E) (hym : ym ∈ Km)
    (heq : ∀ v ∈ Km, ⟪ym - y0, v⟫ + τ / 2 * a ym v = τ / 2 * ⟪f, v⟫)
    (hw : τ * ⟪f, ym⟫ = -(σ * (L1 - L0)) - (G1 - G0)) :
    ‖K1.starProjection ((2 : ℝ) • ym - y0)‖ ^ 2 / 2 + σ * L1 + G1
      ≤ ‖y0‖ ^ 2 / 2 + σ * L0 + G0 - τ * a ym ym := by
  have h := Projection.midpoint_energy Km K1 a τ y0 ym f hym heq
  linarith

/-- (8) 反例：力の写像 `k₁` と曲線の運びの写像 `k₂` が違うと、全エネルギー `y²/2 + g c` は増え得る。 -/
theorem energy_grows_if_maps_differ :
    ∃ g k1 k2 τ y0 ym y1 c0 c1 : ℝ, 0 < τ ∧
      ym - y0 = τ / 2 * (-(g * k1)) ∧ y1 = 2 * ym - y0 ∧ c1 = c0 + τ * k2 * ym ∧
      y0 ^ 2 / 2 + g * c0 < y1 ^ 2 / 2 + g * c1 :=
  ⟨1, 0, 1, 1, 1, 1, 1, 0, 1, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

/-- (8) の対照：2 つの写像が同じなら（`k₁ = k₂`）、この 1 歩で全エネルギーは保たれる。 -/
theorem energy_same_maps (g k τ y0 ym y1 c0 c1 : ℝ) (h1 : ym - y0 = τ / 2 * (-(g * k)))
    (h2 : y1 = 2 * ym - y0) (h3 : c1 = c0 + τ * k * ym) :
    y1 ^ 2 / 2 + g * c1 = y0 ^ 2 / 2 + g * c0 := by
  have e : ym = y0 + τ / 2 * (-(g * k)) := by linarith
  subst h2 h3 e
  ring

end Energy

/-! ### A11 -/

section Balance

open Matrix

variable {cell face : Type*} [Fintype cell] [Fintype face]

/-- (9) 任意のセルの集合の収支は、面ごとの係数（集合に入る側の接続の和）だけ：両側が集合に入る面は消える。
全部のセルの和は、面の列の和が 0（閉じた領域）なら 0。 -/
theorem set_balance (D : Matrix cell face ℝ) (F : face → ℝ) (S : Finset cell) :
    ∑ K ∈ S, (D *ᵥ F) K = ∑ f, (∑ K ∈ S, D K f) * F f ∧
      ((∀ f, ∑ K, D K f = 0) → ∑ K, (D *ᵥ F) K = 0) := by
  have e : ∀ T : Finset cell, ∑ K ∈ T, (D *ᵥ F) K = ∑ f, (∑ K ∈ T, D K f) * F f := by
    intro T
    simp only [mulVec, dotProduct]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun f _ => (Finset.sum_mul _ _ _).symm
  refine ⟨e S, fun h => ?_⟩
  rw [e Finset.univ]
  simp [h]

/-- (11) 質量の流束 `G` を共有し、運動量の流束が `U G` なら、一様な流れ `p = U m` は保たれる。 -/
theorem uniform_preserved (D : Matrix cell face ℝ) (G : face → ℝ) (U : ℝ) (m m' p p' : cell → ℝ)
    (hm : m' = m + D *ᵥ G) (hp : p' = p + D *ᵥ (U • G)) (h : p = U • m) : p' = U • m' := by
  rw [hp, hm, h, mulVec_smul, smul_add]

end Balance

section Residual

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- (10) 残差 `R` が `V` の上で 0 なら、`|R w| ≤ ‖R‖ · dist(w, V)`（`w = 1_K e`）。 -/
theorem residual_le_dist (R : E →L[ℝ] ℝ) (V : Submodule ℝ E) (h : ∀ v ∈ V, R v = 0) (w : E) :
    |R w| ≤ ‖R‖ * Metric.infDist w (V : Set E) := by
  have key : ∀ v ∈ V, |R w| ≤ ‖R‖ * dist w v := by
    intro v hv
    have e : R w = R (w - v) := by rw [map_sub, h v hv, sub_zero]
    rw [e, dist_eq_norm, ← Real.norm_eq_abs]
    exact R.le_opNorm _
  rcases (norm_nonneg R).lt_or_eq with hR | hR
  · rw [← div_le_iff₀' hR]
    rw [Metric.le_infDist ⟨0, V.zero_mem⟩]
    intro v hv
    rw [div_le_iff₀' hR]
    exact key v hv
  · have := key 0 V.zero_mem
    rw [← hR, zero_mul] at this ⊢
    exact this

end Residual

end CrestFormal.Spurious

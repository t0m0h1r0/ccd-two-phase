import CrestFormal.CcdSpace
import Mathlib.Tactic.NormNum.BigOperators
import Mathlib.Analysis.Calculus.Deriv.Mul

/-! 研究 #685 の波 2 の (2)〜(4)：`S` の基底（A4 の残り）、CCD の 2 行の厳密さと係数の一意（A5）、
周期の記号の恒等式（A6）、粘性の跳びを 1 本の連立でまたぐ反例（B12）。 -/

namespace CrestFormal.CcdFacts

open Finset

/-! ### A4：基底 `φ̃`（`h = 1`、台 `[−3, 3]`）の 6 つの 5 次の片。値は `360 φ̃`（係数が整数になる倍率）。 -/

/-- 区間 `[j−3, j−2]` の片の係数（`t = x − (j−3)` の昇べき）。 -/
def piece : Fin 6 → Fin 6 → ℤ :=
  ![![0, 0, 0, 1, 0, 3], ![4, 18, 33, 25, 15, -15], ![80, 144, 48, -50, -60, 30],
    ![192, 0, -162, -10, 90, -30], ![80, -144, 48, 65, -60, 15], ![4, -18, 33, -31, 15, -3]]

/-- 片の左端の値・傾き・2 階（係数から）。 -/
def left (j : Fin 6) : ℤ × ℤ × ℤ := (piece j 0, piece j 1, 2 * piece j 2)

/-- 片の右端（`t = 1`）の値・傾き・2 階。 -/
def right (j : Fin 6) : ℤ × ℤ × ℤ :=
  (∑ k, piece j k, ∑ k : Fin 6, (k.val : ℤ) * piece j k,
    ∑ k : Fin 6, (k.val : ℤ) * ((k.val : ℤ) - 1) * piece j k)

/-- 節点の jet は、CCD の 2 行で使う並び（`360` 倍：`(2,40,96,40,2)`・`(9,72,0,−72,−9)`・
`(33,48,−162,48,33)` の 2 倍）で、両端の外は 0。隣の片と値・傾き・2 階が一致する（`C²`）。 -/
theorem pieces_join :
    left 0 = (0, 0, 0) ∧ right 0 = (4, 18, 66) ∧ right 1 = (80, 144, 96) ∧ right 2 = (192, 0, -324) ∧
      right 3 = (80, -144, 96) ∧ right 4 = (4, -18, 66) ∧ right 5 = (0, 0, 0) ∧
      (∀ j : Fin 5, right j.castSucc = left j.succ) := by
  decide

/-- 和が 1（`360` 倍で 360）：6 つの片の和は、どの `t` でも定数。 -/
theorem partition_of_unity (k : Fin 6) : ∑ j, piece j k = if k = 0 then 360 else 0 := by
  revert k; decide

/-- `φ̃′ = τ_i − τ_{i+1}`：`τ` の片を導関数の部分和で取ると、最後の部分和（全部の和）は 0 なので、
`τ` の台は 5 区間。`dpiece j k` は片 `j` の導関数の `t^k` の係数。 -/
def dpiece (j : Fin 6) (k : Fin 5) : ℤ := (k.val + 1 : ℤ) * piece j k.succ

theorem tau_compact (k : Fin 5) : ∑ j, dpiece j k = 0 := by
  revert k; decide

/-- 1 次の再現：`Σ_i i·φ̃(t − i) = t`（`360` 倍。片 `j` は `i = 3 − j` の基底の値）。 -/
theorem linear_reproduction (k : Fin 6) :
    ∑ j : Fin 6, (3 - (j.val : ℤ)) * piece j k = if k = 1 then 360 else 0 := by
  revert k; decide

/-- `Σ_i τ_i = 1`：5 つの区間の `τ`（導関数の部分和）の和は、どの点でも 1（`360` 倍）。 -/
theorem tau_sum (k : Fin 5) :
    ∑ j : Fin 5, ∑ m ∈ Finset.Iic (j.castSucc), dpiece m k = if k = 0 then 360 else 0 := by
  revert k; decide

/-- テンソルの流れ関数 `ψ = a(x) b(y)` の速度 `(∂_yψ, −∂_xψ)` の発散は、微分できる点で 0。 -/
theorem stream_divergence (a a' b b' : ℝ → ℝ) (x y : ℝ) (ha : HasDerivAt a (a' x) x)
    (hb : HasDerivAt b (b' y) y) :
    deriv (fun t => a t * b' y) x + deriv (fun t => -(a' x * b t)) y = 0 := by
  have h1 : HasDerivAt (fun t => a t * b' y) (a' x * b' y) x := ha.mul_const _
  have h2 : HasDerivAt (fun t => -(a' x * b t)) (-(a' x * b' y)) y := by simpa using (hb.const_mul (-(a' x)))
  rw [h1.deriv, h2.deriv]
  ring

/-! ### A5：2 行の厳密さ（6 次まで）と、7 次・8 次の外れ、係数の一意。 -/

/-- 1 行目（`α, β, γ`）の残り：節点 `−h, 0, h` の値 `f`・`g = h f′`・`q = h² f″`。 -/
def res1 (α β γ : ℝ) (f g q : ℝ → ℝ) (h : ℝ) : ℝ :=
  α * (g (-h) + g h) + g 0 - β * (q h - q (-h)) - γ * (f h - f (-h))

/-- 2 行目（`b1, b, A`）の残り。 -/
def res2 (b1 b A : ℝ) (f g q : ℝ → ℝ) (h : ℝ) : ℝ :=
  b1 * (q (-h) + q h) + q 0 + b * (g h - g (-h)) - A * (f (-h) - 2 * f 0 + f h)

/-- 6 次以下の多項式（中心 0。平行移動で一般）では、2 行とも厳密（どの `h` でも）。 -/
theorem exact_to_degree_six (a : Fin 7 → ℝ) (h : ℝ) :
    let f := fun x : ℝ => ∑ k : Fin 7, a k * x ^ k.val
    let g := fun x : ℝ => h * ∑ k : Fin 7, a k * (k.val : ℝ) * x ^ (k.val - 1)
    let q := fun x : ℝ => h ^ 2 * ∑ k : Fin 7, a k * (k.val : ℝ) * ((k.val : ℝ) - 1) * x ^ (k.val - 2)
    res1 (7 / 16) (1 / 16) (15 / 16) f g q h = 0 ∧ res2 (-(1 / 8)) (9 / 8) 3 f g q h = 0 := by
  intro f g q
  constructor <;> simp [res1, res2, f, g, q, Fin.sum_univ_succ] <;> ring

/-- 1 行目は 7 次で外れる（`h = 1`、`f = x⁷`）。 -/
theorem row1_fails_at_seven :
    res1 (7 / 16) (1 / 16) (15 / 16) (fun x => x ^ 7) (fun x => 7 * x ^ 6) (fun x => 42 * x ^ 5) 1 ≠ 0 := by
  norm_num [res1]

/-- 2 行目は 7 次（奇）では厳密で、8 次で外れる。 -/
theorem row2_fails_at_eight :
    res2 (-(1 / 8)) (9 / 8) 3 (fun x => x ^ 7) (fun x => 7 * x ^ 6) (fun x => 42 * x ^ 5) 1 = 0 ∧
      res2 (-(1 / 8)) (9 / 8) 3 (fun x => x ^ 8) (fun x => 8 * x ^ 7) (fun x => 56 * x ^ 6) 1 ≠ 0 := by
  constructor <;> norm_num [res2]

/-- この形の 1 行目で、`x, x³, x⁵` に厳密なら係数は一意。 -/
theorem row1_unique (α β γ : ℝ)
    (h1 : res1 α β γ (fun x => x) (fun _ => 1) (fun _ => 0) 1 = 0)
    (h3 : res1 α β γ (fun x => x ^ 3) (fun x => 3 * x ^ 2) (fun x => 6 * x) 1 = 0)
    (h5 : res1 α β γ (fun x => x ^ 5) (fun x => 5 * x ^ 4) (fun x => 20 * x ^ 3) 1 = 0) :
    α = 7 / 16 ∧ β = 1 / 16 ∧ γ = 15 / 16 := by
  norm_num [res1] at h1 h3 h5
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-- この形の 2 行目で、`x², x⁴, x⁶` に厳密なら係数は一意（定数と 1 次は自動）。 -/
theorem row2_unique (b1 b A : ℝ)
    (h2 : res2 b1 b A (fun x => x ^ 2) (fun x => 2 * x) (fun _ => 2) 1 = 0)
    (h4 : res2 b1 b A (fun x => x ^ 4) (fun x => 4 * x ^ 3) (fun x => 12 * x ^ 2) 1 = 0)
    (h6 : res2 b1 b A (fun x => x ^ 6) (fun x => 6 * x ^ 5) (fun x => 30 * x ^ 4) 1 = 0) :
    b1 = -(1 / 8) ∧ b = 9 / 8 ∧ A = 3 := by
  norm_num [res2] at h2 h4 h6
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-! ### A6：周期の記号。`c = cos θ`、`s = sin θ`。 -/

/-- 分母 `q = 2c² + 20c + 23` は `[−1, 1]` で 5 以上。 -/
theorem symbol_denominator_ge (c : ℝ) (h1 : -1 ≤ c) : 5 ≤ 2 * c ^ 2 + 20 * c + 23 := by
  nlinarith [sq_nonneg (c + 1)]

/-- 修正波数 `κ₁ = 9s(c+4)/q`・`κ₂ = 3(1−c)(19+11c)/q` は、2 行の記号の式を満たす。 -/
theorem symbol_solves_rows (c s : ℝ) (hs : s ^ 2 = 1 - c ^ 2) (hq : 2 * c ^ 2 + 20 * c + 23 ≠ 0) :
    let κ1 := 9 * s * (c + 4) / (2 * c ^ 2 + 20 * c + 23)
    let κ2 := 3 * (1 - c) * (19 + 11 * c) / (2 * c ^ 2 + 20 * c + 23)
    (1 + 7 / 8 * c) * κ1 + s / 8 * κ2 = 15 / 8 * s ∧
      -(1 - c / 4) * κ2 - 9 / 4 * s * κ1 = -(6 * (1 - c)) := by
  intro κ1 κ2
  obtain ⟨D, hD⟩ : ∃ D, D = 2 * c ^ 2 + 20 * c + 23 := ⟨_, rfl⟩
  have h0 : D ≠ 0 := hD ▸ hq
  have e1 : κ1 * D = 9 * s * (c + 4) := by
    simp only [κ1, ← hD]; exact div_mul_cancel₀ _ h0
  have e2 : κ2 * D = 3 * (1 - c) * (19 + 11 * c) := by
    simp only [κ2, ← hD]; exact div_mul_cancel₀ _ h0
  constructor
  · apply mul_right_cancel₀ h0
    have : ((1 + 7 / 8 * c) * κ1 + s / 8 * κ2) * D
        = (1 + 7 / 8 * c) * (κ1 * D) + s / 8 * (κ2 * D) := by ring
    rw [this, e1, e2, hD]; ring
  · apply mul_right_cancel₀ h0
    have : (-(1 - c / 4) * κ2 - 9 / 4 * s * κ1) * D
        = -(1 - c / 4) * (κ2 * D) - 9 / 4 * s * (κ1 * D) := by ring
    rw [this, e1, e2, hD]
    linear_combination (-(81 : ℝ) / 4 * (c + 4)) * hs

/-- `κ₂ − κ₁² = 15(1−c)⁴/q² ≥ 0`。 -/
theorem symbol_square (c s : ℝ) (hs : s ^ 2 = 1 - c ^ 2) (hq : 2 * c ^ 2 + 20 * c + 23 ≠ 0) :
    3 * (1 - c) * (19 + 11 * c) / (2 * c ^ 2 + 20 * c + 23)
        - (9 * s * (c + 4) / (2 * c ^ 2 + 20 * c + 23)) ^ 2
      = 15 * (1 - c) ^ 4 / (2 * c ^ 2 + 20 * c + 23) ^ 2 := by
  rw [div_pow, mul_pow, mul_pow, hs]
  field_simp
  ring

/-! ### B12：粘性の跳びを 1 本の周期の連立でまたぐと、流束の形の散逸が負になる例（`n = 4`、比 100）。 -/

/-- 2 行目の面の流束（`h = 1`）：`ĝ = 4Δu − (3/2)(g_i + g_{i+1}) − (1/6)(q_i − q_{i+1})`。
流束の形の散逸は `Σ μ_f ĝ_f Δ_f u`。 -/
noncomputable def dissipation (μ u g q : ZMod 4 → ℝ) : ℝ :=
  ∑ i, μ i * (4 * (u (i + 1) - u i) - 3 / 2 * (g i + g (i + 1)) - 1 / 6 * (q i - q (i + 1)))
    * (u (i + 1) - u i)

/-- 4 点の周期の列。 -/
def vec4 (a b c d : ℝ) : ZMod 4 → ℝ := fun i =>
  if i = 0 then a else if i = 1 then b else if i = 2 then c else d

theorem vec4_at (a b c d : ℝ) : vec4 a b c d 0 = a ∧ vec4 a b c d 1 = b ∧ vec4 a b c d 2 = c ∧
    vec4 a b c d 3 = d := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact ite_eq_left rfl
  · rw [vec4, ite_eq_right (by decide), ite_eq_left rfl]
  · rw [vec4, ite_eq_right (by decide), ite_eq_right (by decide), ite_eq_left rfl]
  · rw [vec4, ite_eq_right (by decide), ite_eq_right (by decide), ite_eq_right (by decide)]

/-- `ZMod 4` の元は 4 つ。 -/
theorem zmod4 (i : ZMod 4) : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by
  revert i; decide

/-- `ZMod 4` の隣。 -/
theorem next4 : (0 : ZMod 4) + 1 = 1 ∧ (1 : ZMod 4) + 1 = 2 ∧ (2 : ZMod 4) + 1 = 3 ∧ (3 : ZMod 4) + 1 = 0 ∧
    (0 : ZMod 4) - 1 = 3 ∧ (1 : ZMod 4) - 1 = 0 ∧ (2 : ZMod 4) - 1 = 1 ∧ (3 : ZMod 4) - 1 = 2 := by
  decide

theorem negative_dissipation_across_jump :
    ∃ μ u g q : ZMod 4 → ℝ, (∀ i, 0 < μ i) ∧ CcdSpace.Row1 u g q ∧ CcdSpace.Row2 u g q ∧
      dissipation μ u g q < 0 := by
  refine ⟨vec4 100 100 1 1, vec4 (-1) (-2) (-1) 4, vec4 (-108 / 23) 0 (108 / 23) 0,
    vec4 (48 / 5) (-249 / 115) (48 / 5) (-1959 / 115), ?_, ?_, ?_, ?_⟩
  all_goals obtain ⟨n0, n1, n2, n3, p0, p1, p2, p3⟩ := next4
  · intro i
    rcases zmod4 i with rfl | rfl | rfl | rfl <;> simp only [vec4_at] <;> norm_num
  · intro i
    rcases zmod4 i with rfl | rfl | rfl | rfl <;>
      simp only [n0, n1, n2, n3, p0, p1, p2, p3, vec4_at] <;> norm_num
  · intro i
    rcases zmod4 i with rfl | rfl | rfl | rfl <;>
      simp only [n0, n1, n2, n3, p0, p1, p2, p3, vec4_at] <;> norm_num
  · have e : (Finset.univ : Finset (ZMod 4)) = {0, 1, 2, 3} := by decide
    unfold dissipation
    rw [e, Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_insert (by decide),
      Finset.sum_singleton]
    simp only [n0, n1, n2, n3, vec4_at]
    norm_num

/-- 部分和分：流束の形の散逸は `uᵀ(−L)u`（`(L u)_i = μ_iĝ_i − μ_{i−1}ĝ_{i−1}`）。 -/
theorem dissipation_eq_quadratic (μ u g q : ZMod 4 → ℝ) :
    let F := fun i => μ i * (4 * (u (i + 1) - u i) - 3 / 2 * (g i + g (i + 1)) - 1 / 6 * (q i - q (i + 1)))
    dissipation μ u g q = -∑ i, u i * (F i - F (i - 1)) := by
  intro F
  have shift : ∑ i, u i * F (i - 1) = ∑ i, u (i + 1) * F i := by
    refine Fintype.sum_equiv (Equiv.subRight (1 : ZMod 4)) _ _ fun i => ?_
    simp [Equiv.subRight_apply, sub_add_cancel]
  have e : ∑ i, u i * (F i - F (i - 1)) = ∑ i, u i * F i - ∑ i, u (i + 1) * F i := by
    rw [← shift, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [e, neg_sub, ← Finset.sum_sub_distrib, dissipation]
  exact Finset.sum_congr rfl fun i _ => by simp only [F]; ring

end CrestFormal.CcdFacts

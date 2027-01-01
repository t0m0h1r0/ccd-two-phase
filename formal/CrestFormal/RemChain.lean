import Mathlib
import CrestFormal.ConvergenceChain

/-! 研究 #842（一覧 8088600351 の 9 番）：**`Core.Rem` を、行ごとの仮定から導く鎖**
（ノート 187 の 3.3・3.4 節、5 節の表、5.1 節）。

`ConvergenceChain.Core.Rem` は「残りの項の和」を 1 つにまとめた仮定だった。ここは、その 1 つを
**行ごとの上界（名前つきの仮定。中の解析は紙のまま）** に分け、Young・吸収・平方の完成・歩の和・歩のずらしで
`Core.Rem` の形の 1 本の不等式にまとめる所だけを確かめる。

**Lean が確かめるのは鎖だけ**。行の上界（準補間・逆不等式・跡・対の規則・Korn・補題 (K-c) など）は仮定で、
今の CREST がそれを満たす事は Lean の外。結論（`Rem` の形の和の上界）は、どの仮定の欄にも入っていない
（和の形の行 `sumrow` は、紙が和の形でしか言わない補題 1 つ分の欄で、散逸の取り分に上限 `Fits.diss`・`Fits.zeta` が掛かる）。

`S_n + Φ_{n+1} − Φ_n` の分け方（`Run.S` の 9 項）：
- **段の組** `stage`：`−2τa(c_m,e_m) − 4L(e_m) − 4⟨c_m − c_n, e_m⟩ + Φ_{n+1} − Φ_n`（3 つは別々には小さくない。
  整合で打ち消すので、紙の行への分け `split` は仮定）。
- **`r′`・`Pg` の組**：`2⟨x,r′⟩ + ‖r′‖² + 2⟨P(x+r′),Pg⟩ + ‖Pg‖²`（ノルムの行 `r_row`・`g_row` から、ここで導く）。
- **`q′`・`d` の組**：`2⟨P(2y_m − y_n) − c_{n+1}, q′ + d⟩ + ‖q′ + d‖²`（`= 2⟨u_{n+1}, q′+d⟩ − ‖q′+d‖²`。
  `q′` は 1 歩の行 `q_row`〔(Q) 求積の (iii) の `Cτh𝓔_n` と、和が `CX` の残り〕から。`d` は歩を 1 つずらして、次の歩の段の行に入れる：`dterm`）。

- 1 節：実数の補題（Young、行の形の 1 歩、Korn、`r′` の 1 歩）と和の補題。 2 節：ベクトルの 2 つの式。
- 3 節：定数。 4 節：行の仮定。 5 節：定理。 6 節：紙の行の名前（187 との対応）。 7 節：空でない事。 -/

namespace CrestFormal.RemChain

open Finset Real
open scoped InnerProductSpace
open CrestFormal.ConvergenceChain

/-! ## 1. 実数の補題 -/

/-- **Young（平方の完成）**：`pq ≤ ηq² + θp²`、`θ = 1/(4η)`。 -/
theorem young {η θ : ℝ} (hη : 0 < η) (hθ : θ = 1 / (4 * η)) (p q : ℝ) :
    p * q ≤ η * q ^ 2 + θ * p ^ 2 := by
  have e : η * q ^ 2 + θ * p ^ 2 - p * q = (2 * η * q - p) ^ 2 / (4 * η) := by
    rw [hθ]; field_simp; ring
  have : 0 ≤ (2 * η * q - p) ^ 2 / (4 * η) := by positivity
  linarith

/-- 6 つまでの項の、歩（か行）の和。 -/
theorem sum6 {α : Type*} {s : Finset α} {t x1 x2 x3 x4 x5 x6 : α → ℝ} {c1 c2 c3 c4 c5 c6 : ℝ}
    (h : ∀ n ∈ s, t n ≤ c1 * x1 n + c2 * x2 n + c3 * x3 n + c4 * x4 n + c5 * x5 n + c6 * x6 n) :
    ∑ n ∈ s, t n ≤ c1 * ∑ n ∈ s, x1 n + c2 * ∑ n ∈ s, x2 n + c3 * ∑ n ∈ s, x3 n
      + c4 * ∑ n ∈ s, x4 n + c5 * ∑ n ∈ s, x5 n + c6 * ∑ n ∈ s, x6 n := by
  have := sum_le_sum h
  simp only [sum_add_distrib, ← mul_sum] at this
  exact this

/-- **行の形の 1 歩**：`τaG + τβE + τκEG + λ(τ+b)E² + f`（紙の「1 歩」の欄の形。`G = ‖∇e_m‖`、`E = 𝓔_n ≤ m`）を、
散逸の取り分 `2η·τG²`、Gronwall の項、足す項、`m` の項に分ける。 -/
theorem row_step {η θ τ a G β E m κ lam b f : ℝ} (hη : 0 < η) (hθ : θ = 1 / (4 * η)) (hτ : 0 ≤ τ)
    (hβ : 0 ≤ β) (hEm : E ≤ m) (hb : 0 ≤ b) :
    τ * a * G + τ * β * E + τ * κ * E * G + lam * (τ + b) * E ^ 2 + f
      ≤ 2 * η * (τ * G ^ 2) + (θ * κ ^ 2 + lam) * ((τ + b) * E ^ 2) + θ * (τ * a ^ 2) + f
        + m * (τ * β) := by
  have θ0 : 0 ≤ θ := by rw [hθ]; positivity
  have y1 := mul_le_mul_of_nonneg_left (young hη hθ a G) hτ
  have y2 := mul_le_mul_of_nonneg_left (young hη hθ (κ * E) G) hτ
  have h3 := mul_le_mul_of_nonneg_left hEm (mul_nonneg hτ hβ)
  have h4 : 0 ≤ θ * κ ^ 2 * (b * E ^ 2) := by positivity
  linarith

/-- **Korn と段の誤差**：`G² ≤ C_K(a(e,e) + ‖e_m‖²)`、`‖e_m‖ ≤ C₄(E + X)` から
`τG² ≤ C_K·τa(e,e) + 2C_KC₄²(τ+b)E² + 2C_KC₄²·τX²`。 -/
theorem diss_step {τ G CK C4 Ar e E X b : ℝ} (hτ : 0 ≤ τ) (hCK : 0 ≤ CK)
    (he0 : 0 ≤ e) (hb : 0 ≤ b) (korn : G ^ 2 ≤ CK * (Ar + e ^ 2)) (he : e ≤ C4 * (E + X)) :
    τ * G ^ 2 ≤ CK * (τ * Ar) + 2 * CK * C4 ^ 2 * ((τ + b) * E ^ 2)
      + 2 * CK * C4 ^ 2 * (τ * X ^ 2) := by
  have e2 : e ^ 2 ≤ (C4 * (E + X)) ^ 2 := pow_le_pow_left₀ he0 he 2
  have e3 : (C4 * (E + X)) ^ 2 ≤ 2 * C4 ^ 2 * (E ^ 2 + X ^ 2) := by
    nlinarith [mul_nonneg (sq_nonneg C4) (sq_nonneg (E - X))]
  have k1 : CK * e ^ 2 ≤ CK * (2 * C4 ^ 2 * (E ^ 2 + X ^ 2)) :=
    mul_le_mul_of_nonneg_left (e2.trans e3) hCK
  have k2 : τ * G ^ 2 ≤ τ * (CK * Ar + CK * (2 * C4 ^ 2 * (E ^ 2 + X ^ 2))) :=
    mul_le_mul_of_nonneg_left (by linarith) hτ
  have k3 : 0 ≤ 2 * CK * C4 ^ 2 * (b * E ^ 2) := by positivity
  linarith

set_option maxHeartbeats 1000000 in
/-- **`r′`・`Pg` の組の 1 歩**（187 の 3.3 節の `|2⟨x,r′⟩| + ‖r′‖² ≤ ητ‖∇e_m‖² + C_ητ𝓔² + …` の鎖）：
`xn = ‖x‖ ≤ aE + bX`、`sn = ‖r′‖ + ‖Pg‖ ≤ τ(ρ + C_rE + C_gG) + ω` から。 -/
theorem r_step {η θ τ τb a bb Cr Cg X E m G ρ ω b xn sn : ℝ} (hη : 0 < η) (hθ : θ = 1 / (4 * η))
    (hτ : 0 ≤ τ) (hτb : τ ≤ τb) (ha : 0 ≤ a) (hbb : 0 ≤ bb) (hCr : 0 ≤ Cr) (hX : 0 ≤ X)
    (hE : 0 ≤ E) (hEm : E ≤ m) (hω : 0 ≤ ω) (hb : 0 ≤ b)
    (hx : xn ≤ a * E + bb * X) (hs0 : 0 ≤ sn)
    (hs : sn ≤ τ * (ρ + Cr * E + Cg * G) + ω) :
    2 * xn * sn + sn ^ 2
      ≤ (4 * η + 6 * τb * Cg ^ 2) * (τ * G ^ 2)
        + (a ^ 2 + 2 * a * Cr + 2 * θ * a ^ 2 * Cg ^ 2 + 6 * τb * Cr ^ 2) * ((τ + b) * E ^ 2)
        + (1 + bb + 6 * τb) * (τ * ρ ^ 2)
        + ((bb + 2 * θ * bb ^ 2 * Cg ^ 2) * X ^ 2 + 2 * bb * Cr * X * m) * τ
        + 2 * ω ^ 2 + (2 * bb * X + 2 * a * m) * ω := by
  have θ0 : 0 ≤ θ := by rw [hθ]; positivity
  have τb0 : 0 ≤ τb := hτ.trans hτb
  have xb0 : 0 ≤ a * E + bb * X := by positivity
  have m1 : xn * sn ≤ (a * E + bb * X) * (τ * (ρ + Cr * E + Cg * G) + ω) :=
    mul_le_mul hx hs hs0 xb0
  have m2 : sn ^ 2 ≤ (τ * (ρ + Cr * E + Cg * G) + ω) ^ 2 := pow_le_pow_left₀ hs0 hs 2
  have f1 : 2 * a * E * (τ * ρ) ≤ τ * ρ ^ 2 + a ^ 2 * (τ * E ^ 2) := by
    nlinarith [mul_nonneg hτ (sq_nonneg (ρ - a * E))]
  have f2 := mul_le_mul_of_nonneg_left (young hη hθ (a * Cg * E) G) hτ
  have f3 : a * ω * E ≤ a * ω * m := mul_le_mul_of_nonneg_left hEm (mul_nonneg ha hω)
  have f4 : 2 * bb * X * (τ * ρ) ≤ bb * (τ * X ^ 2) + bb * (τ * ρ ^ 2) := by
    nlinarith [mul_nonneg (mul_nonneg hbb hτ) (sq_nonneg (X - ρ))]
  have f5 : bb * Cr * (τ * X) * E ≤ bb * Cr * (τ * X) * m :=
    mul_le_mul_of_nonneg_left hEm (by positivity)
  have f6 := mul_le_mul_of_nonneg_left (young hη hθ (bb * Cg * X) G) hτ
  have q7 : (ρ + Cr * E + Cg * G) ^ 2 ≤ 3 * (ρ ^ 2 + (Cr * E) ^ 2 + (Cg * G) ^ 2) := by
    nlinarith [sq_nonneg (ρ - Cr * E), sq_nonneg (Cr * E - Cg * G), sq_nonneg (ρ - Cg * G)]
  have f7 := mul_le_mul_of_nonneg_left q7 (sq_nonneg τ)
  have t2 : τ ^ 2 ≤ τb * τ := by nlinarith
  have Y0 : 0 ≤ ρ ^ 2 + (Cr * E) ^ 2 + (Cg * G) ^ 2 := by positivity
  have f8 := mul_le_mul_of_nonneg_right t2 Y0
  have f9 : (τ * (ρ + Cr * E + Cg * G) + ω) ^ 2
      ≤ 2 * (τ ^ 2 * (ρ + Cr * E + Cg * G) ^ 2) + 2 * ω ^ 2 := by
    nlinarith [sq_nonneg (τ * (ρ + Cr * E + Cg * G) - ω)]
  have f10 : 0 ≤ (a ^ 2 + 2 * a * Cr + 2 * θ * a ^ 2 * Cg ^ 2 + 6 * τb * Cr ^ 2) * (b * E ^ 2) := by
    positivity
  have pA : 2 * xn * sn + sn ^ 2
      ≤ 2 * ((a * E + bb * X) * (τ * (ρ + Cr * E + Cg * G) + ω))
        + (τ * (ρ + Cr * E + Cg * G) + ω) ^ 2 := by linarith only [m1, m2]
  have pB : (τ * (ρ + Cr * E + Cg * G) + ω) ^ 2
      ≤ 6 * τb * (τ * ρ ^ 2) + 6 * τb * Cr ^ 2 * (τ * E ^ 2) + 6 * τb * Cg ^ 2 * (τ * G ^ 2)
        + 2 * ω ^ 2 := by linarith only [f7, f8, f9]
  have pC : 2 * ((a * E + bb * X) * (τ * (ρ + Cr * E + Cg * G) + ω))
      ≤ 4 * η * (τ * G ^ 2) + (a ^ 2 + 2 * a * Cr + 2 * θ * a ^ 2 * Cg ^ 2) * (τ * E ^ 2)
        + (1 + bb) * (τ * ρ ^ 2) + ((bb + 2 * θ * bb ^ 2 * Cg ^ 2) * X ^ 2 + 2 * bb * Cr * X * m) * τ
        + (2 * bb * X + 2 * a * m) * ω := by linarith only [f1, f2, f3, f4, f5, f6]
  linarith only [pA, pB, pC, f10]

/-! ## 2. ベクトルの 2 つの式 -/

section Vector

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- **終わりの残差と取り替えの組**：`u_{n+1} = v + (q′ + d)` なら
`2⟨v, q′+d⟩ + ‖q′+d‖² = 2⟨u_{n+1}, q′+d⟩ − ‖q′+d‖² ≤ 2‖u_{n+1}‖‖q′‖ + 2⟨u_{n+1}, d⟩`
（187 の 3.4 節の「2 乗の増え ≤ 2⟨u_{n+1}, d_n⟩」、5.1 節の⑥）。 -/
theorem end_term {u v w q d : V} (hu : u = v + w) (hw : w = q + d) :
    2 * ⟪v, w⟫_ℝ + ‖w‖ ^ 2 ≤ 2 * (‖u‖ * ‖q‖) + 2 * ⟪u, d⟫_ℝ := by
  have e : ⟪u, w⟫_ℝ = ⟪v, w⟫_ℝ + ‖w‖ ^ 2 := by
    rw [hu, inner_add_left, real_inner_self_eq_norm_sq]
  have e2 : ⟪u, w⟫_ℝ = ⟪u, q⟫_ℝ + ⟪u, d⟫_ℝ := by rw [hw, inner_add_right]
  have := real_inner_le_norm u q
  have := sq_nonneg ‖w‖
  linarith

/-- **`r′`・`Pg` の組**：`2⟨x,r′⟩ + ‖r′‖² + 2⟨P(x+r′),Pg⟩ + ‖Pg‖² ≤ 2‖x‖s + s²`、`s = ‖r′‖ + ‖Pg‖`。 -/
theorem mid_term (Z : Submodule ℝ V) [Z.HasOrthogonalProjection] (x r g : V) :
    2 * ⟪x, r⟫_ℝ + ‖r‖ ^ 2 + 2 * ⟪Z.starProjection (x + r), Z.starProjection g⟫_ℝ
        + ‖Z.starProjection g‖ ^ 2
      ≤ 2 * ‖x‖ * (‖r‖ + ‖Z.starProjection g‖) + (‖r‖ + ‖Z.starProjection g‖) ^ 2 := by
  have h1 := real_inner_le_norm x r
  have h2 := real_inner_le_norm (Z.starProjection (x + r)) (Z.starProjection g)
  have h3 : ‖Z.starProjection (x + r)‖ ≤ ‖x‖ + ‖r‖ :=
    (Z.norm_starProjection_apply_le _).trans (norm_add_le _ _)
  have h4 := mul_le_mul_of_nonneg_right h3 (norm_nonneg (Z.starProjection g))
  linarith

/-- **段の組**（`Run.S` の始めの 3 項と、界面の分の差）：
`−2τa(c_m,e_m) − 4L(e_m) − 4⟨c_m − c_n, e_m⟩ + Φ_{n+1} − Φ_n`。 -/
noncomputable def stage (R : Run V) (M n : ℕ) : ℝ :=
  -2 * R.τ * R.a n (R.cm M n) (R.em M n) - 4 * R.L n (R.em M n)
    - 4 * ⟪R.cm M n - R.c M n, R.em M n⟫_ℝ + (R.Φ (n + 1) - R.Φ n)

/-- **取り替えの項を、次の歩へずらした物**（187 の 3.4 節：`d_n` は次の段 `e_{m′}` とだけ対にする）：
`dterm_0 = 0`、`dterm_{n+1} = 2⟨u_{n+1}, d_n⟩`（`u_{n+1}` は取り替えの後）。 -/
noncomputable def dterm (R : Run V) (M : ℕ) : ℕ → ℝ
  | 0 => 0
  | n + 1 => 2 * ⟪R.u M (n + 1), R.d M n⟫_ℝ

/-- 歩のずらし：視野の最後の取り替えが 0（187 の 6 節の 6′ 行）なら `Σ_{n<M}2⟨u_{n+1}, d_n⟩ = Σ_{n<M}dterm_n`。 -/
theorem dterm_sum (R : Run V) (M : ℕ) (hlast : ∀ n, n + 1 = M → R.d M n = 0) :
    ∑ n ∈ range M, 2 * ⟪R.u M (n + 1), R.d M n⟫_ℝ = ∑ n ∈ range M, dterm R M n := by
  cases M with
  | zero => simp
  | succ K =>
    rw [sum_range_succ, sum_range_succ', hlast K rfl, inner_zero_right]
    simp [dterm]

end Vector

/-! ## 3. 定数 -/

/-- 行の定数（h・τ・歩の数・走りに依らない数）。`ι` ＝ 1 歩の形の行の名前、`κ` ＝和の形の行の名前。 -/
structure RowConsts (ι κ : Type) where
  /-- Young の割り当て `η > 0`（紙の「任意の η」を 1 つ選んだ値） -/
  η : ℝ
  /-- 刻みの上界 `τ ≤ τ̄`（(S) の上の側と `h ≤ 1` から `c₂`） -/
  τb : ℝ
  /-- Korn の定数（186 の定理 K：`‖∇v‖² ≤ C_K(a(v,v) + ‖v‖²)`） -/
  CK : ℝ
  /-- 段の誤差の定数（187 の 6 節の 4′ 行：`‖e_m‖ ≤ C₄(𝓔_n + h·max_{k<n}𝓔_k + X)`） -/
  C4 : ℝ
  /-- `r′` の行の、`max_{k≤n}𝓔_k` の係数（3.3 節） -/
  Cr : ℝ
  /-- `r′` の行の、`‖∇e_m‖` の係数（3.3 節の `h^{1/2}`、Θ の行） -/
  Cg : ℝ
  /-- `r′` の行の、滑らかな分の時間の 2 乗平均 `Στρ_n² ≤ P_r X²` -/
  Pr : ℝ
  /-- `Pg` の行の 2 乗平均 `Στγ_n² ≤ P_g X²` -/
  Pg : ℝ
  /-- `r′` に足される残差の和 `Σω_n ≤ W X`（5.1 節：`ω_n`・`j_n`・`σ_n`） -/
  W : ℝ
  /-- 終わりの射影の残り `‖q′_n‖ ≤ C_qτh·max_{k≤n}𝓔_k + ω^q_n` の、誤差に比例する分の係数（(Q) 求積の (iii)） -/
  Cq : ℝ
  /-- 同、残り（`(Q)` 求積の (iii) の `Cτh⁴` と、5.1 節の残差）の和 `Σω^q_n ≤ Q X` -/
  Q : ℝ
  /-- 行 `i` の `τκ·max_{k≤n}𝓔_k·‖∇e_m‖` の係数 -/
  kap : ι → ℝ
  /-- 行 `i` の Gronwall の項 `λ(τ + b_n)·max_{k≤n}𝓔_k²` の係数 -/
  lam : ι → ℝ
  /-- 行 `i` の `Στa_n² ≤ A X²` -/
  A : ι → ℝ
  /-- 行 `i` の `Στβ_n ≤ B X` -/
  B : ι → ℝ
  /-- 行 `i` の `Σf_n ≤ F X²` -/
  F : ι → ℝ
  /-- 和の形の行 `j` の、散逸の取り分 -/
  δ : κ → ℝ
  /-- 和の形の行 `j` の、`Σ‖ζ′‖²` の取り分 -/
  ζ : κ → ℝ
  /-- 和の形の行 `j` の、足す項 -/
  SF : κ → ℝ
  /-- 和の形の行 `j` の、`X·max𝓔` の項 -/
  SM : κ → ℝ
  /-- 和の形の行 `j` の、端 `h^θ·max𝓔²` -/
  Se : κ → ℝ
  /-- 和の形の行 `j` の、Gronwall の項 -/
  SL : κ → ℝ

/-- 行の定数の符号。 -/
structure RowConsts.Valid {ι κ : Type} (k : RowConsts ι κ) : Prop where
  η : 0 < k.η
  CK : 0 ≤ k.CK
  C4 : 0 ≤ k.C4
  Cr : 0 ≤ k.Cr
  Pr : 0 ≤ k.Pr
  Pg : 0 ≤ k.Pg
  W : 0 ≤ k.W
  Cq : 0 ≤ k.Cq
  Q : 0 ≤ k.Q

namespace RowConsts

variable {ι κ : Type} [Fintype ι] [Fintype κ] (k : RowConsts ι κ)

/-- `θ = 1/(4η)`（Young の相方）。 -/
noncomputable def θ : ℝ := 1 / (4 * k.η)

/-- `a = 4C₄ + 1`（`‖x‖ ≤ a·max_{k≤n}𝓔_k + bX` の `a`。段の誤差は `𝓔_n + h·max_{k<n}𝓔_k ≤ 2max_{k≤n}𝓔_k` で
`‖e_m‖ ≤ 2C₄(max_{k≤n}𝓔_k + X)` と読む）。 -/
noncomputable def xa : ℝ := 4 * k.C4 + 1

/-- `b = 4C₄`。 -/
noncomputable def xb : ℝ := 4 * k.C4

/-- `k₄ = 2C_K(2C₄)²`。 -/
noncomputable def k4 : ℝ := 2 * k.CK * (2 * k.C4) ^ 2

/-- `r′`・`Pg` の組の、散逸の取り分 `4η + 6τ̄C_g²`。 -/
noncomputable def gR : ℝ := 4 * k.η + 6 * k.τb * k.Cg ^ 2

/-- `Στ‖∇e_m‖²` に掛かる数の全部：`2η·(行の数) + 4η + 6τ̄C_g²`。 -/
noncomputable def gtot : ℝ := 2 * k.η * ∑ _i : ι, (1:ℝ) + k.gR

/-- `r′`・`Pg` の組の、Gronwall の係数。 -/
noncomputable def lamR : ℝ :=
  k.xa ^ 2 + 2 * k.xa * k.Cr + 2 * k.θ * k.xa ^ 2 * k.Cg ^ 2 + 6 * k.τb * k.Cr ^ 2

/-- **足す項の定数**（`C_F` の下限）。 -/
noncomputable def CFv (T : ℝ) : ℝ :=
  ∑ i, (k.θ * k.A i + k.F i) + ∑ j, k.SF j + (1 + k.xb + 6 * k.τb) * (2 * (k.Pr + k.Pg))
    + (k.xb + 2 * k.θ * k.xb ^ 2 * k.Cg ^ 2) * T + 2 * k.W ^ 2 + 2 * k.xb * k.W + k.gtot * k.k4 * T

/-- **`X·max𝓔` の定数**（`C_M` の下限）。 -/
noncomputable def CMv (T : ℝ) : ℝ :=
  ∑ i, k.B i + ∑ j, k.SM j + 2 * k.xb * k.Cr * T + 2 * k.xa * k.W + 2 * k.Q

/-- **端の定数**（`C_e` の下限）。`2C_qT` は、終わりの射影の残りの `Cτh𝓔_n` を `u_{n+1}` と対にした分（`h ≤ h^θ`、`θ ≤ 1`）。 -/
noncomputable def Cev (T : ℝ) : ℝ := ∑ j, k.Se j + 2 * k.Cq * T

/-- **Gronwall の定数**（`C_L` の下限）。 -/
noncomputable def CLv : ℝ :=
  ∑ i, (k.θ * k.kap i ^ 2 + k.lam i) + ∑ j, k.SL j + k.lamR + k.gtot * k.k4

end RowConsts

/-- **定数の合わせ**：散逸の取り分の和が `½` 以下、`Σ‖ζ′‖²` の取り分の和が `¼` 以下
（187 の 3.5 節の「6 等分して 1 つずつ割り当てる」）、`Core.Rem` の 4 つの定数が行の定数の式以上。 -/
structure Fits {ι κ : Type} [Fintype ι] [Fintype κ] (c : Consts) (k : RowConsts ι κ) : Prop where
  diss : k.CK * k.gtot + ∑ j, k.δ j ≤ 1 / 2
  zeta : ∑ j, k.ζ j ≤ 1 / 4
  CF : k.CFv c.T ≤ c.CF
  CM : k.CMv c.T ≤ c.CM
  Ce : k.Cev c.T ≤ c.Ce
  /-- `θ ≤ 1`（端の冪は小さく取る方が弱い：紙の `h^{3/2}max𝓔²` と、射影の残りの `h·max𝓔²` の両方を受ける） -/
  θ_le : c.θ ≤ 1
  CL : k.CLv ≤ c.CL

/-! ## 4. 行の仮定 -/

/-- 行が使う列（視野 `M`・歩 `n` ごとの数）。 -/
structure RowData (ι κ : Type) where
  /-- 段の誤差の勾配 `‖∇e_m‖`（粘性の重みは定数に入れる） -/
  gr : ℕ → ℕ → ℝ
  /-- 1 歩の形の行 `i` の項 -/
  t : ι → ℕ → ℕ → ℝ
  /-- 行 `i` の、`τa_n‖∇e_m‖` の係数 -/
  a : ι → ℕ → ℕ → ℝ
  /-- 行 `i` の、`τβ_n·max_{k≤n}𝓔_k` の係数 -/
  β : ι → ℕ → ℕ → ℝ
  /-- 行 `i` の、足す項 -/
  f : ι → ℕ → ℕ → ℝ
  /-- 和の形の行 `j` の項 -/
  s : κ → ℕ → ℕ → ℝ
  /-- `r′` の滑らかな分（`‖r′‖ ≤ τ(ρ_n + …)`。紙の `C(h⁴ + τ² + S_σ)`、時間の 2 乗平均。`S_σ ≤ CR ≤ CX`） -/
  ρ : ℕ → ℕ → ℝ
  /-- `Pg` の大きさ（`‖P g‖ ≤ τγ_n`。紙の `C(τh^{2+δ} + τ²)` と、誤差の分 `Cτh^{−1/2}𝓔`。後ろは窓 `𝓔 ≤ εh^{5/2}` の下で `Cτh² ≤ C(h⁴ + τ²)` の内） -/
  γ : ℕ → ℕ → ℝ
  /-- `r′` に足される残差（5.1 節の `C‖ω_n‖`・`C‖j_n‖`・`Ch^{1/2}‖σ_n·n‖_Γ`） -/
  ω : ℕ → ℕ → ℝ
  /-- 終わりの射影の残りの、和が `CX` の分（(Q) 求積の (iii) の `Cτh⁴` と、5.1 節の `‖q′_n‖`） -/
  ωq : ℕ → ℕ → ℝ

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- **視野 `M` の行の仮定**（窓 (M) の下で成る紙の行。187 との対応は 6 節と、各欄の注）。 -/
structure RowsAt {ι κ : Type} [Fintype ι] [Fintype κ] (c : Consts) (k : RowConsts ι κ) (R : Run V)
    (A : RowData ι κ) (M : ℕ) : Prop where
  /-- **Korn**（186 の定理 K、187 の 5.1 節の①）：`‖∇e_m‖² ≤ C_K(a(e_m,e_m) + ‖e_m‖²)` -/
  korn : ∀ n < M, A.gr M n ^ 2 ≤ k.CK * (R.Ar M n + ‖R.em M n‖ ^ 2)
  /-- **段の誤差**（187 の 6 節の 4′ 行）：`‖e_m‖ ≤ C₄(𝓔_n + h·max_{k<n}𝓔_k + X)`
  （紙は `C(𝓔_n + h·max_{k<n}𝓔_k + h^{4.5} + r_n + h·S_σ)`。`X` の側は弱い形。`max_{k<n}` は歩 `n` を含まない `prevMax`） -/
  stage_err : ∀ n < M, ‖R.em M n‖ ≤ k.C4 * (R.En M n + R.h * prevMax (R.En M) n + R.X c.p)
  /-- **段の組と、ずらした取り替えの項の、行への分け**（紙の升目。等式でなく `≤` で置く）：
  `stage_n + dterm_n ≤ Σ_i t_i + Σ_j s_j` -/
  split : ∀ n < M, stage R M n + dterm R M n ≤ ∑ i, A.t i M n + ∑ j, A.s j M n
  /-- **1 歩の形の行**（紙の「1 歩」の欄）：
  `t_i ≤ τa_n‖∇e_m‖ + τβ_nĒ_n + τκĒ_n‖∇e_m‖ + λ(τ + b_n)Ē_n² + f_n`、`Ē_n = max_{k≤n}𝓔_k`（`Run.Emx`。
  紙が `𝓔_n` と書く行は、この形の内。間隔の偏りを読む行〔Θ・(K-c)・応力〕は最大が要る） -/
  row : ∀ i, ∀ n < M, A.t i M n ≤ R.τ * A.a i M n * A.gr M n + R.τ * A.β i M n * R.Emx M n
    + R.τ * k.kap i * R.Emx M n * A.gr M n + k.lam i * (R.τ + R.b n) * R.Emx M n ^ 2 + A.f i M n
  /-- `β_n ≥ 0` -/
  row_β : ∀ i, ∀ n < M, 0 ≤ A.β i M n
  /-- 行 `i` の `Στa_n² ≤ A X²`（「散逸 ＋ `CX²`」になる分） -/
  row_a : ∀ i, ∑ n ∈ range M, R.τ * A.a i M n ^ 2 ≤ k.A i * R.X c.p ^ 2
  /-- 行 `i` の `Στβ_n ≤ B X`（「`CX·max𝓔`」になる分） -/
  row_βsum : ∀ i, ∑ n ∈ range M, R.τ * A.β i M n ≤ k.B i * R.X c.p
  /-- 行 `i` の `Σf_n ≤ F X²` -/
  row_f : ∀ i, ∑ n ∈ range M, A.f i M n ≤ k.F i * R.X c.p ^ 2
  /-- **和の形の行**（紙が和でしか言わない行。187 の 5 節の補題「予測の曲線のずれ × 節点のすべり」）：
  `Σ_n s_j ≤ δ·τΣa(e_m,e_m) + ζ·Σ‖ζ′‖² + S_F X² + S_M X m + S_e h^θ m² + S_L Σ(τ + b_n)·max_{k≤n}𝓔_k²` -/
  sumrow : ∀ j, ∀ m : ℝ, (∀ k' ≤ M, R.En M k' ≤ m) →
    ∑ n ∈ range M, A.s j M n
      ≤ k.δ j * (R.τ * ∑ n ∈ range M, R.Ar M n) + k.ζ j * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2
        + k.SF j * R.X c.p ^ 2 + k.SM j * R.X c.p * m + k.Se j * R.h ^ c.θ * m ^ 2
        + k.SL j * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
  /-- **`r′` の行**（187 の 3.3 節：`‖r′‖ ≤ Cτ(h⁴ + τ² + max_{k≤n}𝓔_k + S_σ + h^{1/2}‖∇e_m‖)`。`S_σ` は `ρ_n` に入れる。
  ほかの残差は 5.1 節の「3 節の相手で、残差が新しく会う所」）：`‖r′_n‖ ≤ τ(ρ_n + C_r·max_{k≤n}𝓔_k + C_g‖∇e_m‖) + ω_n` -/
  r_row : ∀ n < M, ‖R.r' M n‖
    ≤ R.τ * (A.ρ M n + k.Cr * R.Emx M n + k.Cg * A.gr M n) + A.ω M n
  /-- **`Pg` の行**（187 の 3.2 節・3.3 節の表の `Pg`）：`‖P_{n+1}g_n‖ ≤ τγ_n` -/
  g_row : ∀ n < M, ‖(R.Z1 n).starProjection (R.g M n)‖ ≤ R.τ * A.γ M n
  /-- `Στρ_n² ≤ P_r X²`（時間の 2 乗平均） -/
  ρ_sum : ∑ n ∈ range M, R.τ * A.ρ M n ^ 2 ≤ k.Pr * R.X c.p ^ 2
  /-- `Στγ_n² ≤ P_g X²` -/
  γ_sum : ∑ n ∈ range M, R.τ * A.γ M n ^ 2 ≤ k.Pg * R.X c.p ^ 2
  /-- `ω_n ≥ 0` -/
  ω_nonneg : ∀ n < M, 0 ≤ A.ω M n
  /-- `Σω_n ≤ W X`（残差の和 `R` の内） -/
  ω_sum : ∑ n ∈ range M, A.ω M n ≤ k.W * R.X c.p
  /-- **終わりの射影の残りの行**（(Q) 求積の (iii) `‖q′‖ ≤ Cτ(h⁴ + h𝓔)`【仮 10】と、5.1 節の残差 `‖q′_n‖`）：
  `‖q′_n‖ ≤ C_qτh·max_{k≤n}𝓔_k + ω^q_n`（前の版は `Σ‖q′_n‖ ≤ QX` だけで、(iii) の `𝓔` の分の行き先が無かった） -/
  q_row : ∀ n < M, ‖R.q' n‖ ≤ k.Cq * (R.τ * R.h * R.Emx M n) + A.ωq M n
  /-- `Σω^q_n ≤ Q X`（`Cτh⁴` の和 `≤ CTh⁴ ≤ CTX` と、5.1 節の `R` の内） -/
  ωq_sum : ∑ n ∈ range M, A.ωq M n ≤ k.Q * R.X c.p
  /-- **視野の最後は取り替えない**（187 の 6 節の 6′ 行）：`d_{M−1} = 0` -/
  d_last : ∀ n, n + 1 = M → R.d M n = 0

/-- **行の仮定**：窓 (M) の下で、どの視野でも `RowsAt`。 -/
def Rows {ι κ : Type} [Fintype ι] [Fintype κ] (c : Consts) (k : RowConsts ι κ) (R : Run V)
    (A : RowData ι κ) : Prop :=
  ∀ M ≤ R.N, R.Win c.ε c.q M → RowsAt c k R A M

/-- `Core` の欄のうち、(Rem) のほかの全部（字は `ConvergenceChain.Core` の同じ名前の欄と同じ）。 -/
structure CoreNoRem (c : Consts) (R : Run V) : Prop where
  h_pos : 0 < R.h
  S_lo : c.c1 * R.h ^ 2 ≤ R.τ
  S_hi : R.τ ≤ c.c2 * R.h ^ 2
  horizon : R.N * R.τ ≤ c.T
  R_nonneg : 0 ≤ R.R
  R_small : R.R ≤ c.c0 * R.h ^ (c.q + c.μ)
  Nsw_nonneg : 0 ≤ R.Nsw
  Nsw_small : √R.Nsw * R.h ^ 5 ≤ c.cN * R.h ^ (c.q + c.μ)
  b_nonneg : ∀ n, 0 ≤ R.b n
  b_sum : ∑ n ∈ range R.N, R.b n ≤ c.B
  Φ_nonneg : ∀ n, 0 ≤ R.Φ n
  a_nonneg : ∀ n v, 0 ≤ R.a n v v
  step_eq : ∀ n < R.N,
    R.y (n + 1) = (R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) + R.q' n
  stage_eq : ∀ n < R.N, ∀ v ∈ R.Zm n,
    ⟪R.ym n - R.y n, v⟫_ℝ + R.τ / 2 * R.a n (R.ym n) v + R.L n v = 0
  ym_mem : ∀ n < R.N, R.ym n ∈ R.Zm n
  cm_mem : ∀ M ≤ R.N, ∀ n < M, R.cm M n ∈ R.Zm n
  init : R.Ed 0 ≤ c.C0 * R.X c.p
  T : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, ‖R.c M n - R.c n n‖ ≤ c.CT * (R.X c.p + R.Ed n)

/-- **(Rem) の文**（`ConvergenceChain.Core.Rem` と同じ字）。 -/
def RemGoal (c : Consts) (R : Run V) : Prop :=
  ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ m : ℝ, (∀ k ≤ M, R.En M k ≤ m) →
    ∑ n ∈ range M, (R.S M n + (R.Φ (n + 1) - R.Φ n))
      ≤ 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n) + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2
        + c.CF * R.X c.p ^ 2 + c.CM * R.X c.p * m + c.Ce * R.h ^ c.θ * m ^ 2
        + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2

/-- `RemGoal` は `Core.Rem` そのもの（字が同じ事の確かめ）。 -/
theorem rem_goal_of_core {c : Consts} {R : Run V} (H : Core c R) : RemGoal c R := H.Rem

/-- `Core` から (Rem) を外した物。 -/
theorem noRem_of_core {c : Consts} {R : Run V} (H : Core c R) : CoreNoRem c R :=
  ⟨H.h_pos, H.S_lo, H.S_hi, H.horizon, H.R_nonneg, H.R_small, H.Nsw_nonneg, H.Nsw_small,
    H.b_nonneg, H.b_sum, H.Φ_nonneg, H.a_nonneg, H.step_eq, H.stage_eq, H.ym_mem, H.cm_mem,
    H.init, H.T⟩

/-! ## 5. 定理 -/

set_option maxHeartbeats 4000000 in
/-- **視野 1 つの鎖**：行の仮定 `RowsAt` から、(Rem) の和の不等式。 -/
theorem rem_at {ι κ : Type} [Fintype ι] [Fintype κ] {c : Consts} (hc : c.Valid)
    {k : RowConsts ι κ} (hk : k.Valid) (hfit : Fits c k) {R : Run V} (H : CoreNoRem c R)
    (hτb : R.τ ≤ k.τb) (h1 : R.h ≤ 1) {A : RowData ι κ} {M : ℕ} (hM : M ≤ R.N)
    (rows : RowsAt c k R A M)
    (m : ℝ) (hm : ∀ k' ≤ M, R.En M k' ≤ m) :
    ∑ n ∈ range M, (R.S M n + (R.Φ (n + 1) - R.Φ n))
      ≤ 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n) + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2
        + c.CF * R.X c.p ^ 2 + c.CM * R.X c.p * m + c.Ce * R.h ^ c.θ * m ^ 2
        + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2 := by
  have hθ : k.θ = 1 / (4 * k.η) := rfl
  have hη := hk.η
  have θ0 : 0 ≤ k.θ := by rw [hθ]; positivity
  have τ0 : 0 ≤ R.τ := (mul_nonneg hc.c1.le (sq_nonneg _)).trans H.S_lo
  have τb0 : 0 ≤ k.τb := τ0.trans hτb
  have X0 : 0 ≤ R.X c.p := by
    have := (rpow_pos_of_pos H.h_pos c.p).le
    have := H.R_nonneg
    have := mul_nonneg (Real.sqrt_nonneg R.Nsw) (pow_nonneg H.h_pos.le 5)
    have := sq_nonneg R.τ
    unfold Run.X; linarith
  have E0 : ∀ n, 0 ≤ R.Emx M n := fun n => R.Emx_nonneg M n
  have hmx : ∀ n ≤ M, R.Emx M n ≤ m := fun n hn =>
    partialSups_le _ _ _ fun j hj => hm j (hj.trans hn)
  have m0 : 0 ≤ m := (E0 0).trans (hmx 0 (Nat.zero_le _))
  have uE : ∀ n, ‖R.u M n‖ ≤ R.En M n := fun n => by
    have h1 : ‖R.u M n‖ ^ 2 ≤ R.Esq M n := by
      have := H.Φ_nonneg n
      unfold Run.Esq; linarith
    exact (le_abs_self _).trans (Real.abs_le_sqrt h1)
  have C40 := hk.C4
  have emx : ∀ n < M, ‖R.em M n‖ ≤ 2 * k.C4 * (R.Emx M n + R.X c.p) := fun n hn => by
    have a := rows.stage_err n hn
    have e : R.En M n ≤ R.Emx M n := R.En_le_Emx le_rfl
    -- 前の歩の最大は、歩 `n` までの最大 `max_{k≤n}𝓔_k` の内（先の歩は使わない）
    have p : prevMax (R.En M) n ≤ R.Emx M n :=
      prevMax_le (E0 n) n fun j hj => R.En_le_Emx hj.le
    have hp := mul_le_mul h1 p (prevMax_nonneg (fun _ => Real.sqrt_nonneg _) n) zero_le_one
    have := mul_le_mul_of_nonneg_left (by linarith :
      R.En M n + R.h * prevMax (R.En M) n + R.X c.p ≤ 2 * (R.Emx M n + R.X c.p)) C40
    linarith
  have xa0 : 0 ≤ k.xa := by unfold RowConsts.xa; linarith
  have xb0 : 0 ≤ k.xb := by unfold RowConsts.xb; linarith
  have k40 : 0 ≤ k.k4 := by have := hk.CK; unfold RowConsts.k4; positivity
  have gR0 : 0 ≤ k.gR := by unfold RowConsts.gR; positivity
  have gtot0 : 0 ≤ k.gtot := by
    have : 0 ≤ ∑ _i : ι, (1:ℝ) := sum_nonneg fun _ _ => zero_le_one
    unfold RowConsts.gtot; positivity
  have Mτ : (M:ℝ) * R.τ ≤ c.T :=
    (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) τ0).trans H.horizon
  have sτ : ∑ _n ∈ range M, R.τ = (M:ℝ) * R.τ := by
    rw [sum_const, card_range, nsmul_eq_mul]
  have sτT : ∑ _n ∈ range M, R.τ ≤ c.T := by rw [sτ]; exact Mτ
  -- 和の名前
  obtain ⟨SD, hSD⟩ : ∃ SD, SD = R.τ * ∑ n ∈ range M, R.Ar M n := ⟨_, rfl⟩
  obtain ⟨SZ, hSZ⟩ : ∃ SZ, SZ = ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 := ⟨_, rfl⟩
  obtain ⟨SW, hSW⟩ : ∃ SW, SW = ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2 := ⟨_, rfl⟩
  obtain ⟨SG, hSG⟩ : ∃ SG, SG = ∑ n ∈ range M, R.τ * A.gr M n ^ 2 := ⟨_, rfl⟩
  obtain ⟨X, hX⟩ : ∃ X, X = R.X c.p := ⟨_, rfl⟩
  obtain ⟨hh, hhh⟩ : ∃ hh, hh = R.h ^ c.θ := ⟨_, rfl⟩
  rw [← hSD, ← hSZ, ← hSW, ← hX, ← hhh]
  rw [← hX] at X0
  have SD0 : 0 ≤ SD := by
    rw [hSD]; exact mul_nonneg τ0 (sum_nonneg fun n _ => H.a_nonneg n _)
  have SZ0 : 0 ≤ SZ := by rw [hSZ]; exact sum_nonneg fun n _ => sq_nonneg _
  have SW0 : 0 ≤ SW := by
    rw [hSW]
    exact sum_nonneg fun n _ => mul_nonneg (add_nonneg τ0 (H.b_nonneg n)) (sq_nonneg _)
  have hh0 : 0 ≤ hh := by rw [hhh]; exact (rpow_pos_of_pos H.h_pos _).le
  -- (K) 散逸へ：Στ‖∇e_m‖² ≤ C_K·SD + k₄·SW + k₄·T·X²
  have dissG : SG ≤ k.CK * SD + k.k4 * SW + k.k4 * (c.T * X ^ 2) := by
    have per : ∀ n ∈ range M, R.τ * A.gr M n ^ 2
        ≤ k.CK * (R.τ * R.Ar M n) + k.k4 * ((R.τ + R.b n) * R.Emx M n ^ 2) + (k.k4 * X ^ 2) * R.τ
          + 0 * 0 + 0 * 0 + 0 * 0 := fun n hn => by
      have hn' := mem_range.mp hn
      have := diss_step τ0 hk.CK (norm_nonneg _) (H.b_nonneg n) (rows.korn n hn')
        (emx n hn')
      rw [← hX] at this
      unfold RowConsts.k4
      linarith
    have s := sum6 per
    have eD : ∑ n ∈ range M, R.τ * R.Ar M n = SD := by rw [hSD, mul_sum]
    rw [eD, ← hSW, ← hSG] at s
    have t1 := mul_le_mul_of_nonneg_left sτT (mul_nonneg k40 (sq_nonneg X))
    linarith
  -- 1 歩の形の行の和
  have rowsum : ∀ i, ∑ n ∈ range M, A.t i M n
      ≤ (2 * k.η * SG) * 1 + SW * (k.θ * k.kap i ^ 2 + k.lam i) + X ^ 2 * (k.θ * k.A i + k.F i)
        + (X * m) * k.B i + 0 * 0 + 0 * 0 := fun i => by
    have per : ∀ n ∈ range M, A.t i M n
        ≤ (2 * k.η) * (R.τ * A.gr M n ^ 2)
          + (k.θ * k.kap i ^ 2 + k.lam i) * ((R.τ + R.b n) * R.Emx M n ^ 2)
          + k.θ * (R.τ * A.a i M n ^ 2) + 1 * A.f i M n + m * (R.τ * A.β i M n) + 0 * 0 :=
      fun n hn => by
        have hn' := mem_range.mp hn
        have r := rows.row i n hn'
        have s := row_step (a := A.a i M n) (G := A.gr M n) (κ := k.kap i) (lam := k.lam i)
          (f := A.f i M n) hη hθ τ0 (rows.row_β i n hn') (hmx n hn'.le) (H.b_nonneg n)
        linarith
    have s := sum6 per
    rw [← hSW, ← hSG] at s
    have a1 := mul_le_mul_of_nonneg_left (rows.row_a i) θ0
    have b1 := mul_le_mul_of_nonneg_left (rows.row_βsum i) m0
    have f1 := rows.row_f i
    rw [← hX] at a1 b1 f1
    linarith
  have rowtot : ∑ i, ∑ n ∈ range M, A.t i M n
      ≤ (2 * k.η * SG) * ∑ _i : ι, (1:ℝ) + SW * ∑ i, (k.θ * k.kap i ^ 2 + k.lam i)
        + X ^ 2 * ∑ i, (k.θ * k.A i + k.F i) + (X * m) * ∑ i, k.B i
        + 0 * ∑ _i : ι, (0:ℝ) + 0 * ∑ _i : ι, (0:ℝ) :=
    sum6 fun i _ => rowsum i
  -- 和の形の行の和
  have sumtot : ∑ j, ∑ n ∈ range M, A.s j M n
      ≤ SD * ∑ j, k.δ j + SZ * ∑ j, k.ζ j + X ^ 2 * ∑ j, k.SF j + (X * m) * ∑ j, k.SM j
        + (hh * m ^ 2) * ∑ j, k.Se j + SW * ∑ j, k.SL j :=
    sum6 fun j _ => by
      have := rows.sumrow j m hm
      rw [← hSD, ← hSZ, ← hSW, ← hX, ← hhh] at this
      linarith
  -- `r′`・`Pg` の組
  have ργ : ∑ n ∈ range M, R.τ * (A.ρ M n + A.γ M n) ^ 2 ≤ 2 * (k.Pr + k.Pg) * X ^ 2 := by
    have per : ∀ n ∈ range M, R.τ * (A.ρ M n + A.γ M n) ^ 2
        ≤ 2 * (R.τ * A.ρ M n ^ 2) + 2 * (R.τ * A.γ M n ^ 2) + 0 * 0 + 0 * 0 + 0 * 0 + 0 * 0 :=
      fun n _ => by nlinarith [mul_nonneg τ0 (sq_nonneg (A.ρ M n - A.γ M n))]
    have s := sum6 per
    have r1 := rows.ρ_sum
    have r2 := rows.γ_sum
    rw [← hX] at r1 r2
    linarith
  have ωs : ∑ n ∈ range M, A.ω M n ≤ k.W * X := by rw [hX]; exact rows.ω_sum
  have WX0 : 0 ≤ k.W * X := mul_nonneg hk.W X0
  have ω2 : ∑ n ∈ range M, A.ω M n ^ 2 ≤ (k.W * X) ^ 2 := by
    have per : ∀ n ∈ range M, A.ω M n ^ 2
        ≤ (k.W * X) * A.ω M n + 0 * 0 + 0 * 0 + 0 * 0 + 0 * 0 + 0 * 0 := fun n hn => by
      have w0 := rows.ω_nonneg n (mem_range.mp hn)
      have le : A.ω M n ≤ k.W * X :=
        (single_le_sum (f := fun n => A.ω M n)
          (fun i hi => rows.ω_nonneg i (mem_range.mp hi)) hn).trans ωs
      have := mul_le_mul_of_nonneg_right le w0
      linarith
    have s := sum6 per
    have := mul_le_mul_of_nonneg_left ωs WX0
    linarith only [s, this]
  have rtot : ∑ n ∈ range M, (2 * ⟪R.x M n, R.r' M n⟫_ℝ + ‖R.r' M n‖ ^ 2
        + 2 * ⟪(R.Z1 n).starProjection (R.x M n + R.r' M n),
            (R.Z1 n).starProjection (R.g M n)⟫_ℝ
        + ‖(R.Z1 n).starProjection (R.g M n)‖ ^ 2)
      ≤ k.gR * SG + k.lamR * SW + (1 + k.xb + 6 * k.τb) * (2 * (k.Pr + k.Pg) * X ^ 2)
        + ((k.xb + 2 * k.θ * k.xb ^ 2 * k.Cg ^ 2) * X ^ 2 + 2 * k.xb * k.Cr * X * m) * c.T
        + 2 * (k.W * X) ^ 2 + (2 * k.xb * X + 2 * k.xa * m) * (k.W * X) := by
    have per : ∀ n ∈ range M, (2 * ⟪R.x M n, R.r' M n⟫_ℝ + ‖R.r' M n‖ ^ 2
          + 2 * ⟪(R.Z1 n).starProjection (R.x M n + R.r' M n),
              (R.Z1 n).starProjection (R.g M n)⟫_ℝ
          + ‖(R.Z1 n).starProjection (R.g M n)‖ ^ 2)
        ≤ k.gR * (R.τ * A.gr M n ^ 2) + k.lamR * ((R.τ + R.b n) * R.Emx M n ^ 2)
          + (1 + k.xb + 6 * k.τb) * (R.τ * (A.ρ M n + A.γ M n) ^ 2)
          + ((k.xb + 2 * k.θ * k.xb ^ 2 * k.Cg ^ 2) * X ^ 2 + 2 * k.xb * k.Cr * X * m) * R.τ
          + 2 * A.ω M n ^ 2 + (2 * k.xb * X + 2 * k.xa * m) * A.ω M n := fun n hn => by
      have hn' := mem_range.mp hn
      have mt := mid_term (R.Z1 n) (R.x M n) (R.r' M n) (R.g M n)
      have em := emx n hn'
      rw [← hX] at em
      have xn : ‖R.x M n‖ ≤ k.xa * R.Emx M n + k.xb * X := by
        have t1 : ‖R.x M n‖ ≤ ‖(2:ℝ) • R.em M n‖ + ‖R.u M n‖ := norm_sub_le _ _
        have t2 : ‖(2:ℝ) • R.em M n‖ = 2 * ‖R.em M n‖ := by
          rw [norm_smul]; norm_num
        have := (uE n).trans (R.En_le_Emx le_rfl)
        unfold RowConsts.xa RowConsts.xb
        linarith
      have sn : ‖R.r' M n‖ + ‖(R.Z1 n).starProjection (R.g M n)‖
          ≤ R.τ * ((A.ρ M n + A.γ M n) + k.Cr * R.Emx M n + k.Cg * A.gr M n) + A.ω M n := by
        have := rows.r_row n hn'
        have := rows.g_row n hn'
        linarith
      have := r_step (m := m) (b := R.b n) hη hθ τ0 hτb xa0 xb0 hk.Cr X0 (E0 n) (hmx n hn'.le)
        (rows.ω_nonneg n hn') (H.b_nonneg n) xn
        (add_nonneg (norm_nonneg _) (norm_nonneg _)) sn
      unfold RowConsts.gR RowConsts.lamR
      linarith
    have s := sum6 per
    rw [← hSW, ← hSG] at s
    have c3 : 0 ≤ 1 + k.xb + 6 * k.τb := by positivity
    have c4 : 0 ≤ (k.xb + 2 * k.θ * k.xb ^ 2 * k.Cg ^ 2) * X ^ 2 + 2 * k.xb * k.Cr * X * m := by
      have := hk.Cr
      positivity
    have c6 : 0 ≤ 2 * k.xb * X + 2 * k.xa * m := by positivity
    have t3 := mul_le_mul_of_nonneg_left ργ c3
    have t4 := mul_le_mul_of_nonneg_left sτT c4
    have t6 := mul_le_mul_of_nonneg_left ωs c6
    linarith
  -- `q′`・`d` の組と、全部の 1 歩
  have per : ∀ n ∈ range M, R.S M n + (R.Φ (n + 1) - R.Φ n)
      ≤ 1 * (stage R M n + 2 * ⟪R.u M (n + 1), R.d M n⟫_ℝ)
        + 1 * (2 * ⟪R.x M n, R.r' M n⟫_ℝ + ‖R.r' M n‖ ^ 2
          + 2 * ⟪(R.Z1 n).starProjection (R.x M n + R.r' M n),
              (R.Z1 n).starProjection (R.g M n)⟫_ℝ
          + ‖(R.Z1 n).starProjection (R.g M n)‖ ^ 2)
        + (2 * m) * ‖R.q' n‖ + 0 * 0 + 0 * 0 + 0 * 0 := fun n hn => by
    have hn' := mem_range.mp hn
    have e1 : R.u M (n + 1) = ((R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) - R.c1 M n)
        + (R.q' n + R.d M n) := by
      simp only [Run.u, Run.d, H.step_eq n (lt_of_lt_of_le hn' hM)]; abel
    have et := end_term e1 rfl
    have u1 := (uE (n + 1)).trans (hm (n + 1) hn')
    have q1 := mul_le_mul_of_nonneg_right u1 (norm_nonneg (R.q' n))
    unfold Run.S stage
    linarith
  have s := sum6 per
  have sd : ∑ n ∈ range M, (stage R M n + 2 * ⟪R.u M (n + 1), R.d M n⟫_ℝ)
      ≤ ∑ i, ∑ n ∈ range M, A.t i M n + ∑ j, ∑ n ∈ range M, A.s j M n := by
    have e : ∑ n ∈ range M, (stage R M n + 2 * ⟪R.u M (n + 1), R.d M n⟫_ℝ)
        = ∑ n ∈ range M, (stage R M n + dterm R M n) := by
      rw [sum_add_distrib, sum_add_distrib, dterm_sum R M rows.d_last]
    have le := sum_le_sum fun n hn => rows.split n (mem_range.mp hn)
    have sw : ∑ n ∈ range M, (∑ i, A.t i M n + ∑ j, A.s j M n)
        = ∑ i, ∑ n ∈ range M, A.t i M n + ∑ j, ∑ n ∈ range M, A.s j M n := by
      rw [sum_add_distrib]
      congr 1 <;> exact sum_comm
    rw [e]; rw [sw] at le; exact le
  -- 射影の残り：`Σ‖q′_n‖ ≤ C_qT·h^θ·m + QX`
  have hθ1 : R.h ≤ hh := by
    rw [hhh]
    calc R.h = R.h ^ (1:ℝ) := (rpow_one _).symm
      _ ≤ _ := rpow_le_rpow_of_exponent_ge H.h_pos h1 hfit.θ_le
  have qs : ∑ n ∈ range M, ‖R.q' n‖ ≤ k.Cq * (c.T * (hh * m)) + k.Q * X := by
    have per : ∀ n ∈ range M, ‖R.q' n‖
        ≤ (k.Cq * (hh * m)) * R.τ + 1 * A.ωq M n + 0 * 0 + 0 * 0 + 0 * 0 + 0 * 0 := fun n hn => by
      have hn' := mem_range.mp hn
      have q := rows.q_row n hn'
      have e1 : R.h * R.Emx M n ≤ hh * m := mul_le_mul hθ1 (hmx n hn'.le) (E0 n) hh0
      have e2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left e1 τ0) hk.Cq
      linarith
    have s := sum6 per
    have w := rows.ωq_sum
    rw [← hX] at w
    have t := mul_le_mul_of_nonneg_left sτT (mul_nonneg hk.Cq (mul_nonneg hh0 m0))
    linarith
  have tq := mul_le_mul_of_nonneg_left qs (by positivity : (0:ℝ) ≤ 2 * m)
  -- 定数の合わせ
  have F1 := mul_le_mul_of_nonneg_right hfit.diss SD0
  have F2 := mul_le_mul_of_nonneg_right hfit.zeta SZ0
  have F3 := mul_le_mul_of_nonneg_right hfit.CF (sq_nonneg X)
  have F4 := mul_le_mul_of_nonneg_right hfit.CM (mul_nonneg X0 m0)
  have F5 := mul_le_mul_of_nonneg_right hfit.Ce (mul_nonneg hh0 (sq_nonneg m))
  have F6 := mul_le_mul_of_nonneg_right hfit.CL SW0
  have F7 := mul_le_mul_of_nonneg_left dissG gtot0
  have G1 : k.gtot * SG = 2 * k.η * SG * ∑ _i : ι, (1:ℝ) + k.gR * SG := by
    unfold RowConsts.gtot; ring
  unfold RowConsts.CFv at F3
  unfold RowConsts.CMv at F4
  unfold RowConsts.Cev at F5
  unfold RowConsts.CLv at F6
  linarith only [F1, F2, F3, F4, F5, F6, F7, G1, s, sd, rowtot, sumtot, rtot, tq]

/-- **定理（行 → (Rem)）**：`Core` の (Rem) のほかの欄と、行ごとの仮定 `Rows` から、`Core.Rem` の文。
定数は `Fits`（`C_F`・`C_M`・`C_e`・`C_L` が行の定数の式以上、散逸の取り分の和が `½` 以下）。 -/
theorem rem_of_rows {ι κ : Type} [Fintype ι] [Fintype κ] {c : Consts} (hc : c.Valid)
    {k : RowConsts ι κ} (hk : k.Valid) (hfit : Fits c k) {R : Run V} (H : CoreNoRem c R)
    (hτb : R.τ ≤ k.τb) (h1 : R.h ≤ 1) {A : RowData ι κ} (rows : Rows c k R A) : RemGoal c R :=
  fun M hM win m hm => rem_at hc hk hfit H hτb h1 hM (rows M hM win) m hm

/-- **系**：行の仮定から `Core`（`ConvergenceChain.convergence` の仮定）。 -/
theorem core_of_rows {ι κ : Type} [Fintype ι] [Fintype κ] {c : Consts} (hc : c.Valid)
    {k : RowConsts ι κ} (hk : k.Valid) (hfit : Fits c k) {R : Run V} (H : CoreNoRem c R)
    (hτb : R.τ ≤ k.τb) (h1 : R.h ≤ 1) {A : RowData ι κ} (rows : Rows c k R A) : Core c R :=
  { h_pos := H.h_pos, S_lo := H.S_lo, S_hi := H.S_hi, horizon := H.horizon,
    R_nonneg := H.R_nonneg, R_small := H.R_small, Nsw_nonneg := H.Nsw_nonneg,
    Nsw_small := H.Nsw_small, b_nonneg := H.b_nonneg, b_sum := H.b_sum,
    Φ_nonneg := H.Φ_nonneg, a_nonneg := H.a_nonneg, step_eq := H.step_eq,
    stage_eq := H.stage_eq, ym_mem := H.ym_mem, cm_mem := H.cm_mem, init := H.init, T := H.T,
    Rem := rem_of_rows hc hk hfit H hτb h1 rows }

/-! ## 6. 紙の行の名前（187 との対応）

定理 `rem_of_rows` は、行の名前の型 `ι`・`κ` が何でも成る。下は、187 の今の版の行を名前にした型で、
`rem_187` は定理をその型に当てただけの物（どの行が `RowsAt.row`・`RowsAt.sumrow` の欄に入るかの記録）。
`r′`（3.3 節）・`Pg`（3.2・3.3 節）・`q′`（5.1 節）・Korn（定理 K）・段の誤差（6 節の 4′ 行）は、
`RowsAt` の自分の欄を持つので、ここには無い。 -/

/-- 187 の、1 歩の形の行（`RowsAt.row` に入る物）。 -/
inductive Row187
  /-- 5 節の表「中点・2 つの曲線・動く相手」（186 (S3)(S5)）：`Cτ·τ²`、r の分 `Cτ𝓔` -/
  | mid
  /-- 5 節の表「Θ」（186 (S6)） -/
  | theta
  /-- 5 節の表「界面の力と運び」（186 (S1)）：`Φ` の差に畳んだ残り `Cτ𝓔²` -/
  | force
  /-- 5 節の補題 (K-c)「両端の平均のずれ × 節点のすべり」：`Cτ𝓔(max_{k≤n}𝓔_k + h⁴ + τ²)`（残差が在る時は `+ S_t`） -/
  | kc
  /-- 5 節の表「升目から足したほかの行」の 5 行と、「段の弱い形で落ちる応力の項」
  〔`Cτh^{5+δ}‖∇e_m‖ + Cτh^{1/2}‖∂_sξ_θ‖‖∇e_m‖`〕、予測の曲線のずれの「η のほかの分」〔率 `Ch^{1/2}` と `Ch⁴max𝓔`〕：
  散逸 ＋ `Cτ·max_{k≤n}𝓔_k²` -/
  | grid
  /-- 5 節の表「粘性・曲線の式の整合」（4 節、3.4 節の末の `K*q`）：`Cτh⁴(‖∇e_m‖ + 𝓔)` -/
  | visc
  /-- 5 節の表「求積」（(Q) 求積【仮 9】）：`Cτh⁴‖∇e_m‖ + Cτ(h⁴ + h𝓔)‖e_m‖` -/
  | quad
  /-- 3.3 節の「対」の表（段の整合 `⟨e_m, θ_m − θ_n⟩`）：`Cτ(h^{4.5}‖e_m‖ + h⁵‖∇e_m‖)` -/
  | pair
  /-- 3.3 節の表の、段の `∇π̂` の 2 行と (★) の ℓ に足される分 -/
  | gradp
  /-- 5.1 節：段の残差 `ρ_n(e_m)`（①：`η_n‖∇e_m‖`・`m_n‖e_m‖`）と、拘束・曲線・面積・Θ の残差（②⑤⑦、接線の残差の表） -/
  | resid
  /-- 3.4 節の表の始めの 3 行（`e_{m′}` × 滑らかな分、粘性、力）。歩を 1 つずらした `dterm` の分 -/
  | dSmooth
  /-- 3.4 節の表の、粘性が違う時の 2 行（r(ξ) の分） -/
  | dXi
  /-- 3.4 節の表の `(τ/h)` の残りと、法線の跳びの 2 次の残り -/
  | dRest
  /-- **率に入る行**：Θ の隙間の、曲線の誤差に比例する分（187 の 3.3 節・5 節の表の Θ の行：
  `CτC_L‖ξ_θ‖_{H¹}`、`‖ξ_θ‖_{H¹} ≤ C(𝓔_n + max_{k<n}𝓔_k + τ² + S_σ + h⁵)`）。
  残差 `R` の側には入れず、1 歩 `Cτ𝓔_n·max_{k≤n}𝓔_k + Cτ𝓔_n(τ² + S_σ + h⁵)` として
  Gronwall の率の側で受ける：`rate_row` で `RowsAt.row` の形（`λ = C`、`β_n = C(τ² + S_σ + h⁵)`）になる -/
  | thetaGap
  deriving DecidableEq

open Row187 in
instance : Fintype Row187 :=
  ⟨{mid, theta, force, kc, grid, visc, quad, pair, gradp, resid, dSmooth, dXi, dRest, thetaGap},
    fun x => by cases x <;> simp⟩

/-- 187 の、和の形の行（`RowsAt.sumrow` に入る物）。 -/
inductive Sum187
  /-- 5 節の補題「予測の曲線のずれ（誤差の分）× 節点のすべり」：
  `ε(散逸 + Σ‖ζ′‖²) + C_εδ_τΣτ𝓔² + Ch^{3/2}max𝓔² + 𝒮·max𝓔` -/
  | slip
  deriving DecidableEq

instance : Fintype Sum187 := ⟨{Sum187.slip}, fun x => by cases x; simp⟩

/-- **率に入る行の形**（`Row187.thetaGap`）：1 歩 `t ≤ Cτ𝓔Ē + Cτ𝓔σ`（`Ē = max_{k≤n}𝓔_k ≥ 𝓔`、`σ = τ² + S_σ + h⁵`）は、
`RowsAt.row` の形で `a = 0`・`β = Cσ`・`κ = 0`・`λ = C`・`f = 0`。だから `rem_of_rows` の中で、`C` は Gronwall の定数 `C_L` に、
`Στβ_n ≤ B X` は `C_M` に入り、足す項 `C_F` と散逸の取り分には入らない。 -/
theorem rate_row {τ b E Ex G C σ t : ℝ} (hτ : 0 ≤ τ) (hb : 0 ≤ b) (hC : 0 ≤ C) (hσ : 0 ≤ σ)
    (hE : 0 ≤ E) (hEx : E ≤ Ex) (h : t ≤ C * τ * (E * Ex) + C * τ * E * σ) :
    t ≤ τ * 0 * G + τ * (C * σ) * Ex + τ * 0 * Ex * G + C * (τ + b) * Ex ^ 2 + 0 := by
  have h1 : 0 ≤ C * (b * Ex ^ 2) := by positivity
  have h2 : C * τ * (E * Ex) ≤ C * τ * (Ex * Ex) :=
    mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hEx (hE.trans hEx)) (mul_nonneg hC hτ)
  have h3 : C * τ * σ * E ≤ C * τ * σ * Ex :=
    mul_le_mul_of_nonneg_left hEx (by positivity)
  linarith

/-- **187 の行の名前での定理**（`rem_of_rows` を `Row187`・`Sum187` に当てた物）。 -/
theorem rem_187 {c : Consts} (hc : c.Valid) {k : RowConsts Row187 Sum187} (hk : k.Valid)
    (hfit : Fits c k) {R : Run V} (H : CoreNoRem c R) (hτb : R.τ ≤ k.τb)
    (h1 : R.h ≤ 1) {A : RowData Row187 Sum187} (rows : Rows c k R A) : RemGoal c R :=
  rem_of_rows hc hk hfit H hτb h1 rows

/-! ## 7. 空でない事

`ConvergenceChain` の例の走り（`V = ℝ`、空間は全部、相手は 0、段の式に整合の残り `τh^p`、`τ = h²`）で、
行の仮定が成る。行は 1 つ（整合：`t = 4τh^p y_m = τ·(4h^p)·‖∇e_m‖`、`‖∇e_m‖ := y_m`）、和の形の行は無い。
Young の割り当て `η = 1/12`（散逸の取り分 `2η + 4η = ½`）で、`C_F = 56`・`C_L = 29`。
**誤差も散逸も 0 でない**。`r′`・`Pg`・`q′`・`d`・残差は 0 で、その欄は `0 ≤ 0`。CREST の走りではない。 -/

/-- 例の行の定数。 -/
noncomputable def exK : RowConsts Unit Empty :=
  { η := 1 / 12, τb := 1, CK := 1, C4 := 1, Cr := 0, Cg := 0, Pr := 0, Pg := 0, W := 0,
    Cq := 0, Q := 0,
    kap := fun _ => 0, lam := fun _ => 0, A := fun _ => 16, B := fun _ => 0, F := fun _ => 0,
    δ := fun _ => 0, ζ := fun _ => 0, SF := fun _ => 0, SM := fun _ => 0, Se := fun _ => 0,
    SL := fun _ => 0 }

/-- 例の定数（`ConvergenceChain.exConsts` の `C_F`・`C_L` を、鎖から出る値に替えた物）。 -/
noncomputable def exC (p : ℝ) : Consts :=
  { exConsts p with CF := 56, CL := 29 }

/-- 例の行の列。 -/
noncomputable def exA (h p : ℝ) : RowData Unit Empty :=
  { gr := fun _ n => exYm h p n, t := fun _ _ n => 4 * (h ^ 2 * h ^ p) * exYm h p n,
    a := fun _ _ _ => 4 * h ^ p, β := fun _ _ _ => 0, f := fun _ _ _ => 0,
    s := fun _ _ _ => 0, ρ := fun _ _ => 0, γ := fun _ _ => 0, ω := fun _ _ => 0,
    ωq := fun _ _ => 0 }

theorem exK_valid : exK.Valid := by
  constructor <;> simp only [exK] <;> norm_num

theorem exC_valid {p : ℝ} (hp : 7 / 2 ≤ p) : (exC p).Valid := by
  constructor <;> simp only [exC, exConsts] <;> norm_num <;> linarith

theorem ex_fits {p : ℝ} : Fits (exC p) exK := by
  constructor <;>
    simp [RowConsts.gtot, RowConsts.gR, RowConsts.CFv, RowConsts.CMv, RowConsts.Cev,
      RowConsts.CLv, RowConsts.lamR, RowConsts.θ, RowConsts.xa, RowConsts.xb, RowConsts.k4,
      exK, exC, exConsts] <;> norm_num

section Example

variable {h p : ℝ} {N : ℕ}

theorem ex_noRem (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) :
    CoreNoRem (exC p) (exRun h p N) := by
  have H := noRem_of_core (ex_core (p := p) hh h1 hN)
  exact ⟨H.h_pos, H.S_lo, H.S_hi, H.horizon, H.R_nonneg, H.R_small, H.Nsw_nonneg, H.Nsw_small,
    H.b_nonneg, H.b_sum, H.Φ_nonneg, H.a_nonneg, H.step_eq, H.stage_eq, H.ym_mem, H.cm_mem,
    H.init, H.T⟩

theorem ex_d (M n : ℕ) : (exRun h p N).d M n = 0 := by
  show (0:ℝ) - 0 = 0
  simp

theorem ex_dterm (M n : ℕ) : dterm (exRun h p N) M n = 0 := by
  cases n with
  | zero => rfl
  | succ k =>
    show 2 * ⟪(exRun h p N).u M (k + 1), (exRun h p N).d M k⟫_ℝ = 0
    rw [ex_d, inner_zero_right, mul_zero]

theorem ex_stage (M n : ℕ) :
    stage (exRun h p N) M n = 4 * (h ^ 2 * h ^ p) * exYm h p n := by
  have cm0 : (exRun h p N).cm M n = 0 := rfl
  have c0 : (exRun h p N).c M n = 0 := rfl
  have L0 : (exRun h p N).L n (exYm h p n) = -(h ^ 2 * h ^ p) * exYm h p n := rfl
  have τ0 : (exRun h p N).τ = h ^ 2 := rfl
  have Φ0 : ∀ j, (exRun h p N).Φ j = 0 := fun _ => rfl
  unfold stage
  rw [cm0, c0, ex_em, L0, τ0, Φ0, Φ0]
  simp only [map_zero, LinearMap.zero_apply, inner_zero_left, sub_zero, mul_zero, sub_self,
    add_zero]
  ring

theorem ex_En (hh : 0 < h) (h1 : h ≤ 1) (M n : ℕ) : (exRun h p N).En M n = exY h p n := by
  have y0 := (ex_Y_pos (p := p) hh h1 n).le
  show √(‖(exRun h p N).u M n‖ ^ 2 + 0) = _
  rw [ex_u, add_zero, Real.norm_of_nonneg y0, Real.sqrt_sq y0]

/-- 例は行の仮定を満たす（`0 < h ≤ 1`・`N h² ≤ 1`）。 -/
theorem ex_rows (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) :
    Rows (exC p) exK (exRun h p N) (exA h p) := by
  intro M hM _
  have H0 := rpow_pos_of_pos hh p
  have h2 : 0 < h ^ 2 := pow_pos hh 2
  have h21 : h ^ 2 ≤ 1 := pow_le_one₀ hh.le h1
  have τe : (exRun h p N).τ = h ^ 2 := rfl
  have Xe : (exRun h p N).X (exC p).p = h ^ p + (h ^ 2) ^ 2 := ex_X
  have r0 : ∀ n, (exRun h p N).r' M n = 0 := fun n => by
    show (2:ℝ) • (0:ℝ) - 0 - 0 - 0 = 0
    simp
  have g0 : ∀ n, (exRun h p N).g M n = 0 := fun _ => rfl
  have q0 : ∀ n, (exRun h p N).q' n = 0 := fun _ => rfl
  refine
    { korn := fun n _ => ?_
      stage_err := fun n _ => ?_
      split := fun n _ => ?_
      row := fun i n _ => ?_
      row_β := fun i n _ => le_refl _
      row_a := fun i => ?_
      row_βsum := fun i => by simp [exA, exK]
      row_f := fun i => by simp [exA, exK]
      sumrow := fun j => j.elim
      r_row := fun n _ => by rw [r0]; simp [exA, exK]
      g_row := fun n _ => by rw [g0]; simp [exA]
      ρ_sum := by simp [exA, exK]
      γ_sum := by simp [exA, exK]
      ω_nonneg := fun n _ => le_refl _
      ω_sum := by simp [exA, exK]
      q_row := fun n _ => by rw [q0]; simp [exA, exK]
      ωq_sum := by simp [exA, exK]
      d_last := fun n _ => ex_d M n }
  · -- Korn
    rw [ex_Ar]
    show exYm h p n ^ 2 ≤ 1 * (exYm h p n * exYm h p n + ‖(exRun h p N).em M n‖ ^ 2)
    nlinarith [sq_nonneg ‖(exRun h p N).em M n‖]
  · -- 段の誤差
    have ym := ex_Ym_pos (p := p) hh h1 n
    have yn := ex_Y_pos (p := p) hh h1 n
    rw [ex_em, ex_En hh h1, Xe, Real.norm_of_nonneg ym.le]
    show exYm h p n ≤ 1 * (exY h p n + h * prevMax ((exRun h p N).En M) n + (h ^ p + (h ^ 2) ^ 2))
    have pre := mul_nonneg hh.le (prevMax_nonneg (f := (exRun h p N).En M) (fun _ => Real.sqrt_nonneg _) n)
    have num : 0 ≤ exY h p n + h ^ 2 * h ^ p := by positivity
    have le1 : exYm h p n ≤ exY h p n + h ^ 2 * h ^ p :=
      div_le_self num (by linarith)
    have le2 : h ^ 2 * h ^ p ≤ h ^ p := by nlinarith
    have : 0 ≤ (h ^ 2) ^ 2 := by positivity
    linarith
  · -- 分け
    rw [ex_stage, ex_dterm]
    simp [exA]
  · -- 行
    rw [τe]
    simp only [exA, exK]
    apply le_of_eq
    ring
  · -- Στa² ≤ 16 X²
    rw [Xe, τe]
    simp only [exA, exK]
    rw [sum_const, card_range, nsmul_eq_mul]
    have Mh : (M:ℝ) * h ^ 2 ≤ 1 :=
      (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) h2.le).trans hN
    have M0 : (0:ℝ) ≤ M := Nat.cast_nonneg M
    have hp2 : 0 ≤ (h ^ p) ^ 2 := sq_nonneg _
    have t1 := mul_le_mul_of_nonneg_right Mh hp2
    have t2 : (h ^ p) ^ 2 ≤ (h ^ p + (h ^ 2) ^ 2) ^ 2 :=
      pow_le_pow_left₀ H0.le (by have : 0 ≤ (h ^ 2) ^ 2 := by positivity
                                 linarith) 2
    nlinarith

/-- 例は、行の仮定から `Core` を満たす（定理を通して）。 -/
theorem ex_core_rows (hp : 7 / 2 ≤ p) (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) :
    Core (exC p) (exRun h p N) :=
  core_of_rows (exC_valid hp) exK_valid ex_fits (ex_noRem hh h1 hN)
    (show h ^ 2 ≤ 1 from pow_le_one₀ hh.le h1) h1 (ex_rows hh h1 hN)

end Example

/-- **空でない事（まとめ）**：行の仮定・(Rem) のほかの欄・定数の合わせを全部満たし、歩の数が 1 以上、
誤差 `𝓔_n` がどの時刻でも正、散逸の和が正の走りが在る。 -/
theorem nonvacuous : ∃ (h : ℝ) (N : ℕ) (R : Run ℝ) (A : RowData Unit Empty), 0 < h ∧ 0 < N ∧ R.N = N ∧
    (exC 4).Valid ∧ exK.Valid ∧ Fits (exC 4) exK ∧ CoreNoRem (exC 4) R ∧ R.τ ≤ exK.τb ∧
    Rows (exC 4) exK R A ∧ (∀ n, 0 < R.Ed n) ∧ 0 < R.Dis N := by
  have h2 : (0:ℝ) < (1 / 2) ^ 2 := by norm_num
  refine ⟨1 / 2, 4, exRun (1 / 2) 4 4, exA (1 / 2) 4, by norm_num, by norm_num, rfl,
    exC_valid (by norm_num), exK_valid, ex_fits,
    ex_noRem (by norm_num) (by norm_num) (by norm_num),
    (show ((1:ℝ) / 2) ^ 2 ≤ 1 by norm_num),
    ex_rows (by norm_num) (by norm_num) (by norm_num), fun n => ?_,
    ex_Dis_pos (by norm_num) (by norm_num) (by norm_num)⟩
  rw [ex_Ed (by norm_num) (by norm_num)]
  exact ex_Y_pos (by norm_num) (by norm_num) n

end CrestFormal.RemChain

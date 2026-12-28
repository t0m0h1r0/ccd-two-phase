import Mathlib
import CrestFormal.BudgetChain

/-! 研究 #842（一覧 8088600351 の 15 番）：**「1 箱の上界 → 全部の箱の 2 乗和」の数え**。
紙はノート 192 の 5 節（(R1)(R2)）・6 節（(R3)）・7 節の頭（(R4) の「最大 → 全部」）・8 節（(R5)(R6)(R7)）の、
「全部」の列を導く行。出る物は `BudgetChain.AllBoxes` の (R1)〜(R7) の欄（全部の箱の列）。

**Lean が確かめるのは数えだけ**：箱ごとの台（セルの集まり・曲線の区間の集まり）と、重なりの上界
（1 つのセル・区間を読む箱の数）から、`Σ_e Σ_{k∈台(e)} a_k ≤ M·Σ_k a_k` と、冪の算数。
1 箱の上界（逆不等式・補題 A・跡・則の外れ）と、局所の量の和が全体のノルム以下である事は、どれも名前つきの仮定で、
紙の札のまま。今の CREST がこの仮定を満たす事は、どの行も Lean の外。帯・最大の列は扱わない。

**(R4) の 2 つの部品 (R4-a)(R4-b) は、ここでは数えず、全部の箱の上界そのものを仮定に置く**（欄 `R4ab`）。前の版の字 `Cτh⁴` は、
数値の曲線の誤差の分を数えておらず、紙の支えが無かった（Issue #892）。今の字 `Cτ(h⁴ + Ξ_n + E_n + U_n)` の紙の支えは 192 の 7 節の
補題 ν1 と、同じ節の「(R4-b) に入る、ほかの分」（`E_n + U_n` の無い前の欄は、紙が支える物より強かった）。

- 1 節：数え（重なりの上界）と、`nrmAll` の形（1 項・2 項・最大 → 全部）。
- 2 節：台・局所の量・定数・1 箱の仮定。
- 3 節：行ごとの定理 (R1)〜(R7) と、`AllBoxes` を出す定理（**丸めの和の仮定つき**：(Z3) を引数に取る。行の定理は (Z3) を使わない。
  丸めの項を右辺に残した定理 L は `BudgetChain.L_all_Ω`、仮定は `AllBoxesΩ`）。
- 4 節：空でない事（2 つの箱が同じセルを読む例。(R2) は等号で、重なりの数 2 が定数 `√2` に出る）。 -/

namespace CrestFormal.BoxCount

open Finset Real BudgetChain

/-! ## 1. 数え -/

/-- **重なりの数え**：箱 `e` の台 `supp e ⊆ S`、どの `k ∈ S` も、それを台に持つ箱は `M` 個以下なら
`Σ_e Σ_{k∈supp e} a_k ≤ M·Σ_{k∈S} a_k`（`a ≥ 0`）。 -/
theorem count {ι κ : Type*} [DecidableEq κ] (B : Finset ι) (S : Finset κ) (supp : ι → Finset κ)
    (a : κ → ℝ) (M : ℝ) (ha : ∀ k ∈ S, 0 ≤ a k) (hsub : ∀ e ∈ B, supp e ⊆ S)
    (hM : ∀ k ∈ S, ((B.filter fun e => k ∈ supp e).card : ℝ) ≤ M) :
    ∑ e ∈ B, ∑ k ∈ supp e, a k ≤ M * ∑ k ∈ S, a k := by
  have e1 : ∀ e ∈ B, ∑ k ∈ supp e, a k = ∑ k ∈ S, if k ∈ supp e then a k else 0 := by
    intro e he
    rw [← sum_filter]
    refine sum_congr ?_ fun _ _ => rfl
    ext k
    simp only [mem_filter]
    exact ⟨fun hk => ⟨hsub e he hk, hk⟩, fun hk => hk.2⟩
  rw [sum_congr rfl e1, sum_comm, mul_sum]
  refine sum_le_sum fun k hk => ?_
  rw [← sum_filter, sum_const, nsmul_eq_mul]
  exact mul_le_mul_of_nonneg_right (hM k hk) (ha k hk)

/-- 箱ごとに `|v_e| ≤ w_e` なら `‖v‖_全 ≤ ‖w‖_全`。 -/
theorem nrmAll_mono {ι : Type*} [Fintype ι] {h : ℝ} (hh : 0 ≤ h) {v w : ι → ℝ}
    (hvw : ∀ e, |v e| ≤ w e) : nrmAll h v ≤ nrmAll h w := by
  unfold nrmAll
  refine mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (sum_le_sum fun e _ => ?_)) hh
  calc v e ^ 2 = |v e| ^ 2 := (sq_abs _).symm
    _ ≤ w e ^ 2 := pow_le_pow_left₀ (abs_nonneg _) (hvw e) 2

/-- **1 箱 → 全部（1 項）**：`|v_e| ≤ α·(Σ_{k∈supp e} a_k²)^{1/2}` と重なり `M` から
`‖v‖_全 ≤ α·M^{1/2}·h·(Σ_{k∈S} a_k²)^{1/2}`。 -/
theorem all_of_box {ι κ : Type*} [Fintype ι] [DecidableEq κ] {h α M : ℝ} (hh : 0 ≤ h)
    (hα : 0 ≤ α) (hM0 : 0 ≤ M) (v : ι → ℝ) (S : Finset κ) (supp : ι → Finset κ) (a : κ → ℝ)
    (hsub : ∀ e, supp e ⊆ S)
    (hM : ∀ k ∈ S, (((univ : Finset ι).filter fun e => k ∈ supp e).card : ℝ) ≤ M)
    (box : ∀ e, |v e| ≤ α * √(∑ k ∈ supp e, a k ^ 2)) :
    nrmAll h v ≤ α * √M * (h * √(∑ k ∈ S, a k ^ 2)) := by
  have T0 : 0 ≤ ∑ k ∈ S, a k ^ 2 := sum_nonneg fun k _ => sq_nonneg _
  have tot : ∑ e, (α * √(∑ k ∈ supp e, a k ^ 2)) ^ 2 ≤ (α * √M * √(∑ k ∈ S, a k ^ 2)) ^ 2 := by
    calc ∑ e, (α * √(∑ k ∈ supp e, a k ^ 2)) ^ 2 = α ^ 2 * ∑ e, ∑ k ∈ supp e, a k ^ 2 := by
          rw [mul_sum]
          exact sum_congr rfl fun e _ => by
            rw [mul_pow, Real.sq_sqrt (sum_nonneg fun k _ => sq_nonneg _)]
      _ ≤ α ^ 2 * (M * ∑ k ∈ S, a k ^ 2) :=
          mul_le_mul_of_nonneg_left
            (count univ S supp _ M (fun k _ => sq_nonneg _) (fun e _ => hsub e) hM) (sq_nonneg α)
      _ = _ := by rw [mul_pow, mul_pow, Real.sq_sqrt hM0, Real.sq_sqrt T0]; ring
  have n0 : 0 ≤ α * √M * √(∑ k ∈ S, a k ^ 2) := by positivity
  calc nrmAll h v ≤ nrmAll h (fun e => α * √(∑ k ∈ supp e, a k ^ 2)) := nrmAll_mono hh box
    _ ≤ h * (α * √M * √(∑ k ∈ S, a k ^ 2)) :=
        mul_le_mul_of_nonneg_left (Real.sqrt_le_iff.mpr ⟨n0, tot⟩) hh
    _ = _ := by ring

/-- **1 箱 → 全部（2 項）**：同じ台の上の 2 つの局所の量 `a`・`b`。Minkowski で 1 項ずつ。 -/
theorem all_of_box2 {ι κ : Type*} [Fintype ι] [DecidableEq κ] {h α β M : ℝ} (hh : 0 ≤ h)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (hM0 : 0 ≤ M) (v : ι → ℝ) (S : Finset κ) (supp : ι → Finset κ)
    (a b : κ → ℝ) (hsub : ∀ e, supp e ⊆ S)
    (hM : ∀ k ∈ S, (((univ : Finset ι).filter fun e => k ∈ supp e).card : ℝ) ≤ M)
    (box : ∀ e, |v e| ≤ α * √(∑ k ∈ supp e, a k ^ 2) + β * √(∑ k ∈ supp e, b k ^ 2)) :
    nrmAll h v ≤ α * √M * (h * √(∑ k ∈ S, a k ^ 2)) + β * √M * (h * √(∑ k ∈ S, b k ^ 2)) := by
  refine (nrmAll_mono hh box).trans ((nrmAll_add hh _ _).trans (add_le_add ?_ ?_))
  · exact all_of_box hh hα hM0 _ S supp a hsub hM fun e =>
      (abs_of_nonneg (mul_nonneg hα (Real.sqrt_nonneg _))).le
  · exact all_of_box hh hβ hM0 _ S supp b hsub hM fun e =>
      (abs_of_nonneg (mul_nonneg hβ (Real.sqrt_nonneg _))).le

/-- **最大 → 全部**（(G2) `N_全 h² ≤ c_𝓔` を使う 1 行）：`|v_e| ≤ b` なら `‖v‖_全 ≤ c_𝓔^{1/2}·b`。 -/
theorem all_of_max {ι : Type*} [Fintype ι] {h cE b : ℝ} (hh : 0 ≤ h) (hb : 0 ≤ b)
    (G2 : (Fintype.card ι : ℝ) * h ^ 2 ≤ cE) (v : ι → ℝ) (hv : ∀ e, |v e| ≤ b) :
    nrmAll h v ≤ √cE * b := by
  have s : ∑ e, v e ^ 2 ≤ (Fintype.card ι : ℝ) * b ^ 2 := by
    calc ∑ e, v e ^ 2 ≤ ∑ _e : ι, b ^ 2 := sum_le_sum fun e _ => by
          rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hv e) 2
      _ = _ := by rw [sum_const, card_univ, nsmul_eq_mul]
  have cE0 : 0 ≤ cE := le_trans (by positivity) G2
  unfold nrmAll
  calc h * √(∑ e, v e ^ 2) = √(h ^ 2 * ∑ e, v e ^ 2) := by
        rw [Real.sqrt_mul (sq_nonneg h), Real.sqrt_sq hh]
    _ ≤ √(cE * b ^ 2) := Real.sqrt_le_sqrt (by
        calc h ^ 2 * ∑ e, v e ^ 2 ≤ h ^ 2 * ((Fintype.card ι : ℝ) * b ^ 2) :=
              mul_le_mul_of_nonneg_left s (sq_nonneg h)
          _ = (Fintype.card ι : ℝ) * h ^ 2 * b ^ 2 := by ring
          _ ≤ cE * b ^ 2 := mul_le_mul_of_nonneg_right G2 (sq_nonneg b))
    _ = _ := by rw [Real.sqrt_mul cE0, Real.sqrt_sq hb]

theorem inv_mul_sq {r h : ℝ} (r0 : 0 < r) (rr : r * r = h) : r⁻¹ * r⁻¹ * h = 1 := by
  subst rr; field_simp

theorem inv_mul_sq' {r h : ℝ} (r0 : 0 < r) (rr : r * r = h) : r⁻¹ * h = r := by
  subst rr; field_simp

theorem rpow_neg_half {h : ℝ} (hh : 0 < h) : h ^ (-(1 / 2) : ℝ) = (√h)⁻¹ := by
  rw [Real.rpow_neg hh.le, ← Real.sqrt_eq_rpow]

/-- **曲線の区間を台に持つ行（6 節の「全部」の数え）**：1 箱
`|v_e| ≤ k[h^{−1/2}(Σ_{Γ_e} g²)^{1/2} + h(Σ_{Γ_e} b²)^{1/2}]`、区間 1 つを読む箱は `M` 個以下、
`hM ≤ w`（紙の `M = CW/h`、`w = CW`）なら
`‖v‖_全 ≤ k·w^{1/2}·[(Σ_Γ g²)^{1/2} + h^{3/2}(Σ_Γ b²)^{1/2}]`。 -/
theorem curve_row {ι σ : Type*} [Fintype ι] [DecidableEq σ] {h k w M : ℝ} (hh : 0 < h)
    (hk : 0 ≤ k) (hM0 : 0 ≤ M) (hw : h * M ≤ w) (v : ι → ℝ) (S : Finset σ)
    (supp : ι → Finset σ) (g b : σ → ℝ) (hsub : ∀ e, supp e ⊆ S)
    (hM : ∀ s ∈ S, (((univ : Finset ι).filter fun e => s ∈ supp e).card : ℝ) ≤ M)
    (box : ∀ e, |v e| ≤ k * (h ^ (-(1 / 2) : ℝ) * √(∑ s ∈ supp e, g s ^ 2)
      + h * √(∑ s ∈ supp e, b s ^ 2))) :
    nrmAll h v ≤ k * √w * (√(∑ s ∈ S, g s ^ 2) + h ^ (3 / 2 : ℝ) * √(∑ s ∈ S, b s ^ 2)) := by
  have r0 : 0 < √h := Real.sqrt_pos.mpr hh
  have rr : √h * √h = h := Real.mul_self_sqrt hh.le
  have q0 : 0 ≤ (√h)⁻¹ := (inv_pos.mpr r0).le
  have e2 : h ^ (3 / 2 : ℝ) = h * √h := by
    rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, rpow_add hh, rpow_one, ← Real.sqrt_eq_rpow]
  have sM : √M ≤ √w * (√h)⁻¹ := by
    rw [← div_eq_mul_inv, le_div_iff₀ r0, ← Real.sqrt_mul hM0]
    exact Real.sqrt_le_sqrt (by rw [mul_comm]; exact hw)
  have t := all_of_box2 hh.le (α := k * (√h)⁻¹) (β := k * h) (mul_nonneg hk q0)
    (mul_nonneg hk hh.le) hM0 v S supp g b hsub hM (fun e => by
      have := box e
      rw [rpow_neg_half hh] at this
      calc |v e| ≤ _ := this
        _ = _ := by ring)
  have G0 := Real.sqrt_nonneg (∑ s ∈ S, g s ^ 2)
  have B0 := Real.sqrt_nonneg (∑ s ∈ S, b s ^ 2)
  have w0 := Real.sqrt_nonneg w
  have a1 : k * (√h)⁻¹ * √M * (h * √(∑ s ∈ S, g s ^ 2)) ≤ k * √w * √(∑ s ∈ S, g s ^ 2) := by
    calc k * (√h)⁻¹ * √M * (h * √(∑ s ∈ S, g s ^ 2))
        ≤ k * (√h)⁻¹ * (√w * (√h)⁻¹) * (h * √(∑ s ∈ S, g s ^ 2)) := by gcongr
      _ = k * √w * √(∑ s ∈ S, g s ^ 2) * ((√h)⁻¹ * (√h)⁻¹ * h) := by ring
      _ = _ := by rw [inv_mul_sq r0 rr, mul_one]
  have a2 : k * h * √M * (h * √(∑ s ∈ S, b s ^ 2))
      ≤ k * √w * (h * √h * √(∑ s ∈ S, b s ^ 2)) := by
    calc k * h * √M * (h * √(∑ s ∈ S, b s ^ 2))
        ≤ k * h * (√w * (√h)⁻¹) * (h * √(∑ s ∈ S, b s ^ 2)) := by gcongr
      _ = k * √w * (h * ((√h)⁻¹ * h) * √(∑ s ∈ S, b s ^ 2)) := by ring
      _ = _ := by rw [inv_mul_sq' r0 rr]
  rw [e2]
  calc nrmAll h v ≤ _ := t
    _ ≤ k * √w * √(∑ s ∈ S, g s ^ 2) + k * √w * (h * √h * √(∑ s ∈ S, b s ^ 2)) :=
        add_le_add a1 a2
    _ = _ := by ring

/-! ## 2. 台・局所の量・定数・1 箱の仮定 -/

/-- 箱ごとの台と、局所の量。`ι` ＝箱、`κ` ＝セル、`σ` ＝曲線の長さ h の区間（歩ごとの曲線を切った物）。 -/
structure Data (ι κ σ : Type*) where
  /-- セルの全部（相 α） -/
  cells : Finset κ
  /-- `S_e`：箱の台の近くのセル（(R2)(R7)） -/
  S : ι → Finset κ
  /-- 歩 `n` の曲線の区間の全部 -/
  segs : ℕ → Finset σ
  /-- `Γ_e`：歩 `n` で、箱のセルが読む区間（Θ の帯の中。(R3)(R5)） -/
  Γ : ℕ → ι → Finset σ
  /-- `Γ ∩ 箱`：歩 `n` で、箱に掛かる区間（(R6)） -/
  Γbox : ℕ → ι → Finset σ
  /-- 区間 1 つを読む箱の数の上界（紙の `CW/h`。h に依る） -/
  MΓ : ℝ
  /-- `‖u_n‖_{L²(K)}`（セルごと） -/
  uK : ℕ → κ → ℝ
  /-- `‖ω_n‖_{L²(K)}`（セルごと） -/
  ωK : ℕ → κ → ℝ
  /-- `‖∂_s e^誤‖_{L²(区間)}` -/
  g3 : ℕ → σ → ℝ
  /-- `sup_{区間}|e^誤|` -/
  v3 : ℕ → σ → ℝ
  /-- `‖∂_s(σ_n·n)‖_{L²(区間)}` -/
  g5 : ℕ → σ → ℝ
  /-- `sup_{区間}|σ_n·n|` -/
  v5 : ℕ → σ → ℝ
  /-- `‖j_n‖_{L²(区間)}` -/
  j : ℕ → σ → ℝ
  /-- `∫_{Γ∩箱}|j_n|ds` -/
  I : ℕ → ι → ℝ
  /-- (R4-a)(R4-b) の分（`e⁰` の一定の分と、曲線に沿った変わり。最大の列だけ半次弱い分） -/
  d4b : ι → ℕ → ℝ

/-- 1 箱の上界と数えの定数（h・τ・歩の数・箱の数に依らない数）。 -/
structure Local where
  /-- (G2) の `c_𝓔` -/
  cE : ℝ
  /-- `S_e` の重なり：1 つのセルを読む箱の数 -/
  mS : ℝ
  /-- `Γ_e` の重なり × h の上界（紙の `CW`） -/
  w : ℝ
  /-- `Γ ∩ 箱` の重なり：1 つの区間に掛かる箱の数 -/
  m6 : ℝ
  /-- (R1) の 1 箱（最大）の定数 -/
  k1 : ℝ
  /-- (R2) の 1 箱の定数 -/
  k2 : ℝ
  /-- (R3) の 1 箱の定数 -/
  k3 : ℝ
  /-- (R3) の曲線の上のノルム：`‖∂_s e^誤‖_Γ` -/
  cg3 : ℝ
  /-- (R3) の曲線の上のノルム：値の項 -/
  cv3 : ℝ
  /-- (R4) の、(R4-a)(R4-b) のほかの 1 箱（最大）の定数 -/
  k4 : ℝ
  /-- (R4-a)(R4-b) の、全部の箱の定数 -/
  k4b : ℝ
  /-- (R5) の 1 箱の定数（局所の分） -/
  k5 : ℝ
  /-- (R5) の、局所でない分（接線のずれ `Eχ′` と帯の端：1 箱 `Ch·s_n`）の定数 -/
  k5' : ℝ
  /-- (R5)：`‖∂_s(σ·n)‖_Γ ≤ γ^{−1/2}s_n` の定数 -/
  cg5 : ℝ
  /-- (R5)：値の項の定数 -/
  cv5 : ℝ
  /-- (R6) の 1 箱の定数 -/
  k6 : ℝ
  /-- (R6) の Cauchy–Schwarz の定数（箱が曲線に掛かる長さ `≤ c_l h`） -/
  cl : ℝ
  /-- (R7) の 1 箱の定数 -/
  k7 : ℝ

/-- 定数の符号と、`BudgetChain.Consts` の `C₁…C₇` との関係（紙の「定数に入れる」の陽の式）。 -/
structure Local.Fits (l : Local) (c : Consts) : Prop where
  mS : 0 ≤ l.mS
  m6 : 0 ≤ l.m6
  k1 : 0 ≤ l.k1
  k2 : 0 ≤ l.k2
  k3 : 0 ≤ l.k3
  cg3 : 0 ≤ l.cg3
  cv3 : 0 ≤ l.cv3
  k4 : 0 ≤ l.k4
  k4b : 0 ≤ l.k4b
  k5 : 0 ≤ l.k5
  k5' : 0 ≤ l.k5'
  cg5 : 0 ≤ l.cg5
  cv5 : 0 ≤ l.cv5
  k6 : 0 ≤ l.k6
  cl : 0 ≤ l.cl
  k7 : 0 ≤ l.k7
  /-- `C₁ ≥ c_𝓔^{1/2}k₁` -/
  C1 : √l.cE * l.k1 ≤ c.C1
  /-- `C₂ ≥ k₂·m_S^{1/2}` -/
  C2 : l.k2 * √l.mS ≤ c.C2
  /-- `C₃ ≥ k₃·w^{1/2}·(c_g + c_v)` -/
  C3 : l.k3 * √l.w * (l.cg3 + l.cv3) ≤ c.C3
  /-- `C₄ ≥ c_𝓔^{1/2}k₄ + k₄ᵇ` -/
  C4 : √l.cE * l.k4 + l.k4b ≤ c.C4
  /-- `C₅ ≥ k₅·w^{1/2}·(c_g + c_v) + c_𝓔^{1/2}k₅′` -/
  C5 : l.k5 * √l.w * (l.cg5 + l.cv5) + √l.cE * l.k5' ≤ c.C5
  /-- `C₆ ≥ k₆·c_l^{1/2}·m₆^{1/2}` -/
  C6 : l.k6 * √l.cl * √l.m6 ≤ c.C6
  /-- `C₇ ≥ k₇·m_S^{1/2}` -/
  C7 : l.k7 * √l.mS ≤ c.C7

/-- **1 箱の仮定**（ノート 192 の 5・6・7 の頭・8 節の、数えの前の行）。どれも紙の札のまま。 -/
structure OneBox {ι κ σ : Type*} [Fintype ι] [DecidableEq κ] [DecidableEq σ]
    (l : Local) (R : Run ι) (X : Data ι κ σ) : Prop where
  /-- **(G2)** `N_全 h² ≤ c_𝓔` -/
  G2 : (Fintype.card ι : ℝ) * R.h ^ 2 ≤ l.cE
  /-- `S_e` はセルの集まり -/
  S_sub : ∀ e, X.S e ⊆ X.cells
  /-- 「`S_e` の重なりは有界」（5 節 (R2)・8 節 (R7)） -/
  S_overlap : ∀ K ∈ X.cells, (((univ : Finset ι).filter fun e => K ∈ X.S e).card : ℝ) ≤ l.mS
  /-- `Γ_e` は歩 `n` の区間の集まり -/
  Γ_sub : ∀ n < R.N, ∀ e, X.Γ n e ⊆ X.segs n
  /-- 「曲線の長さ h の区間 1 つを読む箱は `CW/h` 個以下」（6 節の「全部」） -/
  Γ_overlap : ∀ n < R.N, ∀ s ∈ X.segs n,
    (((univ : Finset ι).filter fun e => s ∈ X.Γ n e).card : ℝ) ≤ X.MΓ
  MΓ_nonneg : 0 ≤ X.MΓ
  /-- `h·(CW/h) ≤ w`（帯の幅 W が有界） -/
  Γ_width : R.h * X.MΓ ≤ l.w
  /-- `Γ ∩ 箱` は歩 `n` の区間の集まり -/
  Γbox_sub : ∀ n < R.N, ∀ e, X.Γbox n e ⊆ X.segs n
  /-- 「重なりは有界」（8 節 (R6)） -/
  Γbox_overlap : ∀ n < R.N, ∀ s ∈ X.segs n,
    (((univ : Finset ι).filter fun e => s ∈ X.Γbox n e).card : ℝ) ≤ l.m6
  /-- 記号の定め（1 節「どれも 0 以上の数」） -/
  A_nonneg : ∀ n, 0 ≤ R.A n
  s_nonneg : ∀ n, 0 ≤ R.s n
  J_nonneg : ∀ n, 0 ≤ R.J n
  Ω_nonneg : ∀ n, 0 ≤ R.Ω n
  /-- 記号の定め -/
  Ξ_nonneg : ∀ n, 0 ≤ R.Ξ n
  /-- **(R1) の 1 箱**（5 節）：`|δ_e^{n,1}| ≤ k₁h⁷`（相手の時間 2 次の分の折れ。`D⁵u` が各時刻で有界の時） -/
  R1max : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ l.k1 * R.h ^ (7:ℝ)
  /-- **(R2) の 1 箱**（5 節）：`|δ_e^{n,2}| ≤ k₂h²‖u_{n+1}‖_{L²(S_e)}` -/
  R2box : ∀ n < R.N, ∀ e, |R.d2 e n| ≤ l.k2 * R.h ^ 2 * √(∑ K ∈ X.S e, X.uK (n + 1) K ^ 2)
  /-- セルの L² の和は相の L² 以下：`Σ_K‖u_{n+1}‖²_{L²(K)} ≤ U_{n+1}²` -/
  R2cells : ∀ n < R.N, ∑ K ∈ X.cells, X.uK (n + 1) K ^ 2 ≤ R.U (n + 1) ^ 2
  /-- **(R3) の 1 箱の形**（6 節）：
  `|δ_e^{n,3}| ≤ k₃[h^{−1/2}‖∂_se^誤‖_{L²(Γ_e)} + h·sup_{Γ_e}|e^誤|]`
  （`sup_{Γ_e}` は、区間ごとの sup の 2 乗和の平方根で上から抑えた形。`d3` は、`e^誤` の接線のずれの分を `d4` へ移した物と
  読む：7 節の表の (R4-d)） -/
  R3box : ∀ n < R.N, ∀ e, |R.d3 e n| ≤ l.k3 * (R.h ^ (-(1 / 2) : ℝ)
    * √(∑ s ∈ X.Γ n e, X.g3 n s ^ 2) + R.h * √(∑ s ∈ X.Γ n e, X.v3 n s ^ 2))
  /-- **曲線の上のノルム**（6 節）：`‖∂_se^誤‖_{L²(Γ)} ≤ c_gτh^{−1/2}(A_n + E_n)` -/
  R3curve_g : ∀ n < R.N, √(∑ s ∈ X.segs n, X.g3 n s ^ 2)
    ≤ l.cg3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)
  /-- 同、値の項：`(Σ_区間 sup²)^{1/2} ≤ c_vτh^{−1}E_n`
  （区間ごとの逆不等式 `sup ≤ Ch^{−1/2}‖·‖_{L²(区間)}` と `‖e^誤‖_{L²(Γ)} ≤ Cτh^{−1/2}E_n`） -/
  R3curve_v : ∀ n < R.N, √(∑ s ∈ X.segs n, X.v3 n s ^ 2) ≤ l.cv3 * R.τ * R.h ^ (-1:ℝ) * R.E n
  /-- **(R4) の、(R4-a)(R4-b) のほかの 1 箱**（7 節の頭）：最大が `k₄τ(X_n + Ξ_n)` 以下 -/
  R4max : ∀ n < R.N, ∀ e, |R.d4 e n - X.d4b e n| ≤ l.k4 * R.τ * (R.X n + R.Ξ n)
  /-- **(R4-a)(R4-b) の全部の箱**（7 節の表。ここでは数えない：**全部の箱の上界そのものを仮定に置く**）：
  `≤ k₄ᵇτ(h⁴ + Ξ_n + (E_n + U_n) + h^{1/2}A_n)`。曲線の誤差 `Ξ_n` の項の無い前の字は、紙の支えが無かった（Issue #892）。
  今の字の支えは 192 の補題 ν1 と「ほかの分」（(R4-b)）、(R4-a) の行（`h^{1/2}E_n` は `E_n` の内） -/
  R4ab : ∀ n < R.N, nrmAll R.h (fun e => X.d4b e n)
    ≤ l.k4b * R.τ * (R.h ^ (4:ℝ) + R.Ξ n + (R.E n + R.U n) + R.h ^ (1 / 2 : ℝ) * R.A n)
  /-- **(R5) の 1 箱**（8 節。`e^σ` の分。法線の残差 `σ_n·n` と、接線の残差の 2 次の項 `g₂`）：局所の分
  `k₅[h^{−1/2}‖∂_se^σ‖_{L²(Γ_e)} + h·sup_{Γ_e}|e^σ|]` に、局所でない分（接線のずれ `Eχ′` と帯の端）`k₅′h·s_n` を足す。
  `s` は 192 の `s_n + t_n` と読む -/
  R5box : ∀ n < R.N, ∀ e, |R.d5 e n| ≤ l.k5 * (R.h ^ (-(1 / 2) : ℝ)
    * √(∑ s ∈ X.Γ n e, X.g5 n s ^ 2) + R.h * √(∑ s ∈ X.Γ n e, X.v5 n s ^ 2))
    + l.k5' * R.h * R.s n
  /-- `‖∂_se^σ‖_Γ ≤ c_g(s_n + t_n)`（`γ^{−1/2}` は定数の中） -/
  R5curve_g : ∀ n < R.N, √(∑ s ∈ X.segs n, X.g5 n s ^ 2) ≤ l.cg5 * R.s n
  /-- 値の項：`(Σ_区間 sup²)^{1/2} ≤ c_vh^{−1/2}s_n`（区間ごとの逆不等式と `‖σ_n·n‖_Γ ≤ s_n`） -/
  R5curve_v : ∀ n < R.N, √(∑ s ∈ X.segs n, X.v5 n s ^ 2)
    ≤ l.cv5 * R.h ^ (-(1 / 2) : ℝ) * R.s n
  /-- **(R6) の 1 箱**（8 節）：`|δ_e^{n,6}| ≤ k₆h^{−2}∫_{Γ∩箱}|j_n|ds` -/
  R6box : ∀ n < R.N, ∀ e, |R.d6 e n| ≤ l.k6 * R.h ^ (-2:ℝ) * X.I n e
  /-- (R6) の Cauchy–Schwarz：`(∫_{Γ∩箱}|j|)² ≤ c_lh∫_{Γ∩箱}j²` -/
  R6cs : ∀ n < R.N, ∀ e, X.I n e ^ 2 ≤ l.cl * R.h * ∑ s ∈ X.Γbox n e, X.j n s ^ 2
  /-- `Σ_区間‖j_n‖²_{L²(区間)} ≤ J_n²` -/
  R6curve : ∀ n < R.N, ∑ s ∈ X.segs n, X.j n s ^ 2 ≤ R.J n ^ 2
  /-- **(R7) の 1 箱**（8 節）：`|δ_e^{n,7}| ≤ k₇h^{−2}‖ω_n‖_{L²(S_e)}` -/
  R7box : ∀ n < R.N, ∀ e, |R.d7 e n| ≤ l.k7 * R.h ^ (-2:ℝ) * √(∑ K ∈ X.S e, X.ωK n K ^ 2)
  /-- `Σ_K‖ω_n‖²_{L²(K)} ≤ Ω_n²` -/
  R7cells : ∀ n < R.N, ∑ K ∈ X.cells, X.ωK n K ^ 2 ≤ R.Ω n ^ 2

/-! ## 3. 行ごとの定理 -/

section Rows

variable {ι κ σ : Type*} [Fintype ι] [DecidableEq κ] [DecidableEq σ]
  {c : Consts} {l : Local} {R : Run ι} {X : Data ι κ σ}

omit [Fintype ι] in
theorem X_ge (B : Base c R) (n : ℕ) : R.h ^ (4:ℝ) ≤ R.X n := by
  have h3 := (rpow_pos_of_pos B.h_pos (-3:ℝ)).le
  have := mul_nonneg (mul_nonneg h3 (B.E_nonneg n)) (B.U_nonneg (n + 1))
  have := B.E_nonneg n
  have := B.U_nonneg n
  have := B.U_nonneg (n + 1)
  unfold Run.X
  linarith

omit [Fintype ι] in
theorem τ_nonneg (hc : c.Valid) (B : Base c R) : 0 ≤ R.τ :=
  le_trans (mul_nonneg hc.c1.le (sq_nonneg _)) B.G1.1

/-- **(R1) 全部**：最大から 1 行（(G2)）。 -/
theorem row1 (hl : l.Fits c) (B : Base c R) (H : OneBox l R X) (n : ℕ) (hn : n < R.N) :
    nrmAll R.h (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ) := by
  have p7 := (rpow_pos_of_pos B.h_pos (7:ℝ)).le
  calc nrmAll R.h (fun e => R.d1 e n) ≤ √l.cE * (l.k1 * R.h ^ (7:ℝ)) :=
        all_of_max B.h_pos.le (mul_nonneg hl.k1 p7) H.G2 _ (H.R1max n hn)
    _ = √l.cE * l.k1 * R.h ^ (7:ℝ) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right hl.C1 p7

/-- **(R2) 全部**：`S_e` の重なりの数え。 -/
theorem row2 (hl : l.Fits c) (B : Base c R) (H : OneBox l R X) (n : ℕ) (hn : n < R.N) :
    nrmAll R.h (fun e => R.d2 e n) ≤ c.C2 * R.h ^ (3:ℝ) * R.U (n + 1) := by
  have hh := B.h_pos
  have U0 := B.U_nonneg (n + 1)
  have e3 : R.h ^ (3:ℝ) = R.h ^ 2 * R.h := by
    rw [show (3:ℝ) = ((3:ℕ):ℝ) by norm_num, rpow_natCast]; ring
  have sU : √(∑ K ∈ X.cells, X.uK (n + 1) K ^ 2) ≤ R.U (n + 1) :=
    Real.sqrt_le_iff.mpr ⟨U0, H.R2cells n hn⟩
  calc nrmAll R.h (fun e => R.d2 e n)
      ≤ l.k2 * R.h ^ 2 * √l.mS * (R.h * √(∑ K ∈ X.cells, X.uK (n + 1) K ^ 2)) :=
        all_of_box hh.le (mul_nonneg hl.k2 (sq_nonneg _)) hl.mS _ X.cells X.S _ H.S_sub
          H.S_overlap (H.R2box n hn)
    _ ≤ l.k2 * R.h ^ 2 * √l.mS * (R.h * R.U (n + 1)) := by
        have := hl.k2
        gcongr
    _ = l.k2 * √l.mS * (R.h ^ (3:ℝ) * R.U (n + 1)) := by rw [e3]; ring
    _ ≤ c.C2 * (R.h ^ (3:ℝ) * R.U (n + 1)) :=
        mul_le_mul_of_nonneg_right hl.C2 (mul_nonneg (rpow_pos_of_pos hh _).le U0)
    _ = _ := by ring

/-- **(R3) 全部**：区間を読む箱の数 `CW/h` の数え（余り 0 の行）。 -/
theorem row3 (hc : c.Valid) (hl : l.Fits c) (B : Base c R) (H : OneBox l R X) (n : ℕ)
    (hn : n < R.N) :
    nrmAll R.h (fun e => R.d3 e n) ≤ c.C3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n) := by
  have hh := B.h_pos
  have τ0 := τ_nonneg hc B
  have A0 := H.A_nonneg n
  have E0 := B.E_nonneg n
  have pm := (rpow_pos_of_pos hh (-(1 / 2) : ℝ)).le
  have p32 := (rpow_pos_of_pos hh (3 / 2 : ℝ)).le
  have w0 := Real.sqrt_nonneg l.w
  have ee : R.h ^ (3 / 2 : ℝ) * R.h ^ (-1:ℝ) ≤ R.h ^ (-(1 / 2) : ℝ) := by
    rw [← rpow_add hh]
    exact rpow_le_rpow_of_exponent_ge hh B.h_le_one (by norm_num)
  have v : R.h ^ (3 / 2 : ℝ) * (l.cv3 * R.τ * R.h ^ (-1:ℝ) * R.E n)
      ≤ l.cv3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n) := by
    calc R.h ^ (3 / 2 : ℝ) * (l.cv3 * R.τ * R.h ^ (-1:ℝ) * R.E n)
        = l.cv3 * R.τ * R.E n * (R.h ^ (3 / 2 : ℝ) * R.h ^ (-1:ℝ)) := by ring
      _ ≤ l.cv3 * R.τ * R.E n * R.h ^ (-(1 / 2) : ℝ) :=
          mul_le_mul_of_nonneg_left ee (mul_nonneg (mul_nonneg hl.cv3 τ0) E0)
      _ = l.cv3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * R.E n := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (by linarith)
          (mul_nonneg (mul_nonneg hl.cv3 τ0) pm)
  have rhs0 : 0 ≤ R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n) :=
    mul_nonneg (mul_nonneg τ0 pm) (by linarith)
  calc nrmAll R.h (fun e => R.d3 e n)
      ≤ l.k3 * √l.w * (√(∑ s ∈ X.segs n, X.g3 n s ^ 2)
          + R.h ^ (3 / 2 : ℝ) * √(∑ s ∈ X.segs n, X.v3 n s ^ 2)) :=
        curve_row hh hl.k3 H.MΓ_nonneg H.Γ_width _ (X.segs n) (X.Γ n) _ _ (H.Γ_sub n hn)
          (H.Γ_overlap n hn) (H.R3box n hn)
    _ ≤ l.k3 * √l.w * (l.cg3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)
          + l.cv3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)) :=
        mul_le_mul_of_nonneg_left (add_le_add (H.R3curve_g n hn)
          ((mul_le_mul_of_nonneg_left (H.R3curve_v n hn) p32).trans v))
          (mul_nonneg hl.k3 w0)
    _ = l.k3 * √l.w * (l.cg3 + l.cv3) * (R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)) := by
        ring
    _ ≤ c.C3 * (R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)) :=
        mul_le_mul_of_nonneg_right hl.C3 rhs0
    _ = _ := by ring

/-- **(R4) 全部**：(R4-a)(R4-b) のほかは最大から 1 行（(G2)）、(R4-a)(R4-b) は全部の箱の仮定のまま足す。 -/
theorem row4 (hc : c.Valid) (hl : l.Fits c) (B : Base c R) (H : OneBox l R X) (n : ℕ)
    (hn : n < R.N) : nrmAll R.h (fun e => R.d4 e n)
      ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n) := by
  have hh := B.h_pos
  have τ0 := τ_nonneg hc B
  have E0 := B.E_nonneg n
  have Ξ0 := H.Ξ_nonneg n
  have ph := (rpow_pos_of_pos hh (1 / 2 : ℝ)).le
  have A0 : 0 ≤ R.h ^ (1 / 2 : ℝ) * R.A n := mul_nonneg ph (H.A_nonneg n)
  have X4 : R.h ^ (4:ℝ) + (R.E n + R.U n) ≤ R.X n := by
    have h3 := (rpow_pos_of_pos hh (-3:ℝ)).le
    have := mul_nonneg (mul_nonneg h3 E0) (B.U_nonneg (n + 1))
    have := B.U_nonneg (n + 1)
    unfold Run.X
    linarith
  have X0 : 0 ≤ R.X n := (rpow_pos_of_pos hh _).le.trans (X_ge B n)
  obtain ⟨Y, hY⟩ : ∃ Y, Y = R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n := ⟨_, rfl⟩
  have Y0 : 0 ≤ Y := by rw [hY]; linarith
  have sp : (fun e => R.d4 e n) = fun e => (R.d4 e n - X.d4b e n) + X.d4b e n := by
    funext e; ring
  rw [sp, ← hY]
  calc nrmAll R.h (fun e => (R.d4 e n - X.d4b e n) + X.d4b e n)
      ≤ nrmAll R.h (fun e => R.d4 e n - X.d4b e n) + nrmAll R.h (fun e => X.d4b e n) :=
        nrmAll_add hh.le _ _
    _ ≤ √l.cE * (l.k4 * R.τ * Y) + l.k4b * R.τ * Y :=
        add_le_add
          (all_of_max hh.le (mul_nonneg (mul_nonneg hl.k4 τ0) Y0) H.G2 _ fun e =>
            (H.R4max n hn e).trans (mul_le_mul_of_nonneg_left (by rw [hY]; linarith)
              (mul_nonneg hl.k4 τ0)))
          ((H.R4ab n hn).trans (mul_le_mul_of_nonneg_left (by rw [hY]; linarith)
            (mul_nonneg hl.k4b τ0)))
    _ = (√l.cE * l.k4 + l.k4b) * (R.τ * Y) := by ring
    _ ≤ c.C4 * (R.τ * Y) := mul_le_mul_of_nonneg_right hl.C4 (mul_nonneg τ0 Y0)
    _ = _ := by ring

/-- **(R5) 全部**：局所の分は (R3) と同じ数え、局所でない分は最大から 1 行（(G2)）。 -/
theorem row5 (hl : l.Fits c) (B : Base c R) (H : OneBox l R X) (n : ℕ) (hn : n < R.N) :
    nrmAll R.h (fun e => R.d5 e n) ≤ c.C5 * R.s n := by
  have hh := B.h_pos
  have s0 := H.s_nonneg n
  have p32 := (rpow_pos_of_pos hh (3 / 2 : ℝ)).le
  have pm := (rpow_pos_of_pos hh (-(1 / 2) : ℝ)).le
  have w0 := Real.sqrt_nonneg l.w
  have ee : R.h ^ (3 / 2 : ℝ) * R.h ^ (-(1 / 2) : ℝ) ≤ 1 := by
    rw [← rpow_add hh]
    exact rpow_le_one hh.le B.h_le_one (by norm_num)
  have v : R.h ^ (3 / 2 : ℝ) * (l.cv5 * R.h ^ (-(1 / 2) : ℝ) * R.s n) ≤ l.cv5 * R.s n := by
    calc R.h ^ (3 / 2 : ℝ) * (l.cv5 * R.h ^ (-(1 / 2) : ℝ) * R.s n)
        = l.cv5 * R.s n * (R.h ^ (3 / 2 : ℝ) * R.h ^ (-(1 / 2) : ℝ)) := by ring
      _ ≤ l.cv5 * R.s n * 1 := mul_le_mul_of_nonneg_left ee (mul_nonneg hl.cv5 s0)
      _ = _ := mul_one _
  obtain ⟨f, hf⟩ : ∃ f : ι → ℝ, f = fun e => l.k5 * (R.h ^ (-(1 / 2) : ℝ)
      * √(∑ s ∈ X.Γ n e, X.g5 n s ^ 2) + R.h * √(∑ s ∈ X.Γ n e, X.v5 n s ^ 2)) := ⟨_, rfl⟩
  have f0 : ∀ e, 0 ≤ f e := fun e => by
    rw [hf]
    exact mul_nonneg hl.k5 (add_nonneg (mul_nonneg pm (Real.sqrt_nonneg _))
      (mul_nonneg hh.le (Real.sqrt_nonneg _)))
  have loc : nrmAll R.h f ≤ l.k5 * √l.w * (l.cg5 + l.cv5) * R.s n := by
    calc nrmAll R.h f
        ≤ l.k5 * √l.w * (√(∑ s ∈ X.segs n, X.g5 n s ^ 2)
            + R.h ^ (3 / 2 : ℝ) * √(∑ s ∈ X.segs n, X.v5 n s ^ 2)) :=
          curve_row hh hl.k5 H.MΓ_nonneg H.Γ_width _ (X.segs n) (X.Γ n) _ _ (H.Γ_sub n hn)
            (H.Γ_overlap n hn) fun e => by rw [abs_of_nonneg (f0 e), hf]
      _ ≤ l.k5 * √l.w * (l.cg5 * R.s n + l.cv5 * R.s n) :=
          mul_le_mul_of_nonneg_left (add_le_add (H.R5curve_g n hn)
            ((mul_le_mul_of_nonneg_left (H.R5curve_v n hn) p32).trans v))
            (mul_nonneg hl.k5 w0)
      _ = _ := by ring
  have c0 : 0 ≤ l.k5' * R.h * R.s n := mul_nonneg (mul_nonneg hl.k5' hh.le) s0
  have non : nrmAll R.h (fun _ : ι => l.k5' * R.h * R.s n) ≤ √l.cE * l.k5' * R.s n := by
    have t := all_of_max hh.le c0 H.G2 (fun _ : ι => l.k5' * R.h * R.s n)
      fun _ => (abs_of_nonneg c0).le
    have u : √l.cE * (l.k5' * R.h * R.s n) ≤ √l.cE * (l.k5' * 1 * R.s n) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left B.h_le_one hl.k5') s0) (Real.sqrt_nonneg _)
    calc _ ≤ _ := t
      _ ≤ _ := u
      _ = _ := by ring
  calc nrmAll R.h (fun e => R.d5 e n)
      ≤ nrmAll R.h (fun e => f e + l.k5' * R.h * R.s n) :=
        nrmAll_mono hh.le fun e => by rw [hf]; exact H.R5box n hn e
    _ ≤ nrmAll R.h f + nrmAll R.h (fun _ : ι => l.k5' * R.h * R.s n) := nrmAll_add hh.le _ _
    _ ≤ (l.k5 * √l.w * (l.cg5 + l.cv5) + √l.cE * l.k5') * R.s n := by linarith
    _ ≤ _ := mul_le_mul_of_nonneg_right hl.C5 s0

/-- **(R6) 全部**：箱に掛かる区間の重なりの数え。 -/
theorem row6 (hl : l.Fits c) (B : Base c R) (H : OneBox l R X) (n : ℕ) (hn : n < R.N) :
    nrmAll R.h (fun e => R.d6 e n) ≤ c.C6 * R.h ^ (-(1 / 2) : ℝ) * R.J n := by
  have hh := B.h_pos
  have J0 := H.J_nonneg n
  have r0 : 0 < √R.h := Real.sqrt_pos.mpr hh
  have rr : √R.h * √R.h = R.h := Real.mul_self_sqrt hh.le
  have p2 := (rpow_pos_of_pos hh (-2:ℝ)).le
  have e2 : R.h ^ (-2:ℝ) = (√R.h)⁻¹ * (√R.h)⁻¹ * ((√R.h)⁻¹ * (√R.h)⁻¹) := by
    rw [show (-2:ℝ) = -(1 / 2) + -(1 / 2) + (-(1 / 2) + -(1 / 2)) by norm_num, rpow_add hh,
      rpow_add hh, rpow_neg_half hh]
  have box : ∀ e, |R.d6 e n|
      ≤ l.k6 * R.h ^ (-2:ℝ) * √(l.cl * R.h) * √(∑ s ∈ X.Γbox n e, X.j n s ^ 2) := by
    intro e
    have S0 : 0 ≤ ∑ s ∈ X.Γbox n e, X.j n s ^ 2 := sum_nonneg fun s _ => sq_nonneg _
    have i : X.I n e ≤ √(l.cl * R.h) * √(∑ s ∈ X.Γbox n e, X.j n s ^ 2) := by
      rw [← Real.sqrt_mul (mul_nonneg hl.cl hh.le)]
      exact (le_abs_self _).trans (Real.abs_le_sqrt (H.R6cs n hn e))
    calc |R.d6 e n| ≤ l.k6 * R.h ^ (-2:ℝ) * X.I n e := H.R6box n hn e
      _ ≤ l.k6 * R.h ^ (-2:ℝ) * (√(l.cl * R.h) * √(∑ s ∈ X.Γbox n e, X.j n s ^ 2)) :=
          mul_le_mul_of_nonneg_left i (mul_nonneg hl.k6 p2)
      _ = _ := by ring
  have sJ : √(∑ s ∈ X.segs n, X.j n s ^ 2) ≤ R.J n :=
    Real.sqrt_le_iff.mpr ⟨J0, H.R6curve n hn⟩
  have α0 : 0 ≤ l.k6 * R.h ^ (-2:ℝ) * √(l.cl * R.h) :=
    mul_nonneg (mul_nonneg hl.k6 p2) (Real.sqrt_nonneg _)
  calc nrmAll R.h (fun e => R.d6 e n)
      ≤ l.k6 * R.h ^ (-2:ℝ) * √(l.cl * R.h) * √l.m6
          * (R.h * √(∑ s ∈ X.segs n, X.j n s ^ 2)) :=
        all_of_box hh.le α0 hl.m6 _ (X.segs n) (X.Γbox n) _ (H.Γbox_sub n hn)
          (H.Γbox_overlap n hn) box
    _ ≤ l.k6 * R.h ^ (-2:ℝ) * √(l.cl * R.h) * √l.m6 * (R.h * R.J n) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left sJ hh.le)
          (mul_nonneg α0 (Real.sqrt_nonneg _))
    _ = l.k6 * √l.cl * √l.m6 * ((√R.h)⁻¹ * R.J n)
          * (((√R.h)⁻¹ * (√R.h)⁻¹ * R.h) * ((√R.h)⁻¹ * √R.h)) := by
        rw [Real.sqrt_mul hl.cl, e2]; ring
    _ = l.k6 * √l.cl * √l.m6 * (R.h ^ (-(1 / 2) : ℝ) * R.J n) := by
        rw [inv_mul_sq r0 rr, inv_mul_cancel₀ r0.ne', rpow_neg_half hh]; ring
    _ ≤ c.C6 * (R.h ^ (-(1 / 2) : ℝ) * R.J n) :=
        mul_le_mul_of_nonneg_right hl.C6 (mul_nonneg (rpow_pos_of_pos hh _).le J0)
    _ = _ := by ring

/-- **(R7) 全部**：`S_e` の重なりの数え。 -/
theorem row7 (hl : l.Fits c) (B : Base c R) (H : OneBox l R X) (n : ℕ) (hn : n < R.N) :
    nrmAll R.h (fun e => R.d7 e n) ≤ c.C7 * R.h ^ (-1:ℝ) * R.Ω n := by
  have hh := B.h_pos
  have Ω0 := H.Ω_nonneg n
  have p2 := (rpow_pos_of_pos hh (-2:ℝ)).le
  have e1 : R.h ^ (-2:ℝ) * R.h = R.h ^ (-1:ℝ) := by
    rw [← rpow_add_one hh.ne']; norm_num
  have sΩ : √(∑ K ∈ X.cells, X.ωK n K ^ 2) ≤ R.Ω n :=
    Real.sqrt_le_iff.mpr ⟨Ω0, H.R7cells n hn⟩
  have α0 : 0 ≤ l.k7 * R.h ^ (-2:ℝ) := mul_nonneg hl.k7 p2
  calc nrmAll R.h (fun e => R.d7 e n)
      ≤ l.k7 * R.h ^ (-2:ℝ) * √l.mS * (R.h * √(∑ K ∈ X.cells, X.ωK n K ^ 2)) :=
        all_of_box hh.le α0 hl.mS _ X.cells X.S _ H.S_sub H.S_overlap (H.R7box n hn)
    _ ≤ l.k7 * R.h ^ (-2:ℝ) * √l.mS * (R.h * R.Ω n) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left sΩ hh.le)
          (mul_nonneg α0 (Real.sqrt_nonneg _))
    _ = l.k7 * √l.mS * (R.h ^ (-2:ℝ) * R.h * R.Ω n) := by ring
    _ ≤ c.C7 * (R.h ^ (-2:ℝ) * R.h * R.Ω n) := by
        rw [e1]
        exact mul_le_mul_of_nonneg_right hl.C7 (mul_nonneg (rpow_pos_of_pos hh _).le Ω0)
    _ = _ := by rw [e1]; ring

/-- **1 箱の上界 → `BudgetChain.AllBoxes`（全部の箱の列）・丸めの和の仮定つき**（引数 `Z3`。`toAllBoxesΩ` は `Z3` を読まない）。
入力 (N1)(N2)・分け (P1)（`Base`）・曲線の誤差の入力 (N3) と残差の線 (Z1)〜(Z3) は、そのまま渡す（ここでは何も足さない）。 -/
theorem allBoxes_of_oneBox (hc : c.Valid) (hl : l.Fits c) (B : Base c R) (H : OneBox l R X)
    (hq : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2)
    (N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q)
    (Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2))
    (Z2 : ∑ n ∈ range R.N, R.J n ≤ c.KJ * R.h ^ R.p)
    (Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2)) : AllBoxes c R :=
  { toBase := B
    q_range := hq
    N3 := N3
    R1 := row1 hl B H
    R2 := row2 hl B H
    R3 := row3 hc hl B H
    R4 := row4 hc hl B H
    R5 := row5 hl B H
    R6 := row6 hl B H
    R7 := row7 hl B H
    Z1 := Z1
    Z2 := Z2
    Z3 := Z3 }

/-- 定理 L（全部の箱）まで・**丸めの和の仮定つき**（引数 `Z3`）：1 箱の上界と、全部の箱の仮定 `R4ab`・曲線の誤差の入力 (N3) から `F ≤ C·h^q`。
今の仮定で言えるのは `q = p − 1`。`q = p − 1/2` は、証明の無い仮定 (β₂)（Issue #892）の下。 -/
theorem L_all_of_oneBox (hc : c.Valid) (hl : l.Fits c) (B : Base c R) (H : OneBox l R X)
    (hq : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2)
    (N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q)
    (Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2))
    (Z2 : ∑ n ∈ range R.N, R.J n ≤ c.KJ * R.h ^ R.p)
    (Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2)) :
    R.F ≤ c.C * R.h ^ R.q :=
  L_all c hc R (allBoxes_of_oneBox hc hl B H hq N3 Z1 Z2 Z3)

end Rows

/-! ## 4. 空でない事（2 つの箱が同じセルを読む例） -/

section Example

variable {h p : ℝ}

/-- 例の定数：`C₂ = √2`（重なりの数 2 の平方根）、ほかは 1。 -/
noncomputable def exConsts : Consts where
  c1 := 1
  c2 := 1
  T := 1
  C1 := 1
  C2 := √2
  C3 := 1
  C4 := 1
  C5 := 1
  C6 := 1
  C7 := 1
  KA := 1
  KE := 1
  KU := 1
  Ks := 1
  KJ := 1
  KΩ := 1
  KΞ := 1

theorem exConsts_valid : exConsts.Valid := by
  constructor <;> simp [exConsts]

/-- 例の 1 箱の定数：`c_𝓔 = 2`、`S_e` の重なり 2、(R2) の 1 箱の定数 1、ほかの行は 0。 -/
noncomputable def exLocal : Local where
  cE := 2
  mS := 2
  w := 1
  m6 := 1
  k1 := 0
  k2 := 1
  k3 := 0
  cg3 := 0
  cv3 := 0
  k4 := 0
  k4b := 0
  k5 := 0
  k5' := 0
  cg5 := 0
  cv5 := 0
  k6 := 0
  cl := 0
  k7 := 0

theorem exLocal_fits : exLocal.Fits exConsts := by
  constructor <;> simp [exLocal, exConsts]

/-- 例の走り：箱 2 つ（`Bool`）、1 歩、`τ = h²`。(R2) の分だけが 0 でない：`δ_e^{0,2} = h²·h^p`、`U = h^p`。 -/
noncomputable def exRun (h p : ℝ) : Run Bool where
  h := h
  τ := h ^ 2
  N := 1
  p := p
  q := p - 1 / 2
  ρ := 1
  band := ∅
  D := fun _ _ => h ^ 2 * (h ^ 2 * h ^ p)
  M := fun _ _ => 0
  d1 := fun _ _ => 0
  d2 := fun _ _ => h ^ 2 * h ^ p
  d3 := fun _ _ => 0
  d4 := fun _ _ => 0
  d5 := fun _ _ => 0
  d6 := fun _ _ => 0
  d7 := fun _ _ => 0
  A := fun _ => 0
  E := fun _ => 0
  U := fun _ => h ^ p
  Ξ := fun _ => 0
  s := fun _ => 0
  J := fun _ => 0
  Jinf := fun _ => 0
  Ω := fun _ => 0
  Ωband := fun _ => 0
  Ωinf := fun _ => 0

/-- 例の台：セル 1 つ（`Unit`）を 2 つの箱の両方が読む。曲線の区間は無い。 -/
noncomputable def exData (h p : ℝ) : Data Bool Unit Unit where
  cells := univ
  S := fun _ => univ
  segs := fun _ => ∅
  Γ := fun _ _ => ∅
  Γbox := fun _ _ => ∅
  MΓ := 0
  uK := fun _ _ => h ^ p
  ωK := fun _ _ => 0
  g3 := fun _ _ => 0
  v3 := fun _ _ => 0
  g5 := fun _ _ => 0
  v5 := fun _ _ => 0
  j := fun _ _ => 0
  I := fun _ _ => 0
  d4b := fun _ _ => 0

theorem ex_base (hh : 0 < h) (hh1 : h ≤ 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    Base exConsts (exRun h p) := by
  have hpw : 0 < h ^ p := rpow_pos_of_pos hh p
  refine ⟨hh, hh1, hp, ?_, ?_, fun _ => le_rfl, fun _ => hpw.le, ?_, ?_, ?_, ?_⟩
  · show (1:ℝ) * h ^ 2 ≤ h ^ 2 ∧ h ^ 2 ≤ (1:ℝ) * h ^ 2
    rw [one_mul]; exact ⟨le_rfl, le_rfl⟩
  · show ((1:ℕ):ℝ) * h ^ 2 ≤ 1
    rw [Nat.cast_one, one_mul]
    exact pow_le_one₀ hh.le hh1
  · intro e n _
    show (h ^ 2 * (h ^ 2 * h ^ p) - 0) / (1 * h ^ 2) = 0 + h ^ 2 * h ^ p + 0 + 0 + 0 + 0 + 0
    have : h ^ 2 ≠ 0 := by positivity
    field_simp
    ring
  · show ∑ _n ∈ range 1, h ^ 2 * (0:ℝ) ^ 2 ≤ (1:ℝ) ^ 2 * h ^ (2 * p)
    have := (rpow_pos_of_pos hh (2 * p)).le
    simpa using this
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity
  · intro n _
    show h ^ p ≤ 1 * h ^ p
    rw [one_mul]

/-- **1 箱の仮定を全部満たす例**。 -/
theorem ex_oneBox (hh : 0 < h) (hh1 : h ≤ 1) : OneBox exLocal (exRun h p) (exData h p) := by
  have hpw : 0 < h ^ p := rpow_pos_of_pos hh p
  have x0 : 0 ≤ h ^ 2 * h ^ p := by positivity
  have z : nrmAll h (fun _ : Bool => (0:ℝ)) = 0 := by simp [nrmAll]
  refine
    { G2 := ?_, S_sub := fun _ => subset_rfl, S_overlap := ?_,
      Γ_sub := fun _ _ _ => subset_rfl, Γ_overlap := fun _ _ s hs => absurd hs (notMem_empty s),
      MΓ_nonneg := le_rfl, Γ_width := ?_, Γbox_sub := fun _ _ _ => subset_rfl,
      Γbox_overlap := fun _ _ s hs => absurd hs (notMem_empty s),
      A_nonneg := fun _ => le_rfl, s_nonneg := fun _ => le_rfl, J_nonneg := fun _ => le_rfl,
      Ω_nonneg := fun _ => le_rfl, Ξ_nonneg := fun _ => le_rfl,
      R1max := ?_, R2box := ?_, R2cells := ?_, R3box := ?_, R3curve_g := ?_, R3curve_v := ?_,
      R4max := ?_, R4ab := ?_, R5box := ?_, R5curve_g := ?_, R5curve_v := ?_, R6box := ?_,
      R6cs := ?_, R6curve := ?_, R7box := ?_, R7cells := ?_ }
  · show ((Fintype.card Bool : ℕ) : ℝ) * h ^ 2 ≤ 2
    rw [Fintype.card_bool]
    have := pow_le_one₀ hh.le hh1 (n := 2)
    push_cast; linarith
  · intro K _
    show (((univ : Finset Bool).filter fun _ => K ∈ (univ : Finset Unit)).card : ℝ) ≤ 2
    simp
  · show h * 0 ≤ (1:ℝ)
    simp
  · intro n _ e
    show |(0:ℝ)| ≤ 0 * h ^ (7:ℝ)
    simp
  · intro n _ e
    show |h ^ 2 * h ^ p| ≤ 1 * h ^ 2 * √(∑ _K : Unit, (h ^ p) ^ 2)
    simp [Real.sqrt_sq hpw.le, abs_of_nonneg x0]
  · intro n _
    show ∑ _K : Unit, (h ^ p) ^ 2 ≤ (h ^ p) ^ 2
    simp
  · intro n _ e
    show |(0:ℝ)| ≤ 0 * (h ^ (-(1 / 2) : ℝ) * √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2)
      + h * √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2))
    simp
  · intro n _
    show √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2) ≤ 0 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * (0 + 0)
    simp
  · intro n _
    show √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2) ≤ 0 * h ^ 2 * h ^ (-1:ℝ) * 0
    simp
  · intro n _ e
    show |(0:ℝ) - 0| ≤ 0 * h ^ 2 * ((exRun h p).X n + 0)
    simp
  · intro n _
    show nrmAll h (fun _ : Bool => (0:ℝ)) 
      ≤ 0 * h ^ 2 * (h ^ (4:ℝ) + 0 + (0 + h ^ p) + h ^ (1 / 2 : ℝ) * 0)
    rw [z]; simp
  · intro n _ e
    show |(0:ℝ)| ≤ 0 * (h ^ (-(1 / 2) : ℝ) * √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2)
      + h * √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2)) + 0 * h * 0
    simp
  · intro n _
    show √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2) ≤ 0 * 0
    simp
  · intro n _
    show √(∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2) ≤ 0 * h ^ (-(1 / 2) : ℝ) * 0
    simp
  · intro n _ e
    show |(0:ℝ)| ≤ 0 * h ^ (-2:ℝ) * 0
    simp
  · intro n _ e
    show (0:ℝ) ^ 2 ≤ 0 * h * ∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2
    simp
  · intro n _
    show ∑ s ∈ (∅ : Finset Unit), (0:ℝ) ^ 2 ≤ (0:ℝ) ^ 2
    simp
  · intro n _ e
    show |(0:ℝ)| ≤ 0 * h ^ (-2:ℝ) * √(∑ _K : Unit, (0:ℝ) ^ 2)
    simp
  · intro n _
    show ∑ _K : Unit, (0:ℝ) ^ 2 ≤ (0:ℝ) ^ 2
    simp

/-- 例は `AllBoxes` に届く（定理の仮定は同時に成る）。 -/
theorem ex_all (hh : 0 < h) (hh1 : h ≤ 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    AllBoxes exConsts (exRun h p) := by
  refine allBoxes_of_oneBox exConsts_valid exLocal_fits (ex_base hh hh1 hp) (ex_oneBox hh hh1)
    ⟨(by show p - 1 ≤ p - 1 / 2; linarith), le_rfl⟩ ?_ ?_ ?_ ?_
  · show ∑ _n ∈ range 1, h ^ 2 * (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    have := (rpow_pos_of_pos hh (p - 1 / 2)).le
    simpa using this
  · show ∑ _n ∈ range 1, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    have := (rpow_pos_of_pos hh (p - 1 / 2)).le
    simpa using this
  · show ∑ _n ∈ range 1, (0:ℝ) ≤ 1 * h ^ p
    have := (rpow_pos_of_pos hh p).le
    simpa using this
  · show ∑ _n ∈ range 1, (0:ℝ) ≤ 1 * h ^ (p + 1 / 2)
    have := (rpow_pos_of_pos hh (p + 1 / 2)).le
    simpa using this

/-- **例では (R2) の全部の箱の行が等号**：`‖δ^{0,2}‖_全 = √2·h³·U_1`
（重なりの数 2 が、定数 `C₂ = k₂·m_S^{1/2} = √2` にそのまま出る。数えは緩められない）。 -/
theorem ex_R2_eq (hh : 0 < h) :
    nrmAll (exRun h p).h (fun e => (exRun h p).d2 e 0)
      = exConsts.C2 * (exRun h p).h ^ (3:ℝ) * (exRun h p).U 1 := by
  have hpw : 0 < h ^ p := rpow_pos_of_pos hh p
  have x0 : 0 ≤ h ^ 2 * h ^ p := by positivity
  have e3 : h ^ (3:ℝ) = h ^ 2 * h := by
    rw [show (3:ℝ) = ((3:ℕ):ℝ) by norm_num, rpow_natCast]; ring
  show h * √(∑ _e : Bool, (h ^ 2 * h ^ p) ^ 2) = √2 * h ^ (3:ℝ) * h ^ p
  rw [sum_const, card_univ, Fintype.card_bool, nsmul_eq_mul, Nat.cast_ofNat,
    Real.sqrt_mul (by norm_num), Real.sqrt_sq x0, e3]
  ring

end Example

end CrestFormal.BoxCount

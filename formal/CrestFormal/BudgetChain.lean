import Mathlib
import CrestFormal.L2.SwitchJ

/-! 研究 #842（成果物 3 の段 1）：**局所の収支の整合の「推論の鎖」**。
紙の文は D1 の「仮定の番号と文の固定」（#842 8079969334、2 人目 C 8079994119）の定理 L と、
その訂正 #842 8080029010（(R4) の最大の列に `h^{7/2}` の項、定数の (R4) の項が `+ 2`。2 人目 8080039525）。
欄の名は、その番号 (G)(P)(R)(N)(Z) と 1 対 1。**2026-12-26 の直し（ノート 192 の今の版）**：(R1) は `C₁h⁷`、(R4) に曲線の誤差
`Ξ_n = ‖∂_s²ν_{θ,n}‖ + ‖ξ_{θ,n}‖_{H¹} + G_n`（`G_n` ＝1 歩ごとには抑えられない分。抑わるのは和 `Σ_nτG_n` だけ：192 の 1 節）と `A_n` の項、
入力 (N3) `Σ_nτΞ_n ≤ K_Ξh^q`（`p − 1 ≤ q ≤ p − 1/2`。`G_n` を含む和）を足し、
**定理 L の次数は `h^q`（最大の箱は `h^{q−1/2}`）になった**。今の仮定で言えるのは `q = p − 1`（主 3 次・系 2.5 次：`order_all_now`）。
`q = p − 1/2`（主 3.5 次・系 3 次：`order_all_beta2`）は、証明の無い仮定 (β₂)（192 の 14 節、Issue #892）の下の文。
**範囲の端 `(p, q) = (4.5, 4)` は使えない**：標本の数 `M ≍ 1/h` の `h → 0` の列では `Σ_nτG_n ≥ T(1 + log M)h⁴` なので、`q = 4` の (N3) そのものが成らず、
定理 L は端では空の文（192 の 2 節の (N3)・3 節の注）。どの系もこの端を使わない。
**丸めの項 `Σ_nΩ_n`（#1009）**：主な文は `L_all_Ω`・`L_band_Ω`・`L_max_Ω`（最大の今の字は `BudgetNow.L_max_EU_Ω`）で、紙（192 の 2・3 節。(Z3) は欠番）と
同じく、和に条件を置かず右辺に `C₇h^{−1}Σ_nΩ_n` などとして残す。系は 2 種類：
①`Σ_nΩ_n ≤ Kh^p`（残差の条件 `R ≤ Ch^p` の内）で読む `order_all_R`（3 次・2.5 次）。
②(Z3) `Σ_nΩ_n ≤ K_Ωh^{p+1/2}` を欄に持つ**丸めの和の仮定つき**の文（`Ω` の付かない名：`AllBoxes`・`Band`・`MaxBox`、`L_all`・`L_band`・`L_max`、`order_all_now`・
`order_all_beta2`・`order_band`・`order_max`）。3 次・2.5 次には余分に強く、3.5 次・3 次で消えると読むにはこの大きさが要る（証明は無い。格子の幅の範囲つき：192 の 9 節）。
**範囲**：192 の行は 2 相の粘性が同じ時の物。
**(R4) の最大の列**は、ここでは `h^{−1/2}(E_n + U_n)` の無い前の字。今の字（192 の 2 節の表）の文は `BudgetNow.lean` の 1c 節・2 節（`*_EU`）。

**Lean が確かめるのは鎖だけ**：(P1) の分けと、1 歩の上界 (R1)〜(R7)・入力 (N1)(N2)・残差の線 (Z1)(Z2)（系②は (Z3) も）から、
歩の和の Minkowski・Cauchy–Schwarz・冪の算数で、読み 3 つ（全部の箱・帯の箱・最大の箱）の上界まで。
(R)(N)(Z) の中の解析（逆不等式・射影の有界・則の誤差・187 の定理）は、どれも仮定で、紙の札のまま。
今の CREST がこの仮定を満たす事は、どの行も Lean の外。

- 1 節：欠けの分け `D = M + r + q` と `ΣM = 0`（(P2)。1 の分割から証明する）。D2 #685 8056148949 の 1 節の代数。
- 2 節：歩の和の Minkowski と、`Στ ≤ T` の Cauchy–Schwarz。
- 3 節：(E2) なしの行の和（187 の 5.2 節の 4）。
- 4 節：定数・走りの量・仮定の構造体（読みごと）。
- 5 節：定理 L（全部の箱・帯の箱・最大の箱）と、次数の系（今の仮定の形と、(β₂) の下の形）。5b 節：(R4) とほかの分を別々に読む部品（系 4）。
- 6 節：空でない事（(R3) と (N1) が等号の例。結論も等号）。 -/

namespace CrestFormal.BudgetChain

open Finset Real
open scoped InnerProductSpace

/-! ## 1. 欠けの分け（D2 #685 8056148949 の 1 節） -/

/-- 1 歩の「片」の抽象。旧いタイル `K` の点が、運んだ先で隣のセル `K′` に入る薄い片の全部を、
有限個の点 `atoms` と符号つきの重み `μ`（面積 − 帯に入った点の重み）で書く。
`yK`・`yK'` は場の成分の、セル `K`・`K′` の片（多項式でも一般の関数でもよい）の、その点での値。
`BK e`・`BK' e` は箱 `e` の基底の、同じ 2 つの片の値。 -/
structure Sliver (ι κ : Type*) where
  /-- 片の上の点 -/
  atoms : Finset κ
  /-- 符号つきの重み（面積 − 帯に入った点の重み） -/
  μ : κ → ℝ
  /-- 場の、旧いセル `K` の片の値 -/
  yK : κ → ℝ
  /-- 場の、落ちた先のセル `K′` の片の値 -/
  yK' : κ → ℝ
  /-- 箱 `e` の基底の、`K` の片の値 -/
  BK : ι → κ → ℝ
  /-- 箱 `e` の基底の、`K′` の片の値 -/
  BK' : ι → κ → ℝ

namespace Sliver

variable {ι κ : Type*} (s : Sliver ι κ) (ρ : ℝ)

/-- 片の上の積分 `Σ_片 ∫ ρ (y^K B_e^K − y^{K′} B_e^{K′}) dμ`。則が多項式の片を厳密に積む時の `D_e`。 -/
def S (e : ι) : ℝ := ∑ a ∈ s.atoms, s.μ a * ρ * (s.yK a * s.BK e a - s.yK' a * s.BK' e a)

/-- 付け替え `M_e = Σ_片 ∫ ρ y^K (B_e^K − B_e^{K′}) dμ`。 -/
def M (e : ι) : ℝ := ∑ a ∈ s.atoms, s.μ a * ρ * s.yK a * (s.BK e a - s.BK' e a)

/-- 本当の欠けの、格子の線を跨ぐ折れの分 `r_e = Σ_片 ∫ ρ (y^K − y^{K′}) B_e^{K′} dμ`。 -/
def r (e : ι) : ℝ := ∑ a ∈ s.atoms, s.μ a * ρ * (s.yK a - s.yK' a) * s.BK' e a

/-- 片の上の積分は、箱ごとに `M + r` に分かれる（積の差の恒等式）。 -/
theorem S_eq (e : ι) : s.S ρ e = s.M ρ e + s.r ρ e := by
  simp only [S, M, r, ← sum_add_distrib]
  exact sum_congr rfl fun a _ => by ring

/-- **欠けの分け** `D = M + r + q`（箱ごとの等式）。`q := D − S` は、則が多項式でない物に当たる分（残りの定義）。
`D` は任意の数（測った欠け）。 -/
theorem split (D : ι → ℝ) (e : ι) : D e = s.M ρ e + s.r ρ e + (D e - s.S ρ e) := by
  rw [S_eq]; ring

/-- 付け替えは、片の点の 1 つごとに、箱で足すと 0（`Σ_e B_e = 1` が 2 つの片の両方で成るので）。 -/
theorem M_atom (B : Finset ι) (a : κ) (hK : ∑ e ∈ B, s.BK e a = 1) (hK' : ∑ e ∈ B, s.BK' e a = 1) :
    ∑ e ∈ B, s.μ a * ρ * s.yK a * (s.BK e a - s.BK' e a) = 0 := by
  rw [← mul_sum, sum_sub_distrib, hK, hK']; ring

/-- **(P2)** `Σ_e M_e = 0`。仮定は 1 の分割 (K8) だけ。 -/
theorem sum_M (B : Finset ι) (hK : ∀ a ∈ s.atoms, ∑ e ∈ B, s.BK e a = 1)
    (hK' : ∀ a ∈ s.atoms, ∑ e ∈ B, s.BK' e a = 1) : ∑ e ∈ B, s.M ρ e = 0 := by
  simp only [M]
  rw [sum_comm]
  exact sum_eq_zero fun a ha => s.M_atom ρ B a (hK a ha) (hK' a ha)

/-- 付け替えを除いても、箱の和（全運動量の欠け）は替わらない：`Σ_e (D_e − M_e) = Σ_e D_e`。 -/
theorem sum_sub_M (B : Finset ι) (hK : ∀ a ∈ s.atoms, ∑ e ∈ B, s.BK e a = 1)
    (hK' : ∀ a ∈ s.atoms, ∑ e ∈ B, s.BK' e a = 1) (D : ι → ℝ) :
    ∑ e ∈ B, (D e - s.M ρ e) = ∑ e ∈ B, D e := by
  rw [sum_sub_distrib, s.sum_M ρ B hK hK', sub_zero]

/-- `Σ_e r_e` は、基底が消えた形（全運動量の欠けの、折れの分）。 -/
theorem sum_r (B : Finset ι) (hK' : ∀ a ∈ s.atoms, ∑ e ∈ B, s.BK' e a = 1) :
    ∑ e ∈ B, s.r ρ e = ∑ a ∈ s.atoms, s.μ a * ρ * (s.yK a - s.yK' a) := by
  simp only [r]
  rw [sum_comm]
  exact sum_congr rfl fun a ha => by rw [← mul_sum, hK' a ha, mul_one]

end Sliver

/-- (P2) だけを使う形：`Σ_e M_e = 0` なら `Σ_e (D_e − M_e) = Σ_e D_e`。 -/
theorem total_defect {ι : Type*} (B : Finset ι) (D M : ι → ℝ) (P2 : ∑ e ∈ B, M e = 0) :
    ∑ e ∈ B, (D e - M e) = ∑ e ∈ B, D e := by
  rw [sum_sub_distrib, P2, sub_zero]

/-! ## 2. 歩の和の Minkowski と Cauchy–Schwarz -/

/-- Minkowski（2 つの和）：`(Σ_e (a_e + b_e)²)^{1/2} ≤ (Σ_e a_e²)^{1/2} + (Σ_e b_e²)^{1/2}`。 -/
theorem mink_add {ι : Type*} (B : Finset ι) (a b : ι → ℝ) :
    √(∑ e ∈ B, (a e + b e) ^ 2) ≤ √(∑ e ∈ B, a e ^ 2) + √(∑ e ∈ B, b e ^ 2) := by
  have cs := Real.sum_mul_le_sqrt_mul_sqrt B a b
  have ea : ∑ e ∈ B, (a e + b e) ^ 2
      = ∑ e ∈ B, a e ^ 2 + 2 * ∑ e ∈ B, a e * b e + ∑ e ∈ B, b e ^ 2 := by
    rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun e _ => by ring
  have sa := Real.sq_sqrt (sum_nonneg fun e _ => sq_nonneg (a e) : 0 ≤ ∑ e ∈ B, a e ^ 2)
  have sb := Real.sq_sqrt (sum_nonneg fun e _ => sq_nonneg (b e) : 0 ≤ ∑ e ∈ B, b e ^ 2)
  refine Real.sqrt_le_iff.mpr ⟨by positivity, ?_⟩
  rw [ea]; nlinarith

/-- **歩の和の Minkowski**：`(Σ_e (Σ_n x_{n,e})²)^{1/2} ≤ Σ_n (Σ_e x_{n,e}²)^{1/2}`。 -/
theorem mink_sum {ι α : Type*} (B : Finset ι) (s : Finset α) (x : α → ι → ℝ) :
    √(∑ e ∈ B, (∑ n ∈ s, x n e) ^ 2) ≤ ∑ n ∈ s, √(∑ e ∈ B, x n e ^ 2) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert n s hn ih =>
    simp only [sum_insert hn]
    exact (mink_add B _ _).trans (by linarith)

/-- **歩の和の Cauchy–Schwarz**（`Στ = Nτ ≤ T` を使う）：`Σ_n τ g_n ≤ (T · S)^{1/2}`、`S ≥ Σ_n τ g_n²`。 -/
theorem time_cs {τ T S : ℝ} (hτ : 0 ≤ τ) (N : ℕ) (hN : N * τ ≤ T) (g : ℕ → ℝ)
    (hS : ∑ n ∈ range N, τ * g n ^ 2 ≤ S) : ∑ n ∈ range N, τ * g n ≤ √(T * S) := by
  have c := sq_sum_le_card_mul_sum_sq (s := range N) (f := g)
  rw [card_range] at c
  have S0 : 0 ≤ ∑ n ∈ range N, τ * g n ^ 2 := sum_nonneg fun n _ => by positivity
  have N0 : (0:ℝ) ≤ N * τ := by positivity
  have k : (∑ n ∈ range N, τ * g n) ^ 2 ≤ T * S := by
    calc (∑ n ∈ range N, τ * g n) ^ 2 = τ ^ 2 * (∑ n ∈ range N, g n) ^ 2 := by
          rw [← mul_sum]; ring
      _ ≤ τ ^ 2 * (N * ∑ n ∈ range N, g n ^ 2) := by gcongr
      _ = (N * τ) * ∑ n ∈ range N, τ * g n ^ 2 := by rw [← mul_sum]; ring
      _ ≤ T * S := mul_le_mul hN hS S0 (N0.trans hN)
  exact (le_abs_self _).trans (Real.abs_le_sqrt k)

/-- 全部の箱の 1 歩の測り方 `‖v‖_全 = h·(Σ_e v_e²)^{1/2}`。 -/
noncomputable def nrmAll {ι : Type*} [Fintype ι] (h : ℝ) (v : ι → ℝ) : ℝ := h * √(∑ e, v e ^ 2)

/-- 帯の箱の 1 歩の測り方 `‖v‖_帯 = (Σ_{e∈𝓑} v_e² ÷ N_帯)^{1/2}`。 -/
noncomputable def nrmBand {ι : Type*} (B : Finset ι) (v : ι → ℝ) : ℝ :=
  √((∑ e ∈ B, v e ^ 2) / (B.card : ℝ))

theorem nrmAll_add {ι : Type*} [Fintype ι] {h : ℝ} (hh : 0 ≤ h) (u v : ι → ℝ) :
    nrmAll h (fun e => u e + v e) ≤ nrmAll h u + nrmAll h v := by
  unfold nrmAll
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left (mink_add univ u v) hh

theorem nrmAll_sum {ι : Type*} [Fintype ι] {h : ℝ} (hh : 0 ≤ h) (N : ℕ) (v : ℕ → ι → ℝ) :
    nrmAll h (fun e => ∑ n ∈ range N, v n e) ≤ ∑ n ∈ range N, nrmAll h (v n) := by
  unfold nrmAll
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left (mink_sum univ (range N) v) hh

theorem nrmBand_eq {ι : Type*} (B : Finset ι) (v : ι → ℝ) :
    nrmBand B v = √(∑ e ∈ B, v e ^ 2) / √(B.card : ℝ) :=
  Real.sqrt_div (sum_nonneg fun e _ => sq_nonneg (v e)) _

theorem nrmBand_add {ι : Type*} (B : Finset ι) (u v : ι → ℝ) :
    nrmBand B (fun e => u e + v e) ≤ nrmBand B u + nrmBand B v := by
  rw [nrmBand_eq, nrmBand_eq, nrmBand_eq, ← add_div]
  exact div_le_div_of_nonneg_right (mink_add B u v) (Real.sqrt_nonneg _)

theorem nrmBand_sum {ι : Type*} (B : Finset ι) (N : ℕ) (v : ℕ → ι → ℝ) :
    nrmBand B (fun e => ∑ n ∈ range N, v n e) ≤ ∑ n ∈ range N, nrmBand B (v n) := by
  simp only [nrmBand_eq]
  rw [← sum_div]
  exact div_le_div_of_nonneg_right (mink_sum B (range N) v) (Real.sqrt_nonneg _)

/-- **鎖の 3（(R3) の行）**：1 歩 `‖δ^{n,3}‖_全 ≤ C τ h^{−1/2} A_n` なら、
T までの和は `h·(Σ_e (Σ_n δ_e^{n,3})²)^{1/2} ≤ C h^{−1/2}·(T · Σ_n τ A_n²)^{1/2}`。 -/
theorem grad_row {ι : Type*} [Fintype ι] {h τ T C : ℝ} (hh : 0 < h) (hτ : 0 ≤ τ) (hC : 0 ≤ C)
    (N : ℕ) (hN : N * τ ≤ T) (d : ι → ℕ → ℝ) (A : ℕ → ℝ)
    (R3 : ∀ n < N, nrmAll h (fun e => d e n) ≤ C * τ * h ^ (-(1 / 2) : ℝ) * A n) :
    nrmAll h (fun e => ∑ n ∈ range N, d e n)
      ≤ C * h ^ (-(1 / 2) : ℝ) * √(T * ∑ n ∈ range N, τ * A n ^ 2) := by
  have hp : 0 ≤ h ^ (-(1 / 2) : ℝ) := (rpow_pos_of_pos hh _).le
  calc nrmAll h (fun e => ∑ n ∈ range N, d e n)
      ≤ ∑ n ∈ range N, nrmAll h (fun e => d e n) := nrmAll_sum hh.le N fun n e => d e n
    _ ≤ ∑ n ∈ range N, C * τ * h ^ (-(1 / 2) : ℝ) * A n :=
        sum_le_sum fun n hn => R3 n (mem_range.mp hn)
    _ = C * h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range N, τ * A n := by
        rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
    _ ≤ _ := by
        have := time_cs hτ N hN A le_rfl
        gcongr

/-- **冪の算数（散逸 → 欠け）**：`Σ_n τ A_n² ≤ K² h⁷`（散逸が 7 次）なら、上の右辺は `C·T^{1/2}·K·h³`。
`h ≤ 1` は要らない（余り 0：ちょうど 3 次）。 -/
theorem dissipation_third_order {h T C K S : ℝ} (hh : 0 < h) (hT : 0 ≤ T) (hC : 0 ≤ C) (hK : 0 ≤ K)
    (hS : S ≤ K ^ 2 * h ^ (7:ℝ)) :
    C * h ^ (-(1 / 2) : ℝ) * √(T * S) ≤ C * √T * K * h ^ (3:ℝ) := by
  have e : T * (K ^ 2 * h ^ (7:ℝ)) = (√T * K * h ^ (7 / 2 : ℝ)) ^ 2 := by
    have e7 : h ^ ((7 / 2 : ℝ) * ((2:ℕ) : ℝ)) = h ^ (7:ℝ) := by congr 1; norm_num
    rw [mul_pow, mul_pow, Real.sq_sqrt hT, ← rpow_natCast (h ^ (7 / 2 : ℝ)) 2, ← rpow_mul hh.le, e7]
    ring
  have hp : 0 ≤ h ^ (-(1 / 2) : ℝ) := (rpow_pos_of_pos hh _).le
  have r : √(T * S) ≤ √T * K * h ^ (7 / 2 : ℝ) := by
    calc √(T * S) ≤ √(T * (K ^ 2 * h ^ (7:ℝ))) := Real.sqrt_le_sqrt (by gcongr)
      _ = _ := by
          rw [e, Real.sqrt_sq]
          exact mul_nonneg (mul_nonneg (Real.sqrt_nonneg _) hK) (rpow_pos_of_pos hh _).le
  calc C * h ^ (-(1 / 2) : ℝ) * √(T * S) ≤ C * h ^ (-(1 / 2) : ℝ) * (√T * K * h ^ (7 / 2 : ℝ)) := by
        gcongr
    _ = C * √T * K * (h ^ (-(1 / 2) : ℝ) * h ^ (7 / 2 : ℝ)) := by ring
    _ = _ := by rw [← rpow_add hh]; norm_num

/-! ## 3. (E2) なしの行の和（187 の 5.2 節の 4） -/

section NoE2

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- (E2) が無い時の割り方：`−2⟨ζ′,G⟩ − ‖ζ′‖² ≤ −½‖ζ′‖² + 2‖G‖²`（半分を残す）。 -/
theorem noE2_pair (ζ G : V) :
    -2 * ⟪ζ, G⟫_ℝ - ‖ζ‖ ^ 2 ≤ -(1 / 2) * ‖ζ‖ ^ 2 + 2 * ‖G‖ ^ 2 := by
  have := L2.SwitchJ.J_le_keep ζ G (η := 1 / 2) (by norm_num)
  norm_num at this
  linarith

/-- 歩の数：`c₁h² ≤ τ`・`Nτ ≤ T` なら `N h² ≤ T/c₁`。 -/
theorem steps_le {h τ c1 T : ℝ} (hc : 0 < c1) (lo : c1 * h ^ 2 ≤ τ) (N : ℕ) (hN : N * τ ≤ T) :
    (N:ℝ) * h ^ 2 ≤ T / c1 := by
  rw [le_div_iff₀ hc]
  calc (N:ℝ) * h ^ 2 * c1 = N * (c1 * h ^ 2) := by ring
    _ ≤ N * τ := by gcongr
    _ ≤ T := hN

/-- **(E2) なしの行の和**：`‖G_n‖² ≤ K h⁹`・`c₁h² ≤ τ`・`Nτ ≤ T` なら
`Σ_n (−2⟨ζ′_n,G_n⟩ − ‖ζ′_n‖²) ≤ −½ Σ_n ‖ζ′_n‖² + (2KT/c₁) h⁷`。 -/
theorem noE2_sum {h τ c1 T K : ℝ} (hh : 0 ≤ h) (hc : 0 < c1) (lo : c1 * h ^ 2 ≤ τ) (N : ℕ)
    (hN : N * τ ≤ T) (hK : 0 ≤ K) (ζ G : ℕ → V) (hG : ∀ n < N, ‖G n‖ ^ 2 ≤ K * h ^ 9) :
    ∑ n ∈ range N, (-2 * ⟪ζ n, G n⟫_ℝ - ‖ζ n‖ ^ 2)
      ≤ -(1 / 2) * ∑ n ∈ range N, ‖ζ n‖ ^ 2 + 2 * K * T / c1 * h ^ 7 := by
  have Nh := steps_le hc lo N hN
  have h7 : 0 ≤ h ^ 7 * K := mul_nonneg (by positivity) hK
  calc ∑ n ∈ range N, (-2 * ⟪ζ n, G n⟫_ℝ - ‖ζ n‖ ^ 2)
      ≤ ∑ n ∈ range N, (-(1 / 2) * ‖ζ n‖ ^ 2 + 2 * (K * h ^ 9)) :=
        sum_le_sum fun n hn => by
          have := noE2_pair (ζ n) (G n)
          have := hG n (mem_range.mp hn)
          linarith
    _ = -(1 / 2) * ∑ n ∈ range N, ‖ζ n‖ ^ 2 + 2 * ((N:ℝ) * h ^ 2) * (h ^ 7 * K) := by
        rw [sum_add_distrib, ← mul_sum, sum_const, card_range, nsmul_eq_mul]; ring
    _ ≤ -(1 / 2) * ∑ n ∈ range N, ‖ζ n‖ ^ 2 + 2 * (T / c1) * (h ^ 7 * K) := by gcongr
    _ = _ := by ring

/-- **散逸の和が 7 次**（(N1) の `p = 3.5` の形への橋）。1 歩のエネルギーの不等式が
`a_{n+1} + d_n ≤ a_n + (−2⟨ζ′_n,G_n⟩ − ‖ζ′_n‖²) + s_n` の形で在り（`d_n` ＝散逸、`s_n` ＝ほかの項の全部）、
`a_0 ≤ K₀h⁷`・`Σ s_n ≤ K_s h⁷`・`‖G_n‖² ≤ K h⁹` なら `Σ_n d_n ≤ (K₀ + 2KT/c₁ + K_s) h⁷`。
ほかの項の和 `Σ s_n` を 7 次に抑える所（Gronwall・帰納）は段 2 で、ここでは仮定。 -/
theorem dissipation_of_steps {h τ c1 T K K0 Ks : ℝ} (hh : 0 ≤ h) (hc : 0 < c1) (lo : c1 * h ^ 2 ≤ τ) (N : ℕ)
    (hN : N * τ ≤ T) (hK : 0 ≤ K) (ζ G : ℕ → V) (hG : ∀ n < N, ‖G n‖ ^ 2 ≤ K * h ^ 9)
    (a d s : ℕ → ℝ) (aN : 0 ≤ a N) (a0 : a 0 ≤ K0 * h ^ 7)
    (step : ∀ n < N, a (n + 1) + d n ≤ a n + (-2 * ⟪ζ n, G n⟫_ℝ - ‖ζ n‖ ^ 2) + s n)
    (hs : ∑ n ∈ range N, s n ≤ Ks * h ^ 7) :
    ∑ n ∈ range N, d n ≤ (K0 + 2 * K * T / c1 + Ks) * h ^ 7 := by
  have t : ∑ n ∈ range N, (a (n + 1) - a n) = a N - a 0 := sum_range_sub a N
  have e : ∑ n ∈ range N, d n ≤ ∑ n ∈ range N,
      ((-2 * ⟪ζ n, G n⟫_ℝ - ‖ζ n‖ ^ 2) + s n - (a (n + 1) - a n)) :=
    sum_le_sum fun n hn => by have := step n (mem_range.mp hn); linarith
  rw [sum_sub_distrib, sum_add_distrib, t] at e
  have j := noE2_sum hh hc lo N hN hK ζ G hG
  have z : 0 ≤ ∑ n ∈ range N, ‖ζ n‖ ^ 2 := sum_nonneg fun n _ => sq_nonneg _
  nlinarith

end NoE2

/-! ## 4. 定数・走りの量・仮定（D1 #842 8079969334 の 1・2 節） -/

/-- 定数（h・τ・歩の数・箱の数・切れ方に依らない数）。名は D1 #842 8079969334 の 2 節のまま。 -/
structure Consts where
  /-- (G1) の下の定数 `c₁` -/
  c1 : ℝ
  /-- (G1) の上の定数 `c₂`（鎖は使わない） -/
  c2 : ℝ
  /-- 終わりの時刻 `T` -/
  T : ℝ
  /-- (R1) の定数 -/
  C1 : ℝ
  /-- (R2) の定数 -/
  C2 : ℝ
  /-- (R3) の定数 -/
  C3 : ℝ
  /-- (R4) の定数 -/
  C4 : ℝ
  /-- (R5) の定数 -/
  C5 : ℝ
  /-- (R6) の定数 -/
  C6 : ℝ
  /-- (R7) の定数 -/
  C7 : ℝ
  /-- (N1) の定数 -/
  KA : ℝ
  /-- (N2) の、段の誤差の定数 -/
  KE : ℝ
  /-- (N2) の、歩の端の誤差の定数 -/
  KU : ℝ
  /-- (Z1) の定数 -/
  Ks : ℝ
  /-- (Z2) の定数 -/
  KJ : ℝ
  /-- (Z3) の定数（丸めの和の仮定つきの系だけが使う。主な文の定数 `C₀` には入らない） -/
  KΩ : ℝ
  /-- (N3) の定数 -/
  KΞ : ℝ

/-- 定数の符号（紙では「正の数」。鎖が使うのは `c₁ > 0` と、ほかが 0 以上である事）。 -/
structure Consts.Valid (c : Consts) : Prop where
  c1 : 0 < c.c1
  T : 0 ≤ c.T
  C1 : 0 ≤ c.C1
  C2 : 0 ≤ c.C2
  C3 : 0 ≤ c.C3
  C4 : 0 ≤ c.C4
  C5 : 0 ≤ c.C5
  C6 : 0 ≤ c.C6
  C7 : 0 ≤ c.C7
  KA : 0 ≤ c.KA
  KE : 0 ≤ c.KE
  KU : 0 ≤ c.KU
  Ks : 0 ≤ c.Ks
  KJ : 0 ≤ c.KJ
  KΩ : 0 ≤ c.KΩ
  KΞ : 0 ≤ c.KΞ

/-- 定理 L の定数・(Z3) を仮定する形（3 つの読みで同じ形。`C₀ + C₇K_Ω`：`Consts.C_eq`）：
`C = (T/c₁)(C₁ + C₂K_U) + C₃(T^{1/2}K_A + TK_E) + C₄[T(K_E + 2K_U + K_EK_U + 2) + K_Ξ + T^{1/2}K_A] + C₅K_s + C₆K_J + C₇K_Ω`
（(R4) の項の `+ 2` は訂正 #842 8080029010：最大の読みの `h^{7/2}` の項のため。3 つの読みで同じ式を使う）。 -/
noncomputable def Consts.C (c : Consts) : ℝ :=
  c.T / c.c1 * (c.C1 + c.C2 * c.KU) + c.C3 * (√c.T * c.KA + c.T * c.KE)
    + (c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2) + c.C4 * (c.KΞ + √c.T * c.KA))
    + c.C5 * c.Ks + c.C6 * c.KJ + c.C7 * c.KΩ

/-- **定理 L の定数・丸めの項なし**（192 の 3 節の今の式）：
`C₀ = (T/c₁)(C₁ + C₂K_U) + C₃(T^{1/2}K_A + TK_E) + C₄[T(K_E + 2K_U + K_EK_U + 2) + K_Ξ + T^{1/2}K_A] + C₅K_s + C₆K_J`。
(Z3) の定数 `K_Ω` は入らない。丸めの項は、右辺に `C₇·(h の冪)·Σ_nΩ_n` として残る。 -/
noncomputable def Consts.C0 (c : Consts) : ℝ :=
  c.T / c.c1 * (c.C1 + c.C2 * c.KU) + c.C3 * (√c.T * c.KA + c.T * c.KE)
    + (c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2) + c.C4 * (c.KΞ + √c.T * c.KA))
    + c.C5 * c.Ks + c.C6 * c.KJ

/-- (Z3) を仮定する形の定数は `C = C₀ + C₇K_Ω`。 -/
theorem Consts.C_eq (c : Consts) : c.C = c.C0 + c.C7 * c.KΩ := rfl

theorem Consts.Valid.C0_nonneg {c : Consts} (hc : c.Valid) : 0 ≤ c.C0 := by
  have := hc.T; have := hc.c1; have := hc.C1; have := hc.C2; have := hc.C3; have := hc.C4
  have := hc.C5; have := hc.C6; have := hc.KA; have := hc.KE; have := hc.KU; have := hc.Ks
  have := hc.KJ; have := hc.KΞ
  unfold Consts.C0
  positivity

/-- 1 つの相・1 つの速度の成分の走りの量（D1 の 1 節）。箱の全部 𝓔 は型 `ι` の全部。 -/
structure Run (ι : Type*) where
  /-- 格子の幅 -/
  h : ℝ
  /-- 刻み -/
  τ : ℝ
  /-- 歩の数（歩 `n = 0, …, N−1`） -/
  N : ℕ
  /-- 入力の次数（(E2) なしは 3.5、(E2) ありは 4） -/
  p : ℝ
  /-- **曲線の誤差の入力 (N3) の次数 `q`**（`p − 1 ≤ q ≤ p − 1/2`）。今の仮定で言えるのは `q = p − 1`。
  `q = p − 1/2` は、証明の無い仮定 (β₂)（192 の 14 節、Issue #892）の下でだけ。
  **端 `(p, q) = (4.5, 4)` は、標本の数 `≍ 1/h` の列では (N3) が成らないので空の文**（192 の 3 節の注） -/
  q : ℝ
  /-- 相の密度 `ρ_α` -/
  ρ : ℝ
  /-- 帯の箱 𝓑 -/
  band : Finset ι
  /-- 箱ごと・歩ごとの欠け `D_e^n`（運動量の単位） -/
  D : ι → ℕ → ℝ
  /-- 付け替え `M_e^n` -/
  M : ι → ℕ → ℝ
  /-- (R1) の分：r の相手の分（補間の折れ） -/
  d1 : ι → ℕ → ℝ
  /-- (R2) の分：r の誤差の分 -/
  d2 : ι → ℕ → ℝ
  /-- (R3) の分：q の Θ の帯の中（勾配と曲がりの分。切れたセルも含む） -/
  d3 : ι → ℕ → ℝ
  /-- (R4) の分：q の高い行 -/
  d4 : ι → ℕ → ℝ
  /-- (R5) の分：曲線の式の残差 -/
  d5 : ι → ℕ → ℝ
  /-- (R6) の分：Θ の残りの隙間 -/
  d6 : ι → ℕ → ℝ
  /-- (R7) の分：点の写しの反復の残り -/
  d7 : ι → ℕ → ℝ
  /-- `A_n`：段の誤差の勾配（2 相の重みつき） -/
  A : ℕ → ℝ
  /-- `E_n`：段の誤差の L² -/
  E : ℕ → ℝ
  /-- `U_n`：歩の端の誤差の L²（`n = 0, …, N`） -/
  U : ℕ → ℝ
  /-- **`Ξ_n = ‖∂_s²ν_{θ,n}‖_{L²(Γ)} + ‖ξ_{θ,n}‖_{H¹(Γ)} + G_n`**：数値の曲線の誤差と、1 歩ごとには抑えられない分
  `G_n = (1 + log M)(h⁴g_n + τ^{−1}β_n^Θ)`（192 の 1 節。抑わるのは歩の和だけで、(N3) が受ける） -/
  Ξ : ℕ → ℝ
  /-- `s_n`：曲線の式の残差（192 の `s_n + t_n`：法線と接線の和と読む。192 の `s_n` は面積の残差 `|α_n|` も含む） -/
  s : ℕ → ℝ
  /-- `J_n`：Θ の残りの隙間の `L²(Γ)`（192 の今の字は、写しが面積を保たない分の `c_n` を足した量：192 の 1 節） -/
  J : ℕ → ℝ
  /-- `J_n^∞`：同、`L^∞(Γ)`（同じく `c_n` を足す） -/
  Jinf : ℕ → ℝ
  /-- `Ω_n`：点の写しの反復の残りの、相の全体の L²（像の曲線の標本の反復の残り `C‖ω_n^Γ‖_{L²(Γ)}` の分も含む：192 の 1 節） -/
  Ω : ℕ → ℝ
  /-- `Ω_n^帯`：同、帯の箱の台の上の L² -/
  Ωband : ℕ → ℝ
  /-- `Ω_n^∞`：同、最大 -/
  Ωinf : ℕ → ℝ

namespace Run

variable {ι : Type*} (R : Run ι)

/-- 1 歩の欠け（付け替えを除く、速度の単位）`δ_e^n = (D_e^n − M_e^n)/(ρ_α h²)`。 -/
noncomputable def defect (e : ι) (n : ℕ) : ℝ := (R.D e n - R.M e n) / (R.ρ * R.h ^ 2)

/-- T までの和 `Q_e = Σ_n δ_e^n`。 -/
noncomputable def Q (e : ι) : ℝ := ∑ n ∈ range R.N, R.defect e n

/-- (R4) の右辺の量 `X_n = E_n + U_n + U_{n+1} + h^{−3}E_nU_{n+1} + h⁴`。 -/
noncomputable def X (n : ℕ) : ℝ :=
  R.E n + R.U n + R.U (n + 1) + R.h ^ (-3:ℝ) * R.E n * R.U (n + 1) + R.h ^ (4:ℝ)

/-- 読み 1：全部の箱の 2 乗平均 `F = h·(Σ_{e∈𝓔} Q_e²)^{1/2}`。 -/
noncomputable def F [Fintype ι] : ℝ := R.h * √(∑ e, R.Q e ^ 2)

/-- 読み 2：帯の箱の 2 乗平均 `F^帯 = (Σ_{e∈𝓑} Q_e² ÷ N_帯)^{1/2}`。 -/
noncomputable def FBand : ℝ := √((∑ e ∈ R.band, R.Q e ^ 2) / (R.band.card : ℝ))

end Run

/-- 3 つの読みに共通の仮定。 -/
structure Base {ι : Type*} (c : Consts) (R : Run ι) : Prop where
  /-- `0 < h` -/
  h_pos : 0 < R.h
  /-- `h ≤ h₀ ≤ 1`（鎖が使うのは `h ≤ 1`） -/
  h_le_one : R.h ≤ 1
  /-- `3 ≤ p ≤ 4.5` -/
  p_range : 3 ≤ R.p ∧ R.p ≤ 9 / 2
  /-- **(G1)** `c₁h² ≤ τ ≤ c₂h²`（鎖が使うのは下の側） -/
  G1 : c.c1 * R.h ^ 2 ≤ R.τ ∧ R.τ ≤ c.c2 * R.h ^ 2
  /-- `Nτ = T`（鎖が使うのは `Nτ ≤ T`） -/
  horizon : R.N * R.τ ≤ c.T
  /-- 記号の定め：`E_n` は 0 以上 -/
  E_nonneg : ∀ n, 0 ≤ R.E n
  /-- 記号の定め：`U_n` は 0 以上 -/
  U_nonneg : ∀ n, 0 ≤ R.U n
  /-- **(P1)** どの箱・どの歩でも `δ_e^n = Σ_{i=1}^{7} δ_e^{n,i}`
  （D2 #685 8056148949 の 1 節の `D = M + r + q` と、r・q の行への分け） -/
  P1 : ∀ e, ∀ n < R.N,
    R.defect e n = R.d1 e n + R.d2 e n + R.d3 e n + R.d4 e n + R.d5 e n + R.d6 e n + R.d7 e n
  /-- **(N1)** `Σ_n τA_n² ≤ K_A²h^{2p}`（187 の定理 A′・P の散逸） -/
  N1 : ∑ n ∈ range R.N, R.τ * R.A n ^ 2 ≤ c.KA ^ 2 * R.h ^ (2 * R.p)
  /-- **(N2)** の 1：`max_n E_n ≤ K_E h^p`（187 の 6 節の 4′ 行） -/
  N2E : ∀ n < R.N, R.E n ≤ c.KE * R.h ^ R.p
  /-- **(N2)** の 2：`max_n U_n ≤ K_U h^p`（`n = 0, …, N`。187 の `max 𝓔`） -/
  N2U : ∀ n ≤ R.N, R.U n ≤ c.KU * R.h ^ R.p

/-- **全部の箱の読みの仮定**（D1 #842 8079969334 の表の「全部」の列）。**(Z3) は入っていない**：点の写しの残りの和
`Σ_nΩ_n` には条件を置かず、定理の右辺の丸めの項に残す（192 の 2 節の今の形）。 -/
structure AllBoxesΩ {ι : Type*} [Fintype ι] (c : Consts) (R : Run ι) : Prop
    extends Base c R where
  /-- `p − 1 ≤ q ≤ p − 1/2` -/
  q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  /-- **(N3)** `Σ_n τΞ_n ≤ K_Ξh^q`（187 の 5 節の (2.5) と逆不等式に `G_n` の和〔192 の 1 節〕を足して `q = p − 1`。`q = p − 1/2` は (β₂) の下でだけ） -/
  N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  /-- **(R1)** `‖δ^{n,1}‖_全 ≤ C₁h⁷`（相手の時間 2 次の分の折れ。前の版の字は `h⁸`） -/
  R1 : ∀ n < R.N, nrmAll R.h (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ)
  /-- **(R2)** `‖δ^{n,2}‖_全 ≤ C₂h³U_{n+1}` -/
  R2 : ∀ n < R.N, nrmAll R.h (fun e => R.d2 e n) ≤ c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
  /-- **(R3)** `‖δ^{n,3}‖_全 ≤ C₃τh^{−1/2}(A_n + E_n)` -/
  R3 : ∀ n < R.N,
    nrmAll R.h (fun e => R.d3 e n) ≤ c.C3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)
  /-- **(R4)** `‖δ^{n,4}‖_全 ≤ C₄τ(X_n + Ξ_n + h^{1/2}A_n)`（`Ξ_n` の分は (R4-b) の曲線の誤差：192 の補題 ν1） -/
  R4 : ∀ n < R.N, nrmAll R.h (fun e => R.d4 e n)
    ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)
  /-- **(R5)** `‖δ^{n,5}‖_全 ≤ C₅(s_n + t_n)`（ここの `s` は `s_n + t_n`。帯・最大の列の (R5) も同じ読み） -/
  R5 : ∀ n < R.N, nrmAll R.h (fun e => R.d5 e n) ≤ c.C5 * R.s n
  /-- **(R6)** `‖δ^{n,6}‖_全 ≤ C₆h^{−1/2}J_n` -/
  R6 : ∀ n < R.N, nrmAll R.h (fun e => R.d6 e n) ≤ c.C6 * R.h ^ (-(1 / 2) : ℝ) * R.J n
  /-- **(R7)** `‖δ^{n,7}‖_全 ≤ C₇h^{−1}Ω_n` -/
  R7 : ∀ n < R.N, nrmAll R.h (fun e => R.d7 e n) ≤ c.C7 * R.h ^ (-1:ℝ) * R.Ω n
  /-- **(Z1)** `Σ_n s_n ≤ K_s h^{p−1/2}` -/
  Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2)
  /-- **(Z2)** 全部の箱：`Σ_n J_n ≤ K_J h^p` -/
  Z2 : ∑ n ∈ range R.N, R.J n ≤ c.KJ * R.h ^ R.p

/-- **同・丸めの和の仮定つき**：`AllBoxesΩ` に (Z3) を足した前の形（紙では欠番。3 次・2.5 次には余分に強い）。 -/
structure AllBoxes {ι : Type*} [Fintype ι] (c : Consts) (R : Run ι) : Prop extends AllBoxesΩ c R where
  /-- **(Z3)** 全部の箱：`Σ_n Ω_n ≤ K_Ω h^{p+1/2}` -/
  Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2)

/-- **帯の箱の読みの仮定**（同じ表の「帯」の列。`N_帯` ＝帯の箱の数）。**(Z3) は入っていない**（丸めの項は右辺）。
**帯の列の (Z2) を仮定した形**：界面が動かない時、この列は今の入力からは半次下でしか出ない
（192 の 3・9 節、2026-12-26 の直し 2）。帯の列を使わない形は `BudgetNow.lean` の `L_band_direct_Ω`（動かない時）。
**界面が動く時（系 3）の次数は Lean に無い**（紙だけ。証明の 1 行め `F^帯 ≤ F/(h·N_帯^{1/2})` だけが `BudgetNow.band_le_all` に在り、
`N_帯 ≥ ch^{−2}` は無い）。紙は 192 の 3 節の系 3。
(G3)(G4) は鎖に出ない（紙で (R2)(R3)(R5) の帯の列を導く時に使う）ので、欄に無い。 -/
structure BandΩ {ι : Type*} (c : Consts) (R : Run ι) : Prop
    extends Base c R where
  /-- `p − 1 ≤ q ≤ p − 1/2` -/
  q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  /-- **(N3)** `Σ_n τΞ_n ≤ K_Ξh^q` -/
  N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  /-- **(R1)** `‖δ^{n,1}‖_帯 ≤ C₁h⁷` -/
  R1 : ∀ n < R.N, nrmBand R.band (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ)
  /-- **(R2)** `‖δ^{n,2}‖_帯 ≤ C₂h^{2.5}U_{n+1}` -/
  R2 : ∀ n < R.N, nrmBand R.band (fun e => R.d2 e n) ≤ c.C2 * R.h ^ (5 / 2 : ℝ) * R.U (n + 1)
  /-- **(R3)** `‖δ^{n,3}‖_帯 ≤ C₃τh^{−1/2}(A_n + E_n)`（紙では (G4) を使う列） -/
  R3 : ∀ n < R.N,
    nrmBand R.band (fun e => R.d3 e n) ≤ c.C3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)
  /-- **(R4)** `‖δ^{n,4}‖_帯 ≤ C₄τ(X_n + Ξ_n + h^{1/2}A_n)` -/
  R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n)
    ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)
  /-- **(R5)** `‖δ^{n,5}‖_帯 ≤ C₅s_n` -/
  R5 : ∀ n < R.N, nrmBand R.band (fun e => R.d5 e n) ≤ c.C5 * R.s n
  /-- **(R6)** `‖δ^{n,6}‖_帯 ≤ C₆h^{−3/2}N_帯^{−1/2}J_n` -/
  R6 : ∀ n < R.N, nrmBand R.band (fun e => R.d6 e n)
    ≤ c.C6 * (R.h ^ (-(3 / 2) : ℝ) / √(R.band.card : ℝ)) * R.J n
  /-- **(R7)** `‖δ^{n,7}‖_帯 ≤ C₇h^{−2}N_帯^{−1/2}Ω_n^帯` -/
  R7 : ∀ n < R.N, nrmBand R.band (fun e => R.d7 e n)
    ≤ c.C7 * (R.h ^ (-2:ℝ) / √(R.band.card : ℝ)) * R.Ωband n
  /-- **(Z1)** `Σ_n s_n ≤ K_s h^{p−1/2}` -/
  Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2)
  /-- **(Z2)** 帯の箱：`Σ_n J_n ≤ K_J N_帯^{1/2} h^{p+1}` -/
  Z2 : ∑ n ∈ range R.N, R.J n ≤ c.KJ * (√(R.band.card : ℝ) * R.h ^ (R.p + 1))

/-- **同・丸めの和の仮定つき**：`BandΩ` に帯の列の (Z3) を足した前の形。 -/
structure Band {ι : Type*} (c : Consts) (R : Run ι) : Prop extends BandΩ c R where
  /-- **(Z3)** 帯の箱：`Σ_n Ω_n^帯 ≤ K_Ω N_帯^{1/2} h^{p+3/2}` -/
  Z3 : ∑ n ∈ range R.N, R.Ωband n ≤ c.KΩ * (√(R.band.card : ℝ) * R.h ^ (R.p + 3 / 2))

/-- **最大の箱の読みの仮定**（同じ表の「最大」の列。`‖v‖_大 ≤ b` を「どの箱でも `|v_e| ≤ b`」と書く）。**(Z3) は入っていない**。
**(Z2) の最大の列を仮定した形**（欄 `Z2` の注）。 -/
structure MaxBoxΩ {ι : Type*} (c : Consts) (R : Run ι) : Prop
    extends Base c R where
  /-- `p − 1 ≤ q ≤ p − 1/2` -/
  q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  /-- **(N3)** `Σ_n τΞ_n ≤ K_Ξh^q` -/
  N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  /-- **(R1)** `‖δ^{n,1}‖_大 ≤ C₁h⁷` -/
  R1 : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ c.C1 * R.h ^ (7:ℝ)
  /-- **(R2)** `‖δ^{n,2}‖_大 ≤ C₂h²U_{n+1}` -/
  R2 : ∀ n < R.N, ∀ e, |R.d2 e n| ≤ c.C2 * R.h ^ (2:ℝ) * R.U (n + 1)
  /-- **(R3)** `‖δ^{n,3}‖_大 ≤ C₃τh^{−1}(A_n + E_n)` -/
  R3 : ∀ n < R.N, ∀ e, |R.d3 e n| ≤ c.C3 * R.τ * R.h ^ (-1:ℝ) * (R.A n + R.E n)
  /-- **(R4)** `‖δ^{n,4}‖_大 ≤ C₄τ(X_n + h^{7/2} + h^{−1/2}Ξ_n + A_n)`（`h^{7/2}` は訂正 #842 8080029010） -/
  R4 : ∀ n < R.N, ∀ e, |R.d4 e n|
    ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ) + R.h ^ (-(1 / 2) : ℝ) * R.Ξ n + R.A n)
  /-- **(R5)** `‖δ^{n,5}‖_大 ≤ C₅h^{−1/2}s_n` -/
  R5 : ∀ n < R.N, ∀ e, |R.d5 e n| ≤ c.C5 * R.h ^ (-(1 / 2) : ℝ) * R.s n
  /-- **(R6)** `‖δ^{n,6}‖_大 ≤ C₆h^{−1}J_n^∞` -/
  R6 : ∀ n < R.N, ∀ e, |R.d6 e n| ≤ c.C6 * R.h ^ (-1:ℝ) * R.Jinf n
  /-- **(R7)** `‖δ^{n,7}‖_大 ≤ C₇h^{−1}Ω_n^∞` -/
  R7 : ∀ n < R.N, ∀ e, |R.d7 e n| ≤ c.C7 * R.h ^ (-1:ℝ) * R.Ωinf n
  /-- **(Z1)** `Σ_n s_n ≤ K_s h^{p−1/2}` -/
  Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2)
  /-- **(Z2)** 最大の箱：`Σ_n J_n^∞ ≤ K_J h^p`。**仮定のまま**の列：今の入力から出るのは `C h^{p−1/2}` まで
  （192 の 9 節、2026-12-26 の直し 2。今の入力から出る形は `BudgetNow.lean`） -/
  Z2 : ∑ n ∈ range R.N, R.Jinf n ≤ c.KJ * R.h ^ R.p

/-- **同・丸めの和の仮定つき**：`MaxBoxΩ` に最大の列の (Z3) を足した前の形。 -/
structure MaxBox {ι : Type*} (c : Consts) (R : Run ι) : Prop extends MaxBoxΩ c R where
  /-- **(Z3)** 最大の箱：`Σ_n Ω_n^∞ ≤ K_Ω h^p` -/
  Z3 : ∑ n ∈ range R.N, R.Ωinf n ≤ c.KΩ * R.h ^ R.p

/-! ## 5. 定理 L -/

/-- 3 つの読みに共通の鎖（D1 #842 8079969334 の 3 節の鎖 1〜6）。`nrm` は 1 歩の測り方（三角不等式だけを使う）。
**(R7) の歩の和は、条件を置かずに右辺に残す**（192 の 3 節の証明の 8）：`C₇k₇Σ_nΩ_n`。
読みごとに違う冪は `a2`・`a3`・`a5`・`θ` と `k6`・`l6`・`k7`。
`x4` は (R4) の右辺に足される項（全部・帯は 0、最大は `h^{7/2}`：訂正 #842 8080029010）で、`x4 ≤ h^θ` を使う。
`eΞ`・`eA` は (R4) の `Ξ_n`・`A_n` に掛かる h の冪（全部・帯は `0`・`1/2`、最大は `−1/2`・`0`）。 -/
theorem core {ι : Type*} (nrm : (ι → ℝ) → ℝ)
    (add : ∀ u v : ι → ℝ, nrm (fun e => u e + v e) ≤ nrm u + nrm v)
    (sub : ∀ (N : ℕ) (v : ℕ → ι → ℝ),
      nrm (fun e => ∑ n ∈ range N, v n e) ≤ ∑ n ∈ range N, nrm (v n))
    (c : Consts) (hc : c.Valid) {h τ p q : ℝ} {N : ℕ} (hh : 0 < h) (hh1 : h ≤ 1)
    (lo : c.c1 * h ^ 2 ≤ τ) (hN : N * τ ≤ c.T) (p3 : 3 ≤ p)
    (d1 d2 d3 d4 d5 d6 d7 : ι → ℕ → ℝ) (A E U Ξ s Jr Ωr : ℕ → ℝ)
    (E0 : ∀ n, 0 ≤ E n) (U0 : ∀ n, 0 ≤ U n)
    {a2 a3 a5 θ k6 l6 k7 x4 eΞ eA : ℝ}
    (hk6 : 0 ≤ k6) (h6 : k6 * l6 ≤ h ^ θ)
    (t2 : θ ≤ p + a2 - 2) (t3 : θ ≤ p - a3) (t5 : θ ≤ p - 1 / 2 - a5) (t4 : θ ≤ 4) (tp : θ ≤ p)
    (hx4 : x4 ≤ h ^ θ) (tΞ : θ ≤ q + eΞ) (tA : θ ≤ p + eA)
    (R1 : ∀ n < N, nrm (fun e => d1 e n) ≤ c.C1 * h ^ (7:ℝ))
    (R2 : ∀ n < N, nrm (fun e => d2 e n) ≤ c.C2 * h ^ a2 * U (n + 1))
    (R3 : ∀ n < N, nrm (fun e => d3 e n) ≤ c.C3 * τ * h ^ (-a3) * (A n + E n))
    (R4 : ∀ n < N, nrm (fun e => d4 e n)
      ≤ c.C4 * τ * (E n + U n + U (n + 1) + h ^ (-3:ℝ) * E n * U (n + 1) + h ^ (4:ℝ) + x4)
        + (c.C4 * h ^ eΞ * (τ * Ξ n) + c.C4 * h ^ eA * (τ * A n)))
    (R5 : ∀ n < N, nrm (fun e => d5 e n) ≤ c.C5 * h ^ (-a5) * s n)
    (R6 : ∀ n < N, nrm (fun e => d6 e n) ≤ c.C6 * k6 * Jr n)
    (R7 : ∀ n < N, nrm (fun e => d7 e n) ≤ c.C7 * k7 * Ωr n)
    (N1 : ∑ n ∈ range N, τ * A n ^ 2 ≤ c.KA ^ 2 * h ^ (2 * p))
    (N2E : ∀ n < N, E n ≤ c.KE * h ^ p) (N2U : ∀ n ≤ N, U n ≤ c.KU * h ^ p)
    (N3 : ∑ n ∈ range N, τ * Ξ n ≤ c.KΞ * h ^ q)
    (Z1 : ∑ n ∈ range N, s n ≤ c.Ks * h ^ (p - 1 / 2))
    (Z2 : ∑ n ∈ range N, Jr n ≤ c.KJ * l6) :
    nrm (fun e => ∑ n ∈ range N,
        (d1 e n + d2 e n + d3 e n + d4 e n + d5 e n + d6 e n + d7 e n))
      ≤ c.C0 * h ^ θ + c.C7 * k7 * ∑ n ∈ range N, Ωr n := by
  have c1p := hc.c1
  have T0 := hc.T
  have C1p := hc.C1
  have C2p := hc.C2
  have C3p := hc.C3
  have C4p := hc.C4
  have C5p := hc.C5
  have C6p := hc.C6
  have KAp := hc.KA
  have KEp := hc.KE
  have KUp := hc.KU
  have Ksp := hc.Ks
  have KJp := hc.KJ
  have KΞp := hc.KΞ
  have τ0 : 0 < τ := lt_of_lt_of_le (by positivity) lo
  have hp : ∀ x : ℝ, 0 < h ^ x := fun x => rpow_pos_of_pos hh x
  have mono : ∀ {x y : ℝ}, y ≤ x → h ^ x ≤ h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh hh1 hxy
  have Nh : (N:ℝ) * h ^ 2 ≤ c.T / c.c1 := steps_le c1p lo N hN
  have Tc : 0 ≤ c.T / c.c1 := div_nonneg T0 c1p.le
  have Nτ0 : (0:ℝ) ≤ N * τ := by positivity
  have hθ := (hp θ).le
  have h2 : ∀ x : ℝ, h ^ x = h ^ 2 * h ^ (x - 2) := by
    intro x
    rw [← rpow_natCast h 2, ← rpow_add hh]; congr 1; push_cast; ring
  -- 鎖 1：歩の和と 7 つの分の三角不等式
  have stepn : ∀ n < N,
      nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n + d5 e n + d6 e n + d7 e n)
      ≤ c.C1 * h ^ (7:ℝ) + c.C2 * h ^ a2 * U (n + 1) + c.C3 * τ * h ^ (-a3) * (A n + E n)
        + (c.C4 * τ * (E n + U n + U (n + 1) + h ^ (-3:ℝ) * E n * U (n + 1) + h ^ (4:ℝ) + x4)
          + (c.C4 * h ^ eΞ * (τ * Ξ n) + c.C4 * h ^ eA * (τ * A n)))
        + c.C5 * h ^ (-a5) * s n + c.C6 * k6 * Jr n + c.C7 * k7 * Ωr n := by
    intro n hn
    have m7 : nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n + d5 e n + d6 e n + d7 e n)
        ≤ nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n + d5 e n + d6 e n)
          + nrm (fun e => d7 e n) := add _ _
    have m6 : nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n + d5 e n + d6 e n)
        ≤ nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n + d5 e n) + nrm (fun e => d6 e n) :=
      add _ _
    have m5 : nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n + d5 e n)
        ≤ nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n) + nrm (fun e => d5 e n) := add _ _
    have m4 : nrm (fun e => d1 e n + d2 e n + d3 e n + d4 e n)
        ≤ nrm (fun e => d1 e n + d2 e n + d3 e n) + nrm (fun e => d4 e n) := add _ _
    have m3 : nrm (fun e => d1 e n + d2 e n + d3 e n)
        ≤ nrm (fun e => d1 e n + d2 e n) + nrm (fun e => d3 e n) := add _ _
    have m2 : nrm (fun e => d1 e n + d2 e n) ≤ nrm (fun e => d1 e n) + nrm (fun e => d2 e n) :=
      add _ _
    have := R1 n hn
    have := R2 n hn
    have := R3 n hn
    have := R4 n hn
    have := R5 n hn
    have := R6 n hn
    have := R7 n hn
    linarith
  -- 鎖 2：(R1)(R2) に歩の数 `N ≤ T/(c₁h²)`
  have S1 : ∑ _n ∈ range N, c.C1 * h ^ (7:ℝ) ≤ c.T / c.c1 * c.C1 * h ^ θ := by
    rw [sum_const, card_range, nsmul_eq_mul]
    have m := mono (show θ ≤ (7:ℝ) - 2 by linarith)
    calc (N:ℝ) * (c.C1 * h ^ (7:ℝ)) = c.C1 * ((N:ℝ) * h ^ 2) * h ^ ((7:ℝ) - 2) := by
          rw [h2 7]; ring
      _ ≤ c.C1 * (c.T / c.c1) * h ^ θ := by gcongr
      _ = _ := by ring
  have S2 : ∑ n ∈ range N, c.C2 * h ^ a2 * U (n + 1) ≤ c.T / c.c1 * (c.C2 * c.KU) * h ^ θ := by
    have m := mono (show θ ≤ a2 + p - 2 by linarith)
    have k : 0 ≤ c.C2 * c.KU := mul_nonneg C2p KUp
    have a2p := (hp a2).le
    calc ∑ n ∈ range N, c.C2 * h ^ a2 * U (n + 1)
        ≤ ∑ _n ∈ range N, c.C2 * h ^ a2 * (c.KU * h ^ p) :=
          sum_le_sum fun n hn => by
            have := N2U (n + 1) (by have := mem_range.mp hn; omega)
            gcongr
      _ = c.C2 * c.KU * ((N:ℝ) * h ^ 2) * h ^ (a2 + p - 2) := by
          rw [sum_const, card_range, nsmul_eq_mul]
          have e : h ^ a2 * h ^ p = h ^ 2 * h ^ (a2 + p - 2) := by
            rw [← rpow_add hh, h2 (a2 + p)]
          linear_combination (N:ℝ) * c.C2 * c.KU * e
      _ ≤ c.C2 * c.KU * (c.T / c.c1) * h ^ θ := by gcongr
      _ = _ := by ring
  -- 鎖 3：(R3) に Cauchy–Schwarz と (N1)(N2)
  have sq : (h ^ p) ^ 2 = h ^ (2 * p) := by
    rw [← rpow_natCast (h ^ p) 2, ← rpow_mul hh.le]; congr 1; push_cast; ring
  have nn : 0 ≤ √c.T * c.KA * h ^ p :=
    mul_nonneg (mul_nonneg (Real.sqrt_nonneg _) KAp) (hp p).le
  have csA : ∑ n ∈ range N, τ * A n ≤ √c.T * c.KA * h ^ p := by
    have t := time_cs τ0.le N hN A N1
    have e : c.T * (c.KA ^ 2 * h ^ (2 * p)) = (√c.T * c.KA * h ^ p) ^ 2 := by
      rw [mul_pow, mul_pow, Real.sq_sqrt T0, sq]; ring
    rwa [e, Real.sqrt_sq nn] at t
  have S3 : ∑ n ∈ range N, c.C3 * τ * h ^ (-a3) * (A n + E n)
      ≤ c.C3 * (√c.T * c.KA + c.T * c.KE) * h ^ θ := by
    have sE : ∑ n ∈ range N, τ * E n ≤ c.T * c.KE * h ^ p := by
      have k : 0 ≤ c.KE * h ^ p := mul_nonneg KEp (hp p).le
      calc ∑ n ∈ range N, τ * E n ≤ ∑ _n ∈ range N, τ * (c.KE * h ^ p) :=
            sum_le_sum fun n hn => by
              have := N2E n (mem_range.mp hn)
              gcongr
        _ = (N * τ) * (c.KE * h ^ p) := by rw [sum_const, card_range, nsmul_eq_mul]; ring
        _ ≤ c.T * (c.KE * h ^ p) := by gcongr
        _ = _ := by ring
    have m := mono t3
    have a3p := (hp (-a3)).le
    have k : 0 ≤ √c.T * c.KA + c.T * c.KE :=
      add_nonneg (mul_nonneg (Real.sqrt_nonneg _) KAp) (mul_nonneg T0 KEp)
    calc ∑ n ∈ range N, c.C3 * τ * h ^ (-a3) * (A n + E n)
        = c.C3 * h ^ (-a3) * (∑ n ∈ range N, τ * A n + ∑ n ∈ range N, τ * E n) := by
          rw [← sum_add_distrib, mul_sum]; exact sum_congr rfl fun n _ => by ring
      _ ≤ c.C3 * h ^ (-a3) * (√c.T * c.KA * h ^ p + c.T * c.KE * h ^ p) := by gcongr
      _ = c.C3 * (√c.T * c.KA + c.T * c.KE) * (h ^ (-a3) * h ^ p) := by ring
      _ = c.C3 * (√c.T * c.KA + c.T * c.KE) * h ^ (p - a3) := by
          rw [← rpow_add hh]; congr 2; ring
      _ ≤ _ := by gcongr
  -- 鎖 4：(R4)
  have S4 : ∑ n ∈ range N,
      c.C4 * τ * (E n + U n + U (n + 1) + h ^ (-3:ℝ) * E n * U (n + 1) + h ^ (4:ℝ) + x4)
      ≤ c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2) * h ^ θ := by
    have mp := mono tp
    have m4 := mono t4
    have m2p := mono (show θ ≤ -3 + (p + p) by linarith)
    have X : ∀ n < N, E n + U n + U (n + 1) + h ^ (-3:ℝ) * E n * U (n + 1) + h ^ (4:ℝ) + x4
        ≤ (c.KE + 2 * c.KU + c.KE * c.KU + 2) * h ^ θ := by
      intro n hn
      have e1 := N2E n hn
      have u1 := N2U n (by omega)
      have u2 := N2U (n + 1) (by omega)
      have pr : h ^ (-3:ℝ) * E n * U (n + 1) ≤ c.KE * c.KU * h ^ θ := by
        have h3 := (hp (-3)).le
        have kk : 0 ≤ c.KE * c.KU := mul_nonneg KEp KUp
        calc h ^ (-3:ℝ) * E n * U (n + 1)
            ≤ h ^ (-3:ℝ) * (c.KE * h ^ p) * (c.KU * h ^ p) := by
              have := E0 n
              have := U0 (n + 1)
              have : 0 ≤ c.KE * h ^ p := mul_nonneg KEp (hp p).le
              gcongr
          _ = c.KE * c.KU * (h ^ (-3:ℝ) * (h ^ p * h ^ p)) := by ring
          _ = c.KE * c.KU * h ^ (-3 + (p + p)) := by rw [← rpow_add hh, ← rpow_add hh]
          _ ≤ _ := by gcongr
      have a1 : c.KE * h ^ p ≤ c.KE * h ^ θ := by gcongr
      have a2' : c.KU * h ^ p ≤ c.KU * h ^ θ := by gcongr
      linarith
    have k : 0 ≤ c.KE + 2 * c.KU + c.KE * c.KU + 2 := by positivity
    have k2 : 0 ≤ (c.KE + 2 * c.KU + c.KE * c.KU + 2) * h ^ θ := mul_nonneg k hθ
    calc ∑ n ∈ range N,
          c.C4 * τ * (E n + U n + U (n + 1) + h ^ (-3:ℝ) * E n * U (n + 1) + h ^ (4:ℝ) + x4)
        ≤ ∑ _n ∈ range N, c.C4 * τ * ((c.KE + 2 * c.KU + c.KE * c.KU + 2) * h ^ θ) :=
          sum_le_sum fun n hn => by
            have := X n (mem_range.mp hn)
            gcongr
      _ = c.C4 * (N * τ) * ((c.KE + 2 * c.KU + c.KE * c.KU + 2) * h ^ θ) := by
          rw [sum_const, card_range, nsmul_eq_mul]; ring
      _ ≤ c.C4 * c.T * ((c.KE + 2 * c.KU + c.KE * c.KU + 2) * h ^ θ) := by gcongr
      _ = _ := by ring
  -- 鎖 4′：(R4) の曲線の誤差の分に (N3)、`A_n` の分に Cauchy–Schwarz と (N1)
  have S4Ξ : ∑ n ∈ range N, c.C4 * h ^ eΞ * (τ * Ξ n) ≤ c.C4 * c.KΞ * h ^ θ := by
    have m := mono (show θ ≤ eΞ + q by linarith)
    have e0 := (hp eΞ).le
    have k : 0 ≤ c.C4 * c.KΞ := mul_nonneg C4p KΞp
    calc ∑ n ∈ range N, c.C4 * h ^ eΞ * (τ * Ξ n)
        = c.C4 * h ^ eΞ * ∑ n ∈ range N, τ * Ξ n := by rw [mul_sum]
      _ ≤ c.C4 * h ^ eΞ * (c.KΞ * h ^ q) := by gcongr
      _ = c.C4 * c.KΞ * (h ^ eΞ * h ^ q) := by ring
      _ = c.C4 * c.KΞ * h ^ (eΞ + q) := by rw [← rpow_add hh]
      _ ≤ _ := by gcongr
  have S4A : ∑ n ∈ range N, c.C4 * h ^ eA * (τ * A n) ≤ c.C4 * (√c.T * c.KA) * h ^ θ := by
    have m := mono (show θ ≤ eA + p by linarith)
    have e0 := (hp eA).le
    have k : 0 ≤ c.C4 * (√c.T * c.KA) :=
      mul_nonneg C4p (mul_nonneg (Real.sqrt_nonneg _) KAp)
    calc ∑ n ∈ range N, c.C4 * h ^ eA * (τ * A n)
        = c.C4 * h ^ eA * ∑ n ∈ range N, τ * A n := by rw [mul_sum]
      _ ≤ c.C4 * h ^ eA * (√c.T * c.KA * h ^ p) := by gcongr
      _ = c.C4 * (√c.T * c.KA) * (h ^ eA * h ^ p) := by ring
      _ = c.C4 * (√c.T * c.KA) * h ^ (eA + p) := by rw [← rpow_add hh]
      _ ≤ _ := by gcongr
  -- 鎖 5：(R5)(R6) に (Z1)(Z2)。(R7) は歩で足すだけ（右辺に残す）
  have S5 : ∑ n ∈ range N, c.C5 * h ^ (-a5) * s n ≤ c.C5 * c.Ks * h ^ θ := by
    have m := mono (show θ ≤ -a5 + (p - 1 / 2) by linarith)
    have a5p := (hp (-a5)).le
    have k : 0 ≤ c.C5 * c.Ks := mul_nonneg C5p Ksp
    calc ∑ n ∈ range N, c.C5 * h ^ (-a5) * s n = c.C5 * h ^ (-a5) * ∑ n ∈ range N, s n := by
          rw [mul_sum]
      _ ≤ c.C5 * h ^ (-a5) * (c.Ks * h ^ (p - 1 / 2)) := by gcongr
      _ = c.C5 * c.Ks * (h ^ (-a5) * h ^ (p - 1 / 2)) := by ring
      _ = c.C5 * c.Ks * h ^ (-a5 + (p - 1 / 2)) := by rw [← rpow_add hh]
      _ ≤ _ := by gcongr
  have S6 : ∑ n ∈ range N, c.C6 * k6 * Jr n ≤ c.C6 * c.KJ * h ^ θ := by
    have k : 0 ≤ c.C6 * c.KJ := mul_nonneg C6p KJp
    calc ∑ n ∈ range N, c.C6 * k6 * Jr n = c.C6 * k6 * ∑ n ∈ range N, Jr n := by rw [mul_sum]
      _ ≤ c.C6 * k6 * (c.KJ * l6) := by gcongr
      _ = c.C6 * c.KJ * (k6 * l6) := by ring
      _ ≤ _ := by gcongr
  have S7 : ∑ n ∈ range N, c.C7 * k7 * Ωr n = c.C7 * k7 * ∑ n ∈ range N, Ωr n := by rw [mul_sum]
  -- 鎖 6：足す
  refine (sub N fun n e => d1 e n + d2 e n + d3 e n + d4 e n + d5 e n + d6 e n + d7 e n).trans ?_
  refine (sum_le_sum fun n hn => stepn n (mem_range.mp hn)).trans ?_
  simp only [sum_add_distrib]
  have e : c.C0 * h ^ θ = c.T / c.c1 * c.C1 * h ^ θ + c.T / c.c1 * (c.C2 * c.KU) * h ^ θ
      + c.C3 * (√c.T * c.KA + c.T * c.KE) * h ^ θ
      + (c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2) * h ^ θ
        + (c.C4 * c.KΞ * h ^ θ + c.C4 * (√c.T * c.KA) * h ^ θ))
      + c.C5 * c.Ks * h ^ θ + c.C6 * c.KJ * h ^ θ := by
    unfold Consts.C0; ring
  rw [e]
  linarith

variable {ι : Type*}

/-- (P1) から、`Q` は 7 つの分の歩の和。 -/
theorem Q_eq {c : Consts} {R : Run ι} (H : Base c R) :
    R.Q = fun e => ∑ n ∈ range R.N,
      (R.d1 e n + R.d2 e n + R.d3 e n + R.d4 e n + R.d5 e n + R.d6 e n + R.d7 e n) :=
  funext fun e => sum_congr rfl fun n hn => H.P1 e n (mem_range.mp hn)

/-- 丸めの項の読み：和の限り `S ≤ K·h^b` を入れると、`C₇h^aS ≤ C₇K·h^θ`（`θ ≤ a + b`、`h ≤ 1`）。系だけが使う。 -/
theorem omega_le {h C7 K S a b θ : ℝ} (hh : 0 < h) (h1 : h ≤ 1) (hC : 0 ≤ C7) (hK : 0 ≤ K)
    (hS : S ≤ K * h ^ b) (hθ : θ ≤ a + b) : C7 * h ^ a * S ≤ C7 * K * h ^ θ := by
  have ha := (rpow_pos_of_pos hh a).le
  calc C7 * h ^ a * S ≤ C7 * h ^ a * (K * h ^ b) := mul_le_mul_of_nonneg_left hS (mul_nonneg hC ha)
    _ = C7 * K * h ^ (a + b) := by rw [rpow_add hh]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (rpow_le_rpow_of_exponent_ge hh h1 hθ) (mul_nonneg hC hK)

/-- **定理 L（全部の箱）・主な文**：`F ≤ C₀·h^q + C₇h^{−1}Σ_nΩ_n`（192 の (L-全)）。丸めの項 `Σ_nΩ_n` に条件を置かず、右辺に残す。
前の項の次数を決めるのは (R4) の曲線の誤差の 1 行（(N3)）。`C₀ = c.C0`・`C₇` は h・τ・歩の数・箱の数に依らない。
2 相の粘性が同じ時の行（192 の 2 節の範囲）。 -/
theorem L_all_Ω [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxesΩ c R) :
    R.F ≤ c.C0 * R.h ^ R.q + c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ω n := by
  have hh := H.h_pos
  have q1 := H.q_range.1
  have q2 := H.q_range.2
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  have key := core (nrmAll R.h) (nrmAll_add hh.le) (nrmAll_sum hh.le) c hc hh H.h_le_one H.G1.1
    H.horizon H.p_range.1 R.d1 R.d2 R.d3 R.d4 R.d5 R.d6 R.d7 R.A R.E R.U R.Ξ R.s R.J R.Ω
    H.E_nonneg H.U_nonneg (a2 := 3) (a3 := 1 / 2) (a5 := 0) (θ := R.q) (eΞ := 0) (eA := 1 / 2)
    (k6 := R.h ^ (-(1 / 2) : ℝ)) (l6 := R.h ^ R.p) (k7 := R.h ^ (-1:ℝ))
    (rpow_pos_of_pos hh _).le
    (by rw [← rpow_add hh]; exact mono (by linarith))
    (by linarith) (by linarith) (by linarith) (by linarith [H.p_range.2]) (by linarith)
    (x4 := 0) (rpow_pos_of_pos hh _).le (by linarith) (by linarith)
    H.R1 H.R2 H.R3 (fun n hn => (H.R4 n hn).trans (le_of_eq (by
      rw [rpow_zero]; unfold Run.X; ring)))
    (fun n hn => by simpa using H.R5 n hn) H.R6 H.R7
    H.N1 H.N2E H.N2U H.N3 H.Z1 H.Z2
  have e : R.F = nrmAll R.h R.Q := rfl
  rw [e, Q_eq H.toBase]
  exact key

/-- **定理 L（全部の箱）・丸めの和の仮定つきの系**：(Z3) `Σ_nΩ_n ≤ K_Ωh^{p+1/2}` を足すと `F ≤ C·h^q`、`C = C₀ + C₇K_Ω`。 -/
theorem L_all [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxes c R) :
    R.F ≤ c.C * R.h ^ R.q := by
  have t := L_all_Ω c hc R H.toAllBoxesΩ
  have o := omega_le (a := -1) (θ := R.q) H.h_pos H.h_le_one hc.C7 hc.KΩ H.Z3
    (by linarith [H.q_range.2])
  rw [Consts.C_eq, add_mul]
  linarith

/-- 帯の読みの丸めの項の約分：`h^x/N^{1/2}·(N^{1/2}h^y) ≤ h^{x+y}`（`N = 0` でも成る）。 -/
theorem band_cancel {h : ℝ} (hh : 0 < h) (m : ℕ) (x y : ℝ) :
    h ^ x / √(m : ℝ) * (√(m : ℝ) * h ^ y) ≤ h ^ (x + y) := by
  rw [rpow_add hh]
  rcases eq_or_lt_of_le (Real.sqrt_nonneg (m : ℝ)) with z | z
  · rw [← z, div_zero, zero_mul]
    exact mul_nonneg (rpow_pos_of_pos hh _).le (rpow_pos_of_pos hh _).le
  · have z' := z.ne'
    apply le_of_eq; field_simp

/-- **定理 L（帯の箱）・主な文**：`F^帯 ≤ C₀·h^q + C₇h^{−2}N_帯^{−1/2}Σ_nΩ_n^帯`（192 の (L-帯)）。丸めの項は条件なしで右辺に残す。
帯の列の (Z2) は仮定のまま（`BandΩ` の注）。 -/
theorem L_band_Ω (c : Consts) (hc : c.Valid) (R : Run ι) (H : BandΩ c R) :
    R.FBand ≤ c.C0 * R.h ^ R.q
      + c.C7 * (R.h ^ (-2:ℝ) / √(R.band.card : ℝ)) * ∑ n ∈ range R.N, R.Ωband n := by
  have hh := H.h_pos
  have q1 := H.q_range.1
  have q2 := H.q_range.2
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  have sN : 0 ≤ √(R.band.card : ℝ) := Real.sqrt_nonneg _
  have key := core (nrmBand R.band) (nrmBand_add R.band) (nrmBand_sum R.band) c hc hh H.h_le_one
    H.G1.1 H.horizon H.p_range.1 R.d1 R.d2 R.d3 R.d4 R.d5 R.d6 R.d7 R.A R.E R.U R.Ξ R.s R.J R.Ωband
    H.E_nonneg H.U_nonneg (a2 := 5 / 2) (a3 := 1 / 2) (a5 := 0) (θ := R.q) (eΞ := 0) (eA := 1 / 2)
    (k6 := R.h ^ (-(3 / 2) : ℝ) / √(R.band.card : ℝ)) (l6 := √(R.band.card : ℝ) * R.h ^ (R.p + 1))
    (k7 := R.h ^ (-2:ℝ) / √(R.band.card : ℝ))
    (div_nonneg (rpow_pos_of_pos hh _).le sN)
    ((band_cancel hh _ _ _).trans (mono (by linarith)))
    (by linarith) (by linarith) (by linarith) (by linarith [H.p_range.2]) (by linarith)
    (x4 := 0) (rpow_pos_of_pos hh _).le (by linarith) (by linarith)
    H.R1 H.R2 H.R3 (fun n hn => (H.R4 n hn).trans (le_of_eq (by
      rw [rpow_zero]; unfold Run.X; ring)))
    (fun n hn => by simpa using H.R5 n hn) H.R6 H.R7
    H.N1 H.N2E H.N2U H.N3 H.Z1 H.Z2
  have e : R.FBand = nrmBand R.band R.Q := rfl
  rw [e, Q_eq H.toBase]
  exact key

/-- 帯の列の丸めの項の読み：`Σ_nΩ_n^帯 ≤ K·N_帯^{1/2}h^b` を入れると `C₇(h^{−2}/N_帯^{1/2})Σ_nΩ_n^帯 ≤ C₇K·h^θ`（`θ ≤ b − 2`）。 -/
theorem omega_band_le {h C7 K S b θ : ℝ} {m : ℕ} (hh : 0 < h) (h1 : h ≤ 1) (hC : 0 ≤ C7) (hK : 0 ≤ K)
    (hS : S ≤ K * (√(m : ℝ) * h ^ b)) (hθ : θ ≤ -2 + b) :
    C7 * (h ^ (-2:ℝ) / √(m : ℝ)) * S ≤ C7 * K * h ^ θ := by
  have k : 0 ≤ h ^ (-2:ℝ) / √(m : ℝ) := div_nonneg (rpow_pos_of_pos hh _).le (Real.sqrt_nonneg _)
  calc C7 * (h ^ (-2:ℝ) / √(m : ℝ)) * S
      ≤ C7 * (h ^ (-2:ℝ) / √(m : ℝ)) * (K * (√(m : ℝ) * h ^ b)) :=
        mul_le_mul_of_nonneg_left hS (mul_nonneg hC k)
    _ = C7 * K * (h ^ (-2:ℝ) / √(m : ℝ) * (√(m : ℝ) * h ^ b)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left
        ((band_cancel hh m _ _).trans (rpow_le_rpow_of_exponent_ge hh h1 hθ)) (mul_nonneg hC hK)

/-- **定理 L（帯の箱）・丸めの和の仮定つきの系**：帯の列の (Z3) を足すと `F^帯 ≤ C·h^q`（帯の列の (Z2) も仮定：`BandΩ` の注）。 -/
theorem L_band (c : Consts) (hc : c.Valid) (R : Run ι) (H : Band c R) :
    R.FBand ≤ c.C * R.h ^ R.q := by
  have t := L_band_Ω c hc R H.toBandΩ
  have o := omega_band_le (θ := R.q) H.h_pos H.h_le_one hc.C7 hc.KΩ H.Z3
    (by linarith [H.q_range.2])
  rw [Consts.C_eq, add_mul]
  linarith

/-- **定理 L（最大の箱）・丸めの項を右辺に残した形・(R4) の前の字**：どの箱でも `|Q_e| ≤ C₀·h^{q−1/2} + C₇h^{−1}Σ_nΩ_n^∞`。
(Z2) の最大の列 `Σ_n J_n^∞ ≤ K_J h^p` は仮定のまま。**(R4) の今の字（`h^{−1/2}(E_n + U_n)` つき。192 の (L-大) そのまま）の主な文は
`BudgetNow.lean` の `L_max_EU_Ω`**。(Z2) の最大の列を使わない形（`h^{p−3/2}`）は同じファイルの `L_max_direct_EU_Ω`・`L_max_now_EU_Ω`。 -/
theorem L_max_Ω (c : Consts) (hc : c.Valid) (R : Run ι) (H : MaxBoxΩ c R) (e : ι) :
    |R.Q e| ≤ c.C0 * R.h ^ (R.q - 1 / 2)
      + c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ωinf n := by
  have hh := H.h_pos
  have q1 := H.q_range.1
  have q2 := H.q_range.2
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  have key := core (fun v : ι → ℝ => |v e|) (fun u v => abs_add_le _ _)
    (fun N v => abs_sum_le_sum_abs _ _) c hc hh H.h_le_one
    H.G1.1 H.horizon H.p_range.1 R.d1 R.d2 R.d3 R.d4 R.d5 R.d6 R.d7 R.A R.E R.U R.Ξ R.s R.Jinf R.Ωinf
    H.E_nonneg H.U_nonneg (a2 := 2) (a3 := 1) (a5 := 1 / 2) (θ := R.q - 1 / 2) (eΞ := -(1 / 2)) (eA := 0)
    (k6 := R.h ^ (-1:ℝ)) (l6 := R.h ^ R.p) (k7 := R.h ^ (-1:ℝ))
    (rpow_pos_of_pos hh _).le
    (by rw [← rpow_add hh]; exact mono (by linarith))
    (by linarith) (by linarith) (by linarith) (by linarith [H.p_range.2]) (by linarith)
    (x4 := R.h ^ (7 / 2 : ℝ))
    (mono (by linarith [H.p_range.2])) (by linarith) (by linarith)
    (fun n hn => H.R1 n hn e) (fun n hn => H.R2 n hn e) (fun n hn => H.R3 n hn e)
    (fun n hn => (H.R4 n hn e).trans (le_of_eq (by rw [rpow_zero]; unfold Run.X; ring)))
    (fun n hn => H.R5 n hn e) (fun n hn => H.R6 n hn e)
    (fun n hn => H.R7 n hn e) H.N1 H.N2E H.N2U H.N3 H.Z1 H.Z2
  rw [Q_eq H.toBase]
  exact key

/-- **定理 L（最大の箱）・丸めの和の仮定つきの系**：最大の列の (Z3) `Σ_nΩ_n^∞ ≤ K_Ωh^p` を足すと、どの箱でも `|Q_e| ≤ C·h^{q−1/2}`。
(Z2) の最大の列も仮定（`MaxBoxΩ` の注）。 -/
theorem L_max (c : Consts) (hc : c.Valid) (R : Run ι) (H : MaxBox c R) (e : ι) :
    |R.Q e| ≤ c.C * R.h ^ (R.q - 1 / 2) := by
  have t := L_max_Ω c hc R H.toMaxBoxΩ e
  have o := omega_le (a := -1) (θ := R.q - 1 / 2) H.h_pos H.h_le_one hc.C7 hc.KΩ H.Z3
    (by linarith [H.q_range.2])
  rw [Consts.C_eq, add_mul]
  linarith

/-- **系①・全部の箱（`R ≤ Ch^p` だけで読んだ数。192 の系 1・系 2）：主（`p = 4`）で `F_α ≤ C h³`、系（`p = 3.5`）で `F_α ≤ C h^{2.5}`**。
仮定は (Z3) でなく、残差の条件 `R ≤ Ch^p` に含まれる `Σ_nΩ_n ≤ K·h^p`。`K` は走りの全称の前の数。丸めの項は (N3) の行に並ぶ。 -/
theorem order_all_R (c : Consts) (hc : c.Valid) {K : ℝ} (hK : 0 ≤ K) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι),
      (∀ α, AllBoxesΩ c (R α) ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ K * (R α).h ^ (R α).p) → ∀ α,
        ((R α).p = 4 → (R α).F ≤ C * (R α).h ^ (3:ℝ))
        ∧ ((R α).p = 7 / 2 → (R α).F ≤ C * (R α).h ^ (5 / 2 : ℝ)) := by
  refine ⟨c.C0 + c.C7 * K, fun P ι _ R H α => ?_⟩
  have key : (R α).F ≤ (c.C0 + c.C7 * K) * (R α).h ^ ((R α).p - 1) := by
    obtain ⟨A, S⟩ := H α
    have t := L_all_Ω c hc (R α) A
    have o := omega_le (a := -1) (θ := (R α).p - 1) A.h_pos A.h_le_one hc.C7 hK S (by linarith)
    have m := mul_le_mul_of_nonneg_left
      (rpow_le_rpow_of_exponent_ge A.h_pos A.h_le_one A.q_range.1) hc.C0_nonneg
    rw [add_mul]
    linarith
  refine ⟨fun hp => ?_, fun hp => ?_⟩
  all_goals
    rw [hp] at key
    exact key.trans (le_of_eq (by congr 2; norm_num))

/-- **系②・全部の箱の次数・今の仮定で言える所（`q = p − 1`。192 の系 1・系 2）。丸めの和の仮定つき（欄 (Z3)。この次数には余分に強い。
要らない形は `order_all_R`）：どの相でも、主（`p = 4`）で `F_α ≤ C h³`、系（`p = 3.5`）で `F_α ≤ C h^{2.5}`**。`C` は、定数の組 `c` だけで決まり、相・箱の型と数・h・τ・歩の数の全称の前に在る。 -/
theorem order_all_now (c : Consts) (hc : c.Valid) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι),
      (∀ α, AllBoxes c (R α) ∧ (R α).q = (R α).p - 1) → ∀ α,
        ((R α).p = 4 → (R α).F ≤ C * (R α).h ^ (3:ℝ))
        ∧ ((R α).p = 7 / 2 → (R α).F ≤ C * (R α).h ^ (5 / 2 : ℝ)) := by
  refine ⟨c.C, fun P ι _ R H α => ⟨fun hp => ?_, fun hp => ?_⟩⟩
  all_goals
    have t := L_all c hc (R α) (H α).1
    rw [(H α).2, hp] at t
    exact t.trans (le_of_eq (by congr 2; norm_num))

/-- **全部の箱の次数・仮定 (β₂) の下（`q = p − 1/2`。192 の系 5）：主（`p = 4`）で `F_α ≤ C h^{3.5}`、系（`p = 3.5`）で `F_α ≤ C h³`**。
**(β₂) は証明が無い**（Issue #892）。Lean の文に出るのは、その帰結の (N3)、`q = p − 1/2`（192 の命題 ν2。(β₂) から出る所は紙）。
**丸めの和の仮定つき**（欄 (Z3)。紙では、この次数で消えると読む時に要る大きさ。範囲つき）。右辺に残した形は `L_all_Ω` を `q = p − 1/2` で。 -/
theorem order_all_beta2 (c : Consts) (hc : c.Valid) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι),
      (∀ α, AllBoxes c (R α) ∧ (R α).q = (R α).p - 1 / 2) → ∀ α,
        ((R α).p = 4 → (R α).F ≤ C * (R α).h ^ (7 / 2 : ℝ))
        ∧ ((R α).p = 7 / 2 → (R α).F ≤ C * (R α).h ^ (3:ℝ)) := by
  refine ⟨c.C, fun P ι _ R H α => ⟨fun hp => ?_, fun hp => ?_⟩⟩
  all_goals
    have t := L_all c hc (R α) (H α).1
    rw [(H α).2, hp] at t
    exact t.trans (le_of_eq (by congr 2; norm_num))

/-- **系②・帯の箱・自分の列（(Z2)(Z3) の帯の列を仮定した読み。丸めの和の仮定つき）の次数**：今の仮定（`q = p − 1`）で主 3 次・系 2.5 次、
(β₂) の下（`q = p − 1/2`）で主 3.5 次・系 3 次。帯の列を使わない読みは `BudgetNow.lean`（動かない時：`L_band_direct`）と、
192 の系 3（動く時。Lean は `BudgetNow.band_le_all` の 1 行めまで）。 -/
theorem order_band (c : Consts) (hc : c.Valid) :
    ∃ C : ℝ, ∀ (P ι : Type) (R : P → Run ι), (∀ α, Band c (R α)) → ∀ α,
      ((R α).q = (R α).p - 1 → ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (3:ℝ))
        ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (5 / 2 : ℝ)))
      ∧ ((R α).q = (R α).p - 1 / 2 → ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (7 / 2 : ℝ))
        ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (3:ℝ))) := by
  refine ⟨c.C, fun P ι R H α => ⟨fun hq => ⟨fun hp => ?_, fun hp => ?_⟩,
    fun hq => ⟨fun hp => ?_, fun hp => ?_⟩⟩⟩
  all_goals
    have t := L_band c hc (R α) (H α)
    rw [hq, hp] at t
    exact t.trans (le_of_eq (by congr 2; norm_num))

/-- **系②・最大の箱・自分の列（(Z2)(Z3) の最大の列を仮定した読み。丸めの和の仮定つき）の次数**：今の仮定（`q = p − 1`）で主 2.5 次・系 2 次、
(β₂) の下（`q = p − 1/2`）で主 3 次・系 2.5 次。 -/
theorem order_max (c : Consts) (hc : c.Valid) :
    ∃ C : ℝ, ∀ (P ι : Type) (R : P → Run ι), (∀ α, MaxBox c (R α)) → ∀ α e,
      ((R α).q = (R α).p - 1 → ((R α).p = 4 → |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
        ∧ ((R α).p = 7 / 2 → |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ)))
      ∧ ((R α).q = (R α).p - 1 / 2 → ((R α).p = 4 → |(R α).Q e| ≤ C * (R α).h ^ (3:ℝ))
        ∧ ((R α).p = 7 / 2 → |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))) := by
  refine ⟨c.C, fun P ι R H α e => ⟨fun hq => ⟨fun hp => ?_, fun hp => ?_⟩,
    fun hq => ⟨fun hp => ?_, fun hp => ?_⟩⟩⟩
  all_goals
    have t := L_max c hc (R α) (H α) e
    rw [hq, hp] at t
    exact t.trans (le_of_eq (by congr 2; norm_num))

/-! ## 5b. (R4) の分・(R7) の分と、ほかの分を別々に読む部品（192 の系 4 の証明）

全部の箱の `F` を丸ごと `h^{−1}` 倍・`h^{−1/2}` 倍すると、(R4) の曲線の誤差の分で半次失う。系 4 は (R4) の分だけを自分の列
（最大・帯）で読み、ほかの分を全部の箱の列から読む。 -/

/-- (R4)(R7) のほかの 5 つの分の、歩の和（(R7) は丸めの項なので `Run.part7` に分ける）。 -/
noncomputable def Run.rest (R : Run ι) (e : ι) : ℝ := ∑ n ∈ range R.N,
  (R.d1 e n + R.d2 e n + R.d3 e n + 0 + R.d5 e n + R.d6 e n + 0)

/-- (R4) の分の、歩の和。 -/
noncomputable def Run.part4 (R : Run ι) (e : ι) : ℝ := ∑ n ∈ range R.N, R.d4 e n

/-- (R7) の分（点の写しの残り）の、歩の和。 -/
noncomputable def Run.part7 (R : Run ι) (e : ι) : ℝ := ∑ n ∈ range R.N, R.d7 e n

/-- `Q = (ほかの分) + (R4) の分 + (R7) の分`。 -/
theorem Q_split {c : Consts} {R : Run ι} (H : Base c R) :
    R.Q = fun e => R.rest e + R.part4 e + R.part7 e := by
  rw [Q_eq H]
  funext e
  unfold Run.rest Run.part4 Run.part7
  rw [← sum_add_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun n _ => by ring

/-- **(R7) の分の和**：1 歩の上界 `C₇k₇Ω_n` を歩で足すだけ（192 の 3 節の証明の 8）。`Ω_n` の和に条件は要らない。 -/
theorem part7_sum (nrm : (ι → ℝ) → ℝ)
    (sub : ∀ (N : ℕ) (v : ℕ → ι → ℝ),
      nrm (fun e => ∑ n ∈ range N, v n e) ≤ ∑ n ∈ range N, nrm (v n))
    (R : Run ι) {K : ℝ} {w : ℕ → ℝ} (R7 : ∀ n < R.N, nrm (fun e => R.d7 e n) ≤ K * w n) :
    nrm R.part7 ≤ K * ∑ n ∈ range R.N, w n := by
  refine (sub R.N fun n e => R.d7 e n).trans ?_
  rw [mul_sum]
  exact sum_le_sum fun n hn => R7 n (mem_range.mp hn)

/-- 定数の (R4) の分だけを 0 に替えた物の `C₀` は、元の `C₀` 以下。 -/
theorem Consts.C_drop4 {c : Consts} (hc : c.Valid) : ({ c with C4 := 0 } : Consts).C0 ≤ c.C0 := by
  have := hc.C4; have := hc.T; have := hc.KE; have := hc.KU; have := hc.KΞ; have := hc.KA
  have : 0 ≤ c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2) + c.C4 * (c.KΞ + √c.T * c.KA) := by
    positivity
  unfold Consts.C0
  simp only [zero_mul, add_zero]
  linarith

/-- **ほかの分・全部の箱**：`h(Σ_e rest_e²)^{1/2} ≤ C₀·h^{p−1/2}`（曲線の誤差も丸めの項も含まないので、`q` に依らず、
(Z3) は要らない）。 -/
theorem rest_all [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxesΩ c R) :
    nrmAll R.h R.rest ≤ c.C0 * R.h ^ (R.p - 1 / 2) := by
  have hh := H.h_pos
  have hv : ({ c with C4 := 0 } : Consts).Valid :=
    { c1 := hc.c1, T := hc.T, C1 := hc.C1, C2 := hc.C2, C3 := hc.C3, C4 := le_rfl, C5 := hc.C5,
      C6 := hc.C6, C7 := hc.C7, KA := hc.KA, KE := hc.KE, KU := hc.KU, Ks := hc.Ks, KJ := hc.KJ,
      KΩ := hc.KΩ, KΞ := hc.KΞ }
  have key := core (nrmAll R.h) (nrmAll_add hh.le) (nrmAll_sum hh.le) { c with C4 := 0 } hv hh
    H.h_le_one H.G1.1
    H.horizon H.p_range.1 R.d1 R.d2 R.d3 (fun _ _ => 0) R.d5 R.d6 (fun _ _ => 0) R.A R.E R.U
    (fun _ => 0) R.s
    R.J (fun _ => 0) H.E_nonneg H.U_nonneg (a2 := 3) (a3 := 1 / 2) (a5 := 0) (θ := R.p - 1 / 2)
    (q := R.p - 1 / 2) (eΞ := 0) (eA := 1 / 2)
    (k6 := R.h ^ (-(1 / 2) : ℝ)) (l6 := R.h ^ R.p) (k7 := 0)
    (rpow_pos_of_pos hh _).le
    (by rw [← rpow_add hh]; apply le_of_eq; congr 1; ring)
    (by linarith) (by linarith) (by linarith) (by linarith [H.p_range.2]) (by linarith)
    (x4 := 0) (rpow_pos_of_pos hh _).le (by linarith) (by linarith)
    H.R1 H.R2 H.R3 (fun n _ => by simp [nrmAll])
    (fun n hn => by simpa using H.R5 n hn) H.R6 (fun n _ => by simp [nrmAll])
    H.N1 H.N2E H.N2U (by
      have := mul_nonneg hc.KΞ (rpow_pos_of_pos hh (R.p - 1 / 2)).le
      simpa using this) H.Z1 H.Z2
  rw [sum_const_zero, mul_zero, add_zero] at key
  exact key.trans (mul_le_mul_of_nonneg_right (Consts.C_drop4 hc) (rpow_pos_of_pos hh _).le)

/-- **(R4) の分だけの鎖**：1 歩の上界の右辺が `C₄τ(X_n + x₄ + h^{eΞ}Ξ_n + h^{eA}A_n)` なら、歩の和は `C₀·h^θ`、
`θ ≤ min(p, 4, q + eΞ, p + eA)`、`x₄ ≤ h^θ`。 -/
theorem part4_core (nrm : (ι → ℝ) → ℝ)
    (add : ∀ u v : ι → ℝ, nrm (fun e => u e + v e) ≤ nrm u + nrm v)
    (sub : ∀ (N : ℕ) (v : ℕ → ι → ℝ),
      nrm (fun e => ∑ n ∈ range N, v n e) ≤ ∑ n ∈ range N, nrm (v n))
    (zero : nrm (fun _ => 0) ≤ 0) (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R)
    (N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q) {θ x4 eΞ eA : ℝ} (tp : θ ≤ R.p)
    (t4 : θ ≤ 4) (hx4 : x4 ≤ R.h ^ θ) (tΞ : θ ≤ R.q + eΞ) (tA : θ ≤ R.p + eA)
    (R4 : ∀ n < R.N, nrm (fun e => R.d4 e n) ≤ c.C4 * R.τ * (R.X n + x4)
      + (c.C4 * R.h ^ eΞ * (R.τ * R.Ξ n) + c.C4 * R.h ^ eA * (R.τ * R.A n))) :
    nrm R.part4 ≤ c.C0 * R.h ^ θ := by
  have hh := H.h_pos
  have hp := (rpow_pos_of_pos hh θ).le
  have hv : (⟨c.c1, c.c2, c.T, 0, 0, 0, c.C4, 0, 0, 0, c.KA, c.KE, c.KU, 0, 0, 0, c.KΞ⟩
      : Consts).Valid :=
    { c1 := hc.c1, T := hc.T, C1 := le_rfl, C2 := le_rfl, C3 := le_rfl, C4 := hc.C4, C5 := le_rfl,
      C6 := le_rfl, C7 := le_rfl, KA := hc.KA, KE := hc.KE, KU := hc.KU, Ks := le_rfl,
      KJ := le_rfl, KΩ := le_rfl, KΞ := hc.KΞ }
  have key := core nrm add sub
    ⟨c.c1, c.c2, c.T, 0, 0, 0, c.C4, 0, 0, 0, c.KA, c.KE, c.KU, 0, 0, 0, c.KΞ⟩ hv hh H.h_le_one
    H.G1.1 H.horizon H.p_range.1 (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) R.d4 (fun _ _ => 0)
    (fun _ _ => 0) (fun _ _ => 0) R.A R.E R.U R.Ξ (fun _ => 0) (fun _ => 0) (fun _ => 0)
    H.E_nonneg H.U_nonneg (a2 := 2) (a3 := 0) (a5 := -(1 / 2)) (θ := θ) (q := R.q) (eΞ := eΞ)
    (eA := eA) (k6 := 0) (l6 := 0) (k7 := 0) le_rfl (by simpa using hp)
    (by linarith) (by linarith) (by linarith) t4 tp hx4 tΞ tA
    (fun n _ => by simpa using zero) (fun n _ => by simpa using zero)
    (fun n _ => by simpa using zero) (fun n hn => (R4 n hn).trans (le_of_eq (by unfold Run.X; rfl)))
    (fun n _ => by simpa using zero) (fun n _ => by simpa using zero)
    (fun n _ => by simpa using zero) H.N1 H.N2E H.N2U N3 (by simp) (by simp)
  have e : (fun e => ∑ n ∈ range R.N, ((0:ℝ) + 0 + 0 + R.d4 e n + 0 + 0 + 0)) = R.part4 := by
    funext e; unfold Run.part4; exact sum_congr rfl fun n _ => by ring
  rw [e, sum_const_zero, mul_zero, add_zero] at key
  refine key.trans (mul_le_mul_of_nonneg_right ?_ hp)
  have h1 := hc.C1; have h2 := hc.C2; have h3 := hc.C3; have h5 := hc.C5; have h6 := hc.C6
  have a1 := hc.T; have a2 := hc.KE; have a3 := hc.KU; have a4 := hc.KA
  have a5 := hc.Ks; have a6 := hc.KJ; have a8 := hc.c1
  have t1 : 0 ≤ c.T / c.c1 * (c.C1 + c.C2 * c.KU) := by positivity
  have t2 : 0 ≤ c.C3 * (√c.T * c.KA + c.T * c.KE) := by positivity
  have t3 : 0 ≤ c.C5 * c.Ks + c.C6 * c.KJ := by positivity
  unfold Consts.C0
  simp only [zero_mul, add_zero, mul_zero, zero_add]
  linarith

/-! ## 6. 空でない事（C #842 8079994119 の 4 節の案：(R3) と (N1) が等号の例）

箱は 2 つ（`Bool`）、片の点は 1 つ。`h` は任意（`0 < h ≤ 1`、`N h² = 1`：`h = 1/(k+1)`・`N = (k+1)²` が在る）。
入力は `A_n = h^p`（(N1) が等号）、欠けは箱 `true` の (R3) の分だけ（その読みの (R3) が等号）、
ほかの入力と分は 0、定数は全部 1。付け替え `M` は片から作った物で `(1, −1)`（0 でなく、和は 0）。
結論の読みは `h^{p−1/2}`（最大の箱は `h^{p−1}`）ちょうどで、冪は落とせない。
**全部 0 の例ではないが、(R1)(R2)(R4)〜(R7)・(N2)・(Z) の欄は、入力 0 で満たしている**（その欄は自明に成る）。
最大の読みの (R4) の欄は、訂正 #842 8080029010 の形 `C₄τ(X_n + h^{7/2})`（例では左辺 0）。 -/

/-- 例の片：点 1 つ、箱 2 つ。`K` の片では箱 `true` の基底が 1、`K′` の片では箱 `false` の基底が 1。 -/
noncomputable def exSliver : Sliver Bool Unit where
  atoms := univ
  μ := fun _ => 1
  yK := fun _ => 1
  yK' := fun _ => 1
  BK := fun e _ => if e then 1 else 0
  BK' := fun e _ => if e then 0 else 1

/-- 例の片は 1 の分割を満たし、付け替えは `(1, −1)`（0 でない。和は 0）。 -/
theorem exSliver_facts :
    (∀ a ∈ exSliver.atoms, ∑ e : Bool, exSliver.BK e a = 1)
    ∧ (∀ a ∈ exSliver.atoms, ∑ e : Bool, exSliver.BK' e a = 1)
    ∧ exSliver.M 1 true = 1 ∧ exSliver.M 1 false = -1 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [exSliver, Sliver.M]

/-- 例の定数：全部 1。 -/
noncomputable def exConsts : Consts := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1⟩

theorem exConsts_valid : exConsts.Valid := by
  constructor <;> norm_num [exConsts]

/-- 例の走り。引数の `q` は (R3) の分の冪（読みごとに選ぶ）。曲線の誤差は 0 なので、(N3) は `q = p − 1/2` で成る。 -/
noncomputable def exRun (h : ℝ) (N : ℕ) (p q : ℝ) : Run Bool where
  h := h
  τ := h ^ 2
  N := N
  p := p
  q := p - 1 / 2
  ρ := 1
  band := {true}
  D := fun e _ => exSliver.M 1 e + h ^ 2 * (if e then h ^ 2 * h ^ q else 0)
  M := fun e _ => exSliver.M 1 e
  d1 := fun _ _ => 0
  d2 := fun _ _ => 0
  d3 := fun e _ => if e then h ^ 2 * h ^ q else 0
  d4 := fun _ _ => 0
  d5 := fun _ _ => 0
  d6 := fun _ _ => 0
  d7 := fun _ _ => 0
  A := fun _ => h ^ p
  E := fun _ => 0
  U := fun _ => 0
  Ξ := fun _ => 0
  s := fun _ => 0
  J := fun _ => 0
  Jinf := fun _ => 0
  Ω := fun _ => 0
  Ωband := fun _ => 0
  Ωinf := fun _ => 0

/-- 格子は在る：`h = 1/(k+1)`、`N = (k+1)²`（h はいくらでも小さく取れる）。 -/
theorem ex_grid (k : ℕ) : (0:ℝ) < 1 / (k + 1) ∧ (1:ℝ) / (k + 1) ≤ 1
    ∧ (((k + 1) ^ 2 : ℕ) : ℝ) * (1 / (k + 1 : ℝ)) ^ 2 = 1 := by
  have hk : (0:ℝ) < k + 1 := by positivity
  refine ⟨by positivity, ?_, ?_⟩
  · rw [div_le_one hk]; linarith [(Nat.cast_nonneg k : (0:ℝ) ≤ k)]
  · push_cast; field_simp

section Example

variable {h : ℝ} {N : ℕ} {p : ℝ}

theorem ex_defect (hh : 0 < h) (q : ℝ) (e : Bool) (n : ℕ) :
    (exRun h N p q).defect e n = if e then h ^ 2 * h ^ q else 0 := by
  show (exSliver.M 1 e + h ^ 2 * (if e then h ^ 2 * h ^ q else 0) - exSliver.M 1 e) / (1 * h ^ 2)
    = _
  rw [add_sub_cancel_left, one_mul, mul_div_cancel_left₀]
  positivity

/-- 例の和：`Q_true = h^q`、`Q_false = 0`。 -/
theorem ex_Q (hh : 0 < h) (hN : (N:ℝ) * h ^ 2 = 1) (q : ℝ) :
    (exRun h N p q).Q = fun e => if e then h ^ q else 0 := by
  funext e
  show ∑ n ∈ range N, (exRun h N p q).defect e n = if e then h ^ q else 0
  simp only [ex_defect hh]
  rw [sum_const, card_range, nsmul_eq_mul]
  cases e
  · show (N:ℝ) * 0 = 0
    ring
  · show (N:ℝ) * (h ^ 2 * h ^ q) = h ^ q
    rw [← mul_assoc, hN, one_mul]

theorem ex_base (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2)
    (q : ℝ) : Base exConsts (exRun h N p q) := by
  have hpw : 0 < h ^ p := rpow_pos_of_pos hh p
  refine ⟨hh, hh1, hp, ?_, ?_, fun _ => le_rfl, fun _ => le_rfl, ?_, ?_, ?_, ?_⟩
  · show (1:ℝ) * h ^ 2 ≤ h ^ 2 ∧ h ^ 2 ≤ (1:ℝ) * h ^ 2
    rw [one_mul]; exact ⟨le_rfl, le_rfl⟩
  · show (N:ℝ) * h ^ 2 ≤ 1
    exact hN.le
  · intro e n _
    rw [ex_defect hh]
    show _ = (0:ℝ) + 0 + (if e then h ^ 2 * h ^ q else 0) + 0 + 0 + 0 + 0
    ring
  · show ∑ _n ∈ range N, h ^ 2 * (h ^ p) ^ 2 ≤ (1:ℝ) ^ 2 * h ^ (2 * p)
    have sq : (h ^ p) ^ 2 = h ^ (2 * p) := by
      rw [← rpow_natCast (h ^ p) 2, ← rpow_mul hh.le]; congr 1; push_cast; ring
    rw [sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN, sq]
    norm_num
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity

/-- (N1) は等号で、散逸の和は 0 でない：`Σ_n τA_n² = h^{2p} > 0`。 -/
theorem ex_N1_eq (hh : 0 < h) (hN : (N:ℝ) * h ^ 2 = 1) (q : ℝ) :
    ∑ n ∈ range (exRun h N p q).N, (exRun h N p q).τ * (exRun h N p q).A n ^ 2 = h ^ (2 * p)
    ∧ 0 < h ^ (2 * p) := by
  refine ⟨?_, rpow_pos_of_pos hh _⟩
  show ∑ _n ∈ range N, h ^ 2 * (h ^ p) ^ 2 = h ^ (2 * p)
  have sq : (h ^ p) ^ 2 = h ^ (2 * p) := by
    rw [← rpow_natCast (h ^ p) 2, ← rpow_mul hh.le]; congr 1; push_cast; ring
  rw [sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN, sq, one_mul]

theorem ex_X_nonneg (hh : 0 < h) (q : ℝ) (n : ℕ) : 0 ≤ (exRun h N p q).X n := by
  show (0:ℝ) ≤ 0 + 0 + 0 + h ^ (-3:ℝ) * 0 * 0 + h ^ (4:ℝ)
  positivity

theorem nrmAll_zero (h : ℝ) : nrmAll h (fun _ : Bool => (0:ℝ)) = 0 := by simp [nrmAll]

theorem nrmAll_one (h : ℝ) {x : ℝ} (hx : 0 ≤ x) :
    nrmAll h (fun e : Bool => if e then x else 0) = h * x := by
  simp [nrmAll, Real.sqrt_sq hx]

theorem nrmBand_zero : nrmBand ({true} : Finset Bool) (fun _ => (0:ℝ)) = 0 := by simp [nrmBand]

theorem nrmBand_one {x : ℝ} (hx : 0 ≤ x) :
    nrmBand ({true} : Finset Bool) (fun e => if e then x else 0) = x := by
  simp [nrmBand, Real.sqrt_sq hx]

theorem ex_q {q : ℝ} : (exRun h N p q).p - 1 ≤ (exRun h N p q).q
    ∧ (exRun h N p q).q ≤ (exRun h N p q).p - 1 / 2 := by
  show p - 1 ≤ p - 1 / 2 ∧ p - 1 / 2 ≤ p - 1 / 2
  exact ⟨by linarith, le_rfl⟩

theorem ex_N3 (hh : 0 < h) (q : ℝ) :
    ∑ n ∈ range (exRun h N p q).N, (exRun h N p q).τ * (exRun h N p q).Ξ n
      ≤ exConsts.KΞ * (exRun h N p q).h ^ (exRun h N p q).q := by
  show ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
  rw [mul_zero, sum_const_zero]; positivity

/-- **全部の箱の仮定を全部満たす例**（`q = p − 3/2`）。 -/
theorem ex_all (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    AllBoxes exConsts (exRun h N p (p - 3 / 2)) := by
  have x0 : 0 ≤ h ^ 2 * h ^ (p - 3 / 2) := by positivity
  refine ⟨⟨ex_base hh hh1 hN hp _, ex_q, ex_N3 hh _, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ (7:ℝ)
    rw [nrmAll_zero]; positivity
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ (3:ℝ) * 0
    rw [nrmAll_zero, mul_zero]
  · intro n _
    show nrmAll h (fun e : Bool => if e then h ^ 2 * h ^ (p - 3 / 2) else 0)
      ≤ 1 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * (h ^ p + 0)
    rw [nrmAll_one h x0]
    have e : h * h ^ (p - 3 / 2) = h ^ (-(1 / 2) : ℝ) * h ^ p := by
      have e0 : h * h ^ (p - 3 / 2) = h ^ (1 + (p - 3 / 2)) := by rw [rpow_add hh, rpow_one]
      rw [e0, ← rpow_add hh]; congr 1; ring
    apply le_of_eq
    linear_combination h ^ 2 * e
  · intro n _
    show nrmAll h (fun _ => (0:ℝ))
      ≤ 1 * h ^ 2 * ((exRun h N p (p - 3 / 2)).X n + 0 + h ^ (1 / 2 : ℝ) * h ^ p)
    rw [nrmAll_zero]
    have := ex_X_nonneg (N := N) (p := p) hh (p - 3 / 2) n
    positivity
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * 0
    rw [nrmAll_zero, mul_zero]
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ (-(1 / 2) : ℝ) * 0
    rw [nrmAll_zero, mul_zero]
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ (-1:ℝ) * 0
    rw [nrmAll_zero, mul_zero]
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p + 1 / 2)
    rw [sum_const_zero]; positivity

/-- 例の読みは `F = h^{p−1/2}` ちょうど（0 でない。冪は落とせない）。 -/
theorem ex_all_F (hh : 0 < h) (hN : (N:ℝ) * h ^ 2 = 1) :
    (exRun h N p (p - 3 / 2)).F = h ^ (p - 1 / 2) := by
  show nrmAll h (exRun h N p (p - 3 / 2)).Q = _
  rw [ex_Q hh hN, nrmAll_one h (rpow_pos_of_pos hh _).le]
  have e0 : h * h ^ (p - 3 / 2) = h ^ (1 + (p - 3 / 2)) := by rw [rpow_add hh, rpow_one]
  rw [e0]; congr 1; ring

/-- **帯の箱の仮定を全部満たす例**（帯の箱は `true` の 1 つ、`q = p − 1/2`）。 -/
theorem ex_band (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    Band exConsts (exRun h N p (p - 1 / 2)) := by
  have x0 : 0 ≤ h ^ 2 * h ^ (p - 1 / 2) := by positivity
  refine ⟨⟨ex_base hh hh1 hN hp _, ex_q, ex_N3 hh _, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · intro n _
    show nrmBand {true} (fun _ => (0:ℝ)) ≤ 1 * h ^ (7:ℝ)
    rw [nrmBand_zero]; positivity
  · intro n _
    show nrmBand {true} (fun _ => (0:ℝ)) ≤ 1 * h ^ (5 / 2 : ℝ) * 0
    rw [nrmBand_zero, mul_zero]
  · intro n _
    show nrmBand {true} (fun e : Bool => if e then h ^ 2 * h ^ (p - 1 / 2) else 0)
      ≤ 1 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * (h ^ p + 0)
    rw [nrmBand_one x0]
    have e : h ^ (p - 1 / 2) = h ^ (-(1 / 2) : ℝ) * h ^ p := by
      rw [← rpow_add hh]; congr 1; ring
    apply le_of_eq
    linear_combination h ^ 2 * e
  · intro n _
    show nrmBand {true} (fun _ => (0:ℝ))
      ≤ 1 * h ^ 2 * ((exRun h N p (p - 1 / 2)).X n + 0 + h ^ (1 / 2 : ℝ) * h ^ p)
    rw [nrmBand_zero]
    have := ex_X_nonneg (N := N) (p := p) hh (p - 1 / 2) n
    positivity
  · intro n _
    show nrmBand {true} (fun _ => (0:ℝ)) ≤ 1 * 0
    rw [nrmBand_zero, mul_zero]
  · intro n _
    show nrmBand {true} (fun _ => (0:ℝ))
      ≤ 1 * (h ^ (-(3 / 2) : ℝ) / √((({true} : Finset Bool).card : ℕ) : ℝ)) * 0
    rw [nrmBand_zero, mul_zero]
  · intro n _
    show nrmBand {true} (fun _ => (0:ℝ))
      ≤ 1 * (h ^ (-2:ℝ) / √((({true} : Finset Bool).card : ℕ) : ℝ)) * 0
    rw [nrmBand_zero, mul_zero]
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * (√((({true} : Finset Bool).card : ℕ) : ℝ) * h ^ (p + 1))
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * (√((({true} : Finset Bool).card : ℕ) : ℝ) * h ^ (p + 3 / 2))
    rw [sum_const_zero]; positivity

/-- 帯の例の読みは `F^帯 = h^{p−1/2}` ちょうど。 -/
theorem ex_band_F (hh : 0 < h) (hN : (N:ℝ) * h ^ 2 = 1) :
    (exRun h N p (p - 1 / 2)).FBand = h ^ (p - 1 / 2) := by
  show nrmBand {true} (exRun h N p (p - 1 / 2)).Q = _
  rw [ex_Q hh hN, nrmBand_one (rpow_pos_of_pos hh _).le]

/-- **最大の箱の仮定を全部満たす例**（`q = p − 1`）。 -/
theorem ex_max (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    MaxBox exConsts (exRun h N p (p - 1)) := by
  have x0 : 0 ≤ h ^ 2 * h ^ (p - 1) := by positivity
  refine ⟨⟨ex_base hh hh1 hN hp _, ex_q, ex_N3 hh _, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (7:ℝ)
    rw [abs_zero]; positivity
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (2:ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |if e then h ^ 2 * h ^ (p - 1) else 0| ≤ 1 * h ^ 2 * h ^ (-1:ℝ) * (h ^ p + 0)
    have e1 : h ^ (p - 1) = h ^ (-1:ℝ) * h ^ p := by
      rw [← rpow_add hh]; congr 1; ring
    have r : 1 * h ^ 2 * h ^ (-1:ℝ) * (h ^ p + 0) = h ^ 2 * h ^ (p - 1) := by
      linear_combination -h ^ 2 * e1
    rw [r]
    cases e
    · show |(0:ℝ)| ≤ h ^ 2 * h ^ (p - 1)
      rw [abs_zero]; exact x0
    · show |h ^ 2 * h ^ (p - 1)| ≤ h ^ 2 * h ^ (p - 1)
      rw [abs_of_nonneg x0]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ 2 * ((exRun h N p (p - 1)).X n + h ^ (7 / 2 : ℝ)
      + h ^ (-(1 / 2) : ℝ) * 0 + h ^ p)
    rw [abs_zero]
    have := ex_X_nonneg (N := N) (p := p) hh (p - 1) n
    have := (rpow_pos_of_pos hh (7 / 2 : ℝ)).le
    positivity
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (-(1 / 2) : ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (-1:ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (-1:ℝ) * 0
    rw [abs_zero, mul_zero]
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity

/-- 最大の例の読みは `|Q_true| = h^{p−1}` ちょうど。 -/
theorem ex_max_Q (hh : 0 < h) (hN : (N:ℝ) * h ^ 2 = 1) :
    |(exRun h N p (p - 1)).Q true| = h ^ (p - 1) := by
  rw [ex_Q hh hN]
  show |h ^ (p - 1)| = h ^ (p - 1)
  exact abs_of_pos (rpow_pos_of_pos hh _)

end Example

/-- **空でない事（まとめ）**：どの `k` でも、`h = 1/(k+1)` の格子で、3 つの読みの仮定の構造体を全部満たす走りが在り、
入力（散逸の和）も読みも 0 でなく、読みは `h³`・`h³`・`h^{2.5}`（`p = 3.5`）ちょうど。 -/
theorem nonvacuous (k : ℕ) : ∃ (h : ℝ) (Ra Rb Rm : Run Bool), h = 1 / (k + 1) ∧ 0 < h ∧
    (AllBoxes exConsts Ra ∧ Ra.h = h ∧ Ra.p = 7 / 2 ∧ Ra.F = h ^ (3:ℝ)
      ∧ 0 < ∑ n ∈ range Ra.N, Ra.τ * Ra.A n ^ 2)
    ∧ (Band exConsts Rb ∧ Rb.h = h ∧ Rb.p = 7 / 2 ∧ Rb.FBand = h ^ (3:ℝ))
    ∧ (MaxBox exConsts Rm ∧ Rm.h = h ∧ Rm.p = 7 / 2 ∧ |Rm.Q true| = h ^ (5 / 2 : ℝ)) := by
  obtain ⟨hh, hh1, hN⟩ := ex_grid k
  have hp : (3:ℝ) ≤ 7 / 2 ∧ (7 / 2 : ℝ) ≤ 9 / 2 := by norm_num
  refine ⟨1 / (k + 1), exRun _ ((k + 1) ^ 2) (7 / 2) (7 / 2 - 3 / 2),
    exRun _ ((k + 1) ^ 2) (7 / 2) (7 / 2 - 1 / 2), exRun _ ((k + 1) ^ 2) (7 / 2) (7 / 2 - 1),
    rfl, hh, ⟨ex_all hh hh1 hN hp, rfl, rfl, ?_, ?_⟩, ⟨ex_band hh hh1 hN hp, rfl, rfl, ?_⟩,
    ⟨ex_max hh hh1 hN hp, rfl, rfl, ?_⟩⟩
  · rw [ex_all_F hh hN]; congr 1; norm_num
  · rw [(ex_N1_eq hh hN _).1]; exact (ex_N1_eq (p := 7 / 2) hh hN 0).2
  · rw [ex_band_F hh hN]; congr 1; norm_num
  · rw [ex_max_Q hh hN]; congr 1; norm_num

end CrestFormal.BudgetChain

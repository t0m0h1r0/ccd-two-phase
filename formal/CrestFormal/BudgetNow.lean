import Mathlib
import CrestFormal.BudgetChain

/-! 研究 #842（成果物 3 の段 1 の続き）：**2026-12-26 の紙の直し 2 に合わせた「推論の鎖」**。
紙：ノート 192 の写し（`design/842_local_balance_theorem.md`、head `8d70f0ea`）の 0・3・9 節と、
#842 の D1 8087528056・8087765330、C 8087545466・8087773166。`G_n`・`β_n^Θ` は 2026-12-28 の版の 192。

直しの要点（紙）：Θ の残りの隙間の標本の間に、曲線の誤差 `ξ_n` に比例する項が在る。
- (Z2) の最大の列 `Σ_n J_n^∞ ≤ K_J h^p` は**仮定のまま**で、今の入力から出るのは `C h^{p−1/2}` まで（`Z2MaxParts`）。
  その形では、最大の箱は `h^{p−3/2}`（主 `p = 4` で `h^{2.5}`、系 `p = 3.5` で `h²`）。
- (Z2) の全部の列 `Σ_n J_n ≤ K_J h^p` は、3′ の式に `ξ_n` の項を足した形から出る（`p ≤ 4`。系では余り 0）。
- 界面が動かない時の帯の箱：帯の列の (Z2)(Z3) は、全部の列と (G3) から半次下の `p − 1/2` でだけ出るので、
  `F^帯 ≤ C h^{p−1}`（主で 3 次、系で 2.5 次）。

**`BudgetChain.L_max`・`order_max`（`h^{q−1/2}`）は、紙の定理 L の (L-大) そのままで、(Z2) の最大の列を仮定した文**
（今の入力からは、その列は出ない）。ここの `L_max_now`・`order_max_now` が、その列を仮定しない形の文。
`BudgetChain.L_band`・`order_band` も、帯の列の (Z2)(Z3) を仮定した文で、界面が動かない時に
今の入力から出る形は `L_band_static`。
**丸めの項 `Σ_nΩ_n`（#1009）**：主な文は `Ω` の付く名（`L_max_direct_EU_Ω`・`L_band_direct_Ω`・`L_max_EU_Ω`・`L_max_now_EU_Ω`・`L_band_static_Ω`）で、和に
条件を置かず右辺に残す（192 の 2・3 節）。系は 2 種類：①`Σ_nΩ_n ≤ Kh^p`（残差の条件 `R ≤ Ch^p` の内）で読む `order_direct_R`：最大の箱 2 次・1.5 次、
動かない帯 2.5 次・2 次。②(Z3) を欄に持つ**丸めの和の仮定つき**の文（`Ω` の付かない名）：最大の箱 2.5 次・2 次、動かない帯 3 次・2.5 次
（紙の「丸めの項を除いた数」）。①と②は半次違う。**界面が動く帯（192 の系 3）の次数は Lean に無い（紙だけ）。**
**曲線の誤差 `Ξ_n`（192 の (R4)・(N3)。2026-12-26 の直し）**：最大の箱 `h^{p−3/2}`・動かない帯 `h^{p−1}` の次数は、
今の仮定（`q = p − 1`）のままで替わらない（丸めの項を除いて）。ただし `F ≤ Ch^q` を丸ごと読むと半次失うので、(R4) の分だけを自分の列で読む（192 の系 4）。

**Lean が確かめるのは鎖だけ**。1 歩の上界・分け方・停止の線・`ξ_n` の大きさは、どれも名前つきの仮定で、紙の札のまま
（滑りの項の上界は紙でも「見込み」、滑らかな分の残りは紙でも「仮定」）。今の CREST がこの仮定を満たす事は Lean の外。

- 1 節：入力の歩の和 `Σ_n τ(A_n + E_n)`（鎖の 4）。
- 1b 節：**分ごとに直に読む形**（`max_le_all`・`band_le_all`・`L_max_direct`・`L_band_direct`・`order_direct`。192 の系 4：
  最大の箱と、動かない界面の帯の箱の次数は、全部の箱の仮定と、(R4) の自分の列だけで出る）。
  2〜4 節は、同じ次数を、読みごとの列（(R) の最大・帯の列と (Z) の出どころ）から出す別の道。
- 1c 節：(R4) の最大の列に `h^{−1/2}(E_n + U_n)` が在る形（192 の今の字。`L_max_direct_EU`・`order_direct_EU`）。
- 2 節：最大の箱・今の入力の形（`MaxRows`・`L_max_now`・`order_max_now`、今の字の `MaxRowsEU`・`L_max_EU`・`L_max_now_EU`）。
- 3 節：(Z2) の出どころ（最大の列の分け、全部の列の 3′ の式＋`ξ_n` の項。どちらにも、残差が 0 でも在る `β_n^Θ` の分〔187 の (ω4)〕が在る）。
- 4 節：帯の箱・界面が動かない時（`BandRowsStatic`・`L_band_static`・`order_band_static`）。
- 5 節：空でない事（(R6) と (Z2) が等号、滑りの項が 0 でない例。丸めの項が 0 でない例 `nonvacuous_Ω`）。 -/

namespace CrestFormal.BudgetChain

open Finset Real

variable {ι : Type*}

/-! ## 1. 入力の歩の和（192 の 3 節の鎖の 4） -/

/-- **鎖の 4 の部品**：`Σ_n τ(A_n + E_n) ≤ (T^{1/2}K_A + TK_E) h^p`（Cauchy–Schwarz と (N1)(N2)）。 -/
theorem sum_tau_AE {c : Consts} (hc : c.Valid) {R : Run ι} (H : Base c R) :
    ∑ n ∈ range R.N, R.τ * (R.A n + R.E n) ≤ (√c.T * c.KA + c.T * c.KE) * R.h ^ R.p := by
  have hh := H.h_pos
  have T0 := hc.T
  have hN := H.horizon
  have τ0 : 0 < R.τ := lt_of_lt_of_le (mul_pos hc.c1 (by positivity)) H.G1.1
  have hp : 0 < R.h ^ R.p := rpow_pos_of_pos hh _
  have sq : (R.h ^ R.p) ^ 2 = R.h ^ (2 * R.p) := by
    rw [← rpow_natCast (R.h ^ R.p) 2, ← rpow_mul hh.le]; congr 1; push_cast; ring
  have nn : 0 ≤ √c.T * c.KA * R.h ^ R.p :=
    mul_nonneg (mul_nonneg (Real.sqrt_nonneg _) hc.KA) hp.le
  have csA : ∑ n ∈ range R.N, R.τ * R.A n ≤ √c.T * c.KA * R.h ^ R.p := by
    have t := time_cs τ0.le R.N hN R.A H.N1
    have e : c.T * (c.KA ^ 2 * R.h ^ (2 * R.p)) = (√c.T * c.KA * R.h ^ R.p) ^ 2 := by
      rw [mul_pow, mul_pow, Real.sq_sqrt T0, sq]; ring
    rwa [e, Real.sqrt_sq nn] at t
  have sE : ∑ n ∈ range R.N, R.τ * R.E n ≤ c.T * c.KE * R.h ^ R.p := by
    have k : 0 ≤ c.KE * R.h ^ R.p := mul_nonneg hc.KE hp.le
    calc ∑ n ∈ range R.N, R.τ * R.E n ≤ ∑ _n ∈ range R.N, R.τ * (c.KE * R.h ^ R.p) :=
          sum_le_sum fun n hn =>
            mul_le_mul_of_nonneg_left (H.N2E n (mem_range.mp hn)) τ0.le
      _ = (R.N * R.τ) * (c.KE * R.h ^ R.p) := by rw [sum_const, card_range, nsmul_eq_mul]; ring
      _ ≤ c.T * (c.KE * R.h ^ R.p) := mul_le_mul_of_nonneg_right hN k
      _ = _ := by ring
  calc ∑ n ∈ range R.N, R.τ * (R.A n + R.E n)
      = ∑ n ∈ range R.N, R.τ * R.A n + ∑ n ∈ range R.N, R.τ * R.E n := by
        rw [← sum_add_distrib]; exact sum_congr rfl fun n _ => by ring
    _ ≤ _ := by linarith

/-! ## 1b. 全部の箱の読みから直に出る 2 つ（B #842 8088600351 の導き。192 の 1 節の定めだけ）

`F = h(Σ_{𝓔}Q_e²)^{1/2}`・`F^帯 = (Σ_{𝓑}Q_e² ÷ N_帯)^{1/2}`・`F^大 = max|Q_e|` の定めだけから、
`F^大 ≤ h^{−1}F` と `F^帯 ≤ F/(h·N_帯^{1/2})`。だから、最大の箱（主 2.5 次・系 2 次）と、界面が動かない時の帯の箱
（主 3 次・系 2.5 次。どちらも丸めの項を除いた数）は、**全部の箱の定理の仮定に、(R4) の自分の列（最大・帯）を足すだけ**で出る（(Z2)(Z3) の最大の列・帯の列は
要らない。(R4) の帯の列は、曲線の誤差の分で (G4) を使う）。仮定 (β₂) の下（`q = p − 1/2`）では、`F` を丸ごと読んで同じ次数
（`max_of_all`・`band_of_all_G3`）。 -/

/-- 箱のベクトルの、最大と全部の比べ：`|v_e| ≤ h^{−1}‖v‖_全`。 -/
theorem abs_le_nrmAll [Fintype ι] {h : ℝ} (hh : 0 < h) (v : ι → ℝ) (e : ι) :
    |v e| ≤ h ^ (-1:ℝ) * nrmAll h v := by
  have s : |v e| ≤ √(∑ e, v e ^ 2) :=
    Real.abs_le_sqrt (single_le_sum (f := fun e => v e ^ 2) (fun i _ => sq_nonneg _) (mem_univ e))
  have e1 : h ^ (-1:ℝ) * nrmAll h v = √(∑ e, v e ^ 2) := by
    unfold nrmAll
    rw [← mul_assoc, rpow_neg_one, inv_mul_cancel₀ hh.ne', one_mul]
  rw [e1]; exact s

/-- **定めだけ**：どの箱でも `|Q_e| ≤ h^{−1}·F`（`h·|Q_e| ≤ h(Σ_{𝓔}Q_e²)^{1/2}`）。 -/
theorem max_le_all [Fintype ι] (R : Run ι) (hh : 0 < R.h) (e : ι) :
    |R.Q e| ≤ R.h ^ (-1:ℝ) * R.F := by
  have s : |R.Q e| ≤ √(∑ e, R.Q e ^ 2) :=
    Real.abs_le_sqrt
      (single_le_sum (f := fun e => R.Q e ^ 2) (fun i _ => sq_nonneg _) (mem_univ e))
  have e1 : R.h ^ (-1:ℝ) * R.F = √(∑ e, R.Q e ^ 2) := by
    show R.h ^ (-1:ℝ) * (R.h * √(∑ e, R.Q e ^ 2)) = _
    rw [← mul_assoc, rpow_neg_one, inv_mul_cancel₀ hh.ne', one_mul]
  rw [e1]; exact s

/-- **定めだけ**：`F^帯 ≤ F/(h·N_帯^{1/2})`（192 の 3 節の系 3 の証明の 1 行め）。 -/
theorem band_le_all [Fintype ι] (R : Run ι) (hh : 0 < R.h) :
    R.FBand ≤ R.F / (R.h * √(R.band.card : ℝ)) := by
  have s : ∑ e ∈ R.band, R.Q e ^ 2 ≤ ∑ e, R.Q e ^ 2 :=
    sum_le_sum_of_subset_of_nonneg (subset_univ _) fun i _ _ => sq_nonneg _
  show √((∑ e ∈ R.band, R.Q e ^ 2) / (R.band.card : ℝ))
    ≤ R.h * √(∑ e, R.Q e ^ 2) / (R.h * √(R.band.card : ℝ))
  rw [Real.sqrt_div (sum_nonneg fun e _ => sq_nonneg _), mul_div_mul_left _ _ hh.ne']
  exact div_le_div_of_nonneg_right (Real.sqrt_le_sqrt s) (Real.sqrt_nonneg _)

/-- (G3) の平方根：`N ≥ c_𝓑h^{−1}` なら `c_𝓑^{1/2}h^{−1/2} ≤ N^{1/2}`。 -/
theorem sqrt_G3 {h cB n : ℝ} (hh : 0 < h) (hcB : 0 < cB) (G3 : cB * h ^ (-1:ℝ) ≤ n) :
    √cB * h ^ (-(1 / 2) : ℝ) ≤ √n := by
  have e : cB * h ^ (-1:ℝ) = (√cB * h ^ (-(1 / 2) : ℝ)) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt hcB.le, ← rpow_natCast (h ^ (-(1 / 2) : ℝ)) 2, ← rpow_mul hh.le]
    congr 2; push_cast; ring
  have t := Real.sqrt_le_sqrt G3
  rwa [e, Real.sqrt_sq (mul_nonneg (Real.sqrt_nonneg _) (rpow_pos_of_pos hh _).le)] at t

/-- **(G3) の下で**：`F^帯 ≤ F/(c_𝓑^{1/2}h^{1/2})`（`N_帯 ≥ c_𝓑h^{−1}`）。 -/
theorem band_le_all_G3 [Fintype ι] (R : Run ι) (hh : 0 < R.h) {cB : ℝ} (hcB : 0 < cB)
    (G3 : cB * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ)) :
    R.FBand ≤ R.F / (√cB * R.h ^ (1 / 2 : ℝ)) := by
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have g3 := sqrt_G3 hh hcB G3
  have e : R.h * (√cB * R.h ^ (-(1 / 2) : ℝ)) = √cB * R.h ^ (1 / 2 : ℝ) := by
    have e0 : R.h * R.h ^ (-(1 / 2) : ℝ) = R.h ^ (1 / 2 : ℝ) := by
      calc R.h * R.h ^ (-(1 / 2) : ℝ) = R.h ^ (1:ℝ) * R.h ^ (-(1 / 2) : ℝ) := by rw [rpow_one]
        _ = _ := by rw [← rpow_add hh]; norm_num
    rw [← e0]; ring
  have pos : 0 < √cB * R.h ^ (1 / 2 : ℝ) := mul_pos sB (rpow_pos_of_pos hh _)
  have le : √cB * R.h ^ (1 / 2 : ℝ) ≤ R.h * √(R.band.card : ℝ) := by
    rw [← e]; exact mul_le_mul_of_nonneg_left g3 hh.le
  have F0 : 0 ≤ R.F := mul_nonneg hh.le (Real.sqrt_nonneg _)
  exact (band_le_all R hh).trans (div_le_div_of_nonneg_left F0 pos le)

/-- 全部の箱の上界 `F ≤ C h^q` から、最大の箱 `|Q_e| ≤ C h^{q−1}`。 -/
theorem max_of_all [Fintype ι] (R : Run ι) (hh : 0 < R.h) {C q : ℝ} (hF : R.F ≤ C * R.h ^ q)
    (e : ι) : |R.Q e| ≤ C * R.h ^ (q - 1) := by
  calc |R.Q e| ≤ R.h ^ (-1:ℝ) * R.F := max_le_all R hh e
    _ ≤ R.h ^ (-1:ℝ) * (C * R.h ^ q) :=
        mul_le_mul_of_nonneg_left hF (rpow_pos_of_pos hh _).le
    _ = C * (R.h ^ (-1:ℝ) * R.h ^ q) := by ring
    _ = _ := by rw [← rpow_add hh]; congr 2; ring

/-- 全部の箱の上界 `F ≤ C h^q` と (G3) から、帯の箱 `F^帯 ≤ (C/c_𝓑^{1/2}) h^{q−1/2}`。 -/
theorem band_of_all_G3 [Fintype ι] (R : Run ι) (hh : 0 < R.h) {cB : ℝ} (hcB : 0 < cB)
    (G3 : cB * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ)) {C q : ℝ} (hF : R.F ≤ C * R.h ^ q) :
    R.FBand ≤ C / √cB * R.h ^ (q - 1 / 2) := by
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have sB' := sB.ne'
  have hq : 0 < R.h ^ (1 / 2 : ℝ) := rpow_pos_of_pos hh _
  have hq' := hq.ne'
  have e : R.h ^ q = R.h ^ (q - 1 / 2) * R.h ^ (1 / 2 : ℝ) := by
    rw [← rpow_add hh]; congr 1; ring
  calc R.FBand ≤ R.F / (√cB * R.h ^ (1 / 2 : ℝ)) := band_le_all_G3 R hh hcB G3
    _ ≤ C * R.h ^ q / (√cB * R.h ^ (1 / 2 : ℝ)) :=
        div_le_div_of_nonneg_right hF (mul_pos sB hq).le
    _ = _ := by rw [e]; field_simp

/-- (R7) のほかの分の、最大の箱の読み：`AllBoxesΩ`（(Z3) なし）と (R4) の最大の列 ⇒ `|Q_e| ≤ 2C₀·h^{p−3/2} + |(R7) の分の和|`。 -/
theorem max_direct_aux [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxesΩ c R)
    (R4 : ∀ n < R.N, ∀ e, |R.d4 e n|
      ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ) + R.h ^ (-(1 / 2) : ℝ) * R.Ξ n + R.A n))
    (e : ι) : |R.Q e| ≤ 2 * c.C0 * R.h ^ (R.p - 3 / 2) + |R.part7 e| := by
  have hh := H.h_pos
  have q1 := H.q_range.1
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  have a : |R.rest e| ≤ c.C0 * R.h ^ (R.p - 3 / 2) := by
    calc |R.rest e| ≤ R.h ^ (-1:ℝ) * nrmAll R.h R.rest := abs_le_nrmAll hh _ e
      _ ≤ R.h ^ (-1:ℝ) * (c.C0 * R.h ^ (R.p - 1 / 2)) :=
          mul_le_mul_of_nonneg_left (rest_all c hc R H) (rpow_pos_of_pos hh _).le
      _ = c.C0 * (R.h ^ (-1:ℝ) * R.h ^ (R.p - 1 / 2)) := by ring
      _ = _ := by rw [← rpow_add hh]; congr 2; ring
  have b : |R.part4 e| ≤ c.C0 * R.h ^ (R.p - 3 / 2) :=
    part4_core (fun v : ι → ℝ => |v e|) (fun u v => abs_add_le _ _)
      (fun N v => abs_sum_le_sum_abs _ _) (by simp) c hc R H.toBase H.N3
      (θ := R.p - 3 / 2) (x4 := R.h ^ (7 / 2 : ℝ)) (eΞ := -(1 / 2)) (eA := 0) (by linarith)
      (by linarith [H.p_range.2]) (mono (by linarith [H.p_range.2])) (by linarith) (by linarith)
      fun n hn => (R4 n hn e).trans (le_of_eq (by rw [rpow_zero]; ring))
  have q : R.Q e = R.rest e + R.part4 e + R.part7 e := congrFun (Q_split H.toBase) e
  rw [q]
  have := abs_add_le (R.rest e + R.part4 e) (R.part7 e)
  have := abs_add_le (R.rest e) (R.part4 e)
  linarith

/-- (R7) の分の和・全部の箱：`‖Σ_nδ^{n,7}‖_全 ≤ C₇h^{−1}Σ_nΩ_n`。 -/
theorem part7_all [Fintype ι] {c : Consts} {R : Run ι} (H : AllBoxesΩ c R) :
    nrmAll R.h R.part7 ≤ c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ω n :=
  part7_sum (nrmAll R.h) (nrmAll_sum H.h_pos.le) R H.R7

/-- (R7) の分の和・最大の箱を、全部の箱の列から：`|Σ_nδ_e^{n,7}| ≤ C₇h^{−2}Σ_nΩ_n`。 -/
theorem part7_max_of_all [Fintype ι] {c : Consts} {R : Run ι} (H : AllBoxesΩ c R) (e : ι) :
    |R.part7 e| ≤ c.C7 * R.h ^ (-2:ℝ) * ∑ n ∈ range R.N, R.Ω n := by
  have hh := H.h_pos
  have e2 : R.h ^ (-2:ℝ) = R.h ^ (-1:ℝ) * R.h ^ (-1:ℝ) := by rw [← rpow_add hh]; norm_num
  calc |R.part7 e| ≤ R.h ^ (-1:ℝ) * nrmAll R.h R.part7 := abs_le_nrmAll hh _ e
    _ ≤ R.h ^ (-1:ℝ) * (c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ω n) :=
        mul_le_mul_of_nonneg_left (part7_all H) (rpow_pos_of_pos hh _).le
    _ = _ := by rw [e2]; ring

/-- **最大の箱・分ごとに直に読む・丸めの和の仮定つきの系（(R4) の前の字）**：`AllBoxes`（全部の列の (Z3) つき）と (R4) の最大の列
`|δ_e^{n,4}| ≤ C₄τ(X_n + h^{7/2} + h^{−1/2}Ξ_n + A_n)` ⇒ どの箱でも `|Q_e| ≤ 2C·h^{p−3/2}`。(Z2)(Z3) の最大の列は要らない。
丸めの項を右辺に残した主な文は `L_max_direct_EU_Ω`。 -/
theorem L_max_direct [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxes c R)
    (R4 : ∀ n < R.N, ∀ e, |R.d4 e n|
      ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ) + R.h ^ (-(1 / 2) : ℝ) * R.Ξ n + R.A n))
    (e : ι) : |R.Q e| ≤ 2 * c.C * R.h ^ (R.p - 3 / 2) := by
  have t := max_direct_aux c hc R H.toAllBoxesΩ R4 e
  have p7 := part7_max_of_all H.toAllBoxesΩ e
  have o := omega_le (a := -2) (θ := R.p - 3 / 2) H.h_pos H.h_le_one hc.C7 hc.KΩ H.Z3 (by linarith)
  have k : 0 ≤ c.C7 * c.KΩ * R.h ^ (R.p - 3 / 2) :=
    mul_nonneg (mul_nonneg hc.C7 hc.KΩ) (rpow_pos_of_pos H.h_pos _).le
  rw [Consts.C_eq, mul_add, add_mul]
  linarith

/-- (G3) の下で、箱のベクトルの帯の測り方と全部の測り方の比べ：`‖v‖_帯 ≤ ‖v‖_全/(c_𝓑^{1/2}h^{1/2})`。 -/
theorem nrmBand_le_nrmAll [Fintype ι] {h : ℝ} (hh : 0 < h) (B : Finset ι) {cB : ℝ} (hcB : 0 < cB)
    (G3 : cB * h ^ (-1:ℝ) ≤ (B.card : ℝ)) (v : ι → ℝ) :
    nrmBand B v ≤ nrmAll h v / (√cB * h ^ (1 / 2 : ℝ)) := by
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have g3 := sqrt_G3 hh hcB G3
  have p1 := rpow_pos_of_pos hh (-(1 / 2) : ℝ)
  have p2 := rpow_pos_of_pos hh (1 / 2 : ℝ)
  have pos : 0 < √cB * h ^ (-(1 / 2) : ℝ) := mul_pos sB p1
  have s : √(∑ e ∈ B, v e ^ 2) ≤ √(∑ e, v e ^ 2) := Real.sqrt_le_sqrt
    (sum_le_sum_of_subset_of_nonneg (subset_univ _) fun i _ _ => sq_nonneg _)
  rw [nrmBand_eq]
  calc √(∑ e ∈ B, v e ^ 2) / √(B.card : ℝ)
      ≤ √(∑ e, v e ^ 2) / √(B.card : ℝ) := div_le_div_of_nonneg_right s (Real.sqrt_nonneg _)
    _ ≤ √(∑ e, v e ^ 2) / (√cB * h ^ (-(1 / 2) : ℝ)) :=
        div_le_div_of_nonneg_left (Real.sqrt_nonneg _) pos g3
    _ = _ := by
        have e : h * h ^ (-(1 / 2) : ℝ) = h ^ (1 / 2 : ℝ) := by
          calc h * h ^ (-(1 / 2) : ℝ) = h ^ (1:ℝ) * h ^ (-(1 / 2) : ℝ) := by rw [rpow_one]
            _ = _ := by rw [← rpow_add hh]; norm_num
        unfold nrmAll
        rw [← e]
        have := hh.ne'; have := sB.ne'; have := p1.ne'
        field_simp

/-- **帯の箱・界面が動かない時・分ごとに直に読む（192 の系 4）・主な文**：`AllBoxesΩ`・(G3)・(R4) の帯の列 ⇒
`F^帯 ≤ (C₀/c_𝓑^{1/2} + C₀)·h^{p−1} + (C₇/c_𝓑^{1/2})·h^{−3/2}Σ_nΩ_n`。丸めの項は条件なしで右辺に残す。
(Z2) の帯の列は要らない。(R4) の帯の列は、紙では (G4) を使う。 -/
theorem L_band_direct_Ω [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxesΩ c R)
    {cB : ℝ} (hcB : 0 < cB) (G3 : cB * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ))
    (R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n)
      ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)) :
    R.FBand ≤ (c.C0 / √cB + c.C0) * R.h ^ (R.p - 1)
      + c.C7 / √cB * R.h ^ (-(3 / 2) : ℝ) * ∑ n ∈ range R.N, R.Ω n := by
  have hh := H.h_pos
  have q1 := H.q_range.1
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have hq := rpow_pos_of_pos hh (1 / 2 : ℝ)
  have sB' := sB.ne'
  have hq' := hq.ne'
  have a : nrmBand R.band R.rest ≤ c.C0 / √cB * R.h ^ (R.p - 1) := by
    have e : R.h ^ (R.p - 1 / 2) = R.h ^ (R.p - 1) * R.h ^ (1 / 2 : ℝ) := by
      rw [← rpow_add hh]; congr 1; ring
    calc nrmBand R.band R.rest ≤ nrmAll R.h R.rest / (√cB * R.h ^ (1 / 2 : ℝ)) :=
          nrmBand_le_nrmAll hh R.band hcB G3 _
      _ ≤ c.C0 * R.h ^ (R.p - 1 / 2) / (√cB * R.h ^ (1 / 2 : ℝ)) :=
          div_le_div_of_nonneg_right (rest_all c hc R H) (mul_pos sB hq).le
      _ = _ := by rw [e]; field_simp
  have b : nrmBand R.band R.part4 ≤ c.C0 * R.h ^ (R.p - 1) :=
    part4_core (nrmBand R.band) (nrmBand_add R.band) (nrmBand_sum R.band) (by simp [nrmBand]) c hc R
      H.toBase H.N3 (θ := R.p - 1) (x4 := 0) (eΞ := 0) (eA := 1 / 2) (by linarith)
      (by linarith [H.p_range.2]) (rpow_pos_of_pos hh _).le (by linarith) (by linarith)
      fun n hn => (R4 n hn).trans (le_of_eq (by rw [rpow_zero]; ring))
  have d : nrmBand R.band R.part7
      ≤ c.C7 / √cB * R.h ^ (-(3 / 2) : ℝ) * ∑ n ∈ range R.N, R.Ω n := by
    have e : R.h ^ (-1:ℝ) = R.h ^ (-(3 / 2) : ℝ) * R.h ^ (1 / 2 : ℝ) := by
      rw [← rpow_add hh]; norm_num
    calc nrmBand R.band R.part7 ≤ nrmAll R.h R.part7 / (√cB * R.h ^ (1 / 2 : ℝ)) :=
          nrmBand_le_nrmAll hh R.band hcB G3 _
      _ ≤ c.C7 * R.h ^ (-1:ℝ) * (∑ n ∈ range R.N, R.Ω n) / (√cB * R.h ^ (1 / 2 : ℝ)) :=
          div_le_div_of_nonneg_right (part7_all H) (mul_pos sB hq).le
      _ = _ := by rw [e]; field_simp
  have q : R.FBand = nrmBand R.band (fun e => R.rest e + R.part4 e + R.part7 e) := by
    rw [← Q_split H.toBase]; rfl
  have t1 := nrmBand_add R.band (fun e => R.rest e + R.part4 e) R.part7
  have t2 := nrmBand_add R.band R.rest R.part4
  rw [q, add_mul]
  linarith

/-- **帯の箱・界面が動かない時・分ごとに直に読む・丸めの和の仮定つきの系**：`AllBoxes`（全部の列の (Z3) つき）・(G3)・(R4) の帯の列 ⇒
`F^帯 ≤ (C/c_𝓑^{1/2} + C)·h^{p−1}`。(Z2)(Z3) の帯の列は要らない。 -/
theorem L_band_direct [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxes c R)
    {cB : ℝ} (hcB : 0 < cB) (G3 : cB * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ))
    (R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n)
      ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)) :
    R.FBand ≤ (c.C / √cB + c.C) * R.h ^ (R.p - 1) := by
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have t := L_band_direct_Ω c hc R H.toAllBoxesΩ hcB G3 R4
  have o := omega_le (a := -(3 / 2)) (θ := R.p - 1) H.h_pos H.h_le_one
    (div_nonneg hc.C7 sB.le) hc.KΩ H.Z3 (by linarith)
  have k : 0 ≤ c.C7 * c.KΩ * R.h ^ (R.p - 1) :=
    mul_nonneg (mul_nonneg hc.C7 hc.KΩ) (rpow_pos_of_pos H.h_pos _).le
  have e : (c.C / √cB + c.C) * R.h ^ (R.p - 1) = (c.C0 / √cB + c.C0) * R.h ^ (R.p - 1)
      + c.C7 / √cB * c.KΩ * R.h ^ (R.p - 1) + c.C7 * c.KΩ * R.h ^ (R.p - 1) := by
    rw [Consts.C_eq]; ring
  rw [e]
  linarith

/-- **系②・分ごとに直に読む次数（192 の系 4。今の仮定 `q ≥ p − 1`。丸めの和の仮定つき：欄 (Z3)。`R ≤ Ch^p` だけなら半次低い `order_direct_R`）**：主（`p = 4`）で、最大の箱 2.5 次・動かない界面の帯 3 次。
系（`p = 3.5`）で、最大の箱 2 次・動かない界面の帯 2.5 次。`C` は、相・箱の型・走りの全称の前。 -/
theorem order_direct (c : Consts) (hc : c.Valid) {cB : ℝ} (hcB : 0 < cB) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι), (∀ α, AllBoxes c (R α)) → ∀ α,
      ((∀ n < (R α).N, ∀ e, |(R α).d4 e n| ≤ c.C4 * (R α).τ * ((R α).X n + (R α).h ^ (7 / 2 : ℝ)
          + (R α).h ^ (-(1 / 2) : ℝ) * (R α).Ξ n + (R α).A n)) →
        ((R α).p = 4 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
        ∧ ((R α).p = 7 / 2 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ)))
      ∧ (cB * (R α).h ^ (-1:ℝ) ≤ ((R α).band.card : ℝ) →
        (∀ n < (R α).N, nrmBand (R α).band (fun e => (R α).d4 e n)
          ≤ c.C4 * (R α).τ * ((R α).X n + (R α).Ξ n + (R α).h ^ (1 / 2 : ℝ) * (R α).A n)) →
        ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (3:ℝ))
        ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (5 / 2 : ℝ))) := by
  refine ⟨max (2 * c.C) (c.C / √cB + c.C), fun P ι _ R H α => ⟨fun R4 => ⟨fun hp e => ?_,
    fun hp e => ?_⟩, fun G3 R4 => ⟨fun hp => ?_, fun hp => ?_⟩⟩⟩
  · have t := L_max_direct c hc (R α) (H α) R4 e
    rw [hp, show ((4:ℝ) - 3 / 2) = 5 / 2 by norm_num] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (rpow_pos_of_pos (H α).h_pos _).le)
  · have t := L_max_direct c hc (R α) (H α) R4 e
    rw [hp, show ((7:ℝ) / 2 - 3 / 2) = 2 by norm_num] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (rpow_pos_of_pos (H α).h_pos _).le)
  · have t := L_band_direct c hc (R α) (H α) hcB G3 R4
    rw [hp, show ((4:ℝ) - 1) = 3 by norm_num] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (rpow_pos_of_pos (H α).h_pos _).le)
  · have t := L_band_direct c hc (R α) (H α) hcB G3 R4
    rw [hp, show ((7:ℝ) / 2 - 1) = 5 / 2 by norm_num] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (rpow_pos_of_pos (H α).h_pos _).le)

/-! ## 1c. (R4) の最大の列に `h^{−1/2}(E_n + U_n)` が在る形（192 の 2 節の表の今の字）

(R4-b) の中の、速度の誤差に比例する分（像の曲線と予測の曲線の差・相手の局所の直し q）は、全部・帯では `X_n` の内だが、最大では
曲線の L² の `h^{−1/2}` 倍で読むので、内に入らない。`Ξ_n` を `Ξ_n + E_n + U_n` と読み替えると、上の 1b 節と `BudgetChain.L_max` の
文がそのまま使える：(N3) は `K_Ξ + T(K_E + K_U)` で成る（`q ≤ p`）。**冪は 1 つも替わらず、定数だけが替わる。**
`E_n + U_n` の無い前の文（`L_max`・`L_max_direct`・`order_direct`・`L_max_now`・`order_max_now` ほか）は、仮定が強い特別な場合として残す。 -/

/-- 曲線の誤差の列を `Ξ_n + (E_n + U_n)` と読み替えた走り（ほかの量は同じ）。 -/
@[reducible] def Run.withEU (R : Run ι) : Run ι :=
  { R with Ξ := fun n => R.Ξ n + (R.E n + R.U n) }

/-- 同、定数：`K_Ξ + T(K_E + K_U)`。 -/
@[reducible] noncomputable def Consts.withEU (c : Consts) : Consts :=
  { c with KΞ := c.KΞ + c.T * (c.KE + c.KU) }

theorem Consts.withEU_valid {c : Consts} (hc : c.Valid) : c.withEU.Valid :=
  { c1 := hc.c1, T := hc.T, C1 := hc.C1, C2 := hc.C2, C3 := hc.C3, C4 := hc.C4, C5 := hc.C5,
    C6 := hc.C6, C7 := hc.C7, KA := hc.KA, KE := hc.KE, KU := hc.KU, Ks := hc.Ks, KJ := hc.KJ,
    KΩ := hc.KΩ,
    KΞ := add_nonneg hc.KΞ (mul_nonneg hc.T (add_nonneg hc.KE hc.KU)) }

theorem Consts.C0_le_withEU {c : Consts} (hc : c.Valid) : c.C0 ≤ c.withEU.C0 := by
  have k : 0 ≤ c.C4 * (c.T * (c.KE + c.KU)) :=
    mul_nonneg hc.C4 (mul_nonneg hc.T (add_nonneg hc.KE hc.KU))
  have e : c.withEU.C0 = c.C0 + c.C4 * (c.T * (c.KE + c.KU)) := by
    show c.T / c.c1 * (c.C1 + c.C2 * c.KU) + c.C3 * (√c.T * c.KA + c.T * c.KE)
      + (c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2)
        + c.C4 * (c.KΞ + c.T * (c.KE + c.KU) + √c.T * c.KA)) + c.C5 * c.Ks + c.C6 * c.KJ = _
    unfold Consts.C0; ring
  rw [e]; linarith

/-- (R4) の最大の列の前の字（`E_n + U_n` の項なし）は、今の字の特別な場合。 -/
theorem R4max_toEU {c : Consts} (hc : c.Valid) {R : Run ι} (hh : 0 < R.h) (τ0 : 0 ≤ R.τ)
    (E0 : ∀ n, 0 ≤ R.E n) (U0 : ∀ n, 0 ≤ R.U n)
    (R4 : ∀ n < R.N, ∀ e, |R.d4 e n|
      ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ) + R.h ^ (-(1 / 2) : ℝ) * R.Ξ n + R.A n)) :
    ∀ n < R.N, ∀ e, |R.d4 e n| ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ)
      + R.h ^ (-(1 / 2) : ℝ) * (R.Ξ n + (R.E n + R.U n)) + R.A n) := fun n hn e =>
  (R4 n hn e).trans (mul_le_mul_of_nonneg_left (by
    have := mul_le_mul_of_nonneg_left
      (show R.Ξ n ≤ R.Ξ n + (R.E n + R.U n) by linarith [E0 n, U0 n])
      (rpow_pos_of_pos hh (-(1 / 2) : ℝ)).le
    linarith) (mul_nonneg hc.C4 τ0))

/-- 共通の仮定は、`Ξ_n` を読まないので、そのまま移る。 -/
theorem Base.withEU {c : Consts} {R : Run ι} (H : Base c R) : Base c.withEU R.withEU :=
  { h_pos := H.h_pos, h_le_one := H.h_le_one, p_range := H.p_range, G1 := H.G1,
    horizon := H.horizon, E_nonneg := H.E_nonneg, U_nonneg := H.U_nonneg, P1 := H.P1,
    N1 := H.N1, N2E := H.N2E, N2U := H.N2U }

/-- (N3) の読み替え：`Σ_nτ(Ξ_n + E_n + U_n) ≤ (K_Ξ + T(K_E + K_U))h^q`（`q ≤ p`）。 -/
theorem N3_withEU {c : Consts} (hc : c.Valid) {R : Run ι} (H : Base c R) (hq : R.q ≤ R.p)
    (N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q) :
    ∑ n ∈ range R.N, R.τ * (R.Ξ n + (R.E n + R.U n))
      ≤ (c.KΞ + c.T * (c.KE + c.KU)) * R.h ^ R.q := by
  have hh := H.h_pos
  have τ0 : 0 < R.τ := lt_of_lt_of_le (mul_pos hc.c1 (by positivity)) H.G1.1
  have K0 : 0 ≤ c.KE + c.KU := add_nonneg hc.KE hc.KU
  have hp : R.h ^ R.p ≤ R.h ^ R.q := rpow_le_rpow_of_exponent_ge hh H.h_le_one hq
  have s : ∑ n ∈ range R.N, R.τ * (R.E n + R.U n) ≤ c.T * (c.KE + c.KU) * R.h ^ R.q := by
    calc ∑ n ∈ range R.N, R.τ * (R.E n + R.U n)
        ≤ ∑ _n ∈ range R.N, R.τ * ((c.KE + c.KU) * R.h ^ R.p) :=
          sum_le_sum fun n hn => mul_le_mul_of_nonneg_left (by
            have a := H.N2E n (mem_range.mp hn)
            have b := H.N2U n (mem_range.mp hn).le
            rw [add_mul]; exact add_le_add a b) τ0.le
      _ = (R.N * R.τ) * ((c.KE + c.KU) * R.h ^ R.p) := by
          rw [sum_const, card_range, nsmul_eq_mul]; ring
      _ ≤ c.T * ((c.KE + c.KU) * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_right H.horizon (mul_nonneg K0 (rpow_pos_of_pos hh _).le)
      _ ≤ c.T * ((c.KE + c.KU) * R.h ^ R.q) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hp K0) hc.T
      _ = _ := by ring
  calc ∑ n ∈ range R.N, R.τ * (R.Ξ n + (R.E n + R.U n))
      = ∑ n ∈ range R.N, R.τ * R.Ξ n + ∑ n ∈ range R.N, R.τ * (R.E n + R.U n) := by
        rw [← sum_add_distrib]; exact sum_congr rfl fun n _ => by ring
    _ ≤ c.KΞ * R.h ^ R.q + c.T * (c.KE + c.KU) * R.h ^ R.q := add_le_add N3 s
    _ = _ := by ring

/-- 全部の箱の仮定の読み替え（(R4) の全部の列は、右辺が大きくなるだけ）。 -/
theorem AllBoxesΩ.withEU [Fintype ι] {c : Consts} (hc : c.Valid) {R : Run ι} (H : AllBoxesΩ c R) :
    AllBoxesΩ c.withEU R.withEU := by
  have τ0 : 0 ≤ R.τ := le_trans (mul_nonneg hc.c1.le (sq_nonneg _)) H.G1.1
  exact
    { toBase := H.toBase.withEU
      q_range := H.q_range
      N3 := N3_withEU hc H.toBase (by linarith [H.q_range.2]) H.N3
      R1 := H.R1, R2 := H.R2, R3 := H.R3
      R4 := fun n hn => (H.R4 n hn).trans (mul_le_mul_of_nonneg_left (by
        show R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n
          ≤ R.X n + (R.Ξ n + (R.E n + R.U n)) + R.h ^ (1 / 2 : ℝ) * R.A n
        linarith [H.E_nonneg n, H.U_nonneg n]) (mul_nonneg hc.C4 τ0))
      R5 := H.R5, R6 := H.R6, R7 := H.R7, Z1 := H.Z1, Z2 := H.Z2 }

/-- 同、(Z3) つき。 -/
theorem AllBoxes.withEU [Fintype ι] {c : Consts} (hc : c.Valid) {R : Run ι} (H : AllBoxes c R) :
    AllBoxes c.withEU R.withEU :=
  { toAllBoxesΩ := AllBoxesΩ.withEU hc H.toAllBoxesΩ, Z3 := H.Z3 }

/-- **最大の箱・分ごとに直に読む（192 の系 4。(R4) の最大の列は今の字）・主な文**：`AllBoxesΩ` と
`|δ_e^{n,4}| ≤ C₄τ(X_n + h^{7/2} + h^{−1/2}(Ξ_n + E_n + U_n) + A_n)`、(R7) の最大の列 `|δ_e^{n,7}| ≤ C₇h^{−1}Ω_n^∞` ⇒ どの箱でも
`|Q_e| ≤ 2C₀′·h^{p−3/2} + C₇h^{−1}Σ_nΩ_n^∞`（`C₀′` ＝ `K_Ξ` を `K_Ξ + T(K_E + K_U)` に替えた `C₀`）。(Z2) の最大の列は要らない。
(R7) の最大の列は、紙では、運んだ点が自由度の在るセルに落ちる事と `Ω_n^∞ ≤ Ch` を使う（192 の 8 節）。 -/
theorem L_max_direct_EU_Ω [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxesΩ c R)
    (R4 : ∀ n < R.N, ∀ e, |R.d4 e n| ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ)
      + R.h ^ (-(1 / 2) : ℝ) * (R.Ξ n + (R.E n + R.U n)) + R.A n))
    (R7 : ∀ n < R.N, ∀ e, |R.d7 e n| ≤ c.C7 * R.h ^ (-1:ℝ) * R.Ωinf n) (e : ι) :
    |R.Q e| ≤ 2 * c.withEU.C0 * R.h ^ (R.p - 3 / 2)
      + c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ωinf n := by
  have t : |R.Q e| ≤ 2 * c.withEU.C0 * R.h ^ (R.p - 3 / 2) + |R.part7 e| :=
    max_direct_aux c.withEU (Consts.withEU_valid hc) R.withEU (H.withEU hc) R4 e
  have p7 : |R.part7 e| ≤ c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ωinf n :=
    part7_sum (fun v : ι → ℝ => |v e|) (fun N v => abs_sum_le_sum_abs _ _) R fun n hn => R7 n hn e
  linarith

/-- **同・丸めの項を全部の箱の列で読む形**（(R7) の最大の列を使わない。192 の系 4 の証明の `h^{−2}Σ_nΩ_n`）：
`|Q_e| ≤ 2C₀′·h^{p−3/2} + C₇h^{−2}Σ_nΩ_n`。 -/
theorem L_max_direct_EU_all [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxesΩ c R)
    (R4 : ∀ n < R.N, ∀ e, |R.d4 e n| ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ)
      + R.h ^ (-(1 / 2) : ℝ) * (R.Ξ n + (R.E n + R.U n)) + R.A n))
    (e : ι) : |R.Q e| ≤ 2 * c.withEU.C0 * R.h ^ (R.p - 3 / 2)
      + c.C7 * R.h ^ (-2:ℝ) * ∑ n ∈ range R.N, R.Ω n := by
  have t : |R.Q e| ≤ 2 * c.withEU.C0 * R.h ^ (R.p - 3 / 2) + |R.part7 e| :=
    max_direct_aux c.withEU (Consts.withEU_valid hc) R.withEU (H.withEU hc) R4 e
  have p7 := part7_max_of_all H e
  linarith

/-- **系①・分ごとに直に読む次数（`R ≤ Ch^p` だけで読んだ数。192 の系 4 の終わりの文）**：(Z3) でなく `Σ_nΩ_n ≤ K·h^p` の下で、
最大の箱 `h^{p−2}`（主 `p = 4` で 2 次、系 `p = 3.5` で 1.5 次。丸めの項は `h^{−2}Σ_nΩ_n` で読む）、
動かない界面の帯の箱 `h^{p−3/2}`（主 2.5 次、系 2 次）。どちらも、丸めの項が次数を決める。`K` は走りの全称の前の数。 -/
theorem order_direct_R (c : Consts) (hc : c.Valid) {cB : ℝ} (hcB : 0 < cB) {K : ℝ} (hK : 0 ≤ K) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι),
      (∀ α, AllBoxesΩ c (R α) ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ K * (R α).h ^ (R α).p) → ∀ α,
      ((∀ n < (R α).N, ∀ e, |(R α).d4 e n| ≤ c.C4 * (R α).τ * ((R α).X n + (R α).h ^ (7 / 2 : ℝ)
          + (R α).h ^ (-(1 / 2) : ℝ) * ((R α).Ξ n + ((R α).E n + (R α).U n)) + (R α).A n)) →
        ((R α).p = 4 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ))
        ∧ ((R α).p = 7 / 2 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (3 / 2 : ℝ)))
      ∧ (cB * (R α).h ^ (-1:ℝ) ≤ ((R α).band.card : ℝ) →
        (∀ n < (R α).N, nrmBand (R α).band (fun e => (R α).d4 e n)
          ≤ c.C4 * (R α).τ * ((R α).X n + (R α).Ξ n + (R α).h ^ (1 / 2 : ℝ) * (R α).A n)) →
        ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (5 / 2 : ℝ))
        ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (2:ℝ))) := by
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have C00 := hc.C0_nonneg
  have C0' := (Consts.withEU_valid hc).C0_nonneg
  refine ⟨max (2 * c.withEU.C0 + c.C7 * K) (c.C0 / √cB + c.C0 + c.C7 / √cB * K),
    fun P ι _ R H α => ?_⟩
  obtain ⟨A, S⟩ := H α
  have hh := A.h_pos
  have mono : ∀ {x y : ℝ}, y ≤ x → (R α).h ^ x ≤ (R α).h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh A.h_le_one hxy
  refine ⟨fun R4 => ?_, fun G3 R4 => ?_⟩
  · have key : ∀ e, |(R α).Q e| ≤ (2 * c.withEU.C0 + c.C7 * K) * (R α).h ^ ((R α).p - 2) := fun e => by
      have t := L_max_direct_EU_all c hc (R α) A R4 e
      have o := omega_le (a := -2) (θ := (R α).p - 2) hh A.h_le_one hc.C7 hK S (by linarith)
      have m := mul_le_mul_of_nonneg_left
        (mono (show (R α).p - 2 ≤ (R α).p - 3 / 2 by linarith)) (mul_nonneg zero_le_two C0')
      rw [add_mul]; linarith
    refine ⟨fun hp e => ?_, fun hp e => ?_⟩
    · have t := key e
      rw [hp, show ((4:ℝ) - 2) = 2 by norm_num] at t
      exact t.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (rpow_pos_of_pos hh _).le)
    · have t := key e
      rw [hp, show ((7:ℝ) / 2 - 2) = 3 / 2 by norm_num] at t
      exact t.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (rpow_pos_of_pos hh _).le)
  · have key : (R α).FBand
        ≤ (c.C0 / √cB + c.C0 + c.C7 / √cB * K) * (R α).h ^ ((R α).p - 3 / 2) := by
      have t := L_band_direct_Ω c hc (R α) A hcB G3 R4
      have o := omega_le (a := -(3 / 2)) (θ := (R α).p - 3 / 2) hh A.h_le_one
        (div_nonneg hc.C7 sB.le) hK S (by linarith)
      have m := mul_le_mul_of_nonneg_left
        (mono (show (R α).p - 3 / 2 ≤ (R α).p - 1 by linarith))
        (add_nonneg (div_nonneg C00 sB.le) C00)
      rw [add_mul]; linarith
    refine ⟨fun hp => ?_, fun hp => ?_⟩
    · have t := key
      rw [hp, show ((4:ℝ) - 3 / 2) = 5 / 2 by norm_num] at t
      exact t.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (rpow_pos_of_pos hh _).le)
    · have t := key
      rw [hp, show ((7:ℝ) / 2 - 3 / 2) = 2 by norm_num] at t
      exact t.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (rpow_pos_of_pos hh _).le)

/-- **最大の箱・分ごとに直に読む・丸めの和の仮定つきの系（(R4) の最大の列の今の字）**：`AllBoxes` と
`|δ_e^{n,4}| ≤ C₄τ(X_n + h^{7/2} + h^{−1/2}(Ξ_n + E_n + U_n) + A_n)` ⇒ どの箱でも `|Q_e| ≤ 2C′·h^{p−3/2}`
（`C′` ＝ `K_Ξ` を `K_Ξ + T(K_E + K_U)` に替えた定理 L の定数）。 -/
theorem L_max_direct_EU [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxes c R)
    (R4 : ∀ n < R.N, ∀ e, |R.d4 e n| ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ)
      + R.h ^ (-(1 / 2) : ℝ) * (R.Ξ n + (R.E n + R.U n)) + R.A n))
    (e : ι) : |R.Q e| ≤ 2 * c.withEU.C * R.h ^ (R.p - 3 / 2) :=
  L_max_direct c.withEU (Consts.withEU_valid hc) R.withEU (H.withEU hc) R4 e

/-- **系②・同、次数（丸めの和の仮定つき）**：主（`p = 4`）で 2.5 次、系（`p = 3.5`）で 2 次。 -/
theorem order_direct_EU (c : Consts) (hc : c.Valid) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι), (∀ α, AllBoxes c (R α)) → ∀ α,
      (∀ n < (R α).N, ∀ e, |(R α).d4 e n| ≤ c.C4 * (R α).τ * ((R α).X n + (R α).h ^ (7 / 2 : ℝ)
        + (R α).h ^ (-(1 / 2) : ℝ) * ((R α).Ξ n + ((R α).E n + (R α).U n)) + (R α).A n)) →
      ((R α).p = 4 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
      ∧ ((R α).p = 7 / 2 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ)) := by
  refine ⟨2 * c.withEU.C, fun P ι _ R H α R4 => ⟨fun hp e => ?_, fun hp e => ?_⟩⟩
  · have t := L_max_direct_EU c hc (R α) (H α) R4 e
    rwa [hp, show ((4:ℝ) - 3 / 2) = 5 / 2 by norm_num] at t
  · have t := L_max_direct_EU c hc (R α) (H α) R4 e
    rwa [hp, show ((7:ℝ) / 2 - 3 / 2) = 2 by norm_num] at t

/-- **仮定つき（(Z2) の最大の列 `Σ_n J_n^∞ ≤ K_J h^p` を仮定した読み）**：`BudgetChain.L_max` の別名。
最大の箱 `h^{q−1/2}`（今の仮定 `q = p − 1` では、列を仮定しない形と同じ主 2.5 次・系 2 次。(β₂) の下で主 3 次・系 2.5 次）。
この列は、今の入力からは出ない（192 の 9 節）。 -/
theorem L_max_assuming_Z2max (c : Consts) (hc : c.Valid) (R : Run ι) (H : MaxBox c R) (e : ι) :
    |R.Q e| ≤ c.C * R.h ^ (R.q - 1 / 2) := L_max c hc R H e

/-- **仮定つき（帯の列の (Z2)(Z3) を仮定した読み）**：`BudgetChain.L_band` の別名。帯の箱 `h^q`。
界面が動かない時、この列は今の入力からは半次下でしか出ない（192 の 3・9 節）。動く時は系 3 で全部の箱から出る。 -/
theorem L_band_assuming_Zband (c : Consts) (hc : c.Valid) (R : Run ι) (H : Band c R) :
    R.FBand ≤ c.C * R.h ^ R.q := L_band c hc R H

/-! ## 2. 最大の箱：今の入力から出る形（192 の 0 節の表・9 節の (Z2) 最大の行） -/

/-- **最大の箱の読みの行**（192 の 2 節の表の「最大」の列から、(Z2) を除いた欄。欄の名と文は `MaxBoxΩ` のまま）。**(Z3) は入っていない**。
(Z2) は、定理の側で名前つきの仮定として渡す（前の形 `h^p` と今の形 `h^{p−1/2}` を取り違えないため）。 -/
structure MaxRowsΩ (c : Consts) (R : Run ι) : Prop where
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
  /-- **(R4)** `‖δ^{n,4}‖_大 ≤ C₄τ(X_n + h^{7/2} + h^{−1/2}Ξ_n + A_n)` -/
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

/-- **同・丸めの和の仮定つき**：最大の列の (Z3) を足した前の形。 -/
structure MaxRows (c : Consts) (R : Run ι) : Prop extends MaxRowsΩ c R where
  /-- **(Z3)** 最大の箱：`Σ_n Ω_n^∞ ≤ K_Ω h^p` -/
  Z3 : ∑ n ∈ range R.N, R.Ωinf n ≤ c.KΩ * R.h ^ R.p

/-- 前の構造体 `MaxBox` は、この行を全部含む。 -/
theorem MaxBox.rows {c : Consts} {R : Run ι} (H : MaxBox c R) : MaxRows c R :=
  ⟨⟨H.q_range, H.N3, H.R1, H.R2, H.R3, H.R4, H.R5, H.R6, H.R7, H.Z1⟩, H.Z3⟩

/-- **最大の箱・今の入力の形**：(Z2) の最大の列が半次下の `Σ_n J_n^∞ ≤ K_J h^{p−1/2}`
（192 の 9 節：今の入力から出るのはここまで）なら、どの箱でも `|Q_e| ≤ C₀·h^{p−3/2} + C₇h^{−1}Σ_nΩ_n^∞`。丸めの項は条件なしで右辺に残す。
`C₀ = c.C0` は定理 L と同じ式。(R6) の行 `C₆h^{−1}J_n^∞` が冪を決める（余り 0）。 -/
theorem L_max_now_Ω (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R) (M : MaxRowsΩ c R)
    (Z2now : ∑ n ∈ range R.N, R.Jinf n ≤ c.KJ * R.h ^ (R.p - 1 / 2)) (e : ι) :
    |R.Q e| ≤ c.C0 * R.h ^ (R.p - 3 / 2)
      + c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ωinf n := by
  have hh := H.h_pos
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  have key := core (fun v : ι → ℝ => |v e|) (fun u v => abs_add_le _ _)
    (fun N v => abs_sum_le_sum_abs _ _) c hc hh H.h_le_one
    H.G1.1 H.horizon H.p_range.1 R.d1 R.d2 R.d3 R.d4 R.d5 R.d6 R.d7 R.A R.E R.U R.Ξ R.s R.Jinf
    R.Ωinf H.E_nonneg H.U_nonneg (a2 := 2) (a3 := 1) (a5 := 1 / 2) (θ := R.p - 3 / 2)
    (eΞ := -(1 / 2)) (eA := 0)
    (k6 := R.h ^ (-1:ℝ)) (l6 := R.h ^ (R.p - 1 / 2)) (k7 := R.h ^ (-1:ℝ))
    (rpow_pos_of_pos hh _).le
    (by rw [← rpow_add hh]; apply le_of_eq; congr 1; ring)
    (by linarith) (by linarith) (by linarith) (by linarith [H.p_range.2]) (by linarith)
    (x4 := R.h ^ (7 / 2 : ℝ))
    (mono (by linarith [H.p_range.2])) (by linarith [M.q_range.1]) (by linarith)
    (fun n hn => M.R1 n hn e) (fun n hn => M.R2 n hn e) (fun n hn => M.R3 n hn e)
    (fun n hn => (M.R4 n hn e).trans (le_of_eq (by rw [rpow_zero]; unfold Run.X; ring)))
    (fun n hn => M.R5 n hn e) (fun n hn => M.R6 n hn e)
    (fun n hn => M.R7 n hn e) H.N1 H.N2E H.N2U M.N3 M.Z1 Z2now
  rw [Q_eq H]
  exact key

/-- **同・丸めの和の仮定つきの系**：最大の列の (Z3) を足すと、どの箱でも `|Q_e| ≤ C·h^{p−3/2}`。 -/
theorem L_max_now (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R) (M : MaxRows c R)
    (Z2now : ∑ n ∈ range R.N, R.Jinf n ≤ c.KJ * R.h ^ (R.p - 1 / 2)) (e : ι) :
    |R.Q e| ≤ c.C * R.h ^ (R.p - 3 / 2) := by
  have t := L_max_now_Ω c hc R H M.toMaxRowsΩ Z2now e
  have o := omega_le (a := -1) (θ := R.p - 3 / 2) H.h_pos H.h_le_one hc.C7 hc.KΩ M.Z3 (by linarith)
  rw [Consts.C_eq, add_mul]
  linarith

/-- **最大の箱の読みの行・(R4) の最大の列の今の字**：`MaxRowsΩ` の (R4) に `h^{−1/2}(E_n + U_n)` を足した物（ほかの欄は同じ）。
**(Z3) は入っていない**。192 の 2 節の表の「最大」の列そのもの。 -/
structure MaxRowsEUΩ (c : Consts) (R : Run ι) : Prop where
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
  /-- **(R4)** `‖δ^{n,4}‖_大 ≤ C₄τ(X_n + h^{7/2} + h^{−1/2}(Ξ_n + E_n + U_n) + A_n)` -/
  R4 : ∀ n < R.N, ∀ e, |R.d4 e n| ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ)
    + R.h ^ (-(1 / 2) : ℝ) * (R.Ξ n + (R.E n + R.U n)) + R.A n)
  /-- **(R5)** `‖δ^{n,5}‖_大 ≤ C₅h^{−1/2}s_n` -/
  R5 : ∀ n < R.N, ∀ e, |R.d5 e n| ≤ c.C5 * R.h ^ (-(1 / 2) : ℝ) * R.s n
  /-- **(R6)** `‖δ^{n,6}‖_大 ≤ C₆h^{−1}J_n^∞` -/
  R6 : ∀ n < R.N, ∀ e, |R.d6 e n| ≤ c.C6 * R.h ^ (-1:ℝ) * R.Jinf n
  /-- **(R7)** `‖δ^{n,7}‖_大 ≤ C₇h^{−1}Ω_n^∞` -/
  R7 : ∀ n < R.N, ∀ e, |R.d7 e n| ≤ c.C7 * R.h ^ (-1:ℝ) * R.Ωinf n
  /-- **(Z1)** `Σ_n s_n ≤ K_s h^{p−1/2}` -/
  Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2)

/-- **同・丸めの和の仮定つき**：最大の列の (Z3) を足した前の形。 -/
structure MaxRowsEU (c : Consts) (R : Run ι) : Prop extends MaxRowsEUΩ c R where
  /-- **(Z3)** 最大の箱：`Σ_n Ω_n^∞ ≤ K_Ω h^p` -/
  Z3 : ∑ n ∈ range R.N, R.Ωinf n ≤ c.KΩ * R.h ^ R.p

/-- 前の字の行（`E_n + U_n` の項なし）は、今の字の行の特別な場合。 -/
theorem MaxRowsΩ.toEU {c : Consts} (hc : c.Valid) {R : Run ι} (H : Base c R) (M : MaxRowsΩ c R) :
    MaxRowsEUΩ c R :=
  ⟨M.q_range, M.N3, M.R1, M.R2, M.R3,
    R4max_toEU hc H.h_pos (le_trans (mul_nonneg hc.c1.le (sq_nonneg _)) H.G1.1) H.E_nonneg
      H.U_nonneg M.R4, M.R5, M.R6, M.R7, M.Z1⟩

/-- 同、(Z3) つき。 -/
theorem MaxRows.toEU {c : Consts} (hc : c.Valid) {R : Run ι} (H : Base c R) (M : MaxRows c R) :
    MaxRowsEU c R := ⟨M.toMaxRowsΩ.toEU hc H, M.Z3⟩

/-- 今の字の行は、`Ξ_n` を読み替えた走りでは前の字の行。 -/
theorem MaxRowsEUΩ.rows {c : Consts} (hc : c.Valid) {R : Run ι} (H : Base c R)
    (M : MaxRowsEUΩ c R) : MaxRowsΩ c.withEU R.withEU :=
  { q_range := M.q_range, N3 := N3_withEU hc H (by linarith [M.q_range.2]) M.N3,
    R1 := M.R1, R2 := M.R2, R3 := M.R3, R4 := M.R4, R5 := M.R5, R6 := M.R6, R7 := M.R7,
    Z1 := M.Z1 }

/-- 同、(Z3) つき。 -/
theorem MaxRowsEU.rows {c : Consts} (hc : c.Valid) {R : Run ι} (H : Base c R)
    (M : MaxRowsEU c R) : MaxRows c.withEU R.withEU := ⟨M.toMaxRowsEUΩ.rows hc H, M.Z3⟩

/-- **定理 L（最大の箱）・主な文（192 の (L-大)。(R4) の最大の列は今の字）**：(Z2) の最大の列を仮定して、どの箱でも
`|Q_e| ≤ C₀′·h^{q−1/2} + C₇h^{−1}Σ_nΩ_n^∞`。丸めの項は条件なしで右辺に残す。`C₀′` の `C₄` の括弧には `T(K_E + K_U)` が足されている
（192 の 3 節の注）。2 相の粘性が同じ時の行。 -/
theorem L_max_EU_Ω (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R) (M : MaxRowsEUΩ c R)
    (Z2 : ∑ n ∈ range R.N, R.Jinf n ≤ c.KJ * R.h ^ R.p) (e : ι) :
    |R.Q e| ≤ c.withEU.C0 * R.h ^ (R.q - 1 / 2)
      + c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ωinf n := by
  have m := M.rows hc H
  exact L_max_Ω c.withEU (Consts.withEU_valid hc) R.withEU
    { toBase := H.withEU, q_range := m.q_range, N3 := m.N3, R1 := m.R1, R2 := m.R2, R3 := m.R3,
      R4 := m.R4, R5 := m.R5, R6 := m.R6, R7 := m.R7, Z1 := m.Z1, Z2 := Z2 } e

/-- **同・丸めの和の仮定つきの系**：最大の列の (Z3) を足すと、どの箱でも `|Q_e| ≤ C′·h^{q−1/2}`。(Z2) の最大の列も仮定。 -/
theorem L_max_EU (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R) (M : MaxRowsEU c R)
    (Z2 : ∑ n ∈ range R.N, R.Jinf n ≤ c.KJ * R.h ^ R.p) (e : ι) :
    |R.Q e| ≤ c.withEU.C * R.h ^ (R.q - 1 / 2) := by
  have t := L_max_EU_Ω c hc R H M.toMaxRowsEUΩ Z2 e
  have o := omega_le (a := -1) (θ := R.q - 1 / 2) H.h_pos H.h_le_one hc.C7 hc.KΩ M.Z3
    (by linarith [M.q_range.2])
  have e : c.withEU.C = c.withEU.C0 + c.C7 * c.KΩ := rfl
  rw [e, add_mul]
  linarith

/-- **最大の箱・今の入力の形・(R4) の最大の列の今の字**：(Z2) の最大の列が半次下（`h^{p−1/2}`）なら
`|Q_e| ≤ C₀′·h^{p−3/2} + C₇h^{−1}Σ_nΩ_n^∞`。丸めの項は条件なしで右辺に残す。 -/
theorem L_max_now_EU_Ω (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R) (M : MaxRowsEUΩ c R)
    (Z2now : ∑ n ∈ range R.N, R.Jinf n ≤ c.KJ * R.h ^ (R.p - 1 / 2)) (e : ι) :
    |R.Q e| ≤ c.withEU.C0 * R.h ^ (R.p - 3 / 2)
      + c.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ωinf n :=
  L_max_now_Ω c.withEU (Consts.withEU_valid hc) R.withEU H.withEU (M.rows hc H) Z2now e

/-- **同・丸めの和の仮定つきの系**：最大の列の (Z3) を足すと
`|Q_e| ≤ C′·h^{p−3/2}`（`p = 4` で 2.5 次、`p = 3.5` で 2 次）。 -/
theorem L_max_now_EU (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R) (M : MaxRowsEU c R)
    (Z2now : ∑ n ∈ range R.N, R.Jinf n ≤ c.KJ * R.h ^ (R.p - 1 / 2)) (e : ι) :
    |R.Q e| ≤ c.withEU.C * R.h ^ (R.p - 3 / 2) :=
  L_max_now c.withEU (Consts.withEU_valid hc) R.withEU H.withEU (M.rows hc H) Z2now e

/-- 前の仮定 `MaxBox`（(Z2) の最大の列が `h^p`）は今の形より強い：その下では今の形の結論も成る。 -/
theorem MaxBox.now {c : Consts} (hc : c.Valid) {R : Run ι} (H : MaxBox c R) (e : ι) :
    |R.Q e| ≤ c.C * R.h ^ (R.p - 3 / 2) :=
  L_max_now c hc R H.toBase H.rows
    (H.Z2.trans (mul_le_mul_of_nonneg_left
      (rpow_le_rpow_of_exponent_ge H.h_pos H.h_le_one (by linarith)) hc.KJ)) e

/-- **系②・最大の箱・今の入力の形の次数（丸めの和の仮定つき）：主（`p = 4`）で 2.5 次、系（`p = 3.5`）で 2 次**。
`C` は、相・箱の型・走りの全称の前。 -/
theorem order_max_now (c : Consts) (hc : c.Valid) :
    ∃ C : ℝ, ∀ (P ι : Type) (R : P → Run ι),
      (∀ α, Base c (R α) ∧ MaxRows c (R α)
        ∧ ∑ n ∈ range (R α).N, (R α).Jinf n ≤ c.KJ * (R α).h ^ ((R α).p - 1 / 2)) → ∀ α e,
      ((R α).p = 4 → |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
      ∧ ((R α).p = 7 / 2 → |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ)) := by
  refine ⟨c.C, fun P ι R H α e => ⟨fun hp => ?_, fun hp => ?_⟩⟩
  · have t := L_max_now c hc (R α) (H α).1 (H α).2.1 (H α).2.2 e
    have e : ((4:ℝ) - 3 / 2) = 5 / 2 := by norm_num
    rwa [hp, e] at t
  · have t := L_max_now c hc (R α) (H α).1 (H α).2.1 (H α).2.2 e
    have e : ((7:ℝ) / 2 - 3 / 2) = 2 := by norm_num
    rwa [hp, e] at t

/-! ## 3. (Z2) の出どころ（192 の 9 節の (Z2) の行。D1 #842 8087528056、C 8087545466） -/

/-- (Z2) の出どころの量（`Run` に無い物）。 -/
structure GapRun where
  /-- `Λ_M`：標本の補間の Lebesgue 定数（`(2/π)ln M + 0.52`。h に依る） -/
  Λ : ℝ
  /-- `ρ_n`：Θ の止めた残り（標本の上の隙間の最大） -/
  ρ : ℕ → ℝ
  /-- `‖ξ_{θ,n}‖_{H¹(Γ)}`：数値の曲線と、番号を定数だけ付け替えた相手との差のベクトル
  （段 1 の `Run.Ξ` ＝ `‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹} + G_n` の 2 つめの項だけ。1 歩ごとに抑わる量） -/
  Ξ : ℕ → ℝ
  /-- `C(‖ω_n^Γ‖_{L²(Γ)} + ‖ω_n^Θ‖)`：像の曲線の標本の反復の残りと、写しの中の残り（187 の補題 ω の (ω3)・補題 ω′） -/
  ω : ℕ → ℝ
  /-- `C·β_n^Θ`：標本の点の食い違いの分 `j_n^頂` と、写しが面積を保たない分 `c_n`（192 の 9 節の (Z2)。187 の (ω4)）。
  `β_n^Θ = τ(h^{1/2}‖∇e_m‖ + max_{k≤n}𝓔_k + h⁴ + τ² + S_σ) + s_n + |α_n| + κ_n`。残差が 0 の列でも在る。
  標本の間の、曲線の式の残差の分 `C(h/m_s)(s_n + |α_n|)` も、この内。`C` は 2 つの列（全部・最大）の定数の大きい方。和だけが抑わる
  （滑らかな分の、時間の 2 乗平均でしか読めない所も、和が `Ch^p` なのでこの列に入れて読める） -/
  β : ℕ → ℝ
  /-- `G_n = (1 + log M)(h⁴g_n + τ^{−1}β_n^Θ)`：曲線の誤差 `Ξ_n` の中の、**1 歩ごとには抑えられない分**（192 の 1 節）。和だけが抑わる -/
  Gn : ℕ → ℝ

/-- (Z2) の出どころの定数（h・τ・歩の数に依らない数）。 -/
structure GapConsts where
  /-- 最大の列・誤差の分（補題 Z）の定数 `C_e m_s^{−3/2}` -/
  Ce : ℝ
  /-- 最大の列・滑りの項の定数 `C_ξ m_s^{−1/2}`（187 の (2.8b)） -/
  Cξ : ℝ
  /-- 最大の列・滑らかな分の定数 `C_s` -/
  Cs : ℝ
  /-- 全部の列・止めた残りの `L²(Γ)` への読み替えの定数 -/
  Cρ : ℝ
  /-- 全部の列・D2 の 3′ の式の定数 -/
  C3p : ℝ
  /-- 全部の列・3′ の式に足す `ξ_n` の項の定数 `C·m_s^{−1}` -/
  cξ : ℝ
  /-- 停止の線（`τh⁴` に比例）の歩の和の定数 -/
  Kρ : ℝ
  /-- 曲線の傾きの誤差の定数（187 の `𝓔_n` の界面の分） -/
  KΞ : ℝ
  /-- `Λ_M h^{1/2}` の上界 -/
  LΛ : ℝ
  /-- 像の曲線の標本の反復の残りの和の定数 `Σ_nC(‖ω_n^Γ‖_{L²(Γ)} + ‖ω_n^Θ‖) ≤ K_ωh^p`（`≤ CR` と `R ≤ c_Rh^p`） -/
  Kω : ℝ
  /-- 標本の点の食い違いの分の和の定数 `Σ_nCβ_n^Θ ≤ K_βh^p`（192 の 9 節の (Z2) 全部の行） -/
  Kβ : ℝ
  /-- `G_n` の和の定数 `Σ_nτG_n ≤ K_Gh^{p−1}`（192 の 1 節の上界は `Ch^{p−1/2}` で、この内） -/
  KG : ℝ

/-- 定数の符号。 -/
structure GapConsts.Valid (g : GapConsts) : Prop where
  Ce : 0 ≤ g.Ce
  Cξ : 0 ≤ g.Cξ
  Cs : 0 ≤ g.Cs
  Cρ : 0 ≤ g.Cρ
  C3p : 0 ≤ g.C3p
  cξ : 0 ≤ g.cξ
  Kρ : 0 ≤ g.Kρ
  KΞ : 0 ≤ g.KΞ
  LΛ : 0 ≤ g.LΛ
  Kω : 0 ≤ g.Kω
  Kβ : 0 ≤ g.Kβ
  KG : 0 ≤ g.KG

/-- **(Z2) の最大の列の分け**（192 の 9 節の (Z2) 最大の行。初めの 4 つは D1 #842 8087528056 の式、`β` の分は 187 の (ω4)）。 -/
structure Z2MaxParts (g : GapConsts) (R : Run ι) (G : GapRun) : Prop where
  /-- 分け：`J_n^∞ ≤ Λ_Mρ_n`（止めた残り）`+ C_eτ(A_n + E_n)`（誤差の分。補題 Z）
  `+ C_ξτh^{−1/2}‖ξ_{θ,n}‖_{H¹}`（滑りの項。紙では見込み）`+ C_sτh⁴`（滑らかな分。残りは紙でも仮定）、
  それに像の曲線の標本の反復の残り `h^{−1/2}·C(‖ω_n^Γ‖ + ‖ω_n^Θ‖)` と、標本の点の食い違いの分 `CM^{1/2}β_n^Θ`（`M^{1/2} ≍ h^{−1/2}`） -/
  parts : ∀ n < R.N, R.Jinf n ≤ G.Λ * G.ρ n + g.Ce * R.τ * (R.A n + R.E n)
      + g.Cξ * R.τ * R.h ^ (-(1 / 2) : ℝ) * G.Ξ n + g.Cs * R.τ * R.h ^ (4:ℝ)
      + R.h ^ (-(1 / 2) : ℝ) * G.ω n + R.h ^ (-(1 / 2) : ℝ) * G.β n
  /-- 標本の反復の残りの和（`R ≤ c_Rh^p` の内） -/
  ω_sum : ∑ n ∈ range R.N, G.ω n ≤ g.Kω * R.h ^ R.p
  /-- 標本の点の食い違いの分の和（1 歩ごとの限りではない） -/
  β_sum : ∑ n ∈ range R.N, G.β n ≤ g.Kβ * R.h ^ R.p
  /-- 停止の線：標本の上の残りの歩の和は `K_ρh⁴`（線が `τh⁴` に比例）。
  `ρ` は**測った**隙間で、測りの反復の残りは線の外（受け先は `ω`） -/
  stop : ∑ n ∈ range R.N, G.ρ n ≤ g.Kρ * R.h ^ (4:ℝ)
  /-- `Λ_M ≥ 0` -/
  Λ_nonneg : 0 ≤ G.Λ
  /-- `Λ_M h^{1/2} ≤ L_Λ`（`Λ_M = (2/π)ln M + 0.52`、`M = 64N_c`：log は `h^{−1/2}` より遅い） -/
  log : G.Λ * R.h ^ (1 / 2 : ℝ) ≤ g.LΛ
  /-- 曲線の傾きの誤差：`‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p`（187 の 5 節の (2.5)） -/
  slope : ∀ n < R.N, G.Ξ n ≤ g.KΞ * R.h ^ R.p
  /-- `p ≤ 4`（止めた残りと滑らかな分は `h⁴` より上がらない） -/
  p_le : R.p ≤ 4

/-- 分けから出る (Z2) の最大の列の定数：`L_ΛK_ρ + C_e(T^{1/2}K_A + TK_E) + C_ξTK_Ξ + C_sT + K_ω + K_β`。 -/
noncomputable def GapConsts.KJmax (g : GapConsts) (c : Consts) : ℝ :=
  g.LΛ * g.Kρ + g.Ce * (√c.T * c.KA + c.T * c.KE) + g.Cξ * c.T * g.KΞ + g.Cs * c.T + g.Kω
    + g.Kβ

theorem GapConsts.KJmax_nonneg {g : GapConsts} (hg : g.Valid) {c : Consts} (hc : c.Valid) :
    0 ≤ g.KJmax c := by
  have := hg.Kβ; have := hg.Kω; have := hg.LΛ; have := hg.Kρ; have := hg.Ce; have := hg.Cξ; have := hg.KΞ; have := hg.Cs
  have := hc.T; have := hc.KA; have := hc.KE
  unfold GapConsts.KJmax
  positivity

/-- **(Z2) の最大の列・今の入力から出る形**：分けと (N1)(N2) から `Σ_n J_n^∞ ≤ K·h^{p−1/2}`。
冪を決めるのは滑りの項と `ω`・`β` の分（どれも余り 0）。`h^p` には上がらない（誤差の分だけなら `h^p`）。 -/
theorem Z2max_of_parts {c : Consts} (hc : c.Valid) {g : GapConsts} (hg : g.Valid) {R : Run ι}
    {G : GapRun} (H : Base c R) (P : Z2MaxParts g R G) :
    ∑ n ∈ range R.N, R.Jinf n ≤ g.KJmax c * R.h ^ (R.p - 1 / 2) := by
  have hh := H.h_pos
  have hN := H.horizon
  have T0 := hc.T
  have τ0 : 0 < R.τ := lt_of_lt_of_le (mul_pos hc.c1 (by positivity)) H.G1.1
  have hp : ∀ x : ℝ, 0 < R.h ^ x := fun x => rpow_pos_of_pos hh x
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  -- 分ごとの歩の和
  have split : ∑ n ∈ range R.N, R.Jinf n
      ≤ G.Λ * ∑ n ∈ range R.N, G.ρ n + g.Ce * ∑ n ∈ range R.N, R.τ * (R.A n + R.E n)
        + g.Cξ * R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, R.τ * G.Ξ n
        + (R.N * R.τ) * (g.Cs * R.h ^ (4:ℝ)) + R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, G.ω n
        + R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, G.β n := by
    refine (sum_le_sum fun n hn => P.parts n (mem_range.mp hn)).trans (le_of_eq ?_)
    have e1 : ∑ n ∈ range R.N, G.Λ * G.ρ n = G.Λ * ∑ n ∈ range R.N, G.ρ n := by rw [mul_sum]
    have e2 : ∑ n ∈ range R.N, g.Ce * R.τ * (R.A n + R.E n)
        = g.Ce * ∑ n ∈ range R.N, R.τ * (R.A n + R.E n) := by
      rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
    have e3 : ∑ n ∈ range R.N, g.Cξ * R.τ * R.h ^ (-(1 / 2) : ℝ) * G.Ξ n
        = g.Cξ * R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, R.τ * G.Ξ n := by
      rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
    have e4 : ∑ _n ∈ range R.N, g.Cs * R.τ * R.h ^ (4:ℝ)
        = (R.N * R.τ) * (g.Cs * R.h ^ (4:ℝ)) := by
      rw [sum_const, card_range, nsmul_eq_mul]; ring
    have e5 : ∑ n ∈ range R.N, R.h ^ (-(1 / 2) : ℝ) * G.ω n
        = R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, G.ω n := by rw [mul_sum]
    have e6 : ∑ n ∈ range R.N, R.h ^ (-(1 / 2) : ℝ) * G.β n
        = R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, G.β n := by rw [mul_sum]
    rw [sum_add_distrib, sum_add_distrib, sum_add_distrib, sum_add_distrib, sum_add_distrib,
      e1, e2, e3, e4, e5, e6]
  -- 止めた残り
  have b1 : G.Λ * ∑ n ∈ range R.N, G.ρ n ≤ g.LΛ * g.Kρ * R.h ^ (R.p - 1 / 2) := by
    have e4 : R.h ^ (4:ℝ) = R.h ^ (1 / 2 : ℝ) * R.h ^ (7 / 2 : ℝ) := by
      rw [← rpow_add hh]; norm_num
    have m := mono (show R.p - 1 / 2 ≤ (7 / 2 : ℝ) by linarith [P.p_le])
    have k7 := (hp (7 / 2)).le
    calc G.Λ * ∑ n ∈ range R.N, G.ρ n ≤ G.Λ * (g.Kρ * R.h ^ (4:ℝ)) :=
          mul_le_mul_of_nonneg_left P.stop P.Λ_nonneg
      _ = (G.Λ * R.h ^ (1 / 2 : ℝ)) * (g.Kρ * R.h ^ (7 / 2 : ℝ)) := by rw [e4]; ring
      _ ≤ g.LΛ * (g.Kρ * R.h ^ (7 / 2 : ℝ)) :=
          mul_le_mul_of_nonneg_right P.log (mul_nonneg hg.Kρ k7)
      _ ≤ g.LΛ * (g.Kρ * R.h ^ (R.p - 1 / 2)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left m hg.Kρ) hg.LΛ
      _ = _ := by ring
  -- 誤差の分
  have b2 : g.Ce * ∑ n ∈ range R.N, R.τ * (R.A n + R.E n)
      ≤ g.Ce * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p - 1 / 2) := by
    have k : 0 ≤ √c.T * c.KA + c.T * c.KE :=
      add_nonneg (mul_nonneg (Real.sqrt_nonneg _) hc.KA) (mul_nonneg T0 hc.KE)
    have m := mono (show R.p - 1 / 2 ≤ R.p by linarith)
    calc g.Ce * ∑ n ∈ range R.N, R.τ * (R.A n + R.E n)
        ≤ g.Ce * ((√c.T * c.KA + c.T * c.KE) * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left (sum_tau_AE hc H) hg.Ce
      _ ≤ g.Ce * ((√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p - 1 / 2)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left m k) hg.Ce
      _ = _ := by ring
  -- 滑りの項
  have sΞ : ∑ n ∈ range R.N, R.τ * G.Ξ n ≤ c.T * g.KΞ * R.h ^ R.p := by
    have k : 0 ≤ g.KΞ * R.h ^ R.p := mul_nonneg hg.KΞ (hp _).le
    calc ∑ n ∈ range R.N, R.τ * G.Ξ n ≤ ∑ _n ∈ range R.N, R.τ * (g.KΞ * R.h ^ R.p) :=
          sum_le_sum fun n hn =>
            mul_le_mul_of_nonneg_left (P.slope n (mem_range.mp hn)) τ0.le
      _ = (R.N * R.τ) * (g.KΞ * R.h ^ R.p) := by rw [sum_const, card_range, nsmul_eq_mul]; ring
      _ ≤ c.T * (g.KΞ * R.h ^ R.p) := mul_le_mul_of_nonneg_right hN k
      _ = _ := by ring
  have b3 : g.Cξ * R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, R.τ * G.Ξ n
      ≤ g.Cξ * c.T * g.KΞ * R.h ^ (R.p - 1 / 2) := by
    have e : R.h ^ (-(1 / 2) : ℝ) * R.h ^ R.p = R.h ^ (R.p - 1 / 2) := by
      rw [← rpow_add hh]; congr 1; ring
    calc g.Cξ * R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, R.τ * G.Ξ n
        ≤ g.Cξ * R.h ^ (-(1 / 2) : ℝ) * (c.T * g.KΞ * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left sΞ (mul_nonneg hg.Cξ (hp _).le)
      _ = g.Cξ * c.T * g.KΞ * (R.h ^ (-(1 / 2) : ℝ) * R.h ^ R.p) := by ring
      _ = _ := by rw [e]
  -- 滑らかな分
  have b4 : (R.N * R.τ) * (g.Cs * R.h ^ (4:ℝ)) ≤ g.Cs * c.T * R.h ^ (R.p - 1 / 2) := by
    have m := mono (show R.p - 1 / 2 ≤ (4:ℝ) by linarith [P.p_le])
    have k : 0 ≤ g.Cs * R.h ^ (4:ℝ) := mul_nonneg hg.Cs (hp _).le
    calc (R.N * R.τ) * (g.Cs * R.h ^ (4:ℝ)) ≤ c.T * (g.Cs * R.h ^ (4:ℝ)) :=
          mul_le_mul_of_nonneg_right hN k
      _ ≤ c.T * (g.Cs * R.h ^ (R.p - 1 / 2)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left m hg.Cs) T0
      _ = _ := by ring
  -- 標本の反復の残り
  have b5 : R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, G.ω n ≤ g.Kω * R.h ^ (R.p - 1 / 2) := by
    have e : R.h ^ (-(1 / 2) : ℝ) * R.h ^ R.p = R.h ^ (R.p - 1 / 2) := by
      rw [← rpow_add hh]; congr 1; ring
    calc _ ≤ R.h ^ (-(1 / 2) : ℝ) * (g.Kω * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left P.ω_sum (hp _).le
      _ = g.Kω * (R.h ^ (-(1 / 2) : ℝ) * R.h ^ R.p) := by ring
      _ = _ := by rw [e]
  -- 標本の点の食い違いの分
  have b6 : R.h ^ (-(1 / 2) : ℝ) * ∑ n ∈ range R.N, G.β n ≤ g.Kβ * R.h ^ (R.p - 1 / 2) := by
    have e : R.h ^ (-(1 / 2) : ℝ) * R.h ^ R.p = R.h ^ (R.p - 1 / 2) := by
      rw [← rpow_add hh]; congr 1; ring
    calc _ ≤ R.h ^ (-(1 / 2) : ℝ) * (g.Kβ * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left P.β_sum (hp _).le
      _ = g.Kβ * (R.h ^ (-(1 / 2) : ℝ) * R.h ^ R.p) := by ring
      _ = _ := by rw [e]
  have e : g.KJmax c * R.h ^ (R.p - 1 / 2) = g.LΛ * g.Kρ * R.h ^ (R.p - 1 / 2)
      + g.Ce * (√c.T * c.KA + c.T * c.KE) * R.h ^ (R.p - 1 / 2)
      + g.Cξ * c.T * g.KΞ * R.h ^ (R.p - 1 / 2) + g.Cs * c.T * R.h ^ (R.p - 1 / 2)
      + g.Kω * R.h ^ (R.p - 1 / 2) + g.Kβ * R.h ^ (R.p - 1 / 2) := by
    unfold GapConsts.KJmax; ring
  rw [e]
  linarith

/-- 定数の組の (Z2) の定数 `K_J` を取り替えた物。 -/
@[reducible] def Consts.withKJ (c : Consts) (K : ℝ) : Consts := { c with KJ := K }

/-- **最大の箱・(Z2) の分けから（丸めの和の仮定つき）**：`Base`（(N1)(N2) を含む）・最大の行（(Z3) つき）・(Z2) の最大の列の分け（`Z2MaxParts`）⇒
どの箱でも `|Q_e| ≤ C·h^{p−3/2}`（`p ≤ 4`）。`C` は、`K_J` に `GapConsts.KJmax` を入れた定理 L の式。 -/
theorem L_max_parts (c : Consts) (hc : c.Valid) (g : GapConsts) (hg : g.Valid) (R : Run ι)
    (G : GapRun) (H : Base c R) (M : MaxRows c R) (P : Z2MaxParts g R G) (e : ι) :
    |R.Q e| ≤ (c.withKJ (g.KJmax c)).C * R.h ^ (R.p - 3 / 2) := by
  have hv : (c.withKJ (g.KJmax c)).Valid :=
    { c1 := hc.c1, T := hc.T, C1 := hc.C1, C2 := hc.C2, C3 := hc.C3, C4 := hc.C4, C5 := hc.C5,
      C6 := hc.C6, C7 := hc.C7, KA := hc.KA, KE := hc.KE, KU := hc.KU, Ks := hc.Ks,
      KJ := GapConsts.KJmax_nonneg hg hc, KΩ := hc.KΩ, KΞ := hc.KΞ }
  have Hb : Base (c.withKJ (g.KJmax c)) R :=
    { h_pos := H.h_pos, h_le_one := H.h_le_one, p_range := H.p_range, G1 := H.G1,
      horizon := H.horizon, E_nonneg := H.E_nonneg, U_nonneg := H.U_nonneg, P1 := H.P1,
      N1 := H.N1, N2E := H.N2E, N2U := H.N2U }
  exact L_max_now _ hv R Hb ⟨⟨M.q_range, M.N3, M.R1, M.R2, M.R3, M.R4, M.R5, M.R6, M.R7, M.Z1⟩, M.Z3⟩
    (Z2max_of_parts hc hg H P) e

/-- **(Z2) の全部の列の出どころ**（192 の 9 節の (Z2) 全部の行）：止めた残り（標本の上）と、
標本の間の D2 の 3′ の式に **`ξ_n` の項を足した形**（直し 2）。 -/
structure Z2AllParts (g : GapConsts) (R : Run ι) (G : GapRun) : Prop where
  /-- `J_n ≤ C_ρρ_n`（止めた残り）`+ C_{3′}τh^{1/2}(h^{4.5} + A_n)`（3′ の式）
  `+ c_ξτ‖ξ_{θ,n}‖_{H¹}`（直し 2 で足した項。h の冪が付かない）`+ C(‖ω_n^Γ‖ + ‖ω_n^Θ‖)`（像の曲線の標本の反復の残りと写しの中の残り）
  `+ Cβ_n^Θ`（標本の点の食い違いの分 `j_n^頂` と、写しが面積を保たない分 `c_n`） -/
  parts : ∀ n < R.N, R.J n ≤ g.Cρ * G.ρ n
      + g.C3p * R.τ * R.h ^ (1 / 2 : ℝ) * (R.h ^ (9 / 2 : ℝ) + R.A n) + g.cξ * R.τ * G.Ξ n
      + G.ω n + G.β n
  /-- 標本の反復の残りの和（`R ≤ c_Rh^p` の内。余り 0） -/
  ω_sum : ∑ n ∈ range R.N, G.ω n ≤ g.Kω * R.h ^ R.p
  /-- 標本の点の食い違いの分の和（187 の結論と `R ≤ Ch^p` から：192 の 9 節。1 歩ごとの限りではない。余り 0） -/
  β_sum : ∑ n ∈ range R.N, G.β n ≤ g.Kβ * R.h ^ R.p
  /-- 停止の線：標本の上の残りの歩の和は `K_ρh⁴`。`ρ` は**測った**隙間で、測りの反復の残りは線の外（受け先は `ω`） -/
  stop : ∑ n ∈ range R.N, G.ρ n ≤ g.Kρ * R.h ^ (4:ℝ)
  /-- 曲線の傾きの誤差：`‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p` -/
  slope : ∀ n < R.N, G.Ξ n ≤ g.KΞ * R.h ^ R.p
  /-- `p ≤ 4`（止めた残りは `h⁴` より上がらない） -/
  p_le : R.p ≤ 4

/-- 3′ の式＋`ξ_n` の項から出る (Z2) の全部の列の定数。 -/
noncomputable def GapConsts.KJall (g : GapConsts) (c : Consts) : ℝ :=
  g.Cρ * g.Kρ + g.C3p * (c.T + (√c.T * c.KA + c.T * c.KE)) + g.cξ * c.T * g.KΞ + g.Kω
    + g.Kβ

/-- **(Z2) の全部の列**：`Σ_n J_n ≤ K·h^p`（`p ≤ 4`）。`ξ_n` の項は `c_ξTK_Ξh^p`、`ω`・`β` の分は `K_ωh^p`・`K_βh^p` で、余りが無い
（直しの前の形〔`ξ_n` の項なし〕では、標本の間の分は `h^{p+1/2}` だった）。 -/
theorem Z2all_of_parts {c : Consts} (hc : c.Valid) {g : GapConsts} (hg : g.Valid) {R : Run ι}
    {G : GapRun} (H : Base c R) (P : Z2AllParts g R G) :
    ∑ n ∈ range R.N, R.J n ≤ g.KJall c * R.h ^ R.p := by
  have hh := H.h_pos
  have hN := H.horizon
  have T0 := hc.T
  have τ0 : 0 < R.τ := lt_of_lt_of_le (mul_pos hc.c1 (by positivity)) H.G1.1
  have hp : ∀ x : ℝ, 0 < R.h ^ x := fun x => rpow_pos_of_pos hh x
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  have hhalf : R.h ^ (1 / 2 : ℝ) ≤ 1 := rpow_le_one hh.le H.h_le_one (by norm_num)
  have split : ∑ n ∈ range R.N, R.J n
      ≤ g.Cρ * ∑ n ∈ range R.N, G.ρ n
        + g.C3p * ((R.N * R.τ) * (R.h ^ (1 / 2 : ℝ) * R.h ^ (9 / 2 : ℝ))
          + R.h ^ (1 / 2 : ℝ) * ∑ n ∈ range R.N, R.τ * R.A n)
        + g.cξ * ∑ n ∈ range R.N, R.τ * G.Ξ n + ∑ n ∈ range R.N, G.ω n
        + ∑ n ∈ range R.N, G.β n := by
    refine (sum_le_sum fun n hn => P.parts n (mem_range.mp hn)).trans (le_of_eq ?_)
    have e1 : ∑ n ∈ range R.N, g.Cρ * G.ρ n = g.Cρ * ∑ n ∈ range R.N, G.ρ n := by rw [mul_sum]
    have e2 : ∑ n ∈ range R.N, g.C3p * R.τ * R.h ^ (1 / 2 : ℝ) * (R.h ^ (9 / 2 : ℝ) + R.A n)
        = g.C3p * ((R.N * R.τ) * (R.h ^ (1 / 2 : ℝ) * R.h ^ (9 / 2 : ℝ))
          + R.h ^ (1 / 2 : ℝ) * ∑ n ∈ range R.N, R.τ * R.A n) := by
      have a : ∀ n, g.C3p * R.τ * R.h ^ (1 / 2 : ℝ) * (R.h ^ (9 / 2 : ℝ) + R.A n)
          = g.C3p * R.τ * (R.h ^ (1 / 2 : ℝ) * R.h ^ (9 / 2 : ℝ))
            + g.C3p * R.h ^ (1 / 2 : ℝ) * (R.τ * R.A n) := fun n => by ring
      simp only [a]
      rw [sum_add_distrib, sum_const, card_range, nsmul_eq_mul, ← mul_sum]; ring
    have e3 : ∑ n ∈ range R.N, g.cξ * R.τ * G.Ξ n = g.cξ * ∑ n ∈ range R.N, R.τ * G.Ξ n := by
      rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
    rw [sum_add_distrib, sum_add_distrib, sum_add_distrib, sum_add_distrib, e1, e2, e3]
  have b1 : g.Cρ * ∑ n ∈ range R.N, G.ρ n ≤ g.Cρ * g.Kρ * R.h ^ R.p := by
    have m := mono (show R.p ≤ (4:ℝ) from P.p_le)
    calc g.Cρ * ∑ n ∈ range R.N, G.ρ n ≤ g.Cρ * (g.Kρ * R.h ^ (4:ℝ)) :=
          mul_le_mul_of_nonneg_left P.stop hg.Cρ
      _ ≤ g.Cρ * (g.Kρ * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left m hg.Kρ) hg.Cρ
      _ = _ := by ring
  have b2a : (R.N * R.τ) * (R.h ^ (1 / 2 : ℝ) * R.h ^ (9 / 2 : ℝ)) ≤ c.T * R.h ^ R.p := by
    have e5 : R.h ^ (1 / 2 : ℝ) * R.h ^ (9 / 2 : ℝ) = R.h ^ (5:ℝ) := by
      rw [← rpow_add hh]; norm_num
    have m := mono (show R.p ≤ (5:ℝ) by linarith [P.p_le])
    rw [e5]
    calc (R.N * R.τ) * R.h ^ (5:ℝ) ≤ c.T * R.h ^ (5:ℝ) := mul_le_mul_of_nonneg_right hN (hp _).le
      _ ≤ c.T * R.h ^ R.p := mul_le_mul_of_nonneg_left m T0
  have k : 0 ≤ √c.T * c.KA + c.T * c.KE :=
    add_nonneg (mul_nonneg (Real.sqrt_nonneg _) hc.KA) (mul_nonneg T0 hc.KE)
  have b2b : R.h ^ (1 / 2 : ℝ) * ∑ n ∈ range R.N, R.τ * R.A n
      ≤ (√c.T * c.KA + c.T * c.KE) * R.h ^ R.p := by
    have sA : ∑ n ∈ range R.N, R.τ * R.A n ≤ ∑ n ∈ range R.N, R.τ * (R.A n + R.E n) :=
      sum_le_sum fun n _ => mul_le_mul_of_nonneg_left (by linarith [H.E_nonneg n]) τ0.le
    have kp : 0 ≤ (√c.T * c.KA + c.T * c.KE) * R.h ^ R.p := mul_nonneg k (hp _).le
    calc R.h ^ (1 / 2 : ℝ) * ∑ n ∈ range R.N, R.τ * R.A n
        ≤ R.h ^ (1 / 2 : ℝ) * ((√c.T * c.KA + c.T * c.KE) * R.h ^ R.p) :=
          mul_le_mul_of_nonneg_left (sA.trans (sum_tau_AE hc H)) (hp _).le
      _ ≤ 1 * ((√c.T * c.KA + c.T * c.KE) * R.h ^ R.p) := mul_le_mul_of_nonneg_right hhalf kp
      _ = _ := one_mul _
  have b2 : g.C3p * ((R.N * R.τ) * (R.h ^ (1 / 2 : ℝ) * R.h ^ (9 / 2 : ℝ))
      + R.h ^ (1 / 2 : ℝ) * ∑ n ∈ range R.N, R.τ * R.A n)
      ≤ g.C3p * (c.T + (√c.T * c.KA + c.T * c.KE)) * R.h ^ R.p := by
    have := mul_le_mul_of_nonneg_left (add_le_add b2a b2b) hg.C3p
    calc _ ≤ g.C3p * (c.T * R.h ^ R.p + (√c.T * c.KA + c.T * c.KE) * R.h ^ R.p) := this
      _ = _ := by ring
  have b3 : g.cξ * ∑ n ∈ range R.N, R.τ * G.Ξ n ≤ g.cξ * c.T * g.KΞ * R.h ^ R.p := by
    have kΞ : 0 ≤ g.KΞ * R.h ^ R.p := mul_nonneg hg.KΞ (hp _).le
    have sΞ : ∑ n ∈ range R.N, R.τ * G.Ξ n ≤ c.T * (g.KΞ * R.h ^ R.p) := by
      calc ∑ n ∈ range R.N, R.τ * G.Ξ n ≤ ∑ _n ∈ range R.N, R.τ * (g.KΞ * R.h ^ R.p) :=
            sum_le_sum fun n hn =>
              mul_le_mul_of_nonneg_left (P.slope n (mem_range.mp hn)) τ0.le
        _ = (R.N * R.τ) * (g.KΞ * R.h ^ R.p) := by
            rw [sum_const, card_range, nsmul_eq_mul]; ring
        _ ≤ c.T * (g.KΞ * R.h ^ R.p) := mul_le_mul_of_nonneg_right hN kΞ
    calc g.cξ * ∑ n ∈ range R.N, R.τ * G.Ξ n ≤ g.cξ * (c.T * (g.KΞ * R.h ^ R.p)) :=
          mul_le_mul_of_nonneg_left sΞ hg.cξ
      _ = _ := by ring
  have e : g.KJall c * R.h ^ R.p = g.Cρ * g.Kρ * R.h ^ R.p
      + g.C3p * (c.T + (√c.T * c.KA + c.T * c.KE)) * R.h ^ R.p
      + g.cξ * c.T * g.KΞ * R.h ^ R.p + g.Kω * R.h ^ R.p + g.Kβ * R.h ^ R.p := by
    unfold GapConsts.KJall; ring
  rw [e]
  have := P.ω_sum
  have := P.β_sum
  linarith

/-! ## 4. 帯の箱・界面が動かない時（192 の 3 節「帯の箱（界面が動かない時）」・9 節の帯の読みの注） -/

/-- **帯の箱の読みの行・界面が動かない時**。(R) は 192 の 2 節の表の「帯」の列（`Band` と同じ文）。
(Z2) は**全部の箱の列**（今の入力から出る形）で、帯の列は (G3) で半次下の `p − 1/2` として導く。**(Z3) は入っていない**。 -/
structure BandRowsStaticΩ (c : Consts) (cB : ℝ) (R : Run ι) : Prop where
  /-- `p − 1 ≤ q ≤ p − 1/2` -/
  q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  /-- **(N3)** `Σ_n τΞ_n ≤ K_Ξh^q` -/
  N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  /-- **(R1)** `‖δ^{n,1}‖_帯 ≤ C₁h⁷` -/
  R1 : ∀ n < R.N, nrmBand R.band (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ)
  /-- **(R2)** `‖δ^{n,2}‖_帯 ≤ C₂h^{2.5}U_{n+1}` -/
  R2 : ∀ n < R.N, nrmBand R.band (fun e => R.d2 e n) ≤ c.C2 * R.h ^ (5 / 2 : ℝ) * R.U (n + 1)
  /-- **(R3)** `‖δ^{n,3}‖_帯 ≤ C₃τh^{−1/2}(A_n + E_n)` -/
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
  /-- **(Z2)・全部の箱の列** `Σ_n J_n ≤ K_J h^p` -/
  Z2 : ∑ n ∈ range R.N, R.J n ≤ c.KJ * R.h ^ R.p
  /-- **(G3)** `N_帯 ≥ c_𝓑h^{−1}` -/
  G3 : cB * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ)
  /-- `p ≥ 3.5`（帯の列を `p − 1/2 ≥ 3` で使う） -/
  p_ge : 7 / 2 ≤ R.p

/-- **同・丸めの和の仮定つき**：全部の箱の列の (Z3) と、`Ω_n^帯 ≤ Ω_n` を足した前の形。 -/
structure BandRowsStatic (c : Consts) (cB : ℝ) (R : Run ι) : Prop extends BandRowsStaticΩ c cB R where
  /-- **(Z3)・全部の箱の列** `Σ_n Ω_n ≤ K_Ω h^{p+1/2}` -/
  Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2)
  /-- `Ω_n^帯 ≤ Ω_n`（帯の箱の台の上の L² は、相の全体の L² 以下） -/
  Ωle : ∀ n < R.N, R.Ωband n ≤ R.Ω n

/-- 界面が動かない時の帯の読みの定数の組：`K_J`・`K_Ω` が `c_𝓑^{−1/2}` 倍（192 の 3 節の系 4 の証明）。 -/
@[reducible] noncomputable def Consts.static (c : Consts) (cB : ℝ) : Consts :=
  { c with KJ := c.KJ / √cB, KΩ := c.KΩ / √cB }

/-- 全部の箱の列 → 半次下の帯の列：(G3) の下で `K·h^x ≤ (K/c_𝓑^{1/2})·N_帯^{1/2}h^{x+1/2}`。 -/
theorem lift_band {h cB : ℝ} {m : ℕ} (hh : 0 < h) (hcB : 0 < cB) (G3 : cB * h ^ (-1:ℝ) ≤ (m : ℝ))
    {K : ℝ} (hK : 0 ≤ K) (x : ℝ) : K * h ^ x ≤ K / √cB * (√(m : ℝ) * h ^ (x + 1 / 2)) := by
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have sB' := sB.ne'
  have e : h ^ (-(1 / 2) : ℝ) * h ^ (x + 1 / 2) = h ^ x := by
    rw [← rpow_add hh]; congr 1; ring
  calc K * h ^ x = K / √cB * (√cB * h ^ (-(1 / 2) : ℝ) * h ^ (x + 1 / 2)) := by
        rw [mul_assoc √cB, e]; field_simp
    _ ≤ K / √cB * (√(m : ℝ) * h ^ (x + 1 / 2)) :=
        mul_le_mul_of_nonneg_left
          (mul_le_mul_of_nonneg_right (sqrt_G3 hh hcB G3) (rpow_pos_of_pos hh _).le)
          (div_nonneg hK sB.le)

/-- **帯の箱・界面が動かない時（自分の列）**：`F^帯 ≤ C₀·h^{p−1} + C₇h^{−2}N_帯^{−1/2}Σ_nΩ_n^帯`（`3.5 ≤ p ≤ 4.5`）。丸めの項は条件なしで右辺に残す。
帯の列の (Z2) を仮定せず、全部の箱の列と (G3) から `p − 1/2` の帯の列を導いて、定理 L の鎖に入れる。 -/
theorem L_band_static_Ω (c : Consts) (hc : c.Valid) {cB : ℝ} (hcB : 0 < cB) (R : Run ι)
    (H : Base c R) (B : BandRowsStaticΩ c cB R) :
    R.FBand ≤ (c.static cB).C0 * R.h ^ (R.p - 1)
      + c.C7 * (R.h ^ (-2:ℝ) / √(R.band.card : ℝ)) * ∑ n ∈ range R.N, R.Ωband n := by
  have hh := H.h_pos
  have hp : ∀ x : ℝ, 0 < R.h ^ x := fun x => rpow_pos_of_pos hh x
  have mono : ∀ {x y : ℝ}, y ≤ x → R.h ^ x ≤ R.h ^ y := fun hxy =>
    rpow_le_rpow_of_exponent_ge hh H.h_le_one hxy
  have sN : 0 ≤ √(R.band.card : ℝ) := Real.sqrt_nonneg _
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have hv : (c.static cB).Valid :=
    { c1 := hc.c1, T := hc.T, C1 := hc.C1, C2 := hc.C2, C3 := hc.C3, C4 := hc.C4, C5 := hc.C5,
      C6 := hc.C6, C7 := hc.C7, KA := hc.KA, KE := hc.KE, KU := hc.KU, Ks := hc.Ks,
      KJ := div_nonneg hc.KJ sB.le, KΩ := div_nonneg hc.KΩ sB.le,
      KΞ := hc.KΞ }
  have n1 : ∑ n ∈ range R.N, R.τ * R.A n ^ 2 ≤ c.KA ^ 2 * R.h ^ (2 * (R.p - 1 / 2)) :=
    H.N1.trans (mul_le_mul_of_nonneg_left (mono (by linarith)) (sq_nonneg _))
  have n2e : ∀ n < R.N, R.E n ≤ c.KE * R.h ^ (R.p - 1 / 2) := fun n hn =>
    (H.N2E n hn).trans (mul_le_mul_of_nonneg_left (mono (by linarith)) hc.KE)
  have n2u : ∀ n ≤ R.N, R.U n ≤ c.KU * R.h ^ (R.p - 1 / 2) := fun n hn =>
    (H.N2U n hn).trans (mul_le_mul_of_nonneg_left (mono (by linarith)) hc.KU)
  have z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2 - 1 / 2) :=
    B.Z1.trans (mul_le_mul_of_nonneg_left (mono (by linarith)) hc.Ks)
  have z2 : ∑ n ∈ range R.N, R.J n
      ≤ c.KJ / √cB * (√(R.band.card : ℝ) * R.h ^ (R.p + 1 / 2)) :=
    B.Z2.trans (lift_band hh hcB B.G3 hc.KJ _)
  have r5 : ∀ n < R.N, nrmBand R.band (fun e => R.d5 e n) ≤ c.C5 * R.h ^ (-(0:ℝ)) * R.s n :=
    fun n hn => by simpa using B.R5 n hn
  have key := core (nrmBand R.band) (nrmBand_add R.band) (nrmBand_sum R.band) (c.static cB) hv hh
    H.h_le_one H.G1.1 H.horizon (show (3:ℝ) ≤ R.p - 1 / 2 by linarith [B.p_ge])
    R.d1 R.d2 R.d3 R.d4 R.d5 R.d6 R.d7 R.A R.E R.U R.Ξ R.s R.J
    R.Ωband H.E_nonneg H.U_nonneg (a2 := 5 / 2) (a3 := 1 / 2) (a5 := 0) (θ := R.p - 1) (q := R.q)
    (eΞ := 0) (eA := 1 / 2)
    (k6 := R.h ^ (-(3 / 2) : ℝ) / √(R.band.card : ℝ))
    (l6 := √(R.band.card : ℝ) * R.h ^ (R.p + 1 / 2))
    (k7 := R.h ^ (-2:ℝ) / √(R.band.card : ℝ))
    (div_nonneg (hp _).le sN)
    ((band_cancel hh _ _ _).trans (le_of_eq (by congr 1; ring)))
    (by linarith) (by linarith) (by linarith) (by linarith [H.p_range.2]) (by linarith)
    (x4 := 0) (hp _).le (by linarith [B.q_range.1]) (by linarith)
    B.R1 B.R2 B.R3 (fun n hn => (B.R4 n hn).trans (le_of_eq (by
      rw [rpow_zero]; unfold Run.X; ring))) r5 B.R6 B.R7
    n1 n2e n2u B.N3 z1 z2
  have e : R.FBand = nrmBand R.band R.Q := rfl
  rw [e, Q_eq H]
  exact key

/-- **同・丸めの和の仮定つきの系**：全部の列の (Z3) と `Ω_n^帯 ≤ Ω_n` を足すと `F^帯 ≤ C·h^{p−1}`。 -/
theorem L_band_static (c : Consts) (hc : c.Valid) {cB : ℝ} (hcB : 0 < cB) (R : Run ι)
    (H : Base c R) (B : BandRowsStatic c cB R) :
    R.FBand ≤ (c.static cB).C * R.h ^ (R.p - 1) := by
  have hh := H.h_pos
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have t := L_band_static_Ω c hc hcB R H B.toBandRowsStaticΩ
  have z3 : ∑ n ∈ range R.N, R.Ωband n
      ≤ c.KΩ / √cB * (√(R.band.card : ℝ) * R.h ^ (R.p + 1)) := by
    have l := lift_band hh hcB B.G3 hc.KΩ (R.p + 1 / 2)
    rw [show R.p + 1 / 2 + 1 / 2 = R.p + 1 by ring] at l
    exact ((sum_le_sum fun n hn => B.Ωle n (mem_range.mp hn)).trans B.Z3).trans l
  have o := omega_band_le (θ := R.p - 1) hh H.h_le_one hc.C7 (div_nonneg hc.KΩ sB.le) z3
    (by linarith)
  have e : (c.static cB).C = (c.static cB).C0 + c.C7 * (c.KΩ / √cB) := rfl
  rw [e, add_mul]
  linarith

/-- **系②・界面が動かない時の帯の箱の次数（丸めの和の仮定つき）：主（`p = 4`）で 3 次、系（`p = 3.5`）で 2.5 次**。
`C` は、相・箱の型・走りの全称の前。 -/
theorem order_band_static (c : Consts) (hc : c.Valid) {cB : ℝ} (hcB : 0 < cB) :
    ∃ C : ℝ, ∀ (P ι : Type) (R : P → Run ι),
      (∀ α, Base c (R α) ∧ BandRowsStatic c cB (R α)) → ∀ α,
      ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (3:ℝ))
      ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (5 / 2 : ℝ)) := by
  refine ⟨(c.static cB).C, fun P ι R H α => ⟨fun hp => ?_, fun hp => ?_⟩⟩
  · have t := L_band_static c hc hcB (R α) (H α).1 (H α).2
    have e : ((4:ℝ) - 1) = 3 := by norm_num
    rwa [hp, e] at t
  · have t := L_band_static c hc hcB (R α) (H α).1 (H α).2
    have e : ((7:ℝ) / 2 - 1) = 5 / 2 := by norm_num
    rwa [hp, e] at t

/-! ## 5. 空でない事

箱は `k + 1` 個（`Fin (k+1)`。全部が帯の箱）、`h = 1/(k+1)`、`τ = h²`、`N = (k+1)²`、定数は全部 1。
欠けは箱 `0` の (R6) の分だけで、隙間は `J_n = h²·h^p`・`J_n^∞ = h²·h^{p−1/2}`、曲線の傾きの誤差は `Ξ_n = h^p`
（滑りの項が等号を作る：`J_n^∞ = τh^{−1/2}Ξ_n`）。(Z2) の全部の列と、最大の列の今の形が等号で、
読みは最大の箱 `h^{p−3/2}`・帯の箱 `h^{p−1}` ちょうど（冪は上げられない）。
**ほかの入力（`A, E, U, s, Ω, ρ`）と分は 0 で、その欄は自明に成る。付け替えも 0。CREST の走りではない。** -/

section ExampleJ

variable [DecidableEq ι]

/-- 例の走り 2：欠けは箱 `e0` の (R6) の分だけ（1 歩 `d`）、隙間は `J_n = j`・`J_n^∞ = jinf`、付け替えは `M`。 -/
noncomputable def exRunJ (e0 : ι) (band : Finset ι) (M : ι → ℝ) (h : ℝ) (N : ℕ) (p j jinf d : ℝ) :
    Run ι where
  h := h
  τ := h ^ 2
  N := N
  p := p
  q := p - 1 / 2
  ρ := 1
  band := band
  D := fun e _ => M e + h ^ 2 * (if e = e0 then d else 0)
  M := fun e _ => M e
  d1 := fun _ _ => 0
  d2 := fun _ _ => 0
  d3 := fun _ _ => 0
  d4 := fun _ _ => 0
  d5 := fun _ _ => 0
  d6 := fun e _ => if e = e0 then d else 0
  d7 := fun _ _ => 0
  A := fun _ => 0
  E := fun _ => 0
  U := fun _ => 0
  Ξ := fun _ => 0
  s := fun _ => 0
  J := fun _ => j
  Jinf := fun _ => jinf
  Ω := fun _ => 0
  Ωband := fun _ => 0
  Ωinf := fun _ => 0

variable {e0 : ι} {band : Finset ι} {M : ι → ℝ} {h : ℝ} {N : ℕ} {p j jinf d : ℝ}

theorem exJ_defect (hh : 0 < h) (e : ι) (n : ℕ) :
    (exRunJ e0 band M h N p j jinf d).defect e n = if e = e0 then d else 0 := by
  show (M e + h ^ 2 * (if e = e0 then d else 0) - M e) / (1 * h ^ 2) = _
  rw [add_sub_cancel_left, one_mul, mul_div_cancel_left₀]
  positivity

/-- 例の和：`Q_{e0} = N·d`、ほかは 0。 -/
theorem exJ_Q (hh : 0 < h) :
    (exRunJ e0 band M h N p j jinf d).Q = fun e => if e = e0 then N * d else 0 := by
  funext e
  show ∑ n ∈ range N, (exRunJ e0 band M h N p j jinf d).defect e n = _
  simp only [exJ_defect hh]
  rw [sum_const, card_range, nsmul_eq_mul, mul_ite, mul_zero]

theorem exJ_base (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    Base exConsts (exRunJ e0 band M h N p j jinf d) := by
  refine ⟨hh, hh1, hp, ?_, ?_, fun _ => le_rfl, fun _ => le_rfl, ?_, ?_, ?_, ?_⟩
  · show (1:ℝ) * h ^ 2 ≤ h ^ 2 ∧ h ^ 2 ≤ (1:ℝ) * h ^ 2
    rw [one_mul]; exact ⟨le_rfl, le_rfl⟩
  · show (N:ℝ) * h ^ 2 ≤ 1
    exact hN.le
  · intro e n _
    rw [exJ_defect hh]
    show _ = (0:ℝ) + 0 + 0 + 0 + 0 + (if e = e0 then d else 0) + 0
    ring
  · show ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ^ 2 ≤ (1:ℝ) ^ 2 * h ^ (2 * p)
    calc ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ^ 2 = 0 := by simp
      _ ≤ _ := by positivity
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity

theorem exJ_X_nonneg (hh : 0 < h) (n : ℕ) : 0 ≤ (exRunJ e0 band M h N p j jinf d).X n := by
  show (0:ℝ) ≤ 0 + 0 + 0 + h ^ (-3:ℝ) * 0 * 0 + h ^ (4:ℝ)
  positivity

omit [DecidableEq ι] in
theorem exJ_N3 (hh : 0 < h) : ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ≤ 1 * h ^ (p - 1 / 2) := by
  rw [mul_zero, sum_const_zero]; positivity

/-- 例は最大の箱の行を満たす（(R6) が等号：`d = h^{−1}·J^∞`）。 -/
theorem exJ_max (hh : 0 < h) (hj : 0 ≤ jinf) (hd : d = h ^ (-1:ℝ) * jinf) :
    MaxRows exConsts (exRunJ e0 band M h N p j jinf d) := by
  have x0 : 0 ≤ h ^ (-1:ℝ) * jinf := mul_nonneg (rpow_pos_of_pos hh _).le hj
  refine ⟨⟨⟨(by show p - 1 ≤ p - 1 / 2; linarith), le_rfl⟩, exJ_N3 hh, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (7:ℝ)
    rw [abs_zero]; positivity
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (2:ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ 2 * h ^ (-1:ℝ) * (0 + 0)
    rw [abs_zero, add_zero, mul_zero]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ 2 * ((exRunJ e0 band M h N p j jinf d).X n + h ^ (7 / 2 : ℝ)
      + h ^ (-(1 / 2) : ℝ) * 0 + 0)
    rw [abs_zero]
    have := exJ_X_nonneg (e0 := e0) (band := band) (M := M) (N := N) (p := p) (j := j)
      (jinf := jinf) (d := d) hh n
    have := (rpow_pos_of_pos hh (7 / 2 : ℝ)).le
    positivity
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (-(1 / 2) : ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |if e = e0 then d else 0| ≤ 1 * h ^ (-1:ℝ) * jinf
    rw [one_mul, hd]
    split_ifs
    · rw [abs_of_nonneg x0]
    · rw [abs_zero]; exact x0
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (-1:ℝ) * 0
    rw [abs_zero, mul_zero]
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity

omit [DecidableEq ι] in
theorem nrmBand_zero' (B : Finset ι) : nrmBand B (fun _ => (0:ℝ)) = 0 := by simp [nrmBand]

/-- 箱 1 つだけの値の、帯の測り方：`x/N_帯^{1/2}`。 -/
theorem nrmBand_single {B : Finset ι} (he : e0 ∈ B) {x : ℝ} (hx : 0 ≤ x) :
    nrmBand B (fun e => if e = e0 then x else 0) = x / √(B.card : ℝ) := by
  have a : ∀ e, (if e = e0 then x else 0) ^ 2 = if e = e0 then x ^ 2 else 0 := fun e => by
    split_ifs <;> simp
  rw [nrmBand_eq]
  simp only [a, sum_ite_eq', he, ite_true]
  rw [Real.sqrt_sq hx]

/-- 例は、界面が動かない時の帯の行を満たす（(R6) が等号：`d = h^{−3/2}·J`。`N_帯 = h^{−1}`、`c_𝓑 = 1`）。 -/
theorem exJ_band (hh : 0 < h) (he : e0 ∈ band) (hc : ((band.card : ℕ) : ℝ) = h ^ (-1:ℝ))
    (hj : 0 ≤ j) (hd : d = h ^ (-(3 / 2) : ℝ) * j) (hjp : (N:ℝ) * j ≤ h ^ p) (hp : 7 / 2 ≤ p) :
    BandRowsStatic exConsts 1 (exRunJ e0 band M h N p j jinf d) := by
  have x0 : 0 ≤ h ^ (-(3 / 2) : ℝ) * j := mul_nonneg (rpow_pos_of_pos hh _).le hj
  refine ⟨⟨⟨(by show p - 1 ≤ p - 1 / 2; linarith), le_rfl⟩, exJ_N3 hh, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_,
    ?_, ?_, hp⟩, ?_, ?_⟩
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * h ^ (7:ℝ)
    rw [nrmBand_zero']; positivity
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * h ^ (5 / 2 : ℝ) * 0
    rw [nrmBand_zero', mul_zero]
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * (0 + 0)
    rw [nrmBand_zero', add_zero, mul_zero]
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) 
      ≤ 1 * h ^ 2 * ((exRunJ e0 band M h N p j jinf d).X n + 0 + h ^ (1 / 2 : ℝ) * 0)
    rw [nrmBand_zero']
    have := exJ_X_nonneg (e0 := e0) (band := band) (M := M) (N := N) (p := p) (j := j)
      (jinf := jinf) (d := d) hh n
    positivity
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * 0
    rw [nrmBand_zero', mul_zero]
  · intro n _
    show nrmBand band (fun e => if e = e0 then d else 0)
      ≤ 1 * (h ^ (-(3 / 2) : ℝ) / √((band.card : ℕ) : ℝ)) * j
    rw [hd, nrmBand_single he x0]
    apply le_of_eq; ring
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * (h ^ (-2:ℝ) / √((band.card : ℕ) : ℝ)) * 0
    rw [nrmBand_zero', mul_zero]
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, j ≤ 1 * h ^ p
    rw [sum_const, card_range, nsmul_eq_mul, one_mul]; exact hjp
  · show (1:ℝ) * h ^ (-1:ℝ) ≤ ((band.card : ℕ) : ℝ)
    rw [one_mul]; exact hc.ge
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p + 1 / 2)
    rw [sum_const_zero]; positivity
  · intro n _
    show (0:ℝ) ≤ 0
    exact le_rfl

/-! 丸めの項が 0 でない例（#1009）：欠けは箱 `e0` の (R7) の分だけ。 -/

/-- 例の走り 3：点の写しの残りだけが在る走り。`Ω_n = Ω_n^帯 = w`・`Ω_n^∞ = h^{−1}w`、欠けは箱 `e0` に 1 歩 `h^{−2}w`
（(R7) の 3 つの列が全部等号）。ほかの入力と分は 0、付け替えは `M`。 -/
noncomputable def exRunΩ (e0 : ι) (band : Finset ι) (M : ι → ℝ) (h : ℝ) (N : ℕ) (p w : ℝ) : Run ι where
  h := h
  τ := h ^ 2
  N := N
  p := p
  q := p - 1
  ρ := 1
  band := band
  D := fun e _ => M e + h ^ 2 * (if e = e0 then h ^ (-2:ℝ) * w else 0)
  M := fun e _ => M e
  d1 := fun _ _ => 0
  d2 := fun _ _ => 0
  d3 := fun _ _ => 0
  d4 := fun _ _ => 0
  d5 := fun _ _ => 0
  d6 := fun _ _ => 0
  d7 := fun e _ => if e = e0 then h ^ (-2:ℝ) * w else 0
  A := fun _ => 0
  E := fun _ => 0
  U := fun _ => 0
  Ξ := fun _ => 0
  s := fun _ => 0
  J := fun _ => 0
  Jinf := fun _ => 0
  Ω := fun _ => w
  Ωband := fun _ => w
  Ωinf := fun _ => h ^ (-1:ℝ) * w

variable {w : ℝ}

theorem exΩ_defect (hh : 0 < h) (e : ι) (n : ℕ) :
    (exRunΩ e0 band M h N p w).defect e n = if e = e0 then h ^ (-2:ℝ) * w else 0 := by
  show (M e + h ^ 2 * (if e = e0 then h ^ (-2:ℝ) * w else 0) - M e) / (1 * h ^ 2) = _
  rw [add_sub_cancel_left, one_mul, mul_div_cancel_left₀]
  positivity

/-- 例の和：`Q_{e0} = N·h^{−2}w`、ほかは 0。 -/
theorem exΩ_Q (hh : 0 < h) :
    (exRunΩ e0 band M h N p w).Q = fun e => if e = e0 then N * (h ^ (-2:ℝ) * w) else 0 := by
  funext e
  show ∑ n ∈ range N, (exRunΩ e0 band M h N p w).defect e n = _
  simp only [exΩ_defect hh]
  rw [sum_const, card_range, nsmul_eq_mul, mul_ite, mul_zero]

theorem exΩ_base (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    Base exConsts (exRunΩ e0 band M h N p w) := by
  refine ⟨hh, hh1, hp, ?_, ?_, fun _ => le_rfl, fun _ => le_rfl, ?_, ?_, ?_, ?_⟩
  · show (1:ℝ) * h ^ 2 ≤ h ^ 2 ∧ h ^ 2 ≤ (1:ℝ) * h ^ 2
    rw [one_mul]; exact ⟨le_rfl, le_rfl⟩
  · show (N:ℝ) * h ^ 2 ≤ 1
    exact hN.le
  · intro e n _
    rw [exΩ_defect hh]
    show _ = (0:ℝ) + 0 + 0 + 0 + 0 + 0 + (if e = e0 then h ^ (-2:ℝ) * w else 0)
    ring
  · show ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ^ 2 ≤ (1:ℝ) ^ 2 * h ^ (2 * p)
    calc ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ^ 2 = 0 := by simp
      _ ≤ _ := by positivity
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity
  · intro n _
    show (0:ℝ) ≤ 1 * h ^ p
    positivity

theorem exΩ_X_nonneg (hh : 0 < h) (n : ℕ) : 0 ≤ (exRunΩ e0 band M h N p w).X n := by
  show (0:ℝ) ≤ 0 + 0 + 0 + h ^ (-3:ℝ) * 0 * 0 + h ^ (4:ℝ)
  positivity

omit [DecidableEq ι] in
theorem exΩ_N3 (hh : 0 < h) : ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ≤ 1 * h ^ (p - 1) := by
  rw [mul_zero, sum_const_zero]; positivity

/-- 箱 1 つだけの値の、全部の箱の測り方：`h·x`。 -/
theorem nrmAll_single [Fintype ι] (h : ℝ) {x : ℝ} (hx : 0 ≤ x) :
    nrmAll h (fun e => if e = e0 then x else 0) = h * x := by
  have a : ∀ e, (if e = e0 then x else 0) ^ 2 = if e = e0 then x ^ 2 else 0 := fun e => by
    split_ifs <;> simp
  unfold nrmAll
  simp only [a, sum_ite_eq', mem_univ, ite_true]
  rw [Real.sqrt_sq hx]

theorem h_mul_neg_two (hh : 0 < h) : h * h ^ (-2:ℝ) = h ^ (-1:ℝ) := by
  calc h * h ^ (-2:ℝ) = h ^ (1:ℝ) * h ^ (-2:ℝ) := by rw [rpow_one]
    _ = _ := by rw [← rpow_add hh]; norm_num

/-- 例は、全部の箱の仮定（(Z3) のほか全部）を満たす。 -/
theorem exΩ_all [Fintype ι] (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1)
    (hp : 3 ≤ p ∧ p ≤ 9 / 2) (hw : 0 ≤ w) : AllBoxesΩ exConsts (exRunΩ e0 band M h N p w) := by
  have x0 : 0 ≤ h ^ (-2:ℝ) * w := mul_nonneg (rpow_pos_of_pos hh _).le hw
  have z : nrmAll h (fun _ : ι => (0:ℝ)) = 0 := by simp [nrmAll]
  refine ⟨exΩ_base hh hh1 hN hp, ⟨le_rfl, (by show p - 1 ≤ p - 1 / 2; linarith)⟩, exΩ_N3 hh,
    ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ (7:ℝ)
    rw [z]; positivity
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ (3:ℝ) * 0
    rw [z, mul_zero]
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * (0 + 0)
    rw [z, add_zero, mul_zero]
  · intro n _
    show nrmAll h (fun _ => (0:ℝ))
      ≤ 1 * h ^ 2 * ((exRunΩ e0 band M h N p w).X n + 0 + h ^ (1 / 2 : ℝ) * 0)
    rw [z]
    have := exΩ_X_nonneg (e0 := e0) (band := band) (M := M) (N := N) (p := p) (w := w) hh n
    positivity
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * 0
    rw [z, mul_zero]
  · intro n _
    show nrmAll h (fun _ => (0:ℝ)) ≤ 1 * h ^ (-(1 / 2) : ℝ) * 0
    rw [z, mul_zero]
  · intro n _
    show nrmAll h (fun e => if e = e0 then h ^ (-2:ℝ) * w else 0) ≤ 1 * h ^ (-1:ℝ) * w
    rw [nrmAll_single h x0, ← mul_assoc, h_mul_neg_two hh, one_mul]
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity

/-- 例は、最大の箱の行（(R4) の今の字。(Z3) のほか全部）を満たす。 -/
theorem exΩ_max (hh : 0 < h) (hw : 0 ≤ w) : MaxRowsEUΩ exConsts (exRunΩ e0 band M h N p w) := by
  have x0 : 0 ≤ h ^ (-2:ℝ) * w := mul_nonneg (rpow_pos_of_pos hh _).le hw
  refine ⟨⟨le_rfl, (by show p - 1 ≤ p - 1 / 2; linarith)⟩, exΩ_N3 hh, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (7:ℝ)
    rw [abs_zero]; positivity
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (2:ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ 2 * h ^ (-1:ℝ) * (0 + 0)
    rw [abs_zero, add_zero, mul_zero]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ 2 * ((exRunΩ e0 band M h N p w).X n + h ^ (7 / 2 : ℝ)
      + h ^ (-(1 / 2) : ℝ) * (0 + (0 + 0)) + 0)
    rw [abs_zero]
    have := exΩ_X_nonneg (e0 := e0) (band := band) (M := M) (N := N) (p := p) (w := w) hh n
    have := (rpow_pos_of_pos hh (7 / 2 : ℝ)).le
    positivity
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (-(1 / 2) : ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |(0:ℝ)| ≤ 1 * h ^ (-1:ℝ) * 0
    rw [abs_zero, mul_zero]
  · intro n _ e
    show |if e = e0 then h ^ (-2:ℝ) * w else 0| ≤ 1 * h ^ (-1:ℝ) * (h ^ (-1:ℝ) * w)
    have e2 : 1 * h ^ (-1:ℝ) * (h ^ (-1:ℝ) * w) = h ^ (-2:ℝ) * w := by
      have : h ^ (-1:ℝ) * h ^ (-1:ℝ) = h ^ (-2:ℝ) := by rw [← rpow_add hh]; norm_num
      rw [← this]; ring
    rw [e2]
    split_ifs
    · rw [abs_of_nonneg x0]
    · rw [abs_zero]; exact x0
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity

/-- 例は、帯の箱の仮定（帯の列。(Z3) のほか全部）を満たす。 -/
theorem exΩ_band (hh : 0 < h) (hh1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 = 1) (hp : 3 ≤ p ∧ p ≤ 9 / 2)
    (he : e0 ∈ band) (hw : 0 ≤ w) : BandΩ exConsts (exRunΩ e0 band M h N p w) := by
  have x0 : 0 ≤ h ^ (-2:ℝ) * w := mul_nonneg (rpow_pos_of_pos hh _).le hw
  refine ⟨exΩ_base hh hh1 hN hp, ⟨le_rfl, (by show p - 1 ≤ p - 1 / 2; linarith)⟩, exΩ_N3 hh,
    ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * h ^ (7:ℝ)
    rw [nrmBand_zero']; positivity
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * h ^ (5 / 2 : ℝ) * 0
    rw [nrmBand_zero', mul_zero]
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * (0 + 0)
    rw [nrmBand_zero', add_zero, mul_zero]
  · intro n _
    show nrmBand band (fun _ => (0:ℝ))
      ≤ 1 * h ^ 2 * ((exRunΩ e0 band M h N p w).X n + 0 + h ^ (1 / 2 : ℝ) * 0)
    rw [nrmBand_zero']
    have := exΩ_X_nonneg (e0 := e0) (band := band) (M := M) (N := N) (p := p) (w := w) hh n
    positivity
  · intro n _
    show nrmBand band (fun _ => (0:ℝ)) ≤ 1 * 0
    rw [nrmBand_zero', mul_zero]
  · intro n _
    show nrmBand band (fun _ => (0:ℝ))
      ≤ 1 * (h ^ (-(3 / 2) : ℝ) / √((band.card : ℕ) : ℝ)) * 0
    rw [nrmBand_zero', mul_zero]
  · intro n _
    show nrmBand band (fun e => if e = e0 then h ^ (-2:ℝ) * w else 0)
      ≤ 1 * (h ^ (-2:ℝ) / √((band.card : ℕ) : ℝ)) * w
    rw [nrmBand_single he x0]
    apply le_of_eq; ring
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
    rw [sum_const_zero]; positivity
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 1 * (√((band.card : ℕ) : ℝ) * h ^ (p + 1))
    rw [sum_const_zero]; positivity

end ExampleJ

/-- 例の定数（(Z2) の出どころ）：全部 1。 -/
noncomputable def exGap : GapConsts := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1⟩

theorem exGap_valid : exGap.Valid := by
  constructor <;> norm_num [exGap]

theorem sqrt_rpow_neg_one {h : ℝ} (hh : 0 < h) : √(h ^ (-1:ℝ)) = h ^ (-(1 / 2) : ℝ) := by
  have e : h ^ (-1:ℝ) = (h ^ (-(1 / 2) : ℝ)) ^ 2 := by
    rw [← rpow_natCast (h ^ (-(1 / 2) : ℝ)) 2, ← rpow_mul hh.le]; congr 1; push_cast; ring
  rw [e, Real.sqrt_sq (rpow_pos_of_pos hh _).le]

/-- **空でない事（まとめ）**：どの `k` でも、`h = 1/(k+1)` の格子・箱 `k+1` 個で、
`Base`・最大の行・(Z2) の最大の列の分け・(Z2) の全部の出どころ・動かない界面の帯の行を全部満たす走りが在る。
`p = 3.5`、滑りの項 `Ξ_n = h^{3.5} > 0`、`Σ_n J_n^∞ = h³`（今の形の (Z2) が等号。前の形 `h^{3.5}` は満たさない大きさ）、
読みは最大の箱 `h²`・帯の箱 `h^{2.5}` ちょうど。 -/
theorem nonvacuous_now (k : ℕ) : ∃ (h : ℝ) (R : Run (Fin (k + 1))) (G : GapRun),
    h = 1 / (k + 1) ∧ 0 < h ∧ R.h = h ∧ R.p = 7 / 2
    ∧ Base exConsts R ∧ MaxRows exConsts R ∧ Z2MaxParts exGap R G ∧ Z2AllParts exGap R G
    ∧ BandRowsStatic exConsts 1 R
    ∧ (∀ n, G.Ξ n = h ^ (7 / 2 : ℝ)) ∧ ∑ n ∈ range R.N, R.Jinf n = h ^ (3:ℝ)
    ∧ ∑ n ∈ range R.N, R.J n = h ^ (7 / 2 : ℝ)
    ∧ |R.Q 0| = h ^ (2:ℝ) ∧ R.FBand = h ^ (5 / 2 : ℝ) := by
  obtain ⟨hh, hh1, hN⟩ := ex_grid k
  set h : ℝ := 1 / (k + 1) with hdef
  have hpw : ∀ x : ℝ, 0 < h ^ x := fun x => rpow_pos_of_pos hh x
  have hp : (3:ℝ) ≤ 7 / 2 ∧ (7 / 2 : ℝ) ≤ 9 / 2 := by norm_num
  have hcard : (((univ : Finset (Fin (k + 1))).card : ℕ) : ℝ) = h ^ (-1:ℝ) := by
    rw [rpow_neg_one, hdef, one_div, inv_inv]; simp
  -- 1 歩の欠けの 2 つの書き方は同じ数
  have hd : h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2))
      = h ^ (-(3 / 2) : ℝ) * (h ^ 2 * h ^ (7 / 2 : ℝ)) := by
    have e1 : h ^ (-1:ℝ) * h ^ ((7:ℝ) / 2 - 1 / 2) = h ^ (2:ℝ) := by
      rw [← rpow_add hh]; norm_num
    have e2 : h ^ (-(3 / 2) : ℝ) * h ^ (7 / 2 : ℝ) = h ^ (2:ℝ) := by
      rw [← rpow_add hh]; norm_num
    calc h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2))
        = h ^ 2 * (h ^ (-1:ℝ) * h ^ ((7:ℝ) / 2 - 1 / 2)) := by ring
      _ = h ^ 2 * (h ^ (-(3 / 2) : ℝ) * h ^ (7 / 2 : ℝ)) := by rw [e1, e2]
      _ = _ := by ring
  have j0 : 0 ≤ h ^ 2 * h ^ (7 / 2 : ℝ) := by positivity
  have ji0 : 0 ≤ h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2) := by positivity
  have sumc : ∀ x : ℝ, ∑ _n ∈ range ((k + 1) ^ 2), h ^ 2 * x = x := fun x => by
    rw [sum_const, card_range, nsmul_eq_mul, ← mul_assoc, hN, one_mul]
  refine ⟨h, exRunJ 0 univ (fun _ => 0) h ((k + 1) ^ 2) (7 / 2) (h ^ 2 * h ^ (7 / 2 : ℝ))
      (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2)) (h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2))),
    ⟨0, fun _ => 0, fun _ => h ^ (7 / 2 : ℝ), fun _ => 0, fun _ => 0, fun _ => 0⟩, rfl, hh, rfl, rfl,
    exJ_base hh hh1 hN hp, exJ_max hh ji0 rfl, ?_, ?_,
    exJ_band hh (mem_univ _) hcard j0 hd (by rw [← mul_assoc, hN, one_mul]) le_rfl,
    fun _ => rfl, ?_, sumc _, ?_, ?_⟩
  · -- (Z2) の最大の列の分け
    refine ⟨?_, (by
      show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
      rw [sum_const_zero]; positivity), (by
      show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
      rw [sum_const_zero]; positivity), ?_, le_rfl, ?_, fun n _ => ?_, ?_⟩
    · intro n _
      show h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2) ≤ (0:ℝ) * 0 + 1 * h ^ 2 * (0 + 0)
        + 1 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * h ^ (7 / 2 : ℝ) + 1 * h ^ 2 * h ^ (4:ℝ)
        + h ^ (-(1 / 2) : ℝ) * 0 + h ^ (-(1 / 2) : ℝ) * 0
      have e : h ^ (-(1 / 2) : ℝ) * h ^ (7 / 2 : ℝ) = h ^ ((7:ℝ) / 2 - 1 / 2) := by
        rw [← rpow_add hh]; congr 1; ring
      have k4 : 0 ≤ h ^ 2 * h ^ (4:ℝ) := by positivity
      have e' : (0:ℝ) * 0 + 1 * h ^ 2 * (0 + 0)
          + 1 * h ^ 2 * h ^ (-(1 / 2) : ℝ) * h ^ (7 / 2 : ℝ) + 1 * h ^ 2 * h ^ (4:ℝ)
          + h ^ (-(1 / 2) : ℝ) * 0 + h ^ (-(1 / 2) : ℝ) * 0
          = h ^ 2 * (h ^ (-(1 / 2) : ℝ) * h ^ (7 / 2 : ℝ)) + h ^ 2 * h ^ (4:ℝ) := by ring
      rw [e', e]; linarith
    · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (4:ℝ)
      rw [sum_const_zero]; positivity
    · show (0:ℝ) * h ^ (1 / 2 : ℝ) ≤ 1
      rw [zero_mul]; norm_num
    · show h ^ (7 / 2 : ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
      rw [one_mul]
    · show (7 / 2 : ℝ) ≤ 4
      norm_num
  · -- (Z2) の全部の出どころ
    refine ⟨?_, (by
      show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
      rw [sum_const_zero]; positivity), (by
      show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
      rw [sum_const_zero]; positivity), ?_, fun n _ => ?_, ?_⟩
    · intro n _
      show h ^ 2 * h ^ (7 / 2 : ℝ) ≤ (1:ℝ) * 0
        + 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (h ^ (9 / 2 : ℝ) + 0) + 1 * h ^ 2 * h ^ (7 / 2 : ℝ) + 0 + 0
      have k4 : 0 ≤ h ^ 2 * h ^ (1 / 2 : ℝ) * h ^ (9 / 2 : ℝ) := by positivity
      have e' : (1:ℝ) * 0 + 1 * h ^ 2 * h ^ (1 / 2 : ℝ) * (h ^ (9 / 2 : ℝ) + 0)
          + 1 * h ^ 2 * h ^ (7 / 2 : ℝ) + 0 + 0
          = h ^ 2 * h ^ (1 / 2 : ℝ) * h ^ (9 / 2 : ℝ) + h ^ 2 * h ^ (7 / 2 : ℝ) := by ring
      rw [e']; linarith
    · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ (4:ℝ)
      rw [sum_const_zero]; positivity
    · show h ^ (7 / 2 : ℝ) ≤ 1 * h ^ (7 / 2 : ℝ)
      rw [one_mul]
    · show (7 / 2 : ℝ) ≤ 4
      norm_num
  · -- `Σ J^∞ = h³`
    show ∑ _n ∈ range ((k + 1) ^ 2), h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2) = h ^ (3:ℝ)
    rw [sumc]; congr 1; norm_num
  · -- 最大の箱
    rw [exJ_Q hh]
    show |if (0 : Fin (k + 1)) = 0 then
        (((k + 1) ^ 2 : ℕ) : ℝ) * (h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2))) else 0|
      = h ^ (2:ℝ)
    simp only [↓reduceIte]
    have v : (((k + 1) ^ 2 : ℕ) : ℝ) * (h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2)))
        = h ^ (2:ℝ) := by
      calc (((k + 1) ^ 2 : ℕ) : ℝ) * (h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2)))
          = ((((k + 1) ^ 2 : ℕ) : ℝ) * h ^ 2) * (h ^ (-1:ℝ) * h ^ ((7:ℝ) / 2 - 1 / 2)) := by ring
        _ = h ^ (-1:ℝ) * h ^ ((7:ℝ) / 2 - 1 / 2) := by rw [hN, one_mul]
        _ = _ := by rw [← rpow_add hh]; norm_num
    rw [v]; exact abs_of_pos (hpw _)
  · -- 帯の箱
    show nrmBand univ (exRunJ (0 : Fin (k + 1)) univ (fun _ => 0) h ((k + 1) ^ 2) (7 / 2)
      (h ^ 2 * h ^ (7 / 2 : ℝ)) (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2))
      (h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2)))).Q = h ^ (5 / 2 : ℝ)
    have v : (((k + 1) ^ 2 : ℕ) : ℝ) * (h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2)))
        = h ^ (2:ℝ) := by
      calc (((k + 1) ^ 2 : ℕ) : ℝ) * (h ^ (-1:ℝ) * (h ^ 2 * h ^ ((7:ℝ) / 2 - 1 / 2)))
          = ((((k + 1) ^ 2 : ℕ) : ℝ) * h ^ 2) * (h ^ (-1:ℝ) * h ^ ((7:ℝ) / 2 - 1 / 2)) := by ring
        _ = h ^ (-1:ℝ) * h ^ ((7:ℝ) / 2 - 1 / 2) := by rw [hN, one_mul]
        _ = _ := by rw [← rpow_add hh]; norm_num
    rw [exJ_Q hh, v, nrmBand_single (mem_univ _) (hpw _).le, hcard, sqrt_rpow_neg_one hh,
      div_eq_iff (hpw _).ne', ← rpow_add hh]
    congr 1; norm_num

/-- **丸めの項が 0 でない例（#1009）**：どの `k`・どの `3 ≤ p ≤ 4.5` でも、箱 `k + 1` 個（全部が帯の箱）・`h = 1/(k+1)` で、
(Z3) のほかの仮定を全部（全部の箱・最大の今の字・帯の自分の列・(G3)）満たし、`Ω_n > 0`・`Σ_nΩ_n = h^p` で、
読みは右辺の丸めの項そのもの：`F = h^{−1}Σ_nΩ_n`、`|Q_0| = h^{−2}Σ_nΩ_n = h^{−1}Σ_nΩ_n^∞`、`F^帯 = h^{−3/2}Σ_nΩ_n = h^{−2}N_帯^{−1/2}Σ_nΩ_n^帯`。
だから主な文の丸めの項の h の冪も、系①（`Σ_nΩ_n ≤ Kh^p`）の `h^{p−1}`・`h^{p−2}`・`h^{p−3/2}` も、この仮定からは上げられない。
ほかの入力と分は 0。CREST の走りではない。 -/
theorem nonvacuous_Ω (k : ℕ) (p : ℝ) (hp : 3 ≤ p ∧ p ≤ 9 / 2) :
    ∃ (h : ℝ) (R : Run (Fin (k + 1))), h = 1 / (k + 1) ∧ 0 < h ∧ R.h = h ∧ R.p = p ∧ R.q = p - 1
      ∧ AllBoxesΩ exConsts R ∧ MaxRowsEUΩ exConsts R
      ∧ ∑ n ∈ range R.N, R.Jinf n ≤ exConsts.KJ * R.h ^ R.p ∧ BandΩ exConsts R
      ∧ 1 * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ)
      ∧ (∀ n, 0 < R.Ω n) ∧ ∑ n ∈ range R.N, R.Ω n = h ^ p
      ∧ R.F = h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ω n
      ∧ |R.Q 0| = h ^ (-2:ℝ) * ∑ n ∈ range R.N, R.Ω n
      ∧ |R.Q 0| = h ^ (-1:ℝ) * ∑ n ∈ range R.N, R.Ωinf n
      ∧ R.FBand = h ^ (-(3 / 2) : ℝ) * ∑ n ∈ range R.N, R.Ω n
      ∧ R.FBand = h ^ (-2:ℝ) / √(R.band.card : ℝ) * ∑ n ∈ range R.N, R.Ωband n := by
  obtain ⟨hh, hh1, hN⟩ := ex_grid k
  obtain ⟨h, hdef⟩ : ∃ h : ℝ, h = 1 / (k + 1) := ⟨_, rfl⟩
  rw [← hdef] at hh hh1 hN
  have hcard : (((univ : Finset (Fin (k + 1))).card : ℕ) : ℝ) = h ^ (-1:ℝ) := by
    rw [card_univ, Fintype.card_fin, rpow_neg_one, hdef]; push_cast; field_simp
  obtain ⟨w, hw⟩ : ∃ w : ℝ, w = h ^ 2 * h ^ p := ⟨_, rfl⟩
  have w0 : 0 < w := by rw [hw]; positivity
  have x0 : 0 ≤ (((k + 1) ^ 2 : ℕ) : ℝ) * (h ^ (-2:ℝ) * w) := by positivity
  have sΩ : ∑ _n ∈ range ((k + 1) ^ 2), w = h ^ p := by
    rw [sum_const, card_range, nsmul_eq_mul, hw, ← mul_assoc, hN, one_mul]
  have sN : (((k + 1) ^ 2 : ℕ) : ℝ) * w = h ^ p := by
    rw [← sΩ, sum_const, card_range, nsmul_eq_mul]
  have h11 : h ^ (-1:ℝ) * h ^ (-1:ℝ) = h ^ (-2:ℝ) := by rw [← rpow_add hh]; norm_num
  have hQ : |(exRunΩ (0 : Fin (k + 1)) univ (fun _ => 0) h ((k + 1) ^ 2) p w).Q 0|
      = h ^ (-2:ℝ) * h ^ p := by
    rw [exΩ_Q hh]
    show |if (0 : Fin (k + 1)) = 0 then (((k + 1) ^ 2 : ℕ) : ℝ) * (h ^ (-2:ℝ) * w) else 0| = _
    rw [ite_eq_left rfl, abs_of_nonneg x0, ← sN]; ring
  have hB : (exRunΩ (0 : Fin (k + 1)) univ (fun _ => 0) h ((k + 1) ^ 2) p w).FBand
      = h ^ (-2:ℝ) / √(((univ : Finset (Fin (k + 1))).card : ℕ) : ℝ) * h ^ p := by
    show nrmBand univ (exRunΩ (0 : Fin (k + 1)) univ (fun _ => 0) h ((k + 1) ^ 2) p w).Q = _
    rw [exΩ_Q hh, nrmBand_single (mem_univ _) x0, ← sN]; ring
  refine ⟨h, exRunΩ (0 : Fin (k + 1)) univ (fun _ => 0) h ((k + 1) ^ 2) p w, hdef, hh, rfl, rfl, rfl,
    exΩ_all hh hh1 hN hp w0.le, exΩ_max hh w0.le, ?_, exΩ_band hh hh1 hN hp (mem_univ _) w0.le,
    ?_, fun _ => w0, sΩ, ?_, ?_, ?_, ?_, ?_⟩
  · show ∑ _n ∈ range ((k + 1) ^ 2), (0:ℝ) ≤ 1 * h ^ p
    rw [sum_const_zero]; positivity
  · show 1 * h ^ (-1:ℝ) ≤ (((univ : Finset (Fin (k + 1))).card : ℕ) : ℝ)
    rw [hcard, one_mul]
  · show nrmAll h (exRunΩ (0 : Fin (k + 1)) univ (fun _ => 0) h ((k + 1) ^ 2) p w).Q
      = h ^ (-1:ℝ) * ∑ _n ∈ range ((k + 1) ^ 2), w
    rw [exΩ_Q hh, nrmAll_single h x0, sΩ, ← h_mul_neg_two hh, ← sN]; ring
  · show _ = h ^ (-2:ℝ) * ∑ _n ∈ range ((k + 1) ^ 2), w
    rw [hQ, sΩ]
  · show _ = h ^ (-1:ℝ) * ∑ _n ∈ range ((k + 1) ^ 2), h ^ (-1:ℝ) * w
    rw [hQ, ← mul_sum, sΩ, ← mul_assoc, h11]
  · show _ = h ^ (-(3 / 2) : ℝ) * ∑ _n ∈ range ((k + 1) ^ 2), w
    rw [hB, sΩ, hcard, sqrt_rpow_neg_one hh, ← rpow_sub hh]; norm_num
  · show _ = h ^ (-2:ℝ) / √(((univ : Finset (Fin (k + 1))).card : ℕ) : ℝ)
      * ∑ _n ∈ range ((k + 1) ^ 2), w
    rw [hB, sΩ]

/-- **例の列は (Z3) を満たさない**：`Σ_nΩ_n = h^p` は、どの `K` でも、格子を細かくすると `K·h^{p+1/2}` を超える。
だから、丸めの和の仮定つきの文（`L_all` ほか）は、この列には当たらない。
**`nonvacuous_Ω` の `Σ_nΩ_n = h^p` と合わせて読む**：この文は `K·h^{p+1/2} < h^p` の不等式だけで、走りも (Z3) の欄も出ない。 -/
theorem exΩ_not_Z3 (K p : ℝ) : ∃ k0 : ℕ, ∀ k ≥ k0, ∀ h : ℝ, h = 1 / (k + 1) →
    K * h ^ (p + 1 / 2) < h ^ p := by
  obtain ⟨k0, hk0⟩ := exists_nat_gt (K ^ 2)
  refine ⟨k0, fun k hk h hdef => ?_⟩
  have hk1 : (0:ℝ) < k + 1 := by positivity
  have hh : 0 < h := by rw [hdef]; positivity
  have kk : K ^ 2 < k + 1 := by
    have : (k0:ℝ) ≤ k := by exact_mod_cast hk
    linarith
  have sq : (K * h ^ (1 / 2 : ℝ)) ^ 2 < 1 ^ 2 := by
    have e : (h ^ (1 / 2 : ℝ)) ^ 2 = h := by
      rw [← rpow_natCast (h ^ (1 / 2 : ℝ)) 2, ← rpow_mul hh.le]; norm_num
    rw [mul_pow, e, one_pow, hdef, mul_one_div, div_lt_one hk1]
    exact kk
  have lt : K * h ^ (1 / 2 : ℝ) < 1 := lt_of_pow_lt_pow_left₀ 2 zero_le_one sq
  have hp := rpow_pos_of_pos hh p
  calc K * h ^ (p + 1 / 2) = K * h ^ (1 / 2 : ℝ) * h ^ p := by rw [rpow_add hh]; ring
    _ < 1 * h ^ p := mul_lt_mul_of_pos_right lt hp
    _ = _ := one_mul _

end CrestFormal.BudgetChain

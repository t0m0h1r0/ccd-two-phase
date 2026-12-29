import Mathlib
import CrestFormal.ConvergenceChain
import CrestFormal.BudgetNow

/-! 研究 #842（成果物 3）：**段 2（収束の鎖）とつないだ、最大の箱と、界面が動かない時の帯の箱の読み**（192 の系 4）。
全部の箱の仮定（`LocalAllΩ`）に、(R4) の自分の列（最大・帯）を足し、分ごとに読む（`BudgetChain.L_max_direct_EU_Ω`・`L_band_direct_Ω`）。

**主な文は `crest_budget_direct_Ω`**（#1009）：点の写しの残りの和 `Σ_nΩ_n` に条件を置かず、右辺に残す。
- 最大の箱 `|Q_e| ≤ C h^{p_b−3/2} + C₇h^{−1}Σ_nΩ_n^∞`（(R7) の最大の列を使う時）。使わない時の丸めの項は `C₇h^{−2}Σ_nΩ_n`。
- 動かない界面の帯の箱 `F^帯 ≤ C h^{p_b−1} + (C₇/c_𝓑^{1/2})h^{−3/2}Σ_nΩ_n`。

**次数の数の条件（192 の系 4 の終わりの文）**：右辺の前の項は、`p_b = 4` で最大 2.5 次・帯 3 次、`p_b = 3.5` で最大 2 次・帯 2.5 次。
この数が全体の次数に成るのは、丸めの項も同じ大きさの時だけ：最大は `Σ_nΩ_n ≤ Ch^{p_b+1/2}`（または `Σ_nΩ_n^∞ ≤ Ch^{p_b−1/2}`）、帯は `Σ_nΩ_n ≤ Ch^{p_b+1/2}`。
- 系①：`Σ_nΩ_n ≤ C_Ω·R`・`R ≤ c_Rh^{p_b}` だけなら、最大 `h^{p_b−2}`（2 次・1.5 次）、帯 `h^{p_b−3/2}`（2.5 次・2 次）：`crest_budget_direct_R`。
- 系②：(Z3) `Σ_nΩ_n ≤ K_Ωh^{p_b+1/2}` を足すと、最大 2.5 次・2 次、帯 3 次・2.5 次：`crest_budget_direct`・`crest_budget_direct_EU`（**丸めの和の仮定つき**）。

ほかの最大の箱・帯の箱の列の仮定（`LocalMax`、(Z2) の最大・帯の列）は使わない。前の項の次数は、曲線の誤差の入力 (N3) の `q` に依らない（`p_b − 1 ≤ q` だけ使う）。
(N3) の `q = p_b − 1` は段 2 の結論から出る（`ConvergenceChain.crest_N3_now`）。
**範囲**：192 の行は 2 相の粘性が同じ時の物。界面が動く時の帯の箱の次数（192 の系 3）は、Lean に無い（紙だけ、L0）。 -/

namespace CrestFormal.ConvergenceChain

open Finset Real

/-- **段 1 と段 2 をつないだ形・分ごとに直に読む・主な文（192 の系 4）**：収束の仮定・数え `N_替 ≤ C_c h^{−κ}`・残差・つなぎ・`LocalAllΩ`
（**(Z3) の欄は無い**）の下で、
- (R4) の最大の列（今の字、`h^{−1/2}(E_n + U_n)` つき）が成れば、どの箱でも `|Q_e| ≤ C h^{p_b − 3/2} + C₇h^{−2}Σ_nΩ_n`、
  (R7) の最大の列も成れば `|Q_e| ≤ C h^{p_b − 3/2} + C₇h^{−1}Σ_nΩ_n^∞`、
- (G3) `N_帯 ≥ c_𝓑 h^{−1}`（界面が動かない時の帯の箱）と (R4) の帯の列が成れば `F^帯 ≤ C h^{p_b − 1} + (C₇/c_𝓑^{1/2})h^{−3/2}Σ_nΩ_n`。
`p_b = 5 − κ/2`。**前の項の数がそのまま次数に成るのは、`Σ_nΩ_n ≤ Ch^{p_b+1/2}` の時だけ**（頭の注）。2 相の粘性が同じ時の行。 -/
theorem crest_budget_direct_Ω (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {cB : ℝ} (hcB : 0 < cB) :
    ∃ C h0 : ℝ, 0 ≤ C ∧ 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype ι] (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalAllΩ cb Rb →
        ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * (Rb.Ξ n + (Rb.E n + Rb.U n)) + Rb.A n)) →
          (∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 3 / 2)
            + cb.C7 * R.h ^ (-2:ℝ) * ∑ n ∈ range Rb.N, Rb.Ω n)
          ∧ ((∀ n < Rb.N, ∀ e, |Rb.d7 e n| ≤ cb.C7 * Rb.h ^ (-1:ℝ) * Rb.Ωinf n) →
            ∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 3 / 2)
              + cb.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range Rb.N, Rb.Ωinf n))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
          (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
          ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
          Rb.FBand ≤ C * R.h ^ (pb - 1)
            + cb.C7 / √cB * R.h ^ (-(3 / 2) : ℝ) * ∑ n ∈ range Rb.N, Rb.Ω n) := by
  obtain ⟨sx, h0, sx0, hv, h0p, key⟩ :=
    crest_X c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  obtain ⟨C, hC⟩ : ∃ C, C = (bridge c sx l cb).withEU.C0 := ⟨_, rfl⟩
  obtain ⟨D, hD⟩ : ∃ D, D = (bridge c sx l cb).C0 := ⟨_, rfl⟩
  have C0 : 0 ≤ C := by rw [hC]; exact (BudgetChain.Consts.withEU_valid hv).C0_nonneg
  refine ⟨max (2 * C) (D / √cB + D), h0, (mul_nonneg zero_le_two C0).trans (le_max_left _ _), h0p,
    fun V ι _ _ _ R Rb H S hN hR Li hh Lo => ?_⟩
  obtain ⟨J, hh0, Xle⟩ := key V R H S hN hR hh
  have all := allBoxesΩ_of_local c hc l hl cb hcb sx0 R Rb H J Lo Li hh0 Xle
  have hpos : 0 < Rb.h := Lo.h_pos
  have pw : ∀ x : ℝ, 0 ≤ Rb.h ^ x := fun x => (rpow_pos_of_pos hpos x).le
  rw [← Li.h]
  refine ⟨fun R4 => ⟨fun e => ?_, fun R7 e => ?_⟩, fun G3 R4 => ?_⟩
  · have t := BudgetChain.L_max_direct_EU_all _ hv Rb all R4 e
    rw [← hC, Li.p] at t
    exact t.trans (add_le_add_left (mul_le_mul_of_nonneg_right (le_max_left _ _) (pw _)) _)
  · have t := BudgetChain.L_max_direct_EU_Ω _ hv Rb all R4 R7 e
    rw [← hC, Li.p] at t
    exact t.trans (add_le_add_left (mul_le_mul_of_nonneg_right (le_max_left _ _) (pw _)) _)
  · have t := BudgetChain.L_band_direct_Ω _ hv Rb all hcB G3 R4
    rw [← hD, Li.p] at t
    exact t.trans (add_le_add_left (mul_le_mul_of_nonneg_right (le_max_right _ _) (pw _)) _)

/-- **系①・残差の条件 `R ≤ c_Rh^{p_b}` だけで読んだ数（192 の系 4 の終わりの文）**：(Z3) でなく `Σ_nΩ_n ≤ C_Ω·R`（192 の 1 節の `Ω_n` の行
「どれも R の和に在る」）を仮定して、最大の箱 `|Q_e| ≤ C h^{p_b − 2}`（丸めの項は `h^{−2}Σ_nΩ_n` で読む）、動かない帯 `F^帯 ≤ C h^{p_b − 3/2}`。
どちらも丸めの項が次数を決める。`C_Ω` は走りの全称の前の数。 -/
theorem crest_budget_direct_R (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {cB : ℝ} (hcB : 0 < cB)
    {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalAllΩ cb Rb →
      ∑ n ∈ range Rb.N, Rb.Ω n ≤ CΩ * R.R →
        ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * (Rb.Ξ n + (Rb.E n + Rb.U n)) + Rb.A n)) →
          ∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 2))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
          (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
          ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
          Rb.FBand ≤ C * R.h ^ (pb - 3 / 2)) := by
  obtain ⟨C, h0, C0, h0p, key⟩ :=
    crest_budget_direct_Ω c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb hcB
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  have K0 : 0 ≤ CΩ * l.cR := mul_nonneg hCΩ hl.cR
  refine ⟨max (C + cb.C7 * (CΩ * l.cR)) (C + cb.C7 / √cB * (CΩ * l.cR)), h0, h0p,
    fun V ι _ _ _ R Rb H S hN hR Li hh Lo hΩ => ?_⟩
  have k := key V ι R Rb H S hN hR Li hh Lo
  have h1 : R.h ≤ 1 := by rw [← Li.h]; exact Lo.h_le_one
  have pw : ∀ x : ℝ, 0 ≤ R.h ^ x := fun x => (rpow_pos_of_pos H.h_pos x).le
  have hS : ∑ n ∈ range Rb.N, Rb.Ω n ≤ CΩ * l.cR * R.h ^ pb :=
    hΩ.trans (by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left hR hCΩ)
  refine ⟨fun R4 e => ?_, fun G3 R4 => ?_⟩
  · have t := (k.1 R4).1 e
    have m := mul_le_mul_of_nonneg_left (rpow_le_rpow_of_exponent_ge H.h_pos h1
      (show pb - 2 ≤ pb - 3 / 2 by linarith)) C0
    have o := BudgetChain.omega_le (a := -2) (θ := pb - 2) H.h_pos h1 hcb.C7 K0 hS (by linarith)
    have w := mul_le_mul_of_nonneg_right
      (le_max_left (C + cb.C7 * (CΩ * l.cR)) (C + cb.C7 / √cB * (CΩ * l.cR))) (pw (pb - 2))
    rw [add_mul] at w
    linarith
  · have t := k.2 G3 R4
    have m := mul_le_mul_of_nonneg_left (rpow_le_rpow_of_exponent_ge H.h_pos h1
      (show pb - 3 / 2 ≤ pb - 1 by linarith)) C0
    have o := BudgetChain.omega_le (a := -(3 / 2)) (θ := pb - 3 / 2) H.h_pos h1
      (div_nonneg hcb.C7 sB.le) K0 hS (by linarith)
    have w := mul_le_mul_of_nonneg_right
      (le_max_right (C + cb.C7 * (CΩ * l.cR)) (C + cb.C7 / √cB * (CΩ * l.cR))) (pw (pb - 3 / 2))
    rw [add_mul] at w
    linarith

/-- **系①・主：`N_替 ≤ C_c h^{−2}`（(E2) の帰結。`R ≤ Ch⁴` の時）⇒ 最大の箱 `|Q_e| ≤ C h²`、動かない帯 `F^帯 ≤ C h^{2.5}`**。(Z3) は仮定しない。 -/
theorem crest_budget_direct_R_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ} (hcB : 0 < cB)
    {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.R ≤ l.cR * R.h ^ (4:ℝ) →
      Link c l 4 R Rb → R.h ≤ h0 → LocalAllΩ cb Rb →
      ∑ n ∈ range Rb.N, Rb.Ω n ≤ CΩ * R.R →
        ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * (Rb.Ξ n + (Rb.E n + Rb.U n)) + Rb.A n)) →
          ∀ e, |Rb.Q e| ≤ C * R.h ^ (2:ℝ))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
          (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
          ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
          Rb.FBand ≤ C * R.h ^ (5 / 2 : ℝ)) := by
  have t := crest_budget_direct_R c hc hp s hs hJF hJM l hl cb hcb Cc hCc 2 4 (le_refl _)
    (by norm_num) hcB hCΩ
  rwa [show ((4:ℝ) - 2) = 2 by norm_num, show ((4:ℝ) - 3 / 2) = 5 / 2 by norm_num] at t

/-- **系①・(E2) なしの数え（`N_替 ≤ C h^{−3}`。窓の下の文で、橋 `core_of_win_noE2` を通して実の総数で当てる）⇒ 最大の箱 `|Q_e| ≤ C h^{1.5}`、動かない帯 `F^帯 ≤ C h²`**。(Z3) は仮定しない。 -/
theorem crest_budget_direct_R_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ} (hcB : 0 < cB)
    {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) →
      Link c l (7 / 2) R Rb → R.h ≤ h0 → LocalAllΩ cb Rb →
      ∑ n ∈ range Rb.N, Rb.Ω n ≤ CΩ * R.R →
        ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * (Rb.Ξ n + (Rb.E n + Rb.U n)) + Rb.A n)) →
          ∀ e, |Rb.Q e| ≤ C * R.h ^ (3 / 2 : ℝ))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
          (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
          ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
          Rb.FBand ≤ C * R.h ^ (2:ℝ)) := by
  have t := crest_budget_direct_R c hc hp s hs hJF hJM l hl cb hcb Cc hCc 3 (7 / 2) (by norm_num)
    (by norm_num) hcB hCΩ
  rwa [show ((7:ℝ) / 2 - 2) = 3 / 2 by norm_num, show ((7:ℝ) / 2 - 3 / 2) = 2 by norm_num] at t

/-- **系②・分ごとに直に読む・丸めの和の仮定つき（`LocalAll` の欄 (Z3)。主な文は `crest_budget_direct_Ω`）**：収束の仮定・数え `N_替 ≤ C_c h^{−κ}`・残差・つなぎ・`LocalAll` の下で、
(R4) の最大の列が成れば最大の箱 `|Q_e| ≤ C h^{p_b − 3/2}`、(G3) `N_帯 ≥ c_𝓑 h^{−1}`（界面が動かない時の帯の箱）と (R4) の帯の列が
成れば `F^帯 ≤ C h^{p_b − 1}`。`p_b = 5 − κ/2`。 -/
theorem crest_budget_direct (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {cB : ℝ} (hcB : 0 < cB) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalAll cb Rb →
        ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)) →
          ∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 3 / 2))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
          (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
          ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
          Rb.FBand ≤ C * R.h ^ (pb - 1)) := by
  obtain ⟨C, h0, C0, h0p, key⟩ :=
    crest_budget_direct_Ω c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb hcB
  have sB : 0 < √cB := Real.sqrt_pos.mpr hcB
  refine ⟨max (C + cb.C7 * cb.KΩ) (C + cb.C7 / √cB * cb.KΩ), h0, h0p,
    fun V ι _ _ _ R Rb H S hN hR Li hh Lo => ?_⟩
  have k := key V ι R Rb H S hN hR Li hh Lo.toLocalAllΩ
  have h1 : R.h ≤ 1 := by rw [← Li.h]; exact Lo.h_le_one
  have pw : ∀ x : ℝ, 0 ≤ R.h ^ x := fun x => (rpow_pos_of_pos H.h_pos x).le
  have hS := Lo.Z3
  rw [Li.h, Li.p] at hS
  refine ⟨fun R4 e => ?_, fun G3 R4 => ?_⟩
  · have t := (k.1 (BudgetChain.R4max_toEU hcb Lo.h_pos
      (le_trans (mul_nonneg hcb.c1.le (sq_nonneg _)) Lo.G1.1) Lo.E_nonneg Lo.U_nonneg R4)).1 e
    have o := BudgetChain.omega_le (a := -2) (θ := pb - 3 / 2) H.h_pos h1 hcb.C7 hcb.KΩ hS
      (by linarith)
    have w := mul_le_mul_of_nonneg_right
      (le_max_left (C + cb.C7 * cb.KΩ) (C + cb.C7 / √cB * cb.KΩ)) (pw (pb - 3 / 2))
    rw [add_mul] at w
    linarith
  · have t := k.2 G3 R4
    have o := BudgetChain.omega_le (a := -(3 / 2)) (θ := pb - 1) H.h_pos h1
      (div_nonneg hcb.C7 sB.le) hcb.KΩ hS (by linarith)
    have w := mul_le_mul_of_nonneg_right
      (le_max_right (C + cb.C7 * cb.KΩ) (C + cb.C7 / √cB * cb.KΩ)) (pw (pb - 1))
    rw [add_mul] at w
    linarith

/-- **系②・最大の箱・(R4) の最大の列の今の字・丸めの和の仮定つき（欄 (Z3)）**（`h^{−1/2}(E_n + U_n)` つき。192 の 2 節の表）：`|Q_e| ≤ C h^{p_b − 3/2}`。
主（κ = 2、`p_b = 4`）で 2.5 次、系（κ = 3、`p_b = 3.5`）で 2 次。 -/
theorem crest_budget_direct_EU (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts)
    (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ)
    (hκ : 2 ≤ κ) (hpb : pb = 5 - κ / 2) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalAll cb Rb →
        (∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * (Rb.Ξ n + (Rb.E n + Rb.U n)) + Rb.A n)) →
        ∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 3 / 2) := by
  obtain ⟨C, h0, -, h0p, key⟩ :=
    crest_budget_direct_Ω c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb one_pos
  refine ⟨C + cb.C7 * cb.KΩ, h0, h0p, fun V ι _ _ _ R Rb H S hN hR Li hh Lo R4 e => ?_⟩
  have t := ((key V ι R Rb H S hN hR Li hh Lo.toLocalAllΩ).1 R4).1 e
  have h1 : R.h ≤ 1 := by rw [← Li.h]; exact Lo.h_le_one
  have hS := Lo.Z3
  rw [Li.h, Li.p] at hS
  have o := BudgetChain.omega_le (a := -2) (θ := pb - 3 / 2) H.h_pos h1 hcb.C7 hcb.KΩ hS
    (by linarith)
  rw [add_mul]
  linarith

/-- **系②・主（丸めの和の仮定つき：欄 (Z3)）：`N_替 ≤ C_c h^{−2}`（(E2) の帰結）⇒ 最大の箱 `|Q_e| ≤ C h^{2.5}`、動かない界面の帯の箱 `F^帯 ≤ C h³`**。
(E2) の帰結と言えるのは、`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る。 -/
theorem crest_budget_direct_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
    (hcB : 0 < cB) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.R ≤ l.cR * R.h ^ (4:ℝ) →
      Link c l 4 R Rb → R.h ≤ h0 → LocalAll cb Rb →
        ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)) →
          ∀ e, |Rb.Q e| ≤ C * R.h ^ ((4:ℝ) - 3 / 2))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
          (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
          ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
          Rb.FBand ≤ C * R.h ^ ((4:ℝ) - 1)) :=
  crest_budget_direct c hc hp s hs hJF hJM l hl cb hcb Cc hCc 2 4 (le_refl _) (by norm_num) hcB

/-- **系②・(E2) なしの数え（丸めの和の仮定つき：欄 (Z3)。数えは橋 `core_of_win_noE2` を通して実の総数で当てる）：`N_替 ≤ C h^{−3}` ⇒ 最大の箱 `|Q_e| ≤ C h²`、動かない界面の帯の箱 `F^帯 ≤ C h^{2.5}`**。 -/
theorem crest_budget_direct_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
    (hcB : 0 < cB) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) →
      Link c l (7 / 2) R Rb → R.h ≤ h0 → LocalAll cb Rb →
        ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
          + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)) →
          ∀ e, |Rb.Q e| ≤ C * R.h ^ ((7 / 2 : ℝ) - 3 / 2))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
          (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
          ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
          Rb.FBand ≤ C * R.h ^ ((7 / 2 : ℝ) - 1)) :=
  crest_budget_direct c hc hp s hs hJF hJM l hl cb hcb Cc hCc 3 (7 / 2) (by norm_num)
    (by norm_num) hcB

end CrestFormal.ConvergenceChain

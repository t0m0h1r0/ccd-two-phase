import Mathlib
import CrestFormal.ConvergenceChain
import CrestFormal.BudgetNow

/-! 研究 #842（成果物 3）：**段 2（収束の鎖）とつないだ、最大の箱と、界面が動かない時の帯の箱の読み**（192 の系 4）。
全部の箱の仮定（`LocalAll`）に、(R4) の自分の列（最大・帯）を足し、分ごとに読む（`BudgetChain.L_max_direct`・`L_band_direct`）。
最大の列の今の字（`h^{−1/2}(E_n + U_n)` つき）の形は `crest_budget_direct_EU`。
ほかの最大の箱・帯の箱の列の仮定（`LocalMax`、(Z2)(Z3) の最大・帯の列）は使わない。

次数は、曲線の誤差の入力 (N3) の `q` に依らず（`p_b − 1 ≤ q` だけ使う）、今の仮定で最大の箱 2.5 次・2 次、動かない帯 3 次・2.5 次。
(N3) の `q = p_b − 1` は段 2 の結論から出る（`ConvergenceChain.crest_N3_now`）。 -/

namespace CrestFormal.ConvergenceChain

open Finset Real

/-- **段 1 と段 2 をつないだ形・分ごとに直に読む**：収束の仮定・数え `N_替 ≤ C_c h^{−κ}`・残差・つなぎ・`LocalAll` の下で、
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
  obtain ⟨sx, h0, sx0, hv, h0p, key⟩ :=
    crest_X c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  obtain ⟨C, hC⟩ : ∃ C, C = (bridge c sx l cb).C := ⟨_, rfl⟩
  refine ⟨max (2 * C) (C / √cB + C), h0, h0p, fun V ι _ _ _ R Rb H S hN hR Li hh Lo => ?_⟩
  obtain ⟨J, hh0, Xle⟩ := key V R H S hN hR hh
  have all := allBoxes_of_local c hc l hl cb hcb sx0 R Rb H J Lo Li hh0 Xle
  have eh : Rb.h = R.h := Li.h
  have hpos : 0 < Rb.h := Lo.h_pos
  have pw : ∀ x : ℝ, 0 ≤ Rb.h ^ x := fun x => (rpow_pos_of_pos hpos x).le
  rw [← eh]
  refine ⟨fun R4 e => ?_, fun G3 R4 => ?_⟩
  · have t := BudgetChain.L_max_direct _ hv Rb all R4 e
    rw [← hC, Li.p] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (pw _))
  · have t := BudgetChain.L_band_direct _ hv Rb all hcB G3 R4
    rw [← hC, Li.p] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (pw _))

/-- **同・最大の箱・(R4) の最大の列の今の字**（`h^{−1/2}(E_n + U_n)` つき。192 の 2 節の表）：`|Q_e| ≤ C h^{p_b − 3/2}`。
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
  obtain ⟨sx, h0, sx0, hv, h0p, key⟩ :=
    crest_X c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  refine ⟨2 * (bridge c sx l cb).withEU.C, h0, h0p,
    fun V ι _ _ _ R Rb H S hN hR Li hh Lo R4 e => ?_⟩
  obtain ⟨J, hh0, Xle⟩ := key V R H S hN hR hh
  have all := allBoxes_of_local c hc l hl cb hcb sx0 R Rb H J Lo Li hh0 Xle
  have t := BudgetChain.L_max_direct_EU _ hv Rb all R4 e
  rwa [Li.p, Li.h] at t

/-- **系 1（主）：`N_替 ≤ C_c h^{−2}`（(E2) の帰結）⇒ 最大の箱 `|Q_e| ≤ C h^{2.5}`、動かない界面の帯の箱 `F^帯 ≤ C h³`**。
(E2) の帰結と言えるのは、`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。当てる時は、先に選んだ上界の数と読む（窓つきの形：`convergence_win_E2`）。 -/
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

/-- **系 2：条件なし（`N_替 ≤ C h^{−3}`）⇒ 最大の箱 `|Q_e| ≤ C h²`、動かない界面の帯の箱 `F^帯 ≤ C h^{2.5}`**。 -/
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

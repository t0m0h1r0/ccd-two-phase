import Mathlib
import CrestFormal.ConvergenceChain
import CrestFormal.BudgetNow

/-! 研究 #842（成果物 3）：**段 2（収束の鎖）とつないだ、最大の箱と、界面が動かない時の帯の箱の読み**。
`ConvergenceChain.crest_budget` の全部の箱の結論 `F ≤ C h^{p_b−1/2}` に、`BudgetChain.max_of_all`・`band_of_all_G3`
（192 の 1 節の定めだけから出る 2 つの不等式。B #842 8088600351 の導き）を当てる。
最大の箱・帯の箱の列の仮定（`LocalMax`、(R)(Z) の帯の列、(G4)）は使わない。

`ConvergenceChain.crest_budget`・`crest_budget_E2`・`crest_budget_noE2` の**最大の箱の結論（`h^{p_b−1}`：3 次・2.5 次）は、
`LocalMax`（(Z2) の最大の列 `Σ_n J_n^∞ ≤ K_J h^{p_b}`）を仮定した文**で、その列は今の入力からは出ない（192 の 9 節）。
今の入力から出る形は、ここの `crest_budget_direct`（2.5 次・2 次）。 -/

namespace CrestFormal.ConvergenceChain

open Finset Real

/-- **段 1 と段 2 をつないだ形・全部の箱の仮定だけから**：`crest_budget` と同じ仮定（収束の仮定・数え `N_替 ≤ C_c h^{−κ}`・
残差・つなぎ・`LocalAll`）の下で、最大の箱 `|Q_e| ≤ C h^{p_b − 3/2}`、
(G3) `N_帯 ≥ c_𝓑 h^{−1}` が成る時（界面が動かない時の帯の箱）`F^帯 ≤ C h^{p_b − 1}`。`p_b = 5 − κ/2`。 -/
theorem crest_budget_direct (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {cB : ℝ} (hcB : 0 < cB) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalAll cb Rb →
        (∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 3 / 2))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) → Rb.FBand ≤ C * R.h ^ (pb - 1)) := by
  obtain ⟨C, h0, h0p, key⟩ := crest_budget c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  refine ⟨max C (C / √cB), h0, h0p, fun V ι _ _ _ R Rb H S hN hR Li hh Lo => ?_⟩
  have F := (key V ι R Rb H S hN hR Li hh).1 Lo
  have eh : Rb.h = R.h := Li.h
  have hpos : 0 < Rb.h := Lo.h_pos
  rw [← eh] at F ⊢
  have pw : ∀ x : ℝ, 0 ≤ Rb.h ^ x := fun x => (rpow_pos_of_pos hpos x).le
  refine ⟨fun e => ?_, fun G3 => ?_⟩
  · have t := BudgetChain.max_of_all Rb hpos F e
    rw [show pb - 1 / 2 - 1 = pb - 3 / 2 by ring] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (pw _))
  · have t := BudgetChain.band_of_all_G3 Rb hpos hcB G3 F
    rw [show pb - 1 / 2 - 1 / 2 = pb - 1 by ring] at t
    exact t.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (pw _))

/-- **系 1（主）：`N_替 ≤ C_c h^{−2}`（(E2) の帰結）⇒ 最大の箱 `|Q_e| ≤ C h^{2.5}`、動かない界面の帯の箱 `F^帯 ≤ C h³`**。 -/
theorem crest_budget_direct_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts)
    (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
    (hcB : 0 < cB) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.R ≤ l.cR * R.h ^ (4:ℝ) →
      Link c l 4 R Rb → R.h ≤ h0 → LocalAll cb Rb →
        (∀ e, |Rb.Q e| ≤ C * R.h ^ ((4:ℝ) - 3 / 2))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) → Rb.FBand ≤ C * R.h ^ ((4:ℝ) - 1)) :=
  crest_budget_direct c hc hp s hs hJF hJM l hl cb hcb Cc hCc 2 4 (le_refl _) (by norm_num) hcB

/-- **系 2：条件なし（`N_替 ≤ C h^{−3}`）⇒ 最大の箱 `|Q_e| ≤ C h²`、動かない界面の帯の箱 `F^帯 ≤ C h^{2.5}`**。 -/
theorem crest_budget_direct_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts)
    (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
    (hcB : 0 < cB) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) →
      Link c l (7 / 2) R Rb → R.h ≤ h0 → LocalAll cb Rb →
        (∀ e, |Rb.Q e| ≤ C * R.h ^ ((7 / 2 : ℝ) - 3 / 2))
        ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) → Rb.FBand ≤ C * R.h ^ ((7 / 2 : ℝ) - 1)) :=
  crest_budget_direct c hc hp s hs hJF hJM l hl cb hcb Cc hCc 3 (7 / 2) (by norm_num)
    (by norm_num) hcB

end CrestFormal.ConvergenceChain

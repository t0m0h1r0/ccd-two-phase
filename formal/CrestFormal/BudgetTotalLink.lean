import Mathlib
import CrestFormal.ConvergenceChain
import CrestFormal.BudgetTotal

/-! 研究 #842（成果物 3）：**段 2（収束の鎖）とつないだ、全運動量の欠け `S(T)`**（192 の 10 節）。

**主な文は `crest_total_Ω`**（#1009）：収束の仮定（`Core`・`SwRow`）と数え `N_替 ≤ C_ch^{−κ}`、10 節の表の 7 行、(Z1)、(Z2) の出どころの分け
⇒ `S(T) ≤ Ch^{p_b} + (C₇/a_min)·max_αΣ_nΩ_n^α`（`p_b = 5 − κ/2`）。点の写しの残りの和 `Σ_nΩ_n` に条件を置かず、右辺に残す。
系①`Σ_nΩ_n ≤ C_Ω·R` だけなら `S(T) ≤ Ch^{p_b}`（`crest_total_R`）。系②`crest_total`・`crest_total_E2`・`crest_total_noE2` は、欄 (Z3) を仮定する
**丸めの和の仮定つき**の形（次数は①と同じで、(Z3) は余分に強い）。192 の行は 2 相の粘性が同じ時の物。
(E2) の帰結 `N_替 ≤ C_ch^{−2}` で 4 次、(E2) なし（`N_替 ≤ Ch^{−3}`）で 3.5 次。
どちらの数えも紙では帰納の窓の下の文で、橋 `core_of_win_E2`・`core_of_win_noE2` を通して実の総数で当てる。
(E2) の帰結と言えるのは、`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る。
(N1)(N2) と、曲線の誤差 `‖ξ_{θ,n}‖_{H¹}` の大きさは、段 2 の結論から出す（仮定に置かない）。
**1 歩ごとには抑えられない 2 つの分**（192 の 1・9 節）は、和だけを仮定する：曲線の誤差 `Ξ_n` の中の `G_n`（`Σ_nτG_n ≤ K_Gh^{p_b−1}`）と、
残りの隙間の中の標本の点の食い違いの分 `Cβ_n^Θ`（`Σ_n ≤ K_βh^{p_b}`）。

**Lean が確かめるのは鎖だけ**。項ごとの上界は名前つきの仮定で、今の CREST がそれを満たす事は Lean の外。
定理 L の (R4) の全部の箱の列（`LocalAll`・`AllBoxes`）は使わない。 -/

namespace CrestFormal.ConvergenceChain

open Finset Real
open scoped InnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- **段 1 の共通の仮定のうち、収束の入力 (N1)(N2) のほか**（`BudgetChain.Base` から `N1`・`N2E`・`N2U` を除いた欄）。
**1 箱・全部の箱の列 (R1)〜(R7) は入っていない**（`LocalAll` は (R4) の全部の箱の列を含むので、ここでは使わない）。 -/
structure LocalBase {ι : Type*} (cb : BudgetChain.Consts) (Rb : BudgetChain.Run ι) : Prop where
  h_pos : 0 < Rb.h
  h_le_one : Rb.h ≤ 1
  p_range : 3 ≤ Rb.p ∧ Rb.p ≤ 9 / 2
  G1 : cb.c1 * Rb.h ^ 2 ≤ Rb.τ ∧ Rb.τ ≤ cb.c2 * Rb.h ^ 2
  horizon : Rb.N * Rb.τ ≤ cb.T
  E_nonneg : ∀ n, 0 ≤ Rb.E n
  U_nonneg : ∀ n, 0 ≤ Rb.U n
  P1 : ∀ e, ∀ n < Rb.N,
    Rb.defect e n = Rb.d1 e n + Rb.d2 e n + Rb.d3 e n + Rb.d4 e n + Rb.d5 e n + Rb.d6 e n + Rb.d7 e n

/-- **1 つの相の、全運動量の仮定**（(N1)(N2) と曲線の誤差の大きさは入っていない。**丸めの和の仮定 (Z3) も入っていない**）。 -/
structure TotalLinkΩ {ι : Type*} [Fintype ι] (c : Consts) (l : LinkConsts) (cb : BudgetChain.Consts)
    (Kt Cx CΞ : ℝ) (g : BudgetChain.GapConsts) (am pb : ℝ) (R : Run V) (Rb : BudgetChain.Run ι)
    (t : ℕ → ℝ) (G : BudgetChain.GapRun) (a : ℝ) : Prop where
  /-- 段 1 と段 2 の量のつなぎ -/
  link : Link c l pb R Rb
  /-- 段 1 の共通の仮定（(N1)(N2) のほか） -/
  base : LocalBase cb Rb
  /-- 10 節の表の 7 行（(R4) は曲線の誤差の項を `‖ξ_θ‖_{H¹}` と `G_n` で読む形） -/
  rows : BudgetChain.TotalRows cb Cx Rb t G.Ξ G.Gn
  /-- (P2) -/
  P2 : ∀ n < Rb.N, ∑ e, Rb.M e n = 0
  /-- `ρ_α > 0` -/
  ρ_pos : 0 < Rb.ρ
  /-- 相の面積 `|Ω_α| ≥ a_min` -/
  area : am ≤ a
  /-- **(Z1)** 法線 -/
  Z1 : ∑ n ∈ range Rb.N, Rb.s n ≤ cb.Ks * Rb.h ^ (Rb.p - 1 / 2)
  /-- **(Z1)** 接線 -/
  Z1t : ∑ n ∈ range Rb.N, t n ≤ Kt * Rb.h ^ (Rb.p - 1 / 2)
  /-- **(Z2)** 全部の列の 1 歩の分け（`BudgetChain.Z2AllParts.parts`）：止めた残り・3′ の式・`ξ` の項・標本の反復の残り・
  標本の点の食い違いの分 `Cβ_n^Θ`（187 の (ω4)） -/
  gap : ∀ n < Rb.N, Rb.J n ≤ g.Cρ * G.ρ n
      + g.C3p * Rb.τ * Rb.h ^ (1 / 2 : ℝ) * (Rb.h ^ (9 / 2 : ℝ) + Rb.A n) + g.cξ * Rb.τ * G.Ξ n + G.ω n
      + G.β n
  /-- 像の曲線の標本の反復の残りの和（`Σ_nC‖ω_n^Γ‖ ≤ CR`、`R ≤ c_Rh^{p_b}` の内） -/
  ω_sum : ∑ n ∈ range Rb.N, G.ω n ≤ g.Kω * Rb.h ^ Rb.p
  /-- 標本の点の食い違いの分の和（187 の結論と `R ≤ Ch^{p_b}` から：192 の 9 節の (Z2) 全部の行。1 歩ごとの限りではない） -/
  β_sum : ∑ n ∈ range Rb.N, G.β n ≤ g.Kβ * Rb.h ^ Rb.p
  /-- 曲線の誤差の、1 歩ごとには抑えられない分の和（192 の 1 節の `G_n` の行。`p ≤ 4` で `Ch^{p−1/2}`、この内） -/
  G_sum : ∑ n ∈ range Rb.N, Rb.τ * G.Gn n ≤ g.KG * Rb.h ^ (Rb.p - 1)
  /-- 停止の線：標本の上の残りの歩の和は `K_ρh⁴`。`ρ` は**測った**隙間で、測りの反復の残りは線の外（受け先は `ω`） -/
  stop : ∑ n ∈ range Rb.N, G.ρ n ≤ g.Kρ * Rb.h ^ (4:ℝ)
  /-- 曲線の誤差：`‖ξ_{θ,n}‖_{H¹} ≤ C_Ξ(max_{k≤n}𝓔_k + X)`（187 の 5 節の (2.5)：
  `C_ξ(γ^{−1/2}𝓔_n + max_{k<n}𝓔_k + τ² + S_σ + h⁵ + max θ_k²)`。`S_σ ≤ CR` は X の内） -/
  curve : ∀ n < R.N, G.Ξ n ≤ CΞ * (R.Edm n + R.X c.p)

/-- **同・丸めの和の仮定つき**：`TotalLinkΩ` に (Z3) `Σ_nΩ_n ≤ K_Ωh^{p+1/2}` を足した前の形。 -/
structure TotalLink {ι : Type*} [Fintype ι] (c : Consts) (l : LinkConsts) (cb : BudgetChain.Consts)
    (Kt Cx CΞ : ℝ) (g : BudgetChain.GapConsts) (am pb : ℝ) (R : Run V) (Rb : BudgetChain.Run ι)
    (t : ℕ → ℝ) (G : BudgetChain.GapRun) (a : ℝ) : Prop
    extends TotalLinkΩ c l cb Kt Cx CΞ g am pb R Rb t G a where
  /-- **(Z3)** 全部の箱 -/
  Z3 : ∑ n ∈ range Rb.N, Rb.Ω n ≤ cb.KΩ * Rb.h ^ (Rb.p + 1 / 2)

/-- **段 2 の結論から段 1 の入力を出す**（`crest_budget` と同じ仮定）：収束の仮定（`Core`・`SwRow`）＋数え
`N_替 ≤ C_c h^{−κ}`（κ ≥ 2）＋残差 `R ≤ c_R h^{p_b}` ＋つなぎ（`Link`）⇒ `BudgetChain.Base`（(N1)(N2) つき）と、
`max_{k≤n}𝓔_k + X ≤ (K+1)·sx·h^{p_b}`（曲線の誤差 `‖ξ_{θ,n}‖_{H¹}` を受ける形）。`sx`・`h₀` は走りの全称の前。 -/
theorem crest_inputs (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) :
    ∃ sx h0 : ℝ, 0 ≤ sx ∧ 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalBase cb Rb →
        (bridge c sx l cb).Valid ∧ BudgetChain.Base (bridge c sx l cb) Rb
        ∧ ∀ n ≤ R.N, R.Edm n + R.X c.p ≤ (c.K + 1) * sx * R.h ^ pb := by
  refine ⟨(1 + √Cc) * (1 + c.c2 ^ 2 + l.cR), c.h0, ?_, Consts.h0_pos hc,
    fun V ι _ _ R Rb H S hN hR Li hh Lo => ?_⟩
  · have := hl.cR
    positivity
  have h1 : R.h ≤ 1 := hh.trans Consts.h0_le_one
  have hhp := H.h_pos
  have J := JRow_of_SwRow hc hp hs hJF hJM H h1 S
  have sC := Real.sqrt_nonneg Cc
  have cR0 := hl.cR
  have sx0 : 0 ≤ (1 + √Cc) * (1 + c.c2 ^ 2 + l.cR) :=
    mul_nonneg (by linarith) (by nlinarith [sq_nonneg c.c2])
  have Xle : R.X c.p ≤ (1 + √Cc) * (1 + c.c2 ^ 2 + l.cR) * R.h ^ pb := by
    have x := X_le_count hp H h1 hCc hκ hpb hN
    have τ0 := τ_nonneg hc H
    have h4 : R.h ^ (4:ℝ) ≤ R.h ^ pb :=
      rpow_le_rpow_of_exponent_ge hhp h1 (by rw [hpb]; linarith)
    have e4 : R.h ^ (4:ℝ) = R.h ^ 4 := by rw [← rpow_natCast R.h 4]; norm_num
    have τ2 : R.τ ^ 2 ≤ c.c2 ^ 2 * R.h ^ pb := by
      calc R.τ ^ 2 ≤ (c.c2 * R.h ^ 2) ^ 2 := pow_le_pow_left₀ τ0 H.S_hi 2
        _ = c.c2 ^ 2 * R.h ^ (4:ℝ) := by rw [e4]; ring
        _ ≤ _ := mul_le_mul_of_nonneg_left h4 (sq_nonneg _)
    have inner : R.h ^ pb + R.τ ^ 2 + R.R ≤ (1 + c.c2 ^ 2 + l.cR) * R.h ^ pb := by
      have e : (1 + c.c2 ^ 2 + l.cR) * R.h ^ pb
          = R.h ^ pb + c.c2 ^ 2 * R.h ^ pb + l.cR * R.h ^ pb := by ring
      rw [e]; linarith
    calc R.X c.p ≤ (1 + √Cc) * (R.h ^ pb + R.τ ^ 2 + R.R) := x
      _ ≤ (1 + √Cc) * ((1 + c.c2 ^ 2 + l.cR) * R.h ^ pb) :=
          mul_le_mul_of_nonneg_left inner (by linarith)
      _ = _ := by ring
  obtain ⟨hv, N1, N2E, N2U⟩ := link_inputs c hc l hl cb hcb sx0 R Rb H J Li hh Xle
  refine ⟨hv,
    { h_pos := Lo.h_pos, h_le_one := Lo.h_le_one, p_range := Lo.p_range, G1 := Lo.G1,
      horizon := Lo.horizon, E_nonneg := Lo.E_nonneg, U_nonneg := Lo.U_nonneg, P1 := Lo.P1,
      N1 := N1, N2E := N2E, N2U := N2U }, fun n hn => ?_⟩
  have K0 := Consts.K_nonneg hc
  have b : R.Edm n ≤ c.K * R.X c.p := partialSups_le _ _ _ fun k hk =>
    (convergence_run c hc R H J hh).1 k (hk.trans hn)
  calc R.Edm n + R.X c.p ≤ (c.K + 1) * R.X c.p := by linarith
    _ ≤ (c.K + 1) * ((1 + √Cc) * (1 + c.c2 ^ 2 + l.cR) * R.h ^ pb) :=
        mul_le_mul_of_nonneg_left Xle (by linarith)
    _ = _ := by ring

/-- **全運動量の欠けを段 2 とつないだ形・主な文（192 の 10 節・0 節の 2 つめの表）**：
`S(T) ≤ C h^{p_b} + (C₇/a_min)·max_αΣ_nΩ_n^α`（`p_b = 5 − κ/2`）。点の写しの残りの和に条件を置かず、右辺に残す。
`C`・`h₀` は、相・箱の型と走りの全称の前。2 相の粘性が同じ時の行。 -/
theorem crest_total_Ω (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Cx CΞ : ℝ} (hCx : 0 ≤ Cx) (hCΞ : 0 ≤ CΞ) {g : BudgetChain.GapConsts} (hg : g.Valid)
    {am : ℝ} (ham : 0 < am) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V P ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype P] [Nonempty P] [Fintype ι] (R : Run V) (Rb : P → BudgetChain.Run ι)
      (t : P → ℕ → ℝ) (G : P → BudgetChain.GapRun) (a : P → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      R.h ≤ h0 → (∀ α, TotalLinkΩ c l cb Kt Cx CΞ g am pb R (Rb α) (t α) (G α) (a α)) →
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ pb + cb.C7 / am * BudgetChain.Ωmax Rb := by
  obtain ⟨sx, h0, sx0, h0p, key⟩ :=
    crest_inputs c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  have K0 := Consts.K_nonneg hc
  have KΞ0 : 0 ≤ CΞ * ((c.K + 1) * sx) :=
    mul_nonneg hCΞ (mul_nonneg (by linarith) sx0)
  obtain ⟨g', hg'⟩ : ∃ g' : BudgetChain.GapConsts, g' = { g with KΞ := CΞ * ((c.K + 1) * sx) } :=
    ⟨_, rfl⟩
  have gv : g'.Valid := by
    rw [hg']
    exact ⟨hg.Ce, hg.Cξ, hg.Cs, hg.Cρ, hg.C3p, hg.cξ, hg.Kρ, KΞ0, hg.LΛ, hg.Kω, hg.Kβ, hg.KG⟩
  refine ⟨(bridge c sx l cb).CS0 Kt (g'.KJall (bridge c sx l cb)) Cx g'.KΞ g'.KG / am, h0, h0p,
    fun V P ι _ _ _ _ _ R Rb t G a H S hN hR hh W => ?_⟩
  have per : ∀ α, (Rb α).Stot
      ≤ (bridge c sx l cb).CS0 Kt (g'.KJall (bridge c sx l cb)) Cx g'.KΞ g'.KG * R.h ^ pb
        + cb.C7 * BudgetChain.Ωmax Rb := by
    intro α
    have w := W α
    obtain ⟨hv, B, big⟩ := key V ι R (Rb α) H S hN hR w.link hh w.base
    have slope : ∀ n < (Rb α).N, (G α).Ξ n ≤ g'.KΞ * (Rb α).h ^ (Rb α).p := by
      intro n hn
      rw [w.link.N] at hn
      rw [w.link.h, w.link.p, hg']
      calc (G α).Ξ n ≤ CΞ * (R.Edm n + R.X c.p) := w.curve n hn
        _ ≤ CΞ * ((c.K + 1) * sx * R.h ^ pb) := mul_le_mul_of_nonneg_left (big n hn.le) hCΞ
        _ = _ := by ring
    have parts : BudgetChain.Z2AllParts g' (Rb α) (G α) := by
      refine ⟨?_, ?_, ?_, ?_, slope, ?_⟩
      · rw [hg']; exact w.gap
      · rw [hg']; exact w.ω_sum
      · rw [hg']; exact w.β_sum
      · rw [hg']; exact w.stop
      · rw [w.link.p, hpb]; linarith
    have r : (Rb α).Stot
        ≤ (bridge c sx l cb).CS0 Kt (g'.KJall (bridge c sx l cb)) Cx g'.KΞ g'.KG * (Rb α).h ^ (Rb α).p
          + cb.C7 * ∑ n ∈ range (Rb α).N, (Rb α).Ω n :=
      BudgetChain.total_order_Ω hv hKt hCx gv.KΞ B
        ⟨w.rows.S1, w.rows.S2, w.rows.S3, w.rows.S4, w.rows.S5, w.rows.S6, w.rows.S7⟩ w.Z1 w.Z1t
        (BudgetChain.Z2all_of_parts hv gv B parts) slope
        (by rw [hg']; exact w.G_sum)
    have o := mul_le_mul_of_nonneg_left (BudgetChain.le_Ωmax Rb α) hcb.C7
    rw [w.link.h, w.link.p] at r
    linarith
  have r := BudgetChain.totalDefect_le Rb a ham (fun α => (W α).area)
    (fun α => (W α).base.h_pos) (fun α => (W α).ρ_pos) (fun α => (W α).P2) per
  exact r.trans (le_of_eq (by ring))

/-- **系①・全運動量（残差の条件 `R ≤ c_Rh^{p_b}` だけで読んだ数）**：(Z3) でなく `Σ_nΩ_n ≤ C_Ω·R` を仮定して `S(T) ≤ C h^{p_b}`。
`C_Ω` は走りの全称の前の数。 -/
theorem crest_total_R (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Cx CΞ : ℝ} (hCx : 0 ≤ Cx) (hCΞ : 0 ≤ CΞ) {g : BudgetChain.GapConsts} (hg : g.Valid)
    {am : ℝ} (ham : 0 < am) {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V P ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype P] [Nonempty P] [Fintype ι] (R : Run V) (Rb : P → BudgetChain.Run ι)
      (t : P → ℕ → ℝ) (G : P → BudgetChain.GapRun) (a : P → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      R.h ≤ h0 → (∀ α, TotalLinkΩ c l cb Kt Cx CΞ g am pb R (Rb α) (t α) (G α) (a α)) →
      (∀ α, ∑ n ∈ range (Rb α).N, (Rb α).Ω n ≤ CΩ * R.R) →
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ pb := by
  obtain ⟨C, h0, h0p, key⟩ := crest_total_Ω c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb hKt
    hCx hCΞ hg ham
  refine ⟨C + cb.C7 / am * (CΩ * l.cR), h0, h0p,
    fun V P ι _ _ _ _ _ R Rb t G a H S hN hR hh W hΩ => ?_⟩
  have r := key V P ι R Rb t G a H S hN hR hh W
  have o := mul_le_mul_of_nonneg_left
    (BudgetChain.Ωmax_le fun α => (hΩ α).trans (mul_le_mul_of_nonneg_left hR hCΩ))
    (div_nonneg hcb.C7 ham.le)
  rw [add_mul]
  linarith

/-- **系①・主：`N_替 ≤ C_ch^{−2}`（(E2) の帰結。`R ≤ Ch⁴` の時）⇒ `S(T) ≤ Ch⁴`**。(Z3) は仮定しない。 -/
theorem crest_total_R_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Cx CΞ : ℝ} (hCx : 0 ≤ Cx) (hCΞ : 0 ≤ CΞ) {g : BudgetChain.GapConsts} (hg : g.Valid)
    {am : ℝ} (ham : 0 < am) {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V P ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype P] [Nonempty P] [Fintype ι] (R : Run V) (Rb : P → BudgetChain.Run ι)
      (t : P → ℕ → ℝ) (G : P → BudgetChain.GapRun) (a : P → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.R ≤ l.cR * R.h ^ (4:ℝ) →
      R.h ≤ h0 → (∀ α, TotalLinkΩ c l cb Kt Cx CΞ g am 4 R (Rb α) (t α) (G α) (a α)) →
      (∀ α, ∑ n ∈ range (Rb α).N, (Rb α).Ω n ≤ CΩ * R.R) →
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ (4:ℝ) := by
  exact crest_total_R c hc hp s hs hJF hJM l hl cb hcb Cc hCc 2 4 (le_refl _) (by norm_num) hKt hCx
    hCΞ hg ham hCΩ

/-- **系①・(E2) なしの数え（`N_替 ≤ Ch^{−3}`。窓の下の文で、橋 `core_of_win_noE2` を通して実の総数で当てる）⇒ `S(T) ≤ Ch^{3.5}`**。(Z3) は仮定しない。 -/
theorem crest_total_R_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Cx CΞ : ℝ} (hCx : 0 ≤ Cx) (hCΞ : 0 ≤ CΞ) {g : BudgetChain.GapConsts} (hg : g.Valid)
    {am : ℝ} (ham : 0 < am) {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V P ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype P] [Nonempty P] [Fintype ι] (R : Run V) (Rb : P → BudgetChain.Run ι)
      (t : P → ℕ → ℝ) (G : P → BudgetChain.GapRun) (a : P → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) →
      R.h ≤ h0 → (∀ α, TotalLinkΩ c l cb Kt Cx CΞ g am (7 / 2) R (Rb α) (t α) (G α) (a α)) →
      (∀ α, ∑ n ∈ range (Rb α).N, (Rb α).Ω n ≤ CΩ * R.R) →
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ (7 / 2 : ℝ) := by
  exact crest_total_R c hc hp s hs hJF hJM l hl cb hcb Cc hCc 3 (7 / 2) (by norm_num) (by norm_num)
    hKt hCx hCΞ hg ham hCΩ

/-- **系②・全運動量の欠けを段 2 とつないだ形・丸めの和の仮定つき（`TotalLink` の欄 (Z3)。主な文は `crest_total_Ω`）**：`S(T) ≤ C h^{p_b}`（`p_b = 5 − κ/2`）。 -/
theorem crest_total (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Cx CΞ : ℝ} (hCx : 0 ≤ Cx) (hCΞ : 0 ≤ CΞ) {g : BudgetChain.GapConsts} (hg : g.Valid)
    {am : ℝ} (ham : 0 < am) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V P ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype P] [Nonempty P] [Fintype ι] (R : Run V) (Rb : P → BudgetChain.Run ι)
      (t : P → ℕ → ℝ) (G : P → BudgetChain.GapRun) (a : P → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      R.h ≤ h0 → (∀ α, TotalLink c l cb Kt Cx CΞ g am pb R (Rb α) (t α) (G α) (a α)) →
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ pb := by
  obtain ⟨C, h0, h0p, key⟩ := crest_total_Ω c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb hKt
    hCx hCΞ hg ham
  refine ⟨C + cb.C7 / am * cb.KΩ, h0, h0p,
    fun V P ι _ _ _ _ _ R Rb t G a H S hN hR hh W => ?_⟩
  have r := key V P ι R Rb t G a H S hN hR hh fun α => (W α).toTotalLinkΩ
  have o := mul_le_mul_of_nonneg_left
    (BudgetChain.Ωmax_le (R := Rb) (b := cb.KΩ * R.h ^ pb) fun α => by
      have w := W α
      have z := w.Z3
      have h1 := w.base.h_le_one
      rw [w.link.h] at h1
      rw [w.link.h, w.link.p] at z
      exact z.trans (mul_le_mul_of_nonneg_left
        (rpow_le_rpow_of_exponent_ge H.h_pos h1 (by linarith)) hcb.KΩ))
    (div_nonneg hcb.C7 ham.le)
  rw [add_mul]
  linarith

/-- **系②・主（丸めの和の仮定つき：欄 (Z3)）：`N_替 ≤ C_ch^{−2}`（(E2) の帰結。`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る）⇒ `S(T) ≤ Ch⁴`**。 -/
theorem crest_total_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc)
    {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Cx CΞ : ℝ} (hCx : 0 ≤ Cx) (hCΞ : 0 ≤ CΞ) {g : BudgetChain.GapConsts} (hg : g.Valid)
    {am : ℝ} (ham : 0 < am) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V P ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype P] [Nonempty P] [Fintype ι] (R : Run V) (Rb : P → BudgetChain.Run ι)
      (t : P → ℕ → ℝ) (G : P → BudgetChain.GapRun) (a : P → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.R ≤ l.cR * R.h ^ (4:ℝ) →
      R.h ≤ h0 → (∀ α, TotalLink c l cb Kt Cx CΞ g am 4 R (Rb α) (t α) (G α) (a α)) →
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ (4:ℝ) :=
  crest_total c hc hp s hs hJF hJM l hl cb hcb Cc hCc 2 4 (le_refl _) (by norm_num) hKt hCx hCΞ
    hg ham

/-- **系②・(E2) なしの数え（丸めの和の仮定つき：欄 (Z3)。数えは橋 `core_of_win_noE2` を通して実の総数で当てる）：`N_替 ≤ Ch^{−3}` ⇒ `S(T) ≤ Ch^{3.5}`**。 -/
theorem crest_total_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc)
    {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Cx CΞ : ℝ} (hCx : 0 ≤ Cx) (hCΞ : 0 ≤ CΞ) {g : BudgetChain.GapConsts} (hg : g.Valid)
    {am : ℝ} (ham : 0 < am) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V P ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype P] [Nonempty P] [Fintype ι] (R : Run V) (Rb : P → BudgetChain.Run ι)
      (t : P → ℕ → ℝ) (G : P → BudgetChain.GapRun) (a : P → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) →
      R.h ≤ h0 → (∀ α, TotalLink c l cb Kt Cx CΞ g am (7 / 2) R (Rb α) (t α) (G α) (a α)) →
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ (7 / 2 : ℝ) :=
  crest_total c hc hp s hs hJF hJM l hl cb hcb Cc hCc 3 (7 / 2) (by norm_num) (by norm_num) hKt
    hCx hCΞ hg ham

end CrestFormal.ConvergenceChain

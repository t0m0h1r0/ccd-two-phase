副：T-842-lean
枝：t/842-lean-obi-S
先に見た物：記憶の一覧（鎖・帯の箱・3.5 次の方針の句）、基の `formal/`、192 の 2 つの版、下書き 2 本（1 度もコンパイルしていない物）、紙の (R4-b) の穴の知らせ

# 192 の系 3（動く界面の帯の箱）と 10 節（全運動量の欠け）の Lean の鎖

**系 3（帯）は、紙の (R4-b) が直るまで止めた**。書いた所まで（1 度もコンパイルしていない）は `design/checks/842_lean_obi_band_stopped.lean.txt`。
**全運動量は続ける。下は、証明を通す前に置いた定理の文（2 版め：(R4) の行に `ξ` の項を足した）。まだコンパイルしていない。**

読んだ版：基 `2237f6df`（PR #880 の先頭）、192 は main `e2acd5cd64382ac931bd17d4400b67e44445e86f` と PR #885 の `ec48fe34ad128cd237058b61eef2ffbce829f1aa`。

```lean
import Mathlib
import CrestFormal.BudgetNow

namespace CrestFormal.BudgetChain

open Finset Real

variable {ι : Type*}

/-! 1. 全運動量の欠け（192 の 10 節） -/

/-- 1 つの相・1 つの成分の分：`h²·|Σ_n Σ_e δ_e^n|`。 -/
noncomputable def Run.Stot [Fintype ι] (R : Run ι) : ℝ :=
  R.h ^ 2 * |∑ n ∈ range R.N, ∑ e, R.defect e n|

/-- **10 節の表**の「1 歩の、全部の箱の和（`h²` × 和の絶対値）」の列。`t` ＝接線の残差 `t_n = ‖σ_n·t‖_{H¹(Γ)}`、
`Ξ` ＝数値の曲線の誤差 `‖ξ_{θ,n}‖_{H¹}`。欄の名 `S1`〜`S7` は、紙の行 (R1)〜(R7)。
**(R4) の行の `C_ξτ‖ξ_{θ,n}‖_{H¹}` は、紙の 10 節の表に字が無い項**（紙の字は `CτhX_n` だけ。相手のずれの、
曲線に沿った変わり (R4-b) が、数値の曲線の誤差の分を数えていないため）。紙の字のままは `Cx = 0`。 -/
structure TotalRows [Fintype ι] (c : Consts) (Cx : ℝ) (R : Run ι) (t Ξ : ℕ → ℝ) : Prop where
  /-- **(R1)** `Ch⁸` -/
  S1 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d1 e n| ≤ c.C1 * R.h ^ (8:ℝ)
  /-- **(R2)** `Ch³U_{n+1}` -/
  S2 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d2 e n| ≤ c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
  /-- **(R3)** `Cτh^{1/2}(A_n + E_n)` -/
  S3 : ∀ n < R.N,
    R.h ^ 2 * |∑ e, R.d3 e n| ≤ c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n)
  /-- **(R4)** `CτhX_n`（紙の字）`+ C_ξτ‖ξ_{θ,n}‖_{H¹}`（**紙に足りない字**） -/
  S4 : ∀ n < R.N,
    R.h ^ 2 * |∑ e, R.d4 e n| ≤ c.C4 * R.τ * R.h * R.X n + Cx * R.τ * Ξ n
  /-- **(R5)** `Ch(s_n + t_n)` -/
  S5 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d5 e n| ≤ c.C5 * R.h * (R.s n + t n)
  /-- **(R6)** `C·J_n` -/
  S6 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d6 e n| ≤ c.C6 * R.J n
  /-- **(R7)** `C·Ω_n` -/
  S7 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d7 e n| ≤ c.C7 * R.Ω n

/-- `h^{p+1/2}` の項の定数。 -/
noncomputable def Consts.CSa (c : Consts) : ℝ :=
  c.T / c.c1 * (c.C1 + c.C2 * c.KU) + c.C3 * (√c.T * c.KA + c.T * c.KE)
    + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1)

/-- (Z1)〜(Z3) と `‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p` を入れた後の定数。`KJ` は (Z2) の全部の列の定数。 -/
noncomputable def Consts.CS (c : Consts) (Kt KJ Cx KΞ : ℝ) : ℝ :=
  c.CSa + c.C5 * (c.Ks + Kt) + c.C6 * KJ + c.C7 * c.KΩ + Cx * c.T * KΞ

/-- **10 節の結論の式（相ごと）**。 -/
theorem total_chain [Fintype ι] {c : Consts} (hc : c.Valid) {Cx : ℝ} {R : Run ι} {t Ξ : ℕ → ℝ}
    (H : Base c R) (S : TotalRows c Cx R t Ξ) :
    R.Stot ≤ c.CSa * R.h ^ (R.p + 1 / 2) + c.C5 * (R.h * ∑ n ∈ range R.N, (R.s n + t n))
      + c.C6 * ∑ n ∈ range R.N, R.J n + c.C7 * ∑ n ∈ range R.N, R.Ω n
      + Cx * ∑ n ∈ range R.N, R.τ * Ξ n

/-- 相ごとの次数：`Σ_nJ_n ≤ K_Jh^p` と `‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p` を入れると `h^p`。
余りが 0 の行は (R6) と、(R4) に足した `ξ` の項の 2 つ（ほかは 1/2 以上）。 -/
theorem total_order [Fintype ι] {c : Consts} (hc : c.Valid) {Kt KJ Cx KΞ : ℝ} (hKt : 0 ≤ Kt)
    (hCx : 0 ≤ Cx) (hKΞ : 0 ≤ KΞ) {R : Run ι} {t Ξ : ℕ → ℝ} (H : Base c R)
    (S : TotalRows c Cx R t Ξ)
    (Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2))
    (Z1t : ∑ n ∈ range R.N, t n ≤ Kt * R.h ^ (R.p - 1 / 2))
    (Z2 : ∑ n ∈ range R.N, R.J n ≤ KJ * R.h ^ R.p)
    (Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2))
    (slope : ∀ n < R.N, Ξ n ≤ KΞ * R.h ^ R.p) :
    R.Stot ≤ c.CS Kt KJ Cx KΞ * R.h ^ R.p

/-- (P2) `Σ_eM_e^n = 0` ⇒ 付け替えは効かない：`|Σ_nΣ_eD_e^n| = ρ_α·h²·|Σ_nΣ_eδ_e^n|`。 -/
theorem total_momentum [Fintype ι] (R : Run ι) (hh : 0 < R.h) (hρ : 0 < R.ρ)
    (P2 : ∀ n < R.N, ∑ e, R.M e n = 0) :
    |∑ n ∈ range R.N, ∑ e, R.D e n| = R.ρ * R.Stot

/-- **`S(T) = |Σ_nΣ_αΣ_e D^n_{e,α}| ÷ 全質量`**、全質量 `= Σ_α ρ_α|Ω_α|`（`a α = |Ω_α|`）。 -/
noncomputable def totalDefect {P : Type*} [Fintype P] [Fintype ι] (R : P → Run ι) (a : P → ℝ) : ℝ :=
  |∑ α, ∑ n ∈ range (R α).N, ∑ e, (R α).D e n| / ∑ α, (R α).ρ * a α

/-- 相ごとの上界 `B` から `S(T) ≤ B/a_min`（`a_min ≤ |Ω_α|`）。 -/
theorem totalDefect_le {P : Type*} [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
    (a : P → ℝ) {am B : ℝ} (ham : 0 < am) (ha : ∀ α, am ≤ a α) (hh : ∀ α, 0 < (R α).h)
    (hρ : ∀ α, 0 < (R α).ρ) (P2 : ∀ α, ∀ n < (R α).N, ∑ e, (R α).M e n = 0)
    (hB : ∀ α, (R α).Stot ≤ B) : totalDefect R a ≤ B / am

/-- **10 節の結論の式**：`S(T) ≤ C(h^{p+1/2} + ΣJ_n + ΣΩ_n + hΣ(s_n + t_n) + Στ‖ξ_{θ,n}‖_{H¹})`
（最後の項は紙に字が無い。`σ, j, ω, x` ＝相に共通の、和の上界）。 -/
theorem total_conclusion {c : Consts} (hc : c.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ}
    (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t Ξ : P → ℕ → ℝ) (a : P → ℝ) (h p σ j ω x : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (Ξ α) ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ 0 ≤ σ ∧ ∑ n ∈ range (R α).N, ((R α).s n + t α n) ≤ σ
        ∧ 0 ≤ j ∧ ∑ n ∈ range (R α).N, (R α).J n ≤ j
        ∧ 0 ≤ ω ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ ω
        ∧ 0 ≤ x ∧ ∑ n ∈ range (R α).N, (R α).τ * Ξ α n ≤ x) →
      totalDefect R a ≤ C * (h ^ (p + 1 / 2) + j + ω + h * σ + x)

/-- **全運動量の次数：主（`p = 4`）で `Ch⁴`、系（`p = 3.5`）で `Ch^{3.5}`**。(Z2) の全部の列は仮定に置かず、
止めた残り（和 `K_ρh⁴`）・3′ の式・標本の間の `ξ` の項（`Z2AllParts`。その `Ξ_n` は、192 の今の字の `‖ξ_{θ,n}‖_{H¹}` と
読む）から出す。(R4) に足した `ξ` の項も、同じ `Ξ_n` で受ける。 -/
theorem order_total {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt) {g : GapConsts}
    (hg : g.Valid) {Cx : ℝ} (hCx : 0 ≤ Cx) {am : ℝ} (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t : P → ℕ → ℝ) (G : P → GapRun) (a : P → ℝ) (h p : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c Cx (R α) (t α) (G α).Ξ ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ c.Ks * (R α).h ^ ((R α).p - 1 / 2)
        ∧ ∑ n ∈ range (R α).N, t α n ≤ Kt * (R α).h ^ ((R α).p - 1 / 2)
        ∧ Z2AllParts g (R α) (G α)
        ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ c.KΩ * (R α).h ^ ((R α).p + 1 / 2)) →
      (p = 4 → totalDefect R a ≤ C * h ^ (4:ℝ))
      ∧ (p = 7 / 2 → totalDefect R a ≤ C * h ^ (7 / 2 : ℝ))

/-! 2. 仮定が空でない例 -/

/-- 全運動量：相 2 つ・箱 2 つ・`h = 1/(k+1)`、付け替えは `(1, −1)`（0 でない）、
`‖ξ_{θ,n}‖_{H¹} = h^{3.5}`・`t_n > 0`、欠けは (R6) の分だけ（(R4) の `ξ` の項は左辺 0 で成る）。
仮定が全部成り、`S(T) = h^{3.5}` ちょうど（`p = 3.5`。冪は落とせない）。 -/
theorem nonvacuous_total (k : ℕ) : ∃ (h : ℝ) (R : Bool → Run Bool) (t : Bool → ℕ → ℝ)
    (G : Bool → GapRun) (a : Bool → ℝ), h = 1 / (k + 1) ∧ 0 < h
    ∧ (∀ α, Base exConsts (R α) ∧ TotalRows exConsts 1 (R α) (t α) (G α).Ξ ∧ (R α).h = h ∧ (R α).p = 7 / 2
      ∧ 0 < (R α).ρ ∧ 1 ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
      ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ exConsts.Ks * (R α).h ^ ((R α).p - 1 / 2)
      ∧ ∑ n ∈ range (R α).N, t α n ≤ 1 * (R α).h ^ ((R α).p - 1 / 2)
      ∧ Z2AllParts exGap (R α) (G α)
      ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ exConsts.KΩ * (R α).h ^ ((R α).p + 1 / 2)
      ∧ (R α).M true 0 = 1 ∧ (∀ n, 0 < t α n) ∧ (∀ n, 0 < (G α).Ξ n))
    ∧ totalDefect R a = h ^ (7 / 2 : ℝ)

end CrestFormal.BudgetChain
```

段 2 とつないだ形（`BudgetTotalLink.lean`。証明を通す前に置いた文）：

```lean
namespace CrestFormal.ConvergenceChain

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

/-- **1 つの相の、全運動量の仮定の全部**（(N1)(N2) と曲線の誤差の大きさは入っていない）。 -/
structure TotalLink {ι : Type*} [Fintype ι] (c : Consts) (l : LinkConsts) (cb : BudgetChain.Consts)
    (Kt Cx CΞ : ℝ) (g : BudgetChain.GapConsts) (am pb : ℝ) (R : Run V) (Rb : BudgetChain.Run ι)
    (t : ℕ → ℝ) (G : BudgetChain.GapRun) (a : ℝ) : Prop where
  /-- 段 1 と段 2 の量のつなぎ -/
  link : Link c l pb R Rb
  /-- 段 1 の共通の仮定（(N1)(N2) のほか） -/
  base : LocalBase cb Rb
  /-- 10 節の表の 7 行（(R4) は紙に足りない字を足した形） -/
  rows : BudgetChain.TotalRows cb Cx Rb t G.Ξ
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
  /-- **(Z3)** 全部の箱 -/
  Z3 : ∑ n ∈ range Rb.N, Rb.Ω n ≤ cb.KΩ * Rb.h ^ (Rb.p + 1 / 2)
  /-- **(Z2)** 全部の列の 1 歩の分け（`BudgetChain.Z2AllParts.parts`）：止めた残り・3′ の式・`ξ` の項 -/
  gap : ∀ n < Rb.N, Rb.J n ≤ g.Cρ * G.ρ n
      + g.C3p * Rb.τ * Rb.h ^ (1 / 2 : ℝ) * (Rb.h ^ (9 / 2 : ℝ) + Rb.A n) + g.cξ * Rb.τ * G.Ξ n
  /-- 停止の線：標本の上の残りの歩の和は `K_ρh⁴` -/
  stop : ∑ n ∈ range Rb.N, G.ρ n ≤ g.Kρ * Rb.h ^ (4:ℝ)
  /-- 曲線の誤差：`‖ξ_{θ,n}‖_{H¹} ≤ C_Ξ(𝓔_n + X)`（187 の `𝓔_n` の界面の分と、間隔の偏り） -/
  curve : ∀ n < R.N, G.Ξ n ≤ CΞ * (R.Ed n + R.X c.p)

/-- **段 2 の結論から段 1 の入力を出す**（`crest_budget` と同じ仮定）：収束の仮定（`Core`・`SwRow`）＋数え
`N_替 ≤ C_c h^{−κ}`（κ ≥ 2）＋残差 `R ≤ c_R h^{p_b}` ＋つなぎ（`Link`）⇒ `BudgetChain.Base`（(N1)(N2) つき）と、
`𝓔_n + X ≤ (K+1)·sx·h^{p_b}`（曲線の誤差 `‖ξ_{θ,n}‖_{H¹}` を受ける形）。`sx`・`h₀` は走りの全称の前。 -/
theorem crest_inputs (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) :
    ∃ sx h0 : ℝ, 0 ≤ sx ∧ 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalBase cb Rb →
        (bridge c sx l cb).Valid ∧ BudgetChain.Base (bridge c sx l cb) Rb
        ∧ ∀ n ≤ R.N, R.Ed n + R.X c.p ≤ (c.K + 1) * sx * R.h ^ pb 

/-- **全運動量の欠けを段 2 とつないだ形**：`S(T) ≤ C h^{p_b}`（`p_b = 5 − κ/2`）。 -/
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
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ pb 

/-- **主：`N_替 ≤ C_ch^{−2}`（(E2) の帰結）⇒ `S(T) ≤ Ch⁴`**。 -/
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
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ (4:ℝ) 

/-- **系：条件なし（`N_替 ≤ Ch^{−3}`）⇒ `S(T) ≤ Ch^{3.5}`**。 -/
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
        BudgetChain.totalDefect Rb a ≤ C * R.h ^ (7 / 2 : ℝ) 

end CrestFormal.ConvergenceChain
```

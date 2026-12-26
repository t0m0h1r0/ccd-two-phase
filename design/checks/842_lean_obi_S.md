副：T-842-lean
枝：t/842-lean-obi-S
先に見た物：記憶の一覧（鎖・帯の箱・3.5 次の方針の句）、基の `formal/`、192 の 2 つの版、下書き 2 本（1 度もコンパイルしていない物）

# 192 の系 3（動く界面の帯の箱）と 10 節（全運動量の欠け）の Lean の鎖

**この版は、証明を通す前に置いた定理の文**（まだ 1 つもコンパイルしていない）。

読んだ版：基 `2237f6df`（PR #880 の先頭）、192 は main `e2acd5cd64382ac931bd17d4400b67e44445e86f` と PR #885 の `ec48fe34ad128cd237058b61eef2ffbce829f1aa`。

置く所：`formal/CrestFormal/BudgetTotal.lean`（下の文）、`formal/CrestFormal/BudgetTotalLink.lean`（段 2 とつないだ形）。

```lean
import Mathlib
import CrestFormal.BudgetNow

namespace CrestFormal.BudgetChain

open Finset Real MeasureTheory

variable {ι κ : Type*}

/-! ### A. 掃く集合と、補題 G4 の段 1（192 の 9 節の末） -/

/-- 格子のセル（左下の角 `x`、幅 `h`）の閉包。 -/
def cell (h : ℝ) (x : ℝ × ℝ) : Set (ℝ × ℝ) := Set.Icc x (x + (h, h))

/-- `S = ∪_{t∈[0,T]} Γ(t)`：厳密な界面が T までに掃く集合。 -/
def swept (Γ : ℝ → Set (ℝ × ℝ)) (T : ℝ) : Set (ℝ × ℝ) := ⋃ t ∈ Set.Icc (0:ℝ) T, Γ t

/-- **(h1) の、段 1 が使う分**：界面の点の速さは `U` 以下（`Γ` は h に依らない 1 つの物）。 -/
structure ExactCurve (Γ : ℝ → Set (ℝ × ℝ)) (T U : ℝ) : Prop where
  U_nonneg : 0 ≤ U
  speed : ∀ t ∈ Set.Icc (0:ℝ) T, ∀ t' ∈ Set.Icc (0:ℝ) T, ∀ x ∈ Γ t, ∃ y ∈ Γ t',
    dist x y ≤ U * |t - t'|

/-- 切られたセルと箱の台（κ ＝セルの番号）。 -/
structure SweepData (ι κ : Type*) where
  /-- 歩の時刻の数値の界面 `Γ_k` -/
  Γh : ℕ → Set (ℝ × ℝ)
  /-- セルの左下の角 -/
  corner : κ → ℝ × ℝ
  /-- 切られたセル -/
  cut : Finset κ
  /-- 箱の台のセル -/
  supp : ι → Finset κ

/-- **補題 G4 の段 1 の前提**（(h2)(h4) と、箱・帯の箱の定め）。 -/
structure SweepRows (Γ : ℝ → Set (ℝ × ℝ)) (T : ℝ) (na : ℕ) (R : Run ι) (G : SweepData ι κ) :
    Prop where
  /-- `Nτ = T` -/
  time : R.N * R.τ = T
  /-- **(h2)** 数値の界面は、歩の時刻で厳密な界面から `h²` 以内（段 1 が使うのは厳密 → 数値の側） -/
  h2 : ∀ k ≤ R.N, ∀ x ∈ Γ (k * R.τ), ∃ y ∈ G.Γh k, dist x y ≤ R.h ^ 2
  /-- **(h4)** 数値の界面の点は、切られたセルの閉包に在る -/
  h4 : ∀ k ≤ R.N, ∀ y ∈ G.Γh k, ∃ K ∈ G.cut, y ∈ cell R.h (G.corner K)
  /-- `Σ_e B_e = 1`：切られたセルは、どれかの箱の台に含まれる -/
  cover : ∀ K ∈ G.cut, ∃ e, K ∈ G.supp e
  /-- 帯の箱の定め：台が切られたセルを含む箱は 𝓑 に入る -/
  band : ∀ e, ∀ K ∈ G.cut, K ∈ G.supp e → e ∈ R.band
  /-- 台は `n_a` 個以下のセル -/
  supp_card : ∀ e, (G.supp e).card ≤ na

/-- 段 1 の前半：`面積(S) ≤ #切られたセル × (2h)²`（`(c₂U + 2)h ≤ 1`）。 -/
theorem cut_count {Γ : ℝ → Set (ℝ × ℝ)} {T U c2 : ℝ} {na : ℕ} (E : ExactCurve Γ T U)
    {R : Run ι} {G : SweepData ι κ} (hh : 0 < R.h) (hτ : 0 < R.τ) (h3 : R.τ ≤ c2 * R.h ^ 2)
    (small : (c2 * U + 2) * R.h ≤ 1) (H : SweepRows Γ T na R G) :
    volume.real (swept Γ T) ≤ (G.cut.card : ℝ) * (4 * R.h ^ 2)

/-- **補題 G4 の段 1**：`N_帯 ≥ 面積(S)/(4n_ah²)`。 -/
theorem band_count {Γ : ℝ → Set (ℝ × ℝ)} {T U c2 : ℝ} {na : ℕ} (hna : 0 < na)
    (E : ExactCurve Γ T U) {R : Run ι} {G : SweepData ι κ} (hh : 0 < R.h) (hτ : 0 < R.τ)
    (h3 : R.τ ≤ c2 * R.h ^ 2) (small : (c2 * U + 2) * R.h ≤ 1) (H : SweepRows Γ T na R G) :
    volume.real (swept Γ T) / (4 * na * R.h ^ 2) ≤ (R.band.card : ℝ)

/-! ### B. 接線の残差 `t_n` を入れた全部の箱の列（192 の 2 節の今の字） -/

/-- (R5) の右辺の `s_n + t_n` を、`Run.s` の読みに入れた走り（ほかの欄は替えない）。 -/
def Run.withT (R : Run ι) (t : ℕ → ℝ) : Run ι := { R with s := fun n => R.s n + t n }

/-- `K_s + K_t` を `Ks` の読みに入れた定数（紙の `C₅(K_s + K_t)`）。 -/
def Consts.withT (c : Consts) (Kt : ℝ) : Consts := { c with Ks := c.Ks + Kt }

/-- **全部の箱の読みの仮定・今の字**：(R5) は `C₅(s_n + t_n)`、(Z1) は `Σs_n` と `Σt_n` の 2 本。 -/
structure AllBoxesT [Fintype ι] (c : Consts) (Kt : ℝ) (R : Run ι) (t : ℕ → ℝ) : Prop
    extends Base c R where
  R1 : ∀ n < R.N, nrmAll R.h (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (8:ℝ)
  R2 : ∀ n < R.N, nrmAll R.h (fun e => R.d2 e n) ≤ c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
  R3 : ∀ n < R.N,
    nrmAll R.h (fun e => R.d3 e n) ≤ c.C3 * R.τ * R.h ^ (-(1 / 2) : ℝ) * (R.A n + R.E n)
  R4 : ∀ n < R.N, nrmAll R.h (fun e => R.d4 e n) ≤ c.C4 * R.τ * R.X n
  R5 : ∀ n < R.N, nrmAll R.h (fun e => R.d5 e n) ≤ c.C5 * (R.s n + t n)
  R6 : ∀ n < R.N, nrmAll R.h (fun e => R.d6 e n) ≤ c.C6 * R.h ^ (-(1 / 2) : ℝ) * R.J n
  R7 : ∀ n < R.N, nrmAll R.h (fun e => R.d7 e n) ≤ c.C7 * R.h ^ (-1:ℝ) * R.Ω n
  Z1 : ∑ n ∈ range R.N, R.s n ≤ c.Ks * R.h ^ (R.p - 1 / 2)
  Z1t : ∑ n ∈ range R.N, t n ≤ Kt * R.h ^ (R.p - 1 / 2)
  Z2 : ∑ n ∈ range R.N, R.J n ≤ c.KJ * R.h ^ R.p
  Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2)

theorem AllBoxesT.allBoxes [Fintype ι] {c : Consts} {Kt : ℝ} {R : Run ι} {t : ℕ → ℝ}
    (H : AllBoxesT c Kt R t) : AllBoxes (c.withT Kt) (R.withT t)

/-! ### C. 系 3（192 の 3 節）：動く界面の帯の箱 -/

/-- 系 3 の不等式：数え `N_帯 ≥ 面積(S)/(4n_ah²)` ⇒ `F^帯 ≤ (4n_a/面積(S))^{1/2}·F`。 -/
theorem band_le_all_area [Fintype ι] (R : Run ι) (hh : 0 < R.h) {area na : ℝ} (ha : 0 < area)
    (hna : 0 < na) (G4a : area / (4 * na * R.h ^ 2) ≤ (R.band.card : ℝ)) :
    R.FBand ≤ √(4 * na / area) * R.F

/-- **系 3**：全部の箱の列と補題 G4 の段 1 の前提 ⇒ `F^帯 ≤ (4n_a/面積(S))^{1/2}·C·h^{p−1/2}`。 -/
theorem L_band_moving [Fintype ι] {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Γ : ℝ → Set (ℝ × ℝ)} {T U : ℝ} {na : ℕ} (hna : 0 < na) (E : ExactCurve Γ T U)
    (hS : 0 < volume.real (swept Γ T)) {R : Run ι} {t : ℕ → ℝ} {G : SweepData ι κ}
    (H : AllBoxesT c Kt R t) (W : SweepRows Γ T na R G) (small : (c.c2 * U + 2) * R.h ≤ 1) :
    R.FBand ≤ √(4 * na / volume.real (swept Γ T)) * (c.withT Kt).C * R.h ^ (R.p - 1 / 2)

/-- **系 3 の次数：主（`p = 4`）で 3.5 次、系（`p = 3.5`）で 3 次**。`C`・`h₀` は走り・相・箱・切れ方の全称の前。 -/
theorem order_band_moving {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt)
    {Γ : ℝ → Set (ℝ × ℝ)} {T U : ℝ} {na : ℕ} (hna : 0 < na) (E : ExactCurve Γ T U)
    (hS : 0 < volume.real (swept Γ T)) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (ι κ : Type) [Fintype ι] (R : Run ι) (t : ℕ → ℝ) (G : SweepData ι κ),
      AllBoxesT c Kt R t → SweepRows Γ T na R G → R.h ≤ h0 →
        (R.p = 4 → R.FBand ≤ C * R.h ^ (7 / 2 : ℝ))
        ∧ (R.p = 7 / 2 → R.FBand ≤ C * R.h ^ (3:ℝ))

/-! ### D. 全運動量の欠け（192 の 10 節） -/

/-- 1 つの相・1 つの成分の分：`h²·|Σ_n Σ_e δ_e^n|`。 -/
noncomputable def Run.Stot [Fintype ι] (R : Run ι) : ℝ :=
  R.h ^ 2 * |∑ n ∈ range R.N, ∑ e, R.defect e n|

/-- **10 節の表**の「1 歩の、全部の箱の和（`h²` × 和の絶対値）」の列。 -/
structure TotalRows [Fintype ι] (c : Consts) (R : Run ι) (t : ℕ → ℝ) : Prop where
  S1 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d1 e n| ≤ c.C1 * R.h ^ (8:ℝ)
  S2 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d2 e n| ≤ c.C2 * R.h ^ (3:ℝ) * R.U (n + 1)
  S3 : ∀ n < R.N,
    R.h ^ 2 * |∑ e, R.d3 e n| ≤ c.C3 * R.τ * R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n)
  S4 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d4 e n| ≤ c.C4 * R.τ * R.h * R.X n
  S5 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d5 e n| ≤ c.C5 * R.h * (R.s n + t n)
  S6 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d6 e n| ≤ c.C6 * R.J n
  S7 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d7 e n| ≤ c.C7 * R.Ω n

/-- `h^{p+1/2}` の項の定数。 -/
noncomputable def Consts.CSa (c : Consts) : ℝ :=
  c.T / c.c1 * (c.C1 + c.C2 * c.KU) + c.C3 * (√c.T * c.KA + c.T * c.KE)
    + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1)

/-- (Z1)〜(Z3) を入れた後の定数。`KJ` は (Z2) の全部の列の定数。 -/
noncomputable def Consts.CS (c : Consts) (Kt KJ : ℝ) : ℝ :=
  c.CSa + c.C5 * (c.Ks + Kt) + c.C6 * KJ + c.C7 * c.KΩ

/-- **10 節の結論の式（相ごと）**。 -/
theorem total_chain [Fintype ι] {c : Consts} (hc : c.Valid) {R : Run ι} {t : ℕ → ℝ}
    (H : Base c R) (S : TotalRows c R t) :
    R.Stot ≤ c.CSa * R.h ^ (R.p + 1 / 2) + c.C5 * (R.h * ∑ n ∈ range R.N, (R.s n + t n))
      + c.C6 * ∑ n ∈ range R.N, R.J n + c.C7 * ∑ n ∈ range R.N, R.Ω n

/-- 相ごとの次数：`Σ_nJ_n ≤ K_J h^p` を入れると `h^p`。 -/
theorem total_order [Fintype ι] {c : Consts} (hc : c.Valid) {Kt KJ : ℝ} (hKt : 0 ≤ Kt)
    (hKJ : 0 ≤ KJ) {R : Run ι} {t : ℕ → ℝ} (H : Base c R) (S : TotalRows c R t)
    (Z1 : ∑ n ∈ range R.N, (R.s n + t n) ≤ (c.Ks + Kt) * R.h ^ (R.p - 1 / 2))
    (Z2 : ∑ n ∈ range R.N, R.J n ≤ KJ * R.h ^ R.p)
    (Z3 : ∑ n ∈ range R.N, R.Ω n ≤ c.KΩ * R.h ^ (R.p + 1 / 2)) :
    R.Stot ≤ c.CS Kt KJ * R.h ^ R.p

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

/-- **10 節の結論の式**：`S(T) ≤ C(h^{p+1/2} + ΣJ_n + ΣΩ_n + hΣ(s_n + t_n))`（`σ, j, ω` ＝相に共通の、和の上界）。 -/
theorem total_conclusion {c : Consts} (hc : c.Valid) {am : ℝ} (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t : P → ℕ → ℝ) (a : P → ℝ) (h p σ j ω : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c (R α) (t α) ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ 0 ≤ σ ∧ ∑ n ∈ range (R α).N, ((R α).s n + t α n) ≤ σ
        ∧ 0 ≤ j ∧ ∑ n ∈ range (R α).N, (R α).J n ≤ j
        ∧ 0 ≤ ω ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ ω) →
      totalDefect R a ≤ C * (h ^ (p + 1 / 2) + j + ω + h * σ)

/-- **全運動量の次数：主（`p = 4`）で `Ch⁴`、系（`p = 3.5`）で `Ch^{3.5}`**。(Z2) の全部の列は仮定に置かず、
止めた残り（和 `K_ρh⁴`）・3′ の式・標本の間の `ξ` の項（`Z2AllParts`）から出す。 -/
theorem order_total {c : Consts} (hc : c.Valid) {Kt : ℝ} (hKt : 0 ≤ Kt) {g : GapConsts}
    (hg : g.Valid) {am : ℝ} (ham : 0 < am) :
    ∃ C : ℝ, ∀ (P ι : Type) [Fintype P] [Nonempty P] [Fintype ι] (R : P → Run ι)
      (t : P → ℕ → ℝ) (G : P → GapRun) (a : P → ℝ) (h p : ℝ),
      (∀ α, Base c (R α) ∧ TotalRows c (R α) (t α) ∧ (R α).h = h ∧ (R α).p = p
        ∧ 0 < (R α).ρ ∧ am ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
        ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ c.Ks * (R α).h ^ ((R α).p - 1 / 2)
        ∧ ∑ n ∈ range (R α).N, t α n ≤ Kt * (R α).h ^ ((R α).p - 1 / 2)
        ∧ Z2AllParts g (R α) (G α)
        ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ c.KΩ * (R α).h ^ ((R α).p + 1 / 2)) →
      (p = 4 → totalDefect R a ≤ C * h ^ (4:ℝ))
      ∧ (p = 7 / 2 → totalDefect R a ≤ C * h ^ (7 / 2 : ℝ))

/-! ### E. 仮定が空でない例 -/

/-- 系 3：`h = 1/(k+3)`、界面 ＝縦の線分 `{t} × [0,1]`（`S = [0,1]²`）、箱 ＝セル `(k+3)²` 個。
仮定が全部成り、`F^帯 = h³`（`p = 3.5`。冪は落とせない）。 -/
theorem nonvacuous_moving (k : ℕ) : ∃ (Γ : ℝ → Set (ℝ × ℝ)) (h : ℝ) (R : Run (Fin (k + 3) × Fin (k + 3)))
    (t : ℕ → ℝ) (G : SweepData (Fin (k + 3) × Fin (k + 3)) (Fin (k + 3) × Fin (k + 3))),
    h = 1 / (k + 3) ∧ R.h = h ∧ R.p = 7 / 2 ∧ ExactCurve Γ 1 1 ∧ volume.real (swept Γ 1) = 1
    ∧ AllBoxesT exConsts 1 R t ∧ SweepRows Γ 1 1 R G ∧ (exConsts.c2 * 1 + 2) * R.h ≤ 1
    ∧ (∀ n, 0 < t n) ∧ R.FBand = h ^ (3:ℝ)

/-- 全運動量：相 2 つ・箱 2 つ・`h = 1/(k+1)`、付け替えは `(1, −1)`（0 でない）、`ξ` の項が等号。
仮定が全部成り、`S(T) = h^{3.5}` ちょうど（`p = 3.5`。冪は落とせない）。 -/
theorem nonvacuous_total (k : ℕ) : ∃ (h : ℝ) (R : Bool → Run Bool) (t : Bool → ℕ → ℝ)
    (G : Bool → GapRun) (a : Bool → ℝ), h = 1 / (k + 1) ∧ 0 < h
    ∧ (∀ α, Base exConsts (R α) ∧ TotalRows exConsts (R α) (t α) ∧ (R α).h = h ∧ (R α).p = 7 / 2
      ∧ 0 < (R α).ρ ∧ 1 ≤ a α ∧ (∀ n < (R α).N, ∑ e, (R α).M e n = 0)
      ∧ ∑ n ∈ range (R α).N, (R α).s n ≤ exConsts.Ks * (R α).h ^ ((R α).p - 1 / 2)
      ∧ ∑ n ∈ range (R α).N, t α n ≤ 1 * (R α).h ^ ((R α).p - 1 / 2)
      ∧ Z2AllParts exGap (R α) (G α)
      ∧ ∑ n ∈ range (R α).N, (R α).Ω n ≤ exConsts.KΩ * (R α).h ^ ((R α).p + 1 / 2)
      ∧ (R α).M true 0 = 1 ∧ (∀ n, 0 < t α n) ∧ (∀ n, 0 < (G α).Ξ n))
    ∧ totalDefect R a = h ^ (7 / 2 : ℝ)

end CrestFormal.BudgetChain
```

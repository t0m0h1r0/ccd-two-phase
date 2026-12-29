import Mathlib
import CrestFormal.ConvergenceChain

/-! 研究 #842（一覧 8088600351 の 10 番）：**表の行 → `SwRow` の 3 つの形**（ノート 187 の 5.2 節の 3）。

`ConvergenceChain.SwRow` の 3 つの行（`layer_end`・`lemmaG`・`pairs`）は、そこでは仮定。ここでは、187 の 5.2 節の 3 の
**1 歩ごとの行**（補題 A の大きさ・補題 G の 1 歩の式・(ii) の 1 歩の式・(iii) の表の「1 歩」の欄）を名前つきの仮定
（`Tab`）に置き、**歩の和**（表の「和」の欄）と 3 つの形を Lean が導く。

**Lean が導く物**（解析は使わない。実数の不等式と和だけ）：
1. `layer_end_of_tab`：補題 A（どの時刻でも `‖G_n‖² ≤ K_A h⁹`）⇒ 端の層。
2. `lemmaG_sum8`：補題 G の 1 歩の式を足して `Σ‖G_{n+1} − G_n‖² ≤ C_G(h⁸ + N_替 h^{10})`（＝`SwRow.lemmaG` の形。滑りの和 `Ch⁸`）。
3. `pairs_of_tab`：(ii) と (iii) の 1 歩の行を足して `SwRow.pairs` の形（足す項は `X²`）。散逸は (iii) の 4 行（`2e_m`・`r′`・`z^−`・`r′^−`）に
   `⅛` ずつ。替わる場所の行（7 行め）は `Σ_n N_n^{1/2}𝓔 ≤ M^{1/2}N_替^{1/2}max𝓔`、歩の数 `M ≤ T/(c₁h²)`（(S) の下の側）。
4. `swRow_of_tab`・`JRow_of_tab`：`SwRow`、(J) の行。

**仮定に置いた物**（Lean は中を見ない）：補題 A・補題 G の大きさ、(i) の分け（`split`）、表の 1 歩の上界、
`‖∇e_m‖` と散逸の関係（`D_coer`）、`Σ‖Pg_n‖² ≤ C_P²Tτh⁸`（3.3 節。紙の前の項は時間の 2 乗平均でだけ `Cτh⁴` なので、1 歩ごとの `‖Pg_n‖ ≤ Cτh⁴` は置かない。
紙の 3 つめの項 `Cτ²h^{−1/2}𝓔` は、窓 `𝓔 ≤ εh^{5/2}` の下でこの内）、`n = 0` の `e_0` の行（`r0`。187 の 5.2 節の 3 の「始めの歩」）、
残差の分の和（`res_sum`。187 の 5.2 節の 4 の末の字 `Ch^{4.5}R + CR²`。後ろは拘束の外れ κ の 2 次の分で、定数は別の `C_{R2}`。
`R ≤ X` なので足す項の `X²` に入り、`h` の小ささは要らない：`P_F` に `C_{R2}` が足されるだけ）。
同じ欄に**始めの歩の余り** `C_{R0}h⁸` も置く（187 の 5.2 節の 3 の「始めの歩」：始めの場の拘束の外れ `κ_0 ≤ C𝓔_0 + ‖G_0‖ ≤ Ch⁴` で足される
`C(κ_0h^{4.5} + κ_0²)` は `h⁸` の内）。`κ_0` は始めの場の量で、残差の和 `R`（歩の残差だけ）に入っていない。だから `R` が `h⁴` より小さい列
（例：残差 0）では、`h^{4.5}R + R²` は `κ_0²` を受けない。`h⁸ ≤ X²` なので、これも `P_F` に `C_{R0}` が足されるだけ。
記号：`h^{4.5}` は `h⁴·√h`、`τ/h` はそのまま、行の 𝓔 は `max_{k≤n}𝓔_k`（`Run.Emx`。紙が `𝓔` と書く行も、この弱い側の形で置く）。
`ρ_n` ＝紙の `h⁴ + τ² + S_σ`（各歩の上界でなく、時間の 2 乗平均 `Στρ_n² ≤ CX²`：`D_t³û` は各時刻では有界と限らない）。
**継ぎ目**：紙の「歩の終わりの G と次の歩の始めの G は、点の内積が違う（和で `Ch⁹`）」は、ここの列 `Γ` が 1 本なので、
差を 0 と読む（大きさは端の層 `K_Ah⁹` の内）。 -/

namespace CrestFormal.SwitchRows

open Finset Real
open scoped InnerProductSpace
open CrestFormal.ConvergenceChain

/-! ## 1. 和の道具（実数だけ） -/

/-- Young：`a d ≤ ⅛ν d² + 2a²/ν`。 -/
theorem young_step {a d ν : ℝ} (hν : 0 < ν) : a * d ≤ 1 / 8 * ν * d ^ 2 + 2 * a ^ 2 * ν⁻¹ := by
  have i : ν * ν⁻¹ = 1 := mul_inv_cancel₀ hν.ne'
  have h := mul_nonneg (sq_nonneg (ν * d - 4 * a)) (inv_pos.mpr hν).le
  have e : (ν * d - 4 * a) ^ 2 * ν⁻¹
      = ν * d ^ 2 * (ν * ν⁻¹) - 8 * a * d * (ν * ν⁻¹) + 16 * a ^ 2 * ν⁻¹ := by ring
  rw [e, i] at h
  linarith

/-- 1 歩 `≤ τ·C` の行の和は `C·T`（`Kτ ≤ T`）。 -/
theorem const_row {K : ℕ} {τ T C : ℝ} {p : ℕ → ℝ} (C0 : 0 ≤ C) (hK : (K:ℝ) * τ ≤ T)
    (hp : ∀ k < K, p k ≤ τ * C) : ∑ k ∈ range K, p k ≤ C * T := by
  have s := sum_le_sum fun k hk => hp k (mem_range.mp hk)
  rw [sum_const, card_range, nsmul_eq_mul] at s
  have := mul_le_mul_of_nonneg_right hK C0
  linarith

/-- **散逸で受ける行**：1 歩 `≤ τ(a·d_k + b·e_k + f)`、`νΣd_k² ≤ S`、`e_k ≤ m` ⇒ 和 `≤ ⅛τS + (2a²/ν + b m + f)T`。 -/
theorem dis_row {K : ℕ} {τ ν T a b f m S : ℝ} {p d e : ℕ → ℝ} (τ0 : 0 ≤ τ) (hν : 0 < ν)
    (b0 : 0 ≤ b) (f0 : 0 ≤ f) (m0 : 0 ≤ m) (hK : (K:ℝ) * τ ≤ T)
    (hS : ν * ∑ k ∈ range K, d k ^ 2 ≤ S) (he : ∀ k < K, e k ≤ m)
    (hp : ∀ k < K, p k ≤ τ * (a * d k + b * e k + f)) :
    ∑ k ∈ range K, p k ≤ 1 / 8 * τ * S + (2 * a ^ 2 * ν⁻¹ + b * m + f) * T := by
  have iν := (inv_pos.mpr hν).le
  have C0 : 0 ≤ 2 * a ^ 2 * ν⁻¹ + b * m + f := by positivity
  have s := const_row (p := fun k => p k - τ * (1 / 8 * ν * d k ^ 2)) C0 hK fun k hk => by
    show p k - τ * (1 / 8 * ν * d k ^ 2) ≤ τ * (2 * a ^ 2 * ν⁻¹ + b * m + f)
    have y := young_step (a := a) (d := d k) hν
    have be := mul_le_mul_of_nonneg_left (he k hk) b0
    have := mul_le_mul_of_nonneg_left
      (show a * d k + b * e k + f ≤ 1 / 8 * ν * d k ^ 2 + (2 * a ^ 2 * ν⁻¹ + b * m + f) by linarith) τ0
    have := hp k hk
    linarith
  simp only [sum_sub_distrib, ← mul_sum] at s
  have := mul_le_mul_of_nonneg_left hS (show 0 ≤ 1 / 8 * τ by positivity)
  linarith

/-- **替わる場所の数え**：`Σ_k N_k ≤ N`、`K h² ≤ A` ⇒ `h·Σ_k N_k^{1/2} ≤ A^{1/2}N^{1/2}`（Cauchy–Schwarz）。 -/
theorem sqrt_count {K : ℕ} {cnt : ℕ → ℝ} {h A N : ℝ} (c0 : ∀ k, 0 ≤ cnt k)
    (hN : ∑ k ∈ range K, cnt k ≤ N) (hK : (K:ℝ) * h ^ 2 ≤ A) :
    h * ∑ k ∈ range K, √(cnt k) ≤ √A * √N := by
  have S0 : 0 ≤ ∑ k ∈ range K, cnt k := sum_nonneg fun k _ => c0 k
  have A0 : 0 ≤ A := le_trans (by positivity) hK
  have cs := sq_sum_le_card_mul_sum_sq (s := range K) (f := fun k => √(cnt k))
  have e : ∑ k ∈ range K, √(cnt k) ^ 2 = ∑ k ∈ range K, cnt k :=
    sum_congr rfl fun k _ => Real.sq_sqrt (c0 k)
  rw [card_range, e] at cs
  have sq : (h * ∑ k ∈ range K, √(cnt k)) ^ 2 ≤ A * N := by
    have t1 : (K:ℝ) * ∑ k ∈ range K, cnt k ≤ K * N :=
      mul_le_mul_of_nonneg_left hN (Nat.cast_nonneg K)
    have t2 := mul_le_mul_of_nonneg_left (cs.trans t1) (sq_nonneg h)
    have t3 := mul_le_mul_of_nonneg_right hK (S0.trans hN)
    rw [mul_pow]; linarith
  rw [← Real.sqrt_mul A0]
  exact (le_abs_self _).trans (Real.abs_le_sqrt sq)

/-- **局所の行**：1 歩 `≤ C·N_k·τ⁴h²`、`τ ≤ c₂h²`、`ΣN_k ≤ N` ⇒ 和 `≤ C c₂⁴·N h^{10}`。 -/
theorem count_row {K : ℕ} {cnt loc : ℕ → ℝ} {C τ h c2 N : ℝ} (C0 : 0 ≤ C) (τ0 : 0 ≤ τ)
    (N0 : 0 ≤ N) (hτ : τ ≤ c2 * h ^ 2) (hN : ∑ k ∈ range K, cnt k ≤ N)
    (hl : ∀ k < K, loc k ≤ C * cnt k * (τ ^ 4 * h ^ 2)) :
    ∑ k ∈ range K, loc k ≤ C * c2 ^ 4 * (N * h ^ 10) := by
  have s := sum_le_sum fun k hk => hl k (mem_range.mp hk)
  rw [← sum_mul, ← mul_sum] at s
  have p4 : τ ^ 4 ≤ (c2 * h ^ 2) ^ 4 := pow_le_pow_left₀ τ0 hτ 4
  have e : (c2 * h ^ 2) ^ 4 * h ^ 2 = c2 ^ 4 * h ^ 10 := by ring
  have t1 : τ ^ 4 * h ^ 2 ≤ c2 ^ 4 * h ^ 10 := by
    rw [← e]; exact mul_le_mul_of_nonneg_right p4 (sq_nonneg h)
  have t2 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hN C0)
    (show 0 ≤ τ ^ 4 * h ^ 2 by positivity)
  have t3 := mul_le_mul_of_nonneg_left t1 (mul_nonneg C0 N0)
  linarith

/-- `N^{1/2} ≤ ½(1 + N)`。 -/
theorem sqrt_le_half {N : ℝ} (N0 : 0 ≤ N) : √N ≤ 1 / 2 * (1 + N) := by
  nlinarith [sq_nonneg (√N - 1), Real.sq_sqrt N0]

/-! ## 2. 表の行（名前つきの仮定） -/

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- 対の項 `−2⟨2e_m − e_n + r′_n, G_{n+1}⟩`（5.2 節の 3 の等式の右辺の 1 項め。`SwRow.pairs` の左辺の 1 歩）。 -/
noncomputable def pair (R : Run V) (M n : ℕ) : ℝ :=
  -2 * ⟪(2:ℝ) • R.em M n - R.e M n + R.r' M n, R.G M n⟫_ℝ

/-- 表の行の定数（h・τ・歩に依らない）。 -/
structure TabConsts where
  /-- 粘性の下の限り `ν`（`ν‖∇e_m‖² ≤ a(e_m,e_m)`。186 の定理 K の、後ろの項なしの形。粘性比に依る） -/
  ν : ℝ
  /-- 補題 A：`‖G_n‖² ≤ K_A h⁹` -/
  KA : ℝ
  /-- 補題 G の 1 歩の式の定数 -/
  CGl : ℝ
  /-- 滑りの和 `hΣ‖s_{n+1} − s_n‖²_Γ ≤ C_S h⁸` -/
  CS : ℝ
  /-- 補題 A の局所の形：`‖G‖²_{j の近く} ≤ C_A τ⁴h²`（場所 1 つ） -/
  CA : ℝ
  /-- `‖g‖²_{j の近く} ≤ C_g τ⁴h²`（場所 1 つ。(ii)） -/
  Cg : ℝ
  /-- `‖Pg_n‖` の時間の 2 乗平均 `≤ C_P τh⁴`、つまり `Σ_n‖Pg_n‖² ≤ C_P²·T·τh⁸`（3.3 節） -/
  CP : ℝ
  /-- (ii) の 1 歩の式の定数（`η = 1` に取った `C/η` と `C`） -/
  Cii : ℝ
  /-- `n = 0` の `e_0` の行（187 の 5.2 節の 3 の「始めの歩」） -/
  CI : ℝ
  /-- `ρ_n = h⁴ + τ² + S_σ` の時間の 2 乗平均 `Στρ_n² ≤ C_ρX²` -/
  Cρ : ℝ
  /-- 残差の分の和 `≤ C_R h^{4.5}R + C_{R2}R²` の 1 項め -/
  CR : ℝ
  /-- 同、2 項め（拘束の外れ κ の 2 次の分） -/
  CR2 : ℝ
  /-- 同じ和に足す、始めの歩の余り `C_{R0}h⁸`（始めの場の拘束の外れ `κ_0` の分） -/
  CR0 : ℝ
  /-- (iii) の表の 1 行め `2e_m` -/
  C1 : ℝ
  /-- 2 行め `r′_n` -/
  C2 : ℝ
  /-- 4 行め `z^−` の力でない分 -/
  C4 : ℝ
  /-- 5 行め `z^−` の力の分 -/
  C5 : ℝ
  /-- 6 行め `(1−P_m^−)e_{n−1}` の位置のずれ -/
  C6 : ℝ
  /-- 7 行め 同、替わる場所 -/
  C7 : ℝ
  /-- 8 行め `(1−P_m^−)G_{n−1}` -/
  C8 : ℝ
  /-- 9 行め `r′^−` と `P_ng^−` -/
  C9 : ℝ
  /-- 10 行め `d_{n−1}` -/
  C10 : ℝ

/-- 定数の符号。 -/
structure TabConsts.Valid (t : TabConsts) : Prop where
  ν : 0 < t.ν
  KA : 0 ≤ t.KA
  CGl : 0 ≤ t.CGl
  CS : 0 ≤ t.CS
  CA : 0 ≤ t.CA
  Cg : 0 ≤ t.Cg
  CP : 0 ≤ t.CP
  Cii : 0 ≤ t.Cii
  CI : 0 ≤ t.CI
  Cρ : 0 ≤ t.Cρ
  CR : 0 ≤ t.CR
  CR2 : 0 ≤ t.CR2
  CR0 : 0 ≤ t.CR0
  C1 : 0 ≤ t.C1
  C2 : 0 ≤ t.C2
  C4 : 0 ≤ t.C4
  C5 : 0 ≤ t.C5
  C6 : 0 ≤ t.C6
  C7 : 0 ≤ t.C7
  C8 : 0 ≤ t.C8
  C9 : 0 ≤ t.C9
  C10 : 0 ≤ t.C10

namespace TabConsts

variable (t : TabConsts) (c : Consts)

/-- 補題 G の和の定数 `C_G = C_{Gl}(c₂K_AT + C_S + C_Ac₂⁴)`。 -/
noncomputable def CG : ℝ := t.CGl * (c.c2 * t.KA * c.T + t.CS + t.CA * c.c2 ^ 4)

/-- 対の項の和の、足す項の定数のうち、`h⁸ + N_替h^{10}` に掛かる分。 -/
noncomputable def PF0 : ℝ :=
  t.CI + 2 * t.C1 ^ 2 * c.T * t.ν⁻¹ + 2 * t.C2 ^ 2 * c.T * t.ν⁻¹
    + 2 * t.C4 ^ 2 * c.T * t.ν⁻¹ + t.C8 * c.T
    + 2 * t.C9 ^ 2 * c.c2 ^ 2 * c.T * t.ν⁻¹
    + t.C10 * c.c2 * √(c.T / c.c1) * (1 / 2)
    + t.Cii * (t.CA + t.Cg) * c.c2 ^ 4 + t.Cii * t.CP ^ 2 * c.c2 * c.T

/-- 同、`X²` に掛かる分（`ρ_n` と残差）。 -/
noncomputable def PF1 : ℝ :=
  (t.C2 + t.C4 + t.C9 * c.c2) * (1 / 2 * (t.Cρ + c.T)) + (t.CR + t.CR2 + t.CR0)

/-- 対の項の和の、足す項の定数。 -/
noncomputable def PF : ℝ := t.PF0 c + t.PF1 c

/-- 対の項の和の、`max𝓔` の項の定数。 -/
noncomputable def PM : ℝ :=
  t.CI + t.C2 * c.T + t.C4 * c.T + t.C5 * c.T + t.C6 * c.c2 * c.T + t.C7 * √(c.T / c.c1) + t.C9 * c.c2 * c.T
    + t.C10 * c.T

variable {t c}

theorem CG_nonneg (hc : c.Valid) (ht : t.Valid) : 0 ≤ t.CG c := by
  obtain ⟨νp, KA0, CGl0, CS0, CA0, Cg0, CP0, Cii0, CI0, Cρ0, CR0, CR20, CR00, C10', C20, C40, C50, C60, C70, C80, C90, C100⟩ := ht
  have T0 := hc.T
  have c20 := hc.c2
  unfold CG; positivity

theorem PF0_nonneg (hc : c.Valid) (ht : t.Valid) : 0 ≤ t.PF0 c := by
  obtain ⟨νp, KA0, CGl0, CS0, CA0, Cg0, CP0, Cii0, CI0, Cρ0, CR0, CR20, CR00, C10', C20, C40, C50, C60, C70, C80, C90, C100⟩ := ht
  have T0 := hc.T
  have c20 := hc.c2
  unfold PF0; positivity

theorem PF_nonneg (hc : c.Valid) (ht : t.Valid) : 0 ≤ t.PF c := by
  obtain ⟨νp, KA0, CGl0, CS0, CA0, Cg0, CP0, Cii0, CI0, Cρ0, CR0, CR20, CR00, C10', C20, C40, C50, C60, C70, C80, C90, C100⟩ := ht
  have T0 := hc.T
  have c20 := hc.c2
  unfold PF PF0 PF1; positivity

theorem PM_nonneg (hc : c.Valid) (ht : t.Valid) : 0 ≤ t.PM c := by
  obtain ⟨νp, KA0, CGl0, CS0, CA0, Cg0, CP0, Cii0, CI0, Cρ0, CR0, CR20, CR00, C10', C20, C40, C50, C60, C70, C80, C90, C100⟩ := ht
  have T0 := hc.T
  have c20 := hc.c2
  unfold PM; positivity

theorem swValid (hc : c.Valid) (ht : t.Valid) : (⟨t.KA, t.CG c, t.PF c, t.PM c⟩ : SwConsts).Valid :=
  ⟨ht.KA, CG_nonneg hc ht, PF_nonneg hc ht, PM_nonneg hc ht⟩

end TabConsts

/-- 表の行に出る、歩ごとの量（視野 `M`、歩 `n`）。中身は紙（解析）の量で、Lean は実数の列としてだけ読む。 -/
structure Aux where
  /-- `‖∇e_m‖`（歩 `n` の段） -/
  D : ℕ → ℕ → ℝ
  /-- `ρ_n`（紙の `h⁴ + τ² + S_σ`。時間の 2 乗平均で小さい） -/
  ρ : ℕ → ℕ → ℝ
  /-- 残差が `G_{n+1}` と対になる分（段・射影・点の写像の残差） -/
  res : ℕ → ℕ → ℝ
  /-- 歩 `n` で結びの表が替わる場所の数 `N_n`（段 → n で替わる場所も数える） -/
  cnt : ℕ → ℝ
  /-- 滑りの差 `h‖s_{n+1} − s_n‖²_Γ` -/
  sl : ℕ → ℕ → ℝ
  /-- `Σ_j(‖G_n‖² + ‖G_{n+1}‖²)_{j の近く}` -/
  locG : ℕ → ℕ → ℝ
  /-- `Σ_j‖g_n‖²_{j の近く}` -/
  locg : ℕ → ℕ → ℝ
  /-- (ii)：対の項のうち、替わる場所の分 -/
  sw : ℕ → ℕ → ℝ
  /-- (iii) の 1 行め：`2e_m` の位置のずれの分 -/
  p1 : ℕ → ℕ → ℝ
  /-- 2 行め：`r′_n` の分 -/
  p2 : ℕ → ℕ → ℝ
  /-- `n = 0` の `e_0` の分 -/
  pe0 : ℕ → ℝ
  /-- 4 行め（添字は前の歩 `k = n − 1`。以下同じ） -/
  p4 : ℕ → ℕ → ℝ
  /-- 5 行め -/
  p5 : ℕ → ℕ → ℝ
  /-- 6 行め -/
  p6 : ℕ → ℕ → ℝ
  /-- 7 行め -/
  p7 : ℕ → ℕ → ℝ
  /-- 8 行め -/
  p8 : ℕ → ℕ → ℝ
  /-- 9 行め -/
  p9 : ℕ → ℕ → ℝ
  /-- 10 行め -/
  p10 : ℕ → ℕ → ℝ

/-- **187 の 5.2 節の 3 の表の行**（1 歩ごと。窓(M) の下）。どの行も上界だけで、和・`N_替`・結論の形は入っていない
（`cnt_sum` は `N_替` の定め、`slip` は紙の「和」の字そのまま）。 -/
structure Tab (c : Consts) (t : TabConsts) (a : Aux) (R : Run V) : Prop where
  /-- `N_n ≥ 0`（数） -/
  cnt_nonneg : ∀ n, 0 ≤ a.cnt n
  /-- `Σ_n N_n ≤ N_替`（`N_替` ＝替わる〔場所・歩〕の総数） -/
  cnt_sum : ∀ M ≤ R.N, ∑ n ∈ range M, a.cnt n ≤ R.Nsw
  /-- `Στρ_n² ≤ C_ρX²`（`h⁴ + τ²` は時間の 2 乗平均、`S_σ ≤ CR ≤ CX`） -/
  ρ_sum : ∀ M ≤ R.N, R.Win c.ε c.q M → ∑ n ∈ range M, R.τ * a.ρ M n ^ 2 ≤ t.Cρ * R.X c.p ^ 2
  /-- 残差の分の和（187 の 5.2 節の 4 の末：1 歩 `Ch^{4.5}η_n + Ch^{5.5}(m_n + ‖q′_n‖) + Ch^{4.5}(‖ω_n‖ + …)` と、
  拘束の外れの `C(κ_nh^{4.5} + κ_n²)`）と、始めの歩の余り（187 の 5.2 節の 3 の「始めの歩」：`κ_0 ≤ Ch⁴` で `C(κ_0h^{4.5} + κ_0²)` は
  `h⁸` の内。`κ_0` は `R` に入っていないので、`R` の項では受からない）：`≤ C_R h^{4.5}·R + C_{R2}·R² + C_{R0}·h⁸` -/
  res_sum : ∀ M ≤ R.N, R.Win c.ε c.q M →
    ∑ n ∈ range M, a.res M n ≤ t.CR * (R.h ^ 4 * √R.h) * R.R + t.CR2 * R.R ^ 2 + t.CR0 * R.h ^ 8
  /-- 粘性の散逸：`ν‖∇e_m‖² ≤ a(e_m, e_m)`（186 の定理 K の、後ろの項なしの形。
  2 相の粘性の並びによっては、後ろの項つきの紙の文より強い仮定になる） -/
  D_coer : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, t.ν * a.D M n ^ 2 ≤ R.Ar M n
  /-- `‖∇e_m‖ ≥ 0` -/
  D_nonneg : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, 0 ≤ a.D M n
  /-- **補題 A**（5.2 節の 2）：`‖G_n‖² ≤ K_A h⁹`（どの時刻でも） -/
  layerA : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n ≤ M, ‖R.Γ M n‖ ^ 2 ≤ t.KA * R.h ^ 9
  /-- **補題 G**（1 歩）：`‖G_{n+1} − G_n‖² ≤ C[(τ/h)²‖G_n‖² + h‖s_{n+1} − s_n‖²_Γ + Σ_j(…)_{j の近く}]` -/
  lemG : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M,
    ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2
      ≤ t.CGl * ((R.τ / R.h) ^ 2 * ‖R.Γ M n‖ ^ 2 + a.sl M n + a.locG M n)
  /-- 滑りの和（補題 G の「和」）：`hΣ‖s_{n+1} − s_n‖²_Γ ≤ C h⁸` -/
  slip : ∀ M ≤ R.N, R.Win c.ε c.q M → ∑ n ∈ range M, a.sl M n ≤ t.CS * R.h ^ 8
  /-- 補題 A の局所の形：`Σ_j(‖G_n‖² + ‖G_{n+1}‖²)_{j の近く} ≤ C·N_n·τ⁴h²` -/
  locG_le : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, a.locG M n ≤ t.CA * a.cnt n * (R.τ ^ 4 * R.h ^ 2)
  /-- (ii)：`Σ_j‖g_n‖²_{j の近く} ≤ C·N_n·τ⁴h²` -/
  locg_le : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, a.locg M n ≤ t.Cg * a.cnt n * (R.τ ^ 4 * R.h ^ 2)
  /-- 3.3 節（紙は `C(τ²h^{2+δ} + τ³)`）：歩の和 `Σ_n‖Pg_n‖² ≤ C_P²·T·τh⁸`。紙の前の項が抑えられるのは時間の 2 乗平均だけなので、
  1 歩ごとの行 `‖Pg_n‖ ≤ C_Pτh⁴`（`Στ ≤ T` でこの和を出す、より強い形）では置かない -/
  Pg : ∀ M ≤ R.N, R.Win c.ε c.q M →
    ∑ n ∈ range M, ‖(R.Z1 n).starProjection (R.g M n)‖ ^ 2 ≤ t.CP ^ 2 * c.T * R.τ * R.h ^ 8
  /-- (i) の分け（`n = 0`）：対の項 `≤` 替わる場所の分 ＋ `2e_m` ＋ `r′` ＋残差の分 ＋ `e_0` の分 -/
  split0 : ∀ M ≤ R.N, R.Win c.ε c.q M → 0 < M →
    pair R M 0 ≤ a.sw M 0 + a.p1 M 0 + a.p2 M 0 + a.res M 0 + a.pe0 M
  /-- (i) の分け（`n = k + 1`）：`e_n` は 1 歩戻して、表の 4〜10 行め（前の歩 `k` の量） -/
  split : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    pair R M (k + 1) ≤ a.sw M (k + 1) + a.p1 M (k + 1) + a.p2 M (k + 1) + a.res M (k + 1)
      + a.p4 M k + a.p5 M k + a.p6 M k + a.p7 M k + a.p8 M k + a.p9 M k + a.p10 M k
  /-- **(ii)**（`η = 1`）：`|替わる場所の分| ≤ ½‖ζ′_n‖² + CΣ_j(‖G_{n+1}‖² + ‖G_n‖² + ‖g_n‖²)_{j の近く} + C‖Pg_n‖²` -/
  r_sw : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M,
    a.sw M n ≤ 1 / 2 * ‖R.ζ M n‖ ^ 2 + t.Cii * (a.locG M n + a.locg M n)
      + t.Cii * ‖(R.Z1 n).starProjection (R.g M n)‖ ^ 2
  /-- (iii) 1 行め：`Cτ‖∇e_m‖h^{4.5}` -/
  r1 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M,
    a.p1 M n ≤ t.C1 * R.τ * a.D M n * (R.h ^ 4 * √R.h)
  /-- 2 行め：`Cτ(h⁴ + 𝓔 + h^{1/2}‖∇e_m‖)h^{4.5}`（`h⁴` と `S_σ` は `ρ_n`、𝓔 は `max_{k≤n}𝓔_k`） -/
  r2 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M,
    a.p2 M n ≤ t.C2 * R.τ * (a.ρ M n + R.Emx M n + √R.h * a.D M n) * (R.h ^ 4 * √R.h)
  /-- `n = 0`：`e_0` と `G_1` の対 `≤ C(𝓔_0 + h^{4.5})h^{4.5}`（187 の 5.2 節の 3 の「始めの歩」の位置のずれは `Ch^{9.5}`。欄は緩い側。
  始めの場の拘束の外れ `κ_0` の分は、ここでなく `res_sum` の `C_{R0}h⁸`） -/
  r0 : ∀ M ≤ R.N, R.Win c.ε c.q M → 0 < M →
    a.pe0 M ≤ t.CI * (R.En M 0 + R.h ^ 4 * √R.h) * (R.h ^ 4 * √R.h)
  /-- 4 行め：`Cτ(‖∇e_m^−‖ + h⁴ + 𝓔)h^{4.5}`（𝓔 は粘性が違う時の r(ξ) の分。`h⁴` は `ρ_k`） -/
  r4 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    a.p4 M k ≤ t.C4 * R.τ * (a.D M k + a.ρ M k + R.Emx M k) * (R.h ^ 4 * √R.h)
  /-- 5 行め：`Cτh^{−1/2}𝓔·h^{4.5} = Cτh⁴𝓔` -/
  r5 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    a.p5 M k ≤ t.C5 * R.τ * R.h ^ 4 * R.Emx M k
  /-- 6 行め：`C(τ/h)²𝓔·h^{4.5}` -/
  r6 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    a.p6 M k ≤ t.C6 * (R.τ / R.h) ^ 2 * R.Emx M k * (R.h ^ 4 * √R.h)
  /-- 7 行めと 8 行め（段 → n で表が替わる場所：`Ch⁶‖ρ_j(z^−)‖`。同じ形なので、`N_k` に両方の場所を数える）：`Ch⁶Σ_j‖ρ_j‖`、`Σ_j‖ρ_j‖ ≤ N_k^{1/2}(Σ_j‖ρ_j‖²)^{1/2} ≤ C N_k^{1/2}𝓔` -/
  r7 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    a.p7 M k ≤ t.C7 * R.h ^ 6 * (√(a.cnt k) * R.Emx M k)
  /-- `(1−P_m^−)G_{n−1}` の行：`C(τ/h)h^{4.5}·h^{4.5}` -/
  r8 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    a.p8 M k ≤ t.C8 * (R.τ / R.h) * (R.h ^ 4 * √R.h) * (R.h ^ 4 * √R.h)
  /-- `r′^−`・`P_ng^−` の行：`C(τ/h)τ(h⁴ + 𝓔 + h^{1/2}‖∇e_m^−‖)h^{4.5}` -/
  r9 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    a.p9 M k ≤ t.C9 * (R.τ / R.h) * R.τ * (a.ρ M k + R.Emx M k + √R.h * a.D M k)
      * (R.h ^ 4 * √R.h)
  /-- `d_{n−1}` の行：`C(τ/h)(N_k^{1/2}h⁶ + h^{3/2}𝓔)h^{4.5}` -/
  r10 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ k, k + 1 < M →
    a.p10 M k ≤ t.C10 * (R.τ / R.h) * (√(a.cnt k) * R.h ^ 6 + R.h * √R.h * R.Emx M k)
      * (R.h ^ 4 * √R.h)

/-! ## 3. 共通の小さい事 -/

/-- `τ/h` の 4 つの事：`≥ 0`、`(τ/h)h = τ`、`τ/h ≤ c₂h`、`(τ/h)² ≤ c₂τ`。 -/
theorem basics {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) :
    0 ≤ R.τ / R.h ∧ R.τ / R.h * R.h = R.τ ∧ R.τ / R.h ≤ c.c2 * R.h
      ∧ (R.τ / R.h) ^ 2 ≤ c.c2 * R.τ := by
  have hh := H.h_pos
  have τ0 := τ_nonneg hc H
  have qh : R.τ / R.h * R.h = R.τ := div_mul_cancel₀ _ hh.ne'
  have q0 : 0 ≤ R.τ / R.h := div_nonneg τ0 hh.le
  have ql : R.τ / R.h ≤ c.c2 * R.h := by
    rw [div_le_iff₀ hh]; have := H.S_hi; linarith
  refine ⟨q0, qh, ql, ?_⟩
  have := mul_le_mul_of_nonneg_left ql q0
  have e : R.τ / R.h * (c.c2 * R.h) = c.c2 * (R.τ / R.h * R.h) := by ring
  rw [e, qh] at this
  rw [sq]; exact this

/-- `Mτ ≤ T`。 -/
theorem steps {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) {M : ℕ} (hM : M ≤ R.N) :
    (M:ℝ) * R.τ ≤ c.T :=
  (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) (τ_nonneg hc H)).trans H.horizon

/-! ## 4. 端の層と、補題 G の和 -/

/-- **端の層**（`SwRow.layer_end` の形）：補題 A から。 -/
theorem layer_end_of_tab {c : Consts} {t : TabConsts} {a : Aux} {R : Run V} (Tb : Tab c t a R) :
    ∀ M ≤ R.N, R.Win c.ε c.q M → ‖R.Γ M M‖ ^ 2 ≤ t.KA * R.h ^ 9 :=
  fun M hM win => Tb.layerA M hM win M le_rfl

/-- 補題 G の 1 歩の式の和（滑りの和の上界 `Sl` は何でもよい）。 -/
theorem lemmaG_gen {c : Consts} (hc : c.Valid) {t : TabConsts} (ht : t.Valid) {a : Aux}
    {R : Run V} (H : Core c R) (Tb : Tab c t a R) {M : ℕ} (hM : M ≤ R.N)
    (win : R.Win c.ε c.q M) {Sl : ℝ} (hsl : ∑ n ∈ range M, a.sl M n ≤ Sl) :
    ∑ n ∈ range M, ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2
      ≤ t.CGl * (c.c2 * t.KA * c.T * R.h ^ 9 + Sl + t.CA * c.c2 ^ 4 * (R.Nsw * R.h ^ 10)) := by
  have hh := H.h_pos
  have τ0 := τ_nonneg hc H
  obtain ⟨q0, qh, ql, q2⟩ := basics hc H
  have MT := steps hc H hM
  have per : ∀ n ∈ range M, ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2
      ≤ t.CGl * ((R.τ / R.h) ^ 2 * ‖R.Γ M n‖ ^ 2) + t.CGl * a.sl M n + t.CGl * a.locG M n :=
    fun n hn => by have := Tb.lemG M hM win n (mem_range.mp hn); linarith
  have s := sum_le_sum per
  simp only [sum_add_distrib, ← mul_sum] at s
  have b1 : ∑ n ∈ range M, (R.τ / R.h) ^ 2 * ‖R.Γ M n‖ ^ 2 ≤ c.c2 * t.KA * R.h ^ 9 * c.T :=
    const_row (mul_nonneg (mul_nonneg hc.c2 ht.KA) (pow_nonneg hh.le 9)) MT fun n hn => by
      have la := Tb.layerA M hM win n hn.le
      have := mul_le_mul q2 la (sq_nonneg _) (mul_nonneg hc.c2 τ0)
      linarith
  have b3 := count_row ht.CA τ0 H.Nsw_nonneg H.S_hi (Tb.cnt_sum M hM)
    (fun k hk => Tb.locG_le M hM win k hk)
  rw [← mul_sum] at b1
  have := mul_le_mul_of_nonneg_left (add_le_add (add_le_add b1 hsl) b3) ht.CGl
  linarith

/-- **補題 G の和**（`SwRow.lemmaG` の形）：`Σ‖G_{n+1} − G_n‖² ≤ C_G(h⁸ + N_替 h^{10})`。 -/
theorem lemmaG_sum8 {c : Consts} (hc : c.Valid) {t : TabConsts} (ht : t.Valid) {a : Aux}
    {R : Run V} (H : Core c R) (h1 : R.h ≤ 1) (Tb : Tab c t a R) {M : ℕ} (hM : M ≤ R.N)
    (win : R.Win c.ε c.q M) :
    ∑ n ∈ range M, ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2 ≤ t.CG c * (R.h ^ 8 + R.Nsw * R.h ^ 10) := by
  obtain ⟨νp, KA0, CGl0, CS0, CA0, Cg0, CP0, Cii0, CI0, Cρ0, CR0, CR20, CR00, C10', C20, C40, C50, C60, C70, C80, C90, C100⟩ := id ht
  have hh := H.h_pos
  have T0 := hc.T
  have c20 := hc.c2
  have N0 := H.Nsw_nonneg
  have g := lemmaG_gen hc ht H Tb hM win (Tb.slip M hM win)
  have h98 : R.h ^ 9 ≤ R.h ^ 8 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
  have f1 := mul_le_mul_of_nonneg_left h98 (show 0 ≤ t.CGl * (c.c2 * t.KA * c.T) by positivity)
  have f2 : 0 ≤ t.CGl * (c.c2 * t.KA * c.T + t.CS) * (R.Nsw * R.h ^ 10) := by positivity
  have f3 : 0 ≤ t.CGl * (t.CA * c.c2 ^ 4) * R.h ^ 8 := by positivity
  unfold TabConsts.CG
  linarith

/-! ## 5. 対の項の和（(ii) と (iii) の表） -/

set_option maxHeartbeats 1600000 in
/-- **対の項の和**（`SwRow.pairs` の形）：(ii) と (iii) の 1 歩の行から。 -/
theorem pairs_of_tab {c : Consts} (hc : c.Valid) (hp4 : c.p = 4) {t : TabConsts} (ht : t.Valid) {a : Aux}
    {R : Run V} (H : Core c R) (h1 : R.h ≤ 1) (Tb : Tab c t a R) {M : ℕ} (hM : M ≤ R.N)
    (win : R.Win c.ε c.q M) {m : ℝ} (Em : ∀ k ≤ M, R.En M k ≤ m) :
    ∑ n ∈ range M, pair R M n
      ≤ 1 / 2 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 + 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n)
        + t.PF c * R.X c.p ^ 2 + t.PM c * (R.h ^ 4 + √R.Nsw * R.h ^ 5) * m := by
  have PF0 := TabConsts.PF_nonneg hc ht
  have PM0 := TabConsts.PM_nonneg hc ht
  obtain ⟨νp, KA0, CGl0, CS0, CA0, Cg0, CP0, Cii0, CI0, Cρ0, CR0, CR20, CR00, C10', C20, C40, C50, C60, C70, C80, C90, C100⟩ := id ht
  have hh := H.h_pos
  have h0 := hh.le
  have τ0 := τ_nonneg hc H
  have T0 := hc.T
  have c20 := hc.c2
  obtain ⟨q0, qh, ql, q2⟩ := basics hc H
  have N0 := H.Nsw_nonneg
  have m0 : 0 ≤ m := (Real.sqrt_nonneg _).trans (Em 0 (Nat.zero_le M))
  have s0 : 0 ≤ √R.h := Real.sqrt_nonneg _
  have ss : √R.h ^ 2 = R.h := Real.sq_sqrt h0
  have s1 : √R.h ≤ 1 := Real.sqrt_le_iff.mpr ⟨zero_le_one, by rw [one_pow]; exact h1⟩
  have iν := (inv_pos.mpr νp).le
  have hp : ∀ i j : ℕ, i ≤ j → R.h ^ j ≤ R.h ^ i := fun i j ij => pow_le_pow_of_le_one h0 h1 ij
  rcases M with _ | K
  · have := mul_nonneg PF0 (sq_nonneg (R.X c.p))
    have := mul_nonneg (mul_nonneg PM0 (show 0 ≤ R.h ^ 4 + √R.Nsw * R.h ^ 5 by positivity)) m0
    simp only [range_zero, sum_empty]
    linarith
  have MT := steps hc H hM
  have KT : (K:ℝ) * R.τ ≤ c.T :=
    (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr (Nat.le_succ K)) τ0).trans MT
  have E0 : ∀ k, 0 ≤ R.Emx (K + 1) k := fun k => R.Emx_nonneg _ k
  have EK : ∀ k < K, R.Emx (K + 1) k ≤ m := fun k hk =>
    partialSups_le _ _ _ fun j hj => Em j (by omega)
  have EM : ∀ k < K + 1, R.Emx (K + 1) k ≤ m := fun k hk =>
    partialSups_le _ _ _ fun j hj => Em j (by omega)
  obtain ⟨S, hS⟩ : ∃ S, S = ∑ n ∈ range (K + 1), R.Ar (K + 1) n := ⟨_, rfl⟩
  have SD : t.ν * ∑ n ∈ range (K + 1), a.D (K + 1) n ^ 2 ≤ S := by
    rw [hS, mul_sum]
    exact sum_le_sum fun n hn => Tb.D_coer _ hM win n (mem_range.mp hn)
  have SDK : t.ν * ∑ n ∈ range K, a.D (K + 1) n ^ 2 ≤ S := by
    have : ∑ n ∈ range K, a.D (K + 1) n ^ 2 ≤ ∑ n ∈ range (K + 1), a.D (K + 1) n ^ 2 := by
      rw [sum_range_succ]; linarith [sq_nonneg (a.D (K + 1) K)]
    exact (mul_le_mul_of_nonneg_left this νp.le).trans SD
  obtain ⟨A, hA⟩ : ∃ A, A = √(c.T / c.c1) := ⟨_, rfl⟩
  have A0 : 0 ≤ A := by rw [hA]; exact Real.sqrt_nonneg _
  have KH : (K:ℝ) * R.h ^ 2 ≤ c.T / c.c1 := by
    rw [le_div_iff₀ hc.c1]
    have := mul_le_mul_of_nonneg_left H.S_lo (Nat.cast_nonneg K)
    linarith
  obtain ⟨Q, hQd⟩ : ∃ Q, Q = ∑ k ∈ range K, √(a.cnt k) := ⟨_, rfl⟩
  have Q0 : 0 ≤ Q := by rw [hQd]; exact sum_nonneg fun k _ => Real.sqrt_nonneg _
  have hQ : R.h * Q ≤ A * √R.Nsw := by
    rw [hQd, hA]
    exact sqrt_count Tb.cnt_nonneg (Tb.cnt_sum K (Nat.le_of_succ_le hM)) KH
  have sN0 : 0 ≤ √R.Nsw := Real.sqrt_nonneg _
  -- `X²` に入る 3 つ
  have hX0 : 0 ≤ R.X c.p := X_nonneg H
  have x4 : R.h ^ 4 + √R.Nsw * R.h ^ 5 + R.R ≤ R.X c.p := by
    have e4 : R.h ^ (4:ℝ) = R.h ^ 4 := by rw [← rpow_natCast R.h 4]; norm_num
    have := sq_nonneg R.τ
    rw [hp4]; unfold Run.X; rw [e4]; linarith
  have y50 : 0 ≤ √R.Nsw * R.h ^ 5 := by positivity
  have h40 : 0 ≤ R.h ^ 4 := by positivity
  have R0 := H.R_nonneg
  have xN : R.h ^ 8 + R.Nsw * R.h ^ 10 ≤ R.X c.p ^ 2 := by
    have q := pow_le_pow_left₀ (add_nonneg h40 y50) (by linarith : R.h ^ 4 + √R.Nsw * R.h ^ 5 ≤ R.X c.p) 2
    have e : (√R.Nsw * R.h ^ 5) ^ 2 = R.Nsw * R.h ^ 10 := by
      rw [mul_pow, Real.sq_sqrt N0]; ring
    nlinarith [mul_nonneg h40 y50]
  have x8 : R.h ^ 8 ≤ R.X c.p ^ 2 := by
    have : 0 ≤ R.Nsw * R.h ^ 10 := by positivity
    linarith
  -- `ρ_n` の分：`h^{4.5}Στρ_n ≤ ½(C_ρ + T)X²`
  have Bρ : ∀ K' ≤ K + 1, ∑ n ∈ range K', R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) n)
      ≤ 1 / 2 * (t.Cρ + c.T) * R.X c.p ^ 2 := by
    intro K' hK'
    have per : ∀ n ∈ range K', R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) n)
        ≤ 1 / 2 * (R.τ * a.ρ (K + 1) n ^ 2) + 1 / 2 * R.h ^ 8 * R.τ := fun n _ => by
      have y := mul_nonneg τ0 (sq_nonneg (R.h ^ 4 * √R.h - a.ρ (K + 1) n))
      have e : (R.h ^ 4 * √R.h) ^ 2 = R.h ^ 9 := by
        have : (R.h ^ 4 * √R.h) ^ 2 = R.h ^ 8 * √R.h ^ 2 := by ring
        rw [this, ss]; ring
      have e2 : (R.h ^ 4 * √R.h - a.ρ (K + 1) n) ^ 2
          = R.h ^ 9 - 2 * (R.h ^ 4 * √R.h) * a.ρ (K + 1) n + a.ρ (K + 1) n ^ 2 := by
        rw [← e]; ring
      rw [e2] at y
      have := mul_le_mul_of_nonneg_left (hp 8 9 (by norm_num)) τ0
      linarith
    have s : ∑ n ∈ range K', R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) n)
        ≤ 1 / 2 * ∑ n ∈ range K', R.τ * a.ρ (K + 1) n ^ 2
          + 1 / 2 * R.h ^ 8 * ∑ _n ∈ range K', R.τ := by
      rw [mul_sum, mul_sum, ← sum_add_distrib]; exact sum_le_sum per
    have a1 : ∑ n ∈ range K', R.τ * a.ρ (K + 1) n ^ 2 ≤ t.Cρ * R.X c.p ^ 2 :=
      (sum_le_sum_of_subset_of_nonneg (range_mono hK') fun n _ _ =>
        mul_nonneg τ0 (sq_nonneg _)).trans (Tb.ρ_sum _ hM win)
    have a2 : ∑ _n ∈ range K', R.τ ≤ c.T := by
      rw [sum_const, card_range, nsmul_eq_mul]
      exact (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hK') τ0).trans MT
    have a3 := mul_le_mul_of_nonneg_left a2 (show 0 ≤ 1 / 2 * R.h ^ 8 by positivity)
    have a4 := mul_le_mul_of_nonneg_left x8 (show 0 ≤ 1 / 2 * c.T by positivity)
    linarith
  -- 残差の分
  have Bres : ∑ n ∈ range (K + 1), a.res (K + 1) n ≤ (t.CR + t.CR2 + t.CR0) * R.X c.p ^ 2 := by
    have s := Tb.res_sum _ hM win
    have y1 : R.h ^ 4 * √R.h ≤ R.X c.p := by
      have := mul_le_mul_of_nonneg_left s1 h40
      linarith
    have rX : R.R ≤ R.X c.p := by linarith
    have y2 := mul_le_mul y1 rX R0 hX0
    have := mul_le_mul_of_nonneg_left y2 CR0
    -- `R² ≤ X²`（拘束の外れの 2 次の分）
    have := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ R0 rX 2) CR20
    -- `h⁸ ≤ X²`（始めの歩の余り）
    have := mul_le_mul_of_nonneg_left x8 CR00
    linarith
  -- (ii)
  have Bsw : ∑ n ∈ range (K + 1), a.sw (K + 1) n
      ≤ 1 / 2 * ∑ n ∈ range (K + 1), ‖R.ζ (K + 1) n‖ ^ 2
        + t.Cii * (t.CA + t.Cg) * c.c2 ^ 4 * (R.Nsw * R.h ^ 10)
        + t.Cii * t.CP ^ 2 * c.c2 * c.T * R.h ^ 8 := by
    have per : ∀ n ∈ range (K + 1), a.sw (K + 1) n
        ≤ 1 / 2 * ‖R.ζ (K + 1) n‖ ^ 2 + t.Cii * a.locG (K + 1) n + t.Cii * a.locg (K + 1) n
          + t.Cii * ‖(R.Z1 n).starProjection (R.g (K + 1) n)‖ ^ 2 := fun n hn => by
      have := Tb.r_sw _ hM win n (mem_range.mp hn); linarith
    have s := sum_le_sum per
    simp only [sum_add_distrib, ← mul_sum] at s
    have bG := count_row CA0 τ0 N0 H.S_hi (Tb.cnt_sum _ hM) (fun k hk => Tb.locG_le _ hM win k hk)
    have bg := count_row Cg0 τ0 N0 H.S_hi (Tb.cnt_sum _ hM) (fun k hk => Tb.locg_le _ hM win k hk)
    have bP : ∑ n ∈ range (K + 1), ‖(R.Z1 n).starProjection (R.g (K + 1) n)‖ ^ 2
        ≤ t.CP ^ 2 * c.c2 * R.h ^ 10 * c.T := by
      have pg := Tb.Pg _ hM win
      have y := mul_le_mul_of_nonneg_left H.S_hi (show 0 ≤ t.CP ^ 2 * c.T * R.h ^ 8 by positivity)
      linarith
    have f1 := mul_le_mul_of_nonneg_left bG Cii0
    have f2 := mul_le_mul_of_nonneg_left bg Cii0
    have f3 := mul_le_mul_of_nonneg_left bP Cii0
    have f4 := mul_le_mul_of_nonneg_left (hp 8 10 (by norm_num))
      (show 0 ≤ t.Cii * t.CP ^ 2 * c.c2 * c.T by positivity)
    linarith
  -- (iii) 1 行め
  have B1 : ∑ n ∈ range (K + 1), a.p1 (K + 1) n
      ≤ 1 / 8 * R.τ * S + 2 * t.C1 ^ 2 * c.T * t.ν⁻¹ * R.h ^ 8 := by
    have r := dis_row (a := t.C1 * (R.h ^ 4 * √R.h)) (b := 0) (f := 0) (m := m)
      (e := R.Emx (K + 1)) (d := a.D (K + 1)) (p := a.p1 (K + 1)) τ0 νp le_rfl le_rfl m0 MT SD EM
      (fun n hn => by have := Tb.r1 _ hM win n hn; linarith)
    have e : (t.C1 * (R.h ^ 4 * √R.h)) ^ 2 = t.C1 ^ 2 * R.h ^ 9 := by
      have : (t.C1 * (R.h ^ 4 * √R.h)) ^ 2 = t.C1 ^ 2 * R.h ^ 8 * √R.h ^ 2 := by ring
      rw [this, ss]; ring
    rw [e] at r
    have := mul_le_mul_of_nonneg_left (hp 8 9 (by norm_num))
      (show 0 ≤ 2 * t.C1 ^ 2 * c.T * t.ν⁻¹ by positivity)
    linarith
  -- 2 行め
  have B2 : ∑ n ∈ range (K + 1), a.p2 (K + 1) n
      ≤ 1 / 8 * R.τ * S + 2 * t.C2 ^ 2 * c.T * t.ν⁻¹ * R.h ^ 8
        + t.C2 * (1 / 2 * (t.Cρ + c.T)) * R.X c.p ^ 2 + t.C2 * c.T * (R.h ^ 4 * m) := by
    have r := dis_row (a := t.C2 * R.h ^ 5) (b := t.C2 * (R.h ^ 4 * √R.h)) (f := 0) (m := m)
      (e := R.Emx (K + 1)) (d := a.D (K + 1))
      (p := fun n => a.p2 (K + 1) n - t.C2 * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) n)))
      τ0 νp (by positivity) le_rfl m0 MT SD EM
      (fun n hn => by
        show a.p2 (K + 1) n - t.C2 * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) n)) ≤ _
        have := Tb.r2 _ hM win n hn
        have e : t.C2 * R.τ * (a.ρ (K + 1) n + R.Emx (K + 1) n + √R.h * a.D (K + 1) n)
              * (R.h ^ 4 * √R.h)
            = R.τ * (t.C2 * R.h ^ 5 * a.D (K + 1) n + t.C2 * (R.h ^ 4 * √R.h) * R.Emx (K + 1) n)
              + t.C2 * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) n)) := by
          have : t.C2 * R.τ * (a.ρ (K + 1) n + R.Emx (K + 1) n + √R.h * a.D (K + 1) n)
                * (R.h ^ 4 * √R.h)
              = R.τ * (t.C2 * (R.h ^ 4 * √R.h ^ 2) * a.D (K + 1) n
                + t.C2 * (R.h ^ 4 * √R.h) * R.Emx (K + 1) n)
                + t.C2 * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) n)) := by ring
          rw [this, ss]; ring
        linarith)
    rw [sum_sub_distrib, ← mul_sum] at r
    have w := mul_le_mul_of_nonneg_left (Bρ (K + 1) le_rfl) C20
    have f1 := mul_le_mul_of_nonneg_left (hp 8 10 (by norm_num))
      (show 0 ≤ 2 * t.C2 ^ 2 * c.T * t.ν⁻¹ by positivity)
    have f2 := mul_le_mul_of_nonneg_left s1 (show 0 ≤ t.C2 * c.T * (R.h ^ 4 * m) by positivity)
    linarith
  -- n = 0 の e_0
  have B0 : a.pe0 (K + 1) ≤ t.CI * R.h ^ 8 + t.CI * (R.h ^ 4 * m) := by
    have r := Tb.r0 _ hM win (Nat.succ_pos K)
    have x1 : R.En (K + 1) 0 * √R.h ≤ m * 1 := mul_le_mul (Em 0 (Nat.zero_le _)) s1 s0 m0
    have e : t.CI * (R.En (K + 1) 0 + R.h ^ 4 * √R.h) * (R.h ^ 4 * √R.h)
        = t.CI * R.h ^ 4 * (R.En (K + 1) 0 * √R.h) + t.CI * R.h ^ 8 * R.h := by
      have : t.CI * (R.En (K + 1) 0 + R.h ^ 4 * √R.h) * (R.h ^ 4 * √R.h)
          = t.CI * R.h ^ 4 * (R.En (K + 1) 0 * √R.h) + t.CI * R.h ^ 8 * √R.h ^ 2 := by ring
      rw [this, ss]
    have f1 := mul_le_mul_of_nonneg_left x1 (show 0 ≤ t.CI * R.h ^ 4 by positivity)
    have f2 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ t.CI * R.h ^ 8 by positivity)
    linarith
  -- 4 行め
  have B4 : ∑ k ∈ range K, a.p4 (K + 1) k
      ≤ 1 / 8 * R.τ * S + 2 * t.C4 ^ 2 * c.T * t.ν⁻¹ * R.h ^ 8
        + t.C4 * (1 / 2 * (t.Cρ + c.T)) * R.X c.p ^ 2 + t.C4 * c.T * (R.h ^ 4 * m) := by
    have r := dis_row (a := t.C4 * (R.h ^ 4 * √R.h)) (b := t.C4 * (R.h ^ 4 * √R.h)) (f := 0)
      (m := m) (e := R.Emx (K + 1)) (d := a.D (K + 1))
      (p := fun k => a.p4 (K + 1) k - t.C4 * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) k)))
      τ0 νp (by positivity) le_rfl m0 KT SDK EK
      (fun k hk => by
        show a.p4 (K + 1) k - t.C4 * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) k)) ≤ _
        have := Tb.r4 _ hM win k (Nat.succ_lt_succ hk); linarith)
    rw [sum_sub_distrib, ← mul_sum] at r
    have w := mul_le_mul_of_nonneg_left (Bρ K (Nat.le_succ K)) C40
    have e : (t.C4 * (R.h ^ 4 * √R.h)) ^ 2 = t.C4 ^ 2 * R.h ^ 9 := by
      have : (t.C4 * (R.h ^ 4 * √R.h)) ^ 2 = t.C4 ^ 2 * R.h ^ 8 * √R.h ^ 2 := by ring
      rw [this, ss]; ring
    rw [e] at r
    have f1 := mul_le_mul_of_nonneg_left (hp 8 9 (by norm_num))
      (show 0 ≤ 2 * t.C4 ^ 2 * c.T * t.ν⁻¹ by positivity)
    have f2 := mul_le_mul_of_nonneg_left s1 (show 0 ≤ t.C4 * c.T * (R.h ^ 4 * m) by positivity)
    linarith
  -- 5 行め
  have B5 : ∑ k ∈ range K, a.p5 (K + 1) k ≤ t.C5 * c.T * (R.h ^ 4 * m) := by
    have r := const_row (p := a.p5 (K + 1)) (C := t.C5 * R.h ^ 4 * m) (by positivity) KT
      fun k hk => by
        have := Tb.r5 _ hM win k (Nat.succ_lt_succ hk)
        have := mul_le_mul_of_nonneg_left (EK k hk) (show 0 ≤ t.C5 * R.τ * R.h ^ 4 by positivity)
        linarith
    linarith
  -- 6 行め
  have B6 : ∑ k ∈ range K, a.p6 (K + 1) k ≤ t.C6 * c.c2 * c.T * (R.h ^ 4 * m) := by
    have r := const_row (p := a.p6 (K + 1)) (C := t.C6 * c.c2 * R.h ^ 4 * m) (by positivity) KT
      fun k hk => by
        have := Tb.r6 _ hM win k (Nat.succ_lt_succ hk)
        have Ek := E0 k
        have y1 := mul_le_mul_of_nonneg_left q2
          (show 0 ≤ t.C6 * R.Emx (K + 1) k * (R.h ^ 4 * √R.h) by positivity)
        have y2 := mul_le_mul_of_nonneg_left (mul_le_mul (EK k hk) s1 s0 m0)
          (show 0 ≤ t.C6 * c.c2 * R.τ * R.h ^ 4 by positivity)
        linarith
    linarith
  -- 7 行め
  have B7 : ∑ k ∈ range K, a.p7 (K + 1) k ≤ t.C7 * A * (√R.Nsw * R.h ^ 5 * m) := by
    have per : ∀ k ∈ range K, a.p7 (K + 1) k ≤ t.C7 * R.h ^ 6 * m * √(a.cnt k) := fun k hk => by
      have hk' := mem_range.mp hk
      have := Tb.r7 _ hM win k (Nat.succ_lt_succ hk')
      have := mul_le_mul_of_nonneg_left (EK k hk')
        (show 0 ≤ t.C7 * R.h ^ 6 * √(a.cnt k) by positivity)
      linarith
    have s := sum_le_sum per
    rw [← mul_sum, ← hQd] at s
    have := mul_le_mul_of_nonneg_left hQ (show 0 ≤ t.C7 * R.h ^ 5 * m by positivity)
    linarith
  -- 8 行め
  have B8 : ∑ k ∈ range K, a.p8 (K + 1) k ≤ t.C8 * c.T * R.h ^ 8 := by
    have r := const_row (p := a.p8 (K + 1)) (C := t.C8 * R.h ^ 8) (by positivity) KT
      fun k hk => by
        have := Tb.r8 _ hM win k (Nat.succ_lt_succ hk)
        have e : t.C8 * (R.τ / R.h) * (R.h ^ 4 * √R.h) * (R.h ^ 4 * √R.h)
            = t.C8 * R.τ * R.h ^ 7 * R.h := by
          have : t.C8 * (R.τ / R.h) * (R.h ^ 4 * √R.h) * (R.h ^ 4 * √R.h)
              = t.C8 * (R.τ / R.h * R.h) * R.h ^ 7 * √R.h ^ 2 := by ring
          rw [this, qh, ss]
        linarith
    linarith
  -- 9 行め（`ρ_k ≥ 0` は仮定しない：`τ/h ≤ c₂h` は、`ρ_k` を外した残りと、`|ρ_k|` の分に別々に使う）
  have B9 : ∑ k ∈ range K, a.p9 (K + 1) k
      ≤ 1 / 8 * R.τ * S + 2 * t.C9 ^ 2 * c.c2 ^ 2 * c.T * t.ν⁻¹ * R.h ^ 8
        + t.C9 * c.c2 * (1 / 2 * (t.Cρ + c.T)) * R.X c.p ^ 2
        + t.C9 * c.c2 * c.T * (R.h ^ 4 * m) := by
    have r := dis_row (a := t.C9 * c.c2 * R.h ^ 6) (b := t.C9 * c.c2 * (R.h ^ 5 * √R.h))
      (f := 0) (m := m) (e := R.Emx (K + 1)) (d := a.D (K + 1))
      (p := fun k => a.p9 (K + 1) k
        - t.C9 * (R.τ / R.h) * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) k)))
      τ0 νp (by positivity) le_rfl m0 KT SDK EK
      (fun k hk => by
        show a.p9 (K + 1) k - t.C9 * (R.τ / R.h) * (R.h ^ 4 * √R.h * (R.τ * a.ρ (K + 1) k)) ≤ _
        have := Tb.r9 _ hM win k (Nat.succ_lt_succ hk)
        have Ek := E0 k
        have Dk := Tb.D_nonneg _ hM win k (by omega)
        have y := mul_le_mul_of_nonneg_left ql
          (show 0 ≤ t.C9 * R.τ * (R.Emx (K + 1) k + √R.h * a.D (K + 1) k)
            * (R.h ^ 4 * √R.h) by positivity)
        have e : t.C9 * R.τ * (R.Emx (K + 1) k + √R.h * a.D (K + 1) k)
              * (R.h ^ 4 * √R.h) * (c.c2 * R.h)
            = R.τ * (t.C9 * c.c2 * R.h ^ 6 * a.D (K + 1) k
              + t.C9 * c.c2 * (R.h ^ 5 * √R.h) * R.Emx (K + 1) k) := by
          have : t.C9 * R.τ * (R.Emx (K + 1) k + √R.h * a.D (K + 1) k)
                * (R.h ^ 4 * √R.h) * (c.c2 * R.h)
              = R.τ * (t.C9 * c.c2 * (R.h ^ 5 * √R.h ^ 2) * a.D (K + 1) k
                + t.C9 * c.c2 * (R.h ^ 5 * √R.h) * R.Emx (K + 1) k) := by ring
          rw [this, ss]; ring
        linarith)
    rw [sum_sub_distrib, ← mul_sum] at r
    have qc : R.τ / R.h ≤ c.c2 := ql.trans (by
      have := mul_le_mul_of_nonneg_left h1 c20
      linarith)
    have w1 := mul_le_mul_of_nonneg_left (Bρ K (Nat.le_succ K)) (mul_nonneg C90 q0)
    have w2 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left qc C90)
      (show 0 ≤ 1 / 2 * (t.Cρ + c.T) * R.X c.p ^ 2 by positivity)
    have f1 := mul_le_mul_of_nonneg_left (hp 8 12 (by norm_num))
      (show 0 ≤ 2 * t.C9 ^ 2 * c.c2 ^ 2 * c.T * t.ν⁻¹ by positivity)
    have f2 := mul_le_mul_of_nonneg_left
      (mul_le_mul (hp 4 5 (by norm_num)) s1 s0 (pow_nonneg h0 4))
      (show 0 ≤ t.C9 * c.c2 * c.T * m by positivity)
    linarith
  -- 10 行め
  have B10 : ∑ k ∈ range K, a.p10 (K + 1) k
      ≤ t.C10 * c.c2 * A * (1 / 2) * (R.h ^ 8 + R.Nsw * R.h ^ 10) + t.C10 * c.T * (R.h ^ 4 * m) := by
    have r := const_row
      (p := fun k => a.p10 (K + 1) k - t.C10 * R.τ * R.h ^ 9 * √R.h * √(a.cnt k))
      (C := t.C10 * R.h ^ 5 * m) (by positivity) KT fun k hk => by
        show a.p10 (K + 1) k - t.C10 * R.τ * R.h ^ 9 * √R.h * √(a.cnt k)
          ≤ R.τ * (t.C10 * R.h ^ 5 * m)
        have := Tb.r10 _ hM win k (Nat.succ_lt_succ hk)
        have e : t.C10 * (R.τ / R.h) * (√(a.cnt k) * R.h ^ 6 + R.h * √R.h * R.Emx (K + 1) k)
              * (R.h ^ 4 * √R.h)
            = t.C10 * R.τ * R.h ^ 9 * √R.h * √(a.cnt k) + t.C10 * R.τ * R.h ^ 4 * R.h * R.Emx (K + 1) k := by
          have : t.C10 * (R.τ / R.h) * (√(a.cnt k) * R.h ^ 6 + R.h * √R.h * R.Emx (K + 1) k)
                * (R.h ^ 4 * √R.h)
              = t.C10 * (R.τ / R.h * R.h) * R.h ^ 9 * √R.h * √(a.cnt k)
                + t.C10 * (R.τ / R.h * R.h) * R.h ^ 4 * √R.h ^ 2 * R.Emx (K + 1) k := by ring
          rw [this, qh, ss]
        have := mul_le_mul_of_nonneg_left (EK k hk) (show 0 ≤ t.C10 * R.τ * R.h ^ 5 by positivity)
        linarith
    simp only [sum_sub_distrib, ← mul_sum] at r
    rw [← hQd] at r
    have z1 := mul_le_mul_of_nonneg_left H.S_hi (show 0 ≤ t.C10 * R.h ^ 9 * √R.h * Q by positivity)
    have z2 := mul_le_mul_of_nonneg_left hQ (show 0 ≤ t.C10 * c.c2 * R.h ^ 10 * √R.h by positivity)
    have z3 := mul_le_mul_of_nonneg_left s1
      (show 0 ≤ t.C10 * c.c2 * R.h ^ 10 * (A * √R.Nsw) by positivity)
    have z4 : √R.Nsw ≤ 1 / 2 * (1 + R.Nsw) := sqrt_le_half N0
    have z5 := mul_le_mul_of_nonneg_left z4 (show 0 ≤ t.C10 * c.c2 * A * R.h ^ 10 by positivity)
    have z6 := mul_le_mul_of_nonneg_left (hp 8 10 (by norm_num))
      (show 0 ≤ t.C10 * c.c2 * A * (1 / 2) by positivity)
    have z7 := mul_le_mul_of_nonneg_left (hp 4 5 (by norm_num)) (show 0 ≤ t.C10 * c.T * m by positivity)
    linarith
  -- 分けて足す
  have hs : ∑ n ∈ range (K + 1), pair R (K + 1) n
      ≤ ∑ n ∈ range (K + 1), (a.sw (K + 1) n + a.p1 (K + 1) n + a.p2 (K + 1) n + a.res (K + 1) n)
          + a.pe0 (K + 1)
        + ∑ k ∈ range K, (a.p4 (K + 1) k + a.p5 (K + 1) k + a.p6 (K + 1) k + a.p7 (K + 1) k
          + a.p8 (K + 1) k + a.p9 (K + 1) k + a.p10 (K + 1) k) := by
    rw [sum_range_succ' (fun n => pair R (K + 1) n),
      sum_range_succ' (fun n => a.sw (K + 1) n + a.p1 (K + 1) n + a.p2 (K + 1) n + a.res (K + 1) n)]
    have per : ∀ k ∈ range K, pair R (K + 1) (k + 1)
        ≤ (a.sw (K + 1) (k + 1) + a.p1 (K + 1) (k + 1) + a.p2 (K + 1) (k + 1) + a.res (K + 1) (k + 1))
          + (a.p4 (K + 1) k + a.p5 (K + 1) k + a.p6 (K + 1) k + a.p7 (K + 1) k
            + a.p8 (K + 1) k + a.p9 (K + 1) k + a.p10 (K + 1) k) := fun k hk => by
      have := Tb.split _ hM win k (Nat.succ_lt_succ (mem_range.mp hk)); linarith
    have s := sum_le_sum per
    rw [sum_add_distrib] at s
    have := Tb.split0 _ hM win (Nat.succ_pos K)
    linarith
  simp only [sum_add_distrib] at hs
  have n1 : 0 ≤ (t.CI + 2 * t.C1 ^ 2 * c.T * t.ν⁻¹ + 2 * t.C2 ^ 2 * c.T * t.ν⁻¹
      + 2 * t.C4 ^ 2 * c.T * t.ν⁻¹ + t.C8 * c.T
      + 2 * t.C9 ^ 2 * c.c2 ^ 2 * c.T * t.ν⁻¹
      + t.Cii * t.CP ^ 2 * c.c2 * c.T) * (R.Nsw * R.h ^ 10) := by positivity
  have n2 : 0 ≤ t.Cii * (t.CA + t.Cg) * c.c2 ^ 4 * R.h ^ 8 := by positivity
  have n3 : 0 ≤ (t.CI + t.C2 * c.T + t.C4 * c.T + t.C5 * c.T + t.C6 * c.c2 * c.T
      + t.C9 * c.c2 * c.T + t.C10 * c.T) * (√R.Nsw * R.h ^ 5 * m) := by positivity
  have n4 : 0 ≤ t.C7 * A * (R.h ^ 4 * m) := by positivity
  have n5 := mul_le_mul_of_nonneg_left xN (TabConsts.PF0_nonneg hc ht)
  have e5 : t.PF c * R.X c.p ^ 2 = t.PF0 c * R.X c.p ^ 2 + t.PF1 c * R.X c.p ^ 2 := by
    unfold TabConsts.PF; ring
  rw [← hS, e5]
  unfold TabConsts.PF0 at n5 ⊢
  unfold TabConsts.PF1 TabConsts.PM
  rw [← hA] at n5 ⊢
  linarith

/-! ## 6. `SwRow` と (J) の行 -/

/-- **表の行 → `SwRow`**（3 つの形）。`p = 4`（足す項の `h⁸ + N_替h^{10}` を `X²` で読む所だけで使う）。 -/
theorem swRow_of_tab {c : Consts} (hc : c.Valid) (hp : c.p = 4) {t : TabConsts} (ht : t.Valid)
    {a : Aux} {R : Run V} (H : Core c R) (h1 : R.h ≤ 1) (Tb : Tab c t a R) :
    SwRow c ⟨t.KA, t.CG c, t.PF c, t.PM c⟩ R :=
  ⟨layer_end_of_tab Tb, fun _ hM win => lemmaG_sum8 hc ht H h1 Tb hM win,
    fun _ hM win _ Em => pairs_of_tab hc hp ht H h1 Tb hM win Em⟩

/-- **表の行 → (J) の行**（`swRow_of_tab` と `ConvergenceChain.JRow_of_SwRow`）。
`p = 4`、`h ≤ 1`、`K_A + C_G + P_F ≤ J_F`、`P_M ≤ J_M`。 -/
theorem JRow_of_tab {c : Consts} (hc : c.Valid) (hp : c.p = 4) {t : TabConsts} (ht : t.Valid)
    (hJF : t.KA + t.CG c + t.PF c ≤ c.JF) (hJM : t.PM c ≤ c.JM) {a : Aux} {R : Run V}
    (H : Core c R) (h1 : R.h ≤ 1) (Tb : Tab c t a R) : JRow c R :=
  JRow_of_SwRow hc hp (TabConsts.swValid hc ht) hJF hJM H h1 (swRow_of_tab hc hp ht H h1 Tb)

/-! ## 7. 仮定が空でない事の例

`ConvergenceChain.exRun`（`p = 4`、`G = 0`・`N_替 = 0`）の残差の和だけを `R = h⁴` に替えた走り。表の量は、残差の分のほかは 0。
残差の分は歩 0 で `R² = h⁸`（正）、`C_R = 0`・`C_{R2} = 1`：足した `R²` の項だけで受ける。CREST の走りではない。
もう 1 つの例（`startRun`）は、残差 0・対の項が正で、始めの歩の余り `C_{R0}h⁸` だけで受ける。 -/

/-- 例の表の定数（`ν = 1`、残差の 2 次の項 `C_{R2} = 1`、ほかは 0）。 -/
noncomputable def exTab : TabConsts :=
  { ν := 1, KA := 0, CGl := 0, CS := 0, CA := 0, Cg := 0, CP := 0, Cii := 0, CI := 0, Cρ := 0,
    CR := 0, CR2 := 1, CR0 := 0, C1 := 0,
    C2 := 0, C4 := 0, C5 := 0, C6 := 0, C7 := 0, C8 := 0, C9 := 0, C10 := 0 }

theorem exTab_valid : exTab.Valid := by
  constructor <;> simp [exTab]

/-- 例の歩ごとの量（`G = 0` なので表の量は 0。残差の分だけ、歩 0 で `(h⁴)²`）。 -/
noncomputable def exAux (h : ℝ) : Aux :=
  { D := fun _ _ => 0, ρ := fun _ _ => 0, res := fun _ n => if n = 0 then (h ^ 4) ^ 2 else 0,
    cnt := fun _ => 0, sl := fun _ _ => 0, locG := fun _ _ => 0,
    locg := fun _ _ => 0, sw := fun _ _ => 0, p1 := fun _ _ => 0, p2 := fun _ _ => 0,
    pe0 := fun _ => 0, p4 := fun _ _ => 0, p5 := fun _ _ => 0, p6 := fun _ _ => 0,
    p7 := fun _ _ => 0, p8 := fun _ _ => 0, p9 := fun _ _ => 0, p10 := fun _ _ => 0 }

/-- 例の収束の鎖の定数（`exConsts 4` に、残差の線 `c₀ = 1` と `J_F = 1`）。 -/
noncomputable def exC : Consts := { exConsts 4 with c0 := 1, JF := 1 }

theorem exC_valid : exC.Valid := by
  constructor <;> simp only [exC, exConsts] <;> norm_num

/-- 例の走り（`exRun` の残差の和を `R = h⁴` に）。 -/
noncomputable def exRunR (h : ℝ) (N : ℕ) : Run ℝ := { exRun h 4 N with R := h ^ 4 }

section Example

variable {h : ℝ} {N : ℕ}

theorem exR_X : (exRun h 4 N).X 4 ≤ (exRunR h N).X 4 := by
  show h ^ (4:ℝ) + (h ^ 2) ^ 2 + 0 + √(0:ℝ) * h ^ 5 ≤ h ^ (4:ℝ) + (h ^ 2) ^ 2 + h ^ 4 + √(0:ℝ) * h ^ 5
  have : 0 ≤ h ^ 4 := by positivity
  linarith

/-- 残差を足した例も `Core` を満たす（`R` の線は `h⁴ ≤ h^{7/2}`、ほかの行は右辺の `X` が増えるだけ）。 -/
theorem exR_core (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) : Core exC (exRunR h N) := by
  have H := ex_core (p := 4) hh h1 hN
  have X0 : 0 ≤ (exRun h 4 N).X 4 := by
    rw [ex_X]; have := rpow_pos_of_pos hh (4:ℝ); positivity
  have X1 : (exRun h 4 N).X 4 ≤ (exRunR h N).X 4 := exR_X
  exact
    { h_pos := hh
      S_lo := H.S_lo
      S_hi := H.S_hi
      horizon := H.horizon
      R_nonneg := (pow_pos hh 4).le
      R_small := by
        show h ^ 4 ≤ 1 * h ^ ((5 / 2 : ℝ) + 1)
        have e4 : h ^ (4:ℝ) = h ^ 4 := by exact_mod_cast Real.rpow_natCast h 4
        rw [one_mul, ← e4]
        exact Real.rpow_le_rpow_of_exponent_ge hh h1 (by norm_num)
      Nsw_nonneg := H.Nsw_nonneg
      Nsw_small := H.Nsw_small
      b_nonneg := H.b_nonneg
      b_sum := H.b_sum
      Φ_nonneg := H.Φ_nonneg
      a_nonneg := H.a_nonneg
      step_eq := H.step_eq
      stage_eq := H.stage_eq
      ym_mem := H.ym_mem
      cm_mem := H.cm_mem
      init := by
        have a : (exRun h 4 N).Ed 0 ≤ 1 * (exRun h 4 N).X 4 := H.init
        show (exRun h 4 N).Ed 0 ≤ 1 * (exRunR h N).X 4
        linarith
      T := fun M _ _ n _ => by
        show ‖(0:ℝ) - 0‖ ≤ 0 * _
        simp
      Rem := fun M hM win m Em => by
        have a := H.Rem M hM win m Em
        have b := pow_le_pow_left₀ X0 X1 2
        have e1 : (exConsts 4).CF = 8 := rfl
        have e2 : (exConsts 4).CM = 0 := rfl
        have e3 : (exConsts 4).p = 4 := rfl
        rw [e1, e2, e3, zero_mul, zero_mul] at a
        have e4 : exC.CM * (exRunR h N).X exC.p * m = 0 := by
          show 0 * (exRunR h N).X 4 * m = 0
          rw [zero_mul, zero_mul]
        rw [e4]
        refine a.trans ?_
        have c8 : 8 * (exRun h 4 N).X 4 ^ 2 ≤ exC.CF * (exRunR h N).X exC.p ^ 2 := by
          show 8 * (exRun h 4 N).X 4 ^ 2 ≤ 8 * (exRunR h N).X 4 ^ 2
          linarith
        exact add_le_add (add_le_add (add_le_add (add_le_add le_rfl c8) le_rfl) le_rfl) le_rfl }

theorem ex_pair (M n : ℕ) : pair (exRunR h N) M n = 0 := by
  have g : (exRunR h N).G M n = 0 := ex_G (h := h) (p := 4) (N := N) M n
  unfold pair; rw [g, inner_zero_right, mul_zero]

theorem exAux_res_nonneg (M n : ℕ) : 0 ≤ (exAux h).res M n := by
  show 0 ≤ if n = 0 then (h ^ 4) ^ 2 else 0
  split_ifs <;> positivity

/-- 例の残差の分の和：歩が 1 つでも在れば `R² = (h⁴)²`。 -/
theorem exAux_res_sum {M : ℕ} (hM : 0 < M) : ∑ n ∈ range M, (exAux h).res M n = (h ^ 4) ^ 2 := by
  show ∑ n ∈ range M, (if n = 0 then (h ^ 4) ^ 2 else 0) = _
  simp [hM]

/-- 例は表の行を全部満たす。 -/
theorem ex_tab : Tab exC exTab (exAux h) (exRunR h N) := by
  have eΓ : ∀ M n, (exRunR h N).Γ M n = 0 := fun M n => by
    cases n with
    | zero => rfl
    | succ k => exact ex_G (h := h) (p := 4) (N := N) M k
  have eζ : ∀ M n, (exRunR h N).ζ M n = 0 := fun M n => ex_ζ (h := h) (p := 4) (N := N) M n
  have eAr : ∀ M n, (exRunR h N).Ar M n = exYm h 4 n * exYm h 4 n :=
    fun M n => ex_Ar (h := h) (p := 4) (N := N) M n
  refine
    { cnt_nonneg := fun _ => le_rfl
      cnt_sum := fun M _ => ?_
      ρ_sum := fun M _ _ => by simp [exAux, exTab]
      res_sum := fun M _ _ => ?_
      D_coer := fun M _ _ n _ => ?_
      D_nonneg := fun _ _ _ _ _ => le_rfl
      layerA := fun M _ _ n _ => ?_
      lemG := fun M _ _ n _ => ?_
      slip := fun M _ _ => ?_
      locG_le := fun M _ _ n _ => ?_
      locg_le := fun M _ _ n _ => ?_
      Pg := fun M _ _ => ?_
      split0 := fun M _ _ _ => ?_
      split := fun M _ _ k _ => ?_
      r_sw := fun M _ _ n _ => ?_
      r1 := fun M _ _ n _ => ?_
      r2 := fun M _ _ n _ => ?_
      r0 := fun M _ _ _ => ?_
      r4 := fun M _ _ k _ => ?_
      r5 := fun M _ _ k _ => ?_
      r6 := fun M _ _ k _ => ?_
      r7 := fun M _ _ k _ => ?_
      r8 := fun M _ _ k _ => ?_
      r9 := fun M _ _ k _ => ?_
      r10 := fun M _ _ k _ => ?_ }
  · simp [exAux, exRunR, exRun]
  · show _ ≤ 0 * _ * h ^ 4 + 1 * (h ^ 4) ^ 2 + 0 * h ^ 8
    rcases Nat.eq_zero_or_pos M with rfl | hM
    · rw [range_zero, sum_empty, zero_mul, zero_mul, zero_mul]; positivity
    · rw [exAux_res_sum hM]; linarith
  · rw [eAr]; simp only [exAux, exTab]; nlinarith [mul_self_nonneg (exYm h 4 n)]
  · rw [eΓ]; simp [exTab]
  · simp only [eΓ]; simp [exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exTab, exRunR, exRun]
  · rw [ex_pair]
    have := exAux_res_nonneg (h := h) M 0
    simp only [exAux] at this ⊢; linarith
  · rw [ex_pair]
    have := exAux_res_nonneg (h := h) M (k + 1)
    simp only [exAux] at this ⊢; linarith
  · rw [eζ]; simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]
  · simp [exAux, exTab]

end Example

/-- **空でない事**：`JRow_of_tab`・`swRow_of_tab` の仮定（表の行・`Core`・`h ≤ 1`・定数の条件）を全部満たし、
歩の数が 1 以上、誤差 `𝓔_n` がどの時刻でも正、散逸の和が正の走りが在る（`G = 0`・`N_替 = 0` の例）。
**残差の分の和は正で、`R²` の項だけで受けている**（`C_R = 0`。和 `= R² > 0`）。ほかの表の量は 0。 -/
theorem nonvacuous : ∃ (h : ℝ) (N : ℕ) (a : Aux) (R : Run ℝ), 0 < h ∧ 0 < N ∧ R.N = N ∧ R.h = h
    ∧ exTab.Valid ∧ exTab.KA + exTab.CG exC + exTab.PF exC ≤ exC.JF
    ∧ exTab.PM exC ≤ exC.JM
    ∧ Core exC R ∧ Tab exC exTab a R
    ∧ R.h ≤ exC.h0 ∧ (∀ n, 0 < R.Ed n) ∧ 0 < R.Dis N
    ∧ exTab.CR = 0 ∧ 0 < R.R ∧ ∑ n ∈ range N, a.res N n = R.R ^ 2 := by
  have va := exC_valid
  obtain ⟨h, hh⟩ : ∃ h, h = exC.h0 := ⟨_, rfl⟩
  have hpos : 0 < h := by rw [hh]; exact Consts.h0_pos va
  have h1 : h ≤ 1 := by rw [hh]; exact Consts.h0_le_one
  have h2 : 0 < h ^ 2 := pow_pos hpos 2
  have hN : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 := by
    have := Nat.floor_le (div_nonneg zero_le_one h2.le : (0:ℝ) ≤ 1 / h ^ 2)
    calc ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 / h ^ 2 * h ^ 2 :=
          mul_le_mul_of_nonneg_right this h2.le
      _ = 1 := by field_simp
  have h21 : h ^ 2 ≤ 1 := pow_le_one₀ hpos.le h1
  have Np : 0 < ⌊1 / h ^ 2⌋₊ := Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; linarith)
  refine ⟨h, ⌊1 / h ^ 2⌋₊, exAux h, exRunR h _, hpos, Np, rfl, rfl, exTab_valid, ?_, ?_,
    exR_core hpos h1 hN, ex_tab, hh.le, fun n => ?_, ex_Dis_pos (p := 4) hpos h1 Np, rfl,
    pow_pos hpos 4, exAux_res_sum Np⟩
  · simp [exTab, TabConsts.CG, TabConsts.PF, TabConsts.PF0, TabConsts.PF1, exC, exConsts]
  · simp [exTab, TabConsts.PM, exC, exConsts]
  · have e : (exRunR h ⌊1 / h ^ 2⌋₊).Ed n = exY h 4 n :=
      ex_Ed (p := 4) (N := ⌊1 / h ^ 2⌋₊) hpos h1 n
    exact (ex_Y_pos hpos h1 n).trans_eq e.symm

/-! ### 始めの歩の例（`R = 0`・`G ≠ 0`）

`V = ℝ`、歩は 1 つ、`τ = h²`。段の空間は全部、終わりの空間は 0 なので `G_1 = c_1 = −h⁵`（0 でない）。始めの場は `y_0 = h⁴` で、
始めの空間も 0 と読めば、`y_0` の全部が拘束の外れ（`κ_0 = h⁴`、`κ_0² = h⁸`）。残差は 0。対の項は `2h⁵(h⁴ + h⁵) > 0`。
欄の `C_{R0}h⁸` のほかの受け手（`r0`・`r1` など）は、例では定数 0 に取った（受け手がほかに無い事の証明ではない）。CREST の走りではない。 -/

/-- 始めの歩の例の走り。 -/
noncomputable def startRun (h : ℝ) : Run ℝ :=
  { h := h, τ := h ^ 2, N := 1, R := 0, Nsw := 0, Zm := fun _ => ⊤, Z1 := fun _ => ⊥,
    y := fun n => if n = 0 then h ^ 4 else 0, ym := fun _ => h ^ 4, q' := fun _ => 0,
    a := fun _ => LinearMap.mul ℝ ℝ, L := fun _ => (-(h ^ 2 / 2 * h ^ 4)) • LinearMap.id,
    Φ := fun _ => 0, b := fun _ => 0, c := fun _ n => if n = 0 then 0 else -h ^ 5,
    cm := fun _ _ => 0, c1 := fun _ _ => -h ^ 5, g := fun _ _ => 0, G0 := fun _ => 0 }

/-- 例の収束の鎖の定数。 -/
noncomputable def startC : Consts := { exConsts 4 with JF := 7 }

theorem startC_valid : startC.Valid := by
  constructor <;> simp only [startC, exConsts] <;> norm_num

/-- 例の表の定数（`C_{R0} = 4`。`C_R = C_{R2} = 0`）。 -/
noncomputable def startTab : TabConsts :=
  { ν := 1, KA := 1, CGl := 1, CS := 1, CA := 0, Cg := 0, CP := 0, Cii := 0, CI := 0, Cρ := 0,
    CR := 0, CR2 := 0, CR0 := 4, C1 := 0,
    C2 := 0, C4 := 0, C5 := 0, C6 := 0, C7 := 0, C8 := 0, C9 := 0, C10 := 0 }

theorem startTab_valid : startTab.Valid := by
  constructor <;> simp [startTab]

/-- 例の歩ごとの量（残差の分が、対の項そのもの）。 -/
noncomputable def startAux (h : ℝ) : Aux :=
  { D := fun _ _ => 0, ρ := fun _ _ => 0, res := fun M n => pair (startRun h) M n,
    cnt := fun _ => 0, sl := fun _ _ => h ^ 10, locG := fun _ _ => 0,
    locg := fun _ _ => 0, sw := fun _ _ => 0, p1 := fun _ _ => 0, p2 := fun _ _ => 0,
    pe0 := fun _ => 0, p4 := fun _ _ => 0, p5 := fun _ _ => 0, p6 := fun _ _ => 0,
    p7 := fun _ _ => 0, p8 := fun _ _ => 0, p9 := fun _ _ => 0, p10 := fun _ _ => 0 }

section Start

variable {h : ℝ}

theorem start_P (n : ℕ) (v : ℝ) : ((startRun h).Z1 n).starProjection v = 0 := by
  have m : ((startRun h).Z1 n).starProjection v ∈ (startRun h).Z1 n :=
    Submodule.starProjection_apply_mem _ v
  exact (Submodule.mem_bot ℝ).mp m

theorem start_G (M n : ℕ) : (startRun h).G M n = -h ^ 5 := by
  unfold Run.G; rw [start_P, sub_zero]; rfl

theorem start_u0 (M : ℕ) : (startRun h).u M 0 = h ^ 4 := by
  show (if (0:ℕ) = 0 then h ^ 4 else 0) - (if (0:ℕ) = 0 then (0:ℝ) else -h ^ 5) = _
  simp

theorem start_em (M n : ℕ) : (startRun h).em M n = h ^ 4 := by
  show h ^ 4 - (0:ℝ) = _
  rw [sub_zero]

theorem start_r0 (M : ℕ) : (startRun h).r' M 0 = h ^ 5 := by
  show (2:ℝ) • (0:ℝ) - (if (0:ℕ) = 0 then (0:ℝ) else -h ^ 5) - -h ^ 5 - 0 = _
  simp

/-- 例の対の項（歩 0）は `2h⁵(h⁴ + h⁵)`。 -/
theorem start_pair (M : ℕ) : pair (startRun h) M 0 = 2 * h ^ 9 + 2 * h ^ 10 := by
  have e : (startRun h).e M 0 = h ^ 4 := by
    unfold Run.e; rw [start_u0]; show h ^ 4 + (0:ℝ) = _; rw [add_zero]
  unfold pair
  rw [start_em, e, start_r0, start_G, ex_inner, smul_eq_mul]
  ring

theorem start_Ar (M n : ℕ) : (startRun h).Ar M n = h ^ 4 * h ^ 4 := by
  unfold Run.Ar; rw [start_em]; rfl

theorem start_X : (startRun h).X 4 = h ^ 4 + (h ^ 2) ^ 2 := by
  have e4 : h ^ (4:ℝ) = h ^ 4 := by exact_mod_cast Real.rpow_natCast h 4
  show h ^ (4:ℝ) + (h ^ 2) ^ 2 + 0 + √(0:ℝ) * h ^ 5 = _
  rw [Real.sqrt_zero, e4]; ring

theorem start_Ed_pos (hh : 0 < h) (n : ℕ) : 0 < (startRun h).Ed n := by
  have ne : (startRun h).u n n ≠ 0 := by
    cases n with
    | zero => rw [start_u0]; positivity
    | succ k =>
      show (if k + 1 = 0 then h ^ 4 else 0) - (if k + 1 = 0 then (0:ℝ) else -h ^ 5) ≠ 0
      rw [ite_eq_right (Nat.succ_ne_zero k), ite_eq_right (Nat.succ_ne_zero k), zero_sub, neg_neg]
      positivity
  have p : 0 < ‖(startRun h).u n n‖ := norm_pos_iff.mpr ne
  show 0 < √(‖(startRun h).u n n‖ ^ 2 + 0)
  positivity

/-- 1 歩の残りの項 `S_0 = 2h⁹ + 3h^{10}`。 -/
theorem start_S (M : ℕ) : (startRun h).S M 0 = 2 * h ^ 9 + 3 * h ^ 10 := by
  have x : (startRun h).x M 0 = h ^ 4 := by
    unfold Run.x; rw [start_em, start_u0, smul_eq_mul]; ring
  have d : (startRun h).d M 0 = 0 := by
    show -h ^ 5 - (if 0 + 1 = 0 then (0:ℝ) else -h ^ 5) = 0
    simp
  have q : (startRun h).q' 0 = 0 := rfl
  have a0 : (startRun h).a 0 ((startRun h).cm M 0) (h ^ 4) = 0 := by
    show (0:ℝ) * h ^ 4 = 0
    rw [zero_mul]
  have L0 : (startRun h).L 0 (h ^ 4) = -(h ^ 2 / 2 * h ^ 4) * h ^ 4 := rfl
  have c0 : (startRun h).cm M 0 - (startRun h).c M 0 = 0 := by
    show (0:ℝ) - (if (0:ℕ) = 0 then (0:ℝ) else -h ^ 5) = 0
    simp
  unfold Run.S
  rw [start_em, a0, L0, c0, x, start_r0, start_P, start_P, d, q, add_zero, inner_zero_left,
    inner_zero_left, inner_zero_right, norm_zero, ex_inner, Real.norm_eq_abs, sq_abs]
  ring

theorem start_core (hh : 0 < h) (h1 : h ≤ 1) : Core startC (startRun h) := by
  have h4 : 0 < h ^ 4 := pow_pos hh 4
  refine
    { h_pos := hh
      S_lo := (one_mul _).le
      S_hi := (one_mul _).ge
      horizon := ?_
      R_nonneg := le_refl (0:ℝ)
      R_small := ?_
      Nsw_nonneg := le_refl (0:ℝ)
      Nsw_small := ?_
      b_nonneg := fun _ => le_refl (0:ℝ)
      b_sum := ?_
      Φ_nonneg := fun _ => le_refl (0:ℝ)
      a_nonneg := fun _ v => mul_self_nonneg v
      step_eq := ?_
      stage_eq := ?_
      ym_mem := fun _ _ => Submodule.mem_top
      cm_mem := fun _ _ _ _ => Submodule.mem_top
      init := ?_
      T := ?_
      Rem := ?_ }
  · show ((1:ℕ):ℝ) * h ^ 2 ≤ 1
    rw [Nat.cast_one, one_mul]; exact pow_le_one₀ hh.le h1
  · show (0:ℝ) ≤ 0 * _
    rw [zero_mul]
  · show √(0:ℝ) * h ^ 5 ≤ 0 * _
    rw [Real.sqrt_zero, zero_mul, zero_mul]
  · show ∑ _n ∈ range 1, (0:ℝ) ≤ 0
    exact le_of_eq sum_const_zero
  · intro n _
    rw [start_P]
    show (if n + 1 = 0 then h ^ 4 else 0) = (0:ℝ) + 0
    simp
  · intro n hn v _
    have n0 : n = 0 := Nat.lt_one_iff.mp hn
    subst n0
    show ⟪h ^ 4 - (if (0:ℕ) = 0 then h ^ 4 else 0), v⟫_ℝ + h ^ 2 / 2 * (h ^ 4 * v)
      + -(h ^ 2 / 2 * h ^ 4) * v = 0
    rw [ite_eq_left rfl, sub_self, inner_zero_left]; ring
  · show √(‖(startRun h).u 0 0‖ ^ 2 + 0) ≤ 1 * (startRun h).X 4
    rw [start_u0, start_X, add_zero, Real.norm_of_nonneg h4.le, Real.sqrt_sq h4.le, one_mul]
    exact le_add_of_nonneg_right (sq_nonneg _)
  · intro M hM _ n hn
    have n0 : n = 0 := Nat.lt_one_iff.mp (hn.trans_le hM)
    subst n0
    show ‖(if (0:ℕ) = 0 then (0:ℝ) else -h ^ 5) - (if (0:ℕ) = 0 then (0:ℝ) else -h ^ 5)‖ ≤ 0 * _
    rw [sub_self, norm_zero, zero_mul]
  · intro M hM _ m _
    have a0 : 0 ≤ ∑ n ∈ range M, (startRun h).Ar M n :=
      sum_nonneg fun n _ => by rw [start_Ar]; positivity
    have z0 : 0 ≤ ∑ n ∈ range M, ‖(startRun h).ζ M n‖ ^ 2 := sum_nonneg fun _ _ => sq_nonneg _
    have t0 := mul_nonneg (sq_nonneg h) a0
    have lhs : ∑ n ∈ range M, ((startRun h).S M n + ((0:ℝ) - 0)) ≤ 8 * h ^ 8 := by
      rcases Nat.le_one_iff_eq_zero_or_eq_one.mp hM with rfl | rfl
      · rw [range_zero, sum_empty]; positivity
      · rw [sum_range_one, start_S]
        have p9 : h ^ 9 ≤ h ^ 8 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
        have p10 : h ^ 10 ≤ h ^ 8 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
        linarith [pow_pos hh 8]
    have X2 : h ^ 8 ≤ (startRun h).X 4 ^ 2 := by
      rw [start_X]
      calc h ^ 8 = (h ^ 4) ^ 2 := by ring
        _ ≤ _ := pow_le_pow_left₀ h4.le (le_add_of_nonneg_right (sq_nonneg _)) 2
    show ∑ n ∈ range M, ((startRun h).S M n + ((0:ℝ) - 0))
      ≤ 1 / 2 * (h ^ 2 * ∑ n ∈ range M, (startRun h).Ar M n)
        + 1 / 4 * ∑ n ∈ range M, ‖(startRun h).ζ M n‖ ^ 2 + 8 * (startRun h).X 4 ^ 2
        + 0 * (startRun h).X 4 * m + 0 * h ^ (1:ℝ) * m ^ 2
        + 0 * ∑ n ∈ range M, (h ^ 2 + 0) * (startRun h).Emx M n ^ 2
    simp only [zero_mul, add_zero]
    exact (lhs.trans (mul_le_mul_of_nonneg_left X2 (by norm_num))).trans
      (le_add_of_nonneg_left (add_nonneg (mul_nonneg (by norm_num) t0) (mul_nonneg (by norm_num) z0)))

/-- 始めの歩の例は、表の行を全部満たす。 -/
theorem start_tab (hh : 0 < h) (h1 : h ≤ 1) : Tab startC startTab (startAux h) (startRun h) := by
  have p9 : h ^ 9 ≤ h ^ 8 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
  have p10 : h ^ 10 ≤ h ^ 8 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
  have p109 : h ^ 10 ≤ h ^ 9 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
  have p8 := pow_pos hh 8
  have p100 := pow_pos hh 10
  have g2 : ‖(-h ^ 5 : ℝ)‖ ^ 2 = h ^ 10 := by rw [Real.norm_eq_abs, sq_abs]; ring
  have Γ1 : ∀ M n, (startRun h).Γ M (n + 1) = -h ^ 5 := fun M n => start_G M n
  have Γ0 : ∀ M, (startRun h).Γ M 0 = 0 := fun _ => rfl
  have n0 : ∀ {M n : ℕ}, M ≤ (startRun h).N → n < M → n = 0 := fun hM hn =>
    Nat.lt_one_iff.mp (hn.trans_le hM)
  have no : ∀ {M k : ℕ} {P : Prop}, M ≤ (startRun h).N → k + 1 < M → P := fun hM hk =>
    absurd (n0 hM hk) (Nat.succ_ne_zero _)
  refine
    { cnt_nonneg := fun _ => le_rfl
      cnt_sum := fun M _ => by simp [startAux, startRun]
      ρ_sum := fun M _ _ => by simp [startAux, startTab]
      res_sum := fun M hM _ => ?_
      D_coer := fun M _ _ n _ => ?_
      D_nonneg := fun _ _ _ _ _ => le_rfl
      layerA := fun M _ _ n _ => ?_
      lemG := fun M hM _ n hn => ?_
      slip := fun M hM _ => ?_
      locG_le := fun M _ _ n _ => by simp [startAux, startTab]
      locg_le := fun M _ _ n _ => by simp [startAux, startTab]
      Pg := fun M _ _ => by
        rw [sum_eq_zero fun n _ => by rw [start_P]; simp]; simp [startTab]
      split0 := fun M _ _ _ => by simp [startAux]
      split := fun M hM _ k hk => no hM hk
      r_sw := fun M _ _ n _ => ?_
      r1 := fun M _ _ n _ => by simp [startAux, startTab]
      r2 := fun M _ _ n _ => by simp [startAux, startTab]
      r0 := fun M _ _ _ => by simp [startAux, startTab]
      r4 := fun M hM _ k hk => no hM hk
      r5 := fun M hM _ k hk => no hM hk
      r6 := fun M hM _ k hk => no hM hk
      r7 := fun M hM _ k hk => no hM hk
      r8 := fun M hM _ k hk => no hM hk
      r9 := fun M hM _ k hk => no hM hk
      r10 := fun M hM _ k hk => no hM hk }
  · show ∑ n ∈ range M, pair (startRun h) M n ≤ 0 * _ * (0:ℝ) + 0 * (0:ℝ) ^ 2 + 4 * h ^ 8
    rcases Nat.le_one_iff_eq_zero_or_eq_one.mp hM with rfl | rfl
    · rw [range_zero, sum_empty]; simp only [mul_zero, zero_mul, zero_add]; positivity
    · rw [sum_range_one, start_pair]; simp only [mul_zero, zero_mul, zero_add]; linarith
  · rw [start_Ar]; simp only [startAux, startTab]
    have : 0 ≤ h ^ 4 * h ^ 4 := by positivity
    linarith
  · show ‖(startRun h).Γ M n‖ ^ 2 ≤ 1 * h ^ 9
    cases n with
    | zero => rw [Γ0, norm_zero]; have := pow_pos hh 9; linarith
    | succ k => rw [Γ1, g2]; linarith
  · obtain rfl := n0 hM hn
    show ‖(startRun h).Γ M (0 + 1) - (startRun h).Γ M 0‖ ^ 2
      ≤ 1 * ((h ^ 2 / h) ^ 2 * ‖(startRun h).Γ M 0‖ ^ 2 + h ^ 10 + 0)
    rw [Γ1, Γ0, sub_zero, g2, norm_zero]
    linarith
  · show ∑ _n ∈ range M, h ^ 10 ≤ 1 * h ^ 8
    rcases Nat.le_one_iff_eq_zero_or_eq_one.mp hM with rfl | rfl
    · rw [range_zero, sum_empty]; linarith
    · rw [sum_range_one]; linarith
  · show (0:ℝ) ≤ 1 / 2 * ‖(startRun h).ζ M n‖ ^ 2 + 0 * _ + 0 * _
    simp only [zero_mul, add_zero]; positivity

end Start

/-- **空でない事（始めの歩）**：仮定を全部満たし、残差 0（`R = 0`）で、対の項の和が正・`G ≠ 0` の走りが在る。
`R` の項（`C_R h^{4.5}R + C_{R2}R²`）は 0 なので、残差の分の和（＝対の項の和）を受けるのは `C_{R0}h⁸` だけ。 -/
theorem nonvacuous_start : ∃ (h : ℝ) (a : Aux) (R : Run ℝ), 0 < h ∧ R.N = 1 ∧ R.h = h
    ∧ startTab.Valid ∧ startTab.KA + startTab.CG startC + startTab.PF startC ≤ startC.JF
    ∧ startTab.PM startC ≤ startC.JM
    ∧ Core startC R ∧ Tab startC startTab a R
    ∧ R.h ≤ startC.h0 ∧ (∀ n, 0 < R.Ed n) ∧ R.R = 0 ∧ R.G 1 0 ≠ 0
    ∧ 0 < ∑ n ∈ range R.N, pair R R.N n
    ∧ ∑ n ∈ range R.N, a.res R.N n = ∑ n ∈ range R.N, pair R R.N n := by
  have hpos : 0 < startC.h0 := Consts.h0_pos startC_valid
  have h1 : startC.h0 ≤ 1 := Consts.h0_le_one
  refine ⟨startC.h0, startAux startC.h0, startRun startC.h0, hpos, rfl, rfl, startTab_valid, ?_, ?_,
    start_core hpos h1, start_tab hpos h1, le_rfl, start_Ed_pos hpos, rfl, ?_, ?_, rfl⟩
  · simp [startTab, TabConsts.CG, TabConsts.PF, TabConsts.PF0, TabConsts.PF1, startC, exConsts]
    norm_num
  · simp [startTab, TabConsts.PM, startC, exConsts]
  · rw [start_G]; exact neg_ne_zero.mpr (pow_pos hpos 5).ne'
  · show 0 < ∑ n ∈ range 1, pair (startRun startC.h0) 1 n
    rw [sum_range_one, start_pair]; positivity

end CrestFormal.SwitchRows

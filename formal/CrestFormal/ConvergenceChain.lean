import Mathlib
import CrestFormal.CommonTarget
import CrestFormal.BudgetChain
import CrestFormal.BudgetNow
import CrestFormal.L2.Bootstrap

/-! 研究 #842（成果物 3 の段 2）：**収束の「推論の鎖」**（ノート 187 の 3.2・5・5.1・5.2 の 3〜4・6 節）。

**Lean が確かめるのは鎖だけ**：
1. 1 歩の恒等式（3.2 節の、勾配の分 `g` つきの形）を `CommonTarget.identity` から導き、2 項めを
   `CommonTarget.stage_term` で散逸 `−2τa(e_m,e_m)` と残りに替える。終わりの残差 `q′_n` と相手の取り替え `d_n` を足す。
2. 残りの項の上界（仮定 `Core.Rem`・`JRow`。中の解析は紙の札のまま）から、歩の和。
3. 最大に掛かる項を吸い、離散の Grönwall（`L2.Gronwall.sum_form` を通る `L2.Bootstrap.induction_closes`）。
4. 帰納：「前の歩の `𝓔_k ≤ K·X`」から窓 `𝓔_k ≤ ε·h^q` が出る所（`window_of_bound`。`h ≤ h₀` はここと、
   `h^θ·max𝓔²` を吸う所だけで使う）。`K = Consts.K`・`h₀ = Consts.h0` は定数だけの式で、走りの全称の前に在る。
5. 結論 `max_n 𝓔_n ≤ K·X`、`τΣa(e_m,e_m) + ¼Σ‖ζ′‖² ≤ K_D·X²`、`X = h^p + τ² + R + N_替^{1/2}h⁵`（`p` は変数、
   `N_替` ＝結びの表が替わる〔場所・歩〕の総数）。
6. 名前つきの仮定 `N_替 ≤ C h^{−2}`（**(E2) の帰結**：187 の 5.2 節。`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る。
   (E2) そのものから出る所は、名前つきの仮定 (i)(ii) と 1 つの角を読む場所の有界（`c_表`）の下で、`swCount` の限りとして `SwitchCount.inWin_of_E2`（紙の `N_替` との比は (99)））。`N_替` で書いた紙の行（`SwRow`：端の層・補題 G の和・対の項の和）から、
   5.2 節の 3 の等式（`Run.pair_identity`・`Run.J_sum_identity`）で (J) の行を導く。**1 本の定理 `convergence_count`**
   （数え `N_替 ≤ C h^{−κ}` ⇒ `h^{5−κ/2}`）の 2 つの系が、(E2)（κ = 2）の 4 次と、(E2) なし（κ = 3）の 3.5 次。
   どちらの数えも、紙では帰納の窓の下の文（(E2) なしの側は 187 の【出 5】）。窓の中だけで仮定する形は 6c 節で、窓の字の無い数えを置く文は、
   橋 `core_of_win_E2`・`core_of_win_noE2` を通して実の総数で当てる。
   紙の 5.2 節の 4 の「(E2) なし」の道（`−2⟨ζ′,G⟩ − ‖ζ′‖² ≤ −½‖ζ′‖² + 2‖G‖²`）は `convergence_noE2`。
7. 段 1（`BudgetChain`）の入力 (N1)(N2) へのつなぎ。**主な文は `crest_budget_Ω`**（#1009）：点の写しの残りの和 `Σ_nΩ_n` に条件を置かず、
   全部の箱 `F ≤ C h^q + C₇h^{−1}Σ_nΩ_n`、最大の箱 `|Q_e| ≤ C h^{q−1/2} + C₇h^{−1}Σ_nΩ_n^∞`。系は、①`Σ_nΩ_n ≤ C_Ω·R`（R は残差の和）だけで読む
   `crest_budget_R`（全部の箱 3 次・2.5 次）、②(Z3) を足した**丸めの和の仮定つき**の `crest_budget`・`crest_budget_E2`・`crest_budget_noE2`。
   `q` ＝曲線の誤差の入力 (N3) の次数。**今の仮定で言えるのは `q = p_b − 1`（(E2) ⇒ 全部の箱 3 次、(E2) なし ⇒ 2.5 次）**で、
   その (N3) は段 2 の結論から出す（`crest_N3_now`）。`q = p_b − 1/2`（3.5 次・3 次）は、証明の無い仮定 (β₂)（192 の 14 節、Issue #892）の下。
   主な文と系①は、(Z3) を仮定しない。系②は、欄 (Z3) `Σ_nΩ_n ≤ K_Ωh^{p_b+1/2}` を仮定する（3 次・2.5 次には余分に強い。(β₂) の下の
   3.5 次・3 次には要る）。192 の行は 2 相の粘性が同じ時の物。
   帯の箱は入れない。**`LocalMaxΩ`・`LocalMax` の最大の箱の読みは仮定つき**（(Z2) の最大の列 `Σ_n J_n^∞ ≤ K_J h^{p_b}` を仮定。今の入力からは
   出ない：192 の 9 節）。その列を使わない読みは `BudgetNowLink.lean` の `crest_budget_direct_Ω`（丸めの項の数の条件は、そこの注）。

項ごとの上界（準補間・射影の有界・則の誤差・逆不等式・補題 A・補題 G・Korn・(E2) の数え）は、どれも仮定で、
今の CREST がそれを満たす事は Lean の外。**結論の字（`max𝓔 ≤ K·X` と散逸の和の上界）そのものは、どの仮定の欄にも無い。
ただし、仮定 `Core.Rem`（歩の和の 1 行）は、結論と同じ強さに当たる**（(E2) つきの `p = 4` では、(J) の行を足した物で。
`Run.energy_sum` の等式で、`Rem` と (J) の行は、歩の和のエネルギーの不等式と同じ：台帳 `docs/theory/deps.yaml` の頭の「lean の限り」）。
Lean が確かめたのは、1 歩の行の和が閉じるという仮定から、誤差が閉じる形へつなぐ推論までで、1 歩ごとの中身の証明は 187
（仮定の右辺の `m`・`𝓔_n` は、その視野の和の中の量で、定数は窓の定数 ε に依らない）。

- 1 節：1 歩の恒等式。 2 節：定数・走りの量。 3 節：1 歩と歩の和（等式）。 4 節：仮定。
- 5 節：窓と、視野ごとの不等式。 6 節：定理（帰納）と系。 6b 節：`N_替` の形の 1 本の定理と 2 つの系。
  6c 節：`N_替` と `Σb_n` の限りを、窓の中だけで仮定する形（`core_of_win_E2`・`core_of_win_noE2` が、`convergence_count_E2`・`convergence_count_noE2` とその下流の仮定を、輪なしに出す）。
- 7 節：段 1 へのつなぎ。 8 節：空でない事。 -/

namespace CrestFormal.ConvergenceChain

open Finset Real
open scoped InnerProductSpace
open Submodule

/-! ## 1. 1 歩の恒等式（187 の 3.2 節） -/

section Identity

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- **3.2 節の 1 歩の式（勾配の分 `g` つき）**。`CommonTarget.identity`（`g = 0` の形）に `r = r′ + g` を入れて導く。
`u = y_n − c_n`、`e_m = y_m − c_m`、`x = 2e_m − u`、`r′ = 2c_m − c_n − c_{n+1} − g`、`G = (1−P)c_{n+1}`、
`ζ′ = (1−P)(x + r′) − G`：
`‖P(2y_m − y_n) − c_{n+1}‖² = ‖u‖² + 4⟨e_m − u, e_m⟩ + 2⟨x,r′⟩ + ‖r′‖² − 2⟨ζ′,G⟩ − ‖ζ′‖² + 2⟨P(x+r′),Pg⟩ + ‖Pg‖²`。 -/
theorem identity_g (Z1 : Submodule ℝ V) [Z1.HasOrthogonalProjection] (yn ym cn cm c1 g u em x r' G ζ : V)
    (hu : u = yn - cn) (hem : em = ym - cm) (hx : x = (2:ℝ) • em - u)
    (hr : r' = (2:ℝ) • cm - cn - c1 - g) (hG : G = c1 - Z1.starProjection c1)
    (hζ : ζ = (x + r') - Z1.starProjection (x + r') - G) :
    ‖Z1.starProjection ((2:ℝ) • ym - yn) - c1‖ ^ 2
      = ‖u‖ ^ 2 + 4 * ⟪em - u, em⟫_ℝ + 2 * ⟪x, r'⟫_ℝ + ‖r'‖ ^ 2 - 2 * ⟪ζ, G⟫_ℝ - ‖ζ‖ ^ 2
        + 2 * ⟪Z1.starProjection (x + r'), Z1.starProjection g⟫_ℝ + ‖Z1.starProjection g‖ ^ 2 := by
  have h0 := CommonTarget.identity Z1 yn ym cn cm c1
  dsimp only at h0
  rw [← hu, ← hem, ← hx, ← hG] at h0
  have er : (2:ℝ) • cm - cn - c1 = r' + g := by rw [hr]; abel
  rw [er] at h0
  obtain ⟨gp, hgp⟩ : ∃ gp, gp = g - Z1.starProjection g := ⟨_, rfl⟩
  obtain ⟨wp, hwp⟩ : ∃ wp, wp = (x + r') - Z1.starProjection (x + r') := ⟨_, rfl⟩
  have zz : x + (r' + g) - Z1.starProjection (x + (r' + g)) - G = ζ + gp := by
    rw [hζ, hgp, ← add_assoc, map_add]; abel
  rw [zz, inner_add_right x r' g, norm_add_sq_real r' g, inner_add_left ζ gp G,
    norm_add_sq_real ζ gp] at h0
  have gpo : gp ∈ Z1ᗮ := by rw [hgp]; exact sub_starProjection_mem_orthogonal _
  have wpo : wp ∈ Z1ᗮ := by rw [hwp]; exact sub_starProjection_mem_orthogonal _
  have o1 : ⟪Z1.starProjection (x + r'), gp⟫_ℝ = 0 :=
    inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem _) gpo
  have o2 : ⟪wp, Z1.starProjection g⟫_ℝ = 0 :=
    inner_left_of_mem_orthogonal (Z1.starProjection_apply_mem _) wpo
  have o3 : ⟪Z1.starProjection g, gp⟫_ℝ = 0 :=
    inner_right_of_mem_orthogonal (Z1.starProjection_apply_mem _) gpo
  have ew : x + r' = Z1.starProjection (x + r') + wp := by rw [hwp]; abel
  have eg : g = Z1.starProjection g + gp := by rw [hgp]; abel
  have ha : ⟪x, g⟫_ℝ + ⟪r', g⟫_ℝ = ⟪x + r', g⟫_ℝ := (inner_add_left x r' g).symm
  have hb : ⟪ζ, gp⟫_ℝ = ⟪wp, gp⟫_ℝ - ⟪G, gp⟫_ℝ := by rw [hζ, ← hwp, inner_sub_left]
  have hc : ⟪x + r', g⟫_ℝ
      = ⟪Z1.starProjection (x + r'), Z1.starProjection g⟫_ℝ + ⟪wp, gp⟫_ℝ := by
    have e : ⟪x + r', g⟫_ℝ = ⟪Z1.starProjection (x + r') + wp, Z1.starProjection g + gp⟫_ℝ := by
      rw [← ew, ← eg]
    rw [e, inner_add_left, inner_add_right, inner_add_right, o1, o2]; ring
  have hd : ‖g‖ ^ 2 = ‖Z1.starProjection g‖ ^ 2 + ‖gp‖ ^ 2 := by
    have e : ‖g‖ ^ 2 = ‖Z1.starProjection g + gp‖ ^ 2 := by rw [← eg]
    rw [e, norm_add_sq_real, o3]; ring
  have cm' := real_inner_comm G gp
  linarith

end Identity

/-! ## 2. 定数と走りの量 -/

/-- 定数（h・τ・歩の数・走りに依らない数）。 -/
structure Consts where
  /-- 入力の次数 `p`（(E2) ありは 4、なしは 3.5） -/
  p : ℝ
  /-- 窓の冪 `q`（紙では 5/2：5.1 節の④、6 節の 2 行めの `h^{−5/2}𝓔 → 0`） -/
  q : ℝ
  /-- 窓の余り `μ > 0`（`q + μ ≤ p`・`q + μ ≤ 4`。定理 P の `R ≤ c₀h^{5/2+δ}` の δ） -/
  μ : ℝ
  /-- `max𝓔²` に掛かる端の項の冪 `θ > 0`（5 節の補題の端 `Ch^{3/2}max𝓔²` の 3/2） -/
  θ : ℝ
  /-- 窓の大きさ `ε`（6 節の 1〜5 行が成る小ささ） -/
  ε : ℝ
  /-- 終わりの時刻 `T` -/
  T : ℝ
  /-- (S) の下の定数 `c₁` -/
  c1 : ℝ
  /-- (S) の上の定数 `c₂` -/
  c2 : ℝ
  /-- 定理 P の残差の線の定数 `c₀`（`R ≤ c₀h^{q+μ}`） -/
  c0 : ℝ
  /-- 結びの表が替わる数の、窓の線の定数 `c_N`（`√N_替·h⁵ ≤ c_N h^{q+μ}`） -/
  cN : ℝ
  /-- Grönwall の重みの足し `Σb_n ≤ B`（5.2 節の 4 の `Σ(τ + b_n)·max_{k≤n}𝓔_k²`） -/
  B : ℝ
  /-- 始めの誤差の定数 `𝓔₀ ≤ C₀·X` -/
  C0 : ℝ
  /-- 相手の取り直しの定数（`Core.T`） -/
  CT : ℝ
  /-- `Core.Rem` の、足す項の定数 -/
  CF : ℝ
  /-- `Core.Rem` の、`X·max𝓔` の定数 -/
  CM : ℝ
  /-- `Core.Rem` の、`h^θ·max𝓔²` の定数 -/
  Ce : ℝ
  /-- `Core.Rem` の、Grönwall の項の定数 -/
  CL : ℝ
  /-- `JRow` の、足す項の定数 -/
  JF : ℝ
  /-- `JRow` の、`X·max𝓔` の定数 -/
  JM : ℝ

/-- 定数の符号と、窓の冪の関係。 -/
structure Consts.Valid (c : Consts) : Prop where
  μ : 0 < c.μ
  θ : 0 < c.θ
  ε : 0 < c.ε
  qp : c.q + c.μ ≤ c.p
  q4 : c.q + c.μ ≤ 4
  T : 0 ≤ c.T
  c1 : 0 < c.c1
  c2 : 0 ≤ c.c2
  c0 : 0 ≤ c.c0
  cN : 0 ≤ c.cN
  B : 0 ≤ c.B
  C0 : 0 ≤ c.C0
  CT : 0 ≤ c.CT
  CF : 0 ≤ c.CF
  CM : 0 ≤ c.CM
  Ce : 0 ≤ c.Ce
  CL : 0 ≤ c.CL
  JF : 0 ≤ c.JF
  JM : 0 ≤ c.JM

namespace Consts

variable (c : Consts)

/-- `1 + C_T`（視野の和の中の 𝓔 を、帰納の列の 𝓔 で読む倍率）。 -/
noncomputable def a1 : ℝ := 1 + c.CT

/-- 足す項の定数（`α·X²`）。 -/
noncomputable def α : ℝ :=
  (c.a1 * c.C0 + c.CT) ^ 2 + c.CF + c.JF + (c.CM + c.JM) * c.CT + 2 * c.Ce * c.CT ^ 2
    + 2 * c.CL * c.CT ^ 2 * (c.T + c.B)

/-- `X·max𝓔` の定数。 -/
noncomputable def β : ℝ := (c.CM + c.JM) * c.a1

/-- Grönwall の指数（重みの和の上界）。 -/
noncomputable def Λ : ℝ := 2 * c.CL * c.a1 ^ 2 * (c.T + c.B)

/-- `L2.Bootstrap.induction_closes` の `c`。 -/
noncomputable def cc : ℝ := √c.α + c.β / 2

/-- **誤差の定数 `K`**（6 節の `C₁`。窓の定数 `ε`・`q`・`μ`・`c₀`・`c₂` に依らない）。 -/
noncomputable def K : ℝ := 3 / (1 - 1 / 2) * Real.exp (c.Λ / (1 - 1 / 2)) * c.cc

/-- 散逸の定数 `K_D`。 -/
noncomputable def KD : ℝ := 2 * (c.α + (c.Λ + 1) * c.K ^ 2 + c.β ^ 2 / 2)

/-- `X ≤ s·h^{q+μ}` の `s = 1 + c₂² + c₀ + c_N`。 -/
noncomputable def s : ℝ := 1 + c.c2 ^ 2 + c.c0 + c.cN

/-- **`h₀`**：定数だけの式。1 つめは `h ≤ 1`、2 つめは帰納を閉じる窓（`K·X ≤ ε·h^q`）、
3 つめは端の項 `C_e h^θ max𝓔²` を左に吸う小ささ。歩の数・走りに依らない。 -/
noncomputable def h0 : ℝ :=
  min 1 (min ((c.ε / (c.K * c.s + 1)) ^ c.μ⁻¹) ((1 / (4 * c.Ce * c.a1 ^ 2 + 1)) ^ c.θ⁻¹))

variable {c}

theorem a1_ge (hc : c.Valid) : 1 ≤ c.a1 := by unfold a1; linarith [hc.CT]

theorem α_nonneg (hc : c.Valid) : 0 ≤ c.α := by
  have := hc.CF; have := hc.JF; have := hc.CM; have := hc.JM; have := hc.CT; have := hc.Ce
  have := hc.CL; have := hc.T; have := hc.B
  unfold α; positivity

theorem β_nonneg (hc : c.Valid) : 0 ≤ c.β := by
  have := a1_ge hc; have := hc.CM; have := hc.JM
  unfold β; positivity

theorem Λ_nonneg (hc : c.Valid) : 0 ≤ c.Λ := by
  have := hc.CL; have := hc.T; have := hc.B
  unfold Λ; positivity

theorem cc_nonneg (hc : c.Valid) : 0 ≤ c.cc := by
  have := β_nonneg hc
  unfold cc; positivity

theorem K_nonneg (hc : c.Valid) : 0 ≤ c.K := by
  have := cc_nonneg hc
  unfold K; positivity

theorem KD_nonneg (hc : c.Valid) : 0 ≤ c.KD := by
  have := α_nonneg hc; have := Λ_nonneg hc
  unfold KD; positivity

theorem s_pos (hc : c.Valid) : 0 < c.s := by
  have := hc.c0
  have := hc.cN
  unfold s; positivity

theorem h0_pos (hc : c.Valid) : 0 < c.h0 := by
  have k := K_nonneg hc
  have s := s_pos hc
  have e := hc.ε
  have := hc.Ce
  unfold h0
  refine lt_min one_pos (lt_min (rpow_pos_of_pos ?_ _) (rpow_pos_of_pos ?_ _)) <;> positivity

theorem h0_le_one : c.h0 ≤ 1 := by unfold h0; exact min_le_left _ _

theorem h0_le_win : c.h0 ≤ (c.ε / (c.K * c.s + 1)) ^ c.μ⁻¹ := by
  unfold h0; exact (min_le_right _ _).trans (min_le_left _ _)

theorem h0_le_end : c.h0 ≤ (1 / (4 * c.Ce * c.a1 ^ 2 + 1)) ^ c.θ⁻¹ := by
  unfold h0; exact (min_le_right _ _).trans (min_le_right _ _)

end Consts

/-- **`max_{k<n}f_k`**（歩 `n` を含まない、前の歩だけの最大。`n = 0` は前の歩が無いので 0）。187 の 6 節の 4′ 行の `max_{k<n}𝓔_k`。 -/
noncomputable def prevMax (f : ℕ → ℝ) : ℕ → ℝ
  | 0 => 0
  | n + 1 => partialSups f n

theorem prevMax_nonneg {f : ℕ → ℝ} (hf : ∀ k, 0 ≤ f k) : ∀ n, 0 ≤ prevMax f n
  | 0 => le_rfl
  | n + 1 => (hf 0).trans (le_partialSups_of_le f (Nat.zero_le n))

/-- 前の歩が全部 `≤ m` なら、`max_{k<n}f_k ≤ m`（歩 `n` は問わない）。 -/
theorem prevMax_le {f : ℕ → ℝ} {m : ℝ} (m0 : 0 ≤ m) : ∀ n, (∀ k < n, f k ≤ m) → prevMax f n ≤ m
  | 0, _ => m0
  | _ + 1, H => partialSups_le _ _ _ fun k hk => H k (Nat.lt_succ_of_le hk)

/-- 走りの量。場は 1 つの内積の空間 `V` の元（配置を移す運びは等長と見なす：`StepTheorem` と同じ読み）。
相手 `c`・`cm`・`c1`・`g` は**視野 `M`（和を取る歩の数）ごと**に在る（187 の 6 節の 6′ 行：
`𝓔_M` を抑える時は歩 0〜M−1 を足し、相手の準補間は先の配置を読むので、M を増やすと取り直す）。
数値解 `y`・`ym` と空間は視野に依らない。 -/
structure Run (V : Type*) [NormedAddCommGroup V] [InnerProductSpace ℝ V] where
  /-- 格子の幅 -/
  h : ℝ
  /-- 刻み -/
  τ : ℝ
  /-- 歩の数（歩 `n = 0, …, N−1`） -/
  N : ℕ
  /-- 反復の打ち切りと丸めの残差の和（5.1 節の `R`。接線の残差の和 `Σ‖σ_n·t‖_{H¹}` と、像の曲線の標本の反復の残り
  `Σ‖ω_n^Γ‖_{L²(Γ)}` を含む。ここでは数 1 つ） -/
  R : ℝ
  /-- 結びの表が替わる（場所・歩）の総数 `N_替`（187 の 5.2 節）。`N_替 ≤ C h^{−2}` は **(E2) の帰結**（187 の 5.2 節。
  `R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る：6c 節）で、
  (E2) そのもの（悪い〔角・歩〕の総数 `≤ C_* h^{−2}`：厳密な界面と格子だけの条件）から出る所は、名前つきの仮定 (i)(ii) と 1 つの角を読む場所の有界（`c_表`）の下で、`swCount` の限りとして `SwitchCount.inWin_of_E2`（紙の `N_替` との比は (99)）。 -/
  Nsw : ℝ
  /-- 歩 `n` の段の空間 `Z_m` -/
  Zm : ℕ → Submodule ℝ V
  /-- 歩 `n` の終わりの空間 `Z_{n+1}` -/
  Z1 : ℕ → Submodule ℝ V
  /-- 終わりの空間への直交射影が在る -/
  [proj : ∀ n, (Z1 n).HasOrthogonalProjection]
  /-- 歩の端の数値解 `y_n`（`n = 0, …, N`） -/
  y : ℕ → V
  /-- 歩 `n` の段の数値解 `y_m` -/
  ym : ℕ → V
  /-- 終わりの射影の残差 `q′_n`（5.1 節。残差が無ければ 0） -/
  q' : ℕ → V
  /-- 歩 `n` の粘性の形 `a_n(·,·)` -/
  a : ℕ → V →ₗ[ℝ] V →ₗ[ℝ] ℝ
  /-- 段の式の残りの線形の項 `L_n`（界面の力・Θ・求積・段の残差 `ρ_n`） -/
  L : ℕ → V →ₗ[ℝ] ℝ
  /-- 𝓔² の界面の分 `Φ_n`（`γ‖∂_sν‖²` など） -/
  Φ : ℕ → ℝ
  /-- Grönwall の重みの足し `b_n`（Θ の継ぎ目。5.2 節の 4。残差が在る時は、点の写像の残りの継ぎ目の比 `Ch^{−2}‖ω_n‖` もここ） -/
  b : ℕ → ℝ
  /-- 視野 `M` の和が時刻 `n` で使う相手 `c_n`（歩 `n−1` の終わりの取り替えの後） -/
  c : ℕ → ℕ → V
  /-- 視野 `M`、歩 `n` の段の相手 `c_m` -/
  cm : ℕ → ℕ → V
  /-- 視野 `M`、歩 `n` の終わりの相手 `c_{n+1}`（取り替えの前） -/
  c1 : ℕ → ℕ → V
  /-- 視野 `M`、歩 `n` の勾配の分 `g_n`（3.1 節） -/
  g : ℕ → ℕ → V
  /-- 視野 `M` の、始めの層 `G_0`（`(1−P_0)c_0`） -/
  G0 : ℕ → V

attribute [instance] Run.proj

namespace Run

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V)

/-- 結論の右辺の量 `X = h^p + τ² + R + N_替^{1/2}h⁵`（定理 P の右辺 `h^p + τ² + R` に、
結びの表が替わる数の項を足した物：D1 #842 8077653377 の 1 節の `𝓔 ≤ C(h⁴ + N_替^{1/2}h⁵)`）。 -/
noncomputable def X (p : ℝ) : ℝ := R.h ^ p + R.τ ^ 2 + R.R + √R.Nsw * R.h ^ 5

/-- `u_n = y_n − c_n` -/
def u (M n : ℕ) : V := R.y n - R.c M n

/-- `e_m = y_m − c_m` -/
def em (M n : ℕ) : V := R.ym n - R.cm M n

/-- `x = 2e_m − u_n` -/
def x (M n : ℕ) : V := (2:ℝ) • R.em M n - R.u M n

/-- `r′ = 2c_m − c_n − c_{n+1} − g` -/
def r' (M n : ℕ) : V := (2:ℝ) • R.cm M n - R.c M n - R.c1 M n - R.g M n

/-- `G = (1−P)c_{n+1}` -/
noncomputable def G (M n : ℕ) : V := R.c1 M n - (R.Z1 n).starProjection (R.c1 M n)

/-- `ζ′ = (1−P)(x + r′) − G` -/
noncomputable def ζ (M n : ℕ) : V :=
  (R.x M n + R.r' M n) - (R.Z1 n).starProjection (R.x M n + R.r' M n) - R.G M n

/-- 歩の終わりの相手の取り替え `d_n = c_{n+1}（前）− c_{n+1}（後）`（3.4 節）。 -/
def d (M n : ℕ) : V := R.c1 M n - R.c M (n + 1)

/-- `J_n = −2⟨ζ′,G⟩ − ‖ζ′‖²`（5.2 節）。 -/
noncomputable def J (M n : ℕ) : ℝ := -2 * ⟪R.ζ M n, R.G M n⟫_ℝ - ‖R.ζ M n‖ ^ 2

/-- 散逸 `a_n(e_m, e_m)`。 -/
def Ar (M n : ℕ) : ℝ := R.a n (R.em M n) (R.em M n)

/-- **残りの項の全部** `S_n`（1 歩の等式で、散逸と `J_n` のほかに残る物）：
粘性の整合 `−2τa(c_m,e_m)`、力・Θ・求積・段の残差 `−4L(e_m)`、相手の動き `−4⟨c_m − c_n, e_m⟩`、
`2⟨x,r′⟩ + ‖r′‖²`、勾配の分 `2⟨P(x+r′),Pg⟩ + ‖Pg‖²`、終わりの残差と取り替え
`2⟨P(2y_m − y_n) − c_{n+1}, q′ + d⟩ + ‖q′ + d‖²`。 -/
noncomputable def S (M n : ℕ) : ℝ :=
  -2 * R.τ * R.a n (R.cm M n) (R.em M n) - 4 * R.L n (R.em M n)
    - 4 * ⟪R.cm M n - R.c M n, R.em M n⟫_ℝ + 2 * ⟪R.x M n, R.r' M n⟫_ℝ + ‖R.r' M n‖ ^ 2
    + 2 * ⟪(R.Z1 n).starProjection (R.x M n + R.r' M n), (R.Z1 n).starProjection (R.g M n)⟫_ℝ
    + ‖(R.Z1 n).starProjection (R.g M n)‖ ^ 2
    + 2 * ⟪(R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) - R.c1 M n, R.q' n + R.d M n⟫_ℝ
    + ‖R.q' n + R.d M n‖ ^ 2

/-- `𝓔² = ‖u_n‖² + Φ_n`（視野 `M` の相手で）。 -/
noncomputable def Esq (M n : ℕ) : ℝ := ‖R.u M n‖ ^ 2 + R.Φ n

/-- 視野 `M` の和の中の `𝓔_n`。 -/
noncomputable def En (M n : ℕ) : ℝ := √(R.Esq M n)

/-- **帰納の列** `𝓔_n`：視野 `n` の和の終わりの誤差（6′ 行の「歩 n−1 の終わりの取り替えはしない」相手）。 -/
noncomputable def Ed (n : ℕ) : ℝ := R.En n n

/-- **`max_{k≤n}𝓔_k`（視野 `M` の和の中の列）**。187 の Θ の行と 3.5 節・5.2 節の 4 の `Στ·max_{k≤n}𝓔_k²` が読む量：
予測の曲線の節点の間隔が、前の歩の誤差の全部に依るので、Gronwall の和に `𝓔_n` だけでなく前の歩の最大が入る。 -/
noncomputable def Emx (M n : ℕ) : ℝ := partialSups (fun k => R.En M k) n

/-- **`M_n = max_{k≤n}𝓔^{(k)}_k`**（帰納の列の最大。187 の 6 節の 6′ 行の末：「6 行めの Gronwall は、自分の視野の列について取る」）。 -/
noncomputable def Edm (n : ℕ) : ℝ := partialSups (fun k => R.Ed k) n

/-- 視野 `M` の散逸の和 `τΣa(e_m,e_m) + ¼Σ‖ζ′‖²`。 -/
noncomputable def Dis (M : ℕ) : ℝ :=
  R.τ * ∑ n ∈ range M, R.Ar M n + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2

/-- **窓**（帰納の仮定が使われる形）：前の歩の全部で `𝓔_k ≤ ε·h^q`。 -/
def Win (ε q : ℝ) (M : ℕ) : Prop := ∀ k < M, R.Ed k ≤ ε * R.h ^ q

/-! ## 3. 1 歩と歩の和（等式） -/

/-- **1 歩の等式**：`‖u_{n+1}‖² = ‖u_n‖² − 2τa(e_m,e_m) + J_n + S_n`。
`identity_g`（＝`CommonTarget.identity`）と `CommonTarget.stage_term`、終わりの式、`c_m ∈ Z_m` だけから。 -/
theorem step_identity {M n : ℕ}
    (hstep : R.y (n + 1) = (R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) + R.q' n)
    (hym : R.ym n ∈ R.Zm n) (hcm : R.cm M n ∈ R.Zm n)
    (hstage : ∀ v ∈ R.Zm n, ⟪R.ym n - R.y n, v⟫_ℝ + R.τ / 2 * R.a n (R.ym n) v + R.L n v = 0) :
    ‖R.u M (n + 1)‖ ^ 2 = ‖R.u M n‖ ^ 2 - 2 * (R.τ * R.Ar M n) + R.J M n + R.S M n := by
  have e1 : R.u M (n + 1) = ((R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) - R.c1 M n)
      + (R.q' n + R.d M n) := by
    simp only [Run.u, Run.d, hstep]; abel
  have id := identity_g (R.Z1 n) (R.y n) (R.ym n) (R.c M n) (R.cm M n) (R.c1 M n) (R.g M n)
    (R.u M n) (R.em M n) (R.x M n) (R.r' M n) (R.G M n) (R.ζ M n) rfl rfl rfl rfl rfl rfl
  have st : ⟪R.em M n - R.u M n, R.em M n⟫_ℝ
      = -(R.τ / 2 * R.a n (R.ym n) (R.em M n) + R.L n (R.em M n))
        - ⟪R.cm M n - R.c M n, R.em M n⟫_ℝ :=
    CommonTarget.stage_term (R.Zm n) ((R.τ / 2) • R.a n (R.ym n) + R.L n) (R.y n) (R.ym n)
      (R.c M n) (R.cm M n) hym hcm fun v hv => by
        have := hstage v hv
        simp only [LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul]
        linarith
  have lin : R.a n (R.ym n) (R.em M n) = R.Ar M n + R.a n (R.cm M n) (R.em M n) := by
    have e : R.ym n = R.em M n + R.cm M n := by simp [Run.em]
    have : R.a n (R.ym n) (R.em M n) = R.a n (R.em M n + R.cm M n) (R.em M n) := by rw [← e]
    rw [this, map_add, LinearMap.add_apply]; rfl
  rw [lin] at st
  rw [e1, norm_add_sq_real]
  unfold Run.J Run.S
  linear_combination id + 4 * st

/-- **歩の和（等式）**：`𝓔_M² = 𝓔_0² − 2τΣa(e_m,e_m) + ΣJ_n + Σ(S_n + Φ_{n+1} − Φ_n)`（視野 `M` の相手で）。 -/
theorem energy_sum {M : ℕ}
    (hstep : ∀ n < M, R.y (n + 1) = (R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) + R.q' n)
    (hym : ∀ n < M, R.ym n ∈ R.Zm n) (hcm : ∀ n < M, R.cm M n ∈ R.Zm n)
    (hstage : ∀ n < M, ∀ v ∈ R.Zm n,
      ⟪R.ym n - R.y n, v⟫_ℝ + R.τ / 2 * R.a n (R.ym n) v + R.L n v = 0) :
    R.Esq M M = R.Esq M 0 - 2 * (R.τ * ∑ n ∈ range M, R.Ar M n) + ∑ n ∈ range M, R.J M n
      + ∑ n ∈ range M, (R.S M n + (R.Φ (n + 1) - R.Φ n)) := by
  have t : ∑ n ∈ range M, (R.Esq M (n + 1) - R.Esq M n) = R.Esq M M - R.Esq M 0 :=
    sum_range_sub (fun n => R.Esq M n) M
  have e : ∑ n ∈ range M, (R.Esq M (n + 1) - R.Esq M n)
      = ∑ n ∈ range M, (-2 * (R.τ * R.Ar M n) + R.J M n + (R.S M n + (R.Φ (n + 1) - R.Φ n))) :=
    sum_congr rfl fun n hn => by
      have hn' := mem_range.mp hn
      have := R.step_identity (hstep n hn') (hym n hn') (hcm n hn') (hstage n hn')
      unfold Run.Esq; linarith
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum] at e
  linarith

theorem Esq_nonneg (hΦ : ∀ n, 0 ≤ R.Φ n) (M n : ℕ) : 0 ≤ R.Esq M n := by
  have := hΦ n
  unfold Run.Esq; positivity

/-- 相手を替えた時の 𝓔 の三角不等式：`𝓔^{(M)}_k ≤ 𝓔^{(M′)}_k + ‖c^{(M)}_k − c^{(M′)}_k‖`。 -/
theorem En_tri (hΦ : ∀ n, 0 ≤ R.Φ n) (M M' k : ℕ) :
    R.En M k ≤ R.En M' k + ‖R.c M k - R.c M' k‖ := by
  have Φ0 := hΦ k
  have tri : ‖R.u M k‖ ≤ ‖R.u M' k‖ + ‖R.c M k - R.c M' k‖ := by
    have e : R.u M k = R.u M' k - (R.c M k - R.c M' k) := by simp only [Run.u]; abel
    rw [e]; exact norm_sub_le _ _
  have B0 := norm_nonneg (R.c M k - R.c M' k)
  have A0 := norm_nonneg (R.u M' k)
  have n0 : 0 ≤ ‖R.u M' k‖ ^ 2 + R.Φ k := by positivity
  have s := Real.sq_sqrt n0
  have sA : ‖R.u M' k‖ ≤ √(‖R.u M' k‖ ^ 2 + R.Φ k) := by
    calc ‖R.u M' k‖ = √(‖R.u M' k‖ ^ 2) := (Real.sqrt_sq A0).symm
      _ ≤ _ := Real.sqrt_le_sqrt (by linarith)
  have h1 : ‖R.u M k‖ ^ 2 ≤ (‖R.u M' k‖ + ‖R.c M k - R.c M' k‖) ^ 2 :=
    pow_le_pow_left₀ (norm_nonneg _) tri 2
  have h2 := mul_le_mul_of_nonneg_left sA B0
  unfold Run.En Run.Esq
  rw [Real.sqrt_le_left (by positivity)]
  nlinarith

theorem En_le_Emx {M k n : ℕ} (hk : k ≤ n) : R.En M k ≤ R.Emx M n :=
  le_partialSups_of_le (fun k => R.En M k) hk

theorem Emx_nonneg (M n : ℕ) : 0 ≤ R.Emx M n :=
  (Real.sqrt_nonneg (R.Esq M 0)).trans (R.En_le_Emx (Nat.zero_le n))

theorem Ed_le_Edm {k n : ℕ} (hk : k ≤ n) : R.Ed k ≤ R.Edm n :=
  le_partialSups_of_le (fun k => R.Ed k) hk

theorem Edm_nonneg (n : ℕ) : 0 ≤ R.Edm n :=
  (Real.sqrt_nonneg (R.Esq 0 0)).trans (R.Ed_le_Edm (Nat.zero_le n))

/-- 最大は、どれかの歩で取られる。 -/
theorem exists_Edm_eq (n : ℕ) : ∃ j ≤ n, R.Edm n = R.Ed j :=
  exists_partialSups_eq (fun k => R.Ed k) n

/-- 層の列 `G_n`（視野 `M`）：`Γ_0 = G0`、`Γ_{n+1} = (1−P_{n+1})c_{n+1}`（歩 `n` の終わりの層。取り替えの前）。
187 の 5.2 節の 3 の「`G_n` は物質の点で運んで読む。取り替え `d_n ∈ Z_{n+1}` は G を替えない」を、列の定めとして読む。 -/
noncomputable def Γ (M : ℕ) : ℕ → V
  | 0 => R.G0 M
  | n + 1 => R.G M n

/-- `e_n := u_n + G_n`（5.2 節の 3 の `u_n = e_n − G_n`。紙の `e_n := P_nu_n` と同じ物である事は使わない）。 -/
noncomputable def e (M n : ℕ) : V := R.u M n + R.Γ M n

/-- **5.2 節の 3 の等式**：`−2⟨ζ′_n, G_{n+1}⟩ = −2⟨2e_m − e_n + r′_n, G_{n+1}⟩ + ‖G_{n+1}‖² − ‖G_n‖² + ‖G_{n+1} − G_n‖²`。
`G_{n+1} ⊥ Z_{n+1}` と `u_n = e_n − G_n` だけから（`G_n` は何でもよい）。 -/
theorem pair_identity (M n : ℕ) :
    -2 * ⟪R.ζ M n, R.G M n⟫_ℝ
      = -2 * ⟪(2:ℝ) • R.em M n - R.e M n + R.r' M n, R.G M n⟫_ℝ
        + ‖R.G M n‖ ^ 2 - ‖R.Γ M n‖ ^ 2 + ‖R.G M n - R.Γ M n‖ ^ 2 := by
  have go : R.G M n ∈ (R.Z1 n)ᗮ := Submodule.sub_starProjection_mem_orthogonal _
  have o : ⟪(R.Z1 n).starProjection (R.x M n + R.r' M n), R.G M n⟫_ℝ = 0 :=
    Submodule.inner_right_of_mem_orthogonal ((R.Z1 n).starProjection_apply_mem _) go
  have w : R.x M n + R.r' M n
      = ((2:ℝ) • R.em M n - R.e M n + R.r' M n) + R.Γ M n := by
    simp only [Run.x, Run.e]; abel
  have z : ⟪R.ζ M n, R.G M n⟫_ℝ = ⟪R.x M n + R.r' M n, R.G M n⟫_ℝ - ‖R.G M n‖ ^ 2 := by
    unfold Run.ζ
    rw [inner_sub_left, inner_sub_left, o, real_inner_self_eq_norm_sq]; ring
  have a : ⟪R.x M n + R.r' M n, R.G M n⟫_ℝ
      = ⟪(2:ℝ) • R.em M n - R.e M n + R.r' M n, R.G M n⟫_ℝ + ⟪R.Γ M n, R.G M n⟫_ℝ := by
    rw [w]; exact inner_add_left _ _ _
  have cm : ⟪R.G M n, R.Γ M n⟫_ℝ = ⟪R.Γ M n, R.G M n⟫_ℝ := real_inner_comm _ _
  rw [z, a, norm_sub_sq_real, cm]; ring

/-- **(J) の和の等式**：`ΣJ_n = −Σ‖ζ′_n‖² − 2Σ⟨2e_m − e_n + r′_n, G_{n+1}⟩ + ‖G_M‖² − ‖G_0‖² + Σ‖G_{n+1} − G_n‖²`
（5.2 節の 3：「歩で足すと、2 乗の差は端だけ」）。 -/
theorem J_sum_identity (M : ℕ) :
    ∑ n ∈ range M, R.J M n
      = -∑ n ∈ range M, ‖R.ζ M n‖ ^ 2
        + ∑ n ∈ range M, -2 * ⟪(2:ℝ) • R.em M n - R.e M n + R.r' M n, R.G M n⟫_ℝ
        + (‖R.Γ M M‖ ^ 2 - ‖R.Γ M 0‖ ^ 2)
        + ∑ n ∈ range M, ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2 := by
  have per : ∀ n ∈ range M, R.J M n
      = -‖R.ζ M n‖ ^ 2 + -2 * ⟪(2:ℝ) • R.em M n - R.e M n + R.r' M n, R.G M n⟫_ℝ
        + (‖R.Γ M (n + 1)‖ ^ 2 - ‖R.Γ M n‖ ^ 2) + ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2 := fun n _ => by
    have := R.pair_identity M n
    have e : R.Γ M (n + 1) = R.G M n := rfl
    rw [e]; unfold Run.J; linarith
  have t : ∑ n ∈ range M, (‖R.Γ M (n + 1)‖ ^ 2 - ‖R.Γ M n‖ ^ 2)
      = ‖R.Γ M M‖ ^ 2 - ‖R.Γ M 0‖ ^ 2 := sum_range_sub (fun n => ‖R.Γ M n‖ ^ 2) M
  rw [sum_congr rfl per, sum_add_distrib, sum_add_distrib, sum_add_distrib, t, sum_neg_distrib]

end Run

/-! ## 4. 仮定 -/

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- **収束の鎖の仮定**（(J) の行のほか）。「窓(M)」＝ `R.Win c.ε c.q M`。 -/
structure Core (c : Consts) (R : Run V) : Prop where
  /-- `0 < h` -/
  h_pos : 0 < R.h
  /-- **(S)** の下の側 `c₁h² ≤ τ`（187 の 2 節） -/
  S_lo : c.c1 * R.h ^ 2 ≤ R.τ
  /-- **(S)** の上の側 `τ ≤ c₂h²` -/
  S_hi : R.τ ≤ c.c2 * R.h ^ 2
  /-- `Nτ ≤ T` -/
  horizon : R.N * R.τ ≤ c.T
  /-- 残差の和は 0 以上（記号の定め） -/
  R_nonneg : 0 ≤ R.R
  /-- **定理 P の残差の線** `R ≤ c₀h^{q+μ}`（5.1 節：`R ≤ c₀h^{5/2+δ}`） -/
  R_small : R.R ≤ c.c0 * R.h ^ (c.q + c.μ)
  /-- `N_替 ≥ 0`（数） -/
  Nsw_nonneg : 0 ≤ R.Nsw
  /-- **結びの表が替わる数の、窓の線** `√N_替·h⁵ ≤ c_N h^{q+μ}`（帰納の窓を閉じるのに要る。
  (E2) なしの数え `N_替 ≤ C h^{−3}` から `q + μ ≤ 7/2` で出る：`Nsw_small_of_count`。その数えも紙では窓の下の文で、走りの全部では
  `core_of_win_noE2` から出る） -/
  Nsw_small : √R.Nsw * R.h ^ 5 ≤ c.cN * R.h ^ (c.q + c.μ)
  /-- Grönwall の重みの足しは 0 以上 -/
  b_nonneg : ∀ n, 0 ≤ R.b n
  /-- `Σb_n ≤ B`（5.2 節の 4 の `b_n`、定理 P の `Σh^{−1}‖j_n‖_∞ ≤ C`、(Q) の継ぎ目の和） -/
  b_sum : ∑ n ∈ range R.N, R.b n ≤ c.B
  /-- 𝓔² の界面の分は 0 以上（記号の定め） -/
  Φ_nonneg : ∀ n, 0 ≤ R.Φ n
  /-- 粘性の形は半正定値（方式） -/
  a_nonneg : ∀ n v, 0 ≤ R.a n v v
  /-- **終わりの式** `y_{n+1} = P_{n+1}(2y_m − y_n) + q′_n`（3.2 節の証明の頭。`q′_n` は 5.1 節の射影の残差） -/
  step_eq : ∀ n < R.N,
    R.y (n + 1) = (R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) + R.q' n
  /-- **段の式**：`Z_m` の試しで `⟨y_m − y_n, v⟩ + (τ/2)a_n(y_m, v) + L_n(v) = 0`（方式。残差 `ρ_n` は `L_n` の中） -/
  stage_eq : ∀ n < R.N, ∀ v ∈ R.Zm n,
    ⟪R.ym n - R.y n, v⟫_ℝ + R.τ / 2 * R.a n (R.ym n) v + R.L n v = 0
  /-- `y_m ∈ Z_m`（方式。結びの残差が 0 でない時は、走りの場 `y` でなく、紙の補助の場 `ȳ = y − z`（187 の【量 3】・補題 Z。`z` ＝結びの外れの分）で
  読む。その時の `z` の分は、残差の和 `R` の内） -/
  ym_mem : ∀ n < R.N, R.ym n ∈ R.Zm n
  /-- **段の相手は段の空間の元** `c_m ∈ Z_m`（3.1 節：跳びの積率を 0 に指定） -/
  cm_mem : ∀ M ≤ R.N, ∀ n < M, R.cm M n ∈ R.Zm n
  /-- **始めの誤差** `𝓔₀ ≤ C₀·X`（2 節 (S) の `𝓔₀ ≤ C₀h⁴`） -/
  init : R.Ed 0 ≤ c.C0 * R.X c.p
  /-- **(T) 相手の取り直し**：窓(M) の下で、視野 M の和が時刻 `n < M` で使う相手と、視野 n の和の終わりの相手の差は
  `‖c^{(M)}_n − c^{(n)}_n‖ ≤ C_T(X + 𝓔_n)`。
  紙は 187 の 6 節の 6′ 行の「(T) 相手の取り直し」：`‖c^{(N)}_n − c^{(n)}_n‖ ≤ 2C_a(h⁵ + τ² + h^{3/2}𝓔_n + h^{−1/2}S_n²)
  ≤ C_T(h⁴ + τ² + 𝓔_n)`（D1 #842 8082516731、確かめ C 8082534520。Lean の中の導きは `HorizonPartner`）。 -/
  T : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, ‖R.c M n - R.c n n‖ ≤ c.CT * (R.X c.p + R.Ed n)
  /-- **(Rem) 残りの項の和**（まとめた行）。**結論と同じ強さに当たる**（(E2) つきの `p = 4` では、(J) の行を足した物で：
  台帳 `docs/theory/deps.yaml` の頭の「lean の限り」）。窓(M) の下で、視野 M の和の中の `𝓔_k`（k ≤ M）の上界 `m` のどれにも
  `Σ_{n<M}(S_n + Φ_{n+1} − Φ_n) ≤ ½τΣa(e_m,e_m) + ¼Σ‖ζ′_n‖² + C_F X² + C_M X m + C_e h^θ m² + C_L Σ(τ + b_n)·max_{k≤n}𝓔_k²`
  （最後の和の `max_{k≤n}𝓔_k²` は 187 の 3.5 節・5.2 節の 4 の字。前の版は `𝓔_n²` で、2026-12-26 の Θ の行の直しの後は、紙から出ない強い仮定だった）。
  まとめた紙の行（187）：
  - 5 節の表：中点・2 つの曲線・動く相手（186 (S3)(S5)）、Θ（(S6)）、界面の力と運び（(S1)。`Φ` の差に畳む）、
    予測の曲線のずれ × 節点のすべりの補題（`ε(散逸 + ‖ζ′‖²)`・`δ_τΣτ𝓔²`・端 `Ch^{3/2}max𝓔²`・`𝒮max𝓔`）、
    補題 (K-c)（両端の平均のずれ × すべり）、「升目から足したほかの行」の 5 行、粘性・曲線の式の整合（4 節・3.4 節の末）、
    求積（(Q) 求積の (i)(iii)）、散逸の Korn（定理 K）と中立の向き。
  - 3.3 節の `r′` の表、3.4 節の取り替え `d_n`（次の段の散逸と対にする分も、和の中で）、3.2 節の `Pg` の 2 項。
  - 5.1 節（定理 P）の残差：証明の①〜⑧、「接線の残差」の表、「3 節の相手で、残差が新しく会う所」の表。
    `R·max𝓔 + R²` の形で `X = h^p + τ² + R` に入る。
  - 窓の下で成る事：6 節の 1〜5 行・4′ 行（曲線の正則・写像・`‖e_m‖ ≤ C(𝓔_n + h·max_{k<n}𝓔_k + h^{4.5} + R)`）。
  `½`・`¼` は、紙の「任意の ε・η」を 1 つ選んだ値で、定数はその選びに依る。 -/
  Rem : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ m : ℝ, (∀ k ≤ M, R.En M k ≤ m) →
    ∑ n ∈ range M, (R.S M n + (R.Φ (n + 1) - R.Φ n))
      ≤ 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n) + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2
        + c.CF * R.X c.p ^ 2 + c.CM * R.X c.p * m + c.Ce * R.h ^ c.θ * m ^ 2
        + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2

/-- **(J) の行**（5.2 節の `J_n = −2⟨ζ′_n,G_{n+1}⟩ − ‖ζ′_n‖²` の和）：窓(M) の下で
`Σ_{n<M}J_n ≤ −½Σ‖ζ′_n‖² + ½τΣa(e_m,e_m) + J_F X² + J_M X m`。
(E2) ありでは仮定（5.2 節の 3：等式・補題 G・(i)(ii)(iii) の表と 4。「余分な項の和 ≤ Ch⁸」）。
(E2) なしでは `GRow` から導く（`JRow_of_GRow`）。密度も粘性も同じ（`G = 0`）なら `0 ≤ …` で成る。 -/
def JRow (c : Consts) (R : Run V) : Prop :=
  ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ m : ℝ, (∀ k ≤ M, R.En M k ≤ m) →
    ∑ n ∈ range M, R.J M n
      ≤ -(1 / 2) * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 + 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n)
        + c.JF * R.X c.p ^ 2 + c.JM * R.X c.p * m

/-- **(E2) なしの行**：窓(M) の下で `‖G_{n+1}‖² ≤ K_G h⁹`（5.2 節の 2：補題 A、`‖G_n‖ ≤ Ch^{4.5}`）。 -/
def GRow (c : Consts) (KG : ℝ) (R : Run V) : Prop :=
  ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, ‖R.G M n‖ ^ 2 ≤ KG * R.h ^ 9

/-- (E2) の鎖（5.2 節の 3）の定数。 -/
structure SwConsts where
  /-- 補題 A：端の層 `‖G_M‖² ≤ K_A h⁹` -/
  KA : ℝ
  /-- 補題 G の和の定数 -/
  CG : ℝ
  /-- (ii)(iii) の表の、足す項の定数 -/
  PF : ℝ
  /-- (ii)(iii) の表の、`max𝓔` の項の定数 -/
  PM : ℝ

/-- (E2) の鎖の定数の符号。 -/
structure SwConsts.Valid (s : SwConsts) : Prop where
  KA : 0 ≤ s.KA
  CG : 0 ≤ s.CG
  PF : 0 ≤ s.PF
  PM : 0 ≤ s.PM

/-- **結びの表が替わる数 `N_替` で書いた、(J) の行の部品**（5.2 節の 3 の紙の行。窓(M) の下）。
系の側の名前つきの仮定 `N_替 ≤ C h^{−2}` は **(E2) の帰結**（187 の 5.2 節。`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る）。
(E2) そのもの（悪い〔角・歩〕の総数
`≤ C_* h^{−2}`）から出る所は、名前つきの仮定 (i)(ii) と 1 つの角を読む場所の有界（`c_表`）の下で、`swCount` の限りとして `SwitchCount.inWin_of_E2`（紙の `N_替` との比は (99)）。ここの行は `N_替` のどの値にも同じ形。 -/
structure SwRow (c : Consts) (s : SwConsts) (R : Run V) : Prop where
  /-- **端の層**（補題 A、5.2 節の 2）：`‖G_M‖² ≤ K_A h⁹` -/
  layer_end : ∀ M ≤ R.N, R.Win c.ε c.q M → ‖R.Γ M M‖ ^ 2 ≤ s.KA * R.h ^ 9
  /-- **補題 G の和**（5.2 節の 3 の「和」）：`Σ‖G_{n+1} − G_n‖² ≤ C_G(h⁸ + N_替 h^{10})`（滑りの和が `Ch⁸`。前の版の字は `h⁹`） -/
  lemmaG : ∀ M ≤ R.N, R.Win c.ε c.q M →
    ∑ n ∈ range M, ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2 ≤ s.CG * (R.h ^ 8 + R.Nsw * R.h ^ 10)
  /-- **対の項の和**（5.2 節の 3 の (ii) と (iii) の表）：
  `−2Σ⟨2e_m − e_n + r′_n, G_{n+1}⟩ ≤ ½Σ‖ζ′‖² + ½τΣa(e_m,e_m) + P_F X² + P_M(h⁴ + N_替^{1/2}h⁵)·m`。
  (ii) の `N_替·Cτ⁴h²`、(iii) の 7 行めの `N_替^{1/2}(Σ‖e_n‖²)^{1/2}·Ch⁶`、ほかの行の `Ch⁴max𝓔`・散逸・`Ch^{8.5}`。
  足す項が `X²` なのは、残差の分（(iii) の `S_σ`、4 の `Ch^{4.5}η_n + Ch^{5.5}(m_n + ‖q′_n‖) + Ch^{4.5}(‖ω_n‖ + ‖ω_n^Γ‖ + ‖ω_n^Θ‖ + ‖z_n‖_* + ‖z_m‖_*)`、
  拘束の外れの `C(κ_nh^{4.5} + κ_n²)`：和は `Ch^{4.5}R + CR²`。始めの場の拘束の外れ `κ_0` の分は `Ch⁸`）を受けるため（前の版の字は `P_F(h⁸ + N_替 h^{10})` で、残差が 0 の列だけの形。`p = 4` では `h⁸ + N_替 h^{10} ≤ X²`）。 -/
  pairs : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ m : ℝ, (∀ k ≤ M, R.En M k ≤ m) →
    ∑ n ∈ range M, -2 * ⟪(2:ℝ) • R.em M n - R.e M n + R.r' M n, R.G M n⟫_ℝ
      ≤ 1 / 2 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 + 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n)
        + s.PF * R.X c.p ^ 2 + s.PM * (R.h ^ 4 + √R.Nsw * R.h ^ 5) * m

/-! ## 5. 窓と、視野ごとの不等式 -/

theorem rpow_le_of_le_inv {h t ν : ℝ} (hh : 0 < h) (ht : 0 ≤ t) (hν : 0 < ν) (hle : h ≤ t ^ ν⁻¹) :
    h ^ ν ≤ t :=
  calc h ^ ν ≤ (t ^ ν⁻¹) ^ ν := Real.rpow_le_rpow hh.le hle hν.le
    _ = t := Real.rpow_inv_rpow ht hν.ne'

theorem X_nonneg {c : Consts} {R : Run V} (H : Core c R) : 0 ≤ R.X c.p := by
  have := (rpow_pos_of_pos H.h_pos c.p).le
  have := H.R_nonneg
  have := mul_nonneg (Real.sqrt_nonneg R.Nsw) (pow_nonneg H.h_pos.le 5)
  have := sq_nonneg R.τ
  unfold Run.X; linarith

theorem τ_nonneg {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) : 0 ≤ R.τ :=
  (mul_nonneg hc.c1.le (sq_nonneg _)).trans H.S_lo

/-- `X ≤ s·h^{q+μ}`（`h ≤ 1`、(S) の上の側、残差の線）。 -/
theorem X_le {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) (h1 : R.h ≤ 1) :
    R.X c.p ≤ c.s * R.h ^ (c.q + c.μ) := by
  have hh := H.h_pos
  have τ0 := τ_nonneg hc H
  have hp : R.h ^ c.p ≤ R.h ^ (c.q + c.μ) := rpow_le_rpow_of_exponent_ge hh h1 hc.qp
  have h4 : R.h ^ (4:ℝ) ≤ R.h ^ (c.q + c.μ) := rpow_le_rpow_of_exponent_ge hh h1 hc.q4
  have e4 : R.h ^ (4:ℝ) = R.h ^ 4 := by
    rw [← rpow_natCast R.h 4]; norm_num
  have τ2 : R.τ ^ 2 ≤ c.c2 ^ 2 * R.h ^ 4 := by
    have := pow_le_pow_left₀ τ0 H.S_hi 2
    calc R.τ ^ 2 ≤ (c.c2 * R.h ^ 2) ^ 2 := this
      _ = _ := by ring
  have t : c.c2 ^ 2 * R.h ^ 4 ≤ c.c2 ^ 2 * R.h ^ (c.q + c.μ) := by
    rw [← e4]; exact mul_le_mul_of_nonneg_left h4 (sq_nonneg _)
  calc R.X c.p ≤ R.h ^ (c.q + c.μ) + c.c2 ^ 2 * R.h ^ (c.q + c.μ) + c.c0 * R.h ^ (c.q + c.μ)
        + c.cN * R.h ^ (c.q + c.μ) := by
        unfold Run.X
        exact add_le_add (add_le_add (add_le_add hp (τ2.trans t)) H.R_small) H.Nsw_small
    _ = c.s * R.h ^ (c.q + c.μ) := by unfold Consts.s; ring

/-- **帰納が閉じる所**：`h ≤ h₀` なら `K·X ≤ ε·h^q`。だから「`𝓔_k ≤ K·X`」から窓が出る。 -/
theorem window_of_bound {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) (hh0 : R.h ≤ c.h0) :
    c.K * R.X c.p ≤ c.ε * R.h ^ c.q := by
  have hh := H.h_pos
  have h1 : R.h ≤ 1 := hh0.trans Consts.h0_le_one
  have K0 := Consts.K_nonneg hc
  have s0 := Consts.s_pos hc
  have ks : 0 ≤ c.K * c.s := mul_nonneg K0 s0.le
  have hμ : R.h ^ c.μ ≤ c.ε / (c.K * c.s + 1) :=
    rpow_le_of_le_inv hh (div_nonneg hc.ε.le (by linarith)) hc.μ
      (hh0.trans Consts.h0_le_win)
  have hq := rpow_pos_of_pos hh c.q
  have e : R.h ^ (c.q + c.μ) = R.h ^ c.q * R.h ^ c.μ := rpow_add hh _ _
  have x := X_le hc H h1
  have frac : c.K * c.s * (c.ε / (c.K * c.s + 1)) ≤ c.ε := by
    rw [← mul_div_assoc, div_le_iff₀ (by linarith)]
    nlinarith [hc.ε]
  calc c.K * R.X c.p ≤ c.K * (c.s * R.h ^ (c.q + c.μ)) := mul_le_mul_of_nonneg_left x K0
    _ = c.K * c.s * R.h ^ c.μ * R.h ^ c.q := by rw [e]; ring
    _ ≤ c.K * c.s * (c.ε / (c.K * c.s + 1)) * R.h ^ c.q := by gcongr
    _ ≤ c.ε * R.h ^ c.q := by gcongr

theorem Dis_nonneg {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) (M : ℕ) : 0 ≤ R.Dis M := by
  have τ0 := τ_nonneg hc H
  have a0 : 0 ≤ ∑ n ∈ range M, R.Ar M n := sum_nonneg fun n _ => H.a_nonneg n _
  have z0 : 0 ≤ ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 := sum_nonneg fun n _ => sq_nonneg _
  unfold Run.Dis; positivity

/-- 重みの和 `Σ_{n<M}(τ + b_n) ≤ T + B`。 -/
theorem weight_sum {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) {M : ℕ} (hM : M ≤ R.N) :
    ∑ n ∈ range M, (R.τ + R.b n) ≤ c.T + c.B := by
  have τ0 := τ_nonneg hc H
  have b : ∑ n ∈ range M, R.b n ≤ ∑ n ∈ range R.N, R.b n :=
    sum_le_sum_of_subset_of_nonneg (range_mono hM) fun n _ _ => H.b_nonneg n
  have t : (M:ℝ) * R.τ ≤ R.N * R.τ :=
    mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) τ0
  rw [sum_add_distrib, sum_const, card_range, nsmul_eq_mul]
  linarith [H.horizon, H.b_sum]

set_option maxHeartbeats 1000000 in
/-- **視野 M の不等式**（`L2.Bootstrap.induction_closes` の `step` の形）。窓(M) の下で、
`𝓔_M² + D_M ≤ αX² + Σ_{k<M} g_k M_k² + ½·max_{k≤M}𝓔_k² + 2(βX/2)√(max𝓔² + D_M)`、`g_k = 2C_L(1+C_T)²(τ + b_k)`、
`M_k = max_{j≤k}𝓔_j`（`Run.Edm`）。1 歩の等式の和（`energy_sum`）に (Rem)・(J)・(T)・始めの誤差を入れる。`h ≤ h₀` は端の項を `½·max𝓔²` にする所で使う。 -/
theorem horizon_step {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) (J : JRow c R)
    (hh0 : R.h ≤ c.h0) {M : ℕ} (hM : M ≤ R.N) (win : R.Win c.ε c.q M) :
    R.Ed M ^ 2 + R.Dis M ≤ c.α * R.X c.p ^ 2
      + ∑ k ∈ range M, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
      + 1 / 2 * partialSups (fun k => R.Ed k ^ 2) M
      + 2 * (c.β * R.X c.p / 2) * √(partialSups (fun k => R.Ed k ^ 2) M + R.Dis M) := by
  have hh := H.h_pos
  have h1 : R.h ≤ 1 := hh0.trans Consts.h0_le_one
  have X0 := X_nonneg H
  have τ0 := τ_nonneg hc H
  have a1 := Consts.a1_ge hc
  have a10 : 0 ≤ c.a1 := by linarith
  have CT0 := hc.CT
  have D0 := Dis_nonneg hc H M
  have Ed0 : ∀ k, 0 ≤ R.Ed k := fun k => Real.sqrt_nonneg _
  have init := H.init
  obtain ⟨X, hX⟩ : ∃ X, X = R.X c.p := ⟨_, rfl⟩
  obtain ⟨Sup, hSup⟩ : ∃ s, s = partialSups (fun k => R.Ed k ^ 2) M := ⟨_, rfl⟩
  rw [← hX] at X0 init ⊢
  rw [← hSup]
  have EdS : ∀ k ≤ M, R.Ed k ≤ √Sup := fun k hk => by
    have : R.Ed k ^ 2 ≤ Sup := by
      rw [hSup]; exact le_partialSups_of_le (fun k => R.Ed k ^ 2) hk
    calc R.Ed k = √(R.Ed k ^ 2) := (Real.sqrt_sq (Ed0 k)).symm
      _ ≤ √Sup := Real.sqrt_le_sqrt this
  have Sup0 : 0 ≤ Sup := by
    rw [hSup]
    exact (sq_nonneg (R.Ed 0)).trans (le_partialSups_of_le (fun k => R.Ed k ^ 2) (Nat.zero_le M))
  have sS := Real.sq_sqrt Sup0
  have sS0 := Real.sqrt_nonneg Sup
  -- 視野 M の和の中の 𝓔 を、帰納の列の 𝓔 で読む（(T)）
  have En_le : ∀ k ≤ M, R.En M k ≤ c.a1 * R.Ed k + c.CT * X := by
    intro k hk
    have cx := mul_nonneg CT0 X0
    have ce := mul_nonneg CT0 (Ed0 k)
    rcases Nat.lt_or_eq_of_le hk with hlt | heq
    · have t := H.T M hM win k hlt
      rw [← hX] at t
      have tri := R.En_tri H.Φ_nonneg M k k
      have e : R.En k k = R.Ed k := rfl
      rw [e] at tri
      unfold Consts.a1
      linarith
    · subst heq
      have e : R.En k k = R.Ed k := rfl
      rw [e]
      unfold Consts.a1
      linarith
  obtain ⟨m, hm⟩ : ∃ m, m = c.a1 * √Sup + c.CT * X := ⟨_, rfl⟩
  have Em : ∀ k ≤ M, R.En M k ≤ m := fun k hk => by
    have := mul_le_mul_of_nonneg_left (EdS k hk) a10
    have := En_le k hk
    rw [hm]; linarith
  have En2 : ∀ k ≤ M, R.Emx M k ^ 2 ≤ 2 * c.a1 ^ 2 * R.Edm k ^ 2 + 2 * c.CT ^ 2 * X ^ 2 := by
    intro k hk
    have le : R.Emx M k ≤ c.a1 * R.Edm k + c.CT * X :=
      partialSups_le _ _ _ fun j hj => (En_le j (hj.trans hk)).trans (by
        have := mul_le_mul_of_nonneg_left (R.Ed_le_Edm hj) a10
        linarith)
    have p := pow_le_pow_left₀ (R.Emx_nonneg M k) le 2
    nlinarith [sq_nonneg (c.a1 * R.Edm k - c.CT * X)]
  have rem := H.Rem M hM win m Em
  have jr := J M hM win m Em
  rw [← hX] at rem jr
  have es := R.energy_sum (fun n hn => H.step_eq n (lt_of_lt_of_le hn hM))
    (fun n hn => H.ym_mem n (lt_of_lt_of_le hn hM)) (H.cm_mem M hM)
    (fun n hn => H.stage_eq n (lt_of_lt_of_le hn hM))
  have EdM : R.Ed M ^ 2 = R.Esq M M := Real.sq_sqrt (R.Esq_nonneg H.Φ_nonneg M M)
  have E0 : R.Esq M 0 ≤ (c.a1 * c.C0 + c.CT) ^ 2 * X ^ 2 := by
    have e0 : R.En M 0 ≤ (c.a1 * c.C0 + c.CT) * X := by
      have := En_le 0 (Nat.zero_le M)
      have := mul_le_mul_of_nonneg_left init a10
      linarith
    have p := pow_le_pow_left₀ (Real.sqrt_nonneg (R.Esq M 0)) e0 2
    rw [Real.sq_sqrt (R.Esq_nonneg H.Φ_nonneg M 0)] at p
    calc R.Esq M 0 ≤ ((c.a1 * c.C0 + c.CT) * X) ^ 2 := p
      _ = _ := by ring
  have dis : R.Dis M = R.τ * ∑ n ∈ range M, R.Ar M n + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 := rfl
  -- 足した形
  have mid : R.Ed M ^ 2 + R.Dis M ≤ (c.a1 * c.C0 + c.CT) ^ 2 * X ^ 2 + c.CF * X ^ 2 + c.JF * X ^ 2
      + c.CM * X * m + c.JM * X * m + c.Ce * R.h ^ c.θ * m ^ 2
      + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2 := by
    rw [EdM, es, dis]; linarith
  -- `X·m`
  have t1 : c.CM * X * m + c.JM * X * m = (c.CM + c.JM) * c.CT * X ^ 2 + c.β * X * √Sup := by
    rw [hm]; unfold Consts.β; ring
  -- `h^θ·m²`
  have hθ1 : R.h ^ c.θ ≤ 1 := rpow_le_one hh.le h1 hc.θ.le
  have hθ0 := (rpow_pos_of_pos hh c.θ).le
  have den : 0 < 4 * c.Ce * c.a1 ^ 2 + 1 := by have := hc.Ce; positivity
  have hθ2 : R.h ^ c.θ ≤ 1 / (4 * c.Ce * c.a1 ^ 2 + 1) :=
    rpow_le_of_le_inv hh (div_pos one_pos den).le hc.θ (hh0.trans Consts.h0_le_end)
  have hθ3 : 4 * c.Ce * c.a1 ^ 2 * R.h ^ c.θ ≤ 1 := by
    rw [le_div_iff₀ den] at hθ2
    nlinarith
  have m2 : m ^ 2 ≤ 2 * c.a1 ^ 2 * Sup + 2 * c.CT ^ 2 * X ^ 2 := by
    have e : (c.a1 * √Sup) ^ 2 = c.a1 ^ 2 * Sup := by rw [mul_pow, sS]
    rw [hm]; nlinarith [sq_nonneg (c.a1 * √Sup - c.CT * X)]
  have t2 : c.Ce * R.h ^ c.θ * m ^ 2 ≤ 1 / 2 * Sup + 2 * c.Ce * c.CT ^ 2 * X ^ 2 := by
    have Ce0 := hc.Ce
    have k0 : 0 ≤ c.Ce * R.h ^ c.θ := mul_nonneg Ce0 hθ0
    have s1 := mul_le_mul_of_nonneg_left m2 k0
    have s2 := mul_le_mul_of_nonneg_right hθ3 Sup0
    have s3 : c.Ce * R.h ^ c.θ * (2 * c.CT ^ 2 * X ^ 2) ≤ c.Ce * 1 * (2 * c.CT ^ 2 * X ^ 2) := by
      gcongr
    have e1 : c.Ce * R.h ^ c.θ * (2 * c.a1 ^ 2 * Sup + 2 * c.CT ^ 2 * X ^ 2)
        = 1 / 2 * (4 * c.Ce * c.a1 ^ 2 * R.h ^ c.θ * Sup)
          + c.Ce * R.h ^ c.θ * (2 * c.CT ^ 2 * X ^ 2) := by ring
    have e3 : c.Ce * 1 * (2 * c.CT ^ 2 * X ^ 2) = 2 * c.Ce * c.CT ^ 2 * X ^ 2 := by ring
    rw [e1] at s1
    rw [e3] at s3
    linarith
  -- Grönwall の項
  have t3 : c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
      ≤ ∑ k ∈ range M, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
        + 2 * c.CL * c.CT ^ 2 * (c.T + c.B) * X ^ 2 := by
    have CL0 := hc.CL
    have w := weight_sum hc H hM
    have b1 : ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
        ≤ ∑ n ∈ range M, (R.τ + R.b n) * (2 * c.a1 ^ 2 * R.Edm n ^ 2 + 2 * c.CT ^ 2 * X ^ 2) :=
      sum_le_sum fun n hn =>
        mul_le_mul_of_nonneg_left (En2 n (mem_range.mp hn).le)
          (add_nonneg τ0 (H.b_nonneg n))
    have b2 : ∑ n ∈ range M, (R.τ + R.b n) * (2 * c.a1 ^ 2 * R.Edm n ^ 2 + 2 * c.CT ^ 2 * X ^ 2)
        = ∑ n ∈ range M, (2 * c.a1 ^ 2 * (R.τ + R.b n)) * R.Edm n ^ 2
          + 2 * c.CT ^ 2 * X ^ 2 * ∑ n ∈ range M, (R.τ + R.b n) := by
      rw [mul_sum, ← sum_add_distrib]; exact sum_congr rfl fun n _ => by ring
    have b3 : ∑ k ∈ range M, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
        = c.CL * ∑ n ∈ range M, (2 * c.a1 ^ 2 * (R.τ + R.b n)) * R.Edm n ^ 2 := by
      rw [mul_sum]; exact sum_congr rfl fun n _ => by ring
    have b4 : 2 * c.CT ^ 2 * X ^ 2 * ∑ n ∈ range M, (R.τ + R.b n)
        ≤ 2 * c.CT ^ 2 * X ^ 2 * (c.T + c.B) :=
      mul_le_mul_of_nonneg_left w (by positivity)
    rw [b3]
    have b5 := mul_le_mul_of_nonneg_left (b1.trans (le_of_eq b2)) CL0
    have b6 := mul_le_mul_of_nonneg_left b4 CL0
    nlinarith
  -- 最大の 1 次の項
  have t4 : c.β * X * √Sup ≤ c.β * X * √(Sup + R.Dis M) :=
    mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (by linarith))
      (mul_nonneg (Consts.β_nonneg hc) X0)
  have eα : c.α * X ^ 2 = (c.a1 * c.C0 + c.CT) ^ 2 * X ^ 2 + c.CF * X ^ 2 + c.JF * X ^ 2
      + (c.CM + c.JM) * c.CT * X ^ 2 + 2 * c.Ce * c.CT ^ 2 * X ^ 2
      + 2 * c.CL * c.CT ^ 2 * (c.T + c.B) * X ^ 2 := by
    unfold Consts.α; ring
  have e2 : 2 * (c.β * X / 2) * √(Sup + R.Dis M) = c.β * X * √(Sup + R.Dis M) := by ring
  rw [eα, e2]
  linarith

/-! ## 6. 定理（帰納）と系 -/

/-- **収束の鎖（走り 1 本）**：仮定 `Core`・`JRow` と `h ≤ h₀` から
`max_{n≤N} 𝓔_n ≤ K·X`、`τΣa(e_m,e_m) + ¼Σ‖ζ′_n‖² ≤ K_D·X²`、`X = h^p + τ² + R + N_替^{1/2}h⁵`。
帰納の仮定「`𝓔_k ≤ K·X`（k < n）」は、窓を出す所（`window_of_bound`）でだけ使われ、
`L2.Bootstrap.induction_closes` が閉じる（`K` は Grönwall の定数だけの式で、窓の定数に依らない）。 -/
theorem convergence_run (c : Consts) (hc : c.Valid) (R : Run V) (H : Core c R) (J : JRow c R)
    (hh0 : R.h ≤ c.h0) :
    (∀ n ≤ R.N, R.Ed n ≤ c.K * R.X c.p) ∧ R.Dis R.N ≤ c.KD * R.X c.p ^ 2 := by
  have X0 := X_nonneg H
  have τ0 := τ_nonneg hc H
  have α0 := Consts.α_nonneg hc
  have β0 := Consts.β_nonneg hc
  have Λ0 := Consts.Λ_nonneg hc
  have K0 := Consts.K_nonneg hc
  have a1 := Consts.a1_ge hc
  have wb := window_of_bound hc H hh0
  have win_of : ∀ n, (∀ k < n, R.Ed k ≤ c.K * R.X c.p) → R.Win c.ε c.q n :=
    fun n prev k hk => (prev k hk).trans wb
  have sα := Real.sq_sqrt α0
  have sα0 := Real.sqrt_nonneg c.α
  have hg : ∀ n < R.N, 0 ≤ 2 * c.CL * c.a1 ^ 2 * (R.τ + R.b n) := fun n _ => by
    have := hc.CL; have := H.b_nonneg n; positivity
  have hΛ : ∑ k ∈ range R.N, 2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k) ≤ c.Λ := by
    have w := weight_sum hc H (le_refl R.N)
    rw [← mul_sum]
    unfold Consts.Λ
    exact mul_le_mul_of_nonneg_left w (by have := hc.CL; positivity)
  have hKr : c.α * R.X c.p ^ 2 ≤ (c.cc * R.X c.p) ^ 2 := by
    have : c.α ≤ c.cc ^ 2 := by
      unfold Consts.cc; nlinarith [mul_nonneg β0 sα0, sq_nonneg c.β]
    calc c.α * R.X c.p ^ 2 ≤ c.cc ^ 2 * R.X c.p ^ 2 := by gcongr
      _ = _ := by ring
  have hqr : c.β * R.X c.p / 2 ≤ c.cc * R.X c.p := by
    have : c.β / 2 ≤ c.cc := by unfold Consts.cc; linarith
    calc c.β * R.X c.p / 2 = c.β / 2 * R.X c.p := by ring
      _ ≤ _ := by gcongr
  -- 帰納の列は `M_n = max_{k≤n}𝓔_k`、散逸は最大が取られる歩 `j(n) ≤ n` の物で読む
  choose j hjn hj using R.exists_Edm_eq
  have closed := L2.Bootstrap.induction_closes R.Edm (fun n => R.Dis (j n))
    (fun k => 2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) R.N (c.α * R.X c.p ^ 2) (1 / 2)
    (c.β * R.X c.p / 2) c.cc (R.X c.p) c.Λ c.K (fun n _ => Dis_nonneg hc H (j n)) hg (mul_nonneg α0 (sq_nonneg _))
    (by norm_num) (by norm_num) (by have := mul_nonneg β0 X0; linarith) (Consts.cc_nonneg hc) X0
    hKr hqr hΛ (le_of_eq rfl)
    fun n hn prev => by
      have hw : ∀ k < j n, R.Ed k ≤ c.K * R.X c.p := fun k hk =>
        (R.Ed_le_Edm le_rfl).trans (prev k (hk.trans_le (hjn n)))
      have st := horizon_step hc H J hh0 ((hjn n).trans hn) (win_of (j n) hw)
      have sup : partialSups (fun k => R.Ed k ^ 2) (j n)
          ≤ partialSups (fun k => R.Edm k ^ 2) n :=
        partialSups_le _ _ _ fun k hk =>
          (pow_le_pow_left₀ (Real.sqrt_nonneg _) (R.Ed_le_Edm le_rfl) 2).trans
            (le_partialSups_of_le (fun k => R.Edm k ^ 2) (hk.trans (hjn n)))
      have sums : ∑ k ∈ range (j n), 2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k) * R.Edm k ^ 2
          ≤ ∑ k ∈ range n, 2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k) * R.Edm k ^ 2 :=
        sum_le_sum_of_subset_of_nonneg (range_mono (hjn n)) fun k hk _ =>
          mul_nonneg (hg k ((mem_range.mp hk).trans_le hn)) (sq_nonneg _)
      have root := mul_le_mul_of_nonneg_left
        (Real.sqrt_le_sqrt (add_le_add_left sup (R.Dis (j n))))
        (by have := mul_nonneg β0 X0; linarith : 0 ≤ 2 * (c.β * R.X c.p / 2))
      rw [hj n]
      linarith
  have boundm : ∀ n ≤ R.N, R.Edm n ≤ c.K * R.X c.p := closed
  have bound : ∀ n ≤ R.N, R.Ed n ≤ c.K * R.X c.p := fun n hn =>
    (R.Ed_le_Edm le_rfl).trans (boundm n hn)
  refine ⟨bound, ?_⟩
  -- 散逸：視野 N の不等式をもう 1 度
  have st := horizon_step hc H J hh0 (le_refl R.N) (win_of R.N fun k hk => bound k hk.le)
  have D0 := Dis_nonneg hc H R.N
  obtain ⟨X, hX⟩ : ∃ X, X = R.X c.p := ⟨_, rfl⟩
  obtain ⟨D, hD⟩ : ∃ D, D = R.Dis R.N := ⟨_, rfl⟩
  rw [← hX] at st bound boundm X0 ⊢
  rw [← hD] at st D0 ⊢
  have KX0 : 0 ≤ c.K * X := mul_nonneg K0 X0
  have sq_le : ∀ k ≤ R.N, R.Ed k ^ 2 ≤ c.K ^ 2 * X ^ 2 := fun k hk => by
    have := pow_le_pow_left₀ (Real.sqrt_nonneg _ : 0 ≤ R.Ed k) (bound k hk) 2
    calc R.Ed k ^ 2 ≤ (c.K * X) ^ 2 := this
      _ = _ := by ring
  have sqm_le : ∀ k ≤ R.N, R.Edm k ^ 2 ≤ c.K ^ 2 * X ^ 2 := fun k hk => by
    have := pow_le_pow_left₀ (R.Edm_nonneg k) (boundm k hk) 2
    calc R.Edm k ^ 2 ≤ (c.K * X) ^ 2 := this
      _ = _ := by ring
  have sup_le : partialSups (fun k => R.Ed k ^ 2) R.N ≤ c.K ^ 2 * X ^ 2 :=
    partialSups_le _ _ _ fun k hk => sq_le k hk
  have sup0 : 0 ≤ partialSups (fun k => R.Ed k ^ 2) R.N :=
    (sq_nonneg (R.Ed 0)).trans (le_partialSups_of_le (fun k => R.Ed k ^ 2) (Nat.zero_le _))
  have gsum : ∑ k ∈ range R.N, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
      ≤ c.Λ * (c.K ^ 2 * X ^ 2) := by
    calc ∑ k ∈ range R.N, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
        ≤ ∑ k ∈ range R.N, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * (c.K ^ 2 * X ^ 2) :=
          sum_le_sum fun k hk => by
            have hk' := mem_range.mp hk
            exact mul_le_mul_of_nonneg_left (sqm_le k hk'.le) (hg k hk')
      _ = (∑ k ∈ range R.N, 2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * (c.K ^ 2 * X ^ 2) := by
          rw [sum_mul]
      _ ≤ _ := mul_le_mul_of_nonneg_right hΛ (by positivity)
  obtain ⟨Sup, hSup⟩ : ∃ s, s = partialSups (fun k => R.Ed k ^ 2) R.N := ⟨_, rfl⟩
  rw [← hSup] at st sup_le sup0
  have sq := Real.sq_sqrt (add_nonneg sup0 D0)
  have r0 := Real.sqrt_nonneg (Sup + D)
  have young : c.β * X * √(Sup + D) ≤ 1 / 2 * (Sup + D) + 1 / 2 * (c.β * X) ^ 2 := by
    nlinarith [sq_nonneg (√(Sup + D) - c.β * X)]
  have e2 : 2 * (c.β * X / 2) * √(Sup + D) = c.β * X * √(Sup + D) := by ring
  rw [e2] at st
  have EdN := sq_nonneg (R.Ed R.N)
  have eK : c.KD * X ^ 2 = 2 * (c.α * X ^ 2 + c.Λ * (c.K ^ 2 * X ^ 2) + c.K ^ 2 * X ^ 2
      + 1 / 2 * (c.β * X) ^ 2) := by
    unfold Consts.KD; ring
  rw [eK]
  linarith

/-- **収束の鎖の定理**：`K`・`K_D`・`h₀` は定数 `c` だけで決まり、空間・走り・歩の数の全称の前に在る。 -/
theorem convergence (c : Consts) (hc : c.Valid) :
    ∃ K KD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → JRow c R → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * R.X c.p)
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * R.X c.p ^ 2 :=
  ⟨c.K, c.KD, c.h0, Consts.h0_pos hc, fun _ _ _ R H J hh => convergence_run c hc R H J hh⟩

/-- **系 1：(E2) あり（`p = 4`）**。(J) の行（5.2 節の 3・4 の「余分な項の和」）は仮定。
`max_n 𝓔_n ≤ K(h⁴ + τ² + R + N_替^{1/2}h⁵)`（＝ `K·X`）。**この系は `N_替` の上界を仮定しない**ので、そのままでは 4 次を言わない。
次数を引く時は `convergence_count_E2` を引く（数え `N_替 ≤ C h^{−2}` を仮定に持つ）。 -/
theorem convergence_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) :
    ∃ K KD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → JRow c R → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * R.X 4)
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * R.X 4 ^ 2 := by
  have := convergence c hc
  rwa [hp] at this

/-- **(E2) なしの (J) の行を導く**（段 1 の `BudgetChain.noE2_sum`）：`‖G‖² ≤ K_G h⁹`・`p = 3.5`・
`2K_GT/c₁ ≤ J_F` なら `JRow`。`−2⟨ζ′,G⟩ − ‖ζ′‖² ≤ −½‖ζ′‖² + 2‖G‖²` と、歩の数 `N ≤ T/(c₁h²)`。 -/
theorem JRow_of_GRow {c : Consts} (hc : c.Valid) {KG : ℝ} (hKG : 0 ≤ KG) (hp : c.p = 7 / 2)
    (hJF : 2 * KG * c.T / c.c1 ≤ c.JF) {R : Run V} (H : Core c R) (G : GRow c KG R) : JRow c R := by
  intro M hM win m Em
  have hh := H.h_pos
  have τ0 := τ_nonneg hc H
  have X0 := X_nonneg H
  have hMT : (M:ℝ) * R.τ ≤ c.T :=
    (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) τ0).trans H.horizon
  have key := BudgetChain.noE2_sum hh.le hc.c1 H.S_lo M hMT hKG (fun n => R.ζ M n)
    (fun n => R.G M n) (G M hM win)
  have a0 : 0 ≤ ∑ n ∈ range M, R.Ar M n := sum_nonneg fun n _ => H.a_nonneg n _
  have m0 : 0 ≤ m := (Real.sqrt_nonneg _).trans (Em 0 (Nat.zero_le M))
  have h7 : R.h ^ 7 ≤ R.X c.p ^ 2 := by
    have hp0 := (rpow_pos_of_pos hh c.p).le
    have e : R.h ^ 7 = (R.h ^ c.p) ^ 2 := by
      rw [hp, ← rpow_natCast (R.h ^ (7 / 2 : ℝ)) 2, ← rpow_mul hh.le, ← rpow_natCast R.h 7]
      norm_num
    have le : R.h ^ c.p ≤ R.X c.p := by
      have := H.R_nonneg
      have := mul_nonneg (Real.sqrt_nonneg R.Nsw) (pow_nonneg hh.le 5)
      have := sq_nonneg R.τ
      unfold Run.X; linarith
    rw [e]; exact pow_le_pow_left₀ hp0 le 2
  have c0 : 0 ≤ 2 * KG * c.T / c.c1 := by have := hc.T; have := hc.c1; positivity
  have t1 : 2 * KG * c.T / c.c1 * R.h ^ 7 ≤ c.JF * R.X c.p ^ 2 :=
    mul_le_mul hJF h7 (by positivity) hc.JF
  have t2 : 0 ≤ c.JM * R.X c.p * m := mul_nonneg (mul_nonneg hc.JM X0) m0
  have t3 : 0 ≤ 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n) := by positivity
  unfold Run.J
  linarith

/-- **系 2：(E2) なし（`p = 3.5`）**。仮定は `‖G‖² ≤ K_G h⁹`（補題 A）で、(J) の行は Lean が導く。
`max_n 𝓔_n ≤ K(h^{3.5} + τ² + R + N_替^{1/2}h⁵)`（＝ `K·X`）。**この系は `N_替` の上界を仮定しない**ので、そのままでは 3.5 次を言わない。
次数を引く時は `convergence_count_noE2` を引く（数え `N_替 ≤ C h^{−3}` を仮定に持つ）。 -/
theorem convergence_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 7 / 2) (KG : ℝ) (hKG : 0 ≤ KG)
    (hJF : 2 * KG * c.T / c.c1 ≤ c.JF) :
    ∃ K KD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → GRow c KG R → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * R.X (7 / 2))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * R.X (7 / 2) ^ 2 := by
  obtain ⟨K, KD, h0, h0p, key⟩ := convergence c hc
  refine ⟨K, KD, h0, h0p, fun V _ _ R H G hh => ?_⟩
  have := key V R H (JRow_of_GRow hc hKG hp hJF H G) hh
  rwa [hp] at this

/-! ## 6b. 結びの表が替わる数 `N_替` から：1 本の定理と 2 つの系 -/

/-- `N ≤ C h^{−κ}` なら `√N·h⁵ ≤ √C·h^{5−κ/2}`（κ = 2 で `h⁴`、κ = 3 で `h^{3.5}`）。 -/
theorem sw_term_le {h N C κ : ℝ} (hh : 0 < h) (hC : 0 ≤ C) (hN : N ≤ C * h ^ (-κ)) :
    √N * h ^ 5 ≤ √C * h ^ (5 - κ / 2) := by
  have e1 : √(h ^ (-κ)) = h ^ (-κ / 2) := by
    rw [Real.sqrt_eq_rpow, ← rpow_mul hh.le]; congr 1; ring
  have e5 : h ^ 5 = h ^ (5:ℝ) := by rw [← rpow_natCast h 5]; norm_num
  have e2 : h ^ (5 - κ / 2) = h ^ (-κ / 2) * h ^ (5:ℝ) := by
    rw [← rpow_add hh]; congr 1; ring
  have h5 : 0 ≤ h ^ 5 := pow_nonneg hh.le 5
  calc √N * h ^ 5 ≤ √(C * h ^ (-κ)) * h ^ 5 :=
        mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt hN) h5
    _ = √C * h ^ (5 - κ / 2) := by rw [Real.sqrt_mul hC, e1, e5, e2]; ring

/-- 数え（κ ≤ … で `q + μ ≤ 5 − κ/2`）から、窓の線 `Core.Nsw_small` の形が出る。 -/
theorem Nsw_small_of_count {h N C κ r : ℝ} (hh : 0 < h) (h1 : h ≤ 1) (hC : 0 ≤ C)
    (hN : N ≤ C * h ^ (-κ)) (hr : r ≤ 5 - κ / 2) : √N * h ^ 5 ≤ √C * h ^ r :=
  (sw_term_le hh hC hN).trans
    (mul_le_mul_of_nonneg_left (rpow_le_rpow_of_exponent_ge hh h1 hr) (Real.sqrt_nonneg _))

/-- **`N_替` の行から (J) の行を導く**（5.2 節の 3〜4）：等式 `J_sum_identity`（Lean が導く）に、
端の層（補題 A）・補題 G の和・対の項の和（(ii)(iii) の表）を入れる。`p = 4`、`h ≤ 1`、
`K_A + C_G + P_F ≤ J_F`、`P_M ≤ J_M`。右辺の `X` は `h⁴ + τ² + R + N_替^{1/2}h⁵`。 -/
theorem JRow_of_SwRow {c : Consts} (hc : c.Valid) (hp : c.p = 4) {s : SwConsts} (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) {R : Run V} (H : Core c R)
    (h1 : R.h ≤ 1) (S : SwRow c s R) : JRow c R := by
  intro M hM win m Em
  have hh := H.h_pos
  have m0 : 0 ≤ m := (Real.sqrt_nonneg _).trans (Em 0 (Nat.zero_le M))
  have N0 := H.Nsw_nonneg
  have id := R.J_sum_identity M
  have le := S.layer_end M hM win
  have lg := S.lemmaG M hM win
  have pr := S.pairs M hM win m Em
  have g0 : 0 ≤ ‖R.Γ M 0‖ ^ 2 := sq_nonneg _
  obtain ⟨a, ha⟩ : ∃ a, a = R.h ^ 4 := ⟨_, rfl⟩
  obtain ⟨b, hb⟩ : ∃ b, b = √R.Nsw * R.h ^ 5 := ⟨_, rfl⟩
  have a0 : 0 ≤ a := by rw [ha]; exact pow_nonneg hh.le 4
  have b0 : 0 ≤ b := by rw [hb]; exact mul_nonneg (Real.sqrt_nonneg _) (pow_nonneg hh.le 5)
  have e8 : R.h ^ 8 = a ^ 2 := by rw [ha]; ring
  have e10 : R.Nsw * R.h ^ 10 = b ^ 2 := by rw [hb, mul_pow, Real.sq_sqrt N0]; ring
  have h98 : R.h ^ 9 ≤ a ^ 2 := by
    have t := mul_nonneg (pow_nonneg hh.le 8) (sub_nonneg.mpr h1)
    rw [← e8]; nlinarith
  have abX : a + b ≤ R.X c.p := by
    have e4 : R.h ^ (4:ℝ) = R.h ^ 4 := by rw [← rpow_natCast R.h 4]; norm_num
    have := H.R_nonneg
    have := sq_nonneg R.τ
    rw [ha, hb, hp]; unfold Run.X; rw [e4]; linarith
  have X2 : a ^ 2 + b ^ 2 ≤ R.X c.p ^ 2 := by
    have := pow_le_pow_left₀ (add_nonneg a0 b0) abX 2
    nlinarith [mul_nonneg a0 b0]
  rw [e8, e10] at lg
  rw [← ha, ← hb] at pr
  have b2 := sq_nonneg b
  have c1 : s.KA * R.h ^ 9 ≤ s.KA * R.X c.p ^ 2 :=
    mul_le_mul_of_nonneg_left (by linarith) hs.KA
  have c2 : s.CG * (a ^ 2 + b ^ 2) ≤ s.CG * R.X c.p ^ 2 := mul_le_mul_of_nonneg_left X2 hs.CG
  have c4 : s.PM * (a + b) * m ≤ c.JM * R.X c.p * m :=
    mul_le_mul_of_nonneg_right (mul_le_mul hJM abX (add_nonneg a0 b0) hc.JM) m0
  have c5 : (s.KA + s.CG + s.PF) * R.X c.p ^ 2 ≤ c.JF * R.X c.p ^ 2 :=
    mul_le_mul_of_nonneg_right hJF (sq_nonneg _)
  rw [id]
  linarith

/-- `N_替 ≤ C_c h^{−κ}`（κ ≥ 2）なら `X ≤ (1 + √C_c)(h^{p_b} + τ² + R)`、`p_b = 5 − κ/2`。 -/
theorem X_le_count {c : Consts} (hp : c.p = 4) {R : Run V} (H : Core c R) (h1 : R.h ≤ 1)
    {Cc κ pb : ℝ} (hCc : 0 ≤ Cc) (hκ : 2 ≤ κ) (hpb : pb = 5 - κ / 2)
    (hN : R.Nsw ≤ Cc * R.h ^ (-κ)) :
    R.X c.p ≤ (1 + √Cc) * (R.h ^ pb + R.τ ^ 2 + R.R) := by
  have hh := H.h_pos
  have sw := sw_term_le hh hCc hN
  rw [← hpb] at sw
  have h4 : R.h ^ (4:ℝ) ≤ R.h ^ pb := rpow_le_rpow_of_exponent_ge hh h1 (by rw [hpb]; linarith)
  have t0 := mul_nonneg (Real.sqrt_nonneg Cc) (add_nonneg (sq_nonneg R.τ) H.R_nonneg)
  have e : (1 + √Cc) * (R.h ^ pb + R.τ ^ 2 + R.R)
      = R.h ^ pb + R.τ ^ 2 + R.R + √Cc * R.h ^ pb + √Cc * (R.τ ^ 2 + R.R) := by ring
  rw [hp, e]; unfold Run.X; linarith

/-- **1 本の定理（`N_替` の形）**：`Core`・`SwRow`（`N_替` で書いた紙の行）・数え `N_替 ≤ C_c h^{−κ}`（κ ≥ 2）・`h ≤ h₀` ⇒
`max_n 𝓔_n ≤ K(h^{p_b} + τ² + R)`、`p_b = 5 − κ/2`。`K`・`K_D`・`h₀` は定数だけの式で、走りの全称の前。
(J) の行は `JRow_of_SwRow` で Lean が導く。 -/
theorem convergence_count (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ)
    (hκ : 2 ≤ κ) (hpb : pb = 5 - κ / 2) :
    ∃ K KD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ pb + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ pb + R.τ ^ 2 + R.R) ^ 2 := by
  refine ⟨c.K * (1 + √Cc), c.KD * (1 + √Cc) ^ 2, c.h0, Consts.h0_pos hc,
    fun V _ _ R H S hN hh => ?_⟩
  have h1 : R.h ≤ 1 := hh.trans Consts.h0_le_one
  obtain ⟨bound, dis⟩ := convergence_run c hc R H (JRow_of_SwRow hc hp hs hJF hJM H h1 S) hh
  have Xle := X_le_count hp H h1 hCc hκ hpb hN
  have X0 := X_nonneg H
  refine ⟨fun n hn => ?_, ?_⟩
  · calc R.Ed n ≤ c.K * R.X c.p := bound n hn
      _ ≤ c.K * ((1 + √Cc) * (R.h ^ pb + R.τ ^ 2 + R.R)) :=
          mul_le_mul_of_nonneg_left Xle (Consts.K_nonneg hc)
      _ = _ := by ring
  · calc R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
        ≤ c.KD * R.X c.p ^ 2 := dis
      _ ≤ c.KD * ((1 + √Cc) * (R.h ^ pb + R.τ ^ 2 + R.R)) ^ 2 :=
          mul_le_mul_of_nonneg_left (pow_le_pow_left₀ X0 Xle 2) (Consts.KD_nonneg hc)
      _ = _ := by ring

/-- **系 1：`N_替 ≤ C_c h^{−2}` ⇒ 4 次**。`max_n 𝓔_n ≤ K(h⁴ + τ² + R)`。
仮定 `N_替 ≤ C_c h^{−2}` は (E2) の帰結（187 の 5.2 節。`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る）。
限りを窓の中だけで仮定する形は `convergence_win_E2`。(E2) そのものから出る所は、名前つきの仮定 (i)(ii) と 1 つの角を読む場所の有界（`c_表`）の下で、`swCount` の限りとして `SwitchCount.inWin_of_E2`（紙の `N_替` との比は (99)）。 -/
theorem convergence_count_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cc : ℝ) (hCc : 0 ≤ Cc) :
    ∃ K KD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R) ^ 2 :=
  convergence_count c hc hp s hs hJF hJM Cc hCc 2 4 (le_refl _) (by norm_num)

/-- **系 2：(E2) なし（`N_替 ≤ C h^{−3}`）⇒ 3.5 次**。`max_n 𝓔_n ≤ K(h^{3.5} + τ² + R)`。
数え `N_替 ≤ C h^{−3}`（187 の【出 5】の `N_n ≤ C/h` の和）は (E2) を使わないが、帰納の窓の下の文。走りの全部でのこの限りは、
窓の中だけの限りから橋 `core_of_win_noE2` で出し、実の総数で当てる。限りを窓の中だけで仮定する形は `convergence_win_noE2`。 -/
theorem convergence_count_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts)
    (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cc : ℝ) (hCc : 0 ≤ Cc) :
    ∃ K KD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R) ^ 2 :=
  convergence_count c hc hp s hs hJF hJM Cc hCc 3 (7 / 2) (by norm_num) (by norm_num)

/-! ## 6c. 限りを窓の中だけで仮定する形（187 の 5.2 節の「循環しない訳」）

`N_替` と `Σb_n` の限りを、走りの全部でなく「前の歩が全部 `𝓔_k ≤ w·h^r` の間」だけ仮定する（(E2) ありは `r = 4`、(E2) なしは `r = q + μ ≤ 7/2`）。順は
定数の束・`C_*`・`c_R` → `K` → `C_w`（`K`・`c₂`・`c_R` の式）→ `h₀`（`C_w` に依ってよい）→ 走り。
証明は、歩を `M` に切った走りに今の定理を当て、`M` を 1 つずつ増やす帰納（`win_closes`）。 -/

/-- **限りが窓の中だけで成る、の形**（187 の (E2) の量化）：`P` の中の定数は `w` に依らず、`h` の線 `h₁ w` は依ってよい。
`∀ w、h ≤ h₁(w)` なら、前の歩が全部 `𝓔_k ≤ w·h^r`（`k < M`）である `M ≤ N` に `P M`。
`P M` は歩 `0, …, M−1` の和（終わりの配置 `M` も読む。その正則が `k < M` の窓から出る所は、187 の 6 節の 4′ 行で、紙）。 -/
def InWin (r : ℝ) (h₁ : ℝ → ℝ) (R : Run V) (P : ℕ → Prop) : Prop :=
  ∀ w, R.h ≤ h₁ w → ∀ M ≤ R.N, R.Win w r M → P M

/-- 歩を `M` で切り、`N_替` の欄を `ν` に置いた走り。ほかの欄は同じ。 -/
def Run.upto (R : Run V) (M : ℕ) (ν : ℝ) : Run V := { R with N := M, Nsw := ν }

/-- **限りの無い `Core`**：`b_sum` と `Nsw_small` の 2 つの欄の定数 `B`・`c_N` を、走りごとに何でもよいとした物
（限りとしては空。ほかの欄は `B`・`c_N` を読まない）。`core_iff_rows` のとおり、`Core` はこれと 2 つの限りにちょうど分かれる。 -/
def CoreRows (c : Consts) (R : Run V) : Prop :=
  ∃ B cN : ℝ, Core { c with B := B, cN := cN } R

theorem CoreRows.core {c : Consts} {R : Run V} (H : CoreRows c R) {cN : ℝ}
    (hb : ∑ n ∈ range R.N, R.b n ≤ c.B)
    (hN : √R.Nsw * R.h ^ 5 ≤ cN * R.h ^ (c.q + c.μ)) : Core { c with cN := cN } R := by
  obtain ⟨B, cN', H⟩ := H
  exact
  { h_pos := H.h_pos, S_lo := H.S_lo, S_hi := H.S_hi, horizon := H.horizon, R_nonneg := H.R_nonneg,
    R_small := H.R_small, Nsw_nonneg := H.Nsw_nonneg, Nsw_small := hN,
    b_nonneg := H.b_nonneg, b_sum := hb, Φ_nonneg := H.Φ_nonneg, a_nonneg := H.a_nonneg,
    step_eq := H.step_eq, stage_eq := H.stage_eq, ym_mem := H.ym_mem, cm_mem := H.cm_mem,
    init := H.init, T := H.T, Rem := H.Rem }

theorem core_iff_rows {c : Consts} {R : Run V} : Core c R ↔
    CoreRows c R ∧ ∑ n ∈ range R.N, R.b n ≤ c.B ∧ √R.Nsw * R.h ^ 5 ≤ c.cN * R.h ^ (c.q + c.μ) :=
  ⟨fun H => ⟨⟨c.B, c.cN, H⟩, H.b_sum, H.Nsw_small⟩, fun ⟨H, hb, hN⟩ => H.core hb hN⟩

/-- 歩を切っても行は成る（`N_替` の欄はそのまま）。 -/
theorem CoreRows.upto {c : Consts} (hc : c.Valid) {R : Run V} (H : CoreRows c R) {M : ℕ}
    (hM : M ≤ R.N) : CoreRows c (R.upto M R.Nsw) := by
  obtain ⟨B, cN, H⟩ := H
  have τ0 : 0 ≤ R.τ := (mul_nonneg hc.c1.le (sq_nonneg _)).trans H.S_lo
  exact ⟨B, cN,
  { h_pos := H.h_pos, S_lo := H.S_lo, S_hi := H.S_hi
    horizon := (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) τ0).trans H.horizon
    R_nonneg := H.R_nonneg, R_small := H.R_small, Nsw_nonneg := H.Nsw_nonneg
    Nsw_small := H.Nsw_small, b_nonneg := H.b_nonneg
    b_sum := (sum_le_sum_of_subset_of_nonneg (range_mono hM) fun n _ _ => H.b_nonneg n).trans H.b_sum
    Φ_nonneg := H.Φ_nonneg, a_nonneg := H.a_nonneg
    step_eq := fun n hn => H.step_eq n (hn.trans_le hM)
    stage_eq := fun n hn => H.stage_eq n (hn.trans_le hM)
    ym_mem := fun n hn => H.ym_mem n (hn.trans_le hM)
    cm_mem := fun M' h' => H.cm_mem M' (h'.trans hM)
    init := H.init, T := fun M' h' => H.T M' (h'.trans hM), Rem := fun M' h' => H.Rem M' (h'.trans hM) }⟩

theorem SwRow.upto {c : Consts} {s : SwConsts} {R : Run V} (S : SwRow c s R) {M : ℕ} (hM : M ≤ R.N) :
    SwRow c s (R.upto M R.Nsw) :=
  ⟨fun M' h' => S.layer_end M' (h'.trans hM), fun M' h' => S.lemmaG M' (h'.trans hM),
    fun M' h' => S.pairs M' (h'.trans hM)⟩

theorem X_mono {R : Run V} (hh : 0 < R.h) (M : ℕ) {ν ν' : ℝ} (h : ν ≤ ν') (p : ℝ) :
    (R.upto M ν).X p ≤ (R.upto M ν').X p := by
  have := mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt h) (pow_nonneg hh.le 5)
  show R.h ^ p + R.τ ^ 2 + R.R + √ν * R.h ^ 5 ≤ R.h ^ p + R.τ ^ 2 + R.R + √ν' * R.h ^ 5
  linarith

/-- **行は `N_替` の数が増える向きに弱い**：実の数で成る行は、それより大きい上界の数でも成る。 -/
theorem CoreRows.mono {c : Consts} (hc : c.Valid) {R : Run V} {M : ℕ} {ν ν' : ℝ}
    (H : CoreRows c (R.upto M ν)) (hν : ν ≤ ν') : CoreRows c (R.upto M ν') := by
  obtain ⟨B, cN, H⟩ := H
  have hh : 0 < R.h := H.h_pos
  have Xm := X_mono hh M hν c.p
  have X0 : 0 ≤ (R.upto M ν).X c.p := X_nonneg (c := { c with B := B, cN := cN }) H
  have hr := rpow_pos_of_pos hh (c.q + c.μ)
  exact ⟨B, √ν' * R.h ^ 5 / R.h ^ (c.q + c.μ),
  { h_pos := H.h_pos, S_lo := H.S_lo, S_hi := H.S_hi, horizon := H.horizon, R_nonneg := H.R_nonneg
    R_small := H.R_small, Nsw_nonneg := le_trans H.Nsw_nonneg hν
    Nsw_small := le_of_eq (div_mul_cancel₀ _ hr.ne').symm
    b_nonneg := H.b_nonneg, b_sum := H.b_sum, Φ_nonneg := H.Φ_nonneg, a_nonneg := H.a_nonneg
    step_eq := H.step_eq, stage_eq := H.stage_eq, ym_mem := H.ym_mem, cm_mem := H.cm_mem
    init := H.init.trans (mul_le_mul_of_nonneg_left Xm hc.C0)
    T := fun M' h' w n hn => (H.T M' h' w n hn).trans
      (mul_le_mul_of_nonneg_left (add_le_add_left Xm _) hc.CT)
    Rem := fun M' h' w m Em => by
      have m0 : 0 ≤ m := (Real.sqrt_nonneg _).trans (Em 0 (Nat.zero_le M'))
      have t1 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ X0 Xm 2) hc.CF
      have t2 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left Xm hc.CM) m0
      refine (H.Rem M' h' w m Em).trans ?_
      exact add_le_add_left (add_le_add_left (add_le_add (add_le_add_right t1 _) t2) _) _ }⟩

theorem SwRow.mono {c : Consts} {s : SwConsts} (hs : s.Valid) {R : Run V} {M : ℕ} {ν ν' : ℝ}
    (S : SwRow c s (R.upto M ν)) (hh : 0 < R.h) (hX : 0 ≤ (R.upto M ν).X c.p) (hν : ν ≤ ν') :
    SwRow c s (R.upto M ν') := by
  have Xm := X_mono hh M hν c.p
  refine ⟨S.layer_end, fun M' h' w => (S.lemmaG M' h' w).trans ?_,
    fun M' h' w m Em => (S.pairs M' h' w m Em).trans ?_⟩
  · have := mul_le_mul_of_nonneg_right hν (pow_nonneg hh.le 10)
    exact mul_le_mul_of_nonneg_left (add_le_add_right this _) hs.CG
  · have m0 : 0 ≤ m := (Real.sqrt_nonneg _).trans (Em 0 (Nat.zero_le M'))
    have t1 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hX Xm 2) hs.PF
    have t := mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt hν) (pow_nonneg hh.le 5)
    have t2 := mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (add_le_add_right t (R.h ^ 4)) hs.PM) m0
    exact add_le_add (add_le_add_right t1 _) t2

/-- **窓が 1 歩ずつ進む所**：前の歩が全部 `≤ W` なら次の歩も `≤ W`、だから全部の歩で `≤ W`。 -/
theorem win_closes {f : ℕ → ℝ} {N : ℕ} {W : ℝ} (step : ∀ M ≤ N, (∀ k < M, f k ≤ W) → f M ≤ W) :
    ∀ M ≤ N, f M ≤ W := fun M => by
  induction M using Nat.strong_induction_on with
  | _ M ih => exact fun hM => step M hM fun k hk => ih k hk (hk.le.trans hM)

/-- 系 1 の誤差の定数 `K = c.K·(1 + √C_*)`。`c_R`・`ε`・`q`・`μ`・`c₀`・`c_N`・窓の線・走りに依らない。 -/
noncomputable def Consts.Kwin (c : Consts) (Cs : ℝ) : ℝ := c.K * (1 + √Cs)

/-- 系 1 の窓の定数 `C_w = K(1 + c₂² + c_R)`。`K` の後、`h₀` の前に決まる。 -/
noncomputable def Consts.Cwin (c : Consts) (Cs cR : ℝ) : ℝ := c.Kwin Cs * (1 + c.c2 ^ 2 + cR)

/-- **窓の中だけの限りから、走りの全部での `Core`・`SwRow`・数えへの橋**（(E2) あり）。
仮定は `convergence_win_E2` と同じ（行は、歩を `M` に切り `N_替` の欄に実の数 `cnt M` を置いて読む。数えと `Σb_n` の限りは、
前の歩が全部 `𝓔_k ≤ w·h⁴` の間だけ）。`h` の線は、定数だけの式 `h0` と `h₁(C_w)`。
結論の終わりの 2 つは、誤差の上界（右辺の形と、窓の形）。

**使い道**：結論の初めの 3 つは、`convergence_count_E2`・`crest_budget_E2`・`crest_total_E2`・`EnergyChain.prop_E` が走りに置く仮定
「`Core`・`SwRow`・`N_替 ≤ C_*h^{−2}`」そのもの（定数は `{ c with cN := √C_* }`、走りは `N_替` の欄に実の総数 `cnt N` を置いた `R.upto R.N (cnt R.N)`）。
だから、全部の歩の誤差の大きさを先に使わずに（輪なしに）当たる。下流の定理の `h₀` は、`h₁`・走りの前に決まるので、`h` の線はどちらも満たす小ささに取る
（下流のほかの仮定〔`Link`・`LocalAll`・`TotalLink`・`ERow` など〕は、その走りについて別に要る）。当てた例は `EnergyChain.prop_E_win`。 -/
theorem core_of_win_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cs : ℝ) (hCs : 0 ≤ Cs) (cR : ℝ)
    (h₁ : ℝ → ℝ) (R : Run V) (cnt : ℕ → ℝ)
    (rows : ∀ M ≤ R.N, CoreRows c (R.upto M (cnt M)) ∧ SwRow c s (R.upto M (cnt M)))
    (hcnt : InWin 4 h₁ R (fun M => cnt M ≤ Cs * R.h ^ (-(2:ℝ))))
    (hb : InWin 4 h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ c.B))
    (hR : R.R ≤ cR * R.h ^ 4) (hh : R.h ≤ Consts.h0 { c with cN := √Cs })
    (hw : R.h ≤ h₁ (c.Cwin Cs cR)) :
    Core { c with cN := √Cs } (R.upto R.N (cnt R.N))
    ∧ SwRow { c with cN := √Cs } s (R.upto R.N (cnt R.N))
    ∧ cnt R.N ≤ Cs * R.h ^ (-(2:ℝ))
    ∧ (∀ n ≤ R.N, R.Ed n ≤ c.Kwin Cs * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R))
    ∧ (∀ n ≤ R.N, R.Ed n ≤ c.Cwin Cs cR * R.h ^ (4:ℝ)) := by
  have hc' : Consts.Valid { c with cN := √Cs } := { hc with cN := Real.sqrt_nonneg Cs }
  have K0 : 0 ≤ c.Kwin Cs := mul_nonneg (Consts.K_nonneg hc) (by positivity)
  have h1 : R.h ≤ 1 := hh.trans Consts.h0_le_one
  obtain ⟨hpos, τ0, τhi⟩ : 0 < R.h ∧ 0 ≤ R.τ ∧ R.τ ≤ c.c2 * R.h ^ 2 := by
    obtain ⟨⟨_, _, H⟩, _⟩ := rows 0 (Nat.zero_le _)
    exact ⟨H.h_pos, (mul_nonneg hc.c1.le (sq_nonneg _)).trans H.S_lo, H.S_hi⟩
  -- 右辺は窓の内
  have Yle : c.Kwin Cs * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R) ≤ c.Cwin Cs cR * R.h ^ (4:ℝ) := by
    have e4 : R.h ^ (4:ℝ) = R.h ^ 4 := by rw [← rpow_natCast R.h 4]; norm_num
    have τ2 : R.τ ^ 2 ≤ (c.c2 * R.h ^ 2) ^ 2 := pow_le_pow_left₀ τ0 τhi 2
    unfold Consts.Cwin
    rw [mul_assoc]
    refine mul_le_mul_of_nonneg_left ?_ K0
    rw [e4]; nlinarith
  -- 窓の中の `M` では、切った走りに今の定理が当たる
  have at_M : ∀ M ≤ R.N, R.Win (c.Cwin Cs cR) 4 M →
      Core { c with cN := √Cs } (R.upto M (cnt M))
      ∧ SwRow { c with cN := √Cs } s (R.upto M (cnt M)) := by
    intro M hM win
    obtain ⟨H, S⟩ := rows M hM
    exact ⟨H.core (hb _ hw M hM win) (Nsw_small_of_count hpos h1 hCs (hcnt _ hw M hM win)
      (by have := hc.q4; linarith)), S.layer_end, S.lemmaG, S.pairs⟩
  have bound : ∀ M ≤ R.N, R.Win (c.Cwin Cs cR) 4 M →
      ∀ n ≤ M, R.Ed n ≤ c.Kwin Cs * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R) := by
    intro M hM win n hn
    obtain ⟨H, S⟩ := at_M M hM win
    have b := (convergence_run _ hc' _ H (JRow_of_SwRow hc' hp hs hJF hJM H h1 S) hh).1 n hn
    have X := X_le_count (c := { c with cN := √Cs }) (pb := 4) hp H h1 hCs le_rfl (by norm_num) (hcnt _ hw M hM win)
    refine (b.trans (mul_le_mul_of_nonneg_left X (Consts.K_nonneg hc'))).trans (le_of_eq ?_)
    exact (mul_assoc _ _ _).symm
  have all : ∀ n ≤ R.N, R.Ed n ≤ c.Cwin Cs cR * R.h ^ (4:ℝ) :=
    win_closes fun M hM win => (bound M hM win M le_rfl).trans Yle
  have win : R.Win (c.Cwin Cs cR) 4 R.N := fun k hk => all k hk.le
  obtain ⟨H, S⟩ := at_M R.N le_rfl win
  exact ⟨H, S, hcnt _ hw _ le_rfl win, bound _ le_rfl win, all⟩

/-- **系 1（(E2) あり、窓つき）⇒ 4 次**。量化の順：
定数の束 `c`・`s`、数えの定数 `C_*`、残差の定数 `c_R` → `K`・`K_D` → `C_w = K(1 + c₂² + c_R)` →
(E2) の線 `h₁`（`C_w` に依ってよい）→ `h₀` → 走り。`K`・`K_D`・`C_w` は `h₁`・`h₀`・走りに依らない。

走りごとの仮定：
- 行（`CoreRows`・`SwRow`）は、歩を `M` に切り、`N_替` の欄に `cnt M`（視野 `M` までに替わった実の数）を置いて読む。
  上界の数 `C_*h^{−2}` で書いた行は、`cnt M` がそれ以下の時（窓の中）にだけ紙から出る（`CoreRows.mono`・`SwRow.mono`）ので、使わない。
- 実の数の限り `cnt M ≤ C_*h^{−2}` と `Σ_{n<M}b_n ≤ B` は、**前の歩が全部 `𝓔_k ≤ w·h⁴` の間だけ**（`InWin`）。
- 残差の線 `R ≤ c_Rh⁴`（窓 `C_wh⁴` に収めるため）。

結論の終わりの 2 つは、走りの全部での実の数と `Σb_n` の限り（仮定でなく結論）。
`core_of_win_E2` で走りの全部での仮定を出し、`convergence_count_E2` を当てる。 -/
theorem convergence_win_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cs : ℝ) (hCs : 0 ≤ Cs)
    (cR : ℝ) :
    ∃ K KD Cw : ℝ, 0 ≤ K ∧ Cw = K * (1 + c.c2 ^ 2 + cR) ∧
      ∀ h₁ : ℝ → ℝ, (∀ w, 0 < h₁ w) → ∃ h0 : ℝ, 0 < h0 ∧ h0 ≤ h₁ Cw ∧
        ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (cnt : ℕ → ℝ),
          (∀ M ≤ R.N, CoreRows c (R.upto M (cnt M)) ∧ SwRow c s (R.upto M (cnt M))) →
          InWin 4 h₁ R (fun M => cnt M ≤ Cs * R.h ^ (-(2:ℝ))) →
          InWin 4 h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ c.B) →
          R.R ≤ cR * R.h ^ 4 → R.h ≤ h0 →
            (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R))
            ∧ (∀ n ≤ R.N, R.Ed n ≤ Cw * R.h ^ (4:ℝ))
            ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
                ≤ KD * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R) ^ 2
            ∧ cnt R.N ≤ Cs * R.h ^ (-(2:ℝ)) ∧ ∑ n ∈ range R.N, R.b n ≤ c.B := by
  have hc' : Consts.Valid { c with cN := √Cs } := { hc with cN := Real.sqrt_nonneg Cs }
  obtain ⟨_, KD, h0, h0p, key⟩ := convergence_count_E2 { c with cN := √Cs } hc' hp s hs hJF hJM Cs hCs
  refine ⟨c.Kwin Cs, KD, c.Cwin Cs cR, mul_nonneg (Consts.K_nonneg hc) (by positivity), rfl,
    fun h₁ h₁p => ⟨min (min h0 (Consts.h0 { c with cN := √Cs })) (h₁ _),
      lt_min (lt_min h0p (Consts.h0_pos hc')) (h₁p _), min_le_right _ _,
      fun V _ _ R cnt rows hcnt hb hR hh => ?_⟩⟩
  obtain ⟨H, S, hN, b, w⟩ := core_of_win_E2 c hc hp s hs hJF hJM Cs hCs cR h₁ R cnt rows hcnt hb hR
    (hh.trans ((min_le_left _ _).trans (min_le_right _ _))) (hh.trans (min_le_right _ _))
  exact ⟨b, w, (key V _ H S hN (hh.trans ((min_le_left _ _).trans (min_le_left _ _)))).2, hN, H.b_sum⟩

/-- 窓 `𝓔_k ≤ C_w·h^{q+μ}` の中だけの `Σb_n ≤ B` から、`Core`（`C_w = K·s`。どちらも `h₁`・走りに依らない式）。 -/
theorem core_of_bWin {c : Consts} (hc : c.Valid) {R : Run V} (H : CoreRows c R)
    (J : ∀ M ≤ R.N, Core c (R.upto M R.Nsw) → JRow c (R.upto M R.Nsw))
    (hN : √R.Nsw * R.h ^ 5 ≤ c.cN * R.h ^ (c.q + c.μ)) {h₁ : ℝ → ℝ}
    (hb : InWin (c.q + c.μ) h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ c.B))
    (hh : R.h ≤ c.h0) (hw : R.h ≤ h₁ (c.K * c.s)) : Core c R := by
  have at_M : ∀ M ≤ R.N, R.Win (c.K * c.s) (c.q + c.μ) M → Core c (R.upto M R.Nsw) :=
    fun M hM win => (H.upto hc hM).core (cN := c.cN) (hb _ hw M hM win) hN
  have all : ∀ n ≤ R.N, R.Ed n ≤ c.K * c.s * R.h ^ (c.q + c.μ) := by
    refine win_closes fun M hM win => ?_
    have H' := at_M M hM win
    have b := (convergence_run c hc _ H' (J M hM H') hh).1 M le_rfl
    refine b.trans ?_
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left (X_le hc H' (hh.trans Consts.h0_le_one)) (Consts.K_nonneg hc)
  exact H.core (hb _ hw _ le_rfl fun k hk => all k hk.le) hN

/-- (E2) なしの窓の定数 `C_w = K(1 + c₂² + c₀ + √C_c)`（`K = Consts.K`・残差の線の `c₀`・数えの `C_c` だけの式。`h₀`・走りの前に決まる）。 -/
noncomputable def Consts.Cwin3 (c : Consts) (Cc : ℝ) : ℝ := c.K * (1 + c.c2 ^ 2 + c.c0 + √Cc)

/-- **窓の中だけの限りから、走りの全部での `Core`・`SwRow`・数えへの橋**（(E2) なし。`core_of_win_E2` と同じ形）。
行は、歩を `M` に切り、`N_替` の欄に実の数 `cnt M` を置いて読む。数え `cnt M ≤ C_ch^{−3}`（187 の【出 5】の `N_n ≤ C/h` の和。
**(E2) は要らないが、数値の曲線の正則を使うので、紙でも帰納の窓の下の文**）と `Σ_{n<M}b_n ≤ B` は、前の歩が全部 `𝓔_k ≤ w·h^{q+μ}` の間だけ。
窓 `h^{q+μ}`（`q + μ ≤ 7/2`）は、187 の 6 節の窓（(E2) なしの `𝓔 ≤ Kh^{3.5}`。残差つきは `R ≤ c₀h^{5/2+δ}`）を含む。残差の線 `R ≤ c₀h^{q+μ}` は `CoreRows` の欄。

**使い道**：結論の初めの 3 つは、`convergence_count_noE2`・`crest_budget*_noE2`・`crest_budget_direct*_noE2`・`crest_total*_noE2`・
`EnergyChain.prop_E_noE2` が走りに置く仮定「`Core`・`SwRow`・`N_替 ≤ C_ch^{−3}`」そのもの
（定数は `{ c with cN := √C_c }`、走りは `N_替` の欄に実の総数 `cnt N` を置いた `R.upto R.N (cnt R.N)`）。だから下流の、窓の字の無い数えは、
この橋を通して実の総数で当てる（全部の歩の誤差の大きさを先に使わない）。
`HorizonPartner` の `*_noE2_*` の仮定は `Core` でなく `CoreRest` と `Partner`（か `PartnerFine`）なので、`M` ごとに `Core.of_partner` で `Core` を
組んで橋に入れ、`CoreRest.of_core` で戻す手順が要る。
下流のほかの仮定（`Link`・`LocalAllΩ`・`TotalLinkΩ`・`ERow`・`R ≤ c_Rh^{7/2}`）は、その走りについて別に要る。 -/
theorem core_of_win_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (hqμ : c.q + c.μ ≤ 7 / 2)
    (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM)
    (Cc : ℝ) (hCc : 0 ≤ Cc) (h₁ : ℝ → ℝ) (R : Run V) (cnt : ℕ → ℝ)
    (rows : ∀ M ≤ R.N, CoreRows c (R.upto M (cnt M)) ∧ SwRow c s (R.upto M (cnt M)))
    (hcnt : InWin (c.q + c.μ) h₁ R (fun M => cnt M ≤ Cc * R.h ^ (-(3:ℝ))))
    (hb : InWin (c.q + c.μ) h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ c.B))
    (hh : R.h ≤ Consts.h0 { c with cN := √Cc }) (hw : R.h ≤ h₁ (c.Cwin3 Cc)) :
    Core { c with cN := √Cc } (R.upto R.N (cnt R.N))
    ∧ SwRow { c with cN := √Cc } s (R.upto R.N (cnt R.N))
    ∧ cnt R.N ≤ Cc * R.h ^ (-(3:ℝ))
    ∧ (∀ n ≤ R.N, R.Ed n ≤ c.Kwin Cc * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R))
    ∧ (∀ n ≤ R.N, R.Ed n ≤ c.Cwin3 Cc * R.h ^ (c.q + c.μ)) := by
  have hc' : Consts.Valid { c with cN := √Cc } := { hc with cN := Real.sqrt_nonneg Cc }
  have h1 : R.h ≤ 1 := hh.trans Consts.h0_le_one
  have hpos : 0 < R.h := by
    obtain ⟨⟨_, _, H⟩, _⟩ := rows 0 (Nat.zero_le _)
    exact H.h_pos
  -- 窓の中の `M` では、切った走りに今の定理が当たる
  have at_M : ∀ M ≤ R.N, R.Win (c.Cwin3 Cc) (c.q + c.μ) M →
      Core { c with cN := √Cc } (R.upto M (cnt M))
      ∧ SwRow { c with cN := √Cc } s (R.upto M (cnt M)) := by
    intro M hM win
    obtain ⟨H, S⟩ := rows M hM
    exact ⟨H.core (hb _ hw M hM win) (Nsw_small_of_count hpos h1 hCc (hcnt _ hw M hM win)
      (by linarith)), S.layer_end, S.lemmaG, S.pairs⟩
  have bound : ∀ M ≤ R.N, R.Win (c.Cwin3 Cc) (c.q + c.μ) M →
      ∀ n ≤ M, R.Ed n ≤ c.Kwin Cc * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R)
        ∧ R.Ed n ≤ c.Cwin3 Cc * R.h ^ (c.q + c.μ) := by
    intro M hM win n hn
    obtain ⟨H, S⟩ := at_M M hM win
    have b := (convergence_run _ hc' _ H (JRow_of_SwRow hc' hp hs hJF hJM H h1 S) hh).1 n hn
    have X := X_le_count (c := { c with cN := √Cc }) (κ := 3) (pb := 7 / 2) hp H h1 hCc (by norm_num)
      (by norm_num) (hcnt _ hw M hM win)
    refine ⟨(b.trans (mul_le_mul_of_nonneg_left X (Consts.K_nonneg hc'))).trans (le_of_eq ?_),
      (b.trans (mul_le_mul_of_nonneg_left (X_le hc' H h1) (Consts.K_nonneg hc'))).trans (le_of_eq ?_)⟩
    · exact (mul_assoc _ _ _).symm
    · exact (mul_assoc _ _ _).symm
  have all : ∀ n ≤ R.N, R.Ed n ≤ c.Cwin3 Cc * R.h ^ (c.q + c.μ) :=
    win_closes fun M hM win => (bound M hM win M le_rfl).2
  have win : R.Win (c.Cwin3 Cc) (c.q + c.μ) R.N := fun k hk => all k hk.le
  obtain ⟨H, S⟩ := at_M R.N le_rfl win
  exact ⟨H, S, hcnt _ hw _ le_rfl win, fun n hn => (bound _ le_rfl win n hn).1, all⟩

/-- **系 2（(E2) なし、窓つき）⇒ 3.5 次**。量化の順：定数の束 `c`・`s`、数えの定数 `C_c` → `K`・`K_D` →
`C_w = Consts.K·(1 + c₂² + c₀ + √C_c)` → 窓の線 `h₁`（`C_w` に依ってよい）→ `h₀` → 走り。`K`・`K_D`・`C_w` は `h₁`・`h₀`・走りに依らない。

走りごとの仮定は `convergence_win_E2` と同じ形：行は、歩を `M` に切って `N_替` の欄に実の数 `cnt M` を置いて読む。
**実の数の限り `cnt M ≤ C_ch^{−3}`（187 の【出 5】。(E2) は要らないが、窓の下の文）**と `Σ_{n<M}b_n ≤ B` は、前の歩が全部 `𝓔_k ≤ w·h^{q+μ}` の間だけ。
残差の線は `CoreRows` の `R ≤ c₀h^{q+μ}`。`q + μ ≤ 7/2` は、窓の線 `√N_替·h⁵ ≤ c_Nh^{q+μ}` を数えから出すため。
結論の終わりの 2 つは、走りの全部での実の数と `Σb_n` の限り（仮定でなく結論）。 -/
theorem convergence_win_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (hqμ : c.q + c.μ ≤ 7 / 2)
    (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM)
    (Cc : ℝ) (hCc : 0 ≤ Cc) :
    ∃ K KD Cw : ℝ, 0 ≤ K ∧ Cw = c.K * (1 + c.c2 ^ 2 + c.c0 + √Cc) ∧
      ∀ h₁ : ℝ → ℝ, (∀ w, 0 < h₁ w) → ∃ h0 : ℝ, 0 < h0 ∧ h0 ≤ h₁ Cw ∧
        ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (cnt : ℕ → ℝ),
          (∀ M ≤ R.N, CoreRows c (R.upto M (cnt M)) ∧ SwRow c s (R.upto M (cnt M))) →
          InWin (c.q + c.μ) h₁ R (fun M => cnt M ≤ Cc * R.h ^ (-(3:ℝ))) →
          InWin (c.q + c.μ) h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ c.B) → R.h ≤ h0 →
            (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R))
            ∧ (∀ n ≤ R.N, R.Ed n ≤ Cw * R.h ^ (c.q + c.μ))
            ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
                ≤ KD * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R) ^ 2
            ∧ cnt R.N ≤ Cc * R.h ^ (-(3:ℝ)) ∧ ∑ n ∈ range R.N, R.b n ≤ c.B := by
  have hc' : Consts.Valid { c with cN := √Cc } := { hc with cN := Real.sqrt_nonneg Cc }
  obtain ⟨_, KD, h0, h0p, key⟩ := convergence_count_noE2 { c with cN := √Cc } hc' hp s hs hJF hJM Cc hCc
  refine ⟨c.Kwin Cc, KD, c.Cwin3 Cc, mul_nonneg (Consts.K_nonneg hc) (by positivity), rfl,
    fun h₁ h₁p => ⟨min (min h0 (Consts.h0 { c with cN := √Cc })) (h₁ _),
      lt_min (lt_min h0p (Consts.h0_pos hc')) (h₁p _), min_le_right _ _,
      fun V _ _ R cnt rows hcnt hb hh => ?_⟩⟩
  obtain ⟨H, S, hN, b, w⟩ := core_of_win_noE2 c hc hp hqμ s hs hJF hJM Cc hCc h₁ R cnt rows hcnt hb
    (hh.trans ((min_le_left _ _).trans (min_le_right _ _))) (hh.trans (min_le_right _ _))
  exact ⟨b, w, (key V _ H S hN (hh.trans ((min_le_left _ _).trans (min_le_left _ _)))).2, hN, H.b_sum⟩

/-! ## 7. 段 1（局所の収支の整合）へのつなぎ -/

/-- つなぎの定数。 -/
structure LinkConsts where
  /-- (Q) 残差 `R ≤ c_R h^p` の定数 -/
  cR : ℝ
  /-- Korn（定理 K）と 4′ 行をまとめた定数 -/
  CK : ℝ
  /-- 段の誤差の L² の読み替えの定数 -/
  CE : ℝ
  /-- 歩の端の誤差の L² の読み替えの定数 -/
  CU : ℝ

/-- つなぎの定数の符号。 -/
structure LinkConsts.Valid (l : LinkConsts) : Prop where
  cR : 0 ≤ l.cR
  CK : 0 ≤ l.CK
  CE : 0 ≤ l.CE
  CU : 0 ≤ l.CU

/-- **段 1 の量と段 2 の量のつなぎ**（仮定。段 1 の `A_n`・`E_n`・`U_n` は 1 つの相・1 つの成分の量、
段 2 の `𝓔_n`・`a(e_m,e_m)` は 2 相の全体の量）。`pb` は段 1 の入力の次数。 -/
structure Link {ι : Type*} (c : Consts) (l : LinkConsts) (pb : ℝ) (R : Run V)
    (Rb : BudgetChain.Run ι) : Prop where
  /-- 同じ格子 -/
  h : Rb.h = R.h
  /-- 同じ刻み -/
  τ : Rb.τ = R.τ
  /-- 同じ歩の数 -/
  N : Rb.N = R.N
  /-- 段 1 の入力の次数 -/
  p : Rb.p = pb
  /-- **Korn（定理 K）＋ 4′ 行**：`A_n² ≤ C_K(a(e_m,e_m) + (𝓔_n + X)²)`
  （`‖∇v‖² ≤ C(a(v,v) + ‖v‖²)` と 4′ 行。4′ 行の `h·max_{k<n}𝓔_k` は、収束の結論で `K·X` と読んで `X` に入れた形：`StageLink.link_of_rows`） -/
  Korn : ∀ n < R.N, Rb.A n ^ 2 ≤ l.CK * (R.Ar R.N n + (R.Ed n + R.X c.p) ^ 2)
  /-- **6 節の 4′ 行**（前の歩の最大の項は、`Korn` と同じく `X` に入れた形）：`E_n = ‖e_m‖ ≤ C_E(𝓔_n + X)` -/
  stageL2 : ∀ n < R.N, Rb.E n ≤ l.CE * (R.Ed n + R.X c.p)
  /-- 歩の端の誤差：`U_n ≤ C_U(𝓔_n + X)`（`𝓔` の速度の分。相手の違い〔視野・取り替え〕は `X` の内） -/
  endL2 : ∀ n ≤ R.N, Rb.U n ≤ l.CU * (R.Ed n + R.X c.p)

/-- **段 1 の仮定のうち、収束の入力 (N1)(N2) のほか**（`BudgetChain.AllBoxesΩ` から `N1`・`N2E`・`N2U` を除いた欄。
欄の名と文は段 1 のまま）。**丸めの和の仮定 (Z3) は入っていない**。(N3) は、`q = p − 1` なら段 2 の結論から出る（`crest_N3_now`）。`q = p − 1/2` は (β₂) の下でだけ。 -/
structure LocalAllΩ {ι : Type*} [Fintype ι] (cb : BudgetChain.Consts) (Rb : BudgetChain.Run ι) :
    Prop where
  h_pos : 0 < Rb.h
  h_le_one : Rb.h ≤ 1
  p_range : 3 ≤ Rb.p ∧ Rb.p ≤ 9 / 2
  G1 : cb.c1 * Rb.h ^ 2 ≤ Rb.τ ∧ Rb.τ ≤ cb.c2 * Rb.h ^ 2
  horizon : Rb.N * Rb.τ ≤ cb.T
  E_nonneg : ∀ n, 0 ≤ Rb.E n
  U_nonneg : ∀ n, 0 ≤ Rb.U n
  P1 : ∀ e, ∀ n < Rb.N,
    Rb.defect e n = Rb.d1 e n + Rb.d2 e n + Rb.d3 e n + Rb.d4 e n + Rb.d5 e n + Rb.d6 e n + Rb.d7 e n
  q_range : Rb.p - 1 ≤ Rb.q ∧ Rb.q ≤ Rb.p - 1 / 2
  N3 : ∑ n ∈ range Rb.N, Rb.τ * Rb.Ξ n ≤ cb.KΞ * Rb.h ^ Rb.q
  R1 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d1 e n) ≤ cb.C1 * Rb.h ^ (7:ℝ)
  R2 : ∀ n < Rb.N,
    BudgetChain.nrmAll Rb.h (fun e => Rb.d2 e n) ≤ cb.C2 * Rb.h ^ (3:ℝ) * Rb.U (n + 1)
  R3 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d3 e n)
    ≤ cb.C3 * Rb.τ * Rb.h ^ (-(1 / 2) : ℝ) * (Rb.A n + Rb.E n)
  R4 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d4 e n)
    ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)
  R5 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d5 e n) ≤ cb.C5 * Rb.s n
  R6 : ∀ n < Rb.N,
    BudgetChain.nrmAll Rb.h (fun e => Rb.d6 e n) ≤ cb.C6 * Rb.h ^ (-(1 / 2) : ℝ) * Rb.J n
  R7 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d7 e n) ≤ cb.C7 * Rb.h ^ (-1:ℝ) * Rb.Ω n
  Z1 : ∑ n ∈ range Rb.N, Rb.s n ≤ cb.Ks * Rb.h ^ (Rb.p - 1 / 2)
  Z2 : ∑ n ∈ range Rb.N, Rb.J n ≤ cb.KJ * Rb.h ^ Rb.p

/-- **同・丸めの和の仮定つき**：`LocalAllΩ` に (Z3) `Σ_nΩ_n ≤ K_Ωh^{p+1/2}` を足した前の形。 -/
structure LocalAll {ι : Type*} [Fintype ι] (cb : BudgetChain.Consts) (Rb : BudgetChain.Run ι) :
    Prop extends LocalAllΩ cb Rb where
  Z3 : ∑ n ∈ range Rb.N, Rb.Ω n ≤ cb.KΩ * Rb.h ^ (Rb.p + 1 / 2)

/-- **段 1 の最大の読みの仮定のうち、収束の入力 (N1)(N2) のほか**（`BudgetChain.MaxBox` から `N1`・`N2E`・`N2U` を
除いた欄。欄の名と文は段 1 のまま。(R4) は訂正 #842 8080029010 の形）。
**(Z2) の最大の列を仮定した形**（`BudgetChain.MaxBoxΩ.Z2` の注：今の入力からは半次下までしか出ない）。
**丸めの和の仮定つき**（最大の列の (Z3)）で、(R4) は前の字（`E_n + U_n` の項なし）。どちらも仮定に置かない形は `LocalMaxΩ`（`LocalMax.toΩ`）。 -/
structure LocalMax {ι : Type*} (cb : BudgetChain.Consts) (Rb : BudgetChain.Run ι) : Prop where
  h_pos : 0 < Rb.h
  h_le_one : Rb.h ≤ 1
  p_range : 3 ≤ Rb.p ∧ Rb.p ≤ 9 / 2
  G1 : cb.c1 * Rb.h ^ 2 ≤ Rb.τ ∧ Rb.τ ≤ cb.c2 * Rb.h ^ 2
  horizon : Rb.N * Rb.τ ≤ cb.T
  E_nonneg : ∀ n, 0 ≤ Rb.E n
  U_nonneg : ∀ n, 0 ≤ Rb.U n
  P1 : ∀ e, ∀ n < Rb.N,
    Rb.defect e n = Rb.d1 e n + Rb.d2 e n + Rb.d3 e n + Rb.d4 e n + Rb.d5 e n + Rb.d6 e n + Rb.d7 e n
  q_range : Rb.p - 1 ≤ Rb.q ∧ Rb.q ≤ Rb.p - 1 / 2
  N3 : ∑ n ∈ range Rb.N, Rb.τ * Rb.Ξ n ≤ cb.KΞ * Rb.h ^ Rb.q
  R1 : ∀ n < Rb.N, ∀ e, |Rb.d1 e n| ≤ cb.C1 * Rb.h ^ (7:ℝ)
  R2 : ∀ n < Rb.N, ∀ e, |Rb.d2 e n| ≤ cb.C2 * Rb.h ^ (2:ℝ) * Rb.U (n + 1)
  R3 : ∀ n < Rb.N, ∀ e, |Rb.d3 e n| ≤ cb.C3 * Rb.τ * Rb.h ^ (-1:ℝ) * (Rb.A n + Rb.E n)
  R4 : ∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
    + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)
  R5 : ∀ n < Rb.N, ∀ e, |Rb.d5 e n| ≤ cb.C5 * Rb.h ^ (-(1 / 2) : ℝ) * Rb.s n
  R6 : ∀ n < Rb.N, ∀ e, |Rb.d6 e n| ≤ cb.C6 * Rb.h ^ (-1:ℝ) * Rb.Jinf n
  R7 : ∀ n < Rb.N, ∀ e, |Rb.d7 e n| ≤ cb.C7 * Rb.h ^ (-1:ℝ) * Rb.Ωinf n
  Z1 : ∑ n ∈ range Rb.N, Rb.s n ≤ cb.Ks * Rb.h ^ (Rb.p - 1 / 2)
  Z2 : ∑ n ∈ range Rb.N, Rb.Jinf n ≤ cb.KJ * Rb.h ^ Rb.p
  Z3 : ∑ n ∈ range Rb.N, Rb.Ωinf n ≤ cb.KΩ * Rb.h ^ Rb.p

/-- **段 1 の最大の読みの仮定・主な文の形**：段 1 の共通の欄（(N1)(N2) のほか）、最大の列の行 `BudgetChain.MaxRowsEUΩ`（(R4) は今の字、
`h^{−1/2}(E_n + U_n)` つき。**(Z3) は入っていない**）、(Z2) の最大の列（仮定。`BudgetChain.MaxBoxΩ.Z2` の注）。 -/
structure LocalMaxΩ {ι : Type*} (cb : BudgetChain.Consts) (Rb : BudgetChain.Run ι) : Prop where
  h_pos : 0 < Rb.h
  h_le_one : Rb.h ≤ 1
  p_range : 3 ≤ Rb.p ∧ Rb.p ≤ 9 / 2
  G1 : cb.c1 * Rb.h ^ 2 ≤ Rb.τ ∧ Rb.τ ≤ cb.c2 * Rb.h ^ 2
  horizon : Rb.N * Rb.τ ≤ cb.T
  E_nonneg : ∀ n, 0 ≤ Rb.E n
  U_nonneg : ∀ n, 0 ≤ Rb.U n
  P1 : ∀ e, ∀ n < Rb.N,
    Rb.defect e n = Rb.d1 e n + Rb.d2 e n + Rb.d3 e n + Rb.d4 e n + Rb.d5 e n + Rb.d6 e n + Rb.d7 e n
  rows : BudgetChain.MaxRowsEUΩ cb Rb
  Z2 : ∑ n ∈ range Rb.N, Rb.Jinf n ≤ cb.KJ * Rb.h ^ Rb.p

/-- 前の形 `LocalMax`（(Z3) つき・(R4) の前の字）は、主な文の仮定を満たす。 -/
theorem LocalMax.toΩ {ι : Type*} {cb : BudgetChain.Consts} (hcb : cb.Valid) {Rb : BudgetChain.Run ι}
    (Lm : LocalMax cb Rb) : LocalMaxΩ cb Rb :=
  { h_pos := Lm.h_pos, h_le_one := Lm.h_le_one, p_range := Lm.p_range, G1 := Lm.G1,
    horizon := Lm.horizon, E_nonneg := Lm.E_nonneg, U_nonneg := Lm.U_nonneg, P1 := Lm.P1,
    rows := ⟨Lm.q_range, Lm.N3, Lm.R1, Lm.R2, Lm.R3,
      BudgetChain.R4max_toEU hcb Lm.h_pos
        (le_trans (mul_nonneg hcb.c1.le (sq_nonneg _)) Lm.G1.1) Lm.E_nonneg Lm.U_nonneg Lm.R4,
      Lm.R5, Lm.R6, Lm.R7, Lm.Z1⟩,
    Z2 := Lm.Z2 }

/-- 段 1 の定数に、段 2 の結論から出る `K_A`・`K_E`・`K_U` を入れた物（`sx` は `X ≤ sx·h^{p_b}` の定数）。 -/
noncomputable def bridge (c : Consts) (sx : ℝ) (l : LinkConsts) (cb : BudgetChain.Consts) :
    BudgetChain.Consts :=
  { cb with
    KA := √(l.CK * (c.KD + c.T * (c.K + 1) ^ 2)) * sx,
    KE := l.CE * (c.K + 1) * sx,
    KU := l.CU * (c.K + 1) * sx }

/-- **段 1 の入力 (N1)(N2) を、段 2 の結論から出す**（仮定に置かない）：`Core`・`JRow`・`Link`・`h ≤ h₀`・`X ≤ sx·h^{p_b}` ⇒
`Στ A_n² ≤ K_A² h^{2p_b}`、`E_n ≤ K_E h^{p_b}`、`U_n ≤ K_U h^{p_b}`。 -/
theorem link_inputs {ι : Type*} (c : Consts) (hc : c.Valid) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx : ℝ} (s0 : 0 ≤ sx)
    (R : Run V) (Rb : BudgetChain.Run ι) (H : Core c R) (J : JRow c R) (Li : Link c l pb R Rb)
    (hh0 : R.h ≤ c.h0) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
    (bridge c sx l cb).Valid
      ∧ ∑ n ∈ range Rb.N, Rb.τ * Rb.A n ^ 2 ≤ (bridge c sx l cb).KA ^ 2 * Rb.h ^ (2 * Rb.p)
      ∧ (∀ n < Rb.N, Rb.E n ≤ (bridge c sx l cb).KE * Rb.h ^ Rb.p)
      ∧ (∀ n ≤ Rb.N, Rb.U n ≤ (bridge c sx l cb).KU * Rb.h ^ Rb.p) := by
  obtain ⟨bound, dis⟩ := convergence_run c hc R H J hh0
  have hh := H.h_pos
  have X0 := X_nonneg H
  have τ0 := τ_nonneg hc H
  have K0 := Consts.K_nonneg hc
  have KD0 := Consts.KD_nonneg hc
  have sq : (R.h ^ pb) ^ 2 = R.h ^ (2 * pb) := by
    rw [← rpow_natCast (R.h ^ pb) 2, ← rpow_mul hh.le]; congr 1; push_cast; ring
  have X2 : R.X c.p ^ 2 ≤ sx ^ 2 * R.h ^ (2 * pb) := by
    calc R.X c.p ^ 2 ≤ (sx * R.h ^ pb) ^ 2 := pow_le_pow_left₀ X0 Xle 2
      _ = _ := by rw [mul_pow, sq]
  have EX : ∀ n ≤ R.N, R.Ed n + R.X c.p ≤ (c.K + 1) * (sx * R.h ^ pb) := fun n hn => by
    have := bound n hn
    have : R.Ed n + R.X c.p ≤ (c.K + 1) * R.X c.p := by linarith
    exact this.trans (mul_le_mul_of_nonneg_left Xle (by linarith))
  have EX0 : ∀ n, 0 ≤ R.Ed n + R.X c.p := fun n => add_nonneg (Real.sqrt_nonneg _) X0
  -- (N1)
  have inner0 : 0 ≤ l.CK * (c.KD + c.T * (c.K + 1) ^ 2) := by
    have := hl.CK; have := hc.T; positivity
  have N1 : ∑ n ∈ range Rb.N, Rb.τ * Rb.A n ^ 2
      ≤ (bridge c sx l cb).KA ^ 2 * Rb.h ^ (2 * Rb.p) := by
    rw [Li.N, Li.τ, Li.h, Li.p]
    have eKA : (bridge c sx l cb).KA ^ 2 = l.CK * (c.KD + c.T * (c.K + 1) ^ 2) * sx ^ 2 := by
      show (√(l.CK * (c.KD + c.T * (c.K + 1) ^ 2)) * sx) ^ 2 = _
      rw [mul_pow, Real.sq_sqrt inner0]
    have a0 : ∀ n, 0 ≤ R.Ar R.N n := fun n => H.a_nonneg n _
    have z0 : 0 ≤ ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2 := sum_nonneg fun n _ => sq_nonneg _
    have disA : R.τ * ∑ n ∈ range R.N, R.Ar R.N n ≤ c.KD * R.X c.p ^ 2 := by
      have e : R.Dis R.N = R.τ * ∑ n ∈ range R.N, R.Ar R.N n
          + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2 := rfl
      linarith
    have per : ∀ n ∈ range R.N, R.τ * Rb.A n ^ 2
        ≤ l.CK * (R.τ * R.Ar R.N n) + l.CK * (R.τ * ((c.K + 1) * R.X c.p) ^ 2) := fun n hn => by
      have hn' := mem_range.mp hn
      have k := Li.Korn n hn'
      have b := bound n hn'.le
      have b2 : (R.Ed n + R.X c.p) ^ 2 ≤ ((c.K + 1) * R.X c.p) ^ 2 :=
        pow_le_pow_left₀ (EX0 n) (by linarith) 2
      have := mul_le_mul_of_nonneg_left b2 hl.CK
      have := mul_le_mul_of_nonneg_left (k.trans (by linarith :
        l.CK * (R.Ar R.N n + (R.Ed n + R.X c.p) ^ 2)
          ≤ l.CK * R.Ar R.N n + l.CK * ((c.K + 1) * R.X c.p) ^ 2)) τ0
      linarith
    have Nτ : (R.N:ℝ) * R.τ ≤ c.T := H.horizon
    have X20 : 0 ≤ ((c.K + 1) * R.X c.p) ^ 2 := sq_nonneg _
    calc ∑ n ∈ range R.N, R.τ * Rb.A n ^ 2
        ≤ ∑ n ∈ range R.N,
            (l.CK * (R.τ * R.Ar R.N n) + l.CK * (R.τ * ((c.K + 1) * R.X c.p) ^ 2)) :=
          sum_le_sum per
      _ = l.CK * (R.τ * ∑ n ∈ range R.N, R.Ar R.N n)
            + l.CK * ((R.N * R.τ) * ((c.K + 1) * R.X c.p) ^ 2) := by
          have e1 : ∑ n ∈ range R.N, l.CK * (R.τ * R.Ar R.N n)
              = l.CK * (R.τ * ∑ n ∈ range R.N, R.Ar R.N n) := by rw [← mul_sum, ← mul_sum]
          have e2 : ∑ _n ∈ range R.N, l.CK * (R.τ * ((c.K + 1) * R.X c.p) ^ 2)
              = l.CK * ((R.N * R.τ) * ((c.K + 1) * R.X c.p) ^ 2) := by
            rw [sum_const, card_range, nsmul_eq_mul]; ring
          rw [sum_add_distrib, e1, e2]
      _ ≤ l.CK * (c.KD * R.X c.p ^ 2) + l.CK * (c.T * ((c.K + 1) * R.X c.p) ^ 2) := by
          have := mul_le_mul_of_nonneg_left disA hl.CK
          have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right Nτ X20) hl.CK
          linarith
      _ = l.CK * (c.KD + c.T * (c.K + 1) ^ 2) * R.X c.p ^ 2 := by ring
      _ ≤ l.CK * (c.KD + c.T * (c.K + 1) ^ 2) * (sx ^ 2 * R.h ^ (2 * pb)) :=
          mul_le_mul_of_nonneg_left X2 inner0
      _ = _ := by rw [eKA]; ring
  -- (N2)
  have N2E : ∀ n < Rb.N, Rb.E n ≤ (bridge c sx l cb).KE * Rb.h ^ Rb.p := by
    rw [Li.N, Li.h, Li.p]
    intro n hn
    have := mul_le_mul_of_nonneg_left (EX n hn.le) hl.CE
    calc Rb.E n ≤ l.CE * (R.Ed n + R.X c.p) := Li.stageL2 n hn
      _ ≤ l.CE * ((c.K + 1) * (sx * R.h ^ pb)) := this
      _ = _ := by show _ = l.CE * (c.K + 1) * sx * R.h ^ pb; ring
  have N2U : ∀ n ≤ Rb.N, Rb.U n ≤ (bridge c sx l cb).KU * Rb.h ^ Rb.p := by
    rw [Li.N, Li.h, Li.p]
    intro n hn
    have := mul_le_mul_of_nonneg_left (EX n hn) hl.CU
    calc Rb.U n ≤ l.CU * (R.Ed n + R.X c.p) := Li.endL2 n hn
      _ ≤ l.CU * ((c.K + 1) * (sx * R.h ^ pb)) := this
      _ = _ := by show _ = l.CU * (c.K + 1) * sx * R.h ^ pb; ring
  have hv : (bridge c sx l cb).Valid :=
    { c1 := hcb.c1, T := hcb.T, C1 := hcb.C1, C2 := hcb.C2, C3 := hcb.C3, C4 := hcb.C4,
      C5 := hcb.C5, C6 := hcb.C6, C7 := hcb.C7,
      KA := mul_nonneg (Real.sqrt_nonneg _) s0,
      KE := mul_nonneg (mul_nonneg hl.CE (by linarith)) s0,
      KU := mul_nonneg (mul_nonneg hl.CU (by linarith)) s0,
      Ks := hcb.Ks, KJ := hcb.KJ, KΩ := hcb.KΩ, KΞ := hcb.KΞ }
  exact ⟨hv, N1, N2E, N2U⟩

/-- **つなぎ（全部の箱の仮定）**：収束の仮定・つなぎ・`LocalAllΩ` ⇒ `BudgetChain.AllBoxesΩ`（(N1)(N2) つき）。 -/
theorem allBoxesΩ_of_local {ι : Type*} [Fintype ι] (c : Consts) (hc : c.Valid) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx : ℝ} (s0 : 0 ≤ sx)
    (R : Run V) (Rb : BudgetChain.Run ι) (H : Core c R) (J : JRow c R) (Lo : LocalAllΩ cb Rb)
    (Li : Link c l pb R Rb) (hh0 : R.h ≤ c.h0) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
    BudgetChain.AllBoxesΩ (bridge c sx l cb) Rb := by
  obtain ⟨_, N1, N2E, N2U⟩ := link_inputs c hc l hl cb hcb s0 R Rb H J Li hh0 Xle
  exact
    { h_pos := Lo.h_pos, h_le_one := Lo.h_le_one, p_range := Lo.p_range, G1 := Lo.G1,
      horizon := Lo.horizon, E_nonneg := Lo.E_nonneg, U_nonneg := Lo.U_nonneg, P1 := Lo.P1,
      N1 := N1, N2E := N2E, N2U := N2U, q_range := Lo.q_range, N3 := Lo.N3, R1 := Lo.R1,
      R2 := Lo.R2, R3 := Lo.R3, R4 := Lo.R4,
      R5 := Lo.R5, R6 := Lo.R6, R7 := Lo.R7, Z1 := Lo.Z1, Z2 := Lo.Z2 }

/-- 同・丸めの和の仮定つき：`LocalAll` ⇒ `BudgetChain.AllBoxes`。 -/
theorem allBoxes_of_local {ι : Type*} [Fintype ι] (c : Consts) (hc : c.Valid) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx : ℝ} (s0 : 0 ≤ sx)
    (R : Run V) (Rb : BudgetChain.Run ι) (H : Core c R) (J : JRow c R) (Lo : LocalAll cb Rb)
    (Li : Link c l pb R Rb) (hh0 : R.h ≤ c.h0) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
    BudgetChain.AllBoxes (bridge c sx l cb) Rb :=
  { toAllBoxesΩ := allBoxesΩ_of_local c hc l hl cb hcb s0 R Rb H J Lo.toLocalAllΩ Li hh0 Xle,
    Z3 := Lo.Z3 }

/-- **つなぎ（最大の箱の仮定）**：同、`LocalMax` ⇒ `BudgetChain.MaxBox`。 -/
theorem maxBox_of_local {ι : Type*} (c : Consts) (hc : c.Valid) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx : ℝ} (s0 : 0 ≤ sx)
    (R : Run V) (Rb : BudgetChain.Run ι) (H : Core c R) (J : JRow c R) (Lm : LocalMax cb Rb)
    (Li : Link c l pb R Rb) (hh0 : R.h ≤ c.h0) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
    BudgetChain.MaxBox (bridge c sx l cb) Rb := by
  obtain ⟨_, N1, N2E, N2U⟩ := link_inputs c hc l hl cb hcb s0 R Rb H J Li hh0 Xle
  exact
    { h_pos := Lm.h_pos, h_le_one := Lm.h_le_one, p_range := Lm.p_range, G1 := Lm.G1,
      horizon := Lm.horizon, E_nonneg := Lm.E_nonneg, U_nonneg := Lm.U_nonneg, P1 := Lm.P1,
      N1 := N1, N2E := N2E, N2U := N2U, q_range := Lm.q_range, N3 := Lm.N3, R1 := Lm.R1,
      R2 := Lm.R2, R3 := Lm.R3, R4 := Lm.R4,
      R5 := Lm.R5, R6 := Lm.R6, R7 := Lm.R7, Z1 := Lm.Z1, Z2 := Lm.Z2, Z3 := Lm.Z3 }

/-- **つなぎ（最大の箱・主な文の形）**：同、`LocalMaxΩ` ⇒ 段 1 の共通の仮定 `BudgetChain.Base` と、行 `BudgetChain.MaxRowsEUΩ`。 -/
theorem maxRowsΩ_of_local {ι : Type*} (c : Consts) (hc : c.Valid) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx : ℝ} (s0 : 0 ≤ sx)
    (R : Run V) (Rb : BudgetChain.Run ι) (H : Core c R) (J : JRow c R) (Lm : LocalMaxΩ cb Rb)
    (Li : Link c l pb R Rb) (hh0 : R.h ≤ c.h0) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
    BudgetChain.Base (bridge c sx l cb) Rb ∧ BudgetChain.MaxRowsEUΩ (bridge c sx l cb) Rb := by
  obtain ⟨_, N1, N2E, N2U⟩ := link_inputs c hc l hl cb hcb s0 R Rb H J Li hh0 Xle
  have M := Lm.rows
  exact ⟨
    { h_pos := Lm.h_pos, h_le_one := Lm.h_le_one, p_range := Lm.p_range, G1 := Lm.G1,
      horizon := Lm.horizon, E_nonneg := Lm.E_nonneg, U_nonneg := Lm.U_nonneg, P1 := Lm.P1,
      N1 := N1, N2E := N2E, N2U := N2U },
    { q_range := M.q_range, N3 := M.N3, R1 := M.R1, R2 := M.R2, R3 := M.R3, R4 := M.R4,
      R5 := M.R5, R6 := M.R6, R7 := M.R7, Z1 := M.Z1 }⟩

/-- **収束の仮定から出る、段 1 の入力の材料**：`X ≤ s_x h^{p_b}`・`JRow`・`h ≤ h₀`。`s_x`・`h₀` は走りの全称の前。 -/
theorem crest_X (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) :
    ∃ sx h0 : ℝ, 0 ≤ sx ∧ (bridge c sx l cb).Valid ∧ 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb → R.h ≤ h0 →
        JRow c R ∧ R.h ≤ c.h0 ∧ R.X c.p ≤ sx * R.h ^ pb := by
  obtain ⟨sx, hsx⟩ : ∃ sx, sx = (1 + √Cc) * (1 + c.c2 ^ 2 + l.cR) := ⟨_, rfl⟩
  have sC := Real.sqrt_nonneg Cc
  have cR0 := hl.cR
  have sx0 : 0 ≤ sx := by
    rw [hsx]; exact mul_nonneg (by linarith) (by nlinarith [sq_nonneg c.c2])
  have K0 := Consts.K_nonneg hc
  have hv : (bridge c sx l cb).Valid :=
    { c1 := hcb.c1, T := hcb.T, C1 := hcb.C1, C2 := hcb.C2, C3 := hcb.C3, C4 := hcb.C4,
      C5 := hcb.C5, C6 := hcb.C6, C7 := hcb.C7,
      KA := mul_nonneg (Real.sqrt_nonneg _) sx0,
      KE := mul_nonneg (mul_nonneg hl.CE (by linarith)) sx0,
      KU := mul_nonneg (mul_nonneg hl.CU (by linarith)) sx0,
      Ks := hcb.Ks, KJ := hcb.KJ, KΩ := hcb.KΩ, KΞ := hcb.KΞ }
  refine ⟨sx, c.h0, sx0, hv, Consts.h0_pos hc, fun V _ _ R H S hN hR hh => ?_⟩
  have h1 : R.h ≤ 1 := hh.trans Consts.h0_le_one
  have hhp := H.h_pos
  refine ⟨JRow_of_SwRow hc hp hs hJF hJM H h1 S, hh, ?_⟩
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
    _ = _ := by rw [hsx]; ring

/-- **(N3) を、`q = p_b − 1` で段 2 の結論と、`G_n` の和から出す**：`Ξ_n = ‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹} + G_n`（192 の 1 節）の 1 歩の行
`Ξ_n ≤ C_Ξh^{−1}(max_{k≤n}𝓔_k + X) + G_n`（初めの 2 項は 187 の 5 節の (2.5) と、曲線の空間の逆不等式 `‖∂_s²ν_θ‖ ≤ Ch^{−1}‖ξ_θ‖_{H¹}`）と、
**1 歩ごとには抑えられない分の和** `Σ_nτG_n ≤ K_Gh^{p_b−1}`（192 の 1 節の上界は `p ≤ 4` で `Ch^{p−1/2}`、この内。(2.5) からは出ない）から
`Σ_nτΞ_n ≤ K·h^{p_b − 1}`。**今の証明で言えるのはここまで**（192 の 2 節の (N3)）。`K` は走りの全称の前。 -/
theorem crest_N3_now (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {CΞ : ℝ} (hCΞ : 0 ≤ CΞ) {KG : ℝ} (hKG : 0 ≤ KG) :
    ∃ K h0 : ℝ, 0 ≤ K ∧ 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      (R : Run V) (Rb : BudgetChain.Run ι) (G : ℕ → ℝ),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 →
      (∀ n < R.N, Rb.Ξ n ≤ CΞ * R.h ^ (-1:ℝ) * (R.Edm n + R.X c.p) + G n) →
      ∑ n ∈ range R.N, R.τ * G n ≤ KG * R.h ^ (pb - 1) →
        ∑ n ∈ range Rb.N, Rb.τ * Rb.Ξ n ≤ K * Rb.h ^ (pb - 1) := by
  obtain ⟨sx, h0, sx0, -, h0p, key⟩ :=
    crest_X c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  have K0 := Consts.K_nonneg hc
  have T0 := hc.T
  refine ⟨c.T * (CΞ * ((c.K + 1) * sx)) + KG, h0, by positivity, h0p,
    fun V ι _ _ R Rb G H S hN hR Li hh curve Gs => ?_⟩
  obtain ⟨J, hh0, Xle⟩ := key V R H S hN hR hh
  have hhp := H.h_pos
  have τ0 := τ_nonneg hc H
  have hm := (rpow_pos_of_pos hhp (-1:ℝ)).le
  have bound := (convergence_run c hc R H J hh0).1
  have per : ∀ n ∈ range R.N, R.τ * Rb.Ξ n
      ≤ R.τ * (CΞ * ((c.K + 1) * sx) * R.h ^ (pb - 1)) + R.τ * G n := fun n hn => by
    have hn' := mem_range.mp hn
    have b : R.Edm n ≤ c.K * R.X c.p := partialSups_le _ _ _ fun k hk =>
      bound k (hk.trans hn'.le)
    have e : R.h ^ (-1:ℝ) * R.h ^ pb = R.h ^ (pb - 1) := by
      rw [← rpow_add hhp]; congr 1; ring
    rw [← mul_add]
    refine mul_le_mul_of_nonneg_left ((curve n hn').trans (add_le_add_left ?_ _)) τ0
    calc CΞ * R.h ^ (-1:ℝ) * (R.Edm n + R.X c.p)
        ≤ CΞ * R.h ^ (-1:ℝ) * ((c.K + 1) * (sx * R.h ^ pb)) := by
          refine mul_le_mul_of_nonneg_left ?_ (mul_nonneg hCΞ hm)
          have : R.Edm n + R.X c.p ≤ (c.K + 1) * R.X c.p := by linarith
          exact this.trans (mul_le_mul_of_nonneg_left Xle (by linarith))
      _ = CΞ * ((c.K + 1) * sx) * (R.h ^ (-1:ℝ) * R.h ^ pb) := by ring
      _ = _ := by rw [e]
  have s1 := sum_le_sum per
  rw [sum_add_distrib, sum_const, card_range, nsmul_eq_mul] at s1
  rw [Li.N, Li.τ, Li.h, add_mul]
  have k : 0 ≤ CΞ * ((c.K + 1) * sx) * R.h ^ (pb - 1) :=
    mul_nonneg (by positivity) (rpow_pos_of_pos hhp _).le
  have := mul_le_mul_of_nonneg_right H.horizon k
  linarith

/-- **段 1 と段 2 をつないだ 1 本の定理・主な文（`N_替` の形）**：収束の仮定（`Core`・`SwRow`）＋数え `N_替 ≤ C_c h^{−κ}`（κ ≥ 2）＋
残差 `R ≤ c_R h^{p_b}` ＋つなぎ（`Link`）⇒ 局所の収支の仮定の下で、全部の箱 `F ≤ C h^q + C₇h^{−1}Σ_nΩ_n`、
最大の箱 `|Q_e| ≤ C h^{q−1/2} + C₇h^{−1}Σ_nΩ_n^∞`（192 の (L-全)(L-大)）。
**点の写しの残りの和 `Σ_nΩ_n` には条件を置かず、右辺に残す**（(Z3) は、どの仮定の欄にも無い）。`p_b = 5 − κ/2`、`q` ＝曲線の誤差の入力 (N3) の次数
（`p_b − 1 ≤ q ≤ p_b − 1/2`。今の証明で言えるのは `q = p_b − 1`：`crest_N3_now`）。
`C`・`h₀` は定数だけで決まり、走りの全称の前に在る。(N1)(N2) は段 2 の結論から出す。
**最大の箱の結論は仮定つきの読み**（`LocalMaxΩ` の (Z2) の最大の列を仮定）。その列を使わない読みは `BudgetNowLink.crest_budget_direct_Ω`。
帯の箱は入れない。192 の行は、2 相の粘性が同じ時の物。 -/
theorem crest_budget_Ω (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) :
    ∃ C h0 : ℝ, 0 ≤ C ∧ 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
      [Fintype ι] (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 →
        (LocalAllΩ cb Rb →
          Rb.F ≤ C * R.h ^ Rb.q + cb.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range Rb.N, Rb.Ω n)
        ∧ (LocalMaxΩ cb Rb → ∀ e, |Rb.Q e|
          ≤ C * R.h ^ (Rb.q - 1 / 2) + cb.C7 * R.h ^ (-1:ℝ) * ∑ n ∈ range Rb.N, Rb.Ωinf n) := by
  obtain ⟨sx, h0, sx0, hv, h0p, key⟩ :=
    crest_X c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  refine ⟨(bridge c sx l cb).withEU.C0, h0, (BudgetChain.Consts.withEU_valid hv).C0_nonneg, h0p,
    fun V ι _ _ _ R Rb H S hN hR Li hh => ?_⟩
  obtain ⟨J, hh0, Xle⟩ := key V R H S hN hR hh
  refine ⟨fun Lo => ?_, fun Lm e => ?_⟩
  · have t : Rb.F ≤ (bridge c sx l cb).C0 * Rb.h ^ Rb.q
        + cb.C7 * Rb.h ^ (-1:ℝ) * ∑ n ∈ range Rb.N, Rb.Ω n := BudgetChain.L_all_Ω _ hv Rb
      (allBoxesΩ_of_local c hc l hl cb hcb sx0 R Rb H J Lo Li hh0 Xle)
    have m := mul_le_mul_of_nonneg_right (BudgetChain.Consts.C0_le_withEU hv)
      (rpow_pos_of_pos Lo.h_pos Rb.q).le
    rw [Li.h] at t m
    linarith
  · obtain ⟨B, M⟩ := maxRowsΩ_of_local c hc l hl cb hcb sx0 R Rb H J Lm Li hh0 Xle
    have t : |Rb.Q e| ≤ (bridge c sx l cb).withEU.C0 * Rb.h ^ (Rb.q - 1 / 2)
        + cb.C7 * Rb.h ^ (-1:ℝ) * ∑ n ∈ range Rb.N, Rb.Ωinf n :=
      BudgetChain.L_max_EU_Ω _ hv Rb B M Lm.Z2 e
    rwa [Li.h] at t

/-- **系①・全部の箱（残差の条件 `R ≤ c_Rh^{p_b}` だけで読んだ数。192 の系 1・系 2）**：(Z3) でなく、点の写しの残りの和が残差の和に含まれる事
`Σ_nΩ_n ≤ C_Ω·R`（192 の 1 節の `Ω_n` の行「どれも R の和に在る」）を仮定して、`F ≤ C h^{p_b − 1}`。`C_Ω` は走りの全称の前の数。 -/
theorem crest_budget_R (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 → LocalAllΩ cb Rb →
      ∑ n ∈ range Rb.N, Rb.Ω n ≤ CΩ * R.R → Rb.F ≤ C * R.h ^ (pb - 1) := by
  obtain ⟨C, h0, C0, h0p, key⟩ := crest_budget_Ω c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  refine ⟨C + cb.C7 * (CΩ * l.cR), h0, h0p, fun V ι _ _ _ R Rb H S hN hR Li hh Lo hΩ => ?_⟩
  have t := (key V ι R Rb H S hN hR Li hh).1 Lo
  have h1 : R.h ≤ 1 := by rw [← Li.h]; exact Lo.h_le_one
  have q1 : pb - 1 ≤ Rb.q := by rw [← Li.p]; exact Lo.q_range.1
  have m := mul_le_mul_of_nonneg_left (rpow_le_rpow_of_exponent_ge H.h_pos h1 q1) C0
  have o := BudgetChain.omega_le (a := -1) (θ := pb - 1) H.h_pos h1 hcb.C7 (mul_nonneg hCΩ hl.cR)
    (hΩ.trans (by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left hR hCΩ)) (by linarith)
  rw [add_mul]
  linarith

/-- **系①・主：`N_替 ≤ C_c h^{−2}`（(E2) の帰結。`R ≤ Ch⁴` の時）⇒ 全部の箱 `F ≤ C h³`**。(Z3) は仮定しない（`Σ_nΩ_n ≤ C_Ω·R` だけ）。 -/
theorem crest_budget_R_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc)
    {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.R ≤ l.cR * R.h ^ (4:ℝ) →
      Link c l 4 R Rb → R.h ≤ h0 → LocalAllΩ cb Rb →
      ∑ n ∈ range Rb.N, Rb.Ω n ≤ CΩ * R.R → Rb.F ≤ C * R.h ^ (3:ℝ) := by
  have t := crest_budget_R c hc hp s hs hJF hJM l hl cb hcb Cc hCc 2 4 (le_refl _) (by norm_num) hCΩ
  rwa [show ((4:ℝ) - 1) = 3 by norm_num] at t

/-- **系①・(E2) なしの数え（`N_替 ≤ C h^{−3}`。窓の下の文で、橋 `core_of_win_noE2` を通して実の総数で当てる）⇒ 全部の箱 `F ≤ C h^{2.5}`**。(Z3) は仮定しない（`Σ_nΩ_n ≤ C_Ω·R` だけ）。 -/
theorem crest_budget_R_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc)
    {CΩ : ℝ} (hCΩ : 0 ≤ CΩ) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) →
      Link c l (7 / 2) R Rb → R.h ≤ h0 → LocalAllΩ cb Rb →
      ∑ n ∈ range Rb.N, Rb.Ω n ≤ CΩ * R.R → Rb.F ≤ C * R.h ^ (5 / 2 : ℝ) := by
  have t := crest_budget_R c hc hp s hs hJF hJM l hl cb hcb Cc hCc 3 (7 / 2) (by norm_num)
    (by norm_num) hCΩ
  rwa [show ((7:ℝ) / 2 - 1) = 5 / 2 by norm_num] at t

/-- **段 1 と段 2 をつないだ 1 本の定理・丸めの和の仮定つきの系（系②。`LocalAll`・`LocalMax` の欄 (Z3)。主な文は `crest_budget_Ω`）**：収束の仮定（`Core`・`SwRow`）＋数え `N_替 ≤ C_c h^{−κ}`（κ ≥ 2）＋
残差 `R ≤ c_R h^{p_b}` ＋つなぎ（`Link`）⇒ 局所の収支の仮定の下で、全部の箱 `F ≤ C h^q`、最大の箱 `|Q_e| ≤ C h^{q−1/2}`、
`p_b = 5 − κ/2`、`q` ＝曲線の誤差の入力 (N3) の次数（`p_b − 1 ≤ q ≤ p_b − 1/2`。今の証明で言えるのは `q = p_b − 1`：`crest_N3_now`）。
`C`・`h₀` は定数だけで決まり、走りの全称の前に在る。(N1)(N2) は段 2 の結論から出す。
**最大の箱の結論は仮定つきの読み**（`LocalMax` の (Z2) の最大の列を仮定）。その列を使わない読みは `BudgetNowLink.crest_budget_direct_Ω`。
帯の箱は入れない。 -/
theorem crest_budget (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
    (hpb : pb = 5 - κ / 2) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
      Link c l pb R Rb → R.h ≤ h0 →
        (LocalAll cb Rb → Rb.F ≤ C * R.h ^ Rb.q)
        ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ (Rb.q - 1 / 2)) := by
  obtain ⟨C, h0, -, h0p, key⟩ := crest_budget_Ω c hc hp s hs hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  refine ⟨C + cb.C7 * cb.KΩ, h0, h0p, fun V ι _ _ _ R Rb H S hN hR Li hh =>
    ⟨fun Lo => ?_, fun Lm e => ?_⟩⟩
  · have t := (key V ι R Rb H S hN hR Li hh).1 Lo.toLocalAllΩ
    have o := BudgetChain.omega_le (a := -1) (θ := Rb.q) Lo.h_pos Lo.h_le_one hcb.C7 hcb.KΩ Lo.Z3
      (by linarith [Lo.q_range.2])
    rw [Li.h] at o
    rw [add_mul]
    linarith
  · have t := (key V ι R Rb H S hN hR Li hh).2 (Lm.toΩ hcb) e
    have o := BudgetChain.omega_le (a := -1) (θ := Rb.q - 1 / 2) Lm.h_pos Lm.h_le_one hcb.C7 hcb.KΩ
      Lm.Z3 (by linarith [Lm.q_range.2])
    rw [Li.h] at o
    rw [add_mul]
    linarith

/-- **系②・主（丸めの和の仮定つき：`LocalAll`・`LocalMax` の欄 (Z3)）：`N_替 ≤ C_c h^{−2}`（(E2) の帰結）⇒ 入力 4 次**。`q = 3`（今の仮定）で全部の箱 `F ≤ C h³`、最大の箱 `|Q_e| ≤ C h^{2.5}`。
`q = 3.5`（**証明の無い仮定 (β₂) と、欄 (Z3)〔丸めの項の大きさ〕の下**。192 の 9・14 節、Issue #892）で全部の箱 `F ≤ C h^{3.5}`、最大の箱 `|Q_e| ≤ C h³`。
最大の箱は**仮定つきの読み**（`LocalMax` の (Z2) の最大の列）。`N_替 ≤ C_c h^{−2}` が (E2) そのものから出る所は、名前つきの仮定 (i)(ii) と 1 つの角を読む場所の有界（`c_表`）の下で、`swCount` の限りとして `SwitchCount.inWin_of_E2`（紙の `N_替` との比は (99)）
（帰結と言えるのは、`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る）。 -/
theorem crest_budget_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.R ≤ l.cR * R.h ^ (4:ℝ) →
      Link c l 4 R Rb → R.h ≤ h0 →
        (LocalAll cb Rb → (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ))
          ∧ (Rb.q = 7 / 2 → Rb.F ≤ C * R.h ^ (7 / 2 : ℝ)))
        ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ))
          ∧ (Rb.q = 7 / 2 → |Rb.Q e| ≤ C * R.h ^ (3:ℝ))) := by
  obtain ⟨C, h0, h0p, key⟩ :=
    crest_budget c hc hp s hs hJF hJM l hl cb hcb Cc hCc 2 4 (le_refl _) (by norm_num)
  refine ⟨C, h0, h0p, fun V ι _ _ _ R Rb H S hN hR Li hh => ?_⟩
  have k := key V ι R Rb H S hN hR Li hh
  refine ⟨fun Lo => ⟨fun hq => ?_, fun hq => ?_⟩, fun Lm e => ⟨fun hq => ?_, fun hq => ?_⟩⟩
  · have t := k.1 Lo
    rwa [hq] at t
  · have t := k.1 Lo
    rwa [hq] at t
  · have t := k.2 Lm e
    rwa [hq, show (3:ℝ) - 1 / 2 = 5 / 2 by norm_num] at t
  · have t := k.2 Lm e
    rwa [hq, show (7 / 2 : ℝ) - 1 / 2 = 3 by norm_num] at t

/-- **系②・(E2) なしの数え（丸めの和の仮定つき：同。数えは橋 `core_of_win_noE2` を通して実の総数で当てる）：`N_替 ≤ C h^{−3}` ⇒ 入力 3.5 次**。`q = 2.5`（今の仮定）で全部の箱 `F ≤ C h^{2.5}`、最大の箱 `|Q_e| ≤ C h²`。
`q = 3`（**(β₂) と、欄 (Z3) の下**）で全部の箱 `F ≤ C h³`、最大の箱 `|Q_e| ≤ C h^{2.5}`。最大の箱は仮定つきの読み。 -/
theorem crest_budget_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
    (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) :
    ∃ C h0 : ℝ, 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
      (R : Run V) (Rb : BudgetChain.Run ι),
      Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) →
      Link c l (7 / 2) R Rb → R.h ≤ h0 →
        (LocalAll cb Rb → (Rb.q = 5 / 2 → Rb.F ≤ C * R.h ^ (5 / 2 : ℝ))
          ∧ (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ)))
        ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 5 / 2 → |Rb.Q e| ≤ C * R.h ^ (2:ℝ))
          ∧ (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ))) := by
  obtain ⟨C, h0, h0p, key⟩ :=
    crest_budget c hc hp s hs hJF hJM l hl cb hcb Cc hCc 3 (7 / 2) (by norm_num) (by norm_num)
  refine ⟨C, h0, h0p, fun V ι _ _ _ R Rb H S hN hR Li hh => ?_⟩
  have k := key V ι R Rb H S hN hR Li hh
  refine ⟨fun Lo => ⟨fun hq => ?_, fun hq => ?_⟩, fun Lm e => ⟨fun hq => ?_, fun hq => ?_⟩⟩
  · have t := k.1 Lo
    rwa [hq] at t
  · have t := k.1 Lo
    rwa [hq] at t
  · have t := k.2 Lm e
    rwa [hq, show (5 / 2 : ℝ) - 1 / 2 = 2 by norm_num] at t
  · have t := k.2 Lm e
    rwa [hq, show (3:ℝ) - 1 / 2 = 5 / 2 by norm_num] at t

/-! ## 8. 空でない事

`V = ℝ`、空間は全部 `⊤`、相手は 0（厳密解 0）、数値解は「段の式に整合の残り `τh^p` が在る」中点の歩：
`y_m(1 + τ/2) = y_n + τh^p`、`y_{n+1} = 2y_m − y_n`、`y_0 = h^p`、`τ = h²`。
**誤差も散逸も 0 でない**（`𝓔_n = y_n > 0`、`a(e_m,e_m) = y_m² > 0`）。(Rem) は Young（`4τh^p y_m ≤ ½τy_m² + 8τh^{2p}`）と
歩の数で、`C_F = 8` の項を本当に使う。
**自明に成る欄**：空間が全部なので `G = 0`・`ζ′ = 0` で、(J) の行・`N_替` の行（`N_替 = 0`）・(E2) なしの行は `0 ≤ …`。相手が視野に依らないので (T) は `0 ≤ 0`。
残差・取り替え・勾配の分・界面の分は 0。CREST の走りではない。 -/

/-- 例の定数（窓は `q = 5/2`・`μ = 1`）。 -/
noncomputable def exConsts (p : ℝ) : Consts :=
  { p := p, q := 5 / 2, μ := 1, θ := 1, ε := 1, T := 1, c1 := 1, c2 := 1, c0 := 0, cN := 0, B := 0,
    C0 := 1, CT := 0, CF := 8, CM := 0, Ce := 0, CL := 0, JF := 0, JM := 0 }

theorem exConsts_valid {p : ℝ} (hp : 7 / 2 ≤ p) : (exConsts p).Valid := by
  constructor <;> simp only [exConsts] <;> norm_num <;> linarith

/-- 例の歩の端の値。 -/
noncomputable def exY (h p : ℝ) : ℕ → ℝ
  | 0 => h ^ p
  | n + 1 => 2 * ((exY h p n + h ^ 2 * h ^ p) / (1 + h ^ 2 / 2)) - exY h p n

/-- 例の段の値。 -/
noncomputable def exYm (h p : ℝ) (n : ℕ) : ℝ := (exY h p n + h ^ 2 * h ^ p) / (1 + h ^ 2 / 2)

/-- 例の走り。 -/
noncomputable def exRun (h p : ℝ) (N : ℕ) : Run ℝ :=
  { h := h, τ := h ^ 2, N := N, R := 0, Nsw := 0, Zm := fun _ => ⊤, Z1 := fun _ => ⊤,
    y := exY h p, ym := exYm h p, q' := fun _ => 0,
    a := fun _ => LinearMap.mul ℝ ℝ, L := fun _ => (-(h ^ 2 * h ^ p)) • LinearMap.id,
    Φ := fun _ => 0, b := fun _ => 0, c := fun _ _ => 0, cm := fun _ _ => 0, c1 := fun _ _ => 0,
    g := fun _ _ => 0, G0 := fun _ => 0 }

section Example

variable {h p : ℝ} {N : ℕ}

theorem ex_inner (a b : ℝ) : ⟪a, b⟫_ℝ = a * b := by simp [mul_comm]

theorem ex_P (n : ℕ) (v : ℝ) : ((exRun h p N).Z1 n).starProjection v = v :=
  Submodule.starProjection_eq_self_iff.mpr Submodule.mem_top

theorem ex_Y_pos (hh : 0 < h) (h1 : h ≤ 1) (n : ℕ) : 0 < exY h p n := by
  have H0 := rpow_pos_of_pos hh p
  have t1 : h ^ 2 ≤ 1 := pow_le_one₀ hh.le h1
  induction n with
  | zero => exact H0
  | succ n ih =>
    show 0 < 2 * ((exY h p n + h ^ 2 * h ^ p) / (1 + h ^ 2 / 2)) - exY h p n
    have e : 2 * ((exY h p n + h ^ 2 * h ^ p) / (1 + h ^ 2 / 2)) - exY h p n
        = (exY h p n * (1 - h ^ 2 / 2) + 2 * (h ^ 2 * h ^ p)) / (1 + h ^ 2 / 2) := by
      field_simp; ring
    rw [e]
    have := mul_pos ih (by linarith : 0 < 1 - h ^ 2 / 2)
    have : 0 < h ^ 2 * h ^ p := by positivity
    exact div_pos (by linarith) (by positivity)

theorem ex_Ym_pos (hh : 0 < h) (h1 : h ≤ 1) (n : ℕ) : 0 < exYm h p n := by
  have := ex_Y_pos (p := p) hh h1 n
  have : 0 < h ^ 2 * h ^ p := by have := rpow_pos_of_pos hh p; positivity
  unfold exYm; positivity

theorem ex_u (M n : ℕ) : (exRun h p N).u M n = exY h p n := by
  show exY h p n - 0 = _
  rw [sub_zero]

theorem ex_em (M n : ℕ) : (exRun h p N).em M n = exYm h p n := by
  show exYm h p n - 0 = _
  rw [sub_zero]

theorem ex_G (M n : ℕ) : (exRun h p N).G M n = 0 := by
  unfold Run.G; rw [ex_P, sub_self]

theorem ex_ζ (M n : ℕ) : (exRun h p N).ζ M n = 0 := by
  unfold Run.ζ; rw [ex_P, ex_G, sub_self, sub_zero]

theorem ex_J (M n : ℕ) : (exRun h p N).J M n = 0 := by
  unfold Run.J; rw [ex_ζ]; simp

theorem ex_Ar (M n : ℕ) : (exRun h p N).Ar M n = exYm h p n * exYm h p n := by
  unfold Run.Ar; rw [ex_em]; rfl

theorem ex_S (M n : ℕ) : (exRun h p N).S M n = 4 * (h ^ 2 * h ^ p) * exYm h p n := by
  have r0 : (exRun h p N).r' M n = 0 := by
    show (2:ℝ) • (0:ℝ) - 0 - 0 - 0 = 0
    simp
  have d0 : (exRun h p N).d M n = 0 := by
    show (0:ℝ) - 0 = 0
    simp
  have q0 : (exRun h p N).q' n = 0 := rfl
  have g0 : (exRun h p N).g M n = 0 := rfl
  have cm0 : (exRun h p N).cm M n = 0 := rfl
  have c0 : (exRun h p N).c M n = 0 := rfl
  have L0 : (exRun h p N).L n (exYm h p n) = -(h ^ 2 * h ^ p) * exYm h p n := rfl
  have τ0 : (exRun h p N).τ = h ^ 2 := rfl
  unfold Run.S
  rw [r0, d0, q0, g0, cm0, c0, ex_em, L0, τ0]
  simp only [map_zero, LinearMap.zero_apply, inner_zero_right, inner_zero_left, norm_zero,
    add_zero, sub_zero, mul_zero, sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow]
  ring

theorem ex_Ed (hh : 0 < h) (h1 : h ≤ 1) (n : ℕ) : (exRun h p N).Ed n = exY h p n := by
  have y0 := (ex_Y_pos (p := p) hh h1 n).le
  show √(‖(exRun h p N).u n n‖ ^ 2 + 0) = _
  rw [ex_u, add_zero, Real.norm_of_nonneg y0, Real.sqrt_sq y0]

theorem ex_X : (exRun h p N).X p = h ^ p + (h ^ 2) ^ 2 := by
  show h ^ p + (h ^ 2) ^ 2 + 0 + √(0:ℝ) * h ^ 5 = _
  rw [Real.sqrt_zero]; ring

theorem ex_Γ (M n : ℕ) : (exRun h p N).Γ M n = 0 := by
  cases n with
  | zero => rfl
  | succ k => exact ex_G M k

/-- 例は `Core` を満たす（`0 < h ≤ 1`・`N h² ≤ 1`）。 -/
theorem ex_core (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) :
    Core (exConsts p) (exRun h p N) := by
  have H0 := rpow_pos_of_pos hh p
  have den : (1 + h ^ 2 / 2 : ℝ) ≠ 0 := by positivity
  refine
    { h_pos := hh
      S_lo := ?_
      S_hi := ?_
      horizon := hN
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
  · show (1:ℝ) * h ^ 2 ≤ h ^ 2
    linarith
  · show h ^ 2 ≤ (1:ℝ) * h ^ 2
    linarith
  · show (0:ℝ) ≤ 0 * h ^ ((5 / 2 : ℝ) + 1)
    exact le_of_eq (zero_mul _).symm
  · show √(0:ℝ) * h ^ 5 ≤ 0 * h ^ ((5 / 2 : ℝ) + 1)
    rw [Real.sqrt_zero, zero_mul, zero_mul]
  · show ∑ _n ∈ range N, (0:ℝ) ≤ 0
    exact le_of_eq sum_const_zero
  · intro n _
    rw [ex_P]
    show exY h p (n + 1) = (2:ℝ) • exYm h p n - exY h p n + 0
    rw [add_zero, smul_eq_mul]
    rfl
  · intro n _ v _
    show ⟪exYm h p n - exY h p n, v⟫_ℝ + h ^ 2 / 2 * (exYm h p n * v) + -(h ^ 2 * h ^ p) * v = 0
    rw [ex_inner]
    unfold exYm
    field_simp
    ring
  · rw [ex_Ed hh h1]
    show h ^ p ≤ 1 * (exRun h p N).X p
    rw [ex_X]
    nlinarith [sq_nonneg (h ^ 2)]
  · intro M _ _ n _
    show ‖(0:ℝ) - 0‖ ≤ 0 * _
    simp
  · intro M hM _ m _
    simp only [ex_S, ex_Ar, ex_ζ]
    show ∑ n ∈ range M, (4 * (h ^ 2 * h ^ p) * exYm h p n + ((0:ℝ) - 0))
      ≤ 1 / 2 * (h ^ 2 * ∑ n ∈ range M, exYm h p n * exYm h p n)
        + 1 / 4 * ∑ _n ∈ range M, ‖(0:ℝ)‖ ^ 2 + 8 * (exRun h p N).X p ^ 2
        + 0 * (exRun h p N).X p * m + 0 * h ^ (1:ℝ) * m ^ 2
        + 0 * ∑ n ∈ range M, (h ^ 2 + 0) * (exRun h p N).Emx M n ^ 2
    have per : ∀ n, 4 * (h ^ 2 * h ^ p) * exYm h p n
        ≤ 1 / 2 * (h ^ 2 * (exYm h p n * exYm h p n)) + 8 * h ^ 2 * (h ^ p) ^ 2 := fun n => by
      nlinarith [mul_nonneg (sq_nonneg h) (sq_nonneg (exYm h p n - 4 * h ^ p))]
    have s1 : ∑ n ∈ range M, (4 * (h ^ 2 * h ^ p) * exYm h p n + ((0:ℝ) - 0))
        ≤ ∑ n ∈ range M,
          (1 / 2 * (h ^ 2 * (exYm h p n * exYm h p n)) + 8 * h ^ 2 * (h ^ p) ^ 2) :=
      sum_le_sum fun n _ => by have := per n; linarith
    have s2 : ∑ n ∈ range M,
          (1 / 2 * (h ^ 2 * (exYm h p n * exYm h p n)) + 8 * h ^ 2 * (h ^ p) ^ 2)
        = 1 / 2 * (h ^ 2 * ∑ n ∈ range M, exYm h p n * exYm h p n)
          + M * (8 * h ^ 2 * (h ^ p) ^ 2) := by
      rw [sum_add_distrib, sum_const, card_range, nsmul_eq_mul, ← mul_sum, ← mul_sum]
    have MT : (M:ℝ) * h ^ 2 ≤ 1 :=
      (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) (sq_nonneg h)).trans hN
    have HX : (h ^ p) ^ 2 ≤ (exRun h p N).X p ^ 2 := by
      rw [ex_X]
      exact pow_le_pow_left₀ H0.le (by nlinarith [sq_nonneg (h ^ 2)]) 2
    have z : ∑ _n ∈ range M, ‖(0:ℝ)‖ ^ 2 = 0 := by simp
    have k := mul_le_mul_of_nonneg_right MT (sq_nonneg (h ^ p))
    rw [z]
    nlinarith

/-- 例は (J) の行を満たす（`ζ′ = 0`・`G = 0` なので `0 ≤ …`）。 -/
theorem ex_JRow : JRow (exConsts p) (exRun h p N) := by
  intro M _ _ m _
  simp only [ex_J, ex_ζ, ex_Ar]
  show ∑ _n ∈ range M, (0:ℝ) ≤ -(1 / 2) * ∑ _n ∈ range M, ‖(0:ℝ)‖ ^ 2
    + 1 / 2 * (h ^ 2 * ∑ n ∈ range M, exYm h p n * exYm h p n)
    + 0 * (exRun h p N).X p ^ 2 + 0 * (exRun h p N).X p * m
  have a0 : 0 ≤ ∑ n ∈ range M, exYm h p n * exYm h p n :=
    sum_nonneg fun n _ => mul_self_nonneg _
  have z : ∑ _n ∈ range M, ‖(0:ℝ)‖ ^ 2 = 0 := by simp
  rw [sum_const_zero, z]
  nlinarith [mul_nonneg (sq_nonneg h) a0]

/-- 例は `N_替` の行を、定数 0 で満たす（`G = 0`・`N_替 = 0`）。 -/
theorem ex_SwRow : SwRow (exConsts p) ⟨0, 0, 0, 0⟩ (exRun h p N) := by
  refine ⟨fun M _ _ => ?_, fun M _ _ => ?_, fun M _ _ m _ => ?_⟩
  · rw [ex_Γ]; simp
  · simp only [ex_Γ]; simp
  · have l : ∑ n ∈ range M, -2 * ⟪(2:ℝ) • (exRun h p N).em M n - (exRun h p N).e M n
        + (exRun h p N).r' M n, (exRun h p N).G M n⟫_ℝ = 0 :=
      sum_eq_zero fun n _ => by rw [ex_G, inner_zero_right, mul_zero]
    have z : ∑ n ∈ range M, ‖(exRun h p N).ζ M n‖ ^ 2 = 0 :=
      sum_eq_zero fun n _ => by rw [ex_ζ]; simp
    have a0 : 0 ≤ ∑ n ∈ range M, (exRun h p N).Ar M n :=
      sum_nonneg fun n _ => by rw [ex_Ar]; exact mul_self_nonneg _
    have τ0 : 0 ≤ (exRun h p N).τ := sq_nonneg h
    have := mul_nonneg τ0 a0
    rw [l, z]
    simp only [zero_mul, mul_zero, add_zero]
    linarith

/-- 例は (E2) なしの行を `K_G = 0` で満たす（`G = 0`）。 -/
theorem ex_GRow : GRow (exConsts p) 0 (exRun h p N) := by
  intro M _ _ n _
  rw [ex_G]; simp

/-- 例の散逸の和は正。 -/
theorem ex_Dis_pos (hh : 0 < h) (h1 : h ≤ 1) (hN : 0 < N) : 0 < (exRun h p N).Dis N := by
  have e : (exRun h p N).Dis N = h ^ 2 * ∑ n ∈ range N, (exRun h p N).Ar N n
      + 1 / 4 * ∑ n ∈ range N, ‖(exRun h p N).ζ N n‖ ^ 2 := rfl
  rw [e]
  simp only [ex_Ar, ex_ζ]
  have z : ∑ _n ∈ range N, ‖(0:ℝ)‖ ^ 2 = 0 := by simp
  have pos : 0 < ∑ n ∈ range N, exYm h p n * exYm h p n :=
    sum_pos (fun n _ => mul_pos (ex_Ym_pos hh h1 n) (ex_Ym_pos hh h1 n))
      (nonempty_range_iff.mpr hN.ne')
  rw [z]
  have := mul_pos (pow_pos hh 2) pos
  linarith

end Example

/-- **空でない事（まとめ）**：(E2) ありの型（`p = 4`）と (E2) なしの型（`p = 3.5`、`K_G = 0`）のどちらでも、
仮定を全部満たし、`h ≤ h₀` で、歩の数が 1 以上、誤差 `𝓔_n` がどの時刻でも正、散逸の和が正の走りが在る。 -/
theorem nonvacuous : ∃ (h : ℝ) (N : ℕ) (Ra Rb : Run ℝ), 0 < h ∧ 0 < N ∧ Ra.N = N ∧ Rb.N = N ∧
    (Core (exConsts 4) Ra ∧ JRow (exConsts 4) Ra ∧ SwRow (exConsts 4) ⟨0, 0, 0, 0⟩ Ra ∧ Ra.h = h ∧ Ra.h ≤ (exConsts 4).h0
      ∧ (∀ n, 0 < Ra.Ed n) ∧ 0 < Ra.Dis N)
    ∧ (Core (exConsts (7 / 2)) Rb ∧ GRow (exConsts (7 / 2)) 0 Rb ∧ Rb.h = h
      ∧ Rb.h ≤ (exConsts (7 / 2)).h0 ∧ (∀ n, 0 < Rb.Ed n) ∧ 0 < Rb.Dis N) := by
  have va := exConsts_valid (p := 4) (by norm_num)
  have vb := exConsts_valid (p := 7 / 2) (by norm_num)
  obtain ⟨h, hh⟩ : ∃ h, h = min (exConsts 4).h0 (exConsts (7 / 2)).h0 := ⟨_, rfl⟩
  have hpos : 0 < h := by rw [hh]; exact lt_min (Consts.h0_pos va) (Consts.h0_pos vb)
  have ha : h ≤ (exConsts 4).h0 := by rw [hh]; exact min_le_left _ _
  have hb : h ≤ (exConsts (7 / 2)).h0 := by rw [hh]; exact min_le_right _ _
  have h1 : h ≤ 1 := ha.trans Consts.h0_le_one
  have h2 : 0 < h ^ 2 := pow_pos hpos 2
  have h21 : h ^ 2 ≤ 1 := pow_le_one₀ hpos.le h1
  have hN : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 := by
    have := Nat.floor_le (div_nonneg zero_le_one h2.le : (0:ℝ) ≤ 1 / h ^ 2)
    calc ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 / h ^ 2 * h ^ 2 :=
          mul_le_mul_of_nonneg_right this h2.le
      _ = 1 := by field_simp
  have Np : 0 < ⌊1 / h ^ 2⌋₊ := Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; linarith)
  refine ⟨h, ⌊1 / h ^ 2⌋₊, exRun h 4 _, exRun h (7 / 2) _, hpos, Np, rfl, rfl,
    ⟨ex_core hpos h1 hN, ex_JRow, ex_SwRow, rfl, ha, fun n => ?_, ex_Dis_pos hpos h1 Np⟩,
    ⟨ex_core hpos h1 hN, ex_GRow, rfl, hb, fun n => ?_, ex_Dis_pos hpos h1 Np⟩⟩
  · rw [ex_Ed hpos h1]; exact ex_Y_pos hpos h1 n
  · rw [ex_Ed hpos h1]; exact ex_Y_pos hpos h1 n

/-! ### 窓つきの系 1 の、空でない例（`exRun` に、数えと重みを足した物） -/

/-- 例の定数（`B = 1`）。 -/
noncomputable def exConstsW : Consts := { exConsts 4 with B := 1 }

/-- 例の走り：`exRun h 4 N` の重みを `b_n = h²` に替えた物。 -/
noncomputable def exRunW (h : ℝ) (N : ℕ) : Run ℝ := { exRun h 4 N with b := fun _ => h ^ 2 }

theorem exW_rows {h : ℝ} {N : ℕ} (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) {M : ℕ}
    (hM : M ≤ N) : CoreRows exConstsW ((exRunW h N).upto M M) ∧
      SwRow exConstsW ⟨0, 0, 0, 0⟩ ((exRunW h N).upto M M) := by
  have hc : exConstsW.Valid := { exConsts_valid (p := 4) (by norm_num) with B := zero_le_one }
  have hMN : (M:ℝ) * h ^ 2 ≤ 1 :=
    (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) (sq_nonneg h)).trans hN
  have H := ex_core (p := 4) hh h1 hMN
  have S : SwRow (exConsts 4) ⟨0, 0, 0, 0⟩ (exRun h 4 M) := ex_SwRow
  have H0 : Core { exConstsW with B := 1, cN := 0 } ((exRunW h N).upto M 0) :=
  { h_pos := H.h_pos, S_lo := H.S_lo, S_hi := H.S_hi, horizon := H.horizon, R_nonneg := H.R_nonneg
    R_small := H.R_small, Nsw_nonneg := H.Nsw_nonneg, Nsw_small := H.Nsw_small
    b_nonneg := fun _ => sq_nonneg h
    b_sum := by
      show ∑ _n ∈ range M, h ^ 2 ≤ 1
      rw [sum_const, card_range, nsmul_eq_mul]; exact hMN
    Φ_nonneg := H.Φ_nonneg, a_nonneg := H.a_nonneg
    step_eq := H.step_eq, stage_eq := H.stage_eq, ym_mem := H.ym_mem, cm_mem := H.cm_mem
    init := H.init, T := H.T
    Rem := fun M' h' w m Em => (H.Rem M' h' w m Em).trans (by
      refine add_le_add_right (le_of_eq ?_) _
      show (0:ℝ) * _ = 0 * _
      rw [zero_mul, zero_mul]) }
  have S0 : SwRow exConstsW ⟨0, 0, 0, 0⟩ ((exRunW h N).upto M 0) :=
    ⟨S.layer_end, S.lemmaG, S.pairs⟩
  exact ⟨CoreRows.mono hc ⟨_, _, H0⟩ (Nat.cast_nonneg M),
    S0.mono ⟨le_rfl, le_rfl, le_rfl, le_rfl⟩ hh (X_nonneg H0) (Nat.cast_nonneg M)⟩

/-- **空でない事（窓つきの系 1・系 2）**：どの `h₀ > 0`・どの窓の線 `h₁` にも、`convergence_win_E2` の仮定（窓 `r = 4`、`cnt ≤ h^{−2}`）と
`convergence_win_noE2` の仮定（窓 `r = q + μ`、`cnt ≤ h^{−3}`。この定数は `q + μ = 7/2`）を全部満たし、
替わった実の数 `cnt M = M`（1 歩に 1 か所。`C_* = 1`）と `Σb_n` が 0 でない走りが在る。
窓の限りは、この例では窓が無くても成る。`G = 0`・`R = 0` で、CREST の走りではない。 -/
theorem nonvacuous_win (h0 : ℝ) (h0p : 0 < h0) (h₁ : ℝ → ℝ) : ∃ (R : Run ℝ) (cnt : ℕ → ℝ),
    0 < R.h ∧ R.h ≤ h0 ∧
    (∀ M ≤ R.N, CoreRows exConstsW (R.upto M (cnt M)) ∧
      SwRow exConstsW ⟨0, 0, 0, 0⟩ (R.upto M (cnt M))) ∧
    (∀ r, InWin r h₁ R (fun M => cnt M ≤ 1 * R.h ^ (-(2:ℝ)))) ∧
    (∀ r, InWin r h₁ R (fun M => cnt M ≤ 1 * R.h ^ (-(3:ℝ)))) ∧
    (∀ r, InWin r h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ exConstsW.B)) ∧ R.R ≤ 0 * R.h ^ 4 ∧
    0 < cnt R.N ∧ 0 < ∑ n ∈ range R.N, R.b n ∧ ∀ n, 0 < R.Ed n := by
  obtain ⟨h, hh⟩ : ∃ h, h = min h0 1 := ⟨_, rfl⟩
  have hpos : 0 < h := by rw [hh]; exact lt_min h0p one_pos
  have h1 : h ≤ 1 := by rw [hh]; exact min_le_right _ _
  have h2 : 0 < h ^ 2 := pow_pos hpos 2
  have Np : 0 < ⌊1 / h ^ 2⌋₊ :=
    Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; linarith [pow_le_one₀ (n := 2) hpos.le h1])
  have fl : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) ≤ 1 / h ^ 2 := Nat.floor_le (div_nonneg zero_le_one h2.le)
  have hN : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 := by rwa [← le_div_iff₀ h2]
  have en : (1:ℝ) * h ^ (-(2:ℝ)) = 1 / h ^ 2 := by
    rw [rpow_neg hpos.le, one_mul, one_div]; congr 1; exact_mod_cast rpow_natCast h 2
  refine ⟨exRunW h ⌊1 / h ^ 2⌋₊, fun M => M, hpos, by rw [hh]; exact min_le_left _ _,
    fun M hM => exW_rows hpos h1 hN hM, fun _ _ _ M hM _ => ?_, fun _ _ _ M hM _ => ?_,
    fun _ _ _ M hM _ => ?_, ?_,
    Nat.cast_pos.mpr Np, ?_, fun n => ?_⟩
  · show (M:ℝ) ≤ 1 * h ^ (-(2:ℝ))
    rw [en]; exact (Nat.cast_le.mpr hM).trans fl
  · show (M:ℝ) ≤ 1 * h ^ (-(3:ℝ))
    have e3 : (1:ℝ) * h ^ (-(2:ℝ)) ≤ 1 * h ^ (-(3:ℝ)) :=
      mul_le_mul_of_nonneg_left (rpow_le_rpow_of_exponent_ge hpos h1 (by norm_num)) zero_le_one
    exact ((Nat.cast_le.mpr hM).trans (fl.trans (le_of_eq en.symm))).trans e3
  · show ∑ _n ∈ range M, h ^ 2 ≤ 1
    rw [sum_const, card_range, nsmul_eq_mul]
    exact (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) h2.le).trans hN
  · show (0:ℝ) ≤ 0 * h ^ 4
    rw [zero_mul]
  · show 0 < ∑ _n ∈ range ⌊1 / h ^ 2⌋₊, h ^ 2
    rw [sum_const, card_range, nsmul_eq_mul]
    exact mul_pos (Nat.cast_pos.mpr Np) h2
  · show 0 < (exRun h 4 ⌊1 / h ^ 2⌋₊).Ed n
    rw [ex_Ed hpos h1]; exact ex_Y_pos hpos h1 n

end CrestFormal.ConvergenceChain

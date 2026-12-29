import Mathlib
import CrestFormal.BudgetChain

/-! 研究 #842（一覧 8088600351 の 13 番・16 番）：ノート 192 の 2 つの行の、推論の鎖。

* **13 番**（192 の 9 節の (Z1) の行）：187 の 5.1 節の `R` の式（`R` は法線の残差の和 `Σ s_n` と接線の残差の和
  `S_t = Σ t_n` を含む）と、残差の限り `R ≤ c_R h^{p_b}` から、(Z1) の 2 行
  `Σ_n s_n ≤ K_s h^{p−1/2}`・`Σ_n t_n ≤ K_t h^{p−1/2}`（`K_s = K_t = c_R`、`p − 1/2 ≤ p_b`、`h ≤ 1`）。
* **16 番**（192 の 7 節）：(R4) の部品 (a)〜(i) の 1 箱の上界（名前つきの仮定。192 の表の行と 1 対 1）から、
  2 節の (R4) の 1 行 `‖δ^{n,4}‖_全, ‖δ^{n,4}‖_帯 ≤ C₄τ(X_n + Ξ_n + h^{1/2}A_n)`・
  `‖δ^{n,4}‖_大 ≤ C₄τ(X_n + h^{7/2} + h^{−1/2}(Ξ_n + E_n + U_n) + A_n)`（`Ξ_n = ‖∂_s²ν_θ‖ + ‖ξ_θ‖_{H¹} + G_n`：
  数値の曲線の誤差と、1 歩ごとには抑えられない分 `G_n`。192 の 1 節）。部品の行の中の、時間の 2 乗平均でだけ読める分は `Ξ_n` の中の `G_n` で受ける
  （192 の 7 節「1 歩ごとに読めない分」）。同じ訳で、(R4-c) は `Cτ³`、(R4-g) は `Cτ(h⁶ + hE_n)` と、紙の表より弱い冪（1 歩ごとに言える形）で置く。
  **(R4-b) の 3 欄（`rb_*`）の前の字（`Ξ_n` の項なし。全部・帯 `Cτh⁴`、最大 `Cτh^{7/2}`）には、紙の支えが無かった（Issue #892）。**
  今の字の支えは 192 の 7 節の補題 ν1 と、同じ節の「(R4-b) に入る、ほかの分」（`E_n + U_n` に比例する分。これの無い欄は、紙が支える物より
  強かった）。`Ξ_n` の歩の和が `h^{p−1/2}` まで小さい事（(N3) の `q = p − 1/2`）は、
  証明の無い仮定 (β₂)（192 の 14 節、Issue #892）の下でだけ。今の仮定では `h^{p−1}`。
  最大 → 全部は (G2)、帯は最大以下。(h) は `τ ≥ c₁h²` を使い、`C₄` は `1/c₁` を持つ（D2 #842 8088826447 の 16 番の読み）。

**Lean が確かめるのは鎖だけ。** 部品の 1 箱の上界そのもの（補題 A・G・1・1a・1b、跡・逆不等式・則の厳密さ）、
`R` の各項が 0 以上の量（ノルム）である事、今の CREST がこれらの仮定を満たす事は、どれも Lean の外。 -/

namespace CrestFormal.ResidualLines

open Finset Real

/-! ## 1. 13 番：`R ≤ c_R h^{p_b}` ⇒ (Z1) -/

/-- 187 の 5.1 節の `R` に入る、歩ごとの量（歩 `n = 0, …, N−1`）。 -/
structure Residual where
  /-- 格子の幅 -/
  h : ℝ
  /-- 刻み -/
  τ : ℝ
  /-- 歩の数 -/
  N : ℕ
  /-- 段の式の残差 `η_n` -/
  η : ℕ → ℝ
  /-- 並進の分 `m_n` -/
  m : ℕ → ℝ
  /-- 射影の残差 `‖q′_n‖` -/
  q : ℕ → ℝ
  /-- 拘束の外れ `κ_n` -/
  κ : ℕ → ℝ
  /-- 曲線の式の法線の残差 `s_n`（192 の 1 節の表） -/
  s : ℕ → ℝ
  /-- 曲線の式の接線の残差 `t_n = ‖σ_n·t‖_{H¹(Γ)}`（192 の 1 節の表） -/
  t : ℕ → ℝ
  /-- 面積の残差 `α_n`（`R` には絶対値で入る） -/
  α : ℕ → ℝ
  /-- 点の写しの反復の残り `‖ω_n‖`（半歩と全歩の両方と、Θ の中の反復を含む） -/
  ω : ℕ → ℝ
  /-- 像の曲線の標本の反復の残りの、界面の上の値 `‖ω_n^Γ‖_{L²(Γ)}` -/
  ωΓ : ℕ → ℝ
  /-- Θ の止めた残り `‖j_n^止‖` -/
  j : ℕ → ℝ

/-- 187 の 5.1 節の式（紙の R に 2026-12-28 に足した 2 つ、`Σ‖ω_n^Θ‖` と `S(z)` を除いた形）：
`R = (Ση_n²/τ)^{1/2} + Σ(m_n + ‖q′_n‖ + κ_n + τh^{−3/2}κ_n + s_n + ‖σ_n·t‖_{H¹} + |α_n| + ‖ω_n‖
  + ‖ω_n^Γ‖_{L²(Γ)} + ‖j_n^止‖)`。 -/
noncomputable def Residual.R (r : Residual) : ℝ :=
  √((∑ n ∈ range r.N, r.η n ^ 2) / r.τ)
    + ∑ n ∈ range r.N, (r.m n + r.q n + r.κ n + r.τ * r.h ^ (-(3 / 2) : ℝ) * r.κ n
        + r.s n + r.t n + |r.α n| + r.ω n + r.ωΓ n + r.j n)

/-- 記号の定め：`R` の項はノルム（0 以上）、`τ ≥ 0`、`h ≥ 0`。 -/
structure Residual.Nonneg (r : Residual) : Prop where
  h : 0 ≤ r.h
  τ : 0 ≤ r.τ
  m : ∀ n < r.N, 0 ≤ r.m n
  q : ∀ n < r.N, 0 ≤ r.q n
  κ : ∀ n < r.N, 0 ≤ r.κ n
  s : ∀ n < r.N, 0 ≤ r.s n
  t : ∀ n < r.N, 0 ≤ r.t n
  ω : ∀ n < r.N, 0 ≤ r.ω n
  ωΓ : ∀ n < r.N, 0 ≤ r.ωΓ n
  j : ∀ n < r.N, 0 ≤ r.j n

/-- **192 の 9 節の (Z1) の行の 1 句「`Σs_n ≤ R`、`S_t = Σt_n ≤ R`」**（和の形：`Σs_n + Σt_n ≤ R`）。 -/
theorem sum_s_add_sum_t_le_R (r : Residual) (hr : r.Nonneg) :
    ∑ n ∈ range r.N, r.s n + ∑ n ∈ range r.N, r.t n ≤ r.R := by
  have h0 : 0 ≤ √((∑ n ∈ range r.N, r.η n ^ 2) / r.τ) := Real.sqrt_nonneg _
  have hp : 0 ≤ r.h ^ (-(3 / 2) : ℝ) := rpow_nonneg hr.h _
  have key : ∑ n ∈ range r.N, (r.s n + r.t n)
      ≤ ∑ n ∈ range r.N, (r.m n + r.q n + r.κ n + r.τ * r.h ^ (-(3 / 2) : ℝ) * r.κ n
        + r.s n + r.t n + |r.α n| + r.ω n + r.ωΓ n + r.j n) := by
    refine sum_le_sum fun n hn => ?_
    have hn' : n < r.N := by simpa using hn
    have a1 := hr.m n hn'
    have a2 := hr.q n hn'
    have a3 := hr.κ n hn'
    have a4 : 0 ≤ r.τ * r.h ^ (-(3 / 2) : ℝ) * r.κ n := mul_nonneg (mul_nonneg hr.τ hp) a3
    have a5 := abs_nonneg (r.α n)
    have a6 := hr.ω n hn'
    have a7 := hr.j n hn'
    have a8 := hr.ωΓ n hn'
    linarith
  rw [sum_add_distrib] at key
  unfold Residual.R
  linarith

/-- `Σ_n s_n ≤ R`。 -/
theorem sum_s_le_R (r : Residual) (hr : r.Nonneg) : ∑ n ∈ range r.N, r.s n ≤ r.R := by
  have := sum_s_add_sum_t_le_R r hr
  have t0 : 0 ≤ ∑ n ∈ range r.N, r.t n := sum_nonneg fun n hn => hr.t n (by simpa using hn)
  linarith

/-- `S_t = Σ_n t_n ≤ R`。 -/
theorem sum_t_le_R (r : Residual) (hr : r.Nonneg) : ∑ n ∈ range r.N, r.t n ≤ r.R := by
  have := sum_s_add_sum_t_le_R r hr
  have s0 : 0 ≤ ∑ n ∈ range r.N, r.s n := sum_nonneg fun n hn => hr.s n (by simpa using hn)
  linarith

/-- 冪の読み替え：`0 < h ≤ 1`、`p − 1/2 ≤ p_b`、`c_R ≥ 0` なら `c_R h^{p_b} ≤ c_R h^{p−1/2}`。 -/
theorem line_power {h cR p pb : ℝ} (hh : 0 < h) (h1 : h ≤ 1) (hc : 0 ≤ cR) (hp : p - 1 / 2 ≤ pb) :
    cR * h ^ pb ≤ cR * h ^ (p - 1 / 2) :=
  mul_le_mul_of_nonneg_left (rpow_le_rpow_of_exponent_ge hh h1 hp) hc

/-- **13 番：残差の限り `R ≤ c_R h^{p_b}` から (Z1) の 2 行**（192 の 2 節の (Z) の表の (Z1) の 2 行。
3 つの読みで同じ字）。`K_s = K_t = c_R`。3 つめは和の形（`K_s + K_t` でなく `c_R` 1 つで足りる）。 -/
theorem Z1_of_line (r : Residual) (hr : r.Nonneg) {cR p pb : ℝ} (hh : 0 < r.h) (h1 : r.h ≤ 1)
    (hc : 0 ≤ cR) (hp : p - 1 / 2 ≤ pb) (line : r.R ≤ cR * r.h ^ pb) :
    ∑ n ∈ range r.N, r.s n ≤ cR * r.h ^ (p - 1 / 2)
    ∧ ∑ n ∈ range r.N, r.t n ≤ cR * r.h ^ (p - 1 / 2)
    ∧ ∑ n ∈ range r.N, r.s n + ∑ n ∈ range r.N, r.t n ≤ cR * r.h ^ (p - 1 / 2) := by
  have pw := line_power hh h1 hc hp
  exact ⟨(sum_s_le_R r hr).trans (line.trans pw), (sum_t_le_R r hr).trans (line.trans pw),
    (sum_s_add_sum_t_le_R r hr).trans (line.trans pw)⟩

/-- 192 の 9 節の (Z1) の行の字「`R ≤ Ch^{3.5}` なら `p = 4` まで足りる」。 -/
theorem Z1_main (r : Residual) (hr : r.Nonneg) {cR : ℝ} (hh : 0 < r.h) (h1 : r.h ≤ 1)
    (hc : 0 ≤ cR) (line : r.R ≤ cR * r.h ^ (7 / 2 : ℝ)) :
    ∑ n ∈ range r.N, r.s n ≤ cR * r.h ^ ((4:ℝ) - 1 / 2)
    ∧ ∑ n ∈ range r.N, r.t n ≤ cR * r.h ^ ((4:ℝ) - 1 / 2) := by
  have k := Z1_of_line r hr (p := 4) hh h1 hc (by norm_num) line
  exact ⟨k.1, k.2.1⟩

/-- **段 1 の欄の形**：`BudgetChain` の (Z1) の欄 `Σ_n s_n ≤ K_s h^{p−1/2}`（`AllBoxes.Z1`・`Band.Z1`・`MaxBox.Z1`
の 3 つで同じ式）を、`K_s = c_R` と、収支の走り `Rb` の `s`・`h`・`N` が `r` と同じ事から出す（`s` を法線の残差だけと読む形。
192 の今の (R5) `C₅(s_n + t_n)` と一緒に使うのは、下の `Z1_field_sum`）。
`ConvergenceChain.crest_budget` の形（`p_b = p`）は `hp` が `p − 1/2 ≤ p` で成る。 -/
theorem Z1_field {ι : Type*} (cb : BudgetChain.Consts) (Rb : BudgetChain.Run ι) (r : Residual)
    (hr : r.Nonneg) {cR pb : ℝ} (hK : cb.Ks = cR) (eh : Rb.h = r.h) (eN : Rb.N = r.N)
    (es : ∀ n < r.N, Rb.s n = r.s n) (hh : 0 < r.h) (h1 : r.h ≤ 1) (hc : 0 ≤ cR)
    (hp : Rb.p - 1 / 2 ≤ pb) (line : r.R ≤ cR * r.h ^ pb) :
    ∑ n ∈ range Rb.N, Rb.s n ≤ cb.Ks * Rb.h ^ (Rb.p - 1 / 2) := by
  have k := (Z1_of_line r hr hh h1 hc hp line).1
  rw [hK, eh, eN]
  have e : ∑ n ∈ range r.N, Rb.s n = ∑ n ∈ range r.N, r.s n :=
    sum_congr rfl fun n hn => es n (by simpa using hn)
  rw [e]; exact k

/-- **段 1 の欄の形（192 の今の字 `C₅(s_n + t_n)` で読む時）**：`BudgetChain` の (R5) の欄は `C₅s_n` の形で、
接線の残差 `t_n` の字が無い。欄の `s` を `s_n + t_n` と読めば 192 の (R5) の行と合い、その時の (Z1) の欄も、
和の形から `K_s = c_R` で出る。 -/
theorem Z1_field_sum {ι : Type*} (cb : BudgetChain.Consts) (Rb : BudgetChain.Run ι) (r : Residual)
    (hr : r.Nonneg) {cR pb : ℝ} (hK : cb.Ks = cR) (eh : Rb.h = r.h) (eN : Rb.N = r.N)
    (es : ∀ n < r.N, Rb.s n = r.s n + r.t n) (hh : 0 < r.h) (h1 : r.h ≤ 1) (hc : 0 ≤ cR)
    (hp : Rb.p - 1 / 2 ≤ pb) (line : r.R ≤ cR * r.h ^ pb) :
    ∑ n ∈ range Rb.N, Rb.s n ≤ cb.Ks * Rb.h ^ (Rb.p - 1 / 2) := by
  have k := (Z1_of_line r hr hh h1 hc hp line).2.2
  rw [hK, eh, eN]
  have e : ∑ n ∈ range r.N, Rb.s n = ∑ n ∈ range r.N, r.s n + ∑ n ∈ range r.N, r.t n := by
    rw [← sum_add_distrib]
    exact sum_congr rfl fun n hn => es n (by simpa using hn)
  rw [e]; exact k

/-- 例の量：1 歩、`s_0 = v`、ほかは 0。 -/
noncomputable def exResidual (h v : ℝ) : Residual where
  h := h
  τ := 1
  N := 1
  η := fun _ => 0
  m := fun _ => 0
  q := fun _ => 0
  κ := fun _ => 0
  s := fun _ => v
  t := fun _ => 0
  α := fun _ => 0
  ω := fun _ => 0
  ωΓ := fun _ => 0
  j := fun _ => 0

/-- **空でない事と、冪の照らし**：`s_0 = c_R h^{p_b}`、ほかが 0 の例は仮定を満たし、`R = Σs_n = c_R h^{p_b}`。
`p_b = p − 1/2` の時、(Z1) の右辺と等しい（この鎖では `K_s = c_R` を小さくできない）。 -/
theorem Z1_example {h cR pb : ℝ} (hh : 0 < h) (hc : 0 ≤ cR) :
    (exResidual h (cR * h ^ pb)).Nonneg
    ∧ (exResidual h (cR * h ^ pb)).R = cR * h ^ pb
    ∧ ∑ n ∈ range (exResidual h (cR * h ^ pb)).N, (exResidual h (cR * h ^ pb)).s n = cR * h ^ pb := by
  have v0 : 0 ≤ cR * h ^ pb := mul_nonneg hc (rpow_nonneg hh.le _)
  refine ⟨?_, ?_, ?_⟩
  · constructor <;> simp [exResidual, hh.le, v0]
  · simp [Residual.R, exResidual]
  · simp [exResidual]

/-! ## 2. 16 番：(R4) の部品 (a)〜(i) ⇒ `C₄τX_n` の 1 行 -/

/-- 192 の 2 節：`X_n = E_n + U_n + U_{n+1} + h^{−3}E_nU_{n+1} + h⁴`（`U'` ＝ `U_{n+1}`）。
`BudgetChain.Run.X` と同じ式。 -/
noncomputable def X (h E U U' : ℝ) : ℝ := E + U + U' + h ^ (-3:ℝ) * E * U' + h ^ (4:ℝ)

/-- 1 歩の設定：`0 < h ≤ 1`、(G1) `c₁h² ≤ τ ≤ c₂h²`、`E_n, U_n, U_{n+1} ≥ 0`。 -/
structure Step (h τ c1 c2 E U U' : ℝ) : Prop where
  h_pos : 0 < h
  h_le_one : h ≤ 1
  c1_pos : 0 < c1
  /-- (G1) の下の側（使うのは部品 (h) だけ） -/
  lo : c1 * h ^ 2 ≤ τ
  /-- (G1) の上の側（使うのは部品 (c)(d)） -/
  hi : τ ≤ c2 * h ^ 2
  E_nonneg : 0 ≤ E
  U_nonneg : 0 ≤ U
  U'_nonneg : 0 ≤ U'

namespace Step

variable {h τ c1 c2 E U U' : ℝ} (S : Step h τ c1 c2 E U U')
include S

theorem τ_pos : 0 < τ := lt_of_lt_of_le (mul_pos S.c1_pos (pow_pos S.h_pos 2)) S.lo

theorem pw_pos (a : ℝ) : 0 < h ^ a := rpow_pos_of_pos S.h_pos a

theorem pw_le {a b : ℝ} (hab : b ≤ a) : h ^ a ≤ h ^ b :=
  rpow_le_rpow_of_exponent_ge S.h_pos S.h_le_one hab

theorem pw_le_one {a : ℝ} (ha : 0 ≤ a) : h ^ a ≤ 1 := rpow_le_one S.h_pos.le S.h_le_one ha

theorem pw_mul (a b : ℝ) : h ^ a * h ^ b = h ^ (a + b) := (rpow_add S.h_pos a b).symm

theorem sq_eq : h ^ 2 = h ^ (2:ℝ) := by
  have _h0 := S.h_pos
  exact (rpow_two h).symm

theorem EU_nonneg : 0 ≤ h ^ (-3:ℝ) * E * U' :=
  mul_nonneg (mul_nonneg (S.pw_pos _).le S.E_nonneg) S.U'_nonneg

theorem X_nonneg : 0 ≤ X h E U U' := by
  have := S.EU_nonneg
  have := (S.pw_pos 4).le
  have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
  unfold X; linarith

/-- `τ² ≤ c₂²h⁴`。 -/
theorem τ_sq_le : τ ^ 2 ≤ c2 ^ 2 * h ^ (4:ℝ) := by
  have e : c2 ^ 2 * h ^ (4:ℝ) = (c2 * h ^ 2) ^ 2 := by
    rw [mul_pow, S.sq_eq, ← rpow_natCast (h ^ (2:ℝ)) 2, ← rpow_mul S.h_pos.le]; norm_num
  rw [e]
  exact pow_le_pow_left₀ S.τ_pos.le S.hi 2

/-- `h² ≤ τ/c₁`。 -/
theorem h_sq_le : h ^ (2:ℝ) ≤ τ / c1 := by
  rw [le_div_iff₀ S.c1_pos, ← S.sq_eq, mul_comm]; exact S.lo

/-- 1 箱の上界の右辺 `K·τ·Y` を、`Y ≤ K′X_n` から `K·K′·τ·X_n` に替える共通の 1 歩。 -/
theorem close {x K K' Y : ℝ} (hK : 0 ≤ K) (hx : |x| ≤ K * τ * Y) (hY : Y ≤ K' * X h E U U') :
    |x| ≤ K * K' * τ * X h E U U' := by
  have := mul_le_mul_of_nonneg_left hY (mul_nonneg hK S.τ_pos.le)
  calc |x| ≤ K * τ * Y := hx
    _ ≤ K * τ * (K' * X h E U U') := this
    _ = K * K' * τ * X h E U U' := by ring

/-- (R4-a) の全部・帯の右辺：`h⁵ + hΞ + h^{1/2}(A + E) ≤ X_n + Ξ + h^{1/2}A`。 -/
theorem ya_all {A Ξ : ℝ} (hΞ : 0 ≤ Ξ) :
    h ^ (5:ℝ) + h * Ξ + h ^ (1 / 2 : ℝ) * (A + E) ≤ X h E U U' + Ξ + h ^ (1 / 2 : ℝ) * A := by
  have a1 := S.pw_le (a := 5) (b := 4) (by norm_num)
  have a2 := mul_le_mul_of_nonneg_right S.h_le_one hΞ
  have a3 := mul_le_mul_of_nonneg_right (S.pw_le_one (a := 1 / 2) (by norm_num)) S.E_nonneg
  have := S.EU_nonneg; have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
  unfold X; linarith

/-- (R4-a) の最大の右辺：`h⁵ + h^{1/2}Ξ + (A + E) ≤ X_n + h^{7/2} + h^{−1/2}Ξ + A`。 -/
theorem ya_max {A Ξ : ℝ} (hΞ : 0 ≤ Ξ) :
    h ^ (5:ℝ) + h ^ (1 / 2 : ℝ) * Ξ + (A + E)
      ≤ X h E U U' + h ^ (7 / 2 : ℝ) + h ^ (-(1 / 2) : ℝ) * Ξ + A := by
  have a1 := S.pw_le (a := 5) (b := 4) (by norm_num)
  have a2 := mul_le_mul_of_nonneg_right (S.pw_le (a := 1 / 2) (b := -(1 / 2)) (by norm_num)) hΞ
  have a3 := (S.pw_pos (7 / 2)).le
  have := S.EU_nonneg; have := S.U_nonneg; have := S.U'_nonneg
  unfold X; linarith

/-- **(R4-c) の、1 歩ごとに言える形** `Cτ³ ≤ Cτh⁴`（定数は `c₂²` 倍。表の `Ch²τ³ ≤ Cτh⁶` は、歩ごとには言えていない：192 の 7 節）。 -/
theorem part_c_mid {x Cc : ℝ} (hC : 0 ≤ Cc) (hx : |x| ≤ Cc * τ ^ 3) :
    |x| ≤ Cc * c2 ^ 2 * τ * h ^ (4:ℝ) := by
  calc |x| ≤ Cc * τ ^ 3 := hx
    _ = Cc * τ * τ ^ 2 := by ring
    _ ≤ Cc * τ * (c2 ^ 2 * h ^ (4:ℝ)) :=
        mul_le_mul_of_nonneg_left S.τ_sq_le (mul_nonneg hC S.τ_pos.le)
    _ = _ := by ring

/-- **(R4-c)** `Cτ³ ≤ Cc·c₂²·τX_n`。 -/
theorem part_c {x Cc : ℝ} (hC : 0 ≤ Cc) (hx : |x| ≤ Cc * τ ^ 3) :
    |x| ≤ Cc * c2 ^ 2 * τ * X h E U U' := by
  have k := S.close (mul_nonneg hC (sq_nonneg c2)) (S.part_c_mid hC hx) (K' := 1) (by
    have := S.EU_nonneg; have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
    unfold X; linarith)
  simpa using k

/-- `hE ≤ E` など：`h ≤ 1` と `y ≥ 0` から `h·y ≤ y`。 -/
theorem h_mul_le {y : ℝ} (hy : 0 ≤ y) : h * y ≤ y := by
  have := mul_le_mul_of_nonneg_right S.h_le_one hy
  linarith

/-- **(R4-d)** `Cτ(h^{1/2}E_n + hτ² + h‖ξ_θ‖_{H¹}) ≤ C(1 + c₂²)τ(X_n + Ξ_n)`（`hτ² ≤ c₂²h⁵`、`‖ξ_θ‖_{H¹} ≤ Ξ_n`）。 -/
theorem part_d {x Cd Ξ : ℝ} (hC : 0 ≤ Cd) (hΞ : 0 ≤ Ξ)
    (hx : |x| ≤ Cd * τ * (h ^ (1 / 2 : ℝ) * E + h * τ ^ 2 + h * Ξ)) :
    |x| ≤ Cd * (1 + c2 ^ 2) * τ * (X h E U U' + Ξ) := by
  have main : h ^ (1 / 2 : ℝ) * E + h * τ ^ 2 ≤ (1 + c2 ^ 2) * X h E U U' := ?_
  · have y : h ^ (1 / 2 : ℝ) * E + h * τ ^ 2 + h * Ξ ≤ (1 + c2 ^ 2) * (X h E U U' + Ξ) := by
      have a := S.h_mul_le hΞ
      have b := mul_nonneg (sq_nonneg c2) hΞ
      linarith
    calc |x| ≤ _ := hx
      _ ≤ Cd * τ * ((1 + c2 ^ 2) * (X h E U U' + Ξ)) :=
          mul_le_mul_of_nonneg_left y (mul_nonneg hC S.τ_pos.le)
      _ = _ := by ring
  have a1 : h ^ (1 / 2 : ℝ) * E ≤ E := by
    have := mul_le_mul_of_nonneg_right (S.pw_le_one (a := 1 / 2) (by norm_num)) S.E_nonneg
    linarith
  have a2 : h * τ ^ 2 ≤ c2 ^ 2 * h ^ (4:ℝ) := by
    have t := S.τ_sq_le
    have := mul_le_mul_of_nonneg_right S.h_le_one (sq_nonneg τ)
    linarith
  have c0 : 0 ≤ c2 ^ 2 := sq_nonneg c2
  have h4 := (S.pw_pos 4).le
  have eu := S.EU_nonneg
  have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
  have m1 : 0 ≤ c2 ^ 2 * (E + U + U' + h ^ (-3:ℝ) * E * U') := mul_nonneg c0 (by linarith)
  unfold X
  nlinarith

/-- **(R4-e)** `Cτ(hE_n + h⁶ + h^{3/2}‖ξ_θ‖_{H¹}) ≤ Cτ(X_n + Ξ_n)`。 -/
theorem part_e {x Ce Ξ : ℝ} (hC : 0 ≤ Ce) (hΞ : 0 ≤ Ξ)
    (hx : |x| ≤ Ce * τ * (h * E + h ^ (6:ℝ) + h ^ (3 / 2 : ℝ) * Ξ)) :
    |x| ≤ Ce * τ * (X h E U U' + Ξ) := by
  refine hx.trans (mul_le_mul_of_nonneg_left ?_ (mul_nonneg hC S.τ_pos.le))
  have := S.h_mul_le S.E_nonneg
  have := S.pw_le (a := 6) (b := 4) (by norm_num)
  have := mul_le_mul_of_nonneg_right (S.pw_le_one (a := 3 / 2) (by norm_num)) hΞ
  have := S.EU_nonneg; have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
  unfold X; linarith

/-- **(R4-f)** `Cτ(h⁶ + h(U_{n+1} + E_n)) ≤ CτX_n`。 -/
theorem part_f {x Cf : ℝ} (hC : 0 ≤ Cf) (hx : |x| ≤ Cf * τ * (h ^ (6:ℝ) + h * (U' + E))) :
    |x| ≤ Cf * τ * X h E U U' := by
  have k := S.close hC hx (K' := 1) (by
    have := S.h_mul_le (add_nonneg S.U'_nonneg S.E_nonneg)
    have := S.pw_le (a := 6) (b := 4) (by norm_num)
    have := S.EU_nonneg; have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
    unfold X; linarith)
  simpa using k

/-- **(R4-g)**（補題 G の最大の形。1 歩ごとに言える冪 `h⁶`）`Cτ(h⁶ + hE_n) ≤ CτX_n`。 -/
theorem part_g {x Cg : ℝ} (hC : 0 ≤ Cg) (hx : |x| ≤ Cg * τ * (h ^ (6:ℝ) + h * E)) :
    |x| ≤ Cg * τ * X h E U U' := by
  have k := S.close hC hx (K' := 1) (by
    have := S.h_mul_le S.E_nonneg
    have := S.pw_le (a := 6) (b := 4) (by norm_num)
    have := S.EU_nonneg; have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
    unfold X; linarith)
  simpa using k

/-- **(R4-h) の表の中の不等式** `C(h^{5.5}ε_{n+1} + h^{11.5}) ≤ Cτ(h^{2.5}U_{n+1} + h^{9.5})`。
`ε_{n+1} ≤ C_εh^{−1}U_{n+1}` と **`τ ≥ c₁h²`** を使う（定数は `1/c₁` を持つ）。 -/
theorem part_h_mid {x Ch Cε ε' : ℝ} (hC : 0 ≤ Ch) (hCε : 0 ≤ Cε)
    (hε : ε' ≤ Cε * h ^ (-1:ℝ) * U')
    (hx : |x| ≤ Ch * (h ^ (11 / 2 : ℝ) * ε' + h ^ (23 / 2 : ℝ))) :
    |x| ≤ Ch / c1 * τ * (Cε * h ^ (5 / 2 : ℝ) * U' + h ^ (19 / 2 : ℝ)) := by
  have e1 : h ^ (11 / 2 : ℝ) * h ^ (-1:ℝ) = h ^ (2:ℝ) * h ^ (5 / 2 : ℝ) := by
    rw [S.pw_mul, S.pw_mul]; norm_num
  have e2 : h ^ (23 / 2 : ℝ) = h ^ (2:ℝ) * h ^ (19 / 2 : ℝ) := by
    rw [S.pw_mul]; norm_num
  have s1 : h ^ (11 / 2 : ℝ) * ε' ≤ h ^ (2:ℝ) * (Cε * h ^ (5 / 2 : ℝ) * U') := by
    calc h ^ (11 / 2 : ℝ) * ε' ≤ h ^ (11 / 2 : ℝ) * (Cε * h ^ (-1:ℝ) * U') :=
          mul_le_mul_of_nonneg_left hε (S.pw_pos _).le
      _ = (h ^ (11 / 2 : ℝ) * h ^ (-1:ℝ)) * (Cε * U') := by ring
      _ = _ := by rw [e1]; ring
  have inner : h ^ (11 / 2 : ℝ) * ε' + h ^ (23 / 2 : ℝ)
      ≤ h ^ (2:ℝ) * (Cε * h ^ (5 / 2 : ℝ) * U' + h ^ (19 / 2 : ℝ)) := by
    rw [e2]; linarith
  have Y0 : 0 ≤ Cε * h ^ (5 / 2 : ℝ) * U' + h ^ (19 / 2 : ℝ) :=
    add_nonneg (mul_nonneg (mul_nonneg hCε (S.pw_pos _).le) S.U'_nonneg) (S.pw_pos _).le
  calc |x| ≤ Ch * (h ^ (11 / 2 : ℝ) * ε' + h ^ (23 / 2 : ℝ)) := hx
    _ ≤ Ch * (h ^ (2:ℝ) * (Cε * h ^ (5 / 2 : ℝ) * U' + h ^ (19 / 2 : ℝ))) :=
        mul_le_mul_of_nonneg_left inner hC
    _ ≤ Ch * (τ / c1 * (Cε * h ^ (5 / 2 : ℝ) * U' + h ^ (19 / 2 : ℝ))) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right S.h_sq_le Y0) hC
    _ = _ := by ring

/-- **(R4-h)** `C(h^{5.5}ε_{n+1} + h^{11.5}) ≤ (C_h(1 + C_ε)/c₁)·τX_n`。 -/
theorem part_h {x Ch Cε ε' : ℝ} (hC : 0 ≤ Ch) (hCε : 0 ≤ Cε)
    (hε : ε' ≤ Cε * h ^ (-1:ℝ) * U')
    (hx : |x| ≤ Ch * (h ^ (11 / 2 : ℝ) * ε' + h ^ (23 / 2 : ℝ))) :
    |x| ≤ Ch / c1 * (1 + Cε) * τ * X h E U U' := by
  refine S.close (div_nonneg hC S.c1_pos.le) (S.part_h_mid hC hCε hε hx) ?_
  have a1 : Cε * h ^ (5 / 2 : ℝ) * U' ≤ Cε * U' := by
    have := mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_right (S.pw_le_one (a := 5 / 2) (by norm_num)) S.U'_nonneg) hCε
    linarith
  have a2 := S.pw_le (a := 19 / 2) (b := 4) (by norm_num)
  have h4 := (S.pw_pos 4).le
  have eu := S.EU_nonneg
  have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
  have m1 : 0 ≤ Cε * (E + U + h ^ (-3:ℝ) * E * U' + h ^ (4:ℝ)) := mul_nonneg hCε (by linarith)
  unfold X
  nlinarith

/-- **(R4-i) の表の中の不等式**
`Cτ(h²ε + h^{−1}ε_mε_{n+1} + h⁸) ≤ Cτ(h(E_n + U_{n+1}) + h^{−3}E_nU_{n+1} + h⁸)`（`ε = ε_m + ε_{n+1}`、
`ε_m ≤ C_εh^{−1}E_n`、`ε_{n+1} ≤ C_εh^{−1}U_{n+1}`）。 -/
theorem part_i_mid {x Ci Cε εm ε' : ℝ} (hC : 0 ≤ Ci) (hCε : 0 ≤ Cε) (hεm0 : 0 ≤ εm)
    (hεm : εm ≤ Cε * h ^ (-1:ℝ) * E) (hε : ε' ≤ Cε * h ^ (-1:ℝ) * U')
    (hx : |x| ≤ Ci * τ * (h ^ (2:ℝ) * (εm + ε') + h ^ (-1:ℝ) * εm * ε' + h ^ (8:ℝ))) :
    |x| ≤ Ci * τ * (Cε * h * (E + U') + Cε ^ 2 * h ^ (-3:ℝ) * E * U' + h ^ (8:ℝ)) := by
  have e1 : h ^ (2:ℝ) * h ^ (-1:ℝ) = h := by
    rw [S.pw_mul]; norm_num
  have e3 : h ^ (-1:ℝ) * h ^ (-1:ℝ) * h ^ (-1:ℝ) = h ^ (-3:ℝ) := by
    rw [S.pw_mul, S.pw_mul]; norm_num
  have hm := (S.pw_pos (-1)).le
  have h2 := (S.pw_pos 2).le
  have b1 : h ^ (2:ℝ) * (εm + ε') ≤ Cε * h * (E + U') := by
    calc h ^ (2:ℝ) * (εm + ε') ≤ h ^ (2:ℝ) * (Cε * h ^ (-1:ℝ) * E + Cε * h ^ (-1:ℝ) * U') :=
          mul_le_mul_of_nonneg_left (add_le_add hεm hε) h2
      _ = Cε * (h ^ (2:ℝ) * h ^ (-1:ℝ)) * (E + U') := by ring
      _ = _ := by rw [e1]
  have rm0 : 0 ≤ Cε * h ^ (-1:ℝ) * E := mul_nonneg (mul_nonneg hCε hm) S.E_nonneg
  have b2 : h ^ (-1:ℝ) * εm * ε' ≤ Cε ^ 2 * h ^ (-3:ℝ) * E * U' := by
    calc h ^ (-1:ℝ) * εm * ε' ≤ h ^ (-1:ℝ) * εm * (Cε * h ^ (-1:ℝ) * U') :=
          mul_le_mul_of_nonneg_left hε (mul_nonneg hm hεm0)
      _ = h ^ (-1:ℝ) * (Cε * h ^ (-1:ℝ) * U') * εm := by ring
      _ ≤ h ^ (-1:ℝ) * (Cε * h ^ (-1:ℝ) * U') * (Cε * h ^ (-1:ℝ) * E) :=
          mul_le_mul_of_nonneg_left hεm
            (mul_nonneg hm (mul_nonneg (mul_nonneg hCε hm) S.U'_nonneg))
      _ = Cε ^ 2 * (h ^ (-1:ℝ) * h ^ (-1:ℝ) * h ^ (-1:ℝ)) * E * U' := by ring
      _ = _ := by rw [e3]
  have := mul_le_mul_of_nonneg_left (add_le_add (add_le_add b1 b2) (le_refl (h ^ (8:ℝ))))
    (mul_nonneg hC S.τ_pos.le)
  exact hx.trans this

/-- **(R4-i)** `≤ C_i(1 + C_ε)²·τX_n`。 -/
theorem part_i {x Ci Cε εm ε' : ℝ} (hC : 0 ≤ Ci) (hCε : 0 ≤ Cε) (hεm0 : 0 ≤ εm)
    (hεm : εm ≤ Cε * h ^ (-1:ℝ) * E) (hε : ε' ≤ Cε * h ^ (-1:ℝ) * U')
    (hx : |x| ≤ Ci * τ * (h ^ (2:ℝ) * (εm + ε') + h ^ (-1:ℝ) * εm * ε' + h ^ (8:ℝ))) :
    |x| ≤ Ci * (1 + Cε) ^ 2 * τ * X h E U U' := by
  refine S.close hC (S.part_i_mid hC hCε hεm0 hεm hε hx) ?_
  have a1 : Cε * h * (E + U') ≤ Cε * (E + U') := by
    have := mul_le_mul_of_nonneg_left (S.h_mul_le (add_nonneg S.E_nonneg S.U'_nonneg)) hCε
    linarith
  have a2 := S.pw_le (a := 8) (b := 4) (by norm_num)
  have h4 := (S.pw_pos 4).le
  have eu := S.EU_nonneg
  have := S.E_nonneg; have := S.U_nonneg; have := S.U'_nonneg
  have m1 : 0 ≤ Cε * (E + U') := mul_nonneg hCε (by linarith)
  have m2 : 0 ≤ Cε * (h ^ (-3:ℝ) * E * U') := mul_nonneg hCε eu
  have m3 : 0 ≤ Cε * h ^ (4:ℝ) := mul_nonneg hCε h4
  have m4 : 0 ≤ Cε ^ 2 * (E + U + U' + h ^ (4:ℝ)) := mul_nonneg (sq_nonneg _) (by linarith)
  have m5 : 0 ≤ Cε * U := mul_nonneg hCε S.U_nonneg
  unfold X
  nlinarith

end Step

/-! ### 最大 → 全部（(G2)）、最大 → 帯 -/

/-- **最大 → 全部**：`|v_e| ≤ B`（全部の箱）と (G2) `N_全 ≤ c_𝓔h^{−2}` から `‖v‖_全 ≤ c_𝓔^{1/2}B`。 -/
theorem nrmAll_le_of_max {ι : Type*} [Fintype ι] {h cE B : ℝ} (hh : 0 < h) (hcE : 0 ≤ cE)
    (hB : 0 ≤ B) (G2 : (Fintype.card ι : ℝ) ≤ cE * h ^ (-2:ℝ)) (v : ι → ℝ)
    (hv : ∀ e, |v e| ≤ B) : BudgetChain.nrmAll h v ≤ √cE * B := by
  have e2 : h ^ (-2:ℝ) = (h⁻¹) ^ 2 := by
    rw [rpow_neg hh.le, rpow_two, inv_pow]
  have sum_le : ∑ e, v e ^ 2 ≤ (√cE * h⁻¹ * B) ^ 2 := by
    calc ∑ e, v e ^ 2 ≤ ∑ _e : ι, B ^ 2 :=
          sum_le_sum fun e _ => by
            have := hv e
            rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) this 2
      _ = (Fintype.card ι : ℝ) * B ^ 2 := by rw [sum_const, card_univ, nsmul_eq_mul]
      _ ≤ cE * h ^ (-2:ℝ) * B ^ 2 := mul_le_mul_of_nonneg_right G2 (sq_nonneg B)
      _ = _ := by rw [e2, mul_pow, mul_pow, Real.sq_sqrt hcE]
  have r0 : 0 ≤ √cE * h⁻¹ * B :=
    mul_nonneg (mul_nonneg (Real.sqrt_nonneg _) (inv_nonneg.mpr hh.le)) hB
  have s := Real.sqrt_le_iff.mpr ⟨r0, sum_le⟩
  unfold BudgetChain.nrmAll
  calc h * √(∑ e, v e ^ 2) ≤ h * (√cE * h⁻¹ * B) := mul_le_mul_of_nonneg_left s hh.le
    _ = √cE * B := by field_simp

/-- **最大 → 帯**：`|v_e| ≤ B`（帯の箱）なら `‖v‖_帯 ≤ B`。 -/
theorem nrmBand_le_of_max {ι : Type*} (band : Finset ι) {B : ℝ} (hB : 0 ≤ B) (v : ι → ℝ)
    (hv : ∀ e ∈ band, |v e| ≤ B) : BudgetChain.nrmBand band v ≤ B := by
  unfold BudgetChain.nrmBand
  refine Real.sqrt_le_iff.mpr ⟨hB, ?_⟩
  have sum_le : ∑ e ∈ band, v e ^ 2 ≤ (band.card : ℝ) * B ^ 2 := by
    calc ∑ e ∈ band, v e ^ 2 ≤ ∑ _e ∈ band, B ^ 2 :=
          sum_le_sum fun e he => by
            have := hv e he
            rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) this 2
      _ = _ := by rw [sum_const, nsmul_eq_mul]
  rcases Nat.eq_zero_or_pos band.card with h0 | hpos
  · rw [h0]; simp; positivity
  · have cp : (0:ℝ) < band.card := by exact_mod_cast hpos
    rw [div_le_iff₀ cp]; linarith

/-! ### 部品をまとめる -/

/-- 部品の定数（192 の 7 節の表の行ごとの `C`、`ε ≤ C_εh^{−1}‖·‖` の `C_ε`、(G1) の `c₁`・`c₂`、(G2) の `c_𝓔`）。 -/
structure PartConsts where
  c1 : ℝ
  c2 : ℝ
  cE : ℝ
  Ca : ℝ
  Cb : ℝ
  Cc : ℝ
  Cd : ℝ
  Ce : ℝ
  Cf : ℝ
  Cg : ℝ
  Ch : ℝ
  Ci : ℝ
  Cε : ℝ

/-- 定数の符号。 -/
structure PartConsts.Valid (k : PartConsts) : Prop where
  c1 : 0 < k.c1
  cE : 0 ≤ k.cE
  Ca : 0 ≤ k.Ca
  Cb : 0 ≤ k.Cb
  Cc : 0 ≤ k.Cc
  Cd : 0 ≤ k.Cd
  Ce : 0 ≤ k.Ce
  Cf : 0 ≤ k.Cf
  Cg : 0 ≤ k.Cg
  Ch : 0 ≤ k.Ch
  Ci : 0 ≤ k.Ci
  Cε : 0 ≤ k.Cε

/-- (a)(b) のほかの 7 つの部品の、1 箱の最大の定数：
`C_大 = C_c c₂² + C_d(1 + c₂²) + C_e + C_f + C_g + (C_h/c₁)(1 + C_ε) + C_i(1 + C_ε)²`。 -/
noncomputable def PartConsts.Cmax (k : PartConsts) : ℝ :=
  k.Cc * k.c2 ^ 2 + k.Cd * (1 + k.c2 ^ 2) + k.Ce + k.Cf + k.Cg
    + k.Ch / k.c1 * (1 + k.Cε) + k.Ci * (1 + k.Cε) ^ 2

/-- **`C₄ = (1 + c_𝓔^{1/2})·C_大 + C_a + C_b`**（3 つの読みで同じ定数。`1/c₁` は `C_大` の (h) の項に在る）。 -/
noncomputable def PartConsts.C4 (k : PartConsts) : ℝ := (1 + √k.cE) * k.Cmax + k.Ca + k.Cb

theorem PartConsts.Cmax_nonneg (k : PartConsts) (hk : k.Valid) : 0 ≤ k.Cmax := by
  have := hk.Ce; have := hk.Cf; have := hk.Cg
  have := mul_nonneg hk.Cc (sq_nonneg k.c2)
  have := mul_nonneg hk.Cd (by positivity : (0:ℝ) ≤ 1 + k.c2 ^ 2)
  have := mul_nonneg (div_nonneg hk.Ch hk.c1.le) (by linarith [hk.Cε] : (0:ℝ) ≤ 1 + k.Cε)
  have := mul_nonneg hk.Ci (sq_nonneg (1 + k.Cε))
  unfold PartConsts.Cmax; linarith

/-- 1 歩の (R4) の分の 9 つの部品（箱ごとの値）。 -/
structure Pieces (ι : Type*) where
  /-- (R4-a) `e⁰` の一定の分と 2 次の残り -/
  va : ι → ℝ
  /-- (R4-b) `e⁰` の、曲線に沿った変わり -/
  vb : ι → ℝ
  /-- (R4-c) 隙間の滑らかな分 -/
  vc : ι → ℝ
  /-- (R4-d) 帯の端、接線のずれの 2 階の跳び -/
  vd : ι → ℝ
  /-- (R4-e) 帯の端、法線のずれの 3 階の跳び -/
  ve : ι → ℝ
  /-- (R4-f) 中点の写しの合成（切れていないセル） -/
  vf : ι → ℝ
  /-- (R4-g) 中点が隣のセルに落ちる分 -/
  vg : ι → ℝ
  /-- (R4-h) 切れたセルの則そのもの -/
  vh : ι → ℝ
  /-- (R4-i) 切れたセルで中点の写しを合成した分 -/
  vi : ι → ℝ

/-- (a)(b) のほかの 7 つの和。 -/
def Pieces.rest {ι : Type*} (P : Pieces ι) (e : ι) : ℝ :=
  P.vc e + P.vd e + P.ve e + P.vf e + P.vg e + P.vh e + P.vi e

/-- (R4) の分 `δ^{n,4}` ＝ 9 つの部品の和（「ほか」の行は 0）。 -/
def Pieces.total {ι : Type*} (P : Pieces ι) (e : ι) : ℝ := P.rest e + (P.va e + P.vb e)

/-- **192 の 7 節の表の、部品ごとの 1 歩・1 箱の上界（名前つきの仮定）**。
`E` ＝ `E_n`、`U'` ＝ `U_{n+1}`、`A` ＝ `A_n`、`Ξ` ＝曲線の誤差と `G_n` の和 `Ξ_n`（表の `‖ξ_θ‖_{H¹}` も `Ξ_n` 以下なので、この字で受ける）、
`εm`・`ε'` ＝切れたセルの上の誤差の多項式の最大（段・歩の終わり）。
(R4-a)(R4-b) だけは 1 箱の最大でなく、3 つの測り方で別々。(R4-d) は表の右の形、(R4-h)(R4-i) は表の左の形。
**(R4-c)(R4-g) は、表の字（`Ch²τ³`・`h⁷`）でなく、1 歩ごとに言える弱い冪**（192 の 7 節「1 歩ごとに読めない分」：(R4-c) は 1 階で読んで `Cτ³`、
(R4-g) は歩ごとには `τh^{6+δ}`）。(R4-f)(R4-h)(R4-i) の冪は表の字のまま（紙が歩ごとに見たのは「余りが 2 以上在る事だけ」）。
**(R4-b) の 3 欄 `rb_*`**：前の字（`Ξ_n` の項なし）は、数値の曲線の誤差の分を数えておらず、**紙の支えが無かった（Issue #892）**。
今の字の支えは 192 の補題 ν1（曲線の誤差の分）と、相手の分 `h⁴`・`h^{7/2}` の導きと、「ほかの分」（`U` ＝ `U_n`。
像の曲線と予測の曲線の差・相手の局所の直し q の分で、1 歩 `Cτ(E_n + U_n)`、最大はその `h^{−1/2}` 倍）。 -/
structure Bounds {ι : Type*} [Fintype ι] (k : PartConsts) (h τ E U U' A Ξ εm ε' : ℝ)
    (band : Finset ι) (P : Pieces ι) : Prop where
  /-- (R4-a) 全部 `Cτ(h⁵ + h‖ξ_θ‖ + h^{1/2}(A_n + E_n))` -/
  ra_all : BudgetChain.nrmAll h P.va
    ≤ k.Ca * τ * (h ^ (5:ℝ) + h * Ξ + h ^ (1 / 2 : ℝ) * (A + E))
  /-- (R4-a) 帯、同じ右辺 -/
  ra_band : BudgetChain.nrmBand band P.va
    ≤ k.Ca * τ * (h ^ (5:ℝ) + h * Ξ + h ^ (1 / 2 : ℝ) * (A + E))
  /-- (R4-a) 最大 `Cτ(h⁵ + h^{1/2}‖ξ_θ‖ + (A_n + E_n))` -/
  ra_max : ∀ e, |P.va e| ≤ k.Ca * τ * (h ^ (5:ℝ) + h ^ (1 / 2 : ℝ) * Ξ + (A + E))
  /-- (R4-b) 全部 `Cτ(h⁴ + Ξ_n + E_n + U_n)`（`Ξ_n` の項の無い前の字は紙の支えが無い：Issue #892） -/
  rb_all : BudgetChain.nrmAll h P.vb ≤ k.Cb * τ * (h ^ (4:ℝ) + Ξ + (E + U))
  /-- (R4-b) 帯 `Cτ(h⁴ + Ξ_n + E_n + U_n)`（同） -/
  rb_band : BudgetChain.nrmBand band P.vb ≤ k.Cb * τ * (h ^ (4:ℝ) + Ξ + (E + U))
  /-- (R4-b) 最大 `Cτ(h^{7/2} + h^{−1/2}(Ξ_n + E_n + U_n))`（同） -/
  rb_max : ∀ e, |P.vb e|
    ≤ k.Cb * τ * (h ^ (7 / 2 : ℝ) + h ^ (-(1 / 2) : ℝ) * (Ξ + (E + U)))
  /-- (R4-c) `Cτ³`（表の `Ch²τ³` は、歩ごとには言えていない） -/
  rc : ∀ e, |P.vc e| ≤ k.Cc * τ ^ 3
  /-- (R4-d) `Cτ(h^{1/2}E_n + hτ² + h‖ξ_θ‖_{H¹})` -/
  rd : ∀ e, |P.vd e| ≤ k.Cd * τ * (h ^ (1 / 2 : ℝ) * E + h * τ ^ 2 + h * Ξ)
  /-- (R4-e) `Cτ(hE_n + h⁶ + h^{3/2}‖ξ_θ‖_{H¹})` -/
  re : ∀ e, |P.ve e| ≤ k.Ce * τ * (h * E + h ^ (6:ℝ) + h ^ (3 / 2 : ℝ) * Ξ)
  /-- (R4-f) `Cτ(h⁶ + h(U_{n+1} + E_n))` -/
  rf : ∀ e, |P.vf e| ≤ k.Cf * τ * (h ^ (6:ℝ) + h * (U' + E))
  /-- (R4-g) 補題 G の最大の形 `Cτ(h⁶ + hE_n)`（表の `h⁷` は、歩ごとには `h^{6+δ}`） -/
  rg : ∀ e, |P.vg e| ≤ k.Cg * τ * (h ^ (6:ℝ) + h * E)
  /-- (R4-h) `C(h^{5.5}ε_{n+1} + h^{11.5})` -/
  rh : ∀ e, |P.vh e| ≤ k.Ch * (h ^ (11 / 2 : ℝ) * ε' + h ^ (23 / 2 : ℝ))
  /-- (R4-i) `Cτ(h²ε + h^{−1}ε_mε_{n+1} + h⁸)`、`ε = ε_m + ε_{n+1}` -/
  ri : ∀ e, |P.vi e| ≤ k.Ci * τ * (h ^ (2:ℝ) * (εm + ε') + h ^ (-1:ℝ) * εm * ε' + h ^ (8:ℝ))
  /-- 記号の定め：`A_n ≥ 0`・`Ξ_n ≥ 0`（ノルム） -/
  A_nonneg : 0 ≤ A
  Ξ_nonneg : 0 ≤ Ξ
  /-- 記号の定め：`ε_m ≥ 0`（最大の絶対値） -/
  εm_nonneg : 0 ≤ εm
  /-- 7 節の表の下の 1 行めの、段の側：`ε_m ≤ C_εh^{−1}E_n` -/
  εm_le : εm ≤ k.Cε * h ^ (-1:ℝ) * E
  /-- 7 節の表の下の 1 行め：`ε_{n+1} ≤ C_εh^{−1}U_{n+1}` -/
  ε'_le : ε' ≤ k.Cε * h ^ (-1:ℝ) * U'

section Assemble

variable {ι : Type*} [Fintype ι] {k : PartConsts} {h τ E U U' A Ξ εm ε' : ℝ} {band : Finset ι}
  {P : Pieces ι}

/-- **192 の 7 節の頭の 1 句「(R4-a)(R4-b) のほかは、1 箱の最大が `Cτ(X_n + Ξ_n)` 以下」**：7 つの和の 1 箱の値
`≤ C_大τ(X_n + Ξ_n)`。 -/
theorem rest_max (hk : k.Valid) (S : Step h τ k.c1 k.c2 E U U')
    (H : Bounds k h τ E U U' A Ξ εm ε' band P) (e : ι) :
    |P.rest e| ≤ k.Cmax * τ * (X h E U U' + Ξ) := by
  have up : ∀ {K : ℝ}, 0 ≤ K → K * τ * X h E U U' ≤ K * τ * (X h E U U' + Ξ) := fun hK =>
    mul_le_mul_of_nonneg_left (by linarith [H.Ξ_nonneg]) (mul_nonneg hK S.τ_pos.le)
  have hc := abs_le.mp ((S.part_c hk.Cc (H.rc e)).trans (up (mul_nonneg hk.Cc (sq_nonneg _))))
  have hd := abs_le.mp (S.part_d (U := U) (U' := U') hk.Cd H.Ξ_nonneg (H.rd e))
  have he := abs_le.mp (S.part_e (U := U) (U' := U') hk.Ce H.Ξ_nonneg (H.re e))
  have hf := abs_le.mp ((S.part_f hk.Cf (H.rf e)).trans (up hk.Cf))
  have hg := abs_le.mp ((S.part_g hk.Cg (H.rg e)).trans (up hk.Cg))
  have hh := abs_le.mp ((S.part_h hk.Ch hk.Cε H.ε'_le (H.rh e)).trans
    (up (mul_nonneg (div_nonneg hk.Ch hk.c1.le) (by linarith [hk.Cε]))))
  have hi := abs_le.mp ((S.part_i hk.Ci hk.Cε H.εm_nonneg H.εm_le H.ε'_le (H.ri e)).trans
    (up (mul_nonneg hk.Ci (sq_nonneg _))))
  obtain ⟨Y, hY⟩ : ∃ Y, Y = X h E U U' + Ξ := ⟨_, rfl⟩
  rw [← hY] at hc hd he hf hg hh hi ⊢
  have ex : k.Cmax * τ * Y
      = k.Cc * k.c2 ^ 2 * τ * Y
        + k.Cd * (1 + k.c2 ^ 2) * τ * Y + k.Ce * τ * Y
        + k.Cf * τ * Y + k.Cg * τ * Y
        + k.Ch / k.c1 * (1 + k.Cε) * τ * Y + k.Ci * (1 + k.Cε) ^ 2 * τ * Y := by
    unfold PartConsts.Cmax; ring
  rw [ex]
  unfold Pieces.rest
  exact abs_le.mpr ⟨by linarith [hc.1, hd.1, he.1, hf.1, hg.1, hh.1, hi.1],
    by linarith [hc.2, hd.2, he.2, hf.2, hg.2, hh.2, hi.2]⟩

/-- **16 番：(R4) の 1 行**（192 の 2 節の (R) の表の (R4) の行の 3 列）。
全部は (G2) `N_全 ≤ c_𝓔h^{−2}`、帯は最大以下、(R4-a)(R4-b) は別に足す。 -/
theorem R4_of_parts (hk : k.Valid) (S : Step h τ k.c1 k.c2 E U U')
    (G2 : (Fintype.card ι : ℝ) ≤ k.cE * h ^ (-2:ℝ)) (H : Bounds k h τ E U U' A Ξ εm ε' band P) :
    BudgetChain.nrmAll h P.total ≤ k.C4 * τ * (X h E U U' + Ξ + h ^ (1 / 2 : ℝ) * A)
    ∧ BudgetChain.nrmBand band P.total ≤ k.C4 * τ * (X h E U U' + Ξ + h ^ (1 / 2 : ℝ) * A)
    ∧ ∀ e, |P.total e|
        ≤ k.C4 * τ
          * (X h E U U' + h ^ (7 / 2 : ℝ) + h ^ (-(1 / 2) : ℝ) * (Ξ + (E + U)) + A) := by
  have Cm := k.Cmax_nonneg hk
  have τ0 := S.τ_pos.le
  have X0 := S.X_nonneg
  have A0 := H.A_nonneg
  have Ξ0 := H.Ξ_nonneg
  have hA : 0 ≤ h ^ (1 / 2 : ℝ) * A := mul_nonneg (S.pw_pos _).le A0
  have sq0 := Real.sqrt_nonneg k.cE
  have W0 : 0 ≤ Ξ + (E + U) := by linarith [S.E_nonneg, S.U_nonneg]
  have pW : 0 ≤ h ^ (-(1 / 2) : ℝ) * (Ξ + (E + U)) := mul_nonneg (S.pw_pos _).le W0
  have h4X : h ^ (4:ℝ) + (E + U) ≤ X h E U U' := by
    have := S.EU_nonneg; have := S.U'_nonneg
    unfold X; linarith
  have ka := mul_nonneg hk.Ca τ0
  have kb := mul_nonneg hk.Cb τ0
  have km := mul_nonneg Cm τ0
  have tot : P.total = fun e => P.rest e + (P.va e + P.vb e) := rfl
  obtain ⟨Y, hY⟩ : ∃ Y, Y = X h E U U' + Ξ + h ^ (1 / 2 : ℝ) * A := ⟨_, rfl⟩
  obtain ⟨Z, hZ⟩ : ∃ Z, Z = X h E U U' + h ^ (7 / 2 : ℝ)
      + h ^ (-(1 / 2) : ℝ) * (Ξ + (E + U)) + A := ⟨_, rfl⟩
  have Y0 : 0 ≤ Y := by rw [hY]; linarith
  have Z0 : 0 ≤ Z := by
    have := (S.pw_pos (7 / 2)).le
    rw [hZ]; linarith
  have restY : ∀ e, |P.rest e| ≤ k.Cmax * τ * Y := fun e =>
    (rest_max hk S H e).trans (mul_le_mul_of_nonneg_left (by rw [hY]; linarith) km)
  have ya : k.Ca * τ * (h ^ (5:ℝ) + h * Ξ + h ^ (1 / 2 : ℝ) * (A + E)) ≤ k.Ca * τ * Y :=
    mul_le_mul_of_nonneg_left (by rw [hY]; exact S.ya_all Ξ0) ka
  have yb : k.Cb * τ * (h ^ (4:ℝ) + Ξ + (E + U)) ≤ k.Cb * τ * Y :=
    mul_le_mul_of_nonneg_left (by rw [hY]; linarith) kb
  have B0 : 0 ≤ k.Cmax * τ * Y := mul_nonneg km Y0
  have exY : k.C4 * τ * Y
      = √k.cE * (k.Cmax * τ * Y) + k.Cmax * τ * Y + k.Ca * τ * Y + k.Cb * τ * Y := by
    unfold PartConsts.C4; ring
  have sB := mul_nonneg sq0 B0
  rw [← hY, ← hZ]
  refine ⟨?_, ?_, ?_⟩
  · have r := nrmAll_le_of_max S.h_pos hk.cE B0 G2 P.rest restY
    have a := BudgetChain.nrmAll_add S.h_pos.le P.rest (fun e => P.va e + P.vb e)
    have b := BudgetChain.nrmAll_add S.h_pos.le P.va P.vb
    rw [tot, exY]
    linarith [H.ra_all, H.rb_all]
  · have r := nrmBand_le_of_max band B0 P.rest (fun e _ => restY e)
    have a := BudgetChain.nrmBand_add band P.rest (fun e => P.va e + P.vb e)
    have b := BudgetChain.nrmBand_add band P.va P.vb
    rw [tot, exY]
    linarith [H.ra_band, H.rb_band]
  · intro e
    have m1 : Ξ + (E + U) ≤ h ^ (-(1 / 2) : ℝ) * (Ξ + (E + U)) := by
      have := mul_le_mul_of_nonneg_right (S.pw_le (a := 0) (b := -(1 / 2)) (by norm_num)) W0
      rwa [rpow_zero, one_mul] at this
    have E0 := S.E_nonneg
    have U0 := S.U_nonneg
    have m2 : h ^ (-(1 / 2) : ℝ) * Ξ ≤ h ^ (-(1 / 2) : ℝ) * (Ξ + (E + U)) :=
      mul_le_mul_of_nonneg_left (by linarith) (S.pw_pos _).le
    have p72 := (S.pw_pos (7 / 2)).le
    have r : |P.rest e| ≤ k.Cmax * τ * Z :=
      (rest_max hk S H e).trans (mul_le_mul_of_nonneg_left (by rw [hZ]; linarith) km)
    have a : |P.va e| ≤ k.Ca * τ * Z :=
      (H.ra_max e).trans (mul_le_mul_of_nonneg_left (by
        rw [hZ]
        exact (S.ya_max (A := A) Ξ0).trans (by linarith)) ka)
    have b : |P.vb e| ≤ k.Cb * τ * Z :=
      (H.rb_max e).trans (mul_le_mul_of_nonneg_left (by rw [hZ]; linarith) kb)
    have t1 := abs_add_le (P.rest e) (P.va e + P.vb e)
    have t2 := abs_add_le (P.va e) (P.vb e)
    have ex : k.C4 * τ * Z
        = √k.cE * (k.Cmax * τ * Z) + k.Cmax * τ * Z + k.Ca * τ * Z + k.Cb * τ * Z := by
      unfold PartConsts.C4; ring
    rw [ex]
    have n1 := mul_nonneg sq0 (mul_nonneg km Z0)
    show |P.rest e + (P.va e + P.vb e)| ≤ _
    linarith

end Assemble

/-- **段 1 の欄の形**：`BudgetChain` の (R4) の 3 つの欄（`AllBoxes.R4`・`Band.R4`、最大は `BudgetNow` の `MaxRowsEU.R4`・
`L_max_direct_EU` の仮定）を、歩ごとの部品の上界と `C₄ = k.C4`、(G1)、(G2) から出す。最大の列は `h^{−1/2}(E_n + U_n)` を持つので、
それの無い前の字 `MaxBox.R4` は出ない。 -/
theorem R4_fields {ι : Type*} [Fintype ι] (k : PartConsts) (hk : k.Valid) (cb : BudgetChain.Consts)
    (Rb : BudgetChain.Run ι) (hC : cb.C4 = k.C4) (h_pos : 0 < Rb.h) (h_le_one : Rb.h ≤ 1)
    (G1 : k.c1 * Rb.h ^ 2 ≤ Rb.τ ∧ Rb.τ ≤ k.c2 * Rb.h ^ 2)
    (G2 : (Fintype.card ι : ℝ) ≤ k.cE * Rb.h ^ (-2:ℝ))
    (E_nonneg : ∀ n, 0 ≤ Rb.E n) (U_nonneg : ∀ n, 0 ≤ Rb.U n)
    (P : ℕ → Pieces ι) (εm ε' : ℕ → ℝ)
    (split : ∀ n < Rb.N, ∀ e, Rb.d4 e n = (P n).total e)
    (H : ∀ n < Rb.N, Bounds k Rb.h Rb.τ (Rb.E n) (Rb.U n) (Rb.U (n + 1)) (Rb.A n) (Rb.Ξ n) (εm n) (ε' n)
      Rb.band (P n)) :
    (∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d4 e n)
      ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n))
    ∧ (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
      ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n))
    ∧ (∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
      + Rb.h ^ (-(1 / 2) : ℝ) * (Rb.Ξ n + (Rb.E n + Rb.U n)) + Rb.A n)) := by
  have key : ∀ n < Rb.N, _ := fun n hn =>
    R4_of_parts hk
      (⟨h_pos, h_le_one, hk.c1, G1.1, G1.2, E_nonneg n, U_nonneg n, U_nonneg (n + 1)⟩ :
        Step Rb.h Rb.τ k.c1 k.c2 (Rb.E n) (Rb.U n) (Rb.U (n + 1))) G2 (H n hn)
  have fe : ∀ n < Rb.N, (fun e => Rb.d4 e n) = (P n).total := fun n hn =>
    funext fun e => split n hn e
  have xe : ∀ n, X Rb.h (Rb.E n) (Rb.U n) (Rb.U (n + 1)) = Rb.X n := fun n => rfl
  refine ⟨fun n hn => ?_, fun n hn => ?_, fun n hn e => ?_⟩
  · rw [fe n hn, hC, ← xe]; exact (key n hn).1
  · rw [fe n hn, hC, ← xe]; exact (key n hn).2.1
  · rw [split n hn e, hC, ← xe]; exact (key n hn).2.2 e

/-! ### 空でない事と、`τ ≥ c₁h²` が要る事 -/

/-- 例の定数：`c_𝓔 = 2`、ほかは 1。 -/
noncomputable def exConsts : PartConsts := ⟨1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1⟩

theorem exConsts_valid : exConsts.Valid := by
  constructor <;> norm_num [exConsts]

/-- 例の部品：箱 2 つ（`Bool`）、(R4-c) の値が 1、ほかは 0。 -/
def exPieces : Pieces Bool := ⟨fun _ => 0, fun _ => 0, fun _ => 1, fun _ => 0, fun _ => 0,
  fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0⟩

/-- **空でない事**：`h = τ = 1`、`E = U = U' = A = Ξ = 0`、箱 2 つ、(R4-c) が等号（値 1、0 でない）の例は、
`Step`・(G2)・`Bounds` を全部満たす。 -/
theorem example_holds :
    Step 1 1 exConsts.c1 exConsts.c2 0 0 0
    ∧ (Fintype.card Bool : ℝ) ≤ exConsts.cE * (1:ℝ) ^ (-2:ℝ)
    ∧ Bounds exConsts 1 1 0 0 0 0 0 0 0 (univ : Finset Bool) exPieces
    ∧ exPieces.total true = 1 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · constructor <;> norm_num [exConsts]
  · norm_num [exConsts]
  · constructor <;>
      simp [exConsts, exPieces, BudgetChain.nrmAll, BudgetChain.nrmBand]
  · simp [exPieces, Pieces.total, Pieces.rest]

/-- **(h) に `τ ≥ c₁h²` が要る事**（一番簡単な例）：`h = 1`、誤差 0 で、(R4-h) の左の形 `|x| ≤ h^{11.5}` を満たす
`x = 1` は、`τ` を小さく取れば、どの定数 `C` でも `C τ X_n` を超える（`τ` の下の限りが無ければ、この行は成らない）。 -/
theorem part_h_needs_lower (C : ℝ) :
    ∃ τ x : ℝ, 0 < τ ∧ |x| ≤ 1 * ((1:ℝ) ^ (11 / 2 : ℝ) * 0 + (1:ℝ) ^ (23 / 2 : ℝ))
      ∧ ¬ |x| ≤ C * τ * X 1 0 0 0 := by
  refine ⟨1 / (|C| + 1), 1, by positivity, by simp, ?_⟩
  have hX : X 1 0 0 0 = 1 := by simp [X]
  rw [hX, abs_one, not_le, mul_one]
  have p : 0 < |C| + 1 := by positivity
  have : C * (1 / (|C| + 1)) = C / (|C| + 1) := by ring
  rw [this, div_lt_one p]
  linarith [le_abs_self C]

end CrestFormal.ResidualLines

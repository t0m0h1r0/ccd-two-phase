import Mathlib
import CrestFormal.ConvergenceChain
import CrestFormal.L2.DnumSum

/-! 研究 #842（一覧 8088600351 の 33 番）：**命題 E の「推論の鎖」**（ノート 187 の 2.1 節の E の行・3.2 節の
「射影の散逸」の行、186 の 16.4 節の証明）。収束の鎖の結論（`ConvergenceChain.convergence`）から、
射影の数値の散逸の和 `ΣD_num ≤ C(h⁸ + τ³ + R²)`。

**Lean が確かめるのは鎖だけ**。紙（186 の 16.4 節の証明、今の相手の形）との対応：

| 紙の行 | ここ |
| --- | --- |
| `D_num = ½‖(1 − P₁)(2y_m − y₀)‖²` | 定義 `w`・`Dnum`（ノルムは `V` の内積。紙の `‖·‖_ρ` と読む） |
| `(1−P)(2y_m − y_n) = ζ′_n + 2G_{n+1} + (1−P)g_n` | `w_eq`（**Lean が導く**。`Run` の定義だけから。仮定ではない） |
| 「歩の 2 乗和は、ζ′ が `h⁸`（…無ければ `h⁷`）」 | 収束の結論 `¼Σ‖ζ′‖² ≤ K_D X²`（`convergence_run` の 2 つめ。`τΣa ≥ 0` を落とす） |
| 「G が `h⁷`」 | 仮定 `ERow.layer`（`‖G_{n+1}‖² ≤ K_G h⁹`：187 の 5.2 節の 2、補題 A）＋歩の数 `N ≤ T/(c₁h²)`（Lean） |
| 「g が `T/τ·4τ⁴‖ρ^{−1/2}∇π̂‖²` で `h⁶`」 | 仮定 `ERow.grad`（`‖g_n‖ ≤ C_g τ²`：187 の 3.1 節）＋ `‖(1−P)g‖ ≤ ‖g‖`・`Nτ ≤ T`（Lean） |
| 3 つを足す（紙に字は無い） | `three_sq`：`‖a + 2b + c‖² ≤ 3(‖a‖² + 4‖b‖² + ‖c‖²)` |
| 「滑りの `h⁷` は、`τ ≍ h²` で `τ³` の内」（187 の 5.1 節の末） | `h7_le`：`c₁³h⁷ ≤ τ³`（`h ≤ 1`・(S) の下の側） |
| `(h⁴ + τ² + R)² → h⁸ + τ³ + R²` | `count_form`（`τ⁴ ≤ c₂τ³`：(S) の上の側と `h ≤ 1`） |

窓（`ERow` の 2 行が成る条件）は、収束の結論 `𝓔_n ≤ K·X` と `h ≤ h₀` から Lean が出す（`window_of_bound`）。
**結論の字（`ΣD_num`・`Σ‖w‖²`・`Σ‖ζ′‖²` の上界）そのものは、どの仮定にも無い。ただし、引く `ConvergenceChain.Core.Rem` は、
収束の結論と同じ強さに当たる（台帳の頭の「lean の限り」）。**
`g` の中身（`−2τ²∇π̂/ρ`）・主の項の係数 `2τ³∫‖ρ^{−1/2}∇π̂‖²`・下界は含まない（上界だけ）。
今の CREST が仮定を満たす事は Lean の外。

- 1 節：定義と等式。 2 節：列の形の上界と、冪を照らす例。 3 節：仮定。 4 節：走り 1 本。
- 5 節：定理（定数が走りの全称の前）。 6 節：空でない事。 -/

namespace CrestFormal.EnergyChain

open Finset Real
open scoped InnerProductSpace
open Submodule
open CrestFormal.ConvergenceChain

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-! ## 1. 定義と等式（187 の 3.2 節の「射影の散逸」） -/

/-- 終わりの射影が捨てる分 `w_n = (1 − P_{n+1})(2y_m − y_n)`。 -/
noncomputable def w (R : Run V) (n : ℕ) : V :=
  ((2:ℝ) • R.ym n - R.y n) - (R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n)

/-- 射影の数値の散逸 `D_num,n = ½‖(1 − P_{n+1})(2y_m − y_n)‖²`（186 の 16.4 節）。 -/
noncomputable def Dnum (R : Run V) (n : ℕ) : ℝ := 1 / 2 * ‖w R n‖ ^ 2

/-- **`(1−P)(2y_m − y_n) = ζ′_n + 2G_{n+1} + (1−P)g_n`**（どの視野 `M` の相手でも。相手・`g` は任意）。
`L2.DnumSum.root_bounds` の仮定 `hw` の形。 -/
theorem w_eq (R : Run V) (M n : ℕ) :
    w R n = R.ζ M n + (2:ℝ) • R.G M n + (R.g M n - (R.Z1 n).starProjection (R.g M n)) := by
  have ys : (2:ℝ) • R.ym n - R.y n = (R.x M n + R.r' M n) + R.g M n + R.c1 M n := by
    simp only [Run.x, Run.r', Run.em, Run.u]; module
  unfold w Run.ζ Run.G
  rw [ys, map_add, map_add]
  module

/-- 直交射影の残りはノルムを増やさない：`‖(1−P)v‖ ≤ ‖v‖`。 -/
theorem norm_sub_proj_le (Z : Submodule ℝ V) [Z.HasOrthogonalProjection] (v : V) :
    ‖v - Z.starProjection v‖ ≤ ‖v‖ := by
  have o : ⟪Z.starProjection v, v - Z.starProjection v⟫_ℝ = 0 :=
    inner_right_of_mem_orthogonal (Z.starProjection_apply_mem v) (sub_starProjection_mem_orthogonal v)
  have e : ‖Z.starProjection v + (v - Z.starProjection v)‖ ^ 2
      = ‖Z.starProjection v‖ ^ 2 + ‖v - Z.starProjection v‖ ^ 2 := by
    rw [norm_add_sq_real, o]; ring
  rw [add_sub_cancel] at e
  have p0 := sq_nonneg ‖Z.starProjection v‖
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).mp (by linarith)

/-- `‖a + 2b + c‖² ≤ 3(‖a‖² + 4‖b‖² + ‖c‖²)`。 -/
theorem three_sq (a b c : V) :
    ‖a + (2:ℝ) • b + c‖ ^ 2 ≤ 3 * (‖a‖ ^ 2 + 4 * ‖b‖ ^ 2 + ‖c‖ ^ 2) := by
  have t : ‖a + (2:ℝ) • b + c‖ ≤ ‖a‖ + 2 * ‖b‖ + ‖c‖ := by
    refine (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add le_rfl ?_)) le_rfl)
    rw [norm_smul]; simp
  have := pow_le_pow_left₀ (norm_nonneg _) t 2
  nlinarith [sq_nonneg (‖a‖ - 2 * ‖b‖), sq_nonneg (‖a‖ - ‖c‖), sq_nonneg (2 * ‖b‖ - ‖c‖)]

/-- `L2.DnumSum.root_bounds` は、走りの量にそのまま当たる（`hw` は `w_eq`）：
`|(Σ‖w‖²)^{1/2} − (Σ‖g‖²)^{1/2}| ≤ (Σ‖ζ′ + 2G‖²)^{1/2} + (Σ‖Pg‖²)^{1/2}`。 -/
theorem root_bounds_run (R : Run V) (M N : ℕ) :
    |L2.DnumSum.l2 N (w R) - L2.DnumSum.l2 N (R.g M)|
      ≤ L2.DnumSum.l2 N (fun n => R.ζ M n + (2:ℝ) • R.G M n)
        + L2.DnumSum.l2 N (fun n => (R.Z1 n).starProjection (R.g M n)) :=
  L2.DnumSum.root_bounds N (w R) (R.ζ M) (R.G M) (R.g M) _ (w_eq R M)

/-! ## 2. 列の形の上界 -/

/-- **列の形**：`Σ‖ζ_n‖² ≤ Z`、`‖G_n‖² ≤ K_G h⁹`、`‖γ_n‖ ≤ C_g τ²`、`c₁h² ≤ τ`、`Nτ ≤ T` なら
`Σ½‖ζ_n + 2G_n + γ_n‖² ≤ (3/2)Z + 6(K_G T/c₁)h⁷ + (3/2)C_g²Tτ³`。 -/
theorem seq_bound {N : ℕ} {h τ T c1 KG Cg Z : ℝ} (hh : 0 ≤ h) (hc1 : 0 < c1)
    (S_lo : c1 * h ^ 2 ≤ τ) (NT : (N:ℝ) * τ ≤ T) (hKG : 0 ≤ KG) (ζ G γ : ℕ → V)
    (hζ : ∑ n ∈ range N, ‖ζ n‖ ^ 2 ≤ Z) (hG : ∀ n < N, ‖G n‖ ^ 2 ≤ KG * h ^ 9)
    (hg : ∀ n < N, ‖γ n‖ ≤ Cg * τ ^ 2) :
    ∑ n ∈ range N, 1 / 2 * ‖ζ n + (2:ℝ) • G n + γ n‖ ^ 2
      ≤ 3 / 2 * Z + 6 * (KG * T / c1) * h ^ 7 + 3 / 2 * Cg ^ 2 * T * τ ^ 3 := by
  have τ0 : 0 ≤ τ := (mul_nonneg hc1.le (sq_nonneg h)).trans S_lo
  have r1 : ∀ n ∈ range N, 1 / 2 * ‖ζ n + (2:ℝ) • G n + γ n‖ ^ 2
      ≤ 3 / 2 * ‖ζ n‖ ^ 2 + (6 * (KG * h ^ 9) + 3 / 2 * (Cg ^ 2 * τ ^ 4)) := by
    intro n hn
    have hn' := mem_range.mp hn
    have t := three_sq (ζ n) (G n) (γ n)
    have gG := hG n hn'
    have gg2 : ‖γ n‖ ^ 2 ≤ Cg ^ 2 * τ ^ 4 := by
      have := pow_le_pow_left₀ (norm_nonneg _) (hg n hn') 2
      calc ‖γ n‖ ^ 2 ≤ (Cg * τ ^ 2) ^ 2 := this
        _ = _ := by ring
    linarith
  have s1 := sum_le_sum r1
  rw [sum_add_distrib, sum_const, card_range, nsmul_eq_mul] at s1
  have m1 : ∑ n ∈ range N, 3 / 2 * ‖ζ n‖ ^ 2 = 3 / 2 * ∑ n ∈ range N, ‖ζ n‖ ^ 2 := by
    rw [mul_sum]
  have Nh : (N:ℝ) * h ^ 9 ≤ T / c1 * h ^ 7 := by
    have k : (N:ℝ) * (c1 * h ^ 2) ≤ T :=
      (mul_le_mul_of_nonneg_left S_lo (Nat.cast_nonneg _)).trans NT
    have e : (N:ℝ) * h ^ 9 = ((N:ℝ) * (c1 * h ^ 2)) * h ^ 7 / c1 := by
      rw [eq_div_iff hc1.ne']; ring
    rw [e, div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right k (pow_nonneg hh 7)) hc1.le
  have Nτ : (N:ℝ) * τ ^ 4 ≤ T * τ ^ 3 := by
    have e : (N:ℝ) * τ ^ 4 = ((N:ℝ) * τ) * τ ^ 3 := by ring
    rw [e]; exact mul_le_mul_of_nonneg_right NT (pow_nonneg τ0 3)
  have g1 : 6 * KG * ((N:ℝ) * h ^ 9) ≤ 6 * KG * (T / c1 * h ^ 7) :=
    mul_le_mul_of_nonneg_left Nh (by positivity)
  have g2 : 3 / 2 * Cg ^ 2 * ((N:ℝ) * τ ^ 4) ≤ 3 / 2 * Cg ^ 2 * (T * τ ^ 3) :=
    mul_le_mul_of_nonneg_left Nτ (by positivity)
  have e1 : 6 * KG * (T / c1 * h ^ 7) = 6 * (KG * T / c1) * h ^ 7 := by ring
  have e2 : (N:ℝ) * (6 * (KG * h ^ 9) + 3 / 2 * (Cg ^ 2 * τ ^ 4))
      = 6 * KG * ((N:ℝ) * h ^ 9) + 3 / 2 * Cg ^ 2 * ((N:ℝ) * τ ^ 4) := by ring
  rw [e2] at s1
  linarith

/-- **冪を照らす例（主の項が 0 でない）**：`V = ℝ`、`ζ = G = 0`、`γ_n = τ²`、`h = 1/(k+1)`、`τ = h²`、
`N = (k+1)²`（`Nτ = 1 = T`、`c₁ = C_g = 1`）。`seq_bound` の仮定は成り、和はちょうど `½τ³`
（上界の `τ³` の項は `(3/2)τ³`。冪 3 は下げられない）。 -/
theorem ex_seq (k : ℕ) :
    (((k + 1) ^ 2 : ℕ) : ℝ) * (1 / ((k:ℝ) + 1)) ^ 2 ≤ 1
    ∧ 1 * (1 / ((k:ℝ) + 1)) ^ 2 ≤ (1 / ((k:ℝ) + 1)) ^ 2
    ∧ (∀ n < (k + 1) ^ 2, ‖((1 / ((k:ℝ) + 1)) ^ 2) ^ 2‖ ≤ 1 * ((1 / ((k:ℝ) + 1)) ^ 2) ^ 2)
    ∧ ∑ _n ∈ range ((k + 1) ^ 2),
        1 / 2 * ‖(0:ℝ) + (2:ℝ) • (0:ℝ) + ((1 / ((k:ℝ) + 1)) ^ 2) ^ 2‖ ^ 2
      = 1 / 2 * ((1 / ((k:ℝ) + 1)) ^ 2) ^ 3 := by
  have a0 : ((k:ℝ) + 1) ≠ 0 := by positivity
  refine ⟨?_, by simp, fun n _ => ?_, ?_⟩
  · push_cast; apply le_of_eq; field_simp
  · rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]; simp
  · rw [sum_const, card_range, nsmul_eq_mul]
    simp only [smul_zero, zero_add, Real.norm_eq_abs, sq_abs]
    push_cast; field_simp

/-! ## 3. 仮定（解析の部分。紙の札のまま） -/

/-- 命題 E の鎖の定数。 -/
structure EConsts where
  /-- 補題 A：`‖G_{n+1}‖² ≤ K_G h⁹`（187 の 5.2 節の 2。密度も粘性も同じなら 0） -/
  KG : ℝ
  /-- 勾配の分：`‖g_n‖ ≤ C_g τ²`（187 の 3.1 節：`g = −2τ²∇π̂/ρ`。`C_g = 2 sup‖ρ^{−1/2}∇π̂‖`） -/
  Cg : ℝ

/-- 定数の符号。 -/
structure EConsts.Valid (e : EConsts) : Prop where
  KG : 0 ≤ e.KG
  Cg : 0 ≤ e.Cg

/-- **命題 E の鎖の仮定**（収束の鎖の仮定のほかに要る 2 行。どちらも窓の下）。 -/
structure ERow (c : Consts) (e : EConsts) (R : Run V) : Prop where
  /-- **層の大きさ**（186 の 16.4 節の証明の「G が `h⁷`」の元）：`‖G_{n+1}‖² ≤ K_G h⁹`。
  `ConvergenceChain.GRow` と同じ行（187 の 5.2 節の 2：補題 A、`‖G_n‖ ≤ Ch^{4.5}`）。 -/
  layer : GRow c e.KG R
  /-- **勾配の分の大きさ**（16.4 節の証明の「g が `T/τ·4τ⁴‖ρ^{−1/2}∇π̂‖²`」の元）：`‖g_n‖ ≤ C_g τ²`。 -/
  grad : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, ‖R.g M n‖ ≤ e.Cg * R.τ ^ 2

/-! ## 4. 走り 1 本 -/

/-- `c₁³h⁷ ≤ τ³`（`h ≤ 1`、(S) の下の側）：滑りの `h⁷` は `τ³` の内。 -/
theorem h7_le {h τ c1 : ℝ} (hh : 0 ≤ h) (h1 : h ≤ 1) (hc1 : 0 ≤ c1) (S_lo : c1 * h ^ 2 ≤ τ) :
    c1 ^ 3 * h ^ 7 ≤ τ ^ 3 := by
  have c6 : (c1 * h ^ 2) ^ 3 ≤ τ ^ 3 := pow_le_pow_left₀ (by positivity) S_lo 3
  have h6 : 0 ≤ c1 ^ 3 * h ^ 6 := by positivity
  have : c1 ^ 3 * h ^ 7 ≤ c1 ^ 3 * h ^ 6 := by nlinarith [mul_nonneg h6 (sub_nonneg.mpr h1)]
  calc c1 ^ 3 * h ^ 7 ≤ c1 ^ 3 * h ^ 6 := this
    _ = (c1 * h ^ 2) ^ 3 := by ring
    _ ≤ τ ^ 3 := c6

/-- **収束の結論から**（走り 1 本。結論は名前つきの仮定 `bound`・`dis`）：
`ΣD_num ≤ 6K_D X² + 6(K_G T/c₁)h⁷ + (3/2)C_g²Tτ³`。
`bound` は窓を出す所でだけ、`dis` は `Σ‖ζ′‖² ≤ 4K_D X²` でだけ使う。 -/
theorem dnum_of_conclusion (c : Consts) (hc : c.Valid) (e : EConsts) (he : e.Valid) (R : Run V)
    (H : Core c R) (E : ERow c e R) (hh0 : R.h ≤ c.h0)
    (bound : ∀ n ≤ R.N, R.Ed n ≤ c.K * R.X c.p) (dis : R.Dis R.N ≤ c.KD * R.X c.p ^ 2) :
    ∑ n ∈ range R.N, Dnum R n
      ≤ 6 * c.KD * R.X c.p ^ 2 + 6 * (e.KG * c.T / c.c1) * R.h ^ 7
        + 3 / 2 * e.Cg ^ 2 * c.T * R.τ ^ 3 := by
  have τ0 := τ_nonneg hc H
  have win : R.Win c.ε c.q R.N := fun k hk => (bound k hk.le).trans (window_of_bound hc H hh0)
  have a0 : 0 ≤ ∑ n ∈ range R.N, R.Ar R.N n := sum_nonneg fun n _ => H.a_nonneg n _
  have ζs : ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2 ≤ 4 * (c.KD * R.X c.p ^ 2) := by
    have d : R.Dis R.N = R.τ * ∑ n ∈ range R.N, R.Ar R.N n
        + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2 := rfl
    have := mul_nonneg τ0 a0
    linarith
  have key := seq_bound H.h_pos.le hc.c1 H.S_lo H.horizon he.KG (R.ζ R.N) (R.G R.N)
    (fun n => R.g R.N n - (R.Z1 n).starProjection (R.g R.N n)) ζs
    (E.layer R.N le_rfl win)
    (fun n hn => (norm_sub_proj_le (R.Z1 n) (R.g R.N n)).trans (E.grad R.N le_rfl win n hn))
  have e1 : ∀ n, Dnum R n = 1 / 2 * ‖R.ζ R.N n + (2:ℝ) • R.G R.N n
      + (R.g R.N n - (R.Z1 n).starProjection (R.g R.N n))‖ ^ 2 := fun n => by
    unfold Dnum; rw [w_eq R R.N n]
  simp only [e1]
  linarith

/-- **命題 E の鎖（走り 1 本）**：`Core`・`JRow`・`ERow`・`h ≤ h₀` ⇒
`ΣD_num ≤ 6K_D X² + (6K_G T/c₁⁴ + (3/2)C_g²T)τ³`、`X = h^p + τ² + R + N_替^{1/2}h⁵`。 -/
theorem dnum_run (c : Consts) (hc : c.Valid) (e : EConsts) (he : e.Valid) (R : Run V)
    (H : Core c R) (J : JRow c R) (E : ERow c e R) (hh0 : R.h ≤ c.h0) :
    ∑ n ∈ range R.N, Dnum R n
      ≤ 6 * c.KD * R.X c.p ^ 2 + (6 * e.KG * c.T / c.c1 ^ 4 + 3 / 2 * e.Cg ^ 2 * c.T) * R.τ ^ 3 := by
  obtain ⟨bound, dis⟩ := convergence_run c hc R H J hh0
  have key := dnum_of_conclusion c hc e he R H E hh0 bound dis
  have h1 : R.h ≤ 1 := hh0.trans Consts.h0_le_one
  have h7 := h7_le H.h_pos.le h1 hc.c1.le H.S_lo
  have c0 : 0 ≤ 6 * e.KG * c.T / c.c1 ^ 4 := by
    have := he.KG; have := hc.T; have := hc.c1; positivity
  have t := mul_le_mul_of_nonneg_left h7 c0
  have e2 : 6 * e.KG * c.T / c.c1 ^ 4 * (c.c1 ^ 3 * R.h ^ 7) = 6 * (e.KG * c.T / c.c1) * R.h ^ 7 := by
    have := hc.c1.ne'
    field_simp
  rw [e2] at t
  linarith

/-- `X ≤ a(A + τ² + r)`・`τ ≤ c₂h²`・`h ≤ 1` なら `X² ≤ 3a²(1 + c₂)(A² + τ³ + r²)`。 -/
theorem count_form {X a A τ r h c2 : ℝ} (X0 : 0 ≤ X) (hX : X ≤ a * (A + τ ^ 2 + r)) (τ0 : 0 ≤ τ)
    (hh : 0 ≤ h) (h1 : h ≤ 1) (hc2 : 0 ≤ c2) (S_hi : τ ≤ c2 * h ^ 2) :
    X ^ 2 ≤ 3 * a ^ 2 * (1 + c2) * (A ^ 2 + τ ^ 3 + r ^ 2) := by
  have Xsq : X ^ 2 ≤ (a * (A + τ ^ 2 + r)) ^ 2 := pow_le_pow_left₀ X0 hX 2
  have q3 : (A + τ ^ 2 + r) ^ 2 ≤ 3 * (A ^ 2 + τ ^ 4 + r ^ 2) := by
    nlinarith [sq_nonneg (A - τ ^ 2), sq_nonneg (A - r), sq_nonneg (τ ^ 2 - r)]
  have τc : τ ≤ c2 := S_hi.trans (by nlinarith [pow_le_one₀ hh h1 (n := 2)])
  have τ3 : 0 ≤ τ ^ 3 := pow_nonneg τ0 3
  have τ4 : τ ^ 4 ≤ c2 * τ ^ 3 := by
    have := mul_le_mul_of_nonneg_right τc τ3
    calc τ ^ 4 = τ * τ ^ 3 := by ring
      _ ≤ _ := this
  have inner : A ^ 2 + τ ^ 4 + r ^ 2 ≤ (1 + c2) * (A ^ 2 + τ ^ 3 + r ^ 2) := by
    nlinarith [mul_nonneg hc2 (sq_nonneg A), mul_nonneg hc2 (sq_nonneg r)]
  calc X ^ 2 ≤ (a * (A + τ ^ 2 + r)) ^ 2 := Xsq
    _ = a ^ 2 * (A + τ ^ 2 + r) ^ 2 := by ring
    _ ≤ a ^ 2 * (3 * ((1 + c2) * (A ^ 2 + τ ^ 3 + r ^ 2))) :=
        mul_le_mul_of_nonneg_left (q3.trans (mul_le_mul_of_nonneg_left inner (by norm_num)))
          (sq_nonneg a)
    _ = _ := by ring

/-- 命題 E の定数（定数だけの式）。 -/
noncomputable def CE (c : Consts) (e : EConsts) (Cc : ℝ) : ℝ :=
  18 * c.KD * (1 + √Cc) ^ 2 * (1 + c.c2) + (6 * e.KG * c.T / c.c1 ^ 4 + 3 / 2 * e.Cg ^ 2 * c.T)

theorem CE_nonneg {c : Consts} (hc : c.Valid) {e : EConsts} (he : e.Valid) (Cc : ℝ) :
    0 ≤ CE c e Cc := by
  have := Consts.KD_nonneg hc; have := hc.c2; have := he.KG; have := hc.T; have := hc.c1
  unfold CE; positivity

/-! ## 5. 定理（定数は、空間・走り・歩の数の全称の前） -/

/-- **収束の鎖の結論 → `ΣD_num`**（`ConvergenceChain.convergence` と同じ仮定に `ERow` を足す）：
`∃ C₁ C₂ h₀`、`ΣD_num ≤ C₁X² + C₂τ³`、`X = h^p + τ² + R + N_替^{1/2}h⁵`（`p` は変数）。 -/
theorem energy_chain (c : Consts) (hc : c.Valid) (e : EConsts) (he : e.Valid) :
    ∃ C1 C2 h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → JRow c R → ERow c e R → R.h ≤ h0 →
        ∑ n ∈ range R.N, Dnum R n ≤ C1 * R.X c.p ^ 2 + C2 * R.τ ^ 3 :=
  ⟨6 * c.KD, 6 * e.KG * c.T / c.c1 ^ 4 + 3 / 2 * e.Cg ^ 2 * c.T, c.h0, Consts.h0_pos hc,
    fun _ _ _ R H J E hh => dnum_run c hc e he R H J E hh⟩

/-- **1 本の定理（`N_替` の形）**：`Core`・`SwRow`・`ERow`・数え `N_替 ≤ C_c h^{−κ}`（κ ≥ 2）・`h ≤ h₀` ⇒
`ΣD_num ≤ C((h^{p_b})² + τ³ + R²)`、`p_b = 5 − κ/2`。仮定は `convergence_count` のそれに `ERow` を足した物。 -/
theorem prop_E_count (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (e : EConsts) (he : e.Valid)
    (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ) (hpb : pb = 5 - κ / 2) :
    ∃ C h0 : ℝ, 0 ≤ C ∧ 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → SwRow c s R → ERow c e R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.h ≤ h0 →
        ∑ n ∈ range R.N, Dnum R n ≤ C * ((R.h ^ pb) ^ 2 + R.τ ^ 3 + R.R ^ 2) := by
  refine ⟨CE c e Cc, c.h0, CE_nonneg hc he Cc, Consts.h0_pos hc, fun V _ _ R H S E hN hh => ?_⟩
  have h1 : R.h ≤ 1 := hh.trans Consts.h0_le_one
  have key := dnum_run c hc e he R H (JRow_of_SwRow hc hp hs hJF hJM H h1 S) E hh
  have τ0 := τ_nonneg hc H
  have form := count_form (X_nonneg H) (X_le_count hp H h1 hCc hκ hpb hN) τ0 H.h_pos.le h1 hc.c2
    H.S_hi
  have KD0 := Consts.KD_nonneg hc
  have t1 := mul_le_mul_of_nonneg_left form (by positivity : (0:ℝ) ≤ 6 * c.KD)
  have c0 : 0 ≤ 6 * e.KG * c.T / c.c1 ^ 4 + 3 / 2 * e.Cg ^ 2 * c.T := by
    have := he.KG; have := hc.T; have := hc.c1; positivity
  have t2 : (6 * e.KG * c.T / c.c1 ^ 4 + 3 / 2 * e.Cg ^ 2 * c.T) * R.τ ^ 3
      ≤ (6 * e.KG * c.T / c.c1 ^ 4 + 3 / 2 * e.Cg ^ 2 * c.T)
        * ((R.h ^ pb) ^ 2 + R.τ ^ 3 + R.R ^ 2) :=
    mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg (R.h ^ pb), sq_nonneg R.R]) c0
  have e1 : CE c e Cc * ((R.h ^ pb) ^ 2 + R.τ ^ 3 + R.R ^ 2)
      = 6 * c.KD * (3 * (1 + √Cc) ^ 2 * (1 + c.c2) * ((R.h ^ pb) ^ 2 + R.τ ^ 3 + R.R ^ 2))
        + (6 * e.KG * c.T / c.c1 ^ 4 + 3 / 2 * e.Cg ^ 2 * c.T)
          * ((R.h ^ pb) ^ 2 + R.τ ^ 3 + R.R ^ 2) := by
    unfold CE; ring
  rw [e1]
  linarith

theorem rpow4_sq {h : ℝ} (hh : 0 < h) : (h ^ (4:ℝ)) ^ 2 = h ^ 8 := by
  rw [← rpow_natCast (h ^ (4:ℝ)) 2, ← rpow_mul hh.le, ← rpow_natCast h 8]; norm_num

theorem rpow72_sq {h : ℝ} (hh : 0 < h) : (h ^ (7 / 2 : ℝ)) ^ 2 = h ^ 7 := by
  rw [← rpow_natCast (h ^ (7 / 2 : ℝ)) 2, ← rpow_mul hh.le, ← rpow_natCast h 7]; norm_num

/-- **命題 E（187 の 2.1 節の E の行の 2 つめ。(E2) の帰結 `N_替 ≤ C_c h^{−2}` の下）**：
`ΣD_num ≤ C(h⁸ + τ³ + R²)`。`C`・`h₀` は定数だけの式で、空間・走り・歩の数の全称の前。
(E2) の帰結と言えるのは、`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る。 -/
theorem prop_E (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (e : EConsts) (he : e.Valid)
    (Cc : ℝ) (hCc : 0 ≤ Cc) :
    ∃ C h0 : ℝ, 0 ≤ C ∧ 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → SwRow c s R → ERow c e R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.h ≤ h0 →
        ∑ n ∈ range R.N, Dnum R n ≤ C * (R.h ^ 8 + R.τ ^ 3 + R.R ^ 2) := by
  obtain ⟨C, h0, C0, h0p, key⟩ :=
    prop_E_count c hc hp s hs hJF hJM e he Cc hCc 2 4 (le_refl _) (by norm_num)
  refine ⟨C, h0, C0, h0p, fun V _ _ R H S E hN hh => ?_⟩
  have := key V R H S E hN hh
  rwa [rpow4_sq H.h_pos] at this

/-- **命題 E の、限りを窓の中だけで仮定する形**：`ConvergenceChain.core_of_win_E2` が出す走りの全部での仮定に、`prop_E` を当てた物。
`C`・`C_w` は、窓の線 `h₁`・`h₀`・走りに依らない。 -/
theorem prop_E_win (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (e : EConsts) (he : e.Valid)
    (Cs : ℝ) (hCs : 0 ≤ Cs) (cR : ℝ) :
    ∃ C Cw : ℝ, 0 ≤ C ∧ ∀ h₁ : ℝ → ℝ, (∀ w, 0 < h₁ w) → ∃ h0 : ℝ, 0 < h0 ∧ h0 ≤ h₁ Cw ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (cnt : ℕ → ℝ),
        (∀ M ≤ R.N, CoreRows c (R.upto M (cnt M)) ∧ SwRow c s (R.upto M (cnt M))) →
        InWin 4 h₁ R (fun M => cnt M ≤ Cs * R.h ^ (-(2:ℝ))) →
        InWin 4 h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ c.B) →
        ERow c e R → R.R ≤ cR * R.h ^ 4 → R.h ≤ h0 →
          ∑ n ∈ range R.N, Dnum R n ≤ C * (R.h ^ 8 + R.τ ^ 3 + R.R ^ 2) := by
  have hc' : Consts.Valid { c with cN := √Cs } := { hc with cN := Real.sqrt_nonneg Cs }
  obtain ⟨C, h0, C0, h0p, key⟩ := prop_E { c with cN := √Cs } hc' hp s hs hJF hJM e he Cs hCs
  refine ⟨C, c.Cwin Cs cR, C0, fun h₁ h₁p => ⟨min (min h0 (Consts.h0 { c with cN := √Cs })) (h₁ _),
    lt_min (lt_min h0p (Consts.h0_pos hc')) (h₁p _), min_le_right _ _,
    fun V _ _ R cnt rows hcnt hb E hR hh => ?_⟩⟩
  obtain ⟨H, S, hN, _⟩ := core_of_win_E2 c hc hp s hs hJF hJM Cs hCs cR h₁ R cnt rows hcnt hb hR
    (hh.trans ((min_le_left _ _).trans (min_le_right _ _))) (hh.trans (min_le_right _ _))
  exact key V (R.upto R.N (cnt R.N)) H S ⟨E.layer, E.grad⟩ hN (hh.trans ((min_le_left _ _).trans (min_le_left _ _)))

/-- **(E2) なし（数え `N_替 ≤ C_c h^{−3}`。窓の下の文で、橋 `ConvergenceChain.core_of_win_noE2` を通して実の総数で当てる）でも同じ形**：`ΣD_num ≤ C(τ³ + R²)`
（`(h^{3.5})² = h⁷ ≤ τ³/c₁³`。187 の「`ΣD_num` は、どの場合も `τ³`」の上界の側）。 -/
theorem prop_E_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (e : EConsts) (he : e.Valid)
    (Cc : ℝ) (hCc : 0 ≤ Cc) :
    ∃ C h0 : ℝ, 0 ≤ C ∧ 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c R → SwRow c s R → ERow c e R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.h ≤ h0 →
        ∑ n ∈ range R.N, Dnum R n ≤ C * (R.τ ^ 3 + R.R ^ 2) := by
  obtain ⟨C, h0, C0, h0p, key⟩ :=
    prop_E_count c hc hp s hs hJF hJM e he Cc hCc 3 (7 / 2) (by norm_num) (by norm_num)
  refine ⟨C * (1 + 1 / c.c1 ^ 3), min h0 1, by have := hc.c1; positivity, lt_min h0p one_pos,
    fun V _ _ R H S E hN hh => ?_⟩
  have := key V R H S E hN (hh.trans (min_le_left _ _))
  rw [rpow72_sq H.h_pos] at this
  have h7 := h7_le H.h_pos.le (hh.trans (min_le_right _ _)) hc.c1.le H.S_lo
  have c3 : 0 < c.c1 ^ 3 := pow_pos hc.c1 3
  have h7' : R.h ^ 7 ≤ 1 / c.c1 ^ 3 * R.τ ^ 3 := by
    rw [one_div, inv_mul_eq_div, le_div_iff₀ c3]; linarith
  have τ3 : 0 ≤ R.τ ^ 3 := pow_nonneg (τ_nonneg hc H) 3
  have r2 := sq_nonneg R.R
  have i3 : 0 ≤ 1 / c.c1 ^ 3 := by positivity
  have le : R.h ^ 7 + R.τ ^ 3 + R.R ^ 2 ≤ (1 + 1 / c.c1 ^ 3) * (R.τ ^ 3 + R.R ^ 2) := by
    nlinarith [mul_nonneg i3 r2]
  calc ∑ n ∈ range R.N, Dnum R n ≤ C * (R.h ^ 7 + R.τ ^ 3 + R.R ^ 2) := this
    _ ≤ C * ((1 + 1 / c.c1 ^ 3) * (R.τ ^ 3 + R.R ^ 2)) := mul_le_mul_of_nonneg_left le C0
    _ = _ := by ring

/-! ## 6. 空でない事 -/

/-- `ConvergenceChain` の例の走りは、`ERow` を定数 0 で満たす（`G = 0`・`g = 0`）。 -/
theorem ex_ERow {h p : ℝ} {N : ℕ} : ERow (exConsts p) ⟨0, 0⟩ (exRun h p N) := by
  refine ⟨ex_GRow, fun M _ _ n _ => ?_⟩
  show ‖(0:ℝ)‖ ≤ 0 * (exRun h p N).τ ^ 2
  simp

/-- **空でない事**：`prop_E` の仮定（`Core`・`SwRow`・`ERow`・数え・`h ≤ h₀`）を全部満たし、歩の数が 1 以上の走りが在る。
この走りは `G = 0`・`g = 0`・空間が全部なので `D_num = 0`（`ERow` の欄は自明）。主の項が 0 でない例は、
列の形の `ex_seq`。CREST の走りではない。 -/
theorem nonvacuous : ∃ (h : ℝ) (N : ℕ) (R : Run ℝ), 0 < h ∧ 0 < N ∧ R.N = N ∧ R.h = h
    ∧ Core (exConsts 4) R ∧ SwRow (exConsts 4) ⟨0, 0, 0, 0⟩ R ∧ ERow (exConsts 4) ⟨0, 0⟩ R
    ∧ R.Nsw ≤ 0 * R.h ^ (-(2:ℝ)) ∧ R.h ≤ (exConsts 4).h0 := by
  have va := exConsts_valid (p := 4) (by norm_num)
  obtain ⟨h, hh⟩ : ∃ h, h = (exConsts 4).h0 := ⟨_, rfl⟩
  have hpos : 0 < h := by rw [hh]; exact Consts.h0_pos va
  have h1 : h ≤ 1 := by rw [hh]; exact Consts.h0_le_one
  have h2 : 0 < h ^ 2 := pow_pos hpos 2
  have hN : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 := by
    have := Nat.floor_le (div_nonneg zero_le_one h2.le : (0:ℝ) ≤ 1 / h ^ 2)
    calc ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 / h ^ 2 * h ^ 2 :=
          mul_le_mul_of_nonneg_right this h2.le
      _ = 1 := by field_simp
  have Np : 0 < ⌊1 / h ^ 2⌋₊ :=
    Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; nlinarith [pow_le_one₀ hpos.le h1 (n := 2)])
  refine ⟨h, ⌊1 / h ^ 2⌋₊, exRun h 4 _, hpos, Np, rfl, rfl, ex_core hpos h1 hN, ex_SwRow, ex_ERow,
    ?_, hh.le⟩
  show (0:ℝ) ≤ 0 * h ^ (-(2:ℝ))
  simp

end CrestFormal.EnergyChain

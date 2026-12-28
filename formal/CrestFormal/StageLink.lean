import Mathlib
import CrestFormal.ConvergenceChain

/-! 研究 #842（一覧 8088600351 の 11 番）：**収束の鎖から、局所の収支の鎖の入力へ行く読み替え**。

`ConvergenceChain.Link`（`Korn`・`stageL2`・`endL2` の 3 欄）は、段 2 の量（2 相の全体：`𝓔_n`・`a(e_m,e_m)`）と
段 1 の量（1 相・1 成分：`A_n`・`E_n`・`U_n`）のつなぎを、まとめた形で仮定に置いていた。
ここでは、それを**もっと元の名前つきの仮定**から組む（`link_of_rows`）。Lean が確かめるのは組み立ての算数だけで、
解析（Korn そのもの、4′ 行の証明、相手の近さ）は仮定のまま。今の CREST がそれを満たす事は Lean の外。

紙の行との対応（1 対 1）：
| 欄（`Rows.*`・ほか） | 紙の行 |
| --- | --- |
| `A`・`E`・`U` の定め、`Phase.w` | 192 の 1 節の表：`A_n = ‖∇e_m‖_{L²(α)} + w_β‖∇e_m‖_{L²(β)}`、`E_n` は同じ重みで L²、`U_n = ‖u_n‖_{L²(α)}`、`w_β = ρ_β/(ρ_L + ρ_H)` |
| `Rows.rho` | 密度の重みつきのノルムの定め `‖v‖²_ρ = Σ_相 ρ‖v‖²_{L²(相)}`（187 の 2 節の `𝓔² = ½‖y − c‖²_ρ + …`。`c_ρ` は `½` の正規化の数） |
| `Rows.K` | 186 の定理 K：`Σμ_α‖∇v_α‖² ≤ C[Σμ_α‖D(v_α)‖² + (ν_内/R²)‖v‖²_ρ]`（187 の 5.1 節の証明①の形 `‖∇v‖² ≤ C(a(v,v) + ‖v‖²)`）。`v ∈ Z_m` |
| `Rows.row4` | 187 の 6 節の 4′ 行の太字：`‖e_m‖ ≤ C(𝓔_n + h·max_{k<n}𝓔_k + h^{4.5} + r_n + h·S_σ)`、`r_n ≤ CR`・`S_σ ≤ CR`（相手は 4′ 行の相手 `c4`）。`h^{4.5}` は接線の力の粗い読み（`h^{1/2}·τ²`）の数で、部分積分の読み（`h⁵`）はこの内（`h ≤ 1`）。`max_{k<n}` は `Epre`（自分の歩 `n` を含まない） |
| `Rows.row4c` | 同じ行の「相手の違いは `C(h⁵ + h^{3/2}𝓔_n + h^{−1/2}S_n²)` の内」（窓の下で `C(h⁵ + 𝓔_n)`）（視野 N の段の相手と、4′ 行の相手の差）。欄は弱い形 `C_c(𝓔_n + X)` |
| `Core.T`（在る欄を使う） | 187 の 6 節の 6′ 行の (T)：`‖c^{(N)}_n − c^{(n)}_n‖ ≤ C_T(X + 𝓔_n)` |
| 結論の 3 欄 | 192 の 9 節の表：(N1) は 187 の散逸、(N2) の `E_n` は 4′ 行、`U_n` は `max𝓔` |

**自分の歩と前の歩の区別**：`em_le`・`stage_row`・`korn_row` は `𝓔_n` と `h·max_{k<n}𝓔_k` を別の項のまま運ぶ。`link_of_rows` だけが、
前の歩の最大を**収束の結論** `𝓔_k ≤ K·X`（`convergence_run`。`Core`・`JRow`・`h ≤ h₀` から出て、`Rows` を使わない）で `h·K·X ≤ K·X` と読み、
`Link` の形 `𝓔_n + X` に入れる（定数に `1 + K` が掛かる。`K` は `c` だけの数で、走りの前に決まる）。

段 1 の相手は、**視野 N（走りの全部の和）の相手**に取る（段 1 は走り 1 本に相手 1 列。`Link.Korn` の `R.Ar R.N n` と同じ）。

密度の比べ（`E_le`）：`w_β/√ρ_β = √ρ_β/(ρ_α + ρ_β) ≤ 1/(2√ρ_α)`（相加相乗）なので
`E_n ≤ (3/2)·√(c_ρ/ρ_α)·‖e_m‖`：定数は `ρ_α` だけで、密度比が出ない（重み `w_β` の役目）。
勾配の側（`A_sq_le`）の定数は `2(1/μ_α + w_β²/μ_β)·C_K·(1 + κC_e²)`（`Link` ではこれに `(1 + K)²`）：**粘性比に一様とは言っていない**。

- 1 節：相ごとの量・定数・段 1 の量の定め。 2 節：仮定。 3 節：密度の比べ。 4 節：行ごとの補題。
- 5 節：定理（`Link` を組む）と系（(N1)(N2)）。 6 節：空でない事。 -/

namespace CrestFormal.StageLink

open Finset Real
open CrestFormal.ConvergenceChain

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-! ## 1. 相ごとの量・定数・段 1 の量 -/

/-- 相 α（段 1 が見る相）と相 β（もう片方）の量。`V` のノルムは密度の重みつきの L²（段 2 のノルム）。 -/
structure Phase (V : Type*) where
  /-- 密度 `ρ_α` -/
  ρα : ℝ
  /-- 密度 `ρ_β` -/
  ρβ : ℝ
  /-- 粘性 `μ_α` -/
  μα : ℝ
  /-- 粘性 `μ_β` -/
  μβ : ℝ
  /-- 重みなしの `‖v‖_{L²(相 α)}` -/
  nα : V → ℝ
  /-- 重みなしの `‖v‖_{L²(相 β)}` -/
  nβ : V → ℝ
  /-- 重みなしの `‖∇v‖_{L²(相 α)}` -/
  gα : V → ℝ
  /-- 重みなしの `‖∇v‖_{L²(相 β)}` -/
  gβ : V → ℝ

/-- 密度・粘性は正（問題の側）。 -/
structure Phase.Valid (P : Phase V) : Prop where
  ρα : 0 < P.ρα
  ρβ : 0 < P.ρβ
  μα : 0 < P.μα
  μβ : 0 < P.μβ

/-- 192 の 1 節の重み `w_β = ρ_β/(ρ_L + ρ_H) = ρ_β/(ρ_α + ρ_β)`。 -/
noncomputable def Phase.w (P : Phase V) : ℝ := P.ρβ / (P.ρα + P.ρβ)

/-- 元の仮定の定数。 -/
structure RowConsts where
  /-- ノルムの正規化 `Σ_相 ρ‖v‖²_{L²(相)} ≤ c_ρ‖v‖²`（`𝓔² = ½‖·‖²_ρ` の読みなら 2） -/
  cρ : ℝ
  /-- 定理 K の定数 -/
  CK : ℝ
  /-- 定理 K の低い項の係数 `ν_内/R²` -/
  κ : ℝ
  /-- 4′ 行の定数 -/
  C4 : ℝ
  /-- 4′ 行の「相手の違い」の定数（`Rows.row4c`） -/
  Cc : ℝ

/-- 定数の符号。 -/
structure RowConsts.Valid (k : RowConsts) : Prop where
  cρ : 0 ≤ k.cρ
  CK : 0 ≤ k.CK
  κ : 0 ≤ k.κ
  C4 : 0 ≤ k.C4
  Cc : 0 ≤ k.Cc

/-- 段の誤差の L² の定数 `C_e = 2C₄ + C_c`（`‖e_m‖ ≤ C_e(𝓔_n + h·max_{k<n}𝓔_k + X)`）。 -/
def RowConsts.Ce (k : RowConsts) : ℝ := 2 * k.C4 + k.Cc

/-- **`max_{k<n}𝓔_k`**（自分の歩 `n` を含まない、前の歩だけの最大。`n = 0` は前の歩が無いので 0）。`n + 1` では `Run.Edm n`。 -/
noncomputable def Epre (R : Run V) : ℕ → ℝ
  | 0 => 0
  | n + 1 => R.Edm n

/-- **`A_n`**（192 の 1 節）：`‖∇e_m‖_{L²(α)} + w_β‖∇e_m‖_{L²(β)}`。相手は視野 N。 -/
noncomputable def A (P : Phase V) (R : Run V) (n : ℕ) : ℝ :=
  P.gα (R.em R.N n) + P.w * P.gβ (R.em R.N n)

/-- **`E_n`**（192 の 1 節）：同じ重みで `‖e_m‖_{L²}`。 -/
noncomputable def E (P : Phase V) (R : Run V) (n : ℕ) : ℝ :=
  P.nα (R.em R.N n) + P.w * P.nβ (R.em R.N n)

/-- **`U_n`**（192 の 1 節）：`‖u_n‖_{L²(α)}`。 -/
def U (P : Phase V) (R : Run V) (n : ℕ) : ℝ := P.nα (R.u R.N n)

/-- つなぎの定数（元の定数だけの式。`cR` は `Link` が使わない欄で、そのまま渡す）。`1 + K`（`K = c.K` は収束の誤差の定数）は、
4′ 行の `h·max_{k<n}𝓔_k` を `K·X` で読んだ分。 -/
noncomputable def linkConsts (c : Consts) (k : RowConsts) (P : Phase V) (cR : ℝ) : LinkConsts :=
  { cR := cR,
    CK := 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * k.CK * (1 + k.κ * k.Ce ^ 2) * (1 + c.K) ^ 2,
    CE := 3 / 2 * √(k.cρ / P.ρα) * k.Ce * (1 + c.K),
    CU := √(k.cρ / P.ρα) * (1 + c.CT) }

/-! ## 2. 仮定（元の名前つきの行） -/

/-- **元の仮定**。`c4 n` ＝ 4′ 行が歩 `n` の段で使う相手（配置 n・配置 m の 1 つずつの表の準補間）。 -/
structure Rows (c : Consts) (k : RowConsts) (P : Phase V) (R : Run V) (c4 : ℕ → V) : Prop where
  /-- 入力の次数は 4.5 以下（`h^{4.5} ≤ h^p`。紙の `p` は 4 か 3.5） -/
  p_le : c.p ≤ 9 / 2
  /-- **密度の重みつきのノルムの定め**：`ρ_α‖v‖²_{L²(α)} + ρ_β‖v‖²_{L²(β)} ≤ c_ρ‖v‖²`（定めでは等号） -/
  rho : ∀ v, P.ρα * P.nα v ^ 2 + P.ρβ * P.nβ v ^ 2 ≤ k.cρ * ‖v‖ ^ 2
  /-- **定理 K（186。今の空間の離散 Korn）**：`v ∈ Z_m` で
  `μ_α‖∇v_α‖² + μ_β‖∇v_β‖² ≤ C_K(a(v,v) + κ‖v‖²)` -/
  K : R.Win c.ε c.q R.N → ∀ n < R.N, ∀ v ∈ R.Zm n,
    P.μα * P.gα v ^ 2 + P.μβ * P.gβ v ^ 2 ≤ k.CK * (R.a n v v + k.κ * ‖v‖ ^ 2)
  /-- **187 の 6 節の 4′ 行**（残差つき。本文の太字の字）：窓の下で
  `‖y_m − c4‖ ≤ C₄(𝓔_n + h·max_{k<n}𝓔_k + h^{4.5} + R)`（`r_n + h·S_σ ≤ CR`。`max_{k<n}` は `Epre`、`h^{4.5}` は `h⁴·√h`） -/
  row4 : R.Win c.ε c.q R.N → ∀ n < R.N,
    ‖R.ym n - c4 n‖ ≤ k.C4 * (R.Ed n + R.h * Epre R n + R.h ^ 4 * √R.h + R.R)
  /-- **4′ 行の相手と、視野 N の段の相手の差**：窓の下で `‖c_m^{(N)} − c4‖ ≤ C_c(𝓔_n + X)`。
  187 の 4′ 行の字は「相手の違いは `C(h⁵ + h^{3/2}𝓔_n + h^{−1/2}S_n²)` の内」（窓の下で `C(h⁵ + 𝓔_n)`。`h⁵ ≤ X` なので、その字からこの欄が出る）。6′ 行の (T) の型
  `C_T(X + 𝓔_n)` でも成るように、弱い形で置く（(T) の字は歩の端の相手 `c_n` の行で、段の相手 `c_m` の行は 187 に無い） -/
  row4c : R.Win c.ε c.q R.N → ∀ n < R.N, ‖R.cm R.N n - c4 n‖ ≤ k.Cc * (R.Ed n + R.X c.p)

/-! ## 3. 密度の重みつきのノルムと、1 相のノルムの比べ -/

/-- 相加相乗：`w_β² ≤ ρ_β·1/(4ρ_α)`（`w_β/√ρ_β ≤ 1/(2√ρ_α)` の 2 乗の形）。 -/
theorem w_sq_le {ρα ρβ : ℝ} (ha : 0 < ρα) (hb : 0 < ρβ) :
    (ρβ / (ρα + ρβ)) ^ 2 ≤ ρβ * (1 / (4 * ρα)) := by
  have s0 : 0 < ρα + ρβ := by linarith
  have key : ρβ ≤ (ρα + ρβ) ^ 2 / (4 * ρα) := by
    rw [le_div_iff₀ (by positivity)]; nlinarith [sq_nonneg (ρα - ρβ)]
  rw [div_pow, div_le_iff₀ (by positivity)]
  calc ρβ ^ 2 = ρβ * ρβ := by ring
    _ ≤ ρβ * ((ρα + ρβ) ^ 2 / (4 * ρα)) := mul_le_mul_of_nonneg_left key hb.le
    _ = ρβ * (1 / (4 * ρα)) * (ρα + ρβ) ^ 2 := by ring

omit [NormedAddCommGroup V] [InnerProductSpace ℝ V] in
theorem w_nonneg {P : Phase V} (hP : P.Valid) : 0 ≤ P.w := by
  have := hP.ρα; have := hP.ρβ
  unfold Phase.w; positivity

omit [InnerProductSpace ℝ V] in
/-- `‖v‖_{L²(α)} ≤ √(c_ρ/ρ_α)·‖v‖`。 -/
theorem nα_le {P : Phase V} (hP : P.Valid) {cρ : ℝ} (h0 : 0 ≤ cρ) {v : V}
    (rho : P.ρα * P.nα v ^ 2 + P.ρβ * P.nβ v ^ 2 ≤ cρ * ‖v‖ ^ 2) :
    P.nα v ≤ √(cρ / P.ρα) * ‖v‖ := by
  have a0 := hP.ρα
  have b0 : 0 ≤ P.ρβ * P.nβ v ^ 2 := mul_nonneg hP.ρβ.le (sq_nonneg _)
  have s2 : √(cρ / P.ρα) ^ 2 = cρ / P.ρα := Real.sq_sqrt (div_nonneg h0 a0.le)
  have sq : P.nα v ^ 2 ≤ (√(cρ / P.ρα) * ‖v‖) ^ 2 := by
    rw [mul_pow, s2, div_mul_eq_mul_div, le_div_iff₀ a0]; linarith
  exact (abs_le_of_sq_le_sq' sq (mul_nonneg (Real.sqrt_nonneg _) (norm_nonneg _))).2

omit [InnerProductSpace ℝ V] in
/-- `w_β‖v‖_{L²(β)} ≤ ½√(c_ρ/ρ_α)·‖v‖`：**密度比が出ない**。 -/
theorem wnβ_le {P : Phase V} (hP : P.Valid) {cρ : ℝ} (h0 : 0 ≤ cρ) {v : V}
    (rho : P.ρα * P.nα v ^ 2 + P.ρβ * P.nβ v ^ 2 ≤ cρ * ‖v‖ ^ 2) :
    P.w * P.nβ v ≤ 1 / 2 * √(cρ / P.ρα) * ‖v‖ := by
  have a0 := hP.ρα
  have a1 : 0 ≤ P.ρα * P.nα v ^ 2 := mul_nonneg a0.le (sq_nonneg _)
  have s2 : √(cρ / P.ρα) ^ 2 = cρ / P.ρα := Real.sq_sqrt (div_nonneg h0 a0.le)
  have w2 : P.w ^ 2 ≤ P.ρβ * (1 / (4 * P.ρα)) := w_sq_le a0 hP.ρβ
  have q0 : 0 ≤ 1 / (4 * P.ρα) := by positivity
  have sq : (P.w * P.nβ v) ^ 2 ≤ (1 / 2 * √(cρ / P.ρα) * ‖v‖) ^ 2 := by
    calc (P.w * P.nβ v) ^ 2 = P.w ^ 2 * P.nβ v ^ 2 := by ring
      _ ≤ P.ρβ * (1 / (4 * P.ρα)) * P.nβ v ^ 2 :=
          mul_le_mul_of_nonneg_right w2 (sq_nonneg _)
      _ = 1 / (4 * P.ρα) * (P.ρβ * P.nβ v ^ 2) := by ring
      _ ≤ 1 / (4 * P.ρα) * (cρ * ‖v‖ ^ 2) := mul_le_mul_of_nonneg_left (by linarith) q0
      _ = (1 / 2 * √(cρ / P.ρα) * ‖v‖) ^ 2 := by
          rw [mul_pow, mul_pow, s2]; ring
  exact (abs_le_of_sq_le_sq' sq
    (mul_nonneg (mul_nonneg (by norm_num) (Real.sqrt_nonneg _)) (norm_nonneg _))).2

omit [InnerProductSpace ℝ V] in
/-- **密度の比べ**：`‖v‖_{L²(α)} + w_β‖v‖_{L²(β)} ≤ (3/2)√(c_ρ/ρ_α)·‖v‖`。 -/
theorem E_le {P : Phase V} (hP : P.Valid) {cρ : ℝ} (h0 : 0 ≤ cρ) {v : V}
    (rho : P.ρα * P.nα v ^ 2 + P.ρβ * P.nβ v ^ 2 ≤ cρ * ‖v‖ ^ 2) :
    P.nα v + P.w * P.nβ v ≤ 3 / 2 * √(cρ / P.ρα) * ‖v‖ := by
  have := nα_le hP h0 rho
  have := wnβ_le hP h0 rho
  linarith

omit [NormedAddCommGroup V] [InnerProductSpace ℝ V] in
/-- **勾配の比べ**：`(‖∇v‖_α + w_β‖∇v‖_β)² ≤ 2(1/μ_α + w_β²/μ_β)(μ_α‖∇v‖²_α + μ_β‖∇v‖²_β)`。 -/
theorem A_sq_le {P : Phase V} (hP : P.Valid) (v : V) :
    (P.gα v + P.w * P.gβ v) ^ 2
      ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * (P.μα * P.gα v ^ 2 + P.μβ * P.gβ v ^ 2) := by
  have a0 := hP.μα
  have b0 := hP.μβ
  have e : 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * (P.μα * P.gα v ^ 2 + P.μβ * P.gβ v ^ 2)
      = 2 * P.gα v ^ 2 + 2 * P.w ^ 2 * P.gβ v ^ 2
        + 2 * (P.μβ / P.μα * P.gβ v ^ 2 + P.w ^ 2 * (P.μα / P.μβ) * P.gα v ^ 2) := by
    have a0' := a0.ne'
    have b0' := b0.ne'
    field_simp; ring
  have r0 : 0 ≤ P.μβ / P.μα * P.gβ v ^ 2 + P.w ^ 2 * (P.μα / P.μβ) * P.gα v ^ 2 := by positivity
  rw [e]
  nlinarith [sq_nonneg (P.gα v - P.w * P.gβ v)]

/-! ## 4. 行ごとの補題 -/

section Lemmas

variable {c : Consts} {k : RowConsts} {P : Phase V} {R : Run V} {c4 : ℕ → V}

theorem Ed_nonneg (R : Run V) (n : ℕ) : 0 ≤ R.Ed n := Real.sqrt_nonneg _

theorem Epre_nonneg (R : Run V) : ∀ n, 0 ≤ Epre R n
  | 0 => le_rfl
  | n + 1 => R.Edm_nonneg n

/-- 前の歩が全部 `≤ m` なら、`max_{k<n}𝓔_k ≤ m`（自分の歩 `n` は問わない）。 -/
theorem Epre_le (R : Run V) {m : ℝ} (m0 : 0 ≤ m) : ∀ n, (∀ k < n, R.Ed k ≤ m) → Epre R n ≤ m
  | 0, _ => m0
  | _ + 1, H => partialSups_le _ _ _ fun k hk => H k (Nat.lt_succ_of_le hk)

/-- `h^{4.5} ≤ X`（`h ≤ 1`・`p ≤ 4.5`）。 -/
theorem h45_le_X (H : Core c R) (h1 : R.h ≤ 1) (p45 : c.p ≤ 9 / 2) : R.h ^ 4 * √R.h ≤ R.X c.p := by
  have hh := H.h_pos
  have e : R.h ^ (9 / 2 : ℝ) = R.h ^ 4 * √R.h := by
    rw [Real.sqrt_eq_rpow, ← Real.rpow_natCast R.h 4, ← Real.rpow_add hh]; norm_num
  have a : R.h ^ (9 / 2 : ℝ) ≤ R.h ^ c.p := Real.rpow_le_rpow_of_exponent_ge hh h1 p45
  rw [e] at a
  have t : 0 ≤ R.τ ^ 2 := sq_nonneg _
  have s : 0 ≤ √R.Nsw * R.h ^ 5 := mul_nonneg (Real.sqrt_nonneg _) (pow_nonneg hh.le 5)
  have r := H.R_nonneg
  unfold Run.X; linarith

/-- `R ≤ X`。 -/
theorem R_le_X (H : Core c R) : R.R ≤ R.X c.p := by
  have hh := H.h_pos
  have a : 0 ≤ R.h ^ c.p := Real.rpow_nonneg hh.le _
  have t : 0 ≤ R.τ ^ 2 := sq_nonneg _
  have s : 0 ≤ √R.Nsw * R.h ^ 5 := mul_nonneg (Real.sqrt_nonneg _) (pow_nonneg hh.le 5)
  unfold Run.X; linarith

/-- **段の誤差（視野 N の相手）**：4′ 行と相手の近さから
`‖e_m‖ ≤ C_e(𝓔_n + h·max_{k<n}𝓔_k + X)`。 -/
theorem em_le (hk : k.Valid) (H : Core c R) (h1 : R.h ≤ 1) (win : R.Win c.ε c.q R.N)
    (Rw : Rows c k P R c4) {n : ℕ} (hn : n < R.N) :
    ‖R.em R.N n‖ ≤ k.Ce * (R.Ed n + R.h * Epre R n + R.X c.p) := by
  have X0 := X_nonneg H
  have E0 := Ed_nonneg R n
  have P0 := mul_nonneg H.h_pos.le (Epre_nonneg R n)
  have h45 := h45_le_X H h1 Rw.p_le
  have rX := R_le_X H
  have e : R.em R.N n = (R.ym n - c4 n) - (R.cm R.N n - c4 n) := by simp only [Run.em]; abel
  have tri : ‖R.em R.N n‖ ≤ ‖R.ym n - c4 n‖ + ‖R.cm R.N n - c4 n‖ := by
    rw [e]; exact norm_sub_le _ _
  have r1 : k.C4 * (R.Ed n + R.h * Epre R n + R.h ^ 4 * √R.h + R.R)
      ≤ k.C4 * (2 * (R.Ed n + R.h * Epre R n + R.X c.p)) :=
    mul_le_mul_of_nonneg_left (by linarith) hk.C4
  have r2 := mul_nonneg hk.Cc P0
  have a := Rw.row4 win n hn
  have b := Rw.row4c win n hn
  unfold RowConsts.Ce
  linarith

/-- **(N2) の `E_n` の行**：`E_n ≤ (3/2)√(c_ρ/ρ_α)·C_e·(𝓔_n + h·max_{k<n}𝓔_k + X)`。 -/
theorem stage_row (hk : k.Valid) (hP : P.Valid) (H : Core c R) (h1 : R.h ≤ 1)
    (win : R.Win c.ε c.q R.N) (Rw : Rows c k P R c4) {n : ℕ} (hn : n < R.N) :
    E P R n ≤ 3 / 2 * √(k.cρ / P.ρα) * k.Ce * (R.Ed n + R.h * Epre R n + R.X c.p) := by
  have a := E_le hP hk.cρ (Rw.rho (R.em R.N n))
  have b := em_le hk H h1 win Rw hn
  have s0 : 0 ≤ 3 / 2 * √(k.cρ / P.ρα) := mul_nonneg (by norm_num) (Real.sqrt_nonneg _)
  have := mul_le_mul_of_nonneg_left b s0
  unfold E
  calc P.nα (R.em R.N n) + P.w * P.nβ (R.em R.N n)
      ≤ 3 / 2 * √(k.cρ / P.ρα) * ‖R.em R.N n‖ := a
    _ ≤ 3 / 2 * √(k.cρ / P.ρα) * (k.Ce * (R.Ed n + R.h * Epre R n + R.X c.p)) := this
    _ = _ := by ring

/-- **(N1) の行（1 歩）**：定理 K と 4′ 行から
`A_n² ≤ 2(1/μ_α + w_β²/μ_β)C_K(1 + κC_e²)·(a(e_m,e_m) + (𝓔_n + h·max_{k<n}𝓔_k + X)²)`。 -/
theorem korn_row (hk : k.Valid) (hP : P.Valid) (H : Core c R) (h1 : R.h ≤ 1)
    (win : R.Win c.ε c.q R.N) (Rw : Rows c k P R c4) {n : ℕ} (hn : n < R.N) :
    A P R n ^ 2 ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * k.CK * (1 + k.κ * k.Ce ^ 2)
      * (R.Ar R.N n + (R.Ed n + R.h * Epre R n + R.X c.p) ^ 2) := by
  have X0 := X_nonneg H
  have E0 := Ed_nonneg R n
  have mem : R.em R.N n ∈ R.Zm n :=
    (R.Zm n).sub_mem (H.ym_mem n hn) (H.cm_mem R.N le_rfl n hn)
  have kk := Rw.K win n hn _ mem
  have b := em_le hk H h1 win Rw hn
  have Ce0 : 0 ≤ k.Ce := by have := hk.C4; have := hk.Cc; unfold RowConsts.Ce; linarith
  have b2 : ‖R.em R.N n‖ ^ 2 ≤ k.Ce ^ 2 * (R.Ed n + R.h * Epre R n + R.X c.p) ^ 2 := by
    have := pow_le_pow_left₀ (norm_nonneg _) b 2
    rwa [mul_pow] at this
  have a0 : 0 ≤ R.Ar R.N n := H.a_nonneg n _
  have q0 : 0 ≤ (R.Ed n + R.h * Epre R n + R.X c.p) ^ 2 := sq_nonneg _
  have κc : 0 ≤ k.κ * k.Ce ^ 2 := mul_nonneg hk.κ (sq_nonneg _)
  have inner : R.a n (R.em R.N n) (R.em R.N n) + k.κ * ‖R.em R.N n‖ ^ 2
      ≤ (1 + k.κ * k.Ce ^ 2) * (R.Ar R.N n + (R.Ed n + R.h * Epre R n + R.X c.p) ^ 2) := by
    have t1 := mul_le_mul_of_nonneg_left b2 hk.κ
    have e : R.a n (R.em R.N n) (R.em R.N n) = R.Ar R.N n := rfl
    have t2 := mul_nonneg κc a0
    rw [e]; nlinarith
  have m0 : 0 ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ) := by
    have := hP.μα; have := hP.μβ; positivity
  have s1 := A_sq_le hP (R.em R.N n)
  have s2 := mul_le_mul_of_nonneg_left (kk.trans (mul_le_mul_of_nonneg_left inner hk.CK)) m0
  unfold A
  calc (P.gα (R.em R.N n) + P.w * P.gβ (R.em R.N n)) ^ 2
      ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ)
          * (P.μα * P.gα (R.em R.N n) ^ 2 + P.μβ * P.gβ (R.em R.N n) ^ 2) := s1
    _ ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ)
          * (k.CK * ((1 + k.κ * k.Ce ^ 2) * (R.Ar R.N n + (R.Ed n + R.h * Epre R n + R.X c.p) ^ 2))) := s2
    _ = _ := by ring

/-- `‖u‖ ≤ 𝓔`（`Φ ≥ 0`）。 -/
theorem norm_u_le_En (H : Core c R) (M n : ℕ) : ‖R.u M n‖ ≤ R.En M n := by
  have Φ0 := H.Φ_nonneg n
  unfold Run.En Run.Esq
  calc ‖R.u M n‖ = √(‖R.u M n‖ ^ 2) := (Real.sqrt_sq (norm_nonneg _)).symm
    _ ≤ _ := Real.sqrt_le_sqrt (by linarith)

/-- **視野 N の相手で読んだ `𝓔`**：窓の下で `𝓔^{(N)}_n ≤ (1 + C_T)(𝓔_n + X)`（6′ 行の (T)。`n = N` は等号の側）。 -/
theorem En_horizon (hc : c.Valid) (H : Core c R) (win : R.Win c.ε c.q R.N) {n : ℕ} (hn : n ≤ R.N) :
    R.En R.N n ≤ (1 + c.CT) * (R.Ed n + R.X c.p) := by
  have X0 := X_nonneg H
  have E0 := Ed_nonneg R n
  have CT0 := hc.CT
  have p0 : 0 ≤ c.CT * (R.Ed n + R.X c.p) := mul_nonneg CT0 (by linarith)
  rcases Nat.lt_or_ge n R.N with lt | ge
  · have tri := R.En_tri H.Φ_nonneg R.N n n
    have t := H.T R.N le_rfl win n lt
    have e : R.En n n = R.Ed n := rfl
    rw [e] at tri
    nlinarith
  · have e : n = R.N := le_antisymm hn ge
    have e2 : R.En R.N n = R.Ed n := by rw [e]; rfl
    rw [e2]; nlinarith

/-- **(N2) の `U_n` の行**：`U_n ≤ √(c_ρ/ρ_α)(1 + C_T)(𝓔_n + X)`。 -/
theorem end_row (hc : c.Valid) (hk : k.Valid) (hP : P.Valid) (H : Core c R)
    (win : R.Win c.ε c.q R.N) (Rw : Rows c k P R c4) {n : ℕ} (hn : n ≤ R.N) :
    U P R n ≤ √(k.cρ / P.ρα) * (1 + c.CT) * (R.Ed n + R.X c.p) := by
  have a := nα_le hP hk.cρ (Rw.rho (R.u R.N n))
  have b := (norm_u_le_En H R.N n).trans (En_horizon hc H win hn)
  have := mul_le_mul_of_nonneg_left b (Real.sqrt_nonneg (k.cρ / P.ρα))
  unfold U
  calc P.nα (R.u R.N n) ≤ √(k.cρ / P.ρα) * ‖R.u R.N n‖ := a
    _ ≤ √(k.cρ / P.ρα) * ((1 + c.CT) * (R.Ed n + R.X c.p)) := this
    _ = _ := by ring

end Lemmas

/-! ## 5. 定理：`Link` を元の仮定から組む -/

omit [NormedAddCommGroup V] [InnerProductSpace ℝ V] in
/-- つなぎの定数は 0 以上。 -/
theorem linkConsts_valid {c : Consts} (hc : c.Valid) {k : RowConsts} (hk : k.Valid)
    {P : Phase V} (hP : P.Valid) {cR : ℝ} (hR : 0 ≤ cR) : (linkConsts c k P cR).Valid := by
  have m1 := hP.μα; have m2 := hP.μβ; have k1 := hk.CK; have k2 := hk.κ; have k3 := hc.CT
  have K0 := Consts.K_nonneg hc
  have Ce0 : 0 ≤ k.Ce := by have := hk.C4; have := hk.Cc; unfold RowConsts.Ce; linarith
  exact
    { cR := hR
      CK := by show 0 ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * k.CK * (1 + k.κ * k.Ce ^ 2) * (1 + c.K) ^ 2; positivity
      CE := by show 0 ≤ 3 / 2 * √(k.cρ / P.ρα) * k.Ce * (1 + c.K); positivity
      CU := by show 0 ≤ √(k.cρ / P.ρα) * (1 + c.CT); positivity }

/-- **定理（11 番）**：収束の鎖の仮定（`Core`・`JRow`・`h ≤ h₀`）と、元の名前つきの仮定（`Rows`：ノルムの定め・定理 K・
4′ 行・相手の近さ。後ろの 3 つは窓の下の形で足りる。窓と、4′ 行の前の歩の最大の上界は、収束の結論から出す）から、`Link` の 3 欄（`Korn`・`stageL2`・`endL2`）が出る。段 1 の走り `Rb` は、同じ `h`・`τ`・`N` で、
`A_n`・`E_n`・`U_n` が 192 の 1 節の定め（`A`・`E`・`U`）の物。 -/
theorem link_of_rows {ι : Type*} (c : Consts) (hc : c.Valid) (k : RowConsts) (hk : k.Valid)
    (P : Phase V) (hP : P.Valid) (R : Run V) (c4 : ℕ → V) (H : Core c R) (J : JRow c R)
    (hh0 : R.h ≤ c.h0) (Rw : Rows c k P R c4) (Rb : BudgetChain.Run ι) (pb cR : ℝ)
    (eh : Rb.h = R.h) (eτ : Rb.τ = R.τ) (eN : Rb.N = R.N) (ep : Rb.p = pb)
    (eA : ∀ n < R.N, Rb.A n = A P R n) (eE : ∀ n < R.N, Rb.E n = E P R n)
    (eU : ∀ n ≤ R.N, Rb.U n = U P R n) :
    Link c (linkConsts c k P cR) pb R Rb := by
  have h1 : R.h ≤ 1 := hh0.trans Consts.h0_le_one
  obtain ⟨bound, -⟩ := convergence_run c hc R H J hh0
  have win : R.Win c.ε c.q R.N := fun j hj =>
    (bound j hj.le).trans (window_of_bound hc H hh0)
  have X0 := X_nonneg H
  have K0 := Consts.K_nonneg hc
  -- 前の歩の最大を、収束の結論 `𝓔_k ≤ K·X`（`Rows` を使わない）で読む
  have tot : ∀ n < R.N, R.Ed n + R.h * Epre R n + R.X c.p ≤ (1 + c.K) * (R.Ed n + R.X c.p) :=
    fun n hn => by
      have KX0 := mul_nonneg K0 X0
      have pre := Epre_le R KX0 n fun k hk => bound k (hk.trans hn).le
      have a := mul_le_mul h1 pre (Epre_nonneg R n) zero_le_one
      have b := mul_nonneg K0 (Ed_nonneg R n)
      linarith
  have tot0 : ∀ n, 0 ≤ R.Ed n + R.h * Epre R n + R.X c.p := fun n =>
    add_nonneg (add_nonneg (Ed_nonneg R n) (mul_nonneg H.h_pos.le (Epre_nonneg R n))) X0
  have Ce0 : 0 ≤ k.Ce := by have := hk.C4; have := hk.Cc; unfold RowConsts.Ce; linarith
  exact
    { h := eh, τ := eτ, N := eN, p := ep
      Korn := fun n hn => by
        rw [eA n hn]
        refine (korn_row hk hP H h1 win Rw hn).trans ?_
        have m1 := hP.μα; have m2 := hP.μβ; have k1 := hk.CK; have k2 := hk.κ
        have q0 : 0 ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * k.CK * (1 + k.κ * k.Ce ^ 2) := by positivity
        have sq := pow_le_pow_left₀ (tot0 n) (tot n hn) 2
        have a0 : 0 ≤ R.Ar R.N n := H.a_nonneg n _
        have K1 : 1 ≤ (1 + c.K) ^ 2 := by nlinarith
        have a1 := mul_le_mul_of_nonneg_right K1 a0
        have inner : R.Ar R.N n + (R.Ed n + R.h * Epre R n + R.X c.p) ^ 2
            ≤ (1 + c.K) ^ 2 * (R.Ar R.N n + (R.Ed n + R.X c.p) ^ 2) := by
          rw [mul_pow] at sq; linarith
        calc _ ≤ 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * k.CK * (1 + k.κ * k.Ce ^ 2)
              * ((1 + c.K) ^ 2 * (R.Ar R.N n + (R.Ed n + R.X c.p) ^ 2)) :=
              mul_le_mul_of_nonneg_left inner q0
          _ = (linkConsts c k P cR).CK * (R.Ar R.N n + (R.Ed n + R.X c.p) ^ 2) := by
              show _ = 2 * (1 / P.μα + P.w ^ 2 / P.μβ) * k.CK * (1 + k.κ * k.Ce ^ 2) * (1 + c.K) ^ 2
                * (R.Ar R.N n + (R.Ed n + R.X c.p) ^ 2)
              ring
      stageL2 := fun n hn => by
        rw [eE n hn]
        refine (stage_row hk hP H h1 win Rw hn).trans ?_
        have q0 : 0 ≤ 3 / 2 * √(k.cρ / P.ρα) * k.Ce := by positivity
        calc _ ≤ 3 / 2 * √(k.cρ / P.ρα) * k.Ce * ((1 + c.K) * (R.Ed n + R.X c.p)) :=
              mul_le_mul_of_nonneg_left (tot n hn) q0
          _ = (linkConsts c k P cR).CE * (R.Ed n + R.X c.p) := by
              show _ = 3 / 2 * √(k.cρ / P.ρα) * k.Ce * (1 + c.K) * (R.Ed n + R.X c.p)
              ring
      endL2 := fun n hn => by rw [eU n hn]; exact end_row hc hk hP H win Rw hn }

/-- **系：段 1 の入力 (N1)(N2)**（192 の 2 節）を、元の仮定から。`link_of_rows` を `ConvergenceChain.link_inputs` に渡す：
`Στ A_n² ≤ K_A² h^{2p_b}`、`E_n ≤ K_E h^{p_b}`、`U_n ≤ K_U h^{p_b}`（`X ≤ sx·h^{p_b}` の下）。 -/
theorem inputs_of_rows {ι : Type*} (c : Consts) (hc : c.Valid) (k : RowConsts) (hk : k.Valid)
    (P : Phase V) (hP : P.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx cR : ℝ}
    (s0 : 0 ≤ sx) (hR : 0 ≤ cR) (R : Run V) (c4 : ℕ → V) (H : Core c R) (J : JRow c R)
    (hh0 : R.h ≤ c.h0) (Rw : Rows c k P R c4) (Rb : BudgetChain.Run ι)
    (eh : Rb.h = R.h) (eτ : Rb.τ = R.τ) (eN : Rb.N = R.N) (ep : Rb.p = pb)
    (eA : ∀ n < R.N, Rb.A n = A P R n) (eE : ∀ n < R.N, Rb.E n = E P R n)
    (eU : ∀ n ≤ R.N, Rb.U n = U P R n) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
    (bridge c sx (linkConsts c k P cR) cb).Valid
      ∧ ∑ n ∈ range Rb.N, Rb.τ * Rb.A n ^ 2
          ≤ (bridge c sx (linkConsts c k P cR) cb).KA ^ 2 * Rb.h ^ (2 * Rb.p)
      ∧ (∀ n < Rb.N, Rb.E n ≤ (bridge c sx (linkConsts c k P cR) cb).KE * Rb.h ^ Rb.p)
      ∧ (∀ n ≤ Rb.N, Rb.U n ≤ (bridge c sx (linkConsts c k P cR) cb).KU * Rb.h ^ Rb.p) :=
  link_inputs c hc (linkConsts c k P cR) (linkConsts_valid hc hk hP hR) cb hcb s0 R Rb H J
    (link_of_rows c hc k hk P hP R c4 H J hh0 Rw Rb pb cR eh eτ eN ep eA eE eU) hh0 Xle

/-! ## 6. 空でない事

`ConvergenceChain` の例（`V = ℝ`、整合の残り `τh^p` を持つ中点の歩）に、2 つの相を「同じ値を半分ずつ持つ」形で置く：
`ρ_α = ρ_β = μ_α = μ_β = ½`、相ごとのノルム・勾配はどちらも `|v|`。ノルムの定めと定理 K は**等号**（`c_ρ = C_K = 1`・`κ = 0`）。
4′ 行は `C₄ = 1`、4′ 行の相手 `c4` は、視野の相手から `h·max_{k<n}𝓔_k` だけずらした物（`C_c = 2`）：
**足した項 `h·max_{k<n}𝓔_k` は `n ≥ 1` で正で、4′ 行の左辺もその分だけ大きい**。(T) は例の `Core` の内（`C_T = 0`）。CREST の走りではない。 -/

/-- 例の相。 -/
noncomputable def exPhase : Phase ℝ :=
  { ρα := 1 / 2, ρβ := 1 / 2, μα := 1 / 2, μβ := 1 / 2,
    nα := fun v => |v|, nβ := fun v => |v|, gα := fun v => |v|, gβ := fun v => |v| }

/-- 例の定数。 -/
def exK : RowConsts := { cρ := 1, CK := 1, κ := 0, C4 := 1, Cc := 2 }

theorem exPhase_valid : exPhase.Valid := by
  constructor <;> simp only [exPhase] <;> norm_num

theorem exK_valid : exK.Valid := by
  constructor <;> simp only [exK] <;> norm_num

/-- 例の重みは `w_β = ½`。 -/
theorem exPhase_w : exPhase.w = 1 / 2 := by
  simp only [Phase.w, exPhase]; norm_num

/-- 例の誤差の上界 `𝓔_n ≤ 2h⁴`（`2h^p` が歩の式の止まる値）。 -/
theorem ex_Y_le {h : ℝ} (hh : 0 < h) (h1 : h ≤ 1) (n : ℕ) : exY h 4 n ≤ 2 * h ^ (4:ℝ) := by
  have H0 : 0 < h ^ (4:ℝ) := rpow_pos_of_pos hh 4
  have t1 : h ^ 2 ≤ 1 := pow_le_one₀ hh.le h1
  induction n with
  | zero => show h ^ (4:ℝ) ≤ _; linarith
  | succ n ih =>
    show 2 * ((exY h 4 n + h ^ 2 * h ^ (4:ℝ)) / (1 + h ^ 2 / 2)) - exY h 4 n ≤ _
    have d : 0 < 1 + h ^ 2 / 2 := by positivity
    have e : 2 * ((exY h 4 n + h ^ 2 * h ^ (4:ℝ)) / (1 + h ^ 2 / 2)) - exY h 4 n
        = (exY h 4 n * (1 - h ^ 2 / 2) + 2 * (h ^ 2 * h ^ (4:ℝ))) / (1 + h ^ 2 / 2) := by
      field_simp; ring
    rw [e, div_le_iff₀ d]
    have := mul_le_mul_of_nonneg_right ih (by linarith : 0 ≤ 1 - h ^ 2 / 2)
    linarith

/-- 例の 4′ 行の相手：視野の相手（0）から、足した項の分だけずらした物。 -/
noncomputable def exC4 (h : ℝ) (N : ℕ) (n : ℕ) : ℝ := -(h * Epre (exRun h 4 N) n)

/-- 例の足した項は、前の歩が在れば正。 -/
theorem ex_pre_pos {h : ℝ} {N : ℕ} (hh : 0 < h) (h1 : h ≤ 1) {n : ℕ} (hn : 0 < n) :
    0 < (exRun h 4 N).h * Epre (exRun h 4 N) n := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hn.ne'
  have a : 0 < (exRun h 4 N).Ed 0 := by rw [ex_Ed hh h1]; exact ex_Y_pos hh h1 0
  exact mul_pos hh (a.trans_le ((exRun h 4 N).Ed_le_Edm (Nat.zero_le k)))

/-- 例は元の仮定を満たす（`0 < h ≤ 1`、`p = 4`）。 -/
theorem ex_rows {h : ℝ} {N : ℕ} (hh : 0 < h) (h1 : h ≤ 1) :
    Rows (exConsts 4) exK exPhase (exRun h 4 N) (exC4 h N) := by
  have H0 : 0 < h ^ (4:ℝ) := rpow_pos_of_pos hh 4
  have P0 : ∀ n, 0 ≤ h * Epre (exRun h 4 N) n := fun n => mul_nonneg hh.le (Epre_nonneg _ n)
  refine
    { p_le := by show (4:ℝ) ≤ 9 / 2; norm_num
      rho := fun v => ?_
      K := fun _ n _ v _ => ?_
      row4 := fun _ n _ => ?_
      row4c := fun _ n _ => ?_ }
  · show 1 / 2 * |v| ^ 2 + 1 / 2 * |v| ^ 2 ≤ 1 * ‖v‖ ^ 2
    rw [Real.norm_eq_abs]; linarith
  · show 1 / 2 * |v| ^ 2 + 1 / 2 * |v| ^ 2 ≤ 1 * (v * v + 0 * ‖v‖ ^ 2)
    rw [sq_abs]; nlinarith
  · have y0 := ex_Y_pos (p := 4) hh h1 n
    have ym0 := ex_Ym_pos (p := 4) hh h1 n
    have e4 : h ^ (4:ℝ) = h ^ 4 := by exact_mod_cast Real.rpow_natCast h 4
    have h2 : 0 < h ^ 2 := pow_pos hh 2
    have h4 : h ^ 4 ≤ h ^ 3 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
    have ym : exYm h 4 n ≤ exY h 4 n + h ^ 5 := by
      unfold exYm
      rw [div_le_iff₀ (by positivity), e4]
      have t1 : h ^ 2 * h ^ 4 ≤ h ^ 5 := by
        calc h ^ 2 * h ^ 4 ≤ h ^ 2 * h ^ 3 := mul_le_mul_of_nonneg_left h4 h2.le
          _ = h ^ 5 := by ring
      have t2 : 0 ≤ h ^ 5 := by positivity
      have t3 := mul_nonneg y0.le h2.le
      have t4 := mul_nonneg t2 h2.le
      nlinarith
    have s5 : h ^ 5 ≤ h ^ 4 * √h := by
      have : h ≤ √h := Real.le_sqrt_of_sq_le (by nlinarith)
      calc h ^ 5 = h ^ 4 * h := by ring
        _ ≤ h ^ 4 * √h := mul_le_mul_of_nonneg_left this (by positivity)
    show ‖exYm h 4 n - -(h * Epre (exRun h 4 N) n)‖
      ≤ 1 * ((exRun h 4 N).Ed n + h * Epre (exRun h 4 N) n + h ^ 4 * √h + 0)
    rw [ex_Ed hh h1, sub_neg_eq_add, Real.norm_of_nonneg (add_nonneg ym0.le (P0 n))]
    linarith
  · have y0 := ex_Y_pos (p := 4) hh h1 n
    have pre : Epre (exRun h 4 N) n ≤ 2 * h ^ (4:ℝ) :=
      Epre_le _ (by linarith) n fun j _ => by rw [ex_Ed hh h1]; exact ex_Y_le hh h1 j
    have a := mul_le_mul h1 pre (Epre_nonneg _ n) zero_le_one
    show ‖(0:ℝ) - -(h * Epre (exRun h 4 N) n)‖ ≤ 2 * ((exRun h 4 N).Ed n + (exRun h 4 N).X 4)
    rw [ex_Ed hh h1, ex_X, sub_neg_eq_add, zero_add, Real.norm_of_nonneg (P0 n)]
    have b : h ^ (4:ℝ) ≤ exY h 4 n + (h ^ (4:ℝ) + (h ^ 2) ^ 2) :=
      (le_add_of_nonneg_right (sq_nonneg _)).trans (le_add_of_nonneg_left y0.le)
    exact (a.trans_eq (one_mul _)).trans (mul_le_mul_of_nonneg_left b zero_le_two)

/-- 例の `A_n` は正（`(3/2)·y_m`）。 -/
theorem ex_A_pos {h : ℝ} {N : ℕ} (hh : 0 < h) (h1 : h ≤ 1) (n : ℕ) :
    0 < A exPhase (exRun h 4 N) n := by
  have ym0 := ex_Ym_pos (p := 4) hh h1 n
  show 0 < |(exRun h 4 N).em N n| + exPhase.w * |(exRun h 4 N).em N n|
  rw [ex_em, exPhase_w, abs_of_pos ym0]; linarith

/-- **空でない事**：`Core`・`JRow`・`Rows` を全部満たし、`h ≤ h₀`、歩の数が 1 以上、`A_n > 0`、足した項
`h·max_{k<n}𝓔_k` が `n ≥ 1` で正の走りが在る（だから `link_of_rows` の仮定は同時に成り得る）。 -/
theorem nonvacuous : ∃ (h : ℝ) (N : ℕ), 0 < h ∧ 0 < N
    ∧ Core (exConsts 4) (exRun h 4 N) ∧ JRow (exConsts 4) (exRun h 4 N)
    ∧ (exRun h 4 N).h ≤ (exConsts 4).h0
    ∧ Rows (exConsts 4) exK exPhase (exRun h 4 N) (exC4 h N)
    ∧ exPhase.Valid ∧ exK.Valid ∧ (∀ n, 0 < A exPhase (exRun h 4 N) n)
    ∧ (∀ n, 0 < n → 0 < (exRun h 4 N).h * Epre (exRun h 4 N) n) := by
  have va := exConsts_valid (p := 4) (by norm_num)
  have hpos : 0 < (exConsts 4).h0 := Consts.h0_pos va
  have h1 : (exConsts 4).h0 ≤ 1 := Consts.h0_le_one
  have h2 : 0 < (exConsts 4).h0 ^ 2 := pow_pos hpos 2
  have h21 : (exConsts 4).h0 ^ 2 ≤ 1 := pow_le_one₀ hpos.le h1
  have hN : ((⌊1 / (exConsts 4).h0 ^ 2⌋₊ : ℕ) : ℝ) * (exConsts 4).h0 ^ 2 ≤ 1 := by
    have := Nat.floor_le (div_nonneg zero_le_one h2.le : (0:ℝ) ≤ 1 / (exConsts 4).h0 ^ 2)
    calc ((⌊1 / (exConsts 4).h0 ^ 2⌋₊ : ℕ) : ℝ) * (exConsts 4).h0 ^ 2
        ≤ 1 / (exConsts 4).h0 ^ 2 * (exConsts 4).h0 ^ 2 := mul_le_mul_of_nonneg_right this h2.le
      _ = 1 := by field_simp
  have Np : 0 < ⌊1 / (exConsts 4).h0 ^ 2⌋₊ :=
    Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; linarith)
  exact ⟨(exConsts 4).h0, ⌊1 / (exConsts 4).h0 ^ 2⌋₊, hpos, Np, ex_core hpos h1 hN, ex_JRow,
    le_rfl, ex_rows hpos h1, exPhase_valid, exK_valid, fun n => ex_A_pos hpos h1 n,
    fun _ hn => ex_pre_pos hpos h1 hn⟩

end CrestFormal.StageLink

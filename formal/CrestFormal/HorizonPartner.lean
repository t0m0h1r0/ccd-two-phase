import Mathlib
import CrestFormal.ConvergenceChain

/-! 研究 #842：**(T) 相手の取り直しを、仮定の欄から定理にする**（ノート 187 の 6 節の 6′ 行の「(T) 相手の取り直し」。
紙：D1 #842 8082516731、確かめ C 8082534520、先置き C 8082267728、外し方 D1 8083163620 の (T) の行）。

`ConvergenceChain.Core.T`（窓(M) の下で `‖c^{(M)}_n − c^{(n)}_n‖ ≤ C_T(X + 𝓔_n)`）を仮定に置かず、紙の近似の文の形（場 1 つと準補間 1 つの差）
に書いた仮定から導く。**強さは (T) と同じ**（`w_n := c^{(n)}_n` と置けば、(T) から (P) が同じ定数で出る）。ここで足すのは：

- `CoreRest`：`Core` の、(T) のほかの欄の全部（同じ字）。`C_T` を読まない。
- `Partner`（**(P) 近似**）：共通に読む場 `w_n` が在り、窓(M) の下で `n < M` に、`w_n` と 2 つの相手
  `c^{(M)}_n`・`c^{(n)}_n` の差がどちらも `C_a(X + 𝓔_n)` 以下。
- `PartnerFine`（**(F) 6′ 行の右辺の形**）：同じ 2 つの差が `C_a(h⁵ + τ² + h^{3/2}𝓔_n + h^{−1/2}S_n²)` 以下、`S_n = h⁴ + τ² + 𝓔_n`。

**6′ 行の (T) の文との対応（1 対 1）**
| 6′ 行の字 | ここの名 | 種類 |
| --- | --- | --- |
| 「同じ `w_n` を…読んだ物」「どちらも (R) の近似を満たす（配置 1〜3 つの組でも同じ作り）」 | `PartnerFine`（右辺は 6′ 行の括弧の中の式） | **仮定**（紙：3 節の (R) の箱、D1 の (t0)(t1)(t2)） |
| `‖c^{(N)}_n − c^{(n)}_n‖ ≤ 2C_a(h⁵ + τ² + h^{3/2}𝓔_n + h^{−1/2}S_n²)` | `diff_le_fine` | 定理（三角不等式 1 回） |
| `… ≤ C_T(h⁴ + τ² + 𝓔_n)`、「窓 `h^{−1/2}𝓔_n ≤ 1` を使う」 | `fine_le`・`Partner.of_fine`・`T_of_partner` | 定理（`h ≤ 1`・`τ ≤ c₂h²`・窓 `𝓔_n ≤ εh^q`・`q ≥ 1/2`・`p ≤ 4`） |
| 「`C_T` は K に依らない」 | `convergence_count_E2_partner` ほかの文の順：`∃ C_T, C_T = 2C_a ∧ ∃ K K_D h₀, … ∀ 走り` | 文の全称・存在の順 |
| 「和の中の `𝓔_n` は `(1 + C_T)(h⁴ + τ² + 𝓔_n)` 以下で、1〜5 行は K を CK に替えて成る」 | `ConvergenceChain.horizon_step`（在る物。`Consts.a1 = 1 + C_T`） | 在る定理を、`Core.of_rest` で組み直した `Core` に当てる |
| 「6 行めの Gronwall は、自分の視野の列 `M_n := max_{k≤n}𝓔^{(k)}_k` について取る」 | `ConvergenceChain.Run.Edm`・`convergence_run`（`Core.Rem` の和が `max_{k≤n}𝓔_k²`） | 在る定理 |

**定数の順**：`C_a`（と、(F) の道では `c₂`・`ε`）→ `C_T := 2C_a`（(F) の道は `2C_a(2 + c₂² + ε)`）→ `K`・`K_D`・`h₀`（`C_T` の式）→ 走り。
逆向きの依存は無い（`∃ C_T` の句は後ろの文に `C_T` が出ないので、文としては空。先後を言うのは、`T_of_partner` の定数が `2C_a` で
ある事と、`K`・`h₀` の存在が走りの全称の前に在る事）。(F) の道の `C_T` は窓の大きさ `ε` に依る
（`ε ≤ 1` なら `2C_a(3 + c₂²)` 以下）。紙（D1 8082516731 の筋 3）の定数 `2C_a·max(4, 1 + 3c₂², …)` とは別の算数で、同じ型。

**Lean の外**：(P)・(F) そのもの（準補間の近似 (R) が、結びの表を止める配置の組が 1〜3 つでも同じ定数で成る事）。
今の CREST がこれを満たす事。`w_n` は `Run` の量でないので、仮定の側の引数に置く（`Run` は替えない）。

- 1 節：定数の `C_T` の入れ替え。 2 節：`CoreRest` と `Core` の組み直し。 3 節：(P) ⇒ (T)。 4 節：(F) ⇒ (P)。
- 5 節：`Core.T` を仮定に置かない系。 5b 節：段 1 へのつなぎ。 6 節：空でない事。 -/

namespace CrestFormal.HorizonPartner

open Finset Real
open scoped InnerProductSpace
open CrestFormal.ConvergenceChain

/-! ## 1. 定数：`C_T` の欄だけを入れ替える -/

/-- 定数 `c` の `C_T` の欄を `CT` に替えた物。ほかの欄は同じ。 -/
def setT (c : Consts) (CT : ℝ) : Consts := { c with CT := CT }

/-- `C_T` のほかの欄の符号（`(setT c 0).Valid`）と `0 ≤ C_T` から、入れ替えた定数の符号。 -/
theorem setT_valid {c : Consts} (hc : (setT c 0).Valid) {CT : ℝ} (hCT : 0 ≤ CT) : (setT c CT).Valid :=
  { μ := hc.μ, θ := hc.θ, ε := hc.ε, qp := hc.qp, q4 := hc.q4, T := hc.T, c1 := hc.c1, c2 := hc.c2,
    c0 := hc.c0, cN := hc.cN, B := hc.B, C0 := hc.C0, CT := hCT, CF := hc.CF, CM := hc.CM,
    Ce := hc.Ce, CL := hc.CL, JF := hc.JF, JM := hc.JM }

/-- 逆向き：符号つきの定数は、`C_T` を 0 に替えても符号つき。 -/
theorem valid_setT_zero {c : Consts} (hc : c.Valid) : (setT c 0).Valid :=
  { μ := hc.μ, θ := hc.θ, ε := hc.ε, qp := hc.qp, q4 := hc.q4, T := hc.T, c1 := hc.c1, c2 := hc.c2,
    c0 := hc.c0, cN := hc.cN, B := hc.B, C0 := hc.C0, CT := le_refl _, CF := hc.CF, CM := hc.CM,
    Ce := hc.Ce, CL := hc.CL, JF := hc.JF, JM := hc.JM }

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-! ## 2. `Core` の、(T) のほかの欄 -/

/-- **`Core` の (T) のほかの欄の全部**（字は `ConvergenceChain.Core` と同じ。札も同じ）。`c.CT` を読まない。 -/
structure CoreRest (c : Consts) (R : Run V) : Prop where
  h_pos : 0 < R.h
  S_lo : c.c1 * R.h ^ 2 ≤ R.τ
  S_hi : R.τ ≤ c.c2 * R.h ^ 2
  horizon : R.N * R.τ ≤ c.T
  R_nonneg : 0 ≤ R.R
  R_small : R.R ≤ c.c0 * R.h ^ (c.q + c.μ)
  Nsw_nonneg : 0 ≤ R.Nsw
  Nsw_small : √R.Nsw * R.h ^ 5 ≤ c.cN * R.h ^ (c.q + c.μ)
  b_nonneg : ∀ n, 0 ≤ R.b n
  b_sum : ∑ n ∈ range R.N, R.b n ≤ c.B
  Φ_nonneg : ∀ n, 0 ≤ R.Φ n
  a_nonneg : ∀ n v, 0 ≤ R.a n v v
  step_eq : ∀ n < R.N,
    R.y (n + 1) = (R.Z1 n).starProjection ((2:ℝ) • R.ym n - R.y n) + R.q' n
  stage_eq : ∀ n < R.N, ∀ v ∈ R.Zm n,
    ⟪R.ym n - R.y n, v⟫_ℝ + R.τ / 2 * R.a n (R.ym n) v + R.L n v = 0
  ym_mem : ∀ n < R.N, R.ym n ∈ R.Zm n
  cm_mem : ∀ M ≤ R.N, ∀ n < M, R.cm M n ∈ R.Zm n
  init : R.Ed 0 ≤ c.C0 * R.X c.p
  Rem : ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ m : ℝ, (∀ k ≤ M, R.En M k ≤ m) →
    ∑ n ∈ range M, (R.S M n + (R.Φ (n + 1) - R.Φ n))
      ≤ 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n) + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2
        + c.CF * R.X c.p ^ 2 + c.CM * R.X c.p * m + c.Ce * R.h ^ c.θ * m ^ 2
        + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2

/-- **(T) の行の文**（`Core.T` と同じ字。定数 `CT` を引数に出した）。 -/
def TRow (c : Consts) (CT : ℝ) (R : Run V) : Prop :=
  ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M, ‖R.c M n - R.c n n‖ ≤ CT * (R.X c.p + R.Ed n)

/-- `Core` から、(T) のほかの欄。 -/
theorem CoreRest.of_core {c : Consts} {R : Run V} (H : Core c R) : CoreRest c R :=
  { h_pos := H.h_pos, S_lo := H.S_lo, S_hi := H.S_hi, horizon := H.horizon, R_nonneg := H.R_nonneg,
    R_small := H.R_small, Nsw_nonneg := H.Nsw_nonneg, Nsw_small := H.Nsw_small,
    b_nonneg := H.b_nonneg, b_sum := H.b_sum, Φ_nonneg := H.Φ_nonneg, a_nonneg := H.a_nonneg,
    step_eq := H.step_eq, stage_eq := H.stage_eq, ym_mem := H.ym_mem, cm_mem := H.cm_mem,
    init := H.init, Rem := H.Rem }

/-- **`Core` の組み直し**：(T) のほかの欄と、(T) の行（定数 `CT`）から、`C_T := CT` の `Core`。 -/
theorem Core.of_rest {c : Consts} {R : Run V} {CT : ℝ} (H : CoreRest c R) (T : TRow c CT R) :
    Core (setT c CT) R :=
  { h_pos := H.h_pos, S_lo := H.S_lo, S_hi := H.S_hi, horizon := H.horizon, R_nonneg := H.R_nonneg,
    R_small := H.R_small, Nsw_nonneg := H.Nsw_nonneg, Nsw_small := H.Nsw_small,
    b_nonneg := H.b_nonneg, b_sum := H.b_sum, Φ_nonneg := H.Φ_nonneg, a_nonneg := H.a_nonneg,
    step_eq := H.step_eq, stage_eq := H.stage_eq, ym_mem := H.ym_mem, cm_mem := H.cm_mem,
    init := H.init, T := T, Rem := H.Rem }

/-- `Core` は「(T) のほかの欄」と「(T) の行」にちょうど分かれる（欄の落ち・足しが無い事）。 -/
theorem core_iff {c : Consts} {R : Run V} : Core c R ↔ CoreRest c R ∧ TRow c c.CT R :=
  ⟨fun H => ⟨CoreRest.of_core H, H.T⟩, fun ⟨H, T⟩ => Core.of_rest (c := c) H T⟩

/-- `SwRow` は `C_T` を読まない。 -/
theorem swRow_setT {c : Consts} {s : SwConsts} {R : Run V} (CT : ℝ) (S : SwRow c s R) :
    SwRow (setT c CT) s R :=
  ⟨S.layer_end, S.lemmaG, S.pairs⟩

/-! ## 3. (P) 近似 ⇒ (T)（三角不等式 1 回） -/

/-- **(P) 近似**（名前つきの仮定。6′ 行の「同じ `w_n` を読んだ物」「どちらも (R) の近似を満たす」を、窓の下でまとめた形）：
窓(M) の下で `n < M` に、共通に読む場 `w_n` と、視野 M の和の相手 `c^{(M)}_n`・視野 n の終わりの相手 `c^{(n)}_n` の差が
どちらも `C_a(X + 𝓔_n)` 以下。2 つの相手の差そのものの字は入っていないが、w が自由なので、強さは結論と定数 2 倍まで同じ。 -/
def Partner (c : Consts) (Ca : ℝ) (R : Run V) (w : ℕ → V) : Prop :=
  ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M,
    ‖R.c M n - w n‖ ≤ Ca * (R.X c.p + R.Ed n) ∧ ‖R.c n n - w n‖ ≤ Ca * (R.X c.p + R.Ed n)

omit [InnerProductSpace ℝ V] in
/-- 三角不等式：`‖a − b‖ ≤ ‖a − w‖ + ‖b − w‖`。 -/
theorem norm_sub_le_via (a b w : V) : ‖a - b‖ ≤ ‖a - w‖ + ‖b - w‖ := by
  have e : a - b = (a - w) - (b - w) := by abel
  rw [e]; exact norm_sub_le _ _

/-- **(T) は定理**：(P) 近似（定数 `C_a`）⇒ (T) の行（定数 `C_T = 2C_a`）。 -/
theorem T_of_partner {c : Consts} {Ca : ℝ} {R : Run V} {w : ℕ → V} (P : Partner c Ca R w) :
    TRow c (2 * Ca) R := by
  intro M hM win n hn
  obtain ⟨p1, p2⟩ := P M hM win n hn
  have t := norm_sub_le_via (R.c M n) (R.c n n) (w n)
  linarith

/-- **`Core` を、(T) を仮定に置かずに組む**：(T) のほかの欄＋(P) 近似 ⇒ `C_T = 2C_a` の `Core`。 -/
theorem Core.of_partner {c : Consts} {Ca : ℝ} {R : Run V} {w : ℕ → V} (H : CoreRest c R)
    (P : Partner c Ca R w) : Core (setT c (2 * Ca)) R :=
  Core.of_rest H (T_of_partner P)

/-! ## 4. (F) 6′ 行の右辺の形 ⇒ (P) -/

/-- 6′ 行の括弧の中の式：`h⁵ + τ² + h^{3/2}𝓔_n + h^{−1/2}S_n²`、`S_n = h⁴ + τ² + 𝓔_n`。 -/
noncomputable def fine (R : Run V) (n : ℕ) : ℝ :=
  R.h ^ 5 + R.τ ^ 2 + R.h ^ (3 / 2 : ℝ) * R.Ed n
    + R.h ^ (-(1 / 2) : ℝ) * (R.h ^ 4 + R.τ ^ 2 + R.Ed n) ^ 2

/-- **(F)**（名前つきの仮定。6′ 行の「どちらも (R) の近似を満たす」の、右辺を書いた形）：
窓(M) の下で `n < M` に、`w_n` と 2 つの相手の差がどちらも `C_a·fine_n` 以下。 -/
def PartnerFine (c : Consts) (Ca : ℝ) (R : Run V) (w : ℕ → V) : Prop :=
  ∀ M ≤ R.N, R.Win c.ε c.q M → ∀ n < M,
    ‖R.c M n - w n‖ ≤ Ca * fine R n ∧ ‖R.c n n - w n‖ ≤ Ca * fine R n

/-- (F) ⇒ 6′ 行の 1 つめの不等式 `‖c^{(M)}_n − c^{(n)}_n‖ ≤ 2C_a(h⁵ + τ² + h^{3/2}𝓔_n + h^{−1/2}S_n²)`。 -/
theorem diff_le_fine {c : Consts} {Ca : ℝ} {R : Run V} {w : ℕ → V} (P : PartnerFine c Ca R w)
    {M : ℕ} (hM : M ≤ R.N) (win : R.Win c.ε c.q M) {n : ℕ} (hn : n < M) :
    ‖R.c M n - R.c n n‖ ≤ 2 * Ca * fine R n := by
  obtain ⟨p1, p2⟩ := P M hM win n hn
  have t := norm_sub_le_via (R.c M n) (R.c n n) (w n)
  linarith

/-- **6′ 行の 2 つめの不等式の算数**（実数だけ）：`0 < h ≤ 1`、`0 ≤ τ ≤ c₂h²`、窓 `0 ≤ E ≤ εh^q`（`q ≥ 1/2`）、`h⁴ + τ² ≤ X` ⇒
`h⁵ + τ² + h^{3/2}E + h^{−1/2}(h⁴ + τ² + E)² ≤ (2 + c₂² + ε)(X + E)`。
窓は `h^{−1/2}E ≤ ε` の形で使う（`q ≥ 1/2` はここで要る：`q < 1/2` では `h^{−1/2}·εh^q` が `h → 0` で有界でない）。 -/
theorem fine_le_real {h τ E X c2 ε q : ℝ} (hh : 0 < h) (h1 : h ≤ 1) (τ0 : 0 ≤ τ)
    (hτ : τ ≤ c2 * h ^ 2) (E0 : 0 ≤ E) (hE : E ≤ ε * h ^ q) (hq : 1 / 2 ≤ q) (ε0 : 0 ≤ ε)
    (hX : h ^ 4 + τ ^ 2 ≤ X) :
    h ^ 5 + τ ^ 2 + h ^ (3 / 2 : ℝ) * E + h ^ (-(1 / 2) : ℝ) * (h ^ 4 + τ ^ 2 + E) ^ 2
      ≤ (2 + c2 ^ 2 + ε) * (X + E) := by
  obtain ⟨A, hA⟩ : ∃ A, A = h ^ (-(1 / 2) : ℝ) := ⟨_, rfl⟩
  obtain ⟨r, hr⟩ : ∃ r, r = h ^ (1 / 2 : ℝ) := ⟨_, rfl⟩
  have A0 : 0 < A := by rw [hA]; exact rpow_pos_of_pos hh _
  have r0 : 0 < r := by rw [hr]; exact rpow_pos_of_pos hh _
  have Ar : A * r = 1 := by
    rw [hA, hr, ← rpow_add hh]; norm_num
  have h4 : 0 ≤ h ^ 4 := by positivity
  -- `h⁴ ≤ h ≤ h^{1/2}`
  have hr1 : h ≤ r := by
    have := rpow_le_rpow_of_exponent_ge hh h1 (by norm_num : (1 / 2 : ℝ) ≤ 1)
    rwa [rpow_one, ← hr] at this
  have h4h : h ^ 4 ≤ h := by
    calc h ^ 4 ≤ h ^ 1 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
      _ = h := pow_one h
  have h4r : h ^ 4 ≤ r := h4h.trans hr1
  have hqr : h ^ q ≤ r := by
    rw [hr]; exact rpow_le_rpow_of_exponent_ge hh h1 hq
  -- `A·h⁴ ≤ 1`、`A·τ² ≤ c₂²`、`A·E ≤ ε`
  have Ah4 : A * h ^ 4 ≤ 1 := by
    calc A * h ^ 4 ≤ A * r := mul_le_mul_of_nonneg_left h4r A0.le
      _ = 1 := Ar
  have τ2 : τ ^ 2 ≤ c2 ^ 2 * h ^ 4 := by
    calc τ ^ 2 ≤ (c2 * h ^ 2) ^ 2 := pow_le_pow_left₀ τ0 hτ 2
      _ = _ := by ring
  have Aτ : A * τ ^ 2 ≤ c2 ^ 2 := by
    calc A * τ ^ 2 ≤ A * (c2 ^ 2 * h ^ 4) := mul_le_mul_of_nonneg_left τ2 A0.le
      _ = c2 ^ 2 * (A * h ^ 4) := by ring
      _ ≤ c2 ^ 2 * 1 := mul_le_mul_of_nonneg_left Ah4 (sq_nonneg _)
      _ = c2 ^ 2 := mul_one _
  have AE : A * E ≤ ε := by
    calc A * E ≤ A * (ε * h ^ q) := mul_le_mul_of_nonneg_left hE A0.le
      _ ≤ A * (ε * r) := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hqr ε0) A0.le
      _ = ε * (A * r) := by ring
      _ = ε := by rw [Ar, mul_one]
  have S0 : 0 ≤ h ^ 4 + τ ^ 2 + E := by positivity
  have AS : A * (h ^ 4 + τ ^ 2 + E) ≤ 1 + c2 ^ 2 + ε := by
    rw [mul_add, mul_add]; linarith
  have SX : h ^ 4 + τ ^ 2 + E ≤ X + E := by linarith
  have XE0 : 0 ≤ X + E := S0.trans SX
  have k0 : 0 ≤ 1 + c2 ^ 2 + ε := by positivity
  have last : A * (h ^ 4 + τ ^ 2 + E) ^ 2 ≤ (1 + c2 ^ 2 + ε) * (X + E) := by
    calc A * (h ^ 4 + τ ^ 2 + E) ^ 2 = A * (h ^ 4 + τ ^ 2 + E) * (h ^ 4 + τ ^ 2 + E) := by ring
      _ ≤ (1 + c2 ^ 2 + ε) * (h ^ 4 + τ ^ 2 + E) := mul_le_mul_of_nonneg_right AS S0
      _ ≤ (1 + c2 ^ 2 + ε) * (X + E) := mul_le_mul_of_nonneg_left SX k0
  -- `h⁵ ≤ h⁴`、`h^{3/2}E ≤ E`
  have h5 : h ^ 5 ≤ h ^ 4 := pow_le_pow_of_le_one hh.le h1 (by norm_num)
  have h32 : h ^ (3 / 2 : ℝ) ≤ 1 := rpow_le_one hh.le h1 (by norm_num)
  have hE2 : h ^ (3 / 2 : ℝ) * E ≤ E := by
    calc h ^ (3 / 2 : ℝ) * E ≤ 1 * E := mul_le_mul_of_nonneg_right h32 E0
      _ = E := one_mul E
  rw [← hA]
  have e : (2 + c2 ^ 2 + ε) * (X + E) = (X + E) + (1 + c2 ^ 2 + ε) * (X + E) := by ring
  rw [e]; linarith

/-- (T) のほかの欄と `p ≤ 4`・`h ≤ 1` から `h⁴ + τ² ≤ X`。 -/
theorem h4_le_X {c : Consts} {R : Run V} (H : CoreRest c R) (hp : c.p ≤ 4) (h1 : R.h ≤ 1) :
    R.h ^ 4 + R.τ ^ 2 ≤ R.X c.p := by
  have hh := H.h_pos
  have h4 : R.h ^ (4:ℝ) ≤ R.h ^ c.p := rpow_le_rpow_of_exponent_ge hh h1 hp
  have e4 : R.h ^ (4:ℝ) = R.h ^ 4 := by
    rw [← rpow_natCast R.h 4]; norm_num
  have := H.R_nonneg
  have := mul_nonneg (Real.sqrt_nonneg R.Nsw) (pow_nonneg hh.le 5)
  rw [e4] at h4
  unfold Run.X; linarith

/-- 帰納の列 `𝓔_n` は 0 以上（平方根）。 -/
theorem Ed_nonneg (R : Run V) (n : ℕ) : 0 ≤ R.Ed n := Real.sqrt_nonneg _

/-- **6′ 行の 2 つめの不等式**：窓(M) の下で `n < M` に `fine_n ≤ (2 + c₂² + ε)(X + 𝓔_n)`
（`h ≤ 1`・`p ≤ 4`・`q ≥ 1/2`・(S)）。 -/
theorem fine_le {c : Consts} (hc : (setT c 0).Valid) {R : Run V} (H : CoreRest c R) (hp : c.p ≤ 4)
    (hq : 1 / 2 ≤ c.q) (h1 : R.h ≤ 1) {M : ℕ} (win : R.Win c.ε c.q M) {n : ℕ} (hn : n < M) :
    fine R n ≤ (2 + c.c2 ^ 2 + c.ε) * (R.X c.p + R.Ed n) := by
  have c1 : 0 < c.c1 := hc.c1
  have ε0 : 0 < c.ε := hc.ε
  have τ0 : 0 ≤ R.τ := (mul_nonneg c1.le (sq_nonneg _)).trans H.S_lo
  exact fine_le_real H.h_pos h1 τ0 H.S_hi (Ed_nonneg R n) (win n hn) hq ε0.le (h4_le_X H hp h1)

/-- **(F) ⇒ (P)**：定数は `C_a(2 + c₂² + ε)`。帰納の定数 `K`・`h₀` は出ない（使うのは `h ≤ 1` と窓だけ）。 -/
theorem Partner.of_fine {c : Consts} (hc : (setT c 0).Valid) {Ca : ℝ} (hCa : 0 ≤ Ca) {R : Run V}
    {w : ℕ → V} (H : CoreRest c R) (hp : c.p ≤ 4) (hq : 1 / 2 ≤ c.q) (h1 : R.h ≤ 1)
    (P : PartnerFine c Ca R w) : Partner c (Ca * (2 + c.c2 ^ 2 + c.ε)) R w := by
  intro M hM win n hn
  obtain ⟨p1, p2⟩ := P M hM win n hn
  have f := mul_le_mul_of_nonneg_left (fine_le hc H hp hq h1 win hn) hCa
  rw [← mul_assoc] at f
  exact ⟨p1.trans f, p2.trans f⟩

/-- (F) の道の `C_T`：`2C_a(2 + c₂² + ε)`。定数だけの式（`K`・`h₀`・走りを読まない）。 -/
noncomputable def CTfine (c : Consts) (Ca : ℝ) : ℝ := 2 * (Ca * (2 + c.c2 ^ 2 + c.ε))

theorem CTfine_nonneg {c : Consts} (hc : (setT c 0).Valid) {Ca : ℝ} (hCa : 0 ≤ Ca) :
    0 ≤ CTfine c Ca := by
  have ε0 : 0 < c.ε := hc.ε
  unfold CTfine; positivity

/-- 窓の大きさが `ε ≤ 1` なら、(F) の道の `C_T` は `2C_a(3 + c₂²)` 以下（6′ 行の「窓 `h^{−1/2}𝓔_n ≤ 1` を使う」の形）。 -/
theorem CTfine_le {c : Consts} {Ca : ℝ} (hCa : 0 ≤ Ca) (hε : c.ε ≤ 1) :
    CTfine c Ca ≤ 2 * (Ca * (3 + c.c2 ^ 2)) := by
  unfold CTfine
  have : Ca * (2 + c.c2 ^ 2 + c.ε) ≤ Ca * (3 + c.c2 ^ 2) :=
    mul_le_mul_of_nonneg_left (by linarith) hCa
  linarith

/-- (T) のほかの欄＋(F) ＋ `h ≤ 1` ⇒ `C_T = 2C_a(2 + c₂² + ε)` の `Core`。 -/
theorem Core.of_fine {c : Consts} (hc : (setT c 0).Valid) {Ca : ℝ} (hCa : 0 ≤ Ca) {R : Run V}
    {w : ℕ → V} (H : CoreRest c R) (hp : c.p ≤ 4) (hq : 1 / 2 ≤ c.q) (h1 : R.h ≤ 1)
    (P : PartnerFine c Ca R w) : Core (setT c (CTfine c Ca)) R :=
  Core.of_partner H (Partner.of_fine hc hCa H hp hq h1 P)

/-! ## 5. `Core.T` を仮定に置かない系

文の順：定数 `c`（`C_T` の欄は読まない：`(setT c 0).Valid`）・`C_a` の全称 → **`C_T` の存在**（値つき）→ `K`・`K_D`・`h₀` の存在 →
空間・走り・`w` の全称。`C_T` は `K`・`h₀` より先に決まる。 -/

/-- **収束の鎖（(J) の行つき）**：`Core.T` の代わりに (P) 近似。 -/
theorem convergence_partner (c : Consts) (hc : (setT c 0).Valid) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * Ca ∧ ∃ K KD h0 : ℝ, 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (w : ℕ → V),
      CoreRest c R → Partner c Ca R w → JRow c R → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * R.X c.p)
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * R.X c.p ^ 2 := by
  refine ⟨2 * Ca, rfl, ?_⟩
  obtain ⟨K, KD, h0, h0p, all⟩ := convergence (setT c (2 * Ca)) (setT_valid hc (by positivity))
  exact ⟨K, KD, h0, h0p, fun V _ _ R w H P J hh => all V R (Core.of_partner H P) J hh⟩

/-- **1 本の定理（`N_替` の形）**：`Core.T` の代わりに (P) 近似。数え `N_替 ≤ C_c h^{−κ}`（κ ≥ 2）⇒ `h^{5−κ/2}`。 -/
theorem convergence_count_partner (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4) (s : SwConsts)
    (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cc : ℝ) (hCc : 0 ≤ Cc)
    (κ pb : ℝ) (hκ : 2 ≤ κ) (hpb : pb = 5 - κ / 2) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * Ca ∧ ∃ K KD h0 : ℝ, 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (w : ℕ → V),
      CoreRest c R → Partner c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ pb + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ pb + R.τ ^ 2 + R.R) ^ 2 := by
  refine ⟨2 * Ca, rfl, ?_⟩
  obtain ⟨K, KD, h0, h0p, all⟩ := convergence_count (setT c (2 * Ca))
    (setT_valid hc (by positivity)) hp s hs hJF hJM Cc hCc κ pb hκ hpb
  exact ⟨K, KD, h0, h0p, fun V _ _ R w H P S hN hh =>
    all V R (Core.of_partner H P) (swRow_setT _ S) hN hh⟩

/-- **系 1：`N_替 ≤ C_c h^{−2}` ⇒ 4 次**（`convergence_count_E2` の、`Core.T` を仮定に置かない形）。
`max_n 𝓔_n ≤ K(h⁴ + τ² + R)`。仮定 `N_替 ≤ C_c h^{−2}` は (E2) の帰結（187 の 5.2 節。紙。
`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る）。 -/
theorem convergence_count_E2_partner (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4)
    (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cc : ℝ)
    (hCc : 0 ≤ Cc) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * Ca ∧ ∃ K KD h0 : ℝ, 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (w : ℕ → V),
      CoreRest c R → Partner c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R) ^ 2 :=
  convergence_count_partner c hc hp s hs hJF hJM Cc hCc 2 4 (le_refl _) (by norm_num) Ca hCa

/-- **系 2：(E2) なし（`N_替 ≤ C h^{−3}`。窓の下の文で、橋 `core_of_win_noE2` を通して実の総数で当てる）⇒ 3.5 次**（`convergence_count_noE2` の、`Core.T` を仮定に置かない形）。 -/
theorem convergence_count_noE2_partner (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4)
    (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cc : ℝ)
    (hCc : 0 ≤ Cc) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * Ca ∧ ∃ K KD h0 : ℝ, 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (w : ℕ → V),
      CoreRest c R → Partner c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R) ^ 2 :=
  convergence_count_partner c hc hp s hs hJF hJM Cc hCc 3 (7 / 2) (by norm_num) (by norm_num) Ca hCa

/-- **(F) の道の 1 本の定理**：`Core.T` の代わりに、6′ 行の右辺の形 (F)。`C_T = 2C_a(2 + c₂² + ε)` が先に決まり、
`K`・`K_D`・`h₀` はその後（`h₀ ≤ 1` に取る：(F) ⇒ (P) が `h ≤ 1` を使う）。窓の冪は `q ≥ 1/2`。 -/
theorem convergence_count_fine (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4) (hq : 1 / 2 ≤ c.q)
    (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cc : ℝ)
    (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ) (hpb : pb = 5 - κ / 2) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * (Ca * (2 + c.c2 ^ 2 + c.ε)) ∧ ∃ K KD h0 : ℝ, 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (w : ℕ → V),
      CoreRest c R → PartnerFine c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ pb + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ pb + R.τ ^ 2 + R.R) ^ 2 := by
  refine ⟨CTfine c Ca, rfl, ?_⟩
  obtain ⟨K, KD, h0, h0p, all⟩ := convergence_count (setT c (CTfine c Ca))
    (setT_valid hc (CTfine_nonneg hc hCa)) hp s hs hJF hJM Cc hCc κ pb hκ hpb
  refine ⟨K, KD, min h0 1, lt_min h0p one_pos, fun V _ _ R w H P S hN hh => ?_⟩
  have h1 : R.h ≤ 1 := hh.trans (min_le_right _ _)
  exact all V R (Core.of_fine hc hCa H (by rw [hp]) hq h1 P) (swRow_setT _ S) hN
    (hh.trans (min_le_left _ _))

/-- **(F) の道の系 1：`N_替 ≤ C_c h^{−2}` ⇒ 4 次**。 -/
theorem convergence_count_E2_fine (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4)
    (hq : 1 / 2 ≤ c.q) (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF)
    (hJM : s.PM ≤ c.JM) (Cc : ℝ) (hCc : 0 ≤ Cc) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * (Ca * (2 + c.c2 ^ 2 + c.ε)) ∧ ∃ K KD h0 : ℝ, 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (w : ℕ → V),
      CoreRest c R → PartnerFine c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) →
      R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R) ^ 2 :=
  convergence_count_fine c hc hp hq s hs hJF hJM Cc hCc 2 4 (le_refl _) (by norm_num) Ca hCa

/-- **(F) の道の系 2：(E2) なし（`N_替 ≤ C h^{−3}`。数えは橋 `core_of_win_noE2` を通して実の総数で当てる）⇒ 3.5 次**。 -/
theorem convergence_count_noE2_fine (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4)
    (hq : 1 / 2 ≤ c.q) (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF)
    (hJM : s.PM ≤ c.JM) (Cc : ℝ) (hCc : 0 ≤ Cc) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * (Ca * (2 + c.c2 ^ 2 + c.ε)) ∧ ∃ K KD h0 : ℝ, 0 < h0 ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V) (w : ℕ → V),
      CoreRest c R → PartnerFine c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) →
      R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R))
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * (R.h ^ (7 / 2 : ℝ) + R.τ ^ 2 + R.R) ^ 2 :=
  convergence_count_fine c hc hp hq s hs hJF hJM Cc hCc 3 (7 / 2) (by norm_num) (by norm_num) Ca hCa

/-! ## 5b. 段 1（局所の収支の整合）へのつなぎも、`Core.T` を仮定に置かずに -/

/-- `Link` は `C_T` を読まない。 -/
theorem link_setT {ι : Type*} {c : Consts} {l : LinkConsts} {pb : ℝ} {R : Run V}
    {Rb : BudgetChain.Run ι} (CT : ℝ) (L : Link c l pb R Rb) : Link (setT c CT) l pb R Rb :=
  ⟨L.h, L.τ, L.N, L.p, L.Korn, L.stageL2, L.endL2⟩

/-- **段 1 と段 2 をつないだ 1 本の定理・丸めの和の仮定つき（`LocalAll`・`LocalMax` の欄 (Z3)）**（`crest_budget` の、`Core.T` を仮定に置かない形。
丸めの項を右辺に残した主な文は `ConvergenceChain.crest_budget_Ω`〔`Core.T` は仮定のまま〕）：`Core.T` の代わりに (P) 近似。
全部の箱 `F ≤ C h^q`、最大の箱 `|Q_e| ≤ C h^{q−1/2}`、`p_b = 5 − κ/2`、`q` ＝曲線の誤差の入力 (N3) の次数（`crest_budget` の注）。
帯の箱は入れない。最大の箱は (Z2) の最大の列を仮定した読み。 -/
theorem crest_budget_partner (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4) (s : SwConsts)
    (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ)
    (hκ : 2 ≤ κ) (hpb : pb = 5 - κ / 2) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * Ca ∧ ∃ C h0 : ℝ, 0 < h0 ∧
      ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
        (R : Run V) (Rb : BudgetChain.Run ι) (w : ℕ → V),
      CoreRest c R → Partner c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) →
      R.R ≤ l.cR * R.h ^ pb → Link c l pb R Rb → R.h ≤ h0 →
        (LocalAll cb Rb → Rb.F ≤ C * R.h ^ Rb.q)
        ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ (Rb.q - 1 / 2)) := by
  refine ⟨2 * Ca, rfl, ?_⟩
  obtain ⟨C, h0, h0p, all⟩ := crest_budget (setT c (2 * Ca)) (setT_valid hc (by positivity)) hp s hs
    hJF hJM l hl cb hcb Cc hCc κ pb hκ hpb
  exact ⟨C, h0, h0p, fun V ι _ _ _ R Rb w H P S hN hR L hh =>
    all V ι R Rb (Core.of_partner H P) (swRow_setT _ S) hN hR (link_setT _ L) hh⟩

/-- 系・丸めの和の仮定つき（欄 (Z3)）：`N_替 ≤ C_c h^{−2}` ⇒ 全部の箱 `F ≤ C h³`（`q = 3`：今の仮定）・`F ≤ C h^{3.5}`（`q = 3.5`：証明の無い仮定 (β₂) の下、Issue #892）。
最大の箱は (Z2) の最大の列を仮定した読み（`crest_budget_E2` の形）。 -/
theorem crest_budget_E2_partner (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4) (s : SwConsts)
    (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts)
    (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (Ca : ℝ)
    (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * Ca ∧ ∃ C h0 : ℝ, 0 < h0 ∧
      ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
        (R : Run V) (Rb : BudgetChain.Run ι) (w : ℕ → V),
      CoreRest c R → Partner c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(2:ℝ)) →
      R.R ≤ l.cR * R.h ^ (4:ℝ) → Link c l 4 R Rb → R.h ≤ h0 →
        (LocalAll cb Rb → (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ))
          ∧ (Rb.q = 7 / 2 → Rb.F ≤ C * R.h ^ (7 / 2 : ℝ)))
        ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ))
          ∧ (Rb.q = 7 / 2 → |Rb.Q e| ≤ C * R.h ^ (3:ℝ))) := by
  refine ⟨2 * Ca, rfl, ?_⟩
  obtain ⟨C, h0, h0p, all⟩ := crest_budget_E2 (setT c (2 * Ca)) (setT_valid hc (by positivity)) hp s
    hs hJF hJM l hl cb hcb Cc hCc
  exact ⟨C, h0, h0p, fun V ι _ _ _ R Rb w H P S hN hR L hh =>
    all V ι R Rb (Core.of_partner H P) (swRow_setT _ S) hN hR (link_setT _ L) hh⟩

/-- 系・丸めの和の仮定つき（欄 (Z3)）：(E2) なしの数え（`N_替 ≤ C h^{−3}`。橋 `core_of_win_noE2` を通して実の総数で当てる）⇒ 全部の箱 `F ≤ C h^{2.5}`（`q = 2.5`：今の仮定）・`F ≤ C h³`（`q = 3`：(β₂) の下）。
最大の箱は (Z2) の最大の列を仮定した読み（`crest_budget_noE2` の形）。 -/
theorem crest_budget_noE2_partner (c : Consts) (hc : (setT c 0).Valid) (hp : c.p = 4)
    (s : SwConsts) (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM)
    (l : LinkConsts) (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ)
    (hCc : 0 ≤ Cc) (Ca : ℝ) (hCa : 0 ≤ Ca) :
    ∃ CT : ℝ, CT = 2 * Ca ∧ ∃ C h0 : ℝ, 0 < h0 ∧
      ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [Fintype ι]
        (R : Run V) (Rb : BudgetChain.Run ι) (w : ℕ → V),
      CoreRest c R → Partner c Ca R w → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-(3:ℝ)) →
      R.R ≤ l.cR * R.h ^ (7 / 2 : ℝ) → Link c l (7 / 2) R Rb → R.h ≤ h0 →
        (LocalAll cb Rb → (Rb.q = 5 / 2 → Rb.F ≤ C * R.h ^ (5 / 2 : ℝ))
          ∧ (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ)))
        ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 5 / 2 → |Rb.Q e| ≤ C * R.h ^ (2:ℝ))
          ∧ (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ))) := by
  refine ⟨2 * Ca, rfl, ?_⟩
  obtain ⟨C, h0, h0p, all⟩ := crest_budget_noE2 (setT c (2 * Ca)) (setT_valid hc (by positivity)) hp
    s hs hJF hJM l hl cb hcb Cc hCc
  exact ⟨C, h0, h0p, fun V ι _ _ _ R Rb w H P S hN hR L hh =>
    all V ι R Rb (Core.of_partner H P) (swRow_setT _ S) hN hR (link_setT _ L) hh⟩

/-! ## 6. 空でない事

2 つの例。(a) `ConvergenceChain` の例の走り（誤差も散逸も正。相手は視野に依らず 0）：`w = 0`・`C_a = 0` で (P)・(F) が成る
（自明な側）。(b) **相手が視野ごとに本当に違う**走り（`c^{(M)}_n = M·δ`、`w = 0`）：(P) が `C_a > 0` を本当に使い、
(T) の左辺 `‖c^{(M)}_n − c^{(n)}_n‖ = (M − n)δ` が正。(b) は (P) と (T) の行だけの例で、`Core` のほかの欄は見ない。 -/

/-- (a) `ConvergenceChain` の例の走りは、(T) のほかの欄と、(P)・(F)（`w = 0`、`C_a = 0`）を満たす。 -/
theorem ex_rest {h p : ℝ} {N : ℕ} (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) :
    CoreRest (exConsts p) (exRun h p N) ∧ Partner (exConsts p) 0 (exRun h p N) (fun _ => 0)
      ∧ PartnerFine (exConsts p) 0 (exRun h p N) (fun _ => 0) := by
  refine ⟨CoreRest.of_core (ex_core hh h1 hN), fun M _ _ n _ => ?_, fun M _ _ n _ => ?_⟩
  · have e : ∀ M, (exRun h p N).c M n - (0:ℝ) = 0 := fun M => by
      show (0:ℝ) - 0 = 0
      simp
    rw [e M, e n]; simp
  · have e : ∀ M, (exRun h p N).c M n - (0:ℝ) = 0 := fun M => by
      show (0:ℝ) - 0 = 0
      simp
    rw [e M, e n]; simp

/-- (b) の走り：相手だけを `c^{(M)}_n = M·δ` に替えた物（`V = ℝ`）。 -/
noncomputable def exRunT (h δ : ℝ) (N : ℕ) : Run ℝ :=
  { exRun h 4 N with c := fun M _ => (M:ℝ) * δ }

/-- **空でない事（まとめ）**：
(a) `Core.T` を仮定に置かない系 `convergence_count_E2_partner` の仮定（`CoreRest`・(P)・(F)・`SwRow`・数え・`h ≤ h₀`）を全部満たし、
誤差がどの時刻でも正の走りが在る。
(b) (P) を `C_a = 1` で満たし、2 つの相手が本当に違う（`‖c^{(2)}_1 − c^{(1)}_1‖ > 0`）走りが在る。 -/
theorem nonvacuous :
    (∃ (h : ℝ) (N : ℕ) (R : Run ℝ) (w : ℕ → ℝ), 0 < h ∧ 0 < N ∧ R.N = N ∧ R.h = h
      ∧ ((setT (exConsts 4) 0).Valid ∧ R.h ≤ (setT (exConsts 4) (2 * 0)).h0)
      ∧ CoreRest (exConsts 4) R ∧ Partner (exConsts 4) 0 R w ∧ PartnerFine (exConsts 4) 0 R w
      ∧ SwRow (exConsts 4) ⟨0, 0, 0, 0⟩ R ∧ R.Nsw ≤ 0 * R.h ^ (-(2:ℝ)) ∧ (∀ n, 0 < R.Ed n))
    ∧ (∃ (R : Run ℝ) (w : ℕ → ℝ), 2 ≤ R.N ∧ Partner (exConsts 4) 1 R w
      ∧ 0 < ‖R.c 2 1 - R.c 1 1‖) := by
  constructor
  · have va := exConsts_valid (p := 4) (by norm_num)
    have vb : (setT (exConsts 4) (2 * 0)).Valid := setT_valid (valid_setT_zero va) (by norm_num)
    obtain ⟨h, hh⟩ : ∃ h, h = (setT (exConsts 4) (2 * 0)).h0 := ⟨_, rfl⟩
    have hpos : 0 < h := by rw [hh]; exact Consts.h0_pos vb
    have h1 : h ≤ 1 := by rw [hh]; exact Consts.h0_le_one
    have h2 : 0 < h ^ 2 := pow_pos hpos 2
    have hN : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 := by
      have := Nat.floor_le (div_nonneg zero_le_one h2.le : (0:ℝ) ≤ 1 / h ^ 2)
      calc ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 / h ^ 2 * h ^ 2 :=
            mul_le_mul_of_nonneg_right this h2.le
        _ = 1 := by field_simp
    have h21 : h ^ 2 ≤ 1 := pow_le_one₀ hpos.le h1
    have Np : 0 < ⌊1 / h ^ 2⌋₊ := Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; linarith)
    obtain ⟨r, P, F⟩ := ex_rest (p := 4) hpos h1 hN
    refine ⟨h, ⌊1 / h ^ 2⌋₊, exRun h 4 _, fun _ => 0, hpos, Np, rfl, rfl,
      ⟨valid_setT_zero va, hh.le⟩, r, P, F, ex_SwRow, ?_, fun n => ?_⟩
    · show (0:ℝ) ≤ 0 * h ^ (-(2:ℝ))
      simp
    · rw [ex_Ed hpos h1]; exact ex_Y_pos hpos h1 n
  · -- `h = 1`、`δ = 1/2`、`N = 2`：`X ≥ h^4 = 1`、`‖c^{(M)}_n − 0‖ = M/2 ≤ 1 ≤ X + 𝓔_n`（`M ≤ 2`）
    refine ⟨exRunT 1 (1 / 2) 2, fun _ => 0, le_refl _, fun M hM _ n hn => ?_, ?_⟩
    · have hM2 : (M:ℝ) ≤ 2 := by
        have : M ≤ 2 := hM
        exact_mod_cast this
      have hn2 : (n:ℝ) ≤ 2 := by
        have : n ≤ 2 := hn.le.trans hM
        exact_mod_cast this
      have M0 : (0:ℝ) ≤ M := Nat.cast_nonneg M
      have n0 : (0:ℝ) ≤ n := Nat.cast_nonneg n
      have X1 : (1:ℝ) ≤ (exRunT 1 (1 / 2) 2).X (exConsts 4).p := by
        show (1:ℝ) ≤ (1:ℝ) ^ (4:ℝ) + ((1:ℝ) ^ 2) ^ 2 + 0 + √0 * (1:ℝ) ^ 5
        simp
      have E0 := Ed_nonneg (exRunT 1 (1 / 2) 2) n
      have cM : ∀ k : ℕ, (k:ℝ) ≤ 2 → ‖(exRunT 1 (1 / 2) 2).c k n - (0:ℝ)‖ ≤ 1 := fun k hk => by
        show ‖(k:ℝ) * (1 / 2) - 0‖ ≤ 1
        rw [sub_zero, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        linarith
      exact ⟨by linarith [cM M hM2], by linarith [cM n hn2]⟩
    · show 0 < ‖((2:ℕ):ℝ) * (1 / 2) - ((1:ℕ):ℝ) * (1 / 2)‖
      norm_num

end CrestFormal.HorizonPartner

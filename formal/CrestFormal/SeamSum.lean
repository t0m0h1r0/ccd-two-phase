import Mathlib

/-! 研究 #1297（#985 の段 2〜5。継ぎ目の足しから、有限時間のエネルギーの上界への**推論の鎖**）。
#1249（結びの外れ z が 0 でない時）の側は `SeamSumZ.lean`。

**Lean が確かめるのは、歩ごとの不等式を足す所（数列の不等式）だけ**。紙（`design/checks/985_ippon.md` の 3 節）との対応：

| 紙の文 | ここ |
| --- | --- |
| 段 2 (A) `H_k + ΣΦ = H_0 + Σ(P + d + s_{n+1} − α_n)` | `sum_A` |
| 段 2 (B)（A を固定） | `sum_B`（`Σ\|s\|` から読む形は `B_of_abs`） |
| 段 2 (C) `H_k + γδ̄ ≤ e^{Σb⁺}[H_0 + γδ̄ + Σ(P⁺ + (d − Φ − α)⁺)]` | `sum_C`・`sum_C_ratio`（`b⁺ = max(s/E⁻, 0)`） |
| 段 4 `Σθ³ ≤ Cκ_τ²M₊D_段` | `stage4`・`cube_A` |
| 段 4 の系 `I_η ≤ C`（冪 `h⁰`・`h^{10/87}`・`h^{20/87}`） | `Ieta_pow`・`Ieta_le` |
| 段 5 (i) | `e_sum`・`Sa_le` |
| 段 5 (ii) | `seamA_sum`・`seamA_mid` |
| 段 5 の真ん中の項、①・①′ | `mid_one`・`mid_two` |
| (ii) を (B) に入れた 1 本 | **`energyA_one`**（①）・**`energyA_two`**（①′） |
| (i) と計 9 を (C) に入れた 1 本 | **`energyA_C`**・**`energyA_C_half`** |

番号のずれ：`e n`・`g n`・`θ n`・`ϑ n`（`vt n`）は歩 `n` の量、`s`・`b⁺`・`E^±` は継ぎ目 `n + 1` の量。

**限り**：1 歩の上界（紙の段 3：`SeamA.row`・`he`）、写像の正則、求積、逆不等式、補間（`StageA.sup3` は、紙の
`sup ≤ Ch^{−1/3}‖·‖_{L⁶}` と L⁶ の補間を 1 つにした形）、`M₊`・`D_段`・`Σg_n` の有界は、どれも引数。
実装（CREST）がそれを満たすとは言わない。格子に依らない無条件の上界ではない。定数の値は無い。
**紙の字に無い置き**：`h ≤ 1`（`Base.h_le`。`I_η` の h の冪を 1 以下に読む所だけ。`Ieta_pow` では使わない）。
`energyA_C_half` の `hgap` の分母（`E⁺`）は書き手の読み。引数の全部は `design/checks/1297_hyou.md`。
結論の定数は、`Consts` の欄と `C₁`・`C₂`・`C_Θ`・`D_端`・`C_g` だけの式で、`h`・`τ`・`N`・数列に依らない。 -/

namespace CrestFormal.SeamSum

open Finset Real

noncomputable section

/-! ## 1. 段 2：歩の和 -/

/-- `α_n = 2γ√π(√A_{n+1} − √A_n)`。 -/
def alpha (γ : ℝ) (A : ℕ → ℝ) (n : ℕ) : ℝ := 2 * γ * √π * (√(A (n + 1)) - √(A n))

/-- `H_n = E⁺_n + γ(L_n − 2√(πA_n))`。 -/
def H (γ : ℝ) (Ep L A : ℕ → ℝ) (n : ℕ) : ℝ := Ep n + γ * (L n - 2 * √(π * A n))

/-- 継ぎ目の足し `s_n = E⁺_n − E⁻_n`。 -/
def seam (Ep Em : ℕ → ℝ) (n : ℕ) : ℝ := Ep n - Em n

/-- `p_n = P_n⁺ + (d_n − Φ_n − α_n)⁺`。 -/
def pn (γ : ℝ) (A Φ P d : ℕ → ℝ) (n : ℕ) : ℝ := max (P n) 0 + max (d n - Φ n - alpha γ A n) 0

theorem pn_nonneg (γ : ℝ) (A Φ P d : ℕ → ℝ) (n : ℕ) : 0 ≤ pn γ A Φ P d n := by
  unfold pn
  exact add_nonneg (le_max_right _ _) (le_max_right _ _)

theorem sqrt_pi_mul (x : ℝ) : √(π * x) = √π * √x := Real.sqrt_mul Real.pi_pos.le x

/-- 1 歩：`H_{n+1} + Φ_n = H_n + (P_n + d_n + s_{n+1} − α_n)`。 -/
theorem H_succ {γ : ℝ} {Ep Em L A Φ P d : ℕ → ℝ} {n : ℕ}
    (step : Em (n + 1) + γ * L (n + 1) + Φ n = Ep n + γ * L n + P n + d n) :
    H γ Ep L A (n + 1) + Φ n
      = H γ Ep L A n + (P n + d n + seam Ep Em (n + 1) - alpha γ A n) := by
  simp only [H, seam, alpha, sqrt_pi_mul]
  linear_combination step

/-- **(A)** `H_k + Σ_{n<k}Φ_n = H_0 + Σ_{n<k}(P_n + d_n + s_{n+1} − α_n)`。 -/
theorem sum_A {γ : ℝ} {Ep Em L A Φ P d : ℕ → ℝ} (k : ℕ)
    (step : ∀ n < k, Em (n + 1) + γ * L (n + 1) + Φ n = Ep n + γ * L n + P n + d n) :
    H γ Ep L A k + ∑ n ∈ range k, Φ n
      = H γ Ep L A 0 + ∑ n ∈ range k, (P n + d n + seam Ep Em (n + 1) - alpha γ A n) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h1 := ih (fun n hn => step n (by omega))
    have h2 := H_succ (A := A) (step k (by omega))
    rw [sum_range_succ, sum_range_succ]
    linarith

/-- **(B)** A を固定し、`d_n ≤ K_n`・`Σs⁺ ≤ S⁺` なら `H_k + ΣΦ_n ≤ H_0 + Σ(P_n⁺ + K_n) + S⁺`。 -/
theorem sum_B {γ Sp : ℝ} {Ep Em L A Φ P d K : ℕ → ℝ} (k : ℕ)
    (step : ∀ n < k, Em (n + 1) + γ * L (n + 1) + Φ n = Ep n + γ * L n + P n + d n)
    (hA : ∀ n ≤ k, A n = A 0) (hd : ∀ n < k, d n ≤ K n)
    (hS : ∑ n ∈ range k, max (seam Ep Em (n + 1)) 0 ≤ Sp) :
    H γ Ep L A k + ∑ n ∈ range k, Φ n
      ≤ H γ Ep L A 0 + ∑ n ∈ range k, (max (P n) 0 + K n) + Sp := by
  have h1 : ∑ n ∈ range k, (P n + d n + seam Ep Em (n + 1) - alpha γ A n)
      ≤ ∑ n ∈ range k, ((max (P n) 0 + K n) + max (seam Ep Em (n + 1)) 0) := by
    refine sum_le_sum fun n hn => ?_
    have hn' := mem_range.mp hn
    have a0 : alpha γ A n = 0 := by
      unfold alpha
      rw [hA (n + 1) (by omega), hA n (by omega), sub_self, mul_zero]
    have m1 := le_max_left (P n) 0
    have m2 := le_max_left (seam Ep Em (n + 1)) 0
    have m3 := hd n hn'
    rw [a0]
    linarith
  rw [sum_add_distrib] at h1
  rw [sum_A k step]
  linarith

/-- 歩の離散 Gronwall（`1 + x ≤ e^x`）。`W n` は継ぎ目の前の量。 -/
theorem gronwall_exp (G W p b : ℕ → ℝ) (k : ℕ) (hp : ∀ n < k, 0 ≤ p n) (hb : ∀ n < k, 0 ≤ b n)
    (hW : ∀ n < k, 0 ≤ W n) (hG : ∀ n < k, G (n + 1) ≤ (1 + b n) * W n)
    (hWG : ∀ n < k, W n ≤ G n + p n) :
    G k ≤ Real.exp (∑ n ∈ range k, b n) * (G 0 + ∑ n ∈ range k, p n) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h0 := ih (fun n hn => hp n (by omega)) (fun n hn => hb n (by omega))
      (fun n hn => hW n (by omega)) (fun n hn => hG n (by omega)) (fun n hn => hWG n (by omega))
    have kk : k < k + 1 := by omega
    have e1 : 1 + b k ≤ Real.exp (b k) := by
      have := Real.add_one_le_exp (b k)
      linarith
    have S0 : 0 ≤ ∑ n ∈ range k, b n := sum_nonneg fun n hn => hb n (by
      have := mem_range.mp hn
      omega)
    have pk : p k ≤ Real.exp (∑ n ∈ range k, b n) * p k :=
      le_mul_of_one_le_left (hp k kk) (Real.one_le_exp S0)
    have e2 := hWG k kk
    have eb := (Real.exp_pos (b k)).le
    rw [sum_range_succ, sum_range_succ, Real.exp_add]
    calc G (k + 1) ≤ (1 + b k) * W k := hG k kk
      _ ≤ Real.exp (b k) * W k := mul_le_mul_of_nonneg_right e1 (hW k kk)
      _ ≤ Real.exp (b k) * (Real.exp (∑ n ∈ range k, b n) * (G 0 + ∑ n ∈ range k, p n)
            + Real.exp (∑ n ∈ range k, b n) * p k) :=
          mul_le_mul_of_nonneg_left (by linarith) eb
      _ = Real.exp (∑ n ∈ range k, b n) * Real.exp (b k)
            * (G 0 + (∑ n ∈ range k, p n + p k)) := by ring

/-- 歩の中：`E⁻_{n+1} + γ(L_{n+1} − 2√(πA_{n+1}) + δ̄) ≤ H_n + γδ̄ + p_n`。 -/
theorem carry {γ δ : ℝ} {Ep Em L A Φ P d : ℕ → ℝ} {n : ℕ}
    (step : Em (n + 1) + γ * L (n + 1) + Φ n = Ep n + γ * L n + P n + d n) :
    Em (n + 1) + γ * (L (n + 1) - 2 * √(π * A (n + 1)) + δ)
      ≤ H γ Ep L A n + γ * δ + pn γ A Φ P d n := by
  have e : alpha γ A n = 2 * γ * √(π * A (n + 1)) - 2 * γ * √(π * A n) := by
    simp only [alpha, sqrt_pi_mul]
    ring
  have m1 := le_max_left (P n) 0
  have m2 := le_max_left (d n - Φ n - alpha γ A n) 0
  unfold H pn
  linarith

/-- **(C)** `L_n ≥ 2√(πA_n) − δ̄`・`E⁺_{n+1} ≤ (1 + b⁺_{n+1})E⁻_{n+1}` なら
`H_k + γδ̄ ≤ exp(Σ_{n<k}b⁺_{n+1})·[H_0 + γδ̄ + Σ_{n<k}(P_n⁺ + (d_n − Φ_n − α_n)⁺)]`。A は動いてよい。 -/
theorem sum_C {γ δ : ℝ} {Ep Em L A Φ P d : ℕ → ℝ} (bp : ℕ → ℝ) (k : ℕ) (hγ : 0 ≤ γ)
    (step : ∀ n < k, Em (n + 1) + γ * L (n + 1) + Φ n = Ep n + γ * L n + P n + d n)
    (hL : ∀ n < k, 2 * √(π * A (n + 1)) - δ ≤ L (n + 1)) (hEm : ∀ n < k, 0 ≤ Em (n + 1))
    (hb : ∀ n < k, 0 ≤ bp (n + 1))
    (hE : ∀ n < k, Ep (n + 1) ≤ (1 + bp (n + 1)) * Em (n + 1)) :
    H γ Ep L A k + γ * δ ≤ Real.exp (∑ n ∈ range k, bp (n + 1))
      * (H γ Ep L A 0 + γ * δ + ∑ n ∈ range k, pn γ A Φ P d n) := by
  have R0 : ∀ n < k, 0 ≤ γ * (L (n + 1) - 2 * √(π * A (n + 1)) + δ) := fun n hn =>
    mul_nonneg hγ (by linarith [hL n hn])
  have hG : ∀ n < k, H γ Ep L A (n + 1) + γ * δ
      ≤ (1 + bp (n + 1)) * (Em (n + 1) + γ * (L (n + 1) - 2 * √(π * A (n + 1)) + δ)) := by
    intro n hn
    have r1 := mul_nonneg (hb n hn) (R0 n hn)
    have e := hE n hn
    unfold H
    linarith
  exact gronwall_exp (fun n => H γ Ep L A n + γ * δ)
    (fun n => Em (n + 1) + γ * (L (n + 1) - 2 * √(π * A (n + 1)) + δ))
    (fun n => pn γ A Φ P d n) (fun n => bp (n + 1)) k (fun n _ => pn_nonneg γ A Φ P d n) hb
    (fun n hn => add_nonneg (hEm n hn) (R0 n hn)) hG (fun n hn => carry (A := A) (δ := δ) (step n hn))

/-- (C) の、`b⁺_n = max(s_n/E⁻_n, 0)` を定義どおりに置いた形（`E⁻_{n+1} > 0`）。指数は紙の `S_比`。 -/
theorem sum_C_ratio {γ δ : ℝ} {Ep Em L A Φ P d : ℕ → ℝ} (k : ℕ) (hγ : 0 ≤ γ)
    (step : ∀ n < k, Em (n + 1) + γ * L (n + 1) + Φ n = Ep n + γ * L n + P n + d n)
    (hL : ∀ n < k, 2 * √(π * A (n + 1)) - δ ≤ L (n + 1)) (hEm : ∀ n < k, 0 < Em (n + 1)) :
    H γ Ep L A k + γ * δ
      ≤ Real.exp (∑ n ∈ range k, max (seam Ep Em (n + 1) / Em (n + 1)) 0)
        * (H γ Ep L A 0 + γ * δ + ∑ n ∈ range k, pn γ A Φ P d n) := by
  have hE : ∀ n < k, Ep (n + 1)
      ≤ (1 + max (seam Ep Em (n + 1) / Em (n + 1)) 0) * Em (n + 1) := by
    intro n hn
    have e : seam Ep Em (n + 1) / Em (n + 1) * Em (n + 1) = seam Ep Em (n + 1) :=
      div_mul_cancel₀ _ (hEm n hn).ne'
    have m := mul_le_mul_of_nonneg_right
      (le_max_left (seam Ep Em (n + 1) / Em (n + 1)) 0) (hEm n hn).le
    rw [e] at m
    have s : seam Ep Em (n + 1) = Ep (n + 1) - Em (n + 1) := rfl
    have t : (1 + max (seam Ep Em (n + 1) / Em (n + 1)) 0) * Em (n + 1)
        = Em (n + 1) + max (seam Ep Em (n + 1) / Em (n + 1)) 0 * Em (n + 1) := by ring
    rw [t]
    linarith
  exact sum_C (fun n => max (seam Ep Em n / Em n) 0) k hγ step hL (fun n hn => (hEm n hn).le)
    (fun n _ => le_max_right _ _) hE

/-- 計 9 の使い方：`0 ≤ x ≤ ½`・`E⁺ − E⁻ ≤ xE⁺` なら `E⁺ ≤ (1 + 2x)E⁻`。 -/
theorem ratio_of_half {Ep Em x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1 / 2) (h : Ep - Em ≤ x * Ep)
    (hEm : 0 ≤ Em) : Ep ≤ (1 + 2 * x) * Em := by
  have x1 : 0 ≤ 1 + 2 * x := by linarith
  rcases le_total 0 Ep with hp | hp
  · have a : (1 + 2 * x) * (Ep - x * Ep) ≤ (1 + 2 * x) * Em :=
      mul_le_mul_of_nonneg_left (by linarith) x1
    have b : 0 ≤ x * (1 - 2 * x) * Ep := mul_nonneg (mul_nonneg h0 (by linarith)) hp
    have e : (1 + 2 * x) * (Ep - x * Ep) = Ep + x * (1 - 2 * x) * Ep := by ring
    linarith
  · exact hp.trans (mul_nonneg x1 hEm)

/-! ## 2. 和の部品 -/

theorem sum_mono {f : ℕ → ℝ} {k N : ℕ} (hk : k ≤ N) (h0 : ∀ n < N, 0 ≤ f n) :
    ∑ n ∈ range k, f n ≤ ∑ n ∈ range N, f n :=
  sum_le_sum_of_subset_of_nonneg
    (fun _ hn => mem_range.mpr (lt_of_lt_of_le (mem_range.mp hn) hk))
    (fun n hn _ => h0 n (mem_range.mp hn))

/-- 散逸の重み `τ` つきの Cauchy。 -/
theorem cs {τ X Y : ℝ} (hτ : 0 ≤ τ) (N : ℕ) (x y : ℕ → ℝ)
    (hx : ∑ n ∈ range N, τ * x n ^ 2 ≤ X) (hy : ∑ n ∈ range N, τ * y n ^ 2 ≤ Y) :
    ∑ n ∈ range N, τ * x n * y n ≤ √(X * Y) := by
  have sx : 0 ≤ ∑ n ∈ range N, τ * x n ^ 2 :=
    sum_nonneg fun n _ => mul_nonneg hτ (sq_nonneg (x n))
  have sy : 0 ≤ ∑ n ∈ range N, τ * y n ^ 2 :=
    sum_nonneg fun n _ => mul_nonneg hτ (sq_nonneg (y n))
  have c : (∑ n ∈ range N, τ * x n * y n) ^ 2
      ≤ (∑ n ∈ range N, τ * x n ^ 2) * ∑ n ∈ range N, τ * y n ^ 2 := by
    refine sum_sq_le_sum_mul_sum_of_sq_eq_mul (range N)
      (fun n _ => mul_nonneg hτ (sq_nonneg (x n)))
      (fun n _ => mul_nonneg hτ (sq_nonneg (y n))) (fun n _ => ?_)
    show (τ * x n * y n) ^ 2 = τ * x n ^ 2 * (τ * y n ^ 2)
    ring
  exact Real.le_sqrt_of_sq_le (c.trans (mul_le_mul hx hy sy (sx.trans hx)))

theorem cancel_cube {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x ^ 4 ≤ x * y) : x ^ 3 ≤ y := by
  rcases hx.eq_or_lt with h0 | h0
  · have hx0 : x = 0 := h0.symm
    have e : x ^ 3 = 0 := by simp [hx0]
    rw [e]
    exact hy
  · have e : x * x ^ 3 ≤ x * y := by
      have e1 : x * x ^ 3 = x ^ 4 := by ring
      rw [e1]
      exact h
    exact le_of_mul_le_mul_left e h0

/-- `a² ≤ Nb`・`b² ≤ ac` なら `a³ ≤ N²c`・`b³ ≤ Nc²`（`a = Σθ`、`b = Σθ²`、`c = Σθ³` に当てる）。 -/
theorem holder_alg {a b c N : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hN : 0 ≤ N)
    (h1 : a ^ 2 ≤ N * b) (h2 : b ^ 2 ≤ a * c) : a ^ 3 ≤ N ^ 2 * c ∧ b ^ 3 ≤ N * c ^ 2 := by
  constructor
  · refine cancel_cube ha (mul_nonneg (sq_nonneg N) hc) ?_
    calc a ^ 4 = (a ^ 2) ^ 2 := by ring
      _ ≤ (N * b) ^ 2 := pow_le_pow_left₀ (sq_nonneg a) h1 2
      _ = N ^ 2 * b ^ 2 := by ring
      _ ≤ N ^ 2 * (a * c) := mul_le_mul_of_nonneg_left h2 (sq_nonneg N)
      _ = a * (N ^ 2 * c) := by ring
  · refine cancel_cube hb (mul_nonneg hN (sq_nonneg c)) ?_
    calc b ^ 4 = (b ^ 2) ^ 2 := by ring
      _ ≤ (a * c) ^ 2 := pow_le_pow_left₀ (sq_nonneg b) h2 2
      _ = a ^ 2 * c ^ 2 := by ring
      _ ≤ N * b * c ^ 2 := mul_le_mul_of_nonneg_right h1 (sq_nonneg c)
      _ = b * (N * c ^ 2) := by ring

/-- Hölder（歩の和）：`(Σθ)³ ≤ N²Σθ³`、`(Σθ²)³ ≤ N(Σθ³)²`。 -/
theorem holder_sum {θ : ℕ → ℝ} (N : ℕ) (h0 : ∀ n < N, 0 ≤ θ n) :
    (∑ n ∈ range N, θ n) ^ 3 ≤ (N:ℝ) ^ 2 * ∑ n ∈ range N, θ n ^ 3
    ∧ (∑ n ∈ range N, θ n ^ 2) ^ 3 ≤ (N:ℝ) * (∑ n ∈ range N, θ n ^ 3) ^ 2 := by
  have p0 : ∀ n ∈ range N, 0 ≤ θ n := fun n hn => h0 n (mem_range.mp hn)
  have p3 : ∀ n ∈ range N, 0 ≤ θ n ^ 3 := fun n hn => pow_nonneg (p0 n hn) 3
  have c1 : (∑ n ∈ range N, θ n) ^ 2 ≤ (N:ℝ) * ∑ n ∈ range N, θ n ^ 2 := by
    have c := sq_sum_le_card_mul_sum_sq (s := range N) (f := θ)
    rwa [card_range] at c
  have c2 : (∑ n ∈ range N, θ n ^ 2) ^ 2
      ≤ (∑ n ∈ range N, θ n) * ∑ n ∈ range N, θ n ^ 3 := by
    refine sum_sq_le_sum_mul_sum_of_sq_eq_mul (range N) p0 p3 (fun n _ => ?_)
    show (θ n ^ 2) ^ 2 = θ n * θ n ^ 3
    ring
  exact holder_alg (sum_nonneg p0) (sum_nonneg fun n _ => sq_nonneg (θ n)) (sum_nonneg p3)
    (Nat.cast_nonneg N) c1 c2

/-! ## 3. 段 4 -/

theorem tau_h {h κ τ : ℝ} (hh : 0 < h) (hτ : τ = κ * h ^ 2) : τ / h = κ * h := by
  rw [hτ, div_eq_iff hh.ne']
  ring

/-- `τ³/h⁴ = κ_τ²τ`。 -/
theorem tau_cube {h κ τ : ℝ} (hh : 0 < h) (hτ : τ = κ * h ^ 2) :
    (τ / h) ^ 3 * h⁻¹ = κ ^ 2 * τ := by
  have i : h * h⁻¹ = 1 := mul_inv_cancel₀ hh.ne'
  rw [tau_h hh hτ, hτ]
  linear_combination (κ ^ 3 * h ^ 2) * i

/-- 1 歩：`θ ≤ (τ/h)sup`・`sup³ ≤ Ch⁻¹·Y·Y1²`・`Y ≤ M` なら `θ³ ≤ Cκ_τ²M·(τY1²)`。 -/
theorem cube_step {h κ τ C M θ S Y Y1 : ℝ} (hh : 0 < h) (hκ : 0 < κ) (hτ : τ = κ * h ^ 2)
    (hC : 0 ≤ C) (hθ0 : 0 ≤ θ) (hθ : θ ≤ τ / h * S) (hS : S ^ 3 ≤ C * h⁻¹ * Y * Y1 ^ 2)
    (hY : Y ≤ M) : θ ^ 3 ≤ C * κ ^ 2 * M * (τ * Y1 ^ 2) := by
  have r0 : 0 ≤ τ / h := by
    rw [tau_h hh hτ]
    positivity
  have τ0 : 0 ≤ τ := by
    rw [hτ]
    positivity
  calc θ ^ 3 ≤ (τ / h * S) ^ 3 := pow_le_pow_left₀ hθ0 hθ 3
    _ = (τ / h) ^ 3 * S ^ 3 := mul_pow _ _ _
    _ ≤ (τ / h) ^ 3 * (C * h⁻¹ * Y * Y1 ^ 2) := mul_le_mul_of_nonneg_left hS (pow_nonneg r0 3)
    _ = (τ / h) ^ 3 * h⁻¹ * (C * Y1 ^ 2 * Y) := by ring
    _ = κ ^ 2 * τ * (C * Y1 ^ 2 * Y) := by rw [tau_cube hh hτ]
    _ = κ ^ 2 * τ * (C * Y1 ^ 2) * Y := by ring
    _ ≤ κ ^ 2 * τ * (C * Y1 ^ 2) * M := mul_le_mul_of_nonneg_left hY (by positivity)
    _ = C * κ ^ 2 * M * (τ * Y1 ^ 2) := by ring

/-- **段 4** `Σθ_n³ ≤ Cκ_τ²M₊D`。 -/
theorem stage4 {h κ τ C M D : ℝ} {θ S Y Y1 : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (hκ : 0 < κ)
    (hτ : τ = κ * h ^ 2) (hC : 0 ≤ C) (hM : 0 ≤ M) (hθ0 : ∀ n < N, 0 ≤ θ n)
    (hθ : ∀ n < N, θ n ≤ τ / h * S n) (hS : ∀ n < N, S n ^ 3 ≤ C * h⁻¹ * Y n * Y1 n ^ 2)
    (hY : ∀ n < N, Y n ≤ M) (hD : ∑ n ∈ range N, τ * Y1 n ^ 2 ≤ D) :
    ∑ n ∈ range N, θ n ^ 3 ≤ C * κ ^ 2 * M * D := by
  calc ∑ n ∈ range N, θ n ^ 3 ≤ ∑ n ∈ range N, C * κ ^ 2 * M * (τ * Y1 n ^ 2) :=
        sum_le_sum fun n hn => by
          have hn' := mem_range.mp hn
          exact cube_step hh hκ hτ hC (hθ0 n hn') (hθ n hn') (hS n hn') (hY n hn')
    _ = C * κ ^ 2 * M * ∑ n ∈ range N, τ * Y1 n ^ 2 := by rw [mul_sum]
    _ ≤ C * κ ^ 2 * M * D := mul_le_mul_of_nonneg_left hD (by positivity)

/-! ## 4. 段 4 の系（交わりの項 `I_η`） -/

/-- `Σ_{j=0}^{2}θ^jη^{29−8j}`。 -/
def pw (θ η : ℝ) : ℝ := ∑ j ∈ range 3, θ ^ j * η ^ (29 - 8 * j)

theorem pw_eq (θ η : ℝ) : pw θ η = η ^ 29 + θ * η ^ 21 + θ ^ 2 * η ^ 13 := by
  simp [pw, sum_range_succ]

theorem pw_nonneg {θ η : ℝ} (hθ : 0 ≤ θ) (hη : 0 ≤ η) : 0 ≤ pw θ η := by
  unfold pw
  exact sum_nonneg fun j _ => mul_nonneg (pow_nonneg hθ j) (pow_nonneg hη _)

theorem pw_le {θ η c : ℝ} (hθ : 0 ≤ θ) (hη : 0 ≤ η) (h : η ≤ c) :
    pw θ η ≤ c ^ 29 + θ * c ^ 21 + θ ^ 2 * c ^ 13 := by
  rw [pw_eq]
  exact add_le_add (add_le_add (pow_le_pow_left₀ hη h 29)
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hη h 21) hθ))
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hη h 13) (sq_nonneg θ))

/-- `I_η = Σ_nΣ_{j≤2}θ_n^jη_n^{29−8j}`。 -/
def Ieta (θ η : ℕ → ℝ) (N : ℕ) : ℝ := ∑ n ∈ range N, pw (θ n) (η n)

/-- 3 乗根。 -/
def cr (x : ℝ) : ℝ := x ^ (1 / 3 : ℝ)

theorem rp {x : ℝ} (hx : 0 ≤ x) (a b : ℝ) (n : ℕ) (e : a * (n:ℝ) = b) : (x ^ a) ^ n = x ^ b := by
  rw [← Real.rpow_mul_natCast hx, e]

theorem cr_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ cr x := Real.rpow_nonneg hx _

theorem cr_cube {x : ℝ} (hx : 0 ≤ x) : cr x ^ 3 = x := by
  unfold cr
  rw [rp hx (1 / 3) 1 3 (by norm_num), Real.rpow_one]

/-- `Σθ`・`Σθ²` の上界。`q` は `h^{−2/3}`（`h²q³ = 1`）。 -/
theorem theta_sums {h κ τ T B q : ℝ} {θ : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (hκ : 0 < κ)
    (hτ : τ = κ * h ^ 2) (hT : (N:ℝ) * τ ≤ T) (hq : 0 ≤ q) (e1 : h ^ 2 * q ^ 3 = 1)
    (h0 : ∀ n < N, 0 ≤ θ n) (hB : ∑ n ∈ range N, θ n ^ 3 ≤ B) :
    (N:ℝ) * h ^ 2 ≤ T / κ
    ∧ ∑ n ∈ range N, θ n ≤ cr (T / κ) ^ 2 * cr B * q ^ 2
    ∧ ∑ n ∈ range N, θ n ^ 2 ≤ cr (T / κ) * cr B ^ 2 * q := by
  have hN : (N:ℝ) * h ^ 2 ≤ T / κ := by
    rw [le_div_iff₀ hκ]
    calc (N:ℝ) * h ^ 2 * κ = (N:ℝ) * (κ * h ^ 2) := by ring
      _ = (N:ℝ) * τ := by rw [hτ]
      _ ≤ T := hT
  have N0 : (0:ℝ) ≤ (N:ℝ) := Nat.cast_nonneg N
  have t0 : 0 ≤ T / κ := (mul_nonneg N0 (sq_nonneg h)).trans hN
  have c0 : 0 ≤ ∑ n ∈ range N, θ n ^ 3 :=
    sum_nonneg fun n hn => pow_nonneg (h0 n (mem_range.mp hn)) 3
  have B0 : 0 ≤ B := c0.trans hB
  have Nq : (N:ℝ) ≤ T / κ * q ^ 3 := by
    calc (N:ℝ) = (N:ℝ) * (h ^ 2 * q ^ 3) := by rw [e1, mul_one]
      _ = (N:ℝ) * h ^ 2 * q ^ 3 := by ring
      _ ≤ T / κ * q ^ 3 := mul_le_mul_of_nonneg_right hN (pow_nonneg hq 3)
  have a0 := cr_nonneg t0
  have b0 := cr_nonneg B0
  obtain ⟨s1, s2⟩ := holder_sum N h0
  refine ⟨hN, ?_, ?_⟩
  · refine (pow_le_pow_iff_left₀ (sum_nonneg fun n hn => h0 n (mem_range.mp hn))
      (by positivity) (by norm_num : (3:ℕ) ≠ 0)).mp ?_
    calc (∑ n ∈ range N, θ n) ^ 3 ≤ (N:ℝ) ^ 2 * ∑ n ∈ range N, θ n ^ 3 := s1
      _ ≤ (T / κ * q ^ 3) ^ 2 * B :=
          mul_le_mul (pow_le_pow_left₀ N0 Nq 2) hB c0 (sq_nonneg _)
      _ = (cr (T / κ) ^ 3 * q ^ 3) ^ 2 * cr B ^ 3 := by rw [cr_cube t0, cr_cube B0]
      _ = (cr (T / κ) ^ 2 * cr B * q ^ 2) ^ 3 := by ring
  · refine (pow_le_pow_iff_left₀ (sum_nonneg fun n _ => sq_nonneg (θ n))
      (by positivity) (by norm_num : (3:ℕ) ≠ 0)).mp ?_
    calc (∑ n ∈ range N, θ n ^ 2) ^ 3 ≤ (N:ℝ) * (∑ n ∈ range N, θ n ^ 3) ^ 2 := s2
      _ ≤ T / κ * q ^ 3 * B ^ 2 :=
          mul_le_mul Nq (pow_le_pow_left₀ c0 hB 2) (sq_nonneg _)
            (mul_nonneg t0 (pow_nonneg hq 3))
      _ = cr (T / κ) ^ 3 * q ^ 3 * (cr B ^ 3) ^ 2 := by rw [cr_cube t0, cr_cube B0]
      _ = (cr (T / κ) * cr B ^ 2 * q) ^ 3 := by ring

/-- `I_η` の上界の代数。`r` は `h^{2/29}`、`q` は `h^{−2/3}`、`p1`・`p2` は `h^{10/87}`・`h^{20/87}`。 -/
theorem Ieta_alg {θ η : ℕ → ℝ} {N : ℕ} {Cη r q a b t p1 p2 : ℝ} (hCη : 0 ≤ Cη) (hr : 0 ≤ r)
    (h0 : ∀ n < N, 0 ≤ θ n) (hη0 : ∀ n < N, 0 ≤ η n) (hη : ∀ n < N, η n ≤ Cη * r)
    (hN : (N:ℝ) * r ^ 29 ≤ t) (s1 : ∑ n ∈ range N, θ n ≤ a ^ 2 * b * q ^ 2)
    (s2 : ∑ n ∈ range N, θ n ^ 2 ≤ a * b ^ 2 * q) (e1 : r ^ 21 * q ^ 2 = p1)
    (e2 : r ^ 13 * q = p2) :
    Ieta θ η N ≤ Cη ^ 29 * t + Cη ^ 21 * (a ^ 2 * b) * p1 + Cη ^ 13 * (a * b ^ 2) * p2 := by
  have c0 : 0 ≤ Cη * r := mul_nonneg hCη hr
  have b1 : Ieta θ η N ≤ (N:ℝ) * (Cη * r) ^ 29 + (∑ n ∈ range N, θ n) * (Cη * r) ^ 21
      + (∑ n ∈ range N, θ n ^ 2) * (Cη * r) ^ 13 := by
    unfold Ieta
    calc ∑ n ∈ range N, pw (θ n) (η n)
        ≤ ∑ n ∈ range N, ((Cη * r) ^ 29 + θ n * (Cη * r) ^ 21 + θ n ^ 2 * (Cη * r) ^ 13) :=
          sum_le_sum fun n hn => by
            have hn' := mem_range.mp hn
            exact pw_le (h0 n hn') (hη0 n hn') (hη n hn')
      _ = (N:ℝ) * (Cη * r) ^ 29 + (∑ n ∈ range N, θ n) * (Cη * r) ^ 21
          + (∑ n ∈ range N, θ n ^ 2) * (Cη * r) ^ 13 := by
          rw [sum_add_distrib, sum_add_distrib, sum_const, card_range, nsmul_eq_mul, sum_mul,
            sum_mul]
  have t1 : (N:ℝ) * (Cη * r) ^ 29 ≤ Cη ^ 29 * t := by
    calc (N:ℝ) * (Cη * r) ^ 29 = Cη ^ 29 * ((N:ℝ) * r ^ 29) := by rw [mul_pow]; ring
      _ ≤ Cη ^ 29 * t := mul_le_mul_of_nonneg_left hN (pow_nonneg hCη 29)
  have t2 : (∑ n ∈ range N, θ n) * (Cη * r) ^ 21 ≤ Cη ^ 21 * (a ^ 2 * b) * p1 := by
    calc (∑ n ∈ range N, θ n) * (Cη * r) ^ 21 ≤ a ^ 2 * b * q ^ 2 * (Cη * r) ^ 21 :=
          mul_le_mul_of_nonneg_right s1 (pow_nonneg c0 21)
      _ = Cη ^ 21 * (a ^ 2 * b) * (r ^ 21 * q ^ 2) := by rw [mul_pow]; ring
      _ = Cη ^ 21 * (a ^ 2 * b) * p1 := by rw [e1]
  have t3 : (∑ n ∈ range N, θ n ^ 2) * (Cη * r) ^ 13 ≤ Cη ^ 13 * (a * b ^ 2) * p2 := by
    calc (∑ n ∈ range N, θ n ^ 2) * (Cη * r) ^ 13 ≤ a * b ^ 2 * q * (Cη * r) ^ 13 :=
          mul_le_mul_of_nonneg_right s2 (pow_nonneg c0 13)
      _ = Cη ^ 13 * (a * b ^ 2) * (r ^ 13 * q) := by rw [mul_pow]; ring
      _ = Cη ^ 13 * (a * b ^ 2) * p2 := by rw [e2]
  exact b1.trans (add_le_add (add_le_add t1 t2) t3)

/-- **段 4 の系（冪つき）**：`η_n ≤ C_ηh^{2/29}`・`Nτ ≤ T`・`Σθ³ ≤ B` なら
`I_η ≤ C_η²⁹T/κ_τ + C_η²¹(T/κ_τ)^{2/3}B^{1/3}h^{10/87} + C_η¹³(T/κ_τ)^{1/3}B^{2/3}h^{20/87}`（`h ≤ 1` は使わない）。 -/
theorem Ieta_pow {h κ τ T B Cη : ℝ} {θ η : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (hκ : 0 < κ)
    (hτ : τ = κ * h ^ 2) (hT : (N:ℝ) * τ ≤ T) (hCη : 0 ≤ Cη) (h0 : ∀ n < N, 0 ≤ θ n)
    (hη0 : ∀ n < N, 0 ≤ η n) (hη : ∀ n < N, η n ≤ Cη * h ^ (2 / 29 : ℝ))
    (hB : ∑ n ∈ range N, θ n ^ 3 ≤ B) :
    Ieta θ η N ≤ Cη ^ 29 * (T / κ) + Cη ^ 21 * (cr (T / κ) ^ 2 * cr B) * h ^ (10 / 87 : ℝ)
      + Cη ^ 13 * (cr (T / κ) * cr B ^ 2) * h ^ (20 / 87 : ℝ) := by
  have q0 : 0 ≤ h ^ (-(2 / 3) : ℝ) := Real.rpow_nonneg hh.le _
  have r0 : 0 ≤ h ^ (2 / 29 : ℝ) := Real.rpow_nonneg hh.le _
  have e1 : h ^ 2 * (h ^ (-(2 / 3) : ℝ)) ^ 3 = 1 := by
    rw [rp hh.le (-(2 / 3)) (-2) 3 (by norm_num), ← Real.rpow_two, ← Real.rpow_add hh]
    norm_num
  have r29 : (h ^ (2 / 29 : ℝ)) ^ 29 = h ^ 2 := by
    rw [rp hh.le (2 / 29) 2 29 (by norm_num), Real.rpow_two]
  obtain ⟨hN, s1, s2⟩ := theta_sums N hh hκ hτ hT q0 e1 h0 hB
  have hN' : (N:ℝ) * (h ^ (2 / 29 : ℝ)) ^ 29 ≤ T / κ := by
    rw [r29]
    exact hN
  have f1 : (h ^ (2 / 29 : ℝ)) ^ 21 * (h ^ (-(2 / 3) : ℝ)) ^ 2 = h ^ (10 / 87 : ℝ) := by
    rw [rp hh.le (2 / 29) (42 / 29) 21 (by norm_num), rp hh.le (-(2 / 3)) (-(4 / 3)) 2 (by norm_num),
      ← Real.rpow_add hh]
    congr 1
    norm_num
  have f2 : (h ^ (2 / 29 : ℝ)) ^ 13 * h ^ (-(2 / 3) : ℝ) = h ^ (20 / 87 : ℝ) := by
    rw [rp hh.le (2 / 29) (26 / 29) 13 (by norm_num), ← Real.rpow_add hh]
    congr 1
    norm_num
  exact Ieta_alg hCη r0 h0 hη0 hη hN' s1 s2 f1 f2

/-- `I_η` の上界の定数（`t = T/κ_τ`、`B ≥ Σθ³`）。 -/
def CI (Cη t B : ℝ) : ℝ :=
  Cη ^ 29 * t + Cη ^ 21 * (cr t ^ 2 * cr B) + Cη ^ 13 * (cr t * cr B ^ 2)

/-- **段 4 の系（紙の結論の字）** `I_η ≤ C`（`h ≤ 1`）。 -/
theorem Ieta_le {h κ τ T B Cη : ℝ} {θ η : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (h1 : h ≤ 1) (hκ : 0 < κ)
    (hτ : τ = κ * h ^ 2) (hT : (N:ℝ) * τ ≤ T) (hCη : 0 ≤ Cη) (h0 : ∀ n < N, 0 ≤ θ n)
    (hη0 : ∀ n < N, 0 ≤ η n) (hη : ∀ n < N, η n ≤ Cη * h ^ (2 / 29 : ℝ))
    (hB : ∑ n ∈ range N, θ n ^ 3 ≤ B) : Ieta θ η N ≤ CI Cη (T / κ) B := by
  have key := Ieta_pow N hh hκ hτ hT hCη h0 hη0 hη hB
  have τ0 : 0 ≤ τ := by
    rw [hτ]
    positivity
  have T0 : 0 ≤ T := (mul_nonneg (Nat.cast_nonneg N) τ0).trans hT
  have a0 := cr_nonneg (div_nonneg T0 hκ.le)
  have B0 : 0 ≤ B :=
    (sum_nonneg fun n hn => pow_nonneg (h0 n (mem_range.mp hn)) 3).trans hB
  have b0 := cr_nonneg B0
  have p1 : h ^ (10 / 87 : ℝ) ≤ 1 := Real.rpow_le_one hh.le h1 (by norm_num)
  have p2 : h ^ (20 / 87 : ℝ) ≤ 1 := Real.rpow_le_one hh.le h1 (by norm_num)
  unfold CI
  exact key.trans (add_le_add
    (add_le_add le_rfl (mul_le_of_le_one_right (by positivity) p1))
    (mul_le_of_le_one_right (by positivity) p2))

/-! ## 5. 定数・走りの数列・仮定 -/

/-- 定数（`h`・`τ`・歩の数・数列に依らない数）。 -/
structure Consts where
  /-- 表面張力 -/
  γ : ℝ
  /-- `κ_τ = τ/h²` -/
  κ : ℝ
  /-- 終わりの時刻の限り -/
  T : ℝ
  /-- 段 3 の 1 歩の上界の定数 -/
  C3 : ℝ
  /-- 段 4 の sup の上界の定数（逆不等式と補間を 1 つに） -/
  C4 : ℝ
  /-- `η_n ≤ C_ηh^{2/29}` の定数 -/
  Cη : ℝ
  /-- `M₊` -/
  M : ℝ
  /-- `D_段` -/
  Ds : ℝ
  /-- `Σg_n` の限り -/
  G : ℝ

/-- 定数の符号。 -/
structure Consts.Valid (c : Consts) : Prop where
  γ : 0 ≤ c.γ
  κ : 0 < c.κ
  C3 : 0 ≤ c.C3
  C4 : 0 ≤ c.C4
  Cη : 0 ≤ c.Cη
  M : 0 ≤ c.M

/-- 走り 1 本の数列（CREST の場は出さない）。 -/
structure Run where
  /-- 格子の幅 -/
  h : ℝ
  /-- 刻み -/
  τ : ℝ
  /-- 歩の数 -/
  N : ℕ
  /-- `E⁺_n` -/
  Ep : ℕ → ℝ
  /-- `E⁻_n` -/
  Em : ℕ → ℝ
  /-- `L_n` -/
  L : ℕ → ℝ
  /-- `A_n` -/
  A : ℕ → ℝ
  /-- `Φ_n` -/
  Φ : ℕ → ℝ
  /-- `P_n` -/
  P : ℕ → ℝ
  /-- `d_n` -/
  d : ℕ → ℝ
  /-- `K_n` -/
  K : ℕ → ℝ
  /-- `θ_n` -/
  θ : ℕ → ℝ
  /-- `η_n` -/
  η : ℕ → ℝ
  /-- `ϑ_n = sup|Θ_n − id|` -/
  vt : ℕ → ℝ
  /-- `g_n` -/
  g : ℕ → ℝ
  /-- `e_n` -/
  e : ℕ → ℝ
  /-- `sup|y_m|`（歩 `n` の段の場） -/
  sm : ℕ → ℝ
  /-- `‖y_m‖` -/
  Ym : ℕ → ℝ
  /-- `‖y_m‖_1` -/
  Y1m : ℕ → ℝ
  /-- `‖y_n‖` -/
  Y : ℕ → ℝ
  /-- `‖y_n‖_1` -/
  Y1 : ℕ → ℝ

/-- 甲と乙に共通の置き。 -/
structure Base (c : Consts) (R : Run) : Prop where
  h_pos : 0 < R.h
  /-- 紙に字の無い置き。`I_η` の冪を 1 以下に読む所だけ -/
  h_le : R.h ≤ 1
  /-- 設 2 -/
  τ_eq : R.τ = c.κ * R.h ^ 2
  horizon : (R.N:ℝ) * R.τ ≤ c.T
  θ0 : ∀ n < R.N, 0 ≤ R.θ n
  η0 : ∀ n < R.N, 0 ≤ R.η n
  /-- 不 3 -/
  η_le : ∀ n < R.N, R.η n ≤ c.Cη * R.h ^ (2 / 29 : ℝ)
  vt0 : ∀ n < R.N, 0 ≤ R.vt n
  g0 : ∀ n < R.N, 0 ≤ R.g n
  /-- 計 6 -/
  g_sum : ∑ n ∈ range R.N, R.g n ≤ c.G
  Y0 : ∀ n < R.N, 0 ≤ R.Y (n + 1)
  /-- 計 8（終わりの場の `M₊`） -/
  Y_le : ∀ n < R.N, R.Y (n + 1) ≤ c.M
  Y10 : ∀ n < R.N, 0 ≤ R.Y1 (n + 1)

/-- 段 4 の 1 歩の行（甲：結びの外れ 0）。 -/
structure StageA (c : Consts) (R : Run) : Prop where
  θ_le : ∀ n < R.N, R.θ n ≤ R.τ / R.h * R.sm n
  /-- `sup ≤ Ch^{−1/3}‖·‖_{L⁶}` と L⁶ の補間を 1 つにした形 -/
  sup3 : ∀ n < R.N, R.sm n ^ 3 ≤ c.C4 * R.h⁻¹ * R.Ym n * R.Y1m n ^ 2
  Ym_le : ∀ n < R.N, R.Ym n ≤ c.M
  diss : ∑ n ∈ range R.N, R.τ * R.Y1m n ^ 2 ≤ c.Ds

/-- **紙の段 3（1 歩の上界。(ii) 用）**。写像の正則と求積の難しい所は全部ここに入る。Lean の外。 -/
structure SeamA (c : Consts) (R : Run) : Prop where
  row : ∀ n < R.N, |seam R.Ep R.Em (n + 1)|
    ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.g n) * R.Y (n + 1) ^ 2
      + c.C3 * R.vt n * R.Y (n + 1) * R.Y1 (n + 1)

theorem Base.τ0 {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) : 0 ≤ R.τ := by
  rw [B.τ_eq]
  exact mul_nonneg hc.κ.le (sq_nonneg _)

/-- 段 4 の上界 `C₄κ_τ²M₊D_段`（甲）。 -/
def Bth (c : Consts) : ℝ := c.C4 * c.κ ^ 2 * c.M * c.Ds

theorem cube_A {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R) :
    ∑ n ∈ range R.N, R.θ n ^ 3 ≤ Bth c :=
  stage4 R.N B.h_pos hc.κ B.τ_eq hc.C4 hc.M B.θ0 S.θ_le S.sup3 S.Ym_le S.diss

theorem Ieta_run {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) {X : ℝ}
    (hX : ∑ n ∈ range R.N, R.θ n ^ 3 ≤ X) : Ieta R.θ R.η R.N ≤ CI c.Cη (c.T / c.κ) X :=
  Ieta_le R.N B.h_pos B.h_le hc.κ B.τ_eq B.horizon hc.Cη B.θ0 B.η0 B.η_le hX

/-! ## 6. 段 5 -/

/-- **(i)** `Σe_n ≤ C[Σθ³ + I_η + h⁻¹Σϑ_n]`（`he` は紙の段 3）。 -/
theorem e_sum {C h : ℝ} {e θ η vt : ℕ → ℝ} (N : ℕ)
    (he : ∀ n < N, e n ≤ C * (θ n ^ 3 + pw (θ n) (η n) + h⁻¹ * vt n)) :
    ∑ n ∈ range N, e n
      ≤ C * (∑ n ∈ range N, θ n ^ 3 + Ieta θ η N + h⁻¹ * ∑ n ∈ range N, vt n) := by
  calc ∑ n ∈ range N, e n ≤ ∑ n ∈ range N, C * (θ n ^ 3 + pw (θ n) (η n) + h⁻¹ * vt n) :=
        sum_le_sum fun n hn => he n (mem_range.mp hn)
    _ = C * (∑ n ∈ range N, θ n ^ 3 + Ieta θ η N + h⁻¹ * ∑ n ∈ range N, vt n) := by
        unfold Ieta
        rw [← mul_sum, sum_add_distrib, sum_add_distrib, ← mul_sum]

/-- **(i)、段 4 を代入した形**：`Σe_n ≤ C₃[C₄κ_τ²M₊D_段 + I_η + h⁻¹Σϑ_n]`。 -/
theorem e_sum_A {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    (he : ∀ n < R.N, R.e n ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.h⁻¹ * R.vt n)) :
    ∑ n ∈ range R.N, R.e n
      ≤ c.C3 * (Bth c + Ieta R.θ R.η R.N + R.h⁻¹ * ∑ n ∈ range R.N, R.vt n) :=
  (e_sum R.N he).trans (mul_le_mul_of_nonneg_left
    (add_le_add (add_le_add (cube_A hc B S) le_rfl) le_rfl) hc.C3)

/-- `S_a = 2Σ(e_n + C_gg_n)` の上界の式（`X ≥ Σθ³`、①の `C₁`）。 -/
def SaB (c : Consts) (C1 Cg X : ℝ) : ℝ :=
  2 * (c.C3 * (X + CI c.Cη (c.T / c.κ) X + C1) + Cg * c.G)

/-- `Σ2(e_n + C_gg_n) ≤ SaB`（(i)・段 4・①・計 6）。 -/
theorem Sa_le {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) {X C1 Cg : ℝ} (hCg : 0 ≤ Cg)
    (hX : ∑ n ∈ range R.N, R.θ n ^ 3 ≤ X)
    (he : ∀ n < R.N, R.e n ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.h⁻¹ * R.vt n))
    (hv1 : ∑ n ∈ range R.N, R.vt n ≤ C1 * R.h) :
    ∑ n ∈ range R.N, 2 * (R.e n + Cg * R.g n) ≤ SaB c C1 Cg X := by
  have hi : 0 ≤ R.h⁻¹ := (inv_pos.mpr B.h_pos).le
  have v : R.h⁻¹ * ∑ n ∈ range R.N, R.vt n ≤ C1 := by
    calc R.h⁻¹ * ∑ n ∈ range R.N, R.vt n ≤ R.h⁻¹ * (C1 * R.h) :=
          mul_le_mul_of_nonneg_left hv1 hi
      _ = C1 * (R.h * R.h⁻¹) := by ring
      _ = C1 := by rw [mul_inv_cancel₀ B.h_pos.ne', mul_one]
  have e1 := (e_sum R.N he).trans (mul_le_mul_of_nonneg_left
    (add_le_add (add_le_add hX (Ieta_run hc B hX)) v) hc.C3)
  have g1 := mul_le_mul_of_nonneg_left B.g_sum hCg
  have s : ∑ n ∈ range R.N, 2 * (R.e n + Cg * R.g n)
      = 2 * (∑ n ∈ range R.N, R.e n + Cg * ∑ n ∈ range R.N, R.g n) := by
    rw [← mul_sum, sum_add_distrib, ← mul_sum]
  rw [s]
  unfold SaB
  exact mul_le_mul_of_nonneg_left (add_le_add e1 g1) (by norm_num)

theorem split_two (N : ℕ) (θ η g x : ℕ → ℝ) (a b : ℝ) :
    ∑ n ∈ range N, (a * (θ n ^ 3 + pw (θ n) (η n) + g n) + b * x n)
      = a * (∑ n ∈ range N, θ n ^ 3 + Ieta θ η N + ∑ n ∈ range N, g n)
        + b * ∑ n ∈ range N, x n := by
  unfold Ieta
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, sum_add_distrib, sum_add_distrib]

/-- **(ii)（紙の字）** `Σ|s_{n+1}| ≤ C[M₊²(C₄κ_τ²M₊D_段 + I_η) + Σϑ_n‖y_{n+1}‖‖y_{n+1}‖_1 + M₊²Σg_n]`。 -/
theorem seamA_sum {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    (W : SeamA c R) :
    ∑ n ∈ range R.N, |seam R.Ep R.Em (n + 1)|
      ≤ c.C3 * (c.M ^ 2 * (Bth c + Ieta R.θ R.η R.N)
        + ∑ n ∈ range R.N, R.vt n * R.Y (n + 1) * R.Y1 (n + 1)
        + c.M ^ 2 * ∑ n ∈ range R.N, R.g n) := by
  have st : ∀ n ∈ range R.N, |seam R.Ep R.Em (n + 1)|
      ≤ c.C3 * c.M ^ 2 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.g n)
        + c.C3 * (R.vt n * R.Y (n + 1) * R.Y1 (n + 1)) := by
    intro n hn
    have hn' := mem_range.mp hn
    have b0 : 0 ≤ R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.g n :=
      add_nonneg (add_nonneg (pow_nonneg (B.θ0 n hn') 3) (pw_nonneg (B.θ0 n hn') (B.η0 n hn')))
        (B.g0 n hn')
    have y2 := pow_le_pow_left₀ (B.Y0 n hn') (B.Y_le n hn') 2
    have m := mul_le_mul_of_nonneg_left y2 (mul_nonneg hc.C3 b0)
    have w := W.row n hn'
    calc |seam R.Ep R.Em (n + 1)|
        ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.g n) * R.Y (n + 1) ^ 2
          + c.C3 * R.vt n * R.Y (n + 1) * R.Y1 (n + 1) := w
      _ ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.g n) * c.M ^ 2
          + c.C3 * R.vt n * R.Y (n + 1) * R.Y1 (n + 1) := add_le_add m le_rfl
      _ = c.C3 * c.M ^ 2 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.g n)
          + c.C3 * (R.vt n * R.Y (n + 1) * R.Y1 (n + 1)) := by ring
  have cm : 0 ≤ c.C3 * c.M ^ 2 := mul_nonneg hc.C3 (sq_nonneg _)
  have t := mul_le_mul_of_nonneg_left (cube_A hc B S) cm
  calc ∑ n ∈ range R.N, |seam R.Ep R.Em (n + 1)|
      ≤ ∑ n ∈ range R.N, (c.C3 * c.M ^ 2 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.g n)
        + c.C3 * (R.vt n * R.Y (n + 1) * R.Y1 (n + 1))) := sum_le_sum st
    _ = c.C3 * c.M ^ 2 * (∑ n ∈ range R.N, R.θ n ^ 3 + Ieta R.θ R.η R.N
          + ∑ n ∈ range R.N, R.g n)
        + c.C3 * ∑ n ∈ range R.N, R.vt n * R.Y (n + 1) * R.Y1 (n + 1) :=
        split_two R.N R.θ R.η R.g (fun n => R.vt n * R.Y (n + 1) * R.Y1 (n + 1)) _ _
    _ = c.C3 * c.M ^ 2 * ∑ n ∈ range R.N, R.θ n ^ 3
        + (c.C3 * c.M ^ 2 * (Ieta R.θ R.η R.N + ∑ n ∈ range R.N, R.g n)
        + c.C3 * ∑ n ∈ range R.N, R.vt n * R.Y (n + 1) * R.Y1 (n + 1)) := by ring
    _ ≤ c.C3 * c.M ^ 2 * Bth c
        + (c.C3 * c.M ^ 2 * (Ieta R.θ R.η R.N + ∑ n ∈ range R.N, R.g n)
        + c.C3 * ∑ n ∈ range R.N, R.vt n * R.Y (n + 1) * R.Y1 (n + 1)) := add_le_add t le_rfl
    _ = c.C3 * (c.M ^ 2 * (Bth c + Ieta R.θ R.η R.N)
        + ∑ n ∈ range R.N, R.vt n * R.Y (n + 1) * R.Y1 (n + 1)
        + c.M ^ 2 * ∑ n ∈ range R.N, R.g n) := by ring

/-- 真ん中の項、**①**：`Σϑ_n ≤ C₁h`・`‖y‖_1 ≤ C₂h⁻¹Q` なら `Σϑ_n‖y‖‖y‖_1 ≤ C₁C₂MQ`（甲は `Q = M₊`、乙は `Q = M̂`）。 -/
theorem mid_one {h C1 C2 M Q : ℝ} {vt Y Y1 : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (hC2 : 0 ≤ C2)
    (hM : 0 ≤ M) (hQ : 0 ≤ Q) (hv0 : ∀ n < N, 0 ≤ vt n) (hY0 : ∀ n < N, 0 ≤ Y (n + 1))
    (hY : ∀ n < N, Y (n + 1) ≤ M) (hY1 : ∀ n < N, Y1 (n + 1) ≤ C2 * h⁻¹ * Q)
    (hv1 : ∑ n ∈ range N, vt n ≤ C1 * h) :
    ∑ n ∈ range N, vt n * Y (n + 1) * Y1 (n + 1) ≤ C1 * C2 * (M * Q) := by
  have hi : 0 ≤ h⁻¹ := (inv_pos.mpr hh).le
  have k0 : 0 ≤ C2 * h⁻¹ * Q := mul_nonneg (mul_nonneg hC2 hi) hQ
  calc ∑ n ∈ range N, vt n * Y (n + 1) * Y1 (n + 1)
      ≤ ∑ n ∈ range N, vt n * (M * (C2 * h⁻¹ * Q)) := sum_le_sum fun n hn => by
        have hn' := mem_range.mp hn
        have a1 : Y (n + 1) * Y1 (n + 1) ≤ M * (C2 * h⁻¹ * Q) :=
          (mul_le_mul_of_nonneg_left (hY1 n hn') (hY0 n hn')).trans
            (mul_le_mul_of_nonneg_right (hY n hn') k0)
        rw [mul_assoc]
        exact mul_le_mul_of_nonneg_left a1 (hv0 n hn')
    _ = (∑ n ∈ range N, vt n) * (M * (C2 * h⁻¹ * Q)) := by rw [sum_mul]
    _ ≤ C1 * h * (M * (C2 * h⁻¹ * Q)) := mul_le_mul_of_nonneg_right hv1 (mul_nonneg hM k0)
    _ = C1 * C2 * (M * Q) * (h * h⁻¹) := by ring
    _ = C1 * C2 * (M * Q) := by rw [mul_inv_cancel₀ hh.ne', mul_one]

/-- 真ん中の項、**①′**：`ϑ_n ≤ C_Θτ‖y_m‖_1`・`Στ‖y_{n+1}‖_1² ≤ D_端` なら `≤ C_ΘM₊(D_段D_端)^{1/2}`。 -/
theorem mid_two {τ CΘ M Ds De : ℝ} {vt Y Y1 Y1m : ℕ → ℝ} (N : ℕ) (hτ : 0 ≤ τ) (hC : 0 ≤ CΘ)
    (hM : 0 ≤ M) (hv0 : ∀ n < N, 0 ≤ vt n) (hY : ∀ n < N, Y (n + 1) ≤ M)
    (hY1 : ∀ n < N, 0 ≤ Y1 (n + 1)) (hv2 : ∀ n < N, vt n ≤ CΘ * τ * Y1m n)
    (hDs : ∑ n ∈ range N, τ * Y1m n ^ 2 ≤ Ds)
    (hDe : ∑ n ∈ range N, τ * Y1 (n + 1) ^ 2 ≤ De) :
    ∑ n ∈ range N, vt n * Y (n + 1) * Y1 (n + 1) ≤ CΘ * M * √(Ds * De) := by
  calc ∑ n ∈ range N, vt n * Y (n + 1) * Y1 (n + 1)
      ≤ ∑ n ∈ range N, CΘ * M * (τ * Y1m n * Y1 (n + 1)) := sum_le_sum fun n hn => by
        have hn' := mem_range.mp hn
        calc vt n * Y (n + 1) * Y1 (n + 1) = vt n * Y1 (n + 1) * Y (n + 1) := by ring
          _ ≤ vt n * Y1 (n + 1) * M :=
              mul_le_mul_of_nonneg_left (hY n hn') (mul_nonneg (hv0 n hn') (hY1 n hn'))
          _ ≤ CΘ * τ * Y1m n * Y1 (n + 1) * M :=
              mul_le_mul_of_nonneg_right
                (mul_le_mul_of_nonneg_right (hv2 n hn') (hY1 n hn')) hM
          _ = CΘ * M * (τ * Y1m n * Y1 (n + 1)) := by ring
    _ = CΘ * M * ∑ n ∈ range N, τ * Y1m n * Y1 (n + 1) := by rw [mul_sum]
    _ ≤ CΘ * M * √(Ds * De) :=
        mul_le_mul_of_nonneg_left (cs hτ N Y1m (fun n => Y1 (n + 1)) hDs hDe)
          (mul_nonneg hC hM)

/-- (ii) の上界の式（`Mid` ＝真ん中の項の上界）。 -/
def SA (c : Consts) (Mid : ℝ) : ℝ :=
  c.C3 * (c.M ^ 2 * (Bth c + CI c.Cη (c.T / c.κ) (Bth c)) + Mid + c.M ^ 2 * c.G)

theorem seamA_mid {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    (W : SeamA c R) {Mid : ℝ}
    (hm : ∑ n ∈ range R.N, R.vt n * R.Y (n + 1) * R.Y1 (n + 1) ≤ Mid) :
    ∑ n ∈ range R.N, |seam R.Ep R.Em (n + 1)| ≤ SA c Mid := by
  have hI := Ieta_run hc B (cube_A hc B S)
  have m2 : 0 ≤ c.M ^ 2 := sq_nonneg _
  unfold SA
  exact (seamA_sum hc B S W).trans (mul_le_mul_of_nonneg_left
    (add_le_add (add_le_add (mul_le_mul_of_nonneg_left (add_le_add le_rfl hI) m2) hm)
      (mul_le_mul_of_nonneg_left B.g_sum m2)) hc.C3)

/-- **(ii) の、①の時**。 -/
theorem seamA_one {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    (W : SeamA c R) {C1 C2 : ℝ} (hC2 : 0 ≤ C2)
    (hv1 : ∑ n ∈ range R.N, R.vt n ≤ C1 * R.h)
    (hinv : ∀ n < R.N, R.Y1 (n + 1) ≤ C2 * R.h⁻¹ * R.Y (n + 1)) :
    ∑ n ∈ range R.N, |seam R.Ep R.Em (n + 1)| ≤ SA c (C1 * C2 * (c.M * c.M)) := by
  have hi : 0 ≤ R.h⁻¹ := (inv_pos.mpr B.h_pos).le
  exact seamA_mid hc B S W (mid_one R.N B.h_pos hC2 hc.M hc.M B.vt0 B.Y0 B.Y_le
    (fun n hn => (hinv n hn).trans
      (mul_le_mul_of_nonneg_left (B.Y_le n hn) (mul_nonneg hC2 hi))) hv1)

/-- **(ii) の、①′の時**。 -/
theorem seamA_two {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    (W : SeamA c R) {CΘ De : ℝ} (hC : 0 ≤ CΘ)
    (hv2 : ∀ n < R.N, R.vt n ≤ CΘ * R.τ * R.Y1m n)
    (hDe : ∑ n ∈ range R.N, R.τ * R.Y1 (n + 1) ^ 2 ≤ De) :
    ∑ n ∈ range R.N, |seam R.Ep R.Em (n + 1)| ≤ SA c (CΘ * c.M * √(c.Ds * De)) :=
  seamA_mid hc B S W
    (mid_two R.N (B.τ0 hc) hC hc.M B.vt0 B.Y_le B.Y10 hv2 S.diss hDe)

/-! ## 7. つなぎ -/

/-- `Σs⁺ ≤ Σ|s|` を (B) に入れた形。どの `k ≤ N` でも。 -/
theorem B_of_abs {γ S : ℝ} {Ep Em L A Φ P d K : ℕ → ℝ} {N : ℕ}
    (step : ∀ n < N, Em (n + 1) + γ * L (n + 1) + Φ n = Ep n + γ * L n + P n + d n)
    (hA : ∀ n ≤ N, A n = A 0) (hd : ∀ n < N, d n ≤ K n)
    (hS : ∑ n ∈ range N, |seam Ep Em (n + 1)| ≤ S) :
    ∀ k ≤ N, H γ Ep L A k + ∑ n ∈ range k, Φ n
      ≤ H γ Ep L A 0 + ∑ n ∈ range k, (max (P n) 0 + K n) + S := by
  intro k hk
  have s1 : ∑ n ∈ range k, max (seam Ep Em (n + 1)) 0 ≤ S := by
    calc ∑ n ∈ range k, max (seam Ep Em (n + 1)) 0 ≤ ∑ n ∈ range k, |seam Ep Em (n + 1)| :=
          sum_le_sum fun n _ => _root_.max_le (le_abs_self _) (abs_nonneg _)
      _ ≤ ∑ n ∈ range N, |seam Ep Em (n + 1)| :=
          sum_mono (f := fun n => |seam Ep Em (n + 1)|) hk fun n _ => abs_nonneg _
      _ ≤ S := hS
  exact sum_B k (fun n hn => step n (by omega)) (fun n hn => hA n (by omega))
    (fun n hn => hd n (by omega)) s1

/-- **甲の主な文（①）**：(ii) を (B) に入れた 1 本。1 歩の収支・段 3 の 1 歩の上界・段 4 の行・①・逆不等式から、
どの `k ≤ N` でも `H_k + Σ_{n<k}Φ_n ≤ H_0 + Σ_{n<k}(P_n⁺ + K_n) + C₃[M₊²(C₄κ_τ²M₊D_段 + C_I) + C₁C₂M₊² + M₊²G]`。 -/
theorem energyA_one {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    (W : SeamA c R) {C1 C2 : ℝ} (hC2 : 0 ≤ C2)
    (hv1 : ∑ n ∈ range R.N, R.vt n ≤ C1 * R.h)
    (hinv : ∀ n < R.N, R.Y1 (n + 1) ≤ C2 * R.h⁻¹ * R.Y (n + 1))
    (step : ∀ n < R.N, R.Em (n + 1) + c.γ * R.L (n + 1) + R.Φ n
      = R.Ep n + c.γ * R.L n + R.P n + R.d n)
    (hA : ∀ n ≤ R.N, R.A n = R.A 0) (hd : ∀ n < R.N, R.d n ≤ R.K n) :
    ∀ k ≤ R.N, H c.γ R.Ep R.L R.A k + ∑ n ∈ range k, R.Φ n
      ≤ H c.γ R.Ep R.L R.A 0 + ∑ n ∈ range k, (max (R.P n) 0 + R.K n)
        + SA c (C1 * C2 * (c.M * c.M)) :=
  B_of_abs step hA hd (seamA_one hc B S W hC2 hv1 hinv)

/-- **甲の主な文（①′）**：真ん中の項を `ϑ_n ≤ C_Θτ‖y_m‖_1`・`D_端` で受ける形。 -/
theorem energyA_two {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    (W : SeamA c R) {CΘ De : ℝ} (hC : 0 ≤ CΘ)
    (hv2 : ∀ n < R.N, R.vt n ≤ CΘ * R.τ * R.Y1m n)
    (hDe : ∑ n ∈ range R.N, R.τ * R.Y1 (n + 1) ^ 2 ≤ De)
    (step : ∀ n < R.N, R.Em (n + 1) + c.γ * R.L (n + 1) + R.Φ n
      = R.Ep n + c.γ * R.L n + R.P n + R.d n)
    (hA : ∀ n ≤ R.N, R.A n = R.A 0) (hd : ∀ n < R.N, R.d n ≤ R.K n) :
    ∀ k ≤ R.N, H c.γ R.Ep R.L R.A k + ∑ n ∈ range k, R.Φ n
      ≤ H c.γ R.Ep R.L R.A 0 + ∑ n ∈ range k, (max (R.P n) 0 + R.K n)
        + SA c (CΘ * c.M * √(c.Ds * De)) :=
  B_of_abs step hA hd (seamA_two hc B S W hC hv2 hDe)

/-- **甲の (C) の側**：(i)・段 4・①・計 6 と `b⁺_{n+1} ≤ 2(e_n + C_gg_n)` を (C) に入れた 1 本。 -/
theorem energyA_C {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    {C1 Cg δ : ℝ} (hCg : 0 ≤ Cg) (bp : ℕ → ℝ)
    (he : ∀ n < R.N, R.e n ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.h⁻¹ * R.vt n))
    (hv1 : ∑ n ∈ range R.N, R.vt n ≤ C1 * R.h)
    (step : ∀ n < R.N, R.Em (n + 1) + c.γ * R.L (n + 1) + R.Φ n
      = R.Ep n + c.γ * R.L n + R.P n + R.d n)
    (hL : ∀ n ≤ R.N, 2 * √(π * R.A n) - δ ≤ R.L n) (hE0 : 0 ≤ R.Ep 0)
    (hEm : ∀ n < R.N, 0 ≤ R.Em (n + 1)) (hb : ∀ n < R.N, 0 ≤ bp (n + 1))
    (hE : ∀ n < R.N, R.Ep (n + 1) ≤ (1 + bp (n + 1)) * R.Em (n + 1))
    (hb2 : ∀ n < R.N, bp (n + 1) ≤ 2 * (R.e n + Cg * R.g n)) :
    ∀ k ≤ R.N, H c.γ R.Ep R.L R.A k + c.γ * δ
      ≤ Real.exp (SaB c C1 Cg (Bth c)) * (H c.γ R.Ep R.L R.A 0 + c.γ * δ
        + ∑ n ∈ range k, pn c.γ R.A R.Φ R.P R.d n) := by
  intro k hk
  have s1 : ∑ n ∈ range k, bp (n + 1) ≤ SaB c C1 Cg (Bth c) := by
    calc ∑ n ∈ range k, bp (n + 1) ≤ ∑ n ∈ range R.N, bp (n + 1) :=
          sum_mono (f := fun n => bp (n + 1)) hk hb
      _ ≤ ∑ n ∈ range R.N, 2 * (R.e n + Cg * R.g n) :=
          sum_le_sum fun n hn => hb2 n (mem_range.mp hn)
      _ ≤ SaB c C1 Cg (Bth c) := Sa_le hc B hCg (cube_A hc B S) he hv1
  have h0 : 0 ≤ H c.γ R.Ep R.L R.A 0 + c.γ * δ := by
    have l := hL 0 (Nat.zero_le _)
    have m : 0 ≤ c.γ * (R.L 0 - 2 * √(π * R.A 0) + δ) := mul_nonneg hc.γ (by linarith)
    unfold H
    linarith
  have key := sum_C (A := R.A) (δ := δ) bp k hc.γ (fun n hn => step n (by omega))
    (fun n hn => hL (n + 1) (by omega)) (fun n hn => hEm n (by omega))
    (fun n hn => hb n (by omega)) (fun n hn => hE n (by omega))
  exact key.trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr s1)
    (add_nonneg h0 (sum_nonneg fun n _ => pn_nonneg _ _ _ _ _ n)))

/-- 同、`b⁺` を置かない形：計 9（`e_n + C_gg_n ≤ ½`）と `E⁺ − E⁻ ≤ (e_n + C_gg_n)E⁺` から（`ratio_of_half`）。 -/
theorem energyA_C_half {c : Consts} (hc : c.Valid) {R : Run} (B : Base c R) (S : StageA c R)
    {C1 Cg δ : ℝ} (hCg : 0 ≤ Cg) (he0 : ∀ n < R.N, 0 ≤ R.e n)
    (he : ∀ n < R.N, R.e n ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.h⁻¹ * R.vt n))
    (hv1 : ∑ n ∈ range R.N, R.vt n ≤ C1 * R.h)
    (step : ∀ n < R.N, R.Em (n + 1) + c.γ * R.L (n + 1) + R.Φ n
      = R.Ep n + c.γ * R.L n + R.P n + R.d n)
    (hL : ∀ n ≤ R.N, 2 * √(π * R.A n) - δ ≤ R.L n) (hE0 : 0 ≤ R.Ep 0)
    (hEm : ∀ n < R.N, 0 ≤ R.Em (n + 1)) (hhalf : ∀ n < R.N, R.e n + Cg * R.g n ≤ 1 / 2)
    (hgap : ∀ n < R.N, R.Ep (n + 1) - R.Em (n + 1) ≤ (R.e n + Cg * R.g n) * R.Ep (n + 1)) :
    ∀ k ≤ R.N, H c.γ R.Ep R.L R.A k + c.γ * δ
      ≤ Real.exp (SaB c C1 Cg (Bth c)) * (H c.γ R.Ep R.L R.A 0 + c.γ * δ
        + ∑ n ∈ range k, pn c.γ R.A R.Φ R.P R.d n) := by
  have x0 : ∀ n < R.N, 0 ≤ R.e n + Cg * R.g n := fun n hn =>
    add_nonneg (he0 n hn) (mul_nonneg hCg (B.g0 n hn))
  have bq : ∀ n, (fun m : ℕ => 2 * (R.e (m - 1) + Cg * R.g (m - 1))) (n + 1)
      = 2 * (R.e n + Cg * R.g n) := fun n => by
    simp only [Nat.add_sub_cancel]
  refine energyA_C hc B S hCg (fun m : ℕ => 2 * (R.e (m - 1) + Cg * R.g (m - 1))) he hv1 step hL
    hE0 hEm (fun n hn => ?_) (fun n hn => ?_) (fun n _ => (bq n).le)
  · show 0 ≤ 2 * (R.e (n + 1 - 1) + Cg * R.g (n + 1 - 1))
    rw [Nat.add_sub_cancel]
    exact mul_nonneg (by norm_num) (x0 n hn)
  · show R.Ep (n + 1) ≤ (1 + 2 * (R.e (n + 1 - 1) + Cg * R.g (n + 1 - 1))) * R.Em (n + 1)
    rw [Nat.add_sub_cancel]
    exact ratio_of_half (x0 n hn) (hhalf n hn) (hgap n hn) (hEm n hn)

/-! ## 8. 空でない例 -/

/-- 例の定数（全部 1）。 -/
def exC : Consts := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1⟩

/-- 例の数列：歩 1 つ、`h = τ = 1`、`θ = η = ϑ = 1`、`E⁺ = 3/2`、`E⁻ = 1`（`s = ½`）、`Φ = ½`。CREST の走りではない。 -/
def exR : Run where
  h := 1
  τ := 1
  N := 1
  Ep := fun _ => 3 / 2
  Em := fun _ => 1
  L := fun _ => 1
  A := fun _ => 0
  Φ := fun _ => 1 / 2
  P := fun _ => 0
  d := fun _ => 0
  K := fun _ => 0
  θ := fun _ => 1
  η := fun _ => 1
  vt := fun _ => 1
  g := fun _ => 1 / 8
  e := fun _ => 1 / 4
  sm := fun _ => 1
  Ym := fun _ => 1
  Y1m := fun _ => 1
  Y := fun _ => 1
  Y1 := fun _ => 1

theorem pw_one : pw 1 1 = 3 := by
  rw [pw_eq]
  norm_num

theorem exC_valid : exC.Valid where
  γ := zero_le_one
  κ := zero_lt_one
  C3 := zero_le_one
  C4 := zero_le_one
  Cη := zero_le_one
  M := zero_le_one

theorem exBase : Base exC exR where
  h_pos := zero_lt_one
  h_le := le_refl (1:ℝ)
  τ_eq := by
    show (1:ℝ) = 1 * 1 ^ 2
    norm_num
  horizon := by
    show ((1:ℕ):ℝ) * 1 ≤ 1
    norm_num
  θ0 := fun _ _ => zero_le_one
  η0 := fun _ _ => zero_le_one
  η_le := fun _ _ => by
    show (1:ℝ) ≤ 1 * 1 ^ (2 / 29 : ℝ)
    simp
  vt0 := fun _ _ => zero_le_one
  g0 := fun _ _ => by
    show (0:ℝ) ≤ 1 / 8
    norm_num
  g_sum := by
    show ∑ _n ∈ range 1, (1 / 8 : ℝ) ≤ 1
    rw [sum_range_one]
    norm_num
  Y0 := fun _ _ => zero_le_one
  Y_le := fun _ _ => le_refl (1:ℝ)
  Y10 := fun _ _ => zero_le_one

theorem exStage : StageA exC exR where
  θ_le := fun _ _ => by
    show (1:ℝ) ≤ 1 / 1 * 1
    norm_num
  sup3 := fun _ _ => by
    show (1:ℝ) ^ 3 ≤ 1 * 1⁻¹ * 1 * 1 ^ 2
    norm_num
  Ym_le := fun _ _ => le_refl (1:ℝ)
  diss := by
    show ∑ _n ∈ range 1, (1:ℝ) * 1 ^ 2 ≤ 1
    rw [sum_range_one]
    norm_num

theorem exSeam : SeamA exC exR where
  row := fun _ _ => by
    show |(3 / 2 : ℝ) - 1| ≤ 1 * (1 ^ 3 + pw 1 1 + 1 / 8) * 1 ^ 2 + 1 * 1 * 1 * 1
    rw [pw_one, abs_of_pos (by norm_num : (0:ℝ) < 3 / 2 - 1)]
    norm_num

/-- **空でない事（甲）**：`energyA_one`・`energyA_two`・`energyA_C_half` の仮定が全部成り、
歩の数が 1 以上で、`θ`・`s` が 0 でない数列が在る（`C₁ = C₂ = C_Θ = D_端 = C_g = 1`、`δ̄ = 0`）。 -/
theorem nonvacuous : ∃ (c : Consts) (R : Run), c.Valid ∧ Base c R ∧ StageA c R ∧ SeamA c R
    ∧ 0 < R.N ∧ R.θ 0 ≠ 0 ∧ seam R.Ep R.Em 1 ≠ 0
    ∧ (∑ n ∈ range R.N, R.vt n ≤ 1 * R.h)
    ∧ (∀ n < R.N, R.Y1 (n + 1) ≤ 1 * R.h⁻¹ * R.Y (n + 1))
    ∧ (∀ n < R.N, R.vt n ≤ 1 * R.τ * R.Y1m n)
    ∧ (∑ n ∈ range R.N, R.τ * R.Y1 (n + 1) ^ 2 ≤ 1)
    ∧ (∀ n < R.N, R.Em (n + 1) + c.γ * R.L (n + 1) + R.Φ n
        = R.Ep n + c.γ * R.L n + R.P n + R.d n)
    ∧ (∀ n ≤ R.N, R.A n = R.A 0) ∧ (∀ n < R.N, R.d n ≤ R.K n)
    ∧ (∀ n < R.N, 0 ≤ R.e n)
    ∧ (∀ n < R.N, R.e n ≤ c.C3 * (R.θ n ^ 3 + pw (R.θ n) (R.η n) + R.h⁻¹ * R.vt n))
    ∧ (∀ n ≤ R.N, 2 * √(π * R.A n) - 0 ≤ R.L n) ∧ 0 ≤ R.Ep 0 ∧ (∀ n < R.N, 0 ≤ R.Em (n + 1))
    ∧ (∀ n < R.N, R.e n + 1 * R.g n ≤ 1 / 2)
    ∧ (∀ n < R.N, R.Ep (n + 1) - R.Em (n + 1) ≤ (R.e n + 1 * R.g n) * R.Ep (n + 1)) := by
  refine ⟨exC, exR, exC_valid, exBase, exStage, exSeam, ?_, ?_, ?_, ?_, fun n _ => ?_,
    fun n _ => ?_, ?_, fun n _ => ?_, fun n _ => rfl, fun n _ => le_refl (0:ℝ), fun n _ => ?_,
    fun n _ => ?_, fun n _ => ?_, ?_, fun n _ => zero_le_one, fun n _ => ?_, fun n _ => ?_⟩
  · show 0 < 1
    norm_num
  · show (1:ℝ) ≠ 0
    norm_num
  · show (3 / 2 : ℝ) - 1 ≠ 0
    norm_num
  · show ∑ _n ∈ range 1, (1:ℝ) ≤ 1 * 1
    rw [sum_range_one]
    norm_num
  · show (1:ℝ) ≤ 1 * 1⁻¹ * 1
    norm_num
  · show (1:ℝ) ≤ 1 * 1 * 1
    norm_num
  · show ∑ _n ∈ range 1, (1:ℝ) * 1 ^ 2 ≤ 1
    rw [sum_range_one]
    norm_num
  · show (1:ℝ) + 1 * 1 + 1 / 2 = 3 / 2 + 1 * 1 + 0 + 0
    norm_num
  · show (0:ℝ) ≤ 1 / 4
    norm_num
  · show (1 / 4 : ℝ) ≤ 1 * (1 ^ 3 + pw 1 1 + 1⁻¹ * 1)
    rw [pw_one]
    norm_num
  · show 2 * √(π * 0) - 0 ≤ (1:ℝ)
    norm_num [Real.sqrt_zero]
  · show (0:ℝ) ≤ 3 / 2
    norm_num
  · show (1 / 4 : ℝ) + 1 * (1 / 8) ≤ 1 / 2
    norm_num
  · show (3 / 2 : ℝ) - 1 ≤ (1 / 4 + 1 * (1 / 8)) * (3 / 2)
    norm_num

end

end CrestFormal.SeamSum

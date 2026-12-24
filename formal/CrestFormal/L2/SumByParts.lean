import Mathlib

/-! 研究 #684（L2 の対象 3）：離散の部分和分。
空間の側：ノート 187 の 5 節の補題 (K-c) の第 2 段の骨（真ん中で凍らせた核は 2 次の形で厳密に消え、残りは Schur）。
時間の側：同じ節の「予測の曲線」の補題の、隣り合う 2 歩の和への組み替え。
核の減り・凍らせた残りの大きさ・基底の Gram の下限は仮定で、CREST で成る事は含まない。 -/

namespace CrestFormal.L2.SumByParts

open scoped InnerProductSpace
open Finset

section Time

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- 時間の交互の和。端の項も全部書いた等式で、仮定は無い。 -/
theorem time_parts (w F : ℕ → E) (N : ℕ) :
    ∑ n ∈ range N, ⟪w (n + 1), F (n + 1)⟫_ℝ
      = 1 / 2 * ∑ n ∈ range N, ⟪w (n + 1), F (n + 1) + F n⟫_ℝ
        - 1 / 2 * ∑ n ∈ range N, ⟪w (n + 1) - w n, F n⟫_ℝ
        + 1 / 2 * ⟪w N, F N⟫_ℝ - 1 / 2 * ⟪w 0, F 0⟫_ℝ := by
  induction N with
  | zero => simp
  | succ N ih =>
    simp only [sum_range_succ, ih, inner_add_right, inner_sub_left]; ring

end Time

section Space

variable {ι : Type*} [Fintype ι]

/-- 対称な係数 × 反対称な核は、2 次の形で厳密に 0。番号の組は任意の有限の物（端つきの弧でもよい）。 -/
theorem skew_zero (α k : ι → ι → ℝ) (hα : ∀ i j, α i j = α j i) (hk : ∀ i j, k i j = -k j i)
    (d : ι → ℝ) : ∑ i, ∑ j, α i j * k i j * d i * d j = 0 := by
  have h : ∑ i, ∑ j, α i j * k i j * d i * d j = -∑ i, ∑ j, α i j * k i j * d i * d j := by
    conv_lhs => rw [sum_comm]
    rw [← sum_neg_distrib]
    refine sum_congr rfl fun i _ => ?_
    rw [← sum_neg_distrib]
    refine sum_congr rfl fun j _ => ?_
    rw [hα j i, hk j i]; ring
  linarith

/-- Schur の判定（2 次の形、対称でない核）。 -/
theorem schur (R e : ι → ι → ℝ) (B : ℝ) (he : ∀ i j, |R i j| ≤ e i j) (row : ∀ i, ∑ j, e i j ≤ B)
    (col : ∀ j, ∑ i, e i j ≤ B) (d : ι → ℝ) :
    |∑ i, ∑ j, R i j * d i * d j| ≤ B * ∑ i, d i ^ 2 := by
  have t : ∀ i j, |R i j * d i * d j| ≤ e i j * d i ^ 2 / 2 + e i j * d j ^ 2 / 2 := by
    intro i j
    have e0 : 0 ≤ e i j := (abs_nonneg _).trans (he i j)
    have y : |d i| * |d j| ≤ (d i ^ 2 + d j ^ 2) / 2 := by
      rw [← sq_abs (d i), ← sq_abs (d j)]; nlinarith [sq_nonneg (|d i| - |d j|)]
    calc |R i j * d i * d j| = |R i j| * (|d i| * |d j|) := by rw [abs_mul, abs_mul]; ring
      _ ≤ e i j * ((d i ^ 2 + d j ^ 2) / 2) := mul_le_mul (he i j) y (by positivity) e0
      _ = _ := by ring
  have s1 : ∑ i, ∑ j, e i j * d i ^ 2 / 2 ≤ B * (∑ i, d i ^ 2) / 2 := by
    rw [mul_sum, sum_div]
    refine sum_le_sum fun i _ => ?_
    rw [← sum_div, ← sum_mul]; gcongr; exact row i
  have s2 : ∑ i, ∑ j, e i j * d j ^ 2 / 2 ≤ B * (∑ i, d i ^ 2) / 2 := by
    rw [sum_comm, mul_sum, sum_div]
    refine sum_le_sum fun j _ => ?_
    rw [← sum_div, ← sum_mul]; gcongr; exact col j
  calc |∑ i, ∑ j, R i j * d i * d j| ≤ ∑ i, ∑ j, |R i j * d i * d j| :=
        (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i _ => abs_sum_le_sum_abs _ _)
    _ ≤ ∑ i, ∑ j, (e i j * d i ^ 2 / 2 + e i j * d j ^ 2 / 2) :=
        sum_le_sum fun i _ => sum_le_sum fun j _ => t i j
    _ ≤ B * ∑ i, d i ^ 2 := by
        simp only [sum_add_distrib]; linarith

end Space

section Periodic

variable {n : ℕ} [NeZero n]

/-- 周期の番号の距離（0 からの近い方）。 -/
def dist0 (k : ZMod n) : ℕ := k.valMinAbs.natAbs

theorem tail_sum {ρ : ℝ} (h0 : 0 ≤ ρ) (h1 : ρ < 1) (S : Finset ℕ) :
    ∑ j ∈ S, (1 + (j:ℝ)) * ρ ^ j ≤ 1 / (1 - ρ) ^ 2 := by
  have nr : ‖ρ‖ < 1 := by rwa [Real.norm_of_nonneg h0]
  have p : (0:ℝ) < 1 - ρ := by linarith
  have a := (hasSum_geometric_of_lt_one h0 h1).add (hasSum_coe_mul_geometric_of_norm_lt_one nr)
  have b : HasSum (fun j : ℕ => (1 + (j:ℝ)) * ρ ^ j) (1 / (1 - ρ) ^ 2) := by
    convert a using 1
    · funext j; ring
    · field_simp; ring
  exact sum_le_hasSum S (fun j _ => by positivity) b

/-- 指数で減る核の行の和は、番号の数 `n` に依らない。 -/
theorem decay_sum {ρ : ℝ} (h0 : 0 ≤ ρ) (h1 : ρ < 1) :
    ∑ k : ZMod n, (1 + (dist0 k : ℝ)) * ρ ^ dist0 k ≤ 2 / (1 - ρ) ^ 2 := by
  have inj := ZMod.injective_valMinAbs (n := n)
  have part : ∀ p : ZMod n → Prop, ∀ [DecidablePred p],
      (∀ x y, p x → p y → dist0 x = dist0 y → x = y) →
      ∑ k ∈ univ.filter p, (1 + (dist0 k : ℝ)) * ρ ^ dist0 k ≤ 1 / (1 - ρ) ^ 2 := by
    intro p _ hp
    have io : Set.InjOn (dist0 (n := n)) (univ.filter p : Finset (ZMod n)) := by
      intro x hx y hy e
      simp only [coe_filter, mem_univ, true_and, Set.mem_ofPred_eq] at hx hy
      exact hp x y hx hy e
    rw [← sum_image (f := fun j : ℕ => (1 + (j:ℝ)) * ρ ^ j) io]
    exact tail_sum h0 h1 _
  rw [← sum_filter_add_sum_filter_not univ (fun k : ZMod n => 0 ≤ k.valMinAbs)]
  have a := part (fun k => 0 ≤ k.valMinAbs) (fun x y hx hy e => inj (by
    simp only [dist0] at e; omega))
  have b := part (fun k => ¬ 0 ≤ k.valMinAbs) (fun x y hx hy e => inj (by
    simp only [dist0] at e; omega))
  calc _ ≤ 1 / (1 - ρ) ^ 2 + 1 / (1 - ρ) ^ 2 := add_le_add a b
    _ = _ := by ring

/-- (K-c) 第 2 段の骨。核 `R` が「対称な係数 `α` × 奇の核 `r(i−j)`」から `B(1+ℓ)ρ^ℓ` しか離れていなければ、
2 次の形は `2B/(1−ρ)²·Σd²` 以下。定数は節点の数に依らない。 -/
theorem commutator (R α : ZMod n → ZMod n → ℝ) (r : ZMod n → ℝ) {B ρ : ℝ} (hB : 0 ≤ B) (h0 : 0 ≤ ρ)
    (h1 : ρ < 1) (hα : ∀ i j, α i j = α j i) (hr : ∀ k, r (-k) = -r k)
    (hR : ∀ i j, |R i j - α i j * r (i - j)| ≤ B * ((1 + (dist0 (i - j) : ℝ)) * ρ ^ dist0 (i - j)))
    (d : ZMod n → ℝ) :
    |∑ i, ∑ j, R i j * d i * d j| ≤ 2 * B / (1 - ρ) ^ 2 * ∑ i, d i ^ 2 := by
  have z := skew_zero α (fun i j => r (i - j)) hα (fun i j => by rw [← hr, neg_sub]) d
  have e : ∑ i, ∑ j, R i j * d i * d j = ∑ i, ∑ j, (R i j - α i j * r (i - j)) * d i * d j := by
    simp only [sub_mul, sum_sub_distrib]; rw [z, sub_zero]
  have k := decay_sum (n := n) h0 h1
  have kB : B * ∑ k : ZMod n, (1 + (dist0 k : ℝ)) * ρ ^ dist0 k ≤ 2 * B / (1 - ρ) ^ 2 := by
    calc _ ≤ B * (2 / (1 - ρ) ^ 2) := by gcongr
      _ = _ := by ring
  rw [e]
  refine schur _ _ _ hR (fun i => ?_) (fun j => ?_) d
  · rw [← mul_sum]
    refine le_trans (le_of_eq ?_) kB
    congr 1
    exact (Equiv.subLeft i).sum_comp fun k : ZMod n => (1 + (dist0 k : ℝ)) * ρ ^ dist0 k
  · rw [← mul_sum]
    refine le_trans (le_of_eq ?_) kB
    congr 1
    exact (Equiv.subRight j).sum_comp fun k : ZMod n => (1 + (dist0 k : ℝ)) * ρ ^ dist0 k

/-- 次数の合わせ：`B = C₀A/H`（`H^{−2}` の核 × 番号 1 つ当たり `H` の替わり）と、差についての Gram の下限
`c/H·Σd² ≤ Q`（`Q = ‖∂_sν‖²`）から、`H` が消えて `|T₀| ≤ (2C₀/(c(1−ρ)²))·A·Q`。 -/
theorem commutator_scaled (R α : ZMod n → ZMod n → ℝ) (r : ZMod n → ℝ) {C0 A H c Q ρ : ℝ}
    (hC : 0 ≤ C0) (hA : 0 ≤ A) (hH : 0 < H) (hc : 0 < c) (h0 : 0 ≤ ρ) (h1 : ρ < 1)
    (hα : ∀ i j, α i j = α j i) (hr : ∀ k, r (-k) = -r k)
    (hR : ∀ i j, |R i j - α i j * r (i - j)|
      ≤ C0 * A / H * ((1 + (dist0 (i - j) : ℝ)) * ρ ^ dist0 (i - j)))
    (d : ZMod n → ℝ) (hgram : c / H * ∑ i, d i ^ 2 ≤ Q) :
    |∑ i, ∑ j, R i j * d i * d j| ≤ 2 * C0 / (c * (1 - ρ) ^ 2) * A * Q := by
  have p : (0:ℝ) < 1 - ρ := by linarith
  have h := commutator R α r (B := C0 * A / H) (by positivity) h0 h1 hα hr hR d
  calc _ ≤ 2 * (C0 * A / H) / (1 - ρ) ^ 2 * ∑ i, d i ^ 2 := h
    _ = 2 * C0 / (c * (1 - ρ) ^ 2) * A * (c / H * ∑ i, d i ^ 2) := by field_simp
    _ ≤ _ := by gcongr

end Periodic

/-- 係数の対称は外せない：係数を片方の番号の値 `a i` に取ると（真ん中でなく）、同じ奇の核でも 0 にならない。 -/
theorem one_sided_fails : ∃ (a d : ZMod 3 → ℤ) (r : ZMod 3 → ℤ), (∀ k, r (-k) = -r k) ∧
    ∑ i, ∑ j, a i * r (i - j) * d i * d j ≠ 0 :=
  ⟨![1, 0, 0], ![1, 1, 0], ![0, 1, -1], by decide, by decide⟩

/-- 仮定は空でない：`n = 3`・`α = 1`・奇で 0 でない核・`R` は凍らせた核そのもの（`B = 1`・`ρ = 1/2`）。 -/
theorem nonvacuous : ∃ r : ZMod 3 → ℝ, (∀ k, r (-k) = -r k) ∧ r 1 ≠ 0 ∧
    ∀ i j : ZMod 3, |(1 * r (i - j)) - 1 * r (i - j)|
      ≤ 1 * ((1 + (dist0 (i - j) : ℝ)) * (1 / 2) ^ dist0 (i - j)) := by
  refine ⟨fun k => ((![0, 1, -1] : ZMod 3 → ℤ) k : ℝ), ?_, ?_, ?_⟩
  · have h : ∀ k : ZMod 3, (![0, 1, -1] : ZMod 3 → ℤ) (-k) = -(![0, 1, -1] : ZMod 3 → ℤ) k := by decide
    intro k; simp only [h k, Int.cast_neg]
  · norm_num
  · intro i j; rw [sub_self, abs_zero]; positivity

end CrestFormal.L2.SumByParts

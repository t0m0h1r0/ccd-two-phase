import Mathlib.Analysis.Matrix.Order
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.NormNum.BigOperators

/-! 研究 #685 の波 1：有限の行列と有限の表の命題（A7・A8・B10・B11）。 -/

namespace CrestFormal.Finite

open Matrix

/-- A7：行の間に 1 本の厳密な従属 `cᵀC = 0`（`c ≠ 0`）が在れば、階数は行の数より 1 以上小さい。
原文は `c = (1,…,1)`（法線の行の和が正味の流束で 0）、行の数 `2Nc`。 -/
theorem rank_le_of_left_null {m n : Type*} [Fintype m] [Fintype n] (C : Matrix m n ℝ)
    (c : m → ℝ) (hc : c ≠ 0) (h : c ᵥ* C = 0) : C.rank ≤ Fintype.card m - 1 := by
  have hT : c ∈ LinearMap.ker Cᵀ.mulVecLin := by
    simp [mulVec_transpose, h]
  have hpos : 0 < Module.finrank ℝ (LinearMap.ker Cᵀ.mulVecLin) := by
    rw [Module.finrank_pos_iff_exists_ne_zero]
    exact ⟨⟨c, hT⟩, fun hz => hc (congrArg Subtype.val hz)⟩
  have key := LinearMap.finrank_range_add_finrank_ker Cᵀ.mulVecLin
  rw [Module.finrank_pi] at key
  rw [← rank_transpose C, Matrix.rank]
  omega

/-- 5 次の Lagrange の外挿の重み（節点 0..5 から、節点 `5 + d` へ。`d = 1, 2, 3`）。 -/
def weights : Fin 3 → Fin 6 → ℤ :=
  ![![-1, 6, -15, 20, -15, 6], ![-6, 35, -84, 105, -70, 21], ![-21, 120, -280, 336, -210, 56]]

/-- A8：重みは 5 次までの単項式を厳密に再現する（和 1 は `k = 0`）。 -/
theorem weights_reproduce (d : Fin 3) (k : Fin 6) :
    ∑ i : Fin 6, weights d i * (i.val : ℤ) ^ k.val = (5 + (d.val + 1 : ℤ)) ^ k.val := by
  revert d k
  decide

/-- 結びの行の係数：節点 `0..5` に `-e`、節点 `5 + d` に 1、間は 0。 -/
def lineCoef (d : Fin 3) (B : ℕ) : ℤ :=
  if h : B < 6 then -weights d ⟨B, h⟩ else if B = 5 + (d.val + 1) then 1 else 0

/-- `n_B`：`B` 以上の係数の部分和。 -/
def nB (d : Fin 3) (B : ℕ) : ℤ := ∑ B' ∈ Finset.Ico B (6 + (d.val + 1)), lineCoef d B'

/-- A8：`|n_B|` の最大は、`d = 1, 2, 3` で 10・55・181（上界と、達する `B` の在り）。 -/
theorem nB_max (d : Fin 3) :
    (∀ B < 6 + (d.val + 1), (nB d B).natAbs ≤ ![10, 55, 181] d) ∧
      ∃ B < 6 + (d.val + 1), (nB d B).natAbs = ![10, 55, 181] d := by
  revert d
  decide

/-- B10：`M₁` の階数が `M₀` より小さい時、エネルギー `xᵀM x` を全ての `x` で保つ線形の写しは無い。 -/
theorem no_energy_preserving_map {m n : Type*} [Fintype m] [Fintype n]
    (M0 : Matrix n n ℝ) (M1 : Matrix m m ℝ) (h0 : M0.PosSemidef) (hr : M1.rank < M0.rank) :
    ¬ ∃ L : Matrix m n ℝ, ∀ x : n → ℝ, (L *ᵥ x) ⬝ᵥ M1 *ᵥ (L *ᵥ x) = x ⬝ᵥ M0 *ᵥ x := by
  rintro ⟨L, hL⟩
  have hker : LinearMap.ker (M1 * L).mulVecLin ≤ LinearMap.ker M0.mulVecLin := by
    intro x hx
    rw [LinearMap.mem_ker, mulVecLin_apply] at hx ⊢
    have hz : x ⬝ᵥ M0 *ᵥ x = 0 := by
      rw [← hL x, mulVec_mulVec, hx, dotProduct_zero]
    exact h0.dotProduct_mulVec_zero_iff.mp (by simpa using hz)
  have k1 := LinearMap.finrank_range_add_finrank_ker (M1 * L).mulVecLin
  have k0 := LinearMap.finrank_range_add_finrank_ker M0.mulVecLin
  have hle := Submodule.finrank_mono hker
  have h1 : (M1 * L).rank ≤ M1.rank := rank_mul_le_left M1 L
  unfold Matrix.rank at h1 hr
  omega

/-- B11：周期の格子で、セルの定数の法線の成分が面で点ごとに連続なら、`x` の成分は行ごと、`y` の成分は
列ごとの定数。逆も成り、自由度はちょうど `n + n`（`n²·2` でない）。 -/
def rowColumnEquiv (n : ℕ) [NeZero n] :
    {c : (ZMod n → ZMod n → ℝ) × (ZMod n → ZMod n → ℝ) //
        (∀ i j, c.1 (i + 1) j = c.1 i j) ∧ (∀ i j, c.2 i (j + 1) = c.2 i j)}
      ≃ (ZMod n → ℝ) × (ZMod n → ℝ) where
  toFun c := (fun j => c.1.1 0 j, fun i => c.1.2 i 0)
  invFun r := ⟨(fun _ j => r.1 j, fun i _ => r.2 i), fun _ _ => rfl, fun _ _ => rfl⟩
  left_inv c := by
    have shift : ∀ f : ZMod n → ℝ, (∀ i, f (i + 1) = f i) → ∀ i, f i = f 0 := by
      intro f hf i
      have nat : ∀ k : ℕ, f (k : ZMod n) = f 0 := by
        intro k
        induction k with
        | zero => simp
        | succ k ih => rw [Nat.cast_succ, hf, ih]
      have := nat i.val
      rwa [ZMod.natCast_zmod_val] at this
    obtain ⟨⟨cx, cy⟩, hx, hy⟩ := c
    refine Subtype.ext (Prod.ext ?_ ?_)
    · funext i j
      exact (shift (fun i => cx i j) (fun i => hx i j) i).symm
    · funext i j
      exact (shift (fun j => cy i j) (fun j => hy i j) j).symm
  right_inv _ := rfl

end CrestFormal.Finite

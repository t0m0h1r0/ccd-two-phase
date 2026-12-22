import Mathlib.Analysis.Matrix.Order
import Mathlib.LinearAlgebra.Matrix.DotProduct

/-! 研究 #685 の波 3、B1：定理 あ-1（`design/640_a1_normal_side_conditions.md`）の芯。`h = 1`、界面 `s = 0`。
塊は各側 `m` 個の節点と界面の値。相 A の節点は `−θ − k`、相 B の節点は `(1−θ) + k`（`k < m`）。
モーメントは仮定に置かず、(A) の行の和と位置から計算する。 -/

namespace CrestFormal.Trapezoid

open Finset

/-- (A) の行の和（密度を除く）：界面の隣の節点は `(1+θ)/2`、ほかは 1。 -/
noncomputable def weight (θ : ℝ) (k : ℕ) : ℝ := if k = 0 then (1 + θ) / 2 else 1

/-- 片側の `Σ (距離) × (行の和)`。 -/
noncomputable def sideMoment (m : ℕ) (θ : ℝ) : ℝ := ∑ k ∈ range m, (θ + k) * weight θ k

/-- 片側の 1 次のモーメント：塊の外の面の位置 `θ + m − 1/2` まで積分した値より、ちょうど 1/8 小さい
（`m ≥ 1`、`θ` と `m` に依らない）。 -/
theorem sideMoment_eq (m : ℕ) (hm : 1 ≤ m) (θ : ℝ) :
    sideMoment m θ = (θ + m - 1 / 2) ^ 2 / 2 - 1 / 8 := by
  induction m, hm using Nat.le_induction with
  | base =>
    simp [sideMoment, weight]
    ring
  | succ n hn ih =>
    have h0 : n ≠ 0 := by omega
    rw [sideMoment, sum_range_succ, ← sideMoment, ih, weight, if_neg h0]
    push_cast
    ring

/-- 全体が 1 次の場 `u = b s` の上の (T) の左辺 `Q_J`：塊の外の流束の和は面の流束 `G = u²/2 − c b²` に
まとまる（仮定 (p1)）。`moment` は塊の `Σ s_i R_i`。 -/
noncomputable def QJ (ρA ρB ξL ξR c b moment : ℝ) : ℝ :=
  ρA * ((b * ξL) ^ 2 / 2 - c * b ^ 2) - ρB * ((b * ξR) ^ 2 / 2 - c * b ^ 2) + b ^ 2 * moment

/-- (A) の行の和が与える塊の 1 次のモーメント。 -/
noncomputable def blockMoment (m : ℕ) (ρA ρB θ : ℝ) : ℝ :=
  -(ρA * sideMoment m θ) + ρB * sideMoment m (1 - θ)

/-- 定理 あ-1 の芯：(T)（`Q_J = 0`）と (A)（行の和）を、全体が 1 次の場 1 つ（`b ≠ 0`）の上で同時に満たせば、
`(ρ_A − ρ_B)(1/8 − c) = 0`。`c` は内部の流束の定数。 -/
theorem incompatibility (m : ℕ) (hm : 1 ≤ m) (ρA ρB θ c b : ℝ) (hb : b ≠ 0)
    (hT : QJ ρA ρB (-(θ + m - 1 / 2)) ((1 - θ) + m - 1 / 2) c b (blockMoment m ρA ρB θ) = 0) :
    (ρA - ρB) * (1 / 8 - c) = 0 := by
  have e : QJ ρA ρB (-(θ + m - 1 / 2)) ((1 - θ) + m - 1 / 2) c b (blockMoment m ρA ρB θ)
      = b ^ 2 * ((ρA - ρB) * (1 / 8 - c)) := by
    rw [QJ, blockMoment, sideMoment_eq m hm, sideMoment_eq m hm]
    ring
  rw [e] at hT
  rcases mul_eq_zero.mp hT with h | h
  · exact absurd (pow_eq_zero_iff two_ne_zero |>.mp h) hb
  · exact h

/-- CCD の内部の定数 `c = 1/24`（ライブラリの 2 行から出る値。ここでは仮定）なら、同じ密度の時に限る。 -/
theorem equal_density (m : ℕ) (hm : 1 ≤ m) (ρA ρB θ b : ℝ) (hb : b ≠ 0)
    (hT : QJ ρA ρB (-(θ + m - 1 / 2)) ((1 - θ) + m - 1 / 2) (1 / 24) b (blockMoment m ρA ρB θ) = 0) :
    ρA = ρB := by
  rcases mul_eq_zero.mp (incompatibility m hm ρA ρB θ (1 / 24) b hb hT) with h | h
  · linarith
  · norm_num at h

/-- 対照（2 次の比較の模型、`c = 1/8`）：どの密度の組でも両立する。 -/
theorem control_compatible (m : ℕ) (hm : 1 ≤ m) (ρA ρB θ b : ℝ) :
    QJ ρA ρB (-(θ + m - 1 / 2)) ((1 - θ) + m - 1 / 2) (1 / 8) b (blockMoment m ρA ρB θ) = 0 := by
  rw [QJ, blockMoment, sideMoment_eq m hm, sideMoment_eq m hm]
  ring

open Matrix in
/-- 塊の形の行列との対応：`w = b·s`・`d = b·1` なら `wᵀ K d = b² Σ s_i R_i`（`R = K 1`。`K` は対称でなくてよい）。 -/
theorem block_form {ι : Type*} [Fintype ι] (K : Matrix ι ι ℝ) (s : ι → ℝ) (b : ℝ) :
    (b • s) ⬝ᵥ K *ᵥ (b • fun _ => (1 : ℝ)) = b ^ 2 * (s ⬝ᵥ K *ᵥ fun _ => 1) := by
  rw [mulVec_smul, smul_dotProduct, dotProduct_smul, smul_eq_mul, smul_eq_mul]
  ring

end CrestFormal.Trapezoid

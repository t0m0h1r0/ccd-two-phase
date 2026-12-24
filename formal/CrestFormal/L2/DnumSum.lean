import Mathlib

/-! 研究 #684（L2 の対象 1）：ノート 186 の 16.4 節（命題 E）・187 の 3.5 節の、`ΣD_num` の上下の界。
`D_num = ½‖w‖²`、`w = (1−P)(2y_m − y_n) = ζ′ + 2G + (1−P)g`（この等式は仮定。1 歩の恒等式の側）。
主の項は `Σ‖g‖²` で、`ζ′ + 2G` と `Pg` は 2 乗和の根の三角不等式でだけ入る。
`g` の大きさ（`τ²`）・`ζ′`・`G`・`Pg` の大きさは仮定で、証明していない。 -/

namespace CrestFormal.L2.DnumSum

open Finset

variable {E : Type*} [NormedAddCommGroup E]

/-- 歩についての 2 乗和の根。 -/
noncomputable def l2 (N : ℕ) (a : ℕ → E) : ℝ := √(∑ n ∈ range N, ‖a n‖ ^ 2)

theorem l2_eq (N : ℕ) (a : ℕ → E) : l2 N a = ‖(WithLp.toLp 2 fun i : Fin N => a i : PiLp 2 fun _ : Fin N => E)‖ := by
  rw [PiLp.norm_eq_of_L2, l2, ← Fin.sum_univ_eq_sum_range (fun n => ‖a n‖ ^ 2)]

theorem l2_add_le (N : ℕ) (a b : ℕ → E) : l2 N (fun n => a n + b n) ≤ l2 N a + l2 N b := by
  simp only [l2_eq]
  exact norm_add_le (WithLp.toLp 2 fun i : Fin N => a i : PiLp 2 fun _ : Fin N => E)
    (WithLp.toLp 2 fun i : Fin N => b i)

theorem l2_neg (N : ℕ) (a : ℕ → E) : l2 N (fun n => -a n) = l2 N a := by simp [l2]

theorem l2_nonneg (N : ℕ) (a : ℕ → E) : 0 ≤ l2 N a := Real.sqrt_nonneg _

theorem l2_sq (N : ℕ) (a : ℕ → E) : l2 N a ^ 2 = ∑ n ∈ range N, ‖a n‖ ^ 2 :=
  Real.sq_sqrt (sum_nonneg fun _ _ => sq_nonneg _)

variable [NormedSpace ℝ E]

/-- 上下の界：`|(Σ‖w‖²)^{1/2} − (Σ‖g‖²)^{1/2}| ≤ (Σ‖ζ′ + 2G‖²)^{1/2} + (Σ‖Pg‖²)^{1/2}`。
`pg n` は `P g n`（射影である事は使わない）。 -/
theorem root_bounds (N : ℕ) (w ζ G g pg : ℕ → E)
    (hw : ∀ n, w n = ζ n + (2:ℝ) • G n + (g n - pg n)) :
    |l2 N w - l2 N g| ≤ l2 N (fun n => ζ n + (2:ℝ) • G n) + l2 N pg := by
  have up : l2 N w ≤ l2 N g + (l2 N (fun n => ζ n + (2:ℝ) • G n) + l2 N pg) := by
    have e : w = fun n => g n + ((ζ n + (2:ℝ) • G n) + -pg n) := by funext n; rw [hw]; abel
    rw [e]
    refine (l2_add_le N _ _).trans (add_le_add le_rfl ((l2_add_le N _ _).trans ?_))
    rw [l2_neg]
  have dn : l2 N g ≤ l2 N w + (l2 N (fun n => ζ n + (2:ℝ) • G n) + l2 N pg) := by
    have e : g = fun n => w n + (-(ζ n + (2:ℝ) • G n) + pg n) := by funext n; rw [hw]; abel
    calc l2 N g = l2 N (fun n => w n + (-(ζ n + (2:ℝ) • G n) + pg n)) := by rw [← e]
      _ ≤ _ := by
        refine (l2_add_le N _ _).trans (add_le_add le_rfl ((l2_add_le N _ _).trans ?_))
        rw [l2_neg]
  rw [abs_le]; constructor <;> linarith

/-- 比の形：残りが主の項の根の `δ` 倍以下なら、`Σ‖w‖²`（＝`2ΣD_num`）は `Σ‖g‖²` の `(1 ∓ δ)²` 倍の間。
187 では主の項の根が `h³`、残りが `h^{3.5}` なので `δ = O(h^{1/2})`。 -/
theorem ratio (N : ℕ) (w ζ G g pg : ℕ → E) {δ : ℝ} (h1 : δ ≤ 1)
    (hw : ∀ n, w n = ζ n + (2:ℝ) • G n + (g n - pg n))
    (hδ : l2 N (fun n => ζ n + (2:ℝ) • G n) + l2 N pg ≤ δ * l2 N g) :
    (1 - δ) ^ 2 * ∑ n ∈ range N, ‖g n‖ ^ 2 ≤ ∑ n ∈ range N, ‖w n‖ ^ 2 ∧
      ∑ n ∈ range N, ‖w n‖ ^ 2 ≤ (1 + δ) ^ 2 * ∑ n ∈ range N, ‖g n‖ ^ 2 := by
  have b := abs_le.mp ((root_bounds N w ζ G g pg hw).trans hδ)
  have g0 := l2_nonneg N g
  rw [← l2_sq, ← l2_sq, ← mul_pow, ← mul_pow]
  constructor
  · exact pow_le_pow_left₀ (mul_nonneg (by linarith) g0) (by linarith [b.1]) 2
  · exact pow_le_pow_left₀ (l2_nonneg N w) (by linarith [b.2]) 2

/-- 前の版の `ΣD_num ≤ Ch⁸`（`h⁷`）が成らない事：主の項の根が `≥ A h³`、残りの根が `≤ B h^{3.5}`（`√h` で書く）なら、
`B√h ≤ A/2` の時 `Σ‖w‖² ≥ (A²/4) h⁶`。 -/
theorem lower_h6 (N : ℕ) (w ζ G g pg : ℕ → E) {h A B : ℝ} (hh : 0 ≤ h) (hA : 0 ≤ A)
    (hw : ∀ n, w n = ζ n + (2:ℝ) • G n + (g n - pg n)) (main : A * h ^ 3 ≤ l2 N g)
    (rest : l2 N (fun n => ζ n + (2:ℝ) • G n) + l2 N pg ≤ B * √h * h ^ 3) (small : B * √h ≤ A / 2) :
    A ^ 2 / 4 * h ^ 6 ≤ ∑ n ∈ range N, ‖w n‖ ^ 2 := by
  have b := (abs_le.mp (root_bounds N w ζ G g pg hw)).1
  have s : B * √h * h ^ 3 ≤ A / 2 * h ^ 3 := by gcongr
  have k : A / 2 * h ^ 3 ≤ l2 N w := by linarith
  calc A ^ 2 / 4 * h ^ 6 = (A / 2 * h ^ 3) ^ 2 := by ring
    _ ≤ l2 N w ^ 2 := pow_le_pow_left₀ (by positivity) k 2
    _ = _ := l2_sq N w

/-- 仮定は空でない：`ζ = G = 0`・`Pg = 0`・`g = w = 1`・`N = h = A = 1`・`B = 0`（主の項が 0 でない）。 -/
theorem nonvacuous : (∀ _n : ℕ, (1:ℝ) = 0 + (2:ℝ) • 0 + (1 - 0)) ∧
    (1:ℝ) * 1 ^ 3 ≤ l2 1 (fun _ => (1:ℝ)) ∧
    l2 1 (fun _ => (0:ℝ) + (2:ℝ) • 0) + l2 1 (fun _ => (0:ℝ)) ≤ 0 * √1 * 1 ^ 3 := by
  refine ⟨fun _ => by simp, by simp [l2], by simp [l2]⟩

end CrestFormal.L2.DnumSum

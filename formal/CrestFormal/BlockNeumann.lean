import Mathlib

/-! 研究 #685（B 7992501518 の 1・2）：2 組の成分ごとに抑えた誤りの作用素の Neumann の級数。
`x = (J, m)`（跳びと重みつきの平均）、`w = w_L w_H`。 -/

namespace CrestFormal.BlockNeumann

variable {J M : Type*} [NormedAddCommGroup J] [NormedSpace ℝ J] [CompleteSpace J]
  [NormedAddCommGroup M] [NormedSpace ℝ M] [CompleteSpace M]

/-- 成分ごとの大きさの不等式 `a ≤ b + ε [[1,2],[2w,1]] a` を解く。 -/
theorem solve2 {a1 a2 b1 b2 ε w : ℝ} (hε : 0 ≤ ε) (h1ε : ε < 1) (hw : 0 ≤ w)
    (hΔ : 0 < (1 - ε) ^ 2 - 4 * ε ^ 2 * w)
    (h1 : a1 ≤ b1 + ε * (a1 + 2 * a2)) (h2 : a2 ≤ b2 + ε * (2 * w * a1 + a2)) :
    a1 ≤ ((1 - ε) * b1 + 2 * ε * b2) / ((1 - ε) ^ 2 - 4 * ε ^ 2 * w) ∧
    a2 ≤ ((1 - ε) * b2 + 2 * ε * w * b1) / ((1 - ε) ^ 2 - 4 * ε ^ 2 * w) := by
  have p : 0 ≤ 1 - ε := by linarith
  have e1 : (1 - ε) * a1 ≤ b1 + 2 * ε * a2 := by linarith
  have e2 : (1 - ε) * a2 ≤ b2 + 2 * ε * w * a1 := by nlinarith
  refine ⟨?_, ?_⟩
  · rw [le_div_iff₀ hΔ]
    nlinarith [mul_le_mul_of_nonneg_left e1 p, mul_le_mul_of_nonneg_left e2 (by positivity : (0:ℝ) ≤ 2 * ε)]
  · rw [le_div_iff₀ hΔ]
    nlinarith [mul_le_mul_of_nonneg_left e2 p,
      mul_le_mul_of_nonneg_left e1 (by positivity : (0:ℝ) ≤ 2 * ε * w)]

/-- 重み `s` のノルム `s‖J‖ + ‖m‖` で `E` が `q < 1` 倍に縮むなら、`(1 − E) x = y` はただ 1 つ解ける。
`ε(s + 2w) ≤ q s`・`ε(2s + 1) ≤ q` で足りる（`s = √w` なら両方とも `q = ε(1 + 2√w)`）。 -/
theorem exists_unique_solution (E : J × M →L[ℝ] J × M) {ε w s q : ℝ} (hε : 0 ≤ ε) (hs : 0 < s)
    (hq0 : 0 ≤ q) (hq : q < 1) (c1 : ε * (s + 2 * w) ≤ q * s) (c2 : ε * (2 * s + 1) ≤ q)
    (b1 : ∀ x, ‖(E x).1‖ ≤ ε * (‖x.1‖ + 2 * ‖x.2‖))
    (b2 : ∀ x, ‖(E x).2‖ ≤ ε * (2 * w * ‖x.1‖ + ‖x.2‖)) (y : J × M) :
    ∃! x, x - E x = y := by
  set N : J × M → ℝ := fun x => s * ‖x.1‖ + ‖x.2‖ with hN
  have N0 : ∀ x, 0 ≤ N x := fun x => add_nonneg (mul_nonneg hs.le (norm_nonneg _)) (norm_nonneg _)
  have step : ∀ x, N (E x) ≤ q * N x := by
    intro x
    have h1 := mul_le_mul_of_nonneg_left (b1 x) hs.le
    have h2 := b2 x
    have k1 := mul_le_mul_of_nonneg_right c1 (norm_nonneg x.1)
    have k2 := mul_le_mul_of_nonneg_right c2 (norm_nonneg x.2)
    simp only [hN]
    nlinarith
  have pow : ∀ n x, N ((E ^ n) x) ≤ q ^ n * N x := by
    intro n
    induction n with
    | zero => intro x; simp
    | succ n ih =>
      intro x
      rw [pow_succ', ContinuousLinearMap.mul_apply, pow_succ', mul_assoc]
      exact (step _).trans (mul_le_mul_of_nonneg_left (ih x) hq0)
  -- ノルムは `N` と同値なので、級数 `Σ Eⁿ y` は収束する
  have bound : ∀ n, ‖(E ^ n) y‖ ≤ q ^ n * (N y * (1 / s + 1)) := by
    intro n
    have h := pow n y
    have a : ‖((E ^ n) y).1‖ ≤ N ((E ^ n) y) / s := by
      rw [le_div_iff₀ hs]; simp only [hN]; nlinarith [norm_nonneg ((E ^ n) y).2]
    have b : ‖((E ^ n) y).2‖ ≤ N ((E ^ n) y) := by
      simp only [hN]; nlinarith [mul_nonneg hs.le (norm_nonneg ((E ^ n) y).1)]
    have c : ‖(E ^ n) y‖ ≤ N ((E ^ n) y) * (1 / s + 1) := by
      rw [Prod.norm_def, mul_add, mul_one, mul_one_div]
      exact max_le (a.trans (le_add_of_nonneg_right (N0 _)))
        (b.trans (le_add_of_nonneg_left (div_nonneg (N0 _) hs.le)))
    calc ‖(E ^ n) y‖ ≤ N ((E ^ n) y) * (1 / s + 1) := c
      _ ≤ (q ^ n * N y) * (1 / s + 1) := by
          exact mul_le_mul_of_nonneg_right h (by positivity)
      _ = q ^ n * (N y * (1 / s + 1)) := by ring
  have sm : Summable fun n => (E ^ n) y :=
    Summable.of_norm_bounded ((summable_geometric_of_lt_one hq0 hq).mul_right _) bound
  have sol : (∑' n, (E ^ n) y) - E (∑' n, (E ^ n) y) = y := by
    have h1 : E (∑' n, (E ^ n) y) = ∑' n, (E ^ (n + 1)) y := by
      rw [E.map_tsum sm]
      exact tsum_congr fun n => by rw [pow_succ', ContinuousLinearMap.mul_apply]
    rw [h1, sm.tsum_eq_zero_add]
    simp
  refine ⟨_, sol, fun x hx => ?_⟩
  set d := x - ∑' n, (E ^ n) y with hd
  have fix : E d = d := by
    have : d - E d = 0 := by
      have e : d - E d = (x - E x) - ((∑' n, (E ^ n) y) - E (∑' n, (E ^ n) y)) := by
        rw [hd, map_sub]; abel
      rw [e, hx, sol, sub_self]
    exact (sub_eq_zero.mp this).symm
  have nd : N d ≤ q * N d := by
    conv_lhs => rw [← fix]
    exact step d
  have z : N d = 0 := le_antisymm (by nlinarith [N0 d]) (N0 d)
  have z1 : ‖d.1‖ = 0 := by
    simp only [hN] at z
    nlinarith [norm_nonneg d.1, norm_nonneg d.2, mul_nonneg hs.le (norm_nonneg d.1)]
  have z2 : ‖d.2‖ = 0 := by
    simp only [hN, z1, mul_zero, zero_add] at z; exact z
  have : d = 0 := Prod.ext (norm_eq_zero.mp z1) (norm_eq_zero.mp z2)
  exact sub_eq_zero.mp this

end CrestFormal.BlockNeumann

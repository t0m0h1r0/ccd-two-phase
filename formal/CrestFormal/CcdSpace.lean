import Mathlib.Analysis.Matrix.Order
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-! 研究 #685 の波 2 の (1)：CCD（Chu & Fan の 1 階・2 階の結合コンパクト差分）の内部の 2 行と、空間 `S` のつながり。
節点の jet は `f`（値）・`g = h f'`・`q = h² f''`。基底の節点の jet は（左の節点 `i−2` から）
値 `(2,40,96,40,2)/180`・`g = (9,72,0,−72,−9)/180`・`q = (33,48,−162,48,33)/180`（ノート 180）。 -/

namespace CrestFormal.CcdSpace

variable {n : ℕ}

/-- CCD の内部の 1 行目（`h` を掛けた形）。 -/
def Row1 (f g q : ZMod n → ℝ) : Prop :=
  ∀ i, 7 / 16 * (g (i - 1) + g (i + 1)) + g i - 1 / 16 * (q (i + 1) - q (i - 1))
    = 15 / 16 * (f (i + 1) - f (i - 1))

/-- CCD の内部の 2 行目（`h²` を掛けた形）。 -/
def Row2 (f g q : ZMod n → ℝ) : Prop :=
  ∀ i, -(1 / 8) * (q (i - 1) + q (i + 1)) + q i + 9 / 8 * (g (i + 1) - g (i - 1))
    = 3 * (f (i - 1) - 2 * f i + f (i + 1))

/-- 係数 `c` の `S` の元の、節点の値。 -/
noncomputable def jetF (c : ZMod n → ℝ) (i : ZMod n) : ℝ :=
  (2 * c (i + 2) + 40 * c (i + 1) + 96 * c i + 40 * c (i - 1) + 2 * c (i - 2)) / 180

/-- 節点の `h f'`。 -/
noncomputable def jetG (c : ZMod n → ℝ) (i : ZMod n) : ℝ :=
  (9 * c (i + 2) + 72 * c (i + 1) - 72 * c (i - 1) - 9 * c (i - 2)) / 180

/-- 節点の `h² f''`。 -/
noncomputable def jetQ (c : ZMod n → ℝ) (i : ZMod n) : ℝ :=
  (33 * c (i + 2) + 48 * c (i + 1) - 162 * c i + 48 * c (i - 1) + 33 * c (i - 2)) / 180

/-- `S` の全ての元の節点の jet は、CCD の内部の 2 行を満たす（周期、どの `n` でも）。 -/
theorem space_satisfies_rows (c : ZMod n → ℝ) :
    Row1 (jetF c) (jetG c) (jetQ c) ∧ Row2 (jetF c) (jetG c) (jetQ c) := by
  have a : ∀ i : ZMod n, i - 1 + 2 = i + 1 ∧ i - 1 + 1 = i ∧ i - 1 - 1 = i - 2 ∧ i - 1 - 2 = i - 3 ∧
      i + 1 + 2 = i + 3 ∧ i + 1 + 1 = i + 2 ∧ i + 1 - 1 = i ∧ i + 1 - 2 = i - 1 := by
    intro i; refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> ring
  constructor <;> intro i <;>
    obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8⟩ := a i <;>
    simp only [jetF, jetG, jetQ, h1, h2, h3, h4, h5, h6, h7, h8] <;> ring

/-- 対角が勝つ周期の漸化式は、自明な解しか持たない。 -/
theorem dominant_zero [NeZero n] (x : ZMod n → ℝ) (d a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 2 * a + 2 * b < d)
    (h : ∀ i, d * x i + a * (x (i + 1) + x (i - 1)) + b * (x (i + 2) + x (i - 2)) = 0) :
    x = 0 := by
  obtain ⟨m, _, hm⟩ := Finset.exists_max_image Finset.univ (fun i => |x i|)
    ⟨(0 : ZMod n), Finset.mem_univ _⟩
  have hle : ∀ i, |x i| ≤ |x m| := fun i => hm i (Finset.mem_univ _)
  have h1 : d * |x m| ≤ (2 * a + 2 * b) * |x m| := by
    have e : d * x m = -(a * (x (m + 1) + x (m - 1)) + b * (x (m + 2) + x (m - 2))) := by
      linarith [h m]
    have hd0 : 0 ≤ d := by linarith
    calc d * |x m| = |d * x m| := by rw [abs_mul, abs_of_nonneg hd0]
      _ = |a * (x (m + 1) + x (m - 1)) + b * (x (m + 2) + x (m - 2))| := by rw [e, abs_neg]
      _ ≤ |a * (x (m + 1) + x (m - 1))| + |b * (x (m + 2) + x (m - 2))| := abs_add_le _ _
      _ = a * |x (m + 1) + x (m - 1)| + b * |x (m + 2) + x (m - 2)| := by
          rw [abs_mul, abs_mul, abs_of_nonneg ha, abs_of_nonneg hb]
      _ ≤ a * (|x m| + |x m|) + b * (|x m| + |x m|) := by
          gcongr
          · exact le_trans (abs_add_le _ _) (add_le_add (hle _) (hle _))
          · exact le_trans (abs_add_le _ _) (add_le_add (hle _) (hle _))
      _ = (2 * a + 2 * b) * |x m| := by ring
  have h0 : |x m| = 0 := by
    have := abs_nonneg (x m)
    nlinarith
  funext i
  exact abs_nonpos_iff.mp (h0 ▸ hle i)

/-- 周期の CCD の 2 行は、値 `f` に対して `(g, q)` を高々 1 つしか持たない（斉次の解は 0）。 -/
theorem rows_homogeneous [NeZero n] (g q : ZMod n → ℝ) (h1 : Row1 0 g q) (h2 : Row2 0 g q) :
    g = 0 ∧ q = 0 := by
  have s : ∀ i : ZMod n, i - 1 - 1 = i - 2 ∧ i - 1 + 1 = i ∧ i + 1 - 1 = i ∧ i + 1 + 1 = i + 2 := by
    intro i; refine ⟨?_, ?_, ?_, ?_⟩ <;> ring
  have r1 : ∀ i : ZMod n, 7 / 16 * (g (i - 1) + g (i + 1)) + g i - 1 / 16 * (q (i + 1) - q (i - 1)) = 0 := by
    intro i; simpa using h1 i
  have r2 : ∀ i : ZMod n, -(1 / 8) * (q (i - 1) + q (i + 1)) + q i + 9 / 8 * (g (i + 1) - g (i - 1)) = 0 := by
    intro i; simpa using h2 i
  constructor
  · refine dominant_zero g 48 20 1 (by norm_num) zero_le_one (by norm_num) fun i => ?_
    obtain ⟨a, b, c, d⟩ := s i
    have x1 := r1 i; have x2 := r1 (i - 1); have x3 := r1 (i + 1)
    have y2 := r2 (i - 1); have y3 := r2 (i + 1)
    rw [a, b] at x2 y2; rw [c, d] at x3 y3
    linear_combination (64 : ℝ) * x1 - 8 * (x2 + x3) - 4 * y2 + 4 * y3
  · refine dominant_zero q 48 20 1 (by norm_num) zero_le_one (by norm_num) fun i => ?_
    obtain ⟨a, b, c, d⟩ := s i
    have y1 := r2 i; have y2 := r2 (i - 1); have y3 := r2 (i + 1)
    have x2 := r1 (i - 1); have x3 := r1 (i + 1)
    rw [a, b] at x2 y2; rw [c, d] at x3 y3
    linear_combination (64 : ℝ) * y1 + 28 * (y2 + y3) + 72 * x2 - 72 * x3

/-- 節点の値の作用素（線形）。 -/
noncomputable def valueMap : (ZMod n → ℝ) →ₗ[ℝ] (ZMod n → ℝ) where
  toFun := jetF
  map_add' x y := by funext i; simp only [jetF, Pi.add_apply]; ring
  map_smul' t x := by funext i; simp only [jetF, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring

/-- どんな周期の節点の値も、`S` の元の値に取れる（96 > 2·40 + 2·2）。 -/
theorem values_surjective [NeZero n] (f : ZMod n → ℝ) : ∃ c, jetF c = f := by
  have inj : Function.Injective (valueMap (n := n)) := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro x hx
    refine dominant_zero x 96 40 2 (by norm_num) (by norm_num) (by norm_num) fun i => ?_
    have := congrFun hx i
    simp only [valueMap, LinearMap.coe_mk, AddHom.coe_mk, jetF, Pi.zero_apply] at this
    linarith
  obtain ⟨c, hc⟩ := (LinearMap.injective_iff_surjective.mp inj) f
  exact ⟨c, hc⟩

/-- 係数は節点の値でただ 1 つに決まる。 -/
theorem values_injective [NeZero n] (c d : ZMod n → ℝ) (h : jetF c = jetF d) : c = d := by
  have z : c - d = 0 := by
    refine dominant_zero (c - d) 96 40 2 (by norm_num) (by norm_num) (by norm_num) fun i => ?_
    have := congrFun h i
    simp only [jetF] at this
    simp only [Pi.sub_apply]
    linarith
  exact sub_eq_zero.mp z

/-- 逆：周期の CCD の 2 行を満たす節点の jet は、全て `S` の元の jet。 -/
theorem rows_solution_in_space [NeZero n] (f g q : ZMod n → ℝ) (h1 : Row1 f g q) (h2 : Row2 f g q) :
    ∃ c, jetF c = f ∧ jetG c = g ∧ jetQ c = q := by
  obtain ⟨c, hc⟩ := values_surjective f
  have s := space_satisfies_rows c
  have d1 : Row1 0 (g - jetG c) (q - jetQ c) := by
    intro i
    have a := h1 i; have b := s.1 i
    rw [hc] at b
    simp only [Pi.sub_apply, Pi.zero_apply, sub_zero, mul_zero]
    linear_combination a - b
  have d2 : Row2 0 (g - jetG c) (q - jetQ c) := by
    intro i
    have a := h2 i; have b := s.2 i
    rw [hc] at b
    simp only [Pi.sub_apply, Pi.zero_apply, sub_zero, mul_zero, add_zero]
    linear_combination a - b
  obtain ⟨eg, eq⟩ := rows_homogeneous _ _ d1 d2
  exact ⟨c, hc, (sub_eq_zero.mp eg).symm, (sub_eq_zero.mp eq).symm⟩

end CrestFormal.CcdSpace

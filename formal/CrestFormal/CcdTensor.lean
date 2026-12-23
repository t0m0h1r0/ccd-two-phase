import CrestFormal.CcdField
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Pi

/-! 研究 #685 の (31)（B 7978245994、命題の形 E 7978289388）：周期の 2 次元のテンソル積の CCD の補間。 -/

namespace CrestFormal.CcdTensor

open CrestFormal.CcdSpace CrestFormal.CcdConv CrestFormal.CcdField

variable {n : ℕ} [NeZero n]

/-- CCD の 2 行の左辺と右辺。 -/
noncomputable def lhs : (ZMod n → ℝ) × (ZMod n → ℝ) →ₗ[ℝ] (ZMod n → ℝ) × (ZMod n → ℝ) where
  toFun p := (fun i => 7 / 16 * (p.1 (i - 1) + p.1 (i + 1)) + p.1 i - 1 / 16 * (p.2 (i + 1) - p.2 (i - 1)),
    fun i => -(1 / 8) * (p.2 (i - 1) + p.2 (i + 1)) + p.2 i + 9 / 8 * (p.1 (i + 1) - p.1 (i - 1)))
  map_add' p q := by
    ext i <;> simp only [Prod.fst_add, Prod.snd_add, Pi.add_apply] <;> ring
  map_smul' c p := by
    ext i <;> simp only [Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply] <;> ring

noncomputable def rhs : (ZMod n → ℝ) →ₗ[ℝ] (ZMod n → ℝ) × (ZMod n → ℝ) where
  toFun f := (fun i => 15 / 16 * (f (i + 1) - f (i - 1)), fun i => 3 * (f (i - 1) - 2 * f i + f (i + 1)))
  map_add' p q := by
    ext i <;> simp only [Prod.fst_add, Prod.snd_add, Pi.add_apply] <;> ring
  map_smul' c p := by
    ext i <;> simp only [Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply] <;> ring

theorem lhs_injective : Function.Injective (lhs (n := n)) := by
  rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
  intro p h
  have h1 := congrArg Prod.fst h
  have h2 := congrArg Prod.snd h
  have b := inverse_bound p.1 p.2 0 0 0 0 0 (fun i => by have := congrFun h1 i; simpa [lhs] using this)
    (fun i => by have := congrFun h2 i; simpa [lhs] using this) (by simp) (by simp) (by simp)
  refine Prod.ext (funext fun i => ?_) (funext fun i => ?_)
  · have := b.1 i; simpa using this
  · have := b.2 i; simpa using this

noncomputable def solve : ((ZMod n → ℝ) × (ZMod n → ℝ)) ≃ₗ[ℝ] ((ZMod n → ℝ) × (ZMod n → ℝ)) :=
  LinearEquiv.ofInjectiveEndo (lhs (n := n)) lhs_injective

/-- 節点の値からの jet（`g = h f′`、`q = h² f″` の近似）。 -/
noncomputable def jet : (ZMod n → ℝ) →ₗ[ℝ] (ZMod n → ℝ) × (ZMod n → ℝ) :=
  (solve (n := n)).symm.toLinearMap ∘ₗ rhs

theorem jet_eq (f : ZMod n → ℝ) : lhs (jet f) = rhs f :=
  (solve (n := n)).apply_symm_apply (rhs f)

theorem jet_rows (f : ZMod n → ℝ) : Row1 f (jet f).1 (jet f).2 ∧ Row2 f (jet f).1 (jet f).2 :=
  ⟨fun i => congrFun (congrArg Prod.fst (jet_eq f)) i, fun i => congrFun (congrArg Prod.snd (jet_eq f)) i⟩

/-- 区間 `i` の `s ∈ [0,1]` の補間の値（節点の値の線形の式）。 -/
noncomputable def I (i : ZMod n) (s : ℝ) : (ZMod n → ℝ) →ₗ[ℝ] ℝ where
  toFun f := H (f i) ((jet f).1 i) ((jet f).2 i) (f (i + 1)) ((jet f).1 (i + 1)) ((jet f).2 (i + 1)) s
  map_add' p q := by
    simp only [map_add, Prod.fst_add, Prod.snd_add, Pi.add_apply, H]; ring
  map_smul' c p := by
    simp only [map_smul, Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, H]; ring

/-- `s` の微分（`x` の微分はこれを `h` で割る）。 -/
noncomputable def I1 (i : ZMod n) (s : ℝ) : (ZMod n → ℝ) →ₗ[ℝ] ℝ where
  toFun f := H1 (f i) ((jet f).1 i) ((jet f).2 i) (f (i + 1)) ((jet f).1 (i + 1)) ((jet f).2 (i + 1)) s
  map_add' p q := by
    simp only [map_add, Prod.fst_add, Prod.snd_add, Pi.add_apply, H1]; ring
  map_smul' c p := by
    simp only [map_smul, Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, H1]; ring

theorem hasDerivAt_I (i : ZMod n) (f : ZMod n → ℝ) (s : ℝ) : HasDerivAt (fun s => I i s f) (I1 i s f) s :=
  (hasDerivAt_H _ _ _ _ _ _ s).1

/-- (31-有界) 値：`‖If‖ ≤ 3085 max|f|`。 -/
theorem I_bound (f : ZMod n → ℝ) (M : ℝ) (hf : ∀ i, |f i| ≤ M) (i : ZMod n) (s : ℝ) (s0 : 0 ≤ s) (s1 : s ≤ 1) :
    |I i s f| ≤ 3085 * M := by
  have M0 : 0 ≤ M := le_trans (abs_nonneg _) (hf 0)
  have r := jet_rows f
  have b1 : ∀ j : ZMod n, |15 / 16 * (f (j + 1) - f (j - 1))| ≤ 15 / 8 * M := by
    intro j
    rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 15 / 16)]
    have := le_trans (abs_sub _ _) (add_le_add (hf (j + 1)) (hf (j - 1)))
    linarith
  have b2 : ∀ j : ZMod n, |3 * (f (j - 1) - 2 * f j + f (j + 1))| ≤ 12 * M := by
    intro j
    rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 3)]
    have h1 := abs_add_le (f (j - 1) - 2 * f j) (f (j + 1))
    have h2 := abs_sub (f (j - 1)) (2 * f j)
    rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 2)] at h2
    have := hf (j - 1); have := hf j; have := hf (j + 1)
    linarith
  have b := inverse_bound (jet f).1 (jet f).2 _ _ (15 / 8 * M) (12 * M) (15 / 4 * M) r.1 r.2 b1 b2 fun j => by
    have := le_trans (abs_sub _ _) (add_le_add (b1 (j + 1)) (b1 (j - 1)))
    linarith
  have G : ∀ j, |(jet f).1 j| ≤ 41 * M := fun j => le_trans (b.1 j) (by linarith)
  have Q : ∀ j, |(jet f).2 j| ≤ 285 * M := fun j => le_trans (b.2 j) (by linarith)
  have := (basis_bound s s0 s1 _ _ _ _ _ _ _ _ _ _ _ _ (hf i) (G i) (Q i) (hf (i + 1)) (G (i + 1)) (Q (i + 1))).1
  exact le_trans this (by linarith)

/-- (31-有界) 微分：隣の差が `d` 以下なら `|∂_s If| ≤ 7743 d`。 -/
theorem I1_bound (f : ZMod n → ℝ) (d : ℝ) (hf : ∀ i, |f (i + 1) - f i| ≤ d) (i : ZMod n) (s : ℝ) (s0 : 0 ≤ s)
    (s1 : s ≤ 1) : |I1 i s f| ≤ 7743 * d := by
  have d0 : 0 ≤ d := le_trans (abs_nonneg _) (hf 0)
  have r := jet_rows f
  have back : ∀ j : ZMod n, |f j - f (j - 1)| ≤ d := fun j => by
    have := hf (j - 1); rwa [sub_add_cancel] at this
  have b1 : ∀ j : ZMod n, |15 / 16 * (f (j + 1) - f (j - 1))| ≤ 15 / 8 * d := by
    intro j
    rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 15 / 16)]
    have h := abs_add_le (f (j + 1) - f j) (f j - f (j - 1))
    rw [sub_add_sub_cancel] at h
    have := hf j; have := back j
    linarith
  have b2 : ∀ j : ZMod n, |3 * (f (j - 1) - 2 * f j + f (j + 1))| ≤ 6 * d := by
    intro j
    rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 3)]
    have e : f (j - 1) - 2 * f j + f (j + 1) = (f (j + 1) - f j) - (f j - f (j - 1)) := by ring
    rw [e]
    have := le_trans (abs_sub _ _) (add_le_add (hf j) (back j))
    linarith
  have b := inverse_bound (jet f).1 (jet f).2 _ _ (15 / 8 * d) (6 * d) (15 / 4 * d) r.1 r.2 b1 b2 fun j => by
    have := le_trans (abs_sub _ _) (add_le_add (b1 (j + 1)) (b1 (j - 1)))
    linarith
  have G : ∀ j, |(jet f).1 j| ≤ 33 * d := fun j => le_trans (b.1 j) (by linarith)
  have Q : ∀ j, |(jet f).2 j| ≤ 165 * d := fun j => le_trans (b.2 j) (by linarith)
  have shift : I1 i s f = H1 0 ((jet f).1 i) ((jet f).2 i) (f (i + 1) - f i) ((jet f).1 (i + 1))
      ((jet f).2 (i + 1)) s := by
    change H1 (f i) _ _ (f (i + 1)) _ _ s = _
    unfold H1; ring
  have z : |(0 : ℝ)| ≤ 0 := by simp
  have := (basis_bound s s0 s1 _ _ _ _ _ _ _ _ _ _ _ _ z (G i) (Q i) (hf i) (G (i + 1)) (Q (i + 1))).2.1
  rw [shift]
  exact le_trans this (by linarith)

/-- (31-有界) `g` が周期で微分可能・`|g′| ≤ G` なら、補間の `x` の微分は `7743 G` 以下（`n・h` に依らない）。 -/
theorem I1_bound_deriv (g g' : ℝ → ℝ) (h G : ℝ) (hh : 0 < h) (hg : ∀ x, HasDerivAt g (g' x) x)
    (hG : ∀ x, |g' x| ≤ G) (per : Function.Periodic g ((n : ℝ) * h)) (i : ZMod n) (s : ℝ) (s0 : 0 ≤ s)
    (s1 : s ≤ 1) : |I1 i s (fun j => g ((j.val : ℝ) * h)) / h| ≤ 7743 * G := by
  have diff : ∀ k : ZMod n, |g (((k + 1).val : ℝ) * h) - g ((k.val : ℝ) * h)| ≤ h * G := by
    intro k
    rw [(sample_shift h g per k).1]
    have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (𝕜 := ℝ) (s := Set.univ) (f := g) (f' := g')
      (C := G) (fun x _ => (hg x).hasDerivWithinAt) (fun x _ => by rw [Real.norm_eq_abs]; exact hG x) convex_univ
      (Set.mem_univ ((k.val : ℝ) * h)) (Set.mem_univ ((k.val : ℝ) * h + h))
    rw [Real.norm_eq_abs, Real.norm_eq_abs, add_sub_cancel_left, abs_of_pos hh] at this
    exact le_trans this (le_of_eq (mul_comm _ _))
  have b := I1_bound (fun j : ZMod n => g ((j.val : ℝ) * h)) _ diff i s s0 s1
  rw [abs_div, abs_of_pos hh, div_le_iff₀ hh]
  exact le_trans b (le_of_eq (by ring))

/-- 1 次元の誤差（`ccd_field` を `I` の形で）。`B = M₆ + hM₇ + h²M₈`。 -/
theorem I_error (D : ℕ → ℝ → ℝ) (hD : ∀ k < 8, ∀ x, HasDerivAt (D k) (D (k + 1) x) x) (h : ℝ) (hh : 0 < h)
    (per : ∀ k < 3, Function.Periodic (D k) ((n : ℝ) * h)) (M6 M7 M8 : ℝ) (h6 : ∀ x, |D 6 x| ≤ M6)
    (h7 : ∀ x, |D 7 x| ≤ M7) (h8 : ∀ x, |D 8 x| ≤ M8) (i : ZMod n) (s : ℝ) (s0 : 0 ≤ s) (s1 : s ≤ 1) :
    |I i s (fun j => D 0 ((j.val : ℝ) * h)) - D 0 ((i.val : ℝ) * h + s * h)|
        ≤ 3 * h ^ 6 * (M6 + h * M7 + h ^ 2 * M8) ∧
      |I1 i s (fun j => D 0 ((j.val : ℝ) * h)) / h - D 1 ((i.val : ℝ) * h + s * h)|
        ≤ 10 * h ^ 5 * (M6 + h * M7 + h ^ 2 * M8) := by
  have r := jet_rows (fun j : ZMod n => D 0 ((j.val : ℝ) * h))
  have e := ccd_field D hD h hh per M6 M7 M8 h6 h7 h8 _ _ r.1 r.2 i s s0 s1
  exact ⟨e.1, e.2.1⟩

/-- テンソル積の補間（`x` の区間 `i`・`s`、`y` の区間 `j`・`t`）。 -/
noncomputable def I2 (h : ℝ) (ψ : ℝ → ℝ → ℝ) (i j : ZMod n) (s t : ℝ) : ℝ :=
  I i s fun i' => I j t fun j' => ψ ((i'.val : ℝ) * h) ((j'.val : ℝ) * h)

/-- (31) 値 6 次・`x` と `y` の微分 5 次。`Dx k y` は `ψ(·,y)` の、`Dy k x` は `ψ(x,·)` の導関数の列、
`Dxy` は `∂_xψ(x,·)` の、`Dyx` は `∂_yψ(·,y)` の列。`B··` は各々の `M₆+hM₇+h²M₈` の上界の 3 つ組。 -/
theorem tensor_error (ψ : ℝ → ℝ → ℝ) (Dx Dyx : ℕ → ℝ → ℝ → ℝ) (Dy Dxy : ℕ → ℝ → ℝ → ℝ) (h : ℝ) (hh : 0 < h)
    (x0 : ∀ x y, Dx 0 y x = ψ x y) (y0 : ∀ x y, Dy 0 x y = ψ x y)
    (xy0 : ∀ x y, Dxy 0 x y = Dx 1 y x) (yx0 : ∀ x y, Dyx 0 y x = Dy 1 x y)
    (hDx : ∀ y, ∀ k < 8, ∀ x, HasDerivAt (Dx k y) (Dx (k + 1) y x) x)
    (hDy : ∀ x, ∀ k < 8, ∀ y, HasDerivAt (Dy k x) (Dy (k + 1) x y) y)
    (hDxy : ∀ x, ∀ k < 8, ∀ y, HasDerivAt (Dxy k x) (Dxy (k + 1) x y) y)
    (hDyx : ∀ y, ∀ k < 8, ∀ x, HasDerivAt (Dyx k y) (Dyx (k + 1) y x) x)
    (px : ∀ y, ∀ k < 3, Function.Periodic (Dx k y) ((n : ℝ) * h))
    (py : ∀ x, ∀ k < 3, Function.Periodic (Dy k x) ((n : ℝ) * h))
    (pxy : ∀ x, ∀ k < 3, Function.Periodic (Dxy k x) ((n : ℝ) * h))
    (pyx : ∀ y, ∀ k < 3, Function.Periodic (Dyx k y) ((n : ℝ) * h))
    (A B Axy Ayx : Fin 3 → ℝ)
    (bx : ∀ y x, |Dx 6 y x| ≤ A 0 ∧ |Dx 7 y x| ≤ A 1 ∧ |Dx 8 y x| ≤ A 2)
    (by' : ∀ x y, |Dy 6 x y| ≤ B 0 ∧ |Dy 7 x y| ≤ B 1 ∧ |Dy 8 x y| ≤ B 2)
    (bxy : ∀ x y, |Dxy 6 x y| ≤ Axy 0 ∧ |Dxy 7 x y| ≤ Axy 1 ∧ |Dxy 8 x y| ≤ Axy 2)
    (byx : ∀ y x, |Dyx 6 y x| ≤ Ayx 0 ∧ |Dyx 7 y x| ≤ Ayx 1 ∧ |Dyx 8 y x| ≤ Ayx 2)
    (i j : ZMod n) (s t : ℝ) (s0 : 0 ≤ s) (s1 : s ≤ 1) (t0 : 0 ≤ t) (t1 : t ≤ 1) :
    let x := (i.val : ℝ) * h + s * h
    let y := (j.val : ℝ) * h + t * h
    let Bx := A 0 + h * A 1 + h ^ 2 * A 2
    let By := B 0 + h * B 1 + h ^ 2 * B 2
    let Bxy := Axy 0 + h * Axy 1 + h ^ 2 * Axy 2
    let Byx := Ayx 0 + h * Ayx 1 + h ^ 2 * Ayx 2
    |I2 h ψ i j s t - ψ x y| ≤ 3 * h ^ 6 * Bx + 9255 * h ^ 6 * By ∧
    (∃ dx, HasDerivAt (fun s => I2 h ψ i j s t) (h * dx) s ∧
      |dx - Dx 1 y x| ≤ 10 * h ^ 5 * Bx + 23229 * h ^ 6 * Bxy) ∧
    (∃ dy, HasDerivAt (fun t => I2 h ψ i j s t) (h * dy) t ∧
      |dy - Dy 1 x y| ≤ 30850 * h ^ 5 * By + 3 * h ^ 6 * Byx) := by
  intro x y Bx By Bxy Byx
  set X : ZMod n → ℝ := fun k => (k.val : ℝ) * h with hX
  -- y 方向の補間の誤差（各 x で）
  have ey : ∀ x', |I j t (fun j' => ψ x' (X j')) - ψ x' y| ≤ 3 * h ^ 6 * By := by
    intro x'
    have e := (I_error (fun k => Dy k x') (hDy x') h hh (py x') _ _ _ (fun y => (by' x' y).1)
      (fun y => (by' x' y).2.1) (fun y => (by' x' y).2.2) j t t0 t1).1
    simpa only [y0] using e
  have ey1 : ∀ x', |I1 j t (fun j' => ψ x' (X j')) / h - Dy 1 x' y| ≤ 10 * h ^ 5 * By := by
    intro x'
    have e := (I_error (fun k => Dy k x') (hDy x') h hh (py x') _ _ _ (fun y => (by' x' y).1)
      (fun y => (by' x' y).2.1) (fun y => (by' x' y).2.2) j t t0 t1).2
    simpa only [y0] using e
  have exy : ∀ x', |I j t (fun j' => Dx 1 (X j') x') - Dx 1 y x'| ≤ 3 * h ^ 6 * Bxy := by
    intro x'
    have e := (I_error (fun k => Dxy k x') (hDxy x') h hh (pxy x') _ _ _ (fun y => (bxy x' y).1)
      (fun y => (bxy x' y).2.1) (fun y => (bxy x' y).2.2) j t t0 t1).1
    simpa only [xy0] using e
  -- x 方向の補間の誤差
  have ex := I_error (fun k => Dx k y) (hDx y) h hh (px y) _ _ _ (fun x => (bx y x).1)
    (fun x => (bx y x).2.1) (fun x => (bx y x).2.2) i s s0 s1
  simp only [x0] at ex
  have eyx := (I_error (fun k => Dyx k y) (hDyx y) h hh (pyx y) _ _ _ (fun x => (byx y x).1)
    (fun x => (byx y x).2.1) (fun x => (byx y x).2.2) i s s0 s1).1
  simp only [yx0] at eyx
  -- y の誤差の場 e(·,y) と、その x の微分
  set err : ℝ → ℝ := fun x' => I j t (fun j' => ψ x' (X j')) - ψ x' y with herr
  set derr : ℝ → ℝ := fun x' => I j t (fun j' => Dx 1 (X j') x') - Dx 1 y x' with hderr
  have dψ : ∀ y' x', HasDerivAt (fun x => ψ x y') (Dx 1 y' x') x' := by
    intro y' x'
    have := hDx y' 0 (by norm_num) x'
    have e : Dx 0 y' = fun x => ψ x y' := funext fun x => x0 x y'
    rwa [e] at this
  have der : ∀ x', HasDerivAt err (derr x') x' := by
    intro x'
    have vec : HasDerivAt (fun x' => fun j' => ψ x' (X j')) (fun j' => Dx 1 (X j') x') x' :=
      hasDerivAt_pi.mpr fun j' => dψ (X j') x'
    have lin := ((I j t).toContinuousLinearMap.hasFDerivAt
      (x := fun j' => ψ x' (X j'))).comp_hasDerivAt x' vec
    exact lin.sub (dψ y x')
  have perr : Function.Periodic err ((n : ℝ) * h) := by
    intro x'
    have p : ∀ y', ψ (x' + (n : ℝ) * h) y' = ψ x' y' := fun y' => by
      have := px y' 0 (by norm_num) x'
      simpa only [x0] using this
    simp only [herr, p]
  have diff : ∀ k : ZMod n, |err (X (k + 1)) - err (X k)| ≤ h * (3 * h ^ 6 * Bxy) := by
    intro k
    rw [hX]
    dsimp only
    rw [(sample_shift h err perr k).1]
    have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (𝕜 := ℝ) (s := Set.univ) (f := err) (f' := derr)
      (C := 3 * h ^ 6 * Bxy) (fun x' _ => (der x').hasDerivWithinAt)
      (fun x' _ => by rw [Real.norm_eq_abs]; exact exy x') convex_univ
      (Set.mem_univ ((k.val : ℝ) * h)) (Set.mem_univ ((k.val : ℝ) * h + h))
    rw [Real.norm_eq_abs, Real.norm_eq_abs, add_sub_cancel_left, abs_of_pos hh] at this
    exact le_trans this (le_of_eq (mul_comm _ _))
  -- 分け方：I_x I_y ψ = I_x ψ(·,y) + I_x e(·,y)
  have split : (fun i' : ZMod n => I j t fun j' => ψ (X i') (X j')) = (fun i' => ψ (X i') y) + fun i' => err (X i') := by
    funext i'; simp only [herr, Pi.add_apply]; ring
  refine ⟨?_, ?_, ?_⟩
  · have v : I2 h ψ i j s t = I i s (fun i' => ψ (X i') y) + I i s (fun i' => err (X i')) := by
      rw [← map_add, ← split]; rfl
    have b := I_bound (fun i' => err (X i')) _ (fun i' => ey (X i')) i s s0 s1
    rw [v]
    have e : I i s (fun i' => ψ (X i') y) + I i s (fun i' => err (X i')) - ψ x y
        = (I i s (fun i' => ψ (X i') y) - ψ x y) + I i s (fun i' => err (X i')) := by ring
    rw [e]
    refine le_trans (abs_add_le _ _) (le_trans (add_le_add ex.1 b) (le_of_eq ?_))
    ring
  · refine ⟨I1 i s (fun i' => I j t fun j' => ψ (X i') (X j')) / h, ?_, ?_⟩
    · rw [mul_div_cancel₀ _ hh.ne']
      exact hasDerivAt_I i _ s
    · rw [split, map_add, add_div]
      have b := I1_bound (fun i' => err (X i')) _ diff i s s0 s1
      have b' : |I1 i s (fun i' => err (X i')) / h| ≤ 23229 * h ^ 6 * Bxy := by
        rw [abs_div, abs_of_pos hh, div_le_iff₀ hh]
        exact le_trans b (le_of_eq (by ring))
      have e : ∀ p q r : ℝ, p + q - r = (p - r) + q := fun p q r => by ring
      rw [e]
      exact le_trans (abs_add_le _ _) (add_le_add ex.2 b')
  · set vy : ZMod n → ℝ := fun i' => I1 j t (fun j' => ψ (X i') (X j')) / h with hvy
    refine ⟨I i s vy, ?_, ?_⟩
    · have vec : HasDerivAt (fun t => fun i' : ZMod n => I j t fun j' => ψ (X i') (X j'))
          (fun i' => I1 j t fun j' => ψ (X i') (X j')) t :=
        hasDerivAt_pi.mpr fun i' => hasDerivAt_I j _ t
      have lin := ((I i s).toContinuousLinearMap.hasFDerivAt
        (x := fun i' : ZMod n => I j t fun j' => ψ (X i') (X j'))).comp_hasDerivAt t vec
      have e : (I i s) (fun i' => I1 j t fun j' => ψ (X i') (X j')) = h * I i s vy := by
        have : (fun i' => I1 j t fun j' => ψ (X i') (X j')) = h • vy := by
          funext i'; simp only [hvy, Pi.smul_apply, smul_eq_mul]; rw [mul_div_cancel₀ _ hh.ne']
        rw [this, map_smul, smul_eq_mul]
      rw [← e]; exact lin
    · have d : vy = (fun i' => Dy 1 (X i') y) + fun i' => vy i' - Dy 1 (X i') y := by
        funext i'; simp only [Pi.add_apply]; ring
      have b := I_bound (fun i' => vy i' - Dy 1 (X i') y) _ (fun i' => ey1 (X i')) i s s0 s1
      have v : I i s vy = I i s (fun i' => Dy 1 (X i') y) + I i s (fun i' => vy i' - Dy 1 (X i') y) := by
        rw [← map_add, ← d]
      rw [v]
      have e : ∀ p q r : ℝ, p + q - r = (p - r) + q := fun p q r => by ring
      rw [e]
      refine le_trans (abs_add_le _ _) (le_trans (add_le_add eyx b) (le_of_eq ?_))
      ring

end CrestFormal.CcdTensor

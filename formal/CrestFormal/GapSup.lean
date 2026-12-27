import Mathlib

/-! 研究 #842：ノート 187 の 5.1 節の **補題 J∞**（Θ の後の残りの隙間 `j_n` の最大のノルム）。
紙の出どころ：#842 8089010712 の 3 節、確かめ 8089029079。

**Lean が確かめた事**（紙の行との対応）：
- 1 節（紙の「証明」の 1 文め：標本からの積分と Cauchy–Schwarz）：**1 点の不等式を証明した**。ただし `j` は
  **`C¹`（どの点でも微分でき、導関数が連続）で周期 `L`** の関数に狭めた（紙は周期の絶対連続な関数）。
  `‖j‖²_∞ ≤ ρ² + 2‖j‖_{L²(0,L)}‖j′‖_{L²(0,L)}`（`sup_sq_le`）。標本は **1 点で足りる**形（`|j(σ₀)| ≤ ρ` の点 `σ₀` が 1 つ。
  「一番近い標本」は使わない：ノルムが 1 周期の全体なので、周期で `σ₀` を `s` の手前の 1 周期の中へ移せばよい）。
- 2 節（紙の「証明」の 2 文め：歩の和と Cauchy）：`Σ_n h⁻¹J_n^∞ ≤ h⁻¹Σ_nρ_n + h⁻¹(2C₁T·Σ_nJ_n)^{1/2}`（`sum_sup_le`）。
  ここでは 1 点の不等式を**名前つきの仮定** `hpt`（歩ごとの数の不等式 `(J_n^∞)² ≤ ρ_n² + 2J_n D_n`）に置く：
  絶対連続な `j_n` でも、この行さえ成れば鎖は通る。`C¹` の時は 1 節の `sup_sq_le` がこの行を与える。
  前提 `D_n = ‖∂_s j_n‖ ≤ C₁τ`（`hD`。紙の定数の名は `C_J`）は紙の「前提」の行で、**仮定のまま**（跡・逆不等式・`K*` の安定は Lean の外）。
- 3 節（紙の「受け方」「定理 P の一般の形」の冪の数え）：`Σρ_n ≤ C_ρ h⁴`、`ΣJ_n ≤ K h^q` なら
  `C_ρ h³ + (2C₁TK)^{1/2} h^{q/2−1}`（`rate`）。`q = 4` で `h`（主）、`q = 7/2` で `h^{3/4}`（系）、`q ≥ 2`・`h ≤ 1` で有界。
  定理 P の形：`ρ_n = 0`、`ΣJ_n ≤ K(h⁴ + R)`、`R ≤ c₀h^{5/2+δ}`、`h ≤ 1` なら `h^{e/2−1}`、`e = min(4, 5/2+δ)`（`thmP_form`）。
  `δ ≤ 3/2` の時が `h^{1/4+δ/2}`（`thmP_form_delta`）。**この 2 つは 187 の前の版の形**（仮定が今の紙より `h^{1/2}` だけ強い）。
  **今の 187 の形は `thmP_now`**：`ΣJ_n ≤ K h^{−1/2}(h⁴ + R)`、`R ≤ c₀h^{5/2+δ}` なら `h^{min(3/4, δ/2)}`。
  今の版で相手にするのは、止めた残りと標本の反復の残りを先に引いた `j_n − j_n^止 − j_n^ω`（標本の上で 0。標本の平均は、止めた残り `j_n^止` の中）。残差が在る時の
  標本の間の分 (j4) `C(h/m_s)(s_n + |α_n|)` は、歩の和が `ChR` で、前提の `ΣJ_n` の `R` の側に入る。
- 4 節：仮定が空でない事（`sin`・周期 `2π`・標本 `0`、歩 1 つの数の例）。

**Lean の外**：`ΣJ_n ≤ K h^q`・`Σρ_n ≤ C_ρh⁴`・`‖∂_sj_n‖ ≤ C₁τ` を今の CREST が満たす事、(j0) の逆不等式の分
`h⁻¹Σ ≤ Ch^{−3/2}R`、弧長の変数と `Γ` の上のノルムの同一視。 -/

namespace CrestFormal.GapSup

open MeasureTheory Set Finset
open scoped Interval

/-! ## 1. 1 点の不等式（`C¹`・周期） -/

/-- 積分の Cauchy–Schwarz（判別式で）：`∫|uv| ≤ (∫u²)^{1/2}(∫v²)^{1/2}`。 -/
theorem integral_abs_mul_le {α : Type*} [MeasurableSpace α] (μ : Measure α) (u v : α → ℝ)
    (huu : Integrable (fun x => u x ^ 2) μ) (hvv : Integrable (fun x => v x ^ 2) μ)
    (huv : Integrable (fun x => u x * v x) μ) :
    ∫ x, |u x * v x| ∂μ ≤ √(∫ x, u x ^ 2 ∂μ) * √(∫ x, v x ^ 2 ∂μ) := by
  have hA : 0 ≤ ∫ x, u x ^ 2 ∂μ := integral_nonneg fun x => sq_nonneg _
  have hB : 0 ≤ ∫ x, |u x * v x| ∂μ := integral_nonneg fun x => abs_nonneg _
  have key : ∀ t : ℝ, 0 ≤ (∫ x, u x ^ 2 ∂μ) * (t * t) + (-2 * ∫ x, |u x * v x| ∂μ) * t
      + ∫ x, v x ^ 2 ∂μ := by
    intro t
    have i1 : Integrable (fun x => t ^ 2 * u x ^ 2) μ := huu.const_mul _
    have i2 : Integrable (fun x => 2 * t * |u x * v x|) μ := huv.abs.const_mul _
    have h1 : ∫ x, (t * |u x| - |v x|) ^ 2 ∂μ
        = (∫ x, u x ^ 2 ∂μ) * (t * t) + (-2 * ∫ x, |u x * v x| ∂μ) * t + ∫ x, v x ^ 2 ∂μ := by
      have e : (fun x => (t * |u x| - |v x|) ^ 2)
          = fun x => (t ^ 2 * u x ^ 2 - 2 * t * |u x * v x|) + v x ^ 2 := by
        funext x
        rw [abs_mul, ← sq_abs (u x), ← sq_abs (v x)]
        ring
      rw [e, integral_add (f := fun x => t ^ 2 * u x ^ 2 - 2 * t * |u x * v x|)
        (g := fun x => v x ^ 2) (i1.sub i2) hvv,
        integral_sub (f := fun x => t ^ 2 * u x ^ 2) (g := fun x => 2 * t * |u x * v x|) i1 i2,
        integral_const_mul, integral_const_mul]
      ring
    rw [← h1]
    exact integral_nonneg fun x => sq_nonneg _
  have hd := discrim_le_zero key
  have hBAC : (∫ x, |u x * v x| ∂μ) ^ 2 ≤ (∫ x, u x ^ 2 ∂μ) * ∫ x, v x ^ 2 ∂μ := by
    unfold discrim at hd
    nlinarith
  calc ∫ x, |u x * v x| ∂μ = √((∫ x, |u x * v x| ∂μ) ^ 2) := (Real.sqrt_sq hB).symm
    _ ≤ √((∫ x, u x ^ 2 ∂μ) * ∫ x, v x ^ 2 ∂μ) := Real.sqrt_le_sqrt hBAC
    _ = √(∫ x, u x ^ 2 ∂μ) * √(∫ x, v x ^ 2 ∂μ) := Real.sqrt_mul hA _

/-- 2 点の間：`f(s)² − f(a)² = 2∫_a^s f f′ ≤ 2(∫_{Ι a s} f²)^{1/2}(∫_{Ι a s} f′²)^{1/2}`（`a`・`s` の順は任意）。 -/
theorem sq_sub_sq_le (f f' : ℝ → ℝ) (hf : ∀ x, HasDerivAt f (f' x) x) (hf' : Continuous f')
    (a s : ℝ) :
    f s ^ 2 - f a ^ 2 ≤ 2 * (√(∫ x in Ι a s, f x ^ 2) * √(∫ x in Ι a s, f' x ^ 2)) := by
  have hfc : Continuous f := continuous_iff_continuousAt.2 fun x => (hf x).continuousAt
  have hd : ∀ x ∈ uIcc a s, HasDerivAt (fun y => f y * f y) (f' x * f x + f x * f' x) x :=
    fun x _ => (hf x).mul (hf x)
  have hcont : Continuous (fun x => f' x * f x + f x * f' x) := by fun_prop
  have ftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hd (hcont.intervalIntegrable a s)
  have h1 : f s ^ 2 - f a ^ 2 ≤ ∫ x in Ι a s, |f' x * f x + f x * f' x| := by
    have h := intervalIntegral.norm_integral_le_integral_norm_uIoc
      (f := fun x => f' x * f x + f x * f' x) (a := a) (b := s) (μ := volume)
    rw [ftc] at h
    simp only [Real.norm_eq_abs] at h
    calc f s ^ 2 - f a ^ 2 = f s * f s - f a * f a := by ring
      _ ≤ |f s * f s - f a * f a| := le_abs_self _
      _ ≤ _ := h
  have h2 : ∫ x in Ι a s, |f' x * f x + f x * f' x| = 2 * ∫ x in Ι a s, |f x * f' x| := by
    rw [← integral_const_mul]
    congr 1
    funext x
    rw [show f' x * f x + f x * f' x = 2 * (f x * f' x) by ring, abs_mul, abs_two]
  have hI : ∀ g : ℝ → ℝ, Continuous g → Integrable g (volume.restrict (Ι a s)) := fun g hg =>
    hg.integrableOn_Ioc (a := min a s) (b := max a s) (μ := volume)
  have h3 := integral_abs_mul_le (volume.restrict (Ι a s)) f f' (hI _ (by fun_prop))
    (hI _ (by fun_prop)) (hI _ (by fun_prop))
  rw [h2] at h1
  linarith

/-- 周期 `L` の非負の連続関数：長さ `L` 以下の区間の積分は、1 周期の積分以下。 -/
theorem setIntegral_uIoc_le_period (g : ℝ → ℝ) (hg : Continuous g) (h0 : ∀ x, 0 ≤ g x) {L : ℝ}
    (hper : Function.Periodic g L) (a s : ℝ) (h : |s - a| ≤ L) :
    ∫ x in Ι a s, g x ≤ ∫ x in (0:ℝ)..L, g x := by
  have hL : 0 ≤ L := (abs_nonneg _).trans h
  have hsub : Ι a s ⊆ Ioc (min a s) (min a s + L) := by
    intro x hx
    have hx' : x ∈ Ioc (min a s) (max a s) := hx
    refine ⟨hx'.1, hx'.2.trans ?_⟩
    rcases le_total a s with h' | h'
    · rw [max_eq_right h', min_eq_left h']; linarith [(abs_le.1 h).2]
    · rw [max_eq_left h', min_eq_right h']; linarith [(abs_le.1 h).1]
  calc ∫ x in Ι a s, g x ≤ ∫ x in Ioc (min a s) (min a s + L), g x :=
        setIntegral_mono_set hg.integrableOn_Ioc (Filter.Eventually.of_forall h0)
          (Filter.Eventually.of_forall hsub)
    _ = ∫ x in (min a s)..(min a s + L), g x :=
        (intervalIntegral.integral_of_le (by linarith)).symm
    _ = ∫ x in (0:ℝ)..(0 + L), g x := hper.intervalIntegral_add_eq _ _
    _ = ∫ x in (0:ℝ)..L, g x := by rw [zero_add]

/-- 周期の関数の導関数は周期。 -/
theorem deriv_periodic (f f' : ℝ → ℝ) (hf : ∀ x, HasDerivAt f (f' x) x) {L : ℝ}
    (hper : Function.Periodic f L) : Function.Periodic f' L := by
  intro x
  have h1 : HasDerivAt (fun y => f (y + L)) (f' (x + L)) x := (hf (x + L)).comp_add_const x L
  have e : (fun y => f (y + L)) = f := funext hper
  rw [e] at h1
  exact h1.unique (hf x)

/-- **補題 J∞ の 1 点の不等式**（紙の証明の 1 文め。`C¹`・周期 `L` の形）：
標本の 1 点 `σ₀` で `|f(σ₀)| ≤ ρ` なら、どの `s` でも `f(s)² ≤ ρ² + 2‖f‖_{L²(0,L)}‖f′‖_{L²(0,L)}`。 -/
theorem sup_sq_le (f f' : ℝ → ℝ) (hf : ∀ x, HasDerivAt f (f' x) x) (hf' : Continuous f') {L : ℝ}
    (hL : 0 < L) (hper : Function.Periodic f L) {ρ σ₀ : ℝ} (hσ : |f σ₀| ≤ ρ) (s : ℝ) :
    f s ^ 2 ≤ ρ ^ 2
      + 2 * (√(∫ x in (0:ℝ)..L, f x ^ 2) * √(∫ x in (0:ℝ)..L, f' x ^ 2)) := by
  have hfc : Continuous f := continuous_iff_continuousAt.2 fun x => (hf x).continuousAt
  have hper' := deriv_periodic f f' hf hper
  obtain ⟨k, hk⟩ : ∃ k : ℤ, k = ⌊(s - σ₀) / L⌋ := ⟨_, rfl⟩
  have hk1 : (k : ℝ) * L ≤ s - σ₀ := by
    have := Int.floor_le ((s - σ₀) / L)
    rw [← hk] at this
    exact (le_div_iff₀ hL).1 this
  have hk2 : s - σ₀ < ((k : ℝ) + 1) * L := by
    have := Int.lt_floor_add_one ((s - σ₀) / L)
    rw [← hk] at this
    exact (div_lt_iff₀ hL).1 this
  have hval : f (σ₀ + k * L) = f σ₀ := (hper.int_mul k) σ₀
  have hdist : |s - (σ₀ + k * L)| ≤ L := by
    rw [abs_le]; constructor <;> nlinarith
  have h1 := sq_sub_sq_le f f' hf hf' (σ₀ + k * L) s
  have hA := setIntegral_uIoc_le_period (fun x => f x ^ 2) (by fun_prop) (fun x => sq_nonneg _)
    (fun x => by show f (x + L) ^ 2 = f x ^ 2; rw [hper x]) (σ₀ + k * L) s hdist
  have hB := setIntegral_uIoc_le_period (fun x => f' x ^ 2) (by fun_prop) (fun x => sq_nonneg _)
    (fun x => by show f' (x + L) ^ 2 = f' x ^ 2; rw [hper' x]) (σ₀ + k * L) s hdist
  have hρ : f (σ₀ + k * L) ^ 2 ≤ ρ ^ 2 := by
    rw [hval, ← sq_abs (f σ₀)]
    exact pow_le_pow_left₀ (abs_nonneg _) hσ 2
  have hprod := mul_le_mul (Real.sqrt_le_sqrt hA) (Real.sqrt_le_sqrt hB) (Real.sqrt_nonneg _)
    (Real.sqrt_nonneg _)
  linarith

/-! ## 2. 歩の和（1 点の不等式は仮定 `hpt`） -/

/-- 1 歩：`(J^∞)² ≤ ρ² + 2J·D`、`D ≤ C₁τ` なら `J^∞ ≤ ρ + (2C₁τ)^{1/2}J^{1/2}`。 -/
theorem step_sup_le {Jinf ρ J D C₁ τ : ℝ} (hρ : 0 ≤ ρ) (hJ : 0 ≤ J) (hC : 0 ≤ C₁) (hτ : 0 ≤ τ)
    (hpt : Jinf ^ 2 ≤ ρ ^ 2 + 2 * (J * D)) (hD : D ≤ C₁ * τ) :
    Jinf ≤ ρ + √(2 * C₁ * τ) * √J := by
  have hc : 0 ≤ 2 * C₁ * τ := by positivity
  have hr0 : 0 ≤ √(2 * C₁ * τ) * √J := by positivity
  have hr2 : (√(2 * C₁ * τ) * √J) ^ 2 = 2 * C₁ * τ * J := by
    rw [mul_pow, Real.sq_sqrt hc, Real.sq_sqrt hJ]
  have hJD : J * D ≤ J * (C₁ * τ) := mul_le_mul_of_nonneg_left hD hJ
  by_contra hcon
  have := mul_self_lt_mul_self (add_nonneg hρ hr0) (not_le.1 hcon)
  nlinarith

/-- **補題 J∞ の歩の和**（紙の証明の 2 文め）。`N` 歩、`Nτ ≤ T`。
仮定 `hpt` ＝ 1 点の不等式（1 節が `C¹` の時に与える行）、`hD` ＝ 前提 `‖∂_sj_n‖ ≤ C₁τ`（紙の行。Lean の外）。
結論：`Σ_n h⁻¹J_n^∞ ≤ h⁻¹Σ_nρ_n + h⁻¹(2C₁T·Σ_nJ_n)^{1/2}`。 -/
theorem sum_sup_le {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h : ℝ} (hh : 0 < h) (hC : 0 ≤ C₁)
    (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hρ : ∀ n, 0 ≤ ρ n) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ) :
    ∑ n, h⁻¹ * Jinf n ≤ h⁻¹ * ∑ n, ρ n + h⁻¹ * √(2 * C₁ * T * ∑ n, J n) := by
  have hc : 0 ≤ 2 * C₁ * τ := by positivity
  have hNτ : (0:ℝ) ≤ N * τ := by positivity
  have s1 : ∑ n, Jinf n ≤ ∑ n, ρ n + ∑ n, √(2 * C₁ * τ) * √(J n) := by
    rw [← sum_add_distrib]
    exact sum_le_sum fun n _ => step_sup_le (hρ n) (hJ n) hC hτ (hpt n) (hD n)
  have s2 : ∑ n, √(2 * C₁ * τ) * √(J n) ≤ √(∑ _n : Fin N, 2 * C₁ * τ) * √(∑ n, J n) :=
    Real.sum_sqrt_mul_sqrt_le univ (fun _ => hc) hJ
  have s3 : ∑ _n : Fin N, 2 * C₁ * τ ≤ 2 * C₁ * T := by
    rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
    nlinarith
  have hCT : 0 ≤ 2 * C₁ * T := by nlinarith
  have s4 : √(∑ _n : Fin N, 2 * C₁ * τ) * √(∑ n, J n) ≤ √(2 * C₁ * T * ∑ n, J n) := by
    rw [Real.sqrt_mul hCT]
    exact mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt s3) (Real.sqrt_nonneg _)
  rw [← mul_sum, ← mul_add]
  exact mul_le_mul_of_nonneg_left (by linarith) (inv_nonneg.2 hh.le)

/-! ## 3. 冪の数え -/

/-- `Σρ_n ≤ P`、`ΣJ_n ≤ K h^q` なら `Σh⁻¹J_n^∞ ≤ h⁻¹P + (2C₁TK)^{1/2}h^{q/2−1}`。 -/
theorem rate {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h P K q : ℝ} (hh : 0 < h) (hC : 0 ≤ C₁)
    (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hρ : ∀ n, 0 ≤ ρ n) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
    (hρsum : ∑ n, ρ n ≤ P) (hJsum : ∑ n, J n ≤ K * h ^ q) :
    ∑ n, h⁻¹ * Jinf n ≤ h⁻¹ * P + √(2 * C₁ * T * K) * h ^ (q / 2 - 1) := by
  have h0 := sum_sup_le Jinf ρ J D hh hC hτ hT hρ hJ hpt hD
  have hNτ : (0:ℝ) ≤ N * τ := by positivity
  have hCT : 0 ≤ 2 * C₁ * T := by nlinarith
  have hhq : 0 ≤ h ^ q := Real.rpow_nonneg hh.le q
  have e1 : √(2 * C₁ * T * ∑ n, J n) ≤ √(2 * C₁ * T * K) * h ^ (q / 2) := by
    calc √(2 * C₁ * T * ∑ n, J n) ≤ √(2 * C₁ * T * K * h ^ q) := by
          apply Real.sqrt_le_sqrt
          rw [mul_assoc (2 * C₁ * T)]
          exact mul_le_mul_of_nonneg_left hJsum hCT
      _ = √(2 * C₁ * T * K) * √(h ^ q) := Real.sqrt_mul' _ hhq
      _ = √(2 * C₁ * T * K) * h ^ (q / 2) := by
          have e0 : √(h ^ q) = h ^ (q / 2) := by
            rw [Real.sqrt_eq_rpow, ← Real.rpow_mul hh.le]
            congr 1
            ring
          rw [e0]
  have hinv : 0 ≤ h⁻¹ := inv_nonneg.2 hh.le
  have e2 : h⁻¹ * (√(2 * C₁ * T * K) * h ^ (q / 2)) = √(2 * C₁ * T * K) * h ^ (q / 2 - 1) := by
    rw [Real.rpow_sub_one hh.ne']
    field_simp
  calc ∑ n, h⁻¹ * Jinf n ≤ h⁻¹ * ∑ n, ρ n + h⁻¹ * √(2 * C₁ * T * ∑ n, J n) := h0
    _ ≤ h⁻¹ * P + h⁻¹ * (√(2 * C₁ * T * K) * h ^ (q / 2)) :=
        add_le_add (mul_le_mul_of_nonneg_left hρsum hinv) (mul_le_mul_of_nonneg_left e1 hinv)
    _ = _ := by rw [e2]

/-- **主**（紙の「受け方」、`p = 4`）：`Σρ_n ≤ C_ρh⁴`、`ΣJ_n ≤ Kh⁴` なら `C_ρh³ + (2C₁TK)^{1/2}h`。 -/
theorem rate_main {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h Cρ K : ℝ} (hh : 0 < h) (hC : 0 ≤ C₁)
    (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hρ : ∀ n, 0 ≤ ρ n) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
    (hρsum : ∑ n, ρ n ≤ Cρ * h ^ 4) (hJsum : ∑ n, J n ≤ K * h ^ (4:ℝ)) :
    ∑ n, h⁻¹ * Jinf n ≤ Cρ * h ^ 3 + √(2 * C₁ * T * K) * h := by
  have h0 := rate Jinf ρ J D hh hC hτ hT hρ hJ hpt hD hρsum hJsum
  have e : ((4:ℝ) / 2 - 1) = 1 := by norm_num
  rw [e, Real.rpow_one] at h0
  have e2 : h⁻¹ * (Cρ * h ^ 4) = Cρ * h ^ 3 := by field_simp
  rw [e2] at h0
  exact h0

/-- **系**（`p = 7/2`）：`Σρ_n ≤ C_ρh⁴`、`ΣJ_n ≤ Kh^{7/2}` なら `C_ρh³ + (2C₁TK)^{1/2}h^{3/4}`。 -/
theorem rate_corollary {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h Cρ K : ℝ} (hh : 0 < h)
    (hC : 0 ≤ C₁) (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hρ : ∀ n, 0 ≤ ρ n) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
    (hρsum : ∑ n, ρ n ≤ Cρ * h ^ 4) (hJsum : ∑ n, J n ≤ K * h ^ (7 / 2 : ℝ)) :
    ∑ n, h⁻¹ * Jinf n ≤ Cρ * h ^ 3 + √(2 * C₁ * T * K) * h ^ (3 / 4 : ℝ) := by
  have h0 := rate Jinf ρ J D hh hC hτ hT hρ hJ hpt hD hρsum hJsum
  have e : ((7 / 2 : ℝ) / 2 - 1) = 3 / 4 := by norm_num
  rw [e] at h0
  have e2 : h⁻¹ * (Cρ * h ^ 4) = Cρ * h ^ 3 := by field_simp
  rw [e2] at h0
  exact h0

/-- **有界**（紙の「`p ≥ 2` で有界」）：`h ≤ 1`、`q ≥ 2` なら `Σh⁻¹J_n^∞ ≤ C_ρ + (2C₁TK)^{1/2}`。 -/
theorem rate_bounded {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h Cρ K q : ℝ} (hh : 0 < h)
    (hh1 : h ≤ 1) (hq : 2 ≤ q) (hC : 0 ≤ C₁) (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hCρ : 0 ≤ Cρ)
    (hρ : ∀ n, 0 ≤ ρ n) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
    (hρsum : ∑ n, ρ n ≤ Cρ * h ^ 4) (hJsum : ∑ n, J n ≤ K * h ^ q) :
    ∑ n, h⁻¹ * Jinf n ≤ Cρ + √(2 * C₁ * T * K) := by
  have h0 := rate Jinf ρ J D hh hC hτ hT hρ hJ hpt hD hρsum hJsum
  have e2 : h⁻¹ * (Cρ * h ^ 4) = Cρ * h ^ 3 := by field_simp
  rw [e2] at h0
  have a1 : Cρ * h ^ 3 ≤ Cρ := by
    have : h ^ 3 ≤ 1 := pow_le_one₀ hh.le hh1
    nlinarith
  have a2 : h ^ (q / 2 - 1) ≤ 1 := Real.rpow_le_one hh.le hh1 (by linarith)
  have a3 : √(2 * C₁ * T * K) * h ^ (q / 2 - 1) ≤ √(2 * C₁ * T * K) := by
    have := mul_le_mul_of_nonneg_left a2 (Real.sqrt_nonneg (2 * C₁ * T * K))
    linarith
  linarith

/-- **定理 P の、前の版の形**（仮定 `ΣJ_n ≤ K(h⁴ + R)` は、今の紙が出す `K h^{−1/2}(h⁴ + R)` より強い。今の形は `thmP_now`）：`ρ_n = 0`、
`ΣJ_n ≤ K(h⁴ + R)`、`R ≤ c₀h^{5/2+δ}`、`h ≤ 1`、`e ≤ 4`・`e ≤ 5/2+δ` なら
`Σh⁻¹J_n^∞ ≤ (2C₁TK(1+c₀))^{1/2}h^{e/2−1}`。 -/
theorem thmP_form {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h K R c₀ δ e : ℝ} (hh : 0 < h)
    (hh1 : h ≤ 1) (hC : 0 ≤ C₁) (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hK : 0 ≤ K) (hc₀ : 0 ≤ c₀)
    (hρ0 : ∀ n, ρ n = 0) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
    (hJsum : ∑ n, J n ≤ K * (h ^ (4:ℝ) + R)) (hR : R ≤ c₀ * h ^ (5 / 2 + δ))
    (he4 : e ≤ 4) (heδ : e ≤ 5 / 2 + δ) :
    ∑ n, h⁻¹ * Jinf n ≤ √(2 * C₁ * T * (K * (1 + c₀))) * h ^ (e / 2 - 1) := by
  have b1 : h ^ (4:ℝ) ≤ h ^ e := Real.rpow_le_rpow_of_exponent_ge hh hh1 he4
  have b2 : h ^ (5 / 2 + δ) ≤ h ^ e := Real.rpow_le_rpow_of_exponent_ge hh hh1 heδ
  have b3 : h ^ (4:ℝ) + R ≤ (1 + c₀) * h ^ e := by
    have := mul_le_mul_of_nonneg_left b2 hc₀
    linarith
  have hJsum' : ∑ n, J n ≤ K * (1 + c₀) * h ^ e := by
    have := mul_le_mul_of_nonneg_left b3 hK
    linarith
  have hρsum : ∑ n, ρ n ≤ 0 := by simp [hρ0]
  have h0 := rate Jinf ρ J D hh hC hτ hT (fun n => (hρ0 n).ge) hJ hpt hD hρsum hJsum'
  rw [mul_zero, zero_add] at h0
  exact h0

/-- **定理 P の、前の版の形、`δ ≤ 3/2`**：前の版の紙の冪 `h^{1/4+δ/2}`（今の紙は `h^{min(3/4, δ/2)}`：`thmP_now`）。 -/
theorem thmP_form_delta {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h K R c₀ δ : ℝ} (hh : 0 < h)
    (hh1 : h ≤ 1) (hC : 0 ≤ C₁) (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hK : 0 ≤ K) (hc₀ : 0 ≤ c₀)
    (hδ : δ ≤ 3 / 2) (hρ0 : ∀ n, ρ n = 0) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
    (hJsum : ∑ n, J n ≤ K * (h ^ (4:ℝ) + R)) (hR : R ≤ c₀ * h ^ (5 / 2 + δ)) :
    ∑ n, h⁻¹ * Jinf n ≤ √(2 * C₁ * T * (K * (1 + c₀))) * h ^ (1 / 4 + δ / 2) := by
  have h0 := thmP_form Jinf ρ J D hh hh1 hC hτ hT hK hc₀ hρ0 hJ hpt hD hJsum hR
    (e := 5 / 2 + δ) (by linarith) le_rfl
  have e : (5 / 2 + δ) / 2 - 1 = 1 / 4 + δ / 2 := by ring
  rw [e] at h0
  exact h0

/-- **定理 P の一般の形（187 の今の版の (j1)〜(j4)。標本の上で 0 の分）**：`ρ_n = 0`、`ΣJ_n ≤ K h^{−1/2}(h⁴ + R)`、
`R ≤ c₀h^{5/2+δ}`、`h ≤ 1` なら `Σh⁻¹J_n^∞ ≤ (2C₁TK(1+c₀))^{1/2}h^{min(3/4, δ/2)}`（紙の `K` は `CT(1 + K)`）。 -/
theorem thmP_now {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h K R c₀ δ : ℝ} (hh : 0 < h)
    (hh1 : h ≤ 1) (hC : 0 ≤ C₁) (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hK : 0 ≤ K) (hc₀ : 0 ≤ c₀)
    (hρ0 : ∀ n, ρ n = 0) (hJ : ∀ n, 0 ≤ J n)
    (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
    (hJsum : ∑ n, J n ≤ K * (h ^ (-(1 / 2) : ℝ) * (h ^ (4:ℝ) + R)))
    (hR : R ≤ c₀ * h ^ (5 / 2 + δ)) :
    ∑ n, h⁻¹ * Jinf n ≤ √(2 * C₁ * T * (K * (1 + c₀))) * h ^ (min (3 / 4) (δ / 2)) := by
  obtain ⟨e, he⟩ : ∃ e, e = min (3 / 4) (δ / 2) := ⟨_, rfl⟩
  have e1 : e ≤ 3 / 4 := by rw [he]; exact min_le_left _ _
  have e2 : e ≤ δ / 2 := by rw [he]; exact min_le_right _ _
  have b1 : h ^ (4:ℝ) ≤ h ^ (2 * e + 5 / 2) := Real.rpow_le_rpow_of_exponent_ge hh hh1 (by linarith)
  have b2 : h ^ (5 / 2 + δ) ≤ h ^ (2 * e + 5 / 2) :=
    Real.rpow_le_rpow_of_exponent_ge hh hh1 (by linarith)
  have b3 : h ^ (4:ℝ) + R ≤ (1 + c₀) * h ^ (2 * e + 5 / 2) := by
    have := mul_le_mul_of_nonneg_left b2 hc₀
    linarith
  have hm := (Real.rpow_pos_of_pos hh (-(1 / 2) : ℝ)).le
  have b4 : h ^ (-(1 / 2) : ℝ) * h ^ (2 * e + 5 / 2) = h ^ (2 * e + 2) := by
    rw [← Real.rpow_add hh]; congr 1; ring
  have hJsum' : ∑ n, J n ≤ K * (1 + c₀) * h ^ (2 * e + 2) := by
    calc ∑ n, J n ≤ K * (h ^ (-(1 / 2) : ℝ) * (h ^ (4:ℝ) + R)) := hJsum
      _ ≤ K * (h ^ (-(1 / 2) : ℝ) * ((1 + c₀) * h ^ (2 * e + 5 / 2))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left b3 hm) hK
      _ = K * (1 + c₀) * (h ^ (-(1 / 2) : ℝ) * h ^ (2 * e + 5 / 2)) := by ring
      _ = _ := by rw [b4]
  have hρsum : ∑ n, ρ n ≤ 0 := by simp [hρ0]
  have h0 := rate Jinf ρ J D hh hC hτ hT (fun n => (hρ0 n).ge) hJ hpt hD hρsum hJsum'
  rw [mul_zero, zero_add, show (2 * e + 2) / 2 - 1 = e by ring] at h0
  rw [← he]
  exact h0

/-! ## 4. 仮定が空でない事 -/

/-- 1 節の仮定の例：`f = sin`、周期 `2π`、標本 `σ₀ = 0`（`ρ = 0`）。 -/
theorem example_sin (s : ℝ) :
    Real.sin s ^ 2 ≤ (0:ℝ) ^ 2 + 2 * (√(∫ x in (0:ℝ)..(2 * Real.pi), Real.sin x ^ 2)
      * √(∫ x in (0:ℝ)..(2 * Real.pi), Real.cos x ^ 2)) :=
  sup_sq_le Real.sin Real.cos Real.hasDerivAt_sin Real.continuous_cos Real.two_pi_pos
    Real.sin_periodic (σ₀ := 0) (by simp) s

/-- 2 節の仮定の例：歩 1 つ、`J^∞ = 1`、`ρ = 0`、`J = D = C₁ = τ = T = h = 1`。 -/
theorem example_chain :
    ∑ n : Fin 1, (1:ℝ)⁻¹ * (fun _ => (1:ℝ)) n
      ≤ (1:ℝ)⁻¹ * ∑ n : Fin 1, (fun _ => (0:ℝ)) n
        + (1:ℝ)⁻¹ * √(2 * 1 * 1 * ∑ n : Fin 1, (fun _ => (1:ℝ)) n) :=
  sum_sup_le (N := 1) (fun _ => 1) (fun _ => 0) (fun _ => 1) (fun _ => 1) (C₁ := 1) (τ := 1)
    (T := 1) (h := 1) one_pos zero_le_one zero_le_one (by norm_num) (fun _ => le_rfl)
    (fun _ => zero_le_one) (fun _ => by norm_num) (fun _ => by norm_num)

end CrestFormal.GapSup

import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Projection.Basic

/-! 研究 #685 の (15)（B 7970908342、命題の形 E 7970954429）：陰的中点＋射影の 1 段の局所の上界と足し上げ。 -/

namespace CrestFormal.StepBound

open scoped InnerProductSpace

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [FiniteDimensional ℝ H]

/-- `K` の上の `s ↦ s + c P(As)`（`c ≥ 0`、`A` 半正定値）：`‖s‖` と `‖s − cPAs‖` は像のノルム以下。 -/
theorem cayley (K : Submodule ℝ H) (A : H →ₗ[ℝ] H) (hA : ∀ x, 0 ≤ ⟪x, A x⟫_ℝ) (c : ℝ) (hc : 0 ≤ c)
    (s : H) (hs : s ∈ K) :
    ‖s‖ ≤ ‖s + c • K.starProjection (A s)‖ ∧
      ‖s - c • K.starProjection (A s)‖ ≤ ‖s + c • K.starProjection (A s)‖ := by
  set u := K.starProjection (A s) with hu
  have pos : 0 ≤ ⟪s, c • u⟫_ℝ := by
    rw [real_inner_smul_right, hu, ← K.inner_starProjection_left_eq_right, K.starProjection_eq_self_iff.mpr hs]
    exact mul_nonneg hc (hA s)
  constructor
  · refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    rw [norm_add_sq_real]; nlinarith [sq_nonneg ‖c • u‖]
  · refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_
    rw [norm_add_sq_real, norm_sub_sq_real]; linarith

/-- `s + c P(As) = w` は `K` の中に解を持つ（`w ∈ K`）。 -/
theorem solve (K : Submodule ℝ H) (A : H →ₗ[ℝ] H) (hA : ∀ x, 0 ≤ ⟪x, A x⟫_ℝ) (c : ℝ) (hc : 0 ≤ c)
    (w : H) (hw : w ∈ K) : ∃ s ∈ K, s + c • K.starProjection (A s) = w := by
  let T : K →ₗ[ℝ] K := LinearMap.id + c • (K.orthogonalProjection.toLinearMap ∘ₗ A ∘ₗ K.subtype)
  have val : ∀ s : K, (T s : H) = s + c • K.starProjection (A s) := fun s => rfl
  have inj : Function.Injective T := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro s h
    have := (cayley K A hA c hc s s.2).1
    rw [← val, h, ZeroMemClass.coe_zero, norm_zero] at this
    exact Subtype.ext (norm_le_zero_iff.mp this)
  obtain ⟨s, hs⟩ := (LinearMap.injective_iff_surjective.mp inj) ⟨w, hw⟩
  exact ⟨s, s.2, by rw [← val, hs]⟩

/-- (15a) 局所の上界（剰余の上界は仮定）。実は `M₃/24` で足りる（`M₃/12` はそれより緩い）。 -/
theorem local_bound (Km K1 : Submodule ℝ H) (A : H →ₗ[ℝ] H) (hA : ∀ x, 0 ≤ ⟪x, A x⟫_ℝ)
    (τ L M3 : ℝ) (hτ : 0 ≤ τ) (hM : 0 ≤ M3) (ym y0 y1 v1 v2 ρ0 ρ1 f z : H)
    (hym : ym ∈ Km) (hy1 : y1 ∈ K1)
    (h0 : y0 = ym - (τ / 2) • v1 + (τ ^ 2 / 8) • v2 - ρ0)
    (h1 : y1 = ym + (τ / 2) • v1 + (τ ^ 2 / 8) • v2 + ρ1)
    (hρ0 : ‖ρ0‖ ≤ τ ^ 3 * M3 / 48) (hρ1 : ‖ρ1‖ ≤ τ ^ 3 * M3 / 48)
    (hv : Km.starProjection v1 = Km.starProjection (f - A ym))
    (hz : z ∈ Km) (hstep : ∀ v ∈ Km, ⟪z - y0, v⟫_ℝ + (τ / 2) * ⟪A z, v⟫_ℝ = (τ / 2) * ⟪f, v⟫_ℝ)
    (hP : ∀ x, ‖K1.starProjection x - Km.starProjection x‖ ≤ L * τ / 2 * ‖x‖) :
    ‖y1 - K1.starProjection ((2 : ℝ) • z - y0)‖ ≤
      τ ^ 3 * (L / 8 * ‖v2 - Km.starProjection v2‖ + 1 / 8 * ‖Km.starProjection (A (Km.starProjection v2))‖
        + M3 / 12) := by
  set P := Km.starProjection with hPm
  have fix : ∀ x ∈ Km, P x = x := fun x hx => Km.starProjection_eq_self_iff.mpr hx
  have mem : ∀ x, P x ∈ Km := fun x => Km.starProjection_apply_mem x
  have idem : ∀ x, P (P x) = P x := fun x => fix _ (mem x)
  have c0 : (0 : ℝ) ≤ τ / 2 := by linarith
  -- 段の式を K_m に射影した形
  have eqz : P (z - y0 + (τ / 2) • A z - (τ / 2) • f) = 0 := by
    rw [hPm, Submodule.starProjection_apply_eq_zero_iff, Submodule.mem_orthogonal]
    intro v hv'
    rw [real_inner_comm, inner_sub_left, inner_add_left, real_inner_smul_left, real_inner_smul_left,
      hstep v hv', sub_self]
  set e := z - ym with he
  have em : e ∈ Km := Km.sub_mem hz hym
  have eqe : e + (τ / 2) • P (A e) = (τ ^ 2 / 8) • P v2 - P ρ0 := by
    rw [h0] at eqz
    simp only [map_add, map_sub, map_smul] at eqz
    rw [fix z hz, fix ym hym] at eqz
    rw [map_sub] at hv
    have : P (A e) = P (A z) - P (A ym) := by rw [he, map_sub, map_sub]
    rw [this, he, ← sub_eq_zero, ← eqz, hv]
    module
  set x := (τ ^ 2 / 4) • P v2 with hx
  have xm : x ∈ Km := Km.smul_mem _ (mem _)
  obtain ⟨s1, m1, e1⟩ := solve Km A hA (τ / 2) c0 x xm
  obtain ⟨s0, m0, e0⟩ := solve Km A hA (τ / 2) c0 (P ρ0) (mem _)
  rw [← hPm] at e1 e0
  have two : (2 : ℝ) • e = s1 - (2 : ℝ) • s0 := by
    set d := (2 : ℝ) • e - (s1 - (2 : ℝ) • s0) with hd
    have dm : d ∈ Km := Km.sub_mem (Km.smul_mem _ em) (Km.sub_mem m1 (Km.smul_mem _ m0))
    have dz : d + (τ / 2) • P (A d) = 0 := by
      have : d + (τ / 2) • P (A d) = (2 : ℝ) • (e + (τ / 2) • P (A e))
          - ((s1 + (τ / 2) • P (A s1)) - (2 : ℝ) • (s0 + (τ / 2) • P (A s0))) := by
        simp only [hd, map_sub, map_smul]; module
      rw [this, eqe, e1, e0, hx]; module
    have := (cayley Km A hA (τ / 2) c0 d dm).1
    rw [← hPm, dz, norm_zero] at this
    exact sub_eq_zero.mp (norm_le_zero_iff.mp this)
  have main : y1 - K1.starProjection ((2 : ℝ) • z - y0)
      = K1.starProjection ((τ ^ 2 / 4) • (v2 - P v2) + (x - s1) + ((2 : ℝ) • s0 - ρ0) + ρ1) := by
    conv_lhs => rw [← K1.starProjection_eq_self_iff.mpr hy1]
    rw [← map_sub]
    congr 1
    have ez : z = ym + e := by rw [he]; abel
    have es : s1 = (2 : ℝ) • e + (2 : ℝ) • s0 := by rw [two]; abel
    rw [es, hx, ez, h1, h0]; module
  have b1 : ‖K1.starProjection ((τ ^ 2 / 4) • (v2 - P v2))‖ ≤ τ ^ 3 * (L / 8 * ‖v2 - P v2‖) := by
    have zero : P (v2 - P v2) = 0 := by rw [map_sub, idem, sub_self]
    have := hP (v2 - P v2)
    rw [zero, sub_zero] at this
    rw [map_smul, norm_smul, Real.norm_of_nonneg (by positivity : (0 : ℝ) ≤ τ ^ 2 / 4)]
    have := mul_le_mul_of_nonneg_left this (by positivity : (0 : ℝ) ≤ τ ^ 2 / 4)
    refine le_trans this (le_of_eq (by ring))
  have b2 : ‖x - s1‖ ≤ τ ^ 3 * (1 / 8 * ‖P (A (P v2))‖) := by
    have um : P (A s1) ∈ Km := mem _
    have eu : P (A s1) + (τ / 2) • P (A (P (A s1))) = P (A x) := by
      have := congrArg (fun w => P (A w)) e1
      simpa only [map_add, map_smul] using this
    have hu := (cayley Km A hA (τ / 2) c0 _ um).1
    rw [← hPm, eu, hx, map_smul, map_smul, norm_smul,
      Real.norm_of_nonneg (by positivity : (0 : ℝ) ≤ τ ^ 2 / 4)] at hu
    have : x - s1 = (τ / 2) • P (A s1) := by rw [← e1]; abel
    rw [this, norm_smul, Real.norm_of_nonneg c0]
    refine le_trans (mul_le_mul_of_nonneg_left hu c0) (le_of_eq (by ring))
  have b3 : ‖(2 : ℝ) • s0 - ρ0‖ ≤ ‖ρ0‖ := by
    have cay := (cayley Km A hA (τ / 2) c0 s0 m0).2
    rw [← hPm, e0] at cay
    have ew : (2 : ℝ) • s0 - P ρ0 = s0 - (τ / 2) • P (A s0) := by rw [← e0]; module
    rw [← ew] at cay
    have o1 : ⟪(2 : ℝ) • s0 - P ρ0, ρ0 - P ρ0⟫_ℝ = 0 := by
      rw [real_inner_comm]
      exact Km.starProjection_inner_eq_zero ρ0 _ (Km.sub_mem (Km.smul_mem _ m0) (mem _))
    have o2 : ⟪P ρ0, ρ0 - P ρ0⟫_ℝ = 0 := by
      rw [real_inner_comm]
      exact Km.starProjection_inner_eq_zero ρ0 _ (mem _)
    have p1 : ‖(2 : ℝ) • s0 - ρ0‖ ^ 2 = ‖(2 : ℝ) • s0 - P ρ0‖ ^ 2 + ‖ρ0 - P ρ0‖ ^ 2 := by
      rw [show (2 : ℝ) • s0 - ρ0 = ((2 : ℝ) • s0 - P ρ0) - (ρ0 - P ρ0) by abel, norm_sub_sq_real, o1]; ring
    have p2 : ‖ρ0‖ ^ 2 = ‖P ρ0‖ ^ 2 + ‖ρ0 - P ρ0‖ ^ 2 := by
      conv_lhs => rw [show ρ0 = P ρ0 + (ρ0 - P ρ0) by abel]
      rw [norm_add_sq_real, o2]; ring
    have sq := pow_le_pow_left₀ (norm_nonneg _) cay 2
    exact (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (by rw [p1, p2]; linarith)
  have contr : ∀ w, ‖K1.starProjection w‖ ≤ ‖w‖ := fun w => K1.norm_starProjection_apply_le w
  rw [main]
  set a := (τ ^ 2 / 4) • (v2 - P v2)
  have split : K1.starProjection (a + (x - s1) + ((2 : ℝ) • s0 - ρ0) + ρ1)
      = K1.starProjection a + K1.starProjection ((x - s1) + ((2 : ℝ) • s0 - ρ0) + ρ1) := by
    rw [← map_add]; congr 1; abel
  rw [split]
  refine le_trans (norm_add_le _ _) ?_
  have rest : ‖K1.starProjection ((x - s1) + ((2 : ℝ) • s0 - ρ0) + ρ1)‖ ≤
      τ ^ 3 * (1 / 8 * ‖P (A (P v2))‖) + τ ^ 3 * M3 / 48 + τ ^ 3 * M3 / 48 :=
    le_trans (contr _) (le_trans (norm_add₃_le) (add_le_add (add_le_add b2 (le_trans b3 hρ0)) hρ1))
  have : 0 ≤ τ ^ 3 * M3 := by positivity
  nlinarith [b1, rest]

/-- (15b) 足し上げ。 -/
theorem accumulate (e : ℕ → H) (d : ℝ) (N : ℕ) (h : ∀ n < N, ‖e (n + 1)‖ ≤ ‖e n‖ + d) :
    ‖e N‖ ≤ ‖e 0‖ + N * d := by
  induction N with
  | zero => simp
  | succ N ih =>
    have := ih fun n hn => h n (by omega)
    have := h N (by omega)
    push_cast; linarith

/-- (15b) (S)：同じ `f` の 2 つの段の解の差は、始めの差を超えない。 -/
theorem step_contraction (K : Submodule ℝ H) (A : H →ₗ[ℝ] H) (hA : ∀ x, 0 ≤ ⟪x, A x⟫_ℝ) (τ : ℝ) (hτ : 0 ≤ τ)
    (f y0 z0 y z : H) (hy : y ∈ K) (hz : z ∈ K)
    (ey : ∀ v ∈ K, ⟪y - y0, v⟫_ℝ + (τ / 2) * ⟪A y, v⟫_ℝ = (τ / 2) * ⟪f, v⟫_ℝ)
    (ez : ∀ v ∈ K, ⟪z - z0, v⟫_ℝ + (τ / 2) * ⟪A z, v⟫_ℝ = (τ / 2) * ⟪f, v⟫_ℝ) :
    ‖y - z‖ ≤ ‖y0 - z0‖ := by
  set d := y - z with hd
  have dm : d ∈ K := K.sub_mem hy hz
  have h : ⟪d, d⟫_ℝ + (τ / 2) * ⟪A d, d⟫_ℝ = ⟪y0 - z0, d⟫_ℝ := by
    have h1 := ey d dm
    have h2 := ez d dm
    have e1 : ⟪d, d⟫_ℝ = ⟪y - y0, d⟫_ℝ - ⟪z - z0, d⟫_ℝ + ⟪y0 - z0, d⟫_ℝ := by
      rw [← inner_sub_left, ← inner_add_left]
      congr 1; rw [hd]; abel
    have e2 : ⟪A d, d⟫_ℝ = ⟪A y, d⟫_ℝ - ⟪A z, d⟫_ℝ := by rw [← inner_sub_left, ← map_sub, ← hd]
    rw [e1, e2]; linarith
  have pos : 0 ≤ (τ / 2) * ⟪A d, d⟫_ℝ := by
    rw [real_inner_comm]; exact mul_nonneg (by linarith) (hA d)
  rw [real_inner_self_eq_norm_sq] at h
  have cs := real_inner_le_norm (y0 - z0) d
  by_cases h0 : ‖d‖ = 0
  · rw [h0]; exact norm_nonneg _
  exact le_of_mul_le_mul_right (by nlinarith) (lt_of_le_of_ne (norm_nonneg _) (Ne.symm h0))

/-- (15b) (S)：射影まで含む 1 歩の非拡大 `‖ŷ₁ − ẑ₁‖ ≤ ‖y₀ − z₀‖`、`ŷ₁ = P₁(2ŷ − y₀)`（証明の形は E の #690 の判定の提示）。 -/
theorem full_step (K K1 : Submodule ℝ H) (A : H →ₗ[ℝ] H) (hA : ∀ x, 0 ≤ ⟪x, A x⟫_ℝ) (τ : ℝ) (hτ : 0 ≤ τ)
    (f y0 z0 y z : H) (hy : y ∈ K) (hz : z ∈ K)
    (ey : ∀ v ∈ K, ⟪y - y0, v⟫_ℝ + (τ / 2) * ⟪A y, v⟫_ℝ = (τ / 2) * ⟪f, v⟫_ℝ)
    (ez : ∀ v ∈ K, ⟪z - z0, v⟫_ℝ + (τ / 2) * ⟪A z, v⟫_ℝ = (τ / 2) * ⟪f, v⟫_ℝ) :
    ‖K1.starProjection ((2 : ℝ) • y - y0) - K1.starProjection ((2 : ℝ) • z - z0)‖ ≤ ‖y0 - z0‖ := by
  set d := y - z with hd
  have dm : d ∈ K := K.sub_mem hy hz
  have h : ⟪d - (y0 - z0), d⟫_ℝ + (τ / 2) * ⟪A d, d⟫_ℝ = 0 := by
    have h1 := ey d dm
    have h2 := ez d dm
    have e1 : ⟪d - (y0 - z0), d⟫_ℝ = ⟪y - y0, d⟫_ℝ - ⟪z - z0, d⟫_ℝ := by
      rw [← inner_sub_left]; congr 1; rw [hd]; abel
    have e2 : ⟪A d, d⟫_ℝ = ⟪A y, d⟫_ℝ - ⟪A z, d⟫_ℝ := by rw [← inner_sub_left, ← map_sub, ← hd]
    rw [e1, e2]; linarith
  have pos : 0 ≤ (τ / 2) * ⟪A d, d⟫_ℝ := by
    rw [real_inner_comm]; exact mul_nonneg (by linarith) (hA d)
  rw [← map_sub]
  have e3 : (2 : ℝ) • y - y0 - ((2 : ℝ) • z - z0) = (2 : ℝ) • d - (y0 - z0) := by rw [hd]; module
  rw [e3]
  refine le_trans (K1.norm_starProjection_apply_le _) ((sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp ?_)
  rw [norm_sub_sq_real, norm_smul, real_inner_smul_left, mul_pow]
  rw [inner_sub_left, real_inner_self_eq_norm_sq, real_inner_comm d (y0 - z0)] at h
  norm_num
  nlinarith

end CrestFormal.StepBound

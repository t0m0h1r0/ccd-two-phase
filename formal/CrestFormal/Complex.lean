import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.ZMod.Basic
import Mathlib.MeasureTheory.Measure.MeasureSpace
import Mathlib.Dynamics.Ergodic.MeasurePreserving

/-! 研究 #685 の (24)(25)（B 7977227558、命題の形 E 7977243092）：小片の流量と頂点の値・移動する領域の体積の収支。 -/

namespace CrestFormal.Complex

open Finset MeasureTheory

theorem fin_cycle (m : ℕ) {G : Type*} [AddCommGroup G] (F : Fin (m + 1) → G) (h : ∑ i, F i = 0) :
    ∃ ψ : Fin (m + 1) → G, ∀ i, F i = ψ (i + 1) - ψ i := by
  refine ⟨fun i => ∑ j ∈ Finset.Iio i, F j, fun i => ?_⟩
  have ins : Finset.Iic i = insert i (Finset.Iio i) := (Finset.Iio_insert i).symm
  have s : ∑ j ∈ Finset.Iic i, F j = F i + ∑ j ∈ Finset.Iio i, F j := by
    rw [ins, sum_insert (by simp)]
  change F i = (∑ j ∈ Finset.Iio (i + 1), F j) - ∑ j ∈ Finset.Iio i, F j
  by_cases hi : i = Fin.last m
  · have e1 : i + 1 = 0 := by rw [hi]; exact Fin.last_add_one m
    have e2 : Finset.Iic i = univ := by
      ext j; simp [hi, Fin.le_last]
    have e3 : Finset.Iio (0 : Fin (m + 1)) = ∅ := by
      ext j; simp
    rw [e2, h] at s
    rw [e1, e3, sum_empty, zero_sub]
    exact eq_neg_of_add_eq_zero_left s.symm
  · have e : Finset.Iio (i + 1) = Finset.Iic i := by
      ext j
      have lt : i < Fin.last m := lt_of_le_of_ne (Fin.le_last i) hi
      rw [mem_Iio, mem_Iic, Fin.lt_def, Fin.le_def, Fin.val_add_one_of_lt lt]
      omega
    rw [e, s]; abel

/-- (24a) 1 つの小片（`k` 本の辺の輪、`k ≥ 1`）：`Σ F = 0 ⇔ F_i = ψ_{i+1} − ψ_i`。 -/
theorem cycle_exact {k : ℕ} [NeZero k] {G : Type*} [AddCommGroup G] (F : ZMod k → G) :
    ∑ i, F i = 0 ↔ ∃ ψ : ZMod k → G, ∀ i, F i = ψ (i + 1) - ψ i := by
  constructor
  · intro h
    obtain ⟨m, rfl⟩ : ∃ m, k = m + 1 := ⟨k - 1, (Nat.succ_pred_eq_of_ne_zero (NeZero.ne k)).symm⟩
    exact fin_cycle m F h
  · rintro ⟨ψ, hψ⟩
    simp only [hψ, sum_sub_distrib]
    rw [sub_eq_zero]
    exact Equiv.sum_comp (Equiv.addRight (1 : ZMod k)) ψ

/-- (24a) `ψ` は定数を除いて一意。 -/
theorem cycle_unique {k : ℕ} [NeZero k] {G : Type*} [AddCommGroup G] (ψ φ : ZMod k → G)
    (h : ∀ i, ψ (i + 1) - ψ i = φ (i + 1) - φ i) : ∃ c, ∀ i, ψ i = φ i + c := by
  refine ⟨ψ 0 - φ 0, fun i => ?_⟩
  have step : ∀ i, ψ (i + 1) - φ (i + 1) = ψ i - φ i := by
    intro i
    have := h i
    rw [sub_eq_sub_iff_sub_eq_sub] at this
    exact this
  have nat : ∀ m : ℕ, ψ (m : ZMod k) - φ (m : ZMod k) = ψ 0 - φ 0 := by
    intro m
    induction m with
    | zero => simp
    | succ m ih => rw [Nat.cast_succ, step, ih]
  have := nat i.val
  rw [ZMod.natCast_zmod_val] at this
  rw [← this]; abel

/-- (24b) 面の境が閉じた歩みなら `D(Gψ) = 0`。`src・dst` は辺の始点・終点、`σ` は歩む向き。 -/
theorem closed_walk {V E G : Type*} [AddCommGroup G] (src dst : E → V) (ψ : V → G) (m : ℕ)
    (v : ℕ → V) (e : ℕ → E) (σ : ℕ → ℤ) (closed : v m = v 0)
    (walk : ∀ j < m, (σ j = 1 ∧ src (e j) = v j ∧ dst (e j) = v (j + 1)) ∨
      (σ j = -1 ∧ dst (e j) = v j ∧ src (e j) = v (j + 1))) :
    ∑ j ∈ range m, σ j • (ψ (dst (e j)) - ψ (src (e j))) = 0 := by
  have : ∀ j ∈ range m, σ j • (ψ (dst (e j)) - ψ (src (e j))) = ψ (v (j + 1)) - ψ (v j) := by
    intro j hj
    rcases walk j (mem_range.mp hj) with ⟨h, h1, h2⟩ | ⟨h, h1, h2⟩
    · rw [h, h1, h2, one_zsmul]
    · rw [h, h1, h2, neg_one_zsmul, neg_sub]
  rw [sum_congr rfl this, sum_range_sub (fun j => ψ (v j)), closed, sub_self]

/-- (25) 体積を保つ可測な全単射 `Φ`、`Ω⁺ = Φ(Ω⁻)`：固定の `K` で「後 ＋ 出た分 ＝ 前 ＋ 入った分」。 -/
theorem volume_balance {α : Type*} [MeasurableSpace α] (μ : Measure α) (Φ : α ≃ᵐ α)
    (hΦ : MeasurePreserving Φ μ μ) (Ω K : Set α) (hK : MeasurableSet K) :
    μ (K ∩ Φ '' Ω) + μ ((Ω ∩ K) \ Φ ⁻¹' K) = μ (K ∩ Ω) + μ ((Ω ∩ Φ ⁻¹' K) \ K) := by
  have pre : μ (K ∩ Φ '' Ω) = μ (Ω ∩ Φ ⁻¹' K) := by
    rw [← hΦ.measure_preimage_equiv, Set.preimage_inter, Set.preimage_image_eq _ Φ.injective, Set.inter_comm]
  have hK' : MeasurableSet (Φ ⁻¹' K) := Φ.measurable hK
  have a := measure_inter_add_sdiff (μ := μ) (Ω ∩ Φ ⁻¹' K) hK
  have b := measure_inter_add_sdiff (μ := μ) (Ω ∩ K) hK'
  have c : Ω ∩ K ∩ Φ ⁻¹' K = Ω ∩ Φ ⁻¹' K ∩ K := by
    rw [Set.inter_assoc, Set.inter_comm K, ← Set.inter_assoc]
  rw [pre, Set.inter_comm K Ω, ← a, ← b, c]
  ac_rfl

end CrestFormal.Complex

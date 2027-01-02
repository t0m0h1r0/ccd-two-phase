import Mathlib

/-! 研究 #1211（元の紙は #1201 の補題 r′ の ④）：配置を替えた時の右逆の代数。一般の命題。

`An E = 1`、`M := (Ak − An) E`、`‖M‖ ≤ q < 1` から、`Ak E = 1 + M` は単元で、
`Ek := E (Ak E)⁻¹` は `Ak` の右逆。大きさ・`E` との差の等式と大きさ・重みつき（半ノルム）の大きさを出す。

証明した事：`comp_shiftE`（右逆）、`norm_shiftE_le`・`norm_shiftE_sub_le`（大きさと差）、
`shiftE_sub`（差の等式）、`seminorm_shiftE_le`・`seminorm_shiftE_sub_le`（重みつき）、
`shiftE_self`（配置が同じ時）、`shiftE_range`（値域）、`nonvacuous`（仮定の全部を満たす例）。

限り：窓 `‖M‖ ≤ q < 1`、`E` が右逆である事、重みつきの上界（`M` の `qW`、`E` の `C`。
`E` 自身の裾が指数で減る事に当たる）は仮定で、CREST で成るかは Lean の外。
#1201 の紙の確かめの代わりではない。 -/

namespace CrestFormal.RightInverseShift

variable {V D : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup D] [NormedSpace ℝ D]

/-- 配置の替わりの分 `M = (Ak − An) E`。 -/
noncomputable def shiftM (An Ak : V →L[ℝ] D) (E : D →L[ℝ] V) : D →L[ℝ] D := (Ak - An).comp E

/-- `S = (Ak E)⁻¹`（単元でない時は 0 と定める `Ring.inverse`。単元である事は `isUnit_comp`）。 -/
noncomputable def shiftInv (Ak : V →L[ℝ] D) (E : D →L[ℝ] V) : D →L[ℝ] D :=
  Ring.inverse (Ak.comp E : D →L[ℝ] D)

/-- 替えた配置の右逆 `Ek = E (Ak E)⁻¹`。 -/
noncomputable def shiftE (Ak : V →L[ℝ] D) (E : D →L[ℝ] V) : D →L[ℝ] V := E.comp (shiftInv Ak E)

/-- `Ek` の値域は `E` の値域の中。 -/
theorem shiftE_range (Ak : V →L[ℝ] D) (E : D →L[ℝ] V) (d : D) : ∃ d', shiftE Ak E d = E d' :=
  ⟨shiftInv Ak E d, rfl⟩

/-- 配置が同じなら右逆は替わらない。 -/
theorem shiftE_self {An : V →L[ℝ] D} {E : D →L[ℝ] V} (hA : An.comp E = 1) : shiftE An E = E := by
  have h : shiftInv An E = 1 := by
    rw [shiftInv, hA]
    exact Ring.inverse_one _
  rw [shiftE, h]
  exact ContinuousLinearMap.comp_id E

/-- `Ak E = 1 + M`。 -/
theorem comp_eq {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V} (hA : An.comp E = 1) :
    Ak.comp E = 1 + shiftM An Ak E := by
  rw [shiftM, ContinuousLinearMap.sub_comp, hA]
  exact (add_sub_cancel _ _).symm

/-- 窓 `‖M‖ ≤ q < 1` の中で `Ak E` は単元。 -/
theorem isUnit_comp [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) :
    IsUnit (Ak.comp E : D →L[ℝ] D) := by
  have hlt : ‖-(shiftM An Ak E)‖ < 1 := by
    rw [norm_neg]
    exact lt_of_le_of_lt hM hq
  have h := isUnit_one_sub_of_norm_lt_one hlt
  rw [sub_neg_eq_add] at h
  rw [comp_eq Ak hA]
  exact h

/-- `(Ak E) S = 1`。 -/
theorem mul_shiftInv [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) :
    (Ak.comp E : D →L[ℝ] D) * shiftInv Ak E = 1 :=
  Ring.mul_inverse_cancel _ (isUnit_comp Ak hA hq hM)

/-- ① `Ek` は `Ak` の右逆。 -/
theorem comp_shiftE [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) :
    Ak.comp (shiftE Ak E) = 1 := by
  have h := mul_shiftInv Ak hA hq hM
  rw [shiftE, ← ContinuousLinearMap.comp_assoc]
  exact h

/-- `S d = d − M (S d)`。 -/
theorem shiftInv_apply [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) (d : D) :
    shiftInv Ak E d = d - shiftM An Ak E (shiftInv Ak E d) := by
  have h := mul_shiftInv Ak hA hq hM
  rw [comp_eq Ak hA, add_mul, one_mul] at h
  have h1 := congrArg (fun f : D →L[ℝ] D => f d) h
  have h2 : shiftInv Ak E d + shiftM An Ak E (shiftInv Ak E d) = d := h1
  exact eq_sub_of_add_eq h2

/-- `(Ek − E) d = −E (M (S d))`。 -/
theorem shiftE_sub_apply [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) (d : D) :
    (shiftE Ak E - E) d = -(E (shiftM An Ak E (shiftInv Ak E d))) := by
  have h := shiftInv_apply Ak hA hq hM d
  have h1 : E (shiftInv Ak E d) = E d - E (shiftM An Ak E (shiftInv Ak E d)) :=
    calc E (shiftInv Ak E d) = E (d - shiftM An Ak E (shiftInv Ak E d)) := by rw [← h]
      _ = E d - E (shiftM An Ak E (shiftInv Ak E d)) := map_sub E _ _
  have h2 : (shiftE Ak E - E) d = E (shiftInv Ak E d) - E d := rfl
  rw [h2, h1]
  abel

/-- ② 差の等式 `Ek − E = −E (M S)`。 -/
theorem shiftE_sub [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) :
    shiftE Ak E - E = -(E.comp (shiftM An Ak E * shiftInv Ak E)) := by
  refine ContinuousLinearMap.ext fun d => ?_
  have h := shiftE_sub_apply Ak hA hq hM d
  exact h

/-- 重みつきの `S` の大きさ。級数は使わず、`S d = d − M (S d)` だけから出す。 -/
theorem seminorm_shiftInv_le [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q)
    (pD : Seminorm ℝ D) {qW : ℝ} (hqW : qW < 1)
    (hMW : ∀ d, pD (shiftM An Ak E d) ≤ qW * pD d) (d : D) :
    pD (shiftInv Ak E d) ≤ pD d / (1 - qW) := by
  have hpos : 0 < 1 - qW := by linarith
  have h := shiftInv_apply Ak hA hq hM d
  have h1 : pD (shiftInv Ak E d) ≤ pD d + qW * pD (shiftInv Ak E d) :=
    calc pD (shiftInv Ak E d) = pD (d - shiftM An Ak E (shiftInv Ak E d)) := by rw [← h]
      _ ≤ pD d + pD (shiftM An Ak E (shiftInv Ak E d)) := map_sub_le_add pD _ _
      _ ≤ pD d + qW * pD (shiftInv Ak E d) := add_le_add le_rfl (hMW _)
  rw [le_div_iff₀ hpos]
  nlinarith

/-- ③ 重みつきの `Ek` の大きさ。`q` は逆が在る事だけに使い、結論に出ない。 -/
theorem seminorm_shiftE_le [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q)
    (pD : Seminorm ℝ D) (pV : Seminorm ℝ V) {qW C : ℝ} (hqW : qW < 1) (hC : 0 ≤ C)
    (hMW : ∀ d, pD (shiftM An Ak E d) ≤ qW * pD d) (hE : ∀ d, pV (E d) ≤ C * pD d) (d : D) :
    pV (shiftE Ak E d) ≤ C / (1 - qW) * pD d := by
  have hS := seminorm_shiftInv_le Ak hA hq hM pD hqW hMW d
  calc pV (shiftE Ak E d) = pV (E (shiftInv Ak E d)) := rfl
    _ ≤ C * pD (shiftInv Ak E d) := hE _
    _ ≤ C * (pD d / (1 - qW)) := mul_le_mul_of_nonneg_left hS hC
    _ = C / (1 - qW) * pD d := by ring

/-- ③ 重みつきの `Ek − E` の大きさ。 -/
theorem seminorm_shiftE_sub_le [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D)
    {E : D →L[ℝ] V} (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q)
    (pD : Seminorm ℝ D) (pV : Seminorm ℝ V) {qW C : ℝ} (hqW0 : 0 ≤ qW) (hqW : qW < 1) (hC : 0 ≤ C)
    (hMW : ∀ d, pD (shiftM An Ak E d) ≤ qW * pD d) (hE : ∀ d, pV (E d) ≤ C * pD d) (d : D) :
    pV ((shiftE Ak E - E) d) ≤ C * qW / (1 - qW) * pD d := by
  have hS := seminorm_shiftInv_le Ak hA hq hM pD hqW hMW d
  have hMS : pD (shiftM An Ak E (shiftInv Ak E d)) ≤ qW * (pD d / (1 - qW)) :=
    (hMW _).trans (mul_le_mul_of_nonneg_left hS hqW0)
  calc pV ((shiftE Ak E - E) d) = pV (-(E (shiftM An Ak E (shiftInv Ak E d)))) := by
        rw [shiftE_sub_apply Ak hA hq hM d]
    _ = pV (E (shiftM An Ak E (shiftInv Ak E d))) := map_neg_eq_map pV _
    _ ≤ C * pD (shiftM An Ak E (shiftInv Ak E d)) := hE _
    _ ≤ C * (qW * (pD d / (1 - qW))) := mul_le_mul_of_nonneg_left hMS hC
    _ = C * qW / (1 - qW) * pD d := by ring

/-- ① `Ek` の大きさ（③ にノルムの半ノルムを入れた系）。 -/
theorem norm_shiftE_le [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) (d : D) :
    ‖shiftE Ak E d‖ ≤ ‖E‖ / (1 - q) * ‖d‖ := by
  have hMW : ∀ x, normSeminorm ℝ D (shiftM An Ak E x) ≤ q * normSeminorm ℝ D x := fun x => by
    simpa only [coe_normSeminorm] using (shiftM An Ak E).le_of_opNorm_le hM x
  have hE : ∀ x, normSeminorm ℝ V (E x) ≤ ‖E‖ * normSeminorm ℝ D x := fun x => by
    simpa only [coe_normSeminorm] using E.le_opNorm x
  have h := seminorm_shiftE_le Ak hA hq hM (normSeminorm ℝ D) (normSeminorm ℝ V) hq
    (norm_nonneg E) hMW hE d
  simpa only [coe_normSeminorm] using h

/-- ② `Ek − E` の大きさ（③ にノルムの半ノルムを入れた系）。 -/
theorem norm_shiftE_sub_le [CompleteSpace D] {An : V →L[ℝ] D} (Ak : V →L[ℝ] D) {E : D →L[ℝ] V}
    (hA : An.comp E = 1) {q : ℝ} (hq : q < 1) (hM : ‖shiftM An Ak E‖ ≤ q) (d : D) :
    ‖(shiftE Ak E - E) d‖ ≤ ‖E‖ * q / (1 - q) * ‖d‖ := by
  have hq0 : 0 ≤ q := (norm_nonneg _).trans hM
  have hMW : ∀ x, normSeminorm ℝ D (shiftM An Ak E x) ≤ q * normSeminorm ℝ D x := fun x => by
    simpa only [coe_normSeminorm] using (shiftM An Ak E).le_of_opNorm_le hM x
  have hE : ∀ x, normSeminorm ℝ V (E x) ≤ ‖E‖ * normSeminorm ℝ D x := fun x => by
    simpa only [coe_normSeminorm] using E.le_opNorm x
  have h := seminorm_shiftE_sub_le Ak hA hq hM (normSeminorm ℝ D) (normSeminorm ℝ V) hq0 hq
    (norm_nonneg E) hMW hE d
  simpa only [coe_normSeminorm] using h

/-- 空虚でない例（`V = D = ℝ`、`An = E = 1`、`Ak = 3/2`、`M = 1/2`、重みはどちらも絶対値）：
仮定の全部を満たし、`M ≠ 0`・`Ak ≠ An`・`Ek ≠ E` で、重みも 0 でない。 -/
theorem nonvacuous : ∃ (An Ak E : ℝ →L[ℝ] ℝ) (pD pV : Seminorm ℝ ℝ) (q qW C : ℝ),
    An.comp E = 1 ∧ q < 1 ∧ ‖shiftM An Ak E‖ ≤ q ∧ 0 ≤ C ∧ 0 ≤ qW ∧ qW < 1 ∧
      (∀ d, pD (shiftM An Ak E d) ≤ qW * pD d) ∧ (∀ d, pV (E d) ≤ C * pD d) ∧
      shiftM An Ak E ≠ 0 ∧ Ak ≠ An ∧ shiftE Ak E ≠ E ∧ 0 < pD 1 := by
  obtain ⟨N, hNd⟩ : ∃ N : ℝ →L[ℝ] ℝ, ∀ d, N d = 1 / 2 * d :=
    ⟨(1 / 2 : ℝ) • (1 : ℝ →L[ℝ] ℝ), fun d => by simp⟩
  have hNn : ∀ d, ‖N d‖ = 1 / 2 * ‖d‖ := fun d => by
    rw [hNd d, norm_mul, Real.norm_of_nonneg (by norm_num : (0:ℝ) ≤ 1 / 2)]
  have hNle : ‖N‖ ≤ 1 / 2 := N.opNorm_le_bound (by norm_num) fun x => (hNn x).le
  have hN0 : N ≠ 0 := by
    intro h
    have h1 : (0:ℝ) = 1 / 2 * 1 :=
      calc (0:ℝ) = (0 : ℝ →L[ℝ] ℝ) 1 := rfl
        _ = N 1 := by rw [h]
        _ = 1 / 2 * 1 := hNd 1
    norm_num at h1
  have hA : (1 : ℝ →L[ℝ] ℝ).comp (1 : ℝ →L[ℝ] ℝ) = 1 := ContinuousLinearMap.comp_id _
  have hMN : shiftM (1 : ℝ →L[ℝ] ℝ) (1 + N) 1 = N :=
    calc shiftM (1 : ℝ →L[ℝ] ℝ) (1 + N) 1 = (1 + N - 1).comp (1 : ℝ →L[ℝ] ℝ) := rfl
      _ = N.comp (1 : ℝ →L[ℝ] ℝ) := by rw [add_sub_cancel_left]
      _ = N := ContinuousLinearMap.comp_id N
  have hMle : ‖shiftM (1 : ℝ →L[ℝ] ℝ) (1 + N) 1‖ ≤ 1 / 2 := by
    rw [hMN]
    exact hNle
  have hhalf : (1 / 2 : ℝ) < 1 := by norm_num
  have hAk : (1 : ℝ →L[ℝ] ℝ) + N ≠ 1 := by
    intro h
    apply hN0
    calc N = 1 + N - 1 := (add_sub_cancel_left 1 N).symm
      _ = 1 - 1 := by rw [h]
      _ = 0 := sub_self 1
  have hEk : shiftE ((1 : ℝ →L[ℝ] ℝ) + N) 1 ≠ 1 := by
    intro h
    have h1 := comp_shiftE ((1 : ℝ →L[ℝ] ℝ) + N) hA hhalf hMle
    rw [h] at h1
    exact hAk ((ContinuousLinearMap.comp_id ((1 : ℝ →L[ℝ] ℝ) + N)).symm.trans h1)
  have hMW : ∀ d, normSeminorm ℝ ℝ (shiftM (1 : ℝ →L[ℝ] ℝ) (1 + N) 1 d)
      ≤ 1 / 2 * normSeminorm ℝ ℝ d := fun d => by
    rw [hMN]
    simpa only [coe_normSeminorm] using (hNn d).le
  have hEW : ∀ d, normSeminorm ℝ ℝ ((1 : ℝ →L[ℝ] ℝ) d) ≤ 1 * normSeminorm ℝ ℝ d := fun d =>
    le_of_eq (one_mul (normSeminorm ℝ ℝ d)).symm
  have hp : 0 < normSeminorm ℝ ℝ 1 := by
    rw [coe_normSeminorm, norm_one]
    exact one_pos
  have hM0 : shiftM (1 : ℝ →L[ℝ] ℝ) (1 + N) 1 ≠ 0 := by
    rw [hMN]
    exact hN0
  exact ⟨1, 1 + N, 1, normSeminorm ℝ ℝ, normSeminorm ℝ ℝ, 1 / 2, 1 / 2, 1, hA, hhalf, hMle,
    zero_le_one, by norm_num, hhalf, hMW, hEW, hM0, hAk, hEk, hp⟩

end CrestFormal.RightInverseShift

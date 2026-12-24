import Mathlib

/-! 研究 #684（L2 の対象 6）：冪の数え。`τ ≍ h²` の下で「1 歩の大きさ × 歩の数 → 和の冪」と、
長い時間（ノート 186 の 16.4、外側の定理 2 の表）の「行の和が定数以下 ⇔ `T` の範囲」。
1 歩の大きさそのもの（表の左の列）は仮定で、ここでは示さない。 -/

namespace CrestFormal.L2.Powers

open Finset Real

/-- 1 歩 `≤ K τ^a h^b`、`c₁h² ≤ τ ≤ c₂h²`、`Nτ ≤ T` なら、和は `≤ K·max(c₁^{a−1}, c₂^{a−1})·T·h^{2a+b−2}`。
`a`・`b` は実数で、`a < 1` でもよい。`h ≤ 1` は要らない。 -/
theorem sum_power {h τ c1 c2 T K : ℝ} (a b : ℝ) (hh : 0 < h) (hc : 0 < c1) (lo : c1 * h ^ 2 ≤ τ)
    (hi : τ ≤ c2 * h ^ 2) (hK : 0 ≤ K) (N : ℕ) (hN : N * τ ≤ T) (s : ℕ → ℝ)
    (hs : ∀ n < N, s n ≤ K * τ ^ a * h ^ b) :
    ∑ n ∈ range N, s n ≤ K * max (c1 ^ (a - 1)) (c2 ^ (a - 1)) * T * h ^ (2 * a + b - 2) := by
  have h2 : 0 < h ^ 2 := by positivity
  have t0 : 0 < τ := lt_of_lt_of_le (by positivity) lo
  have c20 : 0 < c2 := by
    by_contra hn
    have := mul_nonpos_of_nonpos_of_nonneg (not_lt.mp hn) h2.le
    linarith
  have T0 : 0 ≤ T := (by positivity : (0:ℝ) ≤ N * τ).trans hN
  have pw : ∀ c : ℝ, 0 < c → (c * h ^ 2) ^ (a - 1) = c ^ (a - 1) * h ^ (2 * (a - 1)) := by
    intro c hc
    rw [mul_rpow hc.le h2.le, ← rpow_natCast h 2, ← rpow_mul hh.le]; norm_num
  have key : τ ^ (a - 1) ≤ max (c1 ^ (a - 1)) (c2 ^ (a - 1)) * h ^ (2 * (a - 1)) := by
    rcases le_total 1 a with ha | ha
    · calc τ ^ (a - 1) ≤ (c2 * h ^ 2) ^ (a - 1) := rpow_le_rpow t0.le hi (by linarith)
        _ = _ := pw c2 c20
        _ ≤ _ := by gcongr; exact le_max_right _ _
    · calc τ ^ (a - 1) ≤ (c1 * h ^ 2) ^ (a - 1) := rpow_le_rpow_of_nonpos (by positivity) lo (by linarith)
        _ = _ := pw c1 hc
        _ ≤ _ := by gcongr; exact le_max_left _ _
  have ta : τ ^ a = τ * τ ^ (a - 1) := by
    rw [rpow_sub_one t0.ne']; field_simp
  calc ∑ n ∈ range N, s n ≤ ∑ _n ∈ range N, K * τ ^ a * h ^ b :=
        sum_le_sum fun n hn => hs n (by simpa using hn)
    _ = K * (N * τ) * τ ^ (a - 1) * h ^ b := by
        rw [sum_const, card_range, nsmul_eq_mul, ta]; ring
    _ ≤ K * T * (max (c1 ^ (a - 1)) (c2 ^ (a - 1)) * h ^ (2 * (a - 1))) * h ^ b := by gcongr
    _ = K * max (c1 ^ (a - 1)) (c2 ^ (a - 1)) * T * (h ^ (2 * (a - 1)) * h ^ b) := by ring
    _ = _ := by rw [← rpow_add hh]; ring_nf

/-- 替わる場所の数え：総数 `≤ C h^{−p}`、1 か所 `≤ K h^b` なら、和は `≤ C·K·h^{b−p}`（刻みに依らない）。 -/
theorem count_power {ι : Type*} (S : Finset ι) {h C K : ℝ} (p b : ℝ) (hh : 0 < h) (hK : 0 ≤ K)
    (hS : (S.card : ℝ) ≤ C * h ^ (-p)) (s : ι → ℝ) (hs : ∀ i ∈ S, s i ≤ K * h ^ b) :
    ∑ i ∈ S, s i ≤ C * K * h ^ (b - p) := by
  calc ∑ i ∈ S, s i ≤ ∑ _i ∈ S, K * h ^ b := sum_le_sum hs
    _ = S.card * (K * h ^ b) := by rw [sum_const, nsmul_eq_mul]
    _ ≤ C * h ^ (-p) * (K * h ^ b) := by gcongr
    _ = C * K * (h ^ (-p) * h ^ b) := by ring
    _ = _ := by rw [← rpow_add hh]; ring_nf

/-- 長い時間の表の 1 行：`h^s ℒ^k T^α ≤ c^α ⇔ T ≤ c·h^{−s/α}·ℒ^{−k/α}`。範囲の冪はちょうど `s/α`。 -/
theorem row_iff {h l T c : ℝ} (s k α : ℝ) (hh : 0 < h) (hl : 0 < l) (hT : 0 ≤ T) (hc : 0 ≤ c)
    (hα : 0 < α) : h ^ s * l ^ k * T ^ α ≤ c ^ α ↔ T ≤ c * h ^ (-(s / α)) * l ^ (-(k / α)) := by
  have hs : 0 < h ^ s := rpow_pos_of_pos hh _
  have hk : 0 < l ^ k := rpow_pos_of_pos hl _
  have e : (c * h ^ (-(s / α)) * l ^ (-(k / α))) ^ α = c ^ α / (h ^ s * l ^ k) := by
    rw [mul_rpow (by positivity) (by positivity), mul_rpow hc (by positivity), ← rpow_mul hh.le,
      ← rpow_mul hl.le]
    have e1 : -(s / α) * α = -s := by field_simp
    have e2 : -(k / α) * α = -k := by field_simp
    rw [e1, e2, rpow_neg hh.le, rpow_neg hl.le]; field_simp
  rw [← rpow_le_rpow_iff hT (by positivity) hα, e, le_div_iff₀ (by positivity), mul_comm]

/-- (i) 格子の線の折れ：`h T ≤ c ⇔ T ≤ c h^{−1}`（`|V|³` は c に入れて読む）。 -/
theorem row_i {h T c : ℝ} (hh : 0 < h) (hT : 0 ≤ T) (hc : 0 ≤ c) :
    h ^ (1:ℝ) * T ^ (1:ℝ) ≤ c ^ (1:ℝ) ↔ T ≤ c * h ^ (-1:ℝ) := by
  have := row_iff (l := 1) 1 0 1 hh one_pos hT hc one_pos
  norm_num at this ⊢; exact this

/-- (ii) Θ の隙間の帯：`h^{5/2} ℒ √T ≤ √c ⇔ T ≤ c h^{−5}/ℒ²`。 -/
theorem row_ii {h l T c : ℝ} (hh : 0 < h) (hl : 0 < l) (hT : 0 ≤ T) (hc : 0 ≤ c) :
    h ^ (5 / 2 : ℝ) * l ^ (1:ℝ) * T ^ (1 / 2 : ℝ) ≤ c ^ (1 / 2 : ℝ)
      ↔ T ≤ c * h ^ (-5:ℝ) * l ^ (-2:ℝ) := by
  have := row_iff (5 / 2) 1 (1 / 2) hh hl hT hc (by norm_num)
  rwa [show -((5 / 2 : ℝ) / (1 / 2)) = -5 by norm_num, show -((1:ℝ) / (1 / 2)) = -2 by norm_num] at this

/-- (iii-a) 則の誤差、運びの合成の分：`h³ ℒ √T ≤ √c ⇔ T ≤ c h^{−6}/ℒ²`。 -/
theorem row_iiia {h l T c : ℝ} (hh : 0 < h) (hl : 0 < l) (hT : 0 ≤ T) (hc : 0 ≤ c) :
    h ^ (3:ℝ) * l ^ (1:ℝ) * T ^ (1 / 2 : ℝ) ≤ c ^ (1 / 2 : ℝ)
      ↔ T ≤ c * h ^ (-6:ℝ) * l ^ (-2:ℝ) := by
  have := row_iff 3 1 (1 / 2) hh hl hT hc (by norm_num)
  rwa [show -((3:ℝ) / (1 / 2)) = -6 by norm_num, show -((1:ℝ) / (1 / 2)) = -2 by norm_num] at this

/-- (iii-b) 止まったタイルの則の誤差：`p ≥ 6`・`h ≤ 1`・`ℒ ≥ 1` なら、`T ≤ c h^{−4}/ℒ²` で `h^{p−2}T ≤ c`。 -/
theorem row_iiib {h l T c p : ℝ} (hh : 0 < h) (hh1 : h ≤ 1) (hl : 1 ≤ l) (hc : 0 ≤ c) (hp : 6 ≤ p)
    (hT : T ≤ c * h ^ (-4:ℝ) * l ^ (-2:ℝ)) : h ^ (p - 2) * T ≤ c := by
  have a : h ^ (p - 2) * h ^ (-4:ℝ) ≤ 1 := by
    rw [← rpow_add hh]; exact rpow_le_one hh.le hh1 (by linarith)
  have b : l ^ (-2:ℝ) ≤ 1 := rpow_le_one_of_one_le_of_nonpos hl (by norm_num)
  have l0 : 0 ≤ l ^ (-2:ℝ) := rpow_nonneg (by linarith) _
  calc h ^ (p - 2) * T ≤ h ^ (p - 2) * (c * h ^ (-4:ℝ) * l ^ (-2:ℝ)) := by gcongr
    _ = c * (h ^ (p - 2) * h ^ (-4:ℝ)) * l ^ (-2:ℝ) := by ring
    _ ≤ c * 1 * 1 := by gcongr
    _ = c := by ring

/-- `L_*` の替わりの行。間隔のずれ `h⁶ℒ²(1+√T)` の 2 乗は、`T ≤ c h^{−4}/ℒ²` で `2(h⁴ℒ² + c)` 倍の `h⁸ℒ²` 以下。
だから `h⁴ℒ²` と `c` が小さければ `Ĥ ~ h⁸ℒ²` の内。 -/
theorem row_Lstar {h l T c : ℝ} (hh : 0 < h) (hl : 0 < l) (hT : 0 ≤ T)
    (hc : T ≤ c / (h ^ 4 * l ^ 2)) :
    (h ^ 6 * l ^ 2 * (1 + √T)) ^ 2 ≤ 2 * (h ^ 4 * l ^ 2 + c) * (h ^ 8 * l ^ 2) := by
  have s := Real.sq_sqrt hT
  have y : (1 + √T) ^ 2 ≤ 2 * (1 + T) := by nlinarith [sq_nonneg (1 - √T)]
  have t : T * (h ^ 4 * l ^ 2) ≤ c := (le_div_iff₀ (by positivity)).mp hc
  calc (h ^ 6 * l ^ 2 * (1 + √T)) ^ 2 = h ^ 12 * l ^ 4 * (1 + √T) ^ 2 := by ring
    _ ≤ h ^ 12 * l ^ 4 * (2 * (1 + T)) := by gcongr
    _ = 2 * (h ^ 4 * l ^ 2 + T * (h ^ 4 * l ^ 2)) * (h ^ 8 * l ^ 2) := by ring
    _ ≤ _ := by gcongr

/-- `T ≤ c h^{−4}/ℒ²`（`h ≤ 1`）は、(ii)・(iii-a) の範囲の内：一番狭い行は `L_*` の行。 -/
theorem narrowest {h l T c : ℝ} (hh : 0 < h) (hh1 : h ≤ 1) (hl : 0 < l) (hc : 0 ≤ c)
    (hT : T ≤ c * h ^ (-4:ℝ) * l ^ (-2:ℝ)) :
    T ≤ c * h ^ (-5:ℝ) * l ^ (-2:ℝ) ∧ T ≤ c * h ^ (-6:ℝ) * l ^ (-2:ℝ) := by
  have m : ∀ x : ℝ, x ≤ -4 → h ^ (-4:ℝ) ≤ h ^ x := fun x hx =>
    rpow_le_rpow_of_exponent_ge hh hh1 hx
  constructor
  · exact hT.trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (m (-5) (by norm_num)) hc) (rpow_nonneg hl.le _))
  · exact hT.trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (m (-6) (by norm_num)) hc) (rpow_nonneg hl.le _))

/-- 187 の行：`‖G‖² ≤ K h⁹`（1 歩）→ 和 `h⁷`（(E2) なしの 3.5 次）。 -/
theorem row_G {h τ c1 c2 T K : ℝ} (hh : 0 < h) (hc : 0 < c1) (lo : c1 * h ^ 2 ≤ τ)
    (hi : τ ≤ c2 * h ^ 2) (hK : 0 ≤ K) (N : ℕ) (hN : N * τ ≤ T) (s : ℕ → ℝ)
    (hs : ∀ n < N, s n ≤ K * h ^ (9:ℝ)) :
    ∑ n ∈ range N, s n ≤ K * max (c1 ^ (-1:ℝ)) (c2 ^ (-1:ℝ)) * T * h ^ (7:ℝ) := by
  have := sum_power 0 9 hh hc lo hi hK N hN s (fun n hn => by simpa using hs n hn)
  norm_num at this ⊢; exact this

/-- 187 の行：射影が捨てる勾配の分 `K τ⁴`（1 歩）→ 和 `h⁶`（`ΣD_num`）。 -/
theorem row_Dnum {h τ c1 c2 T K : ℝ} (hh : 0 < h) (hc : 0 < c1) (lo : c1 * h ^ 2 ≤ τ)
    (hi : τ ≤ c2 * h ^ 2) (hK : 0 ≤ K) (N : ℕ) (hN : N * τ ≤ T) (s : ℕ → ℝ)
    (hs : ∀ n < N, s n ≤ K * τ ^ (4:ℝ)) :
    ∑ n ∈ range N, s n ≤ K * max (c1 ^ (3:ℝ)) (c2 ^ (3:ℝ)) * T * h ^ (6:ℝ) := by
  have := sum_power 4 0 hh hc lo hi hK N hN s (fun n hn => by simpa using hs n hn)
  norm_num at this ⊢; exact this

/-- 仮定は空でない：`h = τ = c₁ = c₂ = K = 1`・`N = T = 1`。 -/
theorem nonvacuous : (0:ℝ) < 1 ∧ (1:ℝ) * 1 ^ 2 ≤ 1 ∧ ((1:ℕ):ℝ) * 1 ≤ 1 ∧
    ∀ n < 1, (fun _ : ℕ => (1:ℝ)) n ≤ 1 * (1:ℝ) ^ (4:ℝ) * 1 ^ (0:ℝ) := by
  refine ⟨one_pos, by norm_num, by norm_num, fun n _ => by simp⟩

end CrestFormal.L2.Powers

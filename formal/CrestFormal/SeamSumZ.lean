import CrestFormal.SeamSum

/-! 研究 #1297（#1249 の側：**結びの外れ z が 0 でない時**の、継ぎ目の足しの和とエネルギーの上界への推論の鎖）。
甲（#985、`z = 0`）は `SeamSum.lean`。

**Lean が確かめるのは、歩ごとの不等式を足す所だけ**。紙（`design/checks/1249_kotae.md`）との対応：

| 紙の文 | ここ |
| --- | --- |
| (a) `\|s(y) − s(ȳ)\| ≤ C·Z(Y + Z)`（半ノルムの三角不等式だけ） | `semi_sq`・`sdiff` |
| (c) `Σθ³ ≤ C[κ_τ²M̂D̂ + κ_τ³S₁³]`（`M̂ = M₊ + S₁`、`D̂ = D_段 + κ_τS₁²`） | `cube_Z` |
| (b) と (ii′)、①の時・①′の時 | `seamZ_raw`・**`seamZ_one`**・**`seamZ_two`** |
| (ii′) を (B) に入れた 1 本 | **`energyZ_one`**・**`energyZ_two`** |
| (C′) `(H_k + γδ̄)^{1/2} ≤ e^{S_a/2}[(H_0 + γδ̄ + Σp_n)^{1/2} + CS₁]`（y で割らない） | `sqrt_shift`・`sqrt_gronwall`・`CPrime`・**`energyZ_C`** |
| `S_a` の上界（紙の 131 行） | `SaZ_le` |

`S₁ = 0` を入れると `M̂ = M₊`・`D̂ = D_段`・`κ_τ³S₁³ = 0`・`S₁X = 0` で、`seamZ_one`・`seamZ_two` の右辺は
甲の (ii)（`SeamSum.seamA_sum`）の形に戻る（定数だけが違う）。

**限り**：`SeamSum.lean` の限りと同じ。1 歩の上界（紙の段 3。`SeamZ.row`、`ȳ_{n+1}` に当てた形）、(z1) の点の和、逆不等式、補間、
S₁ の有界（`StageZ.Zm_sum`・`SeamZ.Z_sum`）は引数。`ΣZ² ≤ S₁²`・`ΣZ³ ≤ S₁³`・`max Z ≤ S₁` は導く。
①′ は、計算された `y_m` の比を計って置く形だけ（元の筋から出す側は、紙で【筋】なので入れない）。
歩ごとの場は 1 つの線形空間 `V` の中に在ると見る。実装（CREST）が仮定を満たすとは言わない。
格子に依らない無条件の上界ではない。定数の値は無い。**紙の字に無い置き**：`h ≤ 1`（`Base.h_le`）。 -/

namespace CrestFormal.SeamSumZ

open Finset Real
open CrestFormal.SeamSum

noncomputable section

/-! ## 1. 走り・仮定 -/

/-- 外れつきの走りの数列。場は `y = ȳ + z`（`ȳ` は結びを満たす場、`z` は外れ）。 -/
structure ZRun (V : Type*) [AddCommGroup V] [Module ℝ V] extends Run where
  /-- `sup|ȳ_m|` -/
  sb : ℕ → ℝ
  /-- `‖ȳ_m‖` -/
  Yb : ℕ → ℝ
  /-- `‖ȳ_m‖_1` -/
  Y1b : ℕ → ℝ
  /-- `Z_m = ‖z_m‖_*`（段の場の外れ） -/
  Zm : ℕ → ℝ
  /-- `Z_n = ‖z_n‖_*`（歩の端の場の外れ） -/
  Z : ℕ → ℝ
  /-- `‖ȳ_n‖` -/
  Ye : ℕ → ℝ
  /-- `‖ȳ_n‖_1` -/
  Y1e : ℕ → ℝ
  /-- `(2E⁺)^{1/2}`（作り直した点の上の半ノルム） -/
  Np : ℕ → Seminorm ℝ V
  /-- `(2E⁻)^{1/2}`（運んだ点の上の半ノルム） -/
  Nm : ℕ → Seminorm ℝ V
  /-- `ȳ_n` -/
  yb : ℕ → V
  /-- `z_n` -/
  z : ℕ → V

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- `½N(y)²`。 -/
def qf (p : Seminorm ℝ V) (y : V) : ℝ := 1 / 2 * p y ^ 2

/-- 段 4 の 1 歩の行（外れつき）。 -/
structure StageZ (c : Consts) (Cz S1 : ℝ) (W : ZRun V) : Prop where
  θ_le : ∀ n < W.N, W.θ n ≤ W.τ / W.h * W.sm n
  /-- `sup|y_m| ≤ sup|ȳ_m| + Ch⁻¹Z_m`（(z1)） -/
  sm_le : ∀ n < W.N, W.sm n ≤ W.sb n + Cz * W.h⁻¹ * W.Zm n
  sb0 : ∀ n < W.N, 0 ≤ W.sb n
  /-- `ȳ_m` の sup の上界と L⁶ の補間を 1 つにした形 -/
  sup3 : ∀ n < W.N, W.sb n ^ 3 ≤ c.C4 * W.h⁻¹ * W.Yb n * W.Y1b n ^ 2
  Yb_le : ∀ n < W.N, W.Yb n ≤ c.M + Cz * W.Zm n
  Y1b0 : ∀ n < W.N, 0 ≤ W.Y1b n
  Y1b_le : ∀ n < W.N, W.Y1b n ≤ W.Y1m n + Cz * W.h⁻¹ * W.Zm n
  diss : ∑ n ∈ range W.N, W.τ * W.Y1m n ^ 2 ≤ c.Ds
  Zm0 : ∀ n < W.N, 0 ≤ W.Zm n
  /-- **S₁ の有界**（段の側） -/
  Zm_sum : ∑ n ∈ range W.N, W.Zm n ≤ S1

/-- 継ぎ目の 1 歩の行（外れつき）。`row` は**紙の段 3**（`ȳ_{n+1}` に当てた形。Lean の外）。 -/
structure SeamZ (c : Consts) (Cz S1 : ℝ) (W : ZRun V) : Prop where
  Ep_eq : ∀ n ≤ W.N, W.Ep n = qf (W.Np n) (W.yb n + W.z n)
  Em_eq : ∀ n ≤ W.N, W.Em n = qf (W.Nm n) (W.yb n + W.z n)
  Np_z : ∀ n < W.N, W.Np (n + 1) (W.z (n + 1)) ≤ Cz * W.Z (n + 1)
  Nm_z : ∀ n < W.N, W.Nm (n + 1) (W.z (n + 1)) ≤ Cz * W.Z (n + 1)
  Np_b : ∀ n < W.N, W.Np (n + 1) (W.yb (n + 1)) ≤ Cz * W.Ye (n + 1)
  Nm_b : ∀ n < W.N, W.Nm (n + 1) (W.yb (n + 1)) ≤ Cz * W.Ye (n + 1)
  Ye0 : ∀ n < W.N, 0 ≤ W.Ye (n + 1)
  Yb_le : ∀ n < W.N, W.Ye (n + 1) ≤ W.Y (n + 1) + Cz * W.Z (n + 1)
  Y1b_le : ∀ n < W.N, W.Y1e (n + 1) ≤ W.Y1 (n + 1) + Cz * W.h⁻¹ * W.Z (n + 1)
  Z0 : ∀ n < W.N, 0 ≤ W.Z (n + 1)
  /-- **S₁ の有界**（歩の端の側） -/
  Z_sum : ∑ n ∈ range W.N, W.Z (n + 1) ≤ S1
  row : ∀ n < W.N,
    |qf (W.Np (n + 1)) (W.yb (n + 1)) - qf (W.Nm (n + 1)) (W.yb (n + 1))|
      ≤ c.C3 * (W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.g n) * W.Ye (n + 1) ^ 2
        + c.C3 * W.vt n * W.Ye (n + 1) * W.Y1e (n + 1)

/-! ## 2. (a)：半ノルムの三角不等式だけ -/

theorem sq_abs_le {a b c : ℝ} (a0 : 0 ≤ a) (b0 : 0 ≤ b) (c0 : 0 ≤ c) (h1 : a ≤ b + c)
    (h2 : b ≤ a + c) : |a ^ 2 - b ^ 2| ≤ c * (2 * b + c) := by
  refine _root_.abs_le.mpr ⟨?_, ?_⟩
  · rcases le_total a b with h | h
    · have p := pow_le_pow_left₀ b0 h2 2
      have q := mul_le_mul_of_nonneg_left h c0
      have e : (a + c) ^ 2 = a ^ 2 + 2 * (c * a) + c ^ 2 := by ring
      have e2 : c * (2 * b + c) = 2 * (c * b) + c ^ 2 := by ring
      rw [e] at p
      rw [e2]
      linarith
    · have p := pow_le_pow_left₀ b0 h 2
      have q := mul_nonneg c0 (add_nonneg (mul_nonneg (by norm_num : (0:ℝ) ≤ 2) b0) c0)
      linarith
  · have p := pow_le_pow_left₀ a0 h1 2
    have e : (b + c) ^ 2 = b ^ 2 + c * (2 * b + c) := by ring
    rw [e] at p
    linarith

theorem semi_back (p : Seminorm ℝ V) (y z : V) : p y ≤ p (y + z) + p z := by
  have t := map_add_le_add p (y + z) (-z)
  rwa [add_neg_cancel_right, map_neg_eq_map] at t

/-- `|N(ȳ + z)² − N(ȳ)²| ≤ N(z)(2N(ȳ) + N(z))`。 -/
theorem semi_sq (p : Seminorm ℝ V) (y z : V) :
    |p (y + z) ^ 2 - p y ^ 2| ≤ p z * (2 * p y + p z) :=
  sq_abs_le (apply_nonneg p _) (apply_nonneg p _) (apply_nonneg p _) (map_add_le_add p y z)
    (semi_back p y z)

theorem semi_bnd {p : Seminorm ℝ V} {yb z : V} {C Z Y Yb : ℝ} (hC : 0 ≤ C) (hZ : 0 ≤ Z)
    (hz : p z ≤ C * Z) (hb : p yb ≤ C * Yb) (hY : Yb ≤ Y + C * Z) :
    p z * (2 * p yb + p z) ≤ C * Z * (2 * (C * (Y + C * Z)) + C * Z) := by
  have a := mul_le_mul_of_nonneg_left hY hC
  have n1 := apply_nonneg p yb
  have n2 := apply_nonneg p z
  exact mul_le_mul hz (by linarith) (by linarith) (mul_nonneg hC hZ)

/-- (a) の定数。 -/
def Ca (C : ℝ) : ℝ := C ^ 2 * (2 * C + 2)

theorem Ca_nonneg {C : ℝ} (hC : 0 ≤ C) : 0 ≤ Ca C := by
  unfold Ca
  positivity

/-- **(a)** `s(y) = ½N⁺(y)² − ½N⁻(y)²`、`y = ȳ + z` なら `|s(y) − s(ȳ)| ≤ C′·Z(Y + Z)`。 -/
theorem sdiff {Np Nm : Seminorm ℝ V} {yb z : V} {C Z Y Yb : ℝ} (hC : 0 ≤ C) (hZ : 0 ≤ Z)
    (hY0 : 0 ≤ Y) (hpz : Np z ≤ C * Z) (hmz : Nm z ≤ C * Z) (hpb : Np yb ≤ C * Yb)
    (hmb : Nm yb ≤ C * Yb) (hY : Yb ≤ Y + C * Z) :
    |(qf Np (yb + z) - qf Nm (yb + z)) - (qf Np yb - qf Nm yb)| ≤ Ca C * (Z * (Y + Z)) := by
  obtain ⟨l1, u1⟩ := _root_.abs_le.mp (semi_sq Np yb z)
  obtain ⟨l2, u2⟩ := _root_.abs_le.mp (semi_sq Nm yb z)
  have b1 := semi_bnd hC hZ hpz hpb hY
  have b2 := semi_bnd hC hZ hmz hmb hY
  have d : 0 ≤ 2 * C ^ 3 * (Z * Y) + C ^ 2 * Z ^ 2 := by positivity
  have e : Ca C * (Z * (Y + Z)) = C * Z * (2 * (C * (Y + C * Z)) + C * Z)
      + (2 * C ^ 3 * (Z * Y) + C ^ 2 * Z ^ 2) := by
    unfold Ca
    ring
  rw [e]
  unfold qf
  generalize C * Z * (2 * (C * (Y + C * Z)) + C * Z) = X at b1 b2 ⊢
  generalize 2 * C ^ 3 * (Z * Y) + C ^ 2 * Z ^ 2 = D at d ⊢
  exact _root_.abs_le.mpr ⟨by linarith, by linarith⟩

/-! ## 3. (c)：段 4、外れつき -/

/-- `0 ≤ Z_n`・`ΣZ_n ≤ S` から `Z_n ≤ S`・`ΣZ² ≤ S²`・`ΣZ³ ≤ S³`（置かずに導く）。 -/
theorem Z_pow {Z : ℕ → ℝ} {S : ℝ} (N : ℕ) (h0 : ∀ n < N, 0 ≤ Z n)
    (hS : ∑ n ∈ range N, Z n ≤ S) :
    0 ≤ S ∧ (∀ n < N, Z n ≤ S) ∧ ∑ n ∈ range N, Z n ^ 2 ≤ S ^ 2
      ∧ ∑ n ∈ range N, Z n ^ 3 ≤ S ^ 3 := by
  have p0 : ∀ n ∈ range N, 0 ≤ Z n := fun n hn => h0 n (mem_range.mp hn)
  have S0 : 0 ≤ S := (sum_nonneg p0).trans hS
  have mx : ∀ n < N, Z n ≤ S := fun n hn =>
    (single_le_sum (f := Z) p0 (mem_range.mpr hn)).trans hS
  refine ⟨S0, mx, ?_, ?_⟩
  · calc ∑ n ∈ range N, Z n ^ 2 ≤ ∑ n ∈ range N, S * Z n := sum_le_sum fun n hn => by
          rw [pow_two]
          exact mul_le_mul_of_nonneg_right (mx n (mem_range.mp hn)) (p0 n hn)
      _ = S * ∑ n ∈ range N, Z n := by rw [mul_sum]
      _ ≤ S * S := mul_le_mul_of_nonneg_left hS S0
      _ = S ^ 2 := by ring
  · calc ∑ n ∈ range N, Z n ^ 3 ≤ ∑ n ∈ range N, S ^ 2 * Z n := sum_le_sum fun n hn => by
          have q := pow_le_pow_left₀ (p0 n hn) (mx n (mem_range.mp hn)) 2
          calc Z n ^ 3 = Z n ^ 2 * Z n := by ring
            _ ≤ S ^ 2 * Z n := mul_le_mul_of_nonneg_right q (p0 n hn)
      _ = S ^ 2 * ∑ n ∈ range N, Z n := by rw [mul_sum]
      _ ≤ S ^ 2 * S := mul_le_mul_of_nonneg_left hS (sq_nonneg S)
      _ = S ^ 3 := by ring

theorem cube_add {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : (a + b) ^ 3 ≤ 4 * (a ^ 3 + b ^ 3) := by
  have t := mul_nonneg (add_nonneg ha hb) (sq_nonneg (a - b))
  have e : 4 * (a ^ 3 + b ^ 3) = (a + b) ^ 3 + 3 * ((a + b) * (a - b) ^ 2) := by ring
  rw [e]
  linarith

theorem sq_two (b w : ℝ) : (b + w) ^ 2 ≤ 2 * b ^ 2 + 2 * w ^ 2 := by
  have t := sq_nonneg (b - w)
  have e : 2 * b ^ 2 + 2 * w ^ 2 = (b + w) ^ 2 + (b - w) ^ 2 := by ring
  rw [e]
  linarith

theorem tau_inv {h κ τ : ℝ} (hh : 0 < h) (hτ : τ = κ * h ^ 2) : τ / h * h⁻¹ = κ := by
  rw [tau_h hh hτ, mul_assoc, mul_inv_cancel₀ hh.ne', mul_one]

theorem tau_inv2 {h κ τ : ℝ} (hh : 0 < h) (hτ : τ = κ * h ^ 2) : τ * h⁻¹ ^ 2 = κ := by
  calc τ * h⁻¹ ^ 2 = κ * (h * h⁻¹) ^ 2 := by rw [hτ]; ring
    _ = κ := by rw [mul_inv_cancel₀ hh.ne', one_pow, mul_one]

theorem lin2 (N : ℕ) (x y : ℕ → ℝ) (a b : ℝ) :
    ∑ n ∈ range N, (a * x n + b * y n)
      = a * ∑ n ∈ range N, x n + b * ∑ n ∈ range N, y n := by
  rw [sum_add_distrib, ← mul_sum, ← mul_sum]

theorem lin5 (N : ℕ) (x1 x2 x3 x4 x5 : ℕ → ℝ) (a1 a2 a3 a4 a5 : ℝ) :
    ∑ n ∈ range N, (a1 * x1 n + a2 * x2 n + a3 * x3 n + a4 * x4 n + a5 * x5 n)
      = a1 * ∑ n ∈ range N, x1 n + a2 * ∑ n ∈ range N, x2 n + a3 * ∑ n ∈ range N, x3 n
        + a4 * ∑ n ∈ range N, x4 n + a5 * ∑ n ∈ range N, x5 n := by
  rw [sum_add_distrib, sum_add_distrib, sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum,
    ← mul_sum, ← mul_sum, ← mul_sum]

/-- 1 歩：`‖ȳ_m‖_1` の散逸の重みつきの 2 乗。 -/
theorem diss_step {τ hi κ Cz a b z : ℝ} (τ0 : 0 ≤ τ) (e : τ * hi ^ 2 = κ) (a0 : 0 ≤ a)
    (ha : a ≤ b + Cz * hi * z) : τ * a ^ 2 ≤ 2 * (τ * b ^ 2) + 2 * Cz ^ 2 * κ * z ^ 2 := by
  have p := (pow_le_pow_left₀ a0 ha 2).trans (sq_two b (Cz * hi * z))
  calc τ * a ^ 2 ≤ τ * (2 * b ^ 2 + 2 * (Cz * hi * z) ^ 2) := mul_le_mul_of_nonneg_left p τ0
    _ = 2 * (τ * b ^ 2) + 2 * Cz ^ 2 * (τ * hi ^ 2) * z ^ 2 := by ring
    _ = 2 * (τ * b ^ 2) + 2 * Cz ^ 2 * κ * z ^ 2 := by rw [e]

/-- 1 歩：`θ ≤ θ̄ + Cκ_τZ_m`、`θ³ ≤ 4θ̄³ + 4C³κ_τ³Z_m³`。 -/
theorem theta_split {r κ hi θ sm sb Cz z : ℝ} (r0 : 0 ≤ r) (κ0 : 0 ≤ κ) (e : r * hi = κ)
    (θ0 : 0 ≤ θ) (sb0 : 0 ≤ sb) (Cz0 : 0 ≤ Cz) (z0 : 0 ≤ z) (h1 : θ ≤ r * sm)
    (h2 : sm ≤ sb + Cz * hi * z) : θ ^ 3 ≤ 4 * (r * sb) ^ 3 + 4 * (κ ^ 3 * Cz ^ 3) * z ^ 3 := by
  have a : θ ≤ r * sb + κ * Cz * z := by
    calc θ ≤ r * sm := h1
      _ ≤ r * (sb + Cz * hi * z) := mul_le_mul_of_nonneg_left h2 r0
      _ = r * sb + r * hi * Cz * z := by ring
      _ = r * sb + κ * Cz * z := by rw [e]
  calc θ ^ 3 ≤ (r * sb + κ * Cz * z) ^ 3 := pow_le_pow_left₀ θ0 a 3
    _ ≤ 4 * ((r * sb) ^ 3 + (κ * Cz * z) ^ 3) :=
        cube_add (mul_nonneg r0 sb0) (mul_nonneg (mul_nonneg κ0 Cz0) z0)
    _ = 4 * (r * sb) ^ 3 + 4 * (κ ^ 3 * Cz ^ 3) * z ^ 3 := by ring

/-- `M̂ = M₊ + S₁`。 -/
def Mh (c : Consts) (S1 : ℝ) : ℝ := c.M + S1

/-- `D̂ = D_段 + κ_τS₁²`。 -/
def Dh (c : Consts) (S1 : ℝ) : ℝ := c.Ds + c.κ * S1 ^ 2

/-- `κ_τ²M̂D̂ + κ_τ³S₁³`。 -/
def Kz (c : Consts) (S1 : ℝ) : ℝ := c.κ ^ 2 * (Mh c S1 * Dh c S1) + c.κ ^ 3 * S1 ^ 3

/-- (c) の定数。 -/
def Cc (c : Consts) (Cz : ℝ) : ℝ := 8 * c.C4 * (1 + Cz) * (1 + Cz ^ 2) + 4 * Cz ^ 3

theorem Mz_le {M Cz S1 : ℝ} (hM : 0 ≤ M) (hC : 0 ≤ Cz) (hS : 0 ≤ S1) :
    M + Cz * S1 ≤ (1 + Cz) * (M + S1) := by
  have m := mul_nonneg hC hM
  have e : (1 + Cz) * (M + S1) = M + Cz * S1 + (S1 + Cz * M) := by ring
  rw [e]
  linarith

theorem Bz_le {C4 κ M Ds Cz S1 : ℝ} (h4 : 0 ≤ C4) (hκ : 0 ≤ κ) (hM : 0 ≤ M) (hD : 0 ≤ Ds)
    (hC : 0 ≤ Cz) (hS : 0 ≤ S1) :
    4 * (C4 * κ ^ 2 * (M + Cz * S1) * (2 * Ds + 2 * Cz ^ 2 * κ * S1 ^ 2))
        + 4 * (κ ^ 3 * Cz ^ 3) * S1 ^ 3
      ≤ (8 * C4 * (1 + Cz) * (1 + Cz ^ 2) + 4 * Cz ^ 3)
        * (κ ^ 2 * ((M + S1) * (Ds + κ * S1 ^ 2)) + κ ^ 3 * S1 ^ 3) := by
  have a2 : 2 * Ds + 2 * Cz ^ 2 * κ * S1 ^ 2 ≤ 2 * (1 + Cz ^ 2) * (Ds + κ * S1 ^ 2) := by
    have m : 0 ≤ 2 * (κ * S1 ^ 2) + 2 * (Cz ^ 2 * Ds) := by positivity
    have e : 2 * (1 + Cz ^ 2) * (Ds + κ * S1 ^ 2)
        = 2 * Ds + 2 * Cz ^ 2 * κ * S1 ^ 2 + (2 * (κ * S1 ^ 2) + 2 * (Cz ^ 2 * Ds)) := by ring
    rw [e]
    linarith
  have p := mul_le_mul (Mz_le hM hC hS) a2 (by positivity) (by positivity)
  have p' := mul_le_mul_of_nonneg_left p (by positivity : 0 ≤ 4 * C4 * κ ^ 2)
  have x1 : 0 ≤ 8 * C4 * (1 + Cz) * (1 + Cz ^ 2) * (κ ^ 3 * S1 ^ 3)
      + 4 * Cz ^ 3 * (κ ^ 2 * ((M + S1) * (Ds + κ * S1 ^ 2))) := by positivity
  calc 4 * (C4 * κ ^ 2 * (M + Cz * S1) * (2 * Ds + 2 * Cz ^ 2 * κ * S1 ^ 2))
        + 4 * (κ ^ 3 * Cz ^ 3) * S1 ^ 3
      = 4 * C4 * κ ^ 2 * ((M + Cz * S1) * (2 * Ds + 2 * Cz ^ 2 * κ * S1 ^ 2))
        + 4 * (κ ^ 3 * Cz ^ 3) * S1 ^ 3 := by ring
    _ ≤ 4 * C4 * κ ^ 2 * ((1 + Cz) * (M + S1) * (2 * (1 + Cz ^ 2) * (Ds + κ * S1 ^ 2)))
        + 4 * (κ ^ 3 * Cz ^ 3) * S1 ^ 3 := add_le_add p' le_rfl
    _ ≤ 4 * C4 * κ ^ 2 * ((1 + Cz) * (M + S1) * (2 * (1 + Cz ^ 2) * (Ds + κ * S1 ^ 2)))
        + 4 * (κ ^ 3 * Cz ^ 3) * S1 ^ 3
        + (8 * C4 * (1 + Cz) * (1 + Cz ^ 2) * (κ ^ 3 * S1 ^ 3)
          + 4 * Cz ^ 3 * (κ ^ 2 * ((M + S1) * (Ds + κ * S1 ^ 2)))) := le_add_of_nonneg_right x1
    _ = (8 * C4 * (1 + Cz) * (1 + Cz ^ 2) + 4 * Cz ^ 3)
        * (κ ^ 2 * ((M + S1) * (Ds + κ * S1 ^ 2)) + κ ^ 3 * S1 ^ 3) := by ring

theorem StageZ.Ds0 {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} {W : ZRun V} (B : Base c W.toRun)
    (S : StageZ c Cz S1 W) : 0 ≤ c.Ds :=
  (sum_nonneg fun n _ => mul_nonneg (B.τ0 hc) (sq_nonneg (W.Y1m n))).trans S.diss

/-- `Στ‖ȳ_m‖_1² ≤ 2D_段 + 2C²κ_τS₁²`。 -/
theorem diss_Z {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} {W : ZRun V} (B : Base c W.toRun)
    (S : StageZ c Cz S1 W) :
    ∑ n ∈ range W.N, W.τ * W.Y1b n ^ 2 ≤ 2 * c.Ds + 2 * Cz ^ 2 * c.κ * S1 ^ 2 := by
  obtain ⟨_, _, z2, _⟩ := Z_pow W.N S.Zm0 S.Zm_sum
  have e := tau_inv2 B.h_pos B.τ_eq
  have κ0 := hc.κ.le
  calc ∑ n ∈ range W.N, W.τ * W.Y1b n ^ 2
      ≤ ∑ n ∈ range W.N, (2 * (W.τ * W.Y1m n ^ 2) + 2 * Cz ^ 2 * c.κ * W.Zm n ^ 2) :=
        sum_le_sum fun n hn => by
          have hn' := mem_range.mp hn
          exact diss_step (B.τ0 hc) e (S.Y1b0 n hn') (S.Y1b_le n hn')
    _ = 2 * ∑ n ∈ range W.N, W.τ * W.Y1m n ^ 2
        + 2 * Cz ^ 2 * c.κ * ∑ n ∈ range W.N, W.Zm n ^ 2 :=
        lin2 W.N (fun n => W.τ * W.Y1m n ^ 2) (fun n => W.Zm n ^ 2) 2 (2 * Cz ^ 2 * c.κ)
    _ ≤ 2 * c.Ds + 2 * Cz ^ 2 * c.κ * S1 ^ 2 :=
        add_le_add (mul_le_mul_of_nonneg_left S.diss (by norm_num))
          (mul_le_mul_of_nonneg_left z2 (by positivity))

/-- **(c)** `Σθ_n³ ≤ C[κ_τ²(M₊ + S₁)(D_段 + κ_τS₁²) + κ_τ³S₁³]`。 -/
theorem cube_Z {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (S : StageZ c Cz S1 W) :
    ∑ n ∈ range W.N, W.θ n ^ 3 ≤ Cc c Cz * Kz c S1 := by
  obtain ⟨S0, zmax, _, z3⟩ := Z_pow W.N S.Zm0 S.Zm_sum
  have κ0 := hc.κ.le
  have r0 : 0 ≤ W.τ / W.h := div_nonneg (B.τ0 hc) B.h_pos.le
  have Mz0 : 0 ≤ c.M + Cz * S1 := add_nonneg hc.M (mul_nonneg hCz S0)
  have s4 : ∑ n ∈ range W.N, (W.τ / W.h * W.sb n) ^ 3
      ≤ c.C4 * c.κ ^ 2 * (c.M + Cz * S1) * (2 * c.Ds + 2 * Cz ^ 2 * c.κ * S1 ^ 2) :=
    stage4 (θ := fun n => W.τ / W.h * W.sb n) (S := W.sb) (Y := W.Yb) (Y1 := W.Y1b) W.N B.h_pos hc.κ
      B.τ_eq hc.C4 Mz0 (fun n hn => mul_nonneg r0 (S.sb0 n hn)) (fun n _ => le_rfl) S.sup3
      (fun n hn => (S.Yb_le n hn).trans
        (add_le_add le_rfl (mul_le_mul_of_nonneg_left (zmax n hn) hCz))) (diss_Z hc B S)
  have k0 : 0 ≤ 4 * (c.κ ^ 3 * Cz ^ 3) := by positivity
  calc ∑ n ∈ range W.N, W.θ n ^ 3
      ≤ ∑ n ∈ range W.N, (4 * (W.τ / W.h * W.sb n) ^ 3
          + 4 * (c.κ ^ 3 * Cz ^ 3) * W.Zm n ^ 3) := sum_le_sum fun n hn => by
        have hn' := mem_range.mp hn
        exact theta_split r0 κ0 (tau_inv B.h_pos B.τ_eq) (B.θ0 n hn') (S.sb0 n hn') hCz
          (S.Zm0 n hn') (S.θ_le n hn') (S.sm_le n hn')
    _ = 4 * ∑ n ∈ range W.N, (W.τ / W.h * W.sb n) ^ 3
          + 4 * (c.κ ^ 3 * Cz ^ 3) * ∑ n ∈ range W.N, W.Zm n ^ 3 :=
        lin2 W.N (fun n => (W.τ / W.h * W.sb n) ^ 3) (fun n => W.Zm n ^ 3) 4
          (4 * (c.κ ^ 3 * Cz ^ 3))
    _ ≤ 4 * (c.C4 * c.κ ^ 2 * (c.M + Cz * S1) * (2 * c.Ds + 2 * Cz ^ 2 * c.κ * S1 ^ 2))
          + 4 * (c.κ ^ 3 * Cz ^ 3) * S1 ^ 3 :=
        add_le_add (mul_le_mul_of_nonneg_left s4 (by norm_num)) (mul_le_mul_of_nonneg_left z3 k0)
    _ ≤ Cc c Cz * Kz c S1 := by
        unfold Cc Kz Mh Dh
        exact Bz_le hc.C4 κ0 hc.M (StageZ.Ds0 hc B S) hCz S0

/-! ## 4. (b) と (ii′) -/

/-- 1 歩：(a) と (b) を段 3 の行に足した形。 -/
theorem stepZ {s sbar th vt Y Y1 Ye Y1e Z hi C3 Cz K M S1 : ℝ}
    (s0 : |s - sbar| ≤ K * (Z * (Y + Z)))
    (sb : |sbar| ≤ C3 * th * Ye ^ 2 + C3 * vt * Ye * Y1e) (th0 : 0 ≤ th) (vt0 : 0 ≤ vt)
    (Y0 : 0 ≤ Y) (Y10 : 0 ≤ Y1) (Ye0 : 0 ≤ Ye) (Z0 : 0 ≤ Z) (hi0 : 0 ≤ hi) (C30 : 0 ≤ C3)
    (Cz0 : 0 ≤ Cz) (K0 : 0 ≤ K) (YM : Y ≤ M) (ZS : Z ≤ S1) (h1 : Ye ≤ Y + Cz * Z)
    (h2 : Y1e ≤ Y1 + Cz * hi * Z) :
    |s| ≤ C3 * (M + Cz * S1) ^ 2 * th + C3 * (vt * Y * Y1) + C3 * Cz * (vt * Z * Y1)
      + C3 * Cz * (M + Cz * S1) * (vt * hi * Z) + K * (M + S1) * Z := by
  have q : Y + Cz * Z ≤ M + Cz * S1 := add_le_add YM (mul_le_mul_of_nonneg_left ZS Cz0)
  have p1 : C3 * th * Ye ^ 2 ≤ C3 * (M + Cz * S1) ^ 2 * th := by
    have := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ Ye0 (h1.trans q) 2) (mul_nonneg C30 th0)
    calc C3 * th * Ye ^ 2 ≤ C3 * th * (M + Cz * S1) ^ 2 := this
      _ = C3 * (M + Cz * S1) ^ 2 * th := by ring
  have w0 : 0 ≤ Y1 + Cz * hi * Z := add_nonneg Y10 (mul_nonneg (mul_nonneg Cz0 hi0) Z0)
  have p2 : Ye * Y1e ≤ (Y + Cz * Z) * (Y1 + Cz * hi * Z) :=
    (mul_le_mul_of_nonneg_left h2 Ye0).trans (mul_le_mul_of_nonneg_right h1 w0)
  have p3 := mul_le_mul_of_nonneg_left p2 (mul_nonneg C30 vt0)
  have p4 := mul_le_mul_of_nonneg_left q
    (mul_nonneg (mul_nonneg C30 Cz0) (mul_nonneg (mul_nonneg vt0 hi0) Z0))
  have p5 := mul_le_mul_of_nonneg_left (add_le_add YM ZS) (mul_nonneg K0 Z0)
  have mid : C3 * vt * Ye * Y1e ≤ C3 * (vt * Y * Y1) + C3 * Cz * (vt * Z * Y1)
      + C3 * Cz * (M + Cz * S1) * (vt * hi * Z) := by
    calc C3 * vt * Ye * Y1e = C3 * vt * (Ye * Y1e) := by ring
      _ ≤ C3 * vt * ((Y + Cz * Z) * (Y1 + Cz * hi * Z)) := p3
      _ = C3 * (vt * Y * Y1) + C3 * Cz * (vt * Z * Y1)
          + C3 * Cz * (vt * hi * Z) * (Y + Cz * Z) := by ring
      _ ≤ C3 * (vt * Y * Y1) + C3 * Cz * (vt * Z * Y1)
          + C3 * Cz * (vt * hi * Z) * (M + Cz * S1) := add_le_add le_rfl p4
      _ = C3 * (vt * Y * Y1) + C3 * Cz * (vt * Z * Y1)
          + C3 * Cz * (M + Cz * S1) * (vt * hi * Z) := by ring
  have last : K * (Z * (Y + Z)) ≤ K * (M + S1) * Z := by
    calc K * (Z * (Y + Z)) = K * Z * (Y + Z) := by ring
      _ ≤ K * Z * (M + S1) := p5
      _ = K * (M + S1) * Z := by ring
  have t1 := s0.trans last
  have t2 := sb.trans (add_le_add p1 mid)
  obtain ⟨l1, u1⟩ := _root_.abs_le.mp t1
  obtain ⟨l2, u2⟩ := _root_.abs_le.mp t2
  exact _root_.abs_le.mpr ⟨by linarith, by linarith⟩

/-- 歩の和の、代入の前の形。 -/
theorem seamZ_raw {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (S : SeamZ c Cz S1 W) :
    ∑ n ∈ range W.N, |seam W.Ep W.Em (n + 1)|
      ≤ c.C3 * (c.M + Cz * S1) ^ 2
          * (∑ n ∈ range W.N, W.θ n ^ 3 + Ieta W.θ W.η W.N + ∑ n ∈ range W.N, W.g n)
        + c.C3 * ∑ n ∈ range W.N, W.vt n * W.Y (n + 1) * W.Y1 (n + 1)
        + c.C3 * Cz * ∑ n ∈ range W.N, W.vt n * W.Z (n + 1) * W.Y1 (n + 1)
        + c.C3 * Cz * (c.M + Cz * S1) * ∑ n ∈ range W.N, W.vt n * W.h⁻¹ * W.Z (n + 1)
        + Ca Cz * (c.M + S1) * ∑ n ∈ range W.N, W.Z (n + 1) := by
  obtain ⟨_, zmax, _, _⟩ := Z_pow (Z := fun n => W.Z (n + 1)) W.N S.Z0 S.Z_sum
  have hi : 0 ≤ W.h⁻¹ := (inv_pos.mpr B.h_pos).le
  have st : ∀ n ∈ range W.N, |seam W.Ep W.Em (n + 1)|
      ≤ c.C3 * (c.M + Cz * S1) ^ 2 * (W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.g n)
        + c.C3 * (W.vt n * W.Y (n + 1) * W.Y1 (n + 1))
        + c.C3 * Cz * (W.vt n * W.Z (n + 1) * W.Y1 (n + 1))
        + c.C3 * Cz * (c.M + Cz * S1) * (W.vt n * W.h⁻¹ * W.Z (n + 1))
        + Ca Cz * (c.M + S1) * W.Z (n + 1) := by
    intro n hn
    have hn' := mem_range.mp hn
    have b0 : 0 ≤ W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.g n :=
      add_nonneg (add_nonneg (pow_nonneg (B.θ0 n hn') 3) (pw_nonneg (B.θ0 n hn') (B.η0 n hn')))
        (B.g0 n hn')
    have es : seam W.Ep W.Em (n + 1) = qf (W.Np (n + 1)) (W.yb (n + 1) + W.z (n + 1))
        - qf (W.Nm (n + 1)) (W.yb (n + 1) + W.z (n + 1)) := by
      unfold seam
      rw [S.Ep_eq (n + 1) (by omega), S.Em_eq (n + 1) (by omega)]
    have s0 := sdiff hCz (S.Z0 n hn') (B.Y0 n hn') (S.Np_z n hn') (S.Nm_z n hn') (S.Np_b n hn')
      (S.Nm_b n hn') (S.Yb_le n hn')
    rw [es]
    exact stepZ s0 (S.row n hn') b0 (B.vt0 n hn') (B.Y0 n hn') (B.Y10 n hn') (S.Ye0 n hn')
      (S.Z0 n hn') hi hc.C3 hCz (Ca_nonneg hCz) (B.Y_le n hn') (zmax n hn') (S.Yb_le n hn')
      (S.Y1b_le n hn')
  have sp : ∑ n ∈ range W.N, (W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.g n)
      = ∑ n ∈ range W.N, W.θ n ^ 3 + Ieta W.θ W.η W.N + ∑ n ∈ range W.N, W.g n := by
    unfold Ieta
    rw [sum_add_distrib, sum_add_distrib]
  rw [← sp]
  exact (sum_le_sum st).trans (le_of_eq (lin5 W.N
    (fun n => W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.g n)
    (fun n => W.vt n * W.Y (n + 1) * W.Y1 (n + 1)) (fun n => W.vt n * W.Z (n + 1) * W.Y1 (n + 1))
    (fun n => W.vt n * W.h⁻¹ * W.Z (n + 1)) (fun n => W.Z (n + 1)) _ _ _ _ _))

/-- (b) の 2 つめ、①：`Σϑ_nZ‖y‖_1 ≤ C₁C₂Q·S₁`。 -/
theorem zY1_one {h C1 C2 Q S1 : ℝ} {vt Z Y1 : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (hC1 : 0 ≤ C1)
    (hC2 : 0 ≤ C2) (hQ : 0 ≤ Q) (hv0 : ∀ n < N, 0 ≤ vt n) (hZ0 : ∀ n < N, 0 ≤ Z (n + 1))
    (hY1 : ∀ n < N, Y1 (n + 1) ≤ C2 * h⁻¹ * Q) (hv1 : ∑ n ∈ range N, vt n ≤ C1 * h)
    (hZ : ∑ n ∈ range N, Z (n + 1) ≤ S1) :
    ∑ n ∈ range N, vt n * Z (n + 1) * Y1 (n + 1) ≤ C1 * C2 * Q * S1 := by
  have hi : 0 ≤ h⁻¹ := (inv_pos.mpr hh).le
  have k0 : 0 ≤ C2 * h⁻¹ * Q := mul_nonneg (mul_nonneg hC2 hi) hQ
  have vm : ∀ n < N, vt n ≤ C1 * h := fun n hn =>
    (single_le_sum (f := vt) (fun i hi => hv0 i (mem_range.mp hi)) (mem_range.mpr hn)).trans hv1
  calc ∑ n ∈ range N, vt n * Z (n + 1) * Y1 (n + 1)
      ≤ ∑ n ∈ range N, C1 * C2 * Q * Z (n + 1) := sum_le_sum fun n hn => by
        have hn' := mem_range.mp hn
        calc vt n * Z (n + 1) * Y1 (n + 1) ≤ vt n * Z (n + 1) * (C2 * h⁻¹ * Q) :=
              mul_le_mul_of_nonneg_left (hY1 n hn') (mul_nonneg (hv0 n hn') (hZ0 n hn'))
          _ ≤ C1 * h * Z (n + 1) * (C2 * h⁻¹ * Q) :=
              mul_le_mul_of_nonneg_right
                (mul_le_mul_of_nonneg_right (vm n hn') (hZ0 n hn')) k0
          _ = C1 * C2 * Q * Z (n + 1) * (h * h⁻¹) := by ring
          _ = C1 * C2 * Q * Z (n + 1) := by rw [mul_inv_cancel₀ hh.ne', mul_one]
    _ = C1 * C2 * Q * ∑ n ∈ range N, Z (n + 1) := by rw [mul_sum]
    _ ≤ C1 * C2 * Q * S1 :=
        mul_le_mul_of_nonneg_left hZ (mul_nonneg (mul_nonneg hC1 hC2) hQ)

/-- (b) の 3 つめ、①：`Σϑ_nh⁻¹Z ≤ C₁S₁`。 -/
theorem zh_one {h C1 S1 : ℝ} {vt Z : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (hC1 : 0 ≤ C1)
    (hv0 : ∀ n < N, 0 ≤ vt n) (hZ0 : ∀ n < N, 0 ≤ Z (n + 1))
    (hv1 : ∑ n ∈ range N, vt n ≤ C1 * h) (hZ : ∑ n ∈ range N, Z (n + 1) ≤ S1) :
    ∑ n ∈ range N, vt n * h⁻¹ * Z (n + 1) ≤ C1 * S1 := by
  have hi : 0 ≤ h⁻¹ := (inv_pos.mpr hh).le
  have vm : ∀ n < N, vt n * h⁻¹ ≤ C1 := fun n hn => by
    have v := (single_le_sum (f := vt) (fun i hi => hv0 i (mem_range.mp hi))
      (mem_range.mpr hn)).trans hv1
    calc vt n * h⁻¹ ≤ C1 * h * h⁻¹ := mul_le_mul_of_nonneg_right v hi
      _ = C1 := by rw [mul_assoc, mul_inv_cancel₀ hh.ne', mul_one]
  calc ∑ n ∈ range N, vt n * h⁻¹ * Z (n + 1) ≤ ∑ n ∈ range N, C1 * Z (n + 1) :=
        sum_le_sum fun n hn => by
          have hn' := mem_range.mp hn
          exact mul_le_mul_of_nonneg_right (vm n hn') (hZ0 n hn')
    _ = C1 * ∑ n ∈ range N, Z (n + 1) := by rw [mul_sum]
    _ ≤ C1 * S1 := mul_le_mul_of_nonneg_left hZ hC1

/-- (b) の 2 つめ、①′：`Σϑ_nZ‖y‖_1 ≤ C_ΘS₁(D_段D_端)^{1/2}`。 -/
theorem zY1_two {τ CΘ S1 Ds De : ℝ} {vt Z Y1 Y1m : ℕ → ℝ} (N : ℕ) (hτ : 0 ≤ τ) (hC : 0 ≤ CΘ)
    (hS : 0 ≤ S1) (hv0 : ∀ n < N, 0 ≤ vt n) (hY1 : ∀ n < N, 0 ≤ Y1 (n + 1))
    (hv2 : ∀ n < N, vt n ≤ CΘ * τ * Y1m n) (hZ : ∀ n < N, Z (n + 1) ≤ S1)
    (hDs : ∑ n ∈ range N, τ * Y1m n ^ 2 ≤ Ds)
    (hDe : ∑ n ∈ range N, τ * Y1 (n + 1) ^ 2 ≤ De) :
    ∑ n ∈ range N, vt n * Z (n + 1) * Y1 (n + 1) ≤ CΘ * S1 * √(Ds * De) :=
  mid_two (Y := Z) N hτ hC hS hv0 hZ hY1 hv2 hDs hDe

/-- (b) の 3 つめ、①′：`Σϑ_nh⁻¹Z ≤ C_Θ(κ_τD_段)^{1/2}S₁`。 -/
theorem zh_two {h κ τ CΘ S1 Ds : ℝ} {vt Z Y1m : ℕ → ℝ} (N : ℕ) (hh : 0 < h) (hκ : 0 ≤ κ)
    (hτ0 : 0 ≤ τ) (hτ : τ = κ * h ^ 2) (hC : 0 ≤ CΘ) (hZ0 : ∀ n < N, 0 ≤ Z (n + 1))
    (hv2 : ∀ n < N, vt n ≤ CΘ * τ * Y1m n) (hDs0 : 0 ≤ Ds)
    (hDs : ∑ n ∈ range N, τ * Y1m n ^ 2 ≤ Ds) (hZ : ∑ n ∈ range N, Z (n + 1) ≤ S1) :
    ∑ n ∈ range N, vt n * h⁻¹ * Z (n + 1) ≤ CΘ * (√(κ * Ds) * S1) := by
  obtain ⟨S0, _, z2, _⟩ := Z_pow (Z := fun n => Z (n + 1)) N hZ0 hZ
  have hi : 0 ≤ h⁻¹ := (inv_pos.mpr hh).le
  have hy : ∑ n ∈ range N, τ * (h⁻¹ * Z (n + 1)) ^ 2 ≤ κ * S1 ^ 2 := by
    calc ∑ n ∈ range N, τ * (h⁻¹ * Z (n + 1)) ^ 2 = ∑ n ∈ range N, κ * Z (n + 1) ^ 2 :=
          sum_congr rfl fun n _ => by
            calc τ * (h⁻¹ * Z (n + 1)) ^ 2 = τ * h⁻¹ ^ 2 * Z (n + 1) ^ 2 := by ring
              _ = κ * Z (n + 1) ^ 2 := by rw [tau_inv2 hh hτ]
      _ = κ * ∑ n ∈ range N, Z (n + 1) ^ 2 := by rw [mul_sum]
      _ ≤ κ * S1 ^ 2 := mul_le_mul_of_nonneg_left z2 hκ
  have r : √(Ds * (κ * S1 ^ 2)) = √(κ * Ds) * S1 := by
    have e : Ds * (κ * S1 ^ 2) = κ * Ds * S1 ^ 2 := by ring
    rw [e, Real.sqrt_mul (mul_nonneg hκ hDs0), Real.sqrt_sq S0]
  calc ∑ n ∈ range N, vt n * h⁻¹ * Z (n + 1)
      ≤ ∑ n ∈ range N, CΘ * (τ * Y1m n * (h⁻¹ * Z (n + 1))) := sum_le_sum fun n hn => by
        have hn' := mem_range.mp hn
        calc vt n * h⁻¹ * Z (n + 1) = vt n * (h⁻¹ * Z (n + 1)) := by ring
          _ ≤ CΘ * τ * Y1m n * (h⁻¹ * Z (n + 1)) :=
              mul_le_mul_of_nonneg_right (hv2 n hn') (mul_nonneg hi (hZ0 n hn'))
          _ = CΘ * (τ * Y1m n * (h⁻¹ * Z (n + 1))) := by ring
    _ = CΘ * ∑ n ∈ range N, τ * Y1m n * (h⁻¹ * Z (n + 1)) := by rw [mul_sum]
    _ ≤ CΘ * √(Ds * (κ * S1 ^ 2)) :=
        mul_le_mul_of_nonneg_left (cs hτ0 N Y1m (fun n => h⁻¹ * Z (n + 1)) hDs hy) hC
    _ = CΘ * (√(κ * Ds) * S1) := by rw [r]

/-- (ii′) の 1 つめの定数。 -/
def Ck (c : Consts) (Cz : ℝ) : ℝ := c.C3 * ((1 + Cz) ^ 2 * (1 + Cc c Cz))

/-- (ii′) の外れの項の定数、①。 -/
def Cx1 (c : Consts) (Cz C1 C2 : ℝ) : ℝ := c.C3 * Cz * C1 * (C2 + (1 + Cz)) + Ca Cz

/-- (ii′) の外れの項の定数、①′。 -/
def Cx2 (c : Consts) (Cz CΘ : ℝ) : ℝ := c.C3 * Cz * CΘ * (1 + Cz) + Ca Cz

/-- ①′ の X：`M̂(1 + (κ_τD_段)^{1/2} + (κ_τD_端)^{1/2}) + (D_段D_端)^{1/2}`（①の X は `M̂`）。 -/
def Xb (c : Consts) (S1 De : ℝ) : ℝ :=
  Mh c S1 * (1 + √(c.κ * c.Ds) + √(c.κ * De)) + √(c.Ds * De)

theorem Cc_nonneg {c : Consts} (hc : c.Valid) {Cz : ℝ} (hCz : 0 ≤ Cz) : 0 ≤ Cc c Cz := by
  have := hc.C4
  unfold Cc
  positivity

theorem Ck_nonneg {c : Consts} (hc : c.Valid) {Cz : ℝ} (hCz : 0 ≤ Cz) : 0 ≤ Ck c Cz := by
  have := hc.C3
  have := Cc_nonneg hc hCz
  unfold Ck
  positivity

/-- 1 つめの組を `M̂`・`D̂` の形にまとめる代数。 -/
theorem first_group {C3 Cz k M S1 K X I G Mid : ℝ} (h3 : 0 ≤ C3) (hC : 0 ≤ Cz) (hk : 0 ≤ k)
    (hM : 0 ≤ M) (hS : 0 ≤ S1) (hK : 0 ≤ K) (hX0 : 0 ≤ X) (hI : 0 ≤ I) (hG : 0 ≤ G)
    (hm : 0 ≤ Mid) (hX : X ≤ k * K) :
    C3 * (M + Cz * S1) ^ 2 * (X + I + G) + C3 * Mid
      ≤ C3 * ((1 + Cz) ^ 2 * (1 + k)) * ((M + S1) ^ 2 * (K + I + G) + Mid) := by
  have p1 := pow_le_pow_left₀ (add_nonneg hM (mul_nonneg hC hS)) (Mz_le hM hC hS) 2
  have p2 : X + I + G ≤ (1 + k) * (K + I + G) := by
    have m : 0 ≤ K + k * I + k * G := by positivity
    have e : (1 + k) * (K + I + G) = k * K + I + G + (K + k * I + k * G) := by ring
    rw [e]
    linarith
  have p3 := mul_le_mul_of_nonneg_left
    (mul_le_mul p1 p2 (add_nonneg (add_nonneg hX0 hI) hG) (sq_nonneg _)) h3
  have p4 : 0 ≤ C3 * (2 * Cz + Cz ^ 2 + (1 + Cz) ^ 2 * k) * Mid := by positivity
  calc C3 * (M + Cz * S1) ^ 2 * (X + I + G) + C3 * Mid
      = C3 * ((M + Cz * S1) ^ 2 * (X + I + G)) + C3 * Mid := by ring
    _ ≤ C3 * (((1 + Cz) * (M + S1)) ^ 2 * ((1 + k) * (K + I + G))) + C3 * Mid :=
        add_le_add p3 le_rfl
    _ ≤ C3 * (((1 + Cz) * (M + S1)) ^ 2 * ((1 + k) * (K + I + G))) + C3 * Mid
        + C3 * (2 * Cz + Cz ^ 2 + (1 + Cz) ^ 2 * k) * Mid := le_add_of_nonneg_right p4
    _ = C3 * ((1 + Cz) ^ 2 * (1 + k)) * ((M + S1) ^ 2 * (K + I + G) + Mid) := by ring

theorem tail_one {C3 Cz C1 C2 K P Q S1 : ℝ} (h3 : 0 ≤ C3) (hC : 0 ≤ Cz) (h1 : 0 ≤ C1)
    (hS : 0 ≤ S1) (hP : P ≤ (1 + Cz) * Q) :
    C3 * Cz * (C1 * C2 * Q * S1) + C3 * Cz * P * (C1 * S1) + K * Q * S1
      ≤ (C3 * Cz * C1 * (C2 + (1 + Cz)) + K) * (S1 * Q) := by
  have m := mul_le_mul_of_nonneg_left hP
    (mul_nonneg (mul_nonneg (mul_nonneg h3 hC) h1) hS)
  calc C3 * Cz * (C1 * C2 * Q * S1) + C3 * Cz * P * (C1 * S1) + K * Q * S1
      = C3 * Cz * C1 * S1 * P + (C3 * Cz * (C1 * C2 * Q * S1) + K * Q * S1) := by ring
    _ ≤ C3 * Cz * C1 * S1 * ((1 + Cz) * Q) + (C3 * Cz * (C1 * C2 * Q * S1) + K * Q * S1) :=
        add_le_add m le_rfl
    _ = (C3 * Cz * C1 * (C2 + (1 + Cz)) + K) * (S1 * Q) := by ring

theorem tail_two {C3 Cz CΘ K P Q S1 r1 r2 r3 : ℝ} (h3 : 0 ≤ C3) (hC : 0 ≤ Cz) (hT : 0 ≤ CΘ)
    (hK : 0 ≤ K) (hQ : 0 ≤ Q) (hS : 0 ≤ S1) (q1 : 0 ≤ r1) (q2 : 0 ≤ r2) (q3 : 0 ≤ r3)
    (hP : P ≤ (1 + Cz) * Q) :
    C3 * Cz * (CΘ * S1 * r1) + C3 * Cz * P * (CΘ * (r2 * S1)) + K * Q * S1
      ≤ (C3 * Cz * CΘ * (1 + Cz) + K) * (S1 * (Q * (1 + r2 + r3) + r1)) := by
  have m := mul_le_mul_of_nonneg_left hP
    (mul_nonneg (mul_nonneg (mul_nonneg (mul_nonneg h3 hC) hT) hS) q2)
  have n : 0 ≤ C3 * Cz * CΘ * (1 + Cz) * (S1 * (Q * (1 + r3)))
      + K * (S1 * (Q * (r2 + r3) + r1)) + C3 * Cz * CΘ * Cz * (S1 * r1) := by positivity
  calc C3 * Cz * (CΘ * S1 * r1) + C3 * Cz * P * (CΘ * (r2 * S1)) + K * Q * S1
      = C3 * Cz * CΘ * S1 * r2 * P + (C3 * Cz * (CΘ * S1 * r1) + K * Q * S1) := by ring
    _ ≤ C3 * Cz * CΘ * S1 * r2 * ((1 + Cz) * Q)
        + (C3 * Cz * (CΘ * S1 * r1) + K * Q * S1) := add_le_add m le_rfl
    _ ≤ C3 * Cz * CΘ * S1 * r2 * ((1 + Cz) * Q)
        + (C3 * Cz * (CΘ * S1 * r1) + K * Q * S1)
        + (C3 * Cz * CΘ * (1 + Cz) * (S1 * (Q * (1 + r3)))
          + K * (S1 * (Q * (r2 + r3) + r1)) + C3 * Cz * CΘ * Cz * (S1 * r1)) :=
        le_add_of_nonneg_right n
    _ = (C3 * Cz * CΘ * (1 + Cz) + K) * (S1 * (Q * (1 + r2 + r3) + r1)) := by ring

theorem Kz_nonneg {c : Consts} (hc : c.Valid) {S1 : ℝ} (hS : 0 ≤ S1) (hD : 0 ≤ c.Ds) :
    0 ≤ Kz c S1 := by
  have := hc.κ
  have := hc.M
  unfold Kz Mh Dh
  positivity

/-- `seamZ_raw` の 1 つめの組に (c) を入れた形（①・①′ に共通）。 -/
theorem seamZ_group {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) :
    c.C3 * (c.M + Cz * S1) ^ 2
          * (∑ n ∈ range W.N, W.θ n ^ 3 + Ieta W.θ W.η W.N + ∑ n ∈ range W.N, W.g n)
        + c.C3 * ∑ n ∈ range W.N, W.vt n * W.Y (n + 1) * W.Y1 (n + 1)
      ≤ Ck c Cz * (Mh c S1 ^ 2 * (Kz c S1 + Ieta W.θ W.η W.N + ∑ n ∈ range W.N, W.g n)
        + ∑ n ∈ range W.N, W.vt n * W.Y (n + 1) * W.Y1 (n + 1)) := by
  obtain ⟨S0, _, _, _⟩ := Z_pow W.N T.Zm0 T.Zm_sum
  have i0 : 0 ≤ Ieta W.θ W.η W.N := by
    unfold Ieta
    exact sum_nonneg fun n hn =>
      pw_nonneg (B.θ0 n (mem_range.mp hn)) (B.η0 n (mem_range.mp hn))
  unfold Ck Mh
  exact first_group hc.C3 hCz (Cc_nonneg hc hCz) hc.M S0 (Kz_nonneg hc S0 (StageZ.Ds0 hc B T))
    (sum_nonneg fun n hn => pow_nonneg (B.θ0 n (mem_range.mp hn)) 3) i0
    (sum_nonneg fun n hn => B.g0 n (mem_range.mp hn))
    (sum_nonneg fun n hn => mul_nonneg
      (mul_nonneg (B.vt0 n (mem_range.mp hn)) (B.Y0 n (mem_range.mp hn)))
      (B.Y10 n (mem_range.mp hn))) (cube_Z hc hCz B T)

/-- 乙の逆不等式から `‖y_{n+1}‖_1 ≤ C₂h⁻¹M̂`。 -/
theorem inv_Mh {c : Consts} {Cz S1 C2 : ℝ} (hC2 : 0 ≤ C2) {W : ZRun V} (B : Base c W.toRun)
    (S : SeamZ c Cz S1 W)
    (hinv : ∀ n < W.N, W.Y1 (n + 1) ≤ C2 * W.h⁻¹ * (W.Y (n + 1) + W.Z (n + 1))) :
    ∀ n < W.N, W.Y1 (n + 1) ≤ C2 * W.h⁻¹ * Mh c S1 := by
  obtain ⟨_, zmax, _, _⟩ := Z_pow (Z := fun n => W.Z (n + 1)) W.N S.Z0 S.Z_sum
  have hi : 0 ≤ W.h⁻¹ := (inv_pos.mpr B.h_pos).le
  intro n hn
  unfold Mh
  exact (hinv n hn).trans (mul_le_mul_of_nonneg_left (add_le_add (B.Y_le n hn) (zmax n hn))
    (mul_nonneg hC2 hi))

/-- **(ii′)、①の時**：
`Σ|s_{n+1}| ≤ C[M̂²(κ_τ²M̂D̂ + κ_τ³S₁³ + I_η + Σg_n) + Σϑ_n‖y_{n+1}‖‖y_{n+1}‖_1] + C′S₁M̂`。 -/
theorem seamZ_one {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) (S : SeamZ c Cz S1 W) {C1 C2 : ℝ} (hC1 : 0 ≤ C1)
    (hC2 : 0 ≤ C2) (hv1 : ∑ n ∈ range W.N, W.vt n ≤ C1 * W.h)
    (hinv : ∀ n < W.N, W.Y1 (n + 1) ≤ C2 * W.h⁻¹ * (W.Y (n + 1) + W.Z (n + 1))) :
    ∑ n ∈ range W.N, |seam W.Ep W.Em (n + 1)|
      ≤ Ck c Cz * (Mh c S1 ^ 2 * (Kz c S1 + Ieta W.θ W.η W.N + ∑ n ∈ range W.N, W.g n)
          + ∑ n ∈ range W.N, W.vt n * W.Y (n + 1) * W.Y1 (n + 1))
        + Cx1 c Cz C1 C2 * (S1 * Mh c S1) := by
  obtain ⟨S0, _, _, _⟩ := Z_pow W.N T.Zm0 T.Zm_sum
  have Q0 : 0 ≤ Mh c S1 := add_nonneg hc.M S0
  have P0 : 0 ≤ c.M + Cz * S1 := add_nonneg hc.M (mul_nonneg hCz S0)
  have k0 : 0 ≤ c.C3 * Cz := mul_nonneg hc.C3 hCz
  have x3 := mul_le_mul_of_nonneg_left
    (zY1_one W.N B.h_pos hC1 hC2 Q0 B.vt0 S.Z0 (inv_Mh hC2 B S hinv) hv1 S.Z_sum) k0
  have x4 := mul_le_mul_of_nonneg_left
    (zh_one W.N B.h_pos hC1 B.vt0 S.Z0 hv1 S.Z_sum) (mul_nonneg k0 P0)
  have x5 := mul_le_mul_of_nonneg_left S.Z_sum (mul_nonneg (Ca_nonneg hCz) Q0)
  have g := seamZ_group hc hCz B T
  have t := tail_one (C2 := C2) (K := Ca Cz) hc.C3 hCz hC1 S0 (Mz_le hc.M hCz S0)
  have raw := seamZ_raw hc hCz B S
  unfold Cx1
  unfold Mh at *
  linarith

/-- **(ii′)、①′の時**：外れの項は `C′S₁X`、`X = M̂(1 + (κ_τD_段)^{1/2} + (κ_τD_端)^{1/2}) + (D_段D_端)^{1/2}`。 -/
theorem seamZ_two {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) (S : SeamZ c Cz S1 W) {CΘ De : ℝ} (hC : 0 ≤ CΘ)
    (hv2 : ∀ n < W.N, W.vt n ≤ CΘ * W.τ * W.Y1m n)
    (hDe : ∑ n ∈ range W.N, W.τ * W.Y1 (n + 1) ^ 2 ≤ De) :
    ∑ n ∈ range W.N, |seam W.Ep W.Em (n + 1)|
      ≤ Ck c Cz * (Mh c S1 ^ 2 * (Kz c S1 + Ieta W.θ W.η W.N + ∑ n ∈ range W.N, W.g n)
          + ∑ n ∈ range W.N, W.vt n * W.Y (n + 1) * W.Y1 (n + 1))
        + Cx2 c Cz CΘ * (S1 * Xb c S1 De) := by
  obtain ⟨S0, zmax, _, _⟩ := Z_pow (Z := fun n => W.Z (n + 1)) W.N S.Z0 S.Z_sum
  have Q0 : 0 ≤ Mh c S1 := add_nonneg hc.M S0
  have P0 : 0 ≤ c.M + Cz * S1 := add_nonneg hc.M (mul_nonneg hCz S0)
  have k0 : 0 ≤ c.C3 * Cz := mul_nonneg hc.C3 hCz
  have x3 := mul_le_mul_of_nonneg_left
    (zY1_two (Z := W.Z) W.N (B.τ0 hc) hC S0 B.vt0 B.Y10 hv2 zmax T.diss hDe) k0
  have x4 := mul_le_mul_of_nonneg_left
    (zh_two W.N B.h_pos hc.κ.le (B.τ0 hc) B.τ_eq hC S.Z0 hv2 (StageZ.Ds0 hc B T) T.diss S.Z_sum)
    (mul_nonneg k0 P0)
  have x5 := mul_le_mul_of_nonneg_left S.Z_sum (mul_nonneg (Ca_nonneg hCz) Q0)
  have g := seamZ_group hc hCz B T
  have t := tail_two (K := Ca Cz) hc.C3 hCz hC (Ca_nonneg hCz) Q0 S0
    (Real.sqrt_nonneg (c.Ds * De)) (Real.sqrt_nonneg (c.κ * c.Ds)) (Real.sqrt_nonneg (c.κ * De))
    (Mz_le hc.M hCz S0)
  have raw := seamZ_raw hc hCz B S
  unfold Cx2 Xb
  unfold Mh at *
  linarith

/-! ## 5. (ii′) を (B) に入れる -/

/-- (ii′) に段 4 の系と計 6 を代入した上界の式。`Mid` ＝真ん中の項、`Tail` ＝外れの項。 -/
def SZ (c : Consts) (Cz S1 Mid Tail : ℝ) : ℝ :=
  Ck c Cz * (Mh c S1 ^ 2 * (Kz c S1 + CI c.Cη (c.T / c.κ) (Cc c Cz * Kz c S1) + c.G) + Mid) + Tail

theorem SZ_le {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) {Mid Tail : ℝ}
    (hm : ∑ n ∈ range W.N, W.vt n * W.Y (n + 1) * W.Y1 (n + 1) ≤ Mid) :
    Ck c Cz * (Mh c S1 ^ 2 * (Kz c S1 + Ieta W.θ W.η W.N + ∑ n ∈ range W.N, W.g n)
        + ∑ n ∈ range W.N, W.vt n * W.Y (n + 1) * W.Y1 (n + 1)) + Tail
      ≤ SZ c Cz S1 Mid Tail := by
  have hI : Ieta W.θ W.η W.N ≤ CI c.Cη (c.T / c.κ) (Cc c Cz * Kz c S1) :=
    Ieta_run hc B (cube_Z hc hCz B T)
  unfold SZ
  exact add_le_add (mul_le_mul_of_nonneg_left (add_le_add (mul_le_mul_of_nonneg_left
    (add_le_add (add_le_add le_rfl hI) B.g_sum) (sq_nonneg _)) hm) (Ck_nonneg hc hCz)) le_rfl

/-- **乙の主な文（①）**：外れが 0 でない時の (ii′) を (B) に入れた 1 本。どの `k ≤ N` でも。 -/
theorem energyZ_one {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) (S : SeamZ c Cz S1 W) {C1 C2 : ℝ} (hC1 : 0 ≤ C1)
    (hC2 : 0 ≤ C2) (hv1 : ∑ n ∈ range W.N, W.vt n ≤ C1 * W.h)
    (hinv : ∀ n < W.N, W.Y1 (n + 1) ≤ C2 * W.h⁻¹ * (W.Y (n + 1) + W.Z (n + 1)))
    (step : ∀ n < W.N, W.Em (n + 1) + c.γ * W.L (n + 1) + W.Φ n
      = W.Ep n + c.γ * W.L n + W.P n + W.d n)
    (hA : ∀ n ≤ W.N, W.A n = W.A 0) (hd : ∀ n < W.N, W.d n ≤ W.K n) :
    ∀ k ≤ W.N, H c.γ W.Ep W.L W.A k + ∑ n ∈ range k, W.Φ n
      ≤ H c.γ W.Ep W.L W.A 0 + ∑ n ∈ range k, (max (W.P n) 0 + W.K n)
        + SZ c Cz S1 (C1 * C2 * (c.M * Mh c S1)) (Cx1 c Cz C1 C2 * (S1 * Mh c S1)) := by
  obtain ⟨S0, _, _, _⟩ := Z_pow W.N T.Zm0 T.Zm_sum
  have Q0 : 0 ≤ Mh c S1 := add_nonneg hc.M S0
  have hm := mid_one W.N B.h_pos hC2 hc.M Q0 B.vt0 B.Y0 B.Y_le (inv_Mh hC2 B S hinv) hv1
  exact B_of_abs step hA hd
    ((seamZ_one hc hCz B T S hC1 hC2 hv1 hinv).trans (SZ_le hc hCz B T hm))

/-- **乙の主な文（①′）**。 -/
theorem energyZ_two {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) (S : SeamZ c Cz S1 W) {CΘ De : ℝ} (hC : 0 ≤ CΘ)
    (hv2 : ∀ n < W.N, W.vt n ≤ CΘ * W.τ * W.Y1m n)
    (hDe : ∑ n ∈ range W.N, W.τ * W.Y1 (n + 1) ^ 2 ≤ De)
    (step : ∀ n < W.N, W.Em (n + 1) + c.γ * W.L (n + 1) + W.Φ n
      = W.Ep n + c.γ * W.L n + W.P n + W.d n)
    (hA : ∀ n ≤ W.N, W.A n = W.A 0) (hd : ∀ n < W.N, W.d n ≤ W.K n) :
    ∀ k ≤ W.N, H c.γ W.Ep W.L W.A k + ∑ n ∈ range k, W.Φ n
      ≤ H c.γ W.Ep W.L W.A 0 + ∑ n ∈ range k, (max (W.P n) 0 + W.K n)
        + SZ c Cz S1 (CΘ * c.M * √(c.Ds * De)) (Cx2 c Cz CΘ * (S1 * Xb c S1 De)) := by
  have hm := mid_two W.N (B.τ0 hc) hC hc.M B.vt0 B.Y_le B.Y10 hv2 T.diss hDe
  exact B_of_abs step hA hd
    ((seamZ_two hc hCz B T S hC hv2 hDe).trans (SZ_le hc hCz B T hm))

/-! ## 6. (C′)：y で割らない形 -/

/-- `√((√A + B)² + p) ≤ √(A + p) + B`。 -/
theorem sqrt_shift {A B p : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B) (hp : 0 ≤ p) :
    √((√A + B) ^ 2 + p) ≤ √(A + p) + B := by
  have a2 := Real.sq_sqrt hA
  have q2 := Real.sq_sqrt (add_nonneg hA hp)
  have m := mul_le_mul_of_nonneg_right
    (Real.sqrt_le_sqrt (by linarith : A ≤ A + p)) hB
  refine Real.sqrt_le_iff.mpr ⟨add_nonneg (Real.sqrt_nonneg _) hB, ?_⟩
  have e1 : (√A + B) ^ 2 + p = √A ^ 2 + 2 * (√A * B) + B ^ 2 + p := by ring
  have e2 : (√(A + p) + B) ^ 2 = √(A + p) ^ 2 + 2 * (√(A + p) * B) + B ^ 2 := by ring
  rw [e1, e2, a2, q2]
  linarith

theorem root_add {g p E X : ℝ} (g0 : 0 ≤ g) (p0 : 0 ≤ p) (E1 : 1 ≤ E) (h : √g ≤ E * X) :
    √(g + p) ≤ E * √(X ^ 2 + p) := by
  have E0 : 0 ≤ E := zero_le_one.trans E1
  have k1 : g ≤ E ^ 2 * X ^ 2 := by
    have t := pow_le_pow_left₀ (Real.sqrt_nonneg g) h 2
    rwa [Real.sq_sqrt g0, mul_pow] at t
  have k2 : p ≤ E ^ 2 * p := le_mul_of_one_le_left p0 (one_le_pow₀ E1)
  calc √(g + p) ≤ √(E ^ 2 * (X ^ 2 + p)) := Real.sqrt_le_sqrt (by
        rw [mul_add]
        exact add_le_add k1 k2)
    _ = E * √(X ^ 2 + p) := by rw [Real.sqrt_mul (sq_nonneg E), Real.sqrt_sq E0]

/-- 歩の帰納（平方根の形の離散 Gronwall）。 -/
theorem sqrt_gronwall (G p a c : ℕ → ℝ) (k : ℕ) (hG0 : 0 ≤ G 0) (hG : ∀ n < k, 0 ≤ G n)
    (hp : ∀ n < k, 0 ≤ p n) (ha : ∀ n < k, 0 ≤ a n) (hc : ∀ n < k, 0 ≤ c n)
    (step : ∀ n < k, √(G (n + 1)) ≤ √(1 + a n) * √(G n + p n) + c n) :
    √(G k) ≤ Real.exp ((∑ n ∈ range k, a n) / 2)
      * (√(G 0 + ∑ n ∈ range k, p n) + ∑ n ∈ range k, c n) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h0 := ih (fun n hn => hG n (by omega)) (fun n hn => hp n (by omega))
      (fun n hn => ha n (by omega)) (fun n hn => hc n (by omega)) (fun n hn => step n (by omega))
    have kk : k < k + 1 := by omega
    have lt' : ∀ n ∈ range k, n < k + 1 := fun n hn => by
      have := mem_range.mp hn
      omega
    have a0 : 0 ≤ ∑ n ∈ range k, a n := sum_nonneg fun n hn => ha n (lt' n hn)
    have P0 : 0 ≤ ∑ n ∈ range k, p n := sum_nonneg fun n hn => hp n (lt' n hn)
    have C0 : 0 ≤ ∑ n ∈ range k, c n := sum_nonneg fun n hn => hc n (lt' n hn)
    have E1 : 1 ≤ Real.exp ((∑ n ∈ range k, a n) / 2) :=
      Real.one_le_exp (div_nonneg a0 (by norm_num))
    have E0 := (Real.exp_pos ((∑ n ∈ range k, a n) / 2)).le
    have F0 := (Real.exp_pos (a k / 2)).le
    have e2 := (root_add (hG k kk) (hp k kk) E1 h0).trans (mul_le_mul_of_nonneg_left
      (sqrt_shift (add_nonneg hG0 P0) C0 (hp k kk)) E0)
    have l : √(1 + a k) ≤ Real.exp (a k / 2) := by
      rw [Real.exp_half]
      exact Real.sqrt_le_sqrt (by
        have := Real.add_one_le_exp (a k)
        linarith)
    have F1 : 1 ≤ Real.exp (a k / 2) := Real.one_le_exp (div_nonneg (ha k kk) (by norm_num))
    have FE : 1 ≤ Real.exp (a k / 2) * Real.exp ((∑ n ∈ range k, a n) / 2) :=
      F1.trans (le_mul_of_one_le_right F0 E1)
    have ex : Real.exp ((∑ n ∈ range k, a n + a k) / 2)
        = Real.exp (a k / 2) * Real.exp ((∑ n ∈ range k, a n) / 2) := by
      rw [← Real.exp_add]
      congr 1
      ring
    have ea : G 0 + (∑ n ∈ range k, p n + p k) = G 0 + ∑ n ∈ range k, p n + p k := by ring
    rw [sum_range_succ, sum_range_succ, sum_range_succ, ex, ea]
    have c1 := step k kk
    have c2 := mul_le_mul l e2 (Real.sqrt_nonneg _) F0
    have c3 := le_mul_of_one_le_left (hc k kk) FE
    calc √(G (k + 1)) ≤ √(1 + a k) * √(G k + p k) + c k := c1
      _ ≤ Real.exp (a k / 2) * (Real.exp ((∑ n ∈ range k, a n) / 2)
            * (√(G 0 + ∑ n ∈ range k, p n + p k) + ∑ n ∈ range k, c n))
          + Real.exp (a k / 2) * Real.exp ((∑ n ∈ range k, a n) / 2) * c k :=
          add_le_add c2 c3
      _ = Real.exp (a k / 2) * Real.exp ((∑ n ∈ range k, a n) / 2)
            * (√(G 0 + ∑ n ∈ range k, p n + p k) + (∑ n ∈ range k, c n + c k)) := by ring

/-- 継ぎ目の 1 歩の代数。`l = √(1 + a)`、`X = √(½v² + R)`。 -/
theorem root_alg {u ub v vb a R c l X : ℝ} (u0 : 0 ≤ u) (ub0 : 0 ≤ ub) (v0 : 0 ≤ v)
    (vb0 : 0 ≤ vb) (c0 : 0 ≤ c) (a0 : 0 ≤ a) (R0 : 0 ≤ R) (a1 : a ≤ 1) (h1 : u ≤ ub + c)
    (h2 : vb ≤ v + c) (h3 : ub ^ 2 ≤ (1 + a) * vb ^ 2) (l0 : 0 ≤ l) (l2 : l ^ 2 = 1 + a)
    (X0 : 0 ≤ X) (X2 : X ^ 2 = 1 / 2 * v ^ 2 + R) :
    1 / 2 * u ^ 2 + R ≤ (l * X + 3 * c) ^ 2 := by
  have two : (2:ℕ) ≠ 0 := by norm_num
  have l1 : l ≤ 2 := by
    refine (pow_le_pow_iff_left₀ l0 (by norm_num) two).mp ?_
    rw [l2]
    linarith
  have ubl : ub ≤ l * vb := by
    refine (pow_le_pow_iff_left₀ ub0 (mul_nonneg l0 vb0) two).mp ?_
    rw [mul_pow, l2]
    exact h3
  have ul : u ≤ l * v + 3 * c := by
    have m1 := mul_le_mul_of_nonneg_left h2 l0
    have m2 := mul_le_mul_of_nonneg_right l1 c0
    rw [mul_add] at m1
    linarith
  have U := pow_le_pow_left₀ u0 ul 2
  have vX : v ≤ 2 * X := by
    refine (pow_le_pow_iff_left₀ v0 (mul_nonneg (by norm_num) X0) two).mp ?_
    rw [mul_pow, X2]
    have := sq_nonneg v
    linarith
  have p := mul_le_mul_of_nonneg_left vX (mul_nonneg (mul_nonneg (by norm_num : (0:ℝ) ≤ 3) l0) c0)
  have e1 : (l * X + 3 * c) ^ 2 = (1 + a) * (1 / 2 * v ^ 2 + R) + 6 * (l * c * X) + 9 * c ^ 2 := by
    rw [← l2, ← X2]
    ring
  have e2 : (l * v + 3 * c) ^ 2 = (1 + a) * v ^ 2 + 6 * (l * c * v) + 9 * c ^ 2 := by
    rw [← l2]
    ring
  have aR := mul_nonneg a0 R0
  have cc := sq_nonneg c
  rw [e2] at U
  rw [e1]
  linarith

/-- 継ぎ目：`√(½u² + R) ≤ √(1 + a)·√(½v² + R) + 3c`。 -/
theorem seam_root {u ub v vb a R c : ℝ} (u0 : 0 ≤ u) (ub0 : 0 ≤ ub) (v0 : 0 ≤ v) (vb0 : 0 ≤ vb)
    (c0 : 0 ≤ c) (a0 : 0 ≤ a) (R0 : 0 ≤ R) (a1 : a ≤ 1) (h1 : u ≤ ub + c) (h2 : vb ≤ v + c)
    (h3 : ub ^ 2 ≤ (1 + a) * vb ^ 2) :
    √(1 / 2 * u ^ 2 + R) ≤ √(1 + a) * √(1 / 2 * v ^ 2 + R) + 3 * c := by
  have l0 := Real.sqrt_nonneg (1 + a)
  have X0 := Real.sqrt_nonneg (1 / 2 * v ^ 2 + R)
  refine Real.sqrt_le_iff.mpr
    ⟨add_nonneg (mul_nonneg l0 X0) (mul_nonneg (by norm_num) c0), ?_⟩
  exact root_alg u0 ub0 v0 vb0 c0 a0 R0 a1 h1 h2 h3 l0 (Real.sq_sqrt (by linarith)) X0
    (Real.sq_sqrt (by positivity))

/-- **(C′)**（`S_a = Σa_n` のままの形）：`N⁺(ȳ)² ≤ (1 + a_n)N⁻(ȳ)²`・`0 ≤ a_n ≤ 1` なら
`(H_k + γδ̄)^{1/2} ≤ e^{S_a/2}[(H_0 + γδ̄ + Σp_n)^{1/2} + 3C_zΣZ_{n+1}]`。**y で割らない。** -/
theorem CPrime {c : Consts} (hc : c.Valid) {Cz S1 δ : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (S : SeamZ c Cz S1 W) (a : ℕ → ℝ) (ha0 : ∀ n < W.N, 0 ≤ a n) (ha1 : ∀ n < W.N, a n ≤ 1)
    (hratio : ∀ n < W.N, W.Np (n + 1) (W.yb (n + 1)) ^ 2
      ≤ (1 + a n) * W.Nm (n + 1) (W.yb (n + 1)) ^ 2)
    (step : ∀ n < W.N, W.Em (n + 1) + c.γ * W.L (n + 1) + W.Φ n
      = W.Ep n + c.γ * W.L n + W.P n + W.d n)
    (hL : ∀ n ≤ W.N, 2 * √(π * W.A n) - δ ≤ W.L n) :
    ∀ k ≤ W.N, √(H c.γ W.Ep W.L W.A k + c.γ * δ)
      ≤ Real.exp ((∑ n ∈ range k, a n) / 2)
        * (√(H c.γ W.Ep W.L W.A 0 + c.γ * δ + ∑ n ∈ range k, pn c.γ W.A W.Φ W.P W.d n)
          + 3 * Cz * ∑ n ∈ range k, W.Z (n + 1)) := by
  have R0 : ∀ n ≤ W.N, 0 ≤ c.γ * (W.L n - 2 * √(π * W.A n) + δ) := fun n hn =>
    mul_nonneg hc.γ (by linarith [hL n hn])
  have eG : ∀ n ≤ W.N, H c.γ W.Ep W.L W.A n + c.γ * δ
      = 1 / 2 * W.Np n (W.yb n + W.z n) ^ 2 + c.γ * (W.L n - 2 * √(π * W.A n) + δ) := by
    intro n hn
    unfold H
    rw [S.Ep_eq n hn]
    unfold qf
    ring
  have G0 : ∀ n ≤ W.N, 0 ≤ H c.γ W.Ep W.L W.A n + c.γ * δ := by
    intro n hn
    rw [eG n hn]
    exact add_nonneg (mul_nonneg (by norm_num) (sq_nonneg _)) (R0 n hn)
  have st : ∀ n < W.N, √(H c.γ W.Ep W.L W.A (n + 1) + c.γ * δ)
      ≤ √(1 + a n) * √(H c.γ W.Ep W.L W.A n + c.γ * δ + pn c.γ W.A W.Φ W.P W.d n)
        + 3 * Cz * W.Z (n + 1) := by
    intro n hn
    have r := seam_root (apply_nonneg (W.Np (n + 1)) (W.yb (n + 1) + W.z (n + 1)))
      (apply_nonneg (W.Np (n + 1)) (W.yb (n + 1)))
      (apply_nonneg (W.Nm (n + 1)) (W.yb (n + 1) + W.z (n + 1)))
      (apply_nonneg (W.Nm (n + 1)) (W.yb (n + 1))) (mul_nonneg hCz (S.Z0 n hn)) (ha0 n hn)
      (R0 (n + 1) (by omega)) (ha1 n hn)
      ((map_add_le_add (W.Np (n + 1)) _ _).trans (add_le_add le_rfl (S.Np_z n hn)))
      ((semi_back (W.Nm (n + 1)) _ (W.z (n + 1))).trans (add_le_add le_rfl (S.Nm_z n hn)))
      (hratio n hn)
    have cr := carry (A := W.A) (δ := δ) (step n hn)
    rw [S.Em_eq (n + 1) (by omega)] at cr
    unfold qf at cr
    rw [eG (n + 1) (by omega)]
    have m := mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt cr) (Real.sqrt_nonneg (1 + a n))
    have e : 3 * Cz * W.Z (n + 1) = 3 * (Cz * W.Z (n + 1)) := by ring
    rw [e]
    exact r.trans (add_le_add m le_rfl)
  intro k hk
  have key := sqrt_gronwall (fun n => H c.γ W.Ep W.L W.A n + c.γ * δ)
    (fun n => pn c.γ W.A W.Φ W.P W.d n) a (fun n => 3 * Cz * W.Z (n + 1)) k (G0 0 (Nat.zero_le _))
    (fun n hn => G0 n (by omega)) (fun n _ => pn_nonneg _ _ _ _ _ n)
    (fun n hn => ha0 n (by omega))
    (fun n hn => mul_nonneg (mul_nonneg (by norm_num) hCz) (S.Z0 n (by omega)))
    (fun n hn => st n (by omega))
  have es : ∑ n ∈ range k, 3 * Cz * W.Z (n + 1) = 3 * Cz * ∑ n ∈ range k, W.Z (n + 1) := by
    rw [mul_sum]
  rw [← es]
  exact key

/-- **`S_a` の上界**（紙の 131 行）：`S_a = Σ2(e_n + C_gg_n) ≤ 2(C₃[C_c(κ_τ²M̂D̂ + κ_τ³S₁³) + C_I + C₁] + C_gG)`。 -/
theorem SaZ_le {c : Consts} (hc : c.Valid) {Cz S1 : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) {C1 Cg : ℝ} (hCg : 0 ≤ Cg)
    (he : ∀ n < W.N, W.e n ≤ c.C3 * (W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.h⁻¹ * W.vt n))
    (hv1 : ∑ n ∈ range W.N, W.vt n ≤ C1 * W.h) :
    ∑ n ∈ range W.N, 2 * (W.e n + Cg * W.g n) ≤ SaB c C1 Cg (Cc c Cz * Kz c S1) :=
  Sa_le hc B hCg (cube_Z hc hCz B T) he hv1

/-- **乙の (C′) の側の主な文**：(i)・(c)・①・計 6・計 9・計 10 と S₁ の有界から、どの `k ≤ N` でも
`(H_k + γδ̄)^{1/2} ≤ e^{SaB/2}[(H_0 + γδ̄ + Σp_n)^{1/2} + 3C_zS₁]`。 -/
theorem energyZ_C {c : Consts} (hc : c.Valid) {Cz S1 δ : ℝ} (hCz : 0 ≤ Cz) {W : ZRun V}
    (B : Base c W.toRun) (T : StageZ c Cz S1 W) (S : SeamZ c Cz S1 W) {C1 Cg : ℝ} (hCg : 0 ≤ Cg)
    (he0 : ∀ n < W.N, 0 ≤ W.e n)
    (he : ∀ n < W.N, W.e n ≤ c.C3 * (W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.h⁻¹ * W.vt n))
    (hv1 : ∑ n ∈ range W.N, W.vt n ≤ C1 * W.h)
    (hhalf : ∀ n < W.N, W.e n + Cg * W.g n ≤ 1 / 2)
    (hratio : ∀ n < W.N, W.Np (n + 1) (W.yb (n + 1)) ^ 2
      ≤ (1 + 2 * (W.e n + Cg * W.g n)) * W.Nm (n + 1) (W.yb (n + 1)) ^ 2)
    (step : ∀ n < W.N, W.Em (n + 1) + c.γ * W.L (n + 1) + W.Φ n
      = W.Ep n + c.γ * W.L n + W.P n + W.d n)
    (hL : ∀ n ≤ W.N, 2 * √(π * W.A n) - δ ≤ W.L n) :
    ∀ k ≤ W.N, √(H c.γ W.Ep W.L W.A k + c.γ * δ)
      ≤ Real.exp (SaB c C1 Cg (Cc c Cz * Kz c S1) / 2)
        * (√(H c.γ W.Ep W.L W.A 0 + c.γ * δ + ∑ n ∈ range k, pn c.γ W.A W.Φ W.P W.d n)
          + 3 * Cz * S1) := by
  intro k hk
  have a0 : ∀ n < W.N, 0 ≤ 2 * (W.e n + Cg * W.g n) := fun n hn =>
    mul_nonneg (by norm_num) (add_nonneg (he0 n hn) (mul_nonneg hCg (B.g0 n hn)))
  have key := CPrime hc hCz S (fun n => 2 * (W.e n + Cg * W.g n)) a0
    (fun n hn => by
      have := hhalf n hn
      show 2 * (W.e n + Cg * W.g n) ≤ 1
      linarith) hratio step hL k hk
  have s1 : (∑ n ∈ range k, 2 * (W.e n + Cg * W.g n)) / 2
      ≤ SaB c C1 Cg (Cc c Cz * Kz c S1) / 2 :=
    div_le_div_of_nonneg_right ((SeamSum.sum_mono (f := fun n => 2 * (W.e n + Cg * W.g n)) hk a0).trans
      (SaZ_le hc hCz B T hCg he hv1)) (by norm_num)
  have z1 : ∑ n ∈ range k, W.Z (n + 1) ≤ S1 :=
    (SeamSum.sum_mono (f := fun n => W.Z (n + 1)) hk S.Z0).trans S.Z_sum
  have z0 : 0 ≤ ∑ n ∈ range k, W.Z (n + 1) := sum_nonneg fun n hn =>
    S.Z0 n (lt_of_lt_of_le (mem_range.mp hn) hk)
  have t0 : 0 ≤ 3 * Cz := mul_nonneg (by norm_num) hCz
  exact key.trans (mul_le_mul (Real.exp_le_exp.mpr s1)
    (add_le_add le_rfl (mul_le_mul_of_nonneg_left z1 t0))
    (add_nonneg (Real.sqrt_nonneg _) (mul_nonneg t0 z0)) (Real.exp_pos _).le)

/-! ## 7. 空でない例 -/

/-- 例の `N⁺`（絶対値）。 -/
def absS : Seminorm ℝ ℝ := normSeminorm ℝ ℝ

/-- 例の `N⁻`（0）。 -/
def zeroS : Seminorm ℝ ℝ := 0

theorem absS_apply (x : ℝ) : absS x = |x| := by
  first
    | exact Real.norm_eq_abs x
    | simp [absS]

theorem zeroS_apply (x : ℝ) : zeroS x = 0 := by
  first
    | rfl
    | simp [zeroS]

theorem q_abs_zero : qf absS 0 = 0 := by
  unfold qf
  rw [absS_apply]
  norm_num

theorem q_abs_one : qf absS (0 + 1) = 1 / 2 := by
  unfold qf
  rw [absS_apply]
  norm_num

theorem q_zero (x : ℝ) : qf zeroS x = 0 := by
  unfold qf
  rw [zeroS_apply]
  norm_num

/-- 例の数列（`SeamSum.exR` の `E^±` を、外れ `z = 1` の物に替えた：`E⁺ = ½`、`E⁻ = 0`、`s = ½`）。 -/
def exRz : Run where
  h := 1
  τ := 1
  N := 1
  Ep := fun _ => 1 / 2
  Em := fun _ => 0
  L := fun _ => 1
  A := fun _ => 0
  Φ := fun _ => 1 / 2
  P := fun _ => 0
  d := fun _ => 0
  K := fun _ => 0
  θ := fun _ => 1
  η := fun _ => 1
  vt := fun _ => 1
  g := fun _ => 1 / 8
  e := fun _ => 1 / 4
  sm := fun _ => 1
  Ym := fun _ => 1
  Y1m := fun _ => 1
  Y := fun _ => 1
  Y1 := fun _ => 1

/-- 例の走り：`V = ℝ`、`ȳ = 0`、`z = 1`、`Z = Z_m = 1`。CREST の走りではない。 -/
def exZ : ZRun ℝ where
  toRun := exRz
  sb := fun _ => 1
  Yb := fun _ => 1
  Y1b := fun _ => 1
  Zm := fun _ => 1
  Z := fun _ => 1
  Ye := fun _ => 0
  Y1e := fun _ => 0
  Np := fun _ => absS
  Nm := fun _ => zeroS
  yb := fun _ => 0
  z := fun _ => 1

theorem exBaseZ : Base exC exRz where
  h_pos := zero_lt_one
  h_le := le_refl (1:ℝ)
  τ_eq := by
    show (1:ℝ) = 1 * 1 ^ 2
    norm_num
  horizon := by
    show ((1:ℕ):ℝ) * 1 ≤ 1
    norm_num
  θ0 := fun _ _ => zero_le_one
  η0 := fun _ _ => zero_le_one
  η_le := fun _ _ => by
    show (1:ℝ) ≤ 1 * 1 ^ (2 / 29 : ℝ)
    simp
  vt0 := fun _ _ => zero_le_one
  g0 := fun _ _ => by
    show (0:ℝ) ≤ 1 / 8
    norm_num
  g_sum := by
    show ∑ _n ∈ range 1, (1 / 8 : ℝ) ≤ 1
    rw [sum_range_one]
    norm_num
  Y0 := fun _ _ => zero_le_one
  Y_le := fun _ _ => le_refl (1:ℝ)
  Y10 := fun _ _ => zero_le_one

theorem exStageZ : StageZ exC 1 1 exZ where
  θ_le := fun _ _ => by
    show (1:ℝ) ≤ 1 / 1 * 1
    norm_num
  sm_le := fun _ _ => by
    show (1:ℝ) ≤ 1 + 1 * 1⁻¹ * 1
    norm_num
  sb0 := fun _ _ => zero_le_one
  sup3 := fun _ _ => by
    show (1:ℝ) ^ 3 ≤ 1 * 1⁻¹ * 1 * 1 ^ 2
    norm_num
  Yb_le := fun _ _ => by
    show (1:ℝ) ≤ 1 + 1 * 1
    norm_num
  Y1b0 := fun _ _ => zero_le_one
  Y1b_le := fun _ _ => by
    show (1:ℝ) ≤ 1 + 1 * 1⁻¹ * 1
    norm_num
  diss := by
    show ∑ _n ∈ range 1, (1:ℝ) * 1 ^ 2 ≤ 1
    rw [sum_range_one]
    norm_num
  Zm0 := fun _ _ => zero_le_one
  Zm_sum := by
    show ∑ _n ∈ range 1, (1:ℝ) ≤ 1
    rw [sum_range_one]

theorem exSeamZ : SeamZ exC 1 1 exZ where
  Ep_eq := fun _ _ => q_abs_one.symm
  Em_eq := fun _ _ => (q_zero _).symm
  Np_z := fun _ _ => by
    show absS (1:ℝ) ≤ 1 * 1
    rw [absS_apply]
    norm_num
  Nm_z := fun _ _ => by
    show zeroS (1:ℝ) ≤ 1 * 1
    rw [zeroS_apply]
    norm_num
  Np_b := fun _ _ => by
    show absS (0:ℝ) ≤ 1 * 0
    rw [absS_apply]
    norm_num
  Nm_b := fun _ _ => by
    show zeroS (0:ℝ) ≤ 1 * 0
    rw [zeroS_apply]
    norm_num
  Ye0 := fun _ _ => le_refl (0:ℝ)
  Yb_le := fun _ _ => by
    show (0:ℝ) ≤ 1 + 1 * 1
    norm_num
  Y1b_le := fun _ _ => by
    show (0:ℝ) ≤ 1 + 1 * 1⁻¹ * 1
    norm_num
  Z0 := fun _ _ => zero_le_one
  Z_sum := by
    show ∑ _n ∈ range 1, (1:ℝ) ≤ 1
    rw [sum_range_one]
  row := fun _ _ => by
    show |qf absS 0 - qf zeroS 0| ≤ 1 * (1 ^ 3 + pw 1 1 + 1 / 8) * 0 ^ 2 + 1 * 1 * 0 * 0
    rw [q_abs_zero, q_zero]
    norm_num

/-- **空でない事（乙）**：`energyZ_one`・`energyZ_two`・`energyZ_C` の仮定が全部成り、歩の数が 1 以上で、
`θ`・`s`・`z`・外れの大きさ `Z` が 0 でない数列が在る（定数は全部 1、`δ̄ = 0`）。`ȳ = 0` なので、比の行（`hratio`）は自明。 -/
theorem nonvacuous : ∃ (c : Consts) (W : ZRun ℝ), c.Valid ∧ Base c W.toRun ∧ StageZ c 1 1 W
    ∧ SeamZ c 1 1 W ∧ 0 < W.N ∧ W.θ 0 ≠ 0 ∧ seam W.Ep W.Em 1 ≠ 0 ∧ W.z 1 ≠ 0 ∧ W.Z 1 ≠ 0
    ∧ (∑ n ∈ range W.N, W.vt n ≤ 1 * W.h)
    ∧ (∀ n < W.N, W.Y1 (n + 1) ≤ 1 * W.h⁻¹ * (W.Y (n + 1) + W.Z (n + 1)))
    ∧ (∀ n < W.N, W.vt n ≤ 1 * W.τ * W.Y1m n)
    ∧ (∑ n ∈ range W.N, W.τ * W.Y1 (n + 1) ^ 2 ≤ 1)
    ∧ (∀ n < W.N, W.Em (n + 1) + c.γ * W.L (n + 1) + W.Φ n
        = W.Ep n + c.γ * W.L n + W.P n + W.d n)
    ∧ (∀ n ≤ W.N, W.A n = W.A 0) ∧ (∀ n < W.N, W.d n ≤ W.K n)
    ∧ (∀ n < W.N, 0 ≤ W.e n)
    ∧ (∀ n < W.N, W.e n ≤ c.C3 * (W.θ n ^ 3 + pw (W.θ n) (W.η n) + W.h⁻¹ * W.vt n))
    ∧ (∀ n ≤ W.N, 2 * √(π * W.A n) - 0 ≤ W.L n)
    ∧ (∀ n < W.N, W.e n + 1 * W.g n ≤ 1 / 2)
    ∧ (∀ n < W.N, W.Np (n + 1) (W.yb (n + 1)) ^ 2
        ≤ (1 + 2 * (W.e n + 1 * W.g n)) * W.Nm (n + 1) (W.yb (n + 1)) ^ 2) := by
  refine ⟨exC, exZ, exC_valid, exBaseZ, exStageZ, exSeamZ, ?_, ?_, ?_, ?_, ?_, ?_, fun n _ => ?_,
    fun n _ => ?_, ?_, fun n _ => ?_, fun n _ => rfl, fun n _ => le_refl (0:ℝ), fun n _ => ?_,
    fun n _ => ?_, fun n _ => ?_, fun n _ => ?_, fun n _ => ?_⟩
  · show 0 < 1
    norm_num
  · show (1:ℝ) ≠ 0
    norm_num
  · show (1 / 2 : ℝ) - 0 ≠ 0
    norm_num
  · show (1:ℝ) ≠ 0
    norm_num
  · show (1:ℝ) ≠ 0
    norm_num
  · show ∑ _n ∈ range 1, (1:ℝ) ≤ 1 * 1
    rw [sum_range_one]
    norm_num
  · show (1:ℝ) ≤ 1 * 1⁻¹ * (1 + 1)
    norm_num
  · show (1:ℝ) ≤ 1 * 1 * 1
    norm_num
  · show ∑ _n ∈ range 1, (1:ℝ) * 1 ^ 2 ≤ 1
    rw [sum_range_one]
    norm_num
  · show (0:ℝ) + 1 * 1 + 1 / 2 = 1 / 2 + 1 * 1 + 0 + 0
    norm_num
  · show (0:ℝ) ≤ 1 / 4
    norm_num
  · show (1 / 4 : ℝ) ≤ 1 * (1 ^ 3 + pw 1 1 + 1⁻¹ * 1)
    rw [pw_one]
    norm_num
  · show 2 * √(π * 0) - 0 ≤ (1:ℝ)
    norm_num [Real.sqrt_zero]
  · show (1 / 4 : ℝ) + 1 * (1 / 8) ≤ 1 / 2
    norm_num
  · show absS (0:ℝ) ^ 2 ≤ (1 + 2 * (1 / 4 + 1 * (1 / 8))) * zeroS (0:ℝ) ^ 2
    rw [absS_apply, zeroS_apply]
    norm_num

end

end CrestFormal.SeamSumZ

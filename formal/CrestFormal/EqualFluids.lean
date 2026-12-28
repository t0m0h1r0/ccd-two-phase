import Mathlib
import CrestFormal.ConvergenceChain

/-! 研究 #842（一覧の 17 番）：**定理 A（2 相の密度も粘性も同じ時）の名前つきの系**
（ノート 187 の 2 節・3.5 節の定理 A。鎖は `ConvergenceChain.convergence`）。

密度も粘性も同じ時は、滑り `s = 0` で、終わりの相手 `c_{n+1}` が終わりの空間 `Z_{n+1}` の元になる（`NoSlip`）。
だから `G_{n+1} = (1−P_{n+1})c_{n+1} = 0` で、(J) の行 `JRow` は**仮定でなく、導ける**（`JRow_of_noSlip`）。

**仮定に置かない物**：
- 角の条件 (E2) と、その帰結 `N_替 ≤ C h^{−2}`（`R ≤ Ch⁴` の時。それより大きい R では、窓が R だけ広がる。走りの全部でのこの限りは、窓の中だけの限りから `core_of_win_E2` で出る）。結びの表が替わる数 `N_替` は、どの仮定にも結論にも出ない
  （`noCount`：`Run` の `N_替` の欄を 0 に置いた走りで `Core` を読む。`Core.Nsw_nonneg`・`Core.Nsw_small` は自明になり、
  右辺は `X_A = h⁴ + τ² + R`）。紙の対応：3.4 節の表の「和（`N_n ≤ C/h` だけ）」の列（`Ch⁴M`）。その列の上界は `Core.Rem` の中。
- (J) の行 `JRow`・補題 A・補題 G・(ii)(iii) の表（`SwRow`・`GRow`）。定数 `J_F`・`J_M` は 0 に置く（`noJ`）ので、
  結論の定数は (J) の行の定数に依らない。

**Lean が確かめるのは鎖だけ**（`ConvergenceChain` と同じ）：`Core` の欄（(S)・段の式・(T)・(Rem)）は紙の札のままの仮定で、
今の CREST がそれを満たす事は Lean の外。「密度も粘性も同じ ⇒ `c_{n+1} ∈ Z_{n+1}`」も紙（187 の 3.1 節・5.2 節の 2：滑り
`s = −ε^s a + τ²[1/ρ]∂_sπ̂` が 0）。

- 1 節：`G = 0` と (J) の行。 2 節：`N_替` と (J) の定数を外す。 3 節：定理 A の系（`Σb_n` を窓の中だけで仮定する形 `theorem_A_win` も）。 4 節：空でない事。 -/

namespace CrestFormal.EqualFluids

open Finset Real
open scoped InnerProductSpace
open Submodule
open CrestFormal.ConvergenceChain

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-! ## 1. `G = 0` と (J) の行 -/

/-- **滑りが無い**（密度も粘性も同じ時の、鎖の中での形）：どの視野 `M ≤ N`、どの歩 `n < M` でも、
終わりの相手 `c_{n+1}`（取り替えの前。2 次の残りを、法線も接線も帯の場で直した後：187 の 3.1 節）が終わりの空間 `Z_{n+1}` の元。 -/
def NoSlip (R : Run V) : Prop := ∀ M ≤ R.N, ∀ n < M, R.c1 M n ∈ R.Z1 n

/-- `G_{n+1} = (1−P)c_{n+1} = 0` は、`c_{n+1} ∈ Z_{n+1}` と同じ事。 -/
theorem G_eq_zero_iff (R : Run V) (M n : ℕ) : R.G M n = 0 ↔ R.c1 M n ∈ R.Z1 n := by
  unfold Run.G
  rw [sub_eq_zero]
  constructor
  · intro h
    rw [h]
    exact (R.Z1 n).starProjection_apply_mem _
  · intro h
    exact ((R.Z1 n).starProjection_eq_self_iff.mpr h).symm

/-- 滑りが無ければ `G = 0`。 -/
theorem G_eq_zero {R : Run V} (hG : NoSlip R) {M n : ℕ} (hM : M ≤ R.N) (hn : n < M) : R.G M n = 0 :=
  (G_eq_zero_iff R M n).mpr (hG M hM n hn)

/-- `G = 0` なら `J_n = −‖ζ′_n‖²`。 -/
theorem J_eq {R : Run V} (hG : NoSlip R) {M n : ℕ} (hM : M ≤ R.N) (hn : n < M) :
    R.J M n = -‖R.ζ M n‖ ^ 2 := by
  unfold Run.J
  rw [G_eq_zero hG hM hn, inner_zero_right]
  ring

/-- **(J) の行は、滑りが無ければ成る**（仮定に置かない）：`ΣJ_n = −Σ‖ζ′_n‖²` で、右辺との差は
`½Σ‖ζ′‖² + ½τΣa(e_m,e_m) + J_F X² + J_M X m ≥ 0`。使うのは `τ ≥ 0`・`a ≥ 0`・`X ≥ 0`・`m ≥ 0`・`J_F, J_M ≥ 0` だけ。 -/
theorem JRow_of_noSlip {c : Consts} (hc : c.Valid) {R : Run V} (H : Core c R) (hG : NoSlip R) :
    JRow c R := by
  intro M hM _ m Em
  have τ0 := τ_nonneg hc H
  have X0 := X_nonneg H
  have a0 : 0 ≤ ∑ n ∈ range M, R.Ar M n := sum_nonneg fun n _ => H.a_nonneg n _
  have z0 : 0 ≤ ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 := sum_nonneg fun n _ => sq_nonneg _
  have m0 : 0 ≤ m := (Real.sqrt_nonneg _).trans (Em 0 (Nat.zero_le M))
  have e : ∑ n ∈ range M, R.J M n = -∑ n ∈ range M, ‖R.ζ M n‖ ^ 2 := by
    rw [← sum_neg_distrib]
    exact sum_congr rfl fun n hn => J_eq hG hM (mem_range.mp hn)
  have t1 : 0 ≤ c.JF * R.X c.p ^ 2 := mul_nonneg hc.JF (sq_nonneg _)
  have t2 : 0 ≤ c.JM * R.X c.p * m := mul_nonneg (mul_nonneg hc.JM X0) m0
  have t3 : 0 ≤ 1 / 2 * (R.τ * ∑ n ∈ range M, R.Ar M n) := by positivity
  rw [e]
  linarith

/-! ## 2. `N_替` と (J) の定数を外す -/

/-- `N_替` の欄を 0 に置いた走り。ほかの欄は同じ（`u`・`e_m`・`G`・`ζ′`・`S_n`・`𝓔_n`・散逸の和は `N_替` を読まない）。 -/
def noCount (R : Run V) : Run V := { R with Nsw := 0 }

/-- 定理 A の右辺の量 `X_A = h⁴ + τ² + R`（`N_替` の項が無い）。 -/
def XA (R : Run V) : ℝ := R.h ^ 4 + R.τ ^ 2 + R.R

/-- `N_替` の欄が 0 なら、鎖の `X`（`p = 4`）は `X_A`。 -/
theorem X_noCount (R : Run V) : (noCount R).X 4 = XA R := by
  have e4 : R.h ^ (4:ℝ) = R.h ^ 4 := by
    rw [← rpow_natCast R.h 4]; norm_num
  show R.h ^ (4:ℝ) + R.τ ^ 2 + R.R + √(0:ℝ) * R.h ^ 5 = R.h ^ 4 + R.τ ^ 2 + R.R
  rw [e4, Real.sqrt_zero]; ring

/-- (J) の行の定数 `J_F`・`J_M` を 0 に置いた定数。 -/
def noJ (c : Consts) : Consts := { c with JF := 0, JM := 0 }

theorem noJ_valid {c : Consts} (hc : c.Valid) : (noJ c).Valid :=
  ⟨hc.μ, hc.θ, hc.ε, hc.qp, hc.q4, hc.T, hc.c1, hc.c2, hc.c0, hc.cN, hc.B, hc.C0, hc.CT, hc.CF,
    hc.CM, hc.Ce, hc.CL, le_refl (0:ℝ), le_refl (0:ℝ)⟩

/-- `Core` は `J_F`・`J_M` を読まない。 -/
theorem core_noJ {c : Consts} {R : Run V} (H : Core c R) : Core (noJ c) R :=
  ⟨H.h_pos, H.S_lo, H.S_hi, H.horizon, H.R_nonneg, H.R_small, H.Nsw_nonneg, H.Nsw_small,
    H.b_nonneg, H.b_sum, H.Φ_nonneg, H.a_nonneg, H.step_eq, H.stage_eq, H.ym_mem, H.cm_mem,
    H.init, H.T, H.Rem⟩

/-- `X_A ≥ 0`。 -/
theorem XA_nonneg {c : Consts} {R : Run V} (H : Core c (noCount R)) : 0 ≤ XA R := by
  have h4 : 0 ≤ R.h ^ 4 := pow_nonneg (le_of_lt H.h_pos) 4
  have r0 : 0 ≤ R.R := H.R_nonneg
  have := sq_nonneg R.τ
  unfold XA; linarith

/-! ## 3. 定理 A の系 -/

/-- **定理 A の鎖**（187 の 2 節・3.5 節。密度も粘性も同じ時）：`K`・`K_D`・`h₀` は定数だけで決まり
（`J_F = J_M = 0` の `Consts.K`・`KD`・`h0`）、空間・走り・歩の数の全称の前に在る。`h ≤ h₀`、`Core`（`N_替` の欄は 0）、
滑りが無い（`NoSlip`）なら

`max_{n≤N} 𝓔_n ≤ K(h⁴ + τ² + R)`、`τΣa(e_m,e_m) + ¼Σ‖ζ′_n‖² ≤ K_D(h⁴ + τ² + R)²`。

(E2)・`N_替` の数え・(J) の行は仮定に無い。`ConvergenceChain.convergence` に `JRow_of_noSlip` を入れた物。 -/
theorem theorem_A (c : Consts) (hc : c.Valid) (hp : c.p = 4) :
    ∃ K KD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c (noCount R) → NoSlip R → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ K * XA R)
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ KD * XA R ^ 2 := by
  obtain ⟨K, KD, h0, h0p, key⟩ := convergence (noJ c) (noJ_valid hc)
  refine ⟨K, KD, h0, h0p, fun V _ _ R H hG hh => ?_⟩
  have H' : Core (noJ c) (noCount R) := core_noJ H
  have hG' : NoSlip (noCount R) := hG
  have k := key V (noCount R) H' (JRow_of_noSlip (noJ_valid hc) H' hG') hh
  have ep : (noJ c).p = 4 := hp
  rw [ep, X_noCount] at k
  exact k

/-- **定理 A：4 次**。上に、(S) の上の側 `τ ≤ c₂h²`（`Core` の欄）と残差の線 `R ≤ c_R h⁴`（187 の 2 節の (Q) 残差。
残差が無い時は `c_R = 0`）を入れた形：

`max_{n≤N} 𝓔_n ≤ C h⁴`、`τΣa(e_m,e_m) + ¼Σ‖ζ′_n‖² ≤ C_D h⁸`。

`C`・`C_D`・`h₀` は走りの全称の前。(E2)・`N_替` の数え・(J) の行は仮定に無い。 -/
theorem fourth_order (c : Consts) (hc : c.Valid) (hp : c.p = 4) (cR : ℝ) (hcR : 0 ≤ cR) :
    ∃ C CD h0 : ℝ, 0 < h0 ∧ ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
      Core c (noCount R) → NoSlip R → R.R ≤ cR * R.h ^ 4 → R.h ≤ h0 →
        (∀ n ≤ R.N, R.Ed n ≤ C * R.h ^ 4)
        ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
            ≤ CD * R.h ^ 8 := by
  obtain ⟨K, KD, h0, h0p, key⟩ := theorem_A c hc hp
  obtain ⟨s, hs⟩ : ∃ s : ℝ, s = 1 + c.c2 ^ 2 + cR := ⟨_, rfl⟩
  have s0 : 0 ≤ s := by rw [hs]; have := sq_nonneg c.c2; linarith
  refine ⟨max K 0 * s, max KD 0 * s ^ 2, h0, h0p, fun V _ _ R H hG hR hh => ?_⟩
  obtain ⟨b, d⟩ := key V R H hG hh
  have X0 := XA_nonneg H
  have h4 : 0 ≤ R.h ^ 4 := pow_nonneg (le_of_lt H.h_pos) 4
  have τ0 : 0 ≤ R.τ := τ_nonneg (R := noCount R) hc H
  have τhi : R.τ ≤ c.c2 * R.h ^ 2 := H.S_hi
  have τ2 : R.τ ^ 2 ≤ c.c2 ^ 2 * R.h ^ 4 := by
    calc R.τ ^ 2 ≤ (c.c2 * R.h ^ 2) ^ 2 := pow_le_pow_left₀ τ0 τhi 2
      _ = _ := by ring
  have Xle : XA R ≤ s * R.h ^ 4 := by
    rw [hs]; unfold XA; linarith
  have K0 : 0 ≤ max K 0 := le_max_right _ _
  have KD0 : 0 ≤ max KD 0 := le_max_right _ _
  constructor
  · intro n hn
    calc R.Ed n ≤ K * XA R := b n hn
      _ ≤ max K 0 * XA R := mul_le_mul_of_nonneg_right (le_max_left _ _) X0
      _ ≤ max K 0 * (s * R.h ^ 4) := mul_le_mul_of_nonneg_left Xle K0
      _ = max K 0 * s * R.h ^ 4 := by ring
  · have sq : XA R ^ 2 ≤ (s * R.h ^ 4) ^ 2 := pow_le_pow_left₀ X0 Xle 2
    calc R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
        ≤ KD * XA R ^ 2 := d
      _ ≤ max KD 0 * XA R ^ 2 := mul_le_mul_of_nonneg_right (le_max_left _ _) (sq_nonneg _)
      _ ≤ max KD 0 * (s * R.h ^ 4) ^ 2 := mul_le_mul_of_nonneg_left sq KD0
      _ = max KD 0 * s ^ 2 * R.h ^ 8 := by ring

/-- **定理 A の、`Σb_n` を窓の中だけで仮定する形**。`N_替` の数えは要らない。`b_n` には、残差が在る時の継ぎ目の比（`Σh^{−1}‖j_n‖_∞ ≤ C`：
187 の 5.1 節）が入り、その限りは帰納の下で出る（K は h₀ の側）ので、窓は要る。前の歩が全部 `𝓔_k ≤ w·h^{q+μ}` の間だけ仮定する。
`K`・`K_D`・`C_w` は、窓の線 `h₁`・`h₀`・走りに依らない。 -/
theorem theorem_A_win (c : Consts) (hc : c.Valid) (hp : c.p = 4) :
    ∃ K KD Cw : ℝ, ∀ h₁ : ℝ → ℝ, (∀ w, 0 < h₁ w) → ∃ h0 : ℝ, 0 < h0 ∧ h0 ≤ h₁ Cw ∧
      ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
        CoreRows c (noCount R) → NoSlip R →
        InWin (c.q + c.μ) h₁ R (fun M => ∑ n ∈ range M, R.b n ≤ c.B) → R.h ≤ h0 →
          (∀ n ≤ R.N, R.Ed n ≤ K * XA R)
          ∧ R.τ * ∑ n ∈ range R.N, R.Ar R.N n + 1 / 4 * ∑ n ∈ range R.N, ‖R.ζ R.N n‖ ^ 2
              ≤ KD * XA R ^ 2 := by
  obtain ⟨K, KD, h0, h0p, key⟩ := theorem_A c hc hp
  have hc' := noJ_valid hc
  refine ⟨K, KD, (noJ c).K * (noJ c).s, fun h₁ h₁p => ⟨min (min h0 (noJ c).h0) (h₁ _),
    lt_min (lt_min h0p (Consts.h0_pos hc')) (h₁p _), min_le_right _ _,
    fun V _ _ R H hG hb hh => ?_⟩⟩
  have hh0 : R.h ≤ h0 := hh.trans ((min_le_left _ _).trans (min_le_left _ _))
  have hhc : R.h ≤ (noJ c).h0 := hh.trans ((min_le_left _ _).trans (min_le_right _ _))
  have hpos : 0 < R.h := by obtain ⟨_, _, H⟩ := H; exact H.h_pos
  have H' : CoreRows (noJ c) (noCount R) := by
    obtain ⟨B, cN, H⟩ := H; exact ⟨B, cN, core_noJ H⟩
  have small : √(noCount R).Nsw * (noCount R).h ^ 5
      ≤ (noJ c).cN * (noCount R).h ^ ((noJ c).q + (noJ c).μ) := by
    show √(0:ℝ) * R.h ^ 5 ≤ c.cN * R.h ^ (c.q + c.μ)
    rw [Real.sqrt_zero, zero_mul]
    exact mul_nonneg hc.cN (rpow_pos_of_pos hpos _).le
  have C : Core (noJ c) (noCount R) := core_of_bWin hc' H'
    (fun M hM H'' => JRow_of_noSlip hc' H'' fun M' h' => hG M' (h'.trans hM)) small hb hhc
    (hh.trans (min_le_right _ _))
  exact key V R (H.core C.b_sum C.Nsw_small) hG hh0

/-- **定理 A の文に近い形：視野 M の 1 本の不等式**（Grönwall の前。187 の 3.5 節の定理 A の式）。窓(M) の下で

`𝓔_M² + τΣa(e_m,e_m) + ¼Σ‖ζ′_n‖² ≤ α X_A² + Σ_{k<M} 2C_L(1+C_T)²(τ + b_k)·(max_{j≤k}𝓔_j)² + ½ max_{k≤M}𝓔_k² + βX_A √(max𝓔² + 散逸)`。

`α`・`β` は `J_F = J_M = 0` の `Consts.α`・`β`。紙の右辺 `C[𝓔₀² + T(h⁴ + τ²)² + h⁸ + Στ·max_{k≤n}𝓔_k²]` と違うのは、
「`Ch⁴M ≤ ηM² + C_ηh⁸` を左に吸う」前の形（`½max𝓔²` と `βX_A√…` が右に残る）である所。和の列は同じ（`Run.Edm`）。 -/
theorem theorem_A_sum (c : Consts) (hc : c.Valid) (hp : c.p = 4) (R : Run V)
    (H : Core c (noCount R)) (hG : NoSlip R) (hh0 : R.h ≤ (noJ c).h0) {M : ℕ} (hM : M ≤ R.N)
    (win : R.Win c.ε c.q M) :
    R.Ed M ^ 2 + (R.τ * ∑ n ∈ range M, R.Ar M n + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2)
      ≤ (noJ c).α * XA R ^ 2
        + ∑ k ∈ range M, (2 * c.CL * (1 + c.CT) ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
        + 1 / 2 * partialSups (fun k => R.Ed k ^ 2) M
        + (noJ c).β * XA R * √(partialSups (fun k => R.Ed k ^ 2) M
            + (R.τ * ∑ n ∈ range M, R.Ar M n + 1 / 4 * ∑ n ∈ range M, ‖R.ζ M n‖ ^ 2)) := by
  have H' : Core (noJ c) (noCount R) := core_noJ H
  have hG' : NoSlip (noCount R) := hG
  have win' : (noCount R).Win (noJ c).ε (noJ c).q M := win
  have hM' : M ≤ (noCount R).N := hM
  have hh' : (noCount R).h ≤ (noJ c).h0 := hh0
  have k := horizon_step (noJ_valid hc) H' (JRow_of_noSlip (noJ_valid hc) H' hG') hh' hM' win'
  have ep : (noJ c).p = 4 := hp
  rw [ep, X_noCount] at k
  have e2 : 2 * ((noJ c).β * XA R / 2) = (noJ c).β * XA R := by ring
  rw [e2] at k
  exact k

/-! ## 4. 空でない事

`ConvergenceChain` の例（`exRun`：`V = ℝ`、整合の残り `τh⁴` を持つ中点の歩。`N_替 = 0`、空間は全部）は、
ここの仮定を全部満たす。**限り**：空間が全部なので `NoSlip` は自明（`c_{n+1} = 0 ∈ ⊤`）。CREST の走りではない。 -/

/-- 仮定は空でない：`Core`（`N_替` の欄 0）・`NoSlip`・残差の線（`c_R = 0`）・`h ≤ h₀` を満たし、
歩の数が 1 以上、誤差 `𝓔_n` がどの時刻でも正、散逸の和が正の走りが在る。 -/
theorem nonvacuous : ∃ (h : ℝ) (N : ℕ) (R : Run ℝ), 0 < h ∧ 0 < N ∧ R.N = N ∧ R.h = h ∧
    Core (exConsts 4) (noCount R) ∧ NoSlip R ∧ R.R ≤ 0 * R.h ^ 4 ∧ R.h ≤ (noJ (exConsts 4)).h0
    ∧ (∀ n, 0 < R.Ed n) ∧ 0 < R.Dis N := by
  have va := exConsts_valid (p := 4) (by norm_num)
  have vj := noJ_valid va
  obtain ⟨h, hh⟩ : ∃ h, h = (noJ (exConsts 4)).h0 := ⟨_, rfl⟩
  have hpos : 0 < h := by rw [hh]; exact Consts.h0_pos vj
  have h1 : h ≤ 1 := by rw [hh]; exact Consts.h0_le_one
  have h2 : 0 < h ^ 2 := pow_pos hpos 2
  have hN : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 := by
    have := Nat.floor_le (div_nonneg zero_le_one h2.le : (0:ℝ) ≤ 1 / h ^ 2)
    calc ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 / h ^ 2 * h ^ 2 :=
          mul_le_mul_of_nonneg_right this h2.le
      _ = 1 := by field_simp
  have h21 : h ^ 2 ≤ 1 := pow_le_one₀ hpos.le h1
  have Np : 0 < ⌊1 / h ^ 2⌋₊ := Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; linarith)
  have core : Core (exConsts 4) (noCount (exRun h 4 ⌊1 / h ^ 2⌋₊)) := ex_core hpos h1 hN
  refine ⟨h, ⌊1 / h ^ 2⌋₊, exRun h 4 _, hpos, Np, rfl, rfl, core,
    fun M _ n _ => Submodule.mem_top, ?_, le_of_eq hh, fun n => ?_, ex_Dis_pos hpos h1 Np⟩
  · show (0:ℝ) ≤ 0 * h ^ 4
    simp
  · rw [ex_Ed hpos h1]; exact ex_Y_pos hpos h1 n

end CrestFormal.EqualFluids

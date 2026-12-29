import Mathlib
import CrestFormal.ConvergenceChain

/-! 研究 #1135：**結びの表が替わる数の限りを、仮定 (E2) そのものから出す**（ノート 187 の 5.2 節の「足す仮定 (E2)」と「帰結」）。

`ConvergenceChain.convergence_win_E2` は、実の数の限り `cnt M ≤ C_* h^{−2}` を「窓の中だけ」で仮定する。ここでは、その限りを仮定に置かず、
(E2)（悪い〔角・半歩〕の総数。厳密な界面と格子だけの条件）と、下の表の (i)(ii) から出して、つなぐ。

**芯**：`|φ_p(t_k) − d_p(t_k)| ≤ w′h⁴` で φ の符号が k と k+1 で違えば、(p,k) が窓 w′ で悪いか、(p,k+1) が窓の内
（どちらの時刻でも窓の外なら、φ と d の符号が同じなので、d の符号が替わる）。だから、替わった（角・半歩）の数 ≤ 2 ×（悪い数）。

**紙の字と Lean の名**
| 187 の 5.2 節の字 | ここの名 | 種類 |
| --- | --- | --- |
| 格子の角 p、`d(p,t_k)`（厳密な界面への符号つきの距離、t_k は半歩ごと） | `Geo.S`、`Geo.d p k`（k ＝ 0, …, 2N） | 量 |
| **悪い**（角・歩） | `Bad`、総数は `(badSet S d (2N) w h).card` | 定め |
| **(E2)**：C_w に依らない `C_*`、どの C_w にも `h ≤ h₀(C_w)` なら総数 `≤ C_* h^{−2}` | `E2 Cst hE S d N h`（`hE w` ＝紙の `h₀(C_w)`）。紙の量化の字と同じ事は `e2_family_iff` | **仮定** |
| 数値の曲線は厳密な界面から `C_w h⁴` 以内（`C_w := C(K + 1)`） | `SwHyp.close`：窓 `𝓔_k ≤ w h⁴`（k ＜ M）の下で `|φ − d| ≤ C_d(w + 1)h⁴` | **仮定 (i)** |
| 結びの表が替わる（場所・半歩） | `Geo.tab q k ≠ Geo.tab q (k+1)`、総数は `swCount g M`（紙の `N_替` は、走りの全部ではこの 3 倍まで。歩を M で切る時は、端の 3 つの半歩の分が別に付く：下の「読みの決め」） | 定め |
| 角を通らずに替わるのは、軸に平行な接点が格子の線を越える時だけ | `SwHyp.cause`（`Geo.con k` ＝その半歩に、接点で替わり得る場所） | **仮定 (ii)** |
| 1 歩に有界個 | `SwHyp.contact`（1 半歩に `c_接` 個以下） | **仮定 (ii)** |
| （帰結の段落には無い。場所の数の倍は、3 節の (R) の箱の「定数倍は C に入れる」）1 つの角を読む表の場所は有界個 | `SwHyp.loc`（`c_表` 個以下） | **仮定** |
| **`N_替 ≤ C(C_* + 1)h^{−2}`** | `inWin_of_E2`：`swCount ≤ cntC·h^{−2}`、`cntC = 2c_表C_* + 2c_接T/c₁`（`T/c₁` の分は、6 節の F8 の行の `C_*′ = C_* + T/σ` の 2 つめの項）、`cntC_le` で `≤ (2c_表 + 2c_接T/c₁)(C_* + 1)`。紙の `N_替` の限りは、走りの全部では `3·cntC·h^{−2}`（歩を M で切る時は、端の 3 つの半歩の分が別に付く：下の「読みの決め」。3 倍は Lean の外） | 定理 |
| `C_*` → K → `C_w(K)` → `h₀(C_w)` | `convergence_of_E2` の量化の並び | 定理 |

**読みの決め**
- 符号は 3 つの値（正・0・負：`SignType.sign`）で比べる。φ ＝ 0 の角を表がどちらの側に数えても、表の替わりは符号の替わりに入る。
  `d = 0` は窓の内（w ≥ 0）なので、0 を片方の側に数える 2 値の読みに比べて増える悪い（角・半歩）は、次の半歩が窓の内の物だけで、
  総数は 2 倍まで（`C_*` に入る）。
- 符号の替わりは、紙のとおり t_k と t_{k+1} の値だけで見る（間で 2 度替わって戻る物は数えない。(E2) は弱い側）。
  終わりの配置 t_{2N} には次の半歩が無いので、窓だけを見る（k ＜ 2N だけの読みより、仮定は**強い**側。足される数は 1 つの時刻の角
  `≤ C/h` で、`C_*` に入る）。
- `swCount` は、続く 2 つの配置の間で替わった（場所・半歩）の数。187 の `N_替`【量 11】は、1 歩ごとに続く 6 つの配置で数えるので、
  同じ替わりを 3 歩まで重ねて数える：**走りの全部では `N_替 ≤ 3·swCount`**。歩を M で切る時は、歩 M−1 までの 6 つの配置が
  2M より先の半歩（3 つまで）も読むので、`N_替(M) ≤ 3·swCount g M ＋（その 3 つの半歩の替わり）`。後ろは 1 つの歩の分
  （紙の `N_n ≤ C/h`）で、Lean の外。だから走りの全部では、紙の `N_替` の限りは `3·cntC·h^{−2}`。`swCount` で書いた行は、
  紙の行の定数を 3 倍まで（根の中は √3 倍まで）大きく取った物（歩を M で切る時は、端の分が別に付く）。
- `d`・`S`・k の時刻（`kτ/2`）は読み。**`d` は、走り（`φ`・`R`）を見ずに、厳密な界面だけから先に決めた物を当てる**
  （`d := φ` と置くと、`E2` は数値の符号の替わりの数の限りを含む（仮定が結論を先に持つ））。`S` は格子の角の全部と読む。
- 仮定 (i)(ii) は `w ≥ 0` だけで置く（負の w では、M ＝ 0 の窓が空で成り、(i) は空でない S で必ず破れる）。

**Lean の外**：(E2) が今の界面で成る事（数えの定理 1・2）。(i)(ii) を今の CREST が満たす事。(i) を終わりの配置 M まで置ける事
（M の分が k ＜ M の窓から出る所は、187 の 6 節の 4′ 行）。`d` が本当に距離である事・`φ` が数値の曲線の量である事・`con` が接点である事は、
Lean の字には無い（読み）。`c_接`・`c_表`・`C_d` が窓の定数 w に依らない事は、仮定の側。歩の継ぎ目で、終わりの曲線と作り直した曲線を分けて読む事は
入れていない（1 つの k に配置 1 つ）。`R` が `Ch⁴` より大きい列は、紙でも窓が広がるので外。

- 1 節：定め。 2 節：符号と数え（自然数）。 3 節：窓の中の限り。 4 節：4 次の収束へのつなぎ。 5 節：空でない事。 -/

namespace CrestFormal.SwitchCount

open scoped InnerProductSpace
open CrestFormal.ConvergenceChain

/-! ## 1. 定め -/

/-- 走りの 1 つに付く、角・結びの表・符号つきの量。`P` ＝格子の角、`Q` ＝表の場所、`A` ＝表の値。k は半歩の番号（歩 n の始めが 2n）。 -/
structure Geo (P Q A : Type*) where
  /-- 数える角の全部 -/
  S : Finset P
  /-- 結びの表の場所の全部 -/
  Qs : Finset Q
  /-- 場所 q の表が角 p の側を読む -/
  reads : Q → P → Prop
  /-- `d(p, t_k)`：角 p から**厳密な**界面への符号つきの距離 -/
  d : P → ℕ → ℝ
  /-- 数値の曲線の側の、同じ符号つきの量 -/
  φ : P → ℕ → ℝ
  /-- 半歩 k の配置の、場所 q の表の値 -/
  tab : Q → ℕ → A
  /-- 半歩 k → k+1 に、軸に平行な接点が格子の線を越えて替わり得る場所 -/
  con : ℕ → Finset Q

/-- **悪い（角・半歩）**：`|d(p,t_k)| ≤ w h⁴`、または d の符号が t_k と t_{k+1} で違う（次の半歩が在る k ＜ K だけ）。 -/
def Bad {P : Type*} (d : P → ℕ → ℝ) (K : ℕ) (w h : ℝ) (p : P) (k : ℕ) : Prop :=
  |d p k| ≤ w * h ^ 4 ∨ (k < K ∧ SignType.sign (d p k) ≠ SignType.sign (d p (k + 1)))

open Classical in
/-- 悪い（角・半歩）の全部（k ＝ 0, …, K）。 -/
noncomputable def badSet {P : Type*} (S : Finset P) (d : P → ℕ → ℝ) (K : ℕ) (w h : ℝ) :
    Finset (P × ℕ) :=
  (S ×ˢ Finset.range (K + 1)).filter (fun x => Bad d K w h x.1 x.2)

open Classical in
/-- φ の符号が替わる（角・半歩）の全部（k ＜ L）。 -/
noncomputable def flipSet {P : Type*} (S : Finset P) (φ : P → ℕ → ℝ) (L : ℕ) : Finset (P × ℕ) :=
  (S ×ˢ Finset.range L).filter
    (fun x => SignType.sign (φ x.1 x.2) ≠ SignType.sign (φ x.1 (x.2 + 1)))

open Classical in
/-- 角 p を読む場所の全部。 -/
noncomputable def readers {P Q A : Type*} (g : Geo P Q A) (p : P) : Finset Q :=
  g.Qs.filter (fun q => g.reads q p)

open Classical in
/-- **結びの表が替わる（場所・半歩）の全部**（k ＜ L）。 -/
noncomputable def swSet {P Q A : Type*} (g : Geo P Q A) (L : ℕ) : Finset (Q × ℕ) :=
  (g.Qs ×ˢ Finset.range L).filter (fun x => g.tab x.1 x.2 ≠ g.tab x.1 (x.2 + 1))

/-- **表が替わった（場所・半歩）の実の数**：歩 `0, …, M−1`（半歩 2M 個。終わりの配置 M も読む）。
187 の `N_替`【量 11】（続く 6 つの配置で、歩ごとに数える）は、走りの全部ではこの 3 倍まで（歩を M で切る時は、端の 3 つの半歩の分が別に付く：頭の「読みの決め」）。 -/
noncomputable def swCount {P Q A : Type*} (g : Geo P Q A) (M : ℕ) : ℝ :=
  ((swSet g (2 * M)).card : ℝ)

/-- **(E2)**（187 の 5.2 節）：`C_*` は窓の定数 w に依らず、`h` の線 `hE w` は依ってよい。歩の数 N の走りの全部の半歩で数える。
厳密な界面 `d` と格子 `S`・`h` だけの条件（数値解は入らない）。 -/
def E2 {P : Type*} (Cst : ℝ) (hE : ℝ → ℝ) (S : Finset P) (d : P → ℕ → ℝ) (N : ℕ) (h : ℝ) : Prop :=
  ∀ w, 0 < w → h ≤ hE w → ((badSet S d (2 * N) w h).card : ℝ) ≤ Cst * h ^ (-(2:ℝ))

/-- `E2` と、紙の量化の字（**どの w にも h₀ が在り**、`h ≤ h₀` の格子の全部で総数 `≤ C_* h^{−2}`）は、格子の族の上で同じ。 -/
theorem e2_family_iff {ι : Type*} {P : ι → Type*} (Cst : ℝ) (S : ∀ i, Finset (P i))
    (d : ∀ i, P i → ℕ → ℝ) (N : ι → ℕ) (h : ι → ℝ) :
    (∃ hE : ℝ → ℝ, (∀ w, 0 < hE w) ∧ ∀ i, E2 Cst hE (S i) (d i) (N i) (h i)) ↔
      ∀ w : ℝ, 0 < w → ∃ h0 : ℝ, 0 < h0 ∧ ∀ i, h i ≤ h0 →
        ((badSet (S i) (d i) (2 * N i) w (h i)).card : ℝ) ≤ Cst * h i ^ (-(2:ℝ)) := by
  constructor
  · rintro ⟨hE, pos, H⟩ w hw
    exact ⟨hE w, pos w, fun i hi => H i w hw hi⟩
  · intro H
    have H' : ∀ w : ℝ, ∃ h0 : ℝ, 0 < h0 ∧ (0 < w → ∀ i, h i ≤ h0 →
        ((badSet (S i) (d i) (2 * N i) w (h i)).card : ℝ) ≤ Cst * h i ^ (-(2:ℝ))) := by
      intro w
      by_cases hw : 0 < w
      · obtain ⟨a, b, e⟩ := H w hw
        exact ⟨a, b, fun _ => e⟩
      · exact ⟨1, one_pos, fun hw' => absurd hw' hw⟩
    choose f fp hf using H'
    exact ⟨f, fp, fun i w hw hi => hf w hw i hi⟩

/-- **帰結の 2 つの読み (i)(ii)**。`c_表 = ct`・`c_接 = cc`・`C_d = Cd` は窓の定数 w に依らない。`hd w` ＝ (i)(ii) を使ってよい `h` の線。
窓 `R.Win w 4 M` ＝「前の歩 k ＜ M が全部 `𝓔_k ≤ w h⁴`」。表の替わる数の限りは、どの欄にも無い。 -/
structure SwHyp {P Q A V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (ct cc : ℕ) (Cd : ℝ) (hd : ℝ → ℝ) (g : Geo P Q A) (R : Run V) : Prop where
  /-- 1 つの角を読む表の場所は `c_表` 個以下 -/
  loc : ∀ p ∈ g.S, (readers g p).card ≤ ct
  /-- **(i)**：窓の中で、数値の側の量と d の差は `C_d(w + 1)h⁴` 以下（終わりの配置 M まで） -/
  close : ∀ w, 0 ≤ w → R.h ≤ hd w → ∀ M ≤ R.N, R.Win w 4 M →
    ∀ k ≤ 2 * M, ∀ p ∈ g.S, |g.φ p k - g.d p k| ≤ Cd * (w + 1) * R.h ^ 4
  /-- **(ii) の前半**：表が替わる場所は、読んでいる角の φ の符号が替わったか、接点の場所 -/
  cause : ∀ w, 0 ≤ w → R.h ≤ hd w → ∀ M ≤ R.N, R.Win w 4 M →
    ∀ k < 2 * M, ∀ q ∈ g.Qs, g.tab q k ≠ g.tab q (k + 1) →
      (∃ p ∈ g.S, g.reads q p ∧ SignType.sign (g.φ p k) ≠ SignType.sign (g.φ p (k + 1)))
        ∨ q ∈ g.con k
  /-- **(ii) の後半**：接点の場所は 1 半歩に `c_接` 個以下 -/
  contact : ∀ w, 0 ≤ w → R.h ≤ hd w → ∀ M ≤ R.N, R.Win w 4 M →
    ∀ k < 2 * M, (g.con k).card ≤ cc

/-! ## 2. 符号と数え（自然数） -/

section Count

variable {P Q A : Type*}

theorem mem_badSet {S : Finset P} {d : P → ℕ → ℝ} {K : ℕ} {w h : ℝ} {p : P} {k : ℕ} :
    (p, k) ∈ badSet S d K w h ↔ (p ∈ S ∧ k < K + 1) ∧ Bad d K w h p k := by
  unfold badSet
  simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_range]

theorem mem_flipSet {S : Finset P} {φ : P → ℕ → ℝ} {L : ℕ} {p : P} {k : ℕ} :
    (p, k) ∈ flipSet S φ L ↔
      (p ∈ S ∧ k < L) ∧ SignType.sign (φ p k) ≠ SignType.sign (φ p (k + 1)) := by
  unfold flipSet
  simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_range]

theorem mem_readers {g : Geo P Q A} {p : P} {q : Q} :
    q ∈ readers g p ↔ q ∈ g.Qs ∧ g.reads q p := by
  unfold readers
  simp only [Finset.mem_filter]

theorem mem_swSet {g : Geo P Q A} {L : ℕ} {q : Q} {k : ℕ} :
    (q, k) ∈ swSet g L ↔ (q ∈ g.Qs ∧ k < L) ∧ g.tab q k ≠ g.tab q (k + 1) := by
  unfold swSet
  simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_range]

/-- 差が δ 以下で、片方の絶対値が δ より大きければ、2 つの符号は同じ。 -/
theorem sign_eq_of_close {a b δ : ℝ} (hab : |a - b| ≤ δ) (hb : δ < |b|) :
    SignType.sign a = SignType.sign b := by
  have h' := abs_le.mp hab
  rcases lt_trichotomy b 0 with n | z | p
  · rw [abs_of_neg n] at hb
    have ha : a < 0 := by linarith [h'.2]
    exact (_root_.sign_neg ha).trans (_root_.sign_neg n).symm
  · rw [z, abs_zero] at hb
    exact absurd ((abs_nonneg _).trans hab) (not_le.mpr hb)
  · rw [abs_of_pos p] at hb
    have ha : 0 < a := by linarith [h'.1]
    exact (_root_.sign_pos ha).trans (_root_.sign_pos p).symm

/-- **芯**：φ の符号が k と k+1 で違えば、(p,k) が悪いか、(p,k+1) が窓の内。 -/
theorem bad_of_flip {d φ : P → ℕ → ℝ} {K : ℕ} {w h : ℝ} {p : P} {k : ℕ} (hk : k < K)
    (h0 : |φ p k - d p k| ≤ w * h ^ 4) (h1 : |φ p (k + 1) - d p (k + 1)| ≤ w * h ^ 4)
    (hf : SignType.sign (φ p k) ≠ SignType.sign (φ p (k + 1))) :
    Bad d K w h p k ∨ |d p (k + 1)| ≤ w * h ^ 4 := by
  by_cases a : |d p k| ≤ w * h ^ 4
  · exact Or.inl (Or.inl a)
  by_cases b : |d p (k + 1)| ≤ w * h ^ 4
  · exact Or.inr b
  have e0 := sign_eq_of_close h0 (not_le.mp a)
  have e1 := sign_eq_of_close h1 (not_le.mp b)
  have ne : k < K ∧ SignType.sign (d p k) ≠ SignType.sign (d p (k + 1)) :=
    ⟨hk, fun e => hf (e0.trans (e.trans e1.symm))⟩
  exact Or.inl (Or.inr ne)

/-- **替わった（角・半歩）の数 ≤ 2 ×（悪い数）**。 -/
theorem flip_card_le {S : Finset P} {d φ : P → ℕ → ℝ} {K L : ℕ} {w h : ℝ} (hL : L ≤ K)
    (close : ∀ k ≤ L, ∀ p ∈ S, |φ p k - d p k| ≤ w * h ^ 4) :
    (flipSet S φ L).card ≤ 2 * (badSet S d K w h).card := by
  classical
  have sub : flipSet S φ L ⊆
      badSet S d K w h ∪ (badSet S d K w h).image (fun x => (x.1, x.2 - 1)) := by
    rintro ⟨p, k⟩ hx
    obtain ⟨⟨hp, hk⟩, hf⟩ := mem_flipSet.mp hx
    have k0 : k < K + 1 := by omega
    have k1 : k + 1 < K + 1 := by omega
    rcases bad_of_flip (K := K) (by omega) (close k (by omega) p hp)
      (close (k + 1) (by omega) p hp) hf with b | b
    · exact Finset.mem_union_left _ (mem_badSet.mpr ⟨⟨hp, k0⟩, b⟩)
    · have b' : Bad d K w h p (k + 1) := Or.inl b
      exact Finset.mem_union_right _
        (Finset.mem_image.mpr ⟨(p, k + 1), mem_badSet.mpr ⟨⟨hp, k1⟩, b'⟩, rfl⟩)
  have t := (Finset.card_le_card sub).trans (Finset.card_union_le _ _)
  have i : ((badSet S d K w h).image (fun x => (x.1, x.2 - 1))).card ≤ (badSet S d K w h).card :=
    Finset.card_image_le
  omega

/-- **替わった（場所・半歩）の数 ≤ `c_表` ×（替わった〔角・半歩〕の数）＋ `c_接` ×（半歩の数）**。 -/
theorem sw_card_le {g : Geo P Q A} {L ct cc : ℕ}
    (loc : ∀ p ∈ g.S, (readers g p).card ≤ ct)
    (cause : ∀ k < L, ∀ q ∈ g.Qs, g.tab q k ≠ g.tab q (k + 1) →
      (∃ p ∈ g.S, g.reads q p ∧ SignType.sign (g.φ p k) ≠ SignType.sign (g.φ p (k + 1)))
        ∨ q ∈ g.con k)
    (contact : ∀ k < L, (g.con k).card ≤ cc) :
    (swSet g L).card ≤ (flipSet g.S g.φ L).card * ct + L * cc := by
  classical
  have sub : swSet g L ⊆
      (flipSet g.S g.φ L).biUnion (fun x => (readers g x.1).image (fun q => (q, x.2)))
        ∪ (Finset.range L).biUnion (fun k => (g.con k).image (fun q => (q, k))) := by
    rintro ⟨q, k⟩ hx
    obtain ⟨⟨hq, hk⟩, hne⟩ := mem_swSet.mp hx
    rcases cause k hk q hq hne with ⟨p, hp, hr, hf⟩ | hc
    · refine Finset.mem_union_left _
        (Finset.mem_biUnion.mpr ⟨(p, k), mem_flipSet.mpr ⟨⟨hp, hk⟩, hf⟩, ?_⟩)
      exact Finset.mem_image.mpr ⟨q, mem_readers.mpr ⟨hq, hr⟩, rfl⟩
    · refine Finset.mem_union_right _
        (Finset.mem_biUnion.mpr ⟨k, Finset.mem_range.mpr hk, ?_⟩)
      exact Finset.mem_image.mpr ⟨q, hc, rfl⟩
  have a : ((flipSet g.S g.φ L).biUnion
      (fun x => (readers g x.1).image (fun q => (q, x.2)))).card
        ≤ (flipSet g.S g.φ L).card * ct := by
    refine Finset.card_biUnion_le_card_mul _ _ ct ?_
    rintro ⟨p, k⟩ hx
    exact le_trans Finset.card_image_le (loc p (mem_flipSet.mp hx).1.1)
  have b : ((Finset.range L).biUnion (fun k => (g.con k).image (fun q => (q, k)))).card
        ≤ L * cc := by
    have b' := Finset.card_biUnion_le_card_mul (Finset.range L)
      (fun k => (g.con k).image (fun q => (q, k))) cc
      (fun k hk => le_trans Finset.card_image_le (contact k (Finset.mem_range.mp hk)))
    rwa [Finset.card_range] at b'
  exact (Finset.card_le_card sub).trans ((Finset.card_union_le _ _).trans (Nat.add_le_add a b))

end Count

/-! ## 3. 窓の中の限り -/

/-- **帰結の定数** `C_*′ = 2c_表C_* + 2c_接T/c₁`。(E2) の `C_*`・`c_表`・`c_接` と (S) の `T`・`c₁` だけの式。 -/
noncomputable def cntC (c : Consts) (Cst : ℝ) (ct cc : ℕ) : ℝ :=
  2 * (ct : ℝ) * Cst + 2 * (cc : ℝ) * (c.T / c.c1)

theorem cntC_nonneg {c : Consts} (hc : c.Valid) {Cst : ℝ} (hCst : 0 ≤ Cst) (ct cc : ℕ) :
    0 ≤ cntC c Cst ct cc := by
  have a : 0 ≤ 2 * (ct : ℝ) := mul_nonneg zero_le_two (Nat.cast_nonneg ct)
  have b : 0 ≤ 2 * (cc : ℝ) := mul_nonneg zero_le_two (Nat.cast_nonneg cc)
  exact add_nonneg (mul_nonneg a hCst) (mul_nonneg b (div_nonneg hc.T hc.c1.le))

/-- 紙の形 `C(C_* + 1)`、`C = 2c_表 + 2c_接T/c₁`。 -/
theorem cntC_le {c : Consts} (hc : c.Valid) {Cst : ℝ} (hCst : 0 ≤ Cst) (ct cc : ℕ) :
    cntC c Cst ct cc ≤ (2 * (ct : ℝ) + 2 * (cc : ℝ) * (c.T / c.c1)) * (Cst + 1) := by
  have a : 0 ≤ 2 * (ct : ℝ) := mul_nonneg zero_le_two (Nat.cast_nonneg ct)
  have b : 0 ≤ 2 * (cc : ℝ) := mul_nonneg zero_le_two (Nat.cast_nonneg cc)
  have t : 0 ≤ 2 * (cc : ℝ) * (c.T / c.c1) * Cst :=
    mul_nonneg (mul_nonneg b (div_nonneg hc.T hc.c1.le)) hCst
  have e : (2 * (ct : ℝ) + 2 * (cc : ℝ) * (c.T / c.c1)) * (Cst + 1)
      = cntC c Cst ct cc + (2 * (ct : ℝ) + 2 * (cc : ℝ) * (c.T / c.c1) * Cst) := by
    unfold cntC; ring
  rw [e]
  linarith

theorem rpow_neg_two {h : ℝ} (hh : 0 < h) : h ^ (-(2:ℝ)) = (h ^ 2)⁻¹ := by
  have e : h ^ (2:ℝ) = h ^ 2 := by exact_mod_cast Real.rpow_natCast h 2
  rw [Real.rpow_neg hh.le, e]

/-- **歩の数** `M ≤ (T/c₁)h^{−2}`（`Mτ ≤ T`、`c₁h² ≤ τ`）。行（`CoreRows`）の中の (S) から取る。 -/
theorem steps_le {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] {c : Consts}
    (hc : c.Valid) {R : Run V} {M : ℕ} {ν : ℝ} (H : CoreRows c (R.upto M ν)) :
    0 < R.h ∧ (M : ℝ) ≤ c.T / c.c1 * R.h ^ (-(2:ℝ)) := by
  obtain ⟨_, _, H⟩ := H
  have hh : 0 < R.h := H.h_pos
  have lo : c.c1 * R.h ^ 2 ≤ R.τ := H.S_lo
  have hz : (M : ℝ) * R.τ ≤ c.T := H.horizon
  have h2 : 0 < R.h ^ 2 := pow_pos hh 2
  refine ⟨hh, ?_⟩
  rw [rpow_neg_two hh, ← div_eq_mul_inv, div_div, le_div_iff₀ (mul_pos hc.c1 h2)]
  exact (mul_le_mul_of_nonneg_left lo (Nat.cast_nonneg M)).trans hz

/-- つなぎで使う `h` の線：`min(hd w, hd |w|, hE(C_d(|w| + 1)))`。w ≥ 0 なら `min(hd w, hE(C_d(w + 1)))`。 -/
noncomputable def line (Cd : ℝ) (hd hE : ℝ → ℝ) (w : ℝ) : ℝ :=
  min (hd w) (min (hd (|w|)) (hE (Cd * (|w| + 1))))

theorem line_pos {Cd : ℝ} {hd hE : ℝ → ℝ} (pd : ∀ w, 0 < hd w) (pE : ∀ w, 0 < hE w) (w : ℝ) :
    0 < line Cd hd hE w := by
  unfold line
  exact lt_min (pd _) (lt_min (pd _) (pE _))

theorem line_le_hd (Cd : ℝ) (hd hE : ℝ → ℝ) (w : ℝ) : line Cd hd hE w ≤ hd w := by
  unfold line
  exact min_le_left _ _

theorem line_le_abs (Cd : ℝ) (hd hE : ℝ → ℝ) (w : ℝ) : line Cd hd hE w ≤ hd (|w|) := by
  unfold line
  exact (min_le_right _ _).trans (min_le_left _ _)

theorem line_le_hE (Cd : ℝ) (hd hE : ℝ → ℝ) (w : ℝ) :
    line Cd hd hE w ≤ hE (Cd * (|w| + 1)) := by
  unfold line
  exact (min_le_right _ _).trans (min_le_right _ _)

/-- **(E2) と (i)(ii)・歩の数 `steps`（(S) から `steps_le` が出す）⇒ 窓の中の限り `swCount ≤ cntC·h^{−2}`**。
`convergence_win_E2` が仮定に置いていた字そのもの（`cnt = swCount g`）。 -/
theorem inWin_of_E2 {P Q A V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] {c : Consts}
    {R : Run V} {g : Geo P Q A} {ct cc : ℕ} {Cst Cd : ℝ} {hd hE : ℝ → ℝ} (hCd : 0 < Cd)
    (hh : 0 < R.h) (steps : ∀ M ≤ R.N, (M : ℝ) ≤ c.T / c.c1 * R.h ^ (-(2:ℝ)))
    (hyp : SwHyp ct cc Cd hd g R) (E : E2 Cst hE g.S g.d R.N R.h) :
    InWin 4 (line Cd hd hE) R
      (fun M => swCount g M ≤ cntC c Cst ct cc * R.h ^ (-(2:ℝ))) := by
  intro w hw M hM win
  have w0 : 0 ≤ |w| := abs_nonneg w
  have win' : R.Win (|w|) 4 M := fun k hk =>
    (win k hk).trans (mul_le_mul_of_nonneg_right (le_abs_self w) (Real.rpow_nonneg hh.le 4))
  have hd' : R.h ≤ hd (|w|) := hw.trans (line_le_abs Cd hd hE w)
  have hE' : R.h ≤ hE (Cd * (|w| + 1)) := hw.trans (line_le_hE Cd hd hE w)
  have wp : 0 < Cd * (|w| + 1) := mul_pos hCd (by linarith)
  have LK : 2 * M ≤ 2 * R.N := by omega
  have f : (flipSet g.S g.φ (2 * M)).card
      ≤ 2 * (badSet g.S g.d (2 * R.N) (Cd * (|w| + 1)) R.h).card :=
    flip_card_le LK (hyp.close (|w|) w0 hd' M hM win')
  have s : (swSet g (2 * M)).card ≤ (flipSet g.S g.φ (2 * M)).card * ct + 2 * M * cc :=
    sw_card_le hyp.loc (hyp.cause (|w|) w0 hd' M hM win') (hyp.contact (|w|) w0 hd' M hM win')
  have b : ((badSet g.S g.d (2 * R.N) (Cd * (|w| + 1)) R.h).card : ℝ)
      ≤ Cst * R.h ^ (-(2:ℝ)) := E _ wp hE'
  have m := steps M hM
  have n : (swSet g (2 * M)).card
      ≤ 2 * (badSet g.S g.d (2 * R.N) (Cd * (|w| + 1)) R.h).card * ct + 2 * M * cc :=
    s.trans (Nat.add_le_add_right (Nat.mul_le_mul_right ct f) _)
  have n' : ((swSet g (2 * M)).card : ℝ)
      ≤ 2 * ((badSet g.S g.d (2 * R.N) (Cd * (|w| + 1)) R.h).card : ℝ) * (ct : ℝ)
        + 2 * (M : ℝ) * (cc : ℝ) := by exact_mod_cast n
  have t1 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left b (by norm_num : (0:ℝ) ≤ 2))
    (Nat.cast_nonneg ct : (0:ℝ) ≤ (ct : ℝ))
  have t2 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left m (by norm_num : (0:ℝ) ≤ 2))
    (Nat.cast_nonneg cc : (0:ℝ) ≤ (cc : ℝ))
  have e : 2 * (Cst * R.h ^ (-(2:ℝ))) * (ct : ℝ)
      + 2 * (c.T / c.c1 * R.h ^ (-(2:ℝ))) * (cc : ℝ)
        = cntC c Cst ct cc * R.h ^ (-(2:ℝ)) := by
    unfold cntC; ring
  show ((swSet g (2 * M)).card : ℝ) ≤ cntC c Cst ct cc * R.h ^ (-(2:ℝ))
  exact (n'.trans (add_le_add t1 t2)).trans (le_of_eq e)

/-! ## 4. 4 次の収束へのつなぎ -/

/-- **(E2)・行・`R ≤ c_Rh⁴`・`h ≤ h₀` ⇒ 4 次**（187 の 5.2 節の帰結まで通した形）。量化の順は紙の「循環しない訳」：
定数の束・`C_*`・`c_表`・`c_接`・`c_R` → `K`・`K_D` → `C_w = K(1 + c₂² + c_R)` → `C_d`・窓の線 `hd`・(E2) の線 `hE`（窓の定数に依ってよい）
→ `h₀`（`≤ hE(C_d(|C_w| + 1))`）→ 走り。

走りごとの仮定：行（`N_替` の欄は実の数 `swCount g M`。紙の `N_替` は走りの全部ではこの 3 倍まで（歩を M で切る時は、端の 3 つの半歩の分が別に付く：頭の「読みの決め」）なので、行の定数はその分大きく取る）、(i)(ii)（`SwHyp`）、
**(E2)**（`E2`。走りの全部の半歩での悪い数）、
`Σb_n ≤ B`（窓の中だけ）、残差の線。**表の替わる数の限りは、仮定でなく結論**。 -/
theorem convergence_of_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
    (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (Cst : ℝ) (hCst : 0 ≤ Cst)
    (ct cc : ℕ) (cR : ℝ) :
    ∃ K KD Cw : ℝ, 0 ≤ K ∧ Cw = K * (1 + c.c2 ^ 2 + cR) ∧
      ∀ Cd : ℝ, 0 < Cd → ∀ hd hE : ℝ → ℝ, (∀ w, 0 < hd w) → (∀ w, 0 < hE w) →
        ∃ h0 : ℝ, 0 < h0 ∧ h0 ≤ hE (Cd * (|Cw| + 1)) ∧
          ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V)
            (P Q A : Type) (g : Geo P Q A),
            (∀ M ≤ R.N, CoreRows c (R.upto M (swCount g M)) ∧ SwRow c s (R.upto M (swCount g M))) →
            SwHyp ct cc Cd hd g R →
            E2 Cst hE g.S g.d R.N R.h →
            InWin 4 hd R (fun M => ∑ n ∈ Finset.range M, R.b n ≤ c.B) →
            R.R ≤ cR * R.h ^ 4 → R.h ≤ h0 →
              (∀ n ≤ R.N, R.Ed n ≤ K * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R))
              ∧ (∀ n ≤ R.N, R.Ed n ≤ Cw * R.h ^ (4:ℝ))
              ∧ R.τ * ∑ n ∈ Finset.range R.N, R.Ar R.N n
                  + 1 / 4 * ∑ n ∈ Finset.range R.N, ‖R.ζ R.N n‖ ^ 2
                  ≤ KD * (R.h ^ (4:ℝ) + R.τ ^ 2 + R.R) ^ 2
              ∧ swCount g R.N ≤ cntC c Cst ct cc * R.h ^ (-(2:ℝ))
              ∧ ∑ n ∈ Finset.range R.N, R.b n ≤ c.B := by
  obtain ⟨K, KD, Cw, K0, eC, key⟩ := convergence_win_E2 c hc hp s hs hJF hJM
    (cntC c Cst ct cc) (cntC_nonneg hc hCst ct cc) cR
  refine ⟨K, KD, Cw, K0, eC, fun Cd hCd hd hE pd pE => ?_⟩
  obtain ⟨h0, h0p, h0le, main⟩ := key (line Cd hd hE) (line_pos pd pE)
  refine ⟨h0, h0p, h0le.trans (line_le_hE Cd hd hE Cw), ?_⟩
  intro V _ _ R P Q A g rows hyp E hb hR hh
  have hpos : 0 < R.h := (steps_le hc (rows 0 (Nat.zero_le _)).1).1
  have steps : ∀ M ≤ R.N, (M : ℝ) ≤ c.T / c.c1 * R.h ^ (-(2:ℝ)) :=
    fun M hM => (steps_le hc (rows M hM).1).2
  have hcnt : InWin 4 (line Cd hd hE) R
      (fun M => swCount g M ≤ cntC c Cst ct cc * R.h ^ (-(2:ℝ))) :=
    inWin_of_E2 hCd hpos steps hyp E
  have hb' : InWin 4 (line Cd hd hE) R (fun M => ∑ n ∈ Finset.range M, R.b n ≤ c.B) :=
    fun w hw M hM win => hb w (hw.trans (line_le_hd Cd hd hE w)) M hM win
  exact main V R (swCount g) rows hcnt hb' hR hh

/-! ## 5. 空でない事

走りは `ConvergenceChain.exRunW`（`𝓔_n > 0`・`Σb_n > 0`）。角 1 つ・場所 1 つ。**厳密な界面は角の上に止まっていて（`d = 0`）、どの半歩も悪い**。
数値の側は `φ = (−1)^k h⁴`（差はちょうど `h⁴`）で、符号も表も半歩ごとに替わる。`C_* = 3`・`c_表 = 1`・`c_接 = 0`・`C_d = 1`。
接点の場所は空（`c_接` の項は使わない）。悪いは全部、窓の側（`d` の符号は替わらない）。角 1 つなので (E2) は歩の数から成る。φ と走りの誤差の間につながりは無く、CREST の走りではない。 -/

section Example

/-- 例の、角と表。 -/
noncomputable def exGeo (h : ℝ) : Geo Unit Unit ℕ :=
  { S := {()}, Qs := {()}, reads := fun _ _ => True, d := fun _ _ => 0,
    φ := fun _ k => (-1:ℝ) ^ k * h ^ 4, tab := fun _ k => k, con := fun _ => ∅ }

theorem ex_sign {h : ℝ} (hh : 0 < h) (k : ℕ) :
    SignType.sign ((-1:ℝ) ^ k * h ^ 4) ≠ SignType.sign ((-1:ℝ) ^ (k + 1) * h ^ 4) := by
  have p : 0 < h ^ 4 := pow_pos hh 4
  have e' : (-1:ℝ) ^ (k + 1) * h ^ 4 = -((-1:ℝ) ^ k * h ^ 4) := by
    rw [pow_succ (-1:ℝ) k]; ring
  rcases Nat.even_or_odd k with e | o
  · have a : (-1:ℝ) ^ k * h ^ 4 = h ^ 4 := by rw [e.neg_one_pow, one_mul]
    have b : -(h ^ 4) < 0 := by linarith
    rw [e', a, _root_.sign_pos p, _root_.sign_neg b]
    decide
  · have a : (-1:ℝ) ^ k * h ^ 4 = -(h ^ 4) := by rw [o.neg_one_pow, neg_one_mul]
    have b : -(h ^ 4) < 0 := by linarith
    rw [e', a, neg_neg, _root_.sign_neg b, _root_.sign_pos p]
    decide

theorem ex_hyp {h : ℝ} (hh : 0 < h) (N : ℕ) (hd : ℝ → ℝ) :
    SwHyp 1 0 1 hd (exGeo h) (exRunW h N) := by
  refine ⟨fun p _ => ?_, fun w w0 _ M _ _ k _ p _ => ?_, fun w _ _ M _ _ k _ q _ _ => ?_,
    fun w _ _ M _ _ k _ => ?_⟩
  · have a : (readers (exGeo h) p).card ≤ (exGeo h).Qs.card := by
      classical
      unfold readers
      exact Finset.card_filter_le _ _
    exact a.trans (le_of_eq (Finset.card_singleton ()))
  · show |(-1:ℝ) ^ k * h ^ 4 - 0| ≤ 1 * (w + 1) * h ^ 4
    have p4 : 0 ≤ h ^ 4 := pow_nonneg hh.le 4
    have e : |(-1:ℝ) ^ k * h ^ 4 - 0| = h ^ 4 := by
      rw [sub_zero, abs_mul, abs_neg_one_pow, one_mul, abs_of_nonneg p4]
    have t : 0 ≤ w * h ^ 4 := mul_nonneg w0 p4
    rw [e]
    linarith
  · exact Or.inl ⟨(), Finset.mem_singleton_self (), trivial, ex_sign hh k⟩
  · show (∅ : Finset Unit).card ≤ 0
    exact le_of_eq Finset.card_empty

theorem ex_E2 {h : ℝ} {N : ℕ} (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) (hE : ℝ → ℝ) :
    E2 3 hE ({()} : Finset Unit) (fun _ _ => (0:ℝ)) N h := by
  intro w _ _
  have h2 : 0 < h ^ 2 := pow_pos hh 2
  have t : (badSet ({()} : Finset Unit) (fun _ _ => (0:ℝ)) (2 * N) w h).card ≤ 2 * N + 1 := by
    classical
    unfold badSet
    refine (Finset.card_filter_le _ _).trans (le_of_eq ?_)
    rw [Finset.card_product, Finset.card_singleton, Finset.card_range, one_mul]
  have t' : ((badSet ({()} : Finset Unit) (fun _ _ => (0:ℝ)) (2 * N) w h).card : ℝ)
      ≤ 2 * (N:ℝ) + 1 := by exact_mod_cast t
  have a : (N:ℝ) ≤ h ^ (-(2:ℝ)) := by
    rw [rpow_neg_two hh, ← one_div, le_div_iff₀ h2]; exact hN
  have b : (1:ℝ) ≤ h ^ (-(2:ℝ)) := by
    rw [rpow_neg_two hh, ← one_div, le_div_iff₀ h2, one_mul]; exact pow_le_one₀ hh.le h1
  linarith

/-- 例の表は半歩ごとに替わる：`L ≤`（替わった数）。 -/
theorem ex_sw_card (h : ℝ) (L : ℕ) : L ≤ (swSet (exGeo h) L).card := by
  classical
  have sub : (Finset.range L).image (fun k => ((), k)) ⊆ swSet (exGeo h) L := by
    intro x hx
    obtain ⟨k, hk, rfl⟩ := Finset.mem_image.mp hx
    have ne : (exGeo h).tab () k ≠ (exGeo h).tab () (k + 1) := by
      show k ≠ k + 1
      omega
    exact mem_swSet.mpr ⟨⟨Finset.mem_singleton_self (), Finset.mem_range.mp hk⟩, ne⟩
  have inj : Function.Injective (fun k : ℕ => ((), k)) := fun a b e => congrArg Prod.snd e
  have t := Finset.card_le_card sub
  rwa [Finset.card_image_of_injective _ inj, Finset.card_range] at t

/-- 例の行は、`M` 以上のどの数でも成る（`exW_rows` と `mono`）。 -/
theorem ex_rows {h : ℝ} {N : ℕ} (hh : 0 < h) (h1 : h ≤ 1) (hN : (N:ℝ) * h ^ 2 ≤ 1) {M : ℕ}
    (hM : M ≤ N) {ν : ℝ} (hν : (M:ℝ) ≤ ν) :
    CoreRows exConstsW ((exRunW h N).upto M ν) ∧
      SwRow exConstsW ⟨0, 0, 0, 0⟩ ((exRunW h N).upto M ν) := by
  have hc : exConstsW.Valid := { exConsts_valid (p := 4) (by norm_num) with B := zero_le_one }
  obtain ⟨H, S⟩ := exW_rows hh h1 hN hM
  have X0 : 0 ≤ ((exRunW h N).upto M (M:ℝ)).X exConstsW.p := by
    obtain ⟨B, cN, H'⟩ := H
    exact X_nonneg (c := { exConstsW with B := B, cN := cN }) H'
  exact ⟨CoreRows.mono hc H hν, S.mono ⟨le_rfl, le_rfl, le_rfl, le_rfl⟩ hh X0 hν⟩

/-- **空でない事**：どの `h₀ > 0`・どの線 `hd`・`hE` にも、`convergence_of_E2` の走りごとの仮定を全部満たし、
悪い（角・半歩）の数・替わった実の数・誤差が、どれも 0 でない走りが在る。 -/
theorem nonvacuous (h0 : ℝ) (h0p : 0 < h0) (hd hE : ℝ → ℝ) :
    ∃ (R : Run ℝ) (g : Geo Unit Unit ℕ), 0 < R.h ∧ R.h ≤ h0 ∧
      (∀ M ≤ R.N, CoreRows exConstsW (R.upto M (swCount g M)) ∧
        SwRow exConstsW ⟨0, 0, 0, 0⟩ (R.upto M (swCount g M))) ∧
      SwHyp 1 0 1 hd g R ∧ E2 3 hE g.S g.d R.N R.h ∧
      InWin 4 hd R (fun M => ∑ n ∈ Finset.range M, R.b n ≤ exConstsW.B) ∧
      R.R ≤ 0 * R.h ^ 4 ∧
      (∀ w, 0 < w → 0 < (badSet g.S g.d (2 * R.N) w R.h).card) ∧
      0 < swCount g R.N ∧ ∀ n, 0 < R.Ed n := by
  obtain ⟨h, hh⟩ : ∃ h, h = min h0 1 := ⟨_, rfl⟩
  have hpos : 0 < h := by rw [hh]; exact lt_min h0p one_pos
  have h1 : h ≤ 1 := by rw [hh]; exact min_le_right _ _
  have h2 : 0 < h ^ 2 := pow_pos hpos 2
  have Np : 0 < ⌊1 / h ^ 2⌋₊ :=
    Nat.floor_pos.mpr (by rw [le_div_iff₀ h2]; linarith [pow_le_one₀ (n := 2) hpos.le h1])
  have fl : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) ≤ 1 / h ^ 2 := Nat.floor_le (div_nonneg zero_le_one h2.le)
  have hN : ((⌊1 / h ^ 2⌋₊ : ℕ) : ℝ) * h ^ 2 ≤ 1 := by rwa [← le_div_iff₀ h2]
  obtain ⟨N, eN⟩ : ∃ N : ℕ, N = ⌊1 / h ^ 2⌋₊ := ⟨_, rfl⟩
  rw [← eN] at Np hN
  have cM : ∀ M : ℕ, (M:ℝ) ≤ swCount (exGeo h) M := by
    intro M
    have a : M ≤ (swSet (exGeo h) (2 * M)).card :=
      le_trans (by omega : M ≤ 2 * M) (ex_sw_card h (2 * M))
    show (M:ℝ) ≤ ((swSet (exGeo h) (2 * M)).card : ℝ)
    exact_mod_cast a
  refine ⟨exRunW h N, exGeo h, hpos, by rw [hh]; exact min_le_left _ _,
    fun M hM => ex_rows hpos h1 hN hM (cM M), ex_hyp hpos N hd, ex_E2 hpos h1 hN hE,
    fun _ _ M hM _ => ?_, ?_, fun w hw => ?_, ?_, fun n => ?_⟩
  · show ∑ _n ∈ Finset.range M, h ^ 2 ≤ 1
    rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
    exact (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hM) h2.le).trans hN
  · show (0:ℝ) ≤ 0 * h ^ 4
    rw [zero_mul]
  · have b : Bad (exGeo h).d (2 * N) w h () 0 := by
      refine Or.inl ?_
      show |(0:ℝ)| ≤ w * h ^ 4
      rw [abs_zero]
      exact mul_nonneg hw.le (pow_nonneg hpos.le 4)
    exact Finset.card_pos.mpr
      ⟨((), 0), mem_badSet.mpr ⟨⟨Finset.mem_singleton_self (), Nat.succ_pos _⟩, b⟩⟩
  · exact lt_of_lt_of_le (Nat.cast_pos.mpr Np) (cM N)
  · show 0 < (exRun h 4 N).Ed n
    rw [ex_Ed hpos h1]
    exact ex_Y_pos hpos h1 n

end Example

end CrestFormal.SwitchCount

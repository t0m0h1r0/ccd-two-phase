副：V-885-daihon
枝：v/885-daihon
先に見た物：自分の `885_daihon.md`（前の仕事）、187 の今の字（枝 `t/885-naoshi4`、`ab5f6609ba79c5a8a82790869786e8112ebd77cf`）の 2.0・2.1・5.1・5.2 節の求積の行、186 の補題 (B)・(S5)、#145 8103170482。**【仮 14】の前の 1 人の答え（187 の「(14) の訳」）は、前の仕事で読んで目に入っていた。** だから 3 節の導きは、独立の 2 人目とは言い切れない（道は同じで、足りない分を足した）。
**済んだ所・次の所：全部済み。次の所は無い。**

読んだ版：台本は main `c9ca841b6f2bab62ccd823bdf5ae1752de73013f` の `crest/step/`（この枝の `crest/step/` と 1 字も違わない）。仮定の字は上の `ab5f6609…`（main の 187 には、まだ仮定の表が無い）。

**結論**
1. **【仮 12】：字を直せば成る。** K\* の行の左辺・長さ・長さの勾配は、半区間ごとに Gauss 25 点で、仮定の 8 点より強い。直すのは、掛かる範囲（面積と Θ の平均は別の則）と、行の右辺・跳びの積率の点の数（28 点）を書く事だけ。
2. **【仮 14】：字を直せば成る。** 結びを満たす離散の場なら成る（紙。照らしは格子 24・36 の 1 歩）。**「帯の直しの場」を、結びを満たさない場も含むと読むと成らない**（反例と照らしが在る）。
3. **【仮 15】の線：成る（確定にしてよい）。** 台本の字と同じ。掛かるのは停止の線の版の走りだけ。

**自分で確かめた所**：下に名を挙げた台本の行、次数の数え、3 節の導き、照らし。**読んだだけの所**：この 3 つの仮定を使う側の証明（補題 A・K・【出 6】）、186 の補題 (B)。走りの記録・未開封の値は開いていない。

## 1. 答えの表
| 仮定 | 答え | 前の字 → 今の字 |
| --- | --- | --- |
| 【仮 12】 | **字を直せば成る** | 「曲線の節点・半節点で分けた半区間ごとに Gauss 8 点以上」 → 「**K\* の行 (ア)(イ)(ウ) の左辺・長さ・長さの離散の勾配は**、曲線の節点・半節点で分けた半区間ごとに Gauss 8 点以上（台本は 25 点）。**行 (ア)(イ) の右辺と跳びの積率は、さらに格子の線との交点でも分けた片ごとに Gauss 28 点以上**（被積分は 54 次）」。成るかの欄：「台本は見ていない」 → 「台本で見た（`t4.py` 7・20〜23・30〜46 行、`r2space.py` 194〜202 行）」 |
| 【仮 14】 | **字を直せば成る** | 「v・w は結びを満たす場か、幅 `O(h)` の帯の直しの場」 → 「v・w は、**その歩の新しい配置（段なら予測の曲線、終わりなら `c₁`）の、結びを満たす離散の場**（帯の直しの場も、186 の補題 (B) の離散の場で、結びを満たす物だけ）。**∫ は新しい配置の相の上、T は旧い配置のタイル**」。成るかの欄：「台本は見ていない」 → 「台本で見た。成る〔紙。`τ\|y\| + sup\|e_n\| < h` の下〕」 |
| 【仮 15】の線 | **成る**（字はそのまま） | 成るかの欄に「停止の線の版の走りだけ。前の固定の線の台本 `setups/ta.py` で流した 1 本は当たらない」を足すとよい |

## 2. 【仮 12】：弧長の求積
| # | 所 | 台本の行 | 切り方と則 | 被積分の次数 | 則の厳密な次数 | 合うか |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 行 (ア) の左辺 `∮φ̃_mφ̃_kN` | `t4.py` 41 行。点は 20〜23・31 行（`nodes(Nc, ng)`、`NG = 25`：7 行） | 節点・半節点で分けた半区間ごとに 25 点 | 5 + 5 + 4 = **14**（証明が要る次数） | 49（要るのは 8 点の 15） | 成る |
| 2 | 行 (イ) の左辺 `∮φ̃_kX′` | 同 42 行 | 同 | 9 | 49 | 成る |
| 3 | 行 (ウ) `∮(μ_m − μ_{m+1})X′φ̃′_k` | 同 37・43 行 | 同（μ は半節点で折れるので、半分に切る事が要る） | 5 + 4 + 4 = 13 | 49 | 成る |
| 4 | 長さ `Σ_qW_q‖X′‖` | `r2step.py` 38 行、`t4.py` 32〜33 行 | 同 | 多項式でない（`‖X′‖`。片の中で解析的） | — | 25 点。186 の (S5) の「5 点以上」も満たす |
| 5 | 長さの離散の勾配 ḡ | `r3r_d.py` 41・43〜44 行（点は `c₀` の `Op`） | 同 | 多項式でない | — | 25 点。4 と同じ点・同じ重みなので、割線の等式は厳密 |
| 6 | 面積の勾配 `n_m`、面積の Newton の傾き | `fastpy.py` 32〜37 行（`r2move.py` 173 行から） | 同 | 5 + 4 = 9 | 49 | 厳密 |
| 7 | **面積 `A(c)`** | `curve.py` 24〜29 行（`npt = 8`） | **節点の 1 区間ごとに 8 点（半分に切らない）** | 5 + 4 = 9 | 15 | 厳密。**ただし「半区間ごとに 8 点」の字には合わない** |
| 8 | 行 (ア)(イ) の右辺 `∮φ̃_m{v}_w·N`、`∮{v}_w·X′` | `r3o2.py` 14 行、点は `r2space.py` 194〜202 行・144 行（`nq_curve = 28`） | 節点・半節点・**格子の線との交点**で分けた片ごとに 28 点 | 5·(5 + 4) + 4 + 5 = **54** | 55 | 厳密。補題 K の (K4) は右辺を「場 v の厳密な積分」と読むので、この行が要る |
| 9 | 跳びの積率（拘束の行） | `r2space.py` 212〜218 行 | 8 と同じ点 | 54 | 55 | 厳密 |
| 10 | 面積の直しの向き d の `M_Γ = ∮φ̃φ̃‖X′‖` と `∇A` | `r3o2.py` 15〜17 行 | 8 と同じ点 | 前は多項式でない、後ろは 9 | — | 28 点以上 |
| 11 | Θ の隙間の平均・流れ関数 E | `theta.py` 30 行 | **Gauss でない**：1 区間に 64 個の等間隔の標本の等しい重み（台形則）と FFT | — | — | 【仮 12】の外。【仮 15】と 5.1 節の「標本の平均」が受ける |
| 12 | 厳密な界面の上の荷重 | `r3o2.py` 21〜28 行 | 1024 の標本の区間と格子の線で分けた片ごとに 6 点 | — | — | 【仮 12】の外（曲線の節点の区間でない）。【仮 9】の求積の残り |
| 13 | 節点の置き直し | 台本に無い | — | — | — | 節点を後から並べ直す操作は無い（探した所：1 歩の台本 `r3r_d.py` 32〜57 行の全部）。間隔は行 (ウ) で保つだけ |

- 照らし（格子 24・36、始めの曲線・3 つ山にゆがめた曲線・係数を乱数でゆらした曲線。40 点と比べる）：左辺 3 組と長さは、8 点・25 点とも `2e-15` 以下。5 点では (ア)(ウ) が `1e-10` 前後、4 点では `1e-8` 前後残る（対照）。**7 点でも丸めに隠れる**：14 次の頭の係数が小さいため。8 点は「厳密」と書くための数で、台本の 25 点には効かない。面積は 5 点・8 点で `2e-16`、4 点で `2e-13`〜`4e-10`。
- 28 点（行 8・9）は、55 次に対して 54 次で、余りが 1 次しか無い。点を減らすと「厳密」の字は使えない。

## 3. 【仮 14】：運んだ点の和
### 3.1 紙の導き（1 人。目に入っていた道と同じで、④が足した分）
相 α を 1 つ止める。旧い配置のタイル T（セル × 旧い相）の点 `x_q`・重み `w_q`、写し Φ（段は `y_n` の半歩、終わりは `Θ∘`（`y_m` の全歩））。v・w は、新しい配置の、結びを満たす離散の場。
1. **場の上界**：格子の線は配置で替わらないので、v はどの配置でもセルごとに同じ格子の多項式。切れたセルと、相の外側へ 1 セルの所の係数は、結びで近くの満ちたセルから決まる。だから `sup_{T の近く}|v| ≤ Ch⁻¹‖v‖_{T の近く}`、`sup|∇v| ≤ Ch⁻²‖v‖_{T の近く}`（近く＝定数個のセルの、新しい相の中）。**結びが要るのはここ。**
2. **則**（台本 `r3g.py` 36〜59 行）：切れていないセルは 12×12 点で、`v·w` は 1 方向 10 次以下なので厳密。切れたセルは、向きを `min|x′| < min|y′|` で選ぶので、曲線は傾き `1 + Ch` 以下のグラフで、外側の区間は交点・節点・極値で切れている。弦に替えると厳密（合わせて 21 次以下、24 点は 47 次）で、弧と弦の差は幅 `Cκh²` なので、残りは `Cκh³·sup|v|sup|w| ≤ Cκh‖v‖‖w‖`。重みは正の積。
3. **運び**：`|Φ − id| ≤ τ sup|y| + C sup|e_n| ≤ Cτ`。v は相の中で連続で区分的に滑らかなので、差は `Cτ·h²·sup|∇(v·w)| ≤ C(τ/h)‖v‖‖w‖`。重みは替えないので、足す物は無い。
4. **積分の領域の違い**（目に入っていた訳には無い分）：2・3 は旧い相のタイルの上の積分との差。仮定の ∫ は新しい相の上なので、2 本の曲線の間の帯（幅 `Cτ`、セルの中の長さ `Ch`）の `Cτh·sup|v|sup|w| ≤ C(τ/h)‖v‖‖w‖` が足される。**冪は同じ。**
5. 足して `C(h + τ/h)`。近くの重なりは定数回。密度は相ごとなので比は入らない。∎

一番簡単な例：`v = w` ＝定数で、曲線が動かない時は両辺が面積で差 0。平らな界面が法線に `δ` 動く時、差は帯の面積 `δh`、割る物は `h²` の定数倍で、`δ/h ≤ Cτ/h`：4 の冪と合う。

- **C が依る物**：`sup|y_n|`・`sup|y_m|`（187 の【出 7】の窓で有界）、`κ`、結びの延長の重み（大きい）、`W`（Θ の分）。
- **成る範囲**：点が 1 セルより先へ動かない事 `τ sup|y| + sup|e_n| < h`（台本の広げ `PAD = 1`：`r2space.py` 152 行）。基の設定 `τ = 1.8h²`・`|u| ≤ 1` では、動きは `1.8h` セルなので `h < .5`。照らしの 1 歩で、最大の動きは格子 24 で 0.075 セル、36 で 0.050 セル。結びの内の塊が取れる事（`h ≤ h₀`）も要る。取れなければ台本は止まる（`r2space.py` 291 行）。
- **自由度の無いセルに落ちる点**：台本は値を 0 と読んで印を付け（`r3g.py` 30 行、走る版は `fastA.py` 20〜23・63〜64 行）、その重みの和 `bad_w` が 0 でなければ走りを止める（`r3r_d.py` 35・56 行、`ts.py` 29 行）。だから終わりまで走った列では「点は場の在るセルに落ちる」が毎歩成る。

### 3.2 成らない読み（反例）
結びを満たさない離散の場まで許すと、比は `h → 0` で 1 のまま。例：平らな界面が `y = kh` から `δ`（`0 < δ` ≪ h）だけ上がり、下の相が新しい薄いセルの切れ端 `(kh, kh + δ)` を持つ。その切れ端のセルから上にしか台が無い節点（結びなら外の節点）1 つだけの場 v は、下の相では切れ端の上だけで 0 でない。旧いタイルの一番上の点は、線から `ch`（c は則で決まる数。24 点で約 .0024）下なので、`δ < ch` なら切れ端に入る点は無い。`⟨v, v⟩_点 = 0`、`∫|v|² > 0` で、`|差| = ‖v‖²`。`δ = O(τ) = O(h²)` なので、h を小さくしても比は 1。
照らしの対照（結びを外した空間）でも、最大の比は格子 24 で 1.00、36 で 1.06。

186 の補題 (B) の帯の場は「離散の場」で「結びの空間」を条件に持つので、正しい読みでは当たらない。**だから直すのは字だけ。** ただし、滑らかで離散でない場（3.2 節の勾配の分 `g = −2τ²∇π̂/ρ`、連続の切り落としを掛けた場）を【出 6】の g に入れて使う行が在れば、【仮 14】でなく補題 Q の形（`Ch‖v‖(‖g‖ + ‖∇g‖ + h‖D²g‖)`）で読む事になる。5.2 節の全部の使い方は追っていない（言えない）。

### 3.3 照らし（格子 24・36、基の設定の始めの空間と 1 歩。1 コア・どれも 25 秒以内）
比 ＝ 旧いタイル K ごとの `sup|Σ_{q∈K}w_q(v·w)(Φx_q) − ∫_{K∩新しい相}v·w| ÷ (‖v‖‖w‖)`。割る物は K から 7 セルの内の新しい相の L²。界面の 1 セル内は全部のタイル、離れた所は 7 つに 1 つ。

| 配置 | 格子 | `h + τ/h` | 切れたセルの最大（L・H） | 切れたセルの中央の値（L・H） | 離れたセルの最大（L・H） | 最大 ÷ `(h + τ/h)` | 相の全体の比 − 1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 始め（写し無し。則を 20/32 点と比べる） | 24 | .117 | 1.0e-13・7.4e-14 | 3.9e-14・1.3e-14 | 6.6e-15・3.1e-14 | 0 | 2.5e-13 以下 |
| 同 | 36 | .078 | 1.9e-13・5.6e-14 | 3.0e-14・1.4e-14 | 1.2e-14・1.2e-14 | 0 | 2.8e-13 以下 |
| 段（半歩） | 24 | .117 | .185・.098 | .042・.032 | .021・.018 | 1.6 | −2.4e-3〜3.1e-3 |
| 同 | 36 | .078 | .143・.065 | .023・.023 | .012・.013 | 1.8 | −7.1e-4〜8.7e-4 |
| 終わり（全歩と Θ） | 24 | .117 | .318・.167 | .084・.063 | .041・.035 | 2.7 | −8.4e-5〜6.0e-5 |
| 同 | 36 | .078 | .283・.135 | .045・.044 | .024・.026 | 3.6 | −1.4e-4〜1.9e-4 |
| 対照：結びを外す（段） | 24・36 | — | 1.00・.46／1.06・1.00 | — | — | 8.6・13.6 | — |

- 則の分（`Cκh`）は、この格子では丸めの大きさ。効くのは運びと帯の `τ/h` だけ。
- 離れたセルの最大と中央の値は、`h + τ/h` の比 .67 と同じくらい小さくなる（.54〜.73 倍）。**切れたセルの最大は、2 つの格子で `h + τ/h` ほどには下がらない（.66〜.89 倍）**：最大は切れ方 1 つで決まる。2 つの格子・1 歩なので、定数の上の限りは数では言えない（紙の側で言う）。
- 近くの広さを 5・9 セルに替えても、切り捨てる線を `1e-13` に替えても、格子 24 の段の最大は 1.86e-1・1.85e-1・1.85e-1 で動かない。
- 相の全体の比は、タイルごとの比よりずっと小さい（写しが面積を保つので打ち消す）。**ただし終わりの比は、格子 24 → 36 で小さくなっていない。** 【仮 11】の `Σε_n ≤ C` に要るのは 1 歩 `Cτ` で、1 歩めの値 × 歩の数は .002・.010。2 点・1 歩めだけなので、次数は何も言わない。
- 前の仕事の「継ぎ目の記録 `seam` は近い別の量」について：則が丸めまで厳密なので、作り直した点（12・24）と空間の自分の点（8・16）の違いは効かない。上の終わりの行と `seam` は同じ数（格子 24 で −7.2e-5〜5.9e-5、36 で −1.4e-4〜1.9e-4。空間が Z か結びの空間かの差だけ）。**`seam` で読んでよい。**

## 4. 【仮 15】の止める線
| 字の部分 | 台本の行（停止の線の版） | 台本の行（main の既定の口 `version.py` の `tau_h4`） | 同じか |
| --- | --- | --- | --- |
| 何の量：標本の上の隙間、平均を引く前、絶対値の最大 | `theta.py` 45 行 `e = offset(G, c); rec.append(float(np.abs(e).max()))`。平均は 30 行（`one` の中）でだけ引く | 同じ `theta.py` | 同 |
| いくつ：`.01·τh⁴/(2√(2πR₀))` | `setups/stop_tau_h4/stop.py` 6〜8 行 `CQ*u()/(math.sqrt(2*math.pi*T3.a)*2 …)`、`u() = D.TAU/D.N**4`、`CQ` の既定 `.01`。`T3.a = .26` は `ts.py` 8 行（始めの円の半径） | `stop_lines.py` 11〜14 行 | 同 |
| 線以下なら止まる | `theta.py` 46 行 `if rec[-1] <= tol or it == nmax: break`、`stop.py` 30 行 `tol = t` | `stop_lines.py` 35 行 | 同 |
| 写しは多くて 6 回 | `stop.py` 30 行 `nmax = 6`。`theta.py` 44 行 `for it in range(nmax + 1)`：測りは多くて 7 回、写しは 6 回 | 同 35 行 `nmax=6` | 同 |
| 届かなければ走りが止まる | `stop.py` 30・11 行 `note("theta", …, bool(o[1][-1] <= t …))` → `raise RuntimeError` | `stop_lines.py` 35・16 行 → `raise NotReached` | 同 |
| 相ごと・歩ごと | `r3r_d.py` 55〜56 行（相の繰り返しの中で `fit_theta`） | 同 | 同 |

- 照らし：1 歩めの写しの回数は、格子 24 で 2 回、36 で 1 回。
- 限り：`CQ` と `DEEP` は環境変数で替わる（既定では上の字。起動の門 `envgate.py` を通せば、残っている時は止まる）。前の固定の線の台本 `setups/ta.py` は `1e-12`・3 回・届かなくても止まらない（`theta.py` 41 行の既定）ので、この字は当たらない。

## 5. 言えない事
- 3 節の導きの、独立の 2 人目（前の 1 人の訳が目に入っていた）。
- 【仮 14】の C の値と、どの h から使えるか（`h ≤ h₀` の文のまま）。後の歩・ほかの置き方での比の最大。
- 補題 A・【出 6】の使い方の全部が、直した字の場に収まる事（3.2 節の終わり）。
- 走りの始めから終わりまで、線に届いた事（記録は開いていない）。

<details><summary>照らしの台本</summary>

設定：`env.sh theoremA 24 1`（36 も）、`CREST_STEP=sparse`、停止の線は既定の `tau_h4`。

【仮 12】
```python
"""【仮 12】：左辺 (ア)(イ)(ウ)・長さ・面積・面積の勾配の、点の数を替えた差（40 点が基準）。格子 24・36、始めの曲線とゆがめた曲線。"""
import numpy as np, r2move as RM, t4, fastpy; from curve import area_quad
t4.R0=.26; rel=lambda a,b: float(np.abs(a-b).max()/np.abs(b).max())
for N in (24,36):
    NC=2*N//3; c0=np.asarray(RM.make_c(NC,(.0473*N,.0119*N),N)); rng=np.random.default_rng(1)
    for nm,c in (("start",c0),("bent",c0+.02*np.exp(3j*np.arange(NC)*2*np.pi/NC+.4j)),("rough",c0+.01*(rng.standard_normal(NC)+1j*rng.standard_normal(NC)))):
        b=t4.Op(c,40); print(N,nm,{q:dict(a="%.0e"%rel(o.Rn,b.Rn),i="%.0e"%rel(o.Rm,b.Rm),u="%.0e"%rel(o.G,b.G),length="%.0e"%abs((o.W*o.sp).sum()/(b.W*b.sp).sum()-1)) for q in (4,5,7,8,25) for o in (t4.Op(c,q),)},"area per whole interval",{q:"%.0e"%abs(area_quad(c,q)/area_quad(c,20)-1) for q in (4,5,8)})
```
1 歩を流して、曲線と運んだ点だけを残す
```python
"""基の設定の始めの 1 歩を流し、曲線 3 本・運んだ点・重みだけを残す（誤差の値は出さない）。"""
import sys, os, numpy as np, version, t4, resource
T=version.load(); D,RM,G,T3=T.D,T.RM,T.G,T.D.T3; from curve import area_quad
N,NC=D.N,D.NC; R=.26; CTR=np.array([.5473,.5119]); TE=.075; M={24:24,36:54}[N]
D.a=D.a_=T3.a=t4.R0=R; D.CTR=CTR; D.T=TE; D.TAU=TE/M; D.setup(); TAU=D.TAU; assert abs(TAU*N*N-1.8)<1e-12 and T3.NGQ==12 and T3.R.Space.PAD==1
c0=np.asarray(RM.make_c(NC,(CTR-.5)*N,N)); z0=CTR[0]+1j*CTR[1]+R*np.exp(2j*np.pi*np.arange(1024)/1024); A0=area_quad(c0)
P=RM.space(c0); S,Z=P["S"],P["Z"]; q=G.Pts(c0,[(0,0)]); B=q.B(S,(0,0)); tg={p:np.concatenate(D.uref(q.p[p][0],q.p[p][1],0.)) for p in q.p}; ga=q.gram(B); ga=ga.toarray() if hasattr(ga,"toarray") else ga
y,_=G.solve(Z.T @ ga @ Z,Z,lambda y:q.load(B,{p:tg[p]-B[p] @ y for p in B}),np.zeros(S.ndof),5); del q,B
D.ZEX.update(z=z0,t=0.); D.STAGE.update(t=.5*TAU,z=z0,save=f"stage{N}.npz"); HALF={}; f0=T3.flow
def flow(S_,ph,y_,x,z,tau):
    o=f0(S_,ph,y_,x,z,tau)
    if abs(tau-TAU/2)<1e-15 and ph not in HALF: HALF[ph]=(o[0],o[1])
    return o
T3.flow=flow; P1,y1,inf=T3.step(P,y,A0,0.); p0=G.points(c0,[(0,0)],T3.NGQ); assert inf["bad_w"]==0
o=dict(c0=c0,c1=P1["c"],tau=TAU)
for ph in "LH":
    x,z,w=p0[ph]; o.update({f"x{ph}":x,f"z{ph}":z,f"w{ph}":w,f"hx{ph}":HALF[ph][0],f"hz{ph}":HALF[ph][1],f"fx{ph}":T3.CARRIED[ph][0],f"fz{ph}":T3.CARRIED[ph][1]}); print(ph,len(x),"max move half/full in cells %.3f %.3f"%tuple(np.hypot(a-x,b-z).max()*N for a,b in ((o["hx"+ph],o["hz"+ph]),(o["fx"+ph],o["fz"+ph]))),"min w/h^2 %.1e"%(w.min()*N*N))
np.savez(f"pts{N}.npz",**o); print("bad_w",inf["bad_w"],"seam",inf["seam"],"stop",{k:"%.1e"%v for k,v in inf["stop"].items()},"theta calls",{p:len(inf["theta"][p])-1 for p in "LH"},"GB %.2f"%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))
```
【仮 14】の比
```python
"""【仮 14】の比：旧いタイル K ごとに E_K(v,w) = Σ_{q∈K} w_q (v·w)(Φx_q) − ∫_{K∩新しい相} v·w。結びを満たす場の上の sup |E_K| ÷ (‖v‖‖w‖ を K から 7 セルの内の新しい相で取った物)。
使い方：cellratio.py N 配置(start|half|end) [raw]。start は写し無しで、点の則を 20/32 点の則と比べる。raw ＝結びを外した対照（界面の 1 セル内だけ）"""
import sys, os, numpy as np, scipy.linalg as sl, time
import fastA, r2space as R, r3g as G, r2move as RM
N=int(sys.argv[1]); cf=sys.argv[2]; raw="raw" in sys.argv; t0=time.time(); R.Space.PAD=1; G.points.__defaults__=(6,24)
d=np.load(f"pts{N}.npz"); h=1/N; tau=float(d["tau"]); c=dict(start=d["c0"],end=d["c1"]).get(cf); c=np.load(f"stage{N}.npz")["cm"] if c is None else c
S=R.Space(c,N,{"L":.01,"H":.01}); E,_=R.build_ext(S,1); ref=G.points(c,[(0,0)],*((20,32) if cf=="start" else (12,24))); pre=dict(start="",half="h",end="f")[cf]; r=int(os.environ.get("RAD",7)); CUT=float(os.environ.get("CUTE",1e-11))
def grams(ph,xo,zo,x,z,w):
    key=(np.floor(xo*N).astype(int)%N)*N+np.floor(zo*N).astype(int)%N; o=np.argsort(key,kind="stable"); k=key[o]; b=np.r_[0,np.nonzero(np.diff(k))[0]+1,len(k)]; u,v,cols,bad=G.ev(S,ph,x[o],z[o]); assert not bad.any(); u,v,cols=u[:,:36],v[:,:36],cols[:,:36]-S.off[ph]; w=w[o]; out={}
    for a,e in zip(b[:-1],b[1:]):
        n=np.unique(cols[a:e]); M=np.zeros((len(n),len(n)))
        s=cols[a:e,0]*10**6+cols[a:e,35]
        for g in np.unique(s): m=np.nonzero(s==g)[0]+a; j=np.searchsorted(n,cols[m[0]]); M[np.ix_(j,j)]+=(u[m]*w[m,None]).T @ u[m]+(v[m]*w[m,None]).T @ v[m]
        out[int(k[a])]=(n,M)
    return out
res={}
for ph in "LH":
    x,z,w=d["x"+ph],d["z"+ph],d["w"+ph]; old=grams(ph,x,z,d[pre+"x"+ph],d[pre+"z"+ph],w); new=grams(ph,*ref[ph][:2],*ref[ph]); nd=len(S.nodes[ph]); Rr=E[S.off[ph]:S.off[ph]+nd]; ic=np.nonzero(np.abs(Rr).sum(0))[0]; Rr=np.eye(nd) if raw else Rr[:,ic]
    cut={a*N+b for a,b in S.cut}; near=lambda K,q:any(((K//N+a)%N)*N+(K%N+b)%N in cut for a in range(-q,q+1) for b in range(-q,q+1)); L=[]
    for K in sorted(set(old)|set(new)):
        nr=near(K,1)
        if not nr and (raw or K%7): continue
        P=[((K//N+a)%N)*N+(K%N+b)%N for a in range(-r,r+1) for b in range(-r,r+1)]; P=[p for p in P if p in new]; nn=np.unique(np.concatenate([new[p][0] for p in P]+([old[K][0]] if K in old else []))); M=np.zeros((len(nn),)*2)
        for p in P: j=np.searchsorted(nn,new[p][0]); M[np.ix_(j,j)]+=new[p][1]
        D=np.zeros_like(M)
        if K in old: j=np.searchsorted(nn,old[K][0]); D[np.ix_(j,j)]+=old[K][1]
        if K in new: j=np.searchsorted(nn,new[K][0]); D[np.ix_(j,j)]-=new[K][1]
        Rl=Rr[nn]; col=np.nonzero(np.abs(Rl).sum(0))[0]; Rl=Rl[:,col]; M=Rl.T @ M @ Rl; D=Rl.T @ D @ Rl; s=1/np.sqrt(np.maximum(np.diag(M),1e-300)); ok=np.diag(M)>0; lost=float(np.abs(D[~ok]).max()) if (~ok).any() else 0.
        M,D,s=M[np.ix_(ok,ok)],D[np.ix_(ok,ok)],s[ok]; M=s[:,None]*M*s; D=s[:,None]*D*s; e,V=np.linalg.eigh(M); keep=e>CUT*e[-1]; V=V[:,keep]/np.sqrt(e[keep]); q=np.linalg.eigvalsh(V.T @ D @ V); L.append((float(np.abs(q).max()),K in cut,nr,int((~keep).sum()),float(e[keep][0]/e[-1]),lost,K))
    A=np.array([l[:6] for l in L]); c_=A[:,1]>0; f=A[:,2]==0; res[ph]=(A[c_,0].max(),A[~c_&~f,0].max(initial=0),A[f,0].max(initial=0)); print(ph,"tiles",len(A),"dropped dirs max",int(A[:,3].max()),"min kept eig %.0e lost %.0e"%(A[:,4].min(),A[:,5].max()),"| sup ratio: cut %.3e next %.3e far %.3e"%res[ph],"| median cut %.3e"%np.median(A[c_,0]))
    if not raw:
        T=np.zeros((2,nd,nd))
        for i,Q in enumerate((old,new)):
            for n,M in Q.values(): T[i][np.ix_(n,n)]+=M
        Mn=Rr.T @ T[1] @ Rr; Dg=Rr.T @ (T[0]-T[1]) @ Rr; s=1/np.sqrt(np.diag(Mn)); e,V=np.linalg.eigh(s[:,None]*Mn*s); keep=e>CUT*e[-1]; V=V[:,keep]/np.sqrt(e[keep]); q=np.linalg.eigvalsh(V.T @ (s[:,None]*Dg*s) @ V); print("   whole phase: ratio-1 in [%.2e, %.2e]"%(q[0],q[-1]))
u=h+tau/h; print(f"N={N} {cf} h+tau/h={u:.4f}; max ratio/(h+tau/h) = {max(max(v) for v in res.values())/u:.2f}; {time.time()-t0:.0f}s")
```
</details>

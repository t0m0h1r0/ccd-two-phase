副：V-885-hodai
枝：v/885-hodai
先に見た物：187 の 1・2 節、補題 K・L・N・θ の文と証明の行（引く前に必要な定め）、足した 3 つの補題の**文だけ**、3 つの補題の名が出る行の頭の 110 字（grep。使う所の一覧）、記憶の一覧の 1 行の見出し（「[θ″] ≍ H⁵」「落ちは性質 → 補題の表で見る」）。3 つの補題の証明は、1 節を commit `f429d5ca3bdf20001c06d7a991cf9928ae327326` で固定した後に開いた。その後に見た物：書き手の `885_naoshi.md` の補題の行と「特に見る所」、枝 v/885-toshi-ushiro の 69a35e83 の結果、190 の 5・7・8 節。

読んだ版：`d7ccf4f30be22aad62d4fad6cb0cd05cb143438e`（差は `ec48fe34ad128cd237058b61eef2ffbce829f1aa` から）

# 187 に足した補題 ω・N⁺・Δ の確かめ

## 結論
1. **補題 N⁺：成る。補題 Δ：成る。補題 ω：成る**（ただし (ω2) の後ろの文が使う `τ ≤ c₂h²` と `h^{−2}𝓔 ≤ 1` が、補題の仮定の行に無い。使う所の定理 P・A・A′・B はどちらも持つ）。
2. **本線の 4 次・系 3.5 次・定理 B の 4.5 次・5.3 節は、3 つの補題の文で足りる。崩れる行は見つからなかった。** 書き手の名指し 3 つ：5.3 節で「ちょうど」なのは (ウ) の 3 つめでなく `‖ξ₂ − ξ₁‖` の中の `K*u_n` の項／(N⁺1) の `h^{5/2}` は本当に届く（傾き 2.58）／「η の分け」は等式として合い、名指しの無い分が 1 つ在るが効かない。
3. 残差の合計 R に足した `Σ‖ω_n^Γ‖_{L²(Γ)}` は**要る**（足さないと `h^{−1/2}` 倍外れるのを自分の計算で再現）、**足りる**。次数を替えない字の直しが 7 つ（6 節）。

**自分で確かめた所**：3 つの補題の証明の全行（冪と等式）、「η の分け」の全行の冪、5.3 節の 5 と表の冪、ω の例。**読んだだけの所**：補題 K・L・N・θ の証明、186 の (S1)〜(S6)、5.3 節の補題 B の証明と (1)〜(3) の等式、5.4 節の W・Ξ の行。

## 1. 証明を開く前に、自分で引いた結果（固定）

| 文 | 自分の道 | 自分の冪 | 文との比べ |
| --- | --- | --- | --- |
| (N⁺1) | 厳密な曲線の上の比べる相手 `Ċ = an + βt`。v の跡は `H^{4.5+δ}(Γ)`（`u ∈ H^{5+δ}` の跡）、`θ′ ∈ H^{3.5+δ}`、だから a・β は `H^{4.5+δ}`。曲線の空間への準補間の外れは L² で `h^{4.5}`、行 (ア)(イ)(ウ) の右辺の外れも同じ。補題 K の (K2) の形で、解の差の法線の係数と `ϑ×` 接線の係数は L² で `h^{4.5}`。微分 2 つで `h^{−2}` | `h^{5/2}`（余りは `h^δ`。C には出ない） | 合う。**跡の L² の階（4.5）で読むのが要る**。sup の 4 階で読むと `h²` しか出ない |
| (N⁺1) の相手の予測の曲線 | `X̂^p` は「滑らかな曲線（`X_ex + (τ/2)Ċ`）の準補間」と `(τ/2)d` の和。法線の向きの外れは `τh^{3.5}` | `τ ≤ Ch` なら同じ `h^{5/2}` | 合う（文の `τ ≤ ch^{7/4}` はその内） |
| (N⁺2) | `n·f` は `H^{3/2}`（n が `H²` なら掛けても残る）。準補間の外れ `h^{3/2}`、微分 2 つで `h^{−1/2}`。`n_ss·K*f` は `‖n_ss‖_{L²}‖K*f‖_∞`、数値の曲線の `‖n_ss‖_{L²} ≤ C(1 + h^{−2}‖∂_sξ‖)` | `h^{−1/2}`、条件 `h^{−2}‖∂_sξ‖ ≤ C` | 合う。文の `h^{−2}𝓔 ≤ 1` が使われるのはここ。**ただし要るのは曲線の `‖∂_sξ‖`（接線の成分も）** |
| (Δ1) | 行 (ア) の差は厳密に `∮φ_mX′^⊥·δ = ∮φ_m[X′^⊥·(V − V̂) + ξ′^⊥·ψ]`。2 本の差を取ると、`(ξ₂ − ξ₁)` の項、`χ′` × `ξ₁` の項（τ）、`ξ₁′ × (ψ₂ − ψ₁)` の項。`sup\|ψ₂ − ψ₁\| ≤ C(τ + h²)`（`p = 3` の (N0)：接線の和 `√N_c‖e‖ ≤ Ch²`）。接線の分は `ϑ‖b‖ ≤ h(τh^{−1} + h^{3/2})` | `‖ξ₂ − ξ₁‖ + (τ + h²)‖ξ₁‖`、微分 1 つに `h^{−1}` | 合う |
| (Δ2) | 行 (ウ) の差：`χ′·δ₁′`（`τh^{−1}`）、`(ξ₂′ − ξ₁′)·ζ̂₂′`、`ξ₁′·(ζ̂₂ − ζ̂₁)′`（(N2) でなく (N1) の sup の形で `τ + h^{3/2}`） | `‖ξ₂ − ξ₁‖ + (τh^{−1} + h^{3/2})‖ξ₁‖` | 合う |
| (ω1) | 隙間は `(c₁(σ_i) − P_i)·n*`。`P_i` の動きが `\|ω_i\|`、`n*` の向きの替わりが `\|∂_sω\|` で、掛かる相手は節点のすべり `O(τ)`。`τ‖∂_sω‖ ≤ CτM‖ω‖` | 同じ（`τ ≤ Ch`） | 合う |
| (ω2) | 帯の写しを「流れ関数 `χ(d/W)∫e ds`」と置くと、法線の動き `W^{1/2}‖e‖`、接線の動き `W^{−1/2}\|Γ\|‖e‖` | 同じ | 主の項は合う。**Γ\* の座標そのものが動く分は、Θ の定め（190）を見るまで「言えない」**。`y_{n+1}` へ移すのに `∇y` の sup が要る |
| (ω3) | `ω·n` は M 次の三角多項式 × 滑らか。`(1 − I_M)` は `h‖∂_s·‖`、逆の不等式で `C‖ω‖`。sup は `M^{1/2}` | 同じ | 合う |

**この時点（証明を開く前）の答え**：N⁺・Δ は文の冪で導ける。ω は (ω1)(ω3) は導ける、(ω2) は Γ\* の座標の動く分だけ保留。

## 2. 証明の行：使う性質 → 言っている文 → 仮定まで同じか

### 補題 N⁺
| # | 使う性質 | 言っている文 | 判定 |
| --- | --- | --- | --- |
| 1 | `Ċ_ex ∈ H^{4.5}(Γ)`（各時刻） | (E1)：`u ∈ L²(H^{6+δ})`・`D_tu ∈ L²(H^{4+δ})` から `C(H^{5+δ})`、跡 `H^{4.5+δ}`。`β′ = ρ̃/w − θ′a` | 成る |
| 2 | 5 次式を写す局所の準補間 `Q₅` | `φ̃ = B₅ + δ²B₃/60`（節点の値 8/15・2/9・1/90 が出る）。記号は `(2 sin(ω/2))⁶(ω^{−6} − ω^{−4}/60)` なので、`2πk`（k ≠ 0）で 6 位の零点。手元で補間の傾き 6.07・6.00 | 成る |
| 3 | ② `X̂ − X̂_ex` が `h^{5.5−j}`、`Ċ[X]` は X の微分を 1 つ多く読む | (E1) の界面の階、補題 N の *定め* | 成る。節点の跳びは区間ごとに読み、`K*v` も `n̂` も C¹ なので 2 階にデルタは出ない |
| 4 | ② の `X̂^p`：「足される分は τ 倍で微分が 1〜2 つ多いだけ」 | — | 成る。**字が足りない**：`X̂^p − X̂_ex^p` には `(τ/2)d` も在り、その接線の分は L² で `N_c` を失って `h^{3.5}`。`τh^{3.5} ≤ h^{4.5}`（`τ ≤ h`）で、読むのは `v∘X` の値だけなので同じ冪 |
| 5 | ③ `‖a_d‖ + ϑ‖b_d‖ ≤ C(ε₀ + Λε₁)` | 補題 N の (n0)(n1)。`ε_d` は L² の量なので、sup の (N-Q) を通らずに使える | 成る |
| 6 | ③ 微分 2 つで `H^{−2}·H^{1/2}·h⁴ = h^{5/2}`、`Σb_k sinΔ_kφ_k` の 2 階は `(ϑ + sup\|θ″\|)‖b‖` | (K3) の (f) | 成る |
| 7 | (N⁺2) `‖n‖_{H²(Γ)} ≤ C` | (L3) と逆不等式（ξ は曲線の空間の元） | 成る。`h^{−2}𝓔 ≤ 1` は (L3) の内 |
| 8 | (N⁺2) `Ċ[X; f] ∈ H^{3/2}` ほか | n が `H²` なら `H^{3/2}` の掛け算で残る | 成る |
| 9 | r(ξ) の句：右辺が (イ) の数 1 つだけ | r·n = 0（186 の (S3)）。比べる相手は `βt`（β は ρ̃ だけ） | 成る |

### 補題 Δ
| # | 使う性質 | 言っている文 | 判定 |
| --- | --- | --- | --- |
| 10 | 双線形と、厳密な差の式 | 行 (ア)(イ)(ウ) の形（`n\|X′\| = X′^⊥` は X に 1 次） | 成る（両辺を展開して一致） |
| 11 | `‖𝒲₂ − 𝒲₁‖`、`‖χ′^⊥·(𝒲₁ − δ₁)‖`、`ψ₂` 有界 | (δ2)(δ3)、系 N-1 | 成る |
| 12 | `sup\|ψ₂ − ψ₁\| ≤ C(τ + h²)` | (N0)、`p = 3`：平均の分 `√N_c ε`、揺れの分 `√N_c‖e‖`、どちらも `h²` | 成る |
| 13 | `sup\|∂_σ(ζ̂₂ − ζ̂₁)\| ≤ CH(τ + h^{3/2})` | (N1)。滑らかな分は `X̂₂ − X̂₁` の 2 階（(δ2)） | 成る。(N2) も τ の下の限りも要らない |
| 14 | **(ウ) の 3 つめ**：ベクトル `τh^{−1}`、法線 τ | `‖q‖ ≤ CHτ·‖∂_σδ₁‖_{L²(dσ)}`、`‖b‖ ≤ (N_c/4)‖e‖`、法線は `ϑ‖b‖` | 成る。下の 4 節 |
| 15 | 微分 2 つまで：`X₂` は数値の曲線 | (L3) から `sup\|θ″\| ≤ CH^{3/2+δ}` で、(K3) の括弧は有界 | 成る |
| 16 | (Δ1) の法線は `n_{X₂}`（予測の曲線）。使う所は `n̄`（両端の平均） | 無い | **誰も言っていない**。差は `sup\|n̄ − n_{X₂}\| ≤ Cτh^δ` で、(Δ2) に掛けても `τ·(τh^{−1} + h^{3/2}) ≤ τ + h²` の内。効かない |

### 補題 ω
| # | 使う性質 | 言っている文 | 判定 |
| --- | --- | --- | --- |
| 17 | (ω1) `sup\|e\| ≤ Cτ`、`‖∂_sω_n^Γ‖ ≤ CM‖ω_n^Γ‖`、標本の 2 乗平均と L² が同じ大きさ | 三角多項式。標本は助変数で等間隔（190 の 8 節の 1） | 成る。`τM ≤ C` が要る |
| 18 | (ω2) `(W^{1/2} + \|Γ\|W^{−1/2})‖·‖` | `Ψ = Eχ` の形（190 の 8 節の 3・4） | 成る |
| 19 | (ω2) 「足の座標が動く分は `Cτ\|∂_sω\|` の型」 | — | 成る。**字が足りない**：法線の場の `1/(1 + κd)` の κ の替わり `Cτ\|∂_s²ω_n^Γ\|` と、`d·∂_sω·∂_se` も在る。どちらも `CτM²‖ω‖` までで、**`τ ≤ c₂h²` の下でだけ** `C‖ω‖` |
| 20 | (ω2) 試し v の所のずれ `‖∇v‖_∞(τ + 𝓔)‖ω‖` | `τ ≤ c₂h²`・`h^{−2}𝓔 ≤ 1` を証明が使う | 成る。**仮定の行は `h^{−3/2}𝓔 ≤ 1` だけで、この 2 つが無い**（使う所には在る：(S)、6 節の 5 行め） |
| 21 | Θ の繰り返し（最大 6 回） | 書き手も「回数ごとの数えはしていない」 | 成る：`χ′(0) = 0` なので 2 回めの隙間の ω による分は `C(τM + h^{1+δ})‖ω‖` で、回数で等比に減る |
| 22 | (ω3) `(1 − I_M)[ω·n]` の L² と最大 | `I_M` の標本の 2 乗平均、逆不等式 | 成る。`h^{−1}M^{1/2}R = h^{−3/2}R` |

## 3. 使う所（3 つの補題の名・`η^δ` などの字を 187 の全文で検索した。186・191・192・台帳は名が出る行だけ見た）
行の番号は読んだ版。

| 行 | 引く文 | 量・ノルム・時刻・相手・刻み | 判定 |
| --- | --- | --- | --- |
| 820〜835 η の分け（等式） | — | `c_P − c̄ = (τ/2)(K*_{X_n}y_n − K*_{c_P}y_m) − ½(λd_m + σ_n)`、`ξ₂ − ξ₁ = (τ/2)(K*u_n + K*(q_n + f_n) + δ₁)` を展開して一致 | 成る |
| 同 | 名指しの無い分 | `c_k` の中の「2 次の残り」の帯の直し（3.1 節。`h^{−1/2}S²`）は K\* の積率が 0 でなく、`q_k` の大きさの式にも入っていない | **誰も言っていない**。`η^q` と同じ読みで和 `Cτh^{−3}S²max𝓔`：`τ ≍ h²` で `h^{−1}S·S`、5.3 節で `S ≤ Ch^{3.1}` から余る。K は h₀ の側。効かない |
| `η^δ`（A・A′・P） | (Δ1) j = 2 | 同じ ϑ、予測の曲線は段の曲線 | 成る。**冪の字が違う**：速度の誤差の分の率は `τ²h^{−7/2}` で、`τ ≍ h²` では `h^{1/2}`（表と 323 行は `Ch`）。Gronwall の率なので効かない |
| `η^q` | (K3) と跡 | — | 成る。5.3 節の列の `h^{5.5}` は `(1−P)w`（同じ節の補題 B で `h⁵`）でなく `θ = (I−P)û` の大きさ。K\* が `(1−I)û` を消すので θ で読んでよい。`h⁵` のままでも `τh^{2.5}max𝓔` で内 |
| `η^f` | (N⁺2)、`f = R − τ²𝒫S` | (N⁺2) は各時刻の `H^{3/2}(Γ)`。6 階強では `𝒫S` は各時刻に `H^{1+δ}`（跡 `H^{1/2+δ}`）まで、`H^{2+δ}` は時間の 2 乗平均だけ | **誰も言っていない**（A・A′・P）。3.3 節と同じ窓の平均で分ければ和 `Ch^{5.5}max𝓔` のまま。窓を使わず `H^{1/2}` で読んでも `τ³h^{−3/2} = h^{4.5}`。効かない。5.3 節は 7 階なので字のまま成る |
| `η_s` | (N⁺1) を 2 回（`X̂^θ` と `v(t_n)`、`X̂^p` と `v(t_m)`） | 1 階の差 `(ζ̂₁ − ζ̂₂)·(n̄ − n̂₁)` の分は `Cτ(τh^{−2} + 1)(Ξ_n + 𝓔)` | 成る |
| `λd_m` | `‖d_m‖_{H²} ≤ C` | `d = M_Γ^{−1}∇A` は n の曲線の空間への射影なので `C‖n‖_{H²}` | 成る（訳の字は無い） |
| 定理 B（1393・1420 行） | (N⁺1)、(Δ1)、(N⁺2) | `Ξ_n` に `τ²` が入る分は `h·h⁴`。`τh^{5/2}` は `h^{4.5}` ちょうど。W は各時刻 `H¹` までなので (N⁺2) でなく窓か `H^{1/2}(Γ)` で読む（`h^{4.5}` 以下） | 成る |
| 64・97・17・1267 行の R、744・745・760 行、893 行からの J∞、903 行の②⑦、会う所の表、1046 行、1498 行（段は Θ を読まない）、1600 行 | (ω2)(ω3) | どれも L²(Γ)、`τ ≍ h²` | 成る |
| 1247 行（5.3 節） | (Δ1)(N⁺1)(N⁺2) | 4 節 | 成る |

## 4. 5.3 節（広い刻み）を頭から通して
- **余りの無い所はどこか**。`η^δ` の率は `τh^{−2} ×` { `τh^{−3/2}`（`ξ₂ − ξ₁` の中の `(τ/2)K*u_n`）、`τh^{−1}`（同、δ₁）、`τ + h²`（(Δ1) の後ろ。(ウ) の 3 つめはここの τ） }。`τ = h^{7/4}` で順に `h⁰`・`h^{1/2}`・`h^{3/2}`。**ちょうどなのは 1 つめだけで、(ウ) の 3 つめには `h^{3/2}` の余りが在る**。仮に法線にも `τh^{−1}` が出たとしても `h^{1/2}` で閉じる。
- 1 つめは `‖∂_sK*u_n‖ ≤ h^{−1}·h^{−1/2}‖u_n‖` だけで、`u_n ∈ Z_n`（離散の元）なので跡の逆不等式が使える。5 節の補題の `δ_τ` の 3 つめと同じ限り。率は h に依らない定数で、Gronwall に入る。
- 足す分：`η_s` は `τ² + τh^{5/2}`（後ろは `τ ≤ h^{3/2}` で `h⁴ + τ²` の内）、`η^q` は `τh³ + τ³h^{−2}`（後ろは `τ ≤ h²` で `τ²`、それより広いと `τ ≤ h^{5/3}` で `h^{1/2}τ^{3/2}` の内。`7/4 > 5/3` なので範囲の全部で成る）、`η^f` は `τ³h^{−1/2}`、`λd` は `τ³`、`η^δ` の中の `τ⁴h^{−2}`・`τ⁴h^{−3}`（q の滑りの分。**表に字が無い**）はどれも `τ²h^{1/2}` 以下。
- 刻みの下の側（`ch⁴ ≤ τ`）：3 つの補題は τ の下の限りを使わない。`h²‖ξ₁‖`・`h^{5/2}` の項は 1 歩に `τ` が 1 つ余分に掛かるので、歩の数を掛けても `τ·` が残る。
- 𝒮 の `Pb`：`τ³` の分 `τ⁴h^{−5/2}`、誤差の分の率 `τ²h^{−5/2}`、替わる所 `τ^{3/2}h^{5/2}`、滑り `τ³h^{−2}`。どれも内。
- (δ1)：`X̂^p` の 4 階に足される `τh^{5/2} ≤ h⁴` は `τ ≤ h^{3/2}` で成る。(δ2) は `h^{−2}𝓔 ≤ h^{1.1}`。粘性が同じなので `R = r = 0`。残差は 0 と置く節なので補題 ω は使わない。
- (1)〜(3) の等式、補題 B の証明、(E2)′・(Q)_τ の行は読んだだけ。補題 N⁺・Δ と会う所で食い違う字は、上の 2 つ（`h^{5.5}` と、表に無い 2 項）のほかに見つからなかった。

## 5. 簡単な例と、反例探し（手元。曲線だけの模型と、円の帯の写し。方式の走りではない）
台本は自分で書いた（書き手の台本は使っていない）。道具の行：`φ̃` の節点の値が 8/15・2/9・1/90 と一致、剛体の回転と一様な流れで `K*v` が厳密（1e-13）、基底の 1〜3 階の微分が差分と一致（1e-10）。始めの 2 回の流しは、基底の桁落ちと 0 次の B-spline の書き誤りで `N_c = 192` が外れ、この行で見つけて直した。下はその後の値。

- **紙**：まっすぐな界面 `v = Sy t`、`X = ` 法線に ν：`K*_Xv` は、1 次まで `Sν̄ t`（ν̄ ＝平均）で、`δ₂ − δ₁ = S(ν̄₂ − ν̄₁)t`、法線 0。(Δ1)(Δ2) と合う（余りが在る）。円の膨らみ `v = Ex`・`X₂ = (1 + τE/2)X₁`：`δ₂ − δ₁ = (τE/2)δ₁`。`ξ₂ − ξ₁ = (τE/2)ξ₁` なので (Δ1) の 1 つめの項だけで受かり、合う。`τ‖ξ₁‖` の項が要るかは、この例では分からない。円の一様な並進の残差 `ω = A n`：Θ は平均を引くので動かず、`‖ω_n^Γ‖ ≍ A` は粗い側の上界。
- **(N⁺1) の `h^{5/2}` は届く**（跡がちょうど `H^{4.5+.05}` の流れと `H^{5.5+.05}` の界面、3 組の平均、`N_c` = 24・48・96・192）：

| 相手の曲線 | L² の傾き | 微分 2 つの傾き |
| --- | --- | --- |
| 滑らかな流れ・`X̂` | 8.19・6.84・6.09 | 5.59・4.42・3.65 |
| 階がちょうど・`X̂` | 7.09・4.59・4.60 | 5.20・2.98・**2.58** |
| 階がちょうど・`X̂^p`（`τ = H^{7/4}`） | 7.44・4.60・4.60 | 5.40・2.99・**2.58** |

  だから定理 B の `τh^{5/2}` は本当に余りが無く、`X̂^p` で悪くならない。
- **(N⁺2)**：`f_k ~ k^{−2.05}`、`h^{1/2} ×` 比は 16.4・14.0・12.1・11.3、曲線に `‖ξ‖_{H¹} = h²` の交互の波を足しても 16.4・14.1・12.1・11.3。育たない。
- **(Δ1)(Δ2)**（せん断の在る楕円、`τ = h²` と `h^{7/4}`、ξ₁ ＝法線・接線の交互の波、乱数、滑らか、`ξ₂ − ξ₁ = (τ/2)δ₁`）：左辺 ÷ 右辺の括弧は、j = 0 で .10〜.52、j = 2 で 2.8 以下、ベクトルで .15 以下。滑らかな ξ₁ の j = 0 は `h^{7/4}` で .487・.499・.510・.520 とわずかに増える（`h²` では .422 のまま）。
- **(ウ) の 3 つめだけを見る**（`ξ₂ = ξ₁`、`τ = h²`・`h^{7/4}`・`h^{5/4}`）：法線 ÷ `(τ + h²)‖ξ₁‖` は 1.14 以下で育たない。ベクトル ÷ `τ‖ξ₁‖` も 1.7 以下で育たない：**χ が滑らかなら `τh^{−1}` は出ない**（`χ′·δ₁′ = (χ′·δ₁)′ − χ″·δ₁` と書けば、番号で足し戻す時に全微分の側が `N_c` を失わない）。文の `τh^{−1}` は、χ が粗い時も含む上界。
- **(ω1)〜(ω3)**（円、Θ の場を 190 の 8 節の式で、足の点を解いて 1 回分。`‖ω_n^Γ‖ = h^{2.75}`、低い波・乱数・標本の限りの波、1/h = 12・24・48）：前の隙間の差 ÷ `‖ω_n^Γ‖` は .63〜1.02、`‖Θ − Θ_ex‖` ÷ 同は .21〜.72（文の括弧は 5.84）、`(1 − I_M)[ω·n]` は .17 以下、最大 ÷ `M^{1/2}‖·‖` は .22 以下。育つ列は無い。
- 反例は見つからなかった。

### R に足した項（頼みの 5）
枝 v/885-toshi-ushiro の 69a35e83 の 1 番の表を、自分の台本で流し直した（1024² 点、円 `R₀ = .25`、`W = .08`、`û = (sin 2πy, sin 2πx)`、`ω = A cos(mθ)(1 − d²/h²)³n`）。

| m | 1/h | 欠け ÷ `‖ω‖`（ω だけ／Θ の分／合計） | 合計 × `h^{1/2}` | **欠け ÷ `‖ω^Γ‖_{L²(Γ)}`** |
| --- | --- | --- | --- | --- |
| 2 | 24 | .992／11.65／11.69 | 2.387 | 1.971 |
| 2 | 48 | .691／16.48／16.55 | 2.389 | 1.973 |
| 2 | 96 | .486／23.31／23.36 | 2.384 | 1.969 |
| 2 | 192 | .346／32.96／33.00 | 2.381 | 1.967 |
| 5 | 24 → 192 | 合計 4.82 → 13.45 | .984 → .971 | .813 → .802 |

- 元の表と、合計 × `h^{1/2}` は 3 桁合う（192 の終わりの桁だけ 1 違い）。**足さない R では 4 次が偽、足した R では比が一定**。
- **標本の上の値で足りるか：足りる。** `ω_n^Γ` は標本の値の三角補間と定めた物なので、その L²(Γ) は標本の 2 乗平均と同じ大きさ（M が偶数でも、限りの波で 1/√2 倍になるだけ）。本当の `ω\|_Γ` の標本の間（例：`sin(Mσ)` は標本の上で 0）は抑えられないが、それを読む所が無い：Γ\* は標本だけから作り（190 の 8 節の 1）、相の中の点の外れは `‖ω_n‖` が別に測る。読む所を探したのは 190 の 5〜8 節と 187 の 3.2〜3.4・5・5.1 節。

## 6. 直しの要る字（どれも次数・定理の仮定に効かない）
| # | 所 | 前の字 → 今の字 |
| --- | --- | --- |
| 1 | 補題 ω の仮定（と台帳の同じ行） | `h^{−3/2}𝓔 ≤ 1` → `τ ≤ c₂h²`、`h^{−2}𝓔 ≤ 1` |
| 2 | 補題 ω の証明の (ω2)「また `Cτ\|∂_sω_n^Γ\|` の型」 | → `Cτ(\|∂_sω_n^Γ\| + \|∂_s²ω_n^Γ\|)` と `d·∂_sω·∂_se` の型で、`τM² ≤ C` から `C‖ω_n^Γ‖` |
| 3 | 「η の分け」の `η^δ` の `τ ≍ h²` の列と、5 節の表の「率 `Ch`」 | `ChΣτ𝓔(𝓔 + Ξ_n)` → `C(h^{1/2}Στ𝓔² + hΣτ𝓔Ξ_n)`、「率 `Ch`」→「率 `Ch^{1/2}`」 |
| 4 | 同、`η^δ` の行 | `(τ/2)(δ₁ − δ₂)·n̄` を (Δ1)（`n_{c_P}`）で読む時の、`n̄ − n_{c_P}` の 1 句（2 節の 16） |
| 5 | 同、`η^f` の行 | (N⁺2) を使う所に「`𝒫S`・W は各時刻に `H^{3/2}(Γ)` ではないので、3.3 節の窓の平均で分ける」 |
| 6 | 同、`η^q` の行 | 5.3 節の列の `q → −(1−P)w` → `θ = (I−P)û` と `τ²` の分。相手の「2 次の残り」の帯の直し `h^{−1/2}S²` を行に足す |
| 7 | 補題 N⁺ の証明の② | `X̂^p` の比べに `(τ/2)d`（接線は `h^{3.5}`）の 1 句 |

## 7. 言えない事
- 3 つの補題は補題 K（`h → 0` の文、条件の境は今の格子に掛からない）に乗る。今の格子での大きさは言えない。
- 模型は曲線だけ・Θ の 1 回分だけで、流れとの連成・2 次元の走りは無い。(Δ1) の `h²‖ξ₁‖` が届くかは見ていない。
- 5.4 節の W・Ξ の行と、補題 L・N・θ の証明、「落ちが無い事」は確かめていない。
- 計算の約束の外れ 1 つ：(Δ)(N⁺2) の照らしの 1 回（59 秒、CPU で 20 分）と、その前の 2 回（合わせて 1 分以内、CPU は測っていない）で、線の数を 1 に止める設定が渡っておらず、複数のコアを使った。ほかは 1 コア。始めの 1 回は 2 分を超えたので止めた（値は使っていない）。
- 数：2 節と 3 節の行 32 のうち、成らない 0、誰も言っていない 3（どれも次数に効かない）、字が足りない・違う 6。

## 台本（手元の照らし。`kstar.py` を同じ場所に置いて流す。走りの道具ではない）

<details><summary>kstar.py</summary>

```python
import numpy as np
GX,GW=np.polynomial.legendre.leggauss(6)
def B(p,s):
    # centred cardinal B-spline of degree p
    from math import comb,factorial
    if p==0: return (abs(s)<.5).astype(float)
    s=np.where(abs(s)<(p+1)/2,s,-(p+1)/2-1.)  # outside support -> 0 (avoid cancellation)
    r=np.zeros_like(s)
    for j in range(p+2):
        r+=(-1)**j*comb(p+1,j)*np.maximum(s+(p+1)/2-j,0)**p
    return r/factorial(p)
def phi(s): return B(5,s)+(B(3,s+1)-2*B(3,s)+B(3,s-1))/60
def dB(p,s): return B(p-1,s+.5)-B(p-1,s-.5)
def d2B(p,s): return B(p-2,s+1)-2*B(p-2,s)+B(p-2,s-1)
def dphi(s): return dB(5,s)+(dB(3,s+1)-2*dB(3,s)+dB(3,s-1))/60
def d2phi(s): return d2B(5,s)+(d2B(3,s+1)-2*d2B(3,s)+d2B(3,s-1))/60
class Sp:
    def __init__(S,N):
        S.N=N
        h=(np.arange(2*N)[:,None]/2+ (GX[None,:]+1)/4).ravel(); S.s=h
        S.w=np.tile(GW/4,2*N)
        d=lambda m:(h[:,None]-np.arange(N)[None,:]-m+N/2)%N-N/2
        D=d(0); S.P=phi(D); S.P1=dphi(D); S.P2=d2phi(D); S.M=phi(d(.5))
        # nodal
        n=np.arange(N); E=(n[:,None]-n[None,:]+N/2)%N-N/2
        S.Pn=phi(E)
    def fit(S,f):   # quintic-exact fit: L2 projection in sigma (complex values f at quad pts)
        G=S.P.T@(S.w[:,None]*S.P); return np.linalg.solve(G,S.P.T@(S.w*f))
    def ev(S,c): return S.P@c,S.P1@c,S.P2@c
def Kstar(S,X,V):
    """X: complex coef; V: complex values at quad pts. returns complex coefs"""
    N=S.N; _,X1,_=S.ev(X)
    # n w = -i X1 ; dot(a,b)=Re(conj a b)
    nw=-1j*X1
    W=S.w
    A=np.zeros((2*N+1,2*N+1)); b=np.zeros(2*N+1)
    A[:N,:N]=S.P.T@((W*nw.real)[:,None]*S.P); A[:N,N:2*N]=S.P.T@((W*nw.imag)[:,None]*S.P)
    b[:N]=S.P.T@(W*(nw.conj()*V).real)
    A[N:2*N,:N]=S.M.T@((W*X1.real)[:,None]*S.P1); A[N:2*N,N:2*N]=S.M.T@((W*X1.imag)[:,None]*S.P1); 
    sc=np.mean(abs(X1)); A[N:2*N,2*N]=-sc
    A[2*N,:N]=(W*X1.real)@S.P; A[2*N,N:2*N]=(W*X1.imag)@S.P; b[2*N]=(W*(X1.conj()*V).real).sum()
    z=np.linalg.solve(A,b); return z[:N]+1j*z[N:2*N]
def dss(S,X,val):  # n.C with C coef: 0,1,2 arclength derivs L2(Gamma) norms ; val = (C,C',C'')
    x,x1,x2=S.ev(X); w=abs(x1); t=x1/w
    w1=(t.conj()*x2).real; k=((1j*t).conj()*x2).real/w  # theta'
    return x,x1,x2,w,w1,t,k
def norms_n(S,X,C):
    """L2 norms of n.C , ds, dss for spline C on curve X (dss exact piecewise; needs X''' -> numeric in sigma by FD on fine grid)"""
    c,c1,c2=S.ev(C); x,x1,x2,w,w1,t,k=dss(S,X,None)
    # theta'' via exact piecewise: theta'=Im(conj x1 x2)/w^2 ; need x3
    x3=S.P3@X if hasattr(S,'P3') else None
    k1=((x1.conj()*x3).imag)/w**2-2*k*w1/w
    n=-1j*t; n1=t*k; n2=t*k1+1j*t*k*k
    d=lambda a,b:(a.conj()*b).real
    f=d(n,c); f1=d(n1,c)+d(n,c1); f2=d(n2,c)+2*d(n1,c1)+d(n,c2)
    fs=f1/w; fss=f2/w**2-f1*w1/w**3
    L=lambda g:np.sqrt((S.w*w*g*g).sum())
    return L(f),L(fs),L(fss)
def d3phi(s):
    def d3(p,s): return B(p-3,s+1.5)-3*B(p-3,s+.5)+3*B(p-3,s-.5)-B(p-3,s-1.5)
    def B0d(s): return d3(3,s)
    return d3(5,s)+(B0d(s+1)-2*B0d(s)+B0d(s-1))/60
_i=Sp.__init__
def _n(S,N):
    _i(S,N); D=(S.s[:,None]-np.arange(N)[None,:]+N/2)%N-N/2; S.P3=d3phi(D)
Sp.__init__=_n
def vnorm(S,X,C):
    c,c1,_=S.ev(C); w=abs(S.P1@X); return np.sqrt((S.w*w*abs(c)**2).sum()),np.sqrt((S.w*abs(c1)**2/w).sum())
```

</details>

<details><summary>(N⁺1)</summary>

```python
import time
from kstar import *
T=time.time()
def series(sg,k,c,j): return (np.exp(1j*np.outer(sg,k))@(c*(1j*k)**j)).real
def case(N,seed,rough,taup=None):
    S=Sp(N); sg=2*np.pi*S.s/N; K=1500
    r=np.random.default_rng(seed); k=np.arange(2,K); u=lambda: np.exp(2j*np.pi*r.random(len(k)))
    q,p=6.05,5.05
    c0=.1*u()*k**-q*30 if rough else u()*0; c0[0]+=.1
    a1,a2=(3*u()*k**-p,3*u()*k**-p) if rough else (u()*0,u()*0)
    a1[0]+=.5; a1[1]+=.2j; a2[0]+=.3j; a2[2]+=.2
    x=.25*(1+series(sg,k,c0,0))*np.exp(1j*sg)
    X=S.fit(x)
    dv=[(series(sg,k,a1,j)+1j*series(sg,k,a2,j))*(2*np.pi/N)**j for j in range(3)]
    if taup:   # partner's predicted curve
        H=1/N; X=X+H**taup/2*Kstar(S,X,dv[0])
    Z=Kstar(S,X,dv[0])
    x_,x1,x2,w,w1,t,kk=dss(S,X,None); x3=S.P3@X
    k1=((x1.conj()*x3).imag)/w**2-2*kk*w1/w
    nn=-1j*t;n1=t*kk;n2=t*k1+1j*t*kk*kk; D=lambda a,b:(a.conj()*b).real
    zz=S.ev(Z); y=[zz[j]-dv[j] for j in range(3)]
    f1=D(n1,y[0])+D(nn,y[1]); f2=D(n2,y[0])+2*D(n1,y[1])+D(nn,y[2]); fss=f2/w**2-f1*w1/w**3
    L=lambda g:np.sqrt((S.w*w*g*g).sum())
    return L(D(nn,y[0])),L(fss)
for rough,tp in((0,None),(1,None),(1,1.75)):
    R=np.array([[case(N,sd,rough,tp) for N in(24,48,96,192)] for sd in range(3 if rough else 1)])
    m=np.exp(np.log(R).mean(0)); print("rough",rough,tp,"L2",m[:,0],"dss",m[:,1],"slopes",np.log2(m[:-1]/m[1:]).T.round(2),"%.0fs"%(time.time()-T),flush=True)
```

</details>

<details><summary>(Δ1)(Δ2)(N⁺2)</summary>

```python
import sys,time; from kstar import *
T=time.time()
def setup(N):
    S=Sp(N); g=2*np.pi*S.s/N; x=.25*((1.25*np.cos(g))+.8j*np.sin(g))
    # uniform-spacing ellipse: reparametrise by arclength
    G=2*np.pi*np.arange(4096)/4096; w=.25*abs(-1.25*np.sin(G)+.8j*np.cos(G)); f=np.fft.rfft(w)/4096
    k=np.arange(1,60); L=lambda p:p+(2/f[0].real)*sum((f[j]*np.exp(1j*j*p)/(1j*j)).real-(f[j]/(1j*j)).real for j in k)
    p=g.copy()
    for _ in range(60): p=p-(L(p)-g)/ (1.0*np.interp(p%(2*np.pi),G,w,period=2*np.pi)/f[0].real)
    return S,S.fit(.25*((1.25*np.cos(p))+.8j*np.sin(p)))
v1=lambda x:np.sin(5*x.imag)+1j*np.cos(6*x.real+.3)*.7
v2=lambda x,t:v1(x)+t*(np.cos(4*x.imag+.2)+1j*np.sin(3*x.real))
def nrm(S,X,C): a,b=vnorm(S,X,C); return a+b
rng=np.random.default_rng(1)
print("Delta: N tau-power shape | j=0 ratio, j=2 ratio*h^2, vector ratio ; tangential part/(tau/h xi1)")
for tp in(2,1.75):
  for name in("zigN","zigT","rand","smooth"):
    out=[]
    for N in(24,48,96,192):
        S,Xh=setup(N); h=1.6/N; tau=h**tp
        n=np.arange(N); nod=np.exp(1j*np.angle((S.P1@Xh)[::12][::1][:0].sum()+1)) if 0 else None
        t=np.fft.ifft(1j*np.fft.fftfreq(N,1/N)*np.fft.fft(S.Pn@Xh)); t/=abs(t)
        z=(-1.)**n
        xi={"zigN":-1j*t*z,"zigT":t*z,"rand":rng.normal(size=N)+1j*rng.normal(size=N),"smooth":np.exp(2j*2*np.pi*n/N)}[name]
        xi=xi*h**2.5*h/nrm(S,Xh,xi)*1.0/h   # ||xi||_H1 = h^2.5
        X1=Xh+xi; V=lambda X,t:v2(S.P@X,t)
        A=Kstar(S,X1,V(X1,0)); Ah=Kstar(S,Xh,V(Xh,0)); d1=A-Ah
        X2=X1+tau/2*A; X2h=Xh+tau/2*Ah
        d2=Kstar(S,X2,V(X2,tau/2))-Kstar(S,X2h,V(X2h,tau/2))
        x1=nrm(S,Xh,xi); dx=nrm(S,Xh,tau/2*d1); D=d2-d1
        a=norms_n(S,X2,D); br=dx+(tau+h*h)*x1; bv=dx+(tau/h+h**1.5)*x1
        out.append((a[0]/br,a[2]*h*h/br,vnorm(S,X2,D)[0]/bv,a[0]/(tau*x1)))
    print(tp,name," | ".join("%.3f %.3f %.4f %.2f"%o for o in out),"%.0fs"%(time.time()-T),flush=True)
print("N+2: |dss(n.K*f)|/|f|_{H1.5}*h^.5, f_k~k^-2.05, numerical curve zigzag with ||xi||_H1=h^2")
for zig in(0,1):
    out=[]
    for N in(24,48,96,192):
        S,X=setup(N);h=1.6/N; g=2*np.pi*S.s/N;k=np.arange(1,1500)
        if zig:
            z=(-1.)**np.arange(N)*(1+1j); X=X+z*h**2/nrm(S,X,z)
        q=[]
        for sd in range(3):
            r=np.random.default_rng(sd); c=np.exp(2j*np.pi*r.random((2,len(k))))*k**-2.05
            E=np.exp(1j*np.outer(g,k)); f=(E@c[0]).real+1j*(E@c[1]).real
            q.append(norms_n(S,X,Kstar(S,X,f))[2]*h**.5)
        out.append(np.mean(q))
    print(zig,np.round(out,4),"%.0fs"%(time.time()-T),flush=True)
```

</details>

<details><summary>(ウ) の 3 つめだけ（始めの定めは上と同じ）</summary>

```python
print("xi2=xi1 (dx=0), smooth chi: normal j0/((tau+h^2)|xi|), j2*h^2/same, vector/(tau|xi|), vector/((tau/h+h^1.5)|xi|)")
for tp in(2,1.75,1.25):
  for name in("zigN","zigT","rand"):
    out=[]
    for N in(24,48,96,192):
        S,Xh=setup(N); h=1.6/N; tau=h**tp; n=np.arange(N)
        t=np.fft.ifft(1j*np.fft.fftfreq(N,1/N)*np.fft.fft(S.Pn@Xh)); t/=abs(t); z=(-1.)**n
        r=[]
        for sd in range(1 if name!="rand" else 3):
            g=np.random.default_rng(sd)
            xi={"zigN":-1j*t*z,"zigT":t*z,"rand":g.normal(size=N)+1j*g.normal(size=N)}[name]; xi=xi*h**2.5/nrm(S,Xh,xi)
            X1=Xh+xi; V=lambda X,t:v2(S.P@X,t)
            Ah=Kstar(S,Xh,V(Xh,0)); d1=Kstar(S,X1,V(X1,0))-Ah; X2h=Xh+tau/2*Ah; X2=X2h+xi
            D=Kstar(S,X2,V(X2,tau/2))-Kstar(S,X2h,V(X2h,tau/2))-d1; x1=nrm(S,Xh,xi)
            a=norms_n(S,X2,D); v=vnorm(S,X2,D)[0]; r.append((a[0]/(tau+h*h)/x1,a[2]*h*h/(tau+h*h)/x1,v/tau/x1,v/(tau/h+h**1.5)/x1))
        out.append(tuple(np.mean(r,0)))
    print(tp,name," | ".join("%.3f %.3f %.3f %.4f"%o for o in out),"%.0fs"%(time.time()-T),flush=True)
```

</details>

<details><summary>R の例と (ω1)〜(ω3)</summary>

```python
import numpy as np,time
T0=time.time()
R0,W=.25,.08; chi=lambda d:np.where(abs(d)<W,(1-(d/W)**2)**3,0); dchi=lambda d:np.where(abs(d)<W,-6*d/W**2*(1-(d/W)**2)**2,0)
print("(5) ratio: defect/|omega|_vol for omega-only, Theta part, total, total*sqrt(h), total/|omega^Gamma|")
n=1024; g=np.arange(n)/n; x,y=np.meshgrid(g,g,indexing='ij'); dx,dy=x-.5,y-.5; r=np.hypot(dx,dy)+1e-300; th=np.arctan2(dy,dx); d=r-R0
kx=np.fft.fftfreq(n,1/n)[:,None]; ky=np.fft.rfftfreq(n,1/n)[None,:]; k2=kx**2+ky**2; k2[0,0]=1
def Pnorm(fx,fy):
    a,b=np.fft.rfft2(fx),np.fft.rfft2(fy); q=(kx*a+ky*b)/k2; a-=kx*q; b-=ky*q
    return np.sqrt((np.fft.irfft2(a,(n,n))**2+np.fft.irfft2(b,(n,n))**2).mean())
gu=lambda ax,ay:(ay*2*np.pi*np.cos(2*np.pi*y),ax*2*np.pi*np.cos(2*np.pi*x))   # (delta.grad)u, u=(sin2πy,sin2πx)
for m in(2,5):
  # Theta removes the sample gap -A cos(m th): normal displacement at Gamma = -A cos(m th); stream E chi, dE/ds=e
  E=-R0*np.sin(m*th)/m; er=-np.cos(m*th)*chi(d)*R0/r; et=-E*dchi(d)
  tx,ty=er*np.cos(th)-et*np.sin(th),er*np.sin(th)+et*np.cos(th)
  for H in(24,48,96,192):
    h=1/H; eta=np.where(abs(d)<h,(1-(d/h)**2)**3,0)*np.cos(m*th); ox,oy=eta*np.cos(th),eta*np.sin(th)
    nv=np.sqrt((eta**2).mean()); ng=np.sqrt(np.pi*R0)
    a,b,c=(Pnorm(*gu(*q))/nv for q in((ox,oy),(tx,ty),(ox+tx,oy+ty)))
    print(m,H,"%.4f %.4f | %.3f %.2f %.2f %.3f | %.3f"%(nv,ng,a,b,c,c*h**.5,c*nv/ng),flush=True)
print("(omega2)(omega1)(omega3) full geometry, |omega^G|=h^2.75, tau=h^p; ratios to |omega^G|: gap, Theta, (1-I)[w.n], sup/(sqrt M)   %.0fs"%(time.time()-T0))
rng=np.random.default_rng(0)
def curve(c,q,j): k=c[1]; return (np.exp(1j*np.outer(q,k))*(1j*k)**j)@c[0]
def run(H,p,kind):
    h=1/H; M=4*H+1; tau=h**p; s=2*np.pi*np.arange(M)/M; k=np.fft.fftfreq(M,1/M)
    if kind=="low": wv=np.cos(3*s)+1j*np.sin(2*s)
    elif kind=="rand": wv=rng.normal(size=M)+1j*rng.normal(size=M)
    else: wv=np.exp(1j*s)*np.cos((M//2-1)*s)
    wv=wv*h**2.75/np.sqrt(2*np.pi*R0*np.mean(abs(wv)**2))
    gapf=lambda q:R0+tau*(np.cos(3*q)+.5*np.sin(5*q))       # new curve in polar form
    q=2*np.pi*rng.random(3*M); rr=R0+W*(2*(np.arange(11)+.5)/11-1); xp=(rr[None,:]*np.exp(1j*q)[:,None]).ravel(); qq=np.repeat(q,11)
    res=[]
    for on in(0,1):
        c=(np.fft.fft(R0*np.exp(1j*s)+on*wv)/M,k); P=curve(c,s,0); t=curve(c,s,1); sp=abs(t); nn=-1j*t/sp
        e=np.zeros(M)
        for _ in range(20):
            z=P+e*nn; e-=(abs(z)-gapf(np.angle(z)))/ (nn*np.exp(-1j*np.angle(z))).real
        e0=e.copy(); mean=(e*sp).sum()/sp.sum(); de=(e-mean)*sp; f=np.fft.fft(de)/M; Ec=np.where(k==0,0,f/np.where(k==0,1,1j*k)); Ec[0]=0
        u=qq.copy()
        X,X1,X2=curve(c,u,0),curve(c,u,1),curve(c,u,2)
        for _ in range(6):
            F=((xp-X).conj()*X1).real; u=u-F/(-abs(X1)**2+((xp-X).conj()*X2).real); X,X1,X2=curve(c,u,0),curve(c,u,1),curve(c,u,2)
        t=X1/abs(X1); nn=-1j*t; dd=((xp-X).conj()*nn).real; kap=(X1.conj()*X2).imag/abs(X1)**3
        E=(np.exp(1j*np.outer(u,k))@Ec).real; ee=(np.exp(1j*np.outer(u,k))@f).real/abs(X1)
        res.append((e0,ee*chi(dd)/(1+kap*dd)*nn-E*dchi(dd)*t))
    ng=h**2.75; dT=res[1][1]-res[0][1]; wt=np.repeat(rr[None,:],len(q),0).ravel()*(2*W/11)*(2*np.pi/len(q))
    L=lambda v:np.sqrt(2*np.pi*R0*np.mean(v**2))
    s8=2*np.pi*(np.arange(8*M)+.37)/(8*M); w8=np.exp(1j*np.outer(s8,k))@(np.fft.fft(wv)/M); wn=(w8*np.exp(-1j*s8)).real
    I=(np.exp(1j*np.outer(s8,k))@(np.fft.fft((wv*np.exp(-1j*s)).real)/M)).real
    return L(res[1][0]-res[0][0])/ng,np.sqrt((wt*abs(dT)**2).sum())/ng,L(wn-I)/ng,abs(wn).max()/ng/M**.5
for p in(2,1.75):
  for kind in("low","rand","nyq"):
    print(p,kind," | ".join("%.3f %.3f %.3f %.3f"%run(H,p,kind) for H in(12,24,48)),"%.0fs"%(time.time()-T0),flush=True)
print("bound W^.5+|G|W^-.5 = %.2f"%(W**.5+2*np.pi*R0*W**-.5))
```

</details>

副：T-842-kankaku
枝：t/842-kankaku
先に見た物：187 の 1・3・4 節、190 の 2・3・5・7・8 節、式 (2.5d) の行と、その記号の定義の行（187 の 656〜668 行の内、(2.5c)・(d) の書き出し・予測の曲線の W の行。**(2.5c) の式はここで目に入った**）。頼みの文に在る `τh^{−2}𝓔` の冪。187 の 3.3 節の Θ の行に出る `S_σ` の字。(2.5e)・補題 N・補題 (K-t)・6 節は、下の 1〜3 節を固定するまで開いていない。

読んだ版：`ec48fe34ad128cd237058b61eef2ffbce829f1aa`（186・187・190・`crest/step/`）、`d3a836570e24e709f22a92450ea252853088f41d`（`design/842_187_theta_row_fix.md` の (2.5d)(2.5e) と `S_σ` の行）、`40a1b9721663bd735ae920955c431a9ec4440c6d`（`design/842_lemma_N.md` の全部）。
**`e931e8cfda0034b0fc1dcc04f6dfd7ddba5ea2ac` は照らす前の固定で、1c の行に誤りが在る。結果はこの版。**
自分の表と合計を固定した commit：`e931e8cfda0034b0fc1dcc04f6dfd7ddba5ea2ac`（1〜3 節。この後に直した所は 4 節に「直し」と書き、1〜3 節の字は替えていない）。

**結論**
1. (2.5d) は厳密に成り、抜けた項は無い。(2.5e) は上界として (2.5d) から項ごとに出る（`τ ≍ h²` と 6 節の窓の下。(K-t) の形の逆・補題 N・系 N-1 は入力）。**局所の収支の 3.5 次・収束の 4 次に当たる物は無い。**
2. `τh^{−2}𝓔` は、最大ノルムで読む時と、2 次の項を窓 `h^{−3/2}𝓔 ≤ 1` だけで落とす時の冪。l² で誤差に 1 次の分は `τh^{−3/2}𝓔` で、(2.5e) は半分の冪だけ緩い（成る側）。
3. 字の直しは 4 つ（5 節）。どれも次数に効かない。自分の表の 1c の行（曲線のずれ）は誤りで、書き手の `h^{−1}‖ξ_θ‖_{H¹}` が正しい（4 節の行 4）。

**自分で確かめた所**：1〜3 節の全部、4 節の行 1〜3・5〜8・10〜13 の冪、行 4 の冪（計算と、筋）、(K-t) の数 0.998、(2.5c) の形（円の上の計算）、実装の求積の点の割り。**読んだだけの所**：補題 N の証明の行、系 N-1 の証明、4′ 行（`‖e_m‖ ≤ C(𝓔 + h⁵ + r)`）、(2.5b)(2.4)、186 の (S1)④ の元の投稿。

## 1. (2.5d) を 1 歩の定義から確かめる

記号：`X_{n+1} = X_n + τċ + λd_m + σ_n`、`X̃ = X_n + (τ/2)ċ_p`、`ċ = K*_my_m`、`ċ_p = K*_ny_n`、`W(X) = P_μ(|X′|²)`、`(P_μf)_m = ∮μ_mf dσ`、`X̄ = ½(X_n + X_{n+1})`、`≡` は 𝟙 の定数倍を除いて。

- `|X_{n+1}′|² − |X_n′|² = 2(X_{n+1} − X_n)′·X̄′`（恒等式）。`X̄ = X̃ + (τ/2)(ċ − ċ_p) + ½(λd_m + σ_n)`。
- `2τċ′·X̄′ = 2τċ′·X̃′ + τ²ċ′·(ċ − ċ_p)′ + τċ′·(λd_m + σ_n)′`。1 つめは (ウ) で `P_μ(…) ≡ 0`。残りの `2(λd_m + σ_n)′·X̄′` はそのまま。よって (2.5d) は**厳密に成る。抜けた項は無い**。
- 条件が 2 つ在る（式の外）：
  - (i) (ウ) が厳密に満たされる事。190 の 5 節は `2N_c + 1` 行の最小二乗だが、(ウ) の行は足すと 0・右辺も 0 で整合し、残りの `2N_c` 行が正則なら残差 0。正則でない・解の丸めが在る時は `2τP_μ(X̃′·ċ′)` が残る。
  - (ii) W と (ウ) を**同じ求積**で読み、その求積が歩ごとに替わっても W の値が替わらない事（和にする時に要る）。被積分 `μ_mX′·ċ′` は半節点 `σ = k + ½` にも継ぎ目を持つ区分 13 次なので、半節点でも割った Gauss 7 点以上なら厳密で、(ii) は成る。割らない時は、歩ごとに求積の差が残る。**実装の点の割りは、この時点では見ていない。**
- λ の厳密な式（面積は 2 次式で `A(X_{n+1}) − A(X_n) = ∇A(X̄)·(X_{n+1} − X_n) = 0`）：
  > `λ[∇A(X̄)·d_m + (τ/2)∇A(d_m)·ċ] = −(τ²/2)∇A(ċ − ċ_p)·ċ − τq_m − ∇A(X̄)·σ_n − (τ/2)∇A(σ_n)·ċ + r_n`

  `q_m := ∇A(X̃)·ċ`：(ア) を m で足すと `∮{y_m}_w·N`、つまり 1 価の流れ関数の周回で、求積が厳密なら 0。`r_n` ＝面積の残差の替わり（停止の線）。

## 2. 項ごとの表（自分の導出）

**D**：`D_n := ‖P_μb_X − 平均‖_{l²,H}`、`1 + 2b_X = |X′|²/|X̂′|²`。相手 `X̂` は弧長で等間隔なので、番号のずらし θ に依らず `P_μ|X̂′|² ≡ 0`、`D_n = ‖W(X_n) − 平均‖/(2H_n²)`、`H_n = L_n/N_c`。だから長さが動く分は、歩ごとに積まれず、最後に割る 1 回だけ。`‖P_μf‖_{l²,H} ≤ C‖f‖_{L²(ds)}`。下では ′ を `∂_s` に直した（`H²` は約される）。

**誤差の置き方**：V ＝等間隔の番号の厳密な速度（`∂_sV = a t + b n`、a は s に依らない、`b = ∂_sV_n + κV_t`）。`δ_m = ċ − V(t_m)`、`δ_n = ċ_p − V(t_n)`。
- 法線の分：`‖∂_sδ‖_{L²(Γ)} ≤ C(h^{−3/2}𝓔 + h⁴ + τ² + ‖ξ_θ‖_{H¹})`。`h^{−3/2}` ＝跡の `h^{−1/2}` と、曲線の微分の `h^{−1}`。u_n には散逸が無いので、`‖∇e_m‖` では読めない。**各点では `h^{−2}𝓔`**（1 セルに集まる誤差）。
- 接線の分：(ウ) から `P_μ(t̂·∂_sδ) ≡ O(ξ′ の 1 次) + 2 次`。**微分を失うのは b n の側だけ**。
- `‖ξ_θ‖_{H¹} ≤ C(𝓔 + D + h⁴)`（`𝓔` は `γ^{1/2}‖∂_sν‖` を含む。`(2.5c)` の形を仮に使う）。

| 番 | 項 | 量・ノルム | 使う評価 | 1 歩 | T までの和 | 定数の依り方 |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 始めの `D_0` | l² | 始めの曲線の作り方（等間隔の点の補間なら `H⁵`、円は 0） | — | `D_0` | `X̂(0)` の 6 階 |
| 1a | `½τ²∂_sċ·∂_s(ċ − ċ_p)` の滑らかな分 `(τ³/4)∂_sV·∂_sV̇` | `L²(Γ)` | 半歩の Taylor | `Cτ³` | `CTτ²`（冪は落とせない） | `‖∂_sV‖_∞‖∂_sV̇‖`、T |
| 1b | 同、δ に 1 次 | `L²(Γ)` | 跡＋逆不等式 | `Cτ²h^{−3/2}𝓔` | `CTτh^{−3/2}max𝓔` | `‖b‖_∞`、跡と逆不等式の定数。K には入らない |
| 1c | 同、整合と曲線のずれ | `L²(Γ)` | 4 節の `‖∂_sK*(1−P)û‖` の型、`û` の Lipschitz | `Cτ²(h⁴ + τ² + 𝓔 + D)` | `CTτ(h⁴ + τ² + max𝓔 + max D)`。D は `CTτ ≤ ½` で左へ | `û` の 2 階、`γ^{−1/2}`、T |
| 1d | 同、δ に 2 次 | `L²·L^∞` | `‖∂_sδ‖_∞ ≤ Ch^{−1/2}‖∂_sδ‖` | `Cτ²h^{−7/2}𝓔²` | 1b の `h^{−2}max𝓔` 倍。窓 `h^{−2}𝓔 ≤ 1` で 1b の内 | 窓は `h ≤ h₀(K)` |
| 2 | `½τ∂_sċ·∂_s(λd_m)` | `L²(Γ)` | λ は下の行。`‖∂_sċ‖_∞ ≤ C(1 + h^{−2}𝓔)` | 3a〜3c の `Cτ` 倍 | 3 の内 | 3 と同じ |
| 3a | `∂_s(λd_m)·∂_sX̄ ≈ λκ`、滑らかな分 `λ = −(τ³/4L)∮V×V̇′` | `|λ|`、`‖∂_sd_m‖` | λ の厳密な式、`‖∂_sd_m‖ ≤ C(1 + h^{−1}‖∂_sξ_θ‖)` | `Cτ³` | `CTτ²` | `κ`、`L`、V。円では κ が定数で `≡ 0` |
| 3b | 同、δ に 1 次 | `|λ|` | 部分積分で微分を V に移す：`|λ| ≤ Cτ²‖δ‖_Γ` | `Cτ²(h^{−1/2}𝓔 + h⁴ + 𝓔 + D)` | `CTτh^{−1/2}max𝓔` ほか。1b の `h` 倍 | 同 |
| 3c | 同、δ に 2 次 | `|λ|` | `‖δ‖_Γ‖∂_sδ‖_Γ` | `Cτ²h^{−2}𝓔²` | `CTτh^{−2}max𝓔²`。窓で 1b の内 | 窓 |
| 3d | 同、面積の流束の求積 `q_m` と停止 `r_n` | `|λ|` | 厳密な式 | `C(τ|q_m| + |r_n|)` | `C(T max|q| + (T/τ)max|r|)` | 求積と停止の線。厳密な算術・厳密な求積なら 0 |
| 4 | `½[τ∂_sċ + 2∂_sX̄]·∂_sσ_n`（と、`|λ| ≤ C‖σ_n‖` の分） | `L²(Γ)` | 逆不等式 | `C‖∂_sσ_n‖ ≤ CH^{−1}‖σ_n‖` | `CΣ_n‖∂_sσ_n‖`（最大で `C(T/τ)H^{−1}max‖σ‖`） | 停止の線。厳密に解けば 0 |
| 5 | (ウ) の解の残差・W の求積の替わり（1 節の (i)(ii)） | l² | — | 式の外 | 式の外 | 厳密な算術・半節点での割りの下で 0 |

**自分の合計（この行を固定する）**：窓 `h^{−2}𝓔 ≤ 1`、`CTτ ≤ ½` の下で
> `max_{k≤n}D_k ≤ C[ D_0 + H⁵ + T( τ² + τh^{−3/2}max𝓔 + τh⁴ ) + Σ_k‖∂_sσ_k‖ ]`

（`τ·max𝓔` と `τ³` は中に含まれる。`+ T max|q| + (T/τ)max|r|` は、求積・停止を厳密としない時だけ。）**l² で必要な冪は `τh^{−3/2}𝓔`、各点（最大）で読むなら `τh^{−2}𝓔`**。`h ≤ 1` なので、l² の D を `τh^{−2}𝓔` で抑える文は、成るが半分の冪だけ緩い。`τ ≍ h²` なら前は `Ch^{1/2}𝓔`、後ろは `C𝓔`。

## 3. 照らし（自分の小さい台本。1 コア・1 分以内。方式の実装は使っていない）

曲線の空間 φ̃、(ア)(イ)(ウ) の最小二乗、予測・段・面積の 1 歩を、速度を与えて書いた物（相は 1 つ、曲線の求積は半節点で割った Gauss 10 点）。
- (2.5d) の左右の差：並進・回転・渦の流れ、`σ_n` が 0 と `1e−3` の乱数の 6 組で、W の `7e−15` 倍以下（`σ_n` 在りで項の大きさは `1e−2`）。(ウ) の残差 `1e−13` 以下。λ の厳密な式は 6 組とも 9 桁以上一致。
- 誤差の無い流れ：円の並進・円の回転（剛体）は D が丸めのまま（`1e−14`）。渦の流れ（円が歪む）は `T/τ = 10・20・40・80` で傾き 2.06・2.03・2.01（`N_c = 64`。32 でも同じ）。**`τ²` は落とせない**。
- 回転の流れ＋格子の波長の乱れ u_n（発散 0、`‖u_n‖_{L²} = 𝓔`、`N_c = 40・80・160`、`H = 2.5h`、`𝓔 = h⁴`、`τ = h²`）：1b の行 `/(τ²𝓔)` の傾きは、l² で −1.45・−1.59（曲線の全周の乱れ）と −1.38・−1.47（1 か所の乱れ）、最大ノルムで 1 か所の乱れは −1.88・−2.11。**l² で −3/2、最大で −2**。
- 並進の流れ＋同じ乱れ：1b は 0（`∂_sV = 0`）。予言どおり。
- 歩を足した物（乱れを円と一緒に回す。T = 0.2、`N_c = 20・40・80`）：`D/(τh^{−3/2}𝓔)` = 0.005・0.004・0.005 で一定。`D/(τh^{−2}𝓔)` は 0.002・0.001・0.001 で減る。

## 4. 照らし（ここから、固定の後に書いた）

「判」は、書き手の (2.5e)・(e) の表・補題 N・(K-t)・6 節の 3 行めの文が (2.5d) から出るか。

| 番 | 項 | 書き手 | 自分 | 判 |
| --- | --- | --- | --- | --- |
| 1 | (2.5d) そのもの | 厳密 | 同じ。(ウ) の行の求積は実装で半節点ごとの Gauss 25 点（`t4.py` の `nodes`。被積分は区分 13 次）なので厳密で、歩ごとの求積の差も出ない | 成る |
| 2 | 滑らか × 滑らか | 1 歩 `Cτ²(τ + H²)`、和 `C(τ² + τh²)`（補題 N） | 1a の `Cτ³` は同じ。1c の整合を `h⁴` と書いたのは、4 節の表を読んだだけで、K\* の接線の分の整合は引いていない。**証明の在る `τ²H²` を採る（直し）** | 成る。ただし (2.5e) の式には `τh²` が書かれていない（`τ ≍ h²` では `τ²` の内。`τ ≪ h²` では内でない） |
| 3 | 滑らか × 誤差（`e_m`・`e_n`） | 1 歩 `Cτ²h^{−3/2}(‖e_m‖ + ‖e_n‖)`、式では `τh^{−2}` | 1 歩 `Cτ²h^{−3/2}𝓔`、和 `CTτh^{−3/2}𝓔`。計算で l² の傾き −1.5、最大で −2 | 成る（l² では `h^{1/2}` 緩い） |
| 4 | 滑らか × 曲線の誤差 | 1 歩 `Cτ²h^{−1}‖ξ_θ‖_{H¹}`、和 `Ch·max‖ξ_θ‖_{H¹}` | 1c で `h^{−1}` を落としていた。**誤りは自分の側（直し）**。`K*_Xw ≈ w + s·t_X`、`s = β − w·t`（番号のすべり）、`t_X` は `∂_sν` を含むので、`∂_s` で `s∂_s²ν` が出る | 成る |
| 5 | 誤差 × 誤差 | 2 次。窓 `h^{−3/2}𝓔 ≤ 1` で 1 次に | `Cτ²h^{−7/2}𝓔²`（`‖P_μ(fg)‖_{l²} ≤ CH^{−1/2}‖f‖‖g‖`）。書き手の窓では `τ²h^{−2}𝓔`、和 `CTτh^{−2}𝓔`：**(2.5e) の `h^{−2}` がちょうど要る所**。窓 `h^{−2}𝓔 ≤ 1`（6 節の帰納・`R ≤ c₀h^{5/2+δ}` が持つ）なら `h^{−3/2}` | 成る |
| 6 | 誤差 × 曲線の誤差、曲線の誤差 × 曲線の誤差 | (e) の表に行が無い（表は「ほか：無い」） | 1 歩 `Cτ²H^{−1/2}(h^{−1}‖ξ_θ‖_{H¹})(h^{−3/2}𝓔 + h^{−1}‖ξ_θ‖_{H¹})`。窓 `h^{−3/2}‖ξ_θ‖_{H¹} ≤ 1`（6 節の `‖∂_sξ‖ ≤ h^{2+δ}` から）で、行 3 と行 4 の大きさに落ちる。`c_∞H^{−1/2}‖∂_sξ_θ‖ ≤ c` の窓だけでは `τ²h^{−5/2}𝓔` が残って足りない | **誰も言っていない**（ここで閉じた。式は替わらない。窓の表に使う所を 1 つ足す） |
| 7 | `λd_m` | `λ = O(τ³ + τ²h^{−1/2}𝓔)` | 3a・3b で同じ（訳は 186 の「(イ) の行」でなく、跡の `h^{−1/2}` と部分積分）。曲線の誤差の分 `Cτ²‖ξ_θ‖_{H¹}`、滑らかな分の `τ²H²`、2 次の `τ²h^{−2}𝓔²` も (2.5e) の内。`‖∂_sd_m‖` は `h^{−1}‖∂_sξ_θ‖ ≤ 1` で有界 | 成る |
| 8 | λ の中の、面積の流束の求積 `q_m` | 無い | 実装の点（節点・半節点・格子の線で割り、区間ごとに Gauss 28 点）で、`∂_σ(ψ∘X)` は区間の中で 49 次、28 点は 55 次まで厳密。(ア) の左辺も厳密。だから 0 | 成る（0 の行） |
| 9 | λ の中の、面積の残差 `α_n` | (2.5e) の表に無い。`S_σ` に入るのは `max r_k` の中の `α` だけで、和 `Σα` は入らない | λ の分は `(α_{n+1} − α_n)/L × κ` の型で、歩で足すと打ち消し、`C max|α_k|` で足りる（部分和分。`G_n = P_μ(∂_sd·∂_sX̄)` の 1 歩の替わりの和が有界である事は、滑らかな分だけ引き、誤差の分は引いていない）。Σ で粗く読めば R の `Σ\|α_n\|` の内 | **誰も言っていない**。残差 0（190 の `A(c₁) = A₀`）では 0。残差が在る時、`S_σ` に `Σ\|α_k\|` を足せば閉じる（`S_σ ≤ CR` は保たれる） |
| 10 | `σ_n` | `S_σ`（`‖σ·t‖_{H¹} + s_n`） | 4 と同じ：`‖∂_sσ‖ ≤ ‖σ·t‖_{H¹} + (1 + κ + γ^{−1/2})s_n`。λ に入る `∇A·σ_n ≤ C‖σ·n‖` も `s_n` の内。微分ごと残差に数えるので、逆不等式は要らない | 成る |
| 11 | 準補間の残り `K*(c_m − w_m)` | 和で `Ch^{5.5}` | `‖∂_s‖_Γ ≤ Ch^{−3/2}·h⁵ = Ch^{3.5}`、和 `CTτh^{3.5} = Ch^{5.5}`。同じ | 成る |
| 12 | 相手の中の `−τ²𝒫S`（両端の `w_n` だけに在り、段の `w_m` に無い）と r(ξ) | (e) の表に名が無い。補題 N は `v` が時間に滑らかな族として読む | 1 歩 `Cτ²·τ²‖∂_s(𝒫S)‖_Γ`、和 `CTτ³`。r(ξ) は `‖∂_sr‖_Γ ≤ C‖ξ‖_{H¹}` で行 4 の内 | **誰も言っていない**（ここで閉じた。式は替わらない） |
| 13 | `D₀ ≤ CH⁵`、`+H⁵` | 等間隔の始め | 同じ。長さ L が動く分は、最後に割る 1 回だけ | 成る |
| 14 | 定数の依り方 | K に依らない | 同じ。**ただし `C_D` は T（歩の数 × τ）と `c₂`（`τ ≤ c₂h²`）に依る**：`τ²·(T/τ)`、`τh^{−1} ≤ c₂h`。だから `C_ξ` と、(f) の窓 `Ch ≤ ½` も T に依る | 成る（T の句は字に無い） |
| 15 | (2.5c) と (K-t) | `C_t`、`β₀ ≥ 0.998 − CH_c` | 円の上で、対の記号の最小 0.99843（半節点ずらしなしは 0）。(2.5c) の比の上限は `N_c = 40・80・160・320` で 7.0・10.5・12.1・12.5。頭打ちの先は `1/0.0787 = 12.7`（l² の積率と L² の関数の換算）。**H の冪は失わない** | 成る（円の 1 次だけ。変わる係数は読んだだけ） |
| 16 | 6 節の 3 行めの `C(h⁴ + Kh^{3.5})` | 最大ノルム | l² の間隔のずれ `C(h⁴ + Kh⁴)` に `H^{−1/2}` で `C(1+K)h^{3.5}`。`K ≥ 1` で、書いた形の内。使い道（番号 1 つ当たりの替わり、(N)）は `h^{3/2}` 以下で足りる | 成る |

**自分の合計の直し**（1c と整合の行を直した物）：窓 `h^{−2}𝓔 ≤ 1`、`h^{−3/2}‖ξ_θ‖_{H¹} ≤ 1` の下で
> `max_{k≤n}D_k ≤ C[ D₀ + H⁵ + T( τ² + τh² + τh^{−3/2}max(𝓔 + ‖e_m‖) + τh^{−1}max‖ξ_θ‖_{H¹} + τh^{3.5} ) + S_σ + Σ_k|α_k| ]`

(2.5e) はこれを `τ ≍ h²` で緩めた物で、残差の `α` を除いて一致する。

**行 4 を決めた例**（円、節点の交互の波と乱数の `ξ = 10^{−6}`、`N_c = 40・80・160`）
| 流れ | `‖∂_s(K*_Xw − K*_X̂w)‖ ÷ ‖ξ‖_{H¹}` | (2.5d) の 1 項めの替わり ÷ `τ²‖ξ‖_{H¹}` |
| --- | --- | --- |
| 剛体の回転（すべり 0） | 1.00・1.00・1.00 | `10^{−6}` 以下（丸め） |
| 引き伸ばし `(x, −y)`（すべり在り）、法線の波 | **4.1・7.4・14.0（傾き −0.85・−0.92）** | 0.025・0.020・0.018 |
| 同、接線の波 | 0.82・1.07・1.16 | 0.005・0.002・0.001 |

- 1 列め：書き手の `h^{−1}` は落とせない。回転だけで照らすと見えない。
- 2 列め：`ċ` と `ċ_p` は、ほぼ同じ曲線の誤差を読むので差で打ち消し、D に入る分は `h^{−1}` を持たない（この例だけの観測。証明ではない）。書き手の行は成る側に緩い。

## 5. 字の直しの案（どれも次数に効かない。文書は直していない）

| 所 | 前の字 | 今の字 |
| --- | --- | --- |
| 187 の (2.5e) | `C_D(τ² + τh^{−2}·max…` | `C_D(τ² + τh² + τh^{−2}·max…`（または「`τ ≥ c₁h²` の下で」を足す）。`C_D` に「T と `c₂` に依る。K に依らない」を足す |
| 同、(e) の表 | 「ほか：無い（…全部と、上の `K*(c_m − w_m)` の行）」 | 3 行を足す：①誤差 × 曲線の誤差・曲線の誤差の 2 次（窓 `h^{−3/2}‖ξ_θ‖_{H¹} ≤ 1`）、②両端の相手の `−τ²𝒫S`（和 `Cτ³`）、③面積の残差 `α_n` |
| 同、`S_σ` の定め（付け替え 1） | `Σ_k(‖σ_k·t‖_{H¹} + s_k) + max_kr_k` | `Σ_k(‖σ_k·t‖_{H¹} + s_k + \|α_k\|) + max_kr_k`（`S_σ ≤ CR` は同じ） |
| 同、「確かめていない事」の 1 つめ | 「(2.5e) の冪 `τ² + τh^{−2}𝓔` は引き直していない」 | 「引き直した：誤差に 1 次の分は l² で `τh^{−3/2}𝓔`、`τh^{−2}𝓔` は最大ノルムと、窓 `h^{−3/2}𝓔 ≤ 1` で落とした 2 次の分」 |

## 6. 言えない事
- 計算は、速度を与えた 1 相の小さい台本だけ。方式の実装・2 相・K\* の重みは通していない。`𝓔` の代わりは、界面の近くの乱数の流れ関数の L²。
- 補題 N・系 N-1 の証明、変わる係数での (K-t)、4′ 行は引き直していない。行 9 の部分和分の誤差の分も引いていない（Σ で読めば要らない）。
- 停止の線・丸めの下での (ウ) の残差（1 節の (i)）は、`σ_n` にも `S_σ` にも名が無い。最小二乗の丸めの大きさとして扱い、数えていない。
- 落ちが無い事は示さない。探した所は、(2.5d) の 3 項 × {滑らか・整合・誤差・曲線の誤差・残差} の升と、λ の厳密な式の 6 項。

## 7. 台本

`k.py`（共通）・`t1.py`（1 節の照らし）・`t2.py`（乱れの冪）・`t3.py`（曲線の誤差と (2.5c)）・`t4.py`（(K-t) の数）。1 コア、合わせて 1 分以内。`N_c = 320` の行は `t3.py` の (4) を、波の番号 1〜5 と端の 9 つだけで流した物。

<details><summary>台本</summary>

`k.py`
```python
import numpy as np
# phi~ = quintic B-spline + B''/60, table of cell polynomials via exact piecewise formula
from math import comb, factorial
def B(x,d=0,n=5):
    x=np.asarray(x,float); s=np.zeros_like(x)
    for j in range(n+2):
        s+=(-1)**j*comb(n+1,j)*np.maximum(x+3-j,0)**(n-d)
    s=s/factorial(n-d); s[np.abs(x)>=3]=0; return s
def phi(x,d=0): return B(x,d)+B(x,d+2)/60
g,wg=np.polynomial.legendre.leggauss(10)
class C:                      # curve space, Nc knots; Gauss on half cells -> (u) row exact
    def __init__(s,Nc,half=True):
        s.N=Nc; e=np.arange(0,Nc,0.5 if half else 1.0); l=0.5 if half else 1.0
        s.q=(e[:,None]+l*(g+1)/2).ravel(); s.w=np.tile(wg*l/2,len(e))
        per=lambda x:(x+Nc/2)%Nc-Nc/2
        k=np.arange(Nc)
        s.P=phi(per(s.q[:,None]-k)); s.D=phi(per(s.q[:,None]-k),1); s.M=phi(per(s.q[:,None]-k-0.5))
        kk=per(k[:,None]-k); s.G=phi(kk)
    def fit(s,f): return np.linalg.solve(s.G,f(np.arange(s.N)*2*np.pi/s.N))
    def W(s,c): d=s.D @ c; return s.M.T @ (s.w*(d**2).sum(1))
    def Pmu(s,f): return s.M.T @ (s.w*f)
    def Kst(s,c,v):           # rows (a)(i)(u), solved by least squares
        X=s.P @ c; d=s.D @ c; Nn=np.c_[d[:,1],-d[:,0]]; V=v(X); w=s.w
        A=np.c_[s.P.T @ ((w*Nn[:,0])[:,None]*s.P), s.P.T @ ((w*Nn[:,1])[:,None]*s.P)]
        b=s.P.T @ (w*(V*Nn).sum(1))
        I=np.r_[(w*d[:,0]) @ s.P,(w*d[:,1]) @ s.P]; bi=(w*(V*d).sum(1)).sum()
        U=np.c_[s.M.T @ ((w*d[:,0])[:,None]*s.D), s.M.T @ ((w*d[:,1])[:,None]*s.D)]
        U=U-np.roll(U,-1,0)
        z=np.linalg.lstsq(np.r_[A,I[None],U],np.r_[b,bi,np.zeros(s.N)],rcond=None)[0]
        return np.c_[z[:s.N],z[s.N:]]
    def gA(s,c): d=s.D @ c; return s.P.T @ (s.w[:,None]*np.c_[d[:,1],-d[:,0]])
    def A(s,c): X=s.P @ c; d=s.D @ c; return .5*(s.w*(X[:,0]*d[:,1]-X[:,1]*d[:,0])).sum()
    def dv(s,c):
        d=s.D @ c; j=np.hypot(*d.T); M=s.P.T @ ((s.w*j)[:,None]*s.P); return np.linalg.solve(M,s.gA(c))
    def Dn(s,c):              # || P_mu b - mean ||, l2 with weight H
        W=s.W(c); j=np.hypot(*(s.D @ c).T); H=(s.w*j).sum()/s.N
        return np.sqrt(H*((.5*(W/W.mean()-1))**2).sum())
def step(s,c,v,t,tau,un=None,em=None,sig=None,A0=None):
    f=lambda tt,no: (lambda X: v(X,tt)+(no(X) if no else 0))
    cp=s.Kst(c,f(t,un)); ct=c+tau/2*cp; cd=s.Kst(ct,f(t+tau/2,em)); d=s.dv(ct)
    sig=np.zeros_like(c) if sig is None else sig
    A0=s.A(c) if A0 is None else A0
    Z=c+tau*cd+sig; a=s.A(d); b=(s.gA(Z)*d).sum(); r=s.A(Z)-A0
    lam=-2*r/(b+np.sqrt(b*b-4*a*r))
    return Z+lam*d,dict(cp=cp,cd=cd,ct=ct,d=d,lam=lam,sig=sig)
```

`t1.py`
```python
from k import *
rng=np.random.default_rng(1); TP=2*np.pi
def ell(a,b,x=0.): return lambda p: np.c_[x+a*np.cos(p),b*np.sin(p)]
rot=lambda X,t: np.c_[-X[:,1],X[:,0]]
tra=lambda X,t: np.tile([0.7,0.3],(len(X),1))
vor=lambda X,t: (1+.5*np.sin(3*t))*np.c_[np.sin(X[:,0])*np.cos(X[:,1])+.3*np.cos(2*X[:,1]),-np.cos(X[:,0])*np.sin(X[:,1])]
def rel(s,c,v,tau,**k):
    c1,i=step(s,c,v,.2,tau,**k); D=s.D; cd,cp,ls=D @ i['cd'],D @ i['cp'],D @ (i['lam']*i['d']+i['sig']); Xb=D @ ((c+c1)/2)
    T=[tau**2*s.Pmu((cd*(cd-cp)).sum(1)),tau*s.Pmu((cd*ls).sum(1)),2*s.Pmu((ls*Xb).sum(1))]
    m=lambda a:a-a.mean(); L=m(s.W(c1)-s.W(c)); R=m(sum(T)); u=s.Pmu((D @ i['ct']*cd).sum(1))
    # exact lambda formula
    g=s.gA; q=(g(i['ct'])*i['cd']).sum(); sg=i['sig']; cb=(c+c1)/2
    lam=(-(tau**2/2)*(g(i['cd']-i['cp'])*i['cd']).sum()-tau*q-(g(cb)*sg).sum()-tau/2*(g(sg)*i['cd']).sum())/((g(cb)*i['d']).sum()+tau/2*(g(i['d'])*i['cd']).sum())
    W0=s.W(c).mean()
    return np.abs(L-R).max()/W0,[np.abs(m(t)).max()/W0 for t in T],np.abs(m(u)).max()/W0,i['lam'],lam,q
print('(1) identity: |L-R|/W, sizes of 3 terms/W, (u) residual, lambda, lambda(formula), q')
for nm,v in (('tra',tra),('rot',rot),('vor',vor)):
  for sg in (0,1e-3):
    s=C(48); c=s.fit(ell(1,.8,.3)); print(nm,sg,rel(s,c,v,.03,sig=sg*rng.standard_normal(c.shape)))
print('(2) smooth flow, no error: D_N at T=0.6')
for nm,v,sh in (('tra',tra,ell(1,1,.3)),('rot',rot,ell(1,1,.3)),('vor',vor,ell(1,1,.3))):
  for N in (32,64):
    p=None
    for n in (10,20,40,80):
      s=C(N); c=s.fit(sh); D0=s.Dn(c); A0=s.A(c)
      ls=0
      for j in range(n): c,i=step(s,c,v,j*.6/n,.6/n,A0=A0); ls+=abs(i['lam'])
      D=s.Dn(c); print(nm,N,n,'D0 %.2e DN %.3e'%(D0,D),'slope %.2f'%(np.log2(p/D) if p and D>1e-14 else 0),'sum|lam| %.2e'%ls); p=D
```

`t2.py`
```python
from k import *
TP=2*np.pi; r=2.5
rot=lambda X,t: np.c_[-X[:,1],X[:,0]]
U=np.array([.7,.3]); tra=lambda X,t: np.tile(U,(len(X),1))
circ=lambda p: np.c_[np.cos(p),np.sin(p)]
class Noise:                     # u = curl of random tensor phi~ stream function, nodes within 2h of the circle
    def __init__(s,h,rng,local=False):
        s.h=h; m=int(1.6/h)+4; k=np.arange(-m,m+1); s.k0=-m
        R=np.hypot(*np.meshgrid(k*h,k*h,indexing='ij')); s.c=rng.choice([-1.,1.],R.shape)*(np.abs(R-1)<2*h)
        if local:
            a,b=np.meshgrid(k*h,k*h,indexing='ij'); s.c*=(np.hypot(a-1,b)<3*h)
        s.sc=1.; x=(np.arange(-3,3)[:,None]+(g+1)/2).ravel()  # exact L2 norm by 1-D Gram matrices
        n=len(k); f=lambda d:np.array([ (np.tile(wg/2,6)*phi(x,d)*phi(x-j,d)).sum() for j in range(6)])
        T=lambda v:sum((np.diag(np.full(n-j,v[j]),j)+(np.diag(np.full(n-j,v[j]),-j) if j else 0)) for j in range(6))
        G0,G1=T(f(0)),T(f(1)); s.L2=np.sqrt((s.c*(G0 @ s.c @ G1)).sum()+(s.c*(G1 @ s.c @ G0)).sum())
    def __call__(s,X):
        o=np.zeros_like(X); xi=X/s.h; i0=np.floor(xi).astype(int)
        for a in range(-2,4):
            for b in range(-2,4):
                A=i0[:,0]+a; Bk=i0[:,1]+b; c=s.c[A-s.k0,Bk-s.k0]*s.sc/s.L2/s.h*s.h
                u,w=xi[:,0]-A,xi[:,1]-Bk
                o[:,0]+=c*phi(u)*phi(w,1); o[:,1]-=c*phi(u,1)*phi(w)
        return o/s.h*s.h   # psi = h*coef -> |u|~coef/L2 ; norm fixed below
def norm(nz):                    # u = curl(psi), psi=h*c phi phi => ||u||_L2 = h*L2(c); rescale to 1
    nz.sc=1/nz.h; return nz
sl=lambda a,h:' '.join('%.2f'%(np.log(a[i+1]/a[i])/np.log(h[i+1]/h[i])) for i in range(len(a)-1))
Ns=(40,80,160)
for nm,v in (('rot',rot),('tra',tra)):
  for loc in (0,1):
    res=[]
    for Nc in Ns:
      h=TP/Nc/r; acc=[]
      for sd in range(4):
        rng=np.random.default_rng(sd); nz=norm(Noise(h,rng,loc)); s=C(Nc); c=s.fit(circ); tau=h*h; E=h**4
        c1,i=step(s,c,v,0,tau,un=lambda X:E*nz(X)); D=s.D; W0=s.W(c).mean(); H=TP/Nc
        cd,cp=D @ i['cd'],D @ i['cp']; t=s.Pmu((cd*(cd-cp)).sum(1))/W0; t-=t.mean()
        ls=2*s.Pmu(((D @ (i['lam']*i['d']))*(D @ ((c+c1)/2))).sum(1))/W0; ls-=ls.mean()
        dd=(D @ i['cp']-D @ s.Kst(c,lambda X:v(X,0)))/H; dl=np.sqrt(H*(dd[::1]**2*s.w[:,None]).sum())
        acc.append([np.sqrt(H*(t**2).sum()),np.abs(t).max(),dl,abs(i['lam'])/tau**2,np.sqrt(H*(ls**2).sum())/tau**2])
      res.append(np.array(acc).max(0)/E)
    hs=[TP/n/r for n in Ns]; res=np.array(res).T
    print(nm,'local' if loc else 'ring')
    for n,a in zip(('T1/tau^2/E  l2','T1/tau^2/E max','|d_s delta|/E L2','|lam|/tau^2/E','T3/tau^2/E l2'),res): print('  %-18s'%n,['%.3e'%x for x in a],'pow',sl(a,hs))
print('accumulated, tau=h^2, E=h^4, noise in y_n moving with the circle, T=0.2')
for nm,v in (('rot',rot),('tra',tra)):
  Ds=[]
  for Nc in (20,40,80):
    h=TP/Nc/r; tau=.2/round(.2/h/h); E=h**4; s=C(Nc); c=s.fit(circ); A0=s.A(c)
    nz=norm(Noise(h,np.random.default_rng(0)))
    for j in range(round(.2/tau)):
      t=j*tau
      if nm=='rot':
        Q=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]]); un=lambda X:E*nz(X @ Q) @ Q.T
      else: un=lambda X:E*nz(X-t*U)
      c,i=step(s,c,v,t,tau,un=un,A0=A0)
    Ds.append(s.Dn(c))
  hs=[TP/n/r for n in (20,40,80)]
  print(nm,['%.3e'%d for d in Ds],'slope',sl(Ds,hs),' D/(tau h^-1.5 E)',['%.3f'%(d/h**4.5) for d,h in zip(Ds,hs)],' D/(tau h^-2 E)',['%.3f'%(d/h**4) for d,h in zip(Ds,hs)])
```

`t3.py`
```python
from k import *
TP=2*np.pi; r=2.5
rot=lambda X,t: np.c_[-X[:,1],X[:,0]]
stn=lambda X,t: np.c_[X[:,0],-X[:,1]]
circ=lambda p: np.c_[np.cos(p),np.sin(p)]
sl=lambda a,h:' '.join('%.2f'%(np.log(a[i+1]/a[i])/np.log(h[i+1]/h[i])) for i in range(len(a)-1))
Ns=(40,80,160); hs=[TP/n/r for n in Ns]
print('(3) curve error: xi = 1e-6 * grid-scale; delta = K*_X w - K*_Xhat w')
for nm,v in (('rot',rot),('strain',stn)):
  for typ in ('normal','tangent'):
    R=[]
    for Nc in Ns:
      s=C(Nc); c=s.fit(circ); p=np.arange(Nc)*TP/Nc; H=TP/Nc; tau=(H/r)**2
      best=np.zeros(4)
      for sd in range(4):
        z=(np.random.default_rng(sd).choice([-1.,1.],Nc) if sd else (-1.)**np.arange(Nc))
        x=1e-6*z[:,None]*(circ(p) if typ=='normal' else np.c_[-np.sin(p),np.cos(p)])
        L2=lambda f:np.sqrt((s.w*(f**2).sum(1)).sum()*H)
        xi=np.sqrt(L2(s.P @ x)**2+L2(s.D @ x/H)**2)
        dl=s.Kst(c+x,lambda X:v(X,0))-s.Kst(c,lambda X:v(X,0))
        def T1(cc):
          _,i=step(s,cc,v,0,tau); a,b=s.D @ i['cd'],s.D @ i['cp']; t=s.Pmu((a*(a-b)).sum(1)); 
          l=s.D @ (i['lam']*i['d']); u=2*s.Pmu((l*(s.D @ i['ct'])).sum(1)); return (t-t.mean())/H**2,(u-u.mean())/H**2
        A,B=T1(c+x),T1(c); f=lambda q:np.sqrt(H*(q**2).sum())
        best=np.maximum(best,[L2(s.P @ dl)/xi,L2(s.D @ dl/H)/xi,f(A[0]-B[0])/xi,f(A[1]-B[1])/xi/tau])
      R.append(best)
    R=np.array(R).T
    for n,a in zip(('|delta|/|xi|H1','|d_s delta|/|xi|H1','dT1/(tau^2|xi|H1)','dT3/(tau^3|xi|H1)'),R): print(nm,typ,'%-20s'%n,['%.2e'%q for q in a],'pow',sl(a,hs) if a.min()>1e-7 else '-')
print('(4) (2.5c): sup of |b-mean| / (|nu|+H|d nu|+H|xi_t|+D) over waves and random, circle')
for Nc in Ns:
  s=C(Nc); c=s.fit(circ); p=np.arange(Nc)*TP/Nc; H=TP/Nc; n=circ(p); t=np.c_[-np.sin(p),np.cos(p)]
  dX=s.D @ c; X=s.P @ c; J=np.hypot(*dX.T); th=dX/J[:,None]; nh=np.c_[th[:,1],-th[:,0]]
  L=lambda f:np.sqrt((s.w*f**2).sum()*H); m=0; mt=9
  for k in range(1,Nc//2+1):
    for z in (np.cos(k*p),np.sin(k*p)):
      for an,at in ((1,0),(0,1),(1,1),(1,-1)):
        x=1e-6*(an*z[:,None]*n+at*z[:,None]*t); d=s.D @ x; b=(th*d).sum(1)/J; b=b-(s.w*b).sum()/Nc
        nu=((s.P @ x)*nh).sum(1); xt=((s.P @ x)*th).sum(1); dn=(d*nh).sum(1)/H+xt*(-1)*(-1)
        dn=(d*nh).sum(1)/H  # n.d_s xi = d_s nu + kappa xi_t (>= up to H|xi_t|)
        P=s.Pmu(b); D=np.sqrt(H*((P-P.mean())**2).sum())
        if L(b)>1e-14: m=max(m,L(b)/(L(nu)+H*L(dn)+H*L(xt)+D))
        if an==0 and np.abs(z).max()>.5: mt=min(mt,D/L(b))
  print(Nc,'sup ratio %.3f'%m,' min D/|b| for tangential waves %.4f'%mt)
```

`t4.py`
```python
from k import *
TP=2*np.pi
N=64; s=C(N); k=np.arange(N); a=9;b=9;z=9
for j in range(1,N//2+1):
    e=np.exp(1j*TP*j*k/N); f=s.D @ e; g_=s.M @ e
    ip=abs((s.w*f*g_.conj()).sum()); nf=np.sqrt((s.w*abs(f)**2).sum()); ng=np.sqrt((s.w*abs(g_)**2).sum())
    a=min(a,ip/nf/ng); b=min(b,np.linalg.norm(s.Pmu(f))/nf); 
    P0=s.P @ e; z=min(z,abs((s.w*f*P0.conj()).sum())/nf/ng)
print('normalised pairing min %.5f ; l2 of moments min %.5f ; without half shift %.1e'%(a,b,z))
```

</details>

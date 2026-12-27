副：K-873-id-sabun
枝：k/873-id-sabun
先に見た物：#873 の本文、コメント 8091028399（ユーザーの答え）、8091276734（下書き 2。これより後の投稿は一覧に無い）

# #873 対応表の下書き 2 と main 5622e2f5 の差

読んだ版：main `73625d4e`（下書き 2 の版）と `5622e2f5`。研究のリポジトリの手元のクローン（読むだけ）。

## 結論
- **足りない行：66**。内訳は、A＝台帳の新しい項 10、ノートだけの文・式 10（計 20）と、B＝187 の 2.0 節に新しく出来た札【仮】【量】【相】【出】で ID の無い物 46。B は下書きの分け方なら「節の札」にする道もあるが、5 節などから節をまたいで引かれるので、決まり 2・7 では行が要ると読んだ（判断は F）。
- **指す物が変わった行：18**。内訳は本線の表 12、残りの表（3b）6。旧い記号 (Z3) は仮定でなくなった（行 24 は指す先が無い）。
- **衝突：新しい物は見つけた範囲で 0、消えた物 1（定理 K の 2 つめの意味）**。下書きの 87 個は 86 個になる。G の道具は流していない。
- 台帳は 139 項から 150 項（足し 11、消し 0）。足し 11 のうち C.LemmaN は行 44 が在り、旧い ID を足すだけ。Lean の宣言は 619 から 1039（足し 424、消し 4）。台帳の `lean` が引く名は 69 から 72。

案の ID と名は、この副の案（道具の形の点検は未実施）。所の数字は 5622e2f5 の行番号。

## 1. 足りない行 A（20）

| 旧い記号 | 案の ID | 日本語の短い名 | 出る所 |
| --- | --- | --- | --- |
| `H.Qmass`・【仮 14】 | `Asm.QuadratureRemainder/Asm.CarriedMassEquivalence` | 運んだ質量の点の和の同等 | 187:72、台帳 |
| `H.beta2`・仮定 (β₂) | `Asm.SharedTableMap` | 続く段の結び表の共通写し | 192:593、台帳 |
| `C.Gamma`・補題 Γ・【出 2】 | `Lem.InterfaceRegularity` | 界面の滑らかさの階の補題 | 187:121、台帳 |
| `C.OmegaGap`・補題 ω | `Lem.SampleIterationResidual` | 像の曲線の標本の反復残り | 187:1021、台帳 |
| `C.LemmaNp`・補題 N⁺（(N⁺1)(N⁺2)） | `Lem.NormalVelocityDerivatives` | 節点速度の法線分の二階微分 | 187:906、台帳 |
| `C.LemmaNpThree`・(N⁺3) | `Lem.NormalVelocityDerivatives/Lem.PointwisePartnerGap` | 点ごとの相手との速度の差 | 187:912、台帳 |
| `C.LipDD`・補題 Δ | `Lem.SolutionCurveDifference` | 続く二曲線の解の差の上界 | 187:926、台帳 |
| `C.NuGap`・補題 ν1 | `Thm.LocalBalance/Lem.CurveErrorGap` | 隙間の中の曲線誤差の微分 | 192:369、台帳 |
| `C.NuDecay`・命題 ν2 | `Thm.LocalBalance/Prop.CurveErrorDecay` | 曲線誤差の二階微分の時間和 | 192:628、台帳 |
| `T.L842b`・192 の系 5 | `Thm.LocalBalance/Cor.SharedTable` | 局所の収支：共通写しあり | 192:601、台帳 |
| (N3) | `Thm.LocalBalance/Asm.CurveErrorSum` | 入力：曲線の誤差の時間の和 | 192:143 |
| 補題 ν3 | `Thm.LocalBalance/Lem.CurveStepChange` | 曲線のずれの一歩の替わり | 192:664 |
| 補題 ν4 | `Thm.LocalBalance/Lem.TableSwitchPairing` | 表の替わりと誤差の対の上界 | 192:670 |
| 系 N-1 | `Lem.ReferenceVelocityApprox/Cor.SlopeBound` | 相手の節点速度の傾きの限り | 187:718 |
| 系 N-2 | `Lem.ReferenceVelocityApprox/Cor.SpacingFormula` | 節点の間隔の式への当てはめ | 187:719 |
| 系 N-3 | `Lem.ReferenceVelocityApprox/Cor.TangentSliding` | 接線の偏りの式への当てはめ | 187:720 |
| 式 (2.4)（192 が引く） | `Lem.IndexShift/Prop.ShiftedNormalGap` | 番号ずらし前後の法線の差 | 187:776 |
| 式 (2.5)（192 が引く） | `Prop.ShiftedCurveBound` | ずらした曲線の誤差の上界 | 187:837 |
| 式 (2.5e)（台帳が引く） | `Prop.NodeSpacingBound` | 節点の間隔の偏りの上界 | 187:826 |
| 式 (2.8b)（192 が引く） | `Prop.GapMaxInterpolation` | 隙間の最大値の補間の不等式 | 187:864 |

## 2. 足りない行 B（46。187 の 2.0 節の表の札。187:59〜）
既に行が在るので数えない物：【仮 5】= `Asm.EqualOrCorner`、【仮 6】= `Asm.CornerPassCount`、【仮 7】= `Asm.GridTangency`、【仮 8】= `Asm.CurveStretch`、【仮 17】= `Thm.AreaPreservingMap/Asm.BandBelowReach`（中身が同じと読んだ）、【仮 18】= `Asm.SolverResidual`、【仮 25】= 行 36、【出 4】= `Lem.GapMaxNorm`（同じ結論と読んだ）。【仮 14】【出 2】は A。【相 8】は「187 では使わない」ので行を立てない。

| 旧い記号 | 案の ID | 日本語の短い名 | 出る所 |
| --- | --- | --- | --- |
| 【仮 1】 | `Asm.SmoothExactSolution/Asm.PhaseRegularity` | 厳密解の相の中の滑らかさ | 187:59 |
| 【仮 2】 | `Asm.SmoothExactSolution/Asm.PointwiseRegularity` | 厳密解の各時刻の滑らかさ | 187:60 |
| 【仮 3】 | `Asm.SmoothExactSolution/Asm.ProblemType` | 界面一本の問題の型の限定 | 187:61 |
| 【仮 4】 | `Asm.SmoothExactSolution/Asm.InitialCompatibility` | 始めの時刻の両立条件 | 187:62 |
| 【仮 9】 | `Asm.QuadratureRemainder/Asm.StageRemainder` | 段の求積の残りの限り | 187:67 |
| 【仮 10】 | `Asm.QuadratureRemainder/Asm.EndProjectionRemainder` | 終わりの射影の求積の残り | 187:68 |
| 【仮 11】 | `Asm.QuadratureRemainder/Asm.SeamRatioSum` | 継ぎ目の内積の比の和 | 187:69 |
| 【仮 12】 | `Asm.QuadratureRemainder/Asm.ArcLengthRule` | 曲線の弧長の求積の条件 | 187:70 |
| 【仮 13】 | `Asm.QuadratureRemainder/Asm.ViscousMatrixEquivalence` | 粘性の行列の求積の同等 | 187:71 |
| 【仮 15】 | `Asm.QuadratureRemainder/Asm.ThetaSamples` | 面積写像の標本の条件 | 187:73 |
| 【仮 16】 | `Asm.QuadratureRemainder/Asm.SampleUpperBound` | 標本の数の上の側の限り | 187:74 |
| 【仮 19】 | `Asm.StepAndStart/Asm.StepRange` | 刻みと格子の幅の比の範囲 | 187:77 |
| 【仮 20】 | `Asm.StepAndStart/Asm.UniformStartNodes` | 始めの節点を等間隔に置く | 187:78 |
| 【仮 21】 | `Asm.DensityWeightedMean` | 密度で重みをつける平均 | 187:79 |
| 【仮 22】 | `Asm.SmallEnoughWidth` | 格子の幅が十分に小さい事 | 187:80 |
| 【仮 23】 | `Asm.WideStepConditions` | 広い刻みの節だけの仮定 | 187:81 |
| 【仮 24】 | `Asm.HigherRegularityQuadrature` | 高い次数用の階と求積の条件 | 187:82 |
| 【量 1】 | `Def.CurveError` | 曲線の節点の誤差と成分 | 187:88 |
| 【量 2】 | `Def.ErrorEnergy` | 速度と界面の誤差の量 | 187:89 |
| 【量 3】 | `Def.VelocityError` | 段と両端の速度の誤差 | 187:90 |
| 【量 4】 | `Def.ShiftedCurveError` | 番号をずらした曲線の誤差 | 187:91 |
| 【量 5】 | `Def.RunningMaxError` | 今までの誤差の最大の量 | 187:92 |
| 【量 6】 | `Def.PredictionDeviation` | 予測の曲線と像のずれ | 187:93 |
| 【量 7】 | `Def.ExactSourceFields` | 厳密解だけから作る場 | 187:94 |
| 【量 8】 | `Def.JumpSlipSymbols` | 三つの意味を持つ量の字 | 187:95 |
| 【量 9】 | `Def.EndpointSlip` | 両端の接線の滑りの量 | 187:96 |
| 【量 10】 | `Def.ReplacementTerms` | 表の取り替えで出る項 | 187:97 |
| 【量 11】 | `Def.TableSwitchCounts` | 結びの表が替わる所の数 | 187:98 |
| 【量 12】 | `Def.ResidualTotal` | 反復と丸めの残差の総量 | 187:99 |
| 【量 13】 | `Def.ThetaGap` | 面積写像の前後の隙間 | 187:100 |
| 【量 14】 | `Def.EtaSymbols` | 二つの意味を持つ差の字 | 187:101 |
| 【量 15】 | `Def.SeamRatio` | 歩の継ぎ目で掛かる比 | 187:102 |
| 【量 16】 | `Def.ProjectionDissipation` | 射影が落とす一歩の散逸 | 187:103 |
| 【相 1】 | `Def.StageComparisonField` | 段で比べる相手の速度場 | 187:108 |
| 【相 2】 | `Def.EndComparisonField` | 両端で比べる相手の速度場 | 187:109 |
| 【相 3】 | `Def.DiscretePartners` | 方式の空間の比べる相手 | 187:110 |
| 【相 4】 | `Def.PartnerCurves` | 比べる相手の曲線の組 | 187:111 |
| 【相 5】 | `Def.WideStepPartners` | 広い刻みの節の比べる相手 | 187:112 |
| 【相 6】 | `Def.CorrectedExpansionPartner` | 主の誤差を足した比べる相手 | 187:113 |
| 【相 7】 | `Def.SingleTablePartners` | 表一つの相手と取り直し | 187:114 |
| 【出 1】 | `Lem.StepValueReading` | 歩の時刻の値の読みの補題 | 187:120 |
| 【出 3】 | `Lem.SourceTimeRegularity` | 厳密解の場の時間微分の階 | 187:122 |
| 【出 5】 | `Lem.NumericalCurveGeometry` | 数値の曲線の形の性質 | 187:124 |
| 【出 6】 | `Lem.EndProjectionStability` | 終わりの射影の重みつき安定 | 187:125 |
| 【出 7】 | `Lem.InductionWindow` | 帰納で保つ誤差の窓の範囲 | 187:126 |
| 【出 8】 | `Lem.StageTimeValues` | 段の時刻の力を含む量の値 | 187:127 |

【量 8】（a が 3 つ）と【量 14】（η が 2 つ）は、札 1 つが 2 つ以上の物を指すので、決まり 4 では分ける必要が在る（上は 1 行で仮置き）。

## 3. 指す物が変わった行（18）

| 下書きの行 | 旧い記号 → 案の ID | 日本語の短い名 | 何が変わったか | 出る所 |
| --- | --- | --- | --- | --- |
| 本線 2 | 192 系 1 → `…/Cor.Main` | 局所の収支：角の条件つき | 中身の「全部の箱 3.5 次」は主張の数。今の証明で言えるのは 3 次（3.5 次は系 5） | 192 §3 |
| 本線 3 | 系 2 → `…/Cor.Fallback` | 局所の収支：角の条件なし | 次数が下がった（F ≤ Ch^{2.5}）。「p = 3.5 の列」は残り、q = 2.5 が足された | 192 §3 |
| 本線 5 | 系 4 → `…/Cor.MaxBox` | 局所の収支：最大の箱と止まった帯 | 「定めから直に（F^大 ≤ h^{−1}F）」から「分ごとに直に読む」へ。h^{−1}F は半次弱いと書かれた | 192 §3 |
| 本線 8 | (R1) → `…/Lem.PartnerKink` | 比べる相手の折れの分 | 相手の時間 2 次の分の折れが入り、h^8 → h^7 | 192 §2・§5 |
| 本線 11 | (R4) → `…/Lem.RemapSmallTerms` | 写しの高い行の分（a〜i） | 曲線の誤差 Ξ_n の行が入り、今の仮定で次数を決める。「小さい項」の語 SmallTerms は合わない | 192 §2・§7 |
| 本線 24 | (Z3) → `…/Asm.PointMapSum` | 点の写しの残りの和の線 | **仮定 (Z3) は欠番**。丸めの項は右辺に残る。行は「旧い字だけ」にするか、丸めの項の定義へ | 192 §2 |
| 本線 36 | (E2)⁺（`H.E2p`） → `…/Asm.HalfStepCorners` | 半歩で角の中外が替わる回数 | 文が替わった（段の表にだけ在る結びが在る歩の数。【仮 25】）。定理の仮定でなく、言えていない 4.5 次の条件。ID・名・親を付け直す | 187:83、台帳 |
| 本線 43 | 補題 θ → `Lem.IndexShift` | 節点の番号のずらしの存在 | main に入った（注の「main に無い」を外す） | 187:756 |
| 本線 44 | 補題 N → `Lem.ReferenceVelocityApprox` | 比べる相手の速度の近似 | main に入り、台帳 `C.LemmaN` が出来た。中身の行と旧い ID を書ける | 187:665、台帳 |
| 本線 47 | (E1) → `Asm.SmoothExactSolution` | 厳密解の相ごとの滑らかさ | γ>0、力と荷重の時間の連続が足され、【仮 1〜4】に分かれた | 187 §2.0、台帳 |
| 本線 51 | (Q) 求積 → `Asm.QuadratureRemainder` | 1 歩の求積の残りの限り | 【仮 9〜17】の 9 つに分かれた（`H.Qmass` は別の台帳の項） | 187 §2.0 |
| 本線 54 | (S) → `Asm.StepAndStart` | 刻みの比と始めの誤差 | 【仮 19】と【仮 20】に分かれ、5.3 節だけの刻みの範囲が足された | 187:77-78 |
| 3b の 2 | F1〜F8・L1〜L8 → 節の札 | 定数の表の行 | L9〜L11 が足された | 187:1712-1716 |
| 3b の 9 | (j0)〜(j3) → 節の札 | 補題 J∞ の使い方の行 | (j4) と (jω) が足された | 187:1012 ほか |
| 3b の 10 | (2.3)〜(2.8) → 式の番号 | 番号ずらしの組の式 | main に入り、(2.4)(2.5)(2.5e)(2.8b) は外から引かれる（A の行） | 187:768-864 |
| 3b の 11 | (N0)〜(N2)・(N-Q) → 親の札 | 補題 N の結論と仮定の札 | main に入った。(N-K)(N-X)(N-v)(N-t)、(n0)〜(n4) も在る | 187:665-712 |
| 3b の 15 | (G)(N)(Z)(P)(R) → 親の札 | 定理 L の仮定の組の見出し | (N) は 3 行（N3 が増）、(Z) は 2 つ（Z3 が欠番） | 192 §2 |
| 3b の 33 | 「定理 K（結びの安定）」 → 迷い | 粘性の行列の求積の同等 | 191 が名の取り違えと書いて直した。行と案の `Prop.ViscousQuadratureEquiv` の「定理 K」の扱いは不要に（指す物は【仮 13】） | 191:48 |

行の数えに入れない注：定理 B（本線 34）は台帳で `narrowed`・4 次まで・本線の外になった。ID と名は合ったまま。命題 A″（本線 32）は m_s^{−2} → m_s^{−1}、定理 L（本線 1）は名の欄の次数が替わったが、下書きの行の字には掛からない。

## 4. 衝突
- 消えた：#49「定理 K」の 2 つめ（191 §2）。87 → 86。
- 意味が足されたが数は替わらない：(N0)〜(N2)（#50。main に入った）、L9〜L11（#35 の字の並びが伸びる。L9〜L11 に別の意味は見つけていない）。
- 新しい物：0。見た字は (N3)・(β₂)・(n0)〜(n4)・(j4)・(Δ1)(Δ2)・(δ1)〜(δ3)・(ω1)〜(ω3)・系 5・補題 Γ／ν1／ν3／ν4。全部の字を照らした訳ではない（下の「言えない事」）。
- 数えていない近い字：【仮 1】と「仮定 1」（組の札）。192 の「系 3 次」（系の側の 3 次）と「系 3」（3 番の系）。
- ID の案で気を付けた組：`Prop.NumericalDissipation` と語が同じにならないよう、【量 16】は `ProjectionDissipation` にした。
- Lean：短い名（名前空間を除いた末尾）が 2 つ以上になった物が 24（例 `theorem_A`・`Valid`・`Rows`）。全名は別なので衝突に数えていない。消えた 4 は `BudgetChain.third_order_all`・`third_order_band`（台帳の引きは `order_…` の 5 つに替わった）、`ConvergenceChain.budget_all_run`・`budget_max_run`（台帳は引いていなかった）。

## 自分で確かめた所と、読んだだけの所
- 機械で照らした：台帳の項の足し・消し・変わった欄、Lean の宣言の名の差（正規表現。旧い版で 619 となり G の数と一致）、台帳の `lean` の名が新しい版に在る事（出力に「見つからない」は 0）。
- 字を読んだ：台帳の新しい 11 項、187 の 2.0 節の表と、補題の見出し、192 の §2・§3・§9・§14、191 の差の行、下書き 2 の全文。
- 拾い読みだけ：187 の 5〜6 節の本文（証明は読んでいない）、186・190 の差（語の差と、変わった行の頭）。B の名は 2.0 節の表の 1 行から付けた。

## 使った命令（全部読むだけ）
- `gh issue view 873 --repo t0m0h1r0/ccd-two-phase --json body`、`gh api repos/t0m0h1r0/ccd-two-phase/issues/873/comments --paginate`
- `git log / diff / show / grep / ls-tree`（版は上の 2 つ）
- 台帳の照らし：`python -I`（`PYTHONDONTWRITEBYTECODE=1`。`git show <版>:docs/theory/deps.yaml` を yaml で読み、`items` の id と欄を比べた）。Lean は `^(修飾)? (theorem|lemma|def|structure|class|inductive|abbrev) 名` を名前空間つきで拾って集合の差。

## 言えない事
- ノート 188 と新しい 193〜195 は #873 の対象に無いので照らしていない。`formal/README.md`・`docs/theory/public_map.yaml`・`tools/theory/check_deps.py` の差も見ていない。
- 「足りない 66」は、名の付いた文と札を拾った数。式の番号・証明の中の札（(14.1)〜(14.3)、(Δ1) など）は、親の札とした。拾い落ちが無いとは言えない。
- G の `check_ids.py` は流していない（ID の形・重なり・名の長さは未点検）。
- 衝突 0 は、上に挙げた字について。G の拾い直し（機械の一覧の作り直し）はしていない。
- 作業の途中で、読むための写しを 4 つ作り、終わりに消した。
- 台帳の照らしの `python` は、計算の台帳を通さずに流した（問題の票 #903 の型。K 整備の指示に、入口の指定が無かった）。

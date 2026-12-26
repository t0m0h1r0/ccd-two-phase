# 形式証明（Lean 4＋Mathlib）

CREST の導出のうち、有限次元の恒等式を Lean 4 で確かめる場所（#684）。Python の包み・試験・ほかの CI とは独立している。
**ここで確かめるのは数学の命題だけ**。CREST の実装で仮定が成るかは、定理ごとの表に別に書く。

## 版（固定）
| 物 | 版 | 決めるファイル |
| --- | --- | --- |
| Lean | v4.36.0 | `lean-toolchain` |
| Mathlib | v4.36.0（`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`） | `lakefile.toml` |
| Mathlib の依存 8 つ | commit で固定 | `lake-manifest.json` |

- 選んだ訳：Mathlib の安定版の札が指す Lean に合わせた。出てから約 5 週使われた物で、直前に出た版は避けた。
- 版を替える時は、環境の担当に頼む（共有の実体は、版ごとに別の場所に作る。今の物は上書きしない）。`lake update` は流さない。

## 使い方（どのクローンからも同じ）
```
python3 -I formal/check.py                                    # 全ての証明を、きれいな写しで確かめ、公理の一覧を出す
python3 -I formal/check.py run -- lake env lean CrestFormal/X.lean   # 書いている間に 1 つ流す
python3 -I formal/check.py selftest                           # 確かめの道具の確かめ（約 1 分半）
```
- 終了の値：0 通った／1 通らない／2 引数・環境の誤り／75 今は流せない（ほかの流しが在る・使えるメモリが 10 GB 未満）／124 時間／125 メモリの上限。
- `lake`・`lean` を直に流さない。上限（同時に 1 本・4 GB・`nice`・並び 1）と、共有の実体を守る形は、この入口が掛ける。
- 共有の Mathlib は計算機に 1 つで、入口からは読むだけに見える。クローンの中には写しを作らない（`formal/.lake/packages` はリンク）。

## 書く時の決まり
- 証明は `CrestFormal/<名>.lean` に書き、`CrestFormal.lean` で読み込む。`CrestFormal.lean` と、下にファイルを持つ名のファイルは、読み込みだけにする（宣言が在ると落ちる。核の確かめ直しが 1 ファイルずつのため）。
- 許す公理は `propext`・`Classical.choice`・`Quot.sound` の 3 つだけ。`sorry`・`admit`・自前の公理・`native_decide` は落ちる。
- 環境を操作する書き方（`run_cmd`・`macro`・`elab`・`import Lean` など）と、ファイルの頭の `module` も落ちる（戦術の `module` は使える）。要る時は、入口の側を PR で替える。

## 「通った」の意味
入口は、(1) 落とす書き方が無い、(2) きれいな写しで `lake build` が通る、(3) 全ての宣言の公理が 3 つだけ、(4) コンパイルした物を leanchecker が核で確かめ直して通る、の全てが成った時だけ 0 を返す。
**命題の書き方が元の数学と合うかは、入口では分からない**（仮定に結論が入っていないか、仮定が空でないか）。人の照らしが要る。

GitHub での自動の確かめは**まだ動いていない**。`ci/formal.yml` は無効の写しで、`.github/workflows/formal.yml` に置いた時から動く（置くのは利用者）。それまでは、入口を手元で流した結果で代える。

知られている限り：Lean 自身の健全性の報告（leanprover/lean4 の 17202・17305）は、この版では直っていない。どちらも環境の操作か標準でない土台が要る物で、(1) と (4) で防ぐ。

## 証明の体系（ノート 186 の 7 節・187）との対応
**Lean が確かめたのは部品の代数と、仮定の下の推論の鎖だけ**。T7（4 次の収束）の全体も、CREST の全体も、Lean では証明していない。「今の CREST が仮定を満たす」事は、どの行も Lean の外。
| 定理 | Lean に在る部品 | Lean に無い所（紙・数） |
| --- | --- | --- |
| T2 近似 | `CcdSpace.*`、`CcdConv.ccd_first_sixth`・`ccd_second_sixth`、`CcdField.ccd_field`、`CcdTensor.tensor_error`（周期・単相）、`Finite.weights_reproduce`（結びの重みの再現）、`RightInverse.right_inverse`・`correct_bound`（拘束の右逆。一般の命題） | 切れたセル・結びを入れた後・拘束の後の次数 |
| 拘束つきの近似と数 (N) | `BlockNeumann.solve2`・`exists_unique_solution`、`OverlapSchur.node_schur`、`Rotation.*` | ε の値（`design/checks/685_*` の区間演算）・曲線への移し |
| T3 段の解 | `StepExist.step_exists`、`StepExist.segGrad_secant` | 面積の条件つきの形 |
| T4・T5 保存とエネルギー（定理 D） | `StepTheorem.step_theorem`・`seam_growth`、`StepResidual.step_points`、`Area.midpoint_map`、`Steps.midpoint_area` | 相の質量、Θ、(H1)〜(H7) を実装が満たすか、重力 |
| T7 収束（187） | `CommonTarget.identity`・`dissipated`・`stage_term`（3.2 の、共通の相手の 1 歩の式。確定の文 #685 8017990820）、`ThreeSpaces.identity`（前の 3 節の恒等式の、比べる相手を 1 歩の間**止めた**形） | 今の相手（4 つの配置に共通の空間）の側：項ごとの上界の全部（下の「収束の鎖」の節の `Core.Rem`・`SwRow`・`JRow`・`GRow`：相手の取り替え `d_n`、対の規則、段の式の残差、曲線の整合）と、視野の間の相手の差 (T)（187 に字が無い）。歩の和・Grönwall・帰納の**推論の鎖**だけは `ConvergenceChain.convergence`・`convergence_count`（仮定の下）。前の相手の側：動く相手 `w_m` への移し（E 8005935931）、(R)・1 次の項の吸収・補題 W |
| 定理 K・M・P、命題 E・W | E の、`ΣD_num` の上下の界の代数だけ（`L2.DnumSum.*`。E の土台の恒等式は T7 の行）。定理 P の右辺 `C(h^p + τ² + R)` の形と、`C`・`h₀` が走りの全称の前に在る事（`ConvergenceChain.convergence`。仮定の下の鎖だけ） | 残りの全部〔紙〕 |
| M3 セルごとの運動量 | 成立の証明は無い。在るのは条件・障害の側の `Projection.balance_determined_iff`、`SwitchProjection.budget_forces_mem` ほか | **未判定** |

- `ThreeSpaces.two_reflections`・`drift` は反対の側：空間が任意なら 1 次の項は消せない、という 2 次元の例の回転の部分。
- 187 の道で**使わない**物：`SwitchProjection.round_trip`（往復の数え）、`StepResidual.residual_sum`（空間が 2 つの列で同じ時の比べ。187 の 5.1 節は厳密解と直に比べる）、`TrBdf2.*`（今の刻みでない）。証明としては正しいまま残す。

## 定理の表（研究 #684。原文は研究 #145 7953343889 の 3）
名前は `CrestFormal.Chain.*`（定理 1〜6）と `CrestFormal.Uniform.*`（定理 7）。記号：`M = SᵀS`、`E = aᵀMa/2`、`w` は `(S₊+S₋)w = S₊a₊+S₋a₋` の解。

| 定理 | Lean の名 | 仮定 | 原文との差 |
| --- | --- | --- | --- |
| 1 | `quad_skew` | `Kᵀ = −K` | なし |
| 2 (a) | `chain_rule` | 因子 `S±`（長方形でよい）と `w` の関係 | 因子に対称・正方・正則は**要らない** |
| 2 (b) | `exists_psd_sqrt` | `M` が対称半正定値 | Mathlib の平方根 `CFC.sqrt` |
| 2 (c) | `exists_mid_velocity`、反例 `no_mid_velocity_general_factors` | `S±` が対称半正定値 | 一般の因子では成らない事を足した |
| 3 | `energy_balance`（固定の作用素）、`energy_balance_solution`（実の解） | 2 (a) と `ΔP + A w = 0` | 解の存在は仮定 `IsSolution` に置き、証明していない |
| 4 | `energy_conserved(_solution)`、`energy_nonincreasing(_solution)` | 3 と `A+Aᵀ+ΔM = 0`／`≽ 0` | 同上 |
| 4 の反例 | `no_solution_emptying_cell` | 2 セル・片方が空になる | 条件を満たす作用素でも解が無い（原文に無い足し） |
| 5 | `energy_conserved_subspace`、`symm_quad_zero_iff`、`single_vector_not_enough` | `w = Zq`、射影した式 | 必要性は**2 次形式**についてで、解が全ての `q` を取る事は言わない |
| 6 | `pressure_work`、`energy_balance_multiplier`、反例 `constraint_not_inherited` | `B w = 0` | 前後の状態が `B a = 0` でも `B w = 0` は出ない事を足した |
| 7 必要 | `conserving_necessary`、`conserving_necessary_multi` | `A c = −ΔMc`、`A+Aᵀ+ΔM = 0` | `Aᵀc = 0` と `cᵀΔMc = 0` |
| 7 必要十分 | `conserving_compatible_iff` | `ΔM` 対称 | **両立 ⇔ `cᵀΔMc = 0`** |
| 7 非増加 | `nonincreasing_compatible_iff` | `ΔM` 対称 | **両立 ⇔ `cᵀΔMc ≤ 0`** |
| 7 多数 | `conserving_sufficient_multi` | `CᵀC` 正則 | 数本の一様流 |

## CREST の表
**今の CREST の歩は、等式の形 `ΔP + Aw = 0` でなく射影の形。** この定理は、等式の形の採用を勧める物ではない（研究 #482 7947283224：等式の形は進めない）。

| 仮定 | 今の CREST で成るか | 根拠の場所 |
| --- | --- | --- |
| 質量の行列が対称半正定値で `M = SᵀS`（定理 2） | 成る（速度の基底の質量の内積の Gram 行列） | 導出（Gram の定義） |
| 前後で行の数が同じ因子と、`(S₊+S₋)w = S₊a₊+S₋a₋` を満たす中間の `w`（定理 2〜5） | 未確認 | 根拠なし（今の歩は `w` を作らない） |
| 歩が `ΔP + Aw = 0`（定理 3〜5） | 成らない（射影の形） | 研究 #482 7947283224 |
| `A + Aᵀ + ΔM = 0` か `≽ 0` を満たす輸送の作用素 `A`（定理 1・4・5） | 未確認（`A` を作っていない） | 根拠なし |
| 連立の解の存在（定理 3・4 の `IsSolution`） | 空になるセルでは、成らない場合が在る | 研究 #482 7947250981、`no_solution_emptying_cell` |
| 中間の `w` が拘束 `Bw = 0` を満たす（定理 6） | 未確認（前後の状態の `B a = 0` からは出ない） | `constraint_not_inherited` |
| 一様流が `Ac = −ΔMc` で、`cᵀΔMc = 0`（定理 7） | 未確認（離散の全質量が厳密に保たれるかに依る） | 根拠なし |

## 波 1（研究 #685）
分けて書く：証明した事（数学）／CREST で仮定が成るか／実装と一致するか（どれも照らしていない）。

| # | Lean の名 | 証明した事 | 原文より狭い所 | CREST で仮定が成るか | どの仮定を外すと落ちるか |
| --- | --- | --- | --- | --- | --- |
| A1 | `Projection.energy_nonincreasing`・`best_approximation`・`fixes` | 内積の空間の直交射影 | 内積が `ρ` の重みの L² である事は読み | 拘束つきの射影なら成る（実装との照らしは無い） | 直交でない射影：`B8` |
| A2 | `Projection.balance_determined_iff` | 収支が `(u⁺, 乗数の働き)` だけで決まる ⇔ `w ∈ V` | 乗数は `V` の上の汎関数として書く | 今の空間はセルの指示関数を含まない | `w ∉ V`（定理の「⇒」） |
| A3 | `Projection.midpoint_energy` | (ii-M) の 1 段の不等式 | 中点の式の解の存在は仮定 | 未確認 | 一体の TR-BDF2：`B9` |
| A7 | `Finite.rank_le_of_left_null` | 左の零の向きが 1 本 ⇒ 階数 ≤ 行の数 − 1 | 「ちょうど 2Nc−1」は言わない | 法線の行の和が 0 は設計の恒等式（照らしていない） | — |
| A8 | `Finite.weights_reproduce`・`nB_max` | 重み 3 組が 5 次まで再現、部分和の最大 10・55・181 | `d = 1, 2, 3` だけ | 延長の実装の重みとの照らしは無い | — |
| A9 | `Projection.projection_norm_mono`・`phasewise_lower_bound` | 抽象の 2 段（部分空間の単調・相ごとの下界の合わせ） | 相ごとの定数 `c_α > 0`、直和への分解は証明していない | 未確認 | — |
| A10 | `Projection.light_phase_lower_bound` | `‖u‖ ≥ ‖g‖/ρ`、`P_W u = g/ρ` | `W` の上の表現 `g` は仮定に置く | `W ≠ 0`・`g ≠ 0` は測りの問い | `g = 0` なら下界は 0 |
| B8 | `Projection.constrained_energy_increase`、対 `balance_of_mem` | 2 次元の有理数の例で拘束つきの最良の近似が `‖v‖² = 5 > 1` | 例 1 つ | (A) の型の空間の話 | `w ∈ V` なら起きない |
| B9 | `TrBdf2.energy_growth_with_moving_constraint` | 2 次元・`A = [[101,10],[10,1]]`・`τ = 2+√2` で `‖y₁‖ > ‖y₀‖` | 部分空間は段ごとに別の直線。滑らかに近い空間では言わない | 今の歩は TR-BDF2 の一体型を使うかに依る〔未確認〕 | 止まった部分空間では縮小（形式化していない） |
| B10 | `Finite.no_energy_preserving_map` | `rank M₁ < rank M₀` ⇒ エネルギーを保つ線形の写しは無い | `M₁` の半正定値は使わない | 空になるセルで成る | 階数が減らない時は何も言わない |
| B11 | `Finite.rowColumnEquiv` | 周期 `n×n` で、法線が連続なセルの定数 ≃ 行 `n` ＋列 `n` | 拘束は定数の部分だけ（`S` は連続と仮定） | `S` が相の中で連続な事に依る | 法線の連続を弱くすれば、この結論は出ない |

## 波 3（研究 #685、棄却の根拠）と波 1 の足し
| # | Lean の名 | 証明した事 | 仮定に残した物・限り | 今の CREST が外す仮定 |
| --- | --- | --- | --- | --- |
| B5 | `Leak.*` | 漏れの下界（セルの質量 `M` に対する）、対角の尺度の後の条件数の下界 | 後者は重い相で消える結び `c` を仮定 | 対角のセルの質量（状態は係数、エネルギーは Gram） |
| B2 | `Reading.*` | 端のモーメント `∓1/24` を行の式から導く、有限の台の形の定理 B | CCD の指数の裾に当てる上界 `η` は示していない | 読み `W̃` を持つ MAC の積分の形 |
| B1 | `Trapezoid.*` | `(ρ_A−ρ_B)(1/8−c) = 0`（塊の幅は任意） | 流束がまとまる事 (p1)・`c = 1/24`・(p2) | 内部の計量が単位 (p1)・発散の形 (p4) |
| A9 | `Phasewise.theorem_B` | 相の直和と「圧力はその相だけを見る」から全ての密度の下界 | 相ごとの定数の下界は仮定 | — |
| A10 | `Phasewise.norm_projection_ker_eq_dist` | `‖P_{ker B} c‖ = min_μ ‖c − Bᵀμ‖` | — | — |

## 波 2（研究 #685、CCD と空間 S）と B2 の足し
`h = 1`、周期。節点の jet の向きは左の節点から `g = (9,72,0,−72,−9)/180`。
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (1) | `CcdSpace.*` | `S` の jet は CCD の 2 行を満たす。逆：2 行を満たす jet は全て `S` の jet（係数は一意、`(g,q)` も一意） | `S` は基底の節点の jet の並びで定義。区分 5 次 Hermite との同一視は片の接続（`pieces_join`）まで |
| (2) | `CcdFacts.pieces_join`・`partition_of_unity`・`linear_reproduction`・`tau_compact`・`tau_sum`・`stream_divergence` | `C²`・台 6・和 1・1 次の再現・`τ` の台 5 と和 1・発散 0（点ごと） | 面の跳び・界面の文ではない |
| (3) | `CcdFacts.exact_to_degree_six` ほか | 6 次まで厳密、7 次・8 次で外れ、この形で係数は一意 | 厳密さは収束の次数でない |
| (4) | `CcdFacts.symbol_*`・`negative_dissipation_across_jump`・`dissipation_eq_quadratic` | 記号の式と `q ≥ 5`、4 点・比 100 で散逸が負 | μ が一定の時の非負は形式化していない |
| B2 | `Ends.theorem_A`・`theorem_B` | 端の欠けから定理 A・B を 1 本で | 局所性は有限の台（CCD の指数の裾には当てていない） |

## A11〜A14（研究 #685、B 7959111337）
| 番号 | Lean の名 | 仮定に残した物・限り |
| --- | --- | --- |
| (1)(3) | `Spurious.two_phase_bound`・`light_lower_bound`・`light_unbounded`・`coupled_unbounded` | 荷重の上界 `D_L・D_H` は仮定。ρ に依る荷重では D に ρ が入る |
| (2) | `Spurious.spurious_zero_iff` | 有限次元。点ごとの連続は特別な場合 |
| (4) | `Spurious.midpoint_bounds`・`midpoint_value`・`midpoint_stage_value` | 固定の空間・一定の力・解の列の存在は仮定 |
| (5)〜(8) | `surface_work`・`area_exact`・`total_energy`・`energy_grows_if_maps_differ`・`energy_same_maps` | 長さの離散の勾配と、**重力の厳密な交換**は仮定（今の歩では未解決） |
| (9)〜(11) | `set_balance`・`residual_le_dist`・`uniform_preserved` | 恒等式。セルの指示関数が空間に無い時は (10) のずれが残る |
| (12)〜(14) | `Network.solvable_iff`・`cut_necessary`・`cut_lower_bound` | スカラーの十分性（最大流）は形式化していない |
| (15) | `Network.vector_counterexample`・`vector_lower_bound` | ユークリッドのノルムでは切り口の条件は十分でない（最小の上限 `2/√3`） |

注（B 7959696188）：
- (15) の `2/√3` の**達成**（最大ノルムがちょうど `2/√3` の `F`）は式の上（#482 7959151902 の 4 節）で、定理ではない。定理は下界 `vector_lower_bound` と、`DF = r` の解が在る事・`‖F_e‖ ≤ 1` の解が無い事。
- (8) の反例 `energy_grows_if_maps_differ` は力の写像が 0（`k₁ = 0`）の例で、力が在る形の例ではない。

## 陰的中点の面積と全単射（研究 #685 の (1)〜(3)、B 7970666249）
| 番号 | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (1) | `Area.det_two` | 2×2・`tr W = 0`・`I−aW` 正則 ⇒ `det((I−aW)⁻¹(I+aW)) = 1` | 行列の恒等式 |
| (2) | `Area.det_three_diff`・`det_three_iff`・`det_three_counterexample` | 3×3・`tr W = 0`・`I−aW` 正則では、1 になる ⇔ `det W = 0`（`a ≠ 0`）。反例 `diag(1,1,−2)` | 行列の恒等式 |
| (3) | `Area.midpoint_map` | Lipschitz 定数 `L`・`(τ/2)L < 1` で、陰的中点の写像は一意・全単射、逆も Lipschitz | 全空間の写像。(1)(2) の行列がこの写像の微分である事（`W`＝中点の `∇u`、`a = τ/2`）は証明していない。発散 0 ⇒ `tr W = 0` も点ごとの読み。CREST の運びの面積が保たれる、とは言えない |

## CCD の収束（研究 #685 の (12)〜(14)、B 7970751955）
周期・等間隔・1 次元。`g = h f′`・`q = h² f″`。定数は緩い。`‖·‖` は節点の値の最大（区分 5 次の場の全体のノルムではない）。解の存在はこれらの定理に含まない。`ccd_second_sixth` の `M7`・`h7` の仮定は結論に効かない。
| 番号 | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (12) | `CcdConv.inverse_bound` | `‖g‖ ≤ (40/3)R₁+(4/3)R₂`、`‖q‖ ≤ 12D+20R₂`（`n` に依らない） | 最良の定数ではない |
| (13) | `CcdConv.error_of_truncation` | 打切りの上界 ⇒ 誤差の上界（`q` は `Δτ₁` を使う） | — |
| (14) | `CcdConv.taylor_abs`・`tau1_bound`・`tau2_bound7/8`・`tau1_diff` | `f ∈ C⁷`／`C⁸` で打切りの上界 | 導関数の列 `D k` を仮定に置く |
| 合わせ | `CcdConv.ccd_first_sixth`・`ccd_second_sixth` | `‖f′_h−f′‖ ≤ M₇h⁶/18`、`‖f″_h−f″‖ ≤ M₈h⁶/10` | 単相・周期・線形の微分。二相・切断セル・解法の次数ではない |

## エネルギー・双対・1 段の上界（研究 #685 の (4)〜(11)・(15)、B 7970666249・7970908342）
有限次元の命題。行列の形でない所は、内積を取り替えて書いている（下の「限り」）。
| 番号 | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (4) | `EnergyForm.generalized_bound` | `M` 対称正定値・`R` 対称：`|aᵀRa| ≤ ε aᵀMa`。`ε` は一般固有値 `Ra = λMa` の `|λ|` の最大 | `n` は空でない |
| (5) | `EnergyForm.bounded_iff_ker` | `M` 半正定値・`R` 対称：有界 ⇔ `ker M ⊆ ker R` | — |
| (6) | `EnergyForm.growth_product` | `E_n ≤ Π(1+ε_k) E_0` | — |
| (7) | `EnergyForm.realizable_iff`・`minimal_energy` | 実現できる ⇔ `P ⊥ ker B†`。最小の `‖c‖²` は `⟨y,P⟩`（`B B† y = P`） | `ZᵀMZ` を係数の空間の内積に取る（`B = QZ`、`B†` はその内積の随伴）。擬似逆は使わない |
| (8) | `EnergyForm.momentum_energy` | `½|P|²/m ≤ ½Σ a_i|u_i|²` | 有限の求積の形（積分の形ではない） |
| (9) | `EnergyForm.realizable_dim` | 実現できる運動量の次元 ≤ 係数の次元 | — |
| (10) | `DualBound.weak_dual` | `r = DF`・`‖F_f‖ ≤ Cℓ_f` ⇒ `Σ y·r ≤ C Σ ℓ_f‖y_src − y_dst‖` | 弱い双対だけ |
| (11) | `DualBound.annihilator_iff`・`constrained_norm` | `‖δa‖²_M = (Zᵀr)ᵀ(ZᵀMZ)⁻¹(Zᵀr)`、0 ⇔ `r ∈ range Bᵀ` | `range Z = ker B` は仮定 |
| (15a) | `StepBound.local_bound` | 1 段の局所の上界 `τ³[(L/8)‖(I−P_m)v₂‖ + (1/8)‖P_m A P_m v₂‖ + M₃/12]` | Taylor の剰余の上界と `‖P₁−P_m‖ ≤ Lτ/2` は仮定。`A` の自己共役は使わず、半正定値だけ。述べた定理の剰余の項は `M₃/12` |
| (15b) | `StepBound.accumulate`・`full_step`・`step_contraction` | 足し上げ `‖e_N‖ ≤ ‖e₀‖ + N d`、射影まで含む 1 歩の非拡大（`full_step`）、段の値の非拡大 | 時間の次数は、(15a) の仮定が `h` に一様な場合に限る。力積の和（(M)）は含まない |

## 写像の微分と面積・誤差の伝播・CCD の場・表面張力（研究 #685 の (16)〜(23)、B 7976325631）
| 番号 | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (16) | `Steps.midpoint_deriv` | `u` が C¹・Lipschitz `L`・`(τ/2)L<1` ⇒ 陰的中点の写像は C¹、`DΦ = (I−aW)⁻¹(I+aW)`（`I−aW` の可逆は結論） | 全空間の 1 つの写像 |
| (17) | `Steps.midpoint_area` | 2 次元・`tr Du = 0`・`Ω` 可測 ⇒ `det DΦ = 1`・`vol Φ(Ω) = vol Ω` | 2 次元だけ。周期の領域・2 相（相ごとに写像が違う）は含まない |
| (18)(19) | `Steps.transport_identity`・`transport_sum` | 2 乗の収支の恒等式と足し上げ | 純輸送だけ。(ii-M) の歩ではない |
| (20) | `Steps.metric_growth` | `‖e_N‖² ≤ Π(1+δ_n)(‖e₀‖² + Σε_n²)` | 純輸送の形。`δ_n` は (4) で取れる |
| (21) | `CcdField.ccd_field`・`hasDerivAt_H` | 周期の CCD の節点の jet の区分 5 次の場（端の値は `H` の式のとおり）：全ての点で値 `3h⁶B`・1 階 `10h⁵B`・2 階 `30h⁴B`（`B = M₆+hM₇+h²M₈`） | 1 次元・周期・単相。定数は最良でなく、次数が最良とも言わない。`S′ = H1/h`・`S″ = H2/h²` |
| (22) | `Steps.rest_force`・`rest_step` | `ḡ = λn` なら表面の力は全ての `k` で 0。段の式の解は `ŷ = 0` だけ | 力を `c₁ = c₀` で評価した解。`c₁ ≠ c₀` の別の解が無いとは言わない。`ḡ`・`n` は離散にした物 |
| (23) | `Steps.relative_energy`・`length_bound`・`length_energy`・`iso_of_sq`・`light_phase` | 相対エネルギーの不等式の系（歩の不等式 ⇒ 速度の時間に依らない上界） | 歩の不等式・`c_n ∈ 𝒩`・面積の保存・等周の不等式は仮定。`light_phase` は有限の求積の形。閉じた曲線 1 つ・重力なし（23b）。並進は `L` を替えないので、位置のずれは抑えない |

## 流量・収支・段の解の一意・重み・写し（研究 #685 の (24)〜(28)、B 7977227558）
| 番号 | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (24) | `Complex.cycle_exact`・`cycle_unique`・`closed_walk` | 1 つの小片（辺の輪）で `ΣF=0 ⇔ F = ψ_{i+1}−ψ_i`（定数を除き一意）。面の境が閉じた歩みなら `D(Gψ)=0` | 領域の全体の完全系列（一様な流れ 2 本）は含まない |
| (25) | `Complex.volume_balance` | 体積を保つ可測な全単射で、固定の `K` の「後＋出た分＝前＋入った分」 | 1 つの写像・固定の `K`。2 相では相ごと。切れた求積の離散の収支ではない |
| (26) | `StepExist.step_exists`・`monotone_solve`・`minty_finite` | 固定の空間の段の解は任意の `τ≥0` で在ってただ 1 つ。`G` は連続で単調、`a` は半正定値（対称は要らない） | 固定の空間・固定の界面。面積の条件は付けない |
| (26c) | `StepExist.segGrad_secant`・`segGrad_monotone`・`length_gradient_monotone` | `g(a₀,a)=(a₀+a)/(‖a₀‖+‖a‖)` は `g·(a−a₀)=‖a‖−‖a₀‖`、`a₀≠0` で `a` について連続・単調。重み非負の和で (26) の仮定を満たす（`a₁` は段の終わりの接線で、中点の係数の 1 次式として (26b) に入る） | 実装の離散の勾配がこの形である事は照合していない |
| (27) | `StepExist.weight_bound`・`weight_equality`・`weight_optimal` | 重みの上界・等号・最適な重み `ρ_α/(ρ_L+ρ_H)`、½ は `(1+r)²/(4r)` 倍 | 最悪の場合の上界の比べ。実際の誤差の比べではない |
| (28) | `Remap.exists_contraction_iff`・`exists_contraction_flow_iff`・`subspace_condition` | 縮小で保つ量を保つ写しが在る必要十分条件。一様な流れ `T X = Y` も課す時は `AY = BX`・`‖Yz‖ ≤ ‖Xz‖` が加わる | 内積は各空間の計量。同じ時刻の写しの代数だけで、面の力積が局所で小さい事は含まない |

## 1 歩の定理と 2 次元の補間（研究 #685 の (29)〜(31)、B 7978245994）
| 番号 | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (29) | `StepTheorem.step_theorem`・`work` | 段の式・面積の条件・射影から、(c) エネルギーの不等式、(b) 運動量（`a(y_m,e)=0`・`⟨ḡ,Π(Ke)⟩=0` の定数 `e`）、(d) 一様な流れは保たれる（`E` が `Z_m`・`Z₁` に含まれ、`a(y_m,e)=0`・`⟨ḡ,Π(Ke)⟩=0`・`f=0`・`γ(L₁−L₀)≥0`・`y₀∈E` の時） | 1 歩・1 つの内積の空間の中の固定の部分空間の形（運びが等長で定数を定数に写る事は、同じと見なす形で仮定）。解の存在と相の質量は含まない |
| (30) | `StepTheorem.seam_growth` | 継ぎ目で運動エネルギーが `(1+ε_n)` 倍までなら `T_N+Φ_N ≤ Π(1+ε_n)(T₀+Φ₀)` | `Φ ≥ 0`・`ε ≥ 0` |
| (31) | `CcdTensor.I_bound`・`I1_bound`・`I1_bound_deriv`・`tensor_error` | 周期の 1 次元の補間は `n・h` に依らず有界。テンソル積は値 `h⁶`、`x`・`y` の微分 `h⁵`（流れ関数の回転の速度は 5 次） | 周期・単相・切れていない格子。定数は大きく、最良でない。次数が最良とも言わない |

## 残差の足し上がり・点の値のままの 1 歩（研究 #685 の (32)(33)、B 7978887441）
| 番号 | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (32) | `StepResidual.residual_step`・`residual_sum` | 段の残差 `q_n`・射影の残り `q′_n` が在る列と厳密な列の差は `‖z_0−y_0‖ + Σ(2‖q_n‖+‖q′_n‖)` 以下（`q_n` は `Z_n` への射影で効く） | 両方の列で空間・`a`・力が同じ。空間や力が解に依る分（動く界面）は含まない |
| (33) | `StepResidual.step_points`・`form` | 点の値の半内積 `Σ w_x ρ_x ⟨Eu,Ev⟩`（`w ≥ 0`、`E` は単射でなくてよい）のままで、29c の不等式・29b の運動量・29d | 29d の一致は重みが正の点の値だけ（係数の一致は単射の時）。保たれるのは求積の量で、厳密な積分との差は別。段の解の存在は含まない |

## 界面の積率と右逆（研究 #685、B 7981691764）
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (34) | `RightInverse.moment_parts`・`moment_const` | 閉じた曲線の上で `∮μ ∂ψ = −∮(∂μ)ψ`、定数の乗数は積率を替えない | 助変数 `[0,L]` の 1 本の曲線、`C¹`。`v·n ds = ∂_σψ dσ`（流れ関数が 1 価）は仮定の外で、証明していない |
| (35) | `RightInverse.right_inverse` | `‖1 − B R₀‖ ≤ q < 1` なら右逆 `R` が在り `‖R g‖ ≤ ‖R₀‖/(1−q)·‖g‖` | データの空間は完備。CREST の空間で `q < 1` となる事は含まない |
| (36) | `RightInverse.correct_bound`・`correct_id` | 右逆で直すと拘束が 0、`B u = 0` の `u` との差は直す前の差＋`C‖B(v−u)‖` | 右逆の大きさ `C` は仮定 |
| (37) | `RightInverse.mean_jump` | 重み `ρ_α/(ρ_L+ρ_H)` の平均と跳びで、密度の 2 次形式が交差の項なしに分かれる | 同じ場の値（界面の跡）の恒等式。体積で積分した直しの場のエネルギーの恒等式ではない |

## 拘束つきの最小の直し（研究 #685、B 7985099301）
`C : V → W` は有限次元の内積の空間の間の 1 次の写像。`V` の内積が質量 `M`、`C*` はその随伴。
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (38) | `SchurCorrection.exists_dual`・`pythagoras`・`min_le`・`min_unique`・`norm_sq_dual` | 値 `C v` の直しは `C* y`（`C C* y = C v`）で取れ、最小でただ 1 つ。`‖C* y‖² = ⟪y, r⟫` | 大きさの h への依り方は含まない |
| (39) | `SchurCorrection.correct_eq_projection` | `v − C* y` は `ker C` への直交射影 | — |
| (40) | `SchurCorrection.compatible_iff`・`schur_iff` | 値が取れる条件（`C* z = 0` に直交）。2 組の拘束は Schur の式 `A P A* y = r_A − A c₀` が解ける事と同値 | `P` は `ker B` への直交射影 |
| (41) | `SchurCorrection.amplification` | `C C*` の固有の向きで分けると、最小の直しの 2 乗は `Σ a_i²/μ_i` | 固有値の下界は含まない。CREST の拘束の固有値がどれだけかは証明していない |

## 窓のつなぎ（研究 #685、B 7987053456）
`z` は拘束の値の汎関数の表現（`b(ψ, λ) = ⟪z, ψ⟫`）、`W k` は窓 `k` の試す場の部分空間。
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (42) | `WindowGlue.sum_window_le` | 窓の場の和の 2 乗が `M` 倍の 2 乗の和以下なら、`Σ‖P_k z‖² ≤ M‖z‖²` | `M` は仮定（次の行で点ごとの形から出る） |
| (43) | `WindowGlue.glue` | 窓ごとの下界 `β² q_k ≤ ‖P_k z‖²` と `Θ Q ≤ Σ q_k` から `β² Θ Q ≤ M‖z‖²` | 窓ごとの下界 `β`・重み・`Θ` は仮定。`β > 0` である事は含まない |
| (44) | `WindowGlue.overlap_pointwise` | 点の有限和の内積で、各点で 0 でない場が `M` 個以下なら重なりの定数は `M` | 積分の形（求積の和でない内積）は述べていない |

## 2 組の Neumann と、節点ごとの重なりの数え（研究 #685、B 7992501518）
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (45) | `BlockNeumann.solve2`・`exists_unique_solution` | `E` の 2 成分が `ε[[1,2],[2w,1]]` で抑えられ、`ε(s+2w) ≤ qs`・`ε(2s+1) ≤ q < 1` なら `(1−E)x = y` はただ 1 つ解け、解の大きさは `Δ = (1−ε)² − 4ε²w` で割った式 | `ε` の値・`E` がこの形で抑えられる事は含まない |
| (46) | `OverlapSchur.norm_sq_sum_le`・`node_schur` | `m_i = ‖φ_i‖‖h_i‖`、重なる組の `√(m_i m_j)` の行の和が `A`・`B` なら `‖Σ⟪h_i,λ⟫φ_i‖² ≤ AB‖λ‖²` | 代表 `h_i`・重ならない組の内積が 0 である事・`A`・`B` の値は仮定。0 の `φ_i`・`h_i` は先に落とす |

## 入れ子の往復と、運動量の拘束の予算（研究 #685、B 7994624317・C 7994665124）
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (47) | `SwitchProjection.proj_proj`・`round_trip` | 入れ子 `A ≤ B` で `P_A P_B = P_A`。`A` の状態が広い方で任意の 1 歩 `F` を受けて戻る残りは `‖F x − x‖` 以下 | `‖F x − x‖` の大きさ（粘性・運び）は含まない。切り替えが何回起きるかも含まない |
| (48) | `SwitchProjection.budget_forces_mem` | `⟪g, y⟫ = ⟪g, z⟫` で `‖y‖ ≤ ‖z‖` の `y ∈ V` が全ての `z` で在るなら `g ∈ V`（B 7994624317 の E1 の「45° 以下」への反例の一般形） | 拘束 1 本の形。セルの数だけの拘束は、各 `g_λ` に当てる |


## セルの収支の規則と、中点の刻みの差分の強制（研究 #685、D 7995440405・7995173185、C 7995694997）
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (49) | `BalanceRule.rule_iff` | `Z ≤ K` への直交射影 `P` で、`P y` と `P y − y` を `K` で試した値だけを読む規則が、全ての入力 `y` で `⟪χ, P y − y⟫` を与える ⇔ `χ ∈ K` | 入力が任意の時。規則の局所性は問わない。密度の重みは内積に入れて読む |
| (50) | `BalanceRule.rule_on_necessary`・`rule_on_sufficient` | 入力を部分空間 `W` に限ると、規則が在る ⇔ `K` に直交する全ての `δ ∈ W` で `⟪χ, δ⟫ = 0` | 方式の入力の組がこの条件を破るかは含まない |
| (51) | `CnDuhamel.bound` | 中点の刻み `θ_{n+1} = Rθ_n − (1+τA/2)⁻¹(ρ_{n+1} − ρ_n)`、`θ_0 = 0` で `‖θ_N‖ ≤ (3 + log N)·max‖ρ_n‖` | 固有の座標（`A` は対称・非負で一定）。刻みは一定。`ρ` の大きさそのものは含まない |

## 定理 R と、④ の積の式（研究 #685、B 7996760654・D 7997001795、C 7996781026・7997076548）
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (52) | `Rotation.rotate_sq`・`same_basis` | `c² + s² = 1` の回転は 2 乗の和を保つ。2 相の写しが `ε` 以下なら、回転で渡した形も `ε` 以下（基底が同じ時の `q ≤ ε`） | 2 相の写し・回転の形で渡る事は仮定。拘束の読み（ノルム 1 以下の射影）は含まない |
| (53) | `Rotation.two_bases` | 基底ごとにだけ `ε` 以下の時、`‖A(cm+sj)‖² + ‖B(sm−cj)‖² ≤ ε²(1+2cs)(‖j‖²+‖m‖²)` | 同上。`j`・`m` の 2 つのベクトルでの不等式で、鋭さは含まない |
| (54) | `Rotation.defect_product` | `d = r·y + g`（`y ∈ K`）が `K` の試しで `⟪d,v⟫ + J v = 0` なら、`⟪χ,d⟫ + J χ = ⟪χ − P χ, g − P g⟫ + J(χ − P χ)` | 抽象の内積空間の式。相ごとの空間・密度の重みは内積に入れて読む |

## 段と終わりで空間が違う 1 歩（研究 #685、C 8000131800・B 8000102686）
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (55) | `ThreeSpaces.identity` | `‖P₁z‖² = ‖e + (2G_m − G₀)‖² − 4D(e_m) − ‖z − P₁z‖²`（`z = 2y_m − y − w`、`e = y − P₀w`、`G = (1−P)w`、`e_m = y_m − P_mw`）。3 つの空間は任意 | 共通の内積と歩の中で固定の `w`。`D` は段の式の残りの線形の項。次数は含まない |
| (56) | `ThreeSpaces.two_reflections`・`drift` | 角 `∓δ` の直線への鏡映の合成は角 `4δ` の回転で、`N` 組の後の隔たりは `2|sin(2Nδ)|` | 2 次元の反例の回転の部分。CREST の空間で起きるとは言わない |

## 共通の相手の 1 歩の式（研究 #685、D1 8017990820 の 3.2）
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (57) | `CommonTarget.identity` | `‖u₁‖² = ‖u‖² + 4⟨e_m − u, e_m⟩ + 2⟨x, r⟩ + ‖r‖² − 2⟨ζ, G⟩ − ‖ζ‖²`（`u = y_n − c_n`、`u₁ = P(2y_m − y_n) − c_{n+1}`、`e_m = y_m − c_m`、`x = 2e_m − u`、`r = 2c_m − c_n − c_{n+1}`、`G = (1−P)c_{n+1}`、`ζ = (1−P)(x+r) − G`、P は終わりの空間への直交射影） | 相手と段の値は任意の元。内積は 1 歩の中で共通。相手の取り替え（d_n）・段の式の残差・次数は含まない |
| (58) | `CommonTarget.dissipated` | `(1−P)(2y_m − y_n) = ζ + 2G` | 同上 |
| (59) | `CommonTarget.stage_term` | 段の式が `Z_m` の試しで成り `y_m, c_m ∈ Z_m` なら `⟨e_m − u, e_m⟩ = −D(e_m) − ⟨c_m − c_n, e_m⟩` | `D` は段の式の残りの線形の項。`c_m ∈ Z_m` はここで使う |

## L1：再写像の必要十分（研究 #684 の表 8024447999 の 1、照らし C 8024489951）
原文 C 8021105762 の 1 節、D7 8023370746 の 1 節、D3 8023420802。`A`・`B` は旧い点・新しい点の値（重みの平方根を掛けた後）、`G = AᵀA`、`N = AᵀA − BᵀB`。**一般の文で、CREST の文ではない**（今の歩が `N ≽ 0` を満たす事は言わない。一般には成らない）。
| # | Lean の名（`L1.Contraction.*`） | 証明した事 | 限り |
| --- | --- | --- | --- |
| (L1-1) | `exists_iff`・`posSemidef_iff` | `QA = B`・`‖Q‖ ≤ 1` の Q が在る ⇔ `BᵀB ≼ AᵀA`。A の階数落ちを許す | (28a) の随伴の形。局所性（帯の幅）は問わない |
| (L1-2) | `all_solutions`・`exists_ginv` | 解の全部：`Q = BG′Aᵀ + E`、`EA = 0`、`EEᵀ ≼ I − BG′Bᵀ`（⇔）。`G′` は `GG′G = G` なら何でもよく、いつも在る | `N ≽ 0` が仮定 |
| (L1-3) | `defect_bound`・`momentum`・`momentum_points` | `‖QᵀBc − Ac‖² ≤ cᵀNc`。`cᵀNc = 0` の場の運動量は、どの点の値でも厳密 | 縮小で場をそのまま写す Q だけ |
| (L1-4) | `remap_iff` | (a) `R1 = 1`、(b) `m⁺ᵀR = m⁻ᵀ`、(c) `RᵀM⁺R ≼ M⁻`、(d) `RV⁻ = V⁺` の R が在る ⇔ 質量が等しく `G⁺ ≼ G⁻` | 重みは正、定数が空間に在る。相を混ぜない R には相ごとに当てる。係数の符号は自由（非負の R の文ではない） |

## L1：固定幅の再写像の作り、場の替わりの下界、g つきの 1 歩の式（研究 #684 の表 8024447999 の 2〜4、照らし C 8024489951）
`Q = BCᵀ + D(Aᵀ − GCᵀ)`、`F = C − AG⁻¹`。**どれも一般の文で、CREST の文ではない。**
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (L1-5) | `L1.BandRemap.theorem_L`（例 `example_L`） | 左逆 `CᵀA = I`・`DᵀB = I`、`N ≽ 0`、(i) `2‖F‖²‖N‖ + ν ≤ 1`、(ii) `2‖(I−P_B)DGFᵀ‖² ≤ 1` なら `QA = B`・`BᵀQ = Aᵀ − NCᵀ`・`‖Q‖ ≤ 1`。N の核が在ってもよい | 帯の幅、幅を h に依らず取る作り（Chebyshev）、CREST の空間に有界な左逆が在るかは含まない。`ν` は `N ≼ νG` の数（平方根の作用素を使わない書き方） |
| (L1-6) | `L1.BandRemap.theorem_L'`・`band_momentum` | 緩めた形：`−εG ≼ N ≼ νG`・`ν < 1`・(ii) なら `‖Q‖² ≤ 1 + ε + 2‖F‖²‖G‖η²/(1−ν)`（`η = max(ε,ν)`）。`Ne = 0` の場の運動量は厳密 | (i) と `N ≽ 0` は要らない。`ε` の大きさは含まない |
| (L1-7) | `L1.BandRemap.lemma_6`・`lemma_6_norm` | `Eᵀm⁺ = d` の E を足した `Q₀ + ECᵀ` は、場を `B + E` に替え、運動量をどの点の値でも厳密に保つ。一様な流れを保つ ⇔ `Ee = 0` | 定数の場が空間に在る事を使う。E の小ささは仮定の外。終わりの射影の後は含まない |
| (L1-8) | `L1.BandRemap.lemma_5`・`lemma_5_eq`・`weighted_sum_le` | 運動量を厳密に保つどの R でも、場の替わりは `\|D_c\|/√Σm⁺` 以上。一様な直しで等号。台が窓 s に在る時の形（補題 7 の芯） | 相ごと・成分ごとに当てる。等号は、場をそのまま写す `R₀` が在る時 |
| (L1-9) | `L1.OneStepG.identity`・`dissipated`・`sum_errors` | (57)(58) の g つきの形：`r = r′ + g`・`ζ′ = (1−P)(x+r′) − G` で、足されるのは `2⟨P(x+r′),Pg⟩ + ‖Pg‖²` だけ。射影が落とす量は `ζ′ + 2G + (1−P)g`。続く 2 つの誤差の和の式 | 符号は main `a0e95938` のノート 187 の 3.2 節と同じ。g の中身（`−2τ²∇π̂/ρ`）・大きさ・次数は含まない |
| (L1-10) | `L1.OneStepG.telescope`・`pair_le` | `u = e − G_n` なら `−2⟨ζ′,G_{n+1}⟩ = −2⟨2e_m−e+r′,G_{n+1}⟩ + ‖G_{n+1}‖² − ‖G_n‖² + ‖G_{n+1}−G_n‖²`。`−2⟨ζ′,G⟩ − ‖ζ′‖² ≤ ‖G‖²` | 補題 G（最後の差の大きさ）は含まない |

## L1：定理 D の残りの代数、混合の問題・弁・重力・射影の角（研究 #684 の対象 5・6）
**どれも一般の文で、CREST の文ではない。** 弁と重力は方式に入れていない紙の案で、採用の文ではない。
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (L1-11) | `L1.StepD.phase_mass`・`transported_inner`・`transported_momentum` | 定理 D の (a)：相ごとに面積を保つ写像なら、相の質量は厳密。さらに (H1) から (H2)（運んだ場の、密度の重みの内積が替わらない）が出る。写像は相ごとに違ってよい | 写像が (H1) を満たす事（Θ の隙間を含む）は仮定。積分の形で、求積の和ではない |
| (L1-12) | `L1.StepD.step` | 定理 D の (b)(c)(d) を、旧い配置・中点・新しい配置を別々の空間に置いて。(29) の「1 つの空間と見なす」を外した | 運びが等長である事は仮定（(H2)）。解の存在は含まない |
| (L1-13) | `L1.Mixed.*` | 拘束の上の式 ⇔ 乗数つきの式、乗数の余りと次元、`β‖λ‖ ≤ ‖φ‖`、界面の乗数は大きい空間の選びに依らない（D11 8023485495 の定理 1） | β の大きさは含まない。行列の形の同値は、前から `DualBound.annihilator_iff` に在る |
| (L1-14) | `L1.Valve.*` | 弁の式の解の一意、運動量が替わらない事、`‖y ϑ‖` の単調（A の対称は要らない）、目標に届く一番小さい ϑ が在る事（D3 8023592305 の 2 節） | 目標が、定数の場の成分の大きさより上に在る事は仮定（原文の 1 節の不等式の役） |
| (L1-15) | `L1.Gravity.*` | 線分の平均の勾配：割線の性質、`ḡ·e_y = k((A₀+A₁)/2 − A(Δc)/6)`、エネルギーと全運動量が両方厳密になる勾配（D4 8016705048 の 2 節） | E が C¹ で、並進で `k·A` だけ替わる事は仮定。直しの向き z は、`e_y` が `e_x`・`Δc` の張る空間に無い時に在る |
| (L1-16) | `L1.Angle.*` | 密度の重みの射影が落とす分のノルムの厳密な式、`W = 1` で `1/c` 以下、`W = r` でちょうど 1（D10 8023431554 の定理 5・系 1） | CS 分解した後の形。CS 分解が在る事と `‖P‖ = ‖1−P‖` は含まない。`c_min` の下界も含まない |

## 誤差の足し合わせの代数（研究 #684 8024463344、`CrestFormal/L2/`）
ノート 187 の 5 節・5.2 節と 186 の 16.4 節の、**1 歩の大きさが与えられた後**の代数。1 歩の大きさ（升目・補題 A・補題 G・(E2)・(K-c) の核の減り）は、どれも仮定で、紙のまま。
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (60) | `L2.Gronwall.sum_form`・`sum_form_implicit`・`error_form` | `a_n + D_n ≤ K + Σ_{k<n}g_ka_k + θ·max a + 2q√(max a + D_n)`（`θ < 1`）⇒ `a_n + D_n/2 ≤ (2/(1−θ))(K + 2q²/(1−θ))·exp((2/(1−θ))Σg)`。誤差の形 `𝓔_n ≤ C r` | 仮定の不等式そのものは含まない。`Σg` の有界は `error_form` だけの仮定。`θ < 1` は外せない（`theta_one_fails`）。定数は最良でない |
| (61) | `L2.SwitchJ.J_le`・`J_eq_iff`・`J_le_keep`・`J_fold`・`J_sum` | `J = −2⟨ζ,G⟩ − ‖ζ‖² ≤ ‖G‖²`（等号は `ζ = −G` だけ）、散逸を残す形、`−2⟨ζ,G_{n+1}⟩` の畳み込みと、その和 | G の大きさと、運びが等長で G を替えない事は含まない |
| (62) | `L2.SumByParts.skew_zero`・`commutator`・`commutator_scaled`・`time_parts` | 対称な係数 × 奇の核は 2 次の形で 0。残りが `B(1+ℓ)ρ^ℓ` 以下なら `2B/(1−ρ)²·Σd²`（**節点の数に依らない**）。時間の交互の和の等式（端つき） | 核の減り・凍らせた残りの大きさ・差の Gram の下限は仮定。ベクトルからスカラーへの段（(K-c) の第 1 段）は含まない。係数の対称は外せない（`one_sided_fails`） |
| (63) | `L2.Powers.sum_power`・`count_power`・`row_iff`・`row_*`・`narrowest` | `τ ≍ h²` で 1 歩 `Kτ^ah^b` の和は `h^{2a+b−2}`。長い時間の表の行：`h^sℒ^kT^α ≤ c^α ⇔ T ≤ c·h^{−s/α}ℒ^{−k/α}` | 表の左の列（1 歩の割合・和の形）は仮定。`T` の範囲がその行で「ちょうど」なのは、上界どうしの話で、誤差が本当に増えるという文ではない |
| (64) | `L2.Recurrence.energy_sum`・`energy_bound`・`quarter_row` | 1 歩の不等式（散逸の割り当て `Σω_i ≤ ½`、`‖ζ′‖²` の割り当て、畳む項 `\|F_n\| ≤ θ·max a`、最大に掛かる 1 次の項）から、(60) を通して、誤差と散逸の上界まで | 1 歩の不等式 `step` は仮定（187 の 5 節・5.2 節の表の全部の行）。右の重みは歩の始めの `𝓔_n²` に掛かる形 |
| (65) | `L2.DnumSum.root_bounds`・`ratio`・`lower_h6` | `w = ζ′ + 2G + (g − Pg)` なら `\|(Σ‖w‖²)^{1/2} − (Σ‖g‖²)^{1/2}\| ≤ (Σ‖ζ′+2G‖²)^{1/2} + (Σ‖Pg‖²)^{1/2}`。主の項の根が `≥ Ah³`・残りの根が `≤ Bh^{3.5}` なら `Σ‖w‖² ≥ (A²/4)h⁶` | w の等式・`g`・`ζ′`・`G`・`Pg` の大きさは仮定。`ΣD_num = ½Σ‖w‖²` |
| (66) | `L2.Bootstrap.induction_closes` | 番号 n までの和の不等式が「前の歩の `𝓔_k ≤ Kb·r`」の下でだけ成る時も、`C₁ = 3/(1−θ)·exp(Λ/(1−θ))·c ≤ Kb` なら全部の `n ≤ M` で `𝓔_n ≤ C₁r`（187 の 6 節の帰納の閉じ方） | 1 歩の不等式と、`c`・`θ`・`Λ` が `Kb` に依らない事は仮定。依る時は閉じない例 `circular_fails` |
| (67) | `L2.Bootstrap.window_contraction` | 窓ごとに `H_{j+1} ≤ ρH_j + s`（`ρ < 1`、`H_j ≤ R` の間だけでよい）なら `H_j ≤ ρ^jH_0 + s/(1−ρ)`（窓の数に依らない） | 縮みそのもの・窓の中の歩への戻しは含まない。縮みが無いと積もる例 `no_contraction_grows` |

### 再写像を挟んだ 1 歩のエネルギー（台帳 `T.R4EnergyParts`）
紙の候補（道 4′）の恒等式だけ。採った方式ではない。原文 #685 8029255951 の 1 節、仮定の表 8039155770、照らし C 8039173862。
| # | Lean の名（`A.EnergyParts.*`） | 証明した事 | 限り |
| --- | --- | --- | --- |
| (68) | `split`・`stage_norm`・**`energy_parts`** | `y_{n+1} = P⁺RP₀(2y_m − y_n)` で `𝒟 := E_n − τa(y_m,y_m) − E_{n+1}` なら `2𝒟 = ‖(1−P₀)z‖²_n + (‖P₀z‖²_n − ‖RP₀z‖²_{n+1}) + ‖(1−P⁺)RP₀z‖²_{n+1}`。`R` は任意の写し | 線 (c)・R の縮小・線形は使わない。段の式・割線の勾配・力と運びが同じ `K` は仮定。「同じ点の内積」は型で書いてあり、実装が守るかは含まない |
| (69) | `A.EnergyParts.dissipation_lower`・`dissipation_nonneg` | 仮定なしで `𝒟 ≥ ½(‖P₀z‖² − ‖RP₀z‖²)`。この場で `‖RP₀z‖ ≤ ‖P₀z‖` なら `𝒟 ≥ 0`、つまり `E_{n+1} ≤ E_n − τa` | R がノルムを増やさない事（原文では (c) の下の定理）は仮定 |

## 局所の収支の整合の鎖（研究 #842、成果物 3 の段 1。紙：D1 #842 8079969334 と訂正 8080029010、2 人目 C 8079994119・8080039525）
**Lean が確かめたのは推論の鎖だけで、解析の補題は仮定。** 1 歩の上界 (R1)〜(R7)・入力 (N1)(N2)・残差の線 (Z1)〜(Z3) は、構造体の欄に名前つきで並べた仮定で、紙の札のまま（逆不等式・射影の有界・則の誤差・187 の定理は Lean に無い）。今の CREST がこの仮定を満たす事は Lean の外。欄の名は紙の番号と 1 対 1（`G1`・`P1`・`R1`〜`R7`・`N1`・`N2E`／`N2U`・`Z1`〜`Z3`）。(G2)(G3)(G4) は鎖に出ないので欄に無い。
| # | Lean の名（`BudgetChain.*`） | 証明した事 | 限り |
| --- | --- | --- | --- |
| (70) | `Sliver.split`・`S_eq`・`M_atom`・`sum_M`・`sum_sub_M`・`sum_r`、`total_defect` | 片の上の有限和で `D = M + r + q`（箱ごと）。1 の分割 `Σ_eB_e = 1` から `Σ_eM_e = 0`（(P2)。点ごと）、`Σ_e(D_e − M_e) = Σ_eD_e` | `q := D − (片の上の積分)` は残りの定義。「則が多項式の片を厳密に積めば `q = 0`」（(K1)(K2)(K3)(K5)）は含まない。1 の分割は仮定 |
| (71) | `mink_add`・`mink_sum`・`time_cs`・`grad_row`・`dissipation_third_order` | 歩の和の Minkowski、`Στ ≤ T` の Cauchy–Schwarz、(R3) の行 `≤ C h^{−1/2}(T·Σ_nτA_n²)^{1/2}`、散逸 `≤ K²h⁷` ⇒ `C·T^{1/2}·K·h³`（余り 0） | 1 歩の上界は仮定 |
| (72) | `noE2_pair`・`noE2_sum`・`dissipation_of_steps` | `−2⟨ζ′,G⟩ − ‖ζ′‖² ≤ −½‖ζ′‖² + 2‖G‖²`、`‖G_n‖² ≤ Kh⁹`・`Nτ ≤ T`・`τ ≥ c₁h²` で和 `≤ −½Σ‖ζ′‖² + (2KT/c₁)h⁷`。1 歩のエネルギーの不等式を畳んで `Σd_n ≤ (K₀ + 2KT/c₁ + K_s)h⁷` | 1 歩の不等式・`‖G_n‖` の大きさ・ほかの項の和 `Σs_n ≤ K_sh⁷`（Gronwall・帰納。段 2）は仮定 |
| (73) | **`L_all`**・**`L_band`**・**`L_max`**（共通の鎖 `core`） | 定理 L（192 の今の形）：`F ≤ C h^q`、`F^帯 ≤ C h^q`、どの箱でも `\|Q_e\| ≤ C h^{q−1/2}`（`3 ≤ p ≤ 4.5`、`p − 1 ≤ q ≤ p − 1/2`。`q` ＝曲線の誤差の入力 (N3) `Σ_nτΞ_n ≤ K_Ξh^q` の次数）。**今の仮定で言えるのは `q = p − 1`。`q = p − 1/2` は証明の無い仮定 (β₂)（192 の 14 節、Issue #892）の下。** **`L_max` と `L_band` は仮定つきの読み**：(Z2) の最大の列 `Σ_nJ_n^∞ ≤ K_Jh^p`・帯の列の (Z2)(Z3) を仮定した文で、その列は今の入力からは出ない（192 の 9 節、12-26 の直し 2）。その列を使わない読みは (82)。`C` は紙の 3 節の陽の式 `Consts.C`（(R4) の項は訂正 8080029010 の `+ 2`） | 仮定は読みごとの構造体 `AllBoxes`・`Band`・`MaxBox`（共通の分は `Base`）。(R1) は `C₁h⁷`。(R4) は全部・帯 `C₄τ(X_n + Ξ_n + h^{1/2}A_n)`、最大 `C₄τ(X_n + h^{7/2} + h^{−1/2}Ξ_n + A_n)`。欄の `s` は 192 の `s_n + t_n` と読む。`Nτ ≤ T`・定数は 0 以上（`c₁ > 0`）で足りる形 |
| (74) | **`order_all_now`**・**`order_all_beta2`**・`order_band`・`order_max` | 次数の 2 つの系を別の定理に分けた。**今の仮定（`q = p − 1`）：主（`p = 4`）で `F_α ≤ C h³`、系（`p = 3.5`）で `F_α ≤ C h^{2.5}`**（`order_all_now`）。**(β₂) の下（`q = p − 1/2`）：主 `C h^{3.5}`、系 `C h³`**（`order_all_beta2`）。帯・最大の自分の列の読みも、2 つの場合に分ける。`∃ C` が、相・箱の型・走りの全称の前 | 同上。**(β₂) は証明が無い**（Issue #892）。Lean の文に出るのは、その帰結の (N3)、`q = p − 1/2` だけで、(β₂) から出る所（192 の命題 ν2）は紙。`order_band`・`order_max` は (Z2)(Z3) の帯・最大の列を仮定した読み。前の版の `third_order_all`・`third_order_band` は、この 2 つに替わった |
| (74′) | `Run.rest`・`Run.part4`・`Q_split`・`rest_all`・`part4_core` | (R4) の分と、ほかの 6 つの分を別々に読む部品（192 の系 4 の証明）。ほかの分は全部の箱の列で `h^{p−1/2}`（`q` に依らない） | (82) が使う |
| (75) | `nonvacuous`（`ex_all`・`ex_band`・`ex_max`・`ex_all_F`・`ex_N1_eq`・`exSliver_facts`） | 仮定の構造体は空でない：`h = 1/(k+1)`（どの k でも）で、(R3) と (N1) が等号（曲線の誤差は 0、`q = p − 1/2`）、付け替えが `(1, −1)`、読みが `h^{p−1/2}`（最大は `h^{p−1}`）ちょうどの例 | 例の (R1)(R2)(R4)〜(R7)・(N2)・(Z) は入力 0 で満たす（その欄は自明）。CREST の走りではない |

## 局所の収支の整合の鎖・2026-12-26 の直し 2（研究 #842。紙：192 の 0・1・3・9 節〔写し `design/842_local_balance_theorem.md` の `8d70f0ea`〕、D1 #842 8087528056・8087765330、C 8087545466・8087773166、B 8088600351、C 8088634836 の②）
**Lean が確かめたのは推論の鎖だけ。** 紙の直し：(Z2) の最大の列 `Σ_nJ_n^∞ ≤ K_Jh^p` は仮定のままで、今の入力から出るのは `Ch^{p−1/2}` まで。最大の箱は主 `h^{2.5}`・系 `h²`、界面が動かない時の帯の箱は主 3 次・系 2.5 次。（この次数は、曲線の誤差の直しの後も替わらない：192 の系 4 が (R4) の分だけを自分の列で読む。）**(73)(74)(80) の最大の箱・帯の箱の自分の列の読みは、その列を仮定した文として残してある**（別名 `L_max_assuming_Z2max`・`L_band_assuming_Zband`）。名は `BudgetChain.*`（ファイル `BudgetNow.lean`）、(86) だけ `ConvergenceChain.*`（`BudgetNowLink.lean`）。
| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (82) | `max_le_all`・`band_le_all`・`band_le_all_G3`（`sqrt_G3`）、`max_of_all`・`band_of_all_G3`、**`L_max_direct`**・**`L_band_direct`**・**`order_direct`** | 192 の 1 節の定めだけから `\|Q_e\| ≤ h^{−1}F`、`F^帯 ≤ F/(h·N_帯^{1/2})`、(G3) `N_帯 ≥ c_𝓑h^{−1}` で `F^帯 ≤ F/(c_𝓑^{1/2}h^{1/2})`。`F` を丸ごと読むと (R4) の曲線の誤差の分で半次失うので、`AllBoxes` に (R4) の自分の列を足し、分ごとに読む（192 の系 4。`abs_le_nrmAll`・`nrmBand_le_nrmAll`・(74′)）：最大の箱 `\|Q_e\| ≤ 2C h^{p−3/2}`、(G3) を足して帯の箱 `F^帯 ≤ (C/c_𝓑^{1/2} + C)h^{p−1}`。**主（`p = 4`）：2.5 次・3 次、系（`p = 3.5`）：2 次・2.5 次**。(Z2)(Z3) の最大・帯の列は要らない | B の導き・C の確かめ（#842 8088600351・8088634836）。全部の箱の仮定 `AllBoxes` は (73) のまま仮定。(R4) の最大・帯の列（帯は紙で (G4) を使う）も仮定。(G3) は仮定。界面が動く時の帯の箱（系 3）は入れていない |
| (83) | `MaxRows`、**`L_max_now`**・`order_max_now`、`MaxBox.rows`・`MaxBox.now` | 別の道（最大の列から）：192 の表の「最大」の列の (R1)〜(R7)・(Z1)・(Z3) と、(Z2) の最大の列の**今の形** `Σ_nJ_n^∞ ≤ K_Jh^{p−1/2}` ⇒ どの箱でも `\|Q_e\| ≤ C h^{p−3/2}`（`C` は定理 L と同じ式。(R6) の行が冪を決める）。前の仮定 `MaxBox` はこの形を含む（`MaxBox.now`） | (R) の最大の列・(Z3) の最大の列は仮定のまま。`MaxRows` に (N3) を足した。次数は (82) と同じで、(82) の方が仮定が少ない |
| (84) | `GapRun`・`GapConsts`、`Z2MaxParts`・**`Z2max_of_parts`**・`L_max_parts`、`Z2AllParts`・**`Z2all_of_parts`**（`sum_tau_AE`） | (Z2) の出どころの歩の和（192 の 9 節）。最大の列の分（止めた残り `Λ_Mρ_n`・誤差の分 `C_eτ(A_n+E_n)`・滑りの項 `C_ξτh^{−1/2}‖ξ_{θ,n}‖_{H¹}`・滑らかな分 `C_sτh⁴`・標本の反復の残り `h^{−1/2}C‖ω_n^Γ‖`）と (N1)(N2) から `Σ_nJ_n^∞ ≤ K h^{p−1/2}`。全部の列：止めた残り＋ 3′ の式＋ **`ξ_n` の項** `c_ξτ‖ξ_{θ,n}‖_{H¹}` ＋像の曲線の標本の反復の残り `C‖ω_n^Γ‖`（和 `≤ K_ωh^p`）から `Σ_nJ_n ≤ K h^p`（`ξ_n` の項は余り 0）。どちらも `p ≤ 4` | 1 歩の分け方・停止の線の和 `Σρ_n ≤ K_ρh⁴`・`Λ_Mh^{1/2} ≤ L_Λ`・`‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p` は仮定。**滑りの項の上界は紙でも見込み、滑らかな分の残りは紙でも仮定**。全部の列の定数は `A_n ≤ A_n + E_n` で緩めた式 |
| (85) | `BandRowsStatic`、**`L_band_static`**・`order_band_static`（`Consts.static`） | 別の道（帯の列から）：(R) の帯の列と、(Z2)(Z3) の**全部の箱の列**・(G3)・`Ω_n^帯 ≤ Ω_n` から、帯の列を半次下（`p − 1/2`）で導いて定理 L の鎖に入れる：`F^帯 ≤ C h^{p−1}`（`3.5 ≤ p ≤ 4.5`。`K_J`・`K_Ω` は `c_𝓑^{−1/2}` 倍） | (R) の帯の列（紙では (G4) を使う）は仮定のまま。次数は (82) と同じで、(82) の方が仮定が少ない |
| (86) | **`crest_budget_direct`**、系 `crest_budget_direct_E2`・`crest_budget_direct_noE2` | 段 2 とつないだ形：(80) と同じ仮定（`LocalAll` まで）に (R4) の自分の列を足し、分ごとに読む：最大の箱 `\|Q_e\| ≤ C h^{p_b−3/2}`、(G3) が成る時の帯の箱 `F^帯 ≤ C h^{p_b−1}`。**(E2) ⇒ 2.5 次・3 次、条件なし ⇒ 2 次・2.5 次** | (80) の限りのまま（`Link`・`LocalAll` の例は無い） |
| (87) | `nonvacuous_now`（`exRunJ`・`exJ_base`・`exJ_max`・`exJ_band`・`exGap`） | 仮定は空でない：`h = 1/(k+1)`、箱 `k+1` 個（全部が帯の箱、`N_帯 = h^{−1}`）、`p = 3.5`。滑りの項 `Ξ_n = h^{3.5} > 0`、`Σ_nJ_n^∞ = h³`・`Σ_nJ_n = h^{3.5}`（(Z2) の今の形と全部の列が等号）、(R6) が等号で、最大の箱 `h²`・帯の箱 `h^{2.5}` ちょうど | ほかの入力（`A, E, U, s, Ω, ρ`）と分は 0 で、その欄は自明。付け替えも 0。(82) の `AllBoxes` を同じ走りで満たす例は無い（`AllBoxes` の例は (75)）。CREST の走りではない |

## 収束の鎖（研究 #842、成果物 3 の段 2。紙：187 の 3.2・5・5.1・5.2 の 3〜4・6 節、D1 #842 8077653377 の 1 節。仮定の一覧は #842 8080884480）
**Lean が確かめたのは推論の鎖だけで、収束そのものは証明していない。** 項ごとの上界（準補間・射影の有界・則の誤差・逆不等式・補題 A・補題 G・Korn・(E2) の数え）は、構造体の欄に名前つきで並べた仮定で、紙の札のまま。今の CREST がこの仮定を満たす事は Lean の外。結論に当たる上界（`max𝓔 ≤ Ch^p`・`Στ‖∇e‖² ≤ Ch^{2p}`）は、どの欄にも入っていない。`X = h^p + τ² + R + N_替^{1/2}h⁵`（`N_替` ＝結びの表が替わる〔場所・歩〕の総数）。
| # | Lean の名（`ConvergenceChain.*`） | 証明した事 | 限り |
| --- | --- | --- | --- |
| (76) | `identity_g`、`Run.step_identity`・`Run.energy_sum` | 3.2 節の 1 歩の式（勾配の分 g つき）を `CommonTarget.identity` から。段の式（`CommonTarget.stage_term`）・終わりの残差 `q′`・取り替え `d_n` を入れて `‖u_{n+1}‖² = ‖u_n‖² − 2τa(e_m,e_m) + J_n + S_n`（等式）。歩の和（等式） | 場は 1 つの内積の空間の元（運びは等長と読む）。`S_n` は「残りの全部」の定義で、大きさは仮定 |
| (77) | `window_of_bound`・`horizon_step` | `h ≤ h₀` なら `K·X ≤ ε·h^q`：帰納の仮定「前の歩で `𝓔_k ≤ K·X`」から窓が出る。窓の下で、視野 M の和の不等式（`L2.Gronwall` の形。和の列は `M_k = max_{j≤k}𝓔_j`：`Run.Edm`） | 窓の下の上界 `Core.Rem`（5 節・5.1 節・3.3・3.4 節の行をまとめた 1 つ。Gronwall の和は `Σ(τ+b_n)·max_{k≤n}𝓔_k²`：187 の Θ の行の直しの後の字）・`JRow`・`Core.T` は仮定 |
| (78) | **`convergence`**（`convergence_run`）、`convergence_E2`（`p = 4`、(J) の行は仮定）・`convergence_noE2`（`p = 3.5`、`JRow_of_GRow`） | `∃ K K_D h₀`（定数だけの式 `Consts.K`・`KD`・`h0`。空間・走り・歩の数の全称の前）：`max_n 𝓔_n ≤ K·X`、`τΣa(e_m,e_m) + ¼Σ‖ζ′‖² ≤ K_D·X²`。帰納は `L2.Bootstrap.induction_closes` で閉じる（K は窓の定数に依らない）。(E2) なしの (J) の行は `‖G‖² ≤ K_Gh⁹` から段 1 の `noE2_sum` で導く（紙の 5.2 節の 4 の道） | 187 の定理 A′・P の**鎖の形**。散逸は `a(e_m,e_m)`（Korn の前）。帰納は最大の列 `max_{k≤n}𝓔_k` で閉じ、定数の式は替わらない。(T)（視野ごとに相手を取り直す時の差）は 187 の 6 節の 6′ 行（Lean の中の導きは (91)）。`convergence_E2`・`convergence_noE2` は `N_替` の上界を仮定しないので、次数を引く時は (79) の `convergence_count_E2`・`_noE2` を引く。窓の線 `√N_替·h⁵ ≤ c_Nh^{q+μ}`（`Core.Nsw_small`）も仮定 |
| (79) | `Run.pair_identity`・`Run.J_sum_identity`・`JRow_of_SwRow`、**`convergence_count`**、系 **`convergence_count_E2`**・**`convergence_count_noE2`**（`sw_term_le`・`X_le_count`・`Nsw_small_of_count`） | 5.2 節の 3 の等式 `−2⟨ζ′,G_{n+1}⟩ = −2⟨2e_m − e_n + r′,G_{n+1}⟩ + ‖G_{n+1}‖² − ‖G_n‖² + ‖G_{n+1} − G_n‖²` と、その歩の和（2 乗の差は端だけ）。`N_替` で書いた 3 つの行（`SwRow`：端の層・補題 G の和 `C(h⁸ + N_替h^{10})`・対の項の和〔足す項は `P_FX²`：残差の分を受ける〕）から (J) の行。**1 本の定理**：数え `N_替 ≤ C_ch^{−κ}`（κ ≥ 2）⇒ `max_n 𝓔_n ≤ K(h^{5−κ/2} + τ² + R)`。系：**`N_替 ≤ Ch^{−2}`（κ = 2。(E2) の帰結）⇒ 4 次、条件なし（κ = 3）⇒ 3.5 次** | `SwRow` の 3 つの行と数えは仮定（補題 A・G、(ii)(iii) の表）。`N_替 ≤ Ch^{−2}` は (E2) の帰結（187 の 5.2 節）で、(E2) そのもの（悪い〔角・歩〕の総数 `≤ C_*h^{−2}`）から出る所と数えの定理は紙。`e_n := u_n + G_n` は定義（紙の `e_n = P_nu_n` と同じ物である事は使わない）。「`G_n` は運んで読む・取り替えは G を替えない」は層の列の定めとして読む |
| (80) | **`crest_budget`**、系 **`crest_budget_E2`**・**`crest_budget_noE2`**、**`crest_N3_now`**（`crest_X`・`link_inputs`・`allBoxes_of_local`・`maxBox_of_local`・`bridge`） | (79) の結論から段 1 の (N1)(N2) を出し（仮定に置かない）、段 1 の残りの欄（`LocalAll`・`LocalMax`）と合わせる。1 本の定理：全部の箱 `F ≤ C h^q`、最大の箱 `\|Q_e\| ≤ C h^{q−1/2}`、`p_b = 5 − κ/2`、`p_b − 1 ≤ q ≤ p_b − 1/2`。**(N3) の `q = p_b − 1` も段 2 の結論から出す**（`crest_N3_now`）。系の全部の箱：**今の仮定で (E2) ⇒ 3 次、条件なし ⇒ 2.5 次。(β₂) の下で 3.5 次・3 次**。最大の箱（`LocalMax` の (Z2) の最大の列を仮定した読み）：2.5 次・2 次、(β₂) の下で 3 次・2.5 次 | つなぎ `Link`（Korn＋4′ 行、`E_n`・`U_n` の読み替え）と `R ≤ c_Rh^{p_b}`、曲線の誤差の行 `Ξ_n ≤ C_Ξh^{−1}(max_{k≤n}𝓔_k + X)`（187 の (2.5) と逆不等式）は仮定。**(β₂) は証明が無い**（Issue #892）。帯の箱は入れていない |
| (81) | `nonvacuous`（`ex_core`・`ex_JRow`・`ex_SwRow`・`ex_GRow`・`ex_Dis_pos`） | 仮定は空でない：`V = ℝ`、整合の残り `τh^p` を持つ中点の歩。`𝓔_n > 0`・散逸の和 > 0、`h ≤ h₀`、(E2) あり・なしの両方の型 | `G = 0`・`ζ′ = 0`（空間が全部）・`N_替 = 0` なので (J)・`SwRow`・(G)・(T) の欄は自明。`Link`・`LocalAll`・`LocalMax` の例は無い。CREST の走りではない |

## 副の Lean 9 本（研究 #842。一覧 B 8090871916、各行の原文は表の投稿）
**Lean が確かめたのは推論の鎖（と `GapSup.sup_sq_le` の 1 点の不等式）だけ。** 行の上界そのもの（補題 A・補題 G・定理 K・4′ 行・1 箱の上界・(P) 近似ほか）は構造体の欄に名前つきで置いた仮定で、紙のまま。今の CREST が仮定を満たす事は、どの行も Lean の外。番号 (88)〜(96) は仮の物（#880 の (82)〜(87) の後に置く前提。まとめの時に振り直す）。
| # | Lean の名 | 証明した事 | 限り | 投稿 |
| --- | --- | --- | --- | --- |
| (88) | `EnergyChain.w_eq`・`dnum_of_conclusion`・`energy_chain`・`prop_E_count`・**`prop_E`**・`prop_E_noE2`・`nonvacuous`・`ex_seq` | 命題 E の推論の鎖。`w_n = ζ′_n + 2G_{n+1} + (1−P)g_n` を `Run` の定義から導く。収束の結論から `ΣD_num ≤ C₁X² + C₂τ³`（`∃ C₁ C₂ h₀` が走りの全称の前）。数え `N_替 ≤ C_c h^{−2}` で `ΣD_num ≤ C(h⁸ + τ³ + R²)`、`h^{−3}`（条件なし）で `C(τ³ + R²)` | 足した仮定は `ERow` の 2 行（`‖G_{n+1}‖² ≤ K_G h⁹`〔補題 A〕・`‖g_n‖ ≤ C_g τ²`）。(S) の両側と `h ≤ 1` を使う。上界だけ（主の項の係数・下界は無い）。`nonvacuous` は `D_num = 0` の自明な例 | lean33 8089114569 |
| (89) | `SwitchRows.layer_end_of_tab`・`lemmaG_sum8`・`pairs_of_tab`・**`swRow_of_tab`**・**`JRow_of_tab`**・`nonvacuous` | 187 の 5.2 節の 3 の表の「1 歩」の行（`Tab`）から、`SwRow` の 3 つの形と (J) の行。補題 G の和は `C_G(h⁸ + N_替h^{10})`（滑りの和 `Ch⁸`） | 表の `h⁴` は時間の 2 乗平均の列 `ρ_n`（`Στρ_n² ≤ C_ρX²`）、𝓔 は `max_{k≤n}𝓔_k`、残差の分は和 `C_Rh^{4.5}R` で受ける。`n = 0` の行 `r0` は 187 の「始めの歩」より緩い仮定。歩の継ぎ目の G の差（和 `Ch⁹`）は 0 と読む。例は 0 の例だけ | lean10 8090015365 |
| (90) | `RemChain.rem_of_rows`・**`core_of_rows`**・`rem_187`・`rate_row`・`nonvacuous`・`ex_core_rows` | `Core.Rem` を行ごとの仮定（`Rows`：Korn・4′ 行・`split`・14 行の `Row187`・和の形の行・`r′`・`Pg`・`q′`・`d`）から導き、`Core` を出す（`convergence` の仮定がそのまま出る）。定数は `Fits` の陽の式 | 行の上界は全部「読んだだけ」の仮定。行の 𝓔 は `max_{k≤n}𝓔_k`。終わりの射影の残りは 1 歩の行 `‖q′_n‖ ≤ C_qτh·max𝓔 + ω^q_n`（(Q) 求積の (iii)）で受け、`θ ≤ 1`・`h ≤ 1` を使う。`split`（升目）は仮定。`Row187.thetaGap` は `Cτ𝓔_n·max_{k≤n}𝓔_k + Cτ𝓔_n(τ² + S_σ + h⁵)`。例は行 1 つだけ | lean9 8090387437 |
| (91) | `HorizonPartner.Partner`・**`T_of_partner`**・`diff_le_fine`・`fine_le_real`・`Partner.of_fine`・`Core.of_rest`・`core_iff`・系 `convergence_partner`・`convergence_count_*_partner`・`convergence_count_*_fine`・`crest_budget_*_partner`・`nonvacuous` | `Core.T`（視野の間の相手の差）を (P) 近似（(T) と同じ強さの、書き方だけ違う仮定）から：`C_T = 2C_a`（(F) の道は `C_T = 2C_a(2 + c₂² + ε)`）。`C_T` の存在が `K`・`h₀` の前。系は `Core.T` を仮定に置かずに、もとの定理と同じ次数（`crest_budget_*_partner` は (80) と同じく、今の仮定と (β₂) の下を分ける） | (P)・(F) そのものは紙（187 の 6 節の 6′ 行）。窓 `q ≥ 1/2`・`p ≤ 4`・`h ≤ 1`・`τ ≤ c₂h²` を使う | l-T 8090398126 |
| (92) | `GapSup.sup_sq_le`・`step_sup_le`・`sum_sup_le`・`rate`・`rate_main`・`rate_corollary`・`rate_bounded`・`thmP_now`・`thmP_form`・`thmP_form_delta`・`example_sin`・`example_chain` | 補題 J∞（187 の 5.1 節）：`‖j‖²_∞ ≤ ρ² + 2‖j‖‖∂_sj‖` を `C¹`・周期の関数で**証明**。歩の和 `Σh^{−1}J_n^∞ ≤ h^{−1}Σρ_n + h^{−1}(2C_1T·ΣJ_n)^{1/2}` と冪（主 `Ch`・系 `Ch^{3/4}`・`p ≥ 2` で有界）。定理 P の一般の形（`thmP_now`）：`ΣJ_n ≤ K h^{−1/2}(h⁴ + R)` から `h^{min(3/4, δ/2)}` | 1 点の不等式は `C¹` だけ（絶対連続は仮定 `hpt` で受ける）。前提 `‖∂_sj_n‖ ≤ C_1τ`・入力の和は仮定。`thmP_form`・`thmP_form_delta` は 187 の前の版の、`h^{1/2}` だけ強い前提の形 | l-J 8090478141 |
| (93) | `EqualFluids.G_eq_zero_iff`・**`JRow_of_noSlip`**・`X_noCount`・`core_noJ`・**`theorem_A`**・**`fourth_order`**・`theorem_A_sum`・`nonvacuous` | 定理 A（密度も粘性も同じ）の系：`c_{n+1} ∈ Z_{n+1}`（⇔ `G = 0`）なら (J) の行が成り、(E2)・`N_替` の数えを仮定に置かずに `max_n 𝓔_n ≤ K(h⁴ + τ² + R)`、`τΣa + ¼Σ‖ζ′‖² ≤ K_D(h⁴ + τ² + R)²`。`R ≤ c_Rh⁴` で 4 次 | `Core` は `N_替` の欄を 0 に置いた走りで読む（右辺 `X_A`）。`theorem_A_sum` の和は `max_{j≤k}𝓔_j²`。「同じ ⇒ `c_{n+1} ∈ Z_{n+1}`」は紙。例の `NoSlip` は自明。Korn の前 | l-A 8090492855 |
| (94) | `ResidualLines.Residual.R`・`sum_s_le_R`・`sum_t_le_R`・`Z1_of_line`・`Z1_main`・`Z1_field`・`Z1_field_sum`・`Step.part_a`〜`part_i`・`part_h_needs_lower`・`rest_max`・`nrmAll_le_of_max`・`nrmBand_le_of_max`・**`R4_of_parts`**・`R4_fields`・`Z1_example`・`example_holds` | 192 の (Z1) の出どころ（`R ≤ c_Rh^{p_b}` ⇒ `Σs_n, Σt_n ≤ c_Rh^{p−1/2}`）。`R` は像の曲線の標本の反復の残り `‖ω_n^Γ‖_{L²(Γ)}` を含む。(R4) の部品 (a)〜(i) → 1 行（曲線の誤差 `Ξ_n` と `A_n` の項つき。3 列とも `C₄ = (1 + c_𝓔^{1/2})C_大 + C_a + C_b`） | 部品の 1 箱の上界は仮定。(R4-a)(R4-b) は 3 つの読みとも仮定のまま。**(R4-b) の前の字（`Ξ_n` の項なし）は紙の支えが無かった（Issue #892）。今の字の支えは 192 の補題 ν1。**(R4-c)(R4-d) は `τ ≤ c₂h²`、(R4-h) は `τ ≥ c₁h²` を使う。`BudgetChain` の (R5) の欄の `s` は `s_n + t_n` と読む（`Z1_field_sum`） | l-rz 8090455446 |
| (95) | `BoxCount.count`・`all_of_box`・`all_of_max`・`curve_row`・`row1`〜`row7`・**`allBoxes_of_oneBox`**・`L_all_of_oneBox`・`ex_oneBox`・`ex_all`・`ex_R2_eq` | 192 の 5〜8 節の「1 箱の上界 → 全部の箱の 2 乗和」の数え。(R1)〜(R7) の全部の箱の列が名前つきの 1 箱の仮定から出て、`AllBoxes` と `F ≤ C·h^q` まで 1 本（(N3) は仮定。`q = p − 1/2` は (β₂) の下） | 1 箱の上界・重なりの上界・(G2)・補題 A・逆不等式・跡は仮定。(R4-a)(R4-b) は**全部の箱の上界そのものを仮定に置く**（`R4ab`：`Cτ(h⁴ + Ξ_n + h^{1/2}(A_n + E_n))`。`Ξ_n` の項の無い前の字は紙の支えが無かった：Issue #892）。(R3)(R5) の値の項の形は書き手の読み。(R5) は局所でない分 `Ch·s_n` を足し、`s` を `s_n + t_n` と読む。帯・最大の列は扱っていない | l-box 8090501144 |
| (96) | **`StageLink.link_of_rows`**、系 `inputs_of_rows`（`E_le`・`A_sq_le`・`stage_row`・`end_row`・`korn_row`・`nonvacuous`） | `Link` の 3 欄を、ノルムの定め・定理 K・4′ 行・相手の近さ・(T) から組む。密度の比べの定数は `ρ_α` だけ | 定理 K・4′ 行・相手の近さ（`row4c`）は仮定。勾配の側の定数は `1/μ_α + w_β²/μ_β` を含む（粘性比に一様とは言えない） | l-link 8090863833 |
| (97) | `BudgetChain.TotalRows`、`total_chain`・`total_order`・`total_momentum`・`totalDefect_le`・**`total_conclusion`**・**`order_total`**・`nonvacuous_total` | 192 の 10 節の鎖：`S(T) ≤ C(h^{p+1/2} + ΣJ_n + ΣΩ_n + hΣ(s_n+t_n) + Στ‖ξ_{θ,n}‖_{H¹})`、主 4 次・系 3.5 次。(Z2) の全部の列は 9 節の分けから出す。例の `S(T)` は `h^{3.5}` ちょうど | 表の 7 行は仮定。(R4) の行の `ξ` の項は、192 の今の字 `CτhΞ_n` に逆不等式を当てた形。(β₂) は要らない。相の面積の下の限りを足した。例は (R6) の分だけ |
| (98) | `ConvergenceChain.LocalBase`・`TotalLink`、`crest_inputs`・**`crest_total`**・**`crest_total_E2`**・**`crest_total_noE2`** | 収束の鎖とつないだ形：`N_替 ≤ C_ch^{−2}` で `S(T) ≤ Ch⁴`、条件なしで `Ch^{3.5}`。(N1)(N2) と曲線の誤差の大きさは段 2 の結論から出す。定理 L の (R4) の欄は使わない | (79)(80) の限りのまま。`‖ξ_{θ,n}‖_{H¹} ≤ C_Ξ(max_{k≤n}𝓔_k + X)`（187 の (2.5)）と、標本の反復の残りの和は仮定。`TotalLink` の例は無い |

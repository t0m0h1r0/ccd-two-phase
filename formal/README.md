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
- 環境を操作する書き方（`run_cmd`・`macro`・`elab`・`import Lean` など）と、行だけの `module` も落ちる。要る時は、入口の側を PR で替える。

## 「通った」の意味
入口は、(1) 落とす書き方が無い、(2) きれいな写しで `lake build` が通る、(3) 全ての宣言の公理が 3 つだけ、(4) コンパイルした物を leanchecker が核で確かめ直して通る、の全てが成った時だけ 0 を返す。
**命題の書き方が元の数学と合うかは、入口では分からない**（仮定に結論が入っていないか、仮定が空でないか）。人の照らしが要る。

知られている限り：Lean 自身の健全性の報告（leanprover/lean4 の 17202・17305）は、この版では直っていない。どちらも環境の操作か標準でない土台が要る物で、(1) と (4) で防ぐ。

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

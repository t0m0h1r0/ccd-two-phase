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

# crest/step/ — CREST の 1 歩の台本（改善 Python）の保存（#757 の 5 の①）

今の方式の台本が在る。**消さない。** 研究の走りが使っている台本を、第三者が同じ計算を作り直せる形で残す置き場。ここの版 `sparse`（SciPy だけの疎の版）を既定にする事は、まだ採用していない（既定の版の切り替えは、ユーザーの判断を待つ：#757、`docs/decisions.md`）。正式な計算の経路 `basilisk_cupy/` へ組み込む事も決まっていない。

## 中身
| ファイル | 中身 |
| --- | --- |
| `r3t.py` ← `r3o2.py` ← `r3r_d.py`・`r3g.py` | 列 T の問題と 1 歩（段 → 写像 → 曲線 → 終わりの射影）。`r3t.step` が 1 歩 |
| `r2space.py`・`cut.py`・`r3fast.py` | 空間（節点・切れたセルの点・拘束の行・結び・核） |
| `r2move.py`・`r2step.py`・`t4.py`・`curve.py`・`dsolve.py` | 曲線の作用素・面積・表面張力 |
| `theta.py` | 面積を保つ写像 Θ |
| `ba.py`・`a14.py` | 再構成の基底 φ̃（`ba.py` が `a14.py` を文字として読んで実行する） |
| `ref_c.py` | 回る円の参照解（読み込まれるだけ） |
| **`fastA.py`・`fastpy.py`** | **改善 Python**：上の台本を書き換えずに、読み込んだ後の関数だけを差し替える。Numba は要らない |
| **`version.py`** | **どの版で流すかの入口**。`CREST_STEP`（か `load(名)`）で選ぶ。下の「版」 |
| **`stop_lines.py`** | **反復を止める線**を `τh⁴` に比例させる 1 枚（下の「停止の線」）。どの版にも重なる |
| `fastB.py`・`a4.py`・`patch_sparse.py`・`saddle_lu.py` | 選べる版 `sparse` の部品：点を塊で処理／節点の行列を疎に／疎の解き。NumPy・SciPy だけ |
| `setups/flow.py`・`a03.py`・`a03r.py` | A0〜A3 の 1 歩（#685 8019680508・8020319912） |
| `setups/ta.py` | 定理 A を照らす走り（#685 8019459379・8021088944）。流した時のまま |
| `setups/ta_run.py` | 同じ走りを、入口 `version.py` を通して流す（版と停止の線を選べる。歩の数は環境変数 `M`） |
| `one_step.py`・`env.sh` | 1 歩だけ流す道具と、問題ごとの環境変数 |
| `tools_copy.py`・`MANIFEST.json` | もとの台本からの写し方と、対応表 |

## 版
| 名 | 中身 | 使い所 |
| --- | --- | --- |
| **`sparse`** | 点を塊で処理し、節点の行列と解きを疎にした物。NumPy・SciPy だけ | 名で選んだ時だけ（既定ではない。採用は #757 の判定とユーザーへの報告の後） |
| `blocks` | 点を塊で処理。代数は密 | 比べ |
| **`dense`（既定）** | 改善 Python（`fastA.py`）。**今までの走りの全部の版** | 今の走り。前の走りの再現 |
| `old` | 研究の台本のまま | 列 T の再現、基準 |

- 解く式・反復・**毎歩の診断は、どの版も同じ**。停止の線は版と別に選ぶ（次の節）（診断を減らす事は、この入口ではできない：`DIAG` は `full` だけ）。丸めは版で違う。
- 1 つのプロセスで版は 1 つ。`setups/` の A0〜A3・定理 A の台本は、流した時のまま `dense` を直に読む。
- `sparse` は、分解の失敗か、ピボット・Schur の比が線（1e-8・1e-7）を割ると**止まる**（密の解きへは戻らない）。続けて流すなら `CREST_STEP=dense` で始めから。
- 時間とメモリ（#757 8038298255。N = 48、1 歩、1 スレッド、診断は全部）：`dense` の .85〜.87 倍。最大メモリは手元で 1.0 GB（`dense` は 3.2 GB）。**ほかの N・全歩の時間は測っていない。**

## 停止の線
`CREST_STOP`（か `load(版, 停止の線)`）で選ぶ。
| 名 | 中身 |
| --- | --- |
| **`tau_h4`（既定）** | 段と終わりの射影の残り・曲線の Newton・Θ の隙間・中点の写像を、`c·τh⁴`（`c = .01`）より下まで回す（曲線と写像は、前の線とのきつい方）。**届かなければ止まる**（`NotReached`）。毎歩、届いた値を `stop`、線を `stop_lines` に記録する |
| `fixed` | 2026-12-24 までの走りの線（曲線 1e-13·R₀、解きは回数だけ、Θ 1e-12 を 3 回まで・届かなくても印なし） |

解く離散の式は同じで、反復の終わる所だけが違う。訳は #685 8051400553（187 の 5.1 節の残差 R が `h → 0` で `≤ Ch⁴` になる条件）。倍精度で線に届くのは N ≈ 125 くらいまでの見込み（外挿）。

## 今の走りの版との対応
`MANIFEST.json` に、ファイルごとに「走りが使う台本の SHA-256」「この写しの SHA-256」「替えた行の番号」が在る。替えたのは、**手元の場所を書いた行だけ**（9 ファイル、10 行）。ほかは 1 文字も違わない。`setups/` の 4 つと `r3t.py`・`theta.py` などは、SHA-256 そのものが一致する。
写しと元で、N = 24 の 1 歩を 3 例（改善 Python の始めと M/2、旧の始め）流し、曲線・係数・反復の回数・残差が**ビットまで同じ**事を確かめた（同じ計算機、1 スレッド）。計算機が違えば丸めは違う。

## 流し方
Python 3.13、`requirements/cpu.lock`（numpy 2.5.5・scipy 1.18.1・sympy 1.14.0）。
```bash
pip install --require-hashes -r requirements/cpu.lock
source crest/step/env.sh seriesT 24 1          # 問題・N・スレッド
python crest/step/one_step.py sparse 0 out.npz # 始めの 1 歩（blocks・dense・old も選べる）
```
**始めの状態**：円の補間の曲線と、厳密な速度の ρ の重みの射影（台本の中で作る）。
**途中の状態（M/2 など）**：列 T を始めから流す。`TAG` の名で T/4・T/2・T の状態（`c`・`y`）が残る。
```bash
source crest/step/env.sh seriesT 24 1; TAG=run24 python crest/step/version.py > run24.log   # CREST_STEP=dense などで版を選ぶ
python crest/step/one_step.py sparse 16 out.npz run24_k2.npz
```
#729 の測りに使った M/2 の状態は、`fastA.py` でなく差し替えなしの `r3t.py` で作った（全歩 N = 24 の差は速度 1.0e-13・曲線 3.7e-14）。
定理 A の走りを新しい版で：`source crest/step/env.sh theoremA 24` の後に `python crest/step/setups/ta_run.py 出力の場所`（`CREST_STEP`・`CREST_STOP` で選ぶ）。
**A0〜A3 と定理 A（流した時の版）**：`PLACE=0 source crest/step/env.sh A3 24` の後に `python crest/step/setups/a03.py 出力の名`、`source crest/step/env.sh theoremA 24` の後に `python crest/step/setups/ta.py 出力の場所`。読みの線と範囲は #685。

## 環境変数の門
台本は環境変数で設定を受ける。置き忘れや余計な値で別の計算になる事を防ぐために、`envgate.py` を頭に付けて起こす（仕様は E の `ENVGATE.md`、#842）。
```bash
source crest/step/env.sh theoremA 24 1; S=crest/step/setups/stop_tau_h4; export PYTHONPATH=$PWD/$S:$PYTHONPATH SHIFT=0
python crest/step/envgate.py $S/ts.py 出力の場所                          # 基の問題（密度比 100・中心・全部の歩）
RHO=1e3 python crest/step/envgate.py --case RHO=1e3 $S/ts.py 出力の場所    # 替える値は、起動の行で名指す
```
基と違う値、要る値の置き忘れ、置いてはならない変数が 1 つでも在れば、台本を起こさずに止まる（符号 3）。通れば、全部の変数の値を `出力の場所.台本の名.env.json` に書いてから、台本をそのまま流す。台本に新しい環境変数を足すと、表に行を足すまで `tests/test_envgate.py` が落ちる。

## 試験
`pytest crest/step/tests`（約 3 分）。写しが対応表のとおりか、4 つの版の 1 歩が残した曲線と #729 の線（1e-13）の内で合うか、既定の版に無くなった記録の列が無いか、停止の線に全部の反復が届くか・届かない時に止まるか、Numba・cvxopt 無しで動くか、階数が落ちた時に止まるか。

## 限り
- 列 T の判定は「読めない」（#685）。この置き場は計算の再現のためで、結果の正しさを言わない。
- 台本の中の題や番号は、書いた時のまま。`rows` は行の数で、階数ではない。
- 大きさの目安（1 歩、1 スレッド）：N = 48 で約 40 秒・3.2 GB、N = 72 で 7 GB。

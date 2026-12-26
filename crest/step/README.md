# crest/step/ — CREST の 1 歩の台本（改善 Python）の保存（#757 の 5 の①）

**採用ではない。** 研究の走りが使っている台本を、第三者が同じ計算を作り直せる形で残す置き場。正式な計算の経路は `basilisk_cupy/` のまま。丸ごと消してよい。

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
| `setups/flow.py`・`a03.py`・`a03r.py` | A0〜A3 の 1 歩（#685 8019680508・8020319912） |
| `setups/ta.py` | 定理 A を照らす走り（#685 8019459379・8021088944） |
| `one_step.py`・`env.sh` | 1 歩だけ流す道具と、問題ごとの環境変数 |
| `tools_copy.py`・`MANIFEST.json` | もとの台本からの写し方と、対応表 |

## 今の走りの版との対応
`MANIFEST.json` に、ファイルごとに「走りが使う台本の SHA-256」「この写しの SHA-256」「替えた行の番号」が在る。替えたのは、**手元の場所を書いた行だけ**（9 ファイル、10 行）。ほかは 1 文字も違わない。`setups/` の 4 つと `r3t.py`・`theta.py` などは、SHA-256 そのものが一致する。
写しと元で、N = 24 の 1 歩を 3 例（改善 Python の始めと M/2、旧の始め）流し、曲線・係数・反復の回数・残差が**ビットまで同じ**事を確かめた（同じ計算機、1 スレッド）。計算機が違えば丸めは違う。

## 流し方
Python 3.13、`requirements/cpu.lock`（numpy 2.5.5・scipy 1.18.1・sympy 1.14.0）。
```bash
pip install --require-hashes -r requirements/cpu.lock
source crest/step/env.sh seriesT 24 1          # 問題・N・スレッド
python crest/step/one_step.py A 0 out.npz      # 始めの 1 歩（old なら差し替えなし）
```
**始めの状態**：円の補間の曲線と、厳密な速度の ρ の重みの射影（台本の中で作る）。
**途中の状態（M/2 など）**：列 T を始めから流す。`TAG` の名で T/4・T/2・T の状態（`c`・`y`）が残る。
```bash
source crest/step/env.sh seriesT 24 1; TAG=run24 python crest/step/fastA.py > run24.log
python crest/step/one_step.py A 16 out.npz run24_k2.npz
```
#729 の測りに使った M/2 の状態は、`fastA.py` でなく差し替えなしの `r3t.py` で作った（全歩 N = 24 の差は速度 1.0e-13・曲線 3.7e-14）。
**A0〜A3 と定理 A**：`PLACE=0 source crest/step/env.sh A3 24` の後に `python crest/step/setups/a03.py 出力の名`、`source crest/step/env.sh theoremA 24` の後に `python crest/step/setups/ta.py 出力の場所`。読みの線と範囲は #685。

## 環境変数の門
台本は環境変数で設定を受ける。置き忘れや余計な値で別の計算になる事を防ぐために、`envgate.py` を頭に付けて起こす（仕様は E の `ENVGATE.md`、#842）。
```bash
source crest/step/env.sh theoremA 24 1; S=crest/step/setups/stop_tau_h4; export PYTHONPATH=$PWD/$S:$PYTHONPATH SHIFT=0
python crest/step/envgate.py $S/ts.py 出力の場所                          # 基の問題（密度比 100・中心・全部の歩）
RHO=1e3 python crest/step/envgate.py --case RHO=1e3 $S/ts.py 出力の場所    # 替える値は、起動の行で名指す
```
基と違う値、要る値の置き忘れ、置いてはならない変数が 1 つでも在れば、台本を起こさずに止まる（符号 3）。通れば、全部の変数の値を `出力の場所.台本の名.env.json` に書いてから、台本をそのまま流す。台本に新しい環境変数を足すと、表に行を足すまで `tests/test_envgate.py` が落ちる。

## 試験
`pytest crest/step/tests`（約 2 分）。写しが対応表のとおりか、1 歩が残した曲線と #729 の線（1e-13）の内で合うか。

## 限り
- 列 T の判定は「読めない」（#685）。この置き場は計算の再現のためで、結果の正しさを言わない。
- 台本の中の題や番号は、書いた時のまま。`rows` は行の数で、階数ではない。
- 大きさの目安（1 歩、1 スレッド）：N = 48 で約 40 秒・3.2 GB、N = 72 で 7 GB。

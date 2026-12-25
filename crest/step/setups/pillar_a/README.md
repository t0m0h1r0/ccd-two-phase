# 柱 A の版の走り（#685、ユーザーの決め #145 8058785632・8077195644）
**今の版（旧い解き `fastA`＋停止の線 `τh⁴`）の上に、全運動量の拘束 2 つを足す口。既定は切。** #757 の疎の解きの上では使わない（B 8077363969）。

| ファイル | 中身 |
| --- | --- |
| `../../pa.py` | 直しの中身（D1 8058951544・8058990509、C 8058968308） |
| `stop.py`・`tg_gate.py` | 今の版の走りが使う物の写し（1 字も替えていない） |
| `tg.py` | 今の版の走りの台本に、4 か所だけ足した物：`PA` の口／歩の数を短くする口 `NST`（道具の行用）／頭の行の `PA`／`pa.py` の SHA-256 |

- `PA` を置かないか `0`：`pa.py` を読み込みもしない。`PA=rec`：量を記録するだけ。`PA=1`：直す。`PAINJ=k,κx,κz`：わざと入れる欠け。
- 走り：`source crest/step/env.sh theoremA 24 1; export PYTHONPATH=$PWD/crest/step/setups/pillar_a:$PYTHONPATH SHIFT=0; python crest/step/setups/pillar_a/tg.py 出力の場所`
- 道具の行：`crest/step/tests/pa_tools.py`（19 行。16〜19 は外力の力積 `pa_I`・`pa_Ist`、定義は E の `qa/685-pillar-a` cf664488）と `tests/test_pa.py`。拘束を入れた歩を進める行は、まだ無い（今の版の測りが全部終わるまで流さない）。

# 885_kazu2：流す命令（2 本目の、保証つきの数）

スレッド 1（`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`）。`$PY` ＝いつもの環境の python（mpmath 1.3.0・numpy）、`$L` ＝計算の台帳の道具。リポジトリの根で流す。**0〜3 は、もう手元の決まり（1 コア・CPU 60 秒の内）で全部の範囲を覆って通った**（値は `885_kazu2.md`）。4・5 は箱を細かくして余りを見る物で、**00:01 UTC（09:01 JST）の後**に、台帳を通して流す。定理の側に要る物ではない。

| 番号 | 命令 | 実測・見込み |
| --- | --- | --- |
| 0 | `$PY design/checks/885_kazu2_known.py`、`$PY design/checks/885_kazu2_known_r.py` | 実測 45 秒・27 秒。終わりの行が `ALL OK` |
| 1 | `$PY design/checks/885_kazu2_n.py --out <置き場>/n1.jsonl` | 実測 25 秒・0.1 GB |
| 2 | `$PY design/checks/885_kazu2_r.py --types bc --step .003` | 実測 45 秒・0.03 GB |
| 3 | `$PY design/checks/885_kazu2_r.py --types abc --step .005` | 実測 34 秒・0.03 GB。`余弦` の欄だけ NG で正しい（この欄は型 bc の線） |
| 4 | `$L run kazu2_4 0.1 0.5 -- $PY design/checks/885_kazu2_n.py --fine 3 --nk 96 --out <置き場>/n3.jsonl` | 見込み 0.08 コア時間・0.5 GB |
| 5 | `$L run kazu2_5 0.1 0.2 -- $PY design/checks/885_kazu2_r.py --types abc --step .0015` | 見込み 0.04 コア時間・0.1 GB |

- 続きから：`n.py` は、角の箱 1 つごとに `--out` へ 1 行書き、同じ命令で続きから流れる（箱の分けが違う行は読まない）。`r.py` は 3 分以内なので、始めから流し直す。
- 終わりの行の `LINE … OK`・`RESULT … OK` を読む。`n.py` は、線を破ると終わりの番号 1。
- 台帳が NO なら流さない（1〜3 で定理に要る線は足りている）。

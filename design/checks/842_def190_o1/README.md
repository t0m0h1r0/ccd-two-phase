# ノート 190 の字だけから組んだ CREST の 1 歩（2 人めの組み直し）と、元の走りとの比べ

結果は #842 の【o1（一時の副）】の投稿。`crest190.py` は比べの前に固定した物（SHA-256 `55ba3d1fb7d339f4794da704555ed31bc5e3886460f8273c026bd424c98c1068`、2026-12-26 08:37:09 UTC）。

| ファイル | 流し方 |
| --- | --- |
| `crest190.py` | `python crest190.py N 歩の数（0 なら全部） 出力の所 [読み方=値 …]`。numpy・scipy だけ |
| `cmp_ref.py` | `source crest/step/env.sh theoremA N 1` の後に `python cmp_ref.py 元の走りの所 自分の出力の所 crest190.py N crest/step 歩 …`（元の読み手だけを使う） |
| `variants.py`・`variants2.py` | `python variants.py crest190.py N`、`python variants2.py variants.py crest190.py N`。字の読み方を替えた時の 1 歩後のずれ |
| `cmp_24.txt`・`cmp_36.txt` | 歩ごとの差（`cmp_ref.py` の出力） |

`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` で流した。

密度比 1000：`run_ratio.py crest190.py N 1000 出力の所`（`crest190.py` は 1 字も替えていない）。流す前の書き出しは `before_r1000.md`、比べ（`env.sh` の後に `RHO=1e3`）は `cmp_r1000_24.txt`・`cmp_r1000_36.txt`。

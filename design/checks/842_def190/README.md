# ノート 190 の字だけから組んだ CREST の 1 歩（2 人めの組み直し）と、元の走りとの比べ

結果は #842 の【o1（一時の副）】の投稿。`crest190.py` は比べの前に固定した物（SHA-256 `55ba3d1fb7d339f4794da704555ed31bc5e3886460f8273c026bd424c98c1068`、2026-12-26 08:37:09 UTC）。

| ファイル | 流し方 |
| --- | --- |
| `crest190.py` | `python crest190.py N 歩の数（0 なら全部） 出力の所 [読み方=値 …]`。numpy・scipy だけ |
| `cmp_ref.py` | `source crest/step/env.sh theoremA N 1` の後に `python cmp_ref.py 元の走りの所 自分の出力の所 crest190.py N crest/step 歩 …`（元の読み手だけを使う） |
| `variants.py`・`variants2.py` | `python variants.py crest190.py N`、`python variants2.py variants.py crest190.py N`。字の読み方を替えた時の 1 歩後のずれ |
| `cmp_24.txt`・`cmp_36.txt` | 歩ごとの差（`cmp_ref.py` の出力） |

`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` で流した。

## 置き場と試験（main に入れる時に足した物）
元は枝 `fleet/1226-o1`（`8b61107b`）の `design/checks/842_def190_o1/`。上の 7 つのファイルは 1 字も替えずに写した（`crest190.py` の SHA-256 は上と同じ）。足したのは次の 2 つだけ。

| ファイル | 中身 |
| --- | --- |
| `test_step1_24.py` | 格子 24 の 1 歩が、元の走り（`theoremA`・格子 24）の 1 歩と合うか。台本の SHA-256 も見る。線は、曲線の係数の差 /0.25 ≤ 1e-13、速度の L²・最大 ≤ `.01τh⁴`、読めない点 0 |
| `conftest.py` | 試験の引数 `--ref-run`（元の走りの所）・`--ref-code`（元の読み手の所。既定はこのリポジトリの `crest/step`） |

流し方：`pytest design/checks/842_def190 --ref-run 元の走りの所 -rs`（scipy が要る）。`--ref-run` が無い時は、理由をつけて飛ばす（SKIPPED）。渡した所に `s_000.npz`・`s_001.npz` が無い時は失敗にする。1 歩と比べで約 20 秒・1 スレッド。

# crest/ — 計算基盤の比べの試作（#729）

**採用ではない。** 正式な計算の経路は `basilisk_cupy/` と研究の台本のまま。この置き場は、丸ごと消してよい。外（PyPI・crates.io）へ公開しない。

| 場所 | 中身 |
| --- | --- |
| `python/crest_proto/` | 点の処理の 1 まとまり（写像・基底・小さい行列の足し込み・残差の積み）の NumPy・Numba と、Rust の薄いつなぎ |
| `rust/` | 同じまとまりの Rust（crate `crest_proto_core`、PyO3）。性能の道としては止めた（Numba の 1.31 倍、線は 1.5 倍）。仕様変更の比べの材料 |
| `tests/` | 部品の確かめ（定義どおりの 80 ビットの和と比べる）。`PYTHONPATH=crest/python pytest crest/tests` |
| `bench/` | 測りの台本。研究の台本（main には無い）の場所を環境変数 `CREST_TOOL_PATH` で渡す。無ければ動かない |
| `bench/fastpy.py`・`trig_mode.py`・`patch.py` | 研究の台本を書き換えずに、読み込んだ後の関数だけを差し替える（基底の表の使い回し・三角補間の FFT の形・点の処理のまとまり）。**`fastpy.py` だけでは旧と同じ関数にならない**（真ん中のモードの扱い）：いつも `trig_mode.py` と組で使う |
| `requirements/perf.lock` | `requirements/cpu.lock` に足す、比べの環境だけの固定 |

空間の形：`(lut, off, nconst, ndof)`。`lut[i, k]` は節点の番号（無ければ −1）、`off` は相の始めの列、`nconst` は外の相だけ 2（一様な速度 2 つ）。
測りの結果と線は #729 のコメント。

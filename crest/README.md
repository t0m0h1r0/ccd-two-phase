# crest/ — 研究の走りの 1 歩の台本（`step/`）と、計算基盤の比べの試作（#729）

**`step/` には、今の方式の台本が在る。消さない**（#757）。それ以外（Numba・Rust・疎の解きの速度の比べの試作、#729）は、**正式な計算には採用していない**：Numba は正式な依存に加えない・Rust へ全面移行しない（`docs/decisions.md` の 2026-12-24 の行）。既定の計算の経路 `basilisk_cupy/` へ組み込む事も決まっていない。外（PyPI・crates.io）へ公開しない。

| 場所 | 中身 |
| --- | --- |
| `python/crest_proto/` | 点の処理の 1 まとまり（写像・基底・小さい行列の足し込み・残差の積み）の NumPy・Numba と、Rust の薄いつなぎ |
| `python/crest_proto/saddle.py` | 拘束つきの解き：疎のコレスキー ＋ 小さい Schur（CHOLMOD、cvxopt）。階数落ちに近ければ止まる |
| `rust/` | 同じまとまりの Rust（crate `crest_proto_core`、PyO3）。性能の道としては止めた（Numba の 1.31 倍、線は 1.5 倍）。仕様変更の比べの材料 |
| `tests/` | 部品の確かめ（定義どおりの 80 ビットの和と比べる）。`PYTHONPATH=crest/python pytest crest/tests` |
| `bench/` | 測りの台本。研究の台本（main には無い）の場所を環境変数 `CREST_TOOL_PATH` で渡す。無ければ動かない |
| `bench/fastpy.py`・`trig_mode.py`・`patch.py` | 研究の台本を書き換えずに、読み込んだ後の関数だけを差し替える（基底の表の使い回し・三角補間の FFT の形・点の処理のまとまり）。**`fastpy.py` だけでは旧と同じ関数にならない**（真ん中のモードの扱い）：いつも `trig_mode.py` と組で使う |
| `step/` | **研究の走りの 1 歩の台本**（#757）。版を `CREST_STEP` で選ぶ（既定は今の走りの版。SciPy だけの疎の版は名で選ぶ）。Numba なしで動く。対応表と流し方は `step/README.md` |
| `requirements/perf.lock` | `requirements/cpu.lock` に足す、比べの環境だけの固定 |

空間の形：`(lut, off, nconst, ndof)`。`lut[i, k]` は節点の番号（無ければ −1）、`off` は相の始めの列、`nconst` は外の相だけ 2（一様な速度 2 つ）。
**`bench/patch_sparse.py`・`patch_nodal.py`**（疎の解き・疎の節点の行列）の密の診断は `DIAG` で選ぶ：`full`（毎歩）／`some`（始め・M/4・M/2・M と、止まる線の 100 倍以内に近づいた歩）／`light`（取らない）。どれでも毎歩の `watch`（ピボットの比・`S` の固有値の比）と `‖q‖` は残る。**記録の `rows` は界面の行の数で、測った階数ではない**：階数の落ちは `watch` で見る。`full` でない走りの時間は「同じ計算の高速化」に数えない。
**疎の版の記録を門に使う時の注意**（#745 の C の指摘）：
- 道具の解きの相対の残差 `resid` は、どの `DIAG` でも出さない（`nan`）。`resid` を門にする読みには使えない。
- 継ぎ目 `seam` は、密の診断を取らない歩では `nan`。`nan > 線` は偽なので、継ぎ目を門にする読みを**黙って通る**。その型の読みには `full` の記録だけを使う。
- `light` は、止まる線に近づいても密の診断を取らない。合否の線を固定する走りには使わない。

測りの結果と線は #729 のコメント。

副：W-readme
枝：b/readme-1227
先に見た物：KIMARI3.md、頼みの文（bunsho の 1・3・書き方）、`origin/p/145-hiki2` の docs/handover_overview.md の 0〜2 節、crest/README.md・crest/step/README.md・formal/README.md・requirements/README.md、NOTICE.md、docs/decisions.md、#729・#757 の本文と 8038298255。

読んだ版：基の main c9ca841b6f2bab62ccd823bdf5ae1752de73013f（README を移した版）。新しいクローンの版は ee5c032317a08290eeb2fca478258794ec7c55bf（その後の main。命令は同じ）。

# 1. README の移しの機械の比べ
- 前の README.md：1557 行 → docs/basilisk_port.md：1561 行（頭に 4 行の案内を足した）。
- 直した相対のリンク：2（`](LICENSE)` → `](../LICENSE)`、`](NOTICE.md)` → `](../NOTICE.md)`。画像・`docs/…` の相対のリンクは前の README に無かった）。
- 消えた行：**0**（difflib で、リンクの直しを当てた前の 1557 行が、後の文書に同じ順で全部在る）。
- 後の文書の相対のリンクの先：3 つ、無い物 0。
- 台本（短く）：`old=行の一覧; fixed=old にリンクの置換; difflib.SequenceMatcher(autojunk=False).get_opcodes()` の delete・replace の行の数の和を数える；`](…)` の先（http・# を除く）が docs/ から見て在るかを os.path.exists で見る。

# 2. README の命令を、新しいクローンと新しい仮想環境で流した結果
| 命令 | 結果 | 秒 |
| --- | --- | --- |
| `python3 -m venv` ＋ `pip install --require-hashes -r requirements/cpu.lock` ＋ `pip install --no-deps --no-build-isolation --no-index -e ".[dev]"`（台帳 readme_1b） | 通った（numpy 2.5.5・scipy 1.18.1・sympy 1.14.0・pytest 9.2.0、Python 3.13.5） | 13 |
| `source crest/step/env.sh seriesT 24 1` ＋ `python crest/step/one_step.py sparse 0 out.npz`（台帳 readme_2） | `sparse N 24 k0 0: step 6.9 s, peak 0.39 GB`。out.npz：`q` = 3.9e-16・5.6e-17、`its` = [2, 7, 7, 2, 2] | 10 |
| `pytest -q tests/test_boundary_and_operators.py tests/test_face_divergence.py tests/test_conserving.py`（台帳 readme_3） | 30 passed | 55 |
| `python3 -I formal/check.py --help` | 引数の表が出た（終了 0） | 1 未満 |
スレッドは 1。仮想環境の置き場は README の `.venv` と別の場所（手元の規則による）。それ以外の命令の字は同じ。

# 3. 流していない命令
- `python3 -I formal/check.py`・`selftest`：共有の Mathlib が要り、新しいクローンだけでは流れない。README の時間は、formal/README.md の「約 1 分半」と、CI の上限 30 分の写し。
- `pytest crest/step/tests`（約 3 分）、全部の試験（約 35 分）：時間の目安は在る記録（crest/step/README.md・手元の記憶の記録）の写し。
- `requirements/gpu.lock`：GPU が無い。

# 4. 直した字
- crest/README.md・crest/step/README.md：「採用ではない…丸ごと消してよい」→「今の方式の台本が在る。消さない」。採用の話の中身は、docs/decisions.md の 2026-12-24 の行（Numba は正式な依存に加えない・Rust へ全面移行しない）と #757（既定の版の切り替え・正式な経路への置換は、報告の後にユーザーが決める）で確かめた。
- NOTICE.md 46 行：`README.md` → `docs/basilisk_port.md`（前の README）。ほかの字は替えない。
- basilisk_cupy/time/imex_rk.py の 3 行目の docstring は**替えていない**（README の「Time step」を指したまま。次にこのファイルを触る時に `docs/basilisk_port.md` へ直す）。
- README が引く docs/handover_overview.md は、別の枝から同じ PR に入る（この枝には無い）。

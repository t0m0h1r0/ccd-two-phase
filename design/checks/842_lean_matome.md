副：T-842-lean-matome
枝：t/842-lean-matome
先に見た物：無し

読んだ版：確かめた commit c9fead544f4d34615d61bdd410a497307eeded6e（main 37c80e7f + fleet/1226-lean-all 7e1a5886 + t/842-lean-obi-S 33337cf1）

結論：全部の確かめ（`python3 -I formal/check.py`、台帳 lean_all_1227 経由）は 1 回で通った（EXIT 0）。

通った：定理 1291・宣言 2886

- 版：leanprover/lean4:v4.36.0・mathlib-fc4f59e577fe-lean4.36.0
- 公理の一覧：propext・Classical.choice・Quot.sound の 3 つが 1272 宣言、propext・Quot.sound が 2 宣言、公理なしが 17 宣言。許す 3 つの外は無い。
- かかった時間：作り 474.7 秒・公理 12.0 秒・核の確かめ直し 702.8 秒。CPU 秒 1310.1。メモリの最大 1.27 GB。
- 合わせた作業：merge は import の行（CrestFormal.lean）だけがぶつかり、両方を残した。`BudgetTotal`・`BudgetTotalLink` の import 2 行と README の (97)(98) の行を足した。定理の文・証明・仮定は替えていない。

注意：局所の収支の鎖の仮定 (R4) は、紙の (R4-b) が直るまで、紙の支えが無い。

言えない事：Lean は仮定の下の推論の鎖だけを確かめた。命題の書き方が元の数学と合うかは、この確かめでは分からない。

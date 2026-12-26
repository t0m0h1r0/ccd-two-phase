# E：粘性の跳びの読みの台本 2 本の突き合わせ（作り物の状態。#842 8098912383・後の判定の元）
- 環境：`K1DIR`・`K2DIR` ＝ 2 本の台本の置き場（`design/checks/842_kink_1`・`842_kink_2`）、`S000` ＝ 格子 24 の走りの始めの状態 `s_000.npz`、scipy の入る Python。
- `colT.py` ＝ `qa/685-time-table` の `design/checks/685_e_time/read_colT.py` をこの場所に写した物（`x2.py` が読む）。
- `x1.py DIR`（作り物の状態と kink1 の値）→ `x2.py DIR`（同じ状態で kink2 と `read_colT.dsnu`）。`e2.py DIR N`（格子 48 の通し用の作り物、1 区間 N 点）。`y1.py k1|k2`（始めの当てはめだけ）。
- 台帳を通して流す。実の走りの結果の値は読まない。

"""P 統括の依頼（#1306、2027-01-01）：①の 1 段（厳密な界面。対照 k と道具の欄を含む `exact_state`）を格子 36・60 で 1 回ずつ流し、秒・メモリ・合計の見込みだけを出す。
走りの状態は開かない。欄の値（a_j・対照・道具）は、受け取ってすぐ捨て、画面にもファイルにも出さない。
流し方：hiyou.py <格子 36|60>。1 回に 1 格子（メモリの最大を格子ごとに読むため）。係数の数は Nc = 2N // 3（crest/step/env.sh 4 行）。"""
import os
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yomi as Y                                          # numpy より先に読む（スレッドを 1 にする）

N = int(sys.argv[1])
assert N in (36, 60)
r, shift = Y.GROUPS[Y.MAIN_GROUP]
M = Y.STEPS[N]
c0 = time.process_time()
mod = Y.load_step()
load = time.process_time() - c0
c0 = time.process_time()
for m, t, c in Y.exact_curves(mod, N, M, 2*N//3, shift):
    if m == M//2:
        break
trace = (time.process_time() - c0)/m                       # 1 段あたりの曲線の分
c0, w0 = time.process_time(), time.time()
Y.exact_state(mod, c, N, r, t)                             # 返りは使わない
print(f"N={N} 段 {M//2}/{M}：1 段の CPU {time.process_time() - c0:.1f} s（壁 {time.time() - w0:.1f} s）、曲線 {trace:.2f} s/段、読み込み {load:.1f} s、メモリの最大 {Y.peak_gb():.2f} GB")

"""数値計算のスレッドを 1 に固定する。どの台本も、numpy を読む前に、頭で fix() を呼ぶ。
環境に 1 でない値が在れば止まる。無ければ 1 を入れる。numpy が先に読まれていれば（値が効かないので）止まる。"""
import os, sys
NAMES = ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"); DONE = []
def fix():
    if DONE: return
    bad = [f"{k} = {os.environ[k]}" for k in NAMES if os.environ.get(k, "1") != "1"] + (["numpy is loaded already"] if "numpy" in sys.modules else [])
    if bad: raise SystemExit("one thread only, NOT STARTED: " + "; ".join(bad))
    os.environ.update({k: "1" for k in NAMES}); DONE.append(1)
def fix2():
    """前の走りの状態の照らしだけ（足しの紙 943_sen_z.md の 2 節）：走りと同じ 2 スレッド。環境に 2 でない値が在れば止まる"""
    bad = [f"{k} = {os.environ[k]}" for k in NAMES if os.environ.get(k, "2") != "2"] + (["numpy is loaded already"] if "numpy" in sys.modules else [])
    if DONE or bad: raise SystemExit("two threads, NOT STARTED: " + "; ".join(bad or ["one thread is fixed already"]))
    os.environ.update({k: "2" for k in NAMES}); DONE.append(2)
def check():
    """部品を読んだ後：この過程のスレッドが実際に 1 本か"""
    n = len(os.listdir("/proc/self/task"))
    if n != 1: raise SystemExit(f"one thread only, NOT STARTED: the process has {n} threads")

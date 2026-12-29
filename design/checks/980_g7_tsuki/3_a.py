"""台本 a で全部の場合を読む。段 2 の場合は、段 1 を読んで --mae の口で重ねる。同じ中身の状態は 1 回だけ計る（d_g7a の関数を覚え書きで包むだけ）"""
import json, os, sys, time
from os.path import dirname, abspath; sys.path.insert(0, dirname(abspath(__file__)))
import michi as W
sys.path.insert(0, W.A); import yomu_g7a as Y, d_g7a as DG
OUT = W.OUT
def dame(*a, **k): raise AssertionError("本物の門か git")
Y.open_gate.require_open = dame; Y.open_gate._git = dame; J, N, D, C = {}, {}, {}, {}; oj, oN, oD, oC = DG.jotai, DG.Nashi, DG.D, DG.cells
def kagi(d, k):
    try: s = os.stat(f"{d}/s_{k:03d}.npz"); return s.st_dev, s.st_ino, s.st_mtime_ns, s.st_size
    except OSError: return None
def oboe(M, q, f, *a):
    if q is None: return f(*a)
    if q not in M:
        try: M[q] = f(*a)
        except (DG.Kake, DG.HiYuugen) as e: M[q] = e
    if isinstance(M[q], Exception): raise M[q]
    return M[q]
DG.jotai = lambda d, k: oboe(J, kagi(d, k), oj, d, k); DG.cells = lambda d, k: oboe(C, kagi(d, k), oC, d, k); DG.Nashi = lambda c, y, m, n: oboe(N, (id(c), id(y), n), oN, c, y, m, n); DG.D = lambda A, c, y, m, rho, g, r: oboe(D, (id(A), id(c), id(y), rho["L"]), oD, A, c, y, m, rho, g, r)
kai = json.load(open(OUT + "/kai.json")); R = {}; MON = []; t0 = time.process_time(); mon = lambda v, k: MON.append(k) or "0"*40; f = OUT + "/mae.json"; yo = lambda c, d, m: json.loads(json.dumps(Y.kiyoi(Y.yomu(f"{OUT}/{c}/hon", d, m, mon, None, W.NZ))))
for c, q in kai.items():
    try:
        r = yo(c, 1, None)
        if q["dan"] == 2: json.dump(r, open(f, "w")); r2 = yo(c, 2, f); r2["hashiri"].update(r["hashiri"]); r2["tomeru"] = r2["tomeru"] or r["tomeru"]; r = r2
        R[c] = r
    except (Exception, SystemExit) as e: R[c] = dict(ochita=type(e).__name__ + ": " + str(e)[:300])
json.dump(R, open(OUT + "/yomi_a.json", "w"), ensure_ascii=False); print(f"a の読み {len(R)} 場合、偽の門 {len(MON)} 回、{time.process_time() - t0:.0f} s。落ちた：", [c for c in R if "ochita" in R[c]])
H = f"{OUT}/b/x_jitsu/hon/{W.NZ}"; H2 = f"{OUT}/b/x_jitsu_dan2/hon/{W.NZ}"
for n, d, x, y, k, rl in ((24, H, "P0_l_24_1", "PS_l_24_1", 320, 1e-3), (36, H2, "P0_h_36_1", "PS_h_36_1", 720, 1e3)): t = time.process_time(); D0 = oD(oN(*oj(d + x, k), n), *oj(d + y, k), dict(L=rl, H=1.), .1, .26)[0]; print(f"a の D(t) の 1 歩（格子 {n}）{time.process_time() - t:.2f} s", repr(D0))

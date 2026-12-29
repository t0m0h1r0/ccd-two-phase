"""台本 a で全部の場合を読む。段 2 の場合は、段 1 を読んで --mae で重ねる。同じ中身の状態は 1 回だけ計る（DG の関数を覚え書きで包むだけ。retsu は a のまま）"""
import os, sys, json, time
W = os.path.dirname(os.path.abspath(__file__)); OUT = W + "/out"; sys.path.insert(0, W + "/tree_a/design/checks/980_g7_yomi_a")
import yomu_g7a as Y, d_g7a as DG
def dame(*a, **k): raise AssertionError("本物の門か git")
Y.open_gate.require_open = dame; Y.open_gate._git = dame
J, N, D = {}, {}, {}; oj, oN, oD = DG.jotai, DG.Nashi, DG.D
def jotai(d, k):
    f = f"{d}/s_{k:03d}.npz"
    try: s = os.stat(f)
    except OSError: return oj(d, k)
    q = (s.st_dev, s.st_ino, s.st_mtime_ns, s.st_size)
    if q not in J: J[q] = oj(d, k)
    return J[q]
def Nashi(c, y, m, n):
    q = (id(c), id(y), n)
    if q not in N: N[q] = oN(c, y, m, n)
    return N[q]
def D_(A, c, y, m, rho, g, r):
    q = (id(A), id(c), id(y), rho["L"])
    if q not in D:
        try: D[q] = oD(A, c, y, m, rho, g, r)
        except (DG.Kake, DG.HiYuugen) as e: D[q] = e
    if isinstance(D[q], Exception): raise D[q]
    return D[q]
DG.jotai, DG.Nashi, DG.D = jotai, Nashi, D_
kai = json.load(open(OUT + "/kai.json")); R = {}; MON = []; t0 = time.process_time(); mon = lambda v, k: MON.append(k) or "0" * 40; f = OUT + "/mae.json"
for c, q in kai.items():
    try:
        r = json.loads(json.dumps(Y.kiyoi(Y.yomu(f"{OUT}/{c}/hon", 1, None, mon, None, "nise_"))))
        if q["dan"] == 2:
            json.dump(r, open(f, "w")); r2 = json.loads(json.dumps(Y.kiyoi(Y.yomu(f"{OUT}/{c}/hon", 2, f, mon, None, "nise_")))); r2["hashiri"].update(r["hashiri"]); r2["dan1_no_go"] = r["dan_no_go"]; r = r2
        R[c] = r
    except (Exception, SystemExit) as e: R[c] = dict(ochita=type(e).__name__ + ": " + str(e)[:300])
json.dump(R, open(OUT + "/yomi_a.json", "w"), ensure_ascii=False); print(f"a の読み {len(R)} 場合、門 {len(MON)} 回、{time.process_time() - t0:.0f} s"); print([c for c in R if "ochita" in R[c]])

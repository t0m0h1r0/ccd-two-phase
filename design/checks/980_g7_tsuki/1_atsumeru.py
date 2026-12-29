"""a の試しの場合を、a の作り手のまま書き出す（D は偽物のまま。状態は後で 2_ が足す）"""
import os, sys, json, types
W = os.path.dirname(os.path.abspath(__file__)); OUT = W + "/out/a"; sys.path.insert(0, W + "/tree_a/design/checks/980_g7_yomi_a")
import tameshi_g7a as T
Y = T.Y; N_ = "nise_"; meta = {}; lab = [""]; os.makedirs(OUT)
o_miru = T.miru
def miru(na, *a, **k):
    lab[0] = na
    try: return o_miru(na, *a, **k)
    finally: lab[0] = ""
def yomu(kae={}, dan=1, D=T.nise_D, mae=None, nashi=(), gate=T.nise_mon):
    c = f"a{len(meta):03d}"; d = f"{OUT}/{c}/hon"; os.makedirs(d); m = {}
    for n in Y.DAN[1] + (Y.DAN[2] if dan == 2 else []):
        if n in kae and n in Y.DAN[dan]: T.tsukuru(d, n, **kae[n]); m[n] = dict(ugoki=kae[n].get("ugoki", 1.2), c=kae[n].get("c"), npz=kae[n].get("npz", True))
        elif n not in nashi: os.symlink(f"../../_base/{N_}{n}", f"{d}/{N_}{n}")
    meta[c] = dict(na=lab[0] or ("基" if not (kae or nashi) else "名なし：" + "・".join([*kae, *nashi])), dan=dan, runs=m, nashi=list(nashi), D_nise=D is not T.nise_D)
    return json.loads(json.dumps(Y.kiyoi(Y.yomu(d, dan, mae, gate, D, N_)), allow_nan=False))
T.yomu, T.miru = yomu, miru
sys.modules["tameshi_d_g7a"] = types.ModuleType("tameshi_d_g7a")        # 11 節（本物の D）に入ったら止まる
for d in (1, 2):
    for n in Y.DAN[d]: T.tsukuru(OUT + "/_base", n)
try: T.main()
except AttributeError as e: print("11 節で止めた：", e)
finally: T.shutil.rmtree(T.T)
json.dump(meta, open(OUT + "/meta.json", "w"), ensure_ascii=False, indent=1); print(len(meta), "場合。a の試し：", T.kazu)

"""a の試し（tameshi_g7a.py）の場合を、a の作り手のまま書き出す。D はここでは偽物。状態は 2_b.py が足す"""
import json, os, sys, types
from os.path import dirname, abspath; sys.path.insert(0, dirname(abspath(__file__)))
import michi as W
sys.path.insert(0, W.A); import tameshi_g7a as T
Y, OUT, meta, lab = T.Y, W.OUT + "/a", {}, [""]; os.makedirs(OUT); o_miru = T.miru
def r_no_ran(f, kesu=()):
    """流す版の頭に在る欄のうち、a の作り手に無い物（r ほか）を足す"""
    L = open(f).read().split("\n")
    try: q = json.loads(L[0])
    except ValueError: return
    if isinstance(q, dict) and "head" in q and "rL" in q["head"]: l = "_l_" in os.path.basename(dirname(f)); [q["head"].setdefault(p, v) for p, v in dict(r=1000. if l else .001, WL=.001/1.001 if l else 1000/1001, theta=.08, WT="mass", CQ=.01, DEEP=0).items() if p not in kesu]; L[0] = json.dumps(q); open(f, "w").write("\n".join(L))
def tsukuru(d, n, **k): T.tsukuru(d, n, **k); r_no_ran(f"{d}/{W.NZ}{n}/log", [p for p, v in (k.get("head") or {}).items() if v == "KESU"])
def miru(na, *a, **k):
    lab[0] = na
    try: return o_miru(na, *a, **k)
    finally: lab[0] = ""
def yomu(kae={}, dan=1, D=T.nise_D, mae=None, nashi=(), gate=T.nise_mon):
    c = f"a{len(meta):03d}"; d = f"{OUT}/{c}/hon"; os.makedirs(d); m = {}
    for n in Y.DAN[1] + (Y.DAN[2] if dan == 2 else []):
        if n in kae and n in Y.DAN[dan]: tsukuru(d, n, **kae[n]); m[n] = dict(ugoki=kae[n].get("ugoki", 1.2), c=kae[n].get("c"), npz=kae[n].get("npz", True))
        elif n not in nashi: os.symlink(f"../../_base/{W.NZ}{n}", f"{d}/{W.NZ}{n}")
    meta[c] = dict(na=lab[0] or "・".join([*kae, *nashi]) or "基", dan=dan, runs=m, D_nise=D is not T.nise_D); return json.loads(json.dumps(Y.kiyoi(Y.yomu(d, dan, mae, gate, D, W.NZ)), allow_nan=False))
T.yomu, T.miru = yomu, miru; sys.modules["tameshi_d_g7a"] = types.ModuleType("tameshi_d_g7a")        # 11 節（本物の D）の頭で止まる
[tsukuru(OUT + "/_base", n) for d in (1, 2) for n in Y.DAN[d]]
try: T.main()
except AttributeError as e: print("止めた所：", e)
finally: T.shutil.rmtree(T.T)
json.dump(meta, open(OUT + "/meta.json", "w"), ensure_ascii=False, indent=1); print(len(meta), "場合。a の試し（通る・外れ）：", T.kazu)

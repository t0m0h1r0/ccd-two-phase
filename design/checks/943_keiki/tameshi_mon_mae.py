"""V の Minor 1・2 の外れる例が、直す前の mon.py（d274055e）を通る事の控え。直した後に落ちる事は tameshi_mon.py が見る。
直す前の版を置き場に取り出してから流す（git show d274055e:design/checks/943_keiki/mon.py > 場所/mon.py）。
直す前の mon.py は ndof の欄を知らないので、流し終えた tameshi_mon.py の出力の写しから ndof・ndof_0 を外してから壊す。
  tameshi_mon_mae.py 名 直す前の版の場所 流し終えた tameshi_mon.py の置き場（_out の下の名）
成る＝壊さない写しと、壊した写しの全部が、外れ 0。場所の後ろの旗・2 つ目の場所は、出口 0 で黙って捨てられる。"""
import json, os, shutil, subprocess, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import numpy as np, terashi
MON = os.path.abspath(sys.argv[2]); sys.path.insert(0, MON); import mon; assert os.path.dirname(mon.__file__) == MON
W = os.path.join(HERE, "_out", sys.argv[1]); os.makedirs(W); SRC = os.path.join(HERE, "_out", sys.argv[3])
w = mon.setting(16, steps=3, tend=.02, R=.3, Nc=12, NTH=768, r=10., CQ=1., ts=SRC + "/src/ts.py"); base = W + "/base"; shutil.copytree(SRC + "/ari", base)
L = [json.loads(l) for l in open(base + "/keiki.jsonl")]; [q.pop(k, None) for q in L for k in ("ndof", "ndof_0")]; open(base + "/keiki.jsonl", "w").write("".join(json.dumps(q) + "\n" for q in L))
def edit(d, f, i, fn): L = open(f"{d}/{f}").read().splitlines(); q = json.loads(L[i]); fn(q); L[i] = json.dumps(q); open(f"{d}/{f}", "w").write("\n".join(L) + "\n")
def put(*ks):
    def f(q):
        for k in ks[:-2]: q = q[k]
        q[ks[-2]] = ks[-1]
    return f
def cut(f, k):
    def g(d): q = dict(np.load(f"{d}/{f}")); q[k] = q[k][:1]; np.savez(f"{d}/{f}", **q)
    return g
def other_step(d): q = json.loads(open(d + "/gate_2_3.jsonl").read().splitlines()[0]); q["k"] = 1; open(d + "/gate_1.jsonl", "w").write(json.dumps(q) + "\n")
def at(f, i, *ks): return lambda d: edit(d, f, i, put(*ks))
B = {"nothing broken": lambda d: None, "y1 cut": cut("s_002.npz", "y1"), "ym cut": cut("st_002.npz", "ym"), "start y1 cut": cut("s_000.npz", "y1"), "gate line of another step": other_step,
     "nan word, gate": at("gate_1.jsonl", 0, "eta_a", "nan"), "nan word, instrument": at("keiki.jsonl", 2, "half", "hat", "L", 0, "nan"), "nan word, log": at("log", 4, "rec", "E", "nan"),
     **{k: at("log", 0, "head", k, v) for k, v in (("shift", .37), ("center", [.6, .55]), ("CASE", "tg"), ("WT", "half"), ("mmu", 10.))}}
O = {}
for name, fn in B.items(): d = W + "/C"; shutil.rmtree(d, ignore_errors=True); shutil.copytree(base, d); fn(d); O[name] = mon.look(d, w, True, True)[0]
f = os.path.join(MON, "mon.py"); shutil.copytree(base, W + "/nogate"); [os.remove(f"{W}/nogate/{g}") for g in os.listdir(W + "/nogate") if g.startswith("gate")]
drv = W + "/drv.py"; open(drv, "w").write(f"import sys; sys.path[:0] = {[MON, HERE]!r}\nf = {f!r}; a, b = open(f).read().split('if __name__ == \"__main__\":')\ng = dict(__name__='__main__', __file__=f); exec(a, g); g['setting'] = lambda **k: {w!r}\nexec('if __name__ == \"__main__\":' + b, g)\n")
for name, a in (("flag after the place", ("nogate", "--gate")), ("second place", ("base", "nogate"))): p = subprocess.run([sys.executable, "-B", "-I", drv, "--N", "16", *a], cwd=W, capture_output=True, text=True); O[name] = [] if p.returncode == 0 and p.stdout.startswith("ok") else [p.returncode, p.stdout[:200], p.stderr[-200:]]
bad = [k for k, v in O.items() if v]; print(json.dumps(dict(passes=[k for k, v in O.items() if not v], stopped={k: O[k][:3] for k in bad}), indent=1)); sys.exit(int(bool(bad)))

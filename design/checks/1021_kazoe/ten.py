"""台本の側（倍精度、走りと同じ並び）：点の荷重 jump の 2 成分を、2 進の有理数として厳密に足す（6 節の 6.1 の F~・S_n・H~）。
ten.py 格子 出力 [--ho 歩数]：env.sh の theoremA（スレッド 2）、setups/stop_tau_h4 を読み込みの道の頭、SHIFT=0 で流す（nagasu.sh）。
crest/step の台本は読み込むだけ。保存した状態・段の曲線・走りの記録は開かない。画面には時間とメモリだけを出す。"""
import sys, os, json, time, resource
t00 = time.time()
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "../../../crest/step")); TAC = os.path.join(STEP, "setups/stop_tau_h4/tac.py")
NN, OUT = int(sys.argv[1]), sys.argv[2]; HO = int(sys.argv[sys.argv.index("--ho") + 1]) if "--ho" in sys.argv else None; sys.argv = [TAC]
src = open(TAC, encoding="utf-8").read(); assert src.count("def check():") == 1; ns = dict(__name__="tac_head", __file__=TAC); head_ok = True
try: exec(compile(src.split("def check():")[0], TAC, "exec"), ns)      # 頭（assert を含む）をそのまま流す
except AssertionError: head_ok = False
if not head_ok: json.dump(dict(N=NN, head_ok=False), open(OUT, "w")); sys.exit("頭の assert が落ちた")
import numpy as np, scipy, theta, fastpy
D, TAU, M, z0 = ns["D"], ns["TAU"], ns["M"], ns["z0"]; K = D.K; assert D.N == NN
def exact(a):
    """倍精度の数の厳密な和（有理数）。"""
    m, e = np.frexp(np.asarray(a, float)); m = (m*2.**53).astype(np.int64); e = e.astype(int) - 53; b = int(e.min()); return Fr(sum(int(p) << int(r - b) for p, r in zip(m, e)))*Fr(2)**b
s_ = lambda f: f"{f.numerator}/{f.denominator}"
def load(z, t):
    """r3o2.force の荷重の行と同じ：曲線の点と、点の荷重の 2 成分（基底を掛ける前）。"""
    x, y, nx, ny, kp = D.exact_quad(z); return D.jump(x, y, nx, ny, t, kap=kp)
def column(j):
    """相 H の定数の 2 列を、r3o2.force と同じ順の倍精度で積む（基底の値は 1 と 0）。"""
    n = len(j[0]); u, v = np.tile([1., 0.], (n, 1)), np.tile([0., 1.], (n, 1)); m = np.zeros(2); np.add.at(m, np.tile([0, 1], (n, 1)), D.LS*D.WHH*(u*j[0][:, None] + v*j[1][:, None])); return m
uv = lambda z: [[float(v).hex() for v in a] for a in (np.sin(K*z.real)*np.cos(K*z.imag), -np.cos(K*z.real)*np.sin(K*z.imag))]
o = dict(N=NN, M=M, head_ok=True, tau=TAU.hex(), wL=float(D.WL).hex(), wH=float(D.WHH).hex(), numpy=np.__version__, scipy=scipy.__version__, threads=[os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")],
         ev=theta.Curve.ev is fastpy.ev, mid=fastpy.MID, src=sorted({os.path.relpath(f, STEP) for f in (getattr(m, "__file__", None) for m in list(sys.modules.values())) if f and os.path.abspath(f).startswith(STEP + os.sep)}),
         env={k: os.environ.get(k) for k in "N NC M RHO RV CASE WT PAD NGQ NGCT XCROSS R2DROPN FINALPROJ R2ETA NTH SHIFT".split()}, steps=[])
Z = [exact(a) for a in load(z0, 0.)]; dx = [exact(a) for a in load(z0 + 1e-8, 0.)]; dy = [exact(a) for a in load(z0 + 1e-8j, 0.)]; o["control"] = [s_(dx[0] - Z[0]), s_(dy[1] - Z[1])]      # 6.3 の 6
t1 = time.time(); z = z0; tt = 0.; sec = []
for k in range(M if HO is None else HO):
    s0 = time.time(); assert tt == k*TAU; t = k*TAU + TAU/2; w = D.trace(z, tt, t); j = load(w, t); H = column(j); a = np.concatenate(j)
    o["steps"].append(dict(k=k, t=float(t).hex(), amp=float(D.amp(t)).hex(), nq=len(j[0]), finite=bool(np.isfinite(a).all() and np.isfinite(H).all()), Ft=[s_(exact(q)) for q in j], S=s_(exact(np.abs(a))), H=[float(q).hex() for q in H]))
    if k in (0, M - 1): o["steps"][-1]["uv"] = uv(w)
    z = D.trace(z, k*TAU, (k + 1)*TAU); tt = (k + 1)*TAU; sec.append(time.time() - s0)
json.dump(o, open(OUT + ".tmp", "w")); os.replace(OUT + ".tmp", OUT); r = resource.getrusage(resource.RUSAGE_SELF)
print(f"格子 {NN}：終わった。始めの用意 {t1 - t00:.1f} s、1 歩 最大 {max(sec):.2f} s、芯の時間 {r.ru_utime + r.ru_stime:.0f} s、メモリ {r.ru_maxrss/2**20:.2f} GB")

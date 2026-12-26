"""step 16 of kk48_96 again up to Theta (from the saved start state and the step's own functions), gap of both phases per repeat, with 64 / 128 / 256 samples per interval. No error is computed."""
import sys, json, numpy as np; RUN, K0 = sys.argv[1], int(sys.argv[2]); sys.argv = ["tk.py", "--lib"]; src = open("tk.py").read(); exec(src[:src.index("def check():")]); import theta
a = np.load(f"{RUN}/s_{K0:03d}.npz"); st = np.load(f"{RUN}/st_{K0 + 1:03d}.npz") if __import__("os").path.exists(f"{RUN}/st_{K0 + 1:03d}.npz") else None
c0, y0 = a["c1"], a["y1"]; P0 = RM.space(c0); D.ZEX.update(z=D.trace(z0, 0., K0*TAU), t=K0*TAU); keep = {}; f0 = T3.fit_theta
def catch(Sm, ph, ym, c0_, c1, tau, X, Z): keep.update(Sm=Sm, ym=ym, c1=c1); raise StopIteration
T3.fit_theta = catch; D.STAGE.update(t=(K0 + .5)*TAU, z=z0, save="")
try: T3.step(P0, y0, A0, K0*TAU)
except StopIteration: pass
Sm, ym, c1 = keep["Sm"], keep["ym"], keep["c1"]; print("line", stop.line("theta"), "curve nodes", NC)
for n in (64, 128, 256, 512):
    for ph in "LH":
        g = evalz(c0, np.arange(n*NC)/n); gx, gz = T3.flow(Sm, ph, ym, g.real, g.imag, TAU)[:2]; G_ = theta.Curve(gx + 1j*gz); r = []
        for it in range(9): e = theta.offset(G_, c1); r.append(np.abs(e).max()); G_ = theta.Curve(theta.one(G_, e, T3.THETA, G_.z))
        print(n, ph, " ".join("%.1e" % v for v in r), flush=True)

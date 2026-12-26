"""one step of a finished run again up to Theta, gap of the worse phase per repeat with 64 and 128 samples per interval: thr.py RUN STEP. No error is computed."""
import sys, os, numpy as np; run, K1 = sys.argv[1], int(sys.argv[2]); sys.argv = ["ts.py", "--lib"]; src = open("tg.py").read(); exec(src[:src.index("def check():")]); import theta
K0 = K1 - 1; a = np.load(f"{run}/s_{K0:03d}.npz"); c0, y0 = a["c1"], a["y1"]; P0 = RM.space(c0); D.ZEX.update(z=D.trace(z0, 0., K0*TAU), t=K0*TAU); keep = {}
def catch(Sm, ph, ym, c0_, c1, tau, X, Z): keep.update(Sm=Sm, ym=ym, c1=c1); raise StopIteration
T3.fit_theta = catch; D.STAGE.update(t=(K0 + .5)*TAU, z=z0, save="")
try: T3.step(P0, y0, A0, K0*TAU)
except StopIteration: pass
Sm, ym, c1 = keep["Sm"], keep["ym"], keep["c1"]; L = stop.line("theta")
for n in (64, 128):
    for ph in "LH":
        g = evalz(c0, np.arange(n*NC)/n); gx, gz = T3.flow(Sm, ph, ym, g.real, g.imag, TAU)[:2]; G_ = theta.Curve(gx + 1j*gz); r = []
        for it in range(5): e = theta.offset(G_, c1); r.append(np.abs(e).max()/L); G_ = theta.Curve(theta.one(G_, e, T3.THETA, G_.z))
        print(os.path.basename(run), "step", K1, "samples", n, ph, "gap / line per repeat:", " ".join("%.2g" % v for v in r), flush=True)

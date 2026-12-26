"""E: one step from a kept state with the fast evaluations of the runs (MODE fast) or with the original formulas (MODE orig). LINES.md.
fe.py MODE N K OUT [ctrl]   STEPDIR = crest/step, RUNDIR = kept run (s_%03d.npz, st_%03d.npz). Nothing measured goes to the terminal."""
import sys, os, json, numpy as np
MODE, N_, K, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; CTRL = "ctrl" in sys.argv[5:]
sys.path[:0] = [os.environ["STEPDIR"], os.environ["STEPDIR"] + "/setups/stop_tau_h4"]
import cut, r3fast, theta
ev0 = theta.Curve.ev
if MODE == "fast": import fastA
else: r3fast.install = lambda: None; r3fast.roots = cut._roots_monotone
import r3t as T, t4, stop
from curve import evalz, area_quad
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; N, NC = D.N, D.NC; R = .26; TE = .075; M = {24: 24, 48: 96}[N]; CTR = np.array([.5473, .5119])
assert N == N_ and D.M == M and T3.NTH == 64*NC and T3.NGQ == 12 and D.r == 100.
D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = CTR; D.T = TE; D.TAU = TE/M; D.setup(); TAU = D.TAU
if CTRL: f_ = T3.FORCE; T3.FORCE = lambda Pm, t: f_(Pm, t)*(1 + 1e-6)
from r2step import cvec, cfrom
RUN = os.environ["RUNDIR"]; a = np.load("%s/s_%03d.npz" % (RUN, K)); st = np.load("%s/st_%03d.npz" % (RUN, K + 1)); c, y = a["c1"], a["y1"]; cm, yms = st["cm"], st["ym"]
z0 = CTR[0] + 1j*CTR[1] + R*np.exp(2j*np.pi*np.arange(1024)/1024); A0 = area_quad(np.asarray(RM.make_c(NC, (CTR - .5)*N, N)))
zk = D.trace(z0, 0., K*TAU); D.ZEX.update(z=zk, t=K*TAU); o = {}
def where(f): c_ = getattr(f, "__code__", None); return "%s:%d" % (os.path.basename(c_.co_filename), c_.co_firstlineno) if c_ else repr(f)
names = dict(S1=t4.S1, acc=T3.R.Space._acc, evalv=T3.R.Space.evalv, bmat=G.bmat, gram=G.Pts.gram, vel=T3.vel, ev=theta.Curve.ev, near=theta.Curve.near, gradA=RM.gradA, cross=T3.R.Curve.cross, roots=r3fast.roots)
open(OUT + ".funcs", "w").write(json.dumps({k: where(v) for k, v in names.items()}) + "\n")
# items at identical inputs (mid configuration and stage field of the run)
P0 = RM.space(c); Pm = RM.space(cm); S0, Sm = P0["S"], Pm["S"]; q = G.Pts.__new__(G.Pts); q.p = G.points(c, [(0, 0)], T3.NGQ); q.w = {p: np.tile(q.p[p][2], 2) for p in q.p}; q.bad = 0.
Bm, t0 = {}, {}
for p, (x, z, w) in q.p.items():
    X, Z_ = T3.flow(S0, p, y, x, z, TAU/2)[:2]; Bm[p] = G.bmat(Sm, p, X, Z_)[0]; t0[p] = G.bmat(S0, p, x, z)[0] @ y
o["q1a"] = q.load(Bm, t0); o["q1b"] = q.gram(Bm).toarray() @ yms; o["q2"] = TAU/2*(Sm.A @ yms); o["q3"] = TAU/2*T3.FORCE(Pm, (K + .5)*TAU); o["SmM"] = Sm.M; o["SmA"] = Sm.A
rho = np.where(np.arange(Sm.ndof) >= Sm.off["H"], T3.rho["H"], T3.rho["L"]); o["Zm"] = Pm["Z"]; o["Mrm"] = rho[:, None]*Sm.M; o["lutL"], o["lutH"] = Sm.lut["L"], Sm.lut["H"]
# one step, as the run does it
D.STAGE.update(t=(K + .5)*TAU, z=zk, save=OUT + "_st.npz"); D.ZEX.update(z=zk, t=K*TAU); D.RESID.clear(); stop.LOG.clear(); P1, y1, inf = T3.step(P0, y, A0, K*TAU)
s = np.load(OUT + "_st.npz"); o["ym"], o["y1"], o["c1"] = s["ym"], y1, P1["c"]; o["Sm2M"] = RM.space(s["cm"])["S"].M
S1 = P1["S"]; o["Mr1"] = np.where(np.arange(S1.ndof) >= S1.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*S1.M; o["lut1L"], o["lut1H"] = S1.lut["L"], S1.lut["H"]
for p in "LH": o["X_" + p] = np.stack(T3.CARRIED[p])
if MODE == "fast":                                      # Theta: values of the interpolant of the image curve, fast, original, and the direct sum of every Fourier term
    g = evalz(c, np.arange(T3.NTH)*NC/T3.NTH); pp = np.random.default_rng(1).random(4000)*2*np.pi; d6 = {}
    for p in "LH":
        gx, gz = T3.flow(Sm, p, yms, g.real, g.imag, TAU)[:2]; G_ = theta.Curve(gx + 1j*gz); direct = (np.exp(1j*np.outer(pp, G_.k))*G_.F[None, :]).sum(1)
        d6[p] = [float(np.abs(G_.ev(pp) - direct).max()), float(np.abs(ev0(G_, pp) - direct).max())]
    o["q6"] = np.array([d6["L"], d6["H"]])
np.savez(OUT + ".npz", **o); print("finished", MODE, N, K, CTRL)

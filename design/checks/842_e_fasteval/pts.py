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
d = dict(yms=yms, Zm=o["Zm"], Mrm=o["Mrm"], q1b=o["q1b"], lutL=Sm.lut["L"], lutH=Sm.lut["H"], off=np.array([Sm.off["L"], Sm.off["H"]]), nH=len(Sm.nodes["H"]), ndof=Sm.ndof, rho=np.array([T3.rho["L"], T3.rho["H"]]))
for p, (x, z, w) in q.p.items():
    X, Z_ = T3.flow(S0, p, y, x, z, TAU/2)[:2]; d["X" + p], d["Z" + p], d["w" + p] = X, Z_, w
if MODE == "orig":
    # what the state difference of one step moves in the sum over the boxes: momentum of dy1 on the carried and on the new points (no S itself is formed)
    a_, b_ = np.load("o48.npz"), np.load("f48.npz"); S1 = RM.space(a_["c1"])["S"]; dy = b_["y1"] - a_["y1"]; new = G.points(a_["c1"], [(0, 0)], T3.NGQ); tot = np.zeros(2); M_ = 0.
    for p, (x, z, w) in q.p.items():
        for pts_, sg in ((a_["X_" + p], 1.), (np.stack(new[p][:2]), -1.)):
            ww = w if sg > 0 else new[p][2]; u, v = T3.vel(S1, p, dy, pts_[0], pts_[1])[:2]; tot += sg*T3.rho[p]*np.array([ww @ u, ww @ v])
        M_ += T3.rho[p]*w.sum()
    d["dS"] = np.hypot(*tot)/M_
    d["dy1"] = np.sqrt(dy @ (a_["Mr1"] @ dy))
np.savez(OUT + ".npz", **d); print("finished")

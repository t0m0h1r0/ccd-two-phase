"""Robustness runs of 685_e_g7 (fixed tables E 16d6e063, user's decision #145 8077859230): the drop of pillar C carried once across the box by a uniform flow, density inside/outside = 1/DR, with a small divergence-free perturbation of the start. Same scheme and calls as mom/mom.py (187, stop lines CQ tau h^4; CQ = .001 here).
g7.py OUT : env U0 U1 STEPS PERT (none | L | S) EPS (|u'|max/|U|).
L: psi = B((r - R)/h - 1.5) cos 4 theta, B(s) = (1 - s^2)^6 on |s| < 1: the light phase only, between .5 and 2.5 cells outside the drop (the former L: one row of nodes 1.5 cells from the interface, 4 waves). S: psi = cos(8 pi x) cos(8 pi y) in both phases (the former S). Both scaled so that the largest |u'| = EPS |U|.
The box is periodic, but the curve routines want the drop inside the unit box: when its centre (by the uniform flow, so the same step in every run) passes .66, curve and unknowns are renumbered by 8 cells. This is a relabelling of the same discrete state; state files carry the shift."""
import sys, os, json, time, math, resource, hashlib, numpy as np; t0 = time.time(); import fastA, r3t as T, t4
import stop
from curve import evalz, area_quad
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; N, NC = D.N, D.NC; E = os.environ; U = np.array([float(E["U0"]), float(E["U1"])]); NS = int(E["STEPS"]); PERT = E.get("PERT", "none"); EPS = float(E.get("EPS", 1e-3)); R = .26; CTR = np.array([.5473, .5119]); TAU = 1.8/N**2; H = 1/N; SH = 8; TOP = .66
D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = CTR; D.TAU = TAU; D.T = NS*TAU; D.setup(); assert N == 24 and T3.TAU == TAU and T3.a == R and D.muH == D.muL == .01 and D.SGM == .1 and D.rH == 1. and D.WT == "mass" and T3.NTH == 64*NC and D.r in (1e-3, 1e-6) and PERT in ("none", "L", "S")
rho = T3.rho; KEEP = {}; T3.FORCE = None; T3.LEAK = lambda Pm, ym, a_, b_, tau: KEEP.update(ym=ym, cm=Pm["c"]) or {}; T.GR.update(L=float("nan"), H=float("nan")); T3.uref = D.uref = lambda x, y, t: (np.full(len(x), U[0]), np.full(len(x), U[1]))
def pert(x, z):
    """the unscaled perturbation (psi_z, -psi_x) at points"""
    if PERT == "S": k = 8*np.pi; return -k*np.cos(k*x)*np.sin(k*z), k*np.sin(k*x)*np.cos(k*z)
    a, b = x - CTR[0], z - CTR[1]; r = np.hypot(a, b); s = (r - R)/H - 1.5; i = np.abs(s) < 1; q = np.where(i, 1 - s*s, 0.); B, dB = q**6, -12*s*q**5/H; r = np.where(i, r, 1.); th = np.arctan2(b, a); c, d = np.cos(4*th), -4*np.sin(4*th); px, pz = dB*c*a/r - B*d*b/r**2, dB*c*b/r + B*d*a/r**2; return pz, -px
def scale(): g = (np.arange(1200) + .5)/1200; x, z = np.meshgrid(g, g); u, v = pert(x.ravel(), z.ravel()); return EPS*np.hypot(*U)/np.hypot(u, v).max()
AMP = 0. if PERT == "none" or EPS == 0 else scale(); target = lambda x, z: np.r_[U[0] + AMP*pert(x, z)[0], U[1] + AMP*pert(x, z)[1]] if AMP else np.repeat(U, len(x))
def renumber(P, y, s):
    """the same state on the grid renumbered by s cells: node (i, k) becomes (i - s0, k - s1)"""
    S = P["S"]; Q = RM.space(np.asarray(P["c"]) - (s[0] + 1j*s[1])*H); W = Q["S"]; o = np.zeros(W.ndof); assert W.ndof == S.ndof; seen = np.zeros(W.ndof, bool); mv = [0]*S.ndof
    for p in "LH":
        a, b = S.lut[p], np.roll(W.lut[p], s, (0, 1)); assert np.array_equal(a >= 0, b >= 0), "renumbering changes the set of nodes"; i = a >= 0; o[W.off[p] + b[i]] = y[S.off[p] + a[i]]; seen[W.off[p] + b[i]] = True
    n = len(S.nodes["H"]); o[W.off["H"] + n:W.off["H"] + n + 2] = y[S.off["H"] + n:S.off["H"] + n + 2]; seen[W.off["H"] + n:W.off["H"] + n + 2] = True; assert seen.all(); return Q, o
def schedule(k):
    """cells to renumber by after step k (from the uniform flow only)"""
    c = CTR + U*TAU*np.arange(NS + 1)[:, None]; tot = np.zeros(2, int); s = np.zeros(2, int)
    for j in range(1, k + 1): s = np.where(c[j] - tot*H > TOP, SH, 0); tot = tot + s
    return tuple(int(v) for v in s), tot
def meas(P, y):
    S = P["S"]; o = dict(dmax=0., mom=[0., 0.])
    for p in "LH": x, z, w = S.pts[p][:3]; u, v, _ = T3.vel(S, p, y, x, z); o["dmax"] = max(o["dmax"], float(np.hypot(u - U[0], v - U[1]).max())); o["mom"] = [o["mom"][0] + rho[p]*math.fsum(w*u), o["mom"][1] + rho[p]*math.fsum(w*v)]
    return o
def start():
    c0 = np.asarray(RM.make_c(NC, (CTR - .5)*N, N)); P = RM.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); t = {p: target(q.p[p][0], q.p[p][1]) for p in q.p}; return c0, P, G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: t[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5)[0]
if __name__ == "__main__":
    c0, P, y = start(); A0 = area_quad(c0); out = sys.argv[1]; os.makedirs(out); log = open(out + "/log", "w"); w = lambda d: print(json.dumps(d, default=float), file=log, flush=True); np.savez(out + "/s_000.npz", c1=c0, y1=y, shift=[0, 0]); here = os.path.dirname(os.path.abspath(__file__))
    w(dict(head=dict(N=N, Nc=NC, tau=TAU, steps=NS, rho=rho, mu=RM.MU, gamma=D.SGM, U=U.tolist(), pert=PERT, eps=EPS, amp=AMP, CQ=stop.CQ, lines={z: stop.line(z) for z in ("curve", "solve", "theta", "map")}, sha256={f: hashlib.sha256(open(p, "rb").read()).hexdigest() for f, p in (("g7.py", here + "/g7.py"), ("stop.py", stop.__file__))}))); w(dict(rec=dict(k=0, **meas(P, y))))
    for k in range(NS):
        D.STAGE.update(t=(k + .5)*TAU, z=None, save=""); D.RESID.clear(); stop.LOG.clear(); P, y, inf = T3.step(P, y, A0, k*TAU); s, tot = schedule(k + 1); st = {z: max(v) for z, v in stop.LOG.items() if not z.endswith("_it")}
        if any(s): P, y = renumber(P, y, s)
        np.savez(f"{out}/s_{k + 1:03d}.npz", c1=P["c"], y1=y, shift=tot); r = np.abs(evalz(P["c"], np.arange(0, NC, 1/64), 1))*N; w(dict(rec=dict(k=k + 1, **meas(P, y), area=area_quad(P["c"]) - A0, bad_w=inf["bad_w"], ratio=[float(r.min()), float(r.max())], its=inf["its"], stop=st, shift=tot.tolist(), secs=time.time() - t0)))
        if inf["bad_w"]: w(dict(stopped=k + 1)); print("STOPPED", out, k + 1); sys.exit(1)
    w(dict(done=True, secs=time.time() - t0, peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)); print("finished", out, "steps", NS, "s %.0f" % (time.time() - t0), "GB %.2f" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))

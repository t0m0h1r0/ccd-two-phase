"""#685: spurious momentum at density ratio 1000 (TABLE.md of qa/685-momentum). Drop carried by a uniform flow, no outer force, the scheme of 187 with the stop lines tau h^4. Density outside 1, inside 1000 or 1/1000 (env DR = outside/inside), viscosity .01 in both phases, gamma .1.
mom.py OUT : env U0 U1 (velocity), STEPS, SHAPE (0 circle | .05 ellipse), CX CY (start centre), K (none | K1 | K2). Per step: v_inf, momentum on the space's own points (P_own) and on the points of the end projection with the weights used there (P_used), per phase, phase masses. Nothing measured goes to the terminal.
K1: body force g = (1e-6, 0) on the heavy phase in the stage. K2: the values handed to the end projection x (1 + 1e-6) in the heavy phase (TABLE.md 634531f8)."""
import sys, os, json, time, math, resource, hashlib, numpy as np; t0 = time.time(); import fastA, r3t as T, t4
import stop
from curve import evalz, area_quad
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; N, NC = D.N, D.NC; E = os.environ; U = np.array([float(E["U0"]), float(E["U1"])]); NS = int(E["STEPS"]); EPS = float(E.get("SHAPE", 0)); KIND = E.get("K", "none"); R = .26; CTR = np.array([float(E["CX"]), float(E["CY"])]); TAU = 1.8/N**2
D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = CTR; D.TAU = TAU; D.T = NS*TAU; D.setup(); assert T3.TAU == TAU and T3.a == R and D.muH == D.muL == .01 and D.SGM == .1 and D.rH == 1. and D.WT == "mass" and T3.NTH == 64*NC
rho = T3.rho; HV = max("LH", key=lambda p: rho[p]); KEEP = {}; T3.FORCE = None; T3.LEAK = lambda Pm, ym, a_, b_, tau: KEEP.update(ym=ym, cm=Pm["c"]) or {}; T.GR.update(L=float("nan"), H=float("nan")); T3.uref = D.uref = lambda x, y, t: (np.full(len(x), U[0]), np.full(len(x), U[1])); D.trace = lambda z, a, b: z + (b - a)*(U[0] + 1j*U[1])
def body(Pm, t):
    S = Pm["S"]; m = np.zeros(S.ndof); x, z, w = S.pts[HV][:3]; u, v, cols = S.evalv(HV, x, z)[:3]; np.add.at(m, cols, (rho[HV]*1e-6*w)[:, None]*u); return m
if KIND == "K1": T3.FORCE = body
END = {}; gramq = G.Pts.gram
class Pts(G.Pts):
    def gram(s, B): END["q"] = s; return gramq(s, B)                    # the last Gram matrix of a step is the one of the end projection
G.Pts = Pts
if KIND == "K2":                                                         # the values handed to the end projection, heavy phase only
    a_ = "tg[ph] = 2*(Bm[ph] @ ym) - t0[ph]"; assert stop.src.count(a_) == 1; exec(compile(stop.src.replace(a_, f"tg[ph] = (2*(Bm[ph] @ ym) - t0[ph])*(1 + 1e-6*(ph == {HV!r}))"), "step K2", "exec"), T3.__dict__); T._step = T3.step; T3.step = T.step
def start(): 
    th = 2*np.pi*np.arange(4096)/4096; z = CTR[0] + 1j*CTR[1] + R*((1 + EPS)*np.cos(th) + 1j*(1 - EPS)*np.sin(th))
    if EPS == 0: return np.asarray(RM.make_c(NC, (CTR - .5)*N, N))
    s = np.r_[0, np.cumsum(np.abs(np.diff(np.r_[z, z[:1]])))]; q = np.interp(s[-1]*np.arange(NC)/NC, s, np.r_[th, 2*np.pi]); zn = CTR[0] + 1j*CTR[1] + R*((1 + EPS)*np.cos(q) + 1j*(1 - EPS)*np.sin(q)); return np.linalg.solve(np.stack([t4.pphi(np.arange(NC) - m, NC) for m in range(NC)], 1), zn)
def meas(P, y):
    S = P["S"]; o = dict(vinf=0., mom={}, mass={}, dmom={}); 
    for p in "LH": x, z, w = S.pts[p][:3]; u, v, bad = T3.vel(S, p, y, x, z); o["vinf"] = max(o["vinf"], float(np.hypot(u - U[0], v - U[1]).max())); o["mom"][p] = [rho[p]*math.fsum(w*u), rho[p]*math.fsum(w*v)]; o["dmom"][p] = [rho[p]*math.fsum(w*(u - U[0])), rho[p]*math.fsum(w*(v - U[1]))]; o["mass"][p] = rho[p]*math.fsum(w)
    return o
def used(P, y):
    q = END["q"]; o = {}
    for p in "LH": X, Z = T3.CARRIED[p]; u, v, _ = T3.vel(P["S"], p, y, X, Z); w = q.w[p][:len(X)]; o[p] = [rho[p]*math.fsum(w*u), rho[p]*math.fsum(w*v)]
    return o
c0 = start(); A0 = area_quad(c0); P = RM.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); y = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: np.repeat(U, len(q.p[p][0])) - B[p] @ y for p in B}), np.zeros(S.ndof), 5)[0]; ext = lambda c: [float(f(evalz(c, np.arange(0, NC, 1/64)).real)) for f in (np.min, np.max)] + [float(f(evalz(c, np.arange(0, NC, 1/64)).imag)) for f in (np.min, np.max)]
e0, tr = ext(c0), U*NS*TAU; inside = min(e0[0], e0[0] + tr[0], e0[2], e0[2] + tr[1]) > 0 and max(e0[1], e0[1] + tr[0], e0[3], e0[3] + tr[1]) < 1
if "--check" in sys.argv: print(json.dumps(dict(N=N, steps=NS, T=NS*TAU, rho=rho, heavy=HV, start=e0, end=[e0[0] + tr[0], e0[1] + tr[0], e0[2] + tr[1], e0[3] + tr[1]], inside_box=bool(inside), start_vinf=meas(P, y)["vinf"], area=A0/np.pi/R**2))); sys.exit()
assert inside, "the drop would leave the unit box"
out = sys.argv[1]; os.makedirs(out); log = open(out + "/log", "w"); w = lambda d: print(json.dumps(d, default=float), file=log, flush=True); np.savez(out + "/s_000.npz", c1=c0, y1=y); here = os.path.dirname(os.path.abspath(__file__))
w(dict(head=dict(N=N, Nc=NC, tau=TAU, steps=NS, rho=rho, heavy=HV, mu=RM.MU, gamma=D.SGM, U=U.tolist(), center=CTR.tolist(), shape=EPS, control=KIND, lines={z: stop.line(z) for z in ("curve", "solve", "theta", "map")}, sha256={f: hashlib.sha256(open(p, "rb").read()).hexdigest() for f, p in (("mom.py", here + "/mom.py"), ("stop.py", stop.__file__))}))); w(dict(rec=dict(k=0, own=meas(P, y))))
for k in range(NS):
    D.STAGE.update(t=(k + .5)*TAU, z=None, save=""); D.RESID.clear(); stop.LOG.clear(); P, y, inf = T3.step(P, y, A0, k*TAU); np.savez(f"{out}/s_{k + 1:03d}.npz", c1=P["c"], y1=y, cm=KEEP["cm"], ym=KEEP["ym"]); w(dict(rec=dict(k=k + 1, own=meas(P, y), used=used(P, y), area=area_quad(P["c"]) - A0, move=float(np.abs(P["c"] - c0 - (k + 1)*TAU*(U[0] + 1j*U[1])).max()), bad_w=inf["bad_w"], seam=inf["seam"], its=inf["its"], q_mid=inf["q_mid"], q_end=inf["q_end"], stop={z: max(v) for z, v in stop.LOG.items() if not z.endswith("_it")}, secs=time.time() - t0)))
w(dict(done=True, secs=time.time() - t0, peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)); print("finished", out, "steps", NS, "s %.0f" % (time.time() - t0), "GB %.2f" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))

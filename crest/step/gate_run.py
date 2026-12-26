"""The quantities of the residual gate (setups/stop_tau_h4/*_gate.py) taken inside the run, from what the step has just made (spaces, points, point matrices, factorisations, images under Theta), instead of making it all again from the saved states (#757 8083821150). Sparse build only. Same definitions; the formulas are written with the saddle solver instead of a dense kernel basis, so quantities that are themselves round-off differ in their round-off.
    import version; T = version.load("sparse"); import gate_run; gate_run.install(A0)      # last; every step then returns inf["gate"]
Nothing of the step is changed: the wrappers hand on what they are given. One more point set (between the samples of Theta) goes through the band map; the maps treat each set by itself."""
import numpy as np, scipy.linalg as sl
from curve import evalz, area_quad
BLOCK = 8192
def gradmax(S, y):
    o = 0.
    for p in "LH":
        x, z = S.pts[p][:2]
        for i in range(0, len(x), BLOCK):
            _, _, *f, cols = S.evalv(p, x[i:i + BLOCK], z[i:i + BLOCK], grads=True); q = y[cols]; a, b, c, d = [(v*q).sum(1) for v in f]; m = (a*a + b*b + c*c + d*d)/2; o = max(o, float(np.sqrt((m + np.sqrt(np.maximum(m*m - (a*d - b*c)**2, 0))).max())))      # largest singular value of a 2 x 2 matrix
    return o
def kappa(P, y):
    """smallest mass norm of a field with the constraint residual of y"""
    r = P["Z"].C @ y; s = P["S"]._rho; q = s.cn*r; return float(np.sqrt(max(q @ sl.cho_solve(s.S, q), 0.)))
def strain_dual(Saddle, S, Z, r, M):
    """norm of r (already 0 on the constants) in the dual of the viscous form a(w, v) = r(v). A has the constants in its kernel: solve with A + s M and correct until the residual is gone (M: the mass with density 1 in both phases, s: the smaller viscosity; with the true density 1/1000 the light phase would almost float and the solver stops). The part C^T lam of r (the interface pressure, large) is taken off first, as in Saddle.dual, and the norm is a(w, w), not r(w): both would leave the square root of the round-off."""
    F = Saddle(S.A + M, Z.E, Z.C)
    def clean(R):
        for _ in range(3): R = R - F.C.T @ sl.cho_solve(F.S, F.C @ F._k(R[:, None])[:, 0])
        return R
    R = clean(F.q*(F.E.T @ r)); x = F._k(R[:, None])[:, 0]; full = lambda x: F.E @ (F.q*x); n = np.inf
    for _ in range(80):
        d = F._k(clean(R - F.q*(F.E.T @ (S.A @ full(x))))[:, None])[:, 0]; x = x + d; m = float(np.linalg.norm(d)/max(np.linalg.norm(x), 1e-300))
        if m < 1e-10 or m >= n and m < 1e-4: break
        n = m
    w = full(x); return float(np.sqrt(max(w @ (S.A @ w), 0.)))
def quantities(T, k, P0, y0, Pm, ym, P1, y1, A0, q, X, B0, Bm, Mm, last, W, I, Saddle):
    D, T3, RM, G = T.D, T.D.T3, T.RM, T.G; N, NC, TAU = D.N, D.NC, D.TAU; S0, Sm, S1, Zm = P0["S"], Pm["S"], P1["S"], Pm["Z"]; cp, c1 = P0["c"], P1["c"]; TH4 = TAU/N**4; o = dict(k=k); const = lambda f: {p: np.repeat(np.array(f), len(X[p][0])) for p in "LH"}
    V0, Vm = {p: B0[p] @ y0 for p in B0}, {p: Bm[p] @ ym for p in Bm}; F = Saddle(Mm, Zm.E, Zm.C); fit = lambda t: F.solve(lambda y: q.load(Bm, {p: t[p] - Bm[p] @ y for p in Bm}), Zm.Cs, np.zeros(Sm.ndof), 5)[0]
    o["grad"] = TAU/2*gradmax(Sm, fit(V0)); o["grad_y0"] = TAU/2*gradmax(S0, y0); E = np.stack([fit(const(f)) for f in ((1., 0.), (0., 1.))], 1)
    Op = RM.Op(cp); v = T3.cvec(c1); XX = np.stack([Op.dP @ v[0::2], Op.dP @ v[1::2]], 1); den = Op.sp + np.hypot(*XX.T); g = np.zeros(2*NC); dm, Km = Pm["d"], Pm["Kst"]
    for d in range(2): g[d::2] = (Op.W*(Op.Xp[:, d] + XX[:, d])/den) @ Op.dP
    nm = RM.gradA((cp + c1)/2); qf = g - nm*(dm @ g)/(nm @ dm); r = q.load(Bm, {p: V0[p] - Vm[p] for p in Bm}) - TAU/2*(Sm.A @ ym) + (TAU/2*T3.FORCE(Pm, (k - .5)*TAU) if T3.FORCE else 0.) - TAU/2*T3.SG*(Km.T @ qf); o["q"] = Sm._rho.dual(r); o["m"] = float(np.abs(E.T @ r).sum())
    own = np.where(np.arange(Sm.ndof) >= Sm.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*Sm.M; ME = own @ E; o["eta"] = strain_dual(Saddle, Sm, Zm, r - ME @ np.linalg.solve(E.T @ ME, E.T @ r), min(RM.MU.values())*Sm.M)
    o["kappa"] = [kappa(Pm, ym), kappa(P1, y1)]; lam, cc = RM.area_newton(T3.cvec(cp) + TAU*(Km @ ym), dm, A0); ds = c1 - cc; s = np.arange(0, NC, 1/16); sg, dg, zp, zpp = evalz(ds, s), evalz(ds, s, 1), evalz(c1, s, 1), evalz(c1, s, 2); L = np.abs(zp); t_ = zp/L; n_ = -1j*t_; wt = L/16; tp = zpp/L - zp*(np.conj(zp)*zpp).real/L**3; dn = (np.conj(n_)*dg + np.conj(-1j*tp)*sg).real/L; dt = (np.conj(t_)*dg + np.conj(tp)*sg).real/L; sn, stt = (np.conj(n_)*sg).real, (np.conj(t_)*sg).real; nr = lambda f: float(np.sqrt(wt @ f**2))
    o["s"] = np.sqrt(T3.SG)*nr(dn) + nr(sn); o["st"] = float(np.hypot(nr(dt), nr(stt))); o["area"] = abs(area_quad(c1) - A0); o["gap"], o["gapmax"], o["omega"] = [], [], []
    for p in "LH":
        e_ = D.signed(I[p], c1)[0]; dl = np.abs(np.roll(I[p], -1) - np.roll(I[p], 1))/2; o["gap"].append(float(np.sqrt(e_**2 @ dl))/TH4); o["gapmax"].append(float(np.abs(e_).max())/TH4); a_, b_ = q.p[p][:2]; xx = W[p]; uu = T3.vel(Sm, p, ym, (a_ + xx[0])/2, (b_ + xx[1])/2); o["omega"].append(float(np.sqrt(q.p[p][2] @ ((xx[0] - a_ - TAU*uu[0])**2 + (xx[1] - b_ - TAU*uu[1])**2))))
    H1, res = last; o["qend"] = H1.dual(res(y1)); a, b = evalz(c1, np.arange(0, NC, 1/64), 1), evalz(c1, np.arange(0, NC, 1/64), 2); o["W_kappa"] = float(T3.THETA*np.abs((np.conj(a)*b).imag/np.abs(a)**3).max()); rr = np.abs(a)*N; o["ratio"] = [float(rr.min()), float(rr.max())]; return o
def install(A0=None):
    import sys, r3t as T, theta; D, T3, RM, G = T.D, T.D.T3, T.RM, T.G
    if "a4" not in sys.modules: raise RuntimeError("gate_run needs the sparse build (version.load('sparse'))")
    if getattr(T3.step, "gate", False): raise RuntimeError("gate_run is already installed")
    from saddle_lu import Saddle
    K = {}; inner, points, flow, bmat, solve, space, fit, gram = T3.step, G.points, T3.flow, G.bmat, G.solve, RM.space, theta.fit, G.Pts.gram; on = lambda: "P0" in K
    def points_(*a, **k): r = points(*a, **k); on() and K["points"].append(r); return r
    def flow_(S, ph, y, x, z, tau): r = flow(S, ph, y, x, z, tau); on() and K["flow"].append((S, ph, len(x), r)); return r
    def bmat_(S, ph, x, y): r = bmat(S, ph, x, y); on() and K["bmat"].setdefault((id(S), ph), r[0]); return r
    def solve_(Gm, Z, res, y, n=4): r = solve(Gm, Z, res, y, n); on() and K.update(last=(Gm, res), ym=K.get("y"), y=r[0]); return r
    def space_(c, *a, **k): r = space(c, *a, **k); on() and K["space"].append(r); return r
    def gram_(s, B): r = gram(s, B); on() and K["gram"].append((s, r.M)); return r
    def fit_(z, c, W, pts, *a, **k):
        if not on(): return fit(z, c, W, pts, *a, **k)
        p = "LH"[len(K["between"])]; Pm, ym = K["space"][0], K["y"]; m = T3.NTH; zz = evalz(K["P0"]["c"], (np.arange(4*m) + .37)*D.NC/(4*m)); Y = flow(Pm["S"], p, ym, zz.real, zz.imag, D.TAU); out, rec = fit(z, c, W, [*pts, Y[0] + 1j*Y[1]], *a, **k); K["between"][p] = out[-1]; return out[:-1], rec
    def step(P0, y0, A, tn):
        K.update(P0=P0, points=[], flow=[], bmat={}, space=[], gram=[], between={}, y=None)
        try:
            P1, y1, inf = inner(P0, y0, A, tn); q = K["gram"][0][0]; Pm = K["space"][0]; assert K["space"][1] is P1 and len(K["gram"]) == 2 and K["y"] is y1; n = {p: len(q.p[p][0]) for p in "LH"}; pick = lambda S, p: next(r for s, h, m, r in K["flow"] if s is S and h == p and m == n[p])
            X = {p: pick(P0["S"], p)[:2] for p in "LH"}; W = {p: pick(Pm["S"], p)[:2] for p in "LH"}; B0, Bm = [{p: K["bmat"][id(P["S"]), p] for p in "LH"} for P in (P0, Pm)]
            inf["gate"] = quantities(T, round(tn/D.TAU) + 1, P0, y0, Pm, K["ym"], P1, y1, A, q, X, B0, Bm, K["gram"][0][1], K["last"], W, K["between"], Saddle)
        finally: K.clear()
        return P1, y1, inf
    step.gate = True; G.points, T3.flow, G.bmat, G.solve, RM.space, theta.fit, G.Pts.gram, T3.step = points_, flow_, bmat_, solve_, space_, fit_, gram_, step

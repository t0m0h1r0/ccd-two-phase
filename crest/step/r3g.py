"""R3-g (D 7957649195, B 7957669186): one (ii-M) step with transport; density ratio r (rho_L = 1 inside, rho_H = r), viscosity ratio RV, sigma = 1, force
f = grad q, q = Q sin(2 pi x + 0.3), Q = rho_H a0/(2 pi). Exact: u = U for all t, the shape translates.
Map = translation by the scheme's own mean velocity (y0 for the half step, y_m for the full step); the transport by u - mean(u) and the interface fit
Theta are NOT applied (exact for g1; neglected part recorded as e_n = max |c1 - (c0 + tau mean)|/R). Quadrature (D section 3, X = Y for a translation): points of
the OLD configuration, old phase labels (rho is an image), split at the grid lines and at the inverse images of the mid/new grid lines.
Mid: rho<y_m - y0, v> + (tau/2) a(y_m, v) = -(tau/2) sigma (...) + (tau/2) <f_m, v>. End: y1 = argmin sum w rho |B1(Phi x) a - (2 B_m(Phi1 x) y_m - B_0(x) y0)|^2.
Double precision; both solves are corrected with residuals evaluated on the points. Env: N NC RV RHO QF(a0) M CASES SWAP."""
import os, sys, json, time, numpy as np, scipy.sparse as sps, scipy.linalg as sl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r3fast; r3fast.install()
import r2move as RM, r2space as R
from curve import evalz, area_quad
from r2step import cvec, cfrom
from t4 import pphi
N, NC, M = RM.N, RM.NC, RM.M_; RHO = float(os.environ.get("RHO", 1e3)); A0F = float(os.environ.get("QF", 0.0)); SWAP = int(os.environ.get("SWAP", 0)); Q0 = float(os.environ.get("Q0", 0.0))
rho = {"L": 1.0, "H": RHO} if not SWAP else {"L": RHO, "H": 1.0}; RHX = max(rho.values()); U = np.array([2, 1])/np.sqrt(5); H = 1.0/N; T = 2.5*H; TAU = T/M; R0 = 0.25; SIG = 1.0; TP = 2*np.pi
FCURVE = int(os.environ.get("FCURVE", 0))
if int(os.environ.get("NONORMAL", 0)): R.rows_for_kernel = lambda C, Nc: C[Nc:]          # positive control (E 7957693278)
def force(S):
    """int grad q . v over both phases: volume quadrature, or the curve form oint q v.n (g3)."""
    if not FCURVE: return own_load(S, lambda ph, x, y: (fq(x), 0*x))
    sg = 1.0 if float((S.wsig*(S.Xc*S.Nv).sum(1)).sum()) > 0 else -1.0; b = S.wsig*qv(S.Xc[:, 0])*sg; return S.curve_vel_matrix("L", "N").T @ b - S.curve_vel_matrix("H", "N").T @ b
def fq(x): return RHX*A0F*np.cos(TP*x + 0.3)                                # grad q = (fq, 0)
def qv(x): return RHX*A0F/TP*np.sin(TP*x + 0.3) + Q0
def ev(S, ph, x, y):
    """Space.evalv, tolerant: a node without a dof gives value 0 (rounding slivers); returns the mask of such points."""
    n = S.N; i, k, Sx, Sy = R.local(x, y, n, 1); lut = S.lut[ph]; nd = len(S.nodes[ph]); o = S.off[ph]; cols = np.empty((len(x), 38), int)
    for a in range(6):
        for b in range(6): cols[:, 6*a + b] = lut[(i + a - 2) % n, (k + b - 2) % n]
    bad = cols[:, :36] < 0; t = lambda P, Q: (P[:, :, None]*Q[:, None, :]).reshape(len(x), 36); u, v = t(Sx[0], Sy[1]), -t(Sx[1], Sy[0]); u[bad] = 0; v[bad] = 0; cols[:, :36] = np.where(bad, 0, cols[:, :36]) + o
    e = 1.0 if ph == "H" else 0.0; cols[:, 36:] = [o + nd, o + nd + 1] if ph == "H" else 0; z = np.zeros((len(x), 1)); return np.hstack([u, z + e, z]), np.hstack([v, z, z + e]), cols, bad.any(1)
def bmat(S, ph, x, y):
    u, v, cols, bad = ev(S, ph, x, y); ip = np.arange(0, cols.size + 1, 38); f = lambda q: sps.csr_matrix((q.ravel(), cols.ravel(), ip), shape=(len(x), S.ndof)); return sps.vstack([f(u), f(v)]).tocsr(), bad
def lines(shifts, d):
    g = np.unique(np.concatenate([(np.arange(N)*H - s[d]) % 1.0 for s in shifts])); g = g[np.r_[True, np.diff(g) > 1e-13]]; g = g[g > 1e-13]; return np.r_[0.0, g[g < 1 - 1e-13], 1.0]
def points(c, shifts, ng=6, ngc=16):
    """points of the two phases of curve c, split at the lines k h - s for every shift s (exact for products of the translated piecewise polynomials)."""
    cv = R.Curve(c, N); xb, yb = lines(shifts, 0), lines(shifts, 1); sg = [float(j) for j in range(len(c))]
    for comp, mono, br in (("real", cv.mono, xb), ("imag", cv.monoy, yb)):
        for j, a, b, va, vb in mono:
            lo, hi = min(va, vb), max(va, vb); q = getattr(cv.polys[j], comp); sg += [j + r3fast.roots(q, a, b, g) for g in br[(br > lo) & (br < hi)]]
    sg = np.unique(sg); sg = sg[np.r_[True, np.diff(sg) > 1e-14]]; zc = evalz(c, sg); ox = np.r_[zc.real, cv.xext]; oy = np.r_[zc.imag, cv.yext]; cut = {}
    for a, b in zip(sg, np.r_[sg[1:], sg[0] + len(c)]):
        s = (a + (b - a)*np.linspace(0, 1, 9)) % len(c); z = evalz(c, s); p = evalz(c, s, 1); key = (int(np.searchsorted(xb, z[4].real) - 1), int(np.searchsorted(yb, z[4].imag) - 1)); m = cut.get(key, (np.inf, np.inf)); cut[key] = (min(m[0], np.abs(p.real).min()), min(m[1], np.abs(p.imag).min()))
    g, w = R.gauss(ng); P = {"L": [], "H": []}
    for i in range(len(xb) - 1):
        cc = cv.ycross_in(xb[i], xb[i + 1]); hx = xb[i + 1] - xb[i]
        for k in range(len(yb) - 1):
            if (i, k) in cut: continue
            hy = yb[k + 1] - yb[k]; X, Y = np.meshgrid(xb[i] + hx*g, yb[k] + hy*g, indexing="ij"); P["L" if (cc < 0.5*(yb[k] + yb[k + 1])).sum() % 2 else "H"].append((X.ravel(), Y.ravel(), (hx*hy*w[:, None]*w[None, :]).ravel()))
    gc, wc = R.gauss(ngc)
    for (i, k), (mx, my) in cut.items():
        hz = mx < my; o0, o1, i0, i1, ob, al = (yb[k], yb[k + 1], xb[i], xb[i + 1], oy, "x") if hz else (xb[i], xb[i + 1], yb[k], yb[k + 1], ox, "y"); br = np.unique(np.r_[o0, ob[(ob > o0) & (ob < o1)], o1])
        for a, b in zip(br[:-1], br[1:]):
            if b - a < 1e-15: continue
            for q, ww in zip(gc, wc):
                o = a + (b - a)*q; cs = cv.cross(al, o); below = int((cs <= i0).sum()); ib = np.r_[i0, cs[(cs > i0) & (cs < i1)], i1]
                for t, (ia, ie) in enumerate(zip(ib[:-1], ib[1:])):
                    if ie > ia: inn = ia + (ie - ia)*gc; P["L" if (below + t) % 2 else "H"].append((inn, np.full(ngc, o), ww*(b - a)*(ie - ia)*wc) if hz else (np.full(ngc, o), inn, ww*(b - a)*(ie - ia)*wc))
    return {ph: tuple(np.concatenate([p[j] for p in P[ph]]) for j in range(3)) for ph in P}
class Pts:
    def __init__(s, c, shifts): s.p = points(c, shifts); s.w = {ph: np.tile(s.p[ph][2], 2) for ph in s.p}; s.bad = 0.0
    def B(s, S, sh):
        o = {}
        for ph, (x, y, w) in s.p.items(): o[ph], bad = bmat(S, ph, x + sh[0], y + sh[1]); s.bad = max(s.bad, float(w[bad].sum()))
        return o
    def gram(s, B): return sum(rho[ph]*(B[ph].T @ sps.diags(s.w[ph]) @ B[ph]) for ph in B)
    def load(s, B, t): return sum(rho[ph]*(B[ph].T @ (s.w[ph]*t[ph])) for ph in B)
def own_load(S, fun):
    m = np.zeros(S.ndof)
    for ph in ("L", "H"): x, y, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, y); f = fun(ph, x, y); np.add.at(m, cols, (u*f[0][:, None] + v*f[1][:, None])*w[:, None])
    return m
def mean(S, y):
    m = np.zeros(2)
    for ph in ("L", "H"): x, yy, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, yy); m += [w @ (u*y[cols]).sum(1), w @ (v*y[cols]).sum(1)]
    return m
def solve(G, Z, res, y, n=4):
    """correct y in span(Z) with residuals res(y) evaluated on the points; G = the reduced matrix."""
    d = 1/np.sqrt(np.diag(G)); lu = sl.lu_factor(d[:, None]*G*d[None, :]); h = []
    for _ in range(n): dy = d*sl.lu_solve(lu, d*(Z.T @ res(y))); y = y + Z @ dy; h.append(float(np.abs(Z @ dy).max()/max(np.abs(y).max(), 1e-300)))
    return y, h
def mult(P, g):
    """multipliers from the full residual g = -C^T lam (least squares on the extended columns), and D's watch m_Lambda."""
    if int(os.environ.get("NONORMAL", 0)): return {}                          # no normal multipliers in the positive control
    S = P["S"]; Ck = R.rows_for_kernel(S.C, NC); Et = S.E.T; s = np.linalg.norm(Ck, axis=1); Mr = np.sqrt(np.diag(Et @ S.M @ S.E)); lam, *_ = np.linalg.lstsq((Et @ (Ck/s[:, None]).T)/Mr[:, None], -(Et @ g)/Mr, rcond=None); lam = np.insert(lam/s, NC - 1, 0.0); o = {}
    w = S.wsig*np.hypot(*S.Xp.T)
    for nm, l, dl in (("N", lam[:NC], 0.5), ("T", lam[NC:], 0.0)):
        f = np.stack([pphi(S.sig - m - dl, NC) for m in range(NC)], 0).T @ l; f2 = np.stack([pphi((S.sig - dl)/2 - m, NC//2) for m in range(NC//2)], 0).T if NC//2 >= 6 else np.ones((len(w), 1)); a, *_ = np.linalg.lstsq(f2*np.sqrt(w)[:, None], f*np.sqrt(w), rcond=None)
        n = np.sqrt(w @ f**2); o["norm_" + nm] = float(n); o["watch_" + nm] = float(RHX/min(rho.values())*np.sqrt(w @ (f - f2 @ a)**2)/max(n, 1e-300)); o["mean_" + nm] = float(w @ f/w.sum()); o["spread_" + nm] = float(np.abs(f - w @ f/w.sum()).max())
    return o
def step(P0, y0, A0, tau=None):
    tau = TAU if tau is None else tau; c0 = P0["c"]; S0 = P0["S"]; u0 = mean(S0, y0); s1 = tau/2*u0; Pm = RM.space(cfrom(cvec(c0) + tau/2*(P0["Kst"] @ y0))); Zm, Sm = Pm["Z"], Pm["S"]
    F = tau/2*force(Sm) if A0F else np.zeros(Sm.ndof); q = Pts(c0, [(0, 0), s1]); Bm, B0 = q.B(Sm, s1), q.B(S0, (0, 0)); t0 = {ph: B0[ph] @ y0 for ph in B0}; Mm = q.gram(Bm).toarray(); G = Zm.T @ (Mm + tau/2*Sm.A) @ Zm
    Km = Pm["Kst"]; dm = Pm["d"]; ym = np.zeros(Sm.ndof); c1 = cfrom(cvec(c0) + tau*(P0["Kst"] @ y0)); its = 0
    lin = lambda y: q.load(Bm, {ph: t0[ph] - Bm[ph] @ y for ph in Bm}) - tau/2*(Sm.A @ y) + F
    for its in range(1, 31):
        g = RM.gbar(c0, c1); nm = RM.gradA(0.5*(c0 + c1)); st = -(tau/2)*SIG*(Km.T @ (g - nm*(dm @ g)/(nm @ dm))); ym, hm = solve(G, Zm, lambda y: lin(y) + st, ym, 4 if its == 1 else 2); lam, c1n = RM.area_newton(cvec(c0) + tau*(Km @ ym), dm, A0); dc = float(np.abs(c1n - c1).max())/R0; c1 = c1n
        if dc <= 1e-13: break
    um = mean(Sm, ym); s2 = tau*um; P1 = RM.space(c1); S1, Z1 = P1["S"], P1["Z"]; q3 = Pts(c0, [(0, 0), s1, s2]); B1 = q3.B(S1, s2); Bm3, B03 = q3.B(Sm, s1), q3.B(S0, (0, 0)); tg = {ph: 2*(Bm3[ph] @ ym) - B03[ph] @ y0 for ph in B1}
    M1 = q3.gram(B1).toarray(); y1, h1 = solve(Z1.T @ M1 @ Z1, Z1, lambda y: q3.load(B1, {ph: tg[ph] - B1[ph] @ y for ph in B1}), np.zeros(S1.ndof), 5)
    en = float(np.abs(c1 - (c0 + tau*(um[0] + 1j*um[1]))).max())/R0; full = -(lin(ym) + st)*2/tau
    return P1, y1, ym, Pm, dict(jump_rel=float(SIG*(dm @ g)/(nm @ dm)/(SIG/R0) - 1), its=its, dc=dc, corr_mid=hm[-1], corr_end=h1[-1], lam=float(lam), e_n=en, bad_w=max(q.bad, q3.bad), npts=sum(len(v[2]) for v in q3.p.values()), rows=[p["k"]["rows"] for p in (Pm, P1)], smin=[p["k"]["smin_rel"] for p in (Pm, P1)], mult=mult(Pm, -full))
def meas(P, y, t, c00):
    S = P["S"]; o = {}; mom = np.zeros(2); ke = 0.0
    for ph in ("L", "H"):
        x, yy, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, yy); a, b = (u*y[cols]).sum(1), (v*y[cols]).sum(1); o["e_" + ph] = float(np.sqrt(w @ ((a - U[0])**2 + (b - U[1])**2))); o["mean_" + ph] = [float(w @ a/w.sum() - U[0]), float(w @ b/w.sum() - U[1])]; o["mass_" + ph] = float(w.sum()); mom += rho[ph]*np.array([w @ a, w @ b]); ke += rho[ph]*float(w @ (a*a + b*b))/2
    o.update(sat=float((np.abs(S.C @ y)/(np.abs(S.C) @ np.abs(y))).max()), mom=mom.tolist(), E=ke + SIG*RM.Wlen(P["c"]), shape=float(np.abs(P["c"] - (c00 + t*(U[0] + 1j*U[1]))).max())/R0, area=area_quad(P["c"]), aL=o["e_L"]/(t*float(np.sqrt(S.pts["L"][2] @ fq(S.pts["L"][0])**2))/RHX) if t and A0F else None   # E 7957693278: t |grad q|_{L2(L)}/rho_H
   ); return o
def main(nst=None):
    t0 = time.time(); c0 = RM.make_c(NC, (0.31, 0.17), N); P = RM.space(c0); y = P["Z"] @ RM.project_U_coef(P, U); A0 = area_quad(c0); print(json.dumps(dict(head=dict(N=N, Nc=NC, M=M, rho=rho, RV=RM.RV, a0=A0F, tau=TAU, T=T, Q0=Q0)), default=float), flush=True); print(json.dumps(dict(rec=dict(k=0, **meas(P, y, 0.0, c0))), default=float), flush=True)
    for k in range(nst or M):
        P, y, ym, Pm, inf = step(P, y, A0); print(json.dumps(dict(rec=dict(k=k + 1, **meas(P, y, (k + 1)*TAU, c0), **inf, secs=time.time() - t0)), default=float), flush=True)
    print(json.dumps(dict(done=True)), flush=True)
def g45():
    """(g4)(g5): one projection of grad q/rho at the initial configuration with this tool's space, against gradproj (sparse, constraint form)."""
    import gradproj as G
    c0 = RM.make_c(NC, (0.31, 0.17), N); P = RM.space(c0); S, Z = P["S"], P["Z"]; out = {}; one = lambda x: np.cos(TP*x + 0.3); G.dq = lambda x, y: (one(x), 0*x); G.q_ = lambda x, y: np.sin(TP*x + 0.3)/TP; SS, PP, _ = G.setup(N, NC, (0.31, 0.17)); nq = float(np.sqrt(S.pts["L"][2] @ one(S.pts["L"][0])**2))
    pt = Pts(c0, [(0, 0)]); B = pt.B(S, (0, 0)); b = own_load(S, lambda ph, x, y: (one(x), 0*x)); hL = np.arange(S.ndof) < S.off["H"]
    for r in (1.0, 1e3):
        rho.update(L=1.0, H=r); Mr = pt.gram(B).toarray(); y, _ = solve(Z.T @ Mr @ Z, Z, lambda y: b - Mr @ y, np.zeros(S.ndof), 5); yl = np.where(hL, y, 0); a = float(np.sqrt(yl @ (S.M @ yl)))*r/nq; g = G.eL_of(PP, r); out[f"{r:g}"] = dict(eL=a, gradproj=g, rel=abs(a/g - 1))
    yL = PP["L"]["sol"](PP["L"]["g"]); out["ratio_1000"] = abs(out["1000"]["eL"]/out["1"]["eL"]/1000 - 1); out["ok"] = bool(max(out["1"]["rel"], out["1000"]["rel"]) <= 1e-6 and out["ratio_1000"] <= 1e-6); print(json.dumps(out), flush=True)
if __name__ == "__main__" and "--g45" in sys.argv: g45()
elif __name__ == "__main__": main(int(os.environ.get("NST", 0)) or None)

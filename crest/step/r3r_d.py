"""R3-r (D 7957649195, C 7957817319 for the values): rotating circular drop, full transport with point-wise implicit midpoint maps per phase.
L = 1, R = 0.25, rho (in, out) = (1, RHO), mu = (1, RV), q^2 = 0.5 R^2, T = 0.069 R^2, W = 1/T, w0 = W plateau. Reference: C's Radial.
Step: Phi1 = midpoint flow (tau/2) of w[y0]; mid solve on Gamma(c0 + tau/2 K* y0) with rho and phases of the OLD points; Phi = midpoint flow (tau) of w[y_m];
end: X form, y1 = argmin sum w rho |B1(Phi x) a - (2 B_m(Phi1 x) y_m - B_0(x) y0)|^2. Quadrature: old cells only (not split at the curved inverse images):
the seam number lam_max/min(M1 at the carried points, M1 on S1's own points) - 1 is recorded each step. Theta is NOT applied: e_n = max distance of Phi(Gamma0) to [Note 2026-12-26 (K16): written for the R3-r runs. The base scheme run today (theoremA setups) applies Theta; its settings are in docs/notes/190_crest_scheme_definition.md.]
Gamma(c1) / R is recorded per phase. Env: N NC M RHO RV SG NGQ NST."""
import os, sys, json, time, numpy as np, scipy.linalg as sl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r3g as G, ref_c
RM, R = G.RM, G.R; from curve import evalz, area_quad
from r2step import cvec, cfrom
N, NC, M = RM.N, RM.NC, RM.M_; RHO, RV = G.RHO, RM.RV; SG = float(os.environ.get("SG", 1e3)); NGQ = int(os.environ.get("NGQ", 8)); a = 0.25; T = 0.069*a*a; W = 1/T; TAU = T/M; CTR = np.array([0.5 + 0.31/N, 0.5 + 0.17/N])
MUL = float(os.environ.get("MUL", 1.0)); RM.MU = {"L": MUL, "H": MUL*RV}; rho = {"L": 1.0, "H": RHO}; G.rho = rho; G.RHX = RHO; _b = ref_c.plateau(a, 0.5*a*a); REF = ref_c.Radial(a, 2*a, (1.0, RHO), (MUL, MUL*RV), lambda r: W*_b(r), p=96)
def uref(x, y, t): d = np.c_[x, y] - CTR; w = REF.w(np.hypot(*d.T), t); return -w*d[:, 1], w*d[:, 0]
def vel(S, ph, y, x, z):
    u, v, cols, bad = G.ev(S, ph, x, z); return (u*y[cols]).sum(1), (v*y[cols]).sum(1), bad
def flow(S, ph, y, x, z, tau):
    """implicit midpoint X = x + tau w((x + X)/2) point by point; returns X, Z, last change, iterations, weight mask of points outside the dofs."""
    X, Z = x.copy(), z.copy(); ch = np.inf
    for it in range(60):
        u, v, bad = vel(S, ph, y, (x + X)/2, (z + Z)/2); Xn, Zn = x + tau*u, z + tau*v; ch = max(np.abs(Xn - X).max(), np.abs(Zn - Z).max()); X, Z = Xn, Zn
        if ch < 2e-16*4: break
    return X, Z, float(ch), it + 1, bad
def dist(P, c):
    z = P[0] + 1j*P[1]; sg = np.arange(0, len(c), 1/64); zc = evalz(c, sg); s = sg[np.abs(z[:, None] - zc[None, :]).argmin(1)]
    for _ in range(12): d = evalz(c, s) - z; p = evalz(c, s, 1); pp = evalz(c, s, 2); s = s - np.clip((np.conj(d)*p).real/(np.abs(p)**2 + (np.conj(d)*pp).real), -.05, .05)
    return float(np.abs(evalz(c, s) - z).max())/a
LEAK = None; FORCE = None; THETA = None                                                      # hooks of r3m.py: load vector at the mid configuration/time; band width of Theta
CARRIED = {}; NTH = int(os.environ.get('NTH', 1024))
def fit_theta(Sm, ph, ym, c0, c1, tau, X, Z):
    import theta; g = evalz(c0, np.arange(NTH)*NC/NTH); gx, gz = flow(Sm, ph, ym, g.real, g.imag, tau)[:2]; (P,), rec = theta.fit(gx + 1j*gz, c1, THETA, [X + 1j*Z]); return P.real, P.imag, rec
def step(P0, y0, A0, tn):
    tau = TAU; c0 = P0["c"]; S0 = P0["S"]; Pm = RM.space(cfrom(cvec(c0) + tau/2*(P0["Kst"] @ y0))); Zm, Sm = Pm["Z"], Pm["S"]; q = G.Pts.__new__(G.Pts); q.p = G.points(c0, [(0, 0)], NGQ); q.w = {ph: np.tile(q.p[ph][2], 2) for ph in q.p}; q.bad = 0.0; Bm, B0, info = {}, {}, {}; it1 = r1 = bw = 0
    for ph, (x, z, w) in q.p.items():
        X, Z, ch, it, bad = flow(S0, ph, y0, x, z, tau/2); it1, r1 = max(it1, it), max(r1, ch); B0[ph], _ = G.bmat(S0, ph, x, z); Bm[ph], b2 = G.bmat(Sm, ph, X, Z); bw = max(bw, float(w[bad | b2].sum()))
    F = tau/2*FORCE(Pm, tn + tau/2) if FORCE else np.zeros(Sm.ndof); th = {}
    t0 = {ph: B0[ph] @ y0 for ph in B0}; Mm = q.gram(Bm).toarray(); Gm = Zm.T @ (Mm + tau/2*Sm.A) @ Zm; lin = lambda y: q.load(Bm, {ph: t0[ph] - Bm[ph] @ y for ph in Bm}) - tau/2*(Sm.A @ y) + F
    Km, dm = Pm["Kst"], Pm["d"]; ym, hm = G.solve(Gm, Zm, lin, np.zeros(Sm.ndof), 5); its = 0; dc = 0.0; gain = 0.0
    if SG == 0: lam, c1 = RM.area_newton(cvec(c0) + tau*(Km @ ym), dm, A0)
    else:                                                                    # Newton on c1 (2 Nc unknowns). The former fixed point multiplied errors by `gain` per iteration (> 1: diverges)
        o0 = RM.Op(c0); resp = Zm @ np.linalg.solve(Gm, (Km @ Zm).T); Lc = tau*(Km @ resp)*(tau/2)*SG; base = cvec(c0) + tau*(Km @ ym)
        def qf(v):
            X = np.stack([o0.dP @ v[0::2], o0.dP @ v[1::2]], 1); den = o0.sp + np.hypot(*X.T); g = np.zeros(2*NC)
            for d in range(2): g[d::2] = (o0.W*(o0.Xp[:, d] + X[:, d])/den) @ o0.dP
            nm = RM.gradA(cfrom((cvec(c0) + v)/2)); return g - nm*(dm @ g)/(nm @ dm)
        phi = lambda v: cvec(RM.area_newton(base - Lc @ qf(v), dm, A0)[1]); v = cvec(RM.area_newton(base, dm, A0)[1]); eps = 1e-6*a
        for its in range(1, 21):
            F0 = v - phi(v); dc = float(np.abs(F0).max())/a
            if dc <= 1e-13: break
            if its in (1, 3, 6): Jm = np.eye(2*NC) - np.stack([(phi(v + eps*e) - phi(v - eps*e))/(2*eps) for e in np.eye(2*NC)], 1); gain = float(np.abs(np.linalg.eigvals(np.eye(2*NC) - Jm)).max())
            v = v - np.linalg.solve(Jm, F0)
        st = -(tau/2)*SG*(Km.T @ qf(v)); ym, hm = G.solve(Gm, Zm, lambda y: lin(y) + st, ym - resp @ ((tau/2)*SG*qf(v)), 3); lam, c1 = RM.area_newton(cvec(c0) + tau*(Km @ ym), dm, A0); dc = float(np.abs(cvec(c1) - v).max())/a
    st = np.zeros(Sm.ndof) if SG == 0 else st
    P1 = RM.space(c1); S1, Z1 = P1["S"], P1["Z"]; B1, tg = {}, {}; it2 = r2 = 0; en = {}; gc = evalz(c0, np.arange(0, NC, 1/16))
    for ph, (x, z, w) in q.p.items():
        X, Z, ch, it, bad = flow(Sm, ph, ym, x, z, tau); X, Z, th[ph] = fit_theta(Sm, ph, ym, c0, c1, tau, X, Z) if THETA else (X, Z, None); it2, r2 = max(it2, it), max(r2, ch); CARRIED[ph] = (X, Z); B1[ph], b2 = G.bmat(S1, ph, X, Z); bw = max(bw, float(w[bad | b2].sum())); tg[ph] = 2*(Bm[ph] @ ym) - t0[ph]; en[ph] = dist(flow(Sm, ph, ym, gc.real, gc.imag, tau)[:2], c1)
    M1 = q.gram(B1).toarray(); H1 = Z1.T @ M1 @ Z1; y1, h1 = G.solve(H1, Z1, lambda y: q.load(B1, {ph: tg[ph] - B1[ph] @ y for ph in B1}), np.zeros(S1.ndof), 5)
    h0 = np.arange(S1.ndof) >= S1.off["H"]; own = Z1.T @ (np.where(h0, rho["H"], rho["L"])[:, None]*S1.M) @ Z1; ev = sl.eigh(H1, own, eigvals_only=True); En = lambda B, y: sum(rho[ph]*float(q.w[ph] @ (B[ph] @ y)**2) for ph in B)/2
    x, z, w = Sm.pts["L"]; um, vm, _ = vel(Sm, "L", ym, x, z); ua, va = uref(x, z, tn + tau/2); w2 = q.w["L"]; xL, zL, _ = q.p["L"]; Xf, Zf = CARRIED["L"]     # B 7959112058 (1): stage value at the mid time; half jump at the carried points
    rj = np.concatenate(uref(Xf, Zf, tn + tau)) - np.concatenate(uref(xL, zL, tn)); dj = B1["L"] @ y1 - t0["L"]
    so = dict(s_n=float(np.sqrt(w @ ((um - ua)**2 + (vm - va)**2))), s_ref=float(np.sqrt(w @ (ua**2 + va**2))), o_n=float(np.sqrt(w2 @ dj**2)/2), o_ref=float(np.sqrt(w2 @ rj**2)/2), o_dev=float(np.sqrt(w2 @ (dj - rj)**2)/2))
    lk = LEAK(Pm, ym, c0, c1, tau) if LEAK else {}; ls = SG*(RM.Wlen(c1) - RM.Wlen(c0))
    return P1, y1, dict(**so, **lk, dsurf=float(ls), gain=gain, theta=th, work=float(2*(F @ ym)), its=its, dc=dc, map_its=[it1, it2], map_res=[r1, r2], bad_w=bw, corr=[hm[-1], h1[-1]], lam=float(lam), e_n=en, seam=[float(ev[0] - 1), float(ev[-1] - 1)], npts=sum(len(v[2]) for v in q.p.values()), rows=[p["k"]["rows"] for p in (Pm, P1)], smin=P1["k"]["smin_rel"],
        E_step=dict(before=En(B0, y0), after=En(B1, y1), visc=float(tau*(ym @ (Sm.A @ ym)))), mult=G.mult(Pm, (lin(ym) + st)*2/tau))
def split(P, y, t):
    """E 7959836220: d = u_h - Pi u_ref (added by the steps) and e_proj = Pi u_ref - u_ref, Pi = rho-orthogonal projection on the current constrained space."""
    S, Z = P["S"], P["Z"]; B, U, w = {}, {}, {}
    for ph in ("L", "H"): x, z, ww = S.pts[ph]; B[ph] = G.bmat(S, ph, x, z)[0]; U[ph] = np.concatenate(uref(x, z, t)); w[ph] = np.tile(ww, 2)
    g = Z.T @ sum(rho[ph]*(B[ph].T @ (w[ph][:, None]*(B[ph] @ Z))) for ph in B); p, _ = G.solve(g, Z, lambda q: sum(rho[ph]*(B[ph].T @ (w[ph]*(U[ph] - B[ph] @ q))) for ph in B), np.zeros(S.ndof), 5); o = {}; tot = np.zeros(3)
    for ph in B: d, e, u = B[ph] @ (y - p), B[ph] @ p - U[ph], U[ph]; n = np.sqrt(w[ph] @ u**2); o["d_" + ph] = float(np.sqrt(w[ph] @ d**2)/n); o["proj_" + ph] = float(np.sqrt(w[ph] @ e**2)/n); d15 = B[ph] @ (y - 1.5*p); o["d15_" + ph] = float(np.sqrt(w[ph] @ d15**2)/n); tot += rho[ph]*np.array([w[ph] @ (d + e)**2, w[ph] @ d**2, w[ph] @ e**2])
    o["orth"] = float(abs(tot[0] - tot[1] - tot[2])/tot[0]); return o
def meas(P, y, t):
    S = P["S"]; o = {}; am = 0.0; E = 0.0; mom = np.zeros(2); s = [0, 0]; cut = np.array([i*N + k for i, k in S.cut])
    for ph in ("L", "H"):
        x, z, w = S.pts[ph]; u, v, _ = vel(S, ph, y, x, z); a1, b1 = uref(x, z, t); d2, n2 = (u - a1)**2 + (v - b1)**2, a1**2 + b1**2; c = np.isin(np.floor(x*N).astype(int)*N + np.floor(z*N).astype(int), cut); o["e_" + ph] = float(np.sqrt(w @ d2/(w @ n2))); o["e_cut_" + ph] = float(np.sqrt((w*c) @ d2/((w*c) @ n2))); s[0] += rho[ph]*(w @ d2); s[1] += rho[ph]*(w @ n2)
        E += rho[ph]*float(w @ (u*u + v*v))/2; am += rho[ph]*float(w @ ((x - CTR[0])*v - (z - CTR[1])*u)); mom += rho[ph]*np.array([w @ u, w @ v])
    zc = evalz(P["c"], np.arange(0, NC, 1/32)) - (CTR[0] + 1j*CTR[1]); o.update(e_rho=float(np.sqrt(s[0]/s[1])), radius=float(np.abs(np.abs(zc) - a).max())/a, E=E, E_ref=REF.energy(t), ang=am, mom=mom.tolist(), area=area_quad(P["c"]), sat=float((np.abs(S.C @ y)/(np.abs(S.C) @ np.abs(y))).max())); return o
def main():
    global THETA; THETA = 0.08 if int(os.environ.get('TH', 0)) else None
    t0 = time.time(); c0 = RM.make_c(NC, (0.31, 0.17), N); P = RM.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {ph: np.concatenate(uref(q.p[ph][0], q.p[ph][1], 0.0)) for ph in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {ph: tg[ph] - B[ph] @ y for ph in B}), np.zeros(S.ndof), 5)
    A0 = area_quad(c0); print(json.dumps(dict(head=dict(N=N, Nc=NC, M=M, rho=rho, mu=RM.MU, SG=SG, NGQ=NGQ, TH=THETA, T=T, W=W))), flush=True); print(json.dumps(dict(rec=dict(k=0, **meas(P, y, 0.0), **split(P, y, 0.0))), default=float), flush=True)
    for k in range(int(os.environ.get("NST", 0)) or M): P, y, inf = step(P, y, A0, k*TAU); print(json.dumps(dict(rec=dict(k=k + 1, **meas(P, y, (k + 1)*TAU), **split(P, y, (k + 1)*TAU), **inf, secs=time.time() - t0)), default=float), flush=True)
    np.savez(f"r3rf_{N}_{NC}_m{M}_r{RHO:g}_th{int(bool(THETA))}.npz", y=y, c=P["c"]); print(json.dumps(dict(done=True)), flush=True)
if __name__ == "__main__": main()

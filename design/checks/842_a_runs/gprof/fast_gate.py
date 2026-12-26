"""gate quantities of the theorem-A runs from the saved states (E 8019521105; terms of R, 187 5.1), written to DIR/gate.jsonl, one line per step; the terminal gets only 'written'. ta_gate.py DIR [k ...]
grad: (tau/2) max |grad P_m y_n| at the points of the stage space, both phases (P_m with the carried points). gap: |g|_L2 and max |g| of the image curve against the new curve BETWEEN the Theta samples (4 points per sample, offset .37), per phase, over tau h^4.
eta: stage residual with the forces of the FINAL curve c_{n+1}: dual norm in the viscous form (uniform translation removed), m: its two translation components, q: its dual norm in the mass. qend: |q'| of the final projection. kappa: smallest mass norm of a field with the constraint residual (stage, end). s, st: residual of the curve equation (area correction included): sqrt(gamma)|d_s(sigma.n)| + |sigma.n| and H1 of sigma.t."""
import sys, os, json, numpy as np, scipy.linalg as sl; D_ = sys.argv[1]; KS = [int(v) for v in sys.argv[2:]]; sys.argv = ["ta.py", "--lib"]
import fastA, stop; src = open("@A@/cstop/tg.py").read(); exec(src[:src.index("def check():")]); R_ = T3.R; rho, mu = T3.rho, RM.MU; import theta; h = 1/N; TH4 = TAU*h**4; G0 = D._solve
KEEP = []      # spaces of the last three curves: the end space of a step is the start space of the next one
def SPACE(c):
    for k, P in KEEP:
        if k == c.tobytes(): return P
    P = RM.space(c); KEEP.append((c.tobytes(), P)); del KEEP[:-3]; return P
class Shared:
    """r3g.solve with the factorisation kept for the other right-hand sides; also returns the coefficients of the answer in the columns of Z (y = Z x)"""
    def __init__(s, Gm, Z): s.Z = Z; s.d = 1/np.sqrt(np.diag(Gm)); s.lu = sl.lu_factor(s.d[:, None]*Gm*s.d[None, :])
    def __call__(s, res, y, n):
        x = 0.
        for _ in range(n): dx = s.d*sl.lu_solve(s.lu, s.d*(s.Z.T @ res(y))); y = y + s.Z @ dx; x = x + dx
        return y, x
def pts(c): q = G.Pts.__new__(G.Pts); q.p = G.points(c, [(0, 0)], T3.NGQ); q.w = {p: np.tile(q.p[p][2], 2) for p in q.p}; q.bad = 0.; return q
def own(S): return np.where(np.arange(S.ndof) >= S.off["H"], rho["H"], rho["L"])[:, None]*S.M
def kap(P, y):
    S = P["S"]; C = R_.rows_for_kernel(S.C, NC) @ S.E; M_ = S.E.T @ own(S) @ S.E; r = R_.rows_for_kernel(S.C, NC) @ y; d = 1/np.sqrt(np.diag(M_)); W = sl.cho_solve(sl.cho_factor(d[:, None]*M_*d + 1e-14*np.eye(len(d))), (C*d).T); return float(np.sqrt(max(r @ np.linalg.solve(C*d @ W, r), 0.)))
def gradmax(S, y):
    o = 0.
    for p in "LH": x, z, w = S.pts[p][:3]; _, _, a, b, c, d, cols = S.evalv(p, x, z, grads=True); q = y[cols]; f = [(v*q).sum(1) for v in (a, b, c, d)]; J = np.stack([np.stack(f[:2], 1), np.stack(f[2:], 1)], 1); o = max(o, float(np.linalg.norm(J, 2, axis=(1, 2)).max()))
    return o
def one(k):
    a, st, b = np.load(f"{D_}/s_{k - 1:03d}.npz"), np.load(f"{D_}/st_{k:03d}.npz"), np.load(f"{D_}/s_{k:03d}.npz"); cp, y0, cm, ym, c1, y1 = a["c1"], a["y1"], st["cm"], st["ym"], b["c1"], b["y1"]; P0, Pm, P1 = SPACE(cp), SPACE(cm), SPACE(c1); S0, Sm, S1 = P0["S"], Pm["S"], P1["S"]; q = pts(cp); X = {p: T3.flow(S0, p, y0, *q.p[p][:2], TAU/2)[:2] for p in "LH"}; B0 = {p: G.bmat(S0, p, *q.p[p][:2])[0] for p in "LH"}; Bm = {p: G.bmat(Sm, p, *X[p])[0] for p in "LH"}; V0, Vm = {p: B0[p] @ y0 for p in B0}, {p: Bm[p] @ ym for p in Bm}; Z = Pm["Z"]; o = dict(k=k)
    Mm = q.gram(Bm).toarray(); MS = Shared(Z.T @ Mm @ Z, Z); pr, _ = MS(lambda y: q.load(Bm, {p: V0[p] - Bm[p] @ y for p in Bm}), np.zeros(Sm.ndof), 5); o["grad"] = TAU/2*gradmax(Sm, pr); o["grad_y0"] = TAU/2*gradmax(S0, y0)
    D.ZEX.update(z=D.trace(z0, 0., (k - 1)*TAU), t=(k - 1)*TAU); Op = RM.Op(cp); v = T3.cvec(c1); XX = np.stack([Op.dP @ v[0::2], Op.dP @ v[1::2]], 1); den = Op.sp + np.hypot(*XX.T); g = np.zeros(2*NC); dm, Km = Pm["d"], Pm["Kst"]
    for d in range(2): g[d::2] = (Op.W*(Op.Xp[:, d] + XX[:, d])/den) @ Op.dP
    nm = RM.gradA((cp + c1)/2); qf = g - nm*(dm @ g)/(nm @ dm); r = (q.load(Bm, {p: V0[p] - Vm[p] for p in Bm}) - TAU/2*(Sm.A @ ym) + TAU/2*D.force(Pm, (k - .5)*TAU) - TAU/2*T3.SG*(Km.T @ qf)); rz = Z.T @ r; Mz = Z.T @ own(Sm) @ Z; o["q"] = float(np.sqrt(max(rz @ sl.solve(Mz, rz, assume_a="pos"), 0)))
    e = np.zeros((Sm.ndof, 2)); nd = Sm.off["H"] + len(Sm.nodes["H"]); own_ = lambda f: MS(lambda y: q.load(Bm, {p: np.repeat(f, len(X[p][0])) - Bm[p] @ y for p in Bm}), np.zeros(Sm.ndof), 5); two = [own_(np.array(f)) for f in ((1., 0.), (0., 1.))]; E = np.stack([t[0] for t in two], 1); o["m"] = float(np.abs(E.T @ r).sum()); Ez = np.stack([t[1] for t in two], 1); Az = Z.T @ Sm.A @ Z; T_ = Mz @ Ez; Kz = Az + T_ @ T_.T*np.trace(Az)/np.trace(T_ @ T_.T); w = np.linalg.solve(Kz, rz - T_ @ np.linalg.solve(Ez.T @ T_, Ez.T @ rz)); o["eta"] = float(np.sqrt(max(w @ (rz - T_ @ np.linalg.solve(Ez.T @ T_, Ez.T @ rz)), 0)))      # a(v,v) form: Korn factor against sum mu |grad v|^2 not included
    o["kappa"] = [kap(Pm, ym), kap(P1, y1)]; lam, cc = RM.area_newton(T3.cvec(cp) + TAU*(Km @ ym), dm, A0); ds = c1 - cc; s = np.arange(0, NC, 1/16); sg, dg, zp, zpp = evalz(ds, s), evalz(ds, s, 1), evalz(c1, s, 1), evalz(c1, s, 2); L = np.abs(zp); t_ = zp/L; n_ = -1j*t_; wt = L/16; tp = zpp/L - zp*(np.conj(zp)*zpp).real/L**3; dn = (np.conj(n_)*dg + np.conj(-1j*tp)*sg).real/L; dt = (np.conj(t_)*dg + np.conj(tp)*sg).real/L; sn, stt = (np.conj(n_)*sg).real, (np.conj(t_)*sg).real; nr = lambda f: float(np.sqrt(wt @ f**2)); o["s"] = np.sqrt(D.SGM)*nr(dn) + nr(sn); o["st"] = float(np.hypot(nr(dt), nr(stt))); o["area"] = abs(area_quad(c1) - A0)
    m = T3.NTH; gs = evalz(cp, np.arange(m)*NC/m); u = (np.arange(4*m) + .37)*NC/(4*m); zz = evalz(cp, u); o["gap"], o["gapmax"], o["omega"] = [], [], []
    X1 = {}
    for p in "LH":
        gx, gz = T3.flow(Sm, p, ym, gs.real, gs.imag, TAU)[:2]; Y = T3.flow(Sm, p, ym, zz.real, zz.imag, TAU); xx = T3.flow(Sm, p, ym, *q.p[p][:2], TAU); (I, PX), rec = theta.fit(gx + 1j*gz, c1, T3.THETA, [Y[0] + 1j*Y[1], xx[0] + 1j*xx[1]]); X1[p] = (PX.real, PX.imag); e_ = D.signed(I, c1)[0]; dl = np.abs(np.roll(I, -1) - np.roll(I, 1))/2; o["gap"].append(float(np.sqrt(e_**2 @ dl))/TH4); o["gapmax"].append(float(np.abs(e_).max())/TH4); a_, b_ = q.p[p][:2]; uu = T3.vel(Sm, p, ym, (a_ + xx[0])/2, (b_ + xx[1])/2); o["omega"].append(float(np.sqrt(q.p[p][2] @ ((xx[0] - a_ - TAU*uu[0])**2 + (xx[1] - b_ - TAU*uu[1])**2))))
    B1 = {p: G.bmat(S1, p, *X1[p])[0] for p in "LH"}; r1 = P1["Z"].T @ q.load(B1, {p: 2*Vm[p] - V0[p] - B1[p] @ y1 for p in B1}); H1 = P1["Z"].T @ q.gram(B1).toarray() @ P1["Z"]; o["qend"] = float(np.sqrt(max(r1 @ sl.solve(H1, r1, assume_a="pos"), 0))); a = evalz(c1, np.arange(0, NC, 1/64), 1); b = evalz(c1, np.arange(0, NC, 1/64), 2); o["W_kappa"] = float(T3.THETA*np.abs((np.conj(a)*b).imag/np.abs(a)**3).max()); rr = np.abs(a)*N; o["ratio"] = [float(rr.min()), float(rr.max())]; return o
with open(D_ + ("/fastgate.jsonl" if not KS else "/fastgate_%s.jsonl" % "_".join(map(str, KS))), "w") as f:
    for k in (KS or range(1, M + 1)): f.write(json.dumps(one(k)) + "\n"); f.flush()
print("written", N, SH)

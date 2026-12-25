"""E's own reading of the total-momentum split (C 8055910880, 8055933617) on the saved states of the tau h^4 run. Does not use G's script."""
import os, sys, json, math, numpy as np
RUN = sys.argv[1]; sys.argv = ['ta.py', '--lib']; A = os.environ['TADIR']
import fastA, stop
src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
import theta; R__ = T3.R; rho = T3.rho; G0 = D._solve
def pts(c): q = G.Pts.__new__(G.Pts); q.p = G.points(c, [(0, 0)], T3.NGQ); q.w = {p: np.tile(q.p[p][2], 2) for p in q.p}; q.bad = 0.; return q
def const_fields(q, S, Z, B):                  # coefficients of the fields (1,0), (0,1) in the constrained space
    M = Z.T @ q.gram(B).toarray() @ Z; out = []
    for comp in (0, 1):
        tg = {p: np.concatenate([np.full(len(q.p[p][0]), 1. - comp), np.full(len(q.p[p][0]), float(comp))]) for p in q.p}
        e, _ = G0(M, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); out.append(e); assert max(np.abs(B[p] @ e - tg[p]).max() for p in B) < 1e-11, 'constant not reproduced'
    return out
def sums(vals, ws):                            # M_Q(f): three summations and the round-off floor beta; vals/ws: dict phase -> (n2,), (n,)
    o = np.zeros(2); beta = np.zeros(2)
    for comp in (0, 1):
        t = np.concatenate([rho[p]*ws[p]*vals[p].reshape(2, -1)[comp] for p in ('L', 'H')])
        a, b, c = float(t.sum()), float(t[::-1].sum()), math.fsum(t); o[comp] = a; beta[comp] = max(abs(a - b), abs(a - c), 4*np.finfo(float).eps*float(np.abs(t).sum()))
    return o, beta
def step(n, tool=None):
    a, st, b = np.load(f"{RUN}/s_{n:03d}.npz"), np.load(f"{RUN}/st_{n + 1:03d}.npz"), np.load(f"{RUN}/s_{n + 1:03d}.npz"); cp, y0, cm, ym, c1, y1 = a["c1"], a["y1"], st["cm"], st["ym"], b["c1"], b["y1"].copy()
    P0, Pm, P1 = RM.space(cp), RM.space(cm), RM.space(c1); S0, Sm, S1 = P0["S"], Pm["S"], P1["S"]; q = pts(cp); qn = pts(c1); phs = list(q.p)
    W = {p: q.p[p][2] for p in phs}; Wn = {p: qn.p[p][2] for p in phs}
    X = {p: T3.flow(S0, p, y0, *q.p[p][:2], TAU/2)[:2] for p in phs}; B0 = {p: G.bmat(S0, p, *q.p[p][:2])[0] for p in phs}; Bm = {p: G.bmat(Sm, p, *X[p])[0] for p in phs}; V0 = {p: B0[p] @ y0 for p in phs}; Vm = {p: Bm[p] @ ym for p in phs}
    X1 = {}; gs = evalz(cp, np.arange(T3.NTH)*NC/T3.NTH)
    for p in phs:
        gx, gz = T3.flow(Sm, p, ym, gs.real, gs.imag, TAU)[:2]; xx = T3.flow(Sm, p, ym, *q.p[p][:2], TAU); (PX,), rec = theta.fit(gx + 1j*gz, c1, T3.THETA, [xx[0] + 1j*xx[1]]); X1[p] = (PX.real, PX.imag)
    B1 = {p: G.bmat(S1, p, *X1[p])[0] for p in phs}; Bn = {p: G.bmat(S1, p, *qn.p[p][:2])[0] for p in phs}; tg = {p: 2*Vm[p] - V0[p] for p in phs}
    if isinstance(tool, str):
        e = const_fields(q, S1, P1["Z"], B1); y1 = .7*e[0] - .3*e[1]
    elif tool is not None:
        e = const_fields(q, S1, P1["Z"], B1); y1 = y1 + tool[0]*e[0] + tool[1]*e[1]
    # force and surface-tension loads of the stage, as the step assembles them
    D.ZEX.update(z=D.trace(z0, 0., n*TAU), t=n*TAU); Op = RM.Op(cp); v = T3.cvec(c1); XX = np.stack([Op.dP @ v[0::2], Op.dP @ v[1::2]], 1); den = Op.sp + np.hypot(*XX.T); g = np.zeros(2*NC); dm, Km = Pm["d"], Pm["Kst"]
    for d in range(2): g[d::2] = (Op.W*(Op.Xp[:, d] + XX[:, d])/den) @ Op.dP
    nm = RM.gradA((cp + c1)/2); qf = g - nm*(dm @ g)/(nm @ dm); force = D.force(Pm, (n + .5)*TAU); st_ = -(TAU/2)*T3.SG*(Km.T @ qf)
    r = q.load(Bm, {p: V0[p] - Vm[p] for p in phs}) - TAU/2*(Sm.A @ ym) + TAU/2*force + st_
    em = const_fields(q, Sm, Pm["Z"], Bm); e1 = const_fields(q, S1, P1["Z"], B1)
    r1 = q.load(B1, {p: tg[p] - B1[p] @ y1 for p in phs})
    I = np.array([TAU*float(e @ force) for e in em]); Rs = np.array([2*(float(e @ st_) - float(e @ r)) for e in em]); Re = -np.array([float(e @ r1) for e in e1])
    Mn, b_n = sums(V0, W); Mm_car, _ = sums(Vm, W); Mminus_tg, b_t = sums(tg, W); Mminus, b_m = sums({p: B1[p] @ y1 for p in phs}, W); Mplus, b_p = sums({p: Bn[p] @ y1 for p in phs}, Wn)
    T = Mminus_tg - (2*Mm_car - Mn); J = Mplus - Mminus; dP = Mplus - Mn; E = dP - (I + Rs + Re + T + J); beta = np.maximum.reduce([b_n, b_t, b_m, b_p])
    FKe = np.array([2*float(e @ st_) for e in em])
    res = float(np.abs(Pm["Z"].T @ r).max()), float(np.abs(P1["Z"].T @ r1).max()), float(np.abs(Pm["Z"].T @ (TAU/2*force + st_)).max())
    return dict(n=n, dP=dP.tolist(), I=I.tolist(), Rs=Rs.tolist(), Re=Re.tolist(), T=T.tolist(), J=J.tolist(), E=E.tolist(), beta=beta.tolist(), FKe=FKe.tolist(), res=res,
                sw=[float(sum(rho[p]*Wn[p].sum() for p in phs)), float(sum(rho[p]*W[p].sum() for p in phs))], Mm1=Mminus.tolist())
if __name__ == '__main__':
    if len(sys.argv) and False: pass

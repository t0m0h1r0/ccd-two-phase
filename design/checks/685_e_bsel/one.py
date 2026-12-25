"""#685(b) one-step trial (RULE2.md).  env as run.sh.  usage: one.py CAND OUT [shift j]"""
import sys, os, json, math, time, numpy as np
ARGS = sys.argv[1:]; sys.argv = sys.argv[:1]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fit.py')).read().split('if __name__')[0].replace('ARGS = sys.argv[1:]; sys.argv = sys.argv[:1]', ''))
def endproj(S1, q, pts, vals):                         # the step's end projection with the given carried points and values
    B1 = {p: G.bmat(S1, p, *pts[p])[0] for p in q.p}; return B1, G.solve(Z1.T @ q.gram(B1).toarray() @ Z1, Z1, lambda y: q.load(B1, {p: vals[p] - B1[p] @ y for p in B1}), np.zeros(S1.ndof), 5)[0]
def one(cand, sh, j, tmp):
    global Z1
    z0, TE = setup(cand, sh); M = {24: 24, 36: 54, 48: 96, 60: 150}[N]; tau = TE/M; n = M*j//3 - 1; tn = n*tau
    z = D.trace(z0, 0., tn); c0 = fit_curve(resample(z)); P0, y0 = project(c0, lambda P, p, x, zz: D.uref(x, zz, tn)); A0 = D.area_quad(c0)
    D.RESID.clear(); D.STAGE.update(t=tn + tau/2, z=z, save=tmp); D.ZEX.update(z=z, t=tn); P1, y1, inf = T3.step(P0, y0, A0, tn)
    s = np.load(tmp); Pm = RM.space(s["cm"]); ym = s["ym"]; os.remove(tmp); c1 = P1["c"]; S1, Z1 = P1["S"], P1["Z"]; t1 = tn + tau
    q = G.Pts.__new__(G.Pts); q.p = G.points(c0, [(0, 0)], T3.NGQ); q.w = {p: np.tile(q.p[p][2], 2) for p in q.p}; q.bad = 0.0
    tg, Phi, ThPhi, uPhi = {}, {}, {}, {}
    for p, (x, zz, w) in q.p.items():
        B0 = G.bmat(P0["S"], p, x, zz)[0]; X, Z, *_ = T3.flow(P0["S"], p, y0, x, zz, tau/2); Bm = G.bmat(Pm["S"], p, X, Z)[0]; tg[p] = 2*(Bm @ ym) - B0 @ y0
        X, Z, *_ = T3.flow(Pm["S"], p, ym, x, zz, tau); Phi[p] = (X, Z); X2, Z2, _ = T3.fit_theta(Pm["S"], p, ym, c0, c1, tau, X, Z); ThPhi[p] = (X2, Z2); uPhi[p] = np.concatenate(D.uref(X, Z, t1))
    BT, yT = endproj(S1, q, ThPhi, tg); _, ya = endproj(S1, q, Phi, tg); _, yb = endproj(S1, q, Phi, uPhi)
    # exact field on the same space, own points
    own = G.Pts(c1, [(0, 0)]); Bo = own.B(S1, (0, 0)); tgo = {p: np.concatenate(D.uref(own.p[p][0], own.p[p][1], t1)) for p in own.p}; yP = G.solve(Z1.T @ own.gram(Bo).toarray() @ Z1, Z1, lambda y: own.load(Bo, {p: tgo[p] - Bo[p] @ y for p in Bo}), np.zeros(S1.ndof), 5)[0]
    def L2(d):
        o = {}
        for p in "LH": x, zz, w = S1.pts[p]; u, v, _ = T3.vel(S1, p, d, x, zz); o[p] = math.sqrt(w @ (u*u + v*v))/tau
        return o
    def H1(d):
        t = 0.
        for p in "LH": x, zz, w = S1.pts[p]; _, _, ux, uy, vx, vy, cols = S1.evalv(p, x, zz, grads=True); qq = d[cols]; f = lambda a: (a*qq).sum(1); t += float(w @ (f(ux)**2 + f(uy)**2 + f(vx)**2 + f(vy)**2))
        return math.sqrt(t)/tau
    cf = fit_curve(resample(D.trace(z0, 0., t1))); dnu, _ = C.dsnu(c1, evalz(cf, NC*np.arange(1024)/1024))
    d = y1 - yP; u = L2(d); rej = {p: math.sqrt(q.w[p] @ (tg[p] - BT[p] @ yT)**2)/tau for p in q.p}
    return dict(uL=u["L"], uH=u["H"], grad=H1(d), dnu=dnu/tau, stage=L2(ya - yb), theta=L2(yT - ya), points=L2(yb - yP), rejected=rej, rebuild=float(np.abs(yT - y1).max()/np.abs(y1).max()), rebuild_u=max(L2(yT - y1).values())/max(u.values()))
if __name__ == "__main__":
    cand, out = ARGS[0], ARGS[1]; res = json.load(open(out)) if os.path.exists(out) else {}
    todo = [(float(ARGS[2]), int(ARGS[3]))] if len(ARGS) > 2 else [(s, j) for s in (0., .3, -.3) for j in (1, 2, 3)]
    for sh, j in todo:
        key = "%g %d" % (sh, j)
        if key in res: continue
        t = time.time(); res[key] = one(cand, sh, j, out + ".stage.npz"); json.dump(res, open(out, "w")); print(cand, N, key, "rebuild %.1e %.1e" % (res[key]["rebuild"], res[key]["rebuild_u"]), "%.0fs" % (time.time() - t), flush=True)

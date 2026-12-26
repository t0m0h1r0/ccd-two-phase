"""tool rows of TABLE_KINK.md, before any run. rows.py formulas | rows.py load OUT (one grid; the slopes are printed by rows.py slopes FILES)."""
import sys, json, numpy as np; mode = sys.argv[1]; ARG = sys.argv[2:]
if mode == "slopes":
    r = sorted((json.load(open(f)) for f in ARG), key=lambda q: q["N"]); bad = 0
    for k in r[0]:
        if k == "N": continue
        s = [np.log(a[k]/b[k])/np.log(b["N"]/a["N"]) for a, b in zip(r, r[1:])]; ok = min(s) > 1.5 if k == "load" else r[-1][k] > 10*r[-1]["load"]; bad += not ok; print(f"{k:12s}", " ".join("%.2e" % q[k] for q in r), "slopes", " ".join("%.2f" % v for v in s), "ok" if ok else "NO")
    raise SystemExit(bad > 0)
import r3t as T, kink as K; D = T.D; K.install(T); t, bad = .03, 0
def row(n, v, ok): global bad; bad += not ok; print(f"{'ok ' if ok else 'NO '} {n}: {v}")
if mode == "formulas":
    g = np.random.default_rng(1); th = 2*np.pi*g.random(4000); r = np.sqrt(g.random(4000))*.499; c = K.X0 + K.UV*t; x, y = c[0] + r*np.cos(th), c[1] + r*np.sin(th); r_all, th_all = r, th; c1 = np.array([-1, 9, -45, 0, 45, -9, 1])/60; c2 = np.array([2, -27, 270, -490, 270, -27, 2])/180
    d = lambda f, h, i, w, q: sum(w[j + 3]*np.array(f(*[v + (j*h if m == i else 0) for m, v in enumerate((x, y, t))])) for j in range(-3, 4))/h**q
    X_, Y_, R_ = x, y, r
    for p in "LH":      # L: only where the light phase or its neighbourhood is (r < R2; its formula does not vanish at the edge of the periodic cell). H: everywhere, off the two circles where the cut-off has only 6 continuous derivatives (differences of order 6 lose one order across them)
        i = r_all < K.R2 - .02 if p == "L" else (abs(r_all - K.R2) > .013) & (abs(r_all - K.R1) > .013); x, y, r, th = X_[i], Y_[i], R_[i], th_all[i]; E = []
        for h in (.004, .002):
            f = lambda *a: K.vel(p, *a); u = np.array(f(x, y, t)); ux, uy, ut = [d(f, h, i, c1, 1) for i in range(3)]; lap = d(f, h, 0, c2, 2) + d(f, h, 1, c2, 2); G = np.array(K.grad(p, x, y, t)); acc = ut + u[0]*ux + u[1]*uy; b = np.array(K.body(p, x, y, t)); q = K.g(p, r*r)[0]*K.amp(t); rad = -q*q*r      # rho V^2/r is held by the pressure
            mom = K.RHO[p]*acc - K.MU[p]*lap - b - K.RHO[p]*np.array([rad*np.cos(th), rad*np.sin(th)]); E.append([np.abs(ux[0] + uy[1]).max(), np.abs(np.array([ux[0], uy[0], ux[1], uy[1]]) - G).max(), np.abs(acc - np.array(K.acc(p, x, y, t))).max(), np.abs(mom).max()/max(np.abs(b).max(), 1e-300)])
        for n, a, b in zip(("divergence", "gradient", "material derivative", "momentum, relative to the force"), *E): row(f"{p} {n} (h, h/2)", f"{a:.1e} {b:.1e}", b < 1e-9 or (a/b > 40 and b < 1e-3))
    th = th_all; xs, ys = c[0] + K.R*np.cos(th), c[1] + K.R*np.sin(th); n = np.array([np.cos(th), np.sin(th)]); tr = {}
    for p in "LH": G = K.grad(p, xs, ys, t); tr[p] = K.MU[p]*np.array([2*G[0]*n[0] + (G[1] + G[2])*n[1], (G[1] + G[2])*n[0] + 2*G[3]*n[1]])
    J = np.abs(np.array(K.vel("L", xs, ys, t)) - np.array(K.vel("H", xs, ys, t))).max(); row("velocity jump at r = R", f"{J:.1e}", J < 1e-13); s = np.abs(tr["L"] - tr["H"]).max()/np.abs(tr["L"]).max(); row("viscous traction jump, relative", f"{s:.1e}", s < 1e-12)
    G = {p: K.grad(p, xs - t*K.UV[0], ys - t*K.UV[1], 0.) for p in "LH"}; a = [((G["H"][i[0]] - G["L"][i[0]])*n[0] + (G["H"][i[1]] - G["L"][i[1]])*n[1]) for i in ((0, 1), (2, 3))]; a = float((-a[0]*n[1] + a[1]*n[0]).mean()); row("a = jump of the normal derivative of the tangential velocity at t = 0 (table: about -7.9)", f"{a:.3f}", abs(a - 2*K.R**2*(K.bH() - K.bL)) < 1e-10 and abs(a + 7.92) < .05)
    S = [K._S.deriv(k) if k else K._S for k in range(8)]; z = max(max(abs(S[k](0.)), abs(S[k](1.))) for k in range(1, 7)); row("cut-off: derivatives 1..6 at the ends, 7th", f"{z:.1e}, {abs(S[7](0.)):.1e}", z < 1e-6*abs(S[7](0.)) and abs(S[0](1.) - 1) < 1e-12 and K._S.degree() == 13)
    q = np.exp(2j*np.pi*np.arange(1024)/1024)*K.R + K.X0[0] + 1j*K.X0[1]; z = K.trace(q, 0., .075); o = np.abs(np.abs(z - (K.X0 + .075*K.UV) @ [1, 1j]) - K.R).max(); row("the interface stays the circle carried by U", f"{o:.1e}", o < 1e-14)
    m = 2000; h = (np.arange(m) + .5)/m; X, Y = np.meshgrid(h, h); u = K.uref(X, Y, t); a, b = K.rel(X, Y, t); rho = np.where(a*a + b*b <= K.R**2, K.RHO["L"], K.RHO["H"]); e = float((rho*(u[0]**2 + u[1]**2)).mean()/2); e0 = K.kin_exact(None, t); row("kinetic energy against a plain sum on 2000 x 2000 points", f"{e:.6f} {e0:.6f}", abs(e/e0 - 1) < 1e-4); print("ALL OK" if not bad else f"{bad} FAIL"); raise SystemExit(bad > 0)
# the assembled load: exact velocity put into the constrained space (mass projection) at the exact circle; residual of (rho Du/Dt, v) + a(u, v) - F(v) over the constrained fields, in the dual of the viscous form (translations removed by the mass)
import fastA, scipy.linalg as sl; T3, RM, G = D.T3, T.RM, T.G; N, NC = D.N, D.NC; D.a = D.a_ = T3.a = K.R; import t4; t4.R0 = K.R; D.CTR = K.X0; D.setup(); c = np.asarray(RM.make_c(NC, (K.X0 + K.UV*t - .5)*N, N)); P = RM.space(c); S, Z = P["S"], P["Z"]; B = {}; w = {}; n = S.ndof; M = 0; rU = np.zeros(n); rA = np.zeros(n)
for p in "LH": x, y, ww = S.pts[p][:3]; B[p] = G.bmat(S, p, x, y)[0]; w[p] = np.tile(ww, 2); rU += B[p].T @ (K.RHO[p]*w[p]*np.concatenate(K.vel(p, x, y, t))); rA += B[p].T @ (K.RHO[p]*w[p]*np.concatenate(K.acc(p, x, y, t)))
q = G.Pts.__new__(G.Pts); q.p, q.w = {p: S.pts[p][:3] for p in "LH"}, w; M = q.gram(B).toarray(); Mz = Z.T @ M @ Z; u = Z @ sl.solve(Mz, Z.T @ rU, assume_a="pos"); Q = Z.T @ (S.A @ Z) + Mz; ch = sl.cho_factor(Q); base = rA + S.A @ u; dual = lambda r: float(np.sqrt(max((Z.T @ r) @ sl.cho_solve(ch, Z.T @ r), 0.)))
F = K.force(P, t); K.NOH = True; FL = K.force(P, t); K.NOH = False; o = dict(N=N, load=dual(base - F), no_heavy=dual(base - FL), sign=dual(base + F), scale_105=dual(base - 1.05*F)); json.dump(o, open(ARG[0], "w")); print(o)

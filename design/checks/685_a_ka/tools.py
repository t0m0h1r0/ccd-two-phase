"""known-answer rows (i)-(v) of ka.py (D1 8068824711 s7, C 8068845677), N from the environment; the row (iii) needs the step and is in step.py"""
import os, sys, numpy as np; sys.argv = ["tac.py", "--lib"]; src = open(os.environ["TAC"]).read(); exec(src[:src.index("def check():")]); import ka
ok = True
def row(n, v, good): global ok; ok &= bool(good); print("%-74s %s %s" % (n, v, "OK" if good else "NG"), flush=True)
P = RM.space(c0); S, Z = P["S"], P["Z"]; F, ne = ka.factor(S); J = (F.T @ F).toarray(); sc = np.abs(J).max()
row("jump of the third derivative x 60", np.array2string(ka.W7*60, precision=12, suppress_small=True), np.abs(np.abs(ka.W7*60) - np.array([1, 6, 15, 20, 15, 6, 1])).max() < 1e-9)
def coef(f):
    y = np.zeros(S.ndof)
    for ph in "LH":
        for (i, k), j in S.nodes[ph].items(): y[S.off[ph] + j] = f((i - N/2)/8., (k - N/2)/8.)
    return y
rel = lambda y: float(np.abs(J @ y).max()/(sc*np.abs(y).max()))
row("(i) coefficients of degree <= 5 in each direction: J c (relative, largest)", "%.1e" % max(rel(coef(lambda x, z: x**a*z**b)) for a in range(6) for b in range(6)), max(rel(coef(lambda x, z: x**a*z**b)) for a in range(6) for b in range(6)) < 1e-12)
c6 = F @ coef(lambda x, z: x**6); known = lambda ph: RM.MU[ph]*N**2*(720/8**6/60)**2; el = ka.edges(S, "L"); eh = ka.edges(S, "H"); val = [(float((c6[6*m:6*m + 6]**2).sum()), known(p) if e[0] == 0 else 0.) for m, (p, e) in enumerate([("L", e) for e in el] + [("H", e) for e in eh])]; dv = max(abs(a - b) for a, b in val)/max(b for _, b in val)
row("(i) degree 6 in x: |F_e c|^2 = mu N^2 (720/(60 8^6))^2 on every edge x = const, 0 on y = const", "%.1e (relative difference)" % dv, dv < 1e-6)
w = np.linalg.eigvalsh(J); rk = int((w > 1e-12*w[-1]).sum()); row("(ii) symmetric, smallest/largest eigenvalue, rank <= 6 x edges", "%.1e %.1e %d <= %d (edges %s)" % (np.abs(J - J.T).max()/sc, w[0]/w[-1], rk, 6*sum(ne), ne), np.abs(J - J.T).max() == 0 and w[0] > -1e-12*w[-1] and rk <= 6*sum(ne))
nd = S.off["H"] + len(S.nodes["H"]); row("(v) rows and columns of the two constants of the heavy phase", "%.1e" % max(np.abs(J[nd:]).max(), np.abs(J[:, nd:]).max()), J[nd:].any() == False and J[:, nd:].any() == False)
q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); pr = lambda f: G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: np.concatenate(f(*q.p[p][:2])) - B[p] @ y for p in B}), np.zeros(S.ndof), 5)[0]
for nm, f in (("uniform flow (projected on the tied space)", lambda x, y: (0*x + .8, 0*x - .6)),): y = pr(f); row("(v) " + nm + ": J y", "%.1e" % rel(y), rel(y) < 1e-10)
row("(v) rigid rotation (coefficients of degree 2): J c", "%.1e" % rel(coef(lambda x, z: x*x + z*z)), rel(coef(lambda x, z: x*x + z*z)) < 1e-12)
y = np.random.default_rng(0).standard_normal(S.ndof); v = 0.                                             # j from the velocity itself: second normal derivative of the tangential velocity on both sides of every edge, by differences of the evaluated basis
for ph in "LH":
    for d, i, k in ka.edges(S, ph)[:40]:
        s = (k + ka.g_)/N; e = 1/N
        def ut(x):                                                                                       # tangential velocity at distance x (cells) from the edge
            X, Y = (np.full(6, (i + x)/N), s) if d == 0 else (s, np.full(6, (i + x)/N)); a, b, c = S.evalv(ph, X, Y); return ((b if d == 0 else a)*y[c]).sum(1)
        def dd(sg): t = sg*np.array([1e-9, .2, .4, .6, .8]); c_ = np.linalg.solve(np.vander(t, 5, increasing=True), np.stack([ut(z) for z in t])); return 2*c_[2]*N**2
        v = v + np.array([RM.MU[ph]*(1/N)**3*(ka.w_ @ (dd(1) - dd(-1))**2)/N, 0.])
Fy = F @ y; m = 0.; b = 0
for t_, n_ in enumerate(ne): m += float((Fy[6*b:6*(b + min(40, n_))]**2).sum()); b += n_
row("j(y, y) against the jump of the evaluated velocity (80 edges, random y)", "%.10e %.10e" % (m, v[0]), abs(m/v[0] - 1) < 1e-6)
z = np.array([np.linalg.norm(F[6*e:6*e + 6] @ Z, 2) for e in range(sum(ne))])/np.linalg.norm(ka.L_, 2)/N/np.abs(ka.W7).max(); print("record: edges on which the ties make the term vanish (norm on the tied space / untied < 1e-10): %d of %d" % (int((z < 1e-10*np.abs(Z).max()).sum()), len(z)))
print("TOOLS OK" if ok else "TOOLS NG")

"""#1033 版 2 の差分の確かめ：後半の歩の、点の則の外れの項 tau M_+^{-1} l(j.v) の小さい模型。
V_1033_kawari.py（commit 6258510d）の J の模型に、c に依る点の重み w(c) を入れた物。重みは歩の始めに c0 から作り、歩の間は替えない
（CREST の「点を毎歩作り直し、歩の中は運ぶ」の形）。半離散の式は w(c) で読むので、l(f) = (dw/dc) c' f - w ((y + theta).grad) f は 0 でない。
数は模型の中だけの物。CREST の台本は読まない・呼ばない。
  A0: s kappa + Q（前半）／ s kappa + B（後半）
  L : 模型の l の項 P_+ M^{-1} l(j.v)（c' = K.y^-、点の速度は y^- + theta_-）。前半と後半の両方で、足す前と後の差を出す。"""
import numpy as np
m = 14; q = 2*np.pi*(np.arange(m) + .5)/m; X0 = np.stack([a.ravel() for a in np.meshgrid(q, q, indexing="ij")], 1)
KV = np.array([[1, 0], [0, 1], [1, 1], [1, -1], [1, 0], [0, 1]], float); PH = np.array([.2, .9, .4, 1.3, 1.9, 2.6]); JV = np.stack([KV[:, 1], -KV[:, 0]], 1)
def bas(X): s = X @ KV.T + PH; return np.cos(s)[:, :, None]*JV, -np.sin(s)[:, :, None, None]*JV[None, :, :, None]*KV[None, :, None, :]
Cm = lambda c: np.array([1., .8*np.sin(c), .4, .3*np.cos(c), -.2, .5]); dCm = lambda c: np.array([0, .8*np.cos(c), 0, -.3*np.sin(c), 0, 0])
Cp = lambda c: np.array([1., .8*np.sin(c) - .3, .4*np.cos(c), .3*np.cos(c), -.2, .8]); dCp = lambda c: np.array([0, .8*np.cos(c), -.4*np.sin(c), -.3*np.sin(c), 0, 0])
K = lambda c: np.array([.8, .5*np.cos(c), .3, .4*np.sin(c), .6, .2]); A = np.diag([.9, .5, 1.1, .7, .6, .8]); F = np.array([.3, -.2, .5, .4, .1, -.3]); cs = .5
bt = np.array([.5, .7, -.4, .3, .6, -.2]); kt = np.array([1., 2.])
def th(X, y, e): return e*(bt @ y)*np.cos(X @ kt + .3)[:, None]*np.array([kt[1], -kt[0]])
U0, G0 = bas(X0); fld = lambda U, y: np.einsum("nid,i->nd", U, y); grd = lambda y: np.einsum("nide,i->nde", G0, y)
ph = X0 @ np.array([1., 2.]); DL = [0.]
W = lambda c: (1 + DL[0]*np.cos(ph + c))/len(X0); dW = lambda c: -DL[0]*np.sin(ph + c)/len(X0)
gram = lambda w, B: np.einsum("n,nid,njd->ij", w, B, B); load = lambda w, B, f: np.einsum("n,nid,nd->i", w, B, f)
def kkt(M, C, r, s=0.): return np.linalg.solve(np.block([[M, C[:, None]], [C[None], np.zeros((1, 1))]]), np.r_[r, s])[:6]
def adv(c, y, z): return np.einsum("n,nid,nde,ne->i", W(c), U0, grd(y), z)                # <(z.grad)y, v_i>_c
def rhs(x, e, C, dC): y, c = x[:6], x[6]; cd = K(c) @ y; return np.r_[kkt(gram(W(c), U0), C(c), F - A @ y - adv(c, y, fld(U0, y) + th(X0, y, e)), -(dC(c) @ y)*cd), cd]
def rk(x, T, n, *a):
    k = T/n
    for _ in range(n): p = rhs(x, *a); r = rhs(x + k/2*p, *a); s = rhs(x + k/2*r, *a); t = rhs(x + k*s, *a); x = x + k/6*(p + 2*r + 2*s + t)
    return x
def mid(X, f):
    Z = X.copy()
    for _ in range(50): Z = X + f((X + Z)/2)
    return Z
def step(x, tau, e):
    y0, c0 = x[:6], x[6]; w = W(c0); S = lambda c: Cp(c) if c > cs else Cm(c); vel = lambda y: (lambda X: fld(bas(X)[0], y))
    ct = c0 + tau/2*(K(c0) @ y0); Bh = bas(mid(X0, lambda X: tau/2*vel(y0)(X)))[0]; V0 = fld(U0, y0)
    ym = kkt(gram(w, Bh) + tau/2*A, S(ct), load(w, Bh, V0) + tau/2*F); c1 = c0 + tau*(K(ct) @ ym)
    X1 = mid(mid(X0, lambda X: tau*vel(ym)(X)), lambda X: tau*th(X, ym, e)); B1 = bas(X1)[0]
    return np.r_[kkt(gram(w, B1), S(c1), load(w, B1, 2*fld(Bh, ym) - V0)), c1]
def ex2(v): r = [2*b - a for a, b in zip(v, v[1:])]; r = [(4*b - a)/3 for a, b in zip(r, r[1:])]; return [(8*b - a)/7 for a, b in zip(r, r[1:])][-1]
rng = np.array([1.1, .4, .7, -.3, .5, .2]); nn = np.linalg.norm
for dl, e in ((0., .3), (.4, 0.), (.4, .3)):
    DL[0] = dl; M = gram(W(cs), U0); P = lambda C, r: kkt(M, C, r); ys = P(Cm(cs), M @ rng); yp = P(Cp(cs), M @ ys); j = yp - ys
    gm, gp = float(K(cs) @ ys), float(K(cs) @ yp); assert gp > .5*gm > 0
    xs = np.r_[ys, cs]; xp = np.r_[yp, cs]; fm, fp = rhs(xs, e, Cm, dCm), rhs(xp, e, Cp, dCp); d = 1e-4
    Pi = lambda s: kkt(gram(W(cs + s*fm[6]), U0), Cp(cs + s*fm[6]), gram(W(cs + s*fm[6]), U0) @ (ys + s*fm[:6]))
    kap = np.r_[fp[:6] - (Pi(d) - Pi(-d))/(2*d), fp[6] - fm[6]]; C, dC = Cp(cs), dCp(cs); tp = th(X0, yp, e); tm = th(X0, ys, e)
    r = np.einsum("n,nd,nide,ne->i", W(cs), fld(U0, j), G0, fld(U0, j) + tp) - dC*(K(cs) @ j)*(j @ M @ C)/(C @ C); Q = np.r_[P(C, r), 0.]
    Bt = np.r_[P(C, M @ P(Cm(cs), adv(cs, ys, tm))) - P(C, adv(cs, ys, tm)), 0.]
    a = fld(U0, ys) + tm; Uj = fld(U0, j); aj = np.einsum("nde,ne->nd", grd(j), a)                # (a.grad)j
    av = np.einsum("nide,ne->nid", G0, a)                                                            # (a.grad)v_i
    ell = np.einsum("n,nid,nd->i", dW(cs)*gm, U0, Uj) - np.einsum("n,nid,nd->i", W(cs), U0, aj) - np.einsum("n,nid,nd->i", W(cs), av, Uj)
    L = np.r_[P(C, ell), 0.]
    print(f"dl={dl} theta={e}: g'- {gm:.3f} g'+ {gp:.3f} |j|/|y| {nn(j)/nn(ys):.3f} |Q| {nn(Q):.3e} |B| {nn(Bt):.3e} |L| {nn(L):.3e}")
    for vt in (.05, .25, .45, .55, .75, .95):
        def one(tau):
            x = rk(xs, -vt*tau, 20, e, Cm, dCm); ex = rk(xp, (1 - vt)*tau, 20, e, Cp, dCp); return (step(x, tau, e) - ex)/tau
        g = ex2([one(t) for t in (.008, .004, .002, .001)]); A0 = (vt*kap + Q) if vt < .5 else ((vt - 1)*kap + Bt)
        print(f"  vt={vt}: 速度の差 L なし {nn((g - A0)[:6]):.1e} ／ +L {nn((g - A0 - L)[:6]):.1e} ／ -L {nn((g - A0 + L)[:6]):.1e} ／ 位置の差 {abs(g - A0)[6]:.1e}")

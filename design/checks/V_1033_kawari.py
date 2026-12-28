"""#1033 の確かめの小さい模型（書き手の台本とは別に書いた。CREST の台本は読まない・呼ばない。数は模型の中だけの物）。
周期の箱 (2 pi)^2、三角の流れ関数 6 つ、位置 c 1 つ、拘束 1 本 C(c).a = 0、c' = K(c).a。点は毎歩作り直す。Theta は終わりの点だけに掛ける（CREST と同じ順）。
S ：替わりの無い 1 歩。位置の外れ/tau^2 と (1/2) K.P((theta.grad)y)、全体の傾き。
J ：表の替わり 1 回（C が C_- から C_+ へ、c が cs を越える時）の 1 歩の外れ/tau。
    紙の式   vt < 1/2: s kappa ／ vt > 1/2: s kappa + [P+P-(theta.grad y) - P+(theta.grad P+y)]
    この紙の式 vt < 1/2: s kappa + Q ／ vt > 1/2: s kappa + [P+P-(theta.grad y) - P+(theta.grad y)]
    Q：<Q,v> = <j, ((j + theta_+).grad)v + dv[K.j]>、j = P+y - y（v は Z_+ の試し、dv は c が K.j で動く時の試しの替わり）"""
import numpy as np
m = 14; q = 2*np.pi*(np.arange(m) + .5)/m; X0 = np.stack([a.ravel() for a in np.meshgrid(q, q, indexing="ij")], 1)
KV = np.array([[1, 0], [0, 1], [1, 1], [1, -1], [1, 0], [0, 1]], float); PH = np.array([.2, .9, .4, 1.3, 1.9, 2.6]); JV = np.stack([KV[:, 1], -KV[:, 0]], 1)
def bas(X): s = X @ KV.T + PH; return np.cos(s)[:, :, None]*JV, -np.sin(s)[:, :, None, None]*JV[None, :, :, None]*KV[None, :, None, :]
Cm = lambda c: np.array([1., .8*np.sin(c), .4, .3*np.cos(c), -.2, .5]); dCm = lambda c: np.array([0, .8*np.cos(c), 0, -.3*np.sin(c), 0, 0])
Cp = lambda c: np.array([1., .8*np.sin(c) - .3, .4*np.cos(c), .3*np.cos(c), -.2, .8]); dCp = lambda c: np.array([0, .8*np.cos(c), -.4*np.sin(c), -.3*np.sin(c), 0, 0])     # 1 回目の数は悪い側（g+ < 0）だったので替えた。下の assert で見る
K = lambda c: np.array([.8, .5*np.cos(c), .3, .4*np.sin(c), .6, .2]); A = np.diag([.9, .5, 1.1, .7, .6, .8]); F = np.array([.3, -.2, .5, .4, .1, -.3]); cs = .5
bt = np.array([.5, .7, -.4, .3, .6, -.2]); kt = np.array([1., 2.]); w = 1/len(X0)
def th(X, y, e): return e*(bt @ y)*np.cos(X @ kt + .3)[:, None]*np.array([kt[1], -kt[0]])
def kkt(M, C, r, s=0.): return np.linalg.solve(np.block([[M, C[:, None]], [C[None], np.zeros((1, 1))]]), np.r_[r, s])[:6]
U0, G0 = bas(X0); M0 = w*np.einsum("nid,njd->ij", U0, U0); fld = lambda U, y: np.einsum("nid,i->nd", U, y); grd = lambda y: np.einsum("nide,i->nde", G0, y)
adv = lambda y, z: w*np.einsum("nid,nde,ne->i", U0, grd(y), z)                   # <(z.grad)y, v_i>
def rhs(x, e, C, dC): y, c = x[:6], x[6]; cd = K(c) @ y; return np.r_[kkt(M0, C(c), F - A @ y - adv(y, fld(U0, y) + th(X0, y, e)), -(dC(c) @ y)*cd), cd]
def rk(x, T, n, *a):
    k = T/n
    for _ in range(n): p = rhs(x, *a); r = rhs(x + k/2*p, *a); s = rhs(x + k/2*r, *a); t = rhs(x + k*s, *a); x = x + k/6*(p + 2*r + 2*s + t)
    return x
def mid(X, f):
    Z = X.copy()
    for _ in range(50): Z = X + f((X + Z)/2)
    return Z
def step(x, tau, e, sw=True):
    y0, c0 = x[:6], x[6]; S = lambda c: Cp(c) if sw and c > cs else Cm(c); vel = lambda y: (lambda X: fld(bas(X)[0], y))
    ct = c0 + tau/2*(K(c0) @ y0); Bh = bas(mid(X0, lambda X: tau/2*vel(y0)(X)))[0]; V0 = fld(U0, y0)
    ym = kkt(w*np.einsum("nid,njd->ij", Bh, Bh) + tau/2*A, S(ct), w*np.einsum("nid,nd->i", Bh, V0) + tau/2*F); c1 = c0 + tau*(K(ct) @ ym)
    X1 = mid(mid(X0, lambda X: tau*vel(ym)(X)), lambda X: tau*th(X, ym, e)); B1 = bas(X1)[0]
    return np.r_[kkt(w*np.einsum("nid,njd->ij", B1, B1), S(c1), w*np.einsum("nid,nd->i", B1, 2*fld(Bh, ym) - V0)), c1]
P = lambda C, r: kkt(M0, C, r)                                                    # r = <f, v_i>
rng = np.array([1.1, .4, .7, -.3, .5, .2]); ys = P(Cm(cs), M0 @ rng)
def ex2(v): r = [2*b - a for a, b in zip(v, v[1:])]; r = [(4*b - a)/3 for a, b in zip(r, r[1:])]; return [(8*b - a)/7 for a, b in zip(r, r[1:])][-1]
# ---- S
x0 = np.r_[P(Cm(.1), M0 @ rng), .1]
for e in (0., .3):
    v = [(step(x0, t, e, False) - rk(x0, t, 20, e, Cm, dCm))/t**2 for t in (.02, .01, .005, .0025)]; f = .5*(K(.1) @ P(Cm(.1), adv(x0[:6], th(X0, x0[:6], e))))
    ref = rk(x0, .4, 400, e, Cm, dCm); E = []
    for n in (20, 40, 80, 160):
        x = x0.copy()
        for _ in range(n): x = step(x, .4/n, e, False)
        E.append([np.linalg.norm((x - ref)[:6]), abs((x - ref)[6])])
    E = np.array(E); print(f"S theta={e}: 位置の外れ/tau^2 -> {ex2([a[6] for a in v]):.6f}、式 {f:.6f}；全体の傾き 速度", np.round(np.log2(E[:-1, 0]/E[1:, 0]), 2), "位置", np.round(np.log2(E[:-1, 1]/E[1:, 1]), 2))
# ---- J
yp = P(Cp(cs), M0 @ ys); j = yp - ys; print("J 速さの前後", round(float(K(cs) @ ys), 4), round(float(K(cs) @ yp), 4), " |j|/|y| (M のノルム)", round(float(np.sqrt((j @ M0 @ j)/(ys @ M0 @ ys))), 3))
assert K(cs) @ yp > .5*(K(cs) @ ys) > 0                                          # 良い側
def one(vt, tau, e):
    """面の手前 vt*tau の状態から。(HY)：- の流れで vt*tau、射影、+ の流れで (1-vt)*tau。"""
    xs = np.r_[ys, cs]; x = rk(xs, -vt*tau, 20, e, Cm, dCm); a = rk(np.r_[yp, cs], (1 - vt)*tau, 20, e, Cp, dCp); return (step(x, tau, e) - a)/tau
for e in (0., .3):
    xs = np.r_[ys, cs]; fm, fp = rhs(xs, e, Cm, dCm), rhs(np.r_[yp, cs], e, Cp, dCp); Pi = lambda s: P(Cp(cs + s*fm[6]), M0 @ (ys + s*fm[:6])); d = 1e-4
    kap = np.r_[fp[:6] - (Pi(d) - Pi(-d))/(2*d), fp[6] - fm[6]]; C, dC = Cp(cs), dCp(cs); tp = th(X0, yp, e); tm = th(X0, ys, e)
    r = w*np.einsum("nd,nide,ne->i", fld(U0, j), G0, fld(U0, j) + tp) - dC*(K(cs) @ j)*(j @ M0 @ C)/(C @ C); Q = np.r_[P(C, r), 0.]
    a = P(C, M0 @ P(Cm(cs), adv(ys, tm))); pap = np.r_[a - P(C, adv(yp, tm)), 0.]; mine = np.r_[a - P(C, adv(ys, tm)), 0.]
    for vt in (.05, .25, .45, .55, .75, .95):
        g = ex2([one(vt, t, e) for t in (.008, .004, .002, .001)]); s = vt if vt < .5 else vt - 1; A1 = s*kap + (0 if vt < .5 else pap); A2 = s*kap + (Q if vt < .5 else mine); nn = np.linalg.norm
        print(f"J theta={e} vt={vt}: |外れ/tau| 速度 {nn(g[:6]):.5f} 位置 {g[6]:+.5f} ｜紙の式との差 {nn((g - A1)[:6]):.1e} {abs(g - A1)[6]:.1e} ｜この紙の式との差 {nn((g - A2)[:6]):.1e} {abs(g - A2)[6]:.1e}")

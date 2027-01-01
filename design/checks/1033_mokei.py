"""#1033 の小さい独立の模型 4 つ。CREST の台本は読まない・呼ばない。数は模型の中だけの物。
A 戻る替わり／B 半分より遅くなる替わり／C 替わりの無い区間（Θ と点の作り直し）／D 1 回の替わりの先頭の項（位置の分を含む）"""
import numpy as np
def rk4(f, T, x, n):
    x = x.copy(); k = T/n
    for _ in range(n): a = f(x); b = f(x + k/2*a); c = f(x + k/2*b); d = f(x + k*c); x = x + k/6*(a + 2*b + 2*c + d)
    return x
def expm(A):
    B = A/64; E = np.eye(len(A)); t = np.eye(len(A))
    for j in range(1, 25): t = t @ B/j; E = E + t
    for _ in range(6): E = E @ E
    return E

# ---- A・B：Z_- = span a、Z_+ = span b、g' = k.y、力と粘性は 0。歩は予測 → 段 → 位置 → 終わりの射影
def jump_model(th, K, d, tau=1e-6, nmax=4000):
    a, b, k = np.array([1., 0.]), np.array([np.cos(th), np.sin(th)]), np.array([1., -K])
    P = lambda g: np.outer(b, b) if g > 0 else np.outer(a, a)
    g, y, same = -d*tau, a.copy(), 0
    for _ in range(nmax):
        ym = P(g + tau/2*(k @ y)) @ y; g1 = g + tau*(k @ ym); y1 = P(g1) @ (2*ym - y)
        g, y = g1, y1
        if g*(k @ y) > 0 and abs(g) > 5*tau: break
    return ("+" if g > 0 else "-"), round(float(y @ (b if g > 0 else a)), 6)
def table(th, K, n=20000):
    from collections import Counter
    c = Counter(jump_model(th, K, (i + .5)/n) for i in range(n)); return {k: v/n for k, v in c.most_common(6)}
print("A 60度 K=1（戻る）:", table(np.pi/3, 1.0, 4000))
print("B 30度 g+/g-=1/4（半分より遅い）:", table(np.pi/6, (np.cos(np.pi/6) - .25/np.cos(np.pi/6))/np.sin(np.pi/6), 4000))
print("  対照 30度 g+/g-=.6:", table(np.pi/6, (np.cos(np.pi/6) - .6/np.cos(np.pi/6))/np.sin(np.pi/6), 4000))

# ---- C：周期の箱、三角の流れ関数 6 つ、拘束 1 本 C(c)a = 0、c' = K(c).a、点は毎歩作り直す
m = 12; q = 2*np.pi*np.arange(m)/m; XX = np.stack([v.ravel() for v in np.meshgrid(q, q, indexing="ij")], 1)
KV = np.array([[1, 0], [1, 0], [0, 1], [0, 1], [1, 1], [1, 1]], float); PH = np.array([0, 1, 0, 1, 0, 1])*np.pi/2
def basis(X):                                    # 速度 (n,6,2) と勾配 (n,6,2,2)：psi = sin(k.x + ph)、u = (psi_y, -psi_x)
    s = X @ KV.T + PH; J = np.stack([KV[:, 1], -KV[:, 0]], 1); u = np.cos(s)[:, :, None]*J
    return u, -np.sin(s)[:, :, None, None]*J[None, :, :, None]*KV[None, :, None, :]
Cc = lambda c: np.array([1., np.sin(c), .5*np.cos(c), .3, .2*np.sin(2*c), .1]); dC = lambda c: np.array([0, np.cos(c), -.5*np.sin(c), 0, .4*np.cos(2*c), 0])
Kc = lambda c: np.array([.5, .3*np.cos(c), .4, -.2*np.sin(c), .3, .2]); A = np.diag([1., .7, 1.2, .5, .9, .4]); F = np.array([.4, .3, -.2, .5, .1, -.3])
bt = np.array([.6, -.5, .8, .4, -.2, .3]); kt = np.array([2., 1.])
def theta(X, y, eps): return eps*(bt @ y)*np.cos(X @ kt)[:, None]*np.array([kt[1], -kt[0]])
def wts(c, dl): return (1 + dl*np.cos(XX[:, 0] + c))/len(XX)
def kkt(M, Cr, r, s=0.): return np.linalg.solve(np.block([[M, Cr[:, None]], [Cr[None, :], np.zeros((1, 1))]]), np.r_[r, s])[:6]
def rhs(x, eps, dl):                              # 半離散：M(c)a' + <(y+theta).grad y, v> + A a = F、C a' = -C'c' a
    y, c = x[:6], x[6]; w = wts(c, dl); U, G = basis(XX); u = np.einsum("nid,i->nd", U, y); g = np.einsum("nide,i->nde", G, y)
    M = np.einsum("n,nid,njd->ij", w, U, U); adv = np.einsum("n,nid,nde,ne->i", w, U, g, u + theta(XX, y, eps)); cd = Kc(c) @ y
    return np.r_[kkt(M, Cc(c), F - A @ y - adv, -(dC(c) @ y)*cd), cd]
def mid(X, f, n=60):
    Z = X.copy()
    for _ in range(n): Z = X + f((X + Z)/2)
    return Z
def step(x, tau, eps, dl):
    y0, c0 = x[:6], x[6]; w = wts(c0, dl); vel = lambda y: (lambda X: np.einsum("nid,i->nd", basis(X)[0], y))
    cm = c0 + tau/2*(Kc(c0) @ y0); Xh = mid(XX, lambda X: tau/2*vel(y0)(X)); Bh = basis(Xh)[0]; V0 = vel(y0)(XX)
    ym = kkt(np.einsum("n,nid,njd->ij", w, Bh, Bh) + tau/2*A, Cc(cm), np.einsum("n,nid,nd->i", w, Bh, V0) + tau/2*F)
    c1 = c0 + tau*(Kc(cm) @ ym); X1 = mid(XX, lambda X: tau*vel(ym)(X)); X1 = mid(X1, lambda X: tau*theta(X, ym, eps)); B1 = basis(X1)[0]
    y1 = kkt(np.einsum("n,nid,njd->ij", w, B1, B1), Cc(c1), np.einsum("n,nid,nd->i", w, B1, 2*np.einsum("nid,i->nd", Bh, ym) - V0)); return np.r_[y1, c1]
y00 = np.array([.6, -.4, .7, .5, -.3, .8]); C0 = Cc(.3); y00 = y00 - C0*(C0 @ y00)/(C0 @ C0); x0 = np.r_[y00, .3]; T = 1.
for name, eps, dl in (("Θ 無し・求積ぴったり", 0, 0), ("Θ 在り（隙間の率 eps=.3）", .3, 0), ("Θ 無し・点の作り直しの外れ dl=.3", 0, .3)):
    ex = rk4(lambda x: rhs(x, eps, dl), T, x0, 400); E = []
    for n in (20, 40, 80, 160, 320):
        x = x0.copy()
        for _ in range(n): x = step(x, T/n, eps, dl)
        E.append((np.linalg.norm((x - ex)[:6]), abs((x - ex)[6])))
    E = np.array(E); print("C", name, "| 速度", " ".join(f"{v:.2e}" for v in E[:, 0]), "傾き", np.round(np.log2(E[:-1, 0]/E[1:, 0]), 2), "| 位置", " ".join(f"{v:.2e}" for v in E[:, 1]), "傾き", np.round(np.log2(E[:-1, 1]/E[1:, 1]), 2))
eps = .3; U, G = basis(XX); w = wts(.3, 0); M = np.einsum("n,nid,njd->ij", w, U, U); g = np.einsum("nide,i->nde", G, y00)
pr = .5*(Kc(.3) @ kkt(M, C0, np.einsum("n,nid,nde,ne->i", w, U, g, theta(XX, y00, eps))))
v = []
for tau in (.02, .01, .005, .0025): v.append((step(x0, tau, eps, 0) - rk4(lambda x: rhs(x, eps, 0), tau, x0, 20))[6]/tau**2)
r1 = [2*b - a for a, b in zip(v, v[1:])]; r2 = [(4*b - a)/3 for a, b in zip(r1, r1[1:])]
print("C 1 歩の位置の外れ/τ²（θ 在り）", np.round(v, 6), "τ → 0 への外挿", np.round(r2, 6), f"式 ½K P(θ·∇y) = {pr:.6f}")

# ---- D：R^3、Z_± は 2 次元（入れ子でない）、y' = P(f - Ay)、g' = k.y。替わりは 1 回、両側とも前へ進む
def D():
    n1, n2 = np.array([1., .2, -.3]), np.array([.7, .6, .1]); Pm, Pp = [np.eye(3) - np.outer(n, n)/(n @ n) for n in (n1, n2)]
    A3 = np.array([[2., .5, -.3], [.5, 1.2, .4], [-.3, .4, 1.7]]); f = np.array([.5, 1., -.4]); k = np.array([.3, 1., .5]); y0 = Pm @ np.array([.2, 1., .6])
    aug = lambda P: np.block([[-P @ A3 @ P, np.zeros((3, 1)), (P @ f)[:, None]], [k[None, :], np.zeros((1, 2))], [np.zeros((1, 5))]])
    ts = .4371; T = 1.; zs = expm(aug(Pm)*ts) @ np.r_[y0, 0, 1]; ys = zs[:3]; g0 = -zs[3]; J = Pp @ ys; ex = expm(aug(Pp)*(T - ts)) @ np.r_[J, 0, 1]
    kap = np.r_[Pp @ (f - A3 @ J) - Pp @ Pm @ (f - A3 @ ys), k @ (J - ys)]; print(f"D g'の前後 {k @ ys:.3f} → {k @ J:.3f}、κ（速度の分） {np.linalg.norm(kap[:3]):.3f}、κ（位置の分） {kap[3]:.3f}")
    for n in (100, 101, 200, 400, 800, 1600):
        tau = T/n; y, g = y0.copy(), g0
        for _ in range(n):
            P = Pp if g + tau/2*(k @ y) > 0 else Pm; ym = np.linalg.solve(np.eye(3) + tau/2*P @ A3 @ P, P @ (y + tau/2*f)); g1 = g + tau*(k @ ym); y = (Pp if g1 > 0 else Pm) @ (2*ym - y); g = g1
        vt = ts/tau % 1; s = vt if vt < .5 else vt - 1; pd = s*(expm(aug(Pp)*(T - ts)) @ np.r_[kap, 0])[:4]; er = (np.r_[y, g] - ex[:4])/tau; print(f"D 歩 {n} ϑ={vt:.3f} 誤差/τ 速度 {np.round(er[:3], 4)} 位置 {er[3]:.4f} ｜式 {np.round(pd[:3], 4)} {pd[3]:.4f}")
D()

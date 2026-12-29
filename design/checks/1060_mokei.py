"""#1060 の小さい独立の模型 2 つ。CREST の台本は読まない・呼ばない。CREST の走りではない（数は模型の中だけの物）。
G：相は半径 1 の円板 1 つ、中心 (c, 0)、c' = K.a（曲線の写し）。速度は多項式の流れ関数。Θ は 190 の 8 節の式を、この模型のために書き直した物
C：#1033 の模型 C と同じ作り（周期の箱、三角の流れ関数、動く拘束 1 本、Θ は陽の場）。拘束が動く分の照らし
使い方：python 1060_mokei.py G0 | G | C | T0 | T <置き方>   出力は標準出力に JSON 1 行ずつ"""
import sys, json, signal, numpy as np
signal.alarm(34); np.set_printoptions(precision=6, linewidth=200)
W, NS = .5, 64; P = np.arange(NS)*2*np.pi/NS; KF = np.fft.fftfreq(NS, 1/NS); KF[NS//2] = 0
def out(**k): print(json.dumps({a: (np.round(b, 8).tolist() if isinstance(b, np.ndarray) else (round(b, 8) if isinstance(b, float) else b)) for a, b in k.items()}, ensure_ascii=False), flush=True)
def rich(v):                                                    # v(τ) = D + c1 τ + c2 τ² + …、τ は半分ずつ
    v = [np.asarray(x) for x in v]; k = 1
    while len(v) > 1: v = [(2**k*b - a)/(2**k - 1) for a, b in zip(v, v[1:])]; k += 1
    return v[0]
def mid(x, f, n=60):
    X = x.copy()
    for _ in range(n):
        Y = x + f((x + X)/2); d = np.abs(Y - X).max(); X = Y
        if d < 2e-15: break
    return X
# ---------------- G：Θ（190 の 8 節の 1〜5）
class Th:
    """base: 基の曲線の標本（複素数、反時計回り）、e: 標本での法線の隙間。場 u = 流れ関数 E(p)χ(d) の回転"""
    def __init__(s, z, e, E0=None):
        s.z = z; s.F = np.fft.fft(z)/NS; d1 = s.ev(P, s.F, 1); ds = np.abs(d1); g = np.zeros(NS) if e is None else (e - (e*ds).sum()/ds.sum())*ds
        s.Fe = np.fft.fft(g)/NS; s.Fe[0] = 0; s.FE = np.zeros_like(s.Fe); j = KF != 0; s.FE[j] = s.Fe[j]/(1j*KF[j]); s.FE[0] = 0 if E0 is None else E0; s.n = -1j*d1/ds
    def ev(s, p, F, d=0): return (np.exp(1j*np.outer(p, KF)) @ (F*(1j*KF)**d))
    def foot(s, x):
        p = P[np.abs(x[:, None] - s.z[None, :]).argmin(1)].copy()
        for _ in range(8):
            q, a, b = s.ev(p, s.F) - x, s.ev(p, s.F, 1), s.ev(p, s.F, 2); dp = (np.conj(q)*a).real/(np.abs(a)**2 + (np.conj(q)*b).real); p = p - np.clip(dp, -.1, .1)
            if np.abs(dp).max() < 1e-14: break
        return p
    def __call__(s, x):
        o = np.zeros(len(x), complex); m = np.abs(x[:, None] - s.z[None, :]).min(1) < 1.1*W
        if not m.any(): return o
        p = s.foot(x[m]); X, a, b = s.ev(p, s.F), s.ev(p, s.F, 1), s.ev(p, s.F, 2); r = np.abs(a); t = a/r; n = -1j*t; k = (np.conj(a)*b).imag/r**3; d = (np.conj(n)*(x[m] - X)).real
        q = np.clip(1 - (d/W)**2, 0, None); o[m] = s.ev(p, s.Fe).real/r*q**3/(1 + k*d)*n + 6*d/W**2*q**2*s.ev(p, s.FE).real*t; return o
def gapG(z, n, c): q = z - c; b = (np.conj(q)*n).real; return -b + np.sqrt(b*b - (np.abs(q)**2 - 1))      # 標本 z から法線 n に沿って、中心 c の円まで
def theta_now(z, c, nrep, xs):                                  # 今の作り：基は像の曲線
    for _ in range(nrep): G = Th(z, None); G = Th(z, gapG(z, G.n, c)); xs = mid(xs, G); z = mid(z, G)
    return xs
def theta_new(z, c, nrep, xs):                                  # イ2：基は行き先の円（中心 c）。隙間は円の法線に沿って像まで
    b = c + np.exp(1j*P); n = np.exp(1j*P)
    for _ in range(nrep):
        S = Th(z, None); p = P.copy(); d = np.zeros(NS)
        for _ in range(12):
            r = S.ev(p, S.F) - b - d*n; a = S.ev(p, S.F, 1); det = a.imag*n.real - a.real*n.imag; dp = -(r.imag*n.real - r.real*n.imag)/det; p = p + dp; d = d + (np.conj(n)*(r + a*dp)).real
        G = Th(b, -d); xs = mid(xs, G); z = mid(z, G)
    return xs
# 速度：流れ関数の単項式 {(i,j): 係数}
def D(p, k):
    o = {}
    for (i, j), v in p.items():
        if (i, j)[k]: o[(i - (k == 0), j - (k == 1))] = v*(i, j)[k]
    return o
def val(p, x): return sum((v*x.real**i*x.imag**j for (i, j), v in p.items()), np.zeros(len(x)))
IZ6 = {(5, 1): 6., (3, 3): -20., (1, 5): 6.}                    # Im z^6
class G:
    def __init__(s, psi, K, A, F, kap):
        s.psi = psi; s.K, s.A, s.F, s.kap, s.m = np.array(K, float), np.diag(np.array(A, float)), np.array(F, float), kap, len(psi)
        s.v = [(D(p, 1), {k: -a for k, a in D(p, 0).items()}) for p in psi]; s.g = [[(D(q, 0), D(q, 1)) for q in v] for v in s.v]
        gl, gw = np.polynomial.legendre.leggauss(12); r = np.r_[(1 - W)*(gl + 1)/2, 1 - W + W*(gl + 1)/2]; w = np.r_[(1 - W)*gw/2, W*gw/2]*r; na = 40; ph = 2*np.pi*np.arange(na)/na
        s.X0 = np.outer(r, np.exp(1j*ph)).ravel(); s.w = np.outer(w, np.full(na, 2*np.pi/na)).ravel()
    def B(s, x): return np.stack([val(a, x) + 1j*val(b, x) for a, b in s.v], 1)
    def ad(s, u, a, x):                                         # (u.grad) y
        o = np.zeros(len(x), complex)
        for ai, (gu, gv) in zip(a, s.g): o = o + ai*(u.real*val(gu[0], x) + u.imag*val(gu[1], x) + 1j*(u.real*val(gv[0], x) + u.imag*val(gv[1], x)))
        return o
    def dot(s, f, B): return (np.conj(B)*(f*s.w)[:, None]).real.sum(0)
    def gram(s, B): return np.einsum("n,ni,nj->ij", s.w, B.conj(), B).real
    def gam(s, a, c): z = c + np.exp(1j*P); q = (s.K @ a) - s.B(z) @ a; return (np.conj(np.exp(1j*P))*q).real, (np.conj(1j*np.exp(1j*P))*q).real
    def th(s, a, c): return Th(c + np.exp(1j*P), s.gam(a, c)[0])
    def rhs(s, x):
        a, c = x[:-1], x[-1]; X = c + s.X0; B = s.B(X); y = B @ a; return np.r_[np.linalg.solve(s.gram(B), s.F - s.A @ a - s.kap*c*s.K - s.dot(s.ad(y + s.th(a, c)(X), a, X), B)), s.K @ a]
    def z(s, a, c): X = c + s.X0; B = s.B(X); return np.linalg.solve(s.gram(B), s.dot(s.ad(s.th(a, c)(X), a, X), B))
    def exact(s, x, T, n=2):
        k = T/n
        for _ in range(n): a = s.rhs(x); b = s.rhs(x + k/2*a); c = s.rhs(x + k/2*b); d = s.rhs(x + k*c); x = x + k/6*(a + 2*b + 2*c + d)
        return x
    def step(s, x, tau, mode, nrep=2, info=False):
        a0, c0 = x[:-1], x[-1]; sg = tau/2; X = c0 + s.X0; V0 = s.B(X) @ a0; z0 = c0 + np.exp(1j*P); y0 = lambda q: sg*(s.B(q) @ a0); xs = np.r_[X, z0]; n = len(X)
        if mode in ("I1", "I2"): xs = mid(xs, Th(z0, sg*s.gam(a0, c0)[0]))
        h = mid(xs, y0); Xh = h[:n]; ct = c0 + sg*(s.K @ a0)
        if mode == "A": Xh = theta_now(h[n:], ct, nrep, Xh)
        Bh = s.B(Xh); Mh = s.gram(Bh); r = s.dot(V0, Bh) + sg*s.F; zc = s.z(a0, c0) if mode == "U" else np.zeros(s.m)     # c1 = c0 + τK(am - σ zc)、ḡ = kap(c0+c1)/2
        am = np.linalg.solve(Mh + sg*s.A + sg*s.kap*tau/2*np.outer(s.K, s.K), r - sg*s.kap*s.K*(c0 - tau/2*sg*(s.K @ zc))); c1 = c0 + tau*(s.K @ (am - sg*zc))
        f = mid(xs, lambda q: tau*(s.B(q) @ am)); X1 = (theta_new if mode == "I2" else theta_now)(f[n:], c1, nrep, f[:n]) if mode != "N" else f[:n]
        B1 = s.B(X1); R = 2*(Bh @ am) - V0; a1 = np.linalg.solve(s.gram(B1), s.dot(R, B1))
        if info: e = lambda V, c: .5*float(s.w @ np.abs(V)**2) + s.kap*c*c/2; return np.r_[a1, c1], e(B1 @ a1, c1) - e(V0, c0) + tau*(am @ s.A @ am) - tau*(s.F @ am), .5*float(s.w @ np.abs(R - B1 @ a1)**2), zc
        return np.r_[a1, c1]
    def formula(s, x):                                          # 紙の 4 節の式。曲線の形の微分は中心差分
        a, c = x[:-1], x[-1]; X = c + s.X0; B = s.B(X); M = s.gram(B); y = B @ a; z0 = c + np.exp(1j*P); n0 = np.exp(1j*P); ga, gt = s.gam(a, c); T = Th(z0, ga); th = T(X); de = 1e-3; F = s.rhs(x)
        def Gd(V, q): Vb = V(z0); return (Th(z0 + de*Vb, ga)(q) - Th(z0 - de*Vb, ga)(q))/(2*de)          # 曲線を V で運び、隙間の値は物質の点に付けて運ぶ
        yf = lambda q: s.B(q) @ a; My = lambda q: (T(q + de*yf(q)) - T(q - de*yf(q)))/(2*de) - s.ad(T(q), a, q) + Gd(yf, q); Mt = lambda q: Gd(T, q)
        def close(f):                                           # 曲線の上の法線の成分を 𝒢[e*] で消す
            G1 = Th(z0, -(np.conj(n0)*f(z0)).real); return f(X) + G1(X)
        mark = (ga*gt).mean()/2; mk = Th(z0, None, E0=mark)(X); xA = close(lambda q: .5*(My(q) - Mt(q))) + mk; xI = close(lambda q: -.25*Mt(q)) + mk; one = Th(z0, .5*ga**2)(X)
        Pi = lambda f: np.linalg.solve(M, s.dot(f, B)); gy = s.ad(th, a, X); z = Pi(gy); thz = Th(z0, s.gam(z, c)[0])(X); thu = Th(z0, -(np.conj(n0)*(s.B(z0) @ z)).real)(X)
        dv = lambda u: np.stack([s.ad(u, np.eye(s.m)[i], X) for i in range(s.m)], 1); perp = gy - B @ z
        br = .5*np.linalg.solve(M, s.dot(B @ (F[:-1] + z) + s.ad(y, a, X), dv(th)) - s.A @ z - s.dot(perp, dv(y + th)))
        E = lambda xi: -Pi(s.ad(xi, a, X)); zc = s.K @ z; o = {"N2": np.r_[br + E(xA + .5*(B @ z + thz)), .5*zc], "N1": np.r_[br + E(xA + .5*(B @ z + thz) - one), .5*zc], "A2": np.r_[E(xA), 0], "A1": np.r_[E(xA - one), 0], "U2": np.r_[br + E(xA + .5*(B @ z + thu)), 0], "I12": np.r_[E(xI), 0], "I22": np.zeros(s.m + 1)}
        return o, dict(num=.5*float(s.w @ np.abs(perp)**2), leak=-.5*s.kap*c*zc)
def oneG(s, x, modes, taus=(.04, .02, .01, .005)):
    f, e = s.formula(x); ex = [s.exact(x, t) for t in taus]; ref = np.linalg.norm(f["N2"])
    for md, nr in modes:
        v = rich([(s.step(x, t, "now" if md == "N" else md, nr) - y)/t**2 for t, y in zip(taus, ex)]); g = f[md + str(nr)]; out(model="G", mode=md, nrep=nr, D_1step=v, D_formula=g, diff_rel=float(np.linalg.norm(v - g)/ref))
    q = {md: [s.step(x, t, md if md != "N" else "now", 2, True) for t in taus] for md in ("N", "A", "U", "I1", "I2")}
    for md, r in q.items(): out(model="G", mode=md, energy_defect_tau2=rich([(b[1] + b[2])/t**2 for b, t in zip(r, taus)]).item(), formula=(e["leak"] if md == "U" else 0.), Dnum_tau2=rich([b[2]/t**2 for b, t in zip(r, taus)]).item(), formula_Dnum=(e["num"] if md in ("N", "U") else 0.))
MODES = [("N", 2), ("N", 1), ("A", 2), ("A", 1), ("U", 2), ("I1", 2), ("I2", 2)]
gen = lambda: G([{(1, 1): 1.}, {(2, 0): .5, (0, 2): -.5}, {(2, 0): .5, (0, 2): .5}, {(0, 1): 1.}, {(3, 0): 1/3}], [.3, -.4, .2, .9, .5], [.3, .5, .2, .4, .6], [.2, -.1, .3, .1, -.2], .7)
xg = np.array([.5, -.3, .4, .3, .35, .25])
# ---------------- C
def modelC():
    m = 12; q = 2*np.pi*np.arange(m)/m; XX = np.stack([v.ravel() for v in np.meshgrid(q, q, indexing="ij")], 1); KV = np.array([[1, 0], [1, 0], [0, 1], [0, 1], [1, 1], [1, 1]], float); PH = np.array([0, 1, 0, 1, 0, 1])*np.pi/2; w = 1/len(XX)
    def basis(X): s = X @ KV.T + PH; J = np.stack([KV[:, 1], -KV[:, 0]], 1); return np.cos(s)[:, :, None]*J, -np.sin(s)[:, :, None, None]*J[None, :, :, None]*KV[None, :, None, :]
    Cc = lambda c: np.array([1., np.sin(c), .5*np.cos(c), .3, .2*np.sin(2*c), .1]); dC = lambda c: np.array([0, np.cos(c), -.5*np.sin(c), 0, .4*np.cos(2*c), 0]); Kc = lambda c: np.array([.5, .3*np.cos(c), .4, -.2*np.sin(c), .3, .2])
    A = np.diag([1., .7, 1.2, .5, .9, .4]); F = np.array([.4, .3, -.2, .5, .1, -.3]); bt = np.array([.6, -.5, .8, .4, -.2, .3]); kt = np.array([2., 1.]); eps = .3
    theta = lambda X, y: eps*(bt @ y)*np.cos(X @ kt)[:, None]*np.array([kt[1], -kt[0]]); vel = lambda X, y: np.einsum("nid,i->nd", basis(X)[0], y)
    def kkt(M, Cr, r, s=0.): return np.linalg.solve(np.block([[M, Cr[:, None]], [Cr[None, :], np.zeros((1, 1))]]), np.r_[r, s])[:6]
    U, Gr = basis(XX); M = w*np.einsum("nid,njd->ij", U, U); ad = lambda u, y: np.einsum("nide,i,ne->nd", Gr, y, u); dot = lambda f, B: w*np.einsum("nid,nd->i", B, f)
    def rhs(x): y, c = x[:6], x[6]; cd = Kc(c) @ y; return np.r_[kkt(M, Cc(c), F - A @ y - dot(ad(vel(XX, y) + theta(XX, y), y), U), -(dC(c) @ y)*cd), cd]
    def exact(x, T, n=4):
        k = T/n
        for _ in range(n): a = rhs(x); b = rhs(x + k/2*a); c = rhs(x + k/2*b); d = rhs(x + k*c); x = x + k/6*(a + 2*b + 2*c + d)
        return x
    zz = lambda y, c: kkt(M, Cc(c), dot(ad(theta(XX, y), y), U))
    def step(x, tau, md):
        y0, c0 = x[:6], x[6]; sg = tau/2; X0 = mid(XX, lambda X: sg*theta(X, y0)) if md == "I" else XX; V0 = vel(XX, y0); cm = c0 + sg*(Kc(c0) @ y0); Xh = mid(X0, lambda X: sg*vel(X, y0))
        if md == "A": Xh = mid(Xh, lambda X: sg*theta(X, y0))
        Bh = basis(Xh)[0]; ym = kkt(w*np.einsum("nid,njd->ij", Bh, Bh) + sg*A, Cc(cm), dot(V0, Bh) + sg*F); c1 = c0 + tau*(Kc(cm) @ (ym - (sg*zz(y0, c0) if md == "U" else 0))); X1 = mid(X0, lambda X: tau*vel(X, ym)); X1 = mid(X1, (lambda X: sg*theta(X, 2*ym - y0)) if md == "I" else (lambda X: tau*theta(X, ym))); B1 = basis(X1)[0]
        return np.r_[kkt(w*np.einsum("nid,njd->ij", B1, B1), Cc(c1), dot(2*np.einsum("nid,i->nd", Bh, ym) - V0, B1)), c1]
    y = np.array([.6, -.4, .7, .5, -.3, .8]); C0 = Cc(.3); y = y - C0*(C0 @ y)/(C0 @ C0); x = np.r_[y, .3]; Fx = rhs(x); cd = Fx[6]; u, th = vel(XX, y), theta(XX, y); de = 1e-4
    com = .5*((theta(XX + de*u, y) - theta(XX - de*u, y))/(2*de) - ad(th, y)); z = zz(y, .3); gy = ad(th, y); perp = gy - np.einsum("nid,i->nd", U, z); MC = np.linalg.solve(M, C0); lift = lambda s: -MC*s/(C0 @ MC)
    dv = [lift((dC(.3)[i])*cd) for i in range(6)]                 # δv[ċ] は、v ∈ Z で線形に広げた 1 つの選び
    b2 = np.array([(w*(np.einsum("nid,i->nd", U, Fx[:6] + z) + ad(u, y))*ad(th, np.eye(6)[i])).sum() - A[i] @ z - (w*perp*(ad(u + th, np.eye(6)[i]) + np.einsum("nid,i->nd", U, dv[i]))).sum() for i in range(6)])/2
    E = lambda xi, r=0: kkt(M, C0, r - dot(ad(xi, y), U)); xN = com + .5*(np.einsum("nid,i->nd", U, z) + theta(XX, z)); Dc = .5*(Kc(.3) @ z)
    f = {"now": np.r_[E(xN, b2) + lift((dC(.3) @ y)*Dc), Dc], "A": np.r_[E(com), 0], "U": np.r_[E(xN, b2), 0], "I": np.zeros(7)}; ref = np.linalg.norm(f["now"]); taus = (.04, .02, .01, .005); ex = [exact(x, t) for t in taus]
    for md in f: v = rich([(step(x, t, md) - q)/t**2 for t, q in zip(taus, ex)]); out(model="C", mode=md, D_1step=v, D_formula=f[md], diff_rel=float(np.linalg.norm(v - f[md])/ref))
if __name__ == "__main__":
    k = sys.argv[1]
    if k == "G0":                                                # 一番簡単な例：円板は止まり（K = 0）、y = (x, -y)。相手は 2 自由度 {xy, Im z^6}
        s = G([{(1, 1): 1.}, IZ6], [0, 0], [0, 0], [0, 0], 0.); x = np.array([1., 0, 0]); gl, gw = np.polynomial.legendre.leggauss(40); r = 1 - W + W*(gl + 1)/2; w = W*gw/2; d = r - 1; q = 1 - (d/W)**2; ch, cp = q**3, -6*d/W**2*q**2
        out(hand="今 w の成分 -(1/4)∫(χ'^2+4χ²/r²)r dr", value=float(-.25*(w @ ((cp**2 + 4*ch**2/r**2)*r)))); F = (.25 - r/8)*cp + (1 - 1/r)*ch; out(hand="ア v の成分 -10∫F r^5 dr", value=float(-10*(w @ (F*r**5)))); out(hand="イ1 v の成分 -10∫(χ'/16+(1-1/r)χ/4) r^5 dr", value=float(-10*(w @ ((cp/16 + (1 - 1/r)*ch/4)*r**5)))); oneG(s, x, MODES)
    if k == "G": oneG(gen(), xg, MODES)
    if k == "C": modelC()
    if k == "T0":                                                # G0 の例（半離散の解は動かない）で (ア)：外れ ÷ τ が 0 でない値に寄るか
        s = G([{(1, 1): 1.}, IZ6], [0, 0], [0, 0], [0, 0], 0.); x0 = np.array([1., 0, 0]); T = .5; e = []
        for n in (5, 10, 20):
            x = x0.copy()
            for _ in range(n): x = s.step(x, T/n, "A")
            e.append(x - x0)
        e = np.array(e); out(model="G0", mode="A", T=T, err=e, err_over_tau=np.linalg.norm(e, axis=1)/(T/np.array([5, 10, 20])), slope=np.log2(np.linalg.norm(e[:-1], axis=1)/np.linalg.norm(e[1:], axis=1)))
    if k == "T":                                                 # 一定の時間まで：傾きだけ
        s = gen(); T = .8; ex = s.exact(xg, T, 16)
        for md in sys.argv[2:]:                                  # 1 回に 1 つか 2 つ
            e = []
            for n in (5, 10, 20, 40):
                x = xg.copy()
                for _ in range(n): x = s.step(x, T/n, md)
                e.append(np.abs(x - ex)[[0, 1, 2, 3, 4, 5]])
            e = np.array(e); ev = np.linalg.norm(e[:, :5], axis=1); out(model="G", mode=md, T=T, err_y=ev, slope_y=np.log2(ev[:-1]/ev[1:]), err_c=e[:, 5], slope_c=np.log2(e[:-1, 5]/e[1:, 5]))

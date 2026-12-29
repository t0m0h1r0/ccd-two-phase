"""#1060 V 検証の副の小さい模型。1 歩の外れ (Phi_tau - phi_tau)/tau^2 の外挿と、紙 V_1060_kotae.md の式を比べる。
周期の箱 [0,2pi)^2、三角の流れ関数、界面はグラフ z = eta(x)（x の少ない波）、Theta は Psi = E(x) chi(z - 底の曲線(x))（足は縦に取る：CREST の一番近い足を簡単にした物）。
点は毎歩同じ格子（重み Wt）。Wt = 1 なら ell = 0、Wt が一定でなければ ell(g) = <g (u.grad)Wt/Wt>。使い方：python V_1060_mokei.py T1|T2|T2q"""
import sys, numpy as np
PI = np.pi; NX = 64; xg = np.arange(NX)*2*PI/NX; kf = np.fft.fftfreq(NX, 1/NX); kf[NX//2] = 0
case = sys.argv[1]
if case == "T1":
    MODES = [("c", 1, 1), ("c", 3, 0)]; KC = [5]; NU = 0.; KS = 0.; CON = False; n = 32; ETA0 = 0.
    CH = [lambda d: (1 + np.cos(d))/2, lambda d: -np.sin(d)/2, lambda d: -np.cos(d)/2, lambda d: np.sin(d)/2]
    c0, y0 = np.zeros(2), np.array([1., 0.]); Wf = lambda x, z: 1 + 0*x; gW = lambda x, z: np.stack([0*x, 0*x], 1)
else:
    MODES = [("c", 1, 0), ("s", 1, 0), ("c", 0, 1), ("s", 0, 1), ("c", 1, 1), ("s", 1, 1), ("c", 1, -1), ("s", 2, 1), ("c", 2, -1), ("c", 3, 0), ("U", 0, 0), ("V", 0, 0)]; KC = [1]; NU = .1; KS = 1.; CON = True; n = 40; ETA0 = .4
    a = 2.; X0 = lambda d: np.exp(a*(np.cos(d) - 1))
    CH = [X0, lambda d: -a*np.sin(d)*X0(d), lambda d: (a*a*np.sin(d)**2 - a*np.cos(d))*X0(d), lambda d: (a*np.sin(d) + 3*a*a*np.sin(d)*np.cos(d) - a**3*np.sin(d)**3)*X0(d)]
    c0 = np.array([.3, -.2]); r = np.random.default_rng(1060); y0 = .3*r.standard_normal(len(MODES))
    if case == "T2": Wf = lambda x, z: 1 + 0*x; gW = lambda x, z: np.stack([0*x, 0*x], 1)
    else: Wf = lambda x, z: 1 + .3*np.cos(x) + .2*np.sin(z + x); gW = lambda x, z: np.stack([-.3*np.sin(x) + .2*np.cos(z + x), .2*np.cos(z + x)], 1)
m = len(MODES); g1 = np.arange(n)*2*PI/n; xq = np.stack([a_.ravel() for a_ in np.meshgrid(g1, g1, indexing="ij")], 1); wq = Wf(*xq.T)/len(xq); gWq = gW(*xq.T)/len(xq)
def basis(p, grad=False):
    x, z = p.T; V = np.zeros((len(x), 2, m)); G = np.zeros((len(x), 2, 2, m))
    for i, (t, k, l) in enumerate(MODES):
        s, c = np.sin(k*x + l*z), np.cos(k*x + l*z)
        if t == "U": V[:, 0, i] = 1
        elif t == "V": V[:, 1, i] = 1
        else:
            f, df = (s, c) if t == "c" else (-c, s)
            for j, q in enumerate((l, -k)): V[:, j, i] = q*f; G[:, j, 0, i] = q*k*df; G[:, j, 1, i] = q*l*df
    return (V, G) if grad else V
A_ = np.diag([0. if t in "UV" else .5*(k*k + l*l)**2 for t, k, l in MODES])*NU       # 粘性の形（箱の平均）
dot = lambda f, g: np.einsum("q,qj,qj...->...", wq, f, g)
gram = lambda B: np.einsum("q,qji,qjk->ik", wq, B, B)
adv = lambda u, G: np.einsum("qd,qjd...->qj...", u, G)                                # (u.grad) f
def ser(F, x, d=0): return (np.exp(1j*np.outer(x, kf)) @ (F*(1j*kf)**d)).real            # F = fft/NX
ft = lambda f: np.fft.fft(f)/NX
def integ(s): F = ft(s); o = np.zeros_like(F); j = kf != 0; o[j] = F[j]/(1j*kf[j]); return o
def eta(c, d=0):
    o = np.full(NX, ETA0 if d == 0 else 0.)
    for i, k in enumerate(KC): o = o + ((1j*k)**d*(c[2*i] - 1j*c[2*i + 1])*np.exp(1j*k*xg)).real
    return o
def proj(s): return np.array([2/NX*(s @ f(k*xg)) for k in KC for f in (np.cos, np.sin)])
def rot(FE, Fb, p, j=0, grad=False):
    """Psi = E(x) CH[j](z - b(x)) の回転 (-Psi_z, Psi_x)"""
    x, z = p.T; E, E1, b, b1 = ser(FE, x), ser(FE, x, 1), ser(Fb, x), ser(Fb, x, 1); d = z - b; X, X1 = CH[j](d), CH[j + 1](d); v = np.stack([-E*X1, E1*X - E*X1*b1], 1)
    if not grad: return v
    E2, b2, X2 = ser(FE, x, 2), ser(Fb, x, 2), CH[j + 2](d); G = np.zeros((len(x), 2, 2)); G[:, 0, 0] = -E1*X1 + E*X2*b1; G[:, 0, 1] = -E*X2; G[:, 1, 0] = E2*X - 2*E1*X1*b1 + E*X2*b1**2 - E*X1*b2; G[:, 1, 1] = E1*X1 - E*X2*b1
    return v, G
def Kst(c): B = basis(np.stack([xg, eta(c)], 1)); S = B[:, 1] - B[:, 0]*eta(c, 1)[:, None]; return np.stack([proj(S[:, i]) for i in range(m)], 1), S
def Cc(c): B = basis(np.stack([xg, eta(c)], 1)); return (((1 + .5*np.cos(xg))[:, None]*(B[:, 0] + B[:, 1]*eta(c, 1)[:, None])).mean(0))[None]
def dC(c, cd): h = 1e-3; return (8*(Cc(c + h*cd) - Cc(c - h*cd)) - (Cc(c + 2*h*cd) - Cc(c - 2*h*cd)))/(12*h)
def Zc(c): return np.linalg.svd(Cc(c))[2][1:].T if CON else np.eye(m)
fU = lambda c: -KS*c*(1 + c @ c)
def gapE(c, y): K, S = Kst(c); g = eta(K @ y) - ETA0 - S @ y; return integ(g), g, S @ y, K
B0, G0 = basis(xq, True); M0 = gram(B0)
def rhs(c, y):
    E, g, s, K = gapE(c, y); u = B0 @ y + rot(E, ft(eta(c)), xq); cd = K @ y; R = -A_ @ y + K.T @ fU(c) - dot(adv(u, G0 @ y), B0)
    if not CON: return cd, np.linalg.solve(M0, R)
    C = Cc(c); L = np.block([[M0, C.T], [C, np.zeros((1, 1))]]); return cd, np.linalg.solve(L, np.r_[R, -dC(c, cd) @ y])[:m]
def sd(c, y, T, k=8):
    h = T/k; f = lambda x: np.concatenate(rhs(x[:len(c)], x[len(c):])); x = np.r_[c, y]
    for _ in range(k): a1 = f(x); a2 = f(x + h/2*a1); a3 = f(x + h/2*a2); a4 = f(x + h*a3); x = x + h/6*(a1 + 2*a2 + 2*a3 + a4)
    return x
def mid(f, p, t):
    X = p.copy()
    for _ in range(60):
        Xn = p + t*f((p + X)/2); ch = np.abs(Xn - X).max(); X = Xn
        if ch < 1e-15: break
    return X
def graph(P):
    """標本 P（x = p + 周期）の曲線を xg の上のグラフに"""
    FX, FZ = ft(P[:, 0] - xg), ft(P[:, 1]); p = xg.copy()
    for _ in range(20): p = p - (p + ser(FX, p) - xg)/(1 + ser(FX, p, 1))
    return ser(FZ, p)
def fit(P, c, X, base=None):
    """P の曲線を Gamma(c) に重ねる。底は毎回の像の曲線（今の Theta）、base を渡せばその曲線"""
    for _ in range(12):
        b = graph(P); g = eta(c) - b
        if np.abs(g - g.mean()).max() < 1e-14: break
        E = integ(g); F = ft(b if base is None else base); f = lambda q: rot(E, F, q); P, X = mid(f, P, 1.), mid(f, X, 1.)
    return X
def step(c, y, tau, var):
    s = tau/2; K0, _ = Kst(c); ct = c + s*(K0 @ y); V0 = B0 @ y; G = np.stack([xg, eta(c)], 1); f0 = lambda p: basis(p) @ y; E, g, _, _ = gapE(c, y); th = lambda p: rot(E, ft(eta(c)), p)
    st = xq; Gs = G
    if var[:1] == "I": st, Gs = mid(th, xq, s), mid(th, G, s)                       # (I)：前の半分（率 x tau/2、底は c0）
    Xh = mid(f0, st if var in ("Ig", "Ic") else xq, s)                              # I1：半歩の点は前の半分を見ない
    if var == "A": Xh = fit(mid(f0, G, s), ct, Xh)
    Bh = basis(Xh); Km, _ = Kst(ct); Z = Zc(ct); L = Z.T @ (gram(Bh) + s*A_) @ Z; r0 = dot(V0, Bh); dy = np.zeros(m)
    if var == "U": Z0 = Zc(c); dy = s*Z0 @ np.linalg.solve(Z0.T @ M0 @ Z0, Z0.T @ dot(adv(th(xq), G0 @ y), B0))
    c1 = c
    for _ in range(60):
        ym = Z @ np.linalg.solve(L, Z.T @ (r0 + s*Km.T @ fU((c + c1)/2))); cn = c + tau*Km @ (ym - dy); ch = np.abs(cn - c1).max(); c1 = cn
        if ch < 1e-16: break
    fm = lambda p: basis(p) @ ym; X = fit(mid(fm, Gs, tau), c1, mid(fm, st, tau), eta(c1) if var == "Ic" else None); B1 = basis(X); Z1 = Zc(c1)
    return np.r_[c1, Z1 @ np.linalg.solve(Z1.T @ gram(B1) @ Z1, Z1.T @ dot(2*Bh @ ym - V0, B1))]
def formula(c, y):
    E, g, sy, K = gapE(c, y); Fb = ft(eta(c)); Gp = np.stack([xg, eta(c)], 1); th, gth = rot(E, Fb, xq, 0, True); Y, gY = B0 @ y, G0 @ y; w = adv(th, gY); Z = Zc(c); MZ = Z.T @ M0 @ Z
    P = lambda R: Z @ np.linalg.solve(MZ, Z.T @ R); Pw = P(dot(w, B0)); Qw = w - B0 @ Pw; cd, yt = rhs(c, y); u = Y + th; Dt = B0 @ yt + adv(u, gY); e1 = eta(c, 1)
    def delta(V, dc):                                                               # 曲線が dc で動く時の、Z の元 V の替わり（Z に直交する分）
        if not CON: return 0*V
        C = Cc(c); H = np.linalg.solve(M0, C.T); return -H @ np.linalg.solve(C @ H, dC(c, dc) @ V)
    Lc = lambda s: rot(integ(s), Fb, xq); tr = lambda f: f[:, 1] - f[:, 0]*e1       # tr：曲線の上のグラフの速さ
    Bc, Gc = basis(Gp, True); tc, gtc = rot(E, Fb, Gp, 0, True); com = lambda a, ga, b, gb: adv(a, gb) - adv(b, ga)
    dL = lambda G_, p: rot(ft(-ser(E, xg)*G_), Fb, p, 1)                             # dL_c[z]gamma（L_c の像を除いて）。G_ = z のグラフの速さ
    eA = .5*(dL(sy - g, xq) + com(Y, gY, th, gth)); eAc = .5*(dL(sy - g, Gp) + com(Bc @ y, Gc @ y, tc, gtc)); eA = eA - Lc(tr(eAc)); eG = -.25*dL(g, xq)
    PwF = B0 @ Pw; sP = tr(Bc @ Pw); full = .5*(PwF + Lc(eta(K @ Pw) - ETA0 - sP)); half = .5*(PwF - Lc(sP))
    R = dot(Dt, adv(th, G0)) - dot(Qw, adv(Y + 2*th, G0)) - dot(Qw, B0) @ delta(np.eye(m), cd) - A_ @ Pw; stage = .5*P(R)
    ell = np.einsum("q,qj,qji->i", np.einsum("qd,qd->q", u, gWq), Dt, B0); q = P(ell); Dc = .5*K @ Pw; z = 0*Dc; O = {}
    for v, dc, e, on in (("now", Dc, full + eA, 1), ("A", z, eA, 0), ("I1", Dc, full + eG, 1), ("Ig", z, eG, 0), ("Ic", z, 0*eG, 0), ("U", z, half + eA, 1)):
        O[v] = (np.r_[dc, delta(y, dc) - P(dot(adv(e, gY), B0)) + on*stage], np.r_[z, .5*q])
    return O
if CON: Z = Zc(c0); y0 = Z @ (Z.T @ y0)
F = formula(c0, y0); nc = len(c0); T = [.04, .02, .01]; ref = [sd(c0, y0, t) for t in T]; np.set_printoptions(precision=5, linewidth=200, suppress=False)
print("case", case, "n", n, "m", m, "tau", T)
for v, (Dth, Dq) in F.items():
    d = [(step(c0, y0, t, v) - r_)/t**2 for t, r_ in zip(T, ref)]; D = (d[0] - 6*d[1] + 8*d[2])/3; f = Dth + Dq
    print(f"{v:4s} |D_c| num {np.linalg.norm(D[:nc]):.4e} eq {np.linalg.norm(f[:nc]):.4e} | |D_y| num {np.linalg.norm(D[nc:]):.6e} eq {np.linalg.norm(f[nc:]):.6e} (theta {np.linalg.norm(Dth[nc:]):.4e}, q/2 {np.linalg.norm(Dq):.4e}) | max|num-eq| c {np.abs(D - f)[:nc].max():.1e} y {np.abs(D - f)[nc:].max():.1e}")
    if case == "T1": print("     D_y num", D[nc:], "eq", f[nc:])

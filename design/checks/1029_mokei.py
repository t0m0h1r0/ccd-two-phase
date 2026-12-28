"""#1029：κ の独立の模型。ノート 190 の 2〜5 節の定義（φ̃・相ごとの流れ関数・結び・跳びの積率・K*）を、字から新しく書いた物。CREST の台本・状態は読まない。
190 と違う所：①質量と粘性の積分は、線積分（Green）でほぼぴったりにする（点の則の外れと、替わりの前後の点の並びの差を入れない）②Θ は入れない ③γ = 0
④曲線は円の係数の 5 次スプライン。1 つの格子の角 p を通る位置 c_* に置き、その前後の表 Z_-・Z_+ を同じ c_* で比べる。使い方：1029_mokei.py scale|op"""
import sys, numpy as np
G = {}
def gauss(n):
    if n not in G: g, w = np.polynomial.legendre.leggauss(n); G[n] = ((g + 1)/2, w/2)
    return G[n]
V = {-3: (0, 0, 0), -2: (1/90, 1/20, 11/60), -1: (2/9, 2/5, 4/15), 0: (8/15, 0, -9/10), 1: (2/9, -2/5, 4/15), 2: (1/90, -1/20, 11/60), 3: (0, 0, 0)}
def herm(a, b):                                                   # 両端の値・1 階・2 階を満たす 5 次式（t の昇べき）
    H = np.array([[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 2, 0, 0, 0], [1]*6, [0, 1, 2, 3, 4, 5], [0, 0, 2, 6, 12, 20]], float); return np.linalg.solve(H, np.r_[a, b])
PC = np.stack([herm(V[2 - a], V[3 - a]) for a in range(6)])       # セルの中 t ∈ [0,1) で、節点 a - 2 の基底 = φ̃(t + 2 - a)
def phi(t, d=0):
    p = PC.copy()
    for _ in range(d): p = p[:, 1:]*np.arange(1, p.shape[1])
    return np.stack([np.polynomial.polynomial.polyval(t, q) for q in p], -1)
def pphi(s, m, Nc, d=0):                                          # φ̃(σ - m)、周期
    x = (s - m + Nc/2) % Nc - Nc/2; out = np.zeros_like(x); i = np.floor(x).astype(int); ok = (i >= -3) & (i < 3); t = x[ok] - i[ok]; out[ok] = phi(t, d)[np.arange(len(t)), 2 - i[ok]]; return out
def make_c(ctr, R, Nc):
    sy = V[0][0] + 2*sum(V[k][0]*np.cos(2*np.pi*k/Nc) for k in (1, 2)); return ctr + R/sy*np.exp(2j*np.pi*np.arange(Nc)/Nc)
def ev(c, s, d=0):
    Nc = len(c); i = np.floor(s).astype(int); f = phi(s - i, d); return sum(f[..., a]*c[(i + a - 2) % Nc] for a in range(6))
class Geo:
    """曲線 c と格子 N：片、切れたセル、相ごとの積分の点（符号つきの重み）"""
    def __init__(g, c, N):
        g.c, g.N, Nc = c, N, len(c); h = 1/N; cr = []
        for j in range(Nc):
            q = sum(PC[a]*c[(j + a - 2) % Nc] for a in range(6))
            for comp, ax in ((q.real, 0), (q.imag, 1)):
                v = np.polynomial.polynomial.polyval(np.linspace(0, 1, 33), comp)
                for k in range(int(np.floor(v.min()*N)), int(np.ceil(v.max()*N)) + 1):
                    p = comp.copy(); p[0] -= k*h; r = np.roots(p[::-1]); r = r[abs(r.imag) < 1e-9].real
                    for t in r[(r >= 0) & (r < 1)]: cr.append((j + t, ax, k))
        br = np.unique(np.r_[np.arange(2*Nc)/2, [x[0] for x in cr], Nc]); br = br[np.r_[True, np.diff(br) > 1e-9]]; g.pc = list(zip(br[:-1], br[1:]))
        g.key = [(int(np.floor(z.real*N)), int(np.floor(z.imag*N))) for z in (ev(c, np.array([(a + b)/2]))[0] for a, b in g.pc)]; g.cut = set(g.key)
        gs, ws = gauss(30); gx, wx = gauss(8); I, T, S_, Wt = [], [], [], []
        for (a, b), (i, k) in zip(g.pc, g.key):
            s = a + (b - a)*gs; z = ev(c, s); dy = ev(c, s, 1).imag*(b - a)*ws; tx = z.real*N - i; ty = z.imag*N - k
            I.append(np.tile([i, k], (30*8, 1))); T.append((tx[:, None]*gx).ravel()); S_.append(np.repeat(ty, 8)); Wt.append((dy[:, None]*tx[:, None]*h*wx).ravel())
        yc = {}
        for s, ax, k in cr:
            if ax == 0: yc.setdefault(k, []).append(ev(c, np.array([s]))[0].imag)
        for (i, k) in g.cut:                                      # 右の辺のうち L の中の分
            y = np.sort(yc.get(i + 1, [])); bs = np.r_[k*h, y[(y > k*h) & (y < (k + 1)*h)], (k + 1)*h]
            for a, b in zip(bs[:-1], bs[1:]):
                if b - a > 1e-13 and (y < (a + b)/2).sum() % 2:
                    ty = (a + (b - a)*gx)*N - k; I.append(np.tile([i, k], (64, 1))); T.append(np.tile(gx, 8)); S_.append(np.repeat(ty, 8)); Wt.append((((b - a)*wx)[:, None]*h*wx).ravel())
        g.Lc = (np.concatenate(I), np.concatenate(T), np.concatenate(S_), np.concatenate(Wt)); ctr = c.mean(); X = (np.arange(N) + .5)*h
        g.full = {"L": set(), "H": set()}
        for i in range(N):
            for k in range(N):
                if (i, k) not in g.cut: g.full["L" if abs(X[i] + 1j*X[k] - ctr) < np.abs(c - ctr).mean() else "H"].add((i, k))
MAP = {}                                                          # 使う節点だけの番号（0：全部の番号 → 縮めた番号、n：数。終わりの 2 つは H の定数）
def bas(N, I, tx, ty, ph, grad=False):
    """速度の行（36 列）と列番号。grad なら (ux, uy, vx, vy)"""
    f0, g0, f1, g1 = phi(tx), phi(ty), phi(tx, 1), phi(ty, 1); o = lambda a, b: (a[:, :, None]*b[:, None, :]).reshape(len(tx), 36); a = np.arange(6)
    A = (I[:, :1] + a - 2) % N; B = (I[:, 1:] + a - 2) % N; col = (A[:, :, None]*N + B[:, None, :]).reshape(len(tx), 36) + (N*N if ph == "H" else 0); col = MAP[0][col]
    if not grad: return N*o(f0, g1), -N*o(f1, g0), col
    f2, g2 = phi(tx, 2), phi(ty, 2); return N*N*o(f1, g1), N*N*o(f0, g2), -N*N*o(f2, g0), -N*N*o(f1, g1), col
def pts(g, ph):
    N = g.N; gx, w = gauss(8); t = (np.repeat(gx, 8), np.tile(gx, 8), np.outer(w, w).ravel()/N/N); cells = np.array(sorted(g.full[ph] | (g.cut if ph == "H" else set()))); n = len(cells)
    P = [np.repeat(cells, 64, 0), np.tile(t[0], n), np.tile(t[1], n), np.tile(t[2], n)]; s = 1 if ph == "L" else -1
    return np.concatenate([P[0], g.Lc[0]]), np.r_[P[1], g.Lc[1]], np.r_[P[2], g.Lc[2]], np.r_[P[3], s*g.Lc[3]]
def mats(g, rho, mu):
    N = g.N; n = MAP["n"]; M = np.zeros((n, n)); A = np.zeros((n, n))
    for ph in "LH":
        I, tx, ty, w = pts(g, ph); key = I[:, 0]*N + I[:, 1]; od = np.argsort(key, kind="stable"); ks, st = np.unique(key[od], return_index=True)
        for q in np.split(od, st[1:]):
            u, v, col = bas(N, I[q], tx[q], ty[q], ph); ux, uy, vx, vy, _ = bas(N, I[q], tx[q], ty[q], ph, True); W = w[q][:, None]; c = col[0]; ix = np.ix_(c, c)
            M[ix] += rho[ph]*(u.T @ (W*u) + v.T @ (W*v)); A[ix] += mu[ph]*(2*ux.T @ (W*ux) + 2*vy.T @ (W*vy) + (uy + vx).T @ (W*(uy + vx)))
            if ph == "H":
                a, b = rho[ph]*(W*u).sum(0), rho[ph]*(W*v).sum(0); M[c, n - 2] += a; M[n - 2, c] += a; M[c, n - 1] += b; M[n - 1, c] += b; M[n - 2, n - 2] += rho[ph]*W.sum(); M[n - 1, n - 1] += rho[ph]*W.sum()
    return M, A
def field(g, ph, y, I, tx, ty, grad=False):
    r = bas(g.N, I, tx, ty, ph, grad); e = r[-1]; o = [(q*y[e]).sum(1) for q in r[:-1]]
    if not grad and ph == "H": o[0] += y[-2]; o[1] += y[-1]
    return o
def load(g, rho, fun):
    """v ↦ Σρ∫fun·v。fun(ph, I, tx, ty) → (fx, fy)"""
    N = g.N; b = np.zeros(MAP["n"])
    for ph in "LH":
        P = pts(g, ph)
        for q in np.array_split(np.arange(len(P[3])), max(1, len(P[3])//20000)):
            I, tx, ty, w = [p[q] for p in P]; u, v, col = bas(N, I, tx, ty, ph); fx, fy = fun(ph, I, tx, ty); np.add.at(b, col, rho[ph]*w[:, None]*(u*fx[:, None] + v*fy[:, None]))
            if ph == "H": b[-2] += rho[ph]*w @ fx; b[-1] += rho[ph]*w @ fy
    return b
def curve_ops(g, wt):
    """跳びの積率の行 C（法線は最後の 1 行を落とす）と K*（ċ は x・y を交互に）"""
    c, N, Nc = g.c, g.N, len(g.c); gs, ws = gauss(28); s = np.concatenate([a + (b - a)*gs for a, b in g.pc]); w = np.concatenate([(b - a)*ws for a, b in g.pc]); z, zp = ev(c, s), ev(c, s, 1); I = np.repeat(np.array(g.key), 28, 0); tx, ty = z.real*N - I[:, 0], z.imag*N - I[:, 1]
    nx, ny, px, py = zp.imag, -zp.real, zp.real, zp.imag; Bn, Bt = {}, {}; r = np.arange(len(s))[:, None]
    for ph in "LH":
        u, v, col = bas(N, I, tx, ty, ph); Bn[ph], Bt[ph] = np.zeros((len(s), MAP["n"])), np.zeros((len(s), MAP["n"])); np.add.at(Bn[ph], (r, col), u*nx[:, None] + v*ny[:, None]); np.add.at(Bt[ph], (r, col), u*px[:, None] + v*py[:, None])
        if ph == "H": Bn[ph][:, -2], Bn[ph][:, -1], Bt[ph][:, -2], Bt[ph][:, -1] = nx, ny, px, py
    F0 = np.stack([pphi(s, m, Nc) for m in range(Nc)]); Fh = np.stack([pphi(s, m + .5, Nc) for m in range(Nc)]); C = np.vstack([(Fh*w @ (Bn["L"] - Bn["H"]))[:-1], F0*w @ (Bt["L"] - Bt["H"])])
    R = np.vstack([F0*w @ (wt["L"]*Bn["L"] + wt["H"]*Bn["H"]), w @ (wt["L"]*Bt["L"] + wt["H"]*Bt["H"]), np.zeros((Nc, MAP["n"]))])
    D1 = np.stack([pphi(s, m, Nc, 1) for m in range(Nc)]); dm = Fh - np.roll(Fh, -1, 0); L = np.zeros((2*Nc + 1, 2*Nc))
    L[:Nc, 0::2] = F0*w*nx @ F0.T; L[:Nc, 1::2] = F0*w*ny @ F0.T; L[Nc, 0::2] = F0 @ (w*px); L[Nc, 1::2] = F0 @ (w*py); L[Nc + 1:, 0::2] = dm*w*px @ D1.T; L[Nc + 1:, 1::2] = dm*w*py @ D1.T
    return C, np.linalg.lstsq(L, R, rcond=1e-12)[0]
LAM = (1, 63, 321, 1023, 2561, 5503)
def table(g):
    """結びの行列 E（内の節点 ＋ H の定数 → 全部）。外の節点は、切れたセルの周り 1 つ分まで結ぶ"""
    N = g.N; col = 0; rows = []; inn = {}; used = np.zeros(2*N*N + 2, bool); used[-2:] = True
    lag = lambda t: np.array([np.prod([(t - m)/(k - m) for m in range(6) if m != k]) for k in range(6)])
    for ph in "LH":
        ce = np.zeros((N, N), int)
        for a, b in g.full[ph]: ce[a, b] = 1
        inner = sum(np.roll(ce, (-a, -b), (0, 1)) for a in range(-3, 3) for b in range(-3, 3)) > 0; act = np.zeros((N, N), bool)
        for i, k in g.full[ph] | g.cut:
            for a in range(-3, 5):
                for b in range(-3, 5): act[(i + a) % N, (k + b) % N] = True
        used[(0 if ph == "L" else N*N):][:N*N] |= (act | inner).ravel(); num = -np.ones((N, N), int); num[inner] = np.arange(inner.sum()); inn[ph] = {tuple(int(q) for q in x) for x in np.argwhere(inner)}; o = 0 if ph == "L" else N*N
        for a, b in np.argwhere(inner): rows.append((o + a*N + b, col + num[a, b], 1.))
        ok = np.ones((N, N), bool)
        for a in range(6):
            for b in range(6): ok &= np.roll(inner, (-a, -b), (0, 1))
        for a, b in np.argwhere(act & ~inner):
            best = None
            for lx in range(a - 10, a + 6):
                for ly in range(b - 10, b + 6):
                    if ok[lx % N, ly % N]:
                        dx, dy = max(lx - a, 0, a - lx - 5), max(ly - b, 0, b - ly - 5); ke = (LAM[dx]*LAM[dy], dx + dy, lx, ly)
                        if best is None or ke < best: best = ke
            if best is None: raise RuntimeError("結ぶ相手が無い")
            lx, ly = best[2:]; p, q = lag(a - lx), lag(b - ly)
            for i in range(6):
                for k in range(6):
                    if p[i]*q[k]: rows.append((o + a*N + b, col + num[(lx + i) % N, (ly + k) % N], p[i]*q[k]))
        col += int(inner.sum())
    E = np.zeros((2*N*N + 2, col + 2))
    for r, c, v in rows: E[r, c] += v
    E[-2, -2] = E[-1, -1] = 1; keep = np.ones(col + 2, bool); so = sorted(inn["L"]); keep[min(range(len(so)), key=lambda j: abs(complex(*so[j])/N - g.c.mean()))] = False; keep[len(so)] = False
    return E[:, keep], inn, used
class Sp:
    """E・C・M から、Z への射影（荷重 → 元）"""
    def __init__(s, E, C, M):
        s.E = E; K = E.T @ M @ E; s.d = d = 1/np.sqrt(np.diag(K)); s.K = d[:, None]*K*d; s.Ki = np.linalg.inv(s.K); Ci = (C @ E)*d; s.Ci = Ci/np.linalg.norm(Ci, axis=1)[:, None]; s.X = s.Ki @ s.Ci.T; s.S = s.Ci @ s.X; s.sv = np.linalg.svd(s.Ci, compute_uv=False)
    def P(s, b):
        r = s.d*(s.E.T @ b); x = np.zeros_like(r); lam = np.zeros(len(s.S))
        for _ in range(3): t = s.Ki @ (r - s.K @ x - s.Ci.T @ lam); dl = np.linalg.solve(s.S, s.Ci @ t + s.Ci @ x); x = x + t - s.X @ dl; lam = lam + dl
        return s.E @ (s.d*x)
    def basis(s, M):
        Q = np.linalg.qr(s.Ci.T, mode="complete")[0][:, len(s.Ci):]; Z = s.E @ (s.d[:, None]*Q); L = np.linalg.cholesky(Z.T @ M @ Z); return np.linalg.solve(L, Z.T).T
def flow(x, y):                                                   # 滑らかな流れ û（定常。発散 0）と、その ∇û・Δû
    p = 2*np.pi; s, c = np.sin, np.cos; u = .8 + .5*s(p*x)*c(p*y); v = .45 - .5*c(p*x)*s(p*y); return u, v, (.5*p*c(p*x)*c(p*y), -.5*p*s(p*x)*s(p*y), .5*p*s(p*x)*s(p*y), -.5*p*c(p*x)*c(p*y)), (-2*p*p*(u - .8), -2*p*p*(v - .45))
def setup(N, ang, R=.26):
    """角 p を、円の角度 ang の近くで通る位置。速度 û の向きに、手前の表を −、先の表を + とする"""
    Nc = 2*N//3; c0 = .5 + .5j; q = c0 + R*np.exp(1j*ang); p = complex(round(q.real*N), round(q.imag*N))/N; sg = np.linspace(0, Nc, 20001)[:-1]; c = make_c(c0, R, Nc); z = ev(c, sg); t = np.exp(1j*np.angle(p - c0)); j = np.argmin(abs(np.angle((z - c0)/t))); c = c + (p - z[j])
    u, v, *_ = flow(np.array([p.real]), np.array([p.imag])); e = np.sign(u[0]*t.real + v[0]*t.imag)*t*2e-3/N
    (Em, im, a), (Ep, ip, b) = table(Geo(c - e, N)), table(Geo(c + e, N)); a = a | b; MAP[0] = np.where(a, np.cumsum(a) - 1, -10**9); MAP["n"] = int(a.sum()); Em, Ep = Em[a], Ep[a]; return c, sg[j:j + 1], t, Em, Ep, im, ip
def one(N, ang, rho, mu):
    c, sgp, nn, Em, Ep, im, ip = setup(N, ang); wt = {q: rho[q]/(rho["L"] + rho["H"]) for q in "LH"}; nu = {q: mu[q]/rho[q] for q in "LH"}; g = Geo(c, N); M, A = mats(g, rho, mu); C, K = curve_ops(g, wt); Sm, Sp_ = Sp(Em, C, M), Sp(Ep, C, M); nm = lambda x: float(np.sqrt(max(x @ M @ x, 0)))
    xy = lambda I, tx, ty: ((I[:, 0] + tx)/N, (I[:, 1] + ty)/N)
    y = Sm.P(load(g, rho, lambda ph, I, tx, ty: flow(*xy(I, tx, ty))[:2])); yp = Sp_.P(M @ y); de = y - yp; er = 0.
    for ph in "LH":
        P = pts(g, ph)
        for q in np.array_split(np.arange(len(P[3])), max(1, len(P[3])//20000)): I, tx, ty, w = [r[q] for r in P]; u, v = field(g, ph, y, I, tx, ty); a, b, *_ = flow(*xy(I, tx, ty)); er += rho[ph]*w @ ((u - a)**2 + (v - b)**2)
    def ff(ph, I, tx, ty): u, v, (ux, uy, vx, vy), (lu, lv) = flow(*xy(I, tx, ty)); return u*ux + v*uy - nu[ph]*lu, u*vx + v*vy - nu[ph]*lv
    def adv(x):
        def fa(ph, I, tx, ty): u, v = field(g, ph, x, I, tx, ty); ux, uy, vx, vy = field(g, ph, x, I, tx, ty, True); return -(u*ux + v*uy), -(u*vx + v*vy)
        return load(g, rho, fa)
    f = load(g, rho, ff); PP = lambda b1, b2: Sp_.P(b1) - Sp_.P(M @ Sm.P(b2)); k_f, k_v, k_a = PP(f, f), PP(-A @ yp, -A @ y), PP(adv(yp), adv(y))
    ex = load(g, rho, lambda ph, I, tx, ty: [a*b + c_*d for a, b, c_, d in ((lambda q: ((q[0], q[2][0], q[1], q[2][1]), (q[0], q[2][2], q[1], q[2][3])))(flow(*xy(I, tx, ty))))]); aU = np.zeros(len(y))
    for ph in "LH":                                               # v ↦ a(û, v)
        P = pts(g, ph)
        for q in np.array_split(np.arange(len(P[3])), max(1, len(P[3])//20000)): I, tx, ty, w = [r[q] for r in P]; ux, uy, vx, vy, col = bas(N, I, tx, ty, ph, True); a, b, c_, d = flow(*xy(I, tx, ty))[2]; np.add.at(aU, col, mu[ph]*w[:, None]*(2*a[:, None]*ux + 2*d[:, None]*vy + (b + c_)[:, None]*(uy + vx)))
    e_v, e_a, e_t = k_v + PP(aU, aU), k_a + PP(ex, ex), k_f - PP(ex, ex) - PP(aU, aU)      # 粘性 × (y - û)、移流 × (y - û)、界面の応力の写し残り −∮t·[z]
    cd, cdp = K @ y, K @ yp; zc = lambda q: q[0::2] + 1j*q[1::2]; s = .01/N
    def dP(E, cdot, x):                                           # d/ds P(c + sċ)x、表は止める（4 次の中心差分）
        o = 0
        for a, w in ((1, 8/12), (-1, -8/12), (2, -1/12), (-2, 1/12)): gg = Geo(c + a*s*zc(cdot), N); M2 = mats(gg, rho, mu)[0]; C2 = curve_ops(gg, wt)[0]; o = o + w/s*(Sp(E, C2, M2).P(M2 @ x) - x)
        return o
    k_m = dP(Ep, cdp, yp) - dP(Ep, cd, y) - Sp_.P(M @ dP(Em, cd, y)); tot = k_f + k_v + k_a + k_m; fine = np.linspace(0, len(c), 2001)[:-1]
    gd = [float((np.conj(nn)*ev(zc(x), sgp)[0]).real) for x in (cd, cdp)]
    return dict(N=N, ang=ang, err=float(np.sqrt(max(er, 0))), delta=nm(de), k_c=float(np.abs(ev(zc(K @ de), fine)).max()), force=nm(k_f), visc=nm(k_v), adv=nm(k_a), move=nm(k_m), total=nm(tot), e_visc=nm(e_v), e_adv=nm(e_a), e_str=nm(e_t), sumchk=nm(tot - e_v - e_a - e_t - k_m), Ld=len(ip["L"]) - len(im["L"]), Hd=len(ip["H"]) - len(im["H"]), smin=float(min(Sm.sv[-1], Sp_.sv[-1])), g0=gd[0], dg=gd[1] - gd[0], maru=nm(Sm.P(M @ y) - y))
def op(N, ang, rho, mu):
    """線形の作用素：T = A_+P_+ − P_+A_-（Z_- の上）、K*(1 − P_+)"""
    c, _, _, Em, Ep, im, ip = setup(N, ang); wt = {q: rho[q]/(rho["L"] + rho["H"]) for q in "LH"}; g = Geo(c, N); M, A = mats(g, rho, mu); C, K = curve_ops(g, wt); Qm, Qp = Sp(Em, C, M).basis(M), Sp(Ep, C, M).basis(M); S = Qp.T @ M @ Qm; Am, Ap = Qm.T @ A @ Qm, Qp.T @ A @ Qp
    T = Ap @ S - S @ Am; sv = np.linalg.svd(S, compute_uv=False); lm = np.linalg.eigvalsh(Am)[-1]; nm = max(mu[q]/rho[q] for q in "LH"); KD = K @ (Qm - Qp @ S); s = np.linspace(0, len(c), 801)[:-1]; F = np.stack([pphi(s, m, len(c)) for m in range(len(c))], 1); kc = np.linalg.norm(np.vstack([F @ KD[0::2], F @ KD[1::2]]), 2)*np.sqrt(2*np.pi*.26/len(s))
    return dict(dm=Qm.shape[1], dp=Qp.shape[1], out_m=int((sv < 1 - 1e-9).sum()) + Qm.shape[1] - len(sv), out_p=int((sv < 1 - 1e-9).sum()) + Qp.shape[1] - len(sv), cosmin=float(sv[-1]), T=float(np.linalg.norm(T, 2)/N**2/nm), lam=float(lm/N**2/nm), Kd=float(kc/np.sqrt(N)))
def show(d): print("  ".join(f"{k}={v:.3e}" if isinstance(v, float) else f"{k}={v}" for k, v in d.items()), flush=True)
if __name__ == "__main__":
    print("照らし 5 次式", max(np.abs(phi(np.linspace(0, 1, 7)) @ np.linalg.solve(phi(np.linspace(0, 1, 6)), np.linspace(0, 1, 6)**k) - np.linspace(0, 1, 7)**k).max() for k in range(6)))
    g = Geo(make_c(.503 + .497j, .26, 16), 24); s = np.concatenate([j + gauss(8)[0] for j in range(16)]); w = np.tile(gauss(8)[1], 16); print("照らし 面積", sum(pts(g, "L")[3]) - .5*w @ (np.conj(ev(g.c, s))*ev(g.c, s, 1)).imag)
    rh, mu = {"L": .01, "H": 1.}, {"L": .01, "H": .01}
    if sys.argv[1] == "scale":
        AN = [.35, 1.15, 2.2, 2.9, 3.8, 5.3]; R = {}; NS = [int(x) for x in sys.argv[2:]] or [18, 24, 36, 48]
        for N in NS:
            r = [one(N, a, rh, mu) for a in AN]; [show(x) for x in r]; R[N] = {k: float(np.exp(np.mean([np.log(max(x[k], 1e-300)) for x in r]))) for k in ("err", "delta", "k_c", "force", "visc", "adv", "move", "total", "e_visc", "e_adv", "e_str")}; print("幾何平均", N, end=" "); show(R[N])
        for a, b in zip(NS, NS[1:]): print("傾き", a, b, {k: round(float(np.log(R[a][k]/R[b][k])/np.log(b/a)), 2) for k in R[a]})
    else:
        for N in (18, 24, 30):
            for a in (.35, 1.15, 2.2, 3.8): print(N, a, end=" "); show(op(N, a, rh, mu))
        for r in ({"L": 1., "H": 1.}, {"L": .1, "H": 1.}, {"L": .001, "H": 1.}): print("密度", r, end=" "); show(op(24, 1.15, r, mu))
        for m in ({"L": 1e-3, "H": .01}, {"L": 1e-4, "H": .01}, {"L": .01, "H": 1e-4}): print("粘性", m, end=" "); show(op(24, 1.15, rh, m))

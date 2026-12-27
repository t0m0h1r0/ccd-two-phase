"""V-944 の独立の版の 1 次元の模型（小さい行列）。方式そのものではない。
界面に垂直な 1 次元。軽い相 L = (X1, X2)、重い相 H = (X2, X1 + 1)。接線の速度 v だけを解く（圧力・表面張力・発散 0・Theta は無い）。
空間：v = psi'、psi は phi~ = B5 + B5''/60 の結合、外の節点は 5 次の Lagrange の外挿（結び）、界面で [v] = 0（2 本）。
1 歩：運んだ点の質量の内積で、段（中点）→ 終わりの射影。190 の 7 節の 1〜7 の 1 次元の形。
曲線の、段でのずれ eps = CE*tau**2（外向き）は、2 次元の円の eps^s の代わりに手で入れる。
使い方：python toy.py
"""
import sys
import numpy as np
from math import comb

N = 48; h = 1 / N; R = .26; T = .075; W = 4.; X0 = .5473
GP, GW = np.polynomial.legendre.leggauss(12)


def b5(x, d):
    c = {0: 120., 1: 24., 2: 6., 3: 2., 4: 1.}[d]; p = 5 - d; s = 0.
    for j in range(7):
        t = np.maximum(x + 3 - j, 0.); s = s + (-1) ** j * comb(6, j) * (t ** p if p else (t > 0))
    return s / c


def ph(x, d): return np.where(np.abs(x) < 3, b5(x, d) + b5(x, d + 2) / 60, 0.)


def lag(t):
    n = np.arange(6); return np.array([np.prod([(t - m) / (k - m) for m in n if m != k]) for k in n])


class Phase:
    """1 つの相の区間 (a, b)。列は中の節点の psi（1 つ落とす）。"""
    def __init__(s, a, b):
        s.a, s.b = a / h, b / h; i0 = int(np.ceil(s.a - 1e-12)); i1 = int(np.floor(s.b + 1e-12)) - 1
        s.lo, s.hi = i0 - 2, i1 + 3; n = s.hi - s.lo + 1; p = 5; s.k = np.arange(s.lo - p, s.hi + p + 1); E = np.zeros((len(s.k), n))
        for r, k in enumerate(s.k):
            if k < s.lo: E[r, :6] = lag(k - s.lo)
            elif k > s.hi: E[r, -6:] = lag(k - (s.hi - 5))
            else: E[r, k - s.lo] = 1
        s.E = np.delete(E, n // 2, 1); s.n = n - 1

    def ev(s, x, d=0): return ph(np.asarray(x)[:, None] / h - s.k[None], d + 1) @ s.E / h ** d

    def pts(s):
        e = np.unique(np.r_[s.a, np.arange(np.ceil(s.a), np.floor(s.b) + 1), s.b]); e = e[np.r_[True, np.diff(e) > 1e-13]]
        l = np.diff(e); return ((e[:-1, None] + l[:, None] * (GP + 1) / 2) * h).ravel(), (l[:, None] * GW / 2 * h).ravel()


class Cfg:
    def __init__(s, X1, X2):
        s.X = (X1, X2); s.L, s.H = Phase(X1, X2), Phase(X2, X1 + 1); s.nL, s.nH = s.L.n, s.H.n
        C = np.vstack([np.hstack([s.L.ev([X1]), -s.H.ev([X1 + 1])]), np.hstack([s.L.ev([X2]), -s.H.ev([X2])])])
        s.Z = np.linalg.svd(C)[2][2:].T; s.pL, s.pH = s.L.pts(), s.H.pts()

    def split(s, y): return y[:s.nL], y[s.nL:]


def prof(x, c, m):
    """v/A と v''/A（L は中の式、H は外の式。kink.py の r g(r) の 1 次元の形）。"""
    bL = W / R ** 2; b = bL if m == "L" else bL * s_m; q = x - c; g = W + b * (q * q - R * R); v = q * g; v2 = 6 * b * q
    if m == "L": return v, v2
    r = np.abs(q); L = .13; t = np.clip((r - .32) / L, 0, 1)
    c0 = 1 - S_(t); c1 = -S_.deriv()(t) / L * np.sign(q); c2 = -S_.deriv(2)(t) / L ** 2; vp = g + 2 * b * q * q
    return v * c0, v2 * c0 + 2 * vp * c1 + v * c2


P_ = np.polynomial.Polynomial; _d = (P_([0, 1]) ** 6 * P_([1, -1]) ** 6).integ(); S_ = _d / _d(1.); s_m = .01


def solve(G, b):
    d = 1 / np.sqrt(np.diag(G)); A = G * d[:, None] * d; x = np.linalg.solve(A, d * b); x += np.linalg.solve(A, d * b - A @ x); return d * x


def run(M, V=.8, CE=.5, rL=1e-3, muL=1e-4, rH=1., muH=1e-2, init="proj", x0=X0, NT=None, eps_fixed=None):
    global s_m
    s_m = muL / muH; tau = T / M; rho = dict(L=rL, H=rH); mu = dict(L=muL, H=muH); eps = CE * tau ** 2 if eps_fixed is None else eps_fixed
    A = lambda t: np.exp(-4 * t); c = x0; C0 = Cfg(c - R, c + R); out = {}
    def cen(m, c): return c if m == "L" else np.nan
    def ex(m, x, c):  # H の区間は (X2, X1 + 1)：中心からの差を周期で折る
        q = (x - c + .5) % 1. - .5; return prof(q + 0., 0., m)
    B = {m: (getattr(C0, m), *getattr(C0, "p" + m)) for m in "LH"}
    def gram(Cf, mats, ws): return np.block([[rL * mats["L"].T * ws["L"] @ mats["L"], np.zeros((Cf.nL, Cf.nH))], [np.zeros((Cf.nH, Cf.nL)), rH * mats["H"].T * ws["H"] @ mats["H"]]])
    mats = {m: B[m][0].ev(B[m][1]) for m in "LH"}; ws = {m: B[m][2] for m in "LH"}
    rhs = np.r_[rL * mats["L"].T @ (ws["L"] * ex("L", B["L"][1], c)[0]), rH * mats["H"].T @ (ws["H"] * ex("H", B["H"][1], c)[0])]
    Z = C0.Z; y = Z @ solve(Z.T @ gram(C0, mats, ws) @ Z, Z.T @ rhs)
    for n in range(M):
        t = n * tau; cm, c1 = c + V * tau / 2, c + V * tau
        Cm, C1 = Cfg(cm - R - eps, cm + R + eps), Cfg(c1 - R, c1 + R); p = {m: getattr(C0, "p" + m) for m in "LH"}; ws = {m: p[m][1] for m in "LH"}; yl = dict(zip("LH", C0.split(y)))
        v0 = {m: getattr(C0, m).ev(p[m][0]) @ yl[m] for m in "LH"}; Bm = {m: getattr(Cm, m).ev(p[m][0] + V * tau / 2) for m in "LH"}
        G = gram(Cm, Bm, ws); K = np.zeros_like(G); F = np.zeros(len(G)); o = 0
        for m in "LH":
            ph_ = getattr(Cm, m); x, w = getattr(Cm, "p" + m); D = ph_.ev(x, 1); b = ph_.ev(x); v, v2 = ex(m, x, cm); s = slice(o, o + ph_.n); o += ph_.n
            K[s, s] = mu[m] * (D.T * w) @ D; F[s] = b.T @ (w * A(t + tau / 2) * (-4 * rho[m] * v - mu[m] * v2)) * tau / 2 + rho[m] * Bm[m].T @ (ws[m] * v0[m])
        Z = Cm.Z; ym = Z @ solve(Z.T @ (G + tau / 2 * K) @ Z, Z.T @ F); yml = dict(zip("LH", Cm.split(ym)))
        B1 = {m: getattr(C1, m).ev(p[m][0] + V * tau) for m in "LH"}; Z = C1.Z
        r = np.concatenate([rho[m] * B1[m].T @ (ws[m] * (2 * Bm[m] @ yml[m] - v0[m])) for m in "LH"])
        y1 = Z @ solve(Z.T @ gram(C1, B1, ws) @ Z, Z.T @ r); C0, y, c = C1, y1, c1
        if (n + 1) * 3 % M == 0: out[(n + 1) * 3 // M] = (C0, y.copy(), (n + 1) * tau)
    return out


def cmp_(o1, o2, k, ph_="L", band=None):
    """同じ時刻の 2 つの走りの差の L2（ph_ の相。band = (下, 上) は界面からの距離 / h）。"""
    C1, y1, _ = o1[k]; C2, y2, _ = o2[k]; i = "LH".index(ph_); x, w = getattr(C2, "p" + ph_)
    d = getattr(C2, ph_).ev(x) @ C2.split(y2)[i] - getattr(C1, ph_).ev(x) @ C1.split(y1)[i]
    if band: q = np.minimum(np.abs(x - getattr(C2, ph_).a * h), np.abs(x - getattr(C2, ph_).b * h)) / h; w = w * ((q >= band[0]) & (q < band[1]))
    return float(np.sqrt(w @ d ** 2))


def table(tag, Ms=(12, 24, 48, 96, 192, 384), bands=(None, (0, 3), (4, 99)), phases="LH", **kw):
    o = {M: run(M, **kw) for M in Ms}
    for p in phases:
        for b in bands:
            for k in (1, 2, 3):
                d = [cmp_(o[a], o[c], k, p, b) for a, c in zip(Ms[:-1], Ms[1:])]
                print(f"{tag:34s} {p} band {str(b):8s} t={k}T/3  d1={d[0]:.3e}  ratios " + " ".join(f"{d[i] / d[i + 1]:6.2f}" for i in range(len(d) - 1)))
    return o


def eig():
    for f in (0., .25, .5, .75, .9):
        a, b = .287 + f * h, .807 + f * h; P = Phase(a, b); x, w = P.pts(); B, D = P.ev(x), P.ev(x, 1); Z = np.linalg.svd(np.vstack([P.ev([a]), P.ev([b])]))[2][2:].T
        G = Z.T @ (B.T * w @ B) @ Z; K = Z.T @ (D.T * w @ D) @ Z; d = 1 / np.sqrt(np.diag(G)); L = np.linalg.cholesky(G * d[:, None] * d); Q = np.linalg.solve(L, np.linalg.solve(L, K * d[:, None] * d).T); e = np.linalg.eigvalsh((Q + Q.T) / 2)
        print(f"cut {f:.2f}: lam h^2 largest", np.round(e[-4:] * h * h, 2), " smallest lam R^2", np.round(e[:2] * R * R, 3))


if __name__ == "__main__":
    print("eigenvalues, light slab, zero trace"); eig()
    base = dict()
    table("base r=1000 m=100", **base)
    table("V=0 (no grid motion)", phases="L", V=0.)
    table("eps=0", phases="L", CE=0.)
    table("V=0 eps=0", phases="L", V=0., CE=0.)
    table("mu_L/10", phases="L", muL=1e-5)
    table("r=1 m=100", rL=1., muL=1e-4)
    table("shift .3h", phases="L", x0=X0 + .3 * h)
    table("shift .6h", phases="L", x0=X0 + .6 * h)

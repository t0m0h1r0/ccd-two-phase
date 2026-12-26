"""1 人の札の行の、簡単な例（885_hitori.md の 2 節）。走りではない。"""
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss


def b5(x):
    c = [1, -6, 15, -20, 15, -6, 1]
    return sum(ci * np.maximum(x + 3 - i, 0) ** 5 for i, ci in enumerate(c)) / 120


def b5d(x, d):
    c = [1, -6, 15, -20, 15, -6, 1]
    f = {1: 24, 2: 6, 3: 2, 4: 1}[d]
    return sum(ci * np.maximum(x + 3 - i, 0) ** (5 - d) for i, ci in enumerate(c)) / f


def phi(x):
    return np.where(abs(x) < 3, b5(x) + b5d(x, 2) / 60, 0.0)


def dphi(x):
    return np.where(abs(x) < 3, b5d(x, 1) + b5d(x, 3) / 60, 0.0)


def wrap(d, n):
    return (d + n / 2) % n - n / 2


def slopes(e):
    return " ".join("%.2f" % np.log2(e[i] / e[i + 1]) for i in range(len(e) - 1))


# ---------- 1.1 重みつきの安定 ----------
def row1():
    rng = np.random.default_rng(1)
    al = 0.75
    print("[1.1] ||sigma^a (P-Pc) g|| / ||sigma^a g||, 点のずれ tau=1.8h^2 と tau=.3h")
    for lab, tau in (("tau=1.8h^2", lambda h: 1.8 * h * h), ("tau=.3h", lambda h: 0.3 * h)):
        for sg in (al, -al):
            out = []
            for n in (24, 48, 96, 192):
                h = 1.0 / n
                g, w = leggauss(12)
                x = ((np.arange(n)[:, None] + (g + 1) / 2).ravel()) * h
                w = np.tile(w * h / 2, n)
                xp = x + tau(h) * rng.uniform(-1, 1, x.size)
                k = np.arange(n)
                ev = lambda y, s: phi(wrap(y[:, None] / h - k - s, n))
                Z, V, Zp, Vp = ev(x, 0), ev(x, 0.5), ev(xp, 0), ev(xp, 0.5)
                s2 = (wrap(x - 0.3, 1.0) ** 2 + (4 * h) ** 2) ** sg
                ip = lambda A, B, ww: (A * ww[:, None]).T @ B
                op = np.linalg.solve(ip(Zp, Zp, w), ip(Zp, Vp, w)) - np.linalg.solve(ip(Z, Z, w), ip(Z, V, w))
                A = op.T @ ip(Z, Z, w * s2) @ op
                L = np.linalg.cholesky(ip(V, V, w * s2) + 1e-13 * h * np.eye(n))
                Li = np.linalg.inv(L)
                out.append(np.sqrt(np.linalg.eigvalsh(Li @ A @ Li.T)[-1]))
            print("  %-10s a=%+.2f " % (lab, sg), " ".join("%.2e" % o for o in out), "| 傾き", slopes(out))


# ---------- 1.2 運び ----------
def qcoef():
    j = np.arange(-2, 3)
    pv = phi(j.astype(float))
    A = np.zeros((5, 5))
    for r in range(5):
        for i, a in enumerate(j):
            A[r, i] = sum(pv[m] * float(a - j[m]) ** r for m in range(5))
    return j, np.linalg.solve(A, np.eye(5)[0])


def d6(f):
    return sum(c * np.roll(f, -i) for i, c in enumerate([1, -6, 15, -20, 15, -6, 1]))


def Q(f, kind):
    j, a = qcoef()
    out = sum(ai * np.roll(f, -ji) for ai, ji in zip(a, j))
    if kind == "asym":
        out = out + 0.02 * d6(f)
    if kind == "per4":
        s = np.tile([1, 1, -1, -1], len(f) // 4)
        out = out + 0.02 * s * np.roll(d6(f), 3) * 10
    return out


ROUGHV = False


def field(z):
    x, y = z.real, z.imag
    if ROUGHV:
        k = np.arange(8, 800)
        co = 2.0e4 * k ** (-6.1)
        ph = np.random.default_rng(5).uniform(0, 2 * np.pi, k.size)
        r = np.zeros_like(x)
        for a, kk, p in zip(co, k, ph):
            r += a * np.cos(2 * np.pi * kk * x + p)
        return 1j * r + 1.0
    return (np.sin(2 * y + 0.3) + 0.4 * np.cos(x)) + 1j * (0.7 * np.cos(1.5 * x) + 0.4 * y * np.sin(x))


def curve(rough):
    m = 1 << 14
    s = np.arange(m) / m
    th = 2 * np.pi * s
    if rough:
        rng = np.random.default_rng(7)
        k = np.arange(8, 3000, 2)
        co = 2.0e4 * k ** (-(5.5 + 0.1 + 0.5))
        ph = rng.uniform(0, 2 * np.pi, k.size)
        for a, kk, p in zip(co, k, ph):
            th = th + a * np.cos(2 * np.pi * kk * s + p)
    else:
        th = th + 0.35 * np.cos(4 * np.pi * s) + 0.1 * np.sin(8 * np.pi * s)
    t = np.exp(1j * th)
    fr = np.fft.fftfreq(m, 1 / m)
    ik = 2j * np.pi * fr
    integ = lambda f: np.fft.ifft(np.where(fr == 0, 0, np.fft.fft(f) / np.where(fr == 0, 1, ik)))
    X = integ(t)
    ths = (np.fft.ifft(ik * np.fft.fft(t)) / (1j * t)).real
    n = -1j * t
    v = field(X)
    a = (v * n.conj()).real
    f = -ths * a
    be = integ(f - f.mean()).real
    be += (v * t.conj()).real.mean() - be.mean()
    return fr, np.fft.fft(X) / m, np.fft.fft(a * n + be * t) / m


def row2v():
    global ROUGHV
    ROUGHV = True
    row2(((False, "sym"), (False, "asym")))


def row2(cases=None):
    print("[1.2] ||K*_Xh v - Q_h dX_ex||_{H1} の傾き（Nc = 64..512）")
    for rough in (False, True):
        fr, Xf, Cf = curve(rough)
        o = np.argsort(-abs(Xf) - abs(Cf))
        keep = o[: 3200 if rough else (3200 if ROUGHV else 400)]
        for kind in ("sym", "asym", "per4"):
            if cases and (rough, kind) not in cases:
                continue
            err = []
            for n in (64, 128, 256, 512):
                sk = np.arange(n) / n
                E = np.exp(2j * np.pi * np.outer(sk, fr[keep]))
                cx, cc = Q(E @ Xf[keep], kind), Q(E @ Cf[keep], kind)
                g, w = leggauss(10)
                q = ((np.arange(2 * n)[:, None] + (g + 1) / 2) / 2).ravel()
                w = np.tile(w / 4, 2 * n)
                k = np.arange(n)
                P, D = phi(wrap(q[:, None] - k, n)), dphi(wrap(q[:, None] - k, n))
                MU = phi(wrap(q[:, None] - k - 0.5, n))
                X, Xp = P @ cx, D @ cx
                N = -1j * Xp
                v = field(X)
                W = w[:, None]
                rows = [np.hstack([(P * W).T @ (P * N.real[:, None]), (P * W).T @ (P * N.imag[:, None]), np.zeros((n, 1))]),
                        np.hstack([(MU * W).T @ (D * Xp.real[:, None]), (MU * W).T @ (D * Xp.imag[:, None]), -np.ones((n, 1)) / n]),
                        np.hstack([w * Xp.real @ P, w * Xp.imag @ P, [0.0]])[None]]
                rhs = np.concatenate([P.T @ (w * (N.conj() * v).real), np.zeros(n), [w @ (Xp.conj() * v).real]])
                sol = np.linalg.lstsq(np.vstack(rows), rhs, rcond=None)[0]
                d = sol[:n] + 1j * sol[n:2 * n] - cc
                err.append(np.sqrt(w @ abs(D @ d) ** 2 * n))
            print("  %-5s %-5s" % ("ぎりぎり" if rough else "滑らか", kind), " ".join("%.2e" % e for e in err), "| 傾き", slopes(err))


# ---------- 1.3 K14 ----------
def row3():
    import sympy as sp
    x, y, t = sp.symbols("x y t")
    E, Y = sp.Function("E")(t), sp.Function("Y")(t)
    aj, b1, c1, c2 = [sp.Function(s)(t) for s in ("a", "b", "c1", "c2")]
    g0 = sp.Function("g")(t)
    z = y - Y
    Yt = -E * Y
    f = {"L": g0 + (b1 + aj) * z + c1 * z ** 2, "H": g0 + b1 * z + c2 * z ** 2}
    S, dtu = {}, {}
    for p in f:
        u = sp.Matrix([E * x + f[p], -E * y])
        dt = lambda w: w.diff(t).subs(sp.Derivative(Y, t), Yt)
        gr = lambda w, q: w.diff(x) * q[0] + w.diff(y) * q[1]
        Dt = lambda w: dt(w) + gr(w, u)
        S[p] = (Dt(Dt(u)) + gr(u, dt(u))) / 8
        dtu[p] = dt(u)
    at = lambda w: sp.simplify(w.subs(y, Y))
    un, dtun = -E * Y, at(dtu["H"])[1]
    Sj = at(S["L"] - S["H"])
    print("[1.3] [S].t - 式 =", sp.simplify(Sj[0] - (dtun * aj - un * aj * E) / 8), " [S].n =", Sj[1],
          " [dt u].t + (u.n)a =", sp.simplify(at(dtu["L"] - dtu["H"])[0] + un * aj))


# ---------- 1.4 標本の平均 ----------
def row4():
    print("[1.4] 円 r=1、e = eps cos2p + m（面積は同じ）、番号の偏り eta=tau")
    for eps in (1e-2, 5e-3, 2.5e-3):
        s = 2 * np.pi * np.arange(4096) / 4096
        m = -1 + np.sqrt(1 - eps ** 2 / 2)
        eta = eps
        p = s + eta * np.sin(2 * s)
        e = eps * np.cos(2 * p) + m
        print("  eps=%.1e 弧長の平均/eps^2=%.4f 標本の平均/eps^2=%.4f" % (eps, m / eps ** 2, e.mean() / eps ** 2))


# ---------- 1.8 補題 K の (a)(f) ----------
def row8():
    print("[1.8] (a)(f) の上界 ÷ 実際（楕円に近い滑らかな曲線）")
    fr, Xf, _ = curve(False)
    keep = np.argsort(-abs(Xf))[:400]
    rng = np.random.default_rng(3)
    for n in (32, 64, 128):
        cx = Q(np.exp(2j * np.pi * np.outer(np.arange(n) / n, fr[keep])) @ Xf[keep], "sym")
        g, w = leggauss(10)
        q = ((np.arange(2 * n)[:, None] + (g + 1) / 2) / 2).ravel()
        w = np.tile(w / 4, 2 * n)
        k = np.arange(n)
        rel = wrap(q[:, None] - k, n)
        P, D = phi(rel), dphi(rel)
        dd = np.where(abs(rel) < 3, b5d(rel, 2) + b5d(rel, 4) / 60, 0.0)
        Xp, Xpp = D @ cx, dd @ cx
        sp_ = abs(Xp)
        thp = (Xpp / Xp).imag
        wp = (Xpp / Xp).real * sp_
        T = Xp / sp_
        kn = np.arange(n).astype(float)
        Xk = dphi(wrap(kn[:, None] - k, n)) @ cx
        Tk = Xk / abs(Xk)
        C = (T[:, None].conj() * Tk[None]).real
        SI = (T[:, None] * Tk[None].conj()).imag
        W = (w * sp_)[:, None]
        th, wpl, wmi = abs(thp).max(), sp_.max(), sp_.min()
        G0 = np.abs(phi(wrap(q[:, None] - k, n))).T @ (np.abs(P) * w[:, None])
        G0 = G0.sum(1).max()
        S1 = np.linalg.norm((P * W).T @ (P * SI), 2)
        G1 = np.linalg.norm((P * W).T @ (P * (C - 1)), 2)
        Gm = np.linalg.eigvalsh((P * W).T @ P)[0]
        gm = np.linalg.eigvalsh((P * w[:, None]).T @ P)
        # (f)
        s2 = (dd * w[:, None]).T @ dd
        s1 = (D * w[:, None]).T @ D
        ci2 = np.sqrt(np.linalg.eigvals(np.linalg.solve((P * w[:, None]).T @ P, s2)).real.max())
        ci1 = np.sqrt(np.linalg.eigvals(np.linalg.solve((P * w[:, None]).T @ P, s1)).real.max())
        om2 = abs(wp / sp_).max()
        ddd = np.where(abs(rel) < 3, b5d(rel, 3), 0.0)
        # θ'' は区間ごとの差分で
        thpp = np.abs(np.diff(thp.reshape(2 * n, -1), axis=1) / np.diff(q.reshape(2 * n, -1), axis=1)).max()
        bd = wmi ** -2 * (ci2 + (om2 + 2 * th) * ci1 + th ** 2 + thpp + th * om2)
        best = 0
        ops = np.hstack([(T * -1j).real[:, None] * P, (T * -1j).imag[:, None] * P])
        # ∂_s²(n·c) を区間の中で：n·c_ss + 2n_s·c_s + n_ss·c
        ks = thp / sp_
        nss1 = np.gradient(ks.reshape(2 * n, -1), axis=1) / np.gradient(q.reshape(2 * n, -1), axis=1)
        kss = nss1.ravel() / sp_
        cs = D / sp_[:, None]
        css = (dd - (wp / sp_)[:, None] * D) / (sp_ ** 2)[:, None]
        nn = -1j * T
        ns = ks * T
        nss = kss * T - ks ** 2 * nn
        cmpo = lambda u, M: np.hstack([u.real[:, None] * M, u.imag[:, None] * M])
        R = cmpo(nn, css) + 2 * cmpo(ns, cs) + cmpo(nss, P)
        A = (R * W).T @ R
        M = np.kron(np.eye(2), (P * W).T @ P)
        L = np.linalg.inv(np.linalg.cholesky(M))
        best = np.sqrt(np.linalg.eigvalsh(L @ A @ L.T)[-1])
        print("  Nc=%d S: %.2f  G1: %.2f  Gmin/(w-gmin): %.3f  (f): 上界/実際 %.3f, 実際*h^2 %.3f (r=%.3f)" % (
            n, 3 * th * wpl * G0 / S1, 4.5 * th ** 2 * wpl * G0 / G1, Gm / (wmi * gm[0]), bd / best, best * wmi ** 2, wpl / wmi))


if __name__ == "__main__":
    for r in sys.argv[1:] or ["1", "2", "2v", "3", "4", "8"]:
        globals()["row" + r]()

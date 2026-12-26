"""界面の階と、運びの整合の残りの冪の照らし（曲線だけの模型）。
曲線：円 + A cos(k th)（k = N_c/2.4 と N_c/3、A = k^-r：H^r で一様に有界な族）。番号は弧長で一様。
流れ：伸び (x,-y)（節点のすべりが 0 でない）と、剛体の回転（すべり 0）。
量：res = n.(K*v - Q Cdot_ex) の H^1 の半ノルムと、n.(K*v - v) の同じ物。
"""
import numpy as np


def b3(x):
    x = np.abs(x)
    return np.where(x < 1, 2 / 3 - x**2 + x**3 / 2, np.where(x < 2, (2 - x)**3 / 6, 0.0))


def b5(x):
    s = 0.0
    c = [1, -6, 15, -20, 15, -6, 1]
    for j in range(7):
        s = s + c[j] * np.maximum(3 - np.abs(x) - j, 0)**5 / 120
    return s


def db3(x):
    y = np.abs(x)
    v = np.where(y < 1, -2 * y + 1.5 * y**2, np.where(y < 2, -(2 - y)**2 / 2, 0.0))
    return np.sign(x) * v


def db5(x):
    s = 0.0
    c = [1, -6, 15, -20, 15, -6, 1]
    for j in range(7):
        s = s - c[j] * np.maximum(3 - np.abs(x) - j, 0)**4 / 24
    return np.sign(x) * s


def dphi(x):
    return db5(x) + (db3(x + 1) - 2 * db3(x) + db3(x - 1)) / 60


def phi(x):
    return b5(x) + (b3(x + 1) - 2 * b3(x) + b3(x - 1)) / 60


def run(nc, r, flow, frac=2.4):
    k = int(round(nc / frac))
    A = float(k)**(-r)
    # 厳密な曲線（弧長で一様な番号）。sg = 番号
    M = 64 * nc
    th = 2 * np.pi * np.arange(M) / M
    rr = 1 + A * np.cos(k * th)
    dr = -A * k * np.sin(k * th)
    w = np.sqrt(rr**2 + dr**2)
    wh = np.fft.rfft(w) / M
    n_ = np.arange(len(wh))
    L = 2 * np.pi * wh[0].real

    def arc(t):
        # 低い波の数だけ在るので、使う波を絞る
        s = wh[0].real * t
        for j in range(k, 6 * k + 1, k):
            c = 2 * wh[j]
            s = s + (c * (np.exp(1j * j * t) - 1) / (1j * j)).real
        return s

    def th_of(sg):
        t = 2 * np.pi * sg / nc
        for _ in range(8):
            q = np.sqrt((1 + A * np.cos(k * t))**2 + (A * k * np.sin(k * t))**2)
            t = t - (arc(t) - L * sg / nc) / q
        return t

    def frame(sg):
        t = th_of(sg)
        R = 1 + A * np.cos(k * t)
        D = -A * k * np.sin(k * t)
        z = R * np.exp(1j * t)
        T = (D + 1j * R) * np.exp(1j * t)
        T = T / abs(T)
        D2 = -A * k * k * np.cos(k * t)
        kap = (R**2 + 2 * D**2 - R * D2) / (R**2 + D**2)**1.5
        return z, T, kap

    def vel(z):
        return np.conj(z) if flow == "strain" else 1j * z

    # 求積：1 区間 12 点
    g, gw = np.polynomial.legendre.leggauss(12)
    sg = (np.arange(nc)[:, None] + (g + 1) / 2).ravel()
    W = np.tile(gw / 2, nc)
    z, T, kap = frame(sg)
    N = -1j * T
    v = vel(z)
    a = (v * np.conj(N)).real
    ut = (v * np.conj(T)).real
    # Cdot = a n + beta t：beta_s + kap a = 一定（外向きの法線では dn/ds = kap t）
    f = kap * a * L / nc
    rho = (W * f).sum() / nc
    # beta を節点と求積の点で：区間の中の原始関数は Lagrange で
    V = np.polynomial.legendre.legvander(g, 11)
    co = np.linalg.solve(V, (rho - f).reshape(nc, 12).T)
    ci = np.polynomial.legendre.legint(co, lbnd=-1) / 2
    ins = np.polynomial.legendre.legval(g, ci).reshape(nc, 12)
    tot = np.polynomial.legendre.legval(1.0, ci)
    b0 = np.concatenate([[0], np.cumsum(tot)[:-1]])
    beta = (b0[:, None] + ins).ravel()
    beta += (W * (ut - beta)).sum() / nc
    b_node = b0 + ((beta - (b0[:, None] + ins).ravel())[0])
    zn, Tn, _ = frame(np.arange(nc) * 1.0)
    an = (vel(zn) * np.conj(-1j * Tn)).real
    cd_node = an * (-1j * Tn) + b_node * Tn
    # 曲線の空間
    d = (sg[:, None] - np.arange(nc)[None, :] + nc / 2) % nc - nc / 2
    P = phi(d)
    dP = dphi(d)
    dm = (sg[:, None] - np.arange(nc)[None, :] - 0.5 + nc / 2) % nc - nc / 2
    Mu = phi(dm)
    ij = (np.arange(nc)[:, None] - np.arange(nc)[None, :] + nc / 2) % nc - nc / 2
    I = phi(ij * 1.0)
    cx = np.linalg.solve(I, zn)
    X = P @ cx
    Xp = dP @ cx
    n = -1j * Xp / abs(Xp)
    ws = abs(Xp)
    vX = vel(X)
    B = np.zeros((2 * nc, 2 * nc))
    F = np.zeros(2 * nc)
    B[:nc, :nc] = P.T @ ((W * ws * n.real)[:, None] * P)
    B[:nc, nc:] = P.T @ ((W * ws * n.imag)[:, None] * P)
    F[:nc] = P.T @ (W * ws * (vX * np.conj(n)).real)
    Rx = Mu.T @ ((W * Xp.real)[:, None] * dP)
    Ry = Mu.T @ ((W * Xp.imag)[:, None] * dP)
    B[nc:2 * nc - 1, :nc] = (Rx - np.roll(Rx, -1, 0))[:-1] * nc
    B[nc:2 * nc - 1, nc:] = (Ry - np.roll(Ry, -1, 0))[:-1] * nc
    B[-1, :nc] = (W * Xp.real) @ P
    B[-1, nc:] = (W * Xp.imag) @ P
    F[-1] = (W * (vX * np.conj(Xp)).real).sum()
    c = np.linalg.solve(B, F)
    c = c[:nc] + 1j * c[nc:]
    q = np.linalg.solve(I, cd_node)
    e = c - q
    # H^1 の半ノルム：n.e の微分を、節点の区間の中の Legendre の微分で
    def h1(fv):
        cc = np.linalg.solve(V, fv.reshape(nc, 12).T)
        dd = np.polynomial.legendre.legval(g, np.polynomial.legendre.legder(cc)) * 2
        dd = dd.ravel() / ws
        return np.sqrt((W * ws * dd**2).sum())
    r1 = ((P @ e) * np.conj(n)).real
    r2 = ((P @ c - vX) * np.conj(n)).real
    al = np.abs(ut - beta).max()
    return h1(r1), h1(r2), al


if __name__ == "__main__":
    for flow, frac in (("strain", 2.4), ("strain", 3), ("rot", 2.4)):
        for r in (5.5, 6.0, 6.5):
            prev = None
            for nc in (24, 48, 96, 192):
                a, b, al = run(nc, r, flow, frac)
                s = "" if prev is None else "  slope %.2f %.2f" % (np.log2(prev[0] / a), np.log2(prev[1] / b))
                print(flow, "N_c/k=%.1f" % frac, "r=%.1f" % r, nc, "%.3e %.3e slip %.3f" % (a, b, al) + s)
                prev = (a, b)

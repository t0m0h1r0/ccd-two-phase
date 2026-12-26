"""V-885-hN: (N) の結びの分の上界。フーリエの表象 ＋ 標本の不等式（自分の道。導出は 885_hN.md の 3 節）。
箱（向き・間隔の比・波）ごとに、1 変数の関数の大きさの上限の表を引いて、上界を足す。格子の点の値ではない。"""
import os
import sys
import numpy as np
pi = np.pi
AL, BE = 4 / 15, 0.06                      # 準補間 omega^ = 1 + AL*y + BE*y^2 (+ GA*y^3), y = 2 - 2cos z
# 既定は 5 点の核。照らした後に足した切り替え：環境変数 HN_KER=7 で、元の台本（685_interp_arb.py の KER）と同じ 7 点の核
GA = 44 / 3375 if os.environ.get('HN_KER') == '7' else 0.
LIPS = (1.5, 1.7, 700, 2600) if GA == 0 else (1.8, 3.0, 950, 3700)


def ph(z):
    return np.sinc(z / (2 * pi)) ** 6 * (1 - z * z / 60)


class Sup:
    """|f| の、区間 [lo, hi] の上の上限。表のセルの上限 ＝ 端の値の大きい方 ＋ d*Lip/2。"""
    def __init__(s, f, lip, zmax, d=2e-5):
        s.d = d
        z = np.arange(0, zmax + 3 * d, d)
        v = abs(f(z))
        t = np.maximum(v[:-1], v[1:]) + d * lip / 2
        s.T = [t]
        k = 1
        while 2 * k <= len(t):
            p = s.T[-1]
            s.T.append(np.maximum(p[:-k], p[k:]))
            k *= 2

    def __call__(s, lo, hi):                # 0 <= lo <= hi
        i = np.floor(lo / s.d).astype(int)
        j = np.floor(hi / s.d).astype(int)
        n = j - i + 1
        e = np.floor(np.log2(n + .5)).astype(int)
        out = np.empty(np.shape(lo))
        for k in np.unique(e):
            m = e == k
            T = s.T[k]
            out[m] = np.maximum(T[i[m]], T[j[m] - 2 ** k + 1])
        return out


def om(z):
    y = 2 - 2 * np.cos(z)
    return 1 + AL * y + BE * y * y + GA * y ** 3


def dom(z):
    y = 2 - 2 * np.cos(z)
    return (AL + 2 * BE * y + 3 * GA * y * y) * 2 * np.sin(z)


def s6(z):
    return (2 * np.sin(z / 2)) ** 6


def ds6(z):
    return 6 * (2 * np.sin(z / 2)) ** 5 * np.cos(z / 2)


def weights(deg, th0, th1, J):
    """w_j(th)^2 の箱の上の上限（j = -J..J）と、|j| > J の  w^2 と w^2 (z)^2 の和の上界"""
    j = np.arange(-J, J + 1)[:, None, None]
    n = 41
    th = th0 + (th1 - th0) * np.linspace(0, 1, n)[:, None]   # n x boxes
    th = np.maximum(th, 1e-3)               # theta -> 0 は極限（w_0 -> 1、ほかは theta^10 以下）なので除いてよい
    z = th[None] + 2 * pi * j
    f = ph(z) * (z if deg == 4 else 1)
    p = f ** 2
    w = p / p.sum(0)
    # 標本 41 点の間：隣との差の最大を足す（なめらかな関数の 1 次の余り）
    up = w.max(1) + abs(np.diff(w, axis=1)).max(1)
    den = p.sum(0).min(0)                   # 分母の下限（標本）
    k = np.arange(J + 1, 4000)
    zz = 2 * pi * k - pi
    g = (2 / zz) ** 6 * (1 + zz ** 2 / 60) * (zz if deg == 4 else 1)
    # theta -> 0 で、分母も尾も sin^12 で落ちるので、尾は分母の下限 .01 で割れば足りる
    dd = np.maximum(den * .98, 1e-3)
    s = np.minimum(1, (2 * np.sin(np.maximum(abs(th0), abs(th1)) / 2) / 2) ** 12)
    return up, 2 * (g ** 2).sum() * s / dd, 2 * (g ** 2 * zz ** 2).sum() * s / dd


def edge(phi0, phi1, umax):
    """||e_u|| の上界（u <= umax、向き [phi0, phi1]）。v_x について単調な事を使う"""
    n0, n1 = np.cos(phi1), np.cos(phi0)
    m0, m1 = np.sin(phi0), np.sin(phi1)
    y = np.linspace(0, 6, 1201)
    X = np.clip((umax - m0 * y) / n0, 0, None)
    assert X.max() < 2.1
    A, B = PH(X), DPH(X)
    a, b = PH(y), abs(DPH(y))
    f = A ** 2 * a ** 2 + (n1 * B * a + m1 * A * b) ** 2
    return np.sqrt(1.01 * f.sum() * (y[1] - y[0]) / n0)


def _B(x, d):                               # 端 0 から測った B5 の微分
    from math import comb, factorial
    return sum((-1) ** i * comb(6, i) * np.maximum(x - i, 0) ** (5 - d) for i in range(7)) / factorial(5 - d) * (x < 6)


def PH(x):
    return _B(x, 0) + _B(x, 2) / 60


def DPH(x):
    return _B(x, 1) + _B(x, 3) / 60


ELLS = (2.0, 3.0, 4.0, 8.0)


def sample(Q0, Q1, ell):
    """標本の不等式：|g(s)|^2 <= coth(k*ell/2)/(2k) * (k^2|g|_I^2 + |g'|_I^2)、I は s が中点、長さ ell、k は何でもよい"""
    k = np.sqrt(Q1 / Q0)
    return np.sqrt((k * k * Q0 + Q1) / (2 * k * np.tanh(k * ell / 2)))


def main(r0=2.346, r1=3.066, nr=24, nphi=128, nth=48, J=12):
    zmax = 2 * pi
    SO = Sup(om, LIPS[0], zmax)
    SDO = Sup(dom, LIPS[1], zmax)
    SA = Sup(lambda z: om(z) * s6(z), LIPS[2], zmax)
    SDA = Sup(lambda z: om(z) * ds6(z) + dom(z) * s6(z), LIPS[3], zmax)
    # 使った傾きの上限が足りる事（標本の差分で見る）
    z = np.linspace(0, 2 * pi, 200001)
    for f, L in zip((om, dom, lambda z: om(z) * s6(z), lambda z: om(z) * ds6(z) + dom(z) * s6(z)), LIPS):
        assert abs(np.diff(f(z))).max() / (z[1] - z[0]) < .99 * L, (abs(np.diff(f(z))).max() / (z[1] - z[0]), L)

    def rng(lo, hi):                        # |z| の区間を周期 2pi で折る
        w = np.floor(lo / (2 * pi)) * 2 * pi
        a, b = lo - w, hi - w
        full = b > 2 * pi
        return np.where(full, 0, a), np.where(full, 2 * pi, b)
    th = np.linspace(0, pi, nth + 1)
    W = {}
    for deg in (4, 5):
        W[deg] = weights(deg, th[:-1], th[1:], J)
    wa = np.maximum(W[4][0], W[5][0])       # a の空間は 5 次・4 次のどちらでもよい形
    ta = [np.maximum(W[4][i], W[5][i]) for i in (1, 2)]
    wb, tb = W[5][0], [W[5][1], W[5][2]]
    j = np.arange(-J, J + 1)[:, None]
    zl = np.minimum(abs(th[:-1] + 2 * pi * j), abs(th[1:] + 2 * pi * j))
    zh = np.maximum(abs(th[:-1] + 2 * pi * j), abs(th[1:] + 2 * pi * j))
    rs = np.linspace(r0, r1, nr + 1)
    ph_ = np.linspace(0, pi / 4, nphi + 1)
    best = {}
    rows = []
    for p0, p1 in zip(ph_[:-1], ph_[1:]):
        c0, c1, s0, s1 = np.cos(p1), np.cos(p0), np.sin(p0), np.sin(p1)
        umax = max(np.cos(p) + np.sin(p) for p in (p0, p1))
        e1, e2 = edge(p0, p1, umax), edge(p0, p1, s1)
        cot = 1 / np.tan(p1) if p1 > 0 else np.inf
        # 重なりの数（3 節 (う)）
        sc = max(np.sin(2 * p) / 2 for p in (p0, p1))
        Nx, Rx = 6, [int(np.floor(L * c1 + sc + 1e-9)) + 1 for L in ELLS]
        Ny = min(6, max(1, int(np.ceil(6 / (cot - 1) - 1e-9)))) if cot > 1 + 1e-9 else 6
        Ry = [int(np.floor(s1 * L + sc + 1e-9)) + 1 for L in ELLS]
        types = {'x1': (Nx, Rx, e1, max(abs(2 * s0 - c1), abs(2 * s1 - c0), 2 * s1), 1, 0),
                 'x2': (Nx, Rx, e2, max(abs(2 * s0 - c1), abs(3 * s1 - c0), abs(3 * s0 - c1), abs(2 * s1 - c0)), 7, c1),
                 'y1': (Ny, Ry, e1, 2 * c1, 1, 0)}
        if np.tan(p1) >= .5 - 1e-9:
            types['y2'] = (Ny, Ry, e2, max(3 * c1 - 2 * s0, 2 * c1), 7, s1)
        tot = np.zeros(nr)
        det = {}
        for name, (N, R, e, d, fac, extra) in types.items():
            v = np.zeros(nr)
            for ir in range(nr):
                xl, xh = zl / rs[ir + 1], zh / rs[ir]
                ax = SA, SDA, SO, SDO
                X = rng(xl * s0, xh * s1)
                Y = rng(xl * c0, xh * c1)
                if name[0] == 'x':
                    P, Q, nP, nQ = X, Y, c1, s1
                else:
                    P, Q, nP, nQ = Y, X, s1, c1
                A, dA, O, dO = SA(*P), SDA(*P), SO(*Q), SDO(*Q)
                tau = A * O
                dt = nP * dA * O + nQ * A * dO
                tau_a = fac * tau
                # b の列：x1・y1 は (d'^2 tau^2 + dt^2)、x2・y2 は三角不等式
                if fac == 1:
                    bb = d * d * tau ** 2 + dt ** 2
                else:
                    bb = ((fac * d + extra) * tau + fac * dt) ** 2
                q = wa * tau_a ** 2 + wb * bb
                T1, T2 = tau_a.max() ** 2, bb.max()
                # 尾：|j| > J では、周期の関数の全体の上限で抑える
                full = np.array([0.]), np.array([2 * pi])
                Am, dAm, Om, dOm = SA(*full)[0], SDA(*full)[0], SO(*full)[0], SDO(*full)[0]
                Tm = Am * Om
                Bm = ((fac * d + extra) * Tm + fac * (nP * dAm * Om + nQ * Am * dOm)) ** 2
                q0 = q.sum(0) + ta[0] * (fac * Tm) ** 2 + tb[0] * Bm
                q1 = (q * xh ** 2).sum(0) + (ta[1] * (fac * Tm) ** 2 + tb[1] * Bm) / rs[ir] ** 2
                S = min(np.sqrt(n) * sample(q0.max(), q1.max(), L) for n, L in zip(R, ELLS))
                v[ir] = e * np.sqrt(N) * S
            det[name] = v
            tot += v
        rows.append((p0, p1, tot, det))
    return rs, rows


def parallel(nr=36, nth=2000, J=40):
    """格子に平行な線：節点 1 つの汎関数の双対ノルムを、位相を捨てたフーリエの積分で抑える（3 節 (え)）"""
    SA = Sup(lambda z: om(z) * s6(z), LIPS[2], 2 * pi)
    th = np.linspace(0, pi, nth + 1)
    j = np.arange(-J, J + 1)[:, None]
    lo = np.minimum(abs(th[:-1] + 2 * pi * j), abs(th[1:] + 2 * pi * j))
    hi = np.maximum(abs(th[:-1] + 2 * pi * j), abs(th[1:] + 2 * pi * j))
    W = {d: weights(d, th[:-1], th[1:], J) for d in (4, 5)}
    e = edge(0., 0., 1.)
    rs = np.linspace(2.346, 3.066, nr + 1)
    k = np.arange(J + 1, 200000)
    out = []
    for ra, rb in zip(rs[:-1], rs[1:]):
        a, b = lo / rb, hi / ra
        w = np.floor(a / (2 * pi)) * 2 * pi
        A, B = a - w, b - w
        full = B > 2 * pi
        T = SA(np.where(full, 0, A), np.where(full, 2 * pi, B))
        I = {}
        for d in (4, 5):
            g = 2 * 260 * ((64 / 60 * 1.1) / (2 * pi * k - pi) ** (3 if d == 4 else 4)).sum()   # |j| > J の和（|omega s6| <= 248）
            den = np.sqrt(np.maximum((ph(np.maximum(th[:-1], 1e-3)) * (np.maximum(th[:-1], 1e-3) if d == 4 else 1)) ** 2, 1e-9))
            den = np.minimum(den[:], np.append(den[1:], den[-1]))
            s = (np.sin(np.minimum(th[1:], pi) / 2)) ** 6
            v = (np.sqrt(W[d][0]) * T).sum(0) + g * s / den
            I[d] = 2 * (v ** 2).sum() * (th[1] - th[0]) / (2 * pi * ra)
        out.append((max(I[4], I[5]) + 4 * I[5]) ** .5)
    out = np.array(out)
    print('平行：||e||の上界', round(e, 5), ' 節点 1 つ', round(e * out.max(), 4), '（比の下の端の箱）',
          ' 3 つまで（重なり 2 つ × 汎関数 3 つ、sqrt6 倍）', round(6 ** .5 * e * out.max(), 4))


if __name__ == '__main__':
    u = np.linspace(0, 2.1, 20001)
    assert (np.diff(PH(u)) >= 0).all() and (np.diff(DPH(u)) >= 0).all()
    rs, rows = main()
    for r_lo, r_hi in ((2.346, 2.376), (2.376, 2.406), (2.406, 3.066), (2.346, 3.066)):
        m = (rs[:-1] >= r_lo - 1e-9) & (rs[1:] <= r_hi + 1e-9)
        if m.any():
            k = max(rows, key=lambda x: x[2][m].max())
            print('r', r_lo, r_hi, '結びの分の上界（斜めの全部）', round(k[2][m].max(), 4), '向き', round(k[0], 4), round(k[1], 4),
                  {a: round(b[m].max(), 4) for a, b in k[3].items()})
    for i in range(0, len(rows), 8):
        p0, p1, t, d = rows[i]
        print(round(p0, 3), round(p1, 3), round(t.max(), 4), {a: round(b.max(), 4) for a, b in d.items()})
    parallel()

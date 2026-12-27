"""V-885-ori の共通の部品：基底 phi = B + B''/60（B ＝ 5 次の B スプライン）と、間隔 r のスプラインの波の重み。"""
import numpy as np
from math import comb

E1 = np.array([-(-1) ** k * comb(6, k) for k in range(1, 7)], float)              # 距離 1 の外挿：k = 1..6
_p = np.convolve(np.array([(-1) ** k * comb(6, k) for k in range(7)]), [1, 6])    # (1-x)^6 (1+6x)
assert _p[0] == 1 and _p[1] == 0
E2 = -_p[2:].astype(float)                                                        # 距離 2 の外挿：k = 2..7


def phi(x, d=0):
    """phi の d 階の導関数（d <= 3。d = 3 は区分ごと）。"""
    x = np.asarray(x, float)
    sg = np.where((x > 0) & (d % 2 == 1), -1.0, 1.0)                              # 偶関数：左の側で計算する（端の桁落ちを避ける）
    x = -abs(x)
    out = np.zeros_like(x)
    f = [1, 1, 2, 6, 24, 120]
    for j in range(7):
        t = np.maximum(x + 3 - j, 0.0)
        on = x + 3 - j > 0
        c = (-1) ** j * comb(6, j)
        n = 5 - d
        out += c * (t ** n if n > 0 else on * 1.0) / f[n]
        n -= 2
        if n >= 0:
            out += c * (t ** n if n > 0 else on * 1.0) / f[n] / 60
    return np.where(np.abs(x) < 3, out * sg, 0.0)


def phihat(xi):
    s = np.sinc(np.asarray(xi, float) / (2 * np.pi))
    return s ** 6 * (1 - np.asarray(xi, float) ** 2 / 60)


def gram(xi, der, K=12):
    """sum_k |(記号)(xi + 2 pi k)|^2。der = 1 は phi' の空間（値のデータ）、0 は phi の空間（法線の微分のデータ）。"""
    xi = np.asarray(xi, float)
    return sum((((xi + 2 * np.pi * k) if der else 1.0) * phihat(xi + 2 * np.pi * k)) ** 2 for k in range(-K, K + 1))


def w2(xi, der):
    """正規化した重み w(xi)^2：同じ theta の組 xi + 2 pi k（k は正負の両方）の和が 1。"""
    xi = np.asarray(xi, float)
    if der:                                     # xi = 2 pi k（k != 0）では 0、xi = 0 では 1
        return (xi * phihat(xi)) ** 2 / np.maximum(gram(xi, 1), 1e-300)
    return phihat(xi) ** 2 / gram(xi, 0)


def w2box(t0, t1, k, der, K=40):
    """角の箱 0 <= t0 <= theta <= t1 <= pi での、波 xi = theta + 2 pi k の重み^2 の (下, 上)。
    比 rho_k = (theta/|xi_k|)^p |1-xi_k^2/60|/(1-theta^2/60)（p = 5 が値、6 が法線の微分。正弦の因子は約せる）の
    端の値だけで囲む。|k| > K の和は、rho_k^2 <= (pi/|xi|)^(2p) (1.2+1.2 xi^2/60)^2 の和で足す。"""
    t0, t1 = np.asarray(t0, float), np.asarray(t1, float)
    p = 5 if der else 6

    def rho(k):
        a = np.minimum(abs(t0 + 2 * np.pi * k), abs(t1 + 2 * np.pi * k))
        b = np.maximum(abs(t0 + 2 * np.pi * k), abs(t1 + 2 * np.pi * k))
        ga, gb = 1 - a * a / 60, 1 - b * b / 60                     # 単調に減る
        hi = np.maximum(abs(ga), abs(gb))
        lo = np.where(ga * gb > 0, np.minimum(abs(ga), abs(gb)), 0.0)
        return ((t0 / b) ** p * lo / (1 - t0 ** 2 / 60), (t1 / a) ** p * hi / (1 - t1 ** 2 / 60))
    slo, shi = 0.0, 0.0
    for q in range(-K, K + 1):
        if q and q != k:
            l, h = rho(q)
            slo, shi = slo + l * l, shi + h * h
    shi = shi + 1e-9
    if k == 0:
        return 1 / (1 + shi) * (1 - 1e-13), 1 / (1 + slo) * (1 + 1e-13)
    l, h = rho(k)
    return l * l / (1 + shi + l * l) * (1 - 1e-13), h * h / (1 + slo + h * h) * (1 + 1e-13)


if __name__ == "__main__":
    print(phi(np.arange(3.)) - [8 / 15, 2 / 9, 1 / 90], phi(np.arange(3.), 1) - [0, -2 / 5, -1 / 20],
          phi(np.arange(3.), 2) - [-9 / 10, 4 / 15, 11 / 60])
    x = np.linspace(-3, 3, 60001); y = phi(x)
    for q in (1.3, 4.0, 8.0):
        print(q, np.trapezoid(y * np.cos(q * x), x) - phihat(q))
    print("外挿", E1, E2, [sum(E2 * np.arange(2., 8) ** p) for p in range(6)])
    th = np.linspace(-np.pi, np.pi, 9)
    for d in (0, 1):
        print(sum(w2(th + 1e-9 + 2 * np.pi * k, d) for k in range(-9, 10)), w2(np.pi - 1e-9, d))
    t = np.linspace(0, np.pi, 7)[1:]
    for d in (0, 1):
        for k in (-2, -1, 0, 1):
            lo, hi = w2box(t - 1e-4, t, k, d); e = w2(t - 5e-5 + 2 * np.pi * k, d)
            assert np.all(lo <= e * (1 + 1e-9)) and np.all(e <= hi * (1 + 1e-9)) and np.all(hi - lo < 2e-3)
    print("重みの箱：合")

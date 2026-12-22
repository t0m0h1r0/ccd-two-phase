#!/usr/bin/env python3
"""研究 #482 B 7960140874：変形した滴の、静止からの加速度の参照（C。CREST と別の道具）。

問題：周期の箱 L = 1、曲線 R(θ) = R0 (1 + ε cos mθ)、中心 c。内 L（ρ_L = 1）・外 H（ρ_H = r）。
各相で p は調和、[p] = p_L − p_H = σκ、(1/ρ)∂_n p は連続、p は周期。a_α = −∇p_α/ρ_α。
方式の名：**調和関数の展開の選点最小二乗**（内：(z−c)^n、外：周期の多重極＝Weierstrass の ζ とその導関数、q 級数）。
CREST・CCD とは無関係の作り。

    ref = Drop(m=2, eps=0.05, rho_H=1e3)
    ref.a_L(points)   # 内の相の加速度（点は (n,2)。曲線の内か上）
    ref.a_H(points)   # 外の相（周期。曲線の外か上）
    python3 design/checks/482_drop_acceleration.py --tools | --accuracy | --points <npz>
    evaluate(m, eps, r, points, label)   # 点と札（True＝内）をまとめて渡す形（中心 (0.506, 0.504)）
"""

from __future__ import annotations

import sys
from math import factorial

import numpy as np

Q2 = np.exp(-2 * np.pi)


def _cot_polys(jmax):
    """(d/dz)^j [π cot πz] = P_j(t)、t = cot πz。"""
    P = [np.polynomial.Polynomial([0, np.pi])]
    for _ in range(jmax):
        P.append(-np.pi * np.polynomial.Polynomial([1, 0, 1]) * P[-1].deriv())
    return P


def zeta_derivs(z, jmax, nq=60):
    """周期 1・i の Weierstrass ζ の 0..jmax 階（z は |Im z| < 1、格子点でない）。戻り：(jmax+1, n)。"""
    P = _cot_polys(jmax)
    t = 1.0 / np.tan(np.pi * z)
    out = np.array([P[j](t) for j in range(jmax + 1)], complex)
    out[0] += np.pi * z
    if jmax >= 1:
        out[1] += np.pi
    n = np.arange(1, nq + 1)
    c = 4 * np.pi * Q2 ** n / (1 - Q2 ** n)
    a = 2 * np.pi * n
    s = np.sin(np.outer(a, z))
    co = np.cos(np.outer(a, z))
    for j in range(jmax + 1):
        w = c * a ** j
        base = (s, co, -s, -co)[j % 4]
        out[j] += w @ base
    return out


class Drop:
    def __init__(self, m: int, eps: float, rho_H: float, *, R0: float = 0.25, center=(0.5, 0.5),
                 sigma: float = 1.0, rho_L: float = 1.0, K: int = 48, L: float = 1.0):
        self.m, self.eps, self.R0, self.c = m, eps, R0, complex(*center)
        self.sigma, self.rL, self.rH, self.K, self.L = sigma, rho_L, rho_H, K, L
        M = 6 * K
        th = 2 * np.pi * np.arange(M) / M
        z, n, kappa = self.boundary(th)
        vL, dL = self._inner(z - self.c)
        vH, dH = self._outer(z - self.c)
        A1 = np.hstack([vL, -vH])
        A2 = np.hstack([_normal(dL, n), -(rho_L / rho_H) * _normal(dH, n)])
        s2 = R0
        A = np.vstack([A1, s2 * A2])
        b = np.concatenate([sigma * kappa, np.zeros(M)])
        col = np.linalg.norm(A, axis=0)
        x = np.linalg.lstsq(A / col, b, rcond=1e-15)[0] / col
        k = vL.shape[1]
        self.xL, self.xH = x[:k], x[k:]
        self.residual = np.max(np.abs(A @ x - b))

    def boundary(self, th):
        e = np.exp(1j * th)
        R = self.R0 * (1 + self.eps * np.cos(self.m * th))
        R1 = -self.R0 * self.eps * self.m * np.sin(self.m * th)
        R2 = -self.R0 * self.eps * self.m ** 2 * np.cos(self.m * th)
        z = self.c + R * e
        tang = (R1 + 1j * R) * e
        n = -1j * tang / np.abs(tang)                         # 外向きの単位法線
        kappa = (R * R + 2 * R1 * R1 - R * R2) / (R * R + R1 * R1) ** 1.5
        return z, n, kappa

    # 内：1, Re/Im (w/R0)^k。戻り：値 (npt, ncol) と、勾配 (gx, gy)
    def _inner(self, w):
        k = np.arange(1, self.K + 1)
        u = (w[:, None] / self.R0) ** k
        du = k * (w[:, None] / self.R0) ** (k - 1) / self.R0
        v = np.hstack([np.ones((len(w), 1)), u.real, u.imag])
        gx = np.hstack([np.zeros((len(w), 1)), du.real, du.imag])
        gy = np.hstack([np.zeros((len(w), 1)), -du.imag, du.real])
        return v, (gx, gy)

    # 外：周期の多重極 k = 1..K（定数は L 側だけで足りる）
    def _outer(self, w):
        w = (w.real - self.L * np.round(w.real / self.L)) + 1j * (w.imag - self.L * np.round(w.imag / self.L))
        s = w / self.L
        Z = zeta_derivs(s, self.K)
        V, GX, GY = [], [], []
        for k in range(1, self.K + 1):
            f = (-1) ** (k - 1) * (self.R0 / self.L) ** k / factorial(k - 1)
            val = f * Z[k - 1]
            d = f * Z[k] / self.L                             # z の微分
            if k == 1:                                        # D = ζ − π z̄（周期・調和）
                re = val.real - f * np.pi * s.real
                im = val.imag + f * np.pi * s.imag
                gre = (d.real - f * np.pi / self.L, -d.imag)
                gim = (d.imag, d.real + f * np.pi / self.L)
            else:
                re, im = val.real, val.imag
                gre = (d.real, -d.imag)
                gim = (d.imag, d.real)
            V += [re, im]
            GX += [gre[0], gim[0]]
            GY += [gre[1], gim[1]]
        return np.array(V).T, (np.array(GX).T, np.array(GY).T)

    def a_L(self, pts):
        pts = np.asarray(pts, float)
        _, (gx, gy) = self._inner(pts[:, 0] + 1j * pts[:, 1] - self.c)
        return -np.stack([gx @ self.xL, gy @ self.xL], 1) / self.rL

    def a_H(self, pts):
        pts = np.asarray(pts, float)
        _, (gx, gy) = self._outer(pts[:, 0] + 1j * pts[:, 1] - self.c)
        return -np.stack([gx @ self.xH, gy @ self.xH], 1) / self.rH


def _normal(g, n):
    return g[0] * n.real[:, None] + g[1] * n.imag[:, None]


CENTER = (0.506, 0.504)                                       # B の問題・A の固定の中心
SHAPES = ((2, 0.05), (3, 0.1))


def evaluate(m: int, eps: float, r: float, pts: np.ndarray, label: np.ndarray, *, center=CENTER, K: int = 112):
    """点（(n,2)）と札（True ＝内 L）を渡すと、札の側の相の式で加速度を返す（曲線の少し外・内は解析の延長）。"""
    d = Drop(m, eps, r, center=center, K=K)
    pts, label = np.asarray(pts, float), np.asarray(label, bool)
    out = np.empty_like(pts)
    if label.any():
        out[label] = d.a_L(pts[label])
    if (~label).any():
        out[~label] = d.a_H(pts[~label])
    return out


def accuracy() -> int:
    """点を替えた差：K = 96 と 112 の解の差を、曲線の上・±δ（札と食い違う点の範囲）・内部・遠方で、相の加速度の最大で割る。"""
    bad = 0
    th = 2 * np.pi * (np.arange(720) + 0.31) / 720
    g = np.linspace(0.013, 0.987, 60)
    grid = np.array([(x, y) for x in g for y in g])
    for m, eps in SHAPES:
        for r in (1.0, 1e3):
            a, b = Drop(m, eps, r, center=CENTER, K=96), Drop(m, eps, r, center=CENTER, K=112)
            z, n, _ = a.boundary(th)
            R = np.abs(grid[:, 0] + 1j * grid[:, 1] - a.c)
            ang = np.angle(grid[:, 0] + 1j * grid[:, 1] - a.c)
            inside = R < a.R0 * (1 + eps * np.cos(m * ang))
            sets_L = {"曲線の上": z, "外へ 3e-3（L の延長）": z + 3e-3 * n, "内の格子": (grid[inside, 0] + 1j * grid[inside, 1])}
            sets_H = {"曲線の上": z, "内へ 3e-3（H の延長）": z - 3e-3 * n, "外の格子": (grid[~inside, 0] + 1j * grid[~inside, 1])}
            for name, fun, sets in (("a_L", "a_L", sets_L), ("a_H", "a_H", sets_H)):
                scale = np.abs(getattr(b, fun)(np.stack([z.real, z.imag], 1))).max()
                row = []
                for key, zz in sets.items():
                    P = np.stack([zz.real, zz.imag], 1)
                    row.append((key, np.abs(getattr(a, fun)(P) - getattr(b, fun)(P)).max() / scale))
                bad += any(v > 1e-8 for _, v in row)
                print(f"m={m} eps={eps} r={r:g} {name} 尺度 {scale:.3e}  " + "  ".join(f"{k}: {v:.1e}" for k, v in row)
                      + f"  境の残り {max(a.residual, b.residual):.1e}")
    print("== 全ての行で 1e-8 以下" if not bad else f"== 1e-8 を超える行 {bad}")
    return 1 if bad else 0


def tools() -> int:
    ok = {}
    # T0：周期性
    d = Drop(2, 0.05, 1.0)
    p = np.array([[0.93, 0.21], [0.02, 0.77], [0.5, 0.98]])
    for s in ((1, 0), (0, 1)):
        ok[f"T0 周期 {s}"] = (np.max(np.abs(d.a_H(p) - d.a_H(p + np.array(s)))), 1e-9)
    # T1：円は加速度 0
    d = Drop(2, 0.0, 1e3)
    q = d.c.real + 0.1 * np.array([1.0, 0.3]), d.c.imag + 0.1 * np.array([0.2, -1.0])
    ok["T1 円は静止"] = (max(np.abs(d.a_L(np.stack(q, 1))).max(), np.abs(d.a_H(p)).max()), 1e-10)
    # T2：小さい変形・大きい箱は線形の理論 a_n = −ω² ε R0 cos mθ、ω² = σ m(m²−1)/((ρ_L+ρ_H) R0³)
    for m, r in ((2, 1.0), (3, 1e3)):
        eps, L = 1e-6, 40.0
        d = Drop(m, eps, r, L=L, center=(20.0, 20.0), K=16)
        th = np.linspace(0, 2 * np.pi, 41)[:-1]
        z, n, _ = d.boundary(th)
        pts = np.stack([z.real, z.imag], 1)
        an = d.a_L(pts)[:, 0] * n.real + d.a_L(pts)[:, 1] * n.imag
        w2 = 1.0 * m * (m * m - 1) / ((1 + r) * 0.25 ** 3)
        ex = -w2 * eps * 0.25 * np.cos(m * th)
        ok[f"T2 線形の振動 m={m} r={r:g}"] = (np.max(np.abs(an - ex)) / np.max(np.abs(ex)), 2e-3)
    bad = 0
    for k, (v, lim) in ok.items():
        good = v <= lim
        bad += not good
        print(f"{'合' if good else '外れ'}  {k}: {v:.3e}（線 {lim:.0e}）")
    print(f"== 道具の行 {len(ok) - bad}/{len(ok)}")
    return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--tools"]:
        sys.exit(tools())
    if sys.argv[1:] == ["--accuracy"]:
        sys.exit(accuracy())
    if len(sys.argv) == 3 and sys.argv[1] == "--points":
        # 入力 .npz：x（(n,2)）・label（True＝内）・m・eps・r。出力：同じ名に .ref.npz（a）
        z = np.load(sys.argv[2])
        np.savez(sys.argv[2] + ".ref.npz", a=evaluate(int(z["m"]), float(z["eps"]), float(z["r"]), z["x"], z["label"]))
        sys.exit(0)
    print(__doc__)

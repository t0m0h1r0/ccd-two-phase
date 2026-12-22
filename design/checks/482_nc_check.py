#!/usr/bin/env python3
"""研究 #482 B 7957173635：高い密度比の偽の速度は格子 N でなく界面の節点の数 Nc で決まるか（C の独立の確かめ）。

方式の名：**代用の S**（5 次の B-spline の流れ関数の回転を相ごとに切った Galerkin）＋曲線の 5 次の周期 B-spline の乗数。
CCD の空間でも CREST の実装でもない。A の道具は読まず、写していない。
固定の円（中心 (0.53, 0.47)・R = 0.25、周期の箱 [0,1]²）。u* = ∇q/ρ_α、q = sin 2πx cos 4πy + ½ cos 2π(x+y)
（厳密な射影の答えは 0）。内＝軽い相（ρ = 1）、外＝重い相（ρ = r）。

流す前の見込み（C、この版を push してから流す）：
  (1) 軽い相の残り e_L は N = 32 → 48 でほぼ替わらず（2 倍以内）、Nc = 16 → 32 で 1 桁以上下がる。
  (2) 節点の間隔 2πR/Nc が h に近づくと拘束の行の最小の特異値が落ち、間隔 < h で滑らかな発散 0 の場の近似が
      悪くなる（ロッキングの入り口）。
"""

from __future__ import annotations

import sys

import numpy as np
from scipy.linalg import eigh, svd

CX, CY, R = 0.53, 0.47, 0.25
P = 2 * np.pi


def q(x, y):
    return np.sin(P * x) * np.cos(2 * P * y) + 0.5 * np.cos(P * (x + y))


def bspline5(t):
    """中心をそろえた 5 次の B-spline（台 [-3,3]）の値と導関数。"""
    v, d = np.zeros_like(t), np.zeros_like(t)
    for j, c in enumerate((1, -6, 15, -20, 15, -6, 1)):
        u = np.maximum(t + 3 - j, 0.0)
        v += c * u ** 5
        d += c * 5 * u ** 4
    return v / 120, d / 120


def local(t):
    """セルの中の局所の座標 t∈[0,1] で台に掛かる 6 つ（ずれ -2..3）の値と導関数。"""
    off = np.arange(-2, 4)
    v, d = bspline5(t[..., None] - off)
    return v, d


GX, GW = np.polynomial.legendre.leggauss(12)


def seg(a, b):
    return a + (GX + 1) * (b - a) / 2, GW * (b - a) / 2


def cell_points(N):
    """内の円の中の切れたセルの求積点（φ = 円の角の変数で x を切り、y は区間）。戻り：{(i,j): (x, y, w)}。"""
    h = 1.0 / N
    out = {}
    breaks = [-np.pi / 2, np.pi / 2]
    for i in range(N + 1):
        s = (i * h - CX) / R
        if -1 < s < 1:
            breaks.append(np.arcsin(s))
    for j in range(N + 1):
        c = (j * h - CY) / R
        if -1 < c < 1:
            a = np.arccos(abs(c))
            breaks += [a, -a]
    breaks = np.unique(breaks)
    for p0, p1 in zip(breaks[:-1], breaks[1:]):
        if p1 - p0 < 1e-13:
            continue
        ph, wph = seg(p0, p1)
        x = CX + R * np.sin(ph)
        half = R * np.cos(ph)
        wx = wph * half
        i = int(np.floor((CX + R * np.sin((p0 + p1) / 2)) / h))
        mid = R * np.cos((p0 + p1) / 2)
        for j in range(int(np.floor((CY - mid) / h)) - 1, int(np.floor((CY + mid) / h)) + 2):
            lo = np.maximum(CY - half, j * h)
            hi = np.minimum(CY + half, (j + 1) * h)
            if not np.any(hi - lo > 0):
                continue
            L = np.maximum(hi - lo, 0)
            yy = lo[:, None] + (GX[None, :] + 1) * L[:, None] / 2
            ww = wx[:, None] * GW[None, :] * L[:, None] / 2
            xx = np.repeat(x[:, None], len(GX), 1)
            out.setdefault((i, j), []).append((xx.ravel(), yy.ravel(), ww.ravel()))
    return {k: tuple(np.concatenate([p[m] for p in v]) for m in range(3)) for k, v in out.items()}


def cell_matrices(N, i, j, x, y, w):
    """セル (i,j) の点の上の 36 個の速度（curl ψ）。戻り：番号、U (36, npt)、V (36, npt)。"""
    h = 1.0 / N
    vx, dx = local(x / h - i)
    vy, dy = local(y / h - j)
    U = np.einsum("pa,pb->abp", vx, dy / h)
    V = -np.einsum("pa,pb->abp", dx / h, vy)
    off = np.arange(-2, 4)
    idx = (((i + off) % N)[:, None] * N + ((j + off) % N)[None, :]).ravel()
    return idx, U.reshape(36, -1), V.reshape(36, -1)


def assemble(N, smooth):
    """相ごとの質量行列と、滑らかな場 w との内積の右辺。"""
    h = 1.0 / N
    n = N * N
    M = [np.zeros((n + 2, n + 2)), np.zeros((n + 2, n + 2))]
    F = [np.zeros(n + 2), np.zeros(n + 2)]
    gx, gw = seg(0.0, h)
    inner = cell_points(N)
    for i in range(N):
        for j in range(N):
            X, Y = np.meshgrid(i * h + gx, j * h + gx, indexing="ij")
            W = np.outer(gw, gw)
            full = (X.ravel(), Y.ravel(), W.ravel())
            corners = [np.hypot((i + a) * h - CX, (j + b) * h - CY) for a in (0, 1) for b in (0, 1)]
            px = min(max(CX, i * h), (i + 1) * h)
            py = min(max(CY, j * h), (j + 1) * h)
            if max(corners) <= R:
                parts = [(0, full, 1.0)]
            elif np.hypot(px - CX, py - CY) >= R:
                parts = [(1, full, 1.0)]
            else:
                pin = inner.get((i, j))
                parts = [(1, full, 1.0)]
                if pin is not None:
                    parts += [(0, pin, 1.0), (1, pin, -1.0)]
            for ph, (x, y, w), sign in parts:
                idx, U, V = cell_matrices(N, i, j, x, y, w)
                if ph == 1:                                   # 外の相は一様な流れの 2 列を足す
                    idx = np.concatenate([idx, [n, n + 1]])
                    U = np.vstack([U, np.ones((1, len(w))), np.zeros((1, len(w)))])
                    V = np.vstack([V, np.zeros((1, len(w))), np.ones((1, len(w)))])
                ww = sign * w
                M[ph][np.ix_(idx, idx)] += (U * ww) @ U.T + (V * ww) @ V.T
                su, sv = smooth(x, y)
                F[ph][idx] += (U * ww) @ su + (V * ww) @ sv
    return M, F


def curve(N, Nc, tangential):
    """界面の行：B[k] = ∮ μ_k (v·n) ds、load = ∮ q (v·n) ds（内の相の向き）。接線の行は v·t。"""
    h = 1.0 / N
    br = list(np.linspace(0, P, Nc + 1))
    for i in range(N + 1):
        s = (i * h - CX) / R
        if -1 < s < 1:
            a = np.arccos(s)
            br += [a, P - a]
        s = (i * h - CY) / R
        if -1 < s < 1:
            a = np.arcsin(s) % P
            br += [a, (np.pi - np.arcsin(s)) % P]
    br = np.unique(br)
    n = N * N
    Bn, Bt, load = np.zeros((Nc, n + 2)), np.zeros((Nc, n + 2)), np.zeros(n + 2)
    for t0, t1 in zip(br[:-1], br[1:]):
        if t1 - t0 < 1e-13:
            continue
        th, w = seg(t0, t1)
        x, y = CX + R * np.cos(th), CY + R * np.sin(th)
        i = int(np.floor((CX + R * np.cos((t0 + t1) / 2)) / h))
        j = int(np.floor((CY + R * np.sin((t0 + t1) / 2)) / h))
        idx, U, V = cell_matrices(N, i, j, x, y, w)
        idx = np.concatenate([idx, [n, n + 1]])
        U = np.vstack([U, np.ones((1, len(w))), np.zeros((1, len(w)))])
        V = np.vstack([V, np.zeros((1, len(w))), np.ones((1, len(w)))])
        vn = (U * np.cos(th) + V * np.sin(th)) * R
        vt = (-U * np.sin(th) + V * np.cos(th)) * R
        s = th * Nc / P
        mu = np.zeros((Nc, len(w)))
        base = int(np.floor((t0 + t1) / 2 * Nc / P))
        for off in range(-2, 4):
            mu[(base + off) % Nc] += bspline5(s - (base + off))[0]
        np.add.at(Bn.T, idx, ((vn * w) @ mu.T))
        np.add.at(load, idx, (vn * w) @ q(x, y))
        if tangential:
            np.add.at(Bt.T, idx, ((vt * w) @ mu.T))
    return Bn, Bt, load


def whiten(M, tol):
    used = np.flatnonzero(np.diag(M) > 0)
    lam, V = eigh(M[np.ix_(used, used)])
    keep = lam > tol * lam[-1]
    T = np.zeros((len(M), keep.sum()))
    T[used] = V[:, keep] / np.sqrt(lam[keep])
    return T


def run(N, Ncs, ratios, tol=1e-12, tangential=False):
    smooth = lambda x, y: (np.sin(P * x) * np.cos(P * y), -np.cos(P * x) * np.sin(P * y))
    M, F = assemble(N, smooth)
    T = [whiten(M[0], tol), whiten(M[1], tol)]
    rows = []
    for Nc in Ncs:
        Bn, Bt, load = curve(N, Nc, tangential)
        B = np.vstack([Bn, Bt]) if tangential else Bn
        rec = {"N": N, "Nc": Nc, "spacing/h": P * R / Nc * N}
        for r in ratios:
            rho = (1.0, r)
            C = np.hstack([B @ T[0] / np.sqrt(rho[0]), -B @ T[1] / np.sqrt(rho[1])])
            U, s, Vt = svd(C, full_matrices=False)
            rank = int((s > 1e-10 * s[0]).sum())
            Z = Vt[:rank]
            d = np.concatenate([T[0].T @ load / np.sqrt(rho[0]), -(T[1].T @ load) / np.sqrt(rho[1])])
            a = d - Z.T @ (Z @ d)
            m = T[0].shape[1]
            eL = np.linalg.norm(a[:m]) / np.sqrt(rho[0])
            dw = np.concatenate([T[0].T @ F[0] * np.sqrt(rho[0]), T[1].T @ F[1] * np.sqrt(rho[1])])
            aw = dw - Z.T @ (Z @ dw)
            # 滑らかな場 w の相対の誤差（ρ のノルム）：‖w‖² − ‖Πw‖²
            norm2 = 0.5 * (rho[0] * np.pi * R * R + rho[1] * (1 - np.pi * R * R))     # ∫ρ|w|²（近似：相の面積 × 1/2）
            rec[r] = (eL, rank, s[rank - 1] / s[0], np.linalg.norm(aw) ** 2, norm2)
        rows.append(rec)
    return rows, (T[0].shape[1], T[1].shape[1])


def smooth_exact(rho):
    """∫ρ|w|² を求積で（w = (sin 2πx cos 2πy, −cos 2πx sin 2πy)）。"""
    N = 64
    M_in = cell_points(N)
    f = lambda x, y: (np.sin(P * x) * np.cos(P * y)) ** 2 + (np.cos(P * x) * np.sin(P * y)) ** 2
    inner = 0.0
    h = 1.0 / N
    gx, gw = seg(0.0, h)
    for i in range(N):
        for j in range(N):
            corners = [np.hypot((i + a) * h - CX, (j + b) * h - CY) for a in (0, 1) for b in (0, 1)]
            if max(corners) <= R:
                X, Y = np.meshgrid(i * h + gx, j * h + gx, indexing="ij")
                inner += np.sum(np.outer(gw, gw) * f(X, Y))
            elif (i, j) in M_in:
                x, y, w = M_in[(i, j)]
                inner += np.sum(w * f(x, y))
    return rho[0] * inner + rho[1] * (0.5 - inner)


def main() -> int:
    ratios = (1.0, 1e3, 1e6)
    for tang in (False, True):
        print(f"==== 拘束：{'法線＋接線' if tang else '法線だけ'}")
        for N in (32, 48):
            rows, dims = run(N, (16, 32, 48, 64, 96), ratios, tangential=tang)
            for rec in rows:
                line = f"N={N} Nc={rec['Nc']:3d} 間隔/h={rec['spacing/h']:.2f} "
                for r in ratios:
                    eL, rank, smin, proj, _ = rec[r]
                    ex = smooth_exact((1.0, r))
                    line += f"| r={r:.0e} e_L={eL:.2e} 滑らか={np.sqrt(max(ex - proj, 0) / ex):.1e} "
                line += f"| 階数 {rec[1.0][1]} σmin/σmax={rec[1.0][2]:.1e}"
                print(line, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

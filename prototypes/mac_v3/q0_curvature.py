"""Q0 (#640 G 7834180790, B 7836301497): curvature estimators on fixed geometry only (no flow).

Usage (from a checkout of the research repository's main, cwd = repo root):
    python3 <this file> --tools      # tool rows (known answers) only
    python3 <this file> --main OUT   # the main rows -> JSON

Estimators (method names):
  E0  exact curvature (control).
  E1  library height functions (basilisk_cupy.interface.curvature), face value = mean of available cells.
  E2  E1 cell values, face value weighted by w = 2 min(c, 1 - c) (proxy for the interface's distance to
      the cell centre; a G proposal, not a literature formula).
  E3a CCD (library ccd_matrices, periodic) applied to the column heights H (column averages):
      kappa = H'' / (1 + H'^2)^{3/2}.
  E3b same on F6 H (F6 = I + L/24 + 3 L^2/640: averages -> point values; interface geometry only).
  E4  variational CCD curvature, graph form (#640 B 7835067391 item 1/2): f = F6 H,
      D+- = D1 +- R, g(s) = s / sqrt(1 + s^2), a = (g(D+f) + g(D-f))/2, b = (g(D+f) - g(D-f))/2,
      kappa = D1 a - R b; R from item 2: h R f = sqrt(15) [-11 L f / 45 - (29 I + 4 C) w / 135], w = h^2 D2 f.
E3a/E3b/E4 are graph forms: defined on the periodic graph family only (not on the circle).
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.getcwd())
from basilisk_cupy import CartesianGrid  # noqa: E402
from basilisk_cupy.boundary import BoundaryConditions, Neumann, Periodic  # noqa: E402
from basilisk_cupy.discretization.ccd import ccd_matrices  # noqa: E402
import importlib  # noqa: E402
LC = importlib.import_module("basilisk_cupy.interface.curvature")
LH = importlib.import_module("basilisk_cupy.interface.heights")

TAU = 2.0 * math.pi


# ---------------------------------------------------------------- exact fractions
def _S(x, R):
    x = np.clip(x, -R, R)
    return 0.5 * (x * np.sqrt(np.maximum(R * R - x * x, 0.0)) + R * R * np.arcsin(x / R))


def _seg(lo, hi, R):
    """integral of sqrt(R^2 - x^2) over [lo, hi] (empty -> 0)."""
    return np.where(hi > lo, _S(hi, R) - _S(lo, R), 0.0)


def _G(a, b, R):
    """area of the disc |x| <= R (centre 0) with x <= a, y <= b."""
    a = np.clip(a, -R, R)
    xb = np.sqrt(np.maximum(R * R - b * b, 0.0))
    lo, hi = np.maximum(-xb, -R), np.minimum(xb, a)
    inner = np.maximum(hi - lo, 0.0)
    # b >= R
    g_top = 2.0 * _seg(-R, a, R)
    # 0 <= b < R: s + min(b, s): min = b on [-xb, xb], s outside
    g_pos = _seg(-R, a, R) + b * inner + _seg(-R, np.minimum(-xb, a), R) + _seg(np.maximum(xb, -R), a, R)
    # -R < b < 0: (b + s) on [-xb, xb]
    g_neg = b * inner + _seg(lo, hi, R)
    return np.where(b >= R, g_top, np.where(b >= 0, g_pos, np.where(b > -R, g_neg, 0.0)))


def circle_fractions(n, R, xc, yc):
    f = (np.arange(n + 1) / n)
    X0, Y0 = np.meshgrid(f[:-1] - xc, f[:-1] - yc, indexing="ij")
    X1, Y1 = X0 + 1.0 / n, Y0 + 1.0 / n
    A = _G(X1, Y1, R) - _G(X0, Y1, R) - _G(X1, Y0, R) + _G(X0, Y0, R)
    c = np.clip(A * n * n, 0.0, 1.0)
    # run 2 (#640 G): full / empty cells decided by geometry, not by the rounded area (run 1 counted
    # 1 - 1e-15 cells as interfacial)
    dxn = np.maximum(np.maximum(X0, -X1), 0.0)
    dyn = np.maximum(np.maximum(Y0, -Y1), 0.0)
    dxf = np.maximum(np.abs(X0), np.abs(X1))
    dyf = np.maximum(np.abs(Y0), np.abs(Y1))
    c = np.where(dxn * dxn + dyn * dyn >= R * R, 0.0, c)
    return np.where(dxf * dxf + dyf * dyf <= R * R, 1.0, c)


def circle_cut_cells(n, R, xc, yc):
    f = (np.arange(n + 1) / n)
    X0, Y0 = np.meshgrid(f[:-1] - xc, f[:-1] - yc, indexing="ij")
    X1, Y1 = X0 + 1.0 / n, Y0 + 1.0 / n
    dn = np.maximum(np.maximum(X0, -X1), 0.0) ** 2 + np.maximum(np.maximum(Y0, -Y1), 0.0) ** 2
    df = np.maximum(np.abs(X0), np.abs(X1)) ** 2 + np.maximum(np.abs(Y0), np.abs(Y1)) ** 2
    return int(((dn < R * R) & (df > R * R)).sum())


class Graph:
    """y = y0 + A sin(2 pi m x + phi) on [0, 1) periodic in x; fluid (c = 1) below."""

    def __init__(self, y0, A, m, phi):
        self.y0, self.A, self.m, self.phi = y0, A, m, phi

    def f(self, x):
        return self.y0 + self.A * np.sin(TAU * self.m * x + self.phi)

    def fp(self, x):
        return self.A * TAU * self.m * np.cos(TAU * self.m * x + self.phi)

    def fpp(self, x):
        return -self.A * (TAU * self.m) ** 2 * np.sin(TAU * self.m * x + self.phi)

    def kappa(self, x):
        return self.fpp(x) / (1.0 + self.fp(x) ** 2) ** 1.5

    def F(self, x):  # antiderivative of f
        return self.y0 * x - self.A * np.cos(TAU * self.m * x + self.phi) / (TAU * self.m)

    def roots(self, v, x0, x1):
        """x in (x0, x1) with f(x) = v."""
        s = (v - self.y0) / self.A
        if abs(s) >= 1.0:
            return []
        k = TAU * self.m
        out = []
        for base in (math.asin(s), math.pi - math.asin(s)):
            t0 = k * x0 + self.phi
            nlo = math.floor((t0 - base) / TAU) - 1
            for nn in range(nlo, nlo + int(k * (x1 - x0) / TAU) + 4):
                x = (base + TAU * nn - self.phi) / k
                if x0 < x < x1:
                    out.append(x)
        return sorted(out)

    def clamp_integral(self, x0, x1, yl, h):
        """integral over [x0, x1] of clamp(f - yl, 0, h)."""
        pts = sorted(set([x0, x1] + self.roots(yl, x0, x1) + self.roots(yl + h, x0, x1)))
        tot = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            v = self.f(0.5 * (a + b)) - yl
            if v >= h:
                tot += h * (b - a)
            elif v > 0:  # run 2: no cancellation (y0 x - yl x and the cos difference as a product)
                k = TAU * self.m
                ta, tb = k * a + self.phi, k * b + self.phi
                tot += (self.y0 - yl) * (b - a) + self.A * 2.0 * math.sin(0.5 * (ta + tb)) * math.sin(0.5 * (tb - ta)) / k
        return tot


def graph_fractions(n, g):
    h = 1.0 / n
    c = np.zeros((n, n))
    for i in range(n):
        x0, x1 = i * h, (i + 1) * h
        lo, hi = g.f(np.linspace(x0, x1, 65)).min() - g.A * 1e-3, g.f(np.linspace(x0, x1, 65)).max() + g.A * 1e-3
        jl, jh = max(int(math.floor(lo / h)) - 1, 0), min(int(math.floor(hi / h)) + 2, n)
        c[i, :jl] = 1.0
        for j in range(jl, jh):
            c[i, j] = g.clamp_integral(x0, x1, j * h, h) / (h * h)
    return np.clip(c, 0.0, 1.0)


# ---------------------------------------------------------------- library HF
def library_kappa(c, periodic_y):
    n = c.shape[0]
    grid = CartesianGrid((n, n))
    bc = BoundaryConditions()
    for ax, per in ((0, True), (1, periodic_y)):
        for side in (0, 1):
            bc.set((ax, side), Periodic() if per else Neumann(0.0))
    st = {}
    k = np.asarray(LC.curvature(np.clip(c, 0.0, 1.0), bc, grid, sigma=1.0, stats=st), float)
    return np.where(k == LH.NODATA, np.nan, k), st


# ---------------------------------------------------------------- CCD graph forms
def ccd_ops(n, h):
    D1, D2 = ccd_matrices(n, h, "periodic", "periodic")[:2]
    I = np.eye(n)
    S = np.roll(I, 1, axis=1)  # (S f)_i = f_{i+1}
    Sm = S.T
    C = 0.5 * (S + Sm)
    L = 2 * I - S - Sm
    R = math.sqrt(15.0) / h * (-11.0 * L / 45.0 - (29.0 * I + 4.0 * C) @ (h * h * D2) / 135.0)
    F6 = I + L / 24.0 + 3.0 * L @ L / 640.0
    return D1, D2, R, F6, L


def k_e3(H, D1, D2):
    p, q = D1 @ H, D2 @ H
    return q / (1.0 + p * p) ** 1.5


def g_of(s):
    return s / np.sqrt(1.0 + s * s)


def k_e4(f, D1, R):
    sp, sm = (D1 + R) @ f, (D1 - R) @ f
    a, b = 0.5 * (g_of(sp) + g_of(sm)), 0.5 * (g_of(sp) - g_of(sm))
    return D1 @ a - R @ b


# ---------------------------------------------------------------- faces (circle)
def face_values(k, c, rule):
    """face curvature on x- and y-faces (periodic): E1 mean of available cells, E2 weighted by 2 min(c, 1 - c)."""
    out = []
    for ax in (0, 1):
        kl, kr = k, np.roll(k, -1, axis=ax)
        cl, cr = c, np.roll(c, -1, axis=ax)
        if rule == "E1":
            wl, wr = (~np.isnan(kl)).astype(float), (~np.isnan(kr)).astype(float)
        else:
            wl = np.where(np.isnan(kl), 0.0, 2 * np.minimum(cl, 1 - cl))
            wr = np.where(np.isnan(kr), 0.0, 2 * np.minimum(cr, 1 - cr))
        ws = wl + wr
        kf = np.where(ws > 0, (np.nan_to_num(kl) * wl + np.nan_to_num(kr) * wr) / np.where(ws > 0, ws, 1), np.nan)
        dc = cr - cl
        out.append((kf, dc))
    return out


def circle_row(n, R, xc, yc, sign):
    c = circle_fractions(n, R, xc, yc)
    k1, st = library_kappa(c, True)
    k1 = sign * k1
    inter = (c > 0) & (c < 1)
    e = (k1[inter] - 1.0 / R) * R
    res = {"n": n, "R_h": R * n, "xc": xc, "yc": yc, "missing": int(np.isnan(k1[inter]).sum()),
           "E1_L2": float(np.sqrt(np.nanmean(e * e))), "E1_Linf": float(np.nanmax(np.abs(e))), "stats": st}
    for rule in ("E0", "E1", "E2"):
        kk = np.where(inter, 1.0 / R, np.nan) if rule == "E0" else k1
        fv = face_values(kk, c, "E1" if rule == "E0" else rule)
        sf, fx, fa, nmiss = [], 0.0, 0.0, 0
        comp = []
        for kf, dc in fv:
            m = dc != 0
            nmiss += int(np.isnan(kf[m]).sum())
            good = m & ~np.isnan(kf)
            sf.append((kf[good] - 1.0 / R) * R)
            F = kf[good] * dc[good]
            comp.append(float(abs(F.sum()) / max(np.abs(F).sum(), 1e-300)))
        s = np.concatenate(sf)
        res[rule + "_Sf"] = float(s.std())
        res[rule + "_force_rel"] = comp
        res[rule + "_face_missing"] = nmiss
    return res


def graph_row(n, g, sign):
    h = 1.0 / n
    x = (np.arange(n) + 0.5) * h
    c = graph_fractions(n, g)
    kex = g.kappa(x)
    k1, st = library_kappa(c, False)
    k1 = sign * k1
    inter = (c > 0) & (c < 1)
    e1 = (k1 - kex[:, None])[inter]
    H = c.sum(axis=1) * h
    D1, D2, R, F6, L = ccd_ops(n, h)
    f = F6 @ H
    out = {"n": n, "A": g.A, "m": g.m, "phi": g.phi, "y0": g.y0, "kmax": float(np.abs(kex).max()), "stats": st,
           "E1_missing": int(np.isnan(e1).sum())}
    scale = float(np.abs(kex).max())
    out["E1_L2"] = float(np.sqrt(np.nanmean(e1 * e1)) / scale)
    out["E1_Linf"] = float(np.nanmax(np.abs(e1)) / scale)
    # E1 vertical resultant on y-faces (CSF, face mean)
    kf, dc = face_values(np.where(inter, k1, np.nan), c, "E1")[1]
    m = (dc != 0) & ~np.isnan(kf)
    F = kf[m] * dc[m]
    out["E1_force_rel"] = float(abs(F.sum()) / np.abs(F).sum())
    for name, kk in (("E3a", k_e3(H, D1, D2)), ("E3b", k_e3(f, D1, D2)), ("E4", k_e4(f, D1, R))):
        e = kk - kex
        out[name + "_L2"] = float(np.sqrt(np.mean(e * e)) / scale)
        out[name + "_Linf"] = float(np.abs(e).max() / scale)
        out[name + "_force_rel"] = float(abs(kk.sum()) / np.abs(kk).sum())
        if name == "E4":
            out["E4_eta_x"] = float(abs(kk @ (D1 @ f)) / np.abs(kk).sum())
    return out


# ---------------------------------------------------------------- tool rows
def tools():
    rows = []
    # T1 circle fractions: total area = pi R^2
    for n in (8, 32, 128):
        c = circle_fractions(n, 0.25, 0.5 + 0.37 / n, 0.5 + 0.11 / n)
        rows.append(("T1 circle area rel err n=%d" % n, abs(c.sum() / n / n / (math.pi * 0.0625) - 1), 1e-13))
    # T1b graph fractions: column sums = exact column averages of f
    g = Graph(0.5, 0.1, 1, 0.3)
    for n in (16, 64):
        h = 1.0 / n
        c = graph_fractions(n, g)
        xf = np.arange(n + 1) * h
        Hex = (g.F(xf[1:]) - g.F(xf[:-1])) / h
        rows.append(("T1b graph column average err n=%d" % n, float(np.abs(c.sum(axis=1) * h - Hex).max()), 1e-13))
    # T1c (run 2) circle: interfacial cells = geometrically cut cells
    for n in (8, 32, 128):
        xc, yc = 0.5 + 0.37 / n, 0.5 + 0.11 / n
        c = circle_fractions(n, 0.25, xc, yc)
        rows.append(("T1c circle |#(0<c<1) - #cut| n=%d" % n, abs(int(((c > 0) & (c < 1)).sum()) - circle_cut_cells(n, 0.25, xc, yc)), 0))
    # T1d (run 2) graph: column heights vs a cancellation-free analytic column average, N = 256
    for A in (0.05, 0.3):
        g = Graph(0.5 + 0.1 / 256, A, 1, 0.3)
        n, h = 256, 1.0 / 256
        c = graph_fractions(n, g)
        k = TAU
        ta, tb = k * np.arange(n) * h + 0.3, k * np.arange(1, n + 1) * h + 0.3
        Hex = g.y0 + A * 2.0 * np.sin(0.5 * (ta + tb)) * np.sin(0.5 * (tb - ta)) / (k * h)
        rows.append(("T1d graph |H - exact average| N=256 A=%g" % A, float(np.abs(c.sum(axis=1) * h - Hex).max()), 1e-15))
    # T2 straight line (kappa = 0): library HF
    g0 = Graph(0.5 + 0.123 / 32, 1e-300, 1, 0.0)
    c = graph_fractions(32, g0)
    k1, _ = library_kappa(c, False)
    rows.append(("T2 HF flat line max|kappa| h (dimensionless)", float(np.nanmax(np.abs(k1))) / 32, 1e-12))
    # T3 CCD identity -D2 = D1^T D1 + R^T R, R symmetric, R 1 = 0
    for n in (16, 64):
        h = 1.0 / n
        D1, D2, R, F6, L = ccd_ops(n, h)
        sc = np.abs(D2).max()
        rows.append(("T3 -D2 - D1'D1 - R'R (rel) n=%d" % n, float(np.abs(-D2 - D1.T @ D1 - R.T @ R).max() / sc), 1e-12))
        rows.append(("T3 R - R' (rel) n=%d" % n, float(np.abs(R - R.T).max() / np.abs(R).max()), 1e-12))
        rows.append(("T3 R 1 (rel) n=%d" % n, float(np.abs(R @ np.ones(n)).max() / np.abs(R).max()), 1e-12))
    # T4 linearisation: E4 / D2 f -> 1 for small amplitude
    n, h = 32, 1.0 / 32
    D1, D2, R, F6, L = ccd_ops(n, h)
    x = (np.arange(n) + 0.5) * h
    for eps in (1e-3, 1e-5):
        f = eps * np.sin(TAU * 3 * x + 0.2)
        rows.append(("T4 |E4 - D2 f|/|D2 f| eps=%g" % eps, float(np.abs(k_e4(f, D1, R) - D2 @ f).max() / np.abs(D2 @ f).max()),
                     10 * eps * eps * (TAU * 3) ** 2))
    # T5 CCD on exact point values (6th order interior): slope of kappa error (graph)
    g = Graph(0.5, 0.05, 1, 0.3)
    errs = []
    for n in (16, 32, 64):
        h = 1.0 / n
        D1, D2, R, F6, L = ccd_ops(n, h)
        x = (np.arange(n) + 0.5) * h
        errs.append(np.abs(k_e3(g.f(x), D1, D2) - g.kappa(x)).max())
    rows.append(("T5 CCD on point values: last slope (>= 5)", math.log2(errs[-2] / errs[-1]), None))
    # T6 F6: exact averages -> point values, slope
    errs = []
    for n in (16, 32, 64):
        h = 1.0 / n
        _, _, _, F6, _ = ccd_ops(n, h)
        xf = np.arange(n + 1) * h
        Hex = (g.F(xf[1:]) - g.F(xf[:-1])) / h
        errs.append(np.abs(F6 @ Hex - g.f((xf[1:] + xf[:-1]) / 2)).max())
    rows.append(("T6 F6 averages->points: last slope (>= 5.5)", math.log2(errs[-2] / errs[-1]), None))
    # T7 sign convention of the library HF: circle (c = 1 inside) and graph (c = 1 below), median kappa
    c = circle_fractions(64, 0.25, 0.5, 0.5)
    k1, _ = library_kappa(c, True)
    rows.append(("T7 HF circle median kappa*R (sign)", float(np.nanmedian(k1) * 0.25), None))
    g = Graph(0.5, 0.05, 1, 0.0)
    c = graph_fractions(64, g)
    k1, _ = library_kappa(c, False)
    x = (np.arange(64) + 0.5) / 64
    i = int(np.argmax(np.abs(g.kappa(x))))
    rows.append(("T7 HF graph kappa / exact at max |kappa| column (sign)",
                 float(np.nanmedian(k1[i]) / g.kappa(x)[i]), None))
    return rows


def main(path):
    rng = np.random.default_rng(20261218)
    sign_c, sign_g = SIGNS
    out = {"circle": [], "graph": [], "short": [], "eta": [], "signs": SIGNS}
    R = 0.25
    for n in (8, 16, 32, 64, 128):  # R/h = 2 .. 32
        offs = rng.random((NOFF, 2)) / n
        for ox, oy in offs:
            out["circle"].append(circle_row(n, R, 0.5 + ox, 0.5 + oy, sign_c))
    for A in (0.05, 0.1, 0.3):  # max slope 0.31, 0.63, 1.88
        for k in range(4):  # grid phases
            for n in (16, 32, 64, 128, 256):
                g = Graph(0.5 + (k / 4.0 + 0.1) / n, A, 1, 0.3 + k * TAU / 4.0 / n)
                out["graph"].append(graph_row(n, g, sign_g))
    n = 64
    for m in (16, 8, 4, 2):  # wavelength / h = 4, 8, 16, 32
        for slope in (0.3, 1.0):
            g = Graph(0.5 + 0.1 / n, slope / (TAU * m), m, 0.3)
            r = graph_row(n, g, sign_g)
            r["lam_h"] = n / m
            r["slope"] = slope
            out["short"].append(r)
    for n in (16, 32, 64, 128):  # item 4 configuration: A = h/2, wavelength 4h, phi = pi/8
        h = 1.0 / n
        D1, D2, Rm, F6, L = ccd_ops(n, h)
        j = np.arange(n)
        f = 0.5 * h * np.sin(math.pi * j / 2 + math.pi / 8)
        kk = k_e4(f, D1, Rm)
        out["eta"].append({"n": n, "eta_x": float(abs(kk @ (D1 @ f)) / np.abs(kk).sum())})
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)


NOFF = 20
SIGNS = (1.0, -1.0)  # from T7: library kappa > 0 for c = 1 inside a circle; graph (c = 1 below) = -exact

if __name__ == "__main__":
    if sys.argv[1] == "--tools":
        for name, v, line in tools():
            ok = "" if line is None else ("  ok" if v <= line else "  OUT (line %.1e)" % line)
            print("%-60s %.6e%s" % (name, v, ok))
    else:
        main(sys.argv[2])

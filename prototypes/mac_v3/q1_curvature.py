"""Q1 (#640 B 7836469932): #459's static drop (stage1.drop_run, n = 32, rho 1 / 1e-3, t = 1) with the curvature
estimator swapped. G's local file (not pushed); the library is not changed.

Estimators (method names):
  E1   library height functions (surface.cell_curvature), face value = mean of the defined neighbours
       (gravity._face_value) -- the R-0 path re-implemented here (tool row: reproduces R-0).
  E2   E1's cell values, face value weighted by w = 2 min(c, 1 - c).
  E3a  local window: 7 columns (W = 3) of heights (column sums over 2K + 1 cells, K = w + 2) along the direction of the larger
       |grad c| component; CCD (library ccd_matrices, 'extrapolate' closure, n = 7) on the heights treated as point
       values; kappa = Y''/(1 + Y'^2)^{3/2} at the centre column.
  E4   the same window, variational CCD curvature (#640 B 7835067391 item 1/2) with f = the window heights (no F6:
       the window has no room for it): D+- = D1 +- R, kappa = D1 a - R b at the centre. Window ends: R's first and
       last rows are 0 (D+- = D1 there); interior rows h R f = sqrt(15)[-11 L f/45 - (29 I + 4 C) w/135],
       w = h^2 D2 f, L and C the 3-point stencils inside the window.
  E3b  E3a on F6 H (F6 = I + L/24 + 3 L^2/640, averages -> point values, interface geometry only): 11 columns of
       heights (W + 2), F6 on the central 7 with full stencils, then the 7-column CCD (B 7836469932's follow-up).
  A window is valid when every column's bottom (fluid side) cell is full (c >= 1 - 1e-9) and its top cell empty
  (c <= 1e-9). Invalid window -> the cell keeps E1's value (counted as 'fallback').
  Sign: the library's convention (kappa > 0 for a drop, c = 1 inside): kappa = -s Y''/(...), s = +1 when the fluid
  is on the low side of the heights' axis.
"""
import math

import numpy as np

W = 3
TOL_FULL = 1e-9
_STATS = {"cells": 0, "fallback": 0}


def window_ops(h):
    from basilisk_cupy.discretization.ccd import ccd_matrices
    n = 2 * W + 1
    D1, D2 = ccd_matrices(n, h, "extrapolate", "extrapolate")[:2]
    I = np.eye(n)
    S = np.eye(n, k=1)
    L = 2 * I - S - S.T
    C = 0.5 * (S + S.T)
    R = math.sqrt(15.0) / h * (-11.0 * L / 45.0 - (29.0 * I + 4.0 * C) @ (h * h * D2) / 135.0)
    R[0, :] = 0.0
    R[-1, :] = 0.0
    return D1, D2, R


def _g(s):
    return s / np.sqrt(1.0 + s * s)


def graph_kappa(Y, ops, kind):
    D1, D2, R = ops
    if kind in ("E3a", "E3b"):
        p, q = D1 @ Y, D2 @ Y
        return (q / (1.0 + p * p) ** 1.5)[W]
    sp, sm = (D1 + R) @ Y, (D1 - R) @ Y
    a, b = 0.5 * (_g(sp) + _g(sm)), 0.5 * (_g(sp) - _g(sm))
    return (D1 @ a - R @ b)[W]


def F6_window():
    n = 2 * (W + 2) + 1
    I = np.eye(n)
    S = np.eye(n, k=1)
    L = 2 * I - S - S.T
    F = I + L / 24.0 + 3.0 * L @ L / 640.0
    return F[2:-2]          # rows of the central 2W+1 columns (full stencils only)


def window_heights(c, i, j, h, w=W, K=None):
    """(Y, s) or None: Y the 2W+1 heights along the normal axis, s = +1 fluid low side / -1 high side."""
    K = w + 2 if K is None else K   # column height K = w + 2: slope <= 1 shifts the interface by <= w cells over the window
    n0, n1 = c.shape
    nx = c[(i + 1) % n0, j] - c[(i - 1) % n0, j]
    ny = c[i, (j + 1) % n1] - c[i, (j - 1) % n1]
    if abs(ny) >= abs(nx):           # heights along y, columns along x
        cols = [c[(i + m) % n0, [(j + k) % n1 for k in range(-K, K + 1)]] for m in range(-w, w + 1)]
        low = ny < 0
    else:                            # heights along x, columns along y
        cols = [c[[(i + k) % n0 for k in range(-K, K + 1)], (j + m) % n1] for m in range(-w, w + 1)]
        low = nx < 0
    Y = np.empty(2 * w + 1)
    for m, col in enumerate(cols):
        if low:
            if col[0] < 1 - TOL_FULL or col[-1] > TOL_FULL:
                return None
            Y[m] = col.sum() * h
        else:
            if col[0] > TOL_FULL or col[-1] < 1 - TOL_FULL:
                return None
            Y[m] = col.sum() * h
    return Y, (1.0 if low else -1.0)


def est_kappa(g, f, sigma, est):
    from prototypes.mac_v3.surface import cell_curvature
    k1 = cell_curvature(g, f, sigma)
    if est in ("E1", "E2"):
        return k1
    h = g.h
    ops = window_ops(h)
    out = k1.copy()
    fb = np.zeros(k1.shape, bool)
    _STATS["mask"] = fb
    for i, j in np.argwhere(np.isfinite(k1)):
        _STATS["cells"] += 1
        r = window_heights(f, i, j, h, W + 2 if est == "E3b" else W)
        if r is None:
            _STATS["fallback"] += 1
            fb[i, j] = True
            continue
        Y, s = r
        if est == "E3b":
            Y = F6_window() @ Y
        # Y = sum c h (fluid low side: y_int - base; high side: top - y_int): library kappa = -Y''/(..) in both
        out[i, j] = -sigma * graph_kappa(Y, ops, est)
    return out


def face_force(g, f, sk, est):
    from prototypes.mac_v3.gravity import _face_value
    h = g.h
    out = []
    for ax in (0, 1):
        ff, kk = (f, sk) if ax == 0 else (f.T, sk.T)
        fl, fr = np.roll(ff, 1, 0), ff
        kl, kr = np.roll(kk, 1, 0), kk
        if est == "E2":
            wl = np.where(np.isfinite(kl), 2 * np.minimum(fl, 1 - fl), 0.0)
            wr = np.where(np.isfinite(kr), 2 * np.minimum(fr, 1 - fr), 0.0)
            ws = wl + wr
            kf = np.where(ws > 0, (np.nan_to_num(kl) * wl + np.nan_to_num(kr) * wr) / np.where(ws > 0, ws, 1.0),
                          _face_value(kl, kr))
        else:
            kf = _face_value(kl, kr)
        F = np.where(fr != fl, kf * (fr - fl), 0.0) / h
        out.append(F if ax == 0 else F.T)
    return out[0], out[1]


def make_tension_force(orig):
    def tension_force(g, f, sigma, mode="exact", kappa=None, f_old=None):
        if not str(mode).startswith("q1:"):
            return orig(g, f, sigma, mode, kappa, f_old)
        est = mode[3:]
        from prototypes.mac_v3.gravity import phi_bar
        sk = est_kappa(g, f, sigma, est)
        if f_old is not None:
            sk = phi_bar(sk, est_kappa(g, f_old, sigma, est))
        return face_force(g, f, sk, est)
    return tension_force


def install():
    import prototypes.mac_v3.surface as S
    if not getattr(S.tension_force, "_q1", False):
        tf = make_tension_force(S.tension_force)
        tf._q1 = True
        S.tension_force = tf

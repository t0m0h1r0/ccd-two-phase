"""Cut cells of the unit periodic box (grid N, h = 1/N) by the closed spline curve z(sigma) (curve.py). Curve CCW: inside on the left.
Pieces: per cell, the curve pieces inside the cell (sigma ranges split at all grid-line crossings) and the cell-edge pieces (split at crossings).
Assumes the curve lies inside the box away from its boundary (no periodic wrap of the curve)."""
import sys, math, numpy as np
pass
from ba import F
from curve import evalz
def seg_poly(c, j):
    """polynomial coefficients (ascending, complex) of z(j + xi), xi in [0, 1]."""
    Nc = len(c); idx = (j + np.arange(-2, 4)) % Nc
    return F @ c[idx]
def _roots_monotone(q, lo, hi, val):
    """root of polynomial q (ascending) - val on [lo, hi] where q is monotone and brackets val: bisection then Newton polish."""
    f = lambda x: np.polyval(q[::-1], x) - val
    a, b = lo, hi; fa = f(a)
    for _ in range(200):
        m = 0.5*(a + b); fm = f(m)
        if (fm > 0) == (fa > 0): a, fa = m, fm
        else: b = m
        if b - a < 1e-17: break
    return 0.5*(a + b)
def crossings(c, N):
    """all sigma in [0, Nc) where Re z or Im z equals a grid line k/N. Each unit segment is split at the real roots of the
    derivative (monotone pieces); on each piece every grid value strictly between the piece end values gives one root (bracketed).
    Grid values equal to an end value to within 1e-15 (tangency / knot) are taken at that end."""
    Nc = len(c); out = []
    for j in range(Nc):
        p = seg_poly(c, j)
        for comp in (p.real, p.imag):
            dr = np.roots(np.polyder(comp[::-1]))
            ex = sorted(r.real for r in dr if abs(r.imag) < 1e-7 and 0 < r.real < 1)
            pts = [0.0] + ex + [1.0]
            for a, b in zip(pts[:-1], pts[1:]):
                va, vb = np.polyval(comp[::-1], a), np.polyval(comp[::-1], b); lo, hi = min(va, vb), max(va, vb)
                for k in range(int(math.floor(lo*N)) - 1, int(math.ceil(hi*N)) + 2):
                    g = k/N
                    if lo < g < hi and abs(g - va) > 1e-15 and abs(g - vb) > 1e-15:
                        out.append(j + _roots_monotone(comp, a, b, g))
                    elif abs(g - va) <= 1e-15 and a == 0.0:
                        out.append(float(j))
    return np.array(sorted(out))
def curve_pieces(c, N):
    """list of (cell (i, k), sigma_a, sigma_b): the curve split at grid crossings and at segment knots."""
    Nc = len(c); br = np.unique(np.concatenate([crossings(c, N), np.arange(Nc, dtype=float)]))
    br = np.append(br, br[0] + Nc); out = []
    for a, b in zip(br[:-1], br[1:]):
        if b - a < 1e-15: continue
        zm = evalz(c, np.array([(0.5*(a + b)) % Nc]))[0]
        out.append(((int(math.floor(zm.real*N)), int(math.floor(zm.imag*N))), a, b))
    return out
def gauss_on(a, b, n):
    g, w = np.polynomial.legendre.leggauss(n); return 0.5*(b - a)*g + 0.5*(a + b), 0.5*(b - a)*w
def curve_line_int(c, pieces, f, n, split=True):
    """per cell: sum over its curve pieces of int f(z, dz) along sigma (f returns integrand times dsigma-free form).
    split=False (negative control): integrate whole unit segments with Gauss n and keep points whose position lies in the cell."""
    Nc = len(c); out = {}
    if split:
        for cell, a, b in pieces:
            s, w = gauss_on(a, b, n); s = s % Nc; z, dz = evalz(c, s), evalz(c, s, 1)
            out[cell] = out.get(cell, 0.0) + float(np.sum(w*f(z, dz)))
    else:
        cells = {p[0] for p in pieces}; N = None
        return None
    return out
def inside_exact(c, p):
    """parity of crossings of the upward vertical ray from p with the curve (exact roots on monotone pieces of Re z)."""
    Nc = len(c); cnt = 0
    for j in range(Nc):
        q = seg_poly(c, j); comp = q.real
        dr = np.roots(np.polyder(comp[::-1])); ex = sorted(r.real for r in dr if abs(r.imag) < 1e-7 and 0 < r.real < 1)
        pts = [0.0] + ex + [1.0]
        for a, b in zip(pts[:-1], pts[1:]):
            va, vb = np.polyval(comp[::-1], a), np.polyval(comp[::-1], b)
            lo, hi = min(va, vb), max(va, vb)
            if lo <= p.real < hi or (lo < p.real <= hi and False):
                if va == vb: continue
                x = _roots_monotone(comp, a, b, p.real)
                if np.polyval(q.imag[::-1], x) > p.imag: cnt += 1
    return cnt % 2 == 1

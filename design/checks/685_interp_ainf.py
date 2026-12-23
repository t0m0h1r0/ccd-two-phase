"""#685 (B 7990494201, C): interpolation part of the trial field W = chi(d)(p(s) + nu(s) d), a = infinity, with the 7-point quasi-interpolation
(symbol matching 1/sigma through theta^6), straight line, h = 1. On the line the error symbols are exact (chi = 1 there):
value data: |a_m - delta|, |n.(xi+2 pi m) a_m|; derivative data: |d_eta a_m|, |a_m + n.(xi+2 pi m) d_eta a_m - delta|; a_m = c(xi_x)c(xi_y) b(xi_x+2 pi m_x) b(xi_y+2 pi m_y).
Multiplier splines: alias K = (theta + 2 pi j)/r with weight w_j. usage: CREST_A on sys.path for pphi."""
import sys, os, numpy as np
sys.path.insert(0, os.environ["CREST_A"])
from t4 import pphi
g, w = np.polynomial.legendre.leggauss(30)
x = np.concatenate([j + (g + 1)/2 for j in range(-3, 3)]); W = np.tile(w/2, 6); P = pphi(x, 64)
def bhat(t): return np.cos(np.multiply.outer(t, x)) @ (W*P)
def dbhat(t): return -np.sin(np.multiply.outer(t, x)) @ (W*P*x)
nod = np.array([pphi(np.array([float(j)]), 64)[0] for j in range(-3, 4)]); sig = lambda t: np.cos(np.multiply.outer(t, np.arange(-3, 4))) @ nod
# c(theta) = c0 + 2 sum c_k cos(k theta): match the Taylor series of 1/sigma through theta^6
f = np.linalg.solve(np.array([[1.0, 2, 2, 2], [0, -1, -4, -9], [0, 1/12, 16/12, 81/12], [0, -1/360, -64/360, -729/360]]),
    (lambda m: (lambda s0, s2, s4, s6: [1/s0, -s2/s0**2, s2**2/s0**3 - s4/s0**2, -s2**3/s0**4 + 2*s2*s4/s0**3 - s6/s0**2])(m[0], -m[1]/2, m[2]/24, -m[3]/720))([nod @ np.arange(-3, 4)**p for p in (0, 2, 4, 6)]))
cq = lambda t: f[0] + 2*sum(f[k]*np.cos(k*t) for k in (1, 2, 3)); dcq = lambda t: -2*sum(k*f[k]*np.sin(k*t) for k in (1, 2, 3))
print("kernel:", np.round(f, 8), " tool c*sigma - 1 at theta = .1, .2:", " ".join("%.2e" % (cq(t)*sig(t) - 1) for t in (.1, .2)))
def cols(k, M=4, nth=181):
    th = np.linspace(0, 2*np.pi, nth); tx, ty = np.cos(th), np.sin(th); nx, ny = -ty, tx; X, Y = k*tx, k*ty
    A = [0.0]*4
    for mx in range(-M, M + 1):
        bx, dx = bhat(X + 2*np.pi*mx), dbhat(X + 2*np.pi*mx); cx, ex = cq(X), dcq(X)
        for my in range(-M, M + 1):
            by, dy = bhat(Y + 2*np.pi*my), dbhat(Y + 2*np.pi*my); cy, ey = cq(Y), dcq(Y); d0 = 1.0 if mx == my == 0 else 0.0
            a = cx*bx*cy*by; da = (ex*bx + cx*dx)*cy*by*nx + cx*bx*(ey*by + cy*dy)*ny; nz = (X + 2*np.pi*mx)*nx + (Y + 2*np.pi*my)*ny
            A[0] = A[0] + np.abs(a - d0); A[1] = A[1] + np.abs(nz*a); A[2] = A[2] + np.abs(da); A[3] = A[3] + np.abs(a + nz*da - d0)
    val = np.sqrt(A[0]**2 + A[1]**2).max(); der = np.sqrt(A[2]**2 + A[3]**2).max(); return float(val), float(der)
cache = {}
def ek(k):
    key = round(k, 7)
    if key not in cache: cache[key] = cols(k)
    return cache[key]
for r in (3.0, 2.4):
    J = range(-3, 4); ths = np.linspace(1e-3, np.pi, 49); out = []
    for name, col, gh in (("p, q (value data)", 0, lambda t: t*bhat(t)), ("nu (derivative data)", 1, bhat)):
        best = 0.0
        for th in ths:
            t = np.array([th + 2*np.pi*j for j in J]); wt = np.abs(gh(t)); wt = wt/np.sqrt((wt**2).sum())
            best = max(best, sum(wt[i]*ek(abs(t[i])/r)[col] for i in range(len(t)) if wt[i] > 1e-7))
        out.append(best); print("r=%.1f  %s: %.4f   (band end k=pi/r alone: %.4f)" % (r, name, best, ek(np.pi/r)[col]))
    c = np.hypot(*out); print("r=%.1f  group bound sqrt(e_p^2 + e_nu^2) = %.4f ; two phases x 1.618 = %.4f" % (r, c, 1.618034*c))

"""#685 (B 7989108235, C): upper bound of the full-lattice interpolation part of the trial-field error (no ties), r = H_c/h, width a (h = 1).
S basis phi~ (nodal interpolation: coefficient symbol divided by sigma). Data wave k along the line, normal profile exp(-(d/a)^2) (value data) and
d exp(-(d/a)^2) (derivative data). Bound = sum_m int |rho^| sup_{k, angle} |alias coefficient| d eta. usage: CREST_A on sys.path for pphi."""
import sys, os, numpy as np
sys.path.insert(0, os.environ["CREST_A"])
from t4 import pphi
g, w = np.polynomial.legendre.leggauss(30)
x = np.concatenate([j + (g + 1)/2 for j in range(-3, 3)]); W = np.tile(w/2, 6); P = pphi(x, 64)          # phi~ on [-3, 3]
def bhat(t): return np.cos(np.multiply.outer(t, x)) @ (W*P)
nod = np.array([pphi(np.array([float(j)]), 64)[0] for j in range(-3, 4)]); sig = lambda t: np.cos(np.multiply.outer(t, np.arange(-3, 4))) @ nod
print("tools: phi~(0,1,2) =", np.round(nod[3:6], 12), " int phi~ = %.12f" % (W @ P), " bhat(2 pi) = %.1e" % bhat(2*np.pi), " sigma(pi) = %.12f" % sig(np.pi))
def bound(r, a, M=4, nk=25, nth=46, neta=241):
    k = np.linspace(-np.pi/r, np.pi/r, nk); th = np.linspace(0, np.pi/4, nth); E = 10.0/a; eta = np.linspace(-E, E, neta); de = eta[1] - eta[0]
    rho = a/(2*np.sqrt(np.pi))*np.exp(-a*a*eta**2/4); K, T = np.meshgrid(k, th, indexing="ij"); tx, ty = np.cos(T), np.sin(T); nx, ny = -ty, tx
    xi = K[..., None]*tx[..., None] + eta*nx[..., None]; yi = K[..., None]*ty[..., None] + eta*ny[..., None]
    ms = range(-M, M + 1); bx = {m: bhat(xi + 2*np.pi*m)/sig(xi) for m in ms}; by = {m: bhat(yi + 2*np.pi*m)/sig(yi) for m in ms}
    ev = np.zeros((len(k), len(th), neta, 0)); tot = [0.0, 0.0]; V = np.zeros((neta,)); D = np.zeros((neta,))
    for mx in ms:
        for my in ms:
            c = bx[mx]*by[my]; d0 = 1.0 if mx == 0 and my == 0 else 0.0
            V = np.abs(c - d0).max((0, 1)); D = np.abs(c*((xi + 2*np.pi*mx)*nx[..., None] + (yi + 2*np.pi*my)*ny[..., None]) - d0*eta).max((0, 1))
            tot[0] += V; tot[1] += D
    w0, w1 = rho*de, (a*a/2)*np.abs(eta)*rho*de
    Mx = np.array([[w0 @ tot[0], w1 @ tot[0]], [w0 @ tot[1], w1 @ tot[1]]])   # rows: value / derivative error; columns: value / derivative data
    return Mx, float(np.linalg.norm(Mx, 2))
for r, a in ((3.0, 4.0), (3.0, 3.0), (2.4, 4.0)):
    for M, ne in ((3, 161), (4, 241)):
        Mx, n = bound(r, a, M=M, neta=ne)
        print("r=%.1f a=%.0fh M=%d neta=%d  matrix %s  norm %.4f" % (r, a, M, ne, np.round(Mx, 5).tolist(), n))

# spline data (not band limited): multiplier alias K_j = (theta + 2 pi j)/r with weight w_j(theta); bound = sup_theta sum_j e(|K_j|) w_j
def e_of_k(k, a, M=4, nth=46, neta=241):
    th = np.linspace(0, np.pi/4, nth); E = 10.0/a; eta = np.linspace(-E, E, neta); de = eta[1] - eta[0]; rho = a/(2*np.sqrt(np.pi))*np.exp(-a*a*eta**2/4)
    V = D = 0.0; tx, ty = np.cos(th)[:, None], np.sin(th)[:, None]; nx, ny = -ty, tx; out = np.zeros(2); tv = 0; td = 0
    for s in (1, -1):
        xi = s*k*tx + eta*nx; yi = s*k*ty + eta*ny; a1 = 0; a2 = 0
        for mx in range(-M, M + 1):
            bx = bhat(xi + 2*np.pi*mx)/sig(xi)
            for my in range(-M, M + 1):
                c = bx*bhat(yi + 2*np.pi*my)/sig(yi); d0 = 1.0 if mx == 0 and my == 0 else 0.0
                a1 = a1 + np.abs(c - d0).max(0); a2 = a2 + np.abs(c*((xi + 2*np.pi*mx)*nx + (yi + 2*np.pi*my)*ny) - d0*eta).max(0)
        w0, w1 = rho*de, (a*a/2)*np.abs(eta)*rho*de
        tv = max(tv, np.linalg.norm(np.array([[w0 @ a1, w1 @ a1], [w0 @ a2, w1 @ a2]]), 2))
    return float(tv)
for r, a in ((3.0, 4.0), (2.4, 4.0)):
    J = range(-3, 4); ths = np.linspace(1e-3, np.pi, 25); cache = {}
    def ek(k):
        key = round(k, 6)
        if key not in cache: cache[key] = e_of_k(k, a, nth=24, neta=161)
        return cache[key]
    print("r=%.1f a=%.0fh  e(k) at k = pi/r, pi, 2pi:" % (r, a), " ".join("%.4f" % ek(v) for v in (np.pi/r, np.pi, 2*np.pi)))
    for name, gh in (("derivative data (p, q)", lambda t: t*bhat(t)), ("value data (nu)", bhat)):
        best = (0, 0)
        for th in ths:
            t = np.array([th + 2*np.pi*j for j in J]); wt = np.abs(gh(t)); wt = wt/np.sqrt((wt**2).sum())
            v = sum(wt[i]*ek(abs(t[i])/r) for i in range(len(t)) if wt[i] > 1e-6)
            if v > best[0]: best = (v, th)
        print("   spline data, %s: bound %.4f at theta = %.3f" % (name, best[0], best[1]))

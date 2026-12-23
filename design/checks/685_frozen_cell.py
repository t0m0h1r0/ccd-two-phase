"""#685 (B 7993154689, C item 3): norm equivalence on a table-full cell whose true phase misses the part within 2 delta h of the table boundary.
worst sqrt(||p||^2_cell / ||p||^2_(cell minus strip)) over p in Q(5,5), straight boundary touching the cell's far side, angles 0..45 deg."""
import numpy as np, scipy.linalg as sl
from numpy.polynomial import legendre as L
g, w = L.leggauss(24); e = np.eye(6)
def P(x): return np.stack([L.legval(2*x - 1, e[n])*np.sqrt(2*n + 1) for n in range(6)])   # orthonormal on [0,1]
def factor(delta, th, K=40):
    nx, ny = np.cos(th), np.sin(th); c = nx + ny - 2*delta                                   # keep {n.x <= c}
    # y-slices: x in [0, min(1, (c - ny y)/nx)]; integrate y piecewise at the kink
    yk = np.clip((c - nx)/ny, 0, 1) if ny > 1e-12 else 1.0; G = np.zeros((36, 36))
    for a, b in ((0, yk), (yk, 1)):
        if b - a < 1e-14: continue
        ys = a + (b - a)*(g + 1)/2; wy = w*(b - a)/2; Py = P(ys)
        for j, (y, ww) in enumerate(zip(ys, wy)):
            xm = min(1.0, max(0.0, (c - ny*y)/nx)); xs = xm*(g + 1)/2; Px = P(xs); Gx = (Px*(w*xm/2)) @ Px.T
            G += ww*np.kron(Gx, np.outer(Py[:, j], Py[:, j]))
    return float(1/np.sqrt(sl.eigvalsh(G, subset_by_index=[0, 0])[0]))
for d in (0.02, 0.05, 0.1, 0.15):
    v = [(factor(d, t), np.degrees(t)) for t in np.linspace(0, np.pi/4, 46)]; m = max(v)
    print("delta = %.2f : worst factor %.1f at angle %.0f deg ; axis-aligned %.1f ; 45 deg %.1f" % (d, m[0], m[1], v[0][0], v[-1][0]))

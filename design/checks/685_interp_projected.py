"""#685 (B 7993628763, C Q1): the parts of the two errors that survive the projection onto the multiplier splines (spacing r, h = 1). Sampled, not certified.
interpolation: each error term of data wave K at line frequency w = K + 2 pi m.t is weighted by |P e^{iws}| = |g(w r)|/sqrt(sum_j |g(w r + 2 pi j)|^2).
ties: ||P f||/||f|| for f = trace of one S basis function on the line (angles 0 and 45 deg, max over node phase and offset)."""
import importlib.util, sys, os, numpy as np
sys.path.insert(0, os.environ["CREST_A"])
spec = importlib.util.spec_from_file_location("m", "design/checks/685_interp_ainf.py"); src = open("design/checks/685_interp_ainf.py").read().split("cache = {}")[0]
g = {"__file__": "x"}; exec(compile(src, "ainf", "exec"), g)
bhat, dbhat, cq, dcq = (g[k] for k in ("bhat", "dbhat", "cq", "dcq"))
J = np.arange(-6, 7)
def proj(wr, kind):                                                      # |P e^{iws}| for derivative splines (N) or value splines (T)
    th = np.mod(wr + np.pi, 2*np.pi) - np.pi; t = th[..., None] + 2*np.pi*J; v = np.abs(bhat(t))*(np.abs(t) if kind == "N" else 1.0)
    num = np.abs(bhat(wr))*(np.abs(wr) if kind == "N" else 1.0); den = np.sqrt((v**2).sum(-1)); return np.where(den > 1e-12, num/np.maximum(den, 1e-12), 0.0)
def cols(k, r, proj_on, M=3, nth=181):
    th = np.linspace(0, 2*np.pi, nth); tx, ty = np.cos(th), np.sin(th); nx, ny = -ty, tx; X, Y = k*tx, k*ty; A = [0.0]*4
    for mx in range(-M, M + 1):
        bx, dx = bhat(X + 2*np.pi*mx), dbhat(X + 2*np.pi*mx); cx, ex = cq(X), dcq(X)
        for my in range(-M, M + 1):
            by, dy = bhat(Y + 2*np.pi*my), dbhat(Y + 2*np.pi*my); cy, ey = cq(Y), dcq(Y); d0 = 1.0 if mx == my == 0 else 0.0
            a = cx*bx*cy*by; da = (ex*bx + cx*dx)*cy*by*nx + cx*bx*(ey*by + cy*dy)*ny; nz = (X + 2*np.pi*mx)*nx + (Y + 2*np.pi*my)*ny
            om = k + 2*np.pi*(mx*tx + my*ty); wN = proj(om*r, "N") if proj_on else 1.0; wT = proj(om*r, "T") if proj_on else 1.0
            A[0] = A[0] + wN*np.abs(a - d0); A[1] = A[1] + wT*np.abs(nz*a); A[2] = A[2] + wN*np.abs(da); A[3] = A[3] + wT*np.abs(a + nz*da - d0)
    return float(np.sqrt(A[0]**2 + A[1]**2).max()), float(np.sqrt(A[2]**2 + A[3]**2).max())
for r in (2.0, 2.4, 3.0):
    for on in (False, True):
        cache = {}; out = []
        for col, gh in ((0, lambda t: t*bhat(t)), (1, bhat)):
            best = 0.0
            for th in np.linspace(1e-3, np.pi, 25):
                t = th + 2*np.pi*np.arange(-3, 4); wt = np.abs(gh(t)); wt = wt/np.sqrt((wt**2).sum()); v = 0.0
                for i in range(len(t)):
                    if wt[i] > 1e-6:
                        key = round(abs(t[i])/r, 6)
                        if key not in cache: cache[key] = cols(key, r, on)
                        v += wt[i]*cache[key][col]
                best = max(best, v)
            out.append(best)
        print("r=%.1f %s interpolation group = %.4f" % (r, "projected" if on else "full     ", np.hypot(*out)), flush=True)
# ties: one basis trace
om = np.linspace(-4*np.pi, 4*np.pi, 16001); d = om[1] - om[0]
def ratio(angle, r, kind):
    c, s = np.cos(angle), np.sin(angle); worst = 0.0
    for off in np.linspace(0, 1.5, 7):                                    # distance of the node from the line
        tau = np.linspace(-6, 6, 2401); x = tau*c + off*s; y = tau*s - off*c
        phi = lambda z: np.where(np.abs(z) < 3, g["pphi"](z, 64), 0.0)
        f = phi(x)*phi(y)
        if np.abs(f).max() < 1e-3: continue
        F = np.exp(-1j*np.outer(om, tau)) @ f*(tau[1] - tau[0]); n2 = (np.abs(F)**2).sum()*d/(2*np.pi)
        for s0 in np.linspace(0, r, 5, endpoint=False):
            th = np.linspace(-np.pi, np.pi, 401); t = th[:, None] + 2*np.pi*J; w = t/r; Fw = np.interp(w, om, F.real, left=0, right=0) + 1j*np.interp(w, om, F.imag, left=0, right=0)
            gj = bhat(t)*(t if kind == "N" else 1.0); ph = np.exp(1j*w*s0); den = (gj**2).sum(1)
            p2 = (np.abs((Fw*ph*gj).sum(1))**2/np.maximum(den, 1e-14)/r**1).sum()*(th[1] - th[0])/(2*np.pi)
            worst = max(worst, float(np.sqrt(p2/n2)))
    return worst
for r in (2.0, 2.4, 3.0):
    print("r=%.1f ||P phi||/||phi||  N splines: %.3f %.3f   T splines: %.3f %.3f  (angles 0, 45 deg)" % (r, ratio(0, r, "N"), ratio(np.pi/4, r, "N"), ratio(0, r, "T"), ratio(np.pi/4, r, "T")))

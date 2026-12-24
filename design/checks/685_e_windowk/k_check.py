# Guaranteed lower bound of kappa^2 = inf_k lambda_min(B(k))/tr B(k) for the window of D5 8021057265 on the square lattice (spacing 1). See PRED.md.
# usage: k_check.py tools | k_check.py run <R> <mu0> [cells per R]      (1 thread)
import sys, numpy as np, scipy.linalg as sl
EPSR = 1e-12                                         # relative inflation for float round-off (no directed rounding)
class I:                                             # interval arrays
    __slots__ = ('l', 'h')
    def __init__(s, l, h=None): s.l = l; s.h = l if h is None else h
    def __add__(a, b): b = b if isinstance(b, I) else I(b); return I(a.l + b.l, a.h + b.h)
    def __sub__(a, b): b = b if isinstance(b, I) else I(b); return I(a.l - b.h, a.h - b.l)
    def __mul__(a, b):
        if not isinstance(b, I): b = I(b)
        p, q, r, s_ = a.l*b.l, a.l*b.h, a.h*b.l, a.h*b.h
        return I(np.minimum(np.minimum(p, q), np.minimum(r, s_)), np.maximum(np.maximum(p, q), np.maximum(r, s_)))
    __rmul__ = __mul__
    def inv(a): assert (a.l > 0).all(), 'denominator touches 0'; return I(1/a.h, 1/a.l)
    def mag(a): return np.maximum(np.abs(a.l), np.abs(a.h))
ORD = [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3)]
def g_jet(xl, xh, yl, yh, R):                        # enclosure of all derivatives up to order 3 of g = max(s,0)^4, s = 1 - r^2/R^2
    near = lambda a, b: np.where((a <= 0) & (b >= 0), 0., np.minimum(a*a, b*b)); far = lambda a, b: np.maximum(a*a, b*b)
    sl_, sh_ = 1 - (far(xl, xh) + far(yl, yh))/R**2, 1 - (near(xl, xh) + near(yl, yh))/R**2
    p = lambda c, n: I(c*np.maximum(sl_, 0)**n, c*np.maximum(sh_, 0)**n)
    G0, G1, G2, G3 = p(1, 4), p(4, 3), p(12, 2), p(24, 1)
    sx, sy, c2 = I(-2*xh/R**2, -2*xl/R**2), I(-2*yh/R**2, -2*yl/R**2), -2/R**2
    sq = lambda a: I(np.where((a.l <= 0) & (a.h >= 0), 0., np.minimum(a.l**2, a.h**2)), np.maximum(a.l**2, a.h**2))
    cu = lambda a: I(a.l**3, a.h**3)
    sx2, sy2 = sq(sx), sq(sy)
    return {(0,0): G0, (1,0): G1*sx, (0,1): G1*sy,
            (2,0): G2*sx2 + G1*c2, (1,1): G2*(sx*sy), (0,2): G2*sy2 + G1*c2,
            (3,0): G3*cu(sx) + G2*sx*(3*c2), (2,1): G3*(sx2*sy) + G2*sy*c2, (1,2): G3*(sy2*sx) + G2*sx*c2, (0,3): G3*cu(sy) + G2*sy*(3*c2)}
from math import comb
def phi_jet(xl, xh, yl, yh, R, S1=False):            # phi = g / sum of translates, by g = phi S differentiated
    g = g_jet(xl, xh, yl, yh, R)
    if S1: return g
    S = {a: I(np.zeros_like(xl), np.zeros_like(xl)) for a in ORD}
    m = int(np.ceil(R)) + 2; cx, cy = (xl.min() + xh.max())/2, (yl.min() + yh.max())/2
    for n1 in range(-m - 3, m + 4):
        for n2 in range(-m - 3, m + 4):
            if max(xl.min() - n1, n1 - xh.max()) >= R or max(yl.min() - n2, n2 - yh.max()) >= R: continue
            t = g_jet(xl - n1, xh - n1, yl - n2, yh - n2, R); S = {a: S[a] + t[a] for a in ORD}
    iS = S[0,0].inv(); f = {}
    for a in ORD:
        r = g[a]
        for b in f:
            if b != a and b[0] <= a[0] and b[1] <= a[1]: r = r - f[b]*S[a[0]-b[0], a[1]-b[1]]*(comb(a[0], b[0])*comb(a[1], b[1]))
        f[a] = r*iS
    return f
def M_b(R, b, n, S1=False):                          # value and error bound of M^{ij} = int d_i phi(x) d_j phi(x-b) dx
    lo = [max(-R, -R + b[i]) for i in (0,1)]; hi = [min(R, R + b[i]) for i in (0,1)]
    val = np.zeros((2,2)); err = np.zeros((2,2))
    if lo[0] >= hi[0] or lo[1] >= hi[1]: return val, err
    h = R/n; nx, ny = [int(np.ceil((hi[i] - lo[i])/h - 1e-9)) for i in (0,1)]; hx, hy = (hi[0]-lo[0])/nx, (hi[1]-lo[1])/ny
    ys = lo[1] + hy*np.arange(ny)
    for c0 in range(0, nx, 40):
        xs = lo[0] + hx*np.arange(c0, min(nx, c0+40)); X, Y = [z.ravel() for z in np.meshgrid(xs, ys, indexing='ij')]
        cx, cy = X + hx/2, Y + hy/2
        P = [phi_jet(cx, cx, cy, cy, R, S1), phi_jet(cx - b[0], cx - b[0], cy - b[1], cy - b[1], R, S1)]
        U = phi_jet(X, X + hx, Y, Y + hy, R, S1); V = phi_jet(X - b[0], X - b[0] + hx, Y - b[1], Y - b[1] + hy, R, S1)
        for i in (0,1):
            for j in (0,1):
                ei, ej = (1,0) if i == 0 else (0,1), (1,0) if j == 0 else (0,1)
                v = P[0][ei].l*P[1][ej].l*hx*hy; val[i,j] += v.sum(); err[i,j] += EPSR*np.abs(v).sum()
                add = lambda a, c: (a[0]+c[0], a[1]+c[1]); D = {}
                for k, dk in (('xx', ((1,0),(1,0))), ('yy', ((0,1),(0,1))), ('xy', ((1,0),(0,1)))):
                    d1, d2 = dk
                    T = U[add(add(ei,d1),d2)]*V[ej] + U[add(ei,d1)]*V[add(ej,d2)] + U[add(ei,d2)]*V[add(ej,d1)] + U[ei]*V[add(add(ej,d1),d2)]
                    D[k] = T.mag()
                e = hx*hy*(D['xx']*hx**2/24 + D['yy']*hy**2/24 + D['xy']*hx*hy/16); err[i,j] += e.sum()*(1 + 1e-9)
    return val, err
def all_M(R, n):
    m = int(np.ceil(2*R)); out = {}
    for b1 in range(-m, m+1):
        for b2 in range(-m, m+1):
            if b1*b1 + b2*b2 >= 4*R*R: continue
            if (-b1, -b2) in out: v, e = out[-b1, -b2]; out[b1, b2] = (v.T, e.T); continue
            out[b1, b2] = M_b(R, (b1, b2), n)
    return out
def H_of(M, r, th):                                  # r, th arrays; H = B/r^2 = -sum M_b (th.b)^2/2 sinc^2(r th.b/2)
    H = np.zeros((len(r), 2, 2))
    for (b1,b2), (v, e) in M.items():
        t = np.cos(th)*b1 + np.sin(th)*b2; F = t*t/2*np.sinc(r*t/(2*np.pi))**2; H -= v[None]*F[:,None,None]
    return (H + H.transpose(0,2,1))/2
def certify(M, mu, maxcells=30_000_000, mindr=1e-5):
    nb = {b: (np.linalg.norm(b), np.linalg.norm(v, 2) + np.linalg.norm(e), np.linalg.norm(e)) for b, (v, e) in M.items()}
    Lr = sum(m*a**3/6 for a, m, _ in nb.values()); Lt = sum(m*a**2 for a, m, _ in nb.values()); errH = sum(x*a**2/2 for a, _, x in nb.values())
    rmax, nr, nt = np.pi*np.sqrt(2)*(1+1e-9), 64, 64; dr, dt = rmax/nr, np.pi/nt
    R_, T_ = [z.ravel() for z in np.meshgrid(dr*(np.arange(nr)+.5), dt*(np.arange(nt)+.5), indexing='ij')]
    done = 0; lvl = 0
    while len(R_):
        nxt_r, nxt_t = [], []
        for c0 in range(0, len(R_), 400000):
            r, th = R_[c0:c0+400000], T_[c0:c0+400000]; H = H_of(M, r, th); tr = H[:,0,0] + H[:,1,1]
            lam = tr/2 - np.sqrt(((H[:,0,0]-H[:,1,1])/2)**2 + H[:,0,1]**2)
            if (lam + errH <= 0).any(): i = int(np.argmin(lam)); return dict(ok=False, why='violation', r=float(r[i]), th=float(th[i]), lam=float(lam[i]), errH=errH)
            bad = ~(lam - mu*tr > (1 + 2*mu)*(Lr*dr/2 + Lt*dt/2 + errH) + 1e-12)
            done += len(r); nxt_r.append(r[bad]); nxt_t.append(th[bad])
        r, th = np.concatenate(nxt_r), np.concatenate(nxt_t)
        if not len(r): return dict(ok=True, cells=done, levels=lvl, errH=errH, Lr=Lr, Lt=Lt)
        if done + 4*len(r) > maxcells or dr < mindr: return dict(ok=False, why='not closed', left=len(r), cells=done, errH=errH, Lr=Lr, Lt=Lt)
        dr, dt, lvl = dr/2, dt/2, lvl+1
        R_ = np.concatenate([r - dr/2, r - dr/2, r + dr/2, r + dr/2]); T_ = np.concatenate([th - dt/2, th + dt/2, th - dt/2, th + dt/2])
def point_min(M, nr=900, nt=720):
    r, th = [z.ravel() for z in np.meshgrid(np.linspace(1e-4, np.pi*np.sqrt(2), nr), np.linspace(0, np.pi, nt, endpoint=False), indexing='ij')]
    keep = (r*np.abs(np.cos(th)) <= np.pi+1e-9) & (r*np.abs(np.sin(th)) <= np.pi+1e-9); r, th = r[keep], th[keep]
    H = H_of(M, r, th); tr = H[:,0,0]+H[:,1,1]; lam = tr/2 - np.sqrt(((H[:,0,0]-H[:,1,1])/2)**2 + H[:,0,1]**2); q = lam/tr; i = int(np.argmin(q))
    return float(q[i]), float(r[i]*np.cos(th[i])), float(r[i]*np.sin(th[i]))
def box_min(R, N=8, per=40):                         # independent of the Fourier formula: Gram on an N x N periodic box by points
    t = (np.arange(N*per)+.5)/per; X, Y = [z.ravel() for z in np.meshgrid(t, t, indexing='ij')]
    g, gx, gy = [], [], []
    for a in range(N):
        for c in range(N):
            dx, dy = (X - a + N/2) % N - N/2, (Y - c + N/2) % N - N/2; s = np.maximum(1 - (dx*dx+dy*dy)/R**2, 0)
            g.append(s**4); gx.append(4*s**3*(-2*dx/R**2)); gy.append(4*s**3*(-2*dy/R**2))
    g, gx, gy = [np.array(z).T for z in (g, gx, gy)]; S, Sx, Sy = g.sum(1), gx.sum(1), gy.sum(1)
    Dx, Dy = gx/S[:,None] - g*(Sx/S**2)[:,None], gy/S[:,None] - g*(Sy/S**2)[:,None]
    K = Dx.T@Dx + Dy.T@Dy; z = 0*K; A = np.block([[K, z],[z, K]]); C = np.block([[Dx.T@Dx, Dx.T@Dy],[Dy.T@Dx, Dy.T@Dy]])
    w, V = np.linalg.eigh(A); Q = V[:, w > w[-1]*1e-10]/np.sqrt(w[w > w[-1]*1e-10]); return float(np.linalg.eigvalsh(Q.T@C@Q)[0]), Q.shape[1]
def hat_M():
    m, k, c = {0: 2/3, 1: 1/6, -1: 1/6}, {0: 2., 1: -1., -1: -1.}, {0: 0., 1: -.5, -1: .5}
    return {(a,b): (np.array([[k[a]*m[b], c[a]*c[-b]], [c[-a]*c[b], m[a]*k[b]]]), np.zeros((2,2))) for a in (-1,0,1) for b in (-1,0,1)}
if __name__ == '__main__':
    import time, json; t0 = time.time()
    if sys.argv[1] == 'tools':
        for R in (1.0, 1.25):
            v, e = M_b(R, (0,0), 200, S1=True); ex = 4*np.pi/7
            print('T1 R=%g: int (g_x)^2 = %.9f +- %.2e, exact %.9f, inside %s' % (R, v[0,0], e[0,0], ex, abs(v[0,0]-ex) <= e[0,0]), flush=True)
            M = all_M(R, 200); s = sum(v for v, e in M.values()); se = sum(e for v, e in M.values())
            print('T2 R=%g: max |sum_b M_b| = %.2e, its bound %.2e, contains 0: %s' % (R, np.abs(s).max(), se.max(), bool((np.abs(s) <= se).all())), flush=True)
        print('T3 product window mu0=1e-4:', certify(hat_M(), 1e-4), flush=True)
        print('%.0fs' % (time.time()-t0))
    else:
        R, mu = float(sys.argv[2]), float(sys.argv[3]); n = int(sys.argv[4]) if len(sys.argv) > 4 else 400
        M = all_M(R, n); print('M done %.0fs, %d terms, max bound %.2e' % (time.time()-t0, len(M), max(e.max() for v, e in M.values())), flush=True)
        print('point min kappa^2 %.6f at k=(%.4f, %.4f)' % point_min(M), flush=True)
        print('certify mu0=%g:' % mu, json.dumps(certify(M, mu)), flush=True)
        print('box N=8: min ratio %.6f (dim %d)' % box_min(R), flush=True)
        print('%.0fs' % (time.time()-t0))

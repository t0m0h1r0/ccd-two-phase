"""#947: the kink source alone, without any run record. NOT a run of the scheme: one phase, no interface, no solve, no time stepping.
The Taylor-Green flow of the setting (K = 2 pi, A = 1, nu0 = .01, mu = .01, rho = 1; docs/notes/190) is written in the stream-function space of the scheme (phi~, 6 x 6), the 12 x 12 Gauss points of every
cell are carried by the implicit midpoint half step (tau = 1.8 h^2), and the load  delta(v) = [s x s parts - run's rule] sum w rho (y_m(X) - y_n(x)).v(X)  is measured in the same dual norm as eta_delta
(sup over the whole periodic space of delta(v)/a(v,v)^(1/2), translation removed).  Printed number: sqrt(T)*eta/tau/h^4 = the "eta part" of R/h^4 if every step had this eta.
Nothing here is fitted. Parts: rule (1-D error of the kink), arith (slopes of the opened values, typed from out/read.txt), model, steps, offsets, cells, upper, grids, shifts, signed, fine.   947_kyuseki_minamoto.py PART"""
import sys, os, math, importlib.util, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.join(HERE, "..", "..", "crest", "step"); sys.path.insert(0, STEP)
from ba import F
KW, MU, NU0, T = 2*math.pi, .01, .01, .075; amp = lambda t: math.exp(-2*NU0*KW*KW*t)
D = [np.vstack([np.array([math.prod(range(p - d + 1, p + 1)) for p in range(d, 6)])[:, None]*F[d:], np.zeros((d, 6))]) for d in range(3)]       # d-th derivative of the 6 pieces: rows = powers of xi
gl = lambda n: (lambda g: ((g[0] + 1)/2, g[1]/2))(np.polynomial.legendre.leggauss(n))
def comp(n, s): x, w = gl(n); return (np.arange(s)[:, None] + x).ravel()/s, np.tile(w/s, s)
hor = lambda P, xi: ((((P[5]*xi + P[4])*xi + P[3])*xi + P[2])*xi + P[1])*xi + P[0]
class Fl:
    """psi = c S(x) S(y), S(x) = sum_A sin(K(A/N - o)) phi~(N x - A): the element of the space with the wave of the exact flow; c by least squares."""
    def __init__(s, N, ox=0., oy=0.):
        s.N = N; s.P = []
        for o in (ox, oy):
            c = np.sin(KW*(np.arange(N) - o)/N); loc = np.stack([c[(np.arange(N) + a - 2) % N] for a in range(6)], 0)      # 6 x N
            s.P.append([(D[d] @ loc)*N**d for d in (0, 1)])                                                           # powers x N
        s.c = 1.; x, w = comp(12, 1); X = ((np.arange(N)[:, None] + x)/N).ravel(); W = np.tile(w/N, N); a0, a1 = s.one(0, X); e = [np.sin(KW*(X - ox/N)), KW*np.cos(KW*(X - ox/N))]
        q = lambda f, g: float(W @ (f*g)); s.c = (q(e[0], a0)*q(e[1], a1)/KW)/(q(a0, a0)*q(a1, a1))
    def one(s, ax, x):
        X = x*s.N; i = np.floor(X); xi = X - i; i = i.astype(np.int64) % s.N; return [hor(P[:, i], xi) for P in s.P[ax]]
    def vel(s, x, y, a): f, g = s.one(0, x), s.one(1, y); return a*s.c*f[0]*g[1], -a*s.c*f[1]*g[0]
def flow(f, x, y, tau, a):
    X, Y = x, y
    for _ in range(60):
        u, v = f.vel((x + X)/2, (y + Y)/2, a); Xn, Yn = x + tau*u, y + tau*v; ch = max(np.abs(Xn - X).max(), np.abs(Yn - Y).max()); X, Y = Xn, Yn
        if ch < 8e-16: break
    return X, Y
def load(f, cells, s, tau, t0, n=12):
    N = f.N; g, w = comp(n, s); gx, gy = [v.ravel() for v in np.meshgrid(g, g, indexing="ij")]; ww = np.outer(w, w).ravel()/N**2; a = np.zeros(N*N); m = max(1, 150000//len(ww))
    for q in range(0, len(cells), m):
        C = cells[q:q + m]; x = ((C[:, :1] + gx)/N).ravel(); y = ((C[:, 1:] + gy)/N).ravel(); W = np.tile(ww, len(C)); u0, v0 = f.vel(x, y, amp(t0)); X, Y = flow(f, x, y, tau/2, amp(t0)); um, vm = f.vel(X, Y, amp(t0 + tau/2)); fu, fv = W*(um - u0), W*(vm - v0)
        i, k = np.floor(X*N), np.floor(Y*N); xi, et = X*N - i, Y*N - k; i, k = i.astype(np.int64), k.astype(np.int64); L = [[hor(D[d][:, j][:, None], z)*N**d for j in range(6)] for z in (xi, et) for d in (0, 1)]
        for p in range(6):
            fp, gp = fu*L[0][p], -fv*L[1][p]
            for r in range(6): a += np.bincount(((i + p - 2) % N)*N + (k + r - 2) % N, fp*L[3][r] + gp*L[2][r], N*N)
    return a.reshape(N, N)
def stiff(N):
    """symbol of a(v, v) on the stream-function coefficients."""
    x, w = gl(12); m = []
    for d in range(3):
        B = np.stack([hor(D[d][:, j][:, None], x)*N**d for j in range(6)]); G = (B*w) @ B.T/N; c = np.zeros(N)
        for a in range(6):
            for b in range(6): c[(b - a) % N] += G[a, b]
        m.append(np.fft.fft(c).real)
    return MU*(np.outer(m[2], m[0]) + 2*np.outer(m[1], m[1]) + np.outer(m[0], m[2]))
def dual(a): N = len(a); K = stiff(N); A = np.abs(np.fft.fft2(a))**2; K[0, 0] = np.inf; return math.sqrt((A/K).sum()/N**2)
allc = lambda N: np.stack(np.meshgrid(np.arange(N), np.arange(N), indexing="ij"), -1).reshape(-1, 2).astype(float)
def quad(f, s, tau, t0):
    """full-box load from the cells of [0, 1/2]^2 by the two reflections (offset 0 only)."""
    N = f.N; C = allc(N); C = C[(C < N//2).all(1)]; a = load(f, C, s, tau, t0); r = (-np.arange(N)) % N; return a - a[r] - a[:, r] + a[r][:, r]
part = lambda eta, N: math.sqrt(T)*eta/(1.8/N**2)*N**4
def outside(N, ctr=(.5473, .5119), R=.26):
    """cells that the starting circle does not touch and that lie outside it."""
    C = allc(N)/N; d = [np.maximum(np.maximum(C[:, j] - ctr[j], ctr[j] - C[:, j] - 1/N), 0) for j in (0, 1)]; return np.hypot(*d) > R
def rule():
    print("largest error of the n-point rule for (d - x)_+^2 on [0, 1], over 0 < d <= dmax = s*1.8/N; ratio to dmax^3/3")
    for n, s, t in ((12, .5, "half step, uncut 12"), (12, 1., "full step, uncut 12"), (24, .5, "half step, 24")):
        x, w = gl(n); out = []
        for N in (24, 36, 48, 72, 96, 144, 196, 400): dm = s*1.8/N; d = np.linspace(0, dm, 4001)[1:]; e = np.abs((np.maximum(d[:, None] - x, 0)**2) @ w - d**3/3); out.append("%d: %.2e (%.3f) rms %.1e" % (N, e.max(), e.max()/(dm**3/3), np.sqrt((e**2).mean())))
        print(t, "| first point %.5f |" % x[0], "; ".join(out))
OPEN = {24: dict(eta=[3.924e-10, 4.699e-10, 6.884e-10, 7.640e-10, 4.001e-10], m=[9.026e-13, 1.713e-12, 3.249e-12, 1.879e-11, 2.835e-11], q=[1.379e-10, 2.807e-10, 9.151e-10, 4.049e-9, 5.814e-9]),
        36: dict(eta=[1.555e-11, 3.735e-11, 2.033e-11, 3.222e-11, 3.196e-11], m=[2.852e-15, 8.777e-15, 7.644e-15, 3.228e-14, 2.374e-13], q=[1.242e-11, 3.378e-12, 5.139e-12, 3.579e-11, 6.758e-11]),
        48: dict(eta=[1.291e-11, 1.055e-11, 1.074e-11, 1.350e-11, 1.449e-11], m=[9.760e-16, 1.216e-15, 4.749e-15, 6.934e-15, 1.982e-14], q=[3.197e-12, 2.256e-12, 1.247e-12, 1.642e-12, 3.375e-12])}
def arith():
    M = lambda N: N*N//24; sl = lambda a, b, n, m: math.log(a/b)/math.log(m/n); E = {N: [part(e, N) for e in OPEN[N]["eta"]] for N in OPEN}; Q = {N: [M(N)*(a + b)*N**4 for a, b in zip(OPEN[N]["m"], OPEN[N]["q"])] for N in OPEN}
    print("steps 1, M/4, M/2, 3M/4, M (values / h^4)"); [print(N, "eta part", " ".join("%.4f" % v for v in E[N]), "| m+q part", " ".join("%.4f" % v for v in Q[N]), "| largest %.4f %.4f sum %.4f" % (max(E[N]), max(Q[N]), max(E[N]) + max(Q[N]))) for N in E]
    for a, b in ((24, 36), (36, 48), (24, 48)):
        f = lambda V: 4 + sl(V(a), V(b), a, b); e = [4 + sl(x, y, a, b) for x in E[a] for y in E[b]]; same = [4 + sl(x, y, a, b) for x, y in zip(E[a], E[b])]
        print(a, "->", b, "slope: sum of the largest %.2f | eta part, largest %.2f, mean over 5 steps %.2f | m+q part %.2f | eta part, same fraction of time" % (f(lambda N: max(E[N]) + max(Q[N])), f(lambda N: max(E[N])), f(lambda N: sum(E[N])/5), f(lambda N: max(Q[N]))), " ".join("%.2f" % v for v in same), "| any pair of steps %.2f to %.2f" % (min(e), max(e)))
    print("spread of the eta part inside one grid, largest/smallest:", {N: round(max(E[N])/min(E[N]), 2) for N in E}); print("m/eta:", {N: ["%.0e" % (a/b) for a, b in zip(OPEN[N]["m"], OPEN[N]["eta"])] for N in OPEN})
    for g in (1.1, 1.25, 1.5, 2.): print("a factor %.2f on one value moves the slope by: 24-36 %.2f, 36-48 %.2f, 24-48 %.2f" % (g, *(math.log(g)/math.log(r) for r in (1.5, 4/3, 2))))
def model():
    f = Fl(24); tau = 1.8/24**2; a = load(f, allc(24), 1, tau, 0.); b = quad(f, 1, tau, 0.); print("tool 1: reflections against the full box, N = 24: %.1e of the load" % (np.abs(a - b).max()/np.abs(a).max()))
    f0 = Fl(24); z = load(f0, allc(24)[:50], 4, 0., 0.); z1 = load(f0, allc(24)[:50], 1, 0., 0.); print("tool 2: tau = 0: load %.1e" % np.abs(z - z1).max())
    for N in (24, 30, 36, 42, 48, 54, 64, 72, 96, 144):
        f = Fl(N); tau = 1.8/N**2; r = quad(f, 1, tau, 0.); e4 = dual(quad(f, 4, tau, 0.) - r); t = ""
        if N in (24, 36, 48): t = " | s = 8: %.4f" % part(dual(quad(f, 8, tau, 0.) - r), N)
        print("N %3d  eta %.3e  eta part/h^4 %.4f%s" % (N, e4, part(e4, N), t), flush=True)
def steps():
    for N in (24, 36, 48):
        f = Fl(N); tau = 1.8/N**2; C = allc(N); o = outside(N); v = []
        for k in (1, N*N//48, N*N//24): t0 = (k - 1)*tau; v.append(part(dual(quad(f, 4, tau, t0) - quad(f, 1, tau, t0)), N))
        a = part(dual(load(f, C[o], 4, tau, 0.) - load(f, C[o], 1, tau, 0.)), N); print("N %d, whole box, steps 1, M/2, M: %s | step 1, only the uncut cells outside the circle (%d of %d): %.4f" % (N, " ".join("%.4f" % x for x in v), o.sum(), N*N, a), flush=True)
def offsets():
    O = [(.25, .5), (.5, .5), (.13, .71), (.62, .37), (.85, .19)]
    for N in (24, 36, 48):
        v = []
        for ox, oy in O: f = Fl(N, ox, oy); tau = 1.8/N**2; v.append(part(dual(load(f, allc(N), 4, tau, 0.) - load(f, allc(N), 1, tau, 0.)), N))
        print("N %d, flow shifted by" % N, O, "cells:", " ".join("%.4f" % x for x in v), flush=True)
def cells():
    """exact starting circle against the grid: numbers of cut cells and of thin pieces (area by 400 vertical strips)."""
    cx, cy, R = .5473, .5119, .26
    for N in (24, 36, 48):
        o = []
        for i in range(N):
            x = (i + (np.arange(400) + .5)/400)/N; h2 = R*R - (x - cx)**2; h = np.sqrt(np.maximum(h2, 0))
            for k in range(N):
                a = float((np.clip(np.minimum((k + 1)/N, cy + h) - np.maximum(k/N, cy - h), 0, None)).mean()*N)
                if 1e-9 < a < 1 - 1e-9: o.append(a)
        o = np.array(o); t = np.minimum(o, 1 - o); print("N %d cut cells %d (cut/N %.2f); smallest piece / h^2 %.1e; pieces under .1: %d, under .01: %d, under .001: %d" % (N, len(o), len(o)/N, t.min(), (t < .1).sum(), (t < .01).sum(), (t < .001).sum()))
def uncut_upper(N, s=4, t0=0., ctr=(.5473, .5119)):
    """step 1, load of the uncut cells outside the circle only: (lower) sup over the periodic one-phase splines, energy of the whole box ; (upper) sup over the splines and the two uniform flows with the energy of
    those cells only. A pair with v_L = v_H satisfies every interface condition, so the first set lies in the space of the scheme; the energy of the scheme is at least that of these cells, so the second is an upper bound for the
    part of these cells (for these fields)."""
    f = Fl(N); tau = 1.8/N**2; C = allc(N)[outside(N, ctr)]; a = load(f, C, s, tau, t0) - load(f, C, 1, tau, t0); lo = part(dual(a), N); U = np.array(uni(f, C, s, tau, t0)) - uni(f, C, 1, tau, t0)
    x, w = gl(12); X, Y = [v.ravel() for v in np.meshgrid(x, x, indexing="ij")]; W = np.outer(w, w).ravel()/N**2; B = [[np.stack([hor(D[d][:, j][:, None], z)*N**d for j in range(6)]) for d in range(3)] for z in (X, Y)]; t = lambda i, j: (B[0][i][:, None]*B[1][j][None]).reshape(36, -1)
    u, v = t(0, 1), -t(1, 0); ux, uy, vx = t(1, 1), t(0, 2), -t(2, 0); Ke = MU*(4*(ux*W) @ ux.T + ((uy + vx)*W) @ (uy + vx).T); mu, mv = u @ W, v @ W; n = N*N; K = np.zeros((n, n)); mass = np.zeros((n + 2, 2)); ij = C.astype(int); o = np.arange(36)
    for i, k in ij: q = ((i + o//6 - 2) % N)*N + (k + o % 6 - 2) % N; K[np.ix_(q, q)] += Ke; mass[q, 0] += mu; mass[q, 1] += mv
    mass[n, 0] = mass[n + 1, 1] = len(ij)/N**2; r = np.r_[a.ravel(), U]; r = r - mass @ (r[n:]/mass[n, 0]); on = np.diag(K) > 0; K = K[np.ix_(on, on)]; r = r[:n][on]; d = 1/np.sqrt(np.diag(K)); e, V = np.linalg.eigh(d[:, None]*K*d); c = (V.T @ (d*r))**2; out = [part(math.sqrt((c[e > q]/e[e > q]).sum()), N) for q in (1e-6, 1e-8, 1e-10, 1e-12)]; ww = np.zeros(n); ww[on] = d*(V[:, e > 1e-12] @ ((V.T @ (d*r))/e)[e > 1e-12]); dist = np.hypot(*[(C[:, j] + .5)/N - ctr[j] for j in (0, 1)]) - .26; near = C[dist*N < 1.5]; global NEAR; NEAR = (float((load(f, near, s, tau, t0) - load(f, near, 1, tau, t0)).ravel() @ ww/(a.ravel() @ ww)), len(near), len(C)); return lo, out, float(c[e <= 1e-12].sum()/c.sum()), int((e <= 1e-12).sum()), e[e > 1e-12].min()
def uni(f, cells, s, tau, t0):
    """load on the two uniform flows."""
    N = f.N; g, w = comp(12, s); gx, gy = [v.ravel() for v in np.meshgrid(g, g, indexing="ij")]; ww = np.outer(w, w).ravel()/N**2; o = np.zeros(2); m = max(1, 150000//len(ww))
    for q in range(0, len(cells), m): C = cells[q:q + m]; x = ((C[:, :1] + gx)/N).ravel(); y = ((C[:, 1:] + gy)/N).ravel(); u0 = f.vel(x, y, amp(t0)); X, Y = flow(f, x, y, tau/2, amp(t0)); um = f.vel(X, Y, amp(t0 + tau/2)); W = np.tile(ww, len(C)); o += [W @ (um[j] - u0[j]) for j in (0, 1)]
    return o
def grids():
    for N in (24, 28, 32, 36, 40, 44, 48, 54, 64): lo, up, *_ = uncut_upper(N); print("N %d: lower %.4f upper %.4f ; share of the cells with the centre nearer than 1.5 h to the circle in the upper value: %.2f (%d of %d cells)" % (N, lo, up[-1], *NEAR), flush=True)
def shifts():
    """the circle moved by a fraction of a cell (as SHIFT does), the flow and the grid left in place."""
    O = [0., .2, .4, .6, .8]
    for N in (24, 36, 48): v = [uncut_upper(N, ctr=(.5473 + q/N, .5119 + q/N)) for q in O]; print("N %d, circle shifted by" % N, O, "cells: lower", " ".join("%.4f" % x[0] for x in v), "| upper", " ".join("%.4f" % x[1][-1] for x in v), flush=True)
def signed():
    """why a dip near N = 36: the error of the 12-point rule keeps one sign only for d below the first point; and the largest |error|/(d^3/3) over all d (the bound with d^3 holds for every h)."""
    for n in (12, 24): x, w = gl(n); d = np.linspace(0, 1, 200001)[1:]; e = np.concatenate([(np.maximum(q[:, None] - x, 0)**2) @ w - q**3/3 for q in np.array_split(d, 40)]); print("%d points: largest |error|/(d^3/3) over 0 < d <= 1: %.4f" % (n, np.abs(e/(d**3/3)).max()))
    x, w = gl(12); E = lambda d: (np.maximum(np.asarray(d)[..., None] - x, 0)**2) @ w - np.asarray(d)**3/3
    for N in (24, 28, 32, 36, 40, 44, 48, 54, 64, 72, 96, 128): d = np.linspace(0, .9/N, 20001)[1:]; e = E(d); print("N %3d  dmax %.4f  error at dmax %+.2e  mean %+.2e  mean/(dmax^3/12) %+.3f" % (N, .9/N, e[-1], e.mean(), e.mean()/(d[-1]**3/12)))
def fine():
    for N in (72, 96, 128): f = Fl(N); tau = 1.8/N**2; C = allc(N)[outside(N)]; print("N %d: lower %.4f" % (N, part(dual(load(f, C, 4, tau, 0.) - load(f, C, 1, tau, 0.)), N)), flush=True)
def upper():
    for N in (24, 36, 48): lo, up, nul, k, em = uncut_upper(N); print("N %d, uncut cells outside the circle, step 1: lower %.4f ; upper with eigenvalue cut 1e-6, -8, -10, -12: %s ; load on the %d null directions %.0e of its square, smallest kept %.1e" % (N, lo, " ".join("%.4f" % v for v in up), k, nul, em), flush=True)
if __name__ == "__main__": dict(rule=rule, arith=arith, model=model, steps=steps, offsets=offsets, cells=cells, upper=upper, grids=grids, shifts=shifts, signed=signed, fine=fine)[sys.argv[1]]()

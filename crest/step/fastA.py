"""The improved Python of the step (#729, A 3): same formulas and the same solution, less repeated work. Runtime replacement of functions of the step scripts (which stay as they are). On top of B's fastpy (basis tables of the curve nodes, non-uniform FFT for Theta):
(1) S1: powers by repeated products. (2) velocity at points: contraction of the 6 x 6 coefficients instead of 38 columns. (3) grams, assembly and loads per cell (points of one cell share their 36 columns): dense products instead of sparse x sparse."""
import sys, numpy as np, fastpy, ba, curve, t4, r3fast, r2space as R, r3g as G, r3r_d as T3
FM = ba.F; C1 = [np.stack([np.array([np.prod(np.arange(p - d + 1, p + 1), dtype=float) if p >= d else 0.0]) for p in range(6)])[:, 0] for d in range(6)]; FD = [np.vstack([(C1[d][:, None]*FM)[d:], np.zeros((d, 6))]) for d in range(6)]
def S1(xi, d=0):
    xi = np.asarray(xi, float); P = np.empty(xi.shape + (6,)); P[..., 0] = 1.0
    for p in range(1, 6): np.multiply(P[..., p - 1], xi, out=P[..., p])
    return P @ FD[d]
for m in (ba, curve, t4, R): m.S1 = S1
CELL = np.arange(6) - 2
def group(ci):
    """stable order of the points by cell, cell ids and offsets."""
    if (np.diff(ci) >= 0).all(): o = None; c = ci
    else: o = np.argsort(ci, kind="stable"); c = ci[o]
    b = np.r_[0, np.nonzero(np.diff(c))[0] + 1, len(c)]; return o, c[b[:-1]], b
class Bop:
    """2n x ndof velocity rows of one phase at n points, kept per cell: value, transpose and weighted gram."""
    def __init__(s, S, ph, x, y):
        n = S.N; i, k, Sx, Sy = R.local(x, y, n, 1); lut = S.lut[ph]; nd = len(S.nodes[ph]); s.o, s.shape = S.off[ph], (2*len(x), S.ndof); s.H = ph == "H"; s.c = s.o + nd; s.n = len(x); s.ord, ids, s.b = group((i % n)*n + k % n); q = s.ord if s.ord is not None else slice(None)
        A, B = Sx[0][q], Sy[1][q]; s.U = (A[:, :, None]*B[:, None, :]).reshape(s.n, 36); A, B = Sx[1][q], Sy[0][q]; s.V = (-A[:, :, None]*B[:, None, :]).reshape(s.n, 36); a, b = ids//n, ids % n; c = lut[((a[:, None] + CELL) % n)[:, :, None], ((b[:, None] + CELL) % n)[:, None, :]].reshape(len(ids), 36); s.miss = c < 0; s.badc = s.miss.any(1); s.cols = np.where(s.miss, 0, c) + s.o
        if s.badc.any():
            for j in np.nonzero(s.badc)[0]: m = s.miss[j]; s.U[s.b[j]:s.b[j + 1], m] = 0; s.V[s.b[j]:s.b[j + 1], m] = 0
        bad = np.repeat(s.badc, np.diff(s.b)); s.bad = bad if s.ord is None else s._back(bad)
    def _back(s, v): o = np.empty_like(v); o[s.ord] = v; return o
    def __matmul__(s, y):
        u, v = np.empty(s.n), np.empty(s.n); C = y[s.cols]
        for j, (a, e) in enumerate(zip(s.b[:-1], s.b[1:])): u[a:e] = s.U[a:e] @ C[j]; v[a:e] = s.V[a:e] @ C[j]
        if s.H: u += y[s.c]; v += y[s.c + 1]
        return np.concatenate([u, v] if s.ord is None else [s._back(u), s._back(v)])
    @property
    def T(s): return Bt(s)
    def tmul(s, f):
        u, v = f[:s.n], f[s.n:]; u, v = (u, v) if s.ord is None else (u[s.ord], v[s.ord]); L = np.empty((len(s.cols), 36))
        for j, (a, e) in enumerate(zip(s.b[:-1], s.b[1:])): L[j] = u[a:e] @ s.U[a:e] + v[a:e] @ s.V[a:e]
        o = np.bincount(s.cols.ravel(), L.ravel(), s.shape[1])
        if s.H: o[s.c] += u.sum(); o[s.c + 1] += v.sum()
        return o
    def gram_into(s, M, w, f=1.0):
        w = w if s.ord is None else w[s.ord]; w = f*w; nn = s.shape[1]; Q = np.empty((len(s.cols), 36, 36)); cu, cv = np.empty((len(s.cols), 36)), np.empty((len(s.cols), 36)); r = np.sqrt(w)
        for j, (a, e) in enumerate(zip(s.b[:-1], s.b[1:])): U, V, z = s.U[a:e], s.V[a:e], w[a:e]; ZU, ZV = U*z[:, None], V*z[:, None]; Q[j] = ZU.T @ U + ZV.T @ V; cu[j] = ZU.sum(0); cv[j] = ZV.sum(0)
        scatter(M, s.cols, Q)
        if s.H:
            for c, q in ((s.c, cu), (s.c + 1, cv)): t = np.bincount(s.cols.ravel(), q.ravel(), nn); M[c] += t; M[:, c] += t; M[c, c] += w.sum()
class Bt:
    def __init__(s, B): s.B = B
    def __matmul__(s, f): return s.B.tmul(f)
def scatter(M, cols, Q):
    n = M.shape[0]; k = cols.shape[1]; ix = (cols[:, :, None]*n + cols[:, None, :]).ravel(); M += np.bincount(ix, Q.ravel(), n*n).reshape(n, n)
def bmat(S, ph, x, y): B = Bop(S, ph, x, y); return B, B.bad
def gram(s, B):
    M = None
    for ph in B:
        if M is None: M = np.zeros((B[ph].shape[1],)*2)
        B[ph].gram_into(M, s.p[ph][2], G.rho[ph])
    return Dense(M)
class Dense:
    def __init__(s, M): s.M = M
    def toarray(s): return s.M
def vel(S, ph, y, x, z):
    n = S.N; i, k, Sx, Sy = R.local(x, z, n, 1); nd = len(S.nodes[ph]); g = getattr(S, "_pad", {}).get((ph, id(y)))
    if g is None or g[0] is not y: q = S.lut[ph]; Y = np.where(q >= 0, y[S.off[ph] + np.maximum(q, 0)], 0.0); ix = np.arange(-2, n + 3) % n; g = (y, Y[np.ix_(ix, ix)], (q < 0)[np.ix_(ix, ix)]); S._pad = {(ph, id(y)): g, **{a: b for a, b in getattr(S, "_pad", {}).items() if a[0] != ph}}
    Y, m = g[1], g[2]; W = n + 5; f = ((i % n)[:, None] + np.arange(6))*W + (k % n)[:, None]; C = np.lib.stride_tricks.sliding_window_view(Y, 6, axis=1); A = C[(i % n)[:, None] + np.arange(6), (k % n)[:, None]]; p, q = (A @ Sy[1][:, :, None])[:, :, 0], (A @ Sy[0][:, :, None])[:, :, 0]; u, v = np.einsum("pa,pa->p", Sx[0], p), -np.einsum("pa,pa->p", Sx[1], q)
    bad = np.zeros(len(x), bool)
    if m.any(): cnt = np.lib.stride_tricks.sliding_window_view(m, (6, 6)).any((2, 3)); bad = cnt[i % n, k % n]
    if ph == "H": u, v = u + y[S.off[ph] + nd], v + y[S.off[ph] + nd + 1]
    return u, v, bad
def acc(s, Mat, cols, terms):
    """Space._acc per cell: the points of one cell have the same columns (first 36; the constants last)."""
    o, _, b = group(cols[:, 0]*Mat.shape[0]*4 + cols[:, 35]); cs = cols if o is None else cols[o]; assert (cs[b[:-1]] == cs[b[1:] - 1]).all(); C = cs[b[:-1]]; Q = np.zeros((len(C), 38, 38))
    for P, P2, w in terms:
        P, P2, w = (P, P2, w) if o is None else (P[o], P2[o], w[o]); PW = P*w[:, None]
        for j, (a, e) in enumerate(zip(b[:-1], b[1:])): Q[j] += PW[a:e].T @ P2[a:e]
    scatter(Mat, C, Q)
import theta
fastpy.MID = "old"; fastpy.DEC.clear()      # same treatment of the middle mode as the original
class Tab:
    """weights and indices of the 16-point kernel at p: shared by the derivatives (same numbers as fastpy.ev)."""
    def __init__(s, n, p):
        M = 4*n; C = fastpy._coef() if fastpy.COEF is None else fastpy.COEF; x = np.asarray(p)*M/(2*np.pi); j = np.floor(x); t = 2*(x - j) - 1; V = np.empty((len(t), C.shape[0])); V[:, 0] = 1; V[:, 1] = t
        for q in range(2, C.shape[0]): V[:, q] = 2*t*V[:, q - 1] - V[:, q - 2]
        s.V = V @ C; s.ix = (j.astype(np.int64)[:, None] + (fastpy.W_//2 - np.arange(fastpy.W_))[None, :]) % M
def tabs(G, d, F=None):
    """grid of the d-th derivative (built by fastpy.ev on first use)."""
    F = G.F if F is None else F; m = G.__dict__.setdefault("_nu", {}); g = m.get((id(F), d))
    if g is None or g[0] is not F: fastpy.ev(G, np.zeros(1), d, F); g = m[id(F), d]
    return g[1]
def ev3(G, p, ds, F=None):
    T = Tab(G.n, p); return [np.einsum("pa,pa->p", T.V, tabs(G, d, F)[T.ix]) for d in ds]
def near(s, z, p0=None):
    if p0 is not None: p = p0.copy()
    else: p = 2*np.pi/s.n*np.concatenate([np.abs(s.z[None, :] - z[a:a + 2000, None]).argmin(1) for a in range(0, len(z), 2000)])
    for _ in range(8):
        q, a, b = ev3(s, p, (0, 1, 2)); q = q - z; dp = (np.conj(q)*a).real/(np.abs(a)**2 + (np.conj(q)*b).real); p = p - np.clip(dp, -.05, .05)
        if np.abs(dp).max() < 1e-15: break
    q, a, b = ev3(s, p, (0, 1, 2)); return p, ((np.conj(s.normal(a))*(z - q)).real), a, s.cc*(np.conj(a)*b).imag/np.abs(a)**3
def install():
    r3fast.acc = acc; R.Space._acc = acc; G.bmat = bmat; G.Pts.gram = gram; T3.vel = vel; theta.Curve.near = near
install()
if __name__ == "__main__":
    import runpy, os; sys.argv = ["r3t.py"]; runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "r3t.py"), run_name="__main__")

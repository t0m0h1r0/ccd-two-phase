"""A2 of #757: the improved Python (fastA) with the points handled in blocks of whole cells (BLK points, environment; default 8192). Same formulas. What changes: (1) the basis values of the carried points are not kept (fastA: 72 numbers per point, three sets): only the position in the cell, the cell and the order of the points; they are made again per block. (2) mass and viscous matrices of a space, (3) the velocity at points, (4) the diagnostic of the stage gradient (r3t.gradm) per block as well. No Numba."""
import os, numpy as np, fastA as A, fastpy, ba, curve, t4, r3fast, r2space as R, r3g as G, r3r_d as T3
BLK = int(os.environ.get("BLK", 8192)); S1, CELL = A.S1, A.CELL; IA, IB = np.triu_indices(36)
def blocks(b):
    """ranges of cells whose points fit a block (at least one cell)."""
    o, i, n = [], 0, len(b) - 1
    while i < n: j = max(int(np.searchsorted(b, b[i] + BLK, "right")) - 1, i + 1); o.append((i, j)); i = j
    return o
class Bop:
    """velocity rows of one phase at n points, by their action: value, transpose, weighted gram; nothing per point is kept except the position in the cell."""
    def __init__(s, S, ph, x, y):
        n = S.N; X, Y = x*n, y*n; i, k = np.floor(X).astype(int), np.floor(Y).astype(int); lut = S.lut[ph]; nd = len(S.nodes[ph]); s.o, s.shape, s.n, s.N = S.off[ph], (2*len(x), S.ndof), len(x), n; s.H = ph == "H"; s.c = s.o + nd; s.ord, ids, s.b = A.group((i % n)*n + k % n); q = s.ord if s.ord is not None else slice(None); s.xi, s.et = (X - i)[q], (Y - k)[q]; a, b = ids//n, ids % n; c = lut[((a[:, None] + CELL) % n)[:, :, None], ((b[:, None] + CELL) % n)[:, None, :]].reshape(len(ids), 36); s.miss = c < 0; s.badc = s.miss.any(1); s.cols = np.where(s.miss, 0, c) + s.o; bad = np.repeat(s.badc, np.diff(s.b)); s.bad = bad if s.ord is None else s._back(bad); s.bl = blocks(s.b)
    def _back(s, v): o = np.empty_like(v); o[s.ord] = v; return o
    def one(s, i, j): e = slice(s.b[i], s.b[j]); n = s.N; return e, S1(s.xi[e]), S1(s.xi[e], 1)*n, S1(s.et[e]), S1(s.et[e], 1)*n, np.repeat(np.arange(j - i), np.diff(s.b[i:j + 1]))
    def __matmul__(s, y):
        u, v = np.empty(s.n), np.empty(s.n); C = np.where(s.miss, 0., y[s.cols]).reshape(-1, 6, 6)
        for i, j in s.bl: e, a0, a1, b0, b1, ci = s.one(i, j); K = C[i:j][ci]; u[e] = np.einsum("pa,pa->p", a0, (K @ b1[:, :, None])[:, :, 0]); v[e] = -np.einsum("pa,pa->p", a1, (K @ b0[:, :, None])[:, :, 0])
        if s.H: u += y[s.c]; v += y[s.c + 1]
        return np.concatenate([u, v] if s.ord is None else [s._back(u), s._back(v)])
    @property
    def T(s): return A.Bt(s)
    def tmul(s, f):
        u, v = f[:s.n], f[s.n:]; u, v = (u, v) if s.ord is None else (u[s.ord], v[s.ord]); L = np.empty((len(s.cols), 36))
        for i, j in s.bl: e, a0, a1, b0, b1, ci = s.one(i, j); P = (a0*u[e][:, None])[:, :, None]*b1[:, None, :] - (a1*v[e][:, None])[:, :, None]*b0[:, None, :]; L[i:j] = np.add.reduceat(P.reshape(-1, 36), s.b[i:j] - s.b[i], axis=0)
        if s.badc.any(): L[s.miss] = 0
        o = np.bincount(s.cols.ravel(), L.ravel(), s.shape[1])
        if s.H: o[s.c] += u.sum(); o[s.c + 1] += v.sum()
        return o
    def gram_into(s, M, w, f=1.0):
        w = w if s.ord is None else w[s.ord]; w = f*w; nn = s.shape[1]; cu, cv = np.empty((len(s.cols), 36)), np.empty((len(s.cols), 36))
        for i, j in s.bl:
            e, a0, a1, b0, b1, _ = s.one(i, j); U, V = (a0[:, :, None]*b1[:, None, :]).reshape(-1, 36), (-a1[:, :, None]*b0[:, None, :]).reshape(-1, 36); W = w[e][:, None]; ZU, ZV = U*W, V*W; Q = np.empty((j - i, 36, 36)); o = s.b[i]
            for t in range(i, j): a, b = s.b[t] - o, s.b[t + 1] - o; Q[t - i] = ZU[a:b].T @ U[a:b] + ZV[a:b].T @ V[a:b]
            r = s.b[i:j] - o; cu[i:j], cv[i:j] = np.add.reduceat(ZU, r, axis=0), np.add.reduceat(ZV, r, axis=0)
            if s.badc[i:j].any(): m = s.miss[i:j]; Q[m[:, :, None] | m[:, None, :]] = 0; cu[i:j][m] = 0; cv[i:j][m] = 0
            add(M, s.cols[i:j], Q)
        if s.H:
            for c, q in ((s.c, cu), (s.c + 1, cv)): t = np.bincount(s.cols.ravel(), q.ravel(), nn); M[c] += t; M[:, c] += t; M[c, c] += w.sum()
def add(M, cols, Q):
    """M += cell matrices, without a work matrix of the size of M (cells of a block that share an entry are summed first)."""
    n = M.shape[0]; ix = (cols[:, :, None]*n + cols[:, None, :]).ravel(); u, inv = np.unique(ix, return_inverse=True); M.ravel()[u] += np.bincount(inv, Q.ravel(), len(u))
def bmat(S, ph, x, y): B = Bop(S, ph, x, y); return B, B.bad
_vel = A.vel
def vel(S, ph, y, x, z):
    if len(x) <= BLK: return _vel(S, ph, y, x, z)
    u, v, bad = np.empty(len(x)), np.empty(len(x)), np.empty(len(x), bool)
    for a in range(0, len(x), BLK): e = slice(a, a + BLK); u[e], v[e], bad[e] = _vel(S, ph, y, x[e], z[e])
    return u, v, bad
_init, _evalv, _acc = R.Space.__init__, R.Space.evalv, R.Space._acc; NONE = (0.,)*7
def init(S, *a, **k):
    """the two assemblies of Space.__init__ (mass, viscous) per block: the calls for all points are skipped there and the same terms are added here."""
    R.Space.evalv = lambda s, ph, x, y, grads=False: NONE if grads else _evalv(s, ph, x, y, grads); R.Space._acc = lambda *_: None
    try: _init_terms(S, a, k)
    finally: R.Space.evalv, R.Space._acc = _evalv, _acc
    for ph in "LH":
        x, y, w = S.pts[ph][:3]; mu = S.mu[ph]
        for a in range(0, len(x), BLK): e = slice(a, a + BLK); u, v, ux, uy, vx, vy, c = S.evalv(ph, x[e], y[e], grads=True); ww = w[e]; s = uy + vx; acc2(S, c, ((S.M, ((u, ww), (v, ww))), (S.A, ((ux, 2*mu*ww), (vy, 2*mu*ww), (s, mu*ww)))))
def _init_terms(S, a, k): _init(S, *a, **k)
def acc2(S, cols, parts):
    o, _, b = A.group(cols[:, 0]*S.ndof*4 + cols[:, 35]); C = (cols if o is None else cols[o])[b[:-1]]
    for M, terms in parts:
        Q = np.zeros((len(C), 38, 38))
        for P, w in terms:
            P, w = (P, w) if o is None else (P[o], w[o]); PW = P*w[:, None]
            for j, (p, q) in enumerate(zip(b[:-1], b[1:])): Q[j] += PW[p:q].T @ P[p:q]
        add(M, C, Q)
def gradm_for(T):
    D = T.D
    def gradm(Pm, ym):
        S = Pm["S"]; e = D.A*D.amp(D.STAGE["t"]); K = D.K
        for p in "LH":
            x, z, w = S.pts[p][:3]; r = np.empty(len(x))
            for i in range(0, len(x), BLK): s = slice(i, i + BLK); X, Z = x[s], z[s]; _, _, ux, uy, vx, vy, cols = S.evalv(p, X, Z, grads=True); q = ym[cols]; f = lambda a: (a*q).sum(1); a, b = e*K*np.cos(K*X)*np.cos(K*Z), e*K*np.sin(K*X)*np.sin(K*Z); r[s] = (f(ux) - a)**2 + (f(uy) + b)**2 + (f(vx) - b)**2 + (f(vy) + a)**2
            T.GR[p] = float(w @ r)
    return gradm
def install():
    G.bmat, T3.vel, R.Space.__init__ = bmat, vel, init; import r3t as T; T.gradm = gradm_for(T)
install()
if __name__ == "__main__":
    import runpy, os; import sys; sys.exit("import fastB, then r3t")

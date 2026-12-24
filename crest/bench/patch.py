"""Put a variant of the cluster into the unchanged tool (names replaced in memory only)."""
import numpy as np, importlib
def install(v, threads=1):
    import r3r_d as T3, r3g as G, r2space as R, ba
    K = importlib.import_module("crest_proto." + {"np": "k_numpy", "nb": "k_numba", "rs": "k_rust"}[v]); F = np.ascontiguousarray(ba.F); e0, f0 = G.ev, T3.flow
    if v != "np": K.threads(threads)
    c = np.ascontiguousarray
    def sp(S, ph): m = S.__dict__.setdefault("_sp", {}); return m.setdefault(ph, (c(S.lut[ph]).astype(np.int64), S.off[ph], 2 if ph == "H" else 0, S.ndof))
    def mask(S, ph, x, z, bad): return e0(S, ph, x, z)[3] if np.any(bad) else np.zeros(len(x), bool)
    def vel(S, ph, y, x, z): u, w, b = K.vel(sp(S, ph), c(y), c(x), c(z), F); return u, w, mask(S, ph, x, z, b)
    def flow(S, ph, y, x, z, tau): X, Z, ch, it, b = K.carry(sp(S, ph), c(y), c(x), c(z), tau, F, 2e-16*4, 60); return (X, Z, float(ch), it, np.zeros(len(x), bool)) if not np.any(b) else f0(S, ph, y, x, z, tau)
    class B:                                                             # the matrix B by its action only
        def __init__(s, S, ph, x, z): s.a = (sp(S, ph), c(x), c(z)); s.shape = (2*len(x), S.ndof)
        def __matmul__(s, y): u, w, _ = K.vel(s.a[0], c(y), *s.a[1:], F); return np.r_[u, w]
    def bmat(S, ph, x, z): b = B(S, ph, x, z); return b, mask(S, ph, x, z, K.vel(b.a[0], np.zeros(S.ndof), *b.a[1:], F)[2])
    class Dense:
        def __init__(s, M): s.M = M
        def toarray(s): return s.M
    def gram(q, Bs):
        n = next(iter(Bs.values())).shape[1]; M = np.zeros((n, n))
        for ph, b in Bs.items(): m = len(b.a[1]); K.assemble(*b.a, c(q.w[ph][:m]), G.rho[ph], F, M)
        return Dense(M)
    def load(q, Bs, t):
        n = next(iter(Bs.values())).shape[1]; r = np.zeros(n)
        for ph, b in Bs.items(): m = len(b.a[1]); K.load(*b.a, c(q.w[ph][:m]), G.rho[ph], c(t[ph][:m]), c(t[ph][m:]), np.zeros(n), F, r)
        return r
    T3.vel, T3.flow, G.bmat, G.Pts.gram, G.Pts.load = vel, flow, bmat, gram, load
    i0 = R.Space.__init__; acc0 = R.Space._acc
    def init(S, *a, **k):                                                # mass and viscous matrices: skip the two old calls per phase, add the same sums afterwards
        R.Space._acc = lambda *_: None
        try: i0(S, *a, **k)
        finally: R.Space._acc = acc0
        for ph in "LH": x, z, w = map(c, S.pts[ph]); K.assemble(sp(S, ph), x, z, w, 1.0, F, S.M); K.viscous(sp(S, ph), x, z, w, S.mu[ph], F, S.A)
    R.Space.__init__ = init

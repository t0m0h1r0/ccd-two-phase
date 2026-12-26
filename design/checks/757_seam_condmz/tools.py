"""#757 tool rows with known answers, before any real state. Lines: E 0da941fa (seam 1e-9 absolute, condMz 1e-6 relative). The dense side is written as in r2space.kernel_ext / r3r_d.step."""
import sys, time, numpy as np, scipy.linalg as sl, scipy.sparse as sps
import seamcond as T
def dense(M, G1, G0, E, C, keep):
    E = E.toarray(); Dj = 1/np.sqrt(np.diag(E.T @ M @ E)[keep]); A = (C @ E)[:, keep]*Dj; A = A/np.linalg.norm(A, axis=1, keepdims=True); Q, _ = np.linalg.qr(A.T, mode="complete"); Zr = np.zeros((E.shape[1], len(keep) - len(A))); Zr[keep] = Dj[:, None]*Q[:, len(A):]; Z = E @ Zr
    e = np.linalg.eigvalsh(Z.T @ M @ Z); s = sl.eigh(Z.T @ G1 @ Z, Z.T @ G0 @ Z, eigvals_only=True); return [s[0] - 1, s[-1] - 1], e[-1]/e[0]
def band(r, n, k=4): A = np.triu(np.tril(r.standard_normal((n, n)), k), -k); return A @ A.T/k
def rows(r, m, n, span): C = np.zeros((m, n)); [C.__setitem__((i, slice(6*i, 6*i + span)), r.standard_normal(span)) for i in range(m)]; return C
out = []
def row(name, ok, *v): out.append(bool(ok)); print(("ok  " if ok else "NG  ") + name, *v, flush=True)
def both(name, M, G1, G0, E, C, keep, true=None, tc=None):
    d, c = dense(M, G1, G0, E, C, keep); K = T.Kernel(M, E, C, keep); s, i = T.seam(K, G1, G0); q, j = T.condmz(K, M); ref = true or d; rc = tc or c
    row(name, max(abs(s[0] - ref[0]), abs(s[1] - ref[1]), abs(s[0] - d[0]), abs(s[1] - d[1])) <= 1e-9 and abs(q/rc - 1) <= 1e-6, "seam %.12e %.12e | new-ref %.1e %.1e | new-dense %.1e %.1e | width %.0e %.0e | its %s | condMz %.10g rel %.1e width %.0e its %s tries %d %d %d %d" % (*s, s[0] - ref[0], s[1] - ref[1], s[0] - d[0], s[1] - d[1], i["low"]["width"], i["high"]["width"], i["its"], q, q/rc - 1, j["width"], j["its"], i["low"]["tries"], i["high"]["tries"], j["big"]["tries"], j["small"]["tries"]))
def pencil(r, n, d, m, cond=1e3):
    """diagonal pencil on W known by hand: rows act on the first m coordinates only, so W = the others; d = ev - 1 there; off W the numbers are far outside (wrong if W is ignored)"""
    M = np.diag(np.r_[np.full(m, 1.), np.geomspace(1, 1/cond, n - m)]); G0 = np.diag(r.uniform(.5, 100., n)); G1 = G0*np.diag(np.r_[np.full(m, 1.5), 1 + d]); C = np.zeros((m, n)); C[:, :m] = r.standard_normal((m, m)); return M, G1, G0, C
def main():
    # 0  the hand example of PAPER.md 6: diag(9, 4, 1), row (1, 0, 0)
    class K3: pass
    K = T.Kernel(np.eye(3), sps.identity(3), np.array([[1., 0, 0]]), np.arange(3)); H = np.diag([9., 4, 1]); c = [T.Signs(sps.csr_matrix(s*np.eye(3) - H), K).neg for s in (5., 3., .5)]; row("0 counts of the hand example", c == [0, 1, 2], c)
    q, j = T.condmz(K, H); row("0 condMz of the hand example (4, not 9)", abs(q - 4) < 1e-12, q)
    r = np.random.default_rng(3); n, m = 300, 15; E = sps.csr_matrix(np.vstack([np.eye(n), r.integers(-2, 3, (20, n))*(r.random((20, n)) < .05)])); N = n + 20; keep = np.delete(np.arange(n), [7, 200])
    M, G0 = band(r, N) + .1*np.eye(N), band(r, N) + .5*np.eye(N); C = rows(r, m, N, 20); P = band(r, N)
    both("general: ties, dropped columns, rows across", M, G0 + 1e-4*(P - 1.5*np.eye(N)), G0, E, C, keep)
    both("E1 G1 = (1 + 1e-4) G0", M, (1 + 1e-4)*G0, G0, E, C, keep, [1e-4, 1e-4]); both("G1 = G0", M, G0, G0, E, C, keep, [0., 0.])
    both("both ends positive", M, G0 + 1e-4*(P + .3*np.eye(N)), G0, E, C, keep)
    I = sps.identity(300, format="csr"); k = np.arange(300); L = 285
    for t, d in (("E2 double ends", np.r_[-3e-4, -3e-4, 5e-4, 5e-4, r.uniform(-1e-4, 1e-4, L - 4)]), ("E2 ends 1e-10 apart", np.r_[-3e-4, -3e-4 + 1e-10, 5e-4, 5e-4 - 1e-10, r.uniform(-1e-4, 1e-4, L - 4)]),
                 ("E4 heavy inside, one alone", np.r_[-1e-5*(1 + 1e-6*r.random(L - 1)), 7e-4]), ("E4 one alone just outside", np.r_[r.uniform(-1e-4, 1e-4, L - 1), 1.0001e-4]), ("dense near both ends", np.sort(r.uniform(-1e-4, 1e-4, L)))):
        M_, G1, G0_, C_ = pencil(r, 300, d, m); both(t, M_, G1, G0_, I, C_, k, [d.min(), d.max()])
    # condMz with a known spectrum on W: M = B^T Lam B with unit diagonal is not free, so the scaling D is undone: rows and M given in the scaled coordinate through E = I, M_scaled = D M D
    for cond in (1e4, 1e6, 1e8):
        U = np.linalg.qr(r.standard_normal((300, 300)))[0]; M_ = (U*np.geomspace(1, 1/cond, 300)) @ U.T; M_ = (M_ + M_.T)/2; d, c = dense(M_, M_, M_, I, C[:, :300], k); K = T.Kernel(M_, I, C[:, :300], k); q, j = T.condmz(K, M_); row("E3 condMz %.3g" % c, abs(q/c - 1) <= 1e-6, "rel %.1e width %.0e its %s counts %s" % (q/c - 1, j["width"], j["its"], j["small"]["counts"]))
    for e in (2e-4, 2e-6, 2e-8):                         # pairs [[1, 1 - e], [1 - e, 1]] on two coordinates of W, the rest between: condMz = (2 - e)/e exactly
        M_ = np.eye(300); M_[298, 299] = M_[299, 298] = 1 - e; K = T.Kernel(M_, I, np.eye(15, 300), k); q, j = T.condmz(K, M_); d = dense(M_, M_, M_, I, np.eye(15, 300), k)[1]; v = (2 - (1 - M_[298, 299]))/(1 - M_[298, 299]); row("E3 condMz = %.8g by hand" % v, abs(q/v - 1) <= 1e-6 and abs(q/d - 1) <= 1e-6, "new/hand-1 %.1e dense/hand-1 %.1e width %.0e" % (q/v - 1, d/v - 1, j["width"]))
    for cond in (1e6, 1e8):                              # the count changes from 0 to 1 at the end itself: shifts a relative 1e-6 outside and inside; W's end far below the whole space's reading without rho
        U = np.linalg.qr(r.standard_normal((300, 300)))[0]; M_ = (U*np.geomspace(1, 1/cond, 300)) @ U.T; M_ = (M_ + M_.T)/2; K = T.Kernel(M_, I, C[:, :300], k); H = K.of(M_); Q2 = np.linalg.svd(K.A)[2][15:]; l = np.linalg.eigvalsh(Q2 @ H @ Q2.T)[0]; c = [T.Signs(H - l*(1 - w)*I, K) for w in (1e-6, -1e-6)]; row("count on both sides of the end, condition %.0e" % cond, [v.neg for v in c] == [0, 1] and all(abs(v.near/(l*1e-6) - 1) < .05 for v in c), [v.neg for v in c], "distance/true %.3f %.3f rho %.0e" % (c[0].near/(l*1e-6), c[1].near/(l*1e-6), c[0].rho))
    # a start vector without the end vector: the count must catch it
    M_, G1, G0_, C_ = pencil(r, 300, np.r_[r.uniform(-1e-4, 1e-4, L - 1), 7e-4], m); K = T.Kernel(M_, I, C_, k); real = T.lanczos; seen = []
    def blind(op, B, K, seed, both=True):
        if seed == 0:
            f = lambda x: x*(np.arange(300) != 299); g = K.P; K.P = lambda x: f(g(x)); o = real(op, B, K, seed, both); K.P = g; seen.append(o[1][0]); return o
        return real(op, B, K, seed, both)
    T.lanczos = blind; s, i = T.seam(K, G1, G0_); T.lanczos = real; row("start vector blind to the end: found on the second start", seen[0] < 2e-4 and abs(s[1] - 7e-4) < 1e-9 and i["high"]["tries"] == 2, seen[0], s[1], i["high"]["counts"])
    def stops(name, f):
        try: f(); row(name, False, "no stop")
        except T.NotSettled as e: row(name, True, str(e)[:80])
    C2 = C_.copy(); C2[3] = 2*C2[4]; stops("dependent rows: stops", lambda: T.Kernel(M_, I, C2, k)); stops("G0 indefinite on W: stops", lambda: T.seam(K, G1, G0_ - np.diag(np.r_[np.zeros(299), 1e3])))
    T.ITMAX = 4; stops("too few iterations: stops", lambda: T.seam(K, G1, G0_)); T.ITMAX = 400
    d2 = np.r_[np.zeros(m), np.full(L, 0.)]; M3, G3, G03, C3 = pencil(r, 300, np.zeros(L), m); s, _ = T.seam(T.Kernel(M3, I, C3, k), G3, G03); row("numbers off W (0.5) are not read", max(map(abs, s)) < 1e-12, s)
    print(f"{sum(out)} of {len(out)} rows ok"); return all(out)
if __name__ == "__main__": sys.exit(not main())

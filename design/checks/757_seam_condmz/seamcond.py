"""#757: seam and condMz without the kernel basis Z, same definitions as r2space.kernel_ext / r3r_d.step (PAPER.md). Trial code: nothing in crest/ uses it.
W = {A x = 0}, x = the kept columns scaled by D = diag(E^T M E)^(-1/2). Each end of a spectrum on W comes from a Lanczos iteration (full reorthogonalisation, fixed seed),
the returned number is the quotient of a vector of W (never outside the true end), and the number of eigenvalues beyond theta + w, counted from the signs of a sparse LDL^T
and of its Schur matrix, must be 0. If it does not become 0, or the residual does not reach the line, NotSettled is raised: no unfinished value is returned."""
import numpy as np, scipy.sparse as sps, scipy.linalg as sl, scipy.sparse.linalg as sla
RES, ITMAX, TRY = 1e-7, 400, 3                       # residual / spread of the Ritz values; iterations; start vectors
class NotSettled(RuntimeError): pass

class Kernel:
    """the space W and the congruence X -> D E^T X E D"""
    def __init__(s, M, E, C, keep):
        """M: mass without density (dof x dof), E: ties (dof x nr), C: interface rows already without the dropped one (m x dof), keep: indices of the kept columns of E"""
        E = sps.csc_matrix(E)[:, keep].tocsr(); m = np.asarray(E.multiply(sps.csr_matrix(M) @ E).sum(0)).ravel()
        if not (m > 0).all(): raise NotSettled("a column without mass")
        s.ED = (E @ sps.diags(1/np.sqrt(m))).tocsr(); A = np.asarray((sps.csr_matrix(C) @ s.ED).todense()); s.A = A/np.linalg.norm(A, axis=1, keepdims=True); s.m, s.n = A.shape; s.keep = np.asarray(keep); s.sA = sps.csr_matrix(s.A)
        nz = np.nonzero(np.abs(s.A).max(0) > 0)[0]; s.nz = nz; s.Az = s.A[:, nz]
        if len(nz) < s.m: raise NotSettled("fewer columns than rows")
        s.Q, R = sl.qr(s.Az.T, mode="economic"); r = np.linalg.svd(R, compute_uv=False); s.smin = float(r[-1]/r[0])
        if not s.smin > 1e-13: raise NotSettled(f"the rows are not independent ({s.smin:.1e})")
    def of(s, X):
        H = (s.ED.T @ sps.csr_matrix(X) @ s.ED).tocsr(); return ((H + H.T)/2).tocsr()
    def P(s, x):
        x = x.copy()
        for _ in range(2): x[s.nz] -= s.Q @ (s.Q.T @ x[s.nz])
        return x

class Signs:
    """sparse LDL^T of a symmetric B (no row exchange) and S = A B^-1 A^T; neg = number of negative eigenvalues of B on W (PAPER.md 4); solve = the constrained inverse"""
    def __init__(s, B, K):
        """first B itself; if its signs cannot be read, B + rho A^T A (the same on W, away from 0 off W) with rho = the largest diagonal entry and 100 times that"""
        s.K = K; s.neg = None; s.rho = 0.; B = sps.csc_matrix(B); r = float(np.abs(B.diagonal()).max())
        for s.rho in (0., r, 100*r):
            s._try(B if s.rho == 0 else sps.csc_matrix(B + s.rho*(K.sA.T @ K.sA)))
            if s.neg is not None: return
    def _try(s, B):
        K = s.K; B.sort_indices()
        try: s.F = sla.splu(B, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        except RuntimeError: return
        d = s.F.U.diagonal()
        if not np.array_equal(s.F.perm_r, s.F.perm_c) or not np.isfinite(d).all(): return
        s.X = s.F.solve(np.asfortranarray(K.A.T)); S = K.Az @ s.X[K.nz]; s.S = (S + S.T)/2; w = np.linalg.eigvalsh(s.S)
        if not np.isfinite(w).all() or (w == 0).any() or (d == 0).any(): return
        x = K.P(np.random.default_rng(1).standard_normal(K.n)); s.near = np.inf; s.back = 0.      # near: smallest |eigenvalue| of B on W (inverse iteration); back: size of the error of the factors as a change of B on W
        for _ in range(6): x /= np.linalg.norm(x); y = K.P(s.solve(x)); q = np.linalg.norm(y); s.near = min(s.near, 1/q); s.back = max(s.back, float(np.linalg.norm(K.P(B @ y) - x)/q)); x = y
        if not 5*s.back < s.near: return                                          # the error may move an eigenvalue across 0: the signs are not read
        s.negB = int((d < 0).sum()); s.neg = s.negB + int((w > 0).sum()) - K.m
    def solve(s, b):
        y = s.F.solve(b); return y - s.X @ np.linalg.solve(s.S, s.K.Az @ y[s.K.nz])

def lanczos(op, B, K, seed, both=True):
    """ends of the spectrum of op (self-adjoint in (x, B y) on W): (theta_min, x, res), (theta_max, x, res), iterations. B None: the plain product."""
    f = (lambda x: x) if B is None else (lambda x: B @ x); V, BV, a, b = [], [], [], []; x = K.P(np.random.default_rng(seed).standard_normal(K.n)); bx = f(x); nr = np.sqrt(x @ bx)
    for it in range(1, min(ITMAX, K.n - K.m) + 1):
        x = x/nr; V.append(x); BV.append(bx/nr); w = K.P(op(x)); a.append(float(w @ BV[-1])); Vm, Bm = np.array(V), np.array(BV)
        for _ in range(2): w = w - Vm.T @ (Bm @ w)
        w = K.P(w); bx = f(w); nr = float(np.sqrt(max(w @ bx, 0.))); t, U = sl.eigh_tridiagonal(a, b); sp = max(t[-1] - t[0], abs(t[0]), abs(t[-1]), 1e-300); r = nr*np.abs(U[-1, [0, -1]])
        if (r[-1] <= RES*(sp if both else abs(t[-1])) and (not both or r[0] <= RES*sp)) or nr <= 1e-14*sp: break
        b.append(nr); x = w
    else:
        if it < K.n - K.m: raise NotSettled(f"residual {r.tolist()} after {it} iterations")
    return [(float(t[i]), K.P(Vm.T @ U[:, i]), float(r[i])) for i in (0, -1)] + [it]

def end(quot, shifted, first, more, w0, cap):
    """first: a vector near the end; quot(x): its quotient, larger = closer to the end; shifted(sigma): the matrix that is positive definite on W iff the end is below sigma. Returns theta, w and the record."""
    t = quot(first); tries = 1; log = []
    while True:
        w, top = w0(t), cap(t)
        while True:
            c = shifted(t + w); log.append((w, c.neg))
            if c.neg == 0: return t, w, dict(width=w, tries=tries, counts=log, margin=c.near/max(c.back, 1e-300), rho=c.rho)
            if w >= top: break
            w = min(10*w, top)
        if tries == TRY: raise NotSettled(f"count beyond the end not 0: {log}")
        tries += 1; t = max(t, quot(more(tries)))

def seam(K, G1, G0, wrel=1e-6, wabs=1e-13, cap=1e-9):
    """[min, max] over W of (x, (G1 - G0) x)/(x, G0 x): r3r_d's seam = [ev[0] - 1, ev[-1] - 1]"""
    H0 = K.of(G0); D = K.of(sps.csr_matrix(G1) - sps.csr_matrix(G0)); F = Signs(H0, K)
    if F.neg != 0: raise NotSettled("G0 is not positive definite on W")
    run = lambda seed: lanczos(lambda x: F.solve(D @ x), H0, K, seed); lo, hi, it = run(0); q = lambda x: float(x @ (D @ x))/float(x @ (H0 @ x)); its = [it]
    def again(k, i): o = run(k); its.append(o[2]); return o[i][1]
    w0 = lambda t: max(wrel*abs(t), wabs); c = lambda t: max(cap, w0(t))
    b, wb, rb = end(q, lambda s: Signs(s*H0 - D, K), hi[1], lambda k: again(k, 1), w0, c)
    a, wa, ra = end(lambda x: -q(x), lambda s: Signs(s*H0 + D, K), lo[1], lambda k: again(k, 0), w0, c)
    return [-a, b], dict(its=its, res=[lo[2], hi[2]], low=ra, high=rb)

def condmz(K, M, wrel=1e-8, cap=3e-7):
    """largest / smallest over W of (x, H x)/(x, x), H = D E^T M E D: kernel_ext's condMz"""
    H = K.of(M); I = sps.identity(K.n, format="csr"); F = Signs(H, K)
    if F.neg != 0: raise NotSettled("M is not positive definite on W")
    q = lambda x: float(x @ (H @ x))/float(x @ x); its = []
    def big(k): o = lanczos(lambda x: H @ x, None, K, k, False); its.append(o[2]); return o[1]
    def small(k): o = lanczos(F.solve, None, K, k, False); its.append(o[2]); return o[1]
    h, l = big(0), small(0)
    b, wb, rb = end(q, lambda s: Signs(s*I - H, K), h[1], lambda k: big(k)[1], lambda t: wrel*t, lambda t: cap*t)
    a, wa, ra = end(lambda x: -q(x), lambda s: Signs(H + s*I, K), l[1], lambda k: small(k)[1], lambda t: -wrel*t, lambda t: -cap*t)
    return b/-a, dict(its=its, res=[h[2], l[2]], big=rb, small=ra, lam=[-a, b], width=wb/b + wa/-a)

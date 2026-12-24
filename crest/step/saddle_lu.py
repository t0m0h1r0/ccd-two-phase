"""min of (1/2) y.G y - b.y over the tied space y = E x with the interface rows C y = 0: factorisation of K = E^T G E (symmetric positive definite, no pivots) by SciPy's own SuperLU (no further dependency; saddle.py uses CHOLMOD) and a small dense Schur matrix S = C K^-1 C^T.
Stops (never returns silently) when a factorisation fails or a pivot / eigenvalue ratio is below the lines fixed on #729 (8017259854)."""
import numpy as np, scipy.sparse as sps, scipy.linalg as sl, scipy.sparse.linalg as sla
PIVOT, SCHUR = 1e-8, 1e-7
class Singular(RuntimeError): pass
class Saddle:
    def __init__(s, G, E, C):
        """G: symmetric (dof x dof), E: ties without the gauge columns (dof x n), C: interface rows of full rank (m x dof); sparse or dense."""
        s.E = sps.csr_matrix(E); K = (s.E.T @ sps.csr_matrix(G) @ s.E).tocsc(); k = K.diagonal()
        if not (k > 0).all(): raise Singular("K has a diagonal entry that is not positive")
        s.q = 1/np.sqrt(k); K = sps.tril(sps.diags(s.q) @ K @ sps.diags(s.q), format="coo"); A = np.asarray((sps.csr_matrix(C) @ s.E).todense()); s.cn = 1/np.linalg.norm(A*s.q, axis=1); s.C = s.cn[:, None]*A*s.q
        K = sps.csc_matrix(K + sps.tril(K, -1).T); K.sort_indices()
        try: s.F = sla.splu(K, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        except RuntimeError as e: raise Singular(f"K is singular: {e}") from None
        d = s.F.U.diagonal()
        if not (np.array_equal(s.F.perm_r, s.F.perm_c) and (d > 0).all()): raise Singular("K is not positive definite: a row exchange or a pivot that is not positive")      # same row and column order and positive pivots: K = L D L^T with D > 0
        s.pivot = float(d.min()/d.max()); s.X = s._k(s.C.T); S = s.C @ s.X; S = (S + S.T)/2; w = np.linalg.eigvalsh(S); s.schur = float(w[0]/w[-1])
        if not (s.pivot >= PIVOT and s.schur >= SCHUR):                   # nan stops too
            raise Singular(f"pivot ratio {s.pivot:.1e} (line {PIVOT:.0e}), Schur ratio {s.schur:.1e} (line {SCHUR:.0e})")
        s.S = sl.cho_factor(S)
    def _k(s, B): return s.F.solve(np.asfortranarray(B))
    def apply(s, r, g=0.0):
        """y = E x with K x + C^T lam = E^T r, C y = g; r: (dof,) or (dof, k), g: (m,) or 0."""
        R = (s.E.T @ r); one = R.ndim == 1; R = s.q[:, None]*(R[:, None] if one else R); B = s._k(R); B = B - s.X @ sl.cho_solve(s.S, s.C @ B - (s.cn*g)[:, None] if np.ndim(g) else s.C @ B); y = s.E @ (s.q[:, None]*B); return y[:, 0] if one else y
    def solve(s, res, C, y, n):
        """n corrections with the residual res(y) formed by the caller, and with the interface rows; returns y and the relative size of each correction."""
        h = []
        for _ in range(n): d = s.apply(res(y), -(C @ y)); y = y + d; h.append(float(np.abs(d).max()/max(np.abs(y).max(), 1e-300)))
        return y, h
    def dual(s, r):
        """norm of the functional r on {C y = 0} in the dual of G. The part C^T lam (large: the interface pressure) is taken off first, twice; r.y would cancel."""
        R = s.q*(s.E.T @ r)
        for _ in range(3): B = s._k(R[:, None])[:, 0]; R = R - s.C.T @ sl.cho_solve(s.S, s.C @ B)
        return float(np.sqrt(max(R @ s._k(R[:, None])[:, 0], 0.0)))

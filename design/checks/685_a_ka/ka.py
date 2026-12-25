"""Diagnostic candidate "ka" (D1 8068824711, check C 8068845677; #685): penalty of the jump of the third normal derivative of the stream function on the grid edges next to cut cells, added to the viscous form of the STAGE only.
j(y, v) = gamma sum_phase mu_phase h^3 sum_{e in F_phase} int_e [d_n^3 psi_y][d_n^3 psi_v] ds ; F_phase = grid edges whose two cells both hold points of the phase and at least one of them is cut. Space, ties, constraints, rules, Theta, masses: unchanged. Not part of the method; gamma = 0 is the method."""
import os, numpy as np, scipy.sparse as sps, r2space as R
GAM = float(os.environ.get("GAMMA", 0.)); REC = {}
g_, w_ = np.polynomial.legendre.leggauss(6); g_, w_ = (g_ + 1)/2, w_/2; B_ = R.S1(g_, 0); GRAM = B_.T @ (w_[:, None]*B_); L_ = np.linalg.cholesky(GRAM).T                          # int_0^1 of the six values on an edge (degree 10: exact)
def _d3():
    """jump of the third derivative at a node, over the 7 coefficients i-3..i+3, unit spacing; from the basis polynomials themselves (degree 5 through 6 points), not from a formula"""
    t = np.linspace(0, 1, 6); V = np.linalg.inv(np.vander(t, 6, increasing=True)) @ R.S1(t, 0); d3 = lambda x: np.array([0, 0, 0, 6, 24*x, 60*x*x]) @ V; j = np.zeros(7); j[1:] += d3(0.); j[:6] -= d3(1.); return j
W7 = np.array([1, -6, 15, -20, 15, -6, 1])/60.; assert np.abs(_d3() - W7).max() < 1e-11      # the exact values (C 8068845677), confirmed on the basis in use
def edges(S, ph):
    """(direction, i, k): direction 0 = edge x = i h, k <= y/h <= k+1 between the cells (i-1, k), (i, k); 1 = the same with x and y exchanged"""
    N = S.N; x, y, _ = S.pts[ph][:3]; own = set(zip((np.floor(x*N).astype(int) % N).tolist(), (np.floor(y*N).astype(int) % N).tolist())); cut = {(int(i) % N, int(k) % N) for i, k in S.cut}; o = []
    for (i, k) in sorted(own):
        for d, q in ((0, ((i - 1) % N, k)), (1, (i, (k - 1) % N))):
            if q in own and ((i, k) in cut or q in cut): o.append((d, i, k) if d == 0 else (d, k, i))
    return o
def factor(S, gamma=1.):
    """sparse F with J = F^T F, six rows per edge; the constant columns are never touched"""
    N = S.N; r, c, v, info = [], [], [], []; n = 0
    for ph in "LH":
        E = edges(S, ph); lut, o = S.lut[ph], S.off[ph]; f = np.sqrt(gamma*S.mu[ph])*N*np.einsum("m,pl->pml", W7, L_).reshape(6, 42)
        for d, i, k in E:
            a, b = np.meshgrid((i + np.arange(-3, 4)) % N, (k + np.arange(-2, 4)) % N, indexing="ij"); j = lut[a, b] if d == 0 else lut[b, a]; assert (j >= 0).all(), (ph, d, i, k); r.append(np.repeat(np.arange(n, n + 6), 42)); c.append(np.tile(o + j.ravel(), 6)); v.append(f.ravel()); n += 6
        info.append(len(E))
    return sps.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(n, S.ndof)), info
def add(P):
    """called on the stage space inside the step: a -> a + j"""
    REC.clear(); S = P["S"]
    if GAM == 0.: return
    F, info = factor(S, GAM); S.A = S.A + (F.T @ F).toarray(); REC.update(F=F, edges=info)
def spent(ym, tau):
    """tau j(y_m, y_m): the numerical dissipation of the term, per phase"""
    if not REC: return [0., 0.]
    q = (REC["F"] @ ym)**2; m = 6*REC["edges"][0]; return [float(tau*q[:m].sum()), float(tau*q[m:].sum())]

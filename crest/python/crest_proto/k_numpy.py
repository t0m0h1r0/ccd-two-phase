"""One cluster of the point work, NumPy: carry points by the implicit midpoint rule, evaluate the basis there, add up the small matrices (sorted by cell, one BLAS product per cell).
A space is (lut, off, nconst, ndof): lut[i, k] = node number or -1, off = first column of the phase, nconst = 2 (outer phase, two constant velocities after the nodes) or 0."""
import numpy as np
B = np.arange(-2, 4)
def basis(t, F):
    """values and first derivatives of the 6 local functions at t in [0, 1): (n, 6) each."""
    P = t[:, None]**np.arange(6); return P @ F, (P[:, :5]*np.arange(1, 6)) @ F[1:]
def locate(x, N): X = x*N; i = np.floor(X).astype(np.int64); return i, X - i
def patch(sp, i, k): lut, off, nc, nd = sp; N = len(lut); j = lut[(i[:, None] + B)[:, :, None] % N, (k[:, None] + B)[:, None, :] % N]; return j, off
CH = 4096                                                                # points per block: the work arrays stay in the cache
def vel(sp, y, x, z, F):
    if len(x) > CH: r = [vel(sp, y, x[a:a + CH], z[a:a + CH], F) for a in range(0, len(x), CH)]; return tuple(np.concatenate([q[k] for q in r]) for k in range(3))
    N = len(sp[0]); i, s = locate(x, N); k, t = locate(z, N); a0, a1 = basis(s, F); b0, b1 = basis(t, F); j, off = patch(sp, i, k); m = j < 0; c = np.where(m, 0.0, y[off + np.maximum(j, 0)]); n = int(sp[0].max()) + 1; e = y[off + n:off + n + 2] if sp[2] else (0.0, 0.0)
    return np.einsum("pa,pab,pb->p", a0, c, b1*N, optimize=True) + e[0], -np.einsum("pa,pab,pb->p", a1*N, c, b0, optimize=True) + e[1], m.any((1, 2))
def carry(sp, y, x, z, tau, F, tol=8e-16, nmax=60):
    X, Z = x.copy(), z.copy()
    for it in range(1, nmax + 1):
        u, v, bad = vel(sp, y, (x + X)/2, (z + Z)/2, F); Xn, Zn = x + tau*u, z + tau*v; ch = max(np.abs(Xn - X).max(), np.abs(Zn - Z).max()); X, Z = Xn, Zn
        if ch < tol: break
    return X, Z, float(ch), it, bad
def rows(sp, x, z, F):
    N = len(sp[0]); i, s = locate(x, N); k, t = locate(z, N); a0, a1 = basis(s, F); b0, b1 = basis(t, F); j, off = patch(sp, i, k); m = j < 0; n = len(x); nn = 36 + sp[2]; U, V = np.zeros((n, nn)), np.zeros((n, nn)); U[:, :36] = np.where(m, 0, a0[:, :, None]*(b1*N)[:, None, :]).reshape(n, 36); V[:, :36] = np.where(m, 0, -(a1*N)[:, :, None]*b0[:, None, :]).reshape(n, 36)
    if sp[2]: U[:, 36] = 1; V[:, 37] = 1
    return (i % N)*N + k % N, j.reshape(n, 36), U, V
def cols_of(sp, j):
    """columns of one cell and the local functions they belong to; nodes without a number (-1) are left out, so no column appears twice"""
    lut, off, nc, nd = sp; n = int(lut.max()) + 1; k = np.flatnonzero(j >= 0); c = off + j[k]; return (np.r_[c, off + n, off + n + 1], np.r_[k, 36, 37]) if nc else (c, k)
def assemble(sp, x, z, w, rho, F, M): add(sp, *rows(sp, x, z, F), w, rho, rho, M)
def viscous(sp, x, z, w, mu, F, A):
    N = len(sp[0]); i, s = locate(x, N); k, t = locate(z, N); a0, a1 = basis(s, F); b0, b1 = basis(t, F); Q = np.arange(2, 6)*np.arange(1, 5); a2 = (s[:, None]**np.arange(4)*Q) @ F[2:]*N*N; b2 = (t[:, None]**np.arange(4)*Q) @ F[2:]*N*N; j, off = patch(sp, i, k); n = len(x)
    add((sp[0], sp[1], 0, sp[3]), (i % N)*N + k % N, j.reshape(n, 36), ((a1*N)[:, :, None]*(b1*N)[:, None, :]).reshape(n, 36), (a0[:, :, None]*b2[:, None, :] - a2[:, :, None]*b0[:, None, :]).reshape(n, 36), w, 4*mu, mu, A)
def add(sp, cell, j, U, V, w, g0, g1, M):
    o = np.argsort(cell, kind="stable"); cs = cell[o]; st = np.flatnonzero(np.r_[True, cs[1:] != cs[:-1], True])
    for a, b in zip(st[:-1], st[1:]): q = o[a:b]; u, v = U[q], V[q]; g = w[q][:, None]; L = u.T @ (g0*g*u) + v.T @ (g1*g*v); c, k = cols_of(sp, j[q[0]]); M[c[:, None], c] += L[k[:, None], k]
def load(sp, x, z, w, rho, tu, tv, y, F, r):
    """r += rho B^T w (t - B y)."""
    if len(x) > CH:
        for a in range(0, len(x), CH): q = slice(a, a + CH); load(sp, x[q], z[q], w[q], rho, tu[q], tv[q], y, F, r)
        return
    u, v, _ = vel(sp, y, x, z, F); cell, j, U, V = rows(sp, x, z, F); g = rho*w; d = (g*(tu - u))[:, None]*U + (g*(tv - v))[:, None]*V; r += np.bincount((sp[1] + np.maximum(j, 0)).ravel(), d[:, :36].ravel(), len(r))
    if sp[2]: n = int(sp[0].max()) + 1; r[sp[1] + n:sp[1] + n + 2] += d[:, 36:].sum(0)
def stage(A, y, Bs, x, z, w, rho, tau, F, M):
    """the whole cluster for one phase: carry by A's velocity, old values at the old points, matrix of the space Bs at the carried points."""
    X, Z, ch, it, bad = carry(A, y, x, z, tau, F); tu, tv, _ = vel(A, y, x, z, F); assemble(Bs, X, Z, w, rho, F, M); return X, Z, tu, tv, ch, it

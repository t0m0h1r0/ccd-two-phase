"""The same cluster in Numba (no fastmath). Same loops as rust/src/lib.rs, same order of operations."""
import numpy as np, numba as nb
from numba import njit, prange
@njit(inline="always")
def basis(t, F, s0, s1, n):
    for a in range(6):
        p, d = F[5, a], 0.0
        for q in range(4, -1, -1): d = d*t + p; p = p*t + F[q, a]
        s0[a] = p; s1[a] = d*n
@njit(inline="always")
def point(lut, x, z, F, a0, a1, b0, b1, ii, kk):
    N = lut.shape[0]; X, Z = x*N, z*N; i, k = np.floor(X), np.floor(Z); basis(X - i, F, a0, a1, N); basis(Z - k, F, b0, b1, N); i, k = int(i), int(k)
    for a in range(6): ii[a] = (i + a - 2) % N; kk[a] = (k + a - 2) % N
@njit(inline="always")
def velocity(lut, off, y, a0, a1, b0, b1, ii, kk, e0, e1):
    u, v, bad = 0.0, 0.0, False
    for a in range(6):
        p, q = 0.0, 0.0
        for b in range(6):
            j = lut[ii[a], kk[b]]
            if j < 0: bad = True
            else: c = y[off + j]; p += c*b1[b]; q += c*b0[b]
        u += a0[a]*p; v -= a1[a]*q
    return u + e0, v + e1, bad
def _vel(nt, lut, off, nc, nn, y, x, z, F, u, v):
    e0, e1 = (y[off + nn], y[off + nn + 1]) if nc else (0.0, 0.0); n = len(x); nb_ = np.zeros(nt, np.int64)
    for t in prange(nt):
        a0, a1, b0, b1 = np.empty(6), np.empty(6), np.empty(6), np.empty(6); ii, kk = np.empty(6, np.int64), np.empty(6, np.int64); c = 0
        for p in range(n*t//nt, n*(t + 1)//nt): point(lut, x[p], z[p], F, a0, a1, b0, b1, ii, kk); u[p], v[p], b = velocity(lut, off, y, a0, a1, b0, b1, ii, kk, e0, e1); c += b
        nb_[t] = c
    return nb_.sum()
def _carry(nt, lut, off, nc, nn, y, x, z, tau, F, X, Z, tol, nmax):
    e0, e1 = (y[off + nn], y[off + nn + 1]) if nc else (0.0, 0.0); n = len(x); X[:] = x; Z[:] = z; ch = 0.0; it = 0; cs = np.empty(nt); bs = np.zeros(nt, np.int64)
    for it in range(1, nmax + 1):
        for t in prange(nt):
            a0, a1, b0, b1 = np.empty(6), np.empty(6), np.empty(6), np.empty(6); ii, kk = np.empty(6, np.int64), np.empty(6, np.int64); m = 0.0; c = 0
            for p in range(n*t//nt, n*(t + 1)//nt):
                point(lut, (x[p] + X[p])/2, (z[p] + Z[p])/2, F, a0, a1, b0, b1, ii, kk); u, v, b = velocity(lut, off, y, a0, a1, b0, b1, ii, kk, e0, e1); xn, zn = x[p] + tau*u, z[p] + tau*v; m = max(m, abs(xn - X[p]), abs(zn - Z[p])); X[p] = xn; Z[p] = zn; c += b
            cs[t] = m; bs[t] = c
        ch = cs.max()
        if ch < tol: break
    return ch, it, bs.sum()
@njit(inline="always")
def second(t, F, n, s2):
    for a in range(6): s2[a] = (((20*F[5, a])*t + 12*F[4, a])*t + 6*F[3, a])*t + 2*F[2, a]; s2[a] = s2[a]*n*n
def _blocks(lut, off, nc, nn, x, z, w, g0, g1, F, visc):
    N = lut.shape[0]; n = len(x); cell = np.empty(n, np.int64); start = np.zeros(N*N + 1, np.int64); m = 36 + nc
    for p in range(n): cell[p] = (int(np.floor(x[p]*N)) % N)*N + int(np.floor(z[p]*N)) % N; start[cell[p] + 1] += 1
    act = np.flatnonzero(start[1:]); start = np.cumsum(start); pos = start.copy(); order = np.empty(n, np.int64)
    for p in range(n): order[pos[cell[p]]] = p; pos[cell[p]] += 1
    blk = np.zeros((len(act), m, m)); col = np.empty((len(act), m), np.int64)
    for h in prange(len(act)):
        a0, a1, b0, b1 = np.empty(6), np.empty(6), np.empty(6), np.empty(6); ii, kk = np.empty(6, np.int64), np.empty(6, np.int64); u, v = np.zeros(m), np.zeros(m); a2, b2 = np.empty(6), np.empty(6); L = blk[h]; ce = act[h]
        if nc: u[36] = 1.0; v[37] = 1.0; col[h, 36] = off + nn; col[h, 37] = off + nn + 1
        for q in range(start[ce], start[ce + 1]):
            p = order[q]; point(lut, x[p], z[p], F, a0, a1, b0, b1, ii, kk); gp, gq = w[p]*g0, w[p]*g1
            if visc:
                second(x[p]*N - np.floor(x[p]*N), F, N, a2); second(z[p]*N - np.floor(z[p]*N), F, N, b2)
                for a in range(6):
                    for b in range(6): u[6*a + b] = a1[a]*b1[b]; v[6*a + b] = a0[a]*b2[b] - a2[a]*b0[b]
            else:
                for a in range(6):
                    for b in range(6): u[6*a + b] = a0[a]*b1[b]; v[6*a + b] = -a1[a]*b0[b]
            for r in range(m):
                gu, gv = gp*u[r], gq*v[r]
                for s in range(m): L[r, s] += gu*u[s] + gv*v[s]
        for a in range(6):
            for b in range(6): col[h, 6*a + b] = off + lut[ii[a], kk[b]] if lut[ii[a], kk[b]] >= 0 else -1
    return act, blk, col
def _dense(blk, col, M):
    m = col.shape[1]
    for h in range(len(blk)):
        for r in range(m):
            if col[h, r] < 0: continue
            for s in range(m):
                if col[h, s] >= 0: M[col[h, r], col[h, s]] += blk[h, r, s]
def _stencil(blk, col, off, D, P, Q):
    """the same sums, kept as 11 x 11 neighbours per node (D), the two constant columns (P) and their 2 x 2 block (Q)"""
    for h in range(len(blk)):
        for r in range(36):
            j = col[h, r] - off
            if j < 0: continue
            for s in range(36):
                if col[h, s] >= 0: D[j, 11*(s//6 - r//6 + 5) + s%6 - r%6 + 5] += blk[h, r, s]
            for s in range(36, col.shape[1]): P[j, s - 36] += blk[h, r, s]
        for r in range(36, col.shape[1]):
            for s in range(36, col.shape[1]): Q[r - 36, s - 36] += blk[h, r, s]
def _index(lut, off, D, P, ptr, idx, val):
    """rows of one phase in compressed form (columns increasing); returns the number of entries. Call with empty idx to count."""
    N = lut.shape[0]; nn = D.shape[0]; ii = np.empty(nn, np.int64); kk = np.empty(nn, np.int64); n = 0; c = np.empty(121, np.int64); v = np.empty(121)
    for i in range(N):
        for k in range(N):
            if lut[i, k] >= 0: ii[lut[i, k]] = i; kk[lut[i, k]] = k
    for j in range(nn):
        m = 0
        for a in range(11):
            for b in range(11):
                q = lut[(ii[j] + a - 5) % N, (kk[j] + b - 5) % N]
                if q >= 0 and D[j, 11*a + b] != 0.0: c[m] = off + q; v[m] = D[j, 11*a + b]; m += 1
        if len(idx):
            o = np.argsort(c[:m])
            for t in range(m): idx[n + t] = c[o[t]]; val[n + t] = v[o[t]]
        n += m
        for t in range(P.shape[1]):
            if len(idx): idx[n] = off + nn + t; val[n] = P[j, t]
            n += 1
        ptr[j + 1] = n
    return n
def _load(nt, lut, off, nc, nn, x, z, w, rho, tu, tv, y, F, r):
    e0, e1 = (y[off + nn], y[off + nn + 1]) if nc else (0.0, 0.0); n = len(x); R = np.zeros((nt, len(r)))
    for t in prange(nt):
        a0, a1, b0, b1 = np.empty(6), np.empty(6), np.empty(6), np.empty(6); ii, kk = np.empty(6, np.int64), np.empty(6, np.int64); o = R[t]
        for p in range(n*t//nt, n*(t + 1)//nt):
            point(lut, x[p], z[p], F, a0, a1, b0, b1, ii, kk); u, v, b = velocity(lut, off, y, a0, a1, b0, b1, ii, kk, e0, e1); g = w[p]*rho; du, dv = g*(tu[p] - u), g*(tv[p] - v)
            for a in range(6):
                for b in range(6):
                    j = lut[ii[a], kk[b]]
                    if j >= 0: o[off + j] += du*a0[a]*b1[b] - dv*a1[a]*b0[b]
            if nc: o[off + nn] += du; o[off + nn + 1] += dv
    for t in range(nt): r += R[t]
opt = dict(cache=True, parallel=True); vel_, carry_, blocks_, load_ = njit(**opt)(_vel), njit(**opt)(_carry), njit(**opt)(_blocks), njit(**opt)(_load); dense_, stencil_, index_ = njit(cache=True)(_dense), njit(cache=True)(_stencil), njit(cache=True)(_index)
def sp4(s): return s[0], s[1], s[2], int(s[0].max()) + 1
def vel(sp, y, x, z, F): u, v = np.empty(len(x)), np.empty(len(x)); b = vel_(nb.get_num_threads(), *sp4(sp), y, x, z, F, u, v); return u, v, b
def carry(sp, y, x, z, tau, F, tol=8e-16, nmax=60): X, Z = np.empty(len(x)), np.empty(len(x)); ch, it, b = carry_(nb.get_num_threads(), *sp4(sp), y, x, z, tau, F, X, Z, tol, nmax); return X, Z, ch, it, b
def assemble(sp, x, z, w, rho, F, M): dense_(*blocks_(*sp4(sp), x, z, w, rho, rho, F, False)[1:], M)
def viscous(sp, x, z, w, mu, F, A): dense_(*blocks_(sp[0], sp[1], 0, int(sp[0].max()) + 1, x, z, w, 4*mu, mu, F, True)[1:], A)
def sparse(sp, x, z, w, g0, g1, F, visc):
    """(data, indices, indptr) of the rows of this phase (nodes, then the constant columns), same sums as assemble / viscous; the grid must have at least 11 cells per side"""
    lut, off, nc, nn = sp4(sp); assert len(lut) >= 11; m = 0 if visc else nc; _, blk, col = blocks_(lut, off, m, nn, x, z, w, g0, g1, F, visc); D, P, Q = np.zeros((nn, 121)), np.zeros((nn, m)), np.zeros((m, m)); stencil_(blk, col, off, D, P, Q); del blk; ptr = np.zeros(nn + 1, np.int64); e = np.empty(0, np.int64)
    n = index_(lut, off, D, P, ptr, e, P.ravel()[:0]); idx, val = np.empty(n, np.int64), np.empty(n); index_(lut, off, D, P, ptr, idx, val)
    if nc: r = [np.r_[P[:, t], Q[t]] if m else np.empty(0) for t in range(2)]; c = np.r_[off + np.arange(nn), off + nn, off + nn + 1]; val = np.r_[val, r[0], r[1]]; idx = np.r_[idx, np.tile(c, 2)] if m else idx; ptr = np.r_[ptr, ptr[-1] + len(r[0]), ptr[-1] + len(r[0]) + len(r[1])]
    return val, idx, ptr
def load(sp, x, z, w, rho, tu, tv, y, F, r): load_(nb.get_num_threads(), *sp4(sp), x, z, w, rho, tu, tv, y, F, r)
def stage(A, y, Bs, x, z, w, rho, tau, F, M): X, Z, ch, it, b = carry(A, y, x, z, tau, F); tu, tv, _ = vel(A, y, x, z, F); assemble(Bs, X, Z, w, rho, F, M); return X, Z, tu, tv, ch, it
threads = nb.set_num_threads

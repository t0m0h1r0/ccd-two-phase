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
def _assemble(lut, off, nc, nn, x, z, w, g0, g1, F, M, visc):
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
    for h in range(len(act)):
        for r in range(m):
            if col[h, r] < 0: continue
            for s in range(m):
                if col[h, s] >= 0: M[col[h, r], col[h, s]] += blk[h, r, s]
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
opt = dict(cache=True, parallel=True); vel_, carry_, assemble_, load_ = njit(**opt)(_vel), njit(**opt)(_carry), njit(**opt)(_assemble), njit(**opt)(_load)
def sp4(s): return s[0], s[1], s[2], int(s[0].max()) + 1
def vel(sp, y, x, z, F): u, v = np.empty(len(x)), np.empty(len(x)); b = vel_(nb.get_num_threads(), *sp4(sp), y, x, z, F, u, v); return u, v, b
def carry(sp, y, x, z, tau, F, tol=8e-16, nmax=60): X, Z = np.empty(len(x)), np.empty(len(x)); ch, it, b = carry_(nb.get_num_threads(), *sp4(sp), y, x, z, tau, F, X, Z, tol, nmax); return X, Z, ch, it, b
def assemble(sp, x, z, w, rho, F, M): assemble_(*sp4(sp), x, z, w, rho, rho, F, M, False)
def viscous(sp, x, z, w, mu, F, A): assemble_(sp[0], sp[1], 0, int(sp[0].max()) + 1, x, z, w, 4*mu, mu, F, A, True)
def load(sp, x, z, w, rho, tu, tv, y, F, r): load_(nb.get_num_threads(), *sp4(sp), x, z, w, rho, tu, tv, y, F, r)
def stage(A, y, Bs, x, z, w, rho, tau, F, M): X, Z, ch, it, b = carry(A, y, x, z, tau, F); tu, tv, _ = vel(A, y, x, z, F); assemble(Bs, X, Z, w, rho, F, M); return X, Z, tu, tv, ch, it
threads = nb.set_num_threads

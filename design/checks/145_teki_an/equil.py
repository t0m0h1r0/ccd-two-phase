"""discrete rest shape next to the unevenly spaced circle: stationary point of the length at fixed area and fixed spacing functionals F_m = (1/2) int (mu_m - mu_{m+1})|X'|^2 (theorem S). Newton on the KKT system. No step of the scheme."""
import numpy as np
from uneven import interp, Len, Op, area_quad, evalz, R, g
vec = lambda c: np.c_[c.real, c.imag].ravel(); com = lambda v: v[0::2]+1j*v[1::2]
OPS = {}
def parts(v):
    c = com(v); n = len(c)
    if n not in OPS: OPS[n] = Op(c)
    o = OPS[n]; Xp = np.c_[o.dP @ v[0::2], o.dP @ v[1::2]]; X = np.c_[o.P @ v[0::2], o.P @ v[1::2]]; sp = np.hypot(*Xp.T); Nv = np.c_[Xp[:, 1], -Xp[:, 0]]; gL, gA, G = np.zeros(2*n), np.zeros(2*n), np.zeros((n, 2*n))
    for q in (0, 1): gA[q::2] = (o.W*Nv[:, q]) @ o.P; gL[q::2] = (o.W*Xp[:, q]/sp) @ o.dP; G[:, q::2] = (o.Dh*(o.W*Xp[:, q])[:, None]).T @ o.dP
    return gL, gA, G, .5*(o.W*sp**2) @ o.Dh, .5*float((o.W*(X*Nv).sum(1)).sum())
def equil(c0):
    v = vec(c0); n = len(c0); gL, gA, GF, F0, A0 = parts(v); J = np.vstack([gA, GF[:-1]]); lam = np.linalg.lstsq(J.T, gL, rcond=None)[0]; r0 = gL-J.T @ lam; its = 0
    T = np.zeros((2, 2*n)); T[0, 0::2] = 1; T[1, 1::2] = 1                 # fix the two translations (the rotation is kept by the spacing rows only up to a turn of the shape: least squares)
    def res(v, lam): gL, gA, GF, F, A = parts(v); return np.r_[gL-np.vstack([gA, GF[:-1]]).T @ lam, A-A0, (F-F0)[:-1], T @ (v-vec(c0))]
    for its in range(8):
        r = res(v, lam)
        if np.abs(r).max() < 2e-15: break
        x = np.r_[v, lam]; e = 1e-6; K = np.stack([(res(*np.split(x+e*d, [2*n]))-res(*np.split(x-e*d, [2*n])))/(2*e) for d in np.eye(len(x))], 1); dx = np.linalg.lstsq(K, -r, rcond=1e-11)[0]; v = v+dx[:2*n]; lam = lam+dx[2*n:]
    return com(v), np.abs(r0).max(), np.abs(res(v, lam)).max(), its
if __name__ == '__main__':
    for d, k in ((0., 1), (.04, 2)):
        B = []
        for N in (24, 36, 48):
            n = 2*N//3; t = 2*np.pi*np.arange(n)/n; c0 = interp(.5473+.5119j+R*np.exp(1j*(t+d/k*np.sin(k*t+.7)))); c, r0, r1, its = equil(c0); dL = Len(c0)-Len(c); B.append(np.sqrt(max(2*g*dL, 0)))
            print('uneven %.2f wave %d N %d: force left at the start %.2e, after Newton %.1e (%d turns); largest move of the curve /R %.2e; L(c0)-L(rest) %.3e; bound |u|_rho %.3e; |L| rounding %.0e' % (d, k, N, r0, r1, its, np.abs(evalz(c, np.arange(0, n, 1/16))-evalz(c0, np.arange(0, n, 1/16))).max()/R, dL, B[-1], 2e-16*Len(c0)))

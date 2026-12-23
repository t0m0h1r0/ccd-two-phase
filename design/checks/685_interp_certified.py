"""#685 (B 7992082326, C (a)): upper bound of the interpolation part (a = infinity, 7-point kernel) that covers the continuum of angles and
wavenumbers: branch and bound on (K, angle) with per-alias Lipschitz constants, boxes in the data phase for the spline weights, and a tail bound
for the aliases |m| > M from the jumps of phi~. Floating point (no directed rounding)."""
import sys, os, numpy as np
sys.path.insert(0, os.environ["CREST_A"])
from t4 import pphi
g, w = np.polynomial.legendre.leggauss(30)
x = np.concatenate([j + (g + 1)/2 for j in range(-3, 3)]); Wq = np.tile(w/2, 6); P = pphi(x, 64)
def bhat_quad(t, d=0):
    t = np.asarray(t, float); ph = [np.cos, lambda z: -np.sin(z), lambda z: -np.cos(z), np.sin][d]
    out = np.concatenate([ph(np.multiply.outer(c, x)) @ (Wq*P*x**d) for c in np.array_split(t.ravel(), max(1, t.size//20000))])
    return out.reshape(t.shape)
TH, TMAX = 2e-3, 60.0
_tg = np.arange(0, TMAX + 2*TH, TH); _tab = [bhat_quad(_tg, d) for d in range(4)]
def bhat(t, d=0):                                                        # table + cubic Hermite (error <= TH^4 M_4/384, about 1e-13)
    t = np.asarray(t, float); u = np.abs(t); assert u.max() < TMAX; i = (u/TH).astype(int); s = u/TH - i; sign = np.where((t < 0) & (d % 2 == 1), -1.0, 1.0)
    if d == 3: return sign*(_tab[3][i]*(1 - s) + _tab[3][i + 1]*s)
    f0, f1, g0, g1 = _tab[d][i], _tab[d][i + 1], _tab[d + 1][i]*TH, _tab[d + 1][i + 1]*TH
    return sign*((1 + 2*s)*(1 - s)**2*f0 + s*(1 - s)**2*g0 + s*s*(3 - 2*s)*f1 + s*s*(s - 1)*g1)
Mk = [float(Wq @ np.abs(P*x**k)) for k in range(7)]                     # |b^(k)| <= int |x^k phi~|
nod = np.array([pphi(np.array([float(j)]), 64)[0] for j in range(-3, 4)])
s0, s2, s4, s6 = [nod @ np.arange(-3, 4)**p for p in (0, 2, 4, 6)]; s2, s4, s6 = -s2/2, s4/24, -s6/720
f = np.linalg.solve(np.array([[1.0, 2, 2, 2], [0, -1, -4, -9], [0, 1/12, 16/12, 81/12], [0, -1/360, -64/360, -729/360]]),
    [1/s0, -s2/s0**2, s2**2/s0**3 - s4/s0**2, -s2**3/s0**4 + 2*s2*s4/s0**3 - s6/s0**2])
k3 = np.arange(1, 4)
def cq(t, d=0):
    t = np.asarray(t, float)[..., None]
    if d == 0: return f[0] + (2*f[1:]*np.cos(k3*t)).sum(-1)
    return -(2*f[1:]*k3*np.sin(k3*t)).sum(-1)
def csup(K, d):                                                          # sup of |c^(d)| on [-K, K]
    t = np.linspace(0, K, 2001); v = np.abs(cq(t, 0 if d == 0 else 1)) if d < 2 else np.abs((2*f[1:]*k3**2*np.cos(k3*t[:, None])).sum(-1))
    return float(v.max() + (K/2000)*(2*np.abs(f[1:]) @ k3**(d + 1.0))/2)
_bs = {}
def bsup(lo, hi, d):                                                     # sup of |b^(d)| on [lo, hi]: samples + h^2/8 sup|b^(d+2)|
    key = (round(lo, 9), round(hi, 9), d)
    if key not in _bs:
        n = int((hi - lo)/1e-3) + 2; h = (hi - lo)/(n - 1); t = np.linspace(lo, hi, n); _bs[key] = float(np.abs(bhat(t, d)).max() + h*h/8*Mk[d + 2]*1.0001)
    return _bs[key]
M = 4; ms = range(-M, M + 1)
def lip(K):
    c0, c1, c2 = (csup(K, d) for d in (0, 1, 2)); B = {m: [bsup(2*np.pi*m - K, 2*np.pi*m + K, d) for d in (0, 1, 2)] for m in ms}
    L = np.zeros((4, 3))                                                  # components (v1..v4) x (dX, dY, dalpha)
    for mx in ms:
        for my in ms:
            (x0, x1, x2), (y0, y1, y2) = B[mx], B[my]; nz = 2*K + 2*np.pi*(abs(mx) + abs(my))
            A0 = c0*c0*x0*y0; gx, gy = c1*x0 + c0*x1, c1*y0 + c0*y1; hx, hy = c2*x0 + 2*c1*x1 + c0*x2, c2*y0 + 2*c1*y1 + c0*y2
            Ax, Ay = gx*c0*y0, c0*x0*gy; D0 = gx*c0*y0 + c0*x0*gy; Dx, Dy = hx*c0*y0 + gx*gy, gx*gy + c0*x0*hy
            L += np.array([[Ax, Ay, 0], [A0 + nz*Ax, A0 + nz*Ay, nz*A0], [Dx, Dy, D0], [Ax + D0 + nz*Dx, Ay + D0 + nz*Dy, 2*nz*D0]])
    return L
def center(K, al):
    nx, ny = -np.sin(al), np.cos(al); X, Y = K*np.cos(al), K*np.sin(al); A = np.zeros((4,) + K.shape)
    bx = {m: (bhat(X + 2*np.pi*m), bhat(X + 2*np.pi*m, 1)) for m in ms}; by = {m: (bhat(Y + 2*np.pi*m), bhat(Y + 2*np.pi*m, 1)) for m in ms}
    cX, cY, eX, eY = cq(X), cq(Y), cq(X, 1), cq(Y, 1)
    for mx in ms:
        for my in ms:
            (b, db), (e, de) = bx[mx], by[my]; d0 = 1.0 if mx == my == 0 else 0.0; a = cX*b*cY*e
            da = (eX*b + cX*db)*cY*e*nx + cX*b*(eY*e + cY*de)*ny; nz = (X + 2*np.pi*mx)*nx + (Y + 2*np.pi*my)*ny
            A[0] += np.abs(a - d0); A[1] += np.abs(nz*a); A[2] += np.abs(da); A[3] += np.abs(a + nz*da - d0)
    return A
class Jet:
    """value and gradient (X, Y, angle) at box centres, with box-independent sups: s0 >= |f|, s1 >= sum |df|, s2 >= sum |d2f|."""
    def __init__(j, v, g, s0, s1, s2): j.v, j.g, j.s0, j.s1, j.s2 = v, g, s0, s1, s2
    def __mul__(a, b): return Jet(a.v*b.v, [ga*b.v + a.v*gb for ga, gb in zip(a.g, b.g)], a.s0*b.s0, a.s1*b.s0 + a.s0*b.s1, a.s2*b.s0 + 2*a.s1*b.s1 + a.s0*b.s2)
    def __add__(a, b): return Jet(a.v + b.v, [x_ + y_ for x_, y_ in zip(a.g, b.g)], a.s0 + b.s0, a.s1 + b.s1, a.s2 + b.s2)
    def top(j, r, rm, d0=0.0): return np.abs(j.v - d0) + sum(np.abs(g_)*h for g_, h in zip(j.g, r)) + 0.5*j.s2*rm*rm
def csup3(K): t = np.linspace(0, K, 2001); return float(np.abs((2*f[1:]*k3**3*np.sin(k3*t[:, None])).sum(-1)).max() + (K/2000)*(2*np.abs(f[1:]) @ k3**4.0)/2)
MB = 3
def sups(K):
    cs = [csup(K, 0), csup(K, 1), csup(K, 2), csup3(K)]
    return cs, {m: [bsup(2*np.pi*m - K, 2*np.pi*m + K, d) for d in range(4)] for m in range(-MB, MB + 1)}
def boxes(K, al, r, S):
    """per box: upper bounds (ub) and centre values (lb) of the two column norms; aliases |m| <= MB."""
    cs, bs = S; X, Y = K*np.cos(al), K*np.sin(al); O = 0*X
    cqq = [cq(X), cq(X, 1), (-(2*f[1:]*k3**2*np.cos(k3*X[..., None]))).sum(-1), None]; cqy = [cq(Y), cq(Y, 1), (-(2*f[1:]*k3**2*np.cos(k3*Y[..., None]))).sum(-1)]
    cX = Jet(cqq[0], [cqq[1], O, O], cs[0], cs[1], cs[2]); eX = Jet(cqq[1], [cqq[2], O, O], cs[1], cs[2], cs[3])
    cY = Jet(cqy[0], [O, cqy[1], O], cs[0], cs[1], cs[2]); eY = Jet(cqy[1], [O, cqy[2], O], cs[1], cs[2], cs[3])
    nx = Jet(-np.sin(al), [O, O, -np.cos(al)], 1, 1, 1); ny = Jet(np.cos(al), [O, O, -np.sin(al)], 1, 1, 1)
    def bj(Z, m, axis):
        v = [bhat(Z + 2*np.pi*m, d) for d in range(3)]; g0 = [O, O, O]; g1 = [O, O, O]; g0[axis], g1[axis] = v[1], v[2]; s = bs[m]
        return Jet(v[0], g0, s[0], s[1], s[2]), Jet(v[1], g1, s[1], s[2], s[3])
    BX = {m: bj(X, m, 0) for m in range(-MB, MB + 1)}; BY = {m: bj(Y, m, 1) for m in range(-MB, MB + 1)}
    U = np.zeros((4,) + K.shape); C = np.zeros_like(U); rm = max(r)
    for mx in range(-MB, MB + 1):
        b, db = BX[mx]; Xm = Jet(X + 2*np.pi*mx, [O + 1, O, O], np.abs(X).max() + 2*np.pi*abs(mx), 1, 0); P1 = cX*b; dP = eX*b + cX*db
        for my in range(-MB, MB + 1):
            e, de = BY[my]; d0 = 1.0 if mx == my == 0 else 0.0; Ym = Jet(Y + 2*np.pi*my, [O, O + 1, O], np.abs(Y).max() + 2*np.pi*abs(my), 1, 0)
            Q = cY*e; a = P1*Q; da = dP*Q*nx + P1*(eY*e + cY*de)*ny; nz = Xm*nx + Ym*ny
            for i, (j, t) in enumerate(((a, d0), (nz*a, 0), (da, 0), (a + nz*da, d0))): U[i] += j.top(r, rm, t); C[i] += np.abs(j.v - t)
    two = lambda A: np.stack([np.hypot(A[0], A[1]), np.hypot(A[2], A[3])]); return two(U), two(C)
def mid_tail(K):
    """aliases MB < max|m| <= M, by their sups."""
    c0, c1 = csup(K, 0), csup(K, 1); B = {m: (bsup(2*np.pi*m - K, 2*np.pi*m + K, 0), bsup(2*np.pi*m - K, 2*np.pi*m + K, 1)) for m in ms}; tot = np.zeros(4)
    for mx in ms:
        for my in ms:
            if max(abs(mx), abs(my)) <= MB: continue
            (x0, x1), (y0, y1) = B[mx], B[my]; nz = 2*K + 2*np.pi*(abs(mx) + abs(my)); a = c0*c0*x0*y0; da = (c1*x0 + c0*x1)*c0*y0 + c0*x0*(c1*y0 + c0*y1)
            tot += [a, nz*a, da, a + nz*da]
    return np.array([np.hypot(tot[0], tot[1]), np.hypot(tot[2], tot[3])])
def upper(Klo, Khi, tol, verbose=False):
    S = sups(max(Khi, 1e-3)); nk, na = max(1, int((Khi - Klo)/0.01) + 1), 100
    K = np.repeat(Klo + (np.arange(nk) + .5)*(Khi - Klo)/nk, na); al = np.tile((np.arange(na) + .5)*(np.pi/4)/na, nk); hk, ha = (Khi - Klo)/nk/2, (np.pi/4)/na/2
    best = np.zeros(2); done = np.zeros(2)
    while True:
        r = (hk + Khi*ha, hk + Khi*ha, ha); ub = np.zeros((2, K.size)); lb = np.zeros_like(ub)
        for c in range(0, K.size, 4000): ub[:, c:c + 4000], lb[:, c:c + 4000] = boxes(K[c:c + 4000], al[c:c + 4000], r, S)
        best = np.maximum(best, lb.max(1)); bad = (ub > best[:, None] + tol).any(0); done = np.maximum(done, np.where(bad, 0, ub).max(1))
        if verbose: print("    boxes %d bad %d best %s ub %s" % (K.size, bad.sum(), np.round(best, 5), np.round(ub.max(1), 5)), flush=True)
        if not bad.any(): break
        if 2*int(bad.sum()) > 100000: done = np.maximum(done, ub.max(1)); break
        K, al = K[bad], al[bad]
        if hk > ha*max(Khi, .05): hk /= 2; K, al = np.concatenate([K - hk, K + hk]), np.concatenate([al, al])
        else: ha /= 2; K, al = np.concatenate([K, K]), np.concatenate([al - ha, al + ha])
    return done + mid_tail(Khi)
# tail of the aliases from the jumps of phi~ (C^2 piecewise quintic): |b(t)| <= sum_{k=3..5} J_k/|t|^(k+1)
J = np.zeros(6); knots = range(-3, 4); poly = []
for j in range(-3, 3):
    s = np.linspace(.05, .95, 6); poly.append(np.polynomial.polynomial.polyfit(s, pphi(j + s, 64), 5))
poly = [np.zeros(6)] + poly + [np.zeros(6)]
for i in range(7):
    for k in (3, 4, 5):
        dl = np.polynomial.polynomial.polyval(1.0 if i > 0 else 0.0, np.polynomial.polynomial.polyder(poly[i], k)); dr = np.polynomial.polynomial.polyval(0.0, np.polynomial.polynomial.polyder(poly[i + 1], k)); J[k] += abs(dr - dl)
def tail(K):
    bt = lambda t: sum(J[k]/t**(k + 1) for k in (3, 4, 5)); c0, c1 = csup(K, 0), csup(K, 1)
    dbt = lambda t: sum((J[k]*(k + 1)/t**(k + 2)) for k in (3, 4, 5)) + 3*bt(t)/t            # |b'| from x*phi~ (jumps of x phi~ add k J_{k-1})
    b0 = bsup(-K, K, 0); b1 = bsup(-K, K, 1); tot = np.zeros(4)
    big = [m for m in range(-4000, 4001) if abs(m) > M]; t = 2*np.pi*np.abs(np.array(big)) - K; T, dT = bt(t), dbt(t)
    inner = [(bsup(2*np.pi*m - K, 2*np.pi*m + K, 0), bsup(2*np.pi*m - K, 2*np.pi*m + K, 1), m) for m in ms]
    nzb = 2*K + 2*np.pi*np.abs(np.array(big))
    for y0, y1, my in inner:                                              # |mx| > M, |my| <= M (times 2 for the other side)
        nz = nzb + 2*np.pi*abs(my); a = c0*c0*T*y0; da = (c1*T + c0*dT)*c0*y0 + c0*T*(c1*y0 + c0*y1)
        tot += 2*np.array([a.sum(), (nz*a).sum(), da.sum(), (a + nz*da).sum()])
    sT, sdT, snT, sndT = T.sum(), dT.sum(), (nzb*T).sum(), (nzb*dT).sum()  # both > M
    tot += np.array([c0*c0*sT*sT, 2*c0*c0*snT*sT, 2*(c1*sT + c0*sdT)*c0*sT, c0*c0*sT*sT + 2*(snT*(c1*sT + c0*sdT)*c0 + sT*(c1*snT + c0*sndT)*c0)])
    return float(np.hypot(tot[0], tot[1])), float(np.hypot(tot[2], tot[3]))
print("jumps J3..J5 =", np.round(J[3:], 3), " tool |b(t)| t^4 / J3 at 20.5, 40.5:", " ".join("%.3f" % (abs(bhat(t))*t**4/J[3]) for t in (20.5, 40.5)))
if __name__ == "__main__":
    r_lo, r_hi = float(sys.argv[1]), float(sys.argv[2]); r = r_lo; NT = int(sys.argv[3]); J_ = range(-3, 4); tl = {}
    gam = [("p, q", 0, lambda t, d=0: t*bhat(t) if d == 0 else None, lambda lo, hi: bsup(lo, hi, 0) + max(abs(lo), abs(hi))*bsup(lo, hi, 1)),
           ("nu", 1, lambda t, d=0: bhat(t), lambda lo, hi: bsup(lo, hi, 1))]
    cache = {}; out = [0.0, 0.0]; edges = np.linspace(0, np.pi, NT + 1)
    for i in range(NT):
        lo, hi = edges[i], edges[i + 1]; th = (lo + hi)/2; half = (hi - lo)/2; t = np.array([th + 2*np.pi*j for j in J_])
        for name, col, gh, dsup in gam:
            v = np.abs(gh(t)); d = np.array([dsup(tt - half, tt + half) for tt in t])*half
            up, low = v + d, np.maximum(v - d, 0); tot = 0.0
            if i == 0 and col == 0:                                       # p, q data vanishes at theta = 0: reproduction gives |b^(2 pi j + theta)| <= theta^6 M6/720
                wt = np.array([1.0 if j == 0 else min(1.0, (2*np.pi*abs(j) + hi)*hi**5*Mk[6]/720/float(bhat(hi))) for j in J_])
            else: wt = np.minimum(up/np.sqrt((low**2).sum()), 1.0)
            for j, tt in enumerate(t):
                a, b = abs(tt - half), abs(tt + half); Klo, Khi = min(a, b)/r_hi if (tt - half)*(tt + half) > 0 else 0.0, max(a, b)/r_lo
                if wt[j] < 2e-5: tot += wt[j]*4*(Khi + 2*np.pi)**2; continue      # negligible weight: crude e(K) <= 4 (K + 2 pi)^2
                key = (round(Klo, 6), round(Khi, 6))
                if key not in cache:
                    u = upper(Klo, Khi, min(0.3, 0.0004/max(wt[j], 1e-3))); tv, td = tail(Khi); cache[key] = (u[0] + tv, u[1] + td)
                tot += wt[j]*cache[key][col]
            out[col] = max(out[col], tot)
        if i % 10 == 9 or i == NT - 1: print("  boxes %d/%d  running bound p,q %.4f  nu %.4f" % (i + 1, NT, out[0], out[1]), flush=True)
    c = float(np.hypot(*out)); print("r in [%.3f, %.3f]  certified:" % (r_lo, r_hi), end=""); print(" p,q %.4f  nu %.4f  group %.4f  two phases %.4f" % (out[0], out[1], c, 1.618034*c))

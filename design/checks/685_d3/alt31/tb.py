"""#685: upper bound of the tie part of the trial-field error, straight interface, over ALL angles, node distances and multiplier phases.

Setting (h = 1).  S = tensor CCD quintic phi~.  Trial field W = p(s) + nu(s) d (d = signed distance, d > 0 outside the phase), coefficients of W by the
7-point quasi-interpolant (symbol 1/sigma up to xi^6).  An outside node i gets the tied value; t_i(lambda) = (tied value) - (own coefficient) is a finite sum of
point values of p, nu.  p = sum a_m phi~'(s/r - m - 1/2), nu = sum b_m phi~(s/r - m), r = H_c/h.
m_i = |(phi_i, d_n phi_i)|_{L2(line)} * |t_i|_*, |t_i|_* = minimal L2 norm of a representative on J_i (splines restricted to J_i);
J_i = PAD elements before the first touched one, ceil(span/r) + 1 + 2 PAD elements in all (at least PAD after the last touched one; the choice of J_i is free).
Claim checked: sqrt(A B) <= target for every line, A = max_i sum_{|x_i-x_j|_inf < 6} sqrt(m_i m_j), B = max_i sum_{J_i meets J_j} sqrt(m_i m_j)
(then |tie error| <= 1.618 target |lambda| for the two phases).

Bounds on a box (theta half width hq, phase half width hs, d in an interval): value at the centre + first derivatives + second order remainder with
constants from Bernstein coefficients.  |t| is convex in d, so only the ends of a d-interval are needed.  For 0 < theta <= t1 the coordinate d = k + x sin(theta)
is used (the tie changes with x at a rate independent of theta).  Ties of the selection rule: all are taken, so theta in (0, pi/4] is enough.
Double precision with explicit allowances: RND * (sum of |terms| of the weights) on every functional norm, CERT on the Gram root (certified by `cert`), 1e-9 relative on sums.

usage: python 685_tie_box.py tools | python 685_tie_box.py r target h0 [procs [HR [list.json]]]   (all spacings in [r - HR, r + HR]; list.json = the boxes that passed)"""
import os, sys, time, math
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from fractions import Fraction as F
import numpy as np
PIECE = [[F(1,90),F(-1,20),F(11,120),F(-31,360),F(1,24),F(-1,120)], [F(2,9),F(-2,5),F(2,15),F(13,72),F(-1,6),F(1,24)], [F(8,15),F(0),F(-9,20),F(-1,36),F(1,4),F(-1,12)],
         [F(2,9),F(2,5),F(2,15),F(-5,36),F(-1,6),F(1,12)], [F(1,90),F(1,20),F(11,120),F(5,72),F(1,24),F(-1,24)], [F(0),F(0),F(0),F(1,360),F(0),F(1,120)]]   # phi~(x - a), a = -2..3, x in [0, 1)
KER = [F(1454,675), F(-158,225), F(311,2250), F(-44,3375)]; LAM = (1, 63, 321, 1023); PAD = 2; RND = 1e-8; CERT = 1e-6; HR = 0.; ETA = 0.; HE = 0.; MEM = 8.; RT2 = math.sqrt(2)
def dpoly(c, k):
    for _ in range(k): c = [i*c[i] for i in range(1, len(c))]
    return c
DP = [[np.array([float(x) for x in dpoly(p, k)]) for p in PIECE] for k in range(4)]                        # derivative k, piece a
def pv(k, a, x):
    c = DP[k][a]; v = np.full(np.shape(x), c[-1])
    for q in c[-2::-1]: v = v*x + q
    return v
def phi(x, k):
    x = np.asarray(x, float); e = np.floor(x).astype(int); u = x - e; v = np.zeros(x.shape)
    for a in range(6): z = e == 2 - a; v[z] = pv(k, a, u[z])
    return v
def bern(c):                                                                                                # monomial -> Bernstein coefficients on [0, 1] (rows)
    n = len(c) - 1; return np.stack([sum(math.comb(j, i)/math.comb(n, i)*c[i] for i in range(j + 1)) for j in range(n + 1)])
S_ = [max(float(np.abs(bern(DP[k][a])).max()) for a in range(6)) for k in range(4)]                          # sup |phi~^(k)|
D_ = [sum(math.comb(k, i)*S_[i]*S_[k - i] for i in range(k + 1)) for k in range(4)]                          # sup of any k-th directional derivative in 2D
CREM = math.sqrt(6*RT2)*math.hypot(D_[2] + D_[1], D_[3] + D_[2] + D_[1])
G6 = np.polynomial.legendre.leggauss(6); G11 = np.polynomial.legendre.leggauss(11); LG = {t: np.array([float(math.prod(F(t - m, k - m) for m in range(6) if m != k)) for k in range(6)]) for t in range(-3, 9)}

# ---- restricted dual norms: |T Q| = minimal L2 norm of a representative on [0, ne] (reference elements of length 1)
_G = {}; _K = {}; LIST = None
def gram(ne, de):
    if (ne, de) not in _G:
        x = (G6[0] + 1)/2; w = np.sqrt(G6[1]/2); B = np.zeros((ne*6, ne + 7))
        for e in range(ne):
            for a in range(6): B[e*6:e*6 + 6, e + a + 1] = pv(de, a, x)*w                                    # basis phi^(de)(u - j), j = e + a - 2, stored at j + 3
        _, s, V = np.linalg.svd(B, full_matrices=False); k = s > 1e-7*s[0]; assert (s[k] > 1e-4*s[0]).all(); _G[(ne, de)] = V[k].T/s[k]
    return _G[(ne, de)]
def sup(ne, de, k):                                                                                          # sup over the touched elements of |point value of the k-th derivative|_*
    if (ne, de, k) not in _K:
        Q = gram(ne, de); v = 0.
        for e in range(PAD, ne - PAD): v = max(v, np.linalg.norm(sum(np.multiply.outer(bern(DP[de + k][a]), Q[e + a + 1]) for a in range(6)), axis=1).max())
        _K[(ne, de, k)] = v
    return _K[(ne, de, k)]
_ST = {}; _AB = {}
def stencil(ox, oy):                                                                                         # node 0, patch lower-left (ox, oy): points z and weights of t_0
    if (ox, oy) not in _ST:
        K1 = np.array([float(KER[abs(j)]) for j in range(-3, 4)]); L = 12; w = np.zeros((2*L + 1,)*2); tot = np.abs(K1).sum()**2
        for a in range(6):
            for b in range(6): w[ox + a - 3 + L:ox + a + 4 + L, oy + b - 3 + L:oy + b + 4 + L] += LG[-ox][a]*LG[-oy][b]*np.outer(K1, K1); tot += abs(LG[-ox][a]*LG[-oy][b])*np.abs(K1).sum()**2
        w[L - 3:L + 4, L - 3:L + 4] -= np.outer(K1, K1); z = np.argwhere(np.abs(w) > 0); _ST[(ox, oy)] = (z - L, w[z[:, 0], z[:, 1]]); _AB[(ox, oy)] = tot
    return _ST[(ox, oy)]
def acc(ws, u, de, k, nb):                                                                                   # sum_y ws[y] d^k basis_j(u[q, y])
    e = np.floor(u).astype(int); x = u - e; ns = len(u); off = np.arange(ns)[:, None]*nb; out = np.zeros((len(ws), ns*nb))
    for a in range(6):
        f = pv(de + k, a, x); ix = (off + e + a + 1).ravel()
        for i, w in enumerate(ws): out[i] += np.bincount(ix, (f*w).ravel(), ns*nb)
    return out.reshape(len(ws), ns, nb)
nm = lambda A: np.sqrt((A*A).sum(-1))
def frame(th): c, s = math.cos(th), math.sin(th); return np.array([c, s]), np.array([-s, c])
def tnorm(o, th, hq, r, hs, d0, d1):                                                                         # upper bound of |t|_* for patch o; also the extent of J relative to the node
    n, t = frame(th); ns = int(math.ceil(r/2/hs)); hs = r/2/ns; z, w = stencil(*o); rnd = RND*_AB[tuple(o)]; zn = z @ n; s = z @ t; aw = np.abs(w); bend = (np.abs(s) + np.abs(zn)*hq)*hq*hq/2; sc = s - (s.max() + s.min())/2; hr = HR/(r - HR)     # u = (s - c)/r' + phase, |r' - r| <= HR
    cross = (np.abs(zn)*hq + bend)*hr                                                                         # (s' - s)(r/r' - 1): theta x r cross term (C 7996230458)
    rho = np.abs(zn)*hq + hs + bend + np.abs(sc)*hr + cross; rm = rho.max(); ne = int(math.ceil((s.max() - s.min() + 2*rm)/r)) + 1 + 2*PAD; u = (s - s.min() + rm)[None]/r + ((np.arange(ns) + .5)/ns)[:, None] + PAD; rt = math.sqrt(r - HR); R2 = rho**2/2; bend = bend + np.abs(sc)*HR*hr/r + cross
    Q = gram(ne, 1); T0 = acc([w], u, 1, 0, ne + 7) @ Q; T1 = acc([w, w*zn, w*sc], u, 1, 1, ne + 7) @ Q/r; k1, k2 = sup(ne, 1, 1)/r, sup(ne, 1, 2)/r**2
    P = ((nm(T0[0]) + hs*nm(T1[0]) + hq*nm(T1[1]) + HR/r*nm(T1[2]) + aw @ R2*k2 + aw @ bend*k1)/rt).max() + rnd
    Q = gram(ne, 0); T0 = acc([w, w*zn, w*s], u, 0, 0, ne + 7) @ Q; T1 = acc([w, w*zn, w*zn*zn, w*sc, w*sc*zn], u, 0, 1, ne + 7) @ Q/r; k0, k1, k2 = sup(ne, 0, 0), sup(ne, 0, 1)/r, sup(ne, 0, 2)/r**2; V = 0.
    dD = np.abs(s)*hq + np.abs(zn)*hq*hq
    for d in (d0, d1): V = max(V, ((nm(d*T0[0] + T0[1]) + hs*nm(d*T1[0] + T1[1]) + hq*(nm(d*T1[1] + T1[2]) + nm(T0[2])) + HR/r*nm(d*T1[3] + T1[4]) + aw @ ((np.abs(d + zn) + dD)*(R2*k2 + bend*k1) + (np.abs(zn) + np.abs(s)*hq)*hq*hq/2*k0 + dD*rho*k1))/rt).max() + rnd)
    return math.hypot(P, V)*(1 + CERT), s.min() - rm - (PAD + 1)*(r + HR) - ne*HR, s.max() + 2*rm + (PAD + 2)*(r + HR) + ne*HR
def cnorm(th, d, hq, hd, blk=2000):
    d = np.atleast_1d(np.asarray(d, float))
    if len(d) > blk: hd = np.broadcast_to(hd, d.shape); return np.concatenate([_cn(th, d[i:i + blk], hq, hd[i:i + blk]) for i in range(0, len(d), blk)])
    return _cn(th, d, hq, hd)
def _cn(th, d, hq, hd):                                                                                    # upper bound of |(phi_i, d_n phi_i)|_{L2(line)} for d +- hd, theta +- hq (hq = hd = 0: the value)
    n, t = frame(th); d = np.atleast_1d(np.asarray(d, float)); hd = np.broadcast_to(hd, d.shape); k = np.arange(-3, 4)
    with np.errstate(divide="ignore", invalid="ignore"): br = np.concatenate([(k[None] + d[:, None]*n[i])/t[i] for i in (0, 1)], 1)
    br = np.sort(np.clip(np.nan_to_num(br, nan=0., posinf=9., neginf=-9.), -4.5, 4.5), 1); br = np.concatenate([np.full((len(d), 1), -4.5), br, np.full((len(d), 1), 4.5)], 1); a, b = br[:, :-1, None], br[:, 1:, None]
    s = (a + b)/2 + (b - a)/2*G11[0]; W = (b - a)/2*G11[1]; dd = d[:, None, None]; X, Y = -dd*n[0] + s*t[0], -dd*n[1] + s*t[1]; fx, fy = [phi(X, j) for j in range(3)], [phi(Y, j) for j in range(3)]
    g = lambda i, j: fx[i]*fy[j]; fn = n[0]*g(1, 0) + n[1]*g(0, 1); ft = t[0]*g(1, 0) + t[1]*g(0, 1); fnn = n[0]**2*g(2, 0) + 2*n[0]*n[1]*g(1, 1) + n[1]**2*g(0, 2); fnt = n[0]*t[0]*g(2, 0) + (n[0]*t[1] + n[1]*t[0])*g(1, 1) + n[1]*t[1]*g(0, 2)
    N = lambda p, q: np.sqrt(((p*p + q*q)*W).sum((1, 2))); de = hd + 6*hq
    return N(g(0, 0), fn) + hd*N(fn, fnn) + hq*N(dd*ft + s*fn, ft - dd*fnt - s*fnn) + .5*de**2*CREM*(1 + 1e-9) + 1e-10*((hd > 0) | (hq > 0))

# ---- selection rule: patch corner condition d + al cos + be sin <= 0 (al = ox + 3, be = oy + 3), node inside iff d - 2 cos - 2 sin <= 0
dist = lambda o: 0 if -5 <= o <= 0 else (o if o > 0 else -o - 5)
PT = sorted((LAM[dist(x)]*LAM[dist(y)], dist(x) + dist(y), x, y) for x in range(-8, 4) for y in range(-8, 4) if dist(x) + dist(y) > 0)
AL = np.array([k[2] + 3 for k in PT]); BE = np.array([k[3] + 3 for k in PT]); RK = np.array([sum(q[:2] < k[:2] for q in PT) for k in PT])
def choose(sure, maybe):                                                                                     # patches that can be the choice somewhere in the box
    b = np.where(sure, RK[None], 10**6).min(1); return maybe & (RK[None] <= b[:, None]), b < 10**6
def box(a):
    th, hq, r, hs, hd = a; n, t = frame(th); N = int(math.ceil((3*(n[0] + n[1]) + 6*hq)/hd/2)); dc = (np.arange(N)*2 + 1)*hd; e = (np.abs(AL) + np.abs(BE))*hq + 1e-12 + HE; cor = ETA + AL*n[0] + BE*n[1]; use = np.zeros((N, len(PT)), bool); ok = np.zeros(N, bool)
    out = dc + ETA + HE + hd - 2*(n[0] + n[1]) + 4*hq > 0
    for i in range(0, N, 4000): V = dc[i:i + 4000, None] + cor[None]; use[i:i + 4000], ok[i:i + 4000] = choose(V + hd + e <= 0, V - hd - e <= 0)
    if not ok[out].all(): return a, None
    use &= out[:, None]; cu = cnorm(th, dc, hq, hd); v = np.zeros(N); lo, hi = 0., 0.; g = np.floor(dc/max(.1, 2*hd)).astype(int)
    for q in np.flatnonzero(use.any(0)):
        for b in np.unique(g[use[:, q]]):
            I = np.flatnonzero(use[:, q] & (g == b)); T, x, y = tnorm(PT[q][2:], th, hq, r, hs, dc[I[0]] - hd, dc[I[-1]] + hd); v[I] = np.maximum(v[I], cu[I]*T); lo, hi = min(lo, x), max(hi, y)
            if LIST is not None: LIST.append((PT[q][2:], float(dc[I[0]] - hd), float(dc[I[-1]] + hd), float(x), float(y), float((cu[I]*T).max())))
    if LIST is not None: LIST.append(("V", float(hd), v.copy()))
    L = hi - lo; H = int(L) + 7; k = np.arange(-H, H + 1); X = np.stack(np.meshgrid(k, k, indexing="ij"), -1).reshape(-1, 2); dn = X @ n; X = X[np.abs(dn) < 4.5]; dn = X @ n; st = np.abs(X @ t); e = hq*st + hq*hq*np.abs(dn)
    lv = [np.r_[v, 0, 0]]
    while 2**(len(lv) - 1) <= int((hd + e.max())/hd) + 3: w = lv[-1]; j = 2**(len(lv) - 1); lv.append(np.maximum(w, np.r_[w[j:], np.zeros(min(j, len(w)))][:len(w)]))
    A = np.zeros(N); B = np.zeros(N); rv = np.sqrt(v)
    for x, d_, s_, e_ in zip(X, dn, st, e):
        if s_ - e_ - hq*5 >= L: continue
        l = np.floor((dc + d_ - hd - e_)/(2*hd)).astype(int); h = np.floor((dc + d_ + hd + e_)/(2*hd)).astype(int); in_ = (h >= 0) & (l < N); l, h = np.clip(l, 0, N + 1), np.clip(h, 0, N + 1); j = int(math.log2(int((h - l).max()) + 1)); q = rv*np.sqrt(np.where(in_, np.maximum(lv[j][l], lv[j][np.maximum(h - 2**j + 1, l)]), 0.)); B += q
        if np.abs(x).max() < 6: A += q
    return a, (v.max(), A.max()*(1 + 1e-9), B.max()*(1 + 1e-9), L)
def axis(a, X0=14.):
    assert ETA == 0 and HE == 0                                                                               # shifted tables: box only (theta >= t1)                                                                                          # theta in (ta, tb], ta >= 0 small: d = k + x sin(theta), k = 0..4
    r, ta, tb, hs, dx = a; hq = (tb - ta)/2; th = (ta + tb)/2; ext = [0., 0.]; F_ = np.zeros(6)
    def tn(o, d0, d1, tag=None, c=None):
        T, x, y = tnorm(o, th, hq, r, hs, d0, d1); ext[0] = min(ext[0], x); ext[1] = max(ext[1], y)
        if LIST is not None: LIST.append((*tag, *o, float(d0), float(d1), float(x), float(y), float(T*c)))
        return T
    for k in range(2, 5):                                                                                     # |x| >= X0 - 0: d in (k, k + 1), the choice is fixed (al + k + 1 <= 0 is valid, al + k >= 0 is not)
        ok = AL + k + 1 <= 0; b = RK[ok].min(); hc = .025; dc = k + (np.arange(20)*2 + 1)*hc; fine = k + (np.arange(1000)*2 + 1)*5e-4; cf = np.where(fine - 5e-4 >= 3 + 3*tb + 1e-9, 0., cnorm(th, fine, hq, 5e-4)); cu = cf.reshape(20, 50).max(1); I = np.flatnonzero(cu > 0)
        for q in np.flatnonzero(ok & (RK == b)):
            for i in I: F_[k] = max(F_[k], cu[i]*tn(PT[q][2:], dc[i] - hc, dc[i] + hc, ("F", k, X0, math.inf), cu[i]))
    XM = 2*(ext[1] - ext[0] + 9) + X0 + 20; H = int(XM/dx) + 1; xs = (np.arange(2*H) + .5)*dx - H*dx; assert H*dx*tb < .5; eps = 6*tb + 1e-9; T = {}; s1, s2 = math.sin(ta), math.sin(tb); g = np.floor(xs*tb/.03).astype(int)
    for k in range(0, 5):
        val = np.where(AL[None] + k < 0, -1e9, np.where(AL[None] + k > 0, 1e9, xs[:, None] + BE[None])); use, ok = choose(val + dx/2 + eps <= 0, val - dx/2 - eps <= 0); assert ok.all(); use &= (~((xs - 2 <= -dx/2 - eps) if k == 2 else np.full(len(xs), k < 2)))[:, None]
        l, h = k + np.minimum((xs - dx/2)*s1, (xs - dx/2)*s2), k + np.maximum((xs + dx/2)*s1, (xs + dx/2)*s2); cu = cnorm(th, np.maximum((l + h)/2, 0), hq, (h - l)/2); v = np.zeros(len(xs))
        for q in np.flatnonzero(use.any(0)):
            for b in np.unique(g[use[:, q]]): I = use[:, q] & (g == b); J_ = np.flatnonzero(I); v[I] = np.maximum(v[I], cu[I]*tn(PT[q][2:], max(l[I].min(), 0.), max(h[I].max(), 0.), ("W", k, float(xs[J_[0]] - dx/2), float(xs[J_[-1]] + dx/2)), float(cu[I].max())))
        T[k] = v
        if LIST is not None: LIST.append(("VX", k, float(xs[0] - dx/2), float(dx), v.copy()))
    L = ext[1] - ext[0]; nb = int(L) + 8; assert H*dx > 2*(nb + 1) + X0; far = {k: max(F_[k], F_[k - 1] if k else 0., T[k][np.abs(xs) >= X0].max()) for k in range(5)}; I = np.flatnonzero(np.abs(xs) <= H*dx - nb - 1); mA = mB = 0.
    ws = int(math.ceil(2.5*tb/dx)) + 1; W = {k: np.max([np.r_[np.zeros(max(j, 0)), w, np.zeros(max(-j, 0))][max(-j, 0):max(-j, 0) + len(w)] for j in range(-ws, ws + 1)], 0) for k, w in T.items()}
    for k in range(5):
        A = np.zeros(len(I)); B = np.zeros(len(I)); fa = fb = 0.
        for c in range(5):
            fa += 11*math.sqrt(far[k]*far[c]); fb += (2*nb + 1)*math.sqrt(far[k]*far[c])
            for b in range(-nb, nb + 1):
                q = np.sqrt(T[k][I]*W[c][I + int(round(b/dx))]); B += q
                if abs(b) < 6: A += q
        mA, mB = max(mA, A.max(), fa), max(mB, B.max(), fb)
    return a, (max(v.max() for v in T.values()), mA, mB, L)
def exact(th, d, sg, r):                                                                                      # one node: (m, ends of J relative to the node) at one configuration; the largest over the tied choices
    n, t = frame(th)
    if d - 2*(n[0] + n[1]) <= 0 or d >= 3*(n[0] + n[1]): return 0., 0., 0.
    ok = d + AL*n[0] + BE*n[1] <= 0; best = RK[ok].min(); c = float(cnorm(th, d, 0., 0.)[0]); out = (0., 0., 0.)
    for q in np.flatnonzero(ok & (RK == best)):
        z, w = stencil(*PT[q][2:]); s = z @ t; T = 0.; lo, hi = 1e9, -1e9
        for de, g, sh in ((0, w*(d + z @ n), 0.), (1, w, .5)):
            e = math.floor((s.min() - sg)/r - sh) + sh - PAD; u = (s - sg)/r - e; ne = int(math.ceil((s.max() - s.min() + 1e-6)/r)) + 1 + 2*PAD; assert u.max() <= ne - PAD; T += ((acc([g], u[None], de, 0, ne + 7)[0] @ gram(ne, de))**2).sum()/r; lo, hi = min(lo, sg + e*r), max(hi, sg + (e + ne)*r)
        if c*math.sqrt(T) > out[0]: out = (c*math.sqrt(T), lo, hi)
    return out
def rows(th, d0, sg, r):                                                                                      # direct A, B sums of the node at distance d0 (all other nodes of the same line)
    n, t = frame(th); k = np.arange(-45, 46); X = np.stack(np.meshgrid(k, k, indexing="ij"), -1).reshape(-1, 2); d = d0 + X @ n; z = (d > 0) & (d < 4.3); X, d = X[z], d[z]; s = X @ t; m0, a0, b0 = exact(th, d0, sg, r); A = B = 0.
    if m0 == 0: return 0., 0., 0.
    for x, dj, sj in zip(X, d, s):
        m, a, b = exact(th, dj, (sg - sj) % r, r)
        if m == 0: continue
        q = math.sqrt(m*m0); A += q*(np.abs(x).max() < 6); B += q*(min(b0, b + sj) > max(a0, a + sj))
    return m0, A, B
def _chk(a):
    global HR
    f, arg, HR = a; rng = np.random.default_rng(int(1e6*(arg[0] + arg[1]))); o = f(arg)[1]; best = np.zeros(3)
    if o is None: return a[:2], (9., 9., 9.), best
    for _ in range(40):
        if f is box: th = arg[0] + rng.uniform(-1, 1)*arg[1]; d = rng.uniform(1.95, 2.6); r = arg[2] + rng.uniform(-1, 1)*HR
        else: th = rng.uniform(max(arg[1], 1e-6), arg[2]); d = 2 + rng.uniform(1.9, 14)*th; r = arg[0] + rng.uniform(-1, 1)*HR
        best = np.maximum(best, rows(th, d, rng.uniform(0, r), r))
    return a[:2], o[:3], best
def tools(np_=16):
    import multiprocessing as mp
    print("phi~(0,1,2)", phi(np.array([0., 1., 2.]), 0), "partition of unity %.1e" % np.abs(sum(phi(np.array([.3]) - j, 0) for j in range(-3, 4)) - 1).max(), "C2 jumps %.1e" % max(abs(float(np.polyval(DP[k][a][::-1], 0.) - np.polyval(DP[k][a + 1][::-1], 1.))) for k in range(3) for a in range(5)))
    n, t = frame(.37); e = 0.
    for _, _, ox, oy in PT: z, w = stencil(ox, oy); e = max(e, max(abs(w @ ((z @ t)**i*(.7 + z @ n)**j)) for i in range(5) for j in (0, 1))/(np.abs(w)*30.**4).sum())
    print("t vanishes on s^i d^j (i <= 4, j <= 1), relative: %.1e" % e, "| sup |phi~^(k)|", np.round(S_, 4), "| CREM %.2f" % CREM)
    J = [(box, (th, 5e-4, r, 2.5e-3, 1e-3)) for r in (3., 2.4) for th in (.0045, .02, .0463, .1, .3, .6, .7845)] + [(axis, (r, x, y, 2e-3, .02)) for r in (3., 2.4) for x, y in ((0, 1.5e-4), (6e-4, 7e-4))]; J = [j + (0.,) for j in J] + [(box, (th, 5e-4, 2.35, 2.5e-3, 1e-3), .01) for th in (.0463, .1, .3)] + [(axis, (2.35, 6e-4, 7e-4, 2e-3, .02), .01)]; bad = 0
    with mp.Pool(np_) as p:
        for (f, a), o, b in p.imap(_chk, J, chunksize=1): bad += int((b > np.array(o)).sum()); print("  %-4s r %.1f theta %.4f  bound m, A, B" % (f.__name__, a[2] if f is box else a[0], a[0] if f is box else a[1]), np.round(np.array(o, float), 4), " direct (40 random lines)", np.round(b, 4))
    print("violations (direct > bound):", bad)
def run(r, tg, h0, np_, hr=0., out=None):
    global HR; HR = hr
    import multiprocessing as mp, json, resource; cap = int(MEM*2**30/np_); resource.setrlimit(resource.RLIMIT_AS, (cap + 2**30, cap + 2**30))      # total memory cap MEM GB: a worker fails (and the run stops) instead of starving other jobs
    t0 = time.time(); t1 = 2e-3; ed = [0., 1.5e-4]
    while ed[-1] < t1: ed.append(min(ed[-1]*1.2, t1))
    n = int(math.ceil((math.pi/4 - t1)/2/h0)); h = (math.pi/4 - t1)/2/n
    J = [(axis, (r, a, b, 2e-3, .02)) for a, b in zip(ed, ed[1:])] + [(box, (t1 + (2*i + 1)*h, h, r, 5*h, 2*h)) for i in range(n)]; done = []; lev = 0
    with mp.Pool(np_) as p:
        while J and lev < 9:
            nx = []
            for (f, a), (_, o) in zip(J, p.imap(_go, J, chunksize=1)):
                v = math.inf if o is None else math.sqrt(o[1]*o[2])
                if v <= tg: done.append((f.__name__, a, v, o))
                elif f is axis: m = (a[1] + a[2])/2; nx += [(axis, (r, x, y, a[3]/1.4, a[4]/2)) for x, y in ((a[1], m), (m, a[2]))]
                else: nx += [(box, (a[0] + x*a[1]/2, a[1]/2, r, max(a[3]/2, min(a[3], 1.25e-3)), a[4]/2)) for x in (-1, 1)]
            print("level", lev, "boxes", len(J), "done", len(done), "split", len(nx)//2, "largest sqrt(AB) %.4f m %.4f L %.0f  %.0f s" % (max(x[2] for x in done), max(x[3][0] for x in done), max(x[3][3] for x in done), time.time() - t0), "split at", sorted(set((x[0].__name__, round(x[1][0] if x[0] is box else x[1][1], 5)) for x in nx))[:12] if len(nx) < 40 else "", flush=True); J = nx; lev += 1
    cov = sum((x[1][2] - x[1][1]) if x[0] == "axis" else 2*x[1][1] for x in done)/(math.pi/4); print("r", r, "+-", HR, "target", tg, "covered part of (0, pi/4]: %.10f" % cov, "left", len(J), "PASS" if not J and abs(cov - 1) < 1e-9 else "NOT COVERED")
    if out: json.dump(dict(r=r, HR=HR, target=tg, axis_order="r, ta, tb, hs, dx", box_order="theta, hq, r, hs, hd", boxes=[(x[0],) + tuple(float(y) for y in x[1]) + (float(x[2]),) + tuple(float(y) for y in x[3]) for x in done]), open(out, "w"))
def _up(v): return " ".join("0" if y == 0 else "%.6g" % (y*(1 + 1e-5)) for y in v)                             # printed upwards
def _lines(x):                                                                                                # all lines of one box (LIST and HR are set in the worker)
    global LIST; h = float.hex; LIST = []; out = []
    if x[0] == "box":
        box(tuple(x[1:6])); out.append(" ".join(["B", h(x[1] - x[2]), h(x[1] + x[2])] + ["%.9g" % y for y in x[6:]]))
        for l in LIST:
            if l[0] == "V": out.append("V %s %s" % (h(l[1]), _up(l[2])))
            else: out.append("P %d %d %s %s %.6f %.6f %.9g" % (*l[0], h(l[1]), h(l[2]), *l[3:]))
    else:
        axis(tuple(x[1:6])); out.append(" ".join(["X", h(x[2]), h(x[3])] + ["%.9g" % y for y in x[4:]]))
        for l in LIST:
            if l[0] == "VX": out.append("VX %d %s %s %s" % (l[1], h(l[2]), h(l[3]), _up(l[4])))
            else: out.append("PX %s %d %s %s %d %d %s %s %.6f %.6f %.9g" % (l[0], l[1], h(l[2]), h(l[3]), l[4], l[5], h(l[6]), h(l[7]), *l[8:]))
    LIST = None; return out
def _init(hr):
    global HR; HR = hr
def listing(src, out, np_=8):                                                                                 # one gzip text file for independent checkers
    import json, gzip, resource, multiprocessing as mp; q = json.load(open(src)); cap = int(MEM*2**30/np_) + 2**30; resource.setrlimit(resource.RLIMIT_AS, (cap, cap)); n = 0
    with gzip.open(out, "wt", compresslevel=4) as f, mp.Pool(np_, _init, (q["HR"],)) as p:
        print("# phase: x.n - off <= 0, d = x.n - off > 0 outside; knots of nu at s = sigma + r Z, of p at sigma + r (Z + 1/2); every box covers all sigma in [0, r)\n# r %s +- %s target %s; J = [a, b] relative to the node along the line (covers p and nu)\n# B theta_lo theta_hi sqrtAB m A B L | V hd v_0 v_1 ... : upper bound of m_i for d in [2 i hd, 2 (i + 1) hd] (0 = inside node or no trace) | P ox oy d_lo d_hi J_a J_b m_bound (largest over the d interval)\n# X theta_lo theta_hi hs dx sqrtAB m A B L | VX k x_lo dx v_0 v_1 ... : node at d = k + x sin(theta), x in [x_lo + i dx, x_lo + (i + 1) dx] | PX W k x_lo x_hi ox oy d_lo d_hi J_a J_b m_bound | PX F k 14 inf ... : k + 14 sin(theta) <= d <= k + 1 - 14 sin(theta) (choice fixed), d-interval given" % (q["r"], q["HR"], q["target"]), file=f)
        import hashlib; print("# FORMULA v9: bound terms 1-10 of ccd-two-phase#685 (E-1 table), incl. the theta x r cross term in rho and bend (C 7996230458); script sha256 " + hashlib.sha256(open(__file__, "rb").read()).hexdigest(), file=f)
        for ls in p.imap(_lines, q["boxes"], chunksize=1): n += 1; print("\n".join(ls), file=f)
        print("# END %d of %d" % (n, len(q["boxes"])), file=f)
    print(out, "boxes", n, "of", len(q["boxes"]))
def _go(j): return j[0](j[1])
if __name__ == "__main__":
    if sys.argv[1] == "tools": tools()
    elif sys.argv[1] == "list": listing(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 8)
    else: run(float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 20, float(sys.argv[5]) if len(sys.argv) > 5 else 0., sys.argv[6] if len(sys.argv) > 6 else None)

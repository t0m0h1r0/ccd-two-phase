"""#685: independent ball-arithmetic check of the column m_bound of the listings of 685_tie_box.py (`list`), straight interface.

Every line P (boxes) and PX (boxes next to the axis) claims: for all theta in the box, all phases of the multiplier, all spacings in [r - HR, r + HR] and all d in
[d_lo, d_hi], |(phi_i, d_n phi_i)|_{L2(line)} * |t_i|_* <= m_bound for the patch (ox, oy).  Here the same upper bound (value at the centre + first derivatives + second
order remainder, formulas of 685_tie_box.py: tnorm, _cn) is evaluated with Arb balls (python-flint), without any allowance for rounding, and a line passes only if the
UPPER end of the ball is <= m_bound.  Lines V (VX), the values v_i on the cells of d (of x, node at d = k + x sin(theta)): for every line P (PX W) that covers cell i,
the same bound on that cell is <= v_i.  Nothing is imported from 685_tie_box.py.  Differences: the Gram matrix is exact (rational) and its inverse root is a ball
Cholesky factor of a nonsingular principal block (no SVD, no CERT); the phases are summed as piecewise polynomials; where a phase and a knot cannot be ordered, the hull
of the two pieces is taken; an undecided comparison counts as "does not pass".  The line's J is checked to contain the interval used here.
NOT checked: the remainder formulas themselves, cover, labels (which patches must be listed for a cell), sums A and B, the selection rule.

usage: 685_arb_check.py listing.txt [procs [k/n]]     (k/n: only the boxes with number = k mod n)      | 685_arb_check.py tools"""
import sys, math, bisect, time, hashlib, numpy as np
from fractions import Fraction as F
from math import comb
import flint
from flint import arb, arb_mat, arb_poly, fmpq, fmpq_mat, ctx
ctx.prec = 96
PIECE = [[F(1,90),F(-1,20),F(11,120),F(-31,360),F(1,24),F(-1,120)], [F(2,9),F(-2,5),F(2,15),F(13,72),F(-1,6),F(1,24)], [F(8,15),F(0),F(-9,20),F(-1,36),F(1,4),F(-1,12)],
         [F(2,9),F(2,5),F(2,15),F(-5,36),F(-1,6),F(1,12)], [F(1,90),F(1,20),F(11,120),F(5,72),F(1,24),F(-1,24)], [F(0),F(0),F(0),F(1,360),F(0),F(1,120)]]   # phi~(x - a), a = -2..3, x in [0, 1)
KER = (F(1454,675), F(-158,225), F(311,2250), F(-44,3375)); PAD = 2
A = lambda f: arb(fmpq(f.numerator, f.denominator)); ZERO = arb(0); up = lambda x: arb(x.upper()); fl = float; hull0 = lambda x: x.union(ZERO)
def dpoly(c, k):
    for _ in range(k): c = [i*c[i] for i in range(1, len(c))]
    return c
def bern(c): n = len(c) - 1; return [sum((c[i]*F(comb(j, i), comb(n, i)) for i in range(j + 1)), F(0)) for j in range(n + 1)]
DP = [[dpoly(p, k) for p in PIECE] for k in range(4)]; PC = [[[A(x) for x in p] for p in q] for q in DP]
S_ = [max(abs(x) for p in q for x in bern(p)) for q in DP]; D_ = [sum(comb(k, i)*S_[i]*S_[k - i] for i in range(k + 1)) for k in range(4)]
CREM = (6*arb(2).sqrt()).sqrt()*(A(D_[2] + D_[1])**2 + A(D_[3] + D_[2] + D_[1])**2).sqrt()
LG = {t: [math.prod((F(t - m, k - m) for m in range(6) if m != k), start=F(1)) for k in range(6)] for t in range(-3, 9)}
GL = [arb.legendre_p_root(11, i, weight=True) for i in range(11)]
COUNT = {"hull": 0}; _R, _K, _ST = {}, {}, {}
norm2 = lambda r: sum((x*x for x in r), ZERO); nrm = lambda r: norm2(r).nonnegative_part().sqrt(); dot = lambda a, b: sum((x*y for x, y in zip(a, b)), ZERO); mul = lambda a, b: [x*y for x, y in zip(a, b)]

# ---- |T|_* = minimal L2 norm of a representative on [0, ne]
def root(ne, de):                                                          # (I, W): |T|_*^2 = |T_I W|^2 for every functional T on the splines restricted to [0, ne]
    if (ne, de) not in _R:
        P = DP[de]; loc = [[sum((x*y/(i + j + 1) for i, x in enumerate(P[a]) for j, y in enumerate(P[b])), F(0)) for b in range(6)] for a in range(6)]; n = ne + 7; g = [[F(0)]*n for _ in range(n)]
        for e in range(ne):
            for a in range(6):
                for b in range(6): g[e + a + 1][e + b + 1] += loc[a][b]
        q = lambda x: fmpq(x.numerator, x.denominator); R, rk = fmpq_mat(n, n, [q(x) for r in g for x in r]).rref(); I = [next(j for j in range(n) if R[i, j] != 0) for i in range(rk)]
        G = [[q(g[i][j]) for j in I] for i in I]; L = [[ZERO]*rk for _ in range(rk)]                       # pivot columns of a symmetric G: this principal block is nonsingular
        for i in range(rk):
            for j in range(i + 1):
                s = arb(G[i][j]) - sum((L[i][k]*L[j][k] for k in range(j)), ZERO)
                if i == j: assert s > 0; L[i][i] = s.sqrt()
                else: L[i][j] = s/L[j][j]
        _R[(ne, de)] = (I, arb_mat(rk, rk, [x for r in L for x in r]).inv().transpose())                   # G_II^-1 = W W^T
    return _R[(ne, de)]
def rows(T, ne, de): I, W = root(ne, de); c = len(I); E = (arb_mat(len(T), c, [r[i] for r in T for i in I])*W).entries(); return [E[i*c:i*c + c] for i in range(len(T))]
def sup(ne, de, k):                                                        # sup over the touched elements of |k-th derivative at a point|_* (Bernstein coefficients: convex hull)
    if (ne, de, k) not in _K:
        B = [bern(DP[de + k][a]) for a in range(6)]; T = []; v = ZERO
        for e in range(PAD, ne - PAD):
            for j in range(len(B[0])):
                r = [ZERO]*(ne + 7)
                for a in range(6): r[e + a + 1] = A(B[a][j])
                T.append(r)
        for r in rows(T, ne, de): v = v.max(nrm(r))
        _K[(ne, de, k)] = up(v)
    return _K[(ne, de, k)]
def stencil(ox, oy):                                                       # node 0, patch lower-left (ox, oy): points z and exact weights of t_0
    if (ox, oy) not in _ST:
        w = {}; R = range(-3, 4)
        for a in range(6):
            for b in range(6):
                for i in R:
                    for j in R: k = (ox + a + i, oy + b + j); w[k] = w.get(k, F(0)) + LG[-ox][a]*LG[-oy][b]*KER[abs(i)]*KER[abs(j)]
        for i in R:
            for j in R: w[(i, j)] = w.get((i, j), F(0)) - KER[abs(i)]*KER[abs(j)]
        z = [k for k in w if w[k] != 0]; _ST[(ox, oy)] = (z, [A(w[k]) for k in z])
    return _ST[(ox, oy)]
def expand(kd, x):                                                         # pieces a = 0..5 of phi^(kd)(x + ph) as polynomials in ph
    n = 6 - kd; pw = [arb(1)]
    for _ in range(n - 1): pw.append(pw[-1]*x)
    return [[sum((c[l]*comb(l, k)*pw[l - k] for l in range(k, n)), ZERO) for k in range(n)] for c in PC[kd]]
def summed(ws, u0, ph, kd, nb):                                            # rows q: sum_y ws[i][y] phi^(kd)(basis j at u0[y] + ph[q]), one table per weight i
    n = 6 - kd; m = len(ws); C = [[[ZERO]*n for _ in range(nb)] for _ in range(m)]; ev = []
    for y, u in enumerate(u0):
        assert u.rad() < 1e-15; e = math.floor(fl(u)); x = u - e; E0, E1 = expand(kd, x), expand(kd, x - 1); ev.append((1 - fl(x), 1 - x, y, e, E0, E1))
        for i in range(m):
            for a in range(6):
                R = C[i][e + a + 1]; w = ws[i][y]
                for k in range(n): R[k] += w*E0[a][k]
    ev.sort(key=lambda t: t[0]); bs = [t[0] for t in ev]; pf = [fl(v) for v in ph]; out = [[] for _ in range(m)]; p = q = 0; Q = len(ph)
    while q < Q:
        while p < len(ev) and bs[p] <= pf[q]:                              # these points have passed their knot
            _, _, y, e, E0, E1 = ev[p]; p += 1
            for i in range(m):
                w = ws[i][y]
                for a in range(6):
                    R0, R1 = C[i][e + a + 1], C[i][e + a + 2]
                    for k in range(n): R0[k] -= w*E0[a][k]; R1[k] += w*E1[a][k]
        q2 = q + 1; lim = bs[p] if p < len(ev) else 9.; V = []
        while q2 < Q and pf[q2] < lim: q2 += 1
        for v in ph[q:q2]:
            t = arb(1)
            for k in range(n): V.append(t); t = t*v
        X = arb_mat(q2 - q, n, V)
        for i in range(m): E = (X*arb_mat(nb, n, [v for r in C[i] for v in r]).transpose()).entries(); out[i] += [E[j*nb:j*nb + nb] for j in range(q2 - q)]
        q = q2
    for q in range(Q):                                                     # knot and phase not ordered by the balls: hull of the two pieces
        for l in range(bisect.bisect_left(bs, pf[q] - 1e-12), bisect.bisect_right(bs, pf[q] + 1e-12)):
            passed = bs[l] <= pf[q]; d = ev[l][1] - ph[q]; _, _, y, e, E0, E1 = ev[l]
            if (passed and d < 0) or (not passed and d > 0): continue
            COUNT["hull"] += 1; val = lambda c: sum((c[k]*ph[q]**k for k in range(n)), ZERO); s = 1 if passed else -1        # the sum holds E1 (passed) or E0; the other one is allowed too
            for i in range(m):
                for b in range(7): out[i][q][e + b + 1] += hull0(s*ws[i][y]*((val(E0[b]) if b < 6 else ZERO) - (val(E1[b - 1]) if b else ZERO)))        # per basis function: the pieces agree at the knot
    return out
class Tie:                                                                 # everything of |t|_* that does not depend on d
    def __init__(s, o, th, hq, r, HR, hs):
        ns = int(math.ceil(fl(r)/2/hs)); hs = r/2/ns; n0, n1 = th.cos(), th.sin(); z, w = stencil(*o); s.zn = [a*n0 + b*n1 for a, b in z]; sg = [b*n0 - a*n1 for a, b in z]; s.az = [abs(x) for x in s.zn]; s.asg = [abs(x) for x in sg]; hi = lo = sg[0]; rm = ZERO
        for x in sg: hi = hi.max(x); lo = lo.min(x)
        sc = [x - (hi + lo)/2 for x in sg]; hr = HR/(r - HR); bend = [(a + b*hq)*hq*hq/2 for a, b in zip(s.asg, s.az)]; cr = [(a*hq + b)*hr for a, b in zip(s.az, bend)]; s.rho = [a*hq + hs + b + abs(c)*hr + e for a, b, c, e in zip(s.az, bend, sc, cr)]       # cr: angle x spacing (C 7996230458)
        for x in s.rho: rm = rm.max(x)
        rm = up(rm); ne = int(math.ceil(fl(((hi - lo + 2*rm)/r).upper()) + 1e-12)) + 1 + 2*PAD; nb = ne + 7; ph = [arb(fmpq(2*q + 1, 2*ns)) for q in range(ns)]; u0 = [(x - lo + rm)/r + PAD for x in sg]; s.hq = hq
        s.J = (lo - rm - (PAD + 1)*(r + HR) - ne*HR, hi + 2*rm + (PAD + 2)*(r + HR) + ne*HR); s.rt = (r - HR).sqrt(); s.R2 = [x*x/2 for x in s.rho]; s.bend = [b + abs(c)*HR*hr/r + e for b, c, e in zip(bend, sc, cr)]; s.aw = [abs(x) for x in w]; wz = mul(w, s.zn); wc = mul(w, sc)
        T0 = rows(summed([w], u0, ph, 1, nb)[0], ne, 1); T1 = [rows(t, ne, 1) for t in summed([w, wz, wc], u0, ph, 2, nb)]; c = dot(s.aw, s.R2)*sup(ne, 1, 2)/r**2 + dot(s.aw, s.bend)*sup(ne, 1, 1)/r; s.P = ZERO
        for q in range(ns): s.P = s.P.max((nrm(T0[q]) + (hs*nrm(T1[0][q]) + hq*nrm(T1[1][q]) + HR/r*nrm(T1[2][q]))/r + c)/s.rt)
        a, b, g = [rows(t, ne, 0) for t in summed([w, wz, mul(w, sg)], u0, ph, 0, nb)]; T = [rows(t, ne, 0) for t in summed([w, wz, mul(wz, s.zn), wc, mul(wc, s.zn)], u0, ph, 1, nb)]
        f = lambda x, y: (norm2(x), 2*dot(x, y), norm2(y)); s.q = [(f(a[q], b[q]), f(T[0][q], T[1][q]), f(T[1][q], T[2][q]), f(T[3][q], T[4][q]), hq*nrm(g[q])) for q in range(ns)]                 # |d x + y|^2 as a quadratic in d
        s.f = (hs/r, hq/r, HR/r/r); s.k = (sup(ne, 0, 0), sup(ne, 0, 1)/r, sup(ne, 0, 2)/r**2); s.dD = [a*hq + b*hq*hq for a, b in zip(s.asg, s.az)]
    def at(s, d):
        k0, k1, k2 = s.k; hq = s.hq; c = sum((s.aw[i]*((abs(d + s.zn[i]) + s.dD[i])*(s.R2[i]*k2 + s.bend[i]*k1) + (s.az[i] + s.asg[i]*hq)*hq*hq/2*k0 + s.dD[i]*s.rho[i]*k1) for i in range(len(s.aw))), ZERO); V = ZERO; g = lambda t: (d*d*t[0] + d*t[1] + t[2]).nonnegative_part().sqrt()
        for A0, A1, A2, A3, n3 in s.q: V = V.max(g(A0) + s.f[0]*g(A1) + s.f[1]*g(A2) + s.f[2]*g(A3) + n3)
        return (V + c)/s.rt
    def __call__(s, d0, d1): v = s.at(d0).max(s.at(d1)); return (s.P*s.P + v*v).nonnegative_part().sqrt()                      # |t| is convex in d

# ---- |(phi_i, d_n phi_i)|_{L2(line)}
def phi(x, j):                                                             # phi^(j) on a ball; hull of the pieces the ball may touch
    m = fl(x); assert x.rad() < 1e-13; v = None
    for e in {math.floor(m - 1e-12), math.floor(m + 1e-12)}:
        a = 2 - e; t = ZERO
        if 0 <= a < 6:
            for c in reversed(PC[j][a]): t = t*(x - e) + c
        v = t if v is None else v.union(t)
    return v
def squares(n, t, d):                                                      # the three integrals over the line at distance d: |(g, fn)|^2, |(fn, fnn)|^2, |(d ft + s fn, ft - d fnt - s fnn)|^2
    br = [arb(-4.5), arb(4.5)]; S = [ZERO]*3
    for i in (0, 1):
        for k in range(-3, 4):
            x = (k + d*n[i])/t[i]
            if abs(fl(x)) < 4.5: br.append(x)
    br.sort(key=fl)
    for a, b in zip(br, br[1:]):
        if fl(b - a) < 1e-9: S = [s + hull0(up(abs(b - a))*10**4) for s in S]; continue                      # the integrands are < 10^4 (`tools` prints the bound)
        for g, w in GL:
            s = (a + b)/2 + (b - a)/2*g; W = (b - a)/2*w; X, Y = -d*n[0] + s*t[0], -d*n[1] + s*t[1]
            if abs(fl(X)) > 3.000001 or abs(fl(Y)) > 3.000001: continue
            f = [phi(X, j) for j in range(3)]; h = [phi(Y, j) for j in range(3)]; g0, g10, g01, g20, g11, g02 = f[0]*h[0], f[1]*h[0], f[0]*h[1], f[2]*h[0], f[1]*h[1], f[0]*h[2]
            fn = n[0]*g10 + n[1]*g01; ft = t[0]*g10 + t[1]*g01; fnn = n[0]**2*g20 + 2*n[0]*n[1]*g11 + n[1]**2*g02; fnt = n[0]*t[0]*g20 + (n[0]*t[1] + n[1]*t[0])*g11 + n[1]*t[1]*g02; p = d*ft + s*fn; q = ft - d*fnt - s*fnn
            S[0] += (g0*g0 + fn*fn)*W; S[1] += (fn*fn + fnn*fnn)*W; S[2] += (p*p + q*q)*W
    return S
ctx.prec = 320; DEG = 22; CH = [((2*i + 1)*arb.pi()/(2*(DEG + 1))).cos()*arb("0.999") for i in range(DEG + 1)]; VI = arb_mat(DEG + 1, DEG + 1, [x**k for x in CH for k in range(DEG + 1)]).inv(); ctx.prec = 96          # the inverse Vandermonde matrix with narrow balls
class Trace:                                                               # upper bounds of |(phi_i, d_n phi_i)|_{L2(line)} for d in [c - w, c + w], theta +- hq
    """The integrands are polynomials of degree <= 20 in (d, s) between the grid lines, so the integrals are polynomials of degree <= 21 in d between the d at which two grid lines
    meet on the line, d = -l sin - k cos (k, l = -3..3): interpolated there at DEG + 1 points (exact up to the balls)."""
    def __init__(s, th, hq): s.th = th; s.n = (th.cos(), th.sin()); s.t = (-s.n[1], s.n[0]); s.hq = up(hq); s.k = sorted((-l*s.n[1] - k*s.n[0] for k in range(-3, 4) for l in range(-3, 4)), key=fl); s.kf = np.array([fl(x) for x in s.k]); s.P = {}; s.crem = up(CREM)
    def poly(s, i):
        if i not in s.P:
            a, b = s.k[i], s.k[i + 1]; m, h = arb(((a + b)/2).mid()), arb(((b - a)/2).mid()); ctx.prec = 160; Y = [squares(*s.nt(), m + h*x) for x in CH]; C = VI*arb_mat(DEG + 1, 3, [y for r in Y for y in r]); s.P[i] = (m, h, [arb_poly([C[k, j] for k in range(DEG + 1)]) for j in range(3)]); ctx.prec = 96
        return s.P[i]
    def nt(s): n = (s.th.cos(), s.th.sin()); return n, (-n[1], n[0])           # at the current precision: the integrals fall to 1e-17 of their size near the ends
    def __call__(s, c, w):                                                 # float arrays (c exact)
        S = np.empty((3, len(c))); i = np.searchsorted(s.kf, c) - 1; near = np.minimum(np.abs(c - s.kf[np.clip(i, 0, len(s.kf) - 1)]), np.abs(c - s.kf[np.clip(i + 1, 0, len(s.kf) - 1)])) < 1e-9; q2 = lambda x: max(float(x.upper()), 0.)*(1 + 1e-15)
        for q in range(len(c)):
            j = int(i[q]); d = arb(float(c[q]))
            if near[q] or j < 0 or j + 1 >= len(s.kf) or s.kf[j + 1] - s.kf[j] < 1e-6 or len(c) < 8: v = squares(s.n, s.t, d)
            else: m, h, P = s.poly(j); ctx.prec = 160; y = (d - m)/h; v = [p(y) for p in P]; ctx.prec = 96
            S[0, q], S[1, q], S[2, q] = q2(v[0]), q2(v[1]), q2(v[2])
        S = np.sqrt(S); hq = float(s.hq.upper())*(1 + 1e-15); de = w + 6*hq; return (S[0] + w*S[1] + hq*S[2] + de*de/2*float(s.crem.upper()))*(1 + 1e-13)

# ---- the lines of one box
fx = lambda s: arb(fmpq(*float.fromhex(s).as_integer_ratio())); fh = float.fromhex; upF = lambda x: float(x.upper())*(1 + 1e-15); EPS = 1e-13
def split(c, w, l): return (c, w) if l == 0 else split(np.concatenate([c - w/2, c + w/2]), np.concatenate([w/2 + EPS]*2), l - 1)            # halves of the cells (copies stacked)
def check(job):                                                            # -> number of lines, number of cell values, failed lines, largest bound/m_bound, refinements, hulls
    r, HR, head, lines, V = job; r, HR = A(r), A(HR); axis = head[0] == "X"; lo, hi = fx(head[1]), fx(head[2]); th = (lo + hi)/2; hq = (hi - lo)/2 + arb(1e-15); h0 = fl(hq); bad = []; mx = 0.; ref = nv = 0; memo = {}; h_0 = COUNT["hull"]; TR = Trace(th, hq)
    s1, s2, dmax = max(0., float(lo.sin().lower())*(1 - 1e-15)), upF(hi.sin()), upF(3*(lo.cos() + hi.sin())) # d > dmax: the line misses the support of phi_i
    def tie(o, l):
        if (o, l) not in memo: memo[(o, l)] = Tie(o, th, hq, r, HR, (float(head[3]) if axis else max(5*h0, 1.25e-3))/2**l)
        return memo[(o, l)]
    def trace(c, w):                                                       # each distinct cell once
        out = np.zeros(len(c)); z = np.flatnonzero(c - w <= dmax); out[z] = TR(c[z], w[z]) if len(z) else 0.; return out
    def grid(q):                                                           # cells (c, w) of the line in d, listed values on them (or None), key of the level-0 traces
        if not axis or q[1] == "F":
            a, b = (fh(q[7]), fh(q[8])) if axis else (fh(q[3]), fh(q[4])); hd = 5e-4 if axis else V[0][0] if V else 2*h0
            if not axis and V: i0, i1 = round(a/(2*hd)), round(b/(2*hd)); assert abs(i0*2*hd - a) < 1e-9 and abs(i1*2*hd - b) < 1e-9; return (2*np.arange(i0, i1) + 1)*hd, np.full(i1 - i0, hd + EPS), V[0][1][i0:i1], ("P", i0, i1)
            n = max(1, math.ceil((b - a)/2/hd - 1e-9)); w = (b - a)/2/n; return a + (2*np.arange(n) + 1)*w, np.full(n, w + EPS), None, ("F", a, b)
        k, a, b = int(q[2]), fh(q[3]), fh(q[4]); v = None
        if V: x0, dx, val = V[k]; i0, i1 = round((a - x0)/dx), round((b - x0)/dx); assert abs(x0 + i0*dx - a) < 1e-9 and abs(x0 + i1*dx - b) < 1e-9; x = x0 + np.arange(i0, i1 + 1)*dx; v = val[i0:i1]
        else: n = max(1, math.ceil((b - a)/float(head[4]) - 1e-9)); x = np.linspace(a, b, n + 1)
        return x, k, v, ("W", k, a, b)
    def dcells(g, l):                                                      # the d-interval of the nodes d = k + x sin(theta) of each x-cell (cut into 2^l), clipped at d >= 0
        x, k = g[0], g[1]
        if g[3][0] != "W": return split(g[0], g[1], l)
        xa, xb = x[:-1], x[1:]; n = 2**l; xa, xb = np.concatenate([xa + (xb - xa)*i/n for i in range(n)]), np.concatenate([xa + (xb - xa)*(i + 1)/n for i in range(n)])
        d0 = np.maximum(k + np.minimum(xa*s1, xa*s2) - EPS, 0.); d1 = np.maximum(k + np.maximum(xb*s1, xb*s2) + EPS, 0.); c = (d0 + d1)/2; return c, (d1 - d0)/2 + EPS
    for ln in lines:
        q = ln.split(); g = grid(q)
        if axis: o = (int(q[5]), int(q[6])); d0, d1 = fx(q[7]), fx(q[8]); Ja, Jb, m = q[9:12]
        else: o = (int(q[1]), int(q[2])); d0, d1 = fx(q[3]), fx(q[4]); Ja, Jb, m = q[5:8]
        c, w = dcells(g, 0); inside = True; v = g[2]
        if axis and q[1] == "W": inside = bool((c + w <= float(d1.upper()) + 1e-9).all() and (c - w >= float(d0.lower()) - 1e-9).all())
        d0, d1 = (d0 - arb(1e-9)).max(ZERO) if axis else d0, d1 + arb(1e-9) if axis else d1; lim = np.full(len(c), float(m)) if v is None else np.minimum(v, float(m)); T = upF(tie(o, 0)(d0, d1))        # |t| convex in d; the listed interval may be short of the cells by rounding
        if g[3] not in memo: memo[g[3]] = trace(c, w)
        val = T*memo[g[3]]*(1 + 1e-15); out = np.flatnonzero(val > lim); nv += len(c) if v is not None else 0
        if len(out) == 0: mx = max(mx, float((val/np.where(lim > 0, lim, 1.)).max()))
        for l in (1, 2):
            if len(out) == 0: break
            ref += len(out); n = len(c); cc, ww = dcells(g, l); pick = np.concatenate([out + n*i for i in range(2**l)]); val = (upF(tie(o, l)(d0, d1))*trace(cc[pick], ww[pick])*(1 + 1e-15)).reshape(2**l, -1).max(0); out = out[val > lim[out]]
        inside &= bool(tie(o, 0).J[0] >= A(F(Ja)) - arb(1e-6)) and bool(tie(o, 0).J[1] <= A(F(Jb)) + arb(1e-6))                 # J is printed with 6 digits
        if len(out) or not inside: bad.append((ln.strip(), len(out), "" if inside else " J or d-interval"))
    return len(lines), nv, bad, mx, ref, COUNT["hull"] - h_0
def read(path):                                                            # boxes with their lines, one after the other
    r = HR = cur = None
    for ln in open(path):
        if ln.startswith("# r "): w = ln.split(); r, HR = F(w[2]), F(w[4])
        elif ln[0] in "BX":
            if cur: yield cur
            cur = (r, HR, ln.split(), [], {})
        elif ln[0] == "P": cur[3].append(ln)
        elif ln[:2] == "VX": q = ln.split(None, 4); cur[4][int(q[1])] = (fh(q[2]), fh(q[3]), np.array(q[4].split(), float))
        elif ln[0] == "V": q = ln.split(None, 2); cur[4][0] = (fh(q[1]), np.array(q[2].split(), float))
    yield cur
def tools():
    print("flint", flint.__version__, "prec", ctx.prec, "| CREM %.6f" % fl(CREM), "| D_", [round(float(x), 4) for x in D_], "| integrands < %.0f" % max(float(D_[0]**2 + 2*D_[1]**2), float((9*D_[1])**2 + (D_[1] + 9*D_[2])**2)))
    x = arb("0.3"); print("partition of unity contains 1:", sum((phi(x - j, 0) for j in range(-3, 4)), ZERO).contains(1), "| phi~'(1) at the knot (hull) contains -2/5:", phi(arb(1), 1).contains(A(F(-2, 5))))
    th = arb("0.37"); n = (th.cos(), th.sin()); ok = True
    for o in ((-6, -5), (1, -7), (3, -8)): z, w = stencil(*o); ok &= all(sum((w[i]*(b*n[0] - a*n[1])**p*(a*n[0] + b*n[1] + arb("0.7"))**q for i, (a, b) in enumerate(z)), ZERO).contains(0) for p in range(5) for q in (0, 1))
    nod = [F(8,15), F(2,9), F(1,90)]; cv = {}
    for i in range(-3, 4):
        for j in range(-2, 3): cv[i + j] = cv.get(i + j, F(0)) + KER[abs(i)]*nod[abs(j)]
    print("kernel * nodal values = delta up to degree 7:", all(sum(c*k**p for k, c in cv.items()) == (p == 0) for p in range(8)))
    print("t vanishes on s^i d^j (i <= 4, j <= 1):", ok)
    for ne, de in ((8, 0), (8, 1), (14, 1)):
        I, W = root(ne, de); f = [ZERO]*(ne + 7); f[4] = arb(1); e = A(sum((x*y/(i + j + 1) for a in range(6) if 0 <= 3 - a < ne for i, x in enumerate(DP[de][a]) for j, y in enumerate(DP[de][a])), F(0)))
        print("Gram ne %d de %d rank %d of %d, largest radius of the root %.1e" % (ne, de, len(I), ne + 5, max(fl(x.rad()) for x in W.entries())), "| |<., basis 4>|_* = |basis 4|:", (norm2(rows([[A(sum((x*y/(i + j + 1) for a in range(6) for b in range(6) if 3 - a == J - 1 - b and 0 <= 3 - a < ne for i, x in enumerate(DP[de][a]) for j, y in enumerate(DP[de][b])), F(0))) for J in range(ne + 7)]], ne, de)[0]) - e).contains(0))
    ph = [arb(fmpq(2*q + 1, 20)) for q in range(10)]; u = [arb("2.45") + arb(0, 1e-20), arb("2.31")]; a = summed([[arb(1), arb(-2)]], u, ph, 1, 12)[0]; bad = sum(not a[q][j].overlaps(phi(u[0] + ph[q] - (j - 3), 1) - 2*phi(u[1] + ph[q] - (j - 3), 1)) for q in range(10) for j in range(12))
    th = arb("0.0463"); TR = Trace(th, arb(1e-4)); c = np.random.default_rng(0).uniform(0, 3.1, 60); w = np.full(60, 2e-4); a1 = TR(c, w); a2 = np.concatenate([TR(c[i:i + 1], w[i:i + 1]) for i in range(60)]); print("trace: interpolated / direct - 1: %.1e .. %.1e" % ((a1/a2 - 1).min(), (a1/a2 - 1).max()))
    print("piecewise sums = direct sums:", bad == 0, "| hulls taken (a knot on a phase, expected 1):", COUNT["hull"], "| largest radius %.1e" % max(fl(x.rad()) for t in a for x in t))
    T = [Tie((-6, -4), arb("0.0462653"), h, arb(3), ZERO, 3e-4)(arb(3), arb(3)) for h in (ZERO, arb(1e-9))]; print("|t| with every phase grid on a knot (hq = 0) and off it (hq = 1e-9): %.8f %.8f" % tuple(map(fl, T)), "| hulls", COUNT["hull"])
def main():
    if sys.argv[1] == "tools": return tools()
    import multiprocessing as mp; path = sys.argv[1]; t0 = time.time(); np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 8; k, n = map(int, sys.argv[3].split("/")) if len(sys.argv) > 3 else (0, 1); sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest(); tot = cells = nb = ref = hu = empty = nov = i = 0; mx = 0.
    print("listing", sha(path), "| script", sha(__file__), "| python-flint", flint.__version__, "prec", ctx.prec, "|", *[l.strip() for l in open(path) if l[:4] in ("# r ", "# EN", "# FO")], flush=True); sem = mp.Semaphore(3*np_)
    def own():                                                             # a few boxes in flight: the V lines are long
        for j, b in enumerate(read(path)):
            if j % n == k: sem.acquire(); yield b
    kinds = {"B": 0, "X": 0}
    with mp.Pool(np_, maxtasksperchild=8) as p:
        for i, (kind, has, (l, c, bad, m, rf, h)) in enumerate(p.imap_unordered(_go, own(), chunksize=1), 1):
            sem.release(); kinds[kind] += 1; tot += l; cells += c; nb += len(bad); ref += rf; hu += h; mx = max(mx, m); empty += l == 0; nov += not has
            for b in bad: print("DOES NOT PASS", b[0], "| cells above the listed value %d%s" % b[1:], flush=True)
            if i % 100 == 0: print("  %d boxes, %d lines, %d cell values, not passed %d, %.0f s" % (i, tot, cells, nb, time.time() - t0), flush=True)
    print("boxes B %d X %d (without V lines %d), lines %d, cell values compared %d, lines not passed %d, boxes without lines %d, largest bound/listed %.9f, refined cells %d, hulls %d, %.0f s:" % (kinds["B"], kinds["X"], nov, tot, cells, nb, empty, mx, ref, hu, time.time() - t0), "PASS" if nb == 0 and empty == 0 and tot else "FAIL")
def _go(job): return job[2][0], bool(job[4]), check(job)
if __name__ == "__main__": main()

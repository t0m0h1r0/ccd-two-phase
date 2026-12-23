"""#685 (user's assignment #145 7997600225, G): rigorous upper bound of the interpolation part eps_I of the trial-field error; straight interface, a = infinity
(chi = 1 near the line), 7-point quasi-interpolant; ALL angles, ALL phases, ALL splines of the multiplier space, every spacing r in [r_lo, r_hi].

Line: direction t = (cos al, sin al), normal n = (-sin al, cos al), h = 1.  Data p + nu d with |lambda|^2 = |p|^2 + |nu|^2.  b = Fourier transform of phi~,
c = symbol of the kernel, f_k(x) = c(x) b(x + 2 pi k).  The wave exp(iKs) in p or nu gives on the line (value, normal derivative) minus the data
  sum over m in Z^2 of A_m(K) exp(i (K + 2 pi m.t) s) (times a phase),   a_m = f_mx(K tx) f_my(K ty),   D_m = nx f'_mx(K tx) f_my(K ty) + ny f_mx(K tx) f'_my(K ty),
  A_m = (a_m - delta, 2 pi (m.n) a_m) for p,     A_m = (D_m, a_m - delta + 2 pi (m.n) D_m) for nu          (delta = 1 for m = 0; t.n = 0).
A spline is for each Bloch angle th in [0, pi] a combination sum_j g(th_j) exp(i th_j s/r), th_j = th + 2 pi j, g = b (nu) or th b (p); w_j = |g(th_j)|/(sum |g|^2)^(1/2).
For ONE m the map is a Fourier multiplier followed by a modulation and the waves of different j are orthogonal.  So the triangle inequality is used over m only:
  |E on p (nu)| <= e := sup_al sum_m sup_(th, r) (sum_j w_j^2 |A_m(th_j/r)|^2)^(1/2),      eps_I <= (e_p^2 + e_nu^2)^(1/2).
(A sup over K of sum_m |A_m(K)| alone would not bound the operator: different K can feed the same output wave.)
For a group of m (parts 2 and 3) the same is done for each of the two output components: |E_group| <= ((sum_m sup |A_m^1|)^2 + (sum_m sup |A_m^2|)^2)^(1/2).
Parts: (1) |j| <= NJ, |m|_inf <= NM: boxes in th and al; (2) |j| <= NJ, |m|_inf > NM and (3) |j| > NJ: one-variable sums and the jumps of the derivatives of phi~.
One-variable functions: Arb (python-flint) with exact rational phi~ and kernel.  The rest: sums, products, square roots of non-negative upper bounds in double
precision (no cancellation), inflated by INFL (relative rounding < 1e-12 for the < 1e4 operations in a chain).
usage: python 685_interp_arb.py r_lo r_hi [n_theta n_alpha]   |   python 685_interp_arb.py tools"""
import sys, math, numpy as np
from fractions import Fraction as F
from math import comb, factorial
import flint
from flint import arb, fmpq, ctx
ctx.prec = 128
PIECE = [[F(1,90),F(-1,20),F(11,120),F(-31,360),F(1,24),F(-1,120)], [F(2,9),F(-2,5),F(2,15),F(13,72),F(-1,6),F(1,24)], [F(8,15),F(0),F(-9,20),F(-1,36),F(1,4),F(-1,12)],
         [F(2,9),F(2,5),F(2,15),F(-5,36),F(-1,6),F(1,12)], [F(1,90),F(1,20),F(11,120),F(5,72),F(1,24),F(-1,24)], [F(0),F(0),F(0),F(1,360),F(0),F(1,120)]]   # phi~ on [2 - a, 3 - a], a = 0..5, local variable
KER = (F(1454,675), F(-158,225), F(311,2250), F(-44,3375)); INFL = 1 + 1e-9; NJ = 8; NM = 9; H = 0.002
A = lambda q: arb(fmpq(q.numerator, q.denominator)); ZERO = arb(0); PI = arb.pi(); up = lambda x: float(abs(x).upper())*(1 + 1e-15); lo_ = lambda x: max(0., float(x.lower())*(1 - 1e-15))

# ---- b^(d)(t) = (d/dt)^d int cos(tx) phi~(x) dx; x^d phi~ is a piecewise polynomial with rational coefficients
def mulx(p, x0):
    r = [F(0)]*(len(p) + 1)
    for i, c in enumerate(p): r[i] += x0*c; r[i + 1] += c
    return r
der = lambda p: [i*c for i, c in enumerate(p)][1:]
def jumps(q):                                                              # J[k][i]: jump of the k-th derivative at the knot i - 3
    J, P = [], dict(q)
    while any(P.values()): J.append([(P[i][0] if P.get(i) else F(0)) - (sum(P[i - 1]) if P.get(i - 1) else F(0)) for i in range(-3, 4)]); P = {k: der(p) for k, p in P.items()}
    return J
Q = [{2 - a: PIECE[a] for a in range(6)}]
for _ in range(2): Q.append({x0: mulx(p, F(x0)) for x0, p in Q[-1].items()})
JMP = [jumps(q) for q in Q]; JA = [[A(sum(abs(x) for x in J)) for J in JMP[d]] for d in range(3)]; J6 = [A(sum(abs(x)*abs(i - 3)**6 for i, x in enumerate(J))/720) for J in JMP[0]]
MOM = lambda n: sum((c*F(comb(n, i))*F(x0)**(n - i)/(i + j + 1) for x0, p in Q[0].items() for i in range(n + 1) for j, c in enumerate(p)), F(0))                                    # int x^n phi~
assert all(x == 0 for d in range(3) for k in range(3) for x in JMP[d][k]), "phi~ is C^2"
assert all(sum(p[i]*F(comb(j, i), comb(5, i)) for i in range(j + 1)) >= 0 for p in PIECE for j in range(6)) and MOM(0) == 1, "phi~ >= 0 (Bernstein), integral 1"
assert all(sum(x*F(i - 3)**q for i, x in enumerate(J)) == 0 for J in JMP[0] for q in range(6)), "|sum_i J_i exp(i th i)| <= th^6 sum |J_i| i^6/720: b has zeros of order 6 at 2 pi j"
NS = 34; SER = [[(A(F((-1)**n)*MOM(2*n)/factorial(2*n - d)) if 2*n >= d else ZERO) for n in range(NS)] for d in range(3)]
def b(t, d):
    if abs(float(t)) < 6:                                                  # power series; |b^(k)| <= int |x|^k phi~ <= 3^k
        s = ZERO; t2 = t*t
        for n in range(NS - 1, (d + 1)//2 - 1, -1): s = s*t2 + SER[d][n]
        e = 2*NS - d; T = arb(abs(float(t)) + float(t.rad()) + 1e-9); return (s*t if d == 1 else s) + arb(0, ((3*T)**e*3**d/factorial(e)).upper())
    s = ZERO; cs = [(t*i).cos_sin() if hasattr(t, "cos_sin") else ((t*i).cos(), (t*i).sin()) for i in range(-3, 4)]                                                                   # int q e^{itx} = sum_k i^(k+1) t^-(k+1) sum_i J_i e^{it i}
    for k, J in enumerate(JMP[d]):
        C = sum((A(x)*cs[i][0] for i, x in enumerate(J) if x), ZERO); S = sum((A(x)*cs[i][1] for i, x in enumerate(J) if x), ZERO); s += ((-S, C), (-C, -S), (S, -C), (C, S))[k % 4][d % 2]/t**(k + 1)
    return s if d == 0 else -s
def c(x, d): s = sum((2*A(KER[k])*k**d*((k*x).cos() if d % 2 == 0 else (k*x).sin()) for k in (1, 2, 3)), ZERO); return A(KER[0]) + s if d == 0 else -s
CS = [A((KER[0] if d == 0 else F(0)) + 2*sum(F(k)**d*abs(KER[k]) for k in (1, 2, 3))) for d in range(4)]; BS = [A(MOM(0)), A(MOM(2)).sqrt(), A(MOM(2)), 3*A(MOM(2))]                   # sup |c^(d)|, sup |b^(d)|
F3 = CS[3]*BS[0] + 3*CS[2]*BS[1] + 3*CS[1]*BS[2] + CS[0]*BS[3]                                                                                                                    # sup |f'''|
btail = lambda t, d: sum((JA[d][k]/t**(k + 1) for k in range(3, len(JA[d]))), ZERO)                                                                                                # |b^(d)(s)| <= btail(t) (t/s)^4 for s >= t > 0
class Range:                                                               # maxima of the cell bounds over the cells [i h, (i + 1) h] that meet [lo, hi], lo, hi >= 0
    def __init__(s, v, h):
        s.h = h; s.l = [np.asarray(v, float)]; s.n = s.l[0].shape[-1]
        while 2**len(s.l) <= s.n: w = s.l[-1]; j = 2**(len(s.l) - 1); s.l.append(np.maximum(w[..., :-j], w[..., j:]))
    def __call__(s, lo, hi):
        lo, hi = np.atleast_1d(lo), np.atleast_1d(hi); a = np.floor(np.maximum(lo - 1e-9, 0)/s.h).astype(int); e = np.floor((hi + 1e-9)/s.h).astype(int); assert e.max() < s.n and (e >= a).all(); k = np.floor(np.log2(e - a + 1)).astype(int); out = np.empty(s.l[0].shape[:-1] + lo.shape)
        for q in np.unique(k): z = k == q; out[..., z] = np.maximum(s.l[q][..., a[z]], s.l[q][..., e[z] - 2**q + 1])
        return out
def tables(xmax):                                                          # upper bounds of |f_k - delta_k0|, |f_k|, |f'_k| on the cells, k = -NM..NM (Taylor at the cell centres)
    n = int(xmax/H) + 3; T = np.zeros((3, 2*NM + 1, n)); h = arb(fmpq(1, 1000)); HH = arb(H)
    for i in range(n):
        x = HH*i + h; c0, c1, c2 = c(x, 0), c(x, 1), c(x, 2); g = h + arb(1e-15)
        for k in range(-NM, NM + 1):
            t = x + 2*PI*k; b0, b1, b2 = b(t, 0), b(t, 1), b(t, 2); f0, f1, f2 = c0*b0, c1*b0 + c0*b1, c2*b0 + 2*c1*b1 + c0*b2; e = g*abs(f1) + g*g/2*(abs(f2) + g*F3)
            T[:, k + NM, i] = up(abs(f0 - (1 if k == 0 else 0)) + e), up(abs(f0) + e), up(abs(f1) + g*abs(f2) + g*g/2*F3)
    return Range(T, H)
def weights(nt):                                                           # upper bounds of w_j (p, nu) on the cells [i, i + 1] pi/nt, j = -NJ..NJ
    W = np.ones((2, 2*NJ + 1, nt)); h = PI/nt/2
    for i in range(nt):
        x = PI*(2*i + 1)/(2*nt); B = []; L = []
        for j in range(-NJ, NJ + 1):                                       # |b(th_j)|: Taylor at the centre, or the zero of order 6 at 2 pi j
            t = x + 2*PI*j; v = abs(b(t, 0)); e = h*abs(b(t, 1)) + h*h/2*BS[2]; u = v + e; T = abs(t) + h; m = (abs(t) - h).nonnegative_part()
            if j: q = 2*PI*abs(j) - (2*(i + 1)*h if j < 0 else 0); u = u.min((2*(i + 1)*h)**6*sum((J6[k]/q**(k + 1) for k in range(3, len(J6))), ZERO))
            B.append((u, T)); L.append(((v - e).nonnegative_part(), m))
        N = [((L[NJ][0]*L[NJ][1])**2 + (L[NJ - 1][0]*L[NJ - 1][1])**2).nonnegative_part().sqrt(), (L[NJ][0]**2 + L[NJ - 1][0]**2).nonnegative_part().sqrt()]
        for j in range(2*NJ + 1):
            W[1, j, i] = min(1., up(B[j][0]/N[1]))
            if i: W[0, j, i] = min(1., up(B[j][0]*B[j][1]/N[0]))
            elif j != NJ: J = abs(j - NJ); q = 2*PI*J - 2*h; W[0, j, i] = min(1., up((2*h)**5*sum((J6[k]/q**k for k in range(3, len(J6))), ZERO)*(1 + 2*h/q)/L[NJ][0]))              # |g(th_j)|/(th b(th))
    return W
def main(r1, r2, nt, na):
    rl, rh = float(F(r1))*(1 - 1e-15), float(F(r2))*(1 + 1e-15); d = math.pi/nt; i = np.arange(nt); lo, hi = i*d*(1 - 1e-12), (i + 1)*d*(1 + 1e-12); js = np.arange(-NJ, NJ + 1)[:, None]; W = weights(nt)
    e0, e1 = np.abs(2*math.pi*js + lo), np.abs(2*math.pi*js + hi); Kl, Kh = np.minimum(e0, e1)/rh*(1 - 1e-12), np.maximum(e0, e1)/rl*(1 + 1e-12); sg = np.where(js[:, 0] >= 0, 1, -1); T = tables(Kh.max() + .01)
    ms = np.arange(-NM, NM + 1); MX, MY = [m.ravel() for m in np.meshgrid(ms, ms, indexing="ij")]; z0 = ((MX == 0) & (MY == 0))[:, None]; best = np.zeros(2); da = math.pi/8/na
    for ia in range(na):                                                   # al in [0, pi/4]: reflections of the axes and x <-> y permute the m
        al = (2*ia + 1)*da; ca, sa = math.cos(al), math.sin(al); cl, ch, sl, sh = math.cos(al + da) - 1e-12, math.cos(al - da) + 1e-12, max(0., math.sin(al - da) - 1e-12), math.sin(al + da) + 1e-12
        X, Y = T(Kl*cl, Kh*ch), T(Kl*sl, Kh*sh); N = (2*math.pi*(np.abs(-MX*sa + MY*ca) + (np.abs(MX) + np.abs(MY))*da + 1e-12))[:, None]; S = np.zeros((2, len(MX), nt))
        for j in range(2*NJ + 1):                                          # K_j < 0: |A_m(K)| = |A_-m(|K|)|
            ix, iy = MX*sg[j] + NM, MY*sg[j] + NM; gx, fx, ex = X[:, :, j]; gy, fy, ey = Y[:, :, j]; a = fx[ix]*fy[iy]; D = sh*ex[ix]*fy[iy] + ch*fx[ix]*ey[iy]; e = np.where(z0, gx[ix] + gy[iy] + gx[ix]*gy[iy], a)
            S[0] += W[0, j]**2*(e**2 + (N*a)**2); S[1] += W[1, j]**2*(D**2 + (e + N*D)**2)
        best = np.maximum(best, np.sqrt(S.max(2)).sum(1))
        if ia % 25 == 24: print("  angles %d/%d: p %.5f nu %.5f" % (ia + 1, na, *best), flush=True)
    # one-variable sums s = (sum_k u, sum_k q u, sum_k u', sum_k q u') with u >= sup |f_k|, u' >= sup |f'_k|, q >= |2 pi k| (part 2) or |x + 2 pi k| (part 3)
    def pair(x, y): a = x[0]*y[0]; na_ = x[1]*y[0] + x[0]*y[1]; D = x[2]*y[0] + x[0]*y[2]; nD = x[3]*y[0] + x[2]*y[1] + x[1]*y[2] + x[0]*y[3]; return np.array([up((a*a + na_*na_).sqrt()), up((D*D + (a + nD)**2).sqrt())])
    ff = lambda B0, B1: (CS[0]*B0, CS[1]*B0 + CS[0]*B1)
    part2 = np.zeros(2)
    for j in range(2*NJ + 1):
        K = float(Kh[j].max()); v = T(0., K)[:, :, 0]; s = [ZERO]*4; o = [ZERO]*4
        for k in range(-NM, NM + 1): u, e, q = arb(v[1, k + NM]), arb(v[2, k + NM]), 2*PI*abs(k); s = [s[0] + u, s[1] + q*u, s[2] + e, s[3] + q*e]
        for k in range(NM + 1, 400): t = 2*PI*k - K; u, e = ff(btail(t, 0), btail(t, 1)); q = 2*PI*k; o = [o[0] + 2*u, o[1] + 2*q*u, o[2] + 2*e, o[3] + 2*q*e]
        t = 2*PI*399 - K; u, e = ff(btail(t, 0), btail(t, 1)); o = [o[0] + 2*u*t/(6*PI), o[1] + 2*u*(1 + K/t)*t*t/(4*PI), o[2] + 2*e*t/(6*PI), o[3] + 2*e*(1 + K/t)*t*t/(4*PI)]     # k >= 400: sum (t/s)^4, sum s (t/s)^4 <= integrals
        part2 += W[:, j].max(1)*2*pair(o, [x + y for x, y in zip(s, o)])  # |mx| > NM (all my) and the mirror image
    ell = float((PI/A(F(r1))).upper()); h = arb(fmpq(1, 200)); tab = np.array([[up(abs(b(arb(fmpq(2*i + 1, 200)), d)) + h*BS[d + 1]) for i in range(6000)] for d in (0, 1)]); R = Range(tab, .01); U = np.zeros(4)
    for q in range(127):                                                   # part 3: for one j and one r the K tx fill an interval of length <= ell; its left end modulo 2 pi is in [x0, x0 + 0.05]
        x0 = -math.pi - 1e-9 + .05*q; s = np.zeros(4)
        for k in range(-8, 9): u, v = x0 + 2*math.pi*k, x0 + .05 + ell + 2*math.pi*k; a, e = (0. if u*v <= 0 else min(abs(u), abs(v))), max(abs(u), abs(v)); B0, B1 = R(a, e)[:, 0]; s += np.array([B0, e*B0, B1, e*B1])
        U = np.maximum(U, s)
    t0 = 2*PI*9 - 2*PI - ell - arb(.2); s = [arb(x) for x in U]; TT = t0 + 600*PI; far_q = 3*PI + 2*ell + arb("0.3")
    for d in (0, 1):
        for i in range(300): t = t0 + 2*PI*i; s[2*d] += 2*btail(t, d); s[2*d + 1] += 2*(t + far_q)*btail(t, d)                     # |x + 2 pi k| <= t + far_q on the interval (C 7998776337)
        s[2*d] += 2*btail(TT, d)*(1 + TT/(6*PI)); s[2*d + 1] += 2*TT*btail(TT, d)*(1 + TT/(4*PI)) + 2*far_q*btail(TT, d)*(1 + TT/(6*PI))
    s = [CS[0]*s[0], CS[0]*s[1], CS[1]*s[0] + CS[0]*s[2], CS[1]*s[1] + CS[0]*s[3]]; einf = pair(s, s) + 1.         # + 1: delta
    # weights of |j| > NJ on each Bloch cell: jumps, or the zero of order 6; q <= |th_j|, (1 + 2 pi/q) q >= |th_j|
    x = [(2*i + 1)*PI/(2*nt) for i in range(nt)]; bl = np.array([lo_(abs(b(t, 0)) - PI/nt/2*BS[1]) for t in x]); hi6 = hi**6; w3 = np.zeros(2); ka = np.arange(3, len(JA[0])); ja, j6 = [np.array([up(v[k]) for k in ka]) for v in (JA[0], J6)]
    def far(q):                                                            # largest weight of p (cells i >= 1; the first cell apart) and nu for |th_j| >= q
        B = np.minimum((ja/q**(ka + 1)).sum(), hi6*(j6/q**(ka + 1)).sum()); return np.array([(B[1:]/lo[1:]/bl[1:]).max()*(q + math.pi), (B/bl).max()]), hi[0]**5*(j6/q**(ka + 1)).sum()*(q + math.pi)/bl[0]
    for j in range(NJ + 1, 3000): v, first = far((2*j - 1)*math.pi*(1 - 1e-12)); w3 += 2*np.array([max(v[0], first), v[1]])
    q = (2*2999 - 1)*math.pi*(1 - 1e-12); v, first = far(q); w3 += 2*np.array([max(v[0], first)*2*q/(4*math.pi), v[1]*q/(6*math.pi)])                                               # j >= 3000: |g(th_j)| falls at least like q^-3 (p), q^-4 (nu)
    part3 = w3*einf; tot = (best + part2 + part3)*INFL; g = math.hypot(*tot)*INFL
    print("part 1 (boxes): %.6f %.6f | part 2 (|m| > %d): %.2e %.2e | part 3 (|j| > %d): weights %.2e %.2e x norm %.0f %.0f = %.2e %.2e" % (*best, NM, *part2, NJ, *w3, *einf, *part3))
    print("r in [%s, %s]:  e_p <= %.5f   e_nu <= %.5f   eps_I <= %.5f" % (r1, r2, *(np.ceil(tot*1e5)/1e5), math.ceil(g*1e5)/1e5)); return tot, g
def tools():
    g, w = np.polynomial.legendre.leggauss(40); x = np.concatenate([a + (g + 1)/2 for a in range(-3, 3)]); ph = np.concatenate([np.polyval([float(q) for q in Q[0][a]][::-1], (g + 1)/2) for a in range(-3, 3)]); ww = np.tile(w/2, 6)
    qd = lambda t, d: float((ww*ph*x**d*[np.cos(t*x), -np.sin(t*x), -np.cos(t*x)][d]).sum()); ts = np.r_[np.linspace(.01, 5.99, 7), np.linspace(6.01, 40, 9)]; print("b, b', b'' against quadrature: %.1e" % max(abs(float(b(arb(t), d)) - qd(t, d)) for t in ts for d in range(3)), "| largest radius %.1e" % max(float(b(arb(t), d).rad()) for t in ts for d in range(3)))
    print("series = jump formula at t = 5.999, 6.001 (difference/step):", ["%.1e" % float(b(arb("6.001"), d) - b(arb("5.999"), d)) for d in range(3)], "| c b - 1 at 0.1, 0.2: %.1e %.1e" % tuple(float(c(arb(t), 0)*b(arb(t), 0) - 1) for t in (.1, .2)))
    print("tail: |b| t^4/J3 at 20.5, 40.5:", ["%.3f" % float(abs(b(arb(t), 0))/btail(arb(t), 0)) for t in (20.5, 40.5)])
    direct()
def direct():
    """the definition itself: Bloch waves of p and nu, quasi-interpolation from the nodes, mean square on a long piece of the line (value, normal derivative)."""
    rng = np.random.default_rng(1); P = {d: [np.array([float(q) for q in (Q[0][2 - a] if d == 0 else der(Q[0][2 - a]))]) for a in range(6)] for d in (0, 1)}; worst = np.zeros(2); J = np.arange(-40, 41); k7 = np.array([float(KER[abs(i)]) for i in range(-3, 4)])
    def phi(x, d): e = np.floor(x).astype(int); return sum(np.where(e == 2 - a, np.polynomial.polynomial.polyval(x - e, P[d][a]), 0.) for a in range(6))
    for _ in range(24):
        r = rng.uniform(2.356, 2.406); al = rng.uniform(0, 2*math.pi); th = rng.choice([rng.uniform(.3, math.pi), math.pi, 3.]); off = rng.uniform(-3, 3); t = np.array([math.cos(al), math.sin(al)]); n = np.array([-t[1], t[0]]); s = np.linspace(-60, 60, 1500); X = s[:, None]*t + off*n; tj = th + 2*math.pi*J
        ys = np.floor(X)[:, None, :] + np.stack(np.meshgrid(range(-2, 4), range(-2, 4), indexing="ij"), -1).reshape(-1, 2)[None]; dx = X[:, None] - ys; f = [[phi(dx[..., i], d) for d in (0, 1)] for i in (0, 1)]; v0, v1 = f[0][0]*f[1][0], n[0]*f[0][1]*f[1][0] + n[1]*f[0][0]*f[1][1]
        kk = np.stack(np.meshgrid(range(-3, 4), range(-3, 4), indexing="ij"), -1).reshape(-1, 2); kw = np.outer(k7, k7).ravel(); z = ys[:, :, None, :] + kk; S, D = z @ t, z @ n - off
        for col in (0, 1):
            g = np.array([float(b(arb(x), 0)) for x in tj])*(tj if col == 0 else 1); g = g/np.linalg.norm(g); big = np.abs(g) > 1e-9; wave = lambda q: sum(a*np.exp(1j*x/r*q) for a, x in zip(g[big], tj[big]))
            C = (wave(S)*(D if col else 1)) @ kw; u = np.array([(C*v0).sum(1), (C*v1).sum(1)]); u[col] -= wave(s); worst[col] = max(worst[col], math.sqrt((np.abs(u)**2).sum(0).mean()))
    print("direct (24 random lines, Bloch waves, r in [2.356, 2.406]): largest error of p %.4f, of nu %.4f (to be below e_p, e_nu)" % tuple(worst))
if __name__ == "__main__":
    print("python-flint", flint.__version__, "prec", ctx.prec, "NJ", NJ, "NM", NM)
    if sys.argv[1] == "tools": tools()
    else: main(sys.argv[1], sys.argv[2], *(map(int, sys.argv[3:5]) if len(sys.argv) > 4 else (200, 50)))

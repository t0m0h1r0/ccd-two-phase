"""#685 (B 8001042716, D 8001025707 rest 1): positive lower bound of the smallest singular value of "trace rows + 2 rows per break" on a 45 degree line, one phase.

Unknowns: coefficients c(q), q = (x, y), x + y = s <= -1 (free nodes); the nodes s = 0, 1 are tied along their row (quintic through the 6 nodes next to the line), the trace line
is x + y = -4 (arc length rho; one lattice step along the line = sqrt 2).  Rows A: value tested with phi~'((rho/r - off) - k - 1/2), normal derivative tested with phi~(rho/r - off - k),
all k, orthonormalised in L2(line).  Rows G: g1, g2 of D at the breaks t in S (translates by (1, -1)), each of unit length.  Claim (INFINITE line, every off, r in [r_lo, r_hi],
every S whose connected groups [gaps <= DMAX] have at most NB breaks):   sigma_min(A; G_S) >= ((1 - rho1) min(s0^2, g_S^2))^(1/2).
  s0: a = A^T lam; by Fourier along the line a(omega) = sum of C(K_j) lam_j, K_j = (th + 2 pi j)/r.  Waves with |K| < 2.2 < pi/sqrt 2 do not alias: |a_I| >= s_I |lam| from 2 x 2
      matrices on boxes in (th, r); the other waves: |a_O| <= o |lam| (triangle inequality over j).  s0 = s_I - o.
  rho1: cosine between a and the closed span of ALL translates of g1, g2 (any S): on each box sum_j C_j^*(rho0^2 I - P(omega_j)) C_j > 0, P = projection on the span of the symbols
      (saturated at omega = 0 by exact division);  rho1 = rho0 + (1 + rho0) o/s0.
  g_S: smallest eigenvalue of the Gram matrix of the rows G over all gap sequences (double precision, 1e-12 subtracted: backward error of a symmetric 2 NB matrix of norm < 4).
usage: python 685_corner45_arb.py r_lo r_hi [n_theta n_r NB]"""
import sys, math, itertools, importlib, numpy as np
from fractions import Fraction as F
I = importlib.import_module("685_interp_arb"); K0 = importlib.import_module("685_arb_check"); from flint import arb, acb, fmpq, ctx
ctx.prec = 128; A, ZERO, PI = I.A, arb(0), arb.pi(); up = lambda x: float(abs(x).upper())*(1 + 1e-15); R2 = arb(2).sqrt(); LAY = 13; NC = 20
def lag(t): return [int(math.prod((F(t - m, k - m) for m in range(6) if m != k), start=F(1))) for k in range(6)]
def quint(lo, at, vals):
    r = {}
    for k, e in enumerate(lag(at - lo)):
        for q, c in vals(lo + k).items(): r[q] = r.get(q, 0) + e*c
    return r
def comb_(*T):
    r = {}
    for s, d in T:
        for q, c in d.items(): r[q] = r.get(q, 0) + s*c
    return {q: c for q, c in r.items() if c}
row = lambda y, top, at: quint(top - 5, at, lambda x: {(x, y): 1})                                              # value at x = at of the quintic through row y, nodes top - 5 .. top
g1 = comb_((1, quint(-5, 1, lambda y: row(0, -1, 0) if y == 0 else {(0, y): 1})), (-1, row(1, -2, 0)))           # D: node n + (0, 1): column (V1) minus row (H1)
g2 = comb_((1, quint(-6, 1, lambda y: row(-1, 0, 1) if y == -1 else {(1, y): 1})), (-1, row(1, -2, 1)))          # node n + (1, 1): V2 minus H2
# ---- symbols: polynomial vectors in z = exp(-i omega), layers s = -1, -2, ...; saturation at z = 1
def vec(g): d = {}; [d.setdefault(-(a + b) - 1, {}).__setitem__(b, F(v)) for (a, b), v in g.items()]; m = min(b for _, b in g); return [[d.get(s, {}).get(m + i, F(0)) for i in range(max(b for _, b in g) - m + 1)] for s in range(LAY)]
def div1(p):                                                               # p/(z - 1), exact
    q = [F(0)]*(len(p) - 1); r = F(0)
    for i in range(len(p) - 1, 0, -1): r += p[i]; q[i - 1] = r
    assert r + p[0] == 0; return q
def saturate(U, V):
    steps = 0; one = lambda W: [sum(p) for p in W]; sh = lambda W, n: [p + [F(0)]*(n - len(p)) for p in W]
    while True:
        u, v = one(U), one(V)
        if not any(u): U = [div1(p) for p in U]; steps += 1; continue
        if not any(v): V = [div1(p) for p in V]; steps += 1; continue
        k = next(i for i, x in enumerate(u) if x); c = v[k]/u[k]
        if any(y != c*x for x, y in zip(u, v)): return U, V, steps
        n = max(len(U[0]), len(V[0])); U, V = sh(U, n), sh(V, n); V = [[y - c*x for x, y in zip(p, q)] for p, q in zip(U, V)]
def mid(W): w = [sum(p[k]**2 for p in W) for k in range(len(W[0]))]; return round(sum(k*x for k, x in enumerate(w))/sum(w))            # a power of z common to the vector does not change the span
def ev(W, om):
    W, k0 = W; z = [acb(((k - k0)*om).cos(), -((k - k0)*om).sin()) for k in range(len(W[0]))]; return [sum((A(c)*z[k] for k, c in enumerate(p) if c), acb(0)) for p in W]
def dom(W): W, k0 = W; return [[c*(k - k0) for k, c in enumerate(p)] for p in W], k0                                                    # d/d omega: factor -i left out (only norms and products of pairs with it)
def basis(U, V, dU, dV, om):
    """six layers x 2: a basis of the span on the ball om, orthonormal at its midpoint: H(om) = H(mid) + (om - mid) H'(om)"""
    m = arb(om.mid()); a, b = ev(U, m)[:6], ev(V, m)[:6]; na = ip(a, a).real.sqrt(); a = [x/na for x in a]; k = ip(a, b); b = [y - k*x for x, y in zip(a, b)]; nb = ip(b, b).real.sqrt(); b = [y/nb for y in b]
    da, db = ev(dU, om)[:6], ev(dV, om)[:6]; mi = acb(0, -1)*(om - m); da = [x/na*mi for x in da]; db = [(y/nb*mi - k/nb*x) for x, y in zip(da, db)]; return [x + y for x, y in zip(a, da)], [x + y for x, y in zip(b, db)]
# ---- transforms of the traces
NG = 24; ctx.prec = 160; GN = [arb.legendre_p_root(NG, i, weight=True) for i in range(NG)]; ctx.prec = 128; E0, E1 = lag(6), lag(7)
def cell(x, d, e): a = 2 - e; return K0.piece_(x - e, d, a) if 0 <= a < 6 else ZERO
def piece_(y, d, a):
    t = ZERO
    for c in reversed(K0.PC[d][a]): t = t*y + c
    return t
K0.piece_ = piece_; PTS = []
for j in range(-5, 1):                                                     # zeta in [j, j + 1]; v = -2 - zeta, u = zeta - 2 - s
    for x, w in GN:
        z = j + (x + 1)/2; v = [cell(-2 - z, d, -3 - j) for d in (0, 1)]; L = []
        for s in range(-9, 2):
            u = [cell(z - 2 - s, d, j - 2 - s) for d in (0, 1)]; f, g = u[0]*v[0], (u[1]*v[0] + u[0]*v[1])/R2
            for o, c in ([(-s - 1, 1)] if s < 0 else [(5 - k, (E0, E1)[s][k]) for k in range(6)]): L.append((o, f*c, g*c))
        T = [[ZERO, ZERO] for _ in range(9)]
        for o, f, g in L: T[o][0] += f; T[o][1] += g
        PTS.append((R2*z, w/2, [(o, t) for o, t in enumerate(T) if any(not (x.mid() == 0 and x.rad() == 0) for x in t)]))
Cabs = math.sqrt(sum(sum(math.sqrt(sum(float((w*t[q]*t[q]).upper()) for _, w, T in PTS[c:c + NG] for l, t in T if l == o)*(1 + 1e-12)) for c in range(0, len(PTS), NG))**2 for o in range(9) for q in (0, 1)))*2**.25*1.0001      # |C(K)|_F for every real K: int |f| <= (int f^2)^(1/2) on the unit cells (exact Gauss)
def C(K, der=0):                                                                  # 9 layers x (value, derivative); |K| <= NC = 20.  Gauss remainder < 1e-12 (Bernstein ellipse rho = 8: |exp| < 1e25, polynomials < 1e3, 8^-46 < 1e-41): added
    S = [[acb(0), acb(0)] for _ in range(9)]; f = arb(2).sqrt().sqrt()
    for x, w, T in PTS:
        e = acb((K*x).cos(), (K*x).sin())*w*f*(acb(0, 1)*x if der else 1)
        for o, (t0, t1) in T: S[o][0] += e*t0; S[o][1] += e*t1
    p = arb(0, 1e-12); return [[x + acb(p, p) for x in l] for l in S]
ip = lambda x, y: sum((a.conjugate()*b for a, b in zip(x, y)), acb(0))
def bt(t): m = arb(t.mid()); e = t - m; return I.b(m, 0) + e*I.b(m, 1) + e*e/2*arb(0, 1)*I.BS[2]                     # Taylor at the midpoint, |b''| <= BS[2]
def posdef(a, b, d): return bool(a.real > 0) and bool(a.real*d.real - (b.real*b.real + b.imag*b.imag) > 0)
def main(r1, r2, nt, nr, NB):
    U, V, steps = saturate(vec(g1), vec(g2)); assert not any(any(p) for W_ in (U, V) for p in W_[6:]); U, V = (U, mid(U)), (V, mid(V)); dU, dV = dom(U), dom(V); print("symbols of g1, g2 divided by (z - 1) %d times in all; at z = 1 independent" % steps); r1, r2 = A(F(r1)), A(F(r2)); h = PI/nt; NJ = I.NJ
    W = I.weights(nt); js = range(-NJ, NJ + 1); o = np.zeros(2*NJ + 1); sI = 9.; rho0 = F(87, 100); cut = arb("2.2"); assert cut < PI/R2 and 2*PI/r1 < 2*PI/R2; worst = 9.; s2 = arb("0.34")**2
    for ir in range(nr):
        r = (r1 + (r2 - r1)*(2*ir + 1)/(2*nr)); r = r + arb(0, ((r2 - r1)/(2*nr)).upper())
        for it in range(nt):
            th = h*(2*it + 1)/2 + arb(0, (h/2).upper()); M = {}; ins = [j for j in (0, -1) if abs(th + 2*PI*j)/r < cut and (j == 0 or th > arb("0.5"))]; assert 0 in ins            # any wave may be moved to the "other waves": near th = 0 the ratio to g_0 of p is 0/0
            g = {j: bt(th + 2*PI*j) for j in (0, -1)}; tl = sum(W[0][j + NJ][it]**2 for j in js if j not in (0, -1))*1.01 + 1e-12; tn = sum(W[1][j + NJ][it]**2 for j in js if j not in (0, -1))*1.01 + 1e-12
            for j in js:
                if j in ins: continue
                K = (th + 2*PI*j)/r; kk = abs(K); n = Cabs if not kk < NC else min(Cabs, math.sqrt(sum(up(x)**2 for l in C(K) for x in l))*(1 + 1e-12)); o[j + NJ] = max(o[j + NJ], max(W[0][j + NJ][it], W[1][j + NJ][it])*n)
            # w_0, w_-1: signed ratios to g_0; the rest of the norm is at most tl (tn) of the whole
            rp = (th - 2*PI)*g[-1]/(th*g[0]) if -1 in ins else arb(0, W[0][NJ - 1][it]*1.0001/max(1e-9, math.sqrt(max(0., 1 - W[0][NJ - 1][it]**2 - tl)))); rn = g[-1]/g[0] if -1 in ins else arb(0, W[1][NJ - 1][it]*1.0001/math.sqrt(1 - W[1][NJ - 1][it]**2 - tn))
            wp = {0: ((1 - arb(tl).union(ZERO))/(1 + rp*rp)).sqrt()}; wn = {0: ((1 - arb(tn).union(ZERO))/(1 + rn*rn)).sqrt()}; wp[-1], wn[-1] = wp[0]*rp, wn[0]*rn; T = [acb(0)]*3; D = [acb(0)]*3
            for j in ins:
                t = th + 2*PI*j; K = t/r; m_ = arb(K.mid()); c0, c1 = C(m_), C(K, 1); c = [[u + (K - m_)*v for u, v in zip(p, q)] for p, q in zip(c0, c1)]; f = acb(0, 1)*acb((t/2).cos(), -(t/2).sin())*wp[j]; x, y = [l[0]*f for l in c], [l[1]*wn[j] for l in c]; N = (ip(x, x), ip(x, y), ip(y, y)); om = R2*K; a, b_ = basis(U, V, dU, dV, om)
                aa, ab, bb = ip(a, a).real, ip(a, b_), ip(b_, b_).real; det = aa*bb - ab.real*ab.real - ab.imag*ab.imag; assert det > 0; X = [(ip(a, z[:6]), ip(b_, z[:6])) for z in (x, y)]                 # P z = [a b] Gram^-1 [a* z, b* z]
                pq = lambda p, q: (p[0].conjugate()*(bb*q[0] - ab*q[1]) + p[1].conjugate()*(aa*q[1] - ab.conjugate()*q[0]))/det; Pm = (pq(X[0], X[0]), pq(X[0], X[1]), pq(X[1], X[1])); T = [u + v for u, v in zip(T, N)]; D = [u + A(rho0)**2*v - w for u, v, w in zip(D, N, Pm)]
            assert posdef(T[0] - s2, T[1], T[2] - s2), ("s_I", float(th), float(r)); assert posdef(*D), ("rho0", float(th), float(r))
    # |j| > NJ: weights as in 685_interp_arb (part 3)
    lo, hi = [np.arange(nt)*math.pi/nt*(1 - 1e-12), (np.arange(nt) + 1)*math.pi/nt*(1 + 1e-12)]; bl = np.array([float((abs(I.b(PI*(2*i + 1)/(2*nt), 0)) - PI/nt/2*I.BS[1]).lower()) for i in range(nt)]); ka = np.arange(3, len(I.JA[0])); ja, j6 = [np.array([up(v[k]) for k in ka]) for v in (I.JA[0], I.J6)]; far = 0.
    for j in range(NJ + 1, 3001):
        q = (2*j - 1)*math.pi; B = np.minimum((ja/q**(ka + 1)).sum(), hi**6*(j6/q**(ka + 1)).sum()); w = max((B[1:]/lo[1:]/bl[1:]).max()*(q + math.pi), hi[0]**5*(j6/q**(ka + 1)).sum()*(q + math.pi)/bl[0], (B/bl).max()); far += 2*w*(1 if j <= 3000 - 1 else 1 + 2*q/(4*math.pi))
    out = (o.sum() + far*Cabs)*(1 + 1e-9); s_I = .34; s0 = s_I - out; rho1 = float(rho0) + (1 + float(rho0))*out/s0
    print("boxes %d x %d: s_I >= %.2f, rho0 = %.2f, |C| <= %.2f, other waves o <= %.2e (|j| <= %d) + %.2e" % (nt, nr, s_I, float(rho0), Cabs, o.sum(), NJ, far*Cabs)); print("=> trace rows alone: s0 >= %.4f; cosine with ALL translates of g1, g2: rho1 <= %.4f" % (s0, rho1))
    # ---- the breaks
    G = [g1, g2]; nn = [math.sqrt(sum(v*v for v in g.values())) for g in G]; B = {d: np.array([[sum(v*G[l].get((a - d, b + d), 0) for (a, b), v in G[k].items())/nn[k]/nn[l] for l in (0, 1)] for k in (0, 1)]) for d in range(0, 30)}; DM = max(d for d in B if np.abs(B[d]).max() > 0)
    print("rows G couple for gaps <= %d" % DM); fac = math.sqrt((1 - rho1)); res = []
    for m in range(1, NB + 1):
        best = 9.; arg = None; it = itertools.product(range(1, DM + 1), repeat=m - 1)
        while True:
            ch = np.zeros((1, 0), int) if m == 1 else np.array(list(itertools.islice(it, 60000)), dtype=int).reshape(-1, m - 1)
            if not len(ch): break
            pos = np.concatenate([np.zeros((len(ch), 1), int), np.cumsum(ch, 1)], 1); M_ = np.zeros((len(ch), 2*m, 2*m)); T_ = np.zeros((DM + 2, 2, 2)); T_[:DM + 1] = [B[d] for d in range(DM + 1)]
            for i in range(m):
                for k in range(i, m): b = T_[np.minimum(pos[:, k] - pos[:, i], DM + 1)]; M_[:, 2*i:2*i + 2, 2*k:2*k + 2] = b; M_[:, 2*k:2*k + 2, 2*i:2*i + 2] = b.transpose(0, 2, 1)
            e = np.linalg.eigvalsh(M_)[:, 0]; i = int(e.argmin())
            if e[i] < best: best = float(e[i]); arg = ch[i].tolist()
            if m == 1: break
        g = math.sqrt(best - 1e-12); res.append(g); print("breaks in one group %d: g >= %.6f (gaps %s)  => sigma_min(A; G) >= %.6f" % (m, g, arg, fac*min(s0, min(res))), flush=True)
if __name__ == "__main__":
    print("python-flint", I.flint.__version__); a = sys.argv; main(a[1], a[2], *(map(int, a[3:6]) if len(a) > 5 else (300, 4, 9)))

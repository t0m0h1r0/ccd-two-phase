# Amplification of the remap R (version 21, paper candidate) : the forms kou R0, otsu S0 R0, hei S0 S^m R0, and the present S0 Sm R0. No geometry in here.
# Input: cells {q: Cell}, patches {K: list of full cells}. One phase. New points = overlap points (h0). Patch weights w = 1 (the 0/1 patches of the record).
# Fields: component c of the field k on the cell q = B_c(x) @ T_c[:, k].  All quadratic forms are kept as local Gram matrices, so nothing here knows the point count.
import numpy as np
CUT = 1e-10                                   # directions of ||r|| below CUT * (largest) are read as "polynomial on the patch"
CUT2 = 1e-5                                   # the same for the records eps+, eps~ (quotients of Gram differences: below 1e-5 the round-off 1e-16/S^2 exceeds 1e-6)
def mono(x, y): return np.stack([1 + 0*x, x, y, x*x, x*y, y*y], 1)
def shift(d):                                 # mono(x + d) = mono(x) @ shift(d)
    a, b = d; S = np.eye(6); S[0, 1:] = a, b, a*a, a*b, b*b; S[1, 3], S[1, 4], S[2, 4], S[2, 5] = 2*a, b, a, 2*b; return S
sym = lambda A: (A + A.T)/2
def top(A):
    w, V = np.linalg.eigh(sym(A)); return float(w[-1]), V[:, -1]
class Cell:
    """old = (x, y, w, (B_0, B_1)), new the same, T = (T_0, T_1), c = centre. The new weights are scaled to the old mass (hypothesis (a))."""
    def __init__(s, c, old, new, T):
        s.c = np.array(c, float); s.T = T; so, sn = old[2].sum(), new[2].sum(); s.mass = so; s.fix = abs(sn/so - 1)
        s.R, s.G = {}, {}; s.pts = []
        for nm, (x, y, w, BB), f in (('o', old, 1.), ('n', new, so/sn)):
            p = mono(x - s.c[0], y - s.c[1]); assert (w > 0).all()
            for c_ in (0, 1): F = np.hstack([BB[c_], p]); A = np.sqrt(w*f)[:, None]*F; s.R[nm, c_] = np.linalg.qr(A)[1]; s.G[nm, c_] = A.T @ A
            s.pts.append(BB)
        s.k = BB[0].shape[1]; k = s.k
        s.M = s.G['n', 0][k:, k:]; s.L = [s.G['o', c_] - s.G['n', c_] for c_ in (0, 1)]          # L = matrix of ell_q on [B | p]
def null_split(A, cut=CUT):                            # A = Q S V': X = V/S on the kept part, the dropped part, the gap
    _, S, V = np.linalg.svd(np.linalg.qr(A)[1]) if A.shape[0] > A.shape[1] else np.linalg.svd(A)
    S = np.concatenate([S, np.zeros(V.shape[0] - len(S))]); kp = S > S[0]*cut; return V[kp].T/S[kp], V[~kp].T, (float(S[kp][-1]/S[0]), float(S[~kp][0]/S[0]) if (~kp).any() else 0.)
class Prob:
    def __init__(s, cells, patches, ncheck=0):
        """the last ncheck columns of T are check fields (constants); they pass through the operators but not through the sups"""
        s.C, s.P = cells, {K: list(P) for K, P in patches.items()}; s.nc = ncheck; n = next(iter(cells.values())).T[0].shape[1]; s.n = n - ncheck; n0 = s.n
        A = np.vstack([c.R['o', a][:, :c.k] @ c.T[a][:, :n0] for c in cells.values() for a in (0, 1)]); _, S, V = np.linalg.svd(np.linalg.qr(A)[1]); s.smin = float(S[-1]/S[0]); s.X0 = V.T/S
        s.T = {q: [np.hstack([c.T[a][:, :n0] @ s.X0, c.T[a][:, n0:]]) for a in (0, 1)] for q, c in cells.items()}                                     # basis orthonormal in the old norm
        s.B = {q: [c.G['n', a][c.k:, :c.k] @ s.T[q][a] for a in (0, 1)] for q, c in cells.items()}; s.Bo = {q: [c.G['o', a][c.k:, :c.k] @ s.T[q][a] for a in (0, 1)] for q, c in cells.items()}   # <p, v>
        s.U = {q: sum(t.T @ c.G['n', a][:c.k, :c.k] @ t for a, t in enumerate(s.T[q])) for q, c in cells.items()}
        s.DJ = -sum(t.T @ c.L[a][:c.k, :c.k] @ t for q, c in cells.items() for a, t in enumerate(s.T[q]))                                              # new - old of v itself
        s.K = {}; s.gap = [1., 0., 0.]
        for K in s.P: s.K[K] = s.small(K)
    def patch(s, K, P):
        S = {q: shift(s.C[q].c - s.C[K].c) for q in P}; H = sum(S[q].T @ s.C[q].M @ S[q] for q in P); Li = np.linalg.inv(np.linalg.cholesky(H)); Q = {q: S[q] @ Li.T for q in P}   # q_a on the cell q, local monomials
        Z = [sum(Q[q].T @ s.B[q][a] for q in P) for a in (0, 1)]; return Q, Z, Li.T
    def resid(s, P, Q, Z):                    # factor of ||(1 - Pi) v||^2 on the patch, fields only
        n = s.n; F, Y = [], []
        for a in (0, 1):
            for q in P: c = s.C[q]; R = c.R['n', a]; F.append(R[:, :c.k] @ s.T[q][a][:, :n] - R[:, c.k:] @ (Q[q] @ Z[a][:, :n])); Y.append(np.kron(np.eye(2)[a:a+1], R[:, c.k:] @ Q[q]))
        F, Y = np.vstack(F), np.vstack(Y); return F - Y @ (Y.T @ F)
    def small(s, K):
        P = s.P[K]; c = s.C[K]; n = s.n; k = c.k; o = {}; o['Q'], o['Z'], LK = s.patch(K, P); Z = o['Z']
        E = o['E'] = LK.T @ c.L[0][k:, k:] @ LK; o['s'] = float(np.linalg.norm(E[:, 1:])); W = o['W'] = [LK.T @ c.L[a][k:, :k] @ s.T[K][a] for a in (0, 1)]
        Ph = P if K in P else P + [K]; o['Ph'] = Ph; o['Qh'], Zh, _ = s.patch(K, Ph) if Ph is not P else (o['Q'], Z, None)
        def quot(X, N):
            if X.shape[1] == 0: return 0., 0., 0., 0.
            y = [np.vstack([s.T[K][a][:, :n] @ X, -LK @ (Z[a][:, :n] @ X)]) for a in (0, 1)]; rr = sum(y[a].T @ c.L[a] @ y[a] for a in (0, 1)); qr = np.vstack([LK.T @ c.L[a][k:] @ y[a] for a in (0, 1)])
            z = 0. if N.shape[1] == 0 else max(np.linalg.norm(c.R['n', a] @ np.vstack([s.T[K][a][:, :n] @ N, -LK @ (Z[a][:, :n] @ N)]), 2) for a in (0, 1))
            C2 = float(np.linalg.eigvalsh(sum((c.R['n', a] @ y[a]).T @ (c.R['n', a] @ y[a]) for a in (0, 1)))[-1]); return max(0., -float(np.linalg.eigvalsh(sym(rr))[0])), float(np.linalg.norm(qr, 2)), C2, float(z)
        F = s.resid(P, o['Q'], Z); o['rr'] = F.T @ F; X, N, g = null_split(F); o['m1'], o['m2'], o['C2'], z = quot(X, N); s.gap = [min(s.gap[0], g[0]), max(s.gap[1], g[1]), max(s.gap[2], z)]
        if Ph is P: o['h1'], o['h2'] = o['m1'], o['m2']
        else: X, N, g = null_split(s.resid(Ph, o['Qh'], Zh)); o['h1'], o['h2'], o['Ch2'], z = quot(X, N); s.gap = [min(s.gap[0], g[0]), max(s.gap[1], g[1]), max(s.gap[2], z)]
        o['mu'], o['muh'] = max(o['m1'], o['m2']), max(o['h1'], o['h2']); o['kap'] = float(np.sqrt(np.linalg.eigvalsh(sym(LK.T @ c.M @ LK))[-1]))
        # eps+ , eps~ : f = field - polynomial on the points of K, own norm of K (eps~ as an upper bound over the two components together)
        Y = [np.hstack([np.vstack([s.T[K][a][:, :n], np.zeros((6, n))]), np.vstack([np.zeros((k, 12)), np.kron(np.eye(2)[a:a+1], np.eye(6))])]) for a in (0, 1)]; X, _, _ = null_split(np.vstack([c.R['n', a] @ Y[a] for a in (0, 1)]), CUT2)
        o['ep'] = 0. if X.shape[1] == 0 else max(0., -float(np.linalg.eigvalsh(sym(sum((Y[a] @ X).T @ c.L[a] @ (Y[a] @ X) for a in (0, 1))))[0])); w, V = np.linalg.eigh(c.M); kp = w > w[-1]*CUT2**2; qn = V[:, kp]/np.sqrt(w[kp]); o['et'] = float(np.linalg.norm(np.vstack([qn.T @ c.L[a][k:] @ (Y[a] @ X) for a in (0, 1)]), 2))
        return o
    # ---- operators: x = al_q v + (polynomial with local coefficients C_q[a]) on every cell q
    def id(s): N = s.n + s.nc; return {q: 1. for q in s.C}, {q: [np.zeros((6, N)), np.zeros((6, N))] for q in s.C}
    def E_(s):
        al, C = s.id()
        for K, o in s.K.items():
            for a in (0, 1):
                f = o['W'][a] - np.outer(o['E'][:, 0], o['Z'][a][0])
                for q in s.P[K]: C[q][a] = C[q][a] + o['Q'][q] @ f
        return C
    def S(s, x, th, kind):                    # 1 - sum th_K T_K ; kind 'm': patch P, all of q_a ; 'h': widened patch ; '0': patch P, the mean only
        al, C = x; A = dict(al); D = {q: [C[q][0].copy(), C[q][1].copy()] for q in C}
        for K, o in s.K.items():
            if th[K] == 0: continue
            P, Q = (o['Ph'], o['Qh']) if kind == 'h' else (s.P[K], o['Q']); m = 1 if kind == '0' else 6
            for a in (0, 1):
                f = sum(Q[q][:, :m].T @ (al[q]*s.B[q][a] + s.C[q].M @ C[q][a]) for q in P)
                for q in P: D[q][a] = D[q][a] - th[K]*(C[q][a] - Q[q][:, :m] @ f)
            for q in P: A[q] -= th[K]*al[q]
        return A, D
    def D(s, x):                              # ||x||^2_new - ||v||^2_old as a matrix on the fields
        n = s.n; al, C = x; o = s.DJ[:n, :n].copy()
        for q, c in s.C.items():
            o += (al[q]**2 - 1)*s.U[q][:n, :n]
            for a in (0, 1): c_ = C[q][a][:, :n]; z = al[q]*s.B[q][a][:, :n].T @ c_; o += z + z.T + c_.T @ c.M @ c_
        return sym(o)
    def sums(s, th, P): o = dict.fromkeys(s.C, 0.); [o.__setitem__(q, o[q] + th[K]) for K in s.K for q in P[K]]; return o
    def checks(s, x):                         # constants and total momentum of the operator x
        n = s.n; al, C = x; m = max(abs(c.mass) for c in s.C.values()); mo = sum(al[q]*np.stack([b[0] for b in s.B[q]]) + np.stack([c.M[0] @ C[q][a] for a in (0, 1)]) for q, c in s.C.items()) - sum(np.stack([b[0] for b in s.Bo[q]]) for q in s.C)
        one = None
        if s.nc: one = max(float(np.sqrt(max(0., np.diag(Y.T @ c.G['n', a] @ Y).max())/c.mass)) for q, c in s.C.items() for a in (0, 1) for Y in [np.vstack([(al[q] - 1)*s.T[q][a][:, n:], C[q][a][:, n:]])])
        M = sum(c.mass for c in s.C.values()); return one, float(np.abs(mo[:, :n]).max()/np.sqrt(M)), float(np.abs(mo[:, n:]).max()/M) if s.nc else None   # fields: unit old norm, so sqrt(M) bounds the momentum
    def run(s):
        n = s.n; K_ = s.K; o = {}; C0 = s.E_(); r0 = ({q: 1. for q in s.C}, C0); D0 = s.D(r0); EE = sym(sum(C0[q][a][:, :n].T @ c.M @ C0[q][a][:, :n] for q, c in s.C.items() for a in (0, 1)))
        o['gJ'] = top(s.DJ[:n, :n])[0]; o['g'], v = top(D0); o['e'] = float(np.sqrt(max(0., top(EE)[0]))); s.D0, s.v = D0, v
        # (S-iii)
        pp = sum(z[a][1:, :n].T @ k['E'][1:, 1:] @ z[a][1:, :n] for k in K_.values() for z in [k['Z']] for a in (0, 1)); rr = 0.
        for K, k in K_.items(): y = [np.vstack([s.T[K][a][:, :n], -(shift((0, 0)) @ s.patch_q(K)) @ k['Z'][a][:, :n]]) for a in (0, 1)]; rr = rr + sum(y[a].T @ s.C[K].L[a] @ y[a] for a in (0, 1))
        tr = [pp, rr, EE, s.DJ[:n, :n]]; big = max(np.abs(t).max() for t in tr); o['S3'] = float(np.abs(D0 - (pp - rr + EE)).max()/big) if big > 0 else 0.; o['S3big'] = float(big)
        t0 = {K: 2*k['s'] for K, k in K_.items()}; tm = {K: 2*k['mu'] for K, k in K_.items()}; thh = {K: 2*k['muh'] for K, k in K_.items()}; Ph = {K: k['Ph'] for K, k in K_.items()}
        s0, sm, sh = s.sums(t0, s.P), s.sums(tm, s.P), s.sums(thh, Ph); o['Sth0'], o['Sth'], o['Shat'] = max(s0.values()), max(sm.values()), max(sh.values())
        cut = lambda t, S_, P: {K: t[K]*min(1., 2./max(max(S_[q] for q in P[K]), 1e-300)) for K in t}; t0c, tmc = cut(t0, s0, s.P), cut(tm, sm, s.P)       # truncation: pointwise sums <= 2
        x0 = s.S(r0, t0, '0'); xn = s.S(s.S(r0, tm, 'm'), t0, '0'); xc = s.S(s.S(r0, tmc, 'm'), t0c, '0'); xh = s.S(s.S(r0, thh, 'h'), t0, '0'); s.x = dict(kou=r0, otsu=x0, now=xn, cut=xc, hei=xh)
        for nm in ('otsu', 'now', 'cut', 'hei'): o['g_' + nm] = top(s.D(s.x[nm]))[0]
        # lemma S0 : D(otsu) - sum mubar ||r||^2 + .7 sum s p^2 <= 0 when the sum of th0 is <= 1/8
        nk = max(s.sums({K: 1. for K in K_}, s.P).values()); F = sum((k['m1'] + 2.5*nk*k['m2']**2)*k['rr'] for k in K_.values()); G = sum(k['s']*sum(z[1:, :n].T @ z[1:, :n] for z in k['Z']) for k in K_.values()); o['lemS0'] = top(s.D(x0) - F + .7*G)[0]; o['rough'] = top(F)[0]; o['nk'] = nk
        ch = [s.checks(x) for x in s.x.values()]; o['one'] = max(c[0] for c in ch) if s.nc else None; o['mom'] = max(c[1] for c in ch); o['mom1'] = max(c[2] for c in ch) if s.nc else None
        o['mu'], o['s'], o['muh'], o['C2'] = [max(k[z] for k in K_.values()) for z in ('mu', 's', 'muh', 'C2')]; o['ep'], o['et'], o['kap'] = [max(k[z] for k in K_.values()) for z in ('ep', 'et', 'kap')]
        o['hat>'] = max(max(k['h1'] - k['m1'], k['h2'] - k['m2']) for K, k in K_.items() if K not in s.P[K]) if any(K not in s.P[K] for K in K_) else 0.; o['hat>rel'] = max([max((k['h1'] - k['m1'])/max(k['m1'], 1e-12), (k['h2'] - k['m2'])/max(k['m2'], 1e-12)) for K, k in K_.items() if K not in s.P[K]] or [0.])   # cut K only (for a full K the two are the same number)
        o['U1J'] = 1/(1 - o['ep']) - 1 if o['ep'] < 1 else np.inf; q = max(k['et']*k['kap']*np.sqrt(1 + k['kap']**2) for k in K_.values()); o['U1'] = (1 + np.sqrt(6*nk*(nk + 1))*q)**2/(1 - o['ep']) - 1 if o['ep'] < 1 else np.inf
        o['smin'], o['gap'], o['fix'], o['n'], o['nK'], o['ncell'] = s.smin, s.gap, max(c.fix for c in s.C.values()), n, len(K_), len(s.C); return o
    def patch_q(s, K): return s.K[K]['QK'] if 'QK' in s.K[K] else s.K[K].setdefault('QK', s.patch(K, s.P[K])[2])
    def where(s, Ks):                         # M3: share of ||v||^2_old of the maximiser on the old points of K, and on the patch of K
        v = s.v; e = {q: float(sum(np.sum((c.R['o', a][:, :c.k] @ (s.T[q][a][:, :s.n] @ v))**2) for a in (0, 1))) for q, c in s.C.items()}; return {str(K): (e[K], sum(e[q] for q in s.P[K] if q != K)) for K in Ks}
    def Lam(s, K):                            # Lambda*_K, U_K = K and its patch (upper estimate at the points of K)
        U = set(s.P[K]) | {K}; o = 0.
        for a in (0, 1): X, _, _ = null_split(np.vstack([s.C[q].R['o', a][:, :s.C[q].k] @ s.T[q][a][:, :s.n] for q in U])); o = max(o, *(float(((B[a] @ (s.T[K][a][:, :s.n] @ X))**2).sum(1).max()) for B in s.C[K].pts))
        return o*s.C[K].mass

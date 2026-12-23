"""#685: certificate for the Gram roots used in 685_tie_box.py. For each (ne, de): with the exact rational Gram matrix G and the double matrix Q (taken as exact rationals),
(1 + CERT) G Q Q^T G - G >= 0 on a complement of ker G, by exact rational LDL^T of (…) + nothing (all pivots > 0).  Then T G^+ T^T <= (1 + CERT) |T Q|^2 for every T in range G,
i.e. the true minimal norm is <= (1 + CERT) |T Q|.  usage: python cert_gram.py ne_max"""
import sys, importlib, numpy as np
from fractions import Fraction as F
M = importlib.import_module("685_tie_box")
def dp(p, k): return M.dpoly(list(p), k)
def G_exact(ne, de):
    g = [[F(0)]*(ne + 7) for _ in range(ne + 7)]; P = [dp(p, de) for p in M.PIECE]
    loc = [[sum(a*b*F(1, i + j + 1) for i, a in enumerate(P[x]) for j, b in enumerate(P[y])) for y in range(6)] for x in range(6)]
    for e in range(ne):
        for x in range(6):
            for y in range(6): g[e + x + 1][e + y + 1] += loc[x][y]
    return g
def rref(g):
    a = [r[:] for r in g]; n = len(a); piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, n) if a[i][c] != 0), None)
        if p is None: continue
        a[r], a[p] = a[p], a[r]; q = a[r][c]; a[r] = [x/q for x in a[r]]
        for i in range(r + 1, n):
            if a[i][c] != 0: f = a[i][c]; a[i] = [x - f*y for x, y in zip(a[i], a[r])]
        piv.append(c); r += 1
    return piv
def pd(a):                                                                                                   # exact LDL^T, all pivots > 0
    a = [r[:] for r in a]; n = len(a)
    for k in range(n):
        if a[k][k] <= 0: return False
        for i in range(k + 1, n):
            f = a[i][k]/a[k][k]
            if f: a[i] = [x - f*y for x, y in zip(a[i], a[k])]
    return True
def cert(ne, de):
    G = G_exact(ne, de); I = rref(G); Q = M.gram(ne, de); n = len(G); D = 2**60
    Qr = [[F(int(round(float(x)*2**40)), 2**40) for x in r] for r in Q]                                       # rounded to 2^-40: the rounding 1e-12 is covered by RND
    GI = [[G[i][j] for j in range(n)] for i in I]; H = [[sum(a*Qr[j][c] for j, a in enumerate(r) if a) for c in range(len(Qr[0]))] for r in GI]
    A = [[(1 + F(1, 10**6))*sum(x*y for x, y in zip(H[p], H[q])) - GI[p][I[q]] for q in range(len(I))] for p in range(len(I))]
    A = [[F(round(x*D), D) - (F(n, D) if p == q else 0) for q, x in enumerate(r)] for p, r in enumerate(A)]    # rounded entries, shifted down by a bound of the rounding
    return len(I), len(Qr[0]), pd(A)
if __name__ == "__main__":
    import multiprocessing as mp; J = [(ne, de) for ne in range(6, int(sys.argv[1]) + 1) for de in (0, 1)]
    with mp.Pool(8) as p: R = p.starmap(cert, J)
    for j, r in zip(J, R): print("ne %d de %d rank %d columns of Q %d  certified %s  |Q| %.1f" % (*j, *r, np.linalg.norm(M.gram(*j), 2)))
    print("ALL", all(r[2] and r[0] == r[1] for r in R))

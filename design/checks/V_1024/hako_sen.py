"""V #1024: (1) leading term of (periodic box) - (unbounded) for the light drop, by hand-made images: m=3 -> -1 -> 3 with the lattice sum G4, no box solver;
(2) table 1 of arXiv 2301.01665v1 from the own F; (3) what the density ratio 1000 -> 500 does to the frequency (line 11).  python -I hako_sen.py"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from kon import F, root, w0
M = mp.mpf; mp.mp.dps = 25; R, g, mu = M(".26"), M(".1"), M(".01")
G4 = mp.gamma(M(1)/4)**8/(960*mp.pi**2)          # sum of 1/w^4 over the square lattice of side 1, without 0
def lam(n, x, y): return x*mp.besseli(n-1, x)/mp.besseli(n, x) - n, -y*mp.besselk(n-1, y)/mp.besselk(n, y) - n
def T1(s, ri, re):                                # m = 1, equal viscosities: incoming r, outgoing c/r; no surface tension
    x, y = R*mp.sqrt(ri*s/mu), R*mp.sqrt(re*s/mu); Li, Le = lam(1, x, y)
    A = mp.matrix([[1, 1, -1, -1], [1, Li, 1, -Le], [0, x*x+1-Li, -2, -(y*y+1-Le)], [ri, 0, re, 0]]); return mp.lu_solve(A, mp.matrix([1, 1, 0, re]))[2]
def H(s, ri, re, L):                              # m = 3 with the field that comes back, e c r^3
    x, y = R*mp.sqrt(ri*s/mu), R*mp.sqrt(re*s/mu); Li, Le = lam(3, x, y); e = 3*G4**2*(R/L)**8*T1(s, ri, re); k = 24*g/R**3
    return mp.det(mp.matrix([[1, 1, -1-e, -1], [3, Li, 3-3*e, -Le], [6, x*x+9-Li, -12-6*e, -(y*y+9-Le)], [ri*s*s+k, k, re*s*s*(1-e), 0]]))

print("(1) light drop, box side L: s(L) - s(infinite)"); a = (M("1e-3"), M(1)); s0 = mp.findroot(lambda s: H(s, *a, M(10)**6), mp.mpc(-3.5, 9.7)); print("   s(infinite)", mp.nstr(s0, 14))
for L in (1, 2, 4, 8): s = mp.findroot(lambda s: H(s, *a, M(L)), s0); print("   L", L, mp.nstr(s-s0, 5), "relative", mp.nstr(abs(s-s0)/abs(s0), 4))
print("(2) R = sqrt(2) x 10 um, water drop in air")
for n in range(2, 7):
    p = (n, M(1000), M(1), M("1e-3"), M("1.813e-5"), M("7.28e-2"), mp.sqrt(2)*M("1e-5")); w = w0(*p); s = root(lambda s, *q: F(s, *q)/w**2, p, mp.mpc(-2*n*(n-1)*M("1e-3")/1000/p[6]**2, w)); print("   k", n, mp.nstr(-s.real, 12), mp.nstr(s.imag, 12))
print("(3) change of the frequency and of the damping, density ratio 1000 -> 500, in %; inviscid: -.05 x 1; coefficient = change / (-.05 %)"); print("   (11.6796/9.734)^2 =", mp.nstr((w0(3, a[0], a[1], mu, mu, g, R)/M("9.734"))**2, 5))
for lab, f in (("light", lambda q: (q, M(1))), ("heavy", lambda q: (M(1), q))):
    for m in ("1e-2", "1e-3", "1e-4", "1e-6"):
        m = M(m); r = []; z = mp.mpc(-3, 10) if m > M("5e-3") else mp.mpc(-300*m, w0(3, 1, M("1e-3"), mu, mu, g, R))
        for q in (M("1e-3"), M("2e-3")): z = root(F, (3, *f(q), m, m, g, R), z); r.append(z)
        u, v = (r[1].imag/r[0].imag-1)*100, (r[1].real/r[0].real-1)*100; print("  ", lab, "mu", mp.nstr(m, 2), "frequency", mp.nstr(u, 4), "damping", mp.nstr(v, 4), "coefficient", mp.nstr(u/M("-.05"), 4))

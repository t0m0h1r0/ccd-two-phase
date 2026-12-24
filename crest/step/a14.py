"""Audit of note 180 section 1.4 (exact rationals). Independent derivation of the local basis jets from the CCD symbols."""
from fractions import Fraction as Fr
import sympy as sp

th = sp.symbols('theta', real=True)
c, s = sp.cos(th), sp.sin(th)
q = 2*c**2 + 20*c + 23
k1 = 9*s*(c+4)/q; k2 = 3*(1-c)*(19+11*c)/q            # CCD modified wavenumbers (h-scaled), note 179/180
Qs = q/45                                               # symbol of Q
# stencils from symbols: f(theta) = sum_k d_k e^{ik theta}; get d_k by Fourier integral (exact for trig polynomials)
def stencil(sym, K=4):
    out = {}
    for k in range(-K, K+1):
        v = sp.integrate(sp.expand(sp.expand_trig(sym)) * sp.exp(-sp.I*k*th), (th, -sp.pi, sp.pi)) / (2*sp.pi)
        v = sp.nsimplify(sp.simplify(v))
        if v != 0: out[k] = Fr(str(v))
    return out
val = stencil(sp.simplify(Qs))
d1 = stencil(sp.simplify(sp.I*k1*Qs))
d2 = stencil(sp.simplify(-k2*Qs))
print("Q   ", {k: str(v) for k, v in sorted(val.items())})
print("hD1Q", {k: str(v) for k, v in sorted(d1.items())})
print("h2D2Q", {k: str(v) for k, v in sorted(d2.items())})
# jets of basis i at node j: (Q e_i)_j = val[i-j] etc. (convolution (Au)_j = sum_k a_k u_{j+k})
def jet(i, j): return [val.get(i-j, Fr(0)), d1.get(i-j, Fr(0)), d2.get(i-j, Fr(0))]
# cell [x_0, x_1] in xi in [0,1]: basis i = -2..3; W rows: (v,d,s) at 0 then at 1
cols = list(range(-2, 4))
W = sp.Matrix([[jet(i, 0)[r] for i in cols] for r in range(3)] + [[jet(i, 1)[r] for i in cols] for r in range(3)])
xi = sp.symbols('xi')
mons = [xi**p for p in range(6)]
H = sp.Matrix([[sp.diff(m, xi, r).subs(xi, e) for m in mons] for e in (0, 1) for r in range(3)])
F = H.inv() * W
print("det W =", W.det())
L = sp.Matrix(6, 6, lambda a, b: sp.Rational(1, a+b+1))
G = (F.T * L * F).applyfunc(sp.nsimplify)
# Bernstein nonnegativity of each basis on the cell
B5 = sp.Matrix(6, 6, lambda p, k: sp.binomial(5, k)*sp.binomial(5-k, p-k)*(-1)**(p-k) if p >= k else 0)   # monomial coeff of Bernstein
bern = B5.inv() * F
print("min Bernstein coeff:", min(bern), " sum of basis on cell = 1:", sp.simplify(sum((F[:, i].T * sp.Matrix(mons))[0] for i in range(6))))
import pickle
pickle.dump({"G": [[Fr(str(G[a, b])) for b in range(6)] for a in range(6)]}, open("G.pkl", "wb"))
print("G_e (x 1/... ) row sums:", [str(sum(G[a, b] for b in range(6))) for a in range(6)])

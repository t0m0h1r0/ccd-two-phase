"""#685 (B 8006079574): beta0 = min over th in [0, pi] of  beta(th) = |sum_j (-1)^j th_j b_j^2| / ((sum_j th_j^2 b_j^2)(sum_j b_j^2))^(1/2),  th_j = th + 2 pi j, b_j = b(th_j),
b = Fourier transform of phi~ (functions of 685_interp_arb.py: exact rational data, balls).  With u_j = b_j^2/b_0^2:
  beta = |th + sum_(j != 0) (-1)^j th_j u_j| / ((th^2 + sum th_j^2 u_j)(1 + sum u_j))^(1/2).
Boxes in th: j = -1, 0, 1 enclosed (Taylor at the midpoint), the other u_j in [0, U_j], |b(s)| <= btail(q) for |s| >= q.  th <= th0: every j != 0 by the zero of order 6 at 2 pi j,
|b_j| <= th^6 sum_k J6_k/q^(k+1), with th divided out.          usage: python 685_beta0_arb.py target [boxes]"""
import sys, math, importlib, hashlib
I = importlib.import_module("685_interp_arb"); from flint import arb, fmpq, ctx
PI, Z = arb.pi(), arb(0)
def bt(t): m = arb(t.mid()); e = t - m; return I.b(m, 0) + e*I.b(m, 1) + e*e/2*arb(0, 1)*I.BS[2]                # |b''| <= BS[2]
def others(power, first):                                                  # sums over the j with |th_j| >= q_j: (sum q^power B(q)^2), j from `first` on both sides (q = 2 pi |j| - pi), B = btail
    s = Z
    for j in range(first, 400): q = 2*PI*j - PI; s += 2*q**power*I.btail(q, 0)**2
    q = 2*PI*399 - PI; return s + 2*q**power*I.btail(q, 0)**2*q/(2*PI*(7 - power))                              # j >= 400: terms fall at least like q^(power - 8)
def main(target, n):
    tg = arb(fmpq(*map(int, target.as_integer_ratio()))); th0 = arb("0.4"); low = arb(10); where = None; S = [others(p, 2) for p in (0, 1, 2)]; h = PI/n
    # th in (0, th0]: with B_j = th^6 z_j, z_j = sum J6_k/q_j^(k+1), q_j = 2 pi |j| - th0;  everything divided by th
    b0 = arb(9); m = 40
    for i in range(m): b0 = b0.min(arb(bt(th0*(2*i + 1)/(2*m) + arb(0, (th0/(2*m)).upper())).lower()))
    z = [Z]*3
    for j in range(1, 400):
        q = 2*PI*j - th0; B = sum((I.J6[k]/q**(k + 1) for k in range(3, len(I.J6))), Z)
        for p in range(3): z[p] += 2*(q + 2*th0)**p*B*B
    q = 2*PI*399 - th0; B = sum((I.J6[k]/q**(k + 1) for k in range(3, len(I.J6))), Z)
    for p in range(3): z[p] += 2*(2*q)**p*B*B*q/(2*PI*(7 - p))
    b2 = b0*b0; near = (1 - z[1]*th0**11/b2)/((1 + z[2]*th0**10/b2)*(1 + z[0]*th0**12/b2)).sqrt(); print("0 < th <= 0.4: beta >= %.10f" % float(near.lower())); assert near > tg; low = low.min(near)
    for i in range(n):
        th = h*(2*i + 1)/2 + arb(0, (h/2).upper())
        if th < th0: continue
        g, k, l = bt(th), bt(th - 2*PI), bt(th + 2*PI); g2 = g*g; assert g2 > 0; u, v = (k*k/g2).nonnegative_part(), (l*l/g2).nonnegative_part(); t, w = 2*PI - th, 2*PI + th; r = [arb((x/g2).upper()) for x in S]
        beta = (th + t*u - w*v - r[1])/((th*th + t*t*u + w*w*v + r[2])*(1 + u + v + r[0])).sqrt()                                      # j = -1: -(th - 2 pi) u > 0, j = 1: -(th + 2 pi) v; |j| >= 2 at worst
        assert beta > tg, ("undecided", float(th), beta.str(5))
        if float(beta.lower()) < float(low.lower()): low, where = beta, float(th)
    print("0.4 <= th <= pi, %d boxes: beta >= %.6f at the lowest box, th = %.4f pi" % (n, float(low.lower()), where/math.pi)); print("beta0 >= %s: PROVED" % target)
if __name__ == "__main__":
    from fractions import Fraction as F
    F.as_integer_ratio = lambda s: (s.numerator, s.denominator); print("python-flint", I.flint.__version__, "prec", ctx.prec); main(F(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 4000)

"""V #1024: roots of the capillary waves of a viscous 2D drop in an unbounded viscous fluid (own derivation, V_1024.md section 0).
Three forms: F (2x2 eliminated, any viscosities), E (closed, equal viscosities), D (raw 5x5 determinant).  python -I kon.py"""
import mpmath as mp

def aux(n, s, ri, re, mi, me, R):
    x, y = R*mp.sqrt(ri*s/mi), R*mp.sqrt(re*s/me)
    return x, y, x*mp.besseli(n+1, x)/mp.besseli(n, x), y*mp.besselk(n-1, y)/mp.besselk(n, y)

def F(s, n, ri, re, mi, me, g, R):
    x, y, P, Q = aux(n, s, ri, re, mi, me, R)
    A = mp.matrix([[P, Q], [mi*(2*P - x*x), me*(y*y + 2*Q)]]); r = mp.matrix([-2*n, me*(-2*n-2*n*n) - mi*(2*n-2*n*n)])
    b, d = mp.lu_solve(A, r)
    return s*s*(re*(1-d) + ri*(1-b)) + 2*n*(mi-me)*s/R**2*(n-1+b*P) + g*n*(n*n-1)/R**3

def E(s, n, ri, re, mi, me, g, R):
    x, y, P, Q = aux(n, s, ri, re, mi, me, R)
    return s*s*(1 + 4*n*ri*re/((ri+re)*(re*P + ri*Q))) + g*n*(n*n-1)/((ri+re)*R**3)

def D(s, n, ri, re, mi, me, g, R):   # unknowns a, b, c, d, z (z: radial shift, u_r = i n psi/r); derivatives of the Bessel functions straight from their own recurrences
    qi, qe = mp.sqrt(ri*s/mi), mp.sqrt(re*s/me); I = lambda k: mp.besseli(k, qi*R); K = lambda k: mp.besselk(k, qe*R)
    f = [(1, n/R, n*(n-1)/R**2), (1, qi*(I(n-1)+I(n+1))/2/I(n), qi*qi*(I(n-2)+2*I(n)+I(n+2))/4/I(n)),
         (1, -n/R, n*(n+1)/R**2), (1, -qe*(K(n-1)+K(n+1))/2/K(n), qe*qe*(K(n-2)+2*K(n)+K(n+2))/4/K(n))]
    M = mp.zeros(5); j = mp.mpc(0, 1)
    for k in range(4):
        o, m = (-1, mi) if k < 2 else (1, me); v, v1, v2 = f[k]
        M[0, k], M[1, k] = o*v, o*v1
        M[2, k] = o*m*(-v2 + v1/R - n*n*v/R**2)
        p = {0: -j*ri*s, 2: j*re*s}.get(k, 0)
        M[3, k] = o*(-p + 2*m*j*n*(v1/R - v/R**2))
        if k < 2: M[4, k] = j*n*v/R
    M[3, 4] = -g*(n*n-1)/R**2; M[4, 4] = -s
    return mp.det(M)

def w0(n, ri, re, mi, me, g, R): return mp.sqrt(g*n*(n*n-1)/((ri+re)*R**3))
def root(f, a, s0): return mp.findroot(lambda s: f(s, *a), s0, tol=mp.mpf(10)**(-2*mp.mp.dps+12), maxsteps=60)

def count(a, x0, x1, y0, y1, h=mp.pi/8):   # argument principle for D on a rectangle in the upper half plane; steps are halved until the turn is below h
    c = [mp.mpc(x0, y0), mp.mpc(x1, y0), mp.mpc(x1, y1), mp.mpc(x0, y1)]; tot = mp.mpf(0); ev = 0
    for k in range(4):
        p, q = c[k], c[(k+1) % 4]; t, dt, v = mp.mpf(0), mp.mpf(1)/64, D(p, *a)
        while t < 1:
            u = min(t + dt, mp.mpf(1)); w = D(p + (q-p)*u, *a); ev += 1; r = mp.arg(w/v)
            if abs(r) > h: dt /= 2; continue
            tot += r; t, v = u, w
            if abs(r) < h/4: dt *= 2
    return tot/(2*mp.pi), ev

if __name__ == "__main__":
    M = mp.mpf; R, g, mu = M(".26"), M(".1"), M(".01")
    S = {"light 1000": (3, M("1e-3"), M(1), mu, mu, g, R), "heavy 1000": (3, M(1), M("1e-3"), mu, mu, g, R),
         "heavy 500": (3, M(1), M(1)/500, mu, mu, g, R), "light 500": (3, M(1)/500, M(1), mu, mu, g, R)}
    for k, a in S.items():
        mp.mp.dps = 20; s0 = mp.mpc(-3, 10); s = root(F, a, s0)
        mp.mp.dps = 50; t = root(D, a, s); e = root(E, a, s)
        print(k, "w0", mp.nstr(w0(*a), 10), "F(20)", mp.nstr(s, 15), "| D(50)-F(20)", mp.nstr(abs(t-s), 3), "| E(50)-D(50)", mp.nstr(abs(e-t), 3))
        mp.mp.dps = 20; c, ev = count(a, -200, 50, M("1e-3"), 200); print("   number of roots, -200<Re<50, 1e-3<Im<200:", mp.nstr(c, 8), "evaluations", ev)
    mp.mp.dps = 30
    print("small viscosity limits, n=3: Re(s)/(-2n(n-1)nu/R^2) and Re(s)/(-2n(n+1)nu/R^2), Im(s)/w0")
    for e in ("1e-4", "1e-5", "1e-6"):
        a = (3, M(1), M("1e-16"), M(e), M(e)*M("1e-16"), g, R); s = root(F, a, mp.mpc(-12*M(e)/R**2, w0(*a))); print(" drop ", e, mp.nstr(s.real/(-12*M(e)/R**2), 10), mp.nstr(s.imag/w0(*a), 12))
        a = (3, M("1e-16"), M(1), M(e)*M("1e-16"), M(e), g, R); s = root(F, a, mp.mpc(-24*M(e)/R**2, w0(*a))); print(" outer", e, mp.nstr(s.real/(-24*M(e)/R**2), 10), mp.nstr(s.imag/w0(*a), 12))
        a = (3, M(1), M(1), M(e), M(e), g, R); s = root(F, a, mp.mpc(-M(e)**M(".5"), w0(*a))); print(" both, Re/sqrt(nu)", e, mp.nstr(s.real/mp.sqrt(M(e)), 10), mp.nstr(s.imag/w0(*a), 12))

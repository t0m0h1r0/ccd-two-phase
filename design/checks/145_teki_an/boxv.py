"""viscous linear waves of a circle in the unit periodic box: sector xi = sum xi_m cos(m theta) (angle from the x axis); 4M x 4M determinant in s."""
import sys, numpy as np, disp
from math import comb
from box import g as GS
_t = np.linspace(0, 5, 401); _w = np.full(401, _t[1]); _w[0] /= 2
def Kn(m, z):                                                    # K_m(z) exp(z0), z0 common scale is taken out by the caller
    return np.exp(-np.multiply.outer(z, np.cosh(_t))+np.log(np.cosh(m*_t))) @ _w
def system(s, R, rL, rH, mL, mH, gam, M, box, q=64, J=24):
    th = 2*np.pi*(np.arange(q)+.5)/q; e = np.exp(1j*th); z = R*e; kL, kH = np.sqrt(s*rL/mL), np.sqrt(s*rH/mH); A = np.zeros((4*M, 4*M), complex); S = np.array([np.sin(m*th) for m in range(1, M+1)]); C = np.array([np.cos(m*th) for m in range(1, M+1)]); ps, pc = (lambda f: 2*(S @ f)/q), (lambda f: 2*(C @ f)/q)
    def put(col, ph, pr, pt, prr, ptt, prt, phi):
        sg, mu, rho = (1, mH, rH) if ph == 'H' else (-1, mL, rL); ur = pt/R; A[0*M:1*M, col] += sg*pc(ur); A[1*M:2*M, col] += sg*ps(pr); A[2*M:3*M, col] += sg*mu*ps(-prr+pr/R+ptt/R**2)
        A[3*M:4*M, col] += sg*pc(rho*s*phi+2*mu*(prt/R-pt/R**2))          # -P = rho s phi
        if ph == 'H': A[3*M:4*M, col] -= gam*(np.arange(1, M+1)**2-1)/R**2*pc(ur)/s
    def an(col, ph, f, d, dd, scale):                                    # analytic f = phi + i psi, d = f', dd = f''
        fr, ft, frr, ftt, frt = d*e, 1j*z*d, dd*e*e, -z*z*dd-z*d, 1j*e*(d+z*dd); put(col, ph, *[x.imag*scale for x in (fr, ft, frr, ftt, frt)], f.real*scale)
    for m in range(1, M+1):
        an(m-1, 'L', z**m, m*z**(m-1), m*(m-1)*z**(m-2), R**-m)
        b = kL*disp.rI(m, kL*R); bb = kL**2*(1+m*m/(kL*R)**2)-b/R; put(M+m-1, 'L', b*S[m-1], m*C[m-1], bb*S[m-1], -m*m*S[m-1], m*b*C[m-1], 0*th)
        f, d, dd = z**(-m), -m*z**(-m-1.), m*(m+1)*z**(-m-2.)
        if box:
            for j in range(1, J): c = (-1)**m*comb(m+j-1, j)*GS.get(m+j, 0.); f, d, dd = f+c*z**j, d+c*j*z**(j-1.), dd+c*j*(j-1)*z**(j-2.)
            if m == 1: f, d = f-np.pi*z, d-np.pi
        an(2*M+m-1, 'H', f, d, dd, R**m)
        b = kH*disp.rK(m, kH*R); bb = kH**2*(1+m*m/(kH*R)**2)-b/R; X = [b*S[m-1], m*C[m-1], bb*S[m-1], -m*m*S[m-1], m*b*C[m-1]]
        if box:
            K0 = Kn(m, np.array([kH*R]))[0]
            for a in (-1, 0, 1):
                for c in (-1, 0, 1):
                    if abs(a)+abs(c) == 1:
                        w = z-(a+1j*c); rho, al = np.abs(w), np.angle(w); F = {n: Kn(abs(n), kH*rho)*np.exp(1j*n*al)/K0 for n in {t+u for t in (m, -m) for u in range(-2, 3)}}
                        P = lambda t, u: (F[t+u]-F[-t+u])/2j             # operators D+ = dx+i dy: F_n -> -k F_{n+1}; D-: F_n -> -k F_{n-1}
                        dp, dm = -kH*P(m, 1), -kH*P(m, -1); d2p, d2m, lap = kH**2*P(m, 2), kH**2*P(m, -2), kH**2*P(m, 0)
                        fr = (dm*e+dp/e)/2; ft = 1j*R*(dm*e-dp/e)/2; frr = (d2m*e*e+2*lap+d2p/e/e)/4; frt = 1j*R*(d2m*e*e-d2p/e/e)/4+1j*(dm*e-dp/e)/2; ftt = R*R*(lap-frr)-R*fr; X = [x+y for x, y in zip(X, (fr, ft, frr, ftt, frt))]
        put(3*M+m-1, 'H', *X, 0*th)
    return A
def root(s, *a):
    def f(s): X = system(s, *a); X = X/np.abs(X).max(1)[:, None]; l, d = np.linalg.slogdet(X); return l, d
    L0 = f(s)[1]; v = lambda s: (lambda q: q[0]*np.exp(q[1]-L0))(f(s)); s1 = s*(1+1e-4); f0, f1 = v(s), v(s1)
    for _ in range(25):
        if f1 == f0: break
        s, f0, s1 = s1, f1, s1-f1*(s1-s)/(f1-f0); f1 = v(s1)
        if abs(s1-s) < 1e-11*abs(s1): break
    return s1
if __name__ == '__main__':
    R = .26; p = (1e-3, 1., .01, .01, .1)
    for n in ([int(sys.argv[1])] if sys.argv[1] != "0" else []):
        s0 = disp.track(n, R, *p); print('n', n, 'unbounded, 1-mode determinant %.8f %+.8fi' % (s0.real, s0.imag)); a = root(s0, R, *p, 4, False); print('   this tool, no images: rel. difference %.1e' % abs(a/s0-1))
        for M in map(int, sys.argv[2:]): b = root(s0*(1 if n == 3 else .96), R, *p, M, True); print('   box, M = %d: %.8f %+.8fi' % (M, b.real, b.imag), ' relative: decay %+.3e  frequency %+.3e' % (b.real/s0.real-1, b.imag/s0.imag-1), flush=True)
    if sys.argv[1] == "0": q = (1e-3, 1., 1e-5, 1e-5, .1); s0 = disp.root(1j*disp.w0(3, R, 1e-3, 1., .1), 3, R, *q); b = root(s0, R, *q, 6, True); print('small viscosity: frequency shift %.3e (inviscid tool: 7.786e-04)' % (b.imag/s0.imag-1))

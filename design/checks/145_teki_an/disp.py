"""linear waves of a circle (radius R, mode n) between two viscous fluids, 2-D, unbounded: 4x4 determinant in s (xi ~ e^{st}); inner = L, outer = H."""
import numpy as np
_t = np.linspace(0, 9, 4001); _h = _t[1]-_t[0]; _w = np.full(4001, _h); _w[0] = _h/2
def rI(n, z):
    """I_n'(z)/I_n(z), backward recurrence"""
    m = n+60+int(2*abs(z)); q = 0j
    for k in range(m, n, -1): q = 1/(2*k/z+q)      # q = I_k/I_{k-1}
    return n/z+q                                    # I_n' = n/z I_n + I_{n+1}: q must be I_{n+1}/I_n
def rK(n, z):
    e = np.exp(-z*(np.cosh(_t)-1)); K = lambda m: (e*np.cosh(m*_t)) @ _w
    return n/z-K(n+1)/K(n)
def cols(s, n, R, rL, rH, mL, mH):
    kL, kH = np.sqrt(s*rL/mL+0j), np.sqrt(s*rH/mH+0j); f = [('L', 1., n/R, n*(n-1)/R**2, 1)]
    z = kL*R; b = rI(n, z); f.append(('L', 1., kL*b, kL**2*(1+n*n/z**2-b/z), 0)); f.append(('H', 1., -n/R, n*(n+1)/R**2, 1))
    z = kH*R; b = rK(n, z); f.append(('H', 1., kH*b, kH**2*(1+n*n/z**2-b/z), 0)); return f
def mat(s, n, R, rL, rH, mL, mH, g, surf=True):
    A = np.zeros((4, 4), complex)
    for j, (p, v, d, dd, pot) in enumerate(cols(s, n, R, rL, rH, mL, mH)):
        q, mu, rho = (1, mH, rH) if p == 'H' else (-1, mL, rL)
        A[0, j] = q*v; A[1, j] = q*d; A[2, j] = q*mu*(-dd+d/R-n*n*v/R**2); P = pot*rho*s*R*d/(1j*n); A[3, j] = q*(-P+2*mu*1j*n*(d/R-v/R**2))
        if p == 'H' and surf: A[3, j] -= g*(n*n-1)/R**2*(1j*n*v/R)/s
    return A
def det(s, *a): M = mat(s, *a); return np.linalg.det(M/np.abs(M).max(1)[:, None])
def root(s, *a):
    s1 = s*(1+1e-4); f0, f1 = det(s, *a), det(s1, *a)
    for _ in range(60):
        if f1 == f0: break
        s, f0, s1 = s1, f1, s1-f1*(s1-s)/(f1-f0); f1 = det(s1, *a)
        if abs(s1-s) < 1e-13*abs(s1): break
    return s1
w0 = lambda n, R, rL, rH, g: np.sqrt(n*(n*n-1)*g/((rL+rH)*R**3))
def track(n, R, rL, rH, mL, mH, g, k=60):
    s = 1j*w0(n, R, rL, rH, g)
    for q in np.geomspace(1e-3, 1, k): s = root(s, n, R, rL, rH, mL*q, mH*q, g)
    return s
if __name__ == '__main__':
    print('I1/I0(1), K1/K0(1) ->', rI(0, 1.+0j), -rK(0, 1.+0j), ' tables .446398  1.429625')
    R = .26; e = 1e-10; nu = 1e-5
    for n in (2, 3):
        w = w0(n, R, 0, 1, .1); b = 2*n*(n+1)*nu/R**2; s = root(1j*w-b, n, R, e, 1., nu*e, nu, .1); print('bubble, small nu: decay/(2n(n+1)nu/R^2) %.4f' % (-s.real/b), s.imag/w)
        b = 2*n*(n-1)*nu/R**2; s = root(1j*w-b, n, R, 1., e, nu, nu*e, .1); print('drop,   small nu: decay/(2n(n-1)nu/R^2) %.4f' % (-s.real/b), s.imag/w)
    for n in (2, 3, 4):
        for r in (1., 100., 1000., 1e-3):
            s = track(n, R, 1/r, 1., .01, .01, .1); print(n, r, 'inviscid w %.4f' % w0(n, R, 1/r, 1., .1), 's %.5f %+.5fi' % (s.real, s.imag), 'period %.4f' % (2*np.pi/s.imag), 'left after one period %.4f' % np.exp(2*np.pi*s.real/s.imag), 'det %.1e' % abs(det(s, n, R, 1/r, 1., .01, .01, .1)))

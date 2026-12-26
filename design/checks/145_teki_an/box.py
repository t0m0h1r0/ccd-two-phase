"""inviscid linear waves of a circle in the unit periodic box (square lattice sums): shift of the frequency against the unbounded formula."""
import numpy as np
from math import comb
def G(k, L=60):
    a = np.arange(-L, L+1); w = (a[:, None]+1j*a[None]).ravel(); w = w[w != 0]; return (w**(-float(k))).sum().real if k > 2 else 0.
g = {k: (G(k) if k % 4 == 0 else 0.) for k in range(2, 80)}
def shift(R, rL, rH, gam, M=14, J=30, box=True):
    th = 2*np.pi*np.arange(128)/128; z = R*np.exp(1j*th); V, P = [], []
    for m in range(1, M+1):
        for a in (1., 1j):
            f = a*z**(-m); d = -m*a*z**(-m-1)*np.exp(1j*th)
            if box:
                for j in range(1, J):
                    c = (-1)**m*comb(m+j-1, j)*g.get(m+j, 0.); f = f+a*c*z**j; d = d+a*c*j*z**(j-1)*np.exp(1j*th)
                if m == 1: f = f-a*np.pi*np.conj(z); d = d-a*np.pi*np.exp(-1j*th)
            P.append(f.real); V.append(d.real)
    F = np.array([q(m*th) for m in range(1, M+1) for q in (np.cos, np.sin)]); pr = lambda X: 2*np.array(X) @ F.T/128     # rows: basis, columns: Fourier
    P, V = pr(P).T, pr(V).T; m = np.repeat(np.arange(1, M+1), 2); mass = rL*np.diag(R/m)-rH*P @ np.linalg.inv(V); K = np.diag(gam*(m*m-1.)/R**2)
    ev, U = np.linalg.eig(np.linalg.solve(mass, K)); o = {}
    for n in (2, 3, 4):
        for i, nm in ((2*n-2, 'cos'), (2*n-1, 'sin')): k = np.argmax(np.abs(U[i])/np.linalg.norm(U, axis=0)); o[n, nm] = np.sqrt(ev[k].real)
    return o
if __name__ == "__main__":
    print('S4 = %.5f (3.15121), S8 = %.5f (4.25577)' % (g[4], g[8]))
    for R in (.25, .26):
        a, b = shift(R, 1e-3, 1., .1), shift(R, 1e-3, 1., .1, box=False); f = {n: np.sqrt(n*(n*n-1)*.1/(1.001*R**3)) for n in (2, 3, 4)}
        print(R, {k: '%.4e' % (a[k]/b[k]-1) for k in a}, 'unbounded against formula %.1e' % max(abs(b[k]/f[k[0]]-1) for k in b))

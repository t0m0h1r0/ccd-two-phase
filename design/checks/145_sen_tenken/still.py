"""own check of the still-drop numbers of plan 2 (geometry only, no step of the scheme): length excess of the unevenly spaced circle from the Fourier coefficients of the shape error (no cancellation), bound of the false flow, and the Laplace pressure g dL/dA along d.
phi~ = B + B''/60 with B the quintic B-spline (values 8/15, 2/9, 1/90 at the nodes)."""
import numpy as np
from math import comb, factorial
R, g = .26, .1; C0 = .5473 + .5119j
def bs(x, k, d):
    """B^(d), evaluated at -|x| inside the support only (short truncated-power sums, no cancellation), sign by parity."""
    y = -np.abs(x); v = np.where(y > -(k+1)/2, bs0(np.maximum(y, -(k+1)/2), k, d), 0.); return np.where(x > 0, (-1)**d, 1)*v
def bs0(x, k, d): return sum((-1)**j*comb(k+1, j)*np.where(x + (k+1)/2 - j > 0, (x + (k+1)/2 - j)**(k-d), 0) for j in range(k+2))/factorial(k-d)
def phi(x, d=0): return bs(x, 5, d) + bs(x, 5, d+2)/60
print("phi~ at 0, 1, 2, 3:", phi(np.arange(4.)), "expected", 8/15, 2/9, 1/90, 0)
def per(s, n, d=0): return sum(phi(np.subtract.outer(s, np.arange(n)) + n*q, d) for q in (-1, 0, 1))
gx, gw = np.polynomial.legendre.leggauss(25)
P = []
for N in (24, 36, 48, 60):
    n = 2*N//3; t = 2*np.pi*np.arange(n)/n; th = t + .02*np.sin(2*t + .7); c = np.linalg.solve(per(np.arange(n)*1., n), R*np.exp(1j*th))
    s = ((np.arange(2*n)[:, None] + (gx + 1)/2)/2).ravel(); w = np.tile(gw/4, 2*n); X, Xp = per(s, n) @ c, per(s, n, 1) @ c; sp = np.abs(Xp); L = w @ sp; A = .5*(w @ (np.conj(X)*Xp).imag); raw = L - 2*np.sqrt(np.pi*A)
    # shape error delta(theta) = r/R - 1 against the polar angle; coefficients by quadrature in theta
    thq = np.unwrap(np.angle(X)); J = (np.conj(X)*Xp).imag/np.abs(X)**2; de = np.abs(X)/R - 1; m = np.arange(0, 200); a = (np.cos(np.outer(m, thq)) @ (w*J*de))/np.pi; b = (np.sin(np.outer(m, thq)) @ (w*J*de))/np.pi; ex = np.pi*R/2*float(((m**2 - 1)*(a*a + b*b))[1:].sum()); a0 = float((w*J) @ de**2)
    dP, Ph = per(s, n, 1), per(s, n); Nv = -1j*Xp; gA = np.r_[(w*Nv.real) @ Ph, (w*Nv.imag) @ Ph]; gL = np.r_[(w*Xp.real/sp) @ dP, (w*Xp.imag/sp) @ dP]; Mg = (Ph*(w*sp)[:, None]).T @ Ph; Z = 0*Mg; d = np.linalg.solve(np.block([[Mg, Z], [Z, Mg]]), gA); p = g*(d @ gL)/(d @ gA)
    P.append((N, np.sqrt(2*g*ex))); print(f"N {N} raw excess {raw:.3e} from Fourier {ex:.4e} bound {np.sqrt(2*g*ex):.3e} sup|delta| {np.abs(de).max():.2e} spacing/h {sp.min()*N:.3f}..{sp.max()*N:.3f} p/(g/R)-1 {p/(g/np.sqrt(A/np.pi)) - 1:+.2e}")
print("slopes", [round(float(np.log(P[i][1]/P[i+1][1])/np.log(P[i+1][0]/P[i][0])), 2) for i in range(3)])
print("regular 16-gon with polygon length: force exactly parallel to the area gradient (velocity 0), pressure relative error", 1/np.cos(np.pi/16) - 1, "(n = 24)", 1/np.cos(np.pi/24) - 1)
for N in (24, 36, 48):
    tau = 1.8/N**2; q = .01*tau/N**4; M = round(.25/tau); B = dict(P)[N]; print(f"N {N} stop line q {q:.2e} one step 3q {3*q:.1e} sum {3*q*M:.1e}; energy let in 3 q B M / (B^2/2) = {3*q*M*B/(B*B/2):.3f}")

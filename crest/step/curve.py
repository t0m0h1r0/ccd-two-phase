"""R2 shape curve: X(sigma) = sum_k c_k phi~(sigma - k), periodic with Nc coefficients (complex z = x + i y). phi~ = CCD reconstruction basis (ba.S1)."""
import sys, math, numpy as np
pass
from ba import S1
OFF = np.arange(-2, 4)                    # S1(xi)[:, a] = phi~(xi - OFF[a])
def evalz(c, sig, d=0):
    """c complex (Nc,), sig array -> z^(d)(sig)."""
    Nc = len(c); sig = np.asarray(sig, float); j = np.floor(sig).astype(int); xi = sig - j
    V = S1(xi, d); idx = (j[:, None] + OFF[None, :]) % Nc
    return (V*c[idx]).sum(1)
_g, _w = np.polynomial.legendre.leggauss(16)
def phihat(om):
    """int phi~(s) e^{-i om s} ds, exact to rounding: each unit interval split into K pieces (K ~ |om|/2 + 2), Gauss 16 per piece."""
    om = np.atleast_1d(np.asarray(om, float)); out = np.empty(len(om), complex)
    for i, o in enumerate(om):
        K = int(abs(o)/2) + 2; xi = ((np.arange(K)[:, None] + (_g[None, :] + 1)/2)/K).ravel(); w = np.tile(_w/2, K)/K
        V = S1(xi); out[i] = sum((w*V[:, a]*np.exp(-1j*o*(xi - OFF[a]))).sum() for a in range(6))
    return out
def zhat(c, n):
    """(1/Nc) int_0^Nc z(sigma) e^{-i theta n sigma} dsigma by Gauss 16 per unit interval (exact for low n)."""
    Nc = len(c); th = 2*math.pi/Nc; xi = (_g + 1)/2; w = _w/2
    sig = (np.arange(Nc)[:, None] + xi[None, :]).ravel(); W = np.tile(w, Nc)
    return complex(np.sum(W*evalz(c, sig)*np.exp(-1j*th*n*sig))/Nc)
def area_quad(c, npt=8):
    """(1/2) Im sum over intervals of conj(z) z' by Gauss npt per interval (integrand degree 9: exact for npt >= 5)."""
    Nc = len(c); g, w = np.polynomial.legendre.leggauss(npt); xi = (g + 1)/2; w = w/2
    sig = (np.arange(Nc)[:, None] + xi[None, :]).ravel(); W = np.tile(w, Nc)
    z, zp = evalz(c, sig), evalz(c, sig, 1)
    return 0.5*float(np.sum(W*np.imag(np.conj(z)*zp)))
def area_fourier(c, L=30):
    """pi * sum_n n |z_n|^2 with z_n = c^_n phihat(theta n), theta = 2 pi / Nc (other family: Poisson sum over aliases)."""
    Nc = len(c); th = 2*math.pi/Nc; ch = np.fft.fft(c)/Nc
    n = np.arange(-L*Nc, L*Nc + 1); zn = ch[n % Nc]*phihat(th*n)
    # orientation: z(sigma) = sum z_n e^{i theta n sigma}; area = (1/2) Im int conj(z) z' dsigma = pi * sum n |z_n|^2
    return float(math.pi*np.sum(n*np.abs(zn)**2))

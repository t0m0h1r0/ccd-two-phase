"""Θ の中の 3 つの反復の写し（元：theta.py の one・offset、fastA.py の near）＋読みの行（末尾に印）。字の差は terashi.py が照らす。
one・near は走りの道に入る（同じ計算の写し）。offset は計器の側で別に流し、走りの値は元の関数の物を使う。KI は読みの受け口（keiki.py が差し替える）。"""
import numpy as np
from curve import evalz
from fastA import ev3
class Kara:
    """何もしない受け口"""
    quiet = False
    def one(s, *a): pass
    def offset(s, *a): pass
    def near(s, *a): pass
KI = Kara()
def one(G, e, W, x):
    """unit-time midpoint map of the points x (complex) by psi built from e on G."""
    ds = np.abs(G.d1); ep = (e - (e*ds).sum()/ds.sum())*ds; Fe = np.fft.fft(ep)/G.n; k = np.fft.fftfreq(G.n, 1/G.n); FE = np.zeros_like(Fe); FE[k != 0] = Fe[k != 0]/(1j*k[k != 0]); E0 = np.fft.ifft(FE*G.n).real.mean()
    m = np.concatenate([np.abs(G.z[None, ::4] - x[a:a + 4000, None]).min(1) for a in range(0, len(x), 4000)]) < W*1.2; mem = {}      # band decided once (the map moves points by |e_n| << 0.2 W)
    def u(z):
        o = np.zeros(len(z), complex)
        if not m.any(): return o
        p, d, a, kp = G.near(z[m], mem.get("p")); mem["p"] = p; q = np.abs(d) < W; ex = np.where(q, (1 - np.minimum((d/W)**2, 1))**3, 0); dx = np.where(q, -6*d/W**2*(1 - np.minimum((d/W)**2, 1))**2, 0); g = G.ev(p, 0, Fe).real*ex*a*G.cc/(np.abs(a)**2*(1 + kp*d))*G.cc + G.ev(p, 0, FE).real*dx*G.normal(a); o[m] = -1j*g*1.0; return o
    X = x.copy()
    for _ in range(40):
        Xn = x + u((x + X)/2); ch = np.abs(Xn - X).max(); X = Xn
        if ch < 1e-15: break
    KI.quiet = True  #943+
    KI.one(G, x, X, x + u((x + X)/2) - X, _ + 1, float(ch), bool(ch < 1e-15))  #943+
    KI.quiet = False  #943+
    return X
def offset(G, c):
    """e_n(p): signed normal distance from Gamma* to the spline curve c along the normal of Gamma*."""
    p = np.arange(G.n)*2*np.pi/G.n; n = G.normal(G.d1); sg = np.arange(0, len(c), 1/64); zc = evalz(c, sg); t = sg[np.concatenate([np.abs(zc[None, :] - G.z[a:a + 1000, None]).argmin(1) for a in range(0, G.n, 1000)])]; e = np.zeros(G.n)
    for _ in range(20):
        r = evalz(c, t) - G.z - e*n; T = evalz(c, t, 1); det = -(T.real*n.imag - T.imag*n.real); dt = (-r.real*(-n.imag) + r.imag*(-n.real))/det; de = (T.real*(-r.imag) + T.imag*r.real)/det; t = t + dt; e = e + de
        if np.abs(dt).max() < 1e-13: break
    r_k = evalz(c, t) - G.z - e*n; T_k = evalz(c, t, 1); det_k = -(T_k.real*n.imag - T_k.imag*n.real); de_k = (T_k.real*(-r_k.imag) + T_k.imag*r_k.real)/det_k  #943+
    KI.offset(G, e, de_k, _ + 1, float(np.abs(dt).max()), bool(np.abs(dt).max() < 1e-13))  #943+
    return e
def near(s, z, p0=None):
    if p0 is not None: p = p0.copy()
    else: p = 2*np.pi/s.n*np.concatenate([np.abs(s.z[None, :] - z[a:a + 2000, None]).argmin(1) for a in range(0, len(z), 2000)])
    for _ in range(8):
        q, a, b = ev3(s, p, (0, 1, 2)); q = q - z; dp = (np.conj(q)*a).real/(np.abs(a)**2 + (np.conj(q)*b).real); p = p - np.clip(dp, -.05, .05)
        if np.abs(dp).max() < 1e-15: break
    KI.near(_ + 1, float(np.abs(dp).max()), bool(np.abs(dp).max() < 1e-15))  #943+
    q, a, b = ev3(s, p, (0, 1, 2)); return p, ((np.conj(s.normal(a))*(z - q)).real), a, s.cc*(np.conj(a)*b).imag/np.abs(a)**3

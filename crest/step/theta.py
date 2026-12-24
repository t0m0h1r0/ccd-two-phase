"""Theta (D 7888269474): area-preserving local map that carries the image curve Gamma* = Phi0(Gamma0) onto Gamma(c1). Stream function psi = E(p) chi(d), chi =
(1 - (d/W)^2)^3, dE/ds = e_n - mean, (p, d) = nearest-point parameter and signed normal distance (outward) of Gamma*; unit-time implicit midpoint map; repeated (<= 3) on
the remaining e_n. Gamma* is held as a trigonometric interpolant of n samples."""
import numpy as np
from curve import evalz
class Curve:
    def __init__(s, z):
        s.n = len(z); s.k = np.fft.fftfreq(s.n, 1/s.n); s.k[s.n//2] = 0; s.F = np.fft.fft(z)/s.n; s.z = z; s.d1 = s.ev(np.arange(s.n)*2*np.pi/s.n, 1); s.cc = 1.0 if (np.conj(z)*s.d1).imag.sum() > 0 else -1.0
    def ev(s, p, d=0, F=None):
        F = s.F if F is None else F; j = np.abs(F) > 1e-16*np.abs(F).max(); K = int(np.abs(s.k[j]).max()); e = np.exp(1j*p); c = np.zeros(2*K + 1, complex); m = np.abs(s.k) <= K; np.add.at(c, (s.k[m] + K).astype(int), (F*(1j*s.k)**d)[m])     # modes above roundoff only, Horner in e^{ip}
        o = np.full(len(p), c[-1]);
        for q in c[-2::-1]: o = o*e + q
        return o*np.exp(-1j*K*p)
    def normal(s, d1): return -1j*s.cc*d1/np.abs(d1)
    def near(s, z, p0=None):
        p = p0.copy() if p0 is not None else 2*np.pi/s.n*np.array([np.abs(s.z[None, :] - z[a:a + 2000, None]).argmin(1) for a in range(0, len(z), 2000)][0] if len(z) <= 2000 else np.concatenate([np.abs(s.z[None, :] - z[a:a + 2000, None]).argmin(1) for a in range(0, len(z), 2000)]))
        for _ in range(8):
            q, a, b = s.ev(p) - z, s.ev(p, 1), s.ev(p, 2); dp = (np.conj(q)*a).real/(np.abs(a)**2 + (np.conj(q)*b).real); p = p - np.clip(dp, -.05, .05)
            if np.abs(dp).max() < 1e-15: break
        a, b = s.ev(p, 1), s.ev(p, 2); return p, ((np.conj(s.normal(a))*(z - s.ev(p))).real), a, s.cc*(np.conj(a)*b).imag/np.abs(a)**3
def offset(G, c):
    """e_n(p): signed normal distance from Gamma* to the spline curve c along the normal of Gamma*."""
    p = np.arange(G.n)*2*np.pi/G.n; n = G.normal(G.d1); sg = np.arange(0, len(c), 1/64); zc = evalz(c, sg); t = sg[np.concatenate([np.abs(zc[None, :] - G.z[a:a + 1000, None]).argmin(1) for a in range(0, G.n, 1000)])]; e = np.zeros(G.n)
    for _ in range(20):
        r = evalz(c, t) - G.z - e*n; T = evalz(c, t, 1); det = -(T.real*n.imag - T.imag*n.real); dt = (-r.real*(-n.imag) + r.imag*(-n.real))/det; de = (T.real*(-r.imag) + T.imag*r.real)/det; t = t + dt; e = e + de
        if np.abs(dt).max() < 1e-13: break
    return e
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
    return X
def fit(z, c, W, pts, tol=1e-12, nmax=3):
    """z: samples of Gamma*; pts: list of complex point arrays carried along. Returns moved points and the record of max |e_n|."""
    G = Curve(z); rec = []
    for it in range(nmax + 1):
        e = offset(G, c); rec.append(float(np.abs(e).max()))
        if rec[-1] <= tol or it == nmax: break
        pts = [one(G, e, W, p) for p in pts]; G = Curve(one(G, e, W, G.z))
    return pts, rec
def tools():
    import json, r2move as RM
    out = {}; Nc = 24; c = RM.make_c(Nc, (0.3, 0.2), 24); th = np.arange(512)*2*np.pi/512; ctr = (0.5 + 0.3/24) + 1j*(0.5 + 0.2/24); from curve import area_quad
    A0 = area_quad(c); r = np.random.default_rng(1); P = ctr + (r.random(3000)*.45)*np.exp(2j*np.pi*r.random(3000))
    for eps in (0.0, 1e-3, 5e-3):
        R = np.sqrt(A0/np.pi/(1 + (eps/.25)**2/2)); z = ctr + R*(1 + eps/.25*np.cos(3*th))*np.exp(1j*th); (Q,), rec = fit(z, c, .08, [P]); h = 1e-5; p0 = P[:300]; (a, b, cc, d), _ = fit(z, c, .08, [p0 + h, p0 - h, p0 + 1j*h, p0 - 1j*h]); J = ((a - b)*np.conj(cc - d)).imag/(4*h*h)*-1
        far = np.abs(np.abs(P - ctr) - .25) > .09; out[f"{eps:g}"] = dict(e_n=rec, det_minus_1=float(np.abs(J - 1).max()), far_moved=float(np.abs(Q - P)[far].max()), moved=float(np.abs(Q - P).max()))
    print(json.dumps(out))
if __name__ == "__main__": tools()

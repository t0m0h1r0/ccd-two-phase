"""start shapes and start velocity of the runs of 145_teki_LINES.md (light drop inside: density 1/1000, outside 1). Numbers of the problem only; no step of the scheme.
interp / uneven / equil: curves through given points, and the rest shape next to the unevenly spaced circle. Mode: linear viscous wave of the circle in the unit periodic box, xi ~ e^{st}, sector cos(m theta), m odd."""
import math, numpy as np
from scipy.special import kve
from t4 import pphi, Op
from curve import evalz, area_quad
R, CTR, RL, RH, MU, GAM = .26, np.array([.5473, .5119]), 1e-3, 1., .01, .1; Z0 = CTR[0] + 1j*CTR[1]
S_BOX = -3.51323226 + 9.73412177j; PHI, TH0 = -math.pi/4, .1
NODE = {}
def interp(z):
    """coefficients of the curve through the points z"""
    n = len(z)
    if n not in NODE: NODE[n] = np.stack([pphi(np.arange(n)*1. - m, n) for m in range(n)], 1)
    return np.linalg.solve(NODE[n], z)
def even(n): return interp(Z0 + R*np.exp(2j*np.pi*np.arange(n)/n))
def uneven(n): t = 2*np.pi*np.arange(n)/n; return interp(Z0 + R*np.exp(1j*(t + .02*np.sin(2*t + .7))))
vec = lambda c: np.c_[c.real, c.imag].ravel(); com = lambda v: v[0::2] + 1j*v[1::2]; OPS = {}
def parts(v):
    """gradients of the length, the area, the spacing functionals F_m = (1/2) int (mu_m - mu_{m+1})|X'|^2, and F, area."""
    n = len(v)//2
    if n not in OPS: OPS[n] = Op(com(v))
    o = OPS[n]; Xp = np.c_[o.dP @ v[0::2], o.dP @ v[1::2]]; X = np.c_[o.P @ v[0::2], o.P @ v[1::2]]; sp = np.hypot(*Xp.T); Nv = np.c_[Xp[:, 1], -Xp[:, 0]]; gL, gA, G = np.zeros(2*n), np.zeros(2*n), np.zeros((n, 2*n))
    for q in (0, 1): gA[q::2] = (o.W*Nv[:, q]) @ o.P; gL[q::2] = (o.W*Xp[:, q]/sp) @ o.dP; G[:, q::2] = (o.Dh*(o.W*Xp[:, q])[:, None]).T @ o.dP
    return gL, gA, G, .5*(o.W*sp**2) @ o.Dh, .5*float((o.W*(X*Nv).sum(1)).sum())
def left(c): gL, gA, GF, *_ = parts(vec(c)); J = np.vstack([gA, GF[:-1]]); return float(np.abs(gL - J.T @ np.linalg.lstsq(J.T, gL, rcond=None)[0]).max())      # the force not taken up by area and spacing
def equil(c0):
    """stationary point of the length at fixed area and F_m (theorem S), Newton; the mean of the coefficients is kept."""
    v0 = vec(c0); v = v0; n = len(c0); gL, gA, GF, F0, A0 = parts(v); lam = np.linalg.lstsq(np.vstack([gA, GF[:-1]]).T, gL, rcond=None)[0]; T = np.zeros((2, 2*n)); T[0, 0::2] = 1; T[1, 1::2] = 1
    def res(v, lam): gL, gA, GF, F, A = parts(v); return np.r_[gL - np.vstack([gA, GF[:-1]]).T @ lam, A - A0, (F - F0)[:-1], T @ (v - v0)]
    for _ in range(8):
        r = res(v, lam)
        if np.abs(r).max() < 2e-15: break
        x = np.r_[v, lam]; e = 1e-6; K = np.stack([(res(*np.split(x + e*d, [2*n])) - res(*np.split(x - e*d, [2*n])))/(2*e) for d in np.eye(len(x))], 1); dx = np.linalg.lstsq(K, -r, rcond=1e-11)[0]; v = v + dx[:2*n]; lam = lam + dx[2*n:]
    c = com(v); assert left(c) <= 1e-14, "rest shape not reached"; return c
# ---- lattice sums of the unit square lattice: G4 = Gamma(1/4)^8/(960 pi^2), the others by the recursion of the Weierstrass function with g3 = 0
_c = {2: 3*math.gamma(.25)**8/(960*math.pi**2), 3: 0.}
for _n in range(4, 40): _c[_n] = 3/((2*_n + 1)*(_n - 3))*sum(_c[m]*_c[_n - m] for m in range(2, _n - 1))
GS = {2*n: c/(2*n - 1) for n, c in _c.items()}; NEAR = [a + 1j*b for a in range(-2, 3) for b in range(-2, 3)]
GF = {k: GS.get(k, 0.) - (sum(w**-k for w in NEAR if w).real if k % 4 == 0 else 0.) for k in range(1, 70)}
def lat(n, z):
    """sum over the lattice of (z - w)^-n: near points one by one, far points by their Taylor series (|z| <= .75 against 3)"""
    return sum((z - w)**(-float(n)) for w in NEAR) + (-1)**n*sum(math.comb(n + j - 1, j)*GF[n + j]*z**j for j in range(0, 30) if GF[n + j])
class Mode:
    def __init__(s, MS=tuple(range(1, 24, 2)), sv=S_BOX, box=True, rL=RL, rH=RH, mL=MU, mH=MU, g=GAM, Rr=R, refine=True):
        s.MS, s.box, s.rho, s.mu, s.g, s.R = MS, box, dict(L=rL, H=rH), dict(L=mL, H=mH), g, Rr; s.at(sv)
        if refine: sv = s.root(sv)
        A = s.system(); s.scale = np.abs(A).max(1); B = A/s.scale[:, None]; U, S, V = np.linalg.svd(B); s.sing = S[-2:]; c = V[-1].conj(); t = 2*np.pi*(np.arange(64) + .5)/64; ur = (s.basis("L", Rr*np.exp(1j*t)) @ c[:2*len(MS)]); ur = ur[1]*np.cos(t) + ur[2]*np.sin(t); xi = np.array([2*(np.cos(m*t) @ ur)/64/sv for m in MS]); c = c/xi[MS.index(3)]; s.c = c; s.eta = xi/xi[MS.index(3)]; s.residual = float(np.abs(B @ c).max()/np.abs(c).max())
    def at(s, sv): s.s, s.kL2, k = sv, sv*s.rho["L"]/s.mu["L"], np.sqrt(sv*s.rho["H"]/s.mu["H"] + 0j); s.kH = k if k.real > 0 else -k
    def det(s, sv, l0=None): s.at(sv); A = s.system(); d, l = np.linalg.slogdet(A/np.abs(A).max(1)[:, None]); return d*np.exp(l - (l0 or 0.)), l
    def root(s, a):
        """the wave number s next to a (secant on the determinant)"""
        l0 = s.det(a*(1 + 1e-4))[1]; b = a*(1 + 1e-4); fa, fb = s.det(a, l0)[0], s.det(b, l0)[0]
        for _ in range(40):
            if fb == fa: break
            a, fa, b = b, fb, b - fb*(b - a)/(fb - fa); fb = s.det(b, l0)[0]
            if abs(b - a) < 1e-14*abs(b): break
        s.at(b); return b
    def basis(s, ph, z):
        """phi (pressure = -rho s phi), u, v, ux, uy, vx, vy of every basis function of one phase at z (from the centre): array (7, points, functions)"""
        z = np.asarray(z, complex); o = []; R = s.R
        def an(f, d, dd, k=1.): o.append([k*f.real, k*d.real, -k*d.imag, k*dd.real, -k*dd.imag, -k*dd.imag, -k*dd.real])      # f = phi + i psi, u - iv = f'
        if ph == "L":
            for m in s.MS: q = lambda n: z**max(n, 0)/R**m; an(q(m), m*q(m - 1), m*(m - 1)*q(m - 2))
            x, y, t = z.real, z.imag, np.abs(z)**2; a = s.kL2/4
            for m in s.MS:           # (I_m - its first term): psi = S(r^2) Im (z/R)^m
                k = [math.factorial(m)/(math.factorial(j)*math.factorial(m + j)) for j in range(12)]; n0 = a*R*R; S0 = sum(k[j]*a**j*t**j for j in range(1, 12))/n0; S1 = sum(k[j]*a**j*j*t**(j - 1) for j in range(1, 12))/n0; S2 = sum(k[j]*a**j*j*(j - 1)*t**(j - 2) for j in range(2, 12))/n0
                f, d, dd = z**m/R**m, m*z**(m - 1)/R**m, m*(m - 1)*z**max(m - 2, 0)/R**m; p, px, py, pxx, pxy = f.imag, d.imag, d.real, dd.imag, dd.real; fx, fy = 2*x*S1*p + S0*px, 2*y*S1*p + S0*py
                xx = (2*S1 + 4*x*x*S2)*p + 4*x*S1*px + S0*pxx; yy = (2*S1 + 4*y*y*S2)*p + 4*y*S1*py - S0*pxx; xy = 4*x*y*S2*p + 2*x*S1*py + 2*y*S1*px + S0*pxy; o.append([-f.real/n0, fy, -fx, xy, yy, -xx, -xy])
        else:
            for m in s.MS:
                f, d, dd = (lat(m, z), -m*lat(m + 1, z), m*(m + 1)*lat(m + 2, z)) if s.box else (z**(-float(m)), -m*z**(-m - 1.), m*(m + 1)*z**(-m - 2.))
                if m == 1 and s.box: f, d = f - np.pi*z, d - np.pi
                an(f, d, dd, R**m)
            k = s.kH; W = NEAR if s.box else [0.]; F = {}
            for w in W:
                q = z - w; rho = np.abs(q); e = q/rho; a = k*rho; top = max(s.MS) + 2; g = np.exp(k*(R - rho)); K = [kve(0, a)*g, kve(1, a)*g]; en = np.ones_like(e)
                for n in range(1, top): K.append(K[n - 1] + 2*n/a*K[n])      # upward recurrence, stable for K
                for n in range(top + 1): F[n] = F.get(n, 0) + K[n]*en; F[-n] = F.get(-n, 0) + K[n]*en.conj() if n else F[0]; en = en*e
            for m in s.MS:
                K0 = kve(m, k*R); f = lambda u: (F[m + u] - F[-m + u])/2j/K0; dp, dm, pp, mm, la = -k*f(1), -k*f(-1), k*k*f(2), k*k*f(-2), k*k*f(0); fx, fy = (dp + dm)/2, (dp - dm)/2j; xx, yy, xy = (pp + mm + 2*la)/4, (2*la - pp - mm)/4, (pp - mm)/4j; o.append([0*fx, fy, -fx, xy, yy, -xx, -xy])
        return np.array(o).transpose(1, 2, 0)
    def system(s, q=96):
        t = 2*np.pi*(np.arange(q) + .5)/q; z = s.R*np.exp(1j*t); co, si = np.cos(t)[:, None], np.sin(t)[:, None]; C, S = np.array([np.cos(m*t) for m in s.MS])*2/q, np.array([np.sin(m*t) for m in s.MS])*2/q; out = []; n2 = np.array(s.MS)**2 - 1.
        for ph, sg in (("L", -1), ("H", 1)):
            p, u, v, ux, uy, vx, vy = s.basis(ph, z); mu = s.mu[ph]; ur, ut = u*co + v*si, v*co - u*si; a, b, c = 2*mu*ux, mu*(uy + vx), 2*mu*vy; rr = a*co*co + 2*b*co*si + c*si*si; rt = (c - a)*co*si + b*(co*co - si*si); N = s.rho[ph]*s.s*p + rr
            out.append(sg*np.vstack([C @ ur, S @ ut, S @ rt, C @ N - (0 if ph == "L" else 1)*s.g/s.R**2*n2[:, None]*(C @ ur)/s.s]))
        return np.hstack(out)
    def field(s, ph, z): n = 2*len(s.MS); return s.basis(ph, z) @ (s.c[:n] if ph == "L" else s.c[n:])      # complex amplitude of (phi, u, v, ux, uy, vx, vy), xi_3 = 1
    def tilted(s, ph, z):
        """crest turned by TH0: cos(3 TH0) (mode) - sin(3 TH0) (mode turned by 90 degrees); complex (u, v)"""
        z = np.asarray(z, complex); a = s.field(ph, z); b = s.field(ph, z/1j); c3, s3 = math.cos(3*TH0), math.sin(3*TH0); return c3*a[1] - s3*(-b[2]), c3*a[2] - s3*b[1]
    def velocity(s, ph, x, y, eps, t=0.):
        """velocity of one phase at points of the box (its own periodic image next to the centre), amplitude eps R"""
        dx, dy = (np.asarray(x) - CTR[0] + .5) % 1 - .5, (np.asarray(y) - CTR[1] + .5) % 1 - .5; u, v = s.tilted(ph, dx + 1j*dy); a = eps*s.R*np.exp(1j*PHI + s.s*t); return (a*u).real, (a*v).real
    def radius(s, th, eps, t=0.):
        a = eps*np.exp(1j*PHI + s.s*t); g = lambda q: sum(e*np.cos(m*q) for m, e in zip(s.MS, s.eta)); return s.R*(1 + (a*(math.cos(3*TH0)*g(th) - math.sin(3*TH0)*g(th - np.pi/2))).real)
    def curve(s, n, eps, t=0.): th = 2*np.pi*np.arange(n)/n; return interp(Z0 + s.radius(th, eps, t)*np.exp(1j*th))
def amp(t): return (np.exp(1j*PHI + S_BOX*np.asarray(t))).real      # the answer a(t)
def start(name, n):
    """(curve coefficients, velocity(phase, x, y) or None)"""
    if name in ("S0", "S1", "S2"): return {"S0": even, "S2": uneven, "S1": lambda n: equil(uneven(n))}[name](n), None
    eps = {"W": .002, "Wp": .01}[name]; M = Mode(); assert M.residual < 1e-10; return M.curve(n, eps), lambda ph, x, y: M.velocity(ph, x, y, eps)

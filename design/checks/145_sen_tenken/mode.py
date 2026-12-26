"""V-145-sen: linear shape modes of one drop/bubble (radius R) in the periodic unit box, two viscous fluids, time factor exp(s t).
Own derivation (written before reading the author's text and scripts).  Each phase: u = grad(phi) + (d_y chi, -d_x chi), lap phi = 0, lap chi = k^2 chi, k^2 = s rho/mu, p = -rho s phi.
x-like odd modes: phi ~ cos(m th), chi ~ sin(m th), m = 1, 3, 5, ...  Interface rows are exact in m.  Box: by the parity the period conditions become, on x = 1/2: v = 0, p = 0;
on y = 1/2: v = 0, d_y u = 0 (collocation, least squares).  Box "none": decaying terms only.  Root: F(s) = normal-stress row of the mode n with eta_n = 1."""
import sys, numpy as np
def ive(m, z):
    """I_m(z) exp(-Re z): downward (Miller) recurrence, normalised by e^z = I_0 + 2 sum I_j."""
    z = np.atleast_1d(np.asarray(z, complex)); J = int(abs(m) + 40 + 2*np.abs(z).max()); a, b, S, out = 0*z, 0*z + 1e-280, 0*z, 0*z
    for j in range(J, 0, -1):
        if j == abs(m): out = b.copy()
        S = S + 2*b; a, b = b, a + 2*j/z*b; big = np.abs(b) > 1e200; f = np.where(big, 1e-200, 1.); a, b, S, out = a*f, b*f, S*f, out*f
    if m == 0: out = b
    return out/(S + b)*np.exp(1j*z.imag)
def kve(m, z):
    """K_m(z) exp(z): trapezoid rule for int exp(-z (cosh t - 1)) cosh(j t) dt, j = 0, 1, then the upward recurrence."""
    z = np.atleast_1d(np.asarray(z, complex)); t = np.linspace(0, 9, 1801); w = np.full(len(t), t[1]); w[0] /= 2; e = np.exp(-z[:, None]*(np.cosh(t) - 1)); a, b = e @ w, e @ (w*np.cosh(t))
    if m == 0: return a
    for j in range(1, abs(m)): a, b = b, a + 2*j/z*b
    return b
def IK(m, z, z0, f):
    """f = ive or kve, scaled to 1 at z0; value and first two derivatives in z (order m)."""
    if f is ive: g = lambda j: ive(j, z)/ive(m, z0)*np.exp(z.real - z0.real); d1 = (g(m-1) + g(m+1))/2
    else: g = lambda j: kve(j, z)/kve(m, z0)*np.exp(z0 - z); d1 = -(g(m-1) + g(m+1))/2
    v = g(m); return v, d1, (1 + m*m/z**2)*v - d1/z
def fields(kind, m, r, R, k):
    """radial parts: ur (cos), ut (sin), dr ur, dr ut, phi, for one basis function."""
    if kind in ("p+", "p-"):
        q = m if kind == "p+" else -m; f = (r/R)**q; return q*f/r, -m*f/r, q*(q-1)*f/r**2, -m*(q-1)*f/r**2, f
    v, d, dd = IK(m, k*r + 0j, k*R + 0j, ive if kind == "I" else kve); d, dd = k*d, k*k*dd                     # chi = v sin(m th): ur = m v/r cos, ut = -v' sin
    return m*v/r, -d, m*(d/r - v/r**2), -dd, 0*v
def F(s, n=3, R=.26, rin=1e-3, rout=1., muin=.01, muout=.01, g=.1, M=12, box=True, nc=60, full=False):
    """For each m the interface rows are solved exactly for (outer decaying 2, inner 2, eta), given the two outer growing terms; for m = n eta = 1 is given and the normal-stress row is F."""
    ms = [n] if not box else list(range(1, 2*M, 2)); ko, ki = np.sqrt(s*rout/muout), np.sqrt(s*rin/muin); one = np.array([R]); D = R if not box else np.sqrt(.5)
    def row(m, side, kind):
        rho, mu, k, sg = (rout, muout, ko, 1) if side == "o" else (rin, muin, ki, -1); ur, ut, dur, dut, ph = (x[0] for x in fields(kind, m, one, R, k)); return np.array([sg*ur, sg*ut, sg*mu*(dut - ut/R - m*ur/R)*R, ur if side == "i" else 0, sg*(rho*s*ph + 2*mu*dur)*R])
    loc = {}
    for m in ms:
        U = np.array([row(m, "o", "p-"), row(m, "o", "K"), row(m, "i", "p+"), row(m, "i", "I"), [0, 0, 0, -s, -g*(m*m - 1)/R]]).T; Gm = -np.array([row(m, "o", "p+"), row(m, "o", "I")]).T; sc = np.abs(U).max(0)
        if m != n: loc[m] = (np.linalg.solve(U/sc, Gm)/sc[:, None], np.zeros(5), None)
        else: V = np.linalg.solve(U[:4, :4]/sc[:4], np.c_[Gm[:4], -U[:4, 4]])/sc[:4, None]; nr = U[4, :4] @ V + np.r_[-Gm[4], U[4, 4]]; loc[m] = (np.vstack([V[:, :2], [0, 0]]), np.r_[V[:, 2], 1], nr)
    if not box: return loc[n][2][2]
    w = (1 - np.cos((np.arange(nc) + .5)*np.pi/nc))/4; X = np.r_[np.full(nc, .5), w]; Y = np.r_[w, np.full(nc, .5)]; r = np.hypot(X, Y); t = np.arctan2(Y, X); c, sn = np.cos(t), np.sin(t); E = np.arange(2*nc) < nc
    def brow(kind, m):
        ur, ut, dur, dut, ph = fields(kind, m, r, R, ko); C, S = np.cos(m*t), np.sin(m*t); v = ur*C*sn + ut*S*c; dr = dur*C*c - dut*S*sn; dt = -m*ur*S*c - ur*C*sn - m*ut*C*sn - ut*S*c; return np.r_[v, np.where(E, s*ph*C if kind[0] == "p" else 0*v, (sn*dr + c/r*dt)*R)]
    A, b = [], 0
    for m in ms:
        P, q, _ = loc[m]; bm, bk = brow("p-", m), brow("K", m); b = b + bm*q[0] + bk*q[1]
        for i, kind in enumerate(("p+", "I")): A.append(brow(kind, m) + bm*P[0, i] + bk*P[1, i])
    A = np.array(A).T; sc = np.abs(A).max(0); x = np.linalg.lstsq(A/sc, -b, rcond=1e-14)[0]; res = np.abs(A/sc @ x + b).max(); x = x/sc; j = 2*ms.index(n); f = loc[n][2][:2] @ x[j:j+2] + loc[n][2][2]
    return (f, res, {m: (loc[m][0][4] @ x[2*i:2*i+2] if m != n else 1.) for i, m in enumerate(ms)}) if full else f
def root(s0, **kw):
    a, b = s0, s0*(1 + 1e-3); fa, fb = F(a, **kw), F(b, **kw)
    for _ in range(60):
        c = b - fb*(b - a)/(fb - fa); a, fa, b = b, fb, c; fb = F(b, **kw)
        if abs(b - a) < 1e-11*abs(b): break
    return b
if __name__ == "__main__":
    lamb = lambda n, R=.26, g=.1, ri=1e-3, ro=1.: np.sqrt(n*(n*n - 1)*g/((ri + ro)*R**3))
    print("Lamb inviscid, no box, n=3", lamb(3))
    s = root(-2 + 10j, box=False, muin=1e-7, muout=1e-7); print("tool: mu=1e-7, no box", s)
    s = root(-2 + 10j, box=False); print("viscous, no box", s)
    for M in (6, 9, 12, 15, 18, 21):
        s = root(-3 + 10j, M=M, nc=5*M); f, res, eta = F(s, M=M, nc=5*M, full=True); print("viscous, box, M", M, s, "res %.1e" % res, "eta1 %.3g eta5 %.3g" % (abs(eta[1]), abs(eta[5])))

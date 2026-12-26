"""V-145-sen: start shapes and start velocity of start145.py against an own eigenform (145_sen_tenken/mode.py: Fourier rows on the circle, least squares on the sides of the box; no lattice sums) and own spline (145_sen_tenken/still.py).
usage: check_start.py   with the environment of go145.sh (PYTHONPATH: crest/step, stop_tau_h4, 145_teki_run)"""
import sys, os, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../145_sen_tenken")
import mode as MO, start145 as ST
from math import comb, factorial
n = [0, 0]
def say(t, ok, v=""): n[0] += bool(ok); n[1] += 1; print("ok " if ok else "NO ", t, v)
R, G, RI, RO, MU, C = .26, .1, 1e-3, 1., .01, (.5473, .5119); s = MO.root(-3.5 + 9.7j, M=15, nc=75)
def own_mode(M=20, nc=110):
    """coefficients of the own eigenform, eta_3 = 1"""
    ms = list(range(1, 2*M, 2)); ko, ki = np.sqrt(s*RO/MU), np.sqrt(s*RI/MU); one = np.array([R])
    def row(m, side, kind): rho, mu, k, sg = (RO, MU, ko, 1) if side == "o" else (RI, MU, ki, -1); ur, ut, dur, dut, ph = (x[0] for x in MO.fields(kind, m, one, R, k)); return np.array([sg*ur, sg*ut, sg*mu*(dut - ut/R - m*ur/R)*R, ur if side == "i" else 0, sg*(rho*s*ph + 2*mu*dur)*R])
    loc = {}
    for m in ms:
        U = np.array([row(m, "o", "p-"), row(m, "o", "K"), row(m, "i", "p+"), row(m, "i", "I"), [0, 0, 0, -s, -G*(m*m - 1)/R]]).T; Gm = -np.array([row(m, "o", "p+"), row(m, "o", "I")]).T; sc = np.abs(U).max(0)
        if m != 3: loc[m] = np.linalg.solve(U/sc, Gm)/sc[:, None], np.zeros(5)
        else: V = np.linalg.solve(U[:4, :4]/sc[:4], np.c_[Gm[:4], -U[:4, 4]])/sc[:4, None]; loc[m] = np.vstack([V[:, :2], [0, 0]]), np.r_[V[:, 2], 1]
    w = (np.arange(nc) + .5)/nc/2; X, Y = np.r_[np.full(nc, .5), w], np.r_[w, np.full(nc, .5)]; E = np.arange(2*nc) < nc
    def b(kind, m):
        _, v, p = polar(kind, m, X + 1j*Y, ko); r, t = np.hypot(X, Y), np.arctan2(Y, X); ur, ut, dur, dut, _ = MO.fields(kind, m, r, R, ko); c, sn, C_, S_ = np.cos(t), np.sin(t), np.cos(m*t), np.sin(m*t); dr = dur*C_*c - dut*S_*sn; dt = -m*ur*S_*c - ur*C_*sn - m*ut*C_*sn - ut*S_*c; return np.r_[v, np.where(E, s*p, (sn*dr + c/r*dt)*R)]
    A, r = [], 0
    for m in ms:
        P, q = loc[m]; bm, bk = b("p-", m), b("K", m); r = r + bm*q[0] + bk*q[1]; A += [b(k, m) + bm*P[0, i] + bk*P[1, i] for i, k in enumerate(("p+", "I"))]
    A = np.array(A).T; sc = np.abs(A).max(0); x = np.linalg.lstsq(A/sc, -r, rcond=1e-14)[0]; res = np.abs(A/sc @ x + r).max(); x = x/sc; o = {}
    for i, m in enumerate(ms): y = loc[m][0] @ x[2*i:2*i + 2] + loc[m][1]; o[m] = dict(out=[("p+", x[2*i]), ("I", x[2*i + 1]), ("p-", y[0]), ("K", y[1])], inn=[("p+", y[2]), ("I", y[3])], eta=y[4])
    return o, (ko, ki), res
def polar(kind, m, z, k):
    r, t = np.abs(z), np.angle(z); ur, ut, _, _, ph = MO.fields(kind, m, r, R, k); a, b = ur*np.cos(m*t), ut*np.sin(m*t); return a*np.cos(t) - b*np.sin(t), a*np.sin(t) + b*np.cos(t), ph*np.cos(m*t) if kind[0] == "p" else 0*a
MODE, K, res = own_mode()
def straight(ph, z):
    u = v = 0
    for m, q in MODE.items():
        for kind, c in q["out" if ph == "H" else "inn"]: a, b, _ = polar(kind, m, z, K[ph == "L"]); u, v = u + c*a, v + c*b
    return u, v
def own_velocity(ph, x, y, eps):
    """crest cos 3(theta - .1) = cos(.3) cos 3 theta + sin(.3) sin 3 theta; the wave with sin 3 theta is the first one turned by +90 degrees, times -1 (cos 3(theta - pi/2) = -sin 3 theta)"""
    z = (np.asarray(x) - C[0]) + 1j*(np.asarray(y) - C[1]); a = straight(ph, z); b = straight(ph, z/1j); u = np.cos(.3)*a[0] - np.sin(.3)*(-b[1]); v = np.cos(.3)*a[1] - np.sin(.3)*b[0]; f = eps*R*np.exp(-1j*np.pi/4); return (f*u).real, (f*v).real
M = ST.Mode(); print("s own", s, " start145", M.s, " residual on the sides %.1e" % res); say("s", abs(M.s/s - 1) < 1e-7); say("eta 1, 5, 7", max(abs(MODE[m]["eta"] - M.eta[M.MS.index(m)]) for m in (1, 5, 7)) < 1e-6, [f"{complex(MODE[m]['eta']):.6f}" for m in (1, 5, 7)])
pts = {"L": [(1e-3, 0.), (.1, .05), (-.17, .12), (.02, -.24)], "H": [(.27, .03), (-.2, .25), (.45, .1), (-.49, -.48), (.05, -.38)]}
for ph, P in pts.items():
    for dx, dy in P:
        a = np.array(own_velocity(ph, [C[0] + dx], [C[1] + dy], .002)).ravel(); b = np.array(M.velocity(ph, [C[0] + dx], [C[1] + dy], .002)).ravel(); say(f"{ph} at centre + ({dx}, {dy}): own {a[0]:+.7e} {a[1]:+.7e}", np.abs(a - b).max() < 2e-6*abs(.002*R*s), "difference / (eps R |s|) %.1e" % (np.abs(a - b).max()/abs(.002*R*s)))
t = .1; z = R*np.exp(1j*t); un = lambda ph: (lambda q: float(q[0][0]*np.cos(t) + q[1][0]*np.sin(t)))(M.velocity(ph, [C[0] + z.real], [C[1] + z.imag], .002)); want = .002*R*(s*np.exp(-1j*np.pi/4)).real
th = 2*np.pi*(np.arange(64) + .5)/64; Z = R*np.exp(1j*th); u, v = M.velocity("H", C[0] + Z.real, C[1] + Z.imag, .002); q = 2*np.mean((u*np.cos(th) + v*np.sin(th))*np.cos(3*(th - .1))); say("3-crest part of the normal speed = eps R Re(s e^{-i pi/4}) > 0 (the crest still moves out)", abs(q/want - 1) < 1e-6 and want > 0, f"{q:.6e} {want:.6e}")
c = M.curve(16, .002); r = np.abs(ST.evalz(c, np.arange(16.)) - ST.Z0)/R - 1; tn = 2*np.pi*np.arange(16)/16; g = lambda q: sum(MODE[m]["eta"]*np.cos(m*q) for m in MODE); sh = .002*(np.exp(-1j*np.pi/4)*(np.cos(.3)*g(tn) - np.sin(.3)*g(tn - np.pi/2))).real; say("curve of W through the nodes: radius of the own eigenform", np.abs(r - sh).max() < 1e-9, f"{np.abs(r - sh).max():.1e}, first node {r[0]:.6e}")
# still shapes with an own spline
def bs0(x, k, d): return sum((-1)**j*comb(k + 1, j)*np.where(x + (k + 1)/2 - j > 0, (x + (k + 1)/2 - j)**(k - d), 0) for j in range(k + 2))/factorial(k - d)
def bs(x, k, d): y = -np.abs(x); return np.where(x > 0, (-1)**d, 1)*np.where(y > -(k + 1)/2, bs0(np.maximum(y, -(k + 1)/2), k, d), 0.)
phi = lambda x, d=0: bs(x, 5, d) + bs(x, 5, d + 2)/60
def per(x, m, d=0): return sum(phi(np.subtract.outer(x, np.arange(m)) + m*q, d) for q in (-1, 0, 1))
gx, gw = np.polynomial.legendre.leggauss(25)
for N in (24, 36):
    m = 2*N//3; k = np.arange(m); c0 = ST.start("S0", m)[0]; c2 = ST.start("S2", m)[0]; c1 = ST.start("S1", m)[0]; tk = 2*np.pi*k/m; at = per(k*1., m); say(f"N {N}: S0 and S2 pass through the points of the table", max(np.abs(at @ c0 - ST.Z0 - R*np.exp(1j*tk)).max(), np.abs(at @ c2 - ST.Z0 - R*np.exp(1j*(tk + .02*np.sin(2*tk + .7)))).max()) < 1e-14)
    x = ((np.arange(2*m)[:, None] + (gx + 1)/2)/2).ravel(); w = np.tile(gw/4, 2*m); P, D = per(x, m), per(x, m, 1); mu = per(x - .5, m); dm = mu - np.roll(mu, -1, 1)
    def q(c): X, Xp = P @ c, D @ c; sp = np.abs(Xp); Nv = -1j*Xp; j = lambda f, B: np.r_[(w*f.real) @ B, (w*f.imag) @ B]; return w @ sp, .5*(w @ (np.conj(X)*Xp).imag), .5*(w*sp**2) @ dm, j(Xp/sp, D), j(Nv, P), np.array([j(dm[:, i]*Xp, D) for i in range(m)])
    L, A, F, gL, gA, gF = q(c1); L2, A2, F2, hL, hA, hF = q(c2); left = lambda gL, gA, gF: np.abs(gL - np.c_[gA, gF.T] @ np.linalg.lstsq(np.c_[gA, gF.T], gL, rcond=1e-12)[0]).max(); say(f"N {N}: S1 rests (own operators): force left {left(gL, gA, gF):.1e} (S2: {left(hL, hA, hF):.2e}); area and spacing of S2 kept", left(gL, gA, gF) < 1e-14 and abs(A/A2 - 1) < 1e-14 and np.abs(F - F2).max() < 1e-14 and abs((c1 - c2).mean()) < 1e-15, f"largest move / R {np.abs(P @ (c1 - c2)).max()/R:.1e}")
print(f"{n[0]}/{n[1]}")

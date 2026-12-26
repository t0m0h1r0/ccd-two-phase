"""exact solution of the ladder stage "circle, density ratio 1, shape unchanged" (D1 #685 8071340017 s2): u(x, t) = A u_TG(x - x0 - V t, t) + V, both phases alike (density 1, viscosity .01), no outer force; the interface is carried by u. The four functions of r3o2 / r3t that know the exact flow are replaced; the force of the scheme is untouched (at density and viscosity ratio 1 only sigma kappa of the exactly carried curve is left in it).
env AMP, VX, VY, X0, Y0. AMP = 1, V = 0, x0 = 0: the former problem, bit for bit."""
import os, numpy as np, r3t as T
D, T3 = T.D, T.D.T3; E = os.environ; V = np.array([float(E["VX"]), float(E["VY"])]); X0 = np.array([float(E["X0"]), float(E["Y0"])]); D.A = float(E["AMP"]); _u, _trace = D.u_tg, D.trace
def off(t): return X0 + V*t
def uref(x, y, t): o = off(t); u, v = _u(x - o[0], y - o[1], t); return u + V[0], v + V[1]
def trace(z, a, b): p, q = off(a), off(b); return _trace(z - (p[0] + 1j*p[1]), a, b) + (q[0] + 1j*q[1])           # in the frame that moves with V the flow is the former one
def kin_exact(z, t): assert D.r == 1.; return (D.A*D.amp(t))**2/4 + float(V @ V)/2
def gradm(Pm, ym):
    S = Pm["S"]; t = D.STAGE["t"]; o = off(t); e = D.A*D.amp(t); K = D.K
    for p in "LH": x, z, w = S.pts[p]; _, _, ux, uy, vx, vy, cols = S.evalv(p, x, z, grads=True); q = ym[cols]; f = lambda a: (a*q).sum(1); X, Z = x - o[0], z - o[1]; a, b = e*K*np.cos(K*X)*np.cos(K*Z), e*K*np.sin(K*X)*np.sin(K*Z); T.GR[p] = float(w @ ((f(ux) - a)**2 + (f(uy) + b)**2 + (f(vx) - b)**2 + (f(vy) + a)**2))
def install(): D.uref = T3.uref = uref; D.trace = trace; D.kin_exact = kin_exact; T.gradm = gradm

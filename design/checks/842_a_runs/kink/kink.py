"""Problem of TABLE_KINK.md (E 5db5d403): a turning drop carried by U; the velocity gradient jumps at the interface because the viscosity does (tangential stress continuous). Laid over r3o2 before D.setup(); the scheme is not touched, only the problem: uref, force, trace, kin_exact, and the exact gradient of the record.
V_a = A(t) r g_a(r), g_L = w + b_L (r^2 - R^2), g_H = (w + b_H (r^2 - R^2)) chi(r); A = exp(-4t), w = 4, b_L = w/R^2, b_H = b_L mu_L/mu_H; chi = 1 - S((r - R2)/(r1 - R2)), S of degree 13 with 6 zero derivatives at both ends.
Body force along e_theta in BOTH phases: f = rho dV/dt - mu (V'' + V'/r - V/r^2) = r A [-4 rho g - mu (g'' + 3 g'/r)]. No load on the interface besides the surface tension.
The record functions of r3o2 ask for the exact velocity without the phase: r <= R gives L (points between the two interfaces: a set of width ~ the interface error). The force is taken per phase of the computed configuration."""
import numpy as np
from numpy.polynomial import Polynomial as Po
R, R2, R1, W, LAM, UV = .26, .32, .45, 4., 4., np.array([.6, .8]); X0 = np.array([.5473, .5119])
_d = Po([0, 1])**6*Po([1, -1])**6; _S = _d.integ(); _n = _S(1.); _S, _S1, _S2 = _S/_n, _d/_n, _d.deriv()/_n; bL = W/R**2; MU = RHO = None; NOH = False
bH = lambda: bL*MU["L"]/MU["H"]
amp = lambda t: np.exp(-LAM*t)
def rel(x, y, t): return tuple((np.asarray(v, float) - X0[i] - UV[i]*t + .5) % 1. - .5 for i, v in enumerate((x, y)))
def g(ph, r2):
    """g, g'/r, g'' as functions of r^2"""
    b = bL if ph == "L" else bH(); q = W + b*(r2 - R**2); q1 = np.full_like(r2, 2*b); q2 = q1
    if ph == "L": return q, q1, q2
    r = np.sqrt(np.maximum(r2, 1e-300)); L = R1 - R2; s = np.clip((r - R2)/L, 0, 1); c, c1, c2 = 1 - _S(s), -_S1(s)/L, -_S2(s)/L**2
    return q*c, q1*c + q*c1/np.maximum(r, .1), q2*c + 2*(2*b*r)*c1 + q*c2
def vel(ph, x, y, t): a, b = rel(x, y, t); q = amp(t)*g(ph, a*a + b*b)[0]; return -q*b + UV[0], q*a + UV[1]
def uref(x, y, t): a, b = rel(x, y, t); i = a*a + b*b <= R*R; l, h = vel("L", x, y, t), vel("H", x, y, t); return np.where(i, l[0], h[0]), np.where(i, l[1], h[1])
def body(ph, x, y, t): a, b = rel(x, y, t); q, p, s = g(ph, a*a + b*b); f = amp(t)*(-LAM*RHO[ph]*q - MU[ph]*(s + 3*p)); return -f*b, f*a
def acc(ph, x, y, t): a, b = rel(x, y, t); q = g(ph, a*a + b*b)[0]*amp(t); return LAM*q*b - q*q*a, -LAM*q*a - q*q*b      # material derivative
def grad(ph, x, y, t): a, b = rel(x, y, t); q, p, _ = g(ph, a*a + b*b); A = amp(t); return -A*p*a*b, -A*(q + p*b*b), A*(q + p*a*a), A*p*a*b      # u_x, u_y, v_x, v_y
def force(Pm, t):
    S = Pm["S"]; m = np.zeros(S.ndof)
    for ph in "LH":
        if NOH and ph == "H": continue
        x, y, w = S.pts[ph][:3]; u, v, cols = S.evalv(ph, x, y); f = body(ph, x, y, t); np.add.at(m, cols, (u*f[0][:, None] + v*f[1][:, None])*w[:, None])
    return m
def trace(z, t0, t1): return z + (t1 - t0)*(UV[0] + 1j*UV[1])
_gq = np.polynomial.legendre.leggauss(40)
def kin_exact(z, t):
    def part(ph, a, b): r = a + (b - a)*(_gq[0] + 1)/2; return RHO[ph]*np.pi*float((_gq[1]*(b - a)/2) @ (r*(amp(t)*r*g(ph, r*r)[0])**2))
    return part("L", 0., R) + part("H", R, R2) + part("H", R2, R1) + (UV @ UV)/2*(RHO["L"]*np.pi*R**2 + RHO["H"]*(1 - np.pi*R**2))
def install(T):
    global MU, RHO
    D = T.D; MU, RHO = {"L": D.muL, "H": D.muH}, {"L": D.rL, "H": D.rH}; D.uref, D.force, D.trace, D.kin_exact = uref, force, trace, kin_exact; meas0 = D.meas
    def gradm(Pm, ym):
        S = Pm["S"]
        for p in "LH": x, z, w = S.pts[p]; _, _, *d, cols = S.evalv(p, x, z, grads=True); q = ym[cols]; e = grad(p, x, z, D.STAGE["t"]); T.GR[p] = float(w @ sum(((d[i]*q).sum(1) - e[i])**2 for i in range(4)))
    T.gradm = gradm
    def meas(P, y, t, z):      # the record, and the error of the heavy phase split at R2 (absolute L2 and the largest value)
        o = meas0(P, y, t, z); S = P["S"]; x, zz, w = S.pts["H"]; u, v, _ = D.T3.vel(S, "H", y, x, zz); e = vel("H", x, zz, t); d2 = (u - e[0])**2 + (v - e[1])**2; a, b = rel(x, zz, t); far = a*a + b*b >= R2**2
        for n, i in (("near", ~far), ("far", far)): o["e_H_" + n] = [float(np.sqrt(w[i] @ d2[i])), float(np.sqrt(d2[i].max()))]
        return o
    D.meas = meas

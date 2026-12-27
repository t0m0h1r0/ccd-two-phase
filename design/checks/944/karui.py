"""#944: two solvable reductions of the step of note 190 (section 7) for the viscosity-kink problem. No run record is read; only the public numbers of the problem.
A "swirl": U = 0, m = 0 swirl V(r,t).  All vectors are tangential; the radial (gradient) part of 2 y_m - y_0 is orthogonal to the space and drops.
   half map: angle 2 atan(tau V0/4r), full map: 2 atan(tau V_m/2r), radius kept.  Stage curve: radius sqrt(R^2 + (tau V(R)/2)^2).  End curve: radius R (area).
B "slab": plane layer |eta| < R of light fluid, u(y,t) along x, carried across the fixed grid with the normal speed Un.  Stage curve exact (Un constant).
Space of both: u = psi', psi = sum psi_j phi~(y/h - j), outer nodes tied by the degree 5 Lagrange extrapolation, [u] = 0 at the interface(s).
phi~ = B5 + B5''/60.  usage: karui.py CASE TAG"""
import sys, json, numpy as np
from math import comb, factorial
R, W, LAM, TE = .26, 4., 4., .075; R2, R1 = .32, .45
RHO = dict(L=1e-3, H=1.); MU = dict(L=1e-4, H=1e-2)
def bs(n, x, d):
    """centred B-spline of degree n, d-th derivative; evaluated on -|x| (few terms, no loss of digits)."""
    a = -np.abs(x); o = 0*a
    for k in range((n + 1)//2 + 1): t = a + (n + 1)/2 - k; o += (-1)**k*comb(n + 1, k)*np.where(t > 0, np.maximum(t, 0)**(n - d), 0)/factorial(n - d)
    return o*np.where(x > 0, (-1.)**d, 1.)
def phi(x, d): return bs(5, x, d) + (bs(3, x + 1, d) - 2*bs(3, x, d) + bs(3, x - 1, d))/60
def gl(n, _c={}):
    if n not in _c: g, w = np.polynomial.legendre.leggauss(n); _c[n] = ((g + 1)/2, w/2)
    return _c[n]
def pts(br, n):
    br = np.asarray(br); a, b = br[:-1], br[1:]; k = b - a > 1e-13; a, b = a[k], b[k]; n = np.broadcast_to(n, (len(k),))[k] if np.ndim(n) else np.full(len(a), n); x, w = [], []
    for p, q, m in zip(a, b, n): g, v = gl(int(m)); x.append(p + (q - p)*g); w.append((q - p)*v)
    return np.concatenate(x), np.concatenate(w)
from numpy.polynomial import Polynomial as Po
_d = Po([0, 1])**6*Po([1, -1])**6; _S = _d.integ(); _n = _S(1.); _S, _S1, _S2 = _S/_n, _d/_n, _d.deriv()/_n
def chi(r):
    L = R1 - R2; s = np.clip((r - R2)/L, 0, 1); return 1 - _S(s), -_S1(s)/L, -_S2(s)/L**2
def lag(t): return np.array([np.prod([(t - m)/(k - m) for m in range(6) if m != k]) for k in range(6)])

class Phase:
    """one phase on [a, b]; full cells -> inner nodes, two more nodes at an interface end tied by extrapolation. sym: psi even about 0. wall: no tie at that end."""
    def __init__(s, a, b, h, sym=False, wall=False):
        s.a, s.b, s.h = a, b, h; i0 = int(np.ceil(a/h - 1e-9)); i1 = int(np.floor(b/h + 1e-9)) - 1; s.i0, s.i1 = i0, i1; lo = i0 - 2; hi = i1 + 3; s.lo = lo - 2; n = hi + 2 - s.lo + 1; inner = np.arange(lo, hi + 1); E = np.zeros((n, len(inner)))
        for c, j in enumerate(inner): E[j - s.lo, c] = 1
        for j in (lo - 2, lo - 1): E[j - s.lo, :6] += lag(j - lo)
        for j in (hi + 1, hi + 2): E[j - s.lo, -6:] += lag(j - hi + 5)
        if sym:
            keep = np.arange(0, hi + 1); F = np.zeros((len(inner), len(keep)))
            for c, j in enumerate(inner): F[c, abs(j)] = 1
            E = E @ F
            for j in range(s.lo, 0): E[j - s.lo] = E[-j - s.lo]
        s.E = E[:, 1:]                   # one column dropped: psi = const is the kernel
        s.n = n
    def B(s, x, d=1):
        c = np.floor(x/s.h).astype(int); o = np.zeros((len(x), s.n)); r = np.arange(len(x))
        for k in range(-2, 4):
            j = c + k - s.lo; assert j.min() >= 0 and j.max() < s.n, "point outside the dofs"; o[r, j] = phi(x/s.h - (c + k), d)/s.h**d
        return o @ s.E
class Space:
    def __init__(s, L, H, C):                                             # C: rows of the constraints in reduced dofs
        s.p = dict(L=L, H=H); nL = L.E.shape[1]; s.n = nL + H.E.shape[1]; s.sl = dict(L=slice(0, nL), H=slice(nL, s.n)); q, r = np.linalg.qr(C.T, mode="complete"); s.Z = q[:, C.shape[0]:]
    def B(s, p, x, d=1): return s.p[p].B(x, d) @ s.Z[s.sl[p]]
def solve(G, b):
    d = 1/np.sqrt(np.diag(G)); A = d[:, None]*G*d; y = np.linalg.solve(A, d*b)
    for _ in range(2): y += np.linalg.solve(A, d*b - A @ y)
    return d*y

# ---------------------------------------------------------------- A: swirl
def swirl(M, N, stage=True, cosf=True, mul=1., t_end=TE):
    """returns list of (t, V_L on fixed light points)."""
    h = 1./N; tau = t_end/M; muL = MU["L"]*mul; mu = dict(L=muL, H=MU["H"]); bL = W/R**2; b = dict(L=bL, H=bL*muL/MU["H"])
    def g(p, r):
        q = W + b[p]*(r*r - R*R); q1 = 2*b[p]*r; q2 = 2*b[p] + 0*r
        if p == "L": return q, q1, q2
        c, c1, c2 = chi(r); return q*c, q1*c + q*c1, q2*c + 2*q1*c1 + q*c2
    def force(p, r, t): q, q1, q2 = g(p, r); return np.exp(-LAM*t)*r*(-LAM*RHO[p]*q - mu[p]*(q2 + 3*q1/r))
    def space(Rm):
        L = Phase(0., Rm, h, sym=True); H = Phase(Rm, .5, h); nL = L.E.shape[1]; nH = H.E.shape[1]; C = np.zeros((2, nL + nH)); C[0, :nL] = L.B(np.array([Rm]))[0]*h; C[0, nL:] = -H.B(np.array([Rm]))[0]*h; C[1, nL:] = H.B(np.array([.5 - 1e-14]))[0]*h; return Space(L, H, C)
    def grid(Rm, nu, nc):
        g0 = np.arange(0, N//2 + 1)*h; o = {}
        for p, br in (("L", np.r_[g0[g0 < Rm], Rm]), ("H", np.r_[Rm, g0[g0 > Rm]])): d = np.diff(br); o[p] = pts(br, np.where(np.abs(d - h) < 1e-12, nu, nc))
        return o
    S1 = space(R); q = grid(R, 12, 24); xL, wL = pts(np.linspace(0, R, 41), 12); rd = S1.B("L", xL)
    M1 = sum(RHO[p]*(S1.B(p, q[p][0]).T*(q[p][1]*q[p][0])) @ S1.B(p, q[p][0]) for p in "LH"); y = solve(M1, sum(RHO[p]*S1.B(p, q[p][0]).T @ (q[p][1]*q[p][0]*q[p][0]*g(p, q[p][0])[0]) for p in "LH")); out = [(0., rd @ y)]; B1 = {p: S1.B(p, q[p][0]) for p in "LH"}; bR = {p: S1.B(p, np.array([R]))[0] for p in "LH"}; cL = RHO["L"]/(RHO["L"] + RHO["H"]); cache = {}
    for k in range(M):
        t = (k + .5)*tau; VR = cL*(bR["L"] @ y) + (1 - cL)*(bR["H"] @ y); Rm = np.sqrt(R*R + (tau*VR/2)**2) if stage else R; Sm = space(Rm); s = grid(Rm, 8, 16); G = 0; rhs = 0; V0 = {}; Bm = {}
        for p in "LH":
            r, w = q[p]; V0[p] = B1[p] @ y; Bm[p] = Sm.B(p, r); c = np.cos(2*np.arctan(tau*V0[p]/(4*r))) if cosf else 1.; G = G + RHO[p]*(Bm[p].T*(w*r)) @ Bm[p]; rhs = rhs + RHO[p]*Bm[p].T @ (w*r*V0[p]*c)
            r, w = s[p]; D = Sm.B(p, r, 2) - Sm.B(p, r)/r[:, None]; G = G + tau/2*mu[p]*(D.T*(w*r)) @ D; rhs = rhs + tau/2*Sm.B(p, r).T @ (w*r*force(p, r, t))
        ym = solve(G, rhs); rhs = 0
        for p in "LH":
            r, w = q[p]; Vm = Bm[p] @ ym; th, tf = 2*np.arctan(tau*V0[p]/(4*r)), 2*np.arctan(tau*Vm/(2*r)); T = 2*Vm*np.cos(tf - th) - V0[p]*np.cos(tf) if cosf else 2*Vm - V0[p]; rhs = rhs + RHO[p]*B1[p].T @ (w*r*T)
        y = solve(M1, rhs); out.append(((k + 1)*tau, rd @ y))
    return out, wL*xL, dict(exact=lambda t: np.exp(-LAM*t)*xL*g("L", xL)[0], x=xL)

# ---------------------------------------------------------------- B: slab
def slab(M, N, Un=1., c0=.5119, quad="scheme", t_end=TE, read="L"):
    """u(y,t) = A(t) G(eta), eta = y - c(t).  G_L = eta (w + b(eta^2 - R^2)) with G_L'(R) = 8, G_H = (wR + s(eta - R)) chi, s = G_L'(R)/100 (same slope jump 7.92 as the drop)."""
    h = 1./N; tau = t_end/M; b = 2/R**2; sl = (W + 2*b*R*R)*MU["L"]/MU["H"]
    def G(p, e):
        if p == "L": return e*(W + b*(e*e - R*R)), 6*b*e
        s = np.where(e > .5, -1., 1.); a = np.where(e > .5, 1 - e, e); c, c1, c2 = chi(a); q = W*R + sl*(a - R); return s*q*c, s*(2*sl*c1 + q*c2)
    def force(p, e, t): v, v2 = G(p, e); return np.exp(-LAM*t)*(-LAM*RHO[p]*v - MU[p]*v2)
    def ends(c): return dict(L=(c - R, c + R), H=(c + R, c + 1 - R))
    def space(c):
        e = ends(c); L, H = Phase(*e["L"], h), Phase(*e["H"], h); nL = L.E.shape[1]; C = np.zeros((2, nL + H.E.shape[1])); f = lambda P, x: P.B(np.array([x]))[0]*h
        C[0, :nL] = f(L, c + R); C[0, nL:] = -f(H, c + R); C[1, :nL] = f(L, c - R); C[1, nL:] = -f(H, c + 1 - R); return Space(L, H, C)
    def grid(c, nu, nc, shifts=()):
        o = {}
        for p, (a, z) in ends(c).items():
            br = [a, z]
            for sh in (0.,) + tuple(shifts): i = np.arange(np.ceil(a/h) - 2, np.floor(z/h) + 3)*h - sh; br += list(i[(i > a + 1e-13) & (i < z - 1e-13)])
            br = np.unique(np.array(br)); d = np.diff(br); o[p] = pts(br, np.where(np.abs(d - h) < 1e-12, nu, nc))
        return o
    S = space(c0); q = grid(c0, 12, 24); B0 = {p: S.B(p, q[p][0]) for p in "LH"}; y = solve(sum(RHO[p]*(B0[p].T*q[p][1]) @ B0[p] for p in "LH"), sum(RHO[p]*B0[p].T @ (q[p][1]*G(p, q[p][0] - c0)[0]) for p in "LH")); eL, wL = pts(np.linspace(-R, R, 81), 12) if read == "L" else pts(np.linspace(R, 1 - R, 81), 12); out = [(0., S.B(read, eL + c0) @ y)]
    for k in range(M):
        c = c0 + k*tau*Un; cm, c1 = c + tau*Un/2, c + tau*Un; Sm, S1 = space(cm), space(c1); q = grid(c, 12, 24, () if quad == "scheme" else (tau*Un/2, tau*Un)); s = grid(cm, 8, 16); Gm = rhs = G1 = r1 = 0
        U0 = {p: S.B(p, q[p][0]) @ y for p in "LH"}; Bm = {p: Sm.B(p, q[p][0] + tau*Un/2) for p in "LH"}
        for p in "LH":
            w = q[p][1]; Gm = Gm + RHO[p]*(Bm[p].T*w) @ Bm[p]; rhs = rhs + RHO[p]*Bm[p].T @ (w*U0[p]); x, w = s[p]; D = Sm.B(p, x, 2); Gm = Gm + tau/2*MU[p]*(D.T*w) @ D; rhs = rhs + tau/2*Sm.B(p, x).T @ (w*force(p, x - cm, (k + .5)*tau))
        ym = solve(Gm, rhs)
        for p in "LH": B1 = S1.B(p, q[p][0] + tau*Un); w = q[p][1]; G1 = G1 + RHO[p]*(B1.T*w) @ B1; r1 = r1 + RHO[p]*B1.T @ (w*(2*(Bm[p] @ ym) - U0[p]))
        y = solve(G1, r1); S = S1; out.append(((k + 1)*tau, S.B(read, eL + c1) @ y))
    return out, wL, dict(exact=lambda t: np.exp(-LAM*t)*G(read, eL)[0], x=eL)

def onephase(M, N, Un=1., nu=.01, c0=.5119, t_end=TE):
    """no interface, periodic, u = A(t) 4 eta chi(|eta|): only the hand-over between shifted grids (candidate 4, smooth part)."""
    h = 1./N; tau = t_end/M; wr = lambda x: (x + .5) % 1 - .5; g0, w0 = pts(np.arange(N + 1)*h, 12)
    def B(x, d=1):
        c = np.floor(x/h).astype(int); o = np.zeros((len(x), N)); r = np.arange(len(x))
        for k in range(-2, 4): np.add.at(o, (r, (c + k) % N), phi(x/h - (c + k), d)/h**d)
        return o[:, 1:]
    def G(e): a = np.abs(e); c, c1, c2 = chi(a); return 4*e*c, np.sign(e)*4*(2*c1 + a*c2)
    def split(sh): return pts(np.unique(np.concatenate([np.arange(-2, N + 3)*h - s for s in sh])), 12)
    tau_U = tau*Un; x, w = split((0., tau_U/2, tau_U)); k = (x > 0) & (x < 1); x, w = x[k], w[k]; B0, Bm, B1 = B(x), B(x + tau_U/2), B(x + tau_U); M0 = (B(g0).T*w0) @ B(g0); D = B(g0, 2); Km = (D.T*w0) @ D; Bg = B(g0); Mo = np.array; y = np.linalg.solve(M0, Bg.T @ (w0*G(wr(g0 - c0))[0])); e, we = pts(np.linspace(-.5, .5, 97), 12); out = [(0., B(e + c0) @ y)]; Gm = (Bm.T*w) @ Bm + tau/2*nu*Km; G1 = (B1.T*w) @ B1
    for n in range(M):
        cm = c0 + (n + .5)*tau*Un; v, v2 = G(wr(g0 - cm)); u0 = B0 @ y; ym = np.linalg.solve(Gm, Bm.T @ (w*u0) + tau/2*Bg.T @ (w0*np.exp(-LAM*(n + .5)*tau)*(-LAM*v - nu*v2))); y = np.linalg.solve(G1, B1.T @ (w*(2*(Bm @ ym) - u0))); out.append(((n + 1)*tau, B(e + c0 + (n + 1)*tau*Un) @ y))
    return out, we, dict(exact=lambda t: np.exp(-LAM*t)*G(e)[0], x=e)
def eta(d1, d2, d3, w):
    """test F of 930/matome.md: min over S, P of |D1 - S D2 + P D3| / |D1|."""
    q = np.sqrt(w); A = np.stack([q*d2/np.linalg.norm(q*d2), q*d3/np.linalg.norm(q*d3)], 1); b = q*d1; c, *_ = np.linalg.lstsq(A, b, rcond=None); return np.linalg.norm(b - A @ c)/np.linalg.norm(b)

def table(f, Ms, label, **kw):
    """d_i = |u_M - u_2M| over the light phase at T/3, 2T/3, T and the ratios d_i/d_{i+1}; plus the alternating part |e_{n+1} - 2 e_n + e_{n-1}|/4 at the last step but one."""
    r = {M: f(M, **kw) for M in Ms}; w = r[Ms[0]][1]; nm = lambda v: float(np.sqrt(w @ v**2)); print(f"## {label}  {kw}")
    for j, tn in ((1, "T/3"), (2, "2T/3"), (3, "T")):
        u = [r[M][0][M*j//3][1] for M in Ms]; d = [nm(a - b) for a, b in zip(u[:-1], u[1:])]; ex = nm(u[-1] - r[Ms[-1]][2]["exact"](TE*j/3)); print(f"  {tn:5s} d " + " ".join("%.3e" % v for v in d) + "   ratio " + " ".join("%.3f" % (a/b) for a, b in zip(d[:-1], d[1:])) + "   eta_t %.2e" % eta(u[0] - u[1], u[1] - u[2], u[2] - u[3], w) + "   |u - exact| finest %.2e" % ex)
    alt = []
    for M in Ms:
        o = r[M][0]; k = M//3; alt.append(nm(o[k + 1][1] - 2*o[k][1] + o[k - 1][1])/4)
    print("  alternating part at T/3: " + " ".join("%.2e" % a for a in alt)); return r

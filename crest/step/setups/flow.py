"""A0-A3 (#685 8017338393, values of 8019680508): u = U(t) + w(r) e_theta about the moving centre, circle R = .25; w(R) = 0; mu_L w_L'(R) = mu_H w_H'(R). Installs the exact solution and its loads into the series-T tool (r3o2 as D), which itself is not changed.
Environment: CASE3 = A0|A1|A2|A3|A3m, PLACE = 0|1|2, N; RHO = 100, RV = 100 (A3m: 1) are set by run.sh."""
import os, numpy as np
CASE3 = os.environ["CASE3"]; PLACE = int(os.environ["PLACE"]); UP = float(os.environ["UPRIME"]); CTRL = os.environ["CTRL"]      # CTRL: slope of the control: "outer" (s/100 on both sides) or "inner" (s on both sides)
R0, D0, PW, W0, S0 = .25, .24, 6, (0. if CASE3 == "TOOL" else .1), 4.      # TOOL: plain translation (known answer: the step returns U0 exactly), not one of the five problems
TH = ((.40, .30), (.13, .71), (.77, .52))[PLACE]; U0 = np.array([.8, -.6]); U1 = np.array([UP if CASE3 in ("A1", "A3", "A3m") else 0., 0.])
sL = {"A0": 0., "A1": 0., "A2": S0, "A3": S0, "A3m": S0/100 if CTRL == "outer" else S0, "TOOL": 0.}[CASE3]; PL = np.polynomial.Polynomial
w0 = W0*PL([0, 1, 0, -2, 0, 1]); w1 = -(R0/2)*PL([0, 1, 0, -1]); GL = (w0 + sL*w1)      # polynomial in xi = r/R0
def setup(D):
    mu = {"L": D.muL, "H": D.muH}; rho = {"L": D.rL, "H": D.rH}; sH = sL*mu["L"]/mu["H"]; GH = sH*D0*PL([0, 1])*PL([1, 0, -1])**PW      # polynomial in q = (r - R0)/D0
    assert abs(D.rL - .01) < 1e-15 and abs(mu["L"]/mu["H"] - (1. if CASE3 == "A3m" else .01)) < 1e-15 and abs(GL(1.)) < 1e-15 and abs(GL.deriv()(1.)/R0 - sL) < 1e-13 and abs(GH.deriv()(0.)/D0 - sH) < 1e-13
    ctr0 = .5 + np.array(TH)/D.N; cen = lambda t: ctr0 + U0*t + U1*t*t/2; vel = lambda t: U0 + U1*t
    def prof(ph, r):
        """w, w', w'' and w/r of one phase (continued by its own formula)."""
        if ph == "L": x = r/R0; H = PL(GL.coef[1:] if len(GL.coef) > 1 else [0.]); return GL(x), GL.deriv()(x)/R0, GL.deriv(2)(x)/R0**2, H(x)/R0
        q = (r - R0)/D0; m = np.abs(q) < 1; c = np.clip(q, -1, 1); f = [np.where(m, g(c), 0.) for g in (GH, GH.deriv(), GH.deriv(2))]; return f[0], f[1]/D0, f[2]/D0**2, f[0]/np.maximum(r, 1e-300)
    def rel(x, y, t): c = cen(t); dx, dy = (x - c[0] + .5) % 1 - .5, (y - c[1] + .5) % 1 - .5; return dx, dy, np.hypot(dx, dy)
    def u_ph(ph, x, y, t): dx, dy, r = rel(x, y, t); k = prof(ph, r)[3]; v = vel(t); return v[0] - k*dy, v[1] + k*dx
    def grad_ph(ph, x, y, t):
        """ux, uy, vx, vy."""
        dx, dy, r = rel(x, y, t); w, wp, _, k = prof(ph, r); rr = np.maximum(r, 1e-12); kp = np.where(r > 1e-9, (wp - k)/rr**2, 0.); return -kp*dx*dy, -k - kp*dy*dy, k + kp*dx*dx, kp*dx*dy
    def body(ph, x, y, t):
        """rho Du/Dt - mu lap u, pressure 0."""
        dx, dy, r = rel(x, y, t); w, wp, wpp, k = prof(ph, r); rr = np.maximum(r, 1e-12); q = np.where(r > 1e-9, (wpp + (wp - k)/rr)/rr, 0.) if ph == "H" else lapL(r); return rho[ph]*(U1[0] - k*k*dx) + mu[ph]*q*dy, rho[ph]*(U1[1] - k*k*dy) - mu[ph]*q*dx
    c = GL.coef; cl = PL([(j*j - 1)*c[j] if j < len(c) else 0. for j in range(3, 6)] or [0.])      # (w'' + w'/r - w/r^2)/r = sum (j^2-1) c_j xi^(j-3)/R0^3
    lapL = lambda r: cl(r/R0)/R0**3
    def uref(x, y, t):
        raise RuntimeError("the reference needs the phase")
    def force(Pm, t):
        S = Pm["S"]; m = np.zeros(S.ndof)
        for ph in "LH": x, y, w = S.pts[ph][:3]; u, v, cols = S.evalv(ph, x, y); f = body(ph, x, y, t); np.add.at(m, cols, (u*f[0][:, None] + v*f[1][:, None])*w[:, None])
        z = trace(D.ZEX["z"], D.ZEX["t"], t); x, y, nx, ny, kp = D.exact_quad(z)
        for ph, wt in (("L", D.WL), ("H", D.WHH)): u, v, cols, bad = D.G.ev(S, ph, x, y); np.add.at(m, cols, wt*D.SGM*kp[:, None]*(u*nx[:, None] + v*ny[:, None]))
        return m
    def trace(z, t0, t1): d = cen(t1) - cen(t0); return z + d[0] + 1j*d[1]
    F = dict(u=u_ph, grad=grad_ph, body=body, prof=prof, cen=cen, vel=vel, a=sH - sL, mu=mu, rho=rho, theta=TH, sL=sL, sH=sH); D.force, D.trace = force, trace; D.CTR = ctr0; return F
def check(F):
    """known answers of the flow alone: divergence, gradient, momentum balance by finite differences, traces on the circle."""
    r = np.random.default_rng(0); t = 3e-4; h = 1e-4; o = {}; c = F["cen"](t)
    for ph, lo, hi in (("L", .0, .249), ("H", .251, .48)):
        s = lo + (hi - lo)*r.random(400); p = 2*np.pi*r.random(400); x, y = c[0] + s*np.cos(p), c[1] + s*np.sin(p); u = lambda a, b, q=0: np.array(F["u"](ph, x + a*h, y + b*h, t + q)); d4 = lambda f: (8*(f(1) - f(-1)) - (f(2) - f(-2)))/(12*h); gx, gy = d4(lambda j: u(j, 0)), d4(lambda j: u(0, j)); ux, uy, vx, vy = F["grad"](ph, x, y, t); lap = sum((-u(2*i, 2*j) + 16*u(i, j) - 30*u(0, 0) + 16*u(-i, -j) - u(-2*i, -2*j))/(12*h*h) for i, j in ((1, 0), (0, 1))); k = 1e-5; ut = (u(0, 0, k) - u(0, 0, -k))/(2*k); q = u(0, 0); b = F["rho"][ph]*(ut + q[0]*np.array([ux, vx]) + q[1]*np.array([uy, vy])) - F["mu"][ph]*lap; f = np.array(F["body"](ph, x, y, t)); g = max(np.abs(np.r_[ux, uy, vx, vy]).max(), 1e-9)
        o[ph] = dict(div=float(np.abs(ux + vy).max()), grad=float(max(np.abs(gx - [ux, vx]).max(), np.abs(gy - [uy, vy]).max())/g), balance=float(np.abs(b - f).max()/max(np.abs(f).max(), 1e-12)))
    p = 2*np.pi*r.random(400); n = np.array([np.cos(p), np.sin(p)]); x, y = c[:, None] + .25*n; T = {}
    for ph in "LH": ux, uy, vx, vy = F["grad"](ph, x, y, t); T[ph] = F["mu"][ph]*np.array([2*ux*n[0] + (uy + vx)*n[1], (uy + vx)*n[0] + 2*vy*n[1]])
    o["jump_u"] = float(np.abs(np.array(F["u"]("L", x, y, t)) - F["u"]("H", x, y, t)).max()); o["jump_traction"] = float(np.abs(T["L"] - T["H"]).max()/max(np.abs(T["L"]).max(), 1e-12)); return o

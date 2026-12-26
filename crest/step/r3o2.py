"""R3-m (D 7959275130, E 7959332067): passive deforming drop in the Taylor-Green flow with inertia, density ratio r = rho_H/rho_L (RHO) and viscosity ratio mmu = mu_H/mu_L (RV)
moved separately. rho_H = A = L = 1, mu_H = 0.01, nu0 = 0.01, R = 0.25, centre (0.60, 0.55), T = 0.1, tau = T/M, sigma = 0. f_L on the light phase, load l_G(v) = -int_G J.v_L ds. [Note 2026-12-26 (K16): written for the R3-m runs. The base scheme run today (theoremA setups) has surface tension (not 0); its settings are in docs/notes/190_crest_scheme_definition.md.]
Transport: r3r.step (point-wise midpoint maps) + Theta (band W = 0.08). Env: N NC M RHO RV TH(1/0) FQ(1 or 1.5) LS(load sign) CASE(tg|unif)."""
import os, sys, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r3r_d as T3; from scipy.integrate import solve_ivp
T3.R.Space.PAD = int(os.environ.get("PAD", 1)); T3.G.points.__defaults__ = (6, int(os.environ.get("NGCT", 24)))                              # cut cells: 24 points (B 7975304992 reply); default was 16
RM, R, G = T3.RM, T3.R, T3.G; from curve import evalz, area_quad
N, NC, M = RM.N, RM.NC, RM.M_; r, mm = T3.RHO, T3.RV; K = 2*np.pi; A = 1.0; muH = 0.01; muL = muH/mm; rH = 1.0; rL = 1.0/r; NU0 = muH/rH; T = 0.1; TAU = T/M; a = 0.25; CTR = np.array([.60, .55]); FQ = float(os.environ.get("FQ", 1)); LS = float(os.environ.get("LS", 1)); CASE = os.environ.get("CASE", "tgs"); SGM = float(os.environ.get("SGM", 0.1)); WT = os.environ.get("WT", "mass"); WL = 0.5 if WT == "half" else rL/(rL + rH); WHH = 1 - WL; FV = int(os.environ.get("FV", 0))      # FV=1: the whole f_L by volume; default: gradient part on the interface (B 7959492952)
"""R3-d (D 7960264379) CASE=tgs: p_a = rho_a Q, f_L = 2k^2(mu_L - rho_L nu0)u, load ([t]_ex + sigma kappa_ex n).{v}_w on the exact curve; R3-f (D 7960444389) CASE=free: no load, from
rest, curve (3, 0.1) at (0.506, 0.504), mu_H = 0.02, T = 0.126806. Reading weight of K* and of the load: WT = half | mass."""
if CASE == "free": muH = 0.02; muL = muH/mm; NU0 = muH/rH; T = 0.126806; TAU = T/M; CTR = np.array([.506, .504])
def curve_ops_w(S, op):
    w = S.wsig; Nc = len(S.c); v = lambda t: WL*S.curve_vel_matrix("L", t) + WHH*S.curve_vel_matrix("H", t); Phi = np.stack([T3.G.pphi(S.sig - m, Nc) for m in range(Nc)], 0); Cn, Cm = (Phi*w) @ v("N"), w[None, :] @ v("T"); K_, *_ = np.linalg.lstsq(op.B, np.vstack([Cn, Cm, np.zeros((Nc, S.ndof))]), rcond=None)
    gA = np.zeros(2*Nc); sp = np.hypot(*S.Xp.T); MG = np.zeros((2*Nc, 2*Nc)); Mg = (Phi*(w*sp)) @ Phi.T
    for d in range(2): gA[d::2] = (Phi*w) @ S.Nv[:, d]; MG[d::2, d::2] = Mg
    return Cn, Cm, K_, gA, np.linalg.solve(MG, gA), Phi
RM.curve_ops = curve_ops_w
from theta import Curve as FC
ZEX = {"z": None, "t": 0.0}
def exact_quad(z, ng=None):
    """Gauss points on the trigonometric interpolant of the traced circle, split at the grid lines: x, y, n ds, kappa."""
    C = FC(z); n = C.n; ng = ng or (6 if FQ == 1 else 9); h = 2*np.pi/n; p0 = np.arange(n)*h; br = [p0]
    for f in (np.real, np.imag):
        v = f(z)*N; a = np.floor(v); b = np.floor(np.roll(v, -1)); j = np.nonzero(a != b)[0]; lo, hi = p0[j], p0[j] + h; g = np.maximum(a[j], b[j]); s0 = np.sign(v[j] - g + 1e-300)
        for _ in range(50): m = (lo + hi)/2; q = np.sign(f(C.ev(m))*N - g) == s0; lo = np.where(q, m, lo); hi = np.where(q, hi, m)
        br.append((lo + hi)/2)
    b = np.unique(np.concatenate(br)); b = np.r_[b, b[0] + 2*np.pi]; g, w = np.polynomial.legendre.leggauss(ng); P = (b[:-1, None] + (b[1:] - b[:-1])[:, None]*(g + 1)/2).ravel(); W = ((b[1:] - b[:-1])[:, None]*w/2).ravel(); X, a, c = C.ev(P), C.ev(P, 1), C.ev(P, 2); nds = -1j*C.cc*a*W; kp = C.cc*(np.conj(a)*c).imag/np.abs(a)**3; return X.real, X.imag, nds.real, nds.imag, kp
def jump(x, y, nx, ny, t, rl=None, ml=None, sg=None, kap=None):
    """([t]_ex + sigma kappa n) ds."""
    rl = rL if rl is None else rl; ml = muL if ml is None else ml; Qh = (A*amp(t))**2/4*(np.cos(2*K*x) + np.cos(2*K*y)); d = 2*(ml - muH)*A*K*np.cos(K*x)*np.cos(K*y)*amp(t); s = 0.0 if kap is None else (SGM if sg is None else sg)*kap; return (-(rl - rH)*Qh + d + s)*nx, (-(rl - rH)*Qh - d + s)*ny
def amp(t): return np.exp(-2*NU0*K*K*t)
def u_tg(x, y, t): e = A*amp(t); return e*np.sin(K*x)*np.cos(K*y), -e*np.cos(K*x)*np.sin(K*y)
U = np.array([2, 1])/np.sqrt(5)
uref = u_tg if CASE in ("tg", "tgs") else (lambda x, y, t: (0*x, 0*x)) if CASE == "free" else (lambda x, y, t: (np.full(len(x), U[0]), np.full(len(x), U[1])))
def f_L(x, y, t, rl=None, ml=None):
    rl = rL if rl is None else rl; ml = muL if ml is None else ml; u, v = u_tg(x, y, t); e = A*A*K/2*amp(t)**2; c = -2*NU0*K*K; q = (rl - rH); w = -2*K*K*(muH - ml); return q*(c*u + e*np.sin(2*K*x)) + w*u, q*(c*v + e*np.sin(2*K*y)) + w*v
def f_rest(x, y, t): u, v = u_tg(x, y, t); c = 2*K*K*(muL - rL*NU0); return c*u, c*v              # f_L minus its gradient part (rho_L - rho_H) grad Q
def Qp(x, y, t): return -(A*amp(t))**2/4*(np.cos(2*K*x) + np.cos(2*K*y))
def J_ds(x, y, nx, ny, t, ml=None):
    """J times ds for the outward (of L) normal vector n ds."""
    ml = muL if ml is None else ml; d = 2*(muH - ml)*A*K*np.cos(K*x)*np.cos(K*y)*amp(t); return d*nx, -d*ny
def force(Pm, t):
    S = Pm["S"]; m = np.zeros(S.ndof)
    if CASE == "tgs":
        x, y, w = S.pts["L"] if FQ == 1 else R.cell_points(S.cv, 12, 6, 55, 24)[0]["L"]; u, v, cols = S.evalv("L", x, y); f = f_rest(x, y, t); np.add.at(m, cols, (u*f[0][:, None] + v*f[1][:, None])*w[:, None]); x, y, nx, ny, kp = exact_quad(trace(ZEX["z"], ZEX["t"], t)); j = jump(x, y, nx, ny, t, kap=kp)
        for ph, wt in (("L", WL), ("H", WHH)): u, v, cols, bad = G.ev(S, ph, x, y); np.add.at(m, cols, LS*wt*(u*j[0][:, None] + v*j[1][:, None]))
        return m
    if CASE != "tg" or (r == 1 and mm == 1): return m
    x, y, w = S.pts["L"] if FQ == 1 else R.cell_points(S.cv, 12, 6, 55, 24)[0]["L"]; u, v, cols = S.evalv("L", x, y); f = f_L(x, y, t) if FV else f_rest(x, y, t); np.add.at(m, cols, (u*f[0][:, None] + v*f[1][:, None])*w[:, None])
    if FQ != 1: q = R.Space.__new__(R.Space); q.__dict__.update({k: v_ for k, v_ in S.__dict__.items() if k != "_tsqr"}); q.nq_curve = 42; q._curve_quad(); S = q
    sg = 1.0 if float((S.wsig*(S.Xc*S.Nv).sum(1)).sum()) > 0 else -1.0; x, y = S.Xc.T; j = J_ds(x, y, sg*S.Nv[:, 0]*S.wsig, sg*S.Nv[:, 1]*S.wsig, t); u, v, cols = S.evalv("L", x, y); np.add.at(m, cols, -LS*(u*j[0][:, None] + v*j[1][:, None]))
    if not FV: g = (rL - rH)*Qp(x, y, t)*S.wsig*sg; np.add.at(m, cols, g[:, None]*(u*S.Nv[:, :1] + v*S.Nv[:, 1:]))
    return m
LAM = {"L": 0.0, "H": 0.0, "sL": 0.0, "sH": 0.0}
def leak(Pm, ym, c0, c1, tau):
    """g_a = V - y_m,a . n on Gamma(c_m) at fixed sigma (16 per segment), V = {y_m . n}_w (the reading); running sums; also the part of the reading K* cannot follow."""
    S = Pm["S"]; sg = (np.arange(16*NC) + .5)/16; z = evalz(Pm["c"], sg); p = evalz(Pm["c"], sg, 1); sp = np.abs(p); n = -1j*p/sp; w = sp/16; v = {}
    for ph in ("L", "H"): a, b, _ = T3.vel(S, ph, ym, z.real, z.imag); v[ph] = a*n.real + b*n.imag
    V = WL*v["L"] + WHH*v["H"]; d = Pm["Kst"] @ ym; dz = evalz(T3.cfrom(d), sg); Vk = (np.conj(n)*dz).real; nm = lambda f: float(np.sqrt(w @ f**2)); o = {}; jmp = v["L"] - v["H"]
    for ph, s in (("L", -WHH), ("H", WL)): g = V - v[ph]; LAM[ph] = LAM[ph] + tau*g; LAM["s" + ph] += tau*nm(g); o["leak_" + ph] = dict(l=tau*nm(g)/a_, Lam=nm(LAM[ph])/a_, kappa=nm(LAM[ph])/max(LAM["s" + ph], 1e-300), ident=nm(g - s*jmp)/max(nm(v["L"]) + nm(v["H"]), 1e-300), mean=float(abs(w @ g))/max(float(w @ (np.abs(v["L"]) + np.abs(v["H"]))), 1e-300))
    q = {}; X, Np, ww = S.Xc, S.Nv, S.wsig                                  # closed-curve mean on the space's own curve nodes (split at the grid lines)
    for ph in ("L", "H"): va, vb, _ = T3.vel(S, ph, ym, X[:, 0], X[:, 1]); q[ph] = va*Np[:, 0] + vb*Np[:, 1]
    vb = WL*q["L"] + WHH*q["H"]; o["leak_mean"] = max(abs(float(ww @ (vb - q[ph])))/max(float(ww @ (np.abs(q["L"]) + np.abs(q["H"]))), 1e-300) for ph in q)
    o["leak_K"] = nm(V - Vk)/max(nm(V), 1e-300); return o
a_ = a
STAGE = {}
def kin_exact(z, t):
    """exact kinetic energy: box minus (rho_H - rho_L)/2 int_drop |u|^2, the drop by a contour integral on the exactly traced curve (spectral in the parameter)."""
    n = len(z); k = np.fft.fftfreq(n, 1/n); k[n//2] = 0; dy = np.fft.ifft(1j*k*np.fft.fft(z)).imag*2*np.pi/n; x, y = z.real, z.imag; a2 = (A*amp(t))**2; I = float((a2/2*(x - np.sin(2*K*x)*np.cos(2*K*y)/(2*K))) @ dy); return rH*a2/4 - (rH - rL)/2*I
def signed(z, c):
    """signed normal distance of the points z from the curve c (outward positive), foot parameter."""
    n = len(c); sg = np.arange(0, n, 1/64); zc = evalz(c, sg); s = sg[np.abs(z[:, None] - zc[None]).argmin(1)]
    for _ in range(12): d = evalz(c, s) - z; p = evalz(c, s, 1); q = evalz(c, s, 2); s = s - np.clip((np.conj(d)*p).real/(np.abs(p)**2 + (np.conj(d)*q).real), -.05, .05)
    p = evalz(c, s, 1); return ((z - evalz(c, s))*np.conj(-1j*p/np.abs(p))).real, s
def stage(Pm, ym, c0, c1, tau):
    """leak rows + stage (mid-time) errors of both phases, interface and energy, + the long-wave ratio of Theta, |E|/(W |e_n|), E = arc-length primitive of e_n (mean removed) (B 7976750957)."""
    o = leak(Pm, ym, c0, c1, tau); S = Pm["S"]; t = STAGE["t"]; E = Ex = 0.0
    for ph in "LH":
        x, y, w = S.pts[ph]; u, v, _ = T3.vel(S, ph, ym, x, y); a1, b1 = uref(x, y, t); o["st_" + ph] = float(np.sqrt(w @ ((u - a1)**2 + (v - b1)**2)/(w @ (a1**2 + b1**2)))); o["st11_" + ph] = float(np.sqrt(w @ ((u - 1.1*a1)**2 + (v - 1.1*b1)**2)/(w @ (a1**2 + b1**2)))); E += T3.rho[ph]*float(w @ (u*u + v*v))/2; Ex += T3.rho[ph]*float(w @ (a1*a1 + b1*b1))/2
    zx = trace(ZEX["z"], STAGE["t"] - tau/2, STAGE["t"]); o["st_K"] = abs(E/kin_exact(zx, STAGE["t"]) - 1); o["st_G"] = float(np.abs(signed(zx, Pm["c"])[0]).max())/a_; o["st_E"], o["st_Ex"] = E, Ex; sg = np.arange(0, NC, 1/16); g = evalz(c0, sg)
    for ph in "LH":
        X, Z, *_ = T3.flow(S, ph, ym, g.real, g.imag, tau); z = X + 1j*Z; e = signed(z, c1)[0]; ds = np.abs(np.roll(z, -1) - z); em = (e + np.roll(e, -1))/2; m = (em @ ds)/ds.sum(); P = np.r_[0, np.cumsum((em - m)*ds)[:-1]]; P = P - (P.max() + P.min())/2; o["wave_" + ph] = float(np.abs(P).max()/(T3.THETA*max(np.abs(e).max(), 1e-300))); o["en_mean_" + ph] = float(m/max(np.abs(e).max(), 1e-300))
    if STAGE["save"]: np.savez(STAGE["save"], cm=Pm["c"], ym=ym, t=t)
    return o
def setup():
    T3.TAU = TAU; T3.SG = 0.0 if CASE == "tg" else 1.0 if CASE == "unif" else SGM; T3.LEAK = stage; T3.uref = uref; T3.a = a; T3.FORCE = force; T3.THETA = 0.08 if int(os.environ.get("TH", 1)) else None; RM.MU = {"L": muL, "H": muH}; T3.rho = {"L": rL, "H": rH}; G.rho = T3.rho; G.RHX = rH
def meas(P, y, t, z):
    S = P["S"]; o = {}; mom = np.zeros(2); E = 0.0
    for ph in ("L", "H"):
        x, yy, w = S.pts[ph]; u, v, _ = T3.vel(S, ph, y, x, yy); a1, b1 = uref(x, yy, t); o["e_" + ph] = float(np.sqrt(w @ ((u - a1)**2 + (v - b1)**2)/(w @ (a1**2 + b1**2)))); o["mass_" + ph] = float(w.sum()); mom += T3.rho[ph]*np.array([w @ u, w @ v]); E += T3.rho[ph]*float(w @ (u*u + v*v))/2
    o.update(e_G=T3.dist((z.real, z.imag), P["c"]), E=E, mom=mom.tolist(), area=area_quad(P["c"]), sat=float((np.abs(S.C @ y)/(np.abs(S.C) @ np.abs(y))).max())); return o
def trace(z, t0, t1):
    if CASE == "free": return z
    if CASE not in ("tg", "tgs"): return z + (t1 - t0)*(U[0] + 1j*U[1])
    n = len(z); c = 2*NU0*K*K; s = lambda t: (1 - np.exp(-c*t))/c; f = lambda _, q: np.r_[A*np.sin(K*q[:n])*np.cos(K*q[n:]), -A*np.cos(K*q[:n])*np.sin(K*q[n:])]; q = solve_ivp(f, (s(t0), s(t1)), np.r_[z.real, z.imag], method="DOP853", rtol=1e-13, atol=1e-14).y[:, -1]; return q[:n] + 1j*q[n:]
TAG = os.environ.get("TAG", "r3d")
BW = []; RESID = []; _solve = G.solve
def solve_rec(Gm, Z, res, y, n=4):
    """G.solve + the true residual |d Z^T res(y)|_inf / |d Z^T res(0)|_inf (E 7963662217); y is not changed."""
    y1, h = _solve(Gm, Z, res, y, n); d = 1/np.sqrt(np.diag(Gm)); f = lambda v: float(np.abs(d*(Z.T @ res(v))).max()); RESID.append(f(y1)/max(f(np.zeros_like(y1)), 1e-300)); return y1, h
G.solve = solve_rec
def shape3(Nc): th = 2*np.pi*np.arange(Nc)/Nc; z = CTR[0] + 1j*CTR[1] + a*(1 + .1*np.cos(3*th))*np.exp(1j*th); return np.linalg.solve(np.stack([G.pphi(np.arange(Nc) - m, Nc) for m in range(Nc)], 1), z)
def tools_d():
    """D 7960264379 (2) / C 7960317353: t = 0.03, circle, r = 1e3, viscosity ratio 1e2."""
    g, w = np.polynomial.legendre.leggauss(60); rr, wr = a*(g + 1)/2, w*a/2; th = 2*np.pi*np.arange(256)/256; X, TH = np.meshgrid(rr, th, indexing="ij"); x, y = CTR[0] + X*np.cos(TH), CTR[1] + X*np.sin(TH); vL = lambda x, y: (1 + (x - .6) + 2*(y - .55)**2, .5 - (x - .6)*(y - .55) + (x - .6)**2); vH = lambda x, y: (np.sin(K*x + .3)*np.cos(K*y) + .2, np.cos(2*K*x)*np.sin(K*y - .1)); f = f_rest(x, y, .03); v = vL(x, y); o = dict(fL=float((wr[:, None]*X*2*np.pi/256*(f[0]*v[0] + f[1]*v[1])).sum())); x, y, nx, ny, kp = exact_quad(CTR[0] + 1j*CTR[1] + a*np.exp(2j*np.pi*np.arange(1024)/1024)); jt = jump(x, y, nx, ny, .03); p, q = vL(x, y), vH(x, y); val = lambda j, wl: float((j[0]*(wl*p[0] + (1 - wl)*q[0]) + j[1]*(wl*p[1] + (1 - wl)*q[1])).sum())
    for nm, wl in (("half", .5), ("mass", rL/(rL + rH))): o["t_" + nm] = val(jt, wl); o["k_" + nm] = val((SGM*kp*nx, SGM*kp*ny), wl)
    REF = dict(fL=.000363845076193354, t_half=-.112197635242451, t_mass=-.113435359790157, k_half=.103644624341884, k_mass=.128699272887475); print(json.dumps(dict(values=o, rel={k: abs(o[k]/REF[k] - 1) for k in REF}, kappaR=[float(kp.min()*a), float(kp.max()*a)])))
def main():
    t0 = time.time(); setup(); c0 = RM.make_c(NC, (0.10*N, 0.05*N), N) if CASE != "free" else shape3(NC); P = RM.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {ph: np.concatenate(uref(q.p[ph][0], q.p[ph][1], 0.0)) for ph in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {ph: tg[ph] - B[ph] @ y for ph in B}), np.zeros(S.ndof), 5)
    if CASE == "free": y = np.zeros(S.ndof)
    ZEX.update(z=CTR[0] + 1j*CTR[1] + a*np.exp(2j*np.pi*np.arange(1024)/1024), t=0.0)
    A0 = area_quad(c0); z = evalz(c0, np.arange(0, NC, 1/32)); x, yy, w = S.pts["L"]; u = uref(x, yy, 0.0); n0 = float(np.sqrt(w @ (u[0]**2 + u[1]**2))); print(json.dumps(dict(head=dict(PAD=T3.R.Space.PAD, start_bad_w=float(q.bad), N=N, Nc=NC, M=M, r=r, mmu=mm, theta=T3.THETA, FQ=FQ, LS=LS, CASE=CASE, WT=WT, WL=WL, SGM=SGM, u0_L=n0, tau=TAU))), flush=True); print(json.dumps(dict(rec=dict(k=0, **meas(P, y, 0.0, z))), default=float), flush=True)
    for k in range(int(os.environ.get("NST", 0)) or M): RESID.clear(); STAGE.update(t=(k + .5)*TAU, z=z, save=f"{TAG}_stage{4*(k + 1)//M}.npz" if (k + 1) in (M//4, M//2, M) else ""); P, y, inf = T3.step(P, y, A0, k*TAU); inf["resid"] = max(RESID); BW.append(inf["bad_w"]); ZEX.update(z=trace(ZEX["z"], k*TAU, (k + 1)*TAU), t=(k + 1)*TAU); (k + 1) in (M//4, M//2, M) and np.savez(f"{TAG}_k{4*(k + 1)//M}.npz", c=P["c"], y=y, ym=0, pad=T3.R.Space.PAD); z = trace(z, k*TAU, (k + 1)*TAU); ee = float(np.abs(signed(ZEX["z"], P["c"])[0]).max())/a; mm_ = meas(P, y, (k + 1)*TAU, z); print(json.dumps(dict(rec=dict(k=k + 1, e_GX=ee, e_K=abs(mm_["E"]/kin_exact(ZEX["z"], (k + 1)*TAU) - 1), **mm_, **inf, S=inf["s_n"]/(n0 or 1.0), secs=time.time() - t0)), default=float), flush=True); abs(mm_["mass_L"]/mm_["area"] - 1) > 1e-9 and sys.exit("stopped: phase area differs from the curve area"); BW[-1] and sys.exit(f"stopped: points without a node, weight {BW[-1]:.1e} (B 7981179378)")
    print(json.dumps(dict(done=True)), flush=True)
def tools():
    """(m2): D's two integrals on the true circle (polar Gauss, checks the formulas) and through this tool's curve/points; (m3)."""
    setup(); g, w = np.polynomial.legendre.leggauss(60); rr, wr = a*(g + 1)/2, w*a/2; th = 2*np.pi*np.arange(200)/200; X, TH = np.meshgrid(rr, th, indexing="ij"); x, y = CTR[0] + X*np.cos(TH), CTR[1] + X*np.sin(TH); W = wr[:, None]*X*2*np.pi/200; vt = lambda x, y: (1 + (x - .6) + 2*(y - .55)**2, .5 - (x - .6)*(y - .55) + (x - .6)**2)
    f = f_L(x, y, .03, 1e-3, 1e-4); v = vt(x, y); F = float((W*(f[0]*v[0] + f[1]*v[1])).sum()); cx, cy = CTR[0] + a*np.cos(th), CTR[1] + a*np.sin(th); j = J_ds(cx, cy, np.cos(th)*a*2*np.pi/200, np.sin(th)*a*2*np.pi/200, .03, 1e-4); v = vt(cx, cy); L = -float((j[0]*v[0] + j[1]*v[1]).sum())
    S = RM.space(RM.make_c(NC, (0.10*N, 0.05*N), N))["S"]; x, y, w = S.pts["L"]; f = f_L(x, y, .03, 1e-3, 1e-4); v = vt(x, y); F2 = float(w @ (f[0]*v[0] + f[1]*v[1])); x, y = S.Xc.T; j = J_ds(x, y, S.Nv[:, 0]*S.wsig, S.Nv[:, 1]*S.wsig, .03, 1e-4); v = vt(x, y); L2 = -float((j[0]*v[0] + j[1]*v[1]).sum()); D = (-1.552393392123e-01, 3.173478006689e-02); xx = np.array([.5, .61]); z0 = max(np.abs(np.array(f_L(xx, xx, .03, rH, muH))).max(), np.abs(np.array(J_ds(xx, xx, 1., 1., .03, muH))).max())
    print(json.dumps(dict(circle=[F, L], rel_circle=[abs(F/D[0] - 1), abs(L/D[1] - 1)], spline=[F2, L2], rel_spline=[abs(F2/D[0] - 1), abs(L2/D[1] - 1)], m3=float(z0))))
def forms():
    """B 7959492952 (3): load vector, interface form against the volume form (Gauss 8/16 and 12/24), on the extended columns and on the kernel Z. Largest entry scale of the interface form."""
    global FV, FQ
    setup(); P = RM.space(RM.make_c(NC, (0.10*N, 0.05*N), N)); o = {}; L = {}
    for nm, fv, fq in (("iface", 0, 1), ("iface15", 0, 1.5), ("vol", 1, 1), ("vol15", 1, 1.5)): FV, FQ = fv, fq; L[nm] = force(P, TAU/2)
    d = 1/np.sqrt(np.diag(P["S"].E.T @ P["S"].M @ P["S"].E)); E = P["S"].E; Z = P["Z"]; Gz = Z.T @ P["S"].M @ Z
    for nm in ("iface15", "vol", "vol15"): x = d*(E.T @ (L[nm] - L["iface"])); b = d*(E.T @ L["iface"]); z = Z.T @ (L[nm] - L["iface"]); a = np.linalg.solve(Gz, z); o[nm] = dict(rel_vector=float(np.abs(x).max()/np.abs(b).max()), accel_in_space=float(np.sqrt(max(a @ z, 0))/(rL)))
    S0 = P["S"]; hL = np.arange(S0.ndof) < S0.off["H"]; Mr = np.where(hL, rL, rH)[:, None]*S0.M; Gr = Z.T @ Mr @ Z; n0 = 0.317101      # E 7959506938: one projection (acceleration), light phase, times T, over |u(0)|_L
    for nm in ("iface15", "vol", "vol15"): y = np.where(hL, Z @ np.linalg.solve(Gr, Z.T @ (L[nm] - L["iface"])), 0); o[nm]["duL_T_over_u0"] = float(np.sqrt(max(y @ (S0.M @ y), 0))*T/n0)
    o["scale_accel"] = float(np.sqrt((lambda z: z @ np.linalg.solve(Gz, z))(Z.T @ L["iface"]))/rL); o["col"] = [r, mm]; print(json.dumps(o))
if __name__ == "__main__": tools_d() if "--toolsd" in sys.argv else tools() if "--tools" in sys.argv else forms() if "--forms" in sys.argv else main()

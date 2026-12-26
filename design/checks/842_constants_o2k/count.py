"""o2-K (#842): count the constants and conditions of Lemmas K, L, N (note 187, section 5) on the REAL curves of the finished
base runs (theoremA setting, stop line tau h^4).  Not a proof.  Only the curve coefficients c1 of the state files s_%03d.npz are read
(key 'c1' only; no balance, momentum or error field is opened).  The flow w is the exact Taylor-Green field of the setting
(r3o2.u_tg: amplitude exp(-2 nu0 k^2 t), nu0 = 0.01, k = 2 pi).  K* rows (a)(i)(u) = crest/step/t4.Op.B.

flat / blocks / circ / Jmat / Amat / the gamma and k formulas / the scalar steps / kstar / the L-row perturbation are copied from
design/checks/842_k1.py and 842_lipL.py of branch design/842-local-balance (head 3c206d4e), unchanged in substance; added: run loader,
exact (traced) control curves, Lemma-N quantities, the real operator norms of K*, the lemma constant C_K for general r.

Usage: count.py --tools          known-answer rows
       count.py RUNROOT1 RUNROOT2 OUT.json    (RUNROOT1 = directory holding n24 n36 n48 r1000_* r1_*; RUNROOT2 = holding n60_run)"""
import os, sys, math, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "crest", "step"))
import t4
from curve import evalz
K2 = 2*math.pi; SAFE = 1.001; NU0 = 0.01
GS, GW = np.polynomial.legendre.leggauss(24)
amp = lambda t: math.exp(-2*NU0*K2*K2*t)
tg1 = lambda z: np.sin(K2*z.real)*np.cos(K2*z.imag) - 1j*np.cos(K2*z.real)*np.sin(K2*z.imag)
rot = lambda z: 1j*(z - (0.5473 + 0.5119j))
dot = lambda a, b: (np.conj(a)*b).real
perp = lambda p: -1j*p

# ---------------- copied (842_k1.py): flat constants of the basis
def quad(f, a=-10.0, b=10.0, sub=1):
    e = np.arange(a, b, 0.5/sub); x = (e[:, None] + (GS[None, :] + 1)/(4*sub)).ravel(); return float((np.tile(GW/(4*sub), len(e))*f(x)).sum())
def flat(ph, shift=0.5):
    J = np.arange(-6, 8); om = np.linspace(0, math.pi, 20001)
    sym = lambda d: sum(quad(lambda x: ph(x, d)*ph(x - j, d))*np.cos(j*om) for j in J)
    g, k1, k2 = sym(0), sym(1), sym(2)
    Dj = np.array([quad(lambda x: ph(x - shift)*ph(x - j, 1)) for j in J])
    D = (Dj[None, :]*np.exp(1j*np.outer(om[1:], J))).sum(1); A = D/(np.exp(1j*om[1:]) - 1)
    xs = np.linspace(0, 1, 2001)[:-1]
    P0 = max(sum(np.abs(ph(xs - k)) for k in range(-4, 6))); P1 = max(sum(np.abs(ph(xs - k, 1)) for k in range(-4, 6)))
    qa = lambda f: SAFE*quad(f, sub=64)
    n1 = qa(lambda x: np.abs(ph(x))); Md = np.array([qa(lambda x: np.abs(ph(x - shift))*np.abs(ph(x - j, 1))) for j in J])
    G0 = sum(qa(lambda x: np.abs(ph(x))*np.abs(ph(x - j))) for j in J)
    return dict(gmin=float(g.min()), gmax=float(g.max()), cI1=float(np.sqrt((k1/g).max())), cI2=float(np.sqrt((k2/g).max())),
                astar=float(min(np.abs(A).min(), abs((J*Dj).sum()))), Phi0=float(P0), Phi1=float(P1), n1=n1, G0=float(G0), G1=float(Md.sum()),
                G2=float((np.abs(J)*Md).sum()), Dj=Dj, J=J)
hat = lambda x, d=0: (np.maximum(1 - np.abs(x), 0) if d == 0 else np.where((x >= -1) & (x < 0), 1.0, 0.0) - np.where((x >= 0) & (x < 1), 1.0, 0.0)) if d < 2 else 0*x

def coeffs(P):
    Nc = len(P); A = np.zeros((Nc, Nc))
    for j in range(Nc):
        e = np.zeros(Nc, complex); e[j] = 1; A[:, j] = evalz(e, np.arange(Nc).astype(float)).real
    return np.linalg.solve(A, P)
def equal_arc(z, Nc):
    """nodal interpolant, nodes equal in arc length, of the closed curve sampled densely (and smoothly) by z (same as 842_k1.target)."""
    n = len(z); k = np.fft.fftfreq(n, 1/n); F = np.fft.fft(z)/n; keep = np.abs(F) > 1e-15*np.abs(F).max(); kk = k[keep]; Fk = F[keep]
    ev = lambda t, d=0: (Fk[None, :]*(1j*kk[None, :])**d*np.exp(1j*np.outer(t, kk))).sum(1)
    th = K2*np.arange(n)/n; sp = np.abs(ev(th, 1)); A = np.fft.fft(sp)/n; ka = np.abs(A) > 1e-17; ks = k[ka]; As = A[ka]; nz = ks != 0
    L = K2*As[~nz][0].real; s = lambda t: As[~nz][0].real*t + ((As[nz]/(1j*ks[nz]))[None, :]*(np.exp(1j*np.outer(t, ks[nz])) - 1)).sum(1).real
    t = K2*np.arange(Nc)/Nc
    for _ in range(60):
        dt = (s(t) - L*np.arange(Nc)/Nc)/np.abs(ev(t, 1)); t = t - dt
        if np.abs(dt).max() < 1e-15: break
    return coeffs(ev(t))

# ---------------- copied (842_k1.py): blocks of K* in the node frame
def circ(col_fun, Nc):
    M = np.zeros((Nc, Nc))
    for m in range(Nc):
        for d, v in col_fun: M[m, (m + d) % Nc] += v
    return M
def Jmat(Nc):
    Cs = np.tril(np.ones((Nc, Nc)), -1); return Cs - Cs.mean(0)[None, :]
def Amat(fc, Nc):
    J, Dj = fc["J"], fc["Dj"]; cs = np.cumsum(Dj); return circ([(int(q), -float(cs[i])) for i, q in enumerate(J[:-1])], Nc)
nrm2 = lambda M: float(np.linalg.norm(M, 2))
def blocks(op, c):
    Nc = op.Nc; W = op.W; sig = op.sig; T = op.Xp[:, 0] + 1j*op.Xp[:, 1]; w = np.abs(T); th = np.angle(T)
    Tk = evalz(c, np.arange(Nc).astype(float), 1); thk = np.angle(Tk)
    Dl = np.angle(np.exp(1j*(th[:, None] - thk[None, :])))
    Mu = np.stack([t4.pphi(sig - k - 0.5, Nc) for k in range(Nc)], 1); Ww = (W*w)[:, None]
    b = dict(G=(Ww*op.P).T @ op.P, G1=(Ww*op.P).T @ (op.P*(np.cos(Dl) - 1)), S=(Ww*op.P).T @ (op.P*np.sin(Dl)),
             D=(Ww*Mu).T @ op.dP, D1=(Ww*Mu).T @ (op.dP*(np.cos(Dl) - 1)), T=(Ww*Mu).T @ (op.dP*np.sin(Dl)))
    sf = np.r_[sig, np.arange(40*Nc)/40.0]; X1 = evalz(c, sf, 1); X2 = evalz(c, sf, 2); wf = np.abs(X1)
    geo = dict(wm=float(wf.min()), wp=float(wf.max()), vth=float(np.abs((np.conj(X1)*X2).imag/wf**2).max()), wd=float(np.abs((np.conj(X1)*X2).real/wf).max()),
               L=float((W*w).sum()), wst=np.abs(evalz(c, np.arange(Nc) + 0.5, 1)))
    Ra = np.zeros((2*Nc, Nc)); Rb = np.zeros((2*Nc, Nc)); k = np.arange(Nc)
    Ra[2*k, k] = np.sin(thk); Ra[2*k + 1, k] = -np.cos(thk); Rb[2*k, k] = np.cos(thk); Rb[2*k + 1, k] = np.sin(thk)
    return b, geo, Ra, Rb

def lemma_constants(fc, Nc, r, vth, om2, Lam):
    """gamma_1..5, k_i, P, Q, R, k_e and C_K (normal data, tangential mean) of Lemma K.  None where a gamma >= 1 (k undefined)."""
    g1 = 4.5*vth**2*r*fc["G0"]/fc["gmin"]; g2 = 3*(1 + r)*fc["G2"]/fc["astar"]*om2; g3 = 4.5*vth**2*r*fc["n1"]
    o = dict(g1=g1, g2=g2, g3=g3, g4=None, g5=None)
    if max(g1, g2, g3) >= 1: return o
    k1, k2, k3 = 1/(1 - g1), 1/(1 - g2), 1/(1 - g3); ke = k2*(1 + r)*r*fc["G1"]/fc["astar"]; Pc = 1 + k3*r*fc["n1"]; Qc = 3*k3*r*fc["n1"]; Rc = 3*k1*r*fc["G0"]/fc["gmin"]
    g4 = 1.125*Pc*ke*Lam*vth; o.update(k1=k1, k2=k2, k3=k3, ke=ke, P=Pc, Q=Qc, R=Rc, g4=g4)
    if g4 >= 1: return o
    k4 = 1/(1 - g4); g5 = Rc*k4*vth*(0.75*Pc*ke*Lam + Qc*vth); o.update(k4=k4, g5=g5)
    if g5 >= 1: return o
    k5 = 1/(1 - g5); Cb = k4*(0.75*Pc*ke*Lam + Qc*vth)
    # ||cdot||_L2(Gamma) <= (w+ gmax)^1/2 (|a| + |b|);  |F| <= (w+ n1 Phi0)^1/2 ||n.v||;  |cm| <= L^1/2 ||t.v||, L <= Nc w+
    CKn = math.sqrt(r)*math.sqrt(fc["gmax"]*fc["n1"]*fc["Phi0"])/fc["gmin"]*k5*k1*(1 + Cb)
    CKt = math.sqrt(fc["gmax"])*r*((1 + Cb)*k5*Rc*k4*k3*vth + k4*k3)
    o.update(k5=k5, Cb=Cb, CKn=CKn, CKt=CKt); return o

def kstar(op, vfun):
    v = vfun(op.X[:, 0] + 1j*op.X[:, 1]); vv = np.c_[v.real, v.imag]; vn = (vv*op.Nv).sum(1); vt = (vv*op.Xp).sum(1)
    rhs = np.r_[(op.W[:, None]*op.P*vn[:, None]).sum(0), (op.W*vt).sum(), np.zeros(op.Nc)]; cd, *_ = np.linalg.lstsq(op.B, rhs, rcond=None)
    return cd, float(np.abs(op.B @ cd - rhs).max()/max(np.abs(rhs).max(), 1e-300))

def curve_K(c, fc, seed=0):
    """Lemma K on one curve: geometry, gamma's, k's, C_K of the lemma; the slack of each proof step (lhs/rhs); the real norms of K*."""
    op = t4.Op(c); Nc = op.Nc; b, geo, Ra, Rb = blocks(op, c); wm, wp, vth, wd = geo["wm"], geo["wp"], geo["vth"], geo["wd"]; r = wp/wm; om2 = wd/wm; Lam = Nc*vth
    D0 = circ([(int(j), float(v)) for j, v in zip(fc["J"], fc["Dj"])], Nc); A = Amat(fc, Nc); J = Jmat(Nc); Z = np.eye(Nc) - 1.0/Nc
    Dw = b["D"] - geo["wst"][:, None]*D0; ev = np.linalg.eigvalsh(b["G"])
    steps = dict(S1a=wm*fc["gmin"]/ev[0], S1b=ev[-1]/(wp*fc["gmax"]), S2=nrm2(b["G1"])/(4.5*vth**2*wp*fc["G0"]), S3=nrm2(b["S"])/(3*vth*wp*fc["G0"]),
                 S4=nrm2(b["T"])/(3*vth*wp*fc["G1"]), S5=nrm2(b["D1"])/(4.5*vth**2*wp*fc["G1"]), S6=nrm2(Dw @ J @ Z)/(3*wd*fc["G2"]) if wd > 0 else 0.0,
                 S7=nrm2(np.linalg.inv(A))*fc["astar"], S8=nrm2(J @ Z)/(Nc/4))
    lc = lemma_constants(fc, Nc, r, vth, om2, Lam)
    pin = np.linalg.pinv(op.B); Kn = pin[:, :Nc]; Km = pin[:, Nc]
    xa = nrm2(Ra.T @ Kn)*wm*fc["gmin"]; ya = nrm2(Rb.T @ Kn)*wm*fc["gmin"]; xc = float(np.linalg.norm(Ra.T @ Km))*math.sqrt(Nc)*wm; yc = float(np.linalg.norm(Rb.T @ Km))*math.sqrt(Nc)*wm
    # real C_K: ||cdot||_L2(Gamma) over ||n.v||_L2(Gamma) (sup over all L2 functions on the quadrature points), and over ||t.v|| for the mean row
    sp = op.sp; Mass1 = (op.W*sp)[:, None]*op.P; Mass1 = Mass1.T @ op.P; Mass = np.zeros((2*Nc, 2*Nc)); Mass[0::2, 0::2] = Mass1; Mass[1::2, 1::2] = Mass1
    ew, eV = np.linalg.eigh(Mass); Mh = eV @ np.diag(np.sqrt(np.maximum(ew, 0))) @ eV.T
    sq = np.sqrt(op.W*sp); CKn_real = nrm2(Mh @ Kn @ (op.P*sq[:, None]).T); CKt_real = float(np.linalg.norm(Mh @ Km))*math.sqrt(geo["L"])
    res = float(np.linalg.norm(op.B @ pin @ op.B - op.B)/np.linalg.norm(op.B))
    return dict(Nc=Nc, r=r, vth=vth, om2=om2, Lam=Lam, Hc=geo["L"]/Nc, steps=steps, lemma=lc, xa=xa, ya=ya, xc=xc, yc=yc, CKn_real=CKn_real, CKt_real=CKt_real,
                rank=int(np.linalg.matrix_rank(op.B)), pinv_res=res), op

def curve_N(c, t, op=None):
    """Cdot = K*_X w(t) on curve c: (1) sup|d_s Cdot|, l_K = sup|d_sigma Cdot|, sup|psi| = sup|w(X) - Cdot|, sup|g|; returns coefficients too."""
    op = op or t4.Op(c); vf = lambda z: amp(t)*tg1(z); cd, res = kstar(op, vf); C = cd[0::2] + 1j*cd[1::2]; sig = op.sig
    sf = np.r_[sig, np.arange(40*op.Nc)/40.0]; X = evalz(c, sf); Xp = evalz(c, sf, 1); Cd = evalz(C, sf); Cdp = evalz(C, sf, 1); n = perp(Xp)/np.abs(Xp)
    psi = vf(X) - Cd
    return dict(dsC=float((np.abs(Cdp)/np.abs(Xp)).max()), lK=float(np.abs(Cdp).max()), psi=float(np.abs(psi).max()), g=float(np.abs(dot(n, psi)).max()),
                wmax=float(np.abs(vf(X)).max()), res=res), C, op

def pair_N(c0, C0, C1, op0, tau):
    """(2) ||d_s (Cdot(t + tau) - Cdot(t))||_L2(Gamma_t) / tau, d_s and the arc length of the curve at t."""
    sp = op0.sp; d = evalz(C1 - C0, op0.sig, 1); return float(np.sqrt((op0.W*sp*np.abs(d/sp)**2).sum()))/tau

def patterns(Nc):
    k = np.arange(Nc); rng = np.random.default_rng(1); b = np.zeros(Nc); b[Nc//8] = 1.0
    return {"saw": (-1.0)**k, "per3": np.cos(K2*k*round(Nc/3)/Nc), "bump": b, "rand": rng.uniform(-1, 1, Nc), "long": np.cos(2*K2*k/Nc)}
def curve_L(c0, t, h, vfun=None, op0=None, kdata=None):
    """Lemma L on a real curve Xh = c0: X = c0 + amp*d (patterns, nodal normal and tangent), ||d_s xi|| = 0.5 h^2 (premise L3).  Q = ||g(X) - g(Xh)|| / (||xi|| + ||d_s xi||);
    bracket = Lip(w) + ||psi||_inf + Lambda l_K, and the bound of ||psi||_inf in the note: (2 + (1 + r) Lambda) ||w||_inf."""
    vfun = vfun or (lambda z: amp(t)*tg1(z)); Nc = len(c0); op0 = op0 or t4.Op(c0); sig, W = op0.sig, op0.W; sp0 = op0.sp
    X1k = evalz(c0, np.arange(Nc).astype(float), 1); nrm = perp(X1k)/np.abs(X1k)
    cd0, _ = kstar(op0, vfun); C0 = cd0[0::2] + 1j*cd0[1::2]; X0 = evalz(c0, sig); Xp0 = evalz(c0, sig, 1); n0 = perp(Xp0)/sp0; w0 = vfun(X0); Cd0 = evalz(C0, sig); g0 = dot(n0, w0 - Cd0)
    l2 = lambda f: float(np.sqrt((W*sp0*np.abs(f)**2).sum())); Q = {}
    for comp in ("n", "t"):
        for pat, v in patterns(Nc).items():
            d = v*(nrm if comp == "n" else 1j*nrm); xip = evalz(d, sig, 1); a = 0.5*h*h/float(np.sqrt((W*np.abs(xip)**2/sp0).sum())); c1 = c0 + a*d; op1 = t4.Op(c1)
            cd1, _ = kstar(op1, vfun); C1 = cd1[0::2] + 1j*cd1[1::2]; X1 = evalz(c1, sig); Xp1 = evalz(c1, sig, 1); n1 = perp(Xp1)/np.abs(Xp1); g1 = dot(n1, vfun(X1) - evalz(C1, sig))
            xi = X1 - X0; Q[comp + "_" + pat] = l2(g1 - g0)/(l2(xi) + float(np.sqrt((W*np.abs(Xp1 - Xp0)**2/sp0).sum())))
    return Q

def trace(z, t0, t1, hs=2e-5):
    """exact transport by the Taylor-Green field of the setting (field as r3o2.trace, in the stretched time s(t) = (1 - exp(-c t))/c);
    classical RK4 with steps <= hs in s (no scipy in this environment; checked by the stream function in the tool rows)."""
    c = 2*NU0*K2*K2; s = lambda t: (1 - math.exp(-c*t))/c; a, b = s(t0), s(t1); n = max(1, int(math.ceil(abs(b - a)/hs))); h = (b - a)/n
    f = lambda q: np.sin(K2*q.real)*np.cos(K2*q.imag) - 1j*np.cos(K2*q.real)*np.sin(K2*q.imag); q = np.array(z, complex)
    for _ in range(n):
        k1 = f(q); k2 = f(q + h/2*k1); k3 = f(q + h/2*k2); k4 = f(q + h*k3); q = q + h/6*(k1 + 2*k2 + 2*k3 + k4)
    return q

def circle_threshold(fc):
    """smallest Nc with gamma_1..5 < 1 on a circle (r = 1, w' = 0, vth = 2 pi/Nc), by bisection (monotone in Nc)."""
    ok = lambda Nc: lemma_constants(fc, Nc, 1.0, K2/Nc, 0.0, K2).get("k5") is not None
    lo, hi = 8, 8
    while not ok(hi): lo, hi = hi, hi*2
    while hi - lo > 1:
        m = (lo + hi)//2
        if ok(m): hi = m
        else: lo = m
    return hi, lemma_constants(fc, hi, 1.0, K2/hi, 0.0, K2)

if "--tools" in sys.argv:
    ok = True; print("== tool rows (known answers)")
    fh = flat(hat); e = max(abs(fh["gmin"] - 1/3), abs(fh["gmax"] - 1), abs(fh["cI1"] - math.sqrt(12)))
    print(f"T1 flat routine on the hat: gmin {fh['gmin']:.10f} (1/3) gmax {fh['gmax']:.10f} (1) cI1 {fh['cI1']:.10f} (sqrt 12)", "OK" if e < 1e-9 else "NG"); ok &= e < 1e-9
    fc = flat(t4.phi); Nmin, d = circle_threshold(fc)
    p = 6.0e6 <= Nmin <= 6.6e6; print(f"T2 circle: smallest Nc with gamma_1..5 < 1 = {Nmin} (note 187: 6.3e6); at that Nc C_K normal {d["CKn"]:.3e}, tangential {d["CKt"]:.3e} (gamma_5 just below 1; the note quotes C_K about 4e5 for larger Nc: rows below)", "OK" if p else "NG"); ok &= p
    th = K2*np.arange(1024)/1024; zc = 0.5473 + 0.5119j + 0.26*np.exp(1j*th); c = equal_arc(zc, 48); r, op = curve_K(c, fc)
    p = abs(r["xa"] - 1) < 0.05 and r["r"] - 1 < 1e-6; print(f"T3 circle Nc = 48 (row T8 of 842_k1): |a| w- gmin/|F| = {r['xa']:.5f} (flat limit 1, pass within .05), r - 1 = {r['r'] - 1:.1e}, rank {r['rank']} of 96", "OK" if p and r["rank"] == 96 else "NG"); ok &= p and r["rank"] == 96
    for q in (2, 4, 16):
        d = lemma_constants(fc, q*Nmin, 1.0, K2/(q*Nmin), 0.0, K2); print(f"   circle Nc = {q} x Nmin: gamma_4 {d['g4']:.3f} gamma_5 {d['g5']:.3f}  C_K normal {d['CKn']:.3e} tangential {d['CKt']:.3e}")
    c = equal_arc(zc, 32)
    Q = curve_L(c, 0.0, 1/48, vfun=rot); e = max(Q.values()); print(f"T4 rigid rotation: max Q = {e:.1e} (known 0)", "OK" if e < 1e-9 else "NG"); ok &= e < 1e-9
    nr, C0, op0 = curve_N(c, 0.0); _, C1, _ = curve_N(c, 0.0); e = pair_N(c, C0, C1, op0, 1.0); print(f"T5 same curve, same time: Lemma-N (2) = {e:.1e} (known 0)", "OK" if e < 1e-14 else "NG"); ok &= e < 1e-14
    zr = trace(zc, 0.0, 0.075); psi_ = lambda q: np.sin(K2*q.real)*np.sin(K2*q.imag); e = float(np.abs(psi_(zr) - psi_(zc)).max()); e2 = float(np.abs(trace(zc, 0.0, 0.075, hs=1e-5) - zr).max())
    print(f"T6 trace to t = .075: stream function conserved to {e:.1e} (known 0), step halved: change {e2:.1e}", "OK" if max(e, e2) < 1e-11 else "NG"); ok &= max(e, e2) < 1e-11
    # T7 rigid rotation on the circle: K* w = i Omega X exactly, so sup|d_s Cdot| = 1 and psi = 0
    op = t4.Op(c); cd, _ = kstar(op, rot); C = cd[0::2] + 1j*cd[1::2]; e1 = float(np.abs(evalz(C, op.sig, 1)/op.sp).max()); e2 = float(np.abs(rot(evalz(c, op.sig)) - evalz(C, op.sig)).max())
    p = abs(e1 - 1) < 1e-10 and e2 < 1e-10; print(f"T7 rigid rotation: sup|d_s K*w| = {e1:.12f} (known 1), sup|psi| = {e2:.1e} (known 0)", "OK" if p else "NG"); ok &= p
    print("tools:", "all OK" if ok else "NG"); sys.exit(0 if ok else 1)

if __name__ == "__main__":
    root1, root2, outp = sys.argv[1:4]; fc = flat(t4.phi); Nmin, dthr = circle_threshold(fc)
    RUNS = [("n24", root1, 24, 24, 100), ("n36", root1, 36, 54, 100), ("n48", root1, 48, 96, 100), ("n60_run", root2, 60, 150, 100),
            ("r1000_24", root1, 24, 24, 1000), ("r1000_36", root1, 36, 54, 1000), ("r1000_48", root1, 48, 96, 1000), ("r1000_60", root1, 60, 150, 1000),
            ("r1_24", root1, 24, 24, 1), ("r1_36", root1, 36, 54, 1), ("r1_48", root1, 48, 96, 1),
            ("s60m", root1, 60, 150, 100), ("s60p", root1, 60, 150, 100)]
    T = 0.075; out = dict(flat={k: v for k, v in fc.items() if k not in ("Dj", "J")}, circle=dict(Nmin=Nmin, **{k: v for k, v in dthr.items() if v is not None}), runs={}, exact={})
    for name, root, N, M, rho in RUNS:
        d = os.path.join(root, name); tau = T/M; ks = sorted(set([0, M//4, M//2, 3*M//4, M])); rec = dict(N=N, M=M, rho=rho, steps={})
        if not os.path.exists(os.path.join(d, f"s_{M:03d}.npz")): rec["missing"] = True; out["runs"][name] = rec; print(name, "missing"); continue
        cK = lambda k: np.asarray(np.load(os.path.join(d, f"s_{k:03d}.npz"))["c1"])        # key c1 only
        allg = {i: 0.0 for i in ("g1", "g2", "g3")}; dsC = []; lK = []; n2 = []
        for k in range(M + 1):                                                                # all steps: gamma_1..3 maxima and Lemma N (1)(2)
            c = cK(k); op = t4.Op(c); nr, C, _ = curve_N(c, k*tau, op); dsC.append(nr["dsC"]); lK.append(nr["lK"])
            if k > 0: n2.append(pair_N(cprev, Cprev, C, opprev, tau))
            cprev, Cprev, opprev = c, C, op
            if k in ks:
                r, _ = curve_K(c, fc); r["N"] = nr; r["L"] = curve_L(c, k*tau, 1.0/N, op0=op); rec["steps"][k] = r
        rec["N_all"] = dict(dsC_max=max(dsC), dsC_min=min(dsC), lK_max=max(lK), n2_max=max(n2), n2_mean=float(np.mean(n2)), n2_med=float(np.median(n2)))
        out["runs"][name] = rec; print(name, "done", flush=True)
    # exact (traced) control curves: circle R .26 at the centre of the r = 100 runs, traced exactly, nodes equal in arc length; tau = T/M with tau N^2 = 1.8 as the runs
    th = K2*np.arange(1024)/1024; z0 = 0.5473 + 0.5119j + 0.26*np.exp(1j*th)
    for N in (24, 36, 48, 60, 96):
        Nc = 2*N//3; Mx = int(round(T*N*N/1.8)); tau = T/Mx; rec = dict(N=N, M=Mx, steps={}); prev = None; n2 = []; dsC = []; z = z0
        for k in range(Mx + 1):
            if k > 0: z = trace(z, (k - 1)*tau, k*tau)
            c = equal_arc(z, Nc); op = t4.Op(c); nr, C, _ = curve_N(c, k*tau, op); dsC.append(nr["dsC"])
            if prev: n2.append(pair_N(prev[0], prev[1], C, prev[2], tau))
            prev = (c, C, op)
            if k in (0, Mx//2, Mx): r, _ = curve_K(c, fc); r["N"] = nr; r["L"] = curve_L(c, k*tau, 1.0/N, op0=op); rec["steps"][k] = r
        rec["N_all"] = dict(dsC_max=max(dsC), n2_max=max(n2), n2_mean=float(np.mean(n2)), n2_med=float(np.median(n2)), tau=tau); out["exact"][str(N)] = rec; print("exact", N, "done", flush=True)
    json.dump(out, open(outp, "w"), default=float, indent=1); print("wrote", outp)

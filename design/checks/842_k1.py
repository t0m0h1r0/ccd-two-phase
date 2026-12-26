"""Lemma K (design/842_assumed_rows.md section 4.6d): L2 stability of the curve operator K* and the inverse
inequality of the curve space.  No fluid, one core, small matrices.  K* rows (a)(i)(u) are the real ones (crest/step/t4.Op.B).

Frame at node k: t_k = exp(i theta_k), n_k = -i t_k, cdot_k = b_k t_k + a_k n_k.  Delta_k(sigma) = theta(sigma) - theta_k.
 (a)  (G + G1) a + S b = F          G = int phi_m phi_k w,  G1 = .. w (cos Delta_k - 1),  S = .. w sin Delta_k
 (u') (D + D1) b - T a = rho 1      D = int mu_m phi_k' w,  D1 = .. w (cos Delta_k - 1),  T = .. w sin Delta_k,  mu_m = phi(. - m - 1/2)
 (i)  lc.b - ls.a = cm              lc_k = int phi_k w cos Delta_k,  ls_k = int phi_k w sin Delta_k
 D b = W* A e + Dw b,  e_m = b_{m+1} - b_m,  W* = diag w(m + 1/2),  A circulant with symbol D(omega)/(exp(i omega) - 1)
Usage: 842_k1.py --tools | 842_k1.py"""
import os, sys, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "crest", "step"))
import t4
from curve import evalz
TOOLS = "--tools" in sys.argv
K2 = 2*math.pi; R0 = 0.25; CTR = 0.60 + 0.55j; SAFE = 1.001
GS, GW = np.polynomial.legendre.leggauss(24)

# ---------- flat constants of the basis (integrals over half intervals: the pieces are polynomials there)
def quad(f, a=-10.0, b=10.0, sub=1):
    e = np.arange(a, b, 0.5/sub); x = (e[:, None] + (GS[None, :] + 1)/(4*sub)).ravel(); return float((np.tile(GW/(4*sub), len(e))*f(x)).sum())
def flat(ph, shift=0.5):
    """symbols and Schur constants of a basis function ph(x, d) with support inside [-3, 3)."""
    J = np.arange(-6, 8); om = np.linspace(0, math.pi, 20001)
    sym = lambda d: sum(quad(lambda x: ph(x, d)*ph(x - j, d))*np.cos(j*om) for j in J)
    g, k1, k2 = sym(0), sym(1), sym(2)
    Dj = np.array([quad(lambda x: ph(x - shift)*ph(x - j, 1)) for j in J])
    D = (Dj[None, :]*np.exp(1j*np.outer(om[1:], J))).sum(1); A = D/(np.exp(1j*om[1:]) - 1)
    xs = np.linspace(0, 1, 2001)[:-1]
    P0 = max(sum(np.abs(ph(xs - k)) for k in range(-4, 6))); P1 = max(sum(np.abs(ph(xs - k, 1)) for k in range(-4, 6)))
    qa = lambda f: SAFE*quad(f, sub=64)                                                  # integrands with kinks
    n1 = qa(lambda x: np.abs(ph(x))); Md = np.array([qa(lambda x: np.abs(ph(x - shift))*np.abs(ph(x - j, 1))) for j in J])
    G0 = sum(qa(lambda x: np.abs(ph(x))*np.abs(ph(x - j))) for j in J)
    return dict(gmin=float(g.min()), gmax=float(g.max()), cI1=float(np.sqrt((k1/g).max())), cI2=float(np.sqrt((k2/g).max())), cI2pi=float(np.sqrt(k2[-1]/g[-1])),
                iota=float((np.abs(D)/np.sqrt(g[1:]*k1[1:])).min()), iotapi=float(abs(D[-1])/math.sqrt(g[-1]*k1[-1])),
                Dsum=float(Dj.sum()), A0=float((J*Dj).sum()), astar=float(min(np.abs(A).min(), abs((J*Dj).sum()))), Api=float(abs(A[-1])),
                Phi0=float(P0), Phi1=float(P1), n1=n1, G0=float(G0), G1=float(Md.sum()), G2=float((np.abs(J)*Md).sum()), Dj=Dj, J=J)
hat = lambda x, d=0: (np.maximum(1 - np.abs(x), 0) if d == 0 else np.where((x >= -1) & (x < 0), 1.0, 0.0) - np.where((x >= 0) & (x < 1), 1.0, 0.0)) if d < 2 else 0*x

# ---------- curve (same construction as 842_z4.py): nodal interpolant of r = R0 (1 + a3 cos 3 theta), nodes equal in arc length
def target(Nc, a3):
    n = 4096; th = K2*np.arange(n)/n; k = np.fft.fftfreq(n, 1/n)
    z = CTR + R0*(1 + a3*np.cos(3*th))*np.exp(1j*th); F = np.fft.fft(z)/n
    keep = np.abs(F) > 1e-17*np.abs(F).max(); kk = k[keep]; Fk = F[keep]
    ev = lambda t, d=0: (Fk[None, :]*(1j*kk[None, :])**d*np.exp(1j*np.outer(t, kk))).sum(1)
    sp = np.abs(ev(th, 1)); A = np.fft.fft(sp)/n; ka = np.abs(A) > 1e-17; ks = k[ka]; As = A[ka]; nz = ks != 0
    L = K2*As[~nz][0].real
    s = lambda t: As[~nz][0].real*t + ((As[nz]/(1j*ks[nz]))[None, :]*(np.exp(1j*np.outer(t, ks[nz])) - 1)).sum(1).real
    t = K2*np.arange(Nc)/Nc
    for _ in range(60):
        dt = (s(t) - L*np.arange(Nc)/Nc)/np.abs(ev(t, 1)); t = t - dt
        if np.abs(dt).max() < 1e-15: break
    d1 = ev(t, 1); return ev(t), -1j*d1/np.abs(d1), L
def coeffs(P):
    Nc = len(P); A = np.zeros((Nc, Nc))
    for j in range(Nc):
        e = np.zeros(Nc, complex); e[j] = 1; A[:, j] = evalz(e, np.arange(Nc).astype(float)).real
    return np.linalg.solve(A, P)
def curve(Nc, a3, saw=0.0):
    P, nrm, L = target(Nc, a3); c = coeffs(P)
    return c + saw*(L/Nc)*(-1.0)**np.arange(Nc)*nrm                                      # saw: normal sawtooth of the coefficients, size saw*Hc

# ---------- the blocks of K* in the node frame, from the quadrature arrays of t4.Op
def blocks(c, ng=t4.NG):
    op = t4.Op(c, ng); Nc = op.Nc; W = op.W; sig = op.sig; T = op.Xp[:, 0] + 1j*op.Xp[:, 1]; w = np.abs(T); th = np.angle(T)
    Tk = evalz(c, np.arange(Nc).astype(float), 1); thk = np.angle(Tk)
    Dl = np.angle(np.exp(1j*(th[:, None] - thk[None, :])))                               # Delta_k(sigma_q), wrapped (used only where phi_k != 0)
    Mu = np.stack([t4.pphi(sig - k - 0.5, Nc) for k in range(Nc)], 1); Ww = (W*w)[:, None]
    b = dict(G=(Ww*op.P).T @ op.P, G1=(Ww*op.P).T @ (op.P*(np.cos(Dl) - 1)), S=(Ww*op.P).T @ (op.P*np.sin(Dl)),
             D=(Ww*Mu).T @ op.dP, D1=(Ww*Mu).T @ (op.dP*(np.cos(Dl) - 1)), T=(Ww*Mu).T @ (op.dP*np.sin(Dl)),
             lc=(Ww*op.P*np.cos(Dl)).sum(0), ls=(Ww*op.P*np.sin(Dl)).sum(0))
    sf = np.r_[sig, np.arange(40*Nc)/40.0]; X1 = evalz(c, sf, 1); X2 = evalz(c, sf, 2); wf = np.abs(X1)
    geo = dict(wm=float(wf.min()), wp=float(wf.max()), vth=float(np.abs((np.conj(X1)*X2).imag/wf**2).max()), wd=float(np.abs((np.conj(X1)*X2).real/wf).max()),
               L=float((W*w).sum()), wst=np.abs(evalz(c, np.arange(Nc) + 0.5, 1)))
    Ra = np.zeros((2*Nc, Nc)); Rb = np.zeros((2*Nc, Nc)); k = np.arange(Nc)
    Ra[2*k, k] = np.sin(thk); Ra[2*k + 1, k] = -np.cos(thk); Rb[2*k, k] = np.cos(thk); Rb[2*k + 1, k] = np.sin(thk)
    return op, b, geo, Ra, Rb
def circ(col_fun, Nc):
    M = np.zeros((Nc, Nc))
    for m in range(Nc):
        for d, v in col_fun: M[m, (m + d) % Nc] += v
    return M
def Jmat(Nc):
    """b = J e for sum-zero e: b_{m+1} - b_m = e_m, mean(b) = 0."""
    Cs = np.tril(np.ones((Nc, Nc)), -1); return Cs - Cs.mean(0)[None, :]
def Amat(fc, Nc):
    """circulant A with D0 b = A e:  A_q = -sum_{d <= q} D_d (finite: sum_d D_d = 0)."""
    J, Dj = fc["J"], fc["Dj"]; cs = np.cumsum(Dj); return circ([(int(q), -float(cs[i])) for i, q in enumerate(J[:-1])], Nc)
nrm2 = lambda M: float(np.linalg.norm(M, 2))

def steps(c, fc, ng=t4.NG, seed=0, quiet=False):
    op, b, geo, Ra, Rb = blocks(c, ng); Nc = op.Nc; wm, wp, vth, wd = geo["wm"], geo["wp"], geo["vth"], geo["wd"]; r = wp/wm; om2 = wd/wm; Lam = Nc*vth
    D0 = circ([(int(j), float(v)) for j, v in zip(fc["J"], fc["Dj"])], Nc); A = Amat(fc, Nc); J = Jmat(Nc); Z = np.eye(Nc) - 1.0/Nc       # Z: projector on sum-zero
    Dw = b["D"] - geo["wst"][:, None]*D0
    ev = np.linalg.eigvalsh(b["G"])
    rows = [("S1a lambda_min(G) >= w- gmin", wm*fc["gmin"], float(ev[0]), "ge"), ("S1b lambda_max(G) <= w+ gmax", float(ev[-1]), wp*fc["gmax"], "le"),
            ("S2  |G1| <= 4.5 vth^2 w+ Gam0", nrm2(b["G1"]), 4.5*vth**2*wp*fc["G0"], "le"), ("S3  |S| <= 3 vth w+ Gam0", nrm2(b["S"]), 3*vth*wp*fc["G0"], "le"),
            ("S4  |T| <= 3 vth w+ Gam1", nrm2(b["T"]), 3*vth*wp*fc["G1"], "le"), ("S5  |D1| <= 4.5 vth^2 w+ Gam1", nrm2(b["D1"]), 4.5*vth**2*wp*fc["G1"], "le"),
            ("S6  |Dw J| (sum-zero e) <= 3 sup|w'| Gam2", nrm2(Dw @ J @ Z), 3*wd*fc["G2"], "le"),
            ("S7  |A^-1| <= 1/alpha*", nrm2(np.linalg.inv(A)), 1/fc["astar"], "le"), ("S8  |J| (sum-zero e) <= Nc/4", nrm2(J @ Z), Nc/4, "le"),
            ("S9  D0 b = A e (identity, max abs)", float(np.abs(D0 @ J @ Z - A @ Z).max()), 1e-12, "le"), ("S10 1^T A^-1 = 1^T (max abs)", float(np.abs(np.linalg.inv(A).sum(0) - 1).max()), 1e-10, "le")]
    ok = True
    for name, lhs, rhs, kind in rows:
        good = lhs <= rhs*(1 + 1e-12); ok &= good
        if not quiet: print(f"   {name:44s} {lhs:.6e} {'<=' } {rhs:.6e}  ratio {lhs/max(rhs, 1e-300):.4f}", "OK" if good else "NG")
    # constants of the lemma
    g1 = 4.5*vth**2*r*fc["G0"]/fc["gmin"]; g2 = 3*(1 + r)*fc["G2"]/fc["astar"]*om2; g3 = 4.5*vth**2*r*fc["n1"]
    k1, k3 = 1/(1 - g1), 1/(1 - g3); ke = (1 + r)*r*fc["G1"]/fc["astar"]/(1 - g2); Pc = 1 + k3*r*fc["n1"]; Qc = 3*k3*r*fc["n1"]; Rc = 3*k1*r*fc["G0"]/fc["gmin"]
    g4 = 1.125*Pc*ke*Lam*vth; k4 = 1/(1 - g4) if g4 < 1 else float("inf"); g5 = Rc*k4*vth*(0.75*Pc*ke*Lam + Qc*vth) if g4 < 1 else float("inf")
    # the three scalar inequalities on the real solution (random data), and the real norms of the solution map
    rng = np.random.default_rng(seed); worst = [0.0, 0.0, 0.0]; pin = np.linalg.pinv(op.B); res = 0.0
    for it in range(24):
        F = rng.standard_normal(Nc)*wm if it % 3 else np.zeros(Nc); cm = rng.standard_normal()*math.sqrt(Nc)*wm*(0 if it % 3 == 1 else 1)
        rhs = np.r_[F, cm, np.zeros(Nc)]; cd = pin @ rhs; res = max(res, float(np.abs(op.B @ cd - rhs).max()/np.abs(rhs).max()))
        a = Ra.T @ cd; bb = Rb.T @ cd; e = np.roll(bb, -1) - bb; x, y, ne = np.linalg.norm(a), np.linalg.norm(bb), np.linalg.norm(e)
        Ft = np.linalg.norm(F)/(wm*fc["gmin"]); ct = abs(cm)/(math.sqrt(Nc)*wm); bbar = math.sqrt(Nc)*abs(bb.mean())
        # the three inequalities before dividing by (1 - gamma): valid whether or not gamma < 1
        i1 = wm*fc["gmin"]*x/(np.linalg.norm(F) + 4.5*vth**2*wp*fc["G0"]*x + 3*vth*wp*fc["G0"]*y)
        i2 = fc["astar"]*wm*ne/((1 + r)*(3*vth*wp*fc["G1"]*x + 4.5*vth**2*wp*fc["G1"]*y + 3*wd*fc["G2"]*ne))
        i3 = geo["L"]*abs(bb.mean())/(abs(cm) + 4.5*vth**2*wp*fc["n1"]*Nc*abs(bb.mean()) + wp*fc["n1"]*math.sqrt(Nc)*(Nc/4*ne + 3*vth*x))
        worst = [max(worst[0], i1), max(worst[1], i2), max(worst[2], i3)]
    good = max(worst) <= 1 and res < 1e-9; ok &= good; applies = max(g1, g2, g3, g4, g5) < 1
    Kn = pin[:, :Nc]; Km = pin[:, Nc]
    xa = nrm2(Ra.T @ Kn)*wm*fc["gmin"]; ya = nrm2(Rb.T @ Kn)*wm*fc["gmin"]; xc = float(np.linalg.norm(Ra.T @ Km))*math.sqrt(Nc)*wm; yc = float(np.linalg.norm(Rb.T @ Km))*math.sqrt(Nc)*wm
    out = dict(ok=ok, Nc=Nc, r=r, vth=vth, om2=om2, Lam=Lam, g=(g1, g2, g3, g4, g5), worst=worst, res=res, xa=xa, ya=ya, xc=xc, yc=yc, rank=int(np.linalg.matrix_rank(op.B)))
    if not quiet:
        print(f"   scalar steps on the real solution (24 random data): lhs/rhs max = (a) {worst[0]:.4f}, (e) {worst[1]:.4f}, (bbar) {worst[2]:.4f}; rows solved to {res:.1e}; rank B = {out['rank']} of {2*Nc}; gamma_1..5 < 1: {'yes' if applies else 'no'}", "OK" if good else "NG")
    return out

# ---------- Lemma A (section 4.6e): the comparison function of K* v on a smooth curve.
#   Cdot = a n + beta t,  a = n.v(X),  w (beta' + theta' a) = rho~ (constant: row (u)),  int w beta = int w t.v (row (i))
tg = lambda z: np.sin(K2*z.real)*np.cos(K2*z.imag) - 1j*np.cos(K2*z.real)*np.sin(K2*z.imag)   # Taylor-Green, size 1
rot = lambda z: 1j*(z - CTR)                                                                     # rigid rotation
def kstar(op, vfun):
    v = vfun(op.X[:, 0] + 1j*op.X[:, 1]); vv = np.c_[v.real, v.imag]; vn = (vv*op.Nv).sum(1); vt = (vv*op.Xp).sum(1)
    rhs = np.r_[(op.W[:, None]*op.P*vn[:, None]).sum(0), (op.W*vt).sum(), np.zeros(op.Nc)]; cd, *_ = np.linalg.lstsq(op.B, rhs, rcond=None)
    return cd[0::2] + 1j*cd[1::2]
NCH = 24
def chebint(n):
    """ascending Chebyshev points s_j in [0, 1] and the matrix Q with (Q f)_j = int_0^{s_j} f."""
    x = np.cos(np.pi*np.arange(n + 1)/n); cc = np.r_[2, np.ones(n - 1), 2]*(-1)**np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; dX = X - X.T; D = np.outer(cc, 1/cc)/(dX + np.eye(n + 1)); D = D - np.diag(D.sum(1))
    Ds = -2*D; Q = np.zeros((n + 1, n + 1)); Q[1:, 1:] = np.linalg.inv(Ds[1:, 1:])   # u(0) = 0, u' = f at the other points
    return (1 - x)/2, Q, Ds
SC, QC, DSC = chebint(NCH)
B3 = lambda x: x**3 - 1.5*x**2 + 0.5*x                                                  # Bernoulli-type cubic: odd about 0 (periodic) and about 1/2; B3'' jumps by -6 at the nodes
def slide(c, vfun, mutate=False):
    Nc = len(c); sig = (np.arange(Nc)[:, None] + SC[None, :]); sh = sig.shape; z = evalz(c, sig.ravel()); X1 = evalz(c, sig.ravel(), 1); X2 = evalz(c, sig.ravel(), 2)
    w = np.abs(X1); t = X1/w; n = -1j*t; thp = (np.conj(X1)*X2).imag/w**2; V = vfun(z); a = (np.conj(n)*V).real; tv = (np.conj(t)*V).real
    cum = lambda f: f.reshape(sh) @ QC.T                                                 # per node interval, from its left end
    def glob(f):                                                                         # cumulative from sigma = 0, and the total
        u = cum(f); tot = np.r_[0, np.cumsum(u[:, -1])]; return (u + tot[:-1, None]).ravel(), float(tot[-1])
    C1, T1 = glob(1/w); C2, T2 = glob(thp*a); rho = 0.0 if mutate else T2/T1
    b0 = rho*C1 - C2; beta = b0 + (glob(w*tv)[1] - glob(w*b0)[1])/glob(w)[1]
    cd = kstar(t4.Op(c), vfun); cdv = evalz(cd, sig.ravel())
    # ---- the broken part (section 4.6e.8): Cdot'' jumps by alpha [theta''] n at the nodes.  Z = -(B3({sigma})/6) alpha j n,  S = Cdot - Z
    kk = np.arange(Nc).astype(float); X1k = evalz(c, kk, 1); jk = (np.conj(X1k)*(evalz(c, kk + 1e-9, 3) - evalz(c, (kk - 1e-9) % Nc, 3))).imag/np.abs(X1k)**2   # jump of theta'' at node k
    sloc = np.tile(SC, Nc); jl = (jk[:, None]*(1 - SC[None, :]) + np.roll(jk, -1)[:, None]*SC[None, :]).ravel(); alpha = tv - beta
    nZ = -(B3(sloc)/6)*alpha*jl; Cd = a*n + beta*t; S = Cd - nZ*n; D2 = DSC @ DSC; qw = np.tile(QC[-1], Nc)
    C2 = Cd.reshape(sh) @ D2.T; jn = C2[:, 0] - np.roll(C2[:, -1], 1); pred = (alpha*n).reshape(sh)[:, 0]*jk                # numerical jump of Cdot'' at node k against alpha j n
    Pm = np.stack([t4.pphi(sig.ravel() - m, Nc) for m in range(Nc)], 1); Mu = np.stack([t4.pphi(sig.ravel() - m - 0.5, Nc) for m in range(Nc)], 1)
    FZ = Pm.T @ (qw*w*nZ); FZa = np.abs(Pm).T @ (qw*w*np.abs(nZ)); tZ = -(B3(sloc)/6)*alpha*jl*thp; qZ = Mu.T @ (qw*w*tZ); qZa = np.abs(Mu).T @ (qw*w*np.abs(tZ))
    def apx(Fv):                                                                         # sup of F - (nodal interpolant of F) and of its second derivative
        Wc = coeffs(Fv.reshape(sh)[:, 0]); return float(np.abs(Fv - evalz(Wc, sig.ravel())).max()), float(np.abs((Fv.reshape(sh) @ D2.T).ravel() - evalz(Wc, sig.ravel(), 2)).max()), Wc
    e0S, e2S, WS = apx(S); e0C, e2C, _ = apx(Cd); dv = cdv - evalz(WS, sig.ravel())
    br = dict(jmax=float(np.abs(jk).max()), jdiff=float(np.abs(np.roll(jk, -1) - jk).max()), jchk=float(np.abs(jn - pred).max()/max(np.abs(pred).max(), 1e-300)), jsz=float(np.abs(pred).max()),
              FZ=float(np.abs(FZ).max()), FZr=float(np.abs(FZ).max()/max(FZa.max(), 1e-300)), qZ=float(np.abs(qZ).max()), qZr=float(np.abs(qZ).max()/max(qZa.max(), 1e-300)),
              e0S=e0S, e2S=e2S, e0C=e0C, e2C=e2C, dn=float(np.abs((np.conj(n)*dv).real).max()), dt=float(np.abs((np.conj(t)*dv).real).max()), Hc=float(w.mean()),
              gZ=float(np.abs(a - (np.conj(n)*cdv).real - nZ).max()), nZ=float(np.abs(nZ).max()), jk=jk, X1k=X1k, c=c)
    return dict(Et=float(np.abs((np.conj(t)*cdv).real - beta).max()), En=float(np.abs((np.conj(n)*cdv).real - a).max()), amax=float(np.abs(tv - beta).max()),
                rho=rho, per=abs(rho*T1 - T2), bv=float(np.abs(beta - tv).max()), vth=float(np.abs(thp).max()), **br)

if TOOLS:
    ok = True; print("== tool rows (known answers)")
    xs = np.linspace(0, 1, 501)[:-1]; e1 = np.abs(sum(t4.phi(xs - k) for k in range(-4, 6)) - 1).max(); e2 = np.abs(sum(k*t4.phi(xs - k) for k in range(-4, 6)) - xs).max()
    print(f"T1 phi~ reproduces 1 and x: {e1:.1e}, {e2:.1e}  (known: 0)", "OK" if max(e1, e2) < 1e-13 else "NG"); ok &= max(e1, e2) < 1e-13
    fh = flat(hat); e = max(abs(fh["gmin"] - 1/3), abs(fh["gmax"] - 1), abs(fh["cI1"] - math.sqrt(12)))
    print(f"T2 routine on the hat function: gmin = {fh['gmin']:.10f} (known 1/3), gmax = {fh['gmax']:.10f} (known 1), cI1 = {fh['cI1']:.10f} (known sqrt 12 = {math.sqrt(12):.10f})", "OK" if e < 1e-9 else "NG"); ok &= e < 1e-9
    f0 = flat(t4.phi, shift=0.0); fc = flat(t4.phi)
    print(f"T3 without the half shift of mu: |A(pi)| = {f0['Api']:.2e}  (must be seen: 0, the sawtooth of b is not controlled);  with it: |A(pi)| = {fc['Api']:.6f}", "OK" if f0["Api"] < 1e-12 and fc["Api"] > 1e-3 else "NG"); ok &= f0["Api"] < 1e-12 and fc["Api"] > 1e-3
    e = max(abs(fc["Dsum"]), abs(fc["A0"] - 1)); print(f"T4 sum_j D_j = {fc['Dsum']:.1e} (known 0), A(0) = sum_j j D_j = {fc['A0']:.12f} (known 1)", "OK" if e < 1e-12 else "NG"); ok &= e < 1e-12
    Nc = 48; rng = np.random.default_rng(1); sig, W = t4.nodes(Nc, 25); P0 = np.stack([t4.pphi(sig - k, Nc) for k in range(Nc)], 1); P2 = np.stack([t4.pphi(sig - k, Nc, 2) for k in range(Nc)], 1)
    rat = lambda u: math.sqrt(float((W*(P2 @ u)**2).sum()/(W*(P0 @ u)**2).sum())); rr = max(rat(rng.standard_normal(Nc)) for _ in range(200)); rs = rat((-1.0)**np.arange(Nc))
    good = rr <= fc["cI2"]*(1 + 1e-12) and abs(rs/fc["cI2pi"] - 1) < 1e-10
    print(f"T5 inverse inequality, direct: max over 200 random splines {rr:.6f} <= cI2 = {fc['cI2']:.6f};  sawtooth {rs:.8f} = sqrt(k2/g)(pi) = {fc['cI2pi']:.8f}", "OK" if good else "NG"); ok &= good
    c = curve(32, 0.1); op, b, geo, Ra, Rb = blocks(c); Nc = 32; sh = np.eye(Nc) - np.roll(np.eye(Nc), -1, axis=0)                      # row m minus row m+1
    e = max(np.abs(op.Rn @ Ra - b["G"] - b["G1"]).max(), np.abs(op.Rn @ Rb - b["S"]).max(), np.abs(op.Rm @ Rb - b["lc"]).max(), np.abs(op.Rm @ Ra + b["ls"]).max(),
            np.abs(op.G @ Rb - sh @ (b["D"] + b["D1"])).max(), np.abs(op.G @ Ra + sh @ b["T"]).max())/np.abs(op.B).max()
    print(f"T6 the blocks reproduce the rows of t4.Op.B in the node frame: max abs diff / max|B| = {e:.1e}  (known: 0)", "OK" if e < 1e-12 else "NG"); ok &= e < 1e-12
    op2, b2, *_ = blocks(c, ng=17); e = max(np.abs(b2[k] - b[k]).max()/np.abs(b[k]).max() for k in b)
    print(f"T7 other discretisation (Gauss 17 per half interval): max rel. change of the blocks {e:.1e}  (must be < 1e-8)", "OK" if e < 1e-8 else "NG"); ok &= e < 1e-8
    r = steps(curve(48, 0.0), fc, quiet=True); e = abs(r["xa"] - 1)
    print(f"T8 circle, Nc = 48: |a| / (|F|/(w- gmin)) max = {r['xa']:.6f}  (flat limit: 1), speed ratio r - 1 = {r['r'] - 1:.1e}, sup|w'|/w- = {r['om2']:.1e}", "OK" if e < 0.05 else "NG"); ok &= e < 0.05
    Q1 = QC @ np.cos(3*SC); e = np.abs(Q1 - np.sin(3*SC)/3).max(); print(f"T9 cumulative integral of cos(3s) on [0, 1]: max error {e:.1e}  (known: sin(3s)/3)", "OK" if e < 1e-13 else "NG"); ok &= e < 1e-13
    r = slide(curve(32, 0.1), rot); e = max(r["Et"], r["En"], r["bv"], abs(r["rho"]))
    print(f"T10 rigid rotation: sup|t.cdot - beta| = {r['Et']:.1e}, sup|n.cdot - a| = {r['En']:.1e}, sup|beta - t.v| = {r['bv']:.1e}, rho~ = {r['rho']:.1e}  (known: 0, no slide)", "OK" if e < 1e-10 else "NG"); ok &= e < 1e-10
    r1 = slide(curve(32, 0.1), tg); r2 = slide(curve(32, 0.1), tg, mutate=True)
    print(f"T11 Taylor-Green: with rho~ sup|t.cdot - beta| = {r1['Et']:.2e};  wrong comparison (rho~ = 0): {r2['Et']:.2e}  (must be seen: > 100 times larger)", "OK" if r2["Et"] > 100*r1["Et"] else "NG"); ok &= r2["Et"] > 100*r1["Et"]
    jj = np.array([float(t4.phi(np.array([k + 1e-9]), 3)[0] - t4.phi(np.array([k - 1e-9]), 3)[0]) for k in range(-3, 4)]); ex = np.array([1, -6, 15, -20, 15, -6, 1])/60.0; e = min(np.abs(jj - ex).max(), np.abs(jj + ex).max()); k6 = jj[3]/(-20.0)
    print(f"T12 jumps (right - left) of the third derivative of phi~ at its knots -3..3: {np.round(jj, 6).tolist()}  (known: the 6th-difference pattern (1, -6, 15, -20, 15, -6, 1)/60 up to one sign, size 1/3 at the centre; max diff {e:.1e}; measured sign: centre = {jj[3]:+.6f}, so [X'''] = {k6:+.6f} * (6th difference of the coefficients))", "OK" if e < 1e-6 else "NG"); ok &= e < 1e-6
    r = slide(curve(48, 0.0), tg); cc = r["c"]; Rp = np.abs(cc - cc.mean()).mean(); dth = K2/48; d6 = sum(cf*np.roll(cc, -q) for cf, q in zip((1, -6, 15, -20, 15, -6, 1), range(-3, 4))); j2 = (np.conj(r["X1k"])*k6*d6).imag/np.abs(r["X1k"])**2    # other route: basis jumps times the 6th difference of the coefficients
    ex = Rp*(2*math.sin(dth/2))**6/60/np.abs(r["X1k"]).mean(); e = max(np.abs(r["jk"]/j2 - 1).max(), np.abs(np.abs(r["jk"])/ex - 1).max())
    print(f"T13 circle, Nc = 48: jump of theta'' at the nodes = {r['jk'].mean():+.6e};  other route (coefficients) {j2.mean():+.6e};  size, closed form R'(2 sin(dth/2))^6/(60 w) = {ex:.6e}  (max rel. diff {e:.1e}; dth^5/60 = {dth**5/60:.6e})", "OK" if e < 1e-4 else "NG"); ok &= e < 1e-4
    e = np.abs(DSC @ DSC @ np.sin(3*SC) + 9*np.sin(3*SC)).max(); print(f"T14 second derivative of sin(3s) on the points: max error {e:.1e}  (known: -9 sin(3s))", "OK" if e < 1e-8 else "NG"); ok &= e < 1e-8
    r = slide(curve(32, 0.1), rot); e = max(r["e0S"], r["nZ"]); print(f"T15 rigid rotation: sup|n.Z| = {r['nZ']:.1e}, sup|S - W| = {r['e0S']:.1e}  (known: 0: no slide, no broken part, Cdot in the curve space)", "OK" if e < 1e-10 else "NG"); ok &= e < 1e-10
    r = slide(curve(32, 0.1), tg); print(f"T16 Taylor-Green, a3 = 0.1, Nc = 32: jump of Cdot'' at the nodes against alpha j n: max diff / max = {r['jchk']:.1e}  (must be < 1e-3; size of the jump {r['jsz']:.2e})", "OK" if r["jchk"] < 1e-3 else "NG"); ok &= r["jchk"] < 1e-3
    print("tools:", "all OK" if ok else "NG"); sys.exit(0 if ok else 1)

fc = flat(t4.phi)
print("== 1. flat constants of phi~ (support [-3, 3), piecewise degree 5, C2)")
for k in ("gmin", "gmax", "cI1", "cI2", "cI2pi", "astar", "Api", "iota", "iotapi", "Phi0", "Phi1", "n1", "G0", "G1", "G2"): print(f"   {k:6s} = {fc[k]:.6f}")
print(f"   pi^2 = {math.pi**2:.6f}; cI2/pi^2 = {fc['cI2']/math.pi**2:.6f};  iota = min |D|/sqrt(g s1): the angle between span(mu_m) and the derivatives of the curve space, in L2 (1 = same space)")
print("\n== 2. the steps of the proof on real operators (lhs, rhs, lhs/rhs)")
allok = True; tab = []
for a3, saw in ((0.0, 0.0), (0.1, 0.0), (0.3, 0.0), (0.1, 0.02), (0.1, 0.1)):
    for N in (24, 48, 96):
        Nc = 2*N//3; print(f" a3 = {a3}, saw = {saw}, N = {N}, Nc = {Nc}")
        r = steps(curve(Nc, a3, saw), fc); allok &= r["ok"]; tab.append((a3, saw, N, r))
print("\n== 3. geometry, the small numbers gamma_1..5 of the lemma, and the real norms of the solution map")
print("   a3   saw   N   Nc   r-1       vth      om2      Lam     g1      g2      g3      g4       g5        xa      ya      xc        yc")
for a3, saw, N, r in tab:
    g = r["g"]; print(f"   {a3:<4} {saw:<5} {N:<3} {r['Nc']:<4} {r['r'] - 1:.2e}  {r['vth']:.4f}   {r['om2']:.4f}   {r['Lam']:.3f}   {g[0]:.4f}  {g[1]:.4f}  {g[2]:.4f}  {g[3]:.3e}  {g[4]:.3e}  {r['xa']:.4f}  {r['ya']:.4f}  {r['xc']:.3e}  {r['yc']:.4f}")
print("   xa = max |a| w- gmin/|F|, ya = max |b| w- gmin/|F| (cm = 0);  xc = |a| sqrt(Nc) w-/|cm|, yc = |b| sqrt(Nc) w-/|cm| (F = 0)")
print("\n== 4. where the conditions of the lemma hold: circle (r = 1, w' = 0, vth = 2 pi/Nc)")
def gam(Nc, Lam=K2, r=1.0, om2=0.0):
    vth = Lam/Nc; g1 = 4.5*vth**2*r*fc["G0"]/fc["gmin"]; g2 = 3*(1 + r)*fc["G2"]/fc["astar"]*om2; g3 = 4.5*vth**2*r*fc["n1"]
    if max(g1, g2, g3) >= 1: return None
    k1, k3 = 1/(1 - g1), 1/(1 - g3); ke = (1 + r)*r*fc["G1"]/fc["astar"]/(1 - g2); Pc = 1 + k3*r*fc["n1"]; Qc = 3*k3*r*fc["n1"]; Rc = 3*k1*r*fc["G0"]/fc["gmin"]
    g4 = 1.125*Pc*ke*Lam*vth
    if g4 >= 1: return None
    k4 = 1/(1 - g4); g5 = Rc*k4*vth*(0.75*Pc*ke*Lam + Qc*vth)
    if g5 >= 1: return None
    k5 = 1/(1 - g5); Ca = k5*k1; Cac = k5*Rc*k4*k3*vth; Cb = k4*(0.75*Pc*ke*Lam + Qc*vth)
    CKn = math.sqrt(fc['gmax']*fc['n1']*fc['Phi0'])/fc['gmin']*Ca*(1 + Cb); CKt = math.sqrt(fc['gmax'])*((1 + Cb)*Cac + k4*k3)   # r = 1: |cdot|_L2(Gamma) <= CKn |f_n| + CKt |f_t|
    return dict(g4=g4, g5=g5, Ca=Ca, Cac=Cac, Cb=Cb, k4k3=k4*k3, CKn=CKn, CKt=CKt)
Nc = 8
while gam(Nc) is None: Nc += 1
print(f"   smallest Nc with gamma_1..5 < 1: {Nc}")
for q in (Nc, 2*Nc, 4*Nc, 16*Nc):
    d = gam(q); print(f"   Nc = {q:7d}: g4 = {d['g4']:.4f}, g5 = {d['g5']:.4f};  |a| <= {d['Ca']:.3f} Ft + {d['Cac']:.3e} ct;  |b| <= {d['k4k3']:.3f} ct + {d['Cb']:.2f} |a|;  C_K: {d['CKn']:.1f} (normal data), {d['CKt']:.2f} (tangential mean)")
print("\n== 5. Lemma A: K* v against the comparison function a n + beta t (Taylor-Green).  sup over 25 Chebyshev points per node interval")
sl = lambda a, b, ha, hb: math.log(a/b)/math.log(ha/hb)
for a3 in (0.0, 0.1, 0.3):
    prev = None; print(f" a3 = {a3}:   N    Nc   sup|t.cdot - beta|  slope   sup|n.cdot - a|  slope   sup|slide alpha|   rho~        vth = sup|theta'|")
    for N in (24, 36, 48, 60, 96, 144) + ((192, 288, 384) if a3 == 0.3 else ()):                 # a3 = 0.3: finer grids, to see whether the low slopes are pre-asymptotic
        r = slide(curve(2*N//3, a3), tg); s1 = f"{sl(prev[1], r['Et'], N, prev[0]):+.2f}" if prev else "  -  "; s2 = f"{sl(prev[2], r['En'], N, prev[0]):+.2f}" if prev else "  -  "
        print(f"          {N:4d} {2*N//3:4d}   {r['Et']:.4e}       {s1}   {r['En']:.4e}    {s2}   {r['amax']:.4f}          {r['rho']:+.6f}   {r['vth']:.4f}"); prev = (N, r["Et"], r["En"])
print("\n== 6. the broken part of the comparison function (section 4.6e.8).  j = jump of theta'' at the nodes; Z = -(B3/6) alpha j n; S = Cdot - Z; W = nodal interpolant of S")
for a3, NN in ((0.0, (24, 36, 48, 60, 96)), (0.1, (36, 48, 60, 96, 144)), (0.3, (96, 144, 192, 288, 384))):
    prev = None; keys = ("jmax", "jdiff", "FZ", "qZ", "e0S", "e2S", "e2C", "dn", "dt")
    print(f" a3 = {a3}:  N   Nc   " + "   ".join(f"{k:>9s} slope" for k in keys) + "    jchk     FZ/abs   qZ/abs   sup|n.Z|/sup|g|  sup|g - n.Z|")
    for N in NN:
        r = slide(curve(2*N//3, a3), tg); row = "   ".join(f"{r[k]:.3e} " + (f"{sl(prev[k], r[k], N, prev['N']):+5.2f}" if prev else "  -  ") for k in keys)
        print(f"         {N:4d} {2*N//3:4d}   {row}    {r['jchk']:.1e}  {r['FZr']:.4f}   {r['qZr']:.4f}   {r['nZ']/r['En']:.4f}           {r['gZ']:.4e}"); prev = dict(r, N=N)
print("\nall steps:", "OK" if allok else "NG"); sys.exit(0 if allok else 1)

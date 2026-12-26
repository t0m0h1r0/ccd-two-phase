"""(z4) small model, no fluid: the curve side of K* when a smooth field is read on a numerical curve.
Text: design/842_assumed_rows.md section 4.6b.  K* rows (a)(i)(u) and the least squares are the real ones
(crest/step/t4.Op.B, crest/step/curve.evalz).  The field v is analytic (not a discrete space), the curve is
the nodal interpolant of a smooth closed curve (equal arc nodes) plus a normal perturbation xi of the coefficients.

g(sigma)   = n . ( v(X(sigma)) - (K*v)(sigma) )   normal gap per unit tau (the part '(I - K*)(w.n)' of (z4))
alpha      = t . ( v - K*v )                      slide of the nodes against the fluid
Sd         = sup | (id - I_M)(g_xi - g_0) |       between M = SPN*Nc samples, node parameter
D2d        = || d_s^2 (g_xi - g_0) ||_{L2(Gamma)}
Usage: 842_z4.py --tools | 842_z4.py"""
import os, sys, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "crest", "step"))
import t4
from curve import evalz
TOOLS = "--tools" in sys.argv
K2 = 2*math.pi; R0 = 0.25; CTR = 0.60 + 0.55j
tg = lambda z: np.sin(K2*z.real)*np.cos(K2*z.imag) - 1j*np.cos(K2*z.real)*np.sin(K2*z.imag)   # Taylor-Green, size 1
rot = lambda z: 1j*(z - CTR)                                                                     # rigid rotation
tra = lambda z: np.full(np.shape(z), 0.3 - 0.7j)                                                 # translation

# ---------- curve: nodal interpolant of r(theta) = R0 (1 + a3 cos 3 theta), nodes equal in arc length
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

# ---------- K* of an analytic field (rows and least squares of t4.Op)
def kstar(op, vfun, mutate=False):
    v = vfun(op.X[:, 0] + 1j*op.X[:, 1]); vv = np.c_[v.real, v.imag]
    vn = (vv*(op.nhat if mutate else op.Nv)).sum(1); vt = (vv*op.Xp).sum(1)          # mutate: unit normal in row (a) (wrong weight)
    Cn = (op.W[:, None]*op.P*vn[:, None]).sum(0); Cm = (op.W*vt).sum()
    rhs = np.r_[Cn, Cm, np.zeros(op.Nc)]; cd, *_ = np.linalg.lstsq(op.B, rhs, rcond=None)
    res = op.B @ cd - rhs
    return cd[0::2] + 1j*cd[1::2], float(np.abs(res).max()/max(np.abs(rhs).max(), 1e-300))
def gap(c, cd, vfun, sig):
    z = evalz(c, sig); T = evalz(c, sig, 1); u = T/np.abs(T); D = vfun(z) - evalz(cd, sig)
    return (np.conj(-1j*u)*D).real, (np.conj(u)*D).real                                # normal gap, slide alpha

# ---------- between-sample error of the trigonometric interpolant (same routine as 842_z2max.py)
def interp(v, K):
    M = len(v); F = np.fft.fft(v)/M; G = np.zeros(K*M, complex); h = M//2
    G[:h] = F[:h]; G[-h + 1:] = F[h + 1:]; G[h] = F[h]/2; G[-h] = F[h]/2
    return np.fft.ifft(G*K*M).real
def between(gfun, c, Nc, spn, K=8):
    """sup and L2(Gamma) of (id - I_M) g, M = spn*Nc samples equally spaced in the node parameter."""
    M = spn*Nc; sig = np.arange(K*M)*Nc/(K*M); g = gfun(sig); e = g - interp(g[::K], K)
    sp = np.abs(evalz(c, sig, 1)); return float(np.abs(e).max()), float(np.sqrt((e*e*sp).sum()*Nc/(K*M)))

# ---------- derivatives in arc length on each node interval (Chebyshev-Lobatto, NCH+1 points)
NCH = 20
def cheb(n):
    x = np.cos(np.pi*np.arange(n + 1)/n); cc = np.r_[2, np.ones(n - 1), 2]*(-1)**np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; dX = X - X.T; D = np.outer(cc, 1/cc)/(dX + np.eye(n + 1)); D = D - np.diag(D.sum(1))
    w = np.zeros(n + 1); th = np.pi*np.arange(n + 1)/n; v = np.ones(n - 1)                # Clenshaw-Curtis (n even)
    for k in range(1, n//2): v -= 2*np.cos(2*k*th[1:-1])/(4*k*k - 1)
    v -= np.cos(n*th[1:-1])/(n*n - 1); w[0] = w[-1] = 1/(n*n - 1); w[1:-1] = 2*v/n
    return x, D, w
XC, DC, WC = cheb(NCH)
def arcnorms(gfun, c, Nc):
    """sup|g|, ||g||, ||d_s g||, ||d_s^2 g|| in L2(Gamma)."""
    sig = (np.arange(Nc)[:, None] + (XC[None, :] + 1)/2).ravel(); g = gfun(sig).reshape(Nc, NCH + 1)
    T = evalz(c, sig, 1); T2 = evalz(c, sig, 2); sp = np.abs(T).reshape(Nc, -1); spp = ((np.conj(T)*T2).real/np.abs(T)).reshape(Nc, -1)
    g1 = 2*g @ DC.T; g2 = 4*g @ (DC @ DC).T; gs = g1/sp; gss = (g2 - g1*spp/sp)/sp**2; W = WC[None, :]/2*sp
    return float(np.abs(g).max()), float(np.sqrt((W*g*g).sum())), float(np.sqrt((W*gs*gs).sum())), float(np.sqrt((W*gss*gss).sum()))

# ---------- constants of K* (normal part): L2(Gamma) stability, second derivative, leak of the tangential row (i)
def kconst(op, h):
    Nc = op.Nc; W = op.W; sp = op.sp; T = op.Xp[:, 0] + 1j*op.Xp[:, 1]
    z2 = evalz(op._c, op.sig, 2); z3 = evalz(op._c, op.sig, 3); u = T/sp
    om = (np.conj(T)*z2).imag/sp**2; spp = (np.conj(T)*z2).real/sp; omp = (np.conj(T)*z3).imag/sp**2 - 2*om*spp/sp
    n0 = -1j*u; n1 = 1j*om*n0; n2 = (-om**2 + 1j*omp)*n0                                 # n, n', n'' in sigma
    d2P = np.stack([t4.pphi(op.sig - k, Nc, 2) for k in range(Nc)], 1)
    def E(nv, B):                                                                       # (q, 2Nc): nv . (sum_k cdot_k B_qk)
        M = np.zeros((len(W), 2*Nc)); M[:, 0::2] = B*nv.real[:, None]; M[:, 1::2] = B*nv.imag[:, None]; return M
    E0 = E(n0, op.P); E1 = E(n1, op.P) + E(n0, op.dP); E2 = E(n2, op.P) + 2*E(n1, op.dP) + E(n0, d2P)
    Ess = (E2 - E1*(spp/sp)[:, None])/(sp**2)[:, None]
    pin = np.linalg.pinv(op.B); Kn = pin[:, :Nc]; Km = pin[:, Nc]
    G = (W[:, None]*op.P*sp[:, None]).T @ op.P; Lc = np.linalg.cholesky(G)               # input norm^2 = C^T G^-1 C  (min over f with moments C)
    wq = np.sqrt(W*sp)[:, None]
    c1 = np.linalg.norm(wq*(E0 @ Kn @ Lc), 2); c3 = np.linalg.norm(wq*(Ess @ Kn @ Lc), 2)*h*h
    Ltot = (W*sp).sum(); c2 = np.linalg.norm(wq[:, 0]*(E0 @ Km))*math.sqrt(Ltot); c2s = np.linalg.norm(wq[:, 0]*(Ess @ Km))*math.sqrt(Ltot)*h*h
    return float(c1), float(c3), float(c2), float(c2s)
def mkop(c):
    op = t4.Op(c); op._c = c; return op

def patterns(Nc):
    k = np.arange(Nc); rng = np.random.default_rng(1); b = np.zeros(Nc); b[Nc//8] = 1.0
    return {"saw": (-1.0)**k, "per3": np.cos(K2*k*round(Nc/3)/Nc), "bump": b, "rand": rng.uniform(-1, 1, Nc), "long": np.cos(2*K2*k/Nc)}

def case(N, a3, vfun, pat=None, spn=64, xis=1e-3, ng=None, K=8):
    """one row. pat None: unperturbed curve. xis = ||d_s xi||_{L2(Gamma)} of the perturbation (linear regime)."""
    Nc = 2*N//3; h = 1.0/N; P, nrm, L = target(Nc, a3); c0 = coeffs(P)
    op0 = t4.Op(c0) if ng is None else t4.Op(c0, ng); op0._c = c0; cd0, res0 = kstar(op0, vfun)
    g0 = lambda s: gap(c0, cd0, vfun, s)[0]; al = lambda s: gap(c0, cd0, vfun, s)[1]
    out = dict(N=N, Nc=Nc, h=h, L=L, res=res0, op=op0, c0=c0)
    out["sup0"], out["l20"], out["d10"], out["d20"] = arcnorms(g0, c0, Nc); out["S0"], out["S0l2"] = between(g0, c0, Nc, spn, K)
    a = arcnorms(al, c0, Nc); out["amax"], out["arms"] = a[0], a[1]/math.sqrt(L)
    if pat is None: return out
    d = patterns(Nc)[pat]*nrm; n0 = lambda s: -1j*evalz(c0, s, 1)/np.abs(evalz(c0, s, 1))
    xi1 = lambda s: (np.conj(n0(s))*evalz(d.astype(complex), s)).real                 # normal displacement for unit amplitude
    amp = xis/arcnorms(xi1, c0, Nc)[2]; c1 = c0 + amp*d
    op1 = t4.Op(c1) if ng is None else t4.Op(c1, ng); cd1, res1 = kstar(op1, vfun)
    gd = lambda s: gap(c1, cd1, vfun, s)[0] - g0(s)
    xi = lambda s: amp*xi1(s); nx = arcnorms(xi, c0, Nc)
    out["xis"] = nx[2]; out["xisup"] = float(np.abs(np.gradient(xi(np.arange(64*Nc)/64.0), 1/64.0)/np.abs(evalz(c0, np.arange(64*Nc)/64.0, 1))).max())
    out["supd"], out["l2d"], out["d1d"], out["d2d"] = arcnorms(gd, c0, Nc); out["Sd"], out["Sdl2"] = between(gd, c0, Nc, spn, K)
    k0 = (Nc//8) + 0.5; out["a_at"] = float(al(np.array([k0]))[0]); out["res1"] = res1
    return out

# ---------- signed integral  I(W, g) = int W (g - I_M g) dsigma  (what the total momentum row (R6) sums: rho * int y_j j_n ds).
# int W g: Gauss 20 on NSUB panels per node interval.  int W I_M g = Nc * sum_k G_k What(-k): exact Fourier coefficients of W for |k| <= M/2.
GS, GW = np.polynomial.legendre.leggauss(20); NSUB = 16
def signed(Wfun, gfun, Nc, spn=64, nyq=True):
    M = spn*Nc; xi = (GS + 1)/2/NSUB; sig = (np.arange(Nc*NSUB)[:, None]/NSUB + xi[None, :]).ravel(); wq = np.tile(GW/2/NSUB, Nc*NSUB)
    Wv = Wfun(sig)*wq; A = float((Wv*gfun(sig)).sum())
    G = np.fft.fft(gfun(np.arange(M)*Nc/M))/M; k = np.fft.fftfreq(M, 1/M); th = K2*sig/Nc; Wh = np.zeros(M, complex)
    for a in range(0, M, 64): Wh[a:a + 64] = (np.exp(1j*np.outer(k[a:a + 64], th)) @ Wv)/Nc            # What(-k), in blocks (memory)
    h = M//2; B = (G*Wh).sum() - G[h]*Wh[h] + (G[h]*Wh[h].real if nyq else 0.0)
    return A - Nc*float(B.real)
def signed_case(N, a3, pat, xis, comp, spn=64):
    """difference made by xi of the signed integral with W = v_comp |X'| ; and the norm bound ||v_comp||_{L2(Gamma)} * ||(id - I_M)(g_xi - g_0)||_{L2(Gamma)}."""
    Nc = 2*N//3; P, nrm, L = target(Nc, a3); c0 = coeffs(P); cd0, _ = kstar(mkop(c0), tg)
    d = patterns(Nc)[pat]*nrm; n0 = lambda s: -1j*evalz(c0, s, 1)/np.abs(evalz(c0, s, 1))
    amp = xis/arcnorms(lambda s: (np.conj(n0(s))*evalz(d.astype(complex), s)).real, c0, Nc)[2]; c1 = c0 + amp*d; cd1, _ = kstar(mkop(c1), tg)
    pick = (lambda z: tg(z).real) if comp == "x" else (lambda z: tg(z).imag)
    W = lambda c: (lambda s: pick(evalz(c, s))*np.abs(evalz(c, s, 1)))
    g0 = lambda s: gap(c0, cd0, tg, s)[0]; g1 = lambda s: gap(c1, cd1, tg, s)[0]
    I0 = signed(W(c0), g0, Nc, spn); I1 = signed(W(c1), g1, Nc, spn)
    sig, wq = (np.arange(Nc*NSUB)[:, None]/NSUB + ((GS + 1)/2/NSUB)[None, :]).ravel(), np.tile(GW/2/NSUB, Nc*NSUB)
    wn = math.sqrt(float((wq*pick(evalz(c0, sig))**2*np.abs(evalz(c0, sig, 1))).sum()))
    return I1 - I0, I0, wn*between(lambda s: g1(s) - g0(s), c0, Nc, spn)[1], wn*between(g0, c0, Nc, spn)[1]

if TOOLS:
    ok = True; print("== tool rows (known answers).  a3 = 0.1, N = 48 unless said")
    r = case(48, 0.1, tra); e = r["sup0"]; print(f"T1 translation: sup|g| = {e:.2e}  (known: 0, round-off)", "OK" if e < 1e-12 else "NG"); ok &= e < 1e-12
    r = case(48, 0.1, rot); e = r["sup0"]; print(f"T2 rigid rotation: sup|g| = {e:.2e}, max|alpha| = {r['amax']:.2e}  (known: 0)", "OK" if max(e, r["amax"]) < 1e-12 else "NG"); ok &= max(e, r["amax"]) < 1e-12
    r = case(48, 0.1, rot, "saw"); e = r["supd"]; print(f"T3 rigid rotation on a sawtooth curve: sup|g_xi - g_0| = {e:.2e}  (known: 0; xi alone makes no gap)", "OK" if e < 1e-12 else "NG"); ok &= e < 1e-12
    Nc = 32; P, nrm, L = target(Nc, 0.1); c0 = coeffs(P); op = mkop(c0); cdm, _ = kstar(op, rot, mutate=True)
    e = arcnorms(lambda s: gap(c0, cdm, rot, s)[0], c0, Nc)[0]; print(f"T4 wrong row (unit normal in (a)), rotation: sup|g| = {e:.2e}  (must be seen: > 1e-6)", "OK" if e > 1e-6 else "NG"); ok &= e > 1e-6
    M = 64; p = K2*np.arange(8*M)/(8*M); f = np.cos((M//2 + 3)*p); e = np.abs(f - interp(f[::8], 8)).max(); print(f"T5 alias cos((M/2+3)p), M = 64: sup = {e:.6f}  (known: 2 sin-type alias, sup = 2 on the grid up to 1e-2)", "OK" if abs(e - 2) < 2e-2 else "NG"); ok &= abs(e - 2) < 2e-2
    f = lambda s: np.sin(K2*s/Nc) + 0.3*np.cos(3*K2*s/Nc); a = arcnorms(f, coeffs(target(Nc, 0.0)[0]), Nc); Lc = K2*R0
    ex2 = math.sqrt(Lc*((1/R0**2)**2*0.5 + (0.3*9/R0**2)**2*0.5))                       # circle: s = R0 * angle (nodal interpolant of the circle, |X'| const up to 1e-6)
    e = abs(a[3]/ex2 - 1); print(f"T6 d_s^2 on a circle: ||d_s^2 f|| = {a[3]:.8f}, known {ex2:.8f}, rel. diff {e:.1e}", "OK" if e < 1e-4 else "NG"); ok &= e < 1e-4
    r1 = case(48, 0.1, tg, "saw", xis=1e-3); r2 = case(48, 0.1, tg, "saw", xis=1e-4); q = r1["d2d"]/r2["d2d"]; q2 = r1["Sd"]/r2["Sd"]
    print(f"T7 linear in xi (amplitude x10): D2d ratio {q:.4f}, Sd ratio {q2:.4f}  (known: 10)", "OK" if abs(q - 10) < 0.05 and abs(q2 - 10) < 0.2 else "NG"); ok &= abs(q - 10) < 0.05 and abs(q2 - 10) < 0.2
    r3 = case(48, 0.1, tg, "saw", xis=1e-3, ng=17, K=16); e1 = abs(r3["d2d"]/r1["d2d"] - 1); e2 = abs(r3["Sd"]/r1["Sd"] - 1)
    print(f"T8 other discretisation (Gauss 17 per half interval, fine grid x16): D2d rel. change {e1:.1e}, Sd rel. change {e2:.1e}  (must be < 2e-2)", "OK" if max(e1, e2) < 2e-2 else "NG"); ok &= max(e1, e2) < 2e-2
    print(f"T9 rows of K* (a)(i)(u) for Taylor-Green: max residual / max rhs = {r1['res']:.1e} (plain), {r1['res1']:.1e} (sawtooth)  (the system is solved exactly if ~1e-13)", "OK" if max(r1["res"], r1["res1"]) < 1e-9 else "NG"); ok &= max(r1["res"], r1["res1"]) < 1e-9
    Nc = 24; M = 64*Nc; th = lambda s: K2*s/Nc
    e = abs(signed(lambda s: 1 + 0.3*np.cos(th(s)) + np.abs(np.sin(th(s)/2)), lambda s: np.cos(3*th(s)) + np.sin(5*th(s)), Nc)); print(f"T10 signed integral, band-limited g, W with a kink: {e:.2e}  (known: 0)", "OK" if e < 1e-12 else "NG"); ok &= e < 1e-12
    v = signed(lambda s: np.cos((M//2 - 3)*th(s)), lambda s: np.cos((M//2 + 3)*th(s)), Nc); e = abs(v + Nc/2); print(f"T11 signed integral, alias pair: {v:.10f}  (known: -Nc/2 = {-Nc/2})", "OK" if e < 1e-9 else "NG"); ok &= e < 1e-9
    v = signed(lambda s: np.cos((M//2)*th(s)), lambda s: np.cos((M//2)*th(s)), Nc); v2 = signed(lambda s: np.cos((M//2)*th(s)), lambda s: np.cos((M//2)*th(s)), Nc, nyq=False)
    print(f"T12 Nyquist mode: {v:.2e} (known: 0);  without the Nyquist term: {v2:.6f} (must be seen: Nc/2 = {Nc/2})", "OK" if abs(v) < 1e-9 and abs(v2 - Nc/2) < 1e-9 else "NG"); ok &= abs(v) < 1e-9 and abs(v2 - Nc/2) < 1e-9
    q = lambda s: (s - np.floor(s))**2*(1 - (s - np.floor(s)))**2; v = signed(lambda s: np.ones_like(s), q, Nc); ex = Nc*(1/64)**4/30
    print(f"T13 Euler-Maclaurin, g = x^2(1-x)^2 on each node interval (third derivative jumps -24 at nodes), W = 1: {v:.6e}  (known: Nc d^4/30 = {ex:.6e})", "OK" if abs(v/ex - 1) < 1e-4 else "NG"); ok &= abs(v/ex - 1) < 1e-4
    print("tools:", "all OK" if ok else "NG"); sys.exit(0 if ok else 1)

NS = [24, 36, 48, 60, 96, 144]
sl = lambda a, b, ha, hb: math.log(a/b)/math.log(ha/hb)
for a3, name in ((0.1, "deformed (a3 = 0.1)"), (0.0, "circle")):
    print(f"\n== 1. smooth curve, {name}, Taylor-Green.  g = n.(v - K*v)")
    print("N Nc | sup|g| | ||d_s^2 g|| | slope | max|alpha| rms | sup (id-I_M)g | lemma Z bound 0.117 d^1.5 (D2+D1)")
    prev = None; rows = {}
    for N in NS:
        r = case(N, a3, tg); rows[N] = r; dl = r["L"]/(64*r["Nc"]); zb = 0.117*dl**1.5*(r["d20"] + r["d10"])
        s = "" if prev is None else f"{sl(r['d20'], prev['d20'], r['h'], prev['h']):.2f}"
        print(f"{N} {r['Nc']} | {r['sup0']:.3e} | {r['d20']:.3e} | {s} | {r['amax']:.4f} {r['arms']:.4f} | {r['S0']:.2e} | {zb:.2e}"); prev = r
    print(f"\n== 2. K* constants (normal part), {name}")
    print("N | c1 = ||n.K*f||/||f|| | c3 = h^2 ||d_s^2(n.K*f)||/||f|| | c2 = leak of row (i) | c2s = h^2 d_s^2 of it")
    for N in NS:
        c1, c3, c2, c2s = kconst(rows[N]["op"], rows[N]["h"]); print(f"{N} | {c1:.4f} | {c3:.4f} | {c2:.3e} | {c2s:.3e}")
    print(f"\n== 3. perturbed curve, {name}, Taylor-Green.  per unit ||d_s xi||_L2 (linear).  ms = 64 Nc h / L")
    print("pattern N | D2d/xis * h^2 | slope of D2d/xis | Sd/xis | slope | Sd/(xisup) | Sdl2/xis | slope | sup|gd|/xisup | alpha at bump")
    for pat in ("saw", "per3", "bump", "rand", "long"):
        prev = None
        for N in NS:
            r = case(N, a3, tg, pat); x = r["xis"]
            s1 = s2 = s3 = ""
            if prev is not None:
                s1 = f"{sl(r['d2d']/x, prev['d2d']/prev['xis'], r['h'], prev['h']):.2f}"; s2 = f"{sl(r['Sd']/x, prev['Sd']/prev['xis'], r['h'], prev['h']):.2f}"; s3 = f"{sl(r['Sdl2']/x, prev['Sdl2']/prev['xis'], r['h'], prev['h']):.2f}"
            print(f"{pat} {N} | {r['d2d']/x*r['h']**2:.4f} | {s1} | {r['Sd']/x:.3e} | {s2} | {r['Sd']/r['xisup']:.3e} | {r['Sdl2']/x:.3e} | {s3} | {r['supd']/r['xisup']:.4f} | {r['a_at']:.4f}"); prev = r
print("\n== 4. samples per node interval (deformed, N = 48, sawtooth and bump): Sd/xisup")
for spn in (16, 32, 64, 128):
    r = case(48, 0.1, tg, "saw", spn=spn); b = case(48, 0.1, tg, "bump", spn=spn); print(f"spn {spn} | saw {r['Sd']/r['xisup']:.3e} | bump {b['Sd']/b['xisup']:.3e}")
print("\n== 5. lemma Z on the slide term (deformed): Sd  vs  0.117 d^1.5 (D2d + D1d)")
for pat in ("saw", "bump"):
    for N in NS:
        r = case(N, 0.1, tg, pat); dl = r["L"]/(64*r["Nc"]); zb = 0.117*dl**1.5*(r["d2d"] + r["d1d"]); print(f"{pat} {N} | Sd {r['Sd']:.3e} | bound {zb:.3e} | ratio {r['Sd']/zb:.2e}")
print("\n== 6. smooth part (xi = 0) between samples against h^4 and the stop line per unit tau, line/tau = C_Q h^4/(2 sqrt(2 pi a)), C_Q = .01, a = .25 (Taylor-Green of size 1)")
print("a3 N | sup(id-I_M)g / h^4 | / (line/tau) | L2(Gamma) of (id-I_M)g / h^4 | / (line/tau * sqrt(L))")
for a3 in (0.0, 0.02, 0.1):
    for N in NS:
        r = case(N, a3, tg); h4 = r["h"]**4; ln = 0.01*h4/(2*math.sqrt(K2*0.25)); print(f"{a3} {N} | {r['S0']/h4:.4f} | {r['S0']/ln:.3f} | {r['S0l2']/h4:.4f} | {r['S0l2']/(ln*math.sqrt(r['L'])):.3f}")

print("\n== 7. signed integral  int v_j (id - I_M) g ds  (row (R6) of the total momentum), difference made by xi.  a3 = 0.1.  Id = I(xi) - I(0)")
print("pattern comp N | Id at ||xi_s|| = 3e-3 | / norm bound | Id at 3e-2 | / norm bound | ratio of Id (x10 amplitude) | Id/xis^2 at 3e-2 | slope | I(0) | / norm bound")
for pat in ("saw", "bump", "rand", "per3", "long"):
    for comp in ("x", "y"):
        prev = None
        for N in (24, 36, 48, 60, 96):
            a, i0, nb, nb0 = signed_case(N, 0.1, pat, 3e-3, comp); b, _, nb2, _ = signed_case(N, 0.1, pat, 3e-2, comp); q = b/9e-4
            s = "" if prev is None else f"{math.log(abs(q)/abs(prev[0]))/math.log((1/N)/(1/prev[1])):.2f}"
            print(f"{pat} {comp} {N} | {a:.3e} | {abs(a)/nb:.2e} | {b:.3e} | {abs(b)/nb2:.2e} | {b/a:.1f} | {q:.3e} | {s} | {i0:.3e} | {abs(i0)/nb0:.2e}"); prev = (q, N)

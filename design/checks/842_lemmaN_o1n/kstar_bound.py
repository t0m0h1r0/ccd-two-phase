"""o1-N (#842): measure, for the comparison nodal velocity Cdot := K*_{Xhat} w,
  (1) A1 = sup_sigma |d_s Cdot|                      (d_s = |Xhat'|^{-1} d_sigma)
  (2) A2 = ||d_s(Cdot(t+tau) - Cdot(t))||_{L2(Gamma)} / tau,   tau = c_tau h^2, h = 1/N, N = 3 Nc / 2
on smooth curves (circle, ellipse, trefoil) and on the same curves traced exactly by the Taylor-Green flow.
No flow equation is solved.

Definitions (written here, not imported):
  phi~ = B5 + B5''/60 (centred quintic B-spline), note 190 sec. 2 (nodal values 8/15, 2/9, 1/90).
  X(sigma) = sum_k c_k phi~(sigma - k), periodic, Nc coefficients (note 190 sec. 3).
  K* (note 190 sec. 5; t4.py Op.B rows, r3o2.py curve_ops_w lstsq): least squares of
    (a) int phi~(s-m) cdot.N ds = int phi~(s-m) w.N ds            (Nc rows)
    (b) int X'.cdot ds = int w.X' ds                                (1 row)
    (c) int (mu_m - mu_{m+1}) X'.cdot' ds = 0, mu_m = phi~(s-m-1/2) (Nc rows)
  N = (y', -x').  Here w is one smooth field, so {v}_w = w.  Both sides use the same Gauss points
  (NG per half interval); the scheme uses the operator points on the left and curve points on the right.
  Xhat = nodal interpolant (periodic, circulant) of the exact curve at labels sigma = k (a quasi-interpolant
  in the curve space).  Labels: angle for the initial curves; Lagrangian labels for the traced curves.

The only use of the repository scripts: tool row T6 compares the matrix B with crest/step/t4.py Op(c).B
and phi~ with crest/step/ba.py S1 (definition cross-check).

Usage:  kstar_bound.py --tools   |   kstar_bound.py [--out results.json]
"""
import sys, os, math, json, time
import numpy as np
from math import comb

# ---------------------------------------------------------------- basis
def phit(x, d=0):
    """phi~^(d)(x) = B5^(d) + B5^(d+2)/60 via truncated powers; support [-3, 3]. Even function:
    evaluated at -|x| (fewer cancelling terms) and f^(d)(x) = (-1)^d f^(d)(-x) for x > 0."""
    x = np.asarray(x, float); sg = np.where(x > 0, (-1.0)**d, 1.0); x0 = x; x = -np.abs(x); out = np.zeros(x.shape)
    for j in range(7):
        s = x + 3 - j; sp = np.where(s > 0, s, 0.0); cf = (-1)**j*comb(6, j)
        # B5 = (1/120) sum cf s_+^5 ; B5'' = (1/6) sum cf s_+^3
        p5 = 5 - d; p3 = 3 - d
        t5 = (math.factorial(5)//math.factorial(p5))*sp**p5/120 if p5 >= 0 else 0
        t3 = ((math.factorial(3)//math.factorial(p3))*sp**p3/6 if p3 > 0 else (np.where(s > 0, 1.0, 0.0) if p3 == 0 else 0))/60
        out += cf*(t5 + t3)
    out[np.abs(x) >= 3] = 0.0
    return out*sg

def pphit(x, Nc, d=0):
    return sum(phit(x - p*Nc, d) for p in (-1, 0, 1))

# ---------------------------------------------------------------- curve space
SYM = None
def interp_coef(Z):
    """complex nodal values Z_k = X(k) -> coefficients c (periodic circulant solve)."""
    Nc = len(Z); th = 2*np.pi*np.fft.fftfreq(Nc)
    sym = 8/15 + 2*(2/9)*np.cos(th) + 2*(1/90)*np.cos(2*th)
    return np.fft.ifft(np.fft.fft(Z)/sym)

def evalc(c, sig, d=0):
    """X^(d)(sig) for complex coefficient vector c (dense, fine for Nc <= 256)."""
    Nc = len(c); sig = np.asarray(sig, float)
    j0 = np.floor(sig).astype(int); out = np.zeros(sig.shape, complex)
    for o in range(-2, 4):
        k = j0 + o; out += c[k % Nc]*phit(sig - k, d)
    return out

def basis_mat(sig, Nc, shift=0.0, d=0):
    """(q, k) matrix phi~^(d)(sig_q - k - shift), periodic, sparse-banded built dense."""
    P = np.zeros((len(sig), Nc)); j0 = np.floor(sig - shift).astype(int)
    for o in range(-2, 4):
        k = j0 + o; P[np.arange(len(sig)), k % Nc] += phit(sig - shift - k, d)
    return P

def nodes(Nc, ng):
    g, w = np.polynomial.legendre.leggauss(ng); xi = (g + 1)/4; w = w/4
    return (np.arange(2*Nc)[:, None]/2 + xi[None, :]).ravel(), np.tile(w, 2*Nc)

# ---------------------------------------------------------------- K*
class KStar:
    def __init__(s, c, ng=25):
        Nc = len(c); s.Nc = Nc; s.c = c; s.sig, s.W = nodes(Nc, ng)
        z = evalc(c, s.sig); zp = evalc(c, s.sig, 1)
        s.X = np.c_[z.real, z.imag]; s.Xp = np.c_[zp.real, zp.imag]; s.Nv = np.c_[s.Xp[:, 1], -s.Xp[:, 0]]
        P = basis_mat(s.sig, Nc); dP = basis_mat(s.sig, Nc, d=1)
        Mh = basis_mat(s.sig, Nc, shift=0.5); Dh = Mh - np.roll(Mh, -1, axis=1)      # mu_m - mu_{m+1}
        W = s.W; s.P = P
        # unknown layout: [cdot_x (Nc), cdot_y (Nc)]
        Ra = np.hstack([(W[:, None]*P*s.Nv[:, d:d+1]).T @ P for d in range(2)])
        Rb = np.hstack([(W[:, None]*P*s.Xp[:, d:d+1]).sum(0) for d in range(2)])[None, :]
        Rc = np.hstack([(W[:, None]*Dh*s.Xp[:, d:d+1]).T @ dP for d in range(2)])
        s.B = np.vstack([Ra, Rb, Rc]); s.sv = np.linalg.svd(s.B, compute_uv=False)
    def apply(s, wfun):
        v = wfun(s.X[:, 0], s.X[:, 1]); W = s.W
        Fa = (W[:, None]*s.P*(v*s.Nv).sum(1)[:, None]).sum(0); Fb = (W*(v*s.Xp).sum(1)).sum()
        rhs = np.r_[Fa, Fb, np.zeros(s.Nc)]
        x, *_ = np.linalg.lstsq(s.B, rhs, rcond=None)
        res = float(np.linalg.norm(s.B @ x - rhs)/max(np.linalg.norm(rhs), 1e-300))
        return x[:s.Nc] + 1j*x[s.Nc:], res

def ds_stats(c, cd, nsub=32, ng=12):
    """sup |d_s Cdot| on nsub uniform points per interval (plus Gauss), and the L2(Gamma) norm of d_s Cdot."""
    Nc = len(c); sig = (np.arange(Nc)[:, None] + (np.arange(nsub)[None, :] + 0.5)/nsub).ravel()
    sp = np.abs(evalc(c, sig, 1)); A = np.abs(evalc(cd, sig, 1))/sp
    g, w = np.polynomial.legendre.leggauss(ng); s2 = (np.arange(Nc)[:, None] + (g[None, :] + 1)/2).ravel(); W = np.tile(w/2, Nc)
    sp2 = np.abs(evalc(c, s2, 1)); d2 = np.abs(evalc(cd, s2, 1))/sp2
    return float(A.max()), float(np.sqrt(np.sum(W*sp2*d2**2)))

def l2_ds_diff(c0, cd0, c1, cd1, ng=12):
    """|| d_s1 Cdot1 - d_s0 Cdot0 ||_{L2(Gamma_0)}, both read at the same label sigma (arc weight of Gamma_0)."""
    Nc = len(c0); g, w = np.polynomial.legendre.leggauss(ng); s2 = (np.arange(Nc)[:, None] + (g[None, :] + 1)/2).ravel(); W = np.tile(w/2, Nc)
    sp0 = np.abs(evalc(c0, s2, 1)); sp1 = np.abs(evalc(c1, s2, 1))
    f = evalc(cd1, s2, 1)/sp1 - evalc(cd0, s2, 1)/sp0
    return float(np.sqrt(np.sum(W*sp0*np.abs(f)**2)))

# ---------------------------------------------------------------- flows and curves
K2 = 2*np.pi; NU0 = 0.01; CTR = (0.60, 0.55)
def amp(t): return math.exp(-2*NU0*K2*K2*t)
def tg(t):
    e = amp(t)
    return lambda x, y: np.c_[e*np.sin(K2*x)*np.cos(K2*y), -e*np.cos(K2*x)*np.sin(K2*y)]
def tg_rhs(t, z):
    n = len(z)//2; x, y = z[:n], z[n:]; e = amp(t)
    return np.r_[e*np.sin(K2*x)*np.cos(K2*y), -e*np.cos(K2*x)*np.sin(K2*y)]

def shape(name, th):
    if name == "circle": r = 0.25*np.ones_like(th); return CTR[0] + r*np.cos(th) + 1j*(CTR[1] + r*np.sin(th))
    if name == "ellipse": return CTR[0] + 0.30*np.cos(th) + 1j*(CTR[1] + 0.20*np.sin(th))
    if name == "trefoil": r = 0.25*(1 + 0.2*np.cos(3*th)); return CTR[0] + r*np.cos(th) + 1j*(CTR[1] + r*np.sin(th))
    raise ValueError(name)

def traced(name, Nc, times):
    """exact Lagrangian trace of the labels th_k = 2 pi k / Nc to each time (DOP853, rtol 1e-13)."""
    from scipy.integrate import solve_ivp
    z0 = shape(name, 2*np.pi*np.arange(Nc)/Nc)
    out = {}
    ts = sorted(set(times))
    if ts[0] == 0.0: out[0.0] = z0
    tt = [t for t in ts if t > 0]
    if tt:
        sol = solve_ivp(tg_rhs, (0, max(tt)), np.r_[z0.real, z0.imag], method="DOP853", rtol=1e-13, atol=1e-15, t_eval=tt)
        for i, t in enumerate(sol.t): out[float(tt[i])] = sol.y[:Nc, i] + 1j*sol.y[Nc:, i]
    return out

# ---------------------------------------------------------------- tool rows
def tools():
    rows = []; ok = True
    def row(name, val, tol, note=""):
        nonlocal ok
        g = bool(val <= tol); ok &= g; rows.append((name, val, tol, g, note)); print(f"{name:52s} {val:.3e}  tol {tol:.0e}  {'OK' if g else 'NG'}  {note}")
    # T0 basis values
    v = phit(np.array([0., 1., 2., 3.])); d1 = phit(np.array([0., 1., 2.]), 1); d2 = phit(np.array([0., 1., 2.]), 2)
    row("T0 phi~ nodal (8/15,2/9,1/90,0)", np.abs(v - [8/15, 2/9, 1/90, 0]).max(), 1e-14)
    row("T0 phi~' nodal (0,-2/5,-1/20)", np.abs(d1 - [0, -2/5, -1/20]).max(), 1e-13)
    row("T0 phi~'' nodal (-9/10,4/15,11/60)", np.abs(d2 - [-9/10, 4/15, 11/60]).max(), 1e-12)
    xs = np.linspace(-3.5, 3.5, 7001); row("T0 partition of unity sum_k phi~(x-k)", np.abs(sum(phit(xs - k) for k in range(-6, 7)) - 1).max(), 1e-13)
    for Nc in (16, 64):
        c = interp_coef(shape("ellipse", 2*np.pi*np.arange(Nc)/Nc)); ks = KStar(c)
        row(f"T1 const w -> Cdot = U (ellipse Nc={Nc})", np.abs(ks.apply(lambda x, y: np.c_[0.3 + 0*x, -0.7 + 0*x])[0] - (0.3 - 0.7j)).max(), 1e-11)
        row(f"T1 rank B = 2Nc (sigma_min/sigma_max) Nc={Nc}", -ks.sv[-1]/ks.sv[0], -1e-8, f"sv_min/max = {ks.sv[-1]/ks.sv[0]:.2e}")
        cc = interp_coef(shape("circle", 2*np.pi*np.arange(Nc)/Nc)); kc = KStar(cc); z0 = CTR[0] + 1j*CTR[1]; Om = 1.7
        cd, res = kc.apply(lambda x, y: np.c_[-Om*(y - CTR[1]), Om*(x - CTR[0])])
        row(f"T2 rotation -> cdot = i Om (c - z0) (circle Nc={Nc})", np.abs(cd - 1j*Om*(cc - z0)).max(), 1e-11)
        A1, _ = ds_stats(cc, cd); row(f"T2 sup|d_s Cdot| = Om  Nc={Nc}", abs(A1 - Om), 1e-11)
        cd, res = kc.apply(lambda x, y: np.c_[0.8*(x - CTR[0]), 0.8*(y - CTR[1])])
        row(f"T3 dilation -> cdot = 0.8 (c - z0) (circle Nc={Nc})", np.abs(cd - 0.8*(cc - z0)).max(), 1e-11)
        # T5: A2 for rigid rotation (curve rotated by the flow): d_s Cdot = i Om t, so exact = Om |e^{i Om tau} - 1| sqrt(L) / tau
        tau = 1e-3; cd, _ = kc.apply(lambda x, y: np.c_[-Om*(y - CTR[1]), Om*(x - CTR[0])])
        c1 = z0 + np.exp(1j*Om*tau)*(cc - z0); cd1, _ = KStar(c1).apply(lambda x, y: np.c_[-Om*(y - CTR[1]), Om*(x - CTR[0])])
        L = float(np.sum(np.abs(evalc(cc, np.arange(Nc*16)/16 + 1/32, 1)))/16)
        ex = Om*abs(np.exp(1j*Om*tau) - 1)*math.sqrt(L)/tau
        row(f"T5 A2 rotation = Om|e^(i Om tau)-1|sqrt(L)/tau Nc={Nc}", abs(l2_ds_diff(cc, cd, c1, cd1)/tau - ex)/ex, 1e-8)
    # T4 quadrature: change the number of points per half interval
    Nc = 48; c = interp_coef(shape("trefoil", 2*np.pi*np.arange(Nc)/Nc))
    a, _ = KStar(c, 25).apply(tg(0)); b, _ = KStar(c, 12).apply(tg(0))
    row("T4 NG 25 vs 12 (trefoil Nc=48, TG): max|cdot diff|", np.abs(a - b).max(), 1e-11)
    # T6 cross-check with the repository definition (t4.py Op.B; ba.py S1)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "crest", "step"))
    try:
        from ba import S1; import t4
        xi = np.linspace(0, 1, 101); S = S1(xi); mine = np.stack([phit(xi - o) for o in range(-2, 4)], 1)
        row("T6 phi~ vs ba.S1", np.abs(S - mine).max(), 1e-12)
        for Nc in (8, 16):
            c = interp_coef(shape("trefoil", 2*np.pi*np.arange(Nc)/Nc)); op = t4.Op(c); ks = KStar(c)
            perm = np.r_[np.arange(0, 2*Nc, 2), np.arange(1, 2*Nc, 2)]          # t4 interleaves (x, y)
            row(f"T6 B vs t4.Op.B (trefoil Nc={Nc}) rel", np.abs(op.B[:, perm] - ks.B).max()/np.abs(ks.B).max(), 1e-12)
    except Exception as e:
        print("T6 skipped:", repr(e)); ok = False
    print("TOOLS", "ALL OK" if ok else "FAILED")
    return ok

# ---------------------------------------------------------------- main
NCS = [16, 24, 32, 48, 64, 96, 128, 192, 256]
SHAPES = ["circle", "ellipse", "trefoil"]
TIMES = [0.0, 0.05, 0.1]
CTAU = [1.0, 0.25]

def main(out):
    res = []
    t0 = time.time()
    for name in SHAPES:
        for Nc in NCS:
            N = 1.5*Nc; h = 1/N
            need = []
            for t in TIMES:
                need.append(t)
                for ct in CTAU: need.append(round(t + ct*h*h, 15))
            tr = traced(name, Nc, need)
            for t in TIMES:
                c0 = interp_coef(tr[t]); k0 = KStar(c0); cd0, r0 = k0.apply(tg(t)); A1, L2d = ds_stats(c0, cd0)
                rec = dict(shape=name, Nc=Nc, N=N, h=h, t=t, A1=A1, L2_dsCdot=L2d, res=r0, svmin_rel=float(k0.sv[-1]/k0.sv[0]),
                           span_ratio=float(np.abs(evalc(c0, np.arange(Nc*8)/8, 1)).max()/np.abs(evalc(c0, np.arange(Nc*8)/8, 1)).min()))
                for ct in CTAU:
                    tau = ct*h*h; t1 = round(t + tau, 15); c1 = interp_coef(tr[t1]); cd1, r1 = KStar(c1).apply(tg(t1))
                    rec[f"A2_ctau{ct}"] = l2_ds_diff(c0, cd0, c1, cd1)/tau; rec[f"res1_ctau{ct}"] = r1
                res.append(rec)
                print(json.dumps(rec), flush=True)
    meta = dict(NCS=NCS, SHAPES=SHAPES, TIMES=TIMES, CTAU=CTAU, NG=25, flow="Taylor-Green, A=1, k=2pi, amp exp(-2 nu k^2 t), nu=0.01", center=CTR, wall_s=time.time() - t0)
    json.dump(dict(meta=meta, rows=res), open(out, "w"), indent=1)

if __name__ == "__main__":
    if "--tools" in sys.argv: sys.exit(0 if tools() else 1)
    out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    main(out)

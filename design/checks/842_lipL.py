"""Premise (L) (design/842_187_fix_text.md section 9): the normal gap per unit tau
    g(X) = n_X . ( w(X) - K*_X w )
is Lipschitz in the curve, in H1:  || g(X) - g(Xh) ||_{L2(Gamma)} <= C_L ( ||xi|| + ||d_s xi|| ),  xi = X - Xh.
No fluid, one core, small matrices.  K* rows (a)(i)(u) are the real ones (crest/step/t4.Op.B).

Difference rows for delta = K*_X w - K*_Xh w  (psi = w(Xh) - K*_Xh w, perp(p) = (p_y, -p_x), same convention as Op.Nv):
 (a)  int phi_m N_X . delta       = int phi_m [ N_X . (w(X) - w(Xh)) + perp(xi') . psi ]
 (i)  int X' . delta              = int [ X' . (w(X) - w(Xh)) + xi' . psi ]
 (u)  int (mu_m - mu_{m+1}) X' . delta' = - int (mu_m - mu_{m+1}) xi' . (K*_Xh w)'
 g(X) - g(Xh) = n_X . (w(X) - w(Xh))  -  n_X . delta  +  (n_X - n_Xh) . psi
target/coeffs/kstar are the same lines as design/checks/842_z4.py (that file runs its rows at import, so it is not imported).
Usage: 842_lipL.py --tools | 842_lipL.py"""
import os, sys, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "crest", "step"))
import t4
from curve import evalz
TOOLS = "--tools" in sys.argv
K2 = 2*math.pi; R0 = 0.25; CTR = 0.60 + 0.55j
tg = lambda z: np.sin(K2*z.real)*np.cos(K2*z.imag) - 1j*np.cos(K2*z.real)*np.sin(K2*z.imag)   # Taylor-Green, size 1, Lipschitz constant 2 pi
rot = lambda z: 1j*(z - CTR)                                                                     # rigid rotation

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
def kstar(op, vfun):
    v = vfun(op.X[:, 0] + 1j*op.X[:, 1]); vv = np.c_[v.real, v.imag]
    vn = (vv*op.Nv).sum(1); vt = (vv*op.Xp).sum(1)
    rhs = np.r_[(op.W[:, None]*op.P*vn[:, None]).sum(0), (op.W*vt).sum(), np.zeros(op.Nc)]
    cd, *_ = np.linalg.lstsq(op.B, rhs, rcond=None)
    return cd, float(np.abs(op.B @ cd - rhs).max()/max(np.abs(rhs).max(), 1e-300)), float(np.abs(op.B @ cd - rhs).max())

def patterns(Nc):
    k = np.arange(Nc); rng = np.random.default_rng(1); b = np.zeros(Nc); b[Nc//8] = 1.0
    return {"saw": (-1.0)**k, "per3": np.cos(K2*k*round(Nc/3)/Nc), "bump": b, "rand": rng.uniform(-1, 1, Nc), "long": np.cos(2*K2*k/Nc)}

dot = lambda a, b: (np.conj(a)*b).real                                   # complex numbers as plane vectors
perp = lambda p: -1j*p                                                   # (p_x, p_y) -> (p_y, -p_x)
def l2(f, W, sp): return float(np.sqrt((W*sp*np.abs(f)**2).sum()))       # L2(Gamma) on the reference curve

def row(N, a3, vfun, pat, comp, amp_rule, mutate=None):
    """one row.  comp 'n' or 't': coefficient perturbation along the nodal normal or tangent.  amp_rule(h): ||d_s xi||_{L2(Gamma)}."""
    Nc = 2*N//3; h = 1.0/N; P, nrm, L = target(Nc, a3); c0 = coeffs(P); op0 = t4.Op(c0); sig, W = op0.sig, op0.W
    d = patterns(Nc)[pat]*(nrm if comp == "n" else 1j*nrm)
    sp0 = np.abs(evalz(c0, sig, 1)); xi1p = evalz(d, sig, 1); amp = amp_rule(h)/float(np.sqrt((W*np.abs(xi1p)**2/sp0).sum()))
    c1 = c0 + amp*d; op1 = t4.Op(c1)
    cd0, r0, ra0 = kstar(op0, vfun); cd1, r1, ra1 = kstar(op1, vfun); C0 = cd0[0::2] + 1j*cd0[1::2]; C1 = cd1[0::2] + 1j*cd1[1::2]
    X0 = evalz(c0, sig); X1 = evalz(c1, sig); Xp0 = evalz(c0, sig, 1); Xp1 = evalz(c1, sig, 1)
    xi = X1 - X0; xip = Xp1 - Xp0; n0 = perp(Xp0)/np.abs(Xp0); n1 = perp(Xp1)/np.abs(Xp1)
    w0 = vfun(X0); w1 = vfun(X1); Cd0 = evalz(C0, sig); Cd1 = evalz(C1, sig); Cd0p = evalz(C0, sig, 1)
    psi = w0 - Cd0; delta = Cd1 - Cd0
    g0 = dot(n0, w0 - Cd0); g1 = dot(n1, w1 - Cd1); dg = g1 - g0
    A1 = dot(n1, w1 - w0); A2 = -dot(n1, delta); A3 = dot(n1 - n0, psi)
    nx = l2(xi, W, sp0); nxs = float(np.sqrt((W*np.abs(xip)**2/sp0).sum()))
    out = dict(N=N, Nc=Nc, h=h, pat=pat, comp=comp, res=max(r0, r1), xi=nx, xis=nxs, dg=l2(dg, W, sp0), Q=l2(dg, W, sp0)/(nx + nxs),
               ident=float(np.abs(dg - (A1 + A2 + A3)).max()), A1=l2(A1, W, sp0), A2=l2(A2, W, sp0), A3=l2(A3, W, sp0),
               amax=float(np.abs(dot(Xp0/np.abs(Xp0), psi)).max()), arms=l2(dot(Xp0/np.abs(Xp0), psi), W, sp0)/math.sqrt(L),
               psimax=float(np.abs(psi).max()), LK=float((np.abs(Cd0p)/sp0).max()), wLK=float(np.abs(Cd0p).max()), supdg=float(np.abs(dg).max()))
    # difference rows, with the quadrature of op1 (the rows are exact identities for the discrete sums too)
    F1 = dot(perp(Xp1), w1 - w0) + (0.0 if mutate == "noperp" else dot(perp(xip), psi))
    ci = dot(Xp1, w1 - w0) + dot(xip, psi)
    qu = np.zeros(Nc) if mutate == "noq" else -(W[:, None]*op1.Dh*dot(xip, Cd0p)[:, None]).sum(0)
    rhs = np.r_[(W[:, None]*op1.P*F1[:, None]).sum(0), (W*ci).sum(), qu]
    out["rows"] = float(np.abs(op1.B @ (cd1 - cd0) - rhs).max()/np.abs(rhs).max()); out["rows_abs"] = float(np.abs(op1.B @ (cd1 - cd0) - rhs).max())
    out["floor"] = 20*(ra0 + ra1 + 2.2e-16*float((np.abs(op1.B) @ np.abs(cd0)).max()))   # roundoff floor: the two solves and the product B1 cd0
    out["rhsmax"] = float(np.abs(rhs).max())
    return out

NS = (24, 48, 96, 192); PATS = ("saw", "per3", "bump", "rand", "long")
if TOOLS:
    ok = True
    # T1 norms: circle, f = cos(2 * 2 pi sigma / Nc): ||f||^2 = L/2
    Nc = 32; P, nrm, L = target(Nc, 0.0); c0 = coeffs(P); op = t4.Op(c0); sp = np.abs(evalz(c0, op.sig, 1))
    e = abs(l2(np.cos(2*K2*op.sig/Nc), op.W, sp)**2/(L/2) - 1); print(f"T1 L2(Gamma) of cos on a circle: rel. error of the square = {e:.2e}  (known: L/2)", "OK" if e < 1e-6 else "NG"); ok &= e < 1e-6
    # T2 rigid rotation: g = 0 on any curve, so g(X) - g(Xh) = 0
    r = row(48, 0.1, rot, "saw", "n", lambda h: 0.5*h*h); e = r["supdg"]; print(f"T2 rigid rotation, sawtooth: sup|g(X) - g(Xh)| = {e:.2e}  (known: 0)", "OK" if e < 1e-12 else "NG"); ok &= e < 1e-12
    # T3 the three-term identity and the difference rows, coarse and finest grid of the run, both components
    for N in (24, 192):
        for comp in ("n", "t"):
            r = row(N, 0.1, tg, "rand", comp, lambda h: 0.5*h*h); sc = r["dg"]
            p = r["ident"] < 1e-10*max(r["supdg"], 1e-300) or r["ident"] < 1e-15; q = r["rows_abs"] < 1e-8*r["rhsmax"] + r["floor"] and r["res"] < 1e-10
            print(f"T3 N={N} comp={comp}: identity gap {r['ident']:.2e} (sup|dg| {r['supdg']:.2e}), difference rows: abs. residual {r['rows_abs']:.2e} (line 1e-8 x max|rhs| {1e-8*r['rhsmax']:.2e} + roundoff floor {r['floor']:.2e}), lstsq residual {r['res']:.2e}", "OK" if p and q else "NG"); ok &= p and q
    # T4 mutants of the difference rows must be seen
    for N in (24, 192):
        for mut, comp in (("noperp", "n"), ("noq", "t")):
            r = row(N, 0.1, tg, "rand", comp, lambda h: 0.5*h*h, mutate=mut); p = r["rows"] > 1e-3 and r["rows_abs"] > 100*r["floor"]
            print(f"T4 N={N} mutant {mut} (comp={comp}): rel. residual {r['rows']:.2e}  (must be seen: > 1e-3)", "OK" if p else "NG"); ok &= p
    # T5 the unperturbed gap is small on the smooth curve (the instrument sees g itself): sup|g0| falls with N
    v = []
    for N in (24, 48, 96):
        Nc = 2*N//3; P, nrm, L = target(Nc, 0.1); c0 = coeffs(P); op = t4.Op(c0); cd, _, _ = kstar(op, tg); C = cd[0::2] + 1j*cd[1::2]
        Xp = evalz(c0, op.sig, 1); v.append(float(np.abs(dot(perp(Xp)/np.abs(Xp), tg(evalz(c0, op.sig)) - evalz(C, op.sig))).max()))
    sl = [math.log(v[i + 1]/v[i])/math.log(2) for i in range(2)]; p = all(s < -3.5 for s in sl)
    print(f"T5 sup|g(Xh)| = {v[0]:.2e}, {v[1]:.2e}, {v[2]:.2e}; slopes {sl[0]:.2f}, {sl[1]:.2f}  (known: about -5; pass below -3.5)", "OK" if p else "NG"); ok &= p
    print("tools:", "all OK" if ok else "NG"); sys.exit(0 if ok else 1)

half = lambda h: 0.5*h*h
allok = True; Qmax = {}; Qt = {}
print("row: N comp pat | ||xi|| ||d_s xi|| | ||dg|| Q | pieces A1 A2 A3 | amax psimax L_K wL_K | rows res")
for N in NS:
    Qmax[N] = 0.0
    for comp in ("n", "t"):
        for pat in PATS:
            r = row(N, 0.1, tg, pat, comp, half); Qmax[N] = max(Qmax[N], r["Q"])
            if comp == "t" and pat == "saw": Qt[N] = r["Q"]
            p1 = r["Q"] <= 3*max(r["amax"], 1.0); allok &= p1
            print(f"N={N:3d} {comp} {pat:5s} | {r['xi']:.3e} {r['xis']:.3e} | {r['dg']:.3e} Q={r['Q']:.4f} | {r['A1']:.2e} {r['A2']:.2e} {r['A3']:.2e} | "
                  f"{r['amax']:.4f} {r['psimax']:.4f} {r['LK']:.4f} {r['wLK']:.5f} | {r['rows']:.1e} {r['res']:.1e} | P1 {'OK' if p1 else 'NG'}")
print("P2 no growth: Qmax(N) =", ", ".join(f"{Qmax[N]:.4f}" for N in NS))
for a, b in zip(NS[:-1], NS[1:]):
    p = Qmax[b]/Qmax[a] <= 1.5; allok &= p; print(f"   Qmax({b})/Qmax({a}) = {Qmax[b]/Qmax[a]:.3f}  (pass <= 1.5)", "OK" if p else "NG")
print("P3 tangential sawtooth: Q =", ", ".join(f"{Qt[N]:.3e}" for N in NS))
for a, b in zip(NS[:-1], NS[1:]):
    s = math.log(Qt[b]/Qt[a])/math.log(2); p = s <= -0.7; allok &= p; print(f"   slope {a}->{b}: {s:.2f}  (pass <= -0.7)", "OK" if p else "NG")
print("P4 linear amplitude (||d_s xi|| = 1e-7), normal sawtooth:")
for N in NS:
    a = row(N, 0.1, tg, "saw", "n", half)["Q"]; b = row(N, 0.1, tg, "saw", "n", lambda h: 1e-7)["Q"]; p = abs(a/b - 1) <= 0.05; allok &= p
    print(f"   N={N}: Q(0.5 h^2) = {a:.4f}, Q(1e-7) = {b:.4f}, ratio - 1 = {a/b - 1:+.2e}  (pass within 5 %)", "OK" if p else "NG")
print("P5 L_K = sup|d_s K*_Xh w| on the unperturbed curve:")
lk = {N: row(N, 0.1, tg, "saw", "n", half)["LK"] for N in NS}
p = abs(lk[192]/lk[48] - 1) <= 0.10; allok &= p; print("   " + ", ".join(f"N={N}: {lk[N]:.4f}" for N in NS) + f";  L_K(192)/L_K(48) - 1 = {lk[192]/lk[48] - 1:+.2e}  (pass within 10 %)", "OK" if p else "NG")
print("all rows:", "OK" if allok else "NG"); sys.exit(0 if allok else 1)

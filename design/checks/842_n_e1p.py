"""Assumptions (N) and (E1') of note 187 (section 2) on the test problem of note 190 (section 10), second person (D1).
Exact interface: circle of radius 0.26, centre (.5473, .5119), carried by the Taylor-Green flow
    u = A exp(-2 nu0 k^2 t) ( sin kx cos ky, -cos kx sin ky ),  k = 2 pi, A = 1, nu0 = 0.01,  0 <= t <= T = 0.075.
(N):   r_- < r_c  and  r_c * max_t L(t)/(2 sqrt(pi A)) < r_+,  r_c = 2 sqrt(pi A)/(Nc h),  Nc = 2N/3,  [r_-, r_+] = [2.346, 3.066].
(E1'): where the tangent is parallel to a grid direction (0, 90, +-45 degrees), contact of order <= 3 (kappa = 0 => d_s kappa != 0).
       If kappa > 0 on the whole curve for all t, (E1') holds (contact of order 2 everywhere).
No fluid, one core.  Points are carried by RK4 with a fixed step; geometry by Fourier derivatives in the label.
Usage: 842_n_e1p.py --tools | 842_n_e1p.py"""
import sys, math, numpy as np
TOOLS = "--tools" in sys.argv
K = 2*math.pi; NU0 = 0.01; AMP = 1.0; R0 = 0.26; CTR = 0.5473 + 0.5119j; T = 0.075; RM, RP = 2.346, 3.066

def tg(z, t):
    a = AMP*math.exp(-2*NU0*K*K*t); return a*(np.sin(K*z.real)*np.cos(K*z.imag) - 1j*np.cos(K*z.real)*np.sin(K*z.imag))
def geom(z):
    """perimeter, area, curvature, d_s curvature of the closed curve z(label), spectral in the label."""
    n = len(z); k = np.fft.fftfreq(n, 1.0/n); F = np.fft.fft(z)
    d = lambda j: np.fft.ifft(F*(1j*k)**j)
    z1, z2, z3 = d(1), d(2), d(3); sp = np.abs(z1)
    L = float(sp.sum()*2*math.pi/n); A = float(0.5*(np.conj(z)*z1).imag.sum()*2*math.pi/n)
    cr = (np.conj(z1)*z2).imag; kap = cr/sp**3
    dkap = ((np.conj(z1)*z3).imag/sp**3 - 3*cr*(np.conj(z1)*z2).real/sp**5)/sp          # d kappa / d s
    return L, A, kap, dkap, z1
def run(vel, n, steps, z0=None, T=T, ctr=None):
    th = 2*math.pi*np.arange(n)/n; z = (CTR if ctr is None else ctr) + R0*np.exp(1j*th) if z0 is None else z0(th); dt = T/steps
    L0, A0, kap, dk, z1 = geom(z); out = dict(L0=L0, A0=A0, Lmax=L0, kmin=float(kap.min()), kmax=float(kap.max()), dA=0.0, tmax=0.0, e1=float("inf"))
    for i in range(steps):
        t = i*dt
        k1 = vel(z, t); k2 = vel(z + 0.5*dt*k1, t + 0.5*dt); k3 = vel(z + 0.5*dt*k2, t + 0.5*dt); k4 = vel(z + dt*k3, t + dt)
        z = z + dt*(k1 + 2*k2 + 2*k3 + k4)/6
        L, A, kap, dk, z1 = geom(z)
        if L > out["Lmax"]: out["Lmax"] = L; out["tmax"] = t + dt
        out["kmin"] = min(out["kmin"], float(kap.min())); out["kmax"] = max(out["kmax"], float(kap.max())); out["dA"] = max(out["dA"], abs(A/A0 - 1))
        # (E1'): at the labels where the tangent angle crosses a multiple of 45 degrees, the size of (kappa R0, d_s kappa R0^2)
        ang = np.unwrap(np.angle(z1)); q = np.floor(ang/(math.pi/4)); idx = np.nonzero(q != np.roll(q, -1))[0]
        if len(idx): out["e1"] = min(out["e1"], float(np.maximum(np.abs(kap[idx])*R0, np.abs(dk[idx])*R0*R0).min()))
    out["L"] = L; out["z"] = z; out["ncross"] = len(idx); return out

if TOOLS:
    ok = True
    # T1 rigid rotation: perimeter and curvature stay those of the circle
    r = run(lambda z, t: 1j*20.0*(z - 0.5 - 0.5j), 1024, 400); e = max(abs(r["Lmax"]/(2*math.pi*R0) - 1), abs(r["kmin"]*R0 - 1), abs(r["kmax"]*R0 - 1), r["dA"])
    print(f"T1 rigid rotation (1.5 rad): max rel. error of L, kappa, A = {e:.2e}  (known: 0)", "OK" if e < 1e-9 else "NG"); ok &= e < 1e-9
    # T2 pure strain u = s (x, -y) about the centre: ellipse with semi-axes R e^{sT}, R e^{-sT}
    s = 4.0; r = run(lambda z, t: s*np.conj(z - CTR), 1024, 400); a = R0*math.exp(s*T); b = R0*math.exp(-s*T)
    phi = 2*math.pi*np.arange(200000)/200000; Lex = float(np.sqrt((a*np.sin(phi))**2 + (b*np.cos(phi))**2).mean()*2*math.pi)   # periodic rectangle rule
    e = max(abs(r["L"]/Lex - 1), abs(r["kmin"]/(b/a**2) - 1), abs(r["kmax"]/(a/b**2) - 1), r["dA"])
    print(f"T2 pure strain (axis ratio {a/b:.3f}): rel. error of L, kappa_min, kappa_max, A = {e:.2e}  (known: ellipse)", "OK" if e < 1e-8 else "NG"); ok &= e < 1e-8
    # T3 an inflection is seen: a curve with kappa < 0 somewhere, and the (E1') measure is small when kappa = d_s kappa = 0 at a grid direction
    r = run(lambda z, t: 0*z, 1024, 1, z0=lambda th: CTR + R0*(1 + 0.3*np.cos(3*th))*np.exp(1j*th)); p = r["kmin"] < 0
    print(f"T3 three-lobed curve: kappa_min R0 = {r['kmin']*R0:.3f}  (must be seen: < 0)", "OK" if p else "NG"); ok &= p
    r = run(lambda z, t: 0*z, 4096, 1, z0=lambda th: CTR + R0*(np.cos(th)**4 + np.sin(th)**4)**(-0.25)*np.exp(1j*th)); p = r["e1"] < 5e-2
    print(f"T4 curve x^4 + y^4 = const (kappa = d_s kappa = 0 where the tangent is vertical or horizontal): (E1') measure = {r['e1']:.2e}  (must be seen: < 5e-2)", "OK" if p else "NG"); ok &= p
    # T5 the discretisation of the run: points 1024 -> 2048 and steps 1500 -> 3000 change the readings by < 1e-8
    a = run(tg, 1024, 1500); b = run(tg, 2048, 1500); c = run(tg, 1024, 3000)
    e = max(abs(b["Lmax"]/a["Lmax"] - 1), abs(c["Lmax"]/a["Lmax"] - 1), abs(b["kmin"]/a["kmin"] - 1), abs(c["kmin"]/a["kmin"] - 1)); p = e < 1e-8 and a["dA"] < 1e-10
    print(f"T5 points x2 / steps x2: rel. change of Lmax and kappa_min = {e:.2e}, area drift {a['dA']:.2e}", "OK" if p else "NG"); ok &= p
    print("tools:", "all OK" if ok else "NG"); sys.exit(0 if ok else 1)

if "--shifts" in sys.argv:
    # centre shifts 0 .. 1/24 in both directions, 9 x 9 (the scan of C #842 8088415245; its numbers 0.099 / 9.04 / 1.057 were read before this run).
    # Fixed before the run: min kappa = 0.099 +- 0.001 (> 0), max kappa = 9.04 +- 0.01, max stretch 1.057 +- 0.001, if the shifts are (i, j)/192 added to the centre.
    res = [(i, j, run(tg, 1024, 1500, ctr=CTR + (i + 1j*j)/192.0)) for i in range(9) for j in range(9)]
    kmin = min(res, key=lambda q: q[2]["kmin"]); kmax = max(res, key=lambda q: q[2]["kmax"]); st = max(res, key=lambda q: q[2]["Lmax"]); e1 = min(res, key=lambda q: q[2]["e1"])
    circ = 2*math.sqrt(math.pi*res[0][2]["A0"]); ok = True
    p = abs(kmin[2]["kmin"] - 0.099) <= 0.001 and kmin[2]["kmin"] > 0; ok &= p; print(f"S1 min kappa over 81 centres = {kmin[2]['kmin']:.4f} at shift ({kmin[0]}, {kmin[1]})/192  (pass 0.099 +- 0.001, > 0)", "OK" if p else "NG")
    p = abs(kmax[2]["kmax"] - 9.04) <= 0.01; ok &= p; print(f"S2 max kappa over 81 centres = {kmax[2]['kmax']:.4f} at shift ({kmax[0]}, {kmax[1]})/192  (pass 9.04 +- 0.01)", "OK" if p else "NG")
    p = abs(st[2]["Lmax"]/circ - 1.057) <= 0.001; ok &= p; print(f"S3 max stretch over 81 centres = {st[2]['Lmax']/circ:.6f} at shift ({st[0]}, {st[1]})/192  (pass 1.057 +- 0.001)", "OK" if p else "NG")
    print(f"   (E1') measure, min over 81 centres = {e1[2]['e1']:.4f} at shift ({e1[0]}, {e1[1]})/192;  shift (0, 0): min kappa {res[0][2]['kmin']:.4f}, max kappa {res[0][2]['kmax']:.4f}")
    print("shift rows:", "OK" if ok else "NG"); sys.exit(0 if ok else 1)
r = run(tg, 1024, 1500); allok = True
A = r["A0"]; circ = 2*math.sqrt(math.pi*A); rc = circ/(2.0/3.0); st = r["Lmax"]/circ
print(f"area A = {A:.10f} (pi R0^2 = {math.pi*R0*R0:.10f}), drift {r['dA']:.2e};  2 sqrt(pi A) = {circ:.8f}")
p = abs(rc - 2.4504) <= 1e-4; allok &= p; print(f"P1 r_c = {rc:.6f}  (paper: 3 pi * 0.26 = {3*math.pi*0.26:.6f}; pass 2.4504 +- 1e-4)", "OK" if p else "NG")
p = RM < rc; allok &= p; print(f"   (N) lower: r_- = {RM} < r_c: margin {rc - RM:.4f}", "OK" if p else "NG")
p = st < RP/rc and 1.02 <= st <= 1.10; allok &= p
print(f"P2 max_t L(t)/(2 sqrt(pi A)) = {st:.6f} at t = {r['tmax']:.5f}  (L(T)/L(0) = {r['L']/r['L0']:.6f});  r_c * stretch = {rc*st:.4f} < r_+ = {RP}; allowed stretch {RP/rc:.4f}"
      f"  (pass: below the allowed stretch, and inside the expected 1.02..1.10)", "OK" if p else "NG")
p = r["kmin"]*R0 > 0.5*R0; allok &= p
print(f"P3 curvature on [0, T]: min kappa = {r['kmin']:.4f}, max kappa = {r['kmax']:.4f}  (circle: {1/R0:.4f});  pass min kappa > 0.5", "OK" if p else "NG")
print(f"   (E1') measure at the {r['ncross']} points with grid-parallel tangent: min over t of max(|kappa| R0, |d_s kappa| R0^2) = {r['e1']:.4f}")
print("all rows:", "OK" if allok else "NG"); sys.exit(0 if allok else 1)

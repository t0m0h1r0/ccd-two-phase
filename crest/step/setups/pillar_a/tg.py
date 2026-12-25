"""Run for theorem A in two dimensions (setting D1 8019459379, lines E 8019521105, approval #145 8021034904): series T with radius .26, centre (0.5473, 0.5119) + shift, end time .075, Theta samples 64 Nc; improved Python (#729), all dense diagnostics at every step. The scheme is not touched: only these numbers are set.
ta.py DIR : log lines as series T (r3t) into DIR/log, states of every step into DIR/s_%03d.npz (cm, ym, c1, y1). Nothing measured goes to the terminal. ta.py --check: assumption table of the setting (exact interface only, no flow solve)."""
import sys, os, json, time, numpy as np; t0 = time.time(); import fastA, r3t as T, t4
from curve import evalz, area_quad
import stop
PA = os.environ.get("PA", "0")
if PA != "0" or os.environ.get("PAINJ"): import pa; pa.install()      # pillar A, last of all layers; with PA unset or 0 the module is not even loaded
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; N, NC = D.N, D.NC; SH = float(os.environ.get("SHIFT", 0.)); R = .26; TE = .075; M0 = {24: 24, 36: 54, 48: 96, 60: 150}[N]; M = int(os.environ['M']); CTR = np.array([.5473, .5119]) + SH/N
assert D.M == M and T3.NTH == 64*NC and T3.NGQ == 12 and D.r == float(os.environ['RHO']) in (1., 100., 1000.) and D.mm == 1. and D.CASE == "tgs" and D.WT == "mass" and D.SGM == .1 and T3.R.Space.PAD == 1
D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = CTR; D.T = TE; D.TAU = TE/M; D.setup(); TAU = D.TAU; assert T3.TAU == TAU and T3.a == R and abs(TAU*N*N - 1.8*M0/M) < 1e-11
OFF = (CTR - .5)*N; c0 = np.asarray(RM.make_c(NC, OFF, N)); z0 = CTR[0] + 1j*CTR[1] + R*np.exp(2j*np.pi*np.arange(1024)/1024); A0 = area_quad(c0)
def check():
    z = z0; o = dict(N=N, Nc=NC, M=M, tau=TAU, tau_over_h2=TAU*N*N, center=CTR.tolist(), start_curve=float(np.abs(D.signed(z0, c0)[0]).max()), area=A0/np.pi/R**2 - 1, points_per_interval=[2*t4.NG, 2*28]); kap, reach, box, nsp = [], [], [], []
    for k in range(M + 1):
        t = k*TAU; w = D.trace(z0, 0., t); f = np.fft.fftfreq(1024, 1/1024); F = np.fft.fft(w); a, b = np.fft.ifft(1j*f*F), np.fft.ifft(-f*f*F); kp = ((np.conj(a)*b).imag/np.abs(a)**3); kap.append((kp.max(), kp.min())); n = -1j*a/np.abs(a); m = w[::4]; d = np.inf
        # reach: smallest radius of a circle through a point, tangent there, touching another point (own images included)
        for sx in (-1, 0, 1):
            for sy in (-1, 0, 1):
                q = m[None, :] + sx + 1j*sy - w[::4][:, None]; c = np.abs((q*np.conj(n[::4])[:, None]).real); c = np.where(np.abs(q) > 1e-9, np.abs(q)**2/np.maximum(2*c, 1e-300), np.inf); d = min(d, c.min())
        reach.append(d); box.append(min(w.real.min(), w.imag.min(), 1 - w.real.max(), 1 - w.imag.max()))
    o.update(kappa_max=max(k[0] for k in kap), kappa_min=min(k[1] for k in kap), W_kappa=.08*max(k[0] for k in kap), reach=min(reach), box_margin=min(box), grad=TAU/2*2*np.pi); print(json.dumps(o))
if "--check" in sys.argv: check(); sys.exit()
out = sys.argv[1]; os.makedirs(out, exist_ok=True); assert not os.path.exists(out + "/log"), "already run"; log = open(out + "/log", "w"); w = lambda d: print(json.dumps(d, default=float), file=log, flush=True); import hashlib; here = os.path.dirname(os.path.abspath(__file__))
sha = {f: hashlib.sha256(open(p, "rb").read()).hexdigest() for f, p in (("ta.py", here + "/tg.py"), ("stop.py", stop.__file__), *([("pa.py", pa.__file__)] if PA != "0" else []), ("fastA.py", fastA.__file__), ("fastpy.py", fastA.fastpy.__file__), ("r3t.py", T.__file__), ("r3o2.py", D.__file__), ("r3r_d.py", T3.__file__), ("r2space.py", T3.R.__file__), ("theta.py", T.theta.__file__))}
P = RM.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(D.uref(q.p[p][0], q.p[p][1], 0.)) for p in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); del q, B; D.ZEX.update(z=z0, t=0.); z = evalz(c0, np.arange(0, NC, 1/32)); x, yy, ww = S.pts["L"]; u = D.uref(x, yy, 0.); n0 = float(np.sqrt(ww @ (u[0]**2 + u[1]**2)))
w(dict(head=dict(**(pa.HEAD if PA != "0" else {}), N=N, Nc=NC, M=M, r=D.r, mmu=D.mm, theta=T3.THETA, NTH=T3.NTH, CASE=D.CASE, WT=D.WT, WL=D.WL, SGM=D.SGM, R=R, center=CTR.tolist(), shift=SH, T=TE, tau=TAU, u0_L=n0, smin0=P["k"]["smin_rel"], sha256=sha))); w(dict(rec=dict(k=0, **D.meas(P, y, 0., z)))); np.savez(out + "/s_000.npz", c1=c0, y1=y); BAD = 0; w(dict(lines={z: stop.line(z) for z in ('curve', 'solve', 'theta', 'map')}, CQ=stop.CQ))
for k in range(int(os.environ.get("NST", 0)) or M):
    stop.LOG.clear()
    D.RESID.clear(); D.STAGE.update(t=(k + .5)*TAU, z=z, save=f"{out}/st_{k + 1:03d}.npz"); P, y, inf = T3.step(P, y, A0, k*TAU); inf["resid"] = max(D.RESID); D.ZEX.update(z=D.trace(D.ZEX["z"], k*TAU, (k + 1)*TAU), t=(k + 1)*TAU); np.savez(f"{out}/s_{k + 1:03d}.npz", c1=P["c"], y1=y); z = D.trace(z, k*TAU, (k + 1)*TAU); ee = float(np.abs(D.signed(D.ZEX["z"], P["c"])[0]).max())/R; m = D.meas(P, y, (k + 1)*TAU, z); s = np.arange(0, NC, 1/64); a, b = evalz(P["c"], s, 1), evalz(P["c"], s, 2)
    w(dict(rec=dict(k=k + 1, stop={z: (v if z.endswith('_it') else max(v)) for z, v in stop.LOG.items()}, e_GX=ee, e_K=abs(m["E"]/D.kin_exact(D.ZEX["z"], (k + 1)*TAU) - 1), **m, **inf, smin_all=[float(p["k"]["smin_rel"]) for p in T.SP.values()], W_kappa=float(T3.THETA*np.abs((np.conj(a)*b).imag/np.abs(a)**3).max()), secs=time.time() - t0)))
    if inf["bad_w"] or abs(m["mass_L"]/m["area"] - 1) > 1e-9: BAD = 1; w(dict(stopped=k + 1, bad_w=inf["bad_w"])); break
import resource; w(dict(done=not BAD, secs=time.time() - t0, peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)); print("finished" if not BAD else "STOPPED", N, SH, "steps", k + 1, "s %.0f" % (time.time() - t0), "GB %.2f" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))

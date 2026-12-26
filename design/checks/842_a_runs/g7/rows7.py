"""tool rows of the robustness runs (env as a run: DR U0 U1 STEPS; CQ). One step of the scheme is made twice (row 5)."""
import sys, os, numpy as np; os.environ["PERT"] = "L"; import gd, g7; from g7 import *; bad = 0
def row(n, v, ok): global bad; bad += not ok; print(f"{'ok ' if ok else 'NO '} {n}: {v}", flush=True)
rg = np.random.default_rng(2); x, z = rg.random((2, 3000)); Pd = {}; Um = np.hypot(*U)
for K in "LS":
    g7.PERT = K; h = 1e-4; f = lambda a, b: np.array(g7.pert(a, b)); d = [(f(x + h, z) - f(x - h, z))[0], (f(x, z + h) - f(x, z - h))[1]]; q = np.abs(d[0] + d[1]).max()/np.abs(d[0]).max(); row(f"{K}: divergence of the perturbation, relative", f"{q:.1e}", q < 1e-4); g7.AMP = g7.scale()
    c0, P, y = start(); S = P["S"]; m = 0.; e = 0.
    for p in "LH": X, Z, w = S.pts[p][:3]; u, v, b = T3.vel(S, p, y, X, Z); t = target(X, Z); n = len(X); m = max(m, np.hypot(u - U[0], v - U[1]).max()); e = max(e, np.abs(np.r_[u, v] - t).max()/(1e-3*Um)); Pd[K, p] = [rho[p]/2*float(w @ ((u - U[0])**2 + (v - U[1])**2))]
    row(f"{K}: largest |u'|/|U| in the discrete start (asked {EPS:g}), and its distance from the formula", f"{m/Um:.2e}, {e:.2f}", .5*EPS < m/Um < 1.5*EPS); print(f"     energy of the perturbation: drop {Pd[K, 'L'][0]:.2e}, outside {Pd[K, 'H'][0]:.2e}")
g7.PERT = "L"; th = 2*np.pi*rg.random(500); r = R + rg.random(500)*.5*H; q = max(np.abs(np.array(g7.pert(CTR[0] + a*np.cos(th), CTR[1] + a*np.sin(th)))).max() for a in (r, R - .02, R)); row("L: zero in the drop and up to half a cell outside", f"{q:.1e}", q == 0)
g7.CTR = np.array([.6667, .5119]); g7.AMP = g7.scale(); c0, P, y = start(); A0 = area_quad(c0); s = (SH, 0); Q, o = renumber(P, y, s); e = 0.      # a centre at which the runs renumber: the drop is inside the box before and after
for p in "LH": X, Z, w = P["S"].pts[p][:3]; a, b = T3.vel(P["S"], p, y, X, Z), T3.vel(Q["S"], p, o, (X - s[0]*H) % 1., Z); e = max(e, np.abs(a[0] - b[0]).max(), np.abs(a[1] - b[1]).max())
row("renumbering: same field at the same points", f"{e:.1e}", e < 1e-12)
P1, y1, i1 = T3.step(P, y, A0, 0.); Q1, o1, i2 = T3.step(Q, o, A0, 0.); e = np.abs(np.asarray(P1["c"]) - np.asarray(Q1["c"]) - s[0]*H).max(); f = 0.
for p in "LH": X, Z, w = P1["S"].pts[p][:3]; a, b = T3.vel(P1["S"], p, y1, X, Z), T3.vel(Q1["S"], p, o1, (X - s[0]*H) % 1., Z); f = max(f, np.sqrt(w @ ((a[0] - b[0])**2 + (a[1] - b[1])**2)))
lim = stop.line("solve"); row(f"renumbering then a step = a step then renumbering: curve, velocity L2 (stop line {lim:.0e})", f"{e:.1e}, {f:.1e}", e < 1e-12 and f < 10*lim)
g7.CTR = CTR; g7.AMP = g7.scale(); c0, P, y = start(); sc = [schedule(k)[1] for k in range(NS + 1)]; k = np.arange(NS + 1)[:, None]; c = CTR + U*TAU*k - np.array(sc)*H; row("centre along the run after renumbering (the drop stays inside: .26 .. .74)", f"{c.min():.3f} .. {c.max():.3f}, cells {sc[-1].tolist()}", c.min() > R + .02 and c.max() < 1 - R - .02)
ang = 2*np.pi*np.arange(NC)/NC; cc = np.asarray(c0); fit = lambda g: np.linalg.solve(np.stack([t4.pphi(np.arange(NC) - m, NC) for m in range(NC)], 1), g); z0 = CTR[0] + 1j*CTR[1]; a = 1e-4
for m, want in ((1, 0.), (2, 3.), (3, 8.)): e, _ = gd.surface(cc, fit(z0 + (R + a*np.cos(m*ang))*np.exp(1j*ang))); w_ = D.SGM/2*np.pi*a*a/R*want; row(f"surface part of a wave m = {m} (known {w_:.3e})", f"{e:.3e}", abs(e - w_) < (.03*w_ if want else .02*D.SGM/2*np.pi*a*a/R*3))
g7.PERT = "none"; g7.AMP = 0.; _, _, y0 = start(); K0, _ = gd.kinetic(P["S"], y0, P["S"], y0); row("no perturbation against itself", K0, sum(K0.values()) == 0.)
K1, _ = gd.kinetic(P["S"], y0, P["S"], y); g7.PERT = "L"; want = Pd["L", "L"][0] + Pd["L", "H"][0]; q = abs(sum(K1.values())/want - 1); row("kinetic part = energy of the perturbation about the uniform flow", f"{q:.1e}", q < 1e-9); print("ALL OK" if not bad else f"{bad} ROWS FAIL"); sys.exit(bad > 0)

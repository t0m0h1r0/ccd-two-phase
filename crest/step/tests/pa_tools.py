"""Known answers of pa.py on an assembled configuration; no time step is made. The curve is translated by a part of a cell: the old points are carried by the exact translation, the next points are made from the new curve, y1 is the projection of a smooth field on the carried points (as the end projection does it). Rows 1-10: correct(); rows 11-15: the wiring of install() with a stand-in for the step.  source env.sh seriesT 24 1; RHO=100|1000 python tests/pa_tools.py"""
import sys, types, numpy as np
import fastA, r3t as T, pa
D, T3, RM, G = T.D, T.T3, T.RM, T.G; D.setup(); N, NC, rho = D.N, D.NC, T3.rho; s = np.array([.37, -.21])/N; ROWS = []
def row(n, text, value, ok): ROWS.append(bool(ok)); print(f"{n:2d} {'ok ' if ok else 'NO '} {text}: {value}", flush=True)
c0 = np.asarray(RM.make_c(NC, (.1*N, .05*N), N)); c1 = c0 + s[0] + 1j*s[1]; P1 = RM.space(c1); S1, Z1 = P1["S"], P1["Z"]; q = G.Pts.__new__(G.Pts); q.p = G.points(c0, [(0, 0)], T3.NGQ); q.w = {p: np.tile(q.p[p][2], 2) for p in q.p}; q.bad = 0.
XZ = {p: (q.p[p][0] + s[0], q.p[p][1] + s[1]) for p in "LH"}; B1 = {p: G.bmat(S1, p, *XZ[p])[0] for p in "LH"}; H1 = Z1.T @ q.gram(B1).toarray() @ Z1; new = G.points(c1, [(0, 0)], T3.NGQ)
f = lambda x, z: np.r_[np.sin(2*np.pi*x)*np.cos(2*np.pi*z) + .3, -np.cos(2*np.pi*x)*np.sin(2*np.pi*z) - .2]
def project(): return G.solve(H1, Z1, lambda y: q.load(B1, {p: f(*XZ[p]) - B1[p] @ y for p in B1}), np.zeros(S1.ndof), 5)[0]
y1 = project(); keep = y1.copy(); E = pa.constants(G, q, B1, H1, Z1, S1.ndof); run = lambda y, new=new, mode="1", inj=None, XZ=XZ, q=q: pa.correct(G, rho, S1, Z1, H1, q, XZ, new, y, mode, inj); arr = lambda r, k: np.array(r[k]); V = np.sqrt(2*run(y1)[1]["pa_E"][0]/run(y1)[1]["pa_M"][0])
y, r = run(np.zeros(S1.ndof)); row(1, "y1 = 0 -> d = 0, field 0 (exactly)", r["pa_d"], not np.any(r["pa_d"]) and not np.any(y))
same = {p: (*XZ[p], q.p[p][2]) for p in "LH"}; y, r = run(y1, new=same); row(2, "next points = carried points -> d = 0, same bits", r["pa_d"], not np.any(r["pa_d"]) and np.array_equal(y, y1))
U = np.array([.8, -.6]); y, r = run(E @ U); Mm, Mp = r["pa_M"][:2]; dv = np.abs(arr(r, "pa_d") - U*(Mp - Mm)).max()/Mp; row(3, "constant field -> d = U (M+ - M-), over M", f"{dv:.1e}", dv <= 1e-12)
y, r = run(y1); g = np.abs(arr(r, "pa_lp1") - arr(r, "pa_lm")).max()/(Mp*V); b = np.abs(arr(r, "pa_d")).max()/(Mp*V); row(4, "smooth field: |l+ - l-|/(M V) after (before)", f"{g:.1e} ({b:.1e})", g <= 1e-12 and b > 1e-10 and r["pa_done"] and np.array_equal(y1, keep))
row(5, "K1 |M+/M- - 1|, K2 constants at the points, points without a dof", f"{abs(Mp/Mm - 1):.1e}, {r['pa_const']:.1e}, {r['pa_bad']}", abs(Mp/Mm - 1) <= 1e-12 and r["pa_const"] <= 1e-12 and max(r["pa_bad"]) == 0 and r["pa_out"] == [])
e = r["pa_E"]; w = abs((e[2] - e[0]) - .5*(r["pa_f2"][1] - r["pa_f2"][0]))/e[0]; row(6, "energy of the seam = half the change of f^2, relative", f"{w:.1e}", w <= 1e-12)
k = np.array([3e-3, -5e-3]); yi, ri = run(y1, inj=k); d1, d2 = np.abs(arr(ri, "pa_d") - arr(r, "pa_d") - k*Mp).max()/Mp, max(np.abs(G.bmat(S1, p, *new[p][:2])[0] @ (yi - y)).max() for p in "LH"); row(7, "injected defect k: d grows by k M+; the field is the one without it (largest difference at the points)", f"{d1:.1e}, {d2:.1e}", max(d1, d2) <= 1e-12)
yr, rr = run(y1, mode="rec"); ri = run(y1, mode="rec", inj=k)[1]; j = np.abs(arr(ri, "pa_lp1") - arr(rr, "pa_lp1") - k*Mp).max()/Mp; row(8, "rec: field unchanged (bits), the injected defect stays", f"{j:.1e}", np.array_equal(yr, y1) and j <= 1e-12 and not rr["pa_done"])
sat = lambda y: float((np.abs(S1.C @ y)/(np.abs(S1.C) @ np.abs(y))).max()); row(9, "rows of the constraints, before / after", f"{sat(y1):.1e} / {sat(y):.1e}", sat(y) <= 1e-13)
other = {p: S1.pts[p][:3] for p in "LH"}; yo = run(y1, new=other)[0]; o = np.abs(pa.ell(rho, {p: new[p][2] for p in "LH"}, {p: G.bmat(S1, p, *new[p][:2])[0] @ yo for p in "LH"}) - arr(r, "pa_lm")).max()/(Mp*V); row(10, "control, the space's own points used instead of the next step's: momentum at the right points is missed", f"{o:.1e}", o > 1e-12)
# wiring: the stand-in makes the same calls as the step (points of c0, last solve = end projection, CARRIED) and hands back y1
bare = lambda P0, y0, A0, tn: (T3.CARRIED.update(XZ), P1, project(), dict(q_end=1.))[1:]; P0, st = dict(c=c0), T3.step; so, po = G.solve, G.points
T3.step = bare; pa.install("0"); row(11, "PA=0 replaces nothing", "same objects", T3.step is bare and G.solve is so and G.points is po)
def wired(mode, inj=""): T3.step, G.solve, G.points = bare, so, po; pa.install(mode, inj); return T3.step
P, yw, inf = wired("1")(P0, None, None, 0.); row(12, "PA=1 through the step = direct call (bits), columns of the step kept", inf["pa_a"], np.array_equal(yw, y) and inf["pa_a"] == r["pa_a"] and inf["q_end"] == 1.)
n = []; po_ = po; po = lambda *a: (n.append(1), po_(*a))[1]; step = wired("1"); step(P0, None, None, 0.); a = G.points(c1, [(0, 0)], T3.NGQ); row(13, "the next step gets the points already made (calls: 2), the same arrays as made anew", len(n), len(n) == 2 and all(np.array_equal(a[p][i], new[p][i]) for p in "LH" for i in range(3))); po = po_
step = wired("1", "2,3e-3,-5e-3"); a1, a2 = [np.array(step(P0, None, None, t)[2]["pa_a"]) for t in (0., D.TAU)]; row(14, "PAINJ acts in its step only", (a2 - a1).tolist(), np.array_equal(a1, r["pa_a"]) and np.abs(a2 - a1 - k).max() <= 1e-12)
try: pa.install("1"); two = False
except RuntimeError: two = True
row(15, "a second install is refused", two, two); T3.step, G.solve, G.points = st, so, po
# impulse: loads with a known sum on the assembled space (stand-in for the stage)
fd = {"L": (.7, -.4), "H": (-.2, .9)}; ld = np.zeros(S1.ndof); want = np.zeros(2); tau = D.TAU
for p in "LH": x, z, w = S1.pts[p][:3]; u, v, cols = S1.evalv(p, x, z); np.add.at(ld, cols, (u*fd[p][0] + v*fd[p][1])*w[:, None]); want += tau*w.sum()*np.array(fd[p])
o0 = RM.Op(c1); v1 = T3.cvec(c1); X = np.stack([o0.dP @ v1[0::2], o0.dP @ v1[1::2]], 1); den = o0.sp + np.hypot(*X.T); gg = np.zeros(2*NC)
for d_ in range(2): gg[d_::2] = (o0.W*(o0.Xp[:, d_] + X[:, d_])/den) @ o0.dP
sten = -(tau/2)*T3.SG*(P1["Kst"].T @ gg); i = pa.impulse(G, rho, P1, ld, sten, tau); e1, e2 = np.abs(np.array(i["pa_I"]) - want).max()/np.abs(want).max(), np.abs(i["pa_Ist"]).max()/np.abs(sten).max()
row(16, "impulse of a load with a constant density per phase = tau x area x density (relative)", f"{e1:.1e}", e1 <= 1e-11); row(17, "surface tension of the closed curve gives no impulse (relative to the largest entry)", f"{e2:.1e}", e2 <= 1e-10)
one_sided = ld.copy(); one_sided[S1.off["H"]:] = 0; m_ = np.abs(np.array(pa.impulse(G, rho, P1, one_sided, sten, tau)["pa_I"]) - want).max()/np.abs(want).max(); row(18, "control: the load of the heavy phase dropped is seen", f"{m_:.1e}", m_ > .1)
def stage(P0, y0, A0, tn):
    F = T3.FORCE(P1, tn); lin = lambda y: F - y; G.solve(H1, Z1, lin, np.zeros(S1.ndof), 1); G.solve(H1, Z1, lambda y: lin(y) + sten, np.zeros(S1.ndof), 1); T3.CARRIED.update(XZ); P2 = dict(P1, Z=Z1.copy()); T.SP[id(P2["Z"])] = P2; y = G.solve(H1, P2["Z"], lambda y: q.load(B1, {p: f(*XZ[p]) - B1[p] @ y for p in B1}), np.zeros(S1.ndof), 5)[0]; return P2, y, {}
f0 = T3.FORCE; T3.step, T3.FORCE = stage, lambda Pm, t: ld; pa.install("rec"); inf = T3.step(P0, None, None, 0.)[2]; row(19, "impulse through the step = direct call; FORCE is put back", inf["pa_I"], np.array_equal(inf["pa_I"], i["pa_I"]) and np.abs(np.array(inf["pa_Ist"]) - i["pa_Ist"]).max() <= 1e-12*np.abs(want).max() and T3.FORCE(None, 0.) is ld); T3.step, T3.FORCE, G.solve, G.points = st, f0, so, po
print(f"RHO {D.r:g} N {N}: {sum(ROWS)} of {len(ROWS)} rows as they must be"); sys.exit(not all(ROWS))

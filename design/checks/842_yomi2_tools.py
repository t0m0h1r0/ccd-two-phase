"""842 yomi2: known-answer rows for the reading script (no run state is opened). Env as for 842_yomi2.py (N = 36)."""
import sys, os, json, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib; Y = importlib.import_module("842_yomi2"); Y.load_modules()
import t4
D, T3, RM, G, R, theta, evalz, area_quad = Y.D, Y.T3, Y.RM, Y.G, Y.R, Y.theta, Y.evalz, Y.area_quad
N = RM.N; NC = RM.NC; M = Y.MSTEP[N]; out = {}; fails = []
def row(name, ok, info): out[name] = dict(ok=bool(ok), info=info); (None if ok else fails.append(name))
R0, CTR = Y.R0, Y.CTR0; t4.R0 = R0; D.a = D.a_ = T3.a = R0; D.CTR = CTR; D.T = Y.TE; D.TAU = Y.TE/M; D.setup()
c0 = np.asarray(RM.make_c(NC, (CTR - .5)*N, N)); rng = np.random.default_rng(1)

# row 1: Lite == full Space
S = R.Space(c0, N, {"L": 1.0, "H": 1.0}, ngc=16); Lt = Y.Lite(c0, N)
same = all(np.array_equal(S.pts[p][i], Lt.pts[p][i]) for p in "LH" for i in range(3)) and S.nodes == Lt.nodes and S.off == Lt.off and S.ndof == Lt.ndof and all(np.array_equal(S.lut[p], Lt.lut[p]) for p in "LH") and S.cut == Lt.cut
row("1_lite_equals_full_space", same, dict(ndof=int(S.ndof), n_pts={p: int(len(S.pts[p][0])) for p in "LH"}))

# row 2: weights
wL, wH = S.pts["L"][2].sum(), S.pts["H"][2].sum(); aq = area_quad(c0)
row("2_weights", abs(wL + wH - 1) < 1e-12 and abs(wL/aq - 1) < 1e-9, dict(sum=float(wL + wH), wL_over_area_quad=float(wL/aq), area_over_pi_R2=float(aq/(math.pi*R0**2))))

# row 3: distances, known answers
Gc0 = Y.exact_curve(0.); p = CTR + (R0 + 0.3*(rng.random((3000, 2)) - .5)*1.0)*np.stack([np.cos(t := 2*np.pi*rng.random(3000)), np.sin(t)], 1)
z = p[:, 0] + 1j*p[:, 1]; dex = np.abs(np.abs(z - (CTR[0] + 1j*CTR[1])) - R0); d1, r1 = Y.dist_to_trig(Gc0, z); d2, r2 = Y.dist_to_spline(c0, z)
row("3a_trig_distance_circle", np.abs(d1 - dex).max() < 1e-12, dict(max_err=float(np.abs(d1 - dex).max()), foot=r1))
row("3b_spline_distance_circle", np.abs(d2 - dex).max() < 1e-6 and r2 < 1e-12, dict(max_err=float(np.abs(d2 - dex).max()), foot=r2, note="c0 is the interpolated circle: 1e-6 bound"))
zt = D.trace(CTR[0] + 1j*CTR[1] + R0*np.exp(2j*np.pi*np.arange(1024)/1024), 0., Y.TE); Gt = theta.Curve(zt); pp = np.arange(4096)*2*np.pi/4096; w = Gt.ev(pp); dw = Gt.ev(pp, 1)
Aex = 0.5*np.sum(w.real*dw.imag - w.imag*dw.real)*2*np.pi/4096
row("3c_traced_area_equals_pi_R2", abs(abs(Aex)/(math.pi*R0**2) - 1) < 1e-10, dict(rel=float(abs(Aex)/(math.pi*R0**2) - 1)))

# row 4: reading functions on synthetic fields at the real points
def fld(f):
    P = {}
    for ph in "LH":
        x, y, w = Lt.pts[ph]; P[ph] = (x, y, w, f(x, y), Y.dist_to_trig(Gc0, x + 1j*y)[0])
    return P
cut = np.array([i*N + k for i, k in Lt.cut]); one = Y.columns(fld(lambda x, y: np.ones_like(x)), cut, N)
row("4a_constant_field", all(abs(v[0] - 1) < 1e-14 and v[1] == 1 and v[2] > 0 for v in one.values()), {f"{k[0]}|{k[1]}": [v[0], v[1], v[2]] for k, v in one.items()})
cx, cy = CTR; fx = Y.columns(fld(lambda x, y: x), cut, N)
exL = math.sqrt(math.pi*R0**2*(cx**2 + R0**2/4)/(math.pi*R0**2)); exLH = math.sqrt(1/3); exH = math.sqrt((1/3 - math.pi*R0**2*(cx**2 + R0**2/4))/(1 - math.pi*R0**2))
errs = dict(L=fx[("all", "L")][0] - exL, H=fx[("all", "H")][0] - exH, LH=fx[("all", "LH")][0] - exLH)
row("4b_field_x_analytic_all", max(abs(v) for v in errs.values()) < 3e-7, {k: float(v) for k, v in errs.items()})
a = 1/16; annulus = math.pi*((R0 + a)**2 - (R0 - a)**2); intL = math.pi*(R0 - a)**2; intH = 1 - math.pi*(R0 + a)**2
wsum = lambda k: one[k][3]
# the same points with the analytic distance | |p - c| - R |: the region sums must agree (differences only for points within 1e-12 of the boundary)
ana = {}
for ph in "LH": x, y, w = Lt.pts[ph]; ana[ph] = (x, y, w, np.ones_like(x), np.abs(np.hypot(x - cx, y - cy) - R0))
oa = Y.columns(ana, cut, N); dif = max(abs(oa[k][3] - one[k][3]) for k in one)
row("4c_region_sums_vs_analytic_distance", dif < 1e-12, dict(max_diff_of_region_sums=float(dif)))
row("4c2_region_areas_vs_circle_formula_sampling_noise", abs(wsum(("int", "L")) - intL) < 1e-3 and abs(wsum(("int", "H")) - intH) < 1e-3 and abs(wsum(("near", "LH")) - annulus) < 1e-3 and abs(wsum(("int", "LH")) + wsum(("near", "LH")) - 1) < 1e-12,
    dict(int_L=wsum(("int", "L")) - intL, int_H=wsum(("int", "H")) - intH, near_LH=wsum(("near", "LH")) - annulus, note="the indicator of a region cut inside uncut cells is sampled by the 8x8 Gauss points: sums differ from the circle formula by O(1e-4); not a bug of the reader"))
bad = fld(lambda x, y: np.ones_like(x)); bad["L"][3][5] = np.nan
try: Y.columns(bad, cut, N); nan_ok = False
except ValueError: nan_ok = True
row("4d_nan_raises", nan_ok, {})
e0 = fld(lambda x, y: np.ones_like(x)); e0["L"] = e0["L"][:4] + (np.zeros_like(e0["L"][4]),); e0["H"] = e0["H"][:4] + (np.zeros_like(e0["H"][4]),)
try: Y.columns(e0, cut, N); empty_ok = False
except ValueError: empty_ok = True
row("4e_empty_region_raises", empty_ok, {})
E = [(1/n)**4 for n in (36, 48, 60)]; row("4f_slope_function", abs(Y.slope(E[0], E[1], 36, 48) - 4) < 1e-12 and abs(Y.slope(E[1], E[2], 48, 60) - 4) < 1e-12, dict(p=[Y.slope(E[0], E[1], 36, 48), Y.slope(E[1], E[2], 48, 60)]))

# row 5: end to end on the freshly projected initial state (not a run state): my relative per-phase L2 against D.meas of the main code
P = RM.space(c0); S5, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S5, (0, 0)); tg = {p_: np.concatenate(D.uref(q.p[p_][0], q.p[p_][1], 0.)) for p_ in q.p}
y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda yy: q.load(B, {p_: tg[p_] - B[p_] @ yy for p_ in B}), np.zeros(S5.ndof), 5)
zz = evalz(c0, np.arange(0, NC, 1/32)); mm = D.meas(P, y, 0., zz); mine = {}
for ph in "LH":
    x, yv, w = Lt.pts[ph]; u, v, bd = T3.vel(Lt, ph, y, x, yv); a1, b1 = D.uref(x, yv, 0.); mine[ph] = float(np.sqrt(w @ ((u - a1)**2 + (v - b1)**2)/(w @ (a1**2 + b1**2)))); assert not bd.any()
row("5_end_to_end_t0_vs_meas", all(abs(mine[p_]/mm["e_" + p_] - 1) < 1e-12 for p_ in "LH"), dict(mine=mine, meas={p_: mm["e_" + p_] for p_ in "LH"}, ndof=int(S5.ndof), same_dof_layout_as_lite=bool(S5.ndof == Lt.ndof and S5.off == Lt.off)))

# row 6: position / area functions on known curves: the same circle moved by delta in x (max = delta, L2 = delta/sqrt 2, area 0), and a circle of radius R(1 + eps) (area (1+eps)^2 - 1, max = L2 = R eps)
dl = 1e-3; cs = np.asarray(RM.make_c(NC, (CTR + np.array([dl, 0.]) - .5)*N, N)); im = Y.interface_metrics(cs, Gc0, c0)
row("6a_position_shift", abs(im["pos"]["max"] - dl) < 2e-6 and abs(im["pos"]["l2"] - dl/math.sqrt(2)) < 2e-6 and im["area"]["dev"] < 1e-8 and max(im["foot"]) < 1e-12, dict(pos=im["pos"], area=im["area"], foot=im["foot"], expected_max=dl, expected_l2=dl/math.sqrt(2)))
eps = 1e-3; t4.R0 = R0*(1 + eps); cg = np.asarray(RM.make_c(NC, (CTR - .5)*N, N)); t4.R0 = R0; im = Y.interface_metrics(cg, Gc0, c0)
row("6b_position_area_radius", abs(im["pos"]["max"] - R0*eps) < 2e-6 and abs(im["pos"]["l2"] - R0*eps) < 2e-6 and abs(im["area"]["dev"] - ((1 + eps)**2 - 1)) < 1e-7 and max(im["foot"]) < 1e-12, dict(pos=im["pos"], area=im["area"], foot=im["foot"], expected=R0*eps, expected_area=(1 + eps)**2 - 1))
print(json.dumps(dict(rows=out, failed=fails), indent=1, default=float))

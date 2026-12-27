"""842 kspace1: known-answer rows for the reading script 842_kspace1.py. No run value is opened: the only run state read is s_000 (the fit of the exact solution at t = 0).
  python 842_kspace1_tools.py syn [RUN24 RUN36 RUN48]   numpy-only rows (exact solution, reading functions, words, gate on fake records, refusals to open).
                                                       With the three runs: also the key NAMES of the real log/gate records (no value is printed).
  python 842_kspace1_tools.py real N RUN                 rows that need crest/step (one grid per process; scipy): Lite == full Space on the real s_000, dof match, fit error at t = 0.
  python 842_kspace1_tools.py all RUN24 RUN36 RUN48      syn, then real for the three grids (child processes), then the fit error decreasing with the grid.
  Optional: env KSPACE1_KINK_PY = path of the run script's kink.py: row A5 compares uref with it (read only)."""
import sys, os, json, math, shutil, tempfile, subprocess, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_sp = importlib.util.spec_from_file_location("K842", os.path.join(HERE, "842_kspace1.py")); K = importlib.util.module_from_spec(_sp); sys.modules["K842"] = K; _sp.loader.exec_module(K)
out = {}; fails = []; GR3 = (24, 36, 48)      # the three runs whose s_000 exist now; grid 60 has no run yet: its fit is the control only
def row(name, ok, info=None): out[name] = dict(ok=bool(ok), info=info); (None if ok else fails.append(name))
rng = np.random.default_rng(7)

# ---------------- A: exact solution and distance ----------------
def rowsA():
    from fractions import Fraction
    c = [Fraction((-1) ** j * math.comb(6, j), 7 + j) for j in range(7)]; n = sum(c); c = [x/n for x in c]
    def deriv_at(k, s):   # exact k-th derivative of S(s) = sum_j c_j s^(7+j)
        tot = Fraction(0)
        for j, cj in enumerate(c):
            p = 7 + j
            if p >= k: tot += cj*math.perm(p, k)*Fraction(s) ** (p - k)
        return tot
    row("A1_smooth_S_ends", K.smooth(0.) == 0 and abs(K.smooth(1.) - 1) < 1e-15 and sum(c) == 1 and all(deriv_at(k, 0) == 0 and deriv_at(k, 1) == 0 for k in range(1, 7)) and deriv_at(7, 0) != 0,
        dict(S1_minus_1=float(K.smooth(1.) - 1), beta_7_7=str(n)))
    # continuity of u across r = R, tangential stress mu beta, jump of the velocity gradient a = 2 A R^2 (bH - bL) ~ -7.9
    cx, cy = K.X0; f = lambda r, t=0.: K.uref(np.array([cx + r]), np.array([cy]), t)[1][0] - K.UD[1]        # on the +x axis: v = V_alpha(r) (e_theta = (0, 1))
    h = 1e-4; V0 = f(K.R0)
    dm = (3*V0 - 4*f(K.R0 - h) + f(K.R0 - 2*h))/(2*h); dp = (-3*V0 + 4*f(K.R0 + h) - f(K.R0 + 2*h))/(2*h)
    bL = K.OMEGA/K.R0**2; bH = bL*K.MU["L"]/K.MU["H"]; a_exact = 2*K.R0**2*(bH - bL)
    a_num = (dp - V0/K.R0) - (dm - V0/K.R0)
    row("A2_interface_conditions", abs(f(K.R0 + 1e-12) - f(K.R0 - 1e-12)) < 1e-10 and abs(V0 - K.OMEGA*K.R0) < 1e-14 and abs(K.MU["L"]*bL - K.MU["H"]*bH) < 1e-16 and abs(a_num - a_exact) < 2e-5 and abs(a_exact + 7.9) < .1,
        dict(V_at_R=float(V0), omega_R=K.OMEGA*K.R0, a_numeric=float(a_num), a_formula=float(a_exact), stress_L=K.MU["L"]*bL, stress_H=K.MU["H"]*bH))
    worst = 0.; e = 1e-6
    for t in (0., .025, .075):
        x = rng.random(4000); y = rng.random(4000); keep = np.abs(K.radius(x, y, t) - K.R0) > 2e-3; x, y = x[keep], y[keep]
        ux1 = K.uref(x + e, y, t)[0]; ux0 = K.uref(x - e, y, t)[0]; vy1 = K.uref(x, y + e, t)[1]; vy0 = K.uref(x, y - e, t)[1]
        worst = max(worst, float(np.abs((ux1 - ux0 + vy1 - vy0)/(2*e)).max()))
    row("A3_divergence_free", worst < 1e-5, dict(max_abs_div=worst))
    x = rng.random(2000); y = rng.random(2000); t = .03; u, v = K.uref(x, y, t); far = K.radius(x, y, t) >= K.R1
    u2, v2 = K.uref(x + 1, y - 2, t)
    row("A4_far_field_U_and_periodic", np.abs(u[far] - K.UD[0]).max() < 1e-15 and np.abs(v[far] - K.UD[1]).max() < 1e-15 and far.sum() > 100 and np.abs(u - u2).max() < 1e-13 and np.abs(v - v2).max() < 1e-13, dict(n_far=int(far.sum())))
    kp = os.environ.get("KSPACE1_KINK_PY")
    if kp and os.path.isfile(kp):
        sp = importlib.util.spec_from_file_location("kinkmod", kp); km = importlib.util.module_from_spec(sp); sp.loader.exec_module(km); km.MU = {"L": 1e-4, "H": 1e-2}; km.RHO = {"L": 1e-3, "H": 1.}
        w = 0.
        for t in (0., .0125, .05, .075):
            x = rng.random(5000); y = rng.random(5000); a = K.uref(x, y, t); b = km.uref(x, y, t); w = max(w, float(np.abs(a[0] - b[0]).max()), float(np.abs(a[1] - b[1]).max()))
        row("A5_uref_equals_run_script_uref", w < 1e-10, dict(max_diff=w, note="the run script's uref, imported and called (read only). The difference is the run script's own rounding: its S is a monomial polynomial and loses about 1e-12 near s = 1 (checked against exact rational arithmetic; this script's S is exact to rounding)"))
    else: row("A5_uref_equals_run_script_uref", True, dict(skipped="KSPACE1_KINK_PY not set: not compared here (rows G4/G6 test the same thing through the run's own fit of s_000)"))
    x = rng.random(20000); y = rng.random(20000); t = .06; c = K.X0 + K.UD*t
    brute = np.min([np.abs(np.hypot(x - c[0] - i, y - c[1] - j) - K.R0) for i in (-1, 0, 1) for j in (-1, 0, 1)], axis=0)
    row("A6_distance_to_exact_circle", np.abs(K.dist_exact(x, y, t) - brute).max() < 1e-14 and K.dist_exact(np.array([c[0] + K.R0]), np.array([c[1]]), t)[0] < 1e-15, dict(max_diff=float(np.abs(K.dist_exact(x, y, t) - brute).max())))
rowsA()

# ---------------- B: reading functions on synthetic point sets ----------------
def synth_points(n=1000, t=0.):
    g = (np.arange(n) + .5)/n; X, Y = np.meshgrid(g, g, indexing="ij"); x, y = X.ravel(), Y.ravel(); w = np.full(x.shape, 1/n**2)
    inside = K.radius(x, y, t) <= K.R0; return {"L": (x[inside], y[inside], w[inside]), "H": (x[~inside], y[~inside], w[~inside])}
def with_e(P, f, t=0.):
    return {ph: (x, y, w, f(x, y, ph), K.dist_exact(x, y, t)) for ph, (x, y, w) in P.items()}
NN = 24; EMPTY = np.array([], int)
P0 = synth_points(); a = 1/16; R = K.R0
one = K.columns(with_e(P0, lambda x, y, p: np.ones_like(x)), EMPTY, NN)
row("B1_constant_field", all(abs(v[0] - 1) < 1e-11 and v[1] == 1 and v[2] > 0 for v in one.values()) and len(one) == 9, dict(ncols=len(one)))
wsum = lambda k: one[k][3]; annulus = math.pi*((R + a)**2 - (R - a)**2); intL = math.pi*(R - a)**2; intH = 1 - math.pi*(R + a)**2
row("B2_region_weights", abs(wsum(("int", "LH")) + wsum(("near", "LH")) - 1) < 1e-12 and abs(wsum(("int", "L")) - intL) < 3e-3 and abs(wsum(("int", "H")) - intH) < 3e-3 and abs(wsum(("near", "LH")) - annulus) < 3e-3,
    dict(int_L=wsum(("int", "L")) - intL, int_H=wsum(("int", "H")) - intH, near_LH=wsum(("near", "LH")) - annulus, note="indicator of a region sampled by a 1000 x 1000 midpoint grid: O(1e-3) of the circle formula, not a bug"))
dd = K.columns(with_e(P0, lambda x, y, p: K.dist_exact(x, y, 0.)), EMPTY, NN)
L2LH = a/math.sqrt(3); L2L = math.sqrt((R*a**3/3 - a**4/4)*2*math.pi/(math.pi*(2*R*a - a*a))); L2H = math.sqrt((R*a**3/3 + a**4/4)*2*math.pi/(math.pi*(2*R*a + a*a)))
row("B3_error_equals_distance_to_exact_circle", abs(dd[("near", "LH")][0]/L2LH - 1) < 2e-3 and abs(dd[("near", "L")][0]/L2L - 1) < 2e-3 and abs(dd[("near", "H")][0]/L2H - 1) < 2e-3 and abs(dd[("near", "LH")][1] - a) < 1e-3 and dd[("int", "LH")][1] > a and
    abs(dd[("all", "LH")][1] - dd[("all", "H")][1]) < 1e-12,
    dict(near_LH=[dd[("near", "LH")][0], L2LH], near_L=[dd[("near", "L")][0], L2L], near_H=[dd[("near", "H")][0], L2H], near_max=dd[("near", "LH")][1], note="polar integral of rho^2 over the annulus, closed form"))
fx = lambda x, y, p: np.where(K.dist_exact(x, y, 0.) > .2, 1., 0.)
cut_cells = np.array([int(np.floor(.9*NN))*NN + int(np.floor(.9*NN))]); P1 = with_e(P0, fx); c1 = K.columns(P1, cut_cells, NN)
row("B4_cut_cells_join_near", c1[("near", "H")][2] > 0 and c1[("near", "H")][1] == 1. and K.columns(P1, EMPTY, NN)[("near", "H")][1] == 0., dict(near_max_with_cut=c1[("near", "H")][1]))
bad = with_e(P0, lambda x, y, p: np.ones_like(x)); bad["L"][3][5] = np.nan
try: K.columns(bad, EMPTY, NN); nan_ok = False
except ValueError: nan_ok = True
e0 = with_e(P0, lambda x, y, p: np.ones_like(x)); e0["H"] = e0["H"][:4] + (np.zeros_like(e0["H"][4]),); e0["L"] = e0["L"][:4] + (np.zeros_like(e0["L"][4]),)
try: K.columns(e0, EMPTY, NN); empty_ok = False
except ValueError: empty_ok = True
row("B5_nan_and_empty_region_raise", nan_ok and empty_ok, {})
rr = K.radius(P0["H"][0], P0["H"][1], 0.); sr = K.split_record(with_e(P0, lambda x, y, p: np.ones_like(x)), EMPTY, NN, rr)
row("B6_heavy_split_record", sr["int|r<R2"] is None and sr["int|r>=R2"] is not None and sr["all|r<R2"] is not None and sr["all|r>=R2"] is not None and R + a > K.R2,
    dict(R_plus_a=R + a, R2=K.R2, note="the interior of the heavy phase lies entirely at r >= R2: the r < R2 part of the record is empty by construction (record, not a gate)"))

# ---------------- C: slopes and words ----------------
def syn_cols(p, ncol_bad=None, bad_val=None):
    cols = {}
    for N in K.GRIDS:
        cols[N] = []
        for ti in range(3):
            d = {}
            for r in K.REGIONS:
                for ph in K.PHASES:
                    key = f"{r}|{ph}"; C = 1. + .3*ti + .1*len(key) + (r == "near")*.5
                    l2 = C*(1/N) ** p; d[key] = dict(l2=l2, linf=3*l2)
            cols[N].append(d)
    if ncol_bad:
        ti, key, nrm, N = ncol_bad; cols[N][ti][key][nrm] = bad_val
    return cols
E4 = [(1/n) ** 4 for n in K.GRIDS]
row("C1_slope_function", abs(K.slope(E4[0], E4[1], 36, 48) - 4) < 1e-12 and abs(K.slope(E4[1], E4[2], 48, 60) - 4) < 1e-12 and K.GRIDS == (36, 48, 60) and K.PAIRS == ((36, 48), (48, 60)), dict(p=[K.slope(E4[0], E4[1], 36, 48), K.slope(E4[1], E4[2], 48, 60)], grids=list(K.GRIDS)))
r_ = K.slope(1/36**2.5, 1/48**2.5, 36, 48); r2_ = K.slope(1/48**2.5, 1/60**2.5, 48, 60)
row("C1b_slopes_use_ln_4_3_and_ln_1p25", abs(r_ - 2.5) < 1e-12 and abs(r2_ - 2.5) < 1e-12 and abs(K.slope(math.e, 1., 48, 60) - 1/math.log(1.25)) < 1e-12 and abs(K.slope(math.e, 1., 36, 48) - 1/math.log(4/3)) < 1e-12, dict(p=[r_, r2_]))
res = {}
for p in (4., 3.7, 2., 1.7): w = K.words(syn_cols(p)); res[p] = (w["m1"]["word"], w["m2"]["word"], w["m1"]["n_slopes"], w["m2"]["n_slopes"], len(w["m1"]["fail"]), len(w["m2"]["fail"]))
want = {4.: ("超える", "超える"), 3.7: ("超えない", "超える"), 2.: ("超えない", "超える"), 1.7: ("超えない", "超えない")}
row("C2_synthetic_h_to_the_p_words_split", all(res[p][:2] == want[p] for p in want) and all(res[p][2:4] == (24, 72) for p in res) and res[3.7][4] == 24 and res[1.7][5] == 72 and res[4.][4] == 0, {str(p): v for p, v in res.items()})
w = K.words(syn_cols(4., (0, "int|H", "l2", 48), syn_cols(4.)[48][0]["int|H"]["l2"]*3.))
bf = w["m1"]["fail"]
row("C3_one_bad_column_fails_M1_only", w["m1"]["word"] == "超えない" and len(bf) == 1 and "T/3・内部・重・L²" in bf[0][1] and bf[0][2] == "36→48" and w["m2"]["word"] == "超える", dict(failing=[(float(p), c, pr) for p, c, pr in bf], lowest3=[(float(p), c, pr) for p, c, pr in w["m1"]["lowest3"]]))
w2 = K.words(syn_cols(4., (2, "near|LH", "linf", 48), syn_cols(4.)[48][2]["near|LH"]["linf"]*50.))
row("C4_one_bad_column_fails_M2_only", w2["m2"]["word"] == "超えない" and w2["m1"]["word"] == "超える" and len(w2["m2"]["fail"]) == 1 and "T・近く・合わせ・L∞" in w2["m2"]["fail"][0][1] and w2["m2"]["fail"][0][2] == "36→48", dict(failing=[(float(p), c, pr) for p, c, pr in w2["m2"]["fail"]]))
wp = K.words(syn_cols(3.8 + 1e-9))["m1"]["word"]; wm = K.words(syn_cols(3.8 - 1e-9))["m1"]["word"]; w18p = K.words(syn_cols(1.8 + 1e-9))["m2"]["word"]; w18m = K.words(syn_cols(1.8 - 1e-9))["m2"]["word"]
row("C5_line_boundaries", (wp, wm, w18p, w18m) == ("超える", "超えない", "超える", "超えない"), dict(p3_8=[wp, wm], p1_8=[w18p, w18m]))
errs = []
for badv in (0., float("nan"), float("inf"), -1.):
    try: K.words(syn_cols(4., (1, "all|H", "linf", 36), badv)); errs.append(False)
    except ValueError: errs.append(True)
row("C6_zero_or_nonfinite_error_is_unreadable", all(errs), dict(cases=errs))
# grid 24 is a record only: the p(24->36) are attached, and even a garbage grid-24 column never changes a word
c24 = syn_cols(4.)[36]; base = K.words(syn_cols(4.)); bad24 = [dict((k, dict(l2=0., linf=0.)) for k in c24[0]) for _ in range(3)]
w_ok = K.words(syn_cols(4.), [dict((k, dict(l2=v["l2"]*(36/24) ** 4, linf=v["linf"]*(36/24) ** 4)) for k, v in t.items()) for t in c24]); w_bad = K.words(syn_cols(4.), bad24)
row("C8_grid24_is_record_only", w_ok["m1"]["word"] == base["m1"]["word"] == w_bad["m1"]["word"] and w_ok["m2"]["word"] == base["m2"]["word"] == w_bad["m2"]["word"] and abs(w_ok["m1"]["p24"][0][0] - 4) < 1e-9 and all(r["p24"] is None for r in w_bad["m1"]["rows"]) and base["m1"]["p24"] is None,
    dict(p24_lowest=float(w_ok["m1"]["p24"][0][0]), garbage_p24_is_None=True))
row("C7_column_counts", len(K.table_rows(syn_cols(4.))[0]) == 12 and len(K.table_rows(syn_cols(4.))[1]) == 36, {})

# ---------------- D: gate on fake records written in the real key layout ----------------
LINES = {"curve": 2.6e-14, "solve": 9.4e-11, "theta": 3.7e-11, "map": 8.9e-16}
def fake_run(root, N, mods=None):
    mods = mods or {}; M = K.MSTEP[N]; Nc = 2*N//3; tau = K.TE/M; os.makedirs(root, exist_ok=True)
    head = dict(N=N, Nc=Nc, M=M, r=1000.0, mmu=100.0, theta=.08, NTH=256*Nc, CASE="tgs", WT="mass", WL=.00099, SGM=.1, R=.26, center=[.5473, .5119], shift=0.0, T=K.TE, tau=tau); head.update(mods.get("head", {}))
    L = [dict(head=head), dict(rec=dict(k=0))]; lines = dict(LINES); lines.update(mods.get("lines", {}))
    if not mods.get("no_lines"): L.append(dict(lines=lines, CQ=mods.get("CQ", .01)))
    G = []
    for k in range(1, M + 1):
        if k in mods.get("skip_steps", ()): continue
        rec = dict(k=k, stop={"map": 8.9e-16, "solve": 5e-11, "curve_it": 3, "curve": 1e-14, "theta_it": 2, "theta": 2e-11}, bad_w=0.0, ratio=[2.45, 2.6], W_kappa=.1)
        g = dict(k=k, grad=.2, grad_y0=.2, q=1e-9, m=1e-12, eta=1e-11, kappa=[1e-12, 1e-12], s=1e-12, st=1e-12, area=1e-12, gap=[.01, .01], gapmax=.02, omega=[1e-12, 1e-12], qend=1e-12, W_kappa=.1, ratio=[2.45, 2.6])
        if k == mods.get("at", 1):
            rec.update(mods.get("rec", {})); rec["stop"].update(mods.get("stop", {})); g.update(mods.get("gate", {}))
        for key in mods.get("drop_gate_keys", ()): g.pop(key, None)
        if k == mods.get("at", 1):
            for key in mods.get("drop_gate_keys_at_step", ()): g.pop(key, None)
        L.append(dict(rec=rec)); G.append(g)
    if mods.get("stopped"): L.append(dict(stopped=3, bad_w=0))
    elif not mods.get("not_done"): L.append(dict(done=True, secs=1.))
    open(root + "/log", "w").write("\n".join(json.dumps(l) for l in L) + "\n")
    if not mods.get("no_gate"): open(root + "/gate.jsonl", "w").write("\n".join(json.dumps(g) for g in G) + "\n")
    for k in sorted({0, M//3, 2*M//3, M}):
        if k in mods.get("no_state", ()): continue
        y = rng.standard_normal(30)
        if k in mods.get("nan_state", ()): y[2] = np.nan
        np.savez(f"{root}/s_{k:03d}.npz", c1=rng.standard_normal(2*Nc), y1=y)
    return root
tmp = tempfile.mkdtemp(prefix="ks1_", dir=os.environ.get("KSPACE1_TMP", "/tmp"))
def fr(N, mods=None, name="r"):
    d = f"{tmp}/{name}{len(os.listdir(tmp))}_{N}"; return fake_run(d, N, mods)
try:
    ok0 = [K.gate(fr(N), N) for N in K.GRIDS]
    row("D0_baseline_fake_passes", all(g["ok"] for g in ok0), [g["why"] for g in ok0])
    cases = [
        ("not_done", {"not_done": True}, "終わっていない"), ("stopped_line", {"stopped": True}, "止まった"), ("missing_step", {"skip_steps": (3,)}, "歩が 1.."),
        ("stop_over_line", {"stop": {"curve": 2.6e-14*1.0000001}}, "停止の線を超える"), ("stop_key_without_line", {"stop": {"newkey": 1e-20}}, "線の無い"), ("no_lines_row", {"no_lines": True}, "lines"), ("CQ_not_0.01", {"CQ": .1}, "CQ"),
        ("outside_points", {"rec": {"bad_w": 1e-3}}, "外の点"), ("ratio_low_log", {"rec": {"ratio": [2.3, 2.6]}}, "局所の比"), ("ratio_high_gate", {"gate": {"ratio": [2.45, 3.1]}}, "局所の比"),
        ("Wk_one_log", {"rec": {"W_kappa": 1.0}}, "W·κ"), ("Wk_gate", {"gate": {"W_kappa": 1.5}}, "W·κ"), ("grad_one", {"gate": {"grad": 1.0}}, "∇P"), ("grad_y0_one_only", {"gate": {"grad_y0": 1.2}}, "∇P"),
        ("grad_key_missing", {"drop_gate_keys": ("grad_y0",)}, "未評価"), ("R_over", {"gate": {"eta": 1e-3}}, "R >"), ("R_tight_only", {"gate": {"gap": [1e5, 1e5]}}, "ゆるい側は通る"),
        ("NTH_128", {"head": {"NTH": 128*16}}, "NTH ≠ 256"), ("NTH_64", {"head": {"NTH": 64*16}}, "NTH ≠ 256"), ("NTH_512", {"head": {"NTH": 512*16}}, "NTH ≠ 256"),
        ("rho_100", {"head": {"r": 100.0}}, "密度比"), ("shifted", {"head": {"shift": .5}}, "置き方"), ("no_gate_file", {"no_gate": True}, "gate.jsonl"),
        ("state_missing_T", {"no_state": (24,)}, "欠け"), ("state_nan", {"nan_state": (8,)}, "NaN"),
    ]
    got = {}
    for nm, mods, key in cases:
        g = K.gate(fr(24, mods), 24); got[nm] = (not g["ok"]) and any(key in w for w in g["why"])
    row("D1_each_row0_trigger_makes_unreadable", all(got.values()), got)
    g = K.gate(fr(24, {"stop": {"curve": 2.6e-14*(1 + 1e-12)}}), 24); row("D2_stop_line_is_strict_and_tolerance_is_recorded", (not g["ok"]) and g["stop_over_with_1e-9_tolerance"] == 0 and g["stop_over"] == {"curve": 1}, dict(stop_over=g["stop_over"], over_with_tol=g["stop_over_with_1e-9_tolerance"]))
    g60 = K.gate(fr(60), 60); bad60 = [K.gate(fr(60, {"head": {"NTH": 128*40}}), 60), K.gate(fr(60, {"head": {"NTH": 256*36}}), 60), K.gate(fr(60, {"head": {"M": 96}}), 60), K.gate(fr(60, {"skip_steps": (150,)}), 60)]
    row("D5_grid60_M150_Nc40_NTH10240", g60["ok"] and g60["head"]["NTH"] == 10240 and g60["head"]["Nc"] == 40 and g60["head"]["M"] == 150 and K.MSTEP[60] == 150 and [K.MSTEP[60]*j//3 for j in (1, 2, 3)] == [50, 100, 150] and all(not g["ok"] for g in bad60), dict(NTH=g60["head"]["NTH"], reasons=[g["why"][0] for g in bad60]))
    g = K.gate(fr(36, {"head": {"N": 24}}), 36); row("D3_wrong_grid_in_directory", (not g["ok"]) and any("格子" in w for w in g["why"]), {})
    g = K.gate(fr(48, {"gate": {"gap": [1e5, 1e5]}}), 48); row("D4_R_tight_vs_loose_recorded", g["R_over_h4_tight"] > .1 > g["R_over_h4_loose"], dict(tight=g["R_over_h4_tight"], loose=g["R_over_h4_loose"]))

    # D6: row 0 at ANY step (the first step, a middle step, the last step): NaN/inf/text in every value the gate reads, and a missing key that has a line
    bad_vals = {}
    for at_name, at in (("first", 1), ("middle", 12), ("last", 24)):
        for nm, mods in (("rec_ratio_nan", {"rec": {"ratio": [2.45, float("nan")]}}), ("rec_ratio_inf", {"rec": {"ratio": [2.45, float("inf")]}}), ("rec_Wk_nan", {"rec": {"W_kappa": float("nan")}}), ("rec_bad_w_nan", {"rec": {"bad_w": float("nan")}}),
                         ("stop_curve_nan", {"stop": {"curve": float("nan")}}), ("stop_map_nan", {"stop": {"map": float("nan")}}), ("stop_solve_text", {"stop": {"solve": "x"}}),
                         ("gate_ratio_nan", {"gate": {"ratio": [float("nan"), 2.6]}}), ("gate_Wk_nan", {"gate": {"W_kappa": float("nan")}}), ("gate_grad_nan", {"gate": {"grad": float("nan")}}), ("gate_grad_y0_nan", {"gate": {"grad_y0": float("nan")}}),
                         ("gate_eta_nan", {"gate": {"eta": float("nan")}}), ("gate_gap_nan", {"gate": {"gap": [float("nan"), 0.]}}), ("gate_kappa_inf", {"gate": {"kappa": [float("inf"), 0.]}}), ("gate_omega_nan", {"gate": {"omega": [0., float("nan")]}}), ("gate_qend_nan", {"gate": {"qend": float("nan")}})):
            mm = dict(mods); mm["at"] = at; g = K.gate(fr(24, mm), 24); bad_vals[f"{at_name}:{nm}"] = (not g["ok"]) and any("有限でない" in w for w in g["why"])
    miss_keys = {}
    for at_name, at in (("first", 1), ("middle", 12), ("last", 24)):
        for lk in ("curve", "solve", "theta", "map"):
            M24 = 24
            d = fr(24, {}); L = [json.loads(l) for l in open(d + "/log")]
            for l in L:
                if "rec" in l and l["rec"]["k"] == at: l["rec"]["stop"].pop(lk, None)
            open(d + "/log", "w").write("\n".join(json.dumps(l) for l in L) + "\n"); g = K.gate(d, 24); miss_keys[f"{at_name}:stop.{lk}"] = (not g["ok"]) and any("線の在る鍵" in w or "stop に" in w or "が無い" in w for w in g["why"])
        d = fr(24, {}); L = [json.loads(l) for l in open(d + "/log")]
        for l in L:
            if "rec" in l and l["rec"]["k"] == at: l["rec"].pop("ratio", None)
        open(d + "/log", "w").write("\n".join(json.dumps(l) for l in L) + "\n"); g = K.gate(d, 24); miss_keys[f"{at_name}:rec.ratio"] = (not g["ok"]) and any("ratio が無い" in w for w in g["why"])
        g = K.gate(fr(24, {"at": at, "drop_gate_keys_at_step": ("eta",)}), 24); miss_keys[f"{at_name}:gate.eta"] = (not g["ok"]) and any("欠け" in w for w in g["why"])
    row("D6a_nonfinite_value_at_any_step_is_unreadable", all(bad_vals.values()) and len(bad_vals) == 48, dict(n=len(bad_vals), failed=[k for k, v in bad_vals.items() if not v]))
    row("D6b_missing_key_with_a_line_at_any_step_is_unreadable", all(miss_keys.values()) and len(miss_keys) == 18, dict(n=len(miss_keys), failed=[k for k, v in miss_keys.items() if not v]))
    # ---------------- E: refusals to open ----------------
    FS = {"int|r<R2": None, "int|r>=R2": dict(l2=1., linf=2., n=3, sumw=.1), "all|r<R2": dict(l2=1.5, linf=2.5, n=4, sumw=.2), "all|r>=R2": dict(l2=2., linf=3., n=5, sumw=.3)}
    calls = []; pcalls = []; fcalls = []
    def no_spawn(run, N): calls.append(N); raise RuntimeError("spawn must not be called")
    def permit_yes(): pcalls.append(1); return "deadbeef"
    def permit_no(): pcalls.append(1); raise SystemExit("開かない：許しの行が無い（試験）")
    no_fit = lambda N: (fcalls.append(N), (_ for _ in ()).throw(RuntimeError("fit must not be called")))[1]
    buf = []; pr = lambda s: buf.append(s)
    def trio(mods_by_N=None, g24=None):
        mods_by_N = mods_by_N or {}; d = {N: fr(N, mods_by_N.get(N, {}), "t") for N in K.GRIDS}
        if g24 is not None: d[24] = fr(24, g24, "t")
        return d
    def fitf(N):
        sc = lambda c: {k: dict(l2=v["l2"]*(36/24) ** 4, linf=v["linf"]*(36/24) ** 4) for k, v in c.items()}
        return dict(N=N, times=[dict(cols=(syn_cols(4.)[N][j] if N != 24 else sc(syn_cols(4.)[36][j]))) for j in range(3)])
    def go(runs, oid, permit_fn=permit_yes, spawn_fn=no_spawn, fit_fn=no_fit): return K.run_all(runs, oid, pr, permit_fn=permit_fn, spawn_fn=spawn_fn, fit_fn=fit_fn)
    good = trio(); r = go(good, None); e1 = (not r["opened"]) and not calls and not pcalls and K.__dict__.get("_L") == {}
    r = go(good, "8089672120"); e2 = (not r["opened"]) and not calls and "合わ" in r["word"]       # the 128-sample answer number is refused
    r = go(good, "8103170482"); e2b = (not r["opened"]) and not calls
    s128 = trio({N: {"head": {"NTH": 128*(2*N//3)}} for N in K.GRIDS}); r = go(s128, K.SAME_ID); e3 = (not r["opened"]) and not calls and "読めない" in r["word"]
    unf = trio({48: {"not_done": True}}); r = go(unf, K.SAME_ID); e4 = (not r["opened"]) and not calls and "読めない" in r["word"]
    s128b = trio({60: {"head": {"NTH": 128*40}}}); r = go(s128b, K.SAME_ID); e4b = (not r["opened"]) and not calls
    miss = trio({60: {"no_state": (100,)}}); r = go(miss, K.SAME_ID); e5 = (not r["opened"]) and not calls
    e5b = all(not (go(trio({60: m}), K.SAME_ID)["opened"]) for m in ({"not_done": True}, {"stop": {"curve": 1e-12}}, {"rec": {"bad_w": 1e-3}}))    # grid 60 stops short / over the line
    row("E1_default_mode_computes_no_value_and_loads_no_main_code", e1, dict(spawn_calls=len(calls), permit_calls=len(pcalls)))
    row("E2_wrong_same_answer_number_does_not_open", e2 and e2b, {})
    row("E3_128_sample_set_does_not_open", e3, {})
    row("E4_unfinished_set_does_not_open", e4 and e4b and e5 and e5b and not pcalls, dict(unfinished_48=e4, grid60_128=e4b, state_missing_60=e5, grid60_stops_or_over=e5b, permit_asked=len(pcalls)))
    # a bad grid 24 never blocks and never changes the word: it is not even asked about for a gate; grid 24 failing its gate is only printed
    r = go(trio(g24={"not_done": True}), K.SAME_ID, spawn_fn=lambda run, N: dict(N=N, M=K.MSTEP[N], which=[], times=[dict(k=0, cols=c, heavy_split_record=FS) for c in syn_cols(4.)[N]]), fit_fn=fitf)
    row("E4b_grid24_failing_gate_does_not_change_word_or_block", r["opened"] and r["words"]["m1"]["word"] == "超える" and r["words"]["m2"]["word"] == "超える" and r["words"]["m1"]["p24"] is None and any("格子 24：行 0" in b for b in buf), dict(gate24_ok=r["gate24"]["ok"]))
    def rd24(run, N): return dict(N=N, M=K.MSTEP[N], which=[], times=[dict(k=0, cols=(syn_cols(4.)[N][j] if N != 24 else {k: dict(l2=v["l2"]*(36/24) ** 4, linf=v["linf"]*(36/24) ** 4) for k, v in syn_cols(4.)[36][j].items()}), heavy_split_record=FS) for j in range(3) for c in [None]])
    buf.clear(); r = go(trio(g24={}), K.SAME_ID, spawn_fn=rd24, fit_fn=fitf)
    row("E4c_grid24_passing_gate_is_read_and_its_p24_is_recorded", r["opened"] and r["words"]["m1"]["p24"] is not None and abs(r["words"]["m1"]["p24"][0][0] - 4) < 1e-9 and r["words"]["m1"]["word"] == "超える" and any("記録 p(24→36)" in b for b in buf) and sum(b.startswith("      ") and "並べない" not in b and b.count("、") == 3 for b in buf) == 48, {})
    # permit line (#902): without it, even the right number and passing gates do not open
    calls.clear(); pcalls.clear(); r = go(good, K.SAME_ID, permit_fn=permit_no)
    row("E9_no_permit_line_does_not_open_and_nothing_is_spawned", (not r["opened"]) and pcalls == [1] and not calls and "許しの行" in r["word"], dict(word=r["word"]))
    def make_remote(now_md):
        base = tempfile.mkdtemp(prefix="ks1git_", dir=tmp); bare = base + "/o.git"; wc = base + "/w"; env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t" + chr(64) + "h.invalid", GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t" + chr(64) + "h.invalid")
        run_ = lambda *a, cwd=None: subprocess.run(a, cwd=cwd, env=env, check=True, capture_output=True)
        run_("git", "init", "-q", "--bare", "-b", "main", bare); run_("git", "clone", "-q", bare, wc); os.makedirs(wc + "/docs"); open(wc + "/docs/now.md", "w").write(now_md)
        run_("git", "add", "-A", cwd=wc); run_("git", "commit", "-q", "-m", "x", cwd=wc); run_("git", "push", "-q", "origin", "HEAD:main", cwd=wc); return wc
    sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", ".."))); from tools.ops.open_gate import require_open, NotOpen
    line = f"許す：{K.TABLE_VERSION} {K.GROUP}"
    cases_gate = {"no_line": "# t\n## 未開封の値\n| 組 | 条件 |\n", "other_table_version": f"## 未開封の値\n許す：{'0'*40} {K.GROUP}\n", "other_group": f"## 未開封の値\n許す：{K.TABLE_VERSION} 別の組\n",
                  "line_in_other_section": f"## 別の節\n{line}\n## 未開封の値\nなし\n", "line_with_trailing_text": f"## 未開封の値\n{line} 以外\n", "line_present": f"## 未開封の値\n- {line}\n"}
    got = {}
    for nm, md in cases_gate.items():
        wc = make_remote(md)
        try: require_open(K.TABLE_VERSION, K.GROUP, repo=wc); got[nm] = True
        except SystemExit: got[nm] = False
    row("E10_open_gate_with_real_git_remote_examples", got == {"no_line": False, "other_table_version": False, "other_group": False, "line_in_other_section": False, "line_with_trailing_text": False, "line_present": True}, got)
    wc_no = make_remote(cases_gate["no_line"]); wc_yes = make_remote(cases_gate["line_present"])
    calls.clear(); r = go(good, K.SAME_ID, permit_fn=lambda: require_open(K.TABLE_VERSION, K.GROUP, repo=wc_no))
    r2 = go(good, K.SAME_ID, permit_fn=lambda: require_open(K.TABLE_VERSION, K.GROUP, repo=wc_yes), spawn_fn=lambda run, N: dict(N=N, M=K.MSTEP[N], which=[], times=[dict(k=0, cols=c, heavy_split_record=FS) for c in syn_cols(4.)[N]]), fit_fn=fitf)
    row("E11_run_all_with_real_open_gate_refuses_then_opens", (not r["opened"]) and not calls and r2["opened"] and "permit_main" in r2 and len(r2["permit_main"]) == 40, dict(refused_word=r["word"], permit_main_len=len(r2.get("permit_main", ""))))
    row("E12_script_permit_function_is_open_gate", K.permit.__code__.co_names.count("require_open") == 1 and K.TABLE_VERSION == "2eb567ff9a4e66ec4833cb9956eeb9b267429850" and K.GROUP == "粘性の跳びの組での、相の中と界面の近くの空間の精度", dict(table_version=K.TABLE_VERSION, group=K.GROUP))
    # right number, gates pass, permit given: values opened (reader and control replaced by fake columns), words and fixed words printed
    fk = {N: [dict(t=(j + 1)*K.TE/3, cols=c) for j, c in enumerate(syn_cols(4.)[N])] for N in K.GRIDS}
    rd = lambda p: (lambda run, N: dict(N=N, M=K.MSTEP[N], which=[K.MSTEP[N]*j//3 for j in (1, 2, 3)], times=[dict(k=0, t=0., cols=c, heavy_split_record=FS) for c in syn_cols(p)[N]]))
    buf.clear(); r = go(good, K.SAME_ID, spawn_fn=rd(4.), fit_fn=fitf); txt = "\n".join(buf)
    nctl = sum(b.startswith("   対照 ") and b.count("、") == 2 for b in buf); nrun = sum(b.startswith("      ") and b.count("、") == 2 for b in buf); nsplit = [b for b in buf if b.startswith("記録 N=")]
    row("E5_right_number_gates_permit_open_and_print_fixed_words", r["opened"] and r["words"]["m1"]["word"] == "超える" and r["words"]["m2"]["word"] == "超える" and all(f in txt for f in K.FIXED_WORDS) and "対照 (M1) p(36→48) 低い方から 3 つ" in txt and "対照 (M2) p(48→60) 低い方から 3 つ" in txt, dict(has_control_lines=("対照" in txt)))
    row("E5c_control_prints_all_48_columns_with_three_slopes", nctl == 48 and sum("対照（当てはめた場。記録）" in b and "全部の欄" in b for b in buf) == 2 and len(r["control"][0]) == 12 and len(r["control"][1]) == 36 and all(x["p24"] is not None for rr in r["control"] for x in rr), dict(control_lines=nctl))
    row("E5d_run_table_prints_all_48_columns", nrun == 48 and sum("全部の欄（欄：誤差 36・48・60" in b for b in buf) == 2, dict(run_lines=nrun))
    row("E5e_heavy_split_prints_int_and_all_both_sides_with_L2_and_max", len(nsplit) == 36 and sum("内部・r<R₂：点無し" in b for b in nsplit) == 9 and sum("内部・r≥R₂：L²" in b and "最大" in b for b in nsplit) == 9 and sum("全体・r<R₂：L²" in b and "最大" in b for b in nsplit) == 9 and sum("全体・r≥R₂：L²" in b and "最大" in b for b in nsplit) == 9, dict(split_lines=len(nsplit)))
    # E13/E14: the control is made BEFORE any run value is read; if it cannot be made the command stops with no run read
    order = []; 
    def spawn_o(run, N): order.append(("read", N)); return rd(4.)(run, N)
    def fit_o(N): order.append(("fit", N)); return fitf(N)
    buf.clear(); go(good, K.SAME_ID, spawn_fn=spawn_o, fit_fn=fit_o); firstread = min(i for i, o in enumerate(order) if o[0] == "read"); lastfit = max(i for i, o in enumerate(order) if o[0] == "fit")
    row("E14_control_is_made_before_any_run_is_read", lastfit < firstread and len([o for o in order if o[0] == "fit"]) == 4, dict(order=order))
    calls.clear(); pcalls.clear(); buf.clear()
    r = go(good, K.SAME_ID, spawn_fn=no_spawn, fit_fn=lambda N: (_ for _ in ()).throw(RuntimeError("メモリが足りない（試験）")))
    row("E13_control_failure_stops_before_reading_any_run", (not r["opened"]) and "reads" not in r and not calls and pcalls == [1] and "止まった（対照が作れない" in r["word"] and any("止まった" in b for b in buf), dict(word=r["word"]))
    row("E5b_new_fixed_word_is_printed", "読む格子は 36・48・60（値の前に 24・36・48 から替えた：#145 8112336006）" in txt and "読む格子は 36・48・60（値の前に 24・36・48 から替えた：#145 8112336006）" in K.FIXED_WORDS, {})
    buf.clear(); r = go(good, K.SAME_ID, spawn_fn=rd(3.7), fit_fn=fitf); row("E6_below_line_prints_name_of_failing_columns", r["words"]["m1"]["word"] == "超えない" and any("外れた欄" in b for b in buf), dict(m1_fail=len(r["words"]["m1"]["fail"])))
    def runmain(args):
        so = sys.stdout; sys.stdout = open(os.devnull, "w")
        try: return K.main(args)
        finally: sys.stdout.close(); sys.stdout = so
    row("E7_cli_argument_errors", runmain(["--open"]) == 2 and runmain([good[36]]) == 2 and runmain(["--open", "1", good[36]]) == 2 and runmain([good[36], good[48], good[60], good[36], good[48]]) == 2, {})
    row("E8_default_cli_returns_0", runmain([good[36], good[48], good[60]]) == 0 and runmain(["--open", "1", good[36], good[48], good[60]]) == 0, {})
finally: shutil.rmtree(tmp, ignore_errors=True)

# ---------------- F: key names of the real records (no value is printed) ----------------
def key_rows(runs):
    need_rec = {"k", "stop", "ratio", "bad_w", "W_kappa"}; need_gate = {"k", "grad", "grad_y0", "eta", "m", "qend", "kappa", "s", "st", "area", "gap", "omega", "W_kappa", "ratio"}; need_head = {"N", "Nc", "M", "r", "mmu", "NTH", "CASE", "WT", "SGM", "R", "center", "shift", "T", "tau"}; res = {}
    for N, d in runs.items():
        L = [json.loads(l) for l in open(d + "/log")]; G = [json.loads(l) for l in open(d + "/gate.jsonl")] if os.path.isfile(d + "/gate.jsonl") else []
        h = [l["head"] for l in L if "head" in l][0]; rec = [l["rec"] for l in L if "rec" in l and l["rec"]["k"] >= 1]; ln = [l for l in L if "lines" in l]
        res[N] = dict(head_missing=sorted(need_head - set(h)), rec_missing=sorted(need_rec - set(rec[0])) if rec else "no step yet", gate_missing=sorted(need_gate - set(G[0])) if G else "no gate line yet",
                      lines_keys=sorted(ln[0]["lines"]) if ln else None, stop_keys=sorted(rec[0]["stop"]) if rec else None, CQ_key=("CQ" in ln[0]) if ln else None)
    ok = all(v["head_missing"] == [] and v["lines_keys"] == ["curve", "map", "solve", "theta"] and v["CQ_key"] and v["rec_missing"] in ([], "no step yet") and v["gate_missing"] in ([], "no gate line yet") and (v["stop_keys"] is None or set(k for k in v["stop_keys"] if not k.endswith("_it")) <= set(v["lines_keys"])) for v in res.values())
    row("F1_real_record_key_names", ok, res)

def syn(argv):
    if len(argv) == 3: key_rows(dict(zip(GR3, argv)))
    else: row("F1_real_record_key_names", True, dict(skipped="the three run directories were not given: the fake records follow the key layout of the run script text only"))
    return dict(rows=dict(out), failed=list(fails))

# ---------------- G: rows that need crest/step on the real s_000 (one grid per process) ----------------
def real(N, run):
    L = K.load_modules(N); R, G = L["R"], L["G"]; c0, y0 = K.state(run, 0); M = K.MSTEP[N]
    S = R.Space(c0, N, {"L": 1.0, "H": 1.0}, ngc=L["NGC"]); Lt = K.Lite(c0, N)
    same = all(np.array_equal(S.pts[p][i], Lt.pts[p][i]) for p in "LH" for i in range(3)) and S.nodes == Lt.nodes and S.off == Lt.off and S.ndof == Lt.ndof and all(np.array_equal(S.lut[p], Lt.lut[p]) for p in "LH") and S.cut == Lt.cut
    row("G1_lite_equals_full_space", same, dict(ndof=int(S.ndof), len_y=int(len(y0)), n_cut=len(S.cut), ngc=L["NGC"], PAD=int(R.Space.PAD), cut_points_default=list(G.points.__defaults__)))
    row("G2_dof_equals_len_y_on_s000", len(y0) == S.ndof, dict(ndof=int(S.ndof), len_y=int(len(y0))))
    wL, wH = S.pts["L"][2].sum(), S.pts["H"][2].sum(); aq = L["area_quad"](c0)
    row("G3_weights", abs(wL + wH - 1) < 1e-12 and abs(wL/aq - 1) < 1e-9, dict(sum=float(wL + wH), wL_over_area_quad=float(wL/aq)))
    r = K.read_time(run, N, 0, M)       # k = 0: the fit of the exact solution (t = 0); the only state read
    cut = r["cols"]
    row("G4_fit_error_finite_bad_points_zero_and_regions_nonempty", r["bad_points"] == 0 and all(math.isfinite(v["l2"]) and v["l2"] > 0 and v["n"] > 0 for v in cut.values()) and len(cut) == 9, dict(ndof=r["ndof"], npts=r["npts"], n_cut=r["n_cut"], bad_points=r["bad_points"]))
    x, y, w = S.pts["L"]; xh, yh, wh = S.pts["H"]; cell = lambda xx, yy: (np.floor(xx*N).astype(int) % N)*N + (np.floor(yy*N).astype(int) % N); cc = np.array([i*N + j for i, j in S.cut])
    d_cut = np.concatenate([K.dist_exact(xx, yy, 0.)[np.isin(cell(xx, yy), cc)] for xx, yy in ((x, y), (xh, yh))])
    row("G5_cut_cells_lie_on_the_exact_circle", d_cut.size > 0 and d_cut.max() < 1.5/N*math.sqrt(2), dict(max_distance_over_h=float(d_cut.max()*N), n=int(d_cut.size)))
    return dict(N=N, cols=cut, rows=dict(out), failed=list(fails), ndof=r["ndof"])

def allrows(argv):
    s = syn(argv); allfails = list(s["failed"]); allrows_ = dict(s["rows"]); fit = {}
    for N, run in zip(GR3, argv):
        p = subprocess.run([sys.executable, "-I", os.path.abspath(__file__), "real", str(N), run], capture_output=True, text=True)
        if p.returncode != 0 and not p.stdout.strip(): allrows_[f"G_N{N}_crashed"] = dict(ok=False, info=(p.stderr.strip().splitlines() or ["?"])[-1]); allfails.append(f"G_N{N}_crashed"); continue
        d = json.loads(p.stdout); fit[N] = d["cols"]
        for k, v in d["rows"].items():
            if k.startswith("G"): allrows_[f"{k}_N{N}"] = v
        allfails += [f"{k}_N{N}" for k in d["failed"] if k.startswith("G")]
    if len(fit) == 3:
        sl = {}; allok = True; mn = 1e9
        for key in fit[24]:
            for nrm in ("l2", "linf"):
                E = [fit[N][key][nrm] for N in GR3]; p = (K.slope(E[0], E[1], 24, 36), K.slope(E[1], E[2], 36, 48)); sl[f"{key}|{nrm}"] = dict(E=E, p=p); allok &= bool(E[0] > E[1] > E[2]); mn = min(mn, *p)
        allrows_["G6_fit_error_decreases_with_grid"] = dict(ok=bool(allok), info=dict(min_slope=mn, n_columns=len(sl), criterion="strictly decreasing on 24 -> 36 -> 48 in all 18 columns (fixed before running); the slopes are recorded", columns=sl))
        if not allok: allfails.append("G6_fit_error_decreases_with_grid")
    # H1: the whole --open path (gate on fake records that pass -> child processes read real states -> words) on COPIES of the real s_000
    # (the fit at t = 0 put at the three reading steps). Path test only: the numbers are the fit read at later times, not run values.
    tmp2 = tempfile.mkdtemp(prefix="ks1e2e_", dir=os.environ.get("KSPACE1_TMP", "/tmp"))
    try:
        runs = {}; real_grids = K.GRIDS; K.GRIDS = GR3      # grid 60 has no s_000 to copy: the path test uses 24, 36, 48
        for N, src in zip(GR3, argv):
            d = fake_run(f"{tmp2}/e2e_{N}", N); M = K.MSTEP[N]
            for k in sorted({0, M//3, 2*M//3, M}): shutil.copy(f"{src}/s_000.npz", f"{d}/s_{k:03d}.npz")
            runs[N] = d
        buf = []; fd = os.environ.get("KSPACE1_FITDIR")
        def fitf_(N):
            if not fd: raise RuntimeError("KSPACE1_FITDIR is not set")
            return json.load(open(f"{fd}/fit{N}.json"))
        r = K.run_all(runs, K.SAME_ID, buf.append, permit_fn=lambda: "0"*40, fit_fn=fitf_); K.GRIDS = real_grids; ok = bool(r.get("opened")) and "words" in r and all(len(r["reads"][N]["times"]) == 3 for N in GR3)
        ok = ok and all(r["reads"][N]["which"] == [K.MSTEP[N]*j//3 for j in (1, 2, 3)] for N in GR3) and r["words"]["m1"]["n_slopes"] == 24 and r["words"]["m2"]["n_slopes"] == 72
        ok = ok and all(f in "\n".join(buf) for f in K.FIXED_WORDS) and all(abs(r["reads"][N]["times"][j]["t"] - K.TE*(j + 1)/3) < 1e-15 for N in GR3 for j in range(3))
        allrows_["H1_end_to_end_open_path_on_s000_copies"] = dict(ok=ok, info=dict(opened=r.get("opened"), n_m1=r.get("words", {}).get("m1", {}).get("n_slopes"), n_m2=r.get("words", {}).get("m2", {}).get("n_slopes"), steps={N: r["reads"][N]["which"] for N in r["reads"]} if "reads" in r else None, note="path test: values are the t = 0 fit read at later times, not run values; nothing of them is quoted"))
        if not ok: allfails.append("H1_end_to_end_open_path_on_s000_copies")
    except Exception as ex:
        allrows_["H1_end_to_end_open_path_on_s000_copies"] = dict(ok=False, info=repr(ex) + " | " + " / ".join(__import__("traceback").format_exc().splitlines()[-4:])); allfails.append("H1_end_to_end_open_path_on_s000_copies")
    finally: K.GRIDS = (36, 48, 60); shutil.rmtree(tmp2, ignore_errors=True)
    # H2: the control (exact solution fitted on the exact circle at T/3, 2T/3, T; no run) read for the four grids, from the files written by `842_kspace1.py --child-fit N`
    fd = os.environ.get("KSPACE1_FITDIR")
    if fd and all(os.path.isfile(f"{fd}/fit{N}.json") for N in (24, 36, 48, 60)):
        fc = {N: [t["cols"] for t in json.load(open(f"{fd}/fit{N}.json"))["times"]] for N in (24, 36, 48, 60)}; m1, m2 = K.table_rows({N: fc[N] for N in K.GRIDS}, fc[24])
        low = {"M1": sorted((r["p24"], K.label(r)) for r in m1), "M2": sorted((r["p24"], K.label(r)) for r in m2)}
        disc = {"T/3・内部・重・L∞": 3.750, "2T/3・内部・重・L∞": 3.669, "T・内部・重・L∞": 3.462, "T・内部・軽・L∞": 3.758}      # TABLE_KINK_SPACE.md, 足し書き（固定の時点で分かっている事）
        got = dict((c, p) for p, c in low["M1"]); below1 = [c for p, c in low["M1"] if p < K.LINE_M1]; below2 = [c for p, c in low["M2"] if p < K.LINE_M2]
        ok = all(abs(got[c] - v) < 6e-4 for c, v in disc.items()) and sorted(below1) == sorted(disc) and below2 == []
        allrows_["H2a_control_p24_reproduces_the_numbers_in_the_table"] = dict(ok=ok, info=dict(table_numbers=disc, mine={c: got[c] for c in disc}, below_3p8_M1=below1, below_1p8_M2=below2, note="the four numbers and the statement 'M2 all >= 1.8' are in the table text (2 scripts, same field)"))
        if not ok: allfails.append("H2a_control_p24_reproduces_the_numbers_in_the_table")
        res = {}
        for nm, rows, line in (("M1", m1, K.LINE_M1), ("M2", m2, K.LINE_M2)):
            for i, pn in enumerate(K.PAIR_NAMES):
                lo = sorted((r["p"][i], K.label(r)) for r in rows); res[f"{nm} p({pn})"] = dict(lowest3=[(p, c) for p, c in lo[:3]], below_line=[(p, c) for p, c in lo if p < line], n=len(lo))
        okc = all(math.isfinite(p) for v in res.values() for p, _ in v["lowest3"]) and all(v["n"] == (12 if k.startswith("M1") else 36) for k, v in res.items())
        allrows_["H2b_control_p36_48_and_p48_60"] = dict(ok=okc, info=dict(control=res, note="record, not a pass: columns below the line are named under below_line (empty = every control column reaches the line)"))
        if not okc: allfails.append("H2b_control_p36_48_and_p48_60")
    else: allrows_["H2_control_not_computed"] = dict(ok=True, info="KSPACE1_FITDIR not set or a fit file missing: H2a/H2b skipped")
    return dict(rows=allrows_, failed=allfails)

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "syn"
    if mode == "syn": r = syn(sys.argv[2:])
    elif mode == "real": r = real(int(sys.argv[2]), sys.argv[3])
    elif mode == "all": r = allrows(sys.argv[2:])
    else: sys.exit("mode")
    if mode == "real": print(json.dumps(r, default=float))
    else:
        for k, v in r["rows"].items(): print(("PASS " if v["ok"] else "FAIL ") + k)
        print(json.dumps(r, indent=1, default=float)); print(f"rows {len(r['rows'])} failed {len(r['failed'])}: {r['failed']}")
    sys.exit(0 if not r["failed"] else 1)

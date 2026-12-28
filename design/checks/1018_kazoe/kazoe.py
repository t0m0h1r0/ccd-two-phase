"""#1018: count, from outside, (U5) the node-without-dof marks and (U4) the dropped short intervals and shallow crossings (cut.py) of the base run. No step script is edited: functions are wrapped in memory and the drop lines are watched with sys.monitoring.
kazoe.py wrap OUT   : run setups/stop_tau_h4/tac.py OUT with the counters; counts in OUT/kazoe.jsonl
kazoe.py plain OUT  : run tac.py OUT through the same front door, no counters
kazoe.py jiken OUT  : positive controls of the counters (no run)
--t12 (trial only)  : N = 12 is not in tac.py's table of step numbers; the table is widened in memory by 12: 6 (tau = 1.8 h^2 holds). Not used for 24 and 36.
Environment: that of crest/step/env.sh theoremA N THREADS, PYTHONPATH with setups/stop_tau_h4, SHIFT=0 (hashiru.sh)."""
import sys, os, json, hashlib, collections
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.abspath(HERE + "/../../.."); SETUP = TOP + "/crest/step/setups/stop_tau_h4"; TAC = SETUP + "/tac.py"
t12 = "--t12" in sys.argv; args = [a for a in sys.argv[1:] if a != "--t12"]; MODE, OUT = args[0], os.path.abspath(args[1]); assert MODE in ("wrap", "plain", "jiken")

def run_tac():
    sys.argv = [TAC, OUT]; src = open(TAC).read()
    if t12:
        a = "{24: 24, 36: 54, 48: 96, 60: 150}"; assert src.count(a) == 1; src = src.replace(a, "{12: 6, 24: 24, 36: 54, 48: 96, 60: 150}")
    exec(compile(src, TAC, "exec"), {"__name__": "__main__", "__file__": TAC, "__builtins__": __builtins__})

if MODE == "plain": run_tac(); sys.exit()

import numpy as np
import fastA, r3t as T, t4, stop                                  # the order of tac.py
import cut
D, T3, RM, G = T.D, T.T3, T.RM, T.G; R = T3.R; me = __file__
CELL = np.arange(6) - 2
STEP = 0; MARK = {}; DROP = {}; LAST_PTS = {}; LAST_EXACT = [None]; FLOW = []

def site(skip=()):
    """nearest caller outside this file (and outside the named functions): file:function:line"""
    f = sys._getframe(1)
    while f and (f.f_code.co_filename == me or f.f_code.co_name in skip): f = f.f_back
    if f is None: return "kazoe.py", ""
    return f"{os.path.basename(f.f_code.co_filename)}:{f.f_code.co_name}:{f.f_lineno}", f.f_code.co_name

def cell_mask(S, ph, x, z):
    n = S.N; neg = S.lut[ph] < 0; i = np.floor(np.asarray(x)*n).astype(int) % n; k = np.floor(np.asarray(z)*n).astype(int) % n
    if not neg.any(): return np.zeros(len(i), bool)
    tab = np.zeros((n, n), bool)
    for a in CELL:
        for b in CELL: tab |= np.roll(neg, (-a, -b), (0, 1))
    return tab[i, k]

def zero_basis(S, ph, x, z, m):
    """largest |value| at the marked points of the basis of the nodes read as 0: (stream function phi phi, velocity = its curl)."""
    if not m.any(): return 0.0, 0.0
    n = S.N; i, k, Sx, Sy = R.local(np.asarray(x)[m], np.asarray(z)[m], n, 1); lut = S.lut[ph]; miss = lut[((i[:, None] + CELL) % n)[:, :, None], ((k[:, None] + CELL) % n)[:, None, :]] < 0
    t = lambda P, Q: np.abs(P[:, :, None]*Q[:, None, :])[miss]
    return float(t(Sx[0], Sy[0]).max()), float(max(t(Sx[0], Sy[1]).max(), t(Sx[1], Sy[0]).max()))

def row(where, tag, ph, has_w):
    key = (STEP, where, tag, ph)
    if key not in MARK: MARK[key] = dict(step=STEP, site=where, tag=tag, ph=ph, groups=0, calls=0, points=0, marked_evals=0, marked_points=0, weight_sum=0.0 if has_w else None, zero_psi_max=0.0, zero_vel_max=0.0, mask_mismatch=0)
    return MARK[key]

def add_eval(o, S, ph, x, z, bad):
    """one evaluation call: returns the mask"""
    bad = np.asarray(bad); m = cell_mask(S, ph, x, z); o["calls"] += 1; o["marked_evals"] += int(bad.sum()); o["mask_mismatch"] += int((bad != m).sum())
    if bad.any():
        a, b = zero_basis(S, ph, x, z, bad); o["zero_psi_max"] = max(o["zero_psi_max"], a); o["zero_vel_max"] = max(o["zero_vel_max"], b)
    return bad

def add_group(o, union, w):
    """one set of points (a flow, or a single call): points = the set's size, marked_points = points marked in any call of the set."""
    o["groups"] += 1; o["points"] += len(union); o["marked_points"] += int(union.sum())
    if o["weight_sum"] is not None:
        assert w is not None and len(w) == len(union); o["weight_sum"] += float(np.asarray(w)[union].sum())

# ---- the points and their weights
_exact = D.exact_quad
def exact_quad(*a, **k):
    o = _exact(*a, **k); LAST_EXACT[0] = o; return o

# ---- U5: the three routes by which the run evaluates the velocity basis with the mark
_ev = G.ev
def ev(S, ph, x, y):
    u, v, cols, bad = _ev(S, ph, x, y); where, fn = site(); e = LAST_EXACT[0]
    load = fn == "force" and e is not None and x is e[0] and y is e[1]; w = np.hypot(e[2], e[3]) if load else None
    o = row(where, "荷重の点" if load else "他", ph, w is not None); b = add_eval(o, S, ph, x, y, bad); add_group(o, b, w)
    return u, v, cols, bad
_vel, _flow = T3.vel, T3.flow
def vel(S, ph, y, x, z):
    u, v, bad = _vel(S, ph, y, x, z)
    if FLOW:
        o, union = FLOW[-1]; union |= add_eval(o, S, ph, x, z, bad)
    else:
        where, fn = site(); P = S.pts[ph]; w = P[2] if x is P[0] and z is P[1] else None
        o = row(where, "診断（直の評価）", ph, w is not None); b = add_eval(o, S, ph, x, z, bad); add_group(o, b, w)
    return u, v, bad
def flow(S, ph, y, x, z, tau):
    where, fn = site(skip=("flow",)); w = None; P = LAST_PTS.get(ph)
    if P is not None and x is P[0]: tag, w = "求積点（flow）", P[2]
    elif fn == "fit_theta": tag = "Θ の標本"
    else: tag = "診断（flow）"
    o = row(where, tag, ph, w is not None); union = np.zeros(len(x), bool); FLOW.append((o, union))
    try: return _flow(S, ph, y, x, z, tau)
    finally: FLOW.pop(); add_group(o, union, w)
_bmat = G.bmat
def bmat(S, ph, x, y):
    B, bad = _bmat(S, ph, x, y); where, fn = site(); P = LAST_PTS.get(ph); w = P[2] if P is not None and len(P[2]) == len(x) else None
    o = row(where, "求積点（行列）" if w is not None else "他", ph, w is not None); b = add_eval(o, S, ph, x, y, bad); add_group(o, b, w)
    return B, bad

# ---- U4: the three drop lines, watched without editing them
LINES = [("r3g.py points (b - a < 1e-15)", G.points, "if b - a < 1e-15: continue", 1e-15), ("r2space.py cell_points (b - a < 1e-16)", R.cell_points, "if b - a < 1e-16: continue", 1e-16), ("r2space.py _curve_quad (b - a < 1e-15)", R.Space._curve_quad, "if b - a < 1e-15: continue", 1e-15)]
WATCH = {}
for name, fun, text, thr in LINES:
    code = fun.__code__; src = open(code.co_filename).read().split("\n"); used = {l for *_, l in code.co_lines() if l}
    n = [l for l in used if text in src[l - 1]]; assert len(n) == 1, (name, n); WATCH[code] = (name, n[0], thr)
CUR = []                                                           # open calls of the watched functions: [code, evaluated, dropped, longest dropped, cross calls]
def on_line(code, line):
    if line != (CROSS_LINE if code is cut.crossings.__code__ else WATCH[code][1]): return sys.monitoring.DISABLE
    f = sys._getframe(1); assert f.f_code is code and CUR and CUR[-1][0] is code
    if code is cut.crossings.__code__: return on_cross(f.f_locals, CUR[-1])
    d = float(f.f_locals["b"] - f.f_locals["a"]); c = CUR[-1]; c[1] += 1
    if d < WATCH[code][2]: c[2] += 1; c[3] = max(c[3], d)
# cut.py: watched by code object (r2space binds crossings by name, so no wrapper): entry, the line, return
_src = open(cut.__file__).read().split("\n")
def line_of(fun, text):
    n = [l for l in {l for *_, l in fun.__code__.co_lines() if l} if text in _src[l - 1]]; assert len(n) == 1, (text, n); return n[0]
CROSS_LINE = line_of(cut.crossings, "if lo < g < hi and abs(g - va) > 1e-15 and abs(g - vb) > 1e-15:"); line_of(cut.crossings, "elif abs(g - va) <= 1e-15 and a == 0.0:")
CROSS, PIECES = "cut.py crossings（浅い交点。端の値が線から 1e-15 の内）", "cut.py curve_pieces（b - a < 1e-15）"
WATCH[cut.crossings.__code__] = (CROSS, CROSS_LINE, 1e-15); WATCH[cut.curve_pieces.__code__] = (PIECES, line_of(cut.curve_pieces, "if b - a < 1e-15: continue"), 1e-15)
def on_cross(v, c):
    """one (monotone piece, grid value g) of crossings. Kept: the two clauses of the step's own if / elif. Dropped: g within 1e-15 of an end value that no clause keeps:
    an inner extremum (counted once, at the piece that starts there: a > 0), or a knot reached at b = 1 whose value in the next segment is farther than 1e-15."""
    g, va, vb, a, b, lo, hi = (float(v[q]) for q in ("g", "va", "vb", "a", "b", "lo", "hi")); c[1] += 1
    if lo < g < hi and abs(g - va) > 1e-15 and abs(g - vb) > 1e-15: c[4] += 1; return
    if abs(g - va) <= 1e-15 and a == 0.0: c[4] += 1; return
    d = None
    if abs(g - va) <= 1e-15 and a > 0.0: d = abs(g - va); over = lo < g < hi
    elif abs(g - vb) <= 1e-15 and b == 1.0:
        q = cut.seg_poly(v["c"], (v["j"] + 1) % v["Nc"]); q = q.real if np.array_equal(v["comp"], v["p"].real) else q.imag
        if abs(g - float(q[0])) > 1e-15: d = abs(g - vb); over = lo < g < hi
    if d is not None: c[2] += 1; c[3] = max(c[3], d); c[5] += int(over)
def on_start(code, offset):
    CUR.append([code, 0, 0, 0.0, 0, 0])
def on_return(code, offset, out):
    c = CUR.pop(); assert c[0] is code
    close(c, len(out) != (c[4] if code is cut.crossings.__code__ else c[1] - c[2]), sys._getframe(1).f_back.f_code.co_name)
TOOL = 3; sys.monitoring.use_tool_id(TOOL, "kazoe"); sys.monitoring.register_callback(TOOL, sys.monitoring.events.LINE, on_line)
E = sys.monitoring.events; sys.monitoring.register_callback(TOOL, E.PY_START, on_start); sys.monitoring.register_callback(TOOL, E.PY_RETURN, on_return)
for code in WATCH: sys.monitoring.set_local_events(TOOL, code, E.LINE | (E.PY_START | E.PY_RETURN if code.co_filename == cut.__file__ else 0))
def close(c, broken, via=None):
    name = WATCH[c[0]][0] + (f" ← {via}" if via else ""); where, _ = site(skip=("points", "cell_points", "_curve_quad", "crossings", "curve_pieces", "__init__", "space")); key = (STEP, where, name)
    o = DROP.setdefault(key, dict(step=STEP, site=where, line=name, calls=0, evaluated=0, dropped=0, longest_dropped=0.0, crossed=0 if c[0] is cut.crossings.__code__ else None, invariant_broken=0)); o["calls"] += 1; o["evaluated"] += c[1]; o["dropped"] += c[2]; o["longest_dropped"] = max(o["longest_dropped"], c[3]); o["invariant_broken"] += int(broken)
    if o["crossed"] is not None: o["crossed"] += c[5]
def watched(fun, check):
    code = fun.__code__
    def w(*a, **k):
        CUR.append([code, 0, 0, 0.0, 0])
        try: out = fun(*a, **k)
        finally: c = CUR.pop()
        close(c, not check(c, a, k, out)); return out
    return w
_cross = R.Curve.cross
def cross(s, along, v0):
    if CUR and sys._getframe(1).f_code is CUR[-1][0]: CUR[-1][4] += 1
    return _cross(s, along, v0)
R.Curve.cross = cross
# independent check of the counts: every kept interval is used ngc times (cross) or gives nq_curve nodes
ngc_points = lambda a, k: a[3] if len(a) > 3 else k.get("ngc", points0.__defaults__[-1])
points0 = G.points
_wp = watched(points0, lambda c, a, k, out: c[4] == ngc_points(a, k)*(c[1] - c[2]))
def points(*a, **k):
    P = _wp(*a, **k); LAST_PTS.clear(); LAST_PTS.update(P); return P
cp0 = R.cell_points
R.cell_points = watched(cp0, lambda c, a, k, out: c[4] == (a[4] if len(a) > 4 else k.get("ngc", cp0.__defaults__[-1]))*(c[1] - c[2]))
R.Space._curve_quad = watched(R.Space._curve_quad, lambda c, a, k, out: len(a[0].sig) == a[0].nq_curve*(c[1] - c[2]))
G.points, G.ev, G.bmat, T3.vel, T3.flow, D.exact_quad = points, ev, bmat, vel, flow, exact_quad

# ---- steps, output
def dump(path, head):
    with open(path + ".tmp", "w") as f:
        f.write(json.dumps(dict(head=head)) + "\n")
        for o in MARK.values(): f.write(json.dumps(dict(mark=o)) + "\n")
        for o in DROP.values(): f.write(json.dumps(dict(drop=o)) + "\n")
    os.replace(path + ".tmp", path)
def head(done):
    mods = {os.path.relpath(m.__file__, TOP): hashlib.sha256(open(m.__file__, "rb").read()).hexdigest() for m in list(sys.modules.values()) if getattr(m, "__file__", None) and os.path.abspath(m.__file__).startswith(TOP + "/crest/")}
    return dict(done=done, last_step=STEP, N=D.N, trial_t12=t12, python=sys.version.split()[0], numpy=np.__version__, threads=os.environ.get("OMP_NUM_THREADS"), kazoe_sha256=hashlib.sha256(open(me, "rb").read()).hexdigest(), tac_sha256=hashlib.sha256(open(TAC, "rb").read()).hexdigest(), modules_sha256=mods)
_step = T3.step
def step(P0, y0, A0, tn):
    global STEP; dump(OUT + "/kazoe.jsonl", head(False)); STEP = int(round(tn/D.TAU)) + 1; return _step(P0, y0, A0, tn)
T3.step = step

def jiken():
    """positive controls: each counter must count a case made on purpose. Prints one line per control; exit 1 if one fails."""
    os.makedirs(OUT, exist_ok=True); D.a = D.a_ = T3.a = t4.R0 = .26; D.CTR = np.array([.5473, .5119]); D.T = .075; D.TAU = .075/6; D.setup()
    c0 = np.asarray(RM.make_c(D.NC, (D.CTR - .5)*D.N, D.N)); P = RM.space(c0); S = P["S"]; res = []; ok = lambda name, good, info: res.append(dict(control=name, ok=bool(good), info=info))
    x, z, w = S.pts["L"]; n = S.N; node = (int(np.floor(x[0]*n)) % n, int(np.floor(z[0]*n)) % n); lut = S.lut["L"].copy(); S2 = R.Space.__new__(R.Space); S2.__dict__.update(S.__dict__); S2.lut = dict(S.lut); lut[node] = -1; S2.lut["L"] = lut
    i, k = np.floor(x*n).astype(int), np.floor(z*n).astype(int); want = int((np.isin((node[0] - i + 2) % n, range(6)) & np.isin((node[1] - k + 2) % n, range(6))).sum()); y = np.zeros(S.ndof)
    for name, call in (("ev", lambda: G.ev(S2, "L", x, z)), ("vel", lambda: T3.vel(S2, "L", y, x, z)), ("bmat", lambda: (LAST_PTS.update(L=S.pts["L"]), G.bmat(S2, "L", x, z)))):
        MARK.clear(); call(); o = next(iter(MARK.values())); ok("mark " + name, want > 0 and o["marked_points"] == want and o["mask_mismatch"] == 0 and o["zero_vel_max"] > 0, dict(want=want, got=o))
    one = lambda name: next(o for o in DROP.values() if o["line"].startswith(name))
    MARK.clear(); DROP.clear(); S3 = R.Space.__new__(R.Space); S3.__dict__.update(S.__dict__); S3.extra_sig = [0.5 + 1.2e-16]; R.Space._curve_quad(S3); o = one("r2space.py _curve_quad")
    ok("drop _curve_quad", o["dropped"] == 1 and 0 < o["longest_dropped"] < 1e-15 and not o["invariant_broken"], o)
    Curve = R.Curve
    class Near(Curve):
        def __init__(s, c, N):
            super().__init__(c, N); more = [float(np.nextafter(j/N, 1)) for j in range(1, N)]; s.xext = list(s.xext) + more; s.yext = list(s.yext) + more
    DROP.clear(); R.cell_points(Near(c0, D.N), 4, ngc=8); o = one("r2space.py cell_points"); ok("drop cell_points", o["dropped"] > 0 and 0 < o["longest_dropped"] < 1e-16 and not o["invariant_broken"], o)
    R.Curve = Near
    try: DROP.clear(); G.points(c0, [(0, 0)]); o = one("r3g.py points")
    finally: R.Curve = Curve
    ok("drop points", o["dropped"] > 0 and 0 < o["longest_dropped"] < 1e-15 and not o["invariant_broken"], o)
    # cut.py: two breaks one ulp apart; a curve shifted so that its largest x-extremum lies 5e-16 beyond / short of a grid line
    orig = cut.crossings
    def near(c, N): return np.sort(np.r_[orig(c, N), np.nextafter(np.arange(1.0, len(c)), np.inf)])
    cut.crossings = near
    try: DROP.clear(); cut.curve_pieces(c0, D.N); o = one(PIECES)
    finally: cut.crossings = orig
    ok("drop curve_pieces", o["dropped"] >= len(c0) - 1 and 0 < o["longest_dropped"] < 1e-15 and not o["invariant_broken"], o)
    ctr = D.CTR[0] + 1j*D.CTR[1]; c1 = ctr + (c0 - ctr)*np.exp(.3j); best = None   # turned, so that the extremum is inside a segment, not at a knot
    for j in range(len(c1)):
        q = cut.seg_poly(c1, j).real
        for r in np.roots(np.polyder(q[::-1])):
            if abs(r.imag) < 1e-7 and 0 < r.real < 1:
                v = float(np.polyval(q[::-1], r.real))
                if best is None or v > best: best = v
    g = np.ceil(best*D.N)/D.N
    for name, delta, want in (("beyond", 5e-16, True), ("short", -5e-16, False)):
        DROP.clear(); cut.crossings(c1 + (g - best + delta), D.N); o = one(CROSS)
        ok("drop crossings " + name, o["dropped"] >= 1 and (o["crossed"] >= 1) == want and 0 < o["longest_dropped"] <= 1e-15 and not o["invariant_broken"], o)
    DROP.clear(); cut.crossings(c1, D.N); o = one(CROSS); ok("crossings unshifted: none", o["dropped"] == 0 and not o["invariant_broken"], o)
    for r in res: print(json.dumps(r))
    json.dump(res, open(OUT + "/jiken.json", "w"), indent=1); sys.exit(0 if all(r["ok"] for r in res) else 1)

if MODE == "jiken": jiken()
done = False
try: run_tac(); done = True
finally:
    if os.path.isdir(OUT): dump(OUT + "/kazoe.jsonl", head(done))

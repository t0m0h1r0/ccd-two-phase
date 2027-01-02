"""#1293: count, from outside, the dropped short intervals, curve pieces and length-side items of the judging runs (#980). A copy of #1018's kazoe.py (93c7b09e) with
the entry changed to run980.main and the snapped-to-knot crossings added. No step script is edited: functions are wrapped in memory and lines are watched with sys.monitoring.
kazoe980.py OUT wrap TREE K   : run run980.main(OUT, K) of TREE/design/checks/980_dai with the counters; counts in OUT/kazoe.jsonl; exit = the value of main
kazoe980.py OUT jiken TREE 0  : positive controls of the counters (13, no run); OUT/jiken.json; exit 1 if one fails
Started by hashiru980.sh through TREE/crest/step/envgate.py. The paper is README.md (sections 3 and 4) of this directory."""
import sys, os, json, hashlib

OUT, MODE, TREE, K = os.path.abspath(sys.argv[1]), sys.argv[2], os.path.abspath(sys.argv[3]), int(sys.argv[4]); assert MODE in ("wrap", "jiken")
STEPDIR = TREE + "/crest/step"; DAI = TREE + "/design/checks/980_dai"
sys.path[1:1] = [STEPDIR, STEPDIR + "/setups", STEPDIR + "/setups/stop_tau_h4", DAI]

import numpy as np
import fastA, r3t as T, t4, stop                                  # the order of run980.py
import cut
D, T3, RM, G = T.D, T.T3, T.RM, T.G; R = T3.R; me = __file__
for _m in (fastA, T, stop, cut, G, R): assert os.path.abspath(_m.__file__).startswith(TREE + "/"), ("module not of the tree", _m.__name__)
CELL = np.arange(6) - 2
STEP = 0; MARK = {}; DROP = {}; LAST_PTS = {}

def site(skip=()):
    """nearest caller outside this file (and outside the named functions): file:function:line"""
    f = sys._getframe(1)
    while f and (f.f_code.co_filename == me or f.f_code.co_name in skip): f = f.f_back
    if f is None: return "kazoe980.py:?:0"
    return f"{os.path.basename(f.f_code.co_filename)}:{f.f_code.co_name}:{f.f_lineno}"

# ---- the watched lines (r3g points, r2space cell_points and _curve_quad, cut crossings and curve_pieces)
LINES = [("p", G.points, "if b - a < 1e-15: continue", 1e-15), ("cp", R.cell_points, "if b - a < 1e-16: continue", 1e-16), ("cq", R.Space._curve_quad, "if b - a < 1e-15: continue", 1e-15)]
WATCH = {}
for key, fun, text, thr in LINES:
    code = fun.__code__; src = open(code.co_filename).read().split("\n"); used = {l for *_, l in code.co_lines() if l}
    n = [l for l in used if text in src[l - 1]]; assert len(n) == 1, (key, n); WATCH[code] = (key, n[0], thr)
# an open call: [0 code, 1 evaluated, 2 dropped, 3 longest dropped, 4 kept crossings or cross calls, 5 dropped beyond the line, 6 snapped, 7 largest |g - va| of the snapped, 8 snapped with |g - va| > 0, 9 snapped with lo < g < hi]
CUR = []
def frame0(code): return [code, 0, 0, 0.0, 0, 0, 0, 0.0, 0, 0]

_src = open(cut.__file__).read().split("\n")
def line_of(fun, text):
    n = [l for l in {l for *_, l in fun.__code__.co_lines() if l} if text in _src[l - 1]]; assert len(n) == 1, (text, n); return n[0]
CROSS_LINE = line_of(cut.crossings, "if lo < g < hi and abs(g - va) > 1e-15 and abs(g - vb) > 1e-15:"); line_of(cut.crossings, "elif abs(g - va) <= 1e-15 and a == 0.0:")
WATCH[cut.crossings.__code__] = ("cross", CROSS_LINE, 1e-15); WATCH[cut.curve_pieces.__code__] = ("pieces", line_of(cut.curve_pieces, "if b - a < 1e-15: continue"), 1e-15)

def on_cross(v, c):
    """one (monotone piece, grid value g) of crossings. Kept: the two clauses of the step's own if / elif (the elif = snapped to the knot, counted apart).
    Dropped (shallow, not split): g within 1e-15 of an end value that no clause keeps."""
    g, va, vb, a, b, lo, hi = (float(v[q]) for q in ("g", "va", "vb", "a", "b", "lo", "hi")); c[1] += 1
    if lo < g < hi and abs(g - va) > 1e-15 and abs(g - vb) > 1e-15: c[4] += 1; return
    if abs(g - va) <= 1e-15 and a == 0.0:
        c[4] += 1; c[6] += 1; s = abs(g - va); c[7] = max(c[7], s); c[8] += int(s > 0.0); c[9] += int(lo < g < hi); return
    d = None
    if abs(g - va) <= 1e-15 and a > 0.0: d = abs(g - va); over = lo < g < hi
    elif abs(g - vb) <= 1e-15 and b == 1.0:
        q = cut.seg_poly(v["c"], (v["j"] + 1) % v["Nc"]); q = q.real if np.array_equal(v["comp"], v["p"].real) else q.imag
        if abs(g - float(q[0])) > 1e-15: d = abs(g - vb); over = lo < g < hi
    if d is not None: c[2] += 1; c[3] = max(c[3], d); c[5] += int(over)

def on_line(code, line):
    if line != WATCH[code][1]: return sys.monitoring.DISABLE
    f = sys._getframe(1); assert f.f_code is code and CUR and CUR[-1][0] is code
    if code is cut.crossings.__code__: on_cross(f.f_locals, CUR[-1]); return
    d = float(f.f_locals["b"] - f.f_locals["a"]); c = CUR[-1]; c[1] += 1
    if d < WATCH[code][2]: c[2] += 1; c[3] = max(c[3], d)

def close(c, broken, via):
    key = WATCH[c[0]][0]; where = site(skip=("points", "cell_points", "_curve_quad", "crossings", "curve_pieces", "__init__", "space"))
    o = DROP.setdefault((STEP, where, key, via), dict(step=STEP, site=where, key=key, via=via, calls=0, evaluated=0, dropped=0, longest_dropped=0.0, crossed=0, snapped=0, snap_max=0.0, snap_nonzero=0, snap_inside=0, invariant_broken=0))
    o["calls"] += 1; o["evaluated"] += c[1]; o["dropped"] += c[2]; o["longest_dropped"] = max(o["longest_dropped"], c[3]); o["crossed"] += c[5]
    o["snapped"] += c[6]; o["snap_max"] = max(o["snap_max"], c[7]); o["snap_nonzero"] += c[8]; o["snap_inside"] += c[9]; o["invariant_broken"] += int(broken)

def on_start(code, offset):
    CUR.append(frame0(code))
def on_return(code, offset, out):
    c = CUR.pop(); assert c[0] is code
    close(c, len(out) != (c[4] if code is cut.crossings.__code__ else c[1] - c[2]), sys._getframe(1).f_back.f_code.co_name)

TOOL = 3; sys.monitoring.use_tool_id(TOOL, "kazoe980"); E = sys.monitoring.events
sys.monitoring.register_callback(TOOL, E.LINE, on_line); sys.monitoring.register_callback(TOOL, E.PY_START, on_start); sys.monitoring.register_callback(TOOL, E.PY_RETURN, on_return)
for code in WATCH: sys.monitoring.set_local_events(TOOL, code, E.LINE | (E.PY_START | E.PY_RETURN if code.co_filename == cut.__file__ else 0))

def watched(fun, check):
    code = fun.__code__
    def w(*a, **k):
        CUR.append(frame0(code))
        try: out = fun(*a, **k)
        finally: c = CUR.pop()
        close(c, not check(c, a, k, out), ""); return out
    return w
_cross = R.Curve.cross
def cross(s, along, v0):
    if CUR and sys._getframe(1).f_code is CUR[-1][0]: CUR[-1][4] += 1
    return _cross(s, along, v0)
R.Curve.cross = cross
# independent check of the counts: every kept interval is used ngc times (cross) or gives nq_curve nodes
points0 = G.points
ngc_points = lambda a, k: a[3] if len(a) > 3 else k.get("ngc", points0.__defaults__[-1])
_wp = watched(points0, lambda c, a, k, out: c[4] == ngc_points(a, k)*(c[1] - c[2]))
def points(*a, **k):
    P = _wp(*a, **k); LAST_PTS.clear(); LAST_PTS.update(P); return P
cp0 = R.cell_points
R.cell_points = watched(cp0, lambda c, a, k, out: c[4] == (a[4] if len(a) > 4 else k.get("ngc", cp0.__defaults__[-1]))*(c[1] - c[2]))
R.Space._curve_quad = watched(R.Space._curve_quad, lambda c, a, k, out: len(a[0].sig) == a[0].nq_curve*(c[1] - c[2]))
G.points = points

# ---- output
def dump(path, head):
    with open(path + ".tmp", "w") as f:
        f.write(json.dumps(dict(head=head)) + "\n")
        for o in DROP.values(): f.write(json.dumps(dict(drop=o)) + "\n")
    os.replace(path + ".tmp", path)
def head(done):
    mods = {os.path.relpath(m.__file__, TREE): hashlib.sha256(open(m.__file__, "rb").read()).hexdigest() for m in list(sys.modules.values()) if getattr(m, "__file__", None) and (os.path.abspath(m.__file__).startswith(TREE + "/crest/") or os.path.abspath(m.__file__).startswith(DAI + "/"))}
    return dict(done=done, last_step=STEP, N=D.N, K=K, python=sys.version.split()[0], numpy=np.__version__, threads=os.environ.get("OMP_NUM_THREADS"), kazoe_sha256=hashlib.sha256(open(me, "rb").read()).hexdigest(), modules_sha256=mods)

# ---- steps: run980.main calls KN.install, which writes T3.step = T.step; so the wrapper is put on T.step
_tstep = T.step
def step(P0, y0, A0, tn):
    global STEP
    if STEP == 0: dump(OUT + "/kazoe.jsonl", head(False))
    STEP = int(round(tn/D.TAU)) + 1
    out = _tstep(P0, y0, A0, tn)
    dump(OUT + "/kazoe.jsonl", head(False))                       # before run980 writes the record of this step
    return out

# ---- positive controls
def jiken():
    """13 controls: the 10 of #1018 (3 marks, 7 drops) and 3 of the snapped crossings. Prints one line per control; exit 1 if one fails."""
    os.makedirs(OUT, exist_ok=True)
    # the 3 mark wrappers of #1018 (used by the controls only)
    def cell_mask(S, ph, x, z):
        n = S.N; neg = S.lut[ph] < 0; i = np.floor(np.asarray(x)*n).astype(int) % n; k = np.floor(np.asarray(z)*n).astype(int) % n
        if not neg.any(): return np.zeros(len(i), bool)
        tab = np.zeros((n, n), bool)
        for a in CELL:
            for b in CELL: tab |= np.roll(neg, (-a, -b), (0, 1))
        return tab[i, k]
    def zero_vel(S, ph, x, z, m):
        if not m.any(): return 0.0
        n = S.N; i, k, Sx, Sy = R.local(np.asarray(x)[m], np.asarray(z)[m], n, 1); lut = S.lut[ph]; miss = lut[((i[:, None] + CELL) % n)[:, :, None], ((k[:, None] + CELL) % n)[:, None, :]] < 0
        t = lambda P, Q: np.abs(P[:, :, None]*Q[:, None, :])[miss]
        return float(max(t(Sx[0], Sy[1]).max(), t(Sx[1], Sy[0]).max()))
    def mark(S, ph, x, z, bad):
        bad = np.asarray(bad); MARK.clear(); MARK.update(marked_points=int(bad.sum()), mask_mismatch=int((bad != cell_mask(S, ph, x, z)).sum()), zero_vel_max=zero_vel(S, ph, x, z, bad))
    _ev, _vel, _bmat = G.ev, T3.vel, G.bmat
    def ev(S, ph, x, z): u, v, cols, bad = _ev(S, ph, x, z); mark(S, ph, x, z, bad); return u, v, cols, bad
    def vel(S, ph, y, x, z): u, v, bad = _vel(S, ph, y, x, z); mark(S, ph, x, z, bad); return u, v, bad
    def bmat(S, ph, x, z): B, bad = _bmat(S, ph, x, z); mark(S, ph, x, z, bad); return B, bad

    D.a = D.a_ = T3.a = t4.R0 = .26; D.CTR = np.array([.5473, .5119]); D.T = .075; D.TAU = .075/6; D.setup()
    c0 = np.asarray(RM.make_c(D.NC, (D.CTR - .5)*D.N, D.N)); P = RM.space(c0); S = P["S"]; res = []; ok = lambda name, good, info: res.append(dict(control=name, ok=bool(good), info=info))
    x, z, w = S.pts["L"]; n = S.N; node = (int(np.floor(x[0]*n)) % n, int(np.floor(z[0]*n)) % n); lut = S.lut["L"].copy(); S2 = R.Space.__new__(R.Space); S2.__dict__.update(S.__dict__); S2.lut = dict(S.lut); lut[node] = -1; S2.lut["L"] = lut
    i, k = np.floor(x*n).astype(int), np.floor(z*n).astype(int); want = int((np.isin((node[0] - i + 2) % n, range(6)) & np.isin((node[1] - k + 2) % n, range(6))).sum()); y = np.zeros(S.ndof)
    for name, call in (("ev", lambda: ev(S2, "L", x, z)), ("vel", lambda: vel(S2, "L", y, x, z)), ("bmat", lambda: bmat(S2, "L", x, z))):
        MARK.clear(); call(); o = dict(MARK); ok("mark " + name, want > 0 and o["marked_points"] == want and o["mask_mismatch"] == 0 and o["zero_vel_max"] > 0, dict(want=want, got=o))
    one = lambda key: next(o for o in DROP.values() if o["key"] == key)
    DROP.clear(); S3 = R.Space.__new__(R.Space); S3.__dict__.update(S.__dict__); S3.extra_sig = [0.5 + 1.2e-16]; R.Space._curve_quad(S3); o = one("cq")
    ok("drop _curve_quad", o["dropped"] == 1 and 0 < o["longest_dropped"] < 1e-15 and not o["invariant_broken"], o)
    Curve = R.Curve
    class Near(Curve):
        def __init__(s, c, N):
            super().__init__(c, N); more = [float(np.nextafter(j/N, 1)) for j in range(1, N)]; s.xext = list(s.xext) + more; s.yext = list(s.yext) + more
    DROP.clear(); R.cell_points(Near(c0, D.N), 4, ngc=8); o = one("cp"); ok("drop cell_points", o["dropped"] > 0 and 0 < o["longest_dropped"] < 1e-16 and not o["invariant_broken"], o)
    R.Curve = Near
    try: DROP.clear(); G.points(c0, [(0, 0)]); o = one("p")
    finally: R.Curve = Curve
    ok("drop points", o["dropped"] > 0 and 0 < o["longest_dropped"] < 1e-15 and not o["invariant_broken"], o)
    # cut.py: two breaks one ulp apart; a curve shifted so that its largest x-extremum lies 5e-16 beyond / short of a grid line
    DROP.clear(); cut.curve_pieces(c0, D.N); base = one("pieces")                  # the same curve, no added breaks
    want = sum(1 for j in range(1, len(c0)) if np.nextafter(float(j), np.inf) - float(j) < 1e-15)   # added pieces shorter than the line (the others have j >= 8)
    orig = cut.crossings
    def near(c, N): return np.sort(np.r_[orig(c, N), np.nextafter(np.arange(1.0, len(c)), np.inf)])
    cut.crossings = near
    try: DROP.clear(); cut.curve_pieces(c0, D.N); o = one("pieces")
    finally: cut.crossings = orig
    added = o["evaluated"] - base["evaluated"]                                     # all len(c0) - 1 added pieces are looked at; want of them are dropped, the rest kept
    ok("drop curve_pieces", base["dropped"] == 0 and added == len(c0) - 1 and o["dropped"] == want and 0 < want < added and 0 < o["longest_dropped"] < 1e-15 and not o["invariant_broken"],
       dict(o, coefficients=len(c0), want=want, added=added, base_evaluated=base["evaluated"], base_dropped=base["dropped"]))
    ctr = D.CTR[0] + 1j*D.CTR[1]; c1 = ctr + (c0 - ctr)*np.exp(.3j); best = None   # turned, so that the extremum is inside a segment, not at a knot
    for j in range(len(c1)):
        q = cut.seg_poly(c1, j).real
        for r in np.roots(np.polyder(q[::-1])):
            if abs(r.imag) < 1e-7 and 0 < r.real < 1:
                v = float(np.polyval(q[::-1], r.real))
                if best is None or v > best: best = v
    g = np.ceil(best*D.N)/D.N
    for name, delta, beyond in (("beyond", 5e-16, True), ("short", -5e-16, False)):
        DROP.clear(); cut.crossings(c1 + (g - best + delta), D.N); o = one("cross")
        ok("drop crossings " + name, o["dropped"] >= 1 and (o["crossed"] >= 1) == beyond and 0 < o["longest_dropped"] <= 1e-15 and not o["invariant_broken"], o)
    DROP.clear(); cut.crossings(c1, D.N); o = one("cross"); ok("crossings unshifted: none", o["dropped"] == 0 and not o["invariant_broken"], o)
    # snapped to a knot: the start value of segment 0 (x) is put 5e-16 off / exactly on a grid line by replacing the constant term of that one segment
    seg = cut.seg_poly; g0 = round(float(seg(c0, 0)[0].real)*D.N)/D.N
    def put(delta):
        def f(c, j):
            p = seg(c, j)
            if j == 0: p = p.copy(); p[0] = complex(g0 + delta, p[0].imag)
            return p
        return f
    for name, delta in (("off the line by 5e-16", 5e-16), ("on the line", 0.0)):
        cut.seg_poly = put(delta)
        try: DROP.clear(); cut.crossings(c0, D.N); o = one("cross")
        finally: cut.seg_poly = seg
        size = (o["snap_nonzero"] == 1 and 0 < o["snap_max"] <= 1e-15) if delta else (o["snap_nonzero"] == 0 and o["snap_max"] == 0.0)
        ok("snap " + name, o["snapped"] == 1 and size and not o["invariant_broken"], o)
    DROP.clear(); cut.crossings(c0, D.N); o = one("cross"); ok("snap away from the lines: none", o["snapped"] == 0 and not o["invariant_broken"], o)
    for r in res: print(json.dumps(r))
    good = len(res) == 13 and all(r["ok"] for r in res); print("controls:", sum(r["ok"] for r in res), "of", len(res), "passed")
    json.dump(res, open(OUT + "/jiken.json", "w"), indent=1); sys.exit(0 if good else 1)

if MODE == "jiken": jiken()

T.step = step
import run980
assert os.path.abspath(run980.__file__).startswith(DAI + "/")
done = False
try:
    rc = run980.main(OUT, K); done = rc == 0
finally:
    if os.path.isdir(OUT): dump(OUT + "/kazoe.jsonl", head(done))
sys.exit(rc)
